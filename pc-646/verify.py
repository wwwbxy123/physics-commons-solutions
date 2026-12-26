#!/usr/bin/env python3
"""Standalone zero-float verifier for PC-646 (3D Ising block C1).

Uses ONLY the Python 3 standard library and exact integer / rational arithmetic
with rigorously directed-rounding fixed-point dyadic intervals. Contains no
floating-point literals, no float() calls, no true-division of integers, and
no assert statements (all checks use require(), raising RuntimeError, so the
script behaves identically under python3 -I, -O, and -OO).

Usage:
    python3 -I verify.py [certificate.json]
"""

from __future__ import annotations

import copy
from fractions import Fraction
import hashlib
import json
from operator import add, mul
from pathlib import Path
import sys

# Fixed-point precision for transfer matrices, DC bounds, W_0, and constants.
P = 96
ONE = 1 << P
MASK = ONE - 1

# Fixed-point precision for the r=3 diamond W_G sum (298 x 8192).
Q_BITS = 64
Q_ONE = 1 << Q_BITS
Q_MASK = Q_ONE - 1

# Exact dyadic shift for pruned diamond hyperedge weights (c_shift=32, |Q|<=16, 1/2 seg).
W_SHIFT = 48

# Collar width r around Omega_K inside [-n, n]^2 (in l_inf norm).
COLLAR_R = 9

def is_exact_int(val: object) -> bool:
    """Return True iff val is an int and not a bool."""
    return type(val) is int


def parse_frac_pair(pair: object, label: str) -> Fraction:
    """Parse an exact [num, den] integer pair into a Fraction (den > 0)."""
    require(
        isinstance(pair, list)
        and len(pair) == 2
        and is_exact_int(pair[0])
        and is_exact_int(pair[1])
        and pair[1] > 0,
        f"{label}: expected [int, positive int]",
    )
    return Fraction(pair[0], pair[1])


def fmt_frac_exact(q: Fraction, digits: int = 4) -> str:
    """Format q as an exact decimal of `digits` places when terminating, else num/den."""
    scale = 10 ** digits
    num = q.numerator * scale
    if num % q.denominator == 0:
        scaled = num // q.denominator
        neg = scaled < 0
        mag = -scaled if neg else scaled
        ip, fp = divmod(mag, scale)
        sign = "-" if neg else ""
        return f"{sign}{ip}.{fp:0{digits}d}"
    return f"{q.numerator}/{q.denominator}"


def require(cond: bool, msg: str) -> None:
    if cond is not True:
        raise RuntimeError(msg)


def reject_float(tok: str) -> None:
    raise RuntimeError(f"Floating-point token forbidden in certificate: {tok}")


def isqrt_floor(n: int) -> int:
    """Exact floor(sqrt(n)) for integer n >= 0 (no math import)."""
    require(n >= 0, "isqrt_floor requires n >= 0")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            require(x * x <= n and (x + 1) * (x + 1) > n, "isqrt_floor invariant")
            return x
        x = y


def div_lo(a: int, b: int) -> int:
    """Exact floor(a / b) for b > 0."""
    return a // b


def div_hi(a: int, b: int) -> int:
    """Exact ceil(a / b) for b > 0."""
    return -((-a) // b)


def frac_to_iv(q: Fraction, prec: int = P) -> tuple[int, int]:
    """Return (lo, hi) with lo / 2^prec <= q <= hi / 2^prec."""
    num = q.numerator << prec
    den = q.denominator
    return div_lo(num, den), div_hi(num, den)


def fmt_dec(x: int, digits: int = 12, prec: int = P, round_up: bool = False) -> str:
    """Format x / 2^prec as an exact directed-rounded decimal string."""
    scale = 10 ** digits
    scaled = div_hi(x * scale, 1 << prec) if round_up else div_lo(x * scale, 1 << prec)
    if scaled < 0:
        neg = True
        mag = -scaled
    else:
        neg = False
        mag = scaled
    ip, fp = divmod(mag, scale)
    sign = "-" if neg else ""
    return f"{sign}{ip}.{fp:0{digits}d}"


def fmt_iv(lo: int, hi: int, digits: int = 10, prec: int = P) -> str:
    return f"[{fmt_dec(lo, digits, prec, False)}, {fmt_dec(hi, digits, prec, True)}]"


# ---------------------------------------------------------------------------
# Certified exp and log in fixed-point precision P (and arbitrary prec)
# ---------------------------------------------------------------------------

def _exp_small_nonneg_lo(y: int, prec: int) -> int:
    """Lower bound on exp(y / 2^prec) * 2^prec for 0 <= y <= 2^(prec-2)."""
    one = 1 << prec
    # Every Taylor term is >= 0; truncating and rounding each term down is a valid lower bound.
    total = one
    term = one
    for j in range(1, 32):
        term = (term * y) >> prec
        term = term // j
        if term == 0:
            break
        total += term
    return total


def _exp_small_nonneg_hi(y: int, prec: int) -> int:
    """Upper bound on exp(y / 2^prec) * 2^prec for 0 <= y <= 2^(prec-2)."""
    one = 1 << prec
    mask = one - 1
    total = one
    term = one
    n_terms = 32
    for j in range(1, n_terms + 1):
        term = (term * y + mask) >> prec
        term = div_hi(term, j)
        total += term
        if term == 0:
            return total
    # Remainder: sum_{j >= n_terms+1} u^j / j! <= (u^{n_terms+1}/(n_terms+1)!) / (1 - u/(n_terms+2))
    # Since 0 <= u <= 1/4, 1/(1 - u/34) < 2, so remainder <= 2 * next_term.
    nxt = div_hi((term * y + mask) >> prec, n_terms + 1)
    return total + 2 * nxt


def exp_lo(x: int, prec: int = P) -> int:
    """Certified lower bound on exp(x / 2^prec) * 2^prec (works for all signed x)."""
    if x == 0:
        return 1 << prec
    if x < 0:
        eh = exp_hi(-x, prec)
        return (1 << (2 * prec)) // eh
    # Compute with 16 guard bits to keep repeated-squaring error tiny.
    gp = prec + 16
    xg = x << 16
    limit = 1 << (gp - 2)
    m = 0
    while xg > limit:
        xg >>= 1  # floor: smaller argument -> smaller exp
        m += 1
    v = _exp_small_nonneg_lo(xg, gp)
    for _ in range(m):
        v = (v * v) >> gp
    return v >> 16


def exp_hi(x: int, prec: int = P) -> int:
    """Certified upper bound on exp(x / 2^prec) * 2^prec (works for all signed x)."""
    if x == 0:
        return 1 << prec
    if x < 0:
        el = exp_lo(-x, prec)
        require(el > 0, "exp_lo underflow in exp_hi")
        return div_hi(1 << (2 * prec), el)
    gp = prec + 16
    gmask = (1 << gp) - 1
    xg = x << 16
    limit = 1 << (gp - 2)
    m = 0
    while xg > limit:
        xg = (xg + 1) >> 1  # ceil: larger argument -> larger exp
        m += 1
    v = _exp_small_nonneg_hi(xg, gp)
    for _ in range(m):
        v = (v * v + gmask) >> gp
    return (v + ((1 << 16) - 1)) >> 16


def exp_frac_iv(q: Fraction, prec: int = P) -> tuple[int, int]:
    x_lo, x_hi = frac_to_iv(q, prec)
    return exp_lo(x_lo, prec), exp_hi(x_hi, prec)


def _atanh_nonneg_iv(t_num: int, t_den: int, prec: int) -> tuple[int, int]:
    """Certified [lo, hi] for 2 * atanh(t_num / t_den) * 2^prec, 0 <= t_num/t_den <= 1/2."""
    require(0 <= t_num and 2 * t_num <= t_den, "atanh argument out of [0, 1/2]")
    if t_num == 0:
        return 0, 0
    gp = prec + 16
    gmask = (1 << gp) - 1
    t_lo = div_lo(t_num << gp, t_den)
    t_hi = div_hi(t_num << gp, t_den)
    t2_lo = (t_lo * t_lo) >> gp
    t2_hi = (t_hi * t_hi + gmask) >> gp
    s_lo = t_lo
    s_hi = t_hi
    p_lo = t_lo
    p_hi = t_hi
    # Since t <= 1/2, t^(2*60+1) <= 2^-121 < 2^-112 = 2^-gp.
    for j in range(1, 70):
        p_lo = (p_lo * t2_lo) >> gp
        p_hi = (p_hi * t2_hi + gmask) >> gp
        d = 2 * j + 1
        s_lo += p_lo // d
        s_hi += div_hi(p_hi, d)
        if p_hi <= 1:
            # Remainder sum_{k>j} t^(2k+1)/(2k+1) <= p_hi * t^2 / ((2j+3)*(1 - t^2)) <= p_hi
            s_hi += p_hi
            break
    else:
        # t <= 1/2 => t^2 / (1 - t^2) <= 1/3 < 1
        s_hi += p_hi
    # Multiply by 2 and round from gp to prec.
    return (2 * s_lo) >> 16, (2 * s_hi + ((1 << 16) - 1)) >> 16


# Precompute ln(2) and ln((64 + k) / 64) for k = 0..63 at precision P = 96.
LN2_LO, LN2_HI = _atanh_nonneg_iv(1, 3, P)
_LOG_TAB_LO: list[int] = []
_LOG_TAB_HI: list[int] = []
for _k in range(64):
    # (64+k)/64 = (1+t)/(1-t) => t = k / (128 + k) in [0, 63/191] < 1/3.
    _lo, _hi = _atanh_nonneg_iv(_k, 128 + _k, P)
    _LOG_TAB_LO.append(_lo)
    _LOG_TAB_HI.append(_hi)


def log_int_lo(x: int, exp2: int) -> int:
    """Certified lower bound on log(x * 2^exp2) * 2^P for integer x > 0."""
    require(x > 0, "log_int_lo requires x > 0")
    s = x.bit_length() - 1
    # Normalize m = x / 2^s in [1, 2) as a fixed-point integer m_fp = floor(m * 2^P).
    if s >= P:
        m_fp = x >> (s - P)
    else:
        m_fp = x << (P - s)
    k = (m_fp - ONE) >> (P - 6)  # in 0..63
    a_fp = (64 + k) << (P - 6)   # exact (64+k)/64 * 2^P, a_fp <= m_fp < a_fp + 2^(P-6)
    # u = m / a in [1, 1 + 1/64), t = (m - a)/(m + a) in [0, 1/129).
    num = m_fp - a_fp
    if num > 0:
        t = (num << P) // (m_fp + a_fp)
        t2 = (t * t) >> P
        acc = t
        pw = t
        for d in (3, 5, 7, 9, 11, 13, 15):
            pw = (pw * t2) >> P
            acc += pw // d
        rem = acc << 1
    else:
        rem = 0
    sh = s + exp2
    ln2_part = sh * LN2_LO if sh >= 0 else sh * LN2_HI
    return ln2_part + _LOG_TAB_LO[k] + rem


def log_int_hi(x: int, exp2: int) -> int:
    """Certified upper bound on log(x * 2^exp2) * 2^P for integer x > 0."""
    require(x > 0, "log_int_hi requires x > 0")
    s = x.bit_length() - 1
    if s >= P:
        shift = s - P
        m_fp = (x + ((1 << shift) - 1)) >> shift
        if m_fp == (ONE << 1):
            m_fp = ONE
            s += 1
    else:
        m_fp = x << (P - s)
    k = (m_fp - ONE) >> (P - 6)  # in 0..63
    a_fp = (64 + k) << (P - 6)
    num = m_fp - a_fp
    if num > 0:
        den = m_fp + a_fp
        # t <= 1/129 < 2^-7 (since num < 2^(P-6) and den >= 2*2^P = 128*2^(P-6)).
        t = (num * ONE + den - 1) // den
        t2 = (t * t + MASK) >> P
        acc = t
        pw = t
        for d in (3, 5, 7, 9, 11, 13, 15):
            pw = (pw * t2 + MASK) >> P
            acc += (pw + d - 1) // d
        # Tail: sum_{j>=8} t^(2j+1)/(2j+1) <= t^17 / (17 * (1 - t^2)).
        # Since t < 2^-7, t^17 < 2^-119, so 2 * tail < 2^-122 << 2^-96 (at most 1 ulp).
        pw17 = (pw * t2 + MASK) >> P
        acc += pw17
        rem = acc << 1
    else:
        rem = 0
    sh = s + exp2
    ln2_part = sh * LN2_HI if sh >= 0 else sh * LN2_LO
    return ln2_part + _LOG_TAB_HI[k] + rem


def log_frac_iv(q: Fraction) -> tuple[int, int]:
    require(q > 0, "log_frac_iv requires q > 0")
    return (
        log_int_lo(q.numerator, 0) - log_int_hi(q.denominator, 0),
        log_int_hi(q.numerator, 0) - log_int_lo(q.denominator, 0),
    )


# ---------------------------------------------------------------------------
# D4 lattice geometry helpers
# ---------------------------------------------------------------------------

def d4_pt(p: tuple[int, int]) -> list[tuple[int, int]]:
    x, y = p
    return [(x, y), (-y, x), (-x, -y), (y, -x), (x, -y), (-x, y), (y, x), (-y, -x)]


def d4_orientations(pts: tuple[tuple[int, int], ...]) -> list[tuple[tuple[int, int], ...]]:
    res = set()
    for g in range(8):
        tp = [d4_pt(p)[g] for p in pts]
        mx = min(p[0] for p in tp)
        my = min(p[1] for p in tp)
        res.add(tuple(sorted((x - mx, y - my) for x, y in tp)))
    return sorted(res)


def box_symmetries(W: int, L: int, x: tuple[int, int], y: tuple[int, int]):
    """All lattice isometries of [0, W) x [0, L) preserving the unordered pair {x, y}."""
    cands = [
        lambda p: (p[0], p[1]),
        lambda p: (W - 1 - p[0], p[1]),
        lambda p: (p[0], L - 1 - p[1]),
        lambda p: (W - 1 - p[0], L - 1 - p[1]),
    ]
    if W == L:
        cands.extend([
            lambda p: (p[1], p[0]),
            lambda p: (W - 1 - p[1], p[0]),
            lambda p: (p[1], W - 1 - p[0]),
            lambda p: (W - 1 - p[1], W - 1 - p[0]),
        ])
    xy = {x, y}
    return [g for g in cands if {g(x), g(y)} == xy]


# ---------------------------------------------------------------------------
# Directed-rounding 2-sided prefix/suffix-cached transfer matrix on W x L
# ---------------------------------------------------------------------------

class DirectedSplitTM:
    """Computes certified lower (up=False) or upper (up=True) bounds on Z_{sx, sy}(beta).

    Box is [0, W) x [0, L) with +beta boundary field on all 4 sides, field 0 on
    sites marked in `cms` (and at x, y before adding sx, sy in {0, 2*beta}),
    and field 2*beta on all remaining sites. Every entry is strictly positive,
    so monotone directed rounding at every step produces rigorous bounds.
    """

    def __init__(self, W: int, L: int, x: tuple[int, int], y: tuple[int, int],
                 beta: Fraction, up: bool) -> None:
        require(0 <= x[0] < W and 0 <= y[0] < W, "x/y row out of range")
        require(0 <= x[1] < y[1] < L, "require 0 <= x[1] < y[1] < L")
        self.W = W
        self.L = L
        self.x = x
        self.y = y
        self.up = up
        self.split = (x[1] + y[1] - 1) // 2
        # Apply the single crossing transfer matrix T between split and split + 1
        # on the side with fewer post-pin columns (symmetric T gives <T l, r> = <l, T r>).
        self.t_on_left = (self.split - x[1]) < (y[1] - (self.split + 1))
        self.N = 1 << W
        # Precompute exp(beta * k) for k in [-4*W, 4*W].
        # Max column integer energy: (W-1) intra + 2 side + W end + 2*W field = 4*W + 1.
        kmax = 4 * W + 2
        self.kmax = kmax
        self.ek: list[int] = []
        for k in range(-kmax, kmax + 1):
            lo, hi = exp_frac_iv(beta * k, P)
            self.ek.append(hi if up else lo)
        self.ep = self.ek[kmax + 1]
        self.em = self.ek[kmax - 1]
        self.e2p = self.ek[kmax + 2]
        self.e2m = self.ek[kmax - 2]
        # Precompute integer intra-column energy and spin sum for each column state.
        e_col = [0] * self.N
        s_sum = [0] * self.N
        for st in range(self.N):
            ss = 0
            ec = 0
            prev = 0
            for i in range(W):
                si = 1 if ((st >> i) & 1) else -1
                ss += si
                if i == 0:
                    ec += si
                else:
                    ec += prev * si
                if i == W - 1:
                    ec += si
                prev = si
            e_col[st] = ec
            s_sum[st] = ss
        self.e_col = e_col
        self.s_sum = s_sum
        self.x_bit = 1 << x[0]
        self.y_bit = 1 << y[0]
        self.cf_cache: dict[tuple[bool, int], list[int]] = {}
        self.lcache: dict[tuple[int, ...], tuple] = {}
        self.rcache: dict[tuple[int, ...], tuple] = {}

    def _apply_T(self, v: list[int]) -> list[int]:
        """Multiply vector v by horizontal coupling matrix T = (ep, em; em, ep)^{otimes W}."""
        vv = v[:]
        N = self.N
        ep = self.ep
        em = self.em
        if self.up:
            for b in range(self.W):
                step = 1 << b
                s2 = step << 1
                for base in range(0, N, s2):
                    for k in range(base, base + step):
                        a = vv[k]
                        c = vv[k + step]
                        vv[k] = (ep * a + em * c + MASK) >> P
                        vv[k + step] = (em * a + ep * c + MASK) >> P
        else:
            for b in range(self.W):
                step = 1 << b
                s2 = step << 1
                for base in range(0, N, s2):
                    for k in range(base, base + step):
                        a = vv[k]
                        c = vv[k + step]
                        vv[k] = (ep * a + em * c) >> P
                        vv[k + step] = (em * a + ep * c) >> P
        return vv

    def _mul_vec(self, u: list[int], w: list[int]) -> tuple[list[int], int]:
        """Elementwise multiply u and w (both scaled by 2^P), then rescale max to ~2^P."""
        if self.up:
            out = [(a * b + MASK) >> P for a, b in zip(u, w)]
            mx = max(out)
            require(mx > 0, "DirectedSplitTM upper vector underflow")
            sh = mx.bit_length() - P
            if sh > 0:
                rm = (1 << sh) - 1
                out = [(val + rm) >> sh for val in out]
                return out, sh
            if sh < 0:
                ls = -sh
                return [val << ls for val in out], sh
            return out, 0
        out = [(a * b) >> P for a, b in zip(u, w)]
        mx = max(out)
        require(mx > 0, "DirectedSplitTM lower vector underflow")
        sh = mx.bit_length() - P
        if sh > 0:
            return [val >> sh for val in out], sh
        if sh < 0:
            ls = -sh
            return [val << ls for val in out], sh
        return out, 0

    def _apply_field2(self, v: list[int], bit: int) -> tuple[list[int], int]:
        """Multiply state st by exp(2*beta * sigma_bit)."""
        e2p = self.e2p
        e2m = self.e2m
        if self.up:
            out = [(val * (e2p if (st & bit) else e2m) + MASK) >> P for st, val in enumerate(v)]
            sh = max(out).bit_length() - P
            if sh > 0:
                rm = (1 << sh) - 1
                return [(val + rm) >> sh for val in out], sh
            return out, 0
        out = [(val * (e2p if (st & bit) else e2m)) >> P for st, val in enumerate(v)]
        sh = max(out).bit_length() - P
        if sh > 0:
            return [val >> sh for val in out], sh
        return out, 0

    def _col_factor(self, j: int, cm: int) -> list[int]:
        is_end = (j == 0) or (j == self.L - 1)
        cm2 = cm
        if j == self.x[1]:
            cm2 |= self.x_bit
        if j == self.y[1]:
            cm2 |= self.y_bit
        key = (is_end, cm2)
        res = self.cf_cache.get(key)
        if res is not None:
            return res
        ek = self.ek
        kmax = self.kmax
        e_col = self.e_col
        s_sum = self.s_sum
        nz = cm2.bit_count()
        mult = 3 if is_end else 2
        # For zeroed sites in cm2: sum_{i in cm2} sigma_i = 2 * popcount(st & cm2) - nz.
        # Subtract 2 * sum_{i in cm2} sigma_i from mult * s_sum + e_col.
        res = [
            ek[kmax + e_col[st] + mult * s_sum[st] - 4 * (st & cm2).bit_count() + 2 * nz]
            for st in range(self.N)
        ]
        self.cf_cache[key] = res
        return res

    def left(self, j: int, cms: tuple[int, ...]) -> tuple:
        key = cms[: j + 1]
        res = self.lcache.get(key)
        if res is not None:
            return res
        cf = self._col_factor(j, cms[j])
        if j == 0:
            # Rescale cf so max ~ 2^P.
            sh = max(cf).bit_length() - P
            if sh > 0:
                if self.up:
                    rm = (1 << sh) - 1
                    v0 = [(val + rm) >> sh for val in cf]
                else:
                    v0 = [val >> sh for val in cf]
                s0 = sh
            else:
                v0 = cf
                s0 = 0
            if j == self.x[1]:
                v1, ds = self._apply_field2(v0, self.x_bit)
                res = (v0, v1, s0, s0 + ds)
            else:
                res = (v0, s0)
        else:
            # prev already includes the transfer matrix T across (j - 1, j).
            prev = self.left(j - 1, cms)
            if j < self.x[1]:
                v, ds = self._mul_vec(prev[0], cf)
                res = (v, prev[1] + ds)
            elif j == self.x[1]:
                v0, ds0 = self._mul_vec(prev[0], cf)
                s0 = prev[1] + ds0
                v1, ds1 = self._apply_field2(v0, self.x_bit)
                res = (v0, v1, s0, s0 + ds1)
            else:
                v0, ds0 = self._mul_vec(prev[0], cf)
                v1, ds1 = self._mul_vec(prev[1], cf)
                res = (v0, v1, prev[2] + ds0, prev[3] + ds1)
        if j < self.split or self.t_on_left:
            if j < self.x[1]:
                res = (self._apply_T(res[0]), res[1])
            else:
                res = (self._apply_T(res[0]), self._apply_T(res[1]), res[2], res[3])
        self.lcache[key] = res
        return res

    def right(self, j: int, cms: tuple[int, ...]) -> tuple:
        key = cms[j:]
        res = self.rcache.get(key)
        if res is not None:
            return res
        cf = self._col_factor(j, cms[j])
        if j == self.L - 1:
            sh = max(cf).bit_length() - P
            if sh > 0:
                if self.up:
                    rm = (1 << sh) - 1
                    v0 = [(val + rm) >> sh for val in cf]
                else:
                    v0 = [val >> sh for val in cf]
                s0 = sh
            else:
                v0 = cf
                s0 = 0
            if j == self.y[1]:
                v1, ds = self._apply_field2(v0, self.y_bit)
                res = (v0, v1, s0, s0 + ds)
            else:
                res = (v0, s0)
        else:
            # nxt already includes the transfer matrix T across (j, j + 1).
            nxt = self.right(j + 1, cms)
            if j > self.y[1]:
                v, ds = self._mul_vec(nxt[0], cf)
                res = (v, nxt[1] + ds)
            elif j == self.y[1]:
                v0, ds0 = self._mul_vec(nxt[0], cf)
                s0 = nxt[1] + ds0
                v1, ds1 = self._apply_field2(v0, self.y_bit)
                res = (v0, v1, s0, s0 + ds1)
            else:
                v0, ds0 = self._mul_vec(nxt[0], cf)
                v1, ds1 = self._mul_vec(nxt[1], cf)
                res = (v0, v1, nxt[2] + ds0, nxt[3] + ds1)
        if j > self.split + 1 or (not self.t_on_left):
            if j > self.y[1]:
                res = (self._apply_T(res[0]), res[1])
            else:
                res = (self._apply_T(res[0]), self._apply_T(res[1]), res[2], res[3])
        self.rcache[key] = res
        return res

    def log_c1(self, cms: tuple[int, ...]) -> int:
        """Bound on (log Z_++ + log Z_--) * 2^P (lower if not up, upper if up)."""
        l0, l1, sl0, sl1 = self.left(self.split, cms)
        r0, r1, sr0, sr1 = self.right(self.split + 1, cms)
        d11 = sum(map(mul, l1, r1))
        d00 = sum(map(mul, l0, r0))
        # Each vector is scaled by 2^P, so d11 * 2^(sl1 + sr1 - 2*P) bounds Z_++.
        if self.up:
            return log_int_hi(d11, sl1 + sr1 - 2 * P) + log_int_hi(d00, sl0 + sr0 - 2 * P)
        return log_int_lo(d11, sl1 + sr1 - 2 * P) + log_int_lo(d00, sl0 + sr0 - 2 * P)

    def log_c2(self, cms: tuple[int, ...]) -> int:
        """Bound on (log Z_+- + log Z_-+) * 2^P (lower if not up, upper if up)."""
        l0, l1, sl0, sl1 = self.left(self.split, cms)
        r0, r1, sr0, sr1 = self.right(self.split + 1, cms)
        d10 = sum(map(mul, l1, r0))
        d01 = sum(map(mul, l0, r1))
        if self.up:
            return log_int_hi(d10, sl1 + sr0 - 2 * P) + log_int_hi(d01, sl0 + sr1 - 2 * P)
        return log_int_lo(d10, sl1 + sr0 - 2 * P) + log_int_lo(d01, sl0 + sr1 - 2 * P)


class CertifiedDCBox:
    """Certified lower bound on min_{beta in [ba, bb]} dd_g(cms; beta) * 2^P."""

    def __init__(self, W: int, L: int, x: tuple[int, int], y: tuple[int, int],
                 ba: Fraction, bb: Fraction, eps: Fraction) -> None:
        require(eps > 0 and ba - eps > 0 and bb > ba, "Invalid DC interval")
        ratio = Fraction(bb - ba, 2 * eps)
        self.r_num = ratio.numerator
        self.r_den = ratio.denominator
        self.a_lo = DirectedSplitTM(W, L, x, y, ba, False)
        self.a_hi = DirectedSplitTM(W, L, x, y, ba, True)
        self.b_lo = DirectedSplitTM(W, L, x, y, bb, False)
        self.b_hi = DirectedSplitTM(W, L, x, y, bb, True)
        self.am_hi = DirectedSplitTM(W, L, x, y, ba - eps, True)
        self.bp_hi = DirectedSplitTM(W, L, x, y, bb + eps, True)
        self.cache: dict[tuple[int, ...], int] = {}

    def dc_lb(self, cms: tuple[int, ...]) -> int:
        res = self.cache.get(cms)
        if res is not None:
            return res
        c1a_lo = self.a_lo.log_c1(cms)
        c2a_hi = self.a_hi.log_c2(cms)
        c1b_lo = self.b_lo.log_c1(cms)
        c2b_hi = self.b_hi.log_c2(cms)
        c1am_hi = self.am_hi.log_c1(cms)
        c1bp_hi = self.bp_hi.log_c1(cms)
        # c2m_hi >= (C2(ba) + C2(bb)) / 2
        c2m_hi = (c2a_hi + c2b_hi + 1) >> 1
        rn = self.r_num
        rd = self.r_den
        # L1(0) = c1a_lo - c2a_hi
        l1_0 = c1a_lo - c2a_hi
        # L1(1/2) >= c1a_lo + floor(rn * (c1a_lo - c1am_hi) / rd) - c2m_hi
        l1_h = c1a_lo + div_lo(rn * (c1a_lo - c1am_hi), rd) - c2m_hi
        # L2(1/2) >= c1b_lo - ceil(rn * (c1bp_hi - c1b_lo) / rd) - c2m_hi
        l2_h = c1b_lo - div_hi(rn * (c1bp_hi - c1b_lo), rd) - c2m_hi
        # L2(1) = c1b_lo - c2b_hi
        l2_1 = c1b_lo - c2b_hi
        res = min(l1_0, l1_h, l2_h, l2_1)
        self.cache[cms] = res
        return res


# ---------------------------------------------------------------------------
# Exact-integer conflict-aware upper bound & B&B tree verification
# ---------------------------------------------------------------------------

def conflict_ub_int(const_ub: int, alive: list[int], terms: list[tuple[int, int]],
                    mp: int, mn: int, un: int) -> int:
    """Rigorous exact-integer upper bound on dd_{x,y} G(s) for all completions of (mp, mn).

    Each alive term (w, rm) with w > 0 and rm & mp != 0 (and rm & mn == 0) is
    assigned to one unassigned site k in rm & un; it can equal 1 only if s_k = +1.
    Each alive term with rm & mn != 0 is assigned to one unassigned site k in
    rm & un; it can equal 1 only if s_k = -1. Since s_k cannot be both +1 and -1,
    the terms assigned to k contribute at most max(wp[k], wn[k]).
    """
    ub = const_ub
    p_terms: list[tuple[int, int]] = []
    n_terms: list[tuple[int, int]] = []
    for ti in alive:
        w, rm = terms[ti]
        u = rm & un
        if u == 0:
            ub += w
        elif rm & mp:
            p_terms.append((w, u))
        elif rm & mn:
            n_terms.append((w, u))
        else:
            ub += w
    if not p_terms or not n_terms:
        for w, _ in p_terms:
            ub += w
        for w, _ in n_terms:
            ub += w
        return ub
    n_tot: dict[int, int] = {}
    for w, u in n_terms:
        uu = u
        while uu:
            lb = uu & -uu
            k = lb.bit_length() - 1
            n_tot[k] = n_tot.get(k, 0) + w
            uu ^= lb
    wp: dict[int, int] = {}
    wn: dict[int, int] = {}
    for w, u in p_terms:
        bk = -1
        bg = None
        uu = u
        while uu:
            lb = uu & -uu
            k = lb.bit_length() - 1
            g = n_tot.get(k, 0) - wp.get(k, 0)
            if bg is None or g > bg:
                bg = g
                bk = k
            uu ^= lb
        wp[bk] = wp.get(bk, 0) + w
    for w, u in n_terms:
        bk = -1
        bg = None
        uu = u
        while uu:
            lb = uu & -uu
            k = lb.bit_length() - 1
            g = wp.get(k, 0) - wn.get(k, 0)
            if bg is None or g > bg:
                bg = g
                bk = k
            uu ^= lb
        wn[bk] = wn.get(bk, 0) + w
    for k in set(wp) | set(wn):
        a = wp.get(k, 0)
        b = wn.get(k, 0)
        ub += a if a >= b else b
    return ub


def verify_pair_tree(
    pname: str,
    dx: int,
    dy: int,
    pdata: dict,
    shapes: list[tuple[tuple[tuple[int, int], ...], int]],
    c_shift: int,
    ba: Fraction,
    bb: Fraction,
    eps: Fraction,
) -> tuple[int, int, int, int]:
    """Verify one pair displacement's GHS B&B certificate on [ba, bb].

    Returns (total_leaves, fkg_leaves, unique_cms, min_slack_fp).
    """
    W = pdata["W"]
    L = pdata["L"]
    require(is_exact_int(W) and is_exact_int(L) and 1 <= W <= 9 and 2 <= L <= 10,
            f"{pname}: invalid box dimensions {(W, L)}")
    x0 = (W - 1 - dx) // 2
    y0 = (L - 1 - dy) // 2
    x = (x0, y0)
    y = (x0 + dx, y0 + dy)
    require(0 <= x[0] <= y[0] < W and 0 <= x[1] < y[1] < L, f"{pname}: invalid (x, y)")
    # Check collar containment: every Q in Q_n lies in Omega_K + [-3, 3]^2, so
    # {x, y} lies in [-n + COLLAR_R - 3, n - COLLAR_R + 3]^2.
    # For the box [0, W) x [0, L) placed at {x, y} to lie in [-n, n]^2, we need
    # max(x0, W-1-x0-dx, y0, L-1-y0-dy) <= COLLAR_R - 3.
    max_pad = max(x0, W - 1 - y[0], y0, L - 1 - y[1])
    require(max_pad <= COLLAR_R - 3, f"{pname}: box padding {max_pad} exceeds COLLAR_R - 3")

    raw_sites = pdata["sites"]
    require(isinstance(raw_sites, list), f"{pname}: sites must be a list")
    sites: list[tuple[int, int]] = []
    for p in raw_sites:
        require(
            isinstance(p, list) and len(p) == 2 and is_exact_int(p[0]) and is_exact_int(p[1]),
            f"{pname}: invalid site entry {p!r}",
        )
        sites.append((p[0], p[1]))
    ns = len(sites)
    require(ns <= W * L - 2, f"{pname}: too many sites {ns}")
    require(len(set(sites)) == ns, f"{pname}: duplicate site")
    for i, j in sites:
        require(0 <= i < W and 0 <= j < L and (i, j) != x and (i, j) != y,
                f"{pname}: invalid site {(i, j)}")
    sidx = {p: k for k, p in enumerate(sites)}

    # Enumerate ALL translates of ALL D4 orientations of ALL active shapes containing {x, y}.
    const_ub = 0
    terms: list[tuple[int, int]] = []
    for pts, ci in shapes:
        rests = set()
        for ori in d4_orientations(pts):
            for p in ori:
                tx = x[0] - p[0]
                ty = x[1] - p[1]
                qt = tuple(sorted((q[0] + tx, q[1] + ty) for q in ori))
                if y in qt:
                    rests.add(tuple(q for q in qt if q != x and q != y))
        for rest in sorted(rests):
            if len(rest) == 0:
                # |Q| = 2: Delta_x Delta_y phi_{x,y} = 1 + 1 - 0 - 0 = 2.
                const_ub += 2 * ci
            else:
                rm = 0
                for q in rest:
                    require(q in sidx, f"{pname}: active site {q} missing from core sites")
                    rm |= 1 << sidx[q]
                terms.append((ci, rm))

    # Build and verify box symmetry group preserving {x, y}, `sites`, and `terms`.
    term_weights: dict[int, int] = {}
    for w, rm in terms:
        term_weights[rm] = term_weights.get(rm, 0) + w
    perms: list[list[int]] = []
    for g in box_symmetries(W, L, x, y):
        # Verify g maps [0, W) x [0, L) bijectively into itself, preserving l1 adjacency and {x, y}.
        require({g(x), g(y)} == {x, y}, f"{pname}: symmetry does not preserve pair")
        img = set()
        for i in range(W):
            for j in range(L):
                gi, gj = g((i, j))
                require(0 <= gi < W and 0 <= gj < L, f"{pname}: symmetry leaves box")
                img.add((gi, gj))
                if i + 1 < W:
                    ni, nj = g((i + 1, j))
                    require(abs(gi - ni) + abs(gj - nj) == 1, f"{pname}: symmetry breaks row edge")
                if j + 1 < L:
                    ni, nj = g((i, j + 1))
                    require(abs(gi - ni) + abs(gj - nj) == 1, f"{pname}: symmetry breaks col edge")
        require(len(img) == W * L, f"{pname}: symmetry not bijective")
        if all(g(p) in sidx for p in sites):
            pm = [sidx[g(p)] for p in sites]
            require(len(set(pm)) == ns, f"{pname}: site perm not bijective")
            for rm, w in term_weights.items():
                rm_g = 0
                mm = rm
                while mm:
                    lb = mm & -mm
                    rm_g |= 1 << pm[lb.bit_length() - 1]
                    mm ^= lb
                require(term_weights.get(rm_g, 0) == w, f"{pname}: symmetry does not preserve terms")
            perms.append(pm)
    require(len(perms) >= 1 and perms[0] == list(range(ns)), f"{pname}: missing identity perm")

    # Verify seed is closed under `perms` and roots cover ALL 2^|seed| assignments under perms x Z2.
    seed = pdata["seed"]
    require(isinstance(seed, list) and all(is_exact_int(k) for k in seed), f"{pname}: invalid seed")
    require(len(seed) == len(set(seed)), f"{pname}: duplicate seed index")
    for k in seed:
        require(0 <= k < ns, f"{pname}: seed index out of range")
    seed_set = set(seed)
    for pm in perms:
        for k in seed:
            require(pm[k] in seed_set, f"{pname}: seed not closed under box symmetry")
    seed_mask = 0
    for k in seed:
        seed_mask |= 1 << k
    roots = pdata["roots"]
    require(isinstance(roots, list) and len(roots) >= 1, f"{pname}: empty roots")
    covered: set[int] = set()
    for rt in roots:
        rmp = rt["mp"]
        require(is_exact_int(rmp) and 0 <= rmp and (rmp & ~seed_mask) == 0,
                f"{pname}: root mp outside seed_mask")
        for pm in perms:
            o = 0
            mm = rmp
            while mm:
                lb = mm & -mm
                o |= 1 << pm[lb.bit_length() - 1]
                mm ^= lb
            covered.add(o)
            covered.add(seed_mask ^ o)
    require(len(covered) == (1 << len(seed)),
            f"{pname}: seed coverage incomplete ({len(covered)} != {1 << len(seed)})")

    scol = [p[1] for p in sites]
    sbit = [1 << p[0] for p in sites]
    dcbox = CertifiedDCBox(W, L, x, y, ba, bb, eps)
    m_cache: dict[int, int] = {}

    def eval_mask_lb(m: int) -> int:
        best = m
        for pm in perms[1:]:
            o = 0
            mm = m
            while mm:
                lb = mm & -mm
                o |= 1 << pm[lb.bit_length() - 1]
                mm ^= lb
            if o < best:
                best = o
        val = m_cache.get(best)
        if val is not None:
            return val
        c = [0] * L
        mm = best
        while mm:
            lb = mm & -mm
            k = lb.bit_length() - 1
            c[scol[k]] |= sbit[k]
            mm ^= lb
        val = dcbox.dc_lb(tuple(c))
        m_cache[best] = val
        return val

    all_mask = (1 << ns) - 1
    ub_shift = P - c_shift
    require(ub_shift >= 0, "c_shift exceeds P")
    total_leaves = 0
    fkg_leaves = 0
    min_slack: int | None = None

    for rt in roots:
        rmp = rt["mp"]
        rmn = seed_mask ^ rmp
        toks = rt["tree"]
        require(isinstance(toks, list) and len(toks) >= 1, f"{pname}: empty tree list")
        ral = [ti for ti, (_, rm) in enumerate(terms) if not ((rm & rmp) and (rm & rmn))]
        pos = 0
        tlen = len(toks)
        stack = [(rmp, rmn, ral)]
        while stack:
            require(pos < tlen, f"{pname}: truncated tree")
            tok = toks[pos]
            pos += 1
            require(is_exact_int(tok), f"{pname}: non-integer tree token {tok!r}")
            mp, mn, alive = stack.pop()
            if tok == -1:
                total_leaves += 1
                if const_ub == 0 and not alive:
                    fkg_leaves += 1
                    continue
                un = all_mask ^ (mp | mn)
                if un:
                    ub_i = conflict_ub_int(const_ub, alive, terms, mp, mn, un)
                else:
                    ub_i = const_ub + sum(terms[ti][0] for ti in alive)
                ub_fp = ub_i << ub_shift
                lb_fp = eval_mask_lb(mp) + eval_mask_lb(mn)
                slack = lb_fp - ub_fp
                require(slack > 0, f"{pname}: leaf inequality violated (slack={fmt_dec(slack, 12)})")
                if min_slack is None or slack < min_slack:
                    min_slack = slack
            else:
                k = tok
                require(0 <= k < ns, f"{pname}: invalid branch index {k}")
                bk = 1 << k
                require(((mp | mn) & bk) == 0, f"{pname}: duplicate branch on site {k}")
                al_p: list[int] = []
                al_n: list[int] = []
                for ti in alive:
                    rm = terms[ti][1]
                    if rm & bk:
                        if (rm & mn) == 0:
                            al_p.append(ti)
                        if (rm & mp) == 0:
                            al_n.append(ti)
                    else:
                        al_p.append(ti)
                        al_n.append(ti)
                # Preorder is (k, pos, neg): push neg first, pos second.
                stack.append((mp, mn | bk, al_n))
                stack.append((mp | bk, mn, al_p))
        require(pos == tlen, f"{pname}: trailing tokens in tree ({pos} != {tlen})")

    return total_leaves, fkg_leaves, len(m_cache), (0 if min_slack is None else min_slack)


# ---------------------------------------------------------------------------
# r = 3 diamond geometry, certified W_0 (5-col TM), W_G, and 32-term CDC
# ---------------------------------------------------------------------------

class DiamondR3:
    """Exact geometry and certified partition-function evaluators for D_3 = {|x|+|y| <= 3}."""

    def __init__(self) -> None:
        self.H = [(x, y) for x in range(-2, 3) for y in range(-2, 3) if abs(x) + abs(y) <= 2]
        self.dH = [
            (3, 0), (2, 1), (1, 2), (0, 3),
            (-1, 2), (-2, 1), (-3, 0), (-2, -1),
            (-1, -2), (0, -3), (1, -2), (2, -1),
        ]
        require(len(self.H) == 13 and len(self.dH) == 12, "D_3 cardinality mismatch")
        self.segs = [
            frozenset(self.dH[0:4]),
            frozenset(self.dH[3:7]),
            frozenset(self.dH[6:10]),
            frozenset(self.dH[9:12] + [self.dH[0]]),
        ]
        self.all_pts = self.dH + self.H
        self.D_set = frozenset(self.all_pts)
        self.idx = {p: i for i, p in enumerate(self.all_pts)}
        self.d4_12 = (
            [[(i + r) % 12 for i in range(12)] for r in (0, 3, 6, 9)]
            + [[(-i + r) % 12 for i in range(12)] for r in (0, 3, 6, 9)]
        )
        # Verify d4_12 matches d4_pt on dH.
        d4_set = {tuple(self.idx[d4_pt(p)[g]] for p in self.dH) for g in range(8)}
        require(d4_set == {tuple(pm) for pm in self.d4_12}, "d4_12 mismatch")

        canon_map = [-1] * 4096
        reps: list[int] = []
        for m in range(4096):
            if canon_map[m] >= 0:
                continue
            rid = len(reps)
            reps.append(m)
            for pm in self.d4_12:
                mp = 0
                for i in range(12):
                    if (m >> i) & 1:
                        mp |= 1 << pm[i]
                canon_map[mp] = rid
                canon_map[4095 ^ mp] = rid
        self.canon_map = canon_map
        self.reps = reps
        self.R = len(reps)
        require(self.R == 298, f"Expected 298 D4xZ2 reps, got {self.R}")

        # Canonical 6 NN edge orbits in D_3 (matches opt_cert.py order).
        nn = [
            (p, q)
            for i, p in enumerate(self.all_pts)
            for q in self.all_pts[i + 1 :]
            if abs(p[0] - q[0]) + abs(p[1] - q[1]) == 1
        ]
        require(len(nn) == 36, "Expected 36 NN edges in D_3")
        seen = set()
        nn_orbs: list[list[tuple[tuple[int, int], tuple[int, int]]]] = []
        for p, q in nn:
            e = (p, q) if p < q else (q, p)
            if e in seen:
                continue
            orb = sorted({
                (a, b) if a < b else (b, a)
                for a, b in zip(d4_pt(p), d4_pt(q))
            })
            seen.update(orb)
            nn_orbs.append(orb)
        require(len(nn_orbs) == 6 and sum(len(o) for o in nn_orbs) == 36, "NN orbit error")
        self.nn_orbs = nn_orbs
        self.edge_orb = {}
        for oi, orb in enumerate(nn_orbs):
            for e in orb:
                self.edge_orb[e] = oi

        # Unique second-difference 4-tuples covering ALL C(12,2) * 2^10 = 67,584 triples.
        dd_set = set()
        total_triples = 0
        for i in range(12):
            for j in range(i + 1, 12):
                bi = 1 << i
                bj = 1 << j
                rest = [k for k in range(12) if k != i and k != j]
                for r in range(1024):
                    base = 0
                    for b, k in enumerate(rest):
                        if (r >> b) & 1:
                            base |= 1 << k
                    u = canon_map[base | bi | bj]
                    v = canon_map[base]
                    w = canon_map[base | bi]
                    z = canon_map[base | bj]
                    if u > v:
                        u, v = v, u
                    if w > z:
                        w, z = z, w
                    dd_set.add((u, v, w, z))
                    total_triples += 1
        require(total_triples == 67584, "Unexpected triple count")
        self.dd_tuples = sorted(dd_set)

        # Precompute E_hh (16 interior NN edges) and 20 dH-H NN edges for all 8192 H-configs.
        self.hh_edges = []
        self.dh_edges = []
        for p, q in nn:
            ip = self.idx[p]
            iq = self.idx[q]
            if ip >= 12 and iq >= 12:
                self.hh_edges.append((ip - 12, iq - 12))
            elif ip < 12:
                self.dh_edges.append((ip, iq - 12))
            else:
                self.dh_edges.append((iq, ip - 12))
        require(len(self.hh_edges) == 16 and len(self.dh_edges) == 20, "Edge split mismatch")

        e_hh = [0] * 8192
        for h in range(8192):
            tot = 0
            for a, b in self.hh_edges:
                tot += 1 if (((h >> a) ^ (h >> b)) & 1) == 0 else -1
            e_hh[h] = tot
        self.e_hh = e_hh

        # Precompute 2 6-bit windows for dH-H NN integer energy k_dh in [-20, 20].
        self.k_win0 = self._build_k_win(range(0, 6))
        self.k_win1 = self._build_k_win(range(6, 12))

        # Torus quotient map for Lambda = span((3,3), (3,-3)): 18 vertices = 13 H + 5 dH reps.
        b_reps = [(3, 0), (2, 1), (1, 2), (2, -1), (1, -2)]
        dH_map = []
        for p in self.dH:
            found = None
            for vid, (rx, ry) in enumerate(b_reps):
                dx = p[0] - rx
                dy = p[1] - ry
                if (dx + dy) % 6 == 0 and (dx - dy) % 6 == 0:
                    found = (vid, ((dx + dy) // 6) & 1, ((dx - dy) // 6) & 1)
                    break
            require(found is not None, f"Unmapped dH vertex {p}")
            dH_map.append(found)
        self.dH_map = dH_map
        # Verify H + b_reps are 18 pairwise distinct coset representatives of Z^2 / Lambda
        # (|det((3, 3), (3, -3))| = 18), and the 18-vertex torus graph is simple with 36 edges.
        fund = self.H + b_reps
        require(len(fund) == 18, "Fundamental domain size mismatch")
        for i in range(18):
            for j in range(i + 1, 18):
                dx = fund[i][0] - fund[j][0]
                dy = fund[i][1] - fund[j][1]
                require((dx + dy) % 6 != 0 or (dx - dy) % 6 != 0, "Duplicate coset in Z^2 / Lambda")
        torus_edges = set()
        for p, q in nn:
            up = self.idx[p] - 12 if self.idx[p] >= 12 else 13 + dH_map[self.idx[p]][0]
            uq = self.idx[q] - 12 if self.idx[q] >= 12 else 13 + dH_map[self.idx[q]][0]
            require(up != uq, "Self-loop in torus quotient")
            torus_edges.add((up, uq) if up < uq else (uq, up))
        require(len(torus_edges) == 36, "Parallel edge in torus quotient")

        # 5-column layout of H for fast exact W_0 TM: x = -2, -1, 0, 1, 2 (sizes 1, 3, 5, 3, 1).
        self.cols = [
            [(cx, cy) for cy in range(-(2 - abs(cx)), 3 - abs(cx))]
            for cx in range(-2, 3)
        ]

    def _build_k_win(self, d_bits) -> list[list[int]]:
        bl = list(d_bits)
        bpos = {d: i for i, d in enumerate(bl)}
        sub = [(bpos[d], h) for d, h in self.dh_edges if d in bpos]
        out: list[list[int]] = []
        for st in range(1 << len(bl)):
            vec = [0] * 8192
            for h in range(8192):
                tot = 0
                for bp, hb in sub:
                    tot += 1 if (((st >> bp) ^ (h >> hb)) & 1) == 0 else -1
                vec[h] = tot
            out.append(vec)
        return out

    def _edge_K_idx(self, p: tuple[int, int], q: tuple[int, int]) -> int:
        return self.edge_orb[(p, q) if p < q else (q, p)]

    def logW0_iv(self, K_fracs: list[Fraction]) -> tuple[list[int], list[int]]:
        """Certified [lo, hi] of log W_0(s_dH) * 2^P for all 298 reps via 5-column TM."""
        require(len(K_fracs) == 6 and all(k > 0 for k in K_fracs), "K_fracs must be 6 positive rationals")
        ep_lo, ep_hi, em_lo, em_hi = [], [], [], []
        for k in K_fracs:
            lo, hi = exp_frac_iv(k, P)
            ep_lo.append(lo); ep_hi.append(hi)
            lo, hi = exp_frac_iv(-k, P)
            em_lo.append(lo); em_hi.append(hi)

        # Precompute inter-column transition matrices (col c -> col c+1, c=0..3).
        T_lo = []
        T_hi = []
        for c in range(4):
            c0 = self.cols[c]
            c1 = self.cols[c + 1]
            n0, n1 = 1 << len(c0), 1 << len(c1)
            pairs = [
                (i0, i1, self._edge_K_idx(p0, p1))
                for i0, p0 in enumerate(c0)
                for i1, p1 in enumerate(c1)
                if p0[1] == p1[1]
            ]
            ml = [[0] * n1 for _ in range(n0)]
            mh = [[0] * n1 for _ in range(n0)]
            for s0 in range(n0):
                for s1 in range(n1):
                    vl = ONE
                    vh = ONE
                    for i0, i1, oi in pairs:
                        if (((s0 >> i0) ^ (s1 >> i1)) & 1) == 0:
                            vl = (vl * ep_lo[oi]) >> P
                            vh = (vh * ep_hi[oi] + MASK) >> P
                        else:
                            vl = (vl * em_lo[oi]) >> P
                            vh = (vh * em_hi[oi] + MASK) >> P
                    ml[s0][s1] = vl
                    mh[s0][s1] = vh
            T_lo.append(ml)
            T_hi.append(mh)

        # Precompute intra-column weights and dH neighbor lists per column.
        intra_lo = []
        intra_hi = []
        col_dh = []
        for c in range(5):
            col = self.cols[c]
            nc = 1 << len(col)
            il = [ONE] * nc
            ih = [ONE] * nc
            for s in range(nc):
                vl = ONE
                vh = ONE
                for i in range(len(col) - 1):
                    oi = self._edge_K_idx(col[i], col[i + 1])
                    if (((s >> i) ^ (s >> (i + 1))) & 1) == 0:
                        vl = (vl * ep_lo[oi]) >> P
                        vh = (vh * ep_hi[oi] + MASK) >> P
                    else:
                        vl = (vl * em_lo[oi]) >> P
                        vh = (vh * em_hi[oi] + MASK) >> P
                il[s] = vl
                ih[s] = vh
            intra_lo.append(il)
            intra_hi.append(ih)
            dhl = []
            for i, (px, py) in enumerate(col):
                for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    q = (px + dx, py + dy)
                    qi = self.idx[q]
                    if qi < 12:
                        dhl.append((i, qi, self._edge_K_idx((px, py), q)))
            col_dh.append(dhl)

        lw_lo = [0] * self.R
        lw_hi = [0] * self.R
        for ri, m in enumerate(self.reps):
            # Column 0
            def col_w(c: int) -> tuple[list[int], list[int]]:
                nc = 1 << len(self.cols[c])
                wl = intra_lo[c][:]
                wh = intra_hi[c][:]
                for i, qi, oi in col_dh[c]:
                    mb = (m >> qi) & 1
                    epl, eph, eml, emh = ep_lo[oi], ep_hi[oi], em_lo[oi], em_hi[oi]
                    for s in range(nc):
                        if ((s >> i) & 1) == mb:
                            wl[s] = (wl[s] * epl) >> P
                            wh[s] = (wh[s] * eph + MASK) >> P
                        else:
                            wl[s] = (wl[s] * eml) >> P
                            wh[s] = (wh[s] * emh + MASK) >> P
                return wl, wh

            vl, vh = col_w(0)
            for c in range(4):
                ml = T_lo[c]
                mh = T_hi[c]
                n0 = len(vl)
                n1 = len(ml[0])
                wl, wh = col_w(c + 1)
                nvl = [0] * n1
                nvh = [0] * n1
                for s1 in range(n1):
                    al = 0
                    ah = 0
                    for s0 in range(n0):
                        al += vl[s0] * ml[s0][s1]
                        ah += vh[s0] * mh[s0][s1]
                    nvl[s1] = ((al >> P) * wl[s1]) >> P
                    nvh[s1] = (((ah + MASK) >> P) * wh[s1] + MASK) >> P
                vl, vh = nvl, nvh
            lw_lo[ri] = log_int_lo(sum(vl), -P)
            lw_hi[ri] = log_int_hi(sum(vh), -P)
        return lw_lo, lw_hi

    def cdc_margin_iv(self, lw_lo: list[int], lw_hi: list[int]) -> tuple[int, int]:
        """Certified [lo, hi] for (Z^{++} - Z^{+-} - Z^{-+} - Z^{--}) / exp(shift) * 2^P.

        Here Z^{++}, Z^{+-}, Z^{-+}, Z^{--} (indexed by (z, w) in {0, 1}^2) are the
        four twisted Ising partition functions on G = Z^2 / Lambda, NOT the CDC
        homology-sector even-subgraph sums S_{00}, S_{10}, S_{01}, S_{11}. They satisfy
        Z^{++} - Z^{+-} - Z^{-+} - Z^{--} = 2 * 2^18 * (prod_e cosh K_e)
        * (S_{10} + S_{01} + S_{11} - S_{00}). Hence a strictly positive lower bound
        proves sum_{E_0} x(gamma) < sum_{E_1} x(gamma) (supercritical by CDC Thm. 1.1).
        """
        shift = max(lw_hi)
        z_lo = {}
        z_hi = {}
        for z in (0, 1):
            for w in (0, 1):
                tl = 0
                th = 0
                for m5 in range(32):
                    m12 = 0
                    for i, (vid, c1, c2) in enumerate(self.dH_map):
                        bit = (m5 >> vid) & 1
                        if (z & c1) ^ (w & c2):
                            bit ^= 1
                        m12 |= bit << i
                    rid = self.canon_map[m12]
                    tl += exp_lo(lw_lo[rid] - shift, P)
                    th += exp_hi(lw_hi[rid] - shift, P)
                z_lo[(z, w)] = tl
                z_hi[(z, w)] = th
        # Verify Z^{++} > 0 and return (Z^{++} - Z^{+-} - Z^{-+} - Z^{--}) / exp(shift).
        require(z_lo[(0, 0)] > 0, "Z^{++} lower bound not positive")
        m_lo = z_lo[(0, 0)] - z_hi[(0, 1)] - z_hi[(1, 0)] - z_hi[(1, 1)]
        m_hi = z_hi[(0, 0)] - z_lo[(0, 1)] - z_lo[(1, 0)] - z_lo[(1, 1)]
        return m_lo, m_hi

    def logWG_iv(
        self,
        beta_a: Fraction,
        shapes: list[tuple[tuple[tuple[int, int], ...], int]],
        c_shift: int,
    ) -> tuple[list[int], list[int]]:
        """Certified [lo, hi] of log W_G(s_dH) * 2^P for all 298 reps at beta_a.

        Uses exact integer weights in units of 2^-W_SHIFT, 4 overlapping 6-bit
        boundary windows (plus a fallback list if any mask does not fit), a
        2^-12-spaced exp table with 3rd-order Taylor polynomial, and a single
        rigorously bounded relative-error factor on every positive summand.
        """
        require(c_shift == 32, "Expected c_shift == 32")
        tot_w: dict[tuple[tuple[int, int], ...], int] = {}
        for pts, ci in shapes:
            k = len(pts)
            require(2 <= k <= 16 and ci > 0, "Shape size or weight out of range")
            for ori in d4_orientations(pts):
                ox = max(p[0] for p in ori)
                oy = max(p[1] for p in ori)
                require(ox <= 3 and oy <= 3, "Shape exceeds 4x4 bounding box")
                for tx in range(-3 - ox, 4):
                    for ty in range(-3 - oy, 4):
                        A = tuple(sorted((x + tx, y + ty) for x, y in ori if (x + tx, y + ty) in self.D_set))
                        if len(A) < 2:
                            continue
                        sh_a = W_SHIFT - c_shift - (k - len(A))
                        require(sh_a >= 0, "W_SHIFT overflow on A")
                        tot_w[A] = tot_w.get(A, 0) + (ci << sh_a)
                        As = frozenset(A)
                        for seg in self.segs:
                            B = tuple(sorted(As & seg))
                            if len(B) >= 2:
                                sh_b = W_SHIFT - c_shift - (k - len(B)) - 1
                                require(sh_b >= 0, "W_SHIFT overflow on B")
                                tot_w[B] = tot_w.get(B, 0) - (ci << sh_b)

        # Verify D4 invariance of tot_w (justifies restricting to 298 D4xZ2 reps).
        tot_w = {A: w for A, w in tot_w.items() if w != 0}
        for A, w in tot_w.items():
            for g in range(1, 8):
                Ag = tuple(sorted(d4_pt(p)[g] for p in A))
                require(tot_w.get(Ag, 0) == w, "tot_w is not D4-invariant")

        # Separate pure-dH, pure-H, and mixed terms.
        ed_int = [0] * self.R  # exact in units of 2^-W_SHIFT
        eh_delta = [0] * 8192  # exact in units of 2^-W_SHIFT
        mixed: dict[int, list[tuple[int, int]]] = {}  # dm -> list of (hm, w)
        for A, w in tot_w.items():
            dm = 0
            hm = 0
            for p in A:
                i = self.idx[p]
                if i < 12:
                    dm |= 1 << i
                else:
                    hm |= 1 << (i - 12)
            if hm == 0:
                for ri, m in enumerate(self.reps):
                    md = m & dm
                    if md == dm or md == 0:
                        ed_int[ri] += w
            else:
                require(w > 0, "Non-positive weight on subset meeting H_3")
                if dm == 0:
                    # Add w to all h with (h & hm) == hm or (h & hm) == 0.
                    for h in range(8192):
                        hh = h & hm
                        if hh == hm or hh == 0:
                            eh_delta[h] += w
                else:
                    mixed.setdefault(dm, []).append((hm, w))

        # Assign each mixed dm to one of 4 cyclic 6-bit windows on dH (or fallback).
        win_bits = [
            [0, 1, 2, 3, 4, 5],
            [3, 4, 5, 6, 7, 8],
            [6, 7, 8, 9, 10, 11],
            [9, 10, 11, 0, 1, 2],
        ]
        win_masks = [sum(1 << b for b in wb) for wb in win_bits]
        win_dms: list[list[int]] = [[] for _ in range(4)]
        fallback_dms: list[int] = []
        for dm in sorted(mixed):
            placed = False
            for wi, wm in enumerate(win_masks):
                if (dm & ~wm) == 0:
                    win_dms[wi].append(dm)
                    placed = True
                    break
            if not placed:
                fallback_dms.append(dm)

        # Build (vp, vn) for each dm (length 8192, exact int in 2^-W_SHIFT).
        def build_dm_vecs(dm: int) -> tuple[list[int], list[int]]:
            vp = [0] * 8192
            vn = [0] * 8192
            for hm, w in mixed[dm]:
                for h in range(8192):
                    hh = h & hm
                    if hh == hm:
                        vp[h] += w
                    elif hh == 0:
                        vn[h] += w
            return vp, vn

        win_tabs: list[list[list[int]]] = []
        for wi in range(4):
            wb = win_bits[wi]
            dms = win_dms[wi]
            dm_vecs = [(dm, *build_dm_vecs(dm)) for dm in dms]
            tab: list[list[int]] = []
            for st in range(64):
                m_full = 0
                for bi, b in enumerate(wb):
                    if (st >> bi) & 1:
                        m_full |= 1 << b
                acc = [0] * 8192
                for dm, vp, vn in dm_vecs:
                    md = m_full & dm
                    if md == dm:
                        acc = list(map(add, acc, vp))
                    elif md == 0:
                        acc = list(map(add, acc, vn))
                tab.append(acc)
            win_tabs.append(tab)
        fb_vecs = [(dm, *build_dm_vecs(dm)) for dm in fallback_dms]

        # Precompute exp(beta_a * (k + 20)) >= 1 for k in [-20, 20] at Q_BITS = 64,
        # and base[h] = exp(beta_a * (e_hh[h] + 16) + eh_delta[h]) >= 1, subtracting
        # 36 * beta_a from log W_G at the end. Because every factor is >= Q_ONE = 2^64,
        # each 1-ulp floor shift introduces at most 2^-64 relative error.
        ek_lo = [0] * 41
        for k in range(-20, 21):
            lo, hi = exp_frac_iv(beta_a * (k + 20), Q_BITS)
            require(lo >= Q_ONE and (hi - lo) <= (lo >> 56), "ek precision check")
            ek_lo[k + 20] = lo

        # Precompute exp(q * 2^-12) table for q = 0..q_max covering max(eh_delta) and max(d_mixed).
        max_mix = sum(w for lst in mixed.values() for _, w in lst)
        max_eh = max(eh_delta)
        q_max = (max(max_mix, max_eh) >> (W_SHIFT - 12)) + 2
        etab_lo = [0] * q_max
        for q in range(q_max):
            lo, hi = exp_frac_iv(Fraction(q, 4096), Q_BITS)
            require(lo >= Q_ONE and (hi - lo) <= (lo >> 56), "etab precision check")
            etab_lo[q] = lo

        # Precompute base_lo[h] <= exp(beta_a * (e_hh[h] + 16) + eh_delta[h]) * 2^Q_BITS
        # with relative error <= 2^-50.
        ehh_lo = [0] * 33
        for k in range(-16, 17):
            lo, hi = exp_frac_iv(beta_a * (k + 16), Q_BITS)
            require(lo >= Q_ONE and (hi - lo) <= (lo >> 56), "ehh precision check")
            ehh_lo[k + 16] = lo

        r_shift = W_SHIFT - 12  # 36
        r_mask = (1 << r_shift) - 1
        r_to_q = Q_BITS - W_SHIFT  # 16

        # Note on 3rd-order Taylor for u = r / 2^W_SHIFT in [0, 2^-12):
        #   poly_lo = 1 + u + u^2/2 + u^3/6 (rounded down at Q_BITS, at most 3 ulp <= 3*2^-64 loss).
        #   exp(u) - (1 + u + u^2/2 + u^3/6) = sum_{j>=4} u^j/j! <= (u^4/24) / (1 - u/5)
        #     < 2^-48 / 20 < 2^-52.
        #   Thus poly_lo <= exp(u) <= poly_lo * (1 + 2^-51) (since poly_lo >= 1 and 2^-52 + 3*2^-64 < 2^-51).
        base_lo = [0] * 8192
        for h in range(8192):
            d = eh_delta[h]
            q = d >> r_shift
            rq = (d & r_mask) << r_to_q
            r2 = (rq * rq) >> Q_BITS
            r3 = (r2 * rq) >> Q_BITS
            poly = Q_ONE + rq + (r2 >> 1) + (r3 // 6)
            ed = (etab_lo[q] * poly) >> Q_BITS
            base_lo[h] = (ehh_lo[self.e_hh[h] + 16] * ed) >> Q_BITS
        # Relative error of base_lo[h]:
        #   ehh: (1+2^-56), etab: (1+2^-56), poly: (1+2^-51), two >>Q_BITS on >=Q_ONE: (1+2^-64)^2.
        #   Product <= (1 + 2^-50).
        # For each summand: base_lo * ek_lo * etab_lo * poly (with 3 >>Q_BITS on >=Q_ONE):
        #   (1+2^-50)*(1+2^-56)*(1+2^-56)*(1+2^-51)*(1+2^-64)^3 < (1 + 2^-48).
        # Verify that exact rational inequality directly.
        lhs_err = (
            Fraction((1 << 56) + 1, 1 << 56) ** 4
            * Fraction((1 << 51) + 1, 1 << 51) ** 2
            * Fraction((1 << 64) + 1, 1 << 64) ** 5
        )
        require(lhs_err < Fraction((1 << 48) + 1, 1 << 48), "Relative error bound check")
        # log(1 + 2^-48) <= 2^-48 (since log(1+x) <= x for all x > 0).
        log_rel_hi = 1 << (P - 48)

        # Shift subtraction: 36 * beta_a (since we added 16 + 20 = 36).
        sh36_lo, sh36_hi = frac_to_iv(beta_a * 36, P)
        ed_to_p = P - W_SHIFT  # 48

        wt0, wt1, wt2, wt3 = win_tabs
        kw0, kw1 = self.k_win0, self.k_win1
        lw_lo = [0] * self.R
        lw_hi = [0] * self.R
        for ri, m in enumerate(self.reps):
            s0 = m & 63
            s1 = (m >> 3) & 63
            s2 = (m >> 6) & 63
            s3 = ((m >> 9) & 7) | ((m & 7) << 3)
            v0 = wt0[s0]
            v1 = wt1[s1]
            v2 = wt2[s2]
            v3 = wt3[s3]
            d_vec = list(map(add, map(add, v0, v1), map(add, v2, v3)))
            if fb_vecs:
                for dm, vp, vn in fb_vecs:
                    md = m & dm
                    if md == dm:
                        d_vec = list(map(add, d_vec, vp))
                    elif md == 0:
                        d_vec = list(map(add, d_vec, vn))
            k_vec = map(add, kw0[s0], kw1[s2])
            s_lo = 0
            for bh, kh, d in zip(base_lo, k_vec, d_vec):
                q = d >> r_shift
                rq = (d & r_mask) << r_to_q
                r2 = (rq * rq) >> Q_BITS
                r3 = (r2 * rq) >> Q_BITS
                poly = Q_ONE + rq + (r2 >> 1) + (r3 // 6)
                t = (etab_lo[q] * poly) >> Q_BITS
                bk = (bh * ek_lo[kh + 20]) >> Q_BITS
                s_lo += (bk * t) >> Q_BITS
            # s_lo * 2^-Q_BITS <= exp(36*beta_a) * sum_h exp(...) <= s_lo * 2^-Q_BITS * (1 + 2^-48).
            ed_p = ed_int[ri] << ed_to_p  # exact signed shift
            lw_lo[ri] = ed_p + log_int_lo(s_lo, -Q_BITS) - sh36_hi
            lw_hi[ri] = ed_p + log_int_hi(s_lo, -Q_BITS) + log_rel_hi - sh36_lo
        return lw_lo, lw_hi

    def verify_supermodular_diff(
        self,
        g_lo: list[int],
        g_hi: list[int],
        w0_lo: list[int],
        w0_hi: list[int],
    ) -> int:
        """Verify dd(log W_G - log W_0) > 0 for all 67,584 (i, j, rest) triples."""
        r_lo = [gl - wh for gl, wh in zip(g_lo, w0_hi)]
        r_hi = [gh - wl for gh, wl in zip(g_hi, w0_lo)]
        min_dd: int | None = None
        for u, v, w, z in self.dd_tuples:
            val = r_lo[u] + r_lo[v] - r_hi[w] - r_hi[z]
            require(val > 0, f"r=3 supermodularity violated at {(u, v, w, z)}: {fmt_dec(val, 12)}")
            if min_dd is None or val < min_dd:
                min_dd = val
        require(min_dd is not None and min_dd > 0, "Empty dd_tuples")
        return min_dd


# ---------------------------------------------------------------------------
# Independent self-checks and negative controls
# ---------------------------------------------------------------------------

def run_self_checks(d3: DiamondR3) -> None:
    # 1. Verify Omega_K geometry, 4-cone disjoint rays, and NN-edge partition for K=1, 2.
    def dist6(t: int) -> int:
        r = t % 6
        return r if r <= 3 else 6 - r

    for K in (1, 2):
        centers = [
            (3 * p, 3 * q)
            for p in range(-2 * K, 2 * K + 1)
            for q in range(-2 * K, 2 * K + 1)
            if (p + q) % 2 == 1
        ]
        ds = [
            {(cx + dx, cy + dy) for dx in range(-3, 4) for dy in range(-3, 4) if abs(dx) + abs(dy) <= 3}
            for cx, cy in centers
        ]
        om = set().union(*ds)
        om_f = {
            (x, y)
            for x in range(-6 * K - 4, 6 * K + 5)
            for y in range(-6 * K - 4, 6 * K + 5)
            if (abs(y) <= 6 * K and abs(x) <= 6 * K + dist6(y))
            or (abs(x) <= 6 * K and abs(y) <= 6 * K + dist6(x))
        }
        require(om == om_f and (0, 0) in om, f"Omega_{K} formula mismatch")
        for i in range(len(ds)):
            for j in range(i + 1, len(ds)):
                require(len(ds[i] & ds[j]) in (0, 1, 4), f"Omega_{K} diamond overlap error")
        nn_cnt: dict[tuple[tuple[int, int], tuple[int, int]], int] = {}
        for D in ds:
            for p in D:
                for dx, dy in ((1, 0), (0, 1)):
                    q = (p[0] + dx, p[1] + dy)
                    if q in D:
                        nn_cnt[(p, q)] = nn_cnt.get((p, q), 0) + 1
        require(all(v == 1 for v in nn_cnt.values()) and len(nn_cnt) == 36 * len(ds),
                f"Omega_{K} NN partition error")
        for p in om:
            for dx, dy in ((1, 0), (0, 1)):
                q = (p[0] + dx, p[1] + dy)
                if q in om:
                    require((p, q) in nn_cnt, f"Omega_{K} missed NN edge")
        pin = {
            v for v in om
            if any((v[0] + dx, v[1] + dy) not in om for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)))
        }
        for x, y in pin:
            require((x + y) % 6 == 0 or (x - y) % 6 == 0, f"Omega_{K} boundary not in B'")
            dout = sum(1 for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)) if (x + dx, y + dy) not in om)
            require(1 <= dout <= 3, f"Omega_{K} d_out out of [1, 3]")
        for n in (6 * K + 3 + COLLAR_R, 6 * K + 8 + COLLAR_R):
            used = set()
            for x, y in pin:
                if x >= abs(y):
                    ray = [(x + t, y) for t in range(1, n - x + 1)]
                    ln = n + 1 - x
                elif -x >= abs(y):
                    ray = [(x - t, y) for t in range(1, n + x + 1)]
                    ln = n + 1 + x
                elif y > abs(x):
                    ray = [(x, y + t) for t in range(1, n - y + 1)]
                    ln = n + 1 - y
                else:
                    ray = [(x, y - t) for t in range(1, n + y + 1)]
                    ln = n + 1 + y
                require(1 <= ln <= COLLAR_R + 9, f"Omega_{K} ray too long: {ln}")
                for u in ray:
                    require(u not in om and u not in used and abs(u[0]) <= n and abs(u[1]) <= n,
                            f"Omega_{K} ray collision")
                    used.add(u)
    print("  [OK] Omega_K (K=1,2) formula, diamond overlaps, NN partition, and 4-cone disjoint rays")

    # 2. Verify 4-copy Hadamard GHS single-site moments (a_i in 0..4, 625 tuples).
    H = ((1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (-1, 1, 1, -1))
    rs = []
    for m in range(16):
        s = tuple(1 if ((m >> i) & 1) else -1 for i in range(4))
        r = tuple(sum(H[row][i] * s[i] for i in range(4)) // 2 for row in range(4))
        require(all(2 * r[row] == sum(H[row][i] * s[i] for i in range(4)) for row in range(4)), "Hadamard parity")
        rs.append(r)
    for a1 in range(5):
        for a2 in range(5):
            for a3 in range(5):
                for a4 in range(5):
                    val = sum((r[0] ** a1) * (r[1] ** a2) * (r[2] ** a3) * (r[3] ** a4) for r in rs)
                    require(val >= 0, "Negative Hadamard moment")
    print("  [OK] 4-copy Hadamard GHS: 16-state bijection and 625 single-site moments >= 0")

    # 3. Verify DirectedSplitTM against brute-force 2^12 sum on a 3x4 box (both t_on_left modes).
    bt = Fraction(4366, 10000)
    W, L = 3, 4
    cms = (0b010, 0b001, 0b010, 0b100)
    ek_bf = {k: exp_frac_iv(bt * k, P) for k in range(-60, 61)}
    for x, y, exp_tol in (((1, 1), (2, 2), False), ((0, 0), (2, 2), True), ((0, 0), (1, 3), False)):
        tm_lo = DirectedSplitTM(W, L, x, y, bt, False)
        tm_hi = DirectedSplitTM(W, L, x, y, bt, True)
        require(tm_lo.t_on_left is exp_tol, "Unexpected t_on_left mode")
        c1_lo = tm_lo.log_c1(cms)
        c1_hi = tm_hi.log_c1(cms)
        c2_lo = tm_lo.log_c2(cms)
        c2_hi = tm_hi.log_c2(cms)
        bf_lo = {}
        bf_hi = {}
        for hx in (0, 2):
            for hy in (0, 2):
                sl = 0
                sh = 0
                for st in range(1 << 12):
                    e = 0
                    for j in range(L):
                        for i in range(W):
                            sij = 1 if ((st >> (j * W + i)) & 1) else -1
                            if i + 1 < W:
                                e += sij * (1 if ((st >> (j * W + i + 1)) & 1) else -1)
                            else:
                                e += sij
                            if i == 0:
                                e += sij
                            if j + 1 < L:
                                e += sij * (1 if ((st >> ((j + 1) * W + i)) & 1) else -1)
                            else:
                                e += sij
                            if j == 0:
                                e += sij
                            if (i, j) == x:
                                e += hx * sij
                            elif (i, j) == y:
                                e += hy * sij
                            elif ((cms[j] >> i) & 1) == 0:
                                e += 2 * sij
                    lo, hi = ek_bf[e]
                    sl += lo
                    sh += hi
                bf_lo[(hx, hy)] = log_int_lo(sl, -P)
                bf_hi[(hx, hy)] = log_int_hi(sh, -P)
        bf_c1_lo = bf_lo[(2, 2)] + bf_lo[(0, 0)]
        bf_c1_hi = bf_hi[(2, 2)] + bf_hi[(0, 0)]
        bf_c2_lo = bf_lo[(2, 0)] + bf_lo[(0, 2)]
        bf_c2_hi = bf_hi[(2, 0)] + bf_hi[(0, 2)]
        require(c1_lo <= bf_c1_hi and bf_c1_lo <= c1_hi and (c1_hi - c1_lo) < (1 << (P - 70)),
                f"DirectedSplitTM C1 mismatch vs brute force at {(x, y)}")
        require(c2_lo <= bf_c2_hi and bf_c2_lo <= c2_hi and (c2_hi - c2_lo) < (1 << (P - 70)),
                f"DirectedSplitTM C2 mismatch vs brute force at {(x, y)}")
    print("  [OK] DirectedSplitTM matches brute-force 3x4 (4096-state, 3 pairs) sum within 2^-70")

    # 4. Verify 2x2x3 midplane marginal identity W_1(s) = exp(beta E(s) + H.s) Z+(beta(1+s)) Z+(beta(1-s)).
    # Exact check of integer-energy polynomial coefficients (4096 spin configs, 16 s-configs).
    edges22 = ((0, 1), (0, 2), (1, 3), (2, 3))
    for sm in range(16):
        s = [1 if ((sm >> i) & 1) else -1 for i in range(4)]
        # Full 2x2x3 (z=-1, 0, +1) with Dobrushin BC (+ on z=+2 and side z>=0, - on z=-2 and side z=-1).
        poly_full: dict[int, int] = {}
        e0 = sum(s[a] * s[b] for a, b in edges22) + 2 * sum(s)
        for am in range(16):
            a = [1 if ((am >> i) & 1) else -1 for i in range(4)]
            ea = sum(a[u] * a[v] for u, v in edges22) + 3 * sum(a) + sum(s[i] * a[i] for i in range(4))
            for bm in range(16):
                b = [1 if ((bm >> i) & 1) else -1 for i in range(4)]
                eb = sum(b[u] * b[v] for u, v in edges22) - 3 * sum(b) + sum(s[i] * b[i] for i in range(4))
                et = e0 + ea + eb
                poly_full[et] = poly_full.get(et, 0) + 1
        # Factored Z+(1+s) * Z+(1-s) * exp(e0)
        pp: dict[int, int] = {}
        pm: dict[int, int] = {}
        for am in range(16):
            a = [1 if ((am >> i) & 1) else -1 for i in range(4)]
            base = sum(a[u] * a[v] for u, v in edges22) + 2 * sum(a)
            ep_ = base + sum((1 + s[i]) * a[i] for i in range(4))
            em_ = base + sum((1 - s[i]) * a[i] for i in range(4))
            pp[ep_] = pp.get(ep_, 0) + 1
            pm[em_] = pm.get(em_, 0) + 1
        poly_fac: dict[int, int] = {}
        for e1, c1 in pp.items():
            for e2, c2 in pm.items():
                et = e0 + e1 + e2
                poly_fac[et] = poly_fac.get(et, 0) + c1 * c2
        require(poly_full == poly_fac, "2x2x3 marginal polynomial mismatch")
    print("  [OK] 2x2x3 exact midplane marginal polynomial identity (4096 configs)")

    # 5. Verify r=3 W_0 5-column TM against brute-force 8192-sum on 2 reps, and
    #    verify logWG_iv(pure NN) agrees with logW0_iv(beta + c_NN/2) + 18*c_NN.
    k_test = [Fraction(4400 + 7 * i, 10000) for i in range(6)]
    w0l, w0h = d3.logW0_iv(k_test)
    for ri in (0, 137):
        m = d3.reps[ri]
        sl = 0
        sh = 0
        for h in range(8192):
            cnt = [0] * 6
            for oi, orb in enumerate(d3.nn_orbs):
                for p, q in orb:
                    ip, iq = d3.idx[p], d3.idx[q]
                    sp = (m >> ip) & 1 if ip < 12 else (h >> (ip - 12)) & 1
                    sq = (m >> iq) & 1 if iq < 12 else (h >> (iq - 12)) & 1
                    cnt[oi] += 1 if sp == sq else -1
            ef = sum(k_test[oi] * cnt[oi] for oi in range(6))
            lo, hi = exp_frac_iv(ef, P)
            sl += lo
            sh += hi
        bl = log_int_lo(sl, -P)
        bh = log_int_hi(sh, -P)
        require(w0l[ri] <= bh and bl <= w0h[ri] and (w0h[ri] - w0l[ri]) < (1 << (P - 70)),
                f"W_0 5-col TM mismatch at rep {ri}")
    # Pure-NN consistency of logWG_iv: c_NN * phi_2 = (c_NN/2) * (1 + s_u s_v), 36 NN edges -> +18*c_NN.
    c_nn_int = 1 << 24  # 2^-8 = 1/256
    c_nn = Fraction(c_nn_int, 1 << 32)
    gl, gh = d3.logWG_iv(bt, [(((0, 0), (0, 1)), c_nn_int)], 32)
    wl, wh = d3.logW0_iv([bt + c_nn * Fraction(1, 2)] * 6)
    off_lo, off_hi = frac_to_iv(18 * c_nn, P)
    for ri in range(d3.R):
        require(gl[ri] <= wh[ri] + off_hi and wl[ri] + off_lo <= gh[ri],
                f"logWG_iv pure-NN mismatch at rep {ri}")
    print("  [OK] r=3 W_0 5-col TM vs brute-force 8192-sum and logWG_iv pure-NN exact match")

    # 6. Verify exact Walsh-pruning identity for a 3x3 hyperedge straddling (0, 0) (4 diamonds).
    q_pts = [(x, y) for x in range(-1, 2) for y in range(-1, 2)]  # 9 sites, 2^9 = 512 subsets
    four_c = [(3, 0), (-3, 0), (0, 3), (0, -3)]
    four_d = []
    for cx, cy in four_c:
        D = {(cx + dx, cy + dy) for dx in range(-3, 4) for dy in range(-3, 4) if abs(dx) + abs(dy) <= 3}
        segs = [frozenset((cx + p[0], cy + p[1]) for p in seg) for seg in d3.segs]
        four_d.append((D, segs))
    walsh_sum: dict[int, Fraction] = {}
    k = len(q_pts)
    q_idx = {p: i for i, p in enumerate(q_pts)}
    for D, segs in four_d:
        A = [p for p in q_pts if p in D]
        if len(A) >= 2:
            am = sum(1 << q_idx[p] for p in A)
            sub = am
            while sub:
                if sub.bit_count() % 2 == 0:
                    walsh_sum[sub] = walsh_sum.get(sub, Fraction(0)) + Fraction(1, 1 << (k - 1))
                sub = (sub - 1) & am
            for seg in segs:
                B = [p for p in A if p in seg]
                if len(B) >= 2:
                    bm = sum(1 << q_idx[p] for p in B)
                    sub = bm
                    while sub:
                        if sub.bit_count() % 2 == 0:
                            walsh_sum[sub] = walsh_sum.get(sub, Fraction(0)) - Fraction(1, 1 << k)
                        sub = (sub - 1) & bm
    orig = Fraction(1, 1 << (k - 1))
    for sub, val in walsh_sum.items():
        require(val == orig, f"Walsh pruning mismatch on mask {sub}: {val} != {orig}")
    print(f"  [OK] Exact Walsh-pruning identity on 4-diamond corner 3x3 ({len(walsh_sum)} retained monomials)")

    # 7. Verify r=3 CDC changes sign cleanly across beta_c(2) = 0.4406867935...
    wl_sub, wh_sub = d3.logW0_iv([Fraction(440686, 1_000_000)] * 6)
    _, mh_sub = d3.cdc_margin_iv(wl_sub, wh_sub)
    require(mh_sub < 0, "Expected subcritical CDC at 0.440686")
    wl_sup, wh_sup = d3.logW0_iv([Fraction(440687, 1_000_000)] * 6)
    ml_sup, _ = d3.cdc_margin_iv(wl_sup, wh_sup)
    require(ml_sup > 0, "Expected supercritical CDC at 0.440687")
    print("  [OK] r=3 32-term CDC brackets beta_c(2) strictly inside (0.440686, 0.440687)")


def verify_interval_cover(cert: dict) -> tuple[Fraction, Fraction]:
    b0 = parse_frac_pair(cert["beta_0"], "beta_0")
    b1 = parse_frac_pair(cert["beta_1"], "beta_1")
    ivs = cert["intervals"]
    require(isinstance(ivs, list) and len(ivs) >= 1, "Empty intervals list")
    cur = b0
    for idx, iv in enumerate(ivs):
        ba = parse_frac_pair(iv["ba"], f"I{idx}.ba")
        bb = parse_frac_pair(iv["bb"], f"I{idx}.bb")
        eps = parse_frac_pair(iv["eps"], f"I{idx}.eps")
        require(ba == cur, f"Interval {idx} gap/overlap: ba={ba} != {cur}")
        require(bb > ba and eps > 0 and ba - eps > 0, f"Interval {idx} invalid endpoints")
        cur = bb
    require(cur == b1, f"Final interval ends at {cur} != beta_1={b1}")
    return b0, b1


def run_negative_controls(cert: dict, d3: DiamondR3) -> None:
    def expect_reject(label: str, fn, substr: str) -> None:
        rejected = False
        err_msg = ""
        try:
            fn()
        except RuntimeError as exc:
            rejected = True
            err_msg = str(exc)
        require(rejected, f"Negative control did not reject: {label}")
        require(substr in err_msg, f"Negative control ({label}) unexpected error: {err_msg}")
        print(f"  [OK] Negative control ({label}): REJECTED (as expected)")

    # (a) Subcritical CDC at K = 0.440686
    def nc_subcrit():
        wl, wh = d3.logW0_iv([Fraction(440686, 1_000_000)] * 6)
        ml, _ = d3.cdc_margin_iv(wl, wh)
        require(ml > 0, "subcritical")
    expect_reject("subcritical K=0.440686", nc_subcrit, "subcritical")

    # (b) Gap in subinterval cover (exact midpoint of first interval)
    def nc_gap():
        bad = copy.deepcopy(cert)
        ba0 = parse_frac_pair(bad["intervals"][0]["ba"], "ba0")
        bb0 = parse_frac_pair(bad["intervals"][0]["bb"], "bb0")
        mid = Fraction(ba0 + bb0, 2)
        bad["intervals"][0]["bb"] = [mid.numerator, mid.denominator]
        verify_interval_cover(bad)
    expect_reject("non-contiguous interval cover", nc_gap, "gap/overlap" if len(cert["intervals"]) > 1 else "ends at")

    c_shift = cert["c_shift"]

    def unpack_iv(iv: dict):
        ba_ = parse_frac_pair(iv["ba"], "ba")
        bb_ = parse_frac_pair(iv["bb"], "bb")
        eps_ = parse_frac_pair(iv["eps"], "eps")
        shs_ = [(tuple(tuple(p) for p in s["pts"]), s["c_int"]) for s in iv["shapes"]]
        return ba_, bb_, eps_, shs_

    # Pick smallest (latest) interval with >1 seed roots for (c), and >=1 unassigned site for (d)/(e).
    iv_roots = next(
        (iv for iv in reversed(cert["intervals"]) if len(iv["pairs"]["D01"]["roots"]) > 1),
        None,
    )
    iv_un = next(
        (
            iv for iv in reversed(cert["intervals"])
            if len(iv["pairs"]["D01"]["sites"]) > len(iv["pairs"]["D01"]["seed"])
        ),
        None,
    )
    require(iv_un is not None, "No interval has an unassigned D01 site for negative controls")

    # (c) Missing root orbit in seed coverage
    def nc_missing_root():
        if iv_roots is not None:
            ba_, bb_, eps_, shs_ = unpack_iv(iv_roots)
            bad_p = copy.deepcopy(iv_roots["pairs"]["D01"])
            bad_p["roots"] = bad_p["roots"][:-1]
        else:
            ba_, bb_, eps_, shs_ = unpack_iv(cert["intervals"][-1])
            bad_p = copy.deepcopy(cert["intervals"][-1]["pairs"]["D01"])
            bad_p["roots"] = []
        verify_pair_tree("D01", 0, 1, bad_p, shs_, c_shift, ba_, bb_, eps_)
    expect_reject(
        "missing seed orbit root",
        nc_missing_root,
        "seed coverage incomplete" if iv_roots is not None else "empty roots",
    )

    # (d) Truncated B&B tree list
    def nc_trunc_tree():
        ba_, bb_, eps_, shs_ = unpack_iv(iv_un)
        bad_p = copy.deepcopy(iv_un["pairs"]["D01"])
        un = [k for k in range(len(bad_p["sites"])) if k not in set(bad_p["seed"])]
        bad_p["roots"][0]["tree"] = [un[0]]
        verify_pair_tree("D01", 0, 1, bad_p, shs_, c_shift, ba_, bb_, eps_)
    expect_reject("truncated B&B tree", nc_trunc_tree, "truncated tree")

    # (e) Duplicate branch on already-assigned site
    def nc_dup_branch():
        ba_, bb_, eps_, shs_ = unpack_iv(iv_un)
        bad_p = copy.deepcopy(iv_un["pairs"]["D01"])
        un = [k for k in range(len(bad_p["sites"])) if k not in set(bad_p["seed"])]
        k0 = un[0]
        bad_p["roots"][0]["tree"] = [k0, k0, -1, -1, -1]
        verify_pair_tree("D01", 0, 1, bad_p, shs_, c_shift, ba_, bb_, eps_)
    expect_reject("duplicate branch variable", nc_dup_branch, "duplicate branch")

    # (f) Doubled c_NN (catches |Q|=2 factor-of-2 error)
    def nc_double_cnn():
        iv_f = cert["intervals"][-1]
        ba_, bb_, eps_, shs_ = unpack_iv(iv_f)
        bad_shs = [(pts, 2 * ci if pts == ((0, 0), (0, 1)) else ci) for pts, ci in shs_]
        verify_pair_tree("D01", 0, 1, iv_f["pairs"]["D01"], bad_shs, c_shift, ba_, bb_, eps_)
    expect_reject("doubled c_NN (|Q|=2 factor-of-2)", nc_double_cnn, "leaf inequality violated")

    # (g) Inflated K_0 violating r=3 diamond supermodularity
    def nc_bad_k0():
        iv_g = next(
            (iv for iv in reversed(cert["intervals"]) if len(iv["shapes"]) >= 2),
            cert["intervals"][-1],
        )
        ba_g, _, _, sh_g = unpack_iv(iv_g)
        gl, gh = d3.logWG_iv(ba_g, sh_g, c_shift)
        k_bad = [Fraction(k, cert["k_den"]) + Fraction(1, 1000) for k in iv_g["K_int"]]
        wl, wh = d3.logW0_iv(k_bad)
        d3.verify_supermodular_diff(gl, gh, wl, wh)
    expect_reject("inflated K_0 violating r=3 supermodularity", nc_bad_k0, "supermodularity violated")

    # (h) Float token and non-finite constant in JSON rejected
    def nc_float_json():
        json.loads('{"x": 0.5}', parse_float=reject_float, parse_constant=reject_float)
    expect_reject("float token in certificate JSON", nc_float_json, "Floating-point token forbidden")


def main() -> int:
    cert_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.joinpath("certificate.json")
    raw = cert_path.read_bytes()
    cert_sha = hashlib.sha256(raw).hexdigest()
    cert = json.loads(raw.decode("utf-8"), parse_float=reject_float, parse_constant=reject_float)

    print("PC-646 (3D Ising block C1) zero-float certificate verifier")
    print(f"certificate: {cert_path.name} ({len(raw)} bytes, sha256={cert_sha})")
    print(f"format: {cert.get('format')}, precision: P={P} bits, Q_BITS={Q_BITS} bits, W_SHIFT={W_SHIFT}")
    require(cert.get("format") == "pc646-r3-ghs-dc-v1", "Unexpected certificate format")

    # 1. Constants and threshold comparisons.
    b0, b1 = verify_interval_cover(cert)
    require(b0 == Fraction(2183, 5000), f"Expected beta_0 = 2183/5000, got {b0}")
    require(b1 == Fraction(551, 1250), f"Expected beta_1 = 551/1250, got {b1}")
    c_shift = cert["c_shift"]
    k_den = cert["k_den"]
    require(
        is_exact_int(c_shift) and c_shift == 32 and is_exact_int(k_den) and k_den > 0,
        "Invalid scaling constants",
    )

    # sqrt(2) * 2^P in [sq2_lo, sq2_lo + 1]
    sq2_lo = isqrt_floor(2 << (2 * P))
    sq2_hi = sq2_lo + 1
    bc2_lo = log_int_lo(ONE + sq2_lo, -P) >> 1
    bc2_hi = (log_int_hi(ONE + sq2_hi, -P) + 1) >> 1
    l4695_lo, l4695_hi = log_frac_iv(Fraction(3011, 1250))
    b4695_lo = l4695_lo >> 1
    b4695_hi = (l4695_hi + 1) >> 1
    b0_lo, b0_hi = frac_to_iv(b0, P)
    b1_lo, b1_hi = frac_to_iv(b1, P)

    require(b0_hi < b4695_lo, "beta_0 not strictly below #4695")
    require(b4695_hi < bc2_lo, "#4695 not strictly below beta_c(2)")
    require(bc2_hi < b1_lo, "beta_1 not strictly above beta_c(2)")
    # Direct algebraic check of exp(2 * beta_1) > 1 + sqrt(2):
    e2b1_lo, _ = exp_frac_iv(2 * b1, P)
    require(e2b1_lo > ONE and (e2b1_lo - ONE) * (e2b1_lo - ONE) > (2 << (2 * P)),
            "exp(2*beta_1) <= 1 + sqrt(2)")

    gain_lo = bc2_lo - b0_hi
    gain_hi = bc2_hi - b0_lo
    prev_lo = bc2_lo - b4695_hi
    prev_hi = bc2_hi - b4695_lo
    diff_lo = b4695_lo - b0_hi
    diff_hi = b4695_hi - b0_lo
    ratio_lo = div_lo(gain_lo << P, prev_hi)
    ratio_hi = div_hi(gain_hi << P, prev_lo)

    print("\n[1] Threshold enclosures (certified, P=96 bits):")
    print(f"  beta_0              = {b0.numerator}/{b0.denominator} = {fmt_frac_exact(b0, 4)} (in {fmt_iv(b0_lo, b0_hi, 12)})")
    print(f"  beta_4695           = (1/2) log(3011/1250) in {fmt_iv(b4695_lo, b4695_hi, 12)}")
    print(f"  beta_c(2)           = (1/2) log(1+sqrt(2)) in {fmt_iv(bc2_lo, bc2_hi, 12)}")
    print(f"  beta_1              = {b1.numerator}/{b1.denominator} = {fmt_frac_exact(b1, 4)} (in {fmt_iv(b1_lo, b1_hi, 12)}, > beta_c(2))")
    print(f"  beta_c(2) - beta_0  in {fmt_iv(gain_lo, gain_hi, 12)}")
    print(f"  beta_c(2) - b_4695  in {fmt_iv(prev_lo, prev_hi, 12)}")
    print(f"  beta_4695 - beta_0  in {fmt_iv(diff_lo, diff_hi, 12)}")
    print(f"  gain / gain_4695    in {fmt_iv(ratio_lo, ratio_hi, 6)}")

    # 2. Self-checks.
    print("\n[2] Exact geometry and independent consistency checks:")
    d3 = DiamondR3()
    run_self_checks(d3)
    # Also directly certify uniform 2D Ising supercriticality at beta_1 via 32-term CDC.
    b1_wl, b1_wh = d3.logW0_iv([b1] * 6)
    b1_cdc_lo, _ = d3.cdc_margin_iv(b1_wl, b1_wh)
    require(b1_cdc_lo > 0, "Uniform beta_1 CDC margin not strictly positive")
    print(f"  [OK] Uniform 2D Ising at beta_1={fmt_frac_exact(b1, 4)}: cdc_margin>={fmt_dec(b1_cdc_lo, 10)}")

    # 3. Verify every subinterval of [beta_0, beta_1].
    print(f"\n[3] Verifying {len(cert['intervals'])} contiguous subintervals covering [{b0}, {b1}]:")
    grand_leaves = 0
    grand_fkg = 0
    grand_cms = 0
    alpha_min_lo: int | None = None
    for idx, iv in enumerate(cert["intervals"]):
        ba = parse_frac_pair(iv["ba"], f"I{idx}.ba")
        bb = parse_frac_pair(iv["bb"], f"I{idx}.bb")
        eps = parse_frac_pair(iv["eps"], f"I{idx}.eps")
        # Validate shapes (canonical, distinct, no duplicate points, positive int, within 4x4).
        shapes: list[tuple[tuple[tuple[int, int], ...], int]] = []
        seen_sh = set()
        require(isinstance(iv["shapes"], list), f"I{idx}: shapes must be a list")
        for s in iv["shapes"]:
            raw_pts = s["pts"]
            require(isinstance(raw_pts, list), f"I{idx}: pts must be a list")
            pt_list: list[tuple[int, int]] = []
            for p in raw_pts:
                require(
                    isinstance(p, list) and len(p) == 2 and is_exact_int(p[0]) and is_exact_int(p[1]),
                    f"I{idx}: invalid shape point {p!r}",
                )
                pt_list.append((p[0], p[1]))
            pts = tuple(sorted(pt_list))
            ci = s["c_int"]
            require(is_exact_int(ci) and ci > 0, f"I{idx}: non-positive c_int")
            require(len(set(pts)) == len(raw_pts), f"I{idx}: duplicate point in shape")
            require(2 <= len(pts) <= 16, f"I{idx}: bad shape size")
            require(min(p[0] for p in pts) == 0 and min(p[1] for p in pts) == 0, f"I{idx}: unnormalized shape")
            require(max(p[0] for p in pts) <= 3 and max(p[1] for p in pts) <= 3, f"I{idx}: shape > 4x4")
            canon = d4_orientations(pts)[0]
            require(pts == canon and pts not in seen_sh, f"I{idx}: non-canonical or duplicate shape")
            seen_sh.add(pts)
            shapes.append((pts, ci))
        require(len(shapes) >= 1, f"I{idx}: no shapes")

        # Exact set of canonical pair displacements occurring in active shapes.
        req_disps = sorted({
            (min(abs(pts[a][0] - pts[b][0]), abs(pts[a][1] - pts[b][1])),
             max(abs(pts[a][0] - pts[b][0]), abs(pts[a][1] - pts[b][1])))
            for pts, _ in shapes
            for a in range(len(pts))
            for b in range(a + 1, len(pts))
        })
        req_keys = {f"D{dx}{dy}" for dx, dy in req_disps}
        require(set(iv["pairs"].keys()) == req_keys,
                f"I{idx}: pair key mismatch {set(iv['pairs'].keys())} != {req_keys}")

        iv_leaves = 0
        iv_fkg = 0
        iv_cms = 0
        iv_min_slack: int | None = None
        for dx, dy in req_disps:
            pn = f"D{dx}{dy}"
            nl, nf, nc, ms = verify_pair_tree(pn, dx, dy, iv["pairs"][pn], shapes, c_shift, ba, bb, eps)
            iv_leaves += nl
            iv_fkg += nf
            iv_cms += nc
            if nl > nf and (iv_min_slack is None or ms < iv_min_slack):
                iv_min_slack = ms
        grand_leaves += iv_leaves
        grand_fkg += iv_fkg
        grand_cms += iv_cms

        # Step 3: r=3 diamond W_G vs W_0 comparison at beta_a.
        k_ints = iv["K_int"]
        require(isinstance(k_ints, list) and len(k_ints) == 6, f"I{idx}: need 6 K_int")
        require(all(is_exact_int(k) and k > 0 for k in k_ints), f"I{idx}: K_int must be positive ints")
        k_fracs = [Fraction(k, k_den) for k in k_ints]
        w0_lo, w0_hi = d3.logW0_iv(k_fracs)
        if len(shapes) == 1 and shapes[0][0] == ((0, 0), (0, 1)):
            # Pure-NN interval: c_NN * phi_{u,v} = c_NN/2 + (c_NN/2) s_u s_v, so
            # K_i <= beta_a + c_NN/2 follows directly by GKS-II (R = 0).
            k_bound = ba + Fraction(shapes[0][1], 1 << (c_shift + 1))
            require(all(k <= k_bound for k in k_fracs), f"I{idx}: pure-NN K exceeds beta_a + c_NN/2")
            dd_label = "r3=GKS-II(K<=ba+c_NN/2)"
        else:
            g_lo, g_hi = d3.logWG_iv(ba, shapes, c_shift)
            min_dd = d3.verify_supermodular_diff(g_lo, g_hi, w0_lo, w0_hi)
            dd_label = f"min_r3_dd>={fmt_dec(min_dd, 10)}"

        # Step 4: 32-term CDC supercriticality on 18-vertex torus Z^2 / span((3,3),(3,-3)).
        cdc_lo, _ = d3.cdc_margin_iv(w0_lo, w0_hi)
        require(cdc_lo > 0, f"I{idx}: CDC margin not strictly positive: {fmt_dec(cdc_lo, 12)}")

        # Collar factor alpha_a >= min(1, atanh(tanh(ba)^(COLLAR_R+9)) / (3 * max(K))).
        # Since atanh(u) >= u for u in [0, 1), use tanh(ba)^18 / (3 * max(K)) as a lower bound.
        e2_lo, _ = exp_frac_iv(2 * ba, P)
        require(e2_lo > ONE, f"I{idx}: exp(2*beta_a) lower bound not > 1")
        # tanh(ba) = (e^{2 ba} - 1) / (e^{2 ba} + 1) >= (e2_lo - 1) / (e2_lo + 1) (strictly increasing).
        th_lo = div_lo((e2_lo - ONE) << P, e2_lo + ONE)
        th_pow = ONE
        for _ in range(COLLAR_R + 9):
            th_pow = (th_pow * th_lo) >> P
        _, kmax_hi = frac_to_iv(3 * max(k_fracs), P)
        al_lo = min(ONE, div_lo(th_pow << P, kmax_hi))
        require(al_lo > 0, f"I{idx}: collar factor underflow")
        if alpha_min_lo is None or al_lo < alpha_min_lo:
            alpha_min_lo = al_lo

        ba_s = fmt_frac_exact(ba, 4)
        bb_s = fmt_frac_exact(bb, 4)
        sl_s = fmt_dec(iv_min_slack if iv_min_slack is not None else 0, 10)
        print(
            f"  [OK] I{idx} [{ba_s}, {bb_s}] (eps={eps}): shapes={len(shapes):2d}, pairs={len(req_disps)}, "
            f"leaves={iv_leaves:5d} (fkg={iv_fkg}), uniq_cms={iv_cms:5d}, "
            f"min_bb_slack>={sl_s}, {dd_label}, cdc_margin>={fmt_dec(cdc_lo, 10)}"
        )

    require(alpha_min_lo is not None and alpha_min_lo > 0, "alpha_min missing")
    print(
        f"  Totals: leaves={grand_leaves} (fkg={grand_fkg}), uniq_cms={grand_cms}, "
        f"r=3 unique dd rows={len(d3.dd_tuples)} (covering 67584 triples/interval), "
        f"collar alpha_min >= {fmt_dec(alpha_min_lo, 12)}"
    )

    # 4. Negative controls.
    print("\n[4] Negative controls:")
    run_negative_controls(cert, d3)

    print(
        f"\nALL CHECKS PASSED: translation-symmetry breaking certified for all "
        f"beta >= {b0.numerator}/{b0.denominator} (and [beta_1, inf) via beta_1 > beta_c(2))."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
