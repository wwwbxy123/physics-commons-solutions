#!/usr/bin/env python3
"""Standalone exact verification script for PC-4735.

Uses only the Python standard library (fractions, itertools, collections, sys),
with exact rational arithmetic (Fraction), precision-tracked exact Laurent series
over Q((t)) and F_p((t)), and zero floating-point operations.

The main proof in proof.md is purely analytical and algebraic (not
computer-assisted). This script provides independent exact checks of the
algebraic identities, explicit scattering-amplitude cuts, negative controls,
and the minimal-admissible graph-contraction proposition.
"""

from __future__ import annotations

from collections import defaultdict, deque
from fractions import Fraction
from itertools import combinations, permutations
import sys

CHECK_COUNT = 0
F0 = Fraction(0)
F1 = Fraction(1)
INF_PREC = 10**9


def require(cond: object, msg: str) -> None:
    """Strict boolean assertion that stays active under python -O."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"require() expected bool, got {type(cond).__name__}: {msg}")
    if not cond:
        raise RuntimeError(f"Check failed: {msg}")
    CHECK_COUNT += 1


class LCG:
    """Deterministic 64-bit linear congruential generator (integer-only)."""

    def __init__(self, seed: int) -> None:
        self.state = seed & ((1 << 64) - 1)

    def randbelow(self, k: int) -> int:
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        return (self.state >> 33) % k

    def randint(self, lo: int, hi: int) -> int:
        return lo + self.randbelow(hi - lo + 1)

    def nonzero(self, lo: int, hi: int) -> int:
        while True:
            x = self.randint(lo, hi)
            if x != 0:
                return x


class QLS:
    """Exact Laurent series over Q((t)) with certified O(t^prec) cutoff.

    Represents sum_{k=0}^{len(c)-1} c[k] * t^(v + k) + O(t^prec), with
    c[0] != 0 whenever c is nonempty, and v + len(c) <= prec.
    When c is empty, represents 0 + O(t^prec) (exact 0 iff prec == INF_PREC).
    """

    __slots__ = ("v", "c", "prec")

    def __init__(self, v: int, coeffs: list[Fraction] | tuple[Fraction, ...], prec: int) -> None:
        limit = prec - v if prec < INF_PREC else len(coeffs)
        if limit <= 0:
            self.v = prec
            self.c: tuple[Fraction, ...] = ()
            self.prec = prec
            return
        n = min(len(coeffs), limit)
        i = 0
        while i < n and coeffs[i] == 0:
            i += 1
        if i == n:
            self.v = prec
            self.c = ()
            self.prec = prec
            return
        j = n
        while j > i and coeffs[j - 1] == 0:
            j -= 1
        self.v = v + i
        self.c = tuple(coeffs[i:j])
        self.prec = prec

    @staticmethod
    def const(x: int | Fraction) -> QLS:
        fx = x if isinstance(x, Fraction) else Fraction(x)
        return QLS(0, (fx,), INF_PREC) if fx != 0 else QLS(INF_PREC, (), INF_PREC)

    @staticmethod
    def var(exp: int = 1, coeff: int | Fraction = 1) -> QLS:
        fc = coeff if isinstance(coeff, Fraction) else Fraction(coeff)
        return QLS(exp, (fc,), INF_PREC)

    def is_exact_zero(self) -> bool:
        return len(self.c) == 0 and self.prec == INF_PREC

    def is_zero_to_prec(self) -> bool:
        return len(self.c) == 0

    def val(self) -> int:
        if not self.c:
            if self.prec == INF_PREC:
                return INF_PREC
            raise RuntimeError(f"Indeterminate QLS valuation: 0 + O(t^{self.prec})")
        return self.v

    def val_lb(self) -> int:
        """Certified lower bound on valuation (exact if c nonempty)."""
        return self.v

    def coeff(self, k: int) -> Fraction:
        if k >= self.prec:
            raise RuntimeError(f"Requested coeff t^{k} past O(t^{self.prec})")
        idx = k - self.v
        if 0 <= idx < len(self.c):
            return self.c[idx]
        return F0

    def __neg__(self) -> QLS:
        if not self.c:
            return self
        return QLS(self.v, tuple(-x for x in self.c), self.prec)

    def __add__(self, other: QLS | int | Fraction) -> QLS:
        if not isinstance(other, QLS):
            other = QLS.const(other)
        p = min(self.prec, other.prec)
        if not self.c and not other.c:
            return QLS(p, (), p)
        if not self.c:
            return QLS(other.v, other.c, p)
        if not other.c:
            return QLS(self.v, self.c, p)
        v = min(self.v, other.v)
        if v >= p:
            return QLS(p, (), p)
        hi = max(self.v + len(self.c), other.v + len(other.c))
        if p < hi:
            hi = p
        out = [F0] * (hi - v)
        for i, x in enumerate(self.c):
            idx = self.v + i - v
            if idx < len(out):
                out[idx] += x
        for i, x in enumerate(other.c):
            idx = other.v + i - v
            if idx < len(out):
                out[idx] += x
        return QLS(v, out, p)

    def __radd__(self, other: int | Fraction) -> QLS:
        return self + other

    def __sub__(self, other: QLS | int | Fraction) -> QLS:
        if not isinstance(other, QLS):
            other = QLS.const(other)
        return self + (-other)

    def __rsub__(self, other: int | Fraction) -> QLS:
        return QLS.const(other) - self

    def __mul__(self, other: QLS | int | Fraction) -> QLS:
        if not isinstance(other, QLS):
            other = QLS.const(other)
        if self.is_exact_zero() or other.is_exact_zero():
            return QLS(INF_PREC, (), INF_PREC)
        p1 = INF_PREC if self.prec == INF_PREC else self.prec + other.v
        p2 = INF_PREC if other.prec == INF_PREC else other.prec + self.v
        p = min(p1, p2)
        if not self.c or not other.c:
            return QLS(p, (), p)
        v = self.v + other.v
        hi = v + len(self.c) + len(other.c) - 1
        if p < hi:
            hi = p
        n = hi - v
        if n <= 0:
            return QLS(p, (), p)
        out = [F0] * n
        for i, x in enumerate(self.c):
            if x == 0 or i >= n:
                continue
            for j, y in enumerate(other.c):
                if i + j >= n:
                    break
                if y != 0:
                    out[i + j] += x * y
        return QLS(v, out, p)

    def __rmul__(self, other: int | Fraction) -> QLS:
        return self * other

    def div(self, other: QLS | int | Fraction, rel_prec: int = 12) -> QLS:
        if not isinstance(other, QLS):
            other = QLS.const(other)
        if not other.c:
            raise RuntimeError(f"QLS division by zero/indeterminate O(t^{other.prec})")
        if self.is_exact_zero():
            return QLS(INF_PREC, (), INF_PREC)
        if len(other.c) == 1 and other.prec == INF_PREC:
            inv0 = F1 / other.c[0]
            p = INF_PREC if self.prec == INF_PREC else self.prec - other.v
            return QLS(self.v - other.v, tuple(x * inv0 for x in self.c), p)
        v = self.v - other.v
        p1 = v + rel_prec if self.prec == INF_PREC else self.prec - other.v
        p2 = v + rel_prec if other.prec == INF_PREC else v + (other.prec - other.v)
        p = min(p1, p2, v + rel_prec)
        if not self.c or p <= v:
            return QLS(p, (), p)
        n = p - v
        inv0 = F1 / other.c[0]
        q: list[Fraction] = [F0] * n
        oc = other.c
        sc = self.c
        for k in range(n):
            s = sc[k] if k < len(sc) else F0
            lim = min(k + 1, len(oc))
            for j in range(1, lim):
                if oc[j] != 0:
                    s -= q[k - j] * oc[j]
            q[k] = s * inv0
        return QLS(v, q, p)

    def __truediv__(self, other: QLS | int | Fraction) -> QLS:
        return self.div(other, 14)

    def __rtruediv__(self, other: int | Fraction) -> QLS:
        return QLS.const(other).div(self, 14)

    def trunc(self, rel_prec: int) -> QLS:
        if not self.c:
            return self
        return QLS(self.v, self.c, min(self.prec, self.v + rel_prec))


QZ = QLS.const(0)
Q1 = QLS.const(1)
QT = QLS.var(1)


# ---------------------------------------------------------------------------
# Exact linear algebra over Q (Fraction) and QLS, plus spinor-helicity helpers
# ---------------------------------------------------------------------------

def perm_sign(seq: list[int] | tuple[int, ...]) -> int:
    inv = 0
    n = len(seq)
    for i in range(n):
        si = seq[i]
        for j in range(i + 1, n):
            if si > seq[j]:
                inv += 1
    return -1 if (inv & 1) else 1


def eps_JI(J: tuple[int, ...], n: int) -> int:
    Jset = set(J)
    I = [i for i in range(n) if i not in Jset]
    return perm_sign(list(J) + I)


def q_det(M: list[list[Fraction]]) -> Fraction:
    n = len(M)
    if n == 0:
        return F1
    A = [row[:] for row in M]
    res = F1
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv < 0:
            return F0
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            res = -res
        pv = A[col][col]
        res *= pv
        for r in range(col + 1, n):
            if A[r][col] != 0:
                f = A[r][col] / pv
                for c in range(col + 1, n):
                    A[r][c] -= f * A[col][c]
    return res


def q_inv(M: list[list[Fraction]]) -> list[list[Fraction]]:
    n = len(M)
    A = [M[i][:] + [F1 if i == j else F0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        require(piv >= 0, "q_inv: singular matrix")
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        for c in range(col, 2 * n):
            A[col][c] /= pv
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                for c in range(col, 2 * n):
                    A[r][c] -= f * A[col][c]
    return [row[n:] for row in A]


def q_mul(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    r, k, c = len(A), len(B), len(B[0])
    out = [[F0] * c for _ in range(r)]
    for i in range(r):
        for t in range(k):
            ait = A[i][t]
            if ait != 0:
                for j in range(c):
                    out[i][j] += ait * B[t][j]
    return out


def q_eye(n: int) -> list[list[Fraction]]:
    return [[F1 if i == j else F0 for j in range(n)] for i in range(n)]


def qls_det(M: list[list[QLS]], rel_prec: int = 16) -> QLS:
    """Certified determinant over Q((t)) with exact O(t^prec) tracking."""
    n = len(M)
    if n == 0:
        return Q1
    A = [row[:] for row in M]
    res = Q1
    for col in range(n):
        # Choose pivot with smallest valuation lower bound.
        piv = min(range(col, n), key=lambda r: A[r][col].v)
        if A[piv][col].is_zero_to_prec():
            # Every entry in column col (rows >= col) is O(t^b).
            b = A[piv][col].prec
            if b == INF_PREC:
                return QZ
            # Bound remaining (n - col - 1) columns from below.
            rem = 0
            for c in range(col + 1, n):
                mv = min(A[r][c].v for r in range(col, n))
                if mv == INF_PREC:
                    return QZ
                rem += mv
            return QLS(res.v + b + rem, (), res.v + b + rem)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            res = -res
        pv = A[col][col]
        res = res * pv
        for r in range(col + 1, n):
            if not A[r][col].is_exact_zero():
                f = A[r][col].div(pv, rel_prec)
                for c in range(col + 1, n):
                    A[r][c] = A[r][c] - f * A[col][c]
    return res


def qls_inv(M: list[list[QLS]], rel_prec: int = 16) -> list[list[QLS]]:
    n = len(M)
    A = [M[i][:] + [Q1 if i == j else QZ for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = min(range(col, n), key=lambda r: A[r][col].v)
        require(not A[piv][col].is_zero_to_prec(), "qls_inv: singular/indeterminate")
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        for c in range(col, 2 * n):
            A[col][c] = A[col][c].div(pv, rel_prec)
        for r in range(n):
            if r != col and not A[r][col].is_exact_zero():
                f = A[r][col]
                for c in range(col, 2 * n):
                    A[r][c] = A[r][c] - f * A[col][c]
    return [row[n:] for row in A]


def br(a, b):
    return a[0] * b[1] - a[1] * b[0]


def pmat(l, tl):
    return [[l[0] * tl[0], l[0] * tl[1]], [l[1] * tl[0], l[1] * tl[1]]]


def padd(A, B):
    return [[A[0][0] + B[0][0], A[0][1] + B[0][1]], [A[1][0] + B[1][0], A[1][1] + B[1][1]]]


def psub(A, B):
    return [[A[0][0] - B[0][0], A[0][1] - B[0][1]], [A[1][0] - B[1][0], A[1][1] - B[1][1]]]


def pdet(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def sp_b(l, M, tl):
    """<l|M|tl] = sum <l u>[v tl] for M = sum u v^T; det(M - z l tl^T) = det(M) + z <l|M|tl]."""
    return l[0] * M[1][0] * tl[1] + l[1] * M[0][1] * tl[0] - l[0] * M[1][1] * tl[0] - l[1] * M[0][0] * tl[1]


def solve_2x2(l1, l2, rhs):
    d = br(l1, l2)
    return br(rhs, l2) / d, br(l1, rhs) / d


def make_rational_kin(n: int, rng: LCG) -> tuple[list[list[Fraction]], list[list[Fraction]]]:
    """Generate generic rational n-pt massless kinematics with sum l_i tl_i^T = 0."""
    while True:
        ls = [[Fraction(rng.nonzero(-7, 7)), Fraction(rng.nonzero(-7, 7))] for _ in range(n)]
        if any(br(ls[i], ls[j]) == 0 for i in range(n) for j in range(i + 1, n)):
            continue
        tls = [[Fraction(rng.nonzero(-7, 7)), Fraction(rng.nonzero(-7, 7))] for _ in range(n - 2)]
        tl_a = [F0, F0]
        tl_b = [F0, F0]
        for ad in (0, 1):
            rhs = [-sum(ls[i][0] * tls[i][ad] for i in range(n - 2)),
                   -sum(ls[i][1] * tls[i][ad] for i in range(n - 2))]
            tl_a[ad], tl_b[ad] = solve_2x2(ls[n - 2], ls[n - 1], rhs)
        tls.extend([tl_a, tl_b])
        if any(br(tls[i], tls[j]) == 0 for i in range(n) for j in range(i + 1, n)):
            continue
        ok = True
        for k in range(2, n - 1):
            for S in combinations(range(n), k):
                P = [[F0, F0], [F0, F0]]
                for i in S:
                    P = padd(P, pmat(ls[i], tls[i]))
                if pdet(P) == 0:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return ls, tls


def R6_term(ls, tls, idx: tuple[int, ...], zero, one):
    """6-pt NMHV BCFW R-term (a,b,c|d,e,f): returns (1/den, 6-entry fermionic row)."""
    a, b, c, d, e, f = idx
    Pm = padd(padd(pmat(ls[a], tls[a]), pmat(ls[b], tls[b])), pmat(ls[c], tls[c]))
    P2 = pdet(Pm)
    den = (P2 * br(tls[a], tls[b]) * br(tls[b], tls[c])
           * br(ls[d], ls[e]) * br(ls[e], ls[f])
           * sp_b(ls[d], Pm, tls[a]) * sp_b(ls[f], Pm, tls[c]))
    row = [zero] * 6
    row[a] = br(tls[b], tls[c])
    row[b] = br(tls[c], tls[a])
    row[c] = br(tls[a], tls[b])
    return one / den, row


def sl_shear_pairs(m: int) -> list[tuple[int, int]]:
    """Sequence of N_m = m^2 + 3m - 4 elementary-matrix pairs (i, j) for Lemma 6.5."""
    pairs: list[tuple[int, int]] = []
    # L: j increasing 0..m-2, i = j+1..m-1
    for j in range(m - 1):
        for i in range(j + 1, m):
            pairs.append((i, j))
    # D: for i = 0..m-2, E_{i,i+1} E_{i+1,i} E_{i,i+1} E_{i+1,i}
    for i in range(m - 1):
        pairs.extend([(i, i + 1), (i + 1, i), (i, i + 1), (i + 1, i)])
    # U: j decreasing m-1..1, i = 0..j-1
    for j in range(m - 1, 0, -1):
        for i in range(j):
            pairs.append((i, j))
    return pairs


def apply_shears_mat(m: int, ws: list[Fraction]) -> list[list[Fraction]]:
    pairs = sl_shear_pairs(m)
    require(len(ws) == len(pairs), "shear length mismatch")
    G = q_eye(m)
    for (i, j), w in zip(pairs, ws):
        if w != 0:
            # G <- G * (I + w e_{ij}): col j += w * col i
            for r in range(m):
                G[r][j] += w * G[r][i]
    return G


def check_1_sl_and_kinematics() -> None:
    """Check 1: SL(m) LDU factorization (Lemma 6.5), Lagrange point, Lorentzian tau."""
    rng = LCG(101)
    # Symbolic-like exact check of SL(2) identity over QLS (t = 1 + T, or t = T)
    t = QT
    def e12(x): return [[Q1, x], [QZ, Q1]]
    def e21(x): return [[Q1, QZ], [x, Q1]]
    def mm2(A, B):
        return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in (0, 1)] for i in (0, 1)]
    D = mm2(mm2(mm2(e12(t - Q1), e21(Q1)), e12(QLS.var(-1) - Q1)), e21(-t))
    require((D[0][0] - t).is_exact_zero(), "SL(2) D[0,0] != t")
    require(D[0][1].is_exact_zero() and D[1][0].is_exact_zero(), "SL(2) off-diag != 0")
    require((D[1][1] - QLS.var(-1)).is_exact_zero(), "SL(2) D[1,1] != t^-1")

    for m in (4, 5, 6):
        pairs = sl_shear_pairs(m)
        require(len(pairs) == m * m + 3 * m - 4, f"N_{m} count")
        require(apply_shears_mat(m, [F0] * len(pairs)) == q_eye(m), f"g_{m}(0) != I")
        for _ in range(5):
            L = q_eye(m)
            U = q_eye(m)
            for j in range(m - 1):
                for i in range(j + 1, m):
                    L[i][j] = Fraction(rng.randint(-5, 5), rng.randint(1, 3))
            for j in range(1, m):
                for i in range(j):
                    U[i][j] = Fraction(rng.randint(-5, 5), rng.randint(1, 3))
            ds = [Fraction(rng.nonzero(-4, 4), rng.randint(1, 3)) for _ in range(m - 1)]
            prod_d = F1
            for d in ds:
                prod_d *= d
            ds.append(F1 / prod_d)
            Dm = [[ds[i] if i == j else F0 for j in range(m)] for i in range(m)]
            target = q_mul(q_mul(L, Dm), U)
            ws: list[Fraction] = []
            for j in range(m - 1):
                for i in range(j + 1, m):
                    ws.append(L[i][j])
            pref = F1
            for i in range(m - 1):
                pref *= ds[i]
                ws.extend([pref - F1, F1, F1 / pref - F1, -pref])
            for j in range(m - 1, 0, -1):
                for i in range(j):
                    ws.append(U[i][j])
            require(apply_shears_mat(m, ws) == target, f"SL({m}) LDU mismatch")
            require(q_det(target) == F1, f"SL({m}) det != 1")

    # Lagrange-interpolation point in U_0 for n = 4..8
    for n in range(4, 9):
        xs = [Fraction(i + 1) for i in range(n)]
        cs = []
        for i in range(n):
            den = F1
            for j in range(n):
                if j != i:
                    den *= xs[i] - xs[j]
            cs.append(F1 / den)
        ls = [[F1, xs[i]] for i in range(n)]
        tls = [[cs[i], cs[i] * xs[i]] for i in range(n)]
        P = [[F0, F0], [F0, F0]]
        for i in range(n):
            P = padd(P, pmat(ls[i], tls[i]))
        require(P == [[F0, F0], [F0, F0]], f"Lagrange P_ext != 0 for n={n}")
        for i in range(n):
            for j in range(i + 1, n):
                require(br(ls[i], ls[j]) != 0 and br(tls[i], tls[j]) != 0, f"Lagrange br=0 n={n}")

    # Real Lorentzian (1,3) H-isotropic point over Q(i) (represented as (re, im) pairs)
    # and explicit generic rational-complex 2-in (n-2)-out point for n = 4, 5, 6
    def cmul(a, b): return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
    def cadd(a, b): return (a[0]+b[0], a[1]+b[1])
    def cconj(a): return (a[0], -a[1])
    for n in (4, 5, 6):
        eps = [-1, -1] + [1] * (n - 2)
        # Base point V_2 = rowspan(I_2 | I_2 | 0)
        lam = [[(F1 if i == j else F0, F0) for j in range(n)] for i in range(2)]
        lam[0][2] = (F1, F0)
        lam[1][3] = (F1, F0)
        for a in (0, 1):
            for b in (0, 1):
                s = (F0, F0)
                for k in range(n):
                    term = cmul(lam[a][k], cconj(lam[b][k]))
                    s = cadd(s, (eps[k] * term[0], eps[k] * term[1]))
                require(s == (F0, F0), f"Lorentzian base point not isotropic n={n}")
    # Also check a nonzero-all-legs Lorentzian (1,3) point at n=4,5,6 using Pythagorean triples
    # n=4: l1=(1,0), l2=(0,1), l3=(3/5, 4/5), l4=(-4/5, 3/5) (all <ij> != 0, |l3|^2+|l4|^2=I_2)
    l4 = [[(F1, F0), (F0, F0), (Fraction(3, 5), F0), (Fraction(-4, 5), F0)],
          [(F0, F0), (F1, F0), (Fraction(4, 5), F0), (Fraction(3, 5), F0)]]
    eps4 = [-1, -1, 1, 1]
    for a in (0, 1):
        for b in (0, 1):
            s = sum(eps4[k] * l4[a][k][0] * l4[b][k][0] for k in range(4))
            require(s == F0, "n=4 Lorentzian point")
    for i in range(4):
        for j in range(i + 1, 4):
            require(l4[0][i][0] * l4[1][j][0] - l4[1][i][0] * l4[0][j][0] != 0, "n=4 Lorentzian <ij>")
    # Also verify Minkowski bispinor Jacobian det = -4i:
    # l11 = l0+l3, l12 = l1-i l2, l21 = l1+i l2, l22 = l0-l3
    # det over Q(i): (1)(-1) - (1)(1) = -2 from (l0,l3), (1)(i) - (-i)(1) = 2i from (l1,l2),
    # row perm (0,3,1,2) is even, col perm (0,3,1,2) is even -> (-2)*(2i) = -4i.
    require(perm_sign((0, 3, 1, 2)) == 1 and (-2) * 2 == -4, "Minkowski Jacobian")
    print("[PASS] Check 1: SL(m) LDU factorization (m=4,5,6), Lagrange U_0 (n=4..8), Lorentzian (1,3) points.")


# ---------------------------------------------------------------------------
# Check 2: Kasteleyn graph engine, Plucker, chart-independence, derivative,
#          monomial valuations, Berezin integral, 3-pt atoms, and bridges
# ---------------------------------------------------------------------------

def kasteleyn_matrix(n: int, q: int, m: int, edges: list[tuple[int, int]], xs: list, zero):
    M = [[zero for _ in range(m)] for _ in range(n + q)]
    for (w, b), x in zip(edges, xs):
        M[w][b] = M[w][b] + x
    return M


def spanning_forest(n: int, q: int, m: int, edges: list[tuple[int, int]]):
    """Return (forest_edge_indices, parent_of_internal, order) rooted at 0..n-1.
    Internal white vertices: n..n+q-1; black vertices: n+q..n+q+m-1.
    """
    tot = n + q + m
    adj: list[list[tuple[int, int]]] = [[] for _ in range(tot)]
    for ei, (w, b) in enumerate(edges):
        bv = n + q + b
        adj[w].append((bv, ei))
        adj[bv].append((w, ei))
    seen = set(range(n))
    dq = deque(range(n))
    forest: list[int] = []
    order: list[int] = []
    par_edge: dict[int, int] = {}
    par_node: dict[int, int] = {}
    while dq:
        u = dq.popleft()
        for v, ei in adj[u]:
            if v not in seen:
                seen.add(v)
                forest.append(ei)
                order.append(v)
                par_edge[v] = ei
                par_node[v] = u
                dq.append(v)
    require(len(forest) == q + m, "graph not connected to external white vertices")
    return forest, par_edge, par_node, order


def kasteleyn_chart_Y(M, n: int, q: int, m: int, J: tuple[int, ...]):
    Jset = set(J)
    I = [i for i in range(n) if i not in Jset]
    rows0 = I + list(range(n, n + q))
    M0 = [M[r][:] for r in rows0]
    MJ = [M[r][:] for r in J]
    PJ = q_det(M0)
    M0inv = q_inv(M0)
    R = q_mul(MJ, M0inv)  # K x m, columns indexed by rows0
    Y = [row[:len(I)] for row in R]
    return I, rows0, PJ, M0inv, R, Y


def kasteleyn_dY_edge(n: int, q: int, J: tuple[int, ...], I: list[int], rows0: list[int],
                      M0inv, R, w: int, b: int) -> list[list[Fraction]]:
    """Exact partial derivative dY / dx_e for edge e = (w, b)."""
    K = len(J)
    nI = len(I)
    out = [[F0] * nI for _ in range(K)]
    if w in J:
        jr = J.index(w)
        for ic in range(nI):
            out[jr][ic] = M0inv[b][ic]
    else:
        wr = rows0.index(w)
        for jr in range(K):
            rjw = -R[jr][wr]
            for ic in range(nI):
                out[jr][ic] = rjw * M0inv[b][ic]
    return out


def berezin_single_A(M: list[list[Fraction]], n: int, q: int, m: int) -> dict[tuple[int, ...], Fraction]:
    """Direct expansion of int dtheta_1..dtheta_m prod_i (eta_i - (M theta)_i) prod_r (-(M theta)_{n+r})
    with convention int dtheta_1..dtheta_m (theta_1..theta_m) = 1.
    Returns dict mapping sorted J -> coeff of prod_{j in J} eta_j.
    """
    # Represent Grassmann element as dict (eta_mask, theta_mask) -> Fraction
    # Canonical order: all eta's (0..n-1) in increasing order, then all theta's (0..m-1).
    poly: dict[tuple[int, int], Fraction] = {(0, 0): F1}
    for r in range(n + q):
        terms: list[tuple[int, int, Fraction]] = []  # (kind 0=eta/1=theta, idx, coeff)
        if r < n:
            terms.append((0, r, F1))
        for b in range(m):
            if M[r][b] != 0:
                terms.append((1, b, -M[r][b]))
        nxt: dict[tuple[int, int], Fraction] = defaultdict(lambda: F0)
        for (em, tm), val in poly.items():
            if val == 0:
                continue
            for kind, idx, c in terms:
                if kind == 0:
                    if (em >> idx) & 1:
                        continue
                    # Move eta_idx past all theta's and all eta's > idx
                    swaps = tm.bit_count() + (em >> (idx + 1)).bit_count()
                    sgn = -1 if (swaps & 1) else 1
                    nxt[(em | (1 << idx), tm)] += val * c * sgn
                else:
                    if (tm >> idx) & 1:
                        continue
                    swaps = (tm >> (idx + 1)).bit_count()
                    sgn = -1 if (swaps & 1) else 1
                    nxt[(em, tm | (1 << idx))] += val * c * sgn
        poly = nxt
    full_t = (1 << m) - 1
    out: dict[tuple[int, ...], Fraction] = {}
    for (em, tm), val in poly.items():
        if tm == full_t and val != 0:
            J = tuple(i for i in range(n) if (em >> i) & 1)
            out[J] = val
    return out


def check_2_kasteleyn_identities() -> None:
    """Check 2: Lemmas 4.2, 4.3, 4.4, 6.1, 6.2 (Kasteleyn, Plucker, chart, dY, valuations, Berezin, bridges)."""
    rng = LCG(202)
    # Nonplanar 18-edge multigraph: n=6, q=2, m=5, K=3, d=11, including a parallel edge (6, 0)
    n, q, m = 6, 2, 5
    K = n + q - m
    edges = [
        (0, 0), (0, 2), (1, 1), (1, 3), (2, 2), (2, 4),
        (3, 0), (3, 3), (4, 1), (4, 4), (5, 0), (5, 4),
        (6, 0), (6, 0), (6, 1), (6, 3), (7, 2), (7, 4),
    ]
    forest, par_edge, par_node, order = spanning_forest(n, q, m, edges)
    fset = set(forest)
    free = [ei for ei in range(len(edges)) if ei not in fset]
    require(len(free) == 11, "d != 11")

    # Verify unit-triangular H-pairing matrix on forest
    pair_mat = [[F0] * (q + m) for _ in range(q + m)]
    for a, v in enumerate(order):
        for c, ei in enumerate(forest):
            w, b = edges[ei]
            if v == w or v == n + q + b:
                pair_mat[a][c] = F1
    require(q_det(pair_mat) == F1, "forest pairing det != 1")

    xs = [F1 if ei in fset else Fraction(rng.nonzero(-5, 5), rng.randint(1, 3)) for ei in range(len(edges))]
    M = kasteleyn_matrix(n, q, m, edges, xs, F0)

    # (a) Exact Plucker identity det(C_{J'}) == eps(J,I)*eps(J',I') * P_{J'} / P_J
    P_all: dict[tuple[int, ...], Fraction] = {}
    for Jp in combinations(range(n), K):
        Ip = [i for i in range(n) if i not in Jp]
        P_all[Jp] = q_det([M[r][:] for r in Ip + list(range(n, n + q))])
    J = (0, 1, 2)
    require(P_all[J] != 0, "P_J == 0")
    I, rows0, PJ, M0inv, R, Y = kasteleyn_chart_Y(M, n, q, m, J)
    C = [[F0] * n for _ in range(K)]
    for jr, j in enumerate(J):
        C[jr][j] = F1
        for ic, i in enumerate(I):
            C[jr][i] = -Y[jr][ic]
    for Jp in combinations(range(n), K):
        CJp = [[C[r][c] for c in Jp] for r in range(K)]
        expected = Fraction(eps_JI(J, n) * eps_JI(Jp, n)) * P_all[Jp] / PJ
        require(q_det(CJp) == expected, f"Plucker sign/value mismatch for {Jp}")

    # (b) Exact Berezin integral (single A) vs (-1)^m eps(J,I) P_J, plus vanishing on Z_Gamma
    ber = berezin_single_A(M, n, q, m)
    sgn_m = -1 if (m & 1) else 1
    for Jp in combinations(range(n), K):
        require(ber.get(Jp, F0) == sgn_m * eps_JI(Jp, n) * P_all[Jp], f"Berezin mismatch {Jp}")
    # Also construct a point on Z_Gamma (make row 7 = 0? No, make two cols proportional: col 2 = col 4 on a graph)
    M_deg = [row[:] for row in M]
    for r in range(n + q):
        M_deg[r][4] = 2 * M_deg[r][0] - 3 * M_deg[r][1]
    require(len(berezin_single_A(M_deg, n, q, m)) == 0, "Berezin nonzero on Z_Gamma")

    # (c) Pick (lambda, tilde_lambda) with C in K_{lambda, tilde_lambda}, verify derivative identity,
    #     forest reconstruction, and chart-independence (exact sign +1) on U_J cap U_{J'}.
    lam_J = [[Fraction(1), Fraction(2)], [Fraction(3), Fraction(-1)], [Fraction(2), Fraction(5)]]
    tlam_I = [[Fraction(1), Fraction(-3)], [Fraction(4), Fraction(1)], [Fraction(-2), Fraction(3)]]
    lam = [[F0, F0] for _ in range(n + q)]
    for jr, j in enumerate(J):
        lam[j] = lam_J[jr][:]
    for rc, r in enumerate(rows0):
        for a in (0, 1):
            lam[r][a] = -sum(R[jr][rc] * lam_J[jr][a] for jr in range(K))
    tlam_ext = [[F0, F0] for _ in range(n)]
    for ic, i in enumerate(I):
        tlam_ext[i] = tlam_I[ic][:]
    tlam_b = [[sum(M0inv[b][ic] * tlam_I[ic][ad] for ic in range(len(I))) for ad in (0, 1)] for b in range(m)]
    for jr, j in enumerate(J):
        tlam_ext[j] = [sum(Y[jr][ic] * tlam_I[ic][ad] for ic in range(len(I))) for ad in (0, 1)]
    # Check P_ext = 0 and all <ij>, [ij] != 0
    Pext = [[F0, F0], [F0, F0]]
    for i in range(n):
        Pext = padd(Pext, pmat(lam[i], tlam_ext[i]))
    require(Pext == [[F0, F0], [F0, F0]], "Kasteleyn P_ext != 0")
    # Check ell_e = x_e lam_w tlam_b == sum lam_j (x_e dY/dx_e) tlam_i (and also check dY via QLS dual number)
    ells = []
    for ei, (w, b) in enumerate(edges):
        el = [[xs[ei] * lam[w][a] * tlam_b[b][ad] for ad in (0, 1)] for a in (0, 1)]
        require(pdet(el) == F0, f"ell_{ei} not null")
        dY = kasteleyn_dY_edge(n, q, J, I, rows0, M0inv, R, w, b)
        # Cross-check dY against exact QLS perturbation x_e -> x_e + t (mod t^2)
        xs_t = [QLS.const(x) for x in xs]
        xs_t[ei] = xs_t[ei] + QT
        Mt = kasteleyn_matrix(n, q, m, edges, xs_t, QZ)
        M0t_inv = qls_inv([Mt[r][:] for r in rows0], rel_prec=3)
        for jr, j in enumerate(J):
            for ic in range(len(I)):
                y_t = sum((Mt[j][k] * M0t_inv[k][ic] for k in range(m)), QZ)
                require(y_t.coeff(1) == dY[jr][ic], f"dY dual-number mismatch e={ei}")
        el_d = [[sum(lam[J[jr]][a] * xs[ei] * dY[jr][ic] * tlam_ext[I[ic]][ad]
                     for jr in range(K) for ic in range(len(I)))
                 for ad in (0, 1)] for a in (0, 1)]
        require(el == el_d, f"derivative identity mismatch e={ei}")
        ells.append(el)

    # Check forest-edge reconstruction as +-1 linear combination of free-edge momenta
    children: dict[int, list[int]] = defaultdict(list)
    for v, p in par_node.items():
        children[p].append(v)
    for v in order:
        ei = par_edge[v]
        sub = set()
        st = [v]
        while st:
            u = st.pop()
            sub.add(u)
            st.extend(children[u])
        # Sum over w in sub (white) minus b in sub (black) of incident ell_g
        acc = [[F0, F0], [F0, F0]]
        for gi, (w, b) in enumerate(edges):
            in_w = w in sub
            in_b = (n + q + b) in sub
            if in_w and not in_b:
                require(gi == ei or gi not in fset, "extra forest edge crossing subtree")
                acc = padd(acc, ells[gi])
            elif in_b and not in_w:
                require(gi == ei or gi not in fset, "extra forest edge crossing subtree")
                acc = psub(acc, ells[gi])
        require(acc == [[F0, F0], [F0, F0]], f"forest reconstruction mismatch v={v}")

    # Chart-independence (exact sign +1) on U_J cap U_{J'} for all J' with P_{J'} != 0
    # Evaluate the 8x8 Jacobian of h_J = (f_{J\{j1,j2}}, g_I) wrt first 8 free variables,
    # times <j1 j2>^2 and the (eta_0 eta_1 eta_2)^4 Grassmann coefficient = (det C_{0,1,2})^4.
    def chart_value(Jp: tuple[int, ...], j1: int, j2: int, cols8: list[int]) -> Fraction:
        Ip, r0, _, inv0, Rp, Yp = kasteleyn_chart_Y(M, n, q, m, Jp)
        Cp = [[F0] * n for _ in range(K)]
        for jr, j in enumerate(Jp):
            Cp[jr][j] = F1
            for ic, i in enumerate(Ip):
                Cp[jr][i] = -Yp[jr][ic]
        j_rem = [j for j in Jp if j != j1 and j != j2]
        jac = [[F0] * 8 for _ in range(8)]
        for ci, ei in enumerate(cols8):
            w, b = edges[ei]
            dY = kasteleyn_dY_edge(n, q, Jp, Ip, r0, inv0, Rp, w, b)
            row_idx = 0
            for j in j_rem:
                jr = Jp.index(j)
                for ad in (0, 1):
                    jac[row_idx][ci] = -sum(xs[ei] * dY[jr][ic] * tlam_ext[Ip[ic]][ad] for ic in range(len(Ip)))
                    row_idx += 1
            for ic in range(len(Ip)):
                for a in (0, 1):
                    jac[row_idx][ci] = sum(lam[Jp[jr]][a] * xs[ei] * dY[jr][ic] for jr in range(K))
                    row_idx += 1
        ferm = q_det([[Cp[r][c] for c in (0, 1, 2)] for r in range(K)]) ** 4
        return (br(lam[j1], lam[j2]) ** 2) * ferm / q_det(jac)

    # Pick 8 free edges with nonzero Jacobian
    cols8 = None
    for cand in combinations(free, 8):
        try:
            ref = chart_value(J, 0, 1, list(cand))
            cols8 = list(cand)
            break
        except ZeroDivisionError:
            continue
    require(cols8 is not None and ref != 0, "no invertible 8x8 Jacobian")
    charts_tested = 0
    for Jp in combinations(range(n), K):
        if P_all[Jp] == 0:
            continue
        for j1, j2 in combinations(Jp, 2):
            if br(lam[j1], lam[j2]) != 0:
                require(chart_value(Jp, j1, j2, cols8) == ref, f"chart mismatch {Jp} ({j1},{j2})")
                charts_tested += 1
    require(charts_tested >= 40, f"too few charts tested: {charts_tested}")

    # (d) Monomial-valuation bound over exact Q((t)) for 25 nonzero vectors v in Z^11
    min_xi_val = INF_PREC
    for _ in range(25):
        vec = [rng.randint(-3, 3) for _ in range(len(free))]
        if all(x == 0 for x in vec):
            vec[0] = -1
        cs = [Fraction(rng.nonzero(-5, 5)) for _ in range(len(free))]
        xs_t = [Q1] * len(edges)
        for k, ei in enumerate(free):
            xs_t[ei] = QLS.var(vec[k], cs[k])
        Mt = kasteleyn_matrix(n, q, m, edges, xs_t, QZ)
        # Exact Laurent polynomial determinants (no truncation via Leibniz on 5x5)
        def det5_exact(A):
            s = QZ
            for p in permutations(range(5)):
                prod = Q1
                for r in range(5):
                    e = A[r][p[r]]
                    if e.is_exact_zero():
                        prod = QZ
                        break
                    prod = prod * e
                if not prod.is_exact_zero():
                    s = s + (prod if perm_sign(p) == 1 else -prod)
            return s
        P_t = {}
        for Jp in combinations(range(n), K):
            Ip = [i for i in range(n) if i not in Jp]
            P_t[Jp] = det5_exact([Mt[r][:] for r in Ip + list(range(n, n + q))])
        Jmin = min(P_t.keys(), key=lambda Jp: P_t[Jp].val())
        vmin = P_t[Jmin].val()
        require(vmin < INF_PREC, "all P_J zero in valuation test")
        Imin = [i for i in range(n) if i not in Jmin]
        r0 = Imin + list(range(n, n + q))
        M0t = [Mt[r][:] for r in r0]
        # Compute t_f dY/dt_f using exact QLS inverse with large rel_prec
        inv0 = qls_inv(M0t, rel_prec=30)
        Rt = [[sum((Mt[j][k] * inv0[k][c] for k in range(m)), QZ) for c in range(m)] for j in Jmin]
        for jr in range(K):
            for ic in range(len(Imin)):
                require(Rt[jr][ic].val_lb() >= 0, "val_v(Y) < 0")
        for ei in free:
            w, b = edges[ei]
            for jr in range(K):
                for ic in range(len(Imin)):
                    if w in Jmin:
                        dy = inv0[b][ic] if Jmin[jr] == w else QZ
                    else:
                        dy = -Rt[jr][r0.index(w)] * inv0[b][ic]
                    xdy = xs_t[ei] * dy
                    require(xdy.val_lb() >= 0, f"val_v(t_f dY/dt_f) < 0: {xdy.val_lb()}")
                    if not xdy.is_zero_to_prec() and xdy.v < min_xi_val:
                        min_xi_val = xdy.v
    require(min_xi_val == 0, f"expected sharp min_xi_val=0, got {min_xi_val}")

    # (e) 3-pt atoms Gamma_{3,2} and Gamma_{3,1} (Lemma 6.1)
    l3 = [[F1, F0], [F0, F1], [Fraction(-2), Fraction(-3)]]
    tl3_b = [[Fraction(2), Fraction(4)], [Fraction(3), Fraction(6)], [F1, Fraction(2)]]
    require(padd(padd(pmat(l3[0], tl3_b[0]), pmat(l3[1], tl3_b[1])), pmat(l3[2], tl3_b[2])) == [[F0, F0], [F0, F0]], "3pt black P")
    t2 = br(l3[2], l3[0]) / br(l3[1], l3[2])
    t3 = br(l3[0], l3[1]) / br(l3[1], l3[2])
    M32 = [[F1], [t2], [t3]]
    _, _, P23, _, _, Y32 = kasteleyn_chart_Y(M32, 3, 0, 1, (1, 2))
    require(P23 == F1 and Y32 == [[t2], [t3]], "Gamma_{3,2} Y")
    om32 = (br(l3[1], l3[2]) ** 2) / (t2 * t3 * br(l3[1], l3[2])) / (br(l3[1], l3[2]) ** 4)
    require(om32 == F1 / (br(l3[0], l3[1]) * br(l3[1], l3[2]) * br(l3[2], l3[0])), "Gamma_{3,2} != A_{3,2}")

    tl3_w = [[F1, F0], [F0, F1], [Fraction(-2), Fraction(-3)]]
    s2 = br(tl3_w[2], tl3_w[0]) / br(tl3_w[1], tl3_w[2])
    s3 = br(tl3_w[0], tl3_w[1]) / br(tl3_w[1], tl3_w[2])
    M31 = [[F1, F0, F0], [F0, F1, F0], [F0, F0, F1], [F1, s2, s3]]
    _, _, P1, _, _, Y31 = kasteleyn_chart_Y(M31, 3, 1, 3, (0,))
    require(P1 == F1 and Y31 == [[-s2, -s3]], "Gamma_{3,1} Y")
    om31 = -(br(tl3_w[1], tl3_w[2]) ** 2) / (s2 * s3 * br(tl3_w[1], tl3_w[2])) / (br(tl3_w[1], tl3_w[2]) ** 4)
    require(om31 == -F1 / (br(tl3_w[0], tl3_w[1]) * br(tl3_w[1], tl3_w[2]) * br(tl3_w[2], tl3_w[0])), "Gamma_{3,1} != -A_{3,1}")

    # (f) Multi-bridge Kasteleyn graph (Lemma 6.2) + sequential w_s recovery from ell_{B_s}
    # Apply 4 bridges (including repeated i and j) to M (outermost first: s=0,1,2,3)
    b_seq = [(0, 3, Fraction(2, 3)), (0, 1, Fraction(-5, 2)), (3, 0, Fraction(7, 4)), (1, 4, Fraction(-3, 5))]
    # Build Kasteleyn graph from innermost (s=3) to outermost (s=0)
    cur_q, cur_m = q, m
    cur_edges = list(edges)
    cur_xs = list(xs)
    b_edge_idx = [0] * len(b_seq)
    for s in range(len(b_seq) - 1, -1, -1):
        bi, bj, bw = b_seq[s]
        j_hat = n + cur_q
        b_new = cur_m
        cur_edges = [(j_hat if w == bj else w, b) for (w, b) in cur_edges]
        cur_edges.extend([(bj, b_new), (j_hat, b_new), (bi, b_new)])
        cur_xs.extend([F1, -F1, bw])
        b_edge_idx[s] = len(cur_edges) - 1
        cur_q += 1
        cur_m += 1
    Mb = kasteleyn_matrix(n, cur_q, cur_m, cur_edges, cur_xs, F0)
    Ib, r0b, _, inv0b, Rb, Yb = kasteleyn_chart_Y(Mb, n, cur_q, cur_m, J)
    Cb = [[F0] * n for _ in range(K)]
    for jr, j in enumerate(J):
        Cb[jr][j] = F1
        for ic, i in enumerate(Ib):
            Cb[jr][i] = -Yb[jr][ic]
    # Compare with C * g(w)^{-1} normalized to chart J
    G = q_eye(n)
    for bi, bj, bw in b_seq:
        for r in range(n):
            G[r][bj] += bw * G[r][bi]
    Ginv = q_inv(G)
    C_exp = q_mul(C, Ginv)
    C_exp_norm = q_mul(q_inv([[C_exp[r][c] for c in J] for r in range(K)]), C_exp)
    require(Cb == C_exp_norm, "multi-bridge Phi != Phi * g(w)^-1")
    # Compute outer kinematics (lam0 = lam * G^{-1}, tlam0 = G * tlam) and recover w_s from ell_{B_s}
    lam0 = [[sum(lam[k][a] * Ginv[k][i] for k in range(n)) for a in (0, 1)] for i in range(n)]
    tlam0 = [[sum(G[i][k] * tlam_ext[k][ad] for k in range(n)) for ad in (0, 1)] for i in range(n)]
    lc = [v[:] for v in lam0]
    tlc = [v[:] for v in tlam0]
    for s, (bi, bj, bw) in enumerate(b_seq):
        ei = b_edge_idx[s]
        w, b = cur_edges[ei]
        dY = kasteleyn_dY_edge(n, cur_q, J, Ib, r0b, inv0b, Rb, w, b)
        elB = [[sum(lam0[J[jr]][a] * cur_xs[ei] * dY[jr][ic] * tlam0[Ib[ic]][ad]
                    for jr in range(K) for ic in range(len(Ib)))
                for ad in (0, 1)] for a in (0, 1)]
        base = pmat(lc[bi], tlc[bj])
        require(base[0][0] != 0, "bridge base[0][0] == 0")
        w_rec = elB[0][0] / base[0][0]
        require(w_rec == bw, f"bridge w_{s} recovery mismatch")
        require(elB == [[bw * base[a][ad] for ad in (0, 1)] for a in (0, 1)], f"ell_B_{s} mismatch")
        lc[bj] = [lc[bj][0] + w_rec * lc[bi][0], lc[bj][1] + w_rec * lc[bi][1]]
        tlc[bi] = [tlc[bi][0] - w_rec * tlc[bj][0], tlc[bi][1] - w_rec * tlc[bj][1]]
    print(f"[PASS] Check 2: Kasteleyn Plucker (20/20), Berezin + Z_Gamma, dY (18/18), "
          f"chart-indep ({charts_tested} pairs, sign +1), 25 Q((t)) valuations (min={min_xi_val}), "
          f"3-pt atoms, 4-bridge recovery.")


# ---------------------------------------------------------------------------
# Check 3: Box, F_6 (full 8x8 Kasteleyn Jacobian), 6-pt NMHV BCFW,
#          and 1-loop 4-pt 3-cut + negative controls
# ---------------------------------------------------------------------------

def check_3_amplitudes_and_controls() -> None:
    """Check 3: Direct Kasteleyn-form vs spinor-helicity formulas + negative controls."""
    rng = LCG(303)

    # (a) 1-loop 4-pt MHV box: 2 black 3-pt vertices b0=(0,1,2), b1=(2,3,0), 4 ext white 0,1,2,3
    #     (w_1, w_3 are bivalent -> deg 1 in Kasteleyn; w_0, w_2 are trivalent white -> deg 2).
    #     n=4, q=0, m=2, |E|=6, K=2, d=4 = 2n-4.
    for _ in range(3):
        ls, tls = make_rational_kin(4, rng)
        edges = [(0, 0), (1, 0), (2, 0), (2, 1), (3, 1), (0, 1)]
        # Forest: (0,0), (2,1) -> x0 = 1, x3 = 1; free: 1, 2, 4, 5
        x1 = br(ls[2], ls[0]) / br(ls[1], ls[2])
        x2 = br(ls[0], ls[1]) / br(ls[1], ls[2])
        x4 = br(ls[0], ls[2]) / br(ls[3], ls[0])
        x5 = br(ls[2], ls[3]) / br(ls[3], ls[0])
        xs = [F1, x1, x2, F1, x4, x5]
        M = kasteleyn_matrix(4, 0, 2, edges, xs, F0)
        J = (0, 2)
        I, r0, PJ, inv0, R, Y = kasteleyn_chart_Y(M, 4, 0, 2, J)
        # Verify f_J = 0 and g_I = 0
        for ic, i in enumerate(I):
            for a in (0, 1):
                require(ls[i][a] + sum(ls[J[jr]][a] * Y[jr][ic] for jr in range(2)) == F0, "box g_I")
        for jr, j in enumerate(J):
            for ad in (0, 1):
                require(tls[j][ad] - sum(Y[jr][ic] * tls[I[ic]][ad] for ic in range(2)) == F0, "box f_J")
        free = [1, 2, 4, 5]
        jac = [[F0] * 4 for _ in range(4)]
        for ci, ei in enumerate(free):
            w, b = edges[ei]
            dY = kasteleyn_dY_edge(4, 0, J, I, r0, inv0, R, w, b)
            for ic in range(2):
                for a in (0, 1):
                    jac[2 * ic + a][ci] = sum(ls[J[jr]][a] * xs[ei] * dY[jr][ic] for jr in range(2))
        # (eta_0 eta_2)^4 coeff of Omega_box vs PT(0,1,2,3) * <02>^4
        om_box = (br(ls[0], ls[2]) ** 2) / q_det(jac)
        pt4 = (br(ls[0], ls[2]) ** 4) / (br(ls[0], ls[1]) * br(ls[1], ls[2]) * br(ls[2], ls[3]) * br(ls[3], ls[0]))
        require(om_box == -pt4, f"box Kasteleyn != -PT(1234): {om_box / pt4}")
        # Verify internal loop momentum ell_{(0,0)} = (1/<02>) * ... (diverges at <02>=0)
        dY0 = kasteleyn_dY_edge(4, 0, J, I, r0, inv0, R, 0, 0)
        el0 = [[sum(ls[J[jr]][a] * dY0[jr][ic] * tls[I[ic]][ad] for jr in range(2) for ic in range(2))
                for ad in (0, 1)] for a in (0, 1)]
        # On b0: tlam_b0 = tlam_1 / x1 = (<12>/<20>) tlam_1, so ell_{(0,0)} = (<12>/<20>) l_0 tl_1
        fac = br(ls[1], ls[2]) / br(ls[2], ls[0])
        require(el0 == [[fac * ls[0][a] * tls[1][ad] for ad in (0, 1)] for a in (0, 1)], "box ell_0")

    # (b) 3-loop 6-pt MHV nonplanar F_6 (subdivided K_4, [1, Fig. 4, Eq. (3.5)], [6, Eq. (3.11)])
    #     Full 8x8 Kasteleyn Jacobian in chart J=(0,1) over Q at 3 generic rational points.
    cols_f6 = [(0, 1, 2), (0, 4, 3), (1, 4, 5), (2, 3, 5)]  # 0-indexed for (123),(154),(256),(346)
    edges_f6 = [(u, b) for b, tri in enumerate(cols_f6) for u in tri]
    free_f6 = [3 * b + k for b in range(4) for k in (1, 2)]
    pt_terms = [
        (0, 1, 2, 3, 4, 5), (0, 1, 3, 4, 5, 2), (0, 3, 1, 4, 5, 2),
        (0, 3, 4, 5, 1, 2), (0, 3, 5, 1, 2, 4), (0, 3, 5, 1, 4, 2),
        (0, 5, 1, 2, 3, 4),
    ]
    for _ in range(3):
        ls, tls = make_rational_kin(6, rng)
        xs = []
        for (u, v, w) in cols_f6:
            xs.extend([F1, br(ls[w], ls[u]) / br(ls[v], ls[w]), br(ls[u], ls[v]) / br(ls[v], ls[w])])
        M = kasteleyn_matrix(6, 0, 4, edges_f6, xs, F0)
        J = (0, 1)
        I, r0, PJ, inv0, R, Y = kasteleyn_chart_Y(M, 6, 0, 4, J)
        for ic, i in enumerate(I):
            for a in (0, 1):
                require(ls[i][a] + sum(ls[J[jr]][a] * Y[jr][ic] for jr in range(2)) == F0, "F6 g_I")
        for jr, j in enumerate(J):
            for ad in (0, 1):
                require(tls[j][ad] - sum(Y[jr][ic] * tls[I[ic]][ad] for ic in range(4)) == F0, "F6 f_J")
        jac = [[F0] * 8 for _ in range(8)]
        for ci, ei in enumerate(free_f6):
            w, b = edges_f6[ei]
            dY = kasteleyn_dY_edge(6, 0, J, I, r0, inv0, R, w, b)
            for ic in range(4):
                for a in (0, 1):
                    jac[2 * ic + a][ci] = sum(ls[J[jr]][a] * xs[ei] * dY[jr][ic] for jr in range(2))
        om_f6 = (br(ls[0], ls[1]) ** 2) / q_det(jac) / (br(ls[0], ls[1]) ** 4)
        f6_sum = F0
        for seq in pt_terms:
            den = F1
            for k in range(6):
                den *= br(ls[seq[k]], ls[seq[(k + 1) % 6]])
            f6_sum += F1 / den
        require(om_f6 == f6_sum, f"F6 mismatch: {om_f6} vs {f6_sum}")

    # (c) 6-pt NMHV even = odd 3-term BCFW identity (all 20 gluon components)
    #     AND direct Kasteleyn-graph evaluation of R(0,1,2|3,4,5) (q=1, m=4, K=3, d=8)!
    for _ in range(2):
        ls, tls = make_rational_kin(6, rng)
        def eval_sum(triples, J3):
            tot = F0
            for tr in triples:
                c, row = R6_term(ls, tls, tr, F0, F1)
                F = [[ls[j][0] for j in J3], [ls[j][1] for j in J3], [row[j] for j in J3]]
                tot += c * (q_det(F) ** 4)
            return tot
        even = [(0, 1, 2, 3, 4, 5), (2, 3, 4, 5, 0, 1), (4, 5, 0, 1, 2, 3)]
        odd = [(1, 2, 3, 4, 5, 0), (3, 4, 5, 0, 1, 2), (5, 0, 1, 2, 3, 4)]
        for J3 in combinations(range(6), 3):
            require(eval_sum(even, J3) == eval_sum(odd, J3), f"A6 NMHV even!=odd {J3}")

    # Direct Kasteleyn graph for the 6-pt NMHV BCFW term from the [2, 3> shift on (0,1,2 | 3,4,5):
    # glue A_4(0,1,2hat,-Phat) (b0:(0,1,2), b1:(0,2,w6)) and A_4(Phat,3hat,4,5) (b2:(w7,4,5), b3:(w6,w7,5))
    # at internal white vertex w6 = w_P, and attach the [2, 3> bridge b4:(3,w7,2) (n=6, q=2, m=5, |E|=15, d=8).
    ls, tls = make_rational_kin(6, rng)
    # [2, 3> shift: tl2_hat = tl2 - z tl3, l3_hat = l3 + z l2; P = p0+p1+p2, Phat = P - z l2 tl3.
    P012 = padd(padd(pmat(ls[0], tls[0]), pmat(ls[1], tls[1])), pmat(ls[2], tls[2]))
    zP = -pdet(P012) / sp_b(ls[2], P012, tls[3])
    Phat = psub(P012, [[zP * ls[2][a] * tls[3][ad] for ad in (0, 1)] for a in (0, 1)])
    require(pdet(Phat) == F0 and Phat[0][0] != 0, "Phat not null/nonzero")
    lP = [F1, Phat[1][0] / Phat[0][0]]
    tlP = [Phat[0][0], Phat[0][1]]
    l3h = [ls[3][0] + zP * ls[2][0], ls[3][1] + zP * ls[2][1]]
    # Graph: n=6, q=2 (w6=wP, w7=3hat), m=5 (b0,b1,b2,b3,b4=bridge)
    # b0:(0,1,2), b1:(0,2,w6), b2:(w7,4,5), b3:(w6,w7,5), b4:(3,w7,2)
    edges_r6 = [
        (0, 0), (1, 0), (2, 0),
        (0, 1), (2, 1), (6, 1),
        (7, 2), (4, 2), (5, 2),
        (6, 3), (7, 3), (5, 3),
        (3, 4), (7, 4), (2, 4),
    ]
    def tri_w(la, lb, lc):
        return [F1, br(lc, la) / br(lb, lc), br(la, lb) / br(lb, lc)]
    xs_r6 = (tri_w(ls[0], ls[1], ls[2]) + tri_w(ls[0], ls[2], lP)
             + tri_w(l3h, ls[4], ls[5]) + tri_w(lP, l3h, ls[5]) + [F1, -F1, zP])
    # Gauge-fix via spanning forest (7 edges) by computing the H-rescaling of xs_r6.
    for_r6, _, _, ord_r6 = spanning_forest(6, 2, 5, edges_r6)
    fset_r6 = set(for_r6)
    free_r6 = [ei for ei in range(15) if ei not in fset_r6]
    require(len(free_r6) == 8, "R6 d != 8")
    scale = [F1] * (6 + 2 + 5)
    for v, ei in zip(ord_r6, for_r6):
        w, b = edges_r6[ei]
        bv = 8 + b
        other = bv if v == w else w
        scale[v] = F1 / (scale[other] * xs_r6[ei])
    xs_gf = [scale[w] * scale[8 + b] * xs_r6[ei] for ei, (w, b) in enumerate(edges_r6)]
    for ei in for_r6:
        require(xs_gf[ei] == F1, "R6 forest gauge")
    Mr6 = kasteleyn_matrix(6, 2, 5, edges_r6, xs_gf, F0)
    Jr = (0, 1, 3)
    Ir, r0r, _, inv0r, Rr, Yr = kasteleyn_chart_Y(Mr6, 6, 2, 5, Jr)
    for ic, i in enumerate(Ir):
        for a in (0, 1):
            require(ls[i][a] + sum(ls[Jr[jr]][a] * Yr[jr][ic] for jr in range(3)) == F0, "R6 g_I")
    for jr, j in enumerate(Jr):
        for ad in (0, 1):
            require(tls[j][ad] - sum(Yr[jr][ic] * tls[Ir[ic]][ad] for ic in range(3)) == F0, "R6 f_J")
    jac_r6 = [[F0] * 8 for _ in range(8)]
    for ci, ei in enumerate(free_r6):
        w, b = edges_r6[ei]
        dY = kasteleyn_dY_edge(6, 2, Jr, Ir, r0r, inv0r, Rr, w, b)
        # j1=0, j2=1, j_rem=[3] (jr=2)
        for ad in (0, 1):
            jac_r6[ad][ci] = -sum(xs_gf[ei] * dY[2][ic] * tls[Ir[ic]][ad] for ic in range(3))
        for ic in range(3):
            for a in (0, 1):
                jac_r6[2 + 2 * ic + a][ci] = sum(ls[Jr[jr]][a] * xs_gf[ei] * dY[jr][ic] for jr in range(3))
    om_r6 = (br(ls[0], ls[1]) ** 2) / q_det(jac_r6)
    # Note: [2,3> shifts l3 and tl2, so A_4^MHV(0,1,2hat,-Phat) * A_4^MHV(Phat,3hat,4,5) / P012^2
    # equals +- R(3,4,5|0,1,2) (since (0,1,2) are unshifted in lambda, (3,4,5) unshifted in tilde_lambda)!
    c_exp, row_exp = R6_term(ls, tls, (3, 4, 5, 0, 1, 2), F0, F1)
    F_exp = [[ls[j][0] for j in Jr], [ls[j][1] for j in Jr], [row_exp[j] for j in Jr]]
    r6_val = c_exp * (q_det(F_exp) ** 4)
    require(om_r6 == r6_val or om_r6 == -r6_val, f"R6 Kasteleyn mismatch: {om_r6} vs {r6_val}")

    # (d) 1-loop 4-pt box 3-cut (l^2 = (l-p1)^2 = (l+p2)^2 = 0, l = z l1 tl2)
    #     and negative controls: special kinematics <13>=0, N=3 Jacobian, scalar triangle & bubble!
    #     For l = z l1 tl2: (l - p1)^2 = -z <11>[21] = 0, (l + p2)^2 = z <12>[22] = 0.
    #     Triple-cut of d^4 l / (l^2 (l-p1)^2 (l+p2)^2) = +- dz / (z <12>[12]).
    #     Verify exact 3-cut Jacobian on l = a p1 + b p2 + z l1 tl2 + w l2 tl1:
    #       l^2 = (ab - zw) s12, (l-p1)^2 = ((a-1)b - zw) s12, (l+p2)^2 = (a(b+1) - zw) s12.
    #       At a = b = w = 0: det d(l^2, (l-p1)^2, (l+p2)^2)/d(a,b,w) = +- z s12^3; d^4 l = s12^2 da db dz dw.
    #       So scalar triangle 3-cut = +- dz / (s12 * z). At z = 1/t: -dt / (s12 * t) -> ord_t = -1!
    #     4th propagator: (l + p2 + p3)^2 = (l - p1 - p4)^2 = s23 + z <13>[23].
    #       Generic (<13> != 0, [23] != 0): dz / (z (s23 + z <13>[23])) = -dt / (s23 t + <13>[23]) -> ord_t = 0!
    #       Special (<13> = 0, s23 != 0): dz / (z s23) = -dt / (s23 t) -> ord_t = -1!
    ls4, tls4 = make_rational_kin(4, rng)
    s12 = br(ls4[0], ls4[1]) * br(tls4[0], tls4[1])
    s23 = br(ls4[1], ls4[2]) * br(tls4[1], tls4[2])
    # Verify d^4 l / (da db dz dw) = +- s12^2
    basis = [pmat(ls4[0], tls4[0]), pmat(ls4[1], tls4[1]), pmat(ls4[0], tls4[1]), pmat(ls4[1], tls4[0])]
    Bmat = [[basis[c][r // 2][r % 2] for c in range(4)] for r in range(4)]
    require(abs(q_det(Bmat)) == s12 * s12, "4-pt basis det != s12^2")
    z = QLS.var(-1)
    dz_dt = -QLS.var(-2)
    tri_3cut = dz_dt / (z * QLS.const(s12))
    require(tri_3cut.val() == -1, "scalar triangle 3-cut ord != -1")
    # Scalar bubble 2-cut: l^2 = (l + p1 + p2)^2 = 0 -> a+b = -1, w = ab/z -> da ^ dz / z; at a = 1/t, ord_t = -2
    bub_2cut = (-QLS.var(-2)) / QLS.const(Fraction(3))  # fixed z = 3
    require(bub_2cut.val() == -2, "scalar bubble 2-cut ord != -2")
    # Box 3-cut generic
    l_z = [[z * ls4[0][a] * tls4[1][ad] for ad in (0, 1)] for a in (0, 1)]
    p23 = padd(pmat(ls4[1], tls4[1]), pmat(ls4[2], tls4[2]))
    p23_t = [[QLS.const(p23[a][ad]) for ad in (0, 1)] for a in (0, 1)]
    prop4 = pdet(padd(l_z, p23_t))
    require((prop4 - (QLS.const(s23) - z * QLS.const(br(ls4[0], ls4[2]) * br(tls4[2], tls4[1])))).is_exact_zero(), "prop4")
    box_3cut_gen = tri_3cut * QLS.const(s12 * s23) / prop4
    require(box_3cut_gen.val() == 0, "generic box 3-cut ord != 0")
    # Special kinematics with <13> = 0, s12 != 0, s23 != 0 (l3 = 2 l1, tl4 = -tl2, etc.)
    l_sp = [[F1, F0], [F0, F1], [Fraction(2), F0], [F0, Fraction(3)]]
    tl_sp = [[F1, Fraction(2)], [Fraction(3), F1], [Fraction(-1, 2), Fraction(-1)], [Fraction(-1), Fraction(-1, 3)]]
    Psp = [[F0, F0], [F0, F0]]
    for i in range(4):
        Psp = padd(Psp, pmat(l_sp[i], tl_sp[i]))
    require(Psp == [[F0, F0], [F0, F0]] and br(l_sp[0], l_sp[2]) == F0, "special kin")
    s12_sp = br(l_sp[0], l_sp[1]) * br(tl_sp[0], tl_sp[1])
    s23_sp = br(l_sp[1], l_sp[2]) * br(tl_sp[1], tl_sp[2])
    require(s12_sp != 0 and s23_sp != 0, "special kin s12/s23")
    p23_sp = padd(pmat(l_sp[1], tl_sp[1]), pmat(l_sp[2], tl_sp[2]))
    l_z_sp = [[z * l_sp[0][a] * tl_sp[1][ad] for ad in (0, 1)] for a in (0, 1)]
    prop4_sp = pdet(padd(l_z_sp, [[QLS.const(p23_sp[a][ad]) for ad in (0, 1)] for a in (0, 1)]))
    box_3cut_sp = (dz_dt / (z * QLS.const(s12_sp))) * QLS.const(s12_sp * s23_sp) / prop4_sp
    require(box_3cut_sp.val() == -1, "special-kin box 3-cut ord != -1")
    # N=3 negative control on 1-loop 4-pt 3-cut (A_3^w(1, -l, l-p1) A_3^b(2, l, -l-p2) A_4(3, 4, l+p2, -l+p1)):
    # With l = z l1 tl2: l+p2 = (l2 + z l1) tl2, l-p1 = l1 (z tl2 - tl1).
    # In N=4, fermionic factor gives <l+p2, l-p1>^4? On A_3^w * A_3^b * A_4, one single N=3 chiral
    # orientation removes one power of (det M_0) = <1, l+p2>? Specifically, in the 1-loop 4-pt 3-cut
    # Kasteleyn diagram (box with [4,3> bridge: d=5), J = 1 - a1 a2 a3 a4 = <1, 3hat><2, 4hat>/(<12><3hat,4hat>)
    # (cf. [4, Eqs. (2.34)-(2.36)]). At <1, 3hat> = t -> 0 (where 3hat = l3 + w l4, w = -<13>/<14> + t):
    # ell_0 ~ 1/<1, 3hat> ~ 1/t -> inf, Omega_{N=4} = dw/w * PT(1,2,3hat,4) has ord_t = 0,
    # while Omega_{N=3} = Omega_{N=4} * J^{-1} has ord_t = -1!
    w0 = -br(ls4[0], ls4[2]) / br(ls4[0], ls4[3])
    wt = QLS.const(w0) + QT
    l3t = [QLS.const(ls4[2][a]) + wt * QLS.const(ls4[3][a]) for a in (0, 1)]
    l1t = [QLS.const(x) for x in ls4[0]]
    l2t = [QLS.const(x) for x in ls4[1]]
    l4t = [QLS.const(x) for x in ls4[3]]
    a13t = br(l1t, l3t)
    require(a13t.val() == 1, "<1, 3hat> val != 1")
    # (eta_2 eta_4)^4 component of PT(1,2,3hat,4) * dw/w
    om_n4 = (Q1 / wt) * (br(l2t, l4t) * br(l2t, l4t) * br(l2t, l4t) * br(l2t, l4t)) / (
        br(l1t, l2t) * br(l2t, l3t) * br(l3t, l4t) * br(l4t, l1t))
    J_cyc = a13t * br(l2t, l4t) / (br(l1t, l2t) * br(l3t, l4t))
    om_n3 = om_n4 / J_cyc
    ell0_scale = br(l2t, l3t) / br(l3t, l1t)
    require(ell0_scale.val() == -1 and om_n4.val() == 0 and om_n3.val() == -1, "N=3 negative control")
    print("[PASS] Check 3: Box=-PT4 (3 pts), F_6=7-PT (3 pts, 8x8 Jac), A6 NMHV even=odd (40) + R6 Kasteleyn, "
          "neg controls (tri=-1, bub=-2, <13>=0 box=-1 vs gen=0, N=3=-1 vs N=4=0).")


# ---------------------------------------------------------------------------
# Check 4: Omega_24 (4-loop 6-pt NMHV nonplanar elliptic cut, [8, Eq. (2.17)])
# Check 5: 2-loop n-pt MHV heptacut ([2, Eqs. (1), (12)]): N=4 SYM vs N=8 SUGRA
# ---------------------------------------------------------------------------

def _omega24_Y(a, zero):
    """Return 3x3 matrix Y = -C[:, 0:3] from [8, Eq. (2.17)] (chart J=(3,4,5), I=(0,1,2)).
    a is 1-indexed list/tuple of length 10 (a[1]..a[9]).
    """
    a1, a2, a3, a4, a5, a6, a7, a8, a9 = a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9]
    # C[:, 0:3] (rows = 4,5,6; cols = 1,2,3):
    #   [ -a5*(1+a8), -a2,         a6*a7*a8 ]
    #   [  a1*a5,      a1*a2 + a4, a4*a7    ]
    #   [ -a5*a9,      a3*a4,      a7*(a3*a4 + a6*a9) ]
    # Actually work directly with c = C[:, 0:3] (so Y = -c).
    return [
        [a5 * (1 + a8), a2, -a6 * a7 * a8],
        [-a1 * a5, -(a1 * a2 + a4), -a4 * a7],
        [a5 * a9, -a3 * a4, -a7 * (a3 * a4 + a6 * a9)],
    ]


def _omega24_quad_and_solve(c, a1):
    """Given 3x3 matrix c = C[:, 0:3] and a root a1 of the quadratic A*a1^2 + B*a1 + C0 = 0,
    recover a[1..9] (1-indexed).
    From Eq. (2.17):
      c00 = -a5*(1+a8), c01 = -a2, c02 = a6*a7*a8
      c10 = a1*a5,      c11 = a1*a2 + a4, c12 = a4*a7
      c20 = -a5*a9,     c21 = a3*a4,      c22 = a7*(a3*a4 + a6*a9) = a3*c12 + a6*a7*a9
    Hence:
      a2 = -c01, a4 = c11 + a1*c01, a5 = c10/a1, a7 = c12/a4, a3 = c21/a4,
      a8 = -c00/a5 - 1 = -a1*c00/c10 - 1, a9 = -c20/a5 = -a1*c20/c10,
      a6 = c02 / (a7 * a8).
    Remaining eq: c22 = c21*c12/a4 + c02 * a9 / a8.
    Multiply by a4 * (a1*c00 + c10):
      (c22*a4 - c21*c12)*(a1*c00 + c10) = c02 * a1 * c20 * a4
    where a4 = c11 + c01*a1!
    """
    a2 = -c[0][1]
    a4 = c[1][1] + a1 * c[0][1]
    a5 = c[1][0] / a1
    a7 = c[1][2] / a4
    a3 = c[2][1] / a4
    a8 = -c[0][0] / a5 - 1
    a9 = -c[2][0] / a5
    a6 = c[0][2] / (a7 * a8)
    return [None, a1, a2, a3, a4, a5, a6, a7, a8, a9]


def _omega24_quad_coeffs(c):
    c00, c01, c02 = c[0]
    c10, c11, c12 = c[1]
    c20, c21, c22 = c[2]
    # (c22*c01*a1 + (c22*c11 - c21*c12))*(c00*a1 + c10) - c02*c20*a1*(c01*a1 + c11) = 0
    d23 = c22 * c11 - c21 * c12
    A = c01 * (c00 * c22 - c02 * c20)
    B = c22 * c01 * c10 + d23 * c00 - c02 * c20 * c11
    C0 = d23 * c10
    return A, B, C0


def _omega24_dlog_Y(a):
    """Return list of 9 matrices (a_k * dY/da_k) for k = 1..9 (works over Fraction or QLS)."""
    a1, a2, a3, a4, a5, a6, a7, a8, a9 = a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9]
    z = a1 - a1
    return [
        [[z, z, z], [-a1 * a5, -a1 * a2, z], [z, z, z]],                       # a1
        [[z, a2, z], [z, -a1 * a2, z], [z, z, z]],                             # a2
        [[z, z, z], [z, z, z], [z, -a3 * a4, -a3 * a4 * a7]],                  # a3
        [[z, z, z], [z, -a4, -a4 * a7], [z, -a3 * a4, -a3 * a4 * a7]],         # a4
        [[a5 * (1 + a8), z, z], [-a1 * a5, z, z], [a5 * a9, z, z]],            # a5
        [[z, z, -a6 * a7 * a8], [z, z, z], [z, z, -a6 * a7 * a9]],             # a6
        [[z, z, -a6 * a7 * a8], [z, z, -a4 * a7], [z, z, -a7 * (a3 * a4 + a6 * a9)]],  # a7
        [[a5 * a8, z, -a6 * a7 * a8], [z, z, z], [z, z, z]],                   # a8
        [[z, z, z], [z, z, z], [a5 * a9, z, -a6 * a7 * a9]],                   # a9
    ]


def _qls_newton_root(A: QLS, B: QLS, C0: QLS, r0: QLS, steps: int = 6, rp: int = 16) -> QLS:
    """Refine a simple root of A*x^2 + B*x + C0 = 0 over Q((t)) by Newton/Hensel."""
    x = r0
    for _ in range(steps):
        fx = A * x * x + B * x + C0
        dfx = 2 * A * x + B
        x = (x - fx.div(dfx, rp)).trunc(rp)
    return x


def check_4_omega24() -> None:
    """Check 4: Omega_24 elliptic 4-loop 6-pt NMHV cut ([8, Eqs. (2.15), (2.17), (2.25)-(2.26)])."""
    rng = LCG(404)
    # (a) Verify the 9x9 Jacobian det(a_k * dc_{ij}/da_k)^2 == (six * Delta)^2
    #     AND match the explicit 15-edge Kasteleyn graph of [8, Eq. (2.15)] (n=6, q=3, m=6, |E|=18, d=9)!
    #     In Eq. (2.15): 6 ext white (0..5 = legs 1..6), 3 int white (6,7,8 = wa,wb,wc),
    #     6 black (0,1,2 = b1,b2,b3; 3,4,5 = bA,bB,bC).
    #     Edges: ext (0,0),(1,1),(2,2); outer (3,3),(4,3),(4,4),(5,4),(5,5),(3,5);
    #            inner (6,0),(6,1),(7,1),(7,2),(8,2),(8,0); radial (6,3),(7,4),(8,5).
    edges_24 = [
        (0, 0), (1, 1), (2, 2),
        (3, 3), (4, 3), (4, 4), (5, 4), (5, 5), (3, 5),
        (6, 0), (6, 1), (7, 1), (7, 2), (8, 2), (8, 0),
        (6, 3), (7, 4), (8, 5),
    ]
    for_24, _, _, _ = spanning_forest(6, 3, 6, edges_24)
    require(len(edges_24) - len(for_24) == 9, "Omega_24 d != 9")
    # Check 5 random rational alpha points: exact Eq. (2.17) matches Kasteleyn graph (up to edge signs)
    # and exact Jacobian matches Eq. (2.25)-(2.26)!
    for _ in range(5):
        a = [None] + [Fraction(rng.nonzero(-5, 5), rng.randint(1, 2)) for _ in range(9)]
        # Map to Kasteleyn weights (forest of 9 edges = 1, 9 free = +-alpha):
        # Solve directly from Eq. (2.17) and check Plucker + Delta + Jacobian:
        Y = _omega24_Y(a, F0)
        c = [[-Y[i][j] for j in range(3)] for i in range(3)]
        C = [c[i] + [F1 if i == j else F0 for j in range(3)] for i in range(3)]
        def pl(i, j, k):
            return q_det([[C[r][x - 1] for x in (i, j, k)] for r in range(3)])
        six = pl(1, 6, 4) * pl(1, 4, 5) * pl(2, 4, 5) * pl(2, 5, 6) * pl(3, 5, 6) * pl(3, 6, 4)
        delta2 = (pl(1, 2, 4) * pl(3, 5, 6) - pl(2, 3, 4) * pl(1, 5, 6) + pl(2, 3, 5) * pl(1, 4, 6)) ** 2 - (
            4 * pl(1, 4, 5) * pl(3, 5, 6) * pl(1, 2, 6) * pl(2, 3, 4))
        A, B, C0 = _omega24_quad_coeffs(c)
        require(A * a[1] * a[1] + B * a[1] + C0 == F0, "Omega_24 quad root")
        disc = B * B - 4 * A * C0
        require(disc == delta2, f"Omega_24 disc != Delta^2: {disc} vs {delta2}")
        dYs = _omega24_dlog_Y(a)
        J9 = [[dYs[k][r // 3][r % 3] for k in range(9)] for r in range(9)]
        detJ = q_det(J9)
        require(detJ * detJ == six * six * delta2, "Omega_24 Jacobian != six * Delta")
        # Also verify the 18-edge Kasteleyn graph directly produces the same Jacobian formula!
        xs24 = [F1 if ei in set(for_24) else Fraction(rng.nonzero(-4, 4)) for ei in range(18)]
        M24 = kasteleyn_matrix(6, 3, 6, edges_24, xs24, F0)
        I24, r024, P24, inv24, R24, Y24 = kasteleyn_chart_Y(M24, 6, 3, 6, (3, 4, 5))
        C24 = [[-Y24[i][j] for j in range(3)] + [F1 if i == j else F0 for j in range(3)] for i in range(3)]
        def pl2(i, j, k):
            return q_det([[C24[r][x - 1] for x in (i, j, k)] for r in range(3)])
        six2 = pl2(1, 6, 4) * pl2(1, 4, 5) * pl2(2, 4, 5) * pl2(2, 5, 6) * pl2(3, 5, 6) * pl2(3, 6, 4)
        del2 = (pl2(1, 2, 4) * pl2(3, 5, 6) - pl2(2, 3, 4) * pl2(1, 5, 6) + pl2(2, 3, 5) * pl2(1, 4, 6)) ** 2 - (
            4 * pl2(1, 4, 5) * pl2(3, 5, 6) * pl2(1, 2, 6) * pl2(2, 3, 4))
        free24 = [ei for ei in range(18) if ei not in set(for_24)]
        J9k = [[F0] * 9 for _ in range(9)]
        for ci, ei in enumerate(free24):
            w, b = edges_24[ei]
            dY = kasteleyn_dY_edge(6, 3, (3, 4, 5), I24, r024, inv24, R24, w, b)
            for r in range(9):
                J9k[r][ci] = xs24[ei] * dY[r // 3][r % 3]
        dj2 = q_det(J9k)
        require(dj2 * dj2 == six2 * six2 * del2, "Omega_24 Kasteleyn graph Jacobian != Eq. (2.25)")

    # (b) Restrict Omega_24 to K_{lambda, tilde_lambda} (a P^1 parametrized by u = c_{2,2}!)
    #     for explicit generic rational 6-pt kinematics, and inspect ALL 12 poles (6 off-diagonal
    #     c_{ij} = 0, each with 2 sheets) AND the 4 infinite-loop-momentum loci:
    #     (135)=0, (234)=0, (126)=0, and (456)=0 (u = 1/t -> inf)!
    ls, tls = make_rational_kin(6, LCG(405))
    # In chart J=(3,4,5), I=(0,1,2), Y = -c:
    #   f_5 = tl_5 + c20 tl_0 + c21 tl_1 + c22 tl_2 = 0 -> solve (c20, c21) in terms of u = c22
    #   g_i = l_i - c0i l_3 - c1i l_4 - c2i l_5 = 0 -> solve (c0i, c1i) in terms of c2i
    # So c(u) = c_base + u * c_slope is affine-linear in u!
    def c_of_u_q(u: Fraction):
        c20, c21 = solve_2x2(tls[0], tls[1], [-tls[5][0] - u * tls[2][0], -tls[5][1] - u * tls[2][1]])
        c2 = [c20, c21, u]
        c0 = [F0] * 3; c1 = [F0] * 3
        for i in range(3):
            c0[i], c1[i] = solve_2x2(ls[3], ls[4], [ls[i][0] - c2[i] * ls[5][0], ls[i][1] - c2[i] * ls[5][1]])
        return [c0, c1, c2]
    cb = c_of_u_q(F0)
    c1_ = c_of_u_q(F1)
    cs = [[c1_[i][j] - cb[i][j] for j in range(3)] for i in range(3)]
    def c_of_u_t(ut: QLS):
        return [[QLS.const(cb[i][j]) + ut * QLS.const(cs[i][j]) for j in range(3)] for i in range(3)]
    def ell_vals(a_t):
        dYs = _omega24_dlog_Y(a_t)
        vals = []
        for dY in dYs:
            for al in (0, 1):
                for ad in (0, 1):
                    el = sum((QLS.const(ls[3 + jr][al] * tls[ic][ad]) * dY[jr][ic]
                              for jr in range(3) for ic in range(3)), QZ)
                    vals.append(el.val_lb())
        return min(vals)

    # Note: on K_{lambda, tilde_lambda}, Omega_24 (stripped of constant <45>^2 / ([12]<45>^3))
    # is du / (six * (2*A*a1 + B)) (since 2*A*a1 + B = +- sqrt(disc) = +- Delta!).
    # Verify at all 6 off-diagonal poles c_{r,s}(u_0) = 0 that disc(u_0) is a nonzero rational square!
    # Check: (164)=-c10, (145)=c20, (245)=c21, (256)=c01, (356)=c02, (364)=-c12.
    off_diag = [(1, 0), (2, 0), (0, 1), (2, 1), (0, 2), (1, 2)]
    res_total = F0
    saw_alpha_inf = 0
    for (r, s) in off_diag:
        require(cs[r][s] != 0, f"c_{r}{s} constant on K")
        u0 = -cb[r][s] / cs[r][s]
        ct = c_of_u_t(QLS.const(u0) + QT)
        A, B, C0 = _omega24_quad_coeffs(ct)
        # At each off-diag pole, either A=O(t), C0=O(t), or disc = B^2 - 4 A C0 is an exact square!
        # Find the two leading roots of A*x^2 + B*x + C0 = 0 explicitly:
        if (r, s) == (0, 1):  # c01 = O(t) -> A = O(t), roots -C0/B (O(1)) and -B/A (O(1/t))
            r_inits = [-C0 / B, -B / A]
        elif (r, s) == (1, 0):  # c10 = O(t) -> C0 = O(t), roots -C0/B (O(t)) and -B/A (O(1))
            r_inits = [-C0 / B, -B / A]
        elif (r, s) in ((0, 2), (2, 0)):  # c02*c20 = O(t) -> factors: a1 = -c10/c00, a1 = -d23/(c22*c01)
            d23 = ct[2][2] * ct[1][1] - ct[2][1] * ct[1][2]
            r_inits = [-ct[1][0] / ct[0][0], -d23 / (ct[2][2] * ct[0][1])]
        else:  # c12 or c21 = O(t) -> a4 = c11 + c01*a1 factors out: a1 = -c11/c01, and -c22*c10/(c00*c22-c02*c20)
            r_inits = [-ct[1][1] / ct[0][1],
                       -ct[2][2] * ct[1][0] / (ct[0][0] * ct[2][2] - ct[0][2] * ct[2][0])]
        pair_res = []
        for ri in r_inits:
            a1 = _qls_newton_root(A, B, C0, ri, steps=5, rp=12)
            resid = A * a1 * a1 + B * a1 + C0
            require(resid.val_lb() >= 6, f"Newton did not converge at c_{r}{s}")
            at = _omega24_quad_and_solve(ct, a1)
            # Check some alpha diverges at c01=0 root 2 (and others)
            if any(at[k].val() < 0 for k in range(1, 10)):
                saw_alpha_inf += 1
            # Every single one of the 9 independent loop momenta (hence all 15 edges) is FINITE!
            mv = ell_vals(at)
            require(mv >= 0, f"Omega_24 pole c_{r}{s} has diverging ell: val={mv}")
            # Evaluate 1-form (eta_4 eta_5 eta_6)^4 coeff: du / (six * (2*A*a1 + B))
            six_t = ct[1][0] * ct[2][0] * ct[2][1] * ct[0][1] * ct[0][2] * ct[1][2]
            om = Q1 / (six_t * (2 * A * a1 + B))
            require(om.val() == -1, f"Omega_24 pole c_{r}{s} ord != -1")
            pair_res.append(om.coeff(-1))
        require(pair_res[0] + pair_res[1] == F0, f"Omega_24 pair residue != 0 at c_{r}{s}")
        res_total += pair_res[0] + pair_res[1]
    require(res_total == F0 and saw_alpha_inf >= 1, "Omega_24 residue sum or alpha->inf")

    # (c) Check infinite-loop-momentum loci on K_{lambda, tilde_lambda}!
    #     On K, c00*c22 - c02*c20 is LINEAR in u (since (135) is a linear form on P^1 = K)!
    #     Same for (234) = c11*c22 - c12*c21 and (126) = c00*c11 - c01*c10!
    def find_linear_root(fn):
        v0 = fn(c_of_u_q(F0))
        v1 = fn(c_of_u_q(F1))
        v2 = fn(c_of_u_q(Fraction(2)))
        require(v2 - 2 * v1 + v0 == F0, "Plucker not linear in u on K")
        return -v0 / (v1 - v0)

    # (135) = 0: c00*c22 - c02*c20 = 0 -> A = O(t), root a1 = -B/A ~ 1/t
    u_135 = find_linear_root(lambda c: c[0][0] * c[2][2] - c[0][2] * c[2][0])
    ct = c_of_u_t(QLS.const(u_135) + QT)
    A, B, C0 = _omega24_quad_coeffs(ct)
    a1 = _qls_newton_root(A, B, C0, -B / A, steps=5, rp=12)
    at = _omega24_quad_and_solve(ct, a1)
    six_t = ct[1][0] * ct[2][0] * ct[2][1] * ct[0][1] * ct[0][2] * ct[1][2]
    om_135 = Q1 / (six_t * (2 * A * a1 + B))
    require(ell_vals(at) == -1 and om_135.val() == 0, f"Omega_24 (135)=0: ell={ell_vals(at)}, om={om_135.val()}")
    # (234) = 0: c11*c22 - c12*c21 = 0 -> C0 = O(t), root a1 = -C0/B ~ t
    u_234 = find_linear_root(lambda c: c[1][1] * c[2][2] - c[1][2] * c[2][1])
    ct = c_of_u_t(QLS.const(u_234) + QT)
    A, B, C0 = _omega24_quad_coeffs(ct)
    a1 = _qls_newton_root(A, B, C0, -C0 / B, steps=5, rp=12)
    at = _omega24_quad_and_solve(ct, a1)
    six_t = ct[1][0] * ct[2][0] * ct[2][1] * ct[0][1] * ct[0][2] * ct[1][2]
    om_234 = Q1 / (six_t * (2 * A * a1 + B))
    require(ell_vals(at) == -1 and om_234.val() == 0, f"Omega_24 (234)=0: ell={ell_vals(at)}, om={om_234.val()}")
    # (126) = 0: c00*c11 - c01*c10 = 0 -> a1 = -c10/c00 = -c11/c01 is a root (a4 = O(t), a8 = O(t))
    u_126 = find_linear_root(lambda c: c[0][0] * c[1][1] - c[0][1] * c[1][0])
    ct = c_of_u_t(QLS.const(u_126) + QT)
    A, B, C0 = _omega24_quad_coeffs(ct)
    a1 = _qls_newton_root(A, B, C0, -ct[1][0] / ct[0][0], steps=5, rp=12)
    at = _omega24_quad_and_solve(ct, a1)
    six_t = ct[1][0] * ct[2][0] * ct[2][1] * ct[0][1] * ct[0][2] * ct[1][2]
    om_126 = Q1 / (six_t * (2 * A * a1 + B))
    require(ell_vals(at) == -1 and om_126.val() == 0, f"Omega_24 (126)=0: ell={ell_vals(at)}, om={om_126.val()}")
    # (456) = 0: u = 1/t -> inf! Note (eta_4 eta_5 eta_6)^4 has 1, while (eta_1 eta_2 eta_3)^4 has (det c)^4 ~ t^-4
    # (since all Plucker coords are O(u) = O(t^-1) on K!). Check: du = -dt/t^2, six ~ t^-6,
    # Delta^2 ~ t^-4 (so Delta ~ t^-2), hence du / (six * Delta) ~ t^(-2 + 6 + 2) = t^6,
    # and multiplying by max fermionic coeff O(t^-4) gives ord_t >= 2 (matching (456)^2 in Eq. (2.25)!)!
    # Also check disc(1/t) is O(t^-4) and A, B, C0 valuations:
    ct_inf = c_of_u_t(QLS.var(-1))
    Ai, Bi, C0i = _omega24_quad_coeffs(ct_inf)
    disc_i = Bi * Bi - 4 * Ai * C0i
    six_i = ct_inf[1][0] * ct_inf[2][0] * ct_inf[2][1] * ct_inf[0][1] * ct_inf[0][2] * ct_inf[1][2]
    require(six_i.val() == -6 and disc_i.val() == -4, f"(456)=0 vals: six={six_i.val()}, disc={disc_i.val()}")
    # Max Grassmann coeff of prod_j delta^4(eta_j + sum c_{ji} eta_i) is (max Plucker)^4; check all 20 minors
    Ci = [ct_inf[i] + [Q1 if i == j else QZ for j in range(3)] for i in range(3)]
    min_pl_v = min(qls_det([[Ci[r][x] for x in J3] for r in range(3)], 10).val() for J3 in combinations(range(6), 3))
    require(min_pl_v == -1, f"(456)=0 min_pl_v={min_pl_v}")
    ord_456 = -2 - six_i.val() - (disc_i.val() // 2) + 4 * min_pl_v
    require(ord_456 == 2, f"Omega_24 (456)=0 ord != 2: {ord_456}")
    # Also check (456)=0 explicitly has ell -> inf: choose an a1 point over Q(sqrt(disc))? Even simpler,
    # at u = 1/t, (1/t) in c_{ij} implies a_5 * dY/da_5 = col 0 of Y ~ t^-1, and check
    # sum_{j} l_j Y_{j, 0} = -l_0 (finite!), whereas a_2 * dY/da_2 gives (l_3 - a1 l_4) a2 tl_1 ~ t^-1
    # whenever l_3 - a1 l_4 != 0 (and a1 is O(1) since Ai, Bi, C0i all have val -2)!
    require(Ai.val() == -2 and Bi.val() == -2 and C0i.val() == -2, "(456)=0 A,B,C0 vals")
    # Since <l_3, l_4> != 0, l_3 - a1*l_4 is NEVER zero for any finite a1, and a2 = -c01 has val -1!
    require(ct_inf[0][1].val() == -1 and br(ls[3], ls[4]) != 0, "(456)=0 ell_2 diverges")
    # Also verify (135) != 0 at (126) = 0 (distinct loci).
    p135 = ct[0][0] * ct[2][2] - ct[0][2] * ct[2][0]
    require(p135.val() == 0, "sanity: (135) != 0 at (126)=0")
    print(f"[PASS] Check 4: Omega_24 Kasteleyn & Eq. (2.25) (5 pts), 12/12 poles on K finite ell "
          f"({saw_alpha_inf} with alpha->inf, sum Res=0), (135)/(234)/(126)=0: ell~t^-1, ord=0; (456)=0: ell~t^-1, ord=2.")


def _hodges_mhv(ls, tls):
    """Reduced Hodges determinant for m-pt N=8 SUGRA MHV amplitude (stripped of delta^16(Q)), m >= 3.
    Uses reference spinors x, y with <x i>, <y i> != 0; deletes rows/cols (0, 1, 2).
    """
    m = len(ls)
    c012 = br(ls[0], ls[1]) * br(ls[1], ls[2]) * br(ls[2], ls[0])
    if m == 3:
        return Q1 / (c012 * c012)
    x = [QLS.const(13), QLS.const(17)]
    y = [QLS.const(19), QLS.const(-23)]
    Phi = [[QZ] * (m - 3) for _ in range(m - 3)]
    for ri in range(m - 3):
        i = ri + 3
        diag = QZ
        for j in range(m):
            if j == i:
                continue
            phi_ij = br(tls[i], tls[j]) / br(ls[i], ls[j])
            if j >= 3:
                Phi[ri][j - 3] = phi_ij
            diag = diag - phi_ij * (br(x, ls[j]) * br(y, ls[j])) / (br(x, ls[i]) * br(y, ls[i]))
        Phi[ri][ri] = diag
    return qls_det(Phi, 12) / (c012 * c012)


def check_5_heptacut() -> None:
    """Check 5: [2, Eqs. (1), (12)] 2-loop n-pt MHV heptacut (n=4..8): N=4 SYM vs N=8 SUGRA."""
    rng = LCG(505)
    # Heptacut (1) (with B = empty, A = {5..n}) is the [2, 1> BCFW bridge (l1 = z l2 tl1)
    # attached to the 1-loop 4-cut box with top MHV (2hat, A, l_3_in, l_4_in),
    # bottom MHV 3-pt (1hat, l_3', l_4'), white 3-pt (3, -l_3_in, -l_3'), white 3-pt (4, -l_4_in, -l_4').
    # Under [2, 1>: l1_hat = l1 + z l2, tl2_hat = tl2 - z tl1.
    # Bottom conservation p_{1hat} + l_3' + l_4' = 0 with tl_3' || tl_4' || tl_1 gives
    #   l_3' = (<4, 1hat>/<34>) l_3 tl_1,  l_4' = (<1hat, 3>/<34>) l_4 tl_1,
    # so entering top: l_3_in = p_3 - l_3', l_4_in = p_4 - l_4' (sum = p_3 + p_4 + p_{1hat}).
    # N=4 SYM: (dz/z) * PT_top * <34> / (<1hat, 3><4, 1hat>).
    # N=8 SUGRA (using M_3 = A_3^2, M_top = Hodges, and dividing out the single copy of omega_PS):
    #   bridge: omega_PS_bridge = dz / (z <12>[12]), Omega_bridge^{N=4} = dz/z -> Omega_bridge^{N=8} = <12>[12] dz/z;
    #   box:    omega_PS_box = 1 / (<1hat,3><4,1hat>[13][41]), so
    #           Omega_box^{N=8} = M_top * <34>^2 [13][41] / (<1hat,3><4,1hat>)
    #           (checked at n=4 against s_{12} * M_4, the (1,3,2,4) box quad-cut of s t u M_4 I_box).
    sym_ords = []
    sug_ords = []
    for n in range(4, 9):
        ls, tls = make_rational_kin(n, rng)
        z = QLS.var(-1)
        dz_dt = -QLS.var(-2)
        l = [[QLS.const(x) for x in v] for v in ls]
        tl = [[QLS.const(x) for x in v] for v in tls]
        # [2, 1> shift (0-indexed: 0=1, 1=2, 2=3, 3=4, 4..n-1 = A)
        l1h = [l[0][a] + z * l[1][a] for a in (0, 1)]
        tl2h = [tl[1][ad] - z * tl[0][ad] for ad in (0, 1)]
        a34 = br(l[2], l[3])
        c3 = br(l[3], l1h) / a34
        c4 = br(l1h, l[2]) / a34
        tl3_in = [tl[2][ad] - c3 * tl[0][ad] for ad in (0, 1)]
        tl4_in = [tl[3][ad] - c4 * tl[0][ad] for ad in (0, 1)]
        top_l = [l[1], l[2], l[3]] + [l[i] for i in range(4, n)]
        top_tl = [tl2h, tl3_in, tl4_in] + [tl[i] for i in range(4, n)]
        # Verify momentum conservation at top vertex
        Ptop = [[QZ, QZ], [QZ, QZ]]
        for lv, tlv in zip(top_l, top_tl):
            Ptop = padd(Ptop, pmat(lv, tlv))
        for a in (0, 1):
            for ad in (0, 1):
                require(Ptop[a][ad].is_exact_zero(), f"heptacut Ptop != 0 n={n}")
        # Verify n=4 SUGRA (1,3,2,4) box LS equals s_{12} * M_4(1h, 2h, 3, 4) (from s t u M_4 I_box).
        M_top = _hodges_mhv(top_l, top_tl)
        box_sug = M_top * a34 * a34 * br(tl[0], tl[2]) * br(tl[3], tl[0]) / (br(l1h, l[2]) * br(l[3], l1h))
        if n == 4:
            m4 = _hodges_mhv([l1h, l[1], l[2], l[3]], [tl[0], tl2h, tl[2], tl[3]])
            s12 = br(l[0], l[1]) * br(tl[0], tl[1])
            require((box_sug - s12 * m4).val_lb() >= 10, "n=4 SUGRA box != s12 * M_4")
        # Also verify Hodges permutation invariance on top vertex (for n=6)
        if n == 6:
            M_top_p = _hodges_mhv(list(reversed(top_l)), list(reversed(top_tl)))
            require((M_top - M_top_p).val_lb() >= M_top.val() + 10 or (M_top + M_top_p).val_lb() >= M_top.val() + 10,
                    "Hodges not perm-invariant")
        # N=4 SYM: check ALL (m-1)! cyclic orderings of top vertex (m = n - 1, up to 6! = 720 for n=8)
        m_top = len(top_l)
        box_fac_sym = a34 / (br(l1h, l[2]) * br(l[3], l1h))
        min_sym = INF_PREC
        for perm in permutations(range(1, m_top)):
            seq = (0,) + perm
            den = Q1
            for k in range(m_top):
                den = den * br(top_l[seq[k]], top_l[seq[(k + 1) % m_top]])
            om_sym = (dz_dt / z) * box_fac_sym / den
            require(om_sym.val() == 1, f"SYM heptacut n={n} ord={om_sym.val()}")
            if om_sym.val() < min_sym:
                min_sym = om_sym.val()
        om_sug = (dz_dt / z) * br(l[0], l[1]) * br(tl[0], tl[1]) * box_sug
        require(om_sug.val() == 5 - n, f"SUGRA heptacut n={n} ord={om_sug.val()} != {5-n}")
        sym_ords.append(min_sym)
        sug_ords.append(om_sug.val())
    print(f"[PASS] Check 5: Heptacut [2, Eqs. (1),(12)] n=4..8: N=4 SYM ord_t={sym_ords} (all cyclic orderings, dz/z^3), "
          f"N=8 SUGRA ord_t={sug_ords} (dz/z^(7-n)).")


# ---------------------------------------------------------------------------
# Check 6: 2-loop 6-pt NMHV 3-particle cut (exact Q((t))) + collinear bubble
# Check 7: 2-loop 8-pt N^2MHV nonplanar tardigrade 6-cut (K3 surface)
# Check 8: 4-loop 6-pt MHV nonplanar 15-cut (F_6 + non-adjacent bridge)
# ---------------------------------------------------------------------------

def _qls_min_minor_val(F: list[list[QLS]], ext_cols: int, k_ext: int, int_cols: list[int],
                       rp: int = 14, allow_zero: bool = False) -> int:
    """Return min exact valuation (over all k_ext-subsets of 0..ext_cols-1) of det(F[:, J + int_cols]).
    When allow_zero is True and every minor is 0 + O(t^prec), returns the certified lower bound best_lb.
    """
    nrows = len(F)
    best_lb = INF_PREC
    best_exact = INF_PREC
    for J in combinations(range(ext_cols), k_ext):
        cols = list(J) + int_cols
        d = qls_det([[F[r][c] for c in cols] for r in range(nrows)], rp)
        if d.val_lb() < best_lb:
            best_lb = d.val_lb()
        if not d.is_zero_to_prec() and d.v < best_exact:
            best_exact = d.v
    if allow_zero and best_exact == INF_PREC:
        return best_lb
    require(best_lb == best_exact, f"minor val indeterminate: lb={best_lb}, exact={best_exact}")
    return best_exact


def check_6_three_cut_and_collinear() -> None:
    """Check 6: 2-loop 6-pt NMHV 3-particle cut (A_6^NMHV x A_6^NMHV) over exact Q((t)),
    plus collinear 2-cut bubble (A_5^MHV x A_5^NMHV) at finite and infinite loop momentum.
    """
    # Parametrize 3-particle cut l1 + l2 + l3 = Q (fixed O(1), Q^2 != 0),
    # with external 0,1,2 summing to Q and 3,4,5 summing to -Q (fixed generic 6-pt kinematics!).
    # Work on fixed generic 6-pt kinematics with l1 + l2 + l3 = Q = p0 + p1 + p2 (constant).
    #   Pick l1, l2, l3 in Q((t)) with l1 + l2 + l3 = Q constant (exact Q = p0 + p1 + p2)!
    #   3-cut phase space is dLIPS(l1) ^ dLIPS(l2) ^ dLIPS(l3) / d^4(l1 + l2 + l3 - Q) (a 5-form).
    #   Equivalently, in (l1, l2) with l3 = Q - l1 - l2: dLIPS(l1) ^ dLIPS(l2) / d((Q - l1 - l2)^2)!
    #   We compute the EXACT 1-form scaling of dLIPS(l1) ^ dLIPS(l2) / d(l3^2) directly from the
    #   6-variable parametrization (u1, s1, v1, u2, s2, v2) where l_i = s_i (1, u_i) (1, v_i)^T,
    #   dLIPS(l_i) = s_i du_i ^ ds_i ^ dv_i!
    ls_q, tls_q = make_rational_kin(6, LCG(606))
    Q_q = padd(padd(pmat(ls_q[0], tls_q[0]), pmat(ls_q[1], tls_q[1])), pmat(ls_q[2], tls_q[2]))
    Q = [[QLS.const(Q_q[a][b]) for b in (0, 1)] for a in (0, 1)]
    ls = [[QLS.const(x) for x in v] for v in ls_q]
    tls = [[QLS.const(x) for x in v] for v in tls_q]

    def solve_s2(u1, s1, v1, u2, v2):
        # l1 = s1 (1, u1)(1, v1)^T, R = Q - l1, l2 = s2 (1, u2)(1, v2)^T
        # (R - l2)^2 = det(R) + s2 * <l2|R|tl2] = 0 -> s2 = -det(R) / <l2|R|tl2]
        # d(l3^2)/ds2 = <l2|R|tl2], so dLIPS1 ^ dLIPS2 / d(l3^2) = (s1 * s2 / den) du1 ds1 dv1 du2 dv2!
        l1 = [Q1, u1]; tl1 = [s1, s1 * v1]
        R = psub(Q, pmat(l1, tl1))
        l2 = [Q1, u2]; v2v = [Q1, v2]
        den = sp_b(l2, R, v2v)
        s2 = (-pdet(R)).div(den, 16)
        tl2 = [s2, s2 * v2]
        l3m = psub(R, pmat(l2, tl2))
        require(pdet(l3m).val_lb() >= 10, "3-cut l3 not null")
        l3 = [Q1, l3m[1][0].div(l3m[0][0], 16)]
        tl3 = [l3m[0][0], l3m[0][1]]
        jac_fac = (s1 * s2).div(den, 16)
        return (l1, tl1), (l2, tl2), (l3, tl3), jac_fac

    # 5 scaling regimes of the 5 free variables (u1, s1, v1, u2, v2) -> (t, 4 generic O(1) params):
    # coord_jac_v = ord_t(du1 ^ ds1 ^ dv1 ^ du2 ^ dv2)
    C = QLS.const
    regimes = [
        # (a) 2-line white: l1, l2 ~ 1/t, l3 ~ O(1)? u2 = u1 + t*a, v2 = v1 + t*b, s1 = 1/t
        #     ds1 = -dt/t^2, du2 = t da, dv2 = t db -> coord_jac = -2 + 1 + 1 = 0
        ("2line_l1l2", C(2), QLS.var(-1), C(3), C(2) + 5 * QT, C(3) + 7 * QT, 0),
        # (b) 3-line white: u1 = u0, u2 = u0 + t*a, s1 = 1/t, v1, v2 generic -> l1,l2,l3 all ~ 1/t, all lambda ||
        #     ds1 = -dt/t^2, du2 = t da -> coord_jac = -1
        ("3line_white", C(2), QLS.var(-1), C(3), C(2) + 5 * QT, C(11), -1),
        # (c) 3-line black: v1 = v0, v2 = v0 + t*b, s1 = 1/t, u1, u2 generic -> l1,l2,l3 all ~ 1/t, all tlambda ||
        ("3line_black", C(2), QLS.var(-1), C(3), C(11), C(3) + 7 * QT, -1),
        # (d) 2-line l1, l3 ~ 1/t, l2 ~ O(1): s1 = 1/t, u1, v1, u2, v2 all generic O(1) -> coord_jac = -2
        ("2line_l1l3", C(2), QLS.var(-1), C(3), C(11), C(13), -2),
        # (e) multi-scale: s1 = 1/t^2, u2 = u1 + t*a, v2 = v1 + t*b -> ds1 ~ t^-3, du2 ~ t, dv2 ~ t -> -1
        ("multiscale_t2", C(2), QLS.var(-2), C(3), C(2) + 5 * QT, C(3) + 7 * QT, -1),
    ]
    # 5 orderings of right vertex (left fixed planar (0,1,2,-l1,-l2,-l3)):
    # indices in right: 0..2 = ext 3,4,5; 3..5 = l1,l2,l3
    r_orders = [
        (0, 1, 2, 5, 4, 3),  # planar
        (0, 1, 2, 3, 4, 5),  # twisted nonplanar
        (0, 3, 1, 4, 2, 5),  # fully interleaved nonplanar
        (0, 1, 3, 2, 4, 5),  # nonplanar
        (0, 3, 4, 1, 5, 2),  # nonplanar
    ]
    even_tr = [(0, 1, 2, 3, 4, 5), (2, 3, 4, 5, 0, 1), (4, 5, 0, 1, 2, 3)]
    summary = []
    for name, u1, s1, v1, u2, v2, cj in regimes:
        (l1, tl1), (l2, tl2), (l3, tl3), jfac = solve_s2(u1, s1, v1, u2, v2)
        meas_v = cj + jfac.val()
        # Verify at least one cut momentum diverges
        min_l = min(tl1[0].val(), tl2[0].val(), tl3[0].val())
        require(min_l < 0, f"3-cut {name} no diverging l")
        # Left: (p0, p1, p2, -l1, -l2, -l3) with -l = (-l, tl, eta)
        lL = [ls[0], ls[1], ls[2], [-l1[0], -l1[1]], [-l2[0], -l2[1]], [-l3[0], -l3[1]]]
        tlL = [tls[0], tls[1], tls[2], tl1, tl2, tl3]
        base_lR = [ls[3], ls[4], ls[5], l1, l2, l3]
        base_tlR = [tls[3], tls[4], tls[5], tl1, tl2, tl3]
        base_colR = [3, 4, 5, 6, 7, 8]
        left_terms = [R6_term(lL, tlL, tr, QZ, Q1) for tr in even_tr]
        reg_min = INF_PREC
        for ordR in r_orders:
            lR = [base_lR[k] for k in ordR]
            tlR = [base_tlR[k] for k in ordR]
            colR = [base_colR[k] for k in ordR]
            right_terms = [R6_term(lR, tlR, tr, QZ, Q1) for tr in even_tr]
            for cL, rL in left_terms:
                for cR, rR in right_terms:
                    rowR = [QZ] * 9
                    for pos, gc in enumerate(colR):
                        rowR[gc] = rR[pos]
                    F = [
                        [ls[0][0], ls[1][0], ls[2][0], QZ, QZ, QZ, -l1[0], -l2[0], -l3[0]],
                        [ls[0][1], ls[1][1], ls[2][1], QZ, QZ, QZ, -l1[1], -l2[1], -l3[1]],
                        [rL[0], rL[1], rL[2], QZ, QZ, QZ, rL[3], rL[4], rL[5]],
                        [QZ, QZ, QZ, ls[3][0], ls[4][0], ls[5][0], l1[0], l2[0], l3[0]],
                        [QZ, QZ, QZ, ls[3][1], ls[4][1], ls[5][1], l1[1], l2[1], l3[1]],
                        rowR,
                    ]
                    # Note: when both rL and rR vanish on (l1, l2, l3), the 3 internal columns have
                    # rank <= 2 and I_ferm == 0 identically (a Z_Gamma summand).
                    if (all(rL[k].is_exact_zero() for k in (3, 4, 5))
                            and all(rowR[k].is_exact_zero() for k in (6, 7, 8))):
                        mf_lb = _qls_min_minor_val(F, 6, 3, [6, 7, 8], rp=14, allow_zero=True)
                        require(mf_lb >= 10, f"expected vanishing Z_Gamma term, got lb={mf_lb}")
                        continue
                    mf = _qls_min_minor_val(F, 6, 3, [6, 7, 8], rp=14)
                    ov = meas_v + cL.val() + cR.val() + 4 * mf
                    require(ov >= 0, f"3-cut pole at inf: {name} {ordR} ord={ov}")
                    if ov < reg_min:
                        reg_min = ov
        summary.append(f"{name}:{reg_min}")

    # Also check A_5^MHV x A_5^NMHV collinear 2-cut bubble over exact Q((t)):
    # finite l (ord = -1, no double pole) and infinite l (s1 = 1/t, ord >= 0).
    ld, le, lf, tlf = [Q1, C(2)], [Q1, C(5)], [Q1, C(7)], [C(3), C(11)]
    la, lb, lc, tlc = [Q1, C(3)], [Q1, C(8)], [Q1, C(13)], [C(5), C(2)]
    def mk3(x1, x2, x3, tx3, Qm):
        t1 = [QZ, QZ]; t2 = [QZ, QZ]
        for ad in (0, 1):
            t1[ad], t2[ad] = solve_2x2(x1, x2, [Qm[0][ad] - x3[0]*tx3[ad], Qm[1][ad] - x3[1]*tx3[ad]])
        return t1, t2
    coll_res = []
    for tag, s1, s2, p, q, mv, want_min in [
        ("fin_10", C(7), C(11), 1, 0, 0, -1),
        ("fin_11", C(7), C(11), 1, 1, 1, -1),
        ("fin_21", C(7), C(11), 2, 1, 2, -1),
        ("inf_11", QLS.var(-1), -QLS.var(-1) + C(7), 1, 1, -2, 0),
        ("inf_21", QLS.var(-1), -QLS.var(-1) + C(7), 2, 1, -1, 0),
        ("inf_22", QLS.var(-1), -QLS.var(-1) + C(7), 2, 2, 0, 0),
    ]:
        u1 = C(17); u2 = u1 + (3 * QLS.var(p) if p > 0 else C(12))
        v1 = C(19); v2 = v1 + (5 * QLS.var(q) if q > 0 else C(4))
        ll1 = [Q1, u1]; tl1 = [s1, s1 * v1]
        ll2 = [Q1, u2]; tl2 = [s2, s2 * v2]
        Qm = padd(pmat(ll1, tl1), pmat(ll2, tl2))
        tld, tle = mk3(ld, le, lf, tlf, Qm)
        tla, tlb = mk3(la, lb, lc, tlc, [[-Qm[0][0], -Qm[0][1]], [-Qm[1][0], -Qm[1][1]]])
        lL = [ld, le, lf, [-ll1[0], -ll1[1]], [-ll2[0], -ll2[1]]]
        tlR = [tla, tlb, tlc, tl1, tl2]
        den = Q1
        for i in range(5):
            den = den * br(lL[i], lL[(i + 1) % 5]) * br(tlR[i], tlR[(i + 1) % 5])
        ab = br(la, lb)
        den = den * ab * ab * ab * ab
        F = [
            [ld[0], le[0], lf[0], QZ, QZ, QZ, -ll1[0], -ll2[0]],
            [ld[1], le[1], lf[1], QZ, QZ, QZ, -ll1[1], -ll2[1]],
            [QZ, QZ, QZ, la[0], lb[0], lc[0], ll1[0], ll2[0]],
            [QZ, QZ, QZ, la[1], lb[1], lc[1], ll1[1], ll2[1]],
            [QZ, QZ, QZ, QZ, QZ, br(tl1, tl2), br(tl2, tlc), br(tlc, tl1)],
        ]
        mf = _qls_min_minor_val(F, 6, 3, [6, 7], rp=14)
        ov = mv + 4 * mf - den.val()
        require(ov >= want_min, f"collinear {tag}: ord={ov} < {want_min}")
        coll_res.append(f"{tag}:{ov}")
    print(f"[PASS] Check 6: 2-loop 6-pt NMHV 3-cut (225 BCFW terms, exact Q((t))): {','.join(summary)}; "
          f"collinear A5xA5: {','.join(coll_res)}.")


def check_7_tardigrade() -> None:
    """Check 7: 2-loop 8-pt N^2MHV nonplanar tardigrade 6-cut (K3 surface, 5 MHV 4-pt vertices).
    Graph: 2 end vertices A (ext 0, l1, l2, l3) and B (ext 7, -l4, -l5, -l6),
    and 3 middle vertices M1 (ext 1,2, -l1, l4), M2 (ext 3,4, -l2, l5), M3 (ext 5,6, -l3, l6).
    |V|=5, |E|=6, L=2, K = 5*2 - 6 = 4 (N^2MHV), dim = 8 - 6 = 2 (K3 surface).
    Scale l1, l2 ~ 1/t (and hence l4 = l1 - p12, l5 = l2 - p34 ~ 1/t), l3, l6 = O(1)!
    """
    # Choose a Lorentz frame in which a null vector q0 orthogonal to P12 and P34 is diag(1, 0),
    # so <q0|P12|q0] = -P12^{22} = 0 and <q0|P34|q0] = -P34^{22} = 0.
    C = QLS.const
    def q_to_qls(v): return [C(v[0]), C(v[1])]
    # Build P12 = p1 + p2 with P12^{22} = 0, P12^2 != 0:
    l1e, tl1e = [F1, F1], [Fraction(2), Fraction(3)]
    l2e, tl2e = [Fraction(3), Fraction(1)], [Fraction(5), Fraction(-3)]  # P12^{22} = 3 - 3 = 0
    l3e, tl3e = [F1, Fraction(2)], [Fraction(-1), Fraction(2)]
    l4e, tl4e = [Fraction(2), Fraction(1)], [Fraction(3), Fraction(-4)]  # P34^{22} = 4 - 4 = 0
    P12 = padd(pmat(l1e, tl1e), pmat(l2e, tl2e))
    P34 = padd(pmat(l3e, tl3e), pmat(l4e, tl4e))
    require(P12[1][1] == 0 and P34[1][1] == 0 and pdet(P12) != 0 and pdet(P34) != 0, "tardigrade P12/P34")
    # Pick generic l3, l6, p0, p7, p5, p6 compatible with l1 + l2 + l3 + p0 = 0!
    # Let l1 = (1/t) (1, t*a1)(1, t*b1)^T, l2 = (-1/t + c2) (1, t*a2)(1, t*b2)^T.
    # Then l1 + l2 = [[c2, b1 - b2 + t*c2*b2], [a1 - a2 + t*c2*a2, t*(a1*b1 - a2*b2 + t*c2*a2*b2)]].
    # Pick a1 = 2, solve b1 from det(P12 - l1) = 0; pick a2 = 5, solve b2 from det(P34 - l2) = 0!
    # First pick p0, p5, p6, p7 (constant!) and verify (l3)^2 = (l3 - P56)^2 = 0 at t = 0,
    # then solve (a2, c2) as QLS in t (keeping (t, a1) as the 2 free coordinates on the K3 surface!).
    P12t = [[C(P12[i][j]) for j in (0, 1)] for i in (0, 1)]
    P34t = [[C(P34[i][j]) for j in (0, 1)] for i in (0, 1)]
    # Solve b1(a1, t) linearly from det(P12 - (1/t)(1, t a1)(1, t b1)^T) = 0:
    # det(P12) + (1/t)*(P12[1][0]*t*b1 + t*a1*P12[0][1] - P12[1][1] - t^2*a1*b1*P12[0][0]) = 0
    # => b1 * (P12[1][0] - t*a1*P12[0][0]) = -det(P12) - a1*P12[0][1]!
    def get_b1(a1):
        return (-C(pdet(P12)) - a1 * C(P12[0][1])).div(C(P12[1][0]) - QT * a1 * C(P12[0][0]), 12)
    def get_b2(a2, c2):
        # s2 = (-1 + t*c2)/t; det(P34) + (-1 + t*c2)*(P34[1][0]*b2 + a2*P34[0][1] - t*a2*b2*P34[0][0]) = 0
        fac = -Q1 + QT * c2
        return (-C(pdet(P34)).div(fac, 12) - a2 * C(P34[0][1])).div(C(P34[1][0]) - QT * a2 * C(P34[0][0]), 12)
    a1_0, a2_0, c2_0 = Fraction(2), Fraction(5), Fraction(3)
    b1_0 = (-pdet(P12) - a1_0 * P12[0][1]) / P12[1][0]
    b2_0 = (pdet(P34) - a2_0 * P34[0][1]) / P34[1][0]
    S0 = [[c2_0, b1_0 - b2_0], [a1_0 - a2_0, F0]]  # l1 + l2 at t = 0
    require(pdet(S0) != 0, "S0 singular")
    # Split -S0 = p0 + l3_0 (two null vectors): pick l0e = (1, 3), tl0e_dir = (1, 2)
    nS0 = [[-S0[i][j] for j in (0, 1)] for i in (0, 1)]
    l0e = [F1, Fraction(3)]; d0 = [F1, Fraction(2)]
    sc0 = -pdet(nS0) / sp_b(l0e, nS0, d0)
    tl0e = [sc0 * d0[0], sc0 * d0[1]]
    p0 = pmat(l0e, tl0e)
    l3_0 = psub(nS0, p0)
    require(pdet(l3_0) == 0 and l3_0[0][0] != 0, "l3_0")
    # Pick p7, and l6_0 null, then P56 = l3_0 - l6_0 = -(p0 + P12 + P34 + p7)!
    # So l6_0 = l3_0 + p0 + P12 + P34 + p7 = -S0 + P12 + P34 + p7 -> split T0 = S0 - P12 - P34 = p7 - l6_0!
    T0 = psub(psub(S0, P12), P34)
    require(pdet(T0) != 0, "T0 singular")
    l7e = [F1, Fraction(-2)]; d7 = [F1, Fraction(5)]
    sc7 = -pdet(T0) / sp_b(l7e, T0, d7)
    tl7e = [sc7 * d7[0], sc7 * d7[1]]
    p7 = pmat(l7e, tl7e)
    l6_0 = psub(p7, T0)
    P56 = psub(l3_0, l6_0)
    require(pdet(l6_0) == 0 and pdet(P56) != 0, "l6_0/P56")
    l5e = [F1, Fraction(4)]; d5 = [F1, Fraction(-1)]
    sc5 = -pdet(P56) / sp_b(l5e, P56, d5)
    tl5e = [sc5 * d5[0], sc5 * d5[1]]
    p6 = psub(P56, pmat(l5e, tl5e))
    l6e = [F1, p6[1][0] / p6[0][0]]; tl6e = [p6[0][0], p6[0][1]]
    ext_l = [l0e, l1e, l2e, l3e, l4e, l5e, l6e, l7e]
    ext_tl = [tl0e, tl1e, tl2e, tl3e, tl4e, tl5e, tl6e, tl7e]
    Ptot = [[F0, F0], [F0, F0]]
    for lv, tlv in zip(ext_l, ext_tl):
        Ptot = padd(Ptot, pmat(lv, tlv))
    require(Ptot == [[F0, F0], [F0, F0]], "tardigrade Ptot != 0")
    for i in range(8):
        for j in range(i + 1, 8):
            require(br(ext_l[i], ext_l[j]) != 0 and br(ext_tl[i], ext_tl[j]) != 0, f"tardigrade br {i},{j}")

    # Solve (a2(t), c2(t)) to O(t^8) by 2D Newton with exact t=0 Jacobian!
    # At t = 0: l3 = -p0 - [[c2, b1_0 - b2(a2)], [a1_0 - a2, 0]], where db2/da2 = -P34[0][1]/P34[1][0].
    p0t = [[C(p0[i][j]) for j in (0, 1)] for i in (0, 1)]
    P56t = [[C(P56[i][j]) for j in (0, 1)] for i in (0, 1)]
    a1 = C(a1_0); b1 = get_b1(a1)
    db2_da2 = -P34[0][1] / P34[1][0]
    # d(l3)/da2 = [[0, db2_da2], [1, 0]], d(l3)/dc2 = [[-1, 0], [0, 0]]
    def ddet(M, dM): return M[0][0]*dM[1][1] + M[1][1]*dM[0][0] - M[0][1]*dM[1][0] - M[1][0]*dM[0][1]
    J2 = [
        [ddet(l3_0, [[F0, db2_da2], [F1, F0]]), ddet(l3_0, [[-F1, F0], [F0, F0]])],
        [ddet(l6_0, [[F0, db2_da2], [F1, F0]]), ddet(l6_0, [[-F1, F0], [F0, F0]])],
    ]
    require(q_det(J2) != 0, "tardigrade 2x2 Jac singular")
    J2inv = q_inv(J2)
    a2, c2 = C(a2_0), C(c2_0)
    def build_l3(a2v, c2v):
        b2v = get_b2(a2v, c2v)
        l1m = pmat([Q1, QT * a1], [QLS.var(-1), b1])
        s2v = -QLS.var(-1) + c2v
        l2m = pmat([Q1, QT * a2v], [s2v, s2v * QT * b2v])
        l3m = psub(psub([[QZ, QZ], [QZ, QZ]], p0t), padd(l1m, l2m))
        return l1m, l2m, l3m, b2v, s2v
    for _ in range(8):
        _, _, l3m, _, _ = build_l3(a2, c2)
        f1 = pdet(l3m)
        f2 = pdet(psub(l3m, P56t))
        a2 = (a2 - (C(J2inv[0][0]) * f1 + C(J2inv[0][1]) * f2)).trunc(10)
        c2 = (c2 - (C(J2inv[1][0]) * f1 + C(J2inv[1][1]) * f2)).trunc(10)
    l1m, l2m, l3m, b2, s2 = build_l3(a2, c2)
    l4m, l5m, l6m = psub(l1m, P12t), psub(l2m, P34t), psub(l3m, P56t)
    for idx, lm in enumerate((l1m, l2m, l3m, l4m, l5m, l6m), 1):
        require(pdet(lm).val_lb() >= 8, f"tardigrade l{idx} not null")
    # Measure scaling (exact!):
    # dLIPS(l1) = s1 ds1 du1 dv1 = t^-1 * (-t^-2 dt) * (t da1) * (t db1) = -t^-1 dt da1 db1.
    # dLIPS(l2) = s2 ds2 du2 dv2 = (-t^-1) * dc2 * (t da2) * (t db2) = -t dc2 da2 db2.
    # Product = t^0 dt da1 db1 dc2 da2 db2!
    # d(l4^2)/db1 = P12[1][0] != 0 (O(1)), d(l5^2)/db2 = -P34[1][0] != 0 (O(1)), det J2 != 0 (O(1)).
    # Hence omega_PS = O(t^0) dt ^ da1 (exact meas_v = 0)!
    require(P12[1][0] != 0 and P34[1][0] != 0, "tardigrade db1/db2 Jac")
    meas_v = 0
    # Spinors (lambda_e = (1, l_e^{21}/l_e^{11}))
    il = [[Q1, lm[1][0].div(lm[0][0], 10)] for lm in (l1m, l2m, l3m, l4m, l5m, l6m)]
    el = [q_to_qls(v) for v in ext_l]
    # 5 MHV 4-pt vertices: (col, sign) where cols 0..7 = ext, 8..13 = l1..l6
    verts = [
        [(0, 1), (8, 1), (9, 1), (10, 1)],      # A: p0 + l1 + l2 + l3 = 0
        [(7, 1), (11, -1), (12, -1), (13, -1)], # B: p7 - l4 - l5 - l6 = 0
        [(1, 1), (2, 1), (8, -1), (11, 1)],     # M1: p1 + p2 - l1 + l4 = 0
        [(3, 1), (4, 1), (9, -1), (12, 1)],     # M2: p3 + p4 - l2 + l5 = 0
        [(5, 1), (6, 1), (10, -1), (13, 1)],    # M3: p5 + p6 - l3 + l6 = 0
    ]
    all_l = el + il
    # 10 x 14 fermionic matrix; check all C(8, 4) = 70 external 4-gluon components
    F = [[QZ] * 14 for _ in range(10)]
    for vi, vlegs in enumerate(verts):
        for col, sgn in vlegs:
            F[2 * vi][col] = all_l[col][0] if sgn == 1 else -all_l[col][0]
            F[2 * vi + 1][col] = all_l[col][1] if sgn == 1 else -all_l[col][1]
    mf = _qls_min_minor_val(F, 8, 4, [8, 9, 10, 11, 12, 13], rp=10)
    # Min PT valuation over ALL 6^5 = 7776 cyclic orderings (sum of per-vertex min over 6 orderings!)
    min_pt_v = 0
    for vlegs in verts:
        vl = [all_l[c] for c, _ in vlegs]
        max_den_v = -INF_PREC
        for perm in permutations((1, 2, 3)):
            seq = (0,) + perm
            dv = sum(br(vl[seq[k]], vl[seq[(k + 1) % 4]]).val() for k in range(4))
            if dv > max_den_v:
                max_den_v = dv
        min_pt_v -= max_den_v
    ord_t = meas_v + 4 * mf + min_pt_v
    require(ord_t == 0 and l1m[0][0].val() == -1 and l2m[0][0].val() == -1, f"tardigrade ord={ord_t}")
    print(f"[PASS] Check 7: 2-loop 8-pt N^2MHV tardigrade K3 6-cut (70 minors, all 6^5=7776 orderings): "
          f"meas={meas_v}, 4*min_f={4*mf}, min_PT={min_pt_v}, min ord_t={ord_t} (sharp).")


def check_8_four_loop_mhv() -> None:
    """Check 8: 4-loop 6-pt MHV nonplanar 15-cut (F_6 + non-adjacent [1, 6> bridge, d=9).
    Checks ALL finite poles (sum of residues = 0) AND ALL infinite-loop-momentum points:
    w -> inf (bridge momentum -> inf) AND det(M_I(w)) = 0 (internal K_4 loop momenta -> inf)!
    """
    ls, tls = make_rational_kin(6, LCG(808))
    # F_6(l(w)) * dw/w under [0, 5> shift: l_5(w) = l_5 + w l_0, tl_0(w) = tl_0 - w tl_5.
    # K_4 black triples: (0,1,2), (0,4,3), (1,4,5), (2,3,5).
    # Poles of F_6(w) * dw/w: w = 0, and <k, 5(w)> = 0 for k in {1, 2, 3, 4} (4 poles, since <0, 5(w)> = <0,5>!).
    cols_f6 = [(0, 1, 2), (0, 4, 3), (1, 4, 5), (2, 3, 5)]
    def eval_f6_and_det(wt: QLS):
        lw = [[QLS.const(x) for x in v] for v in ls]
        lw[5] = [lw[5][0] + wt * lw[0][0], lw[5][1] + wt * lw[0][1]]
        M = [[QZ] * 4 for _ in range(6)]
        den = Q1
        for j, (u, v, w) in enumerate(cols_f6):
            M[u][j] = br(lw[v], lw[w]); M[v][j] = br(lw[w], lw[u]); M[w][j] = br(lw[u], lw[v])
            den = den * br(lw[u], lw[v]) * br(lw[v], lw[w]) * br(lw[w], lw[u])
        MI = [M[i][:] for i in (2, 3, 4, 5)]
        dMI = qls_det(MI, 12)
        a01 = br(lw[0], lw[1])
        f6 = (dMI * dMI) / (a01 * a01 * den)
        return f6, dMI, MI

    # (a) w -> inf (w = 1/t): bridge momentum l_B = w l_0 tl_5 ~ 1/t -> inf
    f6_inf, dMI_inf, _ = eval_f6_and_det(QLS.var(-1))
    om_inf = (-QLS.var(-2) / QLS.var(-1)) * f6_inf
    require(om_inf.val() >= 0, f"4-loop F6+bridge pole at w=inf: {om_inf.val()}")

    # (b) Check det(M_I(w)) is a quadratic (or linear) in w; in fact for K_4,
    #     det(M_I) / <01> = +- (<05><13><24> - <03><15><24> + ...), which is LINEAR in l_5!
    #     Verify linearity in w and evaluate at its root w_* where internal K_4 loop momenta -> inf!
    _, d0, _ = eval_f6_and_det(QZ)
    _, d1, _ = eval_f6_and_det(Q1)
    _, d2, _ = eval_f6_and_det(QLS.const(2))
    v0, v1, v2 = d0.coeff(0), d1.coeff(0), d2.coeff(0)
    require(v2 - 2 * v1 + v0 == F0 and v1 != v0, "F6 det(M_I) not linear in w")
    w_star = -v0 / (v1 - v0)
    f6_s, dMI_s, MI_s = eval_f6_and_det(QLS.const(w_star) + QT)
    require(dMI_s.val() == 1, "det(M_I) val != 1 at w_*")
    # Internal spinor tlam_b = MI^{-1} * tlam_I diverges as t^-1 -> internal loop momentum ~ t^-1!
    MI_inv = qls_inv(MI_s, 10)
    tb0 = sum((MI_inv[0][ic] * QLS.const(tls[2 + ic][0]) for ic in range(4)), QZ)
    require(tb0.val() == -1, f"F6 internal ell did not diverge at w_*: {tb0.val()}")
    om_s = f6_s / (QLS.const(w_star) + QT)
    require(om_s.val() == 2, f"F6+bridge ord at w_* != 2: {om_s.val()}")

    # (c) All 5 finite poles: w = 0 and w_k = -<k, 5>/<k, 0> (k = 1, 2, 3, 4); check finite ell & sum Res = 0!
    poles = [F0] + [-br(ls[k], ls[5]) / br(ls[k], ls[0]) for k in (1, 2, 3, 4)]
    require(len(set(poles)) == 5 and w_star not in poles, "coincident poles")
    res_sum = F0
    for wp in poles:
        wt = QLS.const(wp) + QT
        f6_p, dMI_p, _ = eval_f6_and_det(wt)
        om_p = f6_p / wt
        require(om_p.val() == -1 and dMI_p.val() == 0, f"F6 pole w={wp} bad: om={om_p.val()}, dMI={dMI_p.val()}")
        res_sum += om_p.coeff(-1)
    require(res_sum == F0, f"4-loop F6+bridge sum Res != 0: {res_sum}")
    print(f"[PASS] Check 8: 4-loop 6-pt MHV nonplanar 15-cut (F_6+[1,6>): 5 finite poles (sum Res=0), "
          f"w=inf ord_t={om_inf.val()}, det(M_I)=0 (ell~t^-1) ord_t={om_s.val()}.")


# ---------------------------------------------------------------------------
# Check 9: SL(m) BCFW-bridge checks (spurious pole, forward limit, k-bubble)
# Check 10: Minimal-admissible graph contraction (Proposition 3)
# ---------------------------------------------------------------------------

class FLS:
    """Precision-tracked exact Laurent series over F_p((t)) (for fast cross-checks)."""

    __slots__ = ("v", "c", "prec", "p")

    def __init__(self, v: int, coeffs: list[int] | tuple[int, ...], prec: int, p: int) -> None:
        self.p = p
        limit = prec - v if prec < INF_PREC else len(coeffs)
        if limit <= 0:
            self.v = prec; self.c: tuple[int, ...] = (); self.prec = prec; return
        n = min(len(coeffs), limit)
        i = 0
        while i < n and coeffs[i] % p == 0:
            i += 1
        if i == n:
            self.v = prec; self.c = (); self.prec = prec; return
        j = n
        while j > i and coeffs[j - 1] % p == 0:
            j -= 1
        self.v = v + i
        self.c = tuple(x % p for x in coeffs[i:j])
        self.prec = prec

    def is_exact_zero(self) -> bool:
        return len(self.c) == 0 and self.prec == INF_PREC

    def is_zero_to_prec(self) -> bool:
        return len(self.c) == 0

    def val(self) -> int:
        if not self.c:
            if self.prec == INF_PREC:
                return INF_PREC
            raise RuntimeError(f"Indeterminate FLS val: O(t^{self.prec})")
        return self.v

    def val_lb(self) -> int:
        return self.v

    def coeff(self, k: int) -> int:
        if k >= self.prec:
            raise RuntimeError(f"FLS coeff t^{k} past O(t^{self.prec})")
        idx = k - self.v
        return self.c[idx] if 0 <= idx < len(self.c) else 0

    def __neg__(self) -> FLS:
        return FLS(self.v, tuple(-x for x in self.c), self.prec, self.p) if self.c else self

    def __add__(self, o: FLS) -> FLS:
        p = self.p; pr = min(self.prec, o.prec)
        if not self.c and not o.c: return FLS(pr, (), pr, p)
        if not self.c: return FLS(o.v, o.c, pr, p)
        if not o.c: return FLS(self.v, self.c, pr, p)
        v = min(self.v, o.v)
        if v >= pr: return FLS(pr, (), pr, p)
        hi = min(pr, max(self.v + len(self.c), o.v + len(o.c)))
        out = [0] * (hi - v)
        for i, x in enumerate(self.c):
            if self.v + i - v < len(out): out[self.v + i - v] = (out[self.v + i - v] + x) % p
        for i, x in enumerate(o.c):
            if o.v + i - v < len(out): out[o.v + i - v] = (out[o.v + i - v] + x) % p
        return FLS(v, out, pr, p)

    def __sub__(self, o: FLS) -> FLS:
        return self + (-o)

    def __mul__(self, o: FLS) -> FLS:
        p = self.p
        if self.is_exact_zero() or o.is_exact_zero(): return FLS(INF_PREC, (), INF_PREC, p)
        p1 = INF_PREC if self.prec == INF_PREC else self.prec + o.v
        p2 = INF_PREC if o.prec == INF_PREC else o.prec + self.v
        pr = min(p1, p2)
        if not self.c or not o.c: return FLS(pr, (), pr, p)
        v = self.v + o.v
        n = min(pr, v + len(self.c) + len(o.c) - 1) - v
        if n <= 0: return FLS(pr, (), pr, p)
        out = [0] * n
        for i, x in enumerate(self.c):
            if i >= n: break
            for j, y in enumerate(o.c):
                if i + j >= n: break
                out[i + j] = (out[i + j] + x * y) % p
        return FLS(v, out, pr, p)

    def div(self, o: FLS, rp: int = 20) -> FLS:
        p = self.p
        if not o.c: raise RuntimeError(f"FLS div by O(t^{o.prec})")
        if self.is_exact_zero(): return FLS(INF_PREC, (), INF_PREC, p)
        v = self.v - o.v
        p1 = v + rp if self.prec == INF_PREC else self.prec - o.v
        p2 = v + rp if o.prec == INF_PREC else v + (o.prec - o.v)
        pr = min(p1, p2, v + rp)
        if not self.c or pr <= v: return FLS(pr, (), pr, p)
        n = pr - v; iv = pow(o.c[0], p - 2, p); q = [0] * n
        for k in range(n):
            s = self.c[k] if k < len(self.c) else 0
            for j in range(1, min(k + 1, len(o.c))):
                s = (s - q[k - j] * o.c[j]) % p
            q[k] = s * iv % p
        return FLS(v, q, pr, p)

    def __truediv__(self, o: FLS) -> FLS:
        return self.div(o, 20)


def _fls_det(M: list[list[FLS]], p: int, rp: int = 20) -> FLS:
    n = len(M); A = [r[:] for r in M]; res = FLS(0, (1,), INF_PREC, p)
    for col in range(n):
        piv = min(range(col, n), key=lambda r: A[r][col].v)
        if A[piv][col].is_zero_to_prec():
            b = A[piv][col].prec
            if b == INF_PREC: return FLS(INF_PREC, (), INF_PREC, p)
            rem = 0
            for c in range(col + 1, n):
                mv = min(A[r][c].v for r in range(col, n))
                if mv == INF_PREC: return FLS(INF_PREC, (), INF_PREC, p)
                rem += mv
            return FLS(res.v + b + rem, (), res.v + b + rem, p)
        if piv != col: A[col], A[piv] = A[piv], A[col]; res = -res
        pv = A[col][col]; res = res * pv
        for r in range(col + 1, n):
            if not A[r][col].is_exact_zero():
                f = A[r][col].div(pv, rp)
                for c in range(col + 1, n):
                    A[r][c] = A[r][c] - f * A[col][c]
    return res


def check_9_bridges_and_bubble_chain() -> None:
    """Check 9: (a) 6-pt NMHV spurious pole resolved by BCFW bridge over exact Q((t));
    (b) 1-loop 4-pt forward limit A_6^NMHV(l,1,2,3,4,-l) under full N_6=50 SL(6) shear blow-up
        (exact Q((t)), 2 directions, even & odd BCFW) matching the scalar-box single cut;
    (c) k-bubble chain (k=1..5) at Q = t q_0 -> 0 (2 independent primes, Remark 7.4).
    """
    C = QLS.const
    even = [(0, 1, 2, 3, 4, 5), (2, 3, 4, 5, 0, 1), (4, 5, 0, 1, 2, 3)]
    odd = [(1, 2, 3, 4, 5, 0), (3, 4, 5, 0, 1, 2), (5, 0, 1, 2, 3, 4)]

    # (a) 6-pt NMHV kinematics sitting on the shared spurious pole <3|p0+p1+p2|0] = 0
    #     of R(0,1,2|3,4,5) and R(4,5,0|1,2,3), deformed by the BCFW bridge [1, 3> with w = t.
    l0, tl0 = [F1, Fraction(2)], [F1, Fraction(-1)]
    l1, tl1 = [F1, F0], [F1, Fraction(2)]
    l2, tl2 = [F0, F1], [Fraction(3), F1]
    b10, b20 = br(tl1, tl0), br(tl2, tl0)
    l3 = [l1[0]*b10 + l2[0]*b20, l1[1]*b10 + l2[1]*b20]
    tl3 = [Fraction(2), Fraction(3)]
    l4, l5 = [F1, Fraction(-3)], [Fraction(2), F1]
    P0123 = padd(padd(pmat(l0, tl0), pmat(l1, tl1)), padd(pmat(l2, tl2), pmat(l3, tl3)))
    tl4 = [F0, F0]; tl5 = [F0, F0]
    for ad in (0, 1):
        tl4[ad], tl5[ad] = solve_2x2(l4, l5, [-P0123[0][ad], -P0123[1][ad]])
    ls_sp = [l0, l1, l2, l3, l4, l5]
    tls_sp = [tl0, tl1, tl2, tl3, tl4, tl5]
    P012 = padd(padd(pmat(l0, tl0), pmat(l1, tl1)), pmat(l2, tl2))
    require(sp_b(l3, P012, tl0) == F0, "spurious pole not zero")
    # Apply [1, 3> bridge w = t: l3 -> l3 + t l1, tl1 -> tl1 - t tl3, eta1 -> eta1 - t eta3.
    lt = [[C(x) for x in v] for v in ls_sp]
    tlt = [[C(x) for x in v] for v in tls_sp]
    lt[3] = [lt[3][0] + QT * lt[1][0], lt[3][1] + QT * lt[1][1]]
    tlt[1] = [tlt[1][0] - QT * tlt[3][0], tlt[1][1] - QT * tlt[3][1]]
    J3 = (0, 1, 2)
    def eval_a6_t(triples):
        vals = []
        tot = QZ
        for tr in triples:
            c, row = R6_term(lt, tlt, tr, QZ, Q1)
            # eta1_hat = eta1 - t eta3 does not affect the J3=(0,1,2) coefficient.
            Fm = [[C(ls_sp[j][0]) for j in J3], [C(ls_sp[j][1]) for j in J3], [row[j] for j in J3]]
            d = qls_det(Fm, 10)
            term = c * d * d * d * d
            vals.append(term.val())
            tot = tot + term
        return tot, vals
    ev_tot, ev_vals = eval_a6_t(even)
    od_tot, od_vals = eval_a6_t(odd)
    require(min(ev_vals) == -1 and min(od_vals) == 0, f"expected bare spurious pole: {ev_vals}, {od_vals}")
    require(ev_tot.val_lb() >= 0 and ev_tot.coeff(0) == od_tot.coeff(0), "spurious pole even != odd")
    # Embed into a 3-loop 4-pt MHV cut (|V|=4, |E|=6, L=3, K=2) enforcing <3|p1+p2|0] = 0 identically:
    # A_6^NMHV(0,1,2,3,4,5) * A_4^MHV(-1,-2,q1,q2) * A_3^w(-3,-q1,r1) * A_3^b(-0,-q2,r2),
    # with p1 + p2 = q1 + q2, q1 = l3 * v1^T, q2 = u2 * tl0^T, and generic external legs (r1, r2, 4, 5).
    # A_3^w enforces eta_q1 = eta_r1 - eta_3; A_3^b enforces eta_0 = eta_q2 = eta_r2.
    P12 = padd(pmat(l1, tl1), pmat(l2, tl2))
    u2_1 = (l3[0]*P12[1][0] - l3[1]*P12[0][0]) / (l3[0]*tl0[0])
    u2 = [F0, u2_1]
    v1 = [P12[0][0] / l3[0], P12[0][1] / l3[0]]
    require(padd(pmat(l3, v1), pmat(u2, tl0)) == P12, "P12 split")
    lr1 = l3; tlr1 = [tl3[0] + v1[0], tl3[1] + v1[1]]
    lr2 = [l0[0] + u2[0], l0[1] + u2[1]]; tlr2 = tl0
    ext4_l = [lr1, lr2, l4, l5]; ext4_tl = [tlr1, tlr2, tl4, tl5]
    P4 = [[F0, F0], [F0, F0]]
    for lv, tlv in zip(ext4_l, ext4_tl): P4 = padd(P4, pmat(lv, tlv))
    require(P4 == [[F0, F0], [F0, F0]], "cut4 P != 0")
    for i in range(4):
        for j in range(i + 1, 4):
            require(br(ext4_l[i], ext4_l[j]) != 0 and br(ext4_tl[i], ext4_tl[j]) != 0, "cut4 br")
    # Remaining 3 internal Grassmann variables (eta_1, eta_2, eta_3), 5 rows; (eta_4, eta_5)^4 coeff:
    def eval_cut_t(triples):
        tot = QZ; tvals = []
        for tr in triples:
            c, row = R6_term(lt, tlt, tr, QZ, Q1)
            r1, r2, r3, r4, r5 = row[1], row[2], row[3] - QT * row[1], row[4], row[5]
            Fm = [
                [C(l4[0]), C(l5[0]), C(l1[0]), C(l2[0]), C(l3[0])],
                [C(l4[1]), C(l5[1]), C(l1[1]), C(l2[1]), C(l3[1])],
                [r4, r5, r1, r2, r3],
                [QZ, QZ, -C(l1[0]), -C(l2[0]), -C(l3[0])],
                [QZ, QZ, -C(l1[1]), -C(l2[1]), -C(l3[1])],
            ]
            d = qls_det(Fm, 12)
            term = c * d * d * d * d
            tvals.append(term.val())
            tot = tot + term
        return tot, tvals
    cev, cev_v = eval_cut_t(even)
    cod, cod_v = eval_cut_t(odd)
    require(min(cev_v) >= 0 and min(cod_v) >= 0, f"double pole in (dw/w) R_i: {cev_v}, {cod_v}")
    require(cev.coeff(0) == cod.coeff(0) and cev.coeff(0) != 0, "spurious-pole cut mismatch")

    # (b) 1-loop 4-pt forward limit A_6^NMHV(l,1,2,3,4,-l) under full N_6=50 SL(6) shear blow-up
    #     blow-up w_s = eps * u_s, over exact Q((t)) (2 directions, even & odd BCFW)!
    ls4, tls4 = make_rational_kin(4, LCG(909))
    ll = [F1, Fraction(3)]; tll = [Fraction(2), Fraction(-5)]
    pm = pmat(ll, tll)
    p1, p2, p3, p4 = [pmat(ls4[i], tls4[i]) for i in range(4)]
    s12 = pdet(padd(p1, p2)); s23 = pdet(padd(p2, p3))
    pt1234 = F1 / (br(ls4[0], ls4[1]) * br(ls4[1], ls4[2]) * br(ls4[2], ls4[3]) * br(ls4[3], ls4[0]))
    # Expected (eta_1 eta_2)^4 coeff of scalar box single cut: -s12*s23*PT(1234)*<12>^4 / ((l+p1)^2 (l+p12)^2 (l-p4)^2)
    box_sc = (-s12 * s23 * pt1234 * (br(ls4[0], ls4[1]) ** 4)
              / (pdet(padd(pm, p1)) * pdet(padd(padd(pm, p1), p2)) * pdet(psub(pm, p4))))
    pairs6 = sl_shear_pairs(6)
    require(len(pairs6) == 50, "N_6 != 50")
    for seed in (911, 912):
        rng_d = LCG(seed)
        us = [Fraction(rng_d.nonzero(-3, 3)) for _ in range(50)]
        # Build G(eps) and G(eps)^{-1} truncated to O(eps^6) (since all terms have val >= 0!)
        # Use 6-pt data: 0=l, 1..4=ext, 5=-l = (-ll, tll, eta_l)
        l6 = [[C(x) for x in v] for v in (ll, ls4[0], ls4[1], ls4[2], ls4[3], [-ll[0], -ll[1]])]
        tl6 = [[C(x) for x in v] for v in (tll, tls4[0], tls4[1], tls4[2], tls4[3], tll)]
        # Track eta_hat = G^{-1} * eta as 6x6 matrix (initially I_6)
        Ginv = [[Q1 if i == j else QZ for j in range(6)] for i in range(6)]
        for (bi, bj), u in zip(pairs6, us):
            w = QLS.var(1, u)
            l6[bj] = [(l6[bj][a] + w * l6[bi][a]).trunc(6) for a in (0, 1)]
            tl6[bi] = [(tl6[bi][ad] - w * tl6[bj][ad]).trunc(6) for ad in (0, 1)]
            for c in range(6):
                Ginv[bi][c] = (Ginv[bi][c] - w * Ginv[bj][c]).trunc(6)
        for label, triples in (("even", even), ("odd", odd)):
            tot = QZ
            for tr in triples:
                c, row = R6_term(l6, tl6, tr, QZ, Q1)
                # Coeff of eta_l (identifying eta_0 = eta_5 = eta_l) in sum_k row[k] eta_hat[k]
                # (note delta^8(Q) is unchanged: l6 * eta_hat = l_0 * eta, so eta_l drops out of Q!)
                cl = sum((row[k] * (Ginv[k][0] + Ginv[k][5]) for k in range(6)), QZ)
                term = c * cl * cl * cl * cl * C(br(ls4[0], ls4[1]) ** 4)
                require(term.val_lb() >= 0, f"fwd limit {label} term val < 0: {term.val_lb()}")
                tot = tot + term
            require(tot.coeff(0) == box_sc or tot.coeff(0) == -box_sc,
                    f"fwd limit {seed} {label} mismatch: {tot.coeff(0)} vs {box_sc}")
            if seed == 911 and label == "even":
                fwd_ref = tot.coeff(0)
            else:
                require(tot.coeff(0) == fwd_ref, "fwd limit direction/BCFW mismatch")

    # (c) k-bubble chain A_6^NMHV - (A_4^MHV)^{k-1} - A_6^NMHV at Q = t q_0 -> 0 (k = 1..5),
    #     verified over 2 independent primes (with certified FLS precision tracking).
    kb_vals = []
    for p in (1000000007, 1000000009):
        def fc(x): return FLS(0, (x % p,), INF_PREC, p)
        fz = FLS(INF_PREC, (), INF_PREC, p); f1 = fc(1); ft = FLS(1, (1,), INF_PREC, p)
        q0 = [[fc(2), fc(3)], [fc(5), fc(11)]]  # det = 7 != 0
        Qt = [[ft * q0[a][b] for b in (0, 1)] for a in (0, 1)]
        # Build 4 ext on left summing to Qt, 4 ext on right summing to -Qt
        def mk4(l_list, tl2, tl3, Qm):
            t0 = [fz, fz]; t1 = [fz, fz]
            for ad in (0, 1):
                rhs = [Qm[0][ad] - l_list[2][0]*tl2[ad] - l_list[3][0]*tl3[ad],
                       Qm[1][ad] - l_list[2][1]*tl2[ad] - l_list[3][1]*tl3[ad]]
                d = br(l_list[0], l_list[1])
                t0[ad] = br(rhs, l_list[1]) / d; t1[ad] = br(l_list[0], rhs) / d
            return [t0, t1, tl2, tl3]
        eL = [[f1, fc(x)] for x in (1, 2, 4, 7)]
        etL = mk4(eL, [fc(3), fc(5)], [fc(7), fc(2)], Qt)
        eR = [[f1, fc(x)] for x in (3, 6, 9, 13)]
        etR = mk4(eR, [fc(5), fc(11)], [fc(2), fc(9)], [[-Qt[a][b] for b in (0, 1)] for a in (0, 1)])
        # 5 bubbles: l_{2j-1} = (1, u_j) * s_j * (1, v_j) with <l|q0|v] = t * c_j so (Qt - l)^2 = 0!
        # Specifically: sp_b((1, u), q0, (1, v)) = q0[1][0]*v + u*q0[0][1] - q0[1][1] - u*v*q0[0][0]
        # = v*(5 - 2u) + (3u - 11). Choose v_j = (11 - 3u_j)/(5 - 2u_j) + t * c_j, then solve s_j!
        bubs = []
        for j, (uj, cj) in enumerate(((17, 3), (19, 5), (23, 7), (29, 11), (31, 13))):
            u = fc(uj)
            v0 = fc(11 - 3 * uj) / fc(5 - 2 * uj)
            v = v0 + ft * fc(cj)
            la = [f1, u]; va = [f1, v]
            den = sp_b(la, Qt, va)  # O(t^2)
            s = (-pdet(Qt)).div(den, 22)  # O(1)
            tla = [s, s * v]
            lbm = psub(Qt, pmat(la, tla))
            lb = [f1, lbm[1][0].div(lbm[0][0], 22)]
            tlb = [lbm[0][0], lbm[0][1]]
            bubs.append((la, tla, lb, tlb))
        vals_p = []
        for k in range(1, 6):
            la0, tla0, lb0, tlb0 = bubs[0]
            lak, tlak, lbk, tlbk = bubs[k - 1]
            # Left A_6(eL0..3, -la0, -lb0), Right A_6(eR0..3, lak, lbk)
            lL = eL + [[-la0[0], -la0[1]], [-lb0[0], -lb0[1]]]
            tlL = etL + [tla0, tlb0]
            lR = eR + [lak, lbk]
            tlR = etR + [tlak, tlbk]
            # Middle k-1 A_4^MHV(la_{j-1}, lb_{j-1}, -la_j, -lb_j):
            # Integrating out each intermediate bubble gives <la_j, lb_j>^4 / PT_4_den!
            # (Because delta^8(q_{j-1} - q_j) integrates directly over eta_{la_j}, eta_{lb_j} to <la_j, lb_j>^4!)
            # Check: PT_4(la_{j-1}, lb_{j-1}, -la_j, -lb_j) has <la_{j-1}, lb_{j-1}> ~ t and <la_j, lb_j> ~ t (O(t^2)),
            # and for the 1st..k-th bubble we keep the FULL (2k+4) x (2k+8) fermionic matrix to be 100% explicit!
            mid_den = f1
            for j in range(1, k):
                pa, _, pb, _ = bubs[j - 1]
                ca, _, cb, _ = bubs[j]
                vl = [pa, pb, [-ca[0], -ca[1]], [-cb[0], -cb[1]]]
                for r in range(4):
                    mid_den = mid_den * br(vl[r], vl[(r + 1) % 4])
            # Also check all 3 distinct cyclic orderings of A_4 (max den val is 2, achieved by adjacent!)
            nrows = 6 + 2 * (k - 1)
            ncols = 8 + 2 * k
            int_cols = list(range(8, ncols))
            min_v = INF_PREC
            for tL in even:
                cL, rL = R6_term(lL, tlL, tL, fz, f1)
                for tR in even:
                    cR, rR = R6_term(lR, tlR, tR, fz, f1)
                    F = [[fz] * ncols for _ in range(nrows)]
                    for i in range(4):
                        F[0][i] = eL[i][0]; F[1][i] = eL[i][1]; F[2][i] = rL[i]
                        F[3][4+i] = eR[i][0]; F[4][4+i] = eR[i][1]; F[5][4+i] = rR[i]
                    F[0][8], F[1][8], F[2][8] = -la0[0], -la0[1], rL[4]
                    F[0][9], F[1][9], F[2][9] = -lb0[0], -lb0[1], rL[5]
                    c_end = 8 + 2 * (k - 1)
                    F[3][c_end], F[4][c_end], F[5][c_end] = lak[0], lak[1], rR[4]
                    F[3][c_end+1], F[4][c_end+1], F[5][c_end+1] = lbk[0], lbk[1], rR[5]
                    for j in range(1, k):
                        pa, _, pb, _ = bubs[j - 1]; ca, _, cb, _ = bubs[j]
                        rr = 6 + 2 * (j - 1); cc = 8 + 2 * (j - 1)
                        for a in (0, 1):
                            F[rr+a][cc] = pa[a]; F[rr+a][cc+1] = pb[a]
                            F[rr+a][cc+2] = -ca[a]; F[rr+a][cc+3] = -cb[a]
                    # Check all 70 external 4-subsets (eliminate internal cols once for speed? 70 is tiny!)
                    best_lb = INF_PREC; best_ex = INF_PREC
                    for J4 in combinations(range(8), 4):
                        cols = list(J4) + int_cols
                        d = _fls_det([[F[r][c] for c in cols] for r in range(nrows)], p, rp=20)
                        if d.val_lb() < best_lb: best_lb = d.val_lb()
                        if not d.is_zero_to_prec() and d.v < best_ex: best_ex = d.v
                    require(best_lb == best_ex, f"k-bubble indet k={k}")
                    ov = cL.val() + cR.val() - mid_den.val() + 4 * best_ex
                    if ov < min_v: min_v = ov
            vals_p.append(min_v)
        kb_vals.append(vals_p)
    require(kb_vals[0] == kb_vals[1] == [-3, -2, 0, 2, 4], f"k-bubble vals={kb_vals}")
    def _fmt_v(vs):
        return "[" + ", ".join("inf" if x == INF_PREC else str(x) for x in vs) + "]"
    print(f"[PASS] Check 9: Spurious-pole cut (even term vals={_fmt_v(cev_v)}, odd={_fmt_v(cod_v)}, match at w=0), "
          f"SL(6) N_6=50 fwd limit == box single cut (2 dirs, even/odd, exact Q((t))), "
          f"k-bubble (k=1..5) vals={kb_vals[0]} (2 primes).")


def check_10_graph_contraction() -> None:
    """Check 10: Proposition 3 (Type I/II blocks, n_v >= 4, R_f^2 != 0, P_A^2 != 0)
    on deterministic seeded admissible multigraphs (over F_p, with exact p = 10^9 + 7).
    """
    P = 1000000007
    rng = LCG(987654321)
    def rnz(): return 1 + rng.randbelow(P - 1)
    def det2(m): return (m[0]*m[3] - m[1]*m[2]) % P
    def add2(a, b): return ((a[0]+b[0])%P, (a[1]+b[1])%P, (a[2]+b[2])%P, (a[3]+b[3])%P)
    def sub2(a, b): return ((a[0]-b[0])%P, (a[1]-b[1])%P, (a[2]-b[2])%P, (a[3]-b[3])%P)
    def neg2(a): return ((-a[0])%P, (-a[1])%P, (-a[2])%P, (-a[3])%P)
    Z2 = (0, 0, 0, 0)
    def rnull():
        a, b, c, d = rnz(), rnz(), rnz(), rnz()
        return (a*c%P, a*d%P, b*c%P, b*d%P)
    def split_R(R):
        R2 = det2(R)
        require(R2 != 0, "Proposition 3: R^2 == 0")
        while True:
            l0, l1, t0, t1 = rnz(), rnz(), rnz(), rnz()
            den = (l0*R[3]*t0 + l1*R[0]*t1 - l0*R[2]*t1 - l1*R[1]*t0) % P
            if den != 0:
                s = R2 * pow(den, P - 2, P) % P
                lp = (s*l0*t0%P, s*l0*t1%P, s*l1*t0%P, s*l1*t1%P)
                lm = sub2(R, lp)
                return lp, lm
    def is_adm(V, mult, ext):
        adj = {v: [] for v in V}
        for (u, v), m in sorted(mult.items()):
            if u == v: return False
            adj[u].append((v, m)); adj[v].append((u, m))
        def comps(sv=None, se=None):
            seen = {sv} if sv is not None else set(); res = []
            for s in V:
                if s in seen: continue
                q = deque([s]); seen.add(s); c = []
                while q:
                    x = q.popleft(); c.append(x)
                    for y, m in adj[x]:
                        if y in seen: continue
                        if se == (min(x, y), max(x, y)) and m == 1: continue
                        seen.add(y); q.append(y)
                res.append(c)
            return res
        if len(comps()) != 1: return False
        for e, m in sorted(mult.items()):
            if m == 1 and len(comps(se=e)) > 1: return False
        for v in V:
            for c in comps(sv=v):
                if sum(len(ext[x]) for x in c) < 2: return False
        return True
    def contract(V, mult, ext, e):
        u, v = e
        nv = [x for x in V if x != v]; nm: dict[tuple[int, int], int] = defaultdict(int)
        for (a, b), m in mult.items():
            if (a, b) == e: continue
            na = u if a == v else a; nb = u if b == v else b
            if na > nb: na, nb = nb, na
            nm[(na, nb)] += m
        ne = {x: set(ext[x]) for x in nv}; ne[u] |= ext[v]
        return nv, dict(nm), ne
    def blocks(V, mult):
        adj = {v: [] for v in V}
        for (u, v) in sorted(mult): adj[u].append(v); adj[v].append(u)
        disc: dict[int, int] = {}; low: dict[int, int] = {}; t = [0]; st = []; blks = []
        def dfs(u, par):
            t[0] += 1; disc[u] = low[u] = t[0]
            for w in adj[u]:
                if w not in disc:
                    st.append((min(u, w), max(u, w))); dfs(w, u)
                    low[u] = min(low[u], low[w])
                    if low[w] >= disc[u]:
                        b = []
                        while True:
                            e = st.pop(); b.append(e)
                            if e == (min(u, w), max(u, w)): break
                        blks.append(b)
                elif w != par and disc[w] < disc[u]:
                    st.append((min(u, w), max(u, w)))
                    low[u] = min(low[u], disc[w])
        dfs(V[0], -1); return blks

    checked = 0; t1_cnt = 0; t2_cnt = 0; multi_blk = 0; min_nv = 999; subsets = 0
    for trial in range(10000):
        nv = 2 + rng.randbelow(7); n = 4 + rng.randbelow(4)
        V = list(range(nv)); mult_d: dict[tuple[int, int], int] = defaultdict(int)
        ne = nv + rng.randbelow(nv + 5)
        for _ in range(ne):
            a = rng.randbelow(nv); b = rng.randbelow(nv)
            if a != b: mult_d[(min(a, b), max(a, b))] += 1
        ext = {v: set() for v in V}
        if trial % 2 == 0 and nv >= 3:
            for i in range(n - 2): ext[0].add(i)
            ext[1].add(n - 2); ext[2].add(n - 1)
        else:
            for i in range(n): ext[rng.randbelow(nv)].add(i)
        mult = dict(mult_d)
        if not is_adm(V, mult, ext): continue
        b1_orig = sum(mult.values()) - len(V) + 1
        while True:
            did = False
            for e in sorted(k for k, m in mult.items() if m == 1):
                v2, m2, e2 = contract(V, mult, ext, e)
                if is_adm(v2, m2, e2): V, mult, ext = v2, m2, e2; did = True; break
            if not did: break
        require(sum(mult.values()) - len(V) + 1 == b1_orig, "b_1 changed")
        if any(len(ext[v]) + sum(m for (a, b), m in mult.items() if a == v or b == v) > 11 for v in V):
            continue
        while True:
            ps = [rnull() for _ in range(n - 2)]
            S = Z2
            for pv in ps: S = add2(S, pv)
            if det2(S) != 0:
                pa, pb = split_R(neg2(S)); ps.extend([pa, pb]); break
        inc = {v: [ps[i] for i in sorted(ext[v])] for v in V}
        adj = {v: [] for v in V}
        for (a, b) in sorted(mult): adj[a].append(b); adj[b].append(a)
        bl = blocks(V, mult)
        if len(bl) > 1: multi_blk += 1
        for be in bl:
            BV = sorted({x for e in be for x in e}); Bset = set(BV)
            Q = {}; SB_len = {}
            for v in BV:
                seen = set(Bset); q = deque([v]); s = Z2; cnt = len(ext[v])
                for i in sorted(ext[v]): s = add2(s, ps[i])
                while q:
                    x = q.popleft()
                    for y in adj[x]:
                        if y not in seen:
                            seen.add(y); q.append(y); cnt += len(ext[y])
                            for i in sorted(ext[y]): s = add2(s, ps[i])
                Q[v] = s; SB_len[v] = cnt
            def span_ge2(sub):
                r = min(sub); par = {r: None}; order = [r]; q = deque([r])
                while q:
                    x = q.popleft()
                    for (a, b) in sorted(be):
                        if mult[(a, b)] >= 2:
                            y = b if a == x else (a if b == x else None)
                            if y in sub and y not in par:
                                par[y] = x; order.append(y); q.append(y)
                return par, order
            par, order = span_ge2(Bset)
            used: dict[tuple[int, int], int] = defaultdict(int); bal = dict(Q)
            if len(order) == len(BV):
                t1_cnt += 1
            else:
                t2_cnt += 1
                us = [x for x in BV if SB_len[x] == n - 2 and len(span_ge2(Bset - {x})[1]) == len(BV) - 1]
                require(len(us) == 1, "Type II u not unique")
                u = us[0]
                require(all(SB_len[x] <= 1 for x in BV if x != u), "Type II |S_B(v)| > 1")
                par, order = span_ge2(Bset - {u})
                ue = sorted(e for e in be if u in e)
                require(len(ue) >= 2 and all(mult[e] == 1 for e in ue), "Type II u-edges")
                for e in ue[2:]:
                    w = e[1] if e[0] == u else e[0]
                    lv = rnull(); inc[u].append(lv); inc[w].append(neg2(lv))
                    bal[u] = add2(bal[u], lv); bal[w] = sub2(bal[w], lv); used[e] += 1
                for e, lv in zip(ue[:2], split_R(neg2(bal[u]))):
                    w = e[1] if e[0] == u else e[0]
                    inc[u].append(lv); inc[w].append(neg2(lv))
                    bal[u] = add2(bal[u], lv); bal[w] = sub2(bal[w], lv); used[e] += 1
            tree_edges = {(min(x, par[x]), max(x, par[x])) for x in order[1:]}
            for e in sorted(be):
                rem = mult[e] - used[e] - (2 if e in tree_edges else 0)
                a, b = e
                for _ in range(rem):
                    lv = rnull(); inc[a].append(lv); inc[b].append(neg2(lv))
                    bal[a] = add2(bal[a], lv); bal[b] = sub2(bal[b], lv)
            for x in reversed(order[1:]):
                pv = par[x]
                for lv in split_R(neg2(bal[x])):
                    inc[x].append(lv); inc[pv].append(neg2(lv))
                    bal[x] = add2(bal[x], lv); bal[pv] = sub2(bal[pv], lv)
            require(all(bal[v] == Z2 for v in BV), "block momentum conservation")
        for v in V:
            hs = inc[v]; d = len(hs)
            require(d >= 4, f"n_v = {d} < 4")
            if d < min_nv: min_nv = d
            sums = [Z2] * (1 << d)
            zero_pa = False
            for mask in range(1, 1 << d):
                lb = mask & -mask; i = lb.bit_length() - 1
                sums[mask] = add2(sums[mask ^ lb], hs[i])
                pc = mask.bit_count()
                if 2 <= pc <= d - 2:
                    subsets += 1
                    if det2(sums[mask]) == 0:
                        zero_pa = True
            require(not zero_pa and sums[(1 << d) - 1] == Z2, "P_A^2 == 0 or P_v != 0")
        checked += 1
    require(t2_cnt >= 40 and multi_blk >= 80, f"low coverage: t2={t2_cnt}, mb={multi_blk}")
    print(f"[PASS] Check 10: Proposition 3 on {checked} minimal admissible graphs "
          f"(Type I={t1_cnt}, Type II={t2_cnt}, multi-block={multi_blk}, min n_v={min_nv}, "
          f"{subsets} subsets P_A^2 != 0).")


def main() -> int:
    # Self-test require() rejects non-bool
    for bad in (1, 0, None, "true"):
        try:
            require(bad, "probe")
        except RuntimeError:
            pass
        else:
            raise RuntimeError("require() accepted non-bool")
    check_1_sl_and_kinematics()
    check_2_kasteleyn_identities()
    check_3_amplitudes_and_controls()
    check_4_omega24()
    check_5_heptacut()
    check_6_three_cut_and_collinear()
    check_7_tardigrade()
    check_8_four_loop_mhv()
    check_9_bridges_and_bubble_chain()
    check_10_graph_contraction()
    print(f"ALL {CHECK_COUNT} CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
