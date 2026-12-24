#!/usr/bin/env python3
"""Standalone exact rational verification for PC-4733 (proof.md).

Uses only the Python standard library and python-flint exact integer/rational
types (fmpz, fmpq, fmpz_mat, fmpq_mat, fmpz_poly, fmpq_poly). No user-level
floating-point arithmetic, no user-level randomness, no network access, and no
external files are used.

Every single-point evaluation certifies a Zariski-open condition (nonvanishing,
smoothness, transversality, rank lower bound, or squarefreeness of a
one-parameter slice) or checks a finite-dimensional exact algebraic identity
proved analytically in proof.md.
"""

from collections import defaultdict
import itertools
import sys

import flint
from flint import fmpq, fmpq_mat, fmpq_poly, fmpz, fmpz_mat, fmpz_poly


def require(cond, msg):
    """Strict boolean check (survives -O and rejects non-bool values)."""
    if type(cond) is not bool:
        raise RuntimeError(f"require expected bool, got {type(cond).__name__}: {msg}")
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


Q0 = fmpq(0)
Q1 = fmpq(1)
Q2 = fmpq(2)


# ---------------------------------------------------------------------------
# Generic 2x2 spinor-helicity algebra (works over fmpq, Quad, Dual, fmpq_poly)
# ---------------------------------------------------------------------------

def ab(a, b):
    return a[0] * b[1] - a[1] * b[0]


def sb(a, b):
    return a[0] * b[1] - a[1] * b[0]


def outer(l, t):
    return (l[0] * t[0], l[0] * t[1], l[1] * t[0], l[1] * t[1])


def madd(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])


def msub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3])


def mscale(s, a):
    return (s * a[0], s * a[1], s * a[2], s * a[3])


def mdet(a):
    return a[0] * a[3] - a[1] * a[2]


def mdot2(a, b):
    return a[0] * b[3] + a[3] * b[0] - a[1] * b[2] - a[2] * b[1]


def lpt(l, p, t):
    """<l|p|t] = 2 (l t^T) . p = <l l_p> [t t_p] for p = l_p t_p^T."""
    return l[0] * t[0] * p[3] + l[1] * t[1] * p[0] - l[0] * t[1] * p[2] - l[1] * t[0] * p[1]


def lp(l, p):
    """Returns t' such that <l|p|t'] = 0 (specifically [t', t] = <l|p|t])."""
    return (l[1] * p[0] - l[0] * p[2], l[1] * p[1] - l[0] * p[3])


def pt(p, t):
    """Returns l' such that <l|p|t] = <l, l'> (hence <l'|p|t] = 0)."""
    return (t[0] * p[1] - t[1] * p[0], t[0] * p[3] - t[1] * p[2])


def madj(a):
    return (a[3], -a[1], -a[2], a[0])


def mmul(a, b):
    return (
        a[0] * b[0] + a[1] * b[2],
        a[0] * b[1] + a[1] * b[3],
        a[2] * b[0] + a[3] * b[2],
        a[2] * b[1] + a[3] * b[3],
    )


def trp(*ms):
    """tr_+(m_1, ..., m_{2k}) = tr(m_1 adj(m_2) ... m_{2k-1} adj(m_{2k}))."""
    require(len(ms) >= 2 and len(ms) % 2 == 0, "trp requires positive even count")
    acc = ms[0]
    for i in range(1, len(ms)):
        acc = mmul(acc, ms[i] if i % 2 == 0 else madj(ms[i]))
    return acc[0] + acc[3]


def grad_sq(w):
    """Gradient of det(w) = w0*w3 - w1*w2 with respect to (w0, w1, w2, w3)."""
    return (w[3], -w[2], -w[1], w[0])


def solve_last_two_t(L, T_init, zero):
    """Given n spinors L and n-2 spinors T_init, solve sum_i L[i] T[i]^T = 0."""
    n = len(L)
    require(len(T_init) == n - 2, "T_init length")
    S = (zero, zero, zero, zero)
    for i in range(n - 2):
        S = madd(S, outer(L[i], T_init[i]))
    la, lb = L[n - 2], L[n - 1]
    d = ab(la, lb)
    ta = ((lb[1] * (-S[0]) - lb[0] * (-S[2])) / d,
          (lb[1] * (-S[1]) - lb[0] * (-S[3])) / d)
    tb = ((-la[1] * (-S[0]) + la[0] * (-S[2])) / d,
          (-la[1] * (-S[1]) + la[0] * (-S[3])) / d)
    return list(T_init) + [ta, tb]


def make_kin_q(L_ints, T_ints):
    L = [(fmpq(a), fmpq(b)) for a, b in L_ints]
    T0 = [(fmpq(a), fmpq(b)) for a, b in T_ints]
    require(ab(L[-2], L[-1]) != Q0, "last two lambda spinors collinear")
    T = solve_last_two_t(L, T0, Q0)
    ps = [outer(L[i], T[i]) for i in range(len(L))]
    tot = (Q0, Q0, Q0, Q0)
    for p in ps:
        require(mdet(p) == Q0, "external momentum not null")
        tot = madd(tot, p)
    require(all(c == Q0 for c in tot), "momentum conservation failed")
    return L, T, ps


# ---------------------------------------------------------------------------
# Exact linear algebra, polynomial, quadratic-field, and dual-number helpers
# ---------------------------------------------------------------------------

def q_nullspace(M):
    """Exact right nullspace basis of an fmpq_mat M (list of lists of fmpq)."""
    nr, nc = M.nrows(), M.ncols()
    R, rk = M.rref()
    pivs = []
    for r in range(rk):
        for c in range(nc):
            if R[r, c] != Q0:
                pivs.append(c)
                break
    piv_set = set(pivs)
    free = [c for c in range(nc) if c not in piv_set]
    basis = []
    for fc in free:
        v = [Q0] * nc
        v[fc] = Q1
        for r, pc in enumerate(pivs):
            v[pc] = -R[r, fc]
        for r in range(nr):
            s = Q0
            for c in range(nc):
                if v[c] != Q0 and M[r, c] != Q0:
                    s += M[r, c] * v[c]
            require(s == Q0, "nullspace verification failed")
        basis.append(v)
    return basis


def q_signature(G_rows):
    """Exact (n_pos, n_zero, n_neg) signature of symmetric rational matrix."""
    n = len(G_rows)
    A = [[fmpq(G_rows[i][j]) for j in range(n)] for i in range(n)]
    P = [[Q1 if i == j else Q0 for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            require(A[i][j] == A[j][i], "matrix not symmetric")

    def swap(i, j):
        A[i], A[j] = A[j], A[i]
        for r in range(n):
            A[r][i], A[r][j] = A[r][j], A[r][i]
        P[i], P[j] = P[j], P[i]

    def add_scaled(dst, src, c):
        for k in range(n):
            A[dst][k] += c * A[src][k]
        for k in range(n):
            A[k][dst] += c * A[k][src]
        for k in range(n):
            P[dst][k] += c * P[src][k]

    for k in range(n):
        if A[k][k] == Q0:
            found = -1
            for i in range(k + 1, n):
                if A[i][i] != Q0:
                    found = i
                    break
            if found != -1:
                swap(k, found)
            else:
                for i in range(k + 1, n):
                    if A[k][i] != Q0:
                        add_scaled(k, i, Q1)
                        break
        if A[k][k] == Q0:
            continue
        piv = A[k][k]
        for i in range(k + 1, n):
            if A[i][k] != Q0:
                add_scaled(i, k, -A[i][k] / piv)

    Gm = fmpq_mat(n, n, [fmpq(G_rows[i][j]) for i in range(n) for j in range(n)])
    Pm = fmpq_mat(n, n, [P[i][j] for i in range(n) for j in range(n)])
    Dm = Pm * Gm * Pm.transpose()
    require(Pm.det() != Q0, "congruence matrix singular")
    pos = zer = neg = 0
    for i in range(n):
        for j in range(n):
            if i != j:
                require(Dm[i, j] == Q0, "congruence result not diagonal")
        d = Dm[i, i]
        if d > Q0:
            pos += 1
        elif d < Q0:
            neg += 1
        else:
            zer += 1
    return (pos, zer, neg)


def z_prim(p):
    """Convert nonzero fmpq_poly to primitive fmpz_poly with positive lc."""
    require(p != fmpq_poly([]), "z_prim called on zero polynomial")
    zp = p.numer()
    g = fmpz(0)
    for i in range(zp.degree() + 1):
        g = g.gcd(zp[i])
    if g != fmpz(1):
        zp = fmpz_poly([zp[i] // g for i in range(zp.degree() + 1)])
    if zp[zp.degree()] < fmpz(0):
        zp = -zp
    return zp


def is_squarefree_z(zp):
    require(zp != fmpz_poly([]), "is_squarefree_z on zero poly")
    if zp.degree() == 0:
        return True
    return zp.gcd(zp.derivative()).degree() == 0


def interp_q(xs, ys):
    """Exact Lagrange interpolation returning fmpq_poly."""
    n = len(xs)
    require(len(ys) == n and n >= 1, "interp_q length")
    res = fmpq_poly([])
    t = fmpq_poly([Q0, Q1])
    for i in range(n):
        if ys[i] == Q0:
            continue
        basis = fmpq_poly([Q1])
        den = Q1
        xi = fmpq(xs[i])
        for j in range(n):
            if j != i:
                xj = fmpq(xs[j])
                basis = basis * (t - fmpq_poly([xj]))
                den = den * (xi - xj)
        res = res + basis * (fmpq(ys[i]) / den)
    return res


def bv_eval_u(coeffs, u):
    """coeffs[i] is fmpq_poly in v for u^i; returns fmpq_poly in v."""
    acc = fmpq_poly([])
    for c in reversed(coeffs):
        acc = acc * u + c
    return acc


def bv_eval_v(coeffs, v):
    """coeffs[i] is fmpq_poly in v for u^i; returns fmpq_poly in u."""
    return fmpq_poly([c(v) for c in coeffs])


def bv_add(A, B):
    n = max(len(A), len(B))
    z = fmpq_poly([])
    return [(A[i] if i < len(A) else z) + (B[i] if i < len(B) else z) for i in range(n)]


def bv_sub(A, B):
    n = max(len(A), len(B))
    z = fmpq_poly([])
    return [(A[i] if i < len(A) else z) - (B[i] if i < len(B) else z) for i in range(n)]


def bv_mul(A, B):
    out = [fmpq_poly([])] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            out[i + j] = out[i + j] + a * b
    return out


def bv_scale(s, A):
    return [c * s for c in A]


def bv_du(A):
    return [A[i] * fmpq(i) for i in range(1, len(A))]


def bv_dv(A):
    return [c.derivative() for c in A]


def bv_res_u(A, B, deg_a, deg_b):
    """Exact resultant in u of A (deg_u=deg_a) and B (deg_u=deg_b) as fmpq_poly in v.

    Uses exact interpolation at deg_bound + 2 points where both leading
    coefficients are nonzero (the extra point double-checks the degree bound).
    """
    dv_a = max((c.degree() for c in A[:deg_a + 1]), default=0)
    dv_b = max((c.degree() for c in B[:deg_b + 1]), default=0)
    bound = deg_a * dv_b + deg_b * dv_a
    xs = []
    ys = []
    k = 0
    while len(xs) < bound + 2:
        v = fmpq(k)
        k += 1
        pa = bv_eval_v(A, v)
        pb = bv_eval_v(B, v)
        if pa.degree() == deg_a and pb.degree() == deg_b:
            xs.append(v)
            ys.append(pa.resultant(pb))
    pol = interp_q(xs[:-1], ys[:-1])
    require(pol(xs[-1]) == ys[-1], "bv_res_u degree bound check failed")
    return pol


def bv_lpt(p):
    """Bivariate (1,1) polynomial <(1,u)|p|(1,v)] as [c0(v), c1(v)]."""
    # l=(1,u), t=(1,v): p3 - v*p2 + u*(v*p0 - p1)
    return [fmpq_poly([p[3], -p[2]]), fmpq_poly([-p[1], p[0]])]


def bv_from_fn(fn, du, dv):
    """Build exact bivariate poly of bidegree <= (du, dv) from polynomial fn(u, v)."""
    us = [fmpq(i) for i in range(du + 1)]
    vs = [fmpq(j) for j in range(dv + 1)]
    by_v = [interp_q(us, [fn(u, v) for u in us]) for v in vs]
    coeffs = [interp_q(vs, [by_v[j][i] for j in range(dv + 1)]) for i in range(du + 1)]
    # Check at an extra point outside the grid
    ut, vt = fmpq(du + 3), fmpq(dv + 5)
    require(bv_eval_v(coeffs, vt)(ut) == fn(ut, vt), "bv_from_fn check failed")
    return coeffs


def check_smooth_22(F, name):
    """Certify that a (2,2) curve F(u, v) = 0 in P^1 x P^1 is smooth (genus 1)."""
    require(len(F) == 3, f"{name}: len != 3")
    require(F[2].degree() == 2 and F[2][2] != Q0, f"{name}: u^2 v^2 coeff zero")
    # F = a(v) u^2 + b(v) u + c(v); disc_u = b^2 - 4 a c (deg 4 in v)
    disc_u = F[1] * F[1] - F[2] * F[0] * fmpq(4)
    require(disc_u.degree() == 4, f"{name}: disc_u deg != 4")
    zd = z_prim(disc_u)
    require(is_squarefree_z(zd), f"{name}: disc_u not squarefree")
    # Also check a(v) coprime to disc_u (no singular point at u = inf), and
    # v = inf fiber smooth (disc_u deg 4 already implies v=inf has 2 distinct roots).
    za = z_prim(F[2])
    require(za.gcd(zd).degree() == 0, f"{name}: lc_u shares root with disc_u")
    # Check u = inf fiber a(v) = 0 is smooth (and (inf, inf) not on F since F[2][2] != 0)
    # At (u=inf, v0) with a(v0)=0, F_tilde(s, v) = a(v) + b(v) s + c(v) s^2;
    # dF/ds(0, v0) = b(v0), nonzero because disc_u(v0) = b(v0)^2 != 0!
    return zd


def q_is_square(x):
    """Return (True, sqrt(x)) if x in Q is a square, else (False, None)."""
    x = fmpq(x)
    if x < Q0:
        return False, None
    if x == Q0:
        return True, Q0
    num, den = x.numer(), x.denom()
    sn = num.isqrt()
    sd = den.isqrt()
    if sn * sn == num and sd * sd == den:
        return True, fmpq(sn, sd)
    return False, None


class Quad:
    """Exact element a + b*sqrt(D) of Q(sqrt(D)) for non-square D in Q."""
    __slots__ = ("a", "b", "D")

    def __init__(self, a, b, D):
        self.a = fmpq(a)
        self.b = fmpq(b)
        self.D = D

    def _c(self, o):
        if isinstance(o, Quad):
            require(self.D == o.D, "Quad field mismatch")
            return o
        return Quad(o, Q0, self.D)

    def __add__(self, o):
        o = self._c(o)
        return Quad(self.a + o.a, self.b + o.b, self.D)

    def __radd__(self, o):
        return self + o

    def __sub__(self, o):
        o = self._c(o)
        return Quad(self.a - o.a, self.b - o.b, self.D)

    def __rsub__(self, o):
        return self._c(o) - self

    def __neg__(self):
        return Quad(-self.a, -self.b, self.D)

    def __mul__(self, o):
        o = self._c(o)
        return Quad(self.a * o.a + self.b * o.b * self.D,
                    self.a * o.b + self.b * o.a, self.D)

    def __rmul__(self, o):
        return self * o

    def __truediv__(self, o):
        o = self._c(o)
        nm = o.a * o.a - o.b * o.b * self.D
        require(nm != Q0, "Quad division by zero")
        return Quad((self.a * o.a - self.b * o.b * self.D) / nm,
                    (self.b * o.a - self.a * o.b) / nm, self.D)

    def __rtruediv__(self, o):
        return self._c(o) / self

    def __eq__(self, o):
        o = self._c(o)
        return self.a == o.a and self.b == o.b

    def __ne__(self, o):
        o = self._c(o)
        return self.a != o.a or self.b != o.b


class Dual:
    """Exact dual number v + dv*eps (eps^2 = 0) over fmpq or Quad."""
    __slots__ = ("v", "dv")

    def __init__(self, v, dv):
        self.v = v
        self.dv = dv

    def _c(self, o):
        return o if isinstance(o, Dual) else Dual(o, Q0)

    def __add__(self, o):
        o = self._c(o)
        return Dual(self.v + o.v, self.dv + o.dv)

    def __radd__(self, o):
        return self + o

    def __sub__(self, o):
        o = self._c(o)
        return Dual(self.v - o.v, self.dv - o.dv)

    def __rsub__(self, o):
        return self._c(o) - self

    def __neg__(self):
        return Dual(-self.v, -self.dv)

    def __mul__(self, o):
        o = self._c(o)
        return Dual(self.v * o.v, self.v * o.dv + self.dv * o.v)

    def __rmul__(self, o):
        return self * o

    def __truediv__(self, o):
        o = self._c(o)
        return Dual(self.v / o.v, (self.dv * o.v - self.v * o.dv) / (o.v * o.v))

    def __rtruediv__(self, o):
        return self._c(o) / self

    def dlog(self):
        return self.dv / self.v


def det_generic(rows, zero, one):
    """Exact Gaussian-elimination determinant over fmpq or Quad."""
    n = len(rows)
    A = [list(r) for r in rows]
    det = one
    for k in range(n):
        piv = -1
        for i in range(k, n):
            if A[i][k] != zero:
                piv = i
                break
        if piv == -1:
            return zero
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            det = -det
        pv = A[k][k]
        det = det * pv
        for i in range(k + 1, n):
            if A[i][k] != zero:
                f = A[i][k] / pv
                for j in range(k + 1, n):
                    A[i][j] = A[i][j] - f * A[k][j]
    return det


def rank_generic(rows, zero):
    """Exact rank of a matrix over fmpq or Quad."""
    if not rows:
        return 0
    nr, nc = len(rows), len(rows[0])
    A = [list(r) for r in rows]
    rk = 0
    for c in range(nc):
        piv = -1
        for i in range(rk, nr):
            if A[i][c] != zero:
                piv = i
                break
        if piv == -1:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        pv = A[rk][c]
        for i in range(rk + 1, nr):
            if A[i][c] != zero:
                f = A[i][c] / pv
                for j in range(c + 1, nc):
                    A[i][j] = A[i][j] - f * A[rk][j]
        rk += 1
    return rk


# ---------------------------------------------------------------------------
# Combinatorial data of D_{XY} and Check 1 (Gram matrix & Shioda-Tate)
# ---------------------------------------------------------------------------

def ord_units(X, Y):
    """Divisors of fXW, fXB, gYW, gYB, Z on the 14 curves of D_{XY}.

    Order: 0:aWW, 1:aWB_X, 2:aBW_X, 3:aBB, 4:bWW, 5:bWB_Y, 6:bBW_Y, 7:bBB,
           8:M0W, 9:M0B, 10:M1W, 11:M1B, 12:M2W, 13:M2B.
    """
    fXW = [0] * 14; fXW[0] = 1; fXW[1] = 1; fXW[8 + 2 * X] = -1
    fXB = [0] * 14; fXB[2] = 1; fXB[3] = 1; fXB[9 + 2 * X] = -1
    gYW = [0] * 14; gYW[4] = 1; gYW[5] = 1; gYW[9 + 2 * Y] = -1
    gYB = [0] * 14; gYB[6] = 1; gYB[7] = 1; gYB[8 + 2 * Y] = -1
    Z = [0] * 14
    Z[0] = 1; Z[3] = -1; Z[4] = -1; Z[7] = 1
    for i in range(3):
        Z[9 + 2 * i] = 1
        Z[8 + 2 * i] = -1
    return [fXW, fXB, gYW, gYB, Z]


def mdiff_vec(i):
    j, k = [t for t in range(3) if t != i]
    v = [0] * 14
    v[8 + 2 * j] = 1; v[9 + 2 * j] = 1
    v[8 + 2 * k] = -1; v[9 + 2 * k] = -1
    return v


def int_num(X, Y, E, c):
    """Intersection number E . c on tilde S for E in 8..13 and c in 0..13."""
    p = E - 8
    i, isB = p // 2, p % 2
    if c >= 8:
        q = c - 8
        j, jsB = q // 2, q % 2
        if i == j:
            return 0 if isB == jsB else 2
        return 2
    if c == 0:
        return 1 if isB == 1 else 0
    if c == 3:
        return 1 if isB == 0 else 0
    if c == 4:
        return 1 if isB == 0 else 0
    if c == 7:
        return 1 if isB == 1 else 0
    if c == 1:
        return int_num(X, Y, E, 8 + 2 * X) - int_num(X, Y, E, 0)
    if c == 2:
        return int_num(X, Y, E, 9 + 2 * X) - int_num(X, Y, E, 3)
    if c == 5:
        return int_num(X, Y, E, 9 + 2 * Y) - int_num(X, Y, E, 4)
    if c == 6:
        return int_num(X, Y, E, 8 + 2 * Y) - int_num(X, Y, E, 7)
    raise RuntimeError(f"bad curve index {c}")


def build_gram_18():
    """18x18 intersection matrix on tilde S.

    0..5: M0W, M0B, M1W, M1B, M2W, M2B
    6..9: aWW, aBB, bWW, bBB
    10..15: E02_1, E02_2, E12_1, E12_2, E01_1, E01_2
    16..17: L_+, L_-
    """
    G = [[0] * 18 for _ in range(18)]

    def s(i, j, v):
        G[i][j] = v
        G[j][i] = v

    for i in range(6):
        for j in range(6):
            G[i][j] = 0 if i == j else 2
    for i in range(6, 10):
        G[i][i] = -2
    s(6, 8, 1)
    s(7, 9, 1)
    for ch in range(3):
        s(2 * ch + 1, 6, 1)
        s(2 * ch, 7, 1)
        s(2 * ch, 8, 1)
        s(2 * ch + 1, 9, 1)
    for i in range(10, 16):
        G[i][i] = -2
    for r in (10, 11):
        s(r, 2, 1); s(r, 3, 1)
    for r in (12, 13):
        s(r, 0, 1); s(r, 1, 1)
    for r in (14, 15):
        s(r, 4, 1); s(r, 5, 1)
    G[16][16] = -2; G[17][17] = -2; s(16, 17, 0)
    for r in range(10, 16):
        s(16, r, 1); s(17, r, 1)
    for i in range(6):
        s(16, i, 1); s(17, i, 1)
    s(16, 6, 1); s(16, 8, 1)
    s(17, 7, 1); s(17, 9, 1)
    return G


def dxy_in_18(X, Y, c):
    v = [0] * 18
    if c == 0: v[6] = 1
    elif c == 1: v[2 * X] = 1; v[6] = -1
    elif c == 2: v[2 * X + 1] = 1; v[7] = -1
    elif c == 3: v[7] = 1
    elif c == 4: v[8] = 1
    elif c == 5: v[2 * Y + 1] = 1; v[8] = -1
    elif c == 6: v[2 * Y] = 1; v[9] = -1
    elif c == 7: v[9] = 1
    else: v[c - 8] = 1
    return v


def check_1_gram_and_shioda_tate():
    G = build_gram_18()
    Gm = fmpz_mat(18, 18, [x for r in G for x in r])
    rk18 = Gm.rank()
    sig18 = q_signature(G)
    require(rk18 == 13, f"expected rank 13, got {rk18}")
    require(sig18 == (1, 5, 12), f"expected sig (1,5,12), got {sig18}")

    # 5 explicit linear-equivalence relations in ker(G)
    rels = []
    for ch, es in [(0, [10, 11, 14, 15]), (1, [12, 13, 14, 15]), (2, [10, 11, 12, 13])]:
        v = [0] * 18
        v[2 * ch] = -1; v[2 * ch + 1] = -1; v[16] = 1; v[17] = 1
        for e in es:
            v[e] = 1
        rels.append(v)
    rels.append([-1, 1, -1, 1, -1, 1, 1, -1, -1, 1] + [0] * 8)  # Z
    vu = [0] * 18
    vu[6] = 1; vu[7] = -1; vu[1] = 1; vu[3] = 1; vu[5] = 1
    vu[16] = -1; vu[17] = -2
    for e in range(10, 16):
        vu[e] = -1
    rels.append(vu)  # u_{W,0} / f_{0B}
    for ri, v in enumerate(rels):
        for i in range(18):
            require(sum(G[i][j] * v[j] for j in range(18)) == 0, f"rel {ri} not in ker(G)")
    require(fmpz_mat(5, 18, [x for r in rels for x in r]).rank() == 5, "5 rels not indep")

    # Also verify w_{W,0} / g_{0B} in ker(G)
    vw = [0] * 18
    vw[8] = 1; vw[9] = -1; vw[0] = 1; vw[2] = 1; vw[4] = 1
    vw[16] = -1; vw[17] = -2
    for e in range(10, 16):
        vw[e] = -1
    for i in range(18):
        require(sum(G[i][j] * vw[j] for j in range(18)) == 0, "wW0/g0B not in ker(G)")
        require(vu[i] - vw[i] == rels[3][i], "Z != (uW0/f0B)/(wW0/g0B)")

    # 12x12 Shioda-Tate submatrix for M2B:
    # 7 vertical: M2B, aBB, bWW, E02_1, E02_2, E12_1, E12_2
    # 5 horizontal: M0W, M0B, M1W, M2W, aWW
    vert = [5, 7, 8, 10, 11, 12, 13]
    idx12 = vert + [0, 1, 2, 4, 6]
    G12_rows = [[G[i][j] for j in idx12] for i in idx12]
    G12 = fmpz_mat(12, 12, [x for r in G12_rows for x in r])
    det12 = G12.det()
    sig12 = q_signature(G12_rows)
    require(det12 == fmpz(-576), f"expected det -576, got {det12}")
    require(G12.rank() == 12 and sig12 == (1, 0, 11), f"bad G12 sig {sig12}")

    # Verify for all 9 (X, Y) that int_num matches G, and that the kernel of
    # restriction from {c in D_{XY} : M2B . c > 0} to Pic(tilde S) / <vert>
    # equals the exact span of {fXW, fXB, gYW, gYB, Z, M0 - M1}.
    # Also check D_{00} rational-curve intersection numbers (a_i . b_j, a_i . a_j).
    rel_dims = {}
    for X in range(3):
        for Y in range(3):
            for E in range(8, 14):
                ve = dxy_in_18(X, Y, E)
                for c in range(14):
                    vc = dxy_in_18(X, Y, c)
                    val = sum(ve[i] * G[i][j] * vc[j] for i in range(18) for j in range(18))
                    require(val == int_num(X, Y, E, c), f"int_num mismatch {(X,Y,E,c)}")
            meet = [c for c in range(14) if int_num(X, Y, 13, c) > 0]
            nm = len(meet)
            # Columns: G * dxy_in_18(c) for c in meet, then -G * e_v for v in vert
            cols = []
            for c in meet:
                vc = dxy_in_18(X, Y, c)
                cols.append([fmpq(sum(G[i][j] * vc[j] for j in range(18))) for i in range(18)])
            for vi in vert:
                cols.append([fmpq(-G[i][vi]) for i in range(18)])
            M = fmpq_mat(18, nm + 7, [cols[j][i] for i in range(18) for j in range(nm + 7)])
            ns = q_nullspace(M)
            # Project onto first nm coordinates
            proj = fmpq_mat(len(ns), nm, [v[j] for v in ns for j in range(nm)])
            rs6 = ord_units(X, Y) + [mdiff_vec(2)]
            # Verify all 5 full 14-curve unit divisors lie in ker(G)
            for ui, uv in enumerate(rs6[:5]):
                u18 = [0] * 18
                for c, val in enumerate(uv):
                    if val != 0:
                        vc = dxy_in_18(X, Y, c)
                        for k in range(18):
                            u18[k] += val * vc[k]
                for i in range(18):
                    require(sum(G[i][j] * u18[j] for j in range(18)) == 0,
                            f"ord_units({X},{Y})[{ui}] not in ker(G)")
            r_rows = [[fmpq(r[c]) for c in meet] for r in rs6]
            Mr = fmpq_mat(6, nm, [x for r in r_rows for x in r])
            Mboth = fmpq_mat(len(ns) + 6, nm,
                             [v[j] for v in ns for j in range(nm)] +
                             [x for r in r_rows for x in r])
            require(proj.rank() == Mr.rank() == Mboth.rank(),
                    f"Shioda-Tate kernel mismatch at {(X,Y)}")
            rel_dims[(X, Y)] = Mr.rank()

    # Check (0,0) rational curve intersection matrix (all 8 have self-int -2)
    for c in range(8):
        vc = dxy_in_18(0, 0, c)
        si = sum(vc[i] * G[i][j] * vc[j] for i in range(18) for j in range(18))
        require(si == -2, f"curve {c} self-int {si} != -2")
    for a in range(4):
        va = dxy_in_18(0, 0, a)
        for b in range(4, 8):
            vb = dxy_in_18(0, 0, b)
            val = sum(va[i] * G[i][j] * vb[j] for i in range(18) for j in range(18))
            require(val == (1 if b == a + 4 else 0), f"a_{a}.b_{b}={val}")

    print(f"[Check 1] PASS: G18 rank={rk18}, sig={sig18}, 5 ker rels verified; "
          f"G12 det={det12}, sig={sig12}; M2B rel dims (0,0)={rel_dims[(0,0)]}, "
          f"(0,1)={rel_dims[(0,1)]}, (2,0)={rel_dims[(2,0)]}, (0,2)={rel_dims[(0,2)]}, "
          f"(2,2)={rel_dims[(2,2)]}")


# ---------------------------------------------------------------------------
# Check 2 (8-pt K3 tardigrade geometry & 12 8-cut points) and Check 3 (slices)
# ---------------------------------------------------------------------------

def tardigrade_bv(Qi, Qj, Qk, pa, pb):
    """Return (Li, m2L, m4L, sL, tL, Ai, Qi_poly) as bivariate polys in (u, v)."""
    si, sj, sk = mdet(Qi), mdet(Qj), mdet(Qk)
    Li = bv_lpt(Qi)
    m4L = bv_scale(si, bv_lpt(pa))
    m2L = bv_sub(bv_scale(mdot2(Qi, pb), Li), bv_scale(si, bv_lpt(pb)))
    Pka = madd(Qk, pa)
    Pja = madd(Qj, pa)
    sL = bv_add(bv_scale(mdet(Pka), Li), bv_scale(si, bv_lpt(Pka)))
    tL = bv_add(bv_scale(mdet(Pja), Li), bv_scale(si, bv_lpt(Pja)))
    Li2 = bv_mul(Li, Li)
    m24 = bv_mul(m2L, m4L)
    Ai = bv_sub(bv_sub(bv_mul(sL, tL), bv_scale(sj * sk, Li2)), m24)
    Qp = bv_sub(bv_mul(Ai, Ai), bv_scale(fmpq(4) * sj * sk, bv_mul(Li2, m24)))
    return Li, m2L, m4L, sL, tL, Ai, Qp


def verify_k3_fibration(Qi, Qj, Qk, pa, pb, ta, lb, label):
    """Certify Q^{(i)} has only 4 A_1 nodes and v-fibration has 12 I_1 + 6 I_2."""
    si, sj, sk = mdet(Qi), mdet(Qj), mdet(Qk)
    require(si != Q0 and sj != Q0 and sk != Q0, f"{label}: zero chain mass")
    Li, m2L, m4L, _, _, Ai, Qp = tardigrade_bv(Qi, Qj, Qk, pa, pb)
    require(len(Qp) == 5 and Qp[4].degree() == 4 and Qp[4][4] != Q0,
            f"{label}: u^4 v^4 coeff zero")

    # Compute disc_u(Q) of degree 24 in v via exact interpolation (26 pts)
    xs, ys = [], []
    k = 0
    while len(xs) < 26:
        v = fmpq(k); k += 1
        pu = bv_eval_v(Qp, v)
        if pu.degree() == 4:
            xs.append(v)
            ys.append(pu.discriminant())
    disc_u = interp_q(xs[:-1], ys[:-1])
    require(disc_u(xs[-1]) == ys[-1], f"{label}: disc_u deg bound failed")
    require(disc_u.degree() == 24, f"{label}: disc_u deg != 24")
    zd = z_prim(disc_u)

    # Expected 2 reducible-fiber linear factors: v = y_alpha and v = y_beta'
    require(ta[0] != Q0, f"{label}: ta[0]=0")
    tbp = lp(lb, Qi)
    require(tbp[0] != Q0, f"{label}: tbp[0]=0")
    fa = z_prim(fmpq_poly([-ta[1], ta[0]]))
    fb = z_prim(fmpq_poly([-tbp[1], tbp[0]]))

    # Expected 2 quadratic factors from L_i = L_j = 0 and L_i = L_k = 0
    Lj, Lk = bv_lpt(Qj), bv_lpt(Qk)
    qij = z_prim(bv_res_u(Li, Lj, 1, 1))
    qik = z_prim(bv_res_u(Li, Lk, 1, 1))
    rLA = z_prim(bv_res_u(Li, Ai, 1, 2))
    require(qij.degree() == 2 and qik.degree() == 2, f"{label}: qij/qik deg")
    require(rLA == z_prim(fmpq_poly(qij * qik)), f"{label}: Res(L,A) != qij*qik")
    require(is_squarefree_z(rLA), f"{label}: 4 A_1 nodes lack distinct v")
    # Also ensure Li's u-leading coeff does not vanish at the 4 nodes (finite u)
    require(z_prim(Li[1]).gcd(rLA).degree() == 0, f"{label}: node at u=inf")

    # Divide zd by (fa * fb * rLA)^2 and verify squarefree deg-12 remainder
    sq_part = fa * fb * rLA
    require(is_squarefree_z(sq_part), f"{label}: 6 I_2 v-coords not distinct")
    sq2 = sq_part * sq_part
    require(zd % sq2 == fmpz_poly([]), f"{label}: sq2 does not divide disc_u")
    rem12 = zd // sq2
    require(rem12.degree() == 12 and is_squarefree_z(rem12), f"{label}: rem12 bad")
    require(rem12.gcd(sq_part).degree() == 0, f"{label}: rem12 meets I_2")

    # Leading coeff c_4(v) coprime to disc_u (no root at u=inf on singular fibers),
    # and u=inf, v=inf slices smooth (disc != 0).
    zc4 = z_prim(Qp[4])
    require(zc4.gcd(zd).degree() == 0, f"{label}: c4 meets disc_u")
    require(is_squarefree_z(zc4), f"{label}: Q(inf, v) not smooth")
    q_vinf = fmpq_poly([Qp[i][4] for i in range(5)])
    require(q_vinf.degree() == 4 and is_squarefree_z(z_prim(q_vinf)),
            f"{label}: Q(u, inf) not smooth")

    # Verify Q = 0 has NO singular points outside L_i = A_i = 0:
    # Res_u(Q, Q_v) must be coprime to fa * fb * rem12 (so any singular point
    # has v a root of rLA, where we check Q(u, v_*) has only 1 double root u_*).
    rQQv = z_prim(bv_res_u(Qp, bv_dv(Qp), 4, 4))
    require(rQQv.gcd(fa * fb * rem12).degree() == 0,
            f"{label}: extra singular point of Q")

    # At v = y_alpha and v = y_beta', verify A_i(u, v) is deg 2 squarefree (I_2)
    for v0 in (ta[1] / ta[0], tbp[1] / tbp[0]):
        av = bv_eval_v(Ai, v0)
        require(av.degree() == 2 and av.discriminant() != Q0, f"{label}: A(u,v0) bad")
        require(bv_eval_v(Qp, v0) == av * av, f"{label}: Q != A^2 at I_2 fiber")

    # At each of the 4 A_1 nodes (over Q or Q(sqrt(D))):
    # (1) m2L * m4L != 0 and L_i, A_i transverse => ordinary A_1 node;
    # (2) Q(u, v_*) / (u - u_*)^2 has 2 distinct roots != u_* => unique double
    #     root u_* (no other sing pt on that fiber, and strict transform irred!).
    for qp in (qij, qik):
        c0, c1, c2 = fmpq(qp[0]), fmpq(qp[1]), fmpq(qp[2])
        disc = c1 * c1 - fmpq(4) * c2 * c0
        require(disc != Q0, f"{label}: zero node disc")
        ok, sd = q_is_square(disc)
        if ok:
            roots = [(-c1 + sd) / (Q2 * c2), (-c1 - sd) / (Q2 * c2)]
            z0 = Q0
        else:
            sq = Quad(Q0, Q1, disc)
            roots = [(Quad(-c1, Q0, disc) + sq) / (Q2 * c2),
                     (Quad(-c1, Q0, disc) - sq) / (Q2 * c2)]
            z0 = Quad(Q0, Q0, disc)

        def peval(pol, val):
            acc = z0
            for idx in range(pol.degree(), -1, -1):
                acc = acc * val + pol[idx]
            return acc

        for vs in roots:
            l0, l1 = peval(Li[0], vs), peval(Li[1], vs)
            require(l1 != z0, f"{label}: l1=0 at node")
            us = -l0 / l1
            # m2L, m4L nonzero at (us, vs)
            m2v = peval(m2L[0], vs) + peval(m2L[1], vs) * us
            m4v = peval(m4L[0], vs) + peval(m4L[1], vs) * us
            require(m2v != z0 and m4v != z0, f"{label}: m2L*m4L=0 at node")
            # Transversality of L_i and A_i: det(dL, dA) != 0
            lu = l1
            lv = peval(Li[0].derivative(), vs) + peval(Li[1].derivative(), vs) * us
            au = peval(Ai[1], vs) + peval(Ai[2], vs) * (Q2 * us)
            av = (peval(Ai[0].derivative(), vs)
                  + peval(Ai[1].derivative(), vs) * us
                  + peval(Ai[2].derivative(), vs) * us * us)
            require(lu * av - lv * au != z0, f"{label}: L,A not transverse at node")
            # Synthetic division of Q(u, vs) by (u - us)^2
            qc = [peval(Qp[i], vs) for i in range(4, -1, -1)]
            for _ in range(2):
                nxt = [qc[0]]
                for val in qc[1:]:
                    nxt.append(nxt[-1] * us + val)
                require(nxt[-1] == z0, f"{label}: (u-us)^2 does not divide Q")
                qc = nxt[:-1]
            qa, qb, qcc = qc
            require(qa != z0, f"{label}: qa=0")
            require(qb * qb - fmpq(4) * qa * qcc != z0, f"{label}: node fiber is square")
            require(qa * us * us + qb * us + qcc != z0, f"{label}: triple root at node")
    return Qp


def solve_l_decomp(la, lb, Q):
    """Solve lb * nu^T - la * mu^T = Q for (mu, nu)."""
    d = ab(la, lb)
    require(d != Q0, "solve_l_decomp: <la lb>=0")
    # [la, lb] * [-mu^T; nu^T] = Q
    mu = (-(lb[1] * Q[0] - lb[0] * Q[2]) / d,
          -(lb[1] * Q[1] - lb[0] * Q[3]) / d)
    nu = ((-la[1] * Q[0] + la[0] * Q[2]) / d,
          (-la[1] * Q[1] + la[0] * Q[3]) / d)
    return mu, nu


def mtrans(p):
    return (p[0], p[2], p[1], p[3])


def solve_t_decomp(ta, tb, Q):
    """Solve nu * tb^T - mu * ta^T = Q for (mu, nu)."""
    return solve_l_decomp(ta, tb, mtrans(Q))


def solve_aWW_M0B(la, ta, Q0m, Q1m, Q2m, tb0):
    """Unique point of aWW cap M0B (x_i = la * mu_i^T, mu_0 prop tb0)."""
    s0, s1, s2 = mdet(Q0m), mdet(Q1m), mdet(Q2m)
    den = lpt(la, Q0m, tb0)
    require(den != Q0, "aWW_M0B den=0")
    sc = -s0 / den
    mu0 = (sc * tb0[0], sc * tb0[1])
    rho = (ta[0] - mu0[0], ta[1] - mu0[1])
    # <la|Q1|mu1] = -s1, <la|Q2|mu1] = s2 + <la|Q2|rho]
    a11, a12 = lpt(la, Q1m, (Q1, Q0)), lpt(la, Q1m, (Q0, Q1))
    a21, a22 = lpt(la, Q2m, (Q1, Q0)), lpt(la, Q2m, (Q0, Q1))
    r1 = -s1
    r2 = s2 + lpt(la, Q2m, rho)
    dt = a11 * a22 - a12 * a21
    require(dt != Q0, "aWW_M0B det=0")
    mu1 = ((r1 * a22 - r2 * a12) / dt, (a11 * r2 - a21 * r1) / dt)
    mu2 = (rho[0] - mu1[0], rho[1] - mu1[1])
    return outer(la, mu0), outer(la, mu1), outer(la, mu2)


def factor_null(p):
    """Factor nonzero null 2x2 matrix p over Q into (l, t) with p = l t^T."""
    require(mdet(p) == Q0, "factor_null: not null")
    if p[0] != Q0:
        return (Q1, p[2] / p[0]), (p[0], p[1])
    if p[1] != Q0:
        return (Q1, p[3] / p[1]), (Q0, p[1])
    if p[2] != Q0:
        return (Q0, Q1), (p[2], p[3])
    require(p[3] != Q0, "factor_null: zero matrix")
    return (Q0, Q1), (Q0, p[3])


def check_3pt(p1, p2, p3, kind, label):
    """Verify non-degenerate 3-pt vertex p1+p2+p3=0 of kind 'W' or 'B'."""
    s = madd(madd(p1, p2), p3)
    require(all(c == Q0 for c in s), f"{label}: 3pt mom cons")
    (l1, t1), (l2, t2), (l3, t3) = factor_null(p1), factor_null(p2), factor_null(p3)
    if kind == "W":
        require(ab(l1, l2) == Q0 and ab(l2, l3) == Q0 and ab(l3, l1) == Q0,
                f"{label}: expected W")
        require(sb(t1, t2) != Q0 and sb(t2, t3) != Q0 and sb(t3, t1) != Q0,
                f"{label}: degenerate W")
    else:
        require(sb(t1, t2) == Q0 and sb(t2, t3) == Q0 and sb(t3, t1) == Q0,
                f"{label}: expected B")
        require(ab(l1, l2) != Q0 and ab(l2, l3) != Q0 and ab(l3, l1) != Q0,
                f"{label}: degenerate B")


def check_4pt(p1, p2, p3, p4, label):
    s = madd(madd(p1, p2), madd(p3, p4))
    require(all(c == Q0 for c in s), f"{label}: 4pt mom cons")
    for p in (p1, p2, p3, p4):
        factor_null(p)
    for a, b in ((p1, p2), (p1, p3), (p1, p4)):
        require(mdet(madd(a, b)) != Q0, f"{label}: zero 4pt Mandelstam")


def jac8(x0, x1, Q0m, Q1m, Q2m, pa, extra1, extra2):
    """8x8 Jacobian of (x0^2, y0^2, x1^2, y1^2, x2^2, y2^2, e1^2, e2^2) wrt (x0, x1).

    extra1, extra2 are vectors of the form x0 + const (depending only on x0).
    """
    z4 = (Q0, Q0, Q0, Q0)
    y0 = madd(x0, Q0m)
    y1 = madd(x1, Q1m)
    x2 = msub(msub(pa, x0), x1)
    y2 = madd(x2, Q2m)
    gx2 = mscale(fmpq(-1), grad_sq(x2))
    gy2 = mscale(fmpq(-1), grad_sq(y2))
    rows = [
        grad_sq(x0) + z4,
        grad_sq(y0) + z4,
        z4 + grad_sq(x1),
        z4 + grad_sq(y1),
        gx2 + gx2,
        gy2 + gy2,
        grad_sq(extra1) + z4,
        grad_sq(extra2) + z4,
    ]
    return fmpq_mat(8, 8, [c for r in rows for c in r]).det()


def solve_quad_lin_q(lin_rows, q_base):
    """Solve 3 linear eqs (a0,a1,a2,a3,rhs) and det(x + q_base) = 0 over Q or Quad."""
    M = fmpq_mat(3, 4, [fmpq(lin_rows[i][j]) for i in range(3) for j in range(4)])
    ns = q_nullspace(M)
    require(len(ns) == 1, "solve_quad_lin_q: linear system rank != 3")
    v = tuple(ns[0])
    # Pick a coordinate vector independent of the 3 rows to get a particular sol
    ap = None
    for k in range(4):
        if v[k] != Q0:
            rows = [fmpq(lin_rows[i][j]) for i in range(3) for j in range(4)]
            rows += [Q1 if j == k else Q0 for j in range(4)]
            M4 = fmpq_mat(4, 4, rows)
            if M4.det() != Q0:
                rhs = fmpq_mat(4, 1, [fmpq(lin_rows[i][4]) for i in range(3)] + [Q0])
                sol = M4.solve(rhs)
                ap = tuple(sol[i, 0] for i in range(4))
                break
    require(ap is not None, "solve_quad_lin_q: no particular solution")
    w = madd(ap, q_base)
    A, B, C = mdet(v), mdot2(w, v), mdet(w)
    require(A != Q0, "solve_quad_lin_q: A=0 (root at infinity)")
    disc = B * B - fmpq(4) * A * C
    require(disc != Q0, "solve_quad_lin_q: disc=0")
    ok, sd = q_is_square(disc)
    if ok:
        ts = [(-B + sd) / (Q2 * A), (-B - sd) / (Q2 * A)]
        z0, o1 = Q0, Q1
    else:
        sq = Quad(Q0, Q1, disc)
        ts = [(Quad(-B, Q0, disc) + sq) / (Q2 * A),
              (Quad(-B, Q0, disc) - sq) / (Q2 * A)]
        z0, o1 = Quad(Q0, Q0, disc), Quad(Q1, Q0, disc)
    sols = [madd(ap, mscale(t, v)) for t in ts]
    for x in sols:
        require(mdet(madd(x, q_base)) == z0, "solve_quad_lin_q: quad check failed")
        for row in lin_rows:
            val = sum((row[j] * x[j] for j in range(4)), z0)
            require(val == row[4], "solve_quad_lin_q: lin check failed")
    return sols, z0, o1


# Explicit rational kinematic points (small integers, deterministic)
P8_L = [(1, 0), (1, 1), (1, 2), (1, 3), (1, 4), (1, 5), (1, 6), (1, 7)]
P8_T = [(1, 1), (1, -2), (1, 3), (1, -1), (1, 2), (1, -5)]

P7_L = [(1, 0), (1, 1), (1, 2), (1, 3), (1, 4), (1, 5), (1, 6)]
P7_T = [(1, 1), (1, -2), (1, 3), (1, -1), (1, 2)]
Q5_L = (fmpq(1), fmpq(-2))
Q5_T = (fmpq(1), fmpq(5))

P6_PAR = [0, 1, 2, 3, 4, 5, 1, -2, 3, -1, 1, 2]


def check_2_k3_and_cuts():
    L, T, ps = make_kin_q(P8_L, P8_T)
    p0, p1, p2, p3, p4, p5, pa, pb = ps
    Q0m, Q1m, Q2m = madd(p0, p1), madd(p2, p3), madd(p4, p5)
    Qs = [Q0m, Q1m, Q2m]
    la, ta, lb, tb = L[6], T[6], L[7], T[7]
    # All pairwise <ij> and [ij] nonzero, and all 3 chain masses nonzero
    for i in range(8):
        for j in range(i + 1, 8):
            require(ab(L[i], L[j]) != Q0 and sb(T[i], T[j]) != Q0,
                    f"p8*: collinear pair {(i, j)}")
    # Verify K3 fibration for Q^{(2)} and Q^{(0)}
    verify_k3_fibration(Q2m, Q0m, Q1m, pa, pb, ta, lb, "Q2")
    Qp0 = verify_k3_fibration(Q0m, Q1m, Q2m, pa, pb, ta, lb, "Q0")

    # Also verify m2L factors as const * <l, pt(Q0, tb)> * [t, lp(lb, Q0)],
    # D_0 lines are distinct, A0(xa, ya) != 0, A0(xbp, ybp) != 0, and
    # G_{12,1} cap G_{12,2} (where a0 in span(Q1, Q2)) has no finite x1 solution.
    L0_bv, m2L_bv, _, _, _, A0_bv, _ = tardigrade_bv(Q0m, Q1m, Q2m, pa, pb)
    lbp, tbp = pt(Q0m, tb), lp(lb, Q0m)
    require(lbp[0] != Q0 and tbp[0] != Q0, "p8*: lbp/tbp at inf")
    xa8, ya8 = la[1] / la[0], ta[1] / ta[0]
    xbp8, ybp8 = lbp[1] / lbp[0], tbp[1] / tbp[0]
    require(xa8 != xbp8 and ya8 != ybp8, "p8*: D_0 lines coincide")
    require(bv_eval_u(m2L_bv, xbp8) == fmpq_poly([]), "m2L(xbp, v) != 0")
    require(bv_eval_v(m2L_bv, ybp8) == fmpq_poly([]), "m2L(u, ybp) != 0")
    require(bv_eval_pt(A0_bv, xa8, ya8, Q0) != Q0, "A0(xa, ya) = 0")
    require(bv_eval_pt(A0_bv, xbp8, ybp8, Q0) != Q0, "A0(xbp, ybp) = 0")
    s0, s1, s2 = mdet(Q0m), mdet(Q1m), mdet(Q2m)
    aa = [mdot2(pa, Q) for Q in Qs]
    require((la[0] * ta[0]) ** 2 * bv_eval_pt(A0_bv, xa8, ya8, Q0)
            == (s0 + aa[0]) * (aa[0] * aa[1] * aa[2] + s0 * aa[1] * aa[2]
                               + s1 * aa[0] * aa[2] + s2 * aa[0] * aa[1]),
            "A0(xa, ya) factorization mismatch")
    al1, al2, al0 = mdot2(Q1m, Q0m), mdot2(Q2m, Q0m), s0 + mdot2(pa, Q0m)
    require(al2 != Q0, "p8*: 2 Q2.Q0 = 0")
    tv = fmpq_poly([Q0, Q1])
    c2p = (fmpq_poly([-al0]) - tv * al1) / al2
    a0p = madd(mscale(tv, Q1m), mscale(c2p, Q2m))
    qp_g = mdet(madd(pa, a0p))
    # Linear box eqs: 2 x1.Q1 = -s1, 2 x1.Q2 = s2 - 2 a0.Q2, 2 x1.a0 = -a0^2
    incons = mdet(a0p) + tv * (-s1) + c2p * (fmpq_poly([s2]) - mdot2(a0p, Q2m))
    zqp_g = z_prim(qp_g)
    require(qp_g.degree() == 2 and is_squarefree_z(zqp_g),
            "p8*: G12_1 cap G12_2 not 2 distinct pts")
    require(zqp_g.gcd(z_prim(incons)).degree() == 0,
            "p8*: G12_1 cap G12_2 consistent")
    m4p = mdet(a0p); m2p = mdet(madd(madd(madd(pa, a0p), Q0m), pb))
    sp_g = mdet(msub(Q2m, a0p)); tp_g = mdet(msub(Q1m, a0p))
    delp = (sp_g * tp_g - m4p * m2p - fmpq_poly([s1 * s2])) ** 2 - m4p * m2p * (fmpq(4) * s1 * s2)
    q12_dot = mdot2(Q1m, Q2m)
    d12_g = q12_dot * q12_dot - fmpq(4) * s1 * s2
    require(d12_g != Q0, "p8*: Q1, Q2 Gram singular")
    require(delp == incons * incons * d12_g, "p8*: delp != d12 * incons^2")
    require(zqp_g.gcd(z_prim(delp)).degree() == 0, "p8*: G12_1 cap G12_2 on branch")

    # Certify G_{12,r} cap {Q^{(0)} = 0} (4 branch points per r): L_0 != 0,
    # disjoint from G_{12,1} cap G_{12,2}, and x_p^2 != 0 (no affine line in S_fin).
    _check_g12_branch_locus(Q0m, Q1m, Q2m, pa, Qp0)

    # Compute P_1, P_2, P_3, P_4 of hbB
    mn_W = [solve_l_decomp(la, lb, Q) for Q in Qs]
    P1 = tuple(outer(la, mn_W[i][0]) for i in range(3))
    mn_B = [solve_t_decomp(ta, tb, Q) for Q in Qs]
    P4 = tuple(outer(mn_B[i][0], ta) for i in range(3))
    mu_a = (mn_W[0][0][0] - ta[0], mn_W[0][0][1] - ta[1])
    nu_b = (mn_W[0][1][0] + tb[0], mn_W[0][1][1] + tb[1])
    mn_2 = [solve_t_decomp(mu_a, nu_b, Qs[i]) for i in (1, 2)]
    P2 = (P1[0], outer(mn_2[0][0], mu_a), outer(mn_2[1][0], mu_a))
    la_a = (mn_B[0][0][0] - la[0], mn_B[0][0][1] - la[1])
    lb_b = (mn_B[0][1][0] + lb[0], mn_B[0][1][1] + lb[1])
    mn_3 = [solve_l_decomp(la_a, lb_b, Qs[i]) for i in (1, 2)]
    P3 = (P4[0], outer(la_a, mn_3[0][0]), outer(la_a, mn_3[1][0]))

    neg = lambda m: mscale(fmpq(-1), m)
    hbB_specs = [
        ("P1", P1, "W", "W", "W", "W"),
        ("P2", P2, "W", "B", "W", "B"),
        ("P3", P3, "B", "W", "B", "W"),
        ("P4", P4, "B", "B", "B", "B"),
    ]
    j8_p1 = None
    for nm, (x0, x1, x2), ka1, ka2, kb1, kb2 in hbB_specs:
        y0, y1, y2 = madd(x0, Q0m), madd(x1, Q1m), madd(x2, Q2m)
        a0, b0 = msub(x0, pa), madd(y0, pb)
        check_3pt(pa, neg(x0), a0, ka1, f"{nm}:va1")
        check_3pt(neg(a0), neg(x1), neg(x2), ka2, f"{nm}:va2")
        check_3pt(pb, y0, neg(b0), kb1, f"{nm}:vb1")
        check_3pt(b0, y1, y2, kb2, f"{nm}:vb2")
        check_4pt(x0, p0, p1, neg(y0), f"{nm}:vA")
        check_4pt(x1, p2, p3, neg(y1), f"{nm}:vB")
        check_4pt(x2, p4, p5, neg(y2), f"{nm}:vC")
        j8 = jac8(x0, x1, Q0m, Q1m, Q2m, pa, a0, b0)
        require(j8 != Q0, f"{nm}: J8=0")
        if nm == "P1":
            j8_p1 = j8

    # Exact J_8(P1) formula: - <ab>^4 [a, mu0] [mu1, mu2] [b, nu0] [nu1, nu2]
    # Also check at a second point with <ab> = 3 (since <ab> = 1 at p_8*).
    mu0, nu0 = mn_W[0]; mu1, nu1 = mn_W[1]; mu2, nu2 = mn_W[2]
    denom_p1 = (ab(la, lb) ** 4 * sb(ta, mu0) * sb(mu1, mu2)
                * sb(tb, nu0) * sb(nu1, nu2))
    j8_ratio = j8_p1 / denom_p1
    require(j8_ratio == -Q1, f"unexpected J8(P1) ratio {j8_ratio}")
    La, Ta, psa = make_kin_q(P8_L[:-1] + [(1, 9)], P8_T)
    Qsa = [madd(psa[0], psa[1]), madd(psa[2], psa[3]), madd(psa[4], psa[5])]
    laa, taa, lba, tba = La[6], Ta[6], La[7], Ta[7]
    require(ab(laa, lba) == fmpq(3), "alt p8 <ab> != 3")
    mna = [solve_l_decomp(laa, lba, Q) for Q in Qsa]
    x0a, x1a = outer(laa, mna[0][0]), outer(laa, mna[1][0])
    j8a = jac8(x0a, x1a, Qsa[0], Qsa[1], Qsa[2], psa[6],
               msub(x0a, psa[6]), madd(madd(x0a, Qsa[0]), psa[7]))
    dena = (ab(laa, lba) ** 4 * sb(taa, mna[0][0]) * sb(mna[1][0], mna[2][0])
            * sb(tba, mna[0][1]) * sb(mna[1][1], mna[2][1]))
    require(dena != Q0 and j8a / dena == -Q1, "alt p8 J8(P1) ratio != -1")

    # Verify all 8 (S, a_0/b_0, M_0/M_0') 8-cut points
    Qt = [mtrans(Q) for Q in Qs]
    for tag, (ib, it) in [("M0", (0, 1)), ("M0p", (1, 0))]:
        qb, qt = ps[ib], ps[it]
        # 1. aWW cap M0B
        xs = solve_aWW_M0B(la, ta, Q0m, Q1m, Q2m, T[ib])
        # 2. aBB cap M0W (transpose)
        xst = solve_aWW_M0B(ta, la, Qt[0], Qt[1], Qt[2], L[ib])
        xs_b = tuple(mtrans(m) for m in xst)
        for sub, (x0, x1, x2), ka, kA1, kA2 in [
            ("aWW_M0B", xs, "W", "B", "W"),
            ("aBB_M0W", xs_b, "B", "W", "B"),
        ]:
            y0, y1, y2 = madd(x0, Q0m), madd(x1, Q1m), madd(x2, Q2m)
            a0, m0 = msub(x0, pa), madd(x0, qb)
            check_3pt(pa, neg(x0), a0, ka, f"{tag}:{sub}:va1")
            check_3pt(neg(a0), neg(x1), neg(x2), ka, f"{tag}:{sub}:va2")
            check_3pt(x0, qb, neg(m0), kA1, f"{tag}:{sub}:vA1")
            check_3pt(m0, qt, neg(y0), kA2, f"{tag}:{sub}:vA2")
            check_4pt(y0, y1, y2, pb, f"{tag}:{sub}:vbeta")
            check_4pt(x1, p2, p3, neg(y1), f"{tag}:{sub}:vB")
            check_4pt(x2, p4, p5, neg(y2), f"{tag}:{sub}:vC")
            require(mdet(madd(x0, qt)) != Q0, f"{tag}:{sub}: other M0 vanishes")
            require(jac8(x0, x1, Q0m, Q1m, Q2m, pa, a0, m0) != Q0, f"{tag}:{sub}: J8=0")
        # 3. bWW cap M0W and 4. bBB cap M0B (via x' = -y, alpha' = beta, qb' = qt)
        ys_n = solve_aWW_M0B(lb, tb, Q0m, Q1m, Q2m, T[it])
        xs_bw = tuple(msub(neg(ys_n[i]), Qs[i]) for i in range(3))
        yst_n = solve_aWW_M0B(tb, lb, Qt[0], Qt[1], Qt[2], L[it])
        xs_bb = tuple(msub(neg(mtrans(yst_n[i])), Qs[i]) for i in range(3))
        for sub, (x0, x1, x2), kb, kA1, kA2 in [
            ("bWW_M0W", xs_bw, "W", "W", "B"),
            ("bBB_M0B", xs_bb, "B", "B", "W"),
        ]:
            y0, y1, y2 = madd(x0, Q0m), madd(x1, Q1m), madd(x2, Q2m)
            b0, m0 = madd(y0, pb), madd(x0, qb)
            check_3pt(pb, y0, neg(b0), kb, f"{tag}:{sub}:vb1")
            check_3pt(b0, y1, y2, kb, f"{tag}:{sub}:vb2")
            check_3pt(x0, qb, neg(m0), kA1, f"{tag}:{sub}:vA1")
            check_3pt(m0, qt, neg(y0), kA2, f"{tag}:{sub}:vA2")
            check_4pt(neg(x0), neg(x1), neg(x2), pa, f"{tag}:{sub}:valpha")
            check_4pt(x1, p2, p3, neg(y1), f"{tag}:{sub}:vB")
            check_4pt(x2, p4, p5, neg(y2), f"{tag}:{sub}:vC")
            require(mdet(madd(x0, qt)) != Q0, f"{tag}:{sub}: other M0 vanishes")
            require(jac8(x0, x1, Q0m, Q1m, Q2m, pa, b0, m0) != Q0, f"{tag}:{sub}: J8=0")

    # Verify J_box^2 = Q^{(0)} / L_0^4, u_W * u_B, and Z_{XY} / Z_{00} = const
    # at two distinct generic points of S_fin (over Q or Quad).
    qbs, qts = [p0, p2, p4], [p1, p3, p5]
    tbs, tts = [T[0], T[2], T[4]], [T[1], T[3], T[5]]
    ref_l = (Q1, fmpq(19))
    z_ratios = []
    for u0, v0 in [(fmpq(-1), fmpq(4)), (fmpq(-2), fmpq(7))]:
        l0, t0 = (Q1, u0), (Q1, v0)
        LA = lpt(l0, Q0m, t0)
        x0 = mscale(-mdet(Q0m) / LA, outer(l0, t0))
        a0 = msub(x0, pa)
        # x1^2 = 0, (x1+Q1)^2 = 0, (x1+a0)^2 = 0, (x1+a0-Q2)^2 = 0
        shifts = [Q1m, a0, msub(a0, Q2m)]
        rows = [(*grad_sq(q), -mdet(q)) for q in shifts]
        sols, z0, o1 = solve_quad_lin_q(rows, (Q0, Q0, Q0, Q0))
        qval = bv_eval_v(Qp0, v0)(u0)
        for x1 in sols:
            x2 = msub(neg(a0), x1)
            xs = [x0, x1, x2]
            ys = [madd(xs[i], Qs[i]) for i in range(3)]
            jrows = [grad_sq(x1)] + [grad_sq(madd(x1, q)) for q in shifts]
            jb = det_generic(jrows, z0, o1)
            require(jb * jb * (LA ** 4) == qval, "J_box^2 != Q0 / L0^4")
            uW0 = trp(qbs[1], x1, x2, qbs[2])
            uB0 = trp(qbs[2], qbs[1], x1, x2)
            rhs = mdet(a0) * mdet(madd(x1, qbs[1])) * mdet(madd(x2, qbs[2])) * mdot2(qbs[1], qbs[2])
            require(uW0 * uB0 == rhs, "uW0 * uB0 identity failed")
        x1 = sols[0]
        xs = [x0, x1, msub(neg(a0), x1)]
        ys = [madd(xs[i], Qs[i]) for i in range(3)]
        z_map = {}
        for X in range(3):
            j, k = (X + 1) % 3, (X + 2) % 3
            uWX = trp(qbs[j], xs[j], xs[k], qbs[k])
            fXB = lpt(ref_l, xs[X], ta) / lpt(ref_l, xs[X], tbs[X])
            for Y in range(3):
                j2, k2 = (Y + 1) % 3, (Y + 2) % 3
                wWY = trp(qts[j2], ys[j2], ys[k2], qts[k2])
                gYB = lpt(ref_l, ys[Y], tb) / lpt(ref_l, ys[Y], tts[Y])
                z_map[(X, Y)] = (uWX / fXB) / (wWY / gYB)
        cur = {}
        for key, val in z_map.items():
            rat = val / z_map[(0, 0)]
            if isinstance(rat, Quad):
                require(rat.b == Q0, f"Z_{key}/Z_00 not rational constant")
                rat = rat.a
            cur[key] = rat
        z_ratios.append(cur)
    require(z_ratios[0] == z_ratios[1], "Z_{XY}/Z_{00} varies on S_fin")

    print(f"[Check 2] PASS: Q2 and Q0 each have 4 A_1 nodes and 12 I_1 + 6 I_2 "
          f"v-fibers; all 12 8-cut points transverse & non-degenerate; "
          f"J8(P1) ratio={j8_ratio}; J_box^2, uW*uB, and 9 Z_XY ratios verified")


def _check_g12_branch_locus(Q0m, Q1m, Q2m, pa, Qp0):
    """Exact check over Q(sqrt(D)) that G_{12,r} cap {Q^{(0)}=0} has 4 distinct
    points per r, all with L_0 != 0, off G_{12,3-r}, and x_p^2 != 0."""
    s0, s1, s2 = mdet(Q0m), mdet(Q1m), mdet(Q2m)
    q12 = mdot2(Q1m, Q2m)
    d12 = q12 * q12 - fmpq(4) * s1 * s2
    L1, L2 = bv_lpt(Q1m), bv_lpt(Q2m)
    r12 = z_prim(bv_res_u(L1, L2, 1, 1))
    require(r12.degree() == 2 and is_squarefree_z(r12), "G12: r12 not sqfree deg 2")
    c0, c1, c2 = fmpq(r12[0]), fmpq(r12[1]), fmpq(r12[2])
    disc = c1 * c1 - fmpq(4) * c2 * c0
    ok, sd = q_is_square(disc)
    if ok:
        vs = [(-c1 + sd) / (Q2 * c2), (-c1 - sd) / (Q2 * c2)]
        z0, o1 = Q0, Q1
    else:
        sq = Quad(Q0, Q1, disc)
        vs = [(Quad(-c1, Q0, disc) + sq) / (Q2 * c2),
              (Quad(-c1, Q0, disc) - sq) / (Q2 * c2)]
        z0, o1 = Quad(Q0, Q0, disc), Quad(Q1, Q0, disc)

    u12 = []
    for vr in vs:
        l10 = L1[0][0] + L1[0][1] * vr
        l11 = L1[1][0] + L1[1][1] * vr
        require(l11 != z0, "G12: u_{12,r} at u=inf")
        ur = outer((o1, -l10 / l11), (o1, vr))
        require(mdet(ur) == z0 and mdot2(ur, Q1m) == z0 and mdot2(ur, Q2m) == z0,
                "G12: u_{12,r} not null/orthogonal")
        u12.append(ur)
    require(mdot2(u12[0], u12[1]) != z0, "G12: 2 u1.u2 = 0")

    def ptrim(a):
        a = list(a)
        while a and a[-1] == z0:
            a.pop()
        return a

    def padd(a, b):
        n = max(len(a), len(b))
        return ptrim([(a[i] if i < len(a) else z0) + (b[i] if i < len(b) else z0)
                      for i in range(n)])

    def pmul(a, b):
        if not a or not b:
            return []
        out = [z0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            for j, bj in enumerate(b):
                out[i + j] = out[i + j] + ai * bj
        return ptrim(out)

    def pscale(s, a):
        return ptrim([s * x for x in a])

    def pmod(a, b):
        a = ptrim(a); b = ptrim(b)
        require(len(b) > 0, "pmod by zero")
        db = len(b) - 1; lb = b[-1]
        while len(a) - 1 >= db:
            sh = len(a) - 1 - db
            f = a[-1] / lb
            for i in range(db + 1):
                a[sh + i] = a[sh + i] - f * b[i]
            a = ptrim(a)
        return a

    def pgcd_deg(a, b):
        a = ptrim(a); b = ptrim(b)
        while b:
            a, b = b, pmod(a, b)
        return len(a) - 1

    def pinterp(vals):
        # Lagrange interpolation at 0, 1, ..., len(vals)-1 over F
        n = len(vals)
        res = []
        for i in range(n):
            if vals[i] == z0:
                continue
            bas = [o1]; den = o1
            for j in range(n):
                if j != i:
                    bas = pmul(bas, [z0 - fmpq(j), o1])
                    den = den * fmpq(i - j)
            res = padd(res, pscale(vals[i] / den, bas))
        return res

    def peval(a, x):
        acc = z0
        for c in reversed(a):
            acc = acc * x + c
        return acc

    for r in (0, 1):
        ur, uo = u12[r], u12[1 - r]
        # G_{12,r}(u, v) = 2 a0L . ur = -s0 <l|ur|t] - (2 pa.ur) <l|Q0|t]
        w = msub(mscale(-s0, ur), mscale(mdot2(pa, ur), Q0m))
        # <(1,u)|w|(1,v)] = (w3 - w2 v) + (-w1 + w0 v) u
        g00, g01, g10, g11 = w[3], -w[2], -w[1], w[0]
        require(g00 * g11 - g01 * g10 != z0, f"G12_{r} not smooth (1,1)")

        def sample(k):
            vk = fmpq(k)
            lv = (g10 + g11 * vk, -(g00 + g01 * vk))
            tv = (o1, o1 * vk)
            l0 = lpt(lv, Q0m, tv)
            a0l = msub(mscale(-s0, outer(lv, tv)), mscale(l0, pa))
            require(mdot2(a0l, ur) == z0, f"G12_{r} param check")
            m4l = s0 * lpt(lv, pa, tv)
            # x_perp = c1 Q1 + c2 Q2: 2 s1 c1 + q12 c2 = -s1, q12 c1 + 2 s2 c2 = s2 - 2 a0.Q2
            # det = 4 s1 s2 - q12^2 = -d12
            rhs1 = -s1 * l0
            rhs2 = s2 * l0 - mdot2(a0l, Q2m)
            c1l = (rhs1 * (Q2 * s2) - rhs2 * q12) / (-d12)
            c2l = ((Q2 * s1) * rhs2 - q12 * rhs1) / (-d12)
            # I_N = L0^2 * (-a0^2 - 2 x_perp . a0) = L0^2 * sigma * (2 a0 . uo)
            in_v = -l0 * m4l - c1l * mdot2(Q1m, a0l) - c2l * mdot2(Q2m, a0l)
            # X_N = L0^2 * x_perp^2 (equals L0^2 * x_p^2 whenever sigma = 0)
            xn_v = c1l * c1l * s1 + c1l * c2l * q12 + c2l * c2l * s2
            go_v = mdot2(a0l, uo)
            # Homogenized Q^{(0)}(lv, tv) of degree 8 in v
            qv = z0
            for i in range(5):
                ci = z0
                for j in range(Qp0[i].degree(), -1, -1):
                    ci = ci * vk + Qp0[i][j]
                p0 = o1
                for _ in range(4 - i): p0 = p0 * lv[0]
                for _ in range(i): p0 = p0 * lv[1]
                qv = qv + ci * p0
            require(qv == d12 * in_v * in_v, f"G12_{r}: Q0 != d12 * I_N^2")
            return l0, in_v, xn_v, go_v

        # 9 points certify the degree-8 identity Q0(lv, tv) == d12 * I_N^2 identically
        samps = [sample(k) for k in range(10)]
        L0p = pinterp([samps[k][0] for k in range(3)])
        INp = pinterp([samps[k][1] for k in range(5)])
        XNp = pinterp([samps[k][2] for k in range(5)])
        Gop = pinterp([samps[k][3] for k in range(3)])
        require(peval(L0p, fmpq(9)) == samps[9][0], "G12 L0 deg")
        require(peval(INp, fmpq(9)) == samps[9][1], "G12 IN deg")
        require(peval(XNp, fmpq(9)) == samps[9][2], "G12 XN deg")
        require(peval(Gop, fmpq(9)) == samps[9][3], "G12 Go deg")
        require(len(INp) - 1 == 4, f"G12_{r}: deg(I_N) != 4")
        dINp = ptrim([INp[i] * fmpq(i) for i in range(1, len(INp))])
        require(pgcd_deg(INp, dINp) == 0, f"G12_{r}: I_N not squarefree")
        require(pgcd_deg(INp, L0p) == 0, f"G12_{r}: branch pt on L_0=0")
        require(pgcd_deg(INp, XNp) == 0, f"G12_{r}: x_p^2 = 0 at branch pt")
        require(pgcd_deg(INp, Gop) == 0, f"G12_{r}: branch pt on G12_other")


def check_3_nonsquare_slices():
    # (a) The 4 discriminants of A_0|_{D_0} along p_5 = eps * q_5, p_B = p_{B0} - eps * q_5
    #     (with p_7* and q_5). Note A_0 has degree <= 2 in eps, so disc has degree <= 4 in eps.
    L7, T7, ps7 = make_kin_q(P7_L, P7_T)
    p0, p1, p2, p3, p4, pa, pb = ps7
    Q0m, QB0 = madd(p0, p1), madd(p2, p3)
    q5 = outer(Q5_L, Q5_T)
    la, ta, lb, tb = L7[5], T7[5], L7[6], T7[6]
    lbp, tbp = pt(Q0m, tb), lp(lb, Q0m)
    xa = la[1] / la[0]
    ya = ta[1] / ta[0]
    xbp = lbp[1] / lbp[0]
    ybp = tbp[1] / tbp[0]

    def a0_line_disc(eps, kind, val):
        Q1e = msub(QB0, mscale(eps, q5))
        Q2e = madd(p4, mscale(eps, q5))
        _, _, _, _, _, A0, _ = tardigrade_bv(Q0m, Q1e, Q2e, pa, pb)
        pol = bv_eval_u(A0, val) if kind == "u" else bv_eval_v(A0, val)
        # Explicit b^2 - 4ac so it is a polynomial of degree <= 4 in eps
        return pol[1] * pol[1] - fmpq(4) * pol[2] * pol[0]

    es = [fmpq(k) for k in range(6)]
    a0_degs = []
    for nm, kind, val in [("xa", "u", xa), ("xbp", "u", xbp),
                          ("ya", "v", ya), ("ybp", "v", ybp)]:
        ys = [a0_line_disc(e, kind, val) for e in es]
        dp = interp_q(es[:5], ys[:5])
        require(dp(es[5]) == ys[5], f"disc({nm}) deg > 4")
        require(dp(Q0) != Q0, f"disc({nm})(0) = 0")
        zd = z_prim(dp)
        require(zd.degree() >= 1 and is_squarefree_z(zd),
                f"disc({nm})(eps) not squarefree of deg >= 1")
        a0_degs.append((nm, zd.degree()))

    # (b) Verify M2B . M0W = M2B . M0B = M2B . M2W = 2 and M2B . aBW_0 = 2 at p_8*,
    #     with squarefree discriminants (and no intersection on L_0 = 0 or L_2 = 0).
    L8, T8, ps8 = make_kin_q(P8_L, P8_T)
    Q08 = madd(ps8[0], ps8[1]); Q18 = madd(ps8[2], ps8[3]); Q28 = madd(ps8[4], ps8[5])
    s0, s1, s2 = mdet(Q08), mdet(Q18), mdet(Q28)
    pa8, pb8 = ps8[6], ps8[7]
    t4 = T8[4]
    for nm, isB0 in [("M0W", False), ("M0B", True)]:
        def f12(u, v):
            # x0 = -s0 * n0 / L0, x2 = -s2 * n2 / L2
            n0 = outer((Q1, v), T8[0]) if isB0 else outer(L8[0], (Q1, v))
            n2 = outer((Q1, u), t4)
            l0 = mdot2(n0, Q08)
            l2 = mdot2(n2, Q28)
            # L0 * L2 * (pa - x0 - x2)^2
            g1 = (s0 * l2 * mdot2(pa8, n0) + s2 * l0 * mdot2(pa8, n2)
                  + s0 * s2 * mdot2(n0, n2))
            # L0 * L2 * (s1 + 2 Q1 . (pa - x0 - x2))
            g2 = ((s1 + mdot2(Q18, pa8)) * l0 * l2
                  + s0 * l2 * mdot2(Q18, n0) + s2 * l0 * mdot2(Q18, n2))
            return g1, g2, l0, l2

        G1 = bv_from_fn(lambda u, v: f12(u, v)[0], 1, 1)
        G2 = bv_from_fn(lambda u, v: f12(u, v)[1], 1, 1)
        rv = z_prim(bv_res_u(G1, G2, 1, 1))
        require(rv.degree() == 2 and is_squarefree_z(rv), f"M2B.{nm} res_u bad")
        # Check no root at L0(v) = 0 or at u = inf (G1[1] = G2[1] = 0)
        l0p = z_prim(interp_q([Q0, Q1], [f12(Q0, Q0)[2], f12(Q0, Q1)[2]]))
        require(rv.gcd(l0p).degree() == 0, f"M2B.{nm} hits L0=0")
        require(z_prim(G1[1]).gcd(z_prim(G2[1])).degree() == 0, f"M2B.{nm} hits u=inf")
        # Also check L2(u) = 0 doesn't give a root (swap u, v)
        G1s = bv_from_fn(lambda v, u: f12(u, v)[0], 1, 1)
        G2s = bv_from_fn(lambda v, u: f12(u, v)[1], 1, 1)
        ru = z_prim(bv_res_u(G1s, G2s, 1, 1))
        l2p = z_prim(interp_q([Q0, Q1], [f12(Q0, Q0)[3], f12(Q1, Q0)[3]]))
        require(ru.degree() == 2 and ru.gcd(l2p).degree() == 0, f"M2B.{nm} hits L2=0")

    # M2B cap M2W: Q^{(2)}(x_4, y_4) as poly in x_4 (deg 4 squarefree)
    _, _, _, _, _, _, Qp2 = tardigrade_bv(Q28, Q08, Q18, pa8, pb8)
    qx4_q = bv_eval_v(Qp2, t4[1] / t4[0])
    qx4 = z_prim(qx4_q)
    require(qx4.degree() == 4 and is_squarefree_z(qx4), "Q2(x4, y4) not sqfree deg 4")
    require(qx4_q(L8[4][1] / L8[4][0]) != Q0, "Q2(x4, y4) = 0 at p_8*")

    # M2B cap aBW_0: on aBW_0, x0(t) = -s0 (1,t) ta^T / L0(t), a0 = mu_a ta^T
    la8, ta8 = L8[6], T8[6]
    def abw_nu2_scaled(t):
        lt = (Q1, t)
        l0 = lpt(lt, Q08, ta8)
        # m = L0 * mu_a = -s0 * lt - l0 * la8 (linear in t)
        m = (-s0 * lt[0] - l0 * la8[0], -s0 * lt[1] - l0 * la8[1])
        # <m|Q1|nu1] = -s1*l0, <m|Q2|nu2] = -s2*l0, nu1 + nu2 = -ta8
        # => <m|Q1|nu2] = s1*l0 - <m|Q1|ta8], <m|Q2|nu2] = -s2*l0
        a11, a12 = lpt(m, Q18, (Q1, Q0)), lpt(m, Q18, (Q0, Q1))
        a21, a22 = lpt(m, Q28, (Q1, Q0)), lpt(m, Q28, (Q0, Q1))
        r1 = s1 * l0 - lpt(m, Q18, ta8)
        r2 = -s2 * l0
        # det * nu2 has degree 2 in t; verify 6-cut equations when l0, dt != 0
        dt = a11 * a22 - a12 * a21
        nu2n = (r1 * a22 - r2 * a12, a11 * r2 - a21 * r1)
        require(l0 != Q0 and dt != Q0, "aBW_0 sample degenerate")
        x0t = mscale(-s0 / l0, outer(lt, ta8))
        mu_a = (m[0] / l0, m[1] / l0)
        nu2 = (nu2n[0] / dt, nu2n[1] / dt)
        nu1 = (-ta8[0] - nu2[0], -ta8[1] - nu2[1])
        x1t, x2t = outer(mu_a, nu1), outer(mu_a, nu2)
        require(madd(madd(x0t, x1t), x2t) == pa8, "aBW_0 mom cons")
        require(mdet(madd(x0t, Q08)) == Q0 and mdet(madd(x1t, Q18)) == Q0
                and mdet(madd(x2t, Q28)) == Q0, "aBW_0 6-cut failed")
        return nu2n

    n0p = interp_q([Q0, Q1, Q2], [abw_nu2_scaled(fmpq(k))[0] for k in range(3)])
    n1p = interp_q([Q0, Q1, Q2], [abw_nu2_scaled(fmpq(k))[1] for k in range(3)])
    require(n0p.degree() == 2 and n1p.degree() == 2, "aBW_0 -> P^1_v2 deg != 2")
    require(z_prim(n0p).gcd(z_prim(n1p)).degree() == 0, "aBW_0 -> P^1_v2 basepoint")
    # disc_t(n0(t) * y - n1(t)) is deg 2 in y
    yvar = fmpq_poly([Q0, Q1])
    c0 = yvar * n0p[0] - fmpq_poly([n1p[0]])
    c1 = yvar * n0p[1] - fmpq_poly([n1p[1]])
    c2 = yvar * n0p[2] - fmpq_poly([n1p[2]])
    dabw_q = c1 * c1 - c2 * c0 * fmpq(4)
    dabw = z_prim(dabw_q)
    require(dabw.degree() == 2 and is_squarefree_z(dabw), "aBW_0 disc not sqfree")
    require(dabw_q(t4[1] / t4[0]) != Q0, "aBW_0 disc(y4) = 0 at p_8*")

    print(f"[Check 3] PASS: A0|D0 disc(eps) squarefree degs={a0_degs}; "
          f"M2B.(M0W,M0B,M2W,aBW_0)=2 and squarefree")


# ---------------------------------------------------------------------------
# Check 4: Exact Abel-compatible Res_M, 13 known forms, and res12 certificate
# ---------------------------------------------------------------------------

def get_abel_space_q(X, Y):
    def rels(E):
        return ord_units(X, Y) + [mdiff_vec((E - 8) // 2)]

    eq = []
    for i1 in range(6):
        E1 = 8 + i1
        for i2 in range(i1 + 1, 6):
            E2 = 8 + i2
            if int_num(X, Y, E1, E2) == 0:
                continue
            row = [Q0] * 36
            r1, r2 = rels(E1), rels(E2)
            for r in range(6):
                row[i1 * 6 + r] = fmpq(r1[r][E2])
                row[i2 * 6 + r] = fmpq(r2[r][E1])
            eq.append(row)
    for i1 in range(6):
        E1 = 8 + i1
        rs = rels(E1)
        for r in range(6):
            if all(rs[r][c] == 0 for c in range(14) if int_num(X, Y, E1, c) > 0):
                row = [Q0] * 36
                row[i1 * 6 + r] = Q1
                eq.append(row)
    Me = fmpq_mat(len(eq), 36, [x for row in eq for x in row])
    return q_nullspace(Me), rels


def r_ec_q(vec, rels, E, c):
    if E >= 8:
        rs = rels(E)
        ei = E - 8
        return sum((vec[ei * 6 + r] * fmpq(rs[r][c]) for r in range(6)), Q0)
    if c >= 8:
        return -r_ec_q(vec, rels, c, E)
    return Q0


def res12_p5_q(r_fn, aZ_fn, u):
    v = [u[0], u[0], u[1], u[1], u[2], u[2], u[3], u[3], Q0, Q0, Q0, Q0]
    v[4] += r_fn(12, 2); v[2] += r_fn(12, 6); v[3] += r_fn(12, 6); v[6] += r_fn(12, 4)
    v[0] -= r_fn(13, 1); v[2] -= r_fn(13, 7); v[6] -= r_fn(13, 5); v[7] -= r_fn(13, 5)
    v[2] += r_fn(12, 13); v[6] += r_fn(12, 13)
    v[0] -= r_fn(10, 1); v[3] += r_fn(10, 6)
    v[4] += r_fn(11, 2); v[7] -= r_fn(11, 5)
    v[8] += aZ_fn(10); v[9] += aZ_fn(10)
    v[10] += aZ_fn(11); v[11] += aZ_fn(11)
    return v


def check_4_abel_and_certificate():
    # (a) (0, 1) and (1, 0): dim 17, cert_{01} = 0 and cert_{10} = 0
    for X, Y, kind in [(0, 1, "01"), (0, 2, "01"), (1, 0, "10"), (2, 0, "10")]:
        vs, rels = get_abel_space_q(X, Y)
        require(len(vs) == 17, f"dim Abel({X},{Y}) = {len(vs)} != 17")
        for w in vs:
            if kind == "01":
                cert = r_ec_q(w, rels, 9, 0) + r_ec_q(w, rels, 8, 3)
            else:
                cert = r_ec_q(w, rels, 8, 4) + r_ec_q(w, rels, 9, 7)
            require(cert == Q0, f"cert_{kind} != 0 on ({X},{Y})")

    # (b) 13 explicit known dlog 2-forms on D_{00}, with 22-curve divisors
    #     (0..13 = D_{00}, 14..21 = E02_1, E02_2, E12_1, E12_2, E01_1, E01_2, L_+, L_-)
    G = build_gram_18()
    us = ord_units(0, 0)
    u22 = [u + [0] * 8 for u in us]
    # div(M_i) = M_{iW} + M_{iB} - L_+ - L_- - sum_{j != i} E_{ij}
    def m22(i):
        v = [0] * 22
        v[8 + 2 * i] = 1; v[9 + 2 * i] = 1; v[20] = -1; v[21] = -1
        es = {0: [14, 15, 18, 19], 1: [16, 17, 18, 19], 2: [14, 15, 16, 17]}[i]
        for e in es:
            v[e] = -1
        return v

    def vsub(a, b):
        return [a[i] - b[i] for i in range(len(a))]

    def vadd(a, b):
        return [a[i] + b[i] for i in range(len(a))]

    m12_22 = vsub(m22(1), m22(2))
    m02_22 = vsub(m22(0), m22(2))
    # 13 pairs (a, b): 4 from {f0W, g0B} x {f0B, g0W}, 4 with Z, 4 with M1/M2, 1 (M0/M2)^(M1/M2)
    pairs13 = (
        [(u22[a], u22[b]) for a in (0, 3) for b in (1, 2)]
        + [(u22[a], u22[4]) for a in (0, 1, 2, 3)]
        + [(u22[a], m12_22) for a in (0, 1, 2, 3)]
        + [(m02_22, m12_22)]
    )
    require(len(pairs13) == 13, "expected 13 forms")

    def c22_in_18(c):
        if c < 14:
            return dxy_in_18(0, 0, c)
        v = [0] * 18; v[c - 4] = 1
        return v

    # Verify each of the 13 forms has zero residue on every infinity curve C (14..21):
    # if ord_C(a) = oa, ord_C(b) = ob, the tame-symbol divisor oa*b - ob*a has
    # zero order on C and zero order on every curve C' != C that meets C (C.C' > 0).
    for fi, (a, b) in enumerate(pairs13):
        for C in range(14, 22):
            oa, ob = a[C], b[C]
            if oa == 0 and ob == 0:
                continue
            vc = c22_in_18(C)
            for Cp in range(22):
                if Cp == C:
                    continue
                coeff = oa * b[Cp] - ob * a[Cp]
                if coeff != 0:
                    vcp = c22_in_18(Cp)
                    inter = sum(vc[i] * G[i][j] * vcp[j] for i in range(18) for j in range(18))
                    require(inter == 0, f"form {fi} has pole on inf curve {C} at {Cp}")

    # Build Res_M vectors of the 13 forms in the 36-dim alpha basis
    vs00, rels00 = get_abel_space_q(0, 0)
    require(len(vs00) == 18, f"dim Abel(0,0) = {len(vs00)} != 18")

    def is_triv(E, r):
        rs = rels00(E)
        return all(rs[r][c] == 0 for c in range(14) if int_num(0, 0, E, c) > 0)

    kv = []
    for a, b in [(0, 1), (0, 2), (3, 1), (3, 2), (0, 4), (1, 4), (2, 4), (3, 4)]:
        v = [Q0] * 36
        for ei in range(6):
            E = 8 + ei
            if not is_triv(E, b): v[ei * 6 + b] += fmpq(us[a][E])
            if not is_triv(E, a): v[ei * 6 + a] -= fmpq(us[b][E])
        kv.append(v)
    md0 = mdiff_vec(0)
    for a in (0, 1, 2, 3):
        v = [Q0] * 36
        for ei in range(6):
            E = 8 + ei
            if ei // 2 == 0: v[ei * 6 + 5] += fmpq(us[a][E])
            if not is_triv(E, a): v[ei * 6 + a] -= fmpq(md0[E])
        kv.append(v)
    vm = [Q0] * 36
    for ei in range(6):
        vm[ei * 6 + 5] = fmpq([1, -1, 1][ei // 2])
    kv.append(vm)

    def cert00(w):
        pa_s = sum((fmpq(int_num(0, 0, 8 + ei, c)) * r_ec_q(w, rels00, 8 + ei, c)
                    for c in (0, 1, 2, 3) for ei in range(6)), Q0)
        pb_s = sum((fmpq(int_num(0, 0, 8 + ei, c)) * r_ec_q(w, rels00, 8 + ei, c)
                    for c in (4, 5, 6, 7) for ei in range(6)), Q0)
        require(pa_s + pb_s == Q0, "Psum_a + Psum_b != 0")
        c01 = r_ec_q(w, rels00, 9, 0) + r_ec_q(w, rels00, 8, 3)
        c10 = r_ec_q(w, rels00, 8, 4) + r_ec_q(w, rels00, 9, 7)
        return -pa_s + c01 - c10

    for i, w in enumerate(kv):
        require(cert00(w) == Q0, f"known form {i} has cert00 != 0")
    Mk = fmpq_mat(13, 36, [x for v in kv for x in v])
    require(Mk.rank() == 12, f"known Res_M rank {Mk.rank()} != 12")
    # Also verify the 13 forms are linearly independent as 2-forms (via all node residues)
    node_pairs = [(i, j) for i in range(14) for j in range(i + 1, 14)]
    Mn = fmpq_mat(13, len(node_pairs),
                  [fmpq(a[i] * b[j] - a[j] * b[i]) for a, b in pairs13 for i, j in node_pairs])
    require(Mn.rank() == 13, f"13 known forms node rank {Mn.rank()} != 13")

    # Explicit 6 complement basis vectors e_0..e_5 (all integer, M_0-free!)
    # (Using 2*e_0 and 2*e_1 renamed as e_0, e_1 to keep integer entries.)
    def mk_e(spec):
        v = [Q0] * 36
        for ei, ri, val in spec:
            v[ei * 6 + ri] = fmpq(val)
        return v

    # ei: 2=M1W, 3=M1B, 4=M2W, 5=M2B; ri: 0=f0W, 1=f0B, 2=g0W, 3=g0B, 4=Z, 5=Mdiff
    extras = [
        mk_e([(2, 3, 2), (2, 4, -1), (2, 5, 1),
              (3, 3, 2), (3, 4, -1), (3, 5, 1),
              (5, 2, -2), (5, 3, -2), (5, 5, -2)]),
        mk_e([(3, 2, 2), (3, 3, 2), (3, 5, 2),
              (4, 3, -2), (4, 4, 1), (4, 5, -1),
              (5, 3, -2), (5, 4, 1), (5, 5, -1)]),
        mk_e([(4, 0, 1), (4, 3, -1)]),
        mk_e([(4, 1, 1), (4, 2, -1)]),
        mk_e([(5, 0, 1), (5, 3, -1)]),
        mk_e([(5, 1, 1), (5, 2, -1)]),
    ]
    Mke = fmpq_mat(19, 36, [x for v in kv + extras for x in v])
    Mall = fmpq_mat(37, 36, [x for v in kv + extras + vs00 for x in v])
    require(Mke.rank() == 18 and Mall.rank() == 18, "kv + extras != Abel(0,0)")
    ecerts = [cert00(e) for e in extras]
    require(ecerts == [Q0, Q0, fmpq(-2), fmpq(-2), fmpq(-2), fmpq(-2)],
            f"unexpected extra certs {ecerts}")

    # (c) Verify res12 on all 7 M_0-free known forms and all 4 soft limits
    R3 = [
        [-1, -1, 1, 1, 0, 0, 0, 0],
        [0, 0, 0, 0, -1, -1, 1, 1],
        [0, -1, 1, 0, 0, -1, 1, 0],
    ]
    p12 = list(range(14)); p12[10], p12[12] = 12, 10; p12[11], p12[13] = 13, 11
    pbt = [4, 5, 6, 7, 0, 1, 2, 3, 9, 8, 11, 10, 13, 12]
    res12_p4 = lambda rf, aZ, u: res12_p5_q(
        lambda a, b: rf(pbt[a], pbt[b]), lambda e: -aZ(pbt[e]), (u[3], u[2], u[1], u[0]))
    res12_p3 = lambda rf, aZ, u: res12_p5_q(
        lambda a, b: rf(p12[a], p12[b]), lambda e: aZ(p12[e]), u)
    res12_p2 = lambda rf, aZ, u: res12_p4(
        lambda a, b: rf(p12[a], p12[b]), lambda e: aZ(p12[e]), u)

    fx = vsub(us[0], us[3]); fy = vsub(us[1], us[2])
    uw = vsub(vadd(us[4], us[1]), us[3])
    b0v = [0] * 14; b0v[4] = b0v[5] = b0v[6] = b0v[7] = 1
    a0v = [0] * 14; a0v[0] = a0v[1] = a0v[2] = a0v[3] = 1
    m2v = [0] * 14; m2v[12] = m2v[13] = 1
    for a, b in [(fx, fy), (fx, uw), (fy, uw), (fx, md0), (fy, md0),
                 (vsub(b0v, m2v), md0), (vsub(a0v, m2v), md0)]:
        rf = lambda c1, c2, a=a, b=b: fmpq(a[c1] * b[c2] - a[c2] * b[c1])
        u = (-rf(0, 1), -rf(6, 7), -rf(2, 3), -rf(4, 5))
        for fn in (res12_p5_q, res12_p4, res12_p3, res12_p2):
            v = fn(rf, lambda e: Q0, u)
            require(all(x == Q0 for x in v[8:]), "M0-free known form nonzero on q")
            Mr = fmpq_mat(4, 8, [fmpq(x) for r in R3 for x in r] + v[:8])
            require(Mr.rank() == 3, f"known form failed res12: {v}")

    # 24/24 residue-sum checks on e_0..e_5 across all 4 limits
    for k, e in enumerate(extras):
        rf = lambda a, b, e=e: r_ec_q(e, rels00, a, b)
        aZ = lambda c, e=e: e[(c - 8) * 6 + 4]
        two_u = -sum((fmpq(int_num(0, 0, E, c)) * rf(E, c)
                      for c in (0, 2, 4, 6) for E in (10, 11, 12, 13)), Q0)
        for fn in (res12_p5_q, res12_p4, res12_p3, res12_p2):
            v = fn(rf, aZ, (Q0, Q0, Q0, Q0))
            require(sum(v, Q0) + two_u == Q0, f"res-sum failed for e_{k}")

    # Verify d_xa - d_ya vanishes on R1, R2, R3 and div(M_1/b_0)|_{E_0},
    # and compute (d_xa - d_ya) and q-coeffs on e_0..e_5 at p5 and p3.
    div_m1b0 = [0, 0, -1, -1, 0, 0, -1, -1, 1, 1, 1, 1]
    for r in R3 + [div_m1b0]:
        require((r[0] - r[1]) - (r[4] - r[5]) == 0, "d_xa - d_ya nonzero on rel")
    d5, d3 = [], []
    for k, e in enumerate(extras):
        rf = lambda a, b, e=e: r_ec_q(e, rels00, a, b)
        aZ = lambda c, e=e: e[(c - 8) * 6 + 4]
        v5 = res12_p5_q(rf, aZ, (Q0, Q0, Q0, Q0))
        v3 = res12_p3(rf, aZ, (Q0, Q0, Q0, Q0))
        require(v5[8] == v5[9] == v5[10] == v5[11], f"p5 q-coeffs unequal on e_{k}")
        require(v3[8] == v3[9] == v3[10] == v3[11], f"p3 q-coeffs unequal on e_{k}")
        d5.append((v5[0] - v5[1]) - (v5[4] - v5[5]))
        d3.append((v3[0] - v3[1]) - (v3[4] - v3[5]))
    require(d5 == [Q0, Q0, Q0, -Q1, -Q1, Q0], f"unexpected d5={d5}")
    require(d3 == [Q0, Q0, -Q1, Q0, Q0, -Q1], f"unexpected d3={d3}")
    # Also verify 2*(d5 + d3) == ecerts (exact fmpq before formatting as int)
    require([Q2 * (d5[k] + d3[k]) for k in range(6)] == ecerts, "cert != 2(d5+d3)")
    d5_i = [int(x) for x in d5]
    d3_i = [int(x) for x in d3]

    print(f"[Check 4] PASS: Abel(0,1/2)=(1,0)/(2,0) dim=17 cert=0; "
          f"Abel(0,0) dim=18 = 12 (from 13 inf-free forms, cert=0) + 6 extras; "
          f"7x4 known & 24/24 res-sum OK; d5={d5_i}, d3={d3_i}, cert=2*(d5+d3)")


# ---------------------------------------------------------------------------
# Check 5: Exact p_5 = eps * q_5 -> 0 specialization on S_+ (and S_-) at p_7*
# ---------------------------------------------------------------------------

def poly_ord_at(p, r):
    """Exact vanishing order of nonzero fmpq_poly p at r in Q."""
    require(p != fmpq_poly([]), "poly_ord_at: zero poly")
    lin = fmpq_poly([-r, Q1])
    k = 0
    while p % lin == fmpq_poly([]):
        p = p // lin
        k += 1
    return k


def splus_data(L, T, ps, q5_l, q5_t):
    """Build exact bivariate polynomials on S_+ (4=B, x_2 = mu * t_4^T)."""
    p0, p1, p2, p3, p4, pa, pb = ps
    pA, pB = madd(p0, p1), madd(p2, p3)
    sA, sB = mdet(pA), mdet(pB)
    l2, l3, l4, la, lb = L[2], L[3], L[4], L[5], L[6]
    t4, ta, tb = T[4], T[5], T[6]
    q5 = outer(q5_l, q5_t)
    v2 = pt(pB, t4)

    def raw(x, y):
        l, t = (Q1, x), (Q1, y)
        LA = lpt(l, pA, t)
        # a0L = LA * a0 = -sA * l t^T - LA * pa  (bideg (1,1))
        a0L = msub(mscale(-sA, outer(l, t)), mscale(LA, pa))
        b0L = madd(a0L, mscale(LA, madd(madd(pa, pA), pb)))
        v1L = pt(a0L, t4)
        # r1L = LA * (-a0^2) = -sA * <l|pa|t]
        r1L = -sA * lpt(l, pa, t)
        # r2L = LA * (sB - 2 a0 . pB)
        r2L = sB * LA - mdot2(a0L, pB)
        G2 = ab(v2, v1L)  # = LA * det, bideg (1,1)
        # muN = LA * G2 * mu = LA * r1L * v2 - r2L * v1L, bideg (2,2)
        muN = (LA * r1L * v2[0] - r2L * v1L[0], LA * r1L * v2[1] - r2L * v1L[1])
        # y2N = LA * G2 * (x2 + p4)
        y2N = madd(outer(muN, t4), mscale(LA * G2, p4))
        # x1N = LA * G2 * (-a0 - x2) = -G2 * a0L - muN * t4^T
        x1N = msub(mscale(-G2, a0L), outer(muN, t4))
        M1N = mdot2(x1N, p2)  # = LA * G2 * M1 (since x1^2 = p2^2 = 0)
        M2N = -mdot2(y2N, q5)  # = LA * G2 * (-2 y2 . q5)
        m1w = lpt(l2, a0L, t4)
        m1b = lpt(l3, b0L, t4)
        return LA, G2, muN, M1N, M2N, m1w, m1b, a0L, b0L, x1N, y2N

    LA_bv, m2L_bv, m4L_bv, sL_bv, tL_bv, A0_bv, _ = tardigrade_bv(pA, pB, p4, pa, pb)
    G2_bv = bv_from_fn(lambda x, y: raw(x, y)[1], 1, 1)
    mu4_bv = bv_from_fn(lambda x, y: ab(raw(x, y)[2], l4), 2, 2)
    M1N_bv = bv_from_fn(lambda x, y: raw(x, y)[3], 2, 2)
    M2N_bv = bv_from_fn(lambda x, y: raw(x, y)[4], 2, 2)
    m1w_bv = bv_from_fn(lambda x, y: raw(x, y)[5], 1, 1)
    m1b_bv = bv_from_fn(lambda x, y: raw(x, y)[6], 1, 1)
    return (LA_bv, m2L_bv, m4L_bv, sL_bv, tL_bv, A0_bv,
            G2_bv, mu4_bv, M1N_bv, M2N_bv, m1w_bv, m1b_bv, raw)


def bv_is_smooth_11(F):
    # F = (a + b v) + (c + d v) u; smooth iff a*d - b*c != 0
    a, b = F[0][0], F[0][1]
    c, d = F[1][0], F[1][1]
    return a * d - b * c != Q0


def bv_eval_pt(F, x, y, z0):
    acc = z0
    for i in range(len(F) - 1, -1, -1):
        c = F[i]
        cv = z0
        for j in range(c.degree(), -1, -1):
            cv = cv * y + c[j]
        acc = acc * x + cv
    return acc


def bv_ord_on_smooth_curve(C, F, x0, y0, z0, o1, max_ord=4):
    """Exact vanishing order of F at smooth point (x0, y0) of C(x, y) = 0.

    Parametrizes C locally by x = x0 + t, y = y0 + sum c_k t^k (if C_y != 0)
    or swaps x, y (if C_x != 0), using exact truncated power series over Q/Quad.
    """
    def s_add(a, b): return [a[i] + b[i] for i in range(max_ord + 1)]
    def s_mul(a, b):
        out = [z0] * (max_ord + 1)
        for i in range(max_ord + 1):
            for j in range(max_ord + 1 - i):
                out[i + j] = out[i + j] + a[i] * b[j]
        return out
    def s_const(c): return [c] + [z0] * max_ord
    def s_eval_bv(P, xs, ys):
        acc = s_const(z0)
        for i in range(len(P) - 1, -1, -1):
            c = P[i]
            cv = s_const(z0)
            for j in range(c.degree(), -1, -1):
                cv = s_add(s_mul(cv, ys), s_const(c[j]))
            acc = s_add(s_mul(acc, xs), cv)
        return acc

    require(bv_eval_pt(C, x0, y0, z0) == z0, "point not on curve C")
    cy = bv_eval_pt(bv_dv(C), x0, y0, z0)
    cx = bv_eval_pt(bv_du(C), x0, y0, z0)
    xs = s_const(x0); ys = s_const(y0)
    if cy != z0:
        xs[1] = o1
        for k in range(1, max_ord + 1):
            val = s_eval_bv(C, xs, ys)[k]
            ys[k] = -val / cy
    else:
        require(cx != z0, "C singular at (x0, y0)")
        ys[1] = o1
        for k in range(1, max_ord + 1):
            val = s_eval_bv(C, xs, ys)[k]
            xs[k] = -val / cx
    require(all(c == z0 for c in s_eval_bv(C, xs, ys)), "Hensel lift failed")
    fs = s_eval_bv(F, xs, ys)
    for k in range(max_ord + 1):
        if fs[k] != z0:
            return k
    raise RuntimeError(f"order exceeds max_ord={max_ord}")


def check_5_soft_limit_p5():
    L, T, ps = make_kin_q(P7_L, P7_T)
    p0, p1, p2, p3, p4, pa, pb = ps
    pA, pB = madd(p0, p1), madd(p2, p3)
    sA, sB = mdet(pA), mdet(pB)
    l2, l3, l4, la, lb = L[2], L[3], L[4], L[5], L[6]
    t2, t3, t4, ta, tb = T[2], T[3], T[4], T[5], T[6]
    q5 = outer(Q5_L, Q5_T)
    require(mdot2(p4, q5) != Q0 and sA != Q0 and sB != Q0, "p7*: zero mass")
    for i in range(7):
        for j in range(i + 1, 7):
            require(ab(L[i], L[j]) != Q0 and sb(T[i], T[j]) != Q0, f"p7*: col {(i,j)}")

    (LA, m2L, m4L, sL, tL, A0, G2, mu4, M1N, M2N, m1w, m1b, raw) = splus_data(
        L, T, ps, Q5_L, Q5_T)

    # 1. Smoothness on S_+ and S_- (via transpose)
    check_smooth_22(A0, "E_0")
    check_smooth_22(M2N, "M2B^+")
    for nm, F in [("LA", LA), ("G2", G2), ("M1W^+", m1w), ("M1B^+", m1b)]:
        require(bv_is_smooth_11(F), f"{nm} not smooth (1,1)")
    # S_- (4=W) is obtained by transposing all momenta (swapping lambda <-> tilde lambda)
    pst = [mtrans(p) for p in ps]
    sm = splus_data(T, L, pst, Q5_T, Q5_L)
    check_smooth_22(sm[9], "M2W^-")
    require(bv_is_smooth_11(sm[10]) and bv_is_smooth_11(sm[11]), "M1^- not smooth")

    # 2. Exact bivariate identities: mu4 = c * A0 and M1N = c' * m1w * m1b
    c_mu = mu4[2][2] / A0[2][2]
    require(c_mu == -Q1, f"unexpected mu4/A0 = {c_mu}")
    require(mu4 == bv_scale(c_mu, A0), "LA*G2*<mu,l4> != -A0")
    prod_m1 = bv_mul(m1w, m1b)
    c_m1 = M1N[2][2] / prod_m1[2][2]
    require(M1N == bv_scale(c_m1, prod_m1), "M1N != const * m1w * m1b")
    require(c_m1 == -sb(t2, t3), f"unexpected M1N const {c_m1}")
    # Also verify raw(x, y) gives an actual 6-cut point at (x, y) = (-3, 7)
    rv = raw(fmpq(-3), fmpq(7))
    x1t = mscale(Q1 / (rv[0] * rv[1]), rv[9])
    y2t = mscale(Q1 / (rv[0] * rv[1]), rv[10])
    require(mdet(x1t) == Q0 and mdet(madd(x1t, pB)) == Q0 and mdet(y2t) == Q0,
            "S_+ 6-cut check failed")

    # 3. The 8 points of E_0 cap D_0 and the 4 points of E_0 cap L_A
    lbp, tbp = pt(pA, tb), lp(lb, pA)
    xa, ya = la[1] / la[0], ta[1] / ta[0]
    xbp, ybp = lbp[1] / lbp[0], tbp[1] / tbp[0]
    require(xa != xbp and ya != ybp, "D_0 lines coincide")

    def root1(pol):
        require(pol.degree() == 1, "expected linear poly")
        return -pol[0] / pol[1]

    pts8 = {
        "xa_s": (xa, root1(bv_eval_u(sL, xa))),
        "xa_t": (xa, root1(bv_eval_u(tL, xa))),
        "xb_s": (xbp, root1(bv_eval_u(sL, xbp))),
        "xb_t": (xbp, root1(bv_eval_u(tL, xbp))),
        "ya_s": (root1(bv_eval_v(sL, ya)), ya),
        "ya_t": (root1(bv_eval_v(tL, ya)), ya),
        "yb_s": (root1(bv_eval_v(sL, ybp)), ybp),
        "yb_t": (root1(bv_eval_v(tL, ybp)), ybp),
    }
    require(len(set(pts8.values())) == 8, "8 points of E_0 cap D_0 not distinct")
    for nm, (px, py) in pts8.items():
        require(bv_eval_pt(A0, px, py, Q0) == Q0, f"{nm} not on E_0")
        require(bv_eval_pt(LA, px, py, Q0) != Q0, f"{nm} on L_A=0")

    # p_{G2, L}: l = pt(pA, t4), t = t4; p_{G1, L}: l = l4, t = lp(l4, pA)
    y4 = t4[1] / t4[0]
    p_g2l = (root1(bv_eval_v(LA, y4)), y4)
    x4 = l4[1] / l4[0]
    p_g1l = (x4, root1(bv_eval_u(LA, x4)))
    require(p_g2l != p_g1l, "p_G2L == p_G1L")
    require(p_g2l[0] not in (xa, xbp) and p_g2l[1] not in (ya, ybp), "p_G2L on D_0")

    # E_{01, 1}, E_{01, 2}: L_A = L_B = 0
    LB = bv_lpt(pB)
    q01 = z_prim(bv_res_u(LA, LB, 1, 1))
    require(q01.degree() == 2 and is_squarefree_z(q01), "E01 not 2 distinct pts")
    c0, c1, c2 = fmpq(q01[0]), fmpq(q01[1]), fmpq(q01[2])
    d01 = c1 * c1 - fmpq(4) * c2 * c0
    ok01, sd01 = q_is_square(d01)
    if ok01:
        e01_ys = [(-c1 + sd01) / (Q2 * c2), (-c1 - sd01) / (Q2 * c2)]
        z01, o01 = Q0, Q1
    else:
        sq01 = Quad(Q0, Q1, d01)
        e01_ys = [(Quad(-c1, Q0, d01) + sq01) / (Q2 * c2),
                  (Quad(-c1, Q0, d01) - sq01) / (Q2 * c2)]
        z01, o01 = Quad(Q0, Q0, d01), Quad(Q1, Q0, d01)
    e01_pts = []
    for ey in e01_ys:
        den = LA[1][0] + LA[1][1] * ey
        require(den != z01, "E01 at x=inf")
        ex = -(LA[0][0] + LA[0][1] * ey) / den
        require(ex != xa and ex != xbp and ey != ya and ey != ybp, "E01 on D_0")
        require(ey != p_g2l[1] and ey != p_g1l[1], "E01 meets p_G1L/p_G2L")
        e01_pts.append((ex, ey))

    # 4. Exact intersection multiplicities on E_0 (accounting for ALL Bezout counts!)
    # G2 . E_0 = 4: xa_s (1) + yb_t (1) + p_G2L (2)
    require(bv_ord_on_smooth_curve(A0, G2, *pts8["xa_s"], Q0, Q1) == 1, "G2@xa_s")
    require(bv_ord_on_smooth_curve(A0, G2, *pts8["yb_t"], Q0, Q1) == 1, "G2@yb_t")
    require(bv_ord_on_smooth_curve(A0, G2, *p_g2l, Q0, Q1) == 2, "G2@p_G2L")
    # M1W^+ . E_0 = 4: xa_s (1) + p_G2L (1) + qW0 + qW1
    require(bv_ord_on_smooth_curve(A0, m1w, *pts8["xa_s"], Q0, Q1) == 1, "m1w@xa_s")
    require(bv_ord_on_smooth_curve(A0, m1w, *p_g2l, Q0, Q1) == 1, "m1w@p_G2L")
    # M1B^+ . E_0 = 4: yb_t (1) + p_G2L (1) + qB0 + qB1
    require(bv_ord_on_smooth_curve(A0, m1b, *pts8["yb_t"], Q0, Q1) == 1, "m1b@yb_t")
    require(bv_ord_on_smooth_curve(A0, m1b, *p_g2l, Q0, Q1) == 1, "m1b@p_G2L")
    # Check qW0, qW1 and qB0, qB1 are 4 distinct finite points disjoint from D_0 and L_A
    lin_y = lambda yv: z_prim(fmpq_poly([-yv, Q1]))
    rw = z_prim(bv_res_u(m1w, A0, 1, 2))
    rb = z_prim(bv_res_u(m1b, A0, 1, 2))
    require(rw.degree() == 4 and rb.degree() == 4, "rw/rb deg != 4")
    qw = rw // (lin_y(pts8["xa_s"][1]) * lin_y(p_g2l[1]))
    qb = rb // (lin_y(pts8["yb_t"][1]) * lin_y(p_g2l[1]))
    require(rw % (lin_y(pts8["xa_s"][1]) * lin_y(p_g2l[1])) == fmpz_poly([]), "rw div")
    require(rb % (lin_y(pts8["yb_t"][1]) * lin_y(p_g2l[1])) == fmpz_poly([]), "rb div")
    require(is_squarefree_z(qw * qb), "qW, qB not 4 distinct y")
    require(qw.gcd(z_prim(m1w[1])).degree() == 0
            and qb.gcd(z_prim(m1b[1])).degree() == 0, "qW/qB at x=inf")
    bad_y = q01 * lin_y(p_g2l[1]) * lin_y(p_g1l[1])
    for px, py in pts8.values():
        bad_y = bad_y * lin_y(py)
    require((qw * qb).gcd(bad_y).degree() == 0, "qW/qB meets D_0 or L_A")
    # M2B^+ . E_0 = 8: xb_s(1) + yb_s(1) + xa_s(1) + yb_t(1) + p_G2L(2) + E01_1(1) + E01_2(1)
    for nm in ("xb_s", "yb_s", "xa_s", "yb_t"):
        require(bv_ord_on_smooth_curve(A0, M2N, *pts8[nm], Q0, Q1) == 1, f"M2N@{nm}")
    require(bv_ord_on_smooth_curve(A0, M2N, *p_g2l, Q0, Q1) == 2, "M2N@p_G2L")
    for ex, ey in e01_pts:
        require(bv_ord_on_smooth_curve(A0, M2N, ex, ey, z01, o01) == 1, "M2N@E01")
    # Note: since sums of multiplicities equal 4, 4, 4, 8 (full Bezout numbers!),
    # NO other intersection points with E_0 exist (in particular, M1W^+, M1B^+, M2B^+
    # are all disjoint from xa_t, ya_s, ya_t, and M1W^+, M1B^+ miss E01 and p_G1L!).

    # 5. Exact orders of the 4 explicit residue functions on M2B^+ at
    #    xa_s, p_G2L, E01_1, E01_2:
    #    (i) f_x = (x-xa)/(x-xbp), (ii) f_y = (y-ya)/(y-ybp),
    #    (iii) b_0 / M_1 = (m2L * G2) / M1N,
    #    (iv) H_2B = <lbp|x0|ta] * tr_+(p3, y1, y2, q5) / (M1 * tr_+(p2, x1, x2, pa))
    #    Note x0L = -sA * l t^T, y1N = x1N + LA*G2*pB, so clearing (LA*G2)^2:
    #      H_2B = (G2 * <lbp|l t^T|ta] * tr_+(p3, y1N, y2N, q5))
    #             / (M1N * tr_+(p2, x1N, x2N, pa))  (up to nonzero const -sA).
    def h2b_nd(x, y):
        LAv, G2v, muN, M1Nv, _, _, _, _, _, x1N, y2N = raw(x, y)
        x2N = outer(muN, t4)
        y1N = madd(x1N, mscale(LAv * G2v, pB))
        fac = lpt(lbp, outer((Q1, x), (Q1, y)), ta)
        num = G2v * fac * trp(p3, y1N, y2N, q5)
        den = M1Nv * trp(p2, x1N, x2N, pa)
        return num, den

    # Note: y1N, y2N have bideg (2,2), so num and den have bideg <= (6,6);
    # even simpler, use adj(x1) x2 = -adj(x1) a0 (bideg (3,3)) -> bideg (5,5)!
    def h2b_nd_low(x, y):
        LAv, G2v, _, M1Nv, _, _, _, a0L, b0L, x1N, _ = raw(x, y)
        y1N = madd(x1N, mscale(LAv * G2v, pB))
        fac = lpt(lbp, outer((Q1, x), (Q1, y)), ta)
        # tr_+(p3, y1, y2, q5) = -tr_+(p3, y1, b0, q5) since y1+y2=-b0, y1^2=0
        # tr_+(p2, x1, x2, pa) = -tr_+(p2, x1, a0, pa) since x1+x2=-a0, x1^2=0
        num = G2v * fac * trp(p3, y1N, b0L, q5)
        den = M1Nv * trp(p2, x1N, a0L, pa)
        return num, den

    # Cross-check h2b_nd and h2b_nd_low agree at (-3, 7)
    n1, d1 = h2b_nd(fmpq(-3), fmpq(7))
    n2, d2 = h2b_nd_low(fmpq(-3), fmpq(7))
    require(n1 * d2 == n2 * d1 and d1 != Q0 and d2 != Q0, "h2b_nd_low mismatch")
    H2n = bv_from_fn(lambda x, y: h2b_nd_low(x, y)[0], 5, 5)
    H2d = bv_from_fn(lambda x, y: h2b_nd_low(x, y)[1], 5, 5)
    b0m1_n = bv_mul(m2L, G2)
    fx_n = [fmpq_poly([-xa]), fmpq_poly([Q1])]
    fx_d = [fmpq_poly([-xbp]), fmpq_poly([Q1])]
    fy_n = [fmpq_poly([-ya, Q1])]
    fy_d = [fmpq_poly([-ybp, Q1])]

    def rat_ord(C, N, D, pt_xy, z0, o1):
        return (bv_ord_on_smooth_curve(C, N, pt_xy[0], pt_xy[1], z0, o1, 6)
                - bv_ord_on_smooth_curve(C, D, pt_xy[0], pt_xy[1], z0, o1, 6))

    # Certify exact individual factor orders (upper bounds matching the
    # algebraic lower bounds in proof.md, so upper semicontinuity pins every
    # order generically): (G2, m2L, m1w, m1b, fac, T3, T2, fx_n, fx_d, fy_n, fy_d).
    T3_bv = bv_from_fn(
        lambda x, y: (lambda r: trp(p3, madd(r[9], mscale(r[0] * r[1], pB)), r[8], q5))(raw(x, y)),
        3, 3)
    T2_bv = bv_from_fn(lambda x, y: (lambda r: trp(p2, r[9], r[7], pa))(raw(x, y)), 3, 3)
    fac_bv = bv_from_fn(lambda x, y: lpt(lbp, outer((Q1, x), (Q1, y)), ta), 1, 1)
    flist = [G2, m2L, m1w, m1b, fac_bv, T3_bv, T2_bv, fx_n, fx_d, fy_n, fy_d]
    for nm, pt_xy, z0, o1, exp_o in [
        ("xa_s", pts8["xa_s"], Q0, Q1, [1, 0, 1, 0, 0, 1, 1, 1, 0, 0, 0]),
        ("p_G2L", p_g2l, Q0, Q1, [2, 0, 1, 1, 0, 2, 2, 0, 0, 0, 0]),
        ("E01_1", e01_pts[0], z01, o01, [0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0]),
        ("E01_2", e01_pts[1], z01, o01, [0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0]),
    ]:
        got = [bv_ord_on_smooth_curve(M2N, F, pt_xy[0], pt_xy[1], z0, o1, 6)
               for F in flist]
        require(got == exp_o, f"M2B^+ factor orders at {nm}: {got} != {exp_o}")

    # At xa_s on M2B^+: expect (1, 0, 0, 0)
    require(rat_ord(M2N, fx_n, fx_d, pts8["xa_s"], Q0, Q1) == 1, "M2B fx@xa_s")
    require(rat_ord(M2N, fy_n, fy_d, pts8["xa_s"], Q0, Q1) == 0, "M2B fy@xa_s")
    require(rat_ord(M2N, b0m1_n, M1N, pts8["xa_s"], Q0, Q1) == 0, "M2B b0/M1@xa_s")
    require(rat_ord(M2N, H2n, H2d, pts8["xa_s"], Q0, Q1) == 0, "M2B H2B@xa_s")
    # At p_G2L and E01_1, E01_2 on M2B^+: ALL FOUR must have order 0!
    for pt_xy, z0, o1 in [(p_g2l, Q0, Q1)] + [(p, z01, o01) for p in e01_pts]:
        require(rat_ord(M2N, fx_n, fx_d, pt_xy, z0, o1) == 0, "M2B fx@inf")
        require(rat_ord(M2N, fy_n, fy_d, pt_xy, z0, o1) == 0, "M2B fy@inf")
        require(rat_ord(M2N, b0m1_n, M1N, pt_xy, z0, o1) == 0, "M2B b0/M1@inf")
        require(rat_ord(M2N, H2n, H2d, pt_xy, z0, o1) == 0, "M2B H2B@inf")

    return _check_5_part_b(L, T, ps, q5, pts8, p_g2l, xa, ya, xbp, ybp, lbp, tbp,
                           c_mu, c_m1)


def _check_5_part_b(L, T, ps, q5, pts8, p_g2l, xa, ya, xbp, ybp, lbp, tbp,
                    c_mu, c_m1):
    p0, p1, p2, p3, p4, pa, pb = ps
    pA, pB = madd(p0, p1), madd(p2, p3)
    sA, sB = mdet(pA), mdet(pB)
    l2, l3, l4, la, lb = L[2], L[3], L[4], L[5], L[6]
    t2, t3, t4, ta, tb = T[2], T[3], T[4], T[5], T[6]
    v2A = pt(pA, t4)

    # 6. Exact P^1_u parametrizations of M1W^+ and M1B^+ (using fmpq_poly in u!)
    u = fmpq_poly([Q0, Q1])
    one = fmpq_poly([Q1])
    zp = lambda c: fmpq_poly([c])

    def check_m1_branch(isB):
        # x1 = -sB * n1 / LB; n1 = l2*(1,u)^T (M1W^+) or (1,u)*t2^T (M1B^+)
        n1 = outer((one, u), t2) if isB else outer(l2, (one, u))
        LB = mdot2(n1, pB)  # deg 1
        x1L = mscale(-sB, n1)
        b1L = msub(x1L, mscale(LB, pa))  # LB * (x1 - pa), deg 1
        v1L = pt(b1L, t4)
        r1L = mdot2(n1, pa) * (-sB)  # LB * (-(x1-pa)^2) = -sB * 2 n1.pa
        r2L = LB * sA - mdot2(b1L, pA)
        G02 = ab(v2A, v1L)  # deg 1
        D = LB * G02  # deg 2
        # muN = D * mu (deg 2), x2N = D * x2, y2N = D * y2, x0N = D * x0, y1N = D * y1
        muN = (LB * r1L * v2A[0] - r2L * v1L[0], LB * r1L * v2A[1] - r2L * v1L[1])
        x2N = outer(muN, t4)
        y2N = madd(x2N, mscale(D, p4))
        x0N = msub(mscale(-G02, b1L), x2N)
        y1N = madd(mscale(G02, x1L), mscale(D, pB))
        # Sanity check 6-cut identities as exact polynomials in u
        require(mdet(x0N) == fmpq_poly([]), f"M1({isB}): x0^2 != 0")
        require(mdet(madd(x0N, mscale(D, pA))) == fmpq_poly([]), f"M1({isB}): y0^2 != 0")
        # Also verify the (1,1) equation m1w/m1b holds identically!
        a0N = msub(x0N, mscale(D, pa))
        b0N = madd(x0N, mscale(D, madd(pA, pb)))
        if not isB:
            require(lpt(l2, a0N, t4) == fmpq_poly([]), "M1W^+ != <l2|a0|t4]=0")
        else:
            require(lpt(l3, b0N, t4) == fmpq_poly([]), "M1B^+ != <l3|b0|t4]=0")

        # Identify the 4 points of M1^+ cap E_0 in u:
        # (a) u_g: root of G02 (maps to p_G2L)
        require(G02.degree() == 1 and LB.degree() == 1, f"M1({isB}): deg(G02/LB)")
        u_g = -G02[0] / G02[1]
        u_l = -LB[0] / LB[1]
        require(u_g != u_l, f"M1({isB}): u_g == u_l")
        # Check x0N(u_g) is nonzero and proportional to (1, p_g2l[0]) (1, p_g2l[1])^T
        x0g = tuple(c(u_g) for c in x0N)
        lg, tg = factor_null(x0g)
        require((lg[1] / lg[0], tg[1] / tg[0]) == p_g2l, f"M1({isB}): u_g != p_G2L")
        # (b) u_s: for M1W^+, u = y_4 (maps to xa_s); for M1B^+, check x0 maps to yb_t
        if not isB:
            u_s = t4[1] / t4[0]
            x0s = tuple(c(u_s) for c in x0N)
            ls, ts = factor_null(x0s)
            require((ls[1] / ls[0], ts[1] / ts[0]) == pts8["xa_s"], "M1W: u_s != xa_s")
        else:
            # On M1B^+, yb_t is where y1 has t_{y1} prop t_4, i.e. <r|y1|t4] = 0
            # Since y1 = x1 + pB = l3 * ty1^T, solve <l2|y1L|t4] = 0
            y1L = madd(x1L, mscale(LB, pB))
            ps_pol = lpt(l2, y1L, t4)
            require(ps_pol.degree() == 1, "M1B: ps_pol deg")
            u_s = -ps_pol[0] / ps_pol[1]
            x0s = tuple(c(u_s) for c in x0N)
            ls, ts = factor_null(x0s)
            require((ls[1] / ls[0], ts[1] / ts[0]) == pts8["yb_t"], "M1B: u_s != yb_t")
        # (c) q0, q1: roots of pE0 = <muN, l4> (deg 2, squarefree, distinct from u_g, u_l, u_s)
        pE0 = ab(muN, l4)
        require(pE0.degree() == 2 and is_squarefree_z(z_prim(pE0)), f"M1({isB}): pE0")
        require(pE0(u_g) != Q0 and pE0(u_l) != Q0 and pE0(u_s) != Q0,
                f"M1({isB}): pE0 meets u_g/u_l/u_s")
        require(u_s != u_g and u_s != u_l, f"M1({isB}): u_s meets u_g/u_l")
        # Also verify u -> (x, y) is an isomorphism P^1 -> M1^+ (deg 1 in x and y):
        # x0N = (l_x(u)) * (t_x(u))^T; check <la|x0N|ta] and <lbp|x0N|ta]
        ref_t = (Q1, fmpq(13))
        ref_l = (Q1, fmpq(17))
        fxn = lpt(la, x0N, ref_t); fxd = lpt(lbp, x0N, ref_t)
        gfx = fxn.gcd(fxd)
        fxn_r, fxd_r = fxn // gfx, fxd // gfx
        require(max(fxn_r.degree(), fxd_r.degree()) == 1, f"M1({isB}): x(u) not deg 1")
        fyn = lpt(ref_l, x0N, ta); fyd = lpt(ref_l, x0N, tbp)
        gfy = fyn.gcd(fyd)
        fyn_r, fyd_r = fyn // gfy, fyd // gfy
        require(max(fyn_r.degree(), fyd_r.degree()) == 1, f"M1({isB}): y(u) not deg 1")

        # Scaled functions (all exact polynomials in u):
        # b0N_sq = D * b0^2 = D * 2(x0 + pA).pb
        b0sqN = mdot2(madd(x0N, mscale(D, pA)), pb)
        # a0sqN = D * a0^2 = -2 x0N . pa
        a0sqN = -mdot2(x0N, pa)
        # M2_1N = D * (-2 y2 . q5)
        M21N = -mdot2(y2N, q5)
        # H_1 = g0B^2 * (M0 / M2_1) / h_Z, using y1 = y1L / LB (no G02 pole!):
        #   <lbp|x0|ta] = facN / D, <l4|x2|t] = <l4|x2N|t] / D,
        #   tr_+(q, y1, y2, q5) = tr_+(q, y1L, y2N, q5) / (LB * D),
        #   a0^2 * M2_1^2 = a0sqN * M21N^2 / D^3  -> multiply den by LB (not D!).
        facN = lpt(lbp, x0N, ta)
        y1L_m = madd(x1L, mscale(LB, pB))
        if not isB:
            tx1 = (one, u)
            Hn = facN * lpt(l4, x2N, tx1) * trp(pb, y1L_m, y2N, q5)
            Hd = LB * a0sqN * sb(t2, tx1) * M21N * M21N
        else:
            Hn = facN * lpt(l4, x2N, t2) * trp(p3, y1L_m, y2N, q5)
            Hd = LB * a0sqN * M21N * M21N

        def rord(pn, pd, r):
            return poly_ord_at(pn, r) - poly_ord_at(pd, r)

        def rord_poly(pn, pd, q):
            # Verify q (squarefree deg 2) divides reduced pn/pd uniformly to order k
            g = pn.gcd(pd)
            rn, rd = z_prim(pn // g), z_prim(pd // g)
            zq = z_prim(q)
            if rn % zq == fmpz_poly([]):
                require((rn // zq).gcd(zq).degree() == 0 and rd.gcd(zq).degree() == 0,
                        "non-uniform order +1 at q")
                return 1
            require(rn.gcd(zq).degree() == 0 and rd.gcd(zq).degree() == 0,
                    "nonzero order at q")
            return 0

        # At u_g (p_G2L): ALL FOUR numerators AND denominators are nonzero
        # (pure Zariski-open nonvanishing, so ord = 0 generically!).
        for nm, (pn, pd) in [("fx", (fxn_r, fxd_r)), ("fy", (fyn_r, fyd_r)),
                             ("b0/M2", (b0sqN, M21N)), ("H1", (Hn, Hd))]:
            require(pn(u_g) != Q0 and pd(u_g) != Q0, f"M1({isB}) {nm} 0/0 at p_G2L")
            # Also check u_l (L_+, not on E_0) is 0 as a sanity check!
            require(rord(pn, pd, u_l) == 0, f"M1({isB}) {nm}@L_+ != 0")
        # At q0, q1 (pE0): verify unreduced numerators/denominators are coprime
        # to pE0 (except Hn = pE0 * (coprime to pE0)), so orders hold generically!
        zpE0 = z_prim(pE0)
        for pn, pd in [(fxn_r, fxd_r), (fyn_r, fyd_r), (b0sqN, M21N)]:
            require(z_prim(pn).gcd(zpE0).degree() == 0
                    and z_prim(pd).gcd(zpE0).degree() == 0, f"M1({isB}) 0/0 at q")
        require(z_prim(Hn) % zpE0 == fmpz_poly([])
                and (z_prim(Hn) // zpE0).gcd(zpE0).degree() == 0
                and z_prim(Hd).gcd(zpE0).degree() == 0, f"M1({isB}) H1@q unreduced")
        # At q0, q1 (pE0): fx, fy, b0/M2 have order 0; H1 has order +1
        # (since H1 has -Z, and ord_{q}(Z) = -1, so ord_{q}(H1) = +1,
        #  giving Res_q(Res_{E_0}) = -ord_q(H1) = -1 = alpha_Z!)
        require(rord_poly(fxn_r, fxd_r, pE0) == 0, f"M1({isB}) fx@q")
        require(rord_poly(fyn_r, fyd_r, pE0) == 0, f"M1({isB}) fy@q")
        require(rord_poly(b0sqN, M21N, pE0) == 0, f"M1({isB}) b0/M2@q")
        require(rord_poly(Hn, Hd, pE0) == 1, f"M1({isB}) H1@q != 1")
        # At u_s: for M1W^+ (xa_s), expect fx:+1, fy:0, b0/M2:0, H1:0;
        #         for M1B^+ (yb_t), expect fx:0, fy:-1, b0/M2:+1, H1:0!
        if not isB:
            require([poly_ord_at(fxn_r, u_s), poly_ord_at(fxd_r, u_s),
                     poly_ord_at(fyn_r, u_s), poly_ord_at(fyd_r, u_s),
                     poly_ord_at(b0sqN, u_s), poly_ord_at(M21N, u_s),
                     poly_ord_at(Hn, u_s), poly_ord_at(Hd, u_s)]
                    == [1, 0, 0, 0, 0, 0, 1, 1],
                    "M1W^+ unreduced orders at xa_s mismatch")
        else:
            require([rord(fxn_r, fxd_r, u_s), rord(fyn_r, fyd_r, u_s),
                     rord(b0sqN, M21N, u_s), rord(Hn, Hd, u_s)] == [0, -1, 1, 0],
                    "M1B^+ orders at yb_t mismatch")

    check_m1_branch(False)
    check_m1_branch(True)

    # 7. Exact eps = 0 limits of ALL poles on a_WW (x = xa, param y) and
    #    a_BW,0 (y = ya, param x).
    # (a) On a_WW: x0 = -sA la (1,y)^T / LA(y), x1 = la mu1^T, x2 = la mu2^T.
    #     At eps = 0, Q1 = pB, Q2 = p4 (s2 = 0):
    #     <la|pB|mu1] = -sB, <la|p4|mu2] = 0 => mu2 = c * t4!
    #     For M2B (1 pt): [mu2, t4] = 0 for eps != 0 means <la|p4 + eps q5|mu2] = -eps s45,
    #     i.e. at eps = 0, <la|q5|mu2] = -s45, i.e. -2 (x2 + p4) . q5 = 0!
    y = u
    LA_a = lpt(la, pA, (one, y))
    mu0L = (-sA * one, -sA * y)
    rhoL = (LA_a * ta[0] - mu0L[0], LA_a * ta[1] - mu0L[1])
    # mu1L + mu2L = rhoL; <la|pB|mu1L] = -sB*LA_a; <la|p4|mu2L] = 0
    a11, a12 = lpt(la, pB, (Q1, Q0)), lpt(la, pB, (Q0, Q1))
    a21, a22 = lpt(la, p4, (Q1, Q0)), lpt(la, p4, (Q0, Q1))
    dt_a = a11 * a22 - a12 * a21
    require(dt_a != Q0, "aWW det=0")
    r1 = LA_a * sB + lpt(la, pB, rhoL)  # <la|pB|mu2L]
    mu2L = (r1 * a22 / dt_a, -r1 * a21 / dt_a)
    mu1L = (rhoL[0] - mu2L[0], rhoL[1] - mu2L[1])
    require(mdet(madd(outer(la, mu1L), mscale(LA_a, pB))) == fmpq_poly([]),
            "aWW: y1^2 != 0")
    require(mdet(madd(outer(la, mu2L), mscale(LA_a, p4))) == fmpq_poly([]),
            "aWW: y2^2 != 0")
    require(madd(madd(outer(la, mu0L), outer(la, mu1L)), outer(la, mu2L))
            == mscale(LA_a, pa), "aWW: mom cons")
    p_m1b_a = sb(mu1L, t2)  # deg 1 (M1B cap aWW, 1 pt)
    p_m2b_a = -mdot2(madd(outer(la, mu2L), mscale(LA_a, p4)), q5)  # deg 1 (M2B cap aWW)
    require(p_m1b_a.degree() == 1 and p_m2b_a.degree() == 1, "aWW pole deg != 1")
    y_xas, y_xat = pts8["xa_s"][1], pts8["xa_t"][1]
    for y0 in (y_xas, y_xat):
        require(y0 != ya and y0 != ybp, "aWW: aBW/bWW hits xa_s/t")
        require(p_m1b_a(y0) != Q0 and p_m2b_a(y0) != Q0, "aWW: M1B/M2B hits xa_s/t")

    # (b) On a_BW,0: x0 = -sA (1,x) ta^T / LA(x), m = LA * mu_a = -sA (1,x) - LA * la.
    #     For general eps, Q1e = pB - eps q5, Q2e = p4 + eps q5 (s2e = eps * s45):
    #     <m|Q1e|nu2] = s1e*LA - <m|Q1e|ta], <m|Q2e|nu2] = -s2e*LA.
    #     At eps = 0:
    #       M1W (1 pt): <m, l2> = 0.
    #       M2W (1 pt): <m, l4> = 0.
    #       M1B (2 pts): [det * nu1, t2] = 0 (deg 2 in x!).
    #       M2B (2 pts): [det * nu2, t4] / eps = 0!
    #         Compute exact [det_e * nu2_e, t4] as a polynomial in eps (vanishes at eps=0,
    #         so take its eps^1 coefficient, which has deg 2 in x!).
    x = u
    LA_b = lpt((one, x), pA, ta)
    m = (zp(-sA) - LA_b * la[0], x * (-sA) - LA_b * la[1])
    p_m1w_b = ab(m, l2)
    p_m2w_b = ab(m, l4)

    def abw_eps(eps):
        Q1e = msub(pB, mscale(eps, q5))
        Q2e = madd(p4, mscale(eps, q5))
        s1e, s2e = mdet(Q1e), mdet(Q2e)
        b11, b12 = lpt(m, Q1e, (Q1, Q0)), lpt(m, Q1e, (Q0, Q1))
        b21, b22 = lpt(m, Q2e, (Q1, Q0)), lpt(m, Q2e, (Q0, Q1))
        dt = b11 * b22 - b12 * b21
        rr1 = LA_b * s1e - lpt(m, Q1e, ta)
        rr2 = LA_b * (-s2e)
        nu2N = (rr1 * b22 - rr2 * b12, b11 * rr2 - b21 * rr1)
        nu1N = (dt * (-ta[0]) - nu2N[0], dt * (-ta[1]) - nu2N[1])
        sc = LA_b * dt
        require(mdet(madd(outer(m, nu1N), mscale(sc, Q1e))) == fmpq_poly([]),
                "aBW: y1^2 != 0")
        require(mdet(madd(outer(m, nu2N), mscale(sc, Q2e))) == fmpq_poly([]),
                "aBW: y2^2 != 0")
        require(madd(outer(m, nu1N), outer(m, nu2N))
                == mscale(-dt, outer(m, ta)), "aBW: mom cons")
        return nu1N, nu2N

    nu1_0, nu2_0 = abw_eps(Q0)
    p_m1b_b = sb(nu1_0, t2)
    require(sb(nu2_0, t4) == fmpq_poly([]), "aBW: [nu2, t4] not O(eps)")
    # [nu2N(eps), t4] has degree <= 2 in eps; extract eps^1 coeff via eps = 1, -1
    _, nu2_p = abw_eps(Q1)
    _, nu2_m = abw_eps(fmpq(-1))
    _, nu2_2 = abw_eps(Q2)
    sp, sm_p, s2p = sb(nu2_p, t4), sb(nu2_m, t4), sb(nu2_2, t4)
    p_m2b_b = (sp - sm_p) * fmpq(1, 2)
    c2_chk = (sp + sm_p) * fmpq(1, 2)
    require(p_m2b_b * Q2 + c2_chk * fmpq(4) == s2p, "aBW: [nu2,t4] deg > 2 in eps")

    x_yas, x_yat = pts8["ya_s"][0], pts8["ya_t"][0]
    require(p_m1w_b.degree() == 1 and p_m2w_b.degree() == 1, "aBW: M1W/M2W deg")
    require(p_m1b_b.degree() == 2 and p_m2b_b.degree() == 2, "aBW: M1B/M2B deg")
    for x0 in (x_yas, x_yat):
        require(x0 != xa and x0 != xbp, "aBW: aWW/bBW hits ya_s/t")
        require(p_m1w_b(x0) != Q0, "aBW: M1W hits ya_s/t")
        require(p_m2b_b(x0) != Q0, "aBW: M2B hits ya_s/t")
    require(poly_ord_at(p_m2w_b, x_yas) == 1 and p_m2w_b(x_yat) != Q0, "aBW: M2W@ya")
    require(poly_ord_at(p_m1b_b, x_yas) == 1 and p_m1b_b(x_yat) != Q0, "aBW: M1B@ya")

    print(f"[Check 5] PASS: p5->0 S_+/S_- smooth (E_0, M2B^+, M2W^-, M1W/B^+-); "
          f"mu4/A0={c_mu}, M1N/(m1w*m1b*[23])={c_m1 / sb(t2, t3)}; "
          f"all Bezout counts (4,4,4,8), M2B^+/M1W^+/M1B^+ orders, and "
          f"aWW/aBW pole limits verified")


# ---------------------------------------------------------------------------
# Check 6: E_0 degeneration at s_B = 0 (exact Quad + Dual dlog Jacobian)
# ---------------------------------------------------------------------------

def check_6_e0_degeneration():
    par = [fmpq(x) for x in P6_PAR]

    def eval_kin(vals, zero):
        L = [(vals[0] * 0 + 1, vals[i]) for i in range(6)]
        T0 = [(vals[0] * 0 + 1, vals[6]), (vals[0] * 0 + 1, vals[7]),
              (vals[10], vals[8]), (vals[11], vals[9])]
        T = solve_last_two_t(L, T0, zero)
        ps = [outer(L[i], T[i]) for i in range(6)]
        return L, T, ps

    def km_fn(r, pA, pB, pC, pa, pb):
        e0 = mscale(r, pC)
        m4 = mdet(msub(pa, e0))
        m2 = mdet(madd(madd(e0, pC), pb))
        s = mdet(msub(madd(pB, pa), e0))
        t = mdet(msub(madd(pA, pa), e0))
        return s * t - m2 * m4, m2 * m4

    # First compute disc(K) over Q at p_6* and check all non-degeneracy conditions
    L0, T0, ps0 = eval_kin(par, Q0)
    pA0, pB0, pC0, pa0, pb0 = madd(ps0[0], ps0[1]), ps0[2], ps0[3], ps0[4], ps0[5]
    sA0 = mdet(pA0)
    require(sA0 != Q0 and mdot2(pC0, pa0) != Q0 and mdot2(pC0, pb0) != Q0,
            "p6*: zero invariant")
    for i in range(6):
        for j in range(i + 1, 6):
            require(ab(L0[i], L0[j]) != Q0 and sb(T0[i], T0[j]) != Q0, f"p6*: col {(i,j)}")
    k0, _ = km_fn(Q0, pA0, pB0, pC0, pa0, pb0)
    k1, _ = km_fn(Q1, pA0, pB0, pC0, pa0, pb0)
    k2, _ = km_fn(Q2, pA0, pB0, pC0, pa0, pb0)
    km1, _ = km_fn(fmpq(-1), pA0, pB0, pC0, pa0, pb0)
    c0 = k0; c2 = (k2 - Q2 * k1 + k0) / Q2; c1 = k1 - k0 - c2
    require(c2 - c1 + c0 == km1, "K(r) not quadratic")
    require(c2 != Q0 and k0 != Q0 and km1 != Q0, "p6*: K(0), K(-1), or c2 = 0")
    disc0 = c1 * c1 - fmpq(4) * c2 * c0
    require(disc0 != Q0, "p6*: disc(K) = 0")
    ok, sd0 = q_is_square(disc0)
    if ok:
        lift = lambda x: x
        sq_base = sd0
        zF, oF = Q0, Q1
    else:
        lift = lambda x: Quad(x, Q0, disc0)
        sq_base = Quad(Q0, Q1, disc0)
        zF, oF = Quad(Q0, Q0, disc0), Quad(Q1, Q0, disc0)

    def eval_dual(idx):
        dp = [Dual(lift(par[i]), oF if i == idx else zF) for i in range(12)]
        zD = Dual(zF, zF)
        oD = Dual(oF, zF)
        L, T, ps = eval_kin(dp, zD)
        pA, pB, pC, pa, pb = madd(ps[0], ps[1]), ps[2], ps[3], ps[4], ps[5]
        sA = mdet(pA)
        la, ta, lb, tb = L[4], T[4], L[5], T[5]
        lB, tB = L[2], T[2]
        kk0, _ = km_fn(zD, pA, pB, pC, pa, pb)
        kk1, _ = km_fn(oD, pA, pB, pC, pa, pb)
        kk2, _ = km_fn(Dual(lift(Q2), zF), pA, pB, pC, pa, pb)
        cc0 = kk0; cc2 = (kk2 - kk1 * Q2 + kk0) / Q2; cc1 = kk1 - kk0 - cc2
        dd = cc1 * cc1 - cc2 * cc0 * fmpq(4)
        sd = Dual(sq_base, dd.dv / (sq_base * Q2))
        r1 = (-cc1 + sd) / (cc2 * Q2)
        r2 = (-cc1 - sd) / (cc2 * Q2)
        _, B1 = km_fn(r1, pA, pB, pC, pa, pb)
        _, B2 = km_fn(r2, pA, pB, pC, pa, pb)
        require(B1.v != zF and B2.v != zF, "p6*: B(r_j) = 0")
        # Check B1/B2 == r1*(r1+1) / (r2*(r2+1))
        br = B1 / B2
        rr = (r1 * (r1 + oD)) / (r2 * (r2 + oD))
        require(br.v == rr.v and br.dv == rr.dv, "B1/B2 != r1(r1+1)/r2(r2+1)")

        xa = la[1] / la[0]; ya = ta[1] / ta[0]
        lbp, tbp = pt(pA, tb), lp(lb, pA)
        xbp = lbp[1] / lbp[0]; ybp = tbp[1] / tbp[0]

        def st(x, y):
            l, t = (oD, x), (oD, y)
            LA = lpt(l, pA, t)
            sL = mdet(madd(pC, pa)) * LA + sA * lpt(l, madd(pC, pa), t)
            tL = mdet(madd(pB, pa)) * LA + sA * lpt(l, madd(pB, pa), t)
            return sL, tL, LA

        def sy(x, i):
            v0, v1 = st(x, zD)[i], st(x, oD)[i]
            return -v0 / (v1 - v0)

        def sx(y, i):
            v0, v1 = st(zD, y)[i], st(oD, y)[i]
            return -v0 / (v1 - v0)

        pts = [(xa, sy(xa, 0)), (xa, sy(xa, 1)), (xbp, sy(xbp, 0)), (xbp, sy(xbp, 1)),
               (sx(ya, 0), ya), (sx(ya, 1), ya), (sx(ybp, 0), ybp), (sx(ybp, 1), ybp)]
        dlogs, crs, isBBs, rs = [], [], [], []
        for x, y in pts:
            _, _, LA = st(x, y)
            require(LA.v != zF, "p6*: LA=0 at pt")
            x0 = mscale(-sA / LA, outer((oD, x), (oD, y)))
            w = msub(pa, x0)
            if mdot2(w, pC).v != zF:
                r = mdet(w) / mdot2(w, pC)
            else:
                wp = madd(w, pB)
                require(mdot2(wp, pC).v != zF, "p6*: r at inf")
                r = mdet(wp) / mdot2(wp, pC)
            x1 = msub(w, mscale(r, pC))
            x1sq = mdet(x1); y1sq = mdet(madd(x1, pB))
            require(x1sq.v == zF and x1sq.dv == zF
                    and y1sq.v == zF and y1sq.dv == zF, "p6*: x1 cut")
            require(r.v != r1.v and r.v != r2.v, "p6*: pt hits node r1/r2")
            isBB = (lpt((oD, zD), x1, tB).v == zF and lpt((zD, oD), x1, tB).v == zF)
            isBW = (lpt(lB, x1, (oD, zD)).v == zF and lpt(lB, x1, (zD, oD)).v == zF)
            require(isBB != isBW, "p6*: ambiguous B sheet")
            q = (r - r1) / (r - r2)
            cr = q if isBB else (oD / q)
            crs.append(cr.v)
            dlogs.append(cr.dlog())
            isBBs.append(isBB)
            rs.append(r.v)
        return dlogs, br.dlog(), crs, br.v, isBBs, rs

    _, _, crs0, br0, isBBs, rs0 = eval_dual(0)
    # Check r = 0 at xa_t, ya_t (opposite sheets) and r = -1 at xb_s, yb_s (opposite sheets)
    require(rs0[1] == zF and rs0[5] == zF and isBBs[1] != isBBs[5], "r=0 pair")
    require(rs0[2] == -oF and rs0[6] == -oF and isBBs[2] != isBBs[6], "r=-1 pair")
    # Verify exact sign of (B1/B2)^{deg_+/2} on div(w+K) = Q_0^- + Q_{-1}^- - 2 inf_+
    i0m = 1 if not isBBs[1] else 5
    im1m = 2 if not isBBs[2] else 6
    require(crs0[i0m] * crs0[im1m] * br0 == oF, "div(w+K) sign check failed")

    R3 = [
        [-1, -1, 1, 1, 0, 0, 0, 0],
        [0, 0, 0, 0, -1, -1, 1, 1],
        [0, -1, 1, 0, 0, -1, 1, 0],
    ]
    for rv in R3:
        dp_s = sum(rv[i] for i in range(8) if isBBs[i])
        require(dp_s == 0 and sum(rv) == 0, "R3 deg_+/deg != 0")
        pr = oF
        for i in range(8):
            if rv[i] == 1: pr = pr * crs0[i]
            elif rv[i] == -1: pr = pr / crs0[i]
        require(pr == oF, "R3 prod_cr != 1")

    rows_F = []
    for idx in range(12):
        dl, db, _, _, _, _ = eval_dual(idx)
        rows_F.append([dl[i] * Q2 - (db if isBBs[i] else zF) for i in range(8)])
    rows_F.append([oF] * 8)
    # Check R1, R2, R3 lie in kernel of rows_F
    for rv in R3:
        for row in rows_F:
            s = sum((row[i] * fmpq(rv[i]) for i in range(8)), zF)
            require(s == zF, "R3 not in dlog Jacobian kernel")
    rk = rank_generic(rows_F, zF)
    require(rk == 5, f"expected E_0 dlog Jacobian rank 5, got {rk}")
    # Also check R3 has rank 3
    require(fmpz_mat(3, 8, [x for r in R3 for x in r]).rank() == 3, "R3 rank != 3")

    print(f"[Check 6] PASS: E_0 (s_B=0) disc(P_0)={disc0}, dlog Jacobian rank={rk}/8, "
          f"nullspace=span(R1,R2,R3), div(w+P) sign & all 8 smooth pts verified")


# ---------------------------------------------------------------------------
# Check 7: U(N_c) trace expansion, BCFW rung, E_{i,i+1}, S_k, and SU(2)
# ---------------------------------------------------------------------------

def canon_cyc(t):
    t = list(t)
    m = min(range(len(t)), key=lambda i: t[i:] + t[:i])
    return tuple(t[m:] + t[:m])


def trace_expand(verts, ext_set):
    edge_map = defaultdict(list)
    for vi, (a, b, c) in enumerate(verts):
        for pi, e in enumerate((a, b, c)):
            edge_map[e].append((vi, pi))
    mate = {}
    for e, hs in edge_map.items():
        if e in ext_set:
            require(len(hs) == 1, f"ext edge {e} mult != 1")
        else:
            require(len(hs) == 2, f"int edge {e} mult != 2")
            mate[hs[0]] = hs[1]
            mate[hs[1]] = hs[0]
    nv = len(verts)
    out = defaultdict(int)
    for mask in range(1 << nv):
        sgn = -1 if (mask.bit_count() & 1) else 1
        seen = [False] * (3 * nv)
        nc_pow = 0
        traces = []
        for start in range(3 * nv):
            if seen[start]:
                continue
            cyc = []
            cur = start
            while not seen[cur]:
                seen[cur] = True
                v, p = cur // 3, cur % 3
                step = -1 if ((mask >> v) & 1) else 1
                np_ = (p + step) % 3
                e = verts[v][np_]
                if e in ext_set:
                    cyc.append(e)
                    cur = 3 * v + np_
                else:
                    mv, mp = mate[(v, np_)]
                    cur = 3 * mv + mp
            if not cyc:
                nc_pow += 1
            else:
                traces.append(canon_cyc(cyc))
        out[(nc_pow, tuple(sorted(traces)))] += sgn
    return {k: v for k, v in out.items() if v != 0}


def hbB_verts(A_legs, B_legs, C_legs):
    verts = []
    def add_chain(pfx, legs):
        for i, leg in enumerate(legs):
            verts.append((f"{pfx}{i}", leg, f"{pfx}{i + 1}"))
        return f"{pfx}0", f"{pfx}{len(legs)}"
    a0, at = add_chain("a", A_legs)
    b0, bt = add_chain("b", B_legs)
    c0, ct = add_chain("c", C_legs)
    verts.append((a0, b0, c0))
    verts.append((at, ct, bt))
    return verts


def check_7_color_and_bcfw():
    # (a) Exact U(N_c) trace expansion for k = 2, 3 at L = 2 (and L = 3 with B0,B1 rung)
    l3_poly_k2 = None
    for k in (2, 3):
        c_legs = [f"C{i}" for i in range(k)]
        ext = set(["al", "A0", "A1", "be", "B0", "B1"] + c_legs)
        tgt_tr = tuple(sorted([canon_cyc(["al", "A0", "A1", "be", "B1", "B0"]),
                               canon_cyc(c_legs)]))
        cycs = {tuple(c_legs[s:] + c_legs[:s]) for s in range(k)}
        rcycs = {tuple(reversed(c)) for c in cycs}
        for pA_l in [("A0", "A1"), ("A1", "A0")]:
            for pB_l in [("B0", "B1"), ("B1", "B0")]:
                for pC_l in itertools.permutations(c_legs):
                    te = trace_expand(hbB_verts(["al"] + list(pA_l) + ["be"],
                                                list(pB_l), list(pC_l)), ext)
                    # Zero g=0 single traces (N_c^2, 1 trace)
                    require(all(not (nc == 2 and len(tr) == 1) for nc, tr in te),
                            "unexpected planar single trace at L=2")
                    exp = 0
                    if pA_l == ("A0", "A1") and pB_l == ("B0", "B1"):
                        if pC_l in cycs: exp += 1
                        if pC_l in rcycs: exp += (-1) ** k
                    require(te.get((1, tgt_tr), 0) == exp,
                            f"L=2 k={k} mismatch {pA_l} {pB_l} {pC_l}")
                    # L=2 has NO other N_c power for tgt_tr (since L-1-2g = 1-2g >= 0)
                    for (nc, tr), val in te.items():
                        if tr == tgt_tr:
                            require(nc == 1, f"L=2 unexpected N_c^{nc}")
        # L=3 with 1 BCFW rung on (B0, B1): check all (A, B, C) permutations
        a_list = [("A0", "A1"), ("A1", "A0")]
        for pA_l in a_list:
            for pB_l in [("B0", "B1"), ("B1", "B0")]:
                for pC_l in itertools.permutations(c_legs):
                    vs = hbB_verts(["al"] + list(pA_l) + ["be"],
                                   [x + "_in" for x in pB_l], list(pC_l))
                    vs.append(("B0", "rung", "B0_in"))
                    vs.append(("B1", "B1_in", "rung"))
                    te = trace_expand(vs, ext)
                    require(all(not (nc == 3 and len(tr) == 1) for nc, tr in te),
                            "unexpected planar single trace at L=3")
                    exp = 0
                    if pA_l == ("A0", "A1") and pB_l == ("B0", "B1"):
                        if pC_l in cycs: exp += 1
                        if pC_l in rcycs: exp += (-1) ** k
                    require(te.get((2, tgt_tr), 0) == exp,
                            f"L=3 k={k} mismatch {pA_l} {pB_l} {pC_l}")
                    for (nc, tr) in te:
                        if tr == tgt_tr:
                            require(nc in (0, 2), f"L=3 bad parity N_c^{nc}")
                    if k == 2 and pA_l == ("A0", "A1") and pB_l == ("B0", "B1") and pC_l == ("C0", "C1"):
                        l3_poly_k2 = {nc: te.get((nc, tgt_tr), 0) for nc in (0, 2)}

    # (b) Verify E_{i, i+1} separation on ALL multi-traces of L=2, k=2 (N_c = 8)
    ext8 = {"al", "A0", "A1", "be", "B0", "B1", "C0", "C1"}
    te8 = trace_expand(hbB_verts(["al", "A0", "A1", "be"], ["B0", "B1"], ["C0", "C1"]), ext8)
    edge_of = {"al": (0, 1), "A0": (1, 2), "A1": (2, 3), "be": (3, 4),
               "B1": (4, 5), "B0": (5, 0), "C0": (6, 7), "C1": (7, 6)}
    tgt8 = tuple(sorted([canon_cyc(["al", "A0", "A1", "be", "B1", "B0"]),
                         canon_cyc(["C0", "C1"])]))
    for (_, trs) in te8:
        val = 1
        for cyc in trs:
            for i in range(len(cyc)):
                if edge_of[cyc[i]][1] != edge_of[cyc[(i + 1) % len(cyc)]][0]:
                    val = 0
        require(val == (1 if trs == tgt8 else 0), "E_{i,i+1} separation failed")

    # (c) Verify S_k != 0 and exact factored formula for k = 2..6 over Q
    la, lb = (Q1, fmpq(101)), (Q1, fmpq(203))
    for k in range(2, 7):
        cs = [(Q1, fmpq(i + 1)) for i in range(k)]
        s_dir = Q0
        for sh in range(k):
            seq = cs[sh:] + cs[:sh]
            d1 = ab(la, seq[0]) * ab(seq[-1], lb)
            for i in range(k - 1): d1 *= ab(seq[i], seq[i + 1])
            rseq = list(reversed(seq))
            d2 = ab(la, rseq[0]) * ab(rseq[-1], lb)
            for i in range(k - 1): d2 *= ab(rseq[i], rseq[i + 1])
            s_dir += Q1 / d1 + fmpq((-1) ** k) / d2
        pc = Q1
        for i in range(k): pc *= ab(cs[i], cs[(i + 1) % k])
        s_fac = sum((ab(cs[(j - 1) % k], cs[j]) / (ab(la, cs[j]) * ab(cs[(j - 1) % k], lb))
                     - ab(cs[j], cs[(j + 1) % k]) / (ab(la, cs[j]) * ab(cs[(j + 1) % k], lb))
                     for j in range(k)), Q0) / pc
        require(s_dir == s_fac and s_dir != Q0, f"S_{k} check failed")

    # (d) Exact BCFW 3-cut Jacobian and s_{23} = <23>[23] at p_8*
    L8, T8, ps8 = make_kin_q(P8_L, P8_T)
    l2, t2, l3, t3 = L8[2], T8[2], L8[3], T8[3]
    s23 = mdet(madd(ps8[2], ps8[3]))
    require(s23 == ab(l2, l3) * sb(t2, t3), "s23 != <23>[23]")
    basis4 = [ps8[2], ps8[3], outer(l2, t3), outer(l3, t2)]
    j_bcfw = fmpq_mat(4, 4, [c for b in basis4 for c in b]).det()
    require(j_bcfw == s23 * s23, f"BCFW jac {j_bcfw} != s23^2")

    # (e) SU(2) full color-dressed Cut_{hbB}(P_1) != 0 at (2, 8), p_8*
    #     Choose external colors (al,A0,A1,be)=(0,0,0,0), (B0,B1)=(1,1), (C0,C1)=(2,2):
    #     all 8 perms of (A,B,C) share the same SU(2) color factor!
    def eps3(a, b, c):
        if (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)): return 1
        if (a, b, c) in ((0, 2, 1), (1, 0, 2), (2, 1, 0)): return -1
        return 0

    def su2_chain(legs):
        M = [[1 if i == j else 0 for j in range(3)] for i in range(3)]
        for a in legs:
            M = [[sum(M[i][k] * eps3(k, a, j) for k in range(3))
                  for j in range(3)] for i in range(3)]
        return M

    MA, MB, MC = su2_chain([0, 0, 0, 0]), su2_chain([1, 1]), su2_chain([2, 2])
    c_su2 = sum(
        eps3(i0, j0, k0) * eps3(i1, k1, j1) * MA[i0][i1] * MB[j0][j1] * MC[k0][k1]
        for i0, j0, k0, i1, j1, k1 in itertools.product(range(3), repeat=6)
    )
    require(c_su2 == -2, f"SU(2) color factor {c_su2} != -2")
    la8, lb8 = L8[6], L8[7]
    def pair_pt(i, j):
        return (Q1 / (ab(la8, L8[i]) * ab(L8[i], L8[j]) * ab(L8[j], lb8))
                + Q1 / (ab(la8, L8[j]) * ab(L8[j], L8[i]) * ab(L8[i], lb8)))
    kin_su2 = pair_pt(0, 1) * pair_pt(2, 3) * pair_pt(4, 5)
    require(kin_su2 == fmpq(1, 3628800), f"SU(2) kinematic sum {kin_su2}")

    print(f"[Check 7] PASS: U(N_c) L=2,3 k=2,3 exact (0 planar single traces, "
          f"L=3 k=2 poly={l3_poly_k2}); E_{{i,i+1}} exact; S_k (k=2..6) exact; "
          f"BCFW jac/s23^2={j_bcfw / (s23 * s23)}; SU(2) c={c_su2}, kin={kin_su2}")


# ---------------------------------------------------------------------------
# Check 8: Proposition 2 (n=8 on tilde S) and Proposition 3 (n=7 dI_{423})
# ---------------------------------------------------------------------------

def emb_dot(X, Y):
    """Embedding-space pairing on C^6: (X, Y) = -2 x.y + x_+ y_- + x_- y_+."""
    return -mdot2(X[:4], Y[:4]) + X[4] * Y[5] + X[5] * Y[4]


def emb_pt(x):
    return (x[0], x[1], x[2], x[3], mdet(x), Q1)


def extract_emb_vec(fn):
    """Given fn(x) = (X(x), W) = c0 + 2 b.x + c2 * det(x), recover W in Q^6."""
    z4 = (Q0, Q0, Q0, Q0)
    c0 = fn(z4)
    # Linear coeffs of x_0, x_1, x_2, x_3 (each e_k has det(e_k) = 0)
    g = [fn(tuple(Q1 if i == k else Q0 for i in range(4))) - c0 for k in range(4)]
    # -2 x . w = -(x0*w3 + x3*w0 - x1*w2 - x2*w1) = g0*x0 + g1*x1 + g2*x2 + g3*x3
    w = (-g[3], g[2], g[1], -g[0])
    # det(e0 + e3) = 1
    c2 = fn((Q1, Q0, Q0, Q1)) - c0 - g[0] - g[3]
    W = (w[0], w[1], w[2], w[3], c0, c2)
    # Verify exact equality on all 10 quadratic monomials (e_i + e_j) and 2*e_i
    for i in range(4):
        for j in range(i, 4):
            x = tuple(fmpq((1 if k == i else 0) + (1 if k == j else 0)) for k in range(4))
            require(fn(x) == emb_dot(emb_pt(x), W), f"not linear on Q^4 at {(i,j)}")
    return W


def verify_chiral_pentagon(Ys, W, x_test, label):
    """Verify 10 quad-cut residues in {0, +-1} and exact Q-dlog sum on Q^4."""
    for i, Y in enumerate(Ys):
        require(emb_dot(Y, Y) == Q0, f"{label}: Y_{i} not null")
    G5 = fmpq_mat(5, 5, [emb_dot(Ys[i], Ys[j]) for i in range(5) for j in range(5)])
    require(G5.det() != Q0, f"{label}: det(G5) = 0")

    def grad_Y(x, Y):
        # d/dx (X(x), Y) = Y[5] * grad_sq(x) - grad_sq(Y[:4])
        gx = grad_sq(x)
        gy = grad_sq(Y[:4])
        return tuple(Y[5] * gx[k] - gy[k] for k in range(4))

    def dlog4_coeff(x, Zs, z0, o1):
        """Coeff of d^4 x in wedge_{r=0}^3 dlog((X, Z_r) / (X, Z_4))."""
        X = (x[0], x[1], x[2], x[3], mdet(x), o1)
        vals = [emb_dot(X, Z) for Z in Zs]
        for v in vals:
            require(v != z0, f"{label}: dlog4 zero denom")
        gs = [grad_Y(x, Z) for Z in Zs]
        rows = [[gs[r][k] / vals[r] - gs[4][k] / vals[4] for k in range(4)]
                for r in range(4)]
        return det_generic(rows, z0, o1)

    # Compute all 10 quadruple-cut residues and assemble 1/2*(c0*w0 + sum c_i*w_i)
    all_res = []
    c0_vals = []
    box_sum_test = Q0
    for drop in range(5):
        rem = [Ys[i] for i in range(5) if i != drop]
        # Pick first quadratic Y (Y[5] == 1) as base: (X, Y) = det(x - Y[:4])
        bi = next(i for i, Y in enumerate(rem) if Y[5] == Q1)
        Yb = rem[bi]
        q_base = mscale(fmpq(-1), Yb[:4])
        lin_rows = []
        for i, Y in enumerate(rem):
            if i == bi:
                continue
            if Y[5] == Q1:
                # (X, Y) - (X, Yb) = -2 x.(Y - Yb) + (Y4 - Yb4) = 0
                diff = msub(Yb[:4], Y[:4])
                lin_rows.append((*grad_sq(diff), Yb[4] - Y[4]))
            else:
                require(Y[5] == Q0, f"{label}: unexpected Y[5]")
                lin_rows.append((*mscale(fmpq(-1), grad_sq(Y[:4])), -Y[4]))
        sols, z0, o1 = solve_quad_lin_q(lin_rows, q_base)
        pair = []
        for x in sols:
            X = (x[0], x[1], x[2], x[3], mdet(x), o1)
            for Y in rem:
                require(emb_dot(X, Y) == z0, f"{label}: cut check")
            J = det_generic([grad_Y(x, Y) for Y in rem], z0, o1)
            r = emb_dot(X, W) / (J * emb_dot(X, Ys[drop]))
            if isinstance(r, Quad):
                require(r.b == Q0, f"{label}: non-rational residue")
                r = r.a
            pair.append(r)
        # Note w0 = dlog(Y0/Y4)^...^dlog(Y3/Y4) has Res_{rem}(w0) = (-1)^{4 - drop}
        # on BOTH sols[0] and sols[1].
        s0 = fmpq(1 if (4 - drop) % 2 == 0 else -1)
        require(sorted(pair) in ([fmpq(-1), Q0], [Q0, Q1]),
                f"{label}: bad pair {pair}")
        # r0 + r1 = 2 * c0 * s0
        c0_vals.append((pair[0] + pair[1]) * s0 * fmpq(1, 2))
        # Box dlog w_i = wedge_{Y in rem} dlog((X, Y) / (X, X_0)) has residue
        # +1 at sols[1] (where (X_1, X_0) != 0) and -1 at sols[0].
        X0 = (sols[0][0], sols[0][1], sols[0][2], sols[0][3], mdet(sols[0]), o1)
        ci = (pair[1] - pair[0]) * fmpq(1, 2)
        require(ci in (fmpq(1, 2), fmpq(-1, 2)), f"{label}: bad ci {ci}")
        # Verify w_i * prod_{rem} (X, Y) equals J(sols[1]) (independent of x!)
        wi_val = dlog4_coeff(x_test, rem + [X0], z0, o1)
        Xt = (x_test[0], x_test[1], x_test[2], x_test[3], mdet(x_test), o1)
        prod_rem = o1
        for Y in rem:
            prod_rem = prod_rem * emb_dot(Xt, Y)
        J1 = det_generic([grad_Y(sols[1], Y) for Y in rem], z0, o1)
        require(wi_val * prod_rem == J1, f"{label}: box dlog identity failed")
        term = wi_val * ci
        if isinstance(term, Quad):
            require(term.b == Q0, f"{label}: box term not rational")
            term = term.a
        box_sum_test += term
        all_res.append([int(pair[0]), int(pair[1])])

    require(len(set(c0_vals)) == 1 and c0_vals[0] == fmpq(-1, 2),
            f"{label}: unexpected c_* {c0_vals}")
    c0 = c0_vals[0]
    w0_val = dlog4_coeff(x_test, Ys, Q0, Q1)
    Xt = emb_pt(x_test)
    prod5 = Q1
    for Y in Ys:
        prod5 *= emb_dot(Xt, Y)
    omega_val = emb_dot(Xt, W) / prod5
    require(omega_val == c0 * w0_val + box_sum_test,
            f"{label}: Q-dlog decomposition mismatch at x_test")
    return all_res, c0


def check_8_sharpness():
    # (a) Proposition 2: omega_ex = dlog(u_{W,0}/w_{W,0}) ^ dlog(g_{0W}) on tilde S
    us = ord_units(0, 0)
    uw = [us[4][i] + us[1][i] - us[3][i] for i in range(14)]
    g0w = us[2]
    # Check uw = aWW + aBW - bWW - bBW + M1B + M2B - M1W - M2W
    require(uw == [1, 0, 1, 0, -1, 0, -1, 0, 0, 0, -1, 1, -1, 1], "div(uW/wW)")
    r = lambda i, j: uw[i] * g0w[j] - uw[j] * g0w[i]
    p_res = [r(i, i + 4) for i in range(4)]
    require(p_res == [1, 0, 0, 0], f"Prop 2 P_res={p_res}")
    c01 = r(9, 0) + r(8, 3)
    c10 = r(8, 4) + r(9, 7)
    require(c01 == 1 and c10 == 0 and -sum(p_res) + c01 - c10 == 0, "Prop 2 cert")
    # Every node residue on D_{00} is in {-1, 0, 1}
    for i in range(14):
        for j in range(i + 1, 14):
            require(r(i, j) in (-1, 0, 1), f"Prop 2 node {(i,j)} res={r(i,j)}")

    # (b) Proposition 3: N_{423} at n = 7 (p_7*)
    L, T, ps = make_kin_q(P7_L, P7_T)
    p0, p1, p2, p3, p4, pa, pb = ps
    pA, pB = madd(p0, p1), madd(p2, p3)
    pall = madd(madd(pa, pA), pb)
    la, ta, lb, tb = L[5], T[5], L[6], T[6]
    l4 = L[4]

    def N423(a0, c0):
        a1 = madd(a0, pa); a2 = madd(a1, pA)
        c2 = madd(madd(c0, p2), p3)
        e1 = msub(p4, madd(a0, c0))
        return trp(pa, a1, a2, pb, pall, p4, e1, c2, p3, p2)

    def NL(a0):
        a1 = madd(a0, pa); a2 = madd(a1, pA)
        return trp(pa, a1, a2, pb, pall, p4, p3, p2)

    def NR(a0, c0):
        c2 = madd(madd(c0, p2), p3)
        e1 = msub(p4, madd(a0, c0))
        return trp(p3, p2, a0, p4, e1, c2)

    def Qlin(a0):
        return trp(p3, p2, a0, p4)

    a_t = (fmpq(2), fmpq(-3), fmpq(5), fmpq(7))
    c_t = (fmpq(-1), fmpq(4), fmpq(3), fmpq(-2))
    require(N423(a_t, c_t) * Qlin(a_t) == NL(a_t) * NR(a_t, c_t), "N423 factor")

    # Left generalized pentagon Omega_L(a0)
    neg = lambda m: mscale(fmpq(-1), m)
    Y5 = extract_emb_vec(Qlin)
    require(Y5[4] == Q0 and Y5[5] == Q0 and emb_dot(Y5, Y5) == Q0, "Y5 not null lin")
    Ys_L = [emb_pt((Q0, Q0, Q0, Q0)), emb_pt(neg(pa)),
            emb_pt(neg(madd(pa, pA))), emb_pt(neg(pall)), Y5]
    WL = extract_emb_vec(NL)
    res_L, c0_L = verify_chiral_pentagon(Ys_L, WL, a_t, "Omega_L")

    # Right pentagon Omega_R(c0; a_t)
    Ys_R = [emb_pt((Q0, Q0, Q0, Q0)), emb_pt(neg(p2)), emb_pt(neg(pB)),
            emb_pt(neg(a_t)), emb_pt(msub(p4, a_t))]
    WR = extract_emb_vec(lambda c0: NR(a_t, c0))
    res_R, c0_R = verify_chiral_pentagon(Ys_R, WR, c_t, "Omega_R")

    # Exact 7-pt hbB 8-cut residues at P_1, P_2, P_3, P_4 (with Q2 = p4!)
    Qs = [pA, pB, p4]
    mn_W = [solve_l_decomp(la, lb, Q) for Q in Qs]
    P1 = tuple(outer(la, mn_W[i][0]) for i in range(3))
    mn_B = [solve_t_decomp(ta, tb, Q) for Q in Qs]
    P4 = tuple(outer(mn_B[i][0], ta) for i in range(3))
    mu_a = (mn_W[0][0][0] - ta[0], mn_W[0][0][1] - ta[1])
    nu_b = (mn_W[0][1][0] + tb[0], mn_W[0][1][1] + tb[1])
    mn_2 = [solve_t_decomp(mu_a, nu_b, Qs[i]) for i in (1, 2)]
    P2 = (P1[0], outer(mn_2[0][0], mu_a), outer(mn_2[1][0], mu_a))
    la_a = (mn_B[0][0][0] - la[0], mn_B[0][0][1] - la[1])
    lb_b = (mn_B[0][1][0] + lb[0], mn_B[0][1][1] + lb[1])
    mn_3 = [solve_l_decomp(la_a, lb_b, Qs[i]) for i in (1, 2)]
    P3 = (P4[0], outer(la_a, mn_3[0][0]), outer(la_a, mn_3[1][0]))
    hbB7 = []
    for (x0, x1, x2) in (P1, P2, P3, P4):
        a0 = msub(x0, pa); b0 = madd(madd(x0, pA), pb); c0 = x1
        require(madd(madd(x0, x1), x2) == pa, "7-pt hbB: mom cons")
        for q in (a0, x0, madd(x0, pA), b0, c0, madd(c0, pB), x2, madd(x2, p4)):
            require(mdet(q) == Q0, "7-pt hbB: cut prop nonzero")
        c1sq = mdet(madd(c0, p2))
        require(c1sq != Q0, "7-pt hbB: c1^2 = 0")
        j8 = jac8(x0, x1, pA, pB, p4, pa, a0, b0)
        require(j8 != Q0, "7-pt hbB: J8 = 0")
        hbB7.append(N423(a0, c0) / (j8 * c1sq))
    a0_p1 = msub(P1[0], pa)
    require(Qlin(a0_p1) != Q0, "7-pt hbB: Q(a0(P1)) = 0")
    Ys_R_p1 = [emb_pt((Q0, Q0, Q0, Q0)), emb_pt(neg(p2)), emb_pt(neg(pB)),
               emb_pt(neg(a0_p1)), emb_pt(msub(p4, a0_p1))]
    G5_p1 = fmpq_mat(5, 5, [emb_dot(Ys_R_p1[i], Ys_R_p1[j])
                            for i in range(5) for j in range(5)])
    require(G5_p1.det() != Q0, "7-pt hbB: det G5(a0(P1)) = 0")
    require(hbB7 == [-Q1, Q0, Q0, Q0], f"hbB7={hbB7}")

    # Vanishing on 4=W sheet (e1 = l4 * nu^T, including E_coll where e1 = (r+1)*p4):
    # adj(p4) * (l4 * nu^T) = 0 identically!
    for nu in ((Q1, Q0), (Q0, Q1)):
        prod = mmul(madj(p4), outer(l4, nu))
        require(all(c == Q0 for c in prod), "adj(p4) * (l4 nu^T) != 0")

    # Exact polynomial degrees in t for single-loop scaling along generic v:
    #   c0 -> t*v (a0 fixed): 5 props (deg 10 in t); N has deg 2 (1 in Q^4)
    #   a0 -> t*v (c0 fixed): 6 props (deg 12 in t); N has deg 3 (<= 4)
    #   a0 -> t*v, c0 = -e0 - a0 (e0 fixed): 7 props (deg 14 in t); N has deg 3 (<= 6)
    v = (fmpq(3), fmpq(1), fmpq(-2), fmpq(5))
    ts = [fmpq(k) for k in range(6)]
    d_ca = interp_q(ts, [N423(a_t, madd(c_t, mscale(t, v))) for t in ts]).degree()
    d_ac = interp_q(ts, [N423(madd(a_t, mscale(t, v)), c_t) for t in ts]).degree()
    d_ae = interp_q(ts, [N423(madd(a_t, mscale(t, v)), msub(c_t, mscale(t, v))) for t in ts]).degree()
    require((d_ca, d_ac, d_ae) == (2, 3, 3), f"unexpected degrees {(d_ca, d_ac, d_ae)}")

    print(f"[Check 8] PASS: Prop 2 Res(P1..P4)={p_res}, cert00=0, all nodes in {{-1,0,1}}; "
          f"Prop 3 N423 factored, Omega_L c_*={c0_L}, Omega_R c_*={c0_R}, "
          f"20/20 residues in {{-1,0,1}}, hbB7={[int(x) for x in hbB7]}, "
          f"poly degs (c0|a0,a0|c0,a0|e0)={(d_ca, d_ac, d_ae)}")


# ---------------------------------------------------------------------------
# Check 9: Collinear n=9,10, H_{1W,1B,2B} identities, and negative checks
# ---------------------------------------------------------------------------

def check_9_collinear_and_sanity():
    L8, T8, ps8 = make_kin_q(P8_L, P8_T)
    p0, p1, p2, p3, p4, p5, pa, pb = ps8
    Q0m, Q1m, Q2m = madd(p0, p1), madd(p2, p3), madd(p4, p5)
    # (a) Collinear specialization for n = 9 (|C|=3) and n = 10 (|C|=4)
    #     at a generic point x2 on the C-chain (x2^2 = 0, (x2+Q2)^2 = 0)
    lx2, tx2 = (Q1, fmpq(-3)), (Q1, fmpq(4))
    x2 = mscale(-mdet(Q2m) / lpt(lx2, Q2m, tx2), outer(lx2, tx2))
    y2 = madd(x2, Q2m)
    require(mdet(x2) == Q0 and mdet(y2) == Q0, "x2/y2 not null")
    M2 = mdet(madd(x2, p4))
    require(M2 != Q0, "M2 = 0")
    for n, t_wts, u_wts in [
        (9, [Q1], [fmpq(1, 3), fmpq(2, 3)]),
        (10, [fmpq(2, 5), fmpq(3, 5)], [fmpq(1, 4), fmpq(3, 4)]),
    ]:
        require(sum(t_wts, Q0) == Q1 and sum(u_wts, Q0) == Q1, "weights sum != 1")
        # S_1 = all of t_wts, S_2 = S_1 + first u_wt
        pS1 = mscale(sum(t_wts, Q0), p4)
        pS2 = madd(pS1, mscale(u_wts[0], p5))
        nu2 = u_wts[1]
        require(mdet(madd(x2, pS1)) == M2, f"n={n}: C_1(0) != M2")
        require(mdet(madd(x2, pS2)) == nu2 * M2, f"n={n}: C_2(0) != nu2*M2")
        # Also verify sum_{r in C} p_r(delta) == p4 + p5 at delta = 1/7
        d = fmpq(1, 7)
        l4, t4, l5, t5 = L8[4], T8[4], L8[5], T8[5]
        extra = (Q0, Q0, Q0, Q0)
        for idx, tw in enumerate(t_wts[:-1]):
            extra = madd(extra, outer((l4[0] + d, l4[1] + d * fmpq(idx + 2)),
                                      (tw * t4[0] - d, tw * t4[1] + d)))
        for idx, uw in enumerate(u_wts[:-1]):
            extra = madd(extra, outer((l5[0] - d, l5[1] + d * fmpq(idx + 3)),
                                      (uw * t5[0] + d, uw * t5[1] - d)))
        rem = msub(Q2m, extra)
        mu_r, nu_r = solve_l_decomp(l4, l5, rem)
        # l5 * nu_r^T - l4 * mu_r^T = rem => tr1 = -mu_r, tr2 = nu_r
        pr1 = outer(l4, (-mu_r[0], -mu_r[1]))
        pr2 = outer(l5, nu_r)
        require(madd(madd(extra, pr1), pr2) == Q2m, f"n={n}: Q2 not constant")

    # (b) Verify H_1W, H_1B, H_2B equal g0B^2*(M0/M_k)/(Z * twist) up to a
    #     point-independent constant on S_fin at p_8* (two generic points).
    lbp = pt(Q0m, T8[7])
    ta, tb = T8[6], T8[7]
    ref_l = (Q1, fmpq(19))
    h_rats = []
    for u0, v0 in [(fmpq(-1), fmpq(4)), (fmpq(-2), fmpq(7))]:
        l0, t0 = (Q1, u0), (Q1, v0)
        x0 = mscale(-mdet(Q0m) / lpt(l0, Q0m, t0), outer(l0, t0))
        a0 = msub(x0, pa)
        shifts = [Q1m, a0, msub(a0, Q2m)]
        sols, _, _ = solve_quad_lin_q([(*grad_sq(q), -mdet(q)) for q in shifts],
                                      (Q0, Q0, Q0, Q0))
        x1 = sols[0]
        x2p = msub(mscale(fmpq(-1), a0), x1)
        y0, y1, y2p = madd(x0, Q0m), madd(x1, Q1m), madd(x2p, Q2m)
        f0B = lpt(ref_l, x0, ta) / lpt(ref_l, x0, T8[0])
        g0B = lpt(ref_l, y0, tb) / lpt(ref_l, y0, T8[1])
        f1B = lpt(ref_l, x1, ta) / lpt(ref_l, x1, T8[2])
        g1B = lpt(ref_l, y1, tb) / lpt(ref_l, y1, T8[3])
        f2B = lpt(ref_l, x2p, ta) / lpt(ref_l, x2p, T8[4])
        Z = (trp(p2, x1, x2p, p4) / f0B) / (trp(p3, y1, y2p, p5) / g0B)
        M0v = mdet(madd(x0, p0)); M1v = mdet(madd(x1, p2)); M2v = mdet(madd(x2p, p4))
        a0sq = mdet(a0)
        # tx1 proportional to (x1[0], x1[1])
        tx1 = (x1[0], x1[1])
        H1W_f = (lpt(lbp, x0, ta) * lpt(L8[4], x2p, tx1) * trp(pb, y1, y2p, p5)
                 / (a0sq * sb(T8[2], tx1) * M2v * M2v))
        H1B_f = (lpt(lbp, x0, ta) * lpt(L8[4], x2p, tx1) * trp(p3, y1, y2p, p5)
                 / (a0sq * sb(tx1, ta) * M2v * M2v))
        H2B_f = (lpt(lbp, x0, ta) * trp(p3, y1, y2p, p5)
                 / (M1v * trp(p2, x1, x2p, pa)))
        t1 = (g0B * g0B * (M0v / M2v) / (Z / g1B)) / H1W_f
        t2 = (g0B * g0B * (M0v / M2v) / (Z * f1B)) / H1B_f
        t3 = (g0B * g0B * (M0v / M1v) / (Z * f2B)) / H2B_f
        cur = []
        for tv in (t1, t2, t3):
            if isinstance(tv, Quad):
                require(tv.b == Q0, "H ratio not rational")
                tv = tv.a
            require(tv != Q0, "H ratio zero")
            cur.append(tv)
        h_rats.append(tuple(cur))
    require(h_rats[0] == h_rats[1], "H_{1W,1B,2B} ratios vary on S_fin")

    # (c) Negative/sanity checks:
    #   (i) 13 known forms stay rank 13 when restricted strictly to intersecting pairs
    G = build_gram_18()
    us = ord_units(0, 0)
    md0 = mdiff_vec(0)
    m02 = [0] * 14; m02[8] = m02[9] = 1; m02[12] = m02[13] = -1
    p13 = ([(us[a], us[b]) for a in (0, 3) for b in (1, 2)]
           + [(us[a], us[4]) for a in range(4)]
           + [(us[a], md0) for a in range(4)] + [(m02, md0)])
    ipairs = []
    for i in range(14):
        vi = dxy_in_18(0, 0, i)
        for j in range(i + 1, 14):
            vj = dxy_in_18(0, 0, j)
            if sum(vi[a] * G[a][b] * vj[b] for a in range(18) for b in range(18)) > 0:
                ipairs.append((i, j))
    Mni = fmpq_mat(13, len(ipairs),
                   [fmpq(a[i] * b[j] - a[j] * b[i]) for a, b in p13 for i, j in ipairs])
    require(Mni.rank() == 13, "13 forms not rank 13 on intersecting pairs")
    #   (ii) Allowing a pole at L_+- breaks cert_{00} = 0!
    #        Take omega_inf = dlog(u_{W,0} / u_{B,0}) ^ dlog(g_{0W}):
    #        div(u_{W,0}/u_{B,0}) = aWW - aWB + aBW - aBB + M1B - M1W + M2B - M2W + L_+ - L_-
    uwb = [1, -1, 1, -1, 0, 0, 0, 0, 0, 0, -1, 1, -1, 1]
    uwb_18 = [0] * 18
    for c, val in enumerate(uwb):
        vc = dxy_in_18(0, 0, c)
        for k in range(18): uwb_18[k] += val * vc[k]
    uwb_18[16] += 1; uwb_18[17] -= 1
    require(all(sum(G[i][j] * uwb_18[j] for j in range(18)) == 0 for i in range(18)),
            "div(uW/uB) not in ker(G)")
    #   On uW/uB ^ g0W: P = (1, -1, 0, 0), c01 = r(M0B, aWW) = +1, c10 = 0 => cert = +1 != 0.
    g0w = us[2]
    ri = lambda i, j: uwb[i] * g0w[j] - uwb[j] * g0w[i]
    cert_inf = -sum(ri(i, i + 4) for i in range(4)) + (ri(9, 0) + ri(8, 3)) - (ri(8, 4) + ri(9, 7))
    require(cert_inf == 1, f"expected cert_inf=1, got {cert_inf}")
    #   (iii) dlog(u_{W,0} / u_{B,0}) ^ dlog(g0W) has Res_{L_+} != 0 since g0W
    #         meets L_+ at bWW (1) and M0B (1).
    require(G[16][8] == 1 and G[16][1] == 1, "g0W.L_+ check")
    #   (iv) On D_{0,Y} (Y in {1, 2}), dlog(u_{W,0}/u_{B,0}) ^ dlog(f_{0B}) has
    #        c01 = r(M0B, aWW) = +1 != 0.
    f0b = us[1]
    ri2 = lambda i, j: uwb[i] * f0b[j] - uwb[j] * f0b[i]
    require(ri2(9, 0) + ri2(8, 3) == 1, "expected cert01_inf=1")

    print(f"[Check 9] PASS: collinear n=9,10 verified; H_{{1W,1B,2B}} identities exact; "
          f"13 forms rank 13 on {len(ipairs)} intersecting pairs; "
          f"negative check cert00(dlog(uW/uB)^dlog(g0W))={cert_inf} != 0 (L_+- pole)")


def main():
    print(f"PC-4733 exact verifier | Python {sys.version.split()[0]} | "
          f"python-flint {flint.__version__}")
    check_1_gram_and_shioda_tate()
    check_2_k3_and_cuts()
    check_3_nonsquare_slices()
    check_4_abel_and_certificate()
    check_5_soft_limit_p5()
    check_6_e0_degeneration()
    check_7_color_and_bcfw()
    check_8_sharpness()
    check_9_collinear_and_sanity()
    print("ALL 9 CHECKS PASSED")


if __name__ == "__main__":
    main()
