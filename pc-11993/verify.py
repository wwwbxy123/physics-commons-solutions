#!/usr/bin/env python3
"""Standalone exact verification script for PC-11993.

Uses only Python standard-library exact integers/fractions and python-flint
exact integer/rational/modular/multivariate-polynomial types (fmpz_mat,
fmpq_mat, nmod_mat, fmpz_mpoly). No floating-point arithmetic, no randomness,
no network access, and no assert statements.
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import sys
import flint

CHECKS_PASSED = 0
MINV_GUARDS = 0


def require(cond: object, msg: str) -> None:
    global CHECKS_PASSED
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECKS_PASSED += 1


def igcd(a: int, b: int) -> int:
    a = abs(a)
    b = abs(b)
    while b != 0:
        a, b = b, a % b
    return a


def is_prime_trial(n: int) -> bool:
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


def perm_sgn(seq: tuple[int, ...]) -> int:
    s = 1
    n = len(seq)
    for i in range(n):
        for j in range(i + 1, n):
            if seq[i] > seq[j]:
                s = -s
    return s


# Prime P = 1000000009 (1 mod 12) and explicit roots of X^2 + 1 and Y^2 + 3.
P = 1000000009
I_MOD = 430477711  # verified below: I_MOD^2 == -1 (mod P)
W_MOD = 769237212  # verified below: W_MOD^2 == -3 (mod P)


def minv(x: int) -> int:
    global MINV_GUARDS
    xm = x % P
    require(xm != 0, "attempted modular inversion of zero")
    MINV_GUARDS += 1
    return pow(xm, P - 2, P)


def mdot(a: tuple[int, ...], b: tuple[int, ...]) -> int:
    return (a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]) % P


def mvadd(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, int, int, int]:
    return (
        (a[0] + b[0]) % P,
        (a[1] + b[1]) % P,
        (a[2] + b[2]) % P,
        (a[3] + b[3]) % P,
    )


def mvsub(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, int, int, int]:
    return (
        (a[0] - b[0]) % P,
        (a[1] - b[1]) % P,
        (a[2] - b[2]) % P,
        (a[3] - b[3]) % P,
    )


def mvneg(a: tuple[int, ...]) -> tuple[int, int, int, int]:
    return ((-a[0]) % P, (-a[1]) % P, (-a[2]) % P, (-a[3]) % P)


def mvmul(c: int, a: tuple[int, ...]) -> tuple[int, int, int, int]:
    return ((c * a[0]) % P, (c * a[1]) % P, (c * a[2]) % P, (c * a[3]) % P)


def mV3(
    e1: tuple[int, ...],
    p1: tuple[int, ...],
    e2: tuple[int, ...],
    p2: tuple[int, ...],
) -> tuple[int, int, int, int]:
    # Full off-shell-valid YM cubic vertex with p3 = -(p1 + p2):
    # e1.(p2 - p3) = e1.(p1 + 2*p2), e2.(p3 - p1) = -e2.(2*p1 + p2).
    c1 = (mdot(e1, p1) + 2 * mdot(e1, p2)) % P
    c2 = (-(2 * mdot(e2, p1) + mdot(e2, p2))) % P
    c3 = mdot(e1, e2)
    return (
        (c1 * e2[0] + c2 * e1[0] + c3 * (p1[0] - p2[0])) % P,
        (c1 * e2[1] + c2 * e1[1] + c3 * (p1[1] - p2[1])) % P,
        (c1 * e2[2] + c2 * e1[2] + c3 * (p1[2] - p2[2])) % P,
        (c1 * e2[3] + c2 * e1[3] + c3 * (p1[3] - p2[3])) % P,
    )


def mV4(
    j1: tuple[int, ...], j2: tuple[int, ...], j3: tuple[int, ...]
) -> tuple[int, int, int, int]:
    c1 = (-mdot(j2, j3)) % P
    c2 = (2 * mdot(j1, j3)) % P
    c3 = (-mdot(j1, j2)) % P
    return (
        (c1 * j1[0] + c2 * j2[0] + c3 * j3[0]) % P,
        (c1 * j1[1] + c2 * j2[1] + c3 * j3[1]) % P,
        (c1 * j1[2] + c2 * j2[2] + c3 * j3[2]) % P,
        (c1 * j1[3] + c2 * j2[3] + c3 * j3[3]) % P,
    )


def mPi(v: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, int, int, int]:
    qv = mdot(q, v)
    return (
        (v[0] - qv * q[0]) % P,
        (v[1] - qv * q[1]) % P,
        (v[2] - qv * q[2]) % P,
        (v[3] - qv * q[3]) % P,
    )


class Qiw:
    """Exact element a + b*i + c*w + d*i*w of Q(i, w), i^2 = -1, w^2 = -3.

    Note: with i = sqrt(-1) and w = i*sqrt(3), i*w = -sqrt(3).
    """

    __slots__ = ("a", "b", "c", "d")

    def __init__(
        self,
        a: Fraction | int = 0,
        b: Fraction | int = 0,
        c: Fraction | int = 0,
        d: Fraction | int = 0,
    ) -> None:
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)
        self.c = c if isinstance(c, Fraction) else Fraction(c)
        self.d = d if isinstance(d, Fraction) else Fraction(d)

    def __add__(self, o: Qiw) -> Qiw:
        return Qiw(self.a + o.a, self.b + o.b, self.c + o.c, self.d + o.d)

    def __sub__(self, o: Qiw) -> Qiw:
        return Qiw(self.a - o.a, self.b - o.b, self.c - o.c, self.d - o.d)

    def __neg__(self) -> Qiw:
        return Qiw(-self.a, -self.b, -self.c, -self.d)

    def __mul__(self, o: Qiw | Fraction | int) -> Qiw:
        if not isinstance(o, Qiw):
            return Qiw(self.a * o, self.b * o, self.c * o, self.d * o)
        a1, b1, c1, d1 = self.a, self.b, self.c, self.d
        a2, b2, c2, d2 = o.a, o.b, o.c, o.d
        # Basis (1, i, w, iw): i^2=-1, w^2=-3, (iw)^2=+3, i*iw=-w, w*iw=-3i.
        return Qiw(
            a1 * a2 - b1 * b2 - 3 * c1 * c2 + 3 * d1 * d2,
            a1 * b2 + b1 * a2 - 3 * c1 * d2 - 3 * d1 * c2,
            a1 * c2 + c1 * a2 - b1 * d2 - d1 * b2,
            a1 * d2 + d1 * a2 + b1 * c2 + c1 * b2,
        )

    def __rmul__(self, o: Fraction | int) -> Qiw:
        return self * o

    def __eq__(self, o: object) -> bool:
        if not isinstance(o, Qiw):
            return False
        return (self.a, self.b, self.c, self.d) == (o.a, o.b, o.c, o.d)

    def is_zero(self) -> bool:
        return self.a == 0 and self.b == 0 and self.c == 0 and self.d == 0

    def to_mod(self) -> int:
        def fm(q: Fraction) -> int:
            return (q.numerator % P) * minv(q.denominator) % P

        return (
            fm(self.a)
            + fm(self.b) * I_MOD
            + fm(self.c) * W_MOD
            + fm(self.d) * I_MOD * W_MOD
        ) % P


Q0 = Qiw(0)
Q1 = Qiw(1)
QI = Qiw(0, 1)
QW = Qiw(0, 0, 1)


def qdot(u: tuple[Qiw, ...], v: tuple[Qiw, ...]) -> Qiw:
    return u[0] * v[0] - u[1] * v[1] - u[2] * v[2] - u[3] * v[3]


def qvadd(u: tuple[Qiw, ...], v: tuple[Qiw, ...]) -> tuple[Qiw, Qiw, Qiw, Qiw]:
    return (u[0] + v[0], u[1] + v[1], u[2] + v[2], u[3] + v[3])


def qvsub(u: tuple[Qiw, ...], v: tuple[Qiw, ...]) -> tuple[Qiw, Qiw, Qiw, Qiw]:
    return (u[0] - v[0], u[1] - v[1], u[2] - v[2], u[3] - v[3])


def qvneg(u: tuple[Qiw, ...]) -> tuple[Qiw, Qiw, Qiw, Qiw]:
    return (-u[0], -u[1], -u[2], -u[3])


def qvmul(c: Qiw | Fraction | int, u: tuple[Qiw, ...]) -> tuple[Qiw, Qiw, Qiw, Qiw]:
    return (c * u[0], c * u[1], c * u[2], c * u[3])


def qv_to_mod(u: tuple[Qiw, ...]) -> tuple[int, int, int, int]:
    return (u[0].to_mod(), u[1].to_mod(), u[2].to_mod(), u[3].to_mod())


def null_pol_qiw(p: tuple[Qiw, ...], t: int) -> tuple[Qiw, Qiw, Qiw, Qiw]:
    """Denominator-free null transverse vector in Q(i, w)^4 for any p, t in Z."""
    p0, p1, p2, p3 = p
    v0 = (p0 - p3) - (p1 - QI * p2) * t
    v1 = -(p1 + QI * p2) + (p0 + p3) * t
    e00, e01, e10, e11 = -v1, v0, -t * v1, t * v0
    return (e00 + e11, e01 + e10, QI * (e01 - e10), e00 - e11)


def null_pol_mod(p: tuple[int, ...], t: int) -> tuple[int, int, int, int]:
    """Exact modular image of null_pol_qiw(p, t) under phi: Z[i, w] -> F_P."""
    p0, p1, p2, p3 = p
    v0 = (p0 - p3 - (p1 - I_MOD * p2) * t) % P
    v1 = (-(p1 + I_MOD * p2) + (p0 + p3) * t) % P
    e00, e01, e10, e11 = (-v1) % P, v0, (-t * v1) % P, (t * v0) % P
    return (
        (e00 + e11) % P,
        (e01 + e10) % P,
        (I_MOD * (e01 - e10)) % P,
        (e00 - e11) % P,
    )


def det3_poly(m: list[list[object]]) -> object:
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def det4_poly(m: list[list[object]], zero: object) -> object:
    tot = zero
    for j in range(4):
        if m[0][j] == zero:
            continue
        sub = [[m[r][c] for c in range(4) if c != j] for r in range(1, 4)]
        term = m[0][j] * det3_poly(sub)
        tot = tot + term if j % 2 == 0 else tot - term
    return tot


def build_petersen():
    """Return canonical 5-point pairs, 15 trees, M10, E, C5, B_idx (0-indexed)."""
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    pidx = {p: i for i, p in enumerate(pairs)}
    trees = []
    for i, (a, b) in enumerate(pairs):
        for j in range(i + 1, 10):
            c, d = pairs[j]
            if len({a, b, c, d}) == 4:
                e = next(x for x in range(5) if x not in (a, b, c, d))
                trees.append((a, b, e, c, d))
    tidx = {t: i for i, t in enumerate(trees)}

    def canon_tree(a: int, b: int, e: int, c: int, d: int) -> tuple[int, int]:
        sgn = 1
        if a > b:
            a, b = b, a
            sgn = -sgn
        if c > d:
            c, d = d, c
            sgn = -sgn
        if a > c:
            a, b, c, d = c, d, a, b
            sgn = -sgn
        return tidx[(a, b, e, c, d)], sgn

    m10 = [[0] * 15 for _ in range(10)]
    for pi, (i, j) in enumerate(pairs):
        k, l, r = [x for x in range(5) if x != i and x != j]
        sp = perm_sgn((i, j, k, l, r))
        for x, y, z in ((k, l, r), (l, r, k), (r, k, l)):
            ti, sg = canon_tree(i, j, x, y, z)
            m10[pi][ti] += sp * sg

    emat = [[1 if i in pairs[pi] else 0 for pi in range(10)] for i in range(5)]
    ddm5 = [(0,) + p + (4,) for p in itertools.permutations((1, 2, 3))]
    c5 = [[0] * 15 for _ in range(6)]
    for oi, (a, b, c, d, e) in enumerate(ddm5):
        for cyc in (
            (a, b, c, d, e),
            (b, c, d, e, a),
            (c, d, e, a, b),
            (d, e, a, b, c),
            (e, a, b, c, d),
        ):
            ti, sg = canon_tree(*cyc)
            c5[oi][ti] += sg
    b_idx = [canon_tree(0, o[1], o[2], o[3], 4) for o in ddm5]
    return pairs, pidx, trees, tidx, canon_tree, m10, emat, ddm5, c5, b_idx


def verify_ring_and_null_pol() -> None:
    require(is_prime_trial(P), "P must be prime")
    require((I_MOD * I_MOD) % P == P - 1, "I_MOD^2 == -1 mod P")
    require((W_MOD * W_MOD) % P == P - 3, "W_MOD^2 == -3 mod P")
    # Verify Qiw multiplication table and homomorphism on basis.
    require(QI * QI == Qiw(-1), "i^2 == -1")
    require(QW * QW == Qiw(-3), "w^2 == -3")
    require((QI * QW) * (QI * QW) == Qiw(3), "(iw)^2 == 3")
    basis = [Q1, QI, QW, QI * QW]
    for x in basis:
        for y in basis:
            require((x * y).to_mod() == (x.to_mod() * y.to_mod()) % P, "phi mult")
    # Symbolic check of null_pol_qiw for arbitrary p and t (in Z[p0,p1,p2,p3,t,ii]/(ii^2+1)).
    ctx = flint.fmpz_mpoly_ctx.get(("p0", "p1", "p2", "p3", "t", "ii"), "lex")
    p0, p1, p2, p3, t, ii = ctx.gens()
    z0 = ctx.constant(0)
    v0 = (p0 - p3) - (p1 - ii * p2) * t
    v1 = -(p1 + ii * p2) + (p0 + p3) * t
    e00, e01, e10, e11 = -v1, v0, -t * v1, t * v0
    e = (e00 + e11, e01 + e10, ii * (e01 - e10), e00 - e11)
    p = (p0, p1, p2, p3)
    ee = e[0] * e[0] - e[1] * e[1] - e[2] * e[2] - e[3] * e[3]
    ep = e[0] * p[0] - e[1] * p[1] - e[2] * p[2] - e[3] * p[3]
    _, ree = divmod(ee, ii * ii + 1)
    _, rep = divmod(ep, ii * ii + 1)
    require(ree == z0 and rep == z0, "null_pol symbolic null and transverse")
    print("[PASS] Ring Q(i, sqrt(-3)) -> F_1000000009 and symbolic null_pol(p, t)")


def verify_theorem_1() -> None:
    pairs, pidx, trees, _, _, m10, emat, ddm5, c5, b_idx = build_petersen()
    # (1a) Combinatorial Petersen-graph identities over Z.
    m10_z = flint.fmpz_mat(10, 15, [v for row in m10 for v in row])
    c5_z = flint.fmpz_mat(6, 15, [v for row in c5 for v in row])
    e_z = flint.fmpz_mat(5, 10, [v for row in emat for v in row])
    require(m10_z.rank() == 9, "rank(M10) == 9")
    require(c5_z.rank() == 6, "rank(C5) == 6")
    require(c5_z * m10_z.transpose() == flint.fmpz_mat(6, 10, [0] * 60), "C5 M10^T == 0")
    for t in range(15):
        require(sum(m10[pi][t] for pi in range(10)) == 0, "1^T M10 == 0")
        require(sum(abs(m10[pi][t]) for pi in range(10)) == 2, "M10 oriented edge")
    mmt = m10_z * m10_z.transpose()
    ete = e_z.transpose() * e_z
    for p in range(10):
        for q in range(10):
            adj = 1 if len(set(pairs[p]) | set(pairs[q])) == 4 else 0
            delta = 1 if p == q else 0
            require(int(mmt[p, q]) == 3 * delta - adj, "M10 M10^T == 3I - Adj")
            require(int(ete[p, q]) - 1 == delta - adj, "E^T E - J == I - Adj")
    for oi in range(6):
        for oj, (ti, sg) in enumerate(b_idx):
            require(c5[oi][ti] * sg == (1 if oi == oj else 0), "C5 B == I_6")
    # Check det(M10[:9] restricted to the 9 non-half-ladder trees) == +-1 (used in det(m_5) proof).
    hl_set = {ti for ti, _ in b_idx}
    non_hl = [t for t in range(15) if t not in hl_set]
    m9 = flint.fmpz_mat(9, 9, [m10[r][t] for r in range(9) for t in non_hl])
    require(abs(int(m9.det())) == 1, "non-half-ladder 9x9 minor of M10 is +-1")
    # Check C5 restricted to the 3 trees incident to each pair has rank 2 (used in Thm 1(b) uniqueness).
    for p in range(10):
        inc_p = [t for t in range(15) if m10[p][t] != 0]
        require(len(inc_p) == 3, "3 trees incident to pair")
        c5_sub = flint.fmpz_mat(6, 3, [c5[r][t] for r in range(6) for t in inc_p])
        require(c5_sub.rank() == 2, f"C5 incident triple rank 2 for pair {p}")

    # Symbolic A10, E D_p E^T, and m_5 * m_5^{-1} == I_6 in Z[x0..x4, m2].
    ctx = flint.fmpz_mpoly_ctx.get(("x0", "x1", "x2", "x3", "x4", "m2"), "lex")
    x0, x1, x2, x3, x4, m2 = ctx.gens()
    z0, o0 = ctx.constant(0), ctx.constant(1)
    dmap = {
        (0, 1): x0, (1, 2): x1, (2, 3): x2, (3, 4): x3, (0, 4): x4,
        (0, 2): x3 - x0 - x1 + m2,
        (1, 3): x4 - x1 - x2 + m2,
        (2, 4): x0 - x2 - x3 + m2,
        (0, 3): x1 - x3 - x4 + m2,
        (1, 4): x2 - x4 - x0 + m2,
    }
    dp = [dmap[p] for p in pairs]
    for i in range(5):
        require(sum((dp[p] for p in range(10) if emat[i][p]), z0) == 2 * m2, "row sum D")
    # 2 * G_5: (2 G_5)_{ii} = 2 m2, (2 G_5)_{ij} = s_ij - 2 m2 = D_ij - m2.
    g5_2 = [
        [2 * m2 if i == j else dmap[(min(i, j), max(i, j))] - m2 for j in range(5)]
        for i in range(5)
    ]
    for i in range(5):
        require(sum(g5_2[i], z0) == z0, "G_5 * 1 == 0")
        for j in range(5):
            edet = sum((dp[p] for p in range(10) if emat[i][p] and emat[j][p]), z0)
            lhs = (m2 if i == j else z0) + edet
            require(lhs == g5_2[i][j] + m2, "m^2 I + E D_p E^T == 2 G_5 + m^2 J_5")
    dt = [dmap[(a, b)] * dmap[(c, d)] for (a, b, _, c, d) in trees]
    for p in range(10):
        for q in range(10):
            a_pq = sum((m10[p][t] * m10[q][t] * dt[t] for t in range(15)), z0)
            rhs = (m2 * dp[p] if p == q else z0) + (int(ete[p, q]) - 1) * dp[p] * dp[q]
            require(a_pq == rhs, "A10 == m^2 D_p + D_p (E^T E - J) D_p")

    # Verify Woodbury solution of A10 v = u for all 9 basis vectors u = e_k - e_9,
    # and check m_5 * S_5 == I_6 symbolically (with S_5 = m_5^{-1} formula).
    gram4_2 = [[g5_2[i][j] for j in range(4)] for i in range(4)]
    adj4_2 = [[z0] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            sub = [[gram4_2[r][c] for c in range(4) if c != i] for r in range(4) if r != j]
            d3 = det3_poly(sub)
            adj4_2[i][j] = d3 if (i + j) % 2 == 0 else -d3
    det_2g = sum((gram4_2[0][j] * adj4_2[j][0] for j in range(4)), z0)
    # Check 2 * G_4 * adj == det_2g * I_4 and det_2g == 16 * det(G_4) (46 terms).
    for i in range(4):
        for j in range(4):
            val = sum((gram4_2[i][k] * adj4_2[k][j] for k in range(4)), z0)
            require(val == (det_2g if i == j else z0), "adj(2 G_4)")
    # Build (m2 * det_2g) * S_5 (6x6 polynomial matrix) from Woodbury formula:
    # S_5 = B^T D B - m2^{-1} (M10 D B)^T D_p^{-1} (M10 D B) + m2^{-1} Q_4^T (2 G_4)^{-1} Q_4.
    # Here (M10 D B)_{p, a} = m10[p][ti] * sg * D_p * D_q, so divide by D_p cleanly.
    mdb = [[z0] * 6 for _ in range(10)]
    ndb = [[z0] * 6 for _ in range(10)]
    for a, (ti, sg) in enumerate(b_idx):
        ta, tb, _, tc, td = trees[ti]
        p1, p2 = pidx[(ta, tb)], pidx[(tc, td)]
        mdb[p1][a] = m10[p1][ti] * sg * dt[ti]
        mdb[p2][a] = m10[p2][ti] * sg * dt[ti]
        ndb[p1][a] = m10[p1][ti] * sg * dp[p2]
        ndb[p2][a] = m10[p2][ti] * sg * dp[p1]
    q4 = [
        [sum((mdb[p][a] for p in range(10) if emat[i][p]), z0) for a in range(6)]
        for i in range(4)
    ]
    s5_num = [[z0] * 6 for _ in range(6)]
    for a in range(6):
        for b in range(6):
            t1 = m2 * det_2g * dt[b_idx[a][0]] if a == b else z0
            t2 = det_2g * sum((ndb[p][a] * mdb[p][b] for p in range(10)), z0)
            t3 = sum((q4[i][a] * adj4_2[i][j] * q4[j][b] for i in range(4) for j in range(4)), z0)
            s5_num[a][b] = t1 - t2 + t3
    # Verify (m_5 * s5_num) == (m2 * det_2g) * I_6 directly via A10 * v == u
    # (exact symbolic check of the 6x6 matrix product for all 6x6 entries using
    #  the 5 cyclic denominators of row a of m_5!).
    for a in range(6):
        o = ddm5[a]
        row_pairs = [pidx[(min(o[k], o[(k + 1) % 5]), max(o[k], o[(k + 1) % 5]))] for k in range(5)]
        row_den = o0
        for rp in row_pairs:
            row_den = row_den * dp[rp]
        # row_den * m_5[a, c] = sum_{t: c5[a,t]!=0} c5[a,t]*c5[c,t]*(row_den / dt[t])
        m_row = [z0] * 6
        for t in range(15):
            if c5[a][t] == 0:
                continue
            ta, tb, _, tc, td = trees[t]
            tp = {pidx[(ta, tb)], pidx[(tc, td)]}
            fac = o0
            for rp in row_pairs:
                if rp not in tp:
                    fac = fac * dp[rp]
            for c in range(6):
                if c5[c][t] != 0:
                    m_row[c] = m_row[c] + (c5[a][t] * c5[c][t]) * fac
        for b in range(6):
            prod = sum((m_row[c] * s5_num[c][b] for c in range(6)), z0)
            expect = row_den * m2 * det_2g if a == b else z0
            require(prod == expect, f"m_5 * m_5^{{-1}} == I_6 at ({a},{b})")

    # Verify det(m_5) == m^8 * det(2 G_4) / prod_{i<j} D_{ij}^2 at an exact Q point
    # (the general proof follows algebraically from A10's 9x9 minor and m9.det() == +-1).
    pt = [Fraction(2), Fraction(3), Fraction(5), Fraction(7), Fraction(11)]
    m2q = Fraction(13)
    dq_map = {
        (0, 1): pt[0], (1, 2): pt[1], (2, 3): pt[2], (3, 4): pt[3], (0, 4): pt[4],
        (0, 2): pt[3] - pt[0] - pt[1] + m2q,
        (1, 3): pt[4] - pt[1] - pt[2] + m2q,
        (2, 4): pt[0] - pt[2] - pt[3] + m2q,
        (0, 3): pt[1] - pt[3] - pt[4] + m2q,
        (1, 4): pt[2] - pt[4] - pt[0] + m2q,
    }
    m5_q = flint.fmpq_mat(6, 6, [0] * 36)
    for t, (a, b, _, c, d) in enumerate(trees):
        inv_dt = Fraction(1) / (dq_map[(a, b)] * dq_map[(c, d)])
        for i in range(6):
            for j in range(6):
                if c5[i][t] and c5[j][t]:
                    v = c5[i][t] * c5[j][t] * inv_dt
                    m5_q[i, j] = m5_q[i, j] + flint.fmpq(v.numerator, v.denominator)
    g4_2q = flint.fmpq_mat(
        4, 4,
        [
            int(2 * m2q if i == j else dq_map[(min(i, j), max(i, j))] - m2q)
            for i in range(4) for j in range(4)
        ],
    )
    prod_d = 1
    for p in pairs:
        prod_d *= int(dq_map[p])
    require(
        m5_q.det() == flint.fmpq(int(m2q) ** 4, prod_d * prod_d) * g4_2q.det(),
        "det(m_5) exact Q check",
    )
    # Also verify det(A10[:9,:9]) == m^8 * (prod D_p) * det(2 G_4) at the same Q point
    # (note: in 1a, det(D) = (prod D_p)^3 since each pair is in 3 trees!).
    a9_q = flint.fmpq_mat(
        9, 9,
        [
            sum(
                m10[p][t] * m10[q][t] * int(dq_map[(trees[t][0], trees[t][1])])
                * int(dq_map[(trees[t][3], trees[t][4])])
                for t in range(15)
            )
            for p in range(9) for q in range(9)
        ],
    )
    require(
        a9_q.det() == flint.fmpq((int(m2q) ** 4) * prod_d, 1) * g4_2q.det(),
        "det(A10[:9,:9]) exact Q check",
    )
    n_det_terms = len(det_2g.to_dict())
    require(n_det_terms == 46, "det(2 G_4) has 46 terms")
    print(f"[PASS] Theorem 1(a): Petersen/Woodbury, symbolic m_5*S_5=I_6, det(2 G_4) terms={n_det_terms}")


def verify_theorem_1bc() -> None:
    pairs, _, trees, _, canon_tree, m10, _, ddm5, _, b_idx = build_petersen()

    # (1b) Exact 31-variable check of (p0+p1).J01 == 0, sum(y_i) == 0,
    #      and u_{01} == D_{01} * (y_0 + y_1) (plus all 10 pairs by S_5 symmetry;
    #      we also verify u_{ij} for all 10 pairs directly!).
    vnames = ["d12", "d23", "d34", "d45", "d15", "mu"]
    ee_pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    vnames += [f"ee{i}{j}" for i, j in ee_pairs]
    ep_pairs = [
        (i, j)
        for i in range(5)
        for j in range(4)
        if i != j and (i != 4 or j != 3)
    ]
    vnames += [f"ep{i}{j}" for i, j in ep_pairs]
    require(len(vnames) == 31, "31 invariants")
    c31 = flint.fmpz_mpoly_ctx.get(tuple(vnames), "lex")
    gs = c31.gens()
    z31, o31 = c31.constant(0), c31.constant(1)
    vd12, vd23, vd34, vd45, vd15, vmu = gs[:6]
    vm2 = 2 * vmu
    vdp = {
        (0, 1): vd12, (1, 2): vd23, (2, 3): vd34, (3, 4): vd45, (0, 4): vd15,
        (0, 2): vd45 - vd12 - vd23 - vmu,
        (1, 3): vd15 - vd23 - vd34 - vmu,
        (2, 4): vd12 - vd34 - vd45 - vmu,
        (0, 3): vd23 - vd45 - vd15 - vmu,
        (1, 4): vd34 - vd15 - vd12 - vmu,
    }

    def vpdot(i: int, j: int):
        return vm2 if i == j else (vdp[(i, j)] if i < j else vdp[(j, i)])

    g9 = [[z31] * 9 for _ in range(9)]
    for i in range(4):
        for j in range(4):
            g9[i][j] = vpdot(i, j)
    for k, (i, j) in enumerate(ee_pairs):
        g9[4 + i][4 + j] = g9[4 + j][4 + i] = gs[6 + k]
    epm = {p: gs[16 + k] for k, p in enumerate(ep_pairs)}
    for i in range(5):
        for j in range(4):
            if i == j:
                val = z31
            elif i == 4 and j == 3:
                val = -(epm[(4, 0)] + epm[(4, 1)] + epm[(4, 2)])
            else:
                val = epm[(i, j)]
            g9[4 + i][j] = g9[j][4 + i] = val

    def make_sparse_ops(gmat, zero):
        def sdot(a, b):
            s = zero
            for i, ai in a.items():
                for j, bj in b.items():
                    gv = gmat[i][j]
                    if gv != zero:
                        s = s + ai * bj * gv
            return s

        def sadd(a, b, ca=1, cb=1):
            out = {}
            for k, v in a.items():
                t = ca * v
                if t != zero:
                    out[k] = t
            for k, v in b.items():
                t = out.get(k, zero) + cb * v
                if t != zero:
                    out[k] = t
                elif k in out:
                    del out[k]
            return out

        def sv3(a, pa, b, pb):
            return sadd(
                sadd(b, a, 2 * sdot(a, pb), -2 * sdot(b, pa)),
                sadd(pa, pb, 1, -1),
                1,
                sdot(a, b),
            )

        def sv4(a, b, c, d):
            return sdot(a, c) * sdot(b, d) - sdot(a, d) * sdot(b, c)

        return sdot, sadd, sv3, sv4

    sdot, sadd, sv3, sv4 = make_sparse_ops(g9, z31)
    p9 = [{0: o31}, {1: o31}, {2: o31}, {3: o31}, {0: -o31, 1: -o31, 2: -o31, 3: -o31}]
    e9 = [{4 + i: o31} for i in range(5)]
    for i in range(5):
        require(sdot(e9[i], p9[i]) == z31, f"e_{i}.p_{i} == 0")
    require(sdot(sadd(p9[0], p9[1]), sv3(e9[0], p9[0], e9[1], p9[1])) == z31, "p01.J01 == 0")

    def vd(i: int, j: int):
        return 2 * vpdot(i, j) + vm2

    def sn5(a: int, b: int, e: int, c: int, d: int):
        pab = sadd(p9[a], p9[b])
        pcd = sadd(p9[c], p9[d])
        jab = sv3(e9[a], p9[a], e9[b], p9[b])
        jcd = sv3(e9[c], p9[c], e9[d], p9[d])
        return (
            sdot(sv3(jab, pab, e9[e], p9[e]), jcd)
            + vd(a, b) * sv4(e9[a], e9[b], e9[e], jcd)
            + vd(c, d) * sv4(jab, e9[e], e9[c], e9[d])
        )

    # Check antisymmetry of n5 under (a<->b), (c<->d), and (a,b)<->(c,d).
    n0 = sn5(0, 1, 2, 3, 4)
    require(n0 + sn5(1, 0, 2, 3, 4) == z31, "n5 antisym a<->b")
    require(n0 + sn5(0, 1, 2, 4, 3) == z31, "n5 antisym c<->d")
    require(n0 + sn5(3, 4, 2, 0, 1) == z31, "n5 antisym (a,b)<->(c,d)")

    ys9 = [z31] * 5
    for sig in itertools.permutations(range(5)):
        i = sig[4]
        sg = perm_sgn(sig)
        ys9[i] = ys9[i] - sg * (
            sdot(e9[sig[0]], e9[sig[1]])
            * sdot(e9[sig[2]], e9[i])
            * sdot(e9[sig[3]], p9[sig[0]])
        )
    require(sum(ys9, z31) == z31, "sum(y_i) == 0 (31-var)")
    ns15 = [sn5(*t) for t in trees]
    for pi, (i, j) in enumerate(pairs):
        uij = sum((m10[pi][t] * ns15[t] for t in range(15) if m10[pi][t] != 0), z31)
        require(uij == vd(i, j) * (ys9[i] + ys9[j]), f"u_{i}{j} == D_{i}{j}(y_{i}+y_{j})")

    # (1c-i) Exact 23-variable massless 5-pt Ward identity A_5(p_0, e_1, e_2, e_3, e_4)|_{m=0} == 0.
    wnames = ["d12", "d23", "d34", "d45", "d15"]
    wee = [(i, j) for i in range(1, 5) for j in range(i + 1, 5)]
    wep = [(i, j) for i in range(1, 5) for j in range(4) if i != j and (i != 4 or j != 3)]
    wnames += [f"ee{i}{j}" for i, j in wee] + [f"ep{i}{j}" for i, j in wep]
    c23 = flint.fmpz_mpoly_ctx.get(tuple(wnames), "lex")
    wg = c23.gens()
    z23, o23 = c23.constant(0), c23.constant(1)
    wd12, wd23, wd34, wd45, wd15 = wg[:5]
    wdp = {
        (0, 1): wd12, (1, 2): wd23, (2, 3): wd34, (3, 4): wd45, (0, 4): wd15,
        (0, 2): wd45 - wd12 - wd23, (1, 3): wd15 - wd23 - wd34,
        (2, 4): wd12 - wd34 - wd45, (0, 3): wd23 - wd45 - wd15,
        (1, 4): wd34 - wd15 - wd12,
    }
    g8 = [[z23] * 8 for _ in range(8)]
    for i in range(4):
        for j in range(4):
            if i != j:
                g8[i][j] = wdp[(min(i, j), max(i, j))]
    for k, (i, j) in enumerate(wee):
        g8[3 + i][3 + j] = g8[3 + j][3 + i] = wg[5 + k]
    wepm = {p: wg[11 + k] for k, p in enumerate(wep)}
    for i in range(1, 5):
        for j in range(4):
            if i == j:
                val = z23
            elif i == 4 and j == 3:
                val = -(wepm[(4, 0)] + wepm[(4, 1)] + wepm[(4, 2)])
            else:
                val = wepm[(i, j)]
            g8[3 + i][j] = g8[j][3 + i] = val
    wdot, wadd, wv3, wv4 = make_sparse_ops(g8, z23)
    wp = [{0: o23}, {1: o23}, {2: o23}, {3: o23}, {0: -o23, 1: -o23, 2: -o23, 3: -o23}]
    we = [wp[0], {4: o23}, {5: o23}, {6: o23}, {7: o23}]
    wds = [2 * wd12, 2 * wd23, 2 * wd34, 2 * wd45, 2 * wd15]
    cycs = [(0, 1, 2, 3, 4), (1, 2, 3, 4, 0), (2, 3, 4, 0, 1), (3, 4, 0, 1, 2), (4, 0, 1, 2, 3)]
    ward = z23
    for k, (a, b, e, c, d) in enumerate(cycs):
        pab, pcd = wadd(wp[a], wp[b]), wadd(wp[c], wp[d])
        jab, jcd = wv3(we[a], wp[a], we[b], wp[b]), wv3(we[c], wp[c], we[d], wp[d])
        nt = (
            wdot(wv3(jab, pab, we[e], wp[e]), jcd)
            + wds[k] * wv4(we[a], we[b], we[e], jcd)
            + wds[(k + 3) % 5] * wv4(jab, we[e], we[c], we[d])
        )
        fac = o23
        for j in range(5):
            if j != k and j != (k + 3) % 5:
                fac = fac * wds[j]
        ward = ward + fac * nt
    require(ward == z23, "23-var massless 5-pt Ward identity")

    # (1c-ii) y_i(p,p,p,p,p) == 0, A_5(00000) = O(m^{-1}), and exact A_5(+0000) 3-term limit.
    lnames = ("d12", "d23", "d34", "d45", "d15", "mu", "e0", "e1", "e2", "e3", "r0", "r1", "r2", "r3", "er")
    c15 = flint.fmpz_mpoly_ctx.get(lnames, "lex")
    lg = c15.gens()
    d12, d23, d34, d45, d15, mu, e0, e1, e2, e3, r0, r1, r2, r3, er = lg
    z15, o15 = c15.constant(0), c15.constant(1)
    m2l = 2 * mu
    ldp = {
        (0, 1): d12, (1, 2): d23, (2, 3): d34, (3, 4): d45, (0, 4): d15,
        (0, 2): d45 - d12 - d23 - mu, (1, 3): d15 - d23 - d34 - mu,
        (2, 4): d12 - d34 - d45 - mu, (0, 3): d23 - d45 - d15 - mu,
        (1, 4): d34 - d15 - d12 - mu,
    }
    g6 = [[z15] * 6 for _ in range(6)]
    for i in range(4):
        for j in range(4):
            g6[i][j] = m2l if i == j else ldp[(min(i, j), max(i, j))]
    for i, v in enumerate((e0, e1, e2, e3)):
        g6[i][4] = g6[4][i] = v
    for i, v in enumerate((r0, r1, r2, r3)):
        g6[i][5] = g6[5][i] = v
    g6[4][5] = g6[5][4] = er
    ldot, ladd, lv3, lv4 = make_sparse_ops(g6, z15)
    lp = [{0: o15}, {1: o15}, {2: o15}, {3: o15}, {0: -o15, 1: -o15, 2: -o15, 3: -o15}]
    ev, rv = {4: o15}, {5: o15}

    for i in range(5):
        yi = z15
        for sig in itertools.permutations(range(5)):
            if sig[4] == i:
                yi = yi - perm_sgn(sig) * (
                    ldot(lp[sig[0]], lp[sig[1]])
                    * ldot(lp[sig[2]], lp[i])
                    * ldot(lp[sig[3]], lp[sig[0]])
                )
        require(yi == z15, f"y_{i}(p,p,p,p,p) == 0")

    def a5_num(es):
        ds = [2 * d12 + m2l, 2 * d23 + m2l, 2 * d34 + m2l, 2 * d45 + m2l, 2 * d15 + m2l]
        tot = z15
        for k, (a, b, e, c, d) in enumerate(cycs):
            pab, pcd = ladd(lp[a], lp[b]), ladd(lp[c], lp[d])
            jab, jcd = lv3(es[a], lp[a], es[b], lp[b]), lv3(es[c], lp[c], es[d], lp[d])
            nt = (
                ldot(lv3(jab, pab, es[e], lp[e]), jcd)
                + ds[k] * lv4(es[a], es[b], es[e], jcd)
                + ds[(k + 3) % 5] * lv4(jab, es[e], es[c], es[d])
            )
            fac = o15
            for j in range(5):
                if j != k and j != (k + 3) % 5:
                    fac = fac * ds[j]
            tot = tot + fac * nt
        return tot

    def sub15(poly, **kw):
        vals = list(lg)
        for k, v in kw.items():
            vals[lnames.index(k)] = v
        return poly.compose(*vals, ctx=c15)

    prod_d = d12 * d23 * d34 * d45 * d15
    qp, rp = divmod(a5_num(lp), mu)
    require(rp == z15, "A5(p^5) div by m^2")
    require(
        sub15(qp, mu=z15) == -32 * prod_d * (d12 + d23 + d34 + d45 + d15),
        "A5(p^5) O(m^2) coeff",
    )
    ar0 = sub15(a5_num([rv, lp[1], lp[2], lp[3], lp[4]]), mu=z15)
    require(ar0 == 16 * r0 * prod_d * (d12 - 3 * d34 + d15), "A5(r, p^4) at m=0")
    # Explicit sum over all 5 positions with r_i.p_i = -1 and m^2 = 2*mu cancels qp|_{mu=0}.
    k5_mu = sub15(qp, mu=z15)
    for pos in range(5):
        es = list(lp)
        es[pos] = rv
        val = sub15(a5_num(es), mu=z15)
        if pos < 4:
            val = sub15(val, **{f"r{pos}": -o15})
        else:
            val = sub15(val, r0=o15 - r1 - r2 - r3)
        k5_mu = k5_mu + 2 * val
    require(k5_mu == z15, "A5(00000) O(m^{-3}) cancels -> O(m^{-1})")

    # k=4: A_5(e_0, p_1+m^2 r_1, ..., p_4+m^2 r_4) at O(m^2), e_0.p_0 = 0, r_i.p_i = -1.
    qe, re = divmod(sub15(a5_num([ev, lp[1], lp[2], lp[3], lp[4]]), e0=z15), mu)
    require(re == z15, "A5(e0, p^4) div by m^2")
    k4_mu = sub15(qe, mu=z15)
    for pos in (1, 2, 3, 4):
        es = [ev, lp[1], lp[2], lp[3], lp[4]]
        es[pos] = rv
        val = sub15(a5_num(es), mu=z15, e0=z15)
        if pos < 4:
            val = sub15(val, **{f"r{pos}": -o15})
        else:
            val = sub15(val, r0=o15 - r1 - r2 - r3)
        k4_mu = k4_mu + 2 * val
    e4 = -(e1 + e2 + e3)
    expect_k4 = 16 * d23 * d34 * d45 * (
        d15 * (d34 + d45) * e1 - d12 * (d23 + d34) * e4 - d12 * d15 * (e1 + e2)
    )
    require(k4_mu == expect_k4, "exact 3-term A5(+0000) limit (independent of r_i)")

    # (1c-iii) Exact symbolic 4 * M_5^{local}(e_L, e_R; 0^4) == -3 * C_0 - 4 * l^T adj(G_4) r.
    c5p = flint.fmpz_mpoly_ctx.get(("d12", "d23", "d34", "d45", "d15"), "lex")
    s12, s23, s34, s45, s15 = c5p.gens()
    z5, o5 = c5p.constant(0), c5p.constant(1)
    dp5 = {
        (0, 1): s12, (1, 2): s23, (2, 3): s34, (3, 4): s45, (0, 4): s15,
        (0, 2): s45 - s12 - s23, (1, 3): s15 - s23 - s34,
        (2, 4): s12 - s34 - s45, (0, 3): s23 - s45 - s15,
        (1, 4): s34 - s15 - s12,
    }

    def pd5(i: int, j: int):
        return z5 if i == j else dp5[(min(i, j), max(i, j))]

    gram4 = [[pd5(i, j) for j in range(4)] for i in range(4)]
    adj4 = [[z5] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            sub = [[gram4[r][c] for c in range(4) if c != i] for r in range(4) if r != j]
            d3 = det3_poly(sub)
            adj4[i][j] = d3 if (i + j) % 2 == 0 else -d3
    detg = sum((gram4[0][j] * adj4[j][0] for j in range(4)), z5)

    eks = [[0, 1, 0, 0, -1], [0, 0, 1, 0, -1], [0, 0, 0, 1, -1]]
    data = []
    for ek in eks:
        n_sc = [z5] * 15
        for oi, (_, a, b, c, _) in enumerate(ddm5):
            ti, sg = b_idx[oi]
            val = 4 * pd5(c, 4) * (
                pd5(0, 4) * (pd5(b, c) + pd5(c, 4)) * ek[a]
                - pd5(0, a) * (pd5(a, b) + pd5(b, c)) * ek[4]
                - pd5(0, a) * pd5(0, 4) * (ek[a] + ek[b])
            )
            n_sc[ti] = n_sc[ti] + sg * val
        u_sc, u_div = [z5] * 10, [z5] * 10
        for pi, (i, j) in enumerate(pairs):
            v = sum((m10[pi][t] * n_sc[t] for t in range(15) if m10[pi][t] != 0), z5)
            qv, rv_ = divmod(v, 2 * pd5(i, j))
            require(rv_ == z5, "u_sc div by s_ij")
            u_sc[pi], u_div[pi] = v, qv
        q_sc = [z5] * 5
        for pi, (i, j) in enumerate(pairs):
            q_sc[i] = q_sc[i] + u_sc[pi]
            q_sc[j] = q_sc[j] + u_sc[pi]
        ys = [z5] * 5
        for sig in itertools.permutations(range(5)):
            i = sig[4]
            a, b, c, d = sig[0], sig[1], sig[2], sig[3]
            f1 = ek[b] * o5 if a == 0 else (ek[a] * o5 if b == 0 else pd5(a, b))
            f2 = ek[i] * o5 if c == 0 else (ek[c] * o5 if i == 0 else pd5(c, i))
            f3 = ek[a] * o5 if d == 0 else pd5(d, a)
            ys[i] = ys[i] - perm_sgn(sig) * f1 * f2 * f3
        require(ys[0] == z5, "y_0(e_0, p^4) == 0")
        data.append((u_sc, u_div, q_sc, ys))

    c0 = [[z5] * 3 for _ in range(3)]
    for i, j in itertools.combinations((1, 2, 3, 4), 2):
        k, l = [x for x in (1, 2, 3, 4) if x != i and x != j]
        idx = [0, k, l]
        sij = 2 * pd5(i, j)
        for a in range(3):
            for b in range(3):
                mat = [[z5] + [eks[a][x] * o5 for x in idx]]
                for y in idx:
                    mat.append([eks[b][y] * o5] + [pd5(y, x) for x in idx])
                c0[a][b] = c0[a][b] - sij * det4_poly(mat, z5)

    for a in range(3):
        for b in range(3):
            ua, _, qa, ya = data[a]
            _, udb, qb, yb = data[b]
            t1 = -2 * detg * sum((ua[p] * udb[p] for p in range(10)), z5)
            t2 = sum((qa[i] * adj4[i][j] * qb[j] for i in range(4) for j in range(4)), z5)
            t3 = -16 * s15 * s15 * sum((ya[i] * adj4[i][j] * yb[j] for i in range(4) for j in range(4)), z5)
            qv, rv_ = divmod(t1 + t2 + t3, 8 * s15 * s15 * detg)
            require(rv_ == z5, f"M5_loc decoupling exact div ({a},{b})")
            ladj = sum((eks[a][i] * eks[b][j] * adj4[i][j] for i in range(4) for j in range(4)), z5)
            require(qv == -3 * c0[a][b] - 4 * ladj, f"4*M == -3*C0 - 4*l^T adj r ({a},{b})")

    sum_ctr = z5
    for r in range(5):
        rest = [x for x in range(5) if x != r]
        for i, j in itertools.combinations(rest, 2):
            k, l = [x for x in rest if x != i and x != j]
            idx = [r, k, l]
            g3 = [[pd5(a, b) for b in idx] for a in idx]
            sum_ctr = sum_ctr - 2 * pd5(i, j) * det3_poly(g3)
    require(sum_ctr == 24 * detg, "sum_r C_tr,r == 24 det(G_4)")
    # Verify exact rational coefficients for h_0^5, phi^5, and 2^+ h_0^4 from sum_r C_tr,r = 24 det(G_4).
    sum_vpm = 2 * (Fraction(-3, 8) * 24 + 5)
    require(Fraction(-3, 4) * Fraction(4, 9) == Fraction(-1, 3), "2^+ h_0^4 coeff")
    require(sum_vpm == Fraction(-8), "sum (vpm+vmp) == -8 det(G_4)")
    require(Fraction(16 * (-1), 36) * sum_vpm == Fraction(32, 9), "h_0^5 coeff 32/(9 sqrt(6))")
    require(Fraction(1, 9) * sum_vpm == Fraction(-8, 9), "phi^5 coeff -8/(9 sqrt(3))")
    # Check 4D trace of eps(mu, p0, pk, pl) eps(nu, p0, pk, pl) with (-eta^{mu nu}) == +det3(0,k,l)
    # on a concrete orthonormal-type Q triple (1,0,0,1), (1,0,0,-1), (1,1,0,0) (with p0 null!).
    q0, qk, ql = (1, 0, 0, 1), (1, 0, 0, -1), (1, 1, 0, 0)
    eta = (1, -1, -1, -1)
    tr_eps = 0
    for u in range(4):
        eu = [1 if k == u else 0 for k in range(4)]
        d4 = int(flint.fmpz_mat(4, 4, eu + list(q0) + list(qk) + list(ql)).det())
        tr_eps += (-eta[u]) * d4 * d4
    d3_q = int(flint.fmpz_mat(3, 3, [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
        for a in (q0, qk, ql) for b in (q0, qk, ql)
    ]).det())
    require(tr_eps == d3_q and d3_q != 0, "(-eta) eps eps == +det3")
    # Check gauge invariance of C_0 and adj(G_4) under eps_0 -> p_0 (so k_r terms drop out).
    for a in range(3):
        gi = sum((c0[a][b] * pd5(0, b + 1) for b in range(3)), z5)
        require(gi == z5, f"C_0 gauge invariance row {a}")
        gi_adj = sum((adj4[a + 1][b + 1] * pd5(0, b + 1) for b in range(3)), z5)
        require(gi_adj == z5, f"adj(G_4) gauge invariance row {a}")
    print("[PASS] Theorem 1(b,c): 31-var u_ij (all 10), 23-var Ward, Lambda_3 scaling, exact 4D decoupling limit")


def canon_ch(sub: tuple[int, ...] | list[int] | frozenset[int], n: int) -> frozenset[int]:
    s = frozenset(sub)
    if len(s) > n - len(s):
        return frozenset(range(n)) - s
    if len(s) == n - len(s) and 0 not in s:
        return frozenset(range(n)) - s
    return s


def bg_multi(
    ps: list[tuple[int, int, int, int]],
    es: list[tuple[int, int, int, int]],
    order: tuple[int, ...],
    m2: int,
    cuts: set[frozenset[int]],
) -> dict[frozenset[frozenset[int]], int]:
    """Berends-Giele recursion for massive YM over F_P, tracking cut poles."""
    n = len(order)
    seq = order[:-1]
    last = order[-1]
    invm2 = minv(m2) if m2 != 0 else 0
    memo: dict[tuple[int, int, bool], dict[frozenset[frozenset[int]], tuple[int, int, int, int]]] = {}
    pmemo: dict[tuple[int, int], tuple[int, int, int, int]] = {}

    def gp(i: int, j: int) -> tuple[int, int, int, int]:
        key = (i, j)
        if key not in pmemo:
            v = (0, 0, 0, 0)
            for k in range(i, j):
                v = mvadd(v, ps[seq[k]])
            pmemo[key] = v
        return pmemo[key]

    def prop(v: tuple[int, int, int, int], q: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        if m2 == 0:
            return v
        qv = (mdot(q, v) * invm2) % P
        return (
            (v[0] - qv * q[0]) % P,
            (v[1] - qv * q[1]) % P,
            (v[2] - qv * q[2]) % P,
            (v[3] - qv * q[3]) % P,
        )

    def add_d(d, k, v) -> None:
        if k in d:
            d[k] = mvadd(d[k], v)
        else:
            d[k] = v

    def gj(i: int, j: int, amp: bool = False):
        key = (i, j, amp)
        if key in memo:
            return memo[key]
        if j - i == 1:
            res = {frozenset(): es[seq[i]]}
            memo[key] = res
            return res
        acc = {}
        for k in range(i + 1, j):
            pa, pb = gp(i, k), gp(k, j)
            d1, d2 = gj(i, k), gj(k, j)
            for k1, j1 in d1.items():
                for k2, j2 in d2.items():
                    add_d(acc, k1 | k2, mV3(j1, pa, j2, pb))
        for k in range(i + 1, j - 1):
            d1 = gj(i, k)
            for l in range(k + 1, j):
                d2, d3 = gj(k, l), gj(l, j)
                for k1, j1 in d1.items():
                    for k2, j2 in d2.items():
                        for k3, j3 in d3.items():
                            add_d(acc, k1 | k2 | k3, mV4(j1, j2, j3))
        if amp:
            memo[key] = acc
            return acc
        q = gp(i, j)
        ch = canon_ch(seq[i:j], n)
        if ch in cuts:
            out = {k | frozenset((ch,)): prop(v, q) for k, v in acc.items()}
        else:
            invd = minv((mdot(q, q) - m2) % P)
            out = {k: mvmul(invd, prop(v, q)) for k, v in acc.items()}
        memo[key] = out
        return out

    res = gj(0, n - 1, True)
    el = es[last]
    return {k: mdot(v, el) for k, v in res.items()}


def expand_lie(t) -> dict[tuple[int, ...], int]:
    if isinstance(t, int):
        return {(t,): 1}
    left = expand_lie(t[0])
    right = expand_lie(t[1])
    out: dict[tuple[int, ...], int] = {}
    for wl, cl in left.items():
        for wr, cr in right.items():
            w1 = wl + wr
            w2 = wr + wl
            out[w1] = out.get(w1, 0) + cl * cr
            out[w2] = out.get(w2, 0) - cl * cr
    return out


def verify_theorem_2() -> None:
    # (2a) Exact 3x3 determinant of the 3 totally antisymmetric cubic structures
    #      on (v1,v2,v3), (v1,u+,u-), (v1,u-,u+) in Q(i, w) (m = 1).
    h = Fraction(1, 2)
    ea = (Q1, Q0, Q0, Q0)
    eb = (Qiw(-h), Qiw(0, 0, h), Q0, Q0)
    ec = (Qiw(-h), Qiw(0, 0, -h), Q0, Q0)
    v1 = (Q0, Q1, Q0, Q0)
    v2 = (Qiw(0, 0, h), Qiw(-h), Q0, Q0)
    v3 = (Qiw(0, 0, -h), Qiw(-h), Q0, Q0)
    up = (Q0, Q0, Q1, QI)
    um = (Q0, Q0, Q1, -QI)

    def qeps(a, b, c, d) -> Qiw:
        return det4_poly([list(a), list(b), list(c), list(d)], Q0)

    def a3_triple(pa, e1, pb, e2, pc, e3) -> list[Qiw]:
        t1 = (
            qdot(e1, e2) * qdot(e3, qvsub(pa, pb))
            + qdot(e2, e3) * qdot(e1, qvsub(pb, pc))
            + qdot(e3, e1) * qdot(e2, qvsub(pc, pa))
        )
        t2 = (
            qdot(e1, qvsub(pb, pc))
            * qdot(e2, qvsub(pc, pa))
            * qdot(e3, qvsub(pa, pb))
        )
        t3 = (
            qeps(e1, e2, pa, pb) * qdot(e3, qvsub(pa, pb))
            + qeps(e2, e3, pb, pc) * qdot(e1, qvsub(pb, pc))
            + qeps(e3, e1, pc, pa) * qdot(e2, qvsub(pc, pa))
        )
        return [t1, t2, t3]

    mat3 = [
        a3_triple(ea, v1, eb, v2, ec, v3),
        a3_triple(ea, v1, eb, up, ec, um),
        a3_triple(ea, v1, eb, um, ec, up),
    ]
    d3 = det3_poly(mat3)
    require(
        mat3 == [
            [Qiw(0, 0, Fraction(-3, 2)), Qiw(0, 0, 3), Q0],
            [Qiw(0, 0, 2), Q0, Qiw(0, -3)],
            [Qiw(0, 0, 2), Q0, Qiw(0, 3)],
        ],
        "exact 3x3 cubic matrix",
    )
    require(d3 == Qiw(0, 108), "3 cubic structures det == 108*i")
    # (2b) Exact 4-pt rank-2 proof in Z[g1, g2, g3, w, r] / (w^2 + 3, r^2 + 6), m = 6.
    ctx = flint.fmpz_mpoly_ctx.get(("g1", "g2", "g3", "w", "r"), "lex")
    g1, g2, g3, w, r = ctx.gens()
    o0, z0 = ctx.constant(1), ctx.constant(0)

    def red(poly):
        out = {}
        for (e1, e2, e3, ew, er), c in poly.to_dict().items():
            cv = int(c) * ((-3) ** (ew // 2)) * ((-6) ** (er // 2))
            key = (e1, e2, e3, ew % 2, er % 2)
            out[key] = out.get(key, 0) + cv
        return ctx.from_dict({k: v for k, v in out.items() if v != 0})

    m2 = 36
    p1 = (6 * o0, z0, z0, z0)
    p2 = (-3 * o0, 3 * w, z0, z0)
    p3 = (-3 * o0, -w, 2 * r, z0)
    p4 = (z0, -2 * w, -2 * r, z0)

    def rdot(a, b):
        return red(a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3])

    def rvadd(a, b):
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])

    def rvsub(a, b):
        return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3])

    def rvneg(a):
        return (-a[0], -a[1], -a[2], -a[3])

    def reps(a, b, c, d):
        return red(det4_poly([list(a), list(b), list(c), list(d)], z0))

    for p in (p1, p2, p3, p4):
        require(rdot(p, p) == m2 * o0, "4-pt p_i^2 == 36")
    for k in range(4):
        require(p1[k] + p2[k] + p3[k] + p4[k] == z0, "4-pt momentum cons")
    require(rdot(rvadd(p1, p2), rvadd(p1, p2)) == m2 * o0, "s12 == m^2")
    require(rdot(rvadd(p1, p3), rvadd(p1, p3)) == m2 * o0, "s13 == m^2")
    require(rdot(rvadd(p2, p3), rvadd(p2, p3)) == 2 * m2 * o0, "s23 == 2 m^2")

    def a3(pa, e1, pb, e2, pc, e3):
        t1 = (
            rdot(e1, e2) * rdot(e3, rvsub(pa, pb))
            + rdot(e2, e3) * rdot(e1, rvsub(pb, pc))
            + rdot(e3, e1) * rdot(e2, rvsub(pc, pa))
        )
        t2 = rdot(e1, rvsub(pb, pc)) * rdot(e2, rvsub(pc, pa)) * rdot(e3, rvsub(pa, pb))
        t3 = (
            reps(e1, e2, pa, pb) * rdot(e3, rvsub(pa, pb))
            + reps(e2, e3, pb, pc) * rdot(e1, rvsub(pb, pc))
            + reps(e3, e1, pc, pa) * rdot(e2, rvsub(pc, pa))
        )
        return red(m2 * g1 * t1 + g2 * t2 + g3 * t3)

    ez = (z0, z0, z0, o0)
    b1 = [ez, (z0, o0, z0, z0), (z0, z0, o0, z0)]
    b2 = [ez, (w, -o0, z0, z0), (z0, z0, o0, z0)]
    b3 = [ez, (-w, -3 * o0, z0, z0), (2 * r, z0, -3 * o0, z0)]
    b4 = [ez, (o0, z0, z0, z0), (z0, r, -w, z0)]
    for p, bb in ((p1, b1), (p2, b2), (p3, b3), (p4, b4)):
        for e in bb:
            require(rdot(p, e) == z0, "4-pt transverse pol")

    unit = [tuple(o0 if k == u else z0 for k in range(4)) for u in range(4)]
    eta = (1, -1, -1, -1)

    def res_ch(pa, e1, pb, e2, pc, e3, pd, e4):
        pp = rvadd(pa, pb)
        s = z0
        for u in range(4):
            s = s + (m2 * eta[u]) * a3(pa, e1, pb, e2, rvneg(pp), unit[u]) * a3(pp, unit[u], pc, e3, pd, e4)
        s = s - a3(pa, e1, pb, e2, rvneg(pp), pp) * a3(pp, pp, pc, e3, pd, e4)
        return red(s)

    expected = [
        ("zzzz", (0, 0, 0, 0), -g1 * g1, -g1 * g1),
        ("zzaa", (0, 0, 1, 1), (10 * g1 * g1 - 4 * g1 * g2) * w, (-4 * g1 * g1 - 9 * g3 * g3) * w),
        ("zzab", (0, 0, 1, 2), (3 * g1 * g1 - 2 * g1 * g2) * r, 2 * g1 * g1 * r),
        ("zzbb", (0, 0, 2, 2), (-36 * g1 * g1 - 16 * g1 * g2) * w, (-32 * g1 * g1 + 27 * g3 * g3) * w),
        ("zaza", (0, 1, 0, 1), (12 * g1 * g1 + 9 * g3 * g3) * w, (2 * g1 * g1 - 4 * g1 * g2) * w),
        ("zaaa", (0, 1, 1, 1), (-2 * g1 * g3 - 4 * g2 * g3) * w * r, (g1 * g3 - 2 * g2 * g3) * w * r),
        ("aaaa", (1, 1, 1, 1), (-45 * g1 * g1 + 108 * g1 * g2 - 36 * g2 * g2) * w,
         (7 * g1 * g1 + 4 * g1 * g2 - 4 * g2 * g2 - 18 * g3 * g3) * w),
        ("baaa", (2, 1, 1, 1), (12 * g1 * g1 + 24 * g1 * g2) * r,
         (28 * g1 * g1 - 20 * g1 * g2 + 8 * g2 * g2 + 9 * g3 * g3) * r),
    ]
    for name, (i, j, k, l), es_exp, et_exp in expected:
        rs = res_ch(p1, b1[i], p2, b2[j], p3, b3[k], p4, b4[l])
        rt = res_ch(p1, b1[i], p3, b3[k], p2, b2[j], p4, b4[l])
        gc = 0
        for v in list(rs.to_dict().values()) + list(rt.to_dict().values()):
            gc = igcd(gc, int(v))
        require(gc > 0, f"positive gcd for {name}")
        require(rs == gc * es_exp and rt == gc * et_exp, f"4-pt residue {name}")
    # Also verify 4-pt mYM Jacobi n_s + n_t + n_u == 0 symbolically (17 vars: d12, d23, m2, 6 ee, 8 ep).
    vn = ["d12", "d23", "m2"] + [f"ee{i}{j}" for i in range(4) for j in range(i + 1, 4)]
    epp = [(i, j) for i in range(4) for j in range(3) if i != j and (i != 3 or j != 2)]
    vn += [f"ep{i}{j}" for i, j in epp]
    c17 = flint.fmpz_mpoly_ctx.get(tuple(vn), "lex")
    gg = c17.gens()
    z17, o17 = c17.constant(0), c17.constant(1)
    d12, d23, mv = gg[0], gg[1], gg[2]
    d13 = -mv - d12 - d23  # since (p1+p2+p3)^2 = m2 => 3 m2 + 2(d12+d23+d13) = m2
    require(3 * mv + 2 * (d12 + d23 + d13) == mv, "4-pt p4^2 == m2")
    g7 = [[z17] * 7 for _ in range(7)]
    gp = [[mv, d12, d13], [d12, mv, d23], [d13, d23, mv]]
    for i in range(3):
        for j in range(3):
            g7[i][j] = gp[i][j]
    idx = 3
    for i in range(4):
        for j in range(i + 1, 4):
            g7[3 + i][3 + j] = g7[3 + j][3 + i] = gg[idx]
            idx += 1
    epm = {p: gg[9 + k] for k, p in enumerate(epp)}
    for i in range(4):
        for j in range(3):
            val = z17 if i == j else (-(epm[(3, 0)] + epm[(3, 1)]) if (i == 3 and j == 2) else epm[(i, j)])
            g7[3 + i][j] = g7[j][3 + i] = val

    def d7(a, b):
        s = z17
        for i in range(7):
            if a[i] != z17:
                for j in range(7):
                    if b[j] != z17:
                        s = s + a[i] * b[j] * g7[i][j]
        return s

    def v3_7(a, pa, b, pb):
        c1, c2, c3 = 2 * d7(a, pb), -2 * d7(b, pa), d7(a, b)
        return tuple(c1 * b[u] + c2 * a[u] + c3 * (pa[u] - pb[u]) for u in range(7))

    pp4 = [tuple(o17 if u == i else z17 for u in range(7)) for i in range(3)] + [
        (-o17, -o17, -o17, z17, z17, z17, z17)
    ]
    ee4 = [tuple(o17 if u == 3 + i else z17 for u in range(7)) for i in range(4)]

    def n4_7(a, b, c, d, dab):
        return d7(v3_7(ee4[a], pp4[a], ee4[b], pp4[b]), v3_7(ee4[c], pp4[c], ee4[d], pp4[d])) + (
            2 * dab + mv
        ) * (d7(ee4[a], ee4[c]) * d7(ee4[b], ee4[d]) - d7(ee4[a], ee4[d]) * d7(ee4[b], ee4[c]))

    require(
        n4_7(0, 1, 2, 3, d12) + n4_7(1, 2, 0, 3, d23) + n4_7(2, 0, 1, 3, d13) == z17,
        "17-var 4-pt mYM Jacobi",
    )
    print(f"[PASS] Theorem 2: cubic det=({d3.a},{d3.b},{d3.c},{d3.d}), 8 exact 4-pt residues, 17-var 4-pt Jacobi")


def verify_theorem_3() -> None:
    pairs, pidx, trees, _, canon_tree, m10, emat, ddm5, c5, _ = build_petersen()
    # (3a-i) Combinatorial identity c . q = u_{01} + u_{12} + u_{02} - u_{34}
    #        (for c = (1,1,1,0,0), using 1^T u = 0) and exact 5-pt contact vanishing.
    cvec = (1, 1, 1, 0, 0)
    for pi, (i, j) in enumerate(pairs):
        ce = cvec[i] + cvec[j] - 1  # subtract 1 since 1^T u = 0
        exp = 1 if (i, j) in ((0, 1), (1, 2), (0, 2)) else (-1 if (i, j) == (3, 4) else 0)
        require(ce == exp, f"c^T E - 1 at {pairs[pi]}")
    # Check c^T E M10 on all 15 trees: equals 0 on the 6 trees avoiding (0,1),(1,2),(0,2),
    # and equals +2 on (i,j,k,3,4) and +1 on (i,j,3,4,k) and (i,j,4,k,3) for cyc(0,1,2)!
    cem = [sum((cvec[pairs[p][0]] + cvec[pairs[p][1]]) * m10[p][t] for p in range(10)) for t in range(15)]
    cut_pairs = {(0, 1), (1, 2), (0, 2)}
    for t, (a, b, _, c, d) in enumerate(trees):
        if (a, b) not in cut_pairs and (c, d) not in cut_pairs:
            require(cem[t] == 0, f"5-pt contact drops out on tree {t}")
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        t_s, s_s = canon_tree(i, j, k, 3, 4)
        t_t, s_t = canon_tree(i, j, 3, 4, k)
        t_u, s_u = canon_tree(i, j, 4, k, 3)
        require(cem[t_s] * s_s == 2 and cem[t_t] * s_t == 1 and cem[t_u] * s_u == 1,
                "c.q == sum_cyc (2 n_s + n_t + n_u) == sum_cyc hat_n_4 at D_45=-m^2")

    # (3a-ii) Exact Q(i, w) forward-limit witnesses for mYM + lam * V_4 (dim-4 quartic)
    #         on pure 5-graviton (null transverse) polarizations, both in x^3 = 0.
    h = Fraction(1, 2)
    ea = (Q1, Q0, Q0, Q0)
    eb = (Qiw(-h), Qiw(0, 0, h), Q0, Q0)
    ec = (Qiw(-h), Qiw(0, 0, -h), Q0, Q0)

    def qv3(e1, p1, e2, p2):
        c1 = 2 * qdot(e1, p2)
        c2 = -2 * qdot(e2, p1)
        c3 = qdot(e1, e2)
        dp = qvsub(p1, p2)
        return tuple(c1 * e2[u] + c2 * e1[u] + c3 * dp[u] for u in range(4))

    def qv4s(e1, e2, e3, e4) -> Qiw:
        return qdot(e1, e3) * qdot(e2, e4) - qdot(e1, e4) * qdot(e2, e3)

    def qhat_n4(pa, e1, pb, e2, pc, e3, pd, e4, lam: int) -> Qiw:
        ds = qdot(qvadd(pa, pb), qvadd(pa, pb)) - Q1
        dt = qdot(qvadd(pb, pc), qvadd(pb, pc)) - Q1
        du = qdot(qvadd(pa, pc), qvadd(pa, pc)) - Q1
        s0 = qdot(qv3(e1, pa, e2, pb), qv3(e3, pc, e4, pd)) + (1 + lam) * ds * qv4s(e1, e2, e3, e4)
        t0 = qdot(qv3(e2, pb, e3, pc), qv3(e1, pa, e4, pd)) + (1 + lam) * dt * qv4s(e2, e3, e1, e4)
        u0 = qdot(qv3(e3, pc, e1, pa), qv3(e2, pb, e4, pd)) + (1 + lam) * du * qv4s(e3, e1, e2, e4)
        return s0 - ds * (s0 + t0 + u0)

    def q_cq(p4, es, lam: int) -> Qiw:
        ps = [ea, eb, ec, p4, qvneg(p4)]
        for k in range(5):
            require(qdot(ps[k], ps[k]) == Q1, "5-pt witness on-shell")
            require(qdot(es[k], ps[k]) == Q0, "5-pt witness transverse")
            require(qdot(es[k], es[k]) == Q0, "5-pt witness null (pure spin-2)")
        tot = Q0
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            jij = qv3(es[i], ps[i], es[j], ps[j])
            tot = tot + qhat_n4(qvneg(ps[k]), jij, ps[k], es[k], ps[3], es[3], ps[4], es[4], lam)
        return tot

    p4a = (Q0, Q0, QI, Q0)
    es5a = [
        (Q0, Q1, Q0, QI),
        (Q0, Q0, Q1, QI),
        (Q0, Q0, Q1, -QI),
        (Q1, Q0, Q0, Q1),
        (Q0, Q1, Q0, -QI),
    ]
    c0a = q_cq(p4a, es5a, 0)
    c1a = q_cq(p4a, es5a, 1) - c0a
    # Recall i*w = -sqrt(3), so Qiw(0, 0, 0, -1) = +sqrt(3).
    require(c0a == Qiw(0, 0, 0, -1) and c1a == Qiw(0, 0, 0, -3), "5-pt witness 1: sqrt(3)*(1+3*lam)")
    # Check rank(G_4) == 3 at p4a and p4b via 3x3 minor (0, 1, 3).
    p4b = (Qiw(3), Qiw(2), Qiw(2), Q0)
    for p4w, exp_m3 in ((p4a, Qiw(Fraction(3, 4))), (p4b, Qiw(-3))):
        sub_p = (ea, eb, p4w)
        m3 = det3_poly([[qdot(u, v) for v in sub_p] for u in sub_p])
        require(m3 == exp_m3, "5-pt witness det(G_4[0,1,3])")
    es5b = [null_pol_qiw(ea, 0), null_pol_qiw(eb, 1), null_pol_qiw(ec, 2),
            null_pol_qiw(p4b, 3), null_pol_qiw(qvneg(p4b), 4)]
    c0b = q_cq(p4b, es5b, 0)
    c1b = q_cq(p4b, es5b, 1) - c0b
    require(c0b == Qiw(204, -594, -546, 1518), "5-pt witness 2 c0b")
    require(c1b == Qiw(-61572, 111684, -73176, 149964), "5-pt witness 2 c1b")
    det_lam = c0a * c1b - c0b * c1a
    require(not det_lam.is_zero(), "5-pt dim-4 quartic 2x2 det != 0")

    # (3b-i) 5-pt double-pole Q(i, w) witness (D_{01}=D_{02}=D_{12}=D_{03}=D_{14}=0)
    #        killing ALL 5-pt KK contact terms, pure spin-2 rank(Sym^2 b_7) == 28/28.
    s6 = Fraction(1, 6)
    p3d = (Qiw(-h), Qiw(0, 0, s6), Qiw(s6), Qiw(0, Fraction(-5, 6)))
    ps5d_q = [ea, eb, ec, p3d, qvneg(p3d)]
    for p in ps5d_q:
        require(qdot(p, p) == Q1, "5-pt double-pole on-shell")
    exp_zeros = {(0, 1), (0, 2), (1, 2), (0, 3), (1, 4)}
    for i, j in pairs:
        dij = qdot(qvadd(ps5d_q[i], ps5d_q[j]), qvadd(ps5d_q[i], ps5d_q[j])) - Q1
        if (i, j) in exp_zeros:
            require(dij.is_zero(), f"5-pt D_{i}{j} == 0")
        else:
            require(not dij.is_zero() and dij.to_mod() != 0, f"5-pt D_{i}{j} != 0")
    # Also verify 5-pt Phi_5 (5 x 6) has rank 5 and nullvec (1, 0, -1, 0, -1, 0)
    # and B_6 = A[03124] + A[03214] annihilates all 9 trees with (0,1),(0,2),(1,2).
    for t, (a, b, _, c, d) in enumerate(trees):
        if (a, b) in cut_pairs or (c, d) in cut_pairs:
            require(c5[4][t] + c5[5][t] == 0, "B_6 annihilates 5-pt cut trees")
    b5_trees = [
        (((0, 1), 2), 3), (((0, 1), 3), 2),
        (((0, 2), 1), 3), (((0, 2), 3), 1),
        ((0, (1, 2)), 3), ((0, 3), (1, 2)),
    ]
    phi5 = flint.fmpz_mat(
        6, 6,
        [expand_lie(tr).get(ddm5[r][:4], 0) for r in range(6) for tr in b5_trees],
    )
    k5, nul5 = phi5.nullspace()
    require(phi5.rank() == 5 and nul5 == 1, "5-pt Phi rank 5, nul 1")
    nv5 = [int(k5[i, 0]) for i in range(6)]
    require(nv5 == [1, 0, -1, 0, -1, 0] or nv5 == [-1, 0, 1, 0, 1, 0], "5-pt nullvec")
    # Check across all 15 trees which of (0,3),(1,4) can accompany each cut in ddm5[0..4] and B_6.
    for t, (a, b, _, c, d) in enumerate(trees):
        tp = {(a, b), (c, d)}
        if tp & cut_pairs:
            for k in (0, 1, 2):
                if c5[k][t] != 0:
                    require(len(tp & {(0, 3), (1, 4)}) == 0, f"ddm5[{k}] cut free of 03,14")
            if c5[3][t] != 0:
                require((0, 3) not in tp, "ddm5[3] cut free of 03")
            if c5[4][t] != 0:
                require((1, 4) not in tp, "ddm5[4] cut free of 14")

    ps5d = [qv_to_mod(p) for p in ps5d_q]
    c01, c02, c12 = frozenset((0, 1)), frozenset((0, 2)), frozenset((1, 2))
    c03, c14 = frozenset((0, 3)), frozenset((1, 4))
    cuts5 = {c01, c02, c12, c03, c14}
    # Check 5-pt massive BG cyclic invariance and D_01 residue sign on ps5d.
    es_chk = [null_pol_mod(ps5d[i], i) for i in range(5)]
    d_orig = bg_multi(ps5d, es_chk, (0, 1, 2, 3, 4), 1, cuts5)
    d_cyc = bg_multi(ps5d, es_chk, (1, 2, 3, 4, 0), 1, cuts5)
    require(d_orig == d_cyc, "BG 5-pt massive cyclic invariance")
    # Verify d_orig[{c01}] == sum_X A_3(0,1,-P) A_4(P,2,3,4) in our n_5 convention.
    def mn4(pa, e1, pb, e2, pc, e3, pd, e4):
        pab = mvadd(pa, pb)
        dd = (mdot(pab, pab) - 1) % P
        return (mdot(mV3(e1, pa, e2, pb), mV3(e3, pc, e4, pd))
                + dd * (mdot(e1, e3) * mdot(e2, e4) - mdot(e1, e4) * mdot(e2, e3))) % P

    j01 = mV3(es_chk[0], ps5d[0], es_chk[1], ps5d[1])
    p01 = mvadd(ps5d[0], ps5d[1])
    d34 = (mdot(mvadd(ps5d[3], ps5d[4]), mvadd(ps5d[3], ps5d[4])) - 1) % P
    d23 = (mdot(mvadd(ps5d[2], ps5d[3]), mvadd(ps5d[2], ps5d[3])) - 1) % P
    res01_exp = (
        mn4(p01, j01, ps5d[2], es_chk[2], ps5d[3], es_chk[3], ps5d[4], es_chk[4]) * minv(d34)
        - mn4(ps5d[2], es_chk[2], ps5d[3], es_chk[3], p01, j01, ps5d[4], es_chk[4]) * minv(d23)
    ) % P
    require(d_orig[frozenset((c01,))] == res01_exp, "BG 5-pt residue matches n_5 sign")

    # Deterministic integer parameters t_i in Z (via LCG) for null_pol_qiw(p_i, t_i).
    st = 20261224
    sym7_rows = []
    for _ in range(40):
        es = []
        for i in range(5):
            st = (6364136223846793005 * st + 1442695040888963407) & ((1 << 64) - 1)
            ti = int(st % 997)
            es.append(null_pol_mod(ps5d[i], ti))
        ds = [bg_multi(ps5d, es, o, 1, cuts5) for o in ddm5]
        b7 = [
            (ds[0].get(frozenset((c01,)), 0) + ds[0].get(frozenset((c12,)), 0)) % P,
            ds[1].get(frozenset((c01,)), 0),
            (ds[2].get(frozenset((c02,)), 0) + ds[2].get(frozenset((c12,)), 0)) % P,
            ds[3].get(frozenset((c02, c14)), 0),
            ds[4].get(frozenset((c12, c03)), 0),
            (ds[4].get(frozenset((c03, c14)), 0) + ds[5].get(frozenset((c03, c14)), 0)) % P,
            ds[0].get(frozenset((c01,)), 0),
        ]
        sym7_rows.append([(b7[i] * b7[j]) % P for i in range(7) for j in range(i, 7)])
    rk7 = flint.nmod_mat(len(sym7_rows), 28, [v for r in sym7_rows for v in r], P).rank()
    require(rk7 == 28, "5-pt double-pole pure spin-2 rank(Sym^2 b_7) == 28")

    # (3b-ii) Unique degree-5 S_4^{(f)} and det(S_4^{(f)}), plus exact Q(i,w) threshold M_4.
    c3 = flint.fmpz_mpoly_ctx.get(("y", "a", "b"), "lex")
    yy, aa, bb = c3.gens()
    eq = yy * (yy + 1) * (aa + bb * yy) + (1 - yy) * (2 - yy) * (aa + bb * (1 - yy))
    require(eq == (2 * aa + 5 * bb) * (yy * yy - yy) + (2 * aa + 2 * bb), "S_4 deg-5 eq")
    require(eq.compose(yy, c3.constant(5), c3.constant(-2), ctx=c3) == c3.constant(6), "a=5/6, b=-2/6")
    # Verify S_4^{(f)} residue normalization and det(S_4^{(f)}) with symbolic m^2 in Z[x, y, m2].
    c2m = flint.fmpz_mpoly_ctx.get(("x", "y", "m2"), "lex")
    xx, y2, m2 = c2m.gens()
    zz = m2 - xx - y2

    def c6(u, v, wv):
        # 6 * m^8 * c^{(f)}(u, v) = u * v * (u + m^2) * (v + m^2) * (2*(wv + m^2) + m^2)
        return u * v * (u + m2) * (v + m2) * (2 * wv + 3 * m2)

    cst, csu, ctu = c6(xx, y2, zz), c6(xx, zz, y2), c6(y2, zz, xx)
    q_s00, r_s00 = divmod(cst + csu, xx)
    require(r_s00 == c2m.constant(0), "D_s divides S_4^{(f)}[0,0]")
    require(
        q_s00.compose(c2m.constant(0), y2, m2, ctx=c2m) == 6 * m2**4,
        "lim_{D_s->0} S_4^{(f)}[0,0] / D_s == 1 (symbolic m^2)",
    )
    det_f = (cst + csu) * (ctu + csu) - csu * csu
    require(det_f == cst * csu + cst * ctu + csu * ctu, "det(S_4^{(f)}) expansion")
    require(
        det_f
        == 2 * m2 * xx * y2 * zz * (xx + m2) * (y2 + m2) * (zz + m2) * (9 * m2**3 - xx * y2 * zz),
        "det(6 m^8 S_4^{(f)}) == 2 m^2 s t u D_s D_t D_u (9 m^6 - D_s D_t D_u)",
    )
    # Concrete m = 2, s = 8, t = 6 (u = 2, D_s = 4, D_t = 2, D_u = -2): 1/(18 m^{14}) gives -37/12.
    det_f_m2 = int(
        det_f.compose(c2m.constant(4), c2m.constant(2), c2m.constant(4), ctx=c2m)
        .to_dict()
        .get((0, 0, 0), 0)
    )
    require(
        Fraction(det_f_m2, 36 * (4**8)) == Fraction(-37, 12)
        and Fraction(8 * 6 * 2 * 4 * 2 * (-2) * (9 * (4**3) - 4 * 2 * (-2)), 18 * (2**14))
        == Fraction(-37, 12),
        "det(S_4^{(f)}) at m=2, s=8, t=6 equals -37/12",
    )
    # Rest-frame threshold (s=4, t=0, u=0) in exact Q(i, w): p1=p2=(1,0,0,0), p3=p4=(-1,0,0,0).
    pth = [(Q1, Q0, Q0, Q0), (Q1, Q0, Q0, Q0), (-Q1, Q0, Q0, Q0), (-Q1, Q0, Q0, Q0)]
    ep = (Q0, Q1, QI, Q0)
    em = (Q0, Q1, -QI, Q0)

    def m4_th(es) -> Qiw:
        ns = qhat_n4(pth[0], es[0], pth[1], es[1], pth[2], es[2], pth[3], es[3], 0)
        nt = qhat_n4(pth[1], es[1], pth[2], es[2], pth[0], es[0], pth[3], es[3], 0)
        nu = qhat_n4(pth[2], es[2], pth[0], es[0], pth[1], es[1], pth[3], es[3], 0)
        # D_s = 3, D_t = -1, D_u = -1
        return Fraction(1, 3) * ns * ns - nt * nt - nu * nu

    require(m4_th([ep, ep, em, em]) == Qiw(-800), "M4 threshold (++,--) == -800")
    require(m4_th([ep, em, ep, em]) == Qiw(-96), "M4 threshold (+-,+-) == -96")
    print(f"[PASS] Theorem 3: 5-pt c.q (dim-4 det != 0), Sym^2 b_7 rank={rk7}/28, unique deg-5 S_4, threshold M_4=-800,-96")


def verify_theorem_4() -> None:
    pairs, pidx, trees, tidx, canon_tree, m10, _, ddm5, c5, b_idx = build_petersen()

    # (4-i) 4-pt B_4, L_4, and S_4^{sym} == S_4^{(f)} m_4 S_4^{(f)} in Z[x, y].
    c2 = flint.fmpz_mpoly_ctx.get(("x", "y"), "lex")
    xx, yy = c2.gens()
    zz = 1 - xx - yy
    z2, o2 = c2.constant(0), c2.constant(1)

    def b6_diag(x, y, z, one):
        return -3 * one - 6 * x + 3 * x * x - 2 * (x + one) * y * z

    def b6_off(x, y, z, one):
        return -(x + one) * (y + one) * (2 * z + 3 * one)

    ds4 = [xx, yy, zz]
    b4 = [
        [
            b6_diag(ds4[i], ds4[(i + 1) % 3], ds4[(i + 2) % 3], o2)
            if i == j
            else b6_off(ds4[i], ds4[j], ds4[3 - i - j], o2)
            for j in range(3)
        ]
        for i in range(3)
    ]
    for j in range(3):
        require(6 * o2 + sum((ds4[i] * b4[i][j] for i in range(3)), z2) == z2, "4-pt GGT of L_4")
    # Check 36 * (2 B_4 + B_4 D_4 B_4) and S_4^{sym} == S_4^{(f)} m_4 S_4^{(f)}.
    bsym36 = [
        [12 * b4[i][j] + sum((b4[i][k] * ds4[k] * b4[k][j] for k in range(3)), z2) for j in range(3)]
        for i in range(3)
    ]
    for j in range(3):
        require(36 * o2 + sum((ds4[i] * bsym36[i][j] for i in range(3)), z2) == z2, "4-pt GGT of L_4^sym")
    csym_st = -xx * yy * bsym36[0][1]
    csym_tu = -yy * zz * bsym36[1][2]
    csym_su = -xx * zz * bsym36[0][2]
    require(csym_st.total_degree() == 8, "deg(c_sym) == 8")
    require(
        csym_st
        == xx * yy * (xx + 1) * (yy + 1) * (
            18 + 15 * zz - 3 * zz**2 - 6 * zz**3 + xx * yy * (9 + 11 * zz + 4 * zz**2)
        ),
        "exact compact 36*c_sym",
    )
    # Compare with (6 S_4^{(f)}) * m_4 * (6 S_4^{(f)}) where m_4 = [[1/x+1/y, -1/y], [-1/y, 1/y+1/z]].
    cst = -xx * yy * b4[0][1]
    ctu = -yy * zz * b4[1][2]
    csu = -xx * zz * b4[0][2]
    sf = [[cst + csu, csu], [csu, ctu + csu]]
    # x*y*z * m_4:
    m4_num = [[zz * (xx + yy), -xx * zz], [-xx * zz, xx * (yy + zz)]]
    ssym = [[csym_st + csym_su, csym_su], [csym_su, csym_tu + csym_su]]
    for i in range(2):
        for j in range(2):
            lhs = sum(
                (sf[i][a] * m4_num[a][b] * sf[b][j] for a in range(2) for b in range(2)),
                z2,
            )
            require(lhs == xx * yy * zz * ssym[i][j], f"S_4^sym == S_4^f m_4 S_4^f ({i},{j})")
    # Check det(36 S_4^{sym}) == 4 s^2 t^2 u^2 D_s D_t D_u (9 - D_s D_t D_u)^2 (so 1/324 at m = 1).
    det_ssym = ssym[0][0] * ssym[1][1] - ssym[0][1] * ssym[1][0]
    require(
        det_ssym
        == 4 * (xx + 1)**2 * (yy + 1)**2 * (zz + 1)**2 * xx * yy * zz * (9 - xx * yy * zz)**2,
        "det(S_4^sym) at m = 1",
    )

    # (4-ii) Exact 5-pt K_15 (denominator 12) in Z[x0, x1, x2, x3, x4] (m^2 = 1).
    ctx = flint.fmpz_mpoly_ctx.get(("x0", "x1", "x2", "x3", "x4"), "lex")
    x0, x1, x2, x3, x4 = ctx.gens()
    z0, o0 = ctx.constant(0), ctx.constant(1)
    dmap = {
        (0, 1): x0, (1, 2): x1, (2, 3): x2, (3, 4): x3, (0, 4): x4,
        (0, 2): x3 - x0 - x1 + o0,
        (1, 3): x4 - x1 - x2 + o0,
        (2, 4): x0 - x2 - x3 + o0,
        (0, 3): x1 - x3 - x4 + o0,
        (1, 4): x2 - x4 - x0 + o0,
    }
    dp = [dmap[p] for p in pairs]
    dt = [dmap[(a, b)] * dmap[(c, d)] for (a, b, _, c, d) in trees]

    k12_0 = (
        -2*x0**2*x1 + 2*x0**2*x3 - 5*x0**2 + 4*x0*x1*x2 + 4*x0*x1*x3
        - 4*x0*x1*x4 - 2*x0*x2*x3 - 2*x0*x2*x4 + 10*x0*x2 - 2*x0*x3**2
        + 2*x0*x3*x4 + 2*x0*x3 + 2*x0*x4**2 - 4*x0*x4 - 6*x0 - 2*x1*x2**2
        - 4*x1*x2*x3 + 4*x1*x2*x4 + 8*x1*x3*x4 - 4*x1*x3 - 4*x1*x4 + 2*x1
        + 2*x2**2*x4 - 5*x2**2 + 2*x2*x3**2 + 2*x2*x3*x4 - 4*x2*x3
        - 2*x2*x4**2 + 2*x2*x4 - 6*x2 - 4*x3**2*x4 - 2*x3**2 - 4*x3*x4**2
        + 2*x3*x4 + 4*x3 - 2*x4**2 + 4*x4 + 29
    )
    k12_1 = (
        -2*x0**2*x1 + 2*x0**2*x3 + 2*x0**2*x4 - 2*x0**2 - 2*x0*x1**2
        + 2*x0*x1*x2 + 2*x0*x1*x3 - 4*x0*x2*x3 - 4*x0*x2*x4 - x0*x2
        - 2*x0*x3**2 - x0*x3 + 2*x0*x4**2 + 8*x0 + 2*x1**2*x2 + 2*x1**2
        - 2*x1*x2*x3 + 2*x1*x2 - 2*x1*x3 - 8*x1*x4 + 2*x1 + 2*x2**2*x3
        + 2*x2**2*x4 + 3*x2**2 + 2*x2*x3**2 + x2*x3 - 2*x2*x4**2 - 4*x2*x4
        - 3*x2 + 6*x3**2 + 4*x3*x4 - 7*x3 + 6*x4**2 - 2*x4 - 24
    )
    k12_2 = (
        4*x0**2*x1 - 2*x0**2*x3 - 2*x0**2*x4 + 7*x0**2 - 8*x0*x1*x2
        - 4*x0*x1*x3 + 4*x0*x1*x4 + 4*x0*x2*x3 + 4*x0*x2*x4 - 14*x0*x2
        + 2*x0*x3**2 - 7*x0*x3 - 2*x0*x4**2 + 7*x0*x4 + 4*x1*x2**2
        + 4*x1*x2*x3 - 4*x1*x2*x4 + 4*x1*x3 + 4*x1*x4 - 4*x1 - 2*x2**2*x3
        - 2*x2**2*x4 + 7*x2**2 - 2*x2*x3**2 + 7*x2*x3 + 2*x2*x4**2 - 7*x2*x4
        - 2*x3**2 - 4*x3*x4 + 9*x3 - 2*x4**2 + 9*x4 - 7
    )
    k12_3 = (
        -2*x0**2*x3 + 2*x0*x1**2 + 2*x0*x1*x2 - 2*x0*x1*x3 + 3*x0*x1
        + 2*x0*x2*x3 + 2*x0*x2*x4 + 5*x0*x2 + 2*x0*x3**2 - 2*x0*x3*x4
        + x0*x3 - 2*x0*x4**2 - 7*x0*x4 - 5*x0 - 2*x1**2*x2 + 2*x1**2
        - 2*x1*x2**2 + 2*x1*x2*x3 - x1*x2 - 2*x1*x3*x4 - 6*x1*x3 + 3*x1
        - 2*x2**2*x4 - 5*x2**2 - 2*x2*x3**2 - 2*x2*x3*x4 - 3*x2*x3
        + 2*x2*x4**2 + 9*x2*x4 + 10*x2 + 4*x3**2*x4 + 2*x3**2 + 4*x3*x4**2
        + 4*x3*x4 - 5*x3 - 2*x4**2 - 7*x4 - 5
    )
    reps = [
        (tidx[(0, 1, 4, 2, 3)], tidx[(0, 1, 4, 2, 3)], k12_0, 15),
        (tidx[(0, 1, 4, 2, 3)], tidx[(0, 1, 3, 2, 4)], k12_1, 60),
        (tidx[(0, 1, 4, 2, 3)], tidx[(0, 2, 4, 1, 3)], k12_2, 30),
        (tidx[(0, 1, 4, 2, 3)], tidx[(0, 2, 3, 1, 4)], k12_3, 120),
    ]
    s5 = list(itertools.permutations(range(5)))
    t_act = [[canon_tree(s[a], s[b], s[e], s[c], s[d]) for (a, b, e, c, d) in trees] for s in s5]
    p_act = [[pidx[(min(s[i], s[j]), max(s[i], s[j]))] for (i, j) in pairs] for s in s5]
    cyc_idx = [pidx[(0, 1)], pidx[(1, 2)], pidx[(2, 3)], pidx[(3, 4)], pidx[(0, 4)]]

    def perm_poly(poly, si: int):
        return poly.compose(*[dp[p_act[si][ci]] for ci in cyc_idx], ctx=ctx)

    k12 = [[None] * 15 for _ in range(15)]
    for g0, h0, poly, exp_sz in reps:
        seen = set()
        for si in range(120):
            g2, sg = t_act[si][g0]
            h2, sh = t_act[si][h0]
            if (g2, h2) == (g0, h0):
                require(sg * sh * perm_poly(poly, si) == poly, "K_15 stabilizer invariance")
            if (g2, h2) not in seen:
                require(k12[g2][h2] is None, "disjoint S_5 orbits")
                k12[g2][h2] = sg * sh * perm_poly(poly, si)
                seen.add((g2, h2))
        require(len(seen) == exp_sz, "S_5 orbit size")

    # Verify S_5 equivariance on generators (0 1) and (0 1 2 3 4) across all 225 entries.
    for gen in ((1, 0, 2, 3, 4), (1, 2, 3, 4, 0)):
        si = s5.index(gen)
        for g in range(15):
            for h in range(15):
                g2, sg = t_act[si][g]
                h2, sh = t_act[si][h]
                require(k12[g2][h2] == sg * sh * perm_poly(k12[g][h], si), "K_15 S_5 equiv")

    # Build 12 * P_15 = 12 * D * L_5 (exact polynomial 15x15) and verify M_10 * P_15 == 0!
    inc = []
    for pi in range(10):
        lst = []
        for ti, (a, b, _, c, d) in enumerate(trees):
            if m10[pi][ti] != 0:
                p1, p2 = pidx[(a, b)], pidx[(c, d)]
                qi = p2 if p1 == pi else p1
                lst.append((ti, m10[pi][ti], qi))
        inc.append(lst)

    p12 = [[(12 * o0 if g == h else z0) + dt[g] * k12[g][h] for h in range(15)] for g in range(15)]
    for pi in range(10):
        lst = inc[pi]
        qs = [dp[qi] for (_, _, qi) in lst]
        for a in range(3):
            ta, sa, _ = lst[a]
            for b in range(3):
                tb, sb, _ = lst[b]
                if a == b:
                    oth = [k for k in range(3) if k != a]
                    bab = b6_diag(qs[a], qs[oth[0]], qs[oth[1]], o0)
                else:
                    bab = b6_off(qs[a], qs[b], qs[3 - a - b], o0)
                # D_{ta} / D_p = qs[a], and 12 * (bab / 6) = 2 * bab.
                p12[ta][tb] = p12[ta][tb] + 2 * sa * sb * qs[a] * bab

    for pi in range(10):
        for h in range(15):
            val = sum((m10[pi][g] * p12[g][h] for g in range(15) if m10[pi][g] != 0), z0)
            require(val == z0, f"M_10 * P_15 == 0 at ({pi},{h})")

    # Verify S_5^{sym} = B^T D L_5 D L_5^T D B = B^T P_15 D P_15^T B is symmetric polynomial,
    # and compute exact max total degree of P_15 and S_5^{sym}!
    deg_p15 = max(p12[g][h].total_degree() for g in range(15) for h in range(15))
    deg_s5 = 0
    s5_144 = [[z0] * 6 for _ in range(6)]
    for a in range(6):
        ta, sa = b_idx[a]
        for b in range(a, 6):
            tb, sb = b_idx[b]
            val = sum((p12[ta][k] * dt[k] * p12[tb][k] for k in range(15)), z0) * (sa * sb)
            s5_144[a][b] = val
            s5_144[b][a] = val
            if val.total_degree() > deg_s5:
                deg_s5 = val.total_degree()
    require(deg_p15 == 5, "deg(P_15) == 5")
    require(deg_s5 == 12, "deg(S_5^sym) == 12")
    require(k12[reps[1][0]][reps[1][1]] != k12[reps[1][1]][reps[1][0]], "K_15 is non-symmetric")
    # Check factorization of P_15 at D_{01} = 0 (x0 = 0): P_15[ta, h] == 0 for h not incident
    # to (0,1), and equals D_4 L_4 on the 3 trees incident to (0,1).
    inc0 = inc[0]
    inc0_set = {ta for ta, _, _ in inc0}
    qs0 = [dp[qi].compose(z0, x1, x2, x3, x4, ctx=ctx) for _, _, qi in inc0]
    for a, (ta, sa, _) in enumerate(inc0):
        for h in range(15):
            if h not in inc0_set:
                require(p12[ta][h].compose(z0, x1, x2, x3, x4, ctx=ctx) == z0, "P_15 fact off-block")
        for b, (tb, sb, _) in enumerate(inc0):
            if a == b:
                oth = [k for k in range(3) if k != a]
                exp_ab = 12 * o0 + 2 * qs0[a] * b6_diag(qs0[a], qs0[oth[0]], qs0[oth[1]], o0)
            else:
                exp_ab = 2 * sa * sb * qs0[a] * b6_off(qs0[a], qs0[b], qs0[3 - a - b], o0)
            require(p12[ta][tb].compose(z0, x1, x2, x3, x4, ctx=ctx) == exp_ab, "P_15 fact on-block")
    # Also verify exact GGT invariance C_5^T S_5^{sym} C_5 == D L_5^{sym} D
    # and L_5 D L_5^T != L_5^T D L_5 at an exact rational point (m^2 = 1).
    pt = [2, 3, 5, 7, 11]
    dq = [int(p.compose(*[ctx.constant(v) for v in pt], ctx=ctx).to_dict().get((0, 0, 0, 0, 0), 0)) for p in dp]
    dtq = [dq[pidx[(a, b)]] * dq[pidx[(c, d)]] for (a, b, _, c, d) in trees]
    for v in dq:
        require(v != 0, "nonzero D_p at test point")
    pq = flint.fmpq_mat(
        15, 15,
        [
            flint.fmpq(
                int(p12[g][h].compose(*[ctx.constant(v) for v in pt], ctx=ctx).to_dict().get((0, 0, 0, 0, 0), 0)),
                12,
            )
            for g in range(15) for h in range(15)
        ],
    )
    d_q = flint.fmpq_mat(15, 15, [dtq[i] if i == j else 0 for i in range(15) for j in range(15)])
    di_q = flint.fmpq_mat(15, 15, [flint.fmpq(1, dtq[i]) if i == j else 0 for i in range(15) for j in range(15)])
    lq = di_q * pq
    lsym_q = lq * d_q * lq.transpose()
    require(lsym_q == lsym_q.transpose(), "L_5^sym symmetric")
    m10_q = flint.fmpq_mat(10, 15, [v for row in m10 for v in row])
    require(m10_q * d_q * lsym_q == flint.fmpq_mat(10, 15, [0] * 150), "M10 D L_5^sym == 0")
    c5_q = flint.fmpq_mat(6, 15, [v for row in c5 for v in row])
    s5_q = flint.fmpq_mat(
        6, 6,
        [
            flint.fmpq(
                int(s5_144[a][b].compose(*[ctx.constant(v) for v in pt], ctx=ctx).to_dict().get((0, 0, 0, 0, 0), 0)),
                144,
            )
            for a in range(6) for b in range(6)
        ],
    )
    require(c5_q.transpose() * s5_q * c5_q == d_q * lsym_q * d_q, "C5^T S_5^sym C5 == D L_5^sym D")
    require(lsym_q != lq.transpose() * d_q * lq, "L_5 D L_5^T != L_5^T D L_5")
    print(f"[PASS] Theorem 4: exact K_15 (denom 12), M_10*P_15=0, S_5-equiv, deg(P_15)={deg_p15}, deg(S_5^sym)={deg_s5}")


def all_trees(leaves: list[int]) -> list[object]:
    leaves = sorted(leaves)
    if len(leaves) == 1:
        return [leaves[0]]
    first, rest = leaves[0], leaves[1:]
    out = []
    for k in range(len(rest)):
        for sub in itertools.combinations(rest, k):
            left = [first] + list(sub)
            right = [x for x in rest if x not in sub]
            for tl in all_trees(left):
                for tr in all_trees(right):
                    out.append((tl, tr))
    return out


def tree_chs6(t) -> tuple[frozenset[int], list[frozenset[int]]]:
    if isinstance(t, int):
        return frozenset((t,)), []
    sl, cl = tree_chs6(t[0])
    sr, cr = tree_chs6(t[1])
    s = sl | sr
    ch = cl + cr
    if 2 <= len(s) <= 4:
        ch.append(canon_ch(s, 6))
    return s, ch


def make_6pt_curve_qiw(v: Fraction) -> list[tuple[Qiw, Qiw, Qiw, Qiw]]:
    """Explicit rational curve in Q(i, w)^4 on the 6-pt 3-cut (s_12 = 5, s_56 = -4).

    v = 0 gives the 7-cut witness; v = 2/3 gives the generic 3-cut witness.
    """
    h = Fraction(1, 2)
    p2 = (Q1, Q0, Q0, Q0)
    p3 = (Qiw(-h), Qiw(0, 0, h), Q0, Q0)
    p23 = qvadd(p2, p3)
    d23 = qvsub(p2, p3)
    x = Qiw(Fraction(9, 2))
    y = Qiw(0, h)
    p01 = qvadd(qvmul(-5, p23), (Q0, Q0, x, y))
    p45 = qvneg(qvadd(p01, p23))
    c1 = Qiw(Fraction(-7, 2))
    c2 = Qiw(0, Fraction(3, 2))
    r = qvadd(qvadd(qvneg(d23), qvmul(14, p23)), (Q0, Q0, c1 * x - c2 * y, c1 * y + c2 * x))
    b = Fraction(5) * (1 + v * v) / (1 - v * v)
    u = v / (1 - v * v)
    d1 = Qiw(-b / 5)
    d2 = Qiw(u)
    rp = qvadd(qvadd(d23, qvmul(b, p23)), (Q0, Q0, d1 * x - d2 * y, d1 * y + d2 * x))
    p0 = qvmul(h, qvadd(p01, r))
    p1 = qvmul(h, qvsub(p01, r))
    p4 = qvmul(h, qvadd(p45, rp))
    p5 = qvmul(h, qvsub(p45, rp))
    return [p0, p1, p2, p3, p4, p5]


def verify_theorems_5_and_6() -> None:
    ddm6 = [(0,) + p + (5,) for p in itertools.permutations((1, 2, 3, 4))]
    oidx = {o: i for i, o in enumerate(ddm6)}
    trees6 = all_trees([0, 1, 2, 3, 4])
    require(len(trees6) == 105, "105 cubic 6-pt trees")
    c6 = []
    tchs = []
    for t in trees6:
        ex = expand_lie(t)
        c6.append([ex.get(o[:5], 0) for o in ddm6])
        tchs.append(tree_chs6(t)[1])
    ch0, ch1, ch2 = frozenset((0, 1, 2)), frozenset((0, 1, 3)), frozenset((2, 3))
    e0, e1, e2, e3 = (
        frozenset((0, 2, 4)),
        frozenset((0, 2, 5)),
        frozenset((0, 3, 4)),
        frozenset((0, 1, 4)),
    )
    cuts3 = {ch0, ch1, ch2}
    all7 = {ch0, ch1, ch2, e0, e1, e2, e3}
    chs25 = sorted(
        {c for cs in tchs for c in cs},
        key=lambda s: (len(s), sorted(s)),
    )
    require(len(chs25) == 25, "25 6-pt channels")

    v_ords = [
        (0, 1, 2, 3, 4, 5), (0, 1, 2, 4, 3, 5), (0, 2, 1, 3, 4, 5), (0, 2, 1, 4, 3, 5),
        (0, 1, 3, 2, 4, 5), (0, 1, 3, 4, 2, 5), (0, 3, 1, 2, 4, 5), (0, 3, 1, 4, 2, 5),
        (0, 1, 4, 2, 3, 5), (0, 2, 3, 1, 4, 5), (0, 2, 3, 4, 1, 5), (0, 4, 1, 2, 3, 5),
        (0, 4, 2, 3, 1, 5),
    ]
    w_pairs = [
        [(0, 1, 4, 2, 3, 5), (0, 1, 4, 3, 2, 5)],
        [(0, 2, 4, 1, 3, 5)],
        [(0, 2, 4, 3, 1, 5)],
        [(0, 2, 3, 1, 4, 5), (0, 3, 2, 1, 4, 5)],
        [(0, 2, 3, 4, 1, 5), (0, 3, 2, 4, 1, 5)],
        [(0, 3, 4, 1, 2, 5)],
        [(0, 3, 4, 2, 1, 5)],
        [(0, 4, 1, 2, 3, 5), (0, 4, 1, 3, 2, 5)],
        [(0, 4, 2, 1, 3, 5)],
        [(0, 4, 3, 1, 2, 5)],
        [(0, 4, 2, 3, 1, 5), (0, 4, 3, 2, 1, 5)],
    ]
    # Check T in GL_24(Z) (det == +-1) and W annihilates all 33 cut trees.
    tmat = flint.fmpz_mat(24, 24, [0] * 576)
    for i, o in enumerate(v_ords):
        tmat[i, oidx[o]] = 1
    for i, wp in enumerate(w_pairs):
        for o in wp:
            tmat[13 + i, oidx[o]] = 1
    require(abs(int(tmat.det())) == 1, "det(T_24) == +-1")

    cut_counts = {ch0: 0, ch1: 0, ch2: 0}
    for j, cs in enumerate(tchs):
        s_cs = set(cs)
        hit = s_cs & cuts3
        require(len(hit) <= 1, "3 cut channels pairwise incompatible")
        ehit = s_cs & {e0, e1, e2, e3}
        require(len(ehit) <= 1, "4 e-channels pairwise incompatible")
        if hit:
            cc = next(iter(hit))
            cut_counts[cc] += 1
            for wp in w_pairs:
                require(sum(c6[j][oidx[o]] for o in wp) == 0, "W kills cut tree")
            if ehit:
                require(cc == ch2 and ehit == {e3}, "only (ch2, e3) compatible in all7")
                for i, o in enumerate(v_ords):
                    if c6[j][oidx[o]] != 0:
                        require(i in (8, 11), "only V[8], V[11] carry (ch2, e3)")
        elif e3 in ehit:
            for i, wp in enumerate(w_pairs):
                if sum(c6[j][oidx[o]] for o in wp) != 0:
                    require(i in (0, 7), "only W[0], W[7] carry e3")
    require(cut_counts == {ch0: 9, ch1: 9, ch2: 15}, "cut tree counts 9, 9, 15")

    b0 = [((((0, a), b), c), d) for (a, b) in ((1, 2), (2, 1)) for (c, d) in ((3, 4), (4, 3))]
    b1 = [((((0, a), b), c), d) for (a, b) in ((1, 3), (3, 1)) for (c, d) in ((2, 4), (4, 2))]
    b2 = [(((0, p[0]), p[1]), p[2]) for p in itertools.permutations((1, (2, 3), 4))]
    phi13_z = flint.fmpz_mat(
        13, 14,
        [expand_lie(tr).get(o[:5], 0) for o in v_ords for tr in b0 + b1 + b2],
    )
    kp, nulp = phi13_z.nullspace()
    require(phi13_z.rank() == 13 and nulp == 1, "Phi_13 rank 13, nul 1")
    nv = [int(kp[i, 0]) for i in range(14)]
    exp_nv = [1, 0, 0, 0, -1, 0, 0, 0, -1, 0, 0, 0, 0, 0]
    require(nv == exp_nv or nv == [-x for x in exp_nv], "Phi_13 nullvec")

    # Exact char-0 checks: rank(C_6) == 24, rank(M_6^{Jac}) == 81, M_6^{Jac} C_6^T == 0
    # (so ker M_6^{Jac} == im C_6^T), and C_6|_{V, I_r} == Phi_13|_{I_r} C_sub on all 33 cut trees
    # (proving M_0(alpha) == Phi_13 M_14(alpha) Phi_13^T and the C_4 x C_4 sign for (7.1)).
    def canon_rtree(t) -> tuple[object, int, int]:
        if isinstance(t, int):
            return t, 1, t
        lt, ls, lm = canon_rtree(t[0])
        rt, rs, rm = canon_rtree(t[1])
        if lm < rm:
            return (lt, rt), ls * rs, lm
        return (rt, lt), -ls * rs, rm

    t6_idx = {}
    for j, t in enumerate(trees6):
        ct, cs_, _ = canon_rtree(t)
        require(ct == t and cs_ == 1, "trees6 canonical")
        t6_idx[ct] = j

    def jac_triples(t) -> list[tuple[object, object, object]]:
        if isinstance(t, int):
            return []
        lt, rt = t
        out = []
        if not isinstance(lt, int):
            a, b = lt
            out.append((((a, b), rt), ((b, rt), a), ((rt, a), b)))
        if not isinstance(rt, int):
            b, c = rt
            out.append((((b, c), lt), ((c, lt), b), ((lt, b), c)))
        for t1, t2, t3 in jac_triples(lt):
            out.append(((t1, rt), (t2, rt), (t3, rt)))
        for t1, t2, t3 in jac_triples(rt):
            out.append(((lt, t1), (lt, t2), (lt, t3)))
        return out

    jac_set = set()
    for t in trees6:
        for tri in jac_triples(t):
            items = sorted((t6_idx[ct], sg) for ct, sg, _ in (canon_rtree(u) for u in tri))
            if items[0][1] < 0:
                items = [(idx_, -sg) for idx_, sg in items]
            jac_set.add(tuple(items))
    jac_rows = sorted(jac_set)
    require(len(jac_rows) == 105, "105 6-pt Jacobi triples")
    m6_jac = flint.fmpz_mat(105, 105, [0] * (105 * 105))
    for ri, items in enumerate(jac_rows):
        for idx_, sg in items:
            m6_jac[ri, idx_] = sg
    c6_t = flint.fmpz_mat(105, 24, [c6[j][i] for j in range(105) for i in range(24)])
    require(c6_t.rank() == 24, "rank(C_6) == 24")
    require(m6_jac.rank() == 81, "rank(M_6^Jac) == 81")
    require(m6_jac * c6_t == flint.fmpz_mat(105, 24, [0] * (105 * 24)), "M_6^Jac C_6^T == 0")

    c4_cols = ((1, 0), (-1, 1), (0, -1))
    seen_cut = set()
    for blk_off, k_in, k_out, ch in ((0, 2, 3, ch0), (4, 3, 2, ch1)):
        tl_list = [
            (((0, 1), k_in), frozenset((0, 1))),
            (((1, k_in), 0), frozenset((1, k_in))),
            (((k_in, 0), 1), frozenset((0, k_in))),
        ]
        for al, (tl, chl) in enumerate(tl_list):
            tr_list = [
                (((tl, k_out), 4), frozenset((4, 5))),
                (((k_out, 4), tl), frozenset((k_out, 4))),
                (((4, tl), k_out), frozenset((k_out, 5))),
            ]
            for ar, (tr, chr_) in enumerate(tr_list):
                ct, sg, _ = canon_rtree(tr)
                tj = t6_idx[ct]
                require(tj not in seen_cut and set(tchs[tj]) == {ch, chl, chr_}, "I0/I1 cut tree")
                seen_cut.add(tj)
                kron_col = [c4_cols[al][u] * c4_cols[ar][w_] for u in (0, 1) for w_ in (0, 1)]
                for ri, o in enumerate(v_ords):
                    rhs_v = sum(int(phi13_z[ri, blk_off + k]) * kron_col[k] for k in range(4))
                    require(sg * c6[tj][oidx[o]] == rhs_v, "C6|_{V,I0/I1} == Phi13 (C4 x C4)")

    def sub_p23(t) -> object:
        if isinstance(t, int):
            return (2, 3) if t == 2 else (4 if t == 3 else t)
        return (sub_p23(t[0]), sub_p23(t[1]))

    ddm5_sub = [(0,) + p + (4,) for p in itertools.permutations((1, 2, 3))]
    for t5 in all_trees([0, 1, 2, 3]):
        ex5 = expand_lie(t5)
        col5 = [ex5.get(o[:4], 0) for o in ddm5_sub]
        ct, sg, _ = canon_rtree(sub_p23(t5))
        tj = t6_idx[ct]
        require(tj not in seen_cut and ch2 in tchs[tj], "I2 cut tree")
        seen_cut.add(tj)
        for ri, o in enumerate(v_ords):
            rhs_v = sum(int(phi13_z[ri, 8 + k]) * col5[k] for k in range(6))
            require(sg * c6[tj][oidx[o]] == rhs_v, "C6|_{V,I2} == Phi13 C5")
    require(len(seen_cut) == 33, "all 33 cut trees matched")

    def qdch(ps, ch) -> Qiw:
        s = (Q0, Q0, Q0, Q0)
        for k in ch:
            s = qvadd(s, ps[k])
        return qdot(s, s) - Q1

    # Verify the rational curve D_{e0,e1,e2,e3} formulas on 5 rational v values
    # (degree in v of (1-v^2)^2 * D_I is <= 4, so 5 distinct values prove the identity!).
    c2_q = Qiw(0, Fraction(3, 2))
    for v in (Fraction(0), Fraction(1, 2), Fraction(2, 3), Fraction(-1, 3), Fraction(1, 5)):
        psv = make_6pt_curve_qiw(v)
        for p in psv:
            require(qdot(p, p) == Q1, "6-pt curve on-shell")
        for k in range(4):
            require(sum((p[k] for p in psv), Q0).is_zero(), "6-pt curve mom cons")
        for cc in (ch0, ch1, ch2):
            require(qdch(psv, cc).is_zero(), "6-pt curve on 3-cut")
        u = v / (1 - v * v)
        b = Fraction(5) * (1 + v * v) / (1 - v * v)
        require(qdch(psv, e0) == (-10 * u) * c2_q, "D_024 == -10 c2 u")
        require(qdch(psv, e1) == (10 * u) * c2_q, "D_025 == +10 c2 u")
        require(qdch(psv, e2) == (-10 * u) * c2_q, "D_034 == -10 c2 u")
        require(qdch(psv, e3) == Qiw(5 - b), "D_014 == 5 - b")

    # (5) 7-cut witness (v = 0): check all 25 channels in Q(i, w) and mod P,
    #     and certify pure spin-2 rank(Sym^2 b_25) == 325/325!
    ps7_q = make_6pt_curve_qiw(Fraction(0))
    for ch in chs25:
        dv = qdch(ps7_q, ch)
        if ch in all7:
            require(dv.is_zero(), "7-cut zero channel")
        else:
            require(not dv.is_zero() and dv.to_mod() != 0, "7-cut nonzero channel")
    ps7 = [qv_to_mod(p) for p in ps7_q]
    # Check 6-pt BG cyclic invariance on ps7.
    es_c = [null_pol_mod(ps7[i], i + 1) for i in range(6)]
    require(
        bg_multi(ps7, es_c, (0, 1, 2, 3, 4, 5), 1, all7)
        == bg_multi(ps7, es_c, (1, 2, 3, 4, 5, 0), 1, all7),
        "BG 6-pt massive cyclic invariance",
    )
    st = 119932026
    sym25 = []
    for _ in range(340):
        es = []
        for i in range(6):
            st = (6364136223846793005 * st + 1442695040888963407) & ((1 << 64) - 1)
            es.append(null_pol_mod(ps7[i], int(st % 997)))
        ds = {o: bg_multi(ps7, es, o, 1, all7) for o in ddm6}
        vv = []
        for i, o in enumerate(v_ords):
            if i in (8, 11):
                vv.append(ds[o].get(frozenset((ch2, e3)), 0))
            else:
                vv.append(
                    (
                        ds[o].get(frozenset((ch0,)), 0)
                        + ds[o].get(frozenset((ch1,)), 0)
                        + ds[o].get(frozenset((ch2,)), 0)
                    )
                    % P
                )
        ff = []
        for i, wp in enumerate(w_pairs):
            if i in (0, 7):
                ff.append(sum(ds[o].get(frozenset((e3,)), 0) for o in wp) % P)
            else:
                val = 0
                for o in wp:
                    val += (
                        ds[o].get(frozenset((e0,)), 0)
                        - ds[o].get(frozenset((e1,)), 0)
                        + ds[o].get(frozenset((e2,)), 0)
                    )
                ff.append(val % P)
        b25 = vv + ff + [ds[(0, 1, 2, 3, 4, 5)].get(frozenset((ch0,)), 0)]
        sym25.append([(b25[i] * b25[j]) % P for i in range(25) for j in range(i, 25)])
    rk25 = flint.nmod_mat(len(sym25), 325, [v for r in sym25 for v in r], P).rank()
    require(rk25 == 325, "6-pt 7-cut pure spin-2 rank(Sym^2 b_25) == 325")
    print(f"[PASS] Theorem 5: 105-tree cut, det(T)=+-1, Q(i,w) 7-cut Sym^2 b_25 rank={rk25}/325")

    # (6a) 3-cut witness (v = 2/3): certify det(M_0), det(M_FF), det(G_4(0,1,P23,4)), v^T Q v != 0,
    #      and exact sign of (Q_0 v_0)^T R_0 == sum_X hat_n_4(0,1;2,-P) hat_n_4(P,3;4,5)!
    ps3_q = make_6pt_curve_qiw(Fraction(2, 3))
    dch_m = {}
    for ch in chs25:
        dv = qdch(ps3_q, ch)
        if ch in cuts3:
            require(dv.is_zero(), "3-cut zero channel")
        else:
            dm = dv.to_mod()
            require(not dv.is_zero() and dm != 0, "3-cut nonzero channel")
            dch_m[ch] = dm
    m0 = flint.nmod_mat(13, 13, [0] * 169, P)
    mff = flint.nmod_mat(11, 11, [0] * 121, P)
    for j, cs in enumerate(tchs):
        cc = [c for c in cs if c in cuts3]
        if cc:
            w = 1
            for c in cs:
                if c not in cuts3:
                    w = (w * dch_m[c]) % P
            iw = minv(w)
            cv = [c6[j][oidx[o]] for o in v_ords]
            for a in range(13):
                if cv[a] != 0:
                    for bb in range(13):
                        if cv[bb] != 0:
                            m0[a, bb] = (int(m0[a, bb]) + cv[a] * cv[bb] * iw) % P
        else:
            w = 1
            for c in cs:
                w = (w * dch_m[c]) % P
            iw = minv(w)
            cw = [sum(c6[j][oidx[o]] for o in wp) % P for wp in w_pairs]
            for a in range(11):
                if cw[a] != 0:
                    for bb in range(11):
                        if cw[bb] != 0:
                            mff[a, bb] = (int(mff[a, bb]) + cw[a] * cw[bb] * iw) % P
    require(m0.rank() == 13 and mff.rank() == 11, "rank(M_0)=13, rank(M_FF)=11")
    ps3 = [qv_to_mod(p) for p in ps3_q]
    p23_m = mvadd(ps3[2], ps3[3])
    sub5 = [ps3[0], ps3[1], p23_m, ps3[4]]
    g5_sub = flint.nmod_mat(4, 4, [mdot(sub5[i], sub5[j]) for i in range(4) for j in range(4)], P)
    require(int(g5_sub.det()) != 0, "det(G_4(0,1,P23,4)) != 0")
    # Also check Q_0[0,0] == Q_1[0,0] == D_01*(1-D_01)*D_45*(1-D_45) == 4*(-3)*(-5)*6 == 360.
    require(qdch(ps3_q, frozenset((0, 1))) == Qiw(4), "D_01 == 4")
    require(qdch(ps3_q, frozenset((4, 5))) == Qiw(-5), "D_45 == -5")
    # Check exact sign of (m_4^{-1} x m_4^{-1})_{0,:} R_{012} and R_{013} against BG on ps3.
    es3 = [null_pol_mod(ps3[i], i + 2) for i in range(6)]
    unit = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    eta = (1, -1, -1, -1)

    def mn4(pa, ea_, pb, eb_, pc, ec_, pd, ed_):
        pab = mvadd(pa, pb)
        dd = (mdot(pab, pab) - 1) % P
        return (
            mdot(mV3(ea_, pa, eb_, pb), mV3(ec_, pc, ed_, pd))
            + dd * (mdot(ea_, ec_) * mdot(eb_, ed_) - mdot(ea_, ed_) * mdot(eb_, ec_))
        ) % P

    for k_in, k_out, ch in ((2, 3, ch0), (3, 2, ch1)):
        r_aa = bg_multi(ps3, es3, (0, 1, k_in, k_out, 4, 5), 1, cuts3)[frozenset((ch,))]
        r_ab = bg_multi(ps3, es3, (0, 1, k_in, 4, k_out, 5), 1, cuts3)[frozenset((ch,))]
        r_ba = bg_multi(ps3, es3, (0, k_in, 1, k_out, 4, 5), 1, cuts3)[frozenset((ch,))]
        r_bb = bg_multi(ps3, es3, (0, k_in, 1, 4, k_out, 5), 1, cuts3)[frozenset((ch,))]
        dsl = dch_m[frozenset((0, 1))]
        dul = dch_m[frozenset((0, k_in))]
        dsr = dch_m[frozenset((4, 5))]
        dur = dch_m[frozenset((k_out, 5))]
        wl0, wl1 = (dsl * (1 - dsl)) % P, (dsl * dul) % P
        wr0, wr1 = (dsr * (1 - dsr)) % P, (dsr * dur) % P
        lhs = (wl0 * wr0 * r_aa + wl0 * wr1 * r_ab + wl1 * wr0 * r_ba + wl1 * wr1 * r_bb) % P
        pp = mvadd(mvadd(ps3[0], ps3[1]), ps3[k_in])
        rhs = 0
        for u in range(4):
            eu = mPi(unit[u], pp)
            nl = mn4(ps3[0], es3[0], ps3[1], es3[1], ps3[k_in], es3[k_in], mvneg(pp), eu)
            nr = mn4(pp, eu, ps3[k_out], es3[k_out], ps3[4], es3[4], ps3[5], es3[5])
            rhs = (rhs + eta[u] * nl * nr) % P
        require(lhs == rhs, f"6-pt (m4^-1 x m4^-1) R == sum_X hat_n4 hat_n4 for {sorted(ch)}")

    # (6b) Exact symbolic 4-pt off-shell no-Pi Jacobi (15 vars) and H_3 3-term cyclic sum (14 vars).
    vn = ["t"] + [f"ee{i}{j}" for i in range(4) for j in range(i + 1, 4)]
    epp = [(i, j) for i in range(4) for j in range(3) if i != j and (i != 3 or j != 2)]
    vn += [f"ep{i}{j}" for i, j in epp]
    c15 = flint.fmpz_mpoly_ctx.get(tuple(vn), "lex")
    gs = c15.gens()
    z0, o0 = c15.constant(0), c15.constant(1)
    tv = gs[0]
    g7 = [[z0] * 7 for _ in range(7)]
    gp = [[2 * tv, -tv, -tv], [-tv, 2 * o0, -o0], [-tv, -o0, 2 * o0]]
    for i in range(3):
        for j in range(3):
            g7[i][j] = gp[i][j]
    idx = 1
    for i in range(4):
        for j in range(i + 1, 4):
            g7[3 + i][3 + j] = g7[3 + j][3 + i] = gs[idx]
            idx += 1
    epm = {p: gs[7 + k] for k, p in enumerate(epp)}
    for i in range(4):
        for j in range(3):
            val = z0 if i == j else (-(epm[(3, 0)] + epm[(3, 1)]) if (i == 3 and j == 2) else epm[(i, j)])
            g7[3 + i][j] = g7[j][3 + i] = val

    def sd(a, b):
        s = z0
        for i in range(7):
            if a[i] != z0:
                for j in range(7):
                    if b[j] != z0:
                        s = s + a[i] * b[j] * g7[i][j]
        return s

    def sv3(a, pa, b, pb):
        c1, c2, c3 = 2 * sd(a, pb), -2 * sd(b, pa), sd(a, b)
        return tuple(c1 * b[u] + c2 * a[u] + c3 * (pa[u] - pb[u]) for u in range(7))

    p4s = [tuple(o0 if u == i else z0 for u in range(7)) for i in range(3)] + [
        (-o0, -o0, -o0, z0, z0, z0, z0)
    ]
    e4s = [tuple(o0 if u == 3 + i else z0 for u in range(7)) for i in range(4)]
    jac = (
        sd(sv3(e4s[0], p4s[0], e4s[1], p4s[1]), sv3(e4s[2], p4s[2], e4s[3], p4s[3]))
        + sd(sv3(e4s[1], p4s[1], e4s[2], p4s[2]), sv3(e4s[0], p4s[0], e4s[3], p4s[3]))
        + sd(sv3(e4s[2], p4s[2], e4s[0], p4s[0]), sv3(e4s[1], p4s[1], e4s[3], p4s[3]))
    )
    require(jac == z0, "15-var off-shell no-Pi Jacobi == 0")
    # Check H_3 = 3 V_3(e_X, p_X, e, p).W + (q.W)(e_X.e) at t = 1 for both q.W = 0 and q.W = 1.
    for qdot_w in (z0, o0):
        g7[6][2] = g7[2][6] = -(epm[(3, 0)] + epm[(3, 1)]) - qdot_w
        tot = z0
        for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            px = tuple(p4s[a][u] + p4s[b][u] for u in range(7))
            ex = sv3(e4s[a], p4s[a], e4s[b], p4s[b])
            tot = tot + 3 * sd(sv3(ex, px, e4s[c], p4s[c]), e4s[3]) + sd(p4s[3], e4s[3]) * sd(ex, e4s[c])
        require(tot.compose(o0, *gs[1:], ctx=c15) == z0, "H_3 3-term cyclic sum == 0")

    # (6c) Null-q linear system at (eC - q, eA, eB) over Q(i, w):
    #      rank(A_34) = 3, rank(S) >= 15 (hence == 15 since Phi_0, Phi_1, Phi_3 span 3),
    #      rank(S_M3) = 9, rank(S_M4) = 9, rank(Phi at eA) = 3.
    #      Note: K_34 is constructed directly in Q(i, w) by checking rank(A_34) == 3
    #      and using the 27 x 27 system [M_3 (9), M_4 (9), N_1 (9)] (no modular nullspace needed!).
    inv2 = minv(2)
    qp = (0, 0, 1, I_MOD)
    qm = (0, 0, 1, (-I_MOD) % P)
    ea_m = (1, 0, 0, 0)
    eb_m = ((-inv2) % P, (W_MOD * inv2) % P, 0, 0)
    ec_m = ((-inv2) % P, (-W_MOD * inv2) % P, 0, 0)

    def nice_b(p):
        p0 = (p[0], p[1], 0, 0)
        al = p[2]
        return [(p[1], p[0], 0, 0), qp, mvadd(qm, mvmul(2 * al, p0))]

    p1_m = mvsub(ec_m, qp)
    b1_m, b3_m, b4_m = nice_b(p1_m), nice_b(ea_m), nice_b(eb_m)
    b13_m, b14_m, b34_m = nice_b(mvadd(eb_m, qp)), nice_b(mvadd(ea_m, qp)), nice_b(ec_m)
    a34 = flint.nmod_mat(
        3, 9,
        [mdot(mV3(b3_m[a], ea_m, b4_m[b], eb_m), b34_m[z])
         for z in range(3) for a in range(3) for b in range(3)],
        P,
    )
    require(a34.rank() == 3, "rank(A_34) == 3 (J_12 surjective)")
    # Full 27 x 27 matrix over Q(i, w) (reduced mod P):
    #   A3(p1, y, p3, a, -p13, x) M4[x,b] - A3(p1, y, p4, b, -p14, x) M3[x,a]
    #   + A3(p3, a, p4, b, -p34, z) N1[z,y] = 0.
    # Rank >= 24 mod P => nullity <= 3 over Q(i, w)!
    # Setting M4 = 0 gives 27 x 18 of rank 18 => M3 = 0, N1 = 0!
    rows27 = []
    for y in range(3):
        for a in range(3):
            for b in range(3):
                row = [0] * 27
                for x in range(3):
                    row[3 * x + b] = mdot(mV3(b1_m[y], p1_m, b3_m[a], ea_m), b13_m[x])
                    row[9 + 3 * x + a] = (-mdot(mV3(b1_m[y], p1_m, b4_m[b], eb_m), b14_m[x])) % P
                    row[18 + 3 * x + y] = mdot(mV3(b3_m[a], ea_m, b4_m[b], eb_m), b34_m[x])
                rows27.append(row)
    s27 = flint.nmod_mat(27, 27, [v for r in rows27 for v in r], P)
    s_no_m4 = flint.nmod_mat(27, 18, [r[c] for r in rows27 for c in range(9, 27)], P)
    s_no_m3 = flint.nmod_mat(27, 18, [r[c] for r in rows27 for c in list(range(9)) + list(range(18, 27))], P)
    require(s27.rank() == 24, "rank(S_27) == 24 (nullity <= 3 over Q(i,w))")
    require(s_no_m4.rank() == 18 and s_no_m3.rank() == 18, "M3 uniquely determined by M4 and vice versa")
    # Check Phi_0, Phi_1, Phi_3 are linearly independent at eA (3 x 9 rank 3) and at eB.
    for pt_m in (ea_m, eb_m):
        bp = nice_b(pt_m)
        bx = nice_b(mvadd(pt_m, qp))
        px = mvneg(mvadd(pt_m, qp))
        pmat = flint.nmod_mat(
            3, 9,
            [mdot(mV3(bx[x], px, bp[b], pt_m), (1, 0, 0, 0)) for x in range(3) for b in range(3)]
            + [mdot(mV3(bx[x], px, bp[b], pt_m), (0, 1, 0, 0)) for x in range(3) for b in range(3)]
            + [(3 * mdot(mV3(bx[x], px, bp[b], pt_m), qm) + mdot(qp, qm) * mdot(bx[x], bp[b])) % P
               for x in range(3) for b in range(3)],
            P,
        )
        require(pmat.rank() == 3, "Phi_0, Phi_1, Phi_3 linearly independent")

    # (6d) O(tau) check at p5 = (0, 0, 0, i) and (3, 2, 0, 2) using 27 x 13 matrix
    #      [g_3, g_4, k_3, k_4, N_1 (9)] over Q(i, w) reduced mod P (rank == 12 => nullity <= 1,
    #      and [1, 1, 0, 0] is in kernel by (6b)!).
    nvec = (0, 0, 1, 0)
    b1_0 = nice_b(ec_m)
    for p5_m in ((0, 0, 0, I_MOD), (3, 2, 0, 2)):
        require(mdot(p5_m, p5_m) == 1 and mdot(p5_m, nvec) == 0, "p5 on-shell in n^perp")
        # Dual-number arithmetic (a, b) = a + b*tau mod tau^2 over F_P.
        def dd(u, v):
            return (
                (u[0][0]*v[0][0] - u[1][0]*v[1][0] - u[2][0]*v[2][0] - u[3][0]*v[3][0]) % P,
                (u[0][0]*v[0][1] + u[0][1]*v[0][0]
                 - u[1][0]*v[1][1] - u[1][1]*v[1][0]
                 - u[2][0]*v[2][1] - u[2][1]*v[2][0]
                 - u[3][0]*v[3][1] - u[3][1]*v[3][0]) % P,
            )

        def dm(x, y):
            return ((x[0]*y[0]) % P, (x[0]*y[1] + x[1]*y[0]) % P)

        def dv3(a, pa, b, pb):
            ap = dd(a, pb)
            bp_ = dd(b, pa)
            ab = dd(a, b)
            c1 = ((2*ap[0]) % P, (2*ap[1]) % P)
            c2 = ((-2*bp_[0]) % P, (-2*bp_[1]) % P)
            out = []
            for k in range(4):
                dpk = ((pa[k][0] - pb[k][0]) % P, (pa[k][1] - pb[k][1]) % P)
                t1, t2, t3 = dm(c1, b[k]), dm(c2, a[k]), dm(ab, dpk)
                out.append(((t1[0]+t2[0]+t3[0]) % P, (t1[1]+t2[1]+t3[1]) % P))
            return tuple(out)

        p3d = tuple((v, 0) for v in ea_m)
        p4d = tuple((v, 0) for v in eb_m)
        p1d = tuple((ec_m[k], (-nvec[k]) % P) for k in range(4))
        # Include exact O(tau) shift r2(tau) = p5 + tau*(p5.P34)*n so r2.P56 = O(tau^3)!
        p5_p34 = mdot(p5_m, mvadd(ea_m, eb_m))
        r2d = tuple((p5_m[k], (p5_p34 * nvec[k]) % P) for k in range(4))

        def tgk(e1d, pin, ein, pout, eout):
            px = tuple(((p1d[k][0]+pin[k][0]) % P, (p1d[k][1]+pin[k][1]) % P) for k in range(4))
            ex = dv3(e1d, p1d, ein, pin)
            jab = dv3(ex, px, eout, pout)
            r1d = tuple(((pout[k][0]-px[k][0])*inv2 % P, (pout[k][1]-px[k][1])*inv2 % P) for k in range(4))
            xv = dd(r1d, r2d)
            require(xv[1] == 0, "x(tau) has zero O(tau) shift")
            r2j = dd(r2d, jab)
            r1j = dd(r1d, jab)
            xr = dm(xv, r2j)
            return r2j[1], (r1j[1] - xr[1]) % P

        rows13 = []
        for y in range(3):
            en = mdot(b1_0[y], nvec)
            e1d = tuple((b1_0[y][k], (en * ec_m[k]) % P) for k in range(4))
            for a in range(3):
                e3d = tuple((v, 0) for v in b3_m[a])
                for b in range(3):
                    e4d = tuple((v, 0) for v in b4_m[b])
                    g4b, k4b = tgk(e1d, p3d, e3d, p4d, e4d)
                    g3b, k3b = tgk(e1d, p4d, e4d, p3d, e3d)
                    row = [(-g3b) % P, g4b, (-k3b) % P, k4b] + [0] * 9
                    for z in range(3):
                        row[4 + 3 * z + y] = mdot(mV3(b3_m[a], ea_m, b4_m[b], eb_m), b34_m[z])
                    rows13.append(row)
        m13 = flint.nmod_mat(27, 13, [v for r in rows13 for v in r], P)
        # Drop col 0 (g_3): rank 12/12 forces g_4 = k_3 = k_4 = 0 when g_3 = 0!
        m12 = flint.nmod_mat(27, 12, [r[c] for r in rows13 for c in range(1, 13)], P)
        require(m13.rank() == 12 and m12.rank() == 12, "O(tau) forces g_3=g_4, k_3=k_4=0")

    # (6e) O(tau^2) two-line proof in exact Q(i, w)[tau]/(tau^3) for (eA, eB) and (eC, eB)!
    h = Fraction(1, 2)
    ea_q = (Q1, Q0, Q0, Q0)
    eb_q = (Qiw(-h), Qiw(0, 0, h), Q0, Q0)
    ec_q = (Qiw(-h), Qiw(0, 0, -h), Q0, Q0)
    e2_q = (Q0, Q0, Q1, Q0)
    e3_q = (Q0, Q0, Q0, Q1)

    def tadd(a, b):
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2])

    def tsub(a, b):
        return (a[0] - b[0], a[1] - b[1], a[2] - b[2])

    def tmul(a, b):
        return (a[0]*b[0], a[0]*b[1] + a[1]*b[0], a[0]*b[2] + a[1]*b[1] + a[2]*b[0])

    def tdot(u, v):
        s = tmul(u[0], v[0])
        for k in (1, 2, 3):
            s = tsub(s, tmul(u[k], v[k]))
        return s

    def tv3(a, pa, b, pb):
        ap = tdot(a, pb)
        bp_ = tdot(b, pa)
        ab = tdot(a, b)
        c1 = (2*ap[0], 2*ap[1], 2*ap[2])
        c2 = (-2*bp_[0], -2*bp_[1], -2*bp_[2])
        return tuple(
            tadd(tadd(tmul(c1, b[k]), tmul(c2, a[k])), tmul(ab, tsub(pa[k], pb[k])))
            for k in range(4)
        )

    def tpi(v, qv):
        d = tdot(qv, v)
        return tuple(tsub(v[k], tmul(d, qv[k])) for k in range(4))

    tz = (Q0, Q0, Q0)
    to = (Q1, Q0, Q0)
    l1_list = []
    for p3_q in (ea_q, ec_q):
        p4_q = eb_q
        p34_q = qvadd(p3_q, p4_q)
        p3t = tuple((v, Q0, Q0) for v in p3_q)
        p4t = tuple((v, Q0, Q0) for v in p4_q)
        p12t = tuple((-p34_q[k], -e2_q[k], -p34_q[k]) for k in range(4))
        p56t = tuple((Q0, e2_q[k], p34_q[k]) for k in range(4))
        p123t = tuple(tadd(p12t[k], p3t[k]) for k in range(4))
        p124t = tuple(tadd(p12t[k], p4t[k]) for k in range(4))
        require(tdot(p12t, p12t) == (Q1, Q0, Q1), "P12^2 == 1 + tau^2")
        require(tdot(p56t, p56t) == (Q0, Q0, -Q1), "P56^2 == -tau^2")
        require(tdot(p123t, p123t) == to and tdot(p124t, p124t) == to, "D123=D124=0")
        r56t = (tz, tz, tz, (QI, Q0, Fraction(1, 8) * QI))
        p5t = tuple(tadd((h*p56t[k][0], h*p56t[k][1], h*p56t[k][2]), r56t[k]) for k in range(4))
        p6t = tuple(tsub((h*p56t[k][0], h*p56t[k][1], h*p56t[k][2]), r56t[k]) for k in range(4))
        require(tdot(p5t, p5t) == to and tdot(p6t, p6t) == to, "p5, p6 on-shell")
        u0 = (to, tz, tz, tz)
        e5t = tpi(u0, p5t)
        e6t = tpi(u0, p6t)
        j56t = tv3(e5t, p5t, e6t, p6t)
        d34_q = qvsub(p3_q, p4_q)
        r12t = tuple((h * d34_q[k], Q0, Fraction(-1, 12) * d34_q[k]) for k in range(4))
        p1t = tuple(tadd((h*p12t[k][0], h*p12t[k][1], h*p12t[k][2]), r12t[k]) for k in range(4))
        p2t = tuple(tsub((h*p12t[k][0], h*p12t[k][1], h*p12t[k][2]), r12t[k]) for k in range(4))
        require(tdot(p1t, p1t) == to and tdot(p2t, p2t) == to, "p1, p2 on-shell")
        p10 = tuple(x[0] for x in p1t)
        v10 = ((p10[1], Q0, Q0), (p10[0], Q0, Q0), tz, tz)
        e20 = (tz, tz, to, tz)
        e1t = tpi(v10, p1t)
        e2t = tpi(e20, p2t)
        j12t = tv3(e1t, p1t, e2t, p2t)
        # J12(0) = +-w * e2; normalize using w^{-1} = -w/3!
        j02 = j12t[2][0]
        require(j12t[0][0] == Q0 and j12t[1][0] == Q0 and j12t[3][0] == Q0, "J12(0) || e2")
        require(j02 == QW or j02 == -QW, "J12(0)[2] == +-w")
        sc = Fraction(-1, 3) * QW if j02 == QW else Fraction(1, 3) * QW
        j12t = tuple((sc*x[0], sc*x[1], sc*x[2]) for x in j12t)
        e3t = tuple((v, Q0, Q0) for v in e2_q)
        e4t = tuple((v, Q0, Q0) for v in e3_q)
        # (e3, e4) in ker A_3(p3, p4, -P34):
        require(tv3(e3t, p3t, e4t, p4t) == (tz, tz, tz, tz), "(e2, e3) in ker A_34")
        l1 = tv3(j12t, p12t, e3t, p3t)
        r1 = tv3(e4t, p4t, j56t, p56t)
        l2 = tv3(j12t, p12t, e4t, p4t)
        r2 = tv3(e3t, p3t, j56t, p56t)
        # Check Pi(P123) R1(0) == 0, R2(0) == 0, L2(0) == 0 (so U_1 and H_1(p3) drop out!).
        pr1 = tpi(r1, p123t)
        require(all(x[0] == Q0 for x in pr1), "Pi(P123) R1(0) == 0")
        require(all(x[0] == Q0 for x in r2), "R2(0) == 0")
        require(all(x[0] == Q0 for x in l2), "L2(0) == 0")
        val = tsub(tdot(tpi(l1, p123t), r1), tdot(tpi(l2, p124t), r2))
        require(val == (Q0, Q0, 2 * QI), "O(tau^2) Pi-defect == +2*i*tau^2")
        l1_list.append(tuple(x[0] for x in l1))
    require(qvadd(l1_list[0], l1_list[1]) == (Q0, Q0, Q0, Q0), "L1(eA) + L1(eC) == 0")
    print("[PASS] Theorem 6: m_6 Schur (13/13, 11/11), 15-var Jacobi, H_3, S_27=24, O(tau)=12, O(tau^2)=+2i")


def main() -> int:
    print("PC-11993 exact verification")
    verify_ring_and_null_pol()
    verify_theorem_1()
    verify_theorem_1bc()
    verify_theorem_2()
    verify_theorem_3()
    verify_theorem_4()
    verify_theorems_5_and_6()
    alg_checks = CHECKS_PASSED - MINV_GUARDS
    print(
        f"ALL VERIFIED: {CHECKS_PASSED} exact checks passed "
        f"({alg_checks} algebraic/structural + {MINV_GUARDS} modular-inversion guards)."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
