#!/usr/bin/env python3
"""Standalone exact-arithmetic verifier for PC-10923.

Uses only the Python standard library (fractions.Fraction and itertools).
Every calculation runs over Z, Q, or Q[i] with zero floating-point arithmetic,
zero external dependencies, zero network access, and zero assert statements.
All checks call require(), which raises RuntimeError on any discrepancy.

Run from any directory:
    python3 -W error -I -B verify.py
    python3 -W error -I -B -O verify.py
"""

from __future__ import annotations

from fractions import Fraction
import itertools


CHECK_COUNT = 0
SECTION_COUNTS: list[tuple[str, int]] = []
_CURRENT_SECTION = ""
_CURRENT_START = 0


def begin_section(name: str) -> None:
    global _CURRENT_SECTION, _CURRENT_START
    _CURRENT_SECTION = name
    _CURRENT_START = CHECK_COUNT


def end_section(summary: str) -> None:
    n = CHECK_COUNT - _CURRENT_START
    SECTION_COUNTS.append((_CURRENT_SECTION, n))
    print(f"[PASS] {_CURRENT_SECTION} ({n} checks): {summary}")


def require(cond: bool, msg: str) -> None:
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification error in {_CURRENT_SECTION}: {msg}")
    CHECK_COUNT += 1


def fact(n: int) -> int:
    if n < 0:
        raise RuntimeError("Negative factorial argument")
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


def binom(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    return fact(n) // (fact(k) * fact(n - k))


# ---------------------------------------------------------------------------
# Exact Gaussian rationals Q[i] and exact linear algebra over Q[i]
# ---------------------------------------------------------------------------

class QI:
    """Exact element re + im * i of Q[i]."""

    __slots__ = ("re", "im")

    def __init__(self, re: int | Fraction = 0, im: int | Fraction = 0) -> None:
        self.re = re if isinstance(re, Fraction) else Fraction(re)
        self.im = im if isinstance(im, Fraction) else Fraction(im)

    def is_zero(self) -> bool:
        return self.re == 0 and self.im == 0

    def conj(self) -> QI:
        return QI(self.re, -self.im)

    def __neg__(self) -> QI:
        return QI(-self.re, -self.im)

    def __add__(self, other: QI | int | Fraction) -> QI:
        if isinstance(other, QI):
            return QI(self.re + other.re, self.im + other.im)
        return QI(self.re + other, self.im)

    def __radd__(self, other: int | Fraction) -> QI:
        return QI(self.re + other, self.im)

    def __sub__(self, other: QI | int | Fraction) -> QI:
        if isinstance(other, QI):
            return QI(self.re - other.re, self.im - other.im)
        return QI(self.re - other, self.im)

    def __rsub__(self, other: int | Fraction) -> QI:
        return QI(other - self.re, -self.im)

    def __mul__(self, other: QI | int | Fraction) -> QI:
        if isinstance(other, QI):
            return QI(
                self.re * other.re - self.im * other.im,
                self.re * other.im + self.im * other.re,
            )
        return QI(self.re * other, self.im * other)

    def __rmul__(self, other: int | Fraction) -> QI:
        return QI(self.re * other, self.im * other)

    def inv(self) -> QI:
        norm2 = self.re * self.re + self.im * self.im
        if norm2 == 0:
            raise RuntimeError("Division by zero in Q[i]")
        return QI(Fraction(self.re, norm2), Fraction(-self.im, norm2))

    def __eq__(self, other: object) -> bool:
        if isinstance(other, QI):
            return self.re == other.re and self.im == other.im
        if isinstance(other, (int, Fraction)):
            return self.re == other and self.im == 0
        return False

    def __repr__(self) -> str:
        return f"({self.re}+{self.im}i)"


Q0 = QI(0, 0)
Q1 = QI(1, 0)
QI_UNIT = QI(0, 1)

Mat = list[list[QI]]


def mat_zero(r: int, c: int) -> Mat:
    return [[Q0 for _ in range(c)] for _ in range(r)]


def mat_eye(n: int) -> Mat:
    return [[Q1 if i == j else Q0 for j in range(n)] for i in range(n)]


def mat_add(a: Mat, b: Mat) -> Mat:
    return [[a[i][j] + b[i][j] for j in range(len(a[0]))] for i in range(len(a))]


def mat_sub(a: Mat, b: Mat) -> Mat:
    return [[a[i][j] - b[i][j] for j in range(len(a[0]))] for i in range(len(a))]


def mat_scale(s: QI | int | Fraction, a: Mat) -> Mat:
    return [[a[i][j] * s for j in range(len(a[0]))] for i in range(len(a))]


def mat_mul(a: Mat, b: Mat) -> Mat:
    r, m, c = len(a), len(a[0]), len(b[0])
    out = mat_zero(r, c)
    for i in range(r):
        ai = a[i]
        oi = out[i]
        for k in range(m):
            aik = ai[k]
            if aik.is_zero():
                continue
            bk = b[k]
            for j in range(c):
                bkj = bk[j]
                if not bkj.is_zero():
                    oi[j] = oi[j] + aik * bkj
    return out


def mat_comm(a: Mat, b: Mat) -> Mat:
    return mat_sub(mat_mul(a, b), mat_mul(b, a))


def mat_trans(a: Mat) -> Mat:
    return [[a[i][j] for i in range(len(a))] for j in range(len(a[0]))]


def mat_conj(a: Mat) -> Mat:
    return [[a[i][j].conj() for j in range(len(a[0]))] for i in range(len(a))]


def mat_dag(a: Mat) -> Mat:
    return [[a[i][j].conj() for i in range(len(a))] for j in range(len(a[0]))]


def mat_kron(a: Mat, b: Mat) -> Mat:
    ra, ca = len(a), len(a[0])
    rb, cb = len(b), len(b[0])
    out = mat_zero(ra * rb, ca * cb)
    for i in range(ra):
        for j in range(ca):
            aij = a[i][j]
            if aij.is_zero():
                continue
            for p in range(rb):
                for q in range(cb):
                    bpq = b[p][q]
                    if not bpq.is_zero():
                        out[i * rb + p][j * cb + q] = aij * bpq
    return out


def mat_eq(a: Mat, b: Mat) -> bool:
    if len(a) != len(b) or len(a[0]) != len(b[0]):
        return False
    for i in range(len(a)):
        for j in range(len(a[0])):
            if a[i][j] != b[i][j]:
                return False
    return True


def mat_is_zero(a: Mat) -> bool:
    return all(x.is_zero() for row in a for x in row)


def sparse_rref_nullspace(rows: list[dict[int, QI]], ncols: int) -> list[list[QI]]:
    """Exact sparse RREF over Q[i] returning a deterministic nullspace basis."""
    pivots: dict[int, dict[int, QI]] = {}
    for raw in rows:
        row = {c: v for c, v in raw.items() if not v.is_zero()}
        while row:
            lead = min(row)
            if lead in pivots:
                factor = row[lead]
                prow = pivots[lead]
                for c, pv in prow.items():
                    nv = row.get(c, Q0) - factor * pv
                    if nv.is_zero():
                        row.pop(c, None)
                    else:
                        row[c] = nv
            else:
                inv_lead = row[lead].inv()
                pivots[lead] = {c: v * inv_lead for c, v in row.items()}
                break
    piv_cols = sorted(pivots)
    # Back-substitute for reduced row echelon form.
    for idx in range(len(piv_cols) - 1, -1, -1):
        pc = piv_cols[idx]
        prow = pivots[pc]
        for j in range(idx):
            qc = piv_cols[j]
            qrow = pivots[qc]
            if pc in qrow:
                factor = qrow[pc]
                for c, pv in prow.items():
                    nv = qrow.get(c, Q0) - factor * pv
                    if nv.is_zero():
                        qrow.pop(c, None)
                    else:
                        qrow[c] = nv
    free_cols = [c for c in range(ncols) if c not in pivots]
    basis: list[list[QI]] = []
    for fc in free_cols:
        vec = [Q0 for _ in range(ncols)]
        vec[fc] = Q1
        for pc in piv_cols:
            if fc in pivots[pc]:
                vec[pc] = -pivots[pc][fc]
        basis.append(vec)
    return basis


def sparse_rank_q(rows: list[dict[int, Fraction]]) -> int:
    """Exact sparse row rank over Q."""
    pivots: dict[int, dict[int, Fraction]] = {}
    for raw in rows:
        row = {c: v for c, v in raw.items() if v != 0}
        while row:
            lead = min(row)
            if lead in pivots:
                factor = row[lead]
                for c, pv in pivots[lead].items():
                    nv = row.get(c, Fraction(0)) - factor * pv
                    if nv == 0:
                        row.pop(c, None)
                    else:
                        row[c] = nv
            else:
                inv_lead = Fraction(1, row[lead])
                pivots[lead] = {c: v * inv_lead for c, v in row.items()}
                break
    return len(pivots)


def intertwiners(left_gens: list[Mat], right_gens: list[Mat]) -> list[Mat]:
    """Solve X * R_k = L_k * X for all k, where L_k is m x m, R_k is n x n."""
    m = len(left_gens[0])
    n = len(right_gens[0])
    rows: list[dict[int, QI]] = []
    for lk, rk in zip(left_gens, right_gens):
        for i in range(m):
            for j in range(n):
                eq: dict[int, QI] = {}
                for t in range(n):
                    v = rk[t][j]
                    if not v.is_zero():
                        col = i * n + t
                        eq[col] = eq.get(col, Q0) + v
                for t in range(m):
                    v = lk[i][t]
                    if not v.is_zero():
                        col = t * n + j
                        eq[col] = eq.get(col, Q0) - v
                if eq:
                    rows.append(eq)
    ns = sparse_rref_nullspace(rows, m * n)
    return [[[vec[i * n + j] for j in range(n)] for i in range(m)] for vec in ns]


# ---------------------------------------------------------------------------
# Section 1: Root systems, h^vee - 1, height-raising, and Lemma 2.5 table
# ---------------------------------------------------------------------------

Vec = tuple[Fraction, ...]


def vdot(a: Vec, b: Vec) -> Fraction:
    return sum((x * y for x, y in zip(a, b)), Fraction(0))


def vadd(a: Vec, b: Vec) -> Vec:
    return tuple(x + y for x, y in zip(a, b))


def vsub(a: Vec, b: Vec) -> Vec:
    return tuple(x - y for x, y in zip(a, b))


def evec(n: int, i: int, val: int | Fraction = 1) -> Vec:
    return tuple(Fraction(val) if k == i else Fraction(0) for k in range(n))


def simple_roots(kind: str, n: int) -> list[Vec]:
    half = Fraction(1, 2)
    if kind == "A":
        return [vsub(evec(n + 1, i), evec(n + 1, i + 1)) for i in range(n)]
    if kind == "B":
        return [vsub(evec(n, i), evec(n, i + 1)) for i in range(n - 1)] + [evec(n, n - 1)]
    if kind == "C":
        return [vsub(evec(n, i), evec(n, i + 1)) for i in range(n - 1)] + [evec(n, n - 1, 2)]
    if kind == "D":
        return [vsub(evec(n, i), evec(n, i + 1)) for i in range(n - 1)] + [
            vadd(evec(n, n - 2), evec(n, n - 1))
        ]
    if kind == "G" and n == 2:
        return [
            (Fraction(1), Fraction(-1), Fraction(0)),
            (Fraction(-2), Fraction(1), Fraction(1)),
        ]
    if kind == "F" and n == 4:
        return [
            (Fraction(0), Fraction(1), Fraction(-1), Fraction(0)),
            (Fraction(0), Fraction(0), Fraction(1), Fraction(-1)),
            (Fraction(0), Fraction(0), Fraction(0), Fraction(1)),
            (half, -half, -half, -half),
        ]
    if kind == "E" and n in (6, 7, 8):
        # Bourbaki numbering in R^8; E_6 uses first 6, E_7 first 7, E_8 all 8.
        a1 = (half, -half, -half, -half, -half, -half, -half, half)
        a2 = vadd(evec(8, 0), evec(8, 1))
        a3 = vsub(evec(8, 1), evec(8, 0))
        a4 = vsub(evec(8, 2), evec(8, 1))
        a5 = vsub(evec(8, 3), evec(8, 2))
        a6 = vsub(evec(8, 4), evec(8, 3))
        a7 = vsub(evec(8, 5), evec(8, 4))
        a8 = vsub(evec(8, 6), evec(8, 5))
        return [a1, a2, a3, a4, a5, a6, a7, a8][:n]
    raise RuntimeError(f"Unknown root system {kind}_{n}")


def generate_positive_roots(delta: list[Vec]) -> tuple[list[tuple[int, ...]], list[list[int]]]:
    """Generate all positive roots in the simple-root basis via Cartan matrix."""
    r = len(delta)
    # Cartan matrix A[i][j] = 2 (alpha_i, alpha_j) / (alpha_j, alpha_j)
    cartan: list[list[int]] = []
    for i in range(r):
        row: list[int] = []
        for j in range(r):
            val = Fraction(2 * vdot(delta[i], delta[j]), vdot(delta[j], delta[j]))
            require(val.denominator == 1, "Cartan entry must be an integer")
            row.append(val.numerator)
        cartan.append(row)
    # BFS using simple reflections preserving the set of all roots; keep positive.
    seen: dict[tuple[int, ...], None] = {}
    queue: list[tuple[int, ...]] = []
    for i in range(r):
        c = tuple(1 if k == i else 0 for k in range(r))
        seen[c] = None
        queue.append(c)
    head = 0
    while head < len(queue):
        c = queue[head]
        head += 1
        for j in range(r):
            pairing = sum(c[i] * cartan[i][j] for i in range(r))
            nc = tuple(c[k] - (pairing if k == j else 0) for k in range(r))
            if all(x >= 0 for x in nc) and any(x > 0 for x in nc) and nc not in seen:
                seen[nc] = None
                queue.append(nc)
    return sorted(seen), cartan


def check_section_1() -> None:
    begin_section("Section 1: Root systems, h^vee - 1, and Lemma 2.5 classification")
    specs: list[tuple[str, int, int, int]] = []
    for n in range(1, 13):
        specs.append(("A", n, n * (n + 2), n))
    for n in range(2, 13):
        specs.append(("B", n, n * (2 * n + 1), 2 * n - 2))
    for n in range(3, 13):
        specs.append(("C", n, n * (2 * n + 1), n))
    for n in range(4, 13):
        specs.append(("D", n, n * (2 * n - 1), 2 * n - 3))
    specs.extend([
        ("G", 2, 14, 3),
        ("F", 4, 52, 8),
        ("E", 6, 78, 11),
        ("E", 7, 133, 17),
        ("E", 8, 248, 29),
    ])

    for kind, n, exp_dim, exp_hvm1 in specs:
        delta = simple_roots(kind, n)
        pos, _ = generate_positive_roots(delta)
        pos_map = {c: None for c in pos}
        require(n + 2 * len(pos) == exp_dim, f"{kind}_{n} dim mismatch")
        # Check unique maximal root theta (every beta != theta has beta + alpha_i in Phi^+).
        maximals: list[tuple[int, ...]] = []
        for beta in pos:
            has_up = False
            for i in range(n):
                nb = tuple(beta[k] + (1 if k == i else 0) for k in range(n))
                if nb in pos_map:
                    has_up = True
                    break
            if not has_up:
                maximals.append(beta)
        require(len(maximals) == 1, f"{kind}_{n} must have unique highest root")
        theta_c = maximals[0]
        amb = len(delta[0])
        theta_v = tuple(
            sum((theta_c[i] * delta[i][m] for i in range(n)), Fraction(0))
            for m in range(amb)
        )
        tt = vdot(theta_v, theta_v)
        # Pairing of each simple root with H_theta = 2 theta / (theta, theta).
        simple_pair = [Fraction(2 * vdot(delta[i], theta_v), tt) for i in range(n)]
        m1 = 0
        two_rho_h = 0
        for beta in pos:
            p = sum((beta[i] * simple_pair[i] for i in range(n)), Fraction(0))
            if beta == theta_c:
                require(p == 2, f"{kind}_{n} theta(H_theta) != 2")
            else:
                require(p == 0 or p == 1, f"{kind}_{n} beta(H_theta) not in {{0,1}}")
                if p == 1:
                    m1 += 1
            two_rho_h += p.numerator
        require(two_rho_h == m1 + 2, f"{kind}_{n} 2*rho(H_theta) != m1 + 2")
        require(m1 + 2 == 2 * exp_hvm1, f"{kind}_{n} h^vee - 1 mismatch")

    # Exhaustive check of complex-simple-as-real (2*(h^vee-1) <= D-1) and
    # absolutely simple (h^vee-1 <= D-1) against dim(a) >= D*(D+1)/2 for D = 4..100
    # (covering all exceptional complex-as-real thresholds, including E_8 at D = 59).
    exc = [("G", 2, 14, 3), ("F", 4, 52, 8), ("E", 6, 78, 11), ("E", 7, 133, 17), ("E", 8, 248, 29)]
    for d in range(4, 101):
        dim_g0 = d * (d + 1) // 2
        # Complex-simple-as-real: no candidate passes dim_a >= dim_g0 and 2*(h^vee-1) <= d-1.
        for n in range(1, d + 1):
            if 2 * n <= d - 1:
                require(n * (n + 2) < dim_g0, f"A_{n} complex-as-real at D={d}")
            if n >= 2 and 2 * (2 * n - 2) <= d - 1:
                require(n * (2 * n + 1) < dim_g0, f"B_{n} complex-as-real at D={d}")
            if n >= 3 and 2 * n <= d - 1:
                require(n * (2 * n + 1) < dim_g0, f"C_{n} complex-as-real at D={d}")
            if n >= 4 and 2 * (2 * n - 3) <= d - 1:
                require(n * (2 * n - 1) < dim_g0, f"D_{n} complex-as-real at D={d}")
        for kind, n, dim_a, hvm1 in exc:
            if 2 * hvm1 <= d - 1:
                require(dim_a < dim_g0, f"{kind}_{n} complex-as-real at D={d}")

        # Absolutely simple: check B_n, D_n, and exceptional candidates.
        for n in range(2, d + 2):
            if 2 * n - 2 <= d - 1 and n * (2 * n + 1) >= dim_g0:
                require(2 * n + 1 in (d + 1, d + 2), f"Unexpected B_{n} at D={d}")
        for n in range(4, d + 2):
            if 2 * n - 3 <= d - 1 and n * (2 * n - 1) >= dim_g0:
                require(2 * n in (d + 1, d + 2), f"Unexpected D_{n} at D={d}")
        exc_hits = [
            (kind, n) for kind, n, dim_a, hvm1 in exc
            if hvm1 <= d - 1 and dim_a >= dim_g0
        ]
        if d == 4:
            require(exc_hits == [("G", 2)], "D=4 exc hit")
        elif d == 9:
            require(exc_hits == [("F", 4)], "D=9 exc hit")
            require(52 - dim_g0 == 7 and 7 < d + 1, "F_4/so(10) dim check")
        elif d == 12:
            require(exc_hits == [("E", 6)], "D=12 exc hit")
            require(dim_g0 == 78 and 2 * 6 - 2 == 10 and 10 != 11, "E_6 vs B_6 check")
        else:
            require(exc_hits == [], f"Unexpected exc hit at D={d}: {exc_hits}")

    end_section(
        "47 root systems (A_1..12, B_2..12, C_3..12, D_4..12, G_2, F_4, E_6, E_7, E_8) "
        "and D=4..100 candidate sweep verified"
    )


# ---------------------------------------------------------------------------
# Section 2: so(D+1, C) small irreps, Clifford reality of so(1, D), sp(p, q)
# ---------------------------------------------------------------------------

def so_fund_weights_and_pos(m: int) -> tuple[list[Vec], list[Vec], Vec]:
    """Return (fundamental weights, positive roots, rho) for so(m, C), m >= 5."""
    half = Fraction(1, 2)
    r = m // 2
    pos: list[Vec] = []
    for i in range(r):
        for j in range(i + 1, r):
            pos.append(vsub(evec(r, i), evec(r, j)))
            pos.append(vadd(evec(r, i), evec(r, j)))
    if m % 2 == 1:
        for i in range(r):
            pos.append(evec(r, i))
        funds = [
            tuple(Fraction(1) if j <= k else Fraction(0) for j in range(r))
            for k in range(r - 1)
        ]
        funds.append(tuple(half for _ in range(r)))
    else:
        funds = [
            tuple(Fraction(1) if j <= k else Fraction(0) for j in range(r))
            for k in range(r - 2)
        ]
        funds.append(tuple(half if j < r - 1 else -half for j in range(r)))
        funds.append(tuple(half for _ in range(r)))
    rho = tuple(
        sum((a[j] for a in pos), Fraction(0)) * half for j in range(r)
    )
    return funds, pos, rho


def weyl_dim(lam: Vec, pos: list[Vec], rho: Vec) -> int:
    lp = vadd(lam, rho)
    num = Fraction(1)
    den = Fraction(1)
    for a in pos:
        num *= vdot(lp, a)
        den *= vdot(rho, a)
    val = Fraction(num, den)
    require(val.denominator == 1 and val.numerator >= 1, "Weyl dim must be positive int")
    return val.numerator


def clifford_so1d(d: int) -> tuple[list[Mat], list[int]]:
    """Build exact Q[i] gamma matrices for eta = diag(-1, +1, ..., +1) in R^{1, d}."""
    m = d + 1
    k = m // 2
    i2 = mat_eye(2)
    sx = [[Q0, Q1], [Q1, Q0]]
    sy = [[Q0, -QI_UNIT], [QI_UNIT, Q0]]
    sz = [[Q1, Q0], [Q0, -Q1]]
    # Build 2k Euclidean gamma matrices (size 2^k) satisfying {g_a, g_b} = 2 delta_{ab}.
    euc: list[Mat] = []
    for j in range(k):
        for p in (sx, sy):
            cur = [[Q1]]
            for t in range(k):
                if t < j:
                    cur = mat_kron(cur, sz)
                elif t == j:
                    cur = mat_kron(cur, p)
                else:
                    cur = mat_kron(cur, i2)
            euc.append(cur)
    if m % 2 == 1:
        cur = [[Q1]]
        for _ in range(k):
            cur = mat_kron(cur, sz)
        euc.append(cur)
    # Gamma_0 = i * euc[0] so Gamma_0^2 = -I; Gamma_1..Gamma_d = euc[1..d].
    gammas = [mat_scale(QI_UNIT, euc[0])] + euc[1:]
    eta = [-1] + [1] * d
    return gammas, eta


def check_section_2() -> None:
    begin_section("Section 2: so(D+1, C) irreps, so(1, D) spinor reality, and orbit bounds")

    # 2a. Enumerate all nontrivial irreps of so(D+1, C) with dim <= 2D - 2 for D = 4..14.
    expected_dims: dict[int, list[int]] = {
        4: [4, 5],
        5: [4, 4, 6],
        6: [7, 8],
        7: [8, 8, 8],
        8: [9],
        9: [10, 16, 16],
        10: [11],
        11: [12],
        12: [13],
        13: [14],
        14: [15],
    }
    for d in range(4, 15):
        m = d + 1
        bound = 2 * d - 2
        funds, pos, rho = so_fund_weights_and_pos(m)
        r = len(funds)
        # Verify monotonicity precondition: (varpi_i, alpha) >= 0 for all alpha in pos.
        for fw in funds:
            require(all(vdot(fw, a) >= 0 for a in pos), f"D={d} fund weight non-dominant")
        # BFS over Dynkin labels c != 0 with dim <= bound (complete by monotonicity).
        zero_c = tuple(0 for _ in range(r))
        seen: dict[tuple[int, ...], int] = {}
        queue: list[tuple[int, ...]] = [zero_c]
        head = 0
        while head < len(queue):
            c = queue[head]
            head += 1
            for i in range(r):
                nc = tuple(c[j] + (1 if j == i else 0) for j in range(r))
                if nc in seen:
                    continue
                lam = tuple(
                    sum((nc[j] * funds[j][t] for j in range(r)), Fraction(0))
                    for t in range(r)
                )
                dm = weyl_dim(lam, pos, rho)
                seen[nc] = dm
                if dm <= bound:
                    queue.append(nc)
        found = sorted(dm for dm in seen.values() if dm <= bound)
        require(found == expected_dims[d], f"D={d} small irreps {found} != {expected_dims[d]}")
        # Also check spinor dim 2^{floor(D/2)}, 2*varpi_1, and Lambda^2.
        require(weyl_dim(funds[-1], pos, rho) == 2 ** (d // 2), f"D={d} spinor dim")
        require(d * (d + 3) // 2 > bound, f"D={d} S^2_0 dim")
        require(d * (d + 1) // 2 > bound, f"D={d} Lambda^2 dim")
        if d >= 10:
            require(2 ** (d // 2) > bound, f"D={d} spinor > 2D-2")

    # Verify exact pairwise fundamental-weight dimensions cited in Lemma 2.3.
    pair_checks = [
        (4, [(0, 0, 14), (1, 1, 10), (0, 1, 16)]),
        (5, [(0, 0, 20), (1, 1, 10), (2, 2, 10), (1, 2, 15), (0, 1, 20), (0, 2, 20)]),
        (6, [(0, 0, 27), (2, 2, 35), (0, 2, 48)]),
        (7, [(0, 0, 35), (2, 2, 35), (3, 3, 35), (0, 2, 56), (0, 3, 56), (2, 3, 56)]),
        (9, [(0, 0, 54), (3, 3, 126), (4, 4, 126), (3, 4, 210), (0, 3, 144), (0, 4, 144)]),
    ]
    for d, triples in pair_checks:
        funds, pos, rho = so_fund_weights_and_pos(d + 1)
        for i, j, exp_dm in triples:
            dm = weyl_dim(vadd(funds[i], funds[j]), pos, rho)
            require(dm == exp_dm and dm > 2 * d - 2, f"D={d} w_{i+1}+w_{j+1} dim {dm} != {exp_dm}")

    # Check Lambda^2(4) = 5 + 1 for so(5, C) (used to exclude so(5, C) -> G_2).
    half = Fraction(1, 2)
    wts4 = [(s1 * half, s2 * half) for s1 in (-1, 1) for s2 in (-1, 1)]
    lam2_wts = sorted(vadd(wts4[i], wts4[j]) for i in range(4) for j in range(i + 1, 4))
    wts_5_plus_1 = sorted([
        (Fraction(1), Fraction(0)), (Fraction(-1), Fraction(0)),
        (Fraction(0), Fraction(1)), (Fraction(0), Fraction(-1)),
        (Fraction(0), Fraction(0)), (Fraction(0), Fraction(0)),
    ])
    require(lam2_wts == wts_5_plus_1, "Lambda^2(4) weights must equal 5 + 1")

    # 2b. Explicit Clifford-algebra checks for so(1, D), D in {4, 5, 6, 7, 9}.
    # Convention: [M_{AB}, M_{CD}] = eta_{BC} M_{AD} - eta_{AC} M_{BD} - eta_{BD} M_{AC} + eta_{AD} M_{BC}.
    # With Sigma_{AB} = (1/4) [Gamma_A, Gamma_B], check exact sign on all pairs.
    for d in (4, 5, 6, 7, 9):
        gammas, eta = clifford_so1d(d)
        m = d + 1
        sz = len(gammas[0])
        ident = mat_eye(sz)
        for a in range(m):
            for b in range(a, m):
                ac = mat_add(mat_mul(gammas[a], gammas[b]), mat_mul(gammas[b], gammas[a]))
                exp = mat_scale(2 * eta[a], ident) if a == b else mat_zero(sz, sz)
                require(mat_eq(ac, exp), f"D={d} Clifford ({a},{b})")
        sig: dict[tuple[int, int], Mat] = {}
        for a in range(m):
            for b in range(m):
                if a == b:
                    sig[(a, b)] = mat_zero(sz, sz)
                elif a < b:
                    sig[(a, b)] = mat_scale(Fraction(1, 2), mat_mul(gammas[a], gammas[b]))
                else:
                    sig[(a, b)] = mat_scale(-1, sig[(b, a)])
        # Check [Sigma_{AB}, Sigma_{CD}] = eta_{BC} Sigma_{AD} - ...
        # (For D <= 6 check all pairs; for D = 7, 9 check adjacent pairs plus (0, m-1) and (1, 3);
        #  the Clifford anticommutation relations above are checked on all pairs for every D.)
        pairs = [(a, b) for a in range(m) for b in range(a + 1, m)]
        check_pairs = pairs if d <= 6 else [(a, a + 1) for a in range(m - 1)] + [(0, m - 1), (1, 3)]
        for a, b in check_pairs:
            for c, e in check_pairs:
                lhs = mat_comm(sig[(a, b)], sig[(c, e)])
                rhs = mat_zero(sz, sz)
                if b == c:
                    rhs = mat_add(rhs, mat_scale(eta[b], sig[(a, e)]))
                if a == c:
                    rhs = mat_sub(rhs, mat_scale(eta[a], sig[(b, e)]))
                if b == e:
                    rhs = mat_sub(rhs, mat_scale(eta[b], sig[(a, c)]))
                if a == e:
                    rhs = mat_add(rhs, mat_scale(eta[a], sig[(b, c)]))
                require(mat_eq(lhs, rhs), f"D={d} so(1,D) comm ({a},{b}),({c},{e})")

        # Note: {Sigma_{a, a+1} : 0 <= a < d} generates so(1, d) as a Lie algebra!
        # Verify by checking Sigma_{a, b} = [Sigma_{a, b-1}, Sigma_{b-1, b}] for b >= a+2.
        for a in range(m):
            for b in range(a + 2, m):
                require(
                    mat_eq(mat_comm(sig[(a, b - 1)], sig[(b - 1, b)]), sig[(a, b)]),
                    f"D={d} generator chain ({a},{b})",
                )
        gens = [sig[(a, a + 1)] for a in range(d)]

        if d == 4:
            # Irreducible 4: End = C, C skew (symplectic), B quaternionic (B * conj(B) = -c I, c > 0).
            require(len(intertwiners(gens, gens)) == 1, "D=4 spinor irreducible")
            cs = intertwiners([mat_scale(-1, mat_trans(g)) for g in gens], gens)
            require(len(cs) == 1, "D=4 unique bilinear form")
            require(mat_eq(mat_trans(cs[0]), mat_scale(-1, cs[0])), "D=4 spinor symplectic")
            bs = intertwiners([mat_conj(g) for g in gens], gens)
            require(len(bs) == 1, "D=4 unique conjugate-linear map")
            # If B * g = conj(g) * B, then J(v) = conj(B * v) commutes with g, and J^2(v) = conj(B) * B * v.
            j2 = mat_mul(mat_conj(bs[0]), bs[0])
            c0 = j2[0][0]
            require(c0.im == 0 and c0.re < 0 and mat_eq(j2, mat_scale(c0, ident)),
                    f"D=4 spinor must be quaternionic, got {c0}")
            # Also verify no real structure on 4 (since any other B' = z B gives |z|^2 c0 < 0).

        elif d == 5:
            # Volume element omega = Gamma_0 ... Gamma_5; check omega^2 = +I and diagonal!
            omega = ident
            for g in gammas:
                omega = mat_mul(omega, g)
            require(mat_eq(mat_mul(omega, omega), ident), "D=5 omega^2 = +I")
            for g in gens:
                require(mat_is_zero(mat_comm(omega, g)), "D=5 omega commutes with so(1,5)")
            # Extract +1 and -1 eigenspaces (in our Pauli basis omega is diagonal!).
            plus_idx = [i for i in range(sz) if omega[i][i] == Q1]
            minus_idx = [i for i in range(sz) if omega[i][i] == QI(-1, 0)]
            require(len(plus_idx) == 4 and len(minus_idx) == 4, "D=5 omega diagonal 4+4")
            for i in range(sz):
                for j in range(sz):
                    if i != j:
                        require(omega[i][j].is_zero(), "D=5 omega off-diag")
            gp = [[[g[i][j] for j in plus_idx] for i in plus_idx] for g in gens]
            gm = [[[g[i][j] for j in minus_idx] for i in minus_idx] for g in gens]
            id4 = mat_eye(4)
            require(len(intertwiners(gp, gp)) == 1, "D=5 4 irred")
            require(len(intertwiners(gm, gm)) == 1, "D=5 4* irred")
            require(len(intertwiners(gp, gm)) == 0, "D=5 4 != 4*")
            # 4 is not self-dual; (4)^* == 4*.
            require(len(intertwiners([mat_scale(-1, mat_trans(g)) for g in gp], gp)) == 0,
                    "D=5 4 not self-dual")
            require(len(intertwiners([mat_scale(-1, mat_trans(g)) for g in gm], gp)) == 1,
                    "D=5 (4)^* == 4*")
            # conj(4) == 4 (quaternionic), conj(4) != 4*, no invariant Hermitian form on 4 or 4*.
            bp = intertwiners([mat_conj(g) for g in gp], gp)
            require(len(bp) == 1, "D=5 conj(4) == 4")
            j2p = mat_mul(mat_conj(bp[0]), bp[0])
            cp = j2p[0][0]
            require(cp.im == 0 and cp.re < 0 and mat_eq(j2p, mat_scale(cp, id4)),
                    f"D=5 4 must be quaternionic, got {cp}")
            bm = intertwiners([mat_conj(g) for g in gm], gm)
            require(len(bm) == 1, "D=5 conj(4*) == 4*")
            j2m = mat_mul(mat_conj(bm[0]), bm[0])
            cm = j2m[0][0]
            require(cm.im == 0 and cm.re < 0 and mat_eq(j2m, mat_scale(cm, id4)),
                    f"D=5 4* must be quaternionic, got {cm}")
            require(len(intertwiners([mat_conj(g) for g in gm], gp)) == 0,
                    "D=5 conj(4) != 4*")
            require(len(intertwiners([mat_scale(-1, mat_dag(g)) for g in gp], gp)) == 0,
                    "D=5 no Hermitian form on 4")
            require(len(intertwiners([mat_scale(-1, mat_dag(g)) for g in gm], gm)) == 0,
                    "D=5 no Hermitian form on 4*")
            # Hence on 4 + 4*, every conjugate-linear intertwiner is block-diagonal (z1 B_+, z2 B_-)
            # with J^2 = diag(|z1|^2 cp I_4, |z2|^2 cm I_4) <= 0, never +I_8.
            require(len(intertwiners([mat_conj(g) for g in gens], gens)) == 2,
                    "D=5 Hom(4+4*, conj(4+4*)) dim 2")

        elif d == 6:
            require(len(intertwiners(gens, gens)) == 1, "D=6 8 irred")
            cs = intertwiners([mat_scale(-1, mat_trans(g)) for g in gens], gens)
            require(len(cs) == 1, "D=6 unique bilinear form")
            require(mat_eq(mat_trans(cs[0]), cs[0]), "D=6 8 orthogonal (not symplectic)")

        elif d == 7:
            omega = ident
            for g in gammas:
                omega = mat_mul(omega, g)
            require(mat_eq(mat_mul(omega, omega), mat_scale(-1, ident)), "D=7 omega^2 = -I")
            for g in gens:
                require(mat_is_zero(mat_comm(omega, g)), "D=7 [omega, g] = 0")
            plus_idx = [i for i in range(sz) if omega[i][i] == QI_UNIT]
            minus_idx = [i for i in range(sz) if omega[i][i] == -QI_UNIT]
            require(len(plus_idx) == 8 and len(minus_idx) == 8, "D=7 omega diagonal 8+8")
            for i in range(sz):
                for j in range(sz):
                    if i != j:
                        require(omega[i][j].is_zero(), "D=7 omega off-diag")
            gp = [[[g[i][j] for j in plus_idx] for i in plus_idx] for g in gens]
            gm = [[[g[i][j] for j in minus_idx] for i in minus_idx] for g in gens]
            require(len(intertwiners(gp, gp)) == 1, "D=7 8_s irred")
            require(len(intertwiners(gm, gm)) == 1, "D=7 8_c irred")
            require(len(intertwiners(gp, gm)) == 0, "D=7 8_s != 8_c")
            # Both 8_s and 8_c are orthogonal (symmetric C), and conj(8_s) == 8_c != 8_s.
            for label, gg in (("8_s", gp), ("8_c", gm)):
                cs = intertwiners([mat_scale(-1, mat_trans(g)) for g in gg], gg)
                require(len(cs) == 1 and mat_eq(mat_trans(cs[0]), cs[0]),
                        f"D=7 {label} orthogonal")
                require(len(intertwiners([mat_conj(g) for g in gg], gg)) == 0,
                        f"D=7 {label} not self-conjugate (complex type)")
            require(len(intertwiners([mat_conj(g) for g in gm], gp)) == 1,
                    "D=7 conj(8_s) == 8_c")

        elif d == 9:
            # Verify 16 != 16* and irreducibility of 16, 16* via explicit Clifford intertwiners.
            omega = ident
            for g in gammas:
                omega = mat_mul(omega, g)
            require(mat_eq(mat_mul(omega, omega), ident), "D=9 omega^2 = +I")
            for g in gens:
                require(mat_is_zero(mat_comm(omega, g)), "D=9 [omega, g] = 0")
            plus_idx = [i for i in range(sz) if omega[i][i] == Q1]
            minus_idx = [i for i in range(sz) if omega[i][i] == QI(-1, 0)]
            require(len(plus_idx) == 16 and len(minus_idx) == 16, "D=9 omega diagonal 16+16")
            for i in range(sz):
                for j in range(sz):
                    if i != j:
                        require(omega[i][j].is_zero(), "D=9 omega off-diag")
            gp = [[[g[i][j] for j in plus_idx] for i in plus_idx] for g in gens]
            gm = [[[g[i][j] for j in minus_idx] for i in minus_idx] for g in gens]
            require(len(intertwiners(gp, gp)) == 1, "D=9 16 irred")
            require(len(intertwiners(gm, gm)) == 1, "D=9 16* irred")
            require(len(intertwiners([mat_scale(-1, mat_trans(g)) for g in gp], gp)) == 0,
                    "D=9 16 not self-dual")
            require(len(intertwiners([mat_scale(-1, mat_trans(g)) for g in gm], gm)) == 0,
                    "D=9 16* not self-dual")
            require(len(intertwiners([mat_scale(-1, mat_trans(g)) for g in gm], gp)) == 1,
                    "D=9 (16)^* == 16*")

    # 2c. Verify sp(p, q) Cartan decomposition and dim [k_C, X] >= 2(p+q) - 1.
    def symp_j(n: int) -> list[list[Fraction]]:
        j = [[Fraction(0) for _ in range(2 * n)] for _ in range(2 * n)]
        for i in range(n):
            j[i][n + i] = Fraction(1)
            j[n + i][i] = Fraction(-1)
        return j

    def sp_basis(n: int) -> list[list[list[Fraction]]]:
        # A = J * S for symmetric S (dim n*(2n+1)); check A^T J + J A = 0.
        j = symp_j(n)
        m = 2 * n
        out = []
        for a in range(m):
            for b in range(a, m):
                s = [[Fraction(0) for _ in range(m)] for _ in range(m)]
                s[a][b] = Fraction(1)
                s[b][a] = Fraction(1)
                mat = [
                    [sum((j[i][k] * s[k][l] for k in range(m)), Fraction(0)) for l in range(m)]
                    for i in range(m)
                ]
                out.append(mat)
        return out

    for p, q, d_val in ((1, 2, 4), (1, 3, 5), (2, 2, 5)):
        ba = sp_basis(p)
        bb = sp_basis(q)
        jp = symp_j(p)
        jq = symp_j(q)
        require(len(ba) == p * (2 * p + 1) and len(bb) == q * (2 * q + 1), "sp basis dim")
        # Check A^T J + J A = 0 and B^T J + J B = 0 for all basis elements.
        for mat in ba:
            for i in range(2 * p):
                for l in range(2 * p):
                    v = sum((mat[k][i] * jp[k][l] + jp[i][k] * mat[k][l] for k in range(2 * p)), Fraction(0))
                    require(v == 0, "sp(2p) relation")
        for mat in bb:
            for i in range(2 * q):
                for l in range(2 * q):
                    v = sum((mat[k][i] * jq[k][l] + jq[i][k] * mat[k][l] for k in range(2 * q)), Fraction(0))
                    require(v == 0, "sp(2q) relation")
        # Test matrices X of every rank 1..min(2p, 2q), including isotropic (nilpotent) ones.
        tests: list[list[list[Fraction]]] = []
        for rk in range(1, min(2 * p, 2 * q) + 1):
            x = [[Fraction(0) for _ in range(2 * q)] for _ in range(2 * p)]
            for t in range(rk):
                x[t][t] = Fraction(1)
            tests.append(x)
        # Also test a rank-1 and a mixed-index matrix.
        xm = [[Fraction(0) for _ in range(2 * q)] for _ in range(2 * p)]
        xm[0][0] = Fraction(1)
        xm[p][q] = Fraction(1)
        tests.append(xm)
        for x in tests:
            # Verify Y = -J_q^{-1} X^T J_p = +J_q X^T J_p (since J_q^2 = -I)
            # gives [[0, X], [Y, 0]] in sp(2p+2q, C).
            y = [
                [
                    sum((jq[i][a] * x[b][a] * jp[b][l] for a in range(2 * q) for b in range(2 * p)), Fraction(0))
                    for l in range(2 * p)
                ]
                for i in range(2 * q)
            ]
            # Conditions: X^T J_p + J_q Y = 0 and Y^T J_q + J_p X = 0.
            for i in range(2 * q):
                for l in range(2 * p):
                    v = sum((x[b][i] * jp[b][l] for b in range(2 * p)), Fraction(0))
                    v += sum((jq[i][a] * y[a][l] for a in range(2 * q)), Fraction(0))
                    require(v == 0, "sp(p,q) p_C embedding (2,1)")
            for i in range(2 * p):
                for l in range(2 * q):
                    v = sum((y[b][i] * jq[b][l] for b in range(2 * q)), Fraction(0))
                    v += sum((jp[i][a] * x[a][l] for a in range(2 * p)), Fraction(0))
                    require(v == 0, "sp(p,q) p_C embedding (1,2)")
            # Compute dim {A X - X B}.
            rows: list[dict[int, Fraction]] = []
            for a in ba:
                row: dict[int, Fraction] = {}
                for i in range(2 * p):
                    for l in range(2 * q):
                        v = sum((a[i][k] * x[k][l] for k in range(2 * p)), Fraction(0))
                        if v != 0:
                            row[i * 2 * q + l] = v
                rows.append(row)
            for b in bb:
                row = {}
                for i in range(2 * p):
                    for l in range(2 * q):
                        v = -sum((x[i][k] * b[k][l] for k in range(2 * q)), Fraction(0))
                        if v != 0:
                            row[i * 2 * q + l] = v
                rows.append(row)
            odim = sparse_rank_q(rows)
            require(odim >= 2 * (p + q) - 1 and odim > d_val - 1,
                    f"sp({p},{q}) orbit dim {odim}")
            # Also verify the explicit proof's J_q v not parallel to w when v^T w = 1.
            # Pick w = e_0 (X e_0 = e_0 != 0), y_vec = e_0 (v = X^T e_0 = e_0).
            jv = [jq[i][0] for i in range(2 * q)]
            require(jv[q] == -1 and any(jv[i] != 0 for i in range(1, 2 * q)), "Jv not in C*w")

    # 2d. Verify so(1, m) nilpotent orbit dim = m - 1 for m = 4..9,
    #     [K_A, K_B] = +- M_{AB} signs, and Lemma 2.4 sl_2(R) triple (2 M_{01}, M_{02} +- M_{12}).
    for m in range(4, 10):
        # Null vector z = (1, i, 0, ..., 0) in C^m.
        z = [Q1, QI_UNIT] + [Q0] * (m - 2)
        require(sum((x * x for x in z), Q0).is_zero(), "z is null")
        rows_qi: list[dict[int, QI]] = []
        for a in range(m):
            for b in range(a + 1, m):
                # (e_a e_b^T - e_b e_a^T) z = z_b e_a - z_a e_b
                row_qi: dict[int, QI] = {}
                if not z[b].is_zero():
                    row_qi[a] = z[b]
                if not z[a].is_zero():
                    row_qi[b] = -z[a]
                if row_qi:
                    rows_qi.append(row_qi)
        ns = sparse_rref_nullspace(rows_qi, m)
        require(m - len(ns) == m - 1, f"so(1,{m}) orbit dim != {m-1}")

    for sgn in (-1, 1):
        # eta = [sgn, -1, +1, +1, +1, +1] (sgn=-1 -> so(2,4), sgn=+1 -> so(1,5)).
        eta = [sgn, -1, 1, 1, 1, 1]
        def mgen(a: int, b: int) -> Mat:
            mat = mat_zero(6, 6)
            mat[a][b] = mat[a][b] + eta[b]
            mat[b][a] = mat[b][a] - eta[a]
            return mat
        for a in range(1, 6):
            for b in range(1, 6):
                require(
                    mat_eq(mat_comm(mgen(0, a), mgen(0, b)), mat_scale(-sgn, mgen(a, b))),
                    f"[K_A, K_B] sign for sgn={sgn}",
                )
        # Lemma 2.4 sl_2(R) triple: H = 2 M_{01}, X_+- = M_{02} +- M_{12} (indices 1,2,3).
        h = mat_scale(2, mgen(1, 2))
        xp = mat_add(mgen(1, 3), mgen(2, 3))
        xm = mat_sub(mgen(1, 3), mgen(2, 3))
        require(mat_eq(mat_comm(h, xp), mat_scale(2, xp)), "sl2 [H, X+]")
        require(mat_eq(mat_comm(h, xm), mat_scale(-2, xm)), "sl2 [H, X-]")
        require(mat_eq(mat_comm(xp, xm), h), "sl2 [X+, X-]")
        # Also verify [M_{0D}, M_{-1, D} - M_{-1, 0}] = -(M_{-1, D} - M_{-1, 0}) (Theorem 2(a)).
        if sgn == -1:
            kstar = mat_sub(mgen(0, 5), mgen(0, 1))
            require(mat_eq(mat_comm(mgen(1, 5), kstar), mat_scale(-1, kstar)), "Thm 2(a) [M_0D, K_*]")

    end_section(
        "so(D+1, C) irreps for D=4..14, Clifford spinor reality/duality for D=4,5,6,7,9, "
        "sp(1,2)/sp(1,3)/sp(2,2) and so(1,m) orbit bounds, and sl_2/sign identities verified"
    )


# ---------------------------------------------------------------------------
# Section 3: Exact PBW algebra U(so(2, D)) and Lemma 2.7 singleton classification
# ---------------------------------------------------------------------------

PBW = dict[tuple[int, ...], QI]


class USo2D:
    """Exact PBW normal-orderer for U(so(2, D)_C) with order P < M < E < K."""

    def __init__(self, d: int) -> None:
        self.d = d
        # Indices:
        #   0 .. d-1: P_0 .. P_{d-1}
        #   d .. d + d(d-1)/2 - 1: M_{ij} (i < j)
        #   next: E
        #   last d: K_0 .. K_{d-1}
        self.p_idx = list(range(d))
        self.m_idx: dict[tuple[int, int], int] = {}
        cur = d
        for i in range(d):
            for j in range(i + 1, d):
                self.m_idx[(i, j)] = cur
                cur += 1
        self.e_idx = cur
        cur += 1
        self.k_idx = list(range(cur, cur + d))
        self.ngens = cur + d
        # Precompute bracket table [g_a, g_b] for a > b as list of (idx, int_coeff).
        self.br: dict[tuple[int, int], list[tuple[int, int]]] = {}

        def add_m(lst: list[tuple[int, int]], i: int, j: int, c: int) -> None:
            if i == j or c == 0:
                return
            if i < j:
                lst.append((self.m_idx[(i, j)], c))
            else:
                lst.append((self.m_idx[(j, i)], -c))

        # [M_{ij}, P_k] = delta_{jk} P_i - delta_{ik} P_j
        for (i, j), mi in self.m_idx.items():
            for k in range(d):
                lst: list[tuple[int, int]] = []
                if j == k:
                    lst.append((self.p_idx[i], 1))
                if i == k:
                    lst.append((self.p_idx[j], -1))
                if lst:
                    self.br[(mi, self.p_idx[k])] = lst
        # [M_{ij}, M_{kl}]
        for (i, j), mi in self.m_idx.items():
            for (k, l), mk in self.m_idx.items():
                if mi <= mk:
                    continue
                lst = []
                if j == k:
                    add_m(lst, i, l, 1)
                if i == k:
                    add_m(lst, j, l, -1)
                if j == l:
                    add_m(lst, i, k, -1)
                if i == l:
                    add_m(lst, j, k, 1)
                if lst:
                    self.br[(mi, mk)] = lst
        # [E, P_i] = P_i
        for i in range(d):
            self.br[(self.e_idx, self.p_idx[i])] = [(self.p_idx[i], 1)]
        # [K_i, P_j] = 2 delta_{ij} E - 2 M_{ij}
        for i in range(d):
            for j in range(d):
                lst = []
                if i == j:
                    lst.append((self.e_idx, 2))
                add_m(lst, i, j, -2)
                self.br[(self.k_idx[i], self.p_idx[j])] = lst
        # [K_k, M_{ij}] = -[M_{ij}, K_k] = -delta_{jk} K_i + delta_{ik} K_j
        for k in range(d):
            for (i, j), mi in self.m_idx.items():
                lst = []
                if j == k:
                    lst.append((self.k_idx[i], -1))
                if i == k:
                    lst.append((self.k_idx[j], 1))
                if lst:
                    self.br[(self.k_idx[k], mi)] = lst
        # [K_i, E] = K_i (since [E, K_i] = -K_i)
        for i in range(d):
            self.br[(self.k_idx[i], self.e_idx)] = [(self.k_idx[i], 1)]

    def one(self) -> PBW:
        return {(): Q1}

    def gen(self, idx: int, c: QI = Q1) -> PBW:
        return {} if c.is_zero() else {(idx,): c}

    def P(self, i: int) -> PBW:
        return self.gen(self.p_idx[i])

    def K(self, i: int) -> PBW:
        return self.gen(self.k_idx[i])

    def E(self) -> PBW:
        return self.gen(self.e_idx)

    def M(self, i: int, j: int) -> PBW:
        if i == j:
            return {}
        if i < j:
            return self.gen(self.m_idx[(i, j)])
        return self.gen(self.m_idx[(j, i)], QI(-1, 0))

    @staticmethod
    def add(a: PBW, b: PBW) -> PBW:
        out = dict(a)
        for w, c in b.items():
            nc = out.get(w, Q0) + c
            if nc.is_zero():
                out.pop(w, None)
            else:
                out[w] = nc
        return out

    @staticmethod
    def sub(a: PBW, b: PBW) -> PBW:
        out = dict(a)
        for w, c in b.items():
            nc = out.get(w, Q0) - c
            if nc.is_zero():
                out.pop(w, None)
            else:
                out[w] = nc
        return out

    @staticmethod
    def scale(s: QI | int | Fraction, a: PBW) -> PBW:
        qs = s if isinstance(s, QI) else QI(s, 0)
        if qs.is_zero():
            return {}
        return {w: c * qs for w, c in a.items()}

    def _insert_left(self, g: int, word: tuple[int, ...], coeff: QI, out: PBW) -> None:
        """Accumulate coeff * g * word (word already sorted) into out."""
        # Find first position where word[pos] >= g.
        n = len(word)
        if n == 0 or g <= word[0]:
            nw = (g,) + word
            nc = out.get(nw, Q0) + coeff
            if nc.is_zero():
                out.pop(nw, None)
            else:
                out[nw] = nc
            return
        # g * (w_0 ... w_{p-1} w_p ...) = w_0 ... w_{p-1} g w_p ...
        #   + sum_{t=0}^{p-1} w_0 ... w_{t-1} [g, w_t] w_{t+1} ...
        p = 0
        while p < n and word[p] < g:
            p += 1
        nw = word[:p] + (g,) + word[p:]
        nc = out.get(nw, Q0) + coeff
        if nc.is_zero():
            out.pop(nw, None)
        else:
            out[nw] = nc
        for t in range(p):
            terms = self.br.get((g, word[t]))
            if not terms:
                continue
            prefix = word[:t]
            suffix = word[t + 1:]
            for h, hc in terms:
                # Normalize h * suffix, then insert prefix from right to left.
                tmp: PBW = {}
                self._insert_left(h, suffix, coeff * hc, tmp)
                for q in range(len(prefix) - 1, -1, -1):
                    nxt: PBW = {}
                    pq = prefix[q]
                    for tw, tc in tmp.items():
                        self._insert_left(pq, tw, tc, nxt)
                    tmp = nxt
                for tw, tc in tmp.items():
                    nv = out.get(tw, Q0) + tc
                    if nv.is_zero():
                        out.pop(tw, None)
                    else:
                        out[tw] = nv

    def mul(self, a: PBW, b: PBW) -> PBW:
        out: PBW = {}
        for wa, ca in a.items():
            cur = self.scale(ca, b)
            for q in range(len(wa) - 1, -1, -1):
                nxt: PBW = {}
                gq = wa[q]
                for wb, cb in cur.items():
                    self._insert_left(gq, wb, cb, nxt)
                cur = nxt
            for w, c in cur.items():
                nv = out.get(w, Q0) + c
                if nv.is_zero():
                    out.pop(w, None)
                else:
                    out[w] = nv
        return out

    def comm(self, a: PBW, b: PBW) -> PBW:
        return self.sub(self.mul(a, b), self.mul(b, a))

    def mod_right_k(self, a: PBW) -> PBW:
        k0 = self.k_idx[0]
        return {w: c for w, c in a.items() if (not w or w[-1] < k0)}


def c_k(d: int, mu: Vec) -> Fraction:
    return sum((mu[a] * (mu[a] + d - 2 * (a + 1)) for a in range(len(mu))), Fraction(0))


def is_dominant_so(d: int, mu: Vec) -> bool:
    r = d // 2
    if len(mu) != r:
        return False
    for a in range(r - 1):
        if mu[a] < mu[a + 1]:
            return False
    if d % 2 == 1:
        return mu[-1] >= 0
    return mu[-2] >= abs(mu[-1])


def dominant_so_weights(d: int, max_f1: int) -> list[Vec]:
    r = d // 2
    out: list[Vec] = []
    for parity in (0, 1):
        vals = [Fraction(2 * k + parity, 2) for k in range(max_f1 + 1) if 2 * k + parity <= 2 * max_f1]
        def rec(prefix: list[Fraction]) -> None:
            idx = len(prefix)
            if idx == r:
                out.append(tuple(prefix))
                return
            hi = prefix[-1] if prefix else Fraction(max_f1)
            if idx < r - 1 or d % 2 == 1:
                for v in vals:
                    if v <= hi:
                        rec(prefix + [v])
            else:
                for v in vals:
                    if v <= hi:
                        if v > 0:
                            rec(prefix + [-v])
                        rec(prefix + [v])
        rec([])
    return sorted(out)


def check_section_3() -> None:
    begin_section("Section 3: Exact PBW U(so(2, D)) and Lemma 2.7 singleton classification")

    # 3a. Verify Jacobi identity (via comparison with explicit (D+2)x(D+2) fundamental rep)
    #     and all U(so(2, D)) identities in exact PBW normal order for D = 4, 5, 6.
    for d in (4, 5, 6):
        u = USo2D(d)
        # Verify bracket table matches explicit (D+2)x(D+2) matrices of so(2, D).
        n = d + 2
        eta = [-1, -1] + [1] * d
        def mmat(a: int, b: int) -> Mat:
            mat = mat_zero(n, n)
            mat[a][b] = mat[a][b] + eta[b]
            mat[b][a] = mat[b][a] - eta[a]
            return mat
        rep: list[Mat] = [mat_zero(n, n) for _ in range(u.ngens)]
        for i in range(d):
            rep[u.p_idx[i]] = mat_add(mmat(1, 2 + i), mat_scale(QI_UNIT, mmat(0, 2 + i)))
            rep[u.k_idx[i]] = mat_add(mat_scale(-1, mmat(1, 2 + i)), mat_scale(QI_UNIT, mmat(0, 2 + i)))
        for (i, j), mi in u.m_idx.items():
            rep[mi] = mmat(2 + i, 2 + j)
        rep[u.e_idx] = mat_scale(-QI_UNIT, mmat(0, 1))
        for a in range(u.ngens):
            for b in range(a):
                lhs = mat_comm(rep[a], rep[b])
                rhs = mat_zero(n, n)
                for h, hc in u.br.get((a, b), []):
                    rhs = mat_add(rhs, mat_scale(hc, rep[h]))
                require(mat_eq(lhs, rhs), f"D={d} PBW bracket ({a},{b})")

        # Verify automorphism tau: E -> -E, P_i -> -K_i, K_i -> -P_i, M_{ij} -> M_{ij}.
        def tau(idx: int) -> PBW:
            if idx in u.p_idx:
                return u.scale(-1, u.K(idx))
            if idx in u.k_idx:
                return u.scale(-1, u.P(idx - u.k_idx[0]))
            if idx == u.e_idx:
                return u.scale(-1, u.E())
            return u.gen(idx)
        for a in range(u.ngens):
            for b in range(a):
                lhs_t = u.comm(tau(a), tau(b))
                rhs_t: PBW = {}
                for h, hc in u.br.get((a, b), []):
                    rhs_t = u.add(rhs_t, u.scale(hc, tau(h)))
                require(lhs_t == rhs_t, f"D={d} tau automorphism ({a},{b})")

        # Build P^2, C_K, P_+, K_-, P_-, K_+, H_1.
        psq: PBW = {}
        for i in range(d):
            psq = u.add(psq, u.mul(u.P(i), u.P(i)))
        ck: PBW = {}
        for i in range(d):
            for j in range(i + 1, d):
                ck = u.sub(ck, u.mul(u.M(i, j), u.M(i, j)))
        h1 = u.scale(-QI_UNIT, u.M(0, 1))
        pp = u.add(u.P(0), u.scale(QI_UNIT, u.P(1)))
        km = u.sub(u.K(0), u.scale(QI_UNIT, u.K(1)))
        pm = u.sub(u.P(0), u.scale(QI_UNIT, u.P(1)))
        kp = u.add(u.K(0), u.scale(QI_UNIT, u.K(1)))

        require(u.comm(h1, pp) == pp, f"D={d} [H1, P+]")
        require(u.comm(h1, km) == u.scale(-1, km), f"D={d} [H1, K-]")
        require(u.comm(h1, pm) == u.scale(-1, pm), f"D={d} [H1, P-]")
        require(u.comm(h1, kp) == kp, f"D={d} [H1, K+]")
        require(u.comm(km, pp) == u.scale(4, u.add(u.E(), h1)), f"D={d} [K-, P+]")
        require(u.comm(kp, pm) == u.scale(4, u.sub(u.E(), h1)), f"D={d} [K+, P-]")
        require(u.comm(pm, kp) == u.scale(4, u.sub(h1, u.E())), f"D={d} [P-, K+]")
        require(u.comm(km, pm) == {}, f"D={d} [K-, P-]")
        require(u.comm(kp, pp) == {}, f"D={d} [K+, P+]")
        require(u.comm(u.E(), psq) == u.scale(2, psq), f"D={d} [E, P^2]")

        # Verify P_+, K_+ commute with all positive root vectors of so(D, C),
        # and M_{+, j} is a linear combination of positive root vectors (H_1 weight +1).
        for j in range(2, d):
            mpj = u.add(u.M(0, j), u.scale(QI_UNIT, u.M(1, j)))
            require(u.comm(h1, mpj) == mpj, f"D={d} [H1, M_+,{j}]")
            require(u.comm(mpj, pp) == {}, f"D={d} [M_+,{j}, P+]")
            require(u.comm(mpj, kp) == {}, f"D={d} [M_+,{j}, K+]")
            for k in range(j + 1, d):
                require(u.comm(u.M(j, k), pp) == {}, f"D={d} [M_{j}{k}, P+]")
                require(u.comm(u.M(j, k), kp) == {}, f"D={d} [M_{j}{k}, K+]")

        for i in range(d):
            for j in range(i + 1, d):
                require(u.comm(u.M(i, j), psq) == {}, f"D={d} [M_{i}{j}, P^2]")

        # Verify [C_K, P_i] and both forms of [K_i, P^2] in U(so(2, D)).
        for i in range(d):
            pm_sum: PBW = {}
            for j in range(d):
                pm_sum = u.add(pm_sum, u.mul(u.P(j), u.M(i, j)))
            ck_pi = u.add(u.scale(d - 1, u.P(i)), u.scale(2, pm_sum))
            require(u.comm(ck, u.P(i)) == ck_pi, f"D={d} [C_K, P_{i}]")

            ki_psq = u.comm(u.K(i), psq)
            rhs1 = u.sub(
                u.scale(2, u.mul(u.P(i), u.add(u.add(u.scale(2, u.E()), u.one()), ck))),
                u.scale(2, u.mul(ck, u.P(i))),
            )
            rhs2 = u.sub(
                u.scale(2, u.mul(u.P(i), u.add(u.scale(2, u.E()), u.scale(2 - d, u.one())))),
                u.scale(4, pm_sum),
            )
            require(ki_psq == rhs1, f"D={d} [K_{i}, P^2] form 1")
            require(ki_psq == rhs2, f"D={d} [K_{i}, P^2] form 2")

        # Verify [K_+, (P^2)^r] for r = 1, 2 (and r = 3 for D = 4) in U(so(2, D)).
        tail: PBW = {}
        for j in range(2, d):
            mpj = u.add(u.M(0, j), u.scale(QI_UNIT, u.M(1, j)))
            tail = u.add(tail, u.mul(u.P(j), mpj))
        psq_prev = u.one()
        max_r = 3 if d == 4 else 2
        for r in range(1, max_r + 1):
            psq_r = u.mul(psq_prev, psq)
            lhs_r = u.comm(kp, psq_r)
            shift = Fraction(r - 1) - Fraction(d - 2, 2)
            op = u.add(u.sub(u.E(), h1), u.scale(shift, u.one()))
            rhs_r = u.sub(
                u.scale(4 * r, u.mul(u.mul(pp, psq_prev), op)),
                u.scale(4 * r, u.mul(psq_prev, tail)),
            )
            require(lhs_r == rhs_r, f"D={d} [K_+, (P^2)^{r}]")
            psq_prev = psq_r

        # Verify sum_i K_i P_i == 2 D E and
        # sum_i K_i [C_K, P_i] == 2 D (D-1) E + 8 C_K mod U * p_-.
        cas_sum: PBW = {}
        kp_sum: PBW = {}
        for i in range(d):
            cas_sum = u.add(cas_sum, u.mul(u.K(i), u.comm(ck, u.P(i))))
            kp_sum = u.add(kp_sum, u.mul(u.K(i), u.P(i)))
        require(
            u.mod_right_k(kp_sum) == u.scale(2 * d, u.E()),
            f"D={d} sum K_i P_i mod K",
        )
        require(
            u.mod_right_k(cas_sum) == u.add(u.scale(2 * d * (d - 1), u.E()), u.scale(8, ck)),
            f"D={d} sum K_i [C_K, P_i] mod K",
        )

    # 3b. Verify C_K(nu) - C_K(mu) strict bounds and singleton Casimir classification
    #     for all dominant Spin(D) weights with f_1 <= 4, D = 4..8.
    for d in range(4, 9):
        r = d // 2
        v_wts = [evec(r, a, s) for a in range(r) for s in (1, -1)]
        if d % 2 == 1:
            v_wts.append(tuple(Fraction(0) for _ in range(r)))
        singletons_found: list[Vec] = []
        for mu in dominant_so_weights(d, 4):
            f1 = mu[0]
            ck_mu = c_k(d, mu)
            require(ck_mu >= f1 * f1, f"D={d} C_K >= f_1^2")
            hi = 2 * f1 + d - 1
            lo = -2 * f1 - d + 3
            for w in v_wts:
                nu = vadd(mu, w)
                if not is_dominant_so(d, nu):
                    continue
                diff = c_k(d, nu) - ck_mu
                if w == evec(r, 0, 1):
                    require(diff == hi, f"D={d} upper eq")
                else:
                    require(diff <= hi - 2, f"D={d} upper strict gap >= 2")
                if w == evec(r, 0, -1):
                    require(diff == lo, f"D={d} lower eq")
                else:
                    require(diff >= lo + 2, f"D={d} lower strict gap >= 2")
            # Singleton Casimir equality: C_K(mu) == (D/2) * f1 * (f1 + (D-2)/2).
            target = Fraction(d, 2) * f1 * (f1 + Fraction(d - 2, 2))
            if d % 2 == 0:
                require(ck_mu <= target, f"D={d} even singleton bound")
            else:
                upper = r * f1 * (f1 + r)
                require(ck_mu <= upper, f"D={d} odd upper bound")
                require(upper - target == Fraction(1, 2) * f1 * (Fraction(1, 2) - f1),
                        f"D={d} odd gap identity")
            if ck_mu == target:
                singletons_found.append(mu)
        if d % 2 == 0:
            exp_sing: list[Vec] = []
            for k in range(9):
                s = Fraction(k, 2)
                if s == 0:
                    exp_sing.append(tuple(Fraction(0) for _ in range(r)))
                else:
                    exp_sing.append(tuple(s if a < r - 1 else -s for a in range(r)))
                    exp_sing.append(tuple(s for _ in range(r)))
            require(singletons_found == sorted(exp_sing), f"D={d} even singletons")
        else:
            exp_sing = [
                tuple(Fraction(0) for _ in range(r)),
                tuple(Fraction(1, 2) for _ in range(r)),
            ]
            require(singletons_found == exp_sing, f"D={d} odd singletons")

        # Negative controls: PM spin-2 K_0-type (2, 1, 0, ...) is never a singleton,
        # and Box^2 non-unitary singleton (r=2, c=(D-4)/2) violates e_max <= f_1 + (D-2)/2.
        pm_21 = tuple(Fraction(2) if a == 0 else (Fraction(1) if a == 1 else Fraction(0)) for a in range(r))
        require(pm_21 not in singletons_found, f"D={d} (2,1,...) not singleton")
        c_box2 = Fraction(d - 4, 2)
        require(c_box2 + 2 - 1 == Fraction(d - 2, 2), f"D={d} Box^2 r=2 null")
        require(c_box2 + 2 * (2 - 1) > Fraction(d - 2, 2), f"D={d} Box^2 exceeds e_max")

    # Verify sum_{s=0}^{r-1} (c + 2s - (D-2)/2) = r*(c + r - 1 - (D-2)/2) via exact check.
    for r in range(1, 10):
        require(sum(2 * s for s in range(r)) == r * (r - 1), f"arithmetic sum r={r}")

    # Verify Lemma 2.7 Step 3 singleton C_2 and even-D discrete-series C_2 separation.
    for r in range(2, 7):
        d = 2 * r
        rho0 = Fraction(2 * r - 1, 2)
        for two_s0 in range(4, 13):
            s0 = Fraction(two_s0, 2)
            e0 = s0 + Fraction(d - 2, 2)
            c2_sing = Fraction(-1, 4) * (2 * d * e0) + Fraction(d, 2) * s0 * e0
            require(
                c2_sing == Fraction(d, 2) * (s0 - 1) * e0
                and c2_sing == r * (s0 - 1) * (s0 + r - 1),
                f"D={d} s0={s0} singleton C_2",
            )
            spin_sum = sum(
                (s0 * (s0 + 2 * r - 1 - 2 * j) for j in range(1, r)),
                Fraction(0),
            )
            start_two_kp = 2 if two_s0 % 2 == 0 else 1
            for two_kp in range(start_two_kp, two_s0 + 1, 2):
                kp = Fraction(two_kp, 2)
                lam = kp - Fraction(1, 2)
                c2_u = lam * lam - rho0 * rho0 + spin_sum
                rhs_u = lam * lam - (s0 - Fraction(1, 2)) * (s0 - Fraction(1, 2)) + c2_sing
                require(c2_u == rhs_u, f"D={d} s0={s0} kp={kp} C_2 identity")
                if two_kp == two_s0:
                    require(c2_u == c2_sing, f"D={d} s0={s0} massless C_2 match")
                else:
                    require(c2_u < c2_sing, f"D={d} s0={s0} kp={kp} PM C_2 < singleton")

    end_section(
        "exact PBW identities in U(so(2, D)) for D=4,5,6 and singleton classification "
        "for all Spin(D) weights with f_1 <= 4, D=4..8 verified"
    )


# ---------------------------------------------------------------------------
# Section 4: Lemma 2.8 (sl(2, R) odd-charge identity and J_0-weights of so(2, D))
# ---------------------------------------------------------------------------

def poly_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    out = [(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(n)]
    while out and out[-1] == 0:
        out.pop()
    return out


def poly_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    if not a or not b:
        return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    while out and out[-1] == 0:
        out.pop()
    return out


def poly_eval(a: list[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(a):
        acc = acc * x + c
    return acc


def check_section_4() -> None:
    begin_section("Section 4: Lemma 2.8 odd-charge sl(2, R) identity and J_0-weights")

    # Represent each {Q_p, R_q} as a 4-tuple of polynomials in j for (c0, bm, b0, bp).
    def v_add(x: tuple, y: tuple) -> tuple:
        return tuple(poly_add(x[i], y[i]) for i in range(4))

    def v_scale(p: list[Fraction], x: tuple) -> tuple:
        return tuple(poly_mul(p, x[i]) for i in range(4))

    def ad_p(x: tuple) -> tuple:
        # ad(J_+): c0 -> 0, bm -> -2 b0, b0 -> bp, bp -> 0
        return ([], [], poly_mul([Fraction(-2)], x[1]), list(x[2]))

    def ad_m(x: tuple) -> tuple:
        # ad(J_-): c0 -> 0, bm -> 0, b0 -> bm, bp -> -2 b0
        return ([], list(x[2]), poly_mul([Fraction(-2)], x[3]), [])

    one = [Fraction(1)]
    neg1 = [Fraction(-1)]
    m_tab: dict[tuple[int, int], tuple] = {}
    m_tab[(0, 0)] = (one, [], one, [])
    for q in range(1, 4):
        m_tab[(0, q)] = v_scale(neg1, ad_p(m_tab[(0, q - 1)]))
    for p in range(1, 4):
        for q in range(0, 4):
            # {Q_p, R_q} = ad(J_-) {Q_{p-1}, R_q} - q*(2j - q + 1) {Q_{p-1}, R_{q-1}}
            cur = ad_m(m_tab[(p - 1, q)])
            if q >= 1:
                coeff = [Fraction(-q * (1 - q)), Fraction(-2 * q)]
                cur = v_add(cur, v_scale(coeff, m_tab[(p - 1, q - 1)]))
            m_tab[(p, q)] = cur

    # Cross-check ad(J_+) {Q_p, R_q} = -p*(2j - p + 1) {Q_{p-1}, R_q} - {Q_p, R_{q+1}}.
    for p in range(0, 3):
        for q in range(0, 3):
            lhs = ad_p(m_tab[(p, q)])
            rhs = v_scale(neg1, m_tab[(p, q + 1)])
            if p >= 1:
                coeff = [Fraction(-p * (1 - p)), Fraction(-2 * p)]
                rhs = v_add(rhs, v_scale(coeff, m_tab[(p - 1, q)]))
            require(lhs == rhs, f"ad(J_+) consistency ({p},{q})")

    # Check exact closed forms of {Q_0, Q_0^dag}, {Q_1, Q_1^dag}, {Q_2, Q_2^dag}.
    require(m_tab[(0, 0)] == ([Fraction(1)], [], [Fraction(1)], []), "M(0,0)")
    require(m_tab[(1, 1)] == ([Fraction(0), Fraction(-2)], [], [Fraction(2), Fraction(-2)], []), "M(1,1)")
    require(
        m_tab[(2, 2)] == (
            [Fraction(0), Fraction(-4), Fraction(8)],
            [],
            [Fraction(8), Fraction(-20), Fraction(8)],
            [],
        ),
        "M(2,2)",
    )
    # 4j(2j - 1) M(0,0) + 4(2j - 1) M(1,1) + M(2,2) == 0 identically in Q[j].
    w0 = [Fraction(0), Fraction(-4), Fraction(8)]
    w1 = [Fraction(-4), Fraction(8)]
    w2 = [Fraction(1)]
    comb = v_add(v_add(v_scale(w0, m_tab[(0, 0)]), v_scale(w1, m_tab[(1, 1)])), v_scale(w2, m_tab[(2, 2)]))
    require(comb == ([], [], [], []), "Positive linear combination must vanish identically")

    # Positive control j = 1/2 (ordinary superconformal): w0 = w1 = 0, M(2,2) = 0.
    require(poly_eval(w0, Fraction(1, 2)) == 0 and poly_eval(w1, Fraction(1, 2)) == 0, "j=1/2 weights")
    require(all(poly_eval(p, Fraction(1, 2)) == 0 for p in m_tab[(2, 2)]), "j=1/2 M(2,2)=0")
    # For j = 1, 3/2, 2, 5/2, 3: all three weights strictly positive.
    for k in range(2, 7):
        jv = Fraction(k, 2)
        require(poly_eval(w0, jv) > 0 and poly_eval(w1, jv) > 0, f"j={jv} positive weights")

    # Verify J_0 = (E + H_1)/2, J_+ = P_+/2, J_- = K_-/2 on so(2, D) for D = 4..10:
    # all roots have J_0-weight in {-1, -1/2, 0, 1/2, 1}.
    allowed = (Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 2), Fraction(1))
    for d in range(4, 11):
        _, pos, _ = so_fund_weights_and_pos(d + 2)
        for a in pos:
            jw = Fraction(a[0] + a[1], 2)
            require(jw in allowed and (-jw) in allowed, f"D={d} J_0 weight {jw}")

    # Verify directly in U(so(2, D)) for D = 4, 5, 6 that [J_0, J_+-] = +- J_+-, [J_-, J_+] = 2 J_0,
    # and every J_0-weight-0 element X in so(2, D)_C satisfies ad(J_+)^2 X = 0 and
    # b0 := -(1/2) ad(J_-) ad(J_+) X, c0 := X - b0 satisfies ad(J_+-) c0 = 0, ad(J_-) ad(J_+) b0 = -2 b0.
    for d in (4, 5, 6):
        u = USo2D(d)
        h1 = u.scale(-QI_UNIT, u.M(0, 1))
        j0 = u.scale(Fraction(1, 2), u.add(u.E(), h1))
        jp = u.scale(Fraction(1, 2), u.add(u.P(0), u.scale(QI_UNIT, u.P(1))))
        jm = u.scale(Fraction(1, 2), u.sub(u.K(0), u.scale(QI_UNIT, u.K(1))))
        require(u.comm(j0, jp) == jp, f"D={d} [J0, J+]")
        require(u.comm(j0, jm) == u.scale(-1, jm), f"D={d} [J0, J-]")
        require(u.comm(jm, jp) == u.scale(2, j0), f"D={d} [J-, J+]")
        # Find exact kernel of ad(J_0) on so(2, D)_C.
        rows: list[dict[int, QI]] = [{} for _ in range(u.ngens)]
        for col in range(u.ngens):
            res = u.comm(j0, u.gen(col))
            for w, c in res.items():
                rows[w[0]][col] = c
        ker = sparse_rref_nullspace(rows, u.ngens)
        # Expected dim: 1 (J0) + 3 (E-H1, P_-, K_+) + (D-2)(D-3)/2 (so(D-2)).
        require(len(ker) == 4 + (d - 2) * (d - 3) // 2, f"D={d} ker ad(J0) dim")
        for vec in ker:
            x: PBW = {(i,): vec[i] for i in range(u.ngens) if not vec[i].is_zero()}
            jpx = u.comm(jp, x)
            require(u.comm(jp, jpx) == {}, f"D={d} ad(J_+)^2 X = 0")
            b0 = u.scale(Fraction(-1, 2), u.comm(jm, jpx))
            c0 = u.sub(x, b0)
            require(u.comm(jp, c0) == {} and u.comm(jm, c0) == {}, f"D={d} c0 is spin-0")
            require(u.comm(jm, u.comm(jp, b0)) == u.scale(-2, b0), f"D={d} b0 is spin-1")
            require(u.comm(jp, u.comm(jm, b0)) == u.scale(-2, b0), f"D={d} b0 is spin-1 (rev)")

    end_section(
        "exact Q[j] identity 4j(2j-1){Q_0,Q_0^dag}+4(2j-1){Q_1,Q_1^dag}+{Q_2,Q_2^dag}=0, "
        "j=1/2 control, and so(2, D) J_0-weight-0 decomposition verified"
    )


# ---------------------------------------------------------------------------
# Section 5: Lemmas 3.3-3.5 (TT projector, dS_D wave eq, [div, Box], ambient holonomy,
#            Cauchy surface, parity-odd D=4 check, and Prop. 4 Casimir/branching)
# ---------------------------------------------------------------------------

MPoly = dict[tuple[int, ...], Fraction]


def mp_add(a: MPoly, b: MPoly) -> MPoly:
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fraction(0)) + v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def mp_sub(a: MPoly, b: MPoly) -> MPoly:
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fraction(0)) - v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def mp_scale(s: int | Fraction, a: MPoly) -> MPoly:
    if s == 0:
        return {}
    return {k: v * s for k, v in a.items()}


def mp_mul(a: MPoly, b: MPoly) -> MPoly:
    out: MPoly = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            kc = tuple(x + y for x, y in zip(ka, kb))
            nv = out.get(kc, Fraction(0)) + va * vb
            if nv == 0:
                out.pop(kc, None)
            else:
                out[kc] = nv
    return out


def mp_diff(a: MPoly, var: int) -> MPoly:
    """Differentiate a Laurent polynomial (allows negative exponents for eta)."""
    out: MPoly = {}
    for k, v in a.items():
        e = k[var]
        if e == 0:
            continue
        nk = tuple(k[i] - (1 if i == var else 0) for i in range(len(k)))
        out[nk] = v * e
    return out


def mp_shift(a: MPoly, var: int, delta: int) -> MPoly:
    return {tuple(k[i] + (delta if i == var else 0) for i in range(len(k))): v for k, v in a.items()}


def check_section_5() -> None:
    begin_section("Section 5: Lemmas 3.3-3.5 geometry/holonomy, parity-odd check, and Prop. 4")

    # 5a. Exact 3D polynomial TT projector L_s = (k^2)^{2s} Pi^{TT}_s for s = 1..4.
    #     Check on exact 3D integer wavevectors AND on exact 2D harmonic polynomials (s = 1..6).
    def c_sm(s: int, m: int) -> Fraction:
        return Fraction((-1) ** m * s * fact(s - m - 1), (4 ** m) * fact(m) * fact(s - 2 * m))

    for s in range(1, 7):
        for a in range(s + 1):
            p: MPoly = {(a, s - a): Fraction(1)}
            u2: MPoly = {(2, 0): Fraction(1), (0, 2): Fraction(1)}
            ptf: MPoly = {}
            cur = p
            u2m: MPoly = {(0, 0): Fraction(1)}
            for m in range(s // 2 + 1):
                d_sm = c_sm(s, m) * Fraction(fact(s - 2 * m), fact(s))
                ptf = mp_add(ptf, mp_scale(d_sm, mp_mul(u2m, cur)))
                cur = mp_add(mp_diff(mp_diff(cur, 0), 0), mp_diff(mp_diff(cur, 1), 1))
                u2m = mp_mul(u2m, u2)
            lap = mp_add(mp_diff(mp_diff(ptf, 0), 0), mp_diff(mp_diff(ptf, 1), 1))
            require(lap == {}, f"2D traceless s={s} a={a}")

    # Full 3D L_s(k)[H] in polynomial form in (u_0, u_1, u_2) for s = 1..4 on k in Z^3
    # (including generic k, and checking L_s(k)[H] = (k^2)^{2s} H when H is TT).
    for s in range(1, 5):
        for kv in ((1, 2, 3), (0, 0, 1), (2, -1, 5)):
            k2 = sum(x * x for x in kv)
            theta = [[k2 * (1 if i == j else 0) - kv[i] * kv[j] for j in range(3)] for i in range(3)]
            # Represent symmetric s-tensor H as dict of sorted tuple -> Fraction.
            # Test every symmetric monomial basis tensor H_{a_1..a_s}.
            for mon in itertools.combinations_with_replacement(range(3), s):
                # T_s H evaluated as full tensor on {0,1,2}^s.
                perms = sorted(dict.fromkeys(itertools.permutations(mon)))
                t_arr: dict[tuple[int, ...], Fraction] = {}
                for idx in itertools.product(range(3), repeat=s):
                    val = Fraction(0)
                    for pm in perms:
                        pr = 1
                        for r in range(s):
                            pr *= theta[idx[r]][pm[r]]
                        val += pr
                    t_arr[idx] = val
                # Compute tr^m (T_s H) for m = 0..s//2.
                traces = [t_arr]
                for m in range(1, s // 2 + 1):
                    prev = traces[-1]
                    rem = s - 2 * m
                    nxt: dict[tuple[int, ...], Fraction] = {}
                    for idx in itertools.product(range(3), repeat=rem):
                        nxt[idx] = sum((prev[(a, a) + idx] for a in range(3)), Fraction(0))
                    traces.append(nxt)
                # Assemble L_s H via full symmetrization.
                all_perms = list(itertools.permutations(range(s)))
                inv_sf = Fraction(1, fact(s))
                l_arr: dict[tuple[int, ...], Fraction] = {}
                for idx in itertools.product(range(3), repeat=s):
                    sidx = tuple(sorted(idx))
                    if sidx in l_arr:
                        l_arr[idx] = l_arr[sidx]
                        continue
                    total = Fraction(0)
                    for m in range(s // 2 + 1):
                        coef = c_sm(s, m) * (k2 ** (s - m))
                        trm = traces[m]
                        acc = Fraction(0)
                        for p in all_perms:
                            pr = 1
                            for q in range(m):
                                pr *= theta[idx[p[2 * q]]][idx[p[2 * q + 1]]]
                            if pr != 0:
                                tail = tuple(idx[p[2 * m + q]] for q in range(s - 2 * m))
                                acc += pr * trm[tail]
                        total += coef * acc * inv_sf
                    l_arr[sidx] = total
                    l_arr[idx] = total
                # Check divergence-free: sum_a k_a L_{a, ...} = 0.
                for idx in itertools.combinations_with_replacement(range(3), s - 1):
                    dv = sum((kv[a] * l_arr[(a,) + idx] for a in range(3)), Fraction(0))
                    require(dv == 0, f"L_{s} not div-free at k={kv}")
                # Check trace-free: sum_a L_{a, a, ...} = 0.
                if s >= 2:
                    for idx in itertools.combinations_with_replacement(range(3), s - 2):
                        tr = sum((l_arr[(a, a) + idx] for a in range(3)), Fraction(0))
                        require(tr == 0, f"L_{s} not trace-free at k={kv}")

        # Check L_s acts as (k^2)^{2s} on a TT tensor: for k = (0, 0, 2), H = Re((e_0 + i e_1)^s).
        kv = (0, 0, 2)
        k2 = 4
        theta = [[k2 * (1 if i == j else 0) - kv[i] * kv[j] for j in range(3)] for i in range(3)]
        h_tt: dict[tuple[int, ...], Fraction] = {}
        for idx in itertools.product(range(3), repeat=s):
            if 2 in idx:
                h_tt[idx] = Fraction(0)
            else:
                n1 = idx.count(1)
                h_tt[idx] = Fraction(0) if n1 % 2 == 1 else Fraction((-1) ** (n1 // 2))
        if s >= 2:
            for idx in itertools.product(range(3), repeat=s - 2):
                require(sum((h_tt[(a, a) + idx] for a in range(3)), Fraction(0)) == 0, "H_tt trace")
        for idx in itertools.product(range(3), repeat=s - 1):
            require(sum((kv[a] * h_tt[(a,) + idx] for a in range(3)), Fraction(0)) == 0, "H_tt div")
        t_tt: dict[tuple[int, ...], Fraction] = {}
        for idx in itertools.product(range(3), repeat=s):
            val = Fraction(0)
            for jdx, hv in h_tt.items():
                if hv == 0:
                    continue
                pr = 1
                for r in range(s):
                    pr *= theta[idx[r]][jdx[r]]
                val += pr * hv
            t_tt[idx] = val
            require(val == (k2 ** s) * h_tt[idx], f"T_{s} on H_tt")
        if s >= 2:
            for idx in itertools.product(range(3), repeat=s - 2):
                require(sum((t_tt[(a, a) + idx] for a in range(3)), Fraction(0)) == 0, f"tr T_{s} H_tt")
        # Hence all m >= 1 terms vanish and L_s[H_tt] = (k^2)^s * T_s[H_tt] = (k^2)^{2s} H_tt.
        for idx in itertools.product(range(3), repeat=s):
            require(c_sm(s, 0) * (k2 ** s) * t_tt[idx] == (k2 ** (2 * s)) * h_tt[idx], f"L_{s} on H_tt")

    # 5b. Exact flat-slicing dS_D covariant derivative, Box, and [div, Box] for D = 4, 5, s = 1, 2, 3.
    #     ds^2 = eta^{-2} (-d eta^2 + dx_1^2 + ... + dx_d^2), var 0 = eta, vars 1..d = x_1..x_d.
    #     Nonzero Gamma: Gamma^0_{00} = -1/eta, Gamma^0_{ii} = -1/eta, Gamma^i_{0i} = Gamma^i_{i0} = -1/eta.
    def cov_deriv(t: dict[tuple[int, ...], MPoly], rank: int, dim: int) -> dict[tuple[int, ...], MPoly]:
        out: dict[tuple[int, ...], MPoly] = {}
        for mu in range(dim):
            for idx in itertools.product(range(dim), repeat=rank):
                val = mp_diff(t.get(idx, {}), mu)
                # Subtract sum_a Gamma^lam_{mu, idx[a]} t[..., lam, ...]
                # Since every nonzero Gamma is -1/eta, subtracting adds +(1/eta) * t[..., lam, ...].
                for a in range(rank):
                    nu = idx[a]
                    if mu == 0:
                        # Gamma^nu_{0, nu} = -1/eta for all nu (0 or i).
                        val = mp_add(val, mp_shift(t.get(idx, {}), 0, -1))
                    elif nu == 0:
                        # Gamma^mu_{mu, 0} = -1/eta.
                        nidx = idx[:a] + (mu,) + idx[a + 1:]
                        val = mp_add(val, mp_shift(t.get(nidx, {}), 0, -1))
                    elif nu == mu:
                        # Gamma^0_{mu, mu} = -1/eta.
                        nidx = idx[:a] + (0,) + idx[a + 1:]
                        val = mp_add(val, mp_shift(t.get(nidx, {}), 0, -1))
                if val:
                    out[(mu,) + idx] = val
        return out

    def d_box(t: dict[tuple[int, ...], MPoly], rank: int, dim: int) -> dict[tuple[int, ...], MPoly]:
        dt = cov_deriv(t, rank, dim)
        ddt = cov_deriv(dt, rank + 1, dim)
        out: dict[tuple[int, ...], MPoly] = {}
        for idx in itertools.product(range(dim), repeat=rank):
            val = mp_scale(-1, ddt.get((0, 0) + idx, {}))
            for i in range(1, dim):
                val = mp_add(val, ddt.get((i, i) + idx, {}))
            if val:
                out[idx] = mp_shift(val, 0, 2)
        return out

    def d_div(t: dict[tuple[int, ...], MPoly], rank: int, dim: int) -> dict[tuple[int, ...], MPoly]:
        dt = cov_deriv(t, rank, dim)
        out: dict[tuple[int, ...], MPoly] = {}
        for idx in itertools.product(range(dim), repeat=rank - 1):
            val = mp_scale(-1, dt.get((0, 0) + idx, {}))
            for i in range(1, dim):
                val = mp_add(val, dt.get((i, i) + idx, {}))
            if val:
                out[idx] = mp_shift(val, 0, 2)
        return out

    def d_tr(t: dict[tuple[int, ...], MPoly], rank: int, dim: int) -> dict[tuple[int, ...], MPoly]:
        out: dict[tuple[int, ...], MPoly] = {}
        for idx in itertools.product(range(dim), repeat=rank - 2):
            val = mp_scale(-1, t.get((0, 0) + idx, {}))
            for i in range(1, dim):
                val = mp_add(val, t.get((i, i) + idx, {}))
            if val:
                out[idx] = mp_shift(val, 0, 2)
        return out

    # Check metric compatibility nabla g = 0 and Riemann sign
    # [nabla_a, nabla_b] V_c = g_{ac} V_b - g_{bc} V_a on all (a, b, c).
    for dim in (4, 5):
        g_ten: dict[tuple[int, ...], MPoly] = {}
        zexp = (0,) * dim
        for mu in range(dim):
            g_ten[(mu, mu)] = {(-2,) + zexp[1:]: Fraction(-1 if mu == 0 else 1)}
        require(cov_deriv(g_ten, 2, dim) == {}, f"D={dim} nabla g = 0")
        v_ten: dict[tuple[int, ...], MPoly] = {}
        for mu in range(dim):
            v_ten[(mu,)] = {
                (mu - 1, 1, 2) + (0,) * (dim - 3): Fraction(mu + 1),
                (mu + 1, 0, 1, 1) + (0,) * (dim - 4): Fraction(2 * mu - 3),
            }
        ddv = cov_deriv(cov_deriv(v_ten, 1, dim), 2, dim)
        for a in range(dim):
            for b in range(dim):
                for c in range(dim):
                    lhs = mp_sub(ddv.get((a, b, c), {}), ddv.get((b, a, c), {}))
                    rhs: MPoly = {}
                    if a == c:
                        sgn_a = -1 if a == 0 else 1
                        rhs = mp_add(rhs, mp_scale(sgn_a, mp_shift(v_ten[(b,)], 0, -2)))
                    if b == c:
                        sgn_b = -1 if b == 0 else 1
                        rhs = mp_sub(rhs, mp_scale(sgn_b, mp_shift(v_ten[(a,)], 0, -2)))
                    require(lhs == rhs, f"D={dim} Riemann sign ({a},{b},{c})")

        # Check [div, Box] phi = (D + 2s - 3) div phi - 2 sum_{k=2}^s nabla_{i_k} tr phi
        # on a generic non-TT symmetric Laurent-polynomial tensor (with 0-components and x-dependence).
        for s in (1, 2, 3):
            if dim == 5 and s == 3:
                continue  # keep runtime tiny; D=4 s=1,2,3 and D=5 s=1,2 cover both
            phi: dict[tuple[int, ...], MPoly] = {}
            for c_idx, mon in enumerate(itertools.combinations_with_replacement(range(dim), s), 1):
                # Distinct monomials in (eta, x_1, x_2, x_3).
                e0 = (c_idx % 5) - 2
                e1 = (c_idx * 2) % 4
                e2 = (c_idx + 1) % 3
                e3 = c_idx % 3
                exp = (e0, e1, e2, e3) + (0,) * (dim - 4)
                poly: MPoly = {exp: Fraction(c_idx)}
                for pm in dict.fromkeys(itertools.permutations(mon)):
                    phi[pm] = poly
            lhs = d_div(d_box(phi, s, dim), s, dim)
            dv = d_div(phi, s, dim)
            bdv = d_box(dv, s - 1, dim)
            dtr = cov_deriv(d_tr(phi, s, dim), s - 2, dim) if s >= 2 else {}
            for idx in itertools.product(range(dim), repeat=s - 1):
                diff = mp_sub(lhs.get(idx, {}), bdv.get(idx, {}))
                rhs = mp_scale(dim + 2 * s - 3, dv.get(idx, {}))
                if s >= 2:
                    for k in range(s - 1):
                        tidx = (idx[k],) + idx[:k] + idx[k + 1:]
                        rhs = mp_sub(rhs, mp_scale(2, dtr.get(tidx, {})))
                require(diff == rhs, f"D={dim} s={s} [div, Box] at {idx}")

        # Check flat-slicing TT PM (s, t) solution phi_{i1..is} = eta^{-(s-1+t)} * Re(z^2 (dz)^s)
        # (non-constant harmonic, symmetric, traceless, div-free spatial tensor!).
        # z^2 = (x_1^2 - x_2^2) + 2 i x_1 x_2.
        d = dim - 1
        for s in (1, 2, 3):
            if dim == 5 and s == 3:
                continue
            for t in range(s):
                phi = {}
                pw = -(s - 1 + t)
                re_z2: MPoly = {
                    (pw, 2, 0) + (0,) * (dim - 3): Fraction(1),
                    (pw, 0, 2) + (0,) * (dim - 3): Fraction(-1),
                }
                im_z2: MPoly = {(pw, 1, 1) + (0,) * (dim - 3): Fraction(2)}
                for idx in itertools.product((1, 2), repeat=s):
                    n2 = idx.count(2)
                    # Re((re_z2 + i im_z2) * i^{n2})
                    if n2 % 4 == 0:
                        phi[idx] = re_z2
                    elif n2 % 4 == 1:
                        phi[idx] = mp_scale(-1, im_z2)
                    elif n2 % 4 == 2:
                        phi[idx] = mp_scale(-1, re_z2)
                    else:
                        phi[idx] = im_z2
                if s >= 2:
                    require(d_tr(phi, s, dim) == {}, f"D={dim} s={s} t={t} TT trace")
                require(d_div(phi, s, dim) == {}, f"D={dim} s={s} t={t} TT div")
                m2_pm = (s - t - 1) * (s + t + d - 3)
                m2_tt = s - (t - 1) * (t + d - 1)
                require(m2_tt == m2_pm + d - (s - 1) * (s + d - 4), "M^2 formula")
                bphi = d_box(phi, s, dim)
                for idx in itertools.product(range(dim), repeat=s):
                    require(
                        bphi.get(idx, {}) == mp_scale(m2_tt, phi.get(idx, {})),
                        f"D={dim} s={s} t={t} Box phi at {idx}",
                    )
            # Non-harmonic spatial-TT check (exercising the nabla_x^2 u term in (25)):
            # u = eta^3 * x_3^2 * Re((dz)^s), phi = eta^{3-s} * x_3^2 * Re((dz)^s).
            nh_poly: MPoly = {(3 - s, 0, 0, 2) + (0,) * (dim - 4): Fraction(1)}
            nh_exp: MPoly = {
                (3 - s, 0, 0, 2) + (0,) * (dim - 4): Fraction(-6 + 3 * (d - 1) + s),
                (5 - s, 0, 0, 0) + (0,) * (dim - 4): Fraction(2),
            }
            nh_phi: dict[tuple[int, ...], MPoly] = {}
            nh_rhs: dict[tuple[int, ...], MPoly] = {}
            for idx in itertools.product((1, 2), repeat=s):
                n2 = idx.count(2)
                if n2 % 4 == 0:
                    nh_phi[idx] = nh_poly
                    nh_rhs[idx] = nh_exp
                elif n2 % 4 == 2:
                    nh_phi[idx] = mp_scale(-1, nh_poly)
                    nh_rhs[idx] = mp_scale(-1, nh_exp)
            if s >= 2:
                require(d_tr(nh_phi, s, dim) == {}, f"D={dim} s={s} non-harm TT trace")
            require(d_div(nh_phi, s, dim) == {}, f"D={dim} s={s} non-harm TT div")
            b_nh = d_box(nh_phi, s, dim)
            for idx in itertools.product(range(dim), repeat=s):
                require(
                    b_nh.get(idx, {}) == nh_rhs.get(idx, {}),
                    f"D={dim} s={s} non-harm Box phi at {idx}",
                )

        # Also check s=2, t=0: (nabla_mu nabla_nu + g_{mu nu})(eta^{-1} * sigma(x_1, x_2))
        # = (0, 0, eta^{-1} d_i d_j sigma) for non-harmonic sigma = x_1^2 x_2.
        sig_poly: MPoly = {(-1, 2, 1) + (0,) * (dim - 3): Fraction(1)}
        dd_sig = cov_deriv(cov_deriv({(): sig_poly}, 0, dim), 1, dim)
        for mu in range(dim):
            for nu in range(dim):
                val = dd_sig.get((mu, nu), {})
                if mu == nu:
                    val = mp_add(val, mp_scale(-1 if mu == 0 else 1, mp_shift(sig_poly, 0, -2)))
                if mu == 0 or nu == 0:
                    require(val == {}, f"D={dim} PM spin-2 gauge ({mu},{nu})")
                else:
                    require(val == mp_diff(mp_diff(sig_poly, mu), nu), f"D={dim} PM spin-2 gauge ({mu},{nu})")

    # Check M^2_{s, t} algebraic identity for all D = 4..12, s = 1..6, 0 <= t <= s-1.
    for dim in range(4, 13):
        d = dim - 1
        for s in range(1, 7):
            for t in range(s):
                m2_pm = (s - t - 1) * (s + t + d - 3)
                m2_tt = s - (t - 1) * (t + d - 1)
                require(m2_tt == m2_pm + d - (s - 1) * (s + d - 4), "M^2 algebraic")
                # Check (-eta)^{1-t} solves u'' - (d-1)/eta u' + (1-t)(d-1+t)/eta^2 u = 0.
                p = 1 - t
                require(p * (p - 1) - (d - 1) * p + (1 - t) * (d - 1 + t) == 0, "eta ODE root")

    # 5c. Ambient Euler/Taylor identity: (u d_a + v d_b)^m [a^{m-1} (b/a)^k]
    #     = a^{-m-1} (a v - b u)^m * k(k-1)...(k-m+1) (b/a)^{k-m} for m = 1..5, k = 0..7.
    #     Vars: (a, b, u, v).
    for m in range(1, 6):
        av_bu: MPoly = {(1, 0, 0, 1): Fraction(1), (0, 1, 1, 0): Fraction(-1)}
        av_bu_m: MPoly = {(0, 0, 0, 0): Fraction(1)}
        for _ in range(m):
            av_bu_m = mp_mul(av_bu_m, av_bu)
        for k in range(8):
            cur: MPoly = {(m - 1 - k, k, 0, 0): Fraction(1)}
            for _ in range(m):
                cur = mp_add(mp_shift(mp_diff(cur, 0), 2, 1), mp_shift(mp_diff(cur, 1), 3, 1))
            if k < m:
                require(cur == {}, f"Euler-Taylor m={m} k={k} should vanish")
            else:
                fc = fact(k) // fact(k - m)
                rhs = mp_scale(fc, mp_mul({(-m - 1 - (k - m), k - m, 0, 0): Fraction(1)}, av_bu_m))
                require(cur == rhs, f"Euler-Taylor m={m} k={k}")

    # 5d. Ambient holonomy reconstruction formula:
    #     X^{A_1}..X^{A_{s-1-t}} X^{B_1}..X^{B_t} lambda[E] = (t! (s-1-t)! / 2^t) E_{C_1..C_t}
    #     tested on E = (X_0)^{s-1-t} (X_0 dX_1 - X_1 dX_0)^t (in 3 ambient vars X_0, X_1, X_2),
    #     plus L_{K_3} E = 0 for s = 1 (Maxwell control) and != 0 for s >= 2!
    for s in (1, 2, 3, 4):
        for t in range(s):
            # Build E_{c_1..c_t} on {0, 1, 2}^t (vars: X_0 = X^+, X_1 = X^z, X_2 = X^3).
            e_ten: dict[tuple[int, ...], MPoly] = {}
            for cidx in itertools.product((0, 1), repeat=t):
                n0 = cidx.count(0)
                n1 = cidx.count(1)
                # Each 1 picks +X_0, each 0 picks -X_1.
                e_ten[cidx] = {(s - 1 - t + n1, n0, 0): Fraction((-1) ** n0)}
            # Check tangency X^c E_{c, ...} = 0.
            if t >= 1:
                for cidx in itertools.product(range(3), repeat=t - 1):
                    acc: MPoly = {}
                    for c in range(3):
                        acc = mp_add(acc, mp_shift(e_ten.get((c,) + cidx, {}), c, 1))
                    require(acc == {}, f"E tangent s={s} t={t}")
            # Compute lambda[E]_{a_1..a_{s-1-t}; b_1 c_1 .. b_t c_t} and contract with X^a X^b.
            inv_bt = Fraction(1, binom(s, t))
            inv_2t = Fraction(1, 2 ** t)
            exp_coef = Fraction(fact(t) * fact(s - 1 - t), 2 ** t)
            for cidx in itertools.product(range(3), repeat=t):
                rec: MPoly = {}
                for aidx in itertools.product(range(3), repeat=s - 1 - t):
                    for bidx in itertools.product(range(3), repeat=t):
                        # Antisymmetrize each pair (b_q, c_q).
                        lam_val: MPoly = {}
                        for swaps in itertools.product((0, 1), repeat=t):
                            sgn = -1 if (sum(swaps) % 2 == 1) else 1
                            d_inds = [cidx[q] if swaps[q] else bidx[q] for q in range(t)]
                            e_inds = tuple(bidx[q] if swaps[q] else cidx[q] for q in range(t))
                            term = e_ten.get(e_inds, {})
                            if not term:
                                continue
                            for di in d_inds:
                                term = mp_diff(term, di)
                            for ai in aidx:
                                term = mp_diff(term, ai)
                            if term:
                                lam_val = mp_add(lam_val, mp_scale(sgn, term))
                        if not lam_val:
                            continue
                        # Verify lam_val is constant (degree 0)!
                        require(list(lam_val.keys()) == [(0, 0, 0)], f"lambda[E] constant s={s} t={t}")
                        lam_val = mp_scale(inv_bt * inv_2t, lam_val)
                        for ai in aidx:
                            lam_val = mp_shift(lam_val, ai, 1)
                        for bi in bidx:
                            lam_val = mp_shift(lam_val, bi, 1)
                        rec = mp_add(rec, lam_val)
                require(rec == mp_scale(exp_coef, e_ten.get(cidx, {})),
                        f"holonomy reconstruction s={s} t={t} c={cidx}")

            # Also verify Omega[delta E] = d(lambda[E]) on a non-Killing tangent deg-(s-1) E
            # for s <= 3: multiply E by (X_1 / X_0)^s (degree 0, so delta E != 0!).
            if s <= 3:
                en: dict[tuple[int, ...], MPoly] = {
                    k: mp_shift(mp_shift(v, 1, s), 0, -s) for k, v in e_ten.items()
                }
                # Phi_{i_1..i_s} = d_{(i_1}..d_{i_{s-t}} en_{i_{s-t+1}..i_s)}.
                s_perms = list(itertools.permutations(range(s)))
                inv_sf = Fraction(1, fact(s))
                phi_n: dict[tuple[int, ...], MPoly] = {}
                for idx in itertools.product(range(2), repeat=s):
                    acc_p: MPoly = {}
                    for pm in s_perms:
                        e_inds = tuple(idx[pm[s - t + q]] for q in range(t))
                        term = en.get(e_inds, {})
                        if not term:
                            continue
                        for q in range(s - t):
                            term = mp_diff(term, idx[pm[q]])
                        if term:
                            acc_p = mp_add(acc_p, term)
                    if acc_p:
                        phi_n[idx] = mp_scale(inv_sf, acc_p)
                require(len(phi_n) > 0, f"non-Killing Phi != 0 s={s} t={t}")
                # Check tangency X^c Phi_{c, ...} = 0.
                for idx in itertools.product(range(2), repeat=s - 1):
                    acc_t: MPoly = {}
                    for c in range(2):
                        acc_t = mp_add(acc_t, mp_shift(phi_n.get((c,) + idx, {}), c, 1))
                    require(acc_t == {}, f"Phi tangent s={s} t={t}")
                # Check Omega_{a; bc; m} == d_m lambda[en]_{a; bc}.
                for aidx in itertools.product(range(2), repeat=s - 1 - t):
                    for bidx in itertools.product(range(2), repeat=t):
                        for cidx in itertools.product(range(2), repeat=t):
                            lam_n: MPoly = {}
                            for swaps in itertools.product((0, 1), repeat=t):
                                sgn = -1 if (sum(swaps) % 2 == 1) else 1
                                d_inds = [cidx[q] if swaps[q] else bidx[q] for q in range(t)]
                                e_inds = tuple(bidx[q] if swaps[q] else cidx[q] for q in range(t))
                                term = en.get(e_inds, {})
                                for di in d_inds:
                                    term = mp_diff(term, di)
                                for ai in aidx:
                                    term = mp_diff(term, ai)
                                if term:
                                    lam_n = mp_add(lam_n, mp_scale(sgn, term))
                            lam_n = mp_scale(inv_bt * inv_2t, lam_n)
                            for m_idx in range(2):
                                om_n: MPoly = {}
                                for swaps in itertools.product((0, 1), repeat=t):
                                    sgn = -1 if (sum(swaps) % 2 == 1) else 1
                                    d_inds = [cidx[q] if swaps[q] else bidx[q] for q in range(t)]
                                    p_inds = tuple(bidx[q] if swaps[q] else cidx[q] for q in range(t)) + aidx + (m_idx,)
                                    term = phi_n.get(p_inds, {})
                                    for di in d_inds:
                                        term = mp_diff(term, di)
                                    if term:
                                        om_n = mp_add(om_n, mp_scale(sgn, term))
                                om_n = mp_scale(inv_2t, om_n)
                                require(om_n == mp_diff(lam_n, m_idx),
                                        f"Omega = d lambda s={s} t={t}")

            # Check Lie derivative under K_3 = M_{03} + M_{D3}: sends X^+ -> 2 X^3, X^z -> 0,
            # X^3 -> X^-, X^- -> 0 (so on E, which depends only on X_0 = X^+ and X_1 = X^z,
            # L_{K_3} acts as 2 X_2 d/dX_0 on coefficients plus 2 dX_2 replacing each dX_0).
            lk_ten: dict[tuple[int, ...], MPoly] = {}
            for cidx, poly in e_ten.items():
                dp = mp_scale(2, mp_shift(mp_diff(poly, 0), 2, 1))
                if dp:
                    lk_ten[cidx] = mp_add(lk_ten.get(cidx, {}), dp)
                for q in range(t):
                    if cidx[q] == 0:
                        nc = cidx[:q] + (2,) + cidx[q + 1:]
                        lk_ten[nc] = mp_add(lk_ten.get(nc, {}), mp_scale(2, poly))
            lk_ten = {k: v for k, v in lk_ten.items() if v}
            if s == 1:
                require(lk_ten == {}, "Maxwell s=1 positive control: L_{K_3} E = 0")
            else:
                z_key = (1,) * t
                exp_z: MPoly = {(s - 2, 0, 1): Fraction(2 * (s - 1))}
                require(lk_ten.get(z_key, {}) == exp_z, f"s={s} t={t} L_{{K_3}} E (dX^z)^t coeff")

    # Verify P_1 = M_{01} - M_{D1}, K_3 = M_{03} + M_{D3}, and g P_1 g^{-1} = K_3
    # for g in SO(D) subset SO_0(1, D) swapping (X^1, X^3) and flipping X^D (det g = +1).
    for dim in (4, 5, 6):
        m_amb = dim + 1
        eta_a = [-1] + [1] * dim
        def ma(a: int, b: int) -> Mat:
            mat = mat_zero(m_amb, m_amb)
            mat[a][b] = mat[a][b] + eta_a[b]
            mat[b][a] = mat[b][a] - eta_a[a]
            return mat
        p1 = mat_sub(ma(0, 1), ma(dim, 1))
        k3 = mat_add(ma(0, 3), ma(dim, 3))
        g_rot = mat_eye(m_amb)
        g_rot[1][1] = Q0; g_rot[3][3] = Q0
        g_rot[1][3] = Q1; g_rot[3][1] = Q1
        g_rot[dim][dim] = QI(-1, 0)
        require(mat_eq(mat_mul(g_rot, g_rot), mat_eye(m_amb)), f"D={dim} g_rot^2 = I")
        require(mat_eq(mat_mul(mat_mul(g_rot, p1), g_rot), k3), f"D={dim} g P_1 g^-1 = K_3")
        # Check K_3 action on (X^0, X^1, X^2, X^3, ..., X^D): (K_3 X)^+ = 2 X^3, (K_3 X)^- = 0, (K_3 X)^3 = X^-.
        for col in range(m_amb):
            kp_c = k3[0][col] + k3[dim][col]
            km_c = k3[0][col] - k3[dim][col]
            require(kp_c == (QI(2, 0) if col == 3 else Q0), f"D={dim} (K_3 X)^+ col {col}")
            require(km_c.is_zero(), f"D={dim} (K_3 X)^- col {col}")
            exp_3 = Q1 if col == 0 else (QI(-1, 0) if col == dim else Q0)
            require(k3[3][col] == exp_3, f"D={dim} (K_3 X)^3 col {col}")

    # 5e. Exact rational check of Cauchy-surface bounds in Lemma 3.4.
    #     At eta = -1, X^+ = 1, X^i = x^i, X^- = -1 + |x|^2 (check -X^+ X^- + |x|^2 = 1).
    #     For |x| <= 1/10: X^0 = |x|^2 / 2, X^D = 1 - |x|^2 / 2.
    #     sin^2(psi) = |x|^2 / (1 + |x|^4 / 4) <= |x|^2 <= 1/100.
    #     Compare with sin(1/8) >= 1/8 - (1/8)^3 / 6 = 383/3072 > 1/10!
    r_max = Fraction(1, 10)
    sin_eighth_lo = Fraction(1, 8) - Fraction(1, 8 ** 3 * 6)
    require(sin_eighth_lo == Fraction(383, 3072), "sin(1/8) Taylor bound")
    require(r_max < sin_eighth_lo, "|x| <= 1/10 implies psi < 1/8")
    # Also check support of gamma: r < 2*eps, |x_3| < 2*eps, |x_perp| < 2*eps => |x|^2 < 12*eps^2 < (4*eps)^2.
    eps = Fraction(1, 100)
    require(4 + 4 + 4 < 16 and 5 * eps < r_max, "support inside |x| < 1/10")
    require(4 * eps + Fraction(eps, 8) < r_max, "domain of dependence inside |x| < 1/10")
    # Check T_0'(psi) = sin(psi)/sqrt(1 + sin^2(psi)) <= sin(psi) <= psi <= 1/4 on [0, 1/4],
    # T_0(psi) = int_0^psi T_0'(s) ds <= psi^2 / 2 <= 1/32, and |(chi T_0)'| <= 16*(1/32) + 1/4 = 3/4 < 1.
    psi_hi = Fraction(1, 4)
    t0_hi = Fraction(psi_hi * psi_hi, 2)
    require(t0_hi == Fraction(1, 32), "T_0 upper bound")
    require(16 * t0_hi + psi_hi == Fraction(3, 4) and Fraction(3, 4) < 1, "Cauchy slope < 1")
    # Check X^0, X^D at |x| = 1/10: X^D > 0 (so psi in [0, pi/2)), and -X^+ X^- + |x|^2 = 1.
    x2 = r_max * r_max
    x0 = Fraction(x2, 2)
    xd = 1 - Fraction(x2, 2)
    require(xd > 0 and -(x0 + xd) * (x0 - xd) + x2 == 1 and x0 + xd == 1, "flat-slicing embedding")

    # 5f. Verify 1904.05915 Sec. 5.1 parity-odd operator D_{bar alpha} on D=4 PM spin-2 mode:
    #     phi_{ij} = eta^{-1} e^+_{ij} exp(-i k (eta - x_3)), e^+ = (e_1 + i e_2)^{\otimes 2},
    #     bar alpha = eta^{-1}, with eps_{0123} = +sqrt(-g) = +eta^{-4}.
    #     D phi_{mu nu} = 2 eps_{rho sig lam (mu} (d^rho alpha) (nabla^sig phi^lam_{nu)}).
    #     Here d_0 alpha = -eta^{-2}, g^{00} = -eta^2 => d^0 alpha = +1 (all d^i alpha = 0).
    #     So rho = 0, sig, lam, mu in {1, 2, 3}.
    #     For phi_{0 mu} = 0 and spatial i, j: nabla_k phi_{l j} = d_k phi_{l j} = (i k delta_{k3}) phi_{l j},
    #     and nabla_k phi_{l 0} = (1/eta) phi_{l k}.
    #     Check D phi_{mu nu} for ALL mu, nu in {0, 1, 2, 3} at k = 1 (and note factor eta^4 from g^{ss} g^{ll} cancels eta^{-4}!).
    ep = [[Q0 for _ in range(3)] for _ in range(3)]
    v_plus = [Q1, QI_UNIT, Q0]
    for i in range(3):
        for j in range(3):
            ep[i][j] = v_plus[i] * v_plus[j]
    def lc3(a: int, b: int, c: int) -> int:
        if (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            return 1
        if (a, b, c) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)):
            return -1
        return 0
    # Spatial components (mu=i, nu=j in 0,1,2 representing 1,2,3):
    # eps_{0, sig, lam, i} * g^{sig sig} * g^{lam lam} = lc3(sig, lam, i) * eta^{-4} * eta^4 = lc3(sig, lam, i).
    # nabla_sig phi_{lam, j} = i * k * delta_{sig, 2} * phi_{lam, j}.
    d_ep = [[Q0 for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            t1 = sum((lc3(2, lam, i) * QI_UNIT * ep[lam][j] for lam in range(3)), Q0)
            t2 = sum((lc3(2, lam, j) * QI_UNIT * ep[lam][i] for lam in range(3)), Q0)
            d_ep[i][j] = t1 + t2  # 2 * (1/2)(t1 + t2)
    # Check D phi_{i 0}: sum_{sig, lam} lc3(sig, lam, i) * (1/eta) * ep[lam][sig] = 0 by symmetry of ep!
    for i in range(3):
        d_i0 = sum((lc3(sig, lam, i) * ep[lam][sig] for sig in range(3) for lam in range(3)), Q0)
        require(d_i0.is_zero(), f"D phi_{i}0 = 0")
    # Check D phi = +2 k phi (purely REAL nonzero eigenvalue, NOT purely imaginary!).
    require(mat_eq(d_ep, mat_scale(2, ep)), f"parity-odd eigenvalue mismatch: {d_ep}")
    # Also check anti-self-dual e^- = conj(e^+) gives -2 k phi (still purely real!).
    em = mat_conj(ep)
    d_em = [[
        sum((lc3(2, lam, i) * QI_UNIT * em[lam][j] + lc3(2, lam, j) * QI_UNIT * em[lam][i] for lam in range(3)), Q0)
        for j in range(3)
    ] for i in range(3)]
    require(mat_eq(d_em, mat_scale(-2, em)), "parity-odd e^- eigenvalue")

    # 5g. Verify so(1, D) Casimir C_2 = sum M_{0i}^2 + C_K and Prop. 4(b) branching witness mu_*.
    for d in range(4, 10):
        # On U_{2, 0}: C_2 = D (same as vector rep Y(1, 0) of so(1, D)).
        # Check on vector rep: sum_{i=1}^D M_{0i}^2 e_0 = D e_0, C_K e_0 = 0.
        rho0 = Fraction(d - 1, 2)
        q = (d - 1) // 2
        rhos = [rho0 - j for j in range(1, q + 1)]
        # U_{2, 0}: F_0 = -1 (D=4, F_1=2) or F_0 = -2 (D>=5, F_1=2, F_2=1, rest 0).
        if d == 4:
            lam_b = Fraction(-1) + rho0
            fs = [Fraction(2)]
        else:
            lam_b = Fraction(-2) + rho0
            fs = [Fraction(2), Fraction(1)] + [Fraction(0)] * (q - 2)
        c2 = lam_b * lam_b - rho0 * rho0 + sum(
            ((fs[j] + rhos[j]) ** 2 - rhos[j] ** 2 for j in range(q)), Fraction(0)
        )
        require(c2 == d, f"D={d} U_{{2,0}} Casimir {c2} != {d}")
        r = d // 2
        mu_21 = tuple(Fraction(2) if a == 0 else (Fraction(1) if a == 1 else Fraction(0)) for a in range(r))
        require(c_k(d, mu_21) - c2 > 0, f"D={d} C_K(2,1) - C_2 > 0")

        # Prop. 4(b): Spin(D+1) -> Spin(D) branching witness mu_* for all dominant g with g_1 <= 3.
        rp = (d + 1) // 2
        for g in dominant_so_weights(d + 1, 3):
            if (d + 1) % 2 == 1:
                # D = 2 rp (even): g_1 >= f_1 >= g_2 >= ... >= g_{rp} >= |f_{rp}|.
                mu_star = tuple(g[a + 1] for a in range(rp - 1)) + (g[rp - 1],)
                require(is_dominant_so(d, mu_star), f"D={d} mu_* dominant")
                for a in range(rp - 1):
                    require(g[a] >= mu_star[a] >= g[a + 1], f"D={d} interlace {a}")
                require(g[rp - 1] >= abs(mu_star[rp - 1]), f"D={d} interlace last")
            else:
                # D = 2 rp - 1 (odd): g_1 >= f_1 >= g_2 >= ... >= f_{rp-1} >= |g_{rp}|.
                mu_star = tuple(g[a + 1] for a in range(rp - 2)) + (abs(g[rp - 1]),)
                require(is_dominant_so(d, mu_star), f"D={d} mu_* dominant")
                for a in range(rp - 2):
                    require(g[a] >= mu_star[a] >= g[a + 1], f"D={d} interlace {a}")
                require(g[rp - 2] >= mu_star[rp - 2] >= abs(g[rp - 1]), f"D={d} interlace last")
            # Same bosonic/fermionic parity (all in Z or all in Z + 1/2).
            require(all((x - g[0]).denominator == 1 for x in mu_star), f"D={d} mu_* parity")

    end_section(
        "3D TT projector L_s (s=1..4), dS_D [div, Box] and TT PM equations, ambient "
        "Euler-Taylor and holonomy reconstruction, Cauchy bounds, D=4 parity-odd eigenvalue, "
        "and Prop. 4 Casimir/branching verified"
    )


def main() -> None:
    print("PC-10923 exact-arithmetic verification (Python stdlib, Z / Q / Q[i])")
    check_section_1()
    check_section_2()
    check_section_3()
    check_section_4()
    check_section_5()
    total = sum(n for _, n in SECTION_COUNTS)
    if total != CHECK_COUNT:
        raise RuntimeError("Internal check counter mismatch")
    print(f"ALL {CHECK_COUNT} CHECKS PASSED.")


if __name__ == "__main__":
    main()
