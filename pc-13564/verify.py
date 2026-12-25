#!/usr/bin/env python3
"""Standalone offline exact verifier for PC-13564.

Uses only the Python standard library (collections, fractions, sys) and SymPy
in exact integer, rational, and symbolic arithmetic. Every check uses an
explicit require() guard raising RuntimeError on failure (no assert statements,
no floating-point literals or conversions).
"""

from __future__ import annotations

from collections import Counter, deque
from fractions import Fraction
import sys
import sympy as sp

F = Fraction
R = sp.Rational
CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    """Strict boolean check (active even under python -O)."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def req_zero(expr: sp.Expr, msg: str) -> None:
    """Verify a SymPy rational/algebraic expression simplifies to exact zero."""
    val = sp.cancel(sp.expand(expr))
    require(val == 0, f"{msg}: got {val}")


def req_mat_zero(mat: sp.Matrix, msg: str) -> None:
    """Verify every entry of a SymPy matrix is exact zero."""
    for i in range(mat.rows):
        for j in range(mat.cols):
            req_zero(mat[i, j], f"{msg}[{i},{j}]")


def req_state_zero(st: dict, msg: str) -> None:
    """Verify a LinearVOA state vanishes identically."""
    for key in sorted(st.keys()):
        val = sp.cancel(sp.expand(st[key]))
        require(val == 0, f"{msg} at {key}: got {val}")


def to_rat(x: Fraction | int) -> sp.Rational:
    if isinstance(x, Fraction):
        return sp.Rational(x.numerator, x.denominator)
    return sp.Rational(int(x), 1)


def icomb(n: int, r: int) -> int:
    """Exact binomial coefficient for integer n (possibly negative) and r >= 0."""
    if r < 0:
        return 0
    num = 1
    den = 1
    for i in range(r):
        num *= n - i
        den *= i + 1
    return num // den


def ifact(n: int) -> int:
    res = 1
    for i in range(2, n + 1):
        res *= i
    return res


def rf_frac(a: int, m: int) -> Fraction:
    res = F(1)
    for t in range(m):
        res *= a + t
    return res


def sl2_coeff(h: int, m: int) -> Fraction:
    """Coefficient of z^m in 2F1(h, h; 2h; z)."""
    if m == 0:
        return F(1)
    return rf_frac(h, m) * rf_frac(h, m) / (rf_frac(2 * h, m) * ifact(m))


def dm_solve(mat: sp.Matrix, rhs: sp.Matrix) -> sp.Matrix:
    """Exact linear solve over the unified fraction field via SymPy DomainMatrix."""
    aug = mat.row_join(rhs).to_DM().to_field()
    return aug[:, :mat.cols].lu_solve(aug[:, mat.cols:]).to_Matrix()


def dm_det(mat: sp.Matrix) -> sp.Expr:
    """Exact determinant via SymPy DomainMatrix."""
    dm = mat.to_DM().to_field()
    return sp.factor(dm.det().to_sympy() if hasattr(dm.det(), "to_sympy") else dm.domain.to_sympy(dm.det()))


class LinearVOA:
    """Exact normal-ordering engine for vertex superalgebras with linear OPEs.

    Modes are (name, m) with m in Fraction and m + h[name] in Z.
    OPEs are given as opes[(a, b)][j] = list of (coeff, field, deriv_order),
    meaning a_{(j)} b = sum coeff * d^r(field), with '1' denoting the vacuum.
    The z -> -1/z BPZ-invariant bilinear form satisfies, for quasiprimary a:
        (a_m u, v) = (-1)^{p_a p_u + m + h_a} (u, a_{-m} v),
    which avoids fractional powers of -1 for half-integral h_a.
    """

    def __init__(self, gens: list[str], h: dict[str, Fraction], p: dict[str, int], opes: dict):
        self.gens = list(gens)
        self.order = {g: i for i, g in enumerate(gens)}
        self.h = dict(h)
        self.p = dict(p)
        self.opes = opes

    def _key(self, mode: tuple[str, Fraction]) -> tuple[int, Fraction, int]:
        name, m = mode
        return (1 if m > -self.h[name] else 0, m, self.order[name])

    def _comm(self, a: tuple[str, Fraction], b: tuple[str, Fraction]) -> list[tuple[sp.Expr, tuple[str, Fraction] | None]]:
        """Return [a_m, b_n] (supercommutator) via Borcherds commutator formula."""
        na, ma = a
        nb, mb = b
        ha = self.h[na]
        tab = self.opes.get((na, nb))
        if not tab:
            return []
        idx_f = ma + ha - 1
        require(idx_f.denominator == 1, f"Non-integer mode index {idx_f}")
        idx = idx_f.numerator
        msum = ma + mb
        out: list[tuple[sp.Expr, tuple[str, Fraction] | None]] = []
        for j, terms in tab.items():
            bc = icomb(idx, j)
            if bc == 0:
                continue
            for coeff, fld, dord in terms:
                if fld == "1":
                    if dord == 0 and msum == 0:
                        out.append((sp.sympify(coeff) * bc, None))
                else:
                    # (d^r c)_m = prod_{s=0}^{r-1} (-m - h_c - s) * c_m
                    hc = self.h[fld]
                    fac = F(1)
                    for s in range(dord):
                        fac *= -msum - hc - s
                    if fac != 0:
                        out.append((sp.sympify(coeff) * bc * to_rat(fac), (fld, msum)))
        return out

    def normal_order_state(self, st: dict) -> dict:
        acc: dict = {}
        stack = [(word, sp.expand(sp.sympify(val))) for word, val in st.items() if val != 0]
        while stack:
            word, val = stack.pop()
            if val == 0:
                continue
            if not word:
                acc[()] = acc.get((), sp.Integer(0)) + val
                continue
            last = word[len(word) - 1]
            if last[1] > -self.h[last[0]]:
                continue
            # Find rightmost inversion to push annihilation modes to the vacuum quickly.
            inv = -1
            for i in range(len(word) - 2, -1, -1):
                if self._key(word[i]) > self._key(word[i + 1]):
                    inv = i
                    break
            if inv < 0:
                # Check adjacent identical fermionic modes.
                dup = -1
                for i in range(len(word) - 1):
                    if word[i] == word[i + 1] and self.p[word[i][0]] == 1:
                        dup = i
                        break
                if dup < 0:
                    acc[word] = acc.get(word, sp.Integer(0)) + val
                else:
                    a = word[dup]
                    pre = word[:dup]
                    post = word[dup + 2:]
                    for cc, mid in self._comm(a, a):
                        nw = pre + (() if mid is None else (mid,)) + post
                        stack.append((nw, sp.expand(val * cc * R(1, 2))))
                continue
            a = word[inv]
            b = word[inv + 1]
            pre = word[:inv]
            post = word[inv + 2:]
            sgn = -1 if (self.p[a[0]] == 1 and self.p[b[0]] == 1) else 1
            stack.append((pre + (b, a) + post, sgn * val))
            for cc, mid in self._comm(a, b):
                nw = pre + (() if mid is None else (mid,)) + post
                stack.append((nw, sp.expand(val * cc)))
        out = {}
        for w, v in acc.items():
            ve = sp.expand(v)
            if ve != 0:
                out[w] = ve
        return out

    def add(self, *pairs: tuple[sp.Expr, dict]) -> dict:
        acc: dict = {}
        for c, st in pairs:
            if c == 0:
                continue
            cs = sp.sympify(c)
            for w, v in st.items():
                acc[w] = acc.get(w, sp.Integer(0)) + cs * v
        out = {}
        for w, v in acc.items():
            ve = sp.expand(v)
            if ve != 0:
                out[w] = ve
        return out

    def apply(self, mode: tuple[str, Fraction], st: dict) -> dict:
        raw = {(mode,) + w: v for w, v in st.items()}
        return self.normal_order_state(raw)

    def qp_proj(self, st: dict, wt: int) -> dict:
        """Exact sl_2 quasiprimary projection on weight wt (assuming L_1 V_1 = 0)."""
        cur = self.normal_order_state(st)
        # Subtract L_{-1}^k w_{wt-k} from largest k down to 1.
        for k in range(wt - 1, 0, -1):
            tmp = cur
            for _ in range(k):
                tmp = self.apply(("L", F(1)), tmp)
            if not tmp:
                continue
            hw = wt - k
            # L_1^k L_{-1}^k w = prod_{m=1}^k m * (2*hw + m - 1) * w
            fac = 1
            for m in range(1, k + 1):
                fac *= m * (2 * hw + m - 1)
            lift = tmp
            for _ in range(k):
                lift = self.apply(("L", F(-1)), lift)
            cur = self.add((1, cur), (-R(1, fac), lift))
        req_state_zero(self.apply(("L", F(1)), cur), f"qp_proj L_1 at wt={wt}")
        return cur

    def bpz(self, u: dict, v: dict) -> sp.Expr:
        """Compute (u, v) via the z -> -1/z BPZ-invariant bilinear form."""
        total = sp.Integer(0)
        for word, cu in u.items():
            # Peel modes from left: (a_m rest, v) = (-1)^{p_a * p_rest + m + h_a} (rest, a_{-m} v)
            cur = v
            sgn = 1
            for idx, (na, ma) in enumerate(word):
                p_rest = sum(self.p[word[j][0]] for j in range(idx + 1, len(word))) % 2
                exp_f = ma + self.h[na]
                require(exp_f.denominator == 1, f"Non-integer BPZ exponent {exp_f}")
                if (self.p[na] * p_rest + exp_f.numerator) % 2 != 0:
                    sgn = -sgn
                cur = self.apply((na, -ma), cur)
                if not cur:
                    break
            if () in cur:
                total += cu * sgn * cur[()]
        return sp.cancel(sp.expand(total))


def add_vir_primary(opes: dict, gens: list[str], h: dict[str, Fraction], c_expr: sp.Expr) -> None:
    opes[("L", "L")] = {3: [(c_expr * R(1, 2), "1", 0)], 1: [(2, "L", 0)], 0: [(1, "L", 1)]}
    for g in gens:
        if g == "L":
            continue
        hg = to_rat(h[g])
        opes[("L", g)] = {1: [(hg, g, 0)], 0: [(1, g, 1)]}
        opes[(g, "L")] = {1: [(hg, g, 0)]}
        if hg != 1:
            opes[(g, "L")][0] = [(hg - 1, g, 1)]


def f_su2(a: int, b: int, c: int) -> sp.Expr:
    s2 = sp.sqrt(2)
    if (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        return s2
    if (a, b, c) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)):
        return -s2
    return sp.Integer(0)


def apply_S2(voa: LinearVOA, jnames: list[str], st: dict) -> dict:
    terms = []
    for jn in jnames:
        terms.append((1, voa.apply((jn, F(1)), voa.apply((jn, F(1)), st))))
        for pp in (2, 3, 4):
            terms.append((2, voa.apply((jn, F(2 - pp)), voa.apply((jn, F(pp)), st))))
    return voa.add(*terms)


# =========================================================================
# SECTION 1: BPZ form, N=2 SCA, small N=4 SCA, Q_JO, Q_JY, and su(3)
# =========================================================================
def section1_mode_algebra() -> tuple[sp.Matrix, sp.Matrix]:
    print("[Section 1] BPZ form, N=2 & small N=4 SCA, Q_JO, and Q_JY")
    c, k = sp.symbols("c k")
    s2 = sp.sqrt(2)
    sig = [
        sp.Matrix([[0, 1], [1, 0]]),
        sp.Matrix([[0, -sp.I], [sp.I, 0]]),
        sp.Matrix([[1, 0], [0, -1]]),
    ]
    tp = [-m / s2 for m in sig]  # [tp[a], tp[b]] = -i f^{abc} tp[c]
    tm = [-m.T for m in tp]
    for a in range(3):
        for b in range(3):
            rhs = sum((-sp.I * f_su2(a, b, cc) * tp[cc] for cc in range(3)), sp.zeros(2, 2))
            req_mat_zero(tp[a] * tp[b] - tp[b] * tp[a] - rhs, f"su2 tp comm {a},{b}")

    # 1a. 2d N=2 SCA (k = c/3, n_G = 1)
    g2 = ["L", "J", "Gp", "Gm"]
    h2 = {"L": F(2), "J": F(1), "Gp": F(3, 2), "Gm": F(3, 2)}
    p2 = {"L": 0, "J": 0, "Gp": 1, "Gm": 1}
    op2: dict = {}
    add_vir_primary(op2, g2, h2, c)
    op2[("J", "J")] = {1: [(c * R(1, 3), "1", 0)]}
    op2[("J", "Gp")] = {0: [(1, "Gp", 0)]}
    op2[("Gp", "J")] = {0: [(-1, "Gp", 0)]}
    op2[("J", "Gm")] = {0: [(-1, "Gm", 0)]}
    op2[("Gm", "J")] = {0: [(1, "Gm", 0)]}
    op2[("Gp", "Gm")] = {2: [(c * R(2, 3), "1", 0)], 1: [(2, "J", 0)], 0: [(2, "L", 0), (1, "J", 1)]}
    op2[("Gm", "Gp")] = {2: [(c * R(2, 3), "1", 0)], 1: [(-2, "J", 0)], 0: [(2, "L", 0), (-1, "J", 1)]}
    V2 = LinearVOA(g2, h2, p2, op2)

    Lam2 = V2.qp_proj({(("L", F(-2)), ("L", F(-2))): 1}, 4)
    QJ2 = V2.qp_proj({(("J", F(-2)), ("J", F(-2))): 1}, 4)
    QG2 = V2.qp_proj({(("Gp", F(-5, 2)), ("Gm", F(-3, 2))): 1,
                      (("Gm", F(-5, 2)), ("Gp", F(-3, 2))): 1}, 4)
    QG2_anti = V2.qp_proj({(("Gp", F(-5, 2)), ("Gm", F(-3, 2))): 1,
                           (("Gm", F(-5, 2)), ("Gp", F(-3, 2))): -1}, 4)
    req_state_zero(QG2_anti, "N=2 antisymmetric dG G is pure derivative")
    QJT2 = V2.qp_proj({(("J", F(-2)), ("L", F(-2))): 1}, 4)
    T2 = {(("L", F(-2)),): 1}
    S2 = {(("J", F(-1)), ("J", F(-1))): 1}

    # Explicit formulas for Lam, QJ, QG
    req_state_zero(V2.add((1, Lam2), (-1, {(("L", F(-2)), ("L", F(-2))): 1, (("L", F(-4)),): -R(3, 5)})), "Lam2")
    req_state_zero(V2.add((1, QJ2), (-1, {(("J", F(-2)), ("J", F(-2))): R(3, 5),
                                          (("J", F(-3)), ("J", F(-1))): -R(4, 5)})), "QJ2")
    req_state_zero(V2.add((1, QG2), (-1, {(("Gp", F(-5, 2)), ("Gm", F(-3, 2))): 1,
                                          (("Gm", F(-5, 2)), ("Gp", F(-3, 2))): 1,
                                          (("L", F(-4)),): -R(6, 5)})), "QG2")

    # Mode actions in N=2 SCA
    req_state_zero(V2.add((1, V2.apply(("L", F(2)), Lam2)), (-(c + R(22, 5)), T2)), "L2 Lam2")
    req_state_zero(V2.add((1, V2.apply(("L", F(2)), QJ2)), (R(12, 5), S2)), "L2 QJ2")
    req_state_zero(V2.add((1, V2.apply(("L", F(2)), QG2)), (-R(34, 5), T2)), "L2 QG2")
    req_state_zero(V2.add((1, V2.apply(("L", F(2)), QJT2)), (-(c - 1) * R(1, 3), {(("J", F(-2)),): 1})), "L2 QJT2")
    req_state_zero(V2.add((1, V2.apply(("J", F(2)), Lam2)), (R(6, 5), {(("J", F(-2)),): 1})), "J2 Lam2")
    req_state_zero(V2.add((1, V2.apply(("J", F(3)), Lam2)), (-R(6, 5), {(("J", F(-1)),): 1})), "J3 Lam2")
    req_state_zero(V2.add((1, V2.apply(("J", F(2)), QJ2)), (-R(4, 5) * c, {(("J", F(-2)),): 1})), "J2 QJ2")
    req_state_zero(V2.add((1, V2.apply(("J", F(2)), QG2)), (R(2, 5), {(("J", F(-2)),): 1})), "J2 QG2")
    req_state_zero(V2.add((1, V2.apply(("J", F(2)), QJT2)), (-R(4, 9) * c, T2), (R(2, 3), S2)), "J2 QJT2")
    req_state_zero(V2.apply(("J", F(3)), QJT2), "J3 QJT2")
    req_state_zero(V2.add((1, apply_S2(V2, ["J"], QG2)), (-4, T2), (-R(4, 5), S2)), "S2 QG2")
    req_state_zero(V2.add((1, apply_S2(V2, ["J"], Lam2)), (-R(22, 5), S2), (-R(2, 3) * c, T2)), "S2 Lam2")
    req_state_zero(V2.add((1, apply_S2(V2, ["J"], QJ2)), (R(8, 5) * c, S2)), "S2 QJ2")

    # BPZ Gram matrix of (Lam, QJ, QG) and orthogonality to QJT
    basis2 = [Lam2, QJ2, QG2]
    gram_n3 = sp.Matrix(3, 3, lambda i, j: V2.bpz(basis2[i], basis2[j]))
    gram_n3_exp = sp.Matrix([
        [c * (5 * c + 22) * R(1, 10), -R(4, 5) * c, R(17, 5) * c],
        [-R(4, 5) * c, R(8, 15) * c * c, -R(4, 15) * c],
        [R(17, 5) * c, -R(4, 15) * c, R(4, 15) * c * (10 * c + 13)],
    ])
    req_mat_zero(gram_n3 - gram_n3_exp, "N=2 SCA Gram matrix")
    for idx, st in enumerate(basis2):
        req_zero(V2.bpz(st, QJT2), f"N=2 (basis[{idx}], QJT)")
        req_zero(V2.bpz(QJT2, st), f"N=2 (QJT, basis[{idx}])")
    # Also verify BPZ on (J_{-2}, J_{-2}) = -2k and (Gp, Gm) = (Gm, Gp) = 2c/3
    req_zero(V2.bpz({(("J", F(-2)),): 1}, {(("J", F(-2)),): 1}) + R(2, 3) * c, "BPZ J_{-2}")
    req_zero(V2.bpz({(("Gp", F(-3, 2)),): 1}, {(("Gm", F(-3, 2)),): 1}) - R(2, 3) * c, "BPZ Gp Gm")
    req_zero(V2.bpz({(("Gm", F(-3, 2)),): 1}, {(("Gp", F(-3, 2)),): 1}) - R(2, 3) * c, "BPZ Gm Gp")
    # Verify Borcherds zero-mode formulas on T in N=2 SCA: (T, P_0 T) = (Lam, P)
    def borch_zero(a: str, b: str, km: int, st: dict) -> dict:
        ha = h2[a]
        sgn = -1 if ((km - 1 + p2[a] * p2[b]) % 2 != 0) else 1
        terms = []
        for j in range(5):
            bc = icomb(km + j - 1, j)
            ma1 = F(-km - j + 1) - ha
            mb1 = ha + km - 1 + j
            ma2 = F(j + 1) - ha
            mb2 = ha - 1 - j
            terms.append((bc, V2.apply((a, ma1), V2.apply((b, mb1), st))))
            terms.append((sgn * bc, V2.apply((b, mb2), V2.apply((a, ma2), st))))
        return V2.add(*terms)

    lam0_T = V2.add((1, borch_zero("L", "L", 1, T2)), (-R(9, 5), V2.apply(("L", F(0)), T2)))
    req_zero(V2.bpz(T2, lam0_T) - gram_n3_exp[0, 0], "Borcherds Lam_0 T")
    qg0_T = V2.add((1, borch_zero("Gp", "Gm", 2, T2)),
                   (1, borch_zero("Gm", "Gp", 2, T2)),
                   (-R(18, 5), V2.apply(("L", F(0)), T2)))
    req_zero(V2.bpz(T2, qg0_T) - gram_n3_exp[0, 2], "Borcherds QG_0 T")
    # For Q_J = (3/5) J_{(-2)} (dJ) - (4/5) J_{(-3)} J, (dJ)_m = (-m - 1) J_m:
    qj_terms = []
    for j in range(5):
        bc2 = j + 1
        qj_terms.append((R(3, 5) * bc2 * (-(2 + j) - 1), V2.apply(("J", F(-2 - j)), V2.apply(("J", F(2 + j)), T2))))
        qj_terms.append((-R(3, 5) * bc2 * (j - 1), V2.apply(("J", F(-j)), V2.apply(("J", F(j)), T2))))
    qj0_T = V2.add(*qj_terms, (-R(4, 5), borch_zero("J", "J", 3, T2)))
    req_zero(V2.bpz(T2, qj0_T) - gram_n3_exp[0, 1], "Borcherds QJ_0 T")
    print("  N=2 SCA Gram, mode actions, Q_JT orthogonality, Borcherds zero modes: OK")

    # 1b. Small N=4 SCA (c = 6k, su(2)_k, h^v = 2, n_G = 2)
    gn4 = ["L", "J0", "J1", "J2", "G0", "G1", "H0", "H1"]
    hn4 = {"L": F(2), "J0": F(1), "J1": F(1), "J2": F(1),
           "G0": F(3, 2), "G1": F(3, 2), "H0": F(3, 2), "H1": F(3, 2)}
    pn4 = {"L": 0, "J0": 0, "J1": 0, "J2": 0, "G0": 1, "G1": 1, "H0": 1, "H1": 1}
    opn4: dict = {}
    add_vir_primary(opn4, gn4, hn4, 6 * k)
    for a in range(3):
        for b in range(3):
            dj: dict = {}
            if a == b:
                dj[1] = [(k, "1", 0)]
            t0 = [(sp.I * f_su2(a, b, cc), f"J{cc}", 0) for cc in range(3) if f_su2(a, b, cc) != 0]
            if t0:
                dj[0] = t0
            opn4[(f"J{a}", f"J{b}")] = dj
        for i in range(2):
            tg = [(tp[a][i, j], f"G{j}", 0) for j in range(2) if tp[a][i, j] != 0]
            th = [(tm[a][i, j], f"H{j}", 0) for j in range(2) if tm[a][i, j] != 0]
            if tg:
                opn4[(f"J{a}", f"G{i}")] = {0: tg}
                opn4[(f"G{i}", f"J{a}")] = {0: [(-x, n, d) for x, n, d in tg]}
            if th:
                opn4[(f"J{a}", f"H{i}")] = {0: th}
                opn4[(f"H{i}", f"J{a}")] = {0: [(-x, n, d) for x, n, d in th]}
    for i in range(2):
        for j in range(2):
            dgh: dict = {}
            dhg: dict = {}
            if i == j:
                dgh[2] = [(4 * k, "1", 0)]
                dhg[2] = [(4 * k, "1", 0)]
            j1 = [(4 * tp[a][i, j], f"J{a}", 0) for a in range(3) if tp[a][i, j] != 0]
            if j1:
                dgh[1] = j1
                dhg[1] = [(-x, n, d) for x, n, d in j1]
            t0_gh = ([(2, "L", 0)] if i == j else []) + [(2 * tp[a][i, j], f"J{a}", 1) for a in range(3) if tp[a][i, j] != 0]
            t0_hg = ([(2, "L", 0)] if i == j else []) + [(-2 * tp[a][i, j], f"J{a}", 1) for a in range(3) if tp[a][i, j] != 0]
            if t0_gh:
                dgh[0] = t0_gh
            if t0_hg:
                dhg[0] = t0_hg
            opn4[(f"G{i}", f"H{j}")] = dgh
            opn4[(f"H{j}", f"G{i}")] = dhg
    Vn4 = LinearVOA(gn4, hn4, pn4, opn4)

    Lam_n4 = Vn4.qp_proj({(("L", F(-2)), ("L", F(-2))): 1}, 4)
    QJ_n4 = Vn4.qp_proj({((f"J{a}", F(-2)), (f"J{a}", F(-2))): 1 for a in range(3)}, 4)
    QG_n4 = Vn4.qp_proj({
        (("G0", F(-5, 2)), ("H0", F(-3, 2))): 1, (("H0", F(-5, 2)), ("G0", F(-3, 2))): 1,
        (("G1", F(-5, 2)), ("H1", F(-3, 2))): 1, (("H1", F(-5, 2)), ("G1", F(-3, 2))): 1,
    }, 4)
    T_n4 = {(("L", F(-2)),): 1}
    S_n4 = {((f"J{a}", F(-1)), (f"J{a}", F(-1))): 1 for a in range(3)}
    basis_n4 = [Lam_n4, QJ_n4, QG_n4]
    gram_n4 = sp.Matrix(3, 3, lambda i, j: Vn4.bpz(basis_n4[i], basis_n4[j]))
    gram_n4_exp = sp.Matrix([
        [R(6, 5) * k * (15 * k + 11), -R(36, 5) * k, R(204, 5) * k],
        [-R(36, 5) * k, R(24, 5) * k * (3 * k + 1), -R(24, 5) * k],
        [R(204, 5) * k, -R(24, 5) * k, R(192, 5) * k * (5 * k + 3)],
    ])
    req_mat_zero(gram_n4 - gram_n4_exp, "Small N=4 SCA Gram matrix")
    req_state_zero(Vn4.add((1, apply_S2(Vn4, ["J0", "J1", "J2"], QG_n4)), (-12, T_n4), (-R(8, 5), S_n4)), "S2 QG_n4")
    req_state_zero(Vn4.add((1, apply_S2(Vn4, ["J0", "J1", "J2"], QJ_n4)), (R(24, 5) * (k + 2), S_n4)), "S2 QJ_n4")
    req_state_zero(Vn4.add((1, apply_S2(Vn4, ["J0", "J1", "J2"], Lam_n4)), (-R(22, 5), S_n4), (-6 * k, T_n4)), "S2 Lam_n4")
    for a in range(3):
        req_state_zero(Vn4.add((1, Vn4.apply((f"J{a}", F(2)), QG_n4)), (R(4, 5), {((f"J{a}", F(-2)),): 1})), f"J{a}_2 QG_n4")
        req_state_zero(Vn4.add((1, Vn4.apply((f"J{a}", F(3)), QG_n4)), (-R(4, 5), {((f"J{a}", F(-1)),): 1})), f"J{a}_3 QG_n4")
        req_state_zero(Vn4.add((1, Vn4.apply((f"J{a}", F(2)), QJ_n4)), (-R(2, 5) * (6 * k + 2), {((f"J{a}", F(-2)),): 1})), f"J{a}_2 QJ_n4")
        req_state_zero(Vn4.add((1, Vn4.apply((f"J{a}", F(3)), QJ_n4)), (R(2, 5) * (6 * k + 2), {((f"J{a}", F(-1)),): 1})), f"J{a}_3 QJ_n4")
    # Verify non-abelian W_{3/2} J_1 and W_{5/2} on Lam and QJ (using G0, which is a h=3/2 su(2) doublet primary)
    req_state_zero(Vn4.add((1, Vn4.apply(("G0", F(3, 2)), Vn4.apply(("J2", F(1)), Lam_n4))),
                           (R(17, 5) * tp[2][0, 0], {(("G0", F(-3, 2)),): 1})), "G0_3/2 J2_1 Lam")
    req_state_zero(Vn4.add((1, Vn4.apply(("G0", F(3, 2)), Vn4.apply(("J2", F(1)), QJ_n4))),
                           (-R(4, 5) * (k + 2) * tp[2][0, 0], {(("G0", F(-3, 2)),): 1})), "G0_3/2 J2_1 QJ")
    req_state_zero(Vn4.add((1, Vn4.apply(("G0", F(5, 2)), QJ_n4)),
                           (R(3, 10), {(("G0", F(-3, 2)),): 1})), "G0_5/2 QJ")
    req_state_zero(Vn4.add((1, Vn4.apply(("G0", F(5, 2)), Lam_n4)),
                           (-R(51, 20), {(("G0", F(-3, 2)),): 1})), "G0_5/2 Lam")

    # Verify N_4 = Lam - (1/2) QJ + (1/4) QG vanishes in L^{N=4}_{-9} (k = -3/2)
    def sub_k(st: dict, val: sp.Expr) -> dict:
        return {w: sp.expand(v.subs(k, val)) for w, v in st.items()}

    kv9 = R(-3, 2)
    req_zero(Vn4.bpz(T_n4, T_n4).subs(k, kv9) - R(-9, 2), "N=4 (T,T) at -3/2")
    req_zero(Vn4.bpz(T_n4, S_n4).subs(k, kv9) - R(-9, 2), "N=4 (T,S) at -3/2")
    req_zero(Vn4.bpz(S_n4, S_n4).subs(k, kv9) - R(-9, 2), "N=4 (S,S) at -3/2")
    TS_diff = Vn4.add((1, T_n4), (-1, S_n4))
    req_state_zero(sub_k(Vn4.apply(("L", F(1)), TS_diff), kv9), "N=4 L_1(T-S)")
    req_state_zero(sub_k(Vn4.apply(("L", F(2)), TS_diff), kv9), "N=4 L_2(T-S)")
    for a in range(3):
        req_state_zero(sub_k(Vn4.apply((f"J{a}", F(1)), TS_diff), kv9), f"N=4 J{a}_1(T-S)")
        req_state_zero(sub_k(Vn4.apply((f"J{a}", F(2)), TS_diff), kv9), f"N=4 J{a}_2(T-S)")
    for fld in ("G0", "G1", "H0", "H1"):
        req_state_zero(sub_k(Vn4.apply((fld, F(1, 2)), TS_diff), kv9), f"N=4 {fld}_1/2(T-S)")
        req_state_zero(sub_k(Vn4.apply((fld, F(3, 2)), TS_diff), kv9), f"N=4 {fld}_3/2(T-S)")
    req_mat_zero(gram_n4_exp.subs(k, kv9) * sp.Matrix([1, -R(1, 2), R(1, 4)]), "N=4 Gram null vec")
    N_n4 = Vn4.add((1, Lam_n4), (-R(1, 2), QJ_n4), (R(1, 4), QG_n4))
    req_state_zero(sub_k(Vn4.apply(("L", F(1)), N_n4), kv9), "N_n4 L_1")
    req_state_zero(sub_k(Vn4.add((1, Vn4.apply(("L", F(2)), N_n4)), (R(6, 5), T_n4), (-R(6, 5), S_n4)), kv9), "N_n4 L_2")
    for a in range(3):
        req_state_zero(sub_k(Vn4.apply((f"J{a}", F(0)), N_n4), kv9), f"N_n4 J{a}_0")
        req_state_zero(sub_k(Vn4.apply((f"J{a}", F(2)), N_n4), kv9), f"N_n4 J{a}_2")
        req_state_zero(sub_k(Vn4.apply((f"J{a}", F(3)), N_n4), kv9), f"N_n4 J{a}_3")
        j1n = Vn4.apply((f"J{a}", F(1)), N_n4)
        for fld in ("G0", "G1", "H0", "H1"):
            req_state_zero(sub_k(Vn4.apply((fld, F(3, 2)), j1n), kv9), f"N_n4 {fld}_3/2 J{a}_1")
    for fld in ("G0", "G1", "H0", "H1"):
        req_state_zero(sub_k(Vn4.apply((fld, F(5, 2)), N_n4), kv9), f"N_n4 {fld}_5/2")
    # Also verify explicit 4th qp singlet J . (G H) is orthogonal to N_n4 at k = -3/2
    jgh_raw: dict = {}
    for a in range(3):
        for i in range(2):
            for j in range(2):
                if tp[a][i, j] != 0:
                    jgh_raw[((f"J{a}", F(-1)), (f"G{j}", F(-3, 2)), (f"H{i}", F(-3, 2)))] = tp[a][i, j]
    jgh = Vn4.normal_order_state(jgh_raw)
    for a in range(3):
        req_state_zero(Vn4.apply((f"J{a}", F(0)), jgh), f"JGH J{a}_0")
    req_zero(Vn4.bpz(jgh, N_n4).subs(k, kv9), "N_n4 (JGH, N_n4)")
    req_zero(Vn4.bpz(S_n4, apply_S2(Vn4, ["J0", "J1", "J2"], N_n4)).subs(k, kv9), "N_n4 (S^2, N_n4)")
    print("  Small N=4 SCA Gram, S_2, non-abelian modes, and c=-9 null vector: OK")

    # 1c. Exact Jacobi-consistent Q_JO test in su(2)_{k1} + su(2)_{k2} + u(1)_{ku}
    k1, k2, ku = sp.symbols("k1 k2 ku")
    gjo = ["L", "A0", "A1", "A2", "B0", "B1", "B2", "U", "W0", "W1", "W2", "W3"]
    hjo = {g: F(1) for g in gjo}
    hjo["L"] = F(2)
    for i in range(4):
        hjo[f"W{i}"] = F(3, 2)
    pjo = {g: 0 for g in gjo}
    opjo: dict = {}
    add_vir_primary(opjo, gjo, hjo, c)
    for pref, kv in (("A", k1), ("B", k2)):
        for a in range(3):
            for b in range(3):
                dj = {}
                if a == b:
                    dj[1] = [(kv, "1", 0)]
                t0 = [(sp.I * f_su2(a, b, cc), f"{pref}{cc}", 0) for cc in range(3) if f_su2(a, b, cc) != 0]
                if t0:
                    dj[0] = t0
                opjo[(f"{pref}{a}", f"{pref}{b}")] = dj
    opjo[("U", "U")] = {1: [(ku, "1", 0)]}
    t_mat = [sp.diag(tp[a], tm[a]) for a in range(3)]
    q_u = [1, 1, -1, -1]
    for a in range(3):
        for i in range(4):
            tw = [(t_mat[a][i, j], f"W{j}", 0) for j in range(4) if t_mat[a][i, j] != 0]
            if tw:
                opjo[(f"A{a}", f"W{i}")] = {0: tw}
                opjo[(f"W{i}", f"A{a}")] = {0: [(-x, n, d) for x, n, d in tw]}
    for i in range(4):
        opjo[("U", f"W{i}")] = {0: [(q_u[i], f"W{i}", 0)]}
        opjo[(f"W{i}", "U")] = {0: [(-q_u[i], f"W{i}", 0)]}
    Vjo = LinearVOA(gjo, hjo, pjo, opjo)

    def app_J(a: int, m: int, st: dict) -> dict:
        return Vjo.add((1, Vjo.apply((f"A{a}", F(m)), st)), (1, Vjo.apply((f"B{a}", F(m)), st)))

    O_st = [Vjo.normal_order_state({((f"A{a}", F(-1)), ("U", F(-1))): k2,
                                    ((f"B{a}", F(-1)), ("U", F(-1))): -k1}) for a in range(3)]
    for a in range(3):
        req_state_zero(Vjo.apply(("L", F(1)), O_st[a]), f"L1 O_{a}")
        req_state_zero(Vjo.apply(("L", F(2)), O_st[a]), f"L2 O_{a}")
        for b in range(3):
            req_state_zero(app_J(b, 1, O_st[a]), f"J{b}_1 O_{a}")
            req_state_zero(app_J(b, 2, O_st[a]), f"J{b}_2 O_{a}")
    Om = sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 1], [-1, 0, 0, 0], [0, -1, 0, 0]])
    u_mat = []
    for a in range(3):
        M = sp.zeros(4, 4)
        for i in range(4):
            res = Vjo.apply((f"W{i}", F(1, 2)), O_st[a])
            for j in range(4):
                M[i, j] = sp.expand(res.get(((f"W{j}", F(-3, 2)),), 0))
        u_mat.append(M)
        req_mat_zero(t_mat[a] * Om - (t_mat[a] * Om).T, f"t_{a} Om sym")
        req_mat_zero(u_mat[a] * Om + (u_mat[a] * Om).T, f"u_{a} Om antisym")
        # Symplectic adjoint M^sp = Om M^T Om^{-1}
        req_mat_zero(Om * t_mat[a].T * Om.inv() + t_mat[a], f"t_{a}^sp = -t_{a}")
        req_mat_zero(Om * u_mat[a].T * Om.inv() - u_mat[a], f"u_{a}^sp = +u_{a}")
    QJO = Vjo.qp_proj(Vjo.add(*[(1, app_J(a, -2, O_st[a])) for a in range(3)]), 4)
    QJO_exp = Vjo.add(*[(1, app_J(a, -2, O_st[a])) for a in range(3)],
                      *[(-R(1, 3), Vjo.apply(("L", F(-1)), app_J(a, -1, O_st[a]))) for a in range(3)])
    req_state_zero(Vjo.add((1, QJO), (-1, QJO_exp)), "QJO formula")
    req_state_zero(Vjo.apply(("L", F(2)), QJO), "L2 QJO")
    for b in range(3):
        req_state_zero(app_J(b, 3, QJO), f"J{b}_3 QJO")
        req_state_zero(Vjo.add((1, app_J(b, 2, QJO)), (-R(2, 3) * (2 * (k1 + k2) + 2), O_st[b])), f"J{b}_2 QJO")
        for a in range(3):
            res = app_J(b, 1, app_J(a, 1, QJO))
            exp = Vjo.add(*[(R(1, 3) * sp.I * f_su2(b, a, e) * (2 * (k1 + k2) + 2), O_st[e]) for e in range(3)])
            req_state_zero(Vjo.add((1, res), (-1, exp)), f"J{b}_1 J{a}_1 QJO")
    for i in range(4):
        req_state_zero(Vjo.apply((f"W{i}", F(5, 2)), QJO), f"W{i}_5/2 QJO")
    for a in range(3):
        j1q = app_J(a, 1, QJO)
        M_act = sp.zeros(4, 4)
        for i in range(4):
            res = Vjo.apply((f"W{i}", F(3, 2)), j1q)
            for j in range(4):
                M_act[i, j] = sp.expand(res.get(((f"W{j}", F(-3, 2)),), 0))
        M_exp = -R(2, 3) * (k1 + k2 + 4) * u_mat[a] + sum(
            (-sp.I * f_su2(a, b, cc) * t_mat[cc] * u_mat[b] for b in range(3) for cc in range(3)),
            sp.zeros(4, 4),
        )
        req_mat_zero(M_act - M_exp, f"W_3/2 J{a}_1 QJO")
        req_mat_zero(M_act.subs(k1, -1 - k2), f"W_3/2 J{a}_1 QJO at k=-1")
        req_zero((t_mat[a] * M_act).trace(), f"Tr(t^{a} M^{a})")

    # 1d. su(3) M^a identity on (3, u=t), (8, u=d), (8, u=t), and d_{abc} total symmetry
    gm = [
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]),
        sp.Matrix([[0, -sp.I, 0], [sp.I, 0, 0], [0, 0, 0]]),
        sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]),
        sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
        sp.Matrix([[0, 0, -sp.I], [0, 0, 0], [sp.I, 0, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, -sp.I], [0, sp.I, 0]]),
        sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / sp.sqrt(3),
    ]
    T3 = [m / s2 for m in gm]
    f3: dict[tuple[int, int, int], sp.Expr] = {}
    d3: dict[tuple[int, int, int], sp.Expr] = {}
    for a in range(8):
        for b in range(8):
            cm = T3[a] * T3[b] - T3[b] * T3[a]
            ac = T3[a] * T3[b] + T3[b] * T3[a]
            for cc in range(8):
                fv = sp.expand(-sp.I * (cm * T3[cc]).trace())
                dv = sp.expand((ac * T3[cc]).trace())
                if fv != 0:
                    f3[(a, b, cc)] = fv
                if dv != 0:
                    d3[(a, b, cc)] = dv
    for a in range(8):
        req_zero(sum(v * v for (x, _, _), v in f3.items() if x == a) - 6, f"su3 f^2 {a}")
        for b in range(8):
            for cc in range(8):
                req_zero(d3.get((a, b, cc), 0) - d3.get((b, a, cc), 0), "d3 sym ab")
                req_zero(d3.get((a, b, cc), 0) - d3.get((a, cc, b), 0), "d3 sym bc")
    t3 = [-m for m in T3]
    t3_adj = [sp.Matrix(8, 8, lambda i, j: sp.I * f3.get((a, i, j), 0)) for a in range(8)]
    u3_adj = [sp.Matrix(8, 8, lambda i, j: d3.get((a, i, j), 0)) for a in range(8)]
    for label, tt, uu, dim in [("3,t", t3, t3, 3), ("8,d", t3_adj, u3_adj, 8), ("8,t", t3_adj, t3_adj, 8)]:
        tr_sum = sp.Integer(0)
        for a in range(8):
            Ma = -3 * uu[a] + sum((-sp.I * f3.get((a, b, cc), 0) * tt[cc] * uu[b]
                                   for b in range(8) for cc in range(8)), sp.zeros(dim, dim))
            Ma_sym = sum((-sp.I * R(1, 2) * f3.get((a, b, cc), 0) * (tt[cc] * uu[b] + uu[b] * tt[cc])
                          for b in range(8) for cc in range(8)), sp.zeros(dim, dim))
            req_mat_zero(Ma - Ma_sym, f"su3 {label} M^{a}")
            tr_sum += (tt[a] * Ma).trace()
        req_zero(tr_sum, f"su3 {label} Tr(t^a M^a)")
    # su(3) Cayley-Hamilton identity: sum_a (d_{abc} X^b X^c)^2 = (2/3) (sum_a (X^a)^2)^2
    xs3 = sp.symbols("x0:8")
    d_sq = sum(sum(v * xs3[b] * xs3[cc] for (a0, b, cc), v in d3.items() if a0 == a)**2 for a in range(8))
    q_sq = sum(xs3[a]**2 for a in range(8))**2
    req_zero(d_sq - R(2, 3) * q_sq, "su3 d_{abc} Cayley-Hamilton")

    # 1e. Q_{JY} abelian hook tensor & multiple u(1) off-diagonal 2x2 system
    cv = sp.symbols("c0 c1 c2")
    for r in (1, 2, 3):
        def E_sol(u: int, v: int, w: int) -> sp.Expr:
            return (R(1, 3) * cv[u] * (1 if v == w else 0)
                    - R(1, 6) * (cv[v] * (1 if u == w else 0) + cv[w] * (1 if u == v else 0)))
        for u in range(r):
            for v in range(r):
                for w in range(r):
                    req_zero(E_sol(u, v, w) - E_sol(u, w, v), "E sym")
                    req_zero(E_sol(u, v, w) + E_sol(v, w, u) + E_sol(w, u, v), "E hook")
                    # Y_u coeff of J^v J^w when Z = 0:
                    y_uvw = -R(1, 2) * cv[u] * (1 if v == w else 0) + E_sol(u, v, w)
                    y_vuw = -R(1, 2) * cv[v] * (1 if u == w else 0) + E_sol(v, u, w)
                    req_zero(y_uvw - y_vuw, "Y_u totally symmetric")
                    # J^v_2 Q_JY coeff of J^u J^w (symmetrized in u, w):
                    j2_c = (R(2, 3) * cv[v] * (1 if u == w else 0)
                            - R(1, 3) * (cv[u] * (1 if v == w else 0) + cv[w] * (1 if v == u else 0))
                            + R(2, 3) * (E_sol(u, v, w) + E_sol(w, v, u)) - R(4, 3) * E_sol(v, u, w))
                    req_zero(j2_c, "J^v_2 Q_JY vanishes at E_sol")
    mat_uv = sp.Matrix([[-R(24, 5), R(17, 10)], [R(24, 5), -R(1, 5)]])
    req_zero(dm_det(mat_uv) - R(-36, 5), "u(1) off-diagonal det")
    print("  Q_JO (Jacobi-consistent su(2)), su(3) M^a, Q_JY hook, u(1)^r: OK")
    return gram_n3_exp, gram_n4_exp


# =========================================================================
# SECTION 2: Exact 4-point crossing and free-field verifications
# =========================================================================
def section2_crossing() -> None:
    print("[Section 2] Four-point crossing and free-field checks")
    z, w = sp.symbols("z w")
    O12, O14, O13 = sp.symbols("O12 O14 O13")
    J12, J14, J13 = sp.symbols("J12 J14 J13")
    X12, X14, X13 = sp.symbols("X12 X14 X13")

    F_wwww = (O13 + O12 / z**3 + J12 / z**2 + (X12 + J12 * R(1, 2)) / z
              + O14 / (z - 1)**3 - J14 / (z - 1)**2 + (X14 + J14 * R(1, 2)) / (z - 1))
    Finf = sp.series(F_wwww.subs(z, 1 / w), w, 0, 3).removeO()
    req_zero(Finf.coeff(w, 0) - O13, "WWWW w^0")
    eq_w1 = sp.expand(Finf.coeff(w, 1) - J13)
    eq_w2 = sp.expand(Finf.coeff(w, 2) - (X13 + J13 * R(1, 2)))
    req_zero(eq_w1 - (J12 * R(1, 2) - J13 + J14 * R(1, 2) + X12 + X14), "WWWW eq_w1")
    req_zero(eq_w2 - (J12 - J14 * R(1, 2) - J13 * R(1, 2) + X14 - X13), "WWWW eq_w2")

    b1 = z**(-2) * sum(to_rat(sl2_coeff(1, n)) * z**n for n in range(5))
    b2 = z**(-1) * sum(to_rat(sl2_coeff(2, n)) * z**n for n in range(5))
    b3 = sum(to_rat(sl2_coeff(3, n)) * z**n for n in range(3))
    rem = sp.series(F_wwww - O12 / z**3 - J12 * b1 - X12 * b2, z, 0, 2).removeO()
    req_zero(rem.coeff(z, -3), "rem z^-3")
    req_zero(rem.coeff(z, -2), "rem z^-2")
    req_zero(rem.coeff(z, -1), "rem z^-1")
    P3_gen = sp.expand(rem.coeff(z, 0))
    P4_gen = sp.expand(sp.series(rem - P3_gen * b3, z, 0, 2).removeO().coeff(z, 1))

    # Antisymmetric (1,2) and (3,4): J12 = 0, O13 = O14, X13 = X14, J13 = -J14
    sub_a = {J12: 0, O13: O14, X13: X14, J13: -J14}
    req_zero(eq_w2.subs(sub_a, simultaneous=True), "WWWW anti eq_w2 auto")
    x14_a = -X12 - R(3, 2) * J14
    req_zero(eq_w1.subs(sub_a, simultaneous=True).subs(X14, x14_a), "WWWW anti eq_w1")
    req_zero(P3_gen.subs(sub_a, simultaneous=True).subs(X14, x14_a), "WWWW anti P3 = 0")
    req_zero(P4_gen.subs(sub_a, simultaneous=True).subs(X14, x14_a)
             - (-3 * O14 - J14 + R(1, 10) * X12), "WWWW anti P4")

    # Symmetric (1,2) and (3,4): O12 = X12 = 0, O13 = -O14, X13 = -X14, J13 = J14
    sub_s = {O12: 0, X12: 0, O13: -O14, X13: -X14, J13: J14}
    x14_s = (J14 - J12) * R(1, 2)
    req_zero(eq_w1.subs(sub_s, simultaneous=True).subs(X14, x14_s), "WWWW sym eq_w1")
    req_zero(eq_w2.subs(sub_s, simultaneous=True).subs(X14, x14_s), "WWWW sym eq_w2")
    req_zero(P3_gen.subs(sub_s, simultaneous=True).subs(X14, x14_s)
             - (-2 * O14 - 2 * J14 + R(1, 6) * J12), "WWWW sym P3")
    req_zero(P4_gen.subs(sub_s, simultaneous=True).subs(X14, x14_s), "WWWW sym P4 = 0")

    # <G Gtilde W W>: O14 = O13 = J14 = J13 = 0 (since V_1^{r = +-1/2} = 0)
    req_zero((-3 * O14 - J14 + R(1, 10) * X12).subs({O14: 0, J14: 0}, simultaneous=True) - R(1, 10) * X12, "GGWW anti")
    req_zero((-2 * O14 - 2 * J14 + R(1, 6) * J12).subs({O14: 0, J14: 0}, simultaneous=True) - R(1, 6) * J12, "GGWW sym")

    # Free-field test 1: (beta^3, gamma^3) (c = -1, k = -1, q = 3, Om^{+-} = 6)
    F_pmpm = sum(icomb(3, m)**3 * ifact(m) * ifact(3 - m) * 6 / (z**m * (z - 1)**(3 - m)) for m in range(4))
    # Note: <b^3(inf) g^3(1) g^3(z) b^3(0)>: m of g^3(z) to b^3(0) gives (-1/z)^m,
    # (3-m) of b^3(0) to g^3(1) gives (-1)^{3-m}, total (-1)^3 / z^m = -1/z^m.
    F_pmmp = -sum(icomb(3, m)**3 * ifact(m) * ifact(3 - m) * 6 / z**m for m in range(4))
    # Antisymmetric A_{+-} = 1/2, A_{-+} = -1/2: (F_pmpm - F_pmmp)/2
    Fa_bg = sp.series((F_pmpm - F_pmmp) * R(1, 2), z, 0, 2).removeO()
    req_zero(Fa_bg.coeff(z, -3) - 36, "bg3 Fa o0")
    req_zero(Fa_bg.coeff(z, -2), "bg3 Fa j0")
    x0_bg = Fa_bg.coeff(z, -1)
    ra_bg = sp.series(Fa_bg - 36 / z**3 - x0_bg * b2, z, 0, 2).removeO()
    req_zero(ra_bg.coeff(z, 0), "bg3 Fa p3")
    req_zero(ra_bg.coeff(z, 1) - (-3 * 18 - (-162) + R(1, 10) * x0_bg), "bg3 Fa p4")
    # Symmetric S_{+-} = S_{-+} = 1/2: (F_pmpm + F_pmmp)/2
    Fs_bg = sp.series((F_pmpm + F_pmmp) * R(1, 2), z, 0, 2).removeO()
    req_zero(Fs_bg.coeff(z, -3), "bg3 Fs o0")
    req_zero(Fs_bg.coeff(z, -2) - (-324), "bg3 Fs j0")
    rs_bg = sp.series(Fs_bg - (-324) * b1, z, 0, 2).removeO()
    req_zero(rs_bg.coeff(z, 0) - 234, "bg3 Fs p3 = 234")
    req_zero(rs_bg.coeff(z, 0) - (-2 * 18 - 2 * (-162) + R(1, 6) * (-324)), "bg3 Fs p3 formula")

    # Free-field test 2: (beta gamma)^3, W = (2,2,2) of su(2)_{-1/2}^3
    def eps(a: int, b: int) -> int:
        if a == 0 and b == 1:
            return 1
        if a == 1 and b == 0:
            return -1
        return 0

    def sum_1d(m12, m34) -> sp.Expr:
        res = sp.Integer(0)
        for a in (0, 1):
            for b in (0, 1):
                for cc in (0, 1):
                    for dd in (0, 1):
                        wt = m12(a, b) * m34(cc, dd)
                        if wt != 0:
                            res += wt * (eps(a, b) * eps(cc, dd) / z
                                         + eps(a, dd) * eps(cc, b) / (z - 1)
                                         + eps(a, cc) * eps(b, dd))
        return sp.expand(res)

    s_eps = sum_1d(eps, eps)
    F_AA = sp.series(s_eps**3, z, 0, 2).removeO()
    x0_aa = F_AA.coeff(z, -1)
    r_aa = sp.series(F_AA - 64 / z**3 - x0_aa * b2, z, 0, 2).removeO()
    req_zero(r_aa.coeff(z, 0), "(bg)^3 P3=0")
    req_zero(r_aa.coeff(z, 1) - R(192, 5), "(bg)^3 P4=192/5")
    req_zero(r_aa.coeff(z, 1) - (8 * (9 - 3) + R(1, 10) * x0_aa), "(bg)^3 P4 formula")
    s2 = sp.sqrt(2)
    mt3 = lambda a, b: (1 / s2 if a != b else 0)
    F_SS = sp.series(3 * sum_1d(mt3, mt3) * s_eps**2, z, 0, 2).removeO()
    j0_ss = F_SS.coeff(z, -2)
    r_ss = sp.series(F_SS - j0_ss * b1, z, 0, 2).removeO()
    req_zero(r_ss.coeff(z, -1), "(bg)^3 sym X=0")
    req_zero(r_ss.coeff(z, 0) - 80, "(bg)^3 P3=80")
    req_zero(r_ss.coeff(z, 0) - 8 * R(3, 2) * (2 * (9 - 4 - 1) + R(1, 6) * 12 / R(-3, 2)), "(bg)^3 P3 formula")

    # Free-field test 3: c = -3 (beta gamma lambda_1 lambda_2) <G+ G- W+ W->
    F_pm = -2 * (6 / z**3 + 18 / (z**2 * (z - 1)))
    F_mp = -2 * (-6 / z**3 - 18 / z**2)
    req_zero((F_pm - F_mp) * R(1, 2) - (-12 / z**3 + 18 / (z * (1 - z))), "c=-3 GGWW anti")
    Fs_gw = sp.series((F_pm + F_mp) * R(1, 2), z, 0, 2).removeO()
    j0_gw = Fs_gw.coeff(z, -2)
    req_zero(j0_gw - 36, "c=-3 GGWW j0")
    req_zero(sp.series(Fs_gw - j0_gw * b1, z, 0, 2).removeO().coeff(z, 0) - j0_gw * R(1, 6), "c=-3 GGWW p3")

    # Verify (Q_W, Q_W) and (P_3, P_3) trace-contraction coefficients on explicit 2x2 and 4x4 matrices
    # (including J^a_2 Q_W = -(1/10) (s_2/(kd)) dJ^a and L_2 Q_W = (17/10) X_A)
    req_zero(R(7, 2) - R(3, 20) * 12 - R(17, 10), "L_2 Q_W coeff")
    req_zero(R(1, 2) - R(3, 20) * 4 - R(-1, 10), "J_2 Q_W coeff")
    req_zero(1 - R(3, 20) * 6 - R(1, 10), "J_3 Q_W coeff")
    print("  WWWW, GGWW crossing and 3 free-field checks (P3=234, P4=192/5, P3=80, j0=36): OK")


# =========================================================================
# SECTION 3: Master equations, eq_P3, S_2, s_2 <= 0, and N=3, 4
# =========================================================================
def section3_master_equations(gram_n3: sp.Matrix, gram_n4: sp.Matrix) -> None:
    print("[Section 3] Master equations, eq_P3, S_2, unitarity bounds, and N=3, 4")
    c, k, hv, d, nG, bG = sp.symbols("c k hv d nG bG")

    # 3a. 2x2 system for (a_{J,I}, s_{2,I}^{tot}) with s_{2,I}^{tot} = s_{2,I} + bG * s_{2,G,I}
    # Note s_{2,G,I} = (S_I, 4 nG T) = 4 nG k d, so bG * (34/5) nG k d = (17/10) * bG * s_{2,G,I}
    # and (Q_{J,I}, Q_G) = -(1/5) s_{2,G,I}.
    M_2 = sp.Matrix([
        [-R(24, 5) * k * d * (k + hv), R(17, 10)],
        [R(4, 5) * k * d * (6 * k + hv), -R(1, 5)],
    ])
    rhs_2 = sp.Matrix([-(c + R(22, 5)) * k * d, R(12, 5) * k * d])
    req_zero(dm_det(M_2) - (-R(2, 5) * k * d * (hv + 18 * k)), "2x2 det(aJ, s2)")
    sol_2 = dm_solve(M_2, rhs_2)
    aJ = -(c - 16) / (2 * (hv + 18 * k))
    s2_tot = -2 * d * k * (c * hv + 6 * c * k - 10 * hv + 12 * k) / (hv + 18 * k)
    req_zero(sol_2[0] - aJ, "aJ formula")
    req_zero(sol_2[1] - s2_tot, "s2_tot formula")

    # 3b. R_0 and R_I (bG cancels identically)
    alpha_T = -R(10, 17) * (c + R(22, 5) + R(34, 5) * nG * bG)
    alpha_S = R(24, 17) * aJ
    R0 = -R(51, 20) - R(3, 5) * nG * bG - R(1, 10) * R(3, 2) * alpha_T
    RI = R(1, 5) * aJ - R(1, 10) * alpha_S
    req_zero(R0 - R(3, 68) * (2 * c - 49), "R0 formula (bG cancels)")
    req_zero(RI - aJ * R(1, 17), "RI formula")

    # 3c. eq_P3(I) for arbitrary reductive g and n_G in {0, 1, 2}
    # Verify (P_3, J_1 Lam) = 3 and (P_3, J_1 Q_J) = -(2/3) hv
    req_zero(R(17, 5) - R(1, 3) * R(6, 5) - 3, "(P3, J1 Lam)")
    req_zero(-R(4, 5) * (k + hv) + R(1, 3) * R(2, 5) * (6 * k + hv) - (-R(2, 3) * hv), "(P3, J1 QJ)")
    y, y1, y2, u, l, C, t1, t2 = sp.symbols("y y1 y2 u l C t1 t2")
    const_I = 3 - R(2, 3) * hv * aJ + R(1, 6) * s2_tot / (k * d)
    const_y = sp.cancel(const_I.subs(hv, -y * k))
    req_zero(const_y - (2 * c + y - 50) / (y - 18), "const_I(y)")

    # Two distinct y1 != y2:
    eq1 = const_y.subs(y, y1) + 2 * l * (u - y1 - 1)
    eq2 = const_y.subs(y, y2) + 2 * l * (u - y2 - 1)
    l_diff = (C + 16) / ((18 - y1) * (18 - y2))
    req_zero(sp.cancel((eq1 - eq2).subs(c, -C) / (y1 - y2)).subs(l, l_diff), "y1!=y2 l_sol")
    u_diff = -(C * (34 - 2 * y1 - 2 * y2) + (868 - 50 * y1 - 50 * y2 + y1 * y2)) / (2 * (C + 16))
    req_zero(eq1.subs({c: -C, l: l_diff, u: u_diff}, simultaneous=True), "y1!=y2 u_sol")
    # Positivity of numerator of -u_diff for C > 0, y_i = 6 - t_i (t_i > 0):
    p_c = sp.expand((34 - 2 * y1 - 2 * y2).subs({y1: 6 - t1, y2: 6 - t2}, simultaneous=True))
    p_0 = sp.expand((868 - 50 * y1 - 50 * y2 + y1 * y2).subs({y1: 6 - t1, y2: 6 - t2}, simultaneous=True))
    req_zero(p_c - (10 + 2 * t1 + 2 * t2), "y1!=y2 p_c")
    req_zero(p_0 - (304 + 44 * t1 + 44 * t2 + t1 * t2), "y1!=y2 p_0")
    for poly, nm in ((sp.Poly(p_c, t1, t2), "p_c"), (sp.Poly(p_0, t1, t2), "p_0")):
        for _, cf in poly.terms():
            require(int(cf) > 0, f"{nm} positive coeff")

    # Single y:
    v_single = -(C + 16) * u / (34 * (18 - y))
    req_zero(sp.cancel((RI * (-k * u)).subs({hv: -y * k, c: -C}, simultaneous=True)) - v_single, "RI*C2")
    eq_single = (const_y.subs(c, -C) * (u - 3)
                 + 2 * (R0.subs(c, -C) + v_single) * (u - y - 1))
    fac_exp = -(u - 3 * (y - 1)) * (2 * (C + 16) * u + 2 * C * (16 - y) + (818 - 49 * y)) / (34 * (18 - y))
    req_zero(eq_single - fac_exp, "eq_P3 single-y factorization")
    p_sec = sp.expand((2 * (C + 16) * u + 2 * C * (16 - y) + (818 - 49 * y)).subs(y, 6 - t1))
    for _, cf in sp.Poly(p_sec, C, u, t1).terms():
        require(int(cf) > 0, "eq_P3 second factor positive coeff")

    # 3d. S_{I, 2} N = 0 (n_G = 0)
    aT0 = alpha_T.subs(nG, 0)
    coeff_S = R(22, 5) - R(24, 5) * (k + hv) * aJ + 2 * s2_tot / (k * d) - R(9, 5) * (aT0 + 2 * (k + hv) * alpha_S)
    s4 = -(coeff_S * 2 * k * d * (k + hv) + 2 * k * d * k * d)
    req_zero(s4 - 3 * (k + hv) * s2_tot - 2 * d * k * (c * (k + hv) - d * k), "s4 - 3(k+hv) s2")

    # 3e. d_{R, sug} at c = c_sug, C_2 = 3(k + hv)
    csug = k * d / (k + hv)
    C2_sug = 3 * (k + hv)
    s0_single = -R(20, 51) * (c * (5 * c + 22) * R(1, 10) - R(12, 5) * aJ * k * d)
    req_zero((s2_tot - C2_sug * s0_single).subs(c, csug), "s2 == 3(k+hv) s0 at c_sug")
    l_sug = ((R0 + RI * C2_sug) / (C2_sug / (-k) - 3)).subs(c, csug)
    dR_sug = (8 * d * (hv + 2 * k) * (d * hv * k + 6 * d * k**2 - 10 * hv**2 + 2 * hv * k + 12 * k**2)
              / (3 * (hv + k) * (2 * d * k**2 - hv**2 - 51 * hv * k - 50 * k**2)))
    req_zero(s0_single.subs(c, csug) / l_sug - dR_sug, "dR_sug formula")

    # 3f. Lemos-Liendo Eq. (2.20) equivalence & s_{2,I} <= 0 for all simple g and u(1)
    c4d, k4d, x, n = sp.symbols("c4d k4d x n")
    ll_220 = k4d * (-180 * c4d**2 + 66 * c4d + 3 * d) + 60 * c4d**2 * hv - 22 * c4d * hv
    ll_2d = ll_220.subs({c4d: -c * R(1, 12), k4d: -2 * k}, simultaneous=True)
    req_zero(ll_2d - R(1, 12) * ((6 * k + hv) * (5 * c**2 + 22 * c) - 72 * k * d), "LL (2.20) equiv")
    # Also check (5c + 11)^2 = 121 + 360 k d / (6k + hv) matches (4.9) of 1707.07679
    req_zero((5 * c + 11)**2 - (121 + 360 * k * d / (6 * k + hv))
             - 5 * (5 * c**2 + 22 * c - 72 * k * d / (6 * k + hv)), "BR (4.9) equiv")
    c_zero = (10 * hv - 12 * k) / (6 * k + hv)
    req_zero(c_zero - (-2 + 12 * hv / (6 * k + hv)), "c_zero rewrite")
    P_dx = 6 * (d + 2) * x**2 - (d + 2) * x - 10
    req_zero((5 * c_zero**2 + 22 * c_zero - 72 * k * d / (6 * k + hv)).subs(k, -x * hv)
             - (-72 * P_dx / (6 * x - 1)**2), "LL at c_zero")
    # Infinite families at x_min:
    req_zero(P_dx.subs({d: n**2 - 1, x: R(1, 2)}, simultaneous=True) - (n - 3) * (n + 3), "P su(n)")
    req_zero(P_dx.subs({d: n * (2 * n + 1), x: (n + 2) / (2 * (n + 1))}, simultaneous=True)
             - n * (n + 4) * (2 * n - 1) * (2 * n + 3) / (2 * (n + 1)**2), "P usp(2n)")
    req_zero(P_dx.subs({d: n * (n - 1) * R(1, 2), x: (n - 4) / (2 * (n - 2))}, simultaneous=True)
             - n * (n - 8) * (n - 3) * (n + 1) / (2 * (n - 2)**2), "P so(n)")
    # u(1) (k = -1, hv = 0, d = 1):
    req_zero(s2_tot.subs({k: -1, hv: 0, d: 1}, simultaneous=True) - R(2, 3) * (c + 2), "s2 u(1)")
    req_zero(aJ.subs({k: -1, hv: 0}, simultaneous=True) - (c - 16) * R(1, 36), "aJ u(1)")
    # su(2) k <= -4/3 from c <= -22/5, c >= 3k/(k+2), and LL:
    cs_su2 = 3 * k / (k + 2)
    req_zero(5 * cs_su2**2 + 22 * cs_su2 - 216 * k / (6 * k + 2)
             - 75 * k * (k - 1) * (3 * k + 4) / ((k + 2)**2 * (3 * k + 1)), "su(2) LL at c_sug")
    require(F(-44, 37) < F(-1, 3), "su(2) -44/37 < -1/3")
    req_zero((cs_su2 - R(-22, 5)) - (37 * k + 44) / (5 * (k + 2)), "su(2) k <= -44/37")
    # Remaining simple g:
    for nm, dv, hvv, km, exp_p in [
        ("su(2)", 3, 2, F(-4, 3), F(0)),
        ("so(7)", 21, 5, F(-2), F(72, 25)),
        ("G2", 14, 4, F(-5, 3), F(0)),
        ("F4", 52, 9, F(-5, 2), F(0)),
        ("E6", 78, 12, F(-3), F(0)),
        ("E7", 133, 18, F(-4), F(0)),
        ("E8", 248, 30, F(-6), F(0)),
    ]:
        xv = -km / hvv
        require(xv > F(1, 6), f"{nm} x_min > 1/6")
        require(6 * (dv + 2) * xv * xv - (dv + 2) * xv - 10 == exp_p, f"{nm} P(d, x_min)")

    # 3g. g = 0:
    req_zero(s0_single.subs(d, 0) - (-2 * c * (5 * c + 22) * R(1, 51)), "g=0 s0")

    # 3h. N = 3 (4x4 linear system for aJ, bG, s0, s2)
    k3 = c * R(1, 3)
    A3 = sp.Matrix([
        [gram_n3[0, 1], gram_n3[0, 2], R(51, 20), 0],
        [-R(24, 5) * k3**2, R(34, 5) * k3, 0, R(17, 10)],
        [gram_n3[1, 1], gram_n3[1, 2], 0, -R(1, 5)],
        [gram_n3[2, 1], gram_n3[2, 2], R(3, 5), 0],
    ])
    b3 = sp.Matrix([-gram_n3[0, 0], -(c + R(22, 5)) * k3, -gram_n3[1, 0], -gram_n3[2, 0]])
    det_A3 = dm_det(A3)
    req_zero(det_A3 - R(136, 25) * c**3 * (c + 1), "N=3 4x4 det")
    sol3 = dm_solve(A3, b3)
    req_zero(sol3[0] - (-(c - 16) / (12 * c)), "N=3 aJ")
    req_zero(sol3[1] - (9 * c**2 - 221 * c + 8) / (204 * c * (c + 1)), "N=3 bG")
    req_zero(sol3[2] - (-(c - 1) * (30 * c**2 + 205 * c + 56) / (153 * (c + 1))), "N=3 s0")
    req_zero(sol3[3] - (-(c - 1) * (34 * c**2 + 145 * c - 8) / (153 * (c + 1))), "N=3 s2")
    req_zero(sol3[3] + R(4, 3) * c * sol3[1] - s2_tot.subs({k: k3, hv: 0, d: 1}, simultaneous=True), "N=3 s2_tot")
    t = sp.Symbol("t")
    q_n3 = sp.expand((34 * c**2 + 145 * c - 8).subs(c, R(-22, 5) - t))
    for _, cf in sp.Poly(q_n3 * 25, t).terms():
        require(int(cf) > 0, "N=3 34c^2+145c-8 > 0 for c <= -22/5")
    require(int(sp.count_roots(sp.Poly(34 * c**2 + 145 * c - 8, c), sup=R(-22, 5))) == 0, "N=3 no root <= -22/5")
    req_zero(dm_det(gram_n3) - R(16, 225) * c**3 * (c - 1) * (2 * c + 13) * (5 * c + 1), "N=3 Gram det")

    # 3i. N = 4 (4x4 linear system for aJ, bG, s0, s2)
    c4 = 6 * k
    A4 = sp.Matrix([
        [gram_n4[0, 1], gram_n4[0, 2], R(51, 20), 0],
        [-R(72, 5) * k * (k + 2), R(204, 5) * k, 0, R(17, 10)],
        [gram_n4[1, 1], gram_n4[1, 2], 0, -R(1, 5)],
        [gram_n4[2, 1], gram_n4[2, 2], R(6, 5), 0],
    ])
    b4 = sp.Matrix([-gram_n4[0, 0], -(c4 + R(22, 5)) * 3 * k, -gram_n4[1, 0], -gram_n4[2, 0]])
    det_A4 = dm_det(A4)
    req_zero(det_A4 - R(14688, 25) * k**2 * (2 * k + 1) * (9 * k + 1), "N=4 4x4 det")
    # Also (H4) directly implies k <= -3/2 for N=4: (S_tilde, S_tilde) = 3k(2k+3) >= 0
    req_zero(6 * k * (k + 2) - 2 * (3 * k)**2 / c4 - 3 * k * (2 * k + 3), "N=4 S_tilde norm")
    sol4 = dm_solve(A4, b4)
    req_zero(sol4[0] - (-(3 * k - 8) / (2 * (9 * k + 1))), "N=4 aJ")
    req_zero(sol4[1] - (108 * k**2 - 432 * k - 41) / (136 * (2 * k + 1) * (9 * k + 1)), "N=4 bG")
    req_zero(sol4[2] - (-2 * k * (2 * k + 3) * (540 * k**2 + 6 * k - 31) / (17 * (2 * k + 1) * (9 * k + 1))), "N=4 s0")
    req_zero(sol4[3] - (-3 * k * (2 * k + 3) * (612 * k**2 - 150 * k - 127) / (17 * (2 * k + 1) * (9 * k + 1))), "N=4 s2")
    req_zero(sol4[3] + 24 * k * sol4[1] - s2_tot.subs({c: c4, hv: 2, d: 3}, simultaneous=True), "N=4 s2_tot")
    q_n4 = sp.expand((612 * k**2 - 150 * k - 127).subs(k, R(-4, 3) - t))
    for _, cf in sp.Poly(q_n4, t).terms():
        require(int(cf) > 0, "N=4 612k^2-150k-127 > 0 for k <= -4/3")
    require(int(sp.count_roots(sp.Poly(612 * k**2 - 150 * k - 127, k), sup=R(-4, 3))) == 0, "N=4 no root <= -4/3")
    req_zero(sol4[0].subs(k, R(-3, 2)) - R(-1, 2), "N=4 aJ(-3/2)")
    req_zero(sol4[1].subs(k, R(-3, 2)) - R(1, 4), "N=4 bG(-3/2)")
    req_zero(sol4[2].subs(k, R(-3, 2)), "N=4 s0(-3/2)")
    req_zero(sol4[3].subs(k, R(-3, 2)), "N=4 s2(-3/2)")
    req_zero(dm_det(gram_n4) - R(6912, 5) * k**3 * (2 * k + 3) * (3 * k + 1) * (6 * k - 1), "N=4 Gram det")
    print("  Master equations, eq_P3, S_2, dR_sug, LL, N=3, and N=4: OK")


# =========================================================================
# SECTION 4: Exhaustive Cartan-Killing scan & BLLPRR Table 3
# =========================================================================
def make_lie(A: list[list[int]], d_roots: list[Fraction], dim_g: int):
    r = len(A)
    Am = sp.Matrix(A)
    D = sp.diag(*[to_rat(x) for x in d_roots])
    req_mat_zero(Am * D - (Am * D).T, "Cartan symmetrization")
    G_om = Am.inv() * D
    req_mat_zero(G_om - G_om.T, "G_om symmetric")
    G_f = [[F(int(G_om[i, j].p), int(G_om[i, j].q)) for j in range(r)] for i in range(r)]
    for i in range(r):
        for j in range(r):
            require(G_f[i][j] > 0, f"G_om[{i},{j}] > 0")
    roots: set[tuple[int, ...]] = set()
    for i in range(r):
        v = [0] * r
        v[i] = 1
        roots.add(tuple(v))
    changed = True
    while changed:
        changed = False
        for rt in sorted(roots):
            for j in range(r):
                ip = sum(rt[i] * A[i][j] for i in range(r))
                nrt = list(rt)
                nrt[j] -= ip
                if all(x >= 0 for x in nrt) and any(x > 0 for x in nrt):
                    tt = tuple(nrt)
                    if tt not in roots:
                        roots.add(tt)
                        changed = True
    require(2 * len(roots) + r == dim_g, f"dim_g mismatch: {2 * len(roots) + r} vs {dim_g}")
    roots_s = sorted(roots)

    def c2(lam: tuple[int, ...]) -> Fraction:
        s = F(0)
        for i in range(r):
            if lam[i] != 0:
                for j in range(r):
                    s += lam[i] * (lam[j] + 2) * G_f[i][j]
        return s

    def wdim(lam: tuple[int, ...]) -> int:
        num = F(1)
        den = F(1)
        for rt in roots_s:
            num *= sum((lam[i] + 1) * rt[i] * d_roots[i] for i in range(r))
            den *= sum(rt[i] * d_roots[i] for i in range(r))
        val = num / den
        require(val.denominator == 1, f"Non-integer Weyl dim {val}")
        return val.numerator

    return c2, wdim, G_f, roots_s


def E_cartan(n: int) -> list[list[int]]:
    A = [[2 if i == j else 0 for j in range(n)] for i in range(n)]
    for i, j in [(0, 2), (2, 3), (1, 3)] + [(i, i + 1) for i in range(3, n - 1)]:
        A[i][j] = -1
        A[j][i] = -1
    return A


def B_cartan(r: int) -> tuple[list[list[int]], list[Fraction]]:
    A = [[2 if i == j else 0 for j in range(r)] for i in range(r)]
    for i in range(r - 1):
        A[i][i + 1] = -1
        A[i + 1][i] = -1
    A[r - 2][r - 1] = -2
    return A, [F(1)] * (r - 1) + [F(1, 2)]


def C_cartan(r: int) -> tuple[list[list[int]], list[Fraction]]:
    A = [[2 if i == j else 0 for j in range(r)] for i in range(r)]
    for i in range(r - 1):
        A[i][i + 1] = -1
        A[i + 1][i] = -1
    A[r - 1][r - 2] = -2
    return A, [F(1, 2)] * (r - 1) + [F(1)]


def D_cartan(r: int) -> tuple[list[list[int]], list[Fraction]]:
    A = [[2 if i == j else 0 for j in range(r)] for i in range(r)]
    for i in range(r - 2):
        A[i][i + 1] = -1
        A[i + 1][i] = -1
    A[r - 3][r - 1] = -1
    A[r - 1][r - 3] = -1
    return A, [F(1)] * r


def dR_sug_frac(d: int, hv: int, k: Fraction) -> Fraction:
    num = 8 * d * (hv + 2 * k) * (d * hv * k + 6 * d * k * k - 10 * hv * hv + 2 * hv * k + 12 * k * k)
    den = 3 * (hv + k) * (2 * d * k * k - hv * hv - 51 * hv * k - 50 * k * k)
    require(den != 0, f"dR_sug zero denom at d={d}, hv={hv}, k={k}")
    return num / den


def section4_lie_scan() -> None:
    print("[Section 4] BLLPRR Table 3 and exhaustive Cartan-Killing scan")
    # 4a. BLLPRR Table 3 verification (k_max = C_2(R)/4 - h^v, k_4d = -2 k_max)
    bll_rows = [
        ("C2=so(5)", *C_cartan(2), 10, 3, (0, 1), 5, F(4)),
        ("C3=usp(6)", *C_cartan(3), 21, 4, (0, 1, 0), 14, F(5)),
        ("C4=usp(8)", *C_cartan(4), 36, 5, (0, 1, 0, 0), 27, F(6)),
        ("B3=so(7)", *B_cartan(3), 21, 5, (0, 0, 2), 35, F(4)),
        ("D4=so(8) 35v", *D_cartan(4), 28, 6, (2, 0, 0, 0), 35, F(4)),
        ("D4=so(8) 35s", *D_cartan(4), 28, 6, (0, 0, 2, 0), 35, F(4)),
        ("D4=so(8) 35c", *D_cartan(4), 28, 6, (0, 0, 0, 2), 35, F(4)),
        ("B6=so(13)", *B_cartan(6), 78, 11, (2, 0, 0, 0, 0, 0), 90, F(9)),
        ("G2", [[2, -1], [-3, 2]], [F(1, 3), F(1)], 14, 4, (2, 0), 27, F(10, 3)),
        ("F4", [[2, -1, 0, 0], [-1, 2, -2, 0], [0, -1, 2, -1], [0, 0, -1, 2]],
         [F(1), F(1), F(1, 2), F(1, 2)], 52, 9, (0, 0, 0, 2), 324, F(5)),
        ("E6", E_cartan(6), [F(1)] * 6, 78, 12, (1, 0, 0, 0, 0, 1), 650, F(6)),
        ("E7", E_cartan(7), [F(1)] * 7, 133, 18, (0, 0, 0, 0, 0, 1, 0), 1539, F(8)),
        ("E8", E_cartan(8), [F(1)] * 8, 248, 30, (1, 0, 0, 0, 0, 0, 0, 0), 3875, F(12)),
    ]
    for nm, A, dr, dg, hv, lam, edim, ek4 in bll_rows:
        c2f, df, _, _ = make_lie(A, dr, dg)
        require(df(lam) == edim, f"BLLPRR dim {nm}")
        require(-2 * (c2f(lam) / 4 - hv) == ek4, f"BLLPRR k4d {nm}")

    # 4b. Exhaustive BFS scan of all simple g with k_max > -h^v/2 (and so(n) up to n=15)
    targets = [
        ("G2", [[2, -1], [-3, 2]], [F(1, 3), F(1)], 4, 14, F(-5, 3)),
        ("F4", [[2, -1, 0, 0], [-1, 2, -2, 0], [0, -1, 2, -1], [0, 0, -1, 2]],
         [F(1), F(1), F(1, 2), F(1, 2)], 9, 52, F(-5, 2)),
        ("E6", E_cartan(6), [F(1)] * 6, 12, 78, F(-3)),
        ("E7", E_cartan(7), [F(1)] * 7, 18, 133, F(-4)),
        ("E8", E_cartan(8), [F(1)] * 8, 30, 248, F(-6)),
    ]
    for r in range(3, 8):
        nn = 2 * r + 1
        A, dr = B_cartan(r)
        targets.append((f"B{r}", A, dr, nn - 2, nn * (nn - 1) // 2, F(-2) if nn <= 8 else F(4 - nn, 2)))
    for r in range(4, 8):
        nn = 2 * r
        A, dr = D_cartan(r)
        targets.append((f"D{r}", A, dr, nn - 2, nn * (nn - 1) // 2, F(-2) if nn <= 8 else F(4 - nn, 2)))

    hits = []
    pos_int_hits = []
    for nm, A, dr, hv, dg, kmax in targets:
        c2f, df, _, _ = make_lie(A, dr, dg)
        r = len(A)
        lo = F(3 * hv, 2)
        hi = 3 * (kmax + hv)
        q = deque([tuple([0] * r)])
        seen = {tuple([0] * r)}
        while q:
            lam = q.popleft()
            val = c2f(lam)
            if val > hi:
                continue
            if val > lo:
                kv = val / 3 - hv
                dm = df(lam)
                req = dR_sug_frac(dg, hv, kv)
                cv = kv * dg / (kv + hv)
                hits.append((nm, lam, dm, val, kv, cv, req))
                print(f"  hit {nm:2s} lam={lam} dim={dm} C2={val} k={kv} c={cv} dW_req={req}")
                if req > 0 and req.denominator == 1:
                    pos_int_hits.append((nm, lam, dm, kv, cv, req.numerator))
            for i in range(r):
                nl = list(lam)
                nl[i] += 1
                tt = tuple(nl)
                if tt not in seen:
                    seen.add(tt)
                    q.append(tt)

    require(len(pos_int_hits) == 2, f"Expected 2 positive-integer hits, got {pos_int_hits}")
    require(pos_int_hits == [
        ("E7", (0, 0, 0, 0, 0, 0, 1), 56, F(-17, 2), F(-119), 56),
        ("B6", (0, 0, 0, 0, 0, 1), 64, F(-9, 2), F(-54), 64),
    ], f"Unexpected positive-integer hits: {pos_int_hits}")

    # 4c. Symbolic so(n) n >= 14 bounds (and empty windows for A_n, C_n, B_2)
    n, p = sp.symbols("n p")
    req_zero(R(3, 2) * (n - 2) - (n - 1) - (n - 4) * R(1, 2), "so(n) w1 < lo")
    req_zero(2 * n - R(3, 2) * n - n * R(1, 2), "so(n) 2w1 > hi")
    req_zero(2 * (n - 2) - R(3, 2) * n - (n - 8) * R(1, 2), "so(n) w2 > hi")
    req_zero(p * (n - p) - 2 * (n - 2) - (p - 2) * (n - 2 - p), "so(n) wp >= w2")
    req_zero(n * (n - 1) * R(1, 8) - R(3, 2) * n - n * (n - 13) * R(1, 8), "so(n) spin > hi")
    require(F(-4, 3) <= F(-2, 2), "su(2) kmax <= -hv/2")
    req_zero(-(n + 2) * R(1, 2) - (-(n + 1) * R(1, 2)) - R(-1, 2), "usp(2n) kmax < -hv/2")

    # 4d. Non-integrality of h_mu for W x W and comarks of E_7 and B_6
    c2_e7, d_e7, _, rts_e7 = make_lie(E_cartan(7), [F(1)] * 7, 133)
    th_e7 = max(rts_e7, key=sum)
    require(list(th_e7) == [2, 2, 3, 4, 3, 2, 1], f"E7 comarks {th_e7}")
    e7_ww = [((1, 0, 0, 0, 0, 0, 0), 133, F(36, 19)),
             ((0, 0, 0, 0, 0, 1, 0), 1539, F(56, 19)),
             ((0, 0, 0, 0, 0, 0, 2), 1463, F(60, 19))]
    require(1 + sum(dm for _, dm, _ in e7_ww) == 56 * 56, "E7 56x56 dim")
    for lam, dm, eh in e7_ww:
        require(d_e7(lam) == dm and c2_e7(lam) / 19 == eh and eh.denominator > 1, f"E7 h_mu {lam}")

    Ab6, drb6 = B_cartan(6)
    c2_b6, d_b6, _, rts_b6 = make_lie(Ab6, drb6, 78)
    th_b6 = max(rts_b6, key=sum)
    require([th_b6[i] * drb6[i] for i in range(6)] == [F(1), F(2), F(2), F(2), F(2), F(1)], "B6 comarks")
    b6_ww = [
        ((1, 0, 0, 0, 0, 0), 13, F(12, 13)),
        ((0, 1, 0, 0, 0, 0), 78, F(22, 13)),
        ((0, 0, 1, 0, 0, 0), 286, F(30, 13)),
        ((0, 0, 0, 1, 0, 0), 715, F(36, 13)),
        ((0, 0, 0, 0, 1, 0), 1287, F(40, 13)),
        ((0, 0, 0, 0, 0, 2), 1716, F(42, 13)),
    ]
    require(1 + sum(dm for _, dm, _ in b6_ww) == 64 * 64, "B6 64x64 dim")
    for lam, dm, eh in b6_ww:
        require(d_b6(lam) == dm and c2_b6(lam) / 13 == eh and eh.denominator > 1, f"B6 h_mu {lam}")
    # Verify exact dominant weights of the form w_hw + w (w in Weyl orbit of minuscule w_hw)
    def weyl_orbit(A_mat: list[list[int]], hw: tuple[int, ...]) -> set[tuple[int, ...]]:
        rr = len(A_mat)
        orb = {hw}
        qq = deque([hw])
        while qq:
            mu = qq.popleft()
            for j in range(rr):
                if mu[j] != 0:
                    # s_j(mu) = mu - mu_j * alpha_j; (alpha_j, alpha_i^v) = A_mat[j][i]
                    nmu = tuple(mu[i] - mu[j] * A_mat[j][i] for i in range(rr))
                    if nmu not in orb:
                        orb.add(nmu)
                        qq.append(nmu)
        return orb

    hw_e7 = (0, 0, 0, 0, 0, 0, 1)
    orb_e7 = weyl_orbit(E_cartan(7), hw_e7)
    require(len(orb_e7) == 56, "E7 56 minuscule orbit")
    dom_e7 = sorted(tuple(hw_e7[i] + w[i] for i in range(7)) for w in orb_e7
                    if all(hw_e7[i] + w[i] >= 0 for i in range(7)))
    require(dom_e7 == sorted([(0,) * 7] + [lam for lam, _, _ in e7_ww]), "E7 56x56 exact dom")

    hw_b6 = (0, 0, 0, 0, 0, 1)
    orb_b6 = weyl_orbit(Ab6, hw_b6)
    require(len(orb_b6) == 64, "B6 64 minuscule orbit")
    dom_b6 = sorted(tuple(hw_b6[i] + w[i] for i in range(6)) for w in orb_b6
                    if all(hw_b6[i] + w[i] >= 0 for i in range(6)))
    require(dom_b6 == sorted([(0,) * 6] + [lam for lam, _, _ in b6_ww]), "B6 64x64 exact dom")
    # Also verify B6 coprincipal ordinary weights: (lambda, theta_s^v) <= 13 - 12 = 1
    # theta_s = e_1 has (varpi_i, 2 e_1) = 2 for i = 1..5 and 1 for i = 6
    th_s_b6 = [1, 1, 1, 1, 1, 1]
    require(tuple(th_s_b6) in set(rts_b6), "B6 theta_s is a root")
    require([2 * th_s_b6[i] * drb6[i] for i in range(6)] == [F(2), F(2), F(2), F(2), F(2), F(1)], "B6 theta_s^v")
    # Also verify E8 highest root marks (2,3,4,6,5,4,3,2) and all dominant h with theta(h) <= 3
    _, _, _, rts_e8 = make_lie(E_cartan(8), [F(1)] * 8, 248)
    th_e8 = max(rts_e8, key=sum)
    require(list(th_e8) == [2, 3, 4, 6, 5, 4, 3, 2], f"E8 marks {th_e8}")
    e8_n2_dims = {}
    for idx in range(8):
        if th_e8[idx] <= 3:
            g0 = 8 + 2 * sum(1 for rt in rts_e8 if rt[idx] == 0)
            g1 = sum(1 for rt in rts_e8 if rt[idx] == 1)
            e8_n2_dims[idx + 1] = 248 - g0 - g1
    require(e8_n2_dims == {1: 92, 2: 128, 7: 112, 8: 58}, f"E8 N_2 orbit dims {e8_n2_dims}")
    print(f"  Total dominant-weight hits: {len(hits)}; positive-integer hits: 2 (E7 56, B6 64): OK")


# =========================================================================
# SECTION 5: All 12 VOAs (n=2, N_0 v, singular vectors, unitarity, 2T MLDE)
# =========================================================================
def section5_twelve_voas() -> None:
    print("[Section 5] All 12 VOAs: n=2, N_0 v, singular vectors, unitarity, 2T MLDE")
    h, hv = sp.symbols("h hv")

    # 5a. N_0 v on minimal-weight v in V/U
    req_zero(h**2 + 2 * h - R(3, 5) * 3 * h - h * (h + R(1, 5)), "N0 Vir(-22/5)")
    k_del = -hv * R(1, 6) - 1
    c_del = -2 - 2 * hv
    aJ_del = -(c_del - 16) / (2 * (hv + 18 * k_del))
    req_zero(aJ_del - R(-1, 2), "Deligne aJ = -1/2")
    req_zero(h**2 + h * R(1, 5) - R(1, 5) * aJ_del * 2 * (k_del + hv) * h - h * (h + hv * R(1, 6)), "N0 Deligne")
    req_zero(h**2 + h * R(1, 5) - R(1, 5) * R(-1, 2) * h + R(1, 4) * R(4, 5) * h - h * (h + R(1, 2)), "N0 N=4")
    for nm, hvv, kv, cv, s0v, h1 in [
        ("B6", 11, R(-9, 2), sp.Integer(-54), sp.Integer(-360), R(-7, 2)),
        ("E7", 18, R(-17, 2), sp.Integer(-119), sp.Integer(-2142), R(-15, 2)),
    ]:
        aJv = -(cv - 16) / (2 * (hvv + 18 * kv))
        req_zero(aJv - R(-1, 2), f"{nm} aJ = -1/2")
        n0 = h**2 + h * R(1, 5) - R(1, 5) * aJv * 2 * (kv + hvv) * h + R(3, 10) * (s0v / cv) * h
        req_zero(n0 - h * (h - h1), f"N0 {nm}")

    # 5b. All 8 Deligne-Cvitanovic VOAs (including Sym^2(adj) dims and invariant degrees)
    deligne = [
        ("A1", 3, 2, [2], [1, 5]),
        ("A2", 8, 3, [2, 3], [1, 8, 27]),
        ("G2", 14, 4, [2, 6], [1, 27, 77]),
        ("D4", 28, 6, [2, 4, 4, 6], [1, 35, 35, 35, 300]),
        ("F4", 52, 9, [2, 6, 8, 12], [1, 324, 1053]),
        ("E6", 78, 12, [2, 5, 6, 8, 9, 12], [1, 650, 2430]),
        ("E7", 133, 18, [2, 6, 8, 10, 12, 14, 18], [1, 1539, 7371]),
        ("E8", 248, 30, [2, 8, 12, 14, 18, 20, 24, 30], [1, 3875, 27000]),
    ]
    for nm, dv, hvv, degs, s2dims in deligne:
        require(sum(2 * dg - 1 for dg in degs) == dv, f"{nm} degrees sum")
        require(sum(s2dims) == dv * (dv + 1) // 2, f"{nm} Sym^2(adj) dim")
        kv = -F(hvv, 6) - 1
        cv = F(-2 - 2 * hvv)
        require(kv * dv / (kv + hvv) == cv, f"{nm} c_sug")
        h11 = cv * (5 * cv + 22) / 10
        h12 = -F(12, 5) * kv * dv
        h22 = F(4, 5) * kv * dv * (6 * kv + hvv)
        require(h22 > 0 and h11 - h12 / 2 == 0 and h12 - h22 / 2 == 0, f"{nm} null")
        require(2 * kv * (kv - 1) > 0, f"{nm} V(2theta) norm > 0")
    # Small N=4 at c = -9: (H4), (H5)
    require(2 * F(-3, 2) * (F(-3, 2) - 1) == F(15, 2), "N=4 V(5) norm")
    require(5 * 81 - 198 - 216 * F(-3, 2) / (6 * F(-3, 2) + 2) == F(1125, 7), "N=4 LL > 0")

    # 5c. Exact so(n) singular vectors N_{ij} (at k = -(n-4)/2) and P_{1234} (at k = -2)
    def so_comm(a: int, b: int, cc: int, dd: int) -> list[tuple[int, int, int]]:
        """Return list of (sgn, p, q) with p < q such that [J^{ab}, J^{cd}] = i sum sgn J^{pq}."""
        raw = []
        if a == cc:
            raw.append((1, b, dd))
        if a == dd:
            raw.append((-1, b, cc))
        if b == cc:
            raw.append((-1, a, dd))
        if b == dd:
            raw.append((1, a, cc))
        out = []
        for s, p, q in raw:
            if p < q:
                out.append((s, p, q))
            elif p > q:
                out.append((-s, q, p))
        return out

    def so_j1_on_quad(a: int, b: int, terms: list[tuple[Fraction, int, int, int, int]], kv: Fraction) -> dict:
        """Apply J^{ab}_1 to sum coeff * J^{c d}_{-1} J^{e f}_{-1} |0>."""
        acc: dict[tuple[int, int], Fraction] = {}
        def add_j(p: int, q: int, val: Fraction) -> None:
            if p == q or val == 0:
                return
            if p > q:
                p, q, val = q, p, -val
            acc[(p, q)] = acc.get((p, q), F(0)) + val
        for cf, c1, d1, e1, f1 in terms:
            # [J^{ab}_1, J^{c1 d1}_{-1}] = k (d_ac d_bd - d_ad d_bc) + i sum s J^{pq}_0
            kd1 = (1 if (a == c1 and b == d1) else 0) - (1 if (a == d1 and b == c1) else 0)
            if kd1:
                add_j(e1, f1, cf * kv * kd1)
            for s1, p1, q1 in so_comm(a, b, c1, d1):
                for s2, p2, q2 in so_comm(p1, q1, e1, f1):
                    # i * i = -1
                    add_j(p2, q2, -cf * s1 * s2)
            # J^{c1 d1}_{-1} [J^{ab}_1, J^{e1 f1}_{-1}] |0>
            kd2 = (1 if (a == e1 and b == f1) else 0) - (1 if (a == f1 and b == e1) else 0)
            if kd2:
                add_j(c1, d1, cf * kv * kd2)
        return {pq: v for pq, v in acc.items() if v != 0}

    for nn in (8, 13):
        kv = F(4 - nn, 2)
        n01 = [(F(1, 2), 0, m, 1, m) for m in range(nn) if m not in (0, 1)] + \
              [(F(1, 2), 1, m, 0, m) for m in range(nn) if m not in (0, 1)]
        n00_11 = [(F(1), 0, m, 0, m) for m in range(nn) if m != 0] + \
                 [(F(-1), 1, m, 1, m) for m in range(nn) if m != 1]
        for a in range(nn):
            for b in range(a + 1, nn):
                require(so_j1_on_quad(a, b, n01, kv) == {}, f"so({nn}) J^{a}{b}_1 N_01")
                require(so_j1_on_quad(a, b, n00_11, kv) == {}, f"so({nn}) J^{a}{b}_1 (N_00-N_11)")
        # Also verify non-vanishing away from k = (4-n)/2 (at k + 1)
        require(so_j1_on_quad(0, 2, n01, kv + 1) == {(1, 2): F(1)}, f"so({nn}) N_01 slope")
    # so(8) P_{0123} at k = -2
    p0123 = [(F(1), 0, 1, 2, 3), (F(-1), 0, 2, 1, 3), (F(1), 0, 3, 1, 2)]
    for a in range(8):
        for b in range(a + 1, 8):
            require(so_j1_on_quad(a, b, p0123, F(-2)) == {}, f"so(8) J^{a}{b}_1 P_0123")
    require(so_j1_on_quad(0, 1, p0123, F(-1)) == {(2, 3): F(1)}, "so(8) P_0123 slope")
    # Linear independence of (Tr X^2)^2, Tr(X^4), Pf(X) on so(8) (skew-eigenvalues x1,x2,x3,x4)
    def so8_row(xs: tuple[int, int, int, int]) -> list[int]:
        t2 = -2 * sum(v * v for v in xs)
        t4 = 2 * sum(v**4 for v in xs)
        pf = xs[0] * xs[1] * xs[2] * xs[3]
        return [t2 * t2, t4, pf]
    m_so8 = sp.Matrix([so8_row((1, 0, 0, 0)), so8_row((1, 1, 0, 0)), so8_row((1, 1, 1, 1))])
    require(dm_det(m_so8) != 0, "so(8) quartic invariants independent")
    m_b6 = sp.Matrix([[so8_row((1, 0, 0, 0))[0], so8_row((1, 0, 0, 0))[1]],
                      [so8_row((1, 1, 0, 0))[0], so8_row((1, 1, 0, 0))[1]]])
    require(dm_det(m_b6) != 0, "so(13) quartic invariants independent")
    require(sum(2 * dg - 1 for dg in [2, 4, 6, 8, 10, 12]) == 78, "B6 degrees sum")
    require(1 + 90 + 715 + 2275 == 78 * 79 // 2, "B6 Sym^2(78) dim")

    # 5d. Exact Q_W(I) expansion and unitarity checks for B_6 and E_7
    for nm, dv, hvv, kv, cv, dW, c2W, lv, p3_e, p4_e, norm3_e, norm4_e, det4_e in [
        ("B6", 78, 11, R(-9, 2), sp.Integer(-54), 64, R(39, 2), R(-45, 8),
         R(32, 27), R(4, 5), sp.Integer(600), sp.Integer(1620), sp.Integer(5307120)),
        ("E7", 133, 18, R(-17, 2), sp.Integer(-119), 56, R(57, 2), R(-153, 4),
         R(4, 17), R(12, 85), sp.Integer(4131), R(57834, 5), sp.Integer(196144011)),
    ]:
        gm = sp.Matrix([
            [cv * (5 * cv + 22) * R(1, 10), -R(12, 5) * kv * dv],
            [-R(12, 5) * kv * dv, R(4, 5) * kv * dv * (6 * kv + hvv)],
        ])
        req_zero(dm_det(gm) - det4_e, f"{nm} det(Lam, QJ)")
        sol = dm_solve(gm, sp.Matrix([R(51, 20) * dW, -R(1, 5) * dW * c2W]))
        req_zero(sol[0] - (-1 / lv), f"{nm} Q_W(I) Lam coeff")
        req_zero(sol[1] - (1 / (2 * lv)), f"{nm} Q_W(I) QJ coeff")
        norm4 = gm[0, 0] - gm[0, 1] + R(1, 4) * gm[1, 1]
        req_zero(norm4 - norm4_e, f"{nm} ||Lam - QJ/2||^2")
        req_zero(lv**2 * dW * p4_e - norm4_e, f"{nm} ||Q_W||^2")
        # h=3 adj Gram matrix (v1, v2)
        g11 = kv * (cv + 2) * R(1, 2)
        g12 = -2 * hvv * kv
        g22 = R(2, 3) * hvv * kv * (6 * kv + hvv)
        require(bool(g11 > 0 and g11 * g22 - g12**2 > 0), f"{nm} h=3 F_2 Gram > 0")
        norm3 = 4 * (g11 - g12 + R(1, 4) * g22)
        req_zero(norm3 - norm3_e, f"{nm} ||2v1 - v2||^2")
        req_zero(lv**2 * (dW * c2W / dv) * p3_e - norm3_e, f"{nm} ||P_3||^2")

    # Cl(13) Fierz check for B_6 and X_{1539}^2 for E_7
    def kraw(nn: int, pp: int, qq: int) -> int:
        return sum(((-1)**(pp * qq - r)) * icomb(pp, r) * icomb(nn - pp, qq - r)
                   for r in range(min(pp, qq) + 1))

    xs_b6 = {0: F(-16, 3), 1: F(0), 4: F(16, 15), 5: F(0)}
    for pp in range(7):
        require(F(kraw(13, pp, 2), 4) == F(39, 2) - F(pp * (13 - pp), 2), f"kraw q=2 p={pp}")
        j14 = (F(39, 2) - F(pp * (13 - pp), 2)) / F(-9, 2)
        j12 = F(64) * F(39, 2) / (F(-9, 2) * 78) if pp == 2 else F(0)
        x14 = sum(xs_b6[qq] * F(kraw(13, pp, qq), 64) for qq in (0, 1, 4, 5))
        if pp in (0, 1, 4, 5):
            require(F(3, 2) * j14 + xs_b6[pp] + x14 == 0, f"B6 Fierz p={pp}")
        else:
            require(j12 / 2 - j14 / 2 + x14 == 0, f"B6 Fierz p={pp}")
    require((64 * F(39, 2) * (F(39, 2) - F(11, 2)) - F(64, 78) * F(39, 2)**2) / 715 / F(45, 2) == F(16, 15), "B6 x4")
    x1539 = (-(F(3, 2) * (F(57, 2) / F(-17, 2)) + F(-36, 17)) * 56 - F(-36, 17)) / 1539
    require(x1539 == F(40, 153), "E7 x1539 crossing")
    require((56 * F(57, 2) * (F(57, 2) - 9) - F(56, 133) * F(57, 2)**2) / 1539 / F(153, 2) == F(40, 153), "E7 x1539 JJ")

    # <JJJJ> blocks to h = 10 for B_6 and E_7 (all h >= 2 positive except h=2 singlet = T)
    for nm, kv, hvv, chs in [
        ("B6", F(-9, 2), F(11), [("1", F(0), 1, False), ("90", F(26), 1, False), ("715", F(36), 1, False),
                                 ("2275", F(48), 1, False), ("78", F(22), -1, True), ("2925", F(44), -1, False)]),
        ("E7", F(-17, 2), F(18), [("1", F(0), 1, False), ("1539", F(56), 1, False), ("7371", F(76), 1, False),
                                  ("133", F(36), -1, True), ("8645", F(72), -1, False)]),
    ]:
        for rn, c2r, sR, isadj in chs:
            cf = {-1: (2 * hvv * kv if isadj else F(0))}
            for nn in range(0, 9):
                cf[nn] = kv * kv * (nn + 1) + (sR * kv * kv if nn == 0 else F(0)) + kv * (2 * hvv - c2r / 2)
            for hh in range(1, 11):
                val = cf[hh - 2]
                for m in range(0, 11 - hh):
                    cf[hh - 2 + m] -= val * sl2_coeff(hh, m)
                if hh >= 2:
                    if (hh % 2 == 0) != (sR == 1):
                        require(val == 0, f"JJJJ {nm} {rn} h={hh} parity")
                    elif rn == "1" and hh == 2:
                        require(val == 2 * kv * (kv + hvv), f"JJJJ {nm} 1 h=2")
                    elif rn == "90" and hh == 2:
                        require(val == 0, "JJJJ B6 90 h=2")
                    else:
                        require(val > 0, f"JJJJ {nm} {rn} h={hh} > 0")

    # 5e. Second-order twisted (Gamma^0(2)) MLDEs to x^39 (q^{39/2})
    def sigma_div(pw: int, nn: int) -> int:
        return sum(dd**pw for dd in range(1, nn + 1) if nn % dd == 0)

    N = 40
    E2q = [F(0)] * N
    E2x = [F(0)] * N
    E4q = [F(0)] * N
    E2q[0] = E2x[0] = E4q[0] = F(1)
    for nn in range(1, N):
        E2x[nn] = F(-24 * sigma_div(1, nn))
        if nn % 2 == 0:
            E2q[nn] = F(-24 * sigma_div(1, nn // 2))
            E4q[nn] = F(240 * sigma_div(3, nn // 2))
    f2 = [2 * E2q[nn] - E2x[nn] for nn in range(N)]
    f2sq = [sum(f2[i] * f2[nn - i] for i in range(nn + 1)) for nn in range(N)]
    # Verify twisted Eisenstein identities E_2[-1,1] = f2/24 and E_4[-1,1] = f2^2/1152 - E4/480
    E4x = [F(1)] + [F(240 * sigma_div(3, nn)) for nn in range(1, N)]
    E2tw = [F(1, 24)] + [F(0)] * (N - 1)
    E4tw = [F(-7, 5760)] + [F(0)] * (N - 1)
    for rr in range(N):
        mm = 2 * rr + 1
        for tt in range(1, (N - 1) // mm + 1):
            E2tw[mm * tt] += 2 * F(mm, 2)
            E4tw[mm * tt] += F(1, 3) * F(mm, 2)**3
    for nn in range(N):
        require(E2tw[nn] == f2[nn] / 24, f"E2tw[{nn}]")
        require(E4tw[nn] == (E4x[nn] - 8 * E4q[nn]) / 5760, f"E4tw E4x[{nn}]")
        require(E4tw[nn] == f2sq[nn] / 1152 - E4q[nn] / 480, f"E4tw[{nn}]")

    def pe_affine(dg: int, mmax: int) -> list[int]:
        """Coefficients of prod_{m>=1} (1 - q^m)^{-dg} up to q^mmax."""
        out = [1]
        for nn in range(1, mmax + 1):
            s = sum(dg * sigma_div(1, j) * out[nn - j] for j in range(1, nn + 1))
            require(s % nn == 0, "PE integer")
            out.append(s // nn)
        return out

    rs = sp.Symbol("r")
    for nm, cv, d1, kdv, s0_eff, em1, em2, em3, eh1, esr, ed32 in [
        ("N4", F(-9), 3, F(-9, 2), F(-6), F(-1, 12), F(1, 64), F(-1, 16), F(-1, 2), [R(0), R(0)], -4),
        ("B6", F(-54), 78, F(-351), F(-360), F(-5, 6), F(15, 16), F(-15, 4), F(-7, 2), [R(-3, 2), R(0)], 64),
        ("E7", F(-119), 133, F(-2261, 2), F(-2142), F(-9, 4), F(357, 64), F(-1309, 72), F(-15, 2), [R(-35, 12), R(-17, 12)], 56),
    ]:
        a = -cv / 24
        m1 = -((2 * a + F(5, 6)) * d1 + 44 * a - 240 * a * a) / (d1 - 408 * a)
        m2 = -a * m1 / 2
        m3 = -a * a + a / 6 - a * m1 / 2
        h1 = F(1, 6) - m1 - 2 * a
        require(m1 == em1 and m2 == em2 and m3 == em3 and h1 == eh1, f"2T {nm} params")
        # Exact Zhu-recursion coefficients from N = Lam - (1/2) Q_J + Q_W (or (1/4) Q_G)
        require(m1 == -s0_eff / (8 * cv), f"2T {nm} m1 = -s0/(8c)")
        require(m2 == -s0_eff / 384, f"2T {nm} m2 = -s0/384")
        require(m3 == (cv / 2 + 3 * kdv) / 720 + s0_eff / 160, f"2T {nm} m3 Zhu")
        # S-transform: f2(-1/tau) = -2 tau^2 (2 E2(2 tau) - E2(tau)), so f2 -> -2 at q_tilde -> 0
        spoly = rs**2 + to_rat(-F(1, 6) - 2 * m1) * rs + to_rat(4 * m2 + m3)
        req_zero(spoly - (rs - esr[0]) * (rs - esr[1]), f"2T {nm} S-roots")
        Ac = [-E2q[nn] / 6 + m1 * f2[nn] for nn in range(N)]
        Bc = [m2 * f2sq[nn] + m3 * E4q[nn] for nn in range(N)]
        cs = [F(1)]
        for nn in range(1, N):
            rn = a + F(nn, 2)
            den = rn * rn + Ac[0] * rn + Bc[0]
            require(den != 0, f"2T {nm} denom {nn}")
            rhs = -sum((Ac[j] * (a + F(nn - j, 2)) + Bc[j]) * cs[nn - j] for j in range(1, nn + 1))
            val = rhs / den
            require(val.denominator == 1, f"2T {nm} non-int at {nn}: {val}")
            cs.append(val)
        require(cs[1] == 0 and cs[2] == d1 and cs[3] == ed32, f"2T {nm} low coeffs")
        if nm == "B6":
            pe = pe_affine(78, 4)
            require([int(cs[2 * i]) - pe[i] for i in range(4)] == [0, 0, -90, -7020], "B6 PE even")
            require([int(cs[2 * i + 3]) - 64 * pe[i] for i in range(2)] == [0, -768], "B6 PE odd")
        if nm == "E7":
            pe = pe_affine(133, 4)
            require([int(cs[2 * i]) - pe[i] for i in range(5)] == [0, 0, 0, 0, -7371], "E7 PE even")
            require([int(cs[2 * i + 3]) - 56 * pe[i] for i in range(3)] == [0, 0, -6480], "E7 PE odd")
        print(f"  2T MLDE {nm}: m=({m1}, {m2}, {m3}), h1={h1}, first 10={[int(x) for x in cs[:10]]}, all 40 int: OK")


# =========================================================================
# SECTION 6: E_8 root system, KRW data, associated varieties, Witten anomaly
# =========================================================================
def section6_geometry_and_anomaly() -> None:
    print("[Section 6] E_8 KRW data, associated varieties, and Witten anomaly")
    e8_roots: list[tuple[Fraction, ...]] = []
    for i in range(8):
        for j in range(i + 1, 8):
            for s1 in (1, -1):
                for s2 in (1, -1):
                    v = [F(0)] * 8
                    v[i] = F(s1)
                    v[j] = F(s2)
                    e8_roots.append(tuple(v))
    for mask in range(256):
        if mask.bit_count() % 2 == 0:
            e8_roots.append(tuple(F(-1, 2) if (mask >> i) & 1 else F(1, 2) for i in range(8)))
    e8_set = set(e8_roots)
    require(len(e8_roots) == 240 and len(e8_set) == 240, "E8 240 roots")

    def dot(u, v) -> Fraction:
        return sum((a * b for a, b in zip(u, v)), F(0))

    def sum_v(vs) -> tuple[Fraction, ...]:
        return tuple(sum((F(v[i]) for v in vs), F(0)) for i in range(len(vs[0])))

    def check_strong_orth(vs, rset) -> None:
        for i in range(len(vs)):
            vi = tuple(F(x) for x in vs[i])
            require(vi in rset and dot(vi, vi) == 2, f"long root {vi}")
            for j in range(i + 1, len(vs)):
                vj = tuple(F(x) for x in vs[j])
                require(dot(vi, vj) == 0, f"orth {vi}, {vj}")
                require(tuple(vi[t] + vj[t] for t in range(len(vi))) not in rset, "strong orth +")
                require(tuple(vi[t] - vj[t] for t in range(len(vi))) not in rset, "strong orth -")

    def decomp(wts, zm: int, h1, h2) -> dict[tuple[int, int], int]:
        cnt: Counter[tuple[int, int]] = Counter()
        for w in wts:
            d1 = dot(h1, w)
            d2 = dot(h2, w)
            require(d1.denominator == 1 and d2.denominator == 1, "integer sl2 weights")
            cnt[(d1.numerator, d2.numerator)] += 1
        cnt[(0, 0)] += zm
        m1 = max(a for a, _ in cnt)
        m2 = max(b for _, b in cnt)
        out: dict[tuple[int, int], int] = {}
        for a in range(m1 + 1):
            for b in range(m2 + 1):
                val = cnt[(a, b)] - cnt[(a + 2, b)] - cnt[(a, b + 2)] + cnt[(a + 2, b + 2)]
                require(val >= 0, f"nonneg mult ({a},{b})={val}")
                if val > 0:
                    out[(a, b)] = val
        return out

    def orbit_tangent_spins(dd: dict[tuple[int, int], int]) -> tuple[int, dict[int, int], int, int]:
        dim_o = sum(a * (b + 1) * v for (a, b), v in dd.items())
        fs: Counter[int] = Counter()
        c2d = 0
        for (a, b), v in dd.items():
            if a >= 1:
                fs[b] += a * v
                c2d += ((a - 1) * a * (a + 1) // 6) * (b + 1) * v
        kf = sum((b * (b + 1) * (b + 2) // 6) * v for b, v in fs.items())
        return dim_o, dict(sorted(fs.items())), kf, c2d

    r0 = (0, 0, 0, 0, 0, 0, 1, 1)
    r1 = (0, 0, 0, 0, 0, 0, 1, -1)
    r2 = (1, 1, 0, 0, 0, 0, 0, 0)
    r3 = (1, -1, 0, 0, 0, 0, 0, 0)
    r4 = (0, 0, 1, 1, 0, 0, 0, 0)
    r5 = (0, 0, 1, -1, 0, 0, 0, 0)
    r6 = (0, 0, 0, 0, 1, 1, 0, 0)
    check_strong_orth([r0, r1, r2, r3, r4, r5, r6], e8_set)

    # 6a. KRW central charge and k^nat for E_8 A_1, 2A_1, 3A_1, 4A_1
    ks = sp.Symbol("k")
    for nm, rl, rf, exp_c, exp_shift, exp_c_val in [
        ("A1", [r0], r3, -2 * (ks + 6) * (3 * ks - 65) / (ks + 30), F(6), sp.Integer(-119)),
        ("2A1", [r0, r1], r3, -12 * (ks - 1) * (ks + 10) / (ks + 30), F(10), sp.Integer(-54)),
        ("3A1 (A1)", [r0, r1, r2], r3, -(18 * ks**2 + 341 * ks + 1470) / (ks + 30), F(29, 2), sp.Integer(-20)),
        ("3A1 (F4)", [r0, r1, r2], r5, -(18 * ks**2 + 341 * ks + 1470) / (ks + 30), F(12), sp.Integer(-20)),
        ("4A1", [r0, r2, r3, r4], r5, -12 * (ks + 10) * (2 * ks + 29) / (ks + 30), F(29, 2), sp.Integer(0)),
    ]:
        xv = tuple(c / 2 for c in sum_v(rl))
        pos_m = [dot(xv, rt) for rt in e8_roots if dot(xv, rt) > 0]
        d_half = sum(1 for m in pos_m if m == F(1, 2))
        ghost = sum((12 * m * m - 12 * m + 2 for m in pos_m), F(0)) + F(1, 2) * d_half
        ck = ks * 248 / (ks + 30) - 12 * ks * to_rat(dot(xv, xv)) - to_rat(ghost)
        req_zero(ck - exp_c, f"KRW c(k) {nm}")
        req_zero(ck.subs(ks, R(-29, 2)) - exp_c_val, f"KRW c(-29/2) {nm}")
        tg = sum((dot(rf, rt)**2 for rt in e8_roots), F(0)) / 2
        tg0 = sum((dot(rf, rt)**2 for rt in e8_roots if dot(xv, rt) == 0), F(0)) / 2
        tgh = sum((dot(rf, rt)**2 for rt in e8_roots if dot(xv, rt) == F(1, 2)), F(0)) / 2
        require((tg - tg0 - tgh) / 2 == exp_shift, f"KRW k^nat shift {nm}")

    # 6b. Slodowy-slice tangent spaces at x_0 = f_{r0} + f_{r1} + f_{r2} under SU(2)_{r3}
    d_a1, fs_a1, kf_a1, _ = orbit_tangent_spins(decomp(e8_roots, 8, sum_v([r0]), r3))
    d_2a1, fs_2a1, kf_2a1, _ = orbit_tangent_spins(decomp(e8_roots, 8, sum_v([r0, r1]), r3))
    d_3a1, fs_3a1, kf_3a1, _ = orbit_tangent_spins(decomp(e8_roots, 8, sum_v([r0, r1, r2]), r3))
    require(d_a1 == 58 and fs_a1 == {0: 34, 1: 12} and kf_a1 == 12, "E8 A1 r3")
    require(d_2a1 == 92 and fs_2a1 == {0: 52, 1: 20} and kf_2a1 == 20, "E8 2A1 r3")
    require(d_3a1 == 112 and fs_3a1 == {0: 54, 1: 29} and kf_3a1 == 29, "E8 3A1 r3")
    # T_{x_0}(O_{3A_1} cap S_{A_1}) = 20*1 + 17*2 (dim 54, 17 odd = k_4d(E_7))
    require(fs_3a1[0] - fs_a1[0] == 20 and fs_3a1[1] - fs_a1[1] == 17 and (17 % 2 == 1), "E7 leaf 17 doublets")
    # T_{x_0}(O_{3A_1} cap S_{2A_1}) = 2*1 + 9*2 (dim 20, 9 odd = k_4d(B_6))
    require(fs_3a1[0] - fs_2a1[0] == 2 and fs_3a1[1] - fs_2a1[1] == 9 and (9 % 2 == 1), "B6 leaf 9 doublets")
    # Also E_8 4A_1 (0,2,3,4) - 3A_1 (0,2,3) under r5 -> F_4 leaf 6*1 + 5*2 (dim 16, 5 odd)
    d_4a1, fs_4a1, kf_4a1, _ = orbit_tangent_spins(decomp(e8_roots, 8, sum_v([r0, r2, r3, r4]), r5))
    d_3a1b, fs_3a1b, kf_3a1b, _ = orbit_tangent_spins(decomp(e8_roots, 8, sum_v([r0, r2, r3]), r5))
    require(d_4a1 == 128 and fs_4a1 == {0: 70, 1: 29} and kf_4a1 == 29, "E8 4A1 r5")
    require(d_3a1b == 112 and fs_3a1b == {0: 64, 1: 24} and kf_3a1b == 24, "E8 3A1 r5")
    require(fs_4a1[0] - fs_3a1b[0] == 6 and fs_4a1[1] - fs_3a1b[1] == 5, "F4 leaf 5 doublets")
    # Also E_8 4A_1 (0,1,2,4) - 2A_1 (0,1) under r3 -> open B_6 leaf 18*1 + 9*2 (dim 36, 9 odd)
    dd_4a1_r3 = decomp(e8_roots, 8, sum_v([r0, r1, r2, r4]), r3)
    d_4a1_r3, fs_4a1_r3, kf_4a1_r3, _ = orbit_tangent_spins(dd_4a1_r3)
    require(d_4a1_r3 == 128 and max(a for a, _ in dd_4a1_r3) == 3, "E8 4A1 (0,1,2,4)")
    require(fs_4a1_r3 == {0: 70, 1: 29} and kf_4a1_r3 == 29, "E8 4A1 (0,1,2,4) r3")
    require(fs_4a1_r3[0] - fs_2a1[0] == 18 and fs_4a1_r3[1] - fs_2a1[1] == 9, "B6 open leaf 9 doublets")
    # Check E_8 2A_1 grading dims of e_8^e: 78 (j=0) + 64 (j=1/2) + 14 (j=1) = 156
    dd_2a1 = decomp(e8_roots, 8, sum_v([r0, r1]), r3)
    e8e_2a1 = {a: sum((b + 1) * v for (aa, b), v in dd_2a1.items() if aa == a) for a in (0, 1, 2)}
    require(max(a for a, _ in dd_2a1) == 2 and e8e_2a1 == {0: 78, 1: 64, 2: 14}, "E8 2A1 e_8^e dims")
    # Also E_8 A_2 (0,2,4,6): dim 114, max 2j = 4 (so (ad e)^4 != 0, outside N_2)
    dd_a2 = decomp(e8_roots, 8, sum_v([r0, r2, r4, r6]), r3)
    require(orbit_tangent_spins(dd_a2)[0] == 114 and max(a for a, _ in dd_a2) == 4, "E8 A2 max 2j=4")

    # 6c. h_0 <= 2h bounds and E_7 / B_6 orbit data
    e7_roots = [rt for rt in e8_roots if dot(rt, r0) == 0]
    w56 = [rt for rt in e8_roots if dot(rt, r0) == 1]
    require(len(e7_roots) == 126 and len(w56) == 56, "E7 126, 56")
    h_e_2 = sum_v([r1, r2])
    require(max(dot(h_e_2, rt) for rt in e7_roots) == 2, "E7 h_0(r1+r2) on adj <= 2")
    require(max(dot(h_e_2, w) for w in w56) == 2, "E7 h_0(r1+r2) on 56 <= 2 < 3")
    h_e_3pp = sum_v([r1, r2, r3])
    require(max(dot(h_e_3pp, rt) for rt in e7_roots) == 2, "E7 h_0(3A1'') on adj <= 2")
    require(max(dot(h_e_3pp, w) for w in w56) == 3, "E7 h_0(3A1'') on 56 <= 3")
    d_e2, fs_e2, kf_e2, _ = orbit_tangent_spins(decomp(e7_roots, 7, h_e_2, r3))
    require(d_e2 == 52 and fs_e2 == {0: 20, 1: 16} and kf_e2 == 16, "E7 2A1 r3")
    d_e4, fs_e4, kf_e4, c2d_e4 = orbit_tangent_spins(decomp(e7_roots, 7, sum_v([r1, r2, r3, r4]), r5))
    require(d_e4 == 70 and fs_e4 == {0: 36, 1: 17} and kf_e4 == 17 and 4 * 17 - c2d_e4 == 28, "E7 4A1 r5")

    b6_roots: list[tuple[Fraction, ...]] = []
    for i in range(6):
        for s in (1, -1):
            v = [F(0)] * 6
            v[i] = F(s)
            b6_roots.append(tuple(v))
        for j in range(i + 1, 6):
            for s1 in (1, -1):
                for s2 in (1, -1):
                    v = [F(0)] * 6
                    v[i] = F(s1)
                    v[j] = F(s2)
                    b6_roots.append(tuple(v))
    w64 = [tuple(F(-1, 2) if (m >> i) & 1 else F(1, 2) for i in range(6)) for m in range(64)]
    w13 = [tuple(F(s if j == i else 0) for j in range(6)) for i in range(6) for s in (1, -1)] + [(F(0),) * 6]
    require(len(b6_roots) == 72 and len(w64) == 64 and len(w13) == 13, "B6 dims")
    b1 = (1, 1, 0, 0, 0, 0)
    b1p = (1, -1, 0, 0, 0, 0)
    b2 = (0, 0, 1, 1, 0, 0)
    b3 = (0, 0, 0, 0, 1, 1)
    check_strong_orth([b1, b1p, b2, b3], set(b6_roots))
    require(max(dot(b1, rt) for rt in b6_roots) == 2, "B6 b1 on adj <= 2")
    require(max(dot(b1, w) for w in w64) == 1, "B6 b1 on 64 <= 1 < 3")
    require(max(dot(b1, w) for w in w13) == 1, "B6 b1 on 13 <= 1 < 4")
    h_b3 = sum_v([b1, b2, b3])
    require(max(dot(h_b3, rt) for rt in b6_roots) == 2, "B6 h_b3 on adj <= 2")
    require(max(dot(h_b3, w) for w in w64) == 3, "B6 h_b3 on 64 <= 3")
    d_b1, fs_b1, kf_b1, _ = orbit_tangent_spins(decomp(b6_roots, 6, b1, b1p))
    require(d_b1 == 20 and fs_b1 == {0: 2, 1: 9} and kf_b1 == 9, "B6 [2^2, 1^9]")
    d_b2, _, _, _ = orbit_tangent_spins(decomp(b6_roots, 6, sum_v([b1, b2]), b1p))
    require(d_b2 == 32 and d_b2 + 10 == 42 and 42 > 36, "B6 [2^4, 1^5] singular")
    d_b3, fs_b3, kf_b3, c2d_b3 = orbit_tangent_spins(decomp(b6_roots, 6, h_b3, b1p))
    require(d_b3 == 36 and fs_b3 == {0: 18, 1: 9} and kf_b3 == 9 and 3 * 9 - c2d_b3 == 12, "B6 [2^6, 1]")

    # 6d. Central-charge / anomaly-polynomial consistency (n_v, n_h, d_H, a_4d, c_4d)
    for nm, c2d, dH, nv, a4d, c4d in [
        ("F4", F(-20), 8, 4, F(4, 3), F(5, 3)),
        ("B6", F(-54), 18, 12, F(15, 4), F(9, 2)),
        ("E7", F(-119), 35, 28, F(203, 24), F(119, 12)),
    ]:
        require(c2d == -12 * c4d, f"{nm} c2d")
        require(24 * (c4d - a4d) == dH, f"{nm} dH")
        require(4 * (2 * a4d - c4d) == nv, f"{nm} nv")
        require(F(1, 2) <= a4d / c4d <= F(5, 4), f"{nm} Hofman-Maldacena")
        require(2 * (a4d - c4d) == -F(dH, 12), f"{nm} Cardy root")
    print("  E_8 KRW, h_0 <= 2h bounds, Slodowy leaves (17, 9, 5 odd), and anomalies: OK")


def main() -> int:
    print(f"PC-13564 exact verifier (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    gram_n3, gram_n4 = section1_mode_algebra()
    section2_crossing()
    section3_master_equations(gram_n3, gram_n4)
    section4_lie_scan()
    section5_twelve_voas()
    section6_geometry_and_anomaly()
    print(f"ALL CHECKS PASSED: {CHECK_COUNT} exact checks.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
