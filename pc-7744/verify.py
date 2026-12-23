#!/usr/bin/env python3
"""Standalone exact-arithmetic verifier for PC-7744.

Verifies every algebraic, representation-theoretic, and polynomial-positivity
step in proof.md using strictly exact integer and rational arithmetic (Python
stdlib `fractions` and `itertools`, plus `sympy`). Uses zero floating-point
arithmetic, zero randomness, and zero network access; all checks go through
`require()`, which raises `RuntimeError` on failure (including under `-O`).

Run:
    python3 -W error -I -B verify.py
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, permutations
import sympy as sp

_CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    global _CHECK_COUNT
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")
    _CHECK_COUNT += 1


def fact_int(n: int) -> int:
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


def binom_int(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def det_int(rows: list[list[int]]) -> int:
    """Exact integer determinant via fraction-free Bareiss elimination."""
    n = len(rows)
    if n == 0:
        return 1
    a = [list(row) for row in rows]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = -1
            for i in range(k + 1, n):
                if a[i][k] != 0:
                    swap = i
                    break
            if swap < 0:
                return 0
            a[k], a[swap] = a[swap], a[k]
            sign = -sign
        piv = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * piv - a[i][k] * a[k][j]) // prev
            a[i][k] = 0
        prev = piv
    return sign * a[n - 1][n - 1]


# Exact Gaussian rationals Q[i] represented as (re, im) pairs of Fraction.
QGauss = tuple[Fraction, Fraction]
Q0: QGauss = (Fraction(0), Fraction(0))
Q1: QGauss = (Fraction(1), Fraction(0))
QI: QGauss = (Fraction(0), Fraction(1))


def qadd(a: QGauss, b: QGauss) -> QGauss:
    return (a[0] + b[0], a[1] + b[1])


def qsub(a: QGauss, b: QGauss) -> QGauss:
    return (a[0] - b[0], a[1] - b[1])


def qmul(a: QGauss, b: QGauss) -> QGauss:
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def qscale(a: QGauss, s: Fraction) -> QGauss:
    return (a[0] * s, a[1] * s)


def qdiv(a: QGauss, b: QGauss) -> QGauss:
    den = b[0] * b[0] + b[1] * b[1]
    return ((a[0] * b[0] + a[1] * b[1]) / den, (a[1] * b[0] - a[0] * b[1]) / den)


def qdet(rows: list[list[QGauss]]) -> QGauss:
    """Exact determinant over Q[i] via Gaussian elimination."""
    n = len(rows)
    a = [list(row) for row in rows]
    det = Q1
    for k in range(n):
        if a[k][k] == Q0:
            swap = -1
            for i in range(k + 1, n):
                if a[i][k] != Q0:
                    swap = i
                    break
            if swap < 0:
                return Q0
            a[k], a[swap] = a[swap], a[k]
            det = (-det[0], -det[1])
        piv = a[k][k]
        det = qmul(det, piv)
        for i in range(k + 1, n):
            if a[i][k] == Q0:
                continue
            fac = qdiv(a[i][k], piv)
            for j in range(k + 1, n):
                a[i][j] = qsub(a[i][j], qmul(fac, a[k][j]))
    return det


def tr_f_chain(seq: list[int], pp, pe, ee) -> sp.Expr:
    """Compute tr(F_{i_1} ... F_{i_k}) via 2x2 transfer matrices.

    Here (F_a)^mu_nu = p_a^mu eps_{a,nu} - eps_a^mu p_{a,nu}.
    """
    jmat = sp.Matrix([[0, 1], [-1, 0]])
    acc = sp.eye(2)
    k = len(seq)
    for r in range(k):
        a = seq[r]
        b = seq[(r + 1) % k]
        gab = sp.Matrix([[pp[a][b], pe[a][b]], [pe[b][a], ee[a][b]]])
        acc = acc * jmat * gab
    return sp.expand(acc.trace())


def t8_from_dots(pp, pe, ee) -> sp.Expr:
    h12 = tr_f_chain([0, 1], pp, pe, ee)
    h34 = tr_f_chain([2, 3], pp, pe, ee)
    h13 = tr_f_chain([0, 2], pp, pe, ee)
    h24 = tr_f_chain([1, 3], pp, pe, ee)
    h14 = tr_f_chain([0, 3], pp, pe, ee)
    h23 = tr_f_chain([1, 2], pp, pe, ee)
    h1234 = tr_f_chain([0, 1, 2, 3], pp, pe, ee)
    h1324 = tr_f_chain([0, 2, 1, 3], pp, pe, ee)
    h1243 = tr_f_chain([0, 1, 3, 2], pp, pe, ee)
    return sp.expand(
        h1234 + h1324 + h1243 - sp.Rational(1, 4) * (h12 * h34 + h13 * h24 + h14 * h23)
    )


def _perm_sign(perm: tuple[int, ...]) -> int:
    inv = 0
    n = len(perm)
    for a in range(n):
        pa = perm[a]
        for b in range(a + 1, n):
            if pa > perm[b]:
                inv += 1
    return -1 if (inv % 2) else 1


def check_1_local_module_and_s0_factorization() -> None:
    print("[1] Local-module EH identity, S_4 symmetry, and s=0 massless factorization")
    # 1a. 4 * t8^2 equals Caron-Huot et al. (2205.01495) Eq. (D4) numerator at alpha_2 = alpha_4 = 0.
    hs, ht, hu, h1234, h1324, h1243 = sp.symbols("hs ht hu h1234 h1324 h1243")
    q = sp.Rational(1, 4) * (hs + ht + hu)
    xu = h1234 - q
    xs = h1324 - q
    xt = h1243 - q
    t8_sym = h1234 + h1324 + h1243 - q
    require(sp.expand(2 * t8_sym - (hs + ht + hu + 2 * (xs + xt + xu))) == 0, "2*t8 identity failed")
    d4_num = (
        (ht**2 + hs**2 + hu**2)
        + 2 * (hs * hu + hs * ht + ht * hu)
        + 4 * (ht * (xt - xs - xu) + hs * (xs - xt - xu) + hu * (xu - xs - xt))
        + 8 * (hs * xt + hs * xu + ht * xs + ht * xu + hu * xs + hu * xt)
        + 4 * (xt**2 + xs**2 + xu**2)
        + 8 * (xs * xu + xs * xt + xt * xu)
    )
    require(sp.expand(d4_num - 4 * t8_sym**2) == 0, "Eq. (D4) numerator != 4*t8^2")

    # 1b. Exact s=0 factorization: t8|_{s=0} = t * (V_L . V_R), P.V_L = P.V_R = V_L^2 = V_R^2 = 0.
    t = sp.Symbol("t")
    e12, e13, e14, e23, e24, e34 = sp.symbols("e12 e13 e14 e23 e24 e34")
    p2e1, p3e1, p1e2, p3e2, p1e3, p2e3, p1e4, p2e4 = sp.symbols(
        "p2e1 p3e1 p1e2 p3e2 p1e3 p2e3 p1e4 p2e4"
    )
    half_t = t * sp.Rational(1, 2)
    pp = [
        [sp.Integer(0), sp.Integer(0), half_t, -half_t],
        [sp.Integer(0), sp.Integer(0), -half_t, half_t],
        [half_t, -half_t, sp.Integer(0), sp.Integer(0)],
        [-half_t, half_t, sp.Integer(0), sp.Integer(0)],
    ]
    pe = [
        [sp.Integer(0), p1e2, p1e3, p1e4],
        [p2e1, sp.Integer(0), p2e3, p2e4],
        [p3e1, p3e2, sp.Integer(0), -p1e4 - p2e4],
        [-p2e1 - p3e1, -p1e2 - p3e2, -p1e3 - p2e3, sp.Integer(0)],
    ]
    ee = [
        [sp.Integer(0), e12, e13, e14],
        [e12, sp.Integer(0), e23, e24],
        [e13, e23, sp.Integer(0), e34],
        [e14, e24, e34, sp.Integer(0)],
    ]

    def vdot(vl, vr) -> sp.Expr:
        acc = sp.Integer(0)
        for ca, ka, ia in vl:
            for cb, kb, ib in vr:
                if ka == "p" and kb == "p":
                    val = pp[ia][ib]
                elif ka == "p" and kb == "e":
                    val = pe[ia][ib]
                elif ka == "e" and kb == "p":
                    val = pe[ib][ia]
                else:
                    val = ee[ia][ib]
                acc += ca * cb * val
        return sp.expand(acc)

    p_tot = [(sp.Integer(1), "p", 0), (sp.Integer(1), "p", 1)]
    vl = [(e12, "p", 0), (-p1e2, "e", 0), (p2e1, "e", 1)]
    # Note p3.e4 = -(p1+p2).e4 = -P.e4 and p4.e3 = -(p1+p2).e3 = -P.e3, so
    # V_R = (e3.e4) p3 - (p3.e4) e3 + (p4.e3) e4.
    vr = [(e34, "p", 2), (p1e4 + p2e4, "e", 2), (-p1e3 - p2e3, "e", 3)]
    require(vdot(p_tot, vl) == 0, "P . V_L != 0")
    require(vdot(p_tot, vr) == 0, "P . V_R != 0")
    require(vdot(vl, vl) == 0, "V_L^2 != 0 (dilaton must decouple)")
    require(vdot(vr, vr) == 0, "V_R^2 != 0 (dilaton must decouple)")
    t8_s0 = t8_from_dots(pp, pe, ee)
    require(sp.expand(t8_s0 - t * vdot(vl, vr)) == 0, "t8|_{s=0} != t * (V_L . V_R)")

    # Verify the two-piece factorization of t8|_{s=0} and S_4 symmetry on general (s, t).
    s = sp.Symbol("s")
    u = -s - t
    h = sp.Rational(1, 2)
    pp_g = [
        [sp.Integer(0), -h * s, -h * u, -h * t],
        [-h * s, sp.Integer(0), -h * t, -h * u],
        [-h * u, -h * t, sp.Integer(0), -h * s],
        [-h * t, -h * u, -h * s, sp.Integer(0)],
    ]
    t8_g = t8_from_dots(pp_g, pe, ee)
    for perm in ((1, 0, 2, 3), (0, 2, 1, 3), (0, 1, 3, 2)):
        pp_p = [[pp_g[perm[i]][perm[j]] for j in range(4)] for i in range(4)]
        pe_p = [[pe[perm[i]][perm[j]] for j in range(4)] for i in range(4)]
        ee_p = [[ee[perm[i]][perm[j]] for j in range(4)] for i in range(4)]
        require(sp.expand(t8_from_dots(pp_p, pe_p, ee_p) - t8_g) == 0, f"t8 not S_4 invariant under {perm}")

    # Verify 3-point gauge invariance of V_L . e_P (for P . e_P = 0) and Bose symmetry mod P.
    # Under eps_1 -> p_1: e12 -> p1e2, p2e1 -> 0 => V_L -> p1e2*p1 - p1e2*p1 = 0.
    # Under eps_2 -> p_2: e12 -> p2e1, p1e2 -> 0 => V_L -> p2e1*(p1 + p2) = p2e1*P.
    # Under 1 <-> 2: V_L(2,1) + V_L(1,2) = e12*(p1 + p2) = e12*P, so (V_L . e_P)^2 is symmetric.
    vl_swap_sum = [(e12, "p", 0), (e12, "p", 1), (-p1e2 + p1e2, "e", 0), (p2e1 - p2e1, "e", 1)]
    require(sp.expand(vdot(vl_swap_sum, vr)) == 0, "(V_L(1,2)+V_L(2,1)) . V_R != 0")
    # Also verify exact gauge invariance of t8_g under eps_1 -> p_1.
    pe_sh = [list(row) for row in pe]
    ee_sh = [list(row) for row in ee]
    for i in range(4):
        pe_sh[i][0] = pp_g[i][0]
        ee_sh[0][i] = pe[0][i]
        ee_sh[i][0] = pe[0][i]
    ee_sh[0][0] = pp_g[0][0]
    require(t8_from_dots(pp_g, pe_sh, ee_sh) == 0, "t8 not gauge invariant under eps_1 -> p_1")

    print("  PASS: Eq. (D4) numerator == 4*t8^2; S_4 & gauge invariance; t8|_{s=0} == t*(V_L.V_R); P.V = V^2 = 0.")


def _direct_e6_d7(
    p_list: list[list[QGauss]],
    e_list: list[list[QGauss]],
) -> tuple[QGauss, QGauss]:
    """Independent exact Q[i] computation of ([t1 t2 t3 t4] E_6, det G_7) in D=7.

    Uses the full MTW metric expansion g = eta + sum_r t_r e_r x e_r exp(i p_r . x),
    including Gamma^{(2)} and d(Gamma^{(2)}), without invoking Cauchy-Binet.
    """
    dim = 7
    eta = [Fraction(-1)] + [Fraction(1)] * 6
    half = Fraction(1, 2)
    ihalf = (Fraction(0), half)

    def mdot(u: list[QGauss], v: list[QGauss]) -> QGauss:
        acc = Q0
        for a in range(dim):
            acc = qadd(acc, qscale(qmul(u[a], v[a]), eta[a]))
        return acc

    def lower(u: list[QGauss]) -> list[QGauss]:
        return [qscale(u[a], eta[a]) for a in range(dim)]

    # Verify on-shell, transverse, null, and momentum conservation.
    for a in range(dim):
        sm = Q0
        for r in range(4):
            sm = qadd(sm, p_list[r][a])
        require(sm == Q0, "D=7 config momentum not conserved")
    for r in range(4):
        require(mdot(p_list[r], p_list[r]) == Q0, "D=7 config p_r^2 != 0")
        require(mdot(p_list[r], e_list[r]) == Q0, "D=7 config p_r.e_r != 0")
        require(mdot(e_list[r], e_list[r]) == Q0, "D=7 config e_r^2 != 0")

    pu = p_list
    pd = [lower(v) for v in p_list]
    eu = e_list
    ed = [lower(v) for v in e_list]

    # Gamma^{(1)c}_{bd} for each wave r (only nonzero indices stored).
    gam1 = []
    for r in range(4):
        g = {}
        for c in range(dim):
            for b in range(dim):
                for d in range(dim):
                    t1 = qmul(eu[r][c], qmul(pd[r][b], ed[r][d]))
                    t2 = qmul(eu[r][c], qmul(ed[r][b], pd[r][d]))
                    t3 = qmul(pu[r][c], qmul(ed[r][b], ed[r][d]))
                    val = qmul(ihalf, qsub(qadd(t1, t2), t3))
                    if val != Q0:
                        g[(c, b, d)] = val
        gam1.append(g)

    # R^{(1)c}_{dab} and R^{(1)cd}_{ab} (stored for ordered pairs c<d, a<b).
    r1_mixed = []
    r1_pair = []
    for r in range(4):
        rm = {}
        rp = {}
        gr = gam1[r]
        for c in range(dim):
            for d in range(dim):
                for a in range(dim):
                    for b in range(a + 1, dim):
                        v1 = qmul(qmul(QI, pd[r][a]), gr.get((c, b, d), Q0))
                        v2 = qmul(qmul(QI, pd[r][b]), gr.get((c, a, d), Q0))
                        val = qsub(v1, v2)
                        if val != Q0:
                            rm[(c, d, a, b)] = val
        for c in range(dim):
            for d in range(c, dim):
                for a in range(dim):
                    for b in range(a + 1, dim):
                        vcd = qscale(rm.get((c, d, a, b), Q0), eta[d])
                        vdc = qscale(rm.get((d, c, a, b), Q0), eta[c])
                        require(qadd(vcd, vdc) == Q0, "R^{(1)cd}_{ab} not antisymmetric in (c,d)")
                        if c < d and vcd != Q0:
                            rp[((c, d), (a, b))] = vcd
        r1_mixed.append(rm)
        r1_pair.append(rp)

    # Check R^{(2)cd}_{ab} (coefficient of t_r t_s, r < s), including d(Gamma^{(2)}).
    # Gamma^{(2)c}_{bd} = -h^c_e Gamma^{(1)e}_{bd}.
    r2_pair = {}
    for r, s_idx in combinations(range(4), 2):
        g2 = {}
        for x, y in ((r, s_idx), (s_idx, r)):
            for (e, b, d), gv in gam1[y].items():
                if ed[x][e] == Q0:
                    continue
                ev = qmul(ed[x][e], gv)
                for c in range(dim):
                    if eu[x][c] == Q0:
                        continue
                    key = (c, b, d)
                    g2[key] = qsub(g2.get(key, Q0), qmul(eu[x][c], ev))
        prs = [qadd(pd[r][a], pd[s_idx][a]) for a in range(dim)]
        rm2: dict = {}
        # d_a Gamma^{(2)c}_{bd} - d_b Gamma^{(2)c}_{ad} for a < b
        for (c, b, d), gv in g2.items():
            if gv == Q0:
                continue
            for a in range(dim):
                if prs[a] == Q0 or a == b:
                    continue
                term = qmul(qmul(QI, prs[a]), gv)
                if a < b:
                    key = (c, d, a, b)
                    rm2[key] = qadd(rm2.get(key, Q0), term)
                else:
                    key = (c, d, b, a)
                    rm2[key] = qsub(rm2.get(key, Q0), term)
        # Gamma^{(1)c}_{ae} Gamma^{(1)e}_{bd} - (a <-> b)
        for x, y in ((r, s_idx), (s_idx, r)):
            by_e: dict = {}
            for (e, b, d), gv in gam1[y].items():
                by_e.setdefault(e, []).append((b, d, gv))
            for (c, a, e), gx in gam1[x].items():
                for b, d, gy in by_e.get(e, ()):
                    if a == b:
                        continue
                    term = qmul(gx, gy)
                    if a < b:
                        key = (c, d, a, b)
                        rm2[key] = qadd(rm2.get(key, Q0), term)
                    else:
                        key = (c, d, b, a)
                        rm2[key] = qsub(rm2.get(key, Q0), term)
        # Raise d: R^{(2)cd}_{ab} = R^{(2)c}_{dab} eta^{dd} - R^{(1)c}_{eab} h^{ed}
        ru2: dict = {}
        for (c, d, a, b), val in rm2.items():
            if val != Q0:
                ru2[(c, d, a, b)] = qscale(val, eta[d])
        for x, y in ((r, s_idx), (s_idx, r)):
            for (c, e, a, b), rv in r1_mixed[x].items():
                if eu[y][e] == Q0:
                    continue
                ev = qmul(rv, eu[y][e])
                for d in range(dim):
                    if eu[y][d] == Q0:
                        continue
                    key = (c, d, a, b)
                    ru2[key] = qsub(ru2.get(key, Q0), qmul(ev, eu[y][d]))
        # Verify exact antisymmetry in (c, d) and store ordered pairs.
        rp: dict = {}
        for (c, d, a, b), val in list(ru2.items()):
            vdc = ru2.get((d, c, a, b), Q0)
            require(qadd(val, vdc) == Q0, "R^{(2)cd}_{ab} not antisymmetric in (c,d)")
            if c < d and val != Q0:
                rp[((c, d), (a, b))] = val
        r2_pair[(r, s_idx)] = rp

    # Contract E_6 = (1/8) delta^{a1..a6}_{b1..b6} R^{b1b2}_{a1a2} R^{b3b4}_{a3a4} R^{b5b6}_{a5a6}.
    # Summing over ordered pairs (a1<a2, ..., b5<b6) multiplies by 2^6 = 64;
    # 6 slot assignments for (R2_{rs}, R1_p, R1_q) => factor 6 * 64 / 8 = 48.
    def merge_mask(p1: tuple[int, int], p2: tuple[int, int], p3: tuple[int, int]) -> tuple[int, int]:
        m1 = (1 << p1[0]) | (1 << p1[1])
        m2 = (1 << p2[0]) | (1 << p2[1])
        m3 = (1 << p3[0]) | (1 << p3[1])
        if (m1 & m2) or (m1 & m3) or (m2 & m3):
            return 0, 0
        return m1 | m2 | m3, _perm_sign(p1 + p2 + p3)

    total = Q0
    for r, s_idx in combinations(range(4), 2):
        p_idx, q_idx = [i for i in range(4) if i not in (r, s_idx)]
        # Group R1_p x R1_q by (upper_mask, lower_mask) with partial tuples.
        pq_items = []
        for (up, lp), vp in r1_pair[p_idx].items():
            ump = (1 << up[0]) | (1 << up[1])
            lmp = (1 << lp[0]) | (1 << lp[1])
            for (uq, lq), vq in r1_pair[q_idx].items():
                umq = (1 << uq[0]) | (1 << uq[1])
                lmq = (1 << lq[0]) | (1 << lq[1])
                if (ump & umq) or (lmp & lmq):
                    continue
                pq_items.append((ump | umq, lmp | lmq, up, uq, lp, lq, qmul(vp, vq)))
        for (ur, lr), vr in r2_pair[(r, s_idx)].items():
            umr = (1 << ur[0]) | (1 << ur[1])
            lmr = (1 << lr[0]) | (1 << lr[1])
            for umpq, lmpq, up, uq, lp, lq, vpq in pq_items:
                if (umr & umpq) or (lmr & lmpq):
                    continue
                if (umr | umpq) != (lmr | lmpq):
                    continue
                _, su = merge_mask(ur, up, uq)
                _, sl = merge_mask(lr, lp, lq)
                total = qadd(total, qscale(qmul(vr, vpq), Fraction(su * sl)))
    e6_val = qscale(total, Fraction(48))

    vecs = [pu[0], pu[1], pu[2], eu[0], eu[1], eu[2], eu[3]]
    g7_rows = [[mdot(vecs[i], vecs[j]) for j in range(7)] for i in range(7)]
    return e6_val, qdet(g7_rows)


def check_2_cubic_lovelock_contact() -> None:
    print("[2] Exact all-D cubic Lovelock 4-graviton contact: [t1 t2 t3 t4] E_6 == 3 * det(G_7)")
    s, t = sp.symbols("s t")
    u = -s - t
    e12, e13, e14, e23, e24, e34 = sp.symbols("e12 e13 e14 e23 e24 e34")
    p2e1, p3e1, p1e2, p3e2, p1e3, p2e3, p1e4, p2e4 = sp.symbols(
        "p2e1 p3e1 p1e2 p3e2 p1e3 p2e3 p1e4 p2e4"
    )
    h = sp.Rational(1, 2)
    pp = [
        [sp.Integer(0), -h * s, -h * u, -h * t],
        [-h * s, sp.Integer(0), -h * t, -h * u],
        [-h * u, -h * t, sp.Integer(0), -h * s],
        [-h * t, -h * u, -h * s, sp.Integer(0)],
    ]
    pe = [
        [sp.Integer(0), p1e2, p1e3, p1e4],
        [p2e1, sp.Integer(0), p2e3, p2e4],
        [p3e1, p3e2, sp.Integer(0), -p1e4 - p2e4],
        [-p2e1 - p3e1, -p1e2 - p3e2, -p1e3 - p2e3, sp.Integer(0)],
    ]
    ee = [
        [sp.Integer(0), e12, e13, e14],
        [e12, sp.Integer(0), e23, e24],
        [e13, e23, sp.Integer(0), e34],
        [e14, e24, e34, sp.Integer(0)],
    ]

    for i in range(4):
        require(sp.expand(sum(pp[i][j] for j in range(4))) == 0, "sum p_i.p_j != 0")
        require(sp.expand(sum(pe[j][i] for j in range(4))) == 0, "sum p_j.e_i != 0")
        require(pp[i][i] == 0 and pe[i][i] == 0 and ee[i][i] == 0, "on-shell failed")

    def dot_g(ka: str, ia: int, kb: str, ib: int) -> sp.Expr:
        if ka == "p" and kb == "p":
            return pp[ia][ib]
        if ka == "p" and kb == "e":
            return pe[ia][ib]
        if ka == "e" and kb == "p":
            return pe[ib][ia]
        return ee[ia][ib]

    def to7(kind: str, idx: int) -> list[int]:
        v = [0] * 7
        if kind == "p":
            if idx < 3:
                v[idx] = 1
            else:
                v[0] = v[1] = v[2] = -1
        else:
            v[3 + idx] = 1
        return v

    minor_cache: dict[tuple, list[int]] = {}

    def minor6(vecs: list[tuple[str, int]]) -> list[int]:
        key = tuple(vecs)
        cached = minor_cache.get(key)
        if cached is not None:
            return cached
        rows = [to7(k, i) for k, i in vecs]
        out = []
        for m in range(7):
            sub = [[row[c] for c in range(7) if c != m] for row in rows]
            out.append(((-1) ** m) * det_int(sub))
        minor_cache[key] = out
        return out

    def gamma1_terms(r: int):
        # Gamma^{(1)c}_{bd} = (i/2) (e^c p_b e_d + e^c e_b p_d - p^c e_b e_d)
        p, e = ("p", r), ("e", r)
        ih = sp.I * h
        return [(ih, e, p, e), (ih, e, e, p), (-ih, p, e, e)]

    def r1_terms(r: int):
        # R^{(1)cd}_{ab} = (1/2) (p^c e^d - e^c p^d)(p_a e_b - e_a p_b)
        p, e = ("p", r), ("e", r)
        return [(h, p, e, p, e), (-h, p, e, e, p), (-h, e, p, p, e), (h, e, p, e, p)]

    g7 = sp.Matrix(
        7,
        7,
        lambda i, j: dot_g(
            "p" if i < 3 else "e",
            i if i < 3 else i - 3,
            "p" if j < 3 else "e",
            j if j < 3 else j - 3,
        ),
    )

    cmat = sp.zeros(7, 7)
    for r, s_idx in combinations(range(4), 2):
        p_idx, q_idx = [i for i in range(4) if i not in (r, s_idx)]
        tail = [("p", p_idx), ("e", p_idx), ("p", q_idx), ("e", q_idx)]
        # Verify d(Gamma^{(2)}) lower-index term vanishes: (p_r + p_s) ^ w ^ tail == 0.
        for kind in ("p", "e"):
            for idx in range(4):
                mr = minor6([("p", r), (kind, idx)] + tail)
                ms = minor6([("p", s_idx), (kind, idx)] + tail)
                require(all(mr[m] + ms[m] == 0 for m in range(7)), "dGamma2 did not cancel")
        # Prefactor: 6 slot assignments * (1/8) * 2^4 (from F_p, F_q) * (1/4) (from R1_p, R1_q) = 3.
        for x_idx, y_idx in ((r, s_idx), (s_idx, r)):
            for c1, u_c, w_a, v_e1 in gamma1_terms(x_idx):
                for c2, v_e2, w_b, u_d in gamma1_terms(y_idx):
                    coeff = 6 * c1 * c2 * dot_g(v_e1[0], v_e1[1], v_e2[0], v_e2[1])
                    if coeff == 0:
                        continue
                    al = minor6([u_c, u_d] + tail)
                    be = minor6([w_a, w_b] + tail)
                    if not any(al) or not any(be):
                        continue
                    for m in range(7):
                        if al[m]:
                            for n in range(7):
                                if be[n]:
                                    cmat[m, n] += coeff * al[m] * be[n]
            for c1, u_c, v_e1, w_a, w_b in r1_terms(x_idx):
                coeff = -3 * c1 * dot_g(v_e1[0], v_e1[1], "e", y_idx)
                if coeff == 0:
                    continue
                al = minor6([u_c, ("e", y_idx)] + tail)
                be = minor6([w_a, w_b] + tail)
                if not any(al) or not any(be):
                    continue
                for m in range(7):
                    if al[m]:
                        for n in range(7):
                            if be[n]:
                                cmat[m, n] += coeff * al[m] * be[n]

    sigma = sp.diag(-1, -1, -1, 1, 1, 1, 1)
    diff = (cmat - 3 * g7 * sigma).applyfunc(sp.expand)
    require(diff == sp.zeros(7, 7), "C != 3 * G_7 * diag(-1,-1,-1,1,1,1,1)")
    require(g7 == g7.T, "G_7 not symmetric")
    require(3 * sigma.trace() == 3, "3 * tr(sigma) != 3")

    # 2b. Exact S_6 classification of delta^{a0..a5}_{b0..b5} R^{b0b1}_{a0a1} R^{b2b3}_{a2a3} R^{b4b5}_{a4a5}:
    #     720 = 640 (Ricci self-contraction) + 16 (2+2+2, each +I_1) + 64 (1+1+1, each -J).
    n_ricci = 0
    n_222 = 0
    n_111 = 0
    p0 = (2, 4, 0, 5, 1, 3)
    require(_perm_sign(p0) == -1, "sgn(p0) != -1")
    for perm in permutations(range(6)):
        if any(perm[k] // 2 == k // 2 for k in range(6)):
            n_ricci += 1
            continue
        sgn = _perm_sign(perm)
        if perm[0] // 2 == perm[1] // 2:
            # Each pair maps to a single other pair (3-cycle on {0, 1, 2}).
            require(perm[2] // 2 == perm[3] // 2 and perm[4] // 2 == perm[5] // 2, "bad 2+2+2")
            r_sgn = 1
            for k in (0, 2, 4):
                if perm[k] > perm[k + 1]:
                    r_sgn = -r_sgn
            require(sgn * r_sgn == 1, f"2+2+2 sign mismatch on {perm}")
            n_222 += 1
        else:
            # Canonicalize by swapping within upper pairs so pair-targets match p0:
            # (P1, P2), (P0, P2), (P0, P1), then relabeling within each source pair P_i.
            q = list(perm)
            r_sgn = 1
            for k in (0, 2, 4):
                if q[k] // 2 > q[k + 1] // 2:
                    q[k], q[k + 1] = q[k + 1], q[k]
                    r_sgn = -r_sgn
            require([x // 2 for x in q] == [1, 2, 0, 2, 0, 1], "bad 1+1+1 pattern")
            # Swapping the two dummy indices in P_i flips the lower pair of R_i.
            if (q[2], q[4]) == (1, 0):
                r_sgn = -r_sgn
            if (q[0], q[5]) == (3, 2):
                r_sgn = -r_sgn
            if (q[1], q[3]) == (5, 4):
                r_sgn = -r_sgn
            require(sgn * r_sgn == -1, f"1+1+1 sign mismatch on {perm}")
            n_111 += 1
    require((n_ricci, n_222, n_111) == (640, 16, 64), "S_6 partition mismatch")

    # Verify J = I_2 - I_1/4 and E_6 = 4 I_1 - 8 I_2 + Ricci on S^6 (exact ints)
    # and on a 3-wave Ricci-flat sum (R^{(1)}_1 + R^{(1)}_2 + R^{(1)}_3) in D=7.
    def r_s6(a: int, b: int, c: int, d: int) -> int:
        return (1 if (a == c and b == d) else 0) - (1 if (a == d and b == c) else 0)

    i1_s6 = 0
    i2_s6 = 0
    j_s6 = 0
    for a0 in range(6):
        for a1 in range(6):
            if a0 == a1:
                continue
            for a2, a4 in ((a0, a1), (a1, a0)):
                r1 = r_s6(a0, a1, a2, a4)
                for a3 in range(6):
                    if a3 == a2:
                        continue
                    for a5 in range(6):
                        if a5 == a0:
                            continue
                        j_s6 += r1 * r_s6(a2, a3, a0, a5) * r_s6(a4, a5, a1, a3)
            i1_s6 += 4
            for a in range(6):
                if a != a0 and a != a1:
                    i2_s6 += 1
    require(i1_s6 == 120 and i2_s6 == 120 and j_s6 == 90, "S^6 invariants mismatch")
    require(4 * j_s6 == 4 * i2_s6 - i1_s6, "S^6 J != I_2 - I_1/4")
    e6_s6 = 4 * i1_s6 - 8 * i2_s6 - 24 * 300 + 3 * 60 * 30 + 24 * 750 + 16 * 750 - 12 * 150 * 30 + 30**3
    require(e6_s6 == 720, "S^6 E_6 != 720")

    # Verify J = I_2 - I_1/4 on 3-wave on-shell curvature (p_i.p_j = 0, p1+p2+p3 = 0):
    # [t1 t2 t3] I_1 = 6 A_2^2, [t1 t2 t3] I_2 = 3 A_2^2, [t1 t2 t3] C'^3 = 0, [t1 t2 t3] C^3 = 6 A_2^2.
    p1e3_s, p2e1_s, p3e2_s = sp.symbols("p1e3_s p2e1_s p3e2_s")
    pp3 = [[sp.Integer(0)] * 3 for _ in range(3)]
    pe3 = [
        [sp.Integer(0), -p3e2_s, p1e3_s],
        [p2e1_s, sp.Integer(0), -p1e3_s],
        [-p2e1_s, p3e2_s, sp.Integer(0)],
    ]
    ee3 = [
        [sp.Integer(0), e12, e13],
        [e12, sp.Integer(0), e23],
        [e13, e23, sp.Integer(0)],
    ]
    a2_3pt = p1e3_s * p2e1_s * p3e2_s
    # For R_i = (1/2) F_i x F_i: I_1 = (6/8) * (-H_12)(-H_23)(-H_31); I_2 = (6/8) * (H_123)^2.
    h12_3 = tr_f_chain([0, 1], pp3, pe3, ee3)
    h23_3 = tr_f_chain([1, 2], pp3, pe3, ee3)
    h31_3 = tr_f_chain([2, 0], pp3, pe3, ee3)
    h123_3 = tr_f_chain([0, 1, 2], pp3, pe3, ee3)
    i1_3pt = sp.expand(sp.Rational(6, 8) * (-h12_3) * (-h23_3) * (-h31_3))
    i2_3pt = sp.expand(sp.Rational(6, 8) * h123_3**2)
    require(sp.expand(i1_3pt - 6 * a2_3pt**2) == 0, "3-pt I_1 != 6 A_2^2")
    require(sp.expand(i2_3pt - 3 * a2_3pt**2) == 0, "3-pt I_2 != 3 A_2^2")
    require(sp.expand(-i1_3pt + 2 * i2_3pt) == 0, "3-pt C'^3 != 0")
    require(sp.expand(3 * i1_3pt - 4 * i2_3pt - 6 * a2_3pt**2) == 0, "3-pt C^3 != 6 A_2^2")

    # 2c. Explicit nonvanishing of G and det(G_3) = -s*t*u/4.
    g3 = g7[:3, :3]
    require(sp.expand(g3.det() + s * t * u * sp.Rational(1, 4)) == 0, "det(G_3) != -stu/4")
    g_perp = sp.Matrix([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]])
    require(g_perp.det() == 1, "det(G_perp) != 1")

    # 2d. Independent exact Q[i] direct 6-index MTW tensor contraction in D = 7 on two configs:
    #     (i) purely transverse polarizations (s=4, t=-2, u=-2, G=-64, E_6=-192);
    #     (ii) tilted polarizations with nonzero p_i . e_j and mixed e_i . e_j (3^2+4^2=5^2).
    def qv(re_i: int, im_i: int = 0) -> QGauss:
        return (Fraction(re_i), Fraction(im_i))

    p_cfg = [
        [qv(1), qv(1), Q0, Q0, Q0, Q0, Q0],
        [qv(1), qv(-1), Q0, Q0, Q0, Q0, Q0],
        [qv(-1), Q0, qv(-1), Q0, Q0, Q0, Q0],
        [qv(-1), Q0, qv(1), Q0, Q0, Q0, Q0],
    ]
    e_cfg1 = [
        [Q0, Q0, Q0, qv(1), qv(0, 1), Q0, Q0],
        [Q0, Q0, Q0, qv(1), qv(0, -1), Q0, Q0],
        [Q0, Q0, Q0, Q0, Q0, qv(1), qv(0, 1)],
        [Q0, Q0, Q0, Q0, Q0, qv(1), qv(0, -1)],
    ]
    e6_1, g7_1 = _direct_e6_d7(p_cfg, e_cfg1)
    require(g7_1 == qv(-64) and e6_1 == qv(-192), f"D=7 direct cfg1 mismatch: {e6_1}, {g7_1}")

    # Config 2: e1 has u2=3, u3=4, u4=5i (perp p1, null, p3.e1 = -3 != 0);
    #           e3 has u1=3, u5=4, u6=5i (perp p3, null, p1.e3 = 3 != 0);
    #           e2 has u3=3, u5=4, u4=-5i (perp p2, null, e2.e3 = 16 != 0).
    e_cfg2 = [
        [Q0, Q0, qv(3), qv(4), qv(0, 5), Q0, Q0],
        [Q0, Q0, Q0, qv(3), qv(0, -5), qv(4), Q0],
        [Q0, qv(3), Q0, Q0, Q0, qv(4), qv(0, 5)],
        [Q0, Q0, Q0, Q0, Q0, qv(1), qv(0, -1)],
    ]
    e6_2, g7_2 = _direct_e6_d7(p_cfg, e_cfg2)
    require(g7_2 != Q0 and g7_2[1] == 0 and e6_2[1] == 0 and e6_2 == qscale(g7_2, Fraction(3)), f"D=7 direct cfg2 mismatch: {e6_2}, {g7_2}")

    # kappa^2 = 32 pi G => kappa^4 / (16 pi G) = 64 pi G = 8 * (8 pi G); 8 * 3 = 24.
    require(Fraction(32 * 32, 16 * 8) * 3 == 24, "alpha_4' = 24 lambda_3 mismatch")
    print("  PASS: C == 3 * G_7 * diag(-1,-1,-1,1,1,1,1); [t1 t2 t3 t4] E_6 == 3 * det(G_7);")
    print("        S_6 = (640, 16, 64); S^6 (I1, I2, J, E6) = (120, 120, 90, 720);")
    print(f"        D=7 direct MTW: cfg1 E6={e6_1[0]}=3*({g7_1[0]}), cfg2 E6={e6_2[0]}=3*({g7_2[0]}); alpha_4' = 24*lambda_3.")


def check_3_cm_frame_and_od_decomposition() -> None:
    print("[3] Exact CM-frame t_8, G, and O(d) decomposition of R^4 + c * M^2 * G")
    # Symbolic CM frame: p1=(w, w n), p2=(w, -w n), p3=(-w, -w m), p4=(-w, w m), s = 4 w^2.
    # (Equivalently, negating all four p_i gives all-outgoing p1=-k1, p2=-k2, p3=k3, p4=k4.)
    # eps1=(0, e1), eps2=(0, e2) perp n; eps3=(0, f1), eps4=(0, f2) perp m.
    w = sp.Symbol("w")
    s = 4 * w**2
    s0, s0p = sp.symbols("s0 s0p")
    m11, m12, m13, m21, m22, m23, m31, m32, m33 = sp.symbols(
        "m11 m12 m13 m21 m22 m23 m31 m32 m33"
    )
    x = m33
    pp = [
        [sp.Integer(0), -2 * w**2, w**2 * (1 - x), w**2 * (1 + x)],
        [-2 * w**2, sp.Integer(0), w**2 * (1 + x), w**2 * (1 - x)],
        [w**2 * (1 - x), w**2 * (1 + x), sp.Integer(0), -2 * w**2],
        [w**2 * (1 + x), w**2 * (1 - x), -2 * w**2, sp.Integer(0)],
    ]
    pe = [
        [sp.Integer(0), sp.Integer(0), w * m31, w * m32],
        [sp.Integer(0), sp.Integer(0), -w * m31, -w * m32],
        [-w * m13, -w * m23, sp.Integer(0), sp.Integer(0)],
        [w * m13, w * m23, sp.Integer(0), sp.Integer(0)],
    ]
    ee = [
        [sp.Integer(0), s0, m11, m12],
        [s0, sp.Integer(0), m21, m22],
        [m11, m21, sp.Integer(0), s0p],
        [m12, m22, s0p, sp.Integer(0)],
    ]
    m_mat = sp.Matrix([[m11, m12, m13], [m21, m22, m23], [m31, m32, m33]])
    a0 = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, s0]])
    b0 = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, s0p]])
    q_mat = a0 * m_mat * b0 * m_mat.T
    tt = sp.expand(q_mat.trace())
    tt_explicit = 2 * (m11 * m22 + m12 * m21) + 2 * s0 * m31 * m32 + 2 * s0p * m13 * m23 + s0 * s0p * x**2
    require(sp.expand(tt - tt_explicit) == 0, "<T, T'> mismatch")
    aa = sp.expand(m_mat.det())

    # Verify the two-piece CM-frame t_8 identities and the full t_8 identity.
    h12 = tr_f_chain([0, 1], pp, pe, ee)
    h34 = tr_f_chain([2, 3], pp, pe, ee)
    h13 = tr_f_chain([0, 2], pp, pe, ee)
    h24 = tr_f_chain([1, 3], pp, pe, ee)
    h14 = tr_f_chain([0, 3], pp, pe, ee)
    h23 = tr_f_chain([1, 2], pp, pe, ee)
    h1234 = tr_f_chain([0, 1, 2, 3], pp, pe, ee)
    h1243 = tr_f_chain([0, 1, 3, 2], pp, pe, ee)
    h1324 = tr_f_chain([0, 2, 1, 3], pp, pe, ee)
    require(sp.expand(h12 * h34 - 16 * w**4 * s0 * s0p) == 0, "H12*H34 mismatch")
    require(sp.expand(h1234 + h1243 - w**4 * (2 * s0 * s0p + 2 * tt)) == 0, "H1234+H1243 mismatch")
    require(
        sp.expand(h1324 - sp.Rational(1, 4) * (h13 * h24 + h14 * h23) - 4 * w**4 * aa) == 0,
        "H1324 - (H13 H24 + H14 H23)/4 != 4 w^4 det(M)",
    )
    t8_cm = t8_from_dots(pp, pe, ee)
    t8_rhs = sp.Rational(1, 8) * s**2 * (tt - s0 * s0p + 2 * aa)
    require(sp.expand(t8_cm - t8_rhs) == 0, "CM-frame t_8 identity failed")

    # Verify det(G_7) == -(s^3/16) * det(G_6) via exact congruence L * G_7 * L^T = D_s * diag(-1, G_6) * D_s.
    # Rows of L map (p1, p2, p3, e1, e2, f1, f2) to:
    # (p1+p2, e1, e2, p1-p2, f1, f2, -(p1+p2+2*p3)) = (2w e_0, e1, e2, 2w n, f1, f2, 2w m).
    gaa = sp.Matrix([[0, s0, 0], [s0, 0, 0], [0, 0, 1]])
    gbb = sp.Matrix([[0, s0p, 0], [s0p, 0, 0], [0, 0, 1]])
    g6 = sp.BlockMatrix([[gaa, m_mat], [m_mat.T, gbb]]).as_explicit()

    def cm_dot(i: int, j: int) -> sp.Expr:
        if i < 3 and j < 3:
            return pp[i][j]
        if i < 3 and j >= 3:
            return pe[i][j - 3]
        if i >= 3 and j < 3:
            return pe[j][i - 3]
        return ee[i - 3][j - 3]

    g7_cm = sp.Matrix(7, 7, cm_dot)
    l_mat = sp.Matrix(
        [
            [1, 1, 0, 0, 0, 0, 0],
            [0, 0, 0, 1, 0, 0, 0],
            [0, 0, 0, 0, 1, 0, 0],
            [1, -1, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 1, 0],
            [0, 0, 0, 0, 0, 0, 1],
            [-1, -1, -2, 0, 0, 0, 0],
        ]
    )
    d_scale = sp.diag(2 * w, 1, 1, 2 * w, 1, 1, 2 * w)
    blk = sp.zeros(7, 7)
    blk[0, 0] = -1
    blk[1:, 1:] = g6
    require((l_mat * g7_cm * l_mat.T - d_scale * blk * d_scale).applyfunc(sp.expand) == sp.zeros(7, 7), "G_7 congruence failed")
    det_l = int(l_mat.det())
    require(det_l * det_l == 16, "det(L)^2 != 16")
    # det(G_7) = det(D_s)^2 / det(L)^2 * (-det(G_6)) = -(64 w^6 / 16) det(G_6) = -4 w^6 det(G_6) = -(s^3/16) det(G_6).
    require(sp.expand(-sp.Rational(64, det_l * det_l) * w**6 + sp.Rational(1, 16) * s**3) == 0, "G_7 scale mismatch")

    # Verify det(G_6) == z0 - l1 + l2 - l3 in Z[s0, s0p, m11..m33] via exact block-triangular Schur identity
    # (no division by s0: multiply G_6 on the left by [[I, 0], [-M^T A_0, s0 I]], plus direct Leibniz sum!).
    det_g6 = sp.Integer(0)
    for perm in permutations(range(6)):
        prod = sp.Integer(1)
        for i in range(6):
            entry = g6[i, perm[i]]
            if entry == 0:
                prod = sp.Integer(0)
                break
            prod *= entry
        if prod != 0:
            det_g6 += _perm_sign(perm) * prod
    det_g6 = sp.expand(det_g6)
    z0_pair = s0**2 * s0p**2
    l1_pair = s0 * s0p * tt
    l2_pair = sp.expand(sp.Rational(1, 2) * (tt**2 - (q_mat * q_mat).trace()))
    l3_pair = sp.expand(aa**2)
    require(sp.expand(det_g6 - (z0_pair - l1_pair + l2_pair - l3_pair)) == 0, "det(G_6) expansion failed")
    # Also verify A_0 * G_AA = s0 * I_3, T^2 = s0 * T, tr(T) = 3 * s0, and det(s0*s0p*I - Q) = s0*s0p*det(G_6).
    require(a0 * gaa == s0 * sp.eye(3), "A_0 * G_AA != s0 * I_3")
    require(a0 * gaa * a0 == s0 * a0, "T^2 != s0 * T")
    require((a0 * gaa).trace() == 3 * s0, "tr(T) != 3 * s0")
    require(sp.expand(q_mat.det() - s0 * s0p * aa**2) == 0, "det(Q) != s0*s0p*det(M)^2")

    # Verify exact O(d) rational-function coefficients of 16 * R^4_even / s^4 and -16 * G / s^3.
    d = sp.Symbol("d")
    v1 = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    vt1 = [9 / d, sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    vt2 = [18 / (d * (d - 1)), 4 / (d - 2), sp.Integer(1), sp.Integer(0), sp.Integer(0)]
    vt3 = [
        6 / (d * (d - 1) * (d - 2)),
        2 / ((d - 2) * (d - 3)),
        1 / (d - 4),
        sp.Integer(1),
        sp.Integer(0),
    ]
    vs4 = [
        75 / (d * (d + 2)),
        sp.Rational(50, 3) / (d + 4),
        sp.Integer(0),
        sp.Integer(0),
        sp.Integer(1),
    ]
    vt1sq = [vs4[i] + sp.Rational(4, 3) * vt2[i] for i in range(5)]

    vr4 = [sp.cancel(v1[i] - 2 * vt1[i] + vt1sq[i] + 4 * vt3[i]) for i in range(5)]
    vg6 = [sp.cancel(v1[i] - vt1[i] + vt2[i] - vt3[i]) for i in range(5)]

    vr4_exp = [
        (d**3 - 18 * d**2 + 95 * d - 30) / (d * (d - 2) * (d + 2)),
        2 * (10 - d) * (d - 1) ** 2 / ((d - 3) * (d - 2) * (d + 4)),
        4 * (d - 1) / (3 * (d - 4)),
        sp.Integer(4),
        sp.Integer(1),
    ]
    vg6_exp = [
        (d - 5) * (d - 4) * (d - 3) / (d * (d - 2) * (d - 1)),
        -(d - 5) * (d - 4) / ((d - 3) * (d - 2)),
        (d - 5) / (d - 4),
        sp.Integer(-1),
        sp.Integer(0),
    ]
    for i in range(5):
        require(sp.cancel(vr4[i] - vr4_exp[i]) == 0, f"r_{i} mismatch")
        require(sp.cancel(vg6[i] - vg6_exp[i]) == 0, f"g_{i} mismatch")

    # Odd-sector [1,1,1] coefficient: 6(d-3)/(d(d+2)) + (9-d)/d = (13-d)/(d+2).
    c111 = sp.cancel(6 * (d - 3) / (d * (d + 2)) + (9 - d) / d)
    require(sp.cancel(c111 - (13 - d) / (d + 2)) == 0, "c_111 mismatch")

    # Witness-state norms squared for T = diag(1, 1, 1, 0, ..., 0), s0 = 1.
    n_z2 = sp.cancel(3 - 9 / d)
    n_w22 = sp.cancel(3 - 18 / (d * (d - 1)) - 4 / (d - 2) * n_z2)
    n_w222 = sp.cancel(1 - 6 / (d * (d - 1) * (d - 2)) - 2 / ((d - 2) * (d - 3)) * n_z2 - n_w22 / (d - 4))
    n_w4 = sp.cancel(5 - 75 / (d * (d + 2)) - sp.Rational(50, 3) / (d + 4) * n_z2)
    require(sp.cancel(n_z2 - 3 * (d - 3) / d) == 0, "||Z_2||^2 mismatch")
    require(sp.cancel(n_w22 - 3 * (d - 4) * (d - 3) / ((d - 2) * (d - 1))) == 0, "||W_22||^2 mismatch")
    require(sp.cancel(n_w222 - (d - 5) / (d - 2)) == 0, "||W_222||^2 mismatch")
    require(sp.cancel(n_w4 - 5 * (d - 3) * (d - 1) / ((d + 2) * (d + 4))) == 0, "||W_4||^2 mismatch")

    # Exact c intervals, binding irreps, and strict violation outside [c_-(D), c_+(D)].
    names = ["[0]", "[2]", "[2,2]", "[2,2,2]", "[4]"]
    expected = {
        7: (sp.Rational(-4, 1), sp.Rational(20, 3)),
        8: (sp.Rational(-36, 11), sp.Rational(8, 3)),
        9: (sp.Rational(-49, 36), sp.Rational(21, 20)),
        10: (sp.Rational(-32, 65), sp.Rational(32, 55)),
        11: (sp.Rational(0, 1), sp.Rational(3, 7)),
        12: (sp.Rational(20, 63), sp.Rational(5, 13)),
    }
    tiny = sp.Rational(1, 1000)
    for cap_d in range(7, 13):
        dv = cap_d - 1
        r_vals = [sp.Rational(vr4_exp[i].subs(d, dv)) for i in range(5)]
        g_vals = [sp.Rational(vg6_exp[i].subs(d, dv)) for i in range(5)]
        c_lo = max(r_vals[i] / g_vals[i] for i in range(5) if g_vals[i] < 0)
        c_hi = min(r_vals[i] / g_vals[i] for i in range(5) if g_vals[i] > 0)
        lo_bind = [names[i] for i in range(5) if g_vals[i] < 0 and r_vals[i] / g_vals[i] == c_lo]
        hi_bind = [names[i] for i in range(5) if g_vals[i] > 0 and r_vals[i] / g_vals[i] == c_hi]
        require((c_lo, c_hi) == expected[cap_d], f"interval mismatch at D={cap_d}")
        require(all(r_vals[i] - c_lo * g_vals[i] >= 0 for i in range(5)), f"c_lo fail D={cap_d}")
        require(all(r_vals[i] - c_hi * g_vals[i] >= 0 for i in range(5)), f"c_hi fail D={cap_d}")
        require(any(r_vals[i] - (c_lo - tiny) * g_vals[i] < 0 for i in range(5)), f"below c_lo D={cap_d}")
        require(any(r_vals[i] - (c_hi + tiny) * g_vals[i] < 0 for i in range(5)), f"above c_hi D={cap_d}")
        require(sp.Rational(c111.subs(d, dv)) > 0, f"c111 <= 0 at D={cap_d}")
        # Verify Casimir of every binding irrep is strictly distinct from all 4 other even spaces.
        cas = [0, 2 * dv, 4 * dv - 4, 6 * dv - 12, 4 * dv + 8]
        for i in range(5):
            if names[i] in lo_bind or names[i] in hi_bind:
                require(cas.count(cas[i]) == 1, f"Casimir collision for binding {names[i]} at D={cap_d}")
        if cap_d <= 10:
            require(c_lo < 0 < c_hi, f"0 not strictly inside at D={cap_d}")
            require(-c_hi >= 2 * c_lo and -c_lo <= 2 * c_hi, f"k=2 symmetric check failed at D={cap_d}")
        print(
            f"  D={cap_d:2d} (d={dv:2d}): r=({r_vals[0]}, {r_vals[1]}, {r_vals[2]}, 4, 1), "
            f"g=({g_vals[0]}, {g_vals[1]}, {g_vals[2]}, -1, 0), "
            f"c_111={sp.Rational(c111.subs(d, dv))}, c in [{c_lo}, {c_hi}] "
            f"(bind {','.join(lo_bind)} / {','.join(hi_bind)})"
        )

    # Check D >= 13 (d >= 12): r_2/g_2 - r_0/g_0 > 0 for all d >= 12.
    gap = sp.cancel(vr4_exp[1] / vg6_exp[1] - vr4_exp[0] / vg6_exp[0])
    gap_exp = d * (d - 1) * (d**3 - 10 * d**2 + 7 * d - 238) / (
        (d - 5) * (d - 4) * (d - 3) * (d + 2) * (d + 4)
    )
    require(sp.cancel(gap - gap_exp) == 0, "D>=13 gap formula mismatch")
    u = sp.Symbol("u")
    cubic_shifted = sp.Poly(sp.expand((d**3 - 10 * d**2 + 7 * d - 238).subs(d, 12 + u)), u, domain="ZZ")
    require(cubic_shifted.all_coeffs() == [1, 26, 199, 134], "D>=13 shifted cubic coeffs mismatch")
    require(all(cf > 0 for cf in cubic_shifted.all_coeffs()), "D>=13 cubic not strictly positive")

    # Verify exact CAR operators, Casimir identity, W_4, and non-factorized TT gravitons for all d = 6..10.
    for dv in (6, 7, 8, 9, 10):
        _verify_car_and_nonfactorized(dv)

    print("  PASS: CM-frame t_8, G, O(d) decomposition, Casimir, D>=13 obstruction, and CAR/TT (d=6..10).")


def _verify_car_and_nonfactorized(d: int) -> None:
    """Exact Fraction/Q[i] check of D, D*, B, C_2, P P*, W_4, and non-factorized TT states in R^d."""

    def wedge_op(a: int, tup: tuple[int, ...]):
        if a in tup:
            return None
        pos = sum(1 for x in tup if x < a)
        return (-1 if (pos % 2) else 1), tuple(sorted(tup + (a,)))

    def iota_op(a: int, tup: tuple[int, ...]):
        if a not in tup:
            return None
        pos = tup.index(a)
        return (-1 if (pos % 2) else 1), tup[:pos] + tup[pos + 1 :]

    def apply_pair(vec: dict, f1, f2) -> dict:
        out: dict = {}
        for (ti, tj), val in vec.items():
            for a in range(d):
                ri = f1(a, ti)
                rj = f2(a, tj)
                if ri is not None and rj is not None:
                    key = (ri[1], rj[1])
                    out[key] = out.get(key, Fraction(0)) + val * (ri[0] * rj[0])
        return {k: v for k, v in out.items() if v != 0}

    def apply_d(vec: dict) -> dict:
        return apply_pair(vec, iota_op, iota_op)

    def apply_dstar(vec: dict) -> dict:
        return apply_pair(vec, wedge_op, wedge_op)

    def apply_b(vec: dict) -> dict:
        return apply_pair(vec, wedge_op, iota_op)

    def apply_bstar(vec: dict) -> dict:
        return apply_pair(vec, iota_op, wedge_op)

    def vadd(v1: dict, v2: dict, scale: Fraction = Fraction(1)) -> dict:
        out = dict(v1)
        for k, v in v2.items():
            out[k] = out.get(k, Fraction(0)) + scale * v
        return {k: v for k, v in out.items() if v != 0}

    def vnorm2(v: dict) -> Fraction:
        return sum((val * val for val in v.values()), Fraction(0))

    # Witness state: T = diag(1, 1, 1, 0, ...), s0 = 1, L_3 = u_{012} x u_{012}.
    one = {((), ()): Fraction(1)}
    ds1 = apply_dstar(one)
    ds2 = apply_dstar(ds1)
    ds3 = apply_dstar(ds2)
    l3 = {((0, 1, 2), (0, 1, 2)): Fraction(1)}
    l2 = apply_d(l3)
    l1 = {k: v * Fraction(1, 2) for k, v in apply_d(l2).items()}
    require(l1 == {((0,), (0,)): Fraction(1), ((1,), (1,)): Fraction(1), ((2,), (2,)): Fraction(1)}, "L1 mismatch")
    require(apply_d(l1) == {((), ()): Fraction(3)}, "D(L1) != 3")

    z2 = vadd(l1, ds1, Fraction(-3, d))
    require(apply_d(z2) == {} and apply_b(z2) == {}, "Z2 not in ker D cap ker B")
    w22 = vadd(vadd(l2, ds2, Fraction(-3, d * (d - 1))), apply_dstar(z2), Fraction(-2, d - 2))
    require(apply_d(w22) == {} and apply_b(w22) == {}, "W22 not in ker D cap ker B")
    w222 = vadd(
        vadd(
            vadd(l3, ds3, Fraction(-1, d * (d - 1) * (d - 2))),
            apply_dstar(apply_dstar(z2)),
            Fraction(-1, (d - 2) * (d - 3)),
        ),
        apply_dstar(w22),
        Fraction(-1, d - 4),
    )
    require(apply_d(w222) == {} and apply_b(w222) == {}, "W222 not in ker D cap ker B")
    require(vnorm2(z2) == Fraction(3 * (d - 3), d), "||Z2||^2 CAR mismatch")
    require(vnorm2(w22) == Fraction(3 * (d - 4) * (d - 3), (d - 2) * (d - 1)), "||W22||^2 CAR mismatch")
    require(vnorm2(w222) == Fraction(d - 5, d - 2), "||W222||^2 CAR mismatch")

    # Verify [D, D*] = d - 2r, [B, D] = [B, D*] = 0, and C_2 = 2r(d+1-r) - 2 D*D - 2 B*B
    # on one representative of every S_d-orbit (overlap k = 0..r) of basis pairs in Lambda^r x Lambda^r.
    def m_ab_one(a: int, b: int, tup: tuple[int, ...]):
        res = []
        r1 = iota_op(b, tup)
        if r1 is not None:
            r2 = wedge_op(a, r1[1])
            if r2 is not None:
                res.append((r1[0] * r2[0], r2[1]))
        r1 = iota_op(a, tup)
        if r1 is not None:
            r2 = wedge_op(b, r1[1])
            if r2 is not None:
                res.append((-r1[0] * r2[0], r2[1]))
        return res

    def apply_mab(vec: dict, a: int, b: int) -> dict:
        out: dict = {}
        for (ti, tj), val in vec.items():
            for sgn, nti in m_ab_one(a, b, ti):
                out[(nti, tj)] = out.get((nti, tj), Fraction(0)) + val * sgn
            for sgn, ntj in m_ab_one(a, b, tj):
                out[(ti, ntj)] = out.get((ti, ntj), Fraction(0)) + val * sgn
        return {k: v for k, v in out.items() if v != 0}

    for r in (0, 1, 2, 3):
        for ov in range(r + 1):
            ti = tuple(range(r))
            tj = tuple(range(ov)) + tuple(range(r, 2 * r - ov))
            v = {(ti, tj): Fraction(1)}
            comm = vadd(apply_d(apply_dstar(v)), apply_dstar(apply_d(v)), Fraction(-1))
            require(comm == vadd({}, v, Fraction(d - 2 * r)), f"[D,D*] fail d={d}, r={r}, ov={ov}")
            require(apply_b(apply_d(v)) == apply_d(apply_b(v)), f"[B,D] fail d={d}, r={r}")
            require(apply_b(apply_dstar(v)) == apply_dstar(apply_b(v)), f"[B,D*] fail d={d}, r={r}")
            c2: dict = {}
            for a in range(d):
                for b in range(a + 1, d):
                    c2 = vadd(c2, apply_mab(apply_mab(v, a, b), a, b), Fraction(-1))
            rhs = vadd(
                vadd(vadd({}, v, Fraction(2 * r * (d + 1 - r))), apply_dstar(apply_d(v)), Fraction(-2)),
                apply_bstar(apply_b(v)),
                Fraction(-2),
            )
            require(c2 == rhs, f"Casimir identity fail d={d}, r={r}, ov={ov}")

    # Verify W_4 tracelessness and ||W_4||^2 explicitly on the witness state T = diag(1,1,1,0,...).
    td = [Fraction(1) if i < 3 else Fraction(0) for i in range(d)]
    zd = [td[i] - Fraction(3, d) for i in range(d)]
    c0_w4 = Fraction(5, d * (d + 2))
    c2_w4 = Fraction(5, 3 * (d + 4))
    w4_norm2 = Fraction(0)
    for i in range(d):
        tr_ii = Fraction(0)
        for j in range(d):
            if i == j:
                # (i,i,i,i): multiplicity 1
                val = td[i] * td[i] - 3 * c0_w4 - 6 * c2_w4 * zd[i]
                tr_ii += val
                w4_norm2 += val * val
            else:
                # (i,i,j,j), (i,j,i,j), (i,j,j,i): 3 positions per ordered pair (i != j)
                val = Fraction(1, 3) * td[i] * td[j] - c0_w4 - c2_w4 * (zd[i] + zd[j])
                tr_ii += val
                w4_norm2 += 3 * val * val
        require(tr_ii == 0, f"W_4 not traceless at d={d}, i={i}")
    require(w4_norm2 == Fraction(5 * (d - 3) * (d - 1), (d + 2) * (d + 4)), f"||W_4||^2 fail d={d}")

    # Check P P* = 3(d-3)(d+2)/(2d) on u_{012} in Lambda^3(R^d).
    def eps_iota(a: int, b: int, form: dict) -> dict:
        out: dict = {}
        for tup, val in form.items():
            r1 = iota_op(b, tup)
            if r1 is None:
                continue
            r2 = wedge_op(a, r1[1])
            if r2 is None:
                continue
            out[r2[1]] = out.get(r2[1], Fraction(0)) + val * (r1[0] * r2[0])
        return {k: v for k, v in out.items() if v != 0}

    b_form = {(0, 1, 2): Fraction(1)}
    pp_b: dict = {}
    for a in range(d):
        for b in range(d):
            qab = vadd(eps_iota(a, b, b_form), eps_iota(b, a, b_form))
            qab = {k: v * Fraction(1, 2) for k, v in qab.items()}
            if a == b:
                qab = vadd(qab, b_form, Fraction(-3, d))
            if qab:
                pp_b = vadd(pp_b, eps_iota(a, b, qab))
    require(pp_b == {(0, 1, 2): Fraction(3 * (d - 3) * (d + 2), 2 * d)}, "P P* mismatch")

    # Verify non-factorized real symmetric traceless graviton polarization tensors in exact Q[i],
    # plus direct 6x6 mixed-discriminant equality for G and 2x2 Gram PSD at c_-(D), c_+(D).
    half = Fraction(1, 2)

    def null_decomp_diag(i: int, j: int):
        vp = [Q0] * d
        vm = [Q0] * d
        vp[i], vp[j] = Q1, QI
        vm[i], vm[j] = Q1, (Fraction(0), Fraction(-1))
        return [((half, Fraction(0)), vp), ((half, Fraction(0)), vm)]

    def null_decomp_off(i: int, j: int):
        vp = [Q0] * d
        vm = [Q0] * d
        vp[i], vp[j] = Q1, QI
        vm[i], vm[j] = Q1, (Fraction(0), Fraction(-1))
        return [((Fraction(0), -half), vp), ((Fraction(0), half), vm)]

    def mat_diag(i: int, j: int) -> list[list[Fraction]]:
        m = [[Fraction(0)] * 6 for _ in range(6)]
        m[i][i] = Fraction(1)
        m[j][j] = Fraction(-1)
        return m

    def mat_off(i: int, j: int) -> list[list[Fraction]]:
        m = [[Fraction(0)] * 6 for _ in range(6)]
        m[i][j] = Fraction(1)
        m[j][i] = Fraction(1)
        return m

    def mat_unit(i: int) -> list[list[Fraction]]:
        m = [[Fraction(0)] * 6 for _ in range(6)]
        m[i][i] = Fraction(1)
        return m

    def mixed_disc_6(mats: list[list[list[Fraction]]]) -> Fraction:
        # delta^{a0..a5}_{b0..b5} prod_{k=0}^5 mats[k][a_k][b_k] on {0..5}.
        nz = [
            [(a, b, mt[a][b]) for a in range(6) for b in range(6) if mt[a][b] != 0]
            for mt in mats
        ]
        acc = Fraction(0)
        for a0, b0, v0 in nz[0]:
            for a1, b1, v1 in nz[1]:
                if a1 == a0 or b1 == b0:
                    continue
                for a2, b2, v2 in nz[2]:
                    if a2 in (a0, a1) or b2 in (b0, b1):
                        continue
                    for a3, b3, v3 in nz[3]:
                        if a3 in (a0, a1, a2) or b3 in (b0, b1, b2):
                            continue
                        for a4, b4, v4 in nz[4]:
                            if a4 in (a0, a1, a2, a3) or b4 in (b0, b1, b2, b3):
                                continue
                            for a5, b5, v5 in nz[5]:
                                if a5 in (a0, a1, a2, a3, a4) or b5 in (b0, b1, b2, b3, b4):
                                    continue
                                sgn = _perm_sign((a0, a1, a2, a3, a4, a5)) * _perm_sign((b0, b1, b2, b3, b4, b5))
                                acc += sgn * v0 * v1 * v2 * v3 * v4 * v5
        return acc

    def sdot(u: list[QGauss], v: list[QGauss]) -> QGauss:
        acc = Q0
        for k in range(d):
            acc = qadd(acc, qmul(u[k], v[k]))
        return acc

    def unit(i: int) -> list[QGauss]:
        v = [Q0] * d
        v[i] = Q1
        return v

    def pair_kernel(sa, sb) -> tuple[Fraction, Fraction]:
        na, h1a, h2a = sa
        nb, h1b, h2b = sb
        r4_sum = Q0
        g_sum = Q0
        inv16 = Fraction(1, 16)
        for c1, e1 in h1a:
            for c2, e2 in h2a:
                s0a = sdot(e1, e2)
                c12 = qmul(c1, c2)
                for c3, f1 in h1b:
                    for c4, f2 in h2b:
                        s0b = sdot(f1, f2)
                        wt = qmul(c12, qmul(c3, c4))
                        mm = [
                            [sdot(e1, f1), sdot(e1, f2), sdot(e1, nb)],
                            [sdot(e2, f1), sdot(e2, f2), sdot(e2, nb)],
                            [sdot(na, f1), sdot(na, f2), sdot(na, nb)],
                        ]
                        tt = qadd(
                            qscale(qadd(qmul(mm[0][0], mm[1][1]), qmul(mm[0][1], mm[1][0])), Fraction(2)),
                            qadd(
                                qscale(qmul(s0a, qmul(mm[2][0], mm[2][1])), Fraction(2)),
                                qadd(
                                    qscale(qmul(s0b, qmul(mm[0][2], mm[1][2])), Fraction(2)),
                                    qmul(qmul(s0a, s0b), qmul(mm[2][2], mm[2][2])),
                                ),
                            ),
                        )
                        aa = qdet(mm)
                        t8v = qadd(qsub(tt, qmul(s0a, s0b)), qscale(aa, Fraction(2)))
                        r4_sum = qadd(r4_sum, qscale(qmul(wt, qmul(t8v, t8v)), inv16))
                        g6 = [
                            [Q0, s0a, Q0, mm[0][0], mm[0][1], mm[0][2]],
                            [s0a, Q0, Q0, mm[1][0], mm[1][1], mm[1][2]],
                            [Q0, Q0, Q1, mm[2][0], mm[2][1], mm[2][2]],
                            [mm[0][0], mm[1][0], mm[2][0], Q0, s0b, Q0],
                            [mm[0][1], mm[1][1], mm[2][1], s0b, Q0, Q0],
                            [mm[0][2], mm[1][2], mm[2][2], Q0, Q0, Q1],
                        ]
                        g_sum = qadd(g_sum, qscale(qmul(wt, qdet(g6)), -inv16))
        require(r4_sum[1] == 0 and g_sum[1] == 0, "kernel not real on real TT states")
        return r4_sum[0], g_sum[0]

    st1 = (unit(2), null_decomp_diag(0, 1), null_decomp_diag(0, 3))
    st2 = (unit(4), null_decomp_off(1, 5), null_decomp_diag(3, 5))
    r11, g11 = pair_kernel(st1, st1)
    r12, g12 = pair_kernel(st1, st2)
    r22, g22 = pair_kernel(st2, st2)
    g12_direct = -Fraction(1, 16) * mixed_disc_6(
        [mat_diag(0, 1), mat_diag(0, 3), mat_unit(2), mat_off(1, 5), mat_diag(3, 5), mat_unit(4)]
    )
    require(g11 == 0 and g22 == 0 and g12 == g12_direct, "G mixed-discriminant mismatch (st1, st2)")

    st_a = (unit(2), null_decomp_diag(0, 1), null_decomp_diag(0, 1))
    st_b = (unit(4), null_decomp_diag(3, 5), null_decomp_diag(3, 5))
    raa, gaa_v = pair_kernel(st_a, st_a)
    rab, g_ab = pair_kernel(st_a, st_b)
    rbb, gbb_v = pair_kernel(st_b, st_b)
    g_ab_direct = -Fraction(1, 16) * mixed_disc_6(
        [mat_diag(0, 1), mat_diag(0, 1), mat_unit(2), mat_diag(3, 5), mat_diag(3, 5), mat_unit(4)]
    )
    require(gaa_v == 0 and gbb_v == 0 and g_ab == Fraction(-1, 4) and g_ab == g_ab_direct, "real TT G_ab mismatch")

    bounds = {
        6: (Fraction(-4, 1), Fraction(20, 3)),
        7: (Fraction(-36, 11), Fraction(8, 3)),
        8: (Fraction(-49, 36), Fraction(21, 20)),
        9: (Fraction(-32, 65), Fraction(32, 55)),
        10: (Fraction(0, 1), Fraction(3, 7)),
    }
    for cv in bounds[d]:
        for a, b, cc in (
            (r11 + cv * g11, r12 + cv * g12, r22 + cv * g22),
            (raa + cv * gaa_v, rab + cv * g_ab, rbb + cv * gbb_v),
        ):
            require(a >= 0 and cc >= 0 and a * cc - b * b >= 0, f"2x2 Gram not PSD at d={d}, c={cv}")


def _m_int(dv: int, jv: int, ellv: int, pv: int, rv: int) -> int:
    c_n = jv + 2 * ellv + 1
    two_b = 2 * jv + dv - 1
    q = pv + 1 - rv
    return -(
        2 * q * (2 * q + two_b - 2 - 2 * c_n)
        + c_n * (c_n + 2 - two_b)
        + rv * c_n * (4 * q + two_b - 1 - 2 * c_n)
    )


def _h_seq(dv: int, jv: int, ellv: int) -> list[Fraction]:
    hs = [Fraction(1)]
    for pv in range(1, ellv + 1):
        acc = Fraction(0)
        for rv in range(2, pv + 2):
            ar = Fraction(1 << (2 * rv - 1), fact_int(2 * rv))
            acc += ar * _m_int(dv, jv, ellv, pv, rv) * hs[pv + 1 - rv]
        hs.append(acc / (2 * pv * (2 * jv + 2 * pv + dv - 3)))
    return hs


def _build_first_exit_raw(m_expr: sp.Expr, j, ell, p, r, cap_d, cap_r, dv: int) -> sp.Expr:
    """Build P_D = 180 * Delta_ell * Delta_{ell-1} * Delta_{ell-2} * E_R / alpha_{R+1}."""

    def m_at(pv, rv):
        return m_expr.subs({cap_d: dv, p: pv, r: rv})

    def den_at(pv):
        return 2 * pv * (2 * j + 2 * pv + dv - 3)

    d1 = den_at(ell - 1)
    d2 = den_at(ell - 2)
    # Exact integer weights from alpha_2 = 1/3, alpha_3 = 2/45,
    # alpha_R / alpha_{R+1} = (R+1)(2R+1)/2, alpha_{R-1} / alpha_{R+1} = R(R+1)(2R-1)(2R+1)/4.
    require(180 * Fraction(1, 3) * Fraction(1, 2) == 30, "weight 30 mismatch")
    require(180 * Fraction(2, 45) * Fraction(1, 4) == 2, "weight 2 mismatch")
    require(180 * Fraction(1, 9) * Fraction(1, 4) == 5, "weight 5 mismatch")
    r_fac1 = (cap_r + 1) * (2 * cap_r + 1)
    r_fac2 = cap_r * (cap_r + 1) * (2 * cap_r - 1) * (2 * cap_r + 1)
    return sp.expand(
        180 * d1 * d2 * m_at(ell, cap_r + 1)
        + 30 * r_fac1 * d2 * m_at(ell, 2) * m_at(ell - 1, cap_r)
        + (2 * d1 * m_at(ell, 3) + 5 * m_at(ell, 2) * m_at(ell - 1, 2)) * r_fac2 * m_at(ell - 2, cap_r - 1)
    )


def _format_poly_terms(poly: sp.Poly) -> str:
    return ", ".join(f"{mon}:{int(cf)}" for mon, cf in poly.terms())


def check_4_bessel_recurrence_and_positivity() -> dict:
    print("[4] Self-contained Bessel recurrence proof of R_n^I positivity (D=8, 10, 11)")
    j, ell, p, r, cap_d, cap_r = sp.symbols("j ell p r D R", integer=True)
    c_n = j + 2 * ell + 1
    two_b = 2 * j + cap_d - 1
    q = p + 1 - r

    # 4a. Verify the Gegenbauer monomial-inversion telescoping identity symbolically.
    lam_s, k_s, m_s, r_s = sp.symbols("lam_s k_s m_s r_s")
    require(
        sp.expand(
            (r_s - m_s) * (lam_s + k_s - m_s)
            + m_s * (lam_s + k_s - r_s - m_s)
            - r_s * (lam_s + k_s - 2 * m_s)
        )
        == 0,
        "Gegenbauer telescoping identity failed",
    )

    # 4b. Verify the conjugated Bessel ODE purely algebraically (no simplify/evalf).
    #     For f = u * H with u = (sinh z / z)^c, phi = u'/u = c*(ch/sh - 1/z),
    #     phi' = c*(1 - ch^2/sh^2 + 1/z^2) = c*(-1/sh^2 + 1/z^2), u''/u = phi' + phi^2.
    z, sh, ch, c_sym, b_sym, h0, h1, h2 = sp.symbols("z sh ch c_sym b_sym h0 h1 h2")
    # Multiply (z f'' + (2b-1) f' - c^2 z f)/u by z * sh^2, using z*sh*phi = c*(z*ch - sh).
    a_phi = c_sym * (z * ch - sh)  # = z * sh * phi
    # z^2 * sh^2 * (phi' + phi^2) = c*(-z^2 + sh^2) + a_phi^2
    u2_scaled = c_sym * (sh**2 - z**2) + a_phi**2
    ode_lhs = (
        z**2 * sh**2 * h2
        + 2 * z * sh * a_phi * h1
        + u2_scaled * h0
        + (2 * b_sym - 1) * (z * sh**2 * h1 + sh * a_phi * h0)
        - c_sym**2 * z**2 * sh**2 * h0
    )
    ode_rhs = (
        sh**2 * (z**2 * h2 + (2 * b_sym - 1 - 2 * c_sym) * z * h1 + c_sym * (c_sym + 2 - 2 * b_sym) * h0)
        + z * sh * ch * (2 * c_sym * z * h1 + c_sym * (2 * b_sym - 1 - 2 * c_sym) * h0)
        + z**2 * c_sym * (c_sym - 1) * h0
    )
    ode_diff = sp.expand(sp.expand(ode_lhs - ode_rhs).subs(ch**2, 1 + sh**2))
    require(ode_diff == 0, "Conjugated Bessel ODE mismatch")
    # Also verify d/dz(c*(cosh z/sinh z - 1/z)) == c*(-1/sinh^2 z + 1/z^2) via quotient rule.
    phi_z = c_sym * (sp.cosh(z) / sp.sinh(z) - 1 / z)
    phi_diff = sp.expand(
        sp.expand(z**2 * sp.sinh(z) ** 2 * sp.diff(phi_z, z)).subs(sp.cosh(z) ** 2, 1 + sp.sinh(z) ** 2)
        - c_sym * (sp.sinh(z) ** 2 - z**2)
    )
    require(phi_diff == 0, "phi' identity mismatch")

    # Verify r=1 coefficient equals 2*p*(2*j + 2*p + D - 3).
    coeff_r = (
        2 * q * (2 * q - 1)
        + (two_b - 1 - 2 * c_n) * 2 * q
        + c_n * (c_n + 2 - two_b)
        + r * (4 * c_n * q + c_n * (two_b - 1 - 2 * c_n))
    )
    r1_lhs = sp.expand(coeff_r.subs(r, 1) + c_n * (c_n - 1))
    require(sp.expand(r1_lhs - 2 * p * (2 * j + 2 * p + cap_d - 3)) == 0, "r=1 LHS mismatch")
    m_expr = sp.expand(-coeff_r)

    # 4c. Verify positive bulk polynomials in nonnegative integer slack variables (J, X, Y, Q).
    x_s, y_s, q_s, j_s, t_s = sp.symbols("X Y Q J T", integer=True)
    bulk_polys = {}
    for dv, strip, exp_terms in ((8, 0, 19), (10, 1, 20), (11, 1, 20)):
        ms = sp.expand(
            m_expr.subs(
                {
                    cap_d: dv,
                    j: j_s,
                    r: y_s + 2,
                    p: q_s + y_s + 1,
                    ell: q_s + y_s + 1 + strip + x_s,
                }
            )
        )
        poly = sp.Poly(ms, j_s, x_s, y_s, q_s, domain="ZZ")
        require(len(poly.terms()) == exp_terms, f"bulk term count mismatch D={dv}")
        require(all(cf > 0 for cf in poly.coeffs()), f"bulk has nonpositive coeff D={dv}")
        c0 = int(poly.nth(0, 0, 0, 0))
        require(c0 > 0, f"bulk constant term <= 0 D={dv}")
        bulk_polys[(dv, strip)] = ms
        print(
            f"  Bulk D={dv:2d}, S={strip}: {len(poly.terms())} terms, all > 0, "
            f"min_coeff={min(poly.coeffs())}, const={c0}"
        )

    # 4d. Verify shallow closed forms ell = 1, 2 for D = 10 and D = 11.
    def h_shallow(dv: int, ellv: int) -> sp.Expr:
        hs = [sp.Integer(1)]
        for pv in range(1, ellv + 1):
            acc = sp.Integer(0)
            for rv in range(2, pv + 2):
                ar = sp.Rational(1 << (2 * rv - 1), fact_int(2 * rv))
                acc += ar * m_expr.subs({cap_d: dv, ell: ellv, p: pv, r: rv}) * hs[pv + 1 - rv]
            hs.append(sp.cancel(acc / (2 * pv * (2 * j + 2 * pv + dv - 3))))
        return hs[-1]

    require(sp.cancel(h_shallow(10, 1) - j * (j + 3) / (6 * (2 * j + 9))) == 0, "D=10 h_1 mismatch")
    require(
        sp.cancel(
            h_shallow(10, 2)
            - (j + 5) * (5 * j**3 + 53 * j**2 + 150 * j + 48) / (360 * (2 * j + 9) * (2 * j + 11))
        )
        == 0,
        "D=10 h_2 mismatch",
    )
    require(sp.cancel(h_shallow(11, 1) - (j - 1) * (j + 3) / (12 * (j + 5))) == 0, "D=11 h_1 mismatch")
    require(
        sp.cancel(h_shallow(11, 2) - (j + 5) * (5 * j**2 + 18 * j - 27) / (1440 * (j + 6))) == 0,
        "D=11 h_2 mismatch",
    )
    q_h2 = sp.Poly(sp.expand((5 * j**2 + 18 * j - 27).subs(j, 2 + t_s)), t_s, domain="ZZ")
    require(q_h2.all_coeffs() == [5, 38, 29], "D=11 h_2 shifted mismatch")

    # 4e. Verify 3-step first-exit polynomials E_R for D = 10 and D = 11.
    p10_raw = _build_first_exit_raw(m_expr, j, ell, p, r, cap_d, cap_r, 10)
    p10 = sp.Poly(
        sp.expand(p10_raw.subs({cap_r: 3 + y_s, ell: 3 + y_s + q_s, j: j_s})),
        j_s,
        y_s,
        q_s,
        domain="ZZ",
    )
    require(len(p10.terms()) == 182, "P_10 term count != 182")
    require(all(cf > 0 for cf in p10.coeffs()), "P_10 has nonpositive coeff")
    p10_c0 = int(p10.nth(0, 0, 0))
    require(p10_c0 > 0, "P_10(0,0,0) <= 0")
    print(
        f"  Exit D=10, S=3 (scale 180): P_10(J,Y,Q) has {len(p10.terms())} terms, all > 0, "
        f"total_deg={p10.total_degree()}, degs={p10.degree_list()}, "
        f"min_coeff={min(p10.coeffs())}, P_10(0,0,0)={p10_c0}"
    )

    p11_raw = _build_first_exit_raw(m_expr, j, ell, p, r, cap_d, cap_r, 11)
    p11_expr = sp.expand(p11_raw.subs({cap_r: 3 + y_s, ell: 3 + y_s + q_s, j: j_s}))
    p11_full = sp.Poly(p11_expr, j_s, y_s, q_s, domain="ZZ")
    negs_11 = [(mon, int(cf)) for mon, cf in p11_full.terms() if cf < 0]
    require(len(p11_full.terms()) == 182 and len(negs_11) == 9, "P_11 shape mismatch")
    require(all(mon[0] == 0 and mon[2] <= 2 for mon, _ in negs_11), "P_11 neg monomial outside J=0, Q<=2")
    print(
        f"  Exit D=11, S=3 (scale 180): P_11(J,Y,Q) has {len(p11_full.terms())} terms, "
        f"total_deg={p11_full.total_degree()}, degs={p11_full.degree_list()}, "
        f"9 negative terms: {negs_11}"
    )

    # Exact 5-piece partition of {(J, Y, Q) in Z_{>=0}^3 : J >= 1 or Y + Q >= 3}.
    # For J >= 1, P_11(1, 0, 0) == 0 (giving B_{8,1}^{11} == 0), while all 3 linear terms
    # and all 181 nonzero monomials are strictly positive, so P_11(1+J, Y, Q) > 0 for (J,Y,Q) != (0,0,0).
    p11_j1 = sp.Poly(sp.expand(p11_expr.subs(j_s, 1 + j_s)), j_s, y_s, q_s, domain="ZZ")
    p11_q3 = sp.Poly(sp.expand(p11_expr.subs({j_s: 0, q_s: 3 + q_s})), y_s, q_s, domain="ZZ")
    p11_u0 = sp.Poly(sp.expand(p11_expr.subs({j_s: 0, q_s: 0, y_s: 3 + t_s})), t_s, domain="ZZ")
    p11_u1 = sp.Poly(sp.expand(p11_expr.subs({j_s: 0, q_s: 1, y_s: 2 + t_s})), t_s, domain="ZZ")
    p11_u2 = sp.Poly(sp.expand(p11_expr.subs({j_s: 0, q_s: 2, y_s: 1 + t_s})), t_s, domain="ZZ")

    pieces = [
        ("J>=1: P_11(1+J, Y, Q)", p11_j1, (0, 0, 0), 181, True),
        ("J=0, Q>=3: P_11(0, Y, 3+Q)", p11_q3, (0, 0), 48, False),
        ("J=0, Q=0, Y>=3: P_11(0, 3+T, 0)", p11_u0, (0,), 11, False),
        ("J=0, Q=1, Y>=2: P_11(0, 2+T, 1)", p11_u1, (0,), 11, False),
        ("J=0, Q=2, Y>=1: P_11(0, 1+T, 2)", p11_u2, (0,), 11, False),
    ]
    for label, poly, zero_pt, exp_n, zero_const in pieces:
        require(len(poly.terms()) == exp_n, f"{label} term count {len(poly.terms())} != {exp_n}")
        require(all(cf > 0 for cf in poly.coeffs()), f"{label} has nonpositive coeff")
        c0 = int(poly.nth(*zero_pt))
        if zero_const:
            require(c0 == 0, f"{label} constant term {c0} != 0")
            lin = (int(poly.nth(1, 0, 0)), int(poly.nth(0, 1, 0)), int(poly.nth(0, 0, 1)))
            require(all(v > 0 for v in lin), f"{label} linear term <= 0: {lin}")
            print(
                f"  Exit D=11 [{label}]: {len(poly.terms())} nonzero terms, all > 0, "
                f"min={min(poly.coeffs())}, const=0, linear(J,Y,Q)={lin}"
            )
        else:
            require(c0 > 0, f"{label} constant term <= 0")
            print(
                f"  Exit D=11 [{label}]: {len(poly.terms())} terms, all > 0, "
                f"min={min(poly.coeffs())}, const={c0}"
            )

    # Verify _m_int matches m_expr and cross-check h_ell == sum_{R=3}^ell E_R h_{ell-R} in exact Fraction.
    def eval_terms_3(terms, jv: int, yv: int, qv: int) -> int:
        acc = 0
        for (a, b, c), cf in terms:
            acc += int(cf) * (jv**a) * (yv**b) * (qv**c)
        return acc

    for dv, terms in ((10, p10.terms()), (11, p11_full.terms())):
        for jv in (0, 1, 2):
            for ellv in (3, 4, 5, 6, 7):
                for rv in range(2, ellv + 2):
                    require(
                        _m_int(dv, jv, ellv, ellv, rv)
                        == int(m_expr.subs({cap_d: dv, j: jv, ell: ellv, p: ellv, r: rv})),
                        "_m_int != m_expr",
                    )
                hs = _h_seq(dv, jv, ellv)
                cden_v = 1
                for u_i in range(3):
                    pv = ellv - u_i
                    cden_v *= 2 * pv * (2 * jv + 2 * pv + dv - 3)
                rhs = Fraction(0)
                for rv in range(3, ellv + 1):
                    ar1 = Fraction(1 << (2 * rv + 1), fact_int(2 * rv + 2))
                    pv_int = eval_terms_3(terms, jv, rv - 3, ellv - rv)
                    er = ar1 * Fraction(pv_int, 180 * cden_v)
                    rhs += er * hs[ellv - rv]
                require(hs[ellv] == rhs, f"first-exit mismatch at D={dv}, j={jv}, ell={ellv}")

    # Verify exact relation B_{n,j}^D == P_{n,j}^D * h_ell for D = 8, 10, 11 and n = 1..12.
    for dv in (8, 10, 11):
        lam = Fraction(dv - 3, 2)
        for nv in range(1, 13):
            rn = _rn_coeffs(nv)
            bg = _gegenbauer_coeffs(rn, dv)
            for jv in range(nv):
                if (nv - 1 - jv) % 2 == 1:
                    require(bg[jv] == 0, f"parity zero failed D={dv}, n={nv}, j={jv}")
                    continue
                ellv = (nv - 1 - jv) // 2
                hs = _h_seq(dv, jv, ellv)
                poch_j = Fraction(1)
                for k in range(jv):
                    poch_j *= lam + k
                pref = Fraction(nv**jv, nv * (1 << (nv - 1 + jv))) / poch_j
                require(bg[jv] == pref * hs[ellv], f"B_nj != P_nj * h_ell at D={dv}, n={nv}, j={jv}")

    print("  PASS: ODE, bulk, shallow forms, first-exit identities, and B_{n,j}^D == P_{n,j}^D * h_ell (n<=12).")
    return {
        "bulk": bulk_polys,
        "p10": p10,
        "p11_j1": p11_j1,
        "p11_q3": p11_q3,
        "p11_u": (p11_u0, p11_u1, p11_u2),
    }


def _poly_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj != 0:
                out[i + j] += ai * bj
    return out


def _rn_coeffs(n: int) -> list[Fraction]:
    """Exact coefficients of R_n^I(x) = (1/n!) prod_{k=1}^{n-1} (n(x-1)/2 + k)."""
    p = [Fraction(1)]
    for k in range(1, n):
        p = _poly_mul(p, [Fraction(2 * k - n, 2), Fraction(n, 2)])
    inv_f = Fraction(1, fact_int(n))
    return [c * inv_f for c in p]


def _gegenbauer_coeffs(poly: list[Fraction], cap_d: int) -> list[Fraction]:
    """Expand sum c_k x^k in C_j^{(lambda)}(x), lambda = (D-3)/2, via exact inversion."""
    lam = Fraction(cap_d - 3, 2)
    deg = len(poly) - 1
    out = [Fraction(0)] * (deg + 1)
    facts = [fact_int(i) for i in range(deg + 2)]
    poch = [Fraction(1)] * (deg + 3)
    for i in range(1, deg + 3):
        poch[i] = poch[i - 1] * (lam + i - 1)
    for k, ck in enumerate(poly):
        if ck == 0:
            continue
        pref = ck * Fraction(facts[k], 1 << k)
        for m in range(k // 2 + 1):
            jv = k - 2 * m
            out[jv] += pref * (lam + jv) / (facts[m] * poch[k - m + 1])
    return out


def _reconstruct_from_gegenbauer(coeffs: list[Fraction], cap_d: int) -> list[Fraction]:
    """Reconstruct sum a_j C_j^{(lambda)}(x) using the 3-term recurrence."""
    lam = Fraction(cap_d - 3, 2)
    deg = len(coeffs) - 1
    out = [Fraction(0)] * (deg + 1)
    c_prev: list[Fraction] = []
    c_curr = [Fraction(1)]
    for jv in range(deg + 1):
        if jv == 1:
            c_prev, c_curr = c_curr, [Fraction(0), 2 * lam]
        elif jv >= 2:
            a = 2 * (jv + lam - 1) / jv
            b = (jv + 2 * lam - 2) / jv
            nxt = [Fraction(0)] * (jv + 1)
            for k, v in enumerate(c_curr):
                nxt[k + 1] += a * v
            for k, v in enumerate(c_prev):
                nxt[k] -= b * v
            c_prev, c_curr = c_curr, nxt
        aj = coeffs[jv]
        if aj != 0:
            for k, v in enumerate(c_curr):
                out[k] += aj * v
    return out


def check_5_closed_vs_exceptional_and_crosscheck() -> None:
    print("[5] Exact Gegenbauer coefficients of R_n^I and (R_n^I)^2 (D=7..11, n=1..14)")
    neg_open_11 = []
    neg_vals_11 = []
    zero_open_11 = []
    for n in range(1, 15):
        rn = _rn_coeffs(n)
        co = _gegenbauer_coeffs(rn, 11)
        require(_reconstruct_from_gegenbauer(co, 11) == rn, f"open recon failed n={n}")
        for jv, val in enumerate(co):
            if (n - 1 - jv) % 2 == 1:
                require(val == 0, f"D=11 open parity failed n={n}, j={jv}")
            elif val < 0:
                neg_open_11.append((n, jv))
                neg_vals_11.append(f"({n},{jv}): {val}")
            elif val == 0:
                zero_open_11.append((n, jv))
    require(
        neg_open_11 == [(3, 0), (5, 0), (6, 1), (7, 0), (9, 0), (11, 0)],
        f"unexpected D=11 open negatives: {neg_open_11}",
    )
    require(zero_open_11 == [(4, 1), (8, 1)], f"unexpected D=11 open zeros: {zero_open_11}")
    print(f"  D=11 open R_n^I negative (n, j) for n<=14: {', '.join(neg_vals_11)}")
    print(f"  D=11 open R_n^I parity-allowed zeros for n<=14: {zero_open_11}")

    # Verify (R_n^I)^2 in D=11 for all n = 1..14 (including the 6 exceptional levels),
    # and reconstruct every polynomial identically via the 3-term Gegenbauer recurrence.
    for n in range(1, 15):
        rn = _rn_coeffs(n)
        rn2 = _poly_mul(rn, rn)
        cc = _gegenbauer_coeffs(rn2, 11)
        require(_reconstruct_from_gegenbauer(cc, 11) == rn2, f"closed recon failed n={n}")
        for jv, val in enumerate(cc):
            if jv % 2 == 1:
                require(val == 0, f"closed odd spin nonzero n={n}, j={jv}")
            else:
                require(val > 0, f"closed coeff <= 0 at D=11, n={n}, j={jv}: {val}")
        if n in (3, 5, 6, 7, 9, 11):
            even_str = ", ".join(f"J={jv}: {cc[jv]}" for jv in range(0, len(cc), 2))
            print(f"  D=11 (R_{n}^I)^2 in C_J^(4): {even_str}")

    # Cross-check D = 7, 8, 9, 10 for n = 1..14 (both open and closed).
    for cap_d in (7, 8, 9, 10):
        for n in range(1, 15):
            rn = _rn_coeffs(n)
            co = _gegenbauer_coeffs(rn, cap_d)
            for jv, val in enumerate(co):
                if (n - 1 - jv) % 2 == 1:
                    require(val == 0, f"open parity failed D={cap_d}, n={n}, j={jv}")
                elif cap_d == 10 and n == 3 and jv == 0:
                    require(val == 0, "B_{3,0}^{10} != 0")
                else:
                    require(val > 0, f"open coeff <= 0 at D={cap_d}, n={n}, j={jv}")
            rn2 = _poly_mul(rn, rn)
            cc = _gegenbauer_coeffs(rn2, cap_d)
            for jv, val in enumerate(cc):
                if jv % 2 == 1:
                    require(val == 0, f"closed parity failed D={cap_d}, n={n}, j={jv}")
                else:
                    require(val > 0, f"closed coeff <= 0 at D={cap_d}, n={n}, j={jv}")

    # Negative sanity check: open R_3^I is negative at D=11, closed (R_4^I)^2 is negative at D=24 (J=4).
    require(_gegenbauer_coeffs(_rn_coeffs(3), 11)[0] == Fraction(-1, 240), "B_{3,0}^{11} != -1/240")
    r4 = _rn_coeffs(4)
    require(_gegenbauer_coeffs(_poly_mul(r4, r4), 24)[4] < 0, "sanity: (R_4^I)^2 at D=24 J=4 should be < 0")
    print("  PASS: All (R_n^I)^2 even-J coefficients strictly positive for D=7..11, n=1..14.")


def check_6_residues_low_energy_and_zeta3_bounds() -> None:
    print("[6] Low-energy expansion, residues, sum rules, and certified alpha_4' M^4 bounds")
    # 6a. Power-sum identities on s + t + u = 0 and low-energy expansion of F(s, t, u).
    s, t = sp.symbols("s t")
    u = -s - t
    z3, z5, z7 = sp.symbols("z3 z5 z7")
    sig2 = s**2 + t**2 + u**2
    sig3 = s * t * u
    require(sp.expand(s**3 + t**3 + u**3 - 3 * sig3) == 0, "p3 != 3 stu")
    require(sp.expand(s**5 + t**5 + u**5 - sp.Rational(5, 2) * sig3 * sig2) == 0, "p5 != (5/2) stu sig2")
    require(sp.expand(s**7 + t**7 + u**7 - sp.Rational(7, 4) * sig3 * sig2**2) == 0, "p7 != (7/4) stu sig2^2")
    # Exact truncated exponential: exp(L) - 1 = L + L^2/2 + O(eps^9) since L = O(eps^3).
    eps = sp.Symbol("eps")
    ell_ser = (
        2 * z3 * sig3 * eps**3
        + z5 * sig3 * sig2 * eps**5
        + sp.Rational(1, 2) * z7 * sig3 * sig2**2 * eps**7
    )
    exp_trunc = sp.Poly(sp.expand(ell_ser + sp.Rational(1, 2) * ell_ser**2), eps)
    h_minus_1 = sum(exp_trunc.nth(k) * eps**k for k in range(8))
    f_exp = 2 * z3 + z5 * sig2 * eps**2 + 2 * z3**2 * sig3 * eps**3 + sp.Rational(1, 2) * z7 * sig2**2 * eps**4
    require(sp.expand(h_minus_1 - sig3 * eps**3 * f_exp) == 0, "low-energy expansion of F mismatch")

    # 6b. Exact residue of V(s, t, u) at s = n for n = 1..6 via Gamma functional equation.
    x = sp.Symbol("x")
    for n in range(1, 7):
        tx = -sp.Rational(n, 2) * (1 - x)
        prod_pos = sp.Integer(1)
        prod_neg = sp.Integer(1)
        for k in range(1, n):
            prod_pos *= tx + k
            prod_neg *= -tx - k
        res_n = ((-1) ** (n + 1)) * prod_pos * prod_neg / sp.Integer(fact_int(n) ** 2)
        rn_c = _rn_coeffs(n)
        rn_poly = sum(sp.Rational(c.numerator, c.denominator) * x**i for i, c in enumerate(rn_c))
        require(sp.expand(res_n - rn_poly**2) == 0, f"V residue mismatch at n={n}")
        require(res_n.subs(x, 1) == sp.Rational(1, n * n), f"V residue at t=0 != 1/n^2 for n={n}")

    # 6c. Elementary certified rational enclosure of zeta(3) via the integral test (N = 2000):
    #     sum_{k=1}^N k^{-3} + 1/(2(N+1)^2) < zeta(3) < sum_{k=1}^N k^{-3} + 1/(2 N^2),
    #     width = (2N+1)/(2 N^2 (N+1)^2) < 13 / 10^11.
    #     Uses scaled exact integers with 10^18 fixed-point directed rounding.
    n_cut = 2000
    scale = 10**18
    lo_sum = 0
    hi_sum = 0
    for k in range(1, n_cut + 1):
        k3 = k * k * k
        q_k, r_k = divmod(scale, k3)
        lo_sum += q_k
        hi_sum += q_k + (1 if r_k else 0)
    z3_lo = Fraction(lo_sum, scale) + Fraction(1, 2 * (n_cut + 1) ** 2)
    z3_hi = Fraction(hi_sum, scale) + Fraction(1, 2 * n_cut**2)
    require(z3_lo < z3_hi, "zeta(3) enclosure inverted")
    require(z3_hi - z3_lo < Fraction(13, 10**11), "zeta(3) enclosure too wide")
    # Cross-check against Apery's alternating series (30 terms).
    ap_29 = Fraction(0)
    for k in range(1, 30):
        term = Fraction(5, 2 * k**3 * binom_int(2 * k, k))
        ap_29 += term if (k % 2 == 1) else -term
    ap_30 = ap_29 - Fraction(5, 2 * 30**3 * binom_int(60, 30))
    require(z3_lo < ap_30 < ap_29 < z3_hi, "Apery and integral-test enclosures disagree")

    def fmt_floor(fr: Fraction, digits: int = 6) -> str:
        p10 = 10**digits
        if fr < 0:
            q_v = ((-fr.numerator) * p10 + fr.denominator - 1) // fr.denominator
            return f"-{q_v // p10}.{q_v % p10:0{digits}d}"
        q_v = (fr.numerator * p10) // fr.denominator
        return f"{q_v // p10}.{q_v % p10:0{digits}d}"

    def fmt_ceil(fr: Fraction, digits: int = 6) -> str:
        p10 = 10**digits
        if fr < 0:
            q_v = ((-fr.numerator) * p10) // fr.denominator
            if q_v == 0:
                return f"0.{'0' * digits}"
            return f"-{q_v // p10}.{q_v % p10:0{digits}d}"
        q_v = (fr.numerator * p10 + fr.denominator - 1) // fr.denominator
        return f"{q_v // p10}.{q_v % p10:0{digits}d}"

    print(f"  Certified zeta(3) in [{fmt_floor(z3_lo, 8)}, {fmt_ceil(z3_hi, 8)}] (integral test, N={n_cut})")
    intervals = {
        7: (Fraction(-4, 1), Fraction(20, 3)),
        8: (Fraction(-36, 11), Fraction(8, 3)),
        9: (Fraction(-49, 36), Fraction(21, 20)),
        10: (Fraction(-32, 65), Fraction(32, 55)),
        11: (Fraction(0, 1), Fraction(3, 7)),
    }
    for cap_d, (c_lo, c_hi) in intervals.items():
        a_lo_coeff = 2 * c_lo
        a_hi_coeff = 2 * c_hi
        lo_l = a_lo_coeff * (z3_hi if a_lo_coeff < 0 else z3_lo)
        lo_u = a_lo_coeff * (z3_lo if a_lo_coeff < 0 else z3_hi)
        hi_l = a_hi_coeff * z3_lo
        hi_u = a_hi_coeff * z3_hi
        print(
            f"  D={cap_d:2d}: alpha_4' M^4 in [{a_lo_coeff}*zeta(3), {a_hi_coeff}*zeta(3)] "
            f"(lower in [{fmt_floor(lo_l)}, {fmt_ceil(lo_u)}], upper in [{fmt_floor(hi_l)}, {fmt_ceil(hi_u)}])"
        )
        if cap_d == 7:
            require(lo_l > -56 and hi_u < 56, "D=7 exceeds 2205.01495 bound 56")
        if cap_d == 10:
            require(lo_l > -25 and hi_u < 25, "D=10 exceeds 2205.01495 bound 25")

    # 6d. Family II k=2 maximal intervals and symmetric (lambda=1/2) intervals,
    #     plus symbolic verification of the optimal lambda = c_+ / (c_+ + k |c_-|).
    k_s, cp_s, cm_s = sp.symbols("k_s cp_s cm_s")
    lam_opt = cp_s / (cp_s + k_s * cm_s)
    require(sp.cancel((1 - lam_opt) * cp_s - lam_opt * k_s * cm_s) == 0, "Family II kappa_0 balance failed")
    for cap_d in (7, 8, 9, 10):
        c_lo, c_hi = intervals[cap_d]
        cm = -c_lo
        cp = c_hi
        k2_lo = -Fraction(7, 4) * (2 * cm * cp) / (cm + 2 * cp)
        k2_hi = Fraction(7, 4) * (2 * cp * cm) / (cp + 2 * cm)
        sym_lo = Fraction(7, 8) * c_lo
        sym_hi = Fraction(7, 8) * c_hi
        require(2 * c_lo < k2_lo < sym_lo < 0 < sym_hi < k2_hi < 2 * c_hi, f"k=2 ordering failed D={cap_d}")
        print(
            f"  D={cap_d:2d} Family II (k=2): sym [{sym_lo}, {sym_hi}]*zeta(3), "
            f"max [{k2_lo}, {k2_hi}]*zeta(3)"
        )

    # 6e. B_2 sum-rule sanity checks at p^2 = 1/2 (with exact tail bound C(2m,m)/4^m <= 1/sqrt(3m+1)):
    #     (i)  sum_{n>=1} (2n - 1/2) R_n(-1/2)^2 = 2 = 1/p^2;
    #     (ii) sum_{n>=1} (2n - 1/2)/(n(n - 1/2)) R_n(-1/2)^2 = F(0, -1/2, 1/2)
    #          = -(psi(1/2) + psi(3/2) - 2*psi(1)) / (1/2)^2 = -4*(2 - 4 ln 2) = 16 ln 2 - 8.
    m_ind = sp.Symbol("m_ind")
    require(
        sp.expand((2 * m_ind + 2) ** 2 * (3 * m_ind + 1) - (2 * m_ind + 1) ** 2 * (3 * m_ind + 4) - m_ind) == 0,
        "central binomial induction step failed",
    )
    ps_v = Fraction(0)
    ps_f = Fraction(0)
    n_sr = 30
    for n in range(1, n_sr + 1):
        m = n - 1
        cb = Fraction(binom_int(2 * m, m), 1 << (2 * m))
        require(cb * cb * (3 * m + 1) <= 1, "central binomial bound failed")
        rn = cb / n
        w_n = 2 * n - Fraction(1, 2)
        ps_v += w_n * rn * rn
        ps_f += (w_n / (n * (n - Fraction(1, 2)))) * rn * rn
    # For n >= 31: 3(n-1)+1 = 3n-2 > 2n, so (2n-1/2)*R_n^2 < 2n / (2n * n^2) = 1/n^2;
    # sum_{n>=31} 1/n^2 < 1/30; and for ps_f, divide by n(n-1/2) > (n-1)^2, tail < 1/(3*29^3).
    require(ps_v < 2 < ps_v + Fraction(1, n_sr), f"V B_2 sum rule mismatch: {ps_v}")
    # Exact enclosure of ln 2 = 2 * sum_{j>=0} 1/((2j+1) * 9^j * 3) (from ln((1+1/3)/(1-1/3))).
    ln2_lo = Fraction(0)
    for jv in range(12):
        ln2_lo += Fraction(2, (2 * jv + 1) * (3 ** (2 * jv + 1)))
    ln2_hi = ln2_lo + Fraction(2, 25 * (3**25)) * Fraction(9, 8)
    f_lo = 16 * ln2_lo - 8
    f_hi = 16 * ln2_hi - 8
    require(ps_f < f_hi and f_lo < ps_f + Fraction(1, 3 * (n_sr - 1) ** 3), "F B_2 sum rule mismatch")
    # Also exact finite B_2 check for V at p^2 = 1, 2, 3, 4: sum_{n=1}^m (2n - m) R_n(-m)^2 == 1/m.
    for mv in (1, 2, 3, 4):
        acc = Fraction(0)
        for n in range(1, mv + 1):
            prod = 1
            for k in range(1, n):
                prod *= -mv + k
            rn = Fraction(prod, fact_int(n))
            acc += (2 * n - mv) * rn * rn
        require(acc == Fraction(1, mv), f"finite B_2 sum failed at p^2={mv}")

    # 6f. Exact S_4 invariance of G_7 determinant under (34): det(P_34)^2 = 1.
    p34 = sp.eye(7)
    p34[2, 0] = -1
    p34[2, 1] = -1
    p34[2, 2] = -1
    p34[5, 5] = 0
    p34[6, 6] = 0
    p34[5, 6] = 1
    p34[6, 5] = 1
    require(p34.det() ** 2 == 1, "det(P_34)^2 != 1")

    # 6g. SO(d-1)-singlet averaged forward kernel consistency check.
    d = sp.Symbol("d")
    r0 = (d**3 - 18 * d**2 + 95 * d - 30) / (d * (d - 2) * (d + 2))
    r2 = 2 * (10 - d) * (d - 1) ** 2 / ((d - 3) * (d - 2) * (d + 4))
    k_avg_1 = sp.cancel(
        r0
        + r2 * ((d - 3) / (d - 1)) ** 2 * (1 - 1 / d)
        + ((d - 3) / (d + 1)) ** 2 * (1 - 6 / (d + 4) + 3 / ((d + 2) * (d + 4)))
    )
    require(sp.cancel(k_avg_1 - 32 / ((d - 2) * (d + 1))) == 0, "K_avg(1) mismatch")
    print("  PASS: Low-energy expansion, residues, sum rules, zeta(3) bounds, and dispersive checks.")


def check_7_print_certificate_polynomials(data: dict) -> None:
    """Print the exact bulk and first-exit certificate polynomials in full (untruncated)."""
    print("[7] Complete exact certificate polynomials (untruncated)")
    bulk = data["bulk"]
    print(f"  M_8(S=0)  = {bulk[(8, 0)]}")
    print(f"  M_10(S=1) = {bulk[(10, 1)]}")
    print(f"  M_11(S=1) = {bulk[(11, 1)]}")
    for qv, poly_u in enumerate(data["p11_u"]):
        require(all(cf > 0 for cf in poly_u.all_coeffs()), f"univariate Q={qv} failed")
        print(f"  P_11(0, {3 - qv}+T, {qv}) coeffs (T^{poly_u.degree()}..T^0): {poly_u.all_coeffs()}")
    p11_q3 = data["p11_q3"]
    p10 = data["p10"]
    p11_j1 = data["p11_j1"]
    print(f"  P_11(0, Y, 3+Q) terms (Y,Q):c [{len(p11_q3.terms())}]: {_format_poly_terms(p11_q3)}")
    print(f"  P_10(J, Y, Q) terms (J,Y,Q):c [{len(p10.terms())}]: {_format_poly_terms(p10)}")
    print(f"  P_11(1+J, Y, Q) terms (J,Y,Q):c [{len(p11_j1.terms())}]: {_format_poly_terms(p11_j1)}")
    print("  PASS: All certificate polynomials printed in full.")


def main() -> None:
    print("PC-7744 exact-arithmetic verification (sympy " + str(sp.__version__) + ")")
    check_1_local_module_and_s0_factorization()
    check_2_cubic_lovelock_contact()
    check_3_cm_frame_and_od_decomposition()
    data = check_4_bessel_recurrence_and_positivity()
    check_5_closed_vs_exceptional_and_crosscheck()
    check_6_residues_low_energy_and_zeta3_bounds()
    check_7_print_certificate_polynomials(data)
    print(f"ALL CHECKS PASSED ({_CHECK_COUNT} exact checks).")


if __name__ == "__main__":
    main()
