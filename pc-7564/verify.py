"""Standalone offline exact verification script for PC-7564.

Uses only exact integer, Fraction, SymPy rational/polynomial, and python-flint
(fmpz_mpoly, fmpz_mat, nmod_mat, fmpq, and certified arb) arithmetic.
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import flint
import sympy as sp

CHECK_COUNT = 0
Q = sp.Rational


def require(cond: object, msg: str) -> None:
    """Strict boolean check raising RuntimeError on any non-True input."""
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError(msg)
    CHECK_COUNT += 1


def arb_in_open(val: flint.arb, lo: flint.arb, hi: flint.arb, msg: str) -> None:
    """Verify val is strictly inside (lo, hi) with explicit finiteness guards."""
    require(bool(val.is_finite()), msg + " (val not finite)")
    require(bool(lo.is_finite()), msg + " (lo not finite)")
    require(bool(hi.is_finite()), msg + " (hi not finite)")
    require(bool(val > lo), msg + " (lower bound)")
    require(bool(val < hi), msg + " (upper bound)")


# ---------------------------------------------------------------------------
# Shared exact 5D Clifford algebra in Z[i] and Z (HOT conventions)
# eta = (+1, -1, -1, -1, -1), eps^{01234} = eps_{01234} = +1, gamma^{01234} = 1
# ---------------------------------------------------------------------------

ETA = (1, -1, -1, -1, -1)
EC = (-1, 1, 1, 1, 1)
EC6 = (-1, 1, 1, 1, 1, 1)
PAIRS = [(a, b) for a in range(5) for b in range(a + 1, 5)]
SYM_PAIRS = [(a, b) for a in range(5) for b in range(a, 5)]
PAIRS6 = [(a, b) for a in range(6) for b in range(a + 1, 6)]

Z0 = (0, 0)
Z1 = (1, 0)
ZI = (0, 1)
ZM1 = (-1, 0)
ZMI = (0, -1)


def gadd(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
    return (x[0] + y[0], x[1] + y[1])


def gmul(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def gsc(c: int, x: tuple[int, int]) -> tuple[int, int]:
    return (c * x[0], c * x[1])


def mm4(a, b):
    return [
        [
            (
                sum(a[i][k][0] * b[k][j][0] - a[i][k][1] * b[k][j][1] for k in range(4)),
                sum(a[i][k][0] * b[k][j][1] + a[i][k][1] * b[k][j][0] for k in range(4)),
            )
            for j in range(4)
        ]
        for i in range(4)
    ]


def ma4(a, b, s: int = 1):
    return [
        [(a[i][j][0] + s * b[i][j][0], a[i][j][1] + s * b[i][j][1]) for j in range(4)]
        for i in range(4)
    ]


def msc4(c: int, a):
    return [[(c * a[i][j][0], c * a[i][j][1]) for j in range(4)] for i in range(4)]


def mt4(a):
    return [[a[j][i] for j in range(4)] for i in range(4)]


def mtr4(a) -> tuple[int, int]:
    return (sum(a[i][i][0] for i in range(4)), sum(a[i][i][1] for i in range(4)))


def kron2(a, b):
    return [[gmul(a[i // 2][j // 2], b[i % 2][j % 2]) for j in range(4)] for i in range(4)]


def perm_sign(t: tuple[int, ...]) -> int:
    n = len(t)
    if len(set(t)) < n:
        return 0
    inv = 0
    for i in range(n):
        for j in range(i + 1, n):
            if t[i] > t[j]:
                inv += 1
    return -1 if (inv & 1) else 1


def eps5(a: int, b: int, c: int, d: int, e: int) -> int:
    return perm_sign((a, b, c, d, e))


EPS_LIST = [(p, perm_sign(p)) for p in itertools.permutations(range(5))]
I4 = [[Z1 if i == j else Z0 for j in range(4)] for i in range(4)]
O4 = [[Z0] * 4 for _ in range(4)]


def build_clifford():
    s1 = [[Z0, Z1], [Z1, Z0]]
    s2 = [[Z0, ZMI], [ZI, Z0]]
    s3 = [[Z1, Z0], [Z0, ZM1]]
    id2 = [[Z1, Z0], [Z0, Z1]]

    def s2i(a):
        return [[gmul(ZI, a[i][j]) for j in range(2)] for i in range(2)]

    gu_m = [
        kron2(s3, id2),
        kron2(s2i(s2), s1),
        kron2(s2i(s2), s2),
        kron2(s2i(s2), s3),
        kron2(s2i(s1), id2),
    ]
    pr = gu_m[0]
    for a in range(1, 5):
        pr = mm4(pr, gu_m[a])
    require(pr == I4, "gamma^{01234} = 1")
    for a in range(5):
        for b in range(5):
            ac = ma4(mm4(gu_m[a], gu_m[b]), mm4(gu_m[b], gu_m[a]))
            require(ac == msc4(2 * ETA[a] if a == b else 0, I4), "Clifford anticommutator")
    gd_m = [msc4(ETA[a], gu_m[a]) for a in range(5)]
    gd2_m = [[O4 if a == b else mm4(gd_m[a], gd_m[b]) for b in range(5)] for a in range(5)]

    cmat = kron2(id2, s2)
    require(mt4(cmat) == msc4(-1, cmat), "C^T = -C")
    for a in range(5):
        require(mm4(cmat, gu_m[a]) == mm4(mt4(gu_m[a]), cmat), "C gamma^a = (gamma^a)^T C")

    # Basis: 0 = I, 1..5 = gamma^a, 6..15 = gamma^{ab} (a < b)
    basis16 = [I4] + gu_m + [mm4(gu_m[a], gu_m[b]) for (a, b) in PAIRS]
    b_sgn = [mtr4(mm4(b, b))[0] // 4 for b in basis16]
    for i in range(16):
        for j in range(16):
            t = mtr4(mm4(basis16[i], basis16[j]))
            require(t == (4 * b_sgn[i] if i == j else 0, 0), "basis16 trace orthogonality")
    mul_k = [[0] * 16 for _ in range(16)]
    mul_s = [[0] * 16 for _ in range(16)]
    for i in range(16):
        for j in range(16):
            prod = mm4(basis16[i], basis16[j])
            found = 0
            for k in range(16):
                t = mtr4(mm4(prod, basis16[k]))
                if t != Z0:
                    require(t[1] == 0 and t[0] % 4 == 0, "real integer Clifford table")
                    mul_k[i][j] = k
                    mul_s[i][j] = (t[0] // 4) * b_sgn[k]
                    found += 1
            require(found == 1, "unique Clifford product")
    c_sym = [-1 if k < 6 else 1 for k in range(16)]
    for k in range(16):
        cb = mm4(cmat, basis16[k])
        require(mt4(cb) == msc4(c_sym[k], cb), "C-symmetry of basis16")
    rev_s = [-c_sym[k] for k in range(16)]

    def bm(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
        return (mul_k[x[0]][y[0]], x[1] * y[1] * mul_s[x[0]][y[0]])

    b_i = (0, 1)
    b_gu = [(1 + a, 1) for a in range(5)]
    b_gd = [(1 + a, ETA[a]) for a in range(5)]
    b_gu2 = [[(0, 0) if a == b else bm(b_gu[a], b_gu[b]) for b in range(5)] for a in range(5)]
    b_gd2 = [[(0, 0) if a == b else bm(b_gd[a], b_gd[b]) for b in range(5)] for a in range(5)]
    b_gd3 = {
        (a, b, c): bm(bm(b_gd[a], b_gd[b]), b_gd[c])
        for a in range(5)
        for b in range(5)
        for c in range(5)
        if len({a, b, c}) == 3
    }
    b_gu3 = {
        (a, b, c): bm(bm(b_gu[a], b_gu[b]), b_gu[c])
        for a in range(5)
        for b in range(5)
        for c in range(5)
        if len({a, b, c}) == 3
    }
    return dict(
        gu_m=gu_m, gd_m=gd_m, gd2_m=gd2_m, cmat=cmat, basis16=basis16,
        b_sgn=b_sgn, mul_k=mul_k, mul_s=mul_s, c_sym=c_sym, rev_s=rev_s,
        bm=bm, b_i=b_i, b_gu=b_gu, b_gd=b_gd, b_gu2=b_gu2, b_gd2=b_gd2,
        b_gd3=b_gd3, b_gu3=b_gu3,
    )


def make_cops(cl, zero):
    mul_k, mul_s, rev_s = cl["mul_k"], cl["mul_s"], cl["rev_s"]

    def cz():
        return [zero] * 16

    def cadd_b(out, bs, c):
        if bs[1] and c != zero:
            out[bs[0]] = out[bs[0]] + (c if bs[1] == 1 else -c)

    def cadd(a, b, s=1):
        if s == 1:
            return [a[k] + b[k] for k in range(16)]
        if s == -1:
            return [a[k] - b[k] for k in range(16)]
        return [a[k] + s * b[k] for k in range(16)]

    def clmul(bs, a, s=1):
        out = [zero] * 16
        i, si = bs
        if si == 0 or s == 0:
            return out
        sc = s * si
        for j in range(16):
            aj = a[j]
            if aj != zero:
                out[mul_k[i][j]] = out[mul_k[i][j]] + (sc * mul_s[i][j]) * aj
        return out

    def crmul(a, bs, s=1):
        out = [zero] * 16
        j, sj = bs
        if sj == 0 or s == 0:
            return out
        sc = s * sj
        for i in range(16):
            ai = a[i]
            if ai != zero:
                out[mul_k[i][j]] = out[mul_k[i][j]] + (sc * mul_s[i][j]) * ai
        return out

    def cmul(a, b):
        out = [zero] * 16
        for i in range(16):
            ai = a[i]
            if ai == zero:
                continue
            for j in range(16):
                bj = b[j]
                if bj != zero:
                    k = mul_k[i][j]
                    out[k] = out[k] + (ai * bj if mul_s[i][j] == 1 else -ai * bj)
        return out

    def crev(a):
        return [rev_s[k] * a[k] for k in range(16)]

    def canti(a):
        return [a[k] if k < 6 else zero for k in range(16)]

    def csym(a):
        return [a[k] if k >= 6 else zero for k in range(16)]

    return cz, cadd_b, cadd, clmul, crmul, cmul, crev, canti, csym


def build_weyl_and_schouten():
    biv_sym = [(p, q) for p in range(10) for q in range(p, 10)]

    def r_from_biv(vec):
        t = [[[[0] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
        for k, (p, q) in enumerate(biv_sym):
            val = vec[k]
            if not val:
                continue
            a, b = PAIRS[p]
            c, d = PAIRS[q]
            quads = ((a, b, c, d),) if p == q else ((a, b, c, d), (c, d, a, b))
            for x, y, z, w in quads:
                t[x][y][z][w] += val
                t[y][x][z][w] -= val
                t[x][y][w][z] -= val
                t[y][x][w][z] += val
        return t

    c_rows = []
    for k in range(55):
        v = [0] * 55
        v[k] = 1
        t = r_from_biv(v)
        col = [
            t[a][b][c][d] + t[a][c][d][b] + t[a][d][b][c]
            for a, b, c, d in itertools.combinations(range(5), 4)
        ]
        col += [sum(ETA[c] * t[a][c][c][b] for c in range(5)) for a, b in SYM_PAIRS]
        c_rows.append(col)
    wm = flint.fmpz_mat(20, 55, [c_rows[k][r] for r in range(20) for k in range(55)])
    ns, nul = wm.nullspace()
    require(int(nul) == 35, "5D Weyl basis dimension 35")
    weyl = [r_from_biv([int(ns[k, j]) for k in range(55)]) for j in range(35)]
    schouten = []
    for x, y in SYM_PAIRS:
        fd = [[0] * 5 for _ in range(5)]
        fd[x][y] = 1
        fd[y][x] = 1
        rd = [
            [
                [
                    [
                        -2 * (
                            (fd[a][c] * ETA[b] if b == d else 0)
                            - (fd[a][d] * ETA[b] if b == c else 0)
                            - (fd[b][c] * ETA[a] if a == d else 0)
                            + (fd[b][d] * ETA[a] if a == c else 0)
                        )
                        for d in range(5)
                    ]
                    for c in range(5)
                ]
                for b in range(5)
            ]
            for a in range(5)
        ]
        schouten.append(rd)
    return weyl, schouten


# ---------------------------------------------------------------------------
# Section 1: Off-shell 5D conformal SUGRA multiplets, BF lemma, compensator
# ---------------------------------------------------------------------------

def verify_sec1_multiplets(cl):
    bm = cl["bm"]
    b_i, b_gu, b_gd = cl["b_i"], cl["b_gu"], cl["b_gd"]
    b_gu2, b_gd2, b_gd3, b_gu3 = cl["b_gu2"], cl["b_gd2"], cl["b_gd3"], cl["b_gu3"]
    cz, cadd_b, cadd, clmul, crmul, cmul, crev, canti, csym = make_cops(cl, 0)

    # 1a. D_a S = 2i bar(e) g_a h, D_a K_b = eps_{abcde} v^{cd} K^e + 2 eta_{ab} i bar(e) h - 2i bar(e) g_{ab} h
    for a in range(5):
        for c, d in PAIRS:
            if a != c and a != d:
                m = cz()
                cadd_b(m, b_gd3[(a, c, d)], 1)
                require(canti(m) == cz(), "D_a S has no v term")
        for b in range(5):
            # h-part: 2 g_b g_a = 2 eta_{ab} I - 2 g_{ab}
            mh = cz()
            cadd_b(mh, bm(b_gd[b], b_gd[a]), 2)
            eh = cz()
            if a == b:
                cadd_b(eh, b_i, 2 * ETA[a])
            else:
                cadd_b(eh, b_gd2[a][b], -2)
            require(mh == eh, "D_a K_b eta part")
            # v-part for v_{cd}=1 (c<d): 2 g_b (-v^{cd} g_{acd})|_anti = 2 eps_{abcde} v^{cd} g^e
            for c, d in PAIRS:
                mv = cz()
                if a != c and a != d:
                    cadd_b(mv, bm(b_gd[b], b_gd3[(a, c, d)]), -2 * ETA[c] * ETA[d])
                ev = cz()
                for e in range(5):
                    sg = eps5(a, b, c, d, e)
                    if sg:
                        cadd_b(ev, b_gu[e], 2 * sg * ETA[c] * ETA[d])
                require(canti(mv) == ev, "D_a K_b v part")

    # 1b. Vector multiplet: delta Omega^i = -(1/4) g.F e^i - (1/2) g^a D_a M e^i + Y^i_j e^j - M h^i
    #   -2i bar(e) delta Omega = K^a D_a M + 2 M i bar(e) h
    #   -2i bar(e) g_b delta Omega = D_b(S M) - K^a F_{ab}
    for b in range(5):
        for c, d in PAIRS:
            # (-2) * (-(1/2)) g_b g^{cd}|_anti = -(d_b^d g^c - d_b^c g^d)
            m = cz()
            cadd_b(m, bm(b_gd[b], b_gu2[c][d]), 1)
            e = cz()
            if b == d:
                cadd_b(e, b_gu[c], -1)
            if b == c:
                cadd_b(e, b_gu[d], 1)
            require(canti(m) == e, "vector d_K Phi^V F term")
        for a in range(5):
            m = cz()
            cadd_b(m, bm(b_gd[b], b_gu[a]), 1)
            e = cz()
            if a == b:
                cadd_b(e, b_i, 1)
            require(canti(m) == e, "vector d_K Phi^V dM term")
        # Y term: g_b has csym == 0
        my = cz()
        cadd_b(my, b_gd[b], 1)
        require(csym(my) == cz(), "vector d_K Phi^V Y term vanishes")

    # 1c. Linear multiplet: delta phi^i = -g^a D_a L^{ij} e_j + (1/2) g^a e^i E_a + (1/2) e^i N
    #     + 2 g.v e_j L^{ij} - 6 L^{ij} h_j.
    #     Note: L^{ij} q_j = L^{ij} q^k eps_{kj} = -L^i_k q^k, so bar(e) M (L^{ij} q_j) = -L_{ij} (e^i C M q^j).
    #     Check -2i bar(e) g_{cde} delta phi == (d(-2 L.U) - iota_K H_4)_{cde}:
    #     1) E_a: -g_{cde} g^a|_anti = -eps_{abcde} g^b E^a
    #     2) N: g_{cde}|_anti = 0
    #     3) D_a L: (-2)(-1)(-1) g_{cde} g^a|_sym = -2 (d^a_c g_{de} + d^a_d g_{ec} + d^a_e g_{cd})
    #     4) L * v: (-2)(2)(-1) g_{cde} g^{pq}|_sym vs -4 * 3 (g_{[de} Mv_{c]})|_sym
    #     5) L * h: (-2)(-6)(-1) g_{cde} = -12 g_{cde} vs -2 * 2 * (g_{de} g_c + g_{ec} g_d + g_{cd} g_e)
    for c, d, e in itertools.combinations(range(5), 3):
        mn = cz()
        cadd_b(mn, b_gd3[(c, d, e)], 1)
        require(canti(mn) == cz(), "linear Psi^L N term vanishes")
        for a in range(5):
            me = cz()
            cadd_b(me, bm(b_gd3[(c, d, e)], b_gu[a]), -1)
            ee = cz()
            for b in range(5):
                sg = eps5(a, b, c, d, e)
                if sg:
                    cadd_b(ee, b_gu[b], -sg * ETA[a])
            require(canti(me) == ee, "linear Psi^L E term")
            ml = cz()
            cadd_b(ml, bm(b_gd3[(c, d, e)], b_gu[a]), -2)
            el = cz()
            for x, y, z in ((c, d, e), (d, e, c), (e, c, d)):
                if a == x:
                    cadd_b(el, b_gd2[y][z], -2)
            require(csym(ml) == el, "linear Psi^L DL term")
        for p, q in PAIRS:
            epq = ETA[p] * ETA[q]
            mv = cz()
            cadd_b(mv, bm(b_gd3[(c, d, e)], b_gu2[p][q]), 8)
            ev = cz()
            for x, y, z in ((c, d, e), (d, e, c), (e, c, d)):
                if x != p and x != q:
                    cadd_b(ev, bm(b_gd2[y][z], b_gd3[(x, p, q)]), 4 * epq)
            require(csym(mv) == csym(ev), "linear Psi^L L*v term")
        mh = cz()
        cadd_b(mh, b_gd3[(c, d, e)], -12)
        eh = cz()
        for x, y, z in ((c, d, e), (d, e, c), (e, c, d)):
            cadd_b(eh, bm(b_gd2[y][z], b_gd[x]), -4)
        require(mh == eh, "linear Psi^L L*eta term")

    # 1d. Master BF lemma deg-4 (dual upper-index vector a):
    #     -i M bar(e) g^a delta phi + 2i L_{ij} bar(e)^i g^a delta Omega^j
    #     == -D_b(M (L.U)^{ab}) - (Y.L + (1/2) M N) K^a - (1/2) S M E^a + (1/4) eps^{abcde} F_{bc} (L.U)_{de}
    #     With NW-SE eps^{12} = eps_{12} = 1, K^a = b_{10} - b_{01} = -2 b_{01}, so
    #     i e^i C g^a e^k = -(1/2) eps^{ik} K^a, and L_{0j} Y^j_1 - L_{1j} Y^j_0 = Y^{ij} L_{ij}.
    l00, l01, l11, y00, y01, y11 = sp.symbols("l00 l01 l11 y00 y01 y11")
    ld = [[l11, -l01], [-l01, l00]]
    ym = [[-y01, y00], [-y11, y01]]
    ly_contr = sp.expand(2 * Q(-1, 2) * (
        sum(ld[0][j] * ym[j][1] for j in range(2))
        - sum(ld[1][j] * ym[j][0] for j in range(2))
    ))
    yl_dot = l00 * y11 + l11 * y00 - 2 * l01 * y01
    require(sp.expand(ly_contr + yl_dot) == 0, "BF lemma SU(2) Y.L contraction")
    # Also check L_{ij} T^j_k (i e^i C e^k) for W_I^{F^4} and compensator Lam_U
    for a in range(5):
        # M * E_b: -(1/2) g^a g^b|_anti = -(1/2) eta^{ab} I
        # M * D_b L: (-1)(-1)(-1) g^a g^b|_sym = -g^{ab} (matches -D_b L U^{ab})
        for b in range(5):
            m = cz()
            cadd_b(m, bm(b_gu[a], b_gu[b]), -1)
            ea = cz()
            if a == b:
                cadd_b(ea, b_i, -ETA[a])
            es = cz()
            if a != b:
                cadd_b(es, b_gu2[a][b], -1)
            require(canti(m) == ea and csym(m) == es, "BF lemma E and DL terms")
        # M * L * v (for v_{pq}=1): (-1)(2)(-1) * 2 g^a g^{pq}|_sym vs -2 sum_b g^{ab} (-epq g_{bpq})|_sym
        for p, q in PAIRS:
            epq = ETA[p] * ETA[q]
            mv = cz()
            cadd_b(mv, bm(b_gu[a], b_gu2[p][q]), 4)
            ev = cz()
            for b in range(5):
                if b != a and b != p and b != q:
                    cadd_b(ev, bm(b_gu2[a][b], b_gd3[(b, p, q)]), 2 * epq)
            require(csym(mv) == csym(ev), "BF lemma M*L*v term")
        # M * L * h: (-1)(-6)(-1) g^a from delta phi plus (+2)(-1) g^a from delta Omega = -8 g^a
        mh_rhs = cz()
        for b in range(5):
            if b != a:
                cadd_b(mh_rhs, bm(b_gu2[a][b], b_gd[b]), -2)
        mh_lhs = cz()
        cadd_b(mh_lhs, b_gu[a], -6 - 2)
        require(mh_lhs == mh_rhs, "BF lemma M*L*eta term")
        # F_{pq} * L: (+2)(-(1/2)) g^a g^{pq}|_sym = +eps^{apqde} g_{de} (summed over d < e)
        for p, q in PAIRS:
            mf = cz()
            cadd_b(mf, bm(b_gu[a], b_gu2[p][q]), -1)
            ef = cz()
            for d, e in PAIRS:
                sg = eps5(a, p, q, d, e)
                if sg:
                    cadd_b(ef, b_gd2[d][e], sg)
            require(csym(mf) == ef, "BF lemma F*L term")

    # 1e. L(V) deg-2: +2i f_I bar(e) g_{ab} delta Omega^I
    #     == (d(f K^flat) - iota_K Sigma_3^V + 2 L.U + f_I S F^I)_{ab} (using f_I M^I = 2 f)
    for a, b in PAIRS:
        for p, q in PAIRS:
            epq = ETA[p] * ETA[q]
            # F_{pq}: (+2)(-(1/2)) g_{ab} g^{pq}|_anti = +delta_{ab,pq} I - eps_{abcpq} epq g^c
            mf = cz()
            cadd_b(mf, bm(b_gd2[a][b], b_gu2[p][q]), -1)
            ef = cz()
            if (a, b) == (p, q):
                cadd_b(ef, b_i, 1)
            for c in range(5):
                sg = eps5(a, b, c, p, q)
                if sg:
                    cadd_b(ef, b_gu[c], -sg * epq)
            require(canti(mf) == ef, "L(V) deg-2 F term")
        for c in range(5):
            # D_c M: (+2)(-(1/2)) g_{ab} g^c|_anti = d_a^c g_b - d_b^c g_a
            md = cz()
            cadd_b(md, bm(b_gd2[a][b], b_gu[c]), -1)
            ed = cz()
            if c == a:
                cadd_b(ed, b_gd[b], 1)
            if c == b:
                cadd_b(ed, b_gd[a], -1)
            require(canti(md) == ed, "L(V) deg-2 dM term")

    # 1f. Exact 16-spinor-variable polynomial checks (fmpz_mpoly) for Fierz, BF, L(V),
    #     compensator, delta phi(V_I), W_I^{F^4}, and Sigma_1^W with compensator.
    ctx16 = flint.fmpz_mpoly_ctx.get(
        [f"e{i}{a}" for i in range(2) for a in range(4)]
        + [f"h{i}{a}" for i in range(2) for a in range(4)],
        "lex",
    )
    gs = ctx16.gens()
    p0 = ctx16.constant(0)
    cmat, gu_m, gd_m, gd2_m = cl["cmat"], cl["gu_m"], cl["gd_m"], cl["gd2_m"]

    def pbil(u, m, v):
        cm = mm4(cmat, m)
        re_p, im_p = p0, p0
        for r in range(4):
            for c in range(4):
                ar, ai = cm[r][c]
                if ai:
                    re_p = re_p - ai * u[r] * v[c]
                if ar:
                    im_p = im_p + ar * u[r] * v[c]
        return (re_p, im_p)

    def pmul(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def padd(x, y, s: int = 1):
        return (x[0] + s * y[0], x[1] + s * y[1])

    def pnwse(pu, m, lu):
        return padd(pbil(pu[1], m, lu[0]), pbil(pu[0], m, lu[1]), -1)

    def pmat(pu, m, lu):
        return [[pbil(pu[i], m, lu[j]) for j in range(2)] for i in range(2)]

    def psu2(a, b):
        r = padd(pmul(a[0][0], b[1][1]), pmul(a[1][1], b[0][0]))
        r = padd(r, pmul(a[0][1], b[1][0]), -1)
        return padd(r, pmul(a[1][0], b[0][1]), -1)

    eu = [gs[0:4], gs[4:8]]
    hu = [gs[8:12], gs[12:16]]
    s_p = pnwse(eu, I4, eu)
    ku_p = [pnwse(eu, gu_m[a], eu) for a in range(5)]
    kd_p = [(ETA[a] * ku_p[a][0], ETA[a] * ku_p[a][1]) for a in range(5)]
    z_p = pnwse(eu, I4, hu)

    # K^2 == S^2, iota_K U == 0, iota_K (*U) == -S U
    k2 = (p0, p0)
    for a in range(5):
        k2 = padd(k2, pmul(ku_p[a], kd_p[a]))
    require(padd(k2, pmul(s_p, s_p), -1) == (p0, p0), "Fierz K^2 = S^2")
    u_p = [[pmat(eu, gd2_m[a][b], eu) for b in range(5)] for a in range(5)]
    for b in range(5):
        for i in range(2):
            for j in range(2):
                acc = (p0, p0)
                for a in range(5):
                    acc = padd(acc, pmul(ku_p[a], u_p[a][b][i][j]))
                require(acc == (p0, p0), "Fierz iota_K U = 0")
    for a, b in PAIRS:
        for i in range(2):
            for j in range(2):
                acc = (p0, p0)
                for x, y, c, d, e in [t for t, _ in EPS_LIST if t[0] == a and t[1] == b]:
                    sg = eps5(x, y, c, d, e)
                    acc = padd(acc, pmul(ku_p[c], u_p[d][e][i][j]), sg * ETA[d] * ETA[e])
                require(padd(acc, pmul(s_p, u_p[a][b][i][j]), 2) == (p0, p0), "Fierz iota_K(*U) = -S U")

    # Verify (S, K^0..K^4) are linearly equivalent to the 6 Plucker coordinates of span(e^1, e^2)
    # so (S, K) = 0 iff e^1, e^2 are linearly dependent; since K^2 = S^2, K = 0 iff (S, K) = 0.
    pl_pairs = [(r, c) for r in range(4) for c in range(r + 1, 4)]
    pl_mat = []
    for m in [I4] + gu_m:
        cm = mm4(cmat, m)
        pl_mat.append([cm[r][c][0] + sp.I * cm[r][c][1] for (r, c) in pl_pairs])
    require(sp.Matrix(pl_mat).rank() == 6, "Plucker map (S, K) has full rank 6")

    # Verify exact NW-SE SU(2) identity K^a = -2 i e^0 C g^a e^1 and S = -2 i e^0 C e^1,
    # and +2 L_{ij} Y^j_k (i e^i C g^a e^k) = -(Y.L) K^a, plus W_I^{F^4} contraction.
    for a in range(5):
        require(padd(ku_p[a], pbil(eu[0], gu_m[a], eu[1]), 2) == (p0, p0), "K^a = -2 i e^0 C g^a e^1")
    require(padd(s_p, pbil(eu[0], I4, eu[1]), 2) == (p0, p0), "S = -2 i e^0 C e^1")
    lu = [[l00, l01], [l01, l11]]
    eps_d = [[0, 1], [-1, 0]]
    # Verify bar(e) (L^{kj} q_j) = -L_{im} (e^i q^m) and bar(e) (Y^k_m q^m) = +Y_{im} (e^i q^m)
    for i in range(2):
        for m_i in range(2):
            c_l = sum(eps_d[k][i] * lu[k][j] * eps_d[m_i][j] for k in range(2) for j in range(2))
            require(sp.expand(c_l + ld[i][m_i]) == 0, "NW-SE L^{kj} q_j contraction")
    # For W_I^{F^4}: 2i bar(e) (-2 m L^{kj} (T e)_j) = +4 m L_{ij} T^j_k (i e^i C e^k) = -2 m (L.T) S
    w_contr = sp.expand(4 * Q(-1, 2) * (
        sum(ld[0][j] * ym[j][1] for j in range(2))
        - sum(ld[1][j] * ym[j][0] for j in range(2))
    ))
    require(sp.expand(w_contr + 2 * yl_dot) == 0, "W_I^{F^4} 2i bar(e) delta phi = K.E + S(N - 2 m T.L)")

    # 1g. FI-gauged compensator: 3 eta^i = g.v e^i + m T^i_j e^j (T^{ij} sym, T^{ij} T_{ij} = 2)
    #     Check T^i_k T^k_j = -delta^i_j for T^{ij} = delta^{ij} (and any T with T.T = 2)
    t00, t01, t11 = sp.symbols("t00 t01 t11")
    tm = sp.Matrix([[-t01, t00], [-t11, t01]])
    tt = 2 * (t00 * t11 - t01 * t01)
    require(sp.expand(tm * tm + Q(1, 2) * tt * sp.eye(2)) == sp.zeros(2, 2), "T^2 = -(T.T/2) I_2")
    # Lam_U^{ij} = 2i e^i g.v e^j - 6i e^{(i} eta^{j)} = -2 m (i e^{(i} T^{j)}_k e^k) = +S m T^{ij}
    tu = [[t00, t01], [t01, t11]]
    eps_u = [[0, 1], [-1, 0]]
    for i in range(2):
        for j in range(2):
            # -m * (T^j_k * (-1/2 eps^{ik}) + T^i_k * (-1/2 eps^{jk})) = +m T^{ij}
            val = -sum(tm[j, k] * Q(-1, 2) * eps_u[i][k] + tm[i, k] * Q(-1, 2) * eps_u[j][k] for k in range(2))
            require(sp.expand(val - tu[i][j]) == 0, "compensator Lam_U = +S m T^{ij}")
    # delta phi(V_I) = 0 for L^{ij} = 2 P_I T^{ij}, E = 0, N = 8 m P_I:
    #   (1/2) N e^i + 2 g.v e_j L^{ij} - 6 L^{ij} eta_j = 4 m P_I e^i - 4 m P_I T^{ij} (T e)_j
    #   = 4 m P_I (e^i + T^i_k T^k_l e^l) = 4 m P_I (1 - T.T/2) e^i = 0 when T.T = 2.
    # Also verify bar(T e) M q = -bar(e) M (T q) and delta phi(V_I) = 0 at T.T = 2:
    for i in range(2):
        for j in range(2):
            lhs_t = sum(tm[k, i] * eps_d[j][k] for k in range(2))
            rhs_t = -sum(eps_d[k][i] * tm[k, j] for k in range(2))
            require(sp.expand(lhs_t - rhs_t) == 0, "NW-SE bar(T e) q = -bar(e)(T q)")
            dphi_ij = (4 if i == j else 0) - 4 * sum(tu[i][k] * tm[l, j] * eps_d[l][k] for k in range(2) for l in range(2))
            require(sp.expand(dphi_ij - (4 - 2 * tt) * (1 if i == j else 0)) == 0, "delta phi(V_I) = 0 at T.T = 2")
    # Check D_a K_b and Sigma_1^W with compensator over Z[v_0..v_9].
    ctx_v = flint.fmpz_mpoly_ctx.get([f"v{k}" for k in range(10)], "lex")
    v0 = ctx_v.constant(0)
    vg = ctx_v.gens()
    czv, cadd_bv, caddv, clmulv, crmulv, cmulv, crevv, cantiv, csymv = make_cops(cl, v0)
    vd = [[v0] * 5 for _ in range(5)]
    for k, (a, b) in enumerate(PAIRS):
        vd[a][b] = vg[k]
        vd[b][a] = -vg[k]
    vu = [[ETA[a] * ETA[b] * vd[a][b] for b in range(5)] for a in range(5)]
    gv = czv()
    for a, b in PAIRS:
        cadd_bv(gv, b_gu2[a][b], 2 * vd[a][b])
    v2 = sum((vd[a][b] * vu[a][b] for a in range(5) for b in range(5)), v0)
    evv = [v0] * 5
    for (a, b, c, d, e), sg in EPS_LIST:
        evv[a] = evv[a] + sg * vu[b][c] * vu[d][e]
    # 3 * D_a K_b (v-part): 3 eps_{abcde} v^{cd} g^e - 2 (g_{ab} gv)|_anti == 4 v_{ab} I + eps_{abcde} v^{cd} g^e
    for a, b in PAIRS:
        lhs = czv()
        rhs = czv()
        for x, y, c, d, e in [t for t, _ in EPS_LIST if t[0] == a and t[1] == b]:
            sg = eps5(x, y, c, d, e)
            cadd_bv(lhs, b_gu[e], 3 * sg * vu[c][d])
            cadd_bv(rhs, b_gu[e], sg * vu[c][d])
        lhs = caddv(lhs, cantiv(clmulv(b_gd2[a][b], gv, -2)))
        cadd_bv(rhs, b_i, 4 * vd[a][b])
        require(lhs == rhs, "compensator D_a K_b v-part")
    # 9 * Sigma_1^W with 3 eta = gv e + m T e (note bar(T e) M q = -bar(e) M (T q), so bar(T e) M (T e) = -bar(e) M (T^2 e) = +bar(e) M e):
    #   m^2 part: 4 g_a (matches 4/9 m^2 K_a)
    #   m*v part (triplet): 4 (gv^rev g_a - g_a gv) + 12 g_{abc} v^{bc} == -2 eps_{abcde} g^{bc} v^{de}
    #   v^2 part (singlet): 4 gv^rev g_a gv + 12 (g_{abc} v^{bc}) gv + 6 v^2 g_a + 12 v_{ab} v^{bc} g_c - 12 evv_a I
    #                       == -10 v^2 g_a - 4 v_{ab} v^{bc} g_c - 4 evv_a I
    for a in range(5):
        g3v = czv()
        for b, c in PAIRS:
            if a != b and a != c:
                cadd_bv(g3v, b_gd3[(a, b, c)], 2 * vu[b][c])
        mv_lhs = csymv(caddv(caddv(crmulv(crevv(gv), b_gd[a], 4), clmulv(b_gd[a], gv, -4)), g3v, 12))
        mv_rhs = czv()
        for x, b, c, d, e in [t for t, _ in EPS_LIST if t[0] == a]:
            sg = eps5(x, b, c, d, e)
            cadd_bv(mv_rhs, b_gu2[b][c], -2 * sg * vu[d][e])
        require(mv_lhs == mv_rhs, "compensator Sigma_1^W m*v part")

        v2_lhs = caddv(cmulv(crmulv(crevv(gv), b_gd[a], 4), gv), cmulv(g3v, gv), 12)
        cadd_bv(v2_lhs, b_gd[a], 6 * v2)
        for b in range(5):
            for c in range(5):
                if vd[a][b] != v0 and vu[b][c] != v0:
                    cadd_bv(v2_lhs, b_gd[c], 12 * vd[a][b] * vu[b][c])
        cadd_bv(v2_lhs, b_i, -12 * evv[a])
        v2_rhs = czv()
        cadd_bv(v2_rhs, b_gd[a], -10 * v2)
        for b in range(5):
            for c in range(5):
                if vd[a][b] != v0 and vu[b][c] != v0:
                    cadd_bv(v2_rhs, b_gd[c], -4 * vd[a][b] * vu[b][c])
        cadd_bv(v2_rhs, b_i, -4 * evv[a])
        require(cantiv(v2_lhs) == v2_rhs, "compensator Sigma_1^W v^2 part")

    # 1h. 2-derivative Phi_3^{(0)} = -*dK^flat - 3 S *(X_I F^I) (F^I ^ K^flat cancels)
    fac = Fraction(4, 3) / Fraction(-2, 3)
    c_dk = fac / 2
    c_sxf = (-fac * Fraction(4, 3) + Fraction(4, 3)) * Fraction(-3, 4)
    c_xfk = (-2 * fac * Fraction(1, 3) - Fraction(4, 3)) * Fraction(-3, 4)
    require(c_dk == -1 and c_sxf == -3 and c_xfk == 0, "2d Phi_3^{(0)} Komar reduction")

    # Return spinor/v objects for Section 2 deg-0 and deg-2
    print("SEC 1 PASS: HOT Clifford, Fierz, Plucker rank 6, multiplets, BF, L(V), compensator, 2d Phi_3")
    return dict(
        p0=p0, pbil=pbil, pmul=pmul, padd=padd, pnwse=pnwse, pmat=pmat, psu2=psu2,
        eu=eu, hu=hu, s_p=s_p, ku_p=ku_p, kd_p=kd_p, k2=k2, z_p=z_p, u_p=u_p,
        ctx_v=ctx_v, v0=v0, vd=vd, vu=vu, gv=gv, v2=v2, evv=evv,
    )


# ---------------------------------------------------------------------------
# Section 2: HOT L[W^2] exact polynomial proof (deg-4, deg-0, deg-2)
# ---------------------------------------------------------------------------

def verify_sec2_weyl_squared(cl, s1):
    weyl, schouten = build_weyl_and_schouten()

    # 2a. C_{ab} ^ C^{ab} == R_{ab} ^ R^{ab}: check eps^{abcde} A_{bc fg} B_{de}^{fg} == 0
    #     for all (Weyl, Schouten) and (Schouten, Schouten) pairs.
    def wedge_rr_zero(ta, tb) -> bool:
        for a in range(5):
            tot = 0
            for x, b, c, d, e in [p for p, _ in EPS_LIST if p[0] == a]:
                sg = eps5(x, b, c, d, e)
                s = 0
                for f, g in PAIRS:
                    v1 = ta[b][c][f][g]
                    if v1:
                        s += v1 * tb[d][e][f][g] * ETA[f] * ETA[g]
                tot += sg * s
            if tot != 0:
                return False
        return True

    for i, sa in enumerate(schouten):
        for sb in schouten[i:]:
            require(wedge_rr_zero(sa, sb), "Schouten ^ Schouten = 0")
        for wa in weyl:
            require(wedge_rr_zero(wa, sa), "Weyl ^ Schouten = 0")

    # 2b. Deg-0 Fierz: Phi_{4,0}^{anom} - iota_K Sigma_1^W == -4 (i bar(e) h)^2 over Z[i][16 vars]
    p0, pmul, padd, pnwse, pmat, psu2 = (
        s1["p0"], s1["pmul"], s1["padd"], s1["pnwse"], s1["pmat"], s1["psu2"]
    )
    eu, hu, s_p, ku_p, k2, z_p, u_p = (
        s1["eu"], s1["hu"], s1["s_p"], s1["ku_p"], s1["k2"], s1["z_p"], s1["u_p"]
    )
    gd_m, gd2_m = cl["gd_m"], cl["gd2_m"]
    eh_ab = [[pnwse(eu, gd2_m[a][b], hu) for b in range(5)] for a in range(5)]
    eh_m = pmat(eu, I4, hu)
    eh_2s = [[padd(eh_m[i][j], eh_m[j][i]) for j in range(2)] for i in range(2)]

    lhs0 = (p0, p0)
    for a, b in PAIRS:
        lhs0 = padd(lhs0, pmul(eh_ab[a][b], eh_ab[a][b]), -4 * ETA[a] * ETA[b])
    lhs0 = padd(lhs0, psu2(eh_2s, eh_2s), 6)
    rhs0 = (p0, p0)
    for a in range(5):
        rhs0 = padd(rhs0, pmul(ku_p[a], pnwse(hu, gd_m[a], hu)), 4)
    require(padd(padd(lhs0, rhs0, -1), pmul(z_p, z_p), 4) == (p0, p0), "L[W^2] deg-0 (e^2 h^2)")

    for c, d in PAIRS:
        vucd = ETA[c] * ETA[d]
        l1 = (p0, p0)
        for (a, b, x, y, e), sg in EPS_LIST:
            if x == c and y == d:
                l1 = padd(l1, pmul(ku_p[e], eh_ab[a][b]), 4 * sg * vucd * ETA[a] * ETA[b])
        l1 = padd(l1, psu2(u_p[c][d], eh_2s), -16 * vucd)
        r1 = (p0, p0)
        for a in range(5):
            if a != c and a != d:
                g3 = mm4(mm4(gd_m[a], gd_m[c]), gd_m[d])
                r1 = padd(r1, pmul(ku_p[a], pnwse(eu, g3, hu)), 8 * vucd)
        require(padd(l1, r1, -1) == (p0, p0), "L[W^2] deg-0 (e^3 h v)")

    def evk_pair(p: int):
        c, d = PAIRS[p]
        vuc = ETA[c] * ETA[d]
        return {(a, b): (2 * sg * vuc, e) for (a, b, x, y, e), sg in EPS_LIST if x == c and y == d}

    def vmat(idx: int, a: int, b: int) -> int:
        x, y = PAIRS[idx]
        if a == x and b == y:
            return 1
        if a == y and b == x:
            return -1
        return 0

    evk_t = [evk_pair(p) for p in range(10)]
    for p in range(10):
        c1, d1 = PAIRS[p]
        vu1 = ETA[c1] * ETA[d1]
        for q in range(p, 10):
            c2, d2 = PAIRS[q]
            vu2 = ETA[c2] * ETA[d2]
            l2 = (p0, p0)
            for (a, b), (w1, e1) in evk_t[p].items():
                if (a, b) in evk_t[q]:
                    w2, e2 = evk_t[q][(a, b)]
                    l2 = padd(l2, pmul(ku_p[e1], ku_p[e2]), -3 * ETA[a] * ETA[b] * w1 * w2)
            l2 = padd(l2, psu2(u_p[c1][d1], u_p[c2][d2]), 64 * vu1 * vu2)
            r2 = (p0, p0)
            if p == q:
                r2 = padd(r2, k2, 8 * vu1)
            for a in range(5):
                for c in range(5):
                    w = sum(ETA[b] * (vmat(p, a, b) * vmat(q, b, c) + vmat(q, a, b) * vmat(p, b, c)) for b in range(5))
                    if w:
                        r2 = padd(r2, pmul(ku_p[a], ku_p[c]), 4 * w)
                sg = eps5(a, c1, d1, c2, d2)
                if sg:
                    r2 = padd(r2, pmul(s_p, ku_p[a]), -32 * sg * vu1 * vu2)
            require(padd(l2, r2, -1) == (p0, p0), "L[W^2] deg-0 (e^4 v^2)")

    # 2c. Deg-2 7-term zero-Fierz Clifford identity over Z[v_0..v_9] (all 14 sectors, all 10 (a,b))
    ctx_v, v0, vd, vu, gv, v2, evv = (
        s1["ctx_v"], s1["v0"], s1["vd"], s1["vu"], s1["gv"], s1["v2"], s1["evv"]
    )
    bm = cl["bm"]
    b_i, b_gu, b_gd, b_gu2, b_gd2, b_gd3 = (
        cl["b_i"], cl["b_gu"], cl["b_gd"], cl["b_gu2"], cl["b_gd2"], cl["b_gd3"]
    )
    cz, cadd_b, cadd, clmul, crmul, cmul, crev, canti, csym = make_cops(cl, v0)
    mv = [cz() for _ in range(5)]
    for a in range(5):
        for c, d in PAIRS:
            if a != c and a != d:
                cadd_b(mv[a], b_gd3[(a, c, d)], -vu[c][d])

    def is_zero(a) -> bool:
        return all(x == v0 for x in a)

    def rhs_e_all(im, xm, check_gtrace: bool = False):
        jt = [cz() for _ in range(5)]
        for a in range(5):
            for b in range(5):
                if a != b:
                    jt[a] = cadd(jt[a], clmul(b_gu[b], im[a][b]))
        j0 = cz()
        for a in range(5):
            j0 = cadd(j0, clmul(b_gu[a], jt[a]))
        p24 = [cadd([8 * x for x in jt[a]], clmul(b_gd[a], j0, -1)) for a in range(5)]
        r24 = [[cz() for _ in range(5)] for _ in range(5)]
        for a, b in PAIRS:
            r = cadd(cadd([24 * x for x in im[a][b]], clmul(b_gd[b], p24[a], -1)), clmul(b_gd[a], p24[b], 1))
            r24[a][b] = r
            r24[b][a] = [-x for x in r]
        if check_gtrace:
            for a in range(5):
                gt = cz()
                for b in range(5):
                    if b != a:
                        gt = cadd(gt, clmul(b_gu[b], r24[a][b]))
                require(is_zero(gt), "gamma^b Rhat_{ab} = 0")
        vr24 = cz()
        for c, d in PAIRS:
            vr24 = cadd(vr24, r24[c][d], 2 * vu[c][d])
        out = {}
        for a, b in PAIRS:
            m = cadd(cmul(mv[b], p24[a]), cmul(mv[a], p24[b]), -1)
            m = [-8 * x for x in m]
            for (x, y, c, d, e), sg in EPS_LIST:
                if x == a and y == b:
                    m = cadd(m, clmul(b_gu[c], xm, 8 * sg * vu[d][e]))
            for c in range(5):
                if c != a and c != b:
                    m = cadd(m, clmul(b_gd2[a][c], xm, 12 * ETA[c] * vd[b][c]))
                    m = cadd(m, clmul(b_gd2[b][c], xm, -12 * ETA[c] * vd[a][c]))
            m = cadd(m, cmul(gv, r24[a][b]), 4)
            m = cadd(m, clmul(b_gd2[a][b], vr24, -4))
            for c in range(5):
                for d in range(5):
                    if c == d:
                        continue
                    if c != a and d != b:
                        m = cadd(m, clmul(b_gd2[c][d], r24[a][c], -2 * ETA[c] * ETA[d] * vd[b][d]))
                    if c != b and d != a:
                        m = cadd(m, clmul(b_gd2[c][d], r24[b][c], 2 * ETA[c] * ETA[d] * vd[a][d]))
            out[(a, b)] = m
        return out

    def is3_mat(a2f, a: int, b: int, scale24: int):
        m = cz()
        half = scale24 // 2
        for (x, y, c, d, e), sg in EPS_LIST:
            if x == a and y == b and a2f[d][e] != v0:
                cadd_b(m, b_gu[c], half * sg * ETA[d] * ETA[e] * a2f[d][e])
        return m

    dk_e = [[canti(clmul(b_gd[b], mv[a], 2)) for b in range(5)] for a in range(5)]
    dk_h = [[cz() for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            cadd_b(dk_h[a][b], bm(b_gd[b], b_gd[a]), ctx_v.constant(2))

    # (h, Dh_c) and (e, Dh_c, v)
    for c in range(5):
        im = [[cz() for _ in range(5)] for _ in range(5)]
        for a in range(5):
            for b in range(5):
                if a == c and b != c:
                    cadd_b(im[a][b], b_gd[b], ctx_v.constant(1))
                if b == c and a != c:
                    cadd_b(im[a][b], b_gd[a], ctx_v.constant(-1))
        re_m = rhs_e_all(im, cz(), check_gtrace=True)
        for a, b in PAIRS:
            lhs_hh = cz()
            if a == c:
                cadd_b(lhs_hh, b_gd[b], ctx_v.constant(8))
            if b == c:
                cadd_b(lhs_hh, b_gd[a], ctx_v.constant(-8))
            require(is_zero(cadd(lhs_hh, im[a][b], -8)), "deg-2 (h, Dh)")
            lhs = cz()
            if a == c:
                lhs = cadd(lhs, mv[b], -192)
            if b == c:
                lhs = cadd(lhs, mv[a], 192)
            require(is_zero(cadd(lhs, re_m[(a, b)], -1)), "deg-2 (e, Dh, v)")

    # (h, h, v)
    for a, b in PAIRS:
        lhs = canti(cadd(clmul(b_gd[a], mv[b], -8), clmul(b_gd[b], mv[a], 8)))
        rhs = canti(cadd(crmul(mv[b], b_gd[a], 8), crmul(mv[a], b_gd[b], -8)))
        require(is_zero(cadd(lhs, rhs, -1)), "deg-2 (h, h, v)")

    # (e, h, v^2) and (e, e, v^3)
    ih = [[cadd(crmul(mv[b], b_gd[a]), crmul(mv[a], b_gd[b], -1)) for b in range(5)] for a in range(5)]
    ie_v2 = [[cadd(cmul(mv[b], mv[a]), cmul(mv[a], mv[b]), -1) for b in range(5)] for a in range(5)]
    re_h = rhs_e_all(ih, [4 * x for x in gv], check_gtrace=True)
    for a, b in PAIRS:
        rhs = cadd(re_h[(a, b)], crev(ie_v2[a][b]), 192)
        lhs = [-192 * x for x in cadd(cmul(crev(mv[a]), mv[b]), cmul(crev(mv[b]), mv[a]), -1)]
        lhs = cadd(lhs, cadd(dk_h[a][b], dk_h[b][a], -1), 16 * v2)
        for c in range(5):
            for d in range(5):
                if vd[b][c] != v0 and vu[c][d] != v0:
                    lhs = cadd(lhs, dk_h[a][d], 32 * vd[b][c] * vu[c][d])
                if vd[a][c] != v0 and vu[c][d] != v0:
                    lhs = cadd(lhs, dk_h[b][d], -32 * vd[a][c] * vu[c][d])
        cadd_b(lhs, b_gd[a], -64 * evv[b])
        cadd_b(lhs, b_gd[b], 64 * evv[a])
        require(is_zero(cadd(lhs, rhs, -1)), "deg-2 (e, h, v^2)")

    xe_v2 = cz()
    for a in range(5):
        cadd_b(xe_v2, b_gu[a], -2 * evv[a])
    re_v3 = rhs_e_all(ie_v2, xe_v2, check_gtrace=True)
    a4 = [[sum((vd[a][c] * vu[c][d] * vd[d][b] for c in range(5) for d in range(5)), v0) for b in range(5)] for a in range(5)]
    a5 = [[vd[a][b] * v2 for b in range(5)] for a in range(5)]
    for a, b in PAIRS:
        lhs = [16 * v2 * x for x in cadd(dk_e[a][b], dk_e[b][a], -1)]
        for c in range(5):
            for d in range(5):
                if vd[b][c] != v0 and vu[c][d] != v0:
                    lhs = cadd(lhs, dk_e[a][d], 32 * vd[b][c] * vu[c][d])
                if vd[a][c] != v0 and vu[c][d] != v0:
                    lhs = cadd(lhs, dk_e[b][d], -32 * vd[a][c] * vu[c][d])
        lhs = cadd(cadd(lhs, is3_mat(a4, a, b, -128)), is3_mat(a5, a, b, -32))
        require(is_zero(cadd(lhs, canti(re_v3[(a, b)]), -1)), "deg-2 (e, e, v^3)")

    # (e, e, D, v)
    xd = cz()
    cadd_b(xd, b_i, ctx_v.constant(1))
    re_d = rhs_e_all([[cz() for _ in range(5)] for _ in range(5)], xd)
    for a, b in PAIRS:
        require(is_zero(cadd(is3_mat(vd, a, b, 16), canti(re_d[(a, b)]), -1)), "deg-2 (e, e, D, v)")

    # (e, h, Dv) and (e, e, Dv, v): all 50 basis elements
    for m_idx in range(5):
        for p, q in PAIRS:
            epq = ETA[p] * ETA[q]
            im = [[cz() for _ in range(5)] for _ in range(5)]
            for a in range(5):
                for b in range(5):
                    if a == m_idx and b != p and b != q:
                        cadd_b(im[a][b], b_gd3[(b, p, q)], ctx_v.constant(-epq))
                    if b == m_idx and a != p and a != q:
                        cadd_b(im[a][b], b_gd3[(a, p, q)], ctx_v.constant(epq))
            for a, b in PAIRS:
                require(is_zero(cadd([-8 * x for x in im[a][b]], crev(im[a][b]), -8)), "deg-2 (e, h, Dv)")
            xm = cz()
            if m_idx != p:
                cadd_b(xm, bm(b_gu[q], b_gu2[m_idx][p]), ctx_v.constant(-2))
            if m_idx != q:
                cadd_b(xm, bm(b_gu[p], b_gu2[m_idx][q]), ctx_v.constant(2))
            re_dv = rhs_e_all(im, xm)
            dv2 = 4 * vu[p][q]
            devv = [v0] * 5
            for (b, c, d, e, f), sg in EPS_LIST:
                if c == p and d == q:
                    devv[b] = devv[b] + 4 * sg * epq * vu[e][f]
            a2 = [[v0] * 5 for _ in range(5)]
            a3 = [[v0] * 5 for _ in range(5)]
            for (a, b, c, d, e), sg in EPS_LIST:
                if d == p and e == q:
                    a2[a][b] = a2[a][b] + 2 * sg * epq * vu[c][m_idx]
                if d == m_idx:
                    if e == p:
                        a3[a][b] = a3[a][b] + sg * ETA[c] * vd[c][q] * ETA[m_idx] * epq
                    elif e == q:
                        a3[a][b] = a3[a][b] - sg * ETA[c] * vd[c][p] * ETA[m_idx] * epq

            def ds_dv(a: int, b: int):
                out = cz()
                if a != m_idx:
                    return out
                cadd_b(out, b_gd[b], 16 * dv2)
                if b == p:
                    for d in range(5):
                        cadd_b(out, b_gd[d], 32 * vu[q][d])
                elif b == q:
                    for d in range(5):
                        cadd_b(out, b_gd[d], -32 * vu[p][d])
                cadd_b(out, b_gd[q], 32 * vd[b][p] * epq)
                cadd_b(out, b_gd[p], -32 * vd[b][q] * epq)
                cadd_b(out, b_i, -32 * devv[b])
                return out

            for a, b in PAIRS:
                lhs = cadd(ds_dv(a, b), ds_dv(b, a), -1)
                lhs = cadd(cadd(lhs, is3_mat(a2, a, b, 64)), is3_mat(a3, a, b, 96))
                require(is_zero(cadd(lhs, canti(re_dv[(a, b)]), -1)), "deg-2 (e, e, Dv, v)")

    # (e, h, RU) and (e, e, RU, v): all 10 basis 2-forms
    for p, q in PAIRS:
        im = [[cz() for _ in range(5)] for _ in range(5)]
        cadd_b(im[p][q], b_i, ctx_v.constant(1))
        cadd_b(im[q][p], b_i, ctx_v.constant(-1))
        xm = cz()
        cadd_b(xm, b_gu2[p][q], ctx_v.constant(2))
        re_ru = rhs_e_all(im, xm)
        for a, b in PAIRS:
            # (e, h, RU): (4/3) * (-6) R_{ab,ij} e^i h^j = -8; RHS 8 bar(h) (R_{ab} e) = -8 R_{ab,ij} e^i h^j (C^T = -C)
            lhs_ru_h = cz()
            if (a, b) == (p, q):
                cadd_b(lhs_ru_h, b_i, ctx_v.constant(-8))
            require(is_zero(cadd(lhs_ru_h, [-8 * x for x in crev(im[a][b])], -1)), "deg-2 (e, h, RU)")
            lhs = cz()
            cadd_b(lhs, b_gd2[a][b], -128 * vu[p][q])
            if (a, b) == (p, q):
                lhs = cadd(lhs, gv, 64)
            require(is_zero(cadd(lhs, csym(re_ru[(a, b)]), -1)), "deg-2 (e, e, RU, v)")

    # (e, h, R) and (e, e, R, v): all 35 Weyl + 15 Schouten basis tensors
    def check_r_basis(rd, cd):
        im = [[cz() for _ in range(5)] for _ in range(5)]
        for a, b in PAIRS:
            for c, d in PAIRS:
                if rd[a][b][c][d]:
                    cadd_b(im[a][b], b_gu2[c][d], ctx_v.constant(rd[a][b][c][d]))
            im[b][a] = [-x for x in im[a][b]]
        for a, b in PAIRS:
            lhs_h = cz()
            for f, g in PAIRS:
                if rd[a][b][f][g]:
                    lhs_h = cadd(lhs_h, cadd(dk_h[f][g], dk_h[g][f], -1), 2 * rd[a][b][f][g] * ETA[f] * ETA[g])
            require(is_zero(cadd(lhs_h, crev(im[a][b]), -8)), "deg-2 (e, h, R)")
        re_r = rhs_e_all(im, cz())
        a1 = [[v0] * 5 for _ in range(5)]
        if cd is not None:
            for a, b in PAIRS:
                s_val = sum((2 * cd[a][b][c][d] * vu[c][d] for c, d in PAIRS if cd[a][b][c][d]), v0)
                a1[a][b] = 2 * s_val
                a1[b][a] = -2 * s_val
        for a, b in PAIRS:
            lhs = is3_mat(a1, a, b, -48) if cd is not None else cz()
            for f, g in PAIRS:
                if rd[a][b][f][g]:
                    lhs = cadd(lhs, cadd(dk_e[f][g], dk_e[g][f], -1), 48 * rd[a][b][f][g] * ETA[f] * ETA[g])
            require(is_zero(cadd(lhs, canti(re_r[(a, b)]), -1)), "deg-2 (e, e, R, v)")

    for wa in weyl:
        check_r_basis(wa, wa)
    for sa in schouten:
        check_r_basis(sa, None)

    # 2d. Exact SU(2) equivariant-closure identity over Z[v_0..v_9] (all 8 sectors):
    #     4 (D_a Lam_U^{ij} - K^d R_{da}^{ij}(U)) = -i bar(e)^{(i} (24 Phi_a + g_a X)^{j)}
    def rhs4_lu(im, xm):
        jt = [cz() for _ in range(5)]
        for a in range(5):
            for b in range(5):
                if a != b:
                    jt[a] = cadd(jt[a], clmul(b_gu[b], im[a][b]))
        j0 = cz()
        for a in range(5):
            j0 = cadd(j0, clmul(b_gu[a], jt[a]))
        return [
            cadd(cadd([-8 * x for x in jt[a]], clmul(b_gd[a], j0, 1)), clmul(b_gd[a], xm, -1))
            for a in range(5)
        ]

    for c in range(5):
        im = [[cz() for _ in range(5)] for _ in range(5)]
        for a in range(5):
            for b in range(5):
                if a == c and b != c:
                    cadd_b(im[a][b], b_gd[b], ctx_v.constant(1))
                if b == c and a != c:
                    cadd_b(im[a][b], b_gd[a], ctx_v.constant(-1))
        rl = rhs4_lu(im, cz())
        for a in range(5):
            ll_m = cz()
            if a == c:
                cadd_b(ll_m, b_i, ctx_v.constant(-24))
            require(is_zero(cadd(ll_m, rl[a], -1)), "D Lam_U (e, Dh)")
    rl_d = rhs4_lu([[cz() for _ in range(5)] for _ in range(5)], xd)
    for a in range(5):
        mg = cz()
        cadd_b(mg, b_gd[a], ctx_v.constant(1))
        require(is_zero(csym(mg)) and is_zero(csym(rl_d[a])), "D Lam_U (h, h) and (e, e, D)")
    rl_eh = rhs4_lu(ih, [4 * x for x in gv])
    rl_v2 = rhs4_lu(ie_v2, xe_v2)
    for a in range(5):
        require(is_zero(cadd(cadd(crmul(gv, b_gd[a], 16), crev(mv[a]), -24), rl_eh[a], -1)), "D Lam_U (e, h, v)")
        require(is_zero(cadd(csym([16 * x for x in cmul(gv, mv[a])]), csym(rl_v2[a]), -1)), "D Lam_U (e, e, v^2)")
    for m_idx in range(5):
        for p, q in PAIRS:
            epq = ETA[p] * ETA[q]
            im = [[cz() for _ in range(5)] for _ in range(5)]
            for a in range(5):
                for b in range(5):
                    if a == m_idx and b != p and b != q:
                        cadd_b(im[a][b], b_gd3[(b, p, q)], ctx_v.constant(-epq))
                    if b == m_idx and a != p and a != q:
                        cadd_b(im[a][b], b_gd3[(a, p, q)], ctx_v.constant(epq))
            xm = cz()
            if m_idx != p:
                cadd_b(xm, bm(b_gu[q], b_gu2[m_idx][p]), ctx_v.constant(-2))
            if m_idx != q:
                cadd_b(xm, bm(b_gu[p], b_gu2[m_idx][q]), ctx_v.constant(2))
            rl_dv = rhs4_lu(im, xm)
            for a in range(5):
                ll_m = cz()
                if a == m_idx:
                    cadd_b(ll_m, b_gu2[p][q], ctx_v.constant(16))
                require(is_zero(cadd(ll_m, csym(rl_dv[a]), -1)), "D Lam_U (e, e, Dv)")
    for p, q in PAIRS:
        im = [[cz() for _ in range(5)] for _ in range(5)]
        cadd_b(im[p][q], b_i, ctx_v.constant(1))
        cadd_b(im[q][p], b_i, ctx_v.constant(-1))
        xm = cz()
        cadd_b(xm, b_gu2[p][q], ctx_v.constant(2))
        rl_ru = rhs4_lu(im, xm)
        for a in range(5):
            # i e^{(i} M R^{j)}_k e^k = -(1/2) R^{ij} (i bar(e) M e) for M in canti; csym part vanishes identically
            ll_m = cz()
            if a == q:
                cadd_b(ll_m, b_gu[p], ctx_v.constant(8))
            if a == p:
                cadd_b(ll_m, b_gu[q], ctx_v.constant(-8))
            require(is_zero(cadd(rl_ru[a], ll_m, -1)), "D Lam_U (e, e, RU)")
    for rd in weyl + schouten:
        im = [[cz() for _ in range(5)] for _ in range(5)]
        for a, b in PAIRS:
            for c, d in PAIRS:
                if rd[a][b][c][d]:
                    cadd_b(im[a][b], b_gu2[c][d], ctx_v.constant(rd[a][b][c][d]))
            im[b][a] = [-x for x in im[a][b]]
        rl_r = rhs4_lu(im, cz())
        for a in range(5):
            require(is_zero(csym(rl_r[a])), "D Lam_U (e, e, R)")

    print("SEC 2 PASS: C^C = R^R, L[W^2] deg-0 Fierz (Z[i][16]), deg-2 (14 sectors, Z[v]), D Lam_U (8 sectors, Z[v])")


# ---------------------------------------------------------------------------
# Section 3: HOT <-> CRT dictionary, R^2/RF/RF^3, minimal 3-invariant rescaling
# ---------------------------------------------------------------------------

def verify_sec3_dictionary():
    # HOT (3.7)-(3.8) / c_I vs CRT (B.1) / (8 lambda_I):
    # g_HOT = -g_CRT, v = -4 T, D_HOT = 16 D_CRT + (128/3) T^2, R_{abcd}^HOT = +R_{abcd}^CRT
    vf = Fraction(-4, 1)
    d0 = Fraction(16, 1)
    d1 = Fraction(128, 3)
    checks = [
        ("C^2", Fraction(1, 8), Fraction(1, 8)),
        ("D^2", Fraction(1, 12) * d0 * d0, Fraction(64, 3)),
        ("D T^2", Fraction(1, 12) * 2 * d0 * d1, Fraction(1024, 9)),
        ("D T F", Fraction(1, 6) * vf * d0, Fraction(-32, 3)),
        ("C T T", Fraction(-1, 3) * vf * vf, Fraction(-16, 3)),
        ("C T F", Fraction(-1, 2) * vf, Fraction(2, 1)),
        ("eps A C C", Fraction(1, 16), Fraction(1, 16)),
        ("eps A V V", Fraction(-1, 12), Fraction(-1, 12)),
        ("Y V T", Fraction(-4, 3) * vf, Fraction(16, 3)),
        ("V^2", Fraction(-1, 3), Fraction(-1, 3)),
        ("dT_cr", Fraction(4, 3) * (-1) * (-1) * vf * vf, Fraction(64, 3)),
        ("T d divT", Fraction(8, 3) * (-1) * vf * vf, Fraction(-128, 3)),
        ("Ric T T", Fraction(8, 3) * Fraction(-2, 3) * vf * vf, Fraction(-256, 9)),
        ("R T^2", Fraction(8, 3) * Fraction(1, 12) * vf * vf, Fraction(32, 9)),
        ("dT^2", Fraction(4, 3) * (-1) * vf * vf, Fraction(-64, 3)),
        ("T^4", Fraction(4, 1) * vf ** 4, Fraction(1024, 1)),
        ("(T^2)^2", Fraction(1, 12) * d1 * d1 - vf ** 4, Fraction(-2816, 27)),
        ("F T T^2", Fraction(1, 6) * vf * d1 - Fraction(1, 3) * vf ** 3, Fraction(-64, 9)),
        ("F T^3", Fraction(-4, 3) * vf ** 3 * (-1), Fraction(-256, 3)),
        ("eps F T dT (1)", Fraction(2, 3) * (-1) * vf * vf, Fraction(-32, 3)),
        ("eps F T dT (2)", Fraction(1, 1) * (-1) * vf * vf, Fraction(-16, 1)),
        ("eps T T divT", Fraction(-2, 3) * (-1) * vf ** 3, Fraction(-128, 3)),
    ]
    for name, got, exp in checks:
        require(got == exp, "HOT-CRT term " + name)

    # Very special geometry inverse C^{IJ} = (1/2) X^I X^J - (1/3) a^{IJ}
    # (9 X_I X_J - 3 a_{IJ})((1/2) X^J X^K - (1/3) a^{JK}) = c_xx X_I X^K + c_id delta_I^K
    c_xx = Fraction(9, 2) - Fraction(3, 1) - Fraction(3, 2)
    c_id = Fraction(-3, 1) * Fraction(-1, 3)
    require(c_xx == 0 and c_id == 1, "VSG C^{IJ} inverse")

    # On-shell D_CRT and CRT (B.3) composite vector multiplet Y_bar
    v_s, gx2, dx2, af2, xf2, cgg, s2_s = sp.symbols("V gx2 dx2 af2 xf2 cgg s2")
    rsc = Q(10, 3) * v_s + Q(3, 2) * dx2 + Q(1, 4) * af2
    d_crt = -Q(1, 32) * (6 * v_s + 18 * gx2 - Q(9, 2) * dx2 - Q(3, 4) * af2 + Q(3, 4) * xf2)
    # Minimal SUGRA: V = -6 g^2, gx2 = 2 g^2, dx2 = 0, af2 = xf2
    g_s = sp.Symbol("g")
    d_min = sp.expand(d_crt.subs({v_s: -6 * g_s ** 2, gx2: 2 * g_s ** 2, dx2: 0, af2: xf2}, simultaneous=True))
    require(d_min == 0, "D_CRT = 0 on minimal SUGRA")
    # Y_bar scalar coefficient = -(3/8) R - (9/4) gx2 + (8/3) T^2 + 4 D_CRT = 9 C^{IJ} g_I g_J
    ybar = -Q(3, 8) * rsc - Q(9, 4) * gx2 + Q(8, 3) * Q(9, 256) * xf2 + 4 * d_crt
    ybar_sub = sp.expand(ybar.subs({v_s: -Q(9, 4) * gx2 - Q(9, 2) * cgg}, simultaneous=True))
    require(ybar_sub == 9 * cgg, "CRT (B.3) Y_bar = 9 Cgg")

    # CRT (B.1) at F = 0 -> GB frame (5.43)-(5.45)
    rsc0 = Q(10, 3) * v_s + Q(3, 2) * dx2
    ric20 = 5 * Q(4, 9) * v_s ** 2 + 2 * Q(2, 3) * Q(3, 2) * v_s * dx2 + Q(9, 4) * s2_s
    d0_s = -Q(1, 32) * (6 * v_s + 18 * gx2 - Q(9, 2) * dx2)
    rem0 = Q(8, 3) * ric20 - Q(5, 6) * rsc0 ** 2 + 8 * Q(64, 3) * d0_s ** 2
    crt0 = 2 * (Q(4, 3) * v_s ** 2 + 18 * gx2 * v_s + 27 * gx2 ** 2) - 3 * (4 * v_s + 9 * gx2) * dx2 + Q(3, 2) * dx2 ** 2 + 6 * s2_s
    require(sp.expand(rem0 - crt0) == 0, "CRT (B.1) F=0 matches (5.43)-(5.45)")

    # Minimal 5D 3-invariant constant metric rescaling (2309.07637 eq. (15))
    l1, l2, l3, eps = sp.symbols("l1 l2 l3 eps")
    eps_sol = -Q(56, 9) * l1 - Q(32, 3) * l2 - Q(64, 3) * l3
    dc0 = sp.expand((Q(28, 3) * l1 - 20 * l2 - 4 * l3 + Q(3, 2) * eps).subs({eps: eps_sol}, simultaneous=True))
    dc1 = sp.expand((Q(50, 9) * l1 - Q(28, 3) * l2 + Q(52, 3) * l3 + Q(5, 2) * eps).subs({eps: eps_sol}, simultaneous=True))
    dc2 = sp.expand((Q(64, 9) * l1 - Q(92, 3) * l2 - Q(76, 3) * l3 + Q(1, 2) * eps).subs({eps: eps_sol}, simultaneous=True))
    dc3 = sp.expand(-12 * (l1 + 3 * l2 + 3 * l3))
    require(dc0 == -36 * l2 - 36 * l3, "minimal dc0")
    require(dc1 == -10 * l1 - 36 * l2 - 36 * l3, "minimal dc1")
    require(dc2 == 4 * l1 - 36 * l2 - 36 * l3, "minimal dc2")
    require(dc3 == -12 * l1 - 36 * l2 - 36 * l3, "minimal dc3")

    # 2d on-shell equivalence 2 L_0 == -(2/3) L_BF(V^I, L(V_I))
    l0_on = rsc - 2 * v_s - Q(3, 2) * dx2 - Q(3, 4) * af2
    require(sp.expand(l0_on - (Q(4, 3) * v_s - Q(1, 2) * af2)) == 0, "2d on-shell L_0")
    require(Fraction(-2, 3) * Fraction(-1, 2) * Fraction(1, 8) * 6 == Fraction(1, 4), "2d CS factor")
    # CS dictionary: CRT (5.41)-(5.44) <-> 2604.09490 (6)-(7) <-> 2606.16986 (1.1)
    # C_GGPS = 6 C_CRT, zeta_I = (3/sqrt(2)) g_I => 8 zeta^2 = 36 g^2 = 6 * 6 g^2
    require(Fraction(24, 16) == Fraction(3, 2) and Fraction(1, 4) * 6 == Fraction(3, 2), "k_IJK = 3 pi / (2 G) C_CRT")
    require(Fraction(8, 1) * Fraction(9, 2) == Fraction(6 * 6, 1), "k_IJK -6 lambda g g <-> -8 lambda zeta zeta")
    require(Fraction(-192, 16) * 2 == Fraction(-24, 1), "k_I = -24 pi alpha lambda_I / G")
    print("SEC 3 PASS: 22-term HOT-CRT dictionary, VSG inverse, Y_bar, F=0 GB reduction, minimal rescaling, CS map")


# ---------------------------------------------------------------------------
# Section 4: Gauged C_112 Log invariant, sl(4,C) F^4 vanishing, 4-vector, L_{F^4}
# ---------------------------------------------------------------------------

def verify_sec4_log_and_f4(cl):
    # 4a. Verify 5D Schouten (A ^ B ^ C = 0) and eps.eps identities in (-,+,+,+,+) on all basis 2-forms
    def e_vec(p: int, q: int):
        a, b = PAIRS[p]
        c, d = PAIRS[q]
        out = [0] * 5
        if a != c and a != d and b != c and b != d:
            for m in range(5):
                sg = eps5(m, a, b, c, d)
                if sg:
                    out[m] = 4 * sg
        return out

    def f_entry(p: int, a: int, b: int) -> int:
        x, y = PAIRS[p]
        return 1 if (a == x and b == y) else (-1 if (a == y and b == x) else 0)

    def dot5(p: int, q: int) -> int:
        if p != q:
            return 0
        a, b = PAIRS[p]
        return 2 * EC[a] * EC[b]

    def tr4_5(p: int, q: int, r: int, s: int) -> int:
        def ed(idx):
            a, b = PAIRS[idx]
            return ((a, b, EC[a]), (b, a, -EC[b]))
        tot = 0
        for i, j, w1 in ed(p):
            for j2, k, w2 in ed(q):
                if j2 != j:
                    continue
                for k2, l, w3 in ed(r):
                    if k2 != k:
                        continue
                    for l2, i2, w4 in ed(s):
                        if l2 == l and i2 == i:
                            tot += w1 * w2 * w3 * w4
        return tot

    for p in range(10):
        for q in range(p, 10):
            epq = e_vec(p, q)
            for r in range(q, 10):
                eqr = e_vec(q, r)
                erp = e_vec(r, p)
                for c in range(5):
                    val = sum(
                        f_entry(p, a, c) * eqr[a]
                        + f_entry(q, a, c) * erp[a]
                        + f_entry(r, a, c) * epq[a]
                        for a in range(5)
                    )
                    require(val == 0, "5D Schouten A_{ac} eBC^a + cyc = 0")

    sp10 = [(p, q) for p in range(10) for q in range(p, 10)]
    for i, (p, q) in enumerate(sp10):
        epq = e_vec(p, q)
        for r, s in sp10[i:]:
            ers = e_vec(r, s)
            lhs = sum(EC[a] * epq[a] * ers[a] for a in range(5))
            rhs = -4 * (dot5(p, r) * dot5(q, s) + dot5(p, s) * dot5(q, r) - 4 * tr4_5(p, r, q, s))
            require(lhs == rhs, "5D eps.eps contraction")

    # 4b. Exact abstract-invariant proof of L_Log - (1/6) L_{R^2}^{CRT} = div J_tilde + (1/96) L_{V^4}^{gauged}
    #     First check eps*s terms using G.eGG = 0, K.eGG = -2 G.eGK, G.eKK = -2 K.eGK:
    gegk, kegk = sp.symbols("gegk kegk")
    eps_s = (
        Q(1, 12) * gegk
        - Q(1, 48) * (0 + 2 * gegk + (-2 * kegk))
        + Q(1, 24) * (gegk - 0 - kegk + (-2 * gegk))
    )
    require(sp.expand(eps_s) == 0, "L_Log eps*s Schouten cancellation")

    l_s, g_s, s2, g2_f, k2_f, gk = sp.symbols("L g s2 G2 K2 GK")
    g_four, g3k, g2k2, gkgk, gk3, k_four = sp.symbols("G_four G3K G2K2 GKGK GK3 K_four")
    sg2, sk2, sgk = sp.symbols("sG2 sK2 sGK")
    sab2, sab_g2, sab_k2, sab_gk, sab_ss = sp.symbols("sab2 sab_G2 sab_K2 sab_GK sab_ss")

    gdw2 = 2 * g_s ** 2
    box_s = -s2 + Q(1, 2) * g2_f - Q(1, 2) * k2_f + 2 * gdw2 * (1 - l_s)
    rsc = 2 * box_s + s2 + Q(1, 2) * g2_f - Q(1, 4) * k2_f - 2 * gdw2 - 8 * gdw2 * l_s
    sc_r = Q(1, 2) * rsc - box_s - Q(1, 2) * s2 - Q(1, 4) * g2_f - Q(1, 8) * k2_f + gdw2 * (1 + 2 * l_s)
    ric2 = (
        sab2 + g_four + Q(1, 4) * k_four + 5 * sc_r ** 2
        + 2 * sab_g2 + sab_k2 + 2 * sc_r * box_s
        + g2k2 + 2 * sc_r * g2_f + sc_r * k2_f
    )
    rg2 = sab_g2 + g_four + Q(1, 2) * g2k2 + sc_r * g2_f
    rgk = sab_gk + g3k + Q(1, 2) * gk3 + sc_r * gk
    sric = sab_ss + sg2 + Q(1, 2) * sk2 + sc_r * s2
    h2 = k2_f / 16
    hg = -gk / 4
    rhg = -rgk / 4
    h2hg = -gk3 / 64
    g2hg = -g3k / 4
    h2g2 = g2k2 / 16
    hhgg_cr = gkgk / 16
    dh_sq = Q(1, 24) * (s2 * k2_f - 2 * sk2)

    def ee(ab, cd):
        a, b = ab
        c, d = cd
        dm = {("G", "G"): g2_f, ("G", "K"): gk, ("K", "G"): gk, ("K", "K"): k2_f}

        def tr4(x, y, z, w):
            st = x + y + z + w
            cnt = st.count("K")
            if cnt == 0:
                return g_four
            if cnt == 1:
                return g3k
            if cnt == 3:
                return gk3
            if cnt == 4:
                return k_four
            return gkgk if st in ("GKGK", "KGKG") else g2k2

        return -4 * (dm[(a, c)] * dm[(b, d)] + dm[(a, d)] * dm[(b, c)] - 4 * tr4(a, c, b, d))

    divg2 = sg2 + Q(1, 16) * ee(("G", "K"), ("G", "K"))
    epp = Q(1, 4) * (ee(("G", "G"), ("G", "K")) + 2 * ee(("G", "K"), ("G", "K")) + ee(("K", "K"), ("G", "K")))
    gn = -Q(1, 2) * gdw2 * l_s * (2 + l_s)
    dl2 = l_s ** 2 * s2
    box_l = l_s * (box_s + s2)
    box_gn = -g_s ** 2 * (2 * box_l + 2 * l_s * box_l + 2 * dl2)
    fr2 = 4 * g2_f + 4 * l_s * gk + l_s ** 2 * k2_f
    vv = Q(1, 2) * g_s ** 2 * fr2
    gvl_gh = -g_s ** 2 * l_s * (2 * g2_f + (l_s - 2) * gk - l_s * k2_f)

    l_log = (
        -Q(1, 6) * ric2 + Q(1, 24) * rsc ** 2 + Q(1, 6) * rg2 + Q(1, 3) * rsc * hg - Q(4, 3) * rhg - Q(1, 3) * rsc * h2
        + Q(1, 6) * vv - 2 * h2 ** 2 + Q(16, 3) * h2hg - Q(4, 3) * h2 * hg
        + Q(2, 3) * (hg ** 2 - 2 * hhgg_cr)
        + Q(2, 3) * h2 * g2_f - Q(4, 3) * h2g2 - Q(1, 3) * hg * g2_f + g2hg - Q(1, 48) * g2_f ** 2 - Q(1, 24) * g_four
        - Q(1, 6) * divg2 + dh_sq + Q(1, 48) * epp
        + Q(1, 6) * (rsc * gn - 4 * gn * hg - 2 * gn * g2_f + gvl_gh + 12 * gn * h2 - 6 * box_gn)
        - Q(1, 24) * (2 * rsc * gdw2 * l_s ** 2 - gdw2 * l_s ** 2 * (g2_f - 4 * hg - 24 * h2) + 4 * gn ** 2 + 6 * gdw2 * dl2)
        + Q(2, 3) * gn * gdw2 * l_s ** 2 + Q(5, 24) * gdw2 ** 2 * l_s ** 4
    )
    t2 = g2_f / 64 + gk / 64 + k2_f / 256
    gt = g2_f / 8 + gk / 16
    tfr = g2_f / 4 + (l_s / 8 + Q(1, 8)) * gk + l_s * k2_f / 16
    gfr = 2 * g2_f + l_s * gk
    d_dw = -Q(1, 32) * rsc - Q(1, 16) * g2_f - Q(26, 3) * t2 + 2 * gt + gn / 4 + gdw2 * l_s ** 2 / 16
    mr = 2 + l_s
    y1 = -l_s / 2
    yr = -l_s * (2 - l_s / 2)
    # CRT (B.2) with X^1 = 1, X_bar = -sqrt(2) g (2+L), F_bar = -sqrt(2) g F_R, Y_bar = -sqrt(2) g Y_R
    l_r2_crt = 2 * g_s ** 2 * (
        -Q(1, 8) * mr ** 2 * rsc - 4 * mr ** 2 * (d_dw + Q(26, 3) * t2) + 4 * mr ** 2 * gt + 8 * mr * tfr
        - Q(1, 4) * fr2 - Q(1, 2) * mr * gfr + Q(1, 2) * dl2 + mr * box_l
        + 2 * g_s ** 2 * yr ** 2 + 4 * g_s ** 2 * mr * y1 * yr
    )
    v2_f = g2_f - 2 * gk + k2_f
    v4_f = g_four - 4 * g3k + 4 * g2k2 + 2 * gkgk - 4 * gk3 + k_four
    sv2 = sg2 - 2 * sgk + sk2
    div_tv_s = (sab_g2 - 2 * sab_gk + sab_k2) - Q(1, 4) * v2_f * box_s - (sg2 - sgk) - Q(1, 2) * s2 * (gk - k2_f) + (sgk - sk2)
    div_jt = (
        g_s ** 2 * (Q(4, 3) * (l_s * box_l + dl2) - Q(1, 3) * box_s)
        - Q(1, 6) * (sab2 - box_s ** 2 + sric)
        + Q(1, 12) * (2 * sab_ss + s2 * box_s)
        - Q(1, 6) * div_tv_s
    )
    y2 = g_s ** 2 * (1 - l_s) ** 2
    lv4_g = v2_f ** 2 - 4 * v4_f + 4 * v2_f * s2 - 16 * sv2 - 4 * s2 ** 2 + 16 * y2 * (v2_f + 2 * s2) - 64 * y2 ** 2
    require(sp.expand(l_log - Q(1, 6) * l_r2_crt - div_jt - Q(1, 96) * lv4_g) == 0, "gauged C_112 L_Log identity")
    # Also verify CS coefficient match, tilde_lambda_{IJK} = -(3/4) delta^1_{(I} g_J g_{K)}, and Y^1/X^1 - Y^3/X^3
    require(Fraction(-1, 12) * Fraction(1, 2) == Fraction(1, 6) * Fraction(-1, 8) * 2, "L_Log CS matches (1/6) L_R2^CRT")
    require(Fraction(-1, 24) * Fraction(9, 2) == Fraction(1, 4) * Fraction(-3, 4), "L_Log tilde_lambda = -3/4 delta^1 g g")
    # In 2-field C_112 basis (Xbar = (1, 1), Xbar_I = (2/3, 1/3)), delta^1_I shifts Xbar^I (fails CRT (6.64) alone)
    require(Fraction(1, 1) - Fraction(2, 3) * Fraction(1, 1) == Fraction(1, 3), "L_Log alone fails CRT (6.64)")
    x1 = sp.Symbol("X1")
    x3 = 1 / x1 ** 2
    y1e = g_s / (2 * x1)
    y3e = g_s * (2 * x1 - x3) / (2 * x1 ** 2)
    require(sp.cancel((y1e / x1 - y3e / x3) + g_s * (x1 - x3)) == 0, "E-frame Y^1/X^1 - Y^3/X^3")
    require(sp.expand(-g_s * l_s / 2 - (-g_s * l_s * (1 - l_s / 2)) / l_s - g_s * (1 - l_s)) == 0, "DW-frame Y^1 - Y^3/L")

    # 4c. Exact sl(4, C) trace identities for B = (1/2) g.V + g^a s_a
    mul_k, mul_s, b_sgn = cl["mul_k"], cl["mul_s"], cl["b_sgn"]
    # Map PAIRS6 index to basis16 index (0=I, 1..5=g^a, 6..15=g^{ab})
    pair_idx = {pr: 6 + idx for idx, pr in enumerate(PAIRS)}
    e6_idx = [pair_idx[(a, b)] if b < 5 else 1 + a for (a, b) in PAIRS6]
    for p, (a, b) in enumerate(PAIRS6):
        require(4 * b_sgn[e6_idx[p]] == -4 * EC6[a] * EC6[b], "tr(B_p B_p) = -2 F_p.F_p")

    def fdot6(p: int, q: int) -> int:
        if p != q:
            return 0
        a, b = PAIRS6[p]
        return 2 * EC6[a] * EC6[b]

    def tr6_4(p: int, q: int, r: int, s: int) -> int:
        def ed(idx):
            a, b = PAIRS6[idx]
            return ((a, b, EC6[a]), (b, a, -EC6[b]))
        tot = 0
        for i, j, w1 in ed(p):
            for j2, k, w2 in ed(q):
                if j2 != j:
                    continue
                for k2, l, w3 in ed(r):
                    if k2 != k:
                        continue
                    for l2, i2, w4 in ed(s):
                        if l2 == l and i2 == i:
                            tot += w1 * w2 * w3 * w4
        return tot

    def trb4(p: int, q: int, r: int, s: int) -> int:
        ip, iq, ir, is_ = e6_idx[p], e6_idx[q], e6_idx[r], e6_idx[s]
        k1, s1_ = mul_k[ip][iq], mul_s[ip][iq]
        k2, s2_ = mul_k[ir][is_], mul_s[ir][is_]
        return 4 * s1_ * s2_ * b_sgn[k1] if k1 == k2 else 0

    def i1(p: int, q: int, r: int, s: int) -> int:
        tpq = 4 * b_sgn[e6_idx[p]] if p == q else 0
        trs = 4 * b_sgn[e6_idx[r]] if r == s else 0
        return trb4(p, q, r, s) + trb4(q, p, r, s) + trb4(p, q, s, r) + trb4(q, p, s, r) - 2 * tpq * trs

    # All 3060 symmetric 4-tuples: (F^2)^2 - 4 F^4 == tr(B^4) - (1/2) (tr B^2)^2
    for p in range(15):
        for q in range(p, 15):
            for r in range(q, 15):
                for s in range(r, 15):
                    lhs = 2 * (i1(p, q, r, s) + i1(p, r, q, s) + i1(p, s, q, r))
                    rhs = sum(fdot6(a, b) * fdot6(c, d) - 4 * tr6_4(a, b, c, d) for a, b, c, d in itertools.permutations((p, q, r, s)))
                    require(lhs == rhs, "sl(4,C) quartic trace identity")

    # Newton identity and polynomial remainder of det(mu I_4 - B) mod (mu^2 + 4 y^2)
    mu, f2_s, f4_s, e3_s, y_s = sp.symbols("mu F2 F4 e3 y")
    det_b = -Q(1, 4) * (f2_s ** 2 - 4 * f4_s)
    char_p = sp.Poly(mu ** 4 + f2_s * mu ** 2 - e3_s * mu + det_b, mu)
    rem_p = sp.rem(char_p, sp.Poly(mu ** 2 + 4 * y_s ** 2, mu))
    require(sp.expand(rem_p.nth(1) + e3_s) == 0, "char poly linear remainder")
    require(
        sp.expand(-4 * rem_p.nth(0) - (f2_s ** 2 - 4 * f4_s + 16 * y_s ** 2 * f2_s - 64 * y_s ** 4)) == 0,
        "char poly constant remainder = -L_{V^4}^{gauged}/4",
    )

    # 4d. 2603.18180 eq. (5.12) on both Sp(4, C) orbits of 2-planes in (C^4, C)
    gu_m, cmat = cl["gu_m"], cl["cmat"]
    e6_m = [mm4(gu_m[a], gu_m[b]) if b < 5 else gu_m[a] for (a, b) in PAIRS6]
    require(cmat[0][1] != Z0 and cmat[0][2] == Z0, "symplectic and isotropic 2-plane choice")
    p8 = ((0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 0, 1), (2, 3, 1, 0), (3, 2, 1, 0))
    sp7 = [(i, j) for i in range(7) for j in range(i, 7)]
    for name, j_idx in (("symplectic", 1), ("isotropic", 2)):
        mat = sp.Matrix([[e6_m[p][r][c][0] + sp.I * e6_m[p][r][c][1] for p in range(15)] for c in (0, j_idx) for r in range(4)])
        ns = mat.nullspace()
        require(len(ns) == 7, "annihilator dim 7 for " + name)
        vs, ss = [], []
        for vec in ns:
            vm = [[Z0] * 5 for _ in range(5)]
            sv = [Z0] * 5
            for p, (a, b) in enumerate(PAIRS6):
                val = sp.expand(vec[p])
                rv, iv = sp.re(val), sp.im(val)
                require(bool(rv.is_Integer and iv.is_Integer), "integer Z[i] nullspace")
                zv = (int(rv), int(iv))
                if b < 5:
                    vm[a][b] = zv
                    vm[b][a] = (-zv[0], -zv[1])
                else:
                    sv[a] = zv
            vs.append(vm)
            ss.append(sv)
        ms = [[[gsc(EC[a], vs[i][a][b]) for b in range(5)] for a in range(5)] for i in range(7)]
        m2 = {}
        for i in range(7):
            for j in range(7):
                m2[(i, j)] = [
                    [
                        (
                            sum(ms[i][a][c][0] * ms[j][c][b][0] - ms[i][a][c][1] * ms[j][c][b][1] for c in range(5)),
                            sum(ms[i][a][c][0] * ms[j][c][b][1] + ms[i][a][c][1] * ms[j][c][b][0] for c in range(5)),
                        )
                        for b in range(5)
                    ]
                    for a in range(5)
                ]
        vd_t = [[Z0] * 7 for _ in range(7)]
        sd_t = [[Z0] * 7 for _ in range(7)]
        for i in range(7):
            for j in range(7):
                rv = Z0
                rs = Z0
                for a in range(5):
                    rs = gadd(rs, gsc(EC[a], gmul(ss[i][a], ss[j][a])))
                    for b in range(5):
                        rv = gadd(rv, gsc(EC[a] * EC[b], gmul(vs[i][a][b], vs[j][a][b])))
                vd_t[i][j] = rv
                sd_t[i][j] = rs

        def ssv(i, j, k, l):
            acc = Z0
            for m_i in range(5):
                if ss[i][m_i] == Z0:
                    continue
                for n_i in range(5):
                    if ss[j][n_i] == Z0:
                        continue
                    smn = gsc(EC[m_i] * EC[n_i], gmul(ss[i][m_i], ss[j][n_i]))
                    for c in range(5):
                        acc = gadd(acc, gsc(EC[c], gmul(smn, gmul(vs[k][m_i][c], vs[l][n_i][c]))))
            return acc

        def ev512(i, j, k, l):
            acc = gmul(vd_t[i][j], vd_t[k][l])
            am, bm_ = m2[(i, j)], m2[(k, l)]
            t4 = Z0
            for a in range(5):
                for b in range(5):
                    t4 = gadd(t4, gmul(am[a][b], bm_[b][a]))
            acc = gadd(acc, gsc(-4, t4))
            acc = gadd(acc, gsc(-4, gmul(sd_t[i][k], sd_t[j][l])))
            acc = gadd(acc, gsc(4, gmul(sd_t[i][k], vd_t[j][l])))
            acc = gadd(acc, gsc(-8, gadd(ssv(i, j, k, l), ssv(i, k, l, j))))
            ep = Z0
            for (m_i, n_i, p_i, q_i, l_i), sg in EPS_LIST:
                vi = vs[i][m_i][n_i]
                sl = ss[l][l_i]
                if vi == Z0 or sl == Z0:
                    continue
                vsl = gmul(vi, sl)
                for a in range(5):
                    vj = vs[j][p_i][a]
                    vk = vs[k][q_i][a]
                    if vj != Z0 and vk != Z0:
                        ep = gadd(ep, gsc(sg * EC[a], gmul(vsl, gmul(vj, vk))))
            return gadd(acc, gsc(-8, ep))

        for idx, (i, j) in enumerate(sp7):
            for k, l in sp7[idx:]:
                tup = (i, j, k, l)
                tot = Z0
                for a, b, c, d in p8:
                    tot = gadd(tot, ev512(tup[a], tup[b], tup[c], tup[d]))
                require(tot == Z0, "2603.18180 (5.12) vanishes on " + name)

    # 4e. L_{F^4} FG fall-off in AdS_5 (C_112), including tangential Box_{(0)} v
    z, v_s, w_s, t2_s, bv_s = sp.symbols("z v w t2 box0_v")
    x1_z = 1 + z ** 2 * v_s + z ** 4 * w_s
    x3_z = 1 / x1_z ** 2
    y1_z = 1 / (2 * x1_z)
    y3_z = (2 * x1_z - x3_z) / (2 * x1_z ** 2)
    m_z = (2 * x1_z + x3_z) / 2
    r_hot = 20 + 8 * v_s ** 2 * z ** 4

    def box_fg(h):
        hs = sp.expand(sp.series(h, z, 0, 6).removeO())
        h0_c, h1_c, h2_c = hs.coeff(z, 0), hs.coeff(z, 1), hs.coeff(z, 2)
        require(
            (not h0_c.has(v_s, w_s)) and h1_c == 0 and (not h2_c.has(w_s)) and (not h2_c.diff(v_s).has(v_s, w_s)),
            "FG h_0 const, h_1 = 0, h_2 linear in v",
        )
        sg = z ** (-5) * (1 + Q(1, 2) * t2_s * z ** 2)
        rad = sp.series(sp.diff(sg * z ** 2 * sp.diff(hs, z), z) / sg, z, 0, 5).removeO()
        return rad + z ** 4 * h2_c.diff(v_s) * bv_s

    def nf_minus(fx, f1, f3, f11, f13, f33):
        d1 = z * sp.diff(x1_z, z)
        d3 = z * sp.diff(x3_z, z)
        dm2 = -(f11 * d1 ** 2 + 2 * f13 * d1 * d3 + f33 * d3 ** 2)
        yy = 2 * (f11 * y1_z ** 2 + 2 * f13 * y1_z * y3_z + f33 * y3_z ** 2)
        tl = 2 * (f1 * y1_z + f3 * y3_z)
        return sp.expand(sp.series(box_fg(fx) + Q(1, 4) * r_hot * fx + Q(1, 2) * dm2 + yy - 2 * m_z * tl, z, 0, 5).removeO())

    eom_fg = sp.expand(z ** 4 * (2 * t2_s * v_s + 4 * w_s + bv_s))
    require(nf_minus(x1_z ** 2 / 2, x1_z, 0, 1, 0, 0) == eom_fg, "C_112 V_3 EOM FG")
    require(nf_minus(x1_z * x3_z, x3_z, x1_z, 0, 1, 0) == sp.expand(-eom_fg), "C_112 V_1 EOM FG")
    nf33_raw = nf_minus(x3_z ** 2 / 2, 0, x3_z, 0, 0, 1)
    require(nf33_raw.coeff(bv_s) == -2 * z ** 4, "L_{F^4} f=(X^3)^2/2 raw Box_{(0)} v")
    nf33 = sp.expand(nf33_raw.subs({w_s: -Q(1, 2) * t2_s * v_s - Q(1, 4) * bv_s}, simultaneous=True))
    require(nf33 == 36 * v_s ** 2 * z ** 4, "L_{F^4} f=(X^3)^2/2 FG O(z^4)")
    print("SEC 4 PASS: 5D Schouten/eps.eps, gauged C_112 L_Log, sl(4,C) 3060 tuples, (5.12) both orbits (2x406), L_{F^4} FG")


# ---------------------------------------------------------------------------
# Section 5: AdS_5 FG boundary, Reall-Santos, Nester-Witten, CS transgression
# ---------------------------------------------------------------------------

def verify_sec5_fg_and_nester(cl):
    z, t2, s2, q2, l0, l2, l4, al, ell = sp.symbols("z t2 s2 q2 l0 l2 l4 al ell")
    # 5a. AdS_5 vacuum, radius, and protected Delta = 2 mass
    v_x = -6 - 3 * q2 * z ** 4
    gx2 = 2 * (1 + q2 * z ** 4)
    d_crt_fg = sp.series(-Q(1, 32) * (6 * v_x + 18 * gx2 - Q(9, 2) * 4 * q2 * z ** 4), z, 0, 6).removeO()
    require(sp.expand(d_crt_fg) == 0, "D_CRT = O(z^6) in AdS_5 FG")
    lamx_fg = l0 + z ** 2 * l2 + z ** 4 * l4
    dv_per = -(Q(4, 3) * v_x ** 2 + 18 * gx2 * v_x + 27 * gx2 ** 2)
    dv = lamx_fg * dv_per
    require(sp.expand(sp.series(120 - 2 * dv_per, z, 0, 6).removeO() + 120 * q2 * z ** 4) == 0, "120 - 2 dV_per")
    require(sp.expand(sp.series(120 * lamx_fg - 2 * dv, z, 0, 6).removeO() + 120 * l0 * q2 * z ** 4) == 0, "120 (lam.X) - 2 dV")
    f_ell = ell ** 5 * (-20 / ell ** 2 + 12 - 120 * al * l0 + 120 * al * l0 / ell ** 4)
    require(sp.expand(sp.series(f_ell.diff(ell).subs({ell: 1 + 4 * al * l0}, simultaneous=True), al, 0, 2).removeO()) == 0, "ell = 1 + 4 al l0")
    m2_ell2 = sp.series(-4 * (1 - 20 * al * l0) / (1 - 12 * al * l0) * (1 + 4 * al * l0) ** 2, al, 0, 2).removeO()
    require(sp.expand(m2_ell2 + 4) == 0, "m^2 ell^2 = -4 + O(al^2)")

    # 5b. FG expansion of I_GH^{(1)}, I_count^{(1)}, I_GH^{(0)}, I_count^{(0)}
    def fg_pieces(q2v, l2v, l4v):
        t4 = s2 / 4 - q2v
        trk = 4 - z ** 2 * t2 + z ** 4 * (s2 - 2 * t4)
        trk2 = 4 - 2 * z ** 2 * t2 + z ** 4 * (3 * s2 - 4 * t4)
        trk3 = 4 - 3 * z ** 2 * t2 + z ** 4 * (6 * s2 - 6 * t4)
        r_rr = sp.expand(z * sp.diff(trk, z) - trk2)
        require(sp.expand(r_rr - (-4 + 4 * q2v * z ** 4)) == 0, "FG R_{rho rho} Einstein eq")
        r0 = -6 * t2
        trg2r0 = -2 * s2 - t2 ** 2
        rh = z ** 2 * r0 - z ** 4 * trg2r0
        gk = -rh - z ** 4 * (trg2r0 - r0 * t2 / 2)
        j_sc = trk ** 3 / 3 - trk * trk2 + 2 * trk3 / 3
        xbx = 1 + Q(1, 2) * q2v * z ** 4
        my_per = sp.expand(sp.series(4 * (j_sc + 2 * gk), z, 0, 5).removeO())
        ct_per = sp.expand(sp.series(-32 * xbx ** 3 + 4 * xbx ** 2 * rh, z, 0, 5).removeO())
        sh = z ** (-4) * (1 + Q(1, 2) * t2 * z ** 2 + (Q(1, 2) * t4 + Q(1, 8) * t2 ** 2 - Q(1, 4) * s2) * z ** 4)
        lamx = l0 + z ** 2 * l2v + z ** 4 * l4v
        my_d = sp.expand(sp.series(sh * lamx * my_per, z, 0, 1).removeO())
        ct_d = sp.expand(sp.series(sh * lamx * ct_per, z, 0, 1).removeO())
        gh0_d = sp.expand(sp.series(sh * (-2 * trk), z, 0, 1).removeO())
        ct0_d = sp.expand(sp.series(sh * (6 * xbx + rh / 2), z, 0, 1).removeO())
        return my_per, ct_per, my_d, ct_d, gh0_d, ct0_d

    mp, cp, md, cd, gh0, ct0 = fg_pieces(q2, l2, l4)
    _, _, md0, cd0, gh00, ct00 = fg_pieces(0, 0, 0)
    require(sp.expand(mp + cp - 12 * (s2 - t2 ** 2) * z ** 4) == 0, "I_GH^(1) + I_count^(1) FG")
    require(sp.expand((mp + cp).subs({t2: -1, s2: 1}, simultaneous=True)) == 0, "I_GH^(1) + I_count^(1) = 0 on S^1 x S^3")
    require(sp.expand((md + cd) - (md0 + cd0)) == 0, "Delta(I_GH^(1) + I_count^(1)) = 0")
    dm_fixed = sp.expand(md - md0)
    dm_vm = sp.expand(md - sp.series((1 - Q(1, 2) * q2 * z ** 4) * md0, z, 0, 1).removeO())
    require(sp.expand(dm_fixed - (32 * l2 / z ** 2 + 40 * l2 * t2 + 32 * l0 * q2 + 32 * l4)) == 0, "Delta I_GH^(1) no CT fixed z_c")
    require(sp.expand(dm_vm - (32 * l2 / z ** 2 + 40 * l2 * t2 + 48 * l0 * q2 + 32 * l4)) == 0, "Delta I_GH^(1) no CT vol-matched")
    require(sp.expand(gh0 - gh00) == 0 and sp.expand(ct0 - ct00) == 0, "2d Delta I_GH^(0) and I_count^(0) fixed z_c")
    dct0_vm = sp.expand(ct0 - sp.series((1 - Q(1, 2) * q2 * z ** 4) * ct00, z, 0, 1).removeO())
    require(dct0_vm == 3 * q2, "2d Delta I_count^(0) vol-matched = 3 q2")
    q2_avg = sp.Symbol("q2_avg")
    dm_vm_avg = sp.expand(md - sp.series((1 - Q(1, 2) * q2_avg * z ** 4) * md0, z, 0, 1).removeO())
    require(
        sp.expand(dm_vm_avg - (32 * l2 / z ** 2 + 40 * l2 * t2 + 32 * l0 * q2 + 16 * l0 * q2_avg + 32 * l4)) == 0,
        "Delta I_GH^(1) no CT integrated vol-matched",
    )
    dct0_vm_avg = sp.expand(ct0 - sp.series((1 - Q(1, 2) * q2_avg * z ** 4) * ct00, z, 0, 1).removeO())
    require(dct0_vm_avg == 3 * q2_avg, "2d Delta I_count^(0) integrated vol-matched")

    # 5c. Exact Nester-Witten Clifford identities (i)-(v) and AdS_5/flat evaluation
    bm = cl["bm"]
    b_i, b_gu, b_gd, b_gu2, b_gd2, b_gd3, b_gu3 = (
        cl["b_i"], cl["b_gu"], cl["b_gd"], cl["b_gu2"], cl["b_gd2"], cl["b_gd3"], cl["b_gu3"]
    )
    cz, cadd_b, _, _, _, _, _, canti, csym = make_cops(cl, 0)
    for a, b in PAIRS:
        # Exact-divergence check: sum_c g_c g^{abc} == sum_c g^{abc} g_c == 3 g^{ab}
        ml, mr, m3 = cz(), cz(), cz()
        for c in range(5):
            if c != a and c != b:
                cadd_b(ml, bm(b_gd[c], b_gu3[(a, b, c)]), 1)
                cadd_b(mr, bm(b_gu3[(a, b, c)], b_gd[c]), 1)
        cadd_b(m3, b_gu2[a][b], 3)
        require(ml == m3 and mr == m3, "Nester exact-divergence g_c g^{abc} = 3 g^{ab}")
        for c in range(5):
            if c == a or c == b:
                continue
            for d, e in PAIRS:
                m = cz()
                cadd_b(m, bm(b_gu3[(a, b, c)], b_gd2[d][e]), 1)
                ex = cz()
                cadd_b(ex, b_i, eps5(a, b, c, d, e) * ETA[d] * ETA[e])
                for x, y, w in ((a, b, c), (b, c, a), (c, a, b)):
                    if (x, y) == (d, e):
                        cadd_b(ex, b_gu[w], -1)
                    elif (x, y) == (e, d):
                        cadd_b(ex, b_gu[w], 1)
                require(canti(m) == ex, "Nester (i)")
            for d in range(5):
                m = cz()
                cadd_b(m, bm(b_gu3[(a, b, c)], b_gd[d]), 1)
                ex = cz()
                for x, y, w in ((a, b, c), (b, c, a), (c, a, b)):
                    if w == d:
                        cadd_b(ex, b_gu2[x][y], 1)
                require(csym(m) == ex, "Nester (ii)")
        for d, e in PAIRS:
            m = cz()
            for c in range(5):
                if c == a or c == b:
                    continue
                if c != d and c != e:
                    cadd_b(m, bm(b_gu3[(a, b, c)], b_gd3[(c, d, e)]), 6 * ETA[d] * ETA[e])
                cadd_b(m, bm(b_gu3[(a, b, c)], bm(b_gd[c], b_gu2[d][e])), -4)
            ex = cz()
            if (a, b) == (d, e):
                cadd_b(ex, b_i, -6 * ETA[d] * ETA[e])
            for f in range(5):
                sg = eps5(a, b, d, e, f)
                if sg:
                    cadd_b(ex, b_gd[f], -6 * sg)
            require(canti(m) == ex, "Nester (iv)")
    for a, b, c in itertools.combinations(range(5), 3):
        m, ex = cz(), cz()
        cadd_b(m, b_gu3[(a, b, c)], -2)
        for d, e in PAIRS:
            sg = eps5(a, b, c, d, e)
            if sg:
                cadd_b(ex, b_gd2[d][e], 2 * sg)
        require(m == ex, "Nester (v)")

    h00, h03, h30, h33 = sp.symbols("h00 h03 h30 h33")
    hs = -q2 - h00
    n_grav = 2 * (Q(3, 2) * h03 - Q(3, 2) * hs - Q(1, 2) * hs + Q(1, 2) * h03 - Q(3, 2) * q2)
    require(sp.expand(n_grav - (4 * (h00 + h03) + q2)) == 0, "Nester AdS_5 2 N^{40}_grav")
    kf0 = z ** (-2) * (1 + z ** 4 * (h00 + h03))
    kf3 = -z ** (-2) * (1 + z ** 4 * (h30 + h33))
    dk40 = sp.series(
        z ** (-4) * (1 - Q(1, 2) * q2 * z ** 4) * (-1)
        * (z ** 2 * (1 - z ** 4 * h00) * (-z * kf0.diff(z)) + z ** 6 * h03 * (-z * kf3.diff(z))),
        z, 0, 1,
    ).removeO()
    require(sp.expand(-(dk40 + 2 * z ** (-4)) + n_grav) == 0, "AdS_5 Komar = -2 N^{40}_grav")
    r, u_r, mu, cc = sp.symbols("r u_r mu cc")
    e4 = 1 + cc / (2 * r ** 2)
    r0 = r * (1 + cc / (2 * r ** 2))
    gtt = 1 - mu / r ** 2
    dgh_expr = sp.cancel((-2 * (3 * r0.diff(r) / (e4 * r0) + gtt.diff(r) / (2 * e4 * gtt) - 3 / r0) * r0 ** 3).subs({r: 1 / u_r}, simultaneous=True))
    dgh_n, dgh_d = sp.fraction(dgh_expr)
    require(dgh_d.subs({u_r: 0}, simultaneous=True) != 0, "flat dGH finite at r=oo")
    dgh = sp.expand(dgh_n.subs({u_r: 0}, simultaneous=True) / dgh_d.subs({u_r: 0}, simultaneous=True))
    dkom = sp.expand(sp.cancel((gtt.diff(r) * r ** 3).subs({r: 1 / u_r}, simultaneous=True)).subs({u_r: 0}, simultaneous=True))
    require(sp.expand(dgh - (6 * cc - 2 * mu)) == 0 and sp.expand(dgh + dkom - 6 * cc) == 0, "flat dGH + dKom = 6 c")

    # 5d. Chern-Simons transgression integrals (even-degree commuting forms F, R, dk, scalars p, L)
    t, f1, f2, f3, p1, p2, p3, dk, rr, rl, ll = sp.symbols("t f1 f2 f3 p1 p2 p3 dk rr rl ll")
    ft1, ft2, ft3 = f1 + t * p1 * dk, f2 + t * p2 * dk, f3 + t * p3 * dk
    tr_cub = sp.integrate(p1 * ft2 * ft3 + ft1 * p2 * ft3 + ft1 * ft2 * p3, (t, 0, 1))
    bv_cub = sp.expand((f1 + p1 * dk) * (f2 + p2 * dk) * (f3 + p3 * dk) - f1 * f2 * f3)
    require(sp.expand(tr_cub * dk - bv_cub) == 0, "cubic CS transgression")
    tr_mix = sp.integrate(p1 * (rr + 2 * t * rl * dk + t ** 2 * ll * dk ** 2) + 2 * ft1 * (rl + t * ll * dk), (t, 0, 1))
    bv_mix = sp.expand((f1 + p1 * dk) * (rr + 2 * rl * dk + ll * dk ** 2) - f1 * rr)
    require(sp.expand(tr_mix * dk - bv_mix) == 0, "mixed CS transgression")

    # Stage-2 collar on [1/2, 1]_t x (S^1 x S^3) in ON coframe (e^0, e^1, e^2, e^3, dt)
    # with e^0 = f0 dtau (de^0 = 0), e^a = (f3/2) sigma_a (de^a = -(2/f3) e^b ^ e^c cyclic).
    f3_c, k0_c, k3_c, s_c, sp_c = sp.symbols("f3_c k0_c k3_c s_c sp_c")
    z0 = sp.Integer(0)
    sc_s3 = {(1, 2, 3): -sp.Integer(2) / f3_c, (2, 1, 3): sp.Integer(2) / f3_c, (3, 1, 2): -sp.Integer(2) / f3_c}
    k_diag = (k0_c, k3_c, k3_c, k3_c)

    def f_add(dst, seq, val):
        if val == 0 or len(set(seq)) != len(seq):
            return
        sg = 1
        for u_i in range(len(seq)):
            for v_i in range(u_i + 1, len(seq)):
                if seq[u_i] > seq[v_i]:
                    sg = -sg
        key = tuple(sorted(seq))
        dst[key] = dst.get(key, z0) + sg * val

    def f_wedge(fa, fb):
        out = {}
        for ka, va in fa.items():
            for kb, vb in fb.items():
                f_add(out, ka + kb, va * vb)
        return out

    def f_d1(fa):
        out = {}
        for (m_i,), va in fa.items():
            f_add(out, (4, m_i), sp.diff(va, s_c) * sp_c)
            for (a_i, b_i, c_i), cv in sc_s3.items():
                if a_i == m_i:
                    f_add(out, (b_i, c_i), va * cv)
        return out

    for eta_c in ((1, 1, 1, 1, 1), (-1, 1, 1, 1, 1), (1, -1, -1, -1, -1)):
        om = [[{} for _ in range(5)] for _ in range(5)]
        for a_i, b_i, c_i in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
            om[a_i][b_i] = {(c_i,): -sp.Integer(1) / f3_c}
            om[b_i][a_i] = {(c_i,): sp.Integer(1) / f3_c}
        for i in range(4):
            om[i][4] = {(i,): s_c * k_diag[i]}
            om[4][i] = {(i,): -eta_c[4] * eta_c[i] * s_c * k_diag[i]}
        for a_i in range(5):
            for b_i in range(5):
                for m_i in range(5):
                    mc = eta_c[a_i] * om[a_i][b_i].get((m_i,), z0) + eta_c[b_i] * om[b_i][a_i].get((m_i,), z0)
                    require(sp.cancel(mc) == 0, "stage-2 collar metric compat")
        for i in range(4):
            tor = f_d1({(i,): sp.Integer(1)})
            for j in range(4):
                for key, val in f_wedge(om[i][j], {(j,): sp.Integer(1)}).items():
                    tor[key] = tor.get(key, z0) + val
            for key in itertools.combinations(range(4), 2):
                require(sp.cancel(tor.get(key, z0)) == 0, "stage-2 collar 4D torsion-free")
        rc = [[{} for _ in range(5)] for _ in range(5)]
        dom = [[f_d1(om[a_i][b_i]) for b_i in range(5)] for a_i in range(5)]
        for a_i in range(5):
            for b_i in range(5):
                cur = dict(dom[a_i][b_i])
                for c_i in range(5):
                    for key, val in f_wedge(om[a_i][c_i], om[c_i][b_i]).items():
                        cur[key] = cur.get(key, z0) + val
                rc[a_i][b_i] = cur
        for i in range(4):
            for key in itertools.combinations(range(4), 2):
                require(sp.cancel(rc[i][4].get(key, z0)) == 0, "stage-2 R^i_4 tangential = 0")
                require(sp.cancel(rc[4][i].get(key, z0)) == 0, "stage-2 R^4_i tangential = 0")
            for j in range(4):
                for m_i in range(4):
                    require(sp.cancel(rc[i][j].get((m_i, 4), z0)) == 0, "stage-2 R^i_j dt-leg = 0")
        for key in PAIRS:
            require(sp.cancel(rc[4][4].get(key, z0)) == 0, "stage-2 R^4_4 = 0")
        tr_rr = {}
        for a_i in range(5):
            for b_i in range(5):
                for key, val in f_wedge(rc[a_i][b_i], rc[b_i][a_i]).items():
                    tr_rr[key] = tr_rr.get(key, z0) + val
        for key in itertools.combinations(range(5), 4):
            require(sp.cancel(tr_rr.get(key, z0)) == 0, "stage-2 tr(R_C ^ R_C) = 0")
        cs3 = {}
        for a_i in range(5):
            for b_i in range(5):
                for key, val in f_wedge(om[a_i][b_i], dom[b_i][a_i]).items():
                    cs3[key] = cs3.get(key, z0) - val
                for c_i in range(5):
                    for key, val in f_wedge(f_wedge(om[a_i][b_i], om[b_i][c_i]), om[c_i][a_i]).items():
                        cs3[key] = cs3.get(key, z0) - Q(2, 3) * val
        for key in itertools.combinations(range(4), 3):
            cv = sp.cancel(cs3.get(key, z0))
            require(sp.cancel(cv - cv.subs({s_c: -s_c}, simultaneous=True)) == 0, "stage-2 CS_3 even in s_C")
    print(f"SEC 5 PASS: AdS_5 FG (Delta I_GH^(1) no-CT fixed = {dm_fixed}), Nester-Witten, CS transgression, stage-2 collar")


# ---------------------------------------------------------------------------
# Section 6: Flat Euclidean SUSY Cvetic-Youm saddle (exact QQ(y, p))
# ---------------------------------------------------------------------------

def verify_sec6_flat_cy():
    kf, y, p = sp.field("y, p", sp.QQ)
    qq = sp.QQ
    h = (y + p ** 2) / y
    f = y / (y + p ** 2)
    v = (y ** 2 - 1) / y ** 2
    w = -p * (2 * p ** 2 + 3 * y) / (4 * y ** 2)
    g = [f ** 2, h / (4 * y * v), h * y / 4, h * y / 4, h * y * v / 4]
    gi = [1 / x for x in g]
    sqrtg = (y + p ** 2) / 16
    require(g[0] * g[1] * g[2] * g[3] * g[4] == sqrtg ** 2, "CY det(g)")

    sc = [[[kf.zero] * 5 for _ in range(5)] for _ in range(5)]

    def setc(a, b, c, val):
        sc[a][b][c] = val
        sc[a][c][b] = -val

    wp = w.diff(y)
    setc(0, 1, 4, wp)
    setc(0, 2, 3, -w)
    setc(2, 3, 4, -kf.one)
    setc(3, 4, 2, -kf.one)
    setc(4, 2, 3, -kf.one)
    dg = [x.diff(y) for x in g]
    gam = [[[kf.zero] * 5 for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            for c in range(5):
                val = kf.zero
                if c == 1 and a == b:
                    val += dg[a]
                if b == 1 and a == c:
                    val += dg[a]
                if a == 1 and b == c:
                    val -= dg[b]
                val += -g[a] * sc[a][c][b] + g[b] * sc[b][c][a] + g[c] * sc[c][b][a]
                gam[a][b][c] = val * gi[a] / 2
    for a in range(5):
        for b in range(5):
            for c in range(5):
                lhs = dg[a] if (c == 1 and a == b) else kf.zero
                require(lhs == g[a] * gam[a][b][c] + g[b] * gam[b][a][c], "CY metric compat")
                require(gam[a][b][c] - gam[a][c][b] == sc[a][b][c], "CY torsion-free")

    def curv(om):
        rt = [[[[kf.zero] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
        for a in range(5):
            for b in range(5):
                for c in range(5):
                    for d in range(c + 1, 5):
                        val = kf.zero
                        if c == 1:
                            val += om[a][b][d].diff(y)
                        if d == 1:
                            val -= om[a][b][c].diff(y)
                        for m in range(5):
                            if om[a][b][m] and sc[m][c][d]:
                                val += om[a][b][m] * sc[m][c][d]
                            if om[a][m][c] and om[m][b][d]:
                                val += om[a][m][c] * om[m][b][d]
                            if om[a][m][d] and om[m][b][c]:
                                val -= om[a][m][d] * om[m][b][c]
                        rt[a][b][c][d] = val
                        rt[a][b][d][c] = -val
        return rt

    rm = curv(gam)
    lm = [[-gam[a][b][0] for b in range(5)] for a in range(5)]
    for a in range(5):
        for b in range(5):
            for d in range(5):
                dl = lm[a][b].diff(y) if d == 1 else kf.zero
                for m in range(5):
                    dl += gam[a][m][d] * lm[m][b] - lm[a][m] * gam[m][b][d]
                require(rm[a][b][0][d] == dl, "CY iota_K R = D L")
    om_t = [[[kf.zero if c == 0 else gam[a][b][c] for c in range(5)] for b in range(5)] for a in range(5)]
    rt = curv(om_t)
    for a in range(5):
        for b in range(5):
            for d in range(5):
                require(rt[a][b][0][d] == 0, "CY iota_K R_tilde = 0")

    # 4D Eguchi-Hanson base curvature
    geh = [kf.one, 1 / (4 * y * v), y / 4, y / 4, y * v / 4]
    gieh = [1 / x for x in geh]
    dgeh = [x.diff(y) for x in geh]
    gam_eh = [[[kf.zero] * 5 for _ in range(5)] for _ in range(5)]
    for a in range(1, 5):
        for b in range(1, 5):
            for c in range(1, 5):
                val = (dgeh[a] if (c == 1 and a == b) else kf.zero) + (dgeh[a] if (b == 1 and a == c) else kf.zero) - (dgeh[b] if (a == 1 and b == c) else kf.zero)
                val += -geh[a] * sc[a][c][b] + geh[b] * sc[b][c][a] + geh[c] * sc[c][b][a]
                gam_eh[a][b][c] = val * gieh[a] / 2
    reh = curv(gam_eh)

    c0 = kf(2) / (3 + 2 * p ** 2)
    eta_re = [c0, kf.zero, kf.zero, kf.zero, -c0 * w - p / (2 * y)]
    a_re = [f - c0, kf.zero, kf.zero, kf.zero, c0 * w + p / (2 * y)]
    ys, ps = y.as_expr(), p.as_expr()
    require(sp.cancel(eta_re[4].as_expr()).subs({ys: 1}, simultaneous=True) == 0, "CY eta regular at y=1")
    require(sp.cancel(a_re[4].as_expr()).subs({ys: 1}, simultaneous=True) == 0, "CY A regular at y=1")

    def d1(u):
        out = [[kf.zero] * 5 for _ in range(5)]
        for c in range(5):
            for d in range(c + 1, 5):
                val = (u[d].diff(y) if c == 1 else kf.zero) - (u[c].diff(y) if d == 1 else kf.zero)
                for m in range(5):
                    if u[m] and sc[m][c][d]:
                        val += u[m] * sc[m][c][d]
                out[c][d] = val
                out[d][c] = -val
        return out

    f_re = d1(a_re)
    deta_re = d1(eta_re)
    for d in range(5):
        require(deta_re[0][d] == 0, "CY d(eta) basic")

    ric = [[sum(rm[m][a][m][b] for m in range(5)) for b in range(5)] for a in range(5)]
    rsc = sum(gi[a] * ric[a][a] for a in range(5))
    fre2 = sum(f_re[a][b] ** 2 * gi[a] * gi[b] for a in range(5) for b in range(5))
    for a in range(5):
        for b in range(5):
            rhs = -qq(3, 2) * sum(f_re[a][c] * f_re[b][c] * gi[c] for c in range(5))
            if a == b:
                rhs += qq(1, 4) * g[a] * fre2
            require(ric[a][b] == rhs, "CY Einstein")
    for a, b in PAIRS:
        if (a, b) not in ((0, 1), (1, 4), (2, 3)):
            require(f_re[a][b] == 0, "CY F_re zero component")
    s234 = sqrtg * f_re[0][1] * gi[0] * gi[1]
    s023 = sqrtg * f_re[1][4] * gi[1] * gi[4]
    s014 = sqrtg * f_re[2][3] * gi[2] * gi[3]
    require(s234.diff(y) + s023 * wp - s014 * w == -2 * f_re[1][4] * f_re[2][3], "CY Maxwell 1234 (s_cs = -1)")
    require(-s023.diff(y) - s014 == -2 * f_re[0][1] * f_re[2][3], "CY Maxwell 0123 (s_cs = -1)")
    dsf = {q4: kf.zero for q4 in itertools.combinations(range(5), 4)}

    def add4(seq, val):
        if not val or len(set(seq)) != 4:
            return
        sg = 1
        for u_i in range(4):
            for v_i in range(u_i + 1, 4):
                if seq[u_i] > seq[v_i]:
                    sg = -sg
        key = tuple(sorted(seq))
        dsf[key] += sg * val

    for i_t, j_t, k_t in itertools.combinations(range(5), 3):
        sf_v = kf.zero
        for a, b in PAIRS:
            sg = eps5(a, b, i_t, j_t, k_t)
            if sg and f_re[a][b]:
                sf_v += sg * sqrtg * f_re[a][b] * gi[a] * gi[b]
        if not sf_v:
            continue
        add4((1, i_t, j_t, k_t), sf_v.diff(y))
        for a, b in PAIRS:
            if sc[i_t][a][b]:
                add4((a, b, j_t, k_t), sf_v * sc[i_t][a][b])
            if sc[j_t][a][b]:
                add4((i_t, a, b, k_t), -sf_v * sc[j_t][a][b])
            if sc[k_t][a][b]:
                add4((i_t, j_t, a, b), sf_v * sc[k_t][a][b])
    for a, b, c, d in itertools.combinations(range(5), 4):
        ff_w = 2 * (f_re[a][b] * f_re[c][d] - f_re[a][c] * f_re[b][d] + f_re[a][d] * f_re[b][c])
        require(dsf[(a, b, c, d)] + ff_w == 0, f"CY Maxwell 4-form {a}{b}{c}{d} (s_cs = -1)")
    s_cs = -1

    riem2 = sum(
        g[a] * gi[b] * gi[c] * gi[d] * rm[a][b][c][d] ** 2
        for a in range(5) for b in range(5) for c in range(5) for d in range(5)
        if rm[a][b][c][d]
    )
    ric2 = sum(ric[a][b] ** 2 * gi[a] * gi[b] for a in range(5) for b in range(5))
    xgb = riem2 - 4 * ric2 + rsc ** 2
    rff = sum(
        rm[a][b][c][d] * gi[b] * gi[c] * gi[d] * f_re[a][b] * f_re[c][d]
        for a in range(5) for b in range(5) if f_re[a][b]
        for c in range(5) for d in range(5) if f_re[c][d] and rm[a][b][c][d]
    )
    ricff = sum(ric[a][c] * f_re[a][b] * f_re[c][b] * gi[a] * gi[b] * gi[c] for a in range(5) for b in range(5) for c in range(5))
    cff = rff - qq(4, 3) * ricff + qq(1, 6) * rsc * fre2
    mf = [[gi[a] * f_re[a][b] for b in range(5)] for a in range(5)]
    mf2 = [[sum(mf[a][c] * mf[c][b] for c in range(5)) for b in range(5)] for a in range(5)]
    fre4 = sum(mf2[a][b] * mf2[b][a] for a in range(5) for b in range(5))
    l4_gb = xgb + qq(3, 2) * cff + qq(9, 8) * fre4
    l4_r2 = riem2 + qq(3, 2) * rff + qq(5, 4) * fre2 ** 2 - qq(39, 8) * fre4
    require(l4_gb == l4_r2, "CY L4_GB == L4_R2")

    def rr_comp(rten):
        c1234, c0123 = kf.zero, kf.zero
        for a in range(5):
            for b in range(5):
                pa, qb = rten[a][b], rten[b][a]
                c1234 -= (
                    pa[1][2] * qb[3][4] + pa[3][4] * qb[1][2]
                    - pa[1][3] * qb[2][4] - pa[2][4] * qb[1][3]
                    + pa[1][4] * qb[2][3] + pa[2][3] * qb[1][4]
                )
                c0123 -= (
                    pa[0][1] * qb[2][3] + pa[2][3] * qb[0][1]
                    - pa[0][2] * qb[1][3] - pa[1][3] * qb[0][2]
                    + pa[0][3] * qb[1][2] + pa[1][2] * qb[0][3]
                )
        return c1234, c0123

    rr_1234, rr_0123 = rr_comp(rm)
    rrt_1234, rrt_0123 = rr_comp(rt)
    rreh_1234, rreh_0123 = rr_comp(reh)
    require(rrt_0123 == 0 and rreh_0123 == 0, "CY R_tilde^2 and R_EH^2 basic")

    rl_14 = -sum(rm[a][b][1][4] * lm[b][a] for a in range(5) for b in range(5))
    rl_23 = -sum(rm[a][b][2][3] * lm[b][a] for a in range(5) for b in range(5))
    ll = -sum(lm[a][b] * lm[b][a] for a in range(5) for b in range(5))
    # Pointwise check of R_tilde^2 - R^2 = d[th^0 ^ (2 RL + d(th^0) LL)]
    t14 = 2 * rl_14 + wp * ll
    t23 = 2 * rl_23 - w * ll
    require(rrt_1234 - rr_1234 == wp * t23 - w * t14, "CY pointwise transgression 1234")
    require(rrt_0123 - rr_0123 == -t23.diff(y) - t14, "CY pointwise transgression 0123")
    bvab_bdy = -(deta_re[1][4] * t23 + deta_re[2][3] * t14)

    def int_1_oo(fe, name: str):
        ap = sp.apart(fe.as_expr(), ys)
        total, log_sum, log_part = sp.Integer(0), sp.Integer(0), sp.Integer(0)
        for tr in sp.Add.make_args(ap):
            num, den = sp.fraction(tr)
            if den == 1:
                require(tr == 0, name + " nonzero poly term")
                continue
            fd = sp.factor_list(den, ys)
            require(len(fd[1]) == 1 and sp.degree(fd[1][0][0], ys) == 1 and not num.has(ys), name + " linear factor")
            lin, k = fd[1][0]
            coeff = num / fd[0]
            lc = sp.Poly(lin, ys).LC()
            val1 = lin.subs({ys: 1}, simultaneous=True)
            require(lin in (ys, ys + ps ** 2) and val1 != 0, name + " pole factor outside {y, y+p^2}")
            if k == 1:
                log_sum += coeff / lc
                log_part -= (coeff / lc) * sp.log(val1 / lc)
            else:
                total += coeff * val1 ** (1 - k) / (lc * (k - 1))
        require(sp.cancel(log_sum) == 0, name + " log cancellation at oo")
        return sp.factor(total) + sp.expand(log_part)

    pref = ps * (3 + 2 * ps ** 2) / 2
    aff = 2 * a_re[0] * f_re[1][4] * f_re[2][3] + 2 * a_re[4] * f_re[0][1] * f_re[2][3]
    edede = 2 * eta_re[0] * deta_re[1][4] * deta_re[2][3]
    i2_gi = int_1_oo((-rsc - qq(3, 4) * fre2) * sqrtg, "I2_GI")
    i2_cs = int_1_oo(s_cs * aff, "I2_CS")
    i2_eta = int_1_oo(-s_cs * edede, "I2_eta")

    # GHY and Myers boundary terms
    h00, h04, h44, h22 = f ** 2, f ** 2 * w, f ** 2 * w ** 2 + g[4], g[2]
    det04 = h00 * h44 - h04 ** 2
    hi00, hi04, hi44 = h44 / det04, -h04 / det04, h00 / det04
    kt00 = (hi00 * h00.diff(y) + hi04 * h04.diff(y)) / 2
    kt04 = (hi00 * h04.diff(y) + hi04 * h44.diff(y)) / 2
    kt40 = (hi04 * h00.diff(y) + hi44 * h04.diff(y)) / 2
    kt44 = (hi04 * h04.diff(y) + hi44 * h44.diff(y)) / 2
    kt22 = h22.diff(y) / (2 * h22)
    trk = kt00 + kt44 + 2 * kt22
    trk2 = kt00 ** 2 + 2 * kt04 * kt40 + kt44 ** 2 + 2 * kt22 ** 2
    trk3 = (
        kt00 * (kt00 ** 2 + kt04 * kt40) + kt04 * (kt40 * kt00 + kt44 * kt40)
        + kt40 * (kt00 * kt04 + kt04 * kt44) + kt44 * (kt40 * kt04 + kt44 ** 2) + 2 * kt22 ** 3
    )
    # Matched flat S^1 x B^4 at R_0^2 = y + p^2, beta_0/beta = f = y/(y+p^2): -2 (beta_0/beta) (R_0^3/8) (3/R_0) = -(3/4) y
    require(-2 * f * (y + p ** 2) * qq(3, 8) == -qq(3, 4) * y, "CY matched flat GHY = -(3/4) y")
    di2_inv = sp.cancel(((-2 * sqrtg * gi[1] * trk).as_expr() + Q(3, 4) * ys).subs({ys: 1 / ys}, simultaneous=True))
    di2_n, di2_d = sp.fraction(di2_inv)
    require(di2_d.subs({ys: 0}, simultaneous=True) != 0, "CY dGH finite at y=oo")
    di2_gh = sp.cancel(di2_n.subs({ys: 0}, simultaneous=True) / di2_d.subs({ys: 0}, simultaneous=True))
    require(sp.cancel(pref * (i2_gi + i2_cs + di2_gh) - ps ** 3 / 4) == 0, "CY I2_total = p^3/4")
    require(sp.cancel(pref * i2_eta - ps ** 3 / 4) == 0, "CY I2_eta = p^3/4")

    idx4 = (0, 2, 3, 4)
    gam4 = [[[kf.zero] * 5 for _ in range(5)] for _ in range(5)]
    for a in idx4:
        for b in idx4:
            for c in idx4:
                gam4[a][b][c] = (-g[a] * sc[a][c][b] + g[b] * sc[b][c][a] + g[c] * sc[c][b][a]) * gi[a] / 2
    ric4 = [[kf.zero] * 5 for _ in range(5)]
    for a in idx4:
        for b in idx4:
            ric4[a][b] = sum(
                gam4[m][a][n] * sc[n][m][b] + gam4[m][n][m] * gam4[n][a][b] - gam4[m][n][b] * gam4[n][a][m]
                for m in idx4 for n in idx4
            )
    rsc4 = sum(gi[a] * ric4[a][a] for a in idx4)
    gk_t = sum((ric4[a][b] - (g[a] * rsc4 / 2 if a == b else kf.zero)) * gi[a] * gam[a][1][b] for a in idx4 for b in idx4)
    myers = (4 * sqrtg * gi[1] ** 2 * (trk ** 3 / 3 - trk * trk2 + 2 * trk3 / 3) + 8 * sqrtg * gi[1] * gk_t).as_expr()
    my_ser = sp.expand(sp.series(myers.subs({ys: 1 / ys}, simultaneous=True), ys, 0, 2).removeO())
    require(my_ser == -2 + 2 * ps ** 2 * ys, "CY Myers = -2 + 2 p^2 / y + O(y^{-2})")

    # 4-derivative integrals
    i4_gi = int_1_oo(-l4_gb * sqrtg, "I4_GI")
    i4_cs = int_1_oo(-2 * s_cs * (a_re[0] * rr_1234 + a_re[4] * rr_0123), "I4_CS")
    i4_r5 = int_1_oo(2 * s_cs * (eta_re[0] * rr_1234 + eta_re[4] * rr_0123), "I4_eta_R5")
    i4_rt = int_1_oo(2 * s_cs * eta_re[0] * rrt_1234, "I4_eta_Rt")
    i4_eh = int_1_oo(2 * s_cs * eta_re[0] * rreh_1234, "I4_eta_REH")
    i4_bv = int_1_oo(-2 * s_cs * bvab_bdy, "I4_bvab")
    require(sp.cancel(pref * (i4_gi + i4_cs) + 6 * ps) == 0, "CY I4_total = -6 p")
    require(sp.cancel(pref * i4_rt + 6 * ps) == 0, "CY I4_eta_Rt = -6 p")
    require(sp.cancel(pref * i4_eh + 6 * ps) == 0, "CY I4_eta_REH = -6 p")
    require(sp.cancel(pref * (i4_r5 + i4_bv) + 6 * ps) == 0, "CY I4_eta_R5 + I4_bvab = -6 p")

    # Closed-form Delta(p, u) and exact positivity for all u > 0
    u = sp.Symbol("u")
    pnum = 96 * u ** 6 + 18 * u ** 5 - 204 * u ** 4 + 73 * u ** 3 + 604 * u ** 2 + 546 * u + 156
    delta_over_p = (2 * u + 3) * (
        Q(3, 8) * (6 * u ** 2 - 13) * sp.log(1 + u) / u ** 4
        + pnum / (32 * u ** 3 * (u + 1) ** 4)
    )
    require(sp.cancel(pref * i4_r5 + 6 * ps - ps * delta_over_p.subs({u: ps ** 2}, simultaneous=True)) == 0, "CY exact Delta(u)")
    require(204 ** 2 - 4 * 96 * 604 == -190320, "P_num quadratic discriminant < 0")
    require(int(sp.Poly(pnum, u).count_roots(-sp.oo, sp.oo)) == 0, "P_num has 0 real roots")
    hu = Q(3, 8) * sp.log(1 + u) + u * pnum / (32 * (u + 1) ** 4 * (6 * u ** 2 - 13))
    q5_expr = 48 * u ** 5 + 276 * u ** 4 - 30 * u ** 3 - 1086 * u ** 2 - 1209 * u - 416
    require(sp.cancel(sp.diff(hu, u) - 3 * u ** 4 * q5_expr / (8 * (u + 1) ** 5 * (6 * u ** 2 - 13) ** 2)) == 0, "CY h'(u)")
    q5 = sp.Poly(q5_expr, u)
    q5_at_2 = int(q5_expr.subs({u: 2}, simultaneous=True))
    require(int(q5.count_roots(0, 2)) == 0 and q5_at_2 == -1466 and Fraction(13, 6) < 4, "q5 < 0 on (0, sqrt(13/6))")
    require(sp.expand(sp.series(delta_over_p, u, 0, 3).removeO() - (Q(36, 5) * u - Q(621, 80) * u ** 2)) == 0, "CY Delta u->0")
    s_inv = sp.Symbol("s", positive=True)
    log_coeff = sp.expand(sp.series((2 / s_inv + 3) * Q(3, 8) * (6 / s_inv ** 2 - 13) * s_inv ** 4, s_inv, 0, 3).removeO())
    rat_part = sp.expand(
        sp.series(
            -6 + (2 / s_inv + 3) * (
                Q(3, 8) * (6 / s_inv ** 2 - 13) * s_inv ** 4 * sp.log(1 + s_inv)
                + pnum.subs({u: 1 / s_inv}, simultaneous=True) * s_inv ** 3 / (32 * (1 / s_inv + 1) ** 4)
            ),
            s_inv, 0, 2,
        ).removeO()
    )
    require(log_coeff == Q(9, 2) * s_inv + Q(27, 4) * s_inv ** 2 and rat_part == -Q(111, 8) * s_inv, "CY I4_R5 u->oo")
    # Also check CT formula at phi = -pi p, w1 = w2 = pi i, k_111 = 3 pi / (2 G), k_1 = -24 pi alpha lambda / G
    phi_cy, w_cy = -sp.pi * ps, sp.pi * sp.I
    require(sp.cancel(Q(3, 2) * sp.pi * phi_cy ** 3 / (6 * w_cy ** 2) - sp.pi ** 2 * ps ** 3 / 4) == 0, "CY I2 matches CT")
    require(sp.cancel(-(-24 * sp.pi) * phi_cy * (2 * w_cy ** 2 - 4 * sp.pi ** 2) / (24 * w_cy ** 2) + 6 * sp.pi ** 2 * ps) == 0, "CY I4 matches CT")
    d1_val = sp.expand(delta_over_p.subs({u: 1}, simultaneous=True))
    require(d1_val == Q(6445, 512) - Q(105, 8) * sp.log(2), "CY Delta/p at u=1")

    flint.ctx.dps = 50
    d1_arb = flint.arb(6445) / 512 - (flint.arb(105) / 8) * flint.arb(2).log()
    arb_in_open(d1_arb, flint.arb(3490333880) / 10 ** 9, flint.arb(3490333881) / 10 ** 9, "CY Delta/p(1) arb")
    # Also verify elementary rational bound log(2) < 7/10 => Delta/p(1) > 1741/512
    arb_in_open(flint.arb(2).log(), flint.arb(69) / 100, flint.arb(7) / 10, "log 2 < 7/10")
    require(Fraction(6445, 512) - Fraction(105, 8) * Fraction(7, 10) == Fraction(1741, 512), "CY u=1 rational lower bound")

    # Smoothness at y = a (general a > 0, p > 0)
    a_s, p_s, rho = sp.symbols("a p rho", positive=True)
    ha = (a_s + p_s ** 2) / a_s
    yr = a_s + 2 * rho ** 2 / ha
    hr = (yr + p_s ** 2) / yr
    fr = 1 / hr
    vr = (yr ** 2 - a_s ** 2) / yr ** 2
    wr = -a_s * p_s * (2 * p_s ** 2 + 3 * yr) / (4 * yr ** 2)
    wa = -p_s * (3 * a_s + 2 * p_s ** 2) / (4 * a_s)
    require(sp.cancel(hr * yr.diff(rho) ** 2 / (4 * yr * vr)).subs({rho: 0}, simultaneous=True) == 1, "CY g_rr(0) = 1")
    require(sp.cancel((fr ** 2 * (wr - wa) ** 2 + hr * yr * vr / 4) / rho ** 2).subs({rho: 0}, simultaneous=True) == 1, "CY g_00/rho^2(0) = 1")
    g03_0 = sp.cancel((fr ** 2 * wr * (wr - wa) + hr * yr * vr / 4) / rho ** 2).subs({rho: 0}, simultaneous=True)
    require(sp.cancel(g03_0 - a_s * (8 * a_s ** 2 + 15 * a_s * p_s ** 2 + 6 * p_s ** 4) / (8 * (a_s + p_s ** 2) ** 3)) == 0, "CY g_03/rho^2(0)")
    g33_0 = sp.cancel(fr ** 2 * wr ** 2 + hr * yr * vr / 4).subs({rho: 0}, simultaneous=True)
    require(sp.cancel(g33_0 - p_s ** 2 * (3 * a_s + 2 * p_s ** 2) ** 2 / (16 * (a_s + p_s ** 2) ** 2)) == 0, "CY g_33(0)")
    print(f"SEC 6 PASS: flat CY I2=p^3/4, I4=I4_Rt=I4_EH=-6p, Delta(u)>0, Delta(1)/p={d1_val} in (3.490333880, 3.490333881)")


# ---------------------------------------------------------------------------
# Section 7: Gauged unequal-charge C_112 AdS_5 SUSY black hole (t1=t2=2, t3=3, m=1)
# ---------------------------------------------------------------------------

def verify_sec7_ads_c112_bh():
    kf, y = sp.field("y", sp.QQ)
    qq = sp.QQ
    g = kf.one
    gdw2 = 2 * g ** 2
    t1, t3 = qq(2), qq(3)
    s1, c1 = (t1 - 1 / t1) / 2, (t1 + 1 / t1) / 2
    s3, c3 = (t3 - 1 / t3) / 2, (t3 + 1 / t3) / 2
    a = qq(1) / (t1 * t1 * t3)
    m = qq(1)
    h1 = 1 + 2 * m * s1 ** 2 / y
    h3 = 1 + 2 * m * s3 ** 2 / y
    hprod = h1 ** 2 * h3
    scomb = 2 * s1 * s1 * s3 * (c1 * c1 * c3 - s1 * s1 * s3) - s1 ** 4 - 2 * s1 ** 2 * s3 ** 2
    f1 = 4 * a ** 2 * m ** 2 * scomb + 2 * a ** 2 * m * y + hprod * y ** 3
    f2 = 2 * m * a * (c1 * c1 * c3 - s1 * s1 * s3) * y + 4 * m ** 2 * a * s1 * s1 * s3
    f3 = 4 * g ** 2 * a ** 2 * m ** 2 * scomb + 2 * a ** 2 * m * (g ** 2 * y + 1)
    yp_f = f3 + g ** 2 * y ** 3 * hprod + y ** 2 - 2 * m * y
    u = 2 * f2 / f1
    up = u.diff(y)
    gm = [-h3 * y * yp_f / f1, h3 * y / (4 * yp_f), h3 * y / 4, h3 * y / 4, f1 / (4 * y ** 2 * h1 ** 2)]
    gi = [1 / x for x in gm]
    e = h3 ** 2 * y / (16 * h1)
    require(-gm[0] * gm[1] * gm[2] * gm[3] * gm[4] == e ** 2, "C_112 BH det(g_DW)")

    sc = [[[kf.zero] * 5 for _ in range(5)] for _ in range(5)]

    def setc(i, j, k, val):
        sc[i][j][k] = val
        sc[i][k][j] = -val

    setc(4, 0, 1, up)
    setc(4, 2, 3, -kf.one)
    setc(2, 3, 4, -kf.one)
    setc(2, 0, 3, u)
    setc(3, 4, 2, -kf.one)
    setc(3, 0, 2, -u)
    dg = [x.diff(y) for x in gm]
    gam = [[[kf.zero] * 5 for _ in range(5)] for _ in range(5)]
    for i in range(5):
        for j in range(5):
            for k in range(5):
                val = (dg[i] if (k == 1 and i == j) else kf.zero) + (dg[i] if (j == 1 and i == k) else kf.zero) - (dg[j] if (i == 1 and j == k) else kf.zero)
                val += -gm[i] * sc[i][k][j] + gm[j] * sc[j][k][i] + gm[k] * sc[k][j][i]
                gam[i][j][k] = val * gi[i] / 2
    rm = [[[[kf.zero] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for i in range(5):
        for j in range(5):
            for c in range(5):
                for d in range(c + 1, 5):
                    val = (gam[i][j][d].diff(y) if c == 1 else kf.zero) - (gam[i][j][c].diff(y) if d == 1 else kf.zero)
                    for q in range(5):
                        if gam[i][j][q] and sc[q][c][d]:
                            val += gam[i][j][q] * sc[q][c][d]
                        if gam[i][q][c] and gam[q][j][d]:
                            val += gam[i][q][c] * gam[q][j][d]
                        if gam[i][q][d] and gam[q][j][c]:
                            val -= gam[i][q][d] * gam[q][j][c]
                    rm[i][j][c][d] = val
                    rm[i][j][d][c] = -val
    ric = [[sum(rm[q][i][q][j] for q in range(5)) for j in range(5)] for i in range(5)]
    rsc = sum(gi[i] * ric[i][i] for i in range(5))

    def dot2(am, bm_):
        return sum(am[i][j] * bm_[i][j] * gi[i] * gi[j] for i in range(5) for j in range(5))

    riem2 = sum(
        gm[i] * gi[j] * gi[c] * gi[d] * rm[i][j][c][d] ** 2
        for i in range(5) for j in range(5) for c in range(5) for d in range(5)
        if rm[i][j][c][d]
    )
    c2 = riem2 - qq(4, 3) * dot2(ric, ric) + qq(1, 6) * rsc ** 2

    a1_t, a1_p = 2 * m * s1 * c1 / (y * h1), m * a * (c1 * s1 * s3 - s1 * c1 * c3) / (y * h1)
    a3_t, a3_p = 2 * m * s3 * c3 / (y * h3), m * a * (c3 * s1 * s1 - s3 * c1 * c1) / (y * h3)
    a1 = [a1_t + u * a1_p, kf.zero, kf.zero, kf.zero, a1_p]
    a3 = [a3_t + u * a3_p, kf.zero, kf.zero, kf.zero, a3_p]

    def d1(av):
        out = [[kf.zero] * 5 for _ in range(5)]
        for c in range(5):
            for d in range(c + 1, 5):
                val = (av[d].diff(y) if c == 1 else kf.zero) - (av[c].diff(y) if d == 1 else kf.zero)
                for q in range(5):
                    if av[q] and sc[q][c][d]:
                        val += av[q] * sc[q][c][d]
                out[c][d] = val
                out[d][c] = -val
        return out

    ff1, ff3 = d1(a1), d1(a3)
    lf = h1 / h3
    tf = [[ff1[i][j] / 8 + ff3[i][j] / (16 * lf) for j in range(5)] for i in range(5)]
    t2 = dot2(tf, tf)
    gn = -gdw2 * lf * (2 + lf) / 2
    df = -qq(1, 32) * rsc - qq(1, 16) * dot2(ff1, ff1) - qq(26, 3) * t2 + 2 * dot2(ff1, tf) + gn / 4 + gdw2 * lf ** 2 / 16
    ys = y.as_expr()
    d_ser = sp.series(df.as_expr().subs({ys: 1 / ys}, simultaneous=True), ys, 0, 4).removeO()
    require(sp.expand(d_ser - Q(9625, 20736) * ys ** 3) == 0, "C_112 BH D = 9625/(20736 y^3) + O(y^{-4})")

    # Verify g_DW(K, K) = -S_DW^2 (with S_DW = 0 at y = 67/96) and iota_K F^I = d(S_DW M^I)
    k_four = 2 * g - u
    s_dw = (96 * y - 67) / (12 * (8 * y + 9))
    require(gm[0] + gm[4] * k_four ** 2 == -s_dw ** 2, "C_112 BH g_DW(K,K) = -S_DW^2")
    for d in range(5):
        require(ff1[0][d] + k_four * ff1[4][d] == (s_dw.diff(y) if d == 1 else kf.zero), "C_112 BH iota_K F1 = d(S_DW)")
        require(ff3[0][d] + k_four * ff3[4][d] == ((s_dw * lf).diff(y) if d == 1 else kf.zero), "C_112 BH iota_K F3 = d(S_DW L)")

    # Verify L_{V^4}^{gauged} == 0 identically on this unequal-charge AdS_5 BPS BH
    vf = [[ff1[i][j] - ff3[i][j] / lf for j in range(5)] for i in range(5)]
    vf2 = dot2(vf, vf)
    mv = [[gi[i] * vf[i][j] for j in range(5)] for i in range(5)]
    mv2 = [[sum(mv[i][k] * mv[k][j] for k in range(5)) for j in range(5)] for i in range(5)]
    vf4 = sum(mv2[i][j] * mv2[j][i] for i in range(5) for j in range(5))
    ds1 = lf.diff(y) / lf
    ds2 = gi[1] * ds1 ** 2
    sv2 = (gi[1] * ds1) ** 2 * sum(vf[1][k] * vf[1][k] * gi[k] for k in range(5))
    y2 = g ** 2 * (1 - lf) ** 2
    lv4_bh = vf2 ** 2 - 4 * vf4 + 4 * vf2 * ds2 - 16 * sv2 - 4 * ds2 ** 2 + 16 * y2 * (vf2 + 2 * ds2) - 64 * y2 ** 2
    require(lv4_bh == 0 and y2 != 0, "C_112 BH L_{V^4}^{gauged} == 0")

    # Verify all DW-frame two-derivative EOMs (scalar, R, 25 Ricci, 10 Maxwell) over QQ(y)
    km = [[ff3[i][j] / lf for j in range(5)] for i in range(5)]
    gg2, kk2 = dot2(ff1, ff1), dot2(km, km)
    ds_ab = [[(ds1.diff(y) if (i == 1 and j == 1) else kf.zero) - gam[1][j][i] * ds1 for j in range(5)] for i in range(5)]
    box_s = sum(gi[i] * ds_ab[i][i] for i in range(5))
    require(box_s == -ds2 + qq(1, 2) * gg2 - qq(1, 2) * kk2 + 2 * gdw2 * (1 - lf), "C_112 BH DW scalar EOM")
    require(rsc == 2 * box_s + ds2 + qq(1, 2) * gg2 - qq(1, 4) * kk2 - 2 * gdw2 - 8 * gdw2 * lf, "C_112 BH DW R EOM")
    sig_r = qq(1, 2) * rsc - box_s - qq(1, 2) * ds2 - qq(1, 4) * gg2 - qq(1, 8) * kk2 + gdw2 * (1 + 2 * lf)
    for i in range(5):
        for j in range(5):
            rhs_r = ds_ab[i][j] + sum((ff1[i][c] * ff1[j][c] + qq(1, 2) * km[i][c] * km[j][c]) * gi[c] for c in range(5))
            if i == j:
                rhs_r += sig_r * gm[i]
            require(ric[i][j] == rhs_r, "C_112 BH DW Ricci EOM")

    def div2_up(fm):
        out = [kf.zero] * 5
        for c in range(5):
            acc = kf.zero
            for f_i in range(5):
                if f_i == c:
                    continue
                val = fm[c][f_i].diff(y) if f_i == 1 else kf.zero
                for q in range(5):
                    if gam[q][c][f_i] and fm[q][f_i]:
                        val -= gam[q][c][f_i] * fm[q][f_i]
                    if gam[q][f_i][f_i] and fm[c][q]:
                        val -= gam[q][f_i][f_i] * fm[c][q]
                acc += gi[f_i] * val
            out[c] = gi[c] * acc
        return out

    def eps_ab(am, bm_):
        out = [kf.zero] * 5
        for (c, p_i, q_i, r_i, s_i), sg in EPS_LIST:
            if am[p_i][q_i] and bm_[r_i][s_i]:
                out[c] += sg * am[p_i][q_i] * bm_[r_i][s_i]
        return [x / e for x in out]

    div_g, div_k = div2_up(ff1), div2_up(km)
    e_gk, e_gg = eps_ab(ff1, km), eps_ab(ff1, ff1)
    for c in range(5):
        require(div_g[c] == gi[c] * gi[1] * ds1 * ff1[1][c] + qq(1, 4) * e_gk[c], "C_112 BH DW Maxwell G EOM")
        require(div_k[c] == qq(1, 4) * e_gg[c], "C_112 BH DW Maxwell K EOM")

    # Full 22-term off-shell L_{C^2} in DW frame
    dt = [[[kf.zero] * 5 for _ in range(5)] for _ in range(5)]
    for i in range(5):
        for j in range(5):
            for k in range(j + 1, 5):
                val = tf[j][k].diff(y) if i == 1 else kf.zero
                for q in range(5):
                    if gam[q][j][i] and tf[q][k]:
                        val -= gam[q][j][i] * tf[q][k]
                    if gam[q][k][i] and tf[j][q]:
                        val -= gam[q][k][i] * tf[j][q]
                dt[i][j][k] = val
                dt[i][k][j] = -val
    divt = [sum(gi[i] * gi[c] * dt[c][i][c] for c in range(5)) for i in range(5)]
    for i in (1, 2, 3):
        require(divt[i] == 0, "C_112 BH divT[1..3] = 0")
    v1_td = sum(gi[1] * tf[i][1] * divt[i] for i in range(5))
    t_d_divt = (e * v1_td).diff(y) / e - sum(gm[i] * divt[i] ** 2 for i in range(5))
    dt2 = sum(dt[i][j][k] ** 2 * gi[i] * gi[j] * gi[k] for i in range(5) for j in range(5) for k in range(5) if dt[i][j][k])
    dt_cr = sum(dt[i][j][k] * dt[j][i][k] * gi[i] * gi[j] * gi[k] for i in range(5) for j in range(5) for k in range(5) if dt[i][j][k] and dt[j][i][k])

    def c_ab(am, bm_):
        r_val = sum(
            rm[i][j][c][d] * gi[j] * gi[c] * gi[d] * am[i][j] * bm_[c][d]
            for i in range(5) for j in range(5) if am[i][j]
            for c in range(5) for d in range(5) if bm_[c][d] and rm[i][j][c][d]
        )
        rc = sum(ric[i][c] * am[i][j] * bm_[c][j] * gi[i] * gi[j] * gi[c] for i in range(5) for j in range(5) for c in range(5))
        return r_val - qq(4, 3) * rc + qq(1, 6) * rsc * dot2(am, bm_)

    ctt = c_ab(tf, tf)
    rictt = sum(ric[i][c] * tf[i][j] * tf[c][j] * gi[i] * gi[j] * gi[c] for i in range(5) for j in range(5) for c in range(5))
    mt = [[gi[i] * tf[i][j] for j in range(5)] for i in range(5)]
    mt2 = [[sum(mt[i][k] * mt[k][j] for k in range(5)) for j in range(5)] for i in range(5)]
    mt3 = [[sum(mt2[i][k] * mt[k][j] for k in range(5)) for j in range(5)] for i in range(5)]
    t4 = sum(mt2[i][j] * mt2[j][i] for i in range(5) for j in range(5))
    fr = [[2 * ff1[i][j] + ff3[i][j] for j in range(5)] for i in range(5)]
    vv = qq(1, 2) * g ** 2 * dot2(fr, fr)
    frt = dot2(fr, tf)
    ettdt = (8 * tf[1][4] * tf[2][3] * gm[0] * divt[0] + 8 * tf[0][1] * tf[2][3] * gm[4] * divt[4]) / e
    rr_1234, rr_0123 = kf.zero, kf.zero
    for i in range(5):
        for j in range(5):
            pa, qb = rm[i][j], rm[j][i]
            rr_1234 -= (pa[1][2] * qb[3][4] + pa[3][4] * qb[1][2] - pa[1][3] * qb[2][4] - pa[2][4] * qb[1][3] + pa[1][4] * qb[2][3] + pa[2][3] * qb[1][4])
            rr_0123 -= (pa[0][1] * qb[2][3] + pa[2][3] * qb[0][1] - pa[0][2] * qb[1][3] - pa[1][3] * qb[0][2] + pa[0][3] * qb[1][2] + pa[1][2] * qb[0][3])
    p4_1234 = 2 * rr_1234 - qq(4, 3) * g ** 2 * (2 * fr[1][4] * fr[2][3])
    p4_0123 = 2 * rr_0123 - qq(4, 3) * g ** 2 * (2 * fr[0][1] * fr[2][3])

    yp = sp.Poly(sp.fraction(sp.cancel(yp_f.as_expr()))[0], ys, domain="QQ")
    require(yp.degree() == 3 and bool(yp.is_irreducible), "C_112 Y(y) irreducible cubic")

    def mod_y(ex):
        num, den = sp.fraction(sp.cancel(ex))
        s_inv, _, h_g = sp.gcdex(sp.Poly(den, ys, domain="QQ"), yp)
        require(bool(h_g.is_one), "denominator coprime to Y")
        return sp.rem(sp.Poly(num, ys, domain="QQ") * s_inv, yp)

    def int_to_oo_mod_y(fe, label: str):
        expr = sp.cancel(fe.as_expr())
        ant = sp.integrate(sp.apart(expr, ys), ys)
        require(bool(ant.is_rational_function(ys)), label + " antiderivative is rational")
        require(sp.cancel(sp.diff(ant, ys) - expr) == 0, label + " antiderivative derivative check")
        ant_inv = sp.cancel(ant.subs({ys: 1 / ys}, simultaneous=True))
        an, ad = sp.fraction(ant_inv)
        ad0 = ad.subs({ys: 0}, simultaneous=True)
        require(ad0 != 0, label + " finite at oo")
        lim = an.subs({ys: 0}, simultaneous=True) / ad0
        return mod_y(lim - ant)

    om = (2 * f2 / f1).as_expr()
    phi1, phi3 = a1[0].as_expr(), a3[0].as_expr()
    pi2_b2 = sp.diff(yp_f.as_expr(), ys) ** 2 / (4 * f1.as_expr())
    wb, p1b, p3b = om - 2, phi1 - 1, phi3 - 1
    require(mod_y((wb - (2 * p1b + p3b)) ** 2 + 4 * pi2_b2).is_zero, "C_112 SUSY constraint mod Y")

    j_p4 = int_to_oo_mod_y(p4_1234, "P4_1234")
    for lbl, xi, fi, ai, yi_c, pib, phii in (
        ("I=1", kf.one, ff1, a1, -lf / 2, p1b, phi1),
        ("I=3", lf, ff3, a3, -lf * (1 - lf / 2), p3b, phi3),
    ):
        ft = dot2(fi, tf)
        ctf = c_ab(tf, fi)
        mf = [[gi[i] * fi[i][j] for j in range(5)] for i in range(5)]
        ft3 = sum(mt3[i][j] * mf[j][i] for i in range(5) for j in range(5))
        e1, e2 = kf.zero, kf.zero
        for (i, j, c, d, l), sg in EPS_LIST:
            if not fi[i][j]:
                continue
            for k in range(5):
                if tf[c][k]:
                    if dt[k][d][l]:
                        e1 += sg * fi[i][j] * tf[c][k] * gi[k] * dt[k][d][l]
                    if dt[d][l][k]:
                        e2 += sg * fi[i][j] * tf[c][k] * gi[k] * dt[d][l][k]
        e1 /= e
        e2 /= e
        yvt = 2 * yi_c * (-qq(1, 2)) * g ** 2 * frt
        lgi = 8 * (
            qq(1, 8) * xi * c2 + qq(64, 3) * xi * df ** 2 + qq(1024, 9) * xi * df * t2 - qq(32, 3) * df * ft
            - qq(16, 3) * xi * ctt + 2 * ctf + qq(16, 3) * yvt - qq(1, 3) * xi * vv
            + qq(64, 3) * xi * dt_cr - qq(128, 3) * xi * t_d_divt - qq(256, 9) * xi * rictt
            + qq(32, 9) * xi * rsc * t2 - qq(64, 3) * xi * dt2
            + 1024 * xi * t4 - qq(2816, 27) * xi * t2 ** 2 - qq(64, 9) * ft * t2 - qq(256, 3) * ft3
            - qq(32, 3) * e1 - 16 * e2 - qq(128, 3) * xi * ettdt
        )
        cs0 = ai[0] * p4_1234 + ai[4] * p4_0123
        j_sum = int_to_oo_mod_y(e * lgi + cs0, lbl + " GI+CS0")
        i_got = sp.rem(-(j_sum - mod_y(phii) * j_p4), yp)
        i_pred = mod_y(-Q(4, 3) * pib * (2 * p1b + p3b) ** 2 / wb ** 2 + 2 * pib * (wb ** 2 - 8 * pi2_b2) / wb ** 2)
        require(sp.rem(i_got - i_pred, yp).is_zero, "C_112 BH I_4d matches CRT (6.68) for " + lbl)
    print("SEC 7 PASS: gauged C_112 AdS_5 BH (t1=t2=2, t3=3, m=1): L_{V^4}=0, I_4d==CRT(6.68) mod Y for I=1,3")


# ---------------------------------------------------------------------------
# Section 8: Exact QQ 3-jet GH check, symbolic CS_3^{GH}, and GH center smoothness
# ---------------------------------------------------------------------------

def verify_sec8_gh():
    # 8a. Exact flint.fmpq 3-jet of 4 generic harmonic functions on R^3 (deterministic)
    dmax = 3
    mons = [(i, j, k) for d in range(dmax + 1) for i in range(d + 1) for j in range(d + 1 - i) for k in (d - i - j,)]
    midx = {m: idx for idx, m in enumerate(mons)}
    nm = len(mons)
    mul_pairs = [[] for _ in range(nm)]
    for a, (i1, j1, k1) in enumerate(mons):
        for b, (i2, j2, k2) in enumerate(mons):
            if i1 + i2 + j1 + j2 + k1 + k2 <= dmax:
                mul_pairs[midx[(i1 + i2, j1 + j2, k1 + k2)]].append((a, b))
    q0 = flint.fmpq(0)
    q1 = flint.fmpq(1)

    class Jet:
        __slots__ = ("c",)

        def __init__(self, c=None):
            self.c = [q0] * nm if c is None else c

        @staticmethod
        def const(v):
            r = [q0] * nm
            r[0] = flint.fmpq(v)
            return Jet(r)

        def __add__(self, o):
            return Jet([a + b for a, b in zip(self.c, o.c)])

        def __sub__(self, o):
            return Jet([a - b for a, b in zip(self.c, o.c)])

        def __neg__(self):
            return Jet([-a for a in self.c])

        def sc(self, s):
            return Jet([a * s for a in self.c])

        def __mul__(self, o):
            ac, bc = self.c, o.c
            out = []
            for ps in mul_pairs:
                acc = q0
                for i, j in ps:
                    if ac[i] and bc[j]:
                        acc += ac[i] * bc[j]
                out.append(acc)
            return Jet(out)

        def inv(self):
            c0 = self.c[0]
            require(c0 != 0, "Jet invertible")
            ic0 = q1 / c0
            u = self.sc(ic0) - Jet.const(1)
            u2 = u * u
            return (Jet.const(1) - u + u2 - u2 * u).sc(ic0)

        def d(self, ax: int):
            r = [q0] * nm
            for idx, (i, j, k) in enumerate(mons):
                v = self.c[idx]
                if not v:
                    continue
                if ax == 0 and i >= 1:
                    r[midx[(i - 1, j, k)]] = v * i
                elif ax == 1 and j >= 1:
                    r[midx[(i, j - 1, k)]] = v * j
                elif ax == 2 and k >= 1:
                    r[midx[(i, j, k - 1)]] = v * k
            return Jet(r)

        def eq0(self, maxdeg: int = 0) -> bool:
            return all(self.c[idx] == 0 for idx, m in enumerate(mons) if sum(m) <= maxdeg)

    def make_harm(seed: int, c0_val: int):
        st = seed
        c = []
        for _ in range(nm):
            st = (st * 37 + 13) % 101
            c.append(flint.fmpq((st % 7) - 3))
        c[0] = flint.fmpq(c0_val)
        for i, j, k in mons:
            if i + j + k <= dmax - 2:
                lhs = (i + 2) * (i + 1) * c[midx[(i + 2, j, k)]] + (j + 2) * (j + 1) * c[midx[(i, j + 2, k)]]
                c[midx[(i, j, k + 2)]] = -lhs / ((k + 2) * (k + 1))
        jt = Jet(c)
        require((jt.d(0).d(0) + jt.d(1).d(1) + jt.d(2).d(2)).eq0(1), "GH jet harmonic")
        return jt

    fq = flint.fmpq
    hj = make_harm(3, 2)
    kej = make_harm(11, 1)
    lj = make_harm(29, 3)
    mej = make_harm(47, 1)
    hinv = hj.inv()
    finv = lj - kej * kej * hinv
    fj = finv.inv()
    wp = -(kej * kej * kej * hinv * hinv) + (kej * lj * hinv).sc(fq(3, 2)) + mej
    g = [fj * fj, finv * hj, finv * hj, finv * hj, finv * hinv]
    gi = [x.inv() for x in g]
    sqrtg = hj * lj - kej * kej
    isqrtg = sqrtg.inv()
    require((g[0] * g[1] * g[2] * g[3] * g[4] - sqrtg * sqrtg).eq0(3), "GH jet det(g)")

    zj = Jet()
    sc = [[[zj] * 5 for _ in range(5)] for _ in range(5)]

    def setc(a, b, c, val):
        sc[a][b][c] = val
        sc[a][c][b] = -val

    dh = [hj.d(i) for i in range(3)]
    dke = [kej.d(i) for i in range(3)]
    dl = [lj.d(i) for i in range(3)]
    dme = [mej.d(i) for i in range(3)]
    dwp = [wp.d(i) for i in range(3)]
    dwb = [hj * dme[i] - mej * dh[i] + (kej * dl[i] - lj * dke[i]).sc(fq(3, 2)) for i in range(3)]
    cyc = ((0, 2, 3), (1, 3, 1), (2, 1, 2))
    for i, b, c in cyc:
        setc(4, b, c, dh[i])
        setc(0, b, c, wp * dh[i] + dwb[i])
        setc(0, i + 1, 4, dwp[i])

    def deriv(x, a: int):
        if a in (1, 2, 3):
            return x.d(a - 1)
        return zj

    gam = [[[zj] * 5 for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            for c in range(5):
                val = zj
                if a == b:
                    val = val + deriv(g[a], c)
                if a == c:
                    val = val + deriv(g[a], b)
                if b == c:
                    val = val - deriv(g[b], a)
                val = val - g[a] * sc[a][c][b] + g[b] * sc[b][c][a] + g[c] * sc[c][b][a]
                gam[a][b][c] = (val * gi[a]).sc(fq(1, 2))

    rm = [[[[zj] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            for c in range(5):
                for d in range(c + 1, 5):
                    val = deriv(gam[a][b][d], c) - deriv(gam[a][b][c], d)
                    for m in range(5):
                        val = val + gam[a][b][m] * sc[m][c][d] + gam[a][m][c] * gam[m][b][d] - gam[a][m][d] * gam[m][b][c]
                    rm[a][b][c][d] = val
                    rm[a][b][d][c] = -val

    qj = kej * hinv
    dq = [qj.d(i) for i in range(3)]
    dfj = [fj.d(i) for i in range(3)]
    fre = [[zj] * 5 for _ in range(5)]

    def setf(a, b, val):
        fre[a][b] = val
        fre[b][a] = -val

    for i, b, c in cyc:
        setf(i + 1, 0, dfj[i])
        setf(i + 1, 4, fj * dwp[i] - dq[i])
        setf(b, c, fj * (wp * dh[i] + dwb[i]) + hj * dq[i])

    ric = [[sum((rm[m][a][m][b] for m in range(5)), zj) for b in range(5)] for a in range(5)]
    rsc = sum((gi[a] * ric[a][a] for a in range(5)), zj)
    fre2 = sum((fre[a][b] * fre[a][b] * gi[a] * gi[b] for a in range(5) for b in range(5)), zj)
    for a in range(5):
        for b in range(5):
            rhs = sum((fre[a][c] * fre[b][c] * gi[c] for c in range(5)), zj).sc(fq(-3, 2))
            if a == b:
                rhs = rhs + (g[a] * fre2).sc(fq(1, 4))
            require((ric[a][b] - rhs).eq0(1), "GH jet Einstein")

    df = [[[zj] * 5 for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            for c in range(b + 1, 5):
                val = deriv(fre[b][c], a)
                for m in range(5):
                    val = val - gam[m][b][a] * fre[m][c] - gam[m][c][a] * fre[b][m]
                df[a][b][c] = val
                df[a][c][b] = -val
    divf = [sum((gi[a] * gi[c] * df[c][a][c] for c in range(5)), zj) for a in range(5)]
    eff = [zj] * 5
    for (a, b, c, d, e), sg in EPS_LIST:
        eff[a] = eff[a] + (fre[b][c] * fre[d][e]).sc(fq(sg))
    eff = [x * isqrtg for x in eff]
    for a in range(5):
        require((divf[a] - eff[a].sc(fq(1, 4))).eq0(1), "GH jet Maxwell")

    def div_vec(vu):
        acc = zj
        for b in range(5):
            acc = acc + deriv(vu[b], b)
            for m in range(5):
                acc = acc + gam[b][m][b] * vu[m]
        return acc

    riem2 = sum((g[a] * gi[b] * gi[c] * gi[d] * rm[a][b][c][d] * rm[a][b][c][d] for a in range(5) for b in range(5) for c in range(5) for d in range(5)), zj)
    ric2 = sum((ric[a][b] * ric[a][b] * gi[a] * gi[b] for a in range(5) for b in range(5)), zj)
    xgb = riem2 - ric2.sc(fq(4)) + rsc * rsc
    c2 = riem2 - ric2.sc(fq(4, 3)) + (rsc * rsc).sc(fq(1, 6))
    rff = sum((rm[a][b][c][d] * gi[b] * gi[c] * gi[d] * fre[a][b] * fre[c][d] for a in range(5) for b in range(5) for c in range(5) for d in range(5)), zj)
    ricff = sum((ric[a][c] * fre[a][b] * fre[c][b] * gi[a] * gi[b] * gi[c] for a in range(5) for b in range(5) for c in range(5)), zj)
    cff = rff - ricff.sc(fq(4, 3)) + (rsc * fre2).sc(fq(1, 6))
    mf = [[gi[a] * fre[a][b] for b in range(5)] for a in range(5)]
    mf2 = [[sum((mf[a][c] * mf[c][b] for c in range(5)), zj) for b in range(5)] for a in range(5)]
    fre4 = sum((mf2[a][b] * mf2[b][a] for a in range(5) for b in range(5)), zj)
    l4_gb = xgb + cff.sc(fq(3, 2)) + fre4.sc(fq(9, 8))

    df2 = sum((df[a][b][c] * df[a][b][c] * gi[a] * gi[b] * gi[c] for a in range(5) for b in range(5) for c in range(5)), zj)
    df_cr = sum((df[a][b][c] * df[b][a][c] * gi[a] * gi[b] * gi[c] for a in range(5) for b in range(5) for c in range(5)), zj)
    require((df2 - df_cr.sc(fq(2))).eq0(1), "GH jet Bianchi DF^2 = 2 DF_cr")
    ja = div_vec([sum((gi[b] * fre[a][b] * divf[a] for a in range(5)), zj) for b in range(5)])
    jb = div_vec([sum((gi[b] * gi[a] * gi[c] * fre[a][c] * df[a][b][c] for a in range(5) for c in range(5)), zj) for b in range(5)])
    require(ja.eq0(0), "GH jet J_a = 0 by Schouten")
    f_d_divf = ja - sum((g[a] * divf[a] * divf[a] for a in range(5)), zj)
    e1, e2, e3 = zj, zj, zj
    for (a, b, c, d, e), sg in EPS_LIST:
        for k in range(5):
            e1 = e1 + (fre[a][b] * fre[c][k] * gi[k] * df[k][d][e]).sc(fq(sg))
            e2 = e2 + (fre[a][b] * fre[c][k] * gi[k] * df[d][e][k]).sc(fq(sg))
        e3 = e3 + (fre[a][b] * fre[c][d] * g[e] * divf[e]).sc(fq(sg))
    e1, e2, e3 = e1 * isqrtg, e2 * isqrtg, e3 * isqrtg
    tc = fq(3, 16)
    tc2, tc3, tc4 = tc * tc, tc ** 3, tc ** 4
    lc2_off = (
        c2.sc(fq(1, 8))
        + cff.sc(fq(16, 3) * tc2 - 2 * tc)
        + df_cr.sc(-fq(64, 3) * tc2) + df2.sc(fq(64, 3) * tc2)
        + f_d_divf.sc(fq(128, 3) * tc2)
        + ricff.sc(fq(256, 9) * tc2) + (rsc * fre2).sc(-fq(32, 9) * tc2)
        + fre4.sc(1024 * tc4 - fq(256, 3) * tc3)
        + (fre2 * fre2).sc(-fq(2816, 27) * tc4 - fq(64, 9) * tc3)
        + e1.sc(fq(32, 3) * tc2) + e2.sc(16 * tc2) + e3.sc(fq(128, 3) * tc3)
    ).sc(fq(8))
    require((lc2_off - l4_gb - jb.sc(fq(6))).eq0(0), "GH jet LC2_off - L4_GB = 6 J_b")

    # Verify deg-0, deg-2, deg-4 of d_K Phi_{C^2}^{(GI)} = -Phi_6^{anom} on the exact QQ GH 3-jet
    def weyl_down(a, b, c, d):
        val = g[a] * rm[a][b][c][d]
        rc = zj
        if a == c:
            rc = rc + g[a] * ric[d][b]
        if a == d:
            rc = rc - g[a] * ric[c][b]
        if b == c:
            rc = rc - g[b] * ric[d][a]
        if b == d:
            rc = rc + g[b] * ric[c][a]
        rs = zj
        if a == c and b == d:
            rs = rs + g[a] * g[b]
        if a == d and b == c:
            rs = rs - g[a] * g[b]
        return val - rc.sc(fq(1, 3)) + (rsc * rs).sc(fq(1, 12))

    are_u = [[zj] * 5 for _ in range(5)]
    for a, b in PAIRS:
        cf = sum((weyl_down(a, b, c, d) * gi[c] * gi[d] * fre[c][d] for c in range(5) for d in range(5)), zj)
        f3 = sum((fre[a][c] * gi[c] * fre[c][d] * gi[d] * fre[b][d] for c in range(5) for d in range(5)), zj)
        val = gi[a] * gi[b] * (cf.sc(fq(-3, 2)) + (fre[a][b] * fre2).sc(fq(-3, 16)) + f3.sc(fq(-9, 4)))
        are_u[a][b] = val
        are_u[b][a] = -val
    for (a, b, c, d, e), sg in EPS_LIST:
        s1_j = sum((fre[c][k] * gi[k] * df[k][d][e] for k in range(5)), zj)
        s2_j = sum((fre[c][k] * gi[k] * df[d][e][k] for k in range(5)), zj)
        are_u[a][b] = are_u[a][b] + ((s1_j.sc(fq(3, 2)) + s2_j.sc(fq(9, 4))) * isqrtg).sc(fq(sg))

    div_fa = []
    for a in range(5):
        acc = zj
        for b in range(5):
            acc = acc + deriv(fj * are_u[a][b], b)
            for m in range(5):
                acc = acc + gam[a][m][b] * (fj * are_u[m][b]) + gam[b][m][b] * (fj * are_u[a][m])
        div_fa.append(acc)

    kd = [fj * fj, zj, zj, zj, zj]
    sig1 = [
        (kd[a] * fre2).sc(fq(-5, 8))
        + sum((fre[a][b] * gi[b] * fre[b][0] for b in range(5)), zj).sc(fq(-1, 4))
        + (fj * g[a] * eff[a]).sc(fq(1, 4))
        for a in range(5)
    ]
    dsig1 = [[zj] * 5 for _ in range(5)]
    for c in range(5):
        for d in range(c + 1, 5):
            val = deriv(sig1[d], c) - deriv(sig1[c], d)
            for m in range(5):
                val = val + sig1[m] * sc[m][c][d]
            dsig1[c][d] = val
            dsig1[d][c] = -val

    rl2 = [[zj] * 5 for _ in range(5)]
    for c in range(5):
        for d in range(c + 1, 5):
            val = sum((rm[a][b][c][d] * gam[b][a][0] for a in range(5) for b in range(5)), zj)
            rl2[c][d] = val
            rl2[d][c] = -val
    ll0 = -sum(gam[a][b][0].c[0] * gam[b][a][0].c[0] for a in range(5) for b in range(5))
    # Here s_cs = +1, Sigma_3 = -*A_re, Phi_3^E = 4 f (*A_re) + 4 F_re ^ Sigma_1, Phi_1^E = -4 f Sigma_1,
    # Phi_5^E = -L_{C^2}^{off} vol_5, Psi^E = -2 (F_re - f) ^ (R + L)^2, satisfying d_K Phi^E = -Psi^E.
    require(sig1[0].c[0] == fq(-1, 2) * ll0, "GH jet deg-0")
    for a, b in PAIRS:
        is3 = q0
        for (x, y, c, d, e), sg in EPS_LIST:
            if x == a and y == b and c == 0:
                is3 += sg * are_u[d][e].c[0]
        is3 = is3 * sqrtg.c[0] * fq(1, 2)
        require(dsig1[a][b].c[0] + is3 - rl2[a][b].c[0] == 0, "GH jet deg-2")

    def w22_0(p2, q2_):
        out = [q0] * 5
        for (a, b, c, d, e), sg in EPS_LIST:
            out[a] += sg * p2[b][c].c[0] * q2_[d][e].c[0]
        return [x * fq(1, 4) * isqrtg.c[0] for x in out]

    fds = w22_0(fre, dsig1)
    frl = w22_0(fre, rl2)
    rr0 = [q0] * 5
    for (x, b, c, d, e), sg in EPS_LIST:
        s_val = q0
        for i in range(5):
            for j in range(5):
                s_val -= rm[i][j][b][c].c[0] * rm[j][i][d][e].c[0]
        rr0[x] += sg * s_val
    rr0 = [x * fq(1, 4) * isqrtg.c[0] for x in rr0]
    for a in range(5):
        # Phi_0 = -f (since iota_K Fre = -df): anom = -f RR + 2 Fre ^ RL
        anom_a = -fj.c[0] * rr0[a] + 2 * frl[a]
        lhs_a = -4 * div_fa[a].c[0] - 4 * fds[a] + 2 * anom_a
        rhs_a = lc2_off.c[0] if a == 0 else q0
        require(lhs_a == rhs_a, "GH jet deg-4")

    # 8b. Exact symbolic CS_3^{GH} = -(*_3 d(|dH|^2 / H^3)) ^ (dpsi + chi)
    x, y, z = sp.symbols("x y z")
    h0, a1, a2, a3, b11, b22, b12, b13, b23 = sp.symbols("h0 a1 a2 a3 b11 b22 b12 b13 b23")
    b33 = -b11 - b22
    hs = h0 + a1 * x + a2 * y + a3 * z + (b11 * x ** 2 + b22 * y ** 2 + b33 * z ** 2) / 2 + b12 * x * y + b13 * x * z + b23 * y * z
    vs = (x, y, z)
    dhs = [hs.diff(v) for v in vs]
    eps3 = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}
    av = [dhs[i] / hs ** 2 for i in range(3)]
    bv = [[sum(eps3.get((i, j, k), 0) * dhs[j] for j in range(3)) / hs for k in range(3)] for i in range(3)]
    pm = [[av[i].diff(vs[k]) for k in range(3)] for i in range(3)]
    qm = [
        [av[i] * dhs[m] + sum(eps3.get((m, p, q), 0) * bv[i][q].diff(vs[p]) for p in range(3) for q in range(3)) for m in range(3)]
        for i in range(3)
    ]
    sub0 = {x: 0, y: 0, z: 0}
    uh = (dhs[0] ** 2 + dhs[1] ** 2 + dhs[2] ** 2) / hs ** 3
    w_cub = sp.cancel(
        (
            Q(1, 3)
            * sum(
                eps3[(i, j, k)] * eps3[(p, q, r_i)] * bv[i][p] * bv[j][q] * bv[k][r_i]
                for (i, j, k) in eps3
                for (p, q, r_i) in eps3
            )
        ).subs(sub0, simultaneous=True)
    )
    require(w_cub == 0 and sp.cancel(2 * sp.Matrix(bv).det().subs(sub0, simultaneous=True)) == 0, "CS_3^{GH} 2 det(b) = 0")
    w_comp = sp.cancel(sum(bv[i][m] * qm[i][m] for i in range(3) for m in range(3)).subs(sub0, simultaneous=True) + w_cub)
    require(w_comp == 0, "CS_3^{GH} d^3x component = 0")
    for m in range(3):
        vm = (
            sum(av[i] * qm[i][m] for i in range(3))
            + sum(eps3.get((m, p, q), 0) * bv[i][p] * pm[i][q] for i in range(3) for p in range(3) for q in range(3))
            + sum(
                eps3.get((i, j, k), 0) * eps3.get((m, p, q), 0) * av[i] * bv[j][p] * bv[k][q]
                for i in range(3) for j in range(3) for k in range(3) for p in range(3) for q in range(3)
            )
        )
        require(sp.cancel((vm + uh.diff(vs[m])).subs(sub0, simultaneous=True)) == 0, "CS_3^{GH} = -(*_3 du) ^ th^4")

    # 8c. GH center Hopf-chart smoothness (3-angle metric and collinear pair 1-form)
    r1, r2, hn, p1s, da1, da2, daw, d_s, rb = sp.symbols("r1 r2 hN p1 da1 da2 daW d rb")
    ra = (r1 ** 2 + r2 ** 2) / 2
    th4 = hn * (r1 ** 2 * da1 - r2 ** 2 * (da2 + daw)) / ra - 2 * p1s * daw
    dph = da1 + da2 + daw
    hopf = sp.cancel((ra / hn) * th4 ** 2 + (hn / ra) * r1 ** 2 * r2 ** 2 * dph ** 2)
    hopf_exp = (
        2 * hn * (r1 ** 2 * da1 ** 2 + r2 ** 2 * (da2 + daw) ** 2)
        - 4 * p1s * (r1 ** 2 * da1 - r2 ** 2 * (da2 + daw)) * daw
        + 2 * p1s ** 2 * (r1 ** 2 + r2 ** 2) * daw ** 2 / hn
    )
    require(sp.expand(hopf - hopf_exp) == 0, "GH center 3-angle metric smooth")
    dz = (r1 ** 2 - r2 ** 2) / 2
    w_diff = (ra ** 2 + d_s * dz) / (d_s * ra * rb) - dz / (d_s * ra)
    comb = sp.expand(sp.cancel((1 / rb - 1 / d_s) * (r1 ** 2 * da1 - r2 ** 2 * da2) / ra - w_diff * (da1 + da2)))
    c_da1 = comb.coeff(da1)
    c_da2 = comb.coeff(da2)
    # Verify exact factorization of (2 rb - (2 d - r2^2)) and (2 d + r1^2 - 2 rb) using rb^2 = (d + dz)^2 + r1^2 r2^2
    rb2 = (d_s + dz) ** 2 + r1 ** 2 * r2 ** 2
    require(sp.expand(4 * rb2 - (2 * d_s - r2 ** 2) ** 2 - r1 ** 2 * (4 * d_s + r1 ** 2 + 2 * r2 ** 2)) == 0, "GH pair r1^2 factor")
    require(sp.expand((2 * d_s + r1 ** 2) ** 2 - 4 * rb2 - r2 ** 2 * (4 * d_s - 2 * r1 ** 2 - r2 ** 2)) == 0, "GH pair r2^2 factor")
    require(sp.expand(c_da1 * 2 * d_s * rb + (r1 ** 2 + 2 * rb - (2 * d_s - r2 ** 2))) == 0, "GH pair da1 coeff")
    require(sp.expand(c_da2 * 2 * d_s * rb + (r2 ** 2 + (2 * d_s + r1 ** 2) - 2 * rb)) == 0, "GH pair da2 coeff")
    # Match 2507.12650 eq. (2.10) pair term (1 + cos theta_a)(1 - (r_a + d)/r_b)/d = -w_diff + (rb - (d + dz))/(d rb)
    w210 = (1 + dz / ra) * (1 - (ra + d_s) / rb) / d_s
    require(sp.cancel(w210 + w_diff - (rb - (d_s + dz)) / (d_s * rb)) == 0, "2507.12650 (2.10) pair match")
    require(sp.expand(rb2 - (d_s + dz) ** 2 - r1 ** 2 * r2 ** 2) == 0, "2507.12650 (2.10) remainder O(r1^2 r2^2)")
    print("SEC 8 PASS: exact QQ 64-param GH 3-jet (IBP + deg 0,2,4), symbolic CS_3^{GH}, Hopf-chart smoothness")


# ---------------------------------------------------------------------------
# Section 9: Toric fans, tetrahedron, bordism/quantization, 3-center GH saddles
# ---------------------------------------------------------------------------

def verify_sec9_toric_and_saddles():
    def det3(u, v, w):
        return u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0])

    def ci3(u, v, w, au, av, aw, kv):
        d = det3(u, v, w)
        e1, e2, e3 = det3(kv, v, w) / d, det3(u, kv, w) / d, det3(u, v, kv) / d
        return (e1 * au + e2 * av + e3 * aw) ** 3 / (d * e1 * e2 * e3)

    def ci1(u, v, w, au, av, aw, kv):
        d = det3(u, v, w)
        e1, e2, e3 = det3(kv, v, w) / d, det3(u, kv, w) / d, det3(u, v, kv) / d
        return (e1 * au + e2 * av + e3 * aw) * (e1 ** 2 + e2 ** 2 + e3 ** 2) / (d * e1 * e2 * e3)

    # 9a. 4-ray tetrahedron identity via exact Euler-Lagrange (general c_0..c_3, 3 distinct indices I, J, K)
    #     For any K = sum_{j=0}^3 lam_j v_j (with sum c_j v_j = 0), on face i, e_j^{(i)} = lam_j - (lam_i / c_i) c_j
    #     = c_j (t_j - t_i) where t_j = lam_j / c_j.
    t0, t1, t2, t3 = sp.symbols("t0 t1 t2 t3")
    c0, c1, c2, c3 = sp.symbols("c0 c1 c2 c3")
    ts = (t0, t1, t2, t3)
    cs = (c0, c1, c2, c3)
    # Verify Euler-Lagrange: sum_i t_i^m / prod_{j != i} (t_i - t_j) = 0 (m=0,1,2), 1 (m=3)
    for m in range(4):
        el = sum(ts[i] ** m / sp.prod(ts[i] - ts[j] for j in range(4) if j != i) for i in range(4))
        require(sp.cancel(el - (1 if m == 3 else 0)) == 0, "Euler-Lagrange m=" + str(m))
    # Also verify directly in GL(3) frame for 3 distinct indices (p_I, q_I) where sum_j e_j^{(i)} alpha_j^I = S^I - t_i Q^I
    si, sj, sk, qi, qj, qk = sp.symbols("sI sJ sK qI qJ qK")
    cprod = c0 * c1 * c2 * c3
    s3_el = sum((si - ts[i] * qi) * (sj - ts[i] * qj) * (sk - ts[i] * qk) / (cprod * sp.prod(ts[j] - ts[i] for j in range(4) if j != i)) for i in range(4))
    require(sp.cancel(s3_el - qi * qj * qk / cprod) == 0, "tetrahedron 3-index I3")
    s1_el = sum(
        (si - ts[i] * qi) * sum(cs[j] ** 2 * (ts[j] - ts[i]) ** 2 for j in range(4) if j != i)
        / (cprod * sp.prod(ts[j] - ts[i] for j in range(4) if j != i))
        for i in range(4)
    )
    require(sp.cancel(s1_el - qi * sum(c ** 2 for c in cs) / cprod) == 0, "tetrahedron I1")
    # Check face-weight formula e_j^{(i)} = c_j (t_j - t_i) and sum c_i v_i = 0 for explicit 4-ray GL(3) frame
    x, y, z, k1, k2, k3 = sp.symbols("x y z k1 k2 k3")
    vs_t = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (x, y, z))
    faces = ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))
    cf = [det3(vs_t[i], vs_t[j], vs_t[k]) for i, j, k in faces]
    for m in range(3):
        require(sp.expand(sum(cf[i] * vs_t[i][m] for i in range(4))) == 0, "sum c_i v_i = 0")
    tf = (k1 / cf[0], k2 / cf[1], k3 / cf[2], sp.Integer(0))
    for i, (a, b, c) in enumerate(faces):
        for m in range(3):
            lhs = sum(cf[j] * (tf[j] - tf[i]) * vs_t[j][m] for j in (a, b, c))
            require(sp.cancel(lhs - (k1, k2, k3)[m]) == 0, "face weight expansion")

    # 9b. CT (4.24) lens, (4.32) ring (sigma = +-1), (4.60) s = 4, and smooth spin disc fillings
    ii, pi = sp.I, sp.pi
    w1, w2, phi, q = sp.symbols("w1 w2 phi q")
    kct = (1, ii * w1 / (2 * pi), ii * w2 / (2 * pi))
    pt = phi / (2 * pi * ii)
    for sv in (1, -1):
        # Lens
        vs = ((0, 1, 0), (0, 2, -sv), (1, 0, 0), (0, 0, 1))
        als = (0, -q, pt, 0)
        ct3 = ci3(vs[0], vs[1], vs[2], als[0], als[1], als[2], kct) + ci3(vs[0], vs[2], vs[3], als[0], als[2], als[3], kct)
        ct1 = ci1(vs[0], vs[1], vs[2], als[0], als[1], als[2], kct) + ci1(vs[0], vs[2], vs[3], als[0], als[2], als[3], kct)
        t3_l = (phi ** 3 / (w1 * w2) - (phi - sv * w2 * q) ** 3 / (w2 * (w1 + 2 * sv * w2))) / 6
        t1_l = -(phi * (w1 ** 2 + w2 ** 2 - 4 * pi ** 2) / (w1 * w2) - (phi - sv * w2 * q) * (w1 ** 2 + 4 * sv * w1 * w2 + 5 * w2 ** 2 - 4 * pi ** 2) / (w2 * (w1 + 2 * sv * w2))) / 24
        require(sp.cancel(-2 * pi * ii * ct3 / 6 - t3_l) == 0, "CT (4.24) lens cubic")
        require(sp.cancel(2 * pi * ii * ct1 / 24 - t1_l) == 0, "CT (4.24) lens linear")
        lv = (1, 1, -sv)
        require(all(abs(det3(vs[a], vs[(a + 1) % 4], lv)) == 1 for a in range(4)), "lens disc filling smooth")
        require(all(sum(v) % 2 == 1 for v in vs + (lv,)), "lens disc filling spin")
        d3 = sum(ci3(vs[a], vs[(a + 1) % 4], lv, als[a], als[(a + 1) % 4], pt, kct) for a in range(4))
        d1 = sum(ci1(vs[a], vs[(a + 1) % 4], lv, als[a], als[(a + 1) % 4], pt, kct) for a in range(4))
        require(sp.cancel(d3 - ct3 - sv * q ** 3) == 0 and sp.cancel(d1 - ct1 - 4 * sv * q) == 0, "lens disc-CT phase")

        # Ring
        vs = ((0, 1, 0), (0, 0, sv), (1, 0, 0), (0, 0, 1))
        ct3 = ci3(vs[0], vs[1], vs[2], als[0], als[1], als[2], kct) + ci3(vs[0], vs[2], vs[3], als[0], als[2], als[3], kct)
        ct1 = ci1(vs[0], vs[1], vs[2], als[0], als[1], als[2], kct) + ci1(vs[0], vs[2], vs[3], als[0], als[2], als[3], kct)
        t3_r = -q * (3 * phi ** 2 + 3 * sv * w2 * q * phi + w2 ** 2 * q ** 2) / (6 * sv * w1)
        t1_r = q * (w1 ** 2 + w2 ** 2 - 4 * pi ** 2) / (24 * sv * w1)
        require(sp.cancel(-2 * pi * ii * ct3 / 6 - t3_r) == 0, "CT (4.32) ring cubic")
        require(sp.cancel(2 * pi * ii * ct1 / 24 - t1_r) == 0, "CT (4.32) ring linear")
        lv = (1, 1, -1)
        require(all(abs(det3(vs[a], vs[(a + 1) % 4], lv)) == 1 for a in range(4)), "ring disc filling smooth")
        require(all(sum(v) % 2 == 1 for v in vs + (lv,)), "ring disc filling spin")
        d3 = sum(ci3(vs[a], vs[(a + 1) % 4], lv, als[a], als[(a + 1) % 4], pt, kct) for a in range(4))
        d1 = sum(ci1(vs[a], vs[(a + 1) % 4], lv, als[a], als[(a + 1) % 4], pt, kct) for a in range(4))
        require(sp.cancel(d3 - ct3 - sv * q ** 3) == 0 and sp.cancel(d1 - ct1 - 4 * sv * q) == 0, "ring disc-CT phase")

    # s = 4 bubbling BH (CT 4.60)
    vs4 = ((0, 1, 0), (1, 0, 0), (0, 0, 1), (0, 1, 0), (0, 0, 1))
    q2s, q3s = sp.symbols("q2 q3")
    as4 = (0, pt, -q2s, -q3s, 0)
    ct3 = sum(ci3(vs4[i], vs4[j], vs4[k], as4[i], as4[j], as4[k], kct) for i, j, k in ((0, 1, 4), (1, 2, 3), (1, 3, 4)))
    ct1 = sum(ci1(vs4[i], vs4[j], vs4[k], as4[i], as4[j], as4[k], kct) for i, j, k in ((0, 1, 4), (1, 2, 3), (1, 3, 4)))
    t3_4 = (phi ** 3 / (w1 * w2) + q2s / w1 * (3 * (phi + w1 * q3s) ** 2 + 3 * w2 * q2s * (phi + w1 * q3s) + w2 ** 2 * q2s ** 2)) / 6
    t1_4 = -(phi + w2 * q2s) * (w1 ** 2 + w2 ** 2 - 4 * pi ** 2) / (24 * w1 * w2)
    require(sp.cancel(-2 * pi * ii * ct3 / 6 - t3_4) == 0, "CT (4.60) s=4 cubic")
    require(sp.cancel(2 * pi * ii * ct1 / 24 - t1_4) == 0, "CT (4.60) s=4 linear")
    lv4 = (1, 1, 1)
    require(all(abs(det3(vs4[a], vs4[(a + 1) % 5], lv4)) == 1 for a in range(5)), "s=4 disc filling smooth")
    require(all(sum(v) % 2 == 1 for v in vs4 + (lv4,)), "s=4 disc filling spin")
    d3 = sum(ci3(vs4[a], vs4[(a + 1) % 5], lv4, as4[a], as4[(a + 1) % 5], pt, kct) for a in range(5))
    d1 = sum(ci1(vs4[a], vs4[(a + 1) % 5], lv4, as4[a], as4[(a + 1) % 5], pt, kct) for a in range(5))
    require(sp.cancel(d3 - ct3 + ((q2s + q3s) ** 3 - q3s ** 3)) == 0, "s=4 disc-CT cubic phase")
    require(sp.cancel(d1 - ct1 + 4 * q2s) == 0, "s=4 disc-CT linear phase")

    # 9c. 2607.07621 (33)+(45) l_3 = 2k+1 phase, CP^3 finite-difference quantization, and AHSS Sq^2 for r = 1..6
    kk, k1_s, m_s, n_s = sp.symbols("k K1 m n")
    l3_s = 2 * kk + 1
    i_ell = -(Q(1, 6) * (6 * m_s - k1_s * n_s) * l3_s ** 2 + Q(1, 24) * k1_s * n_s * (3 + l3_s ** 2))
    require(sp.expand(i_ell - (-(2 * kk + 1) ** 2 * m_s + k1_s * n_s * kk * (kk + 1) / 2)) == 0, "2607 l_3=2k+1 phase")
    # Binomial decomposition of P(n) = k_{IJK} n^I n^J n^K - k_I n^I (3 variables)
    n1, n2, n3 = sp.symbols("n1 n2 n3")
    k111, k222, k333, k112, k122, k123, ka1, ka2, ka3 = sp.symbols("k111 k222 k333 k112 k122 k123 ka1 ka2 ka3")
    pn = (
        k111 * n1 ** 3 + k222 * n2 ** 3 + k333 * n3 ** 3
        + 3 * k112 * n1 ** 2 * n2 + 3 * k122 * n1 * n2 ** 2 + 6 * k123 * n1 * n2 * n3
        - ka1 * n1 - ka2 * n2 - ka3 * n3
    )
    pn_bin = (
        6 * k111 * n1 * (n1 - 1) * (n1 + 1) / 6 + (k111 - ka1) * n1
        + 6 * k222 * n2 * (n2 - 1) * (n2 + 1) / 6 + (k222 - ka2) * n2
        + 6 * k333 * n3 * (n3 - 1) * (n3 + 1) / 6 + (k333 - ka3) * n3
        + 3 * (k112 + k122) * n1 * n2 + 3 * k112 * n1 * (n1 - 1) * n2 + 3 * k122 * n1 * n2 * (n2 - 1)
        + 6 * k123 * n1 * n2 * n3
    )
    require(sp.expand(pn - pn_bin) == 0, "spin quantization binomial identity")
    # Check finite differences on CP^3 (int H^3 = 1, p_1 = 4 H^2 => int P = (k_IJK n^3 - k_I n)/6)
    require(sp.expand(pn.subs({n1: 2, n2: 0, n3: 0}, simultaneous=True) - 2 * pn.subs({n1: 1, n2: 0, n3: 0}, simultaneous=True) - 6 * k111) == 0, "CP^3 k_III in Z")
    f_pp = pn.subs({n1: 1, n2: 1, n3: 0}, simultaneous=True)
    f_pm = pn.subs({n1: 1, n2: -1, n3: 0}, simultaneous=True)
    f_10 = pn.subs({n1: 1, n2: 0, n3: 0}, simultaneous=True)
    f_01 = pn.subs({n1: 0, n2: 1, n3: 0}, simultaneous=True)
    require(sp.expand(f_pp + f_pm - 2 * f_10 - 6 * k122) == 0, "CP^3 k_IJJ in Z")
    require(sp.expand(f_pp - f_pm - 2 * f_01 - 6 * k112) == 0, "CP^3 k_IIJ in Z")
    require(sp.expand(f_pp - f_10 - f_01 - 3 * (k112 + k122)) == 0, "CP^3 k_IIJ + k_IJJ in 2Z")
    for r_dim in range(1, 7):
        h4 = [(i, j) for i in range(r_dim) for j in range(i, r_dim)]
        h6 = [(i, j, k) for i in range(r_dim) for j in range(i, r_dim) for k in range(j, r_dim)]
        h4_i = {m: idx for idx, m in enumerate(h4)}
        h6_i = {m: idx for idx, m in enumerate(h6)}
        # Sq^2: H^2 -> H^4 (x_i -> x_i^2)
        m24 = [0] * (len(h4) * r_dim)
        for i in range(r_dim):
            m24[h4_i[(i, i)] * r_dim + i] = 1
        # Sq^2: H^4 -> H^6 (x_i^2 -> 0, x_i x_j -> x_i^2 x_j + x_i x_j^2)
        m46 = [0] * (len(h6) * len(h4))
        for col, (i, j) in enumerate(h4):
            if i < j:
                m46[h6_i[(i, i, j)] * len(h4) + col] = 1
                m46[h6_i[(i, j, j)] * len(h4) + col] = 1
        a24 = flint.nmod_mat(len(h4), r_dim, m24, 2)
        a46 = flint.nmod_mat(len(h6), len(h4), m46, 2)
        require(int((a46 * a24).rank()) == 0, "Sq^2 o Sq^2 = 0 on H^2")
        require(int(a24.rank()) + int(a46.rank()) == len(h4), "AHSS E^3_{4,1} = 0 for r=" + str(r_dim))

    # 9d. 3-center GH 4-nut Phi_check_0, p_check_a, and 2-patch U_H + B_{I_1} evaluation
    hs, p1, l1, l2, l3 = sp.symbols("hS p1 l1 l2 l3")
    vs_gh = ((0, 1, 0), (0, 1 - p1, p1), (1, 0, 0), (0, 0, 1))
    kv_gh = (1, -hs, -(1 - hs))
    lv_gh = (l1, l2, l3)
    als_gh = (0, q, pt, 0)
    pcs = []
    for a in range(4):
        u_v, v_v = vs_gh[a], vs_gh[(a + 1) % 4]
        da = det3(u_v, v_v, lv_gh)
        e1, e2, wv = det3(kv_gh, v_v, lv_gh) / da, det3(u_v, kv_gh, lv_gh) / da, det3(u_v, v_v, kv_gh) / da
        pc = -pt if a in (2, 3) else -pt + (q / p1) * (1 - hs) + wv * (q / p1) * l3
        pc_cone = -(e1 * als_gh[a] + e2 * als_gh[(a + 1) % 4] + wv * l1 * pt)
        require(sp.cancel(pc - pc_cone) == 0, "GH 4-nut Phi_check_0 nut " + str(a))
        pcs.append(pc)
    for pv in (1, -1):
        for a in range(4):
            prev_a = (a + 3) % 4
            pchk = sp.cancel(((pcs[prev_a] - pcs[a]) / det3(kv_gh, lv_gh, vs_gh[a])).subs(
                {p1: pv, l1: 1, l2: 1, l3: -1}, simultaneous=True
            ))
            require(bool((pchk / q).is_Integer), "GH p_check_a integral")
        # 2-patch I_4d = I_{U_H} + I_{B_{I_1}} vs CT (4.32)/(4.24)
        hn = 1 - pv - hs
        i_uh = 2 * pi * phi * (Q(1, pv) + 1 / hn + 1 / hs - 1)
        e2 = sp.Integer(1)
        e1 = -(1 - hs) * pv
        e0 = -hs - (1 - pv) * e1
        i_ov = -2 * pi ** 2 * ii * q * pv * (e0 ** 2 + e1 ** 2 + e2 ** 2) / (e0 * e2)
        w1_g, w2_g, qct = 2 * pi * ii * hs, 2 * pi * ii * (1 - hs), -q
        if pv == 1:
            i_ct = (-24 * pi) * qct * (w1_g ** 2 + w2_g ** 2 - 4 * pi ** 2) / (24 * w1_g)
        else:
            i_ct = 24 * pi / 24 * (
                phi * (w1_g ** 2 + w2_g ** 2 - 4 * pi ** 2) / (w1_g * w2_g)
                - (phi - w2_g * qct) * (w1_g ** 2 + 4 * w1_g * w2_g + 5 * w2_g ** 2 - 4 * pi ** 2) / (w2_g * (w1_g + 2 * w2_g))
            )
        require(sp.cancel(i_uh + i_ov - i_ct) == 0, "GH 2-patch I_4d matches CT for p1=" + str(pv))
        # Also verify 2507.12650 eq. (5.25) with phi_2507 = sqrt(3) phi, Phi_{I_1} = sqrt(3) q, q_CT = -q
        i2_2507 = sp.pi / (12 * sp.sqrt(3)) * (
            (sp.sqrt(3) * phi) ** 3 / (w1_g * w2_g)
            - (pv * sp.sqrt(3) * phi - w2_g * sp.sqrt(3) * q) ** 3 / (pv ** 2 * w2_g * (pv * w1_g + (pv - 1) * w2_g))
        )
        if pv == 1:
            i2_ct = -Q(3, 2) * pi * qct * (3 * phi ** 2 + 3 * w2_g * qct * phi + w2_g ** 2 * qct ** 2) / (6 * w1_g)
        else:
            i2_ct = Q(3, 2) * pi / 6 * (phi ** 3 / (w1_g * w2_g) - (phi - w2_g * qct) ** 3 / (w2_g * (w1_g + 2 * w2_g)))
        require(sp.cancel(i2_2507 - i2_ct) == 0, "2507.12650 (5.25) matches CT for p1=" + str(pv))

    # 9e. Exact QQ(i) nowhere-singular 3-center GH ring (q=-1) and L(2,1) lens (q=2)
    pts = (
        (
            "ring", 1, -1, -3 + 2 * ii, 2 + Q(5, 2) * ii, Q(13, 204), Q(26, 183), Q(325, 4148),
            Q(530512, 54925) + Q(719382, 54925) * ii,
            Q(84, 13) + Q(125, 26) * ii,
            Q(96, 13) + Q(220, 13) * ii,
            (Q(586, 169), Q(27431, 4225), Q(9956, 4225)),
        ),
        (
            "lens", -1, 2, 2 + 5 * ii, 4 - Q(3, 2) * ii, Q(68, 3275), Q(68, 841), Q(165512, 2754275),
            Q(4048137, 165512) - Q(2844233, 331024) * ii,
            Q(1447, 145) - Q(819, 145) * ii,
            Q(3344, 145) - Q(2328, 145) * ii,
            (Q(81, 8), Q(1291005, 82756), Q(1565815, 165512)),
        ),
    )
    for nm, pv, qv, hsv, ksv, d1n, d1s, dns_exp, bp_exp, i2_exp, i4_exp, res_exp in pts:
        hnv = 1 - pv - hsv
        k1v = ii * Q(qv, 2)
        knv = -k1v - ksv
        dns = d1s - d1n
        require(dns == dns_exp and bool(d1n > 0 and dns > 0), nm + " distances")
        require(bool(sp.im(hsv) != 0), nm + " Im(h_S) != 0 (H != 0 globally)")
        hlist = (pv, hnv, hsv)
        klist = (k1v, knv, ksv)
        dmat = ((0, d1n, d1s), (d1n, 0, dns), (d1s, dns, 0))
        wpsi = [
            sp.expand(Q(3, 2) * klist[a] / hlist[a] + Q(1, 2) * sum(hlist[b] / dmat[a][b] * (klist[a] / hlist[a] - klist[b] / hlist[b]) ** 3 for b in range(3) if b != a))
            for a in range(3)
        ]
        require(wpsi[0] == 0, nm + " bubble eq w_1 = 0")
        bp = sp.expand(-4 * hnv * wpsi[1])
        require(bp == bp_exp and bool(sp.re(bp) > 0), nm + " beta/pi")
        require(sp.expand(4 * hsv * wpsi[2] - bp) == 0, nm + " w_N + w_S = 0")
        c1n = sp.expand(pv * hnv * (k1v / pv - knv / hnv) ** 2)
        c1s = sp.expand(pv * hsv * (k1v / pv - ksv / hsv) ** 2)
        cns = sp.expand(hnv * hsv * (knv / hnv - ksv / hsv) ** 2)
        require(bool(sp.re(c1n) > 0 and sp.re(c1s) > 0 and sp.re(cns) > 0), nm + " Re(C_ab) > 0")
        if pv == 1:
            require((c1n, c1s, cns) == (Q(1, 52) + Q(9, 26) * ii, Q(4, 13) - Q(6, 13) * ii, Q(1, 4)), "ring C_ab exact")
            require(bool(sp.re(cns) > abs(sp.re(hsv)) * dns), nm + " triangle inequality Re(Q) > 0")
        else:
            require((c1n, c1s, cns) == (Q(1, 5) - Q(3, 20) * ii, Q(7, 58) + Q(23, 116) * ii, Q(52, 145) - Q(14, 145) * ii), "lens C_ab exact")
            require(bool(d1n + d1s > dns), "lens bisector r_1 > r_N = r_S (Re(H) > 0)")
            require(bool(1 <= sp.re(hsv) <= 2 and sp.re(c1s) > d1s), nm + " triangle inequality Re(Q) > 0")
        r_res = (
            sp.re(sp.expand(pv + c1n / d1n + c1s / d1s)),
            sp.re(sp.expand(hnv + c1n / d1n + cns / dns)),
            sp.re(sp.expand(hsv + c1s / d1s + cns / dns)),
        )
        require(r_res == res_exp and all(bool(rv > 0) for rv in r_res), nm + " center residues")
        phiv = -4 * pi * ksv
        w1v, w2v, qct = 2 * pi * ii * hsv, 2 * pi * ii * (1 - hsv), -qv
        if pv == 1:
            i2v = -Q(3, 2) * pi * qct * (3 * phiv ** 2 + 3 * w2v * qct * phiv + w2v ** 2 * qct ** 2) / (6 * w1v)
            i4v = (-24 * pi) * qct * (w1v ** 2 + w2v ** 2 - 4 * pi ** 2) / (24 * w1v)
        else:
            i2v = Q(1, 4) * pi * (phiv ** 3 / (w1v * w2v) - (phiv - w2v * qct) ** 3 / (w2v * (w1v + 2 * w2v)))
            i4v = pi * (
                phiv * (w1v ** 2 + w2v ** 2 - 4 * pi ** 2) / (w1v * w2v)
                - (phiv - w2v * qct) * (w1v ** 2 + 4 * w1v * w2v + 5 * w2v ** 2 - 4 * pi ** 2) / (w2v * (w1v + 2 * w2v))
            )
        require(sp.expand(i2v / pi ** 2) == i2_exp, nm + " I_2d")
        require(sp.expand(i4v / pi ** 2) == i4_exp, nm + " I_4d")
        print(f"  {nm} (p1={pv}, q={qv}): beta/pi={bp}, I2/pi^2={i2_exp}, I4/pi^2={i4_exp}")
    print("SEC 9 PASS: tetrahedron, CT (4.24)/(4.32)/(4.60), AHSS Sq^2, 4-nut/2-patch, exact ring & lens")


def main() -> None:
    cl = build_clifford()
    s1 = verify_sec1_multiplets(cl)
    verify_sec2_weyl_squared(cl, s1)
    verify_sec3_dictionary()
    verify_sec4_log_and_f4(cl)
    verify_sec5_fg_and_nester(cl)
    verify_sec6_flat_cy()
    verify_sec7_ads_c112_bh()
    verify_sec8_gh()
    verify_sec9_toric_and_saddles()
    print(f"ALL CHECKS PASSED: CHECK_COUNT={CHECK_COUNT}")


if __name__ == "__main__":
    main()
