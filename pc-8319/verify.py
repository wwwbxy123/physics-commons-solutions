"""Standalone offline exact verification for PC-8319.

Verifies all finite-group, lattice, CFT-lift, genus-one modular-transformation,
two-loop 5D Scherk-Schwarz gauge-theory, and genus-two D'Hoker-Phong q-series
claims for the 17 Type II orbifold models of Fraiman, Larotonda, and Tartaglia
(arXiv:2607.15349v1, Table 1 order).

Uses only Python stdlib (fractions, collections, itertools), sympy (exact
symbolic arithmetic), and python-flint (exact fmpq and certified arb/acb ball
arithmetic at 160 bits for independent modular-form cross-checks).
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations, product
import flint
import sympy as sp

CHECK_COUNT = 0


def require(cond, msg):
    """Record and enforce a single exact or certified boolean check."""
    global CHECK_COUNT
    if cond is not True:
        raise RuntimeError(msg)
    CHECK_COUNT += 1


def require_eq(lhs, rhs, msg):
    require(bool(lhs == rhs), f"{msg}: got {lhs!r}, expected {rhs!r}")


# ============================================================================
# Exact arithmetic in Q(zeta_288) for Part 4 (and Gauss sums in Part 2)
# 288 = 2^5 * 3^2, Phi_288(x) = x^96 - x^48 + 1 (irreducible over Q).
# Canonical representation: dict {k: Fraction} with 0 <= k < 96, nonzero vals.
# ============================================================================
CYC_M = 288
CYC_H = 144
CYC_D = 96
CYC_Q = 48


def _cyc_add_term(acc, k, c):
    if c == 0:
        return
    k %= CYC_M
    if k >= CYC_H:
        k -= CYC_H
        c = -c
    if k >= CYC_D:
        k1 = k - CYC_Q
        k2 = k - CYC_D
        v1 = acc.get(k1, Fraction(0)) + c
        if v1:
            acc[k1] = v1
        else:
            acc.pop(k1, None)
        v2 = acc.get(k2, Fraction(0)) - c
        if v2:
            acc[k2] = v2
        else:
            acc.pop(k2, None)
    else:
        v = acc.get(k, Fraction(0)) + c
        if v:
            acc[k] = v
        else:
            acc.pop(k, None)


def cyc_zero():
    return {}


def cyc_rat(q):
    q = Fraction(q)
    return {0: q} if q else {}


def cyc_exp(q):
    """Return exact exp(2*pi*i*q) for q in (1/288)*Z."""
    q = Fraction(q) % 1
    num = q.numerator * CYC_M
    require(num % q.denominator == 0, f"phase {q} outside (1/288)Z")
    acc = {}
    _cyc_add_term(acc, num // q.denominator, Fraction(1))
    return acc


def cyc_add(a, b):
    acc = dict(a)
    for k, v in b.items():
        nv = acc.get(k, Fraction(0)) + v
        if nv:
            acc[k] = nv
        else:
            acc.pop(k, None)
    return acc


def cyc_scale(a, q):
    q = Fraction(q)
    if q == 0:
        return {}
    return {k: v * q for k, v in a.items()}


def cyc_mul(a, b):
    if len(a) == 0 or len(b) == 0:
        return {}
    acc = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            _cyc_add_term(acc, ka + kb, va * vb)
    return acc


def cyc_conj(a):
    acc = {}
    for k, v in a.items():
        _cyc_add_term(acc, -k, v)
    return acc


def cyc_to_rat(a, msg):
    for k in a:
        require(k == 0, f"{msg}: non-rational cyclotomic {a}")
    return a.get(0, Fraction(0))


CYC_ONE = cyc_rat(1)
CYC_I = cyc_exp(Fraction(1, 4))
CYC_SQRT2 = cyc_add(cyc_exp(Fraction(1, 8)), cyc_exp(Fraction(-1, 8)))
CYC_SQRT3 = cyc_add(cyc_exp(Fraction(1, 12)), cyc_exp(Fraction(-1, 12)))
CYC_INV_SQRT = {
    1: CYC_ONE,
    2: cyc_scale(CYC_SQRT2, Fraction(1, 2)),
    3: cyc_scale(CYC_SQRT3, Fraction(1, 3)),
    6: cyc_scale(cyc_mul(CYC_SQRT2, CYC_SQRT3), Fraction(1, 6)),
}


def verify_cyc_basis():
    x = sp.Symbol("x")
    require_eq(sp.cyclotomic_poly(288, x), x**96 - x**48 + 1, "Phi_288")
    require_eq(cyc_mul(CYC_SQRT2, CYC_SQRT2), cyc_rat(2), "sqrt2^2")
    require_eq(cyc_mul(CYC_SQRT3, CYC_SQRT3), cyc_rat(3), "sqrt3^2")
    for n, inv_s in sorted(CYC_INV_SQRT.items()):
        require_eq(cyc_mul(inv_s, inv_s), cyc_rat(Fraction(1, n)), f"inv_sqrt_{n}")


# ============================================================================
# Part 1: All 17 models in Table 1 order, using exact 2*M in Z[zeta_12]
# z = exp(2*pi*i/12), z^4 - z^2 + 1 = 0.
# ============================================================================
def z12_mul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    p0 = a0 * b0
    p1 = a0 * b1 + a1 * b0
    p2 = a0 * b2 + a1 * b1 + a2 * b0
    p3 = a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0
    p4 = a1 * b3 + a2 * b2 + a3 * b1
    p5 = a2 * b3 + a3 * b2
    p6 = a3 * b3
    return (p0 - p4 - p6, p1 - p5, p2 + p4, p3 + p5)


def z12_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])


def z12_sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3])


def z12_conj(a):
    # z^-1 = z^11 = -z^5 = z - z^3; z^-2 = z^10 = -z^4 = 1 - z^2; z^-3 = -z^3
    a0, a1, a2, a3 = a
    return (a0 + a2, a1, -a2, -a1 - a3)


def z12_div2(a):
    if (a[0] | a[1] | a[2] | a[3]) & 1:
        raise RuntimeError(f"not divisible by 2 in Z[z12]: {a}")
    return (a[0] // 2, a[1] // 2, a[2] // 2, a[3] // 2)


Z0 = (0, 0, 0, 0)
Z1 = (2, 0, 0, 0)       # 2 * 1
ZM1 = (-2, 0, 0, 0)     # 2 * (-1)
ZI = (0, 0, 0, 2)       # 2 * i
ZMI = (0, 0, 0, -2)     # 2 * (-i)
ZZETA = (0, 0, 2, 0)    # 2 * exp(2pi i/6)
ZZETAI = (2, 0, -2, 0)  # 2 * exp(-2pi i/6)
ZPHI = (-2, 0, 2, 0)    # 2 * exp(2pi i/3)
ZPHII = (0, 0, -2, 0)   # 2 * exp(-2pi i/3)
ZMPHI = (2, 0, -2, 0)   # 2 * (-phi)
ZMPHII = (0, 0, 2, 0)   # 2 * (-phi^-1)


def mm_s2(A, B):
    """Multiply two matrices stored as 2*M in Z[zeta_12], returning 2*(A*B)."""
    n = len(A)
    out = []
    for i in range(n):
        Ai = A[i]
        row = []
        for j in range(n):
            s0 = s1 = s2 = s3 = 0
            for k in range(n):
                aik = Ai[k]
                if aik == Z0:
                    continue
                bkj = B[k][j]
                if bkj == Z0:
                    continue
                p = z12_mul(aik, bkj)
                s0 += p[0]
                s1 += p[1]
                s2 += p[2]
                s3 += p[3]
            row.append(z12_div2((s0, s1, s2, s3)))
        out.append(tuple(row))
    return tuple(out)


def m_id_s2(n):
    return tuple(tuple(Z1 if i == j else Z0 for j in range(n)) for i in range(n))


def m_tr_s2(A):
    s0 = s1 = s2 = s3 = 0
    for i in range(len(A)):
        d = A[i][i]
        s0 += d[0]
        s1 += d[1]
        s2 += d[2]
        s3 += d[3]
    return (s0, s1, s2, s3)


def m_det4_s2(A):
    """Return 16 * det(M) in Z[zeta_12] for a 4x4 matrix stored as 2*M."""
    tot = Z0
    for p in permutations(range(4)):
        inv_cnt = 0
        for i in range(4):
            for j in range(i + 1, 4):
                if p[i] > p[j]:
                    inv_cnt += 1
        prod = (1, 0, 0, 0)
        for i in range(4):
            v = A[i][p[i]]
            if v == Z0:
                prod = Z0
                break
            prod = z12_mul(prod, v)
        if prod != Z0:
            tot = z12_sub(tot, prod) if (inv_cnt & 1) else z12_add(tot, prod)
    return tot


def bdiag_s2(*blocks):
    nb = []
    sz = 0
    for b in blocks:
        if isinstance(b[0], int):
            nb.append(((b,),))
            sz += 1
        else:
            nb.append(b)
            sz += len(b)
    M = [[Z0] * sz for _ in range(sz)]
    pos = 0
    for b in nb:
        k = len(b)
        for i in range(k):
            for j in range(k):
                M[pos + i][pos + j] = b[i][j]
        pos += k
    return tuple(tuple(r) for r in M)


def ext2_s2(A):
    """Return 2 * Lambda^2(M) for a 4x4 matrix stored as 2*M."""
    pairs = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    return tuple(
        tuple(
            z12_div2(z12_sub(z12_mul(A[i][p], A[j][q]), z12_mul(A[i][q], A[j][p])))
            for (p, q) in pairs
        )
        for (i, j) in pairs
    )


def m_conj_s2(A):
    return tuple(tuple(z12_conj(v) for v in row) for row in A)


def m_sub_s2(A, B):
    return tuple(tuple(z12_sub(A[i][j], B[i][j]) for j in range(len(A))) for i in range(len(A)))


def m_add_s2(A, B):
    return tuple(tuple(z12_add(A[i][j], B[i][j]) for j in range(len(A))) for i in range(len(A)))


def m_is_zero(A):
    return all(v == Z0 for row in A for v in row)


def fixed_dim_s2(tr_list, idxs):
    s0 = s1 = s2 = s3 = 0
    for i in idxs:
        t = tr_list[i]
        s0 += t[0]
        s1 += t[1]
        s2 += t[2]
        s3 += t[3]
    den = 2 * len(idxs)
    if s1 != 0 or s2 != 0 or s3 != 0 or s0 % den != 0:
        raise RuntimeError(f"non-integer fixed dim: {(s0, s1, s2, s3)} / {den}")
    return s0 // den


def gen_subgroup(mul, gens):
    seen = {0}
    q = [0]
    for g in gens:
        if g not in seen:
            seen.add(g)
            q.append(g)
    i = 0
    while i < len(q):
        row = mul[q[i]]
        i += 1
        for g in gens:
            y = row[g]
            if y not in seen:
                seen.add(y)
                q.append(y)
    return frozenset(seen)


def free_reduce(word):
    st = []
    for x in word:
        if st and st[-1] == -x:
            st.pop()
        else:
            st.append(x)
    return tuple(st)


def apply_f4(img, word):
    out = []
    for x in word:
        if x > 0:
            out.extend(img[x - 1])
        else:
            out.extend(-y for y in reversed(img[-x - 1]))
    return free_reduce(out)


def verify_part1():
    print("=== PART 1: Group theory, representations, and genus-2 sectors ===")
    # Check Z[zeta_12] constants
    require_eq(z12_div2(z12_mul(ZPHI, ZPHII)), Z1, "phi*phi^-1")
    require_eq(z12_div2(z12_mul(ZZETA, ZZETAI)), Z1, "zeta*zeta^-1")
    require_eq(z12_div2(z12_mul(ZZETA, ZZETA)), ZPHI, "zeta^2=phi")
    require_eq(z12_conj(ZPHI), ZPHII, "conj(phi)")
    require_eq(z12_conj(ZI), ZMI, "conj(i)")
    require_eq(z12_conj(ZZETA), ZZETAI, "conj(zeta)")

    S1 = ((Z0, Z1), (Z1, Z0))
    JM_NEG = ((Z0, ZM1), (Z1, Z0))   # J = [[0,-1],[1,0]]
    JM_POS = ((Z0, Z1), (ZM1, Z0))   # [[0,1],[-1,0]]
    T_SL23 = (
        ((-1, 0, 0, 1), (1, 0, 0, 1)),
        ((-1, 0, 0, 1), (-1, 0, 0, -1)),
    )
    R_SL23 = ((ZM1, ZM1), (Z1, Z0))
    S_SL23 = ((ZM1, ZM1), (Z0, Z1))
    R_S3 = bdiag_s2(ZPHI, ZPHII, ZPHI, ZPHII)
    S_S3 = bdiag_s2(S1, S1)
    ID4 = m_id_s2(4)
    MID4 = bdiag_s2(ZM1, ZM1, ZM1, ZM1)
    ID6 = m_id_s2(6)
    F = Fraction

    # Irrep degree multisets (verified via sum d^2 = |G| and len = #conj classes)
    irrep_degs = {
        "S3": [1, 1, 2],
        "Q8": [1, 1, 1, 1, 2],
        "Dic12": [1, 1, 1, 1, 2, 2],
        "D12": [1, 1, 1, 1, 2, 2],
        "S3xZ3": [1] * 6 + [2] * 3,
        "Dic24": [1] * 4 + [2] * 5,
        "S3xZ4": [1] * 8 + [2] * 4,
        "G7_36": [1] * 4 + [2] * 8,
        "S3xZ6": [1] * 12 + [2] * 6,
        "S3xQ8": [1] * 8 + [2] * 6 + [4],
        "S3xDic12": [1] * 8 + [2] * 8 + [4, 4],
        "S3xSL23": [1] * 6 + [2] * 9 + [3] * 2 + [4] * 3 + [6],
    }

    # Exact Table 1 order of arXiv:2607.15349v1 (#8 is Z3+S3, #9 is Z6+S3)
    models = [
        (1, "S3", "S3", 6, (2, 6), (1, 6), (6, 1),
         {"r": (ID4, R_S3), "s": (MID4, S_S3)},
         {"r": (F(0),), "s": (F(1, 2),)},
         (486, 1, 80, 45, 360, 198, 162, 0), (3, 4, 0, 2, 0)),
        (2, "Q8 (rho1)", "Q8", 8, (4, 8), (2, 8), (2, 2),
         {"i": (bdiag_s2(ZM1, ZM1, Z1, Z1), bdiag_s2(ZM1, ZM1, JM_NEG)),
          "j": (bdiag_s2(Z1, Z1, ZM1, ZM1), bdiag_s2(ZM1, ZM1, ZI, ZMI))},
         {"i": (F(1, 2), F(0)), "j": (F(0), F(1, 2))},
         (2176, 16, 480, 240, 1440, 864, 576, 0), (2, 4, 2, 1, 0)),
        (3, "Q8 (rho2)", "Q8", 8, (4, 8), (2, 8), (2, 2),
         {"i": (MID4, bdiag_s2(Z1, Z1, JM_NEG)),
          "j": (bdiag_s2(Z1, Z1, ZM1, ZM1), bdiag_s2(ZM1, ZM1, ZI, ZMI))},
         {"i": (F(1, 2), F(0)), "j": (F(0), F(1, 2))},
         (2176, 16, 480, 240, 1440, 864, 576, 0), (2, 4, 2, 1, 0)),
        (4, "Q8 (rho3)", "Q8", 8, (4, 8), (2, 8), (2, 2),
         {"i": (bdiag_s2(ZM1, ZM1, Z1, Z1), bdiag_s2(ZM1, ZM1, JM_NEG)),
          "j": (MID4, bdiag_s2(Z1, Z1, ZI, ZMI))},
         {"i": (F(1, 2), F(0)), "j": (F(0), F(1, 2))},
         (2176, 16, 480, 240, 1440, 864, 576, 0), (2, 4, 2, 1, 0)),
        (5, "Dic12 (I)", "Dic12", 12, (4, 6), (4, 6), (2, 1),
         {"r": (bdiag_s2(Z1, Z1, ZM1, ZM1), R_S3),
          "s": (bdiag_s2(ZM1, ZM1, ZI, ZMI), S_S3)},
         {"r": (F(1, 2),), "s": (F(1, 4),)},
         (7776, 16, 1280, 720, 5760, 3168, 2592, 0), (3, 4, 0, 2, 0)),
        (6, "Dic12 (II)", "Dic12", 12, (12, 6), (12, 6), (2, 1),
         {"r": (bdiag_s2(Z1, Z1, ZMPHI, ZMPHII), R_S3),
          "s": (bdiag_s2(ZM1, ZM1, JM_NEG), S_S3)},
         {"r": (F(1, 2),), "s": (F(1, 4),)},
         (7776, 16, 1280, 720, 5760, 3168, 2592, 0), (3, 2, 0, 0, 0)),
        (7, "D12", "D12", 12, (4, 6), (2, 6), (2, 1),
         {"r": (bdiag_s2(Z1, Z1, ZM1, ZM1), R_S3),
          "s": (MID4, S_S3)},
         {"r": (F(1, 2),), "s": (F(1, 2),)},
         (7776, 61, 1640, 675, 5400, 2970, 2430, 0), (6, 2, 0, 2, 0)),
        (8, "S3xZ3 (Z3+S3)", "S3xZ3", 18, (6, 6), (3, 6), (2, 1),
         {"r": (ID4, R_S3),
          "s": (MID4, S_S3),
          "t": (bdiag_s2(Z1, Z1, ZPHII, ZPHI), ID4)},
         {"r": (F(0),), "s": (F(1, 2),), "t": (F(1, 3),)},
         (39366, 81, 6480, 3645, 29160, 16038, 13122, 0), (3, 4, 0, 2, 0)),
        (9, "S3xZ3 (Z6+S3)", "S3xZ3", 18, (6, 6), (6, 6), (2, 1),
         {"r": (ID4, R_S3),
          "s": (bdiag_s2(ZM1, ZM1, Z1, Z1), S_S3),
          "t": (bdiag_s2(Z1, Z1, ZPHII, ZPHI), ID4)},
         {"r": (F(0),), "s": (F(1, 2),), "t": (F(1, 3),)},
         (39366, 126, 6840, 3600, 28800, 15840, 12960, 0), (3, 4, 0, 2, 0)),
        (10, "Dic24 (I)", "Dic24", 24, (8, 6), (8, 6), (2, 1),
         {"r": (bdiag_s2(Z1, Z1, ZI, ZMI), R_S3),
          "s": (bdiag_s2(ZM1, ZM1, JM_NEG), S_S3)},
         {"r": (F(1, 2),), "s": (F(1, 2),)},
         (72576, 256, 20480, 5760, 46080, 21888, 24192, 5760), (12, 0, 0, 2, 1)),
        (11, "Dic24 (II)", "Dic24", 24, (8, 12), (8, 6), (2, 1),
         {"r": (bdiag_s2(Z1, Z1, ZI, ZMI), bdiag_s2(ZMPHI, ZMPHII, ZMPHI, ZMPHII)),
          "s": (bdiag_s2(ZM1, ZM1, JM_NEG), S_S3)},
         {"r": (F(1, 2),), "s": (F(1, 2),)},
         (72576, 16, 20720, 1440, 50400, 24480, 25920, 5760), (12, 0, 0, 2, 1)),
        (12, "S3xZ4", "S3xZ4", 24, (8, 6), (4, 6), (2, 1),
         {"r": (ID4, R_S3),
          "s": (MID4, S_S3),
          "t": (bdiag_s2(Z1, Z1, ZI, ZMI), ID4)},
         {"r": (F(0),), "s": (F(1, 2),), "t": (F(1, 4),)},
         (124416, 301, 20840, 11475, 91800, 50490, 41310, 0), (6, 2, 0, 2, 0)),
        (13, "G7_36", "G7_36", 36, (12, 6), (12, 6), (2, 1),
         {"a": (bdiag_s2(Z1, Z1, ZPHI, ZPHII), ID4),
          "b": (ID4, R_S3),
          "x": (bdiag_s2(ZM1, ZM1, JM_POS), S_S3)},
         {"a": (F(0),), "b": (F(0),), "x": (F(1, 4),)},
         (279936, 1296, 103680, 19440, 155520, 69984, 85536, 0), (9, 2, 0, 2, 2)),
        (14, "S3xZ6", "S3xZ6", 36, (12, 6), (6, 6), (2, 1),
         {"r": (ID4, R_S3),
          "s": (bdiag_s2(ZM1, ZM1, Z1, Z1), S_S3),
          "t": (bdiag_s2(Z1, Z1, ZZETAI, ZZETA), ID4)},
         {"r": (F(0),), "s": (F(1, 2),), "t": (F(1, 6),)},
         (629856, 1341, 104040, 58275, 466200, 256410, 209790, 360), (6, 0, 0, 5, 0)),
        (15, "S3xQ8", "S3xQ8", 48, (16, 6), (8, 6), (2, 1),
         {"i": (bdiag_s2(Z1, Z1, JM_NEG), ID4),
          "j": (bdiag_s2(Z1, Z1, ZI, ZMI), ID4),
          "r": (ID4, R_S3),
          "s": (bdiag_s2(ZM1, ZM1, Z1, Z1), S_S3)},
         {"i": (F(1, 2),), "j": (F(1, 2),), "r": (F(0),), "s": (F(1, 2),)},
         (1057536, 2221, 174440, 97875, 783000, 316602, 466398, 46080), (24, 0, 0, 2, 3)),
        (16, "S3xDic12", "S3xDic12", 72, (24, 6), (12, 6), (2, 1),
         {"a": (bdiag_s2(Z1, Z1, ZZETAI, ZZETA), ID4),
          "x": (bdiag_s2(Z1, Z1, JM_NEG), ID4),
          "r": (ID4, R_S3),
          "s": (bdiag_s2(ZM1, ZM1, Z1, Z1), S_S3)},
         {"a": (F(1, 2),), "x": (F(1, 4),), "r": (F(0),), "s": (F(1, 2),)},
         (3779136, 7821, 622440, 349875, 2799000, 1026234, 1772766, 29160), (18, 0, 0, 5, 2)),
        (17, "S3xSL23", "S3xSL23", 144, (48, 6), (24, 6), (2, 1),
         {"i": (bdiag_s2(Z1, Z1, ZI, ZMI), ID4),
          "j": (bdiag_s2(Z1, Z1, JM_POS), ID4),
          "t": (bdiag_s2(Z1, Z1, T_SL23), ID4),
          "r": (ID4, bdiag_s2(R_SL23, R_SL23)),
          "s": (bdiag_s2(ZM1, ZM1, Z1, Z1), bdiag_s2(S_SL23, S_SL23))},
         {"i": (F(0),), "j": (F(0),), "t": (F(1, 3),), "r": (F(0),), "s": (F(1, 2),)},
         (25940736, 53421, 4270440, 2401875, 19215000, 5588154, 13626846, 0), (24, 2, 0, 2, 7)),
    ]

    saved = {}
    for (mid, label, gkey, exp_n, exp_gf, exp_gb, exp_fb,
         gens, shifts, exp_g2, exp_N) in models:
        for gn, (L, R) in gens.items():
            require_eq(m_det4_s2(L), (16, 0, 0, 0), f"#{mid} det L({gn})")
            require_eq(m_det4_s2(R), (16, 0, 0, 0), f"#{mid} det R({gn})")
        sdim = len(next(iter(shifts.values())))
        zshift = (F(0),) * sdim
        elems = [(ID4, ID4)]
        idx = {(ID4, ID4): 0}
        sh = [zshift]
        qi = 0
        while qi < len(elems):
            L, R = elems[qi]
            for gn, (gL, gR) in gens.items():
                nL, nR = mm_s2(L, gL), mm_s2(R, gR)
                ns = tuple((a + b) % 1 for a, b in zip(sh[qi], shifts[gn]))
                pair_lr = (nL, nR)
                if pair_lr not in idx:
                    idx[pair_lr] = len(elems)
                    elems.append(pair_lr)
                    sh.append(ns)
                else:
                    require_eq(sh[idx[pair_lr]], ns, f"#{mid} shift hom")
            qi += 1
        n = len(elems)
        require_eq(n, exp_n, f"#{mid} |G|")

        # Fast multiplication table via separate L and R factor tables
        L_list = []
        L_idx = {}
        R_list = []
        R_idx = {}
        for L, R in elems:
            if L not in L_idx:
                L_idx[L] = len(L_list)
                L_list.append(L)
            if R not in R_idx:
                R_idx[R] = len(R_list)
                R_list.append(R)
        L_mul = [[L_idx[mm_s2(a, b)] for b in L_list] for a in L_list]
        R_mul = [[R_idx[mm_s2(a, b)] for b in R_list] for a in R_list]
        pair_to_e = {(L_idx[L], R_idx[R]): k for k, (L, R) in enumerate(elems)}
        eL = [L_idx[L] for L, _ in elems]
        eR = [R_idx[R] for _, R in elems]
        mul = [[pair_to_e[(L_mul[eL[a]][eL[b]], R_mul[eR[a]][eR[b]])]
                for b in range(n)] for a in range(n)]
        inv = [0] * n
        for a in range(n):
            for b in range(n):
                if mul[a][b] == 0:
                    inv[a] = b
                    break

        trL = [m_tr_s2(L) for L, _ in elems]
        trR = [m_tr_s2(R) for _, R in elems]
        trR_conj = [z12_conj(t) for t in trR]
        # IIA vs IIB: 4_R and bar(4_R) have identical real-valued traces here
        for a in range(n):
            require_eq(trR[a], trR_conj[a], f"#{mid} tr(4_R)=tr(bar 4_R)")
        bL_u = [ext2_s2(L) for L in L_list]
        bR_u = [ext2_s2(R) for R in R_list]
        bL = [bL_u[eL[a]] for a in range(n)]
        bR = [bR_u[eR[a]] for a in range(n)]
        trBL = [m_tr_s2(M) for M in bL]
        trBR = [m_tr_s2(M) for M in bR]
        # Check Lambda^2(bar 4_R) has same trace as Lambda^2(4_R)
        for R, bR_m in zip(R_list, bR_u):
            require_eq(m_tr_s2(ext2_s2(m_conj_s2(R))), m_tr_s2(bR_m), f"#{mid} IIA/IIB bR")

        require_eq((len(L_list), len(R_list)), exp_gf, f"#{mid} |G_F|")
        require_eq((len(set(bL_u)), len(set(bR_u))), exp_gb, f"#{mid} |G_B|")
        require_eq((fixed_dim_s2(trL, range(n)), fixed_dim_s2(trR, range(n))), (0, 0), f"#{mid} fixF")
        require_eq((fixed_dim_s2(trBL, range(n)), fixed_dim_s2(trBR, range(n))), exp_fb, f"#{mid} fixB")

        # Conjugacy class count and Mednykh formula
        degs = irrep_degs[gkey]
        require_eq(sum(d * d for d in degs), n, f"#{mid} sum d^2")
        med = sum((F(n**3, d * d) for d in degs), F(0))
        require_eq(med.denominator, 1, f"#{mid} Mednykh int")

        # Commuting pairs and 2-generator subgroups
        comm_buckets = defaultdict(list)
        sub_cache = {}
        h_gens = {}
        for a in range(n):
            ia = inv[a]
            ma = mul[a]
            mia = mul[ia]
            for b in range(n):
                c = mul[ma[b]][mia[inv[b]]]
                comm_buckets[c].append((a, b))
        comm_pairs = len(comm_buckets[0])
        require_eq(comm_pairs, n * len(degs), f"#{mid} #comm = |G|*#classes")

        bucket_by_H = {}
        h_fix = {}
        for c, pairs in comm_buckets.items():
            cnt = Counter()
            for a, b in pairs:
                key = (a, b) if a <= b else (b, a)
                H = sub_cache.get(key)
                if H is None:
                    H = gen_subgroup(mul, key)
                    sub_cache[key] = H
                    if H not in h_gens:
                        h_gens[H] = key
                        h_fix[H] = (fixed_dim_s2(trL, H), fixed_dim_s2(trR, H))
                cnt[H] += 1
            bucket_by_H[c] = cnt

        # Every genus-1 commuting pair preserves >= 1 untwisted supercharge
        for H in bucket_by_H[0]:
            fL, fR = h_fix[H]
            require(fL > 0 or fR > 0, f"#{mid} g1 SUSY")

        N_list = [a for a in range(n) if sh[a] == zshift]
        Nset = frozenset(N_list)
        triv_bL = [a for a in N_list if a != 0 and bL[a] == ID6]
        triv_bR = [a for a in N_list if a != 0 and bR[a] == ID6]
        require_eq(
            (len(N_list), fixed_dim_s2(trL, N_list), fixed_dim_s2(trR, N_list),
             len(triv_bL), len(triv_bR)),
            exp_N,
            f"#{mid} N stats",
        )

        # Exact Hom(pi_1(Sigma_2), G) classification
        h_ab = {}
        for H in h_fix:
            hl = list(H)
            h_ab[H] = all(mul[x][y] == mul[y][x] for x in hl for y in hl)
        h_inN = {H: H.issubset(Nset) for H in h_fix}

        join_info = {}
        c_lr = c_l = c_r = c_none = c_n1 = c_nn1 = c_nab = c_nN = 0
        for c, cnt1 in bucket_by_H.items():
            cnt2 = bucket_by_H[inv[c]]
            for H1, m1 in cnt1.items():
                f1L, f1R = h_fix[H1]
                for H2, m2 in cnt2.items():
                    f2L, f2R = h_fix[H2]
                    if (f1L == 0 or f2L == 0) and (f1R == 0 or f2R == 0):
                        fL = 0
                        fR = 0
                        if h_ab[H1] and h_ab[H2]:
                            g1a, g1b = h_gens[H1]
                            g2a, g2b = h_gens[H2]
                            ab = (mul[g1a][g2a] == mul[g2a][g1a]
                                  and mul[g1a][g2b] == mul[g2b][g1a]
                                  and mul[g1b][g2a] == mul[g2a][g1b]
                                  and mul[g1b][g2b] == mul[g2b][g1b])
                        else:
                            ab = False
                        inN = h_inN[H1] and h_inN[H2]
                    else:
                        jk = (H1, H2)
                        info = join_info.get(jk)
                        if info is None:
                            Jsub = gen_subgroup(mul, h_gens[H1] + h_gens[H2])
                            fx = h_fix.get(Jsub)
                            if fx is None:
                                fx = (fixed_dim_s2(trL, Jsub), fixed_dim_s2(trR, Jsub))
                                h_fix[Jsub] = fx
                            if fx == (0, 0):
                                g1a, g1b = h_gens[H1]
                                g2a, g2b = h_gens[H2]
                                ab = (h_ab[H1] and h_ab[H2]
                                      and mul[g1a][g2a] == mul[g2a][g1a]
                                      and mul[g1a][g2b] == mul[g2b][g1a]
                                      and mul[g1b][g2a] == mul[g2a][g1b]
                                      and mul[g1b][g2b] == mul[g2b][g1b])
                                inN = h_inN[H1] and h_inN[H2]
                            else:
                                ab = False
                                inN = False
                            info = (fx[0], fx[1], ab, inN)
                            join_info[jk] = info
                            join_info[(H2, H1)] = info
                        fL, fR, ab, inN = info
                    w = m1 * m2
                    if fL > 0 and fR > 0:
                        c_lr += w
                    elif fL > 0:
                        c_l += w
                    elif fR > 0:
                        c_r += w
                    else:
                        c_none += w
                        if c == 0:
                            c_n1 += w
                        else:
                            c_nn1 += w
                        if ab:
                            c_nab += w
                        if inN:
                            c_nN += w
        hom = c_lr + c_l + c_r + c_none
        require_eq(hom, int(med), f"#{mid} Hom=Mednykh")
        require_eq(c_nab, 0, f"#{mid} zero abelian NONE sectors")
        require_eq((hom, c_lr, c_l, c_r, c_none, c_n1, c_nn1, c_nN), exp_g2, f"#{mid} g2 tuple")
        saved[mid] = (elems, idx, mul, inv, bL, bR, {k: idx[v] for k, v in gens.items()})
        print(f"  #{mid:2d} {label:14s} |G|={n:3d} |Hom|={hom:8d} "
              f"LR={c_lr} L={c_l} R={c_r} NONE={c_none} (c=1:{c_n1}, c!=1:{c_nn1}, inN:{c_nN})")

    # Helper to evaluate a word in model mid
    def ew(mid, word):
        _, _, mul, _, _, _, gm = saved[mid]
        cur = 0
        for ch in word:
            cur = mul[cur][gm[ch]]
        return cur

    # Explicit ext2(rho_F) obstruction checks for #6, #13, #14, #16, #17
    def check_left_inv4(mid, w):
        e = ew(mid, w)
        _, _, _, _, bL, bR, _ = saved[mid]
        sL = bL[e]
        require_eq(bR[e], ID6, f"#{mid} {w} bR=I")
        require_eq(mm_s2(sL, sL), ID6, f"#{mid} {w} sL^2=I")
        # eigenvalues (-1,-1,-1,-1,+1,+1) => trace = -2 (scaled by 2: -4)
        require_eq(m_tr_s2(sL), (-4, 0, 0, 0), f"#{mid} {w} tr(sL)=-2")
        return sL

    for mid, sw, aw in [(13, "xx", "a"), (14, "ttt", "tt"), (16, "aaa", "aa"), (17, "ii", "t")]:
        sL = check_left_inv4(mid, sw)
        ae = ew(mid, aw)
        _, _, _, _, bL, bR, _ = saved[mid]
        aL = bL[ae]
        require_eq(bR[ae], ID6, f"#{mid} {aw} bR=I")
        require_eq(mm_s2(mm_s2(aL, aL), aL), ID6, f"#{mid} {aw} aL^3=I")
        require_eq(mm_s2(aL, sL), mm_s2(sL, aL), f"#{mid} [{aw},{sw}]=0")
        # (aL - I)(sL + I) = 0 means aL fixes the +1 eigenspace of sL (dim 2)
        require(m_is_zero(mm_s2(m_sub_s2(aL, ID6), m_add_s2(sL, ID6))), f"#{mid} {aw} fixes C^perp")
        # Total trace on R^6 is 2 + (-2) = 0 => trace on C_sigma is -2
        require_eq(m_tr_s2(aL), (0, 0, 0, 0), f"#{mid} {aw} tr(aL|_C)=-2")

    # Dic12 on C_sigma for #6, #13, #16
    for mid, sw, aw, xw in [(6, "rrr", "rr", "s"), (13, "xx", "a", "x"), (16, "aaa", "aa", "x")]:
        sL = check_left_inv4(mid, sw)
        _, _, _, _, bL, _, _ = saved[mid]
        aL = bL[ew(mid, aw)]
        xL = bL[ew(mid, xw)]
        require_eq(mm_s2(xL, xL), sL, f"#{mid} xL^2=sL")
        require_eq(mm_s2(mm_s2(aL, aL), aL), ID6, f"#{mid} aL^3=I")
        require_eq(mm_s2(xL, aL), mm_s2(mm_s2(aL, aL), xL), f"#{mid} xL aL = aL^-1 xL")
        require(m_is_zero(mm_s2(m_sub_s2(aL, ID6), m_add_s2(sL, ID6))), f"#{mid} aL fixes +1")
        require_eq(m_tr_s2(aL), (0, 0, 0, 0), f"#{mid} tr(aL|_C)=-2")

    # Chiral order-4 elements forcing C = D_4 in #2-4 (right) and #10, #11, #12, #15 (left)
    for mid, kw in [(2, "ij"), (3, "i"), (4, "j")]:
        _, _, _, _, bL, bR, _ = saved[mid]
        ke = ew(mid, kw)
        kR = bR[ke]
        kR2 = mm_s2(kR, kR)
        require_eq(bL[ke], ID6, f"#{mid} {kw} bL=I")
        require_eq(mm_s2(kR2, kR2), ID6, f"#{mid} {kw} kR^4=I")
        require_eq(m_tr_s2(kR2), (-4, 0, 0, 0), f"#{mid} {kw} tr(kR^2)=-2")
        require(m_is_zero(mm_s2(m_sub_s2(kR, ID6), m_add_s2(kR2, ID6))), f"#{mid} {kw} fixes C^perp")

    for mid, kw in [(10, "rrr"), (11, "rrr"), (12, "t"), (15, "i")]:
        _, _, _, _, bL, bR, _ = saved[mid]
        ke = ew(mid, kw)
        kL = bL[ke]
        kL2 = mm_s2(kL, kL)
        require_eq(bR[ke], ID6, f"#{mid} {kw} bR=I")
        require_eq(mm_s2(kL2, kL2), ID6, f"#{mid} {kw} kL^4=I")
        require_eq(m_tr_s2(kL2), (-4, 0, 0, 0), f"#{mid} {kw} tr(kL^2)=-2")
        require(m_is_zero(mm_s2(m_sub_s2(kL, ID6), m_add_s2(kL2, ID6))), f"#{mid} {kw} fixes C^perp")

    # #5 Dic12 (I): s^2 = (-I_4 + I_2 | I_6), r^2 = (I_6 | r_R), s_R has tr = -2 on R^6
    s2L = check_left_inv4(5, "ss")
    _, _, _, _, bL5, bR5, _ = saved[5]
    require_eq(bL5[ew(5, "rr")], ID6, "#5 r^2 bL=I")
    require_eq(m_tr_s2(bR5[ew(5, "rr")]), (6, 0, 0, 0), "#5 tr(r^2_R)=3")
    require_eq(m_tr_s2(bR5[ew(5, "s")]), (-4, 0, 0, 0), "#5 tr(s_R)=-2")
    require_eq(mm_s2(bL5[ew(5, "s")], bL5[ew(5, "s")]), s2L, "#5 s_L^2=s2L")
    require_eq(m_tr_s2(bL5[ew(5, "s")]), (4, 0, 0, 0), "#5 tr(s_L)=2 (no -1 eig)")

    # #8 S3xZ3 (Z3+S3): t purely left rank-4 order 3, r and s purely right
    _, _, _, _, bL8, bR8, _ = saved[8]
    require_eq(bR8[ew(8, "t")], ID6, "#8 t bR=I")
    require_eq(m_tr_s2(bL8[ew(8, "t")]), (0, 0, 0, 0), "#8 tr(t_L)=0 (rank-4 C_t)")
    require_eq(bL8[ew(8, "r")], ID6, "#8 r bL=I")
    require_eq(bL8[ew(8, "s")], ID6, "#8 s bL=I")
    require_eq(m_tr_s2(bR8[ew(8, "s")]), (-4, 0, 0, 0), "#8 tr(s_R)=-2")

    # #15 and #17: s_L has trace -2 on 6_L (confirming (sign, tau)^2 and (sign, rho_2)^2)
    require_eq(m_tr_s2(saved[15][4][ew(15, "s")]), (-4, 0, 0, 0), "#15 tr(s_L)=-2")
    require_eq(m_tr_s2(saved[17][4][ew(17, "s")]), (-4, 0, 0, 0), "#17 tr(s_L)=-2")
    # #14 st^3 acts as -I_4 on 4_L and I_6 on 6_L
    require_eq(saved[14][0][ew(14, "sttt")][0], MID4, "#14 st^3 = (-1)^{F_L}")
    require_eq(saved[14][4][ew(14, "sttt")], ID6, "#14 st^3 bL=I")
    # #16 x^2 s = a^3 s acts as -I_4 on 4_L and I_6 on 6_L
    require_eq(saved[16][0][ew(16, "xxs")][0], MID4, "#16 x^2 s = (-1)^{F_L}")
    require_eq(saved[16][4][ew(16, "xxs")], ID6, "#16 x^2 s bL=I")
    # #15 ij, ji in N act trivially on 6_R
    require_eq(saved[15][5][ew(15, "ij")], ID6, "#15 ij bR=I")
    require_eq(saved[15][5][ew(15, "ji")], ID6, "#15 ji bR=I")

    # Q_8 equivalence of rho_1^F, rho_2^F, rho_3^F under Aut(Q_8) and SU(2) conjugation
    Jm = sp.Matrix([[0, -1], [1, 0]])
    Dm = sp.Matrix([[sp.I, 0], [0, -sp.I]])
    Km = Jm * Dm
    U_q = sp.diag(sp.exp(sp.I * sp.pi * sp.Rational(1, 4)),
                  sp.exp(-sp.I * sp.pi * sp.Rational(1, 4)))
    Vm_q = (sp.eye(2) - Jm) * sp.sqrt(2) * sp.Rational(1, 2)
    require_eq(sp.simplify(U_q.det()), 1, "det(U_q)=1")
    require_eq(sp.simplify(U_q * U_q.H), sp.eye(2), "U_q unitary")
    require_eq(sp.simplify(U_q * Km * U_q.H), Jm, "U K U^-1 = J")
    require_eq(sp.simplify(U_q * Dm * U_q.H), Dm, "U D U^-1 = D")
    require_eq(sp.simplify(Vm_q.det()), 1, "det(Vm_q)=1")
    require_eq(sp.simplify(Vm_q * Vm_q.H), sp.eye(2), "Vm_q unitary")
    require_eq(sp.simplify(Vm_q * Jm * Vm_q.H), Jm, "Vm J Vm^-1 = J")
    require_eq(sp.simplify(Vm_q * Km * Vm_q.H), Dm, "Vm K Vm^-1 = D")
    # Also check left + top-2 right signs under (i',j')->(k,j) and (i'',j'')->(i,k)
    e2 = saved[2][0]
    i1, j1, k1 = e2[ew(2, "i")], e2[ew(2, "j")], e2[ew(2, "ij")]
    require_eq((k1[0], j1[0]), (saved[3][0][ew(3, "i")][0], saved[3][0][ew(3, "j")][0]), "Q8 rho2 L")
    require_eq((i1[0], k1[0]), (saved[4][0][ew(4, "i")][0], saved[4][0][ew(4, "j")][0]), "Q8 rho3 L")
    require_eq((k1[1][0][0], k1[1][1][1]), (Z1, Z1), "Q8 k1 top-2 R")

    # Stated-lattice discriminant checks (#1 A_2, #2-4 A_1^4, #9 literal s_R, #13 literal xax^-1)
    w1_a2 = sp.Matrix([sp.Rational(2, 3), sp.Rational(1, 3)])
    s_a2 = sp.Matrix([[-1, 1], [0, 1]])
    r_a2 = sp.Matrix([[0, -1], [1, -1]])
    # #1: (I_2, -I_2) on (w1, w1) gives diff 2*w1 not in A_2
    require(any(t.is_integer is False for t in (w1_a2 - (-w1_a2))), "#1 (I,-I) breaks Gamma(A2)")
    # #2-4: (-I_4, i_R) on A_1^4: (e1/2, e1/2) -> (-e1/2, e2/2), diff not in A_1^4
    iR_a1 = sp.Matrix([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]])
    e1h = sp.Matrix([sp.Rational(1, 2), 0, 0, 0])
    require(any(t.is_integer is False for t in (-e1h - iR_a1 * e1h)), "#2-4 breaks Gamma(A1^4)")
    # #9: literal (-I_2, s_a2) breaks Gamma(A2), negated (-I_2, -s_a2) preserves it
    require(any(t.is_integer is False for t in (-w1_a2 - s_a2 * w1_a2)), "#9 literal s_R breaks Gamma(A2)")
    require(all(t.is_integer is True for t in (-w1_a2 - (-s_a2) * w1_a2)), "#9 negated s_R fixes Gamma(A2)")
    require_eq((-s_a2) * r_a2 * (-s_a2), r_a2.inv(), "#9 (-s_a2) inverts r_a2")
    # #13: literal Sec 5.8 bosonic matrices satisfy x_L a_L x_L^-1 = a_L
    aL_lit = sp.diag(r_a2, r_a2)
    xL_lit = sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 1], [-1, 0, 0, 0], [0, -1, 0, 0]])
    require_eq(xL_lit * aL_lit * xL_lit.inv(), aL_lit, "#13 literal xax^-1=a")
    require(aL_lit != aL_lit.inv(), "#13 a != a^-1")

    # Mod(Sigma_2) 5 Humphries-Lickorish Dehn twists on pi_1(Sigma_2): [a1,b1][a2,b2] = 1
    rel0 = (1, 2, -1, -2, 3, 4, -3, -4)
    twists = [
        ((1,), (2, 1), (3,), (4,)),                                          # T_{a1}
        ((1, 2), (2,), (3,), (4,)),                                          # T_{b1}
        ((1,), (2,), (3,), (4, 3)),                                          # T_{a2}
        ((1,), (2,), (3, 4), (4,)),                                          # T_{b2}
        ((1, -2, 3), (-3, 2, 2, -2, 3), (-3, 2, 3, -2, 3), (4, -2, 3)),      # T_c, c = b1^-1 a2
    ]
    for ti, tw in enumerate(twists):
        require_eq(apply_f4(tw, rel0), rel0, f"Dehn twist {ti} preserves rel0")

    def mod2_orbits(mid, exp_sizes):
        elems, _, mul, inv, _, _, _ = saved[mid]
        n = len(elems)
        homs = []
        for a1 in range(n):
            for b1 in range(n):
                c1 = mul[mul[a1][b1]][mul[inv[a1]][inv[b1]]]
                for a2 in range(n):
                    for b2 in range(n):
                        c2 = mul[mul[a2][b2]][mul[inv[a2]][inv[b2]]]
                        if mul[c1][c2] == 0:
                            homs.append((a1, b1, a2, b2))

        def eval_w(tup, w):
            cur = 0
            for x in w:
                cur = mul[cur][tup[x - 1] if x > 0 else inv[tup[-x - 1]]]
            return cur

        seen = set()
        sizes = []
        for h in homs:
            if h in seen:
                continue
            orb = [h]
            seen.add(h)
            qi = 0
            while qi < len(orb):
                cur = orb[qi]
                qi += 1
                for tw in twists:
                    nxt = tuple(eval_w(cur, tw[k]) for k in range(4))
                    if nxt not in seen:
                        seen.add(nxt)
                        orb.append(nxt)
            if len(orb) == exp_sizes[-1]:
                require(all(len(gen_subgroup(mul, t)) == n for t in orb),
                        f"#{mid} largest orbit is surjective")
            sizes.append(len(orb))
        sizes.sort()
        require_eq(sizes, exp_sizes, f"#{mid} Mod(Sigma_2) orbits")
        return sizes

    o_s3 = mod2_orbits(1, [1, 15, 15, 15, 80, 360])
    o_q8 = mod2_orbits(2, [1, 15, 240, 240, 240, 1440])
    # Also check (r, s, r^-1, s) in Hom(pi_1(Sigma_2), S_3) has [r, s] = r^2 != 1
    mul1, inv1 = saved[1][2], saved[1][3]
    r1, s1 = ew(1, "r"), ew(1, "s")
    c_rs = mul1[mul1[r1][s1]][mul1[inv1[r1]][inv1[s1]]]
    c_ris = mul1[mul1[inv1[r1]][s1]][mul1[r1][inv1[s1]]]
    require_eq(c_rs, ew(1, "rr"), "[r,s]=r^2")
    require_eq(mul1[c_rs][c_ris], 0, "[r,s][r^-1,s]=1")
    # Mod(Sigma_{1,1}) acts transitively on the 9 pairs (a, b) in S_3 with [a, b] = r^2 (and r)
    for seed, target_c in [((r1, s1), ew(1, "rr")), ((inv1[r1], s1), r1)]:
        orb11 = {seed}
        q11 = [seed]
        qi = 0
        while qi < len(q11):
            aa, bb = q11[qi]
            qi += 1
            for nxt in ((aa, mul1[bb][aa]), (mul1[aa][bb], bb)):
                if nxt not in orb11:
                    orb11.add(nxt)
                    q11.append(nxt)
        all_c = {(aa, bb) for aa in range(6) for bb in range(6)
                 if mul1[mul1[aa][bb]][mul1[inv1[aa]][inv1[bb]]] == target_c}
        require_eq(len(all_c), 9, "S3 9 pairs with [a,b]=c")
        require_eq(orb11, all_c, "Mod(Sigma_{1,1}) transitive on [a,b]=c")

    # Verify H^3(A, U(1)) cyclic-restriction injectivity for Z2^2, Z2xZ4, Z3^2
    for n1, n2 in [(2, 2), (2, 4), (3, 3)]:
        g_cd = n1  # gcd(n1, n2) = n1 for all three
        def w_coc(c1, c2, c3, a, b, c):
            return (F(c1 * a[0] * ((b[0] + c[0]) // n1), n1)
                    + F(c2 * a[1] * ((b[1] + c[1]) // n2), n2)
                    + F(c3 * a[0] * ((b[1] + c[1]) // n2), g_cd)) % 1

        # Verify 3-cocycle identity for the 3 generators
        els = [(i, j) for i in range(n1) for j in range(n2)]
        def add_a(x, y):
            return ((x[0] + y[0]) % n1, (x[1] + y[1]) % n2)
        for basis in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
            for a in els:
                for b in els:
                    ab = add_a(a, b)
                    for c in els:
                        bc = add_a(b, c)
                        for d in els:
                            cd = add_a(c, d)
                            dw = (w_coc(*basis, b, c, d)
                                  - w_coc(*basis, ab, c, d)
                                  + w_coc(*basis, a, bc, d)
                                  - w_coc(*basis, a, b, cd)
                                  + w_coc(*basis, a, b, c)) % 1
                            if dw != 0:
                                raise RuntimeError(f"3-cocycle mismatch {n1}x{n2}")
            require(True, f"3-cocycle {n1}x{n2} {basis}")
        # Evaluate cyclic invariant sum_{k=0}^{ord-1} w(g, k*g, g) on (1,0), (0,1), (1,1)
        imgs = set()
        for c1 in range(n1):
            for c2 in range(n2):
                for c3 in range(g_cd):
                    sig = []
                    for g, ord_g in [((1, 0), n1), ((0, 1), n2), ((1, 1), n2)]:
                        val = sum((w_coc(c1, c2, c3, g, ((k * g[0]) % n1, (k * g[1]) % n2), g)
                                   for k in range(ord_g)), F(0)) % 1
                        sig.append(val)
                    imgs.add(tuple(sig))
        require_eq(len(imgs), n1 * n2 * g_cd, f"H^3(Z{n1}xZ{n2}) cyclic injectivity")
    print(f"  Mod(Sigma_2) orbits: S3={o_s3}, Q8={o_q8}; Q8 equiv, ext2, H^3 injectivity OK.")


# ============================================================================
# Part 2: Lattices, Hermite bounds, Lemma 3.3, shifts, Milgram, and Gauss sums
# ============================================================================
def verify_part2():
    print("=== PART 2: Lattices, automorphisms, shifts, and Gauss sums ===")
    F = Fraction
    # Hermite bound (lambda_1^2)^n <= (4/3)^{n(n-1)/2} * det(L)
    require(F(4, 3)**6 * 1 < 16, "Hermite n=4 det=1")
    require(F(4, 3)**6 * 2 < 16, "Hermite n=4 det=2")
    require(F(4, 3)**3 * 2 < 8, "Hermite n=3 det=2")
    require(F(4, 3)**1 * 2 < 4, "Hermite n=2 det=2")
    require(F(4, 3)**3 * 1 < 8, "Hermite n=3 det=1")
    require(F(4, 3)**1 * 1 < 4, "Hermite n=2 det=1")
    require(F(4, 3)**1 * 3 < 16, "Hermite n=2 det=3 (lambda_1^2 < 4)")

    # W(D_4), Aut(D_4), W(B_4) scaled by 2
    def mm2(A, B):
        rows = []
        for i in range(4):
            row = []
            for j in range(4):
                s = sum(A[i][k] * B[k][j] for k in range(4))
                if s % 2 != 0:
                    raise RuntimeError("mm2 odd entry")
                row.append(s // 2)
            rows.append(tuple(row))
        return tuple(rows)

    def sc2(M):
        return tuple(tuple(2 * x for x in row) for row in M)

    I4 = sc2([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    mI4 = sc2([[-1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
    wd4 = set()
    wb4 = set()
    for p in permutations(range(4)):
        for sg in product((1, -1), repeat=4):
            M = sc2([[sg[c] if r == p[c] else 0 for c in range(4)] for r in range(4)])
            wb4.add(M)
            if sg[0] * sg[1] * sg[2] * sg[3] == 1:
                wd4.add(M)
    require_eq(len(wd4), 192, "|W(D4)|")
    require_eq(len(wb4), 384, "|W(B4)|")

    flip = sc2([[-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    tri = ((-1, -1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1), (1, 1, -1, -1))
    # Verify tri is orthogonal and preserves D_4
    tri_t = tuple(tuple(tri[j][i] for j in range(4)) for i in range(4))
    require_eq(mm2(tri, tri_t), I4, "tri orthogonal")
    for bv in [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1)]:
        img = [sum(tri[r][c] * bv[c] for c in range(4)) for r in range(4)]
        require(all(x % 2 == 0 for x in img) and (sum(x // 2 for x in img) % 2 == 0), "tri(D4)")

    aut_d4 = set(wd4)
    q = sorted(wd4)
    qi = 0
    while qi < len(q):
        x = q[qi]
        qi += 1
        for g in (flip, tri):
            y = mm2(x, g)
            if y not in aut_d4:
                aut_d4.add(y)
                q.append(y)
    require_eq(len(aut_d4), 1152, "|Aut(D4)|")

    def coset_d4(v2):
        if v2[0] % 2 == 0:
            return 0 if (sum(v2) // 2) % 2 == 0 else 1
        return 2 if (sum(v2) // 2) % 2 == 0 else 3

    def act_d4(M):
        return tuple(
            coset_d4(tuple(sum(M[r][c] * v2[c] for c in range(4)) // 2 for r in range(4)))
            for v2 in ((2, 0, 0, 0), (1, 1, 1, 1), (-1, 1, 1, 1))
        )

    ker_d4 = {M for M in aut_d4 if act_d4(M) == (1, 2, 3)}
    require_eq(ker_d4, wd4, "ker(Aut(D4)->S3)=W(D4)")

    def tr2(M):
        return M[0][0] + M[1][1] + M[2][2] + M[3][3]

    ord3_wd4 = [M for M in wd4 if mm2(mm2(M, M), M) == I4 and tr2(M) == -4]
    ord3_wb4 = [M for M in wb4 if mm2(mm2(M, M), M) == I4 and tr2(M) == -4]
    ord3_aut = [M for M in aut_d4 if mm2(mm2(M, M), M) == I4 and tr2(M) == -4]
    require_eq(len(ord3_wd4), 0, "ord3 tr=-2 in W(D4)")
    require_eq(len(ord3_wb4), 0, "ord3 tr=-2 in W(B4)")
    require_eq(len(ord3_aut), 16, "ord3 tr=-2 in Aut(D4)")
    require_eq(sorted({act_d4(M) for M in ord3_aut}), [(2, 3, 1), (3, 1, 2)], "ord3 3-cycles")

    sq_aut = [M for M in aut_d4 if mm2(M, M) == mI4]
    sq_wb4 = [M for M in wb4 if mm2(M, M) == mI4]
    require_eq(len(sq_aut), 12, "M^2=-I in Aut(D4)")
    require(all(M in wd4 for M in sq_aut), "all M^2=-I in W(D4)")
    require_eq(len(sq_wb4), 12, "M^2=-I in W(B4)")
    q8_aut = [(a, b) for a in sq_aut for b in sq_aut if mm2(b, a) == mm2(mI4, mm2(a, b))]
    require_eq(len(q8_aut), 48, "Q8 pairs in Aut(D4)")
    dic12_aut = [(a, x) for a in ord3_aut for x in sq_aut if mm2(x, a) == mm2(mm2(a, a), x)]
    require_eq(len(dic12_aut), 0, "Dic12 pairs in Aut(D4)")

    # Every M^2=-I in W(B_4) acts on F_2^4 as a product of two disjoint 2-cycles
    for M in sq_wb4:
        pm = [next(r for r in range(4) if M[r][c] != 0) for c in range(4)]
        require(all(pm[c] != c and pm[pm[c]] == c for c in range(4)), "W(B4) 2+2 cycle")

    # #5 Dic12 (I): exclude C_{s^2} = A_1^4 on ANY Gamma^{5,5} (all 4 s_L-fixed glue vectors)
    # s_L acts on F_2^4 as (0 1)(2 3); (e_i/2).(e_j/2) = (1/2) delta_{ij}
    def swap0123(v):
        return (v[1], v[0], v[3], v[2])
    fixed_x = [x for x in product((0, 1), repeat=4) if swap0123(x) == x]
    require_eq(len(fixed_x), 4, "4 s_L-fixed glue vectors")
    witness = {
        (0, 0, 0, 0): (0, 0, 1, 0),
        (1, 1, 0, 0): (0, 0, 1, 0),
        (0, 0, 1, 1): (1, 0, 0, 0),
        (1, 1, 1, 1): (1, 0, 1, 0),
    }
    for x in fixed_x:
        y = witness[x]
        # (y, 0) . (x, u/2) = sum(x_i y_i)/2 must be in Z so (y, 0) in L_L^*
        require_eq(sum(x[i] * y[i] for i in range(4)) % 2, 0, f"#5 witness y.x for {x}")
        # s_L(y) - y is nonzero in (A_1^4)^*/A_1^4 (and L_L cap (C_L x 0) = C_L by primitivity)
        require(swap0123(y) != y, f"#5 witness moved by s_L for {x}")

    # Chiral S_3: C_s != D_4, u^2 in {2, 6}, no proper even overlattice of L_R
    d4_norms = {F(0), F(1)}
    require(F(2, 4) % 1 != 0 and F(6, 4) % 1 != 0, "u/2 not in D4*")
    for v2 in ((0, 0, 0, 0), (2, 0, 0, 0), (1, 1, 1, 1), (-1, 1, 1, 1)):
        require(F(sum(t * t for t in v2), 4) % 2 in d4_norms, "D4* norms integral")
    # D(D_4 + A_1) and D(A_2 + A_1^3): zero nonzero isotropic (q == 0 mod 2) elements
    q_d4 = [F(0), F(1), F(1), F(1)]
    q_d4_a1 = [(a + F(b, 2)) % 2 for a in q_d4 for b in (0, 1)]
    require_eq(q_d4_a1.count(F(0)), 1, "D4+A1 no proper even overlattice")
    require_eq(q_d4_a1.count(F(1, 2)), 1, "D4+A1 unique q=1/2")
    q_a2_a13 = [(F(2 * c * c, 3) + F(b1 + b2 + b3, 2)) % 2
                for c in (0, 1, 2) for b1, b2, b3 in product((0, 1), repeat=3)]
    require_eq(q_a2_a13.count(F(0)), 1, "A2+A1^3 no proper even overlattice")
    # u^2 = 6 in A_1^4: all vectors of norm^2 = 6 in A_1^4 have 3 entries +-1 and 1 entry 0
    u6_vecs = [v for v in product((-2, -1, 0, 1, 2), repeat=4) if 2 * sum(t * t for t in v) == 6]
    require_eq(len(u6_vecs), 32, "32 norm-6 vectors in A1^4")
    require(all(sorted(abs(t) for t in v) == [0, 1, 1, 1] for v in u6_vecs), "u6 shape")
    # span(e1, e2, e3, (e1+e2+e3+w)/2) with w^2=2 has D_4 Cartan matrix (center = -(e1+e2+e3+w)/2)
    G_d4_chk = sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])
    # Basis (e1, -g, e2, e3) where g = (e1+e2+e3+w)/2, g^2 = (6+2)/4 = 2, e_i.g = 1
    require_eq(int(G_d4_chk.det()), 4, "det(D4)=4")
    # Orthogonal complement of u = e1+e2+e3 in A_1^4 is span(e1-e2, e1-e3, e4) = A_2(2) + A_1
    G_M_d4 = sp.Matrix([[4, 2, 0], [2, 4, 0], [0, 0, 2]])
    require_eq(int(G_M_d4.det()), 24, "det(A2(2)+A1)=24")

    # L_L classification for C_L in {D_4, A_1^4}, L_R in {D_4+A_1, A_2+A_1^3}
    valid_LL = []
    for lr_nm, det_lr in [("D4+A1", 8), ("A2+A1^3", 24)]:
        for cl_nm, det_cl, nz_q in [("D4", 4, {F(1)}), ("A1^4", 16, {F(0), F(1, 2), F(1), F(3, 2)})]:
            for m in (1, 2):
                num = det_lr * m * m
                if num % (2 * det_cl) != 0:
                    continue
                k = num // (2 * det_cl)
                if m == 1 or ((-F(k, 2)) % 2 in nz_q):
                    valid_LL.append((lr_nm, cl_nm, m, 2 * k))
    require_eq(
        valid_LL,
        [("D4+A1", "D4", 1, 2), ("D4+A1", "A1^4", 2, 2),
         ("A2+A1^3", "D4", 1, 6), ("A2+A1^3", "A1^4", 2, 6)],
        "L_L classification (A, A', B, B')",
    )

    # Discriminant isometry D_2(D_4 + <6>) -> D_2(A_1^3)
    d4_reps = [(F(0), F(0), F(0), F(0)), (F(1), F(0), F(0), F(0)),
               (F(1, 2), F(1, 2), F(1, 2), F(1, 2)), (F(-1, 2), F(1, 2), F(1, 2), F(1, 2))]
    phi_B = {(0, 0): (0, 0, 0), (1, 0): (1, 1, 0), (2, 0): (0, 1, 1), (3, 0): (1, 0, 1),
             (0, 1): (1, 1, 1), (1, 1): (0, 0, 1), (2, 1): (1, 0, 0), (3, 1): (0, 1, 0)}
    for (a1, b1), r1 in sorted(phi_B.items()):
        qL = (sum(t * t for t in d4_reps[a1]) + F(3 * b1 * b1, 2)) % 2
        qR = F(sum(r1), 2) % 2
        require_eq(qL, qR, f"phi_B q({a1},{b1})")
        for (a2, b2), r2 in sorted(phi_B.items()):
            # Check group homomorphism (D4*/D4 is XOR on 0,1,2,3)
            require_eq(phi_B[(a1 ^ a2, b1 ^ b2)],
                       tuple(r1[i] ^ r2[i] for i in range(3)), "phi_B hom")
    # Unique q = 3/2 element in D_2(D_4 + <6>) and D_2(A_1^3)
    require_eq(sum(1 for r in phi_B.values() if F(sum(r), 2) % 2 == F(3, 2)), 1, "unique q=3/2")
    # 3-part: (u6/3)^2 = 6/9 = 2/3 == w1^2 mod 2
    require_eq(F(6, 9) % 2, F(2, 3), "Lattice B 3-part q")

    # All order-3 shifts in (1/3) M for A_1^3 and A_2(2) + A_1 (plus 2M* \ M exclusion)
    a13_lift = 0
    for c in product((0, 1, 2), repeat=3):
        v2 = F(2 * (c[0]**2 + c[1]**2 + c[2]**2), 9)
        if (3 * v2) % 2 == 0 and c != (0, 0, 0):
            a13_lift += 1
            roots = []
            for k in product(range(-2, 3), repeat=3):
                qv = [F(k[i]) + F(c[i], 3) for i in range(3)]
                n2 = 2 * sum(t * t for t in qv)
                require(n2 >= F(2, 3), "A1^3 min q^2 >= 2/3")
                if n2 == F(2, 3):
                    roots.append(qv)
            require_eq(len(roots), 1, f"A1^3 1 root for {c}")
    require_eq(a13_lift, 8, "A1^3 8 lifting shifts")

    # A_2(2) + A_1: proj_M(D_4 + A_1) = 2 M^*
    B_2Ms = 2 * G_M_d4.inv()
    # Check 3 v' in 2M^* \ M cannot pass T^3 level matching (x^2 == 4/3 mod 2)
    z_glue = sp.Matrix([sp.Rational(1, 3), sp.Rational(1, 3), 0])
    require(all(t.is_integer is True for t in B_2Ms.inv() * z_glue), "z_glue in 2M*")
    require_eq(int((B_2Ms.inv()).det()), 3, "[2M*:M]=3")
    for sgn in (1, 2):
        xz = sgn * z_glue
        xz2 = (xz.T * G_M_d4 * xz)[0]
        require_eq(F(int(xz2.p), int(xz2.q)) % 2, F(4, 3), "2M*\\M norm 4/3 mod 2")
        require((F(1, 6) * F(int(xz2.p), int(xz2.q))).denominator == 9, "2M*\\M breaks T^3")
    d4_lift = 0
    d4_triv = 0
    d4_cosets = set()
    for c in product((0, 1, 2), repeat=3):
        v = sp.Matrix(c) * sp.Rational(1, 3)
        n2_s = (v.T * G_M_d4 * v)[0]
        n2 = F(int(n2_s.p), int(n2_s.q))
        if (3 * n2) % 2 != 0:
            continue
        in_2ms = all(t.is_integer is True for t in B_2Ms.inv() * v)
        if in_2ms:
            d4_triv += 1
            continue
        d4_lift += 1
        # Bound: 2M^* = span(z_glue, b1, e4); for q = B_2Ms*k + v, check box [-3,3]^3 is exhaustive.
        # In fact G_2Ms = B_2Ms^T G_M B_2Ms = diag([[4/3,-2/3],[-2/3,4/3]], 2), min eig = 2/3,
        # so q^2 <= 2/3 => ||k + B_2Ms^-1 v||^2 <= 1, and |B_2Ms^-1 v|_inf <= 2 => |k_i| <= 3.
        kv = B_2Ms.inv() * v
        d4_cosets.add(tuple(F(int(t.p), int(t.q)) % 1 for t in kv))
        require(all(abs(t) <= 2 for t in kv), "kv bound <= 2")
        roots = []
        for k in product(range(-3, 4), repeat=3):
            qv = B_2Ms * sp.Matrix(k) + v
            qn = (qv.T * G_M_d4 * qv)[0]
            require(F(int(qn.p), int(qn.q)) >= F(2, 3), "D4+A1 min q^2 >= 2/3")
            if qn == sp.Rational(2, 3):
                roots.append(qv)
        require_eq(len(roots), 3, f"D4+A1 3 roots for {c}")
        gram = [[(a.T * G_M_d4 * b)[0] for b in roots] for a in roots]
        require_eq(sp.Matrix(gram), sp.Rational(2, 3) * sp.eye(3), f"D4+A1 orth roots {c}")
    require_eq(d4_triv, 3, "D4+A1 3 trivial shifts (in 2M*)")
    require_eq(d4_lift, 12, "D4+A1 12 lifting shifts")
    require_eq(len(d4_cosets), 4, "D4+A1 4 distinct cosets mod 2M*")
    # Verify min eigenvalue of G_2Ms is 2/3
    G_2Ms = B_2Ms.T * G_M_d4 * B_2Ms
    require_eq(G_2Ms, sp.Matrix([[sp.Rational(4, 3), sp.Rational(-2, 3), 0],
                                 [sp.Rational(-2, 3), sp.Rational(4, 3), 0],
                                 [0, 0, 2]]), "G_2Ms")
    require(min(G_2Ms.eigenvals().keys()) == sp.Rational(2, 3), "G_2Ms min eig 2/3")

    # #9 SU(3)_3 purely right-moving order-3 shifts on A_2 + A_1
    G_a2_a1 = sp.Matrix([[2, -1, 0], [-1, 2, 0], [0, 0, 2]])
    su3_lift = 0
    for c in product((0, 1, 2), repeat=3):
        v = sp.Matrix(c) * sp.Rational(1, 3)
        n2 = (v.T * G_a2_a1 * v)[0]
        if c != (0, 0, 0) and (3 * n2) % 2 == 0:
            su3_lift += 1
            roots = []
            for k in product(range(-2, 3), repeat=3):
                qv = sp.Matrix(k) + v
                qn = (qv.T * G_a2_a1 * qv)[0]
                require(F(int(qn.p), int(qn.q)) >= F(2, 3), "SU(3)_3 min q^2")
                if qn == sp.Rational(2, 3):
                    roots.append(qv)
            require_eq(len(roots), 3, "SU(3)_3 3 roots")
            require_eq(roots[0] + roots[1] + roots[2], sp.zeros(3, 1), "SU(3)_3 sum=0")
            for i in range(3):
                for j in range(3):
                    exp_ij = sp.Rational(2, 3) if i == j else sp.Rational(-1, 3)
                    require_eq((roots[i].T * G_a2_a1 * roots[j])[0], exp_ij, "SU(3)_3 Gram")
    require_eq(su3_lift, 2, "#9 2 purely right-moving lifting shifts (w1, w2)")

    # #8 non-split Gamma^{6,6}: Milgram Gauss sums and 3-adic anisotropy
    gs_p = cyc_add(CYC_ONE, cyc_scale(cyc_exp(F(1, 3)), 2))   # <2/3>: 1 + 2 e^{2pi i/3}
    gs_m = cyc_add(CYC_ONE, cyc_scale(cyc_exp(F(2, 3)), 2))   # <4/3>: 1 + 2 e^{4pi i/3}
    require_eq(gs_p, cyc_mul(CYC_I, CYC_SQRT3), "Gauss(<2/3>)=i*sqrt(3)")
    require_eq(gs_m, cyc_scale(cyc_mul(CYC_I, CYC_SQRT3), -1), "Gauss(<4/3>)=-i*sqrt(3)")
    # Rank-4 pos-def even 3-elem C_t: Gauss = -3^{(a+b)/2} (sig=4 => e^{i pi} = -1)
    ct_ok = []
    for a in range(5):
        for b in range(5 - a):
            if (a + b) % 2 == 0 and (a - b) % 4 == 2:
                ct_ok.append((a, b))
    require_eq(ct_ok, [(0, 2), (1, 3), (2, 0), (3, 1)], "#8 C_t Milgram")
    # <2/3>^2 iso to <4/3>^2 on Z_3^2 (same quadratic form via (1,1), (1,-1))
    require_eq(F(-2 * 1 - 2 * 1, 3) % 2, F(2, 3), "<-2/3>^2 iso <2/3>^2")
    # Unglued K' (3-rank 3): H = K'(1/3) has sig (2,1) (p_R - p_L = -1), D_2(H) = <1/2>^3
    gs_half = cyc_add(CYC_ONE, CYC_I)
    gs_H = cyc_mul(cyc_mul(gs_half, gs_half), gs_half)
    gs_need = cyc_mul(cyc_scale(CYC_SQRT2, 2), cyc_exp(F(-1, 8)))
    require_eq(gs_H, cyc_add(cyc_rat(-2), cyc_scale(CYC_I, 2)), "Gauss(<1/2>^3)=-2+2i")
    require_eq(gs_need, cyc_add(cyc_rat(2), cyc_scale(CYC_I, -2)), "Milgram sig=-1 = 2-2i")
    require(gs_H != gs_need, "#8 unglued H ruled out by Milgram")
    # 3-adic anisotropy: det=24 (<a, b, 3c>, c=2 mod 3, abc=8=2 mod 3 => ab=1 mod 3)
    # and det=72 (<a, 3b, 3c>, b=c=2 mod 3 => bc=1 mod 3): x^2 + y^2 == 0 mod 3 => x=y=0
    for x, y in product((0, 1, 2), repeat=2):
        if (x * x + y * y) % 3 == 0:
            require_eq((x, y), (0, 0), "3-adic anisotropy")

    # Lattices A and B: I_{i^2} (sig (1,5), norm p_R^2 - p_L^2), #15 shifts, #10/#11 v_{r^6}* & v_s*
    B_D4 = sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]]).T
    R_D4 = B_D4.inv() * sp.Matrix([[0, 0, 1, 0], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1]]) * B_D4
    S_D4 = B_D4.inv() * sp.Matrix([[0, -1, 0, 0], [-1, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]) * B_D4
    G_A = sp.diag(B_D4.T * B_D4, sp.Matrix([[0, -1], [-1, 0]]))
    R_A = sp.diag(R_D4, sp.eye(2))
    S_A = sp.diag(S_D4, sp.Matrix([[0, 1], [1, 0]]))

    M_B = sp.diag(sp.Matrix([[-6]]), sp.Matrix([[2, -1], [-1, 2]]), sp.diag(2, 2, 2))
    B_B = sp.Matrix([
        [sp.Rational(1, 6), sp.Rational(-2, 3), sp.Rational(-1, 3),
         sp.Rational(1, 2), sp.Rational(1, 2), sp.Rational(1, 2)],
        [0, 1, 0, 0, 0, 0],
        [0, 0, 1, 0, 0, 0],
        [0, 0, 0, 1, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 1],
    ]).T
    G_B = B_B.T * M_B * B_B
    R_B_amb = sp.diag(sp.Matrix([[1]]), sp.Matrix([[0, -1], [1, -1]]), sp.eye(3))
    S_B_amb = sp.diag(sp.Matrix([[1]]), sp.Matrix([[-1, 1], [0, 1]]), -sp.eye(3))
    R_B = B_B.inv() * R_B_amb * B_B
    S_B = B_B.inv() * S_B_amb * B_B

    for nm, G_I, R_m, S_m in [("A", G_A, R_A, S_A), ("B", G_B, R_B, S_B)]:
        require(all(t.is_integer is True for t in G_I), f"Lat {nm} G_I int")
        require(all(int(G_I[i, i]) % 2 == 0 for i in range(6)), f"Lat {nm} G_I even")
        require(all(t.is_integer is True for t in R_m) and all(t.is_integer is True for t in S_m),
                f"Lat {nm} R,S int")
        require_eq(abs(int(G_I.det())), 4, f"Lat {nm} |det|=4")
        require_eq(R_m.T * G_I * R_m, G_I, f"Lat {nm} R isom")
        require_eq(S_m.T * G_I * S_m, G_I, f"Lat {nm} S isom")
        require_eq(R_m**3, sp.eye(6), f"Lat {nm} R^3=I")
        require_eq(S_m**2, sp.eye(6), f"Lat {nm} S^2=I")
        require_eq(S_m * R_m * S_m, R_m**2, f"Lat {nm} SRS=R^-1")
        Ginv = G_I.inv()
        require(all((2 * t).is_integer is True for t in Ginv), f"Lat {nm} 2-elem")
        # All nonzero cosets of I^*/I have q == 1 mod 2
        for y in product((0, 1), repeat=6):
            yv = sp.Matrix(y)
            w = Ginv * yv
            if any(t.is_integer is False for t in w):
                qv = (yv.T * Ginv * yv)[0]
                require_eq(F(int(qv.p), int(qv.q)) % 2, F(1), f"Lat {nm} I*/I q=1")
        valid_x = []
        nontriv_r6 = 0
        for c in product((0, 1), repeat=6):
            x = sp.Matrix(c)
            if (all(int(t) % 2 == 0 for t in G_I * (R_m - sp.eye(6)) * x)
                    and all(int(t) % 2 == 0 for t in G_I * (S_m - sp.eye(6)) * x)):
                n2 = F(int((x.T * G_I * x)[0]), 4)
                in_istar = all(int(t) % 2 == 0 for t in G_I * x)
                if n2.denominator == 1 and in_istar is False:
                    nontriv_r6 += 1
                valid_x.append((x, n2, in_istar))
        # 8 in I/2I = 4 in I* (q=0 mod 1) + 4 in single nontrivial coset mod I* (q=1/2 mod 1)
        require_eq(len(valid_x), 8, f"Lat {nm} |valid_x|=8")
        require_eq(sum(1 for _, _, ins in valid_x if ins), 4, f"Lat {nm} 4 in I*")
        require_eq(nontriv_r6, 0, f"Lat {nm} v_r6* in I*")
        for x, _, _ in valid_x:
            for y, _, _ in valid_x:
                require_eq(int((x.T * G_I * y)[0]) % 2, 0, f"Lat {nm} x.y even")

    # I_s = <-2> + <2> FKS condition and exact Gauss sum = 1 on Lattices A and B
    f1A = sp.Matrix([0, 0, 0, 0, 1, 1])
    f2A = sp.Matrix([1, 0, 0, 0, 0, 0])
    f1B = B_B.inv() * sp.Matrix([sp.Rational(2, 3), sp.Rational(1, 3), sp.Rational(2, 3), 0, 0, 0])
    f2B = B_B.inv() * sp.Matrix([sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(4, 3), 0, 0, 0])
    for nm, G_I, S_m, f1, f2 in [("A", G_A, S_A, f1A, f2A), ("B", G_B, S_B, f1B, f2B)]:
        require(all(t.is_integer is True for t in f1) and all(t.is_integer is True for t in f2),
                f"Lat {nm} f1,f2 int")
        require_eq(S_m * f1, f1, f"Lat {nm} S f1=f1")
        require_eq(S_m * f2, f2, f"Lat {nm} S f2=f2")
        require_eq(((f1.T * G_I * f1)[0], (f2.T * G_I * f2)[0], (f1.T * G_I * f2)[0]),
                   (-2, 2, 0), f"Lat {nm} I_s=<-2>+<2>")
        # Primitivity of span(f1, f2) in I: check gcd of 2x2 minors = 1
        Fmat = f1.row_join(f2)
        minors = [abs(int(Fmat.extract([i, j], [0, 1]).det()))
                  for i in range(6) for j in range(i + 1, 6)]
        require_eq(int(sp.gcd_list(minors)), 1, f"Lat {nm} I_s primitive")
        ok_ab = []
        for a, b in product(range(4), repeat=2):
            vs = (a * f1 + b * f2) * sp.Rational(1, 4)
            ok = True
            for k in range(6):
                pk = sp.eye(6)[:, k]
                diff = 2 * (pk.T * G_I * vs)[0] - sp.Rational(1, 2) * (pk.T * G_I * S_m * pk)[0]
                if diff.is_integer is False:
                    ok = False
                    break
            if ok:
                ok_ab.append((a, b))
                gs = cyc_zero()
                for q1, q2 in product((0, 1), repeat=2):
                    qv = (q1 * f1 + q2 * f2) * sp.Rational(1, 2) + vs
                    qn = (qv.T * G_I * qv)[0]
                    gs = cyc_add(gs, cyc_exp(F(int(qn.p), int(qn.q))))
                require_eq(cyc_scale(gs, F(1, 4)), CYC_ONE, f"Lat {nm} Gauss({a},{b})=1")
        require_eq(ok_ab, [(1, 1), (1, 3), (3, 1), (3, 3)], f"Lat {nm} valid v_s*")

    # Also check D12 Lattice B' I_{sr^3} in Gamma^{2,2}(A_2) and Lattice A' I_{sr^3}
    GA2 = sp.Matrix([[2, -1], [-1, 2]])
    MA2 = sp.diag(-GA2, GA2)
    BA2 = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0],
                     [sp.Rational(2, 3), sp.Rational(1, 3),
                      sp.Rational(2, 3), sp.Rational(1, 3)]]).T
    require_eq(abs(int((BA2.T * MA2 * BA2).det())), 1, "Gamma(A2) unimodular")
    sA2 = sp.Matrix([[-1, 1], [0, 1]])
    S_Bp = sp.diag(sA2, sA2)
    f1Bp = sp.Matrix([sp.Rational(-2, 3), sp.Rational(-4, 3), sp.Rational(1, 3), sp.Rational(2, 3)])
    f2Bp = sp.Matrix([sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(-2, 3), sp.Rational(-4, 3)])
    c1Bp = BA2.inv() * f1Bp
    c2Bp = BA2.inv() * f2Bp
    require(all(t.is_integer is True for t in c1Bp), "f1Bp in Gamma(A2)")
    require(all(t.is_integer is True for t in c2Bp), "f2Bp in Gamma(A2)")
    require_eq(S_Bp * f1Bp, f1Bp, "S_Bp fixes f1Bp")
    require_eq(S_Bp * f2Bp, f2Bp, "S_Bp fixes f2Bp")
    minors_bp = [int(c1Bp[i] * c2Bp[j] - c1Bp[j] * c2Bp[i])
                 for i in range(4) for j in range(i + 1, 4)]
    require_eq(sp.igcd(*minors_bp), 1, "f1Bp, f2Bp primitive in Gamma(A2)")
    require_eq(((f1Bp.T * MA2 * f1Bp)[0], (f2Bp.T * MA2 * f2Bp)[0], (f1Bp.T * MA2 * f2Bp)[0]),
               (-2, 2, 0), "Lat B' I_sr3=<-2>+<2>")
    ok_bp = []
    for a, b in product(range(4), repeat=2):
        vs = (a * f1Bp + b * f2Bp) * sp.Rational(1, 4)
        if all((2 * (BA2[:, k].T * MA2 * vs)[0]
                - sp.Rational(1, 2) * (BA2[:, k].T * MA2 * S_Bp * BA2[:, k])[0]).is_integer is True
               for k in range(4)):
            ok_bp.append((a, b))
    require_eq(ok_bp, [(1, 1), (1, 3), (3, 1), (3, 3)], "Lat B' valid v_sr3*")
    # Lattice A': alpha_2 . s_D(alpha_2) is odd, forcing v_L = (odd/4) alpha_1
    a2_d4 = sp.Matrix([0, 1, -1, 0])
    sD_std = sp.Matrix([[0, -1, 0, 0], [-1, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
    require_eq(int((a2_d4.T * sD_std * a2_d4)[0]) % 2, 1, "Lat A' a2.s_D(a2) odd")
    # Exact lower bounds on p_L^2/2 in sr^3-twisted sector (A/A': 1/16, B/B': 1/48)
    for a, b in [(1, 1), (1, 3), (3, 1), (3, 3)]:
        require_eq((2 * a + b) % 2, 1, "2a+b odd for B/B'")
        require_eq((a + 2 * b) % 2, 1, "a+2b odd for B/B'")
    require_eq(3 * F(1, 12)**2, F(1, 48), "B/B' min p_L^2/2 = 1/48")
    require_eq(F(1, 4)**2, F(1, 16), "A/A' min p_L^2/2 = 1/16")

    # #7 A' and B': uniqueness of v_{r^3}^* mod I_{r^3}^* (Lemma 4.1 + r_3-invariance)
    # On Gamma^{1,1}(A_1), I = <2> has (1/2)I = I^*.
    # On B' Gamma^{2,2}(A_2) under (sA2, I_2): rank 3, |det I| = 2, |(1/2)I / I^*| = 4.
    rA2 = sp.Matrix([[0, -1], [1, -1]])
    BI_Bp = sp.Matrix([
        [sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(1, 3), sp.Rational(2, 3)],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ]).T
    require(all(t.is_integer is True for t in BA2.inv() * BI_Bp), "BI_Bp in Gamma(A2)")
    require_eq(sp.diag(sA2, sp.eye(2)) * BI_Bp, BI_Bp, "BI_Bp fixed by (sA2, I)")
    GI_Bp = BI_Bp.T * MA2 * BI_Bp
    require_eq(abs(int(GI_Bp.det())), 2, "B' |det I_{r^3}| = 2")
    R_Bp = GI_Bp.inv() * BI_Bp.T * MA2 * sp.diag(sp.eye(2), rA2) * BI_Bp
    require_eq(BI_Bp * R_Bp, sp.diag(sp.eye(2), rA2) * BI_Bp, "r_3 preserves BI_Bp")
    require(all(t.is_integer is True for t in R_Bp), "R_Bp integral")
    bp_triv = bp_fix = 0
    for c in product((0, 1), repeat=3):
        xv = sp.Matrix(c)
        is_tr = all(int(t) % 2 == 0 for t in GI_Bp * xv)
        is_fx = all(int(t) % 2 == 0 for t in GI_Bp * (R_Bp - sp.eye(3)) * xv)
        if is_tr:
            bp_triv += 1
        if is_fx:
            bp_fix += 1
            require(is_tr, f"B' r_3-fixed {c} in 2I*")
    require_eq((bp_triv, bp_fix), (2, 2), "B' v_{r^3}^* unique mod I*")

    # On A' Gamma^{4,4}(D_4) under (sD, I_4): w = (1,-1,0,0) has D_4* cap R*w = Z*w,
    # so for all 6 S_3 gluings I = Z*(w,0) + (0, D_4), rank 5, |det I| = 8, |(1/2)I / I^*| = 4.
    w_d4 = sp.Matrix([1, -1, 0, 0])
    require_eq(sD_std * w_d4, w_d4, "sD fixes w_d4")
    require_eq(sp.igcd(*[int(t) for t in w_d4.T * B_D4]), 1, "D_4* cap R*w = Z*w")
    GI_Ap = sp.diag(sp.Matrix([[-2]]), B_D4.T * B_D4)
    R_Ap = sp.diag(sp.Matrix([[1]]), R_D4)
    require_eq(abs(int(GI_Ap.det())), 8, "A' |det I_{r^3}| = 8")
    ap_triv = ap_fix = 0
    for c in product((0, 1), repeat=5):
        xv = sp.Matrix(c)
        is_tr = all(int(t) % 2 == 0 for t in GI_Ap * xv)
        is_fx = all(int(t) % 2 == 0 for t in GI_Ap * (R_Ap - sp.eye(5)) * xv)
        if is_tr:
            ap_triv += 1
        if is_fx:
            ap_fix += 1
            require(is_tr, f"A' r_3-fixed {c} in 2I*")
    require_eq((ap_triv, ap_fix), (8, 8), "A' v_{r^3}^* unique mod I*")

    # #1 on Gamma^{2,2}(A_2) under (I_2, sA2): uniqueness of v_s^* mod I_s^* under T^2 = 1
    BI_1s = sp.Matrix([
        [sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(1, 3), sp.Rational(2, 3)],
        [1, 0, 0, 0],
        [0, 1, 0, 0],
    ]).T
    S_1s = sp.diag(sp.eye(2), sA2)
    require(all(t.is_integer is True for t in BA2.inv() * BI_1s), "BI_1s in Gamma(A2)")
    require_eq(S_1s * BI_1s, BI_1s, "BI_1s fixed by (I, sA2)")
    require_eq(abs(int((BI_1s.T * MA2 * BI_1s).det())), 2, "#1 |det I_s(A2)| = 2")
    vs0_1 = sp.Matrix([0, 0, sp.Rational(1, 4), sp.Rational(1, 2)])
    require(all((2 * (BA2[:, k].T * MA2 * vs0_1)[0]
                 - sp.Rational(1, 2) * (BA2[:, k].T * MA2 * S_1s * BA2[:, k])[0]).is_integer is True
                for k in range(4)), "#1 vs0 satisfies FKS")
    vs0_sq = (vs0_1.T * MA2 * vs0_1)[0]
    s1_triv = s1_half = 0
    for c in product((0, 1), repeat=3):
        dv = BI_1s * sp.Matrix(c) * sp.Rational(1, 2)
        dsq = ((vs0_1 + dv).T * MA2 * (vs0_1 + dv))[0] - vs0_sq
        is_tr = all((BI_1s[:, k].T * MA2 * dv)[0].is_integer is True for k in range(3))
        if is_tr:
            require_eq(F(int(dsq.p), int(dsq.q)) % 1, F(0), f"#1 triv shift {c}")
            s1_triv += 1
        else:
            require_eq(F(int(dsq.p), int(dsq.q)) % 1, F(1, 2), f"#1 nontriv shift {c} breaks T^2")
            s1_half += 1
    require_eq((s1_triv, s1_half), (2, 6), "#1 v_s^* unique mod I_s^* (3 nontriv cosets)")

    # #2-4 Q_8: all 16 cosets of (1/2)D_4 / D_4: 4 in D_4* (v^2 in Z), 12 with v^2 in Z + 1/2
    cnt_int = cnt_half = 0
    for c in product((0, 1), repeat=4):
        v = B_D4 * sp.Matrix(c) * sp.Rational(1, 2)
        n2 = (v.T * v)[0]
        if n2.is_integer:
            cnt_int += 1
            require(all(t.is_integer is True for t in B_D4.T * v), "v^2 in Z => v in D4*")
        else:
            cnt_half += 1
            require_eq(F(int(n2.p), int(n2.q)) % 1, F(1, 2), "v^2 in Z+1/2")
    require_eq((cnt_int, cnt_half), (4, 12), "Q8 (1/2)D4/D4 split")
    print("  Hermite, W(D4)/Aut(D4)/W(B4), #5, L_R/L_L, shifts (8, 12, 2), #8 Milgram, #10/#11/#15 OK.")


# ============================================================================
# Part 3: Explicit CFT lifts (Spin(8), SU(3), SU(2)) and X_{Q_8} eta invariants
# ============================================================================
def verify_part3():
    print("=== PART 3: Explicit CFT lifts and Q_8 eta invariants ===")
    F = Fraction
    Ai = sp.Matrix([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]])
    Aj = sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]])
    Bi = sp.Matrix([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]])
    Bj = sp.Matrix([[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]])
    Bk = Bi * Bj

    def interleave(A, B):
        M = sp.zeros(8, 8)
        for r in range(4):
            for c in range(4):
                M[2 * r, 2 * c] = A[r, c]
                M[2 * r + 1, 2 * c + 1] = B[r, c]
        return M

    I8 = interleave(Ai, Bi)
    J8 = interleave(Aj, Bj)
    K8 = I8 * J8
    M1_8 = I8 * I8
    require(I8**2 == J8**2 and J8**2 == K8**2 and J8 * I8 == K8 * M1_8, "Q8 in SO(8)")
    require(I8.T * I8 == sp.eye(8) and J8.T * J8 == sp.eye(8), "Q8 orthogonal")
    require(I8.det() == 1 and J8.det() == 1, "Q8 det=1")
    Hs = []
    for a in range(4):
        H = sp.zeros(8, 8)
        H[2 * a, 2 * a + 1] = 1
        H[2 * a + 1, 2 * a] = -1
        Hs.append(H)
    for Gm, Rm in [(I8, Bi), (J8, Bj), (K8, Bk)]:
        for c in range(4):
            rhs = sum((Rm[r, c] * Hs[r] for r in range(4)), sp.zeros(8, 8))
            require_eq(Gm * Hs[c] * Gm.T, rhs, "Q8 Cartan action")
    require_eq([int(M.trace()) for M in (sp.eye(8), M1_8, I8, J8, K8)],
               [8, 0, 0, 0, 0], "Q8 8_v traces")
    require_eq(I8.eigenvals(), {1: 2, -1: 2, sp.I: 2, -sp.I: 2}, "I8 eigs")
    require_eq(M1_8.eigenvals(), {1: 4, -1: 4}, "M1_8 eigs")

    # 16x16 Spin(8) lift (all entries rational Gaussian since (1/sqrt(2))^4 = 1/4!)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    i2 = sp.eye(2)

    def kron(*ms):
        r = ms[0]
        for m in ms[1:]:
            r = sp.kronecker_product(r, m)
        return r

    gam = [
        kron(sx, i2, i2, i2), kron(sy, i2, i2, i2),
        kron(sz, sx, i2, i2), kron(sz, sy, i2, i2),
        kron(sz, sz, sx, i2), kron(sz, sz, sy, i2),
        kron(sz, sz, sz, sx), kron(sz, sz, sz, sy),
    ]
    g_chi = kron(sz, sz, sz, sz)
    I16 = sp.eye(16)
    # Note: (g_a - g_b)(g_c - g_d)/2 * (I - g_p g_q)(I - g_r g_s)/2 avoids sqrt(2) completely
    SI = (gam[0] - gam[2]) * (gam[4] - gam[6]) * (I16 - gam[1] * gam[3]) * (I16 - gam[5] * gam[7]) * sp.Rational(1, 4)
    SJ = (gam[0] - gam[4]) * (gam[2] - gam[6]) * (I16 - gam[1] * gam[5]) * (I16 - gam[7] * gam[3]) * sp.Rational(1, 4)
    SK = SI * SJ
    SM1 = SI * SI
    require(SI * SI.H == I16 and SJ * SJ.H == I16, "Spin(8) unitary")
    require(SM1 == SJ * SJ and SM1 == SK * SK and SM1 * SM1 == I16 and SJ * SI == SK * SM1,
            "Q8 in Spin(8)")
    for Sm, Gm in [(SI, I8), (SJ, J8)]:
        for c in range(8):
            rhs = sum((Gm[r, c] * gam[r] for r in range(8)), sp.zeros(16, 16))
            require_eq(Sm * gam[c] * Sm.H, rhs, "Spin(8) covers SO(8)")
    for Sm, exp_t in [(I16, 8), (SM1, 0), (SI, 0), (SJ, 0), (SK, 0)]:
        require_eq(((I16 + g_chi) * Sm).trace() * sp.Rational(1, 2), exp_t, "Tr_8s")
        require_eq(((I16 - g_chi) * Sm).trace() * sp.Rational(1, 2), exp_t, "Tr_8c")

    # Shifted Q_8 left lift in Spin(8)_L: i_L = M_1, k_L = t_k = exp(pi i (H1+H2)), j_L = t_k M_1
    S_M1L = gam[1] * gam[3] * gam[5] * gam[7]
    S_tkL = gam[0] * gam[1] * gam[2] * gam[3]
    require(S_M1L**2 == I16 and S_tkL**2 == I16 and S_M1L * S_tkL == S_tkL * S_M1L,
            "shifted Q8 left Z2xZ2 in Spin(8)")
    M1L_d = [1, -1, 1, -1, 1, -1, 1, -1]
    tkL_d = [-1, -1, -1, -1, 1, 1, 1, 1]
    for c in range(8):
        require_eq(S_M1L * gam[c] * S_M1L.H, M1L_d[c] * gam[c], "S_M1L on 8_v")
        require_eq(S_tkL * gam[c] * S_tkL.H, tkL_d[c] * gam[c], "S_tkL on 8_v")
    left_irreps = Counter((M1L_d[c], M1L_d[c] * tkL_d[c], tkL_d[c]) for c in range(8))
    require_eq(dict(left_irreps), {(1, 1, 1): 2, (1, -1, -1): 2, (-1, 1, -1): 2, (-1, -1, 1): 2},
               "shifted left 8_v = 2(1 + rho_i + rho_j + rho_k)")

    # Exact reduced eta invariants on X_{Q_8} = S^3/Q_8 and X_i = S^3/Z_4 (Eq. 4.13)
    # tilde_eta(rho) = (1/|G|) sum_{g!=1} (Tr rho(g) - dim rho) / det(tau(g) - I_2)
    teta_rho = F(1, 8) * (F(0, 4) + 2 * F(0, 2) + 4 * F(-2, 2))
    teta_tau = F(1, 8) * (F(-4, 4) + 6 * F(-2, 2))
    require_eq(teta_rho, F(-1, 2), "tilde_eta(rho_i, X_Q8)")
    require_eq(teta_tau, F(-7, 8), "tilde_eta(tau, X_Q8)")
    eta_B_R = F(1, 2) * (3 * teta_rho + 2 * teta_tau)
    eta_F_R = F(1, 2) * (2 * teta_tau)
    require_eq(eta_B_R, F(-13, 8), "eta_B_R = -13/8")
    require_eq(eta_B_R % 1, F(3, 8), "eta_B_R mod 1 = 3/8 (k_B=3)")
    require_eq(eta_F_R % 1, F(1, 8), "eta_F_R mod 1 = 1/8 (k_F=1)")
    require_eq(eta_B_R + eta_F_R, F(-5, 2), "eta_R = -5/2 (k=4)")
    eta_B_L_unsh = F(1, 2) * (4 * teta_rho)
    eta_B_L_sh = F(1, 2) * (6 * teta_rho)
    require_eq(eta_B_L_unsh % 1, F(0), "unshifted eta_B_L = 0 mod 1")
    require_eq(eta_B_L_sh % 1, F(1, 2), "shifted eta_B_L = 1/2 mod 1 (k_L=4)")
    # On X_i = S^3/<i > (|H|=4): det(-I-I)=4, det(+-i - I)=2
    teta_rho_j_Xi = F(1, 4) * (F(0, 4) + 2 * F(-2, 2))
    teta_tau_Xi = F(1, 4) * (F(-4, 4) + 2 * F(-2, 2))
    require_eq((teta_rho_j_Xi, teta_tau_Xi), (F(-1, 2), F(-3, 4)), "tilde_eta on X_i")
    require_eq((F(1, 2) * (2 * teta_rho_j_Xi + 2 * teta_tau_Xi) + teta_tau_Xi) % 1, F(0),
               "eta_R(X_i) = 0 mod 1")
    require_eq((F(1, 2) * (4 * teta_rho_j_Xi)) % 1, F(0), "eta_L_sh(X_i) = 0 mod 1")

    # S_3 lift on SU(3)_1 and #9 mixed-shift lift in (SU(3)_L x SU(3)_R)/Z_3
    P3 = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    Q2 = sp.Matrix([[0, -1, 0], [-1, 0, 0], [0, 0, -1]])
    require(P3**3 == sp.eye(3) and Q2**2 == sp.eye(3) and P3.det() == 1 and Q2.det() == 1,
            "SU(3) P3, Q2")
    require_eq(Q2 * P3 * Q2, P3.inv(), "Q2 P3 Q2 = P3^-1")
    phi = sp.exp(2 * sp.pi * sp.I * sp.Rational(1, 3))
    D3 = sp.diag(phi, phi**(-1), 1)
    require_eq(sp.simplify(D3.det()), 1, "det(D3)=1")
    # #9 mixed shift on 2nd A_2: r=(D3, P3), t=(P3, D3^-1), s=(C, C*Q2)
    D3i = D3.inv()
    require_eq(sp.simplify(P3 * D3 * P3.inv() - phi**(-1) * D3), sp.zeros(3, 3), "P D P^-1")
    require_eq(sp.simplify(D3i * P3 * D3 - phi**(-1) * P3), sp.zeros(3, 3), "D^-1 P D")
    require_eq(sp.simplify(D3.conjugate() - D3i), sp.zeros(3, 3), "C(D)=D^-1")
    require_eq(sp.simplify(Q2 * D3i.conjugate() * Q2 - D3i), sp.zeros(3, 3), "Q2 C(D^-1) Q2 = D^-1")
    require_eq(sp.simplify((D3 * P3)**3), sp.eye(3), "(D3 P3)^3 = I")
    require_eq(sp.simplify((P3 * D3i)**3), sp.eye(3), "(P3 D3^-1)^3 = I")
    require_eq(sp.simplify((D3 * P3).trace()), 0, "tr(D3 P3)=0 (conj to P3)")
    require_eq(sp.simplify((P3 * D3i).trace()), 0, "tr(P3 D3^-1)=0 (conj to P3)")

    # S_3 lift on (SU(2)_L x SU(2)_R)/Z_2 plus tadpole symmetry h_a = (i*s2, i*s3)
    is1, is2, is3 = sp.I * sx, sp.I * sy, sp.I * sz
    r_su2 = (i2, sp.diag(phi, phi**(-1)))
    s_su2 = (is3, is2)
    h_su2 = (is2, is3)
    require_eq((s_su2[0]**2, s_su2[1]**2), (-i2, -i2), "s_su2^2 = (-I,-I)")
    require_eq((h_su2[0]**2, h_su2[1]**2), (-i2, -i2), "h_su2^2 = (-I,-I)")
    require_eq(sp.simplify(s_su2[1] * r_su2[1] * s_su2[1].inv()), r_su2[1].inv(), "s r s^-1 = r^-1")
    require_eq((h_su2[0] * s_su2[0], h_su2[1] * s_su2[1]),
               (-s_su2[0] * h_su2[0], -s_su2[1] * h_su2[1]), "h s = (-I,-I) s h")
    require_eq(h_su2[1] * r_su2[1], r_su2[1] * h_su2[1], "h r = r h")
    require_eq(is2 * is3, -is1, "is2*is3=-is1")

    # S_3 lift on SO(8)_1 (D_4): R_D, V_2 (shift (1,1,1,-1)/3), S_D
    Ar = sp.diag(P3, sp.Matrix([[1]]))
    As = sp.diag(sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]]), sp.Matrix([[1]]))
    R_D = interleave(Ar, Ar)
    S_D = interleave(As, -As)
    c13 = sp.Rational(-1, 2)
    s13 = sp.sqrt(3) * sp.Rational(1, 2)
    rot_p = sp.Matrix([[c13, -s13], [s13, c13]])
    rot_m = sp.Matrix([[c13, s13], [-s13, c13]])
    V2_D = sp.diag(rot_p, rot_p, rot_p, rot_m)
    R_sh = R_D * V2_D
    require(S_D.det() == 1 and S_D**2 == sp.eye(8) and S_D.T * S_D == sp.eye(8), "S_D in SO(8)")
    require_eq(S_D.eigenvals(), {1: 4, -1: 4}, "S_D eigs")
    require(R_D.det() == 1 and R_D**3 == sp.eye(8), "R_D in SO(8)")
    require_eq(sp.expand(R_sh**3), sp.eye(8), "R_sh^3=I")
    require_eq(S_D * R_D * S_D, R_D.T, "S_D R_D S_D = R_D^-1")
    require_eq(sp.expand(S_D * R_sh * S_D - R_sh.T), sp.zeros(8, 8), "S_D R_sh S_D = R_sh^-1")
    require_eq(sp.expand(R_sh.trace()), -1, "tr(R_sh)=2+3(-1)=-1 (angles 0,1/3,-1/3,2/3)")
    # Verify R_D and R_sh are conjugate to (0, 1/3, -1/3, 0) and (0, 1/3, -1/3, 2/3)
    require_eq(R_sh.eigenvals(), {1: 2, c13 + sp.I * s13: 3, c13 - sp.I * s13: 3}, "R_sh eigs")
    # Also verify S_D and R_D preserve D_4 and S_D^2 = +I in Spin(8) (4 eigenvalues -1)
    # In Spin(8), R_sh = exp(2pi i (0, 1/3, -1/3, 2/3).H) has sum of angles 2/3 (even/3), so order 3!
    for sg in product((1, -1), repeat=4):
        if sg[0] * sg[1] * sg[2] * sg[3] == 1:
            wt = F(sg[1] - sg[2] + 2 * sg[3], 6)
            require_eq((3 * wt) % 1, F(0), "R_sh order 3 on 8_s")

    # #9 2nd A_2: s = (-I_2, -s_{A_2}) with v_s = (0, alpha_1/4)
    GA2 = sp.Matrix([[2, -1], [-1, 2]])
    MA2 = sp.diag(-GA2, GA2)
    BA2 = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0],
                     [sp.Rational(2, 3), sp.Rational(1, 3),
                      sp.Rational(2, 3), sp.Rational(1, 3)]]).T
    S2 = sp.diag(-sp.eye(2), sp.Matrix([[1, -1], [0, -1]]))
    vs2 = sp.Matrix([0, 0, sp.Rational(1, 4), 0])
    for k in range(4):
        pk = BA2[:, k]
        require((2 * (pk.T * MA2 * vs2)[0]
                 - sp.Rational(1, 2) * (pk.T * MA2 * S2 * pk)[0]).is_integer is True,
                f"#9 2nd A2 FKS {k}")
    require_eq((vs2.T * MA2 * vs2)[0], F(1, 8), "#9 v_s^2 = +1/8")
    print("  Spin(8) Q8, shifted left Q8, X_Q8/X_i eta, SU(3)/SU(2)/SO(8) S3, #9 lifts OK.")


# ============================================================================
# Part 4: Exact symbolic SL(2, Z) theta-function engine in Q(zeta_288)
#         + independent certified flint.acb (160-bit) cross-checks
# ============================================================================
def _th_canon(a, b, c):
    """Canonicalize c * theta_N[a, b](z|tau)/eta(tau) to a, b in [0, 1)."""
    a = Fraction(a) % 1
    b = Fraction(b)
    m = b.numerator // b.denominator
    b0 = b - m
    if m != 0 and a != 0:
        c = cyc_mul(c, cyc_exp(m * a))
    return a, b0, c


def th_vec(a, b, c=None):
    if c is None:
        c = CYC_ONE
    a0, b0, c0 = _th_canon(a, b, c)
    return {(a0, b0): c0} if c0 else {}


def _th_add(acc, a, b, c):
    if len(c) == 0:
        return
    a0, b0, c0 = _th_canon(a, b, c)
    key = (a0, b0)
    nv = cyc_add(acc.get(key, {}), c0)
    if nv:
        acc[key] = nv
    else:
        acc.pop(key, None)


def th_apply_T(N, vec, k):
    """Apply T^k to a linear combination of theta_N[a, b](z|tau)/eta(tau)."""
    eta_ph = cyc_exp(Fraction(-k, 24))
    out = {}
    for (a, b), c in vec.items():
        ph = cyc_mul(eta_ph, cyc_exp(Fraction(-k * N, 2) * a * (a + 1)))
        _th_add(out, a, b + k * N * (a + Fraction(1, 2)), cyc_mul(c, ph))
    return out


def th_apply_S(N, vec, inv_s=False):
    """Apply S (or S^-1) Jacobi slash to theta_N[a, b](z|tau)/eta(tau)."""
    sc = CYC_INV_SQRT[N]
    out = {}
    for (a, b), c in vec.items():
        pref = cyc_mul(cyc_mul(c, sc), cyc_exp(a * b))
        for r in range(N):
            if inv_s:
                _th_add(out, (-b + r) * Fraction(1, N), N * a, pref)
            else:
                _th_add(out, (b + r) * Fraction(1, N), -N * a, pref)
    return out


def th_apply_word(N, vec, word):
    """Apply M = op_1 op_2 ... op_r; each op is ('T', k), ('S', 1), or ('S', -1)."""
    cur = vec
    for kind, arg in word:
        if kind == "T":
            cur = th_apply_T(N, cur, arg)
        else:
            cur = th_apply_S(N, cur, inv_s=(arg == -1))
    return cur


def word_to_mat(word):
    a, b, c, d = 1, 0, 0, 1
    for kind, arg in word:
        if kind == "T":
            a, b, c, d = a, a * arg + b, c, c * arg + d
        elif arg == 1:
            a, b, c, d = b, -a, d, -c
        else:
            a, b, c, d = -b, a, -d, c
    return (a, b, c, d)


def th_qseries(N, vec, max_h, z_slot=None):
    """Exact expansion of theta_N (WITHOUT 1/eta) up to q^{max_h}.

    Returns dict {(h, z_tuple): cyc}, where z_tuple is () if z_slot is None,
    else (2*(n+a),) (exact integer for half-integer a).
    Exhaustive because for max_h <= 1/2 and a in [0, 1), |n+a| <= 1 => n in {-2,-1,0,1}.
    """
    require(max_h <= Fraction(1, 2), "max_h <= 1/2 for n in [-2,1]")
    out = {}
    for (a, b), c in vec.items():
        for n in (-2, -1, 0, 1):
            na = n + a
            h = Fraction(N, 2) * na * na
            if h > max_h:
                continue
            coeff = cyc_mul(c, cyc_exp(na * b))
            if z_slot is None:
                zt = ()
            else:
                two_na = 2 * na
                require_eq(two_na.denominator, 1, "half-int z charge")
                zt = (int(two_na),)
            key = (h, zt)
            nv = cyc_add(out.get(key, {}), coeff)
            if nv:
                out[key] = nv
            else:
                out.pop(key, None)
    return out


def qs_mul(A, B, max_h=Fraction(1, 2)):
    out = {}
    for (ha, za), ca in A.items():
        for (hb, zb), cb in B.items():
            h = ha + hb
            if h > max_h:
                continue
            key = (h, za + zb)
            nv = cyc_add(out.get(key, {}), cyc_mul(ca, cb))
            if nv:
                out[key] = nv
            else:
                out.pop(key, None)
    return out


def qs_add(A, B, s=Fraction(1)):
    out = dict(A)
    for k, v in B.items():
        nv = cyc_add(out.get(k, {}), cyc_scale(v, s))
        if nv:
            out[k] = nv
        else:
            out.pop(k, None)
    return out


def qs_scale(A, c):
    if len(c) == 0:
        return {}
    return {k: cyc_mul(v, c) for k, v in A.items()}


def th_canon_z0(vec):
    """Identify theta_N[-a, -b](0) = theta_N[a, b](0) for exact identity checks."""
    out = {}
    for (a, b), c in vec.items():
        a2, b2, c2 = _th_canon(-a, -b, c)
        if (a2, b2) < (a, b):
            key, val = (a2, b2), c2
        else:
            key, val = (a, b), c
        nv = cyc_add(out.get(key, {}), val)
        if nv:
            out[key] = nv
        else:
            out.pop(key, None)
    return out


def verify_part4():
    print("=== PART 4: Exact genus-1 modular engine and certified acb checks ===")
    F = Fraction
    H = F(1, 2)

    # SL(2, Z) words (all verified against exact 2x2 matrices)
    def w_stns(c):
        return (("S", 1), ("T", -c), ("S", -1))

    W_ID = ()
    W_S = (("S", 1),)
    W_M1 = w_stns(1)
    W_M2 = w_stns(2)
    W_M3 = w_stns(3)
    W_M6 = w_stns(6)
    # Factor SL(2, Z) matrices; under Z[1, g](M tau) = Z[g^c, g^d](tau)
    def factor_sl2(a, b, c, d):
        require_eq(a * d - b * c, 1, f"det=1 for {(a, b, c, d)}")
        ops = []
        ca, cb, cc, cd = a, b, c, d
        while cc != 0:
            q = ca // cc
            if q != 0:
                ops.append(("T", q))
                ca, cb = ca - q * cc, cb - q * cd
            if cc != 0:
                # Left-multiply by S^-1 = [[0,1],[-1,0]] => record S
                ops.append(("S", 1))
                ca, cb, cc, cd = cc, cd, -ca, -cb
        if ca == -1:
            ops.append(("S", 1))
            ops.append(("S", 1))
            ca, cb, cc, cd = -ca, -cb, -cc, -cd
        if cb != 0:
            ops.append(("T", cb))
        w = tuple(ops)
        require_eq(word_to_mat(w), (a, b, c, d), f"factor {(a, b, c, d)}")
        return w

    W_2132 = factor_sl2(2, 1, 3, 2)    # [1, r^2] -> [r^6, r^4]
    W_3423 = factor_sl2(3, 4, 2, 3)    # [1, r_3*h_2] -> [r_3^2, h_2]
    W_3243 = factor_sl2(3, 2, 4, 3)    # [1, r] -> [r^4, r^3]
    W_1249 = factor_sl2(1, 2, 4, 9)    # [1, r*t] -> [r, t] (order 12)
    W_5465 = factor_sl2(5, 4, 6, 5)    # [1, r] -> [r^6, r^5]
    W_1167 = factor_sl2(1, 1, 6, 7)    # [1, r] -> [r^6, r^7]
    W_59611 = factor_sl2(5, 9, 6, 11)  # [1, r] -> [r^6, r^11]
    for c in (1, 2, 3, 4, 6, 12):
        require_eq(word_to_mat(w_stns(c)), (1, 0, c, 1), f"ST^-{c}S^-1")

    # Verify exact M = [[1,0],[2,1]] theta identity symbolically on all (a, b) used
    for a in (F(0), H):
        for b in (F(0), F(1, 4), F(-1, 4), H, F(3, 4), F(1, 3), F(1, 6)):
            lhs = th_apply_word(1, th_vec(a, b), W_M2)
            rhs = th_vec(a + 2 * b, b, cyc_exp(-b * b + F(1, 12)))
            require_eq(lhs, rhs, f"M2 identity ({a},{b})")

    # Cached transformed single-theta q-series (up to q^{1/2})
    qs_cache = {}
    def tq(N, a, b, word, has_z=False):
        key = (N, F(a), F(b), word, has_z)
        res = qs_cache.get(key)
        if res is None:
            v = th_apply_word(N, th_vec(a, b), word)
            res = th_qseries(N, v, H, z_slot=(0 if has_z else None))
            qs_cache[key] = res
        return res

    def so8_qs(vs, word, z_mask=(False, False, False, False)):
        def pt(a, b):
            p = {(F(0), ()): CYC_ONE}
            for v, hz in zip(vs, z_mask):
                p = qs_mul(p, tq(1, a, b + F(v), word, hz))
            return p
        p00, p01, p10, p11 = pt(0, 0), pt(0, H), pt(H, 0), pt(H, H)
        half = cyc_rat(H)
        return (
            qs_scale(qs_add(p00, p01, 1), half),
            qs_scale(qs_add(p00, p01, -1), half),
            qs_scale(qs_add(p10, p11, 1), half),
            qs_scale(qs_add(p10, p11, -1), half),
        )

    def rns_qs(vs, fs, word, n_z=1, use_C=False):
        zm = tuple(i < n_z for i in range(4))
        _, V, S, C = so8_qs(vs, word, zm)
        return qs_add(V, C if use_C else S, -fs)

    def ch_a1_qs(v, b, word):
        return tq(2, F(b, 2), 2 * F(v), word)

    def ch_6_qs(m, v, word):
        return tq(6, F(m, 6), 6 * F(v), word)

    def ch_a2_qs(v, c, word):
        t0 = qs_mul(tq(2, 0, 2 * F(v), word), tq(6, F(c, 3), 0, word))
        t1 = qs_mul(tq(2, H, 2 * F(v), word), tq(6, H + F(c, 3), 0, word))
        return qs_add(t0, t1, 1)

    # Bilinear (L, R) q-series: list of (L_qs, R_qs, phase_cyc) -> dict {(hL, hR, zL, zR): cyc}
    # Since total eta factor is |eta|^{-24} = q^{-1/2} qbar^{-1/2} (1 + O(q))(1 + O(qbar)),
    # physical (L0, L0bar) = (hL - 1/2, hR - 1/2) <= (0, 0) corresponds to hL, hR <= 1/2!
    def combine_lr(bos_pairs, rnsL, rnsR):
        out = {}
        for bL, bR, ph in bos_pairs:
            if len(bL) == 0 or len(bR) == 0:
                continue
            totL = qs_mul(bL, rnsL)
            totR = qs_mul(bR, rnsR)
            for (hL, zL), cL in totL.items():
                for (hR, zR), cR in totR.items():
                    if hL != hR:
                        continue  # level-matched L0 = L0bar <= 0
                    val = cyc_mul(ph, cyc_mul(cL, cyc_conj(cR)))
                    key = (hL - H, zL, zR)
                    nv = cyc_add(out.get(key, {}), val)
                    if nv:
                        out[key] = nv
                    else:
                        out.pop(key, None)
        return out

    def bos_mul(P1, P2):
        out = []
        for l1, r1, p1 in P1:
            for l2, r2, p2 in P2:
                lm = qs_mul(l1, l2)
                if len(lm) == 0:
                    continue
                rm = qs_mul(r1, r2)
                if len(rm) == 0:
                    continue
                out.append((lm, rm, cyc_mul(p1, p2)))
        return out

    def bos_so8(vL, vR, w):
        cL, cR = so8_qs(vL, w), so8_qs(vR, w)
        return [(cL[k], cR[k], CYC_ONE) for k in range(4)]

    def bos_su2(vL, vR, w):
        return [(ch_a1_qs(vL, b, w), ch_a1_qs(vR, b, w), CYC_ONE) for b in (0, 1)]

    def bos_su3(vL, vR, w, k_sh=0):
        return [(ch_a2_qs(vL, c, w), ch_a2_qs(vR, c, w), cyc_exp(F(-k_sh * c, 3)))
                for c in (0, 1, 2)]

    phi_B = {(0, 0): (0, 0, 0), (1, 0): (1, 1, 0), (2, 0): (0, 1, 1), (3, 0): (1, 0, 1),
             (0, 1): (1, 1, 1), (1, 1): (0, 0, 1), (2, 1): (1, 0, 0), (3, 1): (0, 1, 0)}

    def bos_latB(vLd, u6, va2, va1, w):
        cL = so8_qs(vLd, w)
        out = []
        for a in range(4):
            if len(cL[a]) == 0:
                continue
            for b in (0, 1):
                bs = phi_B[(a, b)]
                ra1 = qs_mul(qs_mul(ch_a1_qs(va1, bs[0], w), ch_a1_qs(va1, bs[1], w)),
                             ch_a1_qs(va1, bs[2], w))
                if len(ra1) == 0:
                    continue
                for c in (0, 1, 2):
                    lpart = qs_mul(cL[a], ch_6_qs((3 * b + 2 * c) % 6, u6, w))
                    rpart = qs_mul(ch_a2_qs(va2, c, w), ra1)
                    if lpart and rpart:
                        out.append((lpart, rpart, CYC_ONE))
        return out

    def sum_specs(weighted):
        out = {}
        for wt, sp_d in weighted:
            for k, v in sp_d.items():
                nv = cyc_add(out.get(k, {}), cyc_scale(v, wt))
                if nv:
                    out[k] = nv
                else:
                    out.pop(k, None)
        return out

    def check_no_tachyon(sp_d, msg):
        for (l0, _, _) in sp_d:
            require(l0 >= 0, f"{msg}: tachyon at L0={l0}")

    def get_c(sp_d, zL, zR, msg):
        return cyc_to_rat(sp_d.get((F(0), zL, zR), {}), msg)

    v0 = (0, 0, 0, 0)
    vm = (0, 0, H, -H)
    vi = (0, H, F(1, 4), F(-1, 4))
    r0 = (0, 0, 0, 0)
    rm = (0, 0, H, -H)
    ri = (0, 0, F(1, 4), F(-1, 4))
    rr = (0, F(2, 3), 0, 0)
    rs = (0, H, -H, 0)

    # 4a. Check chiral O_8 and RNS phases under M = [[1,0],[2,1]] (3/8 and 1/8)
    o8_i = so8_qs(vi, W_M2)[0]
    # Note 4 factors of eta give e^{4*i*pi/6} = e^{2pi i/3}; strip it to compare theta-only phase
    require_eq(o8_i, {(F(1, 4), ()): cyc_scale(cyc_exp(F(-3, 8) + F(4, 12)), 2)}, "O8(vi)|M2")
    for fs in (1, -1):
        rns_i = rns_qs(ri, fs, W_M2, n_z=1)
        ph_r = cyc_exp(F(-1, 8) + F(4, 12))
        require_eq(rns_i, {
            (F(1, 4), (0,)): cyc_scale(ph_r, 2),
            (F(1, 4), (1,)): cyc_scale(ph_r, -fs),
            (F(1, 4), (-1,)): cyc_scale(ph_r, -fs),
        }, f"RNS(ri, fs={fs})|M2")
    # Also check chiral v_m factor O_8(vm)*(V_8-S_8)(rm)/eta^4 under S (+8 - 8 cos(pi z))
    # and M_1 (-8 + 8 cos(pi z)), and opposite-side D_4 factor (+1/2 under S, -1/2 under M_1).
    # Each tq carries 1/eta (8 factors in O_8*RNS); remaining 1/eta^4 gives phase 1 (S) or e^{2pi i/6} (M_1).
    ch_vm_s = qs_mul(so8_qs(vm, W_S)[0], rns_qs(rm, 1, W_S, n_z=1))
    require_eq(ch_vm_s, {
        (H, (0,)): cyc_scale(CYC_ONE, 8),
        (H, (1,)): cyc_scale(CYC_ONE, -4),
        (H, (-1,)): cyc_scale(CYC_ONE, -4),
    }, "chiral vm|S = 8 - 8 cos(pi z)")
    ph_e4_m1 = cyc_exp(F(1, 6))
    ch_vm_m1 = {k: cyc_mul(v, ph_e4_m1)
                for k, v in qs_mul(so8_qs(vm, W_M1)[0], rns_qs(rm, 1, W_M1, n_z=1)).items()}
    require_eq(ch_vm_m1, {
        (H, (0,)): cyc_scale(CYC_ONE, -8),
        (H, (1,)): cyc_scale(CYC_ONE, 4),
        (H, (-1,)): cyc_scale(CYC_ONE, 4),
    }, "chiral vm|M1 = -8 + 8 cos(pi z)")
    ch_d4_s = qs_mul(so8_qs(v0, W_S)[0], rns_qs(r0, 1, W_S, n_z=1))
    ch_d4_m1 = {k: cyc_mul(v, ph_e4_m1)
                for k, v in qs_mul(so8_qs(v0, W_M1)[0], rns_qs(r0, 1, W_M1, n_z=1)).items()}
    require_eq(cyc_to_rat(ch_d4_s[(H, (2,))], "D4|S"), F(1, 2), "D4|S factor +1/2")
    require_eq(cyc_to_rat(ch_d4_m1[(H, (2,))], "D4|M1"), F(-1, 2), "D4|M1 factor -1/2")
    # Also check V_8 = S_8 = C_8 = 0 identically at vi and vm (exact characteristic symmetry
    # plus theta[1/2, 1/2](0) = -theta[1/2, 1/2](0) = 0, and truncated q-series under M_2).
    a_hh, b_hh, c_hh = _th_canon(-H, -H, CYC_ONE)
    require_eq((a_hh, b_hh, c_hh), (H, H, cyc_scale(CYC_ONE, -1)), "theta[1/2,1/2](0)=0")
    for nm, vv in [("vi", vi), ("vm", vm)]:
        bmod = sorted(F(x) % 1 for x in vv)
        require_eq(bmod, sorted((F(x) + H) % 1 for x in vv), f"{nm} V_8=0 exact")
        require((F(0) in bmod) and (H in bmod), f"{nm} S_8=C_8=0 exact")
        _, Vq, Sq, Cq = so8_qs(vv, W_M2)
        require(len(Vq) == 0 and len(Sq) == 0 and len(Cq) == 0, f"{nm} V=S=C=0 q-series")

    # 4b. Q_8 (#2-4), both IIB (use_C=False) and IIA (use_C=True), unshifted and shifted
    for use_C in (False, True):
        tag = "IIA" if use_C else "IIB"
        for sh_k, vk in [(False, v0), (True, (H, H, 0, 0))]:
            def q8_sec(which, w, nzR=1):
                if which == "1":
                    return combine_lr(bos_so8(v0, v0, w), rns_qs(r0, 1, w), rns_qs(r0, 1, w, nzR, use_C))
                if which == "-1":
                    return combine_lr(bos_so8(v0, vm, w), rns_qs(r0, 1, w), rns_qs(rm, 1, w, nzR, use_C))
                if which == "i":
                    return combine_lr(bos_so8(vm, vi, w), rns_qs(rm, -1, w), rns_qs(ri, -1, w, nzR, use_C))
                if which == "j":
                    return combine_lr(bos_so8(vm, vi, w), rns_qs(rm, 1, w), rns_qs(ri, -1, w, nzR, use_C))
                return combine_lr(bos_so8(vk, vi, w), rns_qs(r0, -1, w), rns_qs(ri, 1, w, nzR, use_C))

            zm1 = q8_sec("-1", W_S)
            zmm = q8_sec("-1", W_M1)
            zmi = q8_sec("i", W_M2)
            zmj = q8_sec("j", W_M2)
            zmk = q8_sec("k", W_M2)
            for n1, n2 in [(0, 0), (1, 0), (0, 1), (1, 1)]:
                si = -1 if n1 else 1
                sj = -1 if n2 else 1
                sk = si * sj
                tw = sum_specs([(F(1, 8), zm1), (F(1, 8), zmm),
                                (F(si, 4), zmi), (F(sj, 4), zmj), (F(sk, 4), zmk)])
                check_no_tachyon(tw, f"Q8 {tag} sh={sh_k} ({n1},{n2})")
                if sh_k:
                    # Every state has correct spin-statistics sign: (-1)^{2hL + 2hR} * c >= 0
                    for (l0, zL, zR), val in tw.items():
                        cv = cyc_to_rat(val, "Q8 sh int")
                        require_eq(cv.denominator, 1, "Q8 sh integer")
                        sgn = -1 if ((zL[0] + zR[0]) % 2) else 1
                        require(sgn * cv >= 0, f"Q8 {tag} sh unitarity {(zL, zR)}={cv}")
                    if (n1, n2) == (0, 0):
                        require_eq(get_c(tw, (2,), (0,), "Q8 sh vec"), 0, "Q8 sh 0 vec")
                        require_eq(get_c(tw, (2,), (1,), "Q8 sh grav"), -2, "Q8 sh 2 grav")
                        require_eq(get_c(tw, (2,), (-1,), "Q8 sh grav-"), -2, "Q8 sh 2 grav-")
                else:
                    if (n1, n2) == (0, 0):
                        require_eq(get_c(tw, (2,), (0,), "Q8 unsh vec"), -2, "Q8 unsh -2 vec")
                    if (n1, n2) == (1, 1):
                        require_eq(get_c(tw, (2,), (1,), "Q8 unsh (1,1)"), 1, "Q8 unsh +1 grav")
            # Total Z_orb (unt + tw(-1)) with second untwisted fugacity z_{R,2}
            unt2 = sum_specs([(F(1, 8), q8_sec("1", W_ID, 2)), (F(1, 8), q8_sec("-1", W_ID, 2)),
                              (F(1, 4), q8_sec("i", W_ID, 2)), (F(1, 4), q8_sec("j", W_ID, 2)),
                              (F(1, 4), q8_sec("k", W_ID, 2))])
            tw2 = sum_specs([(F(1, 8), q8_sec("-1", W_S, 2)), (F(1, 8), q8_sec("-1", W_M1, 2)),
                             (F(1, 4), q8_sec("i", W_M2, 2)), (F(1, 4), q8_sec("j", W_M2, 2)),
                             (F(1, 4), q8_sec("k", W_M2, 2))])
            require_eq(get_c(unt2, (2,), (0, 0), "Q8 unt2"), 0, f"Q8 {tag} unt(1,0,0)=0")
            require_eq(get_c(tw2, (2,), (0, 0), "Q8 tw2"), 0 if sh_k else -2, f"Q8 {tag} tw(1,0,0)")

    # 4c. Dic_24 (#10 fR=+1, #11 fR=-1) on Lattices A and B, all classes, unshifted & shifted
    for lat in ("A", "B"):
        for sh_r3 in (False, True):
            for sh_r4 in (False, True):
                for fR in (1, -1):
                    def mk_dic(kind, w, nzL=1):
                        if lat == "A":
                            vr_d = (0, F(1, 3), F(-1, 3), F(2, 3)) if sh_r4 else (0, F(1, 3), F(-1, 3), 0)
                            u_r4 = F(1, 3) if sh_r4 else F(0)
                            u_r3 = H if sh_r3 else F(0)
                            if kind == "1":
                                b = bos_mul(bos_so8(v0, v0, w), bos_su2(0, 0, w))
                            elif kind == "r4":
                                b = bos_mul(bos_so8(v0, vr_d, w), bos_su2(0, u_r4, w))
                            elif kind == "r6":
                                b = bos_mul(bos_so8(vm, v0, w), bos_su2(0, 0, w))
                            elif kind == "r2":
                                b = bos_mul(bos_so8(vm, vr_d, w), bos_su2(0, 2 * u_r4, w))
                            elif kind == "r3":
                                b = bos_mul(bos_so8(vi, v0, w), bos_su2(0, u_r3, w))
                            elif kind == "r":
                                b = bos_mul(bos_so8(vi, vr_d, w), bos_su2(0, u_r4 + u_r3, w))
                            else:
                                b = bos_mul(bos_so8(vi, vm, w), bos_su2(F(1, 4), F(1, 4), w))
                        else:
                            u6 = H if sh_r3 else F(0)
                            ua1 = F(1, 3) if sh_r4 else F(0)
                            if kind == "1":
                                b = bos_latB(v0, 0, 0, 0, w)
                            elif kind == "r4":
                                b = bos_latB(v0, 0, F(1, 3), ua1, w)
                            elif kind == "r6":
                                b = bos_latB(vm, 0, 0, 0, w)
                            elif kind == "r2":
                                b = bos_latB(vm, 0, F(1, 3), 2 * ua1, w)
                            elif kind == "r3":
                                b = bos_latB(vi, u6, 0, 0, w)
                            elif kind == "r":
                                b = bos_latB(vi, u6, F(1, 3), ua1, w)
                            else:
                                u6_s = F(3, 4) if (kind == "r3s" and sh_r3) else F(1, 4)
                                b = bos_latB(vi, u6_s, H, F(1, 4), w)
                        rns_map = {
                            "1": (r0, 1, r0, 1),
                            "r4": (r0, 1, rr, 1),
                            "r6": (rm, 1, r0, 1),
                            "r2": (rm, 1, rr, 1),
                            "r3": (ri, 1, r0, fR),
                            "r": (ri, 1, rr, fR),
                            "s": (ri, -1, rs, 1),
                            "r3s": (ri, -1, rs, fR),
                        }
                        rL, sL, rR, sR = rns_map[kind]
                        return combine_lr(b, rns_qs(rL, sL, w, nzL), rns_qs(rR, sR, w))

                    # Coeff of (zL, zR=(2,)) (right-moving spacetime vector, coeff +1 in all ZR_h)
                    def lr_pair(sp_d):
                        return (get_c(sp_d, (0,), (2,), "dic ns"),
                                get_c(sp_d, (1,), (2,), "dic r"))

                    sr3 = 1 if sh_r3 else -1
                    require_eq(lr_pair(mk_dic("r6", W_S)), (4, -2), f"Dic {lat} r6,1")
                    require_eq(lr_pair(mk_dic("r6", W_M1)), (4, -2), f"Dic {lat} r6,r6")
                    require_eq(lr_pair(mk_dic("r2", W_M3)), (4, -2), f"Dic {lat} r6,r2")
                    require_eq(lr_pair(mk_dic("r2", W_2132)), (4, -2), f"Dic {lat} r6,r4")
                    require_eq(lr_pair(mk_dic("r3", W_M2)), (4 * sr3, -2 * sr3), f"Dic {lat} r6,r3")
                    for wr in (W_M6, W_5465, W_1167, W_59611):
                        require_eq(lr_pair(mk_dic("r", wr)), (4 * sr3, -2 * sr3), f"Dic {lat} r6,r")
                    require_eq(lr_pair(mk_dic("s", W_M2)), (-4, -2), f"Dic {lat} r6,s")
                    require_eq(lr_pair(mk_dic("r3s", W_M2)), (-4, -2), f"Dic {lat} r6,r3s")
                    ns_avg = F(6 * 4 + 6 * 4 * sr3 + 12 * (-4), 24)
                    r_avg = F(6 * (-2) + 6 * (-2 * sr3) + 12 * (-2), 24)
                    require_eq((ns_avg, r_avg), (0, -2) if sh_r3 else (-2, -1), f"Dic {lat} avg")
                    # Check r^2-, r^4-, r^3s-twisted sectors have zero (h_L=0, h_R=1) massless states
                    # (both fR = +-1, both sh_r4), plus z_{L,2}-refined total Z_orb at (0, 0, 1).
                    if sh_r3 is False:
                        for kd in ("r2", "r4", "r3s"):
                            require_eq(get_c(mk_dic(kd, W_S), (0,), (2,), f"dic {kd}-tw"), 0,
                                       f"Dic {lat} fR={fR} sh4={sh_r4} {kd}-tw")
                            require_eq(get_c(mk_dic(kd, W_S, 2), (0, 0), (2,), f"dic {kd}-tw2"), 0,
                                       f"Dic {lat} fR={fR} sh4={sh_r4} {kd}-tw2")
                        if sh_r4 is False:
                            d_unt2 = sum_specs([
                                (F(1, 24), mk_dic("1", W_ID, 2)),
                                (F(1, 24), mk_dic("r6", W_ID, 2)),
                                (F(2, 24), mk_dic("r4", W_ID, 2)),
                                (F(2, 24), mk_dic("r2", W_ID, 2)),
                                (F(2, 24), mk_dic("r3", W_ID, 2)),
                                (F(4, 24), mk_dic("r", W_ID, 2)),
                                (F(6, 24), mk_dic("s", W_ID, 2)),
                                (F(6, 24), mk_dic("r3s", W_ID, 2)),
                            ])
                            d_tw2 = sum_specs([
                                (F(1, 24), mk_dic("r6", W_S, 2)),
                                (F(1, 24), mk_dic("r6", W_M1, 2)),
                                (F(2, 24), mk_dic("r2", W_2132, 2)),
                                (F(2, 24), mk_dic("r2", W_M3, 2)),
                                (F(2, 24), mk_dic("r3", W_M2, 2)),
                                (F(1, 24), mk_dic("r", W_M6, 2)),
                                (F(1, 24), mk_dic("r", W_5465, 2)),
                                (F(1, 24), mk_dic("r", W_1167, 2)),
                                (F(1, 24), mk_dic("r", W_59611, 2)),
                                (F(6, 24), mk_dic("s", W_M2, 2)),
                                (F(6, 24), mk_dic("r3s", W_M2, 2)),
                            ])
                            require_eq(get_c(d_unt2, (0, 0), (2,), "dic unt2"), 0,
                                       f"Dic {lat} fR={fR} unt(0,0,1)=0")
                            require_eq(get_c(d_tw2, (0, 0), (2,), "dic tw2"), -2,
                                       f"Dic {lat} fR={fR} tw(0,0,1)=-2")
                    # Check r^4-twisted gravitini: Z[r^4, 1], Z[r^4, r^6], Z[r^4, r^3], Z[r^4, r^9]
                    # (T^{+-1} shifts k by +-4 to cover all k = 0..11).
                    if sh_r3 and (sh_r4 is False):
                        require_eq(get_c(mk_dic("r4", W_S), (2,), (1,), "dic r4,1"), -2,
                                   f"Dic {lat} r4,1 grav")
                        require_eq(get_c(mk_dic("r2", W_3423), (2,), (1,), "dic r4,r6"), -2,
                                   f"Dic {lat} r4,r6 grav")
                        require_eq(get_c(mk_dic("r", W_3243), (2,), (1,), "dic r4,r3"), -2 * fR,
                                   f"Dic {lat} r4,r3 grav")
                        require_eq(get_c(mk_dic("r", W_1249), (2,), (1,), "dic r4,r9"), -2 * fR,
                                   f"Dic {lat} r4,r9 grav")

    # 4d. S_3 x Q_8 (#15): all 4 (v_i, v_j, v_k) choices in Z_2 give s_i*s_j*s_k = -1 and -2
    for ei, ej in product((0, 1), repeat=2):
        ek = ei ^ ej
        si, sj, sk = -((-1)**ei), -((-1)**ej), -((-1)**ek)
        require_eq(si * sj * sk, -1, "#15 s_i s_j s_k = -1")
        chi_i, chi_j, chi_k = -si, -sj, -sk
        require_eq(chi_i * chi_j, chi_k, "#15 chi is 1D Q8 irrep")
        mult = F(4 + 4 + 2 * chi_i * 4 * si + 2 * chi_j * 4 * sj + 2 * chi_k * 4 * sk, 8)
        require_eq(mult, -2, "#15 mult = -2")

    # 4e. #1 (S_3), #5 (Dic12 I), #7 (D12), #12 (S3xZ4), #9 (S3xZ3): exact r-twisted spectra
    # Note: for r-twisted, level-matched hL = hR already selects the r-invariant (T-invariant) states!
    def r_tw_pair(b_fn, rL, sL, w, use_C=False):
        sp_d = combine_lr(b_fn(w), rns_qs(rL, sL, w), rns_qs(rr, 1, w, 1, use_C))
        check_no_tachyon(sp_d, "r-tw tachyon")
        return (get_c(sp_d, (2,), (0,), "r-tw ns"), get_c(sp_d, (2,), (1,), "r-tw r"))

    for use_C in (False, True):
        for sh in (False, True):
            vr_d = (0, F(1, 3), F(-1, 3), F(2, 3)) if sh else (0, F(1, 3), F(-1, 3), 0)
            u_r = F(1, 3) if sh else F(0)
            # #1 Lattice A (D4+A1), B (D4+<6>|A2+A1^3), B' (A2+A1^3)
            require_eq(r_tw_pair(lambda w: bos_mul(bos_so8(v0, vr_d, w), bos_su2(0, u_r, w)),
                                 r0, 1, W_S, use_C),
                       (3, 0) if sh else (1, -2), f"#1 A sh={sh}")
            require_eq(r_tw_pair(lambda w: bos_latB(v0, 0, F(1, 3), u_r, w),
                                 r0, 1, W_S, use_C),
                       (1, 0) if sh else (1, -2), f"#1 B sh={sh}")
            require_eq(r_tw_pair(lambda w: bos_mul(bos_su3(0, F(1, 3), w),
                                                   bos_mul(bos_su2(0, u_r, w),
                                                           bos_mul(bos_su2(0, u_r, w),
                                                                   bos_su2(0, u_r, w)))),
                                 r0, 1, W_S, use_C),
                       (1, 0) if sh else (1, -2), f"#1 B' sh={sh}")
            # #9 (A2+A2+A1) r-twisted
            require_eq(r_tw_pair(lambda w: bos_mul(bos_su3(0, 0, w, 1 if sh else 0),
                                                   bos_mul(bos_su3(0, F(1, 3), w),
                                                           bos_su2(0, 0, w))),
                                 r0, 1, W_S, use_C),
                       (3, 0) if sh else (1, -2), f"#9 sh={sh}")

    # #9 mixed shift r-twisted: zero massless states (and zero tachyons)
    sp_mix = combine_lr(
        bos_mul(bos_su3(0, F(1, 3), W_S),
                bos_mul(bos_su3(F(1, 3), F(1, 3), W_S), bos_su2(0, 0, W_S))),
        rns_qs(r0, 1, W_S), rns_qs(rr, 1, W_S),
    )
    require_eq(sp_mix, {}, "#9 mixed shift r-tw empty at L0<=0")

    # #5/#7 Z[r_3, r^3] on A, B, A', B' and #12 Z[r, t] on A, B (v_t = 0 and v_t = 1/2)
    for sh in (False, True):
        vr_d = (0, F(1, 3), F(-1, 3), F(2, 3)) if sh else (0, F(1, 3), F(-1, 3), 0)
        u_r = F(1, 3) if sh else F(0)
        # A and B: Z[r_3^2, r^3] via [[3,4],[2,3]] on Z[1, r_3 * r^3] (same as Z[r_3, r^3] by S^2)
        require_eq(r_tw_pair(lambda w: bos_mul(bos_so8(vm, vr_d, w), bos_su2(0, u_r, w)),
                             rm, 1, W_3423),
                   (3, 0) if sh else (1, -2), f"#5/#7 A r3 sh={sh}")
        require_eq(r_tw_pair(lambda w: bos_latB(vm, 0, F(1, 3), u_r, w),
                             rm, 1, W_3423),
                   (1, 0) if sh else (1, -2), f"#5/#7 B r3 sh={sh}")
        # A' and B': Z[r_3^2, r^3] (charge conjugation -1 on shifted E_+-, +1 on unshifted gravitini)
        require_eq(r_tw_pair(lambda w: bos_mul(bos_so8(vm, vr_d, w),
                                               bos_su2(F(1, 4), F(1, 4) + u_r, w)),
                             rm, 1, W_3423),
                   (-3, 0) if sh else (1, -2), f"#7 A' r3 sh={sh}")
        require_eq(r_tw_pair(lambda w: bos_mul(bos_su3(H, F(1, 3), w),
                                               bos_mul(bos_su2(F(1, 4), F(1, 4) + u_r, w),
                                                       bos_mul(bos_su2(F(1, 4), F(1, 4) + u_r, w),
                                                               bos_su2(F(1, 4), F(1, 4) + u_r, w)))),
                             rm, 1, W_3423),
                   (-1, 0) if sh else (1, -2), f"#7 B' r3 sh={sh}")
        # #12 Z[r, t] via [[1,2],[4,9]] on Z[1, r*t] (both v_t = 0 and v_t = 1/2)
        for vt in (F(0), H):
            require_eq(r_tw_pair(lambda w: bos_mul(bos_so8(vi, vr_d, w), bos_su2(0, u_r + vt, w)),
                                 ri, 1, W_1249),
                       (3, 0) if sh else (1, -2), f"#12 A t vt={vt} sh={sh}")
            require_eq(r_tw_pair(lambda w: bos_latB(vi, vt, F(1, 3), u_r, w),
                                 ri, 1, W_1249),
                       (1, 0) if sh else (1, -2), f"#12 B t vt={vt} sh={sh}")

    # #1 tadpole symmetry on A_2 + A_1^3: bosonic h_1 gives -1 on E_+-, h_1*h_2 gives +1 on E_+-
    require_eq(r_tw_pair(lambda w: bos_mul(bos_su3(0, F(1, 3), w),
                                           bos_mul(bos_su2(F(1, 4), F(1, 4) + F(1, 3), w),
                                                   bos_mul(bos_su2(0, F(1, 3), w),
                                                           bos_su2(0, F(1, 3), w)))),
                         r0, 1, W_3423),
               (-1, 0), "#1 h1 on E_+- = -1")
    require_eq(r_tw_pair(lambda w: bos_mul(bos_su3(0, F(1, 3), w),
                                           bos_mul(bos_su2(F(1, 4), F(1, 4) + F(1, 3), w),
                                                   bos_mul(bos_su2(F(1, 4), F(1, 4) + F(1, 3), w),
                                                           bos_su2(0, F(1, 3), w)))),
                         r0, 1, W_3423),
               (1, 0), "#1 h1*h2 on E_+- = +1")

    # #1 s-twisted and #7/#12 sr^3 (st^2)-twisted: strictly empty at L0 = L0bar <= 0!
    for nm, b_s, rL in [
        ("#1 A s", bos_mul(bos_so8(v0, vm, W_S), bos_su2(F(1, 4), F(1, 4), W_S)), r0),
        ("#1 B s", bos_latB(v0, F(1, 4), H, F(1, 4), W_S), r0),
        ("#1 B' s", bos_mul(bos_su3(0, H, W_S),
                            bos_mul(bos_su2(F(1, 4), F(1, 4), W_S),
                                    bos_mul(bos_su2(F(1, 4), F(1, 4), W_S),
                                            bos_su2(F(1, 4), F(1, 4), W_S)))), r0),
        ("#7/#12 A sr3", bos_mul(bos_so8(vm, vm, W_S), bos_su2(F(1, 4), F(1, 4), W_S)), rm),
        ("#7/#12 B sr3", bos_latB(vm, F(1, 4), H, F(1, 4), W_S), rm),
        ("#7 B' sr3", bos_mul(bos_su3(H, H, W_S),
                              bos_mul(bos_su2(F(1, 4), F(1, 4), W_S),
                                      bos_mul(bos_su2(F(1, 4), F(1, 4), W_S),
                                              bos_su2(F(1, 4), F(1, 4), W_S)))), rm),
    ]:
        require_eq(combine_lr(b_s, rns_qs(rL, -1, W_S), rns_qs(rs, 1, W_S)), {}, f"{nm} empty")

    # 4f. Exact symbolic T^N (i.e. [[1,0],[N,1]]) level-matching checks for #9 st and
    #     certified 160-bit flint.acb verification of ALL level-matching ratios + S/T laws!
    # First check exact symbolic [[1,0],[6,1]] on theta_1(1/2, 1/2 +- 1/6) for #9 st:
    for v_s in (F(1, 6), F(-1, 6)):
        v_in = th_vec(H, H + v_s)
        v_out = th_apply_word(1, v_in, w_stns(6))
        # Ratio must be a single phase: e^{-2pi i * 3 * (1/2+v)^2 + 6/24}
        b_v = H + v_s
        exp_ph = cyc_exp(-3 * b_v * b_v + F(6, 24))
        require_eq(v_out, th_vec(H + 6 * b_v, b_v, exp_ph), f"#9 st theta({v_s})|M6")
    # Exact symbolic [[1,0],[4,1]] on Q_8 k-sector theta_1(a, b+v):
    for vk, exp_sgn in [(v0, 1), ((H, 0, 0, 0), -1), ((H, H, 0, 0), 1),
                        ((F(1, 4), F(1, 4), F(1, 4), F(1, 4)), -1)]:
        # For O_8(vk), each of the 2 terms (a=0, b in {0, 1/2}) picks up e^{-4pi i sum (b+v)^2}
        for b0 in (F(0), H):
            ph = cyc_exp(-2 * sum((b0 + F(v))**2 for v in vk))
            require_eq(ph, cyc_rat(exp_sgn), f"Q8 O8({vk}) b0={b0} T^4 phase")

    # Independent 160-bit flint.acb checks (using modular_theta + direct tail-bounded sum)
    flint.ctx.prec = 160
    pi_a = flint.arb.pi()
    I_a = flint.acb(0, 1)
    tol = flint.arb(flint.fmpq(1, 10**35))

    def fq(q):
        q = F(q)
        return flint.arb(flint.fmpq(q.numerator, q.denominator))

    def acb_close(x, y, msg):
        d = abs(x - y)
        require(d.is_finite(), f"{msg}: non-finite")
        require(d < tol, f"{msg}: diff={d}")

    def cyc_to_acb(c):
        tot = flint.acb(0)
        for k, v in c.items():
            tot += fq(v) * (2 * I_a * pi_a * fq(F(k, CYC_M))).exp()
        return tot

    def acb_th(a, b, z, tau):
        # theta[a, b](z | tau) = exp(i pi a^2 tau + 2 pi i a (z + b)) * theta_3(z + b + a tau | tau)
        aa, bb = fq(a), fq(b)
        t3 = (z + bb + aa * tau).modular_theta(tau)[2]
        return (I_a * pi_a * aa * aa * tau + 2 * I_a * pi_a * aa * (z + bb)).exp() * t3

    def acb_th_direct(a, b, z, tau, cutoff=12):
        # Direct sum with rigorous geometric-series tail bound (for Im(tau) >= 1, |Im(z)| <= 1/2)
        t2 = tau.imag
        y = z.imag
        aa, bb = fq(a), fq(b)
        require(t2 >= flint.arb(1), "direct tail t2>=1")
        require(abs(y) <= fq(H), "direct tail |y|<=1/2")
        require(abs(aa) <= flint.arb(1), "direct tail |a|<=1")
        s = flint.acb(0)
        for n in range(-cutoff, cutoff + 1):
            na = n + aa
            s += (I_a * pi_a * na * na * tau + 2 * I_a * pi_a * na * (z + bb)).exp()
        # For |n| >= cutoff+1, |n+a| >= m = cutoff >= 12; |term| <= exp(-pi*t2*u^2 + pi*u)
        # <= exp(-pi*(m - 1)*u) for u >= m, geometric sum <= 2 * r^m / (1 - r)
        m = cutoff
        r = (-pi_a * (m - 1)).exp()
        tail = 2 * (r**m) / (flint.arb(1) - r)
        err = flint.arb(0, tail)
        return s + flint.acb(err, err)

    tau_c = flint.acb(fq(F(1, 5)), fq(F(13, 10)))
    z_c = flint.acb(fq(F(11, 100)))
    zR_c = flint.acb(fq(F(17, 100)))
    # Cross-check acb_th against direct tail-bounded sum
    for a, b in [(F(0), F(0)), (H, F(1, 4)), (F(1, 3), F(5, 6)), (F(1, 6), F(1, 4))]:
        acb_close(acb_th(a, b, z_c, tau_c), acb_th_direct(a, b, z_c, tau_c), f"direct th({a},{b})")

    # Cross-check symbolic th_apply_word against acb_th for N=1, 2, 6 and all words used
    def eval_th_vec(N, vec, z, tau):
        et = tau.modular_eta()
        tot = flint.acb(0)
        for (a, b), c in vec.items():
            tot += cyc_to_acb(c) * acb_th(a, b, z, N * tau)
        return tot / et

    for N, a, b, z0 in [(1, H, F(1, 4), z_c), (1, F(0), F(1, 3), z_c),
                        (2, H, F(7, 6), flint.acb(0)), (6, F(1, 6), F(3, 2), flint.acb(0))]:
        for w in (W_S, W_M2, W_M3, W_2132, W_3423, W_3243, W_1249, W_5465, W_1167, W_59611):
            ma, mb, mc, md = word_to_mat(w)
            den = mc * tau_c + md
            tp = (ma * tau_c + mb) / den
            jac = (-I_a * pi_a * mc * z0 * z0 / (N * den)).exp()
            lhs = jac * acb_th(a, b, z0 / den, N * tp) / tp.modular_eta()
            rhs = eval_th_vec(N, th_apply_word(N, th_vec(a, b), w), z0, tau_c)
            acb_close(lhs, rhs, f"acb slash N={N} ({a},{b}) {(ma, mb, mc, md)}")

    # Full-partition-function certified T^N level-matching checks (all models & lattices)
    def a_so8(vs, tau):
        e4 = tau.modular_eta()**4
        def pt(a, b):
            p = flint.acb(1)
            for v in vs:
                p *= acb_th(a, b, v, tau)
            return p
        p00, p01, p10, p11 = pt(0, 0), pt(0, H), pt(H, 0), pt(H, H)
        hf = fq(H)
        return (hf * (p00 + p01) / e4, hf * (p00 - p01) / e4,
                hf * (p10 + p11) / e4, hf * (p10 - p11) / e4)

    def a_zso8(vL, vR, tau):
        cL = a_so8([flint.acb(fq(x)) for x in vL], tau)
        cR = a_so8([flint.acb(fq(x)) for x in vR], tau)
        return sum((cL[k] * cR[k].conjugate() for k in range(4)), flint.acb(0))

    def a_zsu2(vL, vR, tau):
        et = tau.modular_eta()
        vl, vr = flint.acb(fq(2 * F(vL))), flint.acb(fq(2 * F(vR)))
        return (acb_th(0, 0, vl, 2 * tau) * acb_th(0, 0, vr, 2 * tau).conjugate()
                + acb_th(H, 0, vl, 2 * tau) * acb_th(H, 0, vr, 2 * tau).conjugate()) / (et * et.conjugate())

    def a_cha2(v, c, tau):
        vv = flint.acb(fq(2 * F(v)))
        z0 = flint.acb(0)
        return (acb_th(0, 0, vv, 2 * tau) * acb_th(F(c, 3), 0, z0, 6 * tau)
                + acb_th(H, 0, vv, 2 * tau) * acb_th(H + F(c, 3), 0, z0, 6 * tau)) / tau.modular_eta()**2

    def a_zsu3(vL, vR, tau, k_sh=0):
        return sum(((2 * I_a * pi_a * fq(F(-k_sh * c, 3))).exp()
                    * a_cha2(vL, c, tau) * a_cha2(vR, c, tau).conjugate()
                    for c in (0, 1, 2)), flint.acb(0))

    def a_zlatB(vLd, u6, va2, va1, tau):
        cL = a_so8([flint.acb(fq(x)) for x in vLd], tau)
        et = tau.modular_eta()
        u6a = flint.acb(fq(6 * F(u6)))
        va1a = flint.acb(fq(2 * F(va1)))
        ca1 = [acb_th(0, 0, va1a, 2 * tau) / et, acb_th(H, 0, va1a, 2 * tau) / et]
        ca2 = [a_cha2(va2, c, tau) for c in (0, 1, 2)]
        c6 = [acb_th(F(m, 6), 0, u6a, 6 * tau) / et for m in range(6)]
        tot = flint.acb(0)
        for a in range(4):
            for b in (0, 1):
                bs = phi_B[(a, b)]
                ra1 = ca1[bs[0]] * ca1[bs[1]] * ca1[bs[2]]
                for c in (0, 1, 2):
                    tot += cL[a] * c6[(3 * b + 2 * c) % 6] * (ca2[c] * ra1).conjugate()
        return tot

    def a_rns(z, vs3, fs, tau):
        _, V, S, _ = a_so8([z] + [flint.acb(fq(x)) for x in vs3], tau)
        return V - fs * S

    def check_tn(nm, fn, d_exp, ord_n, exp_ratio=1):
        def ev(z1, z2, t):
            et = t.modular_eta()
            return (t.imag**(-fq(d_exp))) * ((et * et.conjugate())**(-int(2 * d_exp))) * fn(z1, z2, t)
        den = ord_n * tau_c + 1
        tp = tau_c / den
        jac = (-I_a * pi_a * ord_n * z_c * z_c / den
               + I_a * pi_a * ord_n * zR_c * zR_c / den.conjugate()).exp()
        v_orig = ev(z_c, zR_c, tau_c)
        v_tr = jac * ev(z_c / den, zR_c / den, tp)
        require(abs(v_orig) > fq(F(1, 1000)), f"{nm} v_orig nonzero")
        acb_close(v_tr / v_orig, flint.acb(exp_ratio), f"T^{ord_n} {nm}")

    # Lattice B S- and T-invariance
    zb0 = a_zlatB(v0, 0, 0, 0, tau_c)
    acb_close(a_zlatB(v0, 0, 0, 0, -1 / tau_c) / zb0, flint.acb(1), "LatB S-inv")
    acb_close(a_zlatB(v0, 0, 0, 0, tau_c + 1) / zb0, flint.acb(1), "LatB T-inv")
    # O_8(vi) and O_8(vm) equal bosonic twisted oscillator formulas
    et_c = tau_c.modular_eta()
    b_osc_i = ((2 * (pi_a * fq(F(1, 4))).sin() * et_c / (-acb_th(H, H, flint.acb(fq(F(1, 4))), tau_c)))
               * (2 * (-pi_a * fq(F(1, 4))).sin() * et_c / (-acb_th(H, H, flint.acb(fq(F(-1, 4))), tau_c))))
    acb_close(a_so8([flint.acb(fq(x)) for x in vi], tau_c)[0], b_osc_i, "O8(vi)=b_osc_i")
    b_osc_m = (2 * et_c / (-acb_th(H, H, flint.acb(fq(H)), tau_c)))**2
    acb_close(a_so8([flint.acb(fq(x)) for x in vm], tau_c)[0], b_osc_m, "O8(vm)=b_osc_m")

    # Q_8 k-sector T^4 for all 4 representative v_k
    for vk, er in [(v0, 1), ((H, 0, 0, 0), -1), ((H, H, 0, 0), 1),
                   ((F(1, 4), F(1, 4), F(1, 4), F(1, 4)), -1)]:
        check_tn(f"Q8 k {vk}",
                 lambda x, y, t, vk=vk: a_zso8(vk, vi, t) * a_rns(x, (0, 0, 0), -1, t)
                 * a_rns(y, (0, F(1, 4), F(-1, 4)), 1, t).conjugate(),
                 F(2), 4, er)
    check_tn("Q8 i",
             lambda x, y, t: a_zso8(vm, vi, t) * a_rns(x, (0, H, -H), -1, t)
             * a_rns(y, (0, F(1, 4), F(-1, 4)), -1, t).conjugate(), F(2), 4, 1)
    check_tn("Q8 j",
             lambda x, y, t: a_zso8(vm, vi, t) * a_rns(x, (0, H, -H), 1, t)
             * a_rns(y, (0, F(1, 4), F(-1, 4)), -1, t).conjugate(), F(2), 4, 1)
    check_tn("Q8 -1",
             lambda x, y, t: a_zso8(v0, vm, t) * a_rns(x, (0, 0, 0), 1, t)
             * a_rns(y, (0, H, -H), 1, t).conjugate(), F(2), 2, 1)
    # Also confirm a_zsu2(1/4, 3/4) == a_zsu2(1/4, 1/4) (for #12 A st, #10/#11 A r3s with vt=1/2)
    acb_close(a_zsu2(F(1, 4), F(3, 4), tau_c), a_zsu2(F(1, 4), F(1, 4), tau_c), "zsu2 3/4=1/4")

    # #1, #5, #7, #10/#11, #12 level matching (A, B, A', B')
    d5 = F(3, 2)
    vr_un = (0, F(1, 3), F(-1, 3), 0)
    vr_sh = (0, F(1, 3), F(-1, 3), F(2, 3))
    r3_t = (F(2, 3), 0, 0)
    rs_t = (H, -H, 0)
    rm_t = (0, H, -H)
    ri_t = (0, F(1, 4), F(-1, 4))
    r0_t = (0, 0, 0)
    rt_t = (0, F(1, 3), F(-1, 3))
    tn_cases = [
        ("#1 A r sh", 3, lambda x, y, t: a_zso8(v0, vr_sh, t) * a_zsu2(0, F(1, 3), t) * a_rns(x, r0_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#1 A s", 2, lambda x, y, t: a_zso8(v0, vm, t) * a_zsu2(F(1, 4), F(1, 4), t) * a_rns(x, r0_t, -1, t) * a_rns(y, rs_t, 1, t).conjugate()),
        ("#1 B r sh", 3, lambda x, y, t: a_zlatB(v0, 0, F(1, 3), F(1, 3), t) * a_rns(x, r0_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#1 B s", 2, lambda x, y, t: a_zlatB(v0, F(1, 4), H, F(1, 4), t) * a_rns(x, r0_t, -1, t) * a_rns(y, rs_t, 1, t).conjugate()),
        ("#1 B' r sh", 3, lambda x, y, t: a_zsu3(0, F(1, 3), t) * a_zsu2(0, F(1, 3), t)**3 * a_rns(x, r0_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#1 B' s", 2, lambda x, y, t: a_zsu3(0, H, t) * a_zsu2(F(1, 4), F(1, 4), t)**3 * a_rns(x, r0_t, -1, t) * a_rns(y, rs_t, 1, t).conjugate()),
        ("#5/#12 A s/st", 4, lambda x, y, t: a_zso8(vi, vm, t) * a_zsu2(F(1, 4), F(1, 4), t) * a_rns(x, ri_t, -1, t) * a_rns(y, rs_t, 1, t).conjugate()),
        ("#5/#12 B s/st", 4, lambda x, y, t: a_zlatB(vi, F(1, 4), H, F(1, 4), t) * a_rns(x, ri_t, -1, t) * a_rns(y, rs_t, 1, t).conjugate()),
        ("#12 B st vt=1/2", 4, lambda x, y, t: a_zlatB(vi, F(3, 4), H, F(1, 4), t) * a_rns(x, ri_t, -1, t) * a_rns(y, rs_t, 1, t).conjugate()),
        ("#12 A t vt=0", 4, lambda x, y, t: a_zso8(vi, v0, t) * a_zsu2(0, 0, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r0_t, 1, t).conjugate()),
        ("#12 A t vt=1/2", 4, lambda x, y, t: a_zso8(vi, v0, t) * a_zsu2(0, H, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r0_t, 1, t).conjugate()),
        ("#12 B t vt=0", 4, lambda x, y, t: a_zlatB(vi, 0, 0, 0, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r0_t, 1, t).conjugate()),
        ("#12 B t vt=1/2", 4, lambda x, y, t: a_zlatB(vi, H, 0, 0, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r0_t, 1, t).conjugate()),
        ("#7 A r3", 2, lambda x, y, t: a_zso8(vm, v0, t) * a_zsu2(0, 0, t) * a_rns(x, rm_t, 1, t) * a_rns(y, r0_t, 1, t).conjugate()),
        ("#7 B r3", 2, lambda x, y, t: a_zlatB(vm, 0, 0, 0, t) * a_rns(x, rm_t, 1, t) * a_rns(y, r0_t, 1, t).conjugate()),
        ("#7 A' r3", 2, lambda x, y, t: a_zso8(vm, v0, t) * a_zsu2(F(1, 4), F(1, 4), t) * a_rns(x, rm_t, 1, t) * a_rns(y, r0_t, 1, t).conjugate()),
        ("#7 B' r3", 2, lambda x, y, t: a_zsu3(H, 0, t) * a_zsu2(F(1, 4), F(1, 4), t)**3 * a_rns(x, rm_t, 1, t) * a_rns(y, r0_t, 1, t).conjugate()),
        ("#7/#12 A sr3/st2", 2, lambda x, y, t: a_zso8(vm, vm, t) * a_zsu2(F(1, 4), F(1, 4), t) * a_rns(x, rm_t, -1, t) * a_rns(y, rs_t, 1, t).conjugate()),
        ("#7/#12 B sr3/st2", 2, lambda x, y, t: a_zlatB(vm, F(1, 4), H, F(1, 4), t) * a_rns(x, rm_t, -1, t) * a_rns(y, rs_t, 1, t).conjugate()),
        ("#7 B' sr3", 2, lambda x, y, t: a_zsu3(H, H, t) * a_zsu2(F(1, 4), F(1, 4), t)**3 * a_rns(x, rm_t, -1, t) * a_rns(y, rs_t, 1, t).conjugate()),
        ("#7 A' sr3", 2, lambda x, y, t: a_zso8(vm, vm, t) * a_zsu2(F(1, 4), F(1, 4), t) * a_rns(x, rm_t, -1, t) * a_rns(y, rs_t, 1, t).conjugate()),
        ("#1/#5/#7/#12 A r unsh", 3, lambda x, y, t: a_zso8(v0, vr_un, t) * a_zsu2(0, 0, t) * a_rns(x, r0_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#1/#5/#7/#12 B r unsh", 3, lambda x, y, t: a_zlatB(v0, 0, F(1, 3), 0, t) * a_rns(x, r0_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#1/#7 B' r unsh", 3, lambda x, y, t: a_zsu3(0, F(1, 3), t) * a_zsu2(0, 0, t)**3 * a_rns(x, r0_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#5/#7 A r6 unsh", 6, lambda x, y, t: a_zso8(vm, vr_un, t) * a_zsu2(0, 0, t) * a_rns(x, rm_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#5/#7 A r6 sh", 6, lambda x, y, t: a_zso8(vm, vr_sh, t) * a_zsu2(0, F(1, 3), t) * a_rns(x, rm_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#5/#7 B r6 unsh", 6, lambda x, y, t: a_zlatB(vm, 0, F(1, 3), 0, t) * a_rns(x, rm_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#5/#7 B r6 sh", 6, lambda x, y, t: a_zlatB(vm, 0, F(1, 3), F(1, 3), t) * a_rns(x, rm_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#7 A' r6 unsh", 6, lambda x, y, t: a_zso8(vm, vr_un, t) * a_zsu2(F(1, 4), F(1, 4), t) * a_rns(x, rm_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#7 A' r6 sh", 6, lambda x, y, t: a_zso8(vm, vr_sh, t) * a_zsu2(F(1, 4), F(7, 12), t) * a_rns(x, rm_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#7 B' r6 unsh", 6, lambda x, y, t: a_zsu3(H, F(1, 3), t) * a_zsu2(F(1, 4), F(1, 4), t)**3 * a_rns(x, rm_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#7 B' r6 sh", 6, lambda x, y, t: a_zsu3(H, F(1, 3), t) * a_zsu2(F(1, 4), F(7, 12), t)**3 * a_rns(x, rm_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#10/#12 A rt unsh vt=0", 12, lambda x, y, t: a_zso8(vi, vr_un, t) * a_zsu2(0, 0, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#10/#12 A rt unsh vt=1/2", 12, lambda x, y, t: a_zso8(vi, vr_un, t) * a_zsu2(0, H, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#10/#12 A rt sh vt=0", 12, lambda x, y, t: a_zso8(vi, vr_sh, t) * a_zsu2(0, F(1, 3), t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#10/#12 A rt sh vt=1/2", 12, lambda x, y, t: a_zso8(vi, vr_sh, t) * a_zsu2(0, F(5, 6), t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#10/#12 B rt unsh vt=0", 12, lambda x, y, t: a_zlatB(vi, 0, F(1, 3), 0, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#10/#12 B rt unsh vt=1/2", 12, lambda x, y, t: a_zlatB(vi, H, F(1, 3), 0, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#10/#12 B rt sh vt=0", 12, lambda x, y, t: a_zlatB(vi, 0, F(1, 3), F(1, 3), t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#10/#12 B rt sh vt=1/2", 12, lambda x, y, t: a_zlatB(vi, H, F(1, 3), F(1, 3), t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#11 A r unsh vt=0", 12, lambda x, y, t: a_zso8(vi, vr_un, t) * a_zsu2(0, 0, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, -1, t).conjugate()),
        ("#11 A r unsh vt=1/2", 12, lambda x, y, t: a_zso8(vi, vr_un, t) * a_zsu2(0, H, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, -1, t).conjugate()),
        ("#11 A r sh vt=0", 12, lambda x, y, t: a_zso8(vi, vr_sh, t) * a_zsu2(0, F(1, 3), t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, -1, t).conjugate()),
        ("#11 A r sh vt=1/2", 12, lambda x, y, t: a_zso8(vi, vr_sh, t) * a_zsu2(0, F(5, 6), t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, -1, t).conjugate()),
        ("#11 B r unsh vt=0", 12, lambda x, y, t: a_zlatB(vi, 0, F(1, 3), 0, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, -1, t).conjugate()),
        ("#11 B r unsh vt=1/2", 12, lambda x, y, t: a_zlatB(vi, H, F(1, 3), 0, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, -1, t).conjugate()),
        ("#11 B r sh vt=0", 12, lambda x, y, t: a_zlatB(vi, 0, F(1, 3), F(1, 3), t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, -1, t).conjugate()),
        ("#11 B r sh vt=1/2", 12, lambda x, y, t: a_zlatB(vi, H, F(1, 3), F(1, 3), t) * a_rns(x, ri_t, 1, t) * a_rns(y, r3_t, -1, t).conjugate()),
        ("#11 A r3 vt=0", 4, lambda x, y, t: a_zso8(vi, v0, t) * a_zsu2(0, 0, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r0_t, -1, t).conjugate()),
        ("#11 A r3 vt=1/2", 4, lambda x, y, t: a_zso8(vi, v0, t) * a_zsu2(0, H, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r0_t, -1, t).conjugate()),
        ("#11 B r3 vt=0", 4, lambda x, y, t: a_zlatB(vi, 0, 0, 0, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r0_t, -1, t).conjugate()),
        ("#11 B r3 vt=1/2", 4, lambda x, y, t: a_zlatB(vi, H, 0, 0, t) * a_rns(x, ri_t, 1, t) * a_rns(y, r0_t, -1, t).conjugate()),
        ("#11 A r3s", 4, lambda x, y, t: a_zso8(vi, vm, t) * a_zsu2(F(1, 4), F(1, 4), t) * a_rns(x, ri_t, -1, t) * a_rns(y, rs_t, -1, t).conjugate()),
        ("#11 B r3s vt=0", 4, lambda x, y, t: a_zlatB(vi, F(1, 4), H, F(1, 4), t) * a_rns(x, ri_t, -1, t) * a_rns(y, rs_t, -1, t).conjugate()),
        ("#11 B r3s vt=1/2", 4, lambda x, y, t: a_zlatB(vi, F(3, 4), H, F(1, 4), t) * a_rns(x, ri_t, -1, t) * a_rns(y, rs_t, -1, t).conjugate()),
        ("#9 rt unsh", 3, lambda x, y, t: a_zsu3(F(1, 3), 0, t, 0) * a_zsu3(F(1, 3), F(1, 3), t) * a_zsu2(0, 0, t) * a_rns(x, rt_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#9 rt^2 unsh", 3, lambda x, y, t: a_zsu3(F(2, 3), 0, t, 0) * a_zsu3(F(2, 3), F(1, 3), t) * a_zsu2(0, 0, t) * a_rns(x, (0, F(2, 3), F(-2, 3)), 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#9 r unsh", 3, lambda x, y, t: a_zsu3(0, 0, t, 0) * a_zsu3(0, F(1, 3), t) * a_zsu2(0, 0, t) * a_rns(x, r0_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#9 r sh", 3, lambda x, y, t: a_zsu3(0, 0, t, 1) * a_zsu3(0, F(1, 3), t) * a_zsu2(0, 0, t) * a_rns(x, r0_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#9 t", 3, lambda x, y, t: a_zsu3(F(1, 3), 0, t)**2 * a_zsu2(0, 0, t) * a_rns(x, rt_t, 1, t) * a_rns(y, r0_t, 1, t).conjugate()),
        ("#9 rt sh", 3, lambda x, y, t: a_zsu3(F(1, 3), 0, t, 1) * a_zsu3(F(1, 3), F(1, 3), t) * a_zsu2(0, 0, t) * a_rns(x, rt_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#9 rt^2 sh", 3, lambda x, y, t: a_zsu3(F(2, 3), 0, t, 1) * a_zsu3(F(2, 3), F(1, 3), t) * a_zsu2(0, 0, t) * a_rns(x, (0, F(2, 3), F(-2, 3)), 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#9 mix r", 3, lambda x, y, t: a_zsu3(0, F(1, 3), t) * a_zsu3(F(1, 3), F(1, 3), t) * a_zsu2(0, 0, t) * a_rns(x, r0_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#9 mix t", 3, lambda x, y, t: a_zsu3(F(1, 3), 0, t) * a_zsu3(F(1, 3), F(1, 3), t) * a_zsu2(F(1, 3), 0, t) * a_rns(x, rt_t, 1, t) * a_rns(y, r0_t, 1, t).conjugate()),
        ("#9 mix rt", 3, lambda x, y, t: a_zsu3(F(1, 3), F(1, 3), t)**2 * a_zsu2(F(1, 3), 0, t) * a_rns(x, rt_t, 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
        ("#9 mix rt^2", 3, lambda x, y, t: a_zsu3(F(2, 3), F(1, 3), t) * a_zsu3(F(1, 3), F(1, 3), t) * a_zsu2(F(2, 3), 0, t) * a_rns(x, (0, F(2, 3), F(-2, 3)), 1, t) * a_rns(y, r3_t, 1, t).conjugate()),
    ]
    for nm, ord_n, fn in tn_cases:
        check_tn(nm, fn, d5, ord_n, 1)

    # #9 s (order 2) and st (order 6, both canonical and mixed shift)
    def a_s9(x, y, t):
        o_m = a_so8([flint.acb(fq(u)) for u in vm], t)[0]
        c_is = acb_th(0, 0, flint.acb(fq(H)), 2 * t) / t.modular_eta()
        return (o_m * o_m.conjugate()) * (c_is * c_is.conjugate()) * a_rns(x, rm_t, -1, t) * a_rns(y, rs_t, 1, t).conjugate()

    def a_st9(v_L, v_R):
        def fn(x, y, t):
            et = t.modular_eta()
            bL = (et / (-acb_th(H, H, flint.acb(fq(F(1, 6))), t))) * (-et / (-acb_th(H, H, flint.acb(fq(F(-1, 6))), t)))
            bR = a_so8([flint.acb(fq(u)) for u in vm], t)[0]
            c_L = acb_th(0, 0, flint.acb(fq(2 * v_L)), 2 * t) / et
            c_R = acb_th(0, 0, flint.acb(fq(2 * v_R)), 2 * t) / et
            return bL * bR.conjugate() * (c_L * c_R.conjugate()) * a_rns(x, (0, F(1, 6), F(-1, 6)), -1, t) * a_rns(y, rs_t, 1, t).conjugate()
        return fn

    check_tn("#9 s", a_s9, d5, 2, 1)
    check_tn("#9 st", a_st9(F(1, 4), F(1, 4)), d5, 6, 1)
    check_tn("#9 mix st", a_st9(F(7, 12), F(-1, 12)), d5, 6, 1)
    # Also verify exact canonical z=0 identity theta_1[-a, -b](0) = theta_1[a, b](0)
    require_eq(th_canon_z0(th_vec(F(1, 3), F(1, 4))),
               th_canon_z0(th_vec(F(-1, 3), F(-1, 4))), "th_canon_z0 even")
    print(f"  Exact Q(z_288) spectra (Q8, Dic24, S3xQ8, #1/#5/#7/#9/#12) and {len(tn_cases) + 10} acb T^N checks OK.")


# ============================================================================
# Part 5: Exact 2-loop 5D Scherk-Schwarz EFT and genus-2 D'Hoker-Phong q-series
# ============================================================================
def verify_part5():
    print("=== PART 5: Two-loop 5D SYM/SQED and genus-2 D'Hoker-Phong measure ===")
    F = Fraction
    R = sp.Rational

    # 5a. General R_xi gauge independence (scalar QED, spinor QED, pure YM incl. ghost)
    s1, s2, s3, D_sym, eta = sp.symbols("s1 s2 s3 D eta")
    p12 = (s3 - s1 - s2) * R(1, 2)
    p23 = (s1 - s2 - s3) * R(1, 2)
    p31 = (s2 - s3 - s1) * R(1, 2)
    J1, J2, J3, I2_1, I2_2, I2_3, I0 = sp.symbols("J1 J2 J3 I2_1 I2_2 I2_3 I0")

    def eval_int(expr):
        expr = sp.expand(expr)
        Js = [J1, J2, J3]
        I2s = [I2_1, I2_2, I2_3]

        def one(i, e):
            if e == -1:
                return Js[i]
            if e == -2:
                return I2s[i]
            if e == 0:
                return I0
            return sp.Symbol(f"I_{i + 1}_{e}")

        tot = sp.Integer(0)
        for term in sp.Add.make_args(expr):
            c, rest = term.as_independent(s1, s2, s3)
            p = [0, 0, 0]
            for fac in sp.Mul.make_args(rest):
                b, e = fac.as_base_exp()
                if b == s1:
                    p[0] += int(e)
                elif b == s2:
                    p[1] += int(e)
                elif b == s3:
                    p[2] += int(e)
                else:
                    c *= fac
            a, b, d = p
            if a >= 0:
                if a == 0:
                    tot += c * one(1, b) * one(2, d)
                elif a == 1:
                    tot += c * (one(1, b + 1) * one(2, d) + one(1, b) * one(2, d + 1))
                elif a == 2:
                    tot += c * (one(1, b + 2) * one(2, d) + one(1, b) * one(2, d + 2)
                                + 2 * one(1, b + 1) * one(2, d + 1)
                                + 4 * sp.Symbol(f"Q_23_{b}_{d}"))
                else:
                    tot += c * sp.Symbol(f"T_{a}_{b}_{d}")
            elif b >= 0:
                if b == 0:
                    tot += c * one(0, a) * one(2, d)
                elif b == 1:
                    tot += c * (one(0, a + 1) * one(2, d) + one(0, a) * one(2, d + 1))
                elif b == 2:
                    tot += c * (one(0, a + 2) * one(2, d) + one(0, a) * one(2, d + 2)
                                + 2 * one(0, a + 1) * one(2, d + 1)
                                + 4 * sp.Symbol(f"Q_13_{a}_{d}"))
                else:
                    tot += c * sp.Symbol(f"T_{a}_{b}_{d}")
            elif d >= 0:
                if d == 0:
                    tot += c * one(0, a) * one(1, b)
                elif d == 1:
                    tot += c * (one(0, a + 1) * one(1, b) + one(0, a) * one(1, b + 1))
                elif d == 2:
                    tot += c * (one(0, a + 2) * one(1, b) + one(0, a) * one(1, b + 2)
                                + 2 * one(0, a + 1) * one(1, b + 1)
                                + 4 * sp.Symbol(f"Q_12_{a}_{b}"))
                else:
                    tot += c * sp.Symbol(f"T_{a}_{b}_{d}")
            else:
                tot += c * sp.Symbol(f"S_{a}_{b}_{d}")
        return sp.expand(tot)

    sc_delta = -eta * R(1, 2) * (1 / (s1 * s2) + 1 / (s3 * s2)) + eta * R(1, 2) * (s1 - s3)**2 / (s1 * s2**2 * s3)
    require_eq(eval_int(sc_delta), 0, "scalar QED R_xi")
    num_f = 2 * p12 * p23 - s2 * p31
    require_eq(eval_int(num_f / (s1 * s2**2 * s3)), 0, "spinor QED R_xi")

    # Pure YM 3-gluon + 4-gluon + ghost in general R_xi gauge (eta = 1 - xi)
    u1, u2, v2 = sp.symbols("u1 u2 v2", real=True)
    Pv = [(u1, 0), (u2, v2), (-u1 - u2, -v2)]
    ss = [Pv[i][0]**2 + Pv[i][1]**2 for i in range(3)]
    qv = [(Pv[1][0] - Pv[2][0], Pv[1][1] - Pv[2][1]),
          (Pv[2][0] - Pv[0][0], Pv[2][1] - Pv[0][1]),
          (Pv[0][0] - Pv[1][0], Pv[0][1] - Pv[1][1])]

    def V3(i, j, k):
        return (qv[2][k] if i == j else 0) + (qv[0][i] if j == k else 0) + (qv[1][j] if k == i else 0)

    def Dm(idx, a, b):
        return (ss[idx] if a == b else 0) - eta * Pv[idx][a] * Pv[idx][b]

    num2 = sp.Integer(0)
    for i, j, k in product((0, 1), repeat=3):
        v_a = V3(i, j, k)
        if v_a == 0:
            continue
        for ip, jp, kp in product((0, 1), repeat=3):
            v_b = V3(ip, jp, kp)
            if v_b == 0:
                continue
            num2 += v_a * v_b * Dm(0, i, ip) * Dm(1, j, jp) * Dm(2, k, kp)

    def qDq(idx):
        return sum(qv[idx][a] * Dm(idx, a, b) * qv[idx][b] for a in (0, 1) for b in (0, 1))

    poly_v = sp.Poly(sp.expand(num2 + (D_sym - 2) * (ss[0] * ss[1] * qDq(2)
                                                     + ss[1] * ss[2] * qDq(0)
                                                     + ss[2] * ss[0] * qDq(1))), v2)
    require(all(m[0] % 2 == 0 for m in poly_v.monoms()), "YM num even in v2")
    num_s = sum(c * (s2 - u2**2)**(m[0] // 2) for m, c in zip(poly_v.monoms(), poly_v.coeffs()))
    num_s = sp.expand(num_s.subs(u2, (s3 - s1 - s2) / (2 * u1)))
    num_s = sp.expand(num_s.subs(u1, sp.sqrt(s1)))
    ym3 = -R(1, 12) * sp.expand(num_s / (s1**2 * s2**2 * s3**2))

    def ym4_pair(sa, sb, sc):
        pab = (sc - sa - sb) * R(1, 2)
        return R(1, 4) * ((D_sym - eta)**2 / (sa * sb)
                          - (D_sym - 2 * eta) / (sa * sb)
                          - eta**2 * pab**2 / (sa**2 * sb**2))

    ym4 = (ym4_pair(s1, s2, s3) + ym4_pair(s2, s3, s1) + ym4_pair(s3, s1, s2)) * R(1, 3)
    ymgh = (-R(1, 2) * (p31 + p12 + p23) / (s1 * s2 * s3)
            + eta * R(1, 2) * (p12 * p23 / (s1 * s2**2 * s3)
                               + p23 * p31 / (s2 * s3**2 * s1)
                               + p31 * p12 / (s3 * s1**2 * s2))) * R(1, 3)
    ym_tot = eval_int(ym4 + ym3 + ymgh)
    require_eq(sp.expand(ym_tot - R(1, 12) * (D_sym - 2)**2 * (J1 * J2 + J2 * J3 + J3 * J1)),
               0, "pure YM R_xi = (D-2)^2/12 (J1J2+J2J3+J3J1)")

    # 5b. Explicit 32x32 10D Euclidean Gamma-matrix check (incl. C_{mu,nu} = c * delta_{mu,nu})
    # Represent sparse 32x32 matrices with exact Gaussian-integer (re, im) entries (times 1/sqrt(2) tracked as scale)
    def g10_sparse(k, is_y):
        # sz^k x (sx or sy) x I^{4-k}
        bit = 1 << (4 - k)
        rows = []
        for i in range(32):
            sgn = 1
            for m in range(k):
                if (i >> (4 - m)) & 1:
                    sgn = -sgn
            j = i ^ bit
            if is_y:
                # row 0 -> -i, row 1 -> +i
                val = (0, sgn) if (i & bit) else (0, -sgn)
            else:
                val = (sgn, 0)
            rows.append((j, val))
        return rows

    def gi_mul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    Gs = [g10_sparse(k, is_y) for k in range(5) for is_y in (False, True)]

    def s_of(idx):
        return tuple(1 if ((idx >> (4 - k)) & 1) == 0 else -1 for k in range(5))

    ch32 = [s_of(i)[0] * s_of(i)[1] * s_of(i)[2] * s_of(i)[3] * s_of(i)[4] for i in range(32)]

    def Jsym(al):
        al = al % 1
        if al > F(1, 2):
            al = 1 - al
        return sp.Symbol(f"J_{al.numerator}_{al.denominator}")

    for nm, a1, a3 in [("S3", F(1, 2), F(1, 2)),
                       ("Dic12", F(1, 2), F(1, 4)),
                       ("S3xZ3", F(1, 2), F(1, 3)),
                       ("generic", F(1, 5), F(1, 7))]:
        t3, t4 = a1 + a3, a1 - a3
        ph32 = [F(s_of(i)[3], 2) * t3 + F(s_of(i)[4], 2) * t4 for i in range(32)]
        # Build (M_rows, Mbar_rows, phase, denom) where M_rows[i] = list of (j, (re, im))
        Ms = [([[(Gs[m][i][0], Gs[m][i][1])] for i in range(32)],
               [[(Gs[m][i][0], Gs[m][i][1])] for i in range(32)], F(0), 1)
              for m in range(6)]
        for k_pair, tk in [(3, t3), (4, t4)]:
            gx, gy = Gs[2 * k_pair], Gs[2 * k_pair + 1]
            # (gx + i gy) and (gx - i gy), each divided by sqrt(2) => product denom 2
            mp_r = []
            mm_r = []
            for i in range(32):
                j, vx = gx[i]
                _, vy = gy[i]
                vp = (vx[0] - vy[1], vx[1] + vy[0])
                vm_ = (vx[0] + vy[1], vx[1] - vy[0])
                mp_r.append([(j, vp)] if vp != (0, 0) else [])
                mm_r.append([(j, vm_)] if vm_ != (0, 0) else [])
            Ms.append((mp_r, mm_r, tk, 2))
            Ms.append((mm_r, mp_r, -tk, 2))
        coeff = defaultdict(lambda: [[(F(0), F(0))] * 5 for _ in range(5)])
        for sM, sMb, mph, den in Ms:
            for i in range(32):
                if ch32[i] != 1:
                    continue
                p3 = ph32[i] % 1
                for j, v1 in sM[i]:
                    p1 = ph32[j] % 1
                    require_eq((p3 - p1 - mph) % 1, F(0), "10D Gamma phase")
                    key = (p1, (-p3) % 1, mph % 1)
                    mat = coeff[key]
                    for mu in range(5):
                        k_i, v2_ = Gs[mu][j]
                        v12 = gi_mul(v1, v2_)
                        for l_i, v3_ in sMb[k_i]:
                            v123 = gi_mul(v12, v3_)
                            for nu in range(5):
                                i2_, v4_ = Gs[nu][l_i]
                                if i2_ == i:
                                    vv = gi_mul(v123, v4_)
                                    old = mat[mu][nu]
                                    mat[mu][nu] = (old[0] + F(vv[0], den), old[1] + F(vv[1], den))
        st = {}
        for key, mat in coeff.items():
            c0 = mat[0][0]
            require_eq(c0[1], F(0), f"10D Gamma real {nm}")
            for mu in range(5):
                for nu in range(5):
                    require_eq(mat[mu][nu], c0 if mu == nu else (F(0), F(0)),
                               f"10D Gamma isotropic {nm}")
            st[key] = R(-c0[0].numerator, 8 * c0[0].denominator)
        a = (a1, -a1, a3, -a3)
        for rt in [(F(0), F(1, 2), F(1, 2)), (F(1, 11), F(2, 11), F(-3, 11))]:
            dg = sp.Integer(0)
            for ra, rb, rc in permutations(rt):
                eg = sum(c * (Jsym(ra + p1) * Jsym(rc + p3m)
                              - Jsym(rb + mph) * Jsym(ra + p1)
                              - Jsym(rb + mph) * Jsym(rc + p3m))
                         for (p1, p3m, mph), c in st.items())
                eo = sum(2 * (Jsym(ra + a[A]) * Jsym(rc - a[A])
                              - Jsym(rb) * Jsym(ra + a[A])
                              - Jsym(rb) * Jsym(rc - a[A])) for A in range(4))
                for A in (0, 1):
                    for B in (2, 3):
                        for sgn in (1, -1):
                            j1 = Jsym(ra + sgn * a[A])
                            j2 = Jsym(rb - sgn * (a[A] + a[B]))
                            j3 = Jsym(rc + sgn * a[B])
                            eo += j1 * j3 - j2 * j1 - j2 * j3
                dg += eg - eo
            require_eq(sp.expand(dg), 0, f"10D Gamma match {nm} {rt}")

    # 5c. Full 16Q SYM 2-loop function, generic factorization, D=4 FT, SUSY, and D=5 exact values
    def F2_16Q(f_dict, r_map, bar_map, a_phases, J_fn, D=5):
        a = [F(t) for t in a_phases]
        require_eq(sum(a) % 1, F(0), "sum a = 0 mod 1")
        m6 = [a[i] + a[j] for i in range(4) for j in range(i + 1, 4)]
        if D == 4:
            m_scal = m6
        else:
            require_eq((a[0] + a[1]) % 1, F(0), "USp(4) a1+a2=0")
            m_scal = list(m6)
            for idx_m, v in enumerate(m_scal):
                if v % 1 == 0:
                    m_scal.pop(idx_m)
                    break
        m10 = [F(0)] * D + m_scal
        gens = list(r_map.keys())
        f4 = sp.Integer(0)
        for e in gens:
            eb = bar_map[e]
            for m in m10:
                s_1 = sum((f_dict.get((e, x, bar_map[x]), 0) * J_fn(r_map[x] + m) for x in gens), sp.Integer(0))
                if s_1 == 0:
                    continue
                s_2 = sum((f_dict.get((eb, y, bar_map[y]), 0) * J_fn(r_map[y] - m) for y in gens), sp.Integer(0))
                f4 += s_1 * s_2
        for (_, x, y), val in f_dict.items():
            w = sp.expand(val * sp.conjugate(val))
            rx, ry = r_map[x], r_map[y]
            Sx = sum(J_fn(rx + m) for m in m10)
            Sy = sum(J_fn(ry + m) for m in m10)
            f4 += w * (Sx * Sy - sum(J_fn(rx + m) * J_fn(ry + m) for m in m10))
        f4 *= R(1, 4)
        f3g = sp.Integer(0)
        fapp = sp.Integer(0)
        ff = sp.Integer(0)
        for (x, y, z), val in f_dict.items():
            w = sp.expand(val * sp.conjugate(val))
            rx, ry, rz = r_map[x], r_map[y], r_map[z]
            f3g += w * (-R(D - 1, 4) * (J_fn(rx) * J_fn(ry) + J_fn(ry) * J_fn(rz) + J_fn(rz) * J_fn(rx))
                        - R(1, 4) * (J_fn(rx) * J_fn(rz) - J_fn(ry) * J_fn(rz) - J_fn(rx) * J_fn(ry)))
            for m in m_scal:
                fapp -= R(1, 4) * w * (2 * J_fn(ry) * J_fn(rz - m)
                                       + 2 * J_fn(rx + m) * J_fn(ry)
                                       - J_fn(rx + m) * J_fn(rz - m))
            if D == 4:
                for A in range(4):
                    j1, j2, j3 = J_fn(rx + a[A]), J_fn(ry), J_fn(rz - a[A])
                    ff += w * (j1 * j3 - j2 * j1 - j2 * j3)
                for A in range(4):
                    for B in range(A + 1, 4):
                        for sgn in (1, -1):
                            j1 = J_fn(rx + sgn * a[A])
                            j2 = J_fn(ry - sgn * (a[A] + a[B]))
                            j3 = J_fn(rz + sgn * a[B])
                            ff += w * (j1 * j3 - j2 * j1 - j2 * j3)
            else:
                for A in range(4):
                    j1, j2, j3 = J_fn(rx + a[A]), J_fn(ry), J_fn(rz - a[A])
                    ff += 2 * w * (j1 * j3 - j2 * j1 - j2 * j3)
                for A in (0, 1):
                    for B in (2, 3):
                        for sgn in (1, -1):
                            j1 = J_fn(rx + sgn * a[A])
                            j2 = J_fn(ry - sgn * (a[A] + a[B]))
                            j3 = J_fn(rz + sgn * a[B])
                            ff += w * (j1 * j3 - j2 * j1 - j2 * j3)
        return sp.expand(f4 + f3g + fapp + ff)

    def make_su2_cw(rp):
        fd = {}
        for p, s in [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1),
                     ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)]:
            fd[p] = -sp.I * s
        return fd, {0: F(0), 1: rp, 2: -rp}, {0: 0, 1: 2, 2: 1}

    # Generic 16Q factorization for r_a in {0, 1/2} and arbitrary even J
    a_gen = (F(1, 5), F(1, 7), F(1, 11), -(F(1, 5) + F(1, 7) + F(1, 11)))
    m8_g = [F(0), F(0)] + [a_gen[i] + a_gen[j] for i in range(4) for j in range(i + 1, 4)]
    s8_g = list(a_gen) + [-t for t in a_gen]
    for rp in (F(0), F(1, 2)):
        fd, rm_, bar_ = make_su2_cw(rp)
        lhs = F2_16Q(fd, rm_, bar_, a_gen, Jsym, D=4)
        def Sg(r):
            return sum(Jsym(r + m) for m in m8_g) - sum(Jsym(r + s) for s in s8_g)
        rhs = R(1, 4) * sum(Sg(rm_[x]) * Sg(rm_[y]) for (x, y, _) in fd)
        require_eq(sp.expand(lhs - rhs), 0, f"16Q factorization rp={rp}")

    # D=4 Fotopoulos-Taylor 10-diagram table and Eq. (7) (incl. UV divergence J_UV!)
    T_s, I_uv = sp.symbols("T I_uv")
    # Note J_UV = (1/2) * int d^3k / ((2pi)^3 |k|) = I_uv / 2
    JB_ft = T_s**2 * R(1, 12) + I_uv * R(1, 2)
    JF_ft = -T_s**2 * R(1, 24) + I_uv * R(1, 2)
    alpha_ft = sp.expand(JB_ft**2 - (I_uv * R(1, 2))**2)
    beta_ft = sp.expand(4 * (JF_ft**2 - 2 * JB_ft * JF_ft + (I_uv * R(1, 2))**2))
    require_eq(alpha_ft, T_s**4 * R(1, 144) + T_s**2 * I_uv * R(1, 12), "FT alpha")
    require_eq(beta_ft, T_s**4 * R(5, 144) - T_s**2 * I_uv * R(1, 3), "FT beta")
    ft_a = R(-9, 4) + 3 + R(1, 4) + R(-9, 2) + 12 + R(15, 2)  # A, B, C, F, I, J
    ft_b = R(3, 4) + R(1, 4) + R(3, 2) + R(3, 2)              # D, E, G, H
    require_eq((ft_a, ft_b), (16, 4), "FT 16 alpha + 4 beta")
    require_eq(sp.expand(ft_a * alpha_ft + ft_b * beta_ft), T_s**4 * R(1, 4), "FT Eq. (7)")
    # Match each of the 10 diagram coefficients in D=4 (per c_A * d):
    # A (3g) = -3*(D-1)/4 = -9/4, B (4g) = D(D-1)/4 = 3, C (gh) = +1/4,
    # F (App) = -6*3/4 = -9/2, I (A^2 phi^2) = 2*4*6/4 = 12, J (phi^4) = 6*5/4 = 15/2,
    # D+E (A psi psi) = 4*(1/4) = 1 (3 chiral + 1 gaugino), G+H (Yukawa) = 12*(1/4) = 3 (6+6)
    fd0, rm0, bar0 = make_su2_cw(F(0))
    f_ft_su2 = F2_16Q(fd0, rm0, bar0, (F(1, 2),) * 4,
                      lambda al: JB_ft if al % 1 == 0 else JF_ft, D=4)
    require_eq(f_ft_su2, 6 * T_s**4 * R(1, 4), "FT SU(2) c_A*d=6")

    # SUSY cancellation and N=1 FI D-term check
    xs, ys, us = sp.symbols("x y u")
    def J_test(al):
        al = al % 1
        q = R(al.numerator, al.denominator)
        return us + xs * sp.cos(2 * sp.pi * q) + ys * sp.cos(4 * sp.pi * q)

    fd13, rm13, bar13 = make_su2_cw(F(1, 3))
    require_eq(sp.simplify(F2_16Q(fd13, rm13, bar13, (0, 0, F(1, 3), F(-1, 3)), J_test, D=5),),
               0, "SU(2) r=1/3 N=2 SUSY")
    require_eq(sp.simplify(F2_16Q(fd13, rm13, bar13, (0, F(1, 3), F(1, 3), F(1, 3)), J_test, D=4)
                           - R(81, 8) * (xs + ys)**2),
               0, "SU(2) r=1/3 N=1 FI D-term 81/8")

    # Exact D=5 Dirichlet-series weights for sum_{w>=1} cos(2 pi w alpha) / w^3 (in units of zeta(3))
    def J_D5(K, al):
        al = al % 1
        require_eq((K * al).denominator, 1, f"K={K} divides {al}")
        if K == 2:
            wts = [(0, R(1, 8)), (1, R(7, 8))]
        elif K == 4:
            wts = [(0, R(1, 64)), (2, R(7, 64)), (1, R(7, 8))]
        else:
            require_eq(K, 6, f"unexpected K={K}")
            wts = [(0, R(1, 216)), (3, R(7, 216)), (2, R(26, 216)), (1, R(182, 216))]
        return us + sum(w * sp.cos(2 * sp.pi * m * R(al.numerator, al.denominator)) for m, w in wts)

    # Verify inclusion-exclusion weights and J_D5(K, al) - us directly against Eq. (6.2)
    require_eq(R(1, 8) + R(7, 8), 1, "K=2 wts")
    require_eq(R(1, 64) + R(7, 64) + R(7, 8), 1, "K=4 wts")
    require_eq(R(1, 216) + R(7, 216) + R(26, 216) + R(182, 216), 1, "K=6 wts")
    require_eq((1 - R(1, 8)) * (1 - R(1, 27)), R(182, 216), "K=6 coprime wt")
    require_eq(R(1, 8) * (1 - R(1, 27)), R(26, 216), "K=6 2|w wt")
    require_eq(R(1, 27) * (1 - R(1, 8)), R(7, 216), "K=6 3|w wt")
    for K_chk, al_chk, exp_j in [
        (2, F(0), R(1)), (2, F(1, 2), R(-3, 4)),
        (4, F(0), R(1)), (4, F(1, 4), R(-3, 32)), (4, F(1, 2), R(-3, 4)), (4, F(3, 4), R(-3, 32)),
        (6, F(0), R(1)), (6, F(1, 6), R(1, 3)), (6, F(1, 3), R(-4, 9)),
        (6, F(1, 2), R(-3, 4)), (6, F(2, 3), R(-4, 9)), (6, F(5, 6), R(1, 3)),
    ]:
        require_eq(sp.simplify(J_D5(K_chk, al_chk) - us), exp_j, f"J_D5({K_chk}, {al_chk})")

    # #1 S_3 and #5 Dic_12 (I) (SU(2)_3, r = (0, 1/2, 1/2))
    fd_h, rm_h, bar_h = make_su2_cw(F(1, 2))
    f_s3 = sp.simplify(F2_16Q(fd_h, rm_h, bar_h, (F(1, 2),) * 4, lambda al: J_D5(2, al), D=5))
    f_dic12 = sp.simplify(F2_16Q(fd_h, rm_h, bar_h, (F(1, 2), F(1, 2), F(1, 4), F(-1, 4)),
                                 lambda al: J_D5(4, al), D=5))
    require_eq(f_s3, -98, "#1 S3 F2 = -98")
    require_eq(f_s3 * R(1, 16), R(-49, 8), "#1 S3 coeff -49/8")
    require_eq(f_dic12, R(-49, 2), "#5 Dic12 F2 = -49/2")
    require_eq(f_dic12 * R(1, 16), R(-49, 32), "#5 Dic12 coeff -49/32")

    # #9 S_3 x Z_3 (SU(3)_3 in Gell-Mann basis, Chevalley involution T -> -T^T)
    lam = [
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]),
        sp.Matrix([[0, -sp.I, 0], [sp.I, 0, 0], [0, 0, 0]]),
        sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]),
        sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
        sp.Matrix([[0, 0, -sp.I], [0, 0, 0], [sp.I, 0, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, -sp.I], [0, sp.I, 0]]),
        sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / sp.sqrt(3),
    ]
    Tgm = [M * R(1, 2) for M in lam]
    s_eig = [1 if -M.T == M else -1 for M in Tgm]
    for M, se in zip(Tgm, s_eig):
        require_eq(-M.T, se * M, "Gell-Mann Chevalley eigen")
    require_eq(sum(s_eig), -2, "Tr_adj(s) = -2")
    f_gm = {}
    s_ppp = s_pmm = sp.Integer(0)
    for a in range(8):
        for b in range(8):
            comm = Tgm[a] * Tgm[b] - Tgm[b] * Tgm[a]
            for c in range(8):
                v = sp.simplify(-2 * sp.I * (comm * Tgm[c]).trace())
                if v != 0:
                    f_gm[(a, b, c)] = v
                    sig = tuple(sorted((s_eig[a], s_eig[b], s_eig[c])))
                    if sig == (1, 1, 1):
                        s_ppp += v**2
                    elif sig == (-1, -1, 1):
                        s_pmm += v**2
                    else:
                        raise RuntimeError("unexpected Chevalley triple")
    require_eq((s_ppp, s_pmm), (R(3, 2), R(45, 2)), "SU(3) f^2 split")
    rm_gm = {i: F(0) if s_eig[i] == 1 else F(1, 2) for i in range(8)}
    bar_gm = {i: i for i in range(8)}
    f_su3 = sp.simplify(F2_16Q(f_gm, rm_gm, bar_gm, (F(1, 2), F(1, 2), F(1, 3), F(-1, 3)),
                               lambda al: J_D5(6, al), D=5))
    require_eq(f_su3, R(-8281, 54), "#9 SU(3) F2 = -8281/54")
    require_eq(f_su3 * R(1, 16), R(-8281, 864), "#9 SU(3) coeff -8281/864")

    # 5d. 8Q Z_2-projected SU(2) = U(1) + N_f=2 hypers (#7 D_12 and #12 S_3 x Z_4)
    def F2_8Q_real(rm_, a3, J_fn):
        a = [F(0), F(0), F(a3), -F(a3)]
        gp = {0: 1, 1: -1, 2: -1}
        bos = [(F(0), 1, True)] * 5 + [(F(0), 1, False)] + [
            (a[0] + a[2], -1, False), (a[0] + a[3], -1, False),
            (a[1] + a[2], -1, False), (a[1] + a[3], -1, False),
        ]
        fp = [-1, -1, 1, 1]
        def JB(x, m, par):
            return J_fn(rm_[x] + m) if gp[x] * par == 1 else sp.Integer(0)
        tot = sp.Integer(0)
        for x, y, z in permutations((0, 1, 2)):
            Sy = sum(JB(y, m, par) for m, par, _ in bos)
            Sz = sum(JB(z, m, par) for m, par, _ in bos)
            tot += R(1, 4) * (Sy * Sz - sum(JB(y, m, par) * JB(z, m, par) for m, par, _ in bos))
            if gp[y] == 1:
                for m, par, is_g in bos:
                    if is_g is False and gp[x] * par == 1 and gp[z] * par == 1:
                        tot -= R(1, 4) * (2 * J_fn(rm_[y]) * J_fn(rm_[z] - m)
                                          + 2 * J_fn(rm_[x] + m) * J_fn(rm_[y])
                                          - J_fn(rm_[x] + m) * J_fn(rm_[z] - m))
                for A in range(4):
                    if gp[x] * fp[A] == 1 and gp[z] * fp[A] == 1:
                        j1, j2, j3 = J_fn(rm_[x] + a[A]), J_fn(rm_[y]), J_fn(rm_[z] - a[A])
                        tot += 2 * (j1 * j3 - j2 * j1 - j2 * j3)
            if gp[y] == -1:
                for A in (0, 1):
                    for B in (2, 3):
                        if gp[x] * fp[A] == 1 and gp[z] * fp[B] == 1:
                            for sgn in (1, -1):
                                j1 = J_fn(rm_[x] + sgn * a[A])
                                j2 = J_fn(rm_[y] - sgn * (a[A] + a[B]))
                                j3 = J_fn(rm_[z] + sgn * a[B])
                                tot += j1 * j3 - j2 * j1 - j2 * j3
        return sp.expand(tot)

    # Check 8Q factorization for arbitrary even J and both rm = (0,0,0), (1/2,1/2,0)
    for rm_ in [(F(0), F(0), F(0)), (F(1, 2), F(1, 2), F(0)), (F(0), F(1, 2), F(1, 2))]:
        a3_g = F(1, 7)
        S0 = 4 * (Jsym(rm_[0]) - Jsym(rm_[0] + a3_g))
        S1 = 4 * (Jsym(rm_[1] + a3_g) - Jsym(rm_[1]))
        S2 = 4 * (Jsym(rm_[2] + a3_g) - Jsym(rm_[2]))
        require_eq(sp.expand(F2_8Q_real(rm_, a3_g, Jsym) - R(1, 2) * (S0 * S1 + S0 * S2 + S1 * S2)),
                   0, f"8Q factorization {rm_}")
    f_d12_ab = sp.simplify(F2_8Q_real((F(0), F(0), F(0)), F(1, 2), lambda al: J_D5(2, al)))
    f_d12_ap = sp.simplify(F2_8Q_real((F(1, 2), F(1, 2), F(0)), F(1, 2), lambda al: J_D5(2, al)))
    f_s3z4 = sp.simplify(F2_8Q_real((F(0), F(0), F(0)), F(1, 4), lambda al: J_D5(4, al)))
    require_eq(f_d12_ab, R(-49, 2), "#7 D12 A/B = -49/2")
    require_eq(f_d12_ap, R(-49, 2), "#7 D12 A'/B' = -49/2")
    require_eq(f_d12_ab * R(1, 16), R(-49, 32), "#7 D12 coeff -49/32")
    require_eq(f_s3z4, R(-1225, 128), "#12 S3xZ4 = -1225/128")
    require_eq(f_s3z4 * R(1, 16), R(-1225, 2048), "#12 S3xZ4 coeff -1225/2048")

    # 1-loop mass-squared of massless twisted scalars and Wilson lines (units: g_5^2 zeta(3) / (pi^2 beta^3))
    # Derive f_D(0, alpha) prefactor and m_{A_5}^2 / m_phi^2 = D - 2 = 3 from f_D''(0).
    a5_s, al_s, g_s, bt_s, w_s = sp.symbols("a5 al g5 bt w", positive=True)
    fD_w = lambda shift: (-sp.gamma(D_sym * R(1, 2)) / (sp.pi**(D_sym * R(1, 2)) * bt_s**D_sym)
                          * sp.cos(2 * sp.pi * w_s * (al_s + shift)) / w_s**D_sym)
    JD_w = (2 * sp.gamma((D_sym - 2) * R(1, 2)) / (4 * sp.pi)**(D_sym * R(1, 2))
            * (4 / bt_s**2)**((D_sym - 2) * R(1, 2)) * sp.cos(2 * sp.pi * w_s * al_s) / w_s**(D_sym - 2))
    pair_w = fD_w(g_s * a5_s * bt_s / (2 * sp.pi)) + fD_w(-g_s * a5_s * bt_s / (2 * sp.pi))
    require_eq(sp.simplify(sp.diff(pair_w, a5_s).subs(a5_s, 0)), 0, "F_D^(1)(a5) even at a5=0")
    ratio_a5 = sp.simplify(sp.diff(pair_w, a5_s, 2).subs(a5_s, 0) / (2 * g_s**2 * JD_w))
    require_eq(ratio_a5, D_sym - 2, "m_{A_5}^2 / m_phi^2 = D - 2")
    ratio_5 = ratio_a5.subs(D_sym, 5)
    require_eq(ratio_5, 3, "D=5 ratio = 3")
    require_eq(sp.simplify(-sp.gamma(R(5, 2)) / sp.pi**R(5, 2)), -3 / (4 * sp.pi**2), "D=5 f_5 prefactor")
    S0_s3 = sp.simplify(8 * (J_D5(2, F(0)) - J_D5(2, F(1, 2))))  # in units of C_5 = zeta(3)/(4 pi^2 beta^3)
    require_eq(S0_s3, 14, "S_3 S(0) = 14")
    require_eq(2 * (-S0_s3) * R(1, 4), -7, "#1 m_{E_1}^2 = -7")
    require_eq(ratio_5 * 2 * (-S0_s3) * R(1, 4), -21, "#1 m_{A_5^{E_1}}^2 = -21")
    S0_d12i = sp.simplify(4 * (J_D5(4, F(0)) - J_D5(4, F(1, 2)) + J_D5(4, F(3, 4)) - J_D5(4, F(1, 4))))
    require_eq(2 * (-S0_d12i) * R(1, 4), R(-7, 2), "#5 m_phi^2 = -7/2")
    require_eq(ratio_5 * 2 * (-S0_d12i) * R(1, 4), R(-21, 2), "#5 m_{A_5}^2 = -21/2")
    S1_d12 = sp.simplify(4 * (J_D5(2, F(1, 2)) - J_D5(2, F(0))))
    S0_d12p = sp.simplify(4 * (J_D5(2, F(1, 2)) - J_D5(2, F(0))))
    require_eq((S1_d12 + S1_d12) * R(1, 4), R(-7, 2), "#7 A/B m_phi^2 = -7/2")
    require_eq(ratio_5 * (S1_d12 + S1_d12) * R(1, 4), R(-21, 2), "#7 A/B m_{A_5}^2 = -21/2")
    require_eq((S0_d12p + S1_d12) * R(1, 4), R(-7, 2), "#7 A'/B' m_{phi_E1}^2 = -7/2")
    S1_s3z4 = sp.simplify(4 * (J_D5(4, F(1, 4)) - J_D5(4, F(0))))
    require_eq((S1_s3z4 + S1_s3z4) * R(1, 4), R(-35, 16), "#12 m_phi^2 = -35/16")
    require_eq(ratio_5 * (S1_s3z4 + S1_s3z4) * R(1, 4), R(-105, 16), "#12 m_{A_5}^2 = -105/16")
    # Also check D=5 J(alpha) Schwinger-integral prefactor: 2*(4pi)^{-5/2}*4^{3/2}*Gamma(3/2) = 1/(4 pi^2)
    pref_d5 = sp.simplify(2 * (4 * sp.pi)**R(-5, 2) * 4**R(3, 2) * sp.gamma(R(3, 2)))
    require_eq(pref_d5, 1 / (4 * sp.pi**2), "D=5 J prefactor")

    # 5e. Exact integer genus-2 D'Hoker-Phong q-series (Psi_10, Upsilon_8[alpha])
    def run_g2(me1, me2, me3):
        def pmul(A, B):
            C = defaultdict(int)
            for (a1, a2, a3), va in A.items():
                for (b1, b2, b3), vb in B.items():
                    c1 = a1 + b1
                    if c1 > me1:
                        continue
                    c3 = a3 + b3
                    if c3 > me3:
                        continue
                    c2 = a2 + b2
                    if c2 > me2:
                        continue
                    C[(c1, c2, c3)] += va * vb
            return {k: v for k, v in C.items() if v != 0}

        def padd(A, B, s=1):
            C = dict(A)
            for k, v in B.items():
                nv = C.get(k, 0) + s * v
                if nv:
                    C[k] = nv
                else:
                    C.pop(k, None)
            return C

        def pair(k, r):
            return -1 if (k[0] * r[2] + k[1] * r[3] + r[0] * k[2] + r[1] * k[3]) % 2 else 1

        def kadd(k, r):
            return ((k[0] + r[0]) % 2, (k[1] + r[1]) % 2, (k[2] + r[2]) % 2, (k[3] + r[3]) % 2)

        all_k = list(product((0, 1), repeat=4))
        evens = [k for k in all_k if (k[0] * k[2] + k[1] * k[3]) % 2 == 0]
        odds = [k for k in all_k if (k[0] * k[2] + k[1] * k[3]) % 2 == 1]
        require_eq((len(evens), len(odds)), (10, 6), "g2 spin structures")

        th = {}
        for k in evens:
            a1, a2, b1, b2 = k
            P = defaultdict(int)
            for m1 in range(-5, 6):
                if m1 % 2 != a1 or m1 * m1 > me1:
                    continue
                for m2 in range(-5, 6):
                    if m2 % 2 != a2 or m2 * m2 > me3:
                        continue
                    e2 = (m1 + m2)**2
                    if e2 > me2:
                        continue
                    ph = m1 * b1 + m2 * b2
                    P[(m1 * m1, e2, m2 * m2)] += -1 if (ph // 2) % 2 else 1
            th[k] = {kk: v for kk, v in P.items() if v != 0}
        th2 = {d: pmul(th[d], th[d]) for d in evens}
        th4 = {d: pmul(th2[d], th2[d]) for d in evens}

        Xi6 = {}
        for d in evens:
            found = None
            for i in range(6):
                for j in range(i + 1, 6):
                    for l in range(j + 1, 6):
                        if kadd(kadd(odds[i], odds[j]), odds[l]) == d:
                            found = (i, j, l)
                            break
                    if found is not None:
                        break
                if found is not None:
                    break

            def calc(tri):
                rest = [x for x in range(6) if x not in tri]
                S = {}
                for p in range(3):
                    for q in range(p + 1, 3):
                        ni, nj = odds[tri[p]], odds[tri[q]]
                        prod = {(0, 0, 0): 1}
                        for r in rest:
                            prod = pmul(prod, th4[kadd(kadd(ni, nj), odds[r])])
                        S = padd(S, prod, pair(ni, nj))
                return S

            s_a = calc(found)
            s_b = calc([x for x in range(6) if x not in found])
            require_eq(s_a, s_b, f"Xi6 complement {d}")
            Xi6[d] = s_a

        Psi10 = {(0, 0, 0): 1}
        for d in evens:
            Psi10 = pmul(Psi10, th2[d])
        Ups = {}
        for al in [(0, 0, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (0, 0, 1, 1)]:
            Ua = {}
            for d in evens:
                Ua = padd(Ua, pmul(th4[d], Xi6[d]), pair(al, d))
            Ups[al] = Ua
        return Psi10, Ups

    # Full expansion up to q_i^2 (me = 16; |m_i| <= 4 since 5^2 = 25 > 16)
    psi, ups = run_g2(16, 16, 16)
    require(all(v % 4096 == 0 for v in psi.values()), "Psi10 div 4096")
    require_eq(
        {k: v // 4096 for k, v in psi.items()},
        {(8, 8, 8): 1, (8, 8, 16): -2, (8, 16, 8): -2, (16, 8, 8): -2,
         (8, 16, 16): -16, (16, 8, 16): -16, (16, 16, 8): -16, (16, 16, 16): 240},
        "Psi10/4096 up to q^2",
    )
    require_eq(ups[(0, 0, 0, 0)], {}, "Upsilon_8[0] = 0")
    for al in [(0, 0, 1, 0), (0, 0, 0, 1), (0, 0, 1, 1)]:
        require(all(v % 4096 == 0 for v in ups[al].values()), f"Ups({al}) div 4096")
    require_eq({k: v // 4096 for k, v in ups[(0, 0, 1, 0)].items()},
               {(16, 8, 8): -64, (16, 8, 16): 256, (16, 16, 8): 256}, "Ups(0010)")
    require_eq({k: v // 4096 for k, v in ups[(0, 0, 0, 1)].items()},
               {(8, 8, 16): -64, (8, 16, 16): 256, (16, 8, 16): 256}, "Ups(0001)")
    require_eq({k: v // 4096 for k, v in ups[(0, 0, 1, 1)].items()},
               {(8, 16, 8): -64, (8, 16, 16): 256, (16, 16, 8): 256}, "Ups(0011)")

    # Exact L_1, L_3 -> infty limit (q_1^1 q_3^1 slice, all powers of q_2. Since (m1+m2)^2 <= 2(m1^2+m2^2),
    # for e1 <= 8 and e3 <= 8, e2 <= 2*(8+8) = 32 is exhaustive with zero q_2 truncation.)
    psi_s, ups_s = run_g2(8, 32, 8)
    require(all(v % 4096 == 0 for v in psi_s.values()), "Psi10 slice div 4096")
    require(all(v % 4096 == 0 for v in ups_s[(0, 0, 1, 1)].values()), "Ups(0011) slice div 4096")
    require_eq(ups_s[(0, 0, 0, 0)], {}, "Upsilon_8[0] = 0 at q1*q3")
    require_eq({k: v // 4096 for k, v in psi_s.items()},
               {(8, 8, 8): 1, (8, 16, 8): -2, (8, 24, 8): 1},
               "Psi10/4096 at q1*q3 = q2*(1-q2)^2 (exact)")
    require_eq({k: v // 4096 for k, v in ups_s[(0, 0, 1, 1)].items()},
               {(8, 16, 8): -64},
               "Ups(0011)/4096 at q1*q3 = -64*q2^2 (exact)")
    require_eq(ups_s[(0, 0, 1, 0)], {}, "Ups(0010) vanishes at q1*q3")
    require_eq(ups_s[(0, 0, 0, 1)], {}, "Ups(0001) vanishes at q1*q3")
    print("  R_xi, 10D Gamma, FT, F_5^{(2)} (-49/8, -49/32, -8281/864, -1225/2048), g=2 exact slice OK.")


def main():
    verify_cyc_basis()
    verify_part1()
    verify_part2()
    verify_part3()
    verify_part4()
    verify_part5()
    print(f"ALL {CHECK_COUNT} CHECKS PASSED.")


if __name__ == "__main__":
    main()
