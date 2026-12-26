"""Standalone exact algebraic and combinatorial verifier for PC-90691 (3D Ising block B5).

Pure Python 3.10+ standard library only (no external packages, no network access,
no floating-point arithmetic, no assert statements, no true-division operator).
All calculations use exact Python int and fractions.Fraction arithmetic.
Written from scratch for this submission; no code is copied or adapted from
earlier Physics Commons submissions.

Exit code 0 means every check and every fail-closed negative control passed.
Any failure raises RuntimeError with a descriptive message and exits nonzero.
"""

from __future__ import annotations

from collections import deque
from fractions import Fraction
import itertools
import sys

ZERO = Fraction(0, 1)
ONE = Fraction(1, 1)
HALF = Fraction(1, 2)
QUARTER = Fraction(1, 4)


def require(cond: bool, msg: str) -> None:
    """Fail-closed check that stays active under -O and -OO."""
    if not cond:
        raise RuntimeError(msg)


def fdiv(a: Fraction | int, b: Fraction | int) -> Fraction:
    """Exact rational quotient without using the '/' operator."""
    return Fraction(a, b)


# ---------------------------------------------------------------------------
# Sparse multivariate polynomial arithmetic over Q
# A polynomial is a dict mapping exponent tuple -> nonzero Fraction.
# ---------------------------------------------------------------------------

def p_const(c: Fraction | int, nvars: int) -> dict[tuple[int, ...], Fraction]:
    fc = Fraction(c)
    if fc == ZERO:
        return {}
    return {(0,) * nvars: fc}


def p_var(idx: int, nvars: int, c: Fraction | int = 1) -> dict[tuple[int, ...], Fraction]:
    fc = Fraction(c)
    if fc == ZERO:
        return {}
    e = [0] * nvars
    e[idx] = 1
    return {tuple(e): fc}


def p_add(
    a: dict[tuple[int, ...], Fraction],
    b: dict[tuple[int, ...], Fraction],
    scale: Fraction | int = 1,
) -> dict[tuple[int, ...], Fraction]:
    sc = Fraction(scale)
    if sc == ZERO:
        return dict(a)
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, ZERO) + sc * v
        if nv == ZERO:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def p_scale(
    a: dict[tuple[int, ...], Fraction], c: Fraction | int
) -> dict[tuple[int, ...], Fraction]:
    fc = Fraction(c)
    if fc == ZERO:
        return {}
    return {k: v * fc for k, v in a.items()}


def p_mul(
    a: dict[tuple[int, ...], Fraction],
    b: dict[tuple[int, ...], Fraction],
) -> dict[tuple[int, ...], Fraction]:
    out: dict[tuple[int, ...], Fraction] = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            kc = tuple(x + y for x, y in zip(ka, kb))
            nv = out.get(kc, ZERO) + va * vb
            if nv == ZERO:
                out.pop(kc, None)
            else:
                out[kc] = nv
    return out


def p_pow(
    a: dict[tuple[int, ...], Fraction], exp: int, nvars: int
) -> dict[tuple[int, ...], Fraction]:
    require(exp >= 0, "negative polynomial exponent")
    res = p_const(1, nvars)
    base = a
    e = exp
    while e > 0:
        if e & 1:
            res = p_mul(res, base)
        e >>= 1
        if e > 0:
            base = p_mul(base, base)
    return res


def p_diff(
    a: dict[tuple[int, ...], Fraction], idx: int
) -> dict[tuple[int, ...], Fraction]:
    out: dict[tuple[int, ...], Fraction] = {}
    for k, v in a.items():
        deg = k[idx]
        if deg > 0:
            nk = list(k)
            nk[idx] = deg - 1
            out[tuple(nk)] = v * deg
    return out


def p_subs_linear(
    a: dict[tuple[int, ...], Fraction],
    subs: list[dict[tuple[int, ...], Fraction]],
    nvars: int,
) -> dict[tuple[int, ...], Fraction]:
    out: dict[tuple[int, ...], Fraction] = {}
    for k, v in a.items():
        term = p_const(v, nvars)
        for idx, deg in enumerate(k):
            if deg > 0:
                term = p_mul(term, p_pow(subs[idx], deg, nvars))
        out = p_add(out, term)
    return out


def nullspace_q(rows: list[list[Fraction]], ncols: int) -> list[list[Fraction]]:
    """Exact nullspace basis of a matrix over Q via Gauss-Jordan elimination."""
    mat = [list(r) for r in rows]
    nrows = len(mat)
    piv_cols: list[int] = []
    r = 0
    for c in range(ncols):
        piv = -1
        for i in range(r, nrows):
            if mat[i][c] != ZERO:
                piv = i
                break
        if piv < 0:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv = fdiv(ONE, mat[r][c])
        mat[r] = [x * inv for x in mat[r]]
        for i in range(nrows):
            if i != r and mat[i][c] != ZERO:
                fac = mat[i][c]
                mat[i] = [mat[i][j] - fac * mat[r][j] for j in range(ncols)]
        piv_cols.append(c)
        r += 1
    piv_set = set(piv_cols)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis: list[list[Fraction]] = []
    for fc in free_cols:
        vec = [ZERO] * ncols
        vec[fc] = ONE
        for ri, pc in enumerate(piv_cols):
            vec[pc] = -mat[ri][fc]
        basis.append(vec)
    return basis


# ---------------------------------------------------------------------------
# Section 1: H_4 algebra, orbit types, overlaps, symmetries, replica actions
# ---------------------------------------------------------------------------

H4_INT = (
    (1, 1, 1, 1),
    (1, 1, -1, -1),
    (1, -1, 1, -1),
    (-1, 1, 1, -1),
)


def apply_h4(sig: tuple[int, int, int, int], h_int: tuple[tuple[int, ...], ...] = H4_INT) -> tuple[int, int, int, int]:
    """Return exact integer tuple u = (1/2) H_4 sig for sig in {-1, +1}^4."""
    out = []
    for row in h_int:
        s = sum(row[k] * sig[k] for k in range(4))
        require(s % 2 == 0, "H4 image not even before halving")
        out.append(s // 2)
    return (out[0], out[1], out[2], out[3])


def charge_of(n: tuple[int, int, int, int]) -> tuple[int, int, int]:
    """Charge map chi: F_2^4 -> F_2^3: (spin, rho_1, rho_2) parities."""
    return (
        (n[0] + n[1] + n[2] + n[3]) & 1,
        (n[1] + n[3]) & 1,
        (n[2] + n[3]) & 1,
    )


def check_h4_single_site(h_int: tuple[tuple[int, ...], ...]) -> int:
    """Verify orthogonality and conditional monomial positivity for a 4x4 signed Hadamard matrix."""
    for i in range(4):
        for j in range(4):
            dot = sum(h_int[i][k] * h_int[j][k] for k in range(4))
            require(dot == (4 if i == j else 0), "H4 rows not orthonormal")
            cdot = sum(h_int[k][i] * h_int[k][j] for k in range(4))
            require(cdot == (4 if i == j else 0), "H4 cols not orthonormal")

    by_tau: dict[tuple[int, int, int, int], list[tuple[int, int, int, int]]] = {}
    for sig in itertools.product((-1, 1), repeat=4):
        u = apply_h4(sig, h_int)
        tau = (abs(u[0]), abs(u[1]), abs(u[2]), abs(u[3]))
        by_tau.setdefault(tau, []).append(u)

        # Overlap identities (indices: 0=00, 1=01, 2=10, 3=11)
        s00, s01, s10, s11 = sig
        r1 = s00 * s10 + s01 * s11
        r2 = s00 * s01 + s10 * s11
        r12 = s00 * s11 + s01 * s10
        require(2 * u[0] * u[0] == 2 + r1 + r2 + r12, "u0^2 overlap mismatch")
        require(2 * u[1] * u[1] == 2 - r1 + r2 - r12, "u1^2 overlap mismatch")
        require(2 * u[2] * u[2] == 2 + r1 - r2 - r12, "u2^2 overlap mismatch")
        require(2 * u[3] * u[3] == 2 - r1 - r2 + r12, "u3^2 overlap mismatch")
        require(2 * r1 == u[0] ** 2 - u[1] ** 2 + u[2] ** 2 - u[3] ** 2, "R1 inverse mismatch")
        require(2 * r2 == u[0] ** 2 + u[1] ** 2 - u[2] ** 2 - u[3] ** 2, "R2 inverse mismatch")
        require(2 * r12 == u[0] ** 2 - u[1] ** 2 - u[2] ** 2 + u[3] ** 2, "R12 inverse mismatch")

    expected_sizes = {
        (2, 0, 0, 0): 2,
        (0, 2, 0, 0): 2,
        (0, 0, 2, 0): 2,
        (0, 0, 0, 2): 2,
        (1, 1, 1, 1): 8,
    }
    sizes = {k: len(v) for k, v in by_tau.items()}
    require(sizes == expected_sizes, "unexpected tau partition sizes")

    int_mono_count = 0
    for tau, ulist in by_tau.items():
        if tau == (1, 1, 1, 1):
            for u in ulist:
                require(u[0] * u[1] * u[2] * u[3] == 1, "H4 active product not +1")
        for exp in itertools.product(range(4), repeat=4):
            total = 0
            for u in ulist:
                prod = 1
                for i in range(4):
                    prod *= u[i] ** exp[i]
                total += prod
            require(total >= 0, "H4 conditional monomial negative")
            if tau == (1, 1, 1, 1):
                par = tuple(e & 1 for e in exp)
                want = 8 if par in ((0, 0, 0, 0), (1, 1, 1, 1)) else 0
                require(total == want, "H4 active monomial sum mismatch")
            else:
                b = tau.index(2)
                ok = (exp[b] % 2 == 0) and all(exp[i] == 0 for i in range(4) if i != b)
                want = 2 * (2 ** exp[b]) if ok else 0
                require(total == want, "H4 pure monomial sum mismatch")
            int_mono_count += 1
    require(int_mono_count == 1280, "expected 1280 interior monomials")
    return int_mono_count


def reflect_vec(x: tuple[int, int, int], v: tuple[int, int, int]) -> tuple[int, int, int]:
    """Exact orthogonal reflection of x in Z^3 across v^perp for |v|^2 in {1, 2}."""
    v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
    require(v2 in (1, 2), "invalid mirror normal")
    dot = x[0] * v[0] + x[1] * v[1] + x[2] * v[2]
    fac = (2 * dot) // v2
    return (x[0] - fac * v[0], x[1] - fac * v[1], x[2] - fac * v[2])


def all_18_normals() -> list[tuple[int, int, int]]:
    out: list[tuple[int, int, int]] = []
    for i in range(3):
        for s in (-1, 1):
            v = [0, 0, 0]
            v[i] = s
            out.append((v[0], v[1], v[2]))
    for i in range(3):
        for j in range(i + 1, 3):
            for si in (-1, 1):
                for sj in (-1, 1):
                    v = [0, 0, 0]
                    v[i] = si
                    v[j] = sj
                    out.append((v[0], v[1], v[2]))
    require(len(out) == 18, "expected 18 normals")
    return out


def check_section_1() -> str:
    int_mono_count = check_h4_single_site(H4_INT)

    # Canonical probe identities for all 16 configs
    for sig in itertools.product((-1, 1), repeat=4):
        s00, s01, s10, s11 = sig
        u = apply_h4(sig)
        require(2 * u[1] * u[2] == s01 * s10 - s00 * s11, "u1 u2 formula mismatch")
        require(u[0] * u[3] == u[1] * u[2], "u0 u3 != u1 u2")
        require(2 * u[0] * u[1] == s00 * s01 - s10 * s11, "u0 u1 formula mismatch")
        require(2 * u[0] * u[2] == s00 * s10 - s01 * s11, "u0 u2 formula mismatch")
        # Inverse: sig = (1/2) H_4^T u (H_4 is orthogonal, not symmetric)
        h4_t = tuple(tuple(H4_INT[k][i] for k in range(4)) for i in range(4))
        require(apply_h4(u, h4_t) == sig, "H4 inverse mismatch")

    # All four nontrivial Z_2^2 stabilizer subgroups (Theorem 3.1(1))
    bdry_mono_count = 0
    for kind in ("x1=0", "x2=0", "g1g2", "axis"):
        if kind == "x1=0":
            sigs = [(sp, sm, sp, sm) for sp, sm in itertools.product((-1, 1), repeat=2)]
            allowed = {(2, 0, 0, 0), (0, 0, 2, 0)}
        elif kind == "x2=0":
            sigs = [(sp, sp, sm, sm) for sp, sm in itertools.product((-1, 1), repeat=2)]
            allowed = {(2, 0, 0, 0), (0, 2, 0, 0)}
        elif kind == "g1g2":
            sigs = [(sp, sm, sm, sp) for sp, sm in itertools.product((-1, 1), repeat=2)]
            allowed = {(2, 0, 0, 0), (0, 0, 0, 2)}
        else:
            sigs = [(s0, s0, s0, s0) for s0 in (-1, 1)]
            allowed = {(2, 0, 0, 0)}
        by_tau: dict[tuple[int, int, int, int], list[tuple[int, int, int, int]]] = {}
        for sig in sigs:
            u = apply_h4(sig)
            tau = (abs(u[0]), abs(u[1]), abs(u[2]), abs(u[3]))
            by_tau.setdefault(tau, []).append(u)
        require(set(by_tau.keys()) == allowed, "boundary tau set mismatch")
        for tau, ulist in by_tau.items():
            require(len(ulist) == 2, "boundary tau multiplicity mismatch")
            b = tau.index(2)
            for exp in itertools.product(range(4), repeat=4):
                tot = sum(
                    (u[0] ** exp[0]) * (u[1] ** exp[1]) * (u[2] ** exp[2]) * (u[3] ** exp[3])
                    for u in ulist
                )
                ok = (exp[b] % 2 == 0) and all(exp[i] == 0 for i in range(4) if i != b)
                require(tot == (2 * (2 ** exp[b]) if ok else 0), "boundary monomial mismatch")
                bdry_mono_count += 1
    require(bdry_mono_count == 1792, "expected 1792 stabilizer-restricted monomials")

    # Charge map chi: F_2^4 -> F_2^3
    ker = [n for n in itertools.product((0, 1), repeat=4) if charge_of(n) == (0, 0, 0)]
    require(ker == [(0, 0, 0, 0), (1, 1, 1, 1)], "charge kernel mismatch")
    probes = {
        (1, 0, 0): (1, 0, 0, 0),
        (1, 1, 0): (0, 1, 0, 0),
        (1, 0, 1): (0, 0, 1, 0),
        (1, 1, 1): (0, 0, 0, 1),
        (0, 1, 0): (1, 1, 0, 0),
        (0, 0, 1): (1, 0, 1, 0),
        (0, 1, 1): (0, 1, 1, 0),
    }
    for q, exp in probes.items():
        require(charge_of(exp) == q, "probe charge mismatch")

    # Symmetries on H_4: rho_1, rho_2, rho_12, S_12, S_13, S_14
    def check_signed_perm(
        name: str,
        act_sig,
        want_perm: tuple[int, int, int, int],
        want_sign: tuple[int, int, int, int],
    ) -> None:
        for sig in itertools.product((-1, 1), repeat=4):
            u = apply_h4(sig)
            up = apply_h4(act_sig(sig))
            for i in range(4):
                require(up[i] == want_sign[i] * u[want_perm[i]], f"symmetry mismatch: {name}")

    check_signed_perm("rho_1", lambda s: (s[2], s[3], s[0], s[1]), (0, 1, 2, 3), (1, -1, 1, -1))
    check_signed_perm("rho_2", lambda s: (s[1], s[0], s[3], s[2]), (0, 1, 2, 3), (1, 1, -1, -1))
    check_signed_perm("rho_12", lambda s: (s[0], s[2], s[1], s[3]), (0, 2, 1, 3), (1, 1, 1, 1))
    check_signed_perm("S_12", lambda s: (-s[0], -s[1], s[2], s[3]), (1, 0, 3, 2), (-1, -1, 1, 1))
    check_signed_perm("S_13", lambda s: (-s[0], s[1], -s[2], s[3]), (2, 3, 0, 1), (-1, 1, -1, 1))
    check_signed_perm("S_14", lambda s: (-s[0], s[1], s[2], -s[3]), (3, 2, 1, 0), (1, -1, -1, 1))

    # Check 2-copy+1-plane and 4-copy sign on charge (0, 1, 1) and (0, 1, 0)
    for n in itertools.product((0, 1), repeat=4):
        q = charge_of(n)
        if q == (0, 1, 1):
            # S_12: sign (-1)^{n0+n1} = -1, perm (1,0,3,2) preserves charge
            require(((n[0] + n[1]) & 1) == 1, "S_12 sign on 011")
            require(charge_of((n[1], n[0], n[3], n[2])) == q, "S_12 charge on 011")
            # S_13: sign (-1)^{n0+n2} = -1, perm (2,3,0,1) preserves charge
            require(((n[0] + n[2]) & 1) == 1, "S_13 sign on 011")
            require(charge_of((n[2], n[3], n[0], n[1])) == q, "S_13 charge on 011")
            # S_14: sign (-1)^{n1+n2} = +1, perm (3,2,1,0) preserves charge
            require(((n[1] + n[2]) & 1) == 0, "S_14 sign on 011")
            require(charge_of((n[3], n[2], n[1], n[0])) == q, "S_14 charge on 011")
            # rho_12 preserves charge with +1 sign
            require(charge_of((n[0], n[2], n[1], n[3])) == q, "rho_12 charge on 011")
        if q == (1, 1, 1):
            require(charge_of((n[0], n[2], n[1], n[3])) == q, "rho_12 charge on 111")
        if q == (0, 1, 0):
            require(((n[0] + n[1]) & 1) == 0, "S_12 sign on 010")
            require(charge_of((n[1], n[0], n[3], n[2])) == q, "S_12 charge on 010")

    # 4-copy projector P_G = (1/4)(1 - S_12)(1 - S_13) on z_tot = +1
    kept = []
    for z in itertools.product((-1, 1), repeat=4):
        if z[0] * z[1] * z[2] * z[3] != 1:
            continue
        s12, s13, s14 = z[0] * z[1], z[0] * z[2], z[0] * z[3]
        require(s12 * s13 == s14, "S_12 S_13 != S_14 on z_tot=+1")
        val = 1 - s12 - s13 + s14
        require(val in (0, 4), "P_G not a projector")
        if val == 4:
            kept.append(z)
    require(sorted(kept) == [(-1, 1, 1, -1), (1, -1, -1, 1)], "P_G image mismatch")

    # 2-copy H_2: U = (s1+s2)/2, V = (s1-s2)/2; S_1: (s1, s2) -> (-s1, s2)
    for s1, s2 in itertools.product((-1, 1), repeat=2):
        u, v = (s1 + s2) // 2, (s1 - s2) // 2
        up, vp = (-s1 + s2) // 2, (-s1 - s2) // 2
        require(up == -v and vp == -u, "H2 S_1 action mismatch")

    # T_{2g} triplet action under all 18 mirrors
    def make_t(a, b, c, d):
        return {frozenset((a, b)): 1, frozenset((c, d)): -1}

    t_ops = {
        "T12": make_t((1, -1, 0), (-1, 1, 0), (1, 1, 0), (-1, -1, 0)),
        "T23": make_t((0, 1, -1), (0, -1, 1), (0, 1, 1), (0, -1, -1)),
        "T31": make_t((-1, 0, 1), (1, 0, -1), (1, 0, 1), (-1, 0, -1)),
    }
    for v in all_18_normals():
        img = {
            frozenset(reflect_vec(pt, v) for pt in pair): coeff
            for pair, coeff in t_ops["T12"].items()
        }
        matched = None
        for name, op in t_ops.items():
            if img == op:
                matched = (1, name)
            elif img == {k: -c for k, c in op.items()}:
                matched = (-1, name)
        require(matched is not None, f"T12 not mapped to +-T_ij by {v}")
        if v in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)):
            require(matched == (-1, "T12"), f"wrong axial sign for {v}")
        if v in ((0, 0, 1), (0, 0, -1), (1, -1, 0), (-1, 1, 0), (1, 1, 0), (-1, -1, 0)):
            require(matched == (1, "T12"), f"wrong e3/diag sign for {v}")
        for name, op in t_ops.items():
            for pair in op:
                for pt in pair:
                    dot = abs(pt[0] * v[0] + pt[1] * v[1] + pt[2] * v[2])
                    v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
                    require(dot <= v2, "T_ij support exceeds |v|^2")

    # Full 48-element O_h left-action check: q_alpha(g^{-1} x) = s(g, alpha) q_{g.alpha}(x)
    # matches g T_alpha = s(g, alpha) T_{g.alpha} (including non-involutive 3-cycles).
    q_pairs = {"T12": (0, 1), "T23": (1, 2), "T31": (2, 0)}
    pair_to_name = {frozenset(v): k for k, v in q_pairs.items()}
    oh_count = 0
    for perm in itertools.permutations((0, 1, 2)):
        for sgns in itertools.product((-1, 1), repeat=3):
            # g maps e_j -> sgns[j] * e_{perm[j]}, so (g x)_{perm[j]} = sgns[j] * x_j
            # and (g^{-1} x)_j = sgns[j] * x_{perm[j]}.
            def act_g(pt: tuple[int, int, int], pm=perm, sg=sgns) -> tuple[int, int, int]:
                out = [0, 0, 0]
                for j in range(3):
                    out[pm[j]] = sg[j] * pt[j]
                return (out[0], out[1], out[2])

            for name, (i, j) in q_pairs.items():
                want_s = sgns[i] * sgns[j]
                want_name = pair_to_name[frozenset((perm[i], perm[j]))]
                img = {
                    frozenset(act_g(pt) for pt in pair): coeff
                    for pair, coeff in t_ops[name].items()
                }
                want_op = {k: want_s * c for k, c in t_ops[want_name].items()}
                require(img == want_op, f"O_h T2g left action mismatch for {name}, {perm}, {sgns}")
            oh_count += 1
    require(oh_count == 48, "expected 48 elements in O_h")

    return f"PASS [1] H4 algebra: 5 tau-types, {int_mono_count} interior + {bdry_mono_count} stabilizer-restricted monomials, 7 probes, 6 symmetries, 4-copy P_G, 18 T2g mirrors, 48 O_h"


# ---------------------------------------------------------------------------
# Section 2: Exact Hamiltonian folding, Boltzmann positivity, and HT expansion
# ---------------------------------------------------------------------------

def add_quad(acc: dict[frozenset, Fraction], a, b, coeff: Fraction) -> None:
    if coeff == ZERO:
        return
    key = frozenset() if a == b else frozenset((a, b))
    nv = acc.get(key, ZERO) + coeff
    if nv == ZERO:
        acc.pop(key, None)
    else:
        acc[key] = nv


def check_site_folding(lx: int, ly: int, lz: int, bad_plane_factor: bool = False) -> tuple[int, int]:
    """Symbolic exact check of site-centered H_4 Hamiltonian folding on [-lx,lx]x[-ly,ly]x[-lz,lz]."""
    verts = [
        (x, y, z)
        for x in range(-lx, lx + 1)
        for y in range(-ly, ly + 1)
        for z in range(-lz, lz + 1)
    ]
    vset = set(verts)
    lhs: dict[frozenset, Fraction] = {}
    for x, y, z in verts:
        for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            nb = (x + dx, y + dy, z + dz)
            if nb in vset:
                add_quad(lhs, (x, y, z), nb, ONE)

    def orb_tuple(p: tuple[int, int, int]):
        x, y, z = p
        return ((x, y, z), (x, -y, z), (-x, y, z), (-x, -y, z))

    qverts = [
        (x, y, z)
        for x in range(0, lx + 1)
        for y in range(0, ly + 1)
        for z in range(-lz, lz + 1)
    ]
    qset = set(qverts)
    rhs: dict[frozenset, Fraction] = {}
    qedges = 0
    for p in qverts:
        op = orb_tuple(p)
        mp = len(set(op))
        for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            q = (p[0] + dx, p[1] + dy, p[2] + dz)
            if q not in qset:
                continue
            qedges += 1
            oq = orb_tuple(q)
            mq = len(set(oq))
            m = max(mp, mq)
            # Also confirm m equals the exact Z_2^2-orbit size of the edge {p, q}
            e_orb = {frozenset((op[g], oq[g])) for g in range(4)}
            require(len(e_orb) == m, "edge orbit size != max(|O_x|, |O_y|)")
            ke = fdiv(m, 4)
            if bad_plane_factor and m == 2:
                ke = ONE
            # Expand ke * sum_{i=0}^3 u_i(p) u_i(q)
            for i in range(4):
                for a in range(4):
                    for b in range(4):
                        add_quad(rhs, op[a], oq[b], ke * QUARTER * H4_INT[i][a] * H4_INT[i][b])
    require(lhs == rhs, "site-centered Hamiltonian folding mismatch")
    return len(verts), qedges


def check_bond_folding(lx: int, ly: int, lz: int) -> tuple[int, int]:
    """Symbolic exact check of bond-centered H_4 folding on [-(lx-1),lx]x[-(ly-1),ly]x[-lz,lz]."""
    verts = [
        (x, y, z)
        for x in range(-(lx - 1), lx + 1)
        for y in range(-(ly - 1), ly + 1)
        for z in range(-lz, lz + 1)
    ]
    vset = set(verts)
    lhs: dict[frozenset, Fraction] = {}
    for x, y, z in verts:
        for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            nb = (x + dx, y + dy, z + dz)
            if nb in vset:
                add_quad(lhs, (x, y, z), nb, ONE)

    def orb_tuple(p: tuple[int, int, int]):
        x, y, z = p
        return ((x, y, z), (x, 1 - y, z), (1 - x, y, z), (1 - x, 1 - y, z))

    qverts = [
        (x, y, z)
        for x in range(1, lx + 1)
        for y in range(1, ly + 1)
        for z in range(-lz, lz + 1)
    ]
    qset = set(qverts)
    rhs: dict[frozenset, Fraction] = {}
    cross = 0
    for p in qverts:
        op = orb_tuple(p)
        for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            q = (p[0] + dx, p[1] + dy, p[2] + dz)
            if q not in qset:
                continue
            oq = orb_tuple(q)
            for i in range(4):
                for a in range(4):
                    for b in range(4):
                        add_quad(rhs, op[a], oq[b], QUARTER * H4_INT[i][a] * H4_INT[i][b])
        if p[0] == 1:
            # R_1(p) = s00 s10 + s01 s11
            add_quad(rhs, op[0], op[2], ONE)
            add_quad(rhs, op[1], op[3], ONE)
            cross += 2
        if p[1] == 1:
            # R_2(p) = s00 s01 + s10 s11
            add_quad(rhs, op[0], op[1], ONE)
            add_quad(rhs, op[2], op[3], ONE)
            cross += 2
    require(lhs == rhs, "bond-centered Hamiltonian folding mismatch")
    return len(verts), cross


def check_replica_folding() -> None:
    """Symbolic exact check of 2-copy + 1-plane and 4-copy H_4 Hamiltonian folding."""
    # 2-copy + 1-plane on [-2, 2] x [-1, 1]
    verts = [(x, y) for x in range(-2, 3) for y in range(-1, 2)]
    vset = set(verts)
    lhs: dict[frozenset, Fraction] = {}
    for rep in (0, 1):
        for x, y in verts:
            for dx, dy in ((1, 0), (0, 1)):
                nb = (x + dx, y + dy)
                if nb in vset:
                    add_quad(lhs, (rep, x, y), (rep, nb[0], nb[1]), ONE)
    qverts = [(x, y) for x in range(0, 3) for y in range(-1, 2)]
    qset = set(qverts)

    def orb2(p):
        x, y = p
        return ((0, x, y), (0, -x, y), (1, x, y), (1, -x, y))

    rhs: dict[frozenset, Fraction] = {}
    for p in qverts:
        op = orb2(p)
        for dx, dy in ((1, 0), (0, 1)):
            q = (p[0] + dx, p[1] + dy)
            if q not in qset:
                continue
            oq = orb2(q)
            m = max(len(set(op)), len(set(oq)))
            ke = fdiv(m, 4)
            for i in range(4):
                for a in range(4):
                    for b in range(4):
                        add_quad(rhs, op[a], oq[b], ke * QUARTER * H4_INT[i][a] * H4_INT[i][b])
    require(lhs == rhs, "2-copy + 1-plane folding mismatch")

    # 4-copy on a single edge (x, y)
    lhs4: dict[frozenset, Fraction] = {}
    rhs4: dict[frozenset, Fraction] = {}
    for r in range(4):
        add_quad(lhs4, (r, 0), (r, 1), ONE)
    for i in range(4):
        for a in range(4):
            for b in range(4):
                add_quad(rhs4, (a, 0), (b, 1), QUARTER * H4_INT[i][a] * H4_INT[i][b])
    require(lhs4 == rhs4, "4-copy folding mismatch")


def cosh_tanh_exp2(k: int) -> tuple[Fraction, Fraction]:
    """Exact (cosh(k beta), tanh(k beta)) for exp(beta) = 2 and integer k >= 0."""
    require(k >= 0, "negative k in cosh_tanh_exp2")
    ek = 1 << k
    ch = fdiv(ek * ek + 1, 2 * ek)
    th = fdiv(ek * ek - 1, ek * ek + 1)
    return ch, th


def check_boltzmann_and_ht() -> tuple[int, int]:
    """Exact rational Boltzmann check on [-1,1]^2 (9 spins) and [0, 1]^2 x {0, 1, 2, 3} (16 spins, 28 edges) at exp(beta)=2."""
    # 1. Site-centered [-1, 1]^2: 9 spins, 12 edges, 4 quotient sites
    verts = [(x, y) for x in (-1, 0, 1) for y in (-1, 0, 1)]
    vidx = {v: i for i, v in enumerate(verts)}
    edges = []
    for x, y in verts:
        for dx, dy in ((1, 0), (0, 1)):
            if (x + dx, y + dy) in vidx:
                edges.append((vidx[(x, y)], vidx[(x + dx, y + dy)]))
    require(len(edges) == 12, "expected 12 edges on 3x3")

    qverts = [(0, 0), (1, 0), (0, 1), (1, 1)]
    qorbs = [
        (vidx[(x, y)], vidx[(x, -y)], vidx[(-x, y)], vidx[(-x, -y)])
        for (x, y) in qverts
    ]
    # Active (q_idx, color) variables (9 total: 1 + 2 + 2 + 4)
    uvars = [(0, 0), (1, 0), (1, 1), (2, 0), (2, 2), (3, 0), (3, 1), (3, 2), (3, 3)]

    # Group all 512 states by tau configuration (1 * 2 * 2 * 5 = 20 tau configs)
    tau_states: dict[tuple, list[tuple[Fraction, tuple[int, ...]]]] = {}
    for mask in range(1 << 9):
        s = tuple(1 if (mask >> i) & 1 else -1 for i in range(9))
        h_val = sum(s[a] * s[b] for a, b in edges)
        w = Fraction(1 << h_val, 1) if h_val >= 0 else Fraction(1, 1 << (-h_val))
        us = [apply_h4((s[o[0]], s[o[1]], s[o[2]], s[o[3]])) for o in qorbs]
        tau = tuple(tuple(abs(c) for c in u) for u in us)
        uvec = tuple(us[qi][ci] for qi, ci in uvars)
        tau_states.setdefault(tau, []).append((w, uvec))
    require(len(tau_states) == 20, "expected 20 tau configs on 3x3")

    # Check ALL 2^9 = 512 squarefree monomials on ALL 20 tau configs (10240 checks)
    # and compare every one against the exact 4-color HT expansion.
    qedges = [
        (0, 1, 2),  # (0,0)-(1,0), m=2
        (0, 2, 2),  # (0,0)-(0,1), m=2
        (1, 3, 4),  # (1,0)-(1,1), m=4
        (2, 3, 4),  # (0,1)-(1,1), m=4
    ]
    # Precompute HT sum per (tau, source_mask)
    ht_checked = 0
    for tau, st_list in tau_states.items():
        # Brute-force sums for all 512 squarefree monomials
        bf = [ZERO] * 512
        for w, uvec in st_list:
            # Fast subset product table
            prods = [1] * 512
            for bit in range(9):
                val = uvec[bit]
                step = 1 << bit
                for m in range(step):
                    prods[m | step] = prods[m] * val
            for m in range(512):
                if prods[m] != 0:
                    bf[m] += w * prods[m]
        for m in range(512):
            require(bf[m] >= ZERO, "negative tau-conditioned monomial on 3x3")

        # 4-color HT expansion for this tau
        active_ec = []
        pref = ONE
        for qi in range(4):
            pref *= 8 if tau[qi] == (1, 1, 1, 1) else 2
        for a, b, m_orb in qedges:
            for c in range(4):
                num = m_orb * tau[a][c] * tau[b][c]
                require(num % 4 == 0, "J_{e,i} not integer multiple of beta")
                k = num // 4
                if k > 0:
                    ch, th = cosh_tanh_exp2(k)
                    pref *= ch
                    active_ec.append((a, b, c, th))
        # Accumulate HT weights indexed by parity tuple at each of 4 sites (16 bits)
        ht_by_par: dict[int, Fraction] = {}
        n_ec = len(active_ec)
        for emask in range(1 << n_ec):
            wt = pref
            par = 0
            for idx in range(n_ec):
                if (emask >> idx) & 1:
                    a, b, c, th = active_ec[idx]
                    wt *= th
                    par ^= 1 << (4 * a + c)
                    par ^= 1 << (4 * b + c)
            ht_by_par[par] = ht_by_par.get(par, ZERO) + wt

        for m in range(512):
            src_par = 0
            src_fac = 1
            for bit in range(9):
                if (m >> bit) & 1:
                    qi, ci = uvars[bit]
                    src_fac *= tau[qi][ci]
                    src_par ^= 1 << (4 * qi + ci)
            if src_fac == 0:
                ht_val = ZERO
            else:
                ht_val = ht_by_par.get(src_par, ZERO)
                if tau[3] == (1, 1, 1, 1):
                    ht_val += ht_by_par.get(src_par ^ (0xF << 12), ZERO)
                ht_val *= src_fac
            require(ht_val == bf[m], "4-color HT expansion disagrees with brute force")
            ht_checked += 1

    # 2. Bond-centered [0, 1]^2 x {0, 1, 2, 3} (16 spins, 28 edges): verify lattice
    # symmetry-averaging <u_A, tau_{R e_3} rho_3 u_A> <= 8 <u_bar_A, tau_{R e_3} u_bar_A>
    # (note rho_12 commutes with the z-shift while local rho_3 does not, so the lattice
    # factor is 8, whereas in radial quantization both commute with D and iota, giving 4).
    # Evaluated exactly via a 16x16 layer transfer matrix with integer weights 2^{h+4}.
    # Layer index s in 0..15 encodes (s00, s01, s10, s11) at (1,1), (1,0), (0,1), (0,0).
    sigs16 = list(itertools.product((-1, 1), repeat=4))
    u16 = [apply_h4(s) for s in sigs16]
    # Intra-layer weight: 4 edges (00-01, 00-10, 11-01, 11-10), weight = 2^{h+4} (exact int)
    w_in = [
        1 << (s[0] * s[1] + s[0] * s[2] + s[3] * s[1] + s[3] * s[2] + 4)
        for s in sigs16
    ]
    # Inter-layer weight: 4 edges, weight = 2^{h+4}
    w_tr = [
        [1 << (sum(a[k] * b[k] for k in range(4)) + 4) for b in sigs16]
        for a in sigs16
    ]
    # Two-layer half-state (z=0, z=1) -> 256 states, coupled via w_tr[s1][s2] to (z=2, z=3).
    # Test all 16*16 = 256 squarefree u-monomials u_A = u(z=0)^e0 * u(z=1)^e1.
    # Local rho_3 swaps (e0, e1) -> (e1, e0); rho_12 swaps color 1 <-> 2.
    def swap12(e: int) -> int:
        return (e & 0b1001) | ((e & 0b0010) << 1) | ((e & 0b0100) >> 1)

    def mono_val(u: tuple[int, int, int, int], e: int) -> int:
        p = 1
        for i in range(4):
            if (e >> i) & 1:
                p *= u[i]
        return p

    # Precompute boundary vector v[e0, e1][s1] = sum_{s0} w_in[s0] w_tr[s0][s1] w_in[s1] u(s0)^e0 u(s1)^e1
    bvec: dict[tuple[int, int], list[int]] = {}
    for e0 in range(16):
        for e1 in range(16):
            vec = [0] * 16
            for s1 in range(16):
                m1 = w_in[s1] * mono_val(u16[s1], e1)
                if m1 == 0:
                    continue
                acc = 0
                for s0 in range(16):
                    acc += w_in[s0] * w_tr[s0][s1] * mono_val(u16[s0], e0)
                vec[s1] = m1 * acc
            bvec[(e0, e1)] = vec

    def pair_rp(a: tuple[int, int], b: tuple[int, int]) -> int:
        va, vb = bvec[a], bvec[b]
        return sum(va[i] * w_tr[i][j] * vb[j] for i in range(16) for j in range(16))

    sym_checked = 0
    for e0 in range(16):
        for e1 in range(16):
            a = (e0, e1)
            orb = [a, (e1, e0), (swap12(e0), swap12(e1)), (swap12(e1), swap12(e0))]
            diag = pair_rp(a, a)
            for ga in orb:
                require(pair_rp(a, ga) >= 0, "negative <u_A, g u_A> on 2x2x4")
            # 16 * <u_bar, u_bar> = sum_{g, h} <g u_A, h u_A> >= 2 * <u_A, u_A>
            # because rho_12 preserves the pairing and all 16 terms are nonnegative.
            for g in orb:
                for h in orb:
                    require(pair_rp(g, h) >= 0, "negative <g u_A, h u_A> on 2x2x4")
            require(pair_rp(orb[2], orb[2]) == diag, "rho_12 invariance mismatch on 2x2x4")
            bar16 = sum(pair_rp(g, h) for g in orb for h in orb)
            require(bar16 >= 2 * diag, "lattice symmetry-averaging factor-8 bound failed")
            # Also check rho_12-only averaging gives factor 2:
            bar4_12 = pair_rp(a, a) + pair_rp(a, orb[2]) + pair_rp(orb[2], a) + pair_rp(orb[2], orb[2])
            require(bar4_12 >= 2 * diag, "rho_12 factor-2 bound failed")
            require(bar16 >= bar4_12, "rho_3 factor-4 step in factor-8 bound failed")
            sym_checked += 1

    return ht_checked, sym_checked


def check_section_2() -> str:
    nv_s, qe_s = check_site_folding(2, 2, 1)
    nv_b, cr_b = check_bond_folding(2, 2, 1)
    check_replica_folding()
    ht_n, sym_n = check_boltzmann_and_ht()
    return (
        f"PASS [2] Folding & HT: site {nv_s} spins ({qe_s} q-edges), bond {nv_b} spins ({cr_b} cross-edges), "
        f"2-copy+1-plane & 4-copy, {ht_n} exact 3x3 tau-HT checks, {sym_n} 2x2x4 factor-8 checks"
    )


# ---------------------------------------------------------------------------
# Section 3: 4-color parity surgery on Q_s^+ (s = 2, 3)
# ---------------------------------------------------------------------------

def run_surgery_box(s: int, n_cases: int, wrong_charge: bool = False) -> tuple[int, int, int, int]:
    """Verify the exact 4-color parity surgery map on Q_s^+ = {0..s}^2 x {-s..s}."""
    qbox = {
        (x, y, z)
        for x in range(0, s + 1)
        for y in range(0, s + 1)
        for z in range(-s, s + 1)
    }
    qint = {p for p in qbox if p[0] >= 1 and p[1] >= 1}
    root = (1, 1, 0)
    bridge = (1, 0, 0)
    require(root in qint and bridge in qbox, "root or bridge missing")

    def in_lambda_plus(p: tuple[int, int, int]) -> bool:
        return p[0] >= 0 and p[1] >= 0

    def orb_size(p: tuple[int, int, int]) -> int:
        return (2 if p[0] >= 1 else 1) * (2 if p[1] >= 1 else 1)

    def allowed_taus(p: tuple[int, int, int]) -> list[tuple[int, int, int, int]]:
        if p[0] >= 1 and p[1] >= 1:
            return [(2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 2, 0), (0, 0, 0, 2), (1, 1, 1, 1)]
        if p[0] == 0 and p[1] >= 1:
            return [(2, 0, 0, 0), (0, 0, 2, 0)]
        if p[0] >= 1 and p[1] == 0:
            return [(2, 0, 0, 0), (0, 2, 0, 0)]
        return [(2, 0, 0, 0)]

    dirs = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
    e_int_set: set[tuple[tuple[int, int, int], tuple[int, int, int]]] = set()
    e_bdry: list[tuple[tuple[int, int, int], tuple[int, int, int]]] = []
    for p in sorted(qbox):
        for dx, dy, dz in dirs:
            nb = (p[0] + dx, p[1] + dy, p[2] + dz)
            if not in_lambda_plus(nb):
                continue
            if nb in qbox:
                if p < nb:
                    e_int_set.add((p, nb))
            else:
                e_bdry.append((p, nb))
    e_int = sorted(e_int_set)

    # Verify (1, 0, 0) has zero boundary edges
    require(all(p != bridge for p, _ in e_bdry), "bridge (1,0,0) has a boundary edge")
    # Verify axis boundary edges occur only at (0, 0, +-s)
    axis_bdry = sorted(p for p, _ in e_bdry if p[0] == 0 and p[1] == 0)
    require(axis_bdry == [(0, 0, -s), (0, 0, s)], "unexpected axis boundary sites")

    # Verify disjointness of Q_s^+ and Q_s^+ + R e_3 and their boundary edges at R = 2s + 2
    r_sep = 2 * s + 2
    qbox2 = {(x, y, z + r_sep) for (x, y, z) in qbox}
    require(qbox.isdisjoint(qbox2), "boxes overlap at R=2s+2")
    eb1 = {frozenset((p, q)) for p, q in e_bdry}
    eb2 = {
        frozenset(((p[0], p[1], p[2] + r_sep), (q[0], q[1], q[2] + r_sep)))
        for p, q in e_bdry
    }
    require(eb1.isdisjoint(eb2), "boundary edge sets overlap at R=2s+2")

    # Verify mu(tau_x) <= mu(tau'_x), tau_{x,i} <= 2, sum_i J_{e,i}(tau) <= 4 beta,
    # active J_{e,i}(tau') >= beta, and the exact worst-case per-edge weight-ratio
    # bound at exp(beta) = 2: (e^beta / tanh beta)^4 = (10/3)^4.
    def mu_of(t: tuple[int, int, int, int]) -> int:
        return 8 if t == (1, 1, 1, 1) else 2

    def map_tau(x: tuple[int, int, int], t: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        if x in qint:
            return (1, 1, 1, 1)
        if x == bridge:
            return (2, 0, 0, 0)
        return t

    for x in qbox:
        for tx in allowed_taus(x):
            txp = map_tau(x, tx)
            require(txp in allowed_taus(x), "mapped tau' not admissible")
            require(mu_of(tx) <= mu_of(txp), "mu(tau_x) > mu(tau'_x)")
            require(all(0 <= v <= 2 for v in tx), "tau entry out of [0, 2]")

    ct = [cosh_tanh_exp2(k) for k in range(5)]
    for k in range(5):
        require(ZERO <= ct[k][1] < ONE, "tanh(k beta) out of [0, 1)")
        if k >= 1:
            require(ct[k][1] > ZERO, "tanh(k beta) not positive")
    edge_ub = fdiv(2, ct[1][1]) ** 4
    require(edge_ub == Fraction(10, 3) ** 4, "expected (e^beta / tanh beta)^4 = (10/3)^4")

    for p, q in e_int + e_bdry:
        m = max(orb_size(p), orb_size(q))
        for tp in allowed_taus(p):
            tpp = map_tau(p, tp)
            for tq in allowed_taus(q):
                tqp = map_tau(q, tq)
                sum_k = 0
                num_w = ONE
                den_w = ONE
                for c in range(4):
                    num = m * tp[c] * tq[c]
                    require(num % 4 == 0, "non-integer J/beta")
                    k = num // 4
                    require(k <= 4, "J exceeds 4 beta")
                    if k > 0:
                        require(k >= 1, "active J below beta")
                    sum_k += k
                    # Worst case over eta_c in {0, 1}: tanh(k beta)^{eta_c} <= 1.
                    num_w *= ct[k][0]
                    num_p = m * tpp[c] * tqp[c]
                    require(num_p % 4 == 0, "non-integer J'/beta")
                    kp = num_p // 4
                    require(kp <= 4, "J' exceeds 4 beta")
                    # Worst case over admissible eta'_c: eta'_c = 1 whenever kp > 0.
                    den_w *= ct[kp][0]
                    if kp > 0:
                        require(kp >= 1, "active J' below beta")
                        den_w *= ct[kp][1]
                require(sum_k <= 4, "sum_c J_{e,c} exceeds 4 beta")
                require(fdiv(num_w, den_w) <= edge_ub, "per-edge surgery weight ratio exceeds (10/3)^4")

    # Build BFS spanning tree of Q_s^circ rooted at p = (1, 1, 0)
    parent: dict[tuple[int, int, int], tuple[int, int, int]] = {}
    order = [root]
    dq = deque([root])
    while dq:
        cur = dq.popleft()
        for dx, dy, dz in dirs:
            nb = (cur[0] + dx, cur[1] + dy, cur[2] + dz)
            if nb in qint and nb != root and nb not in parent:
                parent[nb] = cur
                order.append(nb)
                dq.append(nb)
    require(len(order) == len(qint), "Q_s^circ not connected")

    probes = {
        (1, 0, 0): (1, 0, 0, 0),
        (1, 1, 0): (0, 1, 0, 0),
        (1, 0, 1): (0, 0, 1, 0),
        (1, 1, 1): (0, 0, 0, 1),
        (0, 1, 0): (1, 1, 0, 0),
        (0, 0, 1): (1, 0, 1, 0),
        (0, 1, 1): (0, 1, 1, 0),
    }
    q_list = list(probes.keys())

    # Deterministic integer LCG (no float, no random module)
    state = 123456789 + 997 * s

    def next_int(mod: int) -> int:
        nonlocal state
        state = (6364136223846793005 * state + 1442695040888963407) & ((1 << 64) - 1)
        return (state >> 16) % mod

    def ekey(a, b):
        return (a, b) if a < b else (b, a)

    ext_sites = sorted({q for _, q in e_bdry})
    for case in range(n_cases):
        # Assign random valid tau on qbox and ext_sites
        tau = {p: allowed_taus(p)[next_int(len(allowed_taus(p)))] for p in sorted(qbox)}
        for q in ext_sites:
            tau[q] = allowed_taus(q)[next_int(len(allowed_taus(q)))]
        # Assign random valid boundary edge parities eta_bdry
        eta_bdry: dict[tuple, list[int]] = {}
        bdry_sum = [0, 0, 0, 0]
        for p, q in e_bdry:
            vec = [0, 0, 0, 0]
            for c in range(4):
                if tau[p][c] > 0 and tau[q][c] > 0:
                    vec[c] = next_int(2)
                    bdry_sum[c] ^= vec[c]
            eta_bdry[(p, q)] = vec
        # Ensure original source charge q matches bdry_sum (mod (1,1,1,1));
        # if bdry_sum has charge (0,0,0), flip one interior boundary edge so all 7 nonzero charges occur.
        q_target = q_list[case % 7]
        if charge_of(tuple(bdry_sum)) != q_target:
            # Force one interior boundary edge (s, s, 0) -> (s+1, s, 0) to be active and adjust
            p0, q0 = (s, s, 0), (s + 1, s, 0)
            tau[p0] = (1, 1, 1, 1)
            tau[q0] = (1, 1, 1, 1)
            cur_q = charge_of(tuple(bdry_sum))
            diff_q = (cur_q[0] ^ q_target[0], cur_q[1] ^ q_target[1], cur_q[2] ^ q_target[2])
            if diff_q != (0, 0, 0):
                delta = probes[diff_q]
                for c in range(4):
                    eta_bdry[(p0, q0)][c] ^= delta[c]
                    bdry_sum[c] ^= delta[c]
        require(charge_of(tuple(bdry_sum)) == q_target, "failed to set boundary charge")

        # Also test that we sometimes add (1,1,1,1) to bdry_sum (representing odd # of (1,1,1,1) sites)
        if case & 1:
            p0, q0 = (s, s, 0), (s + 1, s, 0)
            tau[p0] = (1, 1, 1, 1)
            tau[q0] = (1, 1, 1, 1)
            for c in range(4):
                eta_bdry[(p0, q0)][c] ^= 1
                bdry_sum[c] ^= 1

        # Perform surgery: define tau'
        taup = dict(tau)
        for p in qint:
            taup[p] = (1, 1, 1, 1)
        taup[bridge] = (2, 0, 0, 0)

        # Initialize internal eta' = 0 and boundary-induced parity at each site in qbox
        etap: dict[tuple, list[int]] = {e: [0, 0, 0, 0] for e in e_int}
        deg = {p: [0, 0, 0, 0] for p in qbox}
        for (p, q), vec in eta_bdry.items():
            for c in range(4):
                if vec[c]:
                    require(taup[p][c] > 0 and taup[q][c] > 0, "boundary edge deactivated")
                    deg[p][c] ^= 1

        def set_edge(a, b, c: int, val: int) -> None:
            if val == 0:
                return
            ek = ekey(a, b)
            require(ek in etap and etap[ek][c] == 0, "edge overwritten in surgery")
            require(taup[a][c] > 0 and taup[b][c] > 0, "inactive internal edge used")
            etap[ek][c] = 1
            deg[a][c] ^= 1
            deg[b][c] ^= 1

        # Step A: axis -> (0,0,0) -> (1,0,0) -> (1,1,0)
        r_pos = deg[(0, 0, s)][0]
        for z in range(s, 0, -1):
            set_edge((0, 0, z), (0, 0, z - 1), 0, r_pos)
        r_neg = deg[(0, 0, -s)][0]
        for z in range(-s, 0):
            set_edge((0, 0, z), (0, 0, z + 1), 0, r_neg)
        r_zero = deg[(0, 0, 0)][0]
        set_edge((0, 0, 0), bridge, 0, r_zero)
        set_edge(bridge, root, 0, r_zero)

        # Step B: other plane sites -> Q_s^circ
        for p in sorted(qbox):
            if p[0] == 0 and p[1] >= 1:
                b = taup[p].index(2)
                set_edge(p, (1, p[1], p[2]), b, deg[p][b])
            elif p[0] >= 1 and p[1] == 0 and p != bridge:
                b = taup[p].index(2)
                set_edge(p, (p[0], 1, p[2]), b, deg[p][b])

        # Step C: spanning tree of Q_s^circ from leaves inward to root
        for p in reversed(order):
            if p == root:
                continue
            par = parent[p]
            for c in range(4):
                set_edge(p, par, c, deg[p][c])

        # Add canonical probe at root
        q_use = q_list[(case + 1) % 7] if wrong_charge else q_target
        probe = probes[q_use]
        for c in range(4):
            deg[root][c] ^= probe[c]

        # Verify every site in qbox
        for p in qbox:
            dp = tuple(deg[p])
            if p == root:
                require(dp in ((0, 0, 0, 0), (1, 1, 1, 1)), "surgery root parity invalid")
            else:
                require(dp == (0, 0, 0, 0), f"surgery non-root parity nonzero at {p}")

    # Verify closed-form box and edge counts used in Theorem 3.3
    require(len(qbox) == (s + 1) ** 2 * (2 * s + 1), "|Q_s^+| formula mismatch")
    require(len(qint) == s * s * (2 * s + 1), "|Q_s^circ| formula mismatch")
    require(len(e_int) == 2 * s * (s + 1) * (3 * s + 2), "|E(Q_s^+)| formula mismatch")
    require(len(e_bdry) == 2 * (s + 1) * (3 * s + 2), "|dE(Q_s^+)| formula mismatch")
    require(len(e_int) + len(e_bdry) == 2 * (s + 1) ** 2 * (3 * s + 2), "M_s formula mismatch")
    require(4 * (len(e_int) + len(e_bdry)) == 8 * (s + 1) ** 2 * (3 * s + 2), "4 M_s formula mismatch")
    return len(qbox), len(qint), len(e_int), len(e_bdry)


def check_section_3() -> str:
    c2 = run_surgery_box(2, 350)
    c3 = run_surgery_box(3, 350)
    return (
        f"PASS [3] 4-color surgery: Q_2^+ (|V|={c2[0]}, |V^o|={c2[1]}, |E|={c2[2]}, |dE|={c2[3]}, 350 cases), "
        f"Q_3^+ (|V|={c3[0]}, |V^o|={c3[1]}, |E|={c3[2]}, |dE|={c3[3]}, 350 cases)"
    )


# ---------------------------------------------------------------------------
# Section 4: Difference identities, explicit lattice constants, IR bound, cones
# ---------------------------------------------------------------------------

def check_ir_torus_l4(use_half_factor: bool = False) -> None:
    """Exact check of F_hat(pi) <= 1/(beta E(pi)) on 1D torus Z/4Z at exp(2 beta) = 3.

    Here tanh(beta) = (3 - 1)/(3 + 1) = 1/2, beta = (1/2) log 3, E(pi) = 4.
    Using log 3 = 2 * sum_{k>=0} (1/2)^{2k+1} / (2k+1):
      lower bound: 2 * (1/2 + 1/24) = 13/12  => beta > 13/24
      upper bound: 2 * (1/2 + (1/24)/(1 - 1/4)) = 10/9 => beta < 5/9.
    """
    t = HALF
    z = ONE + t ** 4
    g1 = fdiv(t + t ** 3, z)
    g2 = fdiv(2 * t ** 2, z)
    fhat_pi = ONE - 2 * g1 + g2
    # Cross-check by brute force over 16 states with weight 3^{#same}
    num = 0
    den = 0
    for s in itertools.product((-1, 1), repeat=4):
        same = sum(1 for i in range(4) if s[i] == s[(i + 1) % 4])
        w = 3 ** same
        den += w
        num += w * s[0] * (s[0] - s[1] + s[2] - s[3])
    require(fdiv(num, den) == fhat_pi, "L=4 torus brute-force mismatch")
    require(fhat_pi == Fraction(5, 17), "expected F_hat(pi) = 5/17")
    e_pi = 4
    if use_half_factor:
        # 1 / (2 beta E(pi)) < 1 / (2 * (13/24) * 4) = 3/13 < 5/17
        ub = fdiv(1, 2 * Fraction(13, 24) * e_pi)
        require(fhat_pi <= ub, "1/(2 beta E(pi)) violated on L=4 torus")
    else:
        # 1 / (beta E(pi)) > 1 / ((5/9) * 4) = 9/20 > 5/17
        lb = fdiv(1, Fraction(5, 9) * e_pi)
        require(fhat_pi <= lb, "1/(beta E(pi)) violated on L=4 torus")


def check_section_4() -> str:
    # 1. Exact sparse-dict identity for D_{2 e_1}
    def shift_add(d: dict[tuple[int, int, int], Fraction], x, c: Fraction | int) -> None:
        fc = Fraction(c)
        nv = d.get(x, ZERO) + fc
        if nv == ZERO:
            d.pop(x, None)
        else:
            d[x] = nv

    def vadd(a, b, s: int = 1):
        return (a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2])

    def d2(center, w, scale: Fraction | int = 1) -> dict[tuple[int, int, int], Fraction]:
        out: dict[tuple[int, int, int], Fraction] = {}
        shift_add(out, vadd(center, w, 1), scale)
        shift_add(out, vadd(center, w, -1), scale)
        shift_add(out, center, -2 * Fraction(scale))
        return out

    def merge(*ds):
        out: dict[tuple[int, int, int], Fraction] = {}
        for d in ds:
            for k, v in d.items():
                shift_add(out, k, v)
        return out

    e1, e2, e3 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    vp, vm = (1, 0, 1), (-1, 0, 1)
    origin = (0, 0, 0)
    lhs = d2(origin, (2, 0, 0))
    rhs = merge(
        d2(vp, vm, 1),
        d2(vadd(origin, vp, -1), vm, 1),
        d2(origin, vp, 2),
        d2(e3, e3, -1),
        d2(vadd(origin, e3, -1), e3, -1),
        d2(origin, e3, -2),
    )
    require(lhs == rhs, "D_{2e1} identity mismatch")

    # 2. <u_3(p), tau_{R e_3} u_3(p)> = (1/4) D_{2e1} D_{2e2} G(R e_3)
    u3_pts = [((1, 1, 0), -HALF), ((1, -1, 0), HALF), ((-1, 1, 0), HALF), ((-1, -1, 0), -HALF)]
    corr: dict[tuple[int, int, int], Fraction] = {}
    for x, cx in u3_pts:
        for y, cy in u3_pts:
            shift_add(corr, vadd(y, x, -1), cx * cy)
    dd: dict[tuple[int, int, int], Fraction] = {}
    for k1, c1 in d2(origin, (2, 0, 0)).items():
        for k2, c2 in d2(k1, (0, 2, 0), c1 * QUARTER).items():
            shift_add(dd, k2, c2)
    require(corr == dd, "u_3 fourth-difference identity mismatch")

    # 3. <u_0 u_1, tau_{R e_3} (u_0 u_1)> = -(1/4) D_{2e1} Cov(F, tau F)
    m_pts = [(e1, HALF), ((-1, 0, 0), -HALF)]
    mcorr: dict[tuple[int, int, int], Fraction] = {}
    for x, cx in m_pts:
        for y, cy in m_pts:
            shift_add(mcorr, vadd(y, x, -1), cx * cy)
    require(mcorr == d2(origin, (2, 0, 0), -QUARTER), "u_0 u_1 second-difference mismatch")

    # 4. Explicit constants for R >= 32 (180), R >= 160 (291600), and R^{-5} bound
    # Verify exact floor inequalities for R in [32, 1000] (plus algebraic thresholds:
    # j_diag = floor(floor((R-2)/2)/4) >= (R-9)/8 >= R/12 for R >= 27;
    # ceil(a/2) >= (R-3)/4 >= R/5 for R >= 15;
    # j_ax = floor(floor((R-2)/2)/2) >= (R-5)/4 >= R/6 for R >= 15).
    for r in range(32, 1001):
        a = (r - 2) // 2
        jd = a // 4
        ja = a // 2
        require(8 * jd >= r - 9 and 12 * jd >= r and jd >= 1, f"j_diag failed at R={r}")
        require(4 * ja >= r - 5 and 6 * ja >= r and ja >= 1, f"j_ax failed at R={r}")
        require(a - 2 * jd >= r // 5, f"diag mirror dist failed at R={r}")
        require(2 * (a - ja) >= r // 5, f"axial mirror dist failed at R={r}")
        # (1 + 1/j)^j >= 2 for j >= 1, so t^j (1-t) <= 1/(2j)
        bound = 4 * fdiv(1, 4 * jd * jd) + 4 * fdiv(1, 4 * ja * ja)
        require(bound <= fdiv(180, r * r), f"180 bound failed at R={r}")
    require(4 * 36 + 4 * 9 == 180, "180 arithmetic mismatch")
    require(fdiv(180 * 180 * 36, 4) == 291600, "291600 arithmetic mismatch")
    for r in range(160, 1001):
        m = r // 5
        require(m >= 32 and 6 * m >= r and m // 5 == r // 25, f"two-step failed at R={r}")
        k = r // 25
        require(k >= 6 and 30 * k >= r, f"k=floor(R/25) >= R/30 failed at R={r}")
    # Algebraic check: for R >= 160, k = floor(R/25) >= 6, R <= 25k + 24 <= 29k < 30k.
    # For R >= 160: 291600 * 66 * 29 = 558122400; and for 1 <= R < 160: |u_3| <= 2,
    # <u_3, tau u_3> <= 4 <= 4 * 159^5 / R^5 = 406486019196 / R^5 (keep 291600*66*29 for R >= 160).
    c_r5_160 = 291600 * 66 * 29
    require(c_r5_160 == 558122400, "c_r5_160 mismatch")
    # Also check R <= 29 * floor(R/25) for R in [160, 1000] (explicit R >= 160 constant).
    for r in range(160, 1001):
        k = r // 25
        require(29 * k >= r, f"29*floor(R/25) < R at R={r}")

    # 5. Forward-difference bound for L = x . v >= 40: (6 j l / L)^j M(floor(L/5))
    for lv in range(40, 1001):
        a = lv // 2
        for v2 in (1, 2):
            rr = a // (2 * v2)
            require(rr >= 5 and 6 * (2 * rr) >= lv, f"2r < L/6 at L={lv}, v2={v2}")
            rem = a - rr * v2
            require(rem >= 2, f"delay < 2 at L={lv}")
            mdist = (2 * rem) // v2
            require(mdist >= lv // 5, f"mdist < L/5 at L={lv}, v2={v2}")

    # 6. IR bound constants: pi < 22/7 => pi^2 < 10; 1/2 + 10/32 < 1; 6 * 11 = 66
    pi_ub = Fraction(22, 7)
    require(pi_ub * pi_ub < 10, "pi^2 < 10 failed")
    require(HALF + fdiv(pi_ub * pi_ub, 32) < ONE, "IR prefactor < 1 failed")
    require(6 * 11 == 66, "IR constant 66 mismatch")
    for m in range(6, 501):
        rr = m // 6
        require(rr >= 1 and 11 * rr >= m, f"floor(m/6) < m/11 at m={m}")
    # Also check L=4 torus IR bound
    check_ir_torus_l4(use_half_factor=False)

    # 7. 24-cone bases: det = +-1 and max |p . b_m| >= ||p||_inf / 2
    n_cones = 0
    for i in range(3):
        others = [k for k in range(3) if k != i]
        for s in itertools.product((-1, 1), repeat=3):
            b1 = [0, 0, 0]; b1[i] = s[i]
            b2 = list(b1); b2[others[0]] = s[others[0]]
            b3 = list(b1); b3[others[1]] = s[others[1]]
            det = (
                b1[0] * (b2[1] * b3[2] - b2[2] * b3[1])
                - b1[1] * (b2[0] * b3[2] - b2[2] * b3[0])
                + b1[2] * (b2[0] * b3[1] - b2[1] * b3[0])
            )
            require(abs(det) == 1, "cone basis not unimodular")
            # Exact inverse B^{-1} = det * adj(B) for B with rows b1, b2, b3.
            # Since p = B^{-1} (B p), row l^1 norm <= 2 gives max_m |p . b_m| >= ||p||_inf / 2.
            bmat = [b1, b2, b3]
            binv = [
                [
                    det * (
                        bmat[(c + 1) % 3][(r + 1) % 3] * bmat[(c + 2) % 3][(r + 2) % 3]
                        - bmat[(c + 1) % 3][(r + 2) % 3] * bmat[(c + 2) % 3][(r + 1) % 3]
                    )
                    for c in range(3)
                ]
                for r in range(3)
            ]
            for r in range(3):
                for c in range(3):
                    entry = sum(binv[r][k] * bmat[k][c] for k in range(3))
                    require(entry == (1 if r == c else 0), "cone B^{-1} mismatch")
                require(sum(abs(x) for x in binv[r]) <= 2, "cone B^{-1} row l1 norm > 2")
            n_cones += 1
    require(n_cones == 24, "expected 24 cones")
    require(Fraction(1, 3) > Fraction(1, 4), "1/sqrt(3) > 1/2 failed")

    # 8. Discrete Leibniz rule for Delta^4 (g f)(0) as exact polynomial in g[0..4], f[0..4]
    def binom(n: int, k: int) -> int:
        res = 1
        for j in range(1, k + 1):
            res = (res * (n - k + j)) // j
        return res
    g = [p_var(i, 10) for i in range(5)]
    f = [p_var(5 + i, 10) for i in range(5)]

    def fdiff(seq, start: int, order: int):
        out: dict[tuple[int, ...], Fraction] = {}
        for k in range(order + 1):
            sgn = 1 if (order - k) % 2 == 0 else -1
            out = p_add(out, seq[start + k], sgn * binom(order, k))
        return out

    gf = [p_mul(g[i], f[i]) for i in range(5)]
    leib_lhs = fdiff(gf, 0, 4)
    leib_rhs: dict[tuple[int, ...], Fraction] = {}
    for r in range(5):
        leib_rhs = p_add(leib_rhs, p_mul(fdiff(g, r, 4 - r), fdiff(f, 0, r)), binom(4, r))
    require(leib_lhs == leib_rhs, "discrete Leibniz rule mismatch")

    # 9. Once-subtracted Stieltjes rescaling identity in Q[Z, A, s] (A = e^{2w}):
    # (1 - A Z)(A + s) - (1 - A)(A Z + s) == A (1 - Z)(1 + s)
    zv, av, sv = p_var(0, 3), p_var(1, 3), p_var(2, 3)
    one3 = p_const(1, 3)
    st_lhs = p_add(
        p_mul(p_add(one3, p_mul(av, zv), -1), p_add(av, sv)),
        p_mul(p_add(one3, av, -1), p_add(p_mul(av, zv), sv)),
        -1,
    )
    st_rhs = p_mul(av, p_mul(p_add(one3, zv, -1), p_add(one3, sv)))
    require(st_lhs == st_rhs, "Stieltjes rescaling identity mismatch")
    # Rational arithmetic constants in (4.16) for |Z + 1| <= 1/2, Im Z != 0
    # (plus sinh(2) > 2 + 2^3 / 6 = 10/3 > 3 for |cot^2(x + i y) + 1| < 1/2 at |y| >= 2):
    one_minus_z_ub = 2 + HALF
    require(one_minus_z_ub == Fraction(5, 2), "(4.16) |1 - Z| bound mismatch")
    require(1 + 3 == 4, "(4.16) 1 + t bound on [0, 3] mismatch")
    tail_ub = fdiv(4, Fraction(3, 2))
    require(tail_ub == Fraction(8, 3) and tail_ub <= 3, "(4.16) tail bound mismatch")
    require(1 + 2 * one_minus_z_ub * 3 == 16, "(4.16) constant 16 mismatch")
    require(2 * one_minus_z_ub * 4 == 20, "(4.16) constant 20 mismatch")
    require(2 + Fraction(8, 6) > 3 and Fraction(1, 9) < HALF, "sinh(2) > 3 bound mismatch")

    return "PASS [4] Lattice constants: D_{2e1}, u3/u0u1 diffs, C1=180 (R>=32), C2=291600 (R>=160), IR=66/m, C3=558122400, L=4 IR (5/17<=9/20), 24 cones, Leibniz, Stieltjes"


# ---------------------------------------------------------------------------
# Section 5: O(3) branching, so(3,2) algebra, Mobius map, 3-pt anisotropy
# ---------------------------------------------------------------------------

def check_so32_commutators(flip_j_sign: bool = False) -> int:
    """Verify so(3,2) differential operators on Q[Delta, x1, x2, x3] for all monomials deg <= 3."""
    # vars: 0=Delta, 1=x1, 2=x2, 3=x3
    nv = 4
    dv = p_var(0, nv)
    xs = [p_var(1 + i, nv) for i in range(3)]
    r2 = p_add(p_add(p_mul(xs[0], xs[0]), p_mul(xs[1], xs[1])), p_mul(xs[2], xs[2]))
    zero_p: dict[tuple[int, ...], Fraction] = {}
    one_p = p_const(1, nv)

    def make_op(v_list, w_poly):
        def op(f):
            out = p_mul(p_mul(dv, w_poly), f)
            for k in range(3):
                out = p_add(out, p_diff(p_mul(v_list[k], f), 1 + k), -1)
            return out
        return op

    p_ops = [make_op([one_p if k == i else zero_p for k in range(3)], zero_p) for i in range(3)]
    k_ops = [
        make_op(
            [p_add(p_scale(p_mul(xs[i], xs[k]), 2), r2, -1 if k == i else 0) for k in range(3)],
            p_scale(xs[i], 2),
        )
        for i in range(3)
    ]
    d_op = make_op(xs, one_p)
    j_ops = [
        [
            make_op(
                [
                    p_add(xs[j] if k == i else zero_p, xs[i] if k == j else zero_p, -1)
                    for k in range(3)
                ],
                zero_p,
            )
            for j in range(3)
        ]
        for i in range(3)
    ]

    def comm(a, b, f):
        return p_add(a(b(f)), b(a(f)), -1)

    monos = []
    for a in range(4):
        for b in range(4 - a):
            for c in range(4 - a - b):
                monos.append({(0, a, b, c): ONE})
    require(len(monos) == 20, "expected 20 monomials of degree <= 3")

    j_coeff = 2 if flip_j_sign else -2
    for f in monos:
        for i in range(3):
            require(comm(d_op, p_ops[i], f) == p_ops[i](f), "[D, P_i] mismatch")
            require(comm(d_op, k_ops[i], f) == p_scale(k_ops[i](f), -1), "[D, K_i] mismatch")
            for j in range(3):
                require(comm(p_ops[i], p_ops[j], f) == zero_p, "[P_i, P_j] != 0")
                require(comm(k_ops[i], k_ops[j], f) == zero_p, "[K_i, K_j] != 0")
                rhs = p_add(p_scale(d_op(f), 2 if i == j else 0), j_ops[i][j](f), j_coeff)
                require(comm(k_ops[i], p_ops[j], f) == rhs, "[K_i, P_j] mismatch")
                for k in range(3):
                    rp = p_add(
                        p_ops[i](f) if j == k else zero_p,
                        p_ops[j](f) if i == k else zero_p,
                        -1,
                    )
                    require(comm(j_ops[i][j], p_ops[k], f) == rp, "[J_ij, P_k] mismatch")
                    rk = p_add(
                        k_ops[i](f) if j == k else zero_p,
                        k_ops[j](f) if i == k else zero_p,
                        -1,
                    )
                    require(comm(j_ops[i][j], k_ops[k], f) == rk, "[J_ij, K_k] mismatch")

    # 2-point kernel adjointness: Q^{D+1} (d_{x_i} - K_{i,y}) Q^{-D} = 0 in Q[x1,x2,x3,y1,y2,y3]
    # (divided by D, since d_z Q^{-D} = -D Q^{-D-1} d_z Q).
    x6 = [p_var(i, 6) for i in range(3)]
    y6 = [p_var(3 + i, 6) for i in range(3)]
    xr2 = p_add(p_add(p_mul(x6[0], x6[0]), p_mul(x6[1], x6[1])), p_mul(x6[2], x6[2]))
    yr2 = p_add(p_add(p_mul(y6[0], y6[0]), p_mul(y6[1], y6[1])), p_mul(y6[2], y6[2]))
    xy = p_add(p_add(p_mul(x6[0], y6[0]), p_mul(x6[1], y6[1])), p_mul(x6[2], y6[2]))
    q_poly = p_add(p_add(p_const(1, 6), xy, -2), p_mul(xr2, yr2))
    for i in range(3):
        lhs = p_scale(p_diff(q_poly, i), -1)
        rhs = p_scale(p_mul(y6[i], q_poly), 2)
        for k in range(3):
            vk = p_add(p_scale(p_mul(y6[i], y6[k]), 2), yr2, -1 if k == i else 0)
            rhs = p_add(rhs, p_mul(vk, p_diff(q_poly, 3 + k)), -1)
        require(lhs == rhs, f"2-pt kernel adjointness failed for i={i}")

    return len(monos)


def check_section_5() -> str:
    # 1. Exact O(3) branching of l^+- (l = 0..4) under (rho_1, rho_2, rho_3, rho_12)
    # Harmonic polynomials H_l have natural parity (-1)^l; tensoring with det gives (-1)^{l+1}.
    def harm_branch(ell: int) -> dict[tuple[int, int, int, int], int]:
        monos = [
            (a, b, ell - a - b)
            for a in range(ell + 1)
            for b in range(ell + 1 - a)
        ]
        midx = {m: i for i, m in enumerate(monos)}
        rows = []
        if ell >= 2:
            for a in range(ell - 1):
                for b in range(ell - 1 - a):
                    c = ell - 2 - a - b
                    row = [ZERO] * len(monos)
                    row[midx[(a + 2, b, c)]] = Fraction((a + 2) * (a + 1))
                    row[midx[(a, b + 2, c)]] = Fraction((b + 2) * (b + 1))
                    row[midx[(a, b, c + 2)]] = Fraction((c + 2) * (c + 1))
                    rows.append(row)
        # For each of the 4 characters of (rho_1=-1, rho_2=-1, rho_3=s3, rho_12=s12)
        # and also (rho_1=+1, rho_2=+1, rho_3=s3, rho_12=s12) (needed after tensoring with det):
        counts: dict[tuple[int, int, int, int], int] = {}
        for s12_pair in ((1, 1), (-1, -1)):
            s1, s2 = s12_pair
            for s3 in (-1, 1):
                for s_diag in (-1, 1):
                    c_rows = list(rows)
                    for i, (a, b, c) in enumerate(monos):
                        if ((-1) ** a != s1) or ((-1) ** b != s2) or ((-1) ** c != s3):
                            r = [ZERO] * len(monos)
                            r[i] = ONE
                            c_rows.append(r)
                        else:
                            j = midx[(b, a, c)]
                            r = [ZERO] * len(monos)
                            r[i] += ONE
                            r[j] -= Fraction(s_diag)
                            if any(x != ZERO for x in r):
                                c_rows.append(r)
                    counts[(s1, s2, s3, s_diag)] = len(nullspace_q(c_rows, len(monos)))
        require(len(nullspace_q(rows, len(monos))) == 2 * ell + 1, "dim H_l != 2l+1")
        return counts

    mults: dict[tuple[int, int], dict[tuple[int, int], int]] = {}
    for ell in range(5):
        hb = harm_branch(ell)
        for pi in (1, -1):
            # det twist flips ALL four reflections iff pi != (-1)^ell
            twist = 1 if pi == ((-1) ** ell) else -1
            mults[(ell, pi)] = {
                (s3, sd): hb[(-twist, -twist, s3 * twist, sd * twist)]
                for s3 in (-1, 1)
                for sd in (-1, 1)
            }
    # Verify key multiplicities in (rho_1=-1, rho_2=-1, rho_3=s3, rho_12=sd)
    require(mults[(0, 1)] == {(1, 1): 0, (1, -1): 0, (-1, 1): 0, (-1, -1): 0}, "0+ mult mismatch")
    require(mults[(1, 1)] == {(1, 1): 0, (1, -1): 1, (-1, 1): 0, (-1, -1): 0}, "1+ mult mismatch")
    require(mults[(2, 1)] == {(1, 1): 1, (1, -1): 0, (-1, 1): 0, (-1, -1): 0}, "2+ mult mismatch")
    require(mults[(0, -1)] == {(1, 1): 0, (1, -1): 0, (-1, 1): 0, (-1, -1): 1}, "0- mult mismatch")
    require(mults[(1, -1)] == {(1, 1): 0, (1, -1): 0, (-1, 1): 0, (-1, -1): 0}, "1- mult mismatch")
    require(mults[(2, -1)] == {(1, 1): 0, (1, -1): 0, (-1, 1): 1, (-1, -1): 1}, "2- mult mismatch")
    require(mults[(3, -1)][(-1, 1)] == 1 and mults[(3, -1)][(1, 1)] == 0, "3- mult mismatch")
    for ell in range(5):
        require(mults[(ell, -1)][(1, 1)] == 0 and mults[(ell, -1)][(1, -1)] == 0, "P=-1 in s3=+1")
        require(mults[(ell, 1)][(-1, 1)] == 0 and mults[(ell, 1)][(-1, -1)] == 0, "P=+1 in s3=-1")

    # 2. so(3,2) commutators and 2-pt kernel adjointness
    n_monos = check_so32_commutators(flip_j_sign=False)

    # 3. Divergence eigenvalue sum_j J_{ij} u_{j i_2 ... i_l} = (l + 1) u_{i i_2 ... i_l}
    # on a complete basis of symmetric traceless tensors of rank l = 1, 2, 3, 4.
    for ell in (1, 2, 3, 4):
        # Symmetric tensors indexed by sorted tuple of length ell (equivalently counts (a,b,c))
        counts_list = [
            (a, b, ell - a - b)
            for a in range(ell + 1)
            for b in range(ell + 1 - a)
        ]
        cidx = {c: i for i, c in enumerate(counts_list)}
        rows = []
        if ell >= 2:
            for a in range(ell - 1):
                for b in range(ell - 1 - a):
                    c = ell - 2 - a - b
                    row = [ZERO] * len(counts_list)
                    row[cidx[(a + 2, b, c)]] = ONE
                    row[cidx[(a, b + 2, c)]] = ONE
                    row[cidx[(a, b, c + 2)]] = ONE
                    rows.append(row)
        basis = nullspace_q(rows, len(counts_list))
        require(len(basis) == 2 * ell + 1, f"STT dim mismatch at l={ell}")

        def get_u(vec, idxs: tuple[int, ...]) -> Fraction:
            return vec[cidx[(idxs.count(0), idxs.count(1), idxs.count(2))]]

        def j_act(vec, i: int, j: int, idxs: tuple[int, ...]) -> Fraction:
            # J_{ij} u_{k_1...k_l} = sum_r (delta_{j, k_r} u_{...i...} - delta_{i, k_r} u_{...j...})
            acc = ZERO
            for r, kr in enumerate(idxs):
                if kr == j:
                    ni = idxs[:r] + (i,) + idxs[r + 1:]
                    acc += get_u(vec, ni)
                if kr == i:
                    nj = idxs[:r] + (j,) + idxs[r + 1:]
                    acc -= get_u(vec, nj)
            return acc

        for vec in basis:
            for idxs in itertools.product(range(3), repeat=ell):
                i = idxs[0]
                tail = idxs[1:]
                lhs = sum(j_act(vec, i, j, (j,) + tail) for j in range(3))
                require(lhs == (ell + 1) * get_u(vec, idxs), f"divergence eigenvalue failed at l={ell}")

    # 4. Exact Taylor expansion of (1 - 2 x.y + x^2 y^2)^{-D} to order 4:
    # Delta_x Delta_y |_0 = 12 D (2 D - 1), and d_{x1} d_{x2} d_{y1} d_{y2} |_0 = 4 D (D + 1).
    # vars: 0=D, 1..3=x, 4..6=y; (1 + u)^{-D} = 1 - D u + D(D+1)/2 u^2 + O(u^3)
    # (since u = -2 x.y + x^2 y^2 has degree >= 2, u^3 has degree >= 6, irrelevant at order 4).
    d7 = p_var(0, 7)
    x7 = [p_var(1 + i, 7) for i in range(3)]
    y7 = [p_var(4 + i, 7) for i in range(3)]
    xr7 = p_add(p_add(p_mul(x7[0], x7[0]), p_mul(x7[1], x7[1])), p_mul(x7[2], x7[2]))
    yr7 = p_add(p_add(p_mul(y7[0], y7[0]), p_mul(y7[1], y7[1])), p_mul(y7[2], y7[2]))
    xy7 = p_add(p_add(p_mul(x7[0], y7[0]), p_mul(x7[1], y7[1])), p_mul(x7[2], y7[2]))
    u7 = p_add(p_scale(xy7, -2), p_mul(xr7, yr7))
    k_tay = p_add(
        p_add(p_const(1, 7), p_mul(d7, u7), -1),
        p_mul(p_scale(p_mul(d7, p_add(d7, p_const(1, 7))), HALF), p_mul(u7, u7)),
    )
    lap_x: dict[tuple[int, ...], Fraction] = {}
    for i in range(3):
        lap_x = p_add(lap_x, p_diff(p_diff(k_tay, 1 + i), 1 + i))
    lap_xy: dict[tuple[int, ...], Fraction] = {}
    for i in range(3):
        lap_xy = p_add(lap_xy, p_diff(p_diff(lap_x, 4 + i), 4 + i))
    lap0 = {k: v for k, v in lap_xy.items() if k[1:] == (0, 0, 0, 0, 0, 0)}
    want_lap = p_scale(p_mul(d7, p_add(p_scale(d7, 2), p_const(1, 7), -1)), 12)
    require(lap0 == want_lap, "scalar level-2 norm != 12 D (2D - 1)")

    p12 = p_diff(p_diff(p_diff(p_diff(k_tay, 1), 2), 4), 5)
    p12_0 = {k: v for k, v in p12.items() if k[1:] == (0, 0, 0, 0, 0, 0)}
    want_p12 = p_scale(p_mul(d7, p_add(d7, p_const(1, 7))), 4)
    require(p12_0 == want_p12, "||P1 P2 sigma||^2 != 4 D (D + 1)")

    # 5. Exact Mobius map phi(x) = -e_1 + 2(x + e_1)/|x + e_1|^2 in Q[x1, x2, x3]
    x1, x2, x3 = p_var(0, 3), p_var(1, 3), p_var(2, 3)
    one3 = p_const(1, 3)
    r2 = p_add(p_add(p_mul(x1, x1), p_mul(x2, x2)), p_mul(x3, x3))
    dp = p_add(p_add(r2, x1, 2), one3)  # |x + e_1|^2
    dm = p_add(p_add(r2, x1, -2), one3)  # |x - e_1|^2 = |rho_1 x + e_1|^2
    n1, n2, n3 = p_add(one3, r2, -1), p_scale(x2, 2), p_scale(x3, 2)
    # Check -e_1 * dp + 2(x + e_1) == (n1, n2, n3)
    require(p_add(p_scale(dp, -1), p_add(x1, one3), 2) == n1, "phi n1 mismatch")
    # Check |n|^2 == dp * dm => |phi(x)|^2 = dm / dp = 1 - 4 x1 / dp
    n_sq = p_add(p_add(p_mul(n1, n1), p_mul(n2, n2)), p_mul(n3, n3))
    require(n_sq == p_mul(dp, dm), "|phi(x)|^2 mismatch")
    require(p_add(dp, x1, -4) == dm, "dp - 4 x1 != dm")
    # Check phi(phi(x)) = x: phi(x) + e_1 = 2(x + e_1)/dp, |phi(x) + e_1|^2 = 4/dp,
    # so -e_1 + 2 * (2(x+e_1)/dp) / (4/dp) = x. Also check at 4 rational points.
    # Check lam_phi(iota(y)) / lam_phi(y) = |y|^2: |y|^2 * |y/|y|^2 + e_1|^2 = 1 + 2 y1 + |y|^2 = dp.
    for pt in ((1, 2, 3), (2, -1, 5), (3, 4, -2), (1, 0, 2)):
        px, py, pz = (Fraction(c, 7) for c in pt)
        def phi_pt(a, b, c):
            den = (a + 1) ** 2 + b ** 2 + c ** 2
            return (fdiv(1 - (a * a + b * b + c * c), den), fdiv(2 * b, den), fdiv(2 * c, den))
        def iota_pt(a, b, c):
            den = a * a + b * b + c * c
            return (fdiv(a, den), fdiv(b, den), fdiv(c, den))
        q = phi_pt(px, py, pz)
        require(phi_pt(*q) == (px, py, pz), "phi not involution")
        require(phi_pt(-px, py, pz) == iota_pt(*q), "phi(rho_1 x) != iota(phi(x))")
        iy = iota_pt(px, py, pz)
        lam_y = fdiv(2, (px + 1) ** 2 + py ** 2 + pz ** 2)
        lam_iy = fdiv(2, (iy[0] + 1) ** 2 + iy[1] ** 2 + iy[2] ** 2)
        require(fdiv(lam_iy, lam_y) == px * px + py * py + pz * pz, "Mobius Jacobian ratio mismatch")

    # 6. Exact 3-point anisotropy <P1 P2 sigma | O_E(0, b, c) | P1 P2 sigma> on b^2 + c^2 = 1
    # At y = (0, b, c) with b^2 + c^2 = 1, only terms multilinear in (x1, x2, w1, w2) contribute:
    # A = (1 - 2 b x2 + x1^2 + x2^2)^{-E/2}  -> 1 + E b x2 (mod x1^2, x2^2)
    # B = (1 - 2 b w2 + w1^2 + w2^2)^{-E/2}  -> 1 + E b w2 (mod w1^2, w2^2)
    # C = (1 - 2(x1 w1 + x2 w2) + x^2 w^2)^{-alpha}, alpha = D - E/2
    #   -> 1 + 2 alpha (x1 w1 + x2 w2) + 4 alpha (alpha + 1) x1 x2 w1 w2 (mod squares)
    # vars: 0=D, 1=E, 2=b, 3=x1, 4=x2, 5=w1, 6=w2
    dv7, ev7, bv7 = p_var(0, 7), p_var(1, 7), p_var(2, 7)
    xx1, xx2, ww1, ww2 = p_var(3, 7), p_var(4, 7), p_var(5, 7), p_var(6, 7)
    one7 = p_const(1, 7)
    alpha = p_add(dv7, ev7, -HALF)
    a_poly = p_add(one7, p_mul(p_mul(ev7, bv7), xx2))
    b_poly = p_add(one7, p_mul(p_mul(ev7, bv7), ww2))
    t_xw = p_add(p_mul(xx1, ww1), p_mul(xx2, ww2))
    c_poly = p_add(
        p_add(one7, p_mul(alpha, t_xw), 2),
        p_mul(p_scale(p_mul(alpha, p_add(alpha, one7)), 2), p_mul(t_xw, t_xw)),
    )
    prod = p_mul(p_mul(a_poly, b_poly), c_poly)
    coeff = {
        k[:3]: v for k, v in prod.items() if k[3:] == (1, 1, 1, 1)
    }
    # Expected: (2D - E) * (2D - E + 2 + E^2 b^2)
    d3, e3, b3 = p_var(0, 3), p_var(1, 3), p_var(2, 3)
    two_d_m_e = p_add(p_scale(d3, 2), e3, -1)
    want_c = p_mul(
        two_d_m_e,
        p_add(p_add(two_d_m_e, p_const(2, 3)), p_mul(p_mul(e3, e3), p_mul(b3, b3))),
    )
    require(coeff == want_c, "3-pt P1 P2 sigma formula mismatch")
    v_010 = p_subs_linear(coeff, [d3, e3, p_const(1, 3)], 3)
    v_001 = p_subs_linear(coeff, [d3, e3, {}], 3)
    require(p_add(v_010, v_001, -1) == p_mul(p_mul(e3, e3), two_d_m_e), "3-pt diff != E^2(2D-E)")
    require(
        p_subs_linear(v_001, [d3, {}, {}], 3) == p_scale(p_mul(d3, p_add(d3, p_const(1, 3))), 4),
        "3-pt E=0 != 4D(D+1)",
    )

    return f"PASS [5] CFT algebra: O(3) branching l=0..4, so(3,2) on {n_monos} monomials + adjoint, STT div l=1..4, 12D(2D-1), 4D(D+1), Mobius, E^2(2D-E)"


# ---------------------------------------------------------------------------
# Section 6: Exact obstructions and sharpness
# ---------------------------------------------------------------------------

def check_section_6() -> str:
    # 1. 8-spin (F_2^3) signed Walsh-Hadamard obstruction
    # w_a(s) = sum_{p in F_2^3} (-1)^{a . p} s_p (unnormalized; dividing by 2*sqrt(2) preserves signs)
    h8 = [
        [1 if bin(a & p).count("1") % 2 == 0 else -1 for p in range(8)]
        for a in range(8)
    ]
    # Compute sum_{s in {+-1}^8} prod_{a in S} w_a(s) for all 256 subsets S
    sums = [0] * 256
    for mask in range(256):
        s = [1 if (mask >> p) & 1 else -1 for p in range(8)]
        w = [sum(h8[a][p] * s[p] for p in range(8)) for a in range(8)]
        prods = [1] * 256
        for bit in range(8):
            val = w[bit]
            step = 1 << bit
            for m in range(step):
                prods[m | step] = prods[m] * val
        for m in range(256):
            sums[m] += prods[m]
    nonzero = [(m, sums[m]) for m in range(256) if sums[m] != 0]
    require(len(nonzero) == 16, f"expected 16 nonzero H8 monomials, got {len(nonzero)}")
    # Three 4-factor sets whose symmetric difference is empty: {0,1,2,3}, {0,1,4,5}, {2,3,4,5}
    m1, m2, m3 = 0b00001111, 0b00110011, 0b00111100
    require((m1 ^ m2 ^ m3) == 0, "H8 triple does not multiply to a square")
    require(sums[m1] == -4096 and sums[m2] == -4096 and sums[m3] == -4096, "H8 triple sums != -4096")
    # Exhaustive check over all 256 sign vectors eps in {+-1}^8
    valid_signs = 0
    for eps in range(256):
        if all(((-1) ** bin(eps & m).count("1")) * val >= 0 for m, val in nonzero):
            valid_signs += 1
    require(valid_signs == 0, "found unexpected valid H8 sign vector")

    # 2. Exact H_4 MMS counterexample on a rho_3-symmetric 2-orbit (8-spin) ferromagnet
    # Quotient has 2 interior orbits: x = (1, 1, +1) and y = rho_3(x) = (1, 1, -1),
    # coupled along z with exp(beta) = 2 (no other edges).
    # Take A = u_1(x)^2, B = u_2(x)^2 (so rho_3 B = u_2(y)^2), AND also a 4-orbit
    # charge-(1,1,1) example: x0=(1,1,1), x1=(2,1,1), y0=(1,1,-1), y1=(2,1,-1),
    # with x0-y0 coupled (exp(beta_0)=4) and x1-y1 coupled (exp(beta_1)=2),
    # A = u_3(x0) u_1(x1)^2, B = u_3(x0) u_2(x1)^2, rho_3 B = u_3(y0) u_2(y1)^2.
    # On 2 orbits (x, y) with exp(beta) = 2, compare E[u_1(x)^2 u_2(x)^2] vs E[u_1(x)^2 u_2(y)^2];
    # on 4 orbits (x0, y0) independent of (x1, y1),
    # E[A B] = E[u_3(x0)^2] E[u_1(x1)^2 u_2(x1)^2] and
    # E[A rho_3 B] = E[u_3(x0) u_3(y0)] E[u_1(x1)^2 u_2(y1)^2].
    sigs16 = list(itertools.product((-1, 1), repeat=4))
    u16 = [apply_h4(s) for s in sigs16]
    # For a single pair of orbits (x, y) with exp(beta) = 2:
    z_pair = 0
    s_u11_u21 = 0
    s_u11_u22 = 0
    s_u3x_u3x = 0
    s_u3x_u3y = 0
    for i, a in enumerate(sigs16):
        ua = u16[i]
        for j, b in enumerate(sigs16):
            ub = u16[j]
            w = 1 << (sum(a[k] * b[k] for k in range(4)) + 4)
            z_pair += w
            s_u11_u21 += w * (ua[1] ** 2) * (ua[2] ** 2)
            s_u11_u22 += w * (ua[1] ** 2) * (ub[2] ** 2)
            s_u3x_u3x += w * (ua[3] ** 2)
            s_u3x_u3y += w * ua[3] * ub[3]
    e_same = fdiv(s_u11_u21, z_pair)
    e_refl = fdiv(s_u11_u22, z_pair)
    require(e_same == HALF, "expected E[u1(x)^2 u2(x)^2] = 1/2")
    require(e_refl == Fraction(41, 50), "expected E[u1(x)^2 u2(y)^2] = 41/50")
    require(e_same < e_refl, "expected E[u1(x)^2 u2(x)^2] < E[u1(x)^2 u2(y)^2]")
    # Also for exp(beta_0) = 4 on (x0, y0) (so tanh(beta_0) = 15/17) and exp(beta_1) = 1 (beta_1 = 0)
    # on (x1, y1): E[u3(x0)^2] = 1, E[u3(x0) u3(y0)] = 15/17, E[u1^2 u2^2] = 1/2, E[u1^2] E[u2^2] = 1.
    # Even at exp(beta_0) = 4, exp(beta_1) = 2 (both strictly positive),
    # compute E[u_3(x0) u_3(y0)] and E[u_3(x0)^2] at exp(beta_0) = 4 by brute force:
    z4 = 0
    s4_xx = 0
    s4_xy = 0
    for i, a in enumerate(sigs16):
        ua = u16[i]
        for j, b in enumerate(sigs16):
            ub = u16[j]
            w4 = 1 << (2 * (sum(a[k] * b[k] for k in range(4)) + 4))
            z4 += w4
            s4_xx += w4 * (ua[3] ** 2)
            s4_xy += w4 * ua[3] * ub[3]
    require(fdiv(s4_xx, z4) == ONE, "u3^2 at exp(beta)=4 mismatch")
    e_u3_4 = fdiv(s4_xy, z4)
    require(e_u3_4 == Fraction(15, 17), "u3 pair at exp(beta)=4 mismatch")
    diff_111 = ONE * e_same - e_u3_4 * e_refl
    require(diff_111 == Fraction(-19, 85), "expected charge-111 H4 MMS diff = -19/85")
    require(diff_111 < ZERO, "expected charge-111 H4 MMS violation")
    # Also check E[u3(x0) u3(y0)] at exp(beta) = 2 equals tanh(beta) = 3/5
    require(fdiv(s_u3x_u3x, z_pair) == ONE and fdiv(s_u3x_u3y, z_pair) == Fraction(3, 5), "u3 pair mismatch")

    # 3. Exact T_{2g} sharpness: d_1^2 d_2^2 (r^{-1}) = P(x) / r^9
    # Represent f = P(x) * r^{-k} (k odd): d_i (P r^{-k}) = (r^2 d_i P - k x_i P) r^{-(k+2)}
    xs = [p_var(i, 3) for i in range(3)]
    r2 = p_add(p_add(p_mul(xs[0], xs[0]), p_mul(xs[1], xs[1])), p_mul(xs[2], xs[2]))
    poly = p_const(1, 3)
    k_pow = 1
    for idx in (0, 0, 1, 1):
        poly = p_add(p_mul(r2, p_diff(poly, idx)), p_mul(xs[idx], poly), -k_pow)
        k_pow += 2
    require(k_pow == 9, "expected r^{-9}")
    want_p = p_add(
        p_add(p_scale(p_mul(r2, r2), 3), p_mul(r2, p_add(p_mul(xs[0], xs[0]), p_mul(xs[1], xs[1]))), -15),
        p_mul(p_mul(xs[0], xs[0]), p_mul(xs[1], xs[1])),
        105,
    )
    require(poly == want_p, "d1^2 d2^2 (1/r) polynomial mismatch")

    def eval3(p, a: int, b: int, c: int) -> Fraction:
        return sum(v * (a ** k[0]) * (b ** k[1]) * (c ** k[2]) for k, v in p.items())

    require(eval3(poly, 0, 0, 1) == 3, "g12(0,0,1) != 3")
    require(eval3(poly, 1, 0, 0) == -12, "g12(1,0,0) != -12")
    require(eval3(poly, 1, 1, 0) == 57, "g12(1,1,0) numerator != 57")
    require(eval3(poly, 1, -1, 0) == 57, "g12(1,-1,0) numerator != 57")
    # P is homogeneous of degree 4, so at (1, +-1, 0)/sqrt(2), P = 57 / 4.
    require(fdiv(eval3(poly, 1, 1, 0), 4) == Fraction(57, 4), "g12 diag unit != 57/4")
    # Support clearance for radial bump of radius 1/4: |v|^2 - |v|/4 >= 3/4 > 0
    # (for |v|=1: 3/4; for |v|=sqrt(2): 2 - sqrt(2)/4 > 2 - 1/2 = 3/2 since 2 < 4).
    require(ONE - Fraction(1, 4) == Fraction(3, 4) and 2 < 4, "bump clearance failed")

    return (
        f"PASS [6] Obstructions & sharpness: H8 0/256 valid (triple=-4096), "
        f"H4 MMS (000: {e_same} < {e_refl}; 111 diff={diff_111}), GFF T12 (3, -12, 57/4)"
    )


# ---------------------------------------------------------------------------
# Section 7: Fail-closed negative controls
# ---------------------------------------------------------------------------

def expect_fail(label: str, fn, substr: str) -> None:
    try:
        fn()
    except RuntimeError as exc:
        require(substr in str(exc), f"negative control {label} raised unexpected message: {exc}")
        return
    raise RuntimeError(f"negative control {label} did not fail")


def check_section_7() -> str:
    bad_h4 = (
        (1, 1, 1, 1),
        (1, 1, -1, -1),
        (1, -1, 1, -1),
        (1, -1, -1, 1),  # un-negated fourth row
    )
    expect_fail("unnegated_u3", lambda: check_h4_single_site(bad_h4), "H4 active product not +1")
    expect_fail("bad_plane_coupling", lambda: check_site_folding(1, 1, 0, bad_plane_factor=True), "site-centered Hamiltonian folding mismatch")
    expect_fail("surgery_s1_bridge", lambda: run_surgery_box(1, 1), "bridge (1,0,0) has a boundary edge")
    expect_fail("surgery_wrong_charge", lambda: run_surgery_box(2, 1, wrong_charge=True), "surgery root parity invalid")
    expect_fail("ir_half_factor", lambda: check_ir_torus_l4(use_half_factor=True), "1/(2 beta E(pi)) violated")
    expect_fail("so32_flipped_J", lambda: check_so32_commutators(flip_j_sign=True), "[K_i, P_j] mismatch")
    return "PASS [7] Negative controls: 6/6 rejected with expected RuntimeError"


def main() -> int:
    lines = [
        "PC-90691 (3D Ising block B5) exact verification",
        check_section_1(),
        check_section_2(),
        check_section_3(),
        check_section_4(),
        check_section_5(),
        check_section_6(),
        check_section_7(),
        "ALL CHECKS PASSED",
    ]
    for line in lines:
        print(line)
    return 0


if __name__ == "__main__":
    sys.exit(main())
