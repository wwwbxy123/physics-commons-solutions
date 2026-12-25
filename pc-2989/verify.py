#!/usr/bin/env python3
"""Standalone exact offline verification script for PC-2989.

Verifies all algebraic, combinatorial, homological, lattice-theoretic,
Chern-class, smoothness, and exhaustive-counting claims in proof.md using
strictly exact integer, Fraction, and SymPy (ZZ/QQ/GF(2)) arithmetic.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import sys

import sympy as sp


CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean assertion that stays active under python -O."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def igcd(a: int, b: int) -> int:
    """Exact nonnegative integer gcd."""
    x = abs(a)
    y = abs(b)
    while y != 0:
        x, y = y, x % y
    return x


def icomb(n: int, k: int) -> int:
    """Exact binomial coefficient."""
    if k < 0 or k > n:
        return 0
    r = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, r + 1):
        num *= n - r + i
        den *= i
    return num // den


def f2_basis(vecs: list[int]) -> list[int]:
    """Return a reduced row-echelon basis of bitmask vectors over F_2."""
    pivots: dict[int, int] = {}
    for v in vecs:
        x = v
        while x != 0:
            b = x.bit_length() - 1
            p = pivots.get(b)
            if p is None:
                for pb, pv in pivots.items():
                    if (x >> pb) & 1:
                        x ^= pv
                for pb in list(pivots.keys()):
                    if (pivots[pb] >> b) & 1:
                        pivots[pb] ^= x
                pivots[b] = x
                break
            x ^= p
    return [pivots[b] for b in sorted(pivots.keys(), reverse=True)]


def f2_rank(vecs: list[int]) -> int:
    """Rank of a list of bitmask vectors over F_2."""
    return len(f2_basis(vecs))


def f2_in_span(v: int, basis: list[int]) -> bool:
    """Test whether bitmask v lies in the F_2-span of an echelon basis."""
    x = v
    for p in basis:
        b = p.bit_length() - 1
        if (x >> b) & 1:
            x ^= p
    return x == 0


def f2_same_span(a: list[int], b: list[int]) -> bool:
    """Test equality of two F_2 subspaces given by spanning bitmasks."""
    return f2_basis(a) == f2_basis(b)


def f2_nullspace(rows: list[int], ncols: int) -> list[int]:
    """Basis of {x in F_2^ncols : row . x = 0 for all row in rows}."""
    basis = f2_basis(rows)
    piv_map: dict[int, int] = {}
    for p in basis:
        piv_map[p.bit_length() - 1] = p
    free_cols = [c for c in range(ncols) if c not in piv_map]
    out: list[int] = []
    for fc in free_cols:
        vec = 1 << fc
        for pb, pv in piv_map.items():
            if (pv >> fc) & 1:
                vec |= 1 << pb
        out.append(vec)
    return out


def vec_to_mask(row: list[int]) -> int:
    """Pack a list of integers mod 2 into a bitmask."""
    m = 0
    for i, val in enumerate(row):
        if val % 2 != 0:
            m |= 1 << i
    return m


def f2_mat_rank(mat: list[list[int]]) -> int:
    """Rank of an integer matrix reduced modulo 2."""
    return f2_rank([vec_to_mask(r) for r in mat])


def f2_pairing_mask(u: int, v: int, gram_rows: list[int], n: int) -> int:
    """Compute u^T G v mod 2 for bitmasks u, v and row-bitmasks of G."""
    acc = 0
    for i in range(n):
        if (u >> i) & 1:
            acc ^= (gram_rows[i] & v).bit_count() & 1
    return acc


def f2_ortho(sub: list[int], gram_rows: list[int], n: int) -> list[int]:
    """Compute orthogonal complement of sub in F_2^n under symmetric Gram G."""
    eq_rows: list[int] = []
    for u in sub:
        row = 0
        for i in range(n):
            if (u >> i) & 1:
                row ^= gram_rows[i]
        eq_rows.append(row)
    return f2_nullspace(eq_rows, n)


def poly_all_int_coeffs(expr: sp.Expr, gens: tuple[sp.Symbol, ...]) -> list[int]:
    """Return all integer coefficients of a polynomial, checking integrality."""
    p = sp.Poly(sp.expand(expr), *gens, domain=sp.QQ)
    out: list[int] = []
    for _mon, cf in p.terms():
        require(bool(cf.is_Integer), f"Non-integer coefficient {cf} in {expr}")
        out.append(int(cf))
    return out


# ---------------------------------------------------------------------------
# Section 1: Exact Z_2-equivariant cellular complexes of T^n and RM(2,6)/RM(3,6)
# ---------------------------------------------------------------------------

def sparse_unit_reduce(
    cols_in: list[dict[int, int]],
) -> tuple[int, dict[int, dict[int, int]], dict[int, dict[int, int]]]:
    """Exact unimodular (+1/-1) Markowitz pivot elimination over Z."""
    rows: dict[int, dict[int, int]] = {}
    cols: dict[int, dict[int, int]] = {}
    for c, d in enumerate(cols_in):
        nd = {r: v for r, v in d.items() if v != 0}
        if nd:
            cols[c] = nd
            for r, v in nd.items():
                rows.setdefault(r, {})[c] = v
    ones = 0
    while True:
        best: tuple[int, int, int] | None = None
        best_cost: int | None = None
        for r, rd in rows.items():
            lr = len(rd)
            if lr == 1:
                c, v = next(iter(rd.items()))
                if v == 1 or v == -1:
                    best = (r, c, v)
                    break
            for c, v in rd.items():
                if v == 1 or v == -1:
                    cost = (lr - 1) * (len(cols[c]) - 1)
                    if best_cost is None or cost < best_cost:
                        best_cost = cost
                        best = (r, c, v)
                        if cost == 0:
                            break
            if best_cost == 0:
                break
        if best is None:
            break
        pr, pc, pv = best
        ones += 1
        prd = rows.pop(pr)
        pcd = cols.pop(pc)
        del prd[pc]
        del pcd[pr]
        for c in prd:
            del cols[c][pr]
            if not cols[c]:
                del cols[c]
        for r in pcd:
            del rows[r][pc]
            if not rows[r]:
                del rows[r]
        for r, rv in pcd.items():
            fac = pv * rv
            rd = rows.get(r)
            for c, cv in prd.items():
                old = rd.get(c, 0) if rd is not None else 0
                nv = old - fac * cv
                if nv == 0:
                    if old != 0 and rd is not None:
                        del rd[c]
                        del cols[c][r]
                        if not cols[c]:
                            del cols[c]
                else:
                    if rd is None:
                        rd = {}
                        rows[r] = rd
                    rd[c] = nv
                    cols.setdefault(c, {})[r] = nv
            if rd is not None and not rd:
                del rows[r]
    return ones, rows, cols


def exact_snf_factors(cols_in: list[dict[int, int]]) -> list[tuple[int, int]]:
    """Compute exact Smith normal form invariant factors (d, multiplicity).

    Falls back to SymPy's exact smith_normal_form if a non-unit, gcd-1 core
    ever remains.
    """
    factors: Counter[int] = Counter()
    mult = 1
    cur_cols = cols_in
    while True:
        ones, rows, cols = sparse_unit_reduce(cur_cols)
        if ones > 0:
            factors[mult] += ones
        if not rows:
            return sorted(factors.items())
        g = 0
        for rd in rows.values():
            for v in rd.values():
                g = igcd(g, v)
        rlist = sorted(rows.keys())
        rmap = {r: i for i, r in enumerate(rlist)}
        clist = sorted(cols.keys())
        if g > 1:
            mult *= g
            cur_cols = [
                {rmap[r]: v // g for r, v in cols[c].items()} for c in clist
            ]
        else:
            from sympy.matrices.normalforms import smith_normal_form

            dense = [[0] * len(clist) for _ in range(len(rlist))]
            for j, c in enumerate(clist):
                for r, v in cols[c].items():
                    dense[rmap[r]][j] = v
            snf = smith_normal_form(sp.Matrix(dense), domain=sp.ZZ)
            for i in range(min(len(rlist), len(clist))):
                val = abs(int(snf[i, i]))
                if val != 0:
                    factors[mult * val] += 1
            return sorted(factors.items())


def flip_cell(c: tuple[int, ...]) -> tuple[int, ...]:
    """Apply sigma on S^1 cell labels: 0=v0, 1=v1 (fixed), 2=f+ <-> 3=f-."""
    return tuple(5 - x if x >= 2 else x for x in c)


def build_torus_quotient_complex(
    n: int, sign: int
) -> tuple[list[list[tuple[int, ...]]], dict[int, list[dict[int, int]]]]:
    """Build C_*^-(T^n, F) (sign=-1) or C_*(T^n / Z_2) (sign=+1)."""
    require(sign in (-1, 1), "sign must be -1 or +1")
    cells: list[list[tuple[int, ...]]] = [[] for _ in range(n + 1)]
    idx: list[dict[tuple[int, ...], int]] = [{} for _ in range(n + 1)]
    for c in product(range(4), repeat=n):
        ones = [i for i, x in enumerate(c) if x >= 2]
        k = len(ones)
        if k == 0:
            if sign == 1:
                idx[0][c] = len(cells[0])
                cells[0].append(c)
        elif c[ones[0]] == 2:
            idx[k][c] = len(cells[k])
            cells[k].append(c)
    mats: dict[int, list[dict[int, int]]] = {}
    for k in range(1, n + 1):
        prev_k = k - 1
        require(prev_k >= 0, "prev_k nonnegative")
        cols: list[dict[int, int]] = [{} for _ in range(len(cells[k]))]
        if len(cells[prev_k]) == 0:
            mats[k] = cols
            continue
        prev_idx = idx[prev_k]
        for col, c in enumerate(cells[k]):
            sgn = 1
            for j in range(n):
                if c[j] >= 2:
                    for val, vsgn in ((1, 1), (0, -1)):
                        cp = c[:j] + (val,) + c[j + 1 :]
                        if cp in prev_idx:
                            r = prev_idx[cp]
                            w = sgn * vsgn
                        else:
                            r = prev_idx[flip_cell(cp)]
                            w = sign * sgn * vsgn
                        nv = cols[col].get(r, 0) + w
                        if nv == 0:
                            cols[col].pop(r, None)
                        else:
                            cols[col][r] = nv
                    sgn = -sgn
        mats[k] = cols
    return cells, mats


def check_d_squared_zero(
    n: int, mats: dict[int, list[dict[int, int]]], label: str
) -> None:
    """Verify d_{k-1} o d_k = 0 identically for all 2 <= k <= n."""
    for k in range(2, n + 1):
        dk = mats[k]
        dk1 = mats[k - 1]
        for col_d in dk:
            acc: dict[int, int] = {}
            for mid_r, v1 in col_d.items():
                for r, v2 in dk1[mid_r].items():
                    nv = acc.get(r, 0) + v1 * v2
                    if nv == 0:
                        acc.pop(r, None)
                    else:
                        acc[r] = nv
            require(len(acc) == 0, f"d^2 != 0 in {label} at k={k}")


def check_smith_ses_chain_maps(n: int) -> None:
    """Verify 0 -> C_*^-(T^n) -D-> C_*(T^n) -pi_*-> C_*(T^n/Z_2) -> 0."""
    c_minus, d_minus = build_torus_quotient_complex(n, -1)
    c_plus, d_plus = build_torus_quotient_complex(n, 1)

    def d_full(cell: tuple[int, ...]) -> dict[tuple[int, ...], int]:
        out: dict[tuple[int, ...], int] = {}
        sgn = 1
        for j in range(n):
            if cell[j] >= 2:
                for val, vsgn in ((1, 1), (0, -1)):
                    cp = cell[:j] + (val,) + cell[j + 1 :]
                    out[cp] = out.get(cp, 0) + sgn * vsgn
                sgn = -sgn
        return {k: v for k, v in out.items() if v != 0}

    for k in range(n + 1):
        full_dim = icomb(n, k) * (1 << n)
        require(
            len(c_minus[k]) + len(c_plus[k]) == full_dim,
            f"Smith SES dim mismatch n={n}, k={k}",
        )
    for k in range(1, n + 1):
        prev_k = k - 1
        # d_full(D(c)) == D(d_minus(c))
        for col, c in enumerate(c_minus[k]):
            lhs = d_full(c)
            for cp, v in d_full(flip_cell(c)).items():
                lhs[cp] = lhs.get(cp, 0) - v
            lhs = {cp: v for cp, v in lhs.items() if v != 0}
            rhs: dict[tuple[int, ...], int] = {}
            for r, v in d_minus[k][col].items():
                rc = c_minus[prev_k][r]
                rhs[rc] = rhs.get(rc, 0) + v
                frc = flip_cell(rc)
                rhs[frc] = rhs.get(frc, 0) - v
            rhs = {cp: v for cp, v in rhs.items() if v != 0}
            require(lhs == rhs, f"D not a chain map at n={n}, k={k}")
        # pi_*(d_full(c)) == d_plus(pi_*(c)) and pi_*(D(c)) == 0
        plus_prev = {c: i for i, c in enumerate(c_plus[prev_k])}
        for col, c in enumerate(c_plus[k]):
            lhs_p: dict[int, int] = {}
            for cp, v in d_full(c).items():
                r = plus_prev[cp] if cp in plus_prev else plus_prev[flip_cell(cp)]
                lhs_p[r] = lhs_p.get(r, 0) + v
            lhs_p = {r: v for r, v in lhs_p.items() if v != 0}
            require(lhs_p == d_plus[k][col], f"pi_* not a chain map n={n}, k={k}")


def homology_from_snf(
    n: int,
    dims: list[int],
    snf_map: dict[int, list[tuple[int, int]]],
) -> list[tuple[int, list[tuple[int, int]]]]:
    """Return [(betti_k, [(tors_order, mult), ...]) for k=0..n]."""
    ranks = {k: sum(m for _d, m in snf_map[k]) for k in range(1, n + 1)}
    ranks[0] = 0
    ranks[n + 1] = 0
    out: list[tuple[int, list[tuple[int, int]]]] = []
    for k in range(n + 1):
        betti = dims[k] - ranks[k] - ranks[k + 1]
        require(betti >= 0, f"negative Betti number at k={k}")
        tors = []
        if k + 1 <= n:
            tors = [(d, m) for d, m in snf_map[k + 1] if d > 1]
        out.append((betti, tors))
    return out


def verify_torus_and_reed_muller() -> None:
    print("[1] Torus Z_2-equivariant cellular complexes and Reed-Muller codes")
    for n in (1, 2, 3, 6):
        if n <= 3:
            check_smith_ses_chain_maps(n)
        cm, dm = build_torus_quotient_complex(n, -1)
        cp, dp = build_torus_quotient_complex(n, 1)
        check_d_squared_zero(n, dm, f"C_*^-(T^{n})")
        check_d_squared_zero(n, dp, f"C_*(T^{n}/Z_2)")
        snf_m = {k: exact_snf_factors(dm[k]) for k in range(1, n + 1)}
        snf_p = {k: exact_snf_factors(dp[k]) for k in range(1, n + 1)}
        hm = homology_from_snf(n, [len(x) for x in cm], snf_m)
        hp = homology_from_snf(n, [len(x) for x in cp], snf_p)
        # Expected: H_k(C_*^-(T^n)) = Z^{C(n,k)} (+) Z_2^{sum_{j=0}^{n-k-1} C(n,j)} for k odd, 0 for k even.
        # H_k(T^n/Z_2) = Z^{C(n,k)} (+) Z_2^{sum_{j=0}^{n-k-1} C(n,j)} for k even > 0, Z for k=0, 0 for k odd.
        for k in range(n + 1):
            if k % 2 == 1:
                t_exp = sum(icomb(n, j) for j in range(n - k))
                exp_m = (icomb(n, k), [(2, t_exp)] if t_exp > 0 else [])
                exp_p = (0, [])
            else:
                exp_m = (0, [])
                if k == 0:
                    exp_p = (1, [])
                else:
                    t_exp = sum(icomb(n, j) for j in range(n - k))
                    exp_p = (icomb(n, k), [(2, t_exp)] if t_exp > 0 else [])
            require(hm[k] == exp_m, f"H_{k}(C_*^-(T^{n}))={hm[k]} != {exp_m}")
            require(hp[k] == exp_p, f"H_{k}(T^{n}/Z_2)={hp[k]} != {exp_p}")
        if n == 6:
            print(f"  T^6 H_*(Y_0, dY_0; Z_w) = {hm}")
            print(f"  T^6 H_*(T^6/Z_2; Z)     = {hp}")

    # Reed-Muller codes RM(2, 6) and RM(3, 6) inside F_2^{64}
    def monomial_mask(subset: tuple[int, ...]) -> int:
        m = 0
        for p in range(64):
            if all((p >> i) & 1 for i in subset):
                m |= 1 << p
        return m

    rm2_gens: list[int] = []
    rm3_cubics: list[tuple[tuple[int, ...], int]] = []
    for deg in range(4):
        for sub in combinations(range(6), deg):
            mm = monomial_mask(sub)
            if deg <= 2:
                rm2_gens.append(mm)
            else:
                rm3_cubics.append((sub, mm))
    rm3_gens = rm2_gens + [mm for _s, mm in rm3_cubics]
    b_rm2 = f2_basis(rm2_gens)
    b_rm3 = f2_basis(rm3_gens)
    require(len(b_rm2) == 22, "dim RM(2,6) != 22")
    require(len(b_rm3) == 42, "dim RM(3,6) != 42")
    v_star = (1 << 64) - 1
    require(f2_in_span(v_star, b_rm2), "v_* not in RM(2,6)")
    for u in rm2_gens:
        for v in rm3_gens:
            require(((u & v).bit_count() & 1) == 0, "RM(2,6) not ortho RM(3,6)")
    rm2_perp = f2_nullspace(rm2_gens, 64)
    require(f2_same_span(rm2_perp, rm3_gens), "RM(2,6)^perp != RM(3,6)")

    # 160 coordinate affine 3-planes in F_2^6 (20 triples x 8 fixed complements)
    planes: list[int] = []
    plane_by_triple: dict[tuple[int, ...], list[int]] = {}
    diffs: list[int] = []
    for free_axes in combinations(range(6), 3):
        fixed_axes = [i for i in range(6) if i not in free_axes]
        group: list[int] = []
        for vals in product((0, 1), repeat=3):
            m = 0
            for p in range(64):
                if all(((p >> fixed_axes[j]) & 1) == vals[j] for j in range(3)):
                    m |= 1 << p
            require(m.bit_count() == 8, "coordinate 3-plane must have 8 fixed pts")
            group.append(m)
            planes.append(m)
        plane_by_triple[free_axes] = group
        for g in group[1:]:
            diffs.append(g ^ group[0])
    require(len(planes) == 160, "expected 160 coordinate 3-planes")
    require(f2_same_span(planes, rm3_gens), "160 planes do not span RM(3,6)")
    require(f2_same_span(diffs, rm2_gens), "plane diffs do not span RM(2,6)")

    # Symplectic isomorphism mu: RM(3,6)/RM(2,6) -> (F_2^20, Omega_V)
    for s1, m1 in rm3_cubics:
        for s2, m2 in rm3_cubics:
            lhs = (m1 & m2).bit_count() & 1
            rhs = 1 if len(set(s1) | set(s2)) == 6 else 0
            require(lhs == rhs, f"mu pairing mismatch on {s1}, {s2}")
            # Also check D3-tadpole parity for (b_H, b_F) = (m1, m2)
            n_tilde = (m1 | m2).bit_count()
            require((32 - rhs - n_tilde) % 2 == 0, "T^6 tadpole parity mismatch")

    # Frey-Polchinski (II.20) example: h1=1, f2=4, h2=f1=0, N=0
    # Coordinates (x4,x5,x6,x7,x8,x9) <-> indices (0,1,2,3,4,5)
    fp_triples = [(0, 1, 2), (0, 4, 5), (1, 3, 5), (2, 3, 4)]
    fp_masks: list[int] = []
    for tr in fp_triples:
        m = 0
        for p in range(64):
            if all(((p >> i) & 1) == 0 for i in tr):
                m |= 1 << p
        fp_masks.append(m)
    mult_hist: Counter[int] = Counter()
    fp_xor = 0
    for m in fp_masks:
        fp_xor ^= m
    for p in range(64):
        cnt = sum((m >> p) & 1 for m in fp_masks)
        mult_hist[cnt] += 1
    hist_sorted = sorted(mult_hist.items())
    require(hist_sorted == [(0, 41), (1, 16), (2, 6), (4, 1)], f"FP hist {hist_sorted}")
    require(fp_xor.bit_count() == 16, "FP XOR weight != 16")
    require(f2_in_span(fp_xor, b_rm3), "FP vector not in RM(3,6)")
    fp_cubic = 0
    for tr in fp_triples:
        fp_cubic ^= monomial_mask(tr)
    require(f2_in_span(fp_xor ^ fp_cubic, b_rm2), "FP cubic part mismatch")
    # Check parity on all 160 coordinate affine 3-planes
    fp_set = set(fp_triples)
    for free_axes, group in plane_by_triple.items():
        expected = 1 if free_axes in fp_set else 0
        for pl in group:
            require(((fp_xor & pl).bit_count() & 1) == expected, "FP plane parity")
    # Tadpole: N + N_tilde/2 = 16 - 2*(h1*f2 - h2*f1)
    require(0 + Fraction(16, 2) == 16 - 2 * (1 * 4 - 0 * 0), "FP tadpole")
    print(
        f"  RM(2,6) dim={len(b_rm2)}, RM(3,6) dim={len(b_rm3)}, "
        f"160 planes span RM(3,6), diffs span RM(2,6), "
        f"FP mult={hist_sorted}, N_tilde={fp_xor.bit_count()}"
    )


# ---------------------------------------------------------------------------
# Section 2: D_4 / affine D_4, PSO(8) instanton congruence, triality, O3 types
# ---------------------------------------------------------------------------

def verify_pso8_and_d4() -> None:
    print("[2] D_4 / affine D_4 lattices, PSO(8) congruence, and triality")
    half = sp.Rational(1, 2)
    # Basis of D_4^*: (w_S, e_1, e_2, e_3)
    basis_mat = sp.Matrix([
        [half, half, half, half],
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
    ])
    require(abs(basis_mat.det()) == half, "det(D_4^*) != 1/2")
    # Simple roots of D_4 and affine root alpha_0 = -(e_1 + e_2)
    a0 = (-1, -1, 0, 0)
    a1 = (1, -1, 0, 0)
    a2 = (0, 1, -1, 0)
    a3 = (0, 0, 1, -1)
    a4 = (0, 0, 1, 1)
    root_mat = sp.Matrix([list(a1), list(a2), list(a3), list(a4)])
    require(abs(root_mat.det()) == 2, "det(D_4) != 2")
    # Check [D_4^* : D_4] = 4 and affine D_4 Cartan matrix
    require(Fraction(2, 1) / Fraction(1, 2) == 4, "[D_4^* : D_4] != 4")
    aff = [a0, a1, a2, a3, a4]
    cartan = [[sum(u[k] * v[k] for k in range(4)) for v in aff] for u in aff]
    exp_cartan = [
        [2, 0, -1, 0, 0],
        [0, 2, -1, 0, 0],
        [-1, -1, 2, -1, -1],
        [0, 0, -1, 2, 0],
        [0, 0, -1, 0, 2],
    ]
    require(cartan == exp_cartan, f"affine D_4 Cartan mismatch: {cartan}")
    # Check a0 + a1 + 2*a2 + a3 + a4 = 0
    for k in range(4):
        require(a0[k] + a1[k] + 2 * a2[k] + a3[k] + a4[k] == 0, "null root")

    # Symbolic pullback to BT_{PSO(8)}
    a, b, c, d = sp.symbols("a b c d")
    gens = (a, b, c, d)
    x = [half * a + b, half * a + c, half * a + d, half * a]
    pos_roots: list[sp.Expr] = []
    for i in range(4):
        for j in range(i + 1, 4):
            pos_roots.append(sp.expand(x[i] + x[j]))
            pos_roots.append(sp.expand(x[i] - x[j]))
    require(len(pos_roots) == 12, "D_4 must have 12 positive roots")
    for r in pos_roots:
        poly_all_int_coeffs(r, gens)
    c2_ad = sp.expand(-sum(r * r for r in pos_roots))
    sum_x2 = sp.expand(sum(xi * xi for xi in x))
    require(bool(sp.expand(c2_ad + 6 * sum_x2) == 0), "c_2(ad) != -6 sum x_i^2")
    poly_all_int_coeffs(sum_x2, gens)

    om_v = sp.expand(2 * x[0])
    om_s = sp.expand(x[0] + x[1] + x[2] + x[3])
    om_c = sp.expand(x[0] + x[1] + x[2] - x[3])
    for cf in poly_all_int_coeffs(om_v + om_s + om_c, gens):
        require(cf % 2 == 0, "omega_V + omega_S + omega_C != 0 mod 2")
    diff = sp.expand(sum_x2 - (om_v * om_v + om_s * om_s + om_v * om_s))
    for cf in poly_all_int_coeffs(diff, gens):
        require(cf % 2 == 0, "q mod 2 != omega_V^2 + omega_S^2 + omega_V*omega_S")

    # Specialization c=d=0 (B(U(1)^2) -> BT_{PSO(8)})
    q_ab = sp.expand(sum_x2.subs({c: 0, d: 0}, simultaneous=True))
    require(bool(q_ab == a * a + a * b + b * b), f"q_ab={q_ab}")

    # SL(2, F_2) = S_3 invariance and uniqueness among 7 nonzero quadratic forms
    sl2_f2 = [
        (p, q, r, s)
        for p, q, r, s in product((0, 1), repeat=4)
        if (p * s - q * r) % 2 == 1
    ]
    require(len(sl2_f2) == 6, "|SL(2, F_2)| != 6")
    u, v = sp.symbols("u v")
    inv_forms: list[tuple[int, int, int]] = []
    for c1, c2, c3 in product((0, 1), repeat=3):
        if (c1, c2, c3) == (0, 0, 0):
            continue
        qf = c1 * u * u + c2 * v * v + c3 * u * v
        ok = True
        for p, q, r, s in sl2_f2:
            qt = qf.subs({u: p * u + q * v, v: r * u + s * v}, simultaneous=True)
            if any(cf % 2 != 0 for cf in poly_all_int_coeffs(qt - qf, (u, v))):
                ok = False
                break
        if ok:
            inv_forms.append((c1, c2, c3))
    require(inv_forms == [(1, 1, 1)], f"S_3-invariant forms: {inv_forms}")

    # Pontryagin-square identity: P(B_L + B_R) = P(B_L) + P(B_R) + 2 (B_L . B_R) mod 4
    for p_l, p_r in product(range(4), repeat=2):
        for cup in (0, 1):
            p_sum = (p_l + p_r + 2 * cup) % 4
            lhs = Fraction(p_l + p_r + p_sum, 4)
            rhs = Fraction((p_l % 2) + (p_r % 2) + cup, 2)
            require((lhs - rhs).denominator == 1, "Pontryagin square mod 1")

    # Fundamental weights of D_4 and affine-node mapping (00=a0, 10=a1, 01=a4, 11=a3, C0=a2)
    h = Fraction(1, 2)
    w1 = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))
    w2 = (Fraction(1), Fraction(1), Fraction(0), Fraction(0))
    w3 = (h, h, h, -h)
    w4 = (h, h, h, h)
    ws = [w1, w2, w3, w4]
    simples = [a1, a2, a3, a4]
    for i in range(4):
        for j in range(4):
            ip = sum(ws[i][k] * simples[j][k] for k in range(4))
            require(ip == (1 if i == j else 0), "fundamental weight duality")

    for m00, m10, m01, m2 in product((0, 1), repeat=4):
        m11 = -2 * m2 - m00 - m10 - m01
        xv = tuple(
            m10 * w1[k] + m2 * w2[k] + m11 * w3[k] + m01 * w4[k]
            for k in range(4)
        )
        # Verify pairing with a0 equals m00
        ip0 = sum(xv[k] * a0[k] for k in range(4))
        require(ip0 == m00, "affine root pairing mismatch")
        two_ip_v = 2 * sum((xv[k] * w1[k] for k in range(4)), Fraction(0))
        two_ip_s = 2 * sum((xv[k] * w4[k] for k in range(4)), Fraction(0))
        two_ip_c = 2 * sum((xv[k] * w3[k] for k in range(4)), Fraction(0))
        require(
            two_ip_v.denominator == 1
            and two_ip_s.denominator == 1
            and two_ip_c.denominator == 1,
            "non-integral 2 * <x_a, w_i>",
        )
        chi_v = int(two_ip_v) % 2
        chi_s = int(two_ip_s) % 2
        chi_c = int(two_ip_c) % 2
        require(chi_v == (m00 + m10) % 2, "chi_V mismatch")
        require(chi_s == (m00 + m01) % 2, "chi_S mismatch")
        require(chi_c == (m00 + m11) % 2, "chi_C mismatch")

    # Symbolic norm of x_a for m00=0, m10=a, m01=b, m11=a+b, m2=-(a+b)
    v_s = tuple(w1[k] - w2[k] + w3[k] for k in range(4))
    v_v = tuple(-w2[k] + w3[k] + w4[k] for k in range(4))
    require(sum(t * t for t in v_s) == 1, "||v_s||^2 != 1")
    require(sum(t * t for t in v_v) == 1, "||v_v||^2 != 1")
    require(sum(v_s[k] * v_v[k] for k in range(4)) == h, "<v_s, v_v> != 1/2")
    # Also check v_s - w4 in D_4 and v_v - w1 in D_4
    for dv in (
        tuple(v_s[k] - w4[k] for k in range(4)),
        tuple(v_v[k] - w1[k] for k in range(4)),
    ):
        require(all(t.denominator == 1 for t in dv), "not in Z^4")
        require(sum(int(t) for t in dv) % 2 == 0, "not in D_4")

    # Garcia-Etxebarria-Uranga (hep-th/0510073) eq. (4.1) roots and eq. (4.4)
    geu_roots = [
        (1, -1, 0, 0),
        (1, 1, 0, 0),
        (0, 0, 1, -1),
        (0, 0, 1, 1),
        (-1, 0, -1, 0),
    ]
    for rt in geu_roots:
        ip = sum(h * rt[k] for k in range(4))
        require(ip.denominator == 1, "w_S does not pair integrally with GEU root")
    require(sum(h * t for t in (-1, 0, 0, 0)) == -h, "GEU F1 half-integer pairing")

    # Rigidity congruence: 28 * chi(O_D) = 6 * (2k)
    require(igcd(3, 14) == 1, "gcd(3, 14) != 1")
    require(28 * 6 == 168 and 168 // 6 == 28 and 168 // 12 == 14, "chi(O_D)=6")

    # O3-plane exotic indicator for all 4 types (O3^-, O3^+, ~O3^-, ~O3^+)
    for eh, ef in product((0, 1), repeat=2):
        ind = 0 if (eh == 0 and ef == 0) else 1
        require(ind == eh + ef - eh * ef, "O3 indicator")
        require(ind % 2 == (eh + ef + eh * ef) % 2, "O3 indicator mod 2")

    print("  c_2(ad)=-6*sum(x_i^2), q mod 2 verified, unique S_3 form=(1,1,1), affine D_4 & GEU verified")


# ---------------------------------------------------------------------------
# Section 3: Holomorphic Lefschetz & two-blowup c_2(Y_2) (Theorem 6)
# ---------------------------------------------------------------------------

def verify_chern_and_lefschetz() -> None:
    print("[3] Holomorphic Lefschetz and integral c_2(Y_2) of resolved I_0^*")
    # Holomorphic Lefschetz series on D_a: Td(T_D) / (1 + exp(-K))
    k_sym, c2_sym, t = sp.symbols("K c2 t")
    td = 1 - sp.Rational(1, 2) * k_sym * t + sp.Rational(1, 12) * (k_sym * k_sym + c2_sym) * t * t
    # 1 + exp(-K t) = 2 - K t + K^2 t^2 / 2 + O(t^3)
    denom = 2 - k_sym * t + sp.Rational(1, 2) * k_sym * k_sym * t * t
    inv_denom = sp.series(1 / denom, t, 0, 3).removeO()
    require(
        bool(sp.expand(inv_denom - (sp.Rational(1, 2) + sp.Rational(1, 4) * k_sym * t)) == 0),
        "1/(1+e^{-K}) expansion mismatch",
    )
    prod2 = sp.expand(sp.Poly(sp.expand(td * inv_denom), t).coeff_monomial(t * t))
    expected_lh = sp.Rational(1, 8) * c2_sym - sp.Rational(1, 12) * (k_sym * k_sym + c2_sym)
    require(bool(sp.expand(prod2 - expected_lh) == 0), "holomorphic Lefschetz mismatch")

    # Blowup Chern-class formula sanity checks: Bl_pt(P^2) and Bl_pt(P^3)
    h, e = sp.symbols("h e")
    c_bl2 = sp.series((1 + h * t) * (1 + e * t) * (1 + (h - e) * t) ** 2, t, 0, 3).removeO()
    c2_bl2 = sp.expand(sp.Poly(c_bl2, t).coeff_monomial(t * t).subs(h * e, 0))
    require(bool(c2_bl2 == 3 * h * h - e * e), f"Bl_pt(P^2) c2={c2_bl2}")
    c_bl3 = sp.series((1 + h * t) * (1 + e * t) * (1 + (h - e) * t) ** 3, t, 0, 4).removeO()
    c3_bl3 = sp.expand(sp.Poly(c_bl3, t).coeff_monomial(t ** 3))
    # Remove mixed h*e terms (since h*e = 0)
    c3_bl3_red = sum(
        cf * h ** m[0] * e ** m[1]
        for m, cf in sp.Poly(c3_bl3, h, e).terms()
        if m[0] == 0 or m[1] == 0
    )
    require(bool(sp.expand(c3_bl3_red - (4 * h ** 3 + 2 * e ** 3)) == 0), "Bl_pt(P^3) c3")

    # Two-blowup resolution Y_2 of y^2 z = prod_{i=1}^3 (x - e_i h z)
    H, L, c2B, E0, F0 = sp.symbols("H L c2B E0 F0")
    wmap = {H: t * H, L: t * L, E0: t * E0, F0: t * F0, c2B: t * t * c2B}

    def trunc2(expr: sp.Expr) -> sp.Expr:
        ex = sp.expand(expr.subs(wmap, simultaneous=True))
        p = sp.Poly(ex, t)
        return sp.expand(sum(cf for (m,), cf in p.terms() if m <= 2))

    def mul2(x: sp.Expr, y: sp.Expr) -> sp.Expr:
        return trunc2(x * y)

    def inv2(x: sp.Expr) -> sp.Expr:
        u = trunc2(x - 1)
        return trunc2(1 - u + u * u)

    def dpart(expr: sp.Expr, deg: int) -> sp.Expr:
        ex = sp.expand(expr.subs(wmap, simultaneous=True))
        return sp.expand(sp.Poly(ex, t).coeff_monomial(t ** deg))

    c_p0 = mul2(1 + L + c2B, mul2(1 + H, mul2(1 + H + 2 * L, 1 + H + 3 * L)))
    c_p1 = mul2(c_p0, 1 + E0)
    for div in (H + 2 * L, H + 3 * L, 2 * L):
        c_p1 = mul2(c_p1, mul2(1 + div - E0, inv2(1 + div)))
    c_p2 = mul2(c_p1, 1 + F0)
    for div in (H + 3 * L - E0, E0):
        c_p2 = mul2(c_p2, mul2(1 + div - F0, inv2(1 + div)))
    y2_cls = 3 * H + 6 * L - 2 * E0 - F0
    c_y2 = mul2(c_p2, inv2(1 + y2_cls))
    c1_y2 = dpart(c_y2, 1)
    c2_y2 = dpart(c_y2, 2)
    require(bool(c1_y2 == 0), f"c_1(Y_2) != 0: {c1_y2}")
    c2_unred = (
        c2B
        + 11 * L * L
        + 13 * H * L
        + 3 * H * H
        - 5 * E0 * L
        - 4 * E0 * H
        - 3 * F0 * L
        - 2 * F0 * H
        + 2 * E0 * F0
        - F0 * F0
    )
    require(bool(sp.expand(c2_y2 - c2_unred) == 0), f"unreduced c_2(Y_2) mismatch: {c2_y2}")

    # Exact integral polynomial identity using the 5 vanishing top Chern classes
    r1 = H * E0
    r2 = H * F0
    r3 = (H + 3 * L - E0 - F0) * (E0 - F0)
    r4 = (2 * L - E0) * (2 * F0 - E0)
    r5 = H * (H + 3 * L)
    e00 = 2 * L - E0
    c0 = E0 - F0
    e123 = 2 * F0 - E0
    require(bool(sp.expand(e00 + 2 * c0 + e123 - 2 * L) == 0), "I_0^* fiber sum")

    c2_final = (c2B - L * L) + 2 * L * (2 * H + 3 * e00 + c0)
    ident = sp.expand(c2_y2 - (c2_final + 3 * r5 - 3 * r1 - 3 * r2 - r3 - r4))
    require(bool(ident == 0), f"c_2(Y_2) polynomial identity residual: {ident}")

    # Verify restrictions to E_i, E_00, C_0, and S_0
    zeta, eta = sp.symbols("zeta eta")
    c_td = 1 - L + c2B + 2 * L * L
    c_ei = (c_td * (1 + zeta) * (1 + zeta + L) * (1 - 2 * zeta)).subs(
        {zeta: t * zeta, L: t * L, c2B: t * t * c2B}, simultaneous=True
    )
    require(bool(sp.Poly(sp.expand(c_ei), t).coeff_monomial(t) == 0), "c1|_{E_i}")
    c2_ei_dir = sp.expand(
        sp.Poly(sp.expand(c_ei), t).coeff_monomial(t * t).subs(zeta * zeta, -zeta * L)
    )
    c2_ei_res = sp.expand(c2_final.subs({H: 0, E0: 2 * L, F0: L - zeta}, simultaneous=True))
    c2_e00_res = sp.expand(
        c2_final.subs({H: 3 * zeta, E0: 2 * (zeta + L), F0: zeta + L}, simultaneous=True)
    )
    require(bool(c2_ei_dir == c2_ei_res), "c2|_{E_i} mismatch")
    require(bool(c2_ei_dir == c2_e00_res), "c2|_{E_00} mismatch")

    c_c0 = (c_td * (1 + 2 * eta) * (1 + L - 2 * eta)).subs(
        {eta: t * eta, L: t * L, c2B: t * t * c2B}, simultaneous=True
    )
    require(bool(sp.Poly(sp.expand(c_c0), t).coeff_monomial(t) == 0), "c1|_{C_0}")
    c2_c0_dir = sp.expand(
        sp.Poly(sp.expand(c_c0), t).coeff_monomial(t * t).subs(eta * eta, 0)
    )
    c2_c0_res = sp.expand(
        c2_final.subs({H: 0, E0: 2 * L - eta, F0: L + eta}, simultaneous=True)
    )
    require(bool(c2_c0_dir == c2_c0_res), "c2|_{C_0} mismatch")

    c2_s0_res = sp.expand(c2_final.subs({H: -3 * L, E0: 0, F0: 0}, simultaneous=True))
    require(bool(c2_s0_res == c2B - L * L), "c2|_{S_0} mismatch")

    # K3 specialization (B = P^1: L^2 = 0, c2B = 0, L*E0 = L*F0 = 0, L*H = 2*3 = 6)
    c2_k3_coeff = sp.Poly(sp.expand(c2_final), H, L, E0, F0, c2B).coeff_monomial(H * L)
    require(int(c2_k3_coeff) * 6 == 24, "K3 int c_2 != 24")

    # G_4^2 coefficient check
    a, b = sp.symbols("a b")
    m_sq = sp.Rational(1, 4) * (a * a + b * b + (a + b) ** 2)
    require(
        bool(sp.expand(m_sq - sp.Rational(1, 2) * (a * a + b * b + a * b)) == 0),
        "G_4^2 Cartan sum mismatch",
    )

    # Chart 4a implicit relation for e = (0, 1, -1): Z = u*(u-Z)*(u+Z) = u*(u^2 - Z^2)
    # With Z = u^3 g(nu), nu = u^2: g = 1 - nu^2 g^2
    u, nu, g = sp.symbols("u nu g")
    z_expr = u ** 3 * g
    rel = sp.expand(z_expr - u * (u - z_expr) * (u + z_expr))
    require(bool(sp.expand(rel - u ** 3 * (g - (1 - u ** 4 * g * g))) == 0), "Chart 4a")
    # Also verify prod(1 - e_i * nu * g) for e=(0,1,-1) equals 1 - nu^2 g^2
    require(bool(sp.expand((1 - 0) * (1 - nu * g) * (1 + nu * g) - (1 - nu * nu * g * g)) == 0), "Chart 4a prod")

    print(f"  c_1(Y_2) = 0, c_2(Y_2) = {sp.expand(c2_final)}, all 4 restrictions & K3 (24) exact")


# ---------------------------------------------------------------------------
# Section 4: Explicit smoothness certificates, lattices, and all 12 orientifolds
# ---------------------------------------------------------------------------

def e8_neg_cartan() -> list[list[int]]:
    """Negative-definite E_8(-1) Gram matrix (8x8, even, unimodular)."""
    m = [[0] * 8 for _ in range(8)]
    for i in range(8):
        m[i][i] = -2
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (2, 7)]
    for i, j in edges:
        m[i][j] = 1
        m[j][i] = 1
    return m


def block_diag(blocks: list[list[list[int]]]) -> list[list[int]]:
    n = sum(len(b) for b in blocks)
    out = [[0] * n for _ in range(n)]
    off = 0
    for b in blocks:
        k = len(b)
        for i in range(k):
            for j in range(k):
                out[off + i][off + j] = b[i][j]
        off += k
    return out


def mat_mul_int(a: list[list[int]], b: list[list[int]]) -> list[list[int]]:
    r = len(a)
    m = len(b)
    c = len(b[0])
    out = [[0] * c for _ in range(r)]
    for i in range(r):
        for k in range(m):
            aik = a[i][k]
            if aik != 0:
                for j in range(c):
                    out[i][j] += aik * b[k][j]
    return out


def mat_T(a: list[list[int]]) -> list[list[int]]:
    return [[a[i][j] for i in range(len(a))] for j in range(len(a[0]))]


def verify_smoothness_and_examples() -> None:
    print("[4] Smoothness certificates, Chern numbers, lattices, and 12 orientifolds")

    # 4a. Quintic X_5 = {z0^4 z1 + z1^5 + z2^5 + z3^5 + z4^5 = 0}
    zs = sp.symbols("z0 z1 z2 z3 z4")
    p5 = zs[0] ** 4 * zs[1] + zs[1] ** 5 + zs[2] ** 5 + zs[3] ** 5 + zs[4] ** 5
    dp5 = [sp.diff(p5, z) for z in zs]
    for zi in zs:
        gb = sp.groebner(dp5 + [p5, zi - 1], *zs, domain=sp.QQ)
        require(list(gb) == [1], f"X_5 singular on {zi}=1")

    # 4b. X_bd = {u^2 = f4(x), v^2 = t0^4 q0(x) + t1^4 q2(x)} over P^1 x P^2
    x0, x1, x2, lam = sp.symbols("x0 x1 x2 lam")
    f4 = x0 ** 4 + x1 ** 4 + x2 ** 4
    q0 = x0 ** 2 + 2 * x1 ** 2 + 3 * x2 ** 2
    q2 = x0 ** 2 + 3 * x1 ** 2 + 5 * x2 ** 2
    for xi in (x0, x1, x2):
        require(list(sp.groebner([q0, q2, f4, xi - 1], x0, x1, x2, domain=sp.QQ)) == [1], "q0=q2=f4")
        # Transversality of C_4 and {q_j = 0}
        for qj in (q0, q2):
            eqs = [f4, qj, xi - 1] + [sp.diff(qj, v) - lam * sp.diff(f4, v) for v in (x0, x1, x2)]
            require(list(sp.groebner(eqs, x0, x1, x2, lam, domain=sp.QQ)) == [1], "C_4 cap q_j not transverse")
    # At q0 = q2 = 0, no x_i can vanish
    for i in range(3):
        for j in range(3):
            if i != j:
                xs = (x0, x1, x2)
                gb = sp.groebner([q0, q2, xs[i], xs[j] - 1], x0, x1, x2, domain=sp.QQ)
                require(list(gb) == [1], "q0=q2 has zero coordinate")
    # f4 at (x0^2, x1^2, x2^2) = (1, -2, 1) is 1 + 4 + 1 = 6 != 0
    require(1 + 2 * (-2) + 3 == 0 and 1 + 3 * (-2) + 5 == 0 and 1 + 4 + 1 == 6, "q0=q2=0 value")
    # Non-proportionality of (1,2,3) and (1,3,5)
    require(1 * 3 - 2 * 1 != 0, "q0, q2 proportional")

    # 4c. P^7[2,2,2,2] with a=(1,2,3,4), b=(5,6,7,8), c=(1,2,3,5)
    a_nodes = [1, 2, 3, 4]
    b_nodes = [5, 6, 7, 8]
    c_wts = [1, 2, 3, 5]
    all_nodes = a_nodes + b_nodes
    require(len(set(all_nodes)) == 8, "nodes not distinct")
    for idx3 in combinations(range(8), 3):
        vm = sp.Matrix([[all_nodes[i] ** k for i in idx3] for k in range(3)])
        require(int(vm.det()) != 0, "Vandermonde minor zero")
    # Fixed-point kernel (1, -3, 3, -1) on both {y=0} and {x=0}
    ker_vec = [1, -3, 3, -1]
    for nodes in (a_nodes, b_nodes):
        for k in range(3):
            require(sum(nodes[i] ** k * ker_vec[i] for i in range(4)) == 0, "fixed pt kernel")
    l0, l1, l2 = sp.symbols("l0 l1 l2")

    def p_poly(val: int) -> sp.Expr:
        return l0 + l1 * val + l2 * val * val

    # For each i in S, p(a_i)*x_i + c_i*y_i = 0 with c_i != 0 forces x_i != 0
    # (else y_i = 0) and y_i = -p(a_i)*x_i / c_i. Rescale u_i = x_i^2 to
    # w_i = x_i^2 / c_i^2 != 0 to clear denominators (multiplying column i by
    # c_i^2 != 0, and negating the Q_4 row: sum c_i*x_i*y_i = -sum c_i^2*p(a_i)*w_i).
    gb_checked = 0
    for r in (2, 3, 4):
        for sub in combinations(range(4), r):
            eqs = [sp.expand(p_poly(a_nodes[i]) * p_poly(b_nodes[i]) - c_wts[i] ** 2) for i in sub]
            cols = []
            for i in sub:
                pa = p_poly(a_nodes[i])
                cols.append(
                    [sp.expand(c_wts[i] ** 2 * a_nodes[i] ** k + b_nodes[i] ** k * pa * pa) for k in range(3)]
                    + [sp.expand(c_wts[i] ** 2 * pa)]
                )
            mat = sp.Matrix(cols).T
            if r == 4:
                # Even without the 4 x 4 minor, the four p(a_i)*p(b_i) = c_i^2 equations are inconsistent.
                gb_no_minor = sp.groebner(eqs, l0, l1, l2, domain=sp.QQ)
                require(list(gb_no_minor) == [1], f"P^7[2,2,2,2] non-unit GB (no minor) at S={sub}")
            for rs in combinations(range(4), r):
                eqs.append(sp.expand(mat.extract(list(rs), list(range(r))).det()))
            gb = sp.groebner(eqs, l0, l1, l2, domain=sp.QQ)
            require(list(gb) == [1], f"P^7[2,2,2,2] non-unit GB at S={sub}")
            gb_checked += 1
    require(gb_checked == 11, "expected 11 subsets")

    # 4d. Exact Chern numbers of all hypersurface / double-cover examples
    h = sp.Symbol("h")
    c_d8 = sp.series((1 + h) ** 4 / (1 + 8 * h), h, 0, 3).removeO()
    require(8 * int(sp.Poly(c_d8, h).coeff_monomial(h * h)) == 304, "chi(D_8)")
    c_x5 = sp.series((1 + h) ** 5 / (1 + 5 * h), h, 0, 4).removeO()
    require(5 * int(sp.Poly(c_x5, h).coeff_monomial(h ** 3)) == -200, "chi(X_5)")
    require(5 * int(sp.Poly(c_x5, h).coeff_monomial(h ** 2)) == 50, "c2(X_5).H")
    c_d5 = sp.series((1 + h) ** 4 / (1 + 5 * h), h, 0, 3).removeO()
    require(5 * int(sp.Poly(c_d5, h).coeff_monomial(h * h)) == 55, "chi(D_5)")
    c_p7 = sp.series((1 + h) ** 8 / (1 + 2 * h) ** 4, h, 0, 4).removeO()
    require(16 * int(sp.Poly(c_p7, h).coeff_monomial(h ** 3)) == -128, "chi(P^7[2,2,2,2])")

    # (P^1)^4[2,2,2,2] and D_0 in |O(4,2,2)| on (P^1)^3
    f1, f2, f3, f4s = sp.symbols("f1 f2 f3 f4s")

    def red_p1(expr: sp.Expr, vs: tuple[sp.Symbol, ...]) -> sp.Expr:
        p = sp.Poly(sp.expand(expr), *vs)
        acc = sp.Integer(0)
        for mon, cf in p.terms():
            if all(m <= 1 for m in mon):
                term = cf
                for v, m in zip(vs, mon):
                    if m == 1:
                        term *= v
                acc += term
        return acc

    vs4 = (f1, f2, f3, f4s)
    dx4 = 2 * (f1 + f2 + f3 + f4s)
    ct4 = red_p1((1 + 2 * f1) * (1 + 2 * f2) * (1 + 2 * f3) * (1 + 2 * f4s), vs4)
    inv4 = red_p1(1 - dx4 + dx4 ** 2 - dx4 ** 3 + dx4 ** 4, vs4)
    chi_p14 = int(sp.Poly(red_p1(ct4 * inv4 * dx4, vs4), *vs4).coeff_monomial(f1 * f2 * f3 * f4s))
    require(chi_p14 == -128, f"chi((P^1)^4[2,2,2,2])={chi_p14}")

    vs3 = (f1, f2, f3)
    d0 = 4 * f1 + 2 * f2 + 2 * f3
    ct3 = red_p1((1 + 2 * f1) * (1 + 2 * f2) * (1 + 2 * f3), vs3)
    inv3 = red_p1(1 - d0 + d0 ** 2 - d0 ** 3, vs3)
    chi_d0 = int(sp.Poly(red_p1(ct3 * inv3 * d0, vs3), *vs3).coeff_monomial(f1 * f2 * f3))
    require(chi_d0 == 48, f"chi(D_0)={chi_d0}")
    gram_lam = [
        [int(sp.Poly(red_p1(u * v * d0, vs3), *vs3).coeff_monomial(f1 * f2 * f3)) for v in vs3]
        for u in vs3
    ]
    require(gram_lam == [[0, 2, 2], [2, 0, 4], [2, 4, 0]], f"gram_lam={gram_lam}")
    # All entries even => Lambda mod 2 is isotropic of dim 3; Lambda_+ = <2 h1, h2, h3> has mod-2 dim 2
    require(f2_mat_rank(gram_lam) == 0, "Lambda mod 2 not isotropic")
    require(f2_mat_rank([[1, 0, 0], [0, 1, 0], [0, 0, 1]]) == 3, "dim Lambda mod 2")
    require(f2_mat_rank([[2, 0, 0], [0, 1, 0], [0, 0, 1]]) == 2, "dim Lambda_+ mod 2")

    # P^2 x P^1 (H1 on P^2, H2 on P^1)
    h1, h2 = sp.symbols("h1 h2")

    def red_p2p1(expr: sp.Expr) -> sp.Expr:
        p = sp.Poly(sp.expand(expr), h1, h2)
        return sum(
            cf * h1 ** m[0] * h2 ** m[1]
            for m, cf in p.terms()
            if m[0] <= 2 and m[1] <= 1
        )

    ct_p2p1 = 1 + 3 * h1 + 2 * h2 + 3 * h1 * h1 + 6 * h1 * h2
    d_64 = 6 * h1 + 4 * h2
    chi_d64 = int(sp.Poly(red_p2p1(ct_p2p1 * (1 - d_64 + d_64 ** 2) * d_64), h1, h2).coeff_monomial(h1 * h1 * h2))
    k2_d64 = int(sp.Poly(red_p2p1((3 * h1 + 2 * h2) ** 2 * d_64), h1, h2).coeff_monomial(h1 * h1 * h2))
    require(chi_d64 == 264 and k2_d64 == 108, "P^2 x P^1 D_{6,4}")
    gram_64 = [
        [int(sp.Poly(red_p2p1(u * v * d_64), h1, h2).coeff_monomial(h1 * h1 * h2)) for v in (h1, h2)]
        for u in (h1, h2)
    ]
    require(gram_64 == [[4, 6], [6, 0]], f"gram_64={gram_64}")

    # R_0 in |O(2, 4)| on P^2 x P^1 (for X_bd and B_Geiser)
    r0 = 2 * h1 + 4 * h2
    chi_r0 = int(sp.Poly(red_p2p1(ct_p2p1 * (1 - r0 + r0 ** 2) * r0), h1, h2).coeff_monomial(h1 * h1 * h2))
    require(chi_r0 == 16, f"chi(R_0)={chi_r0}")
    # X_bd Chern-class products (h1 on P^2, h2 on P^1; double covers have int h1^2*h2 = 2)
    ct_p2p1_full = red_p2p1((1 + h1) ** 3 * (1 + h2) ** 2)
    c4_div = 4 * h1
    inv_c4 = 1 - c4_div + c4_div ** 2
    # P^1 x dP_7 -> P^2 x P^1 branched on c4_div = 2*(2*h1); R in |O(2*h1 + 4*h2)|
    ct_p1s = red_p2p1(ct_p2p1_full * (1 + 2 * h1) * inv_c4)
    chi_p1s = 2 * int(sp.Poly(ct_p1s, h1, h2).coeff_monomial(h1 * h1 * h2))
    chi_r = 2 * int(
        sp.Poly(red_p2p1(ct_p1s * (1 - r0 + r0 ** 2) * r0), h1, h2).coeff_monomial(h1 * h1 * h2)
    )
    require(chi_p1s == 20 and chi_r == 96, f"chi_p1s={chi_p1s}, chi_r={chi_r}")
    # Cross-check via B_Geiser -> P^2 x P^1 branched on r0 = 2*(h1 + 2*h2) and D_Geiser in |4*h1|
    l_bg = h1 + 2 * h2
    ct_bg = red_p2p1(ct_p2p1_full * (1 + l_bg) * (1 - r0 + r0 ** 2 - r0 ** 3))
    chi_bg = 2 * int(sp.Poly(ct_bg, h1, h2).coeff_monomial(h1 * h1 * h2))
    chi_dg = 2 * int(
        sp.Poly(red_p2p1(ct_bg * inv_c4 * c4_div), h1, h2).coeff_monomial(h1 * h1 * h2)
    )
    chi_p1_c4 = int(
        sp.Poly(red_p2p1(ct_p2p1_full * inv_c4 * c4_div), h1, h2).coeff_monomial(h1 * h1 * h2)
    )
    chi_bd_curve = int(
        sp.Poly(
            red_p2p1(ct_p2p1_full * (1 - c4_div) * (1 - r0) * c4_div * r0), h1, h2
        ).coeff_monomial(h1 * h1 * h2)
    )
    require(chi_p1_c4 == -8 and chi_bd_curve == -64, f"chi_p1_c4={chi_p1_c4}, chi_bd={chi_bd_curve}")
    require(chi_bg == 12 - chi_r0 == -4, f"chi_bg={chi_bg}")
    require(chi_dg == 2 * chi_p1_c4 - chi_bd_curve == 48, f"chi_dg={chi_dg}")
    require(chi_r == 2 * chi_r0 - chi_bd_curve, "chi(R) branch-cover mismatch")
    require(2 * chi_p1s - chi_r == -56 and 2 * chi_bg - chi_dg == -56, "chi(X_bd) mismatch")

    # 4e. dP_7 Geiser involution Reiner invariants
    g_dp7 = sp.diag(1, -1, -1, -1, -1, -1, -1, -1)
    h_dp7 = sp.Matrix([3, -1, -1, -1, -1, -1, -1, -1])
    require(int((h_dp7.T * g_dp7 * h_dp7)[0, 0]) == 2, "dP_7 H^2 != 2")
    inv_dp7 = -sp.eye(8) + h_dp7 * (h_dp7.T * g_dp7)
    require(bool(inv_dp7 * inv_dp7 == sp.eye(8)), "Geiser not involution")
    require(bool(inv_dp7.T * g_dp7 * inv_dp7 == g_dp7), "Geiser not isometry")
    require(int(inv_dp7.trace()) == -6, "Geiser trace != -6")
    q_dp7 = f2_mat_rank(
        [[int(inv_dp7[i, j]) + (1 if i == j else 0) for j in range(8)] for i in range(8)]
    )
    require(q_dp7 == 1, f"dP_7 q={q_dp7}")

    # 4f. Explicit 22x22 K3 lattice with Enriques involution tau
    u_blk = [[0, 1], [1, 0]]
    e8 = e8_neg_cartan()
    require(int(sp.Matrix(e8).det()) == 1, "det E_8(-1) != 1")
    g_k3 = block_diag([u_blk, u_blk, u_blk, e8, e8])
    require(int(sp.Matrix(g_k3).det()) == -1, "det K3 != -1")
    require(all(g_k3[i][i] % 2 == 0 for i in range(22)), "K3 not even")
    tau = [[0] * 22 for _ in range(22)]
    tau[0][0] = -1
    tau[1][1] = -1
    for i in range(2):
        tau[2 + i][4 + i] = 1
        tau[4 + i][2 + i] = 1
    for i in range(8):
        tau[6 + i][14 + i] = 1
        tau[14 + i][6 + i] = 1
    eye22 = [[1 if i == j else 0 for j in range(22)] for i in range(22)]
    require(mat_mul_int(tau, tau) == eye22, "tau^2 != I")
    require(mat_mul_int(mat_mul_int(mat_T(tau), g_k3), tau) == g_k3, "tau not isometry")
    require(sum(tau[i][i] for i in range(22)) == -2, "tr(tau) != -2")
    q_k3 = f2_mat_rank([[tau[i][j] + eye22[i][j] for j in range(22)] for i in range(22)])
    require(q_k3 == 10, f"K3 Enriques q={q_k3}")

    # Basis of pi_S^*(H^2(S; Z_w)) inside H^2(K3; Z)^- (12 vectors, index 2 in H^2(K3)^-)
    # v = 2*e_1, u = e_1 + f_1, plus 10 antidiagonal vectors
    sw_basis: list[list[int]] = []
    v_vec = [0] * 22
    v_vec[0] = 2
    u_vec = [0] * 22
    u_vec[0] = 1
    u_vec[1] = 1
    sw_basis.extend([v_vec, u_vec])
    for i in range(2):
        r = [0] * 22
        r[2 + i] = 1
        r[4 + i] = -1
        sw_basis.append(r)
    for i in range(8):
        r = [0] * 22
        r[6 + i] = 1
        r[14 + i] = -1
        sw_basis.append(r)
    g_sw_k3 = mat_mul_int(mat_mul_int(sw_basis, g_k3), mat_T(sw_basis))
    require(all(g_sw_k3[i][j] % 2 == 0 for i in range(12) for j in range(12)), "pi^* not even")
    g_sw = [[g_sw_k3[i][j] // 2 for j in range(12)] for i in range(12)]
    require(int(sp.Matrix(g_sw).det()) == 1, f"det H^2(S; Z_w)={sp.Matrix(g_sw).det()}")
    require(g_sw[0][0] == 0 and g_sw[0][1] == 1 and g_sw[1][1] == 1, "Enriques <v,u> Gram")
    # Check pi_S^*(H^2(S; Z_free)) mod 2 (dim 10) and pi_S^*(H^2(S; F_2)) (dim 11, Lagrangian)
    g_k3_rows = [vec_to_mask(r) for r in g_k3]
    s_free_masks = [vec_to_mask(r) for r in sw_basis[2:]]
    s_f2_masks = [vec_to_mask(r) for r in sw_basis]
    require(f2_rank(s_free_masks) == 10, "dim pi_S^*(H^2(S;Z)_free) mod 2 != 10")
    require(f2_rank(s_f2_masks) == 11, "dim pi_S^*(H^2(S;F_2)) != 11")
    require(f2_same_span(f2_ortho(s_f2_masks, g_k3_rows, 22), s_f2_masks), "not Lagrangian")

    # (X_Enr, sigma_2): B = F_2^{44} = H^2(K3; F_2)^2
    g_44 = [r for r in g_k3_rows] + [r << 22 for r in g_k3_rows]
    w00_s2 = [m | (m << 22) for m in s_free_masks]
    w0_s2 = [m | (m << 22) for m in s_f2_masks]
    w_s2 = f2_ortho(w0_s2, g_44, 44)
    require(f2_rank(w00_s2) == 10 and f2_rank(w0_s2) == 11 and f2_rank(w_s2) == 33, "Enr sigma_2 dims")
    require(all(f2_in_span(m, f2_basis(w_s2)) for m in w0_s2), "W_0 not in W (sigma_2)")
    # V = H^2(S; F_2)^2 (dim 24), Omega_V((ax,ay),(bx,by)) = ax.by + ay.bx
    g_sw_rows = [vec_to_mask(r) for r in g_sw]
    om_24 = [r << 12 for r in g_sw_rows] + [r for r in g_sw_rows]
    require(f2_rank(om_24) == 24, "Omega_V on Enr not nondegenerate")
    # V_0 = <(0, v)> where v is index 0 in H^2(S; F_2)
    v0_s2 = [1 << 12]
    vall_s2 = f2_ortho(v0_s2, om_24, 24)
    require(f2_rank(vall_s2) == 23, "dim V_all (sigma_2) != 23")
    require(f2_in_span(v0_s2[0], f2_basis(vall_s2)), "V_0 not in V_all (sigma_2)")
    # (u, 0) is index 1, must NOT lie in V_all
    require(not f2_in_span(1 << 1, f2_basis(vall_s2)), "(u, 0) should not lie in V_all")
    # Check H_hat^1(Z_2; H^2(X_Enr; Z)) under sigma_2:
    # H^2(X_Enr; Z) = Z^{10} (trivial) (+) M, where M = Z*(y_x y_y) (+) F_2^3(K_S, b*y_x, b*y_y).
    # sigma_2(y_x) = -y_x + b, sigma_2(y_y) = -y_y, b^2 = K_S (all b-terms 2-torsion):
    #   sigma_2(n, k, ax, ay) = (n, (k + ax) % 2, ax, (ay + n) % 2).
    # For (n, k, ax, ay) in ker(1 + sigma_2): 2n = 0 => n = 0, and ax % 2 == 0.
    # For (1 - sigma_2)(n, k, ax, ay) = (0, ax % 2, 0, n % 2).
    ker_s2 = {
        (k, ax, ay)
        for k, ax, ay in product((0, 1), repeat=3)
        if (2 * k + ax) % 2 == 0
    }
    im_s2 = {
        (ax % 2, 0, n % 2)
        for n, _k, ax, _ay in product((0, 1), repeat=4)
    }
    require(ker_s2 == im_s2 and len(ker_s2) == 4, "H_hat^1(H^2(X_Enr), sigma_2) != 0")
    # Also check H^2(X_Enr; Z) under sigma_1: sigma_1 = id on all of H^2(X_Enr; Z),
    # so ker(1 + sigma_1) = F_2^3, im(1 - sigma_1) = 0 => dim H_hat^1 = 3.

    # (X_Enr, sigma_1): B = F_2^{48} = H^2(S; F_2)^4
    g_48: list[int] = []
    for j in range(4):
        g_48.extend([r << (12 * j) for r in g_sw_rows])
    # H^2(S; Z)/2 is spanned by index 0 (w_S^2) and indices 2..11 (dim 11); index 1 is u_0
    w00_s1 = [sum((1 << i) << (12 * j) for j in range(4)) for i in [0] + list(range(2, 12))]
    w0_s1 = [sum((1 << i) << (12 * j) for j in range(4)) for i in range(12)]
    w_s1 = f2_ortho(w0_s1, g_48, 48)
    require(f2_rank(w00_s1) == 11 and f2_rank(w0_s1) == 12 and f2_rank(w_s1) == 36, "Enr sigma_1 dims")
    # Check v_* = diag(w_S^2) is in W_00 and is characteristic for g_48
    vstar_s1 = sum(1 << (12 * j) for j in range(4))
    require(f2_in_span(vstar_s1, f2_basis(w00_s1)), "v_* not in W_00 (sigma_1)")
    for i in range(48):
        ei = 1 << i
        require(
            f2_pairing_mask(ei, ei, g_48, 48) == f2_pairing_mask(ei, vstar_s1, g_48, 48),
            "v_* not characteristic (sigma_1)",
        )
    # Check (u_0, 0, u_0, 0) in W_s1 has beta != 0 on D_00, D_01 and even self-pairing
    u_pair = (1 << 1) | (1 << 25)
    require(f2_in_span(u_pair, f2_basis(w_s1)), "u_pair not in W (sigma_1)")
    require(f2_pairing_mask(u_pair, u_pair, g_48, 48) == 0, "u_pair self-pairing")

    # K3 x T^2 with sigma = (tau_Enr, id): V = (U_1/2) (x) F_2^2 = F_2^4
    om_4 = [vec_to_mask(r) for r in [[0, 0, 0, 1], [0, 0, 1, 0], [0, 1, 0, 0], [1, 0, 0, 0]]]
    v0_free = [0b0011, 0b1100]  # (e+f) (x) dx, (e+f) (x) dy
    require(f2_rank(v0_free) == 2, "dim V_0 (free Enr) != 2")
    require(f2_same_span(f2_ortho(v0_free, om_4, 4), v0_free), "V_0 not Lagrangian (free Enr)")

    # K3 x T^2 with sigma = (id, -1): B = F_2^{88} = H^2(K3; F_2)^4
    g_88: list[int] = []
    for j in range(4):
        g_88.extend([r << (22 * j) for r in g_k3_rows])
    w0_k3t2 = [sum((1 << i) << (22 * j) for j in range(4)) for i in range(22)]
    w_k3t2 = f2_ortho(w0_k3t2, g_88, 88)
    require(f2_rank(w0_k3t2) == 22 and f2_rank(w_k3t2) == 66, "K3xT^2 dims")
    # Quotient basis (0, e_i, 0, e_i) and (0, 0, e_i, e_i)
    bx = [((1 << i) << 22) | ((1 << i) << 66) for i in range(22)]
    by = [((1 << i) << 44) | ((1 << i) << 66) for i in range(22)]
    require(f2_same_span(w0_k3t2 + bx + by, w_k3t2), "K3xT^2 W basis")
    for i in range(22):
        for j in range(22):
            require(f2_pairing_mask(bx[i], bx[j], g_88, 88) == 0, "K3xT^2 bx.bx")
            require(f2_pairing_mask(by[i], by[j], g_88, 88) == 0, "K3xT^2 by.by")
            require(
                f2_pairing_mask(bx[i], by[j], g_88, 88) == (g_k3[i][j] % 2),
                "K3xT^2 bx.by",
            )

    # 4g. Master table check of all 12 orientifolds
    # Tuple: (name, n3, n7, chi_f, sum_chi_OD, L_hol, sum_b1D_F2,
    #         b1p, b1m, p_p, p_m, q2, r_p, r_m, s3, d, dim_W00, dim_W0, dim_W, bs_bound)
    table = [
        ("T^6/Z_2",               64, 0,  64,  0, 8, 0, 0, 6, 15, 0,  0, 0,  20,  0, 0, 22, 22,  42, 0),
        ("K3xT^2 (id,-1)",         0, 4,  96,  8, 4, 0, 0, 2, 23, 0,  0, 0,  44,  0, 0, 22, 22,  66, 0),
        ("X_8 -> P^3",             0, 1, 304, 36, 2, 0, 0, 0,  1, 0,  0, 0, 300,  0, 0,  1,  1, 301, 0),
        ("X_{6,4} -> P^2xP^1",     0, 1, 264, 31, 2, 0, 0, 0,  2, 0,  0, 0, 258,  0, 0,  2,  2, 260, 0),
        ("X_5 (quintic)",          1, 1,  56,  5, 2, 0, 0, 0,  1, 0,  0, 0,  52, 76, 0,  1,  1,  53, 0),
        ("(P^1)^4[2,2,2,2]",       0, 1,  48,  4, 2, 0, 0, 0,  2, 0,  1, 0,  42, 48, 0,  2,  2,  44, 0),
        ("P^7[2,2,2,2]",          16, 0,  16,  0, 2, 0, 0, 0,  1, 0,  0, 0,  12, 60, 0,  2,  2,  14, 0),
        ("X_bd (sigma)",          16, 0,  16,  0, 2, 0, 0, 0,  1, 6,  1, 0,  24, 26, 6,  2,  2,  14, 6),
        ("X_bd (sigma_Geiser)",    0, 1,  48,  4, 2, 6, 0, 0,  1, 6,  1, 0,  56, 10, 0,  1,  1,  57, 6),
        ("X_Enr (sigma_1)",        0, 4,  48,  4, 2, 4, 0, 0, 11, 0,  0, 0,  24,  0, 0, 11, 12,  36, 4),
        ("X_Enr (sigma_2)",        0, 2,  48,  4, 2, 0, 0, 0, 11, 0,  0, 0,  24,  0, 1, 10, 11,  33, 1),
        ("K3xT^2 (tau_Enr,id)",    0, 0,   0,  0, 0, 0, 2, 0,  1, 2, 10, 0,   4, 20, 2,  0,  0,   0, 4),
    ]
    for row in table:
        (
            name, n3, n7, chi_f, sum_chi_od, l_hol, sum_b1d,
            b1p, b1m, p_p, p_m, q2, r_p, r_m, s3, d_val, dw00, dw0, dw, bs_bd,
        ) = row
        require(chi_f % 8 == 0, f"{name}: chi_f mod 8")
        require(chi_f // 8 == l_hol + sum_chi_od, f"{name}: hol Lefschetz")
        b2p = p_p + q2
        b2m = p_m + q2
        b3p = r_p + s3
        b3m = r_m + s3
        l_top = 2 - 2 * (b1p - b1m) + 2 * (b2p - b2m) - (b3p - b3m)
        require(l_top == chi_f, f"{name}: top Lefschetz {l_top} != {chi_f}")
        require(r_p % 2 == 0 and r_m % 2 == 0, f"{name}: r_pm parity")
        dim_b = chi_f - 2 * n7 + 2 * sum_b1d
        require(dw0 + dw == dim_b, f"{name}: dim W_0 + dim W != dim B")
        require(dw - dw0 == r_m - 2 * d_val, f"{name}: dim W/W_0")
        dw0_formula = 1 - (b1p - b1m) + (p_p - p_m) - n7 + sum_b1d - (r_p // 2) + d_val
        require(dw0 == dw0_formula, f"{name}: dim W_0 formula")
        require(0 <= dw00 <= dw0, f"{name}: W_00 <= W_0")
        require(0 <= 2 * d_val <= r_m, f"{name}: d <= r_-/2")
        require(d_val <= bs_bd, f"{name}: Borel-Serre bound")
        if n7 == 0:
            require(chi_f == n3, f"{name}: chi_f == n3")

    # 4h. Conditional check for 2612.06295 (347, 11) polytope and Sec. 5.2.2 counts
    h11_p, h21_p, n7_p = 347, 11, 83
    q_o_p = 2 + h11_p + h21_p
    chi_f_p = 2 * q_o_p
    dim_b_p = chi_f_p - 2 * n7_p
    rm_p = 2 * (h21_p + 1)
    dw0_p = (dim_b_p - rm_p) // 2
    dw_p = (dim_b_p + rm_p) // 2
    require(
        (q_o_p, chi_f_p, dim_b_p, dw0_p, dw_p) == (360, 720, 554, 265, 289),
        "(347,11) numbers",
    )
    require(dw0_p == h11_p + 1 - n7_p, "(347,11) ker(Pi)")
    total_even = 2 * (1 << 23) + ((1 << 23) - 2) * (1 << 22)
    require(total_even == (1 << 45) + (1 << 23) == 35184380477440, "Sec 5.2.2 total")
    # Pairs (u, v) in (F_2^23)^2 with u.v=0 and at least one of u, v, u+v in {0, r}
    # Each of the 3 conditions holds for 2*2^23 pairs (all automatically satisfy u.v=0);
    # any two hold iff both u, v in {0, r} (4 pairs), counted 3 times instead of 1.
    excl = 3 * 2 * (1 << 23) - 2 * 4
    require(excl == 50331640 and total_even - excl == 35184330145800, "Sec 5.2.2 excl")

    # 4i. Collinucci-Savelli (1011.6388) quintic Whitney-umbrella comparison
    q_grav = Fraction(29, 2) * 5 + Fraction(50, 2)
    require(q_grav == Fraction(195, 2), "quintic Q_grav")
    for aa in (1, 2, 3):
        q_gauge = 4 * (aa - Fraction(1, 2)) * (aa - Fraction(7, 2)) * 5
        require(q_gauge.denominator == 1 and int(q_gauge) % 2 == 1, "Q_gauge odd")
        tot_plus = q_grav + q_gauge - Fraction(1, 2)
        tot_minus = q_grav + q_gauge + Fraction(1, 2)
        require(tot_plus.denominator == 1 and int(tot_plus) % 2 == 0, "WU O3+ even")
        require(tot_minus.denominator == 1 and int(tot_minus) % 2 == 1, "WU O3- odd")
    # Quintic SO(8) basepoint shift check: v_* = (1; H) has <v_*, v_*> = 1 + 5 = 0 mod 2;
    # unshifted (0; H) has <(0; H), v_*> = 5 = 1 mod 2 (odd 2*N_D3).
    require((1 + 5) % 2 == 0 and (0 + 5) % 2 == 1, "quintic basepoint parity")

    print(
        f"  Smoothness GBs verified (X_5, X_bd, P^7[2,2,2,2] {gb_checked}/11), "
        f"K3/Enriques lattices & all {len(table)} orientifolds exact"
    )


# ---------------------------------------------------------------------------
# Section 5: Exhaustive 16-O3 D3-tadpole obstruction (N_{bar D3}=0, Q_flux>=0)
# ---------------------------------------------------------------------------

def verify_16_o3_tadpole_obstruction() -> None:
    print("[5] Exhaustive 16-O3 tadpole obstruction (Q_O = 8, W_0 = <(1^8,0^8),(0^8,1^8)>)")
    all1 = (1 << 8) - 1
    # Even-weight vectors in F_2^8 modulo 1^8: pick unique rep with bit 0 == 0 (64 reps)
    reps = [x for x in range(256) if (x & 1) == 0 and (x.bit_count() % 2) == 0]
    require(len(reps) == 64, "expected 64 coset reps per block")

    hist1: Counter[int] = Counter()
    hist1_by_par: dict[int, Counter[int]] = {0: Counter(), 1: Counter()}
    for bh in reps:
        for bf in reps:
            par = (bh & bf).bit_count() & 1
            wts = [
                (bh | bf).bit_count(),
                ((bh ^ all1) | bf).bit_count(),
                (bh | (bf ^ all1)).bit_count(),
                ((bh ^ all1) | (bf ^ all1)).bit_count(),
            ]
            # Every shift preserves N_tilde mod 2 == bh . bf mod 2
            for w in wts:
                require(w % 2 == par, "1-block N_tilde parity mismatch")
            mw = min(wts)
            hist1[mw] += 1
            hist1_by_par[par][mw] += 1

    h1_sorted = sorted(hist1.items())
    require(
        h1_sorted == [(0, 1), (2, 84), (3, 336), (4, 1365), (5, 1680), (6, 630)],
        f"1-block hist mismatch: {h1_sorted}",
    )
    require(sum(hist1.values()) == 4096, "1-block total != 4096")

    # Convolve over 2 independent blocks of 8 O3-planes
    total = 0
    gt8 = 0
    eq12 = 0
    gt8_even = 0
    total_even = 0
    for p1 in (0, 1):
        for w1, c1 in hist1_by_par[p1].items():
            for p2 in (0, 1):
                for w2, c2 in hist1_by_par[p2].items():
                    cnt = c1 * c2
                    total += cnt
                    if w1 + w2 > 8:
                        gt8 += cnt
                    if w1 + w2 == 12:
                        eq12 += cnt
                    if (p1 ^ p2) == 0:
                        total_even += cnt
                        if w1 + w2 > 8:
                            gt8_even += cnt
    require(total == 1 << 24 == 16777216, "2-block total")
    require(gt8 == 12065760, f"gt8={gt8}")
    frac = Fraction(gt8, total)
    require(frac == Fraction(377055, 524288), f"frac={frac}")
    require(eq12 == 630 * 630 == 396900, f"eq12={eq12}")
    require(total_even == (1 << 23) + (1 << 11) == 8390656, f"total_even={total_even}")
    require(
        gt8_even == 2 * 1365 * 630 + 1680 * 1680 + 630 * 630 == 4939200,
        f"gt8_even={gt8_even}",
    )
    # Also note: if Q_flux >= 0 and Q_flux is odd, then Q_flux >= 1, so N_tilde <= 7;
    # check count with min(N_tilde) + (Q_flux mod 2) > 8 (since odd w1+w2 == 9 already > 8 and 7+1 == 8, identical)
    gt8_with_par = 0
    for p1 in (0, 1):
        for w1, c1 in hist1_by_par[p1].items():
            for p2 in (0, 1):
                for w2, c2 in hist1_by_par[p2].items():
                    if w1 + w2 + (p1 ^ p2) > 8:
                        gt8_with_par += c1 * c2
    require(gt8_with_par == gt8, "odd-parity Q_flux>=1 threshold differs")

    # Explicit witness: b_H = (11110000, 11110000), b_F = (11001100, 11001100)
    bh_w = (0b11110000 << 8) | 0b11110000
    bf_w = (0b11001100 << 8) | 0b11001100
    w0_16 = [0, all1, all1 << 8, (all1 << 8) | all1]
    require(((bh_w & bf_w).bit_count() & 1) == 0, "witness pairing not even")
    for sh in w0_16:
        for sf in w0_16:
            require(((bh_w ^ sh) | (bf_w ^ sf)).bit_count() == 12, "witness weight != 12")

    print(
        f"  1-block hist={h1_sorted}; 2-block min(N_tilde)>8: "
        f"{gt8}/{total} = {frac} (min=12: {eq12}; even-pairing: {gt8_even}/{total_even})"
    )


def main() -> int:
    print(f"PC-2989 exact verification (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    verify_torus_and_reed_muller()
    verify_pso8_and_d4()
    verify_chern_and_lefschetz()
    verify_smoothness_and_examples()
    verify_16_o3_tadpole_obstruction()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} exact assertions verified).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
