#!/usr/bin/env python3
"""Standalone exact symbolic and rational verification script for PC-3466.

Every computation in this script uses exact arithmetic (Python stdlib
``fractions.Fraction`` and ``sympy`` exact rationals/symbolics): zero
floating-point literals, zero floating-point divisions, zero ``assert``
statements, zero randomness, and zero external I/O or network calls.

Classification of checks:
  The proof in ``proof.md`` is purely analytical and self-contained; none of
  its steps relies on a computer-assisted numerical enclosure.  Accordingly:
  - [ALGEBRAIC-IDENTITY] checks verify exact symbolic/rational identities
    stated and proved analytically in ``proof.md`` (confirming every sign,
    prefactor, determinant, and cancellation).
  - [CONSISTENCY] checks test those identities on concrete exact metrics
    (4D NHEK, 5D unequal-spin and cohomogeneity-1 NHMP, 4D Schwarzschild,
    and 7D cohomogeneity-1 NHMP with nonzero axial labels m = (2, -2, 0)),
    including negative checks confirming that omitted terms are detected.

Run offline with:
    python -I -B verify.py
    python -I -B -O verify.py
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import sys
import sympy as sp


CHECK_COUNT = 0
ZERO = Fraction(0)
ONE = Fraction(1)
HALF = Fraction(1, 2)
S_HALF = sp.Rational(1, 2)


def require(cond: bool, msg: str) -> None:
    """Raise RuntimeError if an exact verification condition fails."""
    global CHECK_COUNT
    if not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def require_zero_sym(expr: sp.Expr, msg: str, simplify: bool = False) -> None:
    """Verify that a SymPy expression is identically zero."""
    val = sp.simplify(expr) if simplify else sp.expand(expr)
    require(val == 0, f"{msg}: got {val}")


class DetLCG:
    """Deterministic integer sequence generator (no stdlib random import)."""

    def __init__(self, seed: int) -> None:
        self.state = seed % (2**31)

    def next_int(self, bound: int = 5) -> int:
        self.state = (1103515245 * self.state + 12345) % (2**31)
        span = 2 * bound + 1
        return ((self.state >> 8) % span) - bound

    def next_frac(self, bound: int = 5) -> Fraction:
        return Fraction(self.next_int(bound))


# ---------------------------------------------------------------------------
# Suite 1: Penrose-wave algebraic identities (exact Fraction, D = 4, 5, 6, 7)
# ---------------------------------------------------------------------------
def suite_1_penrose_algebra() -> None:
    """Verify all 16 sub-terms of delta Q_{0(i|0|j)} and [nabla_0, nabla_1]R."""
    for dim in (4, 5, 6, 7):
        m = dim - 2
        eta = [[0] * dim for _ in range(dim)]
        eta[0][1] = 1
        eta[1][0] = 1
        for i in range(m):
            eta[2 + i][2 + i] = 1

        def dual(a: int) -> int:
            return 1 - a if a < 2 else a

        def bw(a: int) -> int:
            return 1 if a == 0 else (-1 if a == 1 else 0)

        def proj_riem(raw):
            b_arr = [[[[ZERO] * dim for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
            eighth = Fraction(1, 8)
            for a, b, c, d in itertools.product(range(dim), repeat=4):
                v1 = raw[a][b][c][d] - raw[b][a][c][d] - raw[a][b][d][c] + raw[b][a][d][c]
                v2 = raw[c][d][a][b] - raw[d][c][a][b] - raw[c][d][b][a] + raw[d][c][b][a]
                b_arr[a][b][c][d] = (v1 + v2) * eighth
            r_arr = [[[[ZERO] * dim for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
            third = Fraction(1, 3)
            for a, b, c, d in itertools.product(range(dim), repeat=4):
                r_arr[a][b][c][d] = b_arr[a][b][c][d] - (
                    b_arr[a][b][c][d] + b_arr[a][c][d][b] + b_arr[a][d][b][c]
                ) * third
            return r_arr

        def make_weyl(r_arr):
            ric = [
                [sum(r_arr[a][b][c][dual(b)] for b in range(dim)) for c in range(dim)]
                for a in range(dim)
            ]
            rs = sum(ric[a][dual(a)] for a in range(dim))
            c1 = Fraction(1, dim - 2)
            c2 = Fraction(1, (dim - 1) * (dim - 2))
            w_arr = [[[[ZERO] * dim for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
            for a, b, c, d in itertools.product(range(dim), repeat=4):
                kn = (
                    eta[a][c] * ric[b][d]
                    - eta[a][d] * ric[b][c]
                    - eta[b][c] * ric[a][d]
                    + eta[b][d] * ric[a][c]
                )
                gg = eta[a][c] * eta[b][d] - eta[a][d] * eta[b][c]
                w_arr[a][b][c][d] = r_arr[a][b][c][d] - kn * c1 + rs * gg * c2
            return w_arr

        def m_terms(x_arr, y_arr, a: int, b: int, c: int, d: int):
            t1 = t2 = t3 = t4 = ZERO
            for e in range(dim):
                f = dual(e)
                for p in range(dim):
                    q = dual(p)
                    t1 += x_arr[f][a][e][q] * y_arr[p][b][c][d]
                    t2 += x_arr[f][a][b][q] * y_arr[e][p][c][d]
                    t3 += x_arr[f][a][c][q] * y_arr[e][b][p][d]
                    t4 += x_arr[f][a][d][q] * y_arr[e][b][c][p]
            return t1, t2, t3, t4

        for trial in (1, 2):
            gen = DetLCG(10007 * dim + 131 * trial)
            raw0 = [
                [[[gen.next_frac(6) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
                for _ in range(dim)
            ]
            r0 = make_weyl(proj_riem(raw0))
            for a, b, c, d in itertools.product(range(dim), repeat=4):
                if bw(a) + bw(b) + bw(c) + bw(d) > 0:
                    r0[a][b][c][d] = ZERO
            for a in range(dim):
                for c in range(dim):
                    require(
                        sum(r0[a][b][c][dual(b)] for b in range(dim)) == ZERO,
                        f"D={dim} type-II R0 Ricci-flat ({a},{c})",
                    )
            raw1 = [
                [[[gen.next_frac(6) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
                for _ in range(dim)
            ]
            dr = proj_riem(raw1)

            phi = [[r0[0][2 + i][1][2 + j] for j in range(m)] for i in range(m)]
            phi_s = [[(phi[i][j] + phi[j][i]) * HALF for j in range(m)] for i in range(m)]
            phi_a = [[(phi[i][j] - phi[j][i]) * HALF for j in range(m)] for i in range(m)]
            phi0 = r0[0][1][0][1]
            require(phi0 == sum(phi[i][i] for i in range(m)), f"D={dim} Phi = tr(Phi_ij)")

            om = [[dr[0][2 + i][0][2 + j] for j in range(m)] for i in range(m)]
            s00 = sum(om[i][i] for i in range(m))
            require(s00 == sum(dr[0][b][0][dual(b)] for b in range(dim)), f"D={dim} tr(Om)=S00")
            require(s00 != ZERO, f"D={dim} trial={trial} nontrivial S00")

            nonzero_q = False
            for i in range(m):
                for j in range(m):
                    ii, jj = 2 + i, 2 + j
                    require(r0[0][1][ii][jj] == 2 * phi_a[i][j], f"D={dim} R_01ij=2PhiA")
                    require(
                        2 * phi_s[i][j] + sum(r0[ii][2 + k][jj][2 + k] for k in range(m)) == ZERO,
                        f"D={dim} 2PhiS + Phi_ikjk = 0",
                    )
                    a1, a2, a3, a4 = m_terms(r0, dr, 0, ii, 0, jj)
                    b1, b2, b3, b4 = m_terms(dr, r0, 0, ii, 0, jj)
                    c1, c2, c3, c4 = m_terms(r0, dr, ii, 0, 0, jj)
                    d1, d2, d3, d4 = m_terms(dr, r0, ii, 0, 0, jj)
                    r4_om = sum(
                        r0[ii][2 + k][jj][2 + l] * om[k][l] for k in range(m) for l in range(m)
                    )
                    phi_om_ij = sum(phi[i][k] * om[k][j] for k in range(m))
                    phi_om_ji = sum(phi[j][k] * om[k][i] for k in range(m))
                    pa_om_ij = sum(phi_a[i][k] * om[k][j] for k in range(m))
                    pa_om_ji = sum(phi_a[j][k] * om[k][i] for k in range(m))
                    require(
                        (a1, a2, a3, a4) == (ZERO, -phi_om_ij, -phi0 * om[i][j], -2 * pa_om_ji),
                        f"D={dim} M(R0,dR,0,i,0,j)",
                    )
                    require(
                        (b1, b2, b3, b4) == (s00 * phi[j][i], -phi_om_ji, -r4_om, -2 * pa_om_ij),
                        f"D={dim} M(dR,R0,0,i,0,j)",
                    )
                    require(
                        (c1, c2, c3, c4) == (ZERO, phi_om_ij, 2 * pa_om_ij, r4_om),
                        f"D={dim} M(R0,dR,i,0,0,j)",
                    )
                    require(
                        (d1, d2, d3, d4) == (ZERO, phi_om_ji, 2 * pa_om_ji, phi0 * om[i][j]),
                        f"D={dim} M(dR,R0,i,0,0,j)",
                    )
                    dq_raw = (
                        (a1 + a2 + a3 + a4)
                        + (b1 + b2 + b3 + b4)
                        - (c1 + c2 + c3 + c4)
                        - (d1 + d2 + d3 + d4)
                    )
                    if dq_raw != ZERO:
                        nonzero_q = True
                    # Symmetrized check
                    comm = ZERO
                    for p in range(dim):
                        q = dual(p)
                        comm += (
                            r0[0][1][0][q] * dr[p][ii][0][jj]
                            + r0[0][1][ii][q] * dr[0][p][0][jj]
                            + r0[0][1][0][q] * dr[0][ii][p][jj]
                            + r0[0][1][jj][q] * dr[0][ii][0][p]
                            + dr[0][1][0][q] * r0[p][ii][0][jj]
                            + dr[0][1][ii][q] * r0[0][p][0][jj]
                            + dr[0][1][0][q] * r0[0][ii][p][jj]
                            + dr[0][1][jj][q] * r0[0][ii][0][p]
                        )
                    require(
                        comm == 2 * phi0 * om[i][j] + 2 * (pa_om_ij + pa_om_ji),
                        f"D={dim} [nabla_0, nabla_1]R",
                    )
            require(nonzero_q, f"D={dim} nontrivial dQ")
    print("[PASS] Suite 1 [ALGEBRAIC-IDENTITY]: Penrose-wave 16 sub-terms and [nabla_0,nabla_1]R (D=4,5,6,7, exact Fraction)")


# ---------------------------------------------------------------------------
# Exact 2-variable truncated Taylor jet over Q (for (R, x) with exp(w.z) modes)
# ---------------------------------------------------------------------------
class Jet2Q:
    """Truncated bivariate Taylor series in (dR, dx) of total degree <= order."""

    def __init__(self, order: int) -> None:
        self.order = order
        self.exps = [
            (i, d - i) for d in range(order + 1) for i in range(d + 1)
        ]
        self.idx = {e: k for k, e in enumerate(self.exps)}
        self.n = len(self.exps)
        self.zero = [ZERO] * self.n
        self.mul_table = []
        for a, (i1, j1) in enumerate(self.exps):
            row = []
            for b, (i2, j2) in enumerate(self.exps):
                if i1 + j1 + i2 + j2 <= order:
                    row.append((b, self.idx[(i1 + i2, j1 + j2)]))
            self.mul_table.append(row)

    def const(self, c: Fraction) -> list[Fraction]:
        out = [ZERO] * self.n
        out[0] = c
        return out

    def var(self, axis: int, c0: Fraction) -> list[Fraction]:
        out = [ZERO] * self.n
        out[0] = c0
        if self.order >= 1:
            out[self.idx[(1, 0) if axis == 0 else (0, 1)]] = ONE
        return out

    def is_zero(self, a: list[Fraction]) -> bool:
        return all(v == ZERO for v in a)

    def add(self, a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
        return [x + y for x, y in zip(a, b)]

    def sub(self, a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
        return [x - y for x, y in zip(a, b)]

    def scale(self, a: list[Fraction], c: Fraction) -> list[Fraction]:
        if c == ZERO:
            return [ZERO] * self.n
        return [x * c for x in a]

    def mul(self, a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
        out = [ZERO] * self.n
        for ia, va in enumerate(a):
            if va == ZERO:
                continue
            for ib, ik in self.mul_table[ia]:
                vb = b[ib]
                if vb != ZERO:
                    out[ik] += va * vb
        return out

    def inv(self, a: list[Fraction]) -> list[Fraction]:
        c = a[0]
        require(c != ZERO, "Jet2Q.inv of zero constant term")
        cinv = ONE / c
        u = [-v * cinv for v in a]
        u[0] = ZERO
        res = self.const(ONE)
        p = u
        for _ in range(self.order):
            res = self.add(res, p)
            p = self.mul(p, u)
        return self.scale(res, cinv)

    def diff(self, a: list[Fraction], axis: int, out_jr: "Jet2Q") -> list[Fraction]:
        out = [ZERO] * out_jr.n
        for k, (i, j) in enumerate(out_jr.exps):
            if axis == 0:
                out[k] = a[self.idx[(i + 1, j)]] * (i + 1)
            else:
                out[k] = a[self.idx[(i, j + 1)]] * (j + 1)
        return out

    def proj(self, a: list[Fraction], out_jr: "Jet2Q") -> list[Fraction]:
        return a[: out_jr.n]


def _mat_inv_q(mat: list[list[Fraction]]) -> list[list[Fraction]]:
    d = len(mat)
    aug = [list(mat[i]) + [ONE if i == j else ZERO for j in range(d)] for i in range(d)]
    for col in range(d):
        piv = next((r for r in range(col, d) if aug[r][col] != ZERO), None)
        require(piv is not None, "singular rational matrix")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [v / pv for v in aug[col]]
        for r in range(d):
            if r != col and aug[r][col] != ZERO:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * d)]
    return [row[d:] for row in aug]


def _jet_mat_inv(jr: Jet2Q, mat):
    d = len(mat)
    m0 = [[mat[i][j][0] for j in range(d)] for i in range(d)]
    m0i = _mat_inv_q(m0)
    # U = -m0i * (mat - m0)
    u = [[jr.const(ZERO) for _ in range(d)] for _ in range(d)]
    for i in range(d):
        for j in range(d):
            s = [ZERO] * jr.n
            for k in range(d):
                c = m0i[i][k]
                if c != ZERO:
                    for t in range(1, jr.n):
                        s[t] -= c * mat[k][j][t]
            u[i][j] = s
    res = [[jr.const(ONE if i == j else ZERO) for j in range(d)] for i in range(d)]
    p = u
    for _ in range(jr.order):
        for i in range(d):
            for j in range(d):
                res[i][j] = jr.add(res[i][j], p[i][j])
        nxt = [[jr.const(ZERO) for _ in range(d)] for _ in range(d)]
        for i in range(d):
            for j in range(d):
                s = [ZERO] * jr.n
                for k in range(d):
                    if not jr.is_zero(p[i][k]) and not jr.is_zero(u[k][j]):
                        s = jr.add(s, jr.mul(p[i][k], u[k][j]))
                nxt[i][j] = s
        p = nxt
    out = [[jr.const(ZERO) for _ in range(d)] for _ in range(d)]
    for i in range(d):
        for j in range(d):
            s = [ZERO] * jr.n
            for k in range(d):
                c = m0i[k][j]
                if c != ZERO:
                    for t in range(jr.n):
                        s[t] += res[i][k][t] * c
            out[i][j] = s
    return out


# ---------------------------------------------------------------------------
# Suite 2: Exact rational NH geometry, O_G(tilde_Om) = S_G(dR), H = S_G^dag(Pi),
#          and Durkee-Reall separation on 4D NHEK & 5D unequal-spin NHMP
# ---------------------------------------------------------------------------
def _verify_nh_exact(
    name: str,
    dim: int,
    r0_val: Fraction,
    build_fn,
    weights: list[Fraction],
    weights_a0: list[Fraction],
    seed: int,
    expect_tf_phis: bool,
) -> None:
    """Verify exact identities in a square-root-free boosted null frame.

    Coords: 0 = T, 1 = R, 2 = x (non-Killing horizon coord), 3..dim-1 = phi^I.
    Background depends only on (R, x).  Perturbations carry an exact factor
    exp(w_0 T + sum_I w_{3+I} phi^I), so d_a acts as multiplication by w_a
    for a in {0, 3..dim-1} and as jet differentiation for a in {1, 2}.

    We use the rational doubly Kundt frame:
      l_hat = R^{-1} d_T + R d_R + k = (sqrt(2) L) l_DR,
      n_hat = (2 L^2)^{-1} (-R^{-1} d_T + R d_R - k) = (sqrt(2) L)^{-1} n_DR.
    Because O_G and S_G are GHP-covariant of boost weight +2, testing in
    (l_hat, n_hat) uses purely rational arithmetic with zero square roots, and
    multiplying a boost-weight-2 DR tensor by 2 L^2 (and a boost-weight -2 DR
    tensor by (2 L^2)^{-1}) tests the exact DR-frame formulas as well.
    """
    jrs = [Jet2Q(k) for k in range(5)]
    jr0, jr1, jr2, jr3, jr4 = jrs
    g_ord4, l2_4, k_consts = build_fn(jr4, r0_val)
    gi4 = _jet_mat_inv(jr4, g_ord4)

    def d_coord(jr_in: Jet2Q, jr_out: Jet2Q, f, ax: int, w_vec):
        if ax == 1:
            return jr_in.diff(f, 0, jr_out)
        if ax == 2:
            return jr_in.diff(f, 1, jr_out)
        return jr_out.scale(jr_in.proj(f, jr_out), w_vec[ax])

    w_zero = [ZERO] * dim

    # Christoffel Gamma[c][a][b] (order 3)
    dg3 = [
        [[d_coord(jr4, jr3, g_ord4[a][b], c, w_zero) for c in range(dim)] for b in range(dim)]
        for a in range(dim)
    ]
    g3 = [[jr4.proj(g_ord4[a][b], jr3) for b in range(dim)] for a in range(dim)]
    gi3 = [[jr4.proj(gi4[a][b], jr3) for b in range(dim)] for a in range(dim)]
    gam3 = [[[jr3.const(ZERO) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
    for c in range(dim):
        for a in range(dim):
            for b in range(a, dim):
                s = [ZERO] * jr3.n
                for d in range(dim):
                    if not jr3.is_zero(gi3[c][d]):
                        t = jr3.sub(jr3.add(dg3[d][b][a], dg3[d][a][b]), dg3[a][b][d])
                        s = jr3.add(s, jr3.mul(gi3[c][d], t))
                gam3[c][a][b] = gam3[c][b][a] = jr3.scale(s, HALF)

    g2 = [[jr3.proj(g3[a][b], jr2) for b in range(dim)] for a in range(dim)]
    gi2 = [[jr3.proj(gi3[a][b], jr2) for b in range(dim)] for a in range(dim)]
    gam2 = [[[jr3.proj(gam3[c][a][b], jr2) for b in range(dim)] for a in range(dim)] for c in range(dim)]
    gam1 = [[[jr2.proj(gam2[c][a][b], jr1) for b in range(dim)] for a in range(dim)] for c in range(dim)]
    gam0 = [[[gam1[c][a][b][0] for b in range(dim)] for a in range(dim)] for c in range(dim)]
    g0 = [[g2[a][b][0] for b in range(dim)] for a in range(dim)]
    gi0 = [[gi2[a][b][0] for b in range(dim)] for a in range(dim)]

    # Background Riemann (order 2) and Ricci-flatness check (to order 2!)
    rup2 = [[[[jr2.const(ZERO) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
    for a, b, c, d in itertools.product(range(dim), repeat=4):
        s = jr2.sub(
            d_coord(jr3, jr2, gam3[d][a][c], b, w_zero),
            d_coord(jr3, jr2, gam3[d][b][c], a, w_zero),
        )
        for e in range(dim):
            if not jr2.is_zero(gam2[e][a][c]) and not jr2.is_zero(gam2[d][b][e]):
                s = jr2.add(s, jr2.mul(gam2[e][a][c], gam2[d][b][e]))
            if not jr2.is_zero(gam2[e][b][c]) and not jr2.is_zero(gam2[d][a][e]):
                s = jr2.sub(s, jr2.mul(gam2[e][b][c], gam2[d][a][e]))
        rup2[a][b][c][d] = s
    for a in range(dim):
        for c in range(dim):
            s = [ZERO] * jr2.n
            for b in range(dim):
                s = jr2.add(s, rup2[a][b][c][b])
            require(jr2.is_zero(s), f"{name} Ric[{a},{c}] == 0 to order 2")

    rdn2 = [[[[jr2.const(ZERO) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
    for a, b, c, d in itertools.product(range(dim), repeat=4):
        s = [ZERO] * jr2.n
        for e in range(dim):
            if not jr2.is_zero(g2[d][e]) and not jr2.is_zero(rup2[a][b][c][e]):
                s = jr2.add(s, jr2.mul(g2[d][e], rup2[a][b][c][e]))
        rdn2[a][b][c][d] = s
    rdn0 = [[[[rdn2[a][b][c][d][0] for d in range(dim)] for c in range(dim)] for b in range(dim)] for a in range(dim)]

    # Rational null vectors l_hat, n_hat (order 3)
    r3 = jr3.var(0, r0_val)
    rinv3 = jr3.inv(r3)
    l2_3 = jr4.proj(l2_4, jr3)
    inv_2l2_3 = jr3.scale(jr3.inv(l2_3), HALF)
    lh3 = [jr3.const(ZERO) for _ in range(dim)]
    nh3 = [jr3.const(ZERO) for _ in range(dim)]
    lh3[0] = rinv3
    lh3[1] = r3
    nh3[0] = jr3.scale(jr3.mul(inv_2l2_3, rinv3), -ONE)
    nh3[1] = jr3.mul(inv_2l2_3, r3)
    for idx_i, kv in enumerate(k_consts):
        lh3[3 + idx_i] = jr3.const(kv)
        nh3[3 + idx_i] = jr3.scale(inv_2l2_3, -kv)

    def gdot(jr, gm, u, v):
        s = [ZERO] * jr.n
        for a in range(dim):
            if jr.is_zero(u[a]):
                continue
            for b in range(dim):
                if not jr.is_zero(gm[a][b]) and not jr.is_zero(v[b]):
                    s = jr.add(s, jr.mul(jr.mul(gm[a][b], u[a]), v[b]))
        return s

    require(jr3.is_zero(gdot(jr3, g3, lh3, lh3)), f"{name} l.l=0")
    require(jr3.is_zero(gdot(jr3, g3, nh3, nh3)), f"{name} n.n=0")
    require(jr3.is_zero(jr3.sub(gdot(jr3, g3, lh3, nh3), jr3.const(ONE))), f"{name} l.n=1")

    # Covariant derivative of a contravariant vector (order 3 -> 2): nvec[a][b] = nabla_a v^b
    def grad_vec(v3):
        v2 = [jr3.proj(x, jr2) for x in v3]
        out = [[jr2.const(ZERO) for _ in range(dim)] for _ in range(dim)]
        for a in range(dim):
            for b in range(dim):
                s = d_coord(jr3, jr2, v3[b], a, w_zero)
                for c in range(dim):
                    if not jr2.is_zero(gam2[b][a][c]) and not jr2.is_zero(v2[c]):
                        s = jr2.add(s, jr2.mul(gam2[b][a][c], v2[c]))
                out[a][b] = s
        return out

    nlh2 = grad_vec(lh3)
    nnh2 = grad_vec(nh3)
    lh2 = [jr3.proj(x, jr2) for x in lh3]
    nh2 = [jr3.proj(x, jr2) for x in nh3]
    lh_dn2 = [
        [sum(jr2.mul(g2[a][b], lh2[b])[t] for b in range(dim)) for t in range(jr2.n)]
        for a in range(dim)
    ]
    nh_dn2 = [
        [sum(jr2.mul(g2[a][b], nh2[b])[t] for b in range(dim)) for t in range(jr2.n)]
        for a in range(dim)
    ]
    # Note: l_dn and n_dn vanish on horizon indices A in {2..dim-1}!
    h_idx = list(range(2, dim))
    for a in h_idx:
        require(jr2.is_zero(lh_dn2[a]) and jr2.is_zero(nh_dn2[a]), f"{name} l,n perp H")

    # Projector q_a^b = delta_a^b - l_a n^b - n_a l^b; check Kundt: nabla_a l_b = L1_a l_b + l_a tau_b
    l1_2 = [jr2.const(ZERO) for _ in range(dim)]
    for a in range(dim):
        s = [ZERO] * jr2.n
        for b in range(dim):
            s = jr2.add(s, jr2.mul(nh_dn2[b], nlh2[a][b]))
        l1_2[a] = s
    # tau_b (covariant, q-projected): tau_b = q_b^c n^a nabla_a l_c
    tau_dn2 = [jr2.const(ZERO) for _ in range(dim)]
    for b in range(dim):
        s = [ZERO] * jr2.n
        for a in range(dim):
            if jr2.is_zero(nh2[a]):
                continue
            for c in range(dim):
                if not jr2.is_zero(g2[b][c]):
                    s = jr2.add(s, jr2.mul(jr2.mul(nh2[a], g2[b][c]), nlh2[a][c]))
        # subtract (n^a L1_a) l_b
        nl1 = [ZERO] * jr2.n
        for a in range(dim):
            nl1 = jr2.add(nl1, jr2.mul(nh2[a], l1_2[a]))
        tau_dn2[b] = jr2.sub(s, jr2.mul(nl1, lh_dn2[b]))
    for a in range(dim):
        for b in range(dim):
            nl_ab = [ZERO] * jr2.n
            for c in range(dim):
                nl_ab = jr2.add(nl_ab, jr2.mul(g2[b][c], nlh2[a][c]))
            pred = jr2.add(jr2.mul(l1_2[a], lh_dn2[b]), jr2.mul(lh_dn2[a], tau_dn2[b]))
            require(jr2.is_zero(jr2.sub(nl_ab, pred)), f"{name} Kundt nabla_a l_b ({a},{b})")
    # Also check n is Kundt: for X in {n} u T_H, g(nabla_X n, d_B) = 0
    for b in h_idx:
        for a in h_idx:
            s = [ZERO] * jr2.n
            for c in range(dim):
                s = jr2.add(s, jr2.mul(g2[b][c], nnh2[a][c]))
            require(jr2.is_zero(s), f"{name} rho'=0 ({a},{b})")
        s = [ZERO] * jr2.n
        for a in range(dim):
            for c in range(dim):
                s = jr2.add(s, jr2.mul(jr2.mul(nh2[a], g2[b][c]), nnh2[a][c]))
        require(jr2.is_zero(s), f"{name} kappa'=0 ({b})")

    # Check tau_A == (k_A - d_A L^2) / (2 L^2) and totally geodesic H (Gamma^c_{AB} = 0 for c=0,1)
    l2_2 = jr3.proj(l2_3, jr2)
    inv_2l2_2 = jr3.proj(inv_2l2_3, jr2)
    k_dn2 = {
        a: [
            sum(g2[a][3 + i][t] * k_consts[i] for i in range(len(k_consts)))
            for t in range(jr2.n)
        ]
        for a in h_idx
    }
    for a in h_idx:
        dl2_a = d_coord(jr3, jr2, l2_3, a, w_zero)
        pred_tau = jr2.mul(jr2.sub(k_dn2[a], dl2_a), inv_2l2_2)
        require(jr2.is_zero(jr2.sub(tau_dn2[a], pred_tau)), f"{name} tau_{a}")
        for b in h_idx:
            require(jr2.is_zero(gam2[0][a][b]) and jr2.is_zero(gam2[1][a][b]), f"{name} H totally geodesic")

    # Check background Omega = 0, Psi = 0, and Phi^A = -(1/4) d(k/L^2)
    lh0 = [x[0] for x in lh2]
    nh0 = [x[0] for x in nh2]
    phi_h = {}
    for a in h_idx:
        for b in h_idx:
            om_ab = sum(lh0[p] * lh0[q] * rdn0[p][a][q][b] for p in range(dim) for q in range(dim))
            require(om_ab == ZERO, f"{name} bg Omega=0")
            phi_h[(a, b)] = sum(lh0[p] * nh0[q] * rdn0[p][a][q][b] for p in range(dim) for q in range(dim))
            for c in h_idx:
                psi_abc = sum(lh0[p] * rdn0[p][a][b][c] for p in range(dim))
                require(psi_abc == ZERO, f"{name} bg Psi_ijk=0")
        psi_a = sum(
            lh0[p] * nh0[q] * lh0[r] * rdn0[p][q][r][a]
            for p in range(dim)
            for q in range(dim)
            for r in range(dim)
        )
        require(psi_a == ZERO, f"{name} bg Psi_i=0")
    l2_inv2 = jr2.inv(l2_2)
    k_over_l2 = {a: jr2.mul(k_dn2[a], l2_inv2) for a in h_idx}
    for a in h_idx:
        for b in h_idx:
            pa = (phi_h[(a, b)] - phi_h[(b, a)]) * HALF
            dk_l2 = (
                d_coord(jr2, jr1, k_over_l2[b], a, w_zero)[0]
                - d_coord(jr2, jr1, k_over_l2[a], b, w_zero)[0]
            )
            require(pa == -Fraction(1, 4) * dk_l2, f"{name} Phi^A = -1/4 d(k/L^2)")

    # Horizon inverse metric mu^{AB} (order 2)
    mu2 = [[g2[a][b] for b in h_idx] for a in h_idx]
    mui2 = _jet_mat_inv(jr2, mu2)
    mui0 = [[mui2[i][j][0] for j in range(dim - 2)] for i in range(dim - 2)]
    m = dim - 2
    phi_s0 = [[(phi_h[(2 + i, 2 + j)] + phi_h[(2 + j, 2 + i)]) * HALF for j in range(m)] for i in range(m)]
    phi_a0 = [[(phi_h[(2 + i, 2 + j)] - phi_h[(2 + j, 2 + i)]) * HALF for j in range(m)] for i in range(m)]
    phi0 = sum(mui0[i][j] * phi_s0[i][j] for i in range(m) for j in range(m))
    if expect_tf_phis:
        tf_nz = any(
            phi_s0[i][j] - phi0 * Fraction(1, m) * g0[2 + i][2 + j] != ZERO
            for i in range(m)
            for j in range(m)
        )
        require(tf_nz, f"{name} Phi^S is not pure trace")

    # Covariant O_G on horizon-indexed symmetric 2-tensor T_{AB} (order 2, boost weight 2 in l_hat frame)
    # Using the exact DR-frame formula: if T_DR = (2 L^2)^{-1} T_hat, then
    #   (2 L^2) O_G^{DR}(T_DR) = O_G^{hat}(T_hat) = 2 [ (Box_hat + 4/R d_T - 2/R d_T L_k) T_DR - O^(2)_full(T_DR) ].
    # We compute BOTH O_G^{hat}(T_hat) directly via GHP derivatives (q-projected nabla)
    # AND the separated DR formula, and check they agree AND equal S_G^{hat}(delta R)!
    def h_cov_d(jr_in, jr_out, t_arr, w_vec):
        # t_arr[i][j] -> out[k][i][j] = hat_nabla_k t_{ij}
        out = [[[jr_out.const(ZERO) for _ in range(m)] for _ in range(m)] for _ in range(m)]
        gm = gam2 if jr_out is jr2 else (gam1 if jr_out is jr1 else None)
        for k in range(m):
            for i in range(m):
                for j in range(m):
                    s = d_coord(jr_in, jr_out, t_arr[i][j], 2 + k, w_vec)
                    for e in range(m):
                        g_ki = gm[2 + e][2 + k][2 + i] if gm is not None else [gam0[2 + e][2 + k][2 + i]]
                        g_kj = gm[2 + e][2 + k][2 + j] if gm is not None else [gam0[2 + e][2 + k][2 + j]]
                        s = jr_out.sub(s, jr_out.mul(g_ki, jr_in.proj(t_arr[e][j], jr_out)))
                        s = jr_out.sub(s, jr_out.mul(g_kj, jr_in.proj(t_arr[i][e], jr_out)))
                    out[k][i][j] = s
        return out

    def lie_k_scalar(w_vec) -> Fraction:
        # In coords (x, phi^I), k = sum k^I d_{phi^I} has constant components, so L_k T_{ij} = (k.w) T_{ij}
        return sum(k_consts[idx_i] * w_vec[3 + idx_i] for idx_i in range(len(k_consts)))

    def o_g_hat_direct(t_hat2, w_vec):
        # Direct GHP operator in (l_hat, n_hat) frame:
        # q(nabla_{l_hat} T)_{ij} = (R^{-1} d_T + R d_R + L_k) T_{ij}
        # q(nabla_{n_hat} T)_{ij} = (2 L^2)^{-1} (-R^{-1} d_T + R d_R - L_k) T_{ij}
        # L1_hat(l_hat) = l^a L1_a, L1_hat(n_hat) = n^a L1_a, L1_hat(d_A) = L1_A.
        kw = lie_k_scalar(w_vec)
        r1 = jr1.var(0, r0_val)
        rinv1 = jr1.inv(r1)
        l1_l1 = [ZERO] * jr1.n
        for a in range(dim):
            l1_l1 = jr1.add(l1_l1, jr1.mul(jr2.proj(lh2[a], jr1), jr2.proj(l1_2[a], jr1)))
        l1_n0 = sum(nh0[a] * l1_2[a][0] for a in range(dim))
        tho_t = [[jr1.const(ZERO) for _ in range(m)] for _ in range(m)]
        for i in range(m):
            for j in range(m):
                f = t_hat2[i][j]
                f1 = jr2.proj(f, jr1)
                fr = d_coord(jr2, jr1, f, 1, w_vec)
                s = jr1.add(jr1.mul(r1, fr), jr1.scale(jr1.mul(rinv1, f1), w_vec[0]))
                s = jr1.add(s, jr1.scale(f1, kw))
                s = jr1.sub(s, jr1.scale(jr1.mul(l1_l1, f1), Fraction(2)))
                tho_t[i][j] = s
        inv_2l2_0 = inv_2l2_2[0]
        thop_tho = [[ZERO] * m for _ in range(m)]
        for i in range(m):
            for j in range(m):
                f = tho_t[i][j]
                fr0 = d_coord(jr1, jr0, f, 1, w_vec)[0]
                val = inv_2l2_0 * (r0_val * fr0 - (w_vec[0] / r0_val) * f[0] - kw * f[0])
                thop_tho[i][j] = val - 3 * l1_n0 * f[0]
        # eth_k T_{ij} = hat_nabla_k T_{ij} - 2 L1_k T_{ij} (order 1)
        dt1 = h_cov_d(jr2, jr1, t_hat2, w_vec)
        eth1 = [[[jr1.const(ZERO) for _ in range(m)] for _ in range(m)] for _ in range(m)]
        for k in range(m):
            l1k = jr2.proj(l1_2[2 + k], jr1)
            for i in range(m):
                for j in range(m):
                    eth1[k][i][j] = jr1.sub(
                        dt1[k][i][j], jr1.scale(jr1.mul(l1k, jr2.proj(t_hat2[i][j], jr1)), Fraction(2))
                    )
        # eth^k eth_k T_{ij} at order 0
        eth2 = [[ZERO] * m for _ in range(m)]
        for p in range(m):
            for k in range(m):
                mpk = mui0[p][k]
                if mpk == ZERO:
                    continue
                for i in range(m):
                    for j in range(m):
                        s = d_coord(jr1, jr0, eth1[k][i][j], 2 + p, w_vec)[0]
                        for e in range(m):
                            s -= gam0[2 + e][2 + p][2 + k] * eth1[e][i][j][0]
                            s -= gam0[2 + e][2 + p][2 + i] * eth1[k][e][j][0]
                            s -= gam0[2 + e][2 + p][2 + j] * eth1[k][i][e][0]
                        s -= 2 * l1_2[2 + p][0] * eth1[k][i][j][0]
                        eth2[i][j] += mpk * s
        tau0 = [tau_dn2[2 + i][0] for i in range(m)]
        tau_up = [sum(mui0[i][j] * tau0[j] for j in range(m)) for i in range(m)]
        t0 = [[t_hat2[i][j][0] for j in range(m)] for i in range(m)]
        t_up1 = [[sum(mui0[k][r] * t0[r][j] for r in range(m)) for j in range(m)] for k in range(m)]
        t_up2 = [[sum(mui0[j][s] * t_up1[i][s] for s in range(m)) for j in range(m)] for i in range(m)]
        div_e = [
            sum(mui0[p][k] * eth1[p][k][j][0] for p in range(m) for k in range(m))
            for j in range(m)
        ]
        res = [[ZERO] * m for _ in range(m)]
        for i in range(m):
            for j in range(m):
                s = 2 * thop_tho[i][j] + eth2[i][j] + 4 * phi0 * t0[i][j]
                s -= 6 * sum(tau_up[k] * eth1[k][i][j][0] for k in range(m))
                def asym(u, v):
                    return (
                        sum(tau_up[k] * eth1[u][k][v][0] for k in range(m))
                        - tau0[u] * div_e[v]
                        + sum((phi_s0[u][k] + 4 * phi_a0[u][k]) * t_up1[k][v] for k in range(m))
                    )
                s += 2 * (asym(i, j) + asym(j, i))
                s += 2 * sum(
                    rdn0[2 + i][2 + k][2 + j][2 + l] * t_up2[k][l]
                    for k in range(m)
                    for l in range(m)
                )
                res[i][j] = s
        return res

    def o_g_dr_separated(t_dr2, w_vec):
        # Returns L^2 * O_G^{DR}(t_dr) = (Box_hat + 4/R d_T - 2/R d_T L_k) t_dr - O^(2)_full(t_dr)
        kw = lie_k_scalar(w_vec)
        l2_0 = l2_2[0]
        l2_1 = jr2.proj(l2_2, jr1)
        l6_1 = jr1.mul(jr1.mul(l2_1, l2_1), l2_1)
        dt1 = h_cov_d(jr2, jr1, t_dr2, w_vec)
        l6dt = [
            [[jr1.mul(l6_1, dt1[k][i][j]) for j in range(m)] for i in range(m)]
            for k in range(m)
        ]
        lap = [[ZERO] * m for _ in range(m)]
        for p in range(m):
            for k in range(m):
                mpk = mui0[p][k]
                if mpk == ZERO:
                    continue
                for i in range(m):
                    for j in range(m):
                        s = d_coord(jr1, jr0, l6dt[k][i][j], 2 + p, w_vec)[0]
                        for e in range(m):
                            s -= gam0[2 + e][2 + p][2 + k] * l6dt[e][i][j][0]
                            s -= gam0[2 + e][2 + p][2 + i] * l6dt[k][e][j][0]
                            s -= gam0[2 + e][2 + p][2 + j] * l6dt[k][i][e][0]
                        lap[i][j] += mpk * s
        k0 = [k_dn2[2 + i][0] for i in range(m)]
        k_sq = sum(mui0[i][j] * k0[i] * k0[j] for i in range(m) for j in range(m))
        dl2 = [d_coord(jr2, jr1, l2_2, 2 + i, w_zero)[0] for i in range(m)]
        dk = [
            [
                d_coord(jr2, jr1, k_dn2[2 + j], 2 + i, w_zero)[0]
                - d_coord(jr2, jr1, k_dn2[2 + i], 2 + j, w_zero)[0]
                for j in range(m)
            ]
            for i in range(m)
        ]
        v0 = [k0[i] - dl2[i] for i in range(m)]
        v_up = [sum(mui0[i][j] * v0[j] for j in range(m)) for i in range(m)]
        a_mat = [
            [
                -dk[i][j] - (Fraction(2) / l2_0) * (dl2[i] * k0[j] - dl2[j] * k0[i])
                for j in range(m)
            ]
            for i in range(m)
        ]
        rhat_ij = [
            [
                sum(mui0[p][q] * rdn0[2 + i][2 + p][2 + j][2 + q] for p in range(m) for q in range(m))
                for j in range(m)
            ]
            for i in range(m)
        ]
        rhat = sum(mui0[i][j] * rhat_ij[i][j] for i in range(m) for j in range(m))
        y0 = [[t_dr2[i][j][0] for j in range(m)] for i in range(m)]
        y_up1 = [[sum(mui0[k][r] * y0[r][j] for r in range(m)) for j in range(m)] for k in range(m)]
        y_up2 = [[sum(mui0[j][s] * y_up1[i][s] for s in range(m)) for j in range(m)] for i in range(m)]
        div_y = [
            sum(mui0[p][k] * dt1[p][k][j][0] for p in range(m) for k in range(m))
            for j in range(m)
        ]
        o2 = [[ZERO] * m for _ in range(m)]
        out = [[ZERO] * m for _ in range(m)]
        wt = w_vec[0]
        for i in range(m):
            for j in range(m):
                val = -lap[i][j] / (l2_0 * l2_0) + (6 + kw * kw - 4 * k_sq / l2_0) * y0[i][j]
                def sym_part(u, v):
                    return (
                        2 * l2_0 * sum(rhat_ij[u][r] * y_up1[r][v] for r in range(m))
                        + 2 * l2_0 * rhat * y0[u][v]
                        + sum(a_mat[u][r] * y_up1[r][v] for r in range(m))
                        + 2 * v0[u] * div_y[v]
                        - 2 * sum(v_up[r] * dt1[u][r][v][0] for r in range(m))
                    )
                val += HALF * (sym_part(i, j) + sym_part(j, i))
                val -= 2 * l2_0 * sum(
                    rdn0[2 + i][2 + r][2 + j][2 + s] * y_up2[r][s]
                    for r in range(m)
                    for s in range(m)
                )
                o2[i][j] = val
                f = t_dr2[i][j]
                fr1 = d_coord(jr2, jr1, f, 1, w_vec)
                frr0 = d_coord(jr1, jr0, fr1, 1, w_vec)[0]
                p2 = (
                    -(wt * wt) / (r0_val * r0_val) * f[0]
                    + r0_val * r0_val * frr0
                    + 2 * r0_val * fr1[0]
                    + (4 * wt - 2 * wt * kw) / r0_val * f[0]
                )
                out[i][j] = p2 - val
        return out, o2

    # Generic deterministic symmetric metric perturbation h_{ab} (order 4) with weights
    gen = DetLCG(seed)
    h4 = [[jr4.const(ZERO) for _ in range(dim)] for _ in range(dim)]
    for a in range(dim):
        for b in range(a, dim):
            vec = [gen.next_frac(3) for _ in range(jr4.n)]
            h4[a][b] = h4[b][a] = vec
    h3 = [[jr4.proj(h4[a][b], jr3) for b in range(dim)] for a in range(dim)]
    nh_3 = [[[jr3.const(ZERO) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
    for c in range(dim):
        for a in range(dim):
            for b in range(a, dim):
                s = d_coord(jr4, jr3, h4[a][b], c, weights)
                for e in range(dim):
                    if not jr3.is_zero(gam3[e][c][a]):
                        s = jr3.sub(s, jr3.mul(gam3[e][c][a], h3[e][b]))
                    if not jr3.is_zero(gam3[e][c][b]):
                        s = jr3.sub(s, jr3.mul(gam3[e][c][b], h3[a][e]))
                nh_3[c][a][b] = nh_3[c][b][a] = s
    dgam3 = [[[jr3.const(ZERO) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
    for c in range(dim):
        for a in range(dim):
            for b in range(a, dim):
                s = [ZERO] * jr3.n
                for d in range(dim):
                    if not jr3.is_zero(gi3[c][d]):
                        t = jr3.sub(jr3.add(nh_3[a][d][b], nh_3[b][d][a]), nh_3[d][a][b])
                        s = jr3.add(s, jr3.mul(gi3[c][d], t))
                dgam3[c][a][b] = dgam3[c][b][a] = jr3.scale(s, HALF)
    dgam2 = [[[jr3.proj(dgam3[c][a][b], jr2) for b in range(dim)] for a in range(dim)] for c in range(dim)]
    ndg2 = [[[[jr2.const(ZERO) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
    for b in range(dim):
        for d in range(dim):
            for a in range(dim):
                for c in range(a, dim):
                    s = d_coord(jr3, jr2, dgam3[d][a][c], b, weights)
                    for e in range(dim):
                        if not jr2.is_zero(gam2[d][b][e]):
                            s = jr2.add(s, jr2.mul(gam2[d][b][e], dgam2[e][a][c]))
                        if not jr2.is_zero(gam2[e][b][a]):
                            s = jr2.sub(s, jr2.mul(gam2[e][b][a], dgam2[d][e][c]))
                        if not jr2.is_zero(gam2[e][b][c]):
                            s = jr2.sub(s, jr2.mul(gam2[e][b][c], dgam2[d][a][e]))
                    ndg2[b][d][a][c] = ndg2[b][d][c][a] = s

    # S_{ac} = delta R_{ac} = sum_b (ndg[b][b][a][c] - ndg[a][b][b][c])
    s2 = [[jr2.const(ZERO) for _ in range(dim)] for _ in range(dim)]
    for a in range(dim):
        for c in range(dim):
            s = [ZERO] * jr2.n
            for b in range(dim):
                s = jr2.add(s, jr2.sub(ndg2[b][b][a][c], ndg2[a][b][b][c]))
            s2[a][c] = s

    # tilde_Omega_{AB} = l^a l^c delta R_{a A c B} - h_{00} Phi^S_{AB} (order 2)
    h2 = [[jr3.proj(h3[a][b], jr2) for b in range(dim)] for a in range(dim)]
    h00_2 = gdot(jr2, h2, lh2, lh2)
    om_raw2 = [[jr2.const(ZERO) for _ in range(m)] for _ in range(m)]
    om_hat2 = [[jr2.const(ZERO) for _ in range(m)] for _ in range(m)]
    for i in range(m):
        for j in range(m):
            ii, jj = 2 + i, 2 + j
            s = [ZERO] * jr2.n
            for a in range(dim):
                if jr2.is_zero(lh2[a]):
                    continue
                for c in range(dim):
                    if jr2.is_zero(lh2[c]):
                        continue
                    lc = jr2.mul(lh2[a], lh2[c])
                    for e in range(dim):
                        if not jr2.is_zero(g2[jj][e]):
                            dr_e = jr2.sub(ndg2[ii][e][a][c], ndg2[a][e][ii][c])
                            s = jr2.add(s, jr2.mul(lc, jr2.mul(g2[jj][e], dr_e)))
                        if not jr2.is_zero(rup2[a][ii][c][e]):
                            s = jr2.add(s, jr2.mul(lc, jr2.mul(h2[jj][e], rup2[a][ii][c][e])))
            om_raw2[i][j] = s
            ps = [ZERO] * jr2.n
            for a in range(dim):
                if jr2.is_zero(lh2[a]):
                    continue
                for c in range(dim):
                    if jr2.is_zero(nh2[c]):
                        continue
                    ln = jr2.mul(lh2[a], nh2[c])
                    ps = jr2.add(ps, jr2.mul(ln, jr2.add(rdn2[a][ii][c][jj], rdn2[a][jj][c][ii])))
            om_hat2[i][j] = jr2.sub(s, jr2.mul(h00_2, jr2.scale(ps, HALF)))

    # Check tr(tilde_Omega) == S_{00} to order 2
    s00_2 = gdot(jr2, s2, lh2, lh2)
    tr_om = [ZERO] * jr2.n
    for i in range(m):
        for j in range(m):
            tr_om = jr2.add(tr_om, jr2.mul(mui2[i][j], om_hat2[i][j]))
    require(jr2.is_zero(jr2.sub(tr_om, s00_2)), f"{name} tr(tilde_Om) == S_00")

    # Compute S_G^{hat}(S)_{AB} at order 0
    s1 = [[jr2.proj(s2[a][b], jr1) for b in range(dim)] for a in range(dim)]
    ns1 = [[[jr1.const(ZERO) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
    for c in range(dim):
        for a in range(dim):
            for b in range(dim):
                s = d_coord(jr2, jr1, s2[a][b], c, weights)
                for e in range(dim):
                    s = jr1.sub(s, jr1.mul(gam1[e][c][a], s1[e][b]))
                    s = jr1.sub(s, jr1.mul(gam1[e][c][b], s1[a][e]))
                ns1[c][a][b] = s
    nns0 = [[[[ZERO] * dim for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
    for d, c, a, b in itertools.product(range(dim), repeat=4):
        val = d_coord(jr1, jr0, ns1[c][a][b], d, weights)[0]
        for e in range(dim):
            val -= (
                gam0[e][d][c] * ns1[e][a][b][0]
                + gam0[e][d][a] * ns1[c][e][b][0]
                + gam0[e][d][b] * ns1[c][a][e][0]
            )
        nns0[d][c][a][b] = val

    lhs_og = o_g_hat_direct(om_hat2, weights)
    om_dr2 = [[jr2.mul(inv_2l2_2, om_hat2[i][j]) for j in range(m)] for i in range(m)]
    sep_dr, _ = o_g_dr_separated(om_dr2, weights)
    lhs_raw = o_g_hat_direct(om_raw2, weights)
    tau0 = [tau_dn2[2 + i][0] for i in range(m)]
    raw_diff_nz = False
    for i in range(m):
        for j in range(m):
            # O_G^{hat}(2 L^2 T_DR) == 2 * (L^2 O_G^{DR}(T_DR))
            require(lhs_og[i][j] == 2 * sep_dr[i][j], f"{name} O_G == DR separation ({i},{j})")
            def sg_unsym(u, v):
                uu, vv = 2 + u, 2 + v
                ra = ZERO
                rc = ZERO
                for a in range(dim):
                    if lh0[a] == ZERO:
                        continue
                    for c in range(dim):
                        if lh0[c] == ZERO:
                            continue
                        lc = lh0[a] * lh0[c]
                        ra += lc * (
                            nns0[a][c][uu][vv]
                            - nns0[a][vv][uu][c]
                            - nns0[uu][c][a][vv]
                            + nns0[uu][vv][a][c]
                        )
                        rc += lc * (ns1[a][vv][c][0] - ns1[vv][a][c][0])
                return ra + 4 * tau0[u] * rc
            rhs_ij = HALF * (sg_unsym(i, j) + sg_unsym(j, i)) + phi_s0[i][j] * s00_2[0]
            require(lhs_og[i][j] == rhs_ij, f"{name} O_G(tilde_Om) == S_G(dR) ({i},{j})")
            if lhs_raw[i][j] != rhs_ij:
                raw_diff_nz = True
    require(raw_diff_nz, f"{name} negative check: omitting -h_00 Phi^S breaks identity")

    # Verify covariant Hertz map H^{bd} = S_G^dag(Pi)^{bd} for Pi_DR = L^4 psi(T,R) Y(x,phi)
    # with k.w = 0 (weights_a0), using Pi_hat = (2 L^2)^{-1} Pi_DR = (1/2) L^2 psi Y!
    require(lie_k_scalar(weights_a0) == ZERO, f"{name} weights_a0 has k.w = 0")
    psi2 = [ZERO] * jr2.n
    for k_idx, (er, ex) in enumerate(jr2.exps):
        if ex == 0:
            psi2[k_idx] = gen.next_frac(4)
    if psi2[0] == ZERO:
        psi2[0] = ONE
    y_up2 = [[jr2.const(ZERO) for _ in range(m)] for _ in range(m)]
    for i in range(m):
        for j in range(i, m):
            vec = [gen.next_frac(3) if er == 0 else ZERO for (er, _ex) in jr2.exps]
            y_up2[i][j] = y_up2[j][i] = vec
    # Make Y^{AB} trace-free w.r.t. mu_{AB}
    tr_y = [ZERO] * jr2.n
    for i in range(m):
        for j in range(m):
            tr_y = jr2.add(tr_y, jr2.mul(mu2[i][j], y_up2[i][j]))
    for i in range(m):
        for j in range(m):
            y_up2[i][j] = jr2.sub(y_up2[i][j], jr2.scale(jr2.mul(tr_y, mui2[i][j]), Fraction(1, m)))
    # Also check O^(2)_full preserves trace-freeness on Y (with a = 0)
    y_dn2 = [[jr2.const(ZERO) for _ in range(m)] for _ in range(m)]
    for i in range(m):
        for j in range(m):
            s = [ZERO] * jr2.n
            for p in range(m):
                for q in range(m):
                    s = jr2.add(s, jr2.mul(jr2.mul(mu2[i][p], mu2[j][q]), y_up2[p][q]))
            y_dn2[i][j] = s
    _, o2_y = o_g_dr_separated(y_dn2, weights_a0)
    require(
        sum(mui0[i][j] * o2_y[i][j] for i in range(m) for j in range(m)) == ZERO,
        f"{name} O^(2) preserves trace-freeness",
    )

    # Pi_hat^{bd} = (1/2) L^2 psi Y^{bd} (boost-invariant H = S_G^{hat,dag}(Pi_hat) = S_G^{DR,dag}(Pi_DR))
    pi2 = [[jr2.const(ZERO) for _ in range(dim)] for _ in range(dim)]
    pref2 = jr2.scale(jr2.mul(l2_2, psi2), HALF)
    for i in range(m):
        for j in range(m):
            pi2[2 + i][2 + j] = jr2.mul(pref2, y_up2[i][j])
    p_ten = [[[[jr2.const(ZERO) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
    for a, b, c, d in itertools.product(range(dim), repeat=4):
        s = jr2.mul(jr2.mul(lh2[a], lh2[c]), pi2[b][d])
        s = jr2.sub(s, jr2.mul(jr2.mul(lh2[b], lh2[c]), pi2[a][d]))
        s = jr2.sub(s, jr2.mul(jr2.mul(lh2[a], lh2[d]), pi2[b][c]))
        s = jr2.add(s, jr2.mul(jr2.mul(lh2[b], lh2[d]), pi2[a][c]))
        p_ten[a][b][c][d] = s
    gtr1 = [
        [sum(gam1[a][a][k][t] for a in range(dim)) for t in range(jr1.n)]
        for k in range(dim)
    ]
    div1 = [[[jr1.const(ZERO) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
    for b, c, d in itertools.product(range(dim), repeat=3):
        s = [ZERO] * jr1.n
        for a in range(dim):
            s = jr1.add(s, d_coord(jr2, jr1, p_ten[a][b][c][d], a, weights_a0))
            s = jr1.add(s, jr1.mul(gtr1[a], jr2.proj(p_ten[a][b][c][d], jr1)))
            for e in range(dim):
                if not jr1.is_zero(gam1[b][a][e]):
                    s = jr1.add(s, jr1.mul(gam1[b][a][e], jr2.proj(p_ten[a][e][c][d], jr1)))
                if not jr1.is_zero(gam1[c][a][e]):
                    s = jr1.add(s, jr1.mul(gam1[c][a][e], jr2.proj(p_ten[a][b][e][d], jr1)))
                if not jr1.is_zero(gam1[d][a][e]):
                    s = jr1.add(s, jr1.mul(gam1[d][a][e], jr2.proj(p_ten[a][b][c][e], jr1)))
        div1[b][c][d] = s
    # Verify l_c div1^{bcd} == 0 (no n-derivative in H!)
    lh_dn1 = [jr2.proj(x, jr1) for x in lh_dn2]
    for b in range(dim):
        for d in range(dim):
            s = [ZERO] * jr1.n
            for c in range(dim):
                s = jr1.add(s, jr1.mul(lh_dn1[c], div1[b][c][d]))
            require(jr1.is_zero(s), f"{name} l_c div1^{{bcd}} == 0")
    gtr0 = [x[0] for x in gtr1]
    div2 = [[ZERO] * dim for _ in range(dim)]
    for b in range(dim):
        for d in range(dim):
            val = ZERO
            for c in range(dim):
                val += d_coord(jr1, jr0, div1[b][c][d], c, weights_a0)[0] + gtr0[c] * div1[b][c][d][0]
                for e in range(dim):
                    val += gam0[b][c][e] * div1[e][c][d][0] + gam0[d][c][e] * div1[b][c][e][0]
            div2[b][d] = val
    w_up1 = [jr1.const(ZERO) for _ in range(dim)]
    for b in range(dim):
        s = [ZERO] * jr1.n
        for c in range(dim):
            s = jr1.add(s, jr1.mul(jr2.proj(pi2[b][c], jr1), jr2.proj(tau_dn2[c], jr1)))
        w_up1[b] = s
    lh1 = [jr2.proj(x, jr1) for x in lh2]
    q_ten = [
        [
            [
                jr1.mul(jr1.sub(jr1.mul(lh1[a], w_up1[b]), jr1.mul(w_up1[a], lh1[b])), lh1[d])
                for d in range(dim)
            ]
            for b in range(dim)
        ]
        for a in range(dim)
    ]
    div_q = [[ZERO] * dim for _ in range(dim)]
    for b in range(dim):
        for d in range(dim):
            val = ZERO
            for a in range(dim):
                val += d_coord(jr1, jr0, q_ten[a][b][d], a, weights_a0)[0] + gtr0[a] * q_ten[a][b][d][0]
                for e in range(dim):
                    val += gam0[b][a][e] * q_ten[a][e][d][0] + gam0[d][a][e] * q_ten[a][b][e][0]
            div_q[b][d] = val
    phi_pi = sum(phi_s0[i][j] * pi2[2 + i][2 + j][0] for i in range(m) for j in range(m))
    h_up = [
        [
            HALF * (div2[b][d] + div2[d][b])
            - 2 * (div_q[b][d] + div_q[d][b])
            + phi_pi * lh0[b] * lh0[d]
            for d in range(dim)
        ]
        for b in range(dim)
    ]
    require(
        sum(g0[b][d] * h_up[b][d] for b in range(dim) for d in range(dim)) == ZERO,
        f"{name} tr(H) == 0",
    )
    for b in range(dim):
        require(
            sum(lh_dn2[d][0] * h_up[b][d] for d in range(dim)) == ZERO,
            f"{name} l_d H^{{bd}} == 0",
        )
    # Check H_{AB} == (1/2) L^2 ((n_hat + 1)(n_hat + 2) psi) Y_{AB}
    wt0 = weights_a0[0]
    r1 = jr1.var(0, r0_val)
    rinv1 = jr1.inv(r1)
    np2_psi = jr1.add(
        jr1.add(
            jr1.mul(r1, d_coord(jr2, jr1, psi2, 1, weights_a0)),
            jr1.scale(jr1.mul(rinv1, jr2.proj(psi2, jr1)), wt0),
        ),
        jr1.scale(jr2.proj(psi2, jr1), Fraction(2)),
    )
    phi_val = (
        r0_val * d_coord(jr1, jr0, np2_psi, 1, weights_a0)[0]
        + (wt0 / r0_val) * np2_psi[0]
        + np2_psi[0]
    )
    for i in range(m):
        for j in range(m):
            h_ab = sum(
                g0[2 + i][b] * g0[2 + j][d] * h_up[b][d]
                for b in range(dim)
                for d in range(dim)
            )
            require(
                h_ab == HALF * l2_2[0] * phi_val * y_dn2[i][j][0],
                f"{name} q(H)_{{{i},{j}}} == (1/2) L^2 Phi Y",
            )


def suite_2_nh_exact_jets() -> None:
    """Run exact rational jet checks on 4D NHEK and 5D unequal-spin NHMP."""

    def build_nhek(jr: Jet2Q, r0: Fraction):
        r = jr.var(0, r0)
        x = jr.var(1, Fraction(1, 3))
        one = jr.const(ONE)
        x2 = jr.mul(x, x)
        opx2 = jr.add(one, x2)
        omx2 = jr.sub(one, x2)
        l2 = jr.scale(opx2, HALF)
        gpp = jr.scale(jr.mul(omx2, jr.inv(opx2)), Fraction(2))
        gxx = jr.mul(l2, jr.inv(omx2))
        r2 = jr.mul(r, r)
        g = [[jr.const(ZERO) for _ in range(4)] for _ in range(4)]
        g[0][0] = jr.mul(jr.sub(gpp, l2), r2)
        g[1][1] = jr.mul(l2, jr.inv(r2))
        g[2][2] = gxx
        g[3][3] = gpp
        g[0][3] = g[3][0] = jr.scale(jr.mul(gpp, r), -ONE)
        return g, l2, [ONE]

    def build_nhmp5_14(jr: Jet2Q, r0: Fraction):
        # a1 = 1, a2 = 4 => r_+ = 2, M = 25, C^2 = 4/25, k1 = 1, k2 = 1/4 (all in Q!)
        a1, a2 = Fraction(1), Fraction(4)
        rp2 = a1 * a2
        c2 = Fraction(4, 25)
        d1, d2 = rp2 + a1 * a1, rp2 + a2 * a2
        r = jr.var(0, r0)
        s = jr.var(1, Fraction(1, 3))
        one = jr.const(ONE)
        oms = jr.sub(one, s)
        fp = jr.sub(jr.sub(one, jr.scale(s, a1 * a1 / d1)), jr.scale(oms, a2 * a2 / d2))
        l2 = jr.scale(fp, ONE / c2)
        gss = jr.add(
            jr.scale(jr.inv(s), d1 * Fraction(1, 4)),
            jr.scale(jr.inv(oms), d2 * Fraction(1, 4)),
        )
        fpi = jr.inv(fp)
        g11 = jr.add(jr.scale(s, d1), jr.scale(jr.mul(jr.mul(s, s), fpi), a1 * a1))
        g22 = jr.add(jr.scale(oms, d2), jr.scale(jr.mul(jr.mul(oms, oms), fpi), a2 * a2))
        g12 = jr.scale(jr.mul(jr.mul(s, oms), fpi), a1 * a2)
        gij = [[g11, g12], [g12, g22]]
        ks = [Fraction(1), Fraction(1, 4)]
        r2 = jr.mul(r, r)
        g = [[jr.const(ZERO) for _ in range(5)] for _ in range(5)]
        g[0][0] = jr.scale(jr.mul(l2, r2), -ONE)
        g[1][1] = jr.mul(l2, jr.inv(r2))
        g[2][2] = gss
        for i in range(2):
            for j in range(2):
                g[0][0] = jr.add(g[0][0], jr.scale(jr.mul(gij[i][j], r2), ks[i] * ks[j]))
                g[3 + i][3 + j] = gij[i][j]
                g[0][3 + j] = jr.sub(g[0][3 + j], jr.scale(jr.mul(gij[i][j], r), ks[i]))
                g[3 + j][0] = g[0][3 + j]
        return g, l2, ks

    _verify_nh_exact(
        "4D NHEK",
        4,
        Fraction(3, 2),
        build_nhek,
        [Fraction(2), ZERO, ZERO, Fraction(3)],
        [Fraction(2), ZERO, ZERO, ZERO],
        seed=401,
        expect_tf_phis=False,
    )
    _verify_nh_exact(
        "5D NHMP (a1=1,a2=4)",
        5,
        Fraction(4, 3),
        build_nhmp5_14,
        [Fraction(3), ZERO, ZERO, Fraction(2), Fraction(-1)],
        [Fraction(3), ZERO, ZERO, Fraction(1), Fraction(-4)],
        seed=501,
        expect_tf_phis=True,
    )
    print("[PASS] Suite 2 [CONSISTENCY]: Exact O_G(tilde_Om)=S_G(dR), DR separation, H=S_G^dag(Pi), and negative check (4D NHEK, 5D NHMP a1=1,a2=4)")


# ---------------------------------------------------------------------------
# Suite 3: 5D cohomogeneity-1 NHMP exact symbolic delta R(H) == 0 & hat_w == hat_w_KG
# ---------------------------------------------------------------------------
def suite_3_nhmp5_hertz_and_symplectic() -> None:
    """Verify delta R(H) = 0 and hat_w_pm = hat_w_KG,pm on 5D cohom-1 NHMP (lam=6)."""
    # Metric (L=1): ds^2 = -R^2 dT^2 + dR^2/R^2 + 2(dpsi + cos(th) dphi + R dT)^2 + dth^2 + sin^2(th) dphi^2.
    # Work in the left-invariant SU(2) x AdS_2 null frame (e_0=l, e_1=n, e_2, e_3, e_4)
    # with CONSTANT structure constants!
    #   e^2 = sqrt(2) (sigma_3 + R dT), e^3 = sigma_1, e^4 = sigma_2,
    #   where d sigma_1 = sigma_2 ^ sigma_3, d sigma_2 = sigma_3 ^ sigma_1, d sigma_3 = sigma_1 ^ sigma_2
    #   (check: sigma_3 = dpsi + cos(th) dphi => d sigma_3 = -sin(th) dth ^ dphi, take e^3=dth, e^4=-sin(th) dphi).
    #   With k = -d_psi = -sqrt(2) e_2 (since e_2 = (1/sqrt(2)) X_3, [X_1, X_2] = -X_3 cyclic):
    #   e_0 = (1/sqrt(2)) (n_hat - sqrt(2) e_2) = (1/sqrt(2)) n_hat - e_2,
    #   e_1 = (1/sqrt(2)) (l_hat + sqrt(2) e_2) = (1/sqrt(2)) l_hat + e_2.
    s2 = sp.sqrt(2)
    inv_s2 = 1 / s2
    eta = sp.Matrix([
        [0, 1, 0, 0, 0],
        [1, 0, 0, 0, 0],
        [0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0],
        [0, 0, 0, 0, 1],
    ])
    # Structure constants [e_a, e_b] = sum_c C[a][b][c] e_c (all constant!)
    # [X_1, X_2] = -X_3 => [e_3, e_4] = -sqrt(2) e_2
    # [X_2, X_3] = -X_1 => [e_4, e_2] = -(1/sqrt(2)) e_3
    # [X_3, X_1] = -X_2 => [e_2, e_3] = -(1/sqrt(2)) e_4
    # [e_0, e_1] = (1/sqrt(2))(e_0 - e_1) - k = (1/sqrt(2))(e_0 - e_1) + sqrt(2) e_2
    # [e_0, e_3] = -[e_2, e_3] = +(1/sqrt(2)) e_4, [e_0, e_4] = -[e_2, e_4] = -(1/sqrt(2)) e_3
    # [e_1, e_3] = +[e_2, e_3] = -(1/sqrt(2)) e_4, [e_1, e_4] = +[e_2, e_4] = +(1/sqrt(2)) e_3
    c_str = [[[sp.Integer(0)] * 5 for _ in range(5)] for _ in range(5)]

    def set_br(a: int, b: int, c: int, val: sp.Expr) -> None:
        c_str[a][b][c] = val
        c_str[b][a][c] = -val

    set_br(3, 4, 2, -s2)
    set_br(4, 2, 3, -inv_s2)
    set_br(2, 3, 4, -inv_s2)
    set_br(0, 1, 0, inv_s2)
    set_br(0, 1, 1, -inv_s2)
    set_br(0, 1, 2, s2)
    set_br(0, 3, 4, inv_s2)
    set_br(0, 4, 3, -inv_s2)
    set_br(1, 3, 4, -inv_s2)
    set_br(1, 4, 3, inv_s2)

    # Check Jacobi identity
    for a, b, c, d in itertools.product(range(5), repeat=4):
        jac = sum(
            c_str[a][b][e] * c_str[e][c][d]
            + c_str[b][c][e] * c_str[e][a][d]
            + c_str[c][a][e] * c_str[e][b][d]
            for e in range(5)
        )
        require(sp.expand(jac) == 0, f"5D NHMP Jacobi ({a},{b},{c},{d})")

    # Koszul connection: nabla_{e_a} e_b = sum_c om[c][a][b] e_c
    # 2 eta(nabla_a e_b, e_d) = -eta(e_a,[e_b,e_d]) + eta(e_b,[e_d,e_a]) + eta(e_d,[e_a,e_b])
    def dual(a: int) -> int:
        return 1 - a if a < 2 else a

    om = [[[sp.Integer(0)] * 5 for _ in range(5)] for _ in range(5)]
    for a, b, c in itertools.product(range(5), repeat=3):
        d = dual(c)
        om[c][a][b] = sp.simplify(
            S_HALF * (-c_str[b][d][dual(a)] + c_str[d][a][dual(b)] + c_str[a][b][dual(d)])
        )

    # Riemann in Wald convention: R_{abc}^d = -([nabla_a, nabla_b] e_c - nabla_{[a,b]} e_c)^d
    rup = [[[[sp.Integer(0)] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for a, b, c, d in itertools.product(range(5), repeat=4):
        val = sum(
            om[d][a][e] * om[e][b][c]
            - om[d][b][e] * om[e][a][c]
            - c_str[a][b][e] * om[d][e][c]
            for e in range(5)
        )
        rup[a][b][c][d] = sp.simplify(-val)
    for a in range(5):
        for c in range(5):
            require(sp.simplify(sum(rup[a][b][c][b] for b in range(5))) == 0, f"5D NHMP Ric[{a},{c}]=0")

    # Frame directional derivatives on SU(2)-invariant functions of (T, R)
    t_s, r_s = sp.symbols("T R", positive=True)

    def n_hat(u):
        return r_s * sp.diff(u, r_s) + sp.diff(u, t_s) / r_s

    def l_hat(u):
        return r_s * sp.diff(u, r_s) - sp.diff(u, t_s) / r_s

    def e_der(a: int, u: sp.Expr) -> sp.Expr:
        if u == 0:
            return sp.Integer(0)
        if a == 0:
            return sp.expand(inv_s2 * n_hat(u))
        if a == 1:
            return sp.expand(inv_s2 * l_hat(u))
        return sp.Integer(0)

    tau = [sp.Integer(0), sp.Integer(0)] + [om[i][1][0] for i in (2, 3, 4)]
    phi_s = [[S_HALF * (rup[0][i][1][j] + rup[0][j][1][i]) for j in range(5)] for i in range(5)]
    require(tau == [0, 0, -inv_s2, 0, 0], f"5D NHMP tau: {tau}")
    require(phi_s[2][2] == -S_HALF and phi_s[3][3] == 0 and phi_s[4][4] == 0, "5D NHMP Phi_S")

    def build_h(fn_expr: sp.Expr):
        # Pi^{ab} = fn * diag(0, 0, 2, -1, -1) (kappa=0, |Y|^2 = 6, lam = 2(2*1+1)/1 = 6)
        pi = [[sp.Integer(0)] * 5 for _ in range(5)]
        pi[2][2] = 2 * fn_expr
        pi[3][3] = -fn_expr
        pi[4][4] = -fn_expr
        p = [[[[sp.Integer(0)] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
        for a, b, c, d in itertools.product(range(5), repeat=4):
            val = sp.Integer(0)
            if a == 0 and c == 0:
                val += pi[b][d]
            if b == 0 and c == 0:
                val -= pi[a][d]
            if a == 0 and d == 0:
                val -= pi[b][c]
            if b == 0 and d == 0:
                val += pi[a][c]
            p[a][b][c][d] = val
        div1 = [[[sp.Integer(0)] * 5 for _ in range(5)] for _ in range(5)]
        for b, c, d in itertools.product(range(5), repeat=3):
            s = sp.Integer(0)
            for a in range(5):
                s += e_der(a, p[a][b][c][d])
                for e in range(5):
                    s += (
                        om[a][a][e] * p[e][b][c][d]
                        + om[b][a][e] * p[a][e][c][d]
                        + om[c][a][e] * p[a][b][e][d]
                        + om[d][a][e] * p[a][b][c][e]
                    )
            div1[b][c][d] = sp.expand(s)
        div2 = [[sp.Integer(0)] * 5 for _ in range(5)]
        for b, d in itertools.product(range(5), repeat=2):
            s = sp.Integer(0)
            for c in range(5):
                s += e_der(c, div1[b][c][d])
                for e in range(5):
                    s += (
                        om[c][c][e] * div1[b][e][d]
                        + om[b][c][e] * div1[e][c][d]
                        + om[d][c][e] * div1[b][c][e]
                    )
            div2[b][d] = sp.expand(s)
        wv = [sum(pi[b][c] * tau[c] for c in range(5)) for b in range(5)]
        q = [[[sp.Integer(0)] * 5 for _ in range(5)] for _ in range(5)]
        for a, b, d in itertools.product(range(5), repeat=3):
            if d == 0:
                q[a][b][d] = (wv[b] if a == 0 else 0) - (wv[a] if b == 0 else 0)
        div_q = [[sp.Integer(0)] * 5 for _ in range(5)]
        for b, d in itertools.product(range(5), repeat=2):
            s = sp.Integer(0)
            for a in range(5):
                s += e_der(a, q[a][b][d])
                for e in range(5):
                    s += (
                        om[a][a][e] * q[e][b][d]
                        + om[b][a][e] * q[a][e][d]
                        + om[d][a][e] * q[a][b][e]
                    )
            div_q[b][d] = sp.expand(s)
        phi_pi = sum(phi_s[i][j] * pi[i][j] for i in (2, 3, 4) for j in (2, 3, 4))
        h_up = sp.zeros(5, 5)
        for b in range(5):
            for d in range(5):
                h_up[b, d] = sp.expand(
                    S_HALF * (div2[b][d] + div2[d][b])
                    - 2 * (div_q[b][d] + div_q[d][b])
                    + (phi_pi if (b == 0 and d == 0) else 0)
                )
        return h_up

    def reduce_pm2(expr: sp.Expr, fn, lam_val: int = 6) -> sp.Expr:
        expr = sp.expand(expr)
        while True:
            bad = []
            for d in expr.atoms(sp.Derivative):
                if d.expr == fn(t_s, r_s):
                    cnt = dict(d.variable_count)
                    nt = cnt.get(t_s, 0)
                    nr = cnt.get(r_s, 0)
                    if nt >= 2:
                        bad.append((nt, nr, d))
            if not bad:
                return sp.expand(expr)
            bad.sort(reverse=True)
            nt, nr, d = bad[0]
            base = r_s**2 * (
                r_s**2 * sp.diff(fn(t_s, r_s), r_s, 2)
                + 2 * r_s * sp.diff(fn(t_s, r_s), r_s)
                - lam_val * fn(t_s, r_s)
            ) - 4 * r_s * sp.diff(fn(t_s, r_s), t_s)
            rep = sp.diff(base, t_s, nt - 2, r_s, nr)
            expr = sp.expand(expr.xreplace({d: rep}))

    def cov_dn2(h_dn):
        out = [[[sp.Integer(0)] * 5 for _ in range(5)] for _ in range(5)]
        for c, a, b in itertools.product(range(5), repeat=3):
            s = e_der(c, h_dn[a, b])
            for e in range(5):
                s -= om[e][c][a] * h_dn[e, b] + om[e][c][b] * h_dn[a, e]
            out[c][a][b] = sp.expand(s)
        return out

    def dric2(h_dn, fn):
        nh = cov_dn2(h_dn)
        nnh = [[[[sp.Integer(0)] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
        for d, c, a, b in itertools.product(range(5), repeat=4):
            s = e_der(d, nh[c][a][b])
            for e in range(5):
                s -= om[e][d][c] * nh[e][a][b] + om[e][d][a] * nh[c][e][b] + om[e][d][b] * nh[c][a][e]
            nnh[d][c][a][b] = sp.expand(s)
        out = sp.zeros(5, 5)
        for a in range(5):
            for b in range(a, 5):
                s = sp.Integer(0)
                for c in range(5):
                    cd = dual(c)
                    s += nnh[c][a][cd][b] + nnh[c][b][cd][a] - nnh[c][cd][a][b] - nnh[a][b][c][cd]
                out[a, b] = out[b, a] = reduce_pm2(s, fn, 6)
        return out

    f1 = sp.Function("f1")
    f2 = sp.Function("f2")
    h1_up = build_h(f1(t_s, r_s))
    h2_up = build_h(f2(t_s, r_s))
    h1_dn = eta * h1_up * eta
    h2_dn = eta * h2_up * eta

    require(h1_up[0, 0] == 4 * f1(t_s, r_s), f"5D NHMP H^{{00}} = 4 f1, got {h1_up[0,0]}")
    require(sum(h1_dn[a, dual(a)] for a in range(5)) == 0, "5D NHMP tr(H1)=0")
    for b in range(5):
        require(h1_dn[0, b] == 0, f"5D NHMP H1_{{0,{b}}}=0")

    dr1 = dric2(h1_dn, f1)
    for a in range(5):
        for b in range(a, 5):
            require(dr1[a, b] == 0, f"5D NHMP 2*dRic[{a},{b}] == 0, got {dr1[a,b]}")

    # Negative check: omitting S_{00}-derivative terms replaces H^{00} = 4 f1 by Phi^S.Pi = -f1
    h1_trunc = h1_up.copy()
    h1_trunc[0, 0] = -f1(t_s, r_s)
    dr_trunc = dric2(eta * h1_trunc * eta, f1)
    require(dr_trunc != sp.zeros(5, 5), "5D NHMP negative check: truncated H^{00} must not solve dRic=0")

    # Symplectic current w_a(H1, H2) (both trace-free, so bar_H = H)
    nh1 = cov_dn2(h1_dn)
    nh2 = cov_dn2(h2_dn)

    def q_dn(a: int, nha, hb_up):
        s = sp.Integer(0)
        for f in range(5):
            for d in range(5):
                if hb_up[f, d] != 0:
                    s += hb_up[f, d] * (nha[d][a][f] - S_HALF * nha[a][f][d])
        return sp.expand(s)

    # hat_w_- / vol(B) = sqrt(2) L (l^a w_a) = sqrt(2) w_0; hat_w_+ / vol(B) = sqrt(2) w_1
    wm = reduce_pm2(reduce_pm2(s2 * (q_dn(0, nh1, h2_up) - q_dn(0, nh2, h1_up)), f1), f2)
    wp = reduce_pm2(reduce_pm2(s2 * (q_dn(1, nh1, h2_up) - q_dn(1, nh2, h1_up)), f1), f2)
    phi1 = sp.expand(n_hat(n_hat(f1(t_s, r_s)) + 2 * f1(t_s, r_s)) + n_hat(f1(t_s, r_s)) + 2 * f1(t_s, r_s))
    phi2 = sp.expand(n_hat(n_hat(f2(t_s, r_s)) + 2 * f2(t_s, r_s)) + n_hat(f2(t_s, r_s)) + 2 * f2(t_s, r_s))
    y_norm2 = sp.Integer(6)  # 2^2 + (-1)^2 + (-1)^2
    wm_kg = reduce_pm2(reduce_pm2(-sp.Rational(1, 8) * y_norm2 * (phi2 * n_hat(phi1) - phi1 * n_hat(phi2)), f1), f2)
    wp_kg = reduce_pm2(reduce_pm2(-sp.Rational(1, 8) * y_norm2 * (phi2 * l_hat(phi1) - phi1 * l_hat(phi2)), f1), f2)
    require(wm != 0 and wp != 0, "5D NHMP nontrivial hat_w_pm")
    require_zero_sym(wm - wm_kg, "5D NHMP hat_w_- == hat_w_KG,-")
    require_zero_sym(wp - wp_kg, "5D NHMP hat_w_+ == hat_w_KG,+")
    print("[PASS] Suite 3 [CONSISTENCY]: 5D cohom-1 NHMP (lam=6) dRic(H)=0 (15/15), H^00=4*f1, truncated negative check, hat_w_pm=hat_w_KG,pm")


# ---------------------------------------------------------------------------
# Suite 4: AdS_2 intertwining, jet uniqueness, and BF-violating test function
# ---------------------------------------------------------------------------
def suite_4_ads2_and_jets() -> None:
    """Verify AdS_2 operator identities, 9x9 and 25x25 determinants, and E < 0."""
    t_s, r_s, lam = sp.symbols("T R lam", real=True)
    f = sp.Function("f")(t_s, r_s)

    def lh(u):
        return r_s * sp.diff(u, r_s) - sp.diff(u, t_s) / r_s

    def nh(u):
        return r_s * sp.diff(u, r_s) + sp.diff(u, t_s) / r_s

    def box(u):
        return -sp.diff(u, t_s, 2) / r_s**2 + sp.diff(r_s**2 * sp.diff(u, r_s), r_s)

    def pm2(u):
        return box(u) - 4 * sp.diff(u, t_s) / r_s - lam * u

    require_zero_sym(lh(nh(f)) - nh(lh(f)) - (lh(f) - nh(f)), "[l_hat, n_hat] = l_hat - n_hat")
    require_zero_sym(
        lh(nh(f) - 2 * f) + 3 * (nh(f) - 2 * f) - (box(f) + 4 * sp.diff(f, t_s) / r_s - 6 * f),
        "(l_hat+3)(n_hat-2) = Box + 4/R d_T - 6",
    )
    require_zero_sym(nh(lh(f)) - (2 * nh(f) - 3 * lh(f) + lam * f) - pm2(f), "n_hat l_hat mod P_{-2}")
    require_zero_sym(lh(nh(f)) - (nh(f) - 2 * lh(f) + lam * f) - pm2(f), "l_hat n_hat mod P_{-2}")
    require_zero_sym(
        lh(nh(nh(f))) - ((lam - 3) * nh(f) + 4 * lh(f) - lam * f) - (nh(pm2(f)) - pm2(f)),
        "l_hat n_hat^2 mod P_{-2}",
    )

    # Intertwining and factorization
    lm1_l_f = lh(lh(f)) - lh(f)
    bf = box(f) - lam * f
    require_zero_sym(pm2(lm1_l_f) - (lh(lh(bf)) - lh(bf)), "P_{-2} (l-1)l = (l-1)l (Box-lam)")
    np1_np2_f = nh(nh(f) + 2 * f) + nh(f) + 2 * f
    pf = pm2(f)
    require_zero_sym(
        (box(np1_np2_f) - lam * np1_np2_f) - (nh(nh(pf) + 2 * pf) + nh(pf) + 2 * pf),
        "(Box-lam)(n+1)(n+2) = (n+1)(n+2) P_{-2}",
    )
    require_zero_sym(nh(lh(f)) + lh(f) - box(f), "(n+1)l = Box")
    require_zero_sym(
        nh(lh(f) - f) + 2 * (lh(f) - f) - (box(f) - 2 * sp.diff(f, t_s) / r_s - 2 * f),
        "(n+2)(l-1) = Box - 2/R d_T - 2",
    )
    comp = nh(nh(lm1_l_f) + 2 * lm1_l_f) + nh(lm1_l_f) + 2 * lm1_l_f
    require_zero_sym(comp - (box(box(f)) - 2 * box(f)), "(n+1)(n+2)(l-1)l = Box(Box-2)")
    require_zero_sym(
        lam * (lam - 2) - sp.Rational(9, 16) - (-lam - sp.Rational(1, 4)) * (-lam + sp.Rational(9, 4)),
        "lam(lam-2) > 9/16 for lam < -1/4",
    )

    # 2D divergence in (hat_w_+, hat_w_-)
    wp = sp.Function("wp")(t_s, r_s)
    wm = sp.Function("wm")(t_s, r_s)
    wt = (wp - wm) / (2 * r_s)
    wr = r_s * (wp + wm) * S_HALF
    require_zero_sym(
        2 * (sp.diff(wt, t_s) + sp.diff(wr, r_s)) - (nh(wp) + wp + lh(wm) + wm),
        "2 div(hat_w) = (n+1)w_+ + (l+1)w_-",
    )

    # 9x9 Cauchy-to-jet determinant at (T=0, R=1)
    a_s = sp.symbols("a0:5")
    b_s = sp.symbols("b0:4")
    p_list = [
        sum(a_s[k] * (r_s - 1) ** k / sp.factorial(k) for k in range(5)),
        sum(b_s[k] * (r_s - 1) ** k / sp.factorial(k) for k in range(4)),
    ]
    for k in range(2, 5):
        pk = r_s**2 * (
            sp.diff(r_s**2 * sp.diff(p_list[k - 2], r_s), r_s)
            - 4 * p_list[k - 1] / r_s
            - lam * p_list[k - 2]
        )
        p_list.append(sp.expand(pk))
    psi = sum(p_list[k] * t_s**k / sp.factorial(k) for k in range(5))
    jets_pos = [psi]
    cur = psi
    for _ in range(4):
        cur = nh(cur)
        jets_pos.append(cur)
    jets_neg = []
    cur = psi
    for _ in range(4):
        cur = lh(cur)
        jets_neg.append(cur)
    all_jets = list(reversed(jets_neg)) + jets_pos
    vars_ab = list(a_s) + list(b_s)
    mat9 = sp.Matrix([[sp.diff(j.subs({t_s: 0, r_s: 1}), v) for v in vars_ab] for j in all_jets])
    det9 = sp.expand(mat9.det())
    require(det9 == 65536, f"9x9 Cauchy-to-jet det == 65536, got {det9}")

    # 25x25 minor of (n_hat + 1) Delta hat_w_+ = 0
    idx_in = [-1, 0, 1, 2, 3]
    idx_out = [-1, 0, 1, 2, 3, 4]

    def n_act(p: int):
        if p == -1:
            return {-1: sp.Integer(-3), 0: lam, 1: sp.Integer(2)}
        return {p + 1: sp.Integer(1)}

    sel_pairs = [(p + 1, q) for p in (0, 1, 2, 3) for q in idx_in]
    sel_pairs += [(-1, q + 1) for q in (0, 1, 2, 3)]
    sel_pairs.append((-1, -1))
    rows = []
    for a, b in sel_pairs:
        row = []
        for p in idx_in:
            for q in idx_in:
                val = sp.Integer(0)
                if a == p and b == q:
                    val += 1
                if b == q and a in n_act(p):
                    val += n_act(p)[a]
                if a == p and b in n_act(q):
                    val += n_act(q)[b]
                row.append(val)
        rows.append(row)
    det25 = sp.expand(sp.Matrix(rows).det())
    require(det25 == -5, f"25x25 minor det == -5, got {det25}")

    # BF-violating test-function identity: g(R) = R^{-1/2} eta(log(R)/S)
    rp, s_sc = sp.symbols("Rp S", positive=True)
    u = sp.Symbol("u", real=True)
    eta_fn = sp.Function("eta")
    u_arg = sp.log(rp) / s_sc
    g_fn = rp ** (-S_HALF) * eta_fn(u_arg)
    dens = rp**2 * sp.diff(g_fn, rp) ** 2 + lam * g_fn**2
    ep = sp.diff(eta_fn(u), u).subs(u, u_arg)
    expected = (ep**2 / s_sc**2 + (lam + sp.Rational(1, 4)) * eta_fn(u_arg) ** 2) / rp - S_HALF * sp.diff(
        eta_fn(u_arg) ** 2, rp
    )
    require_zero_sym(dens - expected, "BF test-function density identity", simplify=True)

    # Explicit rational evaluation for eta_0(u) = (1 - u^2)^5 on [-1, 1] at D=7 lam = -1/3, S = 10
    e0 = (1 - u**2) ** 5
    i0 = sp.integrate(e0**2, (u, -1, 1))
    i1 = sp.integrate(sp.diff(e0, u) ** 2, (u, -1, 1))
    ratio = i1 / i0
    require(ratio == sp.Rational(35, 6), f"i1/i0 for (1-u^2)^5: {ratio}")
    val_s10 = i1 * sp.Rational(1, 10) + 10 * (sp.Rational(-1, 3) + sp.Rational(1, 4)) * i0
    require(val_s10 < 0, f"BF integral at lam=-1/3, S=10 negative: {val_s10}")
    print(f"[PASS] Suite 4 [ALGEBRAIC-IDENTITY]: AdS_2 intertwining, det9={det9}, det25={det25}, BF density (i1/i0={ratio}, I(S=10)={val_s10})")


# ---------------------------------------------------------------------------
# Suite 5: Symplectic current, Lichnerowicz, de Donder, and null-infinity flux
# ---------------------------------------------------------------------------
def suite_5_symplectic_and_infinity() -> None:
    """Verify w_IW = w_bar, Lichnerowicz, de Donder, w^u/w^r, F^{tr}, optical u."""
    # 5a. Exact w_IW == w_bar in D = 4, 5, 6, 7, 9 (exact Fraction)
    for dim in (4, 5, 6, 7, 9):
        gen = DetLCG(20011 + dim)
        eta = [-1] + [1] * (dim - 1)

        def mk_sym():
            mat = [[ZERO] * dim for _ in range(dim)]
            for a in range(dim):
                for b in range(a, dim):
                    mat[a][b] = mat[b][a] = gen.next_frac(5)
            return mat

        h1, h2 = mk_sym(), mk_sym()
        dh1 = [mk_sym() for _ in range(dim)]
        dh2 = [mk_sym() for _ in range(dim)]

        def d1_v(ha, dha, hb, dhb):
            tra = sum(eta[i] * ha[i][i] for i in range(dim))
            out = []
            for a in range(dim):
                s = ZERO
                for b in range(dim):
                    for c in range(dim):
                        for d in range(dim):
                            t0 = dhb[c][b][d] - dhb[b][c][d]
                            g_ab = eta[a] if a == b else 0
                            g_cd = eta[c] if c == d else 0
                            dg_ab = -eta[a] * eta[b] * ha[a][b]
                            dg_cd = -eta[c] * eta[d] * ha[c][d]
                            pref = HALF * tra * g_ab * g_cd + dg_ab * g_cd + g_ab * dg_cd
                            if pref != ZERO:
                                s += pref * t0
                            if g_ab != 0 and g_cd != 0:
                                dt = ZERO
                                for e in range(dim):
                                    dg_cd_e = HALF * eta[e] * (dha[c][e][d] + dha[d][e][c] - dha[e][c][d])
                                    dg_bd_e = HALF * eta[e] * (dha[b][e][d] + dha[d][e][b] - dha[e][b][d])
                                    dt += -dg_cd_e * hb[b][e] + dg_bd_e * hb[c][e]
                                s += g_ab * g_cd * dt
                out.append(s)
            return out

        def to_bar(hm, dhm):
            tr = sum(eta[i] * hm[i][i] for i in range(dim))
            bm = [[hm[i][j] - (HALF * tr * eta[i] if i == j else ZERO) for j in range(dim)] for i in range(dim)]
            dbm = []
            for c in range(dim):
                dtr = sum(eta[i] * dhm[c][i][i] for i in range(dim))
                dbm.append([
                    [dhm[c][i][j] - (HALF * dtr * eta[i] if i == j else ZERO) for j in range(dim)]
                    for i in range(dim)
                ])
            return bm, dbm

        def q_bar(dba, bb):
            trb = sum(eta[i] * bb[i][i] for i in range(dim))
            fac = Fraction(1, 2 * (dim - 2))
            out = []
            for a in range(dim):
                s = ZERO
                for f in range(dim):
                    for d in range(dim):
                        bbu = eta[f] * eta[d] * bb[f][d]
                        s += bbu * eta[a] * (dba[d][a][f] - HALF * dba[a][f][d])
                dtra = sum(eta[i] * dba[a][i][i] for i in range(dim))
                s += trb * eta[a] * dtra * fac
                out.append(s)
            return out

        v12 = d1_v(h1, dh1, h2, dh2)
        v21 = d1_v(h2, dh2, h1, dh1)
        b1, db1 = to_bar(h1, dh1)
        b2, db2 = to_bar(h2, dh2)
        q12 = q_bar(db1, b2)
        q21 = q_bar(db2, b1)
        for a in range(dim):
            require(v12[a] - v21[a] == q12[a] - q21[a], f"D={dim} w_IW[{a}] == w_bar[{a}]")

    # 5b. Symbolic general-D coefficient check: Q_bar expressed in (h2, nabla h1)
    #     matches Wald's 6-term P^{abcdef} h2_{bc} nabla_d h1_{ef}:
    #     Basis of 6 contractions of (h2, dh1) with free index a:
    #       e1 = h2^{fd} d_d h1^a_f,  e2 = h2^{ad} d_d h1,  e3 = h2^{af} d^d h1_{df},
    #       e4 = h2 d_d h1^{ad},      e5 = h2 d^a h1,       e6 = h2^{ef} d^a h1_{ef}.
    d_sym = sp.Symbol("D")
    e1, e2, e3, e4, e5, e6 = sp.symbols("e1:7")
    # b2^{fd} = h2^{fd} - (1/2) h2 g^{fd}, b1_{ef} = h1_{ef} - (1/2) h1 g_{ef}, tr(b) = -(D-2)/2 h
    t_first = e1 - S_HALF * e2 - S_HALF * e4 + sp.Rational(1, 4) * e5
    t_second = -S_HALF * (e6 - S_HALF * e5 - S_HALF * e5 + sp.Rational(1, 4) * d_sym * e5)
    t_third = (1 / (2 * (d_sym - 2))) * (-(d_sym - 2) * S_HALF) ** 2 * e5
    q_in_h = sp.expand(t_first + t_second + t_third)
    # Wald's P^{abcdef} = g^{ae} g^{fb} g^{cd} - (1/2) g^{ad} g^{be} g^{fc} - (1/2) g^{ab} g^{cd} g^{ef}
    #                   - (1/2) g^{bc} g^{ae} g^{fd} + (1/2) g^{bc} g^{ad} g^{ef}
    # (note: 5 terms! Check against q_in_h):
    wald_p = e1 - S_HALF * e6 - S_HALF * e2 - S_HALF * e4 + S_HALF * e5
    require_zero_sym(q_in_h - wald_p, "General-D Q_bar == Wald P^{abcdef}", simplify=True)

    # 5c. Lichnerowicz identity on 4D Schwarzschild: 2 dR = -Box h - 2 R_{acbd} h^{cd} + 2 nabla_{(a} Z_{b)}
    t_s, r_s, th, ph, mass = sp.symbols("t r th ph M", positive=True)
    cs = [t_s, r_s, th, ph]
    af = 1 - 2 * mass / r_s
    gs = sp.diag(-af, 1 / af, r_s**2, r_s**2 * sp.sin(th) ** 2)
    gis = sp.diag(-1 / af, af, 1 / r_s**2, 1 / (r_s**2 * sp.sin(th) ** 2))
    gam = [
        [
            [
                S_HALF * gis[c, c] * (sp.diff(gs[c, b], cs[a]) + sp.diff(gs[c, a], cs[b]) - sp.diff(gs[a, b], cs[c]))
                for b in range(4)
            ]
            for a in range(4)
        ]
        for c in range(4)
    ]
    rdn = [
        [
            [
                [
                    gs[d, d]
                    * (
                        sp.diff(gam[d][a][c], cs[b])
                        - sp.diff(gam[d][b][c], cs[a])
                        + sum(gam[e][a][c] * gam[d][b][e] - gam[e][b][c] * gam[d][a][e] for e in range(4))
                    )
                    for d in range(4)
                ]
                for c in range(4)
            ]
            for b in range(4)
        ]
        for a in range(4)
    ]
    hs = sp.diag(r_s, 2 * r_s, r_s**2, -r_s**2 * sp.sin(th) ** 2)
    nhs = [
        [
            [sp.diff(hs[a, b], cs[c]) - sum(gam[e][c][a] * hs[e, b] + gam[e][c][b] * hs[a, e] for e in range(4)) for b in range(4)]
            for a in range(4)
        ]
        for c in range(4)
    ]
    nnhs = [
        [
            [
                [
                    sp.diff(nhs[c][a][b], cs[d])
                    - sum(
                        gam[e][d][c] * nhs[e][a][b] + gam[e][d][a] * nhs[c][e][b] + gam[e][d][b] * nhs[c][a][e]
                        for e in range(4)
                    )
                    for b in range(4)
                ]
                for a in range(4)
            ]
            for c in range(4)
        ]
        for d in range(4)
    ]
    zv = [sum(gis[c, c] * (nhs[c][a][c] - S_HALF * nhs[a][c][c]) for c in range(4)) for a in range(4)]
    nzv = [[sp.diff(zv[b], cs[a]) - sum(gam[e][a][b] * zv[e] for e in range(4)) for b in range(4)] for a in range(4)]
    hsu = gis * hs * gis
    for a in range(4):
        for b in range(4):
            dr2 = sum(gis[c, c] * (nnhs[c][a][c][b] + nnhs[c][b][c][a] - nnhs[c][c][a][b] - nnhs[a][b][c][c]) for c in range(4))
            bx = sum(gis[c, c] * nnhs[c][c][a][b] for c in range(4))
            rm = sum(rdn[a][c][b][d] * hsu[c, d] for c in range(4) for d in range(4))
            require_zero_sym(dr2 - (-bx - 2 * rm + nzv[a][b] + nzv[b][a]), f"Lichnerowicz ({a},{b})", simplify=True)

    # 5d. ADM de Donder initial-data Jacobian det(d Z_a / d(d_T gamma_{0b})) = (-1)^D / (2 N^{2D})
    nv = sp.Symbol("N", positive=True)
    for dim in (4, 5):
        ns = sp.symbols(f"n1:{dim}", real=True)
        gadm = sp.eye(dim)
        gadm[0, 0] = -nv**2 + sum(x**2 for x in ns)
        for i in range(1, dim):
            gadm[0, i] = gadm[i, 0] = ns[i - 1]
        giadm = sp.zeros(dim, dim)
        giadm[0, 0] = -1 / nv**2
        for i in range(1, dim):
            giadm[0, i] = giadm[i, 0] = ns[i - 1] / nv**2
            for j in range(1, dim):
                giadm[i, j] = (1 if i == j else 0) - ns[i - 1] * ns[j - 1] / nv**2
        require((gadm * giadm - sp.eye(dim)).applyfunc(sp.expand) == sp.zeros(dim, dim), f"D={dim} ADM inv")
        xs = sp.symbols(f"x0:{dim}")
        dg = sp.zeros(dim, dim)
        for i in range(dim):
            dg[0, i] = dg[i, 0] = xs[i]
        trdg = sum(giadm[a, b] * dg[a, b] for a in range(dim) for b in range(dim))
        dbg = dg - S_HALF * trdg * gadm
        zhom = [sp.expand(sum(giadm[0, b] * dbg[a, b] for b in range(dim))) for a in range(dim)]
        jac = sp.Matrix([[sp.diff(zhom[a], xs[b]) for b in range(dim)] for a in range(dim)])
        require_zero_sym(jac.det() - ((-1) ** dim) / (2 * nv ** (2 * dim)), f"D={dim} de Donder det", simplify=True)

    # 5e. Null-frame TT projection and radiative F^{tr} * r^{D-2}|_{Om=0} = 0 (D = 4, 5, 6, 7, 9)
    for dim in (4, 5, 6, 7, 9):
        m = dim - 2
        eta = sp.diag(-1, *([1] * (dim - 1)))

        def mk_psi(pref: str):
            p_mat = sp.zeros(dim, dim)
            for i in range(1, dim):
                for j in range(i, dim):
                    p_mat[i, j] = p_mat[j, i] = sp.Symbol(f"{pref}_{i}_{j}")
            for i in range(1, dim):
                p_mat[0, i] = p_mat[i, 0] = -p_mat[dim - 1, i]
            p_mat[0, 0] = -p_mat[dim - 1, 0]
            return p_mat

        p1, p2 = mk_psi("a"), mk_psi("b")
        tr1 = sum(eta[a, a] * p1[a, a] for a in range(dim))
        tr2 = sum(eta[a, a] * p2[a, a] for a in range(dim))
        lhs_tt = sum(eta[a, a] * eta[b, b] * p1[a, b] * p2[a, b] for a in range(dim) for b in range(dim)) - tr1 * tr2 / m
        t1 = sum(p1[1 + i, 1 + i] for i in range(m))
        t2 = sum(p2[1 + i, 1 + i] for i in range(m))
        rhs_tt = sum(
            (p1[1 + i, 1 + j] - (t1 / m if i == j else 0)) * (p2[1 + i, 1 + j] - (t2 / m if i == j else 0))
            for i in range(m)
            for j in range(m)
        )
        require_zero_sym(lhs_tt - rhs_tt, f"D={dim} null-frame TT projection")

        # Radiative gauge invariance: F^{tr} r^{D-2} at O(1) for xi^mu = Om^p z^mu(u, th)
        hm = p1 - tr1 * eta / m
        hmu = p2 - tr2 * eta / m
        trh = sum(eta[i, i] * hm[i, i] for i in range(dim))
        hm_up = eta * hm * eta
        z = [sp.Symbol(f"z_{i}") for i in range(dim)]
        zu = [sp.Symbol(f"zu_{i}") for i in range(dim)]
        ell_dn = [-1] + [0] * m + [1]
        a_i, b_i = 0, dim - 1
        dk_0r = sp.Integer(0)
        for c in range(dim):
            for d in range(dim):
                c0 = -ell_dn[d] * eta[c, c] * zu[c] + ell_dn[c] * eta[d, d] * zu[d]
                c1 = (
                    -ell_dn[d] * sum(hmu[c, e] * z[e] + hm[c, e] * zu[e] for e in range(dim))
                    + ell_dn[c] * sum(hmu[d, e] * z[e] + hm[d, e] * zu[e] for e in range(dim))
                )
                pr0 = (eta[a_i, a_i] if a_i == c else 0) * (eta[b_i, b_i] if b_i == d else 0)
                pr1 = (
                    S_HALF * trh * pr0
                    - hm_up[a_i, c] * (eta[b_i, b_i] if b_i == d else 0)
                    - (eta[a_i, a_i] if a_i == c else 0) * hm_up[b_i, d]
                )
                if pr0 != 0:
                    dk_0r += pr0 * c1
                if pr1 != 0:
                    dk_0r += pr1 * c0
        vt = -eta[0, 0] * ell_dn[0] * tr2 / m
        vr = -eta[b_i, b_i] * ell_dn[b_i] * tr2 / m
        require_zero_sym(dk_0r - (z[b_i] * vt - z[0] * vr), f"D={dim} radiative F^{{tr}} = 0")

        # Also check L_X eta leading part has ell^mu bar_h_{mu nu} = 0 and hat_Psi_{AB} = 0
        hx = sp.Matrix([[-(ell_dn[i] * eta[j, j] * zu[j] + ell_dn[j] * eta[i, i] * zu[i]) for j in range(dim)] for i in range(dim)])
        tr_hx = sum(eta[i, i] * hx[i, i] for i in range(dim))
        bhx = hx - S_HALF * tr_hx * eta
        for j in range(dim):
            require_zero_sym(bhx[0, j] + bhx[dim - 1, j], f"D={dim} ell.bar_h_X[{j}]=0")
        t_bhx = sum(bhx[1 + i, 1 + i] for i in range(m))
        for i in range(m):
            for j in range(m):
                require_zero_sym(bhx[1 + i, 1 + j] - (t_bhx / m if i == j else 0), f"D={dim} hat_Psi(L_X)=0")

    # 5f. Symbolic w^u / Om^{D-2} = O(Om^2) (no d_Om chi) and w^r / Om^{D-2}|_0 for D = 4, 5, 7
    om0 = sp.Symbol("Om0", positive=True)
    for dim in (4, 5, 7):
        m = dim - 2
        p_exp = sp.Rational(dim - 2, 2)
        eta_d = [-1] + [1] * (dim - 1)
        # Directly construct (p0, pu, pO, pt[A]) at n = (0,...,0,1) with d_{th_A} n_B = delta_{AB}
        def mk_jet(pref: str):
            p0 = [[sp.Integer(0)] * dim for _ in range(dim)]
            pu = [[sp.Integer(0)] * dim for _ in range(dim)]
            po = [[sp.Integer(0)] * dim for _ in range(dim)]
            pt = [[[sp.Integer(0)] * dim for _ in range(dim)] for _ in range(m)]
            for i in range(1, dim):
                for j in range(i, dim):
                    p0[i][j] = p0[j][i] = sp.Symbol(f"{pref}_p{i}{j}_0")
                    pu[i][j] = pu[j][i] = sp.Symbol(f"{pref}_p{i}{j}_u")
                    po[i][j] = po[j][i] = sp.Symbol(f"{pref}_p{i}{j}_O")
                    for a in range(m):
                        pt[a][i][j] = pt[a][j][i] = sp.Symbol(f"{pref}_p{i}{j}_t{a}")
            for i in range(1, dim):
                c0 = sp.Symbol(f"{pref}_c{i}_0")
                cu = sp.Symbol(f"{pref}_c{i}_u")
                co = sp.Symbol(f"{pref}_c{i}_O")
                p0[0][i] = p0[i][0] = -p0[dim - 1][i] + om0 * c0
                pu[0][i] = pu[i][0] = -pu[dim - 1][i] + om0 * cu
                po[0][i] = po[i][0] = -po[dim - 1][i] + c0 + om0 * co
                for a in range(m):
                    ct = sp.Symbol(f"{pref}_c{i}_t{a}")
                    pt[a][0][i] = pt[a][i][0] = -p0[1 + a][i] - pt[a][dim - 1][i] + om0 * ct
            c0 = sp.Symbol(f"{pref}_c0_0")
            cu = sp.Symbol(f"{pref}_c0_u")
            co = sp.Symbol(f"{pref}_c0_O")
            p0[0][0] = -p0[dim - 1][0] + om0 * c0
            pu[0][0] = -pu[dim - 1][0] + om0 * cu
            po[0][0] = -po[dim - 1][0] + c0 + om0 * co
            for a in range(m):
                ct = sp.Symbol(f"{pref}_c0_t{a}")
                pt[a][0][0] = -p0[1 + a][0] - pt[a][dim - 1][0] + om0 * ct
            db = [[[sp.Integer(0)] * dim for _ in range(dim)] for _ in range(dim)]
            for i in range(dim):
                for j in range(dim):
                    db[0][i][j] = pu[i][j]
                    for a in range(m):
                        db[1 + a][i][j] = om0 * pt[a][i][j]
                    db[dim - 1][i][j] = -pu[i][j] - om0**2 * po[i][j] - p_exp * om0 * p0[i][j]
            return p0, pu, db

        pa, pau, dba = mk_jet("a")
        pb, pbu, dbb = mk_jet("b")

        def q_comp(a_idx: int, db1, p2):
            tr2 = sum(eta_d[i] * p2[i][i] for i in range(dim))
            s = sp.Integer(0)
            for f in range(dim):
                for d in range(dim):
                    s += eta_d[f] * eta_d[d] * p2[f][d] * eta_d[a_idx] * (db1[d][a_idx][f] - S_HALF * db1[a_idx][f][d])
            dtr1 = sum(eta_d[i] * db1[a_idx][i][i] for i in range(dim))
            return s + tr2 * eta_d[a_idx] * dtr1 * sp.Rational(1, 2 * m)

        w0 = sp.expand(q_comp(0, dba, pb) - q_comp(0, dbb, pa))
        wr = sp.expand(q_comp(dim - 1, dba, pb) - q_comp(dim - 1, dbb, pa))
        wu_poly = sp.Poly(sp.expand(w0 - wr), om0)
        require(wu_poly.nth(0) == 0, f"D={dim} w^u/Om^(D-2) Om^0 == 0")
        require(wu_poly.nth(1) == 0, f"D={dim} w^u/Om^(D-2) Om^1 == 0")
        chi_o = [s for s in wu_poly.nth(2).free_symbols if "_c" in str(s) and str(s).endswith("_O")]
        require(len(chi_o) == 0, f"D={dim} w^u/Om^D has no d_Om chi: {chi_o}")
        wr0 = sp.Poly(wr, om0).nth(0)
        ta = sum(pa[1 + i][1 + i] for i in range(m))
        tb = sum(pb[1 + i][1 + i] for i in range(m))
        tau_s = sum(pau[1 + i][1 + i] for i in range(m))
        tbu_s = sum(pbu[1 + i][1 + i] for i in range(m))
        wr_exp = S_HALF * sum(
            (pb[1 + i][1 + j] - (tb / m if i == j else 0)) * (pau[1 + i][1 + j] - (tau_s / m if i == j else 0))
            - (pa[1 + i][1 + j] - (ta / m if i == j else 0)) * (pbu[1 + i][1 + j] - (tbu_s / m if i == j else 0))
            for i in range(m)
            for j in range(m)
        )
        require_zero_sym(wr0 - wr_exp, f"D={dim} w^r/Om^(D-2)|_0 == TT flux")

    # 5g. Optical function g^{uu} in D=4 (2M/r monopole) and D=5,7; V_eff; J.ds, J.(-df); ADM mass
    om = sp.Symbol("Om", positive=True)
    # D=4: g^{00} = -1 - 2M Om + a00 Om^2, g^{0r} = a0r Om^2, g^{rr} = 1 - 2M Om + arr Om^2,
    #      g^{0A} = a0A Om^3, g^{rA} = arA Om^3, g^{AA} = Om^2 (1 - 2M Om)
    a00, a0r, arr, a0a, ara, q_th = sp.symbols("a00 a0r arr a0a ara q_th", real=True)
    # u1 = t - r - 2M log r => du1 = (1, -(1 + 2M Om), 0)
    gu1 = (-1 - 2 * mass * om + a00 * om**2) - 2 * (a0r * om**2) * (1 + 2 * mass * om) + (1 - 2 * mass * om + arr * om**2) * (1 + 2 * mass * om) ** 2
    gu1_p = sp.Poly(sp.expand(gu1), om)
    require(gu1_p.nth(0) == 0 and gu1_p.nth(1) == 0, "D=4 g^{u1 u1} = O(Om^2)")
    # phi2 = (1/2) int_r^inf gu1 ds => d_r phi2 = -(1/2) gu1, d_A phi2 = q_th * Om
    du_r = -(1 + 2 * mass * om) + S_HALF * gu1
    du_a = -q_th * om
    guu4 = (
        (-1 - 2 * mass * om + a00 * om**2)
        + 2 * (a0r * om**2) * du_r
        + 2 * (a0a * om**3) * du_a
        + (1 - 2 * mass * om + arr * om**2) * du_r**2
        + 2 * (ara * om**3) * du_r * du_a
        + om**2 * (1 - 2 * mass * om) * du_a**2
    )
    guu4_p = sp.Poly(sp.expand(guu4), om)
    require(
        guu4_p.nth(0) == 0 and guu4_p.nth(1) == 0 and guu4_p.nth(2) == 0 and guu4_p.nth(3) == 0,
        "D=4 g^{uu} = O(Om^4)",
    )
    for dim in (5, 7):
        k = dim - 3
        q0 = a00 * om**k - 2 * a0r * om**k + arr * om**k
        dur = -1 + S_HALF * q0
        dua = -q_th * om ** (k - 1)
        guu_d = (
            (-1 + a00 * om**k)
            + 2 * (a0r * om**k) * dur
            + 2 * (a0a * om ** (k + 1)) * dua
            + (1 + arr * om**k) * dur**2
            + 2 * (ara * om ** (k + 1)) * dur * dua
            + om**2 * dua**2
        )
        gp = sp.Poly(sp.expand(guu_d), om)
        for deg in range(2 * k):
            require(gp.nth(deg) == 0, f"D={dim} g^{{uu}} vanishes at Om^{deg}")

    # Conformal scalar wave V_eff
    p_s = (d_sym - 2) * S_HALF
    v_eff = r_s ** (p_s + 2) * r_s ** (-(d_sym - 2)) * sp.diff(r_s ** (d_sym - 2) * sp.diff(r_s ** (-p_s), r_s), r_s)
    require_zero_sym(v_eff + (d_sym - 2) * (d_sym - 4) * sp.Rational(1, 4), "V_eff = -(D-2)(D-4)/4", simplify=True)

    # Energy current J.ds and J.(-df) on Minkowski conformal metric
    pu, po, pa_s, dlt = sp.symbols("pu po pa dlt", real=True)
    tgi = sp.Matrix([[0, 1, 0], [1, om**2, 0], [0, 0, 1]])
    dp = sp.Matrix([pu, po, pa_s])
    vv = sp.Matrix([1, -1, 0])
    j_cur = -(tgi * dp) * (vv.T * dp)[0] + S_HALF * vv * (dp.T * tgi * dp)[0]
    require_zero_sym((sp.Matrix([1, -1, 0]).T * j_cur)[0] - (pu**2 + po**2 + pa_s**2 + om**2 * pu * po), "J.ds")
    df_co = sp.Matrix([-dlt, 1 + dlt, 0])
    require_zero_sym((df_co.T * tgi * df_co)[0] - (-2 * dlt * (1 + dlt) + om**2 * (1 + dlt) ** 2), "tilde_g(df,df)")

    # 5h. D=4 stationary BMS supertranslation X_f (l=2, 3) and 4D Schwarzschild boost F^{0r} = 4M/r^2
    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
    xs_b = [x1, x2, x3]
    r_b = sp.sqrt(x1**2 + x2**2 + x3**2)
    cs_b = [t_s, x1, x2, x3]
    for deg, f_b in ((2, (x1**2 - x2**2) / r_b**2), (3, (x1**3 - 3 * x1 * x2**2) / r_b**3)):
        df_b = -deg * (deg + 1) * f_b
        xdn_b = [-(f_b + S_HALF * df_b)] + [S_HALF * df_b * xs_b[i] / r_b - r_b * sp.diff(f_b, xs_b[i]) for i in range(3)]
        hb = sp.Matrix([[sp.diff(xdn_b[j], cs_b[i]) + sp.diff(xdn_b[i], cs_b[j]) for j in range(4)] for i in range(4)])
        require_zero_sym(-hb[0, 0] + hb[1, 1] + hb[2, 2] + hb[3, 3], f"BMS l={deg} tr(h)=0", simplify=True)
        ell_b = [sp.Integer(1), x1 / r_b, x2 / r_b, x3 / r_b]
        for j in range(4):
            require_zero_sym(sum(ell_b[i] * hb[i, j] for i in range(4)), f"BMS l={deg} ell.h[{j}]=0", simplify=True)

    # Leading O(r^{-2}) boost charge F^{0r}(L_{X_B} g, d_1) at t = 0 for g = eta + (2M/r) delta
    g_lin = sp.diag(-1 + 2 * mass / r_b, 1 + 2 * mass / r_b, 1 + 2 * mass / r_b, 1 + 2 * mass / r_b)
    xb_up = [x1, t_s, sp.Integer(0), sp.Integer(0)]
    h_bst = sp.Matrix([
        [
            sum(
                xb_up[c] * sp.diff(g_lin[a, b], cs_b[c])
                + g_lin[c, b] * sp.diff(xb_up[c], cs_b[a])
                + g_lin[a, c] * sp.diff(xb_up[c], cs_b[b])
                for c in range(4)
            )
            for b in range(4)
        ]
        for a in range(4)
    ])
    # At t = 0, O(r^{-2}) part uses flat eta since h_bst = O(r^{-1}) and d h_bst = O(r^{-2}):
    # K_{d_1}^{0i} = -(d_i h_{01} - d_0 h_{i1}), V^0 = -(sum_j d_j h_{0j} - sum_j d_0 h_{jj})
    v0_bst = -(sum(sp.diff(h_bst[0, j], cs_b[j]) - sp.diff(h_bst[j, j], t_s) for j in range(1, 4))).subs(t_s, 0)
    f0r_bst = sum(
        (xs_b[i - 1] / r_b)
        * (-(sp.diff(h_bst[0, 1], cs_b[i]) - sp.diff(h_bst[i, 1], t_s)).subs(t_s, 0) - (v0_bst if i == 1 else 0))
        for i in range(1, 4)
    )
    require_zero_sym(f0r_bst - 4 * mass / r_b**2, "4D Schwarzschild boost F^{0r} = 4M/r^2", simplify=True)
    print("[PASS] Suite 5 [ALGEBRAIC-IDENTITY]: w_IW=w_bar (D=4,5,6,7,9 & general D), Lichnerowicz, TT, w^u/w^r, F^tr=0, g^{uu}, V_eff, BMS, boost")


# ---------------------------------------------------------------------------
# Suite 6: Horizon GNC, Raychaudhuri, Iyer-Wald F^{v rho}, and MOTS zero mode
# ---------------------------------------------------------------------------
def suite_6_horizon_gnc() -> None:
    """Verify GNC-to-Poincare, 6 GNC ODEs, Raychaudhuri, w^rho, F^{v rho}, MOTS."""
    # 6a. GNC-to-Poincare pullback of g^{NH}
    t_s, r_s, y_s, ph = sp.symbols("T R y ph", real=True)
    l2 = sp.Function("L2")(y_s)
    gyy = sp.Function("gyy")(y_s)
    gpp = sp.Function("gpp")(y_s)
    kc = sp.Symbol("k", real=True)
    # v = T - 1/R, rho = L2 * R, y_t = y, ph_t = ph + k * log(R)
    src_cs = [t_s, r_s, y_s, ph]
    tgt = [t_s - 1 / r_s, l2 * r_s, y_s, ph + kc * sp.log(r_s)]
    jac = sp.Matrix([[sp.diff(tgt[a], src_cs[b]) for b in range(4)] for a in range(4)])
    rho_e = l2 * r_s
    k_sq = kc**2 * gpp
    f0 = (l2 - k_sq) / l2**2
    by0 = -sp.diff(l2, y_s) / l2
    bp0 = -kc * gpp / l2
    g_gnc = sp.Matrix([
        [-rho_e**2 * f0, 1, rho_e * by0, rho_e * bp0],
        [1, 0, 0, 0],
        [rho_e * by0, 0, gyy, 0],
        [rho_e * bp0, 0, 0, gpp],
    ])
    g_poinc = sp.Matrix([
        [-l2 * r_s**2 + gpp * kc**2 * r_s**2, 0, 0, -gpp * kc * r_s],
        [0, l2 / r_s**2, 0, 0],
        [0, 0, gyy, 0],
        [-gpp * kc * r_s, 0, 0, gpp],
    ])
    diff_pb = (jac.T * g_gnc * jac - g_poinc).applyfunc(sp.simplify)
    require(diff_pb == sp.zeros(4, 4), "GNC-to-Poincare pullback")

    # 6b. Exact GNC inverse, 6 GNC ODEs, Raychaudhuri, F^{v rho}, and d_rho(L_{txi} g)_{vA}
    v, rho, x, y = sp.symbols("v rho x y", real=True)
    gc = [v, rho, x, y]
    fv = sp.Function("F")(v, rho, x, y)
    bxv = sp.Function("bx")(v, rho, x, y)
    byv = sp.Function("by")(v, rho, x, y)
    mxx = sp.Function("mxx")(v, rho, x, y)
    mxy = sp.Function("mxy")(v, rho, x, y)
    myy = sp.Function("myy")(v, rho, x, y)
    gv = sp.Matrix([
        [-rho**2 * fv, 1, rho * bxv, rho * byv],
        [1, 0, 0, 0],
        [rho * bxv, 0, mxx, mxy],
        [rho * byv, 0, mxy, myy],
    ])
    mu = sp.Matrix([[mxx, mxy], [mxy, myy]])
    detm = mxx * myy - mxy**2
    mui = sp.Matrix([[myy, -mxy], [-mxy, mxx]]) / detm
    bvec = sp.Matrix([bxv, byv])
    bup = mui * bvec
    b2 = (bvec.T * bup)[0]
    gvi = sp.Matrix([
        [0, 1, 0, 0],
        [1, rho**2 * (fv + b2), -rho * bup[0], -rho * bup[1]],
        [0, -rho * bup[0], mui[0, 0], mui[0, 1]],
        [0, -rho * bup[1], mui[1, 0], mui[1, 1]],
    ])
    require((gv * gvi - sp.eye(4)).applyfunc(sp.cancel) == sp.zeros(4, 4), "Exact GNC inverse")
    require_zero_sym(gv.det() + detm, "det(g_GNC) = -det(mu)")

    def gam_v(c: int, a: int, b: int):
        return S_HALF * sum(
            gvi[c, d] * (sp.diff(gv[d, b], gc[a]) + sp.diff(gv[d, a], gc[b]) - sp.diff(gv[a, b], gc[d]))
            for d in range(4)
        )

    rvv0 = sp.Integer(0)
    for b in range(4):
        rvv0 += sp.diff(gam_v(b, 0, 0), gc[b]).subs(rho, 0) - sp.diff(gam_v(b, b, 0), v).subs(rho, 0)
        for e in range(4):
            rvv0 += (gam_v(e, 0, 0) * gam_v(b, b, e) - gam_v(e, b, 0) * gam_v(b, 0, e)).subs(rho, 0)
    kmat = S_HALF * mu.applyfunc(lambda e: sp.diff(e, v))
    kup = mui * kmat
    ray = (-sp.diff(kup[0, 0] + kup[1, 1], v) - (kup * kup).trace()).subs(rho, 0)
    require_zero_sym(rvv0 - ray, "Exact GNC Raychaudhuri R_{vv}|_0", simplify=True)

    # Stationary GNC (v-independent F, beta, mu)
    fs = sp.Function("Fs")(rho, x, y)
    bxs = sp.Function("bxs")(rho, x, y)
    bys = sp.Function("bys")(rho, x, y)
    uxx = sp.Function("uxx")(rho, x, y)
    uxy = sp.Function("uxy")(rho, x, y)
    uyy = sp.Function("uyy")(rho, x, y)
    gg = sp.Matrix([
        [-rho**2 * fs, 1, rho * bxs, rho * bys],
        [1, 0, 0, 0],
        [rho * bxs, 0, uxx, uxy],
        [rho * bys, 0, uxy, uyy],
    ])
    xv, xr, xx, xy = [sp.Function(nm)(v, rho, x, y) for nm in ("Xv", "Xr", "Xx", "Xy")]
    xvec = [xv, xr, xx, xy]

    def lie_gg(vec, a: int, b: int):
        return sum(
            vec[c] * sp.diff(gg[a, b], gc[c])
            + gg[c, b] * sp.diff(vec[c], gc[a])
            + gg[a, c] * sp.diff(vec[c], gc[b])
            for c in range(4)
        )

    require_zero_sym(lie_gg(xvec, 0, 0).subs(rho, 0) - 2 * sp.diff(xr, v).subs(rho, 0), "GNC ODE 1")
    require_zero_sym(
        lie_gg(xvec, 0, 2).subs(rho, 0) - (xr * bxs + sp.diff(xr, x) + uxx * sp.diff(xx, v) + uxy * sp.diff(xy, v)).subs(rho, 0),
        "GNC ODE 2",
    )
    require_zero_sym(
        sp.diff(lie_gg(xvec, 0, 0), rho).subs(rho, 0)
        - (-2 * fs * xr + 2 * sp.diff(xr, v, rho) + 2 * bxs * sp.diff(xx, v) + 2 * bys * sp.diff(xy, v)).subs(rho, 0),
        "GNC ODE 3",
    )
    require_zero_sym(lie_gg(xvec, 1, 1) - 2 * sp.diff(xv, rho), "GNC ODE 4")
    require_zero_sym(
        lie_gg(xvec, 1, 2) - (sp.diff(xv, x) + rho * bxs * sp.diff(xv, rho) + uxx * sp.diff(xx, rho) + uxy * sp.diff(xy, rho)),
        "GNC ODE 5",
    )
    require_zero_sym(
        lie_gg(xvec, 0, 1) - (sp.diff(xv, v) + sp.diff(xr, rho) - rho**2 * fs * sp.diff(xv, rho) + rho * bxs * sp.diff(xx, rho) + rho * bys * sp.diff(xy, rho)),
        "GNC ODE 6",
    )

    # d_rho (L_{txi} g)_{vA}|_0 = -2 d_A d_v f
    ff = sp.Function("ff")(v, x, y)
    detu = uxx * uyy - uxy**2
    u_inv = sp.Matrix([[uyy, -uxy], [-uxy, uxx]]) / detu
    ya = -u_inv * sp.Matrix([sp.diff(ff, x), sp.diff(ff, y)])
    txi = [
        ff,
        -rho * sp.diff(ff, v) + rho**2 * sp.Function("r2")(v, x, y),
        rho * ya[0] + rho**2 * sp.Function("x2")(v, x, y),
        rho * ya[1] + rho**2 * sp.Function("y2")(v, x, y),
    ]
    require_zero_sym(sp.diff(lie_gg(txi, 0, 2), rho).subs(rho, 0) + 2 * sp.diff(ff, v, x), "d_rho(L_txi g)_{vx}", simplify=True)
    require_zero_sym(sp.diff(lie_gg(txi, 0, 3), rho).subs(rho, 0) + 2 * sp.diff(ff, v, y), "d_rho(L_txi g)_{vy}", simplify=True)

    # Exact F^{v rho}(h, X)|_{rho=0} with non-constant mu_0 and nonzero h_{vv,1}
    eps_s = sp.Symbol("eps", real=True)
    hvv1, hvx1, hvy1 = [sp.Function(nm)(v, x, y) for nm in ("hvv1", "hvx1", "hvy1")]
    hxx, hxy, hyy = [sp.Function(nm)(v, x, y) for nm in ("hxx", "hxy", "hyy")]
    yr_f, ax_f, ay_f = [sp.Function(nm)(v, x, y) for nm in ("Yr", "Ax", "Ay")]
    gs_h = gg + eps_s * sp.Matrix([
        [rho * hvv1, 0, rho * hvx1, rho * hvy1],
        [0, 0, 0, 0],
        [rho * hvx1, 0, hxx, hxy],
        [rho * hvy1, 0, hxy, hyy],
    ])
    x_hor = [ff + rho * sp.Function("f1")(v, x, y), rho * yr_f, ax_f + rho * sp.Function("ax1")(v, x, y), ay_f + rho * sp.Function("ay1")(v, x, y)]
    xi_dn = [sum(gs_h[c, e] * x_hor[e] for e in range(4)) for c in range(4)]
    det_s = (uxx + eps_s * hxx) * (uyy + eps_s * hyy) - (uxy + eps_s * hxy) ** 2
    sdet_s = sp.sqrt(det_s)
    # At rho = 0, gs_h^{vc} = delta^c_rho and gs_h^{rho d} = delta^d_v for all eps_s
    k_vr = (sdet_s * (sp.diff(xi_dn[1], v) - sp.diff(xi_dn[0], rho))).subs(rho, 0)
    dk_vr = sp.diff(k_vr, eps_s).subs(eps_s, 0)
    tr_h = (u_inv[0, 0] * hxx + 2 * u_inv[0, 1] * hxy + u_inv[1, 1] * hyy).subs(rho, 0)
    d_th = S_HALF * sp.diff(tr_h, v)
    sdet0 = sp.sqrt(detu.subs(rho, 0))
    d_eps = S_HALF * sdet0 * tr_h
    f_vr = dk_vr + ff * sdet0 * (hvv1 - 2 * d_th)
    f_vr_exp = (
        (sp.diff(ff, v) - yr_f - ax_f * bxs.subs(rho, 0) - ay_f * bys.subs(rho, 0)) * d_eps
        - 2 * ff * d_th * sdet0
        - (ax_f * hvx1 + ay_f * hvy1) * sdet0
    )
    require_zero_sym(f_vr - f_vr_exp, "Exact F^{v rho}(h, X)|_0 (non-constant mu_0)", simplify=True)

    # 6c. Exact w^rho(h, d_v h)|_0 and v^rho(h)|_0 in D = 4, 5, 6, 7 (exact Fraction, general beta & d_rho mu)
    for dim in (4, 5, 6, 7):
        m = dim - 2
        gen = DetLCG(30013 + dim)
        # At rho = 0 in normal coords on B: g_0 = [[0,1,0],[1,0,0],[0,0,I_m]]
        g0 = [[ZERO] * dim for _ in range(dim)]
        g0[0][1] = g0[1][0] = ONE
        for i in range(m):
            g0[2 + i][2 + i] = ONE
        # d_c g_{ab} at rho = 0: only c = 1 (rho) is nonzero (g_{vA} = rho beta_A, g_{AB} = I + rho mu1)
        dg = [[[ZERO] * dim for _ in range(dim)] for _ in range(dim)]
        for i in range(m):
            bi = gen.next_frac(4)
            dg[1][0][2 + i] = dg[1][2 + i][0] = bi
            for j in range(i, m):
                dg[1][2 + i][2 + j] = dg[1][2 + j][2 + i] = gen.next_frac(4)

        def dual(a: int) -> int:
            return 1 - a if a < 2 else a

        gam0 = [
            [
                [HALF * (dg[a][dual(c)][b] + dg[b][dual(c)][a] - dg[dual(c)][a][b]) for b in range(dim)]
                for a in range(dim)
            ]
            for c in range(dim)
        ]

        def mk_gnc_h(trace_free: bool):
            hm = [[ZERO] * dim for _ in range(dim)]
            dhm = [[[ZERO] * dim for _ in range(dim)] for _ in range(dim)]
            for i in range(m):
                for j in range(i, m):
                    hm[2 + i][2 + j] = hm[2 + j][2 + i] = gen.next_frac(4)
                    for c in range(dim):
                        dhm[c][2 + i][2 + j] = dhm[c][2 + j][2 + i] = gen.next_frac(4)
            if trace_free:
                tr0 = sum(hm[2 + i][2 + i] for i in range(m))
                for i in range(m):
                    hm[2 + i][2 + i] -= tr0 * Fraction(1, m)
                for c in [0] + list(range(2, dim)):
                    trc = sum(dhm[c][2 + i][2 + i] for i in range(m))
                    for i in range(m):
                        dhm[c][2 + i][2 + i] -= trc * Fraction(1, m)
            # h_{vv} = rho hvv1 (even nonzero!), h_{vA} = rho hvA1, h_{rho *} = 0
            dhm[1][0][0] = gen.next_frac(4)
            for i in range(m):
                dhm[1][0][2 + i] = dhm[1][2 + i][0] = gen.next_frac(4)
            return hm, dhm

        def cov_h(hm, dhm):
            return [
                [
                    [
                        dhm[c][a][b] - sum(gam0[e][c][a] * hm[e][b] + gam0[e][c][b] * hm[a][e] for e in range(dim))
                        for b in range(dim)
                    ]
                    for a in range(dim)
                ]
                for c in range(dim)
            ]

        # v^rho check (even with trace != 0 and hvv1 != 0)
        hg, dhg = mk_gnc_h(False)
        nhg = cov_h(hg, dhg)
        v_rho = sum(nhg[c][0][dual(c)] - nhg[0][c][dual(c)] for c in range(dim))
        tr_dv = sum(dhg[0][2 + i][2 + i] for i in range(m))
        require(v_rho == dhg[1][0][0] - tr_dv, f"D={dim} v^rho|_0 = hvv1 - 2 dtheta")

        # w^rho(h1, h2)|_0 for h1, h2 with delta eps = 0, delta theta = 0 (even hvv1 != 0!)
        h1, dh1 = mk_gnc_h(True)
        h2, dh2 = mk_gnc_h(True)
        nh1, nh2 = cov_h(h1, dh1), cov_h(h2, dh2)

        def q_rho(nha, hb):
            # Using Wald's 5-term P with a = rho (so g^{rho b} = delta^b_0)
            trb = sum(hb[i][dual(i)] for i in range(dim))
            dtra = [sum(nha[d][i][dual(i)] for i in range(dim)) for d in range(dim)]
            s = ZERO
            for f in range(dim):
                for d in range(dim):
                    hbu = hb[dual(f)][dual(d)]
                    s += hbu * (nha[d][0][f] - HALF * nha[0][f][d])
            for d in range(dim):
                s -= HALF * hb[0][dual(d)] * dtra[d]
                s -= HALF * trb * nha[d][0][dual(d)]
            s += HALF * trb * dtra[0]
            return s

        wr = q_rho(nh1, h2) - q_rho(nh2, h1)
        wr_exp = HALF * sum(
            h1[2 + i][2 + j] * dh2[0][2 + i][2 + j] - h2[2 + i][2 + j] * dh1[0][2 + i][2 + j]
            for i in range(m)
            for j in range(m)
        )
        require(wr == wr_exp, f"D={dim} w^rho|_0 = (1/2)(h1 d_v h2 - h2 d_v h1)")
    print("[PASS] Suite 6 [ALGEBRAIC-IDENTITY]: GNC-to-Poincare, 6 GNC ODEs, Raychaudhuri, F^{v rho}, d_rho(L_txi g)_{vA}=-2 d_A d_v f, v^rho & w^rho (D=4,5,6,7)")


# ---------------------------------------------------------------------------
# Suite 7: Corvino-Schoen constraint adjoint, NHEK KIDs, and Hardy/Korn
# ---------------------------------------------------------------------------
def suite_7_corvino_schoen() -> None:
    """Verify C^* on 4D NHEK SL(2,R)xU(1) KIDs, Killing ODE, and Hardy/Hessian."""
    # 7a. |D^2 u - (Delta u) h|^2 = |D^2 u|^2 + (d - 2) (Delta u)^2 and dim k_0 bound
    d_s, h2_n, tr_u = sp.symbols("d h2 tr")
    require_zero_sym((h2_n - 2 * tr_u**2 + d_s * tr_u**2) - (h2_n + (d_s - 2) * tr_u**2), "Hessian norm")
    require_zero_sym(1 + 2 * d_s + d_s * (d_s - 1) * S_HALF - (d_s + 1) * (d_s + 2) * S_HALF, "KID dim D(D+1)/2")

    # 7b. 1D Hardy product-rule identities for Phi = exp(-1/s), sigma = exp(-2/s)
    s = sp.Symbol("s", positive=True)
    f = sp.Function("f")(s)
    sig = sp.exp(-2 / s)
    for k in (1, 2):
        # d/ds ( (1/2) s^{2-4k} sig f^2 ) = s^{-4k} sig f^2 - (2k-1) s^{1-4k} sig f^2 + s^{2-4k} sig f f'
        lhs = sp.diff(S_HALF * s ** (2 - 4 * k) * sig * f**2, s)
        rhs = sig * (s ** (-4 * k) * f**2 - (2 * k - 1) * s ** (1 - 4 * k) * f**2 + s ** (2 - 4 * k) * f * sp.diff(f, s))
        require_zero_sym(lhs - rhs, f"1D Hardy identity k={k}")

    # 7c. 4D NHEK T=0 slice: H = 0, J = 0, and all 4 SL(2,R) x U(1) KIDs in ker C_0^*
    y, x, ph = sp.symbols("y x ph", real=True)
    cs = [y, x, ph]
    l2 = (1 + x**2) * S_HALF
    lv = sp.sqrt(l2)
    gpp = 2 * (1 - x**2) / (1 + x**2)
    hm = sp.diag(l2, l2 / (1 - x**2), gpp)
    hi = sp.diag(1 / l2, (1 - x**2) / l2, 1 / gpp)
    k_mat = sp.Matrix([[0, 0, gpp / (2 * lv)], [0, 0, 0], [gpp / (2 * lv), 0, 0]])
    pi_up = hi * k_mat * hi
    gm = [
        [
            [
                S_HALF * hi[c, c] * (sp.diff(hm[c, b], cs[a]) + sp.diff(hm[c, a], cs[b]) - sp.diff(hm[a, b], cs[c]))
                for b in range(3)
            ]
            for a in range(3)
        ]
        for c in range(3)
    ]
    rup = [
        [
            [
                [
                    sp.diff(gm[d][a][c], cs[b])
                    - sp.diff(gm[d][b][c], cs[a])
                    + sum(gm[e][a][c] * gm[d][b][e] - gm[e][b][c] * gm[d][a][e] for e in range(3))
                    for d in range(3)
                ]
                for c in range(3)
            ]
            for b in range(3)
        ]
        for a in range(3)
    ]
    ric = sp.Matrix([[sum(rup[a][b][c][b] for b in range(3)) for c in range(3)] for a in range(3)])
    rs = sum(hi[a, a] * ric[a, a] for a in range(3))
    pi2 = sum(k_mat[a, b] * pi_up[a, b] for a in range(3) for b in range(3))
    require_zero_sym(rs - pi2, "NHEK H constraint", simplify=True)
    for k in range(3):
        divp = sum(
            sp.diff(pi_up[j, k], cs[j])
            + sum(gm[j][j][e] * pi_up[e, k] + gm[k][j][e] * pi_up[j, e] for e in range(3))
            for j in range(3)
        )
        require_zero_sym(divp, f"NHEK J_{k} constraint", simplify=True)

    ricu = hi * ric * hi
    pipi = pi_up * hm * pi_up
    dpi = [
        [
            [
                sp.diff(pi_up[i, j], cs[k])
                + sum(gm[i][k][e] * pi_up[e, j] + gm[j][k][e] * pi_up[i, e] for e in range(3))
                for j in range(3)
            ]
            for i in range(3)
        ]
        for k in range(3)
    ]
    kids = [
        ("d_T", -lv * sp.exp(y), [sp.Integer(0), sp.Integer(0), -sp.exp(y)]),
        ("dilation", sp.Integer(0), [sp.Integer(1), sp.Integer(0), sp.Integer(0)]),
        ("d_phi", sp.Integer(0), [sp.Integer(0), sp.Integer(0), sp.Integer(1)]),
        ("SCT", -lv * sp.exp(-y), [sp.Integer(0), sp.Integer(0), sp.exp(-y)]),
    ]
    for nm, u_k, x_up in kids:
        x_dn = [hm[i, i] * x_up[i] for i in range(3)]
        dx_dn = [[sp.diff(x_dn[j], cs[i]) - sum(gm[e][i][j] * x_dn[e] for e in range(3)) for j in range(3)] for i in range(3)]
        dx_up = [[sp.diff(x_up[j], cs[i]) + sum(gm[j][i][e] * x_up[e] for e in range(3)) for j in range(3)] for i in range(3)]
        ddu = [[sp.diff(u_k, cs[i], cs[j]) - sum(gm[e][i][j] * sp.diff(u_k, cs[e]) for e in range(3)) for j in range(3)] for i in range(3)]
        lapu = sum(hi[i, i] * ddu[i][i] for i in range(3))
        div_x = sum(dx_up[k][k] for k in range(3))
        pi_dx = sum(pi_up[k, l] * dx_dn[k][l] for k in range(3) for l in range(3))
        for i in range(3):
            for j in range(3):
                require_zero_sym(dx_dn[i][j] + dx_dn[j][i] - 2 * u_k * k_mat[i, j], f"NHEK KID {nm} P2[{i},{j}]", simplify=True)
                p1_ij = (
                    hi[i, i] * hi[j, j] * ddu[i][j]
                    - lapu * hi[i, j]
                    + u_k * (-ricu[i, j] - 2 * pipi[i, j])
                    + sum(dx_up[k][i] * pi_up[j, k] + dx_up[k][j] * pi_up[i, k] for k in range(3))
                    - div_x * pi_up[i, j]
                    - sum(x_up[k] * dpi[k][i][j] for k in range(3))
                    + hi[i, j] * pi_dx
                )
                require_zero_sym(p1_ij, f"NHEK KID {nm} P1[{i},{j}]", simplify=True)

    # 7d. Killing 2nd-derivative identity on 3D NHEK slice (non-Ricci-flat!)
    x_test = [y**2 * x, x**2, y + x]
    dx = [[sp.diff(x_test[b], cs[a]) - sum(gm[e][a][b] * x_test[e] for e in range(3)) for b in range(3)] for a in range(3)]
    ddx = [
        [
            [sp.diff(dx[a][b], cs[c]) - sum(gm[e][c][a] * dx[e][b] + gm[e][c][b] * dx[a][e] for e in range(3)) for b in range(3)]
            for a in range(3)
        ]
        for c in range(3)
    ]
    for k, i, j in itertools.product(range(3), repeat=3):
        lhs = (ddx[k][i][j] + ddx[k][j][i]) + (ddx[i][j][k] + ddx[i][k][j]) - (ddx[j][k][i] + ddx[j][i][k])
        rhs = 2 * ddx[k][i][j] + 2 * sum(rup[i][j][k][l] * x_test[l] for l in range(3))
        require_zero_sym(lhs - rhs, f"Killing 2nd-deriv ({k},{i},{j})", simplify=True)

    # 7e. Warped-product (L_X h_0) formulas for h_0 = L(x)^2 dy^2 + mu_{AB}(x) dx^A dx^B
    xy_f = sp.Function("Xy")(y, x, ph)
    xx_f = sp.Function("Xx")(y, x, ph)
    xp_f = sp.Function("Xp")(y, x, ph)
    x_up_w = [xy_f / l2, xx_f * hi[1, 1], xp_f * hi[2, 2]]
    l_yy = sum(x_up_w[c] * sp.diff(hm[0, 0], cs[c]) + 2 * hm[c, 0] * sp.diff(x_up_w[c], y) for c in range(3))
    l_yx = sum(
        x_up_w[c] * sp.diff(hm[0, 1], cs[c])
        + hm[c, 1] * sp.diff(x_up_w[c], y)
        + hm[0, c] * sp.diff(x_up_w[c], x)
        for c in range(3)
    )
    require_zero_sym(l_yy - (2 * sp.diff(xy_f, y) + x_up_w[1] * sp.diff(l2, x)), "(L_X h_0)_{yy}", simplify=True)
    require_zero_sym(
        l_yx - (sp.diff(xx_f, y) + sp.diff(xy_f, x) - (sp.diff(l2, x) / l2) * xy_f),
        "(L_X h_0)_{yx}",
        simplify=True,
    )
    print("[PASS] Suite 7 [ALGEBRAIC-IDENTITY]: Hardy/Hessian, Killing ODE, warped L_X h_0, and 4/4 NHEK SL(2,R)xU(1) KIDs in ker C_0^*")


# ---------------------------------------------------------------------------
# Suite 8: Concrete odd-D cohomogeneity-1 extremal Myers-Perry (incl. D=7 S^5)
# ---------------------------------------------------------------------------
def _verify_d7_s5_exact() -> None:
    """Directly verify O^(2) on D=7 squashed S^5 for kappa=2, m=(2,-2,0) over Q(i, sqrt(2))."""
    # Use 2D exact rational jets in (s1, s2) on S^5 (z_I = sqrt(s_I) e^{i phi_I}, s3 = 1 - s1 - s2)
    # with exact Fourier factor exp(2 i (phi_1 - phi_2))!
    # Represent Q(i) as pairs (re, im) of Jet2Q vectors.
    jrs = [Jet2Q(k) for k in range(5)]
    jr0, jr1, jr2, jr3, jr4 = jrs
    s1_0, s2_0 = Fraction(1, 5), Fraction(3, 10)
    s1 = jr4.var(0, s1_0)
    s2 = jr4.var(1, s2_0)
    one = jr4.const(ONE)
    s3 = jr4.sub(jr4.sub(one, s1), s2)
    ss = [s1, s2, s3]
    # Coords on S^5: (0=s1, 1=s2, 2=phi1, 3=phi2, 4=phi3).
    # ds^2_{S^5} = sum_I (ds_I^2 / (4 s_I) + s_I dphi_I^2), with ds_3 = -ds_1 - ds_2.
    # eta_H = dpsi + A = sum_I s_I dphi_I.
    # For N=2, L=1: r_+^2 = 12, B^2 = 36, B^2 - r_+^2 = 24, k = k_psi (d_phi1 + d_phi2 + d_phi3),
    # k_psi = -1/(3 sqrt(2)) = -sqrt(2)/6 (so k^2 = 36 * 2/36 = 2).
    # Write k = sqrt(2) * k_tilde where k_tilde = -(1/6) (d_phi1 + d_phi2 + d_phi3) is rational!
    rp2 = Fraction(12)
    b2 = Fraction(36)
    inv_4s = [jr4.scale(jr4.inv(si), Fraction(1, 4)) for si in ss]
    g_ord4 = [[jr4.const(ZERO) for _ in range(5)] for _ in range(5)]
    g_ord4[0][0] = jr4.scale(jr4.add(inv_4s[0], inv_4s[2]), rp2)
    g_ord4[1][1] = jr4.scale(jr4.add(inv_4s[1], inv_4s[2]), rp2)
    g_ord4[0][1] = g_ord4[1][0] = jr4.scale(inv_4s[2], rp2)
    for i in range(3):
        for j in range(3):
            val = jr4.scale(jr4.mul(ss[i], ss[j]), b2 - rp2)
            if i == j:
                val = jr4.add(val, jr4.scale(ss[i], rp2))
            g_ord4[2 + i][2 + j] = val
    gi4 = _jet_mat_inv(jr4, g_ord4)

    # Complex (Q(i)) arithmetic on Jet2Q with Fourier mode m = (2, -2, 0)
    m_phi = [0, 0, Fraction(2), Fraction(-2), ZERO]

    def d_real(jr_in, jr_out, f, ax: int):
        if ax < 2:
            return jr_in.diff(f, ax, jr_out)
        return [ZERO] * jr_out.n

    def d_c(jr_in, jr_out, z, ax: int):
        re, im = z
        if ax < 2:
            return (jr_in.diff(re, ax, jr_out), jr_in.diff(im, ax, jr_out))
        mv = m_phi[ax]
        if mv == ZERO:
            return ([ZERO] * jr_out.n, [ZERO] * jr_out.n)
        # i * mv * (re + i im) = (-mv * im, mv * re)
        return (
            jr_out.scale(jr_in.proj(im, jr_out), -mv),
            jr_out.scale(jr_in.proj(re, jr_out), mv),
        )

    def c_add(jr, a, b):
        return (jr.add(a[0], b[0]), jr.add(a[1], b[1]))

    def c_sub(jr, a, b):
        return (jr.sub(a[0], b[0]), jr.sub(a[1], b[1]))

    def c_rmul(jr, r, z):
        return (jr.mul(r, z[0]), jr.mul(r, z[1]))

    def c_scale(jr, z, cr: Fraction, ci: Fraction = ZERO):
        return (
            jr.sub(jr.scale(z[0], cr), jr.scale(z[1], ci)),
            jr.add(jr.scale(z[1], cr), jr.scale(z[0], ci)),
        )

    def c_proj(jr_in, jr_out, z):
        return (jr_in.proj(z[0], jr_out), jr_in.proj(z[1], jr_out))

    def c_zero(jr):
        return ([ZERO] * jr.n, [ZERO] * jr.n)

    # Christoffel of S^5 (order 3)
    gi3 = [[jr4.proj(gi4[a][b], jr3) for b in range(5)] for a in range(5)]
    g3 = [[jr4.proj(g_ord4[a][b], jr3) for b in range(5)] for a in range(5)]
    gam3 = [[[jr3.const(ZERO) for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for c in range(5):
        for a in range(5):
            for b in range(a, 5):
                s = [ZERO] * jr3.n
                for d in range(5):
                    if not jr3.is_zero(gi3[c][d]):
                        t = jr3.sub(
                            jr3.add(d_real(jr4, jr3, g_ord4[d][b], a), d_real(jr4, jr3, g_ord4[d][a], b)),
                            d_real(jr4, jr3, g_ord4[a][b], d),
                        )
                        s = jr3.add(s, jr3.mul(gi3[c][d], t))
                gam3[c][a][b] = gam3[c][b][a] = jr3.scale(s, HALF)
    gam2 = [[[jr3.proj(gam3[c][a][b], jr2) for b in range(5)] for a in range(5)] for c in range(5)]
    gam1 = [[[jr2.proj(gam2[c][a][b], jr1) for b in range(5)] for a in range(5)] for c in range(5)]
    gam0 = [[[gam1[c][a][b][0] for b in range(5)] for a in range(5)] for c in range(5)]
    g2 = [[jr3.proj(g3[a][b], jr2) for b in range(5)] for a in range(5)]
    gi2 = [[jr3.proj(gi3[a][b], jr2) for b in range(5)] for a in range(5)]
    g0 = [[g2[a][b][0] for b in range(5)] for a in range(5)]
    gi0 = [[gi2[a][b][0] for b in range(5)] for a in range(5)]

    # Riemann and NH vacuum Einstein equation Ric = (1/2) k_a k_b = k_tilde_a k_tilde_b
    rup0 = [[[[ZERO] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for a, b, c, d in itertools.product(range(5), repeat=4):
        rup0[a][b][c][d] = (
            d_real(jr1, jr0, gam1[d][a][c], b)[0]
            - d_real(jr1, jr0, gam1[d][b][c], a)[0]
            + sum(gam0[e][a][c] * gam0[d][b][e] - gam0[e][b][c] * gam0[d][a][e] for e in range(5))
        )
    rdn0 = [
        [
            [[sum(g0[d][e] * rup0[a][b][c][e] for e in range(5)) for d in range(5)] for c in range(5)]
            for b in range(5)
        ]
        for a in range(5)
    ]
    ric0 = [[sum(rup0[a][b][c][b] for b in range(5)) for c in range(5)] for a in range(5)]
    rs0 = sum(gi0[a][b] * ric0[a][b] for a in range(5) for b in range(5))
    kt_up = [ZERO, ZERO, Fraction(-1, 6), Fraction(-1, 6), Fraction(-1, 6)]
    kt_dn0 = [sum(g0[a][b] * kt_up[b] for b in range(5)) for a in range(5)]
    for a in range(5):
        for b in range(5):
            require(ric0[a][b] == kt_dn0[a] * kt_dn0[b], f"D=7 S^5 Ric[{a},{b}] = (1/2) k_a k_b")
    require(rs0 == ONE, "D=7 S^5 R_hat = 1")

    # Unit Hopf 1-form e2 = 6 * eta_H (since B = 6) and unit Hopf vector u2 = (1/6) sum d_phi_I
    eta_h4 = [jr4.const(ZERO), jr4.const(ZERO), s1, s2, s3]
    e2_3 = [jr3.scale(jr4.proj(x, jr3), Fraction(6)) for x in eta_h4]
    e2_2 = [jr3.proj(x, jr2) for x in e2_3]
    u2_up = [ZERO, ZERO, Fraction(1, 6), Fraction(1, 6), Fraction(1, 6)]
    # Horizontal projector P_a^b = delta_a^b - e2_a u2^b, and Kahler tensor J_a^b = (r_+^2 / 2) (d eta_H)_{ac} g^{cb}
    # (since d eta_H = 2 J_FS and g_H|_horiz = r_+^2 g_FS, so J_FS_a^b = (1/2) (d eta_H)_{ac} (r_+^2 g^{cb})!)
    deta3 = [
        [jr3.sub(d_real(jr4, jr3, eta_h4[b], a), d_real(jr4, jr3, eta_h4[a], b)) for b in range(5)]
        for a in range(5)
    ]
    j_mix3 = [[jr3.const(ZERO) for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            s = [ZERO] * jr3.n
            for c in range(5):
                if not jr3.is_zero(deta3[a][c]):
                    s = jr3.add(s, jr3.mul(deta3[a][c], gi3[c][b]))
            j_mix3[a][b] = jr3.scale(s, rp2 * HALF)
    p_hor3 = [
        [jr3.sub(jr3.const(ONE if a == b else ZERO), jr3.scale(e2_3[a], u2_up[b])) for b in range(5)]
        for a in range(5)
    ]
    # Check J^2 = -P_hor at order 0
    for a in range(5):
        for b in range(5):
            j2 = sum(j_mix3[a][c][0] * j_mix3[c][b][0] for c in range(5))
            require(j2 == -p_hor3[a][b][0], f"D=7 S^5 J^2 = -P_hor ({a},{b})")

    # Scalar harmonic Y_S = s1 * s2 * exp(2i(phi1 - phi2)) (kappa = 2, m = (2, -2, 0))
    ys4 = (jr4.mul(s1, s2), [ZERO] * jr4.n)
    dy3 = [d_c(jr4, jr3, ys4, a) for a in range(5)]
    # Horizontal (CP^2) Hessian = P_a^c P_b^d (nabla_c dy_d) (since dy is horizontal, O'Neill's formula!)
    ddy_raw2 = [[c_zero(jr2) for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            z = d_c(jr3, jr2, dy3[b], a)
            for e in range(5):
                z = c_sub(jr2, z, c_rmul(jr2, gam2[e][a][b], c_proj(jr3, jr2, dy3[e])))
            ddy_raw2[a][b] = z
    # Check r_+^2 * Delta_{S^5} Y_S == -32 Y_S (since Y_S is psi-independent and 4*2*(2+2) = 32)
    lap_ys_r = sum(gi0[a][b] * ddy_raw2[a][b][0][0] for a in range(5) for b in range(5))
    lap_ys_i = sum(gi0[a][b] * ddy_raw2[a][b][1][0] for a in range(5) for b in range(5))
    require(rp2 * lap_ys_r == -32 * ys4[0][0] and lap_ys_i == ZERO, "D=7 CP^2 lap(Y_S) = -32 Y_S")

    p_hor2 = [[jr3.proj(p_hor3[a][b], jr2) for b in range(5)] for a in range(5)]
    j_mix2 = [[jr3.proj(j_mix3[a][b], jr2) for b in range(5)] for a in range(5)]
    dy2 = [c_proj(jr3, jr2, z) for z in dy3]

    def apply_pm_vec(v, sgn: int):
        # (1/2) (P - i*sgn*J) v
        out = []
        for a in range(5):
            z = c_zero(jr2)
            for b in range(5):
                z = c_add(jr2, z, c_rmul(jr2, p_hor2[a][b], v[b]))
                z = c_add(jr2, z, c_scale(jr2, c_rmul(jr2, j_mix2[a][b], v[b]), ZERO, Fraction(-sgn)))
            out.append(c_scale(jr2, z, HALF))
        return out

    def apply_pm_ten(ten, s1_sgn: int, s2_sgn: int):
        tmp = [apply_pm_vec(ten[a], s2_sgn) for a in range(5)]
        out = [[c_zero(jr2) for _ in range(5)] for _ in range(5)]
        for b in range(5):
            col = apply_pm_vec([tmp[a][b] for a in range(5)], s1_sgn)
            for a in range(5):
                out[a][b] = col[a]
        return out

    vp = apply_pm_vec(dy2, 1)
    vm = apply_pm_vec(dy2, -1)
    tpp = apply_pm_ten(ddy_raw2, 1, 1)
    tmm = apply_pm_ten(ddy_raw2, -1, -1)
    tpm_a = apply_pm_ten(ddy_raw2, 1, -1)
    tpm = [[c_scale(jr2, c_add(jr2, tpm_a[a][b], tpm_a[b][a]), HALF) for b in range(5)] for a in range(5)]
    tr_tpm = c_zero(jr2)
    for a in range(5):
        for b in range(5):
            tr_tpm = c_add(jr2, tr_tpm, c_rmul(jr2, gi2[a][b], tpm[a][b]))
    for a in range(5):
        for b in range(5):
            gh_ab = jr2.sub(g2[a][b], jr2.mul(e2_2[a], e2_2[b]))
            tpm[a][b] = c_sub(jr2, tpm[a][b], c_scale(jr2, c_rmul(jr2, gh_ab, tr_tpm), Fraction(1, 4)))

    def lift_v(v):
        return [
            [c_add(jr2, c_rmul(jr2, e2_2[a], v[b]), c_rmul(jr2, e2_2[b], v[a])) for b in range(5)]
            for a in range(5)
        ]

    ys2 = c_proj(jr4, jr2, ys4)
    b0 = [
        [c_rmul(jr2, jr2.sub(jr2.mul(e2_2[a], e2_2[b]), jr2.scale(g2[a][b], Fraction(1, 5))), ys2) for b in range(5)]
        for a in range(5)
    ]
    basis = [b0, lift_v(vp), lift_v(vm), tpp, tmm, tpm]

    # d(k_tilde) at origin (k_tilde_a = -6 eta_H_a since B^2 * (-1/6) = -6)
    dkt0 = [[-6 * deta3[a][b][0] for b in range(5)] for a in range(5)]

    def to_sym(re_f: Fraction, im_f: Fraction) -> sp.Expr:
        return sp.Rational(re_f.numerator, re_f.denominator) + sp.I * sp.Rational(im_f.numerator, im_f.denominator)

    def apply_o2(y_ten):
        # Returns (O_0(Y), O_1(Y)) as 5x5 SymPy matrices over Q(i), so O^(2)(Y) = O_0 + sqrt(2) O_1.
        ny1 = [[[c_zero(jr1) for _ in range(5)] for _ in range(5)] for _ in range(5)]
        for c, a, b in itertools.product(range(5), repeat=3):
            z = d_c(jr2, jr1, y_ten[a][b], c)
            for e in range(5):
                if not jr1.is_zero(gam1[e][c][a]):
                    z = c_sub(jr1, z, c_rmul(jr1, gam1[e][c][a], c_proj(jr2, jr1, y_ten[e][b])))
                if not jr1.is_zero(gam1[e][c][b]):
                    z = c_sub(jr1, z, c_rmul(jr1, gam1[e][c][b], c_proj(jr2, jr1, y_ten[a][e])))
            ny1[c][a][b] = z

        def part(comp: int):
            y0 = [[y_ten[a][b][comp][0] for b in range(5)] for a in range(5)]
            require(sum(gi0[a][b] * y0[a][b] for a in range(5) for b in range(5)) == ZERO, "D=7 basis trace-free")
            lap = [[ZERO] * 5 for _ in range(5)]
            for c in range(5):
                for d in range(5):
                    gcd = gi0[c][d]
                    if gcd == ZERO:
                        continue
                    for a in range(5):
                        for b in range(5):
                            s = d_c(jr1, jr0, ny1[d][a][b], c)[comp][0]
                            for e in range(5):
                                s -= (
                                    gam0[e][c][d] * ny1[e][a][b][comp][0]
                                    + gam0[e][c][a] * ny1[d][e][b][comp][0]
                                    + gam0[e][c][b] * ny1[d][a][e][comp][0]
                                )
                            lap[a][b] += gcd * s
            yu1 = [[sum(gi0[r][p] * y0[p][b] for p in range(5)) for b in range(5)] for r in range(5)]
            yu2 = [[sum(gi0[s][q] * yu1[r][q] for q in range(5)) for s in range(5)] for r in range(5)]
            divy = [sum(gi0[c][r] * ny1[c][r][b][comp][0] for c in range(5) for r in range(5)) for b in range(5)]
            o0 = [[ZERO] * 5 for _ in range(5)]
            o1 = [[ZERO] * 5 for _ in range(5)]
            for a in range(5):
                for b in range(5):
                    # L = 1, a = 0, k^2 = 2, R_hat = 1
                    v0 = -lap[a][b] + (6 - 8 + 2 * rs0) * y0[a][b]
                    v0 += sum(ric0[a][r] * yu1[r][b] + ric0[b][r] * yu1[r][a] for r in range(5))
                    v0 -= 2 * sum(rdn0[a][r][b][s] * yu2[r][s] for r in range(5) for s in range(5))
                    o0[a][b] = v0
                    def k_term(u, v):
                        return (
                            -sum(dkt0[u][r] * yu1[r][v] for r in range(5))
                            + 2 * kt_dn0[u] * divy[v]
                            - 2 * sum(kt_up[r] * ny1[u][r][v][comp][0] for r in range(5))
                        )
                    o1[a][b] = HALF * (k_term(a, b) + k_term(b, a))
            return o0, o1

        o0r, o1r = part(0)
        o0i, o1i = part(1)
        m0 = [(o0r[a][b], o0i[a][b]) for a in range(5) for b in range(5)]
        m1 = [(o1r[a][b], o1i[a][b]) for a in range(5) for b in range(5)]
        return m0, m1

    def qi_mul(p, q):
        return (p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0])

    def qi_sub(p, q):
        return (p[0] - q[0], p[1] - q[1])

    def qi_inv(p):
        den = p[0] * p[0] + p[1] * p[1]
        require(den != ZERO, "Q(i) division by zero")
        return (p[0] / den, -p[1] / den)

    def solve_qi(v_rows, w_rows):
        # Exact Gaussian elimination over Q(i) for 25x6 V * M = W (25x6)
        n_r = len(v_rows)
        n_c = 6
        aug = [list(v_rows[r]) + list(w_rows[r]) for r in range(n_r)]
        for col in range(n_c):
            piv = next((r for r in range(col, n_r) if aug[r][col] != (ZERO, ZERO)), None)
            require(piv is not None, f"D=7 6 basis tensors rank < 6 at col {col}")
            if piv != col:
                aug[col], aug[piv] = aug[piv], aug[col]
            inv_p = qi_inv(aug[col][col])
            aug[col] = [qi_mul(val, inv_p) for val in aug[col]]
            for r in range(n_r):
                if r != col and aug[r][col] != (ZERO, ZERO):
                    fac = aug[r][col]
                    aug[r] = [qi_sub(aug[r][c], qi_mul(fac, aug[col][c])) for c in range(2 * n_c)]
        for r in range(n_c, n_r):
            for c in range(n_c, 2 * n_c):
                require(aug[r][c] == (ZERO, ZERO), f"D=7 S^5 subspace invariance ({r},{c})")
        return sp.Matrix([[to_sym(*aug[r][n_c + c]) for c in range(n_c)] for r in range(n_c)])

    v_cols = [
        [(bt[a][b][0][0], bt[a][b][1][0]) for a in range(5) for b in range(5)]
        for bt in basis
    ]
    w0_cols, w1_cols = [], []
    for bt in basis:
        c0, c1 = apply_o2(bt)
        w0_cols.append(c0)
        w1_cols.append(c1)
    v_rows = [[v_cols[c][r] for c in range(6)] for r in range(25)]
    w0_rows = [[w0_cols[c][r] for c in range(6)] for r in range(25)]
    w1_rows = [[w1_cols[c][r] for c in range(6)] for r in range(25)]
    m0 = solve_qi(v_rows, w0_rows)
    m1 = solve_qi(v_rows, w1_rows)
    m6 = m0 + sp.sqrt(2) * m1
    t_s = sp.Symbol("t")
    cp = sp.expand(m6.charpoly(t_s).as_expr())
    expected = sp.expand(
        (t_s + sp.Rational(1, 3))
        * (t_s - sp.Rational(2, 3))
        * (t_s - sp.Rational(8, 3))
        * (t_s - sp.Rational(14, 3))
        * (t_s - sp.Rational(20, 3))
        * (t_s - sp.Rational(35, 3))
    )
    require_zero_sym(cp - expected, "D=7 S^5 exact O^(2) charpoly for kappa=2, m=(2,-2,0)")


def suite_8_cohom1_myers_perry() -> None:
    """Verify DR11 eq. (B.58) charpoly, eigenvector, all odd D >= 7 BF violation, and D=7 S^5."""
    n_s, kap, s_l, x_s, t_s = sp.symbols("N kap s x t")
    # From DR11 eqs. (3.9)-(3.12) with l -> infinity and L = 1:
    rp2 = 2 * n_s * (n_s + 1)
    b2 = (n_s + 1) * rp2
    br4 = sp.cancel(b2 / rp2**2)
    e2_inv = S_HALF
    xi_sq = sp.cancel((e2_inv + br4) / rp2)
    require_zero_sym(xi_sq - 1 / (4 * n_s**2), "|xi|^2 = 1/(4 N^2)", simplify=True)

    ls = s_l**2
    xc = xi_sq / x_s
    mat = sp.Matrix([
        [4 * (n_s + 2) * br4 + 4 * e2_inv, 2 * xc * s_l, 2 * x_s * s_l, 0, 0, 0],
        [2 * x_s * s_l * (1 + 1 / (2 * n_s)), 2 * e2_inv + 2 * (n_s + 4) * br4, 0, (ls - 4 * (n_s + 1)) * xc / s_l, 0, (n_s - 1) * x_s * s_l / n_s],
        [2 * xc * s_l * (1 + 1 / (2 * n_s)), 0, 2 * e2_inv + 2 * (n_s + 4) * br4, 0, (ls - 4 * (n_s + 1)) * x_s / s_l, (n_s - 1) * xc * s_l / n_s],
        [0, 4 * x_s * s_l, 0, 0, 0, 0],
        [0, 0, 4 * xc * s_l, 0, 0, 0],
        [0, 2 * xc * s_l, 2 * x_s * s_l, 0, 0, 8 * br4],
    ]) + ((ls - 4 * (n_s + 1)) / rp2) * sp.eye(6)
    d_conj = sp.diag(1, s_l * x_s, s_l / x_s, x_s**2, 1 / x_s**2, 1)
    m2 = (d_conj.inv() * mat * d_conj).applyfunc(sp.cancel).subs(s_l**2, 4 * kap * (kap + n_s)).applyfunc(sp.cancel)
    require(x_s not in m2.free_symbols, "DR11 eq. (B.58) phase x cancels under similarity")
    cp6 = m2.charpoly(t_s).as_expr()
    eigs6 = [
        2 * (kap - 1) * (kap - n_s - 1) / (n_s * (n_s + 1)),
        2 * kap * (kap - 1) / (n_s * (n_s + 1)),
        2 * kap * (kap + n_s) / (n_s * (n_s + 1)),
        2 + 2 * kap * (kap + n_s) / (n_s * (n_s + 1)),
        2 * (kap + n_s) * (kap + n_s + 1) / (n_s * (n_s + 1)),
        2 * (kap + 1 + n_s) * (kap + 2 * n_s + 1) / (n_s * (n_s + 1)),
    ]
    prod6 = sp.Integer(1)
    for ev in eigs6:
        prod6 *= t_s - ev
    require(sp.cancel(cp6 - prod6) == 0, "DR11 eq. (B.58) 6x6 charpoly == eq. (3.30)")

    # Explicit eigenvector for eigs6[0] with x = w / (2 N), s = 2 q, q^2 = kap (kap + N)
    w_s, q_s = sp.symbols("w q")
    mat_w = mat.subs({x_s: w_s / (2 * n_s), s_l: 2 * q_s})
    evec = sp.Matrix([
        kap * (kap - 1),
        -(kap - 1) * q_s * w_s,
        -(kap - 1) * q_s / w_s,
        kap * (kap + n_s) * w_s**2,
        kap * (kap + n_s) / w_s**2,
        (kap - 1) * (kap + n_s),
    ])
    for r_i in range(6):
        entry = sp.cancel(((mat_w - eigs6[0] * sp.eye(6)) * evec)[r_i])
        num_e, _ = sp.fraction(entry)
        rem_e = sp.rem(sp.Poly(num_e, q_s), sp.Poly(q_s**2 - kap * (kap + n_s), q_s)).as_expr()
        require_zero_sym(rem_e, f"DR11 eq. (B.58) explicit eigenvector row {r_i}")

    # N = 1 (D = 5) 5x5 submatrix (row/col 6 absent): all eigenvalues >= 0 for kap >= 2
    m5 = m2.extract([0, 1, 2, 3, 4], [0, 1, 2, 3, 4]).subs(n_s, 1)
    prod5 = sp.Integer(1)
    for idx_e in (0, 1, 2, 4, 5):
        prod5 *= t_s - eigs6[idx_e].subs(n_s, 1)
    require(sp.cancel(m5.charpoly(t_s).as_expr() - prod5) == 0, "D=5 5x5 charpoly")
    # kappa = 0 (1x1), kappa = 1 (4x4 for N >= 2, 3x3 for N = 1)
    require(sp.cancel(m2[0, 0].subs(kap, 0) - 2 * (2 * n_s + 1) / n_s) == 0, "kappa=0 eigenvalue")
    m4 = m2.extract([0, 1, 2, 5], [0, 1, 2, 5]).subs(kap, 1)
    prod4 = (t_s - 2 / n_s) * (t_s - 2 * (n_s + 1) / n_s) * (t_s - 2 * (n_s + 2) / n_s) * (t_s - 4 * (n_s + 2) / n_s)
    require(sp.cancel(m4.charpoly(t_s).as_expr() - prod4) == 0, "kappa=1 4x4 charpoly")
    m3 = m2.extract([0, 1, 2], [0, 1, 2]).subs({kap: 1, n_s: 1})
    require(sp.cancel(m3.charpoly(t_s).as_expr() - (t_s - 2) * (t_s - 6) * (t_s - 12)) == 0, "D=5 kappa=1 3x3 charpoly")

    # Explicit m = 0 harmonic polynomial P_kappa(z, zbar) for kappa = 2, 3, 4, 5
    z1, zb1, z2, zb2 = sp.symbols("z1 zb1 z2 zb2")
    for kv in (2, 3, 4, 5):
        p_harm = sum((-1) ** j * sp.binomial(kv, j) ** 2 * (z1 * zb1) ** j * (z2 * zb2) ** (kv - j) for j in range(kv + 1))
        require_zero_sym(sp.diff(p_harm, z1, zb1) + sp.diff(p_harm, z2, zb2), f"m=0 harmonic P_{kv}")
        require(p_harm.subs({z1: 1, zb1: 1, z2: 0, zb2: 0}) == (-1) ** kv, f"m=0 harmonic P_{kv} nonzero")

    # All odd D = 2N + 3 >= 7: kappa* = 1 + floor(N/2) gives lam = -k/(2k+1) <= -1/3 < -1/4
    k_s = sp.Symbol("k", integer=True, positive=True)
    lam_min = eigs6[0]
    require(sp.cancel(lam_min.subs({n_s: 2 * k_s, kap: 1 + k_s}) + k_s / (2 * k_s + 1)) == 0, "even N=2k min lam")
    require(sp.cancel(lam_min.subs({n_s: 2 * k_s + 1, kap: 1 + k_s}) + k_s / (2 * k_s + 1)) == 0, "odd N=2k+1 min lam")
    require(sp.cancel(-k_s / (2 * k_s + 1) + sp.Rational(1, 3) + (k_s - 1) / (3 * (2 * k_s + 1))) == 0, "-k/(2k+1) <= -1/3")
    for nv in range(2, 11):
        ks = 1 + nv // 2
        val = Fraction(2 * (ks - 1) * (ks - nv - 1), nv * (nv + 1))
        require(val <= Fraction(-1, 3) and val < Fraction(-1, 4), f"D={2*nv+3} BF violation")

    # Circular-form check of cohom-1 MP: N^I = -Omega(r) for all I (D = 5, 7)
    for nv in (1, 2):
        n_ang = nv + 1
        mus = sp.symbols(f"mu0:{n_ang}")
        dph = sp.symbols(f"dph0:{n_ang}")
        dt, om_r, h_r, r_v = sp.symbols("dt Omr hr rv")
        s_sum = sum(mus[i] ** 2 for i in range(n_ang))
        hopf = sum(mus[i] ** 2 * dph[i] for i in range(n_ang))
        ang_orig = r_v**2 * h_r**2 * (hopf - om_r * dt) ** 2 + r_v**2 * (
            sum(mus[i] ** 2 * dph[i] ** 2 for i in range(n_ang)) - hopf**2
        )
        sh = [dph[i] - om_r * dt for i in range(n_ang)]
        ang_circ = r_v**2 * sum(mus[i] ** 2 * sh[i] ** 2 for i in range(n_ang)) + r_v**2 * (h_r**2 - 1) * (
            sum(mus[i] ** 2 * sh[i] for i in range(n_ang))
        ) ** 2
        diff_c = sp.expand(ang_orig - ang_circ).subs(mus[-1] ** 2, 1 - (s_sum - mus[-1] ** 2))
        require_zero_sym(diff_c, f"D={2*nv+3} cohom-1 MP circular form N^I = -Omega(r)")

    # Direct exact S^5 verification for D = 7, kappa = 2, m = (2, -2, 0)
    _verify_d7_s5_exact()
    print("[PASS] Suite 8 [CONSISTENCY]: DR11 eq. (B.58) 6x6/5x5/4x4/3x3/1x1 & eigvec, all odd D>=7 lam=-k/(2k+1)<=-1/3, circular N^I, and exact D=7 S^5 m=(2,-2,0)")


def main() -> int:
    print("PC-3466 exact symbolic and rational verification")
    print(f"Python {sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}, SymPy {sp.__version__}")
    suite_1_penrose_algebra()
    suite_2_nh_exact_jets()
    suite_3_nhmp5_hertz_and_symplectic()
    suite_4_ads2_and_jets()
    suite_5_symplectic_and_infinity()
    suite_6_horizon_gnc()
    suite_7_corvino_schoen()
    suite_8_cohom1_myers_perry()
    print(f"ALL 8 SUITES PASSED ({CHECK_COUNT} exact checks)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
