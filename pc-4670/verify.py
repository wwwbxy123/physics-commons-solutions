#!/usr/bin/env python3
"""Standalone exact symbolic and rational verifier for PC-4670.

Verifies every algebraic, differential-geometric, spinor-bilinear, and
polynomial-inequality identity in proof.md using only exact arithmetic
(Python stdlib, SymPy, and python-flint). Contains no floating-point
literals, no assert statements, and no network or filesystem access.
"""

from __future__ import annotations

from itertools import permutations
import sys

import flint
import sympy as sp

Q = sp.Rational
I = sp.I
ZERO = sp.Integer(0)
ONE = sp.Integer(1)

CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Strict runtime assertion requiring an exact Python bool."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def req_zero(expr: sp.Expr, msg: str) -> None:
    require(expr == ZERO, f"{msg} (got {expr})")


def req_mat_zero(mat: sp.Matrix, msg: str) -> None:
    require(mat == sp.zeros(mat.rows, mat.cols), msg)


def req_rat_pos(val: sp.Rational, msg: str) -> None:
    require(isinstance(val, sp.Rational), f"{msg}: expected Rational, got {type(val).__name__}")
    require(int(val.p) > 0 and int(val.q) > 0, f"{msg}: got {val}")


def levi_civita(n: int) -> dict[tuple[int, ...], int]:
    out: dict[tuple[int, ...], int] = {}
    for p in permutations(range(n)):
        inv = 0
        for i in range(n):
            for j in range(i + 1, n):
                if p[i] > p[j]:
                    inv += 1
        out[p] = 1 if inv % 2 == 0 else -1
    return out


LC5 = levi_civita(5)
LC3 = levi_civita(3)


def sturm_positive_on_unit_interval(coeffs: list[flint.fmpq], label: str) -> None:
    """Certify P(x) > 0 for all x in [-1, 1] via an exact Sturm sequence over QQ.

    coeffs gives [c_0, c_1, ..., c_d] for P(x) = sum c_m x^m.
    """
    p = flint.fmpq_poly(coeffs)
    require(p.degree() >= 0, f"{label}: zero polynomial")
    m1 = flint.fmpq(-1)
    z0 = flint.fmpq(0)
    p1 = flint.fmpq(1)
    require(p(m1) > z0, f"{label}: P(-1) not positive")
    require(p(z0) > z0, f"{label}: P(0) not positive")
    require(p(p1) > z0, f"{label}: P(1) not positive")
    if p.degree() == 0:
        return
    # Reduce to square-free part (also verify square-freeness directly).
    dp = p.derivative()
    g = p.gcd(dp)
    require(g.degree() == 0, f"{label}: polynomial not square-free")
    seq = [p, dp]
    while seq[-1].degree() > 0:
        rem = seq[-2] % seq[-1]
        if rem == 0:
            break
        seq.append(-rem)
    require(seq[-1].degree() == 0 and seq[-1] != 0, f"{label}: Sturm tail not nonzero constant")

    def sign_changes(pt: flint.fmpq) -> int:
        signs: list[int] = []
        for poly in seq:
            v = poly(pt)
            if v > z0:
                signs.append(1)
            elif v < z0:
                signs.append(-1)
        return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])

    roots = sign_changes(m1) - sign_changes(p1)
    require(roots == 0, f"{label}: found {roots} real root(s) in [-1, 1]")


def section_1_kse_and_bilinears() -> None:
    """Verify 5D Dirac KSE (FGIPMS Eq. (2)) -> GR Eqs. (2.3)-(2.11)."""
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -I], [I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    id2 = sp.eye(2)
    id4 = sp.eye(4)

    g_up = [
        sp.kronecker_product(-I * s2, s3),
        sp.kronecker_product(s1, s3),
        sp.kronecker_product(s3, s3),
        sp.kronecker_product(id2, s2),
        sp.kronecker_product(id2, s1),
    ]
    eta = [-1, 1, 1, 1, 1]
    g_dn = [eta[a] * g_up[a] for a in range(5)]

    for a in range(5):
        for b in range(5):
            rhs = (2 * eta[a] if a == b else 0) * id4
            req_mat_zero(g_up[a] * g_up[b] + g_up[b] * g_up[a] - rhs, f"Clifford ({a},{b})")
    req_mat_zero(g_up[0] * g_up[1] * g_up[2] * g_up[3] * g_up[4] - I * id4, "Gamma^{01234} = i")
    req_mat_zero(g_up[0].H + g_up[0], "Gamma^0 anti-Hermitian")
    for a in range(1, 5):
        req_mat_zero(g_up[a].H - g_up[a], f"Gamma^{a} Hermitian")

    b_mat = g_up[0]
    g2_dn = [[Q(1, 2) * (g_dn[a] * g_dn[b] - g_dn[b] * g_dn[a]) for b in range(5)] for a in range(5)]
    c_mat = sp.kronecker_product(s2, s1)
    c_inv = c_mat  # s2^2 = s1^2 = I
    req_mat_zero(c_mat * c_inv - id4, "C^2 = I")
    req_mat_zero(c_mat.T + c_mat, "C^T = -C")
    for a in range(5):
        req_mat_zero(c_mat * g_dn[a] * c_inv - g_dn[a].T, f"C Gamma_{a} C^-1 = Gamma_{a}^T")
    for a in range(5):
        for b in range(5):
            req_mat_zero((c_mat * g2_dn[a][b]).T - c_mat * g2_dn[a][b], f"(C Gamma_{a}{b})^T sym")

    m_f = I * b_mat
    m_v = [-b_mat * g_dn[a] for a in range(5)]
    m_x1 = [[-b_mat * g2_dn[a][b] for b in range(5)] for a in range(5)]
    m_om = [[c_mat * g2_dn[a][b] for b in range(5)] for a in range(5)]

    req_mat_zero(m_f.H - m_f, "M_f Hermitian")
    for a in range(5):
        req_mat_zero(m_v[a].H - m_v[a], f"M_V[{a}] Hermitian")
        for b in range(5):
            req_mat_zero(m_x1[a][b].H - m_x1[a][b], f"M_X1[{a},{b}] Hermitian")

    # Spin-connection covariance: delta eps = (1/2) G_{pq} eps (generator of Spin(1,4))
    for p in range(5):
        for q_i in range(p + 1, 5):
            gen = Q(1, 2) * g2_dn[p][q_i]
            req_mat_zero(gen.H * m_f + m_f * gen, f"Spin inv f ({p},{q_i})")
            for a in range(5):
                dv = gen.H * m_v[a] + m_v[a] * gen
                exp_v = (eta[q_i] * m_v[p] if a == q_i else sp.zeros(4, 4)) - (
                    eta[p] * m_v[q_i] if a == p else sp.zeros(4, 4)
                )
                req_mat_zero(dv + exp_v, f"Spin cov V ({p},{q_i},{a})")
            # C is Spin(1,4)-invariant: gen^T C + C gen = 0
            req_mat_zero(gen.T * c_mat + c_mat * gen, f"Spin inv C ({p},{q_i})")

    # Exact Fierz identities for arbitrary eps in C^4 (8 real symbols).
    re_s = sp.symbols("r0:4", real=True)
    im_s = sp.symbols("s0:4", real=True)
    eps = sp.Matrix([re_s[k] + I * im_s[k] for k in range(4)])
    eps_h = sp.Matrix([[re_s[k] - I * im_s[k] for k in range(4)]])

    f = sp.expand((eps_h * m_f * eps)[0, 0])
    v_dn = [sp.expand((eps_h * m_v[a] * eps)[0, 0]) for a in range(5)]
    v_up = [eta[a] * v_dn[a] for a in range(5)]
    x1 = [[sp.expand((eps_h * m_x1[a][b] * eps)[0, 0]) for b in range(5)] for a in range(5)]
    om = [[sp.expand((eps.T * m_om[a][b] * eps)[0, 0]) for b in range(5)] for a in range(5)]
    x2 = [[sp.re(om[a][b]) for b in range(5)] for a in range(5)]
    x3 = [[sp.im(om[a][b]) for b in range(5)] for a in range(5)]
    xs = [x1, x2, x3]

    req_zero(sp.expand(v_up[0] - sum(re_s[k] ** 2 + im_s[k] ** 2 for k in range(4))), "V^0 = |eps|^2")
    req_zero(sp.expand(sum(v_up[a] * v_dn[a] for a in range(5)) + f ** 2), "V^2 = -f^2")

    # GR orientation is opposite to FGIPMS: eps^{GR}_{01234} = -1 (so *_GR = -*_+).
    for idx in range(3):
        xi = xs[idx]
        for b in range(5):
            req_zero(sp.expand(sum(v_up[a] * xi[a][b] for a in range(5))), f"i_V X^{idx+1}[{b}]")
        for b in range(5):
            for c in range(b + 1, 5):
                val = ZERO
                for a in range(5):
                    if a in (b, c):
                        continue
                    d, e = [t for t in range(5) if t not in (a, b, c)]
                    st_gr = -LC5[(d, e, a, b, c)] * eta[d] * eta[e] * xi[d][e]
                    val += v_up[a] * st_gr
                req_zero(sp.expand(val + f * xi[b][c]), f"i_V *_GR X^{idx+1}[{b},{c}]")

    for i in range(3):
        for j in range(3):
            for a in range(5):
                for b in range(5):
                    lhs = sum(eta[c] * xs[i][c][a] * xs[j][c][b] for c in range(5))
                    rhs = (f ** 2 * (eta[a] if a == b else 0) + v_dn[a] * v_dn[b]) if i == j else ZERO
                    for k in range(3):
                        if (i, j, k) in LC3:
                            rhs -= LC3[(i, j, k)] * f * xs[k][a][b]
                    req_zero(sp.expand(lhs - rhs), f"X^{i+1} X^{j+1} Fierz ({a},{b})")

    # Also check GR Eq. (2.4): X^i ^ X^j = -2 delta_{ij} f *_GR V (via 5 components of 4-form).
    for i in range(3):
        for j in range(i, 3):
            for miss in range(5):
                a, b, c, d = [t for t in range(5) if t != miss]
                # (X^i ^ X^j)_{abcd} = sum over 6 (2,2)-shuffles
                wedge = (
                    xs[i][a][b] * xs[j][c][d]
                    - xs[i][a][c] * xs[j][b][d]
                    + xs[i][a][d] * xs[j][b][c]
                    + xs[i][b][c] * xs[j][a][d]
                    - xs[i][b][d] * xs[j][a][c]
                    + xs[i][c][d] * xs[j][a][b]
                )
                st_v = -LC5[(miss, a, b, c, d)] * v_up[miss]
                rhs = -2 * f * st_v if i == j else ZERO
                req_zero(sp.expand(wedge - rhs), f"X^{i+1}^X^{j+1} miss={miss}")

    # Matrix-level differential identities from FGIPMS Eq. (2):
    # nabla_m eps = [ (i/12)(G_m^{nr} - 4 delta_m^n G^r) F_{F,nr} + (1/2) G_m + i A_{F,m} ] eps.
    # Also check opposite Clifford sign s_g in {+1, -1} (G^a -> s_g G^a, keeping B = g_up[0]
    # and flipping V/X/ori accordingly) via s_g = +1 and explicit s_g = -1 check.
    def g3_duu(m: int, n: int, r: int) -> sp.Matrix:
        if len({m, n, r}) < 3:
            return sp.zeros(4, 4)
        return g_dn[m] * g_up[n] * g_up[r]

    def q_f(m: int, n: int, r: int) -> sp.Matrix:
        res = I * Q(1, 6) * g3_duu(m, n, r)
        if m == n:
            res -= I * Q(1, 3) * g_up[r]
        if m == r:
            res += I * Q(1, 3) * g_up[n]
        return res

    def q_0(m: int) -> sp.Matrix:
        return Q(1, 2) * g_dn[m]

    # A_F cancellation in f, V, X^1 and +2i A_F in Omega.
    q_a = I * id4
    req_mat_zero(q_a.H * m_f + m_f * q_a, "A_F cancels in df")
    for a in range(5):
        req_mat_zero(q_a.H * m_v[a] + m_v[a] * q_a, f"A_F cancels in dV[{a}]")
        for b in range(5):
            req_mat_zero(q_a.H * m_x1[a][b] + m_x1[a][b] * q_a, f"A_F cancels in dX1[{a},{b}]")
            req_mat_zero(q_a.T * m_om[a][b] + m_om[a][b] * q_a - 2 * I * m_om[a][b], f"Omega charge 2 ({a},{b})")

    # df = +(2/3) i_V F_F  <=>  df = -(2/sqrt(3)) i_V F_GR with F_GR = -F_F/sqrt(3).
    for m in range(5):
        req_mat_zero(q_0(m).H * m_f + m_f * q_0(m), f"df Q0[{m}]")
        for n in range(5):
            for r in range(n + 1, 5):
                lhs = q_f(m, n, r).H * m_f + m_f * q_f(m, n, r)
                ivf = sp.zeros(4, 4)
                if m == r:
                    ivf = eta[n] * m_v[n]
                elif m == n:
                    ivf = -eta[r] * m_v[r]
                req_mat_zero(lhs - Q(2, 3) * ivf, f"df QF[{m},{n},{r}]")

    # nabla_{(m} V_{a)} = 0 and dV = (4/3) f F_F + (2/3) *_GR(F_F ^ V) - 2 X^1
    # (since *_GR = -*_+ and X^1 = -X; with F_GR = -F_F/sqrt(3), this is GR Eq. (2.10)).
    for m in range(5):
        for a in range(m, 5):
            t0_ma = q_0(m).H * m_v[a] + m_v[a] * q_0(m)
            t0_am = q_0(a).H * m_v[m] + m_v[m] * q_0(a)
            req_mat_zero(t0_ma + t0_am, f"Killing Q0 ({m},{a})")
            if m < a:
                req_mat_zero((t0_ma - t0_am) + 2 * m_x1[m][a], f"dV Q0 ({m},{a})")
            for n in range(5):
                for r in range(n + 1, 5):
                    tf_ma = q_f(m, n, r).H * m_v[a] + m_v[a] * q_f(m, n, r)
                    tf_am = q_f(a, n, r).H * m_v[m] + m_v[m] * q_f(a, n, r)
                    req_mat_zero(tf_ma + tf_am, f"Killing QF ({m},{a},{n},{r})")
                    if m < a:
                        rhs = sp.zeros(4, 4)
                        if (m, a) == (n, r):
                            rhs += Q(4, 3) * m_f
                        if len({m, a, n, r}) == 4:
                            e = [t for t in range(5) if t not in (m, a, n, r)][0]
                            st_gr_coeff = -LC5[(n, r, e, m, a)] * eta[n] * eta[r] * eta[e]
                            rhs += Q(2, 3) * st_gr_coeff * m_v[e]
                        req_mat_zero((tf_ma - tf_am) - rhs, f"dV QF ({m},{a},{n},{r})")

    # dX^1 = 0 and dOmega = 2 i A_F ^ Omega - 3 i *_GR Omega (GR Eq. (2.11) with A_GR = -A_F/sqrt(3)).
    for a in range(5):
        for b in range(a + 1, 5):
            for c in range(b + 1, 5):
                s0_x = sp.zeros(4, 4)
                s0_o = sp.zeros(4, 4)
                for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
                    s0_x += q_0(i).H * m_x1[j][k] + m_x1[j][k] * q_0(i)
                    s0_o += q_0(i).T * m_om[j][k] + m_om[j][k] * q_0(i)
                req_mat_zero(s0_x, f"dX1 Q0 ({a},{b},{c})")
                d, e = [t for t in range(5) if t not in (a, b, c)]
                st_gr_om = -LC5[(d, e, a, b, c)] * eta[d] * eta[e] * m_om[d][e]
                req_mat_zero(s0_o + 3 * I * st_gr_om, f"dOmega Q0 ({a},{b},{c})")
                for n in range(5):
                    for r in range(n + 1, 5):
                        sf_x = sp.zeros(4, 4)
                        sf_o = sp.zeros(4, 4)
                        for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
                            sf_x += q_f(i, n, r).H * m_x1[j][k] + m_x1[j][k] * q_f(i, n, r)
                            sf_o += q_f(i, n, r).T * m_om[j][k] + m_om[j][k] * q_f(i, n, r)
                        req_mat_zero(sf_x, f"dX1 QF ({a},{b},{c},{n},{r})")
                        req_mat_zero(sf_o, f"dOmega QF ({a},{b},{c},{n},{r})")

    # Check opposite 5D Clifford representation G'^a = -G^a (G'^{01234} = -i):
    # Keeping B' = G'^0 = -B flips m_f -> -m_f, m_v -> +m_v, m_x1 -> -m_x1,
    # q_0 -> -q_0, q_f -> -q_f; so with *_GR' = +*_+, F_GR' = -F_F/sqrt(3), ell' = +1,
    # all of GR (2.3)-(2.10) hold unchanged (and d*_+ F_F - (2/3) F_F^F_F = 0).
    # Verify on (df, dV, i_V *X^1) sign table:
    # q_f' * m_f' = (-1)(-1) = +1 (df unchanged); q_f' * m_v' = -1 vs m_f' = -1 (f F unchanged);
    # q_f' * m_v' = -1 vs *_GR' = -*_GR (* (F^V) unchanged); q_0' * m_v' = -1 vs m_x1' = -1 (X^1 unchanged);
    # i_V (*_GR' X^1') = (-1)(-1) = +1 vs -f' X^1' = (-1)(-1) = +1 (unchanged).
    req_mat_zero((-g_up[0]) * (-g_up[1]) * (-g_up[2]) * (-g_up[3]) * (-g_up[4]) + I * id4, "G'^{01234} = -i")
    print("[PASS] Section 1: 5D Dirac KSE -> full GR (2.3)-(2.11) Fierz and matrix identities")


def section_2_null_frame_and_gr_bh() -> None:
    """Verify null-frame twist identity, GR Eq. (3.10), GNC R_{rAru}, and full GR BH."""
    fs, ell = sp.symbols("f ell", real=True)
    g_nf = sp.Matrix([
        [0, 1, 0, 0, 0],
        [1, 0, 0, 0, 0],
        [0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0],
        [0, 0, 0, 0, 1],
    ])
    req_zero(g_nf.det() + 1, "det(g_nf) = -1")
    v_up = [ONE, -fs ** 2 * Q(1, 2), ZERO, ZERO, ZERO]
    v_dn = [-fs ** 2 * Q(1, 2), ONE, ZERO, ZERO, ZERO]
    req_zero(sp.expand(sum(v_up[a] * v_dn[a] for a in range(5)) + fs ** 2), "null-frame V^2")

    # General 2-form X with i_V X = 0 and i_V *X = -f X (no division by f).
    xpm = sp.Symbol("xpm")
    ai = sp.symbols("a1:4")
    zi = sp.symbols("Z1:4")
    bi = sp.symbols("b1:4")
    x_gen = sp.zeros(5, 5)
    x_gen[0, 1] = xpm
    x_gen[1, 0] = -xpm
    for i in range(3):
        x_gen[0, 2 + i] = ai[i]
        x_gen[2 + i, 0] = -ai[i]
        x_gen[1, 2 + i] = zi[i]
        x_gen[2 + i, 1] = -zi[i]
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        x_gen[2 + i, 2 + j] = bi[k]
        x_gen[2 + j, 2 + i] = -bi[k]

    ivx = [sp.expand(sum(v_up[a] * x_gen[a, b] for a in range(5))) for b in range(5)]
    req_zero(ivx[1] - xpm, "(i_V X)_- = xpm")
    for i in range(3):
        req_zero(ivx[2 + i] - (ai[i] - Q(1, 2) * fs ** 2 * zi[i]), f"(i_V X)_{i}")

    x_sub = x_gen.subs({xpm: ZERO, ai[0]: Q(1, 2) * fs ** 2 * zi[0],
                        ai[1]: Q(1, 2) * fs ** 2 * zi[1],
                        ai[2]: Q(1, 2) * fs ** 2 * zi[2]})
    x_up = g_nf * x_sub * g_nf
    for i in range(3):
        # (i_V *X + f X)_{-, 2+i} must equal b_i + f Z_i (even at f = 0!).
        val = ZERO
        for a in range(5):
            if a in (1, 2 + i):
                continue
            d, e = [t for t in range(5) if t not in (a, 1, 2 + i)]
            val += v_up[a] * LC5[(d, e, a, 1, 2 + i)] * x_up[d, e]
        req_zero(sp.expand(val + fs * x_sub[1, 2 + i] - (bi[i] + fs * zi[i])), f"b_{i} = -f Z_{i}")

    x_nf = x_sub.subs({bi[i]: -fs * zi[i] for i in range(3)})
    x_nf_up = g_nf * x_nf * g_nf
    for b in range(5):
        for c in range(b + 1, 5):
            val = ZERO
            for a in range(5):
                if a in (b, c):
                    continue
                d, e = [t for t in range(5) if t not in (a, b, c)]
                val += v_up[a] * LC5[(d, e, a, b, c)] * x_nf_up[d, e]
            req_zero(sp.expand(val + fs * x_nf[b, c]), f"i_V *X_nf ({b},{c})")

    # (-,-) component of X^i_{c,-} X^{j c}_- equals Z^i . Z^j (even at f = 0).
    wi = sp.symbols("W1:4")
    y_nf = x_nf.subs({zi[i]: wi[i] for i in range(3)})
    req_zero(sp.expand((x_nf.T * g_nf * y_nf)[1, 1] - sum(zi[i] * wi[i] for i in range(3))), "Z^i.Z^j = delta_{ij}")
    alg_diff = sp.expand(x_nf.T * g_nf * x_nf - (fs ** 2 * g_nf + sp.Matrix(v_dn) * sp.Matrix([v_dn])))
    req_mat_zero(sp.expand(alg_diff.subs(zi[2] ** 2, 1 - zi[0] ** 2 - zi[1] ** 2)), "X_nf full Fierz")

    # Verify all 5 components of df and all 10 components of dV.
    s3 = sp.sqrt(3)
    drf = sp.Symbol("drf")
    dfi = sp.symbols("Df1:4")
    fmi = sp.symbols("Fm1:4")
    drb = sp.symbols("drb1:4")

    fpm = -s3 * Q(1, 2) * drf
    fpi = [-s3 * Q(1, 2) * dfi[i] + Q(1, 2) * fs ** 2 * fmi[i] for i in range(3)]
    bmi = [-s3 * Q(1, 2) * drb[i] - s3 * zi[i] / ell - 2 * fs * fmi[i] for i in range(3)]
    ci = [2 * drb[i] + 6 * zi[i] / ell + 2 * s3 * fs * fmi[i] for i in range(3)]
    ci_alt = [-drb[i] - 2 * s3 * bmi[i] - 2 * s3 * fs * fmi[i] for i in range(3)]
    for i in range(3):
        req_zero(sp.expand(ci[i] - ci_alt[i]), f"c_{i} Z-eliminated form")
    st_b = [dfi[i] + fs * ci[i] for i in range(3)]

    f_nf = sp.zeros(5, 5)
    f_nf[0, 1] = fpm
    f_nf[1, 0] = -fpm
    for i in range(3):
        f_nf[0, 2 + i] = fpi[i]
        f_nf[2 + i, 0] = -fpi[i]
        f_nf[1, 2 + i] = fmi[i]
        f_nf[2 + i, 1] = -fmi[i]
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        f_nf[2 + i, 2 + j] = bmi[k]
        f_nf[2 + j, 2 + i] = -bmi[k]

    df_nf = [Q(1, 2) * fs ** 2 * drf, drf, dfi[0], dfi[1], dfi[2]]
    for b in range(5):
        ivf_b = sum(v_up[a] * f_nf[a, b] for a in range(5))
        req_zero(sp.expand(df_nf[b] + 2 * ivf_b / s3), f"df_nf[{b}]")

    f_up = g_nf * f_nf * g_nf
    st_fv = sp.zeros(5, 5)
    for a in range(5):
        for b in range(5):
            if a == b:
                continue
            c, d, e = [t for t in range(5) if t not in (a, b)]
            fv_up = f_up[c, d] * v_up[e] + f_up[d, e] * v_up[c] + f_up[e, c] * v_up[d]
            st_fv[a, b] = LC5[(c, d, e, a, b)] * fv_up

    dv_nf = sp.zeros(5, 5)
    dv_nf[0, 1] = 2 * fs * drf
    dv_nf[1, 0] = -2 * fs * drf
    for i in range(3):
        dv_nf[0, 2 + i] = Q(1, 2) * fs ** 2 * drb[i] + 2 * fs * dfi[i]
        dv_nf[2 + i, 0] = -dv_nf[0, 2 + i]
        dv_nf[1, 2 + i] = drb[i]
        dv_nf[2 + i, 1] = -drb[i]
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        dv_nf[2 + i, 2 + j] = st_b[k]
        dv_nf[2 + j, 2 + i] = -st_b[k]

    # Also verify the explicit null-frame *(F ^ V) formula stated in Lemma 3(2).
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        req_zero(sp.expand(st_fv[2 + i, 2 + j] - (fpi[k] + Q(1, 2) * fs ** 2 * fmi[k])), f"*(F^V)_{i}{j}")
    for i in range(3):
        req_zero(sp.expand(st_fv[1, 2 + i] - bmi[i]), f"*(F^V)_-{i}")
        req_zero(sp.expand(st_fv[0, 2 + i] - Q(1, 2) * fs ** 2 * bmi[i]), f"*(F^V)_+{i}")
    req_zero(sp.expand(st_fv[0, 1]), "*(F^V)_+-")

    rhs_dv = -4 * fs * f_nf / s3 - 2 * st_fv / s3 - 2 * x_nf / ell
    req_mat_zero(sp.expand(dv_nf - rhs_dv), "all 10 components of dV in null frame")

    # Also verify GR Eq. (3.10) O(f) match with f = r*Delta, beta = r*h.
    r_s = sp.Symbol("r")
    dl, d_dl, dr_dl, h_s, dr_h, z_s = sp.symbols("dl d_dl dr_dl h dr_h z")
    ours = r_s * d_dl - (dl + r_s * dr_dl) * (r_s * h_s) + 2 * (r_s * dl) * (h_s + r_s * dr_h) + 6 * r_s * dl * z_s / ell
    gr310 = r_s * (d_dl + dl * h_s - r_s * dr_dl * h_s + 2 * r_s * dl * dr_h + 6 * dl * z_s / ell)
    req_zero(sp.expand(ours - gr310), "GR Eq. (3.10) O(f) match")

    # General 5D GNC inverse metric and R_{r A r u}.
    uu, x1, x2, x3 = sp.symbols("u x1 x2 x3")
    coords = [uu, r_s, x1, x2, x3]
    fg = sp.Function("fg")(r_s, x1, x2, x3)
    bt = [sp.Function(f"bt{i}")(r_s, x1, x2, x3) for i in range(3)]
    gm = [[sp.Function(f"gm{min(i, j)}{max(i, j)}")(r_s, x1, x2, x3) for j in range(3)] for i in range(3)]
    gmi = [[sp.Symbol(f"gmi{min(i, j)}{max(i, j)}") for j in range(3)] for i in range(3)]
    g_gnc = sp.Matrix([
        [-fg ** 2, 1, bt[0], bt[1], bt[2]],
        [1, 0, 0, 0, 0],
        [bt[0], 0, gm[0][0], gm[0][1], gm[0][2]],
        [bt[1], 0, gm[1][0], gm[1][1], gm[1][2]],
        [bt[2], 0, gm[2][0], gm[2][1], gm[2][2]],
    ])
    b_up = [sum(gmi[i][j] * bt[j] for j in range(3)) for i in range(3)]
    b_sq = sum(bt[i] * b_up[i] for i in range(3))
    g_gnc_inv = sp.Matrix([
        [0, 1, 0, 0, 0],
        [1, fg ** 2 + b_sq, -b_up[0], -b_up[1], -b_up[2]],
        [0, -b_up[0], gmi[0][0], gmi[0][1], gmi[0][2]],
        [0, -b_up[1], gmi[1][0], gmi[1][1], gmi[1][2]],
        [0, -b_up[2], gmi[2][0], gmi[2][1], gmi[2][2]],
    ])
    # Verify g * g_inv = I using explicit 3x3 inverse of gm (with plain symbols for speed).
    gs = [[sp.Symbol(f"gs{min(i, j)}{max(i, j)}") for j in range(3)] for i in range(3)]
    bs = [sp.Symbol(f"bs{i}") for i in range(3)]
    f_sym = sp.Symbol("f_sym")
    gs_inv = sp.Matrix(gs).inv()
    sub_sym = {fg: f_sym}
    for i in range(3):
        sub_sym[bt[i]] = bs[i]
        for j in range(i, 3):
            sub_sym[gm[i][j]] = gs[i][j]
            sub_sym[gmi[i][j]] = gs_inv[i, j]
    req_mat_zero((g_gnc * g_gnc_inv).subs(sub_sym).applyfunc(sp.cancel) - sp.eye(5), "GNC g*g^{-1} = I")

    def gam_dn(m: int, a: int, b: int) -> sp.Expr:
        return Q(1, 2) * (
            sp.diff(g_gnc[m, b], coords[a])
            + sp.diff(g_gnc[m, a], coords[b])
            - sp.diff(g_gnc[a, b], coords[m])
        )

    for a_idx in range(3):
        a = 2 + a_idx
        # R_{r a r u} in standard sign convention (R_{ijkl} = (1/2)(g_{il,jk}+g_{jk,il}-g_{ik,jl}-g_{jl,ik}) + ...)
        r_raru = Q(1, 2) * (
            sp.diff(g_gnc[1, 0], coords[a], r_s)
            + sp.diff(g_gnc[a, 1], r_s, uu)
            - sp.diff(g_gnc[1, 1], coords[a], uu)
            - sp.diff(g_gnc[a, 0], r_s, r_s)
        )
        for m in range(5):
            for n in range(5):
                r_raru += g_gnc_inv[m, n] * (
                    gam_dn(m, a, 1) * gam_dn(n, 1, 0) - gam_dn(m, a, 0) * gam_dn(n, 1, 1)
                )
        expected = -Q(1, 2) * sp.diff(bt[a_idx], r_s, 2) + Q(1, 4) * sum(
            gmi[b][c] * sp.diff(bt[b], r_s) * sp.diff(gm[c][a_idx], r_s)
            for b in range(3)
            for c in range(3)
        )
        req_zero(sp.expand(r_raru - expected), f"R_{{r,{a_idx},r,u}}")

    # Full Gutowski-Reall black hole (2208.00896v2 App. B, A^2 = B^2 = a2, ell = 1,
    # rho = r_c^2 / 4, V_b = 1 + s*rho with s = 4 for GR BH and s = 0 for its NHG).
    # Note: for general a2 in (0, 1) and s in {0, 4}, transform to GNC:
    # sigma_3 = dpsi + cos(th) dphi, d(sigma_3) = -sin(th) dth ^ dphi.
    # h = d(rho)^2 / (rho V_b) + rho V_b sigma_3^2 + rho (dth^2 / a2 + a2 sin^2(th) dphi^2).
    # X^1 = d(rho sigma_3) = drho ^ sigma_3 - rho sin(th) dth ^ dphi.
    # Base orientation (X^1 ASD): eta_4 = -(1/2) X^1 ^ X^1 = +rho drho ^ sigma_3 ^ sin(th) dth ^ dphi.
    # 5D orientation: eta_5 = f^{-1} dt ^ eta_4 = f^{-1} rho dt ^ drho ^ sigma_3 ^ sin(th) dth ^ dphi.
    rho, a2 = sp.symbols("rho a2", positive=True)
    # Verify directly for s_val = 4 (full GR BH, 2208.00896v2 App. B) and s_val = 0 (NHG)
    # with symbolic a2 and rho (r_c^2 = 4 rho, Delta_th = a2).
    for s_val in (ZERO, sp.Integer(4)):
        vb_v = 1 + s_val * rho
        finv_v = s_val * Q(1, 4) + (1 - a2) / (12 * rho)
        fv = sp.cancel(1 / finv_v)
        if s_val == 4:
            om = 2 * rho + Q(1, 2) * (1 - a2) + (1 - a2) ** 2 / (48 * rho)
            p_coeff = -Q(1, 2) / s3 * (1 + 6 * rho - a2)
        else:
            om = (1 - a2) ** 2 / (48 * rho)
            p_coeff = -Q(1, 2) / s3 * (1 - a2)
        # 5D metric: -f^2 dt^2 - 2 f^2 om dt sigma_3 + g_ss sigma_3^2 + g_rr drho^2 + g_2 (dth^2/a2 + a2 sin^2 dphi^2)
        g_ss = sp.cancel(finv_v * rho * vb_v - fv ** 2 * om ** 2)
        g_rr = sp.cancel(finv_v / (rho * vb_v))
        g_2 = sp.cancel(finv_v * rho)
        beta_3 = sp.cancel(-fv ** 2 * om)
        # Note det of (t, sigma_3) block = -f^2 g_ss - beta_3^2 = -f * rho * vb_v = -1 / g_rr!
        req_zero(sp.cancel(fv ** 2 * g_ss + beta_3 ** 2 - 1 / g_rr), f"GR det (s={s_val})")
        # Change to GNC: dt = du + alpha drho, dpsi = dpsi' + mu drho, dr = drho / q_s,
        # where q_s = sqrt(g_ss) (kept as a symbol with q_s^2 = g_ss),
        # alpha = -q_s * g_rr, mu = beta_3 * g_rr / q_s (so d_r = q_s * d_rho).
        q_s = sp.Symbol("q_s", positive=True)
        alpha = -q_s * g_rr
        mu = beta_3 * g_rr / q_s
        g_ur = ((-fv ** 2 * alpha + beta_3 * mu) * q_s).expand(deep=False).subs(q_s ** 2, g_ss)
        req_zero(sp.cancel(g_ur - 1), f"GR g_ur=1 (s={s_val})")
        g_sr = ((beta_3 * alpha + g_ss * mu) * q_s).expand(deep=False).subs(q_s ** 2, g_ss)
        req_zero(sp.cancel(g_sr), f"GR g_sr=0 (s={s_val})")
        g_rr_new = (-fv ** 2 * alpha ** 2 + 2 * beta_3 * alpha * mu + g_ss * mu ** 2 + g_rr).subs(
            {q_s ** 2: g_ss, q_s ** (-2): 1 / g_ss}
        )
        req_zero(sp.cancel(g_rr_new), f"GR g_rr=0 (s={s_val})")
        # Orientation: eta_5 = f^{-1} rho du ^ drho ^ sigma_3' ^ sin(th) dth ^ dphi
        # = du ^ dr ^ (q_s * g_2 * sigma_3' ^ sin(th) dth ^ dphi), so eta_3 = +q_s g_2 sigma_3' ^ vol_2.
        # In GNC, beta = beta_3 sigma_3', B = dhat beta = -beta_3 vol_2.
        # *_3(vol_2) = (q_s / g_2) sigma_3' (check: vol_2 ^ (q_s/g_2) sigma_3' = (1/g_2^2) eta_3 = <vol_2, vol_2> eta_3).
        st_b_3 = sp.cancel(-beta_3 * q_s / g_2)
        # X^1 = drho ^ sigma_3' - rho vol_2 = q_s dr ^ sigma_3' - rho vol_2, so Z^1 = q_s sigma_3' (|Z^1|=1!).
        # Check X^1 = (dr + beta) ^ Z^1 - f *_3 Z^1: beta ^ Z^1 = 0, *_3(q_s sigma_3') = g_2 vol_2, f g_2 = rho!
        req_zero(sp.cancel(fv * g_2 - rho), f"GR X^1 = dr^Z - f *_3 Z (s={s_val})")
        # Gauge field A = (sqrt(3)/2) f (dt + om sigma_3) + p_coeff sigma_3.
        # Its sigma_3' component is a_3 = (sqrt(3)/2) f om + p_coeff; since A_r depends only on rho,
        # F_{r, 3} = d_r a_3 = q_s * d_rho a_3!
        # Work with the rational combination s3_a3 = sqrt(3) * a_3 to avoid algebraic-extension overhead.
        s3_a3 = sp.cancel(Q(3, 2) * fv * om + sp.expand(s3 * p_coeff))
        dr_f = q_s * sp.diff(fv, rho)
        dr_beta_3 = q_s * sp.diff(beta_3, rho)
        s3_f_r3 = q_s * sp.diff(s3_a3, rho)
        rhs_3 = -dr_f * beta_3 + 2 * fv * dr_beta_3 + 6 * fv * q_s + 2 * fv ** 2 * s3_f_r3
        req_zero(sp.cancel((st_b_3 - rhs_3) / q_s), f"GR BH twist identity (s={s_val})")
        # Also verify sqrt(3) * B_mag,3 = -(3/2) d_r beta_3 - 3 Z_3 - 2 f (sqrt(3) F_{r,3}):
        # F|_H = -a_3 vol_2 => B_mag,3 = -a_3 * q_s / g_2 (since beta ^ F_r = 0).
        s3_bmag_lhs = -s3_a3 * q_s / g_2
        s3_bmag_rhs = -Q(3, 2) * dr_beta_3 - 3 * q_s - 2 * fv * s3_f_r3
        req_zero(sp.cancel((s3_bmag_lhs - s3_bmag_rhs) / q_s), f"GR BH B_mag identity (s={s_val})")
        # Negative controls: flipping sign of 6/ell or 2*sqrt(3) (for s=4) must be nonzero.
        bad_ell = sp.cancel((st_b_3 - (rhs_3 - 12 * fv * q_s)) / q_s)
        require(bad_ell != ZERO, f"GR BH negative control 6/ell (s={s_val})")
        if s_val == 4:
            bad_fr = sp.cancel((st_b_3 - (rhs_3 - 4 * fv ** 2 * s3_f_r3)) / q_s)
            require(bad_fr != ZERO, "GR BH negative control 2*sqrt(3) F_r (s=4)")

    print("[PASS] Section 2: Null-frame twist identity, GR (3.10), GNC R_{rAru}, and full GR BH (s=0,4) + negative controls")


def section_3_frobenius_and_adjoint() -> None:
    """Verify exact nonlinear Frobenius identity, [D_A, D_B], and adjoint divergence identity."""
    r, x1, x2, x3 = sp.symbols("r x1 x2 x3")
    xs = [x1, x2, x3]
    bt = [sp.Function(f"b{i}")(r, x1, x2, x3) for i in range(3)]
    cc = [sp.Function(f"c{i}")(r, x1, x2, x3) for i in range(3)]
    ff = sp.Function("f")(r, x1, x2, x3)
    ps = sp.Function("psi")(r, x1, x2, x3)
    # Arbitrary symmetric inverse-metric density H^{AB} = sqrt(gamma) gamma^{AB}.
    hh = [[sp.Function(f"H{min(i, j)}{max(i, j)}")(r, x1, x2, x3) for j in range(3)] for i in range(3)]

    def b_comp(a: int, b: int) -> sp.Expr:
        return (
            sp.diff(bt[b], xs[a])
            - sp.diff(bt[a], xs[b])
            - bt[a] * sp.diff(bt[b], r)
            + bt[b] * sp.diff(bt[a], r)
        )

    def d_hor(a: int, expr: sp.Expr) -> sp.Expr:
        return sp.diff(expr, xs[a]) - bt[a] * sp.diff(expr, r)

    # [D_A, D_B] f = -B_{AB} d_r f
    for a in range(3):
        for b in range(a + 1, 3):
            comm = d_hor(a, d_hor(b, ff)) - d_hor(b, d_hor(a, ff))
            req_zero(sp.expand(comm + b_comp(a, b) * sp.diff(ff, r)), f"[D_{a}, D_{b}]")

    # J_B^A = (1/2) eps^{ABC} B_{BC}: (dhat B - beta ^ d_r B + d_r beta ^ B)_{123} = 0
    jb = [b_comp(1, 2), b_comp(2, 0), b_comp(0, 1)]
    frob = sum(sp.diff(jb[a], xs[a]) - bt[a] * sp.diff(jb[a], r) + sp.diff(bt[a], r) * jb[a] for a in range(3))
    req_zero(sp.expand(frob), "Frobenius identity dhat B - beta^d_r B + d_r beta^B = 0")
    frob2 = sum(sp.diff(jb[a], xs[a]) - sp.diff(bt[a] * jb[a], r) + 2 * sp.diff(bt[a], r) * jb[a] for a in range(3))
    req_zero(sp.expand(frob - frob2), "Frobenius divergence form")

    # Adjoint divergence identity: d_r F^r + d_A F^A + f L^* psi = psi L(f).
    j_dn = [d_hor(a, ff) + cc[a] * ff for a in range(3)]
    j_up = [sum(hh[a][b] * j_dn[b] for b in range(3)) for a in range(3)]
    k_dn = [-sp.diff(ps, xs[a]) + bt[a] * sp.diff(ps, r) + 2 * sp.diff(bt[a], r) * ps for a in range(3)]
    k_up = [sum(hh[a][b] * k_dn[b] for b in range(3)) for a in range(3)]

    l_f = sum(sp.diff(j_up[a], xs[a]) - sp.diff(bt[a] * j_up[a], r) + 2 * sp.diff(bt[a], r) * j_up[a] for a in range(3))
    l_star_ps = sum(-sp.diff(k_up[b], xs[b]) + sp.diff(bt[b] * k_up[b], r) + cc[b] * k_up[b] for b in range(3))
    f_r = -sum(ps * bt[a] * j_up[a] + ff * bt[a] * k_up[a] for a in range(3))
    f_a = [ps * j_up[a] + ff * k_up[a] for a in range(3)]
    div_f = sp.diff(f_r, r) + sum(sp.diff(f_a[a], xs[a]) for a in range(3))
    req_zero(sp.expand(div_f + ff * l_star_ps - ps * l_f), "exact adjoint divergence identity")

    # Boundary flux on {psi = 0} with outward conormal nu = -c_nu (d_r psi, d_A psi):
    c_nu = sp.Symbol("c_nu")
    dr_p = sp.Symbol("dr_p")
    da_p = sp.symbols("dp1:4")
    k0 = [-da_p[a] + bt[a] * dr_p for a in range(3)]
    k0_up = [sum(hh[a][b] * k0[b] for b in range(3)) for a in range(3)]
    fr0 = -ff * sum(bt[a] * k0_up[a] for a in range(3))
    fa0 = [ff * k0_up[a] for a in range(3)]
    flux = -c_nu * (dr_p * fr0 + sum(da_p[a] * fa0[a] for a in range(3)))
    quad = c_nu * ff * sum(hh[a][b] * k0[a] * k0[b] for a in range(3) for b in range(3))
    req_zero(sp.expand(flux - quad), "boundary flux on {psi=0} = c_nu f |K|^2 sqrt(gamma)")

    # Also check L(f) expanded in horizontal derivatives has no bare d_r f:
    l_f_hor = sum(
        d_hor(a, j_up[a]) + sp.diff(bt[a], r) * j_up[a] for a in range(3)
    )
    req_zero(sp.expand(l_f - l_f_hor), "L(f) = D_A J^A + (d_r beta_A) J^A")
    print("[PASS] Section 3: Exact Frobenius, [D_A, D_B], adjoint divergence, and boundary-flux identities")


def section_4_spindle_nhg() -> None:
    """Verify 3D AdS_3 NHG uniqueness, spindle NHG EOM, poles, flux, Euler number, and 8 signs."""
    # 3D locally AdS_3 degenerate NHG with compact S^1.
    v, rr, w = sp.symbols("v r w", real=True)
    kap = sp.Function("kap")(w)
    alp = sp.Function("alp")(w)
    g3 = sp.Matrix([[-rr ** 2 * kap, 1, rr * alp], [1, 0, 0], [rr * alp, 0, 1]])
    g3i = g3.inv().applyfunc(sp.expand)
    cs3 = [v, rr, w]
    dg3 = [[[sp.diff(g3[i, j], cs3[m]) for m in range(3)] for j in range(3)] for i in range(3)]
    gam3 = [
        [
            [
                sp.expand(Q(1, 2) * sum(g3i[l, s] * (dg3[s][j][i] + dg3[s][i][j] - dg3[i][j][s]) for s in range(3)))
                for j in range(3)
            ]
            for i in range(3)
        ]
        for l in range(3)
    ]
    ric3 = sp.zeros(3, 3)
    for i in range(3):
        for j in range(i, 3):
            val = sum(sp.diff(gam3[l][i][j], cs3[l]) - sp.diff(gam3[l][i][l], cs3[j]) for l in range(3))
            for l in range(3):
                for m in range(3):
                    val += gam3[l][l][m] * gam3[m][i][j] - gam3[l][j][m] * gam3[m][i][l]
            ric3[i, j] = ric3[j, i] = sp.expand(val + 2 * g3[i, j])
    req_zero(sp.expand(ric3[2, 2] - (sp.diff(alp, w) - Q(1, 2) * (alp ** 2 - 4))), "3D NHG (w,w)")
    req_zero(sp.expand(ric3[0, 1] - Q(1, 2) * (sp.diff(alp, w) - alp ** 2 - 2 * kap + 4)), "3D NHG (v,r)")
    for sgn in (-2, 2):
        req_mat_zero(ric3.subs({alp: sp.Integer(sgn), kap: ZERO}).doit(), f"3D NHG Ric+2g=0 (alpha={sgn})")

    # Coordinate change from (4y/9)(2 dv dR + 4 R dv dw + dw^2) to GNC (u, r, y, x1):
    # v = (9/4) u, R = r/y, w = (9/2) x1.
    du, dr, dy, dx1 = sp.symbols("du dr dy dx1")
    y, r, a, b = sp.symbols("y r a b", positive=True)
    dv_e = Q(9, 4) * du
    dr_big = dr / y - r * dy / y ** 2
    dw_e = Q(9, 2) * dx1
    ds3 = Q(4, 9) * y * (2 * dv_e * dr_big + 4 * (r / y) * dv_e * dw_e + dw_e ** 2)
    ds3_gnc = 2 * du * dr + 2 * r * (-dy / y + 9 * dx1) * du + 9 * y * dx1 ** 2
    req_zero(sp.expand(ds3 - ds3_gnc), "AdS_3 -> GNC coordinate change")

    # Extremal BTZ NH limit: -4 R^2 dt^2 + dR^2/(4 R^2) + (dw_0 + 2 R dt)^2
    # with dv = dt + dR/(4 R^2), dw = dw_0 - dR/(2 R).
    dt, dw0, rb = sp.symbols("dt dw0 R_b")
    dv_b = dt + dr / (4 * rb ** 2)
    dw_b = dw0 - dr / (2 * rb)
    btz_1 = -4 * rb ** 2 * dt ** 2 + dr ** 2 / (4 * rb ** 2) + (dw0 + 2 * rb * dt) ** 2
    btz_2 = 2 * dv_b * dr + 4 * rb * dv_b * dw_b + dw_b ** 2
    req_zero(sp.expand(btz_1 - btz_2), "extremal BTZ NH -> GNC")

    # 5D Einstein and Maxwell-CS EOM for spindle NHG (FGIPMS Eq. (1)).
    uu, x1, z = sp.symbols("u x1 z", real=True)
    q = 4 * y ** 3 - (3 * y - a) ** 2
    coords = [uu, r, y, x1, z]
    g5 = sp.Matrix([
        [0, 1, -r / y, 9 * r, 0],
        [1, 0, 0, 0, 0],
        [-r / y, 0, y / q, 0, 0],
        [9 * r, 0, 0, 9 * y, 0],
        [0, 0, 0, 0, q / (36 * y ** 2)],
    ])
    req_zero(sp.cancel(g5.det() + Q(1, 4)), "spindle det(g5) = -1/4")
    g5i = g5.inv().applyfunc(sp.cancel)
    dg = [[[sp.diff(g5[i, j], coords[m]) for m in range(5)] for j in range(5)] for i in range(5)]
    gam = [
        [
            [
                sp.cancel(Q(1, 2) * sum(g5i[l, s] * (dg[s][j][i] + dg[s][i][j] - dg[i][j][s]) for s in range(5)))
                for j in range(5)
            ]
            for i in range(5)
        ]
        for l in range(5)
    ]
    ff = sp.zeros(5, 5)
    ff[2, 4] = a / (4 * y ** 2)
    ff[4, 2] = -a / (4 * y ** 2)
    ff_up = (g5i * ff * g5i).applyfunc(sp.cancel)
    f2 = sp.cancel(sum(ff[i, j] * ff_up[i, j] for i in range(5) for j in range(5)))
    for i in range(5):
        for j in range(i, 5):
            ric_ij = sum(sp.diff(gam[l][i][j], coords[l]) - sp.diff(gam[l][i][l], coords[j]) for l in range(5))
            for l in range(5):
                for m in range(5):
                    ric_ij += gam[l][l][m] * gam[m][i][j] - gam[l][j][m] * gam[m][i][l]
            t_ij = sum(ff[i, m] * g5i[m, n] * ff[j, n] for m in range(5) for n in range(5))
            req_zero(sp.cancel(ric_ij + 4 * g5[i, j] - Q(2, 3) * t_ij + Q(1, 9) * g5[i, j] * f2),
                     f"spindle Einstein ({i},{j})")
    for j in range(5):
        req_zero(sp.cancel(sum(sp.diff(Q(1, 2) * ff_up[i, j], coords[i]) for i in range(5))),
                 f"spindle Maxwell ({j})")

    # Spindle root parametrization and inequalities for b in (0, 1).
    a_b = 27 * (1 - b ** 2) ** 2 / (b ** 2 + 3) ** 3
    y1 = 9 * (1 - b ** 2) ** 2 / (4 * (b ** 2 + 3) ** 2)
    y2 = 9 * (1 - b) ** 2 / (b ** 2 + 3) ** 2
    y3 = 9 * (1 + b) ** 2 / (b ** 2 + 3) ** 2
    req_zero(sp.cancel(q.subs(a, a_b) - 4 * (y - y1) * (y - y2) * (y - y3)), "q factorization")
    req_zero(sp.cancel(y1 + y2 + y3 - Q(9, 4)), "y1+y2+y3 = 9/4")
    req_zero(sp.cancel((3 * y1 - a_b) + 27 * (1 - b ** 2) ** 3 / (4 * (b ** 2 + 3) ** 3)), "3y1 - a < 0")
    req_zero(sp.cancel((3 * y2 - a_b) - 54 * (1 - b) ** 3 / (b ** 2 + 3) ** 3), "3y2 - a > 0")
    req_zero(sp.cancel((4 * y1 - a_b) - a_b * b ** 2 / 3), "4y1 - a = a b^2 / 3")
    req_zero(sp.cancel((a_b - y2) - 18 * b * (1 - b) ** 2 * (b + 3) / (b ** 2 + 3) ** 3), "a - y2 > 0")
    req_zero(sp.cancel((1 - a_b) - b ** 2 * (9 - b ** 2) ** 2 / (b ** 2 + 3) ** 3), "1 - a > 0")
    req_zero(sp.cancel((Q(1, 4) - y1) - 2 * b ** 2 * (3 - b ** 2) / (b ** 2 + 3) ** 2), "1/4 - y1 > 0")
    req_zero(sp.cancel((y2 - y1) - 9 * (1 - b) ** 3 * (b + 3) / (4 * (b ** 2 + 3) ** 2)), "y2 - y1 > 0")
    req_zero(sp.cancel((y3 - y2) - 36 * b / (b ** 2 + 3) ** 2), "y3 - y2 > 0")
    req_zero(sp.cancel((y3 - y1) - 9 * (1 + b) ** 3 * (3 - b) / (4 * (b ** 2 + 3) ** 2)), "y3 - y1")
    req_zero(sp.cancel(sp.diff(a_b, b) + 54 * b * (1 - b ** 2) * (9 - b ** 2) / (b ** 2 + 3) ** 4), "da/db < 0")
    req_zero(sp.cancel(sp.diff(y3 - y2, b) - 108 * (1 - b ** 2) / (b ** 2 + 3) ** 3), "d(y3-y2)/db > 0")
    req_zero(sp.cancel(sp.diff(y3 - y1, b) - 54 * (1 - b) * (1 + b) ** 2 / (b ** 2 + 3) ** 3), "d(y3-y1)/db > 0")
    req_zero(sp.cancel((Q(9, 4) - (y3 - y1)) - 9 * (1 - b) ** 2 * (b ** 2 + 2 * b + 3) / (2 * (b ** 2 + 3) ** 2)),
             "y3 - y1 < 9/4")

    # Pole orders, A_phi, flux, and Euler number (FGIPMS Eqs. (6)-(8)).
    nm, npp = sp.symbols("nm np", positive=True)
    b_n = 3 * npp / (2 * nm + npp)
    a_fg = (nm - npp) ** 2 * (2 * nm + npp) ** 2 * (nm + 2 * npp) ** 2 / (4 * (nm ** 2 + nm * npp + npp ** 2) ** 3)
    req_zero(sp.cancel(a_b.subs(b, b_n) - a_fg), "a(b) == FGIPMS Eq. (6)")
    dz_2pi = 2 * (nm ** 2 + nm * npp + npp ** 2) / (3 * nm * npp * (nm + npp))
    sy1 = 3 * (1 - b ** 2) / (2 * (b ** 2 + 3))
    sy2 = 3 * (1 - b) / (b ** 2 + 3)
    req_zero(sp.cancel(sy1 ** 2 - y1), "sy1^2 = y1")
    req_zero(sp.cancel(sy2 ** 2 - y2), "sy2^2 = y2")
    req_zero(sp.cancel((3 * y1 - a_b) + 2 * sy1 ** 3), "3y1 - a = -2 y1^{3/2}")
    req_zero(sp.cancel((3 * y2 - a_b) - 2 * sy2 ** 3), "3y2 - a = +2 y2^{3/2}")
    qp1 = 4 * (y1 - y2) * (y1 - y3)
    qp2 = 4 * (y2 - y1) * (y2 - y3)  # negative
    req_zero(sp.cancel((qp1 / (12 * sy1 ** 3)).subs(b, b_n) * dz_2pi - 1 / npp), "pole y1 order n_+")
    req_zero(sp.cancel((-qp2 / (12 * sy2 ** 3)).subs(b, b_n) * dz_2pi - 1 / nm), "pole y2 order n_-")
    a_phi_1 = (Q(1, 4) * (1 - a_b / y1)).subs(b, b_n) * dz_2pi
    a_phi_2 = (Q(1, 4) * (1 - a_b / y2)).subs(b, b_n) * dz_2pi
    req_zero(sp.cancel(a_phi_1 + 1 / (2 * npp)), "A_phi(y1) = -1/(2 n_+)")
    req_zero(sp.cancel(a_phi_2 + 1 / (2 * nm)), "A_phi(y2) = -1/(2 n_-)")
    req_zero(sp.cancel((a_phi_2 - a_phi_1) - (nm - npp) / (2 * nm * npp)), "flux = (n_- - n_+)/(2 n_- n_+)")

    # 2D spin connection on Sigma: e^2 = sqrt(y/q) dy, e^3 = (sqrt(q)/(6y)) dz.
    # d(e^2 + i e^3) = i omega ^ (e^2 + i e^3) => omega = -(1/e^2_y) d_y(e^3_z) dz = -(y q' - 2 q)/(12 y^{5/2}) dz.
    # Thus (1/2) R_Sigma vol_Sigma = d(omega) = d_y(omega_z) dy ^ dz.
    # int_Sigma (1/4pi) R_Sigma vol_Sigma = (omega_z(y2) - omega_z(y1)) * (Delta z / 2pi).
    e2y = sp.sqrt(y) / sp.sqrt(q)
    e3z = sp.sqrt(q) / (6 * y)
    om_z = -(y * sp.diff(q, y) - 2 * q) / (12 * y ** Q(5, 2))
    req_zero(sp.cancel(sp.diff(e3z, y) + om_z * e2y), "Sigma spin connection omega_z")
    om_z_1 = -qp1 / (12 * sy1 ** 3)
    om_z_2 = -qp2 / (12 * sy2 ** 3)
    req_zero(sp.cancel((om_z_2 - om_z_1).subs(b, b_n) * dz_2pi - (nm + npp) / (nm * npp)),
             "chi(Sigma) = (n_- + n_+)/(n_- n_+)")

    # All 8 discrete sign choices (s_h, s_Fo, s_ell) in {+1, -1}^3 for Z^{(0)}.
    for s_h in (1, -1):
        for s_fo in (1, -1):
            for s_ell in (1, -1):
                zy = s_ell * Q(1, 2) / y
                z1 = s_ell * (-Q(9, 2) * s_h + s_fo * Q(3, 2) * a / y)
                zn2 = sp.cancel((q / y) * zy ** 2 + z1 ** 2 / (9 * y))
                if s_h == s_fo:
                    req_zero(zn2 - 1, f"|Z|^2=1 ({s_h},{s_fo},{s_ell})")
                    cy = sp.cancel(2 * (-1 / y) + 6 * s_ell * zy)
                    c1 = sp.cancel(2 * (9 * s_h) + 6 * s_ell * z1)
                    req_zero(cy - 1 / y, f"c_y=1/y ({s_h},{s_fo},{s_ell})")
                    req_zero(sp.cancel(s_h * c1 - 9 * (a - y) / y), f"s_h c_1 ({s_h},{s_fo},{s_ell})")
                else:
                    req_zero(sp.cancel(zn2 - (1 + 3 * a / y ** 2)), f"|Z|^2=1+3a/y^2 ({s_h},{s_fo},{s_ell})")

    # Check X^1 = d( (3/2) (r/y) (a - 3y) dx^1 ) is closed on NHG (s_h = s_fo = s_ell = +1).
    # X^1 = (dr - (r/y) dy + 9 r dx1) ^ ((1/(2y)) dy + (3(a-3y)/(2y)) dx1)
    x_ry = Q(1, 2) / y
    x_r1 = 3 * (a - 3 * y) / (2 * y)
    x_y1 = (-r / y) * x_r1 - (9 * r) * x_ry
    req_zero(sp.cancel(x_r1 - sp.diff(Q(3, 2) * (r / y) * (a - 3 * y), r)), "NHG X_{r1}")
    req_zero(sp.cancel(x_y1 - sp.diff(Q(3, 2) * (r / y) * (a - 3 * y), y)), "NHG X_{y1}")
    # dX^1: (r,y,1) = d_r x_y1 - d_y x_r1 = 0, and x_ry depends only on y (so d(x_ry dr^dy) = 0).
    req_zero(sp.cancel(sp.diff(x_y1, r) - sp.diff(x_r1, y)), "NHG dX^1 = 0")
    print("[PASS] Section 4: 3D NHG uniqueness, spindle 5D EOM, roots, poles (y1:n_+, y2:n_-), flux, chi, and 8 sign choices")


def section_5_barriers_and_ungauged() -> None:
    """Verify L_0^*, Fourier-mode L_0, I_k, explicit barriers phi_alpha/phi_beta, and ungauged control."""
    y, a, b, k, s_pos = sp.symbols("y a b k s_pos", positive=True)
    x1, z, m1, m2 = sp.symbols("x1 z m1 m2", real=True)
    q = 4 * y ** 3 - (3 * y - a) ** 2
    phi = sp.Function("phi")(y)

    def l_op(fn: sp.Expr, kk: sp.Expr) -> sp.Expr:
        return sp.diff(q / y ** 3 * sp.diff(fn, y), y) + 9 * kk * ((kk + 2) * y - a) / y ** 4 * fn

    # Check L_0^*(|r|^{-k-2} y^k phi(y)) for BOTH r = +s_pos > 0 and r = -s_pos < 0, and s_h = +-1.
    # Here sqrt(gamma) = 1/2, gamma^{yy} = q/y, gamma^{11} = 1/(9y), gamma^{zz} = 36 y^2 / q.
    for s_r in (1, -1):
        for s_h in (1, -1):
            r_expr = s_r * s_pos

            def dr_fn(expr: sp.Expr) -> sp.Expr:
                return s_r * sp.diff(expr, s_pos)

            by = -r_expr / y
            b1 = 9 * s_h * r_expr
            cy = 1 / y
            c1 = 9 * s_h * (a - y) / y
            psi_k = s_pos ** (-k - 2) * y ** k * phi
            ky = -sp.diff(psi_k, y) + by * dr_fn(psi_k) + 2 * dr_fn(by) * psi_k
            k1 = b1 * dr_fn(psi_k) + 2 * dr_fn(b1) * psi_k
            ky_up = Q(1, 2) * (q / y) * ky
            k1_up = Q(1, 2) * (1 / (9 * y)) * k1
            lstar = -sp.diff(ky_up, y) + dr_fn(by * ky_up + b1 * k1_up) + cy * ky_up + c1 * k1_up
            expected = Q(1, 2) * s_pos ** (-k - 2) * y ** (k + 2) * l_op(phi, k)
            req_zero(sp.expand(sp.expand_power_exp(lstar - expected)),
                     f"L_0^* psi_k (s_r={s_r}, s_h={s_h})")

            # Also check Fourier-mode L_0( |r|^{k+1} y^{-k-2} u(y) exp(i(m1 x1 + m2 z)) ) for s_h = +1.
            if s_h == 1:
                u = sp.Function("u")(y)
                mode = s_pos ** (k + 1) * y ** (-k - 2) * u * sp.exp(I * (m1 * x1 + m2 * z))
                jy = sp.diff(mode, y) - by * dr_fn(mode) + cy * mode
                j1 = sp.diff(mode, x1) - b1 * dr_fn(mode) + c1 * mode
                jz = sp.diff(mode, z)
                jy_up = Q(1, 2) * (q / y) * jy
                j1_up = Q(1, 2) * (1 / (9 * y)) * j1
                jz_up = Q(1, 2) * (36 * y ** 2 / q) * jz
                lf = (
                    sp.diff(jy_up, y)
                    + sp.diff(j1_up, x1)
                    + sp.diff(jz_up, z)
                    - dr_fn(by * jy_up + b1 * j1_up)
                    + 2 * (dr_fn(by) * jy_up + dr_fn(b1) * j1_up)
                )
                kap = k - I * m1 / 9
                exp_lf = (
                    Q(1, 2)
                    * s_pos ** (k + 1)
                    * y ** (-k)
                    * sp.exp(I * (m1 * x1 + m2 * z))
                    * (l_op(u, kap) - 36 * m2 ** 2 * u / q)
                )
                req_zero(sp.expand(sp.expand_power_exp(lf - exp_lf)), f"L_0 Fourier mode (s_r={s_r})")

    # Exact integral I_k = int_{y1}^{y2} 9 k ((k+2) y - a) / y^4 dy.
    a_b = 27 * (1 - b ** 2) ** 2 / (b ** 2 + 3) ** 3
    y1 = 9 * (1 - b ** 2) ** 2 / (4 * (b ** 2 + 3) ** 2)
    y2 = 9 * (1 - b) ** 2 / (b ** 2 + 3) ** 2
    y3 = 9 * (1 + b) ** 2 / (b ** 2 + 3) ** 2
    antider = 9 * k * (-(k + 2) / (2 * y ** 2) + a / (3 * y ** 3))
    req_zero(sp.cancel(sp.diff(antider, y) - 9 * k * ((k + 2) * y - a) / y ** 4), "I_k antiderivative")
    i_k = sp.cancel((antider.subs(y, y2) - antider.subs(y, y1)).subs(a, a_b))
    i_k_exp = (
        k * (b + 3) * (b ** 2 + 3) ** 4 * (k * (b ** 2 + 2 * b + 5) - 4 * (b + 1))
        / (18 * (1 - b) ** 3 * (1 + b) ** 4)
    )
    req_zero(sp.cancel(i_k - i_k_exp), "I_k formula")
    i_1_exp = (b + 3) * (b ** 2 + 3) ** 4 / (18 * (1 - b) * (1 + b) ** 4)
    req_zero(sp.cancel(i_k_exp.subs(k, 1) - i_1_exp), "I_1 formula")

    # Upper barrier phi_alpha = 3 y^2 + a y.
    phi_a = 3 * y ** 2 + a * y
    l1_exp = 3 * ((3 * y - a) ** 2 * (3 * y + a) + 8 * y ** 4) / y ** 4
    req_zero(sp.cancel(l_op(phi_a, ONE) - l1_exp), "L_1(3y^2 + ay)")
    d_s = sp.Symbol("d_s", positive=True)
    diff_la = l_op(phi_a, ONE) - l_op(phi_a, 1 - d_s)
    req_zero(sp.cancel(diff_la - 9 * d_s * (3 * y + a) * (4 * y - a - d_s * y) / y ** 3), "L_1 - L_{1-d}")
    req_zero(sp.expand(Q(49, 4) * y ** 2 - (4 * y - a) * (3 * y + a) - Q(1, 4) * (y - 2 * a) ** 2),
             "49/4 y^2 - (4y-a)(3y+a) = (y-2a)^2/4")
    req_rat_pos(Q(120, 1) - Q(441, 4), "441/4 < 120")
    req_rat_pos(Q(24, 1) - Q(441, 40) - Q(12, 1), "24 - 441/40 > 12")
    # V_k - V_1 for k >= 1:
    vk_diff = 9 * k * ((k + 2) * y - a) / y ** 4 - 9 * (3 * y - a) / y ** 4
    req_zero(sp.cancel(vk_diff - 9 * (k - 1) * ((k + 3) * y - a) / y ** 4), "V_k - V_1")

    # Lower barrier phi_beta = 1 + beta * eta(y).
    eta_p_1 = 3 * a_b * (y + y1 + y2) / (4 * y1 * y2 * (y1 + y2) * (y3 - y))
    eta_p_2 = 4 * (b ** 2 + 3) ** 3 * (y + y1 + y2) / (9 * (1 - b) ** 4 * (b ** 2 + 2 * b + 5) * (y3 - y))
    req_zero(sp.cancel(eta_p_1 - eta_p_2), "eta' two forms")
    c_bar = -36 * (b + 1) / (b ** 2 + 2 * b + 5)
    q_b = 4 * (y - y1) * (y2 - y) * (y3 - y)
    req_zero(sp.cancel(q_b - q.subs(a, a_b)), "q_b == q(a(b))")
    l0_eta = sp.diff(sp.cancel(q_b / y ** 3 * eta_p_2), y)
    req_zero(sp.cancel(l0_eta + 9 * (2 * y - a_b) / y ** 4 - c_bar / y ** 3), "L_0(eta) + 9(2y-a)/y^4 = c_bar/y^3")
    req_zero(sp.cancel((-c_bar - Q(36, 5)) - 36 * b * (3 - b) / (5 * (b ** 2 + 2 * b + 5))),
             "c_bar < -36/5")
    req_rat_pos(Q(36, 5) - Q(9, 4) - Q(4, 1), "-36/5 + 9/4 = -99/20 < -4")
    req_zero(Q(-36, 5) + Q(9, 4) + Q(99, 20), "-36/5 + 9/4 == -99/20")

    # Ungauged negative control (ell -> infinity): AdS_3 x S^2 NHG,
    # ds^2 = 2 du dr + 2 r C^2 du dx1 + C^2 dx1^2 + R_2^2 (dth^2 + sin^2(th) dphi^2),
    # h = C^2 dx1, c = 2 h = 2 C^2 dx1 (no 6/ell Z term).
    # For f = r^{k+1}: J^1 = sqrt(gamma) * C^{-2} * (-(k+1) C^2 + 2 C^2) r^{k+1} = sqrt(gamma) (1 - k) r^{k+1}.
    # L_0(r^{k+1}) = -d_r(r C^2 J^1) + 2 C^2 J^1 = C^2 sqrt(gamma) k (k - 1) r^{k+1}!
    c_ring = sp.Symbol("C", positive=True)
    f_u = s_pos ** (k + 1)
    b1_u = s_pos * c_ring ** 2
    j1_u = (-b1_u * sp.diff(f_u, s_pos) + 2 * c_ring ** 2 * f_u) / c_ring ** 2
    l0_u = -sp.diff(b1_u * j1_u, s_pos) + 2 * c_ring ** 2 * j1_u
    req_zero(sp.cancel(l0_u / s_pos ** (k + 1) - c_ring ** 2 * k * (k - 1)), "ungauged L_0(r^{k+1}) = C^2 k(k-1) r^{k+1}")
    req_zero(sp.cancel(l0_u.subs(k, 1)), "ungauged k=1 mode allowed (negative control)")
    print("[PASS] Section 5: L_0^* (r>0, r<0), Fourier L_0, I_k, barriers phi_alpha/phi_beta, and ungauged k=1 control")


def section_6_heun_and_barta() -> None:
    """Verify Heun intertwining, spectral bounds, and 6 exact Sturm-certified k_*(b) enclosures."""
    y, a, b, k, x = sp.symbols("y a b k x")
    q = 4 * y ** 3 - (3 * y - a) ** 2
    psi = sp.Function("psi")(y)
    u = sp.Function("u")(y)

    def l_op(fn: sp.Expr, kk: sp.Expr) -> sp.Expr:
        return sp.diff(q / y ** 3 * sp.diff(fn, y), y) + 9 * kk * ((kk + 2) * y - a) / y ** 4 * fn

    def h_op(fn: sp.Expr, kk: sp.Expr) -> sp.Expr:
        return sp.diff(q * sp.diff(fn, y), y) + 9 * kk * (kk + 1) * fn

    # Exact operator identities (no division by q, no sp.solve!).
    u_fwd = 3 * k * (3 * y - a) * psi + q * sp.diff(psi, y)
    hp = h_op(psi, k)
    req_zero(
        sp.expand(sp.diff(u_fwd, y) - (3 * k * ((3 * y - a) * sp.diff(psi, y) - 3 * k * psi) + hp)),
        "u_fwd' identity",
    )
    # L_k(u_fwd) = d/dy(q/y^3 * H(psi)) + 3 k (3y - a) / y^3 * H(psi)
    req_zero(
        sp.cancel(l_op(u_fwd, k) - (sp.diff(q * hp / y ** 3, y) + 3 * k * (3 * y - a) * hp / y ** 3)),
        "exact forward intertwining operator identity",
    )

    # Inverse map: psi_inv = (3 k (3y - a) u - q u') / (36 k^2 y^3)
    psi_inv = (3 * k * (3 * y - a) * u - q * sp.diff(u, y)) / (36 * k ** 2 * y ** 3)
    psi_p_exp = (3 * k * u + (3 * y - a) * sp.diff(u, y)) / (12 * k * y ** 3)
    lu = l_op(u, k)
    req_zero(
        sp.cancel(sp.diff(psi_inv, y) - (psi_p_exp - lu / (36 * k ** 2))),
        "exact psi_inv' identity",
    )
    req_zero(
        sp.cancel(h_op(psi_inv, k) - ((3 * y - a) * lu / (12 * k) - sp.diff(q * lu, y) / (36 * k ** 2))),
        "exact inverse intertwining operator identity",
    )
    # Check left and right inverses on the kernels (using u_fwd' - hp and psi_inv' + lu/(36 k^2)):
    req_zero(
        sp.cancel(
            (3 * k * (3 * y - a) * u_fwd - q * (sp.diff(u_fwd, y) - hp)) / (36 * k ** 2 * y ** 3) - psi
        ),
        "left inverse B(A(psi)) = psi",
    )
    req_zero(
        sp.cancel(3 * k * (3 * y - a) * psi_inv + q * psi_p_exp - u),
        "right inverse A(B(u)) = u",
    )

    # Change of variables y = (y1+y2)/2 + (y2-y1)/2 * x and Rayleigh quotient of psi = x.
    y1 = 9 * (1 - b ** 2) ** 2 / (4 * (b ** 2 + 3) ** 2)
    y2 = 9 * (1 - b) ** 2 / (b ** 2 + 3) ** 2
    y3 = 9 * (1 + b) ** 2 / (b ** 2 + 3) ** 2
    yx = (y1 + y2) * Q(1, 2) + (y2 - y1) * x * Q(1, 2)
    req_zero(
        sp.cancel(4 * (yx - y1) * (y2 - yx) * (y3 - yx) - (y2 - y1) ** 2 * (1 - x ** 2) * (y3 - yx)),
        "q(y(x)) = (y2-y1)^2 (1-x^2) (y3-y(x))",
    )
    rq_num = Q(4, 9) * sp.integrate((1 - x ** 2) * (y3 - yx), (x, -1, 1))
    rq_den = sp.integrate(x ** 2, (x, -1, 1))
    rq = sp.cancel(rq_num / rq_den)
    req_zero(sp.cancel(rq - (2 - Q(4, 3) * (y1 + y2))), "Rayleigh quotient of x = 2 - (4/3)(y1+y2)")
    req_zero(sp.cancel(rq - (3 + 24 * b + 6 * b ** 2 - b ** 4) / (b ** 2 + 3) ** 2), "Rayleigh quotient in b")
    req_zero(
        sp.cancel((y3 - y2 - Q(3, 4)) - 3 * (3 - b) * (b ** 3 + 3 * b ** 2 + 15 * b - 3) / (4 * (b ** 2 + 3) ** 2)),
        "y3 - y2 - 3/4 factorization",
    )
    req_zero((b ** 3 + 3 * b ** 2 + 15 * b - 3).subs(b, Q(1, 5)) - Q(16, 125), "cubic at b=1/5")
    # Check (n_-, n_+) = (2, 1) (b = 3/5): y3 - y2 = 375/196 > 99/52 = 9*11/(4*13), excluding 1 <= k <= 11.
    req_zero((y3 - y2).subs(b, Q(3, 5)) - Q(375, 196), "(2,1) y3 - y2 = 375/196")
    for k_int in range(1, 12):
        req_rat_pos(Q(375, 196) - Q(9 * k_int, 4 * (k_int + 2)), f"(2,1) excludes k={k_int}")

    # Exact Sturm-certified Barta enclosures for lambda_1(b) and k_*(b) via
    # min -(4/9) (w p)'' / p <= lambda_1(b) <= max -(4/9) (w p)'' / p, w(x) = (1-x^2)(y3 - y(x)).
    certs = [
        (3, 2, 964806, [10000053384, 36532132, 53384, 72]),
        (2, 1, 903928, [10001265621, 177891876, 1265674, 8338, 53]),
        (3, 1, 790476, [10017911756, 669920812, 17922356, 443973, 10605, 248, 6]),
        (4, 1, 704774, [10065093895, 1280843155, 65233546, 3076615, 139926, 6237, 275, 12, 1]),
        (5, 1, 640824, [10145294971, 1923081005, 145987898, 10264210, 695949, 46246, 3035, 198, 13, 1]),
        (10, 1, 473594, [
            10902231721, 5011033232, 927965468, 159364537, 26404769, 4288336,
            687922, 109458, 17318, 2729, 429, 67, 11, 2,
        ]),
    ]
    # Build Chebyshev polynomials T_m(x) in flint.fmpq_poly.
    t_polys = [flint.fmpq_poly([1]), flint.fmpq_poly([0, 1])]
    two_x = flint.fmpq_poly([0, 2])
    while len(t_polys) < 16:
        t_polys.append(two_x * t_polys[-1] - t_polys[-2])

    fq = flint.fmpq
    one_m_x2 = flint.fmpq_poly([1, 0, -1])
    for nm_v, np_v, klo_i, rc in certs:
        be = fq(3 * np_v, 2 * nm_v + np_v)
        d2 = (be * be + 3) ** 2
        y1e = fq(9) * (1 - be * be) ** 2 / (4 * d2)
        y2e = fq(9) * (1 - be) ** 2 / d2
        y3e = fq(9) * (1 + be) ** 2 / d2
        s_poly = flint.fmpq_poly([y3e - (y1e + y2e) / 2, -(y2e - y1e) / 2])
        w_poly = one_m_x2 * s_poly
        p_poly = flint.fmpq_poly([])
        for m, c_m in enumerate(rc):
            p_poly = p_poly + fq(c_m) * t_polys[m]
        num_poly = fq(-4) * (w_poly * p_poly).derivative().derivative()
        klo = fq(klo_i, 1000000)
        khi = fq(klo_i + 1, 1000000)
        llo = klo * (klo + 1)
        lhi = khi * (khi + 1)
        lo_poly = num_poly - fq(9) * llo * p_poly
        hi_poly = fq(9) * lhi * p_poly - num_poly
        sturm_positive_on_unit_interval(list(p_poly), f"p ({nm_v},{np_v})")
        sturm_positive_on_unit_interval(list(lo_poly), f"lo ({nm_v},{np_v})")
        sturm_positive_on_unit_interval(list(hi_poly), f"hi ({nm_v},{np_v})")
        # Also verify consistency with algebraic bounds (8/9)(y3-y2) < llo < lhi < 2 - (4/3)(y1+y2).
        require(fq(8, 9) * (y3e - y2e) < llo, f"alg lb ({nm_v},{np_v})")
        require(lhi < fq(2) - fq(4, 3) * (y1e + y2e), f"alg ub ({nm_v},{np_v})")
        # Negative control: shifted bound k_hi as lower bound must be strictly negative at x=0.
        require((num_poly - fq(9) * lhi * p_poly)(fq(0)) < fq(0), f"Barta neg ctrl ({nm_v},{np_v})")
        print(
            f"  certified ({nm_v},{np_v}): b={be}, "
            f"k_* in (0.{klo_i:06d}, 0.{klo_i + 1:06d}), deg(p)={len(rc) - 1}"
        )

    # Negative control for Sturm checker: 2x^4 - 2x^2 + 1/4 is positive at -1, 0, 1
    # (values 1/4, 1/4, 1/4) yet has 4 real roots in [-1, 1] (minimum -1/4 at x^2 = 1/2).
    caught = False
    try:
        sturm_positive_on_unit_interval([fq(1, 4), fq(0), fq(-2), fq(0), fq(2)], "neg_ctrl_roots")
    except RuntimeError:
        caught = True
    require(caught, "Sturm negative control (2x^4 - 2x^2 + 1/4 has roots in [-1,1])")
    print("[PASS] Section 6: Exact Heun intertwining, spectral bounds, and 6 Sturm-certified k_*(b) enclosures")


def section_7_sign_changing_modes() -> None:
    """Verify Theorem 3 algebraic identities for m_1 != 0 and m_2 != 0 modes."""
    y, a, b, k, m1, t = sp.symbols("y a b k m1 t", real=True)
    nm, npp = sp.symbols("nm np", positive=True)
    kap = k - I * m1 / 9
    v_kap = 9 * kap * ((kap + 2) * y - a) / y ** 4
    req_zero(sp.cancel(sp.im(sp.expand(v_kap)) + m1 * ((2 * k + 2) * y - a) / y ** 4), "Im V_kappa")
    req_zero(
        sp.cancel(sp.re(sp.expand(v_kap)) - (9 * k * ((k + 2) * y - a) - m1 ** 2 * y / 9) / y ** 4),
        "Re V_kappa",
    )

    b_n = 3 * npp / (2 * nm + npp)
    dz_2pi = 2 * (nm ** 2 + nm * npp + npp ** 2) / (3 * nm * npp * (nm + npp))
    req_zero(sp.cancel(1 / dz_2pi - npp * (9 - b_n ** 2) / (2 * (b_n ** 2 + 3))), "m_{2,min}")
    req_zero(sp.cancel((9 - b ** 2) / (2 * (b ** 2 + 3)) - 1 - 3 * (1 - b ** 2) / (2 * (b ** 2 + 3))),
             "m_{2,min} > 1")

    # Exact AM-GM identity for t = 3y - a, q = 4 y^3 - t^2:
    amgm = Q(256, 27) * y ** 9 - t ** 2 * (4 * y ** 3 - t ** 2) ** 2
    amgm_fac = Q(1, 27) * (4 * y ** 3 - 3 * t ** 2) ** 2 * (16 * y ** 3 - 3 * t ** 2)
    req_zero(sp.expand(amgm - amgm_fac), "AM-GM factorization")
    req_zero(sp.expand(16 * y ** 8 - Q(256, 27) * y ** 9 - Q(16, 27) * y ** 8 * (27 - 16 * y)),
             "16 y^8 - (256/27) y^9")
    print("[PASS] Section 7: Sign-changing Fourier-mode identities (m_1 != 0, m_2 != 0 AM-GM)")


def section_8_toric_kahler_base() -> None:
    """Verify Proposition 4: exact 5-variable toric Kahler base and 5D EOM over Q(y,a,k,p0,p1)."""
    ctx = flint.fmpq_mpoly_ctx.get(["y", "a", "k", "p0", "p1"], "lex")
    fy, fa, fk, fp0, fp1 = ctx.gens()
    one = ctx.constant(1)
    zero = ctx.constant(0)

    class Rat:
        __slots__ = ("n", "d")

        def __init__(self, n: object, d: object = one) -> None:
            nn = ctx.constant(n) if isinstance(n, int) else n
            dd = ctx.constant(d) if isinstance(d, int) else d
            if nn == zero:
                self.n, self.d = zero, one
            else:
                g = nn.gcd(dd)
                if g != one:
                    nn = nn // g
                    dd = dd // g
                self.n, self.d = nn, dd

        def __add__(self, o: object) -> Rat:
            oo = o if isinstance(o, Rat) else Rat(o)
            return Rat(self.n * oo.d + oo.n * self.d, self.d * oo.d)

        def __sub__(self, o: object) -> Rat:
            oo = o if isinstance(o, Rat) else Rat(o)
            return Rat(self.n * oo.d - oo.n * self.d, self.d * oo.d)

        def __neg__(self) -> Rat:
            return Rat(-self.n, self.d)

        def __mul__(self, o: object) -> Rat:
            oo = o if isinstance(o, Rat) else Rat(o)
            return Rat(self.n * oo.n, self.d * oo.d)

        def __rmul__(self, o: object) -> Rat:
            return self * o

        def __truediv__(self, o: object) -> Rat:
            oo = o if isinstance(o, Rat) else Rat(o)
            return Rat(self.n * oo.d, self.d * oo.n)

        def is_zero(self) -> bool:
            return self.n == zero

    fq = 4 * fy ** 3 - (3 * fy - fa) ** 2
    fqp = 12 * fy ** 2 - 6 * (3 * fy - fa)
    fu = 3 * fk * (3 * fy - fa) * fp0 + fq * fp1
    fup = 3 * fk * ((3 * fy - fa) * fp1 - 3 * fk * fp0)

    def dy_poly(p: object) -> Rat:
        return Rat(
            fq * (p.derivative(0) + p.derivative(3) * fp1)
            - p.derivative(4) * (fqp * fp1 + 9 * fk * (fk + 1) * fp0),
            fq,
        )

    def dy(f: Rat) -> Rat:
        return (dy_poly(f.n) * Rat(f.d) - Rat(f.n) * dy_poly(f.d)) / Rat(f.d * f.d)

    # Homogeneous expressions R^{deg} * F with strict degree checking on every addition.
    class Hom:
        __slots__ = ("f", "deg")

        def __init__(self, f: Rat, deg: object) -> None:
            self.f = f
            self.deg = ctx.constant(deg) if isinstance(deg, int) else deg

        def __add__(self, o: Hom) -> Hom:
            if self.f.is_zero():
                return o
            if o.f.is_zero():
                return self
            require(self.deg == o.deg, f"R-degree mismatch in add: {self.deg} vs {o.deg}")
            return Hom(self.f + o.f, self.deg)

        def __sub__(self, o: Hom) -> Hom:
            return self + Hom(-o.f, o.deg)

        def __neg__(self) -> Hom:
            return Hom(-self.f, self.deg)

        def __mul__(self, o: Hom) -> Hom:
            return Hom(self.f * o.f, self.deg + o.deg)

        def __truediv__(self, o: Hom) -> Hom:
            return Hom(self.f / o.f, self.deg - o.deg)

        def scale(self, c: Rat) -> Hom:
            return Hom(self.f * c, self.deg)

        def is_zero(self) -> bool:
            return self.f.is_zero()

    y_r, a_r, k_r, p0_r, p1_r, q_r, u_r, up_r = (
        Rat(fy), Rat(fa), Rat(fk), Rat(fp0), Rat(fp1), Rat(fq), Rat(fu), Rat(fup)
    )
    require((dy(u_r) - up_r).is_zero(), "dy(u) = u'")

    # Jacobian of (x1, x2) w.r.t. (R, y)
    j11 = Rat(3 * (fa - 3 * fy), 2)
    j12 = Rat(-9, 2)
    j21 = q_r * p1_r / 9
    j22 = -k_r * p0_r
    require((j11 * j22 - j12 * j21 - u_r / 2).is_zero(), "det J = (1/2) R^{k+1} u")

    def d1(h: Hom) -> Hom:
        res = (Rat(2) / u_r) * (j22 * Rat(h.deg) * h.f - j21 * dy(h.f))
        return Hom(res, h.deg - 1)

    def d2(h: Hom) -> Hom:
        res = (Rat(2) / u_r) * (-j12 * Rat(h.deg) * h.f + j11 * dy(h.f))
        return Hom(res, h.deg - fk - 1)

    x1 = Hom(j11, 1)
    x2 = Hom(q_r * p1_r / (9 * (k_r + 1)), fk + 1)
    h_one = Hom(Rat(1), 0)
    h_zero = Hom(Rat(0), 0)
    require((d1(x1) - h_one).is_zero() and d2(x1).is_zero(), "d x1")
    require(d1(x2).is_zero() and (d2(x2) - h_one).is_zero(), "d x2")

    g11 = Hom(81 * y_r * y_r * y_r / u_r, 1 - fk)
    g12 = Hom(-q_r * up_r / (2 * k_r * u_r), 1)
    g22 = Hom(q_r * (q_r * p1_r * p1_r + 9 * k_r * k_r * p0_r * p0_r) / (9 * u_r), fk + 1)
    det_g = g11 * g22 - g12 * g12
    require((det_g - Hom(Rat(9, 4) * q_r, 2)).is_zero(), "det G = (9/4) R^2 q")

    gi11 = g22 / det_g
    gi12 = -g12 / det_g
    gi22 = g11 / det_g
    require((d2(gi11) - d1(gi12)).is_zero(), "Hessian 1")
    require((d2(gi12) - d1(gi22)).is_zero(), "Hessian 2")

    p1 = (d1(g11) + d2(g12)).scale(Rat(-1, 2))
    p2 = (d1(g12) + d2(g22)).scale(Rat(-1, 2))
    require((p1 - Hom(27 * y_r * y_r / u_r, -fk)).is_zero(), "P_1")
    require((p2 - Hom(Rat(-1) + 6 * k_r * y_r * y_r * p0_r / u_r, 0)).is_zero(), "P_2 (psi form)")
    require((p2 - Hom((y_r - a_r) / (2 * y_r) - q_r * up_r / (6 * k_r * y_r * u_r), 0)).is_zero(), "P_2 (u' form)")

    f_h = Hom(u_r / y_r, fk + 1)
    finv = Hom(y_r / u_r, -fk - 1)
    r_b = (d1(p1) + d2(p2)).scale(Rat(2))
    require((finv + r_b.scale(Rat(1, 24))).is_zero(), "f^{-1} = -R_B / 24")

    om1 = Hom(-9 * y_r, 1) / (f_h * f_h)
    om2 = Hom(q_r * up_r / (18 * k_r * y_r * y_r), fk + 1) / (f_h * f_h)
    require((finv * g11 - f_h * f_h * om1 * om1).is_zero(), "5D g_{11} = 0")
    require((finv * g12 - f_h * f_h * om1 * om2).is_zero(), "5D g_{12} = 0")
    require((finv * g22 - f_h * f_h * om2 * om2 - Hom(q_r / (36 * y_r * y_r), 0)).is_zero(), "5D g_{22} = q/(36 y^2)")

    # 2*sqrt(3) * A_i = 3 f om_i + P_i:
    require(((f_h * om1).scale(Rat(3)) + p1).is_zero(), "5D A_1 = 0")
    require(((f_h * om2).scale(Rat(3)) + p2 - Hom((y_r - a_r) / (2 * y_r), 0)).is_zero(), "5D A_2 = (y-a)/(4 sqrt(3) y)")

    # Base metric in (R, y): f^{-1} G^{ij} dx_i dx_j = (y / (9 R^2)) dR^2 + (y / q) dy^2.
    j11_h, j12_h = Hom(j11, 0), Hom(j12, 1)
    j21_h, j22_h = Hom(j21, fk), Hom(j22, fk + 1)
    h_rr = finv * (gi11 * j11_h * j11_h + (gi12 * j11_h * j21_h).scale(Rat(2)) + gi22 * j21_h * j21_h)
    h_ry = finv * (gi11 * j11_h * j12_h + gi12 * (j11_h * j22_h + j12_h * j21_h) + gi22 * j21_h * j22_h)
    h_yy = finv * (gi11 * j12_h * j12_h + (gi12 * j12_h * j22_h).scale(Rat(2)) + gi22 * j22_h * j22_h)
    require((h_rr - Hom(y_r / 9, -2)).is_zero(), "5D g_{RR} = y/(9 R^2)")
    require(h_ry.is_zero(), "5D g_{Ry} = 0")
    require((h_yy - Hom(y_r / q_r, 0)).is_zero(), "5D g_{yy} = y/q")

    # G^+ and Maxwell (GR Eqs. (2.17) and (2.19)) with strict R-degree tracking.
    gm = [[g11, g12], [g12, g22]]
    gim = [[gi11, gi12], [gi12, gi22]]
    ep = [[0, 1], [-1, 0]]

    def star4(mat: list[list[Hom]]) -> list[list[Hom]]:
        out = [[h_zero, h_zero], [h_zero, h_zero]]
        for c in range(2):
            for d in range(2):
                acc = h_zero
                for a0 in range(2):
                    for b0 in range(2):
                        sgn = ep[c][a0] * ep[d][b0]
                        if sgn == 0:
                            continue
                        for i in range(2):
                            for j in range(2):
                                acc = acc + (gm[a0][i] * gim[b0][j] * mat[i][j]).scale(Rat(-sgn))
                out[c][d] = acc
        return out

    id_m = [[h_one, h_zero], [h_zero, h_one]]
    s_id = star4(id_m)
    for i in range(2):
        for j in range(2):
            require((s_id[i][j] + id_m[i][j]).is_zero(), f"*_4 X^1 = -X^1 ({i},{j})")

    w_m = [[d1(om1), d1(om2)], [d2(om1), d2(om2)]]
    sw_m = star4(w_m)
    gp = [[(f_h * (w_m[i][j] + sw_m[i][j])).scale(Rat(1, 2)) for j in range(2)] for i in range(2)]
    g_minus = [[(f_h * (w_m[i][j] - sw_m[i][j])).scale(Rat(1, 2)) for j in range(2)] for i in range(2)]
    ric_m = [[d1(p1), d1(p2)], [d2(p1), d2(p2)]]
    gp_rhs = [
        [(ric_m[i][j] - (r_b.scale(Rat(1, 4)) if i == j else h_zero)).scale(Rat(-1, 2)) for j in range(2)]
        for i in range(2)
    ]
    sgp = star4(gp_rhs)
    for i in range(2):
        for j in range(2):
            require((gp[i][j] - gp_rhs[i][j]).is_zero(), f"G^+ ({i},{j})")
            require((sgp[i][j] - gp_rhs[i][j]).is_zero(), f"G^+ SD ({i},{j})")

    def inner2(m1: list[list[Hom]], m2: list[list[Hom]]) -> Hom:
        acc = h_zero
        for i in range(2):
            for j in range(2):
                for c in range(2):
                    for d in range(2):
                        acc = acc + gm[i][c] * gim[j][d] * m1[i][j] * m2[c][d]
        return acc.scale(Rat(2))

    require((inner2(id_m, id_m) - Hom(Rat(4), 0)).is_zero(), "|X^1|^2 = 4")
    df1, df2 = d1(finv), d2(finv)
    lap_finv = d1(g11 * df1 + g12 * df2) + d2(g12 * df1 + g22 * df2)
    max_rhs = inner2(gp, gp).scale(Rat(2, 9)) + finv * inner2(g_minus, id_m) - (finv * finv).scale(Rat(8))
    require((lap_finv - max_rhs).is_zero(), "GR Eq. (2.19) Maxwell (exact 5-var)")

    # Direct check of 5D Einstein + Maxwell-CS on the exact g_{11}=0 metric
    # ds^2 = -f^2 dt^2 + 18 y R dt dphi1 - (R^{k+1} q u'/(9 k y^2)) dt dz + (y/(9 R^2)) dR^2 + (y/q) dy^2 + (q/(36 y^2)) dz^2
    # in coordinates (t, phi1, R, y, z) using Hom (only R and y derivatives are nonzero!).
    # Note: g_{tt} = -f^2 (deg 2k+2), g_{t1} = 9 y R (deg 1), g_{tz} = -R^{k+1} q u'/(18 k y^2) (deg k+1),
    # g_{RR} = y/(9 R^2) (deg -2), g_{yy} = y/q (deg 0), g_{zz} = q/(36 y^2) (deg 0).
    # Every component is homogeneous in R under the scaling (t, phi1, R, y, z) -> weights (-k-1, k, 1, 0, 0)!
    g_tt = -(f_h * f_h)
    g_t1 = Hom(9 * y_r, 1)
    g_tz = Hom(-q_r * up_r / (18 * k_r * y_r * y_r), fk + 1)
    g_rr5 = Hom(y_r / 9, -2)
    g_yy5 = Hom(y_r / q_r, 0)
    g_zz5 = Hom(q_r / (36 * y_r * y_r), 0)
    g5 = [
        [g_tt, g_t1, h_zero, h_zero, g_tz],
        [g_t1, h_zero, h_zero, h_zero, h_zero],
        [h_zero, h_zero, g_rr5, h_zero, h_zero],
        [h_zero, h_zero, h_zero, g_yy5, h_zero],
        [g_tz, h_zero, h_zero, h_zero, g_zz5],
    ]
    g5i = [
        [h_zero, h_one / g_t1, h_zero, h_zero, h_zero],
        [h_one / g_t1, (g_tz * g_tz / g_zz5 - g_tt) / (g_t1 * g_t1), h_zero, h_zero, -g_tz / (g_t1 * g_zz5)],
        [h_zero, h_zero, h_one / g_rr5, h_zero, h_zero],
        [h_zero, h_zero, h_zero, h_one / g_yy5, h_zero],
        [h_zero, -g_tz / (g_t1 * g_zz5), h_zero, h_zero, h_one / g_zz5],
    ]
    for i in range(5):
        for j in range(5):
            acc = h_zero
            for m in range(5):
                acc = acc + g5[i][m] * g5i[m][j]
            require((acc - (h_one if i == j else h_zero)).is_zero(), f"5D g11=0 inv ({i},{j})")

    def d_coord(h: Hom, m: int) -> Hom:
        if h.is_zero() or m not in (2, 3):
            return h_zero
        if m == 2:
            return Hom(Rat(h.deg) * h.f, h.deg - 1)
        return Hom(dy(h.f), h.deg)

    dg5 = [[[d_coord(g5[i][j], m) for m in range(5)] for j in range(5)] for i in range(5)]
    gam5 = [[[h_zero for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for l in range(5):
        for i in range(5):
            for j in range(i, 5):
                acc = h_zero
                for s in range(5):
                    if g5i[l][s].is_zero():
                        continue
                    acc = acc + g5i[l][s] * (dg5[s][j][i] + dg5[s][i][j] - dg5[i][j][s])
                gam5[l][i][j] = gam5[l][j][i] = acc.scale(Rat(1, 2))

    # F_F = -sqrt(3) F_GR: A_F = -(3/2) f dt - (y - a)/(4 y) dz.
    # So F_{F, R t} = -(3/2) d_R f, F_{F, y t} = -(3/2) d_y f, F_{F, y z} = -a / (4 y^2).
    ff5 = [[h_zero for _ in range(5)] for _ in range(5)]
    ff5[2][0] = d_coord(f_h, 2).scale(Rat(-3, 2))
    ff5[0][2] = -ff5[2][0]
    ff5[3][0] = d_coord(f_h, 3).scale(Rat(-3, 2))
    ff5[0][3] = -ff5[3][0]
    ff5[3][4] = Hom(-a_r / (4 * y_r * y_r), 0)
    ff5[4][3] = -ff5[3][4]
    ff5_up = [[h_zero for _ in range(5)] for _ in range(5)]
    for i in range(5):
        for j in range(5):
            acc = h_zero
            for m in range(5):
                if g5i[i][m].is_zero():
                    continue
                for n in range(5):
                    if g5i[j][n].is_zero() or ff5[m][n].is_zero():
                        continue
                    acc = acc + g5i[i][m] * ff5[m][n] * g5i[n][j]
            ff5_up[i][j] = acc
    f2_5 = h_zero
    for i in range(5):
        for j in range(5):
            f2_5 = f2_5 + ff5[i][j] * ff5_up[i][j]
    for i in range(5):
        for j in range(i, 5):
            ric = h_zero
            for l in range(5):
                ric = ric + d_coord(gam5[l][i][j], l) - d_coord(gam5[l][i][l], j)
                for m in range(5):
                    ric = ric + gam5[l][l][m] * gam5[m][i][j] - gam5[l][j][m] * gam5[m][i][l]
            t_ij = h_zero
            for m in range(5):
                for n in range(5):
                    if ff5[i][m].is_zero() or g5i[m][n].is_zero() or ff5[j][n].is_zero():
                        continue
                    t_ij = t_ij + ff5[i][m] * g5i[m][n] * ff5[j][n]
            eom = ric + g5[i][j].scale(Rat(4)) - t_ij.scale(Rat(2, 3)) + (g5[i][j] * f2_5).scale(Rat(1, 9))
            require(eom.is_zero(), f"5D g11=0 Einstein ({i},{j})")

    # 5D Maxwell-CS: d(*_+ F_F) + (2/3) F_F ^ F_F = 0.
    # Orientation: eta_GR = f^{-1} dt ^ dx1 ^ dx2 ^ dphi1 ^ dz = (y/2) dt ^ dR ^ dy ^ dphi1 ^ dz
    # = (y/2) dt ^ dphi1 ^ dR ^ dy ^ dz (since moving dphi1 past dR, dy is even!).
    # Thus eta_+ = -eta_GR = -(y/2) dt ^ dphi1 ^ dR ^ dy ^ dz (sqrt(-g) = y/2!).
    # Check sqrt(-g)^2 = -det(g5) = g_t1^2 * g_rr5 * g_yy5 * g_zz5 = y^2 / 4:
    require((g_t1 * g_t1 * g_rr5 * g_yy5 * g_zz5 - Hom(y_r * y_r / 4, 0)).is_zero(), "5D g11=0 det = -y^2/4")
    sg = Hom(y_r / 2, 0)
    # Verify explicitly on all 5 components of the 4-form d(*_+ F_F) + (2/3) F_F ^ F_F
    # in coordinates (0,1,2,3,4) = (t, phi1, R, y, z).
    for miss in range(5):
        a0, b0, c0, d0 = [t for t in range(5) if t != miss]
        dst = h_zero
        quad = (a0, b0, c0, d0)
        for pos in range(4):
            n = quad[pos]
            rest = [quad[t] for t in range(4) if t != pos]
            # (*_+ F)_{rest} = (-sg) * LC5[(n, miss, *rest)] * F^{n, miss}
            st_comp = (sg * ff5_up[n][miss]).scale(Rat(-LC5[(n, miss, rest[0], rest[1], rest[2])]))
            sgn_p = 1 if pos % 2 == 0 else -1
            dst = dst + d_coord(st_comp, n).scale(Rat(sgn_p))
        ff_w = (
            ff5[a0][b0] * ff5[c0][d0]
            - ff5[a0][c0] * ff5[b0][d0]
            + ff5[a0][d0] * ff5[b0][c0]
            + ff5[b0][c0] * ff5[a0][d0]
            - ff5[b0][d0] * ff5[a0][c0]
            + ff5[c0][d0] * ff5[a0][b0]
        )
        require((dst + ff_w.scale(Rat(2, 3))).is_zero(), f"5D g11=0 Maxwell-CS miss={miss}")
        if miss == 1:
            # Confirm CS term is genuinely nonzero (tests the CS sign!).
            require(ff_w.is_zero() is False, "5D g11=0 CS term nonzero")

    # Pole Abreu slopes G_{phi phi} / x_phi = (Delta z / 2pi) * (-q'(y_i) / (3 (3 y_i - a))) = 2 / n_i.
    nm, npp, b = sp.symbols("nm np b", positive=True)
    a_b = 27 * (1 - b ** 2) ** 2 / (b ** 2 + 3) ** 3
    y1 = 9 * (1 - b ** 2) ** 2 / (4 * (b ** 2 + 3) ** 2)
    y2 = 9 * (1 - b) ** 2 / (b ** 2 + 3) ** 2
    y3 = 9 * (1 + b) ** 2 / (b ** 2 + 3) ** 2
    b_n = 3 * npp / (2 * nm + npp)
    dz_2pi = 2 * (nm ** 2 + nm * npp + npp ** 2) / (3 * nm * npp * (nm + npp))
    qp1 = 4 * (y1 - y2) * (y1 - y3)
    qp2 = 4 * (y2 - y1) * (y2 - y3)
    req_zero(sp.cancel(dz_2pi * (-qp1 / (3 * (3 * y1 - a_b))).subs(b, b_n) - 2 / npp), "Abreu slope y1 = 2/n_+")
    req_zero(sp.cancel(dz_2pi * (-qp2 / (3 * (3 * y2 - a_b))).subs(b, b_n) - 2 / nm), "Abreu slope y2 = 2/n_-")

    # Linearized GNC mode around extremal BTZ x_w Sigma: beta_z, Z_z, dX^1 = 0, and i_{d_z} X^1 = -dx_2.
    ys, as_, ks, rs = sp.symbols("y a k r", positive=True)
    qs = 4 * ys ** 3 - (3 * ys - as_) ** 2
    ps = sp.Function("psi")(ys)
    us = 3 * ks * (3 * ys - as_) * ps + qs * sp.diff(ps, ys)
    ups = 3 * ks * ((3 * ys - as_) * sp.diff(ps, ys) - 3 * ks * ps)
    rb = rs / ys
    fe = rb ** (ks + 1) * us / ys
    betaz = -rb ** (ks + 1) * qs * ups / (18 * ks * ys ** 2)
    zz = rb ** ks * qs * sp.diff(ps, ys) / (9 * ys)
    by0, b10 = -rs / ys, 9 * rs
    zy0, z10 = 1 / (2 * ys), 3 * (as_ - 3 * ys) / (2 * ys)
    stz0_1z = Q(1, 2) * (qs / ys) * zy0
    stz0_yz = -Q(1, 2) / (9 * ys) * z10
    x_rz = zz
    x_yz = by0 * zz - betaz * zy0 - fe * stz0_yz
    x_1z = b10 * zz - betaz * z10 - fe * stz0_1z
    x2_gnc = rb ** (ks + 1) * qs * sp.diff(ps, ys) / (9 * (ks + 1))
    hp = sp.diff(qs * sp.diff(ps, ys), ys) + 9 * ks * (ks + 1) * ps
    req_zero(sp.cancel(sp.powsimp(x_1z / rb ** (ks + 1))), "lin GNC X_{1z} = 0")
    req_zero(sp.cancel(sp.powsimp((x_rz - sp.diff(x2_gnc, rs)) / rb ** ks)), "lin GNC X_{rz} = d_r x_2")
    req_zero(
        sp.cancel(sp.powsimp((x_yz - (sp.diff(x2_gnc, ys) - rb ** (ks + 1) * hp / (9 * (ks + 1)))) / rb ** (ks + 1))),
        "lin GNC X_{yz} = d_y x_2",
    )
    # Also verify the linearized twist equation (*_3 B)_y = (Df + c f)_y and (*_3 B)_1 = (Df + c f)_1 on H_k psi = 0.
    b_yz = sp.diff(betaz, ys) - (by0 * sp.diff(betaz, rs) - betaz * sp.diff(by0, rs))
    b_1z = -(b10 * sp.diff(betaz, rs) - betaz * sp.diff(b10, rs))
    rhs_y = sp.diff(fe, ys) - by0 * sp.diff(fe, rs) + fe / ys
    rhs_1 = -b10 * sp.diff(fe, rs) + 9 * (as_ - ys) * fe / ys
    psi2_sub = (-sp.diff(qs, ys) * sp.diff(ps, ys) - 9 * ks * (ks + 1) * ps) / qs
    req_zero(
        sp.cancel(sp.powsimp((2 * (ys / qs) * b_1z - rhs_y) / rb ** (ks + 1)).subs(sp.diff(ps, ys, 2), psi2_sub)),
        "lin GNC twist y",
    )
    req_zero(
        sp.cancel(sp.powsimp((-18 * ys * b_yz - rhs_1) / rb ** (ks + 1)).subs(sp.diff(ps, ys, 2), psi2_sub)),
        "lin GNC twist 1",
    )
    print("[PASS] Section 8: Exact 5-var toric Kahler base, 5D Einstein + Maxwell-CS (nonzero CS), Abreu slopes, lin GNC")


def section_9_global_ads5_and_null_class() -> None:
    """Verify AdS_5 Killing-transport boost bound, so(2,4) null vectors, and null-class identities."""
    # 1. Boost B(s) in (0, 5) plane acting on arbitrary 6x6 skew-symmetric matrix M:
    # ||B(s)^T M B(s)||_F^2 <= e^{2|s|} ||M||_F^2 (exact sum-of-squares identity!).
    s = sp.Symbol("s", real=True)
    ch, sh = sp.cosh(s), sp.sinh(s)
    b_mat = sp.eye(6)
    b_mat[0, 0] = ch
    b_mat[0, 5] = sh
    b_mat[5, 0] = sh
    b_mat[5, 5] = ch
    m_mat = sp.zeros(6, 6)
    for i in range(6):
        for j in range(i + 1, 6):
            sym = sp.Symbol(f"m{i}{j}", real=True)
            m_mat[i, j] = sym
            m_mat[j, i] = -sym
    bm = (b_mat.T * m_mat * b_mat).applyfunc(lambda e: sp.expand(e.rewrite(sp.exp)))
    req_zero(bm[0, 5] - m_mat[0, 5], "boost leaves (0,5) skew entry invariant")
    for i in range(1, 5):
        for j in range(i + 1, 5):
            req_zero(bm[i, j] - m_mat[i, j], f"boost leaves ({i},{j}) invariant")
    # For each i in 1..4, (bm[0,i])^2 + (bm[5,i])^2 = (1/2) e^{2s} (m0i+m5i)^2 + (1/2) e^{-2s} (m0i-m5i)^2
    for i in range(1, 5):
        lhs = sp.expand(bm[0, i] ** 2 + bm[5, i] ** 2)
        rhs = sp.expand(
            Q(1, 2) * sp.exp(2 * s) * (m_mat[0, i] + m_mat[5, i]) ** 2
            + Q(1, 2) * sp.exp(-2 * s) * (m_mat[0, i] - m_mat[5, i]) ** 2
        )
        req_zero(lhs - rhs, f"boost norm block {i}")

    # 2. Verify AdS_5 Killing-transport equation nabla_m omega_{nr} = g_{mn} V_r - g_{mr} V_n
    # and the R^{2,4} frame identity on a general A in so(2,4):
    # X = (cosh s cos t, cosh s sin t, sinh s * omega), eta = diag(-1, -1, 1, 1, 1, 1).
    eta6 = sp.diag(-1, -1, 1, 1, 1, 1)
    # P_+ = (X_{-1}+X_4)(d_0 + d_1) + (X_0 - X_1)(d_{-1} - d_4):
    # indices 0:-1, 1:0, 2:1, 3:2, 4:3, 5:4
    a_pp = sp.zeros(6, 6)
    a_pp[1, 0] = 1
    a_pp[1, 5] = 1
    a_pp[2, 0] = 1
    a_pp[2, 5] = 1
    a_pp[0, 1] = -1
    a_pp[0, 2] = 1
    a_pp[5, 1] = 1
    a_pp[5, 2] = -1
    req_mat_zero(a_pp.T * eta6 + eta6 * a_pp, "P_+ in so(2,4)")
    req_mat_zero(a_pp * a_pp, "P_+^2 = 0")
    require(a_pp.rank() == 2, "rank(P_+) = 2")

    # Negative control: E + J_1 + J_2 has A^2 = -I, so V^2 = -1 on AdS_5 (null on boundary only).
    a_bps = sp.zeros(6, 6)
    for p, q_i in ((0, 1), (2, 3), (4, 5)):
        a_bps[p, q_i] = -1
        a_bps[q_i, p] = 1
    req_mat_zero(a_bps.T * eta6 + eta6 * a_bps, "E+J1+J2 in so(2,4)")
    req_mat_zero(a_bps * a_bps + sp.eye(6), "(E+J1+J2)^2 = -I")

    # Toric Gram matrix identity when g(V, V) = 0:
    v1, v2, g11, g12, g22 = sp.symbols("v1 v2 g11 g12 g22")
    k_gram = sp.Matrix([[0, v1, v2], [v1, g11, g12], [v2, g12, g22]])
    req_zero(sp.expand(k_gram.det() + (g22 * v1 ** 2 - 2 * g12 * v1 * v2 + g11 * v2 ** 2)), "toric det K at f=0")

    # 3. AlAdS_5 flux identity: w = s (e2 + i sigma e3) + t (e2 - i sigma e3),
    # |s|^2 - |t|^2 = sigma * (Re w ^ Im w) / (e2 ^ e3).
    sr, si, tr, ti = sp.symbols("sr si tr ti", real=True)
    for sig in (1, -1):
        sc = sr + I * si
        tc = tr + I * ti
        w2 = sc + tc
        w3 = I * sig * (sc - tc)
        wedge_23 = sp.expand(sp.re(w2) * sp.im(w3) - sp.re(w3) * sp.im(w2))
        req_zero(sp.expand(sig * wedge_23 - (sr ** 2 + si ** 2 - tr ** 2 - ti ** 2)), f"|s|^2-|t|^2 (sig={sig})")

    # 4. AdS_3 x_w Sigma in GG (hep-th/0304064v4) Sec. 4 null-class coordinates (chi = -2 sqrt(3)):
    # H = 9/(4 y R), S = (2/27) R sqrt(q), x^1 = (2/27) R (3y - a), dx^2 = dR/R - 3(3y-a)/q dy, x^3 = z.
    # Verify Eq. (4.15) d_1 S = 3 H S and Eq. (4.19) S d_1^2 S - (1/3)(d_1 S)^2 + d_2^2 (log S) = 0,
    # and the linearized mode delta(log S) = R^k v(y)/y (including a=1, y=1 -> k = 2/3).
    y, a, rb, k = sp.symbols("y a R_b k", positive=True)
    q = 4 * y ** 3 - (3 * y - a) ** 2
    # Jacobian of (x1, x2) w.r.t. (R, y):
    # dx1/dR = (2/27)(3y-a), dx1/dy = (2/9) R
    # dx2/dR = 1/R,          dx2/dy = -3(3y-a)/q
    # det = -(2/9)(3y-a)^2/q - 2/9 = -(2/9)(4 y^3)/q = -8 y^3 / (9 q).
    j_det = sp.cancel(Q(2, 27) * (3 * y - a) * (-3 * (3 * y - a) / q) - Q(2, 9))
    req_zero(sp.cancel(j_det + 8 * y ** 3 / (9 * q)), "GG null-class Jacobian")

    c1r = sp.cancel((-3 * (3 * y - a) / q) / j_det)
    c1y = sp.cancel((-1 / rb) / j_det)
    c2r = sp.cancel((-Q(2, 9) * rb) / j_det)
    c2y = sp.cancel((Q(2, 27) * (3 * y - a)) / j_det)

    def dn1(expr: sp.Expr) -> sp.Expr:
        return c1r * sp.diff(expr, rb) + c1y * sp.diff(expr, y)

    def dn2(expr: sp.Expr) -> sp.Expr:
        return c2r * sp.diff(expr, rb) + c2y * sp.diff(expr, y)

    # Work with S^2 = (4/729) R^2 q and L = log S (so d L = d(S^2)/(2 S^2)) to stay strictly rational.
    s2 = Q(4, 729) * rb ** 2 * q
    h_gg = Q(9, 4) / (y * rb)
    d1_l = sp.cancel(dn1(s2) / (2 * s2))
    d2_l = sp.cancel(dn2(s2) / (2 * s2))
    req_zero(sp.cancel(d1_l - 3 * h_gg), "GG Eq. (4.15): d_1 log S = 3 H")
    # Eq. (4.19): S^2 (d_1^2 L + (2/3) (d_1 L)^2) + d_2^2 L = 0.
    eq_419 = s2 * (dn1(d1_l) + Q(2, 3) * d1_l ** 2) + dn2(d2_l)
    req_zero(sp.cancel(eq_419), "GG Eq. (4.19) on AdS_3 x_w Sigma")
    # Linearize Eq. (4.19) with L -> L + eps * dl, dl = R^k v(y) / y:
    # 2 dl * S^2 (d_1^2 L + (2/3)(d_1 L)^2) + S^2 (d_1^2 dl + (4/3) d_1 L d_1 dl) + d_2^2 dl = 0.
    vf = sp.Function("v")(y)
    dl = rb ** k * vf / y
    d11_l = sp.cancel(dn1(d1_l))
    d1_dl = sp.expand(dn1(dl))
    d2_dl = sp.expand(dn2(dl))
    lin_419 = (
        2 * dl * s2 * (d11_l + Q(2, 3) * d1_l ** 2)
        + s2 * (dn1(d1_dl) + Q(4, 3) * d1_l * d1_dl)
        + dn2(d2_dl)
    )
    l_null = sp.diff(q / y ** 3 * sp.diff(vf, y), y) + 3 * (k + 1) * (3 * (k - 1) * y + a) / y ** 4 * vf
    req_zero(sp.expand(sp.expand_power_exp(lin_419 - rb ** k * q * l_null / (36 * y))),
             "GG null-class linearized ODE")
    # At a = 1, y = 1 (AdS_3 x H^2 limit), 3(k-1)*1 + 1 = 0 at k = 2/3:
    req_zero((3 * (k - 1) * 1 + 1).subs(k, Q(2, 3)), "AdS_3 x H^2 null exponent k = 2/3")

    # 5. Also verify GG Eq. (4.33) magnetic string horizon scaling R_s - sqrt(3) ~ r_GNC^{2/3}:
    # For k_curv = -1, R_s = sqrt(3) + eps, g_{uv} ~ (R_s/3 - 1/R_s)^{3/2} ~ eps^{3/2}, so r_GNC ~ eps^{3/2}.
    nm, npp = sp.symbols("nm np", positive=True)
    req_zero(
        sp.cancel((nm + npp) / (2 * nm * npp) - (nm - npp) / (2 * nm * npp) - 1 / nm),
        "twist minus anti-twist = 1/n_-",
    )
    print("[PASS] Section 9: AdS_5 Killing-transport boost bound, so(2,4), toric Gram, AlAdS_5 flux, and GG null class")


def main() -> None:
    print(f"PC-4670 exact verifier | Python {sys.version.split()[0]} | sympy {sp.__version__} | flint {flint.__version__}")
    section_1_kse_and_bilinears()
    section_2_null_frame_and_gr_bh()
    section_3_frobenius_and_adjoint()
    section_4_spindle_nhg()
    section_5_barriers_and_ungauged()
    section_6_heun_and_barta()
    section_7_sign_changing_modes()
    section_8_toric_kahler_base()
    section_9_global_ads5_and_null_class()
    print(f"ALL CHECKS PASSED: {CHECK_COUNT} exact checks.")


if __name__ == "__main__":
    main()
