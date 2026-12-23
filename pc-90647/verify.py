#!/usr/bin/env python3
"""Standalone rigorous verifier for PC-90647:
Uniqueness of the bound state of Ps^- and all (m_i, m_i, m_d) unit-charge Coulomb
three-body systems with mass ratio m_i / m_d <= 1 (including the limit m_i / m_d = 0).

Uses ONLY the Python standard library (exact int / Fraction, bisect, json, sys, time)
and python-flint (arb, arb_mat, fmpz_poly, ctx). Zero floating-point numbers enter any
certified computation; no external certificate file or network access is required.
All checks raise RuntimeError (never bare assert), so behavior is identical under -O.
Pass --timing to print wall-clock timings to stderr (stdout stays deterministic).

Structure (matching proof.md):
  Part 0: Exact rational Chandrasekhar existence bound E_0(H_t) <= -323247/631072 < -1/2
          for all t in [0, 1) (so E_0(Ps^-) <= -323247/1262144 < -1/4), plus a consistency
          check that the one-particle operator of Lemma 1 fails on {e_0}^perp at sigma = 3
          (t = 3/4).
  Part 1: Exact rational proof of the one-particle Coulomb inequalities (Lemma 1):
            -(1/3) Delta - 1/|r| + 1/4 + (5/2) |e_0><e_0| >= 0   on H^1(R^3),
            -(1/3) Delta - 1/|r| + 19/80 >= 0                    on {e_0}^perp in H^1(R^3).
  Part 2: Endpoint t = 0 (H^-): H_0 + 1/2 >= 0 on {e_0 x e_0}^perp in H^1(R^6).
            2a: all L >= 1, both exchange symmetries (Hardy + Cauchy-Schwarz).
            2b: L = 0, symmetric and antisymmetric (Green's-function step-function +
                a posteriori Cholesky/Gershgorin), plus unconstrained 1S^e negative check.
  Part 3: Endpoint t = 1/2 (Ps^-): H_{1/2} + 1/2 >= 0 on {e_0 x e_0}^perp in H^1(R^6).
            3a: Exact-integer-convolution (fmpz_poly) triangle-integral upper bounds
                d_G < 10/3 (for 1S^e, using f_0(rho) = (1/12) exp(-3 rho^2 / 20)) and
                s_0 < 1/8 (for 3S^e, using h_0(rho) = pi^{-3/4} exp(-rho^2 / 2)).
            3b: 1D enclosures of I_2(rho) (folded [0, 1] integral) and I_1(rho)
                (monotone lookup table in v = |r_1|/2).
            3c: 2D cell-average and pointwise enclosures of K_{tot,L} and K_{Ug,0} via
                the s = r_1 + r_2 substitution.
            3d: all L >= 3, both exchange symmetries (Hardy + Schur).
            3e: L = 2 (1D^e, 3D^e), L = 1 (1P^o, 3P^o), and L = 0 (1S^e, 3S^e) via
                Green's-function + a posteriori Cholesky/Gershgorin, plus unconstrained
                1S^e negative check (3f).
  By linearity H_t = (1 - 2t) H_0 + 2t H_{1/2}, H_t + 1/2 >= 0 on {e_0 x e_0}^perp for all
  t in [0, 1/2], i.e., all m_i / m_d in [0, 1].
"""

import bisect
from fractions import Fraction
import json
import sys
import time

from flint import arb, arb_mat, ctx, fmpz_poly

F = Fraction
SHOW_TIMING = False


def _log_time(msg):
    if SHOW_TIMING:
        print(msg, file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
# Exact / ball-arithmetic helpers (zero float inputs)
# ---------------------------------------------------------------------------

def require(cond, msg):
    if not cond:
        raise RuntimeError(f"Check failed: {msg}")


def q2a(q):
    if isinstance(q, int):
        return arb(q)
    return arb(q.numerator) / arb(q.denominator)


def iv(lo, hi):
    """Certified arb ball containing [lo, hi] for arb/Fraction/int endpoints."""
    a = lo if isinstance(lo, arb) else q2a(lo)
    b = hi if isinstance(hi, arb) else q2a(hi)
    return a.union(b)


def arb_mid_rad(x):
    """Return (m, r) exact arb balls with |y - m| <= r for all y in x."""
    require(x.is_finite(), f"Non-finite arb in arb_mid_rad: {x}")
    return x.mid(), x.rad()


def require_pos(x, msg):
    require(x.is_finite() and (x > 0), f"Failed certified > 0 ({msg}): {x}")


def require_lt(x, y, msg):
    require(x.is_finite() and y.is_finite() and (x < y), f"Failed certified < ({msg}): {x} vs {y}")


def arb_max_upper(a, b):
    """Certified exact upper bound >= max(sup(a), sup(b))."""
    return a.union(b).upper()


def arb_min_lower(a, b):
    """Certified exact lower bound <= min(inf(a), inf(b))."""
    return a.union(b).lower()


def arb_floor_nn_int(x):
    """For finite arb x, return a nonnegative int <= max(0, inf(x))."""
    require(x.is_finite(), f"Non-finite arb in arb_floor_nn_int: {x}")
    m, e = x.lower().man_exp()
    m, e = int(m), int(e)
    if m <= 0:
        return 0
    return (m << e) if e >= 0 else (m >> (-e))


def arb_ceil_nn_int(x):
    """For finite arb x, return a nonnegative int >= sup(x)."""
    require(x.is_finite(), f"Non-finite arb in arb_ceil_nn_int: {x}")
    m, e = x.upper().man_exp()
    m, e = int(m), int(e)
    if m <= 0:
        return 0
    if e >= 0:
        return m << e
    sh = -e
    return (m + (1 << sh) - 1) >> sh


def fact(n):
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


def exp_tail_int(n, alpha, R):
    """Exact arb enclosure of int_R^inf r^n exp(-alpha * r) dr (int n >= 0, alpha > 0, R >= 0)."""
    a = alpha if isinstance(alpha, arb) else q2a(alpha)
    r = R if isinstance(R, arb) else q2a(R)
    s = arb(0)
    rp = arb(1)
    ap = arb(1)
    for k in range(n + 1):
        s += (rp * ap) / fact(k)
        rp = rp * r
        ap = ap * a
    return fact(n) * (-a * r).exp() * s / (a ** (n + 1))


def exp_seg_int(n, alpha, lo, hi):
    """Exact arb enclosure of int_lo^hi r^n exp(-alpha * r) dr."""
    return exp_tail_int(n, alpha, lo) - exp_tail_int(n, alpha, hi)


def check_partition(grid, lo, hi, name):
    require(grid[0] == lo and grid[-1] == hi,
            f"{name}: endpoints {grid[0]}, {grid[-1]} != {lo}, {hi}")
    for i in range(len(grid) - 1):
        require(grid[i] < grid[i + 1],
                f"{name}: non-increasing at {i}: {grid[i]} >= {grid[i + 1]}")


def certify_spd_cholesky(A, name):
    """Certify that every real symmetric matrix enclosed by A is SPD via
    a posteriori Cholesky + Gershgorin (Rump's method).

    1. Form exact symmetric B = M - diag(row_sum(R)) from M = mid, R = rad of
       A[i, j] union A[j, i]; every symmetric S in A satisfies S >= B.
    2. Construct an exact lower-triangular matrix L approximating the Cholesky
       factor of B - delta * I (delta = 2^{-60}) using midpoint-only arithmetic
       at prec >= 256 (purely to produce the candidate L).
    3. In rigorous arb_mat ball arithmetic, verify E = B - L * L^T satisfies
       E[i, i] > sum_{j != i} |E[i, j]| for every i.
       Since B and L are exact, E is real symmetric; by Gershgorin E > 0, and
       L * L^T >= 0, so B = L * L^T + E > 0, hence S > 0.
    """
    n = A.nrows()
    require(A.ncols() == n, f"{name}: non-square matrix")
    old_prec = ctx.prec
    ctx.prec = max(old_prec, 256)
    try:
        M = [[None] * n for _ in range(n)]
        R = [[None] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                entry = A[i, j] if i == j else A[i, j].union(A[j, i])
                require(entry.is_finite(), f"{name}: non-finite entry ({i},{j})")
                m = entry.mid()
                r = entry.rad()
                M[i][j] = M[j][i] = m
                R[i][j] = R[j][i] = r
        B = arb_mat(n, n)
        for i in range(n):
            rs = arb(0)
            for j in range(n):
                rs += R[i][j]
                B[i, j] = M[i][j]
            B[i, i] = (M[i][i] - rs.upper()).lower()
            require_pos(B[i, i], f"{name} diag {i}")

        delta = arb(1) / (1 << 60)
        L_rows = [[arb(0)] * n for _ in range(n)]
        min_piv = None
        for i in range(n):
            Li = L_rows[i]
            for j in range(i + 1):
                s = B[i, j].mid()
                if i == j:
                    s = (s - delta).mid()
                Lj = L_rows[j]
                for k in range(j):
                    s = (s - Li[k] * Lj[k]).mid()
                if i == j:
                    require_pos(s, f"{name} NOT SPD (approx pivot {i})")
                    d = s.sqrt().mid()
                    Li[i] = d
                    if min_piv is None or d < min_piv:
                        min_piv = d
                else:
                    Li[j] = (s / Lj[j]).mid()
        L = arb_mat(L_rows)
        E = B - L * L.transpose()
        for i in range(n):
            off = arb(0)
            for j in range(n):
                if j != i:
                    off += abs(E[i, j]).upper()
            require_pos(E[i, i] - off, f"{name} Gershgorin row {i}")
        return min_piv
    finally:
        ctx.prec = old_prec


def build_green_matrix(grid, L):
    """Exact arb_mat G_{jk} = (1/sqrt(h_j h_k)) int_{I_j} int_{I_k} G_L(a, b) da db
    for L in {0, 1, 2}, where G_L(a, b) = min(a, b)^{L+1} / ((2L+1) max(a, b)^L).
    """
    m = len(grid) - 1
    ra = [q2a(r) for r in grid]
    ha = [q2a(grid[i + 1] - grid[i]) for i in range(m)]
    sqh = [h.sqrt() for h in ha]
    G = arb_mat(m, m)
    if L == 0:
        for j in range(m):
            a0, a1, hj = ra[j], ra[j + 1], ha[j]
            G[j, j] = hj * (a0 + hj / 3)
            ia = (a1 * a1 - a0 * a0) / 2
            for k in range(j + 1, m):
                val = ia * ha[k] / (sqh[j] * sqh[k])
                G[j, k] = G[k, j] = val
    elif L == 1:
        logs = [None] * m
        for k in range(m):
            if grid[k] > 0:
                logs[k] = (ra[k + 1] / ra[k]).log()
        for j in range(m):
            a0, a1, hj = ra[j], ra[j + 1], ha[j]
            if grid[j] == 0:
                diag = arb(2) * a1 ** 3 / 27
            else:
                diag = arb(2) * ((a1 ** 3 - a0 ** 3) / 3 - a0 ** 3 * logs[j]) / 9
            G[j, j] = diag / hj
            ia2 = (a1 ** 3 - a0 ** 3) / 9
            for k in range(j + 1, m):
                val = ia2 * logs[k] / (sqh[j] * sqh[k])
                G[j, k] = G[k, j] = val
    elif L == 2:
        # G_2(a, b) = min(a, b)^3 / (5 max(a, b)^2).
        # For a < b: int_{a0}^{a1} a^3/5 da = (a1^4 - a0^4)/20; int_{b0}^{b1} b^{-2} db = (b1-b0)/(b0 b1).
        # Diag: 2 * int_{a0}^{a1} b^{-2} (b^4 - a0^4)/20 db = (1/10) * [(a1^3 - a0^3)/3 - a0^4 (a1-a0)/(a0 a1)].
        for j in range(m):
            a0, a1, hj = ra[j], ra[j + 1], ha[j]
            if grid[j] == 0:
                diag = a1 ** 3 / 30
            else:
                diag = ((a1 ** 3 - a0 ** 3) / 3 - (a0 ** 3) * hj / a1) / 10
            G[j, j] = diag / hj
            ia3 = (a1 ** 4 - a0 ** 4) / 20
            for k in range(j + 1, m):
                ib = ha[k] / (ra[k] * ra[k + 1])
                val = ia3 * ib / (sqh[j] * sqh[k])
                G[j, k] = G[k, j] = val
    else:
        raise ValueError(L)
    return G


def certify_green_form(G, M_bar, gamma_eff, name):
    """Certify gamma_eff * G^{-1} - M_bar > 0 (given G > 0 already certified)
    by checking gamma_eff * G - G * M_bar * G > 0.
    """
    require_pos(gamma_eff, f"{name} gamma_eff")
    H = gamma_eff * G - G * M_bar * G
    return certify_spd_cholesky(H, name)


def verify_not_psd_on_vec(G, M_bar, gamma, vec, name):
    """Consistency check: verify v^T (gamma * G - G * M_bar * G) v < 0 for a given vector v."""
    m = G.nrows()
    v = arb_mat(m, 1)
    for i in range(len(vec)):
        v[i, 0] = vec[i]
    gv = G * v
    val = (gamma * (v.transpose() * gv) - gv.transpose() * (M_bar * gv))[0, 0]
    require_lt(val, arb(0), f"{name} negative check")
    return val


# ---------------------------------------------------------------------------
# Part 0: Existence (Chandrasekhar) and consistency check
# ---------------------------------------------------------------------------

def verify_part0():
    ctx.prec = 128

    def pair(a1, b1, a2, b2):
        # Returns (S, <H_0>) / pi^2 for (e^{-a1 r1 - b1 r2}, e^{-a2 r1 - b2 r2}).
        p, q = a1 + a2, b1 + b2
        z = p + q
        S = F(64) / (p ** 3 * q ** 3)
        T = (a1 * a2 + b1 * b2) * S / 2
        V = F(32) / (p ** 2 * q ** 3) + F(32) / (p ** 3 * q ** 2)
        V12 = F(32) * (p * p + 3 * p * q + q * q) / (p * p * q * q * z ** 3)
        # Cross-check against perimetric integral expansion.
        V12_peri = F(16) * (
            F(2) / (q * p * z ** 3)
            + F(1) / (q * p * p * z ** 2)
            + F(1) / (q * q * p * z ** 2)
            + F(1) / (q * q * p * p * z)
        )
        require(V12 == V12_peri, "V12 perimetric mismatch")
        return S, T - V + V12

    # Sanity check: 1s^2 (a = b = 1) has S = pi^2, E = -1 + 5/8 = -3/8.
    s0, h0 = pair(F(1), F(1), F(1), F(1))
    require(s0 == F(1) and h0 == F(-3, 8), "1s^2 sanity check")

    # Chandrasekhar trial function phi = e^{-r1 - r2/4} + e^{-r1/4 - r2}:
    s1, h1 = pair(F(1), F(1, 4), F(1), F(1, 4))
    s2, h2 = pair(F(1), F(1, 4), F(1, 4), F(1))
    E_ch = (h1 + h2) / (s1 + s2)
    require(E_ch == F(-323247, 631072), f"Unexpected E_ch: {E_ch}")
    require(E_ch < F(-1, 2), "E_ch >= -1/2")
    require(E_ch / 2 == F(-323247, 1262144) and E_ch / 2 < F(-1, 4), "Ps^- E_ch >= -1/4")

    # Consistency check: at sigma = 3 (t = 3/4), 1/(2(1+t)) = 2/7, Lemma 1 operator fails on {e_0}^perp.
    def ip1(t1, t2):
        s = F(0)
        for p1, a1, c1 in t1:
            for p2, a2, c2 in t2:
                s += c1 * c2 * fact(p1 + p2) / (a1 + a2) ** (p1 + p2 + 1)
        return s

    def L1(terms, kin, E):
        out = []
        for p, a, c in terms:
            if p >= 2:
                out.append((p - 2, a, -c * kin * p * (p - 1)))
            out.append((p - 1, a, c * (2 * kin * p * a - 1)))
            out.append((p, a, c * (E - kin * a * a)))
        return out

    u0 = [(1, F(1), F(2))]
    b1 = [(1, F(2), F(1))]
    b2 = [(1, F(4, 5), F(1))]
    c_orth = ip1(b1, u0) / ip1(b2, u0)
    u_test = [(1, F(2), F(1)), (1, F(4, 5), -c_orth)]
    require(ip1(u_test, u0) == 0, "u_test not orthogonal to u0")
    val_t34 = ip1(u_test, L1(u_test, F(2, 7), F(1, 4))) / ip1(u_test, u_test)
    require(val_t34 < 0, "sigma=3 consistency check did not fail")

    print(
        f"[Part 0] PASS (exact Q): Chandrasekhar E(1, 1/4) = {E_ch} < -1/2 "
        f"(Ps^-: {E_ch / 2} < -1/4); "
        f"consistency: at sigma=3 (t=3/4), Lemma 1 operator fails ({q2a(val_t34).str(6)} < 0)."
    )


# ---------------------------------------------------------------------------
# Part 1: Lemma 1 (one-particle Coulomb inequalities, exact Q)
# ---------------------------------------------------------------------------

def verify_part1():
    ctx.prec = 128
    basis = [
        (1, F(1)), (2, F(1)), (3, F(1)),
        (1, F(3, 2)), (1, F(4, 5)), (2, F(4, 5)),
    ]
    u0 = [(1, F(1), F(2))]

    def ip(t1, t2):
        s = F(0)
        for p1, a1, c1 in t1:
            for p2, a2, c2 in t2:
                if c1 and c2:
                    s += c1 * c2 * fact(p1 + p2) / (a1 + a2) ** (p1 + p2 + 1)
        return s

    def apply_L(terms, E):
        out = []
        for p, a, c in terms:
            if p >= 2:
                out.append((p - 2, a, -c * F(p * (p - 1), 3)))
            out.append((p - 1, a, c * (F(2 * p, 3) * a - 1)))
            out.append((p, a, c * (E - a * a / 3)))
        return out

    require(ip(u0, u0) == F(1), "||u0||^2 != 1")
    for pi, ai in basis:
        bi = [(pi, ai, F(1))]
        Lbi = apply_L(bi, F(1, 4))
        for pj, aj in basis:
            bj = [(pj, aj, F(1))]
            require(ip(bi, apply_L(bj, F(1, 4))) == ip(Lbi, bj), "L_E symmetry")

    def check_case(E, coeffs, min_denom, label):
        z = [(p, a, c) for (p, a), c in zip(basis, coeffs)]
        R = list(u0) + apply_L(z, E)
        zu0 = ip(z, u0)
        zR = ip(z, R)
        R2 = ip(R, R)
        gap = E - F(3, 16)
        require(gap > 0, f"{label}: gap <= 0")
        denom = zu0 + zR - R2 / gap
        require(denom > min_denom, f"{label}: denom={denom} <= {min_denom}")
        rs = q2a(F(4, 3))
        z_rs = arb(0)
        for p, a, c in z:
            z_rs += q2a(c) * (rs ** p) * (-q2a(a) * rs).exp()
        require_pos(z_rs, f"{label} z(4/3)")
        return denom, R2, z_rs

    c_a = [F(16691, 250), F(277, 125), F(17, 500), F(11, 1000), F(-13133, 250), F(587, 500)]
    da, r2a, za = check_case(F(1, 4), c_a, F(2, 5), "E=1/4")

    c_b = [F(81973, 1000), F(481, 100), F(81, 500), F(-3, 50), F(-2653, 40), F(79, 125)]
    db, r2b, zb = check_case(F(19, 80), c_b, F(0), "E=19/80")

    print(
        f"[Part 1] PASS (exact Q): "
        f"E=1/4 denom={q2a(da).str(8)} > 2/5 (M=5/2, ||R||^2={q2a(r2a).str(4)}, z(4/3)={za.str(6)}); "
        f"E=19/80 denom={q2a(db).str(8)} > 0 (||R||^2={q2a(r2b).str(4)}, z(4/3)={zb.str(6)})."
    )


# ---------------------------------------------------------------------------
# Part 2: Endpoint t = 0 (H^-)
# ---------------------------------------------------------------------------

def S_arb(r):
    """S(r) = r + (1 - (1 + r/2) exp(-2r)) / r for r > 0 (arb)."""
    return r + (arb(1) - (arb(1) + r / 2) * (-2 * r).exp()) / r


def verify_part2():
    ctx.prec = 128

    # --- 2a: all L >= 1, both eps = +-1 ---
    # S(r) is nondecreasing on [0, inf) with S(0) = 3/2 and S(r) >= r.
    j_ub = q2a(F(16, 9)) * exp_seg_int(5, 2, 0, F(1, 2)) + arb(4) * exp_tail_int(3, 2, 8)
    for k in range(60):
        lo = F(1, 2) + F(k, 8)
        hi = lo + F(1, 8)
        s_lo = S_arb(q2a(lo)).lower()
        require_pos(s_lo, "S_lo")
        j_ub += arb(4) * exp_seg_int(5, 2, lo, hi) / (s_lo * s_lo)
    rhs_2a = q2a(F(1, 2)) + j_ub / arb(3).sqrt()
    require_lt(rhs_2a, q2a(F(9, 8)), "t=0 L>=1 Hardy bound")
    print(f"[Part 2a] PASS: t=0, all L >= 1 (both eps): {rhs_2a.str(8)} < 9/8 = 1.125.")

    # --- 2b: L = 0, eps = +1 and -1, u perp u_0 ---
    grid_k = [F(0), F(1, 64), F(1, 32), F(1, 16)]
    grid_k += [F(1, 16) + F(k, 16) for k in range(1, 32)]  # to 2
    grid_k += [F(2) + F(k, 8) for k in range(1, 25)]       # to 5
    grid_k += [F(5) + F(k, 4) for k in range(1, 13)]       # to 8
    grid_k += [F(8) + F(k, 2) for k in range(1, 9)]        # to 12
    grid_k += [F(13), F(14), F(15), F(16), F(17), F(18)]
    R_K = F(18)
    check_partition(grid_k, F(0), R_K, "t0 grid_k")
    m_k = len(grid_k) - 1
    tail_pts = [F(22), F(30), F(45), F(65), F(100), F(150), F(250), F(400)]
    grid = grid_k + tail_pts
    R_V = F(400)
    check_partition(grid, F(0), R_V, "t0 grid")
    m = len(grid) - 1

    ha = [q2a(grid[j + 1] - grid[j]) for j in range(m)]
    sqh = [h.sqrt() for h in ha]

    def u0_pt(q):
        x = q2a(q)
        return arb(2) * x * (-x).exp()

    def u0_enclose(lo, hi):
        if hi <= 1 or lo >= 1:
            return u0_pt(lo).union(u0_pt(hi))
        return u0_pt(lo).union(u0_pt(hi)).union(u0_pt(F(1)))

    g_iv = [None] * m_k
    V_ub = [arb(0)] * m
    for j in range(m):
        lo, hi = grid[j], grid[j + 1]
        if j == 0:
            g_iv[0] = u0_enclose(lo, hi) / iv(q2a(F(3, 2)), S_arb(q2a(hi)))
            V_ub[0] = arb(0)
        elif j < m_k:
            s_lo = S_arb(q2a(lo))
            require_pos(s_lo, f"S[{j}]")
            # S is 1-Lipschitz and S(r) >= r, so 1/r - 1/S(r) is nonincreasing on (0, inf).
            V_ub[j] = (arb(1) / q2a(lo) - arb(1) / s_lo).upper()
            require_pos(V_ub[j], f"t0 V_ub[{j}]")
            gv = None
            for s in range(4):
                sl = lo + (hi - lo) * F(s, 4)
                sh = lo + (hi - lo) * F(s + 1, 4)
                gi = u0_enclose(sl, sh) / iv(S_arb(q2a(sl)), S_arb(q2a(sh)))
                gv = gi if gv is None else gv.union(gi)
            g_iv[j] = gv
        else:
            V_ub[j] = (arb(1) / (q2a(lo) ** 3)).upper()

    def R0_q(a, b):
        if a == 0 and b == 0:
            return F(0)
        if a < b:
            a, b = b, a
        return a + b * b / (3 * a)

    K_mid = [[arb(0)] * m_k for _ in range(m_k)]
    dV = [arb(0)] * m_k
    for j in range(m_k):
        aj_lo, aj_hi = grid[j], grid[j + 1]
        for k in range(j + 1):
            bk_lo, bk_hi = grid[k], grid[k + 1]
            r0_iv = iv(R0_q(aj_lo, bk_lo), R0_q(aj_hi, bk_hi))
            km, kr = arb_mid_rad(g_iv[j] * g_iv[k] * r0_iv)
            K_mid[j][k] = K_mid[k][j] = km
            dV[j] += kr * ha[k]
            if k != j:
                dV[k] += kr * ha[j]

    for j in range(m_k):
        V_ub[j] = (V_ub[j] + dV[j]).upper()
    eps_V = (q2a(grid[1]) + V_ub[0] * ha[0] ** 2 / 6).upper()
    for j in range(1, m):
        eps_V = arb_max_upper(eps_V, (V_ub[j] * ha[j] ** 2 / 6).upper())

    eps_V_tail = q2a(F(4) / R_V)

    def norm_ru0(p, lo):
        return (arb(4) * exp_tail_int(2 * p + 4, 2, lo)).sqrt()

    eps_K_tail = (
        arb(2) * q2a(F(4, 9)) * arb(4)
        * (norm_ru0(1, R_K) * norm_ru0(0, 0) + norm_ru0(0, R_K) * norm_ru0(1, 0))
    ).upper()

    u0_c = [arb(0)] * m_k
    err_sq = arb(0)
    for j in range(m_k):
        lo, hi = grid[j], grid[j + 1]
        avg = arb(2) * exp_seg_int(1, 1, lo, hi) / ha[j]
        u0_c[j] = sqh[j] * avg
        diff = abs(u0_enclose(lo, hi) - avg).upper()
        err_sq += diff * diff * ha[j] ** 3 / 6
    eps_u0 = (err_sq.sqrt() + arb(2) * norm_ru0(0, R_K)).upper()
    lam_pen = arb(4)
    eps_pen = (lam_pen * eps_u0 * eps_u0).upper()

    eps_rem = (eps_V + eps_V_tail + eps_K_tail + eps_pen).upper()
    gamma_eff = q2a(F(1, 2)) - eps_rem
    G0 = build_green_matrix(grid, 0)
    certify_spd_cholesky(G0, "t=0 G0")

    for eps_sgn, label in [(1, "1S^e"), (-1, "3S^e")]:
        M_bar = arb_mat(m, m)
        for j in range(m):
            M_bar[j, j] = V_ub[j]
        for j in range(m_k):
            for k in range(m_k):
                M_bar[j, k] += eps_sgn * sqh[j] * sqh[k] * K_mid[j][k] - lam_pen * u0_c[j] * u0_c[k]
        piv = certify_green_form(G0, M_bar, gamma_eff, f"t=0 {label}")
        print(f"[Part 2b] PASS: t=0 {label} (m={m}, gamma_eff={gamma_eff.str(6)}/0.5, min_piv={piv.str(5)}).")

    # Consistency check: without u perp u_0 (lam_pen = 0), t=0 1S^e fails (H^- is bound).
    M_unc = arb_mat(m, m)
    for j in range(m):
        M_unc[j, j] = V_ub[j]
    for j in range(m_k):
        for k in range(m_k):
            M_unc[j, k] += sqh[j] * sqh[k] * K_mid[j][k]
    neg_t0 = verify_not_psd_on_vec(G0, M_unc, q2a(F(1, 2)), u0_c, "t=0 unconstrained 1S^e")
    print(f"[Part 2c] PASS (consistency): t=0 unconstrained 1S^e fails ({neg_t0.str(5)} < 0).")


# ---------------------------------------------------------------------------
# Part 3a: Exact-integer-convolution triangle integrals for d_G and s_0
# ---------------------------------------------------------------------------

_TRI_BITS = 48


def _tri_int_fmpz(A, B, C, h):
    """Exact integral of piecewise-constant nonnegative functions a(r1), b(r2), c(u)
    (constant on intervals of width h, encoded as exact integers scaled by 2^_TRI_BITS)
    over 0 <= r1, r2 <= N*h, |r1 - r2| <= u <= r1 + r2.

    On [i, i+1] x [j, j+1] with (x, y) in [0, 1]^2:
      int_0^1 int_0^1 int_0^{i+j+x+y} c(t) dt dx dy = P[i+j] + (5/6) C[i+j] + (1/6) C[i+j+1],
      int_0^1 int_0^1 int_0^{|i-j+x-y|} c(t) dt dx dy
        = P[d-1] + (5/6) C[d-1] + (1/6) C[d]  (d = |i-j| >= 1),
        = (1/3) C[0]                          (d = 0),
    where P[k] = sum_{m=0}^{k-1} C[m].
    """
    N = len(A)
    require(len(B) == N and len(C) == 2 * N, "tri_int length mismatch")
    P = [0] * (2 * N + 1)
    acc = 0
    for m in range(2 * N):
        acc += C[m]
        P[m + 1] = acc
    pA = fmpz_poly(A)
    pB = fmpz_poly(B)
    pBr = fmpz_poly(B[::-1])
    cs = pA * pB
    cd = pA * pBr
    sp = 0
    for k in range(2 * N - 1):
        sp += int(cs[k]) * (6 * P[k] + 5 * C[k] + C[k + 1])
    sm = 0
    for d in range(-(N - 1), N):
        ad = abs(d)
        if ad == 0:
            sm += int(cd[N - 1 + d]) * (2 * C[0])
        else:
            sm += int(cd[N - 1 + d]) * (6 * P[ad - 1] + 5 * C[ad - 1] + C[ad])
    num = sp - sm
    require(num >= 0, "tri_int negative")
    old = ctx.prec
    ctx.prec = 128
    out = arb(num) * (q2a(h) ** 3) / (arb(6) * arb(1 << (3 * _TRI_BITS)))
    ctx.prec = old
    return out


def _r_exp_ints(N, h, c1, c2, want_hi):
    """Certified integer bounds (scaled by 2^_TRI_BITS) for r * exp(c1*r + c2*r^2)
    on [i*h, (i+1)*h], i = 0..N-1. Uses exact monotonicity when d(r) = 1 + c1*r + 2*c2*r^2
    has certified constant sign (c1, c2 <= 0 => d decreasing; c2 > 0 => d convex),
    and otherwise exact min/max of the quadratic exponent.
    """
    scale = arb(1 << _TRI_BITS)
    ha = q2a(h)
    c1a = q2a(c1)
    c2a = q2a(c2)
    vals = [None] * (N + 1)
    for i in range(N + 1):
        r = i * ha
        vals[i] = r * (r * (c1a + c2a * r)).exp() * scale
    ve = -c1 / (2 * c2) if c2 != 0 else None
    out = [0] * N
    for i in range(N):
        x0 = i * ha
        x1 = (i + 1) * ha
        d0 = 1 + x0 * (c1a + 2 * c2a * x0)
        d1 = 1 + x1 * (c1a + 2 * c2a * x1)
        if c1 <= 0 and c2 <= 0 and (d1 >= 0 or d0 <= 0):
            if d1 >= 0:
                out[i] = arb_ceil_nn_int(vals[i + 1]) if want_hi else arb_floor_nn_int(vals[i])
            else:
                out[i] = arb_ceil_nn_int(vals[i]) if want_hi else arb_floor_nn_int(vals[i + 1])
        elif c2 > 0 and d0 <= 0 and d1 <= 0:
            out[i] = arb_ceil_nn_int(vals[i]) if want_hi else arb_floor_nn_int(vals[i + 1])
        else:
            q0, q1 = i * h, (i + 1) * h
            ev = [c1 * q0 + c2 * q0 * q0, c1 * q1 + c2 * q1 * q1]
            if ve is not None and q0 < ve < q1:
                ev.append(c1 * ve + c2 * ve * ve)
            if want_hi:
                out[i] = arb_ceil_nn_int(x1 * q2a(max(ev)).exp() * scale)
            else:
                out[i] = arb_floor_nn_int(x0 * q2a(min(ev)).exp() * scale)
    return out


def _u_ints(M, h, c2, kind, want_hi):
    """Certified integer bounds (scaled by 2^_TRI_BITS) on [k*h, (k+1)*h] for:
      kind='u': u^2 * exp(c2 * u^2) (c2 <= 0),
      kind='w': u * (120 u^2 / (10 + 3 u^2)) * exp(c2 * u^2) (c2 <= 0).
    """
    require(c2 <= 0, "c2 must be <= 0")
    scale = arb(1 << _TRI_BITS)
    ha = q2a(h)
    c2a = q2a(c2)
    ex = [arb(1)] * (M + 1) if c2 == 0 else [(c2a * (k * ha) ** 2).exp() for k in range(M + 1)]
    out = [0] * M
    if kind == "u":
        for k in range(M):
            if want_hi:
                x1 = (k + 1) * ha
                out[k] = arb_ceil_nn_int(x1 * x1 * ex[k] * scale)
            else:
                x0 = k * ha
                out[k] = arb_floor_nn_int(x0 * x0 * ex[k + 1] * scale)
    else:
        for k in range(M):
            if want_hi:
                x1 = (k + 1) * ha
                s1 = x1 * x1
                out[k] = arb_ceil_nn_int(x1 * 120 * s1 / (10 + 3 * s1) * ex[k] * scale)
            else:
                x0 = k * ha
                s0 = x0 * x0
                out[k] = arb_floor_nn_int(x0 * 120 * s0 / (10 + 3 * s0) * ex[k + 1] * scale)
    return out


def verify_part3a():
    """Certify:
      1) s_0 = int r_12 |J_- h_0|^2 < 1/8  for h_0(rho) = pi^{-3/4} exp(-rho^2 / 2).
      2) d_G = int |G - G_0|^2 * 120 r_12^2 / (10 + 3 r_12^2) < 10/3
         for G = e_0 x e_0, G_0 = (1/12) [e_0(r1) exp(-b rho2^2) + e_0(r2) exp(-b rho1^2)],
         b = 3/20.
    """
    t0 = time.monotonic()
    ctx.prec = 64

    # 1) s_0 = I_dir - I_ex on R_q = 8, h = 1/2048, N = 16384.
    R_q = F(8)
    hq = F(1, 2048)
    Nq = 16384
    v_hi = _r_exp_ints(Nq, hq, F(-4), F(0), True)
    p_hi = _r_exp_ints(Nq, hq, F(0), F(-1), True)
    u_hi = _u_ints(2 * Nq, hq, F(0), "u", True)
    I_dir_box = _tri_int_fmpz(v_hi, p_hi, u_hi, hq)
    g_lo = _r_exp_ints(Nq, hq, F(-1), F(-1, 8), False)
    ue_lo = _u_ints(2 * Nq, hq, F(-1, 2), "u", False)
    I_ex_box = _tri_int_fmpz(g_lo, g_lo, ue_lo, hq)

    ctx.prec = 128
    pi = arb.pi()
    sqpi = pi.sqrt()
    I_dir_hi = (arb(64) / sqpi) * I_dir_box
    I_ex_lo = (arb(8) / sqpi) * I_ex_box
    # Tail of I_dir on max(|v|, |rho|) >= 8 (|rho - v| <= |rho| + |v|; e^{-rho^2} <= e^{-8 rho} for rho >= 8):
    # E[|rho|] = 2/sqrt(pi) < 2, E[|v|] = 3/4 < 1. I_ex is nonnegative so its tail is dropped.
    q0_tail = (
        arb(32) * (exp_tail_int(3, 4, R_q) + 2 * exp_tail_int(2, 4, R_q))
        + (arb(4) / sqpi) * (exp_tail_int(3, 8, R_q) + exp_tail_int(2, 8, R_q))
    ).upper()
    q0_ub = (I_dir_hi + q0_tail - I_ex_lo).upper()
    q0_cap = F(1, 8)
    require_lt(q0_ub, q2a(q0_cap), "s_0 < 1/8")

    # 2) d_G = I_GG - 4 c I_Gd + 2 c^2 (I_dd + I_ex) on R_G = 10, h = 1/512, N = 5120.
    ctx.prec = 64
    R_G = F(10)
    hg = F(1, 512)
    Ng = 5120
    b = F(3, 20)
    e2_hi = _r_exp_ints(Ng, hg, F(-2), F(0), True)
    w0_hi = _u_ints(2 * Ng, hg, F(0), "w", True)
    t_GG = _tri_int_fmpz(e2_hi, e2_hi, w0_hi, hg)
    vg_hi = _r_exp_ints(Ng, hg, F(-4), F(0), True)
    pb_hi = _r_exp_ints(Ng, hg, F(0), -2 * b, True)
    t_dd = _tri_int_fmpz(vg_hi, pb_hi, w0_hi, hg)
    gx_hi = _r_exp_ints(Ng, hg, F(-1), -b / 4, True)
    wbx_hi = _u_ints(2 * Ng, hg, -b, "w", True)
    t_ex = _tri_int_fmpz(gx_hi, gx_hi, wbx_hi, hg)
    gd1_lo = _r_exp_ints(Ng, hg, F(-2), b / 4, False)
    gd2_lo = _r_exp_ints(Ng, hg, F(-1), -b / 2, False)
    wb_lo = _u_ints(2 * Ng, hg, -b / 2, "w", False)
    t_Gd = _tri_int_fmpz(gd1_lo, gd2_lo, wb_lo, hg)

    ctx.prec = 128
    pi = arb.pi()
    sqpi = pi.sqrt()
    c = q2a(F(1, 12))
    I_GG_hi = arb(8) * t_GG
    I_dd_hi = arb(64) * pi * t_dd
    I_ex_hi = arb(8) * pi * t_ex
    I_Gd_lo = arb(8) * sqpi * t_Gd
    # Tails on max >= 10 (w(u^2) <= 40; I_Gd >= 0 so its tail is dropped):
    #   I_GG: 40 * 2 * int_{10}^inf 4 r^2 e^{-2r} dr.
    #   I_dd: ||e^{-b rho^2}||_2^2 = (pi/(2b))^{3/2}; for rho >= 10, 2b rho^2 = 3 rho^2/10 >= 3 rho.
    #   I_ex: e^{-b u^2} <= 1; for r >= 10, b r^2 / 4 >= 3 r / 8, so e^{-r - b r^2/4} <= e^{-11 r / 8}.
    #         (1/pi) * (4 pi)^2 = 16 pi.
    fb_norm2 = (pi / q2a(2 * b)) * (pi / q2a(2 * b)).sqrt()
    tail_GG = arb(320) * exp_tail_int(2, 2, R_G)
    tail_dd = arb(40) * (
        fb_norm2 * arb(32) * exp_tail_int(2, 4, R_G)
        + arb(4) * pi * exp_tail_int(2, 3, R_G)
    )
    tail_ex = arb(80) * arb(16) * pi * exp_tail_int(2, F(11, 8), R_G) * exp_tail_int(2, 1, 0)
    dG_tail = (tail_GG + 2 * c * c * (tail_dd + tail_ex)).upper()
    dG_ub = (I_GG_hi - 4 * c * I_Gd_lo + 2 * c * c * (I_dd_hi + I_ex_hi) + dG_tail).upper()
    dG_cap = F(10, 3)
    require_lt(dG_ub, q2a(dG_cap), "d_G < 10/3")

    _log_time(f"Part 3a: {time.monotonic() - t0:.2f}s")
    print(
        f"[Part 3a] PASS: d_G <= {dG_ub.str(6)} < 10/3 (N={Ng}, tail={dG_tail.str(3)}); "
        f"s_0 <= {q0_ub.str(6)} < 1/8 (N={Nq}, tail={q0_tail.str(3)})."
    )
    return dG_cap, q0_cap


# ---------------------------------------------------------------------------
# Part 3b: 1D enclosures of I_2(rho) and I_1(rho)
# ---------------------------------------------------------------------------

def _I2_tail_ub(r_lo):
    """For rho >= r_lo >= 2: I_2(rho) <= 1/rho^3 + 15/(2 rho^5) + 256 rho^2 e^{-2 rho}
    (strictly decreasing for rho >= 1).
    """
    r = r_lo if isinstance(r_lo, arb) else q2a(r_lo)
    return (arb(1) / (r ** 3) + q2a(F(15, 2)) / (r ** 5) + arb(256) * r * r * (-2 * r).exp()).upper()


def _unimodal_r2_exp_hi(c, r_lo, r_hi, c_peak):
    """Certified upper bound on r^2 * exp(-c * r) for r in [r_lo, r_hi] (c > 0, r_lo > 0).
    Peak is at r = 2/c with value c_peak = (2/c)^2 * exp(-2).
    """
    if c * r_hi <= 2:
        return (r_hi * r_hi * (-c * r_hi).exp()).upper()
    if c * r_lo >= 2:
        return (r_lo * r_lo * (-c * r_lo).exp()).upper()
    return c_peak


def compute_I1_I2_enclosures(grid_k):
    """Compute certified:
      I2_ub[j] >= sup_{I_j} I_2(rho),
      I1_pt[j] enclosing I_1(rho) on I_j,
      I1_uh_avg[j] enclosing (1/h_j) int_{I_j} I_1(rho) u_h(rho) drho,
    using:
      I_2(rho) = 32 rho^2 int_0^1 phi_2(t) (t^2 e^{-4 rho t} + t^{-3} e^{-4 rho / t}) dt,
      I_1(rho) = -32 int_0^inf v^2 e^{-4 v} phi_1(min(v/rho, rho/v)) dv.
    """
    t_start = time.monotonic()
    ctx.prec = 64
    t0 = F(1, 256)
    eps = F(1, 4096)
    t_pts = [t0 + (F(1, 16) - t0) * F(k, 30) for k in range(31)]
    t_pts += [F(1, 16) + (F(1, 4) - F(1, 16)) * F(k, 48) for k in range(1, 49)]
    t_pts += [F(1, 4) + (F(1, 2) - F(1, 4)) * F(k, 48) for k in range(1, 49)]
    t_pts += [F(1, 2) + (F(7, 8) - F(1, 2)) * F(k, 60) for k in range(1, 61)]
    for d in range(3, 12):
        s_hi = F(1, 1 << d)
        s_lo = F(1, 1 << (d + 1))
        for k in range(1, 7):
            t_pts.append(F(1) - (s_hi - (s_hi - s_lo) * F(k, 6)))
    check_partition(t_pts, t0, F(1) - eps, "t_pts")

    em2 = (-arb(2)).exp()
    t_data = []
    for i in range(len(t_pts) - 1):
        tl, th = t_pts[i], t_pts[i + 1]
        tla, tha = q2a(tl), q2a(th)
        p2_alt = (arb(4) * tha * tha / (3 * (arb(1) - tha * tha) ** 2)).upper()
        if th <= F(1, 16):
            p2_ub = p2_alt
        else:
            nsub_t = 32 if tl < F(1, 4) else 12
            p2_sub = None
            for s in range(nsub_t):
                sl = tl + (th - tl) * F(s, nsub_t)
                sh = tl + (th - tl) * F(s + 1, nsub_t)
                ti = iv(sl, sh)
                u0 = arb(1) - ti
                u1 = arb(1) + ti
                C = (arb(2) * (arb(1) + ti * ti)).sqrt()
                val = (C * (u1 * (C + u1) / (u0 * (C + u0))).log() / (2 * ti) - 2).upper()
                p2_sub = val if p2_sub is None else arb_max_upper(p2_sub, val)
            p2_ub = p2_alt if p2_alt < p2_sub else p2_sub
        it2 = q2a((th ** 3 - tl ** 3) / 3)
        itm3 = q2a((F(1) / (tl * tl) - F(1) / (th * th)) / 2)
        c_in = 4 * tla
        c_out = 4 / tha
        pk_in = (arb(4) * em2 / (c_in * c_in)).upper()
        pk_out = (arb(4) * em2 / (c_out * c_out)).upper()
        t_data.append((c_in, c_out, pk_in, pk_out, p2_ub * it2, p2_ub * itm3))

    t0a = q2a(t0)
    c_p2_0 = q2a(F(4, 3) / (F(1) - t0 * t0) ** 2)
    epsa = q2a(eps)
    t1a = q2a(F(1) - eps)
    log_tail = (epsa * ((arb(8) / epsa).log() + 1) / t1a).upper()
    t0_5 = q2a(t0 ** 5 / 5)

    def eval_i2_sub(rl, rh):
        rla, rha = q2a(rl), q2a(rh)
        i2 = arb(0)
        for c_in, c_out, pk_in, pk_out, w_in, w_out in t_data:
            i2 += w_in * _unimodal_r2_exp_hi(c_in, rla, rha, pk_in)
            i2 += w_out * _unimodal_r2_exp_hi(c_out, rla, rha, pk_out)
        i2 += c_p2_0 * rha * rha * (t0_5 + t0a * (-4 * rla / t0a).exp() / (4 * rla))
        i2 += rha * rha * log_tail * ((-4 * rla * t1a).exp() + (-4 * rla).exp() / (t1a ** 3))
        return (arb(32) * i2).upper()

    # Exact-integer monotone lookup table for I_1 on (0, 6):
    # phi_1(t) = (1 + t^2) atan(t) / t - 1 is strictly increasing on [0, 1] (phi_1(0)=0, phi_1(1)=pi/2-1).
    I1_BITS = 40
    sc1 = arb(1 << I1_BITS)
    M_t = 4096
    P1_lo = [0] * (M_t + 1)
    P1_hi = [0] * (M_t + 1)
    for m_idx in range(1, M_t + 1):
        ta = arb(m_idx) / arb(M_t)
        pv = ((arb(1) + ta * ta) * ta.atan() / ta - 1) * sc1
        P1_lo[m_idx] = arb_floor_nn_int(pv)
        P1_hi[m_idx] = arb_ceil_nn_int(pv)
    D_v = 512  # v-grid step 1/512 on [0, 6]
    R_v = 6
    N_v = R_v * D_v
    V_lo = [0] * N_v
    V_hi = [0] * N_v
    ctx.prec = 96
    for k in range(N_v):
        vw = arb(32) * exp_seg_int(2, 4, F(k, D_v), F(k + 1, D_v)) * sc1
        V_lo[k] = arb_floor_nn_int(vw)
        V_hi[k] = arb_ceil_nn_int(vw)
    i1_v_tail = (arb(32) * exp_tail_int(2, 4, R_v)).upper()
    inv_sc2 = arb(1) / arb(1 << (2 * I1_BITS))
    c_uh = arb(2) / arb.pi().sqrt().sqrt()
    ctx.prec = 64

    def eval_i1_int(r0, r1):
        # Enclose I_1(rho) for rho in [r0/D_v, r1/D_v], 0 < r0 < r1 integers.
        sl = 0
        sh = 0
        # v <= rho: k + 1 <= r0
        k_a = min(r0, N_v)
        for k in range(k_a):
            sl += V_lo[k] * P1_lo[(k * M_t) // r1]
            sh += V_hi[k] * P1_hi[((k + 1) * M_t + r0 - 1) // r0]
        # overlap: r0 <= k < r1
        k_b = min(r1, N_v)
        p1_top = P1_hi[M_t]
        for k in range(k_a, k_b):
            il1 = (k * M_t) // r1
            il2 = (r0 * M_t) // (k + 1)
            sl += V_lo[k] * P1_lo[il1 if il1 < il2 else il2]
            sh += V_hi[k] * p1_top
        # v >= rho: k >= r1
        for k in range(k_b, N_v):
            sl += V_lo[k] * P1_lo[(r0 * M_t) // (k + 1)]
            sh += V_hi[k] * P1_hi[(r1 * M_t + k - 1) // k]
        return (-(arb(sh) * inv_sc2 + i1_v_tail)).lower(), (-(arb(sl) * inv_sc2)).upper()

    m_k = len(grid_k) - 1
    I2_ub = [arb(0)] * m_k
    I1_pt = [arb(0)] * m_k
    I1_uh_avg = [arb(0)] * m_k
    for j in range(m_k):
        lo, hi = grid_k[j], grid_k[j + 1]
        hj = q2a(hi - lo)
        if j == 0:
            I2_ub[0] = q2a(12 * hi + 1152 * hi * hi).upper()
            i1_b = q2a(8 * hi * hi + F(32, 5) * hi ** 3)
            I1_pt[0] = iv(-i1_b, arb(0))
            uh_seg = c_uh * (arb(1) - (-q2a(hi * hi / 2)).exp())
            I1_uh_avg[0] = I1_pt[0] * uh_seg / hj
            continue
        if lo >= 12:
            I2_ub[j] = _I2_tail_ub(lo)
        else:
            nsub2 = 4 if lo < 2 else 2
            u2 = None
            for s in range(nsub2):
                sl = lo + (hi - lo) * F(s, nsub2)
                sh = lo + (hi - lo) * F(s + 1, nsub2)
                a2 = eval_i2_sub(sl, sh)
                u2 = a2 if u2 is None else arb_max_upper(u2, a2)
            I2_ub[j] = u2
        if lo >= 6:
            I1_pt[j] = iv(F(-1), F(0))
            uh_seg = c_uh * ((-q2a(lo * lo / 2)).exp() - (-q2a(hi * hi / 2)).exp())
            I1_uh_avg[j] = I1_pt[j] * uh_seg / hj
        else:
            r_lo_q = lo * D_v
            r_hi_q = hi * D_v
            require(r_lo_q.denominator == 1 and r_hi_q.denominator == 1, "I1 grid alignment")
            r_lo_i, r_hi_i = r_lo_q.numerator, r_hi_q.numerator
            step = 1 if lo < 2 else (2 if lo < 4 else 8)
            l1 = None
            h1 = None
            avg_lo = arb(0)
            avg_hi = arb(0)
            cur = r_lo_i
            while cur < r_hi_i:
                nxt = min(cur + step, r_hi_i)
                sl1, sh1 = eval_i1_int(cur, nxt)
                l1 = sl1 if l1 is None else arb_min_lower(l1, sl1)
                h1 = sh1 if h1 is None else arb_max_upper(h1, sh1)
                sl_q, sh_q = F(cur, D_v), F(nxt, D_v)
                uh_seg = c_uh * ((-q2a(sl_q * sl_q / 2)).exp() - (-q2a(sh_q * sh_q / 2)).exp())
                avg_lo += sl1 * uh_seg
                avg_hi += sh1 * uh_seg
                cur = nxt
            I1_pt[j] = iv(l1, h1)
            I1_uh_avg[j] = iv((avg_lo / hj).lower(), (avg_hi / hj).upper())
    _log_time(f"Part 3b: {time.monotonic() - t_start:.2f}s")
    return I2_ub, I1_pt, I1_uh_avg


# ---------------------------------------------------------------------------
# Part 3c: s = r_1 + r_2 enclosures of K_{tot,L} and K_{Ug,0}
# ---------------------------------------------------------------------------

def _slo_bounds(a0, a1, b0, b1):
    """Exact (min, max) of s_lo(a, b) = max(2|a - b|, 2(a + b)/3) on [a0, a1] x [b0, b1]."""
    # By symmetry, if a1 <= b0 swap; if a0 == b0 and a1 == b1 (diagonal), handle directly.
    if a0 == b0 and a1 == b1:
        return F(4, 3) * a0, max(2 * (a1 - a0), F(4, 3) * a1)
    if a1 <= b0:
        a0, a1, b0, b1 = b0, b1, a0, a1
    if a0 >= b1:
        b_star = min(max(a0 / 2, b0), b1)
        return max(2 * (a0 - b_star), F(2, 3) * (a0 + b_star)), max(2 * (a1 - b0), F(2, 3) * (a1 + b1))
    # General overlapping rectangle: s_lo is convex and piecewise linear; safe exact min via
    # splitting along a = b (or checking 2(a+b)/3 >= 2(a0+b0)/3 and max at corners).
    # Actually, on [a0, a1] x [b0, b1], s_lo >= 2(a0+b0)/3; also check vertices of {a>=b} and {b>=a}.
    c_lo = max(a0, b0)
    # On {a >= b}: min at a = a0 (if a0 >= b0) or along a = b (at c_lo, c_lo).
    cands = [F(4, 3) * c_lo]
    if a0 >= b0:
        bs = min(max(a0 / 2, b0), min(b1, a0))
        cands.append(max(2 * (a0 - bs), F(2, 3) * (a0 + bs)))
    if b0 >= a0:
        as_ = min(max(b0 / 2, a0), min(a1, b0))
        cands.append(max(2 * (b0 - as_), F(2, 3) * (b0 + as_)))
    slo_max = max(2 * abs(a1 - b0), 2 * abs(b1 - a0), F(2, 3) * (a1 + b1))
    return min(cands), slo_max


def _Ktot_analytic_ub(a0, a1, b0, b1):
    """Upper bound on |K_{tot,L}(a, b)| and K_{tot,abs}(a, b) on [a0, a1] x [b0, b1],
    using r_1 + r_2 >= s_lo(a, b) = max(2|a - b|, 2(a + b)/3).
    """
    dec, _ = _slo_bounds(a0, a1, b0, b1)
    poly = 3 * a1 * b1 + 2 * min(2 * a1, b1) + 2 * min(a1, 2 * b1)
    return (q2a(F(128, 27) * poly) * (-q2a(dec)).exp()).upper()


def _KUg_analytic_ub(a0, a1, b0, b1):
    """Upper bound on |K_{Ug,0}(a, b)| on [a0, a1] x [b0, b1]."""
    dec, _ = _slo_bounds(a0, a1, b0, b1)
    poly = (a1 + 2 * b1) * min(2 * a1, b1)
    return (q2a(F(128, 27) * poly) * (-q2a(dec)).exp()).upper()


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def _lcm_denoms(qs):
    s = 1
    for q in qs:
        dn = q.denominator
        if s % dn:
            s = (s // _gcd(s, dn)) * dn
    return s


def _rect_poly_area2_int(ia0, ia1, ib0, ib1, id_, iul, iuh):
    """Return 2 * area (exact int) of {(a, b) in [ia0, ia1] x [ib0, ib1] :
    |a - b| <= id_, iul <= a + b <= iuh}, assuming id_, iul, iuh are EVEN integers
    so that all 12 pairwise intersections of the 6 boundary lines are exact integers.
    """
    if id_ <= 0 or iul >= iuh:
        return 0
    if ia1 + ib1 <= iul or ia0 + ib0 >= iuh or ia0 - ib1 >= id_ or ib0 - ia1 >= id_:
        return 0
    if ia0 + ib0 >= iul and ia1 + ib1 <= iuh and ia1 - ib0 <= id_ and ib1 - ia0 <= id_:
        return 2 * (ia1 - ia0) * (ib1 - ib0)
    # Candidate breakpoints in (ia0, ia1) where any two of the 6 lines
    # b0, a-d, u_lo-a, b1, a+d, u_hi-a (slopes in {-1, 0, +1}) meet.
    pts = [ia0, ia1]
    for x in (
        ib0 + id_, iul - ib0, (iul + id_) >> 1,
        ib1 - id_, iuh - ib1, (iuh - id_) >> 1,
        ib0 - id_, iuh - ib0, ib1 + id_, iul - ib1,
        (iuh + id_) >> 1, (iul - id_) >> 1,
    ):
        if ia0 < x < ia1:
            pts.append(x)
    pts.sort()
    area2 = 0
    prev_a = pts[0]
    prev_h = min(ib1, prev_a + id_, iuh - prev_a) - max(ib0, prev_a - id_, iul - prev_a)
    if prev_h < 0:
        prev_h = 0
    for cur_a in pts[1:]:
        if cur_a == prev_a:
            continue
        cur_h = min(ib1, cur_a + id_, iuh - cur_a) - max(ib0, cur_a - id_, iul - cur_a)
        if cur_h < 0:
            cur_h = 0
        area2 += (prev_h + cur_h) * (cur_a - prev_a)
        prev_a = cur_a
        prev_h = cur_h
    return area2


def _rect_poly_area(a0, a1, b0, b1, d, u_lo, u_hi):
    """Exact Fraction area of {(a, b) in [a0, a1] x [b0, b1] : |a - b| <= d, u_lo <= a + b <= u_hi}.
    For fixed a, b in [L(a), U(a)] where L(a) = max(b0, a - d, u_lo - a),
    U(a) = min(b1, a + d, u_hi - a). Computed in exact scaled integer arithmetic.
    """
    S = 2 * _lcm_denoms((a0, a1, b0, b1, d, u_lo, u_hi))
    a2 = _rect_poly_area2_int(
        a0.numerator * (S // a0.denominator),
        a1.numerator * (S // a1.denominator),
        b0.numerator * (S // b0.denominator),
        b1.numerator * (S // b1.denominator),
        d.numerator * (S // d.denominator),
        u_lo.numerator * (S // u_lo.denominator),
        u_hi.numerator * (S // u_hi.denominator),
    )
    return F(a2, 2 * S * S)


def _s_moments(sp_q, sq_q, nsub):
    """Certified moments w_k = int_{sp}^{sq} s^k e^{-s} ds for k in {0, 1, 2, -1, -2, -3}.
    k in {0, 1, 2} are exact in exp; k in {-1, -2, -3} use Hermite-Hadamard (midpoint <= int <= trap)
    since f_k(s) = e^{-s} s^{-k} is strictly convex on (0, inf):
      f_k''(s) = e^{-s} s^{-k} (1 + 2k/s + k(k+1)/s^2) > 0.
    """
    sp, sq = q2a(sp_q), q2a(sq_q)
    ep, eq = (-sp).exp(), (-sq).exp()
    w0 = ep - eq
    w1 = (sp + 1) * ep - (sq + 1) * eq
    w2 = (sp * sp + 2 * sp + 2) * ep - (sq * sq + 2 * sq + 2) * eq
    h = (sq - sp) / nsub
    l1 = arb(0); l2 = arb(0); l3 = arb(0)
    u1 = arb(0); u2 = arb(0); u3 = arb(0)
    p1 = ep / sp; p2 = p1 / sp; p3 = p2 / sp
    for k in range(nsub):
        xm = sp + (2 * k + 1) * h / 2
        xc = sp + (k + 1) * h
        em = (-xm).exp()
        m1 = em / xm; m2 = m1 / xm; m3 = m2 / xm
        l1 += m1; l2 += m2; l3 += m3
        ec = (-xc).exp()
        c1 = ec / xc; c2 = c1 / xc; c3 = c2 / xc
        u1 += p1 + c1; u2 += p2 + c2; u3 += p3 + c3
        p1, p2, p3 = c1, c2, c3
    wm1 = iv(l1 * h, u1 * h / 2)
    wm2 = iv(l2 * h, u2 * h / 2)
    wm3 = iv(l3 * h, u3 * h / 2)
    return (sp_q, sq_q, sp_q * sp_q, sq_q * sq_q, sp, sq, sp * sp, sq * sq,
            w0, w1, w2, wm1, wm2, wm3)


def _build_s_table(s_grid):
    """Precompute certified s-slice moments on s_grid (s_grid[0] > 0)."""
    old = ctx.prec
    ctx.prec = 128
    rows = [_s_moments(s_grid[i], s_grid[i + 1], 32) for i in range(len(s_grid) - 1)]
    ctx.prec = old
    return rows


def _mul_iv(a_lo, a_hi, b_lo, b_hi):
    """Exact (lo, hi) for x*y with x in [a_lo, a_hi], y in [b_lo, b_hi] (arb endpoints)."""
    p1 = a_lo * b_lo
    p2 = a_lo * b_hi
    p3 = a_hi * b_lo
    p4 = a_hi * b_hi
    u = p1.union(p2).union(p3).union(p4)
    return u.lower(), u.upper()


def _unif_moments(a0, a1):
    """Exact uniform moments (E[a^{-1}], E[a], E[a^2], E[a^3], E[a^4]) on [a0, a1], a0 > 0."""
    h = a1 - a0
    em1 = (q2a(a1) / q2a(a0)).log() / q2a(h)
    e1 = q2a((a0 + a1) / 2)
    e2 = q2a((a0 * a0 + a0 * a1 + a1 * a1) / 3)
    e3 = q2a((a1 ** 4 - a0 ** 4) / (4 * h))
    e4 = q2a((a1 ** 5 - a0 ** 5) / (5 * h))
    return (em1, e1, e2, e3, e4)


def _uh_moments(b0, b1, c_uh):
    """Exact (U_k, E_h[b^2], E_h[b^4], uh_lo, uh_hi) for weight u_h(b) = c_uh b e^{-b^2/2} on [b0, b1]."""
    old = ctx.prec
    ctx.prec = 128
    b0a, b1a = q2a(b0), q2a(b1)
    s0, s1 = b0a * b0a, b1a * b1a
    e0, e1 = (-s0 / 2).exp(), (-s1 / 2).exp()
    i1 = e0 - e1
    i3 = (s0 + 2) * e0 - (s1 + 2) * e1
    i5 = (s0 * s0 + 4 * s0 + 8) * e0 - (s1 * s1 + 4 * s1 + 8) * e1
    U_k = c_uh * i1
    eb2 = i3 / i1
    eb4 = i5 / i1
    uiv = _uh_enclose(b0, b1, c_uh)
    ctx.prec = old
    return (U_k, eb2, eb4, uiv.lower().nonnegative_part(), uiv.upper())


def _enclose_Ktot_cell_s(a0, a1, b0, b1, s_grid, s_rows, diag=False, amom=None, bmom=None):
    """Using s = r_1 + r_2, return for I_j x I_k = [a0, a1] x [b0, b1] (a0 >= b1 or diag, b0 > 0):
      - (k0_avg_lo, k0_avg_hi), (k0_pt_lo, k0_pt_hi)
      - (k1_avg_lo, k1_avg_hi), (k1_pt_lo, k1_pt_hi)
      - (k2_avg_lo, k2_avg_hi), (k2_pt_lo, k2_pt_hi)
      - kabs_ub >= sup_{I_j x I_k} (16/3) int_{s_lo}^{s_hi} e^{-s} |g(s; a, b)| ds.
    Uses O(h^2 + ds^2) Jensen/secant for K_0 and Popoviciu covariance for K_1 on full slices,
    and subdivided exact-area fractions on partial slices.
    """
    slo_min, slo_max = _slo_bounds(a0, a1, b0, b1)
    require(slo_min >= s_grid[0], f"slo_min {slo_min} < s_grid[0]")
    shi_min = 2 * (a0 + b0)
    shi_max = 2 * (a1 + b1)

    if amom is None:
        amom = _unif_moments(a0, a1)
    if bmom is None:
        bmom = _unif_moments(b0, b1)
    eam1, ea1, ea2, ea3, ea4 = amom
    ebm1, eb1, eb2, eb3, eb4 = bmom

    P_lo = q2a(a0 * a0 + b0 * b0)
    P_hi = q2a(a1 * a1 + b1 * b1)
    P_avg = ea2 + eb2
    D2_avg = q2a(F(16, 9)) * (ea4 - 2 * ea2 * eb2 + eb4)
    # Exact moments for E[mu] = ((9/2) s^2 E[1/(ab)] + 8 s^{-2} E[(a^2-b^2)^2/(ab)] - 20 E[P/(ab)]) / 32
    e_inv_ab = eam1 * ebm1
    e_d2_ab = ea3 * ebm1 - 2 * ea1 * eb1 + eam1 * eb3
    e_P_ab = ea1 * ebm1 + eam1 * eb1

    D_lo_q = F(0) if diag else F(4, 3) * (a0 * a0 - b1 * b1)
    D_hi_q = F(4, 3) * (a1 * a1 - b0 * b0)
    D_lo = q2a(D_lo_q)
    D2_lo = D_lo * D_lo
    D2_hi = q2a(D_hi_q * D_hi_q)
    ab32_lo = q2a(32 * a0 * b0)
    ab32_hi = q2a(32 * a1 * b1)

    c43 = q2a(F(4, 3))
    c512 = q2a(F(5, 12))
    c18 = q2a(F(1, 8))
    c92 = q2a(F(9, 2))
    c32 = q2a(F(3, 2))
    half = q2a(F(1, 2))
    c163 = q2a(F(16, 3))
    zero = arb(0)
    one = arb(1)
    m_one = arb(-1)

    k0a_l = zero; k0a_h = zero; k0p_l = zero; k0p_h = zero
    k1a_l = zero; k1a_h = zero; k1p_l = zero; k1p_h = zero
    k2a_l = zero; k2a_h = zero; k2p_l = zero; k2p_h = zero
    ka = zero

    s_cut = min(shi_max, slo_min + 9)
    i0 = max(0, bisect.bisect_right(s_grid, slo_min) - 1)
    i1 = min(len(s_rows), bisect.bisect_left(s_grid, s_cut))
    actual_end = slo_min
    n_part = 4 if slo_min < 8 else 1

    for i in range(i0, i1):
        row = s_rows[i]
        sp_q, sq_q = row[0], row[1]
        if sq_q <= slo_min:
            continue
        if sp_q >= s_cut:
            break
        if sp_q < slo_min or sq_q > s_cut:
            nsp = max(sp_q, slo_min)
            nsq = min(sq_q, s_cut)
            row = _s_moments(nsp, nsq, 8)
        sp_q, sq_q, sp2_q, sq2_q, sp, sq, sp2, sq2, w0, w1, w2, wm1, wm2, wm3 = row
        require(sp_q == actual_end, f"s_grid gap at {actual_end} != {sp_q}")
        actual_end = sq_q

        q_lo = (sp2 + D2_lo / sp2) if sp2_q >= D_lo_q else (2 * D_lo)
        q_hi = (sq2 + D2_hi / sq2) if sq2_q >= D_hi_q else (2 * sq2)

        r12_lo = (P_lo - c18 * q_hi).nonnegative_part().sqrt().lower()
        r12_hi = (P_hi - c18 * q_lo).nonnegative_part().sqrt().upper()
        if r12_hi > sq:
            r12_hi = sq.upper()

        rs_lo = r12_lo / sq
        rs_hi = r12_hi / sp
        if rs_hi > one:
            rs_hi = one
        g_lo = (c43 - c512 * sq + P_lo / (3 * sq) - rs_hi).lower()
        g_hi = (c43 - c512 * sp + P_hi / (3 * sp) - rs_lo).upper()
        ka += w0 * abs(g_lo).union(abs(g_hi)).upper()

        nl = (c92 * q_lo - 20 * P_hi).lower()
        nh = (c92 * q_hi - 20 * P_lo).upper()
        mu_l = (nl / (ab32_lo if nl < 0 else ab32_hi)).lower()
        mu_h = (nh / (ab32_lo if nh > 0 else ab32_hi)).upper()
        if mu_l < m_one:
            mu_l = m_one
        if mu_h > one:
            mu_h = one
        if mu_l >= 0:
            m2_l, m2_h = mu_l * mu_l, mu_h * mu_h
        elif mu_h <= 0:
            m2_l, m2_h = mu_h * mu_h, mu_l * mu_l
        else:
            m2_l = zero
            m2_h = (mu_l * mu_l).union(mu_h * mu_h).upper()
        p2_l = (c32 * m2_l - half).lower()
        p2_h = (c32 * m2_h - half).upper()

        gm1_l, gm1_h = _mul_iv(g_lo, g_hi, mu_l, mu_h)
        gm2_l, gm2_h = _mul_iv(g_lo, g_hi, p2_l, p2_h)

        if sp_q >= slo_max and sq_q <= shi_min:
            base = c43 * w0 - c512 * w1
            # Pointwise K_0:
            k0p_l += base + (P_lo / 3 - r12_hi) * wm1
            k0p_h += base + (P_hi / 3 - r12_lo) * wm1
            # O(h^2 + ds^2) cell-average K_0 under dnu_1 = (da/ha)(db/hb)(e^{-s}/s ds / wm1):
            ex1 = (P_avg - c18 * (w1 + D2_avg * wm3) / wm1).nonnegative_part()
            er_hi = ex1.sqrt().upper()
            if er_hi > r12_hi:
                er_hi = r12_hi
            rsum = r12_lo + r12_hi
            if rsum > 0:
                er_lo = ((r12_lo * r12_hi + ex1.lower()) / rsum).lower()
                if er_lo < r12_lo:
                    er_lo = r12_lo
            else:
                er_lo = zero
            ig_lo = (base + (P_avg / 3 - er_hi) * wm1).lower()
            ig_hi = (base + (P_avg / 3 - er_lo) * wm1).upper()
            k0a_l += ig_lo
            k0a_h += ig_hi
            # O(h^2 + ds^2) cell-average K_1 under dnu_0 = (da/ha)(db/hb)(e^{-s} ds / w0):
            # |Cov(g, mu)| <= ((g_hi - g_lo)/2) * ((mu_h - mu_l)/2).
            emu = (c92 * w2 * e_inv_ab + 8 * wm2 * e_d2_ab) / (32 * w0) - q2a(F(5, 8)) * e_P_ab
            emu_l = emu.lower()
            emu_h = emu.upper()
            if emu_l < mu_l:
                emu_l = mu_l
            if emu_h > mu_h:
                emu_h = mu_h
            pr_l, pr_h = _mul_iv(ig_lo, ig_hi, emu_l, emu_h)
            cov1 = (w0 * (g_hi - g_lo) * (mu_h - mu_l) / 4).upper()
            k1a_l += pr_l - cov1
            k1a_h += pr_h + cov1
            k1p_l += w0 * gm1_l; k1p_h += w0 * gm1_h
            k2p_l += w0 * gm2_l; k2p_h += w0 * gm2_h
            k2a_l += w0 * gm2_l; k2a_h += w0 * gm2_h
        else:
            if g_lo < 0:
                k0p_l += w0 * g_lo
            if g_hi > 0:
                k0p_h += w0 * g_hi
            if gm1_l < 0:
                k1p_l += w0 * gm1_l
            if gm1_h > 0:
                k1p_h += w0 * gm1_h
            if gm2_l < 0:
                k2p_l += w0 * gm2_l
            if gm2_h > 0:
                k2p_h += w0 * gm2_h
            # Subdivide partial slice for tight active-area fraction bounds (exact scaled ints).
            ds_q = (sq_q - sp_q) / n_part
            S = 4 * _lcm_denoms((a0, a1, b0, b1, sp_q, ds_q))
            ia0 = a0.numerator * (S // a0.denominator)
            ia1 = a1.numerator * (S // a1.denominator)
            ib0 = b0.numerator * (S // b0.denominator)
            ib1 = b1.numerator * (S // b1.denominator)
            itp = sp_q.numerator * (S // sp_q.denominator)
            ids = ds_q.numerator * (S // ds_q.denominator)
            full2 = 2 * (ia1 - ia0) * (ib1 - ib0)
            inv_full2 = one / arb(full2)
            ep = (-sp).exp()
            ed = (-q2a(ds_q)).exp()
            for _ in range(n_part):
                itq = itp + ids
                eq = ep * ed
                dw = ep - eq
                hp = itp >> 1
                hq = itq >> 1
                a2l = _rect_poly_area2_int(ia0, ia1, ib0, ib1, hp, hq, 3 * hp)
                if a2l == full2:
                    f_lo = one; f_hi = one
                else:
                    a2h = _rect_poly_area2_int(ia0, ia1, ib0, ib1, hq, hp, 3 * hq)
                    f_lo = arb(a2l) * inv_full2
                    f_hi = one if a2h == full2 else arb(a2h) * inv_full2
                t0l, t0h = _mul_iv(f_lo, f_hi, g_lo, g_hi)
                t1l, t1h = _mul_iv(f_lo, f_hi, gm1_l, gm1_h)
                t2l, t2h = _mul_iv(f_lo, f_hi, gm2_l, gm2_h)
                k0a_l += dw * t0l; k0a_h += dw * t0h
                k1a_l += dw * t1l; k1a_h += dw * t1h
                k2a_l += dw * t2l; k2a_h += dw * t2h
                itp = itq
                ep = eq

    require(actual_end == s_cut, f"s_grid did not cover [{slo_min}, {s_cut}] (end={actual_end})")

    if s_cut < shi_max:
        sc = q2a(s_cut)
        ec = (-sc).exp()
        t_ub = ((q2a(F(7, 3)) + P_hi / (3 * sc)) * ec + c512 * (sc + 1) * ec).upper()
        k0a_l -= t_ub; k0a_h += t_ub; k0p_l -= t_ub; k0p_h += t_ub
        k1a_l -= t_ub; k1a_h += t_ub; k1p_l -= t_ub; k1p_h += t_ub
        k2a_l -= t_ub; k2a_h += t_ub; k2p_l -= t_ub; k2p_h += t_ub
        ka += t_ub

    def fin(lo, hi):
        return (c163 * lo).lower(), (c163 * hi).upper()

    return (
        fin(k0a_l, k0a_h), fin(k0p_l, k0p_h),
        fin(k1a_l, k1a_h), fin(k1p_l, k1p_h),
        fin(k2a_l, k2a_h), fin(k2p_l, k2p_h),
        (c163 * ka).upper(),
    )


def _enclose_KUg_cell_s(a0, a1, b0, b1, s_grid, s_rows, amom, bmom):
    """Using s = r_1 + r_2, return ((avg_lo, avg_hi), (pt_lo, pt_hi)) for K_{Ug,0}(a, b)
    on [a0, a1] x [b0, b1] (a0, b0 > 0), where avg is the (da/ha) * (u_h(b) db / U_k)-weighted
    average, enclosed to O(h^2 + ds^2) via Jensen/secant and Popoviciu covariance on full slices.
    """
    slo_min, slo_max = _slo_bounds(a0, a1, b0, b1)
    require(slo_min >= s_grid[0], f"KUg slo_min {slo_min} < s_grid[0]")
    shi_min = 2 * (a0 + b0)
    shi_max = 2 * (a1 + b1)
    _, _, ea2, _, ea4 = amom
    U_k, eb2, eb4, uh_lo, uh_hi = bmom
    ha_Uk = q2a(a1 - a0) * U_k

    P_lo = q2a(a0 * a0 + b0 * b0)
    P_hi = q2a(a1 * a1 + b1 * b1)
    P_avg = ea2 + eb2
    D_avg = q2a(F(4, 3)) * (ea2 - eb2)
    D2_avg = q2a(F(16, 9)) * (ea4 - 2 * ea2 * eb2 + eb4)

    Ds_lo_q = F(4, 3) * (a0 * a0 - b1 * b1)
    Ds_hi_q = F(4, 3) * (a1 * a1 - b0 * b0)
    if Ds_lo_q >= 0:
        Da_lo_q, Da_hi_q = Ds_lo_q, Ds_hi_q
    elif Ds_hi_q <= 0:
        Da_lo_q, Da_hi_q = -Ds_hi_q, -Ds_lo_q
    else:
        Da_lo_q, Da_hi_q = F(0), max(-Ds_lo_q, Ds_hi_q)
    Ds_lo = q2a(Ds_lo_q); Ds_hi = q2a(Ds_hi_q)
    Da_lo = q2a(Da_lo_q)
    D2_lo = Da_lo * Da_lo
    D2_hi = q2a(Da_hi_q * Da_hi_q)
    c18 = q2a(F(1, 8))
    c14 = q2a(F(1, 4))
    half = q2a(F(1, 2))
    c163 = q2a(F(16, 3))
    zero = arb(0); one = arb(1)

    s_cut = min(shi_max, slo_min + 10)
    i0 = max(0, bisect.bisect_right(s_grid, slo_min) - 1)
    i1 = min(len(s_rows), bisect.bisect_left(s_grid, s_cut))
    actual_end = slo_min
    n_part = 8 if slo_min < 6 else 2
    ka_l = zero; ka_h = zero
    kp_l = zero; kp_h = zero
    for i in range(i0, i1):
        row = s_rows[i]
        sp_q, sq_q = row[0], row[1]
        if sq_q <= slo_min:
            continue
        if sp_q >= s_cut:
            break
        if sp_q < slo_min or sq_q > s_cut:
            row = _s_moments(max(sp_q, slo_min), min(sq_q, s_cut), 8)
        sp_q, sq_q, sp2_q, sq2_q, sp, sq, sp2, sq2, w0, w1, w2, _, wm2, wm3 = row
        require(sp_q == actual_end, f"KUg s_grid gap at {actual_end} != {sp_q}")
        actual_end = sq_q

        q_lo = (sp2 + D2_lo / sp2) if sp2_q >= Da_lo_q else (2 * Da_lo)
        q_hi = (sq2 + D2_hi / sq2) if sq2_q >= Da_hi_q else (2 * sq2)
        r12_lo = (P_lo - c18 * q_hi).nonnegative_part().sqrt().lower()
        r12_hi = (P_hi - c18 * q_lo).nonnegative_part().sqrt().upper()
        if r12_hi > sq:
            r12_hi = sq.upper()

        t1_lo = (c14 * (sp - D2_hi / (sp2 * sp))).lower().nonnegative_part()
        t1_hi = (c14 * (sq - D2_lo / (sq2 * sq))).upper()

        ds2_lo = Ds_lo / (sp2 if Ds_lo_q < 0 else sq2)
        ds2_hi = Ds_hi / (sp2 if Ds_hi_q > 0 else sq2)
        al_lo = (half * (one - ds2_hi)).lower().nonnegative_part()
        al_hi = (half * (one - ds2_lo)).upper()
        if al_hi > one:
            al_hi = one

        f_lo = (t1_lo - al_hi * r12_hi).lower()
        f_hi = (t1_hi - al_lo * r12_lo).upper()
        if sp_q >= slo_max and sq_q <= shi_min:
            kp_l += w0 * f_lo
            kp_h += w0 * f_hi
            # O(h^2 + ds^2) average under dnu_h = (da/ha)(u_h(b) db / U_k)(e^{-s} ds / w0):
            exh = (P_avg - c18 * (w2 + D2_avg * wm2) / w0).nonnegative_part()
            er_hi = exh.sqrt().upper()
            if er_hi > r12_hi:
                er_hi = r12_hi
            rsum = r12_lo + r12_hi
            if rsum > 0:
                er_lo = ((r12_lo * r12_hi + exh.lower()) / rsum).lower()
                if er_lo < r12_lo:
                    er_lo = r12_lo
            else:
                er_lo = zero
            eal = half * (one - D_avg * wm2 / w0)
            eal_l = eal.lower()
            eal_h = eal.upper()
            if eal_l < al_lo:
                eal_l = al_lo
            if eal_h > al_hi:
                eal_h = al_hi
            it1 = c14 * (w1 - D2_avg * wm3)
            cov_u = (w0 * (al_hi - al_lo) * (r12_hi - r12_lo) / 4).upper()
            ka_l += it1 - w0 * eal_h * er_hi - cov_u
            ka_h += it1 - w0 * eal_l * er_lo + cov_u
        else:
            if f_lo < 0:
                kp_l += w0 * f_lo
            if f_hi > 0:
                kp_h += w0 * f_hi
            ds_q = (sq_q - sp_q) / n_part
            S = 4 * _lcm_denoms((a0, a1, b0, b1, sp_q, ds_q))
            ia0 = a0.numerator * (S // a0.denominator)
            ia1 = a1.numerator * (S // a1.denominator)
            ib0 = b0.numerator * (S // b0.denominator)
            ib1 = b1.numerator * (S // b1.denominator)
            itp = sp_q.numerator * (S // sp_q.denominator)
            ids = ds_q.numerator * (S // ds_q.denominator)
            full2 = 2 * (ia1 - ia0) * (ib1 - ib0)
            inv_den = one / (arb(2 * S * S) * ha_Uk)
            ep = (-sp).exp()
            ed = (-q2a(ds_q)).exp()
            for _ in range(n_part):
                itq = itp + ids
                eq = ep * ed
                dw = ep - eq
                hp = itp >> 1
                hq = itq >> 1
                a2l = _rect_poly_area2_int(ia0, ia1, ib0, ib1, hp, hq, 3 * hp)
                if a2l == full2:
                    pl = one; ph = one
                else:
                    a2h = _rect_poly_area2_int(ia0, ia1, ib0, ib1, hq, hp, 3 * hq)
                    pl = (uh_lo * arb(a2l) * inv_den).lower()
                    if a2h == full2:
                        ph = one
                    else:
                        ph = (uh_hi * arb(a2h) * inv_den).upper()
                        if ph > one:
                            ph = one
                tl, th = _mul_iv(pl, ph, f_lo, f_hi)
                ka_l += dw * tl
                ka_h += dw * th
                itp = itq
                ep = eq

    require(actual_end == s_cut, f"s_grid did not cover KUg [{slo_min}, {s_cut}]")
    if s_cut < shi_max:
        sc = q2a(s_cut)
        t_ub = ((sc + 1) * (-sc).exp()).upper()
        ka_l -= t_ub; ka_h += t_ub
        kp_l -= t_ub; kp_h += t_ub
    return ((c163 * ka_l).lower(), (c163 * ka_h).upper()), ((c163 * kp_l).lower(), (c163 * kp_h).upper())


def _uh_enclose(lo, hi, c_uh):
    """Exact enclosure of u_h(r) = c_uh * r * exp(-r^2/2) on [lo, hi] (peak at r = 1)."""
    def pt(q):
        x = q2a(q)
        return c_uh * x * (-x * x / 2).exp()
    if hi <= 1 or lo >= 1:
        return pt(lo).union(pt(hi))
    return pt(lo).union(pt(hi)).union(pt(F(1)))


def verify_part3():
    dG_cap, q0_cap = verify_part3a()

    ctx.prec = 96
    # Graded grid on [0, R_K = 28] + coarse tail [28, R_V = 1200].
    grid_k = [F(0), F(1, 32), F(1, 16)]
    grid_k += [F(1, 16) + F(k, 16) for k in range(1, 64)]  # to 4 (step 1/16)
    grid_k += [F(4) + F(k, 8) for k in range(1, 25)]       # to 7 (step 1/8)
    grid_k += [F(7) + F(k, 4) for k in range(1, 13)]       # to 10 (step 1/4)
    grid_k += [F(10) + F(k, 2) for k in range(1, 9)]       # to 14 (step 1/2)
    grid_k += [F(15), F(16), F(18), F(20), F(22), F(24), F(26), F(28)]
    R_K = F(28)
    check_partition(grid_k, F(0), R_K, "t12 grid_k")
    m_k = len(grid_k) - 1
    tail_pts = [
        F(32), F(38), F(46), F(56), F(70), F(88), F(110), F(140),
        F(180), F(230), F(300), F(390), F(500), F(650), F(850), F(1200),
    ]
    grid = grid_k + tail_pts
    R_V = F(1200)
    check_partition(grid, F(0), R_V, "t12 grid")
    m = len(grid) - 1

    ha = [q2a(grid[j + 1] - grid[j]) for j in range(m)]
    r2_seg = [q2a((grid_k[j + 1] ** 3 - grid_k[j] ** 3) / 3) for j in range(m_k)]

    # --- 3b: I_2 and I_1 ---
    I2_k, I1_pt, I1_uh_avg = compute_I1_I2_enclosures(grid_k)
    I2_ub = list(I2_k) + [arb(0)] * (m - m_k)
    for j in range(m_k, m):
        I2_ub[j] = _I2_tail_ub(grid[j])
    max_i2 = arb(0)
    for x in I2_k:
        max_i2 = arb_max_upper(max_i2, x)
    print(f"[Part 3b] PASS: I_2, I_1 enclosed on m_k={m_k} cells (max I_2_ub={max_i2.str(6)}).")

    # --- 3c: K_{tot,0}, K_{tot,1}, K_{tot,2}, K_{tot,abs}, and K_{Ug,0} ---
    t_c = time.monotonic()
    ctx.prec = 128
    a_moms = [None] + [_unif_moments(grid_k[j], grid_k[j + 1]) for j in range(1, m_k)]
    ctx.prec = 64
    s_grid = [F(1, 32) + F(k, 64) for k in range(0, 63)]   # 1/32 to 1 (step 1/64)
    s_grid += [F(1) + F(k, 32) for k in range(1, 65)]      # 1 to 3 (step 1/32)
    s_grid += [F(3) + F(k, 16) for k in range(1, 49)]      # 3 to 6 (step 1/16)
    s_grid += [F(6) + F(k, 8) for k in range(1, 65)]       # 6 to 14 (step 1/8)
    s_grid += [F(14) + F(k, 4) for k in range(1, 41)]      # 14 to 24 (step 1/4)
    s_grid += [F(24) + F(k, 2) for k in range(1, 13)]      # 24 to 30 (step 1/2)
    check_partition(s_grid, F(1, 32), F(30), "s_grid")
    s_rows = _build_s_table(s_grid)

    K_mid = [[[arb(0)] * m_k for _ in range(m_k)] for _ in range(3)]
    dV_avg = [[arb(0)] * m_k for _ in range(3)]
    osc1_sq = [arb(0), arb(0), arb(0)]
    osc2_sq = [arb(0), arb(0), arb(0)]
    Kabs = [[arb(0)] * m_k for _ in range(m_k)]
    h3 = [h ** 3 for h in ha[:m_k]]

    for j in range(m_k):
        a0, a1 = grid_k[j], grid_k[j + 1]
        for k in range(j + 1):
            b0, b1 = grid_k[k], grid_k[k + 1]
            slo_min, _ = _slo_bounds(a0, a1, b0, b1)
            if k == 0 or slo_min >= 18:
                ub = _Ktot_analytic_ub(a0, a1, b0, b1)
                pairs = [((arb(0), ub), ub)] * 3
                ka = ub
            else:
                res = _enclose_Ktot_cell_s(
                    a0, a1, b0, b1, s_grid, s_rows,
                    diag=(j == k), amom=a_moms[j], bmom=a_moms[k],
                )
                ka = res[6]
                pairs = []
                for L in range(3):
                    al, ah = res[2 * L]
                    pl, ph = res[2 * L + 1]
                    am, ar = arb_mid_rad(iv(al, ah))
                    _, pr = arb_mid_rad(iv(pl, ph))
                    pairs.append(((am, ar), pr))
            Kabs[j][k] = Kabs[k][j] = ka
            for L in range(3):
                (am, ar), pr = pairs[L]
                K_mid[L][j][k] = K_mid[L][k][j] = am
                dV_avg[L][j] += ar * ha[k]
                pr2 = pr * pr
                osc1_sq[L] += pr2 * r2_seg[j] * h3[k]
                osc2_sq[L] += pr2 * h3[j] * h3[k]
                if k != j:
                    dV_avg[L][k] += ar * ha[j]
                    osc1_sq[L] += pr2 * r2_seg[k] * h3[j]
                    osc2_sq[L] += pr2 * h3[k] * h3[j]
    _log_time(f"Part 3c K_tot: {time.monotonic() - t_c:.2f}s")

    # Compute w_u(a) = I_1(a) u_h(a) - int_0^inf K_{Ug,0}(a, b) u_h(b) db:
    # O(h^2 + ds^2) cell-average w_avg[j] and pointwise w_pt[j] on each I_j (j < m_k).
    # Use b_grid on [0, 6] (step 1/32 on [0, 3], 1/16 on [3, 4], 1/8 on [4, 6]; n_b = 128),
    # and subdivide (I_j, J_k) to 1/64 x 1/64 on [1/32, 2]^2 and 1/32 in a on [1/32, 3]^2.
    t_w = time.monotonic()
    ctx.prec = 128
    c_uh = arb(2) / arb.pi().sqrt().sqrt()
    b_grid = [F(k, 32) for k in range(0, 97)]              # 0 to 3 (step 1/32)
    b_grid += [F(3) + F(k, 16) for k in range(1, 17)]      # 3 to 4 (step 1/16)
    b_grid += [F(4) + F(k, 8) for k in range(1, 17)]       # 4 to 6 (step 1/8)
    R_b = F(6)
    check_partition(b_grid, F(0), R_b, "b_grid")
    n_b = len(b_grid) - 1
    b_moms = [_uh_moments(b_grid[k], b_grid[k + 1], c_uh) for k in range(n_b)]
    b_sub2 = {}
    for k in range(1, n_b):
        if b_grid[k + 1] <= 2:
            b0, b1 = b_grid[k], b_grid[k + 1]
            bm = (b0 + b1) / 2
            b_sub2[k] = [
                (b0, bm, _uh_moments(b0, bm, c_uh)),
                (bm, b1, _uh_moments(bm, b1, c_uh)),
            ]
    a_sub = {}
    for j in range(1, m_k):
        a0, a1 = grid_k[j], grid_k[j + 1]
        if a1 <= 3:
            for na in ((2, 4) if (a1 <= 2 and j >= 2) else (2,)):
                da = (a1 - a0) / na
                a_sub[(j, na)] = [
                    (a0 + p * da, a0 + (p + 1) * da,
                     _unif_moments(a0 + p * da, a0 + (p + 1) * da))
                    for p in range(na)
                ]
    uh_b = [bm[0] for bm in b_moms]
    # For b >= 6, b^2/2 >= 3b, so u_h(b) <= c_uh * b * e^{-3b}.
    uh_bt0 = c_uh * exp_tail_int(1, F(11, 3), R_b)
    uh_bt1 = c_uh * exp_tail_int(2, F(11, 3), R_b)
    ctx.prec = 64

    w_avg_iv = [arb(0)] * m_k
    w_pt_iv = [arb(0)] * m_k
    for j in range(m_k):
        a0, a1 = grid_k[j], grid_k[j + 1]
        ka_l = arb(0); ka_h = arb(0)
        kp_l = arb(0); kp_h = arb(0)
        for k in range(n_b):
            b0, b1 = b_grid[k], b_grid[k + 1]
            slo_m, _ = _slo_bounds(a0, a1, b0, b1)
            if j == 0 or k == 0 or a0 >= 12 or slo_m >= 16:
                ub = _KUg_analytic_ub(a0, a1, b0, b1)
                uk = uh_b[k]
                ka_l -= ub * uk; ka_h += ub * uk
                kp_l -= ub * uk; kp_h += ub * uk
            else:
                if a1 <= 2 and b1 <= 2:
                    na = 4 if j >= 2 else 2
                    a_parts = a_sub[(j, na)]
                    b_parts = b_sub2[k]
                elif a1 <= 3 and b1 <= 3 and j >= 2:
                    na = 2
                    a_parts = a_sub[(j, 2)]
                    b_parts = ((b0, b1, b_moms[k]),)
                else:
                    na = 1
                    a_parts = ((a0, a1, a_moms[j]),)
                    b_parts = ((b0, b1, b_moms[k]),)
                if na == 1 and len(b_parts) == 1:
                    (al, ah), (pl, ph) = _enclose_KUg_cell_s(
                        a0, a1, b0, b1, s_grid, s_rows, a_moms[j], b_moms[k],
                    )
                    uk = uh_b[k]
                    ka_l += al * uk; ka_h += ah * uk
                    kp_l += pl * uk; kp_h += ph * uk
                else:
                    sa_l = arb(0); sa_h = arb(0)
                    sp_l = None; sp_h = None
                    for sa0, sa1, sam in a_parts:
                        rl = arb(0); rh = arb(0)
                        for sb0, sb1, sbm in b_parts:
                            (al, ah), (pl, ph) = _enclose_KUg_cell_s(
                                sa0, sa1, sb0, sb1, s_grid, s_rows, sam, sbm,
                            )
                            suk = sbm[0]
                            sa_l += al * suk; sa_h += ah * suk
                            rl += pl * suk; rh += ph * suk
                        sp_l = rl.lower() if sp_l is None else arb_min_lower(sp_l, rl)
                        sp_h = rh.upper() if sp_h is None else arb_max_upper(sp_h, rh)
                    ka_l += sa_l / na; ka_h += sa_h / na
                    kp_l += sp_l; kp_h += sp_h
        aha = q2a(a1)
        t_ub = (q2a(F(256, 27)) * (-q2a(F(2, 3) * a0)).exp() * aha * (aha * uh_bt0 + 2 * uh_bt1)).upper()
        w_avg_iv[j] = I1_uh_avg[j] - iv((ka_l - t_ub).lower(), (ka_h + t_ub).upper())
        w_pt_iv[j] = I1_pt[j] * _uh_enclose(a0, a1, c_uh) - iv((kp_l - t_ub).lower(), (kp_h + t_ub).upper())
    _log_time(f"Part 3c K_Ug: {time.monotonic() - t_w:.2f}s")
    print(f"[Part 3c] PASS: K_tot (L=0,1,2) and K_Ug enclosed via s = r_1 + r_2.")

    # --- 3d: Hardy + Schur for high L ---
    b_tail_2 = exp_tail_int(2, F(2, 3), R_K)
    b_all_2 = exp_tail_int(2, F(2, 3), 0)
    b_seg = [q2a((grid_k[k + 1] ** 2 - grid_k[k] ** 2) / 2) for k in range(m_k)]
    max_schur = arb(0)
    for j in range(m_k):
        a0, a1 = grid_k[j], grid_k[j + 1]
        aha = q2a(a1)
        s_row = arb(0)
        for k in range(m_k):
            s_row += Kabs[j][k] * b_seg[k]
        s_row += q2a(F(128, 27)) * (3 * aha + 6) * (-q2a(F(2, 3) * a0)).exp() * b_tail_2
        val = (aha * aha * I2_k[j] + aha * s_row).upper()
        max_schur = arb_max_upper(max_schur, val)
    # Tail a >= R_K = 28: a^2 I_2(a) <= 1/a + 15/(2 a^3) + 256 a^4 e^{-2a} (decreasing for a >= 2).
    rka = q2a(R_K)
    tail_schur = (
        arb(1) / rka + q2a(F(15, 2)) / (rka ** 3) + arb(256) * (rka ** 4) * (-2 * rka).exp()
        + q2a(F(128, 27)) * rka * (3 * rka + 6) * (-q2a(F(2, 3)) * rka).exp() * b_all_2
    ).upper()
    max_schur = arb_max_upper(max_schur, tail_schur)
    # Check L >= 3 threshold (3/8)*(7/2)^2 = 147/32 = 4.59375 (and report vs L >= 2: 75/32 = 2.34375).
    require_lt(max_schur, q2a(F(147, 32)), "t=1/2 L>=3 Hardy+Schur")
    print(f"[Part 3d] PASS: t=1/2, all L >= 3 (both eps): max={max_schur.str(6)} < 147/32 = 4.59375 "
          f"(tail={tail_schur.str(5)}).")

    # --- 3e: L = 2, L = 1, and L = 0 (1S^e, 3S^e) ---
    t_e = time.monotonic()
    ctx.prec = 128
    ha = [q2a(grid[j + 1] - grid[j]) for j in range(m)]
    sqh = [h.sqrt() for h in ha]

    na_tail = (
        9 * exp_tail_int(4, F(4, 3), R_K)
        + 36 * exp_tail_int(3, F(4, 3), R_K)
        + 36 * exp_tail_int(2, F(4, 3), R_K)
    ).sqrt()
    nb_all = exp_tail_int(4, F(4, 3), 0).sqrt()
    K_tail_base = (arb(2) * q2a(F(128, 27)) * na_tail * nb_all).upper()

    rva = q2a(R_V)
    I2_tail_base = (
        arb(1) / rva + q2a(F(15, 2)) / (rva ** 3) + arb(256) * (rva ** 4) * (-2 * rva).exp()
    ).upper()

    eps_V = arb(0)
    for j in range(m):
        eps_V = arb_max_upper(eps_V, (I2_ub[j] * ha[j] ** 2 / 6).upper())

    def osc_err(L, C_L):
        e1 = (osc1_sq[L] / 6).sqrt()
        e2 = (osc2_sq[L] / 36).sqrt()
        return (arb(2) * C_L.sqrt() * e1 + e2).upper()

    for L, C_L_q, labels in [
        (2, F(4, 25), [(1, "1D^e"), (-1, "3D^e")]),
        (1, F(4, 9), [(1, "1P^o"), (-1, "3P^o")]),
    ]:
        C_L = q2a(C_L_q)
        e_osc = osc_err(L, C_L)
        eps_rem = (eps_V + e_osc + C_L * (I2_tail_base + K_tail_base)).upper()
        gamma_eff = q2a(F(3, 8)) - eps_rem
        GL = build_green_matrix(grid, L)
        certify_spd_cholesky(GL, f"t=1/2 G{L}")
        for eps_sgn, label in labels:
            Mb = arb_mat(m, m)
            for j in range(m):
                Mb[j, j] = I2_ub[j] + (dV_avg[L][j].upper() if j < m_k else arb(0))
            for j in range(m_k):
                for k in range(m_k):
                    Mb[j, k] -= eps_sgn * sqh[j] * sqh[k] * K_mid[L][j][k]
            piv = certify_green_form(GL, Mb, gamma_eff, f"t=1/2 {label}")
            print(f"[Part 3e] PASS: t=1/2 {label} (gamma_eff={gamma_eff.str(6)}/0.375, "
                  f"e_osc={e_osc.str(4)}, min_piv={piv.str(5)}).")

    # L = 0 (C_0 = 4)
    C0 = arb(4)
    e_osc0 = osc_err(0, C0)
    eps_base0 = (eps_V + e_osc0 + C0 * (I2_tail_base + K_tail_base)).upper()
    G0 = build_green_matrix(grid, 0)
    certify_spd_cholesky(G0, "t=1/2 G0")

    def g0_norm(vec):
        s = arb(0)
        for j in range(m_k):
            vj = vec[j]
            row = arb(0)
            for k in range(m_k):
                row += G0[j, k] * vec[k]
            s += vj * row
        return s.nonnegative_part().sqrt().upper()

    # --- 1S^e: + M_pen |<q, u>|^2 with M_pen = 1/dG_cap = 3/10, q = sqrt(2) * p_u ---
    c_pu = arb(2).sqrt() * q2a(F(128, 3375))
    q_c = [arb(0)] * m_k
    q_err_sq = arb(0)
    for j in range(m_k):
        lo, hi = grid_k[j], grid_k[j + 1]
        avg = c_pu * (
            60 * exp_seg_int(1, 1, lo, hi) - 16 * exp_seg_int(0, 1, lo, hi)
            + 15 * exp_seg_int(1, 4, lo, hi) + 16 * exp_seg_int(0, 4, lo, hi)
        ) / ha[j]
        q_c[j] = sqh[j] * avg
        ri = iv(lo, hi)
        qi = c_pu * ((60 * ri - 16) * (-ri).exp() + (15 * ri + 16) * (-4 * ri).exp())
        diff = abs(qi - avg).upper()
        q_err_sq += diff * diff * ha[j] ** 3 / 6
    q_tail = c_pu * arb(75) * exp_tail_int(4, 2, R_K).sqrt()
    eps_q = (q_err_sq.sqrt() + arb(2) * q_tail).upper()
    # |<q, u>|^2 >= (1/(1+tau)) |<q_bar, u>|^2 - (1/tau) eps_q^2 T_0[u], tau = 1/5 => 5/6 and 5.
    M_pen = q2a(F(1) / dG_cap)  # 3/10
    M_pen_eff = M_pen * q2a(F(5, 6))  # 1/4
    eps_1s = (eps_base0 + M_pen * arb(5) * eps_q * eps_q).upper()
    gamma_1s = q2a(F(3, 8)) - eps_1s
    Mb_1s = arb_mat(m, m)
    Mb_1s_unc = arb_mat(m, m)
    for j in range(m):
        dv = I2_ub[j] + (dV_avg[0][j].upper() if j < m_k else arb(0))
        Mb_1s[j, j] = dv
        Mb_1s_unc[j, j] = dv
    for j in range(m_k):
        for k in range(m_k):
            kt = -sqh[j] * sqh[k] * K_mid[0][j][k]
            Mb_1s[j, k] += kt - M_pen_eff * q_c[j] * q_c[k]
            Mb_1s_unc[j, k] += kt
    piv_1s = certify_green_form(G0, Mb_1s, gamma_1s, "t=1/2 1S^e")
    print(f"[Part 3e] PASS: t=1/2 1S^e (gamma_eff={gamma_1s.str(6)}/0.375, "
          f"e_osc={e_osc0.str(4)}, eps_q={eps_q.str(4)}, min_piv={piv_1s.str(5)}).")
    neg_1s = verify_not_psd_on_vec(G0, Mb_1s_unc, q2a(F(3, 8)), q_c, "t=1/2 unconstrained 1S^e")
    print(f"[Part 3f] PASS (consistency): t=1/2 unconstrained 1S^e fails ({neg_1s.str(5)} < 0).")

    # --- 3S^e: u perp u_h, h_0(rho) = pi^{-3/4} exp(-rho^2/2) ---
    # u_h(r) = 2 pi^{-1/4} r e^{-r^2/2}, k_h(r) = (3/4) pi^{-1/4} r (3 - r^2) e^{-r^2/2}.
    pi_m14 = arb(1) / arb.pi().sqrt().sqrt()
    c_uh = arb(2) * pi_m14
    c_kh = q2a(F(3, 4)) * pi_m14

    uh_c = [arb(0)] * m_k
    uh_err_sq = arb(0)
    kh_c = [arb(0)] * m_k
    kh_err_sq = arb(0)
    for j in range(m_k):
        lo, hi = grid_k[j], grid_k[j + 1]
        elo = (-q2a(lo * lo / 2)).exp()
        ehi = (-q2a(hi * hi / 2)).exp()
        avg_u = c_uh * (elo - ehi) / ha[j]
        uh_c[j] = sqh[j] * avg_u
        du = abs(_uh_enclose(lo, hi, c_uh) - avg_u).upper()
        uh_err_sq += du * du * ha[j] ** 3 / 6

        # d/dr [(r^2 - 1) e^{-r^2/2}] = r (3 - r^2) e^{-r^2/2}.
        avg_k = c_kh * (q2a(hi * hi - 1) * ehi - q2a(lo * lo - 1) * elo) / ha[j]
        kh_c[j] = sqh[j] * avg_k
        ri = iv(lo, hi)
        r2i = iv(lo * lo, hi * hi)
        khi = c_kh * ri * (arb(3) - r2i) * iv(ehi, elo)
        dk = abs(khi - avg_k).upper()
        kh_err_sq += dk * dk * ha[j] ** 3 / 6

    # For r >= R_K = 28 >= 4, e^{-r^2/2} <= e^{-2r}, and |3 - r^2| <= r^2.
    uh_tail = c_uh * exp_tail_int(4, 4, R_K).sqrt()
    kh_tail = c_kh * exp_tail_int(8, 4, R_K).sqrt()
    eps_uh = (uh_err_sq.sqrt() + arb(2) * uh_tail).upper()
    eps_k = (kh_err_sq.sqrt() + arb(2) * kh_tail).upper()

    # w_u: cell-average error (via entrywise-nonnegative G_0) + pointwise oscillation + tail.
    wu_c = [arb(0)] * m_k
    wu_dc = [arb(0)] * m_k
    wu_osc_sq = arb(0)
    for j in range(m_k):
        wm, wd = arb_mid_rad(w_avg_iv[j])
        _, wr = arb_mid_rad(w_pt_iv[j])
        wu_c[j] = sqh[j] * wm
        wu_dc[j] = sqh[j] * wd
        wu_osc_sq += wr * wr * ha[j] ** 3 / 6
    # Tail a >= R_K: |I_1| <= 1, and using min(2a, b) <= b in (6.7):
    #   |K_{Ug,0}(a, b)| <= (128/27) e^{-2a/3} (a b + 2 b^2),
    #   U1 = c_uh * int_0^inf b^2 e^{-b^2/2} db = c_uh * sqrt(pi/2),
    #   U2 = c_uh * int_0^inf b^3 e^{-b^2/2} db = 2 * c_uh.
    U1 = c_uh * (arb.pi() / 2).sqrt()
    U2 = arb(2) * c_uh
    wu_tail_k = q2a(F(128, 27)) * (
        U1 * U1 * exp_tail_int(4, F(4, 3), R_K)
        + 4 * U1 * U2 * exp_tail_int(3, F(4, 3), R_K)
        + 4 * U2 * U2 * exp_tail_int(2, F(4, 3), R_K)
    ).sqrt()
    eps_w_avg = g0_norm(wu_dc)
    eps_w_osc = wu_osc_sq.sqrt().upper()
    eps_w = (eps_w_avg + eps_w_osc + arb(2) * (uh_tail + wu_tail_k)).upper()

    # Sherman-Morrison with M = 5/2 and s_0 <= s_hi = 1/8:
    # R(s; a, b) = (M |a|^2 + 2 Re(a* b) + s |b|^2) / (1 - M s)
    #            = |M a + b|^2 / (M (1 - M s)) - |b|^2 / M, nondecreasing in s on [0, 1/M).
    # With z = M a + b and Young's inequality (tau = 1/12):
    #   |z|^2 <= (1 + tau) |z_bar|^2 + (1 + 1/tau) |z - z_bar|^2,
    #   |b_bar|^2 - |b|^2 <= 2 |b_bar| |b_bar - b| <= 2 N_k eps_k T_0.
    M_sm = F(5, 2)
    denom_sm = F(1) - M_sm * q0_cap
    require(denom_sm > 0, "1 - M * s_hi <= 0")
    tau_3s = F(1, 12)
    c_zz_q = F(1) / (M_sm * denom_sm)
    c_zz_eff = q2a(c_zz_q * (1 + tau_3s))
    c_zz_rem = q2a(c_zz_q * (1 + F(1) / tau_3s))
    c_b2 = q2a(F(1) / M_sm)
    Ma = q2a(M_sm)
    z_c = [Ma * wu_c[j] + kh_c[j] for j in range(m_k)]
    N_z = g0_norm(z_c)
    N_k = g0_norm(kh_c)
    eps_z = (Ma * eps_w + eps_k).upper()
    eps_R = (c_zz_rem.upper() * eps_z * eps_z + c_b2.upper() * (2 * N_k * eps_k)).upper()

    lam_3s = arb(20)
    eps_3s = (eps_base0 + eps_R + lam_3s * eps_uh * eps_uh).upper()
    gamma_3s = q2a(F(3, 8)) - eps_3s
    print(f"  [3S^e] eps_V={eps_V.str(4)}, e_osc0={e_osc0.str(4)}, eps_base0={eps_base0.str(4)}, "
          f"N_z={N_z.str(4)}, eps_w={eps_w.str(4)} (avg={eps_w_avg.str(4)}, osc={eps_w_osc.str(4)}), "
          f"N_k={N_k.str(4)}, eps_k={eps_k.str(4)}, eps_uh={eps_uh.str(4)}, eps_R={eps_R.str(4)}")
    Mb_3s = arb_mat(m, m)
    for j in range(m):
        Mb_3s[j, j] = I2_ub[j] + (dV_avg[0][j].upper() if j < m_k else arb(0))
    for j in range(m_k):
        for k in range(m_k):
            Mb_3s[j, k] += (
                sqh[j] * sqh[k] * K_mid[0][j][k]
                + c_zz_eff * z_c[j] * z_c[k]
                - c_b2 * kh_c[j] * kh_c[k]
                - lam_3s * uh_c[j] * uh_c[k]
            )
    piv_3s = certify_green_form(G0, Mb_3s, gamma_3s, "t=1/2 3S^e")
    _log_time(f"Part 3e: {time.monotonic() - t_e:.2f}s")
    print(f"[Part 3e] PASS: t=1/2 3S^e (gamma_eff={gamma_3s.str(6)}/0.375, min_piv={piv_3s.str(5)}).")


def main():
    global SHOW_TIMING
    if "--timing" in sys.argv[1:]:
        SHOW_TIMING = True
    t0 = time.monotonic()
    verify_part0()
    verify_part1()
    verify_part2()
    verify_part3()
    _log_time(f"Total: {time.monotonic() - t0:.2f}s")
    print("ALL CHECKS PASSED")
    print(json.dumps({
        "status": "PASS",
        "problem": "PC-90647",
        "result": "Exactly one (simple) bound state below threshold for all m_i/m_d in [0, 1]",
        "milestones_passed": [1, 2],
    }))


if __name__ == "__main__":
    main()
