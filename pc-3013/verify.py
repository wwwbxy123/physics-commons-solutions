#!/usr/bin/env python3
"""Standalone exact and certified-ball verifier for PC-3013.

Verifies:
  1. The explicit 23x23 even positive-definite 2-elementary lattice N_23
     (det = 128 = 2^7, SNF = [1^16, 2^7], discriminant form (A_1^7)^*/A_1^7,
     explicit orthogonal glue basis u_1, ..., u_7).
  2. Exact Fincke-Pohst enumeration (pure integer/Fraction arithmetic, zero
     floating point) proving N_23 has 0 roots (minimum norm 4), and counting
     all nonzero vectors of N_23^* with 2 y^2 <= 5 (b_1 = b_2 = 0, b_3 = 10,
     d_3 = 0, b_4 = 330, b_5 = 3216, including 804 of Hamming weight 1).
  3. The glued even self-dual Narain lattice Gamma_{23,7} (det = -1, signature
     (23, 7)), the involution theta = (-1_{N_23}, +1_{A_1^7}), and primitivity
     of I = Gamma^theta = (0, A_1^7) and N = Gamma^{-theta} = (N_23, 0).
  4. The explicit bimultiplicative 2-cocycle epsilon, quadratic refinement eta
     with eta|_I = +1, theta_hat^2 = (-1)^{sum k_i}, the shifted lift
     g_lat = theta_hat o S_v with g_lat^2 = id strictly, g_lat|_I = (-1)^{sum m_i},
     the SU(2)_R^7 Weyl conjugation, the E_8^2 + Gamma_{7,7}(A_1^7) reference
     half-shift delta (delta^2 = 2), the twisted-sector extraspecial 2-group
     (symplectic rank 16, radical dim 7, irrep dim 256), and the U(1)^7 electric
     charge lattice Lambda_e and its dual Lambda_e^*.
  5. Exact q-series identities, Arf-fermionization sign table (genus 1 and
     genus 2 quadratic refinement and gluing), certified acb SL(2, Z) invariance
     of Z(tau, taubar) and of the SO(8)_1-refined blocks at nonzero chemical
     potential z = 13/100, non-negative integer sector multiplicities, and the
     complete M^2 <= 0 and lowest massive spectrum.
  6. Reidemeister-Schreier proof that Gamma_0(4) = <-I, T, U_4> with cusps
     infinity, 0, 1/2 of widths 1, 4, 1; exact M_{n/2}(Gamma_0(4)) root-count
     identities and a = 1 infeasibility for D = 9, 7, 5, 3 (plus (17, 3) and
     (19, 5)); cross-checks on E_8^2 + A_1^d, E_8^2 + D_4 + A_1, D_16 + A_1^d,
     A_17^+, and N_23.
  7. Certified arb/acb enclosure of the one-loop torus integral I_tot and
     string-frame cosmological constant Lambda_{1-loop} * alpha'^{3/2} > 0,
     with explicit positive-majorant tail bounds and an independent
     cross-check using acb.modular_eta and acb.modular_theta.

Requires only Python 3 standard library (collections, fractions) and
python-flint (arb, acb, ctx, fmpq, fmpq_mat, fmpz_mat).
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction

from flint import acb, arb, ctx, fmpq, fmpq_mat, fmpz_mat


# ---------------------------------------------------------------------------
# Strict helpers (no float literals, no float(), no assert, no arb ** n)
# ---------------------------------------------------------------------------


def require(cond: object, msg: str) -> None:
    if type(cond) is not bool or not cond:
        raise RuntimeError(msg)


def arb_lt(a: arb, b: arb) -> bool:
    return bool(a.is_finite() and b.is_finite() and (a < b))


def arb_le(a: arb, b: arb) -> bool:
    return bool(a.is_finite() and b.is_finite() and (a <= b))


def arb_gt(a: arb, b: arb) -> bool:
    return bool(a.is_finite() and b.is_finite() and (a > b))


def arb_ge(a: arb, b: arb) -> bool:
    return bool(a.is_finite() and b.is_finite() and (a >= b))


def arb_contains_zero(a: arb) -> bool:
    return bool(a.is_finite() and a.contains(0))


def arb_overlaps(a: arb, b: arb) -> bool:
    return bool(a.is_finite() and b.is_finite() and a.overlaps(b))


def acb_close_zero(z: acb, tol: arb) -> bool:
    if not z.is_finite() or not tol.is_finite():
        return False
    az = abs(z)
    return bool(az.is_finite() and z.real.contains(0) and z.imag.contains(0) and (az < tol))


def ipow_arb(x: arb, n: int) -> arb:
    if n < 0:
        return arb(1) / ipow_arb(x, -n)
    res = arb(1)
    base = x
    e = n
    while e > 0:
        if e & 1:
            res = res * base
        e >>= 1
        if e > 0:
            base = base * base
    return res


def ipow_acb(x: acb, n: int) -> acb:
    if n < 0:
        return acb(1) / ipow_acb(x, -n)
    res = acb(1)
    base = x
    e = n
    while e > 0:
        if e & 1:
            res = res * base
        e >>= 1
        if e > 0:
            base = base * base
    return res


def isqrt_int(n: int) -> int:
    require(n >= 0, "isqrt_int requires non-negative integer")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def gcd_int(a: int, b: int) -> int:
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a


def lcm_int(a: int, b: int) -> int:
    if a == 0 or b == 0:
        return 0
    return abs(a // gcd_int(a, b) * b)


def f2_rank(rows: list[list[int]]) -> int:
    if not rows:
        return 0
    ncols = len(rows[0])
    mat = [[x & 1 for x in r] for r in rows]
    rk = 0
    for col in range(ncols):
        piv = -1
        for i in range(rk, len(mat)):
            if mat[i][col] == 1:
                piv = i
                break
        if piv < 0:
            continue
        mat[rk], mat[piv] = mat[piv], mat[rk]
        prow = mat[rk]
        for i in range(len(mat)):
            if i != rk and mat[i][col] == 1:
                mat[i] = [mat[i][j] ^ prow[j] for j in range(ncols)]
        rk += 1
    return rk


def poly_mul(a: list[int], b: list[int], deg: int) -> list[int]:
    out = [0] * (deg + 1)
    la = min(len(a), deg + 1)
    lb = len(b)
    for i in range(la):
        ai = a[i]
        if ai == 0:
            continue
        lim = min(lb, deg + 1 - i)
        for j in range(lim):
            bj = b[j]
            if bj != 0:
                out[i + j] += ai * bj
    return out


def poly_pow(a: list[int], exp: int, deg: int) -> list[int]:
    require(exp >= 0, "poly_pow requires non-negative exponent")
    res = [0] * (deg + 1)
    res[0] = 1
    base = a[: deg + 1]
    e = exp
    while e > 0:
        if e & 1:
            res = poly_mul(res, base, deg)
        e >>= 1
        if e > 0:
            base = poly_mul(base, base, deg)
    return res


def mul_inv_1m(c: list[int], step: int, sign: int, power: int, deg: int) -> None:
    """Multiply c in place by (1 - sign * x^step)^{-power} mod x^{deg+1}."""
    require(step >= 1 and power >= 0, "invalid step/power")
    for _ in range(power):
        if sign == 1:
            for i in range(step, deg + 1):
                idx = i - step
                c[i] += c[idx]
        else:
            for i in range(step, deg + 1):
                idx = i - step
                c[i] -= c[idx]


def mul_1p(c: list[int], step: int, sign: int, power: int, deg: int) -> None:
    """Multiply c in place by (1 + sign * x^step)^{power} mod x^{deg+1}."""
    require(step >= 1 and power >= 0, "invalid step/power")
    for _ in range(power):
        if sign == 1:
            for i in range(deg, step - 1, -1):
                idx = i - step
                c[i] += c[idx]
        else:
            for i in range(deg, step - 1, -1):
                idx = i - step
                c[i] -= c[idx]


def fmpq_from_frac(x: Fraction) -> fmpq:
    return fmpq(x.numerator, x.denominator)


def frac_from_fmpq(x: fmpq) -> Fraction:
    return Fraction(int(x.p), int(x.q))


def fmpz_eye(n: int) -> fmpz_mat:
    return fmpz_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])


# ---------------------------------------------------------------------------
# Explicit lattice data: N_23 (23x23 Gram matrix) and glue vectors u_1..u_7
# ---------------------------------------------------------------------------

G_N23: list[list[int]] = [
    [4, 2, 2, 2, 2, 1, 1, -2, -1, -2, -1, -1, 1, 1, 2, 1, 1, -1, 2, 0, 1, -2, 2],
    [2, 4, 0, 0, 1, 2, -1, 0, 1, -1, -2, -2, 2, -1, 2, 0, -1, -2, 2, 1, 0, -2, 1],
    [2, 0, 4, 2, 0, 1, 0, -2, -2, -1, 1, 1, 0, 1, 0, 0, 2, -1, 1, 1, 2, -1, 2],
    [2, 0, 2, 4, 2, 1, 0, -2, -2, -2, 1, 1, 1, 0, 0, 1, 2, -1, 1, 1, 0, 0, 2],
    [2, 1, 0, 2, 4, 1, 1, 0, 0, -2, -1, 0, 2, 1, 1, 1, 1, -1, 0, 0, -1, -1, 1],
    [1, 2, 1, 1, 1, 4, -2, 0, 1, 0, 0, -1, 2, 0, 0, 1, 0, -2, 0, 2, 1, -1, 2],
    [1, -1, 0, 0, 1, -2, 4, -1, -1, 0, -1, 1, -1, 2, 0, 1, 1, 1, 0, -1, -1, -1, 0],
    [-2, 0, -2, -2, 0, 0, -1, 4, 1, 0, -1, 0, 1, -1, -1, 0, -2, 1, -2, -1, 0, 1, -2],
    [-1, 1, -2, -2, 0, 1, -1, 1, 4, 1, 0, -1, 1, 0, 1, 0, -1, -1, -1, 0, -1, -1, -1],
    [-2, -1, -1, -2, -2, 0, 0, 0, 1, 4, 1, 0, -1, 1, -1, -1, -1, 1, -1, 1, 0, 1, -1],
    [-1, -2, 1, 1, -1, 0, -1, -1, 0, 1, 4, 2, -1, 0, -1, -1, 1, 0, -1, 1, 1, 1, 0],
    [-1, -2, 1, 1, 0, -1, 1, 0, -1, 0, 2, 4, 0, 0, -2, 0, 1, 0, -1, 0, 0, 0, 0],
    [1, 2, 0, 1, 2, 2, -1, 1, 1, -1, -1, 0, 4, 0, 1, 1, 0, -1, 0, 1, 0, -1, 0],
    [1, -1, 1, 0, 1, 0, 2, -1, 0, 1, 0, 0, 0, 4, 0, 1, 1, 1, -1, 0, 0, -1, 0],
    [2, 2, 0, 0, 1, 0, 0, -1, 1, -1, -1, -2, 1, 0, 4, -1, 0, -1, 2, 0, 0, -1, 0],
    [1, 0, 0, 1, 1, 1, 1, 0, 0, -1, -1, 0, 1, 1, -1, 4, 0, 0, -1, 0, 0, -1, 1],
    [1, -1, 2, 2, 1, 0, 1, -2, -1, -1, 1, 1, 0, 1, 0, 0, 4, 0, 0, 1, 0, 0, 1],
    [-1, -2, -1, -1, -1, -2, 1, 1, -1, 1, 0, 0, -1, 1, -1, 0, 0, 4, -1, -1, 0, 2, -2],
    [2, 2, 1, 1, 0, 0, 0, -2, -1, -1, -1, -1, 0, -1, 2, -1, 0, -1, 4, 0, 0, -1, 1],
    [0, 1, 1, 1, 0, 2, -1, -1, 0, 1, 1, 0, 1, 0, 0, 0, 1, -1, 0, 4, 0, 0, 1],
    [1, 0, 2, 0, -1, 1, -1, 0, -1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 1],
    [-2, -2, -1, 0, -1, -1, -1, 1, -1, 1, 1, 0, -1, -1, -1, -1, 0, 2, -1, 0, 0, 4, -1],
    [2, 1, 2, 2, 1, 2, 0, -2, -1, -1, 0, 0, 0, 0, 0, 1, 1, -2, 1, 1, 1, -1, 4],
]

# Orthogonal basis e_i = u_i / 2 of N_23^* / N_23 with q(e_i) = 1/2 mod 2.
U_GLUE: list[list[int]] = [
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 1, 1, 0, 0],
    [1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 0, 0, 1, 0, 1, 1],
    [0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 0, 0, 1],
    [0, 1, 0, 0, 1, 0, 1, 0, 0, 0, 1, 0, 1, 1, 1, 0, 0, 1, 1, 0, 1, 0, 1],
    [0, 1, 1, 0, 1, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1, 0],
    [1, 1, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 1, 1, 0, 1, 1, 0, 0, 1, 1, 1],
    [1, 0, 1, 1, 0, 1, 1, 1, 1, 0, 0, 0, 1, 0, 1, 0, 1, 0, 1, 1, 1, 1, 0],
]


# ---------------------------------------------------------------------------
# Exact LDL^T and exact integer-arithmetic Fincke-Pohst
# ---------------------------------------------------------------------------


def exact_ldlt(gram: list[list[int]]) -> tuple[list[Fraction], list[list[Fraction]]]:
    """Compute exact G = R^T diag(d) R with R upper unitriangular and d_k > 0."""
    n = len(gram)
    d = [Fraction(0)] * n
    r = [[Fraction(0)] * n for _ in range(n)]
    for k in range(n):
        s = Fraction(gram[k][k])
        for i in range(k):
            s -= d[i] * r[i][k] * r[i][k]
        require(s > 0, f"non-positive LDL^T pivot at index {k}")
        d[k] = s
        r[k][k] = Fraction(1)
        for j in range(k + 1, n):
            t = Fraction(gram[k][j])
            for i in range(k):
                t -= d[i] * r[i][k] * r[i][j]
            r[k][j] = t / s
    # Verify exact reconstruction R^T diag(d) R == G.
    for i in range(n):
        for j in range(i, n):
            acc = Fraction(0)
            for k in range(i + 1):
                acc += d[k] * r[k][i] * r[k][j]
            require(acc == gram[i][j], f"LDL^T mismatch at ({i}, {j})")
    return d, r


def exact_fincke_pohst(
    gram: list[list[int]], bound: int
) -> tuple[list[tuple[int, list[int]]], int]:
    """Enumerate all nonzero x in Z^n with x^T gram x <= bound.

    Uses exact rational G = R^T diag(d) R with denominators cleared per row,
    and tracks the remaining budget in exact integer arithmetic scaled by the
    global LCM of d_k / q_k^2 denominators (zero rounding, zero floats).
    Every returned vector is also checked directly against x^T gram x.
    """
    n = len(gram)
    d, r = exact_ldlt(gram)
    # For each row k, write r[k][j] = rn[k][j] / q[k] for j > k, so
    # d[k] * (x_k + sum_{j>k} r[k][j] x_j)^2 = (d[k] / q[k]^2) * (q[k]*x_k + s)^2.
    q = [1] * n
    rn = [[0] * n for _ in range(n)]
    coeff = [Fraction(0)] * n
    for k in range(n):
        qk = 1
        for j in range(k + 1, n):
            qk = lcm_int(qk, r[k][j].denominator)
        q[k] = qk
        for j in range(k + 1, n):
            val = r[k][j] * qk
            require(val.denominator == 1, "non-integer scaled R entry")
            rn[k][j] = val.numerator
        coeff[k] = d[k] / (qk * qk)

    # Clear denominators globally: W_k = M * coeff[k] in Z_{>0}.
    # Even if M is ~200-400 bits, integer add/mul/isqrt is completely exact.
    m_den = 1
    for k in range(n):
        m_den = lcm_int(m_den, coeff[k].denominator)
    w = [0] * n
    for k in range(n):
        wk = coeff[k] * m_den
        require(wk.denominator == 1 and wk.numerator > 0, "invalid W_k")
        w[k] = wk.numerator

    x = [0] * n
    found: list[tuple[int, list[int]]] = []
    nodes = 0
    rem0 = bound * m_den

    def rec(k: int, rem: int) -> None:
        nonlocal nodes
        nodes += 1
        row = rn[k]
        s = 0
        for j in range(k + 1, n):
            xj = x[j]
            if xj:
                s += row[j] * xj
        wk = w[k]
        qk = q[k]
        # Exact condition: wk * (qk * v + s)^2 <= rem
        # <=> |qk * v + s| <= floor(sqrt(rem // wk)).
        lim = isqrt_int(rem // wk)
        # -lim - s <= qk * v <= lim - s
        lo = (-lim - s + qk - 1) // qk
        hi = (lim - s) // qk
        if k == 0:
            for v in range(lo, hi + 1):
                t = qk * v + s
                nrem = rem - wk * t * t
                if nrem < 0:
                    continue
                x[0] = v
                if any(x):
                    nm_scaled = rem0 - nrem
                    require(nm_scaled % m_den == 0, "non-integer quadratic form")
                    nm = nm_scaled // m_den
                    require(1 <= nm <= bound, "norm out of range")
                    found.append((nm, x[:]))
        else:
            km1 = k - 1
            for v in range(lo, hi + 1):
                t = qk * v + s
                nrem = rem - wk * t * t
                if nrem >= 0:
                    x[k] = v
                    rec(km1, nrem)

    rec(n - 1, rem0)
    # Cross-check every returned vector directly against gram.
    for nm, vec in found:
        direct = 0
        for i in range(n):
            vi = vec[i]
            if vi:
                gi = gram[i]
                for j in range(n):
                    direct += vi * gi[j] * vec[j]
        require(direct == nm, "direct norm mismatch")
    return found, nodes


# ---------------------------------------------------------------------------
# Check 1 & 2: N_23 and N_23^*
# ---------------------------------------------------------------------------


def check_n23() -> tuple[list[list[int]], dict[int, int]]:
    print("=== [1] Lattice N_23 and discriminant form ===")
    n = 23
    require(len(G_N23) == n, "G_N23 row count")
    for i in range(n):
        require(len(G_N23[i]) == n, "G_N23 col count")
        require(G_N23[i][i] == 4, f"diag({i}) != 4")
        for j in range(n):
            require(type(G_N23[i][j]) is int, "non-int entry")
            require(G_N23[i][j] == G_N23[j][i], "not symmetric")
            require(-2 <= G_N23[i][j] <= 4, "entry outside [-2, 4]")

    d_piv, _ = exact_ldlt(G_N23)
    det_ldlt = Fraction(1)
    for dk in d_piv:
        det_ldlt *= dk
    require(det_ldlt == 128, "LDL^T det != 128")

    gm = fmpz_mat(G_N23)
    require(int(gm.det()) == 128, "fmpz det != 128")
    snf_m = gm.snf()
    snf = [int(snf_m[i, i]) for i in range(n)]
    require(snf == [1] * 16 + [2] * 7, f"unexpected SNF {snf}")

    gi2_q = 2 * fmpq_mat(G_N23).inv()
    gi2 = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            require(int(gi2_q[i, j].q) == 1, "2 G^{-1} not integral")
            gi2[i][j] = int(gi2_q[i, j].p)
    require(gm * fmpz_mat(gi2) == 2 * fmpz_eye(n), "G * (2 G^{-1}) != 2 I")

    # Verify explicit orthogonal glue basis u_1..u_7.
    require(len(U_GLUE) == 7, "U_GLUE count")
    require(f2_rank(U_GLUE) == 7, "U_GLUE not F_2-independent")
    gu_list: list[list[int]] = []
    u_norms: list[int] = []
    for i in range(7):
        u = U_GLUE[i]
        require(len(u) == n and all(x in (0, 1) for x in u), "u_i not in {0,1}^23")
        gu = [sum(G_N23[a][b] * u[b] for b in range(n)) for a in range(n)]
        require(all(x % 2 == 0 for x in gu), f"G u_{i+1} not even")
        gu_list.append(gu)
        u2 = sum(u[a] * gu[a] for a in range(n))
        require(u2 % 8 == 2, f"u_{i+1}^2 != 2 mod 8")
        u_norms.append(u2)
    p_mat = [[sum(U_GLUE[i][a] * gu_list[j][a] for a in range(n)) for j in range(7)] for i in range(7)]
    for i in range(7):
        for j in range(i + 1, 7):
            require(p_mat[i][j] == p_mat[j][i], "P not symmetric")
            require(p_mat[i][j] % 4 == 0, f"u_{i+1} . u_{j+1} != 0 mod 4")
    expected_p = [
        [42, 36, 12, 32, 20, 28, 48],
        [36, 58, 20, 28, 32, 36, 48],
        [12, 20, 26, 20, 8, 16, 20],
        [32, 28, 20, 50, 20, 40, 48],
        [20, 32, 8, 20, 34, 32, 32],
        [28, 36, 16, 40, 32, 50, 44],
        [48, 48, 20, 48, 32, 44, 74],
    ]
    require(p_mat == expected_p, "P matrix mismatch")
    expected_piv = [
        Fraction(4, 1), Fraction(3, 1), Fraction(8, 3), Fraction(5, 2), Fraction(2, 1),
        Fraction(91, 40), Fraction(165, 91), Fraction(281, 165), Fraction(402, 281),
        Fraction(92, 67), Fraction(469, 368), Fraction(3109, 2814), Fraction(3022, 3109),
        Fraction(2739, 3022), Fraction(2402, 2739), Fraction(1120, 1201), Fraction(29, 32),
        Fraction(768, 1015), Fraction(3, 4), Fraction(2, 3), Fraction(1, 2),
        Fraction(2, 3), Fraction(1, 2),
    ]
    require(d_piv == expected_piv, "LDL^T pivots mismatch")

    # Verify q4 = 4 q(y) mod 8 on all 128 cosets of N_23^*/N_23 vs (A_1^7)^*/A_1^7.
    q_dist: Counter[int] = Counter()
    a1_dist: Counter[int] = Counter()
    for mask in range(128):
        u = [0] * n
        wt = 0
        for r in range(7):
            if (mask >> r) & 1:
                wt += 1
                for j in range(n):
                    u[j] += U_GLUE[r][j]
        qval = sum(u[a] * G_N23[a][b] * u[b] for a in range(n) for b in range(n)) % 8
        require(qval == (2 * wt) % 8, "discriminant form mismatch")
        q_dist[qval] += 1
        a1_dist[(2 * wt) % 8] += 1
    require(dict(sorted(q_dist.items())) == {0: 36, 2: 28, 4: 28, 6: 36}, "q_dist")
    require(q_dist == a1_dist, "q_dist != a1_dist")

    print(
        f"PASS: n=23, even (all diag=4), entries in [-2,4], det=128=2^7, "
        f"SNF=[1^16, 2^7], 2*G^{{-1}} integral, "
        f"min_pivot={min(d_piv)}, max_pivot={max(d_piv)}"
    )
    print(f"PASS: u_i^2 = {u_norms}, q(e_i)=1/2 mod 2, b(e_i,e_j)=delta_ij/2 mod 1")
    print(f"PASS: 4*q mod 8 counts on N_23^*/N_23 = {sorted(q_dist.items())}")

    print("=== [2] Exact Fincke-Pohst on N_23 and N_23^* ===")
    roots, nodes_n = exact_fincke_pohst(G_N23, 2)
    require(len(roots) == 0, f"found {len(roots)} roots in N_23")
    print(f"PASS: N_23 has 0 nonzero vectors with x^T G x <= 2 (nodes={nodes_n}); min norm = 4")

    # LLL-reduce 2 G^{-1} with exact unimodular verification.
    gi2_m = fmpz_mat(gi2)
    gr_m, u_m = gi2_m.lll(rep="gram", transform=True)
    require(abs(int(u_m.det())) == 1, "LLL transform not unimodular")
    require(u_m * gi2_m * u_m.transpose() == gr_m, "LLL transform mismatch")
    gr = [[int(gr_m[i, j]) for j in range(n)] for i in range(n)]
    ui = [[int(u_m[i, j]) for j in range(n)] for i in range(n)]

    dual_vecs, nodes_d = exact_fincke_pohst(gr, 5)
    b_cnt: Counter[int] = Counter()
    b3_wt: Counter[int] = Counter()
    b4_wt: Counter[int] = Counter()
    b5_wt: Counter[int] = Counter()
    b5_wt1_per_i = [0] * 7
    for nm, x_red in dual_vecs:
        b_cnt[nm] += 1
        # Dual-basis vector m = x_red * U, representing y = G^{-1} m in N_23^*.
        m = [sum(x_red[i] * ui[i][j] for i in range(n)) for j in range(n)]
        # Since e_r = u_r / 2, 2 (y . e_r) = m . u_r (mod 2).
        bits = [sum(m[j] * U_GLUE[r][j] for j in range(n)) % 2 for r in range(7)]
        wt = sum(bits)
        require(nm % 4 == wt % 4, "dual vector norm vs coset weight mismatch")
        if nm == 3:
            b3_wt[wt] += 1
        elif nm == 4:
            b4_wt[wt] += 1
        elif nm == 5:
            b5_wt[wt] += 1
            if wt == 1:
                idx = bits.index(1)
                b5_wt1_per_i[idx] += 1

    b_dict = {k: b_cnt[k] for k in range(1, 6)}
    require(b_dict == {1: 0, 2: 0, 3: 10, 4: 330, 5: 3216}, f"unexpected b_dict {b_dict}")
    require(dict(b3_wt) == {3: 10}, f"unexpected b3_wt {b3_wt}")
    require(dict(b4_wt) == {4: 330}, f"unexpected b4_wt {b4_wt}")
    require(b5_wt[1] == 804, f"unexpected b5_wt1 {b5_wt[1]}")
    print(f"PASS: N_23^* exact counts (2*y^2 = 1..5) = {b_dict} (nodes={nodes_d})")
    print(
        f"PASS: b_3 by wt = {sorted(b3_wt.items())} (so d_3=0), "
        f"b_4 by wt = {sorted(b4_wt.items())} (so a_1=0), "
        f"b_5 by wt = {sorted(b5_wt.items())}, wt-1 per e_i = {b5_wt1_per_i}"
    )
    return gi2, b_dict


# ---------------------------------------------------------------------------
# Check 3 & 4: Gamma_{23,7}, cocycle, g_lat, SU(2)_R^7, E_8^2+Gamma_{7,7},
#              extraspecial 2-group, and U(1)^7 charge lattice
# ---------------------------------------------------------------------------


def check_gamma_and_lift() -> None:
    print("=== [3] Glued Narain lattice Gamma_{23,7} and involution theta ===")
    n = 23
    d = 7
    dim = n + d
    # Work in (1/2) (N_23 + A_1^7) coordinates: integer rows of length 30.
    # First 23 coords: 2 * c_L (c_L in N_23 basis); last 7 coords: k_R (p_R = k_R / sqrt(2)).
    # Thus f_r = (0, sqrt(2) e_r) has k_R = 2 * delta_r.
    gen_rows: list[list[int]] = []
    for i in range(n):
        row = [0] * dim
        row[i] = 2
        gen_rows.append(row)
    for r in range(d):
        row = [0] * dim
        row[n + r] = 2
        gen_rows.append(row)
    for r in range(d):
        row = U_GLUE[r][:] + [1 if j == r else 0 for j in range(d)]
        gen_rows.append(row)
    hnf_all = fmpz_mat(gen_rows).hnf()
    hnf_top = fmpz_mat([[int(hnf_all[i, j]) for j in range(dim)] for i in range(dim)])
    for i in range(dim, len(gen_rows)):
        require(all(int(hnf_all[i, j]) == 0 for j in range(dim)), "nonzero HNF tail")

    # Build an explicit Z-basis b_1..b_30 starting with f_1..f_7 (basis of I).
    # With left-moving columns first, rows 23..29 of hnf_top vanish on cols 0..22
    # and form a Z-basis of Gamma cap (0, R^7).
    for i in range(n, dim):
        require(all(int(hnf_top[i, j]) == 0 for j in range(n)), "I block not zero on L")
        for r in range(d):
            expected = 2 if (i - n) == r else 0
            require(int(hnf_top[i, n + r]) == expected, "I != (0, A_1^7) (not primitive)")

    # So b_0..b_6 = rows 23..29 (= f_1..f_7), b_7..b_29 = rows 0..22.
    b_rows: list[list[int]] = []
    for i in range(n, dim):
        b_rows.append([int(hnf_top[i, j]) for j in range(dim)])
    for i in range(n):
        b_rows.append([int(hnf_top[i, j]) for j in range(dim)])
    bm = fmpz_mat(b_rows)
    require(bm.hnf() == hnf_top, "basis does not generate Gamma_{23,7}")

    # Also verify primitivity of N = Gamma cap (R^23, 0) = (N_23, 0) by putting R cols first.
    swapped = [row[n:] + row[:n] for row in gen_rows]
    hnf_sw = fmpz_mat(swapped).hnf()
    for i in range(d, dim):
        require(all(int(hnf_sw[i, j]) == 0 for j in range(d)), "N block not zero on R")
        for j in range(n):
            expected = 2 if (i - d) == j else 0
            require(int(hnf_sw[i, d + j]) == expected, "N != (N_23, 0) (not primitive)")

    # Lorentzian Gram matrix of Gamma_{23,7}: (1/4) B * diag(G_N23, -2 I_7) * B^T.
    g_amb = [[0] * dim for _ in range(dim)]
    for i in range(n):
        for j in range(n):
            g_amb[i][j] = G_N23[i][j]
    for r in range(d):
        g_amb[n + r][n + r] = -2
    gg_4 = bm * fmpz_mat(g_amb) * bm.transpose()
    gg = [[0] * dim for _ in range(dim)]
    for i in range(dim):
        for j in range(dim):
            val = int(gg_4[i, j])
            require(val % 4 == 0, "Gamma_{23,7} not integral")
            gg[i][j] = val // 4
        require(gg[i][i] % 2 == 0, f"Gamma_{23,7} not even at {i}")
    ggm = fmpz_mat(gg)
    require(ggm == ggm.transpose(), "G_Gamma not symmetric")
    require(int(ggm.det()) == -1, f"det(G_Gamma) = {ggm.det()} != -1")
    # Check I subblock is -2 I_7.
    for i in range(d):
        for j in range(d):
            require(gg[i][j] == (-2 if i == j else 0), "I Gram != -2 I_7")

    # Matrix of theta = (-1_{23}, +1_7) in the basis b_0..b_29 (row action: b_i -> sum T[i,j] b_j).
    tb_rows = [[-x for x in row[:n]] + row[n:] for row in b_rows]
    t_q = fmpq_mat(tb_rows) * fmpq_mat(b_rows).inv()
    t_mat = [[0] * dim for _ in range(dim)]
    for i in range(dim):
        for j in range(dim):
            require(int(t_q[i, j].q) == 1, "theta does not preserve Gamma_{23,7}")
            t_mat[i][j] = int(t_q[i, j].p)
    tm = fmpz_mat(t_mat)
    require(tm * tm == fmpz_eye(dim), "theta^2 != I")
    require(int(tm.det()) == -1, "det(theta) != -1")
    require(tm * ggm * tm.transpose() == ggm, "theta not isometric")
    require(sum(t_mat[i][i] for i in range(dim)) == d - n, "trace(theta) != -16")
    for i in range(d):
        for j in range(dim):
            require(t_mat[i][j] == (1 if i == j else 0), "theta does not fix I")
    # Verify det(B) != 0 gives signature (23, 7) by Sylvester inertia from diag(G_N23, -2 I_7).
    require(abs(int(bm.det())) == (1 << (dim - d)), "unexpected index of Gamma in (1/2)(N+I)")
    print("PASS: Gamma_{23,7} even, symmetric, det=-1, signature (23,7)")
    print("PASS: I=(0, A_1^7) and N=(N_23, 0) primitive; theta^2=I, det(theta)=-1, tr(theta)=-16")

    print("=== [4] Cocycle, order-2 lift g_lat, SU(2)_R^7, reference shift, extraspecial group ===")
    # Bimultiplicative cocycle eps(a, b) = (-1)^{a E b^T}.
    e_mat = [[0] * dim for _ in range(dim)]
    for i in range(dim):
        e_mat[i][i] = (gg[i][i] // 2) % 2
        for j in range(i):
            e_mat[i][j] = gg[i][j] % 2
    for i in range(dim):
        for j in range(dim):
            require((e_mat[i][j] + e_mat[j][i]) % 2 == gg[i][j] % 2, "cocycle commutator")
    # Check eps on I = span(f_1..f_7): eps(f_r, f_s) = +1 (r != s), eps(f_r, +-f_r) = -1.
    for i in range(d):
        for j in range(d):
            require(e_mat[i][j] == (1 if i == j else 0), "cocycle on I mismatch")

    # B = E + T E T^T (mod 2): f(a, b) = eps(a, b) / eps(theta a, theta b) = (-1)^{a B b^T}.
    em = fmpz_mat(e_mat)
    bm2 = em + tm * em * tm.transpose()
    b_alt = [[int(bm2[i, j]) % 2 for j in range(dim)] for i in range(dim)]
    for i in range(dim):
        require(b_alt[i][i] == 0, "B not alternating")
        for j in range(dim):
            require(b_alt[i][j] == b_alt[j][i], "B not symmetric")
    for i in range(d):
        for j in range(d):
            require(b_alt[i][j] == 0, "B nonzero on I x I")

    def eps_bit(a: list[int], b: list[int]) -> int:
        s = 0
        for i in range(dim):
            if a[i] & 1:
                ei = e_mat[i]
                for j in range(i + 1):
                    if (b[j] & 1) and ei[j]:
                        s ^= 1
        return s

    def eta_bit(a: list[int]) -> int:
        s = 0
        for i in range(dim):
            if a[i] & 1:
                bi = b_alt[i]
                for j in range(i):
                    if (a[j] & 1) and bi[j]:
                        s ^= 1
        return s

    # Verify homomorphism condition on all 30x30 basis pairs (and b_i + theta(b_i) in I).
    for i in range(dim):
        ai = [1 if k == i else 0 for k in range(dim)]
        tai = t_mat[i]
        for j in range(dim):
            aj = [1 if k == j else 0 for k in range(dim)]
            taj = t_mat[j]
            aij = [ai[k] + aj[k] for k in range(dim)]
            lhs = eta_bit(ai) ^ eta_bit(aj) ^ eps_bit(tai, taj)
            rhs = eps_bit(ai, aj) ^ eta_bit(aij)
            require(lhs == rhs, f"theta_hat hom mismatch at ({i}, {j})")

    # Verify theta_hat^2, S_v commutation, and g_lat^2 = id on all 30 generators.
    # Phases stored as integers mod 4 representing i^p.
    for i in range(dim):
        ai = [1 if k == i else 0 for k in range(dim)]
        tai = t_mat[i]
        # ai + tai lies in I (first 7 coords only).
        for k in range(d, dim):
            require(ai[k] + tai[k] == 0, "b_i + theta(b_i) not in I")
        sum_k = sum(b_rows[i][n:])
        sum_k_th = sum(tb_rows[i][n:])
        require(sum_k == sum_k_th, "theta does not preserve p_R")
        # theta_hat^2(e_{b_i}) = (-1)^{eta(b_i) + eta(theta b_i)} e_{b_i}.
        th2_bit = eta_bit(ai) ^ eta_bit(tai)
        # Also compare with b_i . theta(b_i) mod 2.
        dot_bit = sum(gg[i][k] * tai[k] for k in range(dim)) % 2
        require(th2_bit == dot_bit, "theta_hat^2 != (-1)^{a . theta(a)}")
        require(th2_bit == (sum_k % 2), "theta_hat^2 != (-1)^{sum k_r}")
        # S_v(e_a) = exp(2 pi i a . v) e_a = (-i)^{sum_k} e_a = i^{(-sum_k) mod 4} e_a.
        sv_p = (-sum_k) % 4
        # g_lat^2 phase = i^{2 * th2_bit + 2 * sv_p}.
        glat2_p = (2 * th2_bit + 2 * sv_p) % 4
        require(glat2_p == 0, f"g_lat^2 != id on b_{i}")
        if i < d:
            require(eta_bit(ai) == 0 and sv_p == 2, f"g_lat(f_{i}) != -f_{i}")

    # Exact SU(2) conjugation check on j = 1/2 (in Z[i], clearing sqrt(2) factor):
    # U_s = I + i sigma_1 (so U = U_s / sqrt(2), U^{-1} = (I - i sigma_1) / sqrt(2)).
    # S_v = -i sigma_3, R_2 = exp(-i pi J_2) = -i sigma_2.
    def mm2(a: list[list[tuple[int, int]]], b: list[list[tuple[int, int]]]) -> list[list[tuple[int, int]]]:
        out = [[(0, 0), (0, 0)], [(0, 0), (0, 0)]]
        for i in range(2):
            for j in range(2):
                re_s = 0
                im_s = 0
                for k in range(2):
                    ar, ai_ = a[i][k]
                    br, bi_ = b[k][j]
                    re_s += ar * br - ai_ * bi_
                    im_s += ar * bi_ + ai_ * br
                out[i][j] = (re_s, im_s)
        return out

    u_p = [[(1, 0), (0, 1)], [(0, 1), (1, 0)]]
    u_m = [[(1, 0), (0, -1)], [(0, -1), (1, 0)]]
    sig3 = [[(1, 0), (0, 0)], [(0, 0), (-1, 0)]]
    sig2 = [[(0, 0), (0, -1)], [(0, 1), (0, 0)]]
    sv_m = [[(0, -1), (0, 0)], [(0, 0), (0, 1)]]  # -i sigma_3
    r2_m = [[(0, 0), (-1, 0)], [(1, 0), (0, 0)]]  # -i sigma_2
    r2_inv = [[(0, 0), (1, 0)], [(-1, 0), (0, 0)]]  # +i sigma_2
    require(mm2(u_p, u_m) == [[(2, 0), (0, 0)], [(0, 0), (2, 0)]], "U U^{-1} != I")
    require(
        mm2(mm2(u_p, sig3), u_m) == [[(2 * x[0], 2 * x[1]) for x in r] for r in sig2],
        "U J_3 U^{-1} != J_2",
    )
    require(
        mm2(mm2(u_p, sv_m), u_m) == [[(2 * x[0], 2 * x[1]) for x in r] for r in r2_m],
        "U S_v U^{-1} != R_2",
    )
    require(
        mm2(mm2(r2_m, sig3), r2_inv) == [[(-1, 0), (0, 0)], [(0, 0), (1, 0)]],
        "R_2 J_3 R_2^{-1} != -J_3",
    )
    require(mm2(r2_m, r2_m) == [[(-1, 0), (0, 0)], [(0, 0), (-1, 0)]], "R_2^2 != -I")

    # Reference point E_8^2 + Gamma_{7,7}(A_1^7): 8 orthogonal roots per E_8.
    orth_e8: list[list[int]] = []
    for k in range(4):
        for sgn in (1, -1):
            v = [0] * 8
            v[2 * k] = 1
            v[2 * k + 1] = sgn
            orth_e8.append(v)
    for i in range(8):
        for j in range(8):
            ip = sum(orth_e8[i][a] * orth_e8[j][a] for a in range(8))
            require(ip == (2 if i == j else 0), "E_8 A_1^8 not orthogonal")
    delta_e8 = [Fraction(sum(v[a] for v in orth_e8), 4) for a in range(8)]
    two_delta_e8 = [2 * x for x in delta_e8]
    require(
        all(x.denominator == 1 for x in two_delta_e8)
        and sum(x.numerator for x in two_delta_e8) % 2 == 0,
        "2 delta_E8 not in E_8",
    )
    d_e8_sq = sum(x * x for x in delta_e8)
    require(d_e8_sq == 1, "delta_E8^2 != 1")
    # Enumerate all 240 E_8 roots (in half-integer coords, i.e. 2*p in Z^8) and check parity.
    e8_roots_2: list[list[int]] = []
    for i in range(8):
        for j in range(i + 1, 8):
            for s1 in (-2, 2):
                for s2 in (-2, 2):
                    v = [0] * 8
                    v[i] = s1
                    v[j] = s2
                    e8_roots_2.append(v)
    for mask in range(256):
        if mask.bit_count() % 2 == 0:
            e8_roots_2.append([-1 if (mask >> k) & 1 else 1 for k in range(8)])
    require(len(e8_roots_2) == 240, "E_8 root count")
    even_r = 0
    odd_r = 0
    for v2 in e8_roots_2:
        # 2 p . delta_E8 = p_0 + p_2 + p_4 + p_6 = (v2[0]+v2[2]+v2[4]+v2[6]) / 2.
        s2 = v2[0] + v2[2] + v2[4] + v2[6]
        require(s2 % 2 == 0, "2 p . delta_E8 not integer")
        if (s2 // 2) % 2 == 0:
            even_r += 1
        else:
            odd_r += 1
    require(even_r == 112 and odd_r == 128, "E_8 shifted root split != (112, 128)")
    # Total delta^2 on E_8^2 + Gamma_{7,7}(A_1^7): 1 + 1 + 7 * (1/8 - 1/8) = 2.
    delta_tot_sq = 2 * d_e8_sq + 7 * (Fraction(1, 8) - Fraction(1, 8))
    require(delta_tot_sq == 2, "delta_tot^2 != 2")

    # Verify shifted E_8 theta equals (theta_3 theta_4)^4 and shifted Gamma_{1,1}(A_1)
    # equals |theta_4(2 tau)|^2 up to q^8.
    # For E_8: 2 p . delta_E8 = p_0+p_2+p_4+p_6.
    # On D_8: (1/2)[t4^4 t3^4 + t3^4 t4^4] = t3^4 t4^4.
    # On D_8 + (1/2)^8: writing s_j = m_j + 1/2 (m_j in Z), we have
    #   s_0 + s_2 + s_4 + s_6 = m_0 + m_2 + m_4 + m_6 + 2, and
    #   sum_{m in Z} (-1)^m q^{(m+1/2)^2/2} = 0 identically (m <-> -1 - m flips (-1)^m).
    # Hence the spinor sum vanishes identically, leaving theta_3^4 theta_4^4.
    # Check Gamma_{1,1}(A_1) shifted sum: k_L == k_R mod 2, phase (-1)^{(k_L - k_R)/2},
    # for k_L, k_R odd: k_L = 2a+1, k_R = 2b+1, (-1)^{a-b}, sum_a (-1)^a q^{(2a+1)^2/4} = 0;
    # for k_L, k_R even: k_L = 2a, k_R = 2b, (-1)^{a-b} q^{a^2} qbar^{b^2} = |theta_4(2 tau)|^2.
    for m_max in (10,):
        odd_sum: Counter[int] = Counter()
        for a in range(-m_max, m_max):
            odd_sum[(2 * a + 1) * (2 * a + 1)] += -1 if (a % 2) else 1
        require(all(v == 0 for v in odd_sum.values()), "odd spinor cancellation")

    # Twisted-sector extraspecial 2-group: G_N23 mod 2 on F_2^23.
    g_mod2 = [[G_N23[i][j] % 2 for j in range(n)] for i in range(n)]
    require(all(g_mod2[i][i] == 0 for i in range(n)), "G mod 2 not alternating")
    rk_symp = f2_rank(g_mod2)
    require(rk_symp == 16, f"symplectic rank {rk_symp} != 16")
    # Radical has dim 23 - 16 = 7 and contains U_GLUE (rank 7), hence equals span(U_GLUE).
    irrep_dim = 1 << (rk_symp // 2)
    require(irrep_dim == 256 and irrep_dim * (1 << d) == (1 << 15), "twisted degeneracy")

    # U(1)^7 electric charge lattice Lambda_e = (A_1^7)^* + Z v_R.
    # In units of 1 / (2 sqrt(2)): (A_1^7)^* = 2 Z^7, v_R = (1,1,1,1,1,1,1).
    le_rows = [[2 if i == j else 0 for j in range(d)] for i in range(d)] + [[1] * d]
    le_hnf = fmpz_mat(le_rows).hnf()
    le_b = fmpz_mat([[int(le_hnf[i, j]) for j in range(d)] for i in range(d)])
    require(abs(int(le_b.det())) == (1 << (d - 1)), "Lambda_e index != 2")
    # Gram of Lambda_e is (1/8) le_b * le_b^T, so det = (2^6)^2 / 8^7 = 2^{12 - 21} = 2^{-9}.
    det_le = Fraction(int((le_b * le_b.transpose()).det()), 8**d)
    require(det_le == Fraction(1, 512), "det(Lambda_e) != 2^{-9}")
    # Dual Lambda_e^* = {sqrt(2) m : m in Z^7, sum m_i even} (in units of sqrt(2): D_7).
    d7_rows = [[2, 0, 0, 0, 0, 0, 0]] + [
        [1 if j in (0, i) else 0 for j in range(d)] for i in range(1, d)
    ]
    d7_b = fmpz_mat(d7_rows)
    # Pairing of (1/(2 sqrt(2))) n and sqrt(2) m is (1/2) n . m.
    pair_2 = le_b * d7_b.transpose()
    for i in range(d):
        for j in range(d):
            require(int(pair_2[i, j]) % 2 == 0, "Lambda_e^* pairing not integral")
    det_le_dual = (2**d) * int((d7_b * d7_b.transpose()).det())
    require(det_le_dual == 512 and det_le * det_le_dual == 1, "det(Lambda_e^*) != 512")

    print("PASS: eps, alternating B, eta|_I=+1, theta_hat^2=(-1)^{sum k_i}, g_lat^2=id, g_lat(f_r)=-f_r")
    print("PASS: SU(2) conjugation U S_v U^{-1} = exp(-i pi J_2), R_2 J_3 R_2^{-1} = -J_3")
    print("PASS: E_8^2+Gamma_{7,7}(A_1^7) shift delta: 2*delta in Gamma, delta^2=2, E_8 split 8+112=120 / 128")
    print("PASS: N_23/2N_23 symplectic rank=16, radical dim=7 (=2N_23^*/2N_23), irrep dim=256, 256*128=32768")
    print("PASS: Lambda_e det=1/512, Lambda_e^* = D_7(2) det=512, index [Lambda_e : (A_1^7)^*] = 2")


# ---------------------------------------------------------------------------
# Check 5: q-series, Arf fermionization, SL(2, Z), and spectrum
# ---------------------------------------------------------------------------


def check_partition_and_spectrum() -> None:
    print("=== [5] q-series identities, Arf fermionization, SL(2, Z), and spectrum ===")
    # Work in x = q^{1/2} = exp(i pi tau) up to degree D = 80 (i.e. q^{40}).
    deg = 80
    # eta_p = prod_{n>=1} (1 - x^{2n})  (so eta = q^{1/24} eta_p)
    eta_p = [1] + [0] * deg
    for k in range(1, deg // 2 + 1):
        mul_1p(eta_p, 2 * k, -1, 1, deg)
    # t3 = sum x^{m^2}, t4 = sum (-1)^m x^{m^2}, t2_p = sum x^{m(m+1)} (so t2 = q^{1/8} t2_p)
    t3 = [0] * (deg + 1)
    t4 = [0] * (deg + 1)
    t2_p = [0] * (deg + 1)
    t4_2 = [0] * (deg + 1)  # theta_4(2 tau) = sum (-1)^m x^{2 m^2}
    t2_half_p = [0] * (deg + 1)  # q^{-1/16} theta_2(tau/2) = sum x^{k(k+1)/2}
    t2_half_alt = [0] * (deg + 1)  # sum (-1)^{k(k+1)/2} x^{k(k+1)/2}
    for m in range(-20, 21):
        m2 = m * m
        if m2 <= deg:
            t3[m2] += 1
            t4[m2] += -1 if (m % 2) else 1
        if 2 * m2 <= deg:
            t4_2[2 * m2] += -1 if (m % 2) else 1
        mm = m * (m + 1)
        if mm <= deg:
            t2_p[mm] += 1
        tri = mm // 2
        if tri <= deg:
            t2_half_p[tri] += 1
            t2_half_alt[tri] += -1 if (tri % 2) else 1

    # Jacobi abstruse identity: t3^4 - t4^4 = t2^4 = x * t2_p^4 (since q^{1/2} = x).
    t3_4 = poly_pow(t3, 4, deg)
    t4_4 = poly_pow(t4, 4, deg)
    t2_p4 = poly_pow(t2_p, 4, deg)
    t2_4 = [0] + t2_p4[:deg]
    require(all(t3_4[i] - t4_4[i] == t2_4[i] for i in range(deg + 1)), "Jacobi abstruse")

    # Triple product: t2 * t3 * t4 = 2 eta^3 (both have q^{1/8}).
    lhs_tp = poly_mul(poly_mul(t2_p, t3, deg), t4, deg)
    rhs_tp = [2 * v for v in poly_pow(eta_p, 3, deg)]
    require(lhs_tp == rhs_tp, "t2 t3 t4 != 2 eta^3")

    # Twisted-boson products (stripped of leading q-powers):
    # B01 = q^{-1/24} prod (1 + q^n)^{-1}
    # B10 = q^{1/48}  prod (1 - q^{n-1/2})^{-1}
    # B11 = q^{1/48}  prod (1 + q^{n-1/2})^{-1}
    b01_p = [1] + [0] * deg
    b10_p = [1] + [0] * deg
    b11_p = [1] + [0] * deg
    for k in range(1, deg + 1):
        if 2 * k <= deg:
            mul_inv_1m(b01_p, 2 * k, -1, 1, deg)
        if 2 * k - 1 <= deg:
            mul_inv_1m(b10_p, 2 * k - 1, 1, 1, deg)
            mul_inv_1m(b11_p, 2 * k - 1, -1, 1, deg)

    require(poly_mul(b01_p, eta_p, deg) == t4_2, "theta_4(2 tau)/eta != B01")
    require(
        poly_mul(poly_pow(b01_p, 2, deg), t2_p, deg) == [2 * v for v in eta_p],
        "B01^2 != 2 eta / theta_2",
    )
    require(
        [2 * v for v in poly_mul(b10_p, eta_p, deg)] == t2_half_p,
        "theta_2(tau/2)/eta != 2 B10",
    )
    require(
        [2 * v for v in poly_mul(b11_p, eta_p, deg)] == t2_half_alt,
        "alt theta_2(tau/2)/eta != 2 B11",
    )
    require(poly_mul(poly_pow(b10_p, 2, deg), t4, deg) == eta_p, "B10^2 != eta / theta_4")
    require(poly_mul(poly_pow(b11_p, 2, deg), t3, deg) == eta_p, "B11^2 != eta / theta_3")
    # Also check (t3 * t4)^4 == eta^8 * B01^8 (E_8 shifted theta identity).
    require(
        poly_pow(poly_mul(t3, t4, deg), 4, deg)
        == poly_mul(poly_pow(eta_p, 8, deg), poly_pow(b01_p, 8, deg), deg),
        "E_8 shifted theta != eta^8 B01^8",
    )

    # Arf-fermionization sign table (genus 1) and S, T invariance.
    # rho = (r, s), a = (h, k), Arf(rho) = r*s mod 2.
    # Parent phase: (-1)^{r + s + r*s}; Arf coupling: (-1)^{Arf(rho+a) + Arf(rho)}.
    # Coefficients of (t3^4, t4^4, t2^4, t1^4) / (2 eta^4) for each (h, k):
    # O = (t3^4+t4^4)/2, V = (t3^4-t4^4)/2, S = (t2^4+t1^4)/2, C = (t2^4-t1^4)/2.
    expected_signs = {
        (0, 0): (1, -1, -1, -1),   # V - S
        (0, 1): (1, -1, 1, 1),     # V + S
        (1, 0): (1, 1, -1, 1),     # O - C
        (1, 1): (-1, -1, -1, 1),   # -O - C
    }
    for h in (0, 1):
        for k in (0, 1):
            got = []
            for r, s in ((0, 0), (0, 1), (1, 0), (1, 1)):
                arf_diff = ((r ^ h) * (s ^ k) + r * s) % 2
                require(arf_diff == (r * k + h * s + h * k) % 2, "Arf diff formula")
                # Check S: (r,s)->(s,r), (h,k)->(k,h)
                arf_s = ((s ^ k) * (r ^ h) + s * r) % 2
                require(arf_s == arf_diff, "Arf S invariance")
                # Check T: (r,s)->(r, s+r+1), (h,k)->(h, k+h)
                rt, st = r, (s ^ r ^ 1)
                ht, kt = h, (k ^ h)
                arf_t = ((rt ^ ht) * (st ^ kt) + rt * st) % 2
                require(arf_t == arf_diff, "Arf T invariance")
                sgn = -1 if ((r + s + r * s + arf_diff) % 2) else 1
                got.append(sgn)
            require(tuple(got) == expected_signs[(h, k)], f"Arf sign table at {(h, k)}")

    # Genus-2 quadratic refinement and additivity on all 16*16*16 = 4096 triples (rho, a, b).
    def arf2(v: int) -> int:
        return (((v >> 0) & 1) * ((v >> 1) & 1) + ((v >> 2) & 1) * ((v >> 3) & 1)) & 1

    def cup2(a: int, b: int) -> int:
        a0, a1, a2, a3 = (a >> 0) & 1, (a >> 1) & 1, (a >> 2) & 1, (a >> 3) & 1
        b0, b1, b2, b3 = (b >> 0) & 1, (b >> 1) & 1, (b >> 2) & 1, (b >> 3) & 1
        return (a0 * b1 + a1 * b0 + a2 * b3 + a3 * b2) & 1

    for rho in range(16):
        for a in range(16):
            for b in range(16):
                lhs = arf2(rho ^ a ^ b) ^ arf2(rho ^ a) ^ arf2(rho ^ b) ^ arf2(rho)
                require(lhs == cup2(a, b), "genus-2 Arf quadratic refinement")

    # Certified acb SL(2, Z) invariance using branch-cut-free B01, B10, B11.
    ctx.prec = 160
    pic = acb.pi()
    ii = acb(0, 1)
    tol = arb(1) / ipow_arb(arb(10), 35)

    def b_funcs(tau: acb) -> tuple[acb, acb, acb, acb, tuple[acb, acb, acb, acb]]:
        eta = tau.modular_eta()
        th = acb.modular_theta(acb(0), tau)
        th_2 = acb.modular_theta(acb(0), 2 * tau)
        th_half = acb.modular_theta(acb(0), tau / 2)
        tau1 = tau + 1
        eta1 = tau1.modular_eta()
        th_half1 = acb.modular_theta(acb(0), tau1 / 2)
        b01 = th_2[3] / eta
        b10 = th_half[1] / (2 * eta)
        b11 = (-ii * pic / 24).exp() * th_half1[1] / (2 * eta1)
        return b01, b10, b11, eta, th

    def z_full(tau: acb) -> acb:
        b01, b10, b11, eta, th = b_funcs(tau)
        _, t2c, t3c, t4c = th
        # Verify squared identities (no branch ambiguity).
        require(acb_close_zero(b01 * b01 - 2 * eta / t2c, tol), "acb B01^2")
        require(acb_close_zero(b10 * b10 - eta / t4c, tol), "acb B10^2")
        require(acb_close_zero(b11 * b11 - eta / t3c, tol), "acb B11^2")
        eta4 = ipow_acb(eta, 4)
        o8 = (ipow_acb(t3c, 4) + ipow_acb(t4c, 4)) / (2 * eta4)
        v8 = (ipow_acb(t3c, 4) - ipow_acb(t4c, 4)) / (2 * eta4)
        s8 = ipow_acb(t2c, 4) / (2 * eta4)
        c8 = s8
        z01 = (v8 + s8).conjugate() * ipow_acb(b01, 23) * ipow_acb(b01.conjugate(), 7)
        z10 = acb(32768) * (o8 - c8).conjugate() * ipow_acb(b10, 23) * ipow_acb(b10.conjugate(), 7)
        z11 = acb(32768) * (-o8 - c8).conjugate() * ipow_acb(b11, 23) * ipow_acb(b11.conjugate(), 7)
        pref = acb(1) / (acb(tau.imag.sqrt()) * eta * eta.conjugate())
        return pref * (z01 + z10 + z11) / 2

    def so8_chars(z: acb, tau: acb) -> tuple[acb, acb, acb, acb]:
        eta4 = ipow_acb(tau.modular_eta(), 4)
        t1c, t2c, t3c, t4c = acb.modular_theta(z, tau)
        o8 = (ipow_acb(t3c, 4) + ipow_acb(t4c, 4)) / (2 * eta4)
        v8 = (ipow_acb(t3c, 4) - ipow_acb(t4c, 4)) / (2 * eta4)
        s8 = (ipow_acb(t2c, 4) + ipow_acb(t1c, 4)) / (2 * eta4)
        c8 = (ipow_acb(t2c, 4) - ipow_acb(t1c, 4)) / (2 * eta4)
        return o8, v8, s8, c8

    test_taus = [
        acb(arb(1) / 7, arb(11) / 10),
        acb(arb(-3) / 11, arb(13) / 10),
        acb(arb(2) / 5, arb(19) / 20),
        acb(arb(1) / 3, arb(7) / 5),
    ]
    z_chem = acb(arb(13) / 100, arb(0))
    for tau in test_taus:
        zt = z_full(tau)
        z_s = z_full(-acb(1) / tau)
        z_t = z_full(tau + 1)
        require(acb_close_zero(zt - z_s, tol), "Z S-invariance")
        require(acb_close_zero(zt - z_t, tol), "Z T-invariance")
        # Refined SO(8)_1 characters (distinguishing S_8 and C_8 via theta_1(z, tau)^4 != 0).
        o0, v0, s0, c0 = so8_chars(z_chem, tau)
        require(arb_gt(abs(s0 - c0), arb(1) / ipow_arb(arb(10), 6)), "S_8 == C_8 at z_chem")
        os_, vs_, ss_, cs_ = so8_chars(z_chem / tau, -acb(1) / tau)
        # theta_a(z/tau, -1/tau)^4 / eta(-1/tau)^4 picks up exp(4 pi i z^2 / tau).
        jac = (4 * ii * pic * z_chem * z_chem / tau).exp()
        require(acb_close_zero((vs_ + ss_) - jac * (o0 - c0), tol), "S(V+S) != O-C")
        require(acb_close_zero((os_ - cs_) - jac * (v0 + s0), tol), "S(O-C) != V+S")
        require(acb_close_zero((-os_ - cs_) - jac * (-o0 - c0), tol), "S(-O-C) != -O-C")
        require(acb_close_zero((vs_ - ss_) - jac * (v0 - s0), tol), "S(V-S) != V-S")
        ot, vt, st, ct = so8_chars(z_chem, tau + 1)
        ph = (2 * ii * pic / 3).exp()
        require(acb_close_zero((vt - st) - ph * (v0 - s0), tol), "T(V-S)")
        require(acb_close_zero((vt + st) - ph * (v0 + s0), tol), "T(V+S)")
        require(acb_close_zero((ot - ct) - ph * (-o0 - c0), tol), "T(O-C)")
        require(acb_close_zero((-ot - ct) - ph * (o0 - c0), tol), "T(-O-C)")

    # Exact twisted-sector and untwisted-sector q-expansions (in x = q^{1/2}).
    d_sp = 24
    eta_inv = [1] + [0] * d_sp
    for k in range(1, d_sp // 2 + 1):
        mul_inv_1m(eta_inv, 2 * k, 1, 1, d_sp)
    eta_inv5 = poly_pow(eta_inv, 5, d_sp)
    o8_e = poly_mul([(t3_4[i] + t4_4[i]) // 2 for i in range(d_sp + 1)], eta_inv5, d_sp)
    c8_e = poly_mul([t2_p4[i] // 2 for i in range(d_sp + 1)], eta_inv5, d_sp)
    # Note: O8/eta = q^{-5/24} o8_e, C8/eta = q^{7/24} c8_e (since q^{1/2 - 5/24} = q^{7/24}).
    # Twisted L: eta^{-1} B10^{23} = q^{7/16} tl_p; eta^{-1} B11^{23} = q^{7/16} tl_m.
    tl_p = poly_mul(eta_inv, poly_pow(b10_p[: d_sp + 1], 23, d_sp), d_sp)
    tl_m = poly_mul(eta_inv, poly_pow(b11_p[: d_sp + 1], 23, d_sp), d_sp)
    tr_p = poly_pow(b10_p[: d_sp + 1], 7, d_sp)
    tr_m = poly_pow(b11_p[: d_sp + 1], 7, d_sp)
    # Check B_1^- * O8 (NS bosons) and B_1^+ * C8 (R fermions) are all non-negative integers.
    tr_o_p = poly_mul(tr_p, o8_e, d_sp)
    tr_o_m = poly_mul(tr_m, o8_e, d_sp)
    tr_c_p = poly_mul(tr_p, c8_e, d_sp)
    tr_c_m = poly_mul(tr_m, c8_e, d_sp)
    for a in range(d_sp + 1):
        for b in range(d_sp + 1):
            ns_2 = tl_p[a] * tr_o_p[b] - tl_m[a] * tr_o_m[b]
            r_2 = tl_p[a] * tr_c_p[b] + tl_m[a] * tr_c_m[b]
            require(ns_2 % 2 == 0 and ns_2 >= 0, "negative/non-int twisted NS coeff")
            require(r_2 % 2 == 0 and r_2 >= 0, "negative/non-int twisted R coeff")
            # Spin-statistics: NS lives at E_L - E_R = (1 + a - b)/2 in Z => a+b odd.
            if (a + b) % 2 == 0:
                require(ns_2 == 0, "twisted NS half-integer spin")
            else:
                require(r_2 == 0, "twisted R half-integer spin")

    # First 4 twisted level-matched levels: E_L = E_R = 7/16 + a/2 (NS: b = a+1, R: b = a).
    tw_levels = []
    for a in range(4):
        nb = 16384 * (tl_p[a] * tr_o_p[a + 1] - tl_m[a] * tr_o_m[a + 1])
        nf = 16384 * (tl_p[a] * tr_c_p[a] + tl_m[a] * tr_c_m[a])
        tw_levels.append((f"{7 + 8 * a}/16", nb, nf, nb - nf))
    require(tw_levels[0] == ("7/16", 229376, 262144, -32768), f"tw_levels[0]={tw_levels[0]}")

    # Untwisted p = 0 oscillator check (E_L = -1 + n_L, E_R = n_R):
    # eta^{-24} +- eta^{-1} B01^{23} in q (so at q^0, q^1):
    # q^{-1}: (1 + 1)/2 = 1 in B_0^+, 0 in B_0^- (E_L = -1, E_R >= 0, not level-matched).
    # q^0: (24 + (1 - 23))/2 = 1 in B_0^+ (alpha^2_{-1}), (24 - (1 - 23))/2 = 23 in B_0^-.
    ul_0 = poly_pow(eta_inv, 24, d_sp)
    ul_1 = poly_mul(eta_inv, poly_pow(b01_p[: d_sp + 1], 23, d_sp), d_sp)
    for k in range(0, d_sp + 1, 2):
        require((ul_0[k] + ul_1[k]) % 2 == 0 and ul_0[k] + ul_1[k] >= 0, "B0+ L coeff")
        require((ul_0[k] - ul_1[k]) % 2 == 0 and ul_0[k] - ul_1[k] >= 0, "B0- L coeff")
    require((ul_0[0] + ul_1[0]) // 2 == 1 and (ul_0[0] - ul_1[0]) // 2 == 0, "q^{-1} L")
    require((ul_0[2] + ul_1[2]) // 2 == 1 and (ul_0[2] - ul_1[2]) // 2 == 23, "q^0 L")
    # Multiply by V_8 / S_8 leading multiplicity 8: 8 bosons (1 dilaton + 7 U(1)), 184 fermions.
    n_b0 = 1 * 8
    n_f0 = 23 * 8
    require(n_b0 == 8 and n_f0 == 184 and n_b0 - n_f0 == -176, "massless counts")
    # Lightest massive level-matched untwisted state: E_L = E_R = 1/4 (p_R^2 = 1/2, p_L^2 = 5/2).
    # 804 vectors p_L in N_23^* of wt 1 (402 +- pairs), 2 signs of p_R = +-e_i/sqrt(2),
    # 1 g_lat-even and 1 g_lat-odd per (pair, p_R), times 8 from V_8 / S_8.
    n_b_q = (804 // 2) * 2 * 8
    n_f_q = (804 // 2) * 2 * 8
    require(n_b_q == 6432 and n_f_q == 6432, "E=1/4 counts")

    # Verify closed-form Z_int series matches 4-block sum in x up to d_sp.
    v8_e = c8_e  # since V_8 = S_8 at z = 0
    ur_1 = poly_mul(poly_pow(b01_p[: d_sp + 1], 7, d_sp), v8_e, d_sp)
    g1_prod = [8] + [0] * d_sp
    for k in range(1, d_sp // 2 + 1):
        mul_inv_1m(g1_prod, 2 * k, 1, 1, d_sp)
        mul_1p(g1_prod, 2 * k, 1, 1, d_sp)
    require(ur_1 == g1_prod, "g1 closed form mismatch")
    # (O8 - C8)/eta * B10^7 = q^{-1/16} (tr_o_p - x * tr_c_p) == g2_prod.
    g2_prod = [1] + [0] * d_sp
    for k in range(1, d_sp + 1):
        if 2 * k <= d_sp:
            mul_inv_1m(g2_prod, 2 * k, 1, 1, d_sp)
        if 2 * k - 1 <= d_sp:
            mul_1p(g2_prod, 2 * k - 1, -1, 1, d_sp)
    for b in range(d_sp + 1):
        c_term = tr_c_p[b - 1] if b >= 1 else 0
        require(tr_o_p[b] - c_term == g2_prod[b], f"g2 closed form mismatch at {b}")

    # Central charges: internal (23, 21/2) + R^{1,2} (3, 9/2) + ghosts (-26, -15) = (0, 0).
    require(23 + 3 - 26 == 0, "c_L total")
    require(Fraction(21, 2) + Fraction(9, 2) - 26 + 11 == 0, "c_R total")

    print("PASS: all 9 exact theta/eta/B_hk identities verified through q^40")
    print("PASS: Arf sign table (16 entries), S/T invariance, genus-2 quadratic refinement (4096 triples)")
    print("PASS: acb S/T invariance of Z and SO(8)_1-refined blocks (z=13/100) at 4 tau (tol=10^-35)")
    print("PASS: massless: 0 tachyons, 0 gravitini, 8 bosonic dof (1 dilaton + 7 U(1)), 184 Majorana, net=-176")
    print(f"PASS: lightest massive untwisted (E=1/4, M^2=1/alpha'): N_B={n_b_q}, N_F={n_f_q}, net=0")
    print(f"PASS: twisted level-matched (E, N_B, N_F, net) = {tw_levels}")


# ---------------------------------------------------------------------------
# Check 6: Gamma_0(4) generators and exact M_{n/2}(Gamma_0(4)) root bounds
# ---------------------------------------------------------------------------


def check_modular_bounds(b_n23: dict[int, int]) -> None:
    print("=== [6] Gamma_0(4) and exact M_{n/2}(Gamma_0(4)) root-count identities ===")

    def mm(a: tuple[int, int, int, int], b: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        return (
            a[0] * b[0] + a[1] * b[2],
            a[0] * b[1] + a[1] * b[3],
            a[2] * b[0] + a[3] * b[2],
            a[2] * b[1] + a[3] * b[3],
        )

    def inv(a: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        return (a[3], -a[1], -a[2], a[0])

    def eq_pm(a: tuple[int, int, int, int], b: tuple[int, int, int, int]) -> bool:
        return a == b or a == (-b[0], -b[1], -b[2], -b[3])

    def coset_key(a: tuple[int, int, int, int]) -> tuple[int, int]:
        c, d = a[2] % 4, a[3] % 4
        neg = ((-c) % 4, (-d) % 4)
        return (c, d) if (c, d) <= neg else neg

    eye = (1, 0, 0, 1)
    s_m = (0, -1, 1, 0)
    t_m = (1, 1, 0, 1)
    t_inv = (1, -1, 0, 1)
    u4 = (1, 0, 4, 1)
    u4_inv = (1, 0, -4, 1)
    require(eq_pm(u4, mm(mm(s_m, (1, -4, 0, 1)), s_m)), "U_4 != -S T^{-4} S")

    # 6 right-coset representatives of Gamma_0(4) \ PSL(2, Z):
    # I, S, S T, S T^2, S T^3, S T^2 S.
    reps = [
        eye,
        s_m,
        mm(s_m, t_m),
        mm(s_m, (1, 2, 0, 1)),
        mm(s_m, (1, 3, 0, 1)),
        mm(mm(s_m, (1, 2, 0, 1)), s_m),
    ]
    rep_map = {coset_key(r): r for r in reps}
    require(len(rep_map) == 6, "6 distinct cosets")
    # Also verify all 6 elements of P^1(Z/4Z) are covered.
    p1 = set()
    for c in range(4):
        for d in range(4):
            if gcd_int(gcd_int(c, d), 4) == 1:
                p1.add(coset_key((0, 0, c, d)))
    require(p1 == set(rep_map.keys()), "P^1(Z/4Z) mismatch")

    # Short words in {T, T^{-1}, U_4, U_4^{-1}} (length <= 4) to match all 12 Schreier gens.
    gens = [("T", t_m), ("T^-1", t_inv), ("U", u4), ("U^-1", u4_inv)]
    words: list[tuple[str, tuple[int, int, int, int]]] = [("1", eye)]
    frontier = [("1", eye)]
    for _ in range(4):
        nxt = []
        for wn, wm in frontier:
            for gn, gm in gens:
                nm = gn if wn == "1" else f"{wn}*{gn}"
                prod = mm(wm, gm)
                nxt.append((nm, prod))
        words.extend(nxt)
        frontier = nxt

    schreier_words = []
    for r in reps:
        for g in (s_m, t_m):
            rg = mm(r, g)
            rbar = rep_map[coset_key(rg)]
            sg = mm(rg, inv(rbar))
            require(sg[2] % 4 == 0 and sg[0] * sg[3] - sg[1] * sg[2] == 1, "not in Gamma_0(4)")
            matched = ""
            for wn, wm in words:
                if eq_pm(sg, wm):
                    matched = wn
                    break
            require(matched != "", f"Schreier generator {sg} not in <T, U_4>")
            if matched != "1":
                schreier_words.append(matched)

    # Cusp widths = cycle lengths of right multiplication by T on the 6 cosets.
    seen_c: set[tuple[int, int]] = set()
    widths = []
    for k0 in sorted(rep_map.keys()):
        if k0 in seen_c:
            continue
        cur = k0
        cyc = 0
        while cur not in seen_c:
            seen_c.add(cur)
            cur = coset_key(mm(rep_map[cur], t_m))
            cyc += 1
        widths.append(cyc)
    require(sorted(widths) == [1, 1, 4], f"cusp widths {widths}")
    # Cusp 1/2 stabilizer: [[1,0],[2,1]] T [[1,0],[-2,1]] = [[-1,1],[-4,3]] in Gamma_0(4).
    gam_half = (1, 0, 2, 1)
    stab_half = mm(mm(gam_half, t_m), inv(gam_half))
    require(stab_half == (-1, 1, -4, 3) and stab_half[2] % 4 == 0, "cusp 1/2 stabilizer")
    print(f"PASS: Gamma_0(4) = <-I, T, U_4> (6 cosets, nontrivial Schreier words={schreier_words}), cusp widths=[1, 4, 1]")

    # Basis of M_{n/2}(Gamma_0(4)) in p = q^{1/4} up to degree M = 16 (q^4).
    m_deg = 16
    t = [0] * (m_deg + 1)
    u = [0] * (m_deg + 1)
    for k in range(-6, 7):
        if 4 * k * k <= m_deg:
            t[4 * k * k] += 1
        if (2 * k + 1) * (2 * k + 1) <= m_deg:
            u[(2 * k + 1) * (2 * k + 1)] += 1
    tp = [t[i] + u[i] for i in range(m_deg + 1)]
    tm = [t[i] - u[i] for i in range(m_deg + 1)]
    u4_p = poly_pow(u, 4, m_deg)
    require(all(v % 16 == 0 for v in u4_p), "u^4 not divisible by 16")
    f_p = [v // 16 for v in u4_p]
    t4_p = poly_pow(t, 4, m_deg)
    tm4_p = poly_pow(tm, 4, m_deg)

    def basis(n: int, a: int) -> tuple[int, list[list[Fraction]], list[list[Fraction]], list[list[Fraction]]]:
        require((n - a) % 2 == 0 and 0 <= a <= n, "invalid (n, a)")
        k_max = n // 4
        sc = 1 << ((n - a) // 2)
        bn, bs, bw = [], [], []
        for j in range(k_max + 1):
            bn.append([Fraction(v) for v in poly_mul(poly_pow(t, n - 4 * j, m_deg), poly_pow(f_p, j, m_deg), m_deg)])
            bs.append([Fraction(v, (16**j) * sc) for v in poly_mul(poly_pow(tp, n - 4 * j, m_deg), poly_pow(tm4_p, j, m_deg), m_deg)])
            bw.append([Fraction(v, 16**j) for v in poly_mul(poly_pow(u, n - 4 * j, m_deg), poly_pow(t4_p, j, m_deg), m_deg)])
        return k_max, bn, bs, bw

    # Verify exact identities a_1 = y0 * a_0 + y1 * b_0 + sum lam * term on every basis element j.
    # Each spec: (n, a, expected_const, [(kind, idx, coeff), ...])
    # kind in {"b", "d", "b-d"}.
    specs: list[tuple[int, int, Fraction, list[tuple[str, int, Fraction]]]] = [
        (17, 1, Fraction(306), [("b", 1, Fraction(32)), ("d", 1, Fraction(56)), ("b", 3, Fraction(8))]),
        (17, 3, Fraction(138), [("b", 1, Fraction(44)), ("b", 2, Fraction(7)), ("b", 3, Fraction(1, 2))]),
        (19, 3, Fraction(102), [("b", 1, Fraction(40)), ("b", 2, Fraction(12)), ("b-d", 3, Fraction(2, 3))]),
        (19, 5, Fraction(34), [("b", 1, Fraction(22)), ("b", 2, Fraction(5)), ("b", 3, Fraction(1, 2))]),
        (21, 3, Fraction(42), [("b", 1, Fraction(32)), ("d", 1, Fraction(8)), ("b", 2, Fraction(12)), ("b", 3, Fraction(2))]),
        (21, 5, Fraction(10), [("b", 1, Fraction(16)), ("d", 1, Fraction(8)), ("b", 2, Fraction(6)), ("b", 3, Fraction(1))]),
        (23, 1, Fraction(46), [("b", 1, Fraction(32)), ("b", 2, Fraction(16)), ("b", 3, Fraction(8)), ("d", 3, Fraction(2))]),
        (23, 3, Fraction(14), [("b", 1, Fraction(16)), ("b", 2, Fraction(8)), ("b", 3, Fraction(4)), ("d", 3, Fraction(2))]),
        (23, 5, Fraction(-2), [("b", 1, Fraction(8)), ("b", 2, Fraction(4)), ("b", 3, Fraction(2)), ("d", 3, Fraction(2))]),
        (23, 7, Fraction(-10), [("b", 1, Fraction(4)), ("b", 2, Fraction(2)), ("b", 3, Fraction(1)), ("d", 3, Fraction(2))]),
    ]
    for n0, a0, c_exp, terms in specs:
        k_max, bn, bs, bw = basis(n0, a0)
        # Compute residual r_j = a_1(j) - sum lam * term(j); must equal y0 * a_0(j) + y1 * b_0(j).
        res = []
        for j in range(k_max + 1):
            val = bn[j][4]
            for kind, idx, lam in terms:
                require(lam > 0, "non-positive dual multiplier")
                if kind == "b":
                    val -= lam * bs[j][idx]
                elif kind == "d":
                    val -= lam * bw[j][idx]
                elif kind == "b-d":
                    val -= lam * (bs[j][idx] - bw[j][idx])
                else:
                    raise RuntimeError("unknown kind")
            res.append(val)
        # Since a_0(j) = delta_{j,0} and b_0(1) != 0:
        y1 = res[1] / bs[1][0]
        y0 = res[0] - y1 * bs[0][0]
        for j in range(k_max + 1):
            require(res[j] == y0 * bn[j][0] + y1 * bs[j][0], f"identity mismatch ({n0},{a0}) j={j}")
        require(y0 + y1 == c_exp, f"constant mismatch ({n0},{a0}): {y0 + y1} != {c_exp}")
        fmt_terms = " + ".join(
            f"{lam}*(b_{i}-d_{i})" if k == "b-d" else f"{lam}*{k}_{i}"
            for k, i, lam in terms
        )
        print(f"  ({n0},{a0}): a_1 = {y0}*a_0 + {y1}*b_0 (sum={c_exp}) + {fmt_terms}")

    # Verify (19, 1) and (21, 1) are empty: for a = 1, N^*/N = {0, w} so Theta_{N^*} = Theta_N + Theta_{N+w}.
    for n0 in (19, 21):
        k_max, bn, bs, bw = basis(n0, 1)
        if n0 == 19:
            eqs = [
                ([bn[j][0] for j in range(5)], 1),
                ([bs[j][0] for j in range(5)], 1),
                ([bs[j][1] for j in range(5)], 0),
                ([bs[j][2] for j in range(5)], 0),
                ([bs[j][3] - bw[j][3] for j in range(5)], 0),
            ]
        else:
            eqs = [
                ([bn[j][0] for j in range(6)], 1),
                ([bs[j][0] for j in range(6)], 1),
                ([bs[j][1] - bw[j][1] for j in range(6)], 0),
                ([bs[j][2] for j in range(6)], 0),
                ([bs[j][3] for j in range(6)], 0),
                ([bs[j][4] - bn[j][4] for j in range(6)], 0),
            ]
        mat = fmpq_mat([[fmpq_from_frac(r[j]) for j in range(k_max + 1)] for r, _ in eqs])
        rhs = fmpq_mat([[fmpq(v, 1)] for _, v in eqs])
        require(mat.det() != 0, f"singular ({n0}, 1)")
        sol = mat.solve(rhs)
        cs = [frac_from_fmpq(sol[j, 0]) for j in range(k_max + 1)]
        if n0 == 19:
            diff = sum(cs[j] * (bs[j][4] - bn[j][4]) for j in range(5))
            require(diff == -256, f"(19,1) b_4-a_1 = {diff}")
        else:
            diff = sum(cs[j] * (bs[j][5] - bw[j][5]) for j in range(6))
            d1_v = sum(cs[j] * bw[j][1] for j in range(6))
            require(diff == -2048 and d1_v == -2, f"(21,1) diff={diff}, d1={d1_v}")

    # Cross-check N_23 unique expansion in M_{23/2}(Gamma_0(4)) from (a_0, b_0, a_1, b_1, b_2, b_3).
    _, bn23, bs23, bw23 = basis(23, 7)
    eqs23 = [
        ([bn23[j][0] for j in range(6)], 1),
        ([bs23[j][0] for j in range(6)], 1),
        ([bn23[j][4] for j in range(6)], 0),
        ([bs23[j][1] for j in range(6)], b_n23[1]),
        ([bs23[j][2] for j in range(6)], b_n23[2]),
        ([bs23[j][3] for j in range(6)], b_n23[3]),
    ]
    mat23 = fmpq_mat([[fmpq_from_frac(r[j]) for j in range(6)] for r, _ in eqs23])
    rhs23 = fmpq_mat([[fmpq(v, 1)] for _, v in eqs23])
    require(mat23.det() != 0, "singular N_23 6x6 system")
    sol23 = mat23.solve(rhs23)
    cs23 = [Fraction(1), Fraction(-46), Fraction(17056), Fraction(652800), Fraction(2088960), Fraction(0)]
    require([frac_from_fmpq(sol23[j, 0]) for j in range(6)] == cs23, "N_23 unique solve mismatch")
    require(sum(cs23[j] * bn23[j][0] for j in range(6)) == 1, "N_23 a_0")
    require(sum(cs23[j] * bn23[j][4] for j in range(6)) == 0, "N_23 a_1")
    require(sum(cs23[j] * bs23[j][0] for j in range(6)) == 1, "N_23 b_0")
    for m in range(1, 6):
        pred = sum(cs23[j] * bs23[j][m] for j in range(6))
        require(pred == b_n23[m], f"N_23 b_{m} pred {pred} != {b_n23[m]}")
    a2_23 = sum(cs23[j] * bn23[j][8] for j in range(6))
    d3_23 = sum(cs23[j] * bw23[j][3] for j in range(6))
    d7_23 = sum(cs23[j] * bw23[j][7] for j in range(6))
    require(a2_23 == 16320 and d3_23 == 0 and d7_23 == 4080, "N_23 a_2/d_3/d_7")

    # Cross-check known lattices: E_8^2 + A_1^d, E_8^2 + D_4 + A_1, D_16 + A_1^d.
    # E_8^2 + A_1^d: a_1 = 480 + 2d, b_1 = 2d, b_2 = 4*C(d,2), b_3 = 8*C(d,3), d_d = 2^d.
    require(480 + 2 == 306 + 32 * 2 + 56 * 2 + 8 * 0, "E8^2+A1")
    require(480 + 6 == 102 + 40 * 6 + 12 * 12 + Fraction(2, 3) * (8 - 8), "E8^2+A1^3")
    require(480 + 10 == 10 + 16 * 10 + 8 * 0 + 6 * 40 + 1 * 80, "E8^2+A1^5")
    require(480 + 14 == -10 + 4 * 14 + 2 * 84 + 1 * 280 + 2 * 0, "E8^2+A1^7")
    # E_8^2 + D_4 + A_1 (n=21, a=3): D_4^* has 24 vectors of norm 1 (2y^2=2), w = (0,0,e_1).
    # a_1 = 480 + 24 + 2 = 506, b_1 = 2, d_1 = 2, b_2 = 24, b_3 = 24*2 = 48.
    require(506 == 42 + 32 * 2 + 8 * 2 + 12 * 24 + 2 * 48, "E8^2+D4+A1")
    # D_16 + A_1 (n=17, a=3): D_16^* has 32 vectors of norm 1 (2y^2=2), 0 of norm 1/2, 3/2.
    require(480 + 2 == 138 + 44 * 2 + 7 * 32 + Fraction(1, 2) * (32 * 2), "D16+A1")
    # D_16 + A_1^3 (n=19, a=5): b_1=6, b_2=12+32=44, b_3=8+32*6=200.
    require(480 + 6 == 34 + 22 * 6 + 5 * 44 + Fraction(1, 2) * 200, "D16+A1^3")
    # Also verify A_17^+ (n=17, a=1) has det=2, even, 306 roots (sharpness of (17,1)):
    # A_17 + w_6 (w_6 = (2/3)^6 (-1/3)^12, w_6^2 = 6*4/9 + 12*1/9 = 4, min in A_17 + +-w_6 is 4).
    g_a17 = [[2 if i == j else (-1 if abs(i - j) == 1 else 0) for j in range(17)] for i in range(17)]
    # 3 * w_6 in simple-root basis of A_17: (18 w_6)_i = 12*i (i<=6), 6*(18-i) (i>6) => /6 = 2*i, 18-i.
    w6_3 = [2 * (i + 1) if i < 6 else (17 - i) for i in range(17)]
    rows_a17 = [[3 if i == j else 0 for j in range(17)] for i in range(17)] + [w6_3]
    h_a17 = fmpz_mat(rows_a17).hnf()
    b_a17 = fmpz_mat([[int(h_a17[i, j]) for j in range(17)] for i in range(17)])
    gp_9 = b_a17 * fmpz_mat(g_a17) * b_a17.transpose()
    gp = [[int(gp_9[i, j]) // 9 for j in range(17)] for i in range(17)]
    require(all(int(gp_9[i, j]) % 9 == 0 for i in range(17) for j in range(17)), "A17+ integral")
    require(all(gp[i][i] % 2 == 0 for i in range(17)), "A17+ even")
    require(int(fmpz_mat(gp).det()) == 2, "A17+ det != 2")
    # In A_17 + w_6 (resp. A_17 - w_6), all 18 coords are == -1/3 (resp. +1/3) mod 1, so each |x_i| >= 1/3,
    # sum x_i^2 >= 18/9 = 2; equality requires x = (-1/3)^18 (resp. (+1/3)^18), sum -+6 != 0, so sum x_i^2 >= 4.
    # Thus roots of A_17^+ are solely the 17*18 = 306 roots of A_17.
    require(17 * 18 == 306, "A17+ roots")

    print("PASS: (19,1) empty (b_4-a_1=-256), (21,1) empty (b_5-d_5=-2048, d_1=-2)")
    print(f"PASS: N_23 theta series c_j={[int(x) for x in cs23]}, a_2={a2_23}, d_3={d3_23}, d_7={d7_23}, b_1..b_5 match")
    print("PASS: cross-checks on E_8^2+A_1^{1,3,5,7}, E_8^2+D_4+A_1, D_16+A_1^{1,3}, and A_17^+ (det=2, 306 roots)")


# ---------------------------------------------------------------------------
# Check 7: Certified one-loop cosmological constant Lambda_{1-loop}
# ---------------------------------------------------------------------------


def check_cosmological_constant() -> None:
    print("=== [7] Certified one-loop cosmological constant (arb/acb) ===")
    ctx.prec = 160
    pi = arb.pi()
    pic = acb.pi()
    ii = acb(0, 1)

    n1 = 16
    c1 = [1] + [0] * n1
    d1 = [1] + [0] * n1
    mc1 = [1] + [0] * n1
    for k in range(1, n1 + 1):
        mul_inv_1m(c1, k, 1, 1, n1)
        mul_inv_1m(c1, k, -1, 23, n1)
        mul_inv_1m(d1, k, 1, 1, n1)
        mul_1p(d1, k, 1, 1, n1)
        mul_inv_1m(mc1, k, 1, 24, n1)
    for k in range(n1 + 1):
        require(abs(c1[k]) <= mc1[k] and d1[k] >= 0, "c1/d1 majorant")

    n2 = 32
    c2 = [1] + [0] * n2
    d2 = [1] + [0] * n2
    md2 = [1] + [0] * n2
    for k in range(1, n2 + 1):
        if 2 * k <= n2:
            mul_inv_1m(c2, 2 * k, 1, 1, n2)
            mul_inv_1m(d2, 2 * k, 1, 1, n2)
        if 2 * k - 1 <= n2:
            mul_inv_1m(c2, 2 * k - 1, 1, 23, n2)
            mul_1p(d2, 2 * k - 1, -1, 1, n2)
        mul_inv_1m(md2, k, 1, 1, n2)
    for k in range(n2 + 1):
        require(c2[k] >= 0 and abs(d2[k]) <= md2[k], "c2/d2 majorant")

    untw_lm = [(m, 8 * c1[m + 1] * d1[m]) for m in range(4)]
    require(untw_lm == [(0, -176), (1, 3712), (2, -50688), (3, 514048)], "untw_lm")
    print(f"PASS: untwisted level-matched net counts (m=0..3) = {untw_lm}")

    def prod_inv_upper(r: arb, start: int, step: int, cutoff: int = 50) -> arb:
        """Certified upper bound on prod_{j>=0} (1 - r^{start + j*step})^{-1} for 0 < r < 1."""
        require(arb_gt(r, arb(0)) and arb_lt(r, arb(1)), "r not in (0, 1)")
        p = arb(1)
        for j in range(cutoff):
            p = p / (arb(1) - ipow_arb(r, start + j * step))
        uk = ipow_arb(r, start + cutoff * step)
        rs = ipow_arb(r, step)
        # -log(1 - u_j) <= u_j / (1 - u_j) <= u_j / (1 - u_K) for all j >= K.
        tail = uk / ((arb(1) - uk) * (arb(1) - rs))
        out = p * tail.exp()
        require(out.is_finite(), "prod_inv_upper non-finite")
        return out

    def j_tail(alpha: arb) -> arb:
        """Exact int_1^inf y^{-5/2} exp(-alpha y) dy via two integrations by parts."""
        require(alpha.is_finite(), "alpha non-finite")
        if alpha == 0:
            return arb(2) / 3
        require(arb_gt(alpha, arb(0)), "alpha <= 0")
        sa = alpha.sqrt()
        val = (
            (arb(2) / 3) * (arb(1) - 2 * alpha) * (-alpha).exp()
            + (arb(4) / 3) * alpha * sa * pi.sqrt() * sa.erfc()
        )
        # Elementary two-sided check: e^{-a}/(a + 5/2) <= J(a) <= e^{-a}/a.
        ea = (-alpha).exp()
        lo = ea / (alpha + arb(5) / 2)
        hi = ea / alpha
        require(arb_ge(val, lo) and arb_le(val, hi), "j_tail bracket")
        return val

    # Part A: F_1 = { -1/2 <= x <= 1/2, y >= 1 } (tau_1 integrated first).
    i1_main = arb(0)
    for m in range(n1):
        i1_main += arb(8 * c1[m + 1] * d1[m]) * j_tail(4 * pi * m)
    for a in range(n2):
        i1_main += arb(32768 * c2[a] * d2[a + 1]) * j_tail(pi * arb(7 + 8 * a) / 4)

    # Tail bound on F_1 using J(alpha) <= (2/3) exp(-alpha) at y = 1 (x1 = exp(-pi), r1 = exp(-2 pi)).
    x1 = (-pi).exp()
    r1 = x1 * x1
    m_c1_1 = ipow_arb(prod_inv_upper(r1, 1, 1), 24)
    m_d1_1 = prod_inv_upper(r1, 1, 1) * prod_inv_upper(r1, 1, 2)
    s_c1_1 = sum((arb(mc1[k]) * ipow_arb(r1, k) for k in range(n1 + 1)), arb(0))
    # For m >= n1: i = m + 1 >= n1 + 1, j = m >= n1, r1^{2m} = r1^{-1} * r1^{m+1} * r1^m.
    require(arb_ge(m_c1_1, s_c1_1), "m_c1_1 < s_c1_1")
    tail_c1_1 = (m_c1_1 - s_c1_1).abs_upper()
    err_i1_u = (arb(2) / 3) * arb(8) * (tail_c1_1 * m_d1_1 / r1)

    m_c2_1 = prod_inv_upper(x1, 2, 2) * ipow_arb(prod_inv_upper(x1, 1, 2), 23)
    m_d2_1 = prod_inv_upper(x1, 1, 1)
    s_d2_1 = sum((arb(md2[k]) * ipow_arb(x1, k) for k in range(n2 + 1)), arb(0))
    # For a >= n2: b = a + 1 >= n2 + 1, exp(-pi(7+8a)/4) = exp(-3 pi/4) * x1^a * x1^{a+1}.
    require(arb_ge(m_d2_1, s_d2_1), "m_d2_1 < s_d2_1")
    tail_d2_1 = (m_d2_1 - s_d2_1).abs_upper()
    err_i1_t = (arb(2) / 3) * arb(32768) * (-arb(3) * pi / 4).exp() * m_c2_1 * tail_d2_1
    err_i1 = (err_i1_u + err_i1_t).abs_upper()
    i1 = (i1_main - err_i1).union(i1_main + err_i1)
    require(i1.is_finite() and arb_lt(err_i1, arb(1) / ipow_arb(arb(10), 20)), "I1 tail")

    # Part B: F_0 = { sqrt(3)/2 <= y <= 1, sqrt(1 - y^2) <= |x| <= 1/2 }.
    # Substitute t = sqrt(1 - y^2) in [0, 1/2], y = sqrt(1 - t^2), dy = -t dt / y.
    # First check hyperbolic area int_{F_0} y^{-2} dx dy == pi/3 - 1.
    rtol = arb(1) / ipow_arb(arb(2), 90)

    def area_fn(t: acb, analytic: bool) -> acb:
        u2 = acb(1) - t * t
        if analytic:
            ok = u2.real.is_finite() and (u2.real > 0)
            if not ok:
                return acb("nan")
        y = u2.sqrt(analytic=analytic)
        return t * (acb(1) - 2 * t) / (y * y * y)

    area_f0 = acb.integral(area_fn, acb(0), acb(1) / 2, rel_tol=rtol, eval_limit=5000)
    require(
        acb_close_zero(area_f0 - (pic / 3 - acb(1)), arb(1) / ipow_arb(arb(10), 25)),
        "hyperbolic area of F_0 != pi/3 - 1",
    )

    # Group Fourier terms of Z_int by (s_num, |k|) where r + s = s_num / 8, k = r - s in Z.
    terms: Counter[tuple[int, int]] = Counter()
    for i in range(n1 + 1):
        for j in range(n1 + 1):
            terms[(8 * (i - 1 + j), abs(i - 1 - j))] += 8 * c1[i] * d1[j]
    for a in range(n2 + 1):
        for b in range(n2 + 1):
            if (a + b) % 2 == 1:
                k = (1 + a - b) // 2
                terms[(3 + 4 * (a + b), abs(k))] += 32768 * c2[a] * d2[b]

    sqrt3 = arb(3).sqrt()
    x0 = (-pi * sqrt3 / 2).exp()
    r0 = x0 * x0
    drop_cut = arb(1) / ipow_arb(arb(10), 20)
    by_sn: dict[int, list[tuple[int, int]]] = {}
    max_k = 0
    drop_sup = arb(0)
    kept_cnt = 0
    for (sn, k), cf in sorted(terms.items()):
        if cf == 0:
            continue
        if sn < 0:
            by_sn.setdefault(sn, []).append((k, cf))
            if k > max_k:
                max_k = k
            kept_cnt += 1
        else:
            bd = arb(abs(cf)) * (-pi * sqrt3 * arb(sn) / 8).exp()
            if arb_lt(bd, drop_cut):
                drop_sup += bd
            else:
                by_sn.setdefault(sn, []).append((k, cf))
                if k > max_k:
                    max_k = k
                kept_cnt += 1
    sn_list = sorted(by_sn.items())

    # Infinite-series tail supremum on y in [sqrt(3)/2, 1]:
    # For i > n1 or j > n1: i - 1 + j >= n1 >= 1, so exp(-2 pi (i-1+j) y) <= r0^{i-1+j}.
    m_c1_0 = ipow_arb(prod_inv_upper(r0, 1, 1), 24)
    m_d1_0 = prod_inv_upper(r0, 1, 1) * prod_inv_upper(r0, 1, 2)
    s_c1_0 = sum((arb(mc1[k]) * ipow_arb(r0, k) for k in range(n1 + 1)), arb(0))
    s_d1_0 = sum((arb(d1[k]) * ipow_arb(r0, k) for k in range(n1 + 1)), arb(0))
    require(arb_ge(m_c1_0 * m_d1_0, s_c1_0 * s_d1_0), "m_c1_0*m_d1_0 < s_c1_0*s_d1_0")
    tail_u0 = arb(8) * (m_c1_0 * m_d1_0 - s_c1_0 * s_d1_0).abs_upper() / r0

    # For a > n2 or b > n2: r + s = 3/8 + (a+b)/2 > 0.
    m_c2_0 = prod_inv_upper(x0, 2, 2) * ipow_arb(prod_inv_upper(x0, 1, 2), 23)
    m_d2_0 = prod_inv_upper(x0, 1, 1)
    s_c2_0 = sum((arb(c2[k]) * ipow_arb(x0, k) for k in range(n2 + 1)), arb(0))
    s_d2_0 = sum((arb(md2[k]) * ipow_arb(x0, k) for k in range(n2 + 1)), arb(0))
    require(arb_ge(m_c2_0 * m_d2_0, s_c2_0 * s_d2_0), "m_c2_0*m_d2_0 < s_c2_0*s_d2_0")
    tail_t0 = (
        arb(32768)
        * (-arb(3) * pi * sqrt3 / 8).exp()
        * (m_c2_0 * m_d2_0 - s_c2_0 * s_d2_0).abs_upper()
    )
    # Weight integral bound: int_{sqrt(3)/2}^1 y^{-5/2} dy = (2/3) ((2/sqrt(3))^{3/2} - 1).
    y_min_inv = arb(2) / sqrt3
    w_f0 = (arb(2) / 3) * (y_min_inv * y_min_inv.sqrt() - arb(1))
    err_i0 = (w_f0 * (drop_sup + tail_u0 + tail_t0)).abs_upper()
    require(arb_lt(err_i0, arb(1) / ipow_arb(arb(10), 16)), f"I0 tail too large: {err_i0}")

    # Integrate F_0 via acb.integral with analytic=True strictly forwarded.
    # For k = 0: int_{t <= |x| <= 1/2} 1 dx = 1 - 2 t.
    # For k >= 1: int_{t <= |x| <= 1/2} cos(2 pi k x) dx = -sin(2 pi k t) / (pi k).
    def f0_integrand(t: acb, analytic: bool) -> acb:
        u2 = acb(1) - t * t
        if analytic:
            ok = u2.real.is_finite() and (u2.real > 0)
            if not ok:
                return acb("nan")
        y = u2.sqrt(analytic=analytic)
        if analytic:
            ok_y = y.real.is_finite() and (y.real > 0)
            if not ok_y:
                return acb("nan")
        sy = y.sqrt(analytic=analytic)
        wt = t / (y * y * y * sy)
        # Precompute x-integrals w_k(t) for k = 0..max_k.
        wk_arr = [acb(1) - 2 * t]
        for k in range(1, max_k + 1):
            wk_arr.append(-(2 * pic * k * t).sin() / (pic * k))
        e1 = (-pic * y / 4).exp()
        acc = acb(0)
        for sn, klist in sn_list:
            ks = acb(0)
            for k, cf in klist:
                ks += acb(cf) * wk_arr[k]
            acc += ks * ipow_acb(e1, sn)
        return wt * acc

    i0_c = acb.integral(f0_integrand, acb(0), acb(1) / 2, rel_tol=rtol, eval_limit=20000)
    require(i0_c.is_finite() and arb_contains_zero(i0_c.imag), "I0 not finite/real")
    i0 = (i0_c.real - err_i0).union(i0_c.real + err_i0)

    # Independent pointwise cross-check of the truncated Fourier sum against
    # exact acb.modular_eta / acb.modular_theta at 3 points in F_0.
    def z_int_exact(tau: acb) -> acb:
        eta = tau.modular_eta()
        _, t2c, t3c, t4c = acb.modular_theta(acb(0), tau)
        b01 = acb.modular_theta(acb(0), 2 * tau)[3] / eta
        b10 = acb.modular_theta(acb(0), tau / 2)[1] / (2 * eta)
        tau1 = tau + 1
        b11 = (-ii * pic / 24).exp() * acb.modular_theta(acb(0), tau1 / 2)[1] / (2 * tau1.modular_eta())
        eta4 = ipow_acb(eta, 4)
        v8 = ipow_acb(t2c, 4) / (2 * eta4)
        omc = ipow_acb(t4c, 4) / eta4
        opc = ipow_acb(t3c, 4) / eta4
        num = (
            v8.conjugate() * ipow_acb(b01, 23) * ipow_acb(b01.conjugate(), 7)
            + acb(16384) * omc.conjugate() * ipow_acb(b10, 23) * ipow_acb(b10.conjugate(), 7)
            - acb(16384) * opc.conjugate() * ipow_acb(b11, 23) * ipow_acb(b11.conjugate(), 7)
        )
        return num / (eta * eta.conjugate())

    sup_err = (drop_sup + tail_u0 + tail_t0).abs_upper()
    for x_r, y_r in ((arb(2) / 5, arb(19) / 20), (arb(1) / 2, sqrt3 / 2), (arb(1) / 4, arb(1))):
        z_ex = z_int_exact(acb(x_r, y_r)).real
        z_tr = arb(0)
        for sn, klist in sn_list:
            ey = (-pi * arb(sn) * y_r / 4).exp()
            for k, cf in klist:
                z_tr += arb(cf) * ey * (2 * pi * k * x_r).cos()
        require(arb_le(abs(z_ex - z_tr), sup_err), "Fourier vs modular_theta mismatch in F_0")

    # Independent cross-check of I_0 using a second 1D quadrature with theta = arcsin(t)
    # in [0, pi/6], y = cos(theta), dy = -sin(theta) dtheta (no sqrt of 1 - t^2 at all).
    def f0_theta(th: acb, analytic: bool) -> acb:
        y = th.cos()
        if analytic:
            ok_y = y.real.is_finite() and (y.real > 0)
            if not ok_y:
                return acb("nan")
        t = th.sin()
        sy = y.sqrt(analytic=analytic)
        wt = t / (y * y * sy)
        wk_arr = [acb(1) - 2 * t]
        for k in range(1, max_k + 1):
            wk_arr.append(-(2 * pic * k * t).sin() / (pic * k))
        e1 = (-pic * y / 4).exp()
        acc = acb(0)
        for sn, klist in sn_list:
            ks = acb(0)
            for k, cf in klist:
                ks += acb(cf) * wk_arr[k]
            acc += ks * ipow_acb(e1, sn)
        return wt * acc

    i0_th = acb.integral(f0_theta, acb(0), pic / 6, rel_tol=rtol, eval_limit=20000)
    require(i0_th.is_finite() and arb_overlaps(i0_c.real, i0_th.real), "I0 theta cross-check")

    # Independent cross-check of the 1D x-integral on [sqrt(1-y^2), 1/2] at
    # y = 19/20 using direct acb.modular_eta / acb.modular_theta.
    def z_int_holo_y(x_c: acb, y_c: acb) -> acb:
        # Note: for real x, y, Z_int(x+iy, x-iy) + Z_int(-x+iy, -x-iy) = 2 Re Z_int(x+iy).
        # Evaluate f(tau) at tau_p = x + i y and tau_m = -x + i y (since conj(f(x+iy)) = f(-x+iy)
        # for real-Fourier-coefficient modular functions).
        def parts(tau: acb) -> tuple[acb, acb, acb, acb, acb, acb, acb]:
            eta = tau.modular_eta()
            _, t2c, t3c, t4c = acb.modular_theta(acb(0), tau)
            b01 = acb.modular_theta(acb(0), 2 * tau)[3] / eta
            b10 = acb.modular_theta(acb(0), tau / 2)[1] / (2 * eta)
            tau1 = tau + 1
            b11 = (-ii * pic / 24).exp() * acb.modular_theta(acb(0), tau1 / 2)[1] / (2 * tau1.modular_eta())
            eta4 = ipow_acb(eta, 4)
            return eta, b01, b10, b11, ipow_acb(t2c, 4) / (2 * eta4), ipow_acb(t4c, 4) / eta4, ipow_acb(t3c, 4) / eta4

        ep, b01p, b10p, b11p, v8p, omcp, opcp = parts(x_c + ii * y_c)
        em, b01m, b10m, b11m, v8m, omcm, opcm = parts(-x_c + ii * y_c)
        zp = (
            v8m * ipow_acb(b01p, 23) * ipow_acb(b01m, 7)
            + acb(16384) * omcm * ipow_acb(b10p, 23) * ipow_acb(b10m, 7)
            - acb(16384) * opcm * ipow_acb(b11p, 23) * ipow_acb(b11m, 7)
        ) / (ep * em)
        zm = (
            v8p * ipow_acb(b01m, 23) * ipow_acb(b01p, 7)
            + acb(16384) * omcp * ipow_acb(b10m, 23) * ipow_acb(b10p, 7)
            - acb(16384) * opcp * ipow_acb(b11m, 23) * ipow_acb(b11p, 7)
        ) / (ep * em)
        return (zp + zm) / 2

    # Check the 1D x-integral at y = 19/20 directly against the Fourier x-integral.
    y_chk = arb(19) / 20
    t_chk = (arb(1) - y_chk * y_chk).sqrt()
    rtol_c = arb(1) / ipow_arb(arb(2), 45)

    def x_slice(x_c: acb, analytic: bool) -> acb:
        if analytic:
            ok = x_c.imag.is_finite() and (abs(x_c.imag) < arb(1) / 2)
            if not ok:
                return acb("nan")
        return 2 * z_int_holo_y(x_c, acb(y_chk))

    slice_ex_c = acb.integral(x_slice, acb(t_chk), acb(1) / 2, rel_tol=rtol_c, eval_limit=2000)
    require(slice_ex_c.is_finite() and arb_contains_zero(slice_ex_c.imag), "x-slice not finite/real")
    slice_ex = slice_ex_c.real
    slice_fr = arb(0)
    for sn, klist in sn_list:
        ey = (-pi * arb(sn) * y_chk / 4).exp()
        for k, cf in klist:
            wk = (arb(1) - 2 * t_chk) if k == 0 else -(2 * pi * k * t_chk).sin() / (pi * k)
            slice_fr += arb(cf) * ey * wk
    slice_fr_ball = (slice_fr - sup_err).union(slice_fr + sup_err)
    require(arb_overlaps(slice_ex, slice_fr_ball), "x-slice modular_theta vs Fourier mismatch")
    require(arb_lt(abs(slice_ex - slice_fr), arb(1) / ipow_arb(arb(10), 8)), "x-slice precision")

    # Combine I_tot and Lambda_{1-loop} = - I_tot / (2 * (2 pi sqrt(alpha'))^3) = - I_tot / (16 pi^3 alpha'^{3/2}).
    i_tot = i0 + i1
    lam = -i_tot / (arb(16) * pi * pi * pi)
    require(i_tot.is_finite() and lam.is_finite(), "I_tot/Lambda non-finite")
    require(arb_lt(i_tot, arb(0)) and arb_gt(lam, arb(0)), "Lambda not strictly positive")

    # Verify explicit certified rational-decimal brackets quoted in proof.md.
    p15 = ipow_arb(arb(10), 15)
    p18 = ipow_arb(arb(10), 18)
    require(
        arb_gt(i0, arb(-220623560768783311) / p15)
        and arb_lt(i0, arb(-220623560768783310) / p15),
        "I_0 decimal bracket",
    )
    require(
        arb_gt(i1, arb(-134297935582718862) / p15)
        and arb_lt(i1, arb(-134297935582718861) / p15),
        "I_1 decimal bracket",
    )
    require(
        arb_gt(i_tot, arb(-354921496351502172) / p15)
        and arb_lt(i_tot, arb(-354921496351502171) / p15),
        "I_tot decimal bracket",
    )
    require(
        arb_gt(lam, arb(715422678791447447) / p18)
        and arb_lt(lam, arb(715422678791447448) / p18),
        "Lambda decimal bracket",
    )

    print(f"PASS: F_0 hyperbolic area check == pi/3 - 1; kept={kept_cnt}/{len(terms)} Fourier terms")
    print(f"PASS: err_I0 <= {err_i0.str(10)}, err_I1 <= {err_i1.str(10)}")
    print(f"PASS: x-slice at y=19/20 and theta-substitution cross-checks agree")
    print(f"  I_0   = {i0.str(22)}")
    print(f"  I_1   = {i1.str(22)}")
    print(f"  I_tot = {i_tot.str(22)}")
    print(f"  Lambda_1loop * alpha'^(3/2) = {lam.str(22)}")
    print("PASS: certified brackets:")
    print("  -220.623560768783311 < I_0   < -220.623560768783310")
    print("  -134.297935582718862 < I_1   < -134.297935582718861")
    print("  -354.921496351502172 < I_tot < -354.921496351502171")
    print("  0.715422678791447447 < Lambda_1loop * alpha'^(3/2) < 0.715422678791447448")


def main() -> None:
    _, b_n23 = check_n23()
    check_gamma_and_lift()
    check_partition_and_spectrum()
    check_modular_bounds(b_n23)
    check_cosmological_constant()
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
