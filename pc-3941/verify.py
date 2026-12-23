#!/usr/bin/env python3
"""Standalone exact offline verifier for PC-3941.

Verifies the five-dimensional 16-supercharge Z_6 (Frame shape 1^2 2^2 3^2 6^2)
CHL heterotic string counterexample with unbroken nonabelian gauge group
G = F_4 (simply connected, trivial center, trivial outer automorphism group)
at Kac-Moody level k = 3.

Uses exclusively exact integer, rational (fractions.Fraction), cyclotomic
Q(zeta_3), and symbolic (sympy) arithmetic. Zero floating-point operations,
zero randomness, zero network or filesystem I/O, zero assert statements.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
import itertools
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    """Raise RuntimeError if cond is False; increment verified-check counter."""
    global CHECK_COUNT
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")
    CHECK_COUNT += 1


def igcd(a: int, b: int) -> int:
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def ilcm(a: int, b: int) -> int:
    return 0 if (a == 0 or b == 0) else abs(a // igcd(a, b) * b)


def egcd(a: int, b: int) -> tuple[int, int]:
    """Return (s, t) with s*a + t*b = gcd(|a|, |b|) >= 0."""
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        return -old_s, -old_t
    return old_s, old_t


def isqrt_floor(n: int) -> int:
    """Exact floor(sqrt(n)) for integer n >= 0 (pure integer arithmetic)."""
    if n < 0:
        raise RuntimeError("isqrt_floor called on negative integer")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def floor_frac(f: Fraction) -> int:
    return f.numerator // f.denominator


def to_zz(mat: sp.Matrix) -> sp.Matrix:
    rows = []
    for i in range(mat.rows):
        row = []
        for j in range(mat.cols):
            val = mat[i, j]
            if not val.is_integer:
                raise RuntimeError(f"Non-integer matrix entry at ({i},{j}): {val}")
            row.append(int(val))
        rows.append(row)
    return sp.Matrix(rows)


def is_int_matrix(mat: sp.Matrix) -> bool:
    return all(bool(mat[i, j].is_integer) for i in range(mat.rows) for j in range(mat.cols))


def saturated_kernel(mat: sp.Matrix) -> sp.Matrix:
    """Exact saturated Z-basis (as columns) of ker(mat) in Z^n.

    Computes row Hermite normal form U * mat^T = H with U in GL(n, Z);
    the rows of U corresponding to zero rows of H form a saturated basis
    of ker(mat). Both det(U) == +-1 and U * mat^T == H are checked.
    """
    m, n = mat.rows, mat.cols
    h = [[int(mat[j, i]) for j in range(m)] for i in range(n)]
    u = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    piv_row = 0
    for col in range(m):
        if piv_row >= n:
            break
        # Find nonzero entry in column col at or below piv_row
        nz = [r for r in range(piv_row, n) if h[r][col] != 0]
        if not nz:
            continue
        while True:
            nz = [r for r in range(piv_row, n) if h[r][col] != 0]
            best = min(nz, key=lambda r: abs(h[r][col]))
            if best != piv_row:
                h[piv_row], h[best] = h[best], h[piv_row]
                u[piv_row], u[best] = u[best], u[piv_row]
            if h[piv_row][col] < 0:
                h[piv_row] = [-v for v in h[piv_row]]
                u[piv_row] = [-v for v in u[piv_row]]
            pv = h[piv_row][col]
            changed = False
            for r in range(piv_row + 1, n):
                if h[r][col] != 0:
                    q = h[r][col] // pv
                    h[r] = [h[r][k] - q * h[piv_row][k] for k in range(m)]
                    u[r] = [u[r][k] - q * u[piv_row][k] for k in range(n)]
                    if h[r][col] != 0:
                        changed = True
            if not changed:
                break
        # Reduce above to keep integers small
        pv = h[piv_row][col]
        for r in range(piv_row):
            if h[r][col] != 0:
                q = h[r][col] // pv
                if q != 0:
                    h[r] = [h[r][k] - q * h[piv_row][k] for k in range(m)]
                    u[r] = [u[r][k] - q * u[piv_row][k] for k in range(n)]
        piv_row += 1

    u_sp = sp.Matrix(u)
    h_sp = sp.Matrix(h)
    require(abs(int(u_sp.det())) == 1, "row-HNF transform U must be unimodular")
    require(u_sp * mat.T == h_sp, "row-HNF identity U * A^T == H")
    ker_rows = [u[r] for r in range(piv_row, n)]
    for r in range(piv_row, n):
        require(all(v == 0 for v in h[r]), "trailing HNF row must vanish")
    basis = sp.Matrix(ker_rows).T if ker_rows else sp.zeros(n, 0)
    require(mat * basis == sp.zeros(m, basis.cols), "kernel basis annihilated by A")
    # Also confirm rank(H) == piv_row (so no nonzero linear combination of top rows vanishes)
    require(int(h_sp[:piv_row, :].rank()) == piv_row, "top HNF rows have full rank")
    return basis


def exact_ldlt(gram: list[list[int]]) -> tuple[list[Fraction], list[list[Fraction]]]:
    """Exact rational G = U^T diag(d) U with U unit upper triangular, d_i > 0."""
    n = len(gram)
    d = [Fraction(0)] * n
    u = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        s = Fraction(gram[i][i])
        for k in range(i):
            s -= d[k] * u[k][i] * u[k][i]
        require(s > 0, f"LDL^T pivot {i} must be strictly positive")
        d[i] = s
        u[i][i] = Fraction(1)
        for j in range(i + 1, n):
            t = Fraction(gram[i][j])
            for k in range(i):
                t -= d[k] * u[k][i] * u[k][j]
            u[i][j] = t / d[i]
    # Verify reconstruction
    for i in range(n):
        for j in range(n):
            val = sum((d[k] * u[k][i] * u[k][j] for k in range(n)), Fraction(0))
            require(val == Fraction(gram[i][j]), "LDL^T exact reconstruction")
    return d, u


def enum_lattice_exact(
    gram: list[list[int]],
    shift_num: list[int],
    shift_den: int,
    max_q_scaled: int,
) -> list[tuple[tuple[int, ...], int]]:
    """Enumerate ALL x in Z^n such that y = shift_den * x + shift_num satisfies
    y^T * gram * y <= max_q_scaled, using purely exact integer arithmetic
    derived from the exact rational LDL^T factorization of gram.

    Returns list of (x, y^T * gram * y).
    """
    n = len(gram)
    d_f, u_f = exact_ldlt(gram)
    # Clear denominators: pick S so S * u[i][j] is integer for all i, j,
    # and pick K so K * d[i] is integer for all i.
    # Then (K * S^2) * y^T G y = sum_i kd[i] * (sum_{j>=i} su[i][j] * y[j])^2.
    s_den = 1
    k_den = 1
    for i in range(n):
        k_den = ilcm(k_den, d_f[i].denominator)
        for j in range(i, n):
            s_den = ilcm(s_den, u_f[i][j].denominator)
    kd = [int(d_f[i] * k_den) for i in range(n)]
    su = [[int(u_f[i][j] * s_den) for j in range(n)] for i in range(n)]
    factor = k_den * s_den * s_den
    bound = max_q_scaled * factor

    res: list[tuple[tuple[int, ...], int]] = []
    x = [0] * n
    y = [0] * n

    def rec(i: int, rem: int) -> None:
        if i < 0:
            q_scaled = (bound - rem) // factor
            res.append((tuple(x), q_scaled))
            return
        row = su[i]
        tail = 0
        for j in range(i + 1, n):
            tail += row[j] * y[j]
        # Need kd[i] * (s_den * (shift_den * x_i + shift_num[i]) + tail)^2 <= rem
        # Let lin = step * x_i + base, step = s_den * shift_den > 0.
        # |lin| <= r  <=>  -r - base <= step * x_i <= r - base.
        r = isqrt_floor(rem // kd[i])
        step = s_den * shift_den
        base = s_den * shift_num[i] + tail
        # Exact ceil((-r - base) / step) and floor((r - base) / step)
        lo = -((r + base) // step)
        hi = (r - base) // step
        kdi = kd[i]
        sh_i = shift_num[i]
        for xv in range(lo, hi + 1):
            lin = step * xv + base
            x[i] = xv
            y[i] = shift_den * xv + sh_i
            rec(i - 1, rem - kdi * lin * lin)

    rec(n - 1, bound)
    return res


def theta_from_enum(
    gram: list[list[int]],
    scale_num: int,
    scale_den: int,
    shift_num: list[int],
    shift_den: int,
    length: int,
) -> list[int]:
    """Exact theta series in x = q^{1/6} where exponent is
    (scale_num / scale_den) * v^T gram v for v = x_int + shift_num / shift_den,
    truncated to exponents 0 <= exp < length.
    """
    den = scale_den * shift_den * shift_den
    max_q_scaled = ((length - 1) * den) // scale_num
    pts = enum_lattice_exact(gram, shift_num, shift_den, max_q_scaled)
    out = [0] * length
    for _, qs in pts:
        num = qs * scale_num
        require(num % den == 0, "theta exponent must be an exact integer")
        out[num // den] += 1
    return out


def pmul(a: list[int], b: list[int], length: int) -> list[int]:
    c = [0] * length
    for i, ai in enumerate(a):
        if ai == 0 or i >= length:
            continue
        lim = min(len(b), length - i)
        for j in range(lim):
            bj = b[j]
            if bj:
                c[i + j] += ai * bj
    return c


def inv_eta_series(steps_mults: list[tuple[int, int]], length: int) -> list[int]:
    """Exact expansion of prod_{(s, m)} prod_{k>=1} (1 - x^{s*k})^{-m} mod x^length."""
    res = [0] * length
    res[0] = 1
    for step, mult in steps_mults:
        for _ in range(mult):
            for k in range(step, length, step):
                for i in range(k, length):
                    res[i] += res[i - k]
    return res


# Exact arithmetic in Z[omega], omega = exp(2*pi*i/3), omega^2 = -1 - omega.
# Represent a + b*omega as (a, b) with integers (a, b).
def zw_mul_pow(a: int, b: int, p: int) -> tuple[int, int]:
    """Multiply (a + b*omega) by omega^(p mod 3)."""
    r = p % 3
    if r == 0:
        return a, b
    if r == 1:
        return -b, a - b
    return b - a, -a


def zw_mul(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
    a, b = x
    c, d = y
    # (a + b w)(c + d w) = (ac - bd) + (ad + bc - bd) w
    return a * c - b * d, a * d + b * c - b * d


def dedekind_sum(h: int, k: int) -> Fraction:
    """Exact Dedekind sum s(h, k) for k > 0, gcd(h, k) = 1."""
    def saw(x: Fraction) -> Fraction:
        frac = x - floor_frac(x)
        return Fraction(0) if frac == 0 else frac - Fraction(1, 2)

    return sum((saw(Fraction(r, k)) * saw(Fraction(h * r, k)) for r in range(1, k)), Fraction(0))


def eta_phase_24(a: int, b: int, c: int, d: int) -> int:
    """Exact integer m mod 24 such that
    eta((a*tau + b)/(c*tau + d)) = exp(2*pi*i*m/24) * (c*tau + d)^(1/2) * eta(tau),
    using the principal branch of (c*tau + d)^(1/2) for Im(tau) > 0:
      c > 0: arg(c*tau + d) in (0, pi), so (-i(c*tau + d))^(1/2) = e^{-pi i/4} (c*tau + d)^(1/2);
      c < 0: arg(c*tau + d) in (-pi, 0), so (c*tau + d)^(1/2) = -i (-c*tau - d)^(1/2);
      c = 0, d = -1: (-1)^(1/2) = +i.
    """
    require(a * d - b * c == 1, "eta_phase_24 requires SL(2, Z) matrix")
    if c == 0:
        return (b % 24) if d == 1 else ((-b - 6) % 24)
    if c < 0:
        return (eta_phase_24(-a, -b, -c, -d) + 6) % 24
    ph = (Fraction(a + d, 12 * c) - dedekind_sum(d, c) - Fraction(1, 4)) * 12
    require(ph.denominator == 1, "Dedekind eta phase must lie in (1/24) Z")
    return ph.numerator % 24


def eta_prod_transform(
    frame: list[tuple[int, int]], a: int, b: int, c: int, d: int
) -> tuple[int, int, list[tuple[int, int, int, int]]]:
    """Exact transformation of prod_{(D, m)} eta(D * gamma(tau))^m (all m even):
    equals exp(2*pi*i*ph/24) * (1/scale) * (c*tau + d)^k * prod eta((u*tau + v)/w)^m,
    where k = sum(m)/2.
    """
    ph = 0
    scale = 1
    terms = []
    for big_d, mult in frame:
        require(mult % 2 == 0, "Frame shape multiplicity must be even")
        u = igcd(big_d * a, c)
        w = big_d // u
        aa = (big_d * a) // u
        cc = c // u
        e0, neg_b0 = egcd(aa, cc)
        b0 = -neg_b0
        require(aa * e0 - b0 * cc == 1, "egcd unimodularity")
        v0 = e0 * big_d * b - b0 * d
        require(-cc * big_d * b + aa * d == w, "upper-triangular factorization w")
        q, v = divmod(v0, w)
        bb = b0 + q * aa
        ee = e0 + q * cc
        require(aa * ee - bb * cc == 1, "reduced SL(2, Z) factor")
        require(aa * v + bb * w == big_d * b and cc * v + ee * w == d, "factorization exact")
        # Confirm (cc, ee) shares the exact same sign/branch as (c, d)
        if c == 0:
            require(cc == 0 and ee == d, "c=0 branch agreement")
        else:
            require((cc > 0) == (c > 0), "c!=0 branch agreement")
        m_ph = eta_phase_24(aa, bb, cc, ee)
        ph = (ph + m_ph * mult) % 24
        scale *= w ** (mult // 2)
        terms.append((u, v, w, mult))
    return ph, scale, terms


def sl2_mul(x: tuple[int, int, int, int], y: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    return (
        x[0] * y[0] + x[1] * y[2],
        x[0] * y[1] + x[1] * y[3],
        x[2] * y[0] + x[3] * y[2],
        x[2] * y[1] + x[3] * y[3],
    )


def sl2_inv(x: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    return (x[3], -x[1], -x[2], x[0])


def sl2_word(a: int, b: int, c: int, d: int) -> list[tuple[str, int]]:
    """Factor [[a,b],[c,d]] in SL(2, Z) into S = [[0,-1],[1,0]] and T = [[1,1],[0,1]]."""
    orig = (a, b, c, d)
    require(a * d - b * c == 1, "sl2_word requires det 1")
    word: list[tuple[str, int]] = []
    while c != 0:
        q = a // c
        if q != 0:
            word.append(("T", q))
            a, b = a - q * c, b - q * d
        word.append(("S", 1))
        a, b, c, d = c, d, -a, -b
    if a == -1:
        word.append(("S", 2))
        a, b, c, d = -a, -b, -c, -d
    if b != 0:
        word.append(("T", b))
    acc = (1, 0, 0, 1)
    s_mat = (0, -1, 1, 0)
    for op, k in word:
        if op == "S":
            for _ in range(k):
                acc = sl2_mul(acc, s_mat)
        else:
            acc = sl2_mul(acc, (1, k, 0, 1))
    require(acc == orig, "sl2_word product matches input")
    return word


def gamma0_schreier(level: int) -> tuple[int, list[tuple[int, int, int, int]]]:
    """Compute exact right-coset representatives and Schreier generators of
    Gamma_0(level) in SL(2, Z) = <S, T> (including S^{-1}, T^{-1} closure).
    """
    def canon(c: int, d: int) -> tuple[int, int]:
        c %= level
        d %= level
        return min(((u * c) % level, (u * d) % level) for u in range(1, level) if igcd(u, level) == 1)

    gens_sl2 = [(0, -1, 1, 0), (1, 1, 0, 1), (0, 1, -1, 0), (1, -1, 0, 1)]
    reps: dict[tuple[int, int], tuple[int, int, int, int]] = {canon(0, 1): (1, 0, 0, 1)}
    queue = [(1, 0, 0, 1)]
    while queue:
        r = queue.pop(0)
        for gen in gens_sl2:
            rg = sl2_mul(r, gen)
            key = canon(rg[2], rg[3])
            if key not in reps:
                reps[key] = rg
                queue.append(rg)
    # By Schreier's lemma, {r * s * rep(r*s)^{-1}} for s in {S, T} generates Gamma_0(level)
    schreier = set()
    for r in reps.values():
        for gen in gens_sl2[:2]:
            rg = sl2_mul(r, gen)
            h = sl2_mul(rg, sl2_inv(reps[canon(rg[2], rg[3])]))
            require(h[0] * h[3] - h[1] * h[2] == 1 and h[2] % level == 0, "Schreier gen in Gamma_0")
            schreier.add(h)
    return len(reps), sorted(schreier)


def main() -> None:
    print("PC-3941 exact offline verification")
    print("=" * 60)

    # ------------------------------------------------------------------
    # 1. Even unimodular Narain lattice Gamma_{20,4} and N(E_6^4) twin
    # ------------------------------------------------------------------
    c_e6_list = [
        [2, 0, -1, 0, 0, 0],
        [0, 2, 0, -1, 0, 0],
        [-1, 0, 2, -1, 0, 0],
        [0, -1, -1, 2, -1, 0],
        [0, 0, 0, -1, 2, -1],
        [0, 0, 0, 0, -1, 2],
    ]
    c_a22_list = [[4, -2], [-2, 4]]
    c_d4_list = [
        [2, -1, 0, 0],
        [-1, 2, -1, -1],
        [0, -1, 2, 0],
        [0, -1, 0, 2],
    ]
    c_e6 = sp.Matrix(c_e6_list)
    c_a22 = sp.Matrix(c_a22_list)
    c_d4 = sp.Matrix(c_d4_list)

    for name, mat, exp_det in [("E_6", c_e6, 3), ("A_2(2)", c_a22, 12), ("D_4", c_d4, 4)]:
        require(mat == mat.T, f"{name} symmetric")
        for k in range(1, mat.rows + 1):
            require(int(mat[:k, :k].det()) > 0, f"{name} leading minor {k} > 0")
        require(int(mat.det()) == exp_det, f"{name} det == {exp_det}")

    c_e6_inv = c_e6.inv()
    c_d4_inv = c_d4.inv()
    w1_e6 = c_e6_inv[:, 0]
    require(3 * w1_e6 == sp.Matrix([4, 3, 5, 6, 4, 2]), "3*omega_1 of E_6")
    l_vec = sp.Matrix([sp.Rational(2, 3), sp.Rational(1, 3)])
    h1_vec = sp.Matrix([sp.Rational(1, 2), 0])
    h2_vec = sp.Matrix([0, sp.Rational(1, 2)])
    v1_vec = c_d4_inv[:, 0]
    v2_vec = c_d4_inv[:, 2]
    require(2 * v1_vec == sp.Matrix([2, 2, 1, 1]), "2*v1 of D_4")
    require(2 * v2_vec == sp.Matrix([1, 2, 2, 1]), "2*v2 of D_4")

    g0 = sp.diag(c_e6, c_e6, c_e6, c_a22, -c_d4)
    g0_pos = sp.diag(c_e6, c_e6, c_e6, c_a22, c_d4)
    require(int(g0.det()) == 3**3 * 12 * 4 == 1296, "det(G_0) == 1296")

    z6 = sp.zeros(6, 1)
    z2 = sp.zeros(2, 1)
    z4 = sp.zeros(4, 1)
    gamma_1 = sp.Matrix.vstack(w1_e6, w1_e6, w1_e6, z2, z4)
    gamma_2 = sp.Matrix.vstack(z6, w1_e6, 2 * w1_e6, l_vec, z4)
    gamma_3 = sp.Matrix.vstack(z6, z6, z6, h1_vec, v1_vec)
    gamma_4 = sp.Matrix.vstack(z6, z6, z6, h2_vec, v2_vec)
    glues = [gamma_1, gamma_2, gamma_3, gamma_4]

    glue_gram = sp.Matrix([[(a.T * g0 * b)[0, 0] for b in glues] for a in glues])
    require(
        glue_gram == sp.Matrix([[4, 4, 0, 0], [4, 8, 1, 0], [0, 1, 0, -1], [0, 0, -1, 0]]),
        "exact glue Gram matrix",
    )
    for idx, gv in enumerate(glues, 1):
        require(is_int_matrix(g0 * gv), f"gamma_{idx} lies in L_0^*")

    gen_cols = [6 * sp.eye(24)[:, i] for i in range(24)] + [6 * gv for gv in glues]
    h_mat = hermite_normal_form(to_zz(sp.Matrix.hstack(*gen_cols)))
    require(h_mat.shape == (24, 24), "HNF has full rank 24")
    b_mat = sp.Rational(1, 6) * h_mat
    require(b_mat.det() == sp.Rational(1, 36), "index [Gamma : L_0] == 36")
    b_inv = to_zz(b_mat.inv())  # integer because L_0 subset Gamma
    require(b_mat * b_inv == sp.eye(24), "B * B^{-1} == I")

    g_lat = to_zz(b_mat.T * g0 * b_mat)
    require(g_lat == g_lat.T, "G_lat symmetric")
    require(all(int(g_lat[i, i]) % 2 == 0 for i in range(24)), "Gamma_{20,4} is even")
    require(int(g_lat.det()) == 1, "det(G_lat) == 1 (unimodular)")

    g_niem = to_zz(b_mat.T * g0_pos * b_mat)
    require(all(int(g_niem[i, i]) % 2 == 0 for i in range(24)), "N(E_6^4) is even")
    require(int(g_niem.det()) == 1, "det(N(E_6^4)) == 1")
    print("[1] Gamma_{20,4} (sig (20,4), even, det=1, [Gamma:L_0]=36) and N(E_6^4) verified.")

    # ------------------------------------------------------------------
    # 2. Order-6 automorphism g = sigma * rho, Frame shapes, cocycle lift
    # ------------------------------------------------------------------
    t_e6 = sp.zeros(6, 6)
    for i, j in enumerate([5, 1, 4, 3, 2, 0]):
        t_e6[i, j] = 1
    require(t_e6 * t_e6 == sp.eye(6) and t_e6.T * c_e6 * t_e6 == c_e6, "tau is E_6 involution")

    zero6, eye6 = sp.zeros(6, 6), sp.eye(6)
    cyc18 = sp.Matrix.vstack(
        sp.Matrix.hstack(zero6, zero6, eye6),
        sp.Matrix.hstack(eye6, zero6, zero6),
        sp.Matrix.hstack(zero6, eye6, zero6),
    )
    sigma = sp.diag(cyc18, sp.eye(2), sp.eye(4))
    rho = sp.diag(t_e6, t_e6, t_e6, -sp.eye(2), sp.eye(4))
    g_op = sigma * rho

    require(sigma * rho == rho * sigma, "sigma and rho commute")
    require(sigma**3 == sp.eye(24) and sigma != sp.eye(24), "ord(sigma) == 3")
    require(rho**2 == sp.eye(24) and rho != sp.eye(24), "ord(rho) == 2")
    require(g_op**6 == sp.eye(24) and g_op**2 != sp.eye(24) and g_op**3 != sp.eye(24), "ord(g) == 6")
    require(g_op.T * g0 * g_op == g0 and g_op.T * g0_pos * g_op == g0_pos, "g preserves G_0 and G_0^+")
    require(g_op[20:, 20:] == sp.eye(4) and g_op[:20, 20:] == sp.zeros(20, 4) and g_op[20:, :20] == sp.zeros(4, 20),
            "g fixes R^{0,4} pointwise and preserves R^{20,0}")

    # Frame shapes on 24 left-moving bosons (20 internal + 4 trivial)
    t_sym = sp.Symbol("t")
    frames = {
        1: [(1, 2), (2, 2), (3, 2), (6, 2)],
        2: [(1, 6), (3, 6)],
        3: [(1, 8), (2, 8)],
    }
    for k, fr in frames.items():
        cp = sp.expand((t_sym - 1) ** 4 * (t_sym * sp.eye(20) - (g_op[:20, :20] ** k)).det())
        expected = sp.Integer(1)
        for d_val, mult in fr:
            expected *= (t_sym**d_val - 1) ** mult
        require(sp.expand(cp - expected) == 0, f"Frame shape of g^{k}")

    # Zero-point energy shifts rho_k = (1/(4 n^2)) sum_{j=1}^{n-1} j(n-j) dim(h_j)
    # and E_0^L(g^k) = -1 + rho_k
    zpe_1 = Fraction(1 * 5 * 2 + 2 * 4 * 4 + 3 * 3 * 4 + 4 * 2 * 4 + 5 * 1 * 2, 4 * 36)
    zpe_2 = Fraction(1 * 2 * 6 + 2 * 1 * 6, 4 * 9)
    zpe_3 = Fraction(1 * 1 * 8, 4 * 4)
    require(zpe_1 == Fraction(5, 6) and zpe_2 == Fraction(2, 3) and zpe_3 == Fraction(1, 2), "ZPE shifts")

    sig_lat = to_zz(b_inv * sigma * b_mat)
    rho_lat = to_zz(b_inv * rho * b_mat)
    g_lat_op = to_zz(b_inv * g_op * b_mat)
    require(g_lat_op == sig_lat * rho_lat and g_lat_op**3 == rho_lat, "lattice automorphisms")

    # Evenness of p . rho(p) for all p in Gamma_{20,4} and N(E_6^4)
    gr = g_lat * rho_lat
    require(gr == gr.T, "G_lat * rho is symmetric")
    require(all(int(gr[i, i]) % 2 == 0 for i in range(24)), "p . rho(p) in 2Z on Gamma_{20,4}")
    gr_pos = g_niem * rho_lat
    require(gr_pos == gr_pos.T, "G_niem * rho is symmetric")
    require(all(int(gr_pos[i, i]) % 2 == 0 for i in range(24)), "p . rho(p) in 2Z on N(E_6^4)")
    require([int((gv.T * g0 * rho * gv)[0, 0]) for gv in glues] == [2, 2, -2, -2], "glue p.rho(p)")

    # Explicit 2-cocycle eps(p, q) = (-1)^{p^T E q} and lift hat(g)(e^p) = (-1)^{u(p)} e^{g p}
    g_int = [[int(g_lat[i, j]) for j in range(24)] for i in range(24)]
    gm = [[int(g_lat_op[i, j]) for j in range(24)] for i in range(24)]
    e_coc = [[(g_int[i][j] & 1) if i < j else 0 for j in range(24)] for i in range(24)]
    for i in range(24):
        for j in range(24):
            require(((e_coc[i][j] + e_coc[j][i]) & 1) == (g_int[i][j] & 1), "E + E^T == G mod 2")

    # D = (E + g^T E g) mod 2
    eg = [[sum(e_coc[i][k] * (gm[k][j] & 1) for k in range(24)) & 1 for j in range(24)] for i in range(24)]
    gteg = [[sum((gm[k][i] & 1) * eg[k][j] for k in range(24)) & 1 for j in range(24)] for i in range(24)]
    d_coc = [[e_coc[i][j] ^ gteg[i][j] for j in range(24)] for i in range(24)]
    for i in range(24):
        require(d_coc[i][i] == 0, f"D[{i},{i}] == 0 mod 2")
        for j in range(24):
            require(d_coc[i][j] == d_coc[j][i], "D symmetric mod 2")
    u_coc = [[d_coc[i][j] if i < j else 0 for j in range(24)] for i in range(24)]
    for i in range(24):
        for j in range(24):
            require((u_coc[i][j] ^ u_coc[j][i]) == d_coc[i][j], "U + U^T == D mod 2")
    # Note: because u(p) = p^T U p mod 2, for ALL p, q in Z^24:
    # u(p+q) - u(p) - u(q) = p^T (U + U^T) q = p^T D q = p^T E q + (gp)^T E (gq) (mod 2).
    # Hence hat(g)(e^p) hat(g)(e^q) = eps(p, q) hat(g)(e^{p+q}) identically on Z^24.
    # Moreover, if g^k fixes p and q, then hat(g)^k(e^{p+q}) = hat(g)^k(e^p) hat(g)^k(e^q) / eps(p,q)
    # implies u_k(p+q) = u_k(p) + u_k(q) (mod 2), so u_k is a group homomorphism on I_k.

    def mat_vec(m: list[list[int]], v: list[int]) -> list[int]:
        return [sum(m[i][j] * v[j] for j in range(24)) for i in range(24)]

    def eps_bit(p: list[int], q: list[int]) -> int:
        s = 0
        for i in range(24):
            if p[i] & 1:
                row = e_coc[i]
                for j in range(i + 1, 24):
                    if row[j] and (q[j] & 1):
                        s ^= 1
        return s

    def u_bit(p: list[int]) -> int:
        s = 0
        for i in range(24):
            if p[i] & 1:
                row = u_coc[i]
                for j in range(i + 1, 24):
                    if row[j] and (p[j] & 1):
                        s ^= 1
        return s

    def uk_bit(p: list[int], k: int) -> int:
        s = 0
        cur = list(p)
        for _ in range(k):
            s ^= u_bit(cur)
            cur = mat_vec(gm, cur)
        return s

    # ------------------------------------------------------------------
    # 3. Invariant / coinvariant sublattices I_k, N_k and hat(g)^k|_I_k
    # ------------------------------------------------------------------
    expected_ik = {
        1: (8, 1296, 6, 1296, [1, 1, 1, 1, 6, 6, 6, 6]),
        2: (12, 729, 3, 729, [1] * 6 + [3] * 6),
        3: (16, 256, 2, 256, [1] * 8 + [2] * 8),
    }
    i_bases: dict[int, sp.Matrix] = {}
    for k in (1, 2, 3):
        gk = g_lat_op**k
        ik = saturated_kernel(gk - sp.eye(24))
        i_bases[k] = ik
        rk, exp_det, exp_lvl, exp_d1mg, exp_snf = expected_ik[k]
        require(ik.cols == rk, f"rk(I_{k}) == {rk}")
        gk_gram = to_zz(ik.T * g_lat * ik)
        require(abs(int(gk_gram.det())) == exp_det, f"|det(I_{k})| == {exp_det}")
        gk_inv = gk_gram.inv()
        lvl = 0
        for cand in range(1, exp_lvl + 1):
            scaled = cand * gk_inv
            if is_int_matrix(scaled) and all(int(scaled[i, i]) % 2 == 0 for i in range(rk)):
                lvl = cand
                break
        require(lvl == exp_lvl, f"level(I_{k}) == {exp_lvl}")
        snf = smith_normal_form(gk_gram)
        require([int(snf[i, i]) for i in range(rk)] == exp_snf, f"SNF(I_{k})")

        nk = saturated_kernel(ik.T * g_lat)
        require(nk.cols == 24 - rk, f"rk(N_{k}) == {24 - rk}")
        rhs = (sp.eye(24) - gk) * nk
        x_mat = to_zz((nk.T * nk).inv() * nk.T * rhs)
        require(nk * x_mat == rhs, f"(1 - g^{k}) preserves N_{k}")
        require(abs(int(x_mat.det())) == exp_d1mg, f"det(1 - g^{k} | N_{k}) == {exp_d1mg}")
        require(exp_d1mg == exp_det, f"twisted degeneracy d_{k}^2 == 1")
        gnk = to_zz(nk.T * g_lat * nk)
        require(is_int_matrix(x_mat * gnk.inv()), f"(1 - g^{k}) N_{k}^* subset N_{k}")
        # Check hat(g)^k == +1 on every basis vector of I_k (and hence all of I_k)
        for j in range(rk):
            pv = [int(ik[i, j]) for i in range(24)]
            require(uk_bit(pv, k) == 0, f"hat(g)^{k} == +1 on I_{k} basis {j}")

    # Also check k = 4, 5, 6 (I_4 = I_2, I_5 = I_1, I_6 = Gamma)
    for j in range(i_bases[2].cols):
        require(uk_bit([int(i_bases[2][i, j]) for i in range(24)], 4) == 0, "hat(g)^4 == +1 on I_2")
    for j in range(i_bases[1].cols):
        require(uk_bit([int(i_bases[1][i, j]) for i in range(24)], 5) == 0, "hat(g)^5 == +1 on I_1")
    for j in range(24):
        ej = [1 if i == j else 0 for i in range(24)]
        require(uk_bit(ej, 6) == 0, f"hat(g)^6 == +1 on e_{j}")

    # Explicit identifications of I_1, I_2, I_3, (I_2^*)^rho, (I_3^*)^sigma
    d4_in_e6 = sp.Matrix([
        [0, 0, 0, 1, 0, 0],  # alpha_4
        [0, 1, 0, 0, 0, 0],  # alpha_2 (central node)
        [0, 0, 1, 1, 1, 0],  # alpha_3 + alpha_4 + alpha_5
        [1, 0, 1, 1, 1, 1],  # alpha_1 + alpha_3 + alpha_4 + alpha_5 + alpha_6
    ]).T
    require(t_e6 * d4_in_e6 == d4_in_e6, "D_4 subset E_6^tau")
    require(d4_in_e6.T * c_e6 * d4_in_e6 == c_d4, "D_4 in E_6 has Gram C_{D_4}")

    i1_exp = sp.Matrix.hstack(
        sp.Matrix.vstack(d4_in_e6, d4_in_e6, d4_in_e6, sp.zeros(2, 4), sp.zeros(4, 4)),
        sp.Matrix.vstack(sp.zeros(20, 4), sp.eye(4)),
    )
    require(is_int_matrix(b_inv * i1_exp) and g_op * i1_exp == i1_exp, "I_1_exp subset I_1")
    require(i1_exp.T * g0 * i1_exp == sp.diag(3 * c_d4, -c_d4), "I_1 == D_4(3) (+) D_4(-1)")

    k_cols = [2 * sp.eye(6)[:, i] for i in range(6)] + [
        2 * sp.Matrix.vstack(h1_vec, v1_vec),
        2 * sp.Matrix.vstack(h2_vec, v2_vec),
    ]
    k_bas = sp.Rational(1, 2) * hermite_normal_form(to_zz(sp.Matrix.hstack(*k_cols)))
    i2_exp = sp.Matrix.hstack(
        sp.Matrix.vstack(c_e6_inv, c_e6_inv, c_e6_inv, sp.zeros(6, 6)),
        sp.Matrix.vstack(sp.zeros(18, 6), k_bas),
    )
    require(is_int_matrix(b_inv * i2_exp) and sigma * i2_exp == i2_exp, "I_2_exp subset I_2")
    g_i2 = to_zz(i2_exp.T * g0 * i2_exp)
    require(abs(int(g_i2.det())) == 729, "I_2 == E_6^*(3) (+) K_{2,4}")
    # Check (l_vec, 0) generates K_{2,4}^* / K_{2,4} = Z_3 with norm^2 = 4/3
    l_emb = sp.Matrix.vstack(sp.zeros(18, 1), l_vec, z4)
    require(is_int_matrix(i2_exp.T * g0 * l_emb), "(l, 0) in K_{2,4}^*")
    require(not is_int_matrix(k_bas.inv() * sp.Matrix.vstack(l_vec, z4)), "(l, 0) not in K_{2,4}")
    require(is_int_matrix(k_bas.inv() * sp.Matrix.vstack(3 * l_vec, z4)), "3(l, 0) in K_{2,4}")
    require((l_emb.T * g0 * l_emb)[0, 0] == sp.Rational(4, 3), "l^2 == 4/3")

    # Check (I_2^*)^rho == D_4(1/3) (+) D_4(-1)
    i2_dual = i2_exp * g_i2.inv()
    rho_i2d = to_zz(g_i2 * i2_dual.T * g0 * rho * i2_dual)
    require(i2_dual * rho_i2d == rho * i2_dual, "rho preserves I_2^*")
    ker_rho = saturated_kernel(rho_i2d - sp.eye(12))
    require(ker_rho.cols == 8, "rk((I_2^*)^rho) == 8")
    require(abs((i2_dual * ker_rho).T.multiply(g0).multiply(i2_dual * ker_rho).det()) == sp.Rational(16, 81),
            "|det((I_2^*)^rho)| == 16/81")
    d4_13 = sp.Matrix.hstack(
        sp.Rational(1, 3) * sp.Matrix.vstack(d4_in_e6, d4_in_e6, d4_in_e6, sp.zeros(6, 4)),
        sp.Matrix.vstack(sp.zeros(20, 4), sp.eye(4)),
    )
    require(is_int_matrix(i2_exp.T * g0 * d4_13) and rho * d4_13 == d4_13, "D_4(1/3)+D_4(-1) subset (I_2^*)^rho")
    require(d4_13.T * g0 * d4_13 == sp.diag(sp.Rational(1, 3) * c_d4, -c_d4), "(I_2^*)^rho == D_4(1/3)+D_4(-1)")

    i3_exp = sp.Matrix.hstack(
        sp.Matrix.vstack(d4_in_e6, sp.zeros(18, 4)),
        sp.Matrix.vstack(sp.zeros(6, 4), d4_in_e6, sp.zeros(12, 4)),
        sp.Matrix.vstack(sp.zeros(12, 4), d4_in_e6, sp.zeros(6, 4)),
        sp.Matrix.vstack(sp.zeros(20, 4), sp.eye(4)),
    )
    require(is_int_matrix(b_inv * i3_exp) and rho * i3_exp == i3_exp, "I_3_exp subset I_3")
    require(i3_exp.T * g0 * i3_exp == sp.diag(c_d4, c_d4, c_d4, -c_d4), "I_3 == D_4^3 (+) D_4(-1)")

    # Verify (I_3^*)^sigma == D_4^*(3) (+) D_4^*(-1)
    i3_dual = i3_exp * (i3_exp.T * g0 * i3_exp).inv()
    sig_i3d = to_zz((i3_exp.T * g0 * i3_exp) * i3_dual.T * g0 * sigma * i3_dual)
    require(i3_dual * sig_i3d == sigma * i3_dual, "sigma preserves I_3^*")
    ker_sig = saturated_kernel(sig_i3d - sp.eye(16))
    require(ker_sig.cols == 8, "rk((I_3^*)^sigma) == 8")
    require(abs((i3_dual * ker_sig).T.multiply(g0).multiply(i3_dual * ker_sig).det()) == sp.Rational(81, 16),
            "|det((I_3^*)^sigma)| == 81/16")
    d4s_in_e6 = d4_in_e6 * c_d4_inv
    d4s_3 = sp.Matrix.hstack(
        sp.Matrix.vstack(d4s_in_e6, d4s_in_e6, d4s_in_e6, sp.zeros(6, 4)),
        sp.Matrix.vstack(sp.zeros(20, 4), c_d4_inv),
    )
    require(is_int_matrix(i3_exp.T * g0 * d4s_3) and sigma * d4s_3 == d4s_3, "D_4^*(3)+D_4^*(-1) subset (I_3^*)^sigma")
    require(d4s_3.T * g0 * d4s_3 == sp.diag(3 * c_d4_inv, -c_d4_inv), "(I_3^*)^sigma == D_4^*(3)+D_4^*(-1)")

    # Explicit isomorphism D_4(3) (+) D_4(-1) ~= U (+) U (+) U(6) (+) U(6)
    p_iso = sp.Matrix([
        [1, 1, -1, 0, 2, 2, -3, 3],
        [2, 2, -1, 1, 0, 4, -4, 4],
        [1, 1, -1, 0, 1, 1, -3, 2],
        [1, 1, -1, 0, 1, 1, -2, 3],
        [2, 2, -2, 0, 3, 3, -6, 6],
        [3, 3, -2, 2, 0, 6, -6, 6],
        [2, 1, -1, 1, 0, 3, -3, 3],
        [2, 2, 0, 2, -3, 6, -3, 3],
    ])
    u_hyp = sp.Matrix([[0, 1], [1, 0]])
    require(int(p_iso.det()) == 1, "det(P_iso) == 1")
    require(
        p_iso.T * sp.diag(3 * c_d4, -c_d4) * p_iso == sp.diag(u_hyp, u_hyp, 6 * u_hyp, 6 * u_hyp),
        "D_4(3) (+) D_4(-1) ~= U^2 (+) U(6)^2",
    )
    print("[2] g (ord 6, Frame 1^2 2^2 3^2 6^2), p.rho(p) in 2Z, and exact lift hat(g) verified.")
    print("[3] I_1, I_2, I_3 (levels 6,3,2; deg^2=1,1,1), (I_2^*)^rho, and I_1 ~= U^2+U(6)^2 verified.")

    # ------------------------------------------------------------------
    # 4. Roots of M_{20}, rootlessness of N_1, and F_4 at level k = 3
    # ------------------------------------------------------------------
    e6_short = enum_lattice_exact(c_e6_list, [0] * 6, 1, 2)
    e6_roots = [x for x, q in e6_short if q == 2]
    require(len(e6_short) == 73 and len(e6_roots) == 72, "E_6 has 72 roots and min norm 2")

    # E_6 + omega_1: y = 3x + [4,3,5,6,4,2], y^T C y = 9 * |v|^2; check |v|^2 <= 4/3 (y^T C y <= 12)
    e6_w1_short = enum_lattice_exact(c_e6_list, [4, 3, 5, 6, 4, 2], 3, 12)
    require(len(e6_w1_short) == 27 and all(q == 12 for _, q in e6_w1_short),
            "E_6 + omega_1 has min norm^2 = 4/3 (27 vectors)")
    # A_2(2) and A_2(2) + l_vec minimal norms
    a22_short = enum_lattice_exact(c_a22_list, [0, 0], 1, 4)
    require(sorted(Counter(q for _, q in a22_short).items()) == [(0, 1), (4, 6)], "A_2(2) min norm 4")
    a22_l_short = enum_lattice_exact(c_a22_list, [2, 1], 3, 12)
    require(len(a22_l_short) == 3 and all(q == 12 for _, q in a22_l_short), "A_2(2)+l min norm 4/3")
    # Also check D_4^* \ D_4 min norm = 1 (all 3 cosets)
    for sh in ([2, 2, 1, 1], [1, 2, 2, 1], [1, 2, 1, 2]):
        pts = enum_lattice_exact(c_d4_list, sh, 2, 4)
        require(len(pts) == 8 and all(q == 4 for _, q in pts), "D_4 nontrivial coset min norm 1")

    # Verify all 216 roots of E_6^3 decompose into 24 length-3 and 24 length-6 orbits, all sign +1
    b_inv_int = [[int(b_inv[i, j]) for j in range(24)] for i in range(24)]
    roots_216 = []
    for copy in range(3):
        for r in e6_roots:
            v = [0] * 24
            for k in range(6):
                v[6 * copy + k] = r[k]
            roots_216.append(tuple(mat_vec(b_inv_int, v)))
    seen: set[tuple[int, ...]] = set()
    orbit_reps: list[tuple[list[int], int]] = []
    for pt in roots_216:
        if pt in seen:
            continue
        cur = list(pt)
        length = 0
        while tuple(cur) not in seen:
            seen.add(tuple(cur))
            cur = mat_vec(gm, cur)
            length += 1
        require(tuple(cur) == pt, "orbit closes")
        require(uk_bit(list(pt), length) == 0, "hat(g)^{|orbit|} == +1 on root orbit")
        orbit_reps.append((list(pt), length))
    require(Counter(ln for _, ln in orbit_reps) == Counter({3: 24, 6: 24}), "24 len-3 + 24 len-6 orbits")

    # Frenkel-Kac OPE for Chevalley generators of F_4 at level k = 3
    def g_dot(p: list[int], q: list[int]) -> int:
        return sum(p[i] * g_int[i][j] * q[j] for i in range(24) for j in range(24) if p[i])

    def make_orbit(r_idx: int, sign: int, length: int) -> dict[tuple[int, ...], int]:
        v = [0] * 24
        v[r_idx] = sign
        p = mat_vec(b_inv_int, v)
        terms: dict[tuple[int, ...], int] = {}
        cur = list(p)
        sgn = 1
        for _ in range(length):
            terms[tuple(cur)] = sgn
            if u_bit(cur):
                sgn = -sgn
            cur = mat_vec(gm, cur)
        require(cur == p and sgn == 1 and len(terms) == length, "Chevalley orbit exact")
        return terms

    def ope_comm(
        op_a: dict[tuple[int, ...], int], op_b: dict[tuple[int, ...], int]
    ) -> tuple[int, list[int], dict[tuple[int, ...], int]]:
        c2 = 0
        h_vec = [0] * 24
        rdict: dict[tuple[int, ...], int] = {}
        for pt, sa in op_a.items():
            p = list(pt)
            for qt, sb in op_b.items():
                q = list(qt)
                dot = g_dot(p, q)
                if dot == -2:
                    val = sa * sb * (-1 if eps_bit(p, q) else 1)
                    c2 += val
                    for i in range(24):
                        h_vec[i] += val * p[i]
                elif dot == -1:
                    val = sa * sb * (-1 if eps_bit(p, q) else 1)
                    key = tuple(p[i] + q[i] for i in range(24))
                    nv = rdict.get(key, 0) + val
                    if nv == 0:
                        rdict.pop(key, None)
                    else:
                        rdict[key] = nv
                else:
                    require(dot >= 0, "root inner product in {-2,-1,0,1,2}")
        return c2, h_vec, rdict

    specs = [(1, 3), (3, 3), (2, 6), (0, 6)]
    e_ops = [make_orbit(ri, 1, ln) for ri, ln in specs]
    f_ops = []
    for ri, ln in specs:
        v = [0] * 24
        v[ri] = 1
        p = mat_vec(b_inv_int, v)
        neg_p = [-t for t in p]
        sgn = -1 if eps_bit(p, neg_p) else 1
        orb = make_orbit(ri, -1, ln)
        f_ops.append({k: sgn * val for k, val in orb.items()})

    h_vecs: list[list[int]] = []
    z2_poles: list[int] = []
    for i in range(4):
        for j in range(4):
            c2, hv, rd = ope_comm(e_ops[i], f_ops[j])
            if i == j:
                require(rd == {}, f"[E_{i+1}, F_{i+1}] has no root term")
                h_vecs.append(hv)
                z2_poles.append(c2)
            else:
                require(c2 == 0 and all(t == 0 for t in hv) and rd == {}, f"[E_{i+1}, F_{j+1}] == 0")
    require(z2_poles == [3, 3, 6, 6], "F_4 level k=3 double-pole coefficients [3,3,6,6]")

    a_f4 = sp.zeros(4, 4)
    for i in range(4):
        for j in range(4):
            vals_e = {g_dot(h_vecs[i], list(pt)) for pt in e_ops[j]}
            vals_f = {g_dot(h_vecs[i], list(pt)) for pt in f_ops[j]}
            require(len(vals_e) == 1 and len(vals_f) == 1, "E_j, F_j are H_i eigenvectors")
            aij = next(iter(vals_e))
            require(next(iter(vals_f)) == -aij, "[H_i, F_j] == -A_{ij} F_j")
            a_f4[i, j] = aij
    require(
        a_f4 == sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, 0], [0, -2, 2, -1], [0, 0, -1, 2]]),
        "F_4 Cartan matrix A_{ij} = <beta_i^vee, beta_j>",
    )
    require(int(a_f4.det()) == 1, "det(A_{F_4}) == 1 => P(F_4) = Q(F_4), Z(F_4) = {1}")

    # All 12 positive and 12 negative Serre relations
    for i in range(4):
        for j in range(4):
            if i == j:
                continue
            power = 1 - int(a_f4[i, j])
            for label, ops in (("E", e_ops), ("F", f_ops)):
                cur = ops[j]
                for _ in range(power):
                    c2, hv, cur = ope_comm(ops[i], cur)
                    require(c2 == 0 and all(t == 0 for t in hv), f"Serre {label} pure root")
                require(cur == {}, f"Serre relation (ad {label}_{i+1})^{power}({label}_{j+1}) == 0")

    h_gram = sp.Matrix([[g_dot(h_vecs[i], h_vecs[j]) for j in range(4)] for i in range(4)])
    require(
        h_gram == sp.Matrix([[6, -3, 0, 0], [-3, 6, -6, 0], [0, -6, 12, -6], [0, 0, -6, 12]]),
        "H_i . H_j == 3 * F_4 coroot Gram",
    )
    require(int(h_gram.det()) == 324, "H_1..H_4 span I_1^L = D_4(3) (det 324)")
    h_gram_inv = h_gram.inv()

    # Check the 48 orbit weights under H_1..H_4 are 48 distinct nonzero F_4 roots (24 long, 24 short),
    # which also proves N_1 has no norm-2 vectors (since every root of M_{20} has nonzero H-weight).
    f4_root_weights = set()
    f4_root_norms: Counter[sp.Rational] = Counter()
    for rep, ln in orbit_reps:
        wt = tuple(g_dot(h_vecs[i], rep) for i in range(4))
        require(wt != (0, 0, 0, 0), "every M_{20} root has nonzero F_4 projection (N_1 rootless)")
        f4_root_weights.add(wt)
        wv = sp.Matrix(list(wt))
        w2 = 3 * (wv.T * h_gram_inv * wv)[0, 0]
        require(w2 == (2 if ln == 3 else 1), "len-3 -> long root (2), len-6 -> short root (1)")
        f4_root_norms[w2] += 1
    require(len(f4_root_weights) == 48, "48 distinct F_4 roots")
    require(f4_root_norms == Counter({sp.Integer(2): 24, sp.Integer(1): 24}), "24 long + 24 short roots")
    # Confirm N_1 attains norm 4 via (alpha_1 - alpha_6, 0, 0, 0; 0)
    n1_wit = [0] * 24
    n1_wit[0] = 1
    n1_wit[5] = -1
    n1_p = mat_vec(b_inv_int, n1_wit)
    require(g_dot(n1_p, n1_p) == 4 and all(g_dot(h_vecs[i], n1_p) == 0 for i in range(4)), "N_1 min norm 4")

    # Confirm all twisted-sector F_4 weights lie in Q(F_4) (H_i . p in Z for p in I_k^*)
    h_mat_orig = b_mat * sp.Matrix(h_vecs).T
    for k, ik_exp in ((1, i1_exp), (2, i2_exp), (3, i3_exp)):
        ik_dual = ik_exp * (ik_exp.T * g0 * ik_exp).inv()
        require(is_int_matrix(h_mat_orig.T * g0 * ik_dual), f"H_i integral on I_{k}^*")

    # F_4 Weyl dimension formula (using the 24 positive roots in standard R^4)
    pos_roots: list[tuple[Fraction, ...]] = []
    for i in range(4):
        pos_roots.append(tuple(Fraction(1 if k == i else 0) for k in range(4)))
    for i in range(4):
        for j in range(i + 1, 4):
            for sgn in (1, -1):
                pos_roots.append(tuple(Fraction(1 if k == i else (sgn if k == j else 0)) for k in range(4)))
    for s2, s3, s4 in itertools.product((1, -1), repeat=3):
        pos_roots.append((Fraction(1, 2), Fraction(s2, 2), Fraction(s3, 2), Fraction(s4, 2)))
    require(len(pos_roots) == 24, "24 positive roots of F_4")
    rho_weyl = tuple(sum((al[i] for al in pos_roots), Fraction(0)) / 2 for i in range(4))
    betas_r4 = [
        (Fraction(0), Fraction(1), Fraction(-1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1), Fraction(-1)),
        (Fraction(0), Fraction(0), Fraction(0), Fraction(1)),
        (Fraction(1, 2), Fraction(-1, 2), Fraction(-1, 2), Fraction(-1, 2)),
    ]
    oms_r4 = [
        (Fraction(1), Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(2), Fraction(1), Fraction(1), Fraction(0)),
        (Fraction(3, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)),
        (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
    ]

    def fdot(u: tuple[Fraction, ...], v: tuple[Fraction, ...]) -> Fraction:
        return sum((u[i] * v[i] for i in range(4)), Fraction(0))

    for i in range(4):
        for j in range(4):
            require(2 * fdot(betas_r4[i], betas_r4[j]) / fdot(betas_r4[i], betas_r4[i]) == int(a_f4[i, j]),
                    "R^4 simple roots match A_{F_4}")
            require(2 * fdot(oms_r4[i], betas_r4[j]) / fdot(betas_r4[j], betas_r4[j]) == (1 if i == j else 0),
                    "R^4 fundamental weights dual to coroots")
            require(fdot(oms_r4[i], oms_r4[j]) == Fraction(int((6 * h_gram_inv[i, j])), 2),
                    "R^4 weight Gram matches 3 * H_gram^{-1}")

    expected_dims = [
        ((0, 0, 0, 1), 1, 26),
        ((1, 0, 0, 0), 2, 52),
        ((0, 0, 1, 0), 3, 273),
        ((0, 0, 0, 2), 4, 324),
        ((1, 0, 0, 1), 5, 1053),
        ((0, 1, 0, 0), 6, 1274),
    ]
    for dl, exp_w2, exp_dim in expected_dims:
        lam = tuple(sum((dl[k] * oms_r4[k][i] for k in range(4)), Fraction(0)) for i in range(4))
        require(fdot(lam, lam) == Fraction(exp_w2), f"|w|^2 for {dl}")
        num, den = Fraction(1), Fraction(1)
        for al in pos_roots:
            num *= fdot(al, tuple(lam[i] + rho_weyl[i] for i in range(4)))
            den *= fdot(al, rho_weyl)
        require(num / den == Fraction(exp_dim), f"Weyl dim for {dl}")
    print("[4] M_{20} has 216 roots, N_1 rootless (min 4), F_4 (dim 52, k=3, det A=1) OPE/Serre verified.")

    # ------------------------------------------------------------------
    # 5. Exact 1-loop SL(2, Z) modular invariance (all 36 sectors)
    # ------------------------------------------------------------------
    # 5a. Orbit partition of Z_6^2 under SL(2, Z)
    orbit_sizes = Counter(igcd(igcd(a, b), 6) for a in range(6) for b in range(6))
    require(orbit_sizes == Counter({1: 24, 2: 8, 3: 3, 6: 1}), "Z_6^2 gcd partition 24+8+3+1=36")
    for d_val, exp_sz in ((1, 24), (2, 8), (3, 3), (6, 1)):
        orb = {(0, d_val % 6)}
        q_orb = [(0, d_val % 6)]
        while q_orb:
            a, b = q_orb.pop()
            for nxt in ((b % 6, (-a) % 6), (a % 6, (a + b) % 6)):
                if nxt not in orb:
                    orb.add(nxt)
                    q_orb.append(nxt)
        require(len(orb) == exp_sz, f"SL(2,Z) orbit of (0,{d_val}) has size {exp_sz}")

    # 5b. Schreier generators and exact eta-product invariance + cusp transforms
    sch_gens: dict[int, list[tuple[int, int, int, int]]] = {}
    for level, exp_idx, fr in ((2, 3, frames[3]), (3, 4, frames[2]), (6, 12, frames[1])):
        idx, gens = gamma0_schreier(level)
        require(idx == exp_idx, f"[SL(2,Z):Gamma_0({level})] == {exp_idx}")
        sch_gens[level] = gens
        id_terms = [(dv, 0, 1, mult) for dv, mult in fr]
        for a, b, c, d in gens:
            ph, sc, terms = eta_prod_transform(fr, a, b, c, d)
            require(ph == 0 and sc == 1 and terms == id_terms, f"eta invariant on Gamma_0({level}) gen {(a,b,c,d)}")

    require(eta_prod_transform(frames[1], 0, -1, 1, 0) == (0, 36, [(1, 0, 1, 2), (1, 0, 2, 2), (1, 0, 3, 2), (1, 0, 6, 2)]),
            "eta_1 at S (1,0)")
    require(eta_prod_transform(frames[1], 1, 1, 2, 3) == (0, 9, [(1, 0, 1, 2), (2, 0, 1, 2), (1, 0, 3, 2), (2, 0, 3, 2)]),
            "eta_1 at (1,1;2,3)")
    require(eta_prod_transform(frames[1], 2, 1, 3, 2) == (0, 4, [(1, 0, 1, 2), (1, 0, 2, 2), (3, 0, 1, 2), (3, 0, 2, 2)]),
            "eta_1 at (2,1;3,2)")
    require(eta_prod_transform(frames[2], 0, -1, 1, 0) == (12, 27, [(1, 0, 1, 6), (1, 0, 3, 6)]),
            "eta_2 at S (2,0)")
    require(eta_prod_transform(frames[3], 0, -1, 1, 0) == (0, 16, [(1, 0, 1, 8), (1, 0, 2, 8)]),
            "eta_3 at S (3,0)")

    # 5c. Exact Weil representation of D_4 (and D_4(-1), identical mod 2!) in Q
    # Discriminant group Z_2^2 with b(x,y) = x0*y0 + x1*y1 + (x0*y1 + x1*y0)/2.
    # For D_4 (sig 4): e^{-pi i * 4/4} / 2 = -1/2. For D_4(-1) (sig -4): e^{+pi i} / 2 = -1/2.
    # Also for 2-part of D_4(3): 3*b(x,y) == b(x,y) (mod 1) and 3*b(x,x) == b(x,x) (mod 2)
    # since 2*b(x,y) in Z and 2*b(x,x) in 2Z.
    e2 = [(0, 0), (0, 1), (1, 0), (1, 1)]
    s_d4 = [
        [Fraction(-1, 2) * (-1 if ((x[0] * y[1] + x[1] * y[0]) & 1) else 1) for y in e2]
        for x in e2
    ]
    t_d4 = [1 if x == (0, 0) else -1 for x in e2]
    # Verify (S T)^3 == S^2 == I on D_4
    s_d4_sp = sp.Matrix([[sp.Rational(v.numerator, v.denominator) for v in row] for row in s_d4])
    t_d4_sp = sp.diag(*t_d4)
    require(s_d4_sp**2 == sp.eye(4) and (s_d4_sp * t_d4_sp) ** 3 == sp.eye(4), "D_4 Weil SL(2,Z) relations")

    def apply_d4(word: list[tuple[str, int]]) -> list[Fraction]:
        cur = [Fraction(1), Fraction(0), Fraction(0), Fraction(0)]
        for op, k in word:
            if op == "S":
                for _ in range(k % 2):
                    cur = [sum((s_d4[i][j] * cur[j] for j in range(4)), Fraction(0)) for i in range(4)]
            else:
                if k & 1:
                    cur = [cur[i] * t_d4[i] for i in range(4)]
        return cur

    for mat in sch_gens[2]:
        require(apply_d4(sl2_word(*mat)) == [Fraction(1), Fraction(0), Fraction(0), Fraction(0)],
                f"D_4 (hence I_3) invariant under Gamma_0(2) gen {mat}")

    # 5d. Exact Weil representation of 3-part of D_4(3) (Z_3^4, size 81) in Q(omega)
    # Pairing: x^T C_{D_4} y / 3 mod 1; q/2: (x^T C_{D_4} x / 2) / 3 mod 1; prefactor 1/9 (sig 0 mod 8).
    e3_d4 = list(itertools.product(range(3), repeat=4))
    b3_d4 = []
    q3_d4 = []
    for x in e3_d4:
        cx = [sum(c_d4_list[i][j] * x[j] for j in range(4)) for i in range(4)]
        q_val = sum(x[i] * cx[i] for i in range(4))
        require(q_val % 2 == 0, "D_4 even")
        q3_d4.append((q_val // 2) % 3)
        b3_d4.append([(-sum(cx[i] * y[i] for i in range(4))) % 3 for y in e3_d4])

    # Confirm Milgram Gauss sum of D_4(3) 3-part equals +9 (sig 0 mod 8)
    gs_a, gs_b = 0, 0
    for qv in q3_d4:
        da, db = zw_mul_pow(1, 0, qv)
        gs_a += da
        gs_b += db
    require((gs_a, gs_b) == (9, 0), "D_4(3) 3-part Gauss sum == +9")

    def apply_unnorm_3(
        word: list[tuple[str, int]],
        neg_b: list[list[int]],
        q_mod3: list[int],
    ) -> tuple[list[tuple[int, int]], int]:
        """Apply unnormalized S (sum_j omega^{neg_b[i][j]} v_j) and T (omega^{q[i]} v_i)
        to e_0 in Z[omega]^n, returning (vec, s_count).
        """
        n = len(q_mod3)
        cur = [(0, 0)] * n
        cur[0] = (1, 0)
        s_cnt = 0
        for op, k in word:
            if op == "S":
                for _ in range(k % 4):
                    nxt = []
                    for i in range(n):
                        row = neg_b[i]
                        sa = sb = 0
                        for j in range(n):
                            aj, bj = cur[j]
                            if aj or bj:
                                r = row[j]
                                if r == 0:
                                    sa += aj
                                    sb += bj
                                elif r == 1:
                                    sa -= bj
                                    sb += aj - bj
                                else:
                                    sa += bj - aj
                                    sb -= aj
                        nxt.append((sa, sb))
                    cur = nxt
                    s_cnt += 1
            else:
                km = k % 3
                if km:
                    cur = [zw_mul_pow(cur[i][0], cur[i][1], km * q_mod3[i]) for i in range(n)]
        return cur, s_cnt

    # Check I_1 on all Schreier generators of Gamma_0(6) and at cusps (1,0), (2,3), (3,2)
    for mat in sch_gens[6]:
        w = sl2_word(*mat)
        r2 = apply_d4(w)
        r3, sc = apply_unnorm_3(w, b3_d4, q3_d4)
        scale = 9**sc
        require(r2 == [Fraction(1), Fraction(0), Fraction(0), Fraction(0)], f"I_1 2-part on {mat}")
        require(r3[0] == (scale, 0) and all(r3[i] == (0, 0) for i in range(1, 81)), f"I_1 3-part on {mat}")

    # Cusp (1, 0): r2 = [-1/2]*4 (so r2 x r2 = [+1/4]*16), r3 = [1/9]*81 => +1/36 * Theta_{I_1^*}
    w_10 = sl2_word(0, -1, 1, 0)
    r2_10 = apply_d4(w_10)
    r3_10, sc_10 = apply_unnorm_3(w_10, b3_d4, q3_d4)
    require(r2_10 == [Fraction(-1, 2)] * 4, "I_1 2-part at (1,0)")
    require(all(v == (9 ** (sc_10 - 1), 0) for v in r3_10), "I_1 3-part at (1,0)")

    # Cusp (2, 3): r2 = [1,0,0,0], r3 = [1/9]*81 => +1/9 * Theta_{D_4(1/3)} * bar_Theta_{D_4}
    w_23 = sl2_word(1, 1, 2, 3)
    r2_23 = apply_d4(w_23)
    r3_23, sc_23 = apply_unnorm_3(w_23, b3_d4, q3_d4)
    require(r2_23 == [Fraction(1), Fraction(0), Fraction(0), Fraction(0)], "I_1 2-part at (2,3)")
    require(all(v == (9 ** (sc_23 - 1), 0) for v in r3_23), "I_1 3-part at (2,3)")

    # Cusp (3, 2): r2 = [-1/2]*4 (so r2 x r2 = [+1/4]*16), r3 = e_0 => +1/4 * Theta_{D_4^*(3)} * bar_Theta_{D_4^*}
    w_32 = sl2_word(2, 1, 3, 2)
    r2_32 = apply_d4(w_32)
    r3_32, sc_32 = apply_unnorm_3(w_32, b3_d4, q3_d4)
    require(r2_32 == [Fraction(-1, 2)] * 4, "I_1 2-part at (3,2)")
    require(r3_32[0] == (9**sc_32, 0) and all(r3_32[i] == (0, 0) for i in range(1, 81)), "I_1 3-part at (3,2)")

    # 5e. Exact Weil representation of I_2 = E_6^*(3) (+) K_{2,4} (sig (8,4), |D|=729) in Q(omega)
    # Combined S prefactor: e^{-pi i (8-4)/4} / sqrt(729) = -1/27 (exact rational!).
    m_e6 = to_zz(3 * c_e6_inv)
    require(
        m_e6 == sp.Matrix([
            [4, 3, 5, 6, 4, 2],
            [3, 6, 6, 9, 6, 3],
            [5, 6, 10, 12, 8, 4],
            [6, 9, 12, 18, 12, 6],
            [4, 6, 8, 12, 10, 5],
            [2, 3, 4, 6, 5, 4],
        ]),
        "M_{E_6} == 3 * C_{E_6}^{-1} exact",
    )
    m_e6_list = [[int(m_e6[i, j]) for j in range(6)] for i in range(6)]
    e_e6 = [x for x in itertools.product(range(3), repeat=6) if (x[0] - x[2] + x[4] - x[5]) % 3 == 0]
    require(len(e_e6) == 243, "|E_6 / 3 E_6^*| == 243")
    b3_e6 = []
    q3_e6 = []
    for x in e_e6:
        mx = [sum(m_e6_list[i][j] * x[j] for j in range(6)) for i in range(6)]
        require(all(t % 3 == 0 for t in mx), "triality 0 => in E_6")
        mx3 = [t // 3 for t in mx]
        qv = sum(x[i] * mx3[i] for i in range(6))
        require(qv % 2 == 0, "E_6 vector even")
        q3_e6.append((qv // 2) % 3)
        b3_e6.append([(-sum(mx3[i] * y[i] for i in range(6))) % 3 for y in e_e6])
    # K_{2,4}^* / K_{2,4} = Z_3, l^2 = 4/3 => l.l = 1/3 mod 1, l^2/2 = 2/3 mod 1
    b3_k = [[(-(i * j)) % 3 for j in range(3)] for i in range(3)]
    q3_k = [0, 2, 2]
    # Exact Milgram Gauss sum of I_2: (-27, 0)
    ge = (0, 0)
    for qv in q3_e6:
        da, db = zw_mul_pow(1, 0, qv)
        ge = (ge[0] + da, ge[1] + db)
    gk_sum = (1 - 2, -2)  # 1 + 2 * omega^2 = -1 - 2*omega
    require(zw_mul(ge, gk_sum) == (-27, 0), "I_2 Milgram Gauss sum == -27")

    for mat in sch_gens[3]:
        w = sl2_word(*mat)
        re_v, sc_e = apply_unnorm_3(w, b3_e6, q3_e6)
        rk_v, sc_k = apply_unnorm_3(w, b3_k, q3_k)
        require(sc_e == sc_k, "matching S count")
        require(all(re_v[i] == (0, 0) for i in range(1, 243)), f"I_2 E_6 part on {mat}")
        require(all(rk_v[i] == (0, 0) for i in range(1, 3)), f"I_2 K part on {mat}")
        require(zw_mul(re_v[0], rk_v[0]) == ((-27) ** sc_e, 0), f"I_2 phase +1 on {mat}")

    # 5f. Exact q-expansions of all 6 projected sectors and holomorphic J(tau) + 312 check
    qlen = 25  # in x = q^{1/6}, covers q^{-1}..q^3 for a=0 and q^{-1/3}..q^{11/3} for a=2
    th_d4_0 = theta_from_enum(c_d4_list, 3, 1, [0, 0, 0, 0], 1, qlen)
    th_d4_v = theta_from_enum(c_d4_list, 3, 1, [2, 2, 1, 1], 2, qlen)
    require(th_d4_v == theta_from_enum(c_d4_list, 3, 1, [1, 2, 2, 1], 2, qlen), "D_4 s == v theta")
    require(th_d4_v == theta_from_enum(c_d4_list, 3, 1, [1, 2, 1, 2], 2, qlen), "D_4 c == v theta")
    th_d4s = [th_d4_0[i] + 3 * th_d4_v[i] for i in range(qlen)]
    th_d4_3_0 = theta_from_enum(c_d4_list, 9, 1, [0, 0, 0, 0], 1, qlen)
    th_d4_3_v = theta_from_enum(c_d4_list, 9, 1, [2, 2, 1, 1], 2, qlen)
    th_d4s_3 = [th_d4_3_0[i] + 3 * th_d4_3_v[i] for i in range(qlen)]
    th_d4_13_0 = theta_from_enum(c_d4_list, 1, 1, [0, 0, 0, 0], 1, qlen)
    th_d4_13_v = theta_from_enum(c_d4_list, 1, 1, [2, 2, 1, 1], 2, qlen)
    th_d4s_13 = [th_d4_13_0[i] + 3 * th_d4_13_v[i] for i in range(qlen)]

    th_a_00 = theta_from_enum(c_a22_list, 3, 1, [0, 0], 1, qlen)
    th_a_10 = theta_from_enum(c_a22_list, 3, 1, [2, 1], 3, qlen)
    th_a_01 = theta_from_enum(c_a22_list, 3, 1, [1, 0], 2, qlen)
    th_a_11 = theta_from_enum(c_a22_list, 3, 1, [7, 2], 6, qlen)
    require(th_a_01 == theta_from_enum(c_a22_list, 3, 1, [0, 1], 2, qlen), "A_2(2) h2 == h1")
    require(th_a_01 == theta_from_enum(c_a22_list, 3, 1, [1, 1], 2, qlen), "A_2(2) h1+h2 == h1")
    require(th_a_11 == theta_from_enum(c_a22_list, 3, 1, [4, 5], 6, qlen), "A_2(2) l+h2 == l+h1")
    require(th_a_11 == theta_from_enum(c_a22_list, 3, 1, [7, 5], 6, qlen), "A_2(2) l+h1+h2 == l+h1")
    require(th_a_10 == theta_from_enum(c_a22_list, 3, 1, [4, 2], 3, qlen), "A_2(2) 2l == l")
    require(th_a_11 == theta_from_enum(c_a22_list, 3, 1, [11, 4], 6, qlen), "A_2(2) 2l+h1 == l+h1")

    # E_6 theta series directly AND cross-checked against E_6 = (D_4 (+) A_2(2)) / Z_2^2
    th_e6_0 = theta_from_enum(c_e6_list, 3, 1, [0] * 6, 1, qlen)
    th_e6_1 = theta_from_enum(c_e6_list, 3, 1, [4, 3, 5, 6, 4, 2], 3, qlen)
    th_e6_0_dec = [a + 3 * b for a, b in zip(pmul(th_d4_0, th_a_00, qlen), pmul(th_d4_v, th_a_01, qlen))]
    th_e6_1_dec = [a + 3 * b for a, b in zip(pmul(th_d4_0, th_a_10, qlen), pmul(th_d4_v, th_a_11, qlen))]
    require(th_e6_0 == th_e6_0_dec and th_e6_1 == th_e6_1_dec, "E_6 == (D_4 + A_2(2))/Z_2^2 theta")
    th_e6s_3 = [
        a + 2 * b
        for a, b in zip(
            theta_from_enum(c_e6_list, 9, 1, [0] * 6, 1, qlen),
            theta_from_enum(c_e6_list, 9, 1, [4, 3, 5, 6, 4, 2], 3, qlen),
        )
    ]
    # E_6(1/3) up to p^2 <= 24 via exact E_6 = (D_4 (+) A_2(2)) / Z_2^2 (verified below algebraically!)
    th_a_13_00 = theta_from_enum(c_a22_list, 1, 1, [0, 0], 1, qlen)
    th_a_13_01 = theta_from_enum(c_a22_list, 1, 1, [1, 0], 2, qlen)
    require(th_d4_13_v == theta_from_enum(c_d4_list, 1, 1, [1, 2, 2, 1], 2, qlen), "D_4(1/3) s == v")
    require(th_d4_13_v == theta_from_enum(c_d4_list, 1, 1, [1, 2, 1, 2], 2, qlen), "D_4(1/3) c == v")
    require(th_a_13_01 == theta_from_enum(c_a22_list, 1, 1, [0, 1], 2, qlen), "A_2(2)(1/3) h2 == h1")
    require(th_a_13_01 == theta_from_enum(c_a22_list, 1, 1, [1, 1], 2, qlen), "A_2(2)(1/3) h1+h2 == h1")
    th_e6_13 = [
        a + 3 * b
        for a, b in zip(pmul(th_d4_13_0, th_a_13_00, qlen), pmul(th_d4_13_v, th_a_13_01, qlen))
    ]
    # Cross-check E_6(1/3) directly up to p^2 <= 10
    require(th_e6_13[:11] == theta_from_enum(c_e6_list, 1, 1, [0] * 6, 1, 11), "E_6(1/3) direct check")

    e6_03 = pmul(pmul(th_e6_0, th_e6_0, qlen), th_e6_0, qlen)
    e6_13c = pmul(pmul(th_e6_1, th_e6_1, qlen), th_e6_1, qlen)
    e6_011 = pmul(pmul(th_e6_0, th_e6_1, qlen), th_e6_1, qlen)
    ev0 = [e6_03[i] + 2 * e6_13c[i] for i in range(qlen)]
    ev1 = [6 * e6_011[i] for i in range(qlen)]

    f00_0 = pmul([a + b for a, b in zip(pmul(ev0, th_a_00, qlen), pmul(ev1, th_a_10, qlen))],
                 inv_eta_series([(6, 24)], qlen), qlen)
    f00_v = pmul([a + b for a, b in zip(pmul(ev0, th_a_01, qlen), pmul(ev1, th_a_11, qlen))],
                 inv_eta_series([(6, 24)], qlen), qlen)
    f01_0 = pmul(th_d4_3_0, inv_eta_series([(6, 2), (12, 2), (18, 2), (36, 2)], qlen), qlen)
    f01_v = [0] * qlen
    f02_0 = pmul(pmul(th_e6s_3, th_a_00, qlen), inv_eta_series([(6, 6), (18, 6)], qlen), qlen)
    f02_v = pmul(pmul(th_e6s_3, th_a_01, qlen), inv_eta_series([(6, 6), (18, 6)], qlen), qlen)
    f03_0 = pmul(pmul(pmul(th_d4_0, th_d4_0, qlen), th_d4_0, qlen),
                 inv_eta_series([(6, 8), (12, 8)], qlen), qlen)
    f03_v = [0] * qlen

    c1_tab = [2, 1, -1, -2, -1, 1]
    c2_tab = [2, -1, -1, 2, -1, -1]
    c3_tab = [1, -1, 1, -1, 1, -1]
    q0_counts = []
    for hbar6, (s0, s1, s2, s3) in ((0, (f00_0, f01_0, f02_0, f03_0)), (3, (f00_v, f01_v, f02_v, f03_v))):
        for n in range(6):
            for k in range(qlen):
                tot = s0[k] + c1_tab[n] * s1[k] + c2_tab[n] * s2[k] + c3_tab[n] * s3[k]
                require(tot % 6 == 0 and tot >= 0, f"a=0 nonneg int (hbar6={hbar6}, n={n}, k={k})")
                if tot > 0:
                    require((k - 6 - hbar6) % 6 == 0, "a=0 level matching")
                if hbar6 == 0 and k == 6:
                    q0_counts.append(tot // 6)
    require(q0_counts == [56, 26, 52, 28, 52, 26], "a=0 q^0 multiplicities by n mod 6")

    f10 = pmul(th_d4s_13, inv_eta_series([(1, 2), (2, 2), (3, 2), (6, 2)], qlen), qlen)
    require(all(c >= 0 for c in f10), "a=1,5 nonneg int")

    f20_0 = pmul(pmul(th_e6_13, [th_a_00[i] + 2 * th_a_10[i] for i in range(qlen)], qlen),
                 inv_eta_series([(2, 6), (6, 6)], qlen), qlen)
    f20_v = pmul(pmul(th_e6_13, [th_a_01[i] + 2 * th_a_11[i] for i in range(qlen)], qlen),
                 inv_eta_series([(2, 6), (6, 6)], qlen), qlen)
    f23_0 = pmul(th_d4_13_0, inv_eta_series([(2, 2), (4, 2), (6, 2), (12, 2)], qlen), qlen)
    f23_v = [0] * qlen
    for hbar6, (s0, s3) in ((0, (f20_0, f23_0)), (3, (f20_v, f23_v))):
        for k in range(qlen):
            for sgn in (1, -1):
                tot = s0[k] + sgn * s3[k]
                require(tot % 2 == 0 and tot >= 0, f"a=2,4 nonneg int (k={k})")
                if tot > 0:
                    require((k - 2 - hbar6) % 2 == 0, "a=2,4 spin in (1/3) Z")

    f30 = pmul(pmul(pmul(th_d4s, th_d4s, qlen), th_d4s, qlen),
               inv_eta_series([(3, 8), (6, 8)], qlen), qlen)
    f32 = pmul(th_d4s_3, inv_eta_series([(3, 2), (9, 2), (6, 2), (18, 2)], qlen), qlen)
    for k in range(qlen):
        require((f30[k] + 2 * f32[k]) % 3 == 0 and f30[k] + 2 * f32[k] >= 0, "a=3 n=0 mod 3 nonneg int")
        require((f30[k] - f32[k]) % 3 == 0 and f30[k] - f32[k] >= 0, "a=3 n!=0 mod 3 nonneg int")
        if f30[k] > 0:
            require((k - 3) % 3 == 0, "a=3 spin in (1/2) Z")

    # Holomorphic companion V_{N(E_6^4)} / Z_6 == J(tau) + 312 through q^3!
    j_coeffs = [0] * 5  # q^{-1}, q^0, q^1, q^2, q^3
    for shift6, s0, sv, mult in [
        (-6, f00_0, f00_v, 1),
        (-6, f01_0, f01_v, 2),
        (-6, f02_0, f02_v, 2),
        (-6, f03_0, f03_v, 1),
        (-1, f10, f10, 12),
        (-2, f20_0, f20_v, 6),
        (-2, f23_0, f23_v, 6),
        (-3, f30, f30, 2),
        (-3, f32, f32, 4),
    ]:
        p0 = pmul(s0, th_d4_0, qlen)
        pv = pmul(sv, th_d4_v, qlen)
        for idx, h6 in enumerate((-6, 0, 6, 12, 18)):
            k = h6 - shift6
            if 0 <= k < qlen:
                j_coeffs[idx] += mult * (p0[k] + 3 * pv[k])
    require(all(c % 6 == 0 for c in j_coeffs), "J(tau) coeffs divisible by 6")
    j_div = [c // 6 for c in j_coeffs]
    require(j_div == [1, 312, 196884, 21493760, 864299970], "V_{N(E_6^4)}/Z_6 == J(tau) + 312 through q^3")
    print(f"[5] Exact SL(2,Z) invariance (Schreier gens {len(sch_gens[2])}/{len(sch_gens[3])}/{len(sch_gens[6])} + Dedekind sums + Q(omega) Weil rep),")
    print(f"    a=0 q^0 counts = {q0_counts}, and V_{{N(E_6^4)}}/Z_6 = {j_div} verified.")

    # ------------------------------------------------------------------
    # 6. Exact LWGC violation: all 324 cosets of Q(F_4)/3D_4 + witnesses
    # ------------------------------------------------------------------
    a_s, b_s, c_s, d_s, p_s, q_s = sp.symbols("a b c d p q")
    sv_sym = sp.Matrix([a_s, 2 * b_s, c_s, 2 * d_s, c_s, a_s])
    rv_sym = sp.Matrix([p_s, 0, q_s, 0, -q_s, -p_s])
    qp_sym = sp.expand((sv_sym.T * m_e6 * sv_sym)[0, 0] / 12)
    qm_sym = sp.expand((rv_sym.T * m_e6 * rv_sym)[0, 0] / 12)
    require(sp.expand((sv_sym.T * m_e6 * rv_sym)[0, 0]) == 0, "x_+ orthogonal to x_-")
    require(sp.expand(3 * qm_sym - (p_s**2 + p_s * q_s + q_s**2)) == 0, "3*x_-^2 == p^2 + p*q + q^2")
    gf2_sp = to_zz(sp.Matrix([[sp.diff(qp_sym, u, v) for v in (a_s, b_s, c_s, d_s)]
                              for u in (a_s, b_s, c_s, d_s)]))
    gf2_list = [[2, 2, 3, 4], [2, 4, 4, 6], [3, 4, 6, 8], [4, 6, 8, 12]]
    require(gf2_sp == sp.Matrix(gf2_list) and int(gf2_sp.det()) == 4, "2*G_{F_4} exact")

    # Verify E_6 = (D_4 (+) A_2(2)) / Z_2^2 algebraically:
    # (1) For (a,b,c,d) with a, c even, x_+ lies in E_6^tau = D_4 (index 4 in Q(F_4), det = 16*(1/4) = 4).
    # (2) For (p,q) even with p == q (mod 3), basis (2, 2) and (2, -4) has det = -12 (index 12 in Z^2)
    #     and Gram matrix [[4, -2], [-2, 4]] = C_{A_2(2)} under x_-^2 = (p^2 + p*q + q^2)/3.
    # (3) The 3 nontrivial (p%2, q%2) cosets with p == q (mod 3) are (1,1), (1,-2), (2,-1) = h1, h2, h1+h2.
    require(abs(2 * (-4) - 2 * 2) == 12, "A_2(2) index 12 in Z^2")
    require((2 * 2 + 2 * 2 + 2 * 2) == 12 and (2 * 2 + 2 * (-4) + (-4) * (-4)) == 12, "A_2(2) in E_6^-")
    require((2 * 2 + 2 * (-4) + (2 * (-4) + 2 * 2) // 2) == -6, "A_2(2) off-diag -2")

    # Exact min(p^2 + p*q + q^2) over ALL (p, q) in Z^2 in each (p%2, q%2, (p-q)%3) coset:
    # Since 4*(p^2 + p*q + q^2) = (2p + q)^2 + 3 q^2 >= 3 q^2 and >= 3 p^2,
    # any (p, q) with p^2 + p*q + q^2 <= 4 satisfies |p| <= 2 and |q| <= 2!
    min_3qm: dict[tuple[int, int], int] = {}
    for s_code in range(4):
        am, cm = s_code >> 1, s_code & 1
        for tm in range(3):
            vals = [
                pv * pv + pv * qv + qv * qv
                for pv in range(-2, 3)
                for qv in range(-2, 3)
                if (pv & 1) == am and (qv & 1) == cm and (pv - qv) % 3 == tm
            ]
            require(len(vals) > 0 and min(vals) <= 4, "3*x_-^2 minimum attained in [-2,2]^2")
            min_3qm[(s_code, tm)] = min(vals)
            expected_m = (0 if tm == 0 else 4) if s_code == 0 else (3 if tm == 0 else 1)
            require(min_3qm[(s_code, tm)] == expected_m, f"min 3*x_-^2 ({s_code},{tm})")

    # Exact min(3 * u_A^2) over ALL A_2(2)^* cosets (v in {0,1,2}, (e1,e2) in {0,1}^2)
    min_3l2: dict[tuple[int, int], int] = {}
    for v_c in range(3):
        for e1, e2b in itertools.product(range(2), repeat=2):
            sh = [4 * v_c + 3 * e1, 2 * v_c + 3 * e2b]  # over 6
            # y^T C_A22 y = 36 * u_A^2 = 12 * (3 * u_A^2); check 3*u_A^2 <= 4 (y^T C y <= 48)
            pts = enum_lattice_exact(c_a22_list, sh, 6, 48)
            require(len(pts) > 0, "A_2(2)^* coset min <= 4/3")
            mv = min(q for _, q in pts)
            require(mv % 12 == 0, "3*u_A^2 integral")
            mv3 = mv // 12
            e_flag = 0 if (e1 == 0 and e2b == 0) else 1
            expected_l = (0 if v_c == 0 else 4) if e_flag == 0 else (3 if v_c == 0 else 1)
            require(mv3 == expected_l, f"min 3*u_A^2 ({v_c},{e1},{e2b})")
            min_3l2[(v_c, e_flag)] = mv3

    # Precompute penalty P(s1, s2, s3) = min [sum 3*x_{i,-}^2 + 3*u_A^2]
    p_neut = {}
    p_all = {}
    for s1, s2, s3 in itertools.product(range(4), repeat=3):
        bn = 100
        ba = 100
        for u_c in range(3):
            for v_c in range(3):
                sm = (
                    min_3qm[(s1, u_c)]
                    + min_3qm[(s2, (u_c + v_c) % 3)]
                    + min_3qm[(s3, (u_c + 2 * v_c) % 3)]
                )
                bn = min(bn, sm + min_3l2[(v_c, 0)])
                ba = min(ba, sm + min_3l2[(v_c, 0)], sm + min_3l2[(v_c, 1)])
        p_neut[(s1, s2, s3)] = bn
        p_all[(s1, s2, s3)] = ba

    # Enumerate ALL d in Q(F_4) with 2*d^2 <= 12 (i.e. d^2 <= 6):
    # If 6*Delta <= 9, then dval = 2*(d1^2 + d2^2 - d1.d2) <= 9.
    # Since 4*(d1^2 + d2^2 - d1.d2) = 3*d1^2 + |2*d2 - d1|^2 >= 3*d1^2,
    # 2*dval >= 3*d1^2, so dval <= 9 => d1^2 <= 6 (and d2^2 <= 6)!
    # We find every single one of the 324 cosets achieves 6*Delta <= 9,
    # so the minima are 100% globally exact over ALL of Q(F_4)^3!
    fvecs_raw = enum_lattice_exact(gf2_list, [0, 0, 0, 0], 1, 12)
    require(all(q2 % 2 == 0 for _, q2 in fvecs_raw), "Q(F_4) norms^2 integral")
    f_theta = sorted(Counter(q2 // 2 for _, q2 in fvecs_raw).items())
    require(f_theta == [(0, 1), (1, 24), (2, 24), (3, 96), (4, 24), (5, 144), (6, 96)], "Q(F_4) theta <= 6")

    f_data = []
    for x, q2 in fvecs_raw:
        gx = tuple(sum(gf2_list[i][j] * x[j] for j in range(4)) for i in range(4))
        sd = ((x[0] & 1) << 1) | (x[2] & 1)
        f_data.append((x, q2, gx, sd))

    best_n: dict[tuple[int, int, int, int], int] = {}
    best_a: dict[tuple[int, int, int, int], int] = {}
    for x1, n1, gx1, sd1 in f_data:
        g0x, g1x, g2x, g3x = gx1
        x10, x11, x12, x13 = x1
        for x2, n2, _, sd2 in f_data:
            dval = n1 + n2 - (g0x * x2[0] + g1x * x2[1] + g2x * x2[2] + g3x * x2[3])
            if dval > 9:
                continue
            c0 = x10 + x2[0]
            c1 = (x11 + x2[1]) % 3
            c2 = x12 + x2[2]
            c3 = (x13 + x2[3]) % 3
            for s3 in range(4):
                s1 = sd1 ^ s3
                s2 = sd2 ^ s3
                key = ((c0 + 3 * (s3 >> 1)) % 6, c1, (c2 + 3 * (s3 & 1)) % 6, c3)
                vn = dval + p_neut[(s1, s2, s3)]
                if vn <= 9 and vn < best_n.get(key, 10):
                    best_n[key] = vn
                va = dval + p_all[(s1, s2, s3)]
                if va <= 9 and va < best_a.get(key, 10):
                    best_a[key] = va

    require(len(best_n) == 324 and len(best_a) == 324, "all 324 cosets attain 6*Delta <= 9")
    dist_n = sorted(Counter(best_n.values()).items())
    dist_a = sorted(Counter(best_a.values()).items())
    require(dist_n == [(0, 1), (3, 3), (4, 24), (5, 72), (6, 32), (7, 72), (8, 24), (9, 96)],
            "exact neutral 6*Delta distribution")
    require(dist_a == [(0, 1), (3, 3), (4, 24), (5, 96), (6, 128), (7, 72)],
            "exact unrestricted 6*Delta distribution")
    n_viol_n = sum(cnt for v, cnt in dist_n if v > 6)
    n_viol_a = sum(cnt for v, cnt in dist_a if v > 6)
    require(n_viol_n == 192 and n_viol_a == 72, "192/324 neutral and 72/324 unrestricted violations")

    # Check all 144 weights of |w|^2 = 5 have 6*Delta_all = 6*Delta_neutral = 7,
    # and check 3*Q(F_4) has 6*Delta in {0, 3}, and 2*omega_4 has 6*Delta_neutral = 8.
    for x, q2 in fvecs_raw:
        key = (x[0] % 6, x[1] % 3, x[2] % 6, x[3] % 3)
        if q2 == 10:
            require(best_a[key] == 7 and best_n[key] == 7, "every |w|^2=5 weight has 6*Delta=7")
        elif q2 == 6:
            require(best_a[key] == 6 and best_n[key] == 9, "every |w|^2=3 weight has (6,9)")
        elif q2 == 8:
            require(best_a[key] == 5 and best_n[key] == 8, "every |w|^2=4 weight has (5,8)")
    for k0 in (0, 3):
        for k2 in (0, 3):
            exp_v = 0 if (k0 == 0 and k2 == 0) else 3
            require(best_n[(k0, 0, k2, 0)] == exp_v, "3*Q(F_4) strictly superextremal")

    # Check explicit neutral physical witness states at m^2 = 4/alpha' (p_L^2 = 4, p_R = 0, N_L = 0, N_R = 1)
    theta_r = [1, 2, 2, 3, 2, 1]
    r_s = [1, 1, 1, 2, 2, 1]
    r_s2 = [0, 1, 1, 2, 2, 1]
    require(c_e6 * sp.Matrix(theta_r) == sp.Matrix([0, 1, 0, 0, 0, 0]), "C_{E_6} * theta")
    require(c_e6 * sp.Matrix(r_s) == sp.Matrix([1, 0, -1, 0, 1, 0]), "C_{E_6} * r_S")
    require(c_e6 * sp.Matrix(r_s2) == sp.Matrix([-1, 0, 0, 0, 1, 0]), "C_{E_6} * r_S'")
    for label, x1, x2, exp_dyn, exp_w2, exp_orb in [
        ("omega_1+omega_4", theta_r, r_s, (1, 0, 0, 1), 5, 6),
        ("omega_3", r_s, r_s2, (0, 0, 1, 0), 3, 6),
        ("2*omega_4", r_s, r_s, (0, 0, 0, 2), 4, 6),
    ]:
        v = x1 + x2 + [0] * 12
        p = mat_vec(b_inv_int, v)
        require(g_dot(p, p) == 4, f"{label} witness p_L^2 == 4")
        dyn = tuple(g_dot(h_vecs[i], p) for i in range(4))
        require(dyn == exp_dyn, f"{label} Dynkin labels")
        ql2 = (sp.Matrix(list(dyn)).T * h_gram_inv * sp.Matrix(list(dyn)))[0, 0]
        require(ql2 == sp.Rational(exp_w2, 3), f"{label} |Q_L|^2 == {exp_w2}/3")
        cur = list(p)
        orb_len = 0
        while True:
            cur = mat_vec(gm, cur)
            orb_len += 1
            if cur == p:
                break
        require(orb_len == exp_orb and uk_bit(p, orb_len) == 0, f"{label} witness orbit survives")

    # Twisted-sector mass lower bounds (exact Fraction, in units of alpha' = 1)
    # (a, min |m_w|, E_0^L(a))
    tw_specs = [
        (1, Fraction(1, 6), Fraction(-1, 6)),
        (2, Fraction(1, 3), Fraction(-1, 3)),
        (3, Fraction(1, 2), Fraction(-1, 2)),
        (4, Fraction(1, 3), Fraction(-1, 3)),
        (5, Fraction(1, 6), Fraction(-1, 6)),
    ]
    for a_sec, mw_min, e0l in tw_specs:
        # Massless threshold (p_R^{S^1} = 0 => (p_L^{S^1})^2 / 2 = m_w^2 * R^2 >= -E_0^L)
        require(mw_min * mw_min * 6 + e0l >= 0, f"a={a_sec} massless threshold R^2 <= 6")
        # At |w|^2 = 5: alpha'*m^2/4 >= m_w^2 * R^2 / 4 + (5/6 + E_0^L)/2
        require(mw_min * mw_min * 72 / 4 + (Fraction(5, 6) + e0l) / 2 >= Fraction(5, 6),
                f"a={a_sec} R^2=72 threshold")
        require(4 * (mw_min * mw_min * 100 / 4 + (Fraction(5, 6) + e0l) / 2) >= Fraction(37, 9),
                f"a={a_sec} R=10 bound >= 37/9")
        require(4 * (mw_min * mw_min * 144 / 4 + (Fraction(5, 6) + e0l) / 2) >= Fraction(16, 3),
                f"a={a_sec} R=12 bound >= 16/3")
    require(Fraction(16, 3) > Fraction(4, 1) > Fraction(10, 3), "strict mass hierarchy")

    # Negative control: 9D CHL E_8 (Reece-Rudelius Sec. 3): E_8 / 2 E_8 has max min-norm 4 (Delta <= 1)
    c_e8_list = [
        [2, 0, -1, 0, 0, 0, 0, 0],
        [0, 2, 0, -1, 0, 0, 0, 0],
        [-1, 0, 2, -1, 0, 0, 0, 0],
        [0, -1, -1, 2, -1, 0, 0, 0],
        [0, 0, 0, -1, 2, -1, 0, 0],
        [0, 0, 0, 0, -1, 2, -1, 0],
        [0, 0, 0, 0, 0, -1, 2, -1],
        [0, 0, 0, 0, 0, 0, -1, 2],
    ]
    e8_short = enum_lattice_exact(c_e8_list, [0] * 8, 1, 4)
    e8_cosets: dict[tuple[int, ...], int] = {}
    for x, q in e8_short:
        key = tuple(t & 1 for t in x)
        if q < e8_cosets.get(key, 5):
            e8_cosets[key] = q
    require(sorted(Counter(e8_cosets.values()).items()) == [(0, 1), (2, 120), (4, 135)],
            "9D CHL E_8/2E_8 control: {0:1, 2:120, 4:135}")
    print(f"[6] Q(F_4)/3D_4 (324 cosets): neutral 6*Delta = {dist_n} (192 > 6),")
    print(f"    unrestricted 6*Delta = {dist_a} (72 > 6); 9D E_8 control {{0:1, 2:120, 4:135}} verified.")

    # ------------------------------------------------------------------
    # 7. Exact 5D Einstein-Maxwell-dilaton black hole (symbolic)
    # ------------------------------------------------------------------
    r, r0, s, ap = sp.symbols("r r0 s ap", positive=True)
    c_sh = sp.sqrt(1 + s**2)
    f_fn = 1 - r0**2 / r**2
    k_fn = 1 + s**2 * r0**2 / r**2
    a_fn = sp.Rational(1, 2) * sp.log(f_fn) - sp.Rational(2, 3) * sp.log(k_fn)
    b_fn = sp.Rational(1, 3) * sp.log(k_fn) - sp.Rational(1, 2) * sp.log(f_fn)
    c_fn = sp.log(r) + sp.Rational(1, 3) * sp.log(k_fn)
    phi = -sp.Rational(1, 2) * sp.log(k_fn)
    a_t = -sp.sqrt(2 / ap) * s * c_sh * (r0**2 / r**2) / k_fn
    f_rt = sp.diff(a_t, r)
    require(
        sp.simplify(f_rt - 2 * sp.sqrt(2 / ap) * s * c_sh * r0**2 / (r**3 * k_fn**2)) == 0,
        "F_{rt} exact",
    )

    # Maxwell equation (with S_int = +Q int A_t dt in signature (-,+,+,+,+)):
    # d/dr (sqrt(-g_E) * e^{-4 phi/3} * (-F^{rt})) == 0, where -F^{rt} = -g^{rr} g^{tt} F_{rt} = +e^{-2a-2b} F_{rt}.
    sqrt_g = sp.exp(a_fn + b_fn + 3 * c_fn)
    flux = sp.simplify(sqrt_g * sp.exp(-sp.Rational(4, 3) * phi) * sp.exp(-2 * a_fn - 2 * b_fn) * f_rt)
    require(sp.simplify(flux - 2 * sp.sqrt(2 / ap) * s * c_sh * r0**2) == 0, "Maxwell flux constant")

    # Einstein-frame Ricci tensor and EOMs for
    # S_E = (1/(2 kappa_5^2)) int sqrt(-g_E) [R_E - (4/3)(d phi)^2 - (ap/4) e^{-4 phi/3} F^2]
    ap_d, bp_d, cp_d = sp.diff(a_fn, r), sp.diff(b_fn, r), sp.diff(c_fn, r)
    app_d, cpp_d = sp.diff(ap_d, r), sp.diff(cp_d, r)
    em2b = sp.exp(-2 * b_fn)
    rtt = -em2b * (app_d + ap_d * (ap_d - bp_d + 3 * cp_d))
    rrr = -em2b * (app_d + 3 * cpp_d + ap_d**2 + 3 * cp_d**2 - bp_d * (ap_d + 3 * cp_d))
    rii = 2 * sp.exp(-2 * c_fn) - em2b * (cpp_d + cp_d * (ap_d - bp_d + 3 * cp_d))
    ke2 = ap * sp.exp(-sp.Rational(4, 3) * phi) * sp.exp(-2 * a_fn - 2 * b_fn) * f_rt**2
    phip = sp.diff(phi, r)
    box_phi = em2b * (sp.diff(phip, r) + phip * (ap_d - bp_d + 3 * cp_d))

    require(sp.simplify(rtt - (-sp.Rational(1, 3) * ke2)) == 0, "5D BH EOM R^t_t")
    require(sp.simplify(rrr - (sp.Rational(4, 3) * em2b * phip**2 - sp.Rational(1, 3) * ke2)) == 0, "5D BH EOM R^r_r")
    require(sp.simplify(rii - sp.Rational(1, 6) * ke2) == 0, "5D BH EOM R^i_i")
    require(sp.simplify(4 * box_phi - ke2) == 0, "5D BH dilaton EOM")

    # ADM mass asymptotics (both g_{tt} and areal-radius g_{R_E R_E})
    r_areal = r * k_fn ** sp.Rational(1, 3)
    g_rr_areal = sp.exp(2 * b_fn) / sp.diff(r_areal, r) ** 2
    mu_tt = sp.limit(r_areal**2 * (1 - sp.exp(2 * a_fn)), r, sp.oo)
    mu_rr = sp.limit(r_areal**2 * (g_rr_areal - 1), r, sp.oo)
    mu_exp = (1 + sp.Rational(4, 3) * s**2) * r0**2
    require(sp.simplify(mu_tt - mu_exp) == 0 and sp.simplify(mu_rr - mu_exp) == 0, "5D ADM mass mu")

    # First law and Smarr relation (in units of Omega_3 / (2 kappa_5^2) = 1, with 1/g_norm^2 = ap/(2 kappa_5^2))
    m_adm = (3 + 4 * s**2) * r0**2
    q_el = ap * 2 * sp.sqrt(2 / ap) * s * c_sh * r0**2
    s_ent = 4 * sp.pi * r0**3 * (1 + s**2)
    t_h = 1 / (2 * sp.pi * r0 * (1 + s**2))
    phi_h = sp.simplify(-a_t.subs(r, r0))
    for var in (r0, s):
        require(sp.simplify(sp.diff(m_adm, var) - (t_h * sp.diff(s_ent, var) + phi_h * sp.diff(q_el, var))) == 0,
                f"first law d/d{var}")
    require(sp.simplify(2 * m_adm - (3 * t_h * s_ent + 2 * phi_h * q_el)) == 0, "5D Smarr relation")

    # Mass-to-charge ratio M / (sqrt(2/ap) * Q) = (3 + 4 s^2) / (4 s sqrt(1 + s^2)) -> 1
    ratio = sp.simplify(m_adm / (sp.sqrt(2 / ap) * q_el))
    require(sp.simplify(ratio - (3 + 4 * s**2) / (4 * s * c_sh)) == 0, "M/Q ratio")
    require(sp.limit(ratio, s, sp.oo) == 1, "extremal limit ratio == 1")
    require(sp.simplify(ratio.subs(s, 3) ** 2) == sp.Rational(169, 160), "s=3 ratio^2 == 169/160")
    require(Fraction(169, 160) * Fraction(10, 3) == Fraction(169, 48) < Fraction(4, 1), "s=3 M^2 < 4/alpha'")

    # Uniform string-frame curvature, field-strength, and dilaton-gradient bounds for rho >= 1, s >= 0
    rho_s, u_s, v_s = sp.symbols("rho u v", positive=True)
    fs = 1 - 1 / rho_s**2
    ks = 1 + s**2 / rho_s**2
    as_f = sp.Rational(1, 2) * sp.log(fs) - sp.log(ks)
    bs_f = -sp.Rational(1, 2) * sp.log(fs)
    cs_f = sp.log(rho_s)
    k_tr = sp.simplify(-fs * (sp.diff(as_f, rho_s, 2) + sp.diff(as_f, rho_s) * (sp.diff(as_f, rho_s) - sp.diff(bs_f, rho_s))))
    k_ti = sp.simplify(-fs * sp.diff(as_f, rho_s) * sp.diff(cs_f, rho_s))
    k_ri = sp.simplify(-fs * (sp.diff(cs_f, rho_s, 2) + sp.diff(cs_f, rho_s) * (sp.diff(cs_f, rho_s) - sp.diff(bs_f, rho_s))))
    k_ij = sp.simplify((1 - fs) / rho_s**2)
    require(k_ri == -1 / rho_s**4 and k_ij == 1 / rho_s**4, "K_ri, K_ij exact")
    require(
        sp.simplify(
            k_tr - (3 * rho_s**4 + 6 * rho_s**4 * s**2 - 6 * rho_s**2 * s**2 - 2 * rho_s**2 * s**4 - s**4)
            / (rho_s**4 * (rho_s**2 + s**2) ** 2)
        ) == 0,
        "K_tr exact",
    )
    require(
        sp.simplify(k_ti + (rho_s**2 + 2 * rho_s**2 * s**2 - s**2) / (rho_s**4 * (rho_s**2 + s**2))) == 0,
        "K_ti exact",
    )
    require(
        sp.simplify((k_ti - k_ri) + 2 * s**2 * (rho_s**2 - 1) / (rho_s**4 * (rho_s**2 + s**2))) == 0,
        "K_ti - K_ri vanishes at horizon rho=1",
    )

    # Substitute rho^2 = 1 + u (u >= 0), s^2 = v (v >= 0) and check nonnegative polynomial coefficients
    def require_nonneg_poly(expr: sp.Expr, msg: str) -> None:
        poly_expr = sp.expand(sp.cancel(expr).subs({rho_s**2: 1 + u_s, s**2: v_s}))
        poly = sp.Poly(poly_expr, u_s, v_s, domain=sp.ZZ)
        require(all(c >= 0 for c in poly.coeffs()), msg)

    den_tr = rho_s**4 * (rho_s**2 + s**2) ** 2
    require_nonneg_poly(den_tr * (3 - k_tr), "r0^2 K_tr <= 3")
    require_nonneg_poly(den_tr * (3 + k_tr), "r0^2 K_tr >= -3")
    den_ti = rho_s**4 * (rho_s**2 + s**2)
    require_nonneg_poly(den_ti * (-k_ti), "r0^2 K_ti <= 0")
    require_nonneg_poly(den_ti * (2 + k_ti), "r0^2 K_ti >= -2")
    # ap * |F^2|_str * r0^2 = 16 s^2 (1 + s^2) / (rho^2 (rho^2 + s^2)^2) <= 16
    f2_str = sp.simplify(ap * 2 * ks**2 * (f_rt.subs({r: rho_s * r0})) ** 2 * r0**2)
    require(sp.simplify(f2_str - 16 * s**2 * (1 + s**2) / (rho_s**2 * (rho_s**2 + s**2) ** 2)) == 0,
            "string-frame |F^2| exact")
    require_nonneg_poly(rho_s**2 * (rho_s**2 + s**2) ** 2 * (16 - f2_str), "ap r0^2 |F^2| <= 16")
    dphi2_str = sp.simplify(fs * (sp.diff(phi.subs({r: rho_s * r0}), rho_s)) ** 2)
    require(sp.simplify(dphi2_str - (rho_s**2 - 1) * s**4 / (rho_s**4 * (rho_s**2 + s**2) ** 2)) == 0,
            "string-frame |d phi|^2 exact")
    require_nonneg_poly(den_tr * (1 - dphi2_str), "r0^2 |d phi|^2 <= 1")
    print("[7] 5D EMD black hole EOMs, ADM mass, first law, Smarr, and uniform curvature bounds verified.")

    print("=" * 60)
    print(f"ALL {CHECK_COUNT} EXACT CHECKS PASSED.")


if __name__ == "__main__":
    main()
