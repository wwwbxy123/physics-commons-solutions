"""Exact rational verification script for PC-90723 (partial results).

Uses only the Python standard library (fractions.Fraction, math.isqrt,
math.factorial, math.comb, sys).
Contains no floating-point arithmetic, no complex literals, and no assert
statements; every check calls require() and prints NOT VERIFIED on failure.
"""

from fractions import Fraction
import math
import sys

ZERO = Fraction(0)
ONE = Fraction(1)
HALF = Fraction(1, 2)
SCALE = 10 ** 24


class CheckFailure(Exception):
    """Raised when a required mathematical check fails."""


def require(cond, msg):
    if not cond:
        raise CheckFailure(msg)


# ---------------------------------------------------------------------------
# Certified rational enclosures for sqrt and exp
# ---------------------------------------------------------------------------

def ceil_div(a, b):
    """Exact ceiling of a / b for integers a >= 0, b > 0."""
    require(b > 0 and a >= 0, "ceil_div domain")
    return (a + b - 1) // b


def round_up(q, scale=SCALE):
    """Smallest integer multiple of 1/scale that is >= q (for q >= 0)."""
    require(q >= 0, "round_up domain")
    k = ceil_div(q.numerator * scale, q.denominator)
    r = Fraction(k, scale)
    require(r >= q, "round_up soundness")
    return r


def sqrt_up(q, scale=SCALE):
    """Certified rational upper bound r >= sqrt(q) with denominator scale."""
    require(q >= 0, "sqrt_up domain")
    if q == 0:
        return ZERO
    num = ceil_div(q.numerator * scale * scale, q.denominator)
    s = math.isqrt(num)
    if s * s < num:
        s += 1
    r = Fraction(s, scale)
    require(r * r >= q, "sqrt_up soundness")
    return r


def sqrt_dn(q, scale=SCALE):
    """Certified rational lower bound 0 <= r <= sqrt(q) with denominator scale."""
    require(q >= 0, "sqrt_dn domain")
    if q == 0:
        return ZERO
    num = (q.numerator * scale * scale) // q.denominator
    s = math.isqrt(num)
    r = Fraction(s, scale)
    require(r * r <= q, "sqrt_dn soundness")
    return r


def exp_up(x, terms=35, scale=SCALE):
    """Certified rational upper bound on exp(x) for x >= 0.

    Uses exp(x) = sum_{j=0}^{n-1} x^j/j! + R_n with
    R_n <= (x^n / n!) * n / (n - x) whenever 0 <= x < n.
    """
    require(x >= 0, "exp_up requires x >= 0")
    if x == 0:
        return ONE
    # Reduce large x by squaring so x_red <= 1.
    halvings = 0
    xr = x
    while xr > ONE:
        xr = xr * HALF
        halvings += 1
    require(xr < terms, "exp_up terms too small")
    total = ONE
    term = ONE
    for j in range(1, terms):
        term = term * xr / j
        total += term
    term_n = term * xr / terms
    rem = term_n * Fraction(terms, 1) / (Fraction(terms, 1) - xr)
    val = round_up(total + rem, scale)
    for _ in range(halvings):
        val = round_up(val * val, scale)
    return val


def exp_dn(x, terms=35, scale=SCALE):
    """Certified rational lower bound on exp(x) for x >= 0 (truncated Taylor)."""
    require(x >= 0, "exp_dn requires x >= 0")
    total = ONE
    term = ONE
    for j in range(1, terms):
        term = term * x / j
        total += term
    k = (total.numerator * scale) // total.denominator
    r = Fraction(k, scale)
    require(r <= total and r >= ONE, "exp_dn soundness")
    return r


def fmt_dec_dn(q, digits=12):
    """Format a nonnegative Fraction rounded DOWN (floor) to `digits` places."""
    require(q >= 0, "fmt_dec_dn requires q >= 0")
    p = 10 ** digits
    n = (q.numerator * p) // q.denominator
    whole, frac = divmod(n, p)
    return f"{whole}.{frac:0{digits}d}"


def fmt_dec_up(q, digits=12):
    """Format a nonnegative Fraction rounded UP (ceiling) to `digits` places."""
    require(q >= 0, "fmt_dec_up requires q >= 0")
    p = 10 ** digits
    n = ceil_div(q.numerator * p, q.denominator)
    whole, frac = divmod(n, p)
    return f"{whole}.{frac:0{digits}d}"


# ---------------------------------------------------------------------------
# Exact Gaussian-rational Q[i] matrix arithmetic (no Python complex/float)
# ---------------------------------------------------------------------------

def c_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def c_sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def c_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def c_conj(a):
    return (a[0], -a[1])


def c_zero():
    return (ZERO, ZERO)


def c_one():
    return (ONE, ZERO)


def mat_zero(r, c):
    z = c_zero()
    return [[z for _ in range(c)] for _ in range(r)]


def mat_eye(n):
    m = mat_zero(n, n)
    for i in range(n):
        m[i][i] = c_one()
    return m


def mat_add(a, b):
    return [[c_add(a[i][j], b[i][j]) for j in range(len(a[0]))] for i in range(len(a))]


def mat_sub(a, b):
    return [[c_sub(a[i][j], b[i][j]) for j in range(len(a[0]))] for i in range(len(a))]


def mat_scale(s, a):
    return [[c_mul(s, a[i][j]) for j in range(len(a[0]))] for i in range(len(a))]


def mat_mul(a, b):
    r, k, c = len(a), len(a[0]), len(b[0])
    out = mat_zero(r, c)
    for i in range(r):
        ai = a[i]
        oi = out[i]
        for t in range(k):
            ait = ai[t]
            if ait[0] == 0 and ait[1] == 0:
                continue
            bt = b[t]
            for j in range(c):
                btj = bt[j]
                if btj[0] != 0 or btj[1] != 0:
                    oi[j] = c_add(oi[j], c_mul(ait, btj))
    return out


def mat_conj(a):
    return [[c_conj(a[i][j]) for j in range(len(a[0]))] for i in range(len(a))]


def mat_dag(a):
    r, c = len(a), len(a[0])
    return [[c_conj(a[i][j]) for i in range(r)] for j in range(c)]


def mat_kron(a, b):
    ra, ca = len(a), len(a[0])
    rb, cb = len(b), len(b[0])
    out = mat_zero(ra * rb, ca * cb)
    for i in range(ra):
        for j in range(ca):
            aij = a[i][j]
            if aij[0] == 0 and aij[1] == 0:
                continue
            for p in range(rb):
                for q in range(cb):
                    out[i * rb + p][j * cb + q] = c_mul(aij, b[p][q])
    return out


def mat_comm(a, b):
    return mat_sub(mat_mul(a, b), mat_mul(b, a))


def mat_eq(a, b):
    return a == b


def is_psd_real_sym(m):
    """Exact LDL^T (with symmetric pivoting) PSD check for a symmetric Fraction matrix."""
    n = len(m)
    a = [[m[i][j] for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            require(a[i][j] == a[j][i], "matrix not symmetric")
    for k in range(n):
        # Pick largest diagonal among k..n-1
        piv = k
        for i in range(k + 1, n):
            if a[i][i] > a[piv][piv]:
                piv = i
        if a[piv][piv] < 0:
            return False
        if a[piv][piv] == 0:
            # Remaining block must be identically zero to be PSD.
            for i in range(k, n):
                for j in range(i, n):
                    if a[i][j] != 0:
                        return False
            return True
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            for i in range(n):
                a[i][k], a[i][piv] = a[i][piv], a[i][k]
        dk = a[k][k]
        for i in range(k + 1, n):
            if a[i][k] == 0:
                continue
            fac = a[i][k] / dk
            for j in range(i, n):
                a[i][j] -= fac * a[k][j]
                a[j][i] = a[i][j]
    return True


# ---------------------------------------------------------------------------
# 1. Exact fixed polyomino counts A_1 .. A_10 on Z^2
# ---------------------------------------------------------------------------

def polyominoes_naive(max_m):
    """Enumerate all translation classes of connected subsets of Z^2 of size <= max_m.

    Every connected set of size m >= 2 has a spanning tree and hence a leaf
    whose removal leaves a connected set of size m - 1, so growing by one
    adjacent site and translating the lexicographically smallest (y, x) cell
    to (0, 0) produces every fixed polyomino of size m.
    """
    def canon(cells):
        my = min(y for _, y in cells)
        mx = min(x for x, y in cells if y == my)
        return frozenset((x - mx, y - my) for x, y in cells)

    level = {frozenset(((0, 0),))}
    counts = [0, 1]
    for _ in range(2, max_m + 1):
        nxt = set()
        for poly in level:
            for x, y in poly:
                for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    nb = (x + dx, y + dy)
                    if nb not in poly:
                        nxt.add(canon(poly | {nb}))
        level = nxt
        counts.append(len(level))
    return counts


def polyominoes_redelmeier(max_m):
    """Independent Redelmeier enumeration of fixed polyominoes up to size max_m."""
    counts = [0] * (max_m + 1)
    width = 2 * max_m + 3
    ox = max_m + 1

    def idx(x, y):
        return y * width + (x + ox)

    visited = bytearray(width * (max_m + 2))
    for x in range(-max_m - 1, 0):
        visited[idx(x, 0)] = 1
    nbrs = {}
    for y in range(max_m + 1):
        for x in range(-max_m, max_m + 1):
            if y == 0 and x < 0:
                continue
            ns = []
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                nx, ny = x + dx, y + dy
                if (ny > 0 or (ny == 0 and nx >= 0)) and abs(nx) + ny < max_m:
                    ns.append(idx(nx, ny))
            nbrs[idx(x, y)] = ns

    def rec(untried, size):
        local = list(untried)
        while local:
            cell = local.pop()
            nsize = size + 1
            counts[nsize] += 1
            if nsize < max_m:
                added = []
                for nb in nbrs[cell]:
                    if not visited[nb]:
                        visited[nb] = 1
                        added.append(nb)
                if added or local:
                    rec(local + added, nsize)
                for nb in added:
                    visited[nb] = 0

    origin = idx(0, 0)
    visited[origin] = 1
    rec([origin], 0)
    return counts


def check_polyominoes():
    max_m = 10
    expected = [0, 1, 2, 6, 19, 63, 216, 760, 2725, 9910, 36446]
    c_naive = polyominoes_naive(max_m)
    c_red = polyominoes_redelmeier(max_m)
    require(c_naive == c_red == expected, f"polyomino mismatch: {c_naive} vs {c_red}")
    # Verify 3-ary tree tail bound constants:
    x_star = Fraction(4, 27)
    s_star = Fraction(3, 2)
    require(ONE <= s_star, "tree base case")
    require(ONE + x_star * s_star ** 3 == s_star, "tree fixed point")
    require(s_star ** 4 == Fraction(81, 16), "s_star^4")
    require(Fraction(81, 16) / Fraction(27, 4) == Fraction(3, 4), "tail prefactor")
    for m in range(1, max_m + 1):
        a_m = m * c_naive[m]
        require(a_m <= Fraction(3, 4) * Fraction(27, 4) ** m, f"tree bound at m={m}")
    print(f"[1] Polyominoes A_1..A_10 (naive == Redelmeier): {c_naive[1:]}")
    return c_naive


# ---------------------------------------------------------------------------
# 2. Theorem 1 exact constant certification
# ---------------------------------------------------------------------------

def g_sq(d, k, delta):
    """Exact rational upper bound on ||G_d|_{F_{N,k}}||^2."""
    if d == 2:
        return Fraction(((k + 2) * (k + 2)) // 4, 4)
    if d == -2:
        return Fraction((k * k) // 4, 4)
    if d == 1:
        return Fraction(16, 27) * delta * (k * k * (k + 1))
    if d == -1:
        if k < 2:
            return ZERO
        return Fraction(16, 27) * delta * ((k - 1) * (k - 1) * k)
    raise CheckFailure(f"invalid shift d={d}")


def geom_poly(rho, m0, p):
    """Exact sum_{m >= m0} m^p rho^m for 0 <= rho < 1 and p in {0, 1, 2}."""
    require(ZERO <= rho < ONE, "geom_poly requires 0 <= rho < 1")
    omr = ONE - rho
    rm = rho ** m0
    if p == 0:
        return rm / omr
    if p == 1:
        return rm * (Fraction(m0) / omr + rho / (omr * omr))
    if p == 2:
        return rm * (
            Fraction(m0 * m0) / omr
            + Fraction(2 * m0 + 1) * rho / (omr * omr)
            + 2 * rho * rho / (omr * omr * omr)
        )
    raise CheckFailure(f"invalid p={p}")


def check_theorem1_constants(A_counts):
    delta = Fraction(1, 4000)
    R = Fraction(27, 1)
    h_max = Fraction(5, 1)
    alpha = Fraction(1, 50000)
    t_max = Fraction(1, 10000)
    eta_cap = Fraction(1, 100000)
    K0 = 12
    m0 = 11
    shifts = (-2, -1, 1, 2)

    require(alpha * h_max == t_max, "t_max == alpha * h_max")
    require(ZERO < alpha < ONE, "0 < alpha < 1")
    require((ONE - alpha) * h_max < h_max, "b < h_max")

    # Verify geom_poly identities algebraically at sample rationals (via recursion
    # S_p(m0) - S_p(m0+1) == m0^p * rho^m0 and S_p(1) standard formulas).
    for r_test in (Fraction(1, 3), Fraction(1, 2), Fraction(7, 10)):
        for p in (0, 1, 2):
            for mm in (1, 5, 11):
                require(
                    geom_poly(r_test, mm, p) - geom_poly(r_test, mm + 1, p)
                    == Fraction(mm ** p) * (r_test ** mm),
                    "geom_poly recurrence",
                )
        require(geom_poly(r_test, 1, 0) == r_test / (ONE - r_test), "geom_poly p=0")
        require(geom_poly(r_test, 1, 1) == r_test / (ONE - r_test) ** 2, "geom_poly p=1")
        require(
            geom_poly(r_test, 1, 2) == r_test * (ONE + r_test) / (ONE - r_test) ** 3,
            "geom_poly p=2",
        )

    # Vacuum amplitude bounds: beta_max^2 / 2 = h_max^2 * delta / 32 = 1/5120
    half_beta_sq = h_max * h_max * delta / 32
    require(half_beta_sq == Fraction(1, 5120), "beta_max^2 / 2")
    l0_min = Fraction(4999, 5000)
    # exp(-x) >= 1 - x for all x >= 0 (and also 1 / exp_up(x)).
    require(l0_min < ONE - half_beta_sq, "l0_min < 1 - beta_max^2/2")
    require(l0_min < ONE / exp_up(half_beta_sq), "l0_min < exp(-beta_max^2/2)")

    # Certified upper bounds on g_d(k) for k = 0 .. K0 + 2
    g_up = {d: [sqrt_up(g_sq(d, k, delta)) for k in range(K0 + 3)] for d in shifts}
    # Check ||G^2 |0>|| and ||G^3 |0>||:
    # G|0> = G_{+2}|0> in F_{N,2}, ||G|0>|| <= g_{+2}(0) = 1/2.
    require(g_sq(2, 0, delta) == Fraction(1, 4), "g_{+2}(0)^2 == 1/4")
    for d in (-2, -1, 1):
        require(g_sq(d, 0, delta) == ZERO, "g_d(0) == 0")
    m2_0_sq = Fraction(1, 4) * sum(g_sq(d, 2, delta) for d in shifts)
    m2_0 = sqrt_up(m2_0_sq)
    # G^2|0> = sum_{d in shifts} v_{2+d}, ||v_{2+d}|| <= (1/2) g_d(2).
    v2 = {2 + d: HALF * g_up[d][2] for d in shifts}
    v3 = {}
    for k, vk in v2.items():
        if vk == 0:
            continue
        for d1 in shifts:
            if k + d1 >= 0 and g_up[d1][k] > 0:
                v3[k + d1] = v3.get(k + d1, ZERO) + g_up[d1][k] * vk
    g3_0 = sqrt_up(sum(val * val for val in v3.values()))
    require(g3_0 < Fraction(3, 2), "||G^3|0>|| < 3/2")

    c_l_rel = round_up(Fraction(1, 8) + t_max * g3_0 / (6 * l0_min))
    require(c_l_rel * t_max * t_max < Fraction(1, 1000), "c_l_rel * t_max^2 small")
    lt_min = l0_min * (ONE - c_l_rel * t_max * t_max)
    require(lt_min > Fraction(99, 100), "lt_min > 0.99")
    u_norm = round_up(ONE / lt_min)
    require(u_norm >= ONE and u_norm >= ONE / l0_min, "u_norm >= 1/l0_min")
    c_inv = round_up(c_l_rel * u_norm)

    # Poisson parameter lambda = (3/4) * delta * R^2
    lam = Fraction(3, 4) * delta * R * R
    require(lam == Fraction(2187, 16000), "lambda exact")
    require(lam < Fraction(1, 7), "lambda < 1/7")

    # Verify uniform polynomial majorant g_d(k)^2 <= (1/16) (k+2)^3 for all k >= 0:
    # For d = +-2: (k+2)^2 / 16 <= (k+2)^3 / 16 since k+2 >= 2 >= 1.
    # For d = +-1: (16/27) * delta * k^2 (k+1) <= (16/27) * delta * (k+2)^3,
    # and check (16/27) * delta <= 1/16.
    require(Fraction(16, 27) * delta <= Fraction(1, 16), "G3 majorant coeff <= 1/16")
    # Hence h_d(k) <= 4 * (1/16) * (k+4)^{3/2} * (k+2)^{3/2} <= (1/4) (k+4)^3,
    # so both g_d(k)^2 and h_d(k)^2 are <= (1/16) (k+4)^6 for all k >= 0.
    # For k >= K0 = 12, ratio of a_k = (k+4)^6 * lam^k / k! is
    # ((k+5)/(k+4))^6 * lam / (k+1) <= ((K0+5)/(K0+4))^6 * lam / (K0+1) <= 1/2.
    tail_ratio = Fraction(K0 + 5, K0 + 4) ** 6 * lam / (K0 + 1)
    require(tail_ratio <= HALF, "Poisson tail ratio <= 1/2")
    fact = [1]
    for k in range(1, K0 + 1):
        fact.append(fact[-1] * k)
    pois_tail = Fraction(1, 16) * 2 * Fraction((K0 + 4) ** 6) * (lam ** K0) / fact[K0]
    exp_neg_lam_up = round_up(ONE / exp_dn(lam))

    # M1 = sum_{d in shifts} sqrt(E[g_d(K)^2])
    M1 = ZERO
    for d in shifts:
        s = sum(g_sq(d, k, delta) * (lam ** k) / fact[k] for k in range(K0)) + pois_tail
        M1 += sqrt_up(round_up(exp_neg_lam_up * s))
    M1 = round_up(M1)
    require(M1 >= HALF, "M1 >= g_{+2}(0) = 1/2")

    # M2 = sum_{d=-4}^4 sqrt(E[h_d(K)^2])
    M2 = ZERO
    for d in range(-4, 5):
        s = ZERO
        for k in range(K0):
            hd = ZERO
            for d2 in shifts:
                d1 = d - d2
                if d1 in shifts and k + d2 >= 0 and k + d >= 0:
                    hd += g_up[d1][k + d2] * g_up[d2][k]
            s += (hd * hd) * (lam ** k) / fact[k]
        s += pois_tail
        M2 += sqrt_up(round_up(exp_neg_lam_up * s))
    M2 = round_up(M2)
    require(M2 >= m2_0, "M2 >= ||G^2|0>||")

    d1 = round_up(u_norm * M1 + c_inv * t_max)
    r2 = round_up(HALF * u_norm * M2 + c_inv * (ONE + t_max * M1))
    u1 = round_up(M1 / l0_min)

    inv_om_eta = round_up(ONE / (ONE - eta_cap))
    Rm1 = R - ONE
    require(Rm1 == 26, "R - 1 == 26")

    # Compute c_Q: m = 1 .. m0 - 1 using exact A_m, plus tail m >= m0
    c_Q_head = ZERO
    q_terms = []
    for m in range(1, m0):
        a_m = m * A_counts[m]
        e_tot = 3 * m + 1
        e_int = min((m * m) // 4, 2 * m)
        t_fac = exp_up(Fraction(3, 2) * delta * R * R * m)
        b_fac = exp_up(delta * (Fraction(3, 4) * R * R * e_int + HALF * h_max * R * m))
        m_norm = HALF * delta * R * m
        m_fac = exp_up(t_max * m_norm)
        k_rem = t_fac * (
            e_tot * (u_norm ** (e_tot - 1)) * r2
            + Fraction(e_tot * (e_tot - 1), 2) * (u_norm ** (e_tot - 2)) * d1 * d1
        )
        k1 = t_fac * e_tot * (u_norm ** (e_tot - 1)) * u1
        qm = (
            k_rem * b_fac * m_fac
            + k1 * b_fac * m_norm * m_fac
            + HALF * m_norm * m_norm * m_fac
        ) / (Rm1 ** m)
        term = round_up(a_m * qm * (inv_om_eta ** (3 * m + 1)))
        c_Q_head += term
        q_terms.append(term)

    base_Q = round_up(
        (u_norm ** 3)
        * exp_up(delta * (3 * R * R + HALF * (h_max + t_max) * R))
    )
    rho_Q = round_up(Fraction(27, 4) * base_Q * (inv_om_eta ** 3) / Rm1)
    require(rho_Q < HALF, "rho_Q < 1/2")
    # For m >= m0: e_tot = 3m+1, e_int <= 2m.
    # Since u_norm >= 1, bound u_norm^{3m-1} <= u_norm^{3m} (manifestly monotone).
    a0 = r2
    a1 = 3 * r2 + Fraction(3, 2) * d1 * d1 + HALF * delta * R * u1
    a2 = Fraction(9, 2) * d1 * d1 + Fraction(3, 2) * delta * R * u1 + Fraction(1, 8) * (delta * R) ** 2
    pref = Fraction(3, 4) * inv_om_eta
    c_Q_tail = round_up(
        pref * (
            a0 * geom_poly(rho_Q, m0, 0)
            + a1 * geom_poly(rho_Q, m0, 1)
            + a2 * geom_poly(rho_Q, m0, 2)
        )
    )
    c_Q = round_up(c_Q_head + c_Q_tail)

    # Compute c_L: m = 1, 2 direct; m = 3 .. m0 - 1 polydisc; m >= m0 tail
    c_L_head = ZERO
    for m in range(1, m0):
        a_m = m * A_counts[m]
        if m == 1:
            lm = Fraction(1, 6) * exp_up(delta * h_max)
        elif m == 2:
            lm = (
                Fraction(5, 24) * exp_up(delta * (Fraction(3, 2) + 2 * h_max))
                + Fraction(1, 6) * exp_up(delta * h_max)
            )
        else:
            e_int = min((m * m) // 4, 2 * m)
            lm = (
                Fraction(1, 6)
                * (m * R + Fraction(1, 4) * e_int * R * R)
                * exp_up(Fraction(3, 2) * delta * R * R * e_int + 2 * delta * h_max)
                / (Rm1 ** m)
            )
        c_L_head += round_up(a_m * lm * (inv_om_eta ** (3 * m + 1)))

    base_L = exp_up(3 * delta * R * R)
    rho_L = round_up(Fraction(27, 4) * base_L * (inv_om_eta ** 3) / Rm1)
    require(rho_L < HALF, "rho_L < 1/2")
    c_L_tail = round_up(
        pref
        * Fraction(1, 6)
        * exp_up(2 * delta * h_max)
        * (R + HALF * R * R)
        * geom_poly(rho_L, m0, 1)
    )
    c_L = round_up(c_L_head + c_L_tail)

    # Verify eta(h) < eta_cap strictly for all h in (0, 5]
    eta_max = round_up(c_Q * t_max * t_max + c_L * t_max * h_max * delta * delta)
    require(eta_max < eta_cap, "eta_max < eta_cap")

    # Verify final epsilon lower bound (every subtracted term is a certified upper bound)
    l_term = round_up(2 * c_l_rel * alpha * alpha / (delta * (ONE - c_l_rel * t_max * t_max)))
    q_term = round_up(c_Q * alpha * alpha / (delta * (ONE - eta_cap)))
    lin_term = round_up(c_L * alpha * (ONE - alpha) * delta / (ONE - eta_cap))
    eps_lb = alpha / 8 - alpha * alpha / 16 - l_term - q_term - lin_term

    print(
        f"[2] Theorem 1 constants (delta=1/4000, R=27, alpha=1/50000, h_max=5):\n"
        f"    g3_0 <= {fmt_dec_up(g3_0, 10)}, c_l_rel <= {fmt_dec_up(c_l_rel, 10)}, "
        f"u_norm <= {fmt_dec_up(u_norm, 10)}\n"
        f"    M1 <= {fmt_dec_up(M1, 10)}, M2 <= {fmt_dec_up(M2, 10)}, "
        f"d1 <= {fmt_dec_up(d1, 10)}, r2 <= {fmt_dec_up(r2, 10)}, u1 <= {fmt_dec_up(u1, 10)}\n"
        f"    rho_Q <= {fmt_dec_up(rho_Q, 10)}, c_Q_head <= {fmt_dec_up(c_Q_head, 10)}, "
        f"c_Q_tail <= {fmt_dec_up(c_Q_tail, 10)}, c_Q <= {fmt_dec_up(c_Q, 10)}\n"
        f"    rho_L <= {fmt_dec_up(rho_L, 10)}, c_L_head <= {fmt_dec_up(c_L_head, 10)}, "
        f"c_L_tail <= {fmt_dec_up(c_L_tail, 10)}, c_L <= {fmt_dec_up(c_L, 10)}\n"
        f"    eta_max <= {fmt_dec_up(eta_max, 14)} < 1/100000\n"
        f"    eps_lb >= {fmt_dec_dn(eps_lb, 12)} > 1/1000000 (and > 119/10^8)"
    )

    eps_target = Fraction(1, 10 ** 6)
    require(eps_lb > eps_target, f"eps_lb={fmt_dec_dn(eps_lb, 12)} not > 1e-6")
    require(eps_lb > Fraction(119, 10 ** 8), "eps_lb > 1.19e-6")

    # Also verify clean rounded intermediate bounds stated in PROOF.md:
    require(c_l_rel < Fraction(1251, 10000), "c_l_rel < 0.1251")
    require(u_norm < Fraction(10003, 10000), "u_norm < 1.0003")
    require(M1 < Fraction(62, 100), "M1 < 0.62")
    require(M2 < Fraction(12, 10), "M2 < 1.2")
    require(c_Q < Fraction(57, 100), "c_Q < 0.57")
    require(c_L < Fraction(21, 10), "c_L < 2.1")
    require(eta_max < Fraction(1, 10 ** 8), "eta_max < 1e-8")

    # Large-field check |h| >= 5: (3/50) h^2 - h/2 + 1 = (h - 5)(3h - 10) / 50
    for h_test in (Fraction(5), Fraction(6), Fraction(10), Fraction(100)):
        require(
            Fraction(3, 50) * h_test * h_test - HALF * h_test + ONE
            == (h_test - 5) * (3 * h_test - 10) / 50,
            "large-h polynomial identity",
        )
    require(Fraction(1, 16) - Fraction(3, 50) == Fraction(1, 400), "1/16 - 3/50 == 1/400")
    require(Fraction(1, 400) > eps_target, "1/400 > 1e-6")
    require(Fraction(1, 400) > Fraction(119, 10 ** 8), "1/400 > 1.19e-6")

    # Corollary exact fractions
    require(Fraction(1, 8) - 2 * eps_target == Fraction(62499, 500000), "chi_ub fraction")
    require(Fraction(1, 16) - eps_target == Fraction(62499, 1000000), "e0_ub fraction")
    tower_c = Fraction(4, 1) / (ONE - 16 * eps_target)
    require(tower_c == Fraction(250000, 62499), "tower constant fraction")
    require(tower_c == 4 + Fraction(4, 62499), "tower constant split")
    require(tower_c > 4 + Fraction(64, 10 ** 6), "tower constant > 4 + 6.4e-5")


# ---------------------------------------------------------------------------
# 3. Exact discrete-time link-operator checks (N = 2, 3) in Q[i]
# ---------------------------------------------------------------------------

def check_discrete_link_algebra():
    # Single-bin 4x4 matrix products with exact rational cos=4/5, sin=3/5
    ct, st = Fraction(4, 5), Fraction(3, 5)
    require(ct * ct + st * st == ONE, "Pythagorean")
    tt, sc = st / ct, ONE / ct
    w1 = mat_zero(4, 4)
    w1[0][0] = (ct, ZERO)
    w1[3][0] = (st, ZERO)
    w1[0][3] = (-st, ZERO)
    w1[3][3] = (ct, ZERO)
    w1[1][1] = c_one()
    w1[2][2] = c_one()
    require(mat_eq(mat_mul(mat_dag(w1), w1), mat_eye(4)), "w1 unitary")
    wt = mat_scale((sc, ZERO), w1)

    def E4(a, b):
        m = mat_zero(4, 4)
        m[a][b] = c_one()
        return m

    for j in (1, 2):
        require(
            mat_eq(mat_mul(E4(j, 0), wt), mat_sub(E4(j, 0), mat_scale((tt, ZERO), E4(j, 3)))),
            f"E_{j}0 wt",
        )
        require(
            mat_eq(mat_mul(E4(0, j), wt), mat_scale((sc, ZERO), E4(0, j))),
            f"E_0{j} wt",
        )
        Lj = mat_sub(E4(j, 3), E4(3, j))
        require(mat_eq(mat_dag(Lj), mat_scale((-ONE, ZERO), Lj)), f"L_{j} skew")
        rhs = mat_sub(mat_add(mat_scale((tt, ZERO), E4(j, 0)), E4(j, 3)), mat_scale((sc, ZERO), E4(3, j)))
        require(mat_eq(mat_mul(Lj, wt), rhs), f"L_{j} wt")

    # Exact A2 and B3 = sqrt(N) * A3 on (C^4)^{otimes N} for N = 2, 3
    for N in (2, 3):
        dim = 4 ** N
        states = []
        sectors = [[] for _ in range(N + 1)]
        for idx in range(dim):
            tmp = idx
            w = []
            cnt = 0
            for _ in range(N):
                v = tmp % 4
                w.append(v)
                if v != 0:
                    cnt += 1
                tmp //= 4
            states.append(w)
            sectors[cnt].append(idx)
        strides = [4 ** m for m in range(N)]

        A2 = [[ZERO] * dim for _ in range(dim)]
        B3 = [[ZERO] * dim for _ in range(dim)]  # sqrt(N) * A3 (exact rational)
        invN = Fraction(1, N)
        for mr in range(N):
            omr = ONE - Fraction(mr, N)
            for ms in range(mr):
                for idx in range(dim):
                    w = states[idx]
                    if w[ms] != 0:
                        continue
                    if w[mr] == 0:
                        A2[idx + strides[mr] + 2 * strides[ms]][idx] += invN
                        A2[idx + 2 * strides[mr] + strides[ms]][idx] -= invN
                    for j in (1, 2):
                        if w[mr] == 3:
                            B3[idx + (j - 3) * strides[mr] + j * strides[ms]][idx] += omr
                        elif w[mr] == j:
                            B3[idx + (3 - j) * strides[mr] + j * strides[ms]][idx] -= omr

        # Check A3 |0> = 0 and A3^T |0> = 0
        for i in range(dim):
            require(B3[i][0] == ZERO and B3[0][i] == ZERO, f"B3 vacuum N={N}")
        # Check ||A2 |0>||^2 = 1 - 1/N
        norm_a2_0 = sum(A2[i][0] * A2[i][0] for i in range(dim))
        require(norm_a2_0 == ONE - invN, f"||A2|0>||^2 N={N}")

        # Check G2 = -(i/2)(A2 + A2^T) and G3_scaled = B3 - B3^T are skew-Hermitian,
        # and check <0|G W|0> = 0 and <0|G^2 W|0> = -(1/4)(1 - 1/N) l_N(0)
        # using W|0> = (ct |0> + st |3>)^{otimes N} and arbitrary rational c3 = 2/7
        # (so G = G2 + c3 * (B3 - B3^T), testing arbitrary sqrt(delta/N)).
        w0 = [ZERO] * dim
        for idx in range(dim):
            w = states[idx]
            if all(v in (0, 3) for v in w):
                k3 = sum(1 for v in w if v == 3)
                w0[idx] = (ct ** (N - k3)) * (st ** k3)
        l0 = ct ** N
        require(w0[0] == l0, "w0[0] == l0")
        # G|0> = -(i/2) A2|0> (purely imaginary)
        # G(w0) has real part c3 * (B3 - B3^T) w0 and imag part -(1/2) (A2 + A2^T) w0.
        c3 = Fraction(2, 7)
        gw0_re = [ZERO] * dim
        gw0_im = [ZERO] * dim
        for i in range(dim):
            sr = ZERO
            si = ZERO
            for j in range(dim):
                if w0[j] == 0:
                    continue
                sr += (B3[i][j] - B3[j][i]) * w0[j]
                si += (A2[i][j] + A2[j][i]) * w0[j]
            gw0_re[i] = c3 * sr
            gw0_im[i] = -HALF * si
        require(gw0_re[0] == ZERO and gw0_im[0] == ZERO, f"<0|GW|0> == 0 N={N}")
        # <0|G^2 W|0> = -<G 0 | G W 0>; (G 0)_i = (0, -A2[i][0]/2), conj is (0, +A2[i][0]/2)
        ip_re = ZERO
        ip_im = ZERO
        for i in range(dim):
            if A2[i][0] == 0:
                continue
            g0_conj = (ZERO, HALF * A2[i][0])
            prod = c_mul(g0_conj, (gw0_re[i], gw0_im[i]))
            ip_re -= prod[0]
            ip_im -= prod[1]
        require(
            ip_re == -Fraction(1, 4) * (ONE - invN) * l0 and ip_im == ZERO,
            f"<0|G^2 W|0> mismatch N={N}",
        )

        # Check sector norm bounds via exact LDL^T PSD check on bound*I - M^T M
        for k in range(N + 1):
            sk = sectors[k]
            if k + 2 <= N:
                sk2 = sectors[k + 2]
                bnd = Fraction(((k + 2) * (k + 2)) // 4)
                # M = A2[sk2, sk]
                gram = [[ZERO] * len(sk) for _ in range(len(sk))]
                for a_i, ca in enumerate(sk):
                    for b_i in range(a_i, len(sk)):
                        cb = sk[b_i]
                        val = sum(A2[r][ca] * A2[r][cb] for r in sk2)
                        gram[a_i][b_i] = (bnd if a_i == b_i else ZERO) - val
                        gram[b_i][a_i] = gram[a_i][b_i]
                require(is_psd_real_sym(gram), f"A2 sector norm failed N={N} k={k}")
            if k + 1 <= N:
                sk1 = sectors[k + 1]
                # ||B3|_{F_k}||^2 <= N * (4/27) * k^2 * (k+1)
                bnd3 = Fraction(4 * N * k * k * (k + 1), 27)
                gram = [[ZERO] * len(sk) for _ in range(len(sk))]
                for a_i, ca in enumerate(sk):
                    for b_i in range(a_i, len(sk)):
                        cb = sk[b_i]
                        val = sum(B3[r][ca] * B3[r][cb] for r in sk1)
                        gram[a_i][b_i] = (bnd3 if a_i == b_i else ZERO) - val
                        gram[b_i][a_i] = gram[a_i][b_i]
                require(is_psd_real_sym(gram), f"A3 sector norm failed N={N} k={k}")

    # Check r(1-r)^2 <= 4/27 via exact identity 4/27 - r(1-r)^2 = (1/27)(3r-1)^2(4-3r)
    for r_test in (ZERO, Fraction(1, 3), HALF, Fraction(2, 3), ONE):
        require(
            Fraction(4, 27) - r_test * (ONE - r_test) ** 2
            == Fraction(1, 27) * (3 * r_test - 1) ** 2 * (4 - 3 * r_test),
            "r(1-r)^2 identity",
        )
    print("[3] Discrete-time link algebra & exact LDL^T sector norms (N=2, 3): OK")


# ---------------------------------------------------------------------------
# 4. Exact spin-1/2, 5-site star, 2x2 plaquette, Beta-integral, canting checks
# ---------------------------------------------------------------------------

def eps3(a, b, c):
    if (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        return 1
    if (a, b, c) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)):
        return -1
    return 0


def check_spin_and_theorems23():
    I2 = mat_eye(2)
    Sx = [[c_zero(), (HALF, ZERO)], [(HALF, ZERO), c_zero()]]
    Sy = [[c_zero(), (ZERO, -HALF)], [(ZERO, HALF), c_zero()]]
    Sz = [[(HALF, ZERO), c_zero()], [c_zero(), (-HALF, ZERO)]]
    S = [Sx, Sy, Sz]
    sig2 = mat_scale((Fraction(2), ZERO), Sy)
    require(mat_eq(mat_mul(sig2, sig2), I2), "sigma_2^2 == I")

    # Spin-reversal and commutation relations
    for a in range(3):
        require(mat_eq(mat_dag(S[a]), S[a]), f"S_{a} Hermitian")
        rev = mat_mul(mat_mul(sig2, mat_conj(S[a])), sig2)
        require(mat_eq(rev, mat_scale((-ONE, ZERO), S[a])), f"spin reversal a={a}")
        for b in range(3):
            rhs = mat_zero(2, 2)
            for c in range(3):
                e = eps3(a, b, c)
                if e:
                    rhs = mat_add(rhs, mat_scale((ZERO, Fraction(e)), S[c]))
            require(mat_eq(mat_comm(S[a], S[b]), rhs), f"[S_{a}, S_{b}]")

    # Levi-Civita identity sum_a eps_{3aj} eps_{apq} == delta_{jp} delta_{3q} - delta_{3p} delta_{jq}
    for j in range(3):
        for p in range(3):
            for q in range(3):
                lhs = sum(eps3(2, a, j) * eps3(a, p, q) for a in range(3))
                rhs = (1 if (j == p and q == 2) else 0) - (1 if (p == 2 and j == q) else 0)
                require(lhs == rhs, "Levi-Civita identity")

    # 2-site bond h_e = S_x . S_y: [h_e, S_x^a] = i (S_x x S_y)^a,
    # spectrum {-3/4, 1/4}, and double commutator [O_e^a, [h_e, O_e^b]]
    h_e = mat_zero(4, 4)
    for a in range(3):
        h_e = mat_add(h_e, mat_kron(S[a], S[a]))
    I4 = mat_eye(4)
    p_he = mat_mul(
        mat_add(h_e, mat_scale((Fraction(3, 4), ZERO), I4)),
        mat_sub(h_e, mat_scale((Fraction(1, 4), ZERO), I4)),
    )
    require(mat_eq(p_he, mat_zero(4, 4)), "h_e minimal poly")

    for a in range(3):
        Sxa = mat_kron(S[a], I2)
        rhs = mat_zero(4, 4)
        for p in range(3):
            for q in range(3):
                e = eps3(a, p, q)
                if e:
                    rhs = mat_add(rhs, mat_scale((ZERO, Fraction(e)), mat_kron(S[p], S[q])))
        require(mat_eq(mat_comm(h_e, Sxa), rhs), f"[h_e, S_x^{a}]")

    for a in range(3):
        Oa = mat_sub(mat_kron(S[a], I2), mat_kron(I2, S[a]))
        for b in range(3):
            Ob = mat_sub(mat_kron(S[b], I2), mat_kron(I2, S[b]))
            lhs = mat_comm(Oa, mat_comm(h_e, Ob))
            rhs = mat_scale(
                (Fraction(2), ZERO),
                mat_add(mat_kron(S[a], S[b]), mat_kron(S[b], S[a])),
            )
            if a == b:
                rhs = mat_sub(rhs, mat_scale((Fraction(4), ZERO), h_e))
            require(mat_eq(lhs, rhs), f"double commutator ({a},{b})")

    # Exact canting identity for cos(alpha) = 3/5, sin(alpha) = 4/5:
    # exp(+- i alpha S^y) = cos(alpha/2) I +- i sin(alpha/2) sigma_y
    # With sqrt(5) * U_+ = 2 I + i sigma_y, U_+^dag X U_+ = (1/5) (2I - i sig2) X (2I + i sig2).
    ca, sa = Fraction(3, 5), Fraction(4, 5)
    isig2 = mat_scale((ZERO, ONE), sig2)
    Up = mat_add(mat_scale((Fraction(2), ZERO), I2), isig2)
    Um = mat_sub(mat_scale((Fraction(2), ZERO), I2), isig2)
    require(mat_eq(mat_mul(mat_dag(Up), Up), mat_scale((Fraction(5), ZERO), I2)), "Up unitary")
    V_scaled = mat_kron(Up, Um)  # 5 * V_alpha on (x in A, y in B)
    Sxz = mat_add(mat_kron(Sx, Sx), mat_kron(Sz, Sz))
    S_cross = mat_sub(mat_kron(Sx, Sz), mat_kron(Sz, Sx))
    rot_Sxz = mat_scale((Fraction(1, 25), ZERO), mat_mul(mat_mul(mat_dag(V_scaled), Sxz), V_scaled))
    exp_Sxz = mat_add(
        mat_scale((ONE - 2 * sa * sa, ZERO), Sxz),
        mat_scale((2 * sa * ca, ZERO), S_cross),
    )
    require(mat_eq(rot_Sxz, exp_Sxz), "canting bond identity")
    Sz_tot = mat_add(mat_kron(Sz, I2), mat_kron(I2, Sz))
    Ox = mat_sub(mat_kron(Sx, I2), mat_kron(I2, Sx))
    rot_Sz = mat_scale((Fraction(1, 25), ZERO), mat_mul(mat_mul(mat_dag(V_scaled), Sz_tot), V_scaled))
    exp_Sz = mat_add(mat_scale((ca, ZERO), Sz_tot), mat_scale((sa, ZERO), Ox))
    require(mat_eq(rot_Sz, exp_Sz), "canting Sz identity")

    # Exact 32x32 5-site star operator W = -2 S_0^z J^z - (S_0^x J^x + S_0^y J^y)
    # and H_star = S_0 . J (both real symmetric in the S^z basis!).
    def rmat_mul(a, b):
        n = len(a)
        out = [[ZERO] * n for _ in range(n)]
        for i in range(n):
            ai = a[i]
            oi = out[i]
            for t in range(n):
                v = ai[t]
                if v == 0:
                    continue
                bt = b[t]
                for j in range(n):
                    if bt[j] != 0:
                        oi[j] += v * bt[j]
        return out

    def rmat_quad(a, c1, c0):
        # a^2 + c1 * a + c0 * I
        n = len(a)
        out = rmat_mul(a, a)
        for i in range(n):
            for j in range(n):
                out[i][j] += c1 * a[i][j]
            out[i][i] += c0
        return out

    def rmat_lin(a, c0):
        n = len(a)
        out = [row[:] for row in a]
        for i in range(n):
            out[i][i] += c0
        return out

    W = [[ZERO] * 32 for _ in range(32)]
    Hs = [[ZERO] * 32 for _ in range(32)]
    for st in range(32):
        b0 = st & 1
        for k in range(1, 5):
            bk = (st >> k) & 1
            if b0 == bk:
                W[st][st] += -HALF
                Hs[st][st] += Fraction(1, 4)
            else:
                W[st][st] += HALF
                Hs[st][st] += -Fraction(1, 4)
                fl = st ^ (1 | (1 << k))
                W[st][fl] += -HALF
                Hs[st][fl] += HALF
    # Verify exact annihilating polynomial of W:
    # W (W+1) (W+2) (W^2 - W - 1/2) (W^2 - W - 3/2) (W^2 - W - 3) == 0
    # Roots: 0, -1, -2, (1+-sqrt(3))/2, (1+-sqrt(7))/2, (1+-sqrt(13))/2.
    # Largest root is (1+sqrt(13))/2; smallest root is -2.
    P_W = W
    for fac in (
        rmat_lin(W, ONE),
        rmat_lin(W, Fraction(2)),
        rmat_quad(W, -ONE, -HALF),
        rmat_quad(W, -ONE, -Fraction(3, 2)),
        rmat_quad(W, -ONE, -Fraction(3)),
    ):
        P_W = rmat_mul(P_W, fac)
    require(all(P_W[i][j] == ZERO for i in range(32) for j in range(32)), "W minimal poly")
    # Also verify (W^2 - W - 3I) is needed (i.e. removing it leaves a nonzero matrix)
    P_W_no13 = W
    for fac in (
        rmat_lin(W, ONE),
        rmat_lin(W, Fraction(2)),
        rmat_quad(W, -ONE, -HALF),
        rmat_quad(W, -ONE, -Fraction(3, 2)),
    ):
        P_W_no13 = rmat_mul(P_W_no13, fac)
    require(any(P_W_no13[i][j] != ZERO for i in range(32) for j in range(32)), "W has sqrt(13) factor")
    # Verify exact annihilating polynomial of H_star: roots {-3/2, -1, 0, 1/2, 1}
    P_H = Hs
    for r in (Fraction(3, 2), ONE, -HALF, -ONE):
        P_H = rmat_mul(P_H, rmat_lin(Hs, r))
    require(all(P_H[i][j] == ZERO for i in range(32) for j in range(32)), "H_star minimal poly")
    # Verify 2x2 block formula 3k(k+1) + 1 + j(j+1) <= 13 for j in {1,2}, k in {-j..j-1}
    for j in (1, 2):
        for k in range(-j, j):
            disc = (2 * k + 1) ** 2 + j * (j + 1) - k * (k + 1)
            require(disc == 3 * k * (k + 1) + 1 + j * (j + 1), "disc identity")
            require(disc <= 4 * j * j - 2 * j + 1 <= 13, "disc <= 13")

    # Exact 16-dim 2x2 plaquette variational bound:
    # sites 0, 1 in A; sites 2, 3 in B; bonds (0,2), (0,3), (1,2), (1,3).
    # phi = 10 |1100> - 4 * (1/2)(|10>+|01>)(|10>+|01>) + |0011>
    #     = 10 |1100> - 2 (|1010> + |1001> + |0110> + |0101>) + |0011>
    phi = [ZERO] * 16
    def bidx(s0, s1, s2, s3):
        return s0 | (s1 << 1) | (s2 << 2) | (s3 << 3)
    phi[bidx(1, 1, 0, 0)] = Fraction(10)
    for a0, a1 in ((1, 0), (0, 1)):
        for b0, b1 in ((1, 0), (0, 1)):
            phi[bidx(a0, a1, b0, b1)] = Fraction(-2)
    phi[bidx(0, 0, 1, 1)] = Fraction(1)
    norm2 = sum(v * v for v in phi)
    require(norm2 == 117, "plaquette norm^2 == 117")
    Hp_phi = [ZERO] * 16
    for i in (0, 1):
        for j in (2, 3):
            for st in range(16):
                if phi[st] == 0:
                    continue
                if ((st >> i) & 1) == ((st >> j) & 1):
                    Hp_phi[st] += Fraction(1, 4) * phi[st]
                else:
                    Hp_phi[st] -= Fraction(1, 4) * phi[st]
                    Hp_phi[st ^ ((1 << i) | (1 << j))] += HALF * phi[st]
    e_plaq = sum(phi[st] * Hp_phi[st] for st in range(16)) / norm2
    require(e_plaq == Fraction(-21, 13), "e_plaq == -21/13")
    for site in range(4):
        sz_exp = sum(
            phi[st] * phi[st] * (HALF if ((st >> site) & 1) else -HALF)
            for st in range(16)
        ) / norm2
        expected_sz = Fraction(11, 26) if site in (0, 1) else Fraction(-11, 26)
        require(sz_exp == expected_sz, f"plaquette Sz site {site}")
        # Check S^x and S^y expectations vanish (phi lies in S_P^z = 0)
        sx_exp = sum(phi[st] * phi[st ^ (1 << site)] for st in range(16))
        require(sx_exp == ZERO, f"plaquette Sx site {site}")
        sy_exp = sum(
            phi[st] * phi[st ^ (1 << site)] * (1 if ((st >> site) & 1) else -1)
            for st in range(16)
        )
        require(sy_exp == ZERO, f"plaquette Sy site {site}")
    e0_ub = e_plaq / 4 - Fraction(11, 26) ** 2
    require(e0_ub == Fraction(-197, 338), "e0_ub == -197/338")
    require(-4 * e0_ub == Fraction(394, 169), "4|e0| >= 394/169")
    # Check 394/169 > (1 + sqrt(13))/2  <=>  619^2 > 13 * 169^2
    require(2 * 394 - 169 == 619 and 619 * 619 > 13 * 169 * 169, "394/169 > (1+sqrt(13))/2")

    # Exact Beta-integral identity for the spin-K coherent-state lemma (2K = 0..12)
    def beta_int(p, q):
        return Fraction(math.factorial(p) * math.factorial(q), math.factorial(p + q + 1))

    for twoK in range(13):
        K = Fraction(twoK, 2)
        for p in range(twoK + 1):
            q = twoK - p
            m = Fraction(p - q, 2)
            pref = (twoK + 1) * math.comb(twoK, p)
            lhs = pref * (4 * beta_int(p + 2, q) - 4 * beta_int(p + 1, q) + beta_int(p, q))
            rhs = (2 * m * m + K + ONE) / ((K + ONE) * (2 * K + 3))
            require(lhs == rhs, f"Beta identity 2K={twoK} p={p}")
            # Also resolution of identity (weight 1)
            require(pref * beta_int(p, q) == ONE, f"Beta norm 2K={twoK} p={p}")

    # Exact enclosures for (1+sqrt(13))/2 and (sqrt(13)-1)/6 and conditional remarks
    s13_dn = sqrt_dn(Fraction(13))
    s13_up = sqrt_up(Fraction(13))
    gam_dn = (ONE + s13_dn) / 2
    gam_up = (ONE + s13_up) / 2
    require(Fraction(230277, 100000) < gam_dn and gam_up < Fraction(230278, 100000), "gamma dec")
    require(gam_up < Fraction(5, 2), "gamma < 5/2")
    # Rationalization: (1 + sqrt(13))(sqrt(13) - 1) = 12, so 2/(1+sqrt(13)) = (sqrt(13)-1)/6
    require(13 - 1 == 12 and Fraction(2, 12) == Fraction(1, 6), "rationalization")
    inv_gam_dn = (s13_dn - ONE) / 6
    inv_gam_up = (s13_up - ONE) / 6
    require(Fraction(43425, 100000) < inv_gam_dn and inv_gam_up < Fraction(43426, 100000), "1/gamma dec")
    require(inv_gam_dn > Fraction(1, 4), "1/gamma > 1/4")
    # Ratio to 1/4: 2(sqrt(13)-1)/3 in (1.7370, 1.7371)
    require(Fraction(17370, 10000) < 4 * inv_gam_dn and 4 * inv_gam_up < Fraction(17371, 10000), "ratio")
    # Conditional remark numbers (Chadha et al. and Misaki, both unrefereed)
    e0_chadha = Fraction(668047, 1000000)
    require(2 * e0_chadha + ONE == Fraction(2336094, 1000000) > gam_up, "Chadha 2|e0|+1 > gamma")
    ms2_chadha = 3 * Fraction(763, 1000000)
    require(ms2_chadha == Fraction(2289, 1000000), "Chadha 3 m_x^2")
    chi_chadha_dn = inv_gam_dn * ms2_chadha
    require(chi_chadha_dn > Fraction(994, 1000000), "Chadha chi_lb > 9.94e-4")
    ms2_misaki = Fraction(81, 10000)
    chi_misaki_dn = inv_gam_dn * ms2_misaki
    require(chi_misaki_dn > Fraction(3517, 1000000), "Misaki chi_lb > 3.517e-3")
    require(ms2_misaki / 4 == Fraction(2025, 1000000), "Misaki old chi_lb == 2.025e-3")
    # Tasaki (4.61) constant A = 12 * zeta^2 * o0^2 * h0 / q0 with q0 = m_*^2 / 3
    require(12 * 3 * 3 * 1 * 1 * 3 == 324, "Tasaki A (zeta=3)")
    require(12 * 5 * 5 * 1 * Fraction(3, 4) * 3 == 675, "Tasaki A (zeta=5)")
    # Also verify ||S_0 . (S_1 + S_2)|| = 1 (3-site L-shaped h_x, eigenvalues -1, 0, 1/2)
    H3 = [[ZERO] * 8 for _ in range(8)]
    for st in range(8):
        b0 = st & 1
        for k in (1, 2):
            if b0 == ((st >> k) & 1):
                H3[st][st] += Fraction(1, 4)
            else:
                H3[st][st] -= Fraction(1, 4)
                H3[st][st ^ (1 | (1 << k))] += HALF
    P_H3 = rmat_mul(rmat_mul(H3, rmat_lin(H3, ONE)), rmat_lin(H3, -HALF))
    require(all(P_H3[i][j] == ZERO for i in range(8) for j in range(8)), "H3 minimal poly")

    # Also verify H_star attains -3/2 and H3 attains -1 (and W is real symmetric).
    P_H3_no_m1 = rmat_mul(H3, rmat_lin(H3, -HALF))
    require(any(P_H3_no_m1[i][j] != ZERO for i in range(8) for j in range(8)), "H3 attains -1")
    P_H_no_m32 = Hs
    for r in (ONE, -HALF, -ONE):
        P_H_no_m32 = rmat_mul(P_H_no_m32, rmat_lin(Hs, r))
    require(any(P_H_no_m32[i][j] != ZERO for i in range(32) for j in range(32)), "H_star attains -3/2")
    # Also verify W is symmetric and H_star is symmetric.
    require(all(W[i][j] == W[j][i] for i in range(32) for j in range(32)), "W symmetric")
    require(all(Hs[i][j] == Hs[j][i] for i in range(32) for j in range(32)), "Hs symmetric")

    print(
        f"[4] Spin algebra, 5-site star (32x32), 2x2 plaquette (e0 <= -197/338), "
        f"canting, Beta identity (2K=0..12), and enclosures: OK\n"
        f"    (1+sqrt(13))/2 in [{fmt_dec_dn(gam_dn, 10)}, {fmt_dec_up(gam_up, 10)}]\n"
        f"    (sqrt(13)-1)/6 in [{fmt_dec_dn(inv_gam_dn, 10)}, {fmt_dec_up(inv_gam_up, 10)}]\n"
        f"    conditional chi_lb: Chadha >= {fmt_dec_dn(chi_chadha_dn, 8)}, "
        f"Misaki >= {fmt_dec_dn(chi_misaki_dn, 8)}"
    )


def main(argv):
    if len(argv) != 1:
        print(f"Usage: {argv[0]} (no arguments accepted)", file=sys.stderr)
        print("NOT VERIFIED")
        return 2
    try:
        A_counts = check_polyominoes()
        check_theorem1_constants(A_counts)
        check_discrete_link_algebra()
        check_spin_and_theorems23()
    except CheckFailure as exc:
        print(f"CHECK FAILED: {exc}", file=sys.stderr)
        print("NOT VERIFIED")
        return 1
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
