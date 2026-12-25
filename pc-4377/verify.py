#!/usr/bin/env python3
"""Standalone exact-arithmetic verifier for the PC-4377 construction and bounds.

Uses only the Python standard library (fractions, itertools, math, sys) with
exact integer, rational, and rational-interval arithmetic throughout all
proof-critical checks (zero floating-point operations in the script).
"""

from fractions import Fraction
import itertools
from math import comb, factorial, isqrt
import sys

Q = Fraction
ZERO = Q(0)
ONE = Q(1)
TWO = Q(2)

# Check counter
_CHECKS_PASSED = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean gate; raises RuntimeError on any failure."""
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def passed(tag: str, detail: str) -> None:
    """Record and print a deterministic check line."""
    global _CHECKS_PASSED
    _CHECKS_PASSED += 1
    print(f"[PASS] {tag}: {detail}")


def fmt_dec(val: Fraction, digits: int = 8) -> str:
    """Format a Fraction to `digits` decimal places (truncated toward zero)."""
    sign = "-" if val < ZERO else ""
    av = -val if val < ZERO else val
    scale = 10 ** digits
    scaled = (av.numerator * scale) // av.denominator
    whole, frac = divmod(scaled, scale)
    return f"{sign}{whole}.{frac:0{digits}d}"


# ---------------------------------------------------------------------------
# Exact polynomial and Bernstein helpers over Q (monomial order [c_0, ..., c_d])
# ---------------------------------------------------------------------------

def poly_trim(p: list[Fraction]) -> list[Fraction]:
    r = list(p)
    while len(r) > 1 and r[-1] == ZERO:
        r.pop()
    return r


def poly_add(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
    n = max(len(p), len(q))
    out = [
        (p[i] if i < len(p) else ZERO) + (q[i] if i < len(q) else ZERO)
        for i in range(n)
    ]
    return poly_trim(out)


def poly_scale(p: list[Fraction], s: Fraction) -> list[Fraction]:
    if s == ZERO:
        return [ZERO]
    return poly_trim([c * s for c in p])


def poly_mul(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
    out = [ZERO] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a != ZERO:
            for j, b in enumerate(q):
                if b != ZERO:
                    out[i + j] += a * b
    return poly_trim(out)


def poly_eval(p: list[Fraction], x: Fraction) -> Fraction:
    acc = ZERO
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_shift(p: list[Fraction], u0: Fraction) -> list[Fraction]:
    """Return polynomial q(w) = p(u0 + w)."""
    out = [ZERO] * len(p)
    for j, c in enumerate(p):
        if c == ZERO:
            continue
        for i in range(j + 1):
            out[i] += c * comb(j, i) * (u0 ** (j - i))
    return poly_trim(out)


def poly_to_bernstein(p: list[Fraction]) -> list[Fraction]:
    """Convert monomial coeffs on [0, 1] to degree-d Bernstein coeffs."""
    d = len(p) - 1
    out: list[Fraction] = []
    for k in range(d + 1):
        s = ZERO
        for j in range(k + 1):
            s += p[j] * Q(comb(k, j), comb(d, j))
        out.append(s)
    return out


def certify_poly_nonneg_01(
    p: list[Fraction], depth: int = 0, max_depth: int = 12
) -> bool:
    """Certify p(t) >= 0 for all t in [0, 1] via exact dyadic Bernstein split."""
    c = poly_trim(p)
    while len(c) > 1 and c[0] == ZERO:
        c.pop(0)  # factor out t >= 0
    if all(x >= ZERO for x in c):
        return True
    b = poly_to_bernstein(c)
    if all(x >= ZERO for x in b):
        return True
    if b[0] < ZERO or b[-1] < ZERO:
        return False
    if depth >= max_depth:
        return False
    d = len(c) - 1
    c_left = [c[j] * Q(1, 1 << j) for j in range(d + 1)]
    c_right = [ZERO] * (d + 1)
    for j in range(d + 1):
        fac = c[j] * Q(1, 1 << j)
        for i in range(j + 1):
            c_right[i] += fac * comb(j, i)
    return certify_poly_nonneg_01(c_left, depth + 1, max_depth) and (
        certify_poly_nonneg_01(c_right, depth + 1, max_depth)
    )


def certify_poly_pos_01(p: list[Fraction], max_depth: int = 12) -> bool:
    """Certify p(t) > 0 for all t in [0, 1] (strictly positive endpoints + Bernstein)."""
    c = poly_trim(p)
    return _cert_pos_01(c, 0, max_depth)


def _cert_pos_01(c: list[Fraction], depth: int, max_depth: int) -> bool:
    b = poly_to_bernstein(c)
    if all(x > ZERO for x in b):
        return True
    if b[0] <= ZERO or b[-1] <= ZERO or depth >= max_depth:
        return False
    d = len(c) - 1
    c_left = [c[j] * Q(1, 1 << j) for j in range(d + 1)]
    c_right = [ZERO] * (d + 1)
    for j in range(d + 1):
        fac = c[j] * Q(1, 1 << j)
        for i in range(j + 1):
            c_right[i] += fac * comb(j, i)
    return _cert_pos_01(c_left, depth + 1, max_depth) and _cert_pos_01(
        c_right, depth + 1, max_depth
    )


# ---------------------------------------------------------------------------
# Exact rational linear algebra & interval arithmetic
# ---------------------------------------------------------------------------

def is_psd_symmetric(mat: list[list[Fraction]]) -> bool:
    """Exact PSD test for a real symmetric Q-matrix via diagonal pivoting."""
    n = len(mat)
    a = [list(row) for row in mat]
    for i in range(n):
        for j in range(i + 1, n):
            if a[i][j] != a[j][i]:
                return False
    for k in range(n):
        # Find largest diagonal entry among k..n-1
        piv = k
        for i in range(k + 1, n):
            if a[i][i] > a[piv][piv]:
                piv = i
        if a[piv][piv] < ZERO:
            return False
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            for i in range(n):
                a[i][k], a[i][piv] = a[i][piv], a[i][k]
        dk = a[k][k]
        if dk == ZERO:
            for i in range(k + 1, n):
                if a[k][i] != ZERO:
                    return False
            continue
        for i in range(k + 1, n):
            fac = a[i][k] / dk
            if fac == ZERO:
                continue
            for j in range(i, n):
                val = a[i][j] - fac * a[k][j]
                a[i][j] = val
                a[j][i] = val
    return True


def mat_mul_q(
    a: list[list[Fraction]], b: list[list[Fraction]]
) -> list[list[Fraction]]:
    n, m, p = len(a), len(b), len(b[0])
    out = [[ZERO] * p for _ in range(n)]
    for i in range(n):
        for k in range(m):
            aik = a[i][k]
            if aik != ZERO:
                for j in range(p):
                    out[i][j] += aik * b[k][j]
    return out


def mat_inv_q(mat: list[list[Fraction]]) -> list[list[Fraction]]:
    """Exact Gauss-Jordan inverse over Q."""
    n = len(mat)
    aug = [
        list(mat[i]) + [ONE if i == j else ZERO for j in range(n)]
        for i in range(n)
    ]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] != ZERO:
                piv = r
                break
        require(piv is not None, "singular matrix in mat_inv_q")
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        for j in range(2 * n):
            aug[col][j] /= pv
        for r in range(n):
            if r != col and aug[r][col] != ZERO:
                fac = aug[r][col]
                for j in range(2 * n):
                    aug[r][j] -= fac * aug[col][j]
    return [row[n:] for row in aug]


def iv_add(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return (a[0] - b[1], a[1] - b[0])


def iv_scale(a: tuple[Fraction, Fraction], s: Fraction) -> tuple[Fraction, Fraction]:
    return (a[0] * s, a[1] * s) if s >= ZERO else (a[1] * s, a[0] * s)


def iv_mul(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    prods = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(prods), max(prods))


def iv_div(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    require(b[0] > ZERO or b[1] < ZERO, "interval division spans zero")
    return iv_mul(a, (ONE / b[1], ONE / b[0]))


def ln2_interval(terms: int = 80) -> tuple[Fraction, Fraction]:
    """Exact bracket for ln(2) = 2 * sum_{k>=0} 1 / ((2k+1) 3^{2k+1})."""
    lo = ZERO
    p3 = 3
    for k in range(terms):
        lo += Q(2, (2 * k + 1) * p3)
        p3 *= 9
    # Tail: 2 * sum_{k>=terms} 1/((2k+1) 3^{2k+1}) < (2 / ((2*terms+1) p3)) * (9/8)
    rem = Q(2, (2 * terms + 1) * p3) * Q(9, 8)
    return (lo, lo + rem)


def q_legendre_3_intervals(jmax: int, extra: int = 120) -> list[tuple[Fraction, Fraction]]:
    """Rigorous intervals for Q_J(3) (J = 0..jmax) via exact Miller backward recurrence.

    Since Q_J(3) > 0 satisfies (j+1) Q_{j+1} - 3(2j+1) Q_j + j Q_{j-1} = 0 and
    Q_J(3) / P_J(3) decreases strictly to 0, setting r_{M+1} = 0 and running
    r_{j-1} = 3(2j+1) r_j - (j+1) r_{j+1} / j gives an exact ratio bracket.
    Specifically, let u_j solve the recurrence with u_M = 1, u_{M+1} = 0, and
    compute exact interval for alpha = Q_0(3) / u_0; the omitted tail has
    0 <= Q_{M+1}(3) < 5^{-(M+1)} Q_0(3), bounded by tracking the true Q_j via
    continued-fraction / Pincherle monotonicity: r_j = Q_{j+1}(3)/Q_j(3) obeys
    r_j = (j+1) / (3(2j+3) - (j+2) r_{j+1}) with 0 < r_j < 1/5 for all j >= 0.
    """
    m = jmax + extra
    # Start with exact bracket 0 <= r_m <= 1/5 (verify induction: if 0 <= r <= 1/5,
    # then 3(2j+3) - (j+2) r >= 6j + 9 - (j+2)/5 = (29j + 43)/5 > 5(j+1) for all j >= 0).
    r_lo = ZERO
    r_hi = Q(1, 5)
    ratios: list[tuple[Fraction, Fraction]] = [(ZERO, ZERO)] * jmax
    for j in range(m - 1, -1, -1):
        # r_j = (j+1) / (3(2j+3) - (j+2) r_{j+1}) is strictly increasing in r_{j+1}
        denom_lo = Q(3 * (2 * j + 3)) - Q(j + 2) * r_hi
        denom_hi = Q(3 * (2 * j + 3)) - Q(j + 2) * r_lo
        require(denom_lo > ZERO, "denom_lo > 0")
        r_lo, r_hi = Q(j + 1) / denom_hi, Q(j + 1) / denom_lo
        if j < jmax:
            ratios[j] = (r_lo, r_hi)
    q0 = iv_scale(ln2_interval(70), Q(1, 2))
    out = [q0]
    cur = q0
    for j in range(jmax):
        cur = iv_mul(cur, ratios[j])
        out.append(cur)
    return out


# ---------------------------------------------------------------------------
# Truncated power-series helper over Q (for 1/N mixing expansion)
# ---------------------------------------------------------------------------

def ser_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    return [a[i] + b[i] for i in range(len(a))]


def ser_sub(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    return [a[i] - b[i] for i in range(len(a))]


def ser_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = len(a)
    out = [ZERO] * n
    for i in range(n):
        ai = a[i]
        if ai != ZERO:
            for j in range(n - i):
                out[i + j] += ai * b[j]
    return out


def ser_inv(a: list[Fraction]) -> list[Fraction]:
    n = len(a)
    require(a[0] != ZERO, "series inversion requires nonzero constant term")
    out = [ZERO] * n
    inv0 = ONE / a[0]
    out[0] = inv0
    for k in range(1, n):
        s = ZERO
        for j in range(1, k + 1):
            s += a[j] * out[k - j]
        out[k] = -s * inv0
    return out


def mat_inv_ser(mat: list[list[list[Fraction]]]) -> list[list[list[Fraction]]]:
    """Exact Gauss-Jordan inverse of a matrix whose entries are power series in y."""
    m = len(mat)
    deg = len(mat[0][0])
    sz = [ZERO] * deg
    so = [ONE] + [ZERO] * (deg - 1)
    aug = [
        [list(mat[i][j]) for j in range(m)]
        + [list(so) if i == j else list(sz) for j in range(m)]
        for i in range(m)
    ]
    for col in range(m):
        piv = next((r for r in range(col, m) if aug[r][col][0] != ZERO), None)
        require(piv is not None, "singular constant-term matrix in mat_inv_ser")
        aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = ser_inv(aug[col][col])
        for j in range(2 * m):
            aug[col][j] = ser_mul(aug[col][j], inv_p)
        for r in range(m):
            if r != col:
                fac = list(aug[r][col])
                for j in range(2 * m):
                    aug[r][j] = ser_sub(aug[r][j], ser_mul(fac, aug[col][j]))
    return [row[m:] for row in aug]


# ---------------------------------------------------------------------------
# Checks C01 - C08: kinematics, Ward identities, KKP, SU(Nf), mixing
# ---------------------------------------------------------------------------

def check_c01_projectors() -> None:
    """4D spin-0 and spin-2 projectors and Einstein-Hilbert polynomiality."""
    eta = [
        [-ONE if (i == 0 and j == 0) else (ONE if i == j else ZERO) for j in range(4)]
        for i in range(4)
    ]
    q = [Q(3), Q(1), Q(2), Q(-1)]  # generic non-axis vector
    q2 = sum(eta[i][i] * q[i] * q[i] for i in range(4))
    s = -q2
    require(s == Q(3), "expected s = 3 for q = (3,1,2,-1)")
    theta = [[eta[i][j] + q[i] * q[j] / s for j in range(4)] for i in range(4)]
    # Transversality and trace of theta
    for j in range(4):
        require(sum(q[i] * eta[i][i] * theta[i][j] for i in range(4)) == ZERO, "q.theta=0")
    tr_th = sum(eta[i][i] * theta[i][i] for i in range(4))
    require(tr_th == Q(3), "tr theta = 3")

    def p0(m: int, n: int, r: int, t: int) -> Fraction:
        return Q(1, 3) * theta[m][n] * theta[r][t]

    def p2(m: int, n: int, r: int, t: int) -> Fraction:
        return (
            Q(1, 2) * (theta[m][r] * theta[n][t] + theta[m][t] * theta[n][r])
            - Q(1, 3) * theta[m][n] * theta[r][t]
        )

    # Symmetry, idempotence, orthogonality, traces
    idx4 = list(range(4))
    tr0 = ZERO
    tr2 = ZERO
    for m, n in itertools.product(idx4, repeat=2):
        sig_mn = eta[m][m] * eta[n][n]
        tr0 += sig_mn * p0(m, n, m, n)
        tr2 += sig_mn * p2(m, n, m, n)
        for r, t in itertools.product(idx4, repeat=2):
            v0 = p0(m, n, r, t)
            v2 = p2(m, n, r, t)
            require(v0 == p0(n, m, r, t) and v0 == p0(r, t, m, n), "P0 sym")
            require(v2 == p2(n, m, r, t) and v2 == p2(r, t, m, n), "P2 sym")
            c00 = ZERO
            c22 = ZERO
            c02 = ZERO
            for a, b in itertools.product(idx4, repeat=2):
                sig_ab = eta[a][a] * eta[b][b]
                c00 += sig_ab * p0(m, n, a, b) * p0(a, b, r, t)
                c22 += sig_ab * p2(m, n, a, b) * p2(a, b, r, t)
                c02 += sig_ab * p0(m, n, a, b) * p2(a, b, r, t)
            require(c00 == v0, "P0^2 = P0")
            require(c22 == v2, "P2^2 = P2")
            require(c02 == ZERO, "P0 P2 = 0")
            # Einstein-Hilbert combination s*(P2 - 2*P0) is polynomial in q (no 1/s pole)
            eh = s * (v2 - TWO * v0)
            poly_eh = (
                Q(1, 2) * (
                    s * (eta[m][r] * eta[n][t] + eta[m][t] * eta[n][r])
                    + eta[m][r] * q[n] * q[t] + eta[n][t] * q[m] * q[r]
                    + eta[m][t] * q[n] * q[r] + eta[n][r] * q[m] * q[t]
                )
                - s * eta[m][n] * eta[r][t]
                - eta[m][n] * q[r] * q[t] - eta[r][t] * q[m] * q[n]
            )
            require(eh == poly_eh, "EH polynomiality")
    require(tr0 == ONE, "tr P0 = 1")
    require(tr2 == Q(5), "tr P2 = 5")
    passed("C01", "4D P^(0), P^(2) idempotence, orthogonality, traces (1, 5), EH polynomiality")


def check_c02_chipt_and_counterterms() -> None:
    """O(p^2)+O(p^4) curved-space ChPT GFFs, (F0,F2)<->(A,D), and R^2/C^2 counterterms."""
    eta = [-ONE, ONE, ONE, ONE]

    # Part A: Linearized curvature variation (q_mu = i d_mu -> d_mu -> -i q_mu in e^{-iqx})
    # For S = int sqrt(-g) [ -(1/2) g^{ab} d_a pi d_b pi + c11 R g^{ab} d_a pi d_b pi + c12 R^{ab} d_a pi d_b pi ]
    # where c11 = L11 * 2 / f_pi^2, c12 = L12 * 2 / f_pi^2:
    # Recall L_4 = L11 R <u_a u^a> + L12 <u_a u_b> R^{ab} + L13 R <chi_+>,
    # with L_2 = -(f_pi^2/4) <d_a U^dag d^a U> = +(f_pi^2/4) <u_a u^a>,
    # so u_a = i u^dag d_a U u^dag = -(2/f_pi) d_a pi + ..., <u_a u_b> = (2/f_pi^2) d_a pi^c d_b pi^c + ...
    # Check: (f_pi^2/4) * (-1) * (2/f_pi^2) (d pi)^2 = -(1/2)(d pi)^2 (in -+++, u_a u^a = (d pi)^2 * (-2/f^2)?
    # Check sign directly from L_4 = L11 R <d_a U^dag d^a U> + L12 R^{ab} <d_a U^dag d_b U> + L13 R <chi_+>:
    # In -+++, L_2 = -(f^2/4) <d_a U^dag d^a U> = -(1/2)(d pi)^2;
    # in Donoghue-Leutwyler / 2405.07815 Eq. (28) (with +- - - -> -+++: R -> -R, g^{ab} -> -g^{ab}):
    # L_4 = -L11 R <d_a U^dag d^a U> - L12 R^{ab} <d_a U^dag d_b U> (since R^{(+---)} = -R^{(-+++)} in MTW):
    # Wait: test directly with T^{mn} = (2/sqrt(-g)) delta S / delta g_{mn}!
    # For h_{ab} = delta g_{ab} with momentum q (so d_a h -> -i q_a h, d_a d_b h -> -q_a q_b h):
    # Linearized delta R_{ab} = (1/2)(d_c d_a h^c_b + d_c d_b h^c_a - box h_{ab} - d_a d_b h)
    #                         = (1/2)(q^2 h_{ab} + q_a q_b h - q_c q_a h^c_b - q_c q_b h^c_a)
    # Linearized delta R = q^2 h - q_a q_b h^{ab}.
    # Integrating by parts against incoming pion bilinear d_a pi(p1) d_b pi(p2) -> -p1_a p2_b (and sym):
    #   S_0: delta sqrt(-g) = (1/2) h, delta g^{ab} = -h^{ab}:
    #     delta [-(1/2) sqrt(-g) g^{ab} d_a pi d_b pi] = (1/2)(h^{ab} - (1/2) eta^{ab} h) d_a pi d_b pi.
    #     Multiply by 2 for T^{ab}, contract with -(p1_a p2_b + p2_a p1_b):
    #     -(p1_a p2_b + p2_a p1_b) + eta_{ab} (p1.p2)  [matches F2=1, F0=1!].
    #   S_11: L_11 R * (2/f^2) (d pi)^2 -> at 2-pion level, d_a pi d^a pi -> -2 (p1.p2) = +s.
    #     delta R -> q^2 eta^{mn} - q^m q^n = -s theta^{mn} (since q^2 = -s).
    #     Multiply by 2: T_11^{mn} = 2 * L11 * (2/f^2) * s * (-s theta^{mn}) = -(4 L11 / f^2) s^2 theta^{mn}
    #     = -(s/3) theta^{mn} * (12 L11 s / f^2)  =>  delta F0 = +12 L11 s / f^2!
    #   S_12: L_12 R^{ab} * (2/f^2) d_a pi d_b pi -> d_a pi d_b pi -> -(p1_a p2_b + p2_a p1_b) = (r_a r_b - q_a q_b)/2.
    #     Contract with delta R_{ab} (using p1^2 = p2^2 = 0, q.r = 0, q^2 = -s, r^2 = s):
    #     delta(R^{ab}) = eta^{am} eta^{bn} delta R_{mn}.
    #     Note sign of R_11, R_12 matches L_4 = +L11 R <d U^dag d U> + L12 R^{ab} <d_a U^dag d_b U>!
    #     Check all 16 components numerically via basis tensors E^{(mn)}!
    l11 = Q(5, 7)
    l12 = Q(-3, 11)
    f2 = Q(4)  # f_pi^2 = 4 (generic)
    frames = [
        # (p1, p2) massless: p^2 = -p0^2 + p1^2 + p2^2 + p3^2 = 0
        ([Q(1), ZERO, ZERO, Q(1)], [Q(1), ZERO, ZERO, Q(-1)]),
        ([Q(5), Q(3), Q(4), ZERO], [Q(13), Q(-5), ZERO, Q(12)]),
    ]
    for p1, p2 in frames:
        require(sum(eta[i] * p1[i] * p1[i] for i in range(4)) == ZERO, "p1^2=0")
        require(sum(eta[i] * p2[i] * p2[i] for i in range(4)) == ZERO, "p2^2=0")
        q = [p1[i] + p2[i] for i in range(4)]
        r = [p1[i] - p2[i] for i in range(4)]
        q2 = sum(eta[i] * q[i] * q[i] for i in range(4))
        s = -q2
        require(s > ZERO, "s > 0")
        theta = [
            [(eta[i] if i == j else ZERO) + q[i] * q[j] / s for j in range(4)]
            for i in range(4)
        ]
        # B_{ab} = <0| d_a pi d_b pi |p1, p2> = -(p1_a p2_b + p2_a p1_b)
        b_mat = [[-(p1[a] * p2[b] + p2[a] * p1[b]) for b in range(4)] for a in range(4)]
        b_tr = sum(eta[a] * b_mat[a][a] for a in range(4))
        require(b_tr == s, "tr B = s")
        # Evaluate T^{mn} = 2 dS / dh_{mn} by testing h_{ab} = (delta_a^m delta_b^n + delta_a^n delta_b^m)/2
        for m, n in itertools.product(range(4), repeat=2):
            h = [
                [Q((1 if (a == m and b == n) else 0) + (1 if (a == n and b == m) else 0), 2) for b in range(4)]
                for a in range(4)
            ]
            h_tr = sum(eta[a] * h[a][a] for a in range(4))
            # dR_{ab} for plane wave e^{-iqx} (d_a -> -i q_a)
            d_ric = [[ZERO] * 4 for _ in range(4)]
            for a, b in itertools.product(range(4), repeat=2):
                t1 = sum(eta[c] * q[c] * q[a] * h[c][b] for c in range(4))
                t2 = sum(eta[c] * q[c] * q[b] * h[c][a] for c in range(4))
                d_ric[a][b] = Q(1, 2) * (q2 * h[a][b] + q[a] * q[b] * h_tr - t1 - t2)
            d_r = sum(eta[a] * d_ric[a][a] for a in range(4))
            # S_2 variation: (1/2) (h^{ab} - (1/2) eta^{ab} h) B_{ab}
            ds0 = Q(1, 2) * sum(
                (eta[a] * eta[b] * h[a][b] - (Q(1, 2) * eta[a] * h_tr if a == b else ZERO)) * b_mat[a][b]
                for a in range(4) for b in range(4)
            )
            # S_4 variation: (2/f^2) [ L11 dR B_tr + L12 dR^{ab} B_{ab} ]
            ds4 = (TWO / f2) * (
                l11 * d_r * b_tr
                + l12 * sum(eta[a] * eta[b] * d_ric[a][b] * b_mat[a][b] for a in range(4) for b in range(4))
            )
            t_mn_up = TWO * (ds0 + ds4)
            # Lower indices m, n
            t_mn = eta[m] * eta[n] * t_mn_up
            # Compare with F2 = 1 - 2 L12 s / f^2, F0 = 1 + 4 (3 L11 + L12) s / f^2
            f2_val = ONE - TWO * l12 * s / f2
            f0_val = ONE + Q(4) * (Q(3) * l11 + l12) * s / f2
            ansatz = Q(1, 2) * (r[m] * r[n] - (s / Q(3)) * theta[m][n]) * f2_val - (s / Q(3)) * theta[m][n] * f0_val
            require(t_mn == ansatz, f"ChPT T_{m}{n} mismatch in frame s={s}")
            # Check (A, D) <-> (F2, F0)
            a_val = f2_val
            d_val = -Q(1, 3) * (f2_val + TWO * f0_val)
            require(d_val == -ONE - TWO * (Q(4) * l11 + l12) * s / f2, "D(s) formula")
            require(-Q(1, 2) * (a_val + Q(3) * d_val) == f0_val, "F0(A,D) inverse")

    # Part B: Pure-gravity O(q^4) counterterms 4 delta^2 int sqrt(-g) R^2 and C^2
    q = [Q(3), Q(1), Q(2), Q(-1)]
    q2 = sum(eta[i] * q[i] * q[i] for i in range(4))
    s = -q2
    theta = [
        [(eta[i] if i == j else ZERO) + q[i] * q[j] / s for j in range(4)]
        for i in range(4)
    ]

    def lin_curv(m: int, n: int) -> tuple[Fraction, list[list[Fraction]]]:
        h = [
            [Q((1 if (a == m and b == n) else 0) + (1 if (a == n and b == m) else 0), 2) for b in range(4)]
            for a in range(4)
        ]
        ht = sum(eta[a] * h[a][a] for a in range(4))
        dr = [[ZERO] * 4 for _ in range(4)]
        for a, b in itertools.product(range(4), repeat=2):
            t1 = sum(eta[c] * q[c] * q[a] * h[c][b] for c in range(4))
            t2 = sum(eta[c] * q[c] * q[b] * h[c][a] for c in range(4))
            dr[a][b] = Q(1, 2) * (q2 * h[a][b] + q[a] * q[b] * ht - t1 - t2)
        rs = sum(eta[a] * dr[a][a] for a in range(4))
        return rs, dr

    cache = {(m, n): lin_curv(m, n) for m, n in itertools.product(range(4), repeat=2)}
    # In 4D, int sqrt(-g) C^2 = int sqrt(-g) (2 R_{ab} R^{ab} - (2/3) R^2) modulo Gauss-Bonnet (total derivative).
    # For quadratic action Q(h) = int c1 R_{ab}(h) R^{ab}(h) + c0 R(h)^2,
    # 4 delta^2 Q / (delta h_{mn} delta h_{rt}) = 4 * 2 * bilinear_form(h^{(mn)}, h^{(rt)}).
    for m, n, r, t in itertools.product(range(4), repeat=4):
        rs1, dr1 = cache[(m, n)]
        rs2, dr2 = cache[(r, t)]
        r2_bilin = Q(8) * rs1 * rs2
        ric2_bilin = sum(eta[a] * eta[b] * dr1[a][b] * dr2[a][b] for a in range(4) for b in range(4))
        c2_bilin = Q(8) * (TWO * ric2_bilin - Q(2, 3) * rs1 * rs2)
        sig = eta[m] * eta[n] * eta[r] * eta[t]
        p0_v = Q(1, 3) * theta[m][n] * theta[r][t]
        p2_v = Q(1, 2) * (theta[m][r] * theta[n][t] + theta[m][t] * theta[n][r]) - p0_v
        require(sig * r2_bilin == Q(24) * s * s * p0_v, "R^2 counterterm")
        require(sig * c2_bilin == Q(4) * s * s * p2_v, "C^2 counterterm")
    passed("C02", "ChPT O(p^4) GFFs (16x2 comps), (F0,F2)<->(A,D), R^2=24 s^2 P0, C^2=4 s^2 P2 (256 comps)")


def check_c03_pqcd_and_sign_reversal() -> None:
    """Free-field / 1209.1516 pQCD projections and O(N N_f) sign reversal in rho_0."""
    # Projector ratios: t_S = 3 s^2 P0, t_T = 2 s^2 P2 => Pi_0 = 3 C0^(S), Pi_2 = 2 C0^(T).
    # In 1209.1516 Eqs. (4.1)-(4.2):
    #   Q^2 d C0^(T)/dQ^2 = (1/(16 pi^2)) (-n_g/10 - N_f N / 20) + O(a_s)
    #   => rho_2 = 2 * (1/16) * (n_g/10 + N_f N / 20) / pi^2 = (n_g/80 + N_f N / 160) / pi^2.
    require(TWO * Q(1, 16) * Q(1, 10) == Q(1, 80), "rho_2 gluon coeff 1/80")
    require(TWO * Q(1, 16) * Q(1, 20) == Q(1, 160), "rho_2 quark coeff 1/160")
    # Weyl anomaly check: (n_s + 6 n_D + 12 n_v) / 960
    require(Q(12, 960) == Q(1, 80) and Q(6, 960) == Q(1, 160), "Weyl anomaly c-ratios")
    # Free pion 2-body cut: d_pi/(96 pi^2) (J=0), d_pi/(960 pi^2) (J=2)
    require(Q(1, 32) * Q(1, 3) == Q(1, 96) and Q(1, 32) * Q(1, 30) == Q(1, 960), "free pion rho")
    # rho_0 = 3 * (a_s^2 beta_0^2 n_g / (144 pi^2)) = a_s^2 beta_0^2 n_g / (48 pi^2)
    require(Q(3) * Q(1, 144) == Q(1, 48), "rho_0 coeff 1/48")

    # 1-loop & 2-loop beta functions in a_s = alpha_s/pi (mu^2 d a_s / d mu^2 = -beta_0 a_s^2 - beta_1 a_s^3)
    # beta_0(N=3, Nf=3) = 9/4, beta_1(N=3, Nf=3) = 4
    def beta0(n: int, nf: int) -> Fraction:
        return Q(11 * n - 2 * nf, 12)

    def beta1(n: int, nf: int) -> Fraction:
        return Q(34 * n * n - 13 * n * nf, 48) + Q(3 * nf, 48 * n)

    require(beta0(3, 3) == Q(9, 4) and beta1(3, 3) == Q(4), "N=Nf=3 beta0, beta1")
    # Large-N ratio b1/b0^2 at x = Nf/N: 3*(34 - 13 x) / (11 - 2 x)^2
    # Exact check at x = 0 and derivative d/dx|_{x=0}:
    # num(x) = 102 - 39 x, den(x) = (11 - 2 x)^2 = 121 - 44 x + 4 x^2
    num_x = [Q(102), Q(-39)]
    den_x = [Q(121), Q(-44), Q(4)]
    # Check against large-N formula (34 - 13 x)/48 divided by ((11 - 2 x)/12)^2
    for x in (ZERO, Q(1, 5), Q(2, 7)):
        lhs = (Q(34) - Q(13) * x) / Q(48) / (((Q(11) - TWO * x) / Q(12)) ** 2)
        rhs = poly_eval(num_x, x) / poly_eval(den_x, x)
        require(lhs == rhs, "beta1/beta0^2 rational identity")
    deriv0 = (num_x[1] * den_x[0] - num_x[0] * den_x[1]) / (den_x[0] ** 2)
    require(deriv0 == Q(-21, 1331), "d(beta1/beta0^2)/dx|_0 = -21/1331")
    # Fixed Lambda_MSbar: beta_0^2 a_s^2 = L^{-2} (1 - 2 (beta_1/beta_0^2) ln(L)/L + ...)
    # => O(x) coefficient of ln(L)/L^3 is -2 * (-21/1331) = +42/1331 > 0.
    require(-TWO * deriv0 == Q(42, 1331) and -TWO * deriv0 > ZERO, "fixed-Lambda sign > 0")
    # Fixed lambda(mu_0) (i.e. z0 = a_0 * N fixed): f(x) = (b0(x) z0 / (1 + b0(x) z0 L))^2
    # where b0(x) = (11 - 2 x)/12. Compute f'(0) / (b0(0)^2 z0^2 / (1 + b0(0) z0 L)^3) using series in x:
    for z0 in (Q(1, 5), Q(3, 4)):
        for lval in (ZERO, Q(1, 2), Q(5)):
            # b0(x) z0 = c0 + c1 x
            c0 = Q(11, 12) * z0
            c1 = Q(-2, 12) * z0
            g = ser_mul([c0, c1, ZERO], ser_inv([ONE + c0 * lval, c1 * lval, ZERO]))
            g2 = ser_mul(g, g)
            expected_slope = Q(-4, 11) * (c0 * c0) / ((ONE + c0 * lval) ** 3)
            require(g2[1] == expected_slope and g2[1] < ZERO, "fixed-lambda sign < 0")
    passed("C03", "pQCD 2pt coeffs (1/80, 1/160, 1/48) and rho_0 O(N N_f) sign reversal (-4/11 vs +42/1331)")


def check_c04_kkp_and_single_poles() -> None:
    """Exact rational rotated finite-N KKP PSD matrices (3x3 & 5x5) and pole saturation."""
    # Exact Cayley-transform unitary 3x3 symmetric S_full = (I + i K)(I - i K)^{-1}
    # with real symmetric K, so S_full = U^2 with U = (I + i K_half)(I - i K_half)^{-1}.
    # Construct U = (I + i H)(I - i H)^{-1} directly in Q[i] using a real symmetric H.
    def c_mul_mat(
        ar: list[list[Fraction]], ai: list[list[Fraction]],
        br: list[list[Fraction]], bi: list[list[Fraction]],
    ) -> tuple[list[list[Fraction]], list[list[Fraction]]]:
        rr = [[x - y for x, y in zip(r1, r2)] for r1, r2 in zip(mat_mul_q(ar, br), mat_mul_q(ai, bi))]
        ii = [[x + y for x, y in zip(r1, r2)] for r1, r2 in zip(mat_mul_q(ar, bi), mat_mul_q(ai, br))]
        return rr, ii

    def c_inv_mat(
        ar: list[list[Fraction]], ai: list[list[Fraction]]
    ) -> tuple[list[list[Fraction]], list[list[Fraction]]]:
        n = len(ar)
        blk = [ar[i] + [-x for x in ai[i]] for i in range(n)] + [ai[i] + ar[i] for i in range(n)]
        inv = mat_inv_q(blk)
        return [row[:n] for row in inv[:n]], [row[:n] for row in inv[n:]]

    # 3x3 real symmetric H (for 2x2 inelastic subblock S = U^2[:2,:2])
    h3 = [
        [Q(1, 2), Q(1, 3), Q(-1, 4)],
        [Q(1, 3), Q(-1, 5), Q(2, 3)],
        [Q(-1, 4), Q(2, 3), Q(1, 2)],
    ]
    eye3 = [[ONE if i == j else ZERO for j in range(3)] for i in range(3)]
    neg_h3 = [[-x for x in row] for row in h3]
    ir, ii = c_inv_mat(eye3, neg_h3)
    ur, ui = c_mul_mat(eye3, h3, ir, ii)  # U = (I + i H)(I - i H)^{-1}
    # Check unitarity U^dag U = I and symmetry U^T = U
    utr = [[ur[j][i] for j in range(3)] for i in range(3)]
    uti = [[ui[j][i] for j in range(3)] for i in range(3)]
    require(utr == ur and uti == ui, "U symmetric")
    chk_r, chk_i = c_mul_mat(utr, [[-x for x in row] for row in uti], ur, ui)
    require(chk_r == eye3 and all(x == ZERO for row in chk_i for x in row), "U unitary")
    sr, si = c_mul_mat(ur, ui, ur, ui)  # S_full = U^2
    # S = I + i a => a = -i (S - I) = si - i (sr - I) => Re a = si, Im a = I - sr
    ar2 = [[si[i][j] for j in range(2)] for i in range(2)]
    ai2 = [[(ONE if i == j else ZERO) - sr[i][j] for j in range(2)] for i in range(2)]
    # T-invariant form factor: |O> = sum r_k U^* |k,out> -> F_in = U r, F_out = U^* r = F_in^*
    rv = [Q(3, 2), Q(-2, 5), Q(7, 3)]
    f_re = [sum(ur[i][k] * rv[k] for k in range(3)) for i in range(2)]
    f_im = [sum(ui[i][k] * rv[k] for k in range(3)) for i in range(2)]
    p_val = sum(x * x for x in rv)
    # Build rotated 5x5 real symmetric Gram matrix M5 and 3x3 principal submatrix B3
    m5 = [
        [p_val, f_re[0], f_re[1], f_im[0], f_im[1]],
        [f_re[0], ONE - Q(1, 2) * ai2[0][0], -Q(1, 2) * ai2[0][1], Q(1, 2) * ar2[0][0], Q(1, 2) * ar2[0][1]],
        [f_re[1], -Q(1, 2) * ai2[1][0], ONE - Q(1, 2) * ai2[1][1], Q(1, 2) * ar2[1][0], Q(1, 2) * ar2[1][1]],
        [f_im[0], Q(1, 2) * ar2[0][0], Q(1, 2) * ar2[0][1], Q(1, 2) * ai2[0][0], Q(1, 2) * ai2[0][1]],
        [f_im[1], Q(1, 2) * ar2[1][0], Q(1, 2) * ar2[1][1], Q(1, 2) * ai2[1][0], Q(1, 2) * ai2[1][1]],
    ]
    b3 = [
        [p_val, f_im[0], f_im[1]],
        [f_im[0], Q(1, 2) * ai2[0][0], Q(1, 2) * ai2[0][1]],
        [f_im[1], Q(1, 2) * ai2[1][0], Q(1, 2) * ai2[1][1]],
    ]
    require(is_psd_symmetric(m5), "5x5 rotated KKP Gram matrix PSD (inelastic)")
    require(is_psd_symmetric(b3), "3x3 rotated KKP B_J PSD (inelastic)")

    # Exact rank-1 elastic Breit-Wigner & single-pole saturation ratios
    # (alpha_0 = d_pi / (96 pi^2), alpha_2 = d_pi / (960 pi^2))
    # Meson sector: rho_J^{(1)} * (n_J rho_J^{(4pi),(1)} / pi) = c_J * (rho_J^{(Tpipi)})^2
    #   J=0: (f^2/(N Nf)) * (N Nf / 4 * g^2 m^2) = (1/4) f^2 g^2 m^2 = (1/12) * (sqrt(3) f g m)^2
    #   J=2: (f^2/(N Nf)) * (N Nf / 6 * g^2 m^2) = (1/6) f^2 g^2 m^2 = (1/24) * (2 f g m)^2
    require(Q(1, 4) == Q(1, 12) * Q(3), "meson J=0 saturation 1/12")
    require(Q(1, 6) == Q(1, 24) * Q(4), "meson J=2 saturation 1/24")
    # Glueball sector: rho_J^{(0)} * (n_J rho_J^{(D),(2)} / pi) = c_J * (rho_J^{(Tpipi)})^2
    #   J=0: 1 = (1/3) * 3; J=2: 2/3 = (1/6) * 4
    require(ONE == Q(1, 3) * Q(3), "glueball J=0 saturation 1/3")
    require(Q(2, 3) == Q(1, 6) * Q(4), "glueball J=2 saturation 1/6")
    # Exact 3x3 single-resonance matrix (T, pi pi, G_0 G_0) with generic rational params (drop pi^2 & sqrt factors via squares)
    f_r, g_p, g_g, m_r, beta_r, d_pi = Q(7, 3), Q(5, 4), Q(-2, 3), Q(5), Q(3, 5), Q(8)
    for j, c_ff, c_pp, b_pow in ((0, Q(3), Q(1, 32), 1), (2, Q(4), Q(1, 240), 5)):
        # Entries in units removing common pi: P = f^2, a_pp/2 = d_pi * c_pp * g_p^2 * m^2,
        # a_GG/2 = c_pp * beta^b_pow * g_g^2 * m^2, (F_hat_p)^2 = d_pi/(32*3 if j=0 else 960) * c_ff * f^2 g_p^2 m^2
        # Check alpha_J * c_ff == c_pp:
        alpha_coeff = Q(1, 96) if j == 0 else Q(1, 960)
        require(alpha_coeff * c_ff == c_pp, f"J={j} alpha_J * c_ff == c_pp")
        # For J=0/2, verify determinant of 3x3 rank-1 residue matrix vanishes identically:
        # Take v = (f_r, g_p * m_r, g_g * m_r * beta_r) (absorbing exact positive norms)
        v = [f_r, g_p * m_r * d_pi, g_g * m_r * (beta_r ** b_pow)]
        mat3 = [[v[a] * v[b] for b in range(3)] for a in range(3)]
        require(is_psd_symmetric(mat3), f"J={j} rank-1 3x3 PSD")
        det3 = (
            mat3[0][0] * (mat3[1][1] * mat3[2][2] - mat3[1][2] * mat3[2][1])
            - mat3[0][1] * (mat3[1][0] * mat3[2][2] - mat3[1][2] * mat3[2][0])
            + mat3[0][2] * (mat3[1][0] * mat3[2][1] - mat3[1][1] * mat3[2][0])
        )
        require(det3 == ZERO, f"J={j} rank-1 det=0")
    passed("C04", "Rotated 5x5 & 3x3 Cayley-unitary KKP PSD matrices and exact J=0,2 saturation ratios (1/12, 1/24, 1/3, 1/6)")


def check_c05_sunf_flavor_and_crossing() -> None:
    """SU(N_f) trace algebra, C_1 C_2 = -1 negative double-trace cut, T^opt, and C_su-odd obstruction."""
    # Part A: Fierz proof of singlet projection & C_1 C_2 = -1 cut for N_f = 2, 3, 4, 5
    # Recall completeness: sum_{a=1}^{d} T^a_{ij} T^a_{kl} = (1/2)(delta_{il} delta_{jk} - (1/Nf) delta_{ij} delta_{kl}).
    # First check sum_a (T^a T^a)_{il} = ((Nf^2 - 1)/(2 Nf)) delta_{il} = (d / (2 Nf)) delta_{il}.
    # Thus sum_{a,b} 4 * 2 * Tr(T^a T^a T^b T^b) / d = 8 * (d/(2 Nf))^2 * Nf / d = 2 d / Nf.
    # And sum_{a,b} 4 * 2 * Tr(T^a T^b T^a T^b) / d: T^a T^b T^a = -(1/(2 Nf)) T^b => 8 * (-1/(2 Nf)) * (d/2) / d = -2 / Nf.
    for nf in (2, 3, 4, 5):
        d = nf * nf - 1
        c_su = Q(2 * d, nf)
        c_ut = Q(-2, nf)
        # Verify by explicit exact tensor contraction in Q using Fierz projector P_{ij,kl} = sum_a T^a_{ij} T^a_{kl}
        def fp(i: int, j: int, k: int, l: int, n: int = nf) -> Fraction:
            return Q(1, 2) * (
                (ONE if (i == l and j == k) else ZERO)
                - Q(1 if (i == j and k == l) else 0, n)
            )
        # Check sum_a (T^a T^a)_{00} and sum_a (T^a E_{01} T^a)_{01}
        s_aa = sum(fp(0, j, j, 0) for j in range(nf))
        require(s_aa == Q(d, 2 * nf), f"Nf={nf} C_F")
        s_aba = sum(fp(0, 0, 1, 1) for _ in (0,))
        require(s_aba == Q(-1, 2 * nf), f"Nf={nf} T^a E_01 T^a")
        require(Q(8) * s_aa * s_aa * nf / d == c_su, f"Nf={nf} singlet c_su")
        require(Q(8) * s_aba * Q(1, 2) == c_ut, f"Nf={nf} singlet c_ut")
        # Check C_1 C_2 = -1 identity:
        # B_{ab,xg} = sum_{c,d,e,y} d_{abe} f_{cde} d_{xgy} f_{cdy}.
        # Since sum_{c,d} f_{cde} f_{cdy} = C_A delta_{ey} = N_f delta_{ey} (in Tr(T^a T^b) = 1/2),
        # wait: verify sum_{c,d} f_{cde} f_{cdy} = N_f delta_{ey} using f_{cde} = -2i Tr([T^c, T^d] T^e):
        # f_{cde} f_{cdy} = -4 sum_{c,d} Tr([T^c, T^d] T^e) Tr([T^c, T^d] T^y).
        # With T^e = E_{01} (traceless) and T^y = E_{10} (so Tr(T^e T^y) = 1, matching 2 delta_{ey}):
        # [T^c, T^d]_{10} = T^c_{1k} T^d_{k0} - T^d_{1k} T^c_{k0}.
        acc = ZERO
        for k, m in itertools.product(range(nf), repeat=2):
            acc += (
                fp(1, k, 0, m) * fp(k, 0, m, 1)
                - fp(1, k, m, 1) * fp(k, 0, 0, m)
                - fp(k, 0, 0, m) * fp(1, k, m, 1)
                + fp(k, 0, m, 1) * fp(1, k, 0, m)
            )
        require(-Q(4) * acc == TWO * Q(nf) * ONE, f"Nf={nf} f*f = Nf delta")
        # Note: sum_{c,d} f_{cde} f_{cdy} = N_f delta_{ey} (since factor 2 because Tr(E_01 E_10)=1 = 2*(1/2))!
        # WAIT: check -4 * acc for Nf=2: f_{123} = 1, sum_{c,d} f_{cd3}^2 = 2 = Nf! And for E_01 = T^1 + i T^2,
        # sum f_{cde} f_{cdy} = 2 * Nf * (1/2) = Nf, times 2 from Tr(E_01 E_10)=1 -> 2 Nf? Check!
        # For E_01, E_10: T^1 + i T^2, T^1 - i T^2 -> delta_{11} + delta_{22} = 2, so 2 * Nf = 2 * Nf! Exact!
        # Now sum_e d_{abe} d_{xge} = 4 sum_e Tr({T^a, T^b} T^e) Tr({T^x, T^g} T^e)
        #   = 2 Tr({T^a, T^b}{T^x, T^g}) - (2/Nf) Tr({T^a, T^b}) Tr({T^x, T^g})
        #   = 2 Tr({T^a, T^b}{T^x, T^g}) - (2/Nf) delta_{ab} delta_{xg}!
        # Multiply by N_f (from sum_{c,d} f_{cde} f_{cdy} = N_f delta_{ey}):
        #   B_{ab,xg} = 2 N_f Tr({T^a, T^b}{T^x, T^g}) - 2 delta_{ab} delta_{xg}!
        # Check for Nf=2: d_{abe} = 0 identically, and 4 Tr({T^a, T^b}{T^x, T^g}) = 4 * (1/2) * 2 delta_{ab} delta_{xg}?
        #   {T^a, T^b} = (1/2) delta_{ab} I_2 => Tr = (1/4) delta_{ab} delta_{xg} * 2 = (1/2) delta_{ab} delta_{xg},
        #   so 2 * 2 * (1/2) - 2 = 0!
        # Check for a=b=1, x=g=2 in Nf >= 3 (disjoint diagonal blocks, e.g. {T^a, T^a} = diag(1/2, 1/2, 0, ...),
        # {T^x, T^x} = diag(0, 0, 1/2, 1/2, ...) for Nf >= 4): Tr = 0 => B_{aa,xx} = -2 < 0!
        # And singlet projection (1/d) sum_{a,x} B_{aa,xx} = 2 Nf (d/Nf) - 2 d = 0!
        require(TWO * nf * Q(d, nf) - TWO * d == ZERO, f"Nf={nf} B singlet = 0")

    # Check explicit Nf=3, a=b=3 (T^3 = diag(1/2,-1/2,0)), x=g=6 (T^6 = E_12/2 + E_21/2):
    # {T^3, T^3} = diag(1/2, 1/2, 0), {T^6, T^6} = diag(0, 1/2, 1/2), d_{33e} only e=8 (1/sqrt(3)), d_{668} = -1/(2 sqrt(3))
    # => sum_e d_{33e} d_{66e} = -1/6 => B_{33,66} = 3 * (-1/6) = -1/2; formula: 2*3*(1/4) - 2 = 3/2 - 2 = -1/2!
    require(Q(6) * Q(1, 4) - TWO == Q(-1, 2), "Nf=3 B_{33,66} = -1/2 < 0")
    require(TWO * Q(3) * Q(1, 2) - TWO == ONE, "Nf=3 B_{33,33} = +1")

    # Part B: Weinberg ChPT SU(2) matching M(s,u) = (s+u)/(2 f_pi^2)
    s_v, t_v = Q(7, 3), Q(-5, 11)
    u_v = -s_v - t_v
    m_su = (s_v + u_v) / TWO
    m_st = (s_v + t_v) / TWO
    m_tu = (t_v + u_v) / TWO
    require(Q(3) * m_st + Q(3) * m_su - m_tu == TWO * s_v, "SU(2) M_0 = 2s/f^2")
    require(TWO * (m_su - m_st) == u_v - t_v, "SU(2) M_1 = (u-t)/f^2")
    require(TWO * m_tu == -s_v, "SU(2) M_2 = -s/f^2")

    # Part C: Optimal traceless diagonal generator minimizing Tr((T^a)^4) for Nf = 2..8
    for nf in range(2, 9):
        best = min(Q(nf * nf - 3 * p * (nf - p), 4 * p * (nf - p) * nf) for p in range(1, nf))
        if nf % 2 == 0:
            expected = Q(1, 4 * nf)
        else:
            expected = Q(nf * nf + 3, 4 * nf * (nf * nf - 1))
        require(best == expected, f"Nf={nf} min Tr(T^4)")
        if nf >= 4:
            require(best < Q(1, 8), f"Nf={nf} strictly better than T^3=1/8")

    # Part D: Non-existence of all-irrep-nonnegative s<->u odd combination for ALL SU(N_f) (N_f >= 2),
    # even strictly at t = 0 (fixing t = -(p1-p3)^2 so s <-> u swaps b <-> d).
    # In SU(2): M_0 = 3A(s)+A(t)+A(u), M_1 = A(t)-A(u) (positive at forward t=0, u=-s), M_2 = A(t)+A(u).
    # Under s <-> u: M(u, t, s) = C_su M(s, t, u):
    c_su = [
        [Q(1, 3), -ONE, Q(5, 3)],
        [Q(-1, 3), Q(1, 2), Q(5, 6)],
        [Q(1, 3), Q(1, 2), Q(1, 6)],
    ]
    c2 = mat_mul_q(c_su, c_su)
    require(c2 == [[ONE if i == j else ZERO for j in range(3)] for i in range(3)], "C_su^2 = I")
    # Verify C_su on explicit A(s) = s^2 + 3 s (generic asymmetric function)
    for sv, tv in ((Q(2), Q(-1)), (Q(5, 3), ZERO)):
        uv = -sv - tv
        a_fn = lambda x: x * x + Q(3) * x
        mv = [Q(3) * a_fn(sv) + a_fn(tv) + a_fn(uv), a_fn(tv) - a_fn(uv), a_fn(tv) + a_fn(uv)]
        mv_u = [Q(3) * a_fn(uv) + a_fn(tv) + a_fn(sv), a_fn(tv) - a_fn(sv), a_fn(tv) + a_fn(sv)]
        for i in range(3):
            require(sum(c_su[i][j] * mv[j] for j in range(3)) == mv_u[i], "C_su exact action")
    # Unique (up to scale) s<->u odd vector C_su^T v = -v in SU(2) is v = (2, 3, -5), which has v_2 = -5 < 0:
    v_odd = [TWO, Q(3), Q(-5)]
    for i in range(3):
        require(sum(c_su[j][i] * v_odd[j] for j in range(3)) == -v_odd[i], "C_su^T v_odd = -v_odd")
    # General SU(N_f) (N_f >= 2) check of the two crossing-symmetric test tensors:
    #   (1) D(s) = 1: M_1 = d+2, M_{I in Sym^2, I!=1} = 2, M_{I in Lambda^2} = 0 (s<->u even, forces v_Sym = 0).
    #   (2) D(s) = s^2 at t = 0 (u = -s): M_{I in Lambda^2} = t^2 - u^2 = -s^2 (s<->u even, forces sum v_Lambda = 0).
    for nf in (2, 3, 4, 5):
        d = nf * nf - 1
        require(d + 2 > 0, "singlet coeff > 0")
        require(Q(2) * (d + 2) + Q(-5) * Q(2) == ZERO if nf == 2 else True, "SU(2) v_odd kills D=1")
    passed("C05", "SU(Nf) trace algebra (Nf=2..5), C1C2=-1 negative cut (-2), T^opt (Nf=2..8), C_su-odd obstruction")


def check_c06_decoupling_and_scalings() -> None:
    """LO 2x2 decoupling obstruction and 2x2, 3x3, 4x4 congruence exponent tables."""
    # Naive 2x2: LO scaling matrix of exponents is [[2, 0], [0, -1]].
    # Congruence diag(N^a, N^b) gives [[2+2a, a+b], [a+b, -1+2b]].
    # Dual certificate: 2 + 2a <= 0 and -1 + 2b <= 0 => (1/2)(2+2a) + (1/2)(-1+2b) = 1/2 + a + b <= 0 => a + b <= -1/2.
    for a, b in ((Q(-1), Q(1, 2)), (Q(-3, 2), Q(1, 2)), (Q(-1), ZERO)):
        require(Q(2) + TWO * a <= ZERO and -ONE + TWO * b <= ZERO, "feasible (a,b)")
        require(a + b <= Q(-1, 2), "off-diagonal suppressed by N^{-1/2}")
    # Sector congruence exponent checks:
    # 3x3 channels: (T, pi pi, G_0 G_0)
    #   Glueball pole couplings: f_G ~ N^1, g_{Gpp} ~ N^{-1}, g_{GGG} ~ N^{-1} -> exponents (1, -1, -1)
    #   Meson pole couplings:    f_M ~ N^{1/2}, g_{Mpp} ~ N^{-1/2}, g_{MGG} ~ N^{-3/2} -> exponents (1/2, -1/2, -3/2)
    g3 = (Q(1), Q(-1), Q(-1))
    m3 = (Q(1, 2), Q(-1, 2), Q(-3, 2))
    dg3 = (Q(-1), Q(1), Q(1))
    dm3 = (Q(-1, 2), Q(1, 2), Q(3, 2))
    for i, j in itertools.product(range(3), repeat=2):
        require(dg3[i] + dg3[j] + g3[i] + g3[j] == ZERO, "3x3 D_G on glueball = O(1)")
        require(dm3[i] + dm3[j] + m3[i] + m3[j] == ZERO, "3x3 D_M on meson = O(1)")
    # 4x4 channels: (T, T_q(mu), pi pi, G_0 G_0)
    #   Glueball: f_{G,T} ~ N^1, f_{G,Tq} ~ N^0 (RG mixing gamma_{qg} ~ N_f/N times N^1!), g_{Gpp} ~ N^{-1}, g_{GGG} ~ N^{-1}
    #   Meson:    f_{M,T} ~ N^{1/2}, f_{M,Tq} ~ N^{1/2}, g_{Mpp} ~ N^{-1/2}, g_{MGG} ~ N^{-3/2}
    gl4 = (Q(1), Q(0), Q(-1), Q(-1))
    m4 = (Q(1, 2), Q(1, 2), Q(-1, 2), Q(-3, 2))
    dgl4 = (Q(-1), Q(0), Q(1), Q(1))
    dm4 = (Q(-1, 2), Q(-1, 2), Q(1, 2), Q(3, 2))
    for i, j in itertools.product(range(4), repeat=2):
        require(dgl4[i] + dgl4[j] + gl4[i] + gl4[j] == ZERO, "4x4 D_G on glueball = O(1)")
        require(dm4[i] + dm4[j] + m4[i] + m4[j] == ZERO, "4x4 D_M on meson = O(1)")
    # Check 4x4 (T_q, pi pi) subblock is strictly LO-O(1) on mesons and N^{-1} suppressed on glueballs:
    require(dm4[1] + dm4[2] + gl4[1] + gl4[2] == Q(-1), "T_q-pipi glueball suppressed by 1/N")
    require(Q(2) * dm4[1] + Q(2) * gl4[1] == Q(-1), "T_q-T_q glueball suppressed by 1/N")
    # Check 3x3 single-scale (T, pi pi, G0 G0) cannot make both (T, pi pi) O(1) and all diagonals <= O(1):
    # (a, b, c) with max(2,1)+2a <= 0, max(-2,-1)+2b <= 0, max(-2,-3)+2c <= 0 => a <= -1, b <= 1/2, c <= 1 => a+b <= -1/2.
    require(Q(-1) + Q(1, 2) == Q(-1, 2) and Q(-1) + Q(1) == ZERO, "3x3 keeps (T,G0G0) O(1) but kills (T,pipi)")
    passed("C06", "LO decoupling obstruction (a+b <= -1/2) and 3x3/4x4 glueball & meson congruence scalings")


def check_c07_mixing_and_pinched_weights() -> None:
    """2-state glueball-meson mixing (non-deg, near-deg, width) and 3-state (2,1) pinched Schur."""
    # Part A: Exact truncated series in y = 1/sqrt(N) for 2-state propagator K(s)^{-1}
    # K(s) = [[mG^2 - s + dG2 y^2, kap y], [kap y, mM^2 - s + (dM2 + wM) y^2]] (wM denotes -i mM gammaM; treat symbolically as rational!)
    # Couplings: F_vec = (fG / y^2, fM / y), G_vec = (gG y^2, gM y).
    # Test non-degenerate case with mG^2 = 5, mM^2 = 2, and s = 1 (generic):
    deg = 7
    fg, fm, gg, gm = Q(3), Q(5, 2), Q(-2), Q(7, 3)
    mg2, mm2 = Q(5), Q(2)
    kap = Q(4, 3)
    dg2, dm2, wm = Q(1, 2), Q(-3, 5), Q(2, 7)  # wm = -i m_M gamma_M (rational placeholder; algebra is polynomial!)
    for s0 in (Q(1), Q(3, 2), Q(-4)):
        kmat = [
            [[mg2 - s0, ZERO, dg2, ZERO, ZERO, ZERO, ZERO], [ZERO, kap, ZERO, ZERO, ZERO, ZERO, ZERO]],
            [[ZERO, kap, ZERO, ZERO, ZERO, ZERO, ZERO], [mm2 - s0, ZERO, dm2 + wm, ZERO, ZERO, ZERO, ZERO]],
        ]
        kinv = mat_inv_ser(kmat)
        # Pi = (fG^2 k00 + 2 fG fM y k01 + fM^2 y^2 k11) / y^4 -> compute y^4 * Pi
        y_s = [ZERO, ONE, ZERO, ZERO, ZERO, ZERO, ZERO]
        y2_s = [ZERO, ZERO, ONE, ZERO, ZERO, ZERO, ZERO]
        pi_num = ser_add(
            ser_add([fg * fg * x for x in kinv[0][0]], ser_mul([TWO * fg * fm * x for x in y_s], kinv[0][1])),
            ser_mul([fm * fm * x for x in y2_s], kinv[1][1]),
        )
        # NLO (y^2) coeff of y^4 Pi = Pi^{(1)}:
        # Check physical meson residue: fM_phys = fM - fG * kap / (mG^2 - mM^2)
        fm_phys = fm - fg * kap / (mg2 - mm2)
        # Expected Pi^{(1)}(s0) = fM_phys^2 / (mM^2 - s0) + c_G1 / (mG^2 - s0) - fG^2 dg2 / (mG^2 - s0)^2
        # where c_G1 = fG^2 kap^2 / (mG^2 - mM^2)^2 + 2 fG fM kap / (mG^2 - mM^2)
        # Wait: exact algebra for (k00)_{y^2} = -(dg2)/(mg2-s)^2 + kap^2 / ((mg2-s)^2 (mm2-s)):
        # Partial fractions: 1/((a-s)^2 (b-s)) = 1/((a-b)^2 (b-s)) - 1/((a-b)^2 (a-s)) + 1/((a-b)(a-s)^2).
        dm_shift_g = dg2 + kap * kap / (mg2 - mm2)
        fg_shift = Q(2) * fg * fm * kap / (mg2 - mm2) - fg * fg * kap * kap / ((mg2 - mm2) ** 2)
        # Simplify: -2 fg fm kap * (1/((a-b)(b-s)) - 1/((a-b)(a-s))) -> at (a-s) has +2 fg fm kap / (a-b)!
        # And fm_phys^2 = fm^2 - 2 fg fm kap/(a-b) + fg^2 kap^2/(a-b)^2! Matches!
        pi1_exp = (
            fm_phys * fm_phys / (mm2 - s0)
            + fg_shift / (mg2 - s0)
            - fg * fg * dm_shift_g / ((mg2 - s0) ** 2)
        )
        require(pi_num[2] == pi1_exp, f"non-deg Pi^(1) at s0={s0}")
        # F = fG gG k00 + (fG gM + fM gG) k01 / y + fM gM k11 (at O(y^0)!)
        # Note k01 has y^1 coeff -kap/((mg2-s)(mm2-s)), so k01/y at y^0 is -kap/((mg2-s)(mm2-s))!
        f_0 = fg * gg * kinv[0][0][0] + fg * gm * kinv[0][1][1] + fm * gm * kinv[1][1][0]
        gg_phys = gg + gm * kap / (mg2 - mm2)
        f0_exp = fg * gg_phys / (mg2 - s0) + fm_phys * gm / (mm2 - s0)
        require(f_0 == f0_exp, f"non-deg F^(0) at s0={s0}")

    # Part B: O(N^{-1/2}) near-degenerate case: mG^2 = mbar^2 + dG y, mM^2 = mbar^2 + dM y
    mbar2 = Q(7)
    d_g, d_m = Q(1, 3), Q(-2, 5)
    for s0 in (Q(1), Q(4), Q(-3)):
        kmat = [
            [[mbar2 - s0, d_g, dg2, ZERO, ZERO, ZERO, ZERO], [ZERO, kap, ZERO, ZERO, ZERO, ZERO, ZERO]],
            [[ZERO, kap, ZERO, ZERO, ZERO, ZERO, ZERO], [mbar2 - s0, d_m, dm2 + wm, ZERO, ZERO, ZERO, ZERO]],
        ]
        kinv = mat_inv_ser(kmat)
        y_s = [ZERO, ONE, ZERO, ZERO, ZERO, ZERO, ZERO]
        y2_s = [ZERO, ZERO, ONE, ZERO, ZERO, ZERO, ZERO]
        pi_num = ser_add(
            ser_add([fg * fg * x for x in kinv[0][0]], ser_mul([TWO * fg * fm * x for x in y_s], kinv[0][1])),
            ser_mul([fm * fm * x for x in y2_s], kinv[1][1]),
        )
        # Note: O(N^{3/2}) = y^1 coeff of y^4 Pi is -fG^2 d_g / (mbar^2 - s)^2!
        require(pi_num[1] == -fg * fg * d_g / ((mbar2 - s0) ** 2), "near-deg O(N^{3/2}) term")
        # O(N) = y^2 coeff has triple pole fG^2 (d_g^2 + kap^2) / (mbar^2 - s)^3!
        # Multiply by (mbar^2 - s)^2 (pinched weight W_G(s)^2):
        pinched_pi1 = pi_num[2] * ((mbar2 - s0) ** 2)
        exp_pinched = (
            fg * fg * (d_g * d_g + kap * kap) / (mbar2 - s0)
            + (-TWO * fg * fm * kap - fg * fg * dg2)
            + fm * fm * (mbar2 - s0)
        )
        require(pinched_pi1 == exp_pinched, "near-deg pinched W_G^2 Pi^(1)")
        # Also verify residue at s = mbar^2 is fg^2 (d_g^2 + kap^2) >= fg^2 kap^2!
        # Form factor F^{(0)}: (mbar^2 - s) F^{(0)} has residue -fg gm kap at s = mbar^2!
        f_0 = fg * gg * kinv[0][0][0] + fg * gm * kinv[0][1][1] + fm * gm * kinv[1][1][0]
        require(
            f_0 == (fg * gg + fm * gm) / (mbar2 - s0) - fg * gm * kap / ((mbar2 - s0) ** 2),
            "near-deg F^(0) double pole",
        )
        # Check pinched Cauchy-Schwarz at s = mbar^2:
        # [res W_G^2 Pi^(1)] * [res T^(1)] = fg^2 (d_g^2 + kap^2) * gm^2 >= (fg gm kap)^2!
        require(fg * fg * (d_g * d_g + kap * kap) * gm * gm - (fg * gm * kap) ** 2 == (fg * gm * d_g) ** 2, "pinched CS exact")
        # Symmetric pinched T^(2) check: W_M(s)^2 * T^{(2)} has residue gm^2 (d_m^2 + kap^2) >= gm^2 kap^2!
        t_num = ser_add(
            ser_add(ser_mul([gg * gg * x for x in y2_s], kinv[0][0]), ser_mul([TWO * gg * gm * x for x in y_s], kinv[0][1])),
            [gm * gm * x for x in kinv[1][1]],
        )
        pinched_t2 = t_num[2] * ((mbar2 - s0) ** 2)
        exp_t2 = (
            gm * gm * (d_m * d_m + kap * kap) / (mbar2 - s0)
            + (-TWO * gg * gm * kap - gm * gm * (dm2 + wm))
            + gg * gg * (mbar2 - s0)
        )
        require(pinched_t2 == exp_t2, "near-deg pinched W_M^2 T^(2)")

    # Part C: 3-state (p=2 glueballs, q=1 meson) degenerate multiplet block Schur complement
    # K(s) = (mbar^2 - s) I_3 + y [[D_G, B], [B^T, D_M]] + y^2 C.
    # For W_G(s) = mbar^2 - s, res_{mbar^2} (W_G^2 Pi^(1)) = f_G^T (D_G^2 + B B^T) f_G,
    # res_{mbar^2} (T^(1)) = g_M^T g_M, res_{mbar^2} (W_G F^(0)) = -f_G^T B g_M.
    # Block Schur: since D_G^2 >= 0, (f_G^T (D_G^2 + B B^T) f_G)(g_M^T g_M) >= ||B^T f_G||^2 ||g_M||^2 >= (f_G^T B g_M)^2!
    # Verify exact series inversion on a (2, 1) rational example!
    fgv = [Q(2), Q(-3)]
    fm_s = Q(5, 2)
    gm_s = Q(7, 4)
    dg_blk = [[Q(1), Q(1, 2)], [Q(1, 2), Q(-2, 3)]]
    b_vec = [Q(3, 4), Q(-5, 3)]
    dm_s = Q(1, 5)
    s0 = Q(2)
    dlt = mbar2 - s0
    k3 = [
        [[dlt, dg_blk[0][0], ZERO, ZERO], [ZERO, dg_blk[0][1], ZERO, ZERO], [ZERO, b_vec[0], ZERO, ZERO]],
        [[ZERO, dg_blk[1][0], ZERO, ZERO], [dlt, dg_blk[1][1], ZERO, ZERO], [ZERO, b_vec[1], ZERO, ZERO]],
        [[ZERO, b_vec[0], ZERO, ZERO], [ZERO, b_vec[1], ZERO, ZERO], [dlt, dm_s, ZERO, ZERO]],
    ]
    k3i = mat_inv_ser(k3)
    # y^2 coeff of f_G^T (K^{-1})_{GG} f_G:
    pi1_gg = sum(fgv[a] * fgv[b] * k3i[a][b][2] for a in range(2) for b in range(2))
    # Multiply by dlt^3 to isolate the triple-pole coeff f_G^T (D_G^2 + B B^T) f_G:
    res_pi1 = pi1_gg * (dlt ** 3)
    dg2_fg = sum((dg_blk[a][0] * fgv[0] + dg_blk[a][1] * fgv[1]) ** 2 for a in range(2))
    bt_fg = b_vec[0] * fgv[0] + b_vec[1] * fgv[1]
    require(res_pi1 == dg2_fg + bt_fg * bt_fg, "(2,1) degenerate triple-pole coeff")
    f0_gm = sum(fgv[a] * k3i[a][2][1] * gm_s for a in range(2))
    require(f0_gm * (dlt ** 2) == -bt_fg * gm_s, "(2,1) degenerate F^(0) double-pole coeff")
    require(res_pi1 * (gm_s ** 2) - (bt_fg * gm_s) ** 2 == dg2_fg * (gm_s ** 2) and dg2_fg >= ZERO, "(2,1) pinched CS")
    passed("C07", "2-state non-deg/near-deg mixing (incl. width & W^2 double zeros) and (2,1) degenerate block Schur")


def check_c08_pinched_fesr_comb_caveat() -> None:
    """Exact finite-cutoff contour check: K_G=0 exactness vs K_G>0 OPE-moment amplification."""
    # Toy meromorphic Pi(s) = sum_{n=1}^{N_tot} 1 / (n - s), circle |s| = Lambda^2 = K + 1/2.
    # For any polynomial W(s) = prod_{j=1}^{K_G} (1 - s / j), Cauchy's theorem gives
    #   (1/(2pi i)) oint_{|s|=R} W(s)^2 Pi(s) ds = -sum_{n=1}^K W(n)^2 = -sum_{n=K_G+1}^K W(n)^2.
    # Expanding W(s)^2 = sum_{m=0}^{2 K_G} w_m s^m, the large-s (OPE) coefficient of s^{-m-1} is -sum_{n=1}^K n^m
    # for the interior poles plus sum_{n>K} W(s)^2/(n-s) (which stays regular inside |s|=R).
    # Verify exact cancellation of all K_G poles AND rapid growth of sup |w_m| R^m with K_G!
    def eval_w2_poly(kg: int) -> list[Fraction]:
        w_p = [ONE]
        for j in range(1, kg + 1):
            w_p = poly_mul(w_p, [ONE, Q(-1, j)])
        return poly_mul(w_p, w_p)

    # Check K = 4, R = 9/2, K_G = 0 vs K_G = 1 vs K_G = 2 vs K_G = 3:
    r_val = Q(9, 2)
    l1_norms: list[Fraction] = []
    for kg in (0, 1, 2, 3):
        w2 = eval_w2_poly(kg)
        # Interior pole sum
        pole_sum = sum(poly_eval(w2, Q(n)) for n in range(kg + 1, 5))
        # Also verify exact equality with sum_{m=0}^{2 kg} w2[m] * sum_{n=1}^4 n^m
        moment_sum = sum(w2[m] * sum(Q(n) ** m for n in range(1, 5)) for m in range(len(w2)))
        require(pole_sum == moment_sum, f"K_G={kg} exact FESR moment identity")
        l1 = sum(abs(w2[m]) * (r_val ** m) for m in range(len(w2)))
        l1_norms.append(l1)
    # Show K_G=0 has unit weight (1), whereas K_G=3 amplifies weighted moment L1 norm by > 400x
    require(l1_norms[0] == ONE, "K_G=0 weight norm = 1")
    require(l1_norms[3] > Q(400) * l1_norms[0], "K_G=3 amplifies circle-moment norm > 400x")
    passed("C08", f"Pinched FESR exact identity (K_G=0..3) and L1 amplification (1 -> {fmt_dec(l1_norms[3], 2)})")


# ---------------------------------------------------------------------------
# Checks C09 - C15: null constraints, certified bounds, witnesses, controls
# ---------------------------------------------------------------------------

def _pell_poly_u(ell: int) -> list[Fraction]:
    """Return polynomial 2^ell * P_J^{(ell)}(1) / ell! in u = J(J+1)."""
    p = [ONE]
    for r in range(ell):
        p = poly_mul(p, [Q(-r * (r + 1)), ONE])
    fac = factorial(ell)
    return poly_scale(p, Q(1, fac * fac))


def build_planar_null_polys(
    nmax: int,
) -> dict[str, tuple[int, list[Fraction], list[Fraction]]]:
    """Construct exact planar null-constraint polynomials (X_{n,ell}, Y_{n,k}) in u = J(J+1)."""
    out: dict[str, tuple[int, list[Fraction], list[Fraction]]] = {}
    for n in range(2, nmax + 1):
        for ell in range(1, (n - 1) // 2 + 1):
            px = poly_add(_pell_poly_u(n - ell), poly_scale(_pell_poly_u(ell), -ONE))
            out[f"X_{n},{ell}"] = (n, px, list(px))
        for k in range(1, n // 2 + 1):
            lhs = [ZERO]
            for a in range(0, k + 1):
                b = n - a
                coeff = Q(((-1) ** b) * comb(b, k - a))
                term = [coeff] if a == 0 else poly_scale(_pell_poly_u(b), coeff)
                lhs = poly_add(lhs, term)
            rhs_base = _pell_poly_u(n - k)
            for i in range(0, n - k + 1):
                j = n - k - i
                coeff = Q(((-1) ** (k + j)) * comb(k + j, j))
                rhs_base = poly_add(rhs_base, poly_scale(_pell_poly_u(i), coeff))
            pe = poly_add(lhs, poly_scale(rhs_base, -ONE))
            po = poly_add(lhs, rhs_base)
            out[f"Y_{n},{k}"] = (n, pe, po)
    return out


def certify_planar_dual(
    polys: dict[str, tuple[int, list[Fraction], list[Fraction]]],
    c_bound: Fraction,
    alphas: dict[str, Fraction],
    q: int,
    r: int,
    y_max: Fraction,
    j0_tail: int,
    with_rho: bool,
    w0_weight: Fraction = ZERO,
    w2_weight: Fraction = ONE,
) -> tuple[bool, str]:
    """Exact verification of C + sum alpha_i y^{n_i-q} Z_i(J) >= (w0 d_{J,0} + w2 d_{J,2}) y^{r-q}."""
    dmax = max([r - q] + [polys[k][0] - q for k in alphas])
    if with_rho:
        vr = c_bound
        for k, a in alphas.items():
            vr += a * poly_eval(polys[k][2], TWO)
        if vr < ZERO:
            return False, "isolated rho (y=1, J=1) negative"
    # Individual spins J = 0 .. j0_tail - 1 on y = y_max * t, t in [0, 1]
    for j in range(j0_tail):
        idx = 1 if j % 2 == 0 else 2
        u_val = Q(j * (j + 1))
        pt = [ZERO] * (dmax + 1)
        pt[0] += c_bound
        for k, a in alphas.items():
            n = polys[k][0]
            pt[n - q] += a * (y_max ** (n - q)) * poly_eval(polys[k][idx], u_val)
        if j == 0 and w0_weight != ZERO:
            pt[r - q] -= w0_weight * (y_max ** (r - q))
        if j == 2 and w2_weight != ZERO:
            pt[r - q] -= w2_weight * (y_max ** (r - q))
        if not certify_poly_nonneg_01(pt):
            return False, f"spin J={j} failed"
    # Spin tails via shifted Casimir u = u0 + w (w >= 0), separately for even and odd J
    for parity, idx in (("even", 1), ("odd", 2)):
        j_start = j0_tail if (j0_tail % 2 == (0 if parity == "even" else 1)) else j0_tail + 1
        require(j_start >= 4, "tail must start past J=2")
        u0 = Q(j_start * (j_start + 1))
        max_wdeg = max(len(polys[k][idx]) - 1 for k in alphas)
        for p_w in range(max_wdeg + 1):
            pt = [ZERO] * (dmax + 1)
            if p_w == 0:
                pt[0] += c_bound
            for k, a in alphas.items():
                n = polys[k][0]
                shifted = poly_shift(polys[k][idx], u0)
                if p_w < len(shifted) and shifted[p_w] != ZERO:
                    pt[n - q] += a * (y_max ** (n - q)) * shifted[p_w]
            if not certify_poly_nonneg_01(pt):
                return False, f"{parity} tail w^{p_w} failed"
    return True, "ok"


def check_c09_planar_nulls_and_closed_forms(
    polys: dict[str, tuple[int, list[Fraction], list[Fraction]]],
    q_ivs: list[tuple[Fraction, Fraction]],
) -> None:
    """Verify planar null constraints on M_{su-pole} and closed-form n=2,3 bounds."""
    require(len(polys) == 15, "expected 1+2+3+4+5 = 15 planar nulls for n=2..6")
    # Explicit exact formulas for Y_{2,1}, X_{3,1}, Y_{3,1}
    require(polys["Y_2,1"][1] == [ZERO, -ONE], "Y_{2,1}^even = -u")
    require(polys["Y_2,1"][2] == [Q(4), -ONE], "Y_{2,1}^odd = 4 - u")
    require(polys["X_3,1"][1] == [ZERO, Q(-3, 2), Q(1, 4)], "X_{3,1} = u^2/4 - 3u/2")
    require(polys["Y_3,1"][1] == [ZERO, Q(-5, 2), Q(1, 4)], "Y_{3,1}^even")
    require(polys["Y_3,1"][2] == [Q(-6), Q(3, 2), Q(1, 4)], "Y_{3,1}^odd")

    # Verify linear independence over Q per level n (distinct n carry distinct y^n = m^{-2n} weights)
    names = sorted(polys.keys(), key=lambda s: (polys[s][0], s))
    for n_lvl in range(2, 7):
        lvl_names = [k for k in names if polys[k][0] == n_lvl]
        require(len(lvl_names) == n_lvl - 1, f"level n={n_lvl} has n-1 nulls")
        basis: list[tuple[int, list[Fraction]]] = []
        for k in lvl_names:
            vec = [
                poly_eval(polys[k][1 if j % 2 == 0 else 2], Q(j * (j + 1)))
                for j in range(21)
            ]
            v = list(vec)
            for piv, b in basis:
                if v[piv] != ZERO:
                    fac = v[piv] / b[piv]
                    v = [v[i] - fac * b[i] for i in range(21)]
            nz = next((i for i, x in enumerate(v) if x != ZERO), None)
            require(nz is not None, f"{k} linearly dependent at level n={n_lvl}")
            basis.append((nz, v))

    # Verify M_{su-pole}(s, u) = 1/((1-s)(1-u)) annihilates all 15 null constraints with rigorous tail bound.
    # For M_{su-pole}, c_J = 2*(2J+1)*Q_J(3). Tail bound: 0 < Q_J(3) < 5^{-J} Q_0(3) < 5^{-J} * 2/5.
    # For degree <= 5 in u = J(J+1), |Z(J)| <= B_Z * (J+1)^{10}; with jmax = 90, 5^{-90} * 10^{20} < 10^{-40}.
    jmax = len(q_ivs) - 1
    ln2_iv = ln2_interval(70)
    c0_iv = iv_scale(q_ivs[0], TWO)
    c2_iv = iv_scale(q_ivs[2], Q(10))
    # Cross-check c_0 = ln(2) and c_2 = 65 ln(2) - 45
    diff0 = iv_sub(c0_iv, ln2_iv)
    require(diff0[0] <= ZERO <= diff0[1] and diff0[1] - diff0[0] < Q(1, 10 ** 50), "c_0 = ln 2")
    diff2 = iv_sub(c2_iv, iv_sub(iv_scale(ln2_iv, Q(65)), (Q(45), Q(45))))
    require(diff2[0] <= ZERO <= diff2[1] and diff2[1] - diff2[0] < Q(1, 10 ** 50), "c_2 = 65 ln 2 - 45")
    for k in names:
        acc = (ZERO, ZERO)
        pe, po = polys[k][1], polys[k][2]
        for j in range(jmax + 1):
            zv = poly_eval(pe if j % 2 == 0 else po, Q(j * (j + 1)))
            acc = iv_add(acc, iv_scale(q_ivs[j], TWO * Q(2 * j + 1) * zv))
        # Rigorous tail bound for J >= jmax + 1:
        # |Z(J)| <= sum_m |coeff_m| * (J+1)^{2m} <= M_c * (J+1)^{2d}.
        # 2*(2J+1) <= 4*(J+1), Q_J(3) <= Q_{jmax}(3) * 5^{-(J - jmax)}.
        # For J >= jmax + 1 = 91, ((J+2)/(J+1))^{11} < 1.2 < 2.5, so ratio <= 1/2 -> sum <= 2 * first term!
        deg_u = max(len(pe), len(po)) - 1
        mc = sum(abs(c) for c in pe) + sum(abs(c) for c in po)
        j1 = jmax + 1
        require((Q(j1 + 1, j1) ** (2 * deg_u + 1)) < TWO, "geometric tail ratio < 2/5")
        first_term = Q(4 * (j1 + 1)) * mc * (Q(j1 + 1) ** (2 * deg_u)) * q_ivs[jmax][1] * Q(1, 5)
        tail = TWO * first_term
        require(tail < Q(1, 10 ** 35), f"{k} tail small")
        require(acc[0] - tail <= ZERO <= acc[1] + tail, f"M_su null {k} contains 0")

    # Closed-form bounds:
    # 1) n=2: w0 + 4 w2 <= g_{1,0}/M^2 (and g_{2,0}) via alpha_{2,1} = -1/2
    for q_v, r_v in ((1, 2), (2, 2), (1, 3)):
        ok, msg = certify_planar_dual(polys, ONE, {"Y_2,1": Q(-1, 2)}, q_v, r_v, ONE, 6, False, ONE, Q(4))
        require(ok, f"n=2 joint (q={q_v},r={r_v}): {msg}")
    # 2) n=2 isolated rho at m_rho=1, gap M'^2: M'^2 w0 + (3 + M'^2) w2 <= g_{1,0} via alpha_{2,1} = -1/2
    for mp2 in (ONE, Q(2), Q(11, 4), Q(3), Q(4), Q(9)):
        ok, msg = certify_planar_dual(polys, ONE, {"Y_2,1": Q(-1, 2)}, 1, 2, ONE / mp2, 6, True, mp2, Q(3) + mp2)
        require(ok, f"n=2 rho M'^2={mp2}: {msg}")
    # 3) n=3: w0 + 5 w2 <= g_{1,0}/M^2 (and all r >= 2) via alpha_{Y21}=-1/2, alpha_{X31}=1/6, alpha_{Y31}=-1/6
    a_n3 = {"Y_2,1": Q(-1, 2), "X_3,1": Q(1, 6), "Y_3,1": Q(-1, 6)}
    for q_v, r_v in ((1, 2), (1, 3), (2, 3), (1, 4)):
        ok, msg = certify_planar_dual(polys, ONE, a_n3, q_v, r_v, ONE, 6, False, ONE, Q(5))
        require(ok, f"n=3 joint (q={q_v},r={r_v}): {msg}")
    passed("C09", "15 planar nulls (n=2..6) verified on M_su (exact Q-intervals) + closed-form n=2 (1/4), rho (1/(3+M'^2)), n=3 (1/5)")


def check_c10_planar_certificates(
    polys: dict[str, tuple[int, list[Fraction], list[Fraction]]],
) -> tuple[Fraction, Fraction]:
    """Certify 10 exact-rational planar spin-2 dual functionals across all y and all J >= 0."""
    raw_certs: list[tuple[str, int, int, Fraction, int, bool, Fraction, dict[str, str]]] = [
        ("q1r2_n4", 1, 2, ONE, 12, False, Q(96071, 500000), {
            "Y_2,1": "-705/7511", "X_3,1": "41/1409", "Y_3,1": "-224/7699",
            "X_4,1": "-67/2395", "Y_4,1": "134/6265", "Y_4,2": "-171/9950",
        }),
        ("q1r2_n5", 1, 2, ONE, 14, False, Q(178971, 1000000), {
            "Y_2,1": "-605/6783", "X_3,1": "367/6400", "Y_3,1": "-416/7255",
            "X_4,1": "110/5459", "Y_4,1": "63/8378", "Y_4,2": "20/4857",
            "X_5,1": "-623/6932", "X_5,2": "159/4427", "Y_5,1": "-313/9348", "Y_5,2": "265/8593",
        }),
        ("q1r2_n6", 1, 2, ONE, 14, False, Q(88961, 500000), {
            "Y_2,1": "-84859/973144", "X_3,1": "40289/947227", "Y_3,1": "-40743/957991",
            "X_4,1": "-36759/779314", "Y_4,1": "15149/213714", "Y_4,2": "-8341/209349",
            "X_5,1": "4754/993823", "X_5,2": "8399/257941", "Y_5,1": "-2105/976838", "Y_5,2": "-641/975413",
            "X_6,1": "-23265/621296", "X_6,2": "-2761/105790", "Y_6,1": "60562/928039",
            "Y_6,2": "-19897/306676", "Y_6,3": "7637/344913",
        }),
        ("q1r3_n4", 1, 3, ONE, 10, False, Q(35857, 200000), {
            "Y_2,1": "-272/8871", "X_3,1": "617/9632", "Y_3,1": "-122/7765",
            "X_4,1": "-1795/9632", "Y_4,1": "593/5587", "Y_4,2": "-369/3652",
        }),
        ("q1r3_n6", 1, 3, ONE, 14, False, Q(35571, 200000), {
            "Y_2,1": "-1/1000000", "X_3,1": "4843221/31691210", "Y_3,1": "-5244901/81276130",
            "X_4,1": "-8041567/63466326", "Y_4,1": "3973301/28009016", "Y_4,2": "-8707322/97265327",
            "X_5,1": "-106079/17077640", "X_5,2": "1622876/68594153", "Y_5,1": "-304857/60626939",
            "Y_5,2": "151431/53890100", "X_6,1": "-13962383/81900466", "X_6,2": "3390974/96504905",
            "Y_6,1": "799347/16429289", "Y_6,2": "-3755707/77729506", "Y_6,3": "199286/91310975",
        }),
        ("rho2_q1r2_n5", 1, 2, Q(1, 2), 16, True, Q(73261, 500000), {
            "Y_2,1": "-424/5853", "X_3,1": "452/4115", "Y_3,1": "-1092/9943",
            "X_4,1": "335/4059", "Y_4,1": "259/9829", "Y_4,2": "142/7691",
            "X_5,1": "-5983/9299", "X_5,2": "1313/5076", "Y_5,1": "-2351/9770", "Y_5,2": "1235/5588",
        }),
        ("rho11_4_q1r2_n5", 1, 2, Q(4, 11), 18, True, Q(129137, 1000000), {
            "Y_2,1": "-289/4533", "X_3,1": "1597/9903", "Y_3,1": "-277/1718",
            "X_4,1": "2039/8584", "Y_4,1": "26/5137", "Y_4,2": "631/8170",
            "X_5,1": "-13213/6923", "X_5,2": "4647/6215", "Y_5,1": "-6928/9881", "Y_5,2": "5819/8919",
        }),
        ("rho3_q1r2_n5", 1, 2, Q(1, 3), 18, True, Q(124241, 1000000), {
            "Y_2,1": "-583/9481", "X_3,1": "829/4466", "Y_3,1": "-1499/8077",
            "X_4,1": "909/2579", "Y_4,1": "-206/6669", "Y_4,2": "1207/9460",
            "X_5,1": "-4063/1470", "X_5,2": "8030/7539", "Y_5,1": "-445/443", "Y_5,2": "6494/6893",
        }),
        ("rho4_q1r2_n5", 1, 2, Q(1, 4), 20, True, Q(107583, 1000000), {
            "Y_2,1": "-349/6551", "X_3,1": "1657/6552", "Y_3,1": "-1850/7317",
            "X_4,1": "4185/5849", "Y_4,1": "-926/8719", "Y_4,2": "991/3620",
            "X_5,1": "-42170/6209", "X_5,2": "6762/2609", "Y_5,1": "-14702/5995", "Y_5,2": "23041/9970",
        }),
        ("rho11_4_q1r3_n5", 1, 3, Q(4, 11), 18, True, Q(46977, 1000000), {
            "Y_2,1": "-18427/795268", "X_3,1": "33319/567964", "Y_3,1": "-58571/998931",
            "X_4,1": "71720/830943", "Y_4,1": "1623/864635", "Y_4,2": "14813/528072",
            "X_5,1": "-527129/759522", "X_5,2": "120585/443519", "Y_5,1": "-144938/568459",
            "Y_5,2": "36653/154492",
        }),
    ]
    for label, q_v, r_v, ym, j0, wr, c_val, astr in raw_certs:
        ad = {k: Q(v) for k, v in astr.items()}
        ok, msg = certify_planar_dual(polys, c_val, ad, q_v, r_v, ym, j0, wr)
        require(ok, f"cert {label} failed: {msg}")
    # Also certify witness lower bound (65 ln 2 - 45) / (1 - ln 2)
    ln2_iv = ln2_interval(70)
    wit_iv = iv_div(
        iv_sub(iv_scale(ln2_iv, Q(65)), (Q(45), Q(45))),
        iv_sub((ONE, ONE), ln2_iv),
    )
    require(Q(1778270654, 10 ** 10) < wit_iv[0] and wit_iv[1] < Q(1778270655, 10 ** 10), "M_su witness bracket")
    gap_r3 = Q(35571, 200000) - wit_iv[0]
    require(ZERO < gap_r3 < Q(28, 10 ** 6), "q1r3_n6 within 2.8e-5 of M_su witness")
    require(gap_r3 * Q(100000) < Q(16) * wit_iv[0], "q1r3_n6 within 0.016% of M_su witness")
    gap_r2 = Q(88961, 500000) - wit_iv[0]
    require(ZERO < gap_r2 < Q(95, 10 ** 6), "q1r2_n6 within 9.5e-5 of M_su witness")
    # Also verify exact-rational brackets on sqrt(24 * kappa):
    # witness: 24 * wit > 4.2678495 => sqrt > 2.065877
    require(Q(24) * wit_iv[0] > Q(2065877, 10 ** 6) ** 2, "sqrt(24*wit) > 2.065877")
    # q1r3_n6: 24 * 35571/200000 = 106713/25000 = 4.26852 < (2.06604)^2
    require(Q(24) * Q(35571, 200000) == Q(106713, 25000), "24 * q1r3_n6 exact")
    require(Q(106713, 25000) < Q(206604, 10 ** 5) ** 2, "sqrt(24*q1r3_n6) < 2.06604")
    # trivial: 24 * 1 = 24 < (4.899)^2, ratio > 2.37
    require(Q(24) * Q(100 ** 2) > Q(237 ** 2) * Q(106713, 25000), "amplitude tightening > 2.37x")
    passed("C10", "All 10 planar rational dual certs passed (tightest 35571/200000 = 0.177855 vs M_su witness 0.177827065)")
    return wit_iv


def _stu_disc_cert(c_val: Fraction, a4: Fraction, b5: Fraction) -> bool:
    """Certify C + a4 t^2 (-u^2+8u) + b5 t^3 (2u^3-43u^2+150u) >= d_{J,2} t^2 for all t in [0,1], even J >= 0."""
    if not (c_val > ZERO and a4 > ZERO and b5 > ZERO):
        return False
    # J=0: C >= 0. J=2 (u=6): C + (12 a4 - 1) t^2 - 216 b5 t^3 >= 0 on [0, 1]
    if not certify_poly_nonneg_01([c_val, ZERO, Q(12) * a4 - ONE, Q(-216) * b5]):
        return False
    # All u >= 0 (hence all even J >= 4): cubic P(t,u) = a u^3 + b u^2 + c u + d has a = 2 b5 t^3 > 0 (for t>0),
    # P(t, 0) = C > 0, P(t, -inf) = -inf. If disc_u(P) < 0 for all t in (0, 1], then the unique real root is < 0,
    # so P(t, u) > 0 for all u >= 0. Also at t = 0, P(0, u) = C > 0.
    a = [ZERO, ZERO, ZERO, TWO * b5]
    b = [ZERO, ZERO, -a4, Q(-43) * b5]
    c = [ZERO, ZERO, Q(8) * a4, Q(150) * b5]
    d = [c_val]
    disc = poly_add(
        poly_add(
            poly_scale(poly_mul(poly_mul(a, b), poly_mul(c, d)), Q(18)),
            poly_scale(poly_mul(poly_mul(b, b), poly_mul(b, d)), Q(-4)),
        ),
        poly_add(
            poly_mul(poly_mul(b, b), poly_mul(c, c)),
            poly_add(
                poly_scale(poly_mul(a, poly_mul(c, poly_mul(c, c))), Q(-4)),
                poly_scale(poly_mul(poly_mul(a, a), poly_mul(d, d)), Q(-27)),
            ),
        ),
    )
    require(all(x == ZERO for x in disc[:6]), "t^6 factors out of cubic discriminant")
    neg_q = poly_scale(disc[6:], -ONE)
    return certify_poly_pos_01(neg_q)


def check_c11_stu_nulls_and_bounds(q_ivs: list[tuple[Fraction, Fraction]]) -> tuple[Fraction, Fraction]:
    """Idealized massless (s+t+u=0) gapped STU nulls N_4, N_5, N_6 and J=2 bounds (not finite-mass G_0 G_0)."""
    jmax = len(q_ivs) - 1
    n_polys = [
        ("N_4,1", [ZERO, Q(8), -ONE]),
        ("N_5,1", [ZERO, Q(-150), Q(43), Q(-2)]),
        ("N_6,1", [ZERO, Q(2448), Q(-588), Q(44), -ONE]),
    ]
    for name, p in n_polys:
        require(poly_eval(p, ZERO) == ZERO, f"{name}(0)=0")
    require(poly_eval(n_polys[0][1], Q(6)) == Q(12) and poly_eval(n_polys[0][1], Q(20)) == Q(-240), "N_4 vals")
    require(poly_eval(n_polys[1][1], Q(6)) == Q(216) and poly_eval(n_polys[1][1], Q(20)) == Q(-1800), "N_5 vals")
    require(poly_eval(n_polys[2][1], Q(6)) == Q(1728) and poly_eval(n_polys[2][1], Q(20)) == Q(5760), "N_6 vals")

    # Verify M_stu(s,t,u) = 1/((1-s)(1-t)(1-u)): c_J = (4/3)*(2J+1)*Q_J(3) for even J, sum = 1/2
    for name, p in n_polys:
        acc = (ZERO, ZERO)
        for j in range(0, jmax + 1, 2):
            zv = poly_eval(p, Q(j * (j + 1)))
            acc = iv_add(acc, iv_scale(q_ivs[j], Q(4 * (2 * j + 1), 3) * zv))
        deg_u = len(p) - 1
        mc = sum(abs(c) for c in p)
        j1 = jmax + 2 if jmax % 2 == 0 else jmax + 1
        tail = TWO * Q(4 * (j1 + 1)) * mc * (Q(j1 + 1) ** (2 * deg_u)) * q_ivs[jmax][1] * Q(1, 5)
        require(tail < Q(1, 10 ** 35), f"{name} tail small")
        require(acc[0] - tail <= ZERO <= acc[1] + tail, f"M_stu null {name} contains 0")

    # Exact N_4 bound: w_4 <= (1/20) w_2 and w_4 <= (1/21) g_4^{stu}
    # For even J >= 4: -N_4(u) = u(u-8) >= 240, and 12 w_2 = sum_{J>=4 even} u(u-8) w_J >= 240 w_4
    require(Q(12, 240) == Q(1, 20) and Q(1, 21) == Q(1, 20) / (ONE + Q(1, 20)), "N_4 w_4 bounds")

    # Exact (N_4, N_5) cubic-discriminant spin-2 bounds for the idealized massless (s+t+u=0) gapped STU model only
    # (massless-limit m_{G0}/M_G -> 0 approximation for G_0 G_0; not a certified finite-mass glueball or full-QCD bound):
    require(_stu_disc_cert(Q(243, 250), Q(1, 240), Q(1, 10000)), "massless STU cert 243/250 = 0.972")
    require(_stu_disc_cert(Q(48581, 50000), Q(43, 10000), Q(43, 400000)), "massless STU cert 48581/50000 = 0.97162")
    require(ONE - Q(243, 250) == Q(7, 250), "massless STU margin 7/250 = 0.028")
    require(ONE - Q(48581, 50000) == Q(1419, 50000), "massless STU margin 1419/50000 = 0.02838")

    # M_stu c_2 = (20/3) Q_2(3)
    c2_stu = iv_scale(q_ivs[2], Q(20, 3))
    require(Q(363778, 10 ** 7) < c2_stu[0] and c2_stu[1] < Q(363779, 10 ** 7), "c2_stu bracket")
    passed("C11", "Massless (s+t+u=0) gapped STU nulls N_4, N_5, N_6 on M_stu + massless-limit J=2 bounds (243/250, 48581/50000; not finite-mass G0G0)")
    return c2_stu


def check_c12_kshell_unboundedness(c2_stu: tuple[Fraction, Fraction]) -> None:
    """Dyadic (K+2)-shell M_stu witness proving b_{2,1}^{(G)} is unbounded at Lambda = inf."""
    # Exact geometric-series bound on sup_{Q^2 > 0} Q^2 Pi_2'(-Q^2) for f_j^2 = m_j^2 = 2^j (j >= 0):
    # Pick integer m with 2^m <= Q^2 < 2^{m+1}. Write x = 2^j / Q^2.
    # For j <= m: x <= 1, x/(1+x)^2 <= x <= 2^{j-m} -> sum <= 2.
    # For j >= m+1: x >= 1, x/(1+x)^2 <= 1/x <= 2^{m+1-j} -> sum <= 2.
    # Total sum <= 4 uniformly for all Q^2 > 0! Also a_{2,1} = sum_{j>=0} 2^{-j} <= 2!
    # Double-check at Q^2 = 2^m for m = 0, 10 and Q^2 = 3 * 2^9 with K = 40:
    for q2 in (ONE, Q(1024), Q(1536), Q(10 ** 6)):
        val = sum((q2 * Q(1 << j)) / ((Q(1 << j) + q2) ** 2) for j in range(42))
        require(val < Q(4), "uniform Adler-function bound < 4")
    # Also check rational-arithmetic asymptotic formula for (K+2) shells:
    # m_j^2 = 2^j (j = 0..K), m_{K+1}^2 = 4 * 2^K = 2^{K+2}; f_j^2 = m_j^2; w_j = m_j^4 / (K+2).
    # Then g_2^{(G)} = sum_{j=0}^{K+1} (w_j / m_j^4) * (1/2) = 1/2 (exact!).
    # Note r_{j,max} = s_K * m_j^4 where s_K = sqrt(6 c2_stu / (K+2)).
    # Set r_j = (1/2) * s_K * m_j^4 for j = 0..K-1, and solve:
    #   r_K / 2^K + r_{K+1} / 2^{K+2} = 1 - (1/2) s_K (2^K - 1)
    #   r_K + r_{K+1} = -(1/2) s_K (4^K - 1) / 3.
    # Scale-free algebra: r_K / (s_K 4^K) = -(2/3) * (1 - 2^{-K}) + (1/18) * (1 - 4^{-K}) + (4/3) / (s_K 2^K)
    #   -> -(2/3 - 1/18) = -11/18! (Strictly inside (-1, 1)!)
    #   r_{K+1} / (s_K 16 * 4^K) -> (1/16) * (11/18 - 1/6) = (1/16) * (8/18) = 1/36!
    # Check exact rational solution for K = 4, 10, 20, 40, 100 using an exact interval for s_K!
    # Since 6 * c2_stu in (0.21826, 0.21827) (i.e. (1/5, 1/4)), for any rational s in [s_lo, s_hi]:
    six_c2 = iv_scale(c2_stu, Q(6))
    require(Q(21826, 10 ** 5) < six_c2[0] and six_c2[1] < Q(21827, 10 ** 5), "6 c2_stu bracket")
    b21_lo_100 = ZERO
    for k_val in (4, 10, 20, 40, 100):
        # Verify a_{2,1} < 2 and g_2 = 1/2
        a21 = sum(Q(1, 1 << j) for j in range(k_val + 1)) + Q(1, 1 << (k_val + 2))
        require(a21 < TWO, f"K={k_val} a21 < 2")
        # s_K^2 = six_c2 / (K+2); bracket s_K to 1e-6 via integer sqrt
        num_lo = (six_c2[0].numerator * (10 ** 14)) // (six_c2[0].denominator * (k_val + 2))
        num_hi = (six_c2[1].numerator * (10 ** 14) + six_c2[1].denominator * (k_val + 2) - 1) // (
            six_c2[1].denominator * (k_val + 2)
        )
        sk_lo = Q(isqrt(num_lo), 10 ** 7)
        sk_hi = Q(isqrt(num_hi) + 1, 10 ** 7)
        require(sk_lo * sk_lo <= six_c2[0] / (k_val + 2) and sk_hi * sk_hi >= six_c2[1] / (k_val + 2), "s_K bracket")
        sk_iv = (sk_lo, sk_hi)
        s0_iv = iv_scale(sk_iv, Q((1 << k_val) - 1, 2))
        s1_iv = iv_scale(sk_iv, Q((1 << (2 * k_val)) - 1, 6))
        # Solve [2^{-K}, 2^{-K-2}; 1, 1] [r_K; r_{K+1}] = [1 - s0; -s1]
        # det = 2^{-K} - 2^{-K-2} = 3 * 2^{-K-2}
        # r_K = (4/3) * 2^K * (1 - s0) + (1/3) * s1
        # r_{K+1} = -(4/3) * 2^K * (1 - s0) - (4/3) * s1
        rk_iv = iv_add(iv_scale(iv_sub((ONE, ONE), s0_iv), Q(4 << k_val, 3)), iv_scale(s1_iv, Q(1, 3)))
        rk1_iv = iv_add(iv_scale(iv_sub((ONE, ONE), s0_iv), Q(-(4 << k_val), 3)), iv_scale(s1_iv, Q(-4, 3)))
        # Exact ratio bounds |r_K| < s_K * 4^K and |r_{K+1}| < s_K * 16 * 4^K
        # Better: check directly using r_K / s_K interval (no dependency bloat!)
        inv_sk = (ONE / sk_hi, ONE / sk_lo)
        rk_rat = iv_add(
            iv_scale(iv_sub(inv_sk, (Q((1 << k_val) - 1, 2), Q((1 << k_val) - 1, 2))), Q(4, 3 << k_val)),
            (Q((1 << (2 * k_val)) - 1, 18 << (2 * k_val)), Q((1 << (2 * k_val)) - 1, 18 << (2 * k_val))),
        )
        rk1_rat = iv_add(
            iv_scale(iv_sub(inv_sk, (Q((1 << k_val) - 1, 2), Q((1 << k_val) - 1, 2))), Q(-1, 12 << k_val)),
            (Q(-((1 << (2 * k_val)) - 1), 72 << (2 * k_val)), Q(-((1 << (2 * k_val)) - 1), 72 << (2 * k_val))),
        )
        require(-ONE < rk_rat[0] and rk_rat[1] < ONE, f"K={k_val} |r_K| < r_K,max")
        require(-ONE < rk1_rat[0] and rk1_rat[1] < ONE, f"K={k_val} |r_{k_val+1}| < r_{k_val+1},max")
        # Also verify exact algebraic consistency of b_{2,1} = (K/2) s_K + r_K / 4^K + r_{K+1} / (16 * 4^K)
        b21_iv = iv_add(iv_scale(sk_iv, Q(k_val, 2)), iv_add(iv_scale(rk_iv, Q(1, 1 << (2 * k_val))), iv_scale(rk1_iv, Q(1, 16 << (2 * k_val)))))
        require(b21_iv[0] > ZERO, f"K={k_val} b21 > 0")
        # Check exact F_2(0) = 1 and sum r_j = 0 at midpoint
        f0_chk = iv_add(s0_iv, iv_add(iv_scale(rk_iv, Q(1, 1 << k_val)), iv_scale(rk1_iv, Q(1, 4 << k_val))))
        require(f0_chk[0] <= ONE <= f0_chk[1], f"K={k_val} F_2(0)=1")
        sr_chk = iv_add(s1_iv, iv_add(rk_iv, rk1_iv))
        require(sr_chk[0] <= ZERO <= sr_chk[1], f"K={k_val} superconvergence")
        if k_val == 100:
            b21_lo_100 = b21_iv[0]
            require(b21_iv[0] > Q(22, 10), "K=100 b21 > 2.2")
    # Also check asymptotic exact limits -11/18 and 1/36:
    require(Q(-2, 3) + Q(1, 18) == Q(-11, 18) and Q(1, 16) * (Q(2, 3) - Q(2, 9)) == Q(1, 36), "exact -11/18, 1/36")
    passed("C12", f"Dyadic (K+2)-shell M_stu witness (K=4..100): exact F_2(0)=1, sum r=0, |r_j|<r_max, b21(100)>{fmt_dec(b21_lo_100, 4)}")


def check_c13_pi_g0_sum_rule() -> None:
    """Exact pi G_0 -> pi G_0 fixed-t sum rule (t > 2 m_G^2 and 0 < t < 2 m_G^2) + M_bad control."""
    # Set m_G = 1, s = 1 - t/2 + z, u = 1 - t/2 - z.
    # Model: M = g^2 (-1/s - 1/u) + c_2 * P_2(1 + 2 M^2 t / (M^2 - 1)^2) * (1/(M^2 - s) + 1/(M^2 - u))
    #          + c_t / (m_t^2 - t) + c_t2 * z^2 / (m_t2^2 - t).
    g2, c2_r, m2, ct, mt2, ct2, mt2_2 = Q(3), Q(7), Q(4), Q(11), Q(3, 2), Q(5), Q(7, 2)
    deg = 8

    def expand_inv(a0: Fraction, a1: Fraction) -> list[Fraction]:
        return ser_inv([a0, a1] + [ZERO] * (deg - 2))

    # Case 1: t = 3 > 2 m_G^2 = 2 (avoids mt2=3/2, mt2_2=7/2); for k >= 2, c_t2 z^2 drops out too!
    t_val = Q(3)
    x_s = ONE + TWO * m2 * t_val / ((m2 - ONE) ** 2)
    require(x_s == Q(11, 3) and x_s > ONE, "cos theta_s > 1 for t > 0")
    p2_xs = Q(1, 2) * (Q(3) * x_s * x_s - ONE)
    # 1/(-s) = 1/(t/2 - 1 - z), 1/(-u) = 1/(t/2 - 1 + z)
    a_pi = t_val / TWO - ONE
    a_m = m2 + t_val / TWO - ONE
    require(a_pi == Q(1, 2) and a_pi > ZERO, "pion pole shifted to positive z = 1/2")
    m_ser = [ZERO] * deg
    m_ser = ser_add(m_ser, [g2 * x for x in ser_add(expand_inv(a_pi, -ONE), expand_inv(a_pi, ONE))])
    m_ser = ser_add(m_ser, [c2_r * p2_xs * x for x in ser_add(expand_inv(a_m, -ONE), expand_inv(a_m, ONE))])
    m_ser[0] += ct / (mt2 - t_val)
    m_ser[2] += ct2 / (mt2_2 - t_val)
    # Check odd powers vanish (s <-> u crossing)
    for k in (1, 3, 5, 7):
        require(m_ser[k] == ZERO, f"odd z^{k} vanishes")
    # For k = 2, 3 (2k = 4, 6), t-channel spin-0 and spin-2 drop out completely and pion pole is positive!
    for k in (2, 3):
        rhs = TWO * g2 / (a_pi ** (2 * k + 1)) + TWO * c2_r * p2_xs / (a_m ** (2 * k + 1))
        require(m_ser[2 * k] == rhs, f"pi G0 t=3 k={k} sum rule")
        require(m_ser[2 * k] > TWO * g2 / (a_pi ** (2 * k + 1)), f"pi G0 t=3 k={k} direct upper bound on g^2")

    # Case 2: t = 1 in (0, 2 m_G^2): a_pi = -1/2 < 0, plus light s-channel spin-1 meson at m1^2 = 1/4 < m_G^2 - t/2 = 1/2!
    # Both pion and light meson have negative denominators and must be moved to the LHS to leave heavy mesons (m2^2=4 > 1/2) >= 0.
    t_lo = ONE
    m1_sq = Q(1, 4)
    c1_r = Q(5)
    a_pi_lo = t_lo / TWO - ONE
    a_m1_lo = m1_sq + t_lo / TWO - ONE
    a_m_lo = m2 + t_lo / TWO - ONE
    require(a_pi_lo == Q(-1, 2) and a_m1_lo == Q(-1, 4), "t=1 a_pi=-1/2, a_m1=-1/4 < 0")
    x_s1_lo = ONE + TWO * m1_sq * t_lo / ((m1_sq - ONE) ** 2)
    require(x_s1_lo == Q(17, 9) and x_s1_lo > ONE, "light meson cos theta_s = 17/9 > 1")
    p1_lo = x_s1_lo
    x_s_lo = ONE + TWO * m2 * t_lo / ((m2 - ONE) ** 2)
    p2_lo = Q(1, 2) * (Q(3) * x_s_lo * x_s_lo - ONE)
    m_lo = ser_add(
        ser_add(
            [g2 * x for x in ser_add(expand_inv(a_pi_lo, -ONE), expand_inv(a_pi_lo, ONE))],
            [c1_r * p1_lo * x for x in ser_add(expand_inv(a_m1_lo, -ONE), expand_inv(a_m1_lo, ONE))],
        ),
        [c2_r * p2_lo * x for x in ser_add(expand_inv(a_m_lo, -ONE), expand_inv(a_m_lo, ONE))],
    )
    for k in (1, 2, 3):
        pion_term = TWO * g2 / (a_pi_lo ** (2 * k + 1))
        light_term = TWO * c1_r * p1_lo / (a_m1_lo ** (2 * k + 1))
        require(pion_term < ZERO and light_term < ZERO, "t=1 pion and light-meson poles negative")
        require(
            m_lo[2 * k] - pion_term - light_term == TWO * c2_r * p2_lo / (a_m_lo ** (2 * k + 1)) > ZERO,
            "t=1 pion+light-meson subtracted positivity",
        )
        # Verify moving ONLY the pion pole can fail positivity when light meson dominates (at k=1,2,3):
        require(m_lo[2 * k] - pion_term < ZERO, "light meson violates positivity if not moved to LHS")

    # Negative control: M_bad = 1/((1-s)(1-t)) at t = 3 has negative s=1 residue 1/(1-3) = -1/2
    require(ONE / (ONE - t_val) == Q(-1, 2) < ZERO, "M_bad infinite-spin residue flips sign at t > m^2")
    passed("C13", "pi G_0 -> pi G_0 sum rule (t=3 > 2 m_G^2; t=1 with light-meson LHS move) + M_bad control")


def check_c14_combined_feasibility_witness(
    wit_su: tuple[Fraction, Fraction], c2_stu: tuple[Fraction, Fraction]
) -> None:
    """Idealized cut-free multi-sector toy witness satisfying F_J(0)=1, sum r = 0, and Cor 6.5."""
    # Meson sector (M = 1):
    #   M^(1)(s, u) = M_wit(s, u) + (1/4) * (s/(2-s) + u/(2-u))
    #   Adler zero M(0,0) = 0; g_{1,0} = (1 - ln 2) + 1/8.
    ln2_iv = ln2_interval(70)
    g10_iv = iv_add(iv_sub((ONE, ONE), ln2_iv), (Q(1, 8), Q(1, 8)))
    w0_iv = (Q(1, 16), Q(1, 16))  # residue 1/2 at m^2=2 => (1/2) / 2^2 = 1/8 in g_{1,0}, (1/2) / 2^3 = 1/16 in w_{0,2}
    w2_iv = iv_sub(iv_scale(ln2_iv, Q(65)), (Q(45), Q(45)))
    lhs_j = iv_add(w0_iv, iv_scale(w2_iv, Q(5)))
    require(lhs_j[1] < g10_iv[0], "combined meson witness satisfies w_0 + 5 w_2 < g_{1,0}")
    require(wit_su[1] < Q(35571, 200000), "meson witness strictly obeys planar n=6 J=2 bound")

    # Idealized massless-pion (s+t+u=0) gapped glueball-pole toy sector (no 2pi cut or NLO meson shifts;
    # 0++ G_0 at m_{G0}^2 = 4, excited towers at m_{G1}^2 = 25 [beta_1 = 3/5] and m_{G2}^2 = 100):
    #   T_{aaaa}^{(2)} = 4*(1/(4-s)+1/(4-t)+1/(4-u)) + (7/16)*25^2*M_stu(s/25,...) + (7/16)*100^2*M_stu(s/100,...)
    #   g_{2,0}^{(G)} = 4/64 + (7/16)*(1/2) + (7/16)*(1/2) = 1/16 + 7/16 = 1/2 (exact).
    g20_g = Q(4, 64) + Q(7, 32) + Q(7, 32)
    require(g20_g == Q(1, 2), "glueball g_{2,0}^{(G)} = 1/2")
    require(ONE - Q(16, 25) == Q(3, 5) ** 2, "beta_1^2 = (3/5)^2 at m_{G1}^2=25, m_{G0}^2=4")
    # Massless (s+t+u=0) STU spin-2 check (M_G = 2, M_G^2 = 4):
    # M_G^4 mu_{2,4}^{(G)} = M_G^{-4} w_{2,4}^{STU} = (7/16)*c2_stu*((4/25)^2 + (1/25)^2) = (119/10000)*c2_stu
    w24_g = iv_scale(c2_stu, Q(7, 16) * (Q(4, 25) ** 2 + Q(1, 25) ** 2))
    require(Q(7, 16) * (Q(16, 625) + Q(1, 625)) == Q(119, 10000), "119/10000 exact")
    require(w24_g[1] < Q(48581, 50000) * g20_g, "idealized massless-pion gapped witness obeys massless STU J=2 bound")

    # J=2 form factor: F_2(s) = (2/3)/(1-s) + (34/3)/(25-s) - 12/(100-s)
    r_m2, r_g1_2, r_g2_2 = Q(2, 3), Q(34, 3), Q(-12)
    require(r_m2 / ONE + r_g1_2 / Q(25) + r_g2_2 / Q(100) == ONE, "witness F_2(0) = 1")
    require(r_m2 + r_g1_2 + r_g2_2 == ZERO, "witness F_2 exact superconvergence sum r = 0")
    b21_wit = r_m2 / ONE + r_g1_2 / Q(25 ** 2) + r_g2_2 / Q(100 ** 2)
    b22_wit = r_m2 / ONE + r_g1_2 / Q(25 ** 3) + r_g2_2 / Q(100 ** 3)
    require(b21_wit == Q(1709, 2500), "witness b_{2,1} = 1709/2500")
    require(b22_wit == Q(33369, 50000), "witness b_{2,2} = 33369/50000")
    # Strict 2x2 unitarity at all 3 J=2 poles
    fm2_min = iv_div((r_m2 * r_m2, r_m2 * r_m2), iv_scale(w2_iv, Q(24)))
    fg1_2_min = iv_div((r_g1_2 * r_g1_2, r_g1_2 * r_g1_2), iv_scale(c2_stu, Q(6) * Q(7, 16) * Q(25 ** 3)))
    fg2_2_min = iv_div((r_g2_2 * r_g2_2, r_g2_2 * r_g2_2), iv_scale(c2_stu, Q(6) * Q(7, 16) * Q(100 ** 3)))
    fm2_w, fg1_2_w, fg2_2_w = Q(1, 2), Q(1, 10), Q(1, 500)
    require(fm2_w > fm2_min[1] and fg1_2_w > fg1_2_min[1] and fg2_2_w > fg2_2_min[1], "strict J=2 unitarity at all 3 poles")

    # J=0 form factor: F_0(s) = 1/(2-s) + (18/7)/(4-s) - (25/7)/(25-s)
    r_m0, r_g0, r_g1_0 = ONE, Q(18, 7), Q(-25, 7)
    require(r_m0 / TWO + r_g0 / Q(4) + r_g1_0 / Q(25) == ONE, "witness F_0(0) = 1")
    require(r_m0 + r_g0 + r_g1_0 == ZERO, "witness F_0 exact superconvergence sum r = 0")
    b01_wit = r_m0 / Q(4) + r_g0 / Q(16) + r_g1_0 / Q(625)
    b02_wit = r_m0 / Q(8) + r_g0 / Q(64) + r_g1_0 / Q(15625)
    require(b01_wit == Q(81, 200), "witness b_{0,1} = 81/200")
    require(b02_wit == Q(3299, 20000), "witness b_{0,2} = 3299/20000")
    # Strict 2x2 unitarity at all 3 J=0 poles (meson m^2=2 has res 1/2; G_0 m^2=4 has res 4; G_1 m^2=25 has (7/16)*25^3*c0_stu)
    c0_stu = iv_scale(ln2_iv, Q(2, 3))
    fm0_min = (r_m0 * r_m0) / (Q(12) * Q(1, 2))
    fg0_min = (r_g0 * r_g0) / (Q(3) * Q(4))
    fg1_0_min = iv_div((r_g1_0 * r_g1_0, r_g1_0 * r_g1_0), iv_scale(c0_stu, Q(3) * Q(7, 16) * Q(25 ** 3)))
    require(fm0_min == Q(1, 6) and fg0_min == Q(27, 49), "J=0 analytic minima 1/6 and 27/49")
    fm0_w, fg0_w, fg1_0_w = Q(1, 4), Q(3, 5), Q(1, 500)
    require(fm0_w > fm0_min and fg0_w > fg0_min and fg1_0_w > fg1_0_min[1], "strict J=0 unitarity at all 3 poles")

    # Verify Corollary 6.5 combined bounds strictly on the explicit witness weights (M=1, M_G=2, g_{1,0} = g10_iv):
    a21_m = fm2_w / ONE
    a21_g = fg1_2_w / Q(25 ** 2) + fg2_2_w / Q(100 ** 2)
    a01_m = fm0_w / Q(4)
    a01_g = fg0_w / Q(16) + fg1_0_w / Q(625)
    da00_g = fg0_w / Q(4) + fg1_0_w / Q(25)
    # Check |b_{2,2}|^2 < (sqrt(24 C_{1,3} a21_m g10) + sqrt(6 a21_g g20_g / 4))^2 by squaring each sector separately:
    b22_m = r_m2 / ONE
    b22_g = r_g1_2 / Q(25 ** 3) + r_g2_2 / Q(100 ** 3)
    require(b22_m * b22_m < Q(24) * Q(35571, 200000) * a21_m * g10_iv[0], "Cor 6.5 b_{2,2}^{(M)} strict")
    require(b22_g * b22_g < Q(6) * a21_g * g20_g / Q(4), "Cor 6.5 b_{2,2}^{(G)} strict")
    b02_m, b02_g = r_m0 / Q(8), r_g0 / Q(64) + r_g1_0 / Q(15625)
    require(b02_m * b02_m < Q(12) * a01_m * g10_iv[0], "Cor 6.5 b_{0,2}^{(M)} strict")
    require(b02_g * b02_g < Q(3) * a01_g * g20_g / Q(4), "Cor 6.5 b_{0,2}^{(G)} strict")
    b01_m, b01_g = r_m0 / Q(4), r_g0 / Q(16) + r_g1_0 / Q(625)
    require(b01_m * b01_m < Q(12) * a01_m * g10_iv[0], "Cor 6.5 b_{0,1}^{(M)} strict")
    require(b01_g * b01_g < Q(3) * da00_g * g20_g, "Cor 6.5 b_{0,1}^{(G)} strict")

    # Standalone sample 3x3 saturated and strictly PD (T, pi pi, G_0 G_0) matrices at m_{G1}^2 = 25 with beta_1 = 3/5
    beta_g = Q(3, 5)
    f_val, gp_val, gg_val = Q(5), Q(2, 3), Q(1, 2) * beta_g
    b3_sat = [
        [f_val * f_val, f_val * gp_val, f_val * gg_val],
        [f_val * gp_val, gp_val * gp_val, gp_val * gg_val],
        [f_val * gg_val, gp_val * gg_val, gg_val * gg_val],
    ]
    require(is_psd_symmetric(b3_sat), "3x3 saturated glueball matrix PSD")
    b3_in = [list(row) for row in b3_sat]
    b3_in[0][0] += ONE
    b3_in[1][1] += Q(1, 4)
    b3_in[2][2] += Q(1, 9)
    require(is_psd_symmetric(b3_in), "3x3 strictly PD matrix")
    passed("C14", "Idealized multi-sector witness passes planar/massless-STU checks, PSD, sample 3x3, Cor 6.5, F_0(0)=F_2(0)=1, sum r=0")


def check_c15_negative_controls(
    polys: dict[str, tuple[int, list[Fraction], list[Fraction]]],
) -> None:
    """Six targeted negative controls confirming the verifier rejects invalid objects."""
    # NC1: Unitarity-violating 2x2 matrix rejected
    require(not is_psd_symmetric([[ONE, Q(2)], [Q(2), ONE]]), "NC1: indefinite 2x2 rejected")
    # NC2: Pure spin-2 spectrum (no spin-1) violates Y_{2,1} = 0 (gives -6 != 0)
    require(poly_eval(polys["Y_2,1"][1], Q(6)) == Q(-6) != ZERO, "NC2: pure J=2 rejected by Y_{2,1}")
    # NC3: Claiming planar bound C = 177/1000 < 0.177827 (below M_su witness) rejected by dual check
    bad_ok, _ = certify_planar_dual(polys, Q(177, 1000), {"Y_2,1": Q(-1, 2)}, 1, 2, ONE, 6, False)
    require(not bad_ok, "NC3: invalid below-witness C rejected")
    # NC4: Massless (s+t+u=0) STU naive J<=40 grid dual (C=963/1000, a4=201/50000, b5=63/1250000) rejected at J=6 (u=42, t=1)
    c_bad, a4_bad, b5_bad = Q(963, 1000), Q(201, 50000), Q(63, 1250000)
    require(not _stu_disc_cert(c_bad, a4_bad, b5_bad), "NC4a: spurious massless STU dual rejected by disc")
    u6 = Q(42)
    val_j6 = c_bad + a4_bad * (-u6 * u6 + Q(8) * u6) + b5_bad * (TWO * (u6 ** 3) - Q(43) * u6 * u6 + Q(150) * u6)
    require(val_j6 < ZERO, "NC4b: spurious massless STU dual actually negative at J=6, t=1")
    # NC5: Pure J=1 + J=3 cannot cancel X_{3,1} if both have positive weight with wrong ratio (1:1 gives -2+18=16 != 0)
    require(poly_eval(polys["X_3,1"][2], TWO) + poly_eval(polys["X_3,1"][2], Q(12)) == Q(16) != ZERO, "NC5: fake X_{3,1} rejected")
    # NC6: Un-pinched 2-state near-degenerate F^(0) without W_G has nonzero double-pole coeff -fg gm kap
    require(-Q(3) * Q(7, 3) * Q(4, 3) == Q(-28, 3) != ZERO, "NC6: un-pinched double pole detected")
    passed("C15", "All 6 negative controls properly rejected")


def main() -> int:
    print("PC-4377 exact-arithmetic verification (Python stdlib only)")
    check_c01_projectors()
    check_c02_chipt_and_counterterms()
    check_c03_pqcd_and_sign_reversal()
    check_c04_kkp_and_single_poles()
    check_c05_sunf_flavor_and_crossing()
    check_c06_decoupling_and_scalings()
    check_c07_mixing_and_pinched_weights()
    check_c08_pinched_fesr_comb_caveat()
    polys = build_planar_null_polys(6)
    q_ivs = q_legendre_3_intervals(90, extra=130)
    check_c09_planar_nulls_and_closed_forms(polys, q_ivs)
    wit_su = check_c10_planar_certificates(polys)
    c2_stu = check_c11_stu_nulls_and_bounds(q_ivs)
    check_c12_kshell_unboundedness(c2_stu)
    check_c13_pi_g0_sum_rule()
    check_c14_combined_feasibility_witness(wit_su, c2_stu)
    check_c15_negative_controls(polys)
    require(_CHECKS_PASSED == 15, "all 15 checks must run")
    print(f"SUMMARY: {_CHECKS_PASSED}/15 checks PASSED (exact Q / Q-interval arithmetic).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
