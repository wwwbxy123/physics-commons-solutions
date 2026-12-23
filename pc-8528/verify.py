"""Standalone exact-arithmetic verifier for PC-8528.

Uses only the Python 3.10+ standard library (collections, fractions) and
exact integer / Fraction arithmetic. No floating-point numbers, no external
packages, no file I/O, no network access, and no randomness.

Sections 1-4 perform all proof-critical exact verifications (plus exact
checks of quoted literature comparison constants and negative-control checks).
Sections 5-6 perform deterministic finite-lattice consistency checks that are
not invoked as proof steps.

Run:
    python3 -I -B verify.py
"""

from __future__ import annotations

from collections import defaultdict, deque
from fractions import Fraction

BITS = 80
ONE = Fraction(1)
ZERO = Fraction(0)

# Hexagonal lattice H = (Z^2 x {0, 1}) dual to triangular lattice T = Z^2.
# T basis: e_1 = (1, 0), e_2 = (1/2, sqrt(3)/2).
# CCW unit vectors of T:
TDIRS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))

V0 = (0, 0, 0)
U0 = (0, 0, 1)
V1 = (-1, 0, 1)
V2 = (0, -1, 1)
U1 = (1, 0, 0)
U2 = (0, 1, 0)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


# ---------------------------------------------------------------------------
# Exact integer and directed-rounding Fraction arithmetic
# ---------------------------------------------------------------------------

def iroot_floor(a: int, k: int) -> int:
    """Return exact floor(a**(1/k)) for integers a >= 0, k >= 1."""
    require(a >= 0 and k >= 1, "iroot_floor domain")
    if a == 0:
        return 0
    if k == 1:
        return a
    x = 1 << ((a.bit_length() + k - 1) // k)
    km1 = k - 1
    while True:
        nx = (km1 * x + a // (x ** km1)) // k
        if nx >= x:
            break
        x = nx
    require(x ** k <= a < (x + 1) ** k, "iroot_floor postcondition")
    return x


def iroot_ceil(a: int, k: int) -> int:
    """Return exact ceil(a**(1/k)) for integers a >= 0, k >= 1."""
    r = iroot_floor(a, k)
    return r if r ** k == a else r + 1


def frac_lo(q: Fraction, bits: int = BITS) -> Fraction:
    """Return r = m / 2**bits with r <= q (for q >= 0)."""
    require(q >= 0, "frac_lo domain")
    m = (q.numerator << bits) // q.denominator
    return Fraction(m, 1 << bits)


def frac_hi(q: Fraction, bits: int = BITS) -> Fraction:
    """Return r = m / 2**bits with r >= q (for q >= 0)."""
    require(q >= 0, "frac_hi domain")
    m = ((q.numerator << bits) + q.denominator - 1) // q.denominator
    return Fraction(m, 1 << bits)


def frac_root_lo(q: Fraction, k: int, bits: int = BITS) -> Fraction:
    """Return r = m / 2**bits with r >= 0 and r**k <= q."""
    require(q >= 0 and k >= 1, "frac_root_lo domain")
    scaled = q.numerator << (k * bits)
    m = iroot_floor(scaled // q.denominator, k)
    require((m ** k) * q.denominator <= scaled, "frac_root_lo postcondition")
    return Fraction(m, 1 << bits)


def frac_root_hi(q: Fraction, k: int, bits: int = BITS) -> Fraction:
    """Return r = m / 2**bits with r >= 0 and r**k >= q."""
    require(q >= 0 and k >= 1, "frac_root_hi domain")
    scaled = q.numerator << (k * bits)
    m = iroot_ceil((scaled + q.denominator - 1) // q.denominator, k)
    require((m ** k) * q.denominator >= scaled, "frac_root_hi postcondition")
    return Fraction(m, 1 << bits)


def fmt_dec_hi(q: Fraction, digits: int) -> str:
    """Format a nonnegative Fraction rounded UP to `digits` decimal places."""
    require(q >= 0 and digits >= 0, "fmt_dec_hi domain")
    scale = 10 ** digits
    m = (q.numerator * scale + q.denominator - 1) // q.denominator
    require(q <= Fraction(m, scale), "fmt_dec_hi postcondition")
    if digits == 0:
        return str(m)
    ip, fp = divmod(m, scale)
    return f"{ip}.{fp:0{digits}d}"


def fmt_hist(h: dict[int, int]) -> str:
    return "{" + ", ".join(f"{k}:{h[k]}" for k in sorted(h)) + "}"


# ---------------------------------------------------------------------------
# Lattice primitives
# ---------------------------------------------------------------------------

def h_nbrs(v: tuple[int, int, int]) -> tuple[tuple[int, int, int], ...]:
    i, j, s = v
    if s == 0:
        return ((i, j, 1), (i - 1, j, 1), (i, j - 1, 1))
    return ((i, j, 0), (i + 1, j, 0), (i, j + 1, 0))


def t_nbrs(z: tuple[int, int]) -> tuple[tuple[int, int], ...]:
    a, b = z
    return tuple((a + da, b + db) for da, db in TDIRS)


def t_col(z: tuple[int, int]) -> int:
    return (z[0] - z[1]) % 3


def v_faces(v: tuple[int, int, int]) -> tuple[tuple[int, int], ...]:
    i, j, s = v
    if s == 0:
        return ((i, j), (i + 1, j), (i, j + 1))
    return ((i + 1, j), (i, j + 1), (i + 1, j + 1))


def f_verts_ccw(z: tuple[int, int]) -> tuple[tuple[int, int, int], ...]:
    """Return the 6 vertices bordering hexagon z in CCW cyclic order."""
    a, b = z
    return (
        (a, b, 0),
        (a - 1, b, 1),
        (a - 1, b, 0),
        (a - 1, b - 1, 1),
        (a, b - 1, 0),
        (a, b - 1, 1),
    )


def canon_edge(
    u: tuple[int, int, int], v: tuple[int, int, int]
) -> tuple[tuple[int, int, int], tuple[int, int, int]]:
    return (u, v) if u < v else (v, u)


def f_edges(z: tuple[int, int]) -> list[tuple[tuple[int, int, int], tuple[int, int, int]]]:
    vs = f_verts_ccw(z)
    return [canon_edge(vs[k], vs[(k + 1) % 6]) for k in range(6)]


def opp_face(
    v: tuple[int, int, int], w: tuple[int, int, int]
) -> tuple[int, int]:
    """Unique hexagon bordering w and not v, for adjacent v, w in H."""
    fv = v_faces(v)
    res = [z for z in v_faces(w) if z not in fv]
    require(len(res) == 1, "opp_face requires adjacent vertices")
    return res[0]


def turn_bit_raw(
    prev: tuple[int, int, int],
    cur: tuple[int, int, int],
    nxt: tuple[int, int, int],
) -> int:
    """Return 1 for left turn (+60 deg), 0 for right turn (-60 deg)."""
    nb = h_nbrs(cur)
    a = nb.index(prev)
    b = nb.index(nxt)
    diff = (b - a) % 3
    require(diff in (1, 2), "turn_bit_raw backtrack")
    return 1 if diff == 2 else 0


def edge_dual_faces(
    u: tuple[int, int, int], v: tuple[int, int, int]
) -> tuple[tuple[int, int], tuple[int, int]]:
    fu = v_faces(u)
    common = [z for z in v_faces(v) if z in fu]
    require(len(common) == 2, "edge_dual_faces requires adjacent vertices")
    return (common[0], common[1])


def x2_coord(v: tuple[int, int, int]) -> int:
    """Return exact 2 * x(v) where e_1 = (1, 0), e_2 = (1/2, sqrt(3)/2)."""
    i, j, s = v
    # x((i,j,0)) = i + j/2 + 1/2, x((i,j,1)) = i + j/2 + 1
    return 2 * i + j + 1 + s


def y_scaled(v: tuple[int, int, int]) -> int:
    """Return exact (2*sqrt(3)) * y(v): y(e_2) = sqrt(3)/2 -> 3, (e_1+e_2)/3 -> 1."""
    _, j, s = v
    return 3 * j + 1 + s


# ---------------------------------------------------------------------------
# Section 1: Theorem 1 exact rational certifications & auxiliary constants
# ---------------------------------------------------------------------------

def t1_upper_bound(
    n: int,
    x: Fraction,
    p: int,
    q_th: int,
    mu_hi: Fraction,
    rho: Fraction = ONE,
    m_max: int = 160,
) -> Fraction:
    """Certified rational upper bound on sum_{m>=1} ((rho * mu^{1-theta} * x)^m / Z_m^{1/6})^{1/theta}.

    Requires n >= 1, x > 0, n * x**2 >= 1, 1 <= p <= q_th (theta = p / q_th),
    rho >= 1, and mu_hi >= sqrt(2 + sqrt(2)).
    """
    require(n >= 1 and x > 0 and 1 <= p <= q_th and rho >= ONE, "t1_upper_bound domain")
    x2 = x * x
    x4 = x2 * x2
    x6 = x4 * x2
    require(n * x2 >= ONE, "t1_upper_bound requires n * x^2 >= 1")
    disc = (ONE - x4) ** 2 + 4 * n * x6
    half_tr = (ONE + x4) / Fraction(2)
    lam_lo = frac_lo((ONE + x4 + frac_root_lo(disc, 2)) / Fraction(2))
    require(lam_lo > half_tr, "lam_lo above half trace")
    require((2 * lam_lo - ONE - x4) ** 2 <= disc, "lam_lo <= lambda_+")

    # Lower bounds r_m <= Z_m(n, x) / lam_lo**m using nonnegative recurrence.
    a_lo = frac_lo((ONE + x4) / lam_lo)
    b_lo = frac_lo((n * x6 - x4) / (lam_lo * lam_lo))
    require(a_lo >= 0 and b_lo >= 0, "nonnegative recurrence coefficients")
    r_prev2 = ONE
    r_prev1 = frac_lo((ONE + n * x6) / lam_lo)
    r_vals = [r_prev2, r_prev1]
    for _ in range(2, m_max + 1):
        rn = frac_lo(a_lo * r_prev1 + b_lo * r_prev2)
        require(rn > 0, "r_m positive")
        r_vals.append(rn)
        r_prev2, r_prev1 = r_prev1, rn

    lam16_lo = frac_root_lo(lam_lo, 6)
    require(lam16_lo > 0 and lam16_lo ** 6 <= lam_lo, "lam16_lo check")
    if p == q_th:
        mu_fac = ONE
    else:
        mu_fac = frac_root_hi(mu_hi ** (q_th - p), q_th)
        require(mu_fac ** q_th >= mu_hi ** (q_th - p), "mu_fac check")

    base_hi = frac_hi(rho * mu_fac * x / lam16_lo)
    require(base_hi < ONE, f"t1 base_hi >= 1 at n={n}, x={x}, theta={p}/{q_th}")
    if p == q_th:
        q_hi = base_hi
    else:
        q_hi = frac_hi(frac_root_hi(base_hi, p) ** q_th)
    require(q_hi < ONE, f"t1 q_hi >= 1 at n={n}, x={x}, theta={p}/{q_th}")

    total = ZERO
    qm = ONE
    for m in range(1, m_max + 1):
        qm = frac_hi(qm * q_hi)
        r6_lo = frac_root_lo(r_vals[m], 6)
        if p == q_th:
            rm_lo = r6_lo
        else:
            rm_lo = frac_lo(frac_root_lo(r6_lo, p) ** q_th)
        require(rm_lo > 0, "rm_lo positive")
        total += frac_hi(qm / rm_lo)
    # Tail m >= m_max + 1: since n*x^2 >= 1, Z_m >= lambda_+^m >= lam_lo^m.
    qm = frac_hi(qm * q_hi)
    total += frac_hi(qm / (ONE - q_hi))
    return total


def section1_theorem1_and_constants() -> None:
    print("=== SECTION 1: Theorem 1 thresholds and exact constants (proof-critical) ===")
    s2_hi = frac_root_hi(Fraction(2), 2)
    mu_hi = frac_root_hi(Fraction(2) + s2_hi, 2)
    require(mu_hi > 0 and mu_hi ** 2 > 2 and (mu_hi ** 2 - 2) ** 2 >= 2, "mu_hi >= sqrt(2+sqrt(2))")

    s3_lo = frac_root_lo(Fraction(3), 2)
    inv_s3_hi = frac_hi(ONE / s3_lo)
    require(inv_s3_hi > 0 and 3 * inv_s3_hi ** 2 >= ONE, "inv_s3_hi >= 1/sqrt(3)")

    s2_lo = frac_root_lo(Fraction(2), 2)
    inv_s2_hi = frac_hi(ONE / s2_lo)
    require(inv_s2_hi > 0 and 2 * inv_s2_hi ** 2 >= ONE, "inv_s2_hi >= 1/sqrt(2)")

    # Check n >= 158 implies n^(1/6) - n^(1/18) - 1 > 0, and n = 157 gives < 0.
    s_pos = Fraction(132472, 100000)
    require(s_pos ** 3 > s_pos + ONE and s_pos ** 18 < 158, "n=158 witness")
    s_neg = Fraction(132471, 100000)
    require(s_neg ** 3 < s_neg + ONE and s_neg ** 18 > 157, "n=157 witness")
    print(f"n>=158 witness: s={s_pos} satisfies s^3 > s+1 and s^18 < 158; n=157 gives < 0 [OK]")

    # Check (10 * sqrt(2) * e)^15 > 5.91 * 10^23 and 27 * (...) > 1.59 * 10^25.
    fact = 1
    e_lo = ZERO
    for j in range(15):
        if j > 0:
            fact *= j
        e_lo += Fraction(1, fact)
    e_hi = e_lo + Fraction(1, 14 * fact)
    dcpss_lo = (10 * s2_lo * e_lo) ** 15
    dcpss_hi = (10 * s2_hi * e_hi) ** 15
    require(dcpss_lo > Fraction(591, 100) * (10 ** 23), "DCPSS lower bound")
    require(dcpss_hi < Fraction(592, 100) * (10 ** 23), "DCPSS upper bound")
    require(27 * dcpss_lo > Fraction(159, 100) * (10 ** 25), "DCPSS*27 lower bound")
    require(27 * dcpss_hi < Fraction(160, 100) * (10 ** 25), "DCPSS*27 upper bound")
    print(
        f"DCPSS (10*sqrt(2)*e)^15 in (5.91e23, 5.92e23); "
        f"27*(10*sqrt(2)*e)^15 in (1.59e25, 1.60e25) [OK]"
    )

    # Check Glazman-Manolescu (arXiv:1810.11302v2, Lemmas 4.1-4.2) eps(n) upper bounds:
    # For fixed x in (0, 1), tilde_x is strictly increasing in M = max((n-1)^2, (n-1)^(-2)) >= 1.
    # Verify that at x = 1/sqrt(3) + eps_ub (using a lower bound x_lo on x), tilde_x > 1/sqrt(3).
    s3_hi = frac_root_hi(Fraction(3), 2)
    inv_s3_lo = frac_lo(ONE / s3_hi)
    require(3 * inv_s3_lo ** 2 <= ONE, "inv_s3_lo <= 1/sqrt(3)")
    for label, m_val, eps_ub in (
        ("all n>1 (M>=1)", ONE, Fraction(44, 10 ** 6)),
        ("all n>=16 (M>=225)", Fraction(225), Fraction(2, 10 ** 7)),
    ):
        x_lo = inv_s3_lo + eps_ub
        x_hi = inv_s3_hi + eps_ub
        # Lower bound on alpha for x in [x_lo, x_hi]: alpha decreases in x, so evaluate at x_hi.
        alpha_lo = frac_root_lo(m_val / ((x_hi / Fraction(2)) ** 6 + m_val), 6)
        # Upper bound on (1 - alpha) / alpha:
        eta_hi = (ONE - alpha_lo) / alpha_lo
        # Lower bound on tilde_x / (1 - tilde_x) at x = 1/sqrt(3) + eps_ub:
        denom_hi = ONE + ((ONE + x_hi) / (2 * (ONE - x_hi))) * eta_hi
        ratio_lo = (x_lo / (ONE - x_lo)) / denom_hi
        tx_lo = ratio_lo / (ONE + ratio_lo)
        require(tx_lo > inv_s3_hi, f"GM tilde_x > 1/sqrt(3) for {label}")
        print(f"GM Lemmas 4.1-4.2 ({label}): at x = 1/sqrt(3) + {eps_ub}, tilde_x > 1/sqrt(3) [OK]")

    # Also verify 0.578 - 1/sqrt(3) > 6.4e-4.
    require(Fraction(289, 500) - inv_s3_hi > Fraction(64, 10 ** 5), "0.578 margin")

    # Table 1: Theorem 1 certified integer thresholds (M = 160).
    rows = (
        ("1/sqrt(3)", inv_s3_hi, 16, 1, 50, 54),
        ("0.578", Fraction(289, 500), 16, 1, 50, 54),
        ("0.58", Fraction(29, 50), 17, 1, 50, 55),
        ("0.6", Fraction(3, 5), 27, 1, 25, 68),
        ("0.65", Fraction(13, 20), 52, 11, 100, 101),
        ("1/sqrt(2)", inv_s2_hi, 85, 9, 50, 142),
        ("0.8", Fraction(4, 5), 155, 29, 100, 222),
        ("1", ONE, 401, 12, 25, 481),
        ("1.5", Fraction(3, 2), 1870, 83, 100, 1908),
        ("5/3", Fraction(5, 3), 2711, 91, 100, 2724),
        ("2", Fraction(2), 5092, 1, 1, 5092),
        ("3", Fraction(3), 22254, 1, 1, 22254),
        ("5", Fraction(5), 177850, 1, 1, 177850),
        ("10", Fraction(10), 4370155, 1, 1, 4370155),
    )
    print("Table 1 (M=160, all upper bounds rounded UP to 10 decimal places):")
    for lbl, xh, nh, p, qth, n1 in rows:
        uh = t1_upper_bound(nh, xh, p, qth, mu_hi, ONE, 160)
        u1 = t1_upper_bound(n1, xh, 1, 1, mu_hi, ONE, 160)
        require(uh < ONE, f"T1 Holder failed at x={lbl}, n={nh}")
        require(u1 < ONE, f"T1 plain failed at x={lbl}, n={n1}")
        th_str = "1" if p == qth else f"{p}/{qth}"
        print(
            f"  x={lbl:9s} | n_theta={nh:7d} theta={th_str:6s} F_theta<={fmt_dec_hi(uh, 10)}"
            f" | n_1={n1:7d} F_1<={fmt_dec_hi(u1, 10)} [OK]"
        )

    # Explicit rho > 1 at crossover x = 5/3, n = 2724 for F_1.
    rho_cross = Fraction(200001, 200000)
    u_cross = t1_upper_bound(2724, Fraction(5, 3), 1, 1, mu_hi, rho_cross, 160)
    require(u_cross < ONE, "T1 crossover rho failed")
    print(
        f"Crossover F_1(2724, 5/3) with rho={rho_cross}: "
        f"g(rho)<={fmt_dec_hi(u_cross, 10)} < 1 [OK]"
    )

    # Closed-form check at x = 1, 2: (1+1+1)^6 = 729, (2 + 2^(1/3) + 1)^6 in (5975, 5976).
    require((1 + 1 + 1) ** 6 == 729, "closed form x=1")
    c2_lo = frac_root_lo(Fraction(2), 3)
    c2_hi = frac_root_hi(Fraction(2), 3)
    require((3 + c2_lo) ** 6 > 5975 and (3 + c2_hi) ** 6 < 5976, "closed form x=2")
    print("Closed-form examples: (1+1+1)^6 = 729; (2+2^(1/3)+1)^6 in (5975, 5976) [OK]")

    # Negative controls: confirm n_1 - 1 does NOT pass at x = 1 and x = 5/3.
    require(t1_upper_bound(480, ONE, 1, 1, mu_hi, ONE, 160) > ONE, "neg ctrl x=1")
    require(t1_upper_bound(2723, Fraction(5, 3), 1, 1, mu_hi, ONE, 160) > ONE, "neg ctrl x=5/3")
    print("Negative controls: F_1 upper bound > 1 at (480, 1) and (2723, 5/3) [OK]")


# ---------------------------------------------------------------------------
# Section 2: Lattice geometry, Lemma 3.3 gap check, and Lemma 3.4 (10-gons)
# ---------------------------------------------------------------------------

def section2_geometry_and_10gons() -> None:
    print("=== SECTION 2: Lattice coordinates, run-gap, and 10-gon lemma (proof-critical) ===")
    # Verify f_verts_ccw forms a CCW 6-cycle and matches v_faces and t_col.
    vs = f_verts_ccw((0, 0))
    for k in range(6):
        u, v, w = vs[(k - 1) % 6], vs[k], vs[(k + 1) % 6]
        require(v in h_nbrs(u) and (0, 0) in v_faces(v), "f_verts_ccw incidence")
        require(turn_bit_raw(u, v, w) == 1, "f_verts_ccw left turn")
    # Signed area (in scaled coords) strictly positive -> CCW.
    area2 = sum(
        x2_coord(vs[k]) * y_scaled(vs[(k + 1) % 6])
        - x2_coord(vs[(k + 1) % 6]) * y_scaled(vs[k])
        for k in range(6)
    )
    require(area2 > 0, "f_verts_ccw orientation")
    # Verify x2_coord changes by at most 1 (i.e. |dx| <= 1/2) on every edge, and +1 along R(u).
    for v in ((0, 0, 0), (0, 0, 1)):
        for w in h_nbrs(v):
            require(abs(x2_coord(w) - x2_coord(v)) <= 1, "edge dx <= 1/2")
        require(sorted(t_col(z) for z in v_faces(v)) == [0, 1, 2], "proper 3-coloring")
    require(x2_coord((0, 0, 1)) - x2_coord((0, 0, 0)) == 1, "ray step s=0")
    require(x2_coord((1, 0, 0)) - x2_coord((0, 0, 1)) == 1, "ray step s=1")
    # Verify 180-deg rotation (i,j,0) <-> (-i-1,-j-1,1) preserves adjacency.
    def rot180(v: tuple[int, int, int]) -> tuple[int, int, int]:
        return (-v[0] - 1, -v[1] - 1, 1 - v[2])
    for v in ((0, 0, 0), (0, 0, 1), (2, -3, 0)):
        require(
            sorted(rot180(w) for w in h_nbrs(v)) == sorted(h_nbrs(rot180(v))),
            "rot180 automorphism",
        )
        require(
            x2_coord(rot180(v)) == -x2_coord(v) and y_scaled(rot180(v)) == -y_scaled(v),
            "rot180 Euclidean",
        )
    # Verify Lemma 2.3's 4 local cases for e_i = d_0 = (1, 0), z_i = (0, 0).
    fi_tail, fi_head = (-1, 0, 0), (-1, -1, 1)
    require(sorted(edge_dual_faces(fi_tail, fi_head)) == [(-1, 0), (0, 0)], "f_i dual")
    require(y_scaled(fi_head) < y_scaled(fi_tail), "f_i points south")
    # t_i = L -> (0, -1, 0); t_i = R -> (-1, -1, 0)
    require(turn_bit_raw(fi_tail, fi_head, (0, -1, 0)) == 1, "Lemma 2.3 t_i=L")
    require(turn_bit_raw(fi_tail, fi_head, (-1, -1, 0)) == 0, "Lemma 2.3 t_i=R")
    require(sorted(edge_dual_faces(fi_head, (0, -1, 0))) == [(0, -1), (0, 0)], "f_{i+1} L")
    require(sorted(edge_dual_faces(fi_head, (-1, -1, 0))) == [(-1, 0), (0, -1)], "f_{i+1} R")
    # LR -> (0, -2, 1) separating (1,-1) and (0,-1); RL -> (-1, -2, 1) separating (0,-1) and (-1,-1)
    require(turn_bit_raw(fi_head, (0, -1, 0), (0, -2, 1)) == 0, "Lemma 2.3 LR")
    require(sorted(edge_dual_faces((0, -1, 0), (0, -2, 1))) == [(0, -1), (1, -1)], "LR dual")
    require(turn_bit_raw(fi_head, (-1, -1, 0), (-1, -2, 1)) == 1, "Lemma 2.3 RL")
    require(sorted(edge_dual_faces((-1, -1, 0), (-1, -2, 1))) == [(-1, -1), (0, -1)], "RL dual")
    print("Lattice coordinates, orientation, ray steps, and Lemma 2.3 local cases [OK]")

    # Exhaustive check of Lemma 3.3 3-turn gap S_rem over all 512 tuples.
    e_all = {1: 1, 2: 1, 3: 1, 4: 2}
    e_fp = {1: 0, 2: 1, 4: 2}
    checked_all = 0
    checked_fp = 0
    for a1 in (1, 2, 3, 4):
        for ar in (1, 2, 3, 4):
            for cr in (0, 1):
                for c1 in (0, 1):
                    for g in range(8):
                        word = [cr] * ar + [(g >> 2) & 1, (g >> 1) & 1, g & 1] + [c1] * a1
                        runs: list[int] = []
                        cur = 0
                        for idx, bit in enumerate(word):
                            if idx == 0 or bit == word[idx - 1]:
                                cur += 1
                            else:
                                runs.append(cur)
                                cur = 1
                        runs.append(cur)
                        if all(r <= 4 for r in runs):
                            require(len(runs) >= 2, "S_rem has >= 2 runs")
                            require(
                                sum(e_all[r] for r in runs) <= e_all[a1] + e_all[ar] + 3,
                                "S_rem e_all bound",
                            )
                            checked_all += 1
                            if all(r in (1, 2, 4) for r in runs):
                                require(
                                    sum(e_fp[r] for r in runs) <= (a1 + ar + 3) // 2,
                                    "S_rem e_fp bound",
                                )
                                checked_fp += 1
    print(f"Lemma 3.3 gap check: 512 tuples ({checked_all} valid all, {checked_fp} valid FP) [OK]")

    # Verify Lemma 3.4: the 4 10-gons L_0, L_1, L_2, L_3 through V0 avoiding U0.
    zs = ((-1, 1), (-1, 0), (0, -1), (1, -1))
    tens = [set(f_verts_ccw((0, 0))) | set(f_verts_ccw(z)) for z in zs]
    u_set = {U0, U1, U2}
    expected_pairs = {
        (0, 1): ((-2, 0, 0), (-1, -1, 0)),
        (1, 0): ((-2, 1, 0), (-1, 1, 0)),
        (1, 2): ((-1, -2, 1), (0, -2, 1)),
        (2, 1): ((-2, -1, 1), (-2, 0, 1)),
        (2, 3): ((1, -2, 0), (1, -1, 0)),
        (3, 2): ((-1, -1, 0), (0, -2, 0)),
    }
    fos: list[set[tuple[int, int, int]]] = []
    for i, lv in enumerate(tens):
        require(len(lv) == 10 and V0 in lv and not (lv & u_set), f"L_{i} basic")
        par: dict[tuple[int, int, int], tuple[int, int, int]] = {}
        for v in sorted(lv):
            for w in h_nbrs(v):
                if w not in lv:
                    require(w not in par, f"L_{i} has d_L >= 2 neighbor")
                    par[w] = v
        nl = set(par)
        require(len(nl) == 8 and U0 in nl, f"L_{i} |N_H(L)| == 8")
        fo_fp: set[tuple[int, int, int]] = set()
        fo_loop: set[tuple[int, int, int]] = set()
        for w in sorted(nl - {U0}):
            fv = set(f_verts_ccw(opp_face(par[w], w)))
            fa = {y for x in fv for y in h_nbrs(x)} - fv
            if (fv & (lv | u_set)) or (fa & nl):
                fo_fp.add(w)
            if (fv & (lv | u_set)) or (fa & (nl & u_set)):
                fo_loop.add(w)
        fos.append(fo_fp)
        if i in (0, 3):
            require(len(fo_fp) == 3 and len(fo_loop) == 1, f"L_{i} forced counts")
        else:
            require(len(fo_fp) == 4 and len(fo_loop) == 0, f"L_{i} forced counts")
        # Check expected conflict pairs for L_i are disjoint from fo_loop and symmetric.
        my_pairs = [expected_pairs[(i, j)] for j in (i - 1, i + 1) if 0 <= j < 4]
        seen_p: set[tuple[int, int, int]] = set()
        for j in (i - 1, i + 1):
            if j < 0 or j >= 4:
                continue
            wa, wb = expected_pairs[(i, j)]
            require(wa in nl and wb in nl and wa != wb and wa != U0 and wb != U0, "pair in NL")
            require(wa not in fo_loop and wb not in fo_loop, "pair disjoint from fo_loop")
            require(wa not in seen_p and wb not in seen_p, "pairs disjoint")
            seen_p.add(wa)
            seen_p.add(wb)
            fva = set(f_verts_ccw(opp_face(par[wa], wa)))
            fvb = set(f_verts_ccw(opp_face(par[wb], wb)))
            require(wb not in fva and any(y in fva for y in h_nbrs(wb)), "pair a->b")
            require(wa not in fvb and any(y in fvb for y in h_nbrs(wa)), "pair b->a")
            require(wa in tens[j] and wb in tens[j], f"p_{{{i}{j}}} subset V(L_{j})")
        # Remaining free count matches base_i - 1 when one pair is resolved immediately.
        rem_i = len(nl - {U0}) - 2 * len(my_pairs)
        rem_l = len(nl - {U0} - fo_loop) - 2 * len(my_pairs)
        require(rem_i + len(my_pairs) == (6 if i in (0, 3) else 5), f"L_{i} base_I")
        require(rem_l + len(my_pairs) == 5, f"L_{i} base_L")

    # Verify all 10 FP overlap pairs (i != j, {i, j} != {0, 3}).
    extra_witnesses = {
        (0, 2): (-1, -1, 0),
        (1, 3): (0, -2, 1),
        (2, 0): (-2, 0, 1),
        (3, 1): (-1, -1, 0),
    }
    for i in range(4):
        for j in range(4):
            if i != j and {i, j} != {0, 3}:
                ov = fos[i] & tens[j]
                require(len(ov) >= 1, f"FP overlap ({i},{j})")
                if (i, j) in extra_witnesses:
                    require(extra_witnesses[(i, j)] in ov, f"FP witness ({i},{j})")
    print("Lemma 3.4: 4 ten-gons, 6 conflict pairs, and 10 FP overlap witnesses [OK]")


# ---------------------------------------------------------------------------
# Section 3: Exact meet-in-the-middle SAP enumeration (all <= 28, FP <= 38)
# ---------------------------------------------------------------------------

def build_ball(radius: int):
    vid: dict[tuple[int, int, int], int] = {V0: 0}
    verts: list[tuple[int, int, int]] = [V0]
    q: deque[tuple[tuple[int, int, int], int]] = deque([(V0, 0)])
    while q:
        v, d = q.popleft()
        if d == radius:
            continue
        for w in h_nbrs(v):
            if w not in vid:
                vid[w] = len(verts)
                verts.append(w)
                q.append((w, d + 1))
    n_v = len(verts)
    nbrs = [tuple(vid[w] for w in h_nbrs(v) if w in vid) for v in verts]
    bits = [1 << i for i in range(n_v)]
    nmask = [0] * n_v
    for i in range(n_v):
        m = 0
        for w in nbrs[i]:
            m |= bits[w]
        nmask[i] = m
    return vid, verts, nbrs, bits, nmask


def section3_enumerate_saps() -> tuple[
    dict[int, dict[int, int]],
    dict[int, dict[int, int]],
    dict[int, dict[int, int]],
]:
    print("=== SECTION 3: Exact SAP enumeration (proof-critical) ===")
    # Max cycle length 38 -> max dist from V0 is 19; N_H(L) <= 20; V(z) <= 23;
    # N_H(V(z)) <= 24. Radius 25 guarantees zero boundary clipping.
    vid, verts, nbrs, bits, nmask = build_ball(25)
    v0i, u0i, v1i, v2i, u1i, u2i = (
        vid[V0], vid[U0], vid[V1], vid[V2], vid[U1], vid[U2]
    )
    u0m = bits[u0i]
    u12m = bits[u1i] | bits[u2i]
    um = u0m | u12m

    fmask_cache: dict[tuple[int, int], tuple[int, int]] = {}

    def get_fmasks(z: tuple[int, int]) -> tuple[int, int]:
        res = fmask_cache.get(z)
        if res is None:
            fm = 0
            fa = 0
            for v in f_verts_ccw(z):
                vi = vid[v]
                require(len(nbrs[vi]) == 3, "ball clipping in get_fmasks")
                fm |= bits[vi]
                fa |= nmask[vi]
            res = (fm, fa & ~fm)
            fmask_cache[z] = res
        return res

    opp_tbl: dict[tuple[int, int], tuple[int, int]] = {}
    for vi, v in enumerate(verts):
        fv = v_faces(v)
        for wi in nbrs[vi]:
            for z in v_faces(verts[wi]):
                if z not in fv:
                    opp_tbl[(vi, wi)] = z
                    break

    def enum_saws(start: int, other: int, k_max: int, fp_prune: bool, allow_u0: bool = False):
        by_len = [defaultdict(list) for _ in range(k_max + 1)]
        forb = bits[v0i] | bits[other]
        if not allow_u0:
            forb |= u0m
        if fp_prune:
            forb |= u12m
        bo = bits[other]

        def rec(prev: int, cur: int, mask: int, m1: int, m2: int, d: int) -> None:
            if fp_prune and (m2 & ~mask & ~nmask[cur] & ~bo):
                # Some vertex outside mask U {other} has >= 2 neighbors in
                # {v0, start, ..., prev}, each already of degree 2 in L;
                # hence it has >= 2 vacant incident edges and cannot have degree 2.
                return
            by_len[d][cur].append((mask, m1, m2))
            if d == k_max:
                return
            mf = mask | forb
            for nxt in nbrs[cur]:
                if nxt == prev:
                    continue
                bn = bits[nxt]
                if mf & bn:
                    continue
                nm = nmask[nxt]
                rec(cur, nxt, mask | bn, m1 | nm, m2 | (m1 & nm), d + 1)

        im = bits[v0i] | bits[start]
        rec(v0i, start, im, nmask[v0i] | nmask[start], nmask[v0i] & nmask[start], 0)
        return by_len

    def eff_count(
        d1_list: list[tuple[int, tuple[int, int], int, int]],
        l_mask: int,
        nl_mask: int,
        is_loop: bool,
    ) -> int:
        lu = l_mask | (um if is_loop else u0m)
        nlu = (nl_mask & um) if is_loop else 0
        groups: dict[tuple[int, int], tuple[tuple[int, int, int], int, int] | None] = {}
        for yi, z, fm, fa in d1_list:
            if fm & lu:
                continue
            if nlu and (fa & nlu):
                continue
            groups[z] = None if z in groups else (verts[yi], yi, fa)
        multi = 0
        sing: list[tuple[tuple[int, int, int], int, int]] = []
        for val in groups.values():
            if val is None:
                multi += 1
            else:
                sing.append(val)
        # Canonical lexicographic order by (i, j, s) for greedy matching.
        sing.sort()
        ns = len(sing)
        used = [False] * ns
        pairs = 0
        for i in range(ns):
            if used[i]:
                continue
            _, yi, fai = sing[i]
            bi = bits[yi]
            for j in range(i + 1, ns):
                if used[j]:
                    continue
                _, yj, faj = sing[j]
                if (fai & bits[yj]) and (faj & bi):
                    used[i] = used[j] = True
                    pairs += 1
                    break
        return multi + ns - pairs

    # Check short cycles ell = 4, 6, 8 even when u0 is allowed in L.
    a_short = enum_saws(v1i, v2i, 3, False, allow_u0=True)
    b_short = enum_saws(v2i, v1i, 3, False, allow_u0=True)
    short_cnts = {}
    for ell in (4, 6, 8):
        k = (ell - 2) // 2
        cnt = 0
        for w, la in a_short[k].items():
            lb = b_short[k].get(w)
            if not lb:
                continue
            shared = bits[v0i] | bits[w]
            for ma, _, _ in la:
                ma0 = ma ^ shared
                for mb, _, _ in lb:
                    if not (ma0 & mb):
                        cnt += 1
        short_cnts[ell] = cnt
    require(short_cnts == {4: 0, 6: 1, 8: 0}, f"unexpected short cycles: {short_cnts}")
    print("Short cycles through (V1, V0, V2) (allowing U0): ell=4:0, ell=6:1, ell=8:0 [OK]")

    # Unpruned enumeration of all SAPs through V0 avoiding U0 for ell = 10..28.
    a_all = enum_saws(v1i, v2i, 13, False)
    b_all = enum_saws(v2i, v1i, 13, False)
    ac: dict[int, dict[int, int]] = {}
    lc: dict[int, dict[int, int]] = {}
    fc_unpruned: dict[int, dict[int, int]] = {}
    for ell in range(10, 29, 2):
        k = (ell - 2) // 2
        ha: dict[int, int] = defaultdict(int)
        hl: dict[int, int] = defaultdict(int)
        hf: dict[int, int] = defaultdict(int)
        for w, la in a_all[k].items():
            lb = b_all[k].get(w)
            if not lb:
                continue
            shared = bits[v0i] | bits[w]
            nshared = nmask[v0i] | nmask[w]
            for ma, m1a, m2a in la:
                ma0 = ma ^ shared
                m1a_ns = m1a & ~nshared
                for mb, m1b, m2b in lb:
                    if ma0 & mb:
                        continue
                    l_mask = ma | mb
                    nl_mask = (m1a | m1b) & ~l_mask
                    d2 = (m2a | m2b | (m1a_ns & m1b)) & ~l_mask
                    chk = nshared & nl_mask & ~d2
                    while chk:
                        lsb = chk & -chk
                        chk ^= lsb
                        if (nmask[lsb.bit_length() - 1] & l_mask).bit_count() >= 2:
                            d2 |= lsb
                    d1m = nl_mask & ~d2 & ~u0m
                    d1_list = []
                    while d1m:
                        lsb = d1m & -d1m
                        d1m ^= lsb
                        yi = lsb.bit_length() - 1
                        pi = (nmask[yi] & l_mask).bit_length() - 1
                        z = opp_tbl[(pi, yi)]
                        fm, fa = get_fmasks(z)
                        d1_list.append((yi, z, fm, fa))
                    ha[eff_count(d1_list, l_mask, nl_mask, False)] += 1
                    if not (l_mask & u12m):
                        hl[eff_count(d1_list, l_mask, nl_mask, True)] += 1
                        if d2 == 0:
                            lu = l_mask | um
                            fz = {
                                z
                                for _, z, fm, fa in d1_list
                                if not (fm & lu) and not (fa & nl_mask)
                            }
                            hf[len(fz)] += 1
        ac[ell] = dict(sorted(ha.items()))
        lc[ell] = dict(sorted(hl.items()))
        fc_unpruned[ell] = dict(sorted(hf.items()))

    require(sum(ac[10].values()) == 4 and ac[10] == {5: 2, 6: 2} and lc[10] == {5: 4}, "ell=10")

    # FP-pruned enumeration for ell = 10..38, cross-checked against unpruned on 10..28.
    a_fp = enum_saws(v1i, v2i, 18, True)
    b_fp = enum_saws(v2i, v1i, 18, True)
    fc: dict[int, dict[int, int]] = {}
    for ell in range(10, 39, 2):
        k = (ell - 2) // 2
        hf = defaultdict(int)
        for w, la in a_fp[k].items():
            lb = b_fp[k].get(w)
            if not lb:
                continue
            shared = bits[v0i] | bits[w]
            nshared = nmask[v0i] | nmask[w]
            for ma, m1a, m2a in la:
                ma0 = ma ^ shared
                m1a_ns = m1a & ~nshared
                for mb, m1b, m2b in lb:
                    if ma0 & mb:
                        continue
                    l_mask = ma | mb
                    if (m2a | m2b | (m1a_ns & m1b)) & ~l_mask:
                        continue
                    bad = False
                    chk = nshared & ~l_mask
                    while chk:
                        lsb = chk & -chk
                        chk ^= lsb
                        if (nmask[lsb.bit_length() - 1] & l_mask).bit_count() >= 2:
                            bad = True
                            break
                    if bad:
                        continue
                    nl_mask = (m1a | m1b) & ~l_mask
                    lu = l_mask | um
                    fz = set()
                    rem = nl_mask & ~um
                    while rem:
                        lsb = rem & -rem
                        rem ^= lsb
                        yi = lsb.bit_length() - 1
                        pi = (nmask[yi] & l_mask).bit_length() - 1
                        z = opp_tbl[(pi, yi)]
                        fm, fa = get_fmasks(z)
                        if (fm & lu) or (fa & nl_mask):
                            continue
                        fz.add(z)
                    hf[len(fz)] += 1
        fc[ell] = dict(sorted(hf.items()))
        if ell <= 28:
            require(fc[ell] == fc_unpruned[ell], f"FP cross-check mismatch at ell={ell}")

    print("FP-pruned vs unpruned histograms match identically for all ell=10..28 [OK]")
    print("Finite-x histograms (ell=10..28; ac = type I, lc = type L):")
    for ell in range(10, 29, 2):
        print(
            f"  ell={ell:2d} |all|={sum(ac[ell].values()):5d} ac={fmt_hist(ac[ell])}"
            f" |loop|={sum(lc[ell].values()):5d} lc={fmt_hist(lc[ell])}"
        )
    print("Fully-packed histograms (ell=10..38; fc = |free_z|):")
    for ell in range(10, 39, 2):
        print(f"  ell={ell:2d} |fp|={sum(fc[ell].values()):5d} fc={fmt_hist(fc[ell])}")
    return ac, lc, fc


# ---------------------------------------------------------------------------
# Section 4: Theorem 2 exact rational fixed-point certifications
# ---------------------------------------------------------------------------

def check_10gon_16_subsets_fin(y: Fraction, p_val: Fraction) -> tuple[Fraction, Fraction]:
    """Verify Lemma 3.4 closed-form bounds over all 16 subsets of {0,1,2,3}."""
    b_i = 2 * max(y * y, p_val * (y + ONE)) * (y ** 4)
    b_l = 2 * max(y, 2 * p_val) * (y ** 4)
    for mask in range(16):
        a = [i for i in range(4) if (mask >> i) & 1]
        si = ZERO
        sl = ZERO
        for i in a:
            has_nbr = ((i - 1) in a) or ((i + 1) in a)
            ei = 6 if i in (0, 3) else 5
            si += (p_val * (y ** (ei - 1))) if has_nbr else (y ** ei)
            sl += (p_val * (y ** 4)) if has_nbr else (y ** 5)
        require(si <= b_i, "10-gon subset bound I")
        require(sl <= b_l, "10-gon subset bound L")
    return b_i, b_l


def check_10gon_16_subsets_fp(g: Fraction) -> Fraction:
    y = ONE + g
    bound = 2 * (y ** 4)
    for mask in range(16):
        a = [i for i in range(4) if (mask >> i) & 1]
        s = ZERO
        for i in a:
            has_ov = any(j != i and {i, j} != {0, 3} for j in a)
            ef = 4 if i in (0, 3) else 3
            s += (g if has_ov else ONE) * (y ** ef)
        require(s <= bound, "10-gon FP subset bound")
    return bound


def eval_t2_fp_upper(
    n: int,
    g: Fraction,
    r_star: Fraction,
    rho: Fraction,
    fc: dict[int, dict[int, int]],
) -> tuple[Fraction, Fraction, Fraction]:
    require(n >= 1 and ZERO < g <= Fraction(1, 2) and r_star > ONE and rho > ONE, "fp domain")
    y = ONE + g
    require(r_star ** 4 >= r_star ** 3 + y * (r_star ** 2) + y ** 2, "fp r_star poly")
    s = frac_root_lo(Fraction(n), 6)
    require(s > 0 and s ** 6 <= n, "fp n^(1/6) lo")
    q = (rho * r_star / s) ** 2
    require(q < ONE, "fp tail ratio < 1")
    b10 = check_10gon_16_subsets_fp(g)
    total = (rho ** 10 / (s ** 4)) * b10
    for ell in range(12, 39, 2):
        h = fc[ell]
        if not h:
            continue
        poly = sum((c * (y ** e) for e, c in h.items()), ZERO)
        total += (rho ** ell / (s ** (ell - 6))) * poly
    c_fp = ZERO
    for a1 in (1, 2, 3, 4):
        for ar in (1, 2, 3, 4):
            c_fp += (y ** ((a1 + ar + 3) // 2)) / (r_star ** (a1 + ar))
    tail = c_fp * (r_star ** 37) * (rho ** 40 / (s ** 34)) / (ONE - q)
    return total + tail, tail, c_fp


def section4_theorem2(
    ac: dict[int, dict[int, int]],
    lc: dict[int, dict[int, int]],
    fc: dict[int, dict[int, int]],
) -> None:
    print("=== SECTION 4: Theorem 2 fixed-point certificates (proof-critical) ===")
    # (label, x, n, G_I, G_L, r_star, rho)
    rows = (
        ("5/3", Fraction(5, 3), 2724, Fraction(47, 100), Fraction(4443, 10000), Fraction(24292, 10000), Fraction(10001, 10000)),
        ("2", Fraction(2), 1814, Fraction(4195, 10000), Fraction(393, 1000), Fraction(23728, 10000), Fraction(10001, 10000)),
        ("3", Fraction(3), 1022, Fraction(3283, 10000), Fraction(2964, 10000), Fraction(22658, 10000), Fraction(100002, 100000)),
        ("5", Fraction(5), 705, Fraction(2451, 10000), Fraction(2199, 10000), Fraction(218, 100), Fraction(100005, 100000)),
        ("10", Fraction(10), 548, Fraction(1885, 10000), Fraction(1678, 10000), Fraction(2121, 1000), Fraction(100001, 100000)),
        ("100", Fraction(100), 445, Fraction(1419, 10000), Fraction(1248, 10000), Fraction(2072, 1000), Fraction(100001, 100000)),
    )
    print("Table 2a (finite x, ell_max=28, upper bounds rounded UP to 8 decimal places):")
    for lbl, x, n, gi, gl, r_star, rho in rows:
        require(ZERO < gi <= ONE and ZERO < gl <= ONE and r_star > ONE and rho > ONE, "t2 domain")
        y = ONE + gl
        require(
            r_star ** 4 >= y * (r_star ** 3 + r_star ** 2 + r_star) + y ** 2,
            f"r_star poly failed at x={lbl}",
        )
        s = frac_root_lo(Fraction(n), 6)
        require(s > 0 and s ** 6 <= n, "n^(1/6) lo")
        w_iso = rho / (s * x)
        c2 = 2 * w_iso * (ONE + gi)
        require(c2 <= ONE, f"2*w_iso*(1+G_I) > 1 at x={lbl}")
        p_val = c2 + gl
        require(p_val <= y, "P <= 1 + G_L")
        q = (rho * r_star / s) ** 2
        require(q < ONE, f"tail ratio >= 1 at x={lbl}")
        b10_i, b10_l = check_10gon_16_subsets_fin(y, p_val)
        w10 = (rho ** 10) / (s ** 4)
        tail = (y ** 3) * (r_star ** 27) * ((rho ** 30) / (s ** 24)) / (ONE - q)
        iso_term = w_iso * ((ONE + gi) ** 2)
        rhs_i = iso_term + w10 * b10_i + tail
        rhs_l = iso_term + w10 * b10_l + tail
        for ell in range(12, 29, 2):
            wl = (rho ** ell) / (s ** (ell - 6))
            pi = sum((c * (y ** e) for e, c in ac[ell].items()), ZERO)
            pl = sum((c * (y ** e) for e, c in lc[ell].items()), ZERO)
            rhs_i += wl * pi
            rhs_l += wl * pl
        require(rhs_i < gi, f"rhs_I >= G_I at x={lbl}: {fmt_dec_hi(rhs_i, 8)} vs {gi}")
        require(rhs_l < gl, f"rhs_L >= G_L at x={lbl}: {fmt_dec_hi(rhs_l, 8)} vs {gl}")
        print(
            f"  x>={lbl:3s} n>={n:4d} rho={rho} G_I={gi} G_L={gl} r*={r_star}"
            f" | 2w(1+G_I)<={fmt_dec_hi(c2, 6)} RHS_I<={fmt_dec_hi(rhs_i, 8)}"
            f" RHS_L<={fmt_dec_hi(rhs_l, 8)} tail<={fmt_dec_hi(tail, 8)} [OK]"
        )

    # Fully packed x = infinity: n >= 160, ell_max = 38.
    g_fp = Fraction(9, 40)
    r_fp = Fraction(3757, 2000)
    rho_fp = Fraction(5001, 5000)
    rhs_fp, tail_fp, c_fp = eval_t2_fp_upper(160, g_fp, r_fp, rho_fp, fc)
    require(rhs_fp < g_fp, f"FP failed: {fmt_dec_hi(rhs_fp, 8)} vs {g_fp}")
    print("Table 2b (x = infinity, ell_max=38):")
    print(
        f"  x=inf n>=160 rho={rho_fp} G={g_fp} r*={r_fp}"
        f" | C_fp<={fmt_dec_hi(c_fp, 8)} RHS<={fmt_dec_hi(rhs_fp, 8)}"
        f" tail<={fmt_dec_hi(tail_fp, 8)} [OK]"
    )
    # Negative control: n = 159 fails at the same (G, r*, rho).
    rhs_159, _, _ = eval_t2_fp_upper(159, g_fp, r_fp, rho_fp, fc)
    require(rhs_159 > g_fp, "FP neg ctrl n=159")
    print(f"Negative control: x=inf n=159 gives RHS_ub={fmt_dec_hi(rhs_159, 8)} > {g_fp} [OK]")


# ---------------------------------------------------------------------------
# Section 5: Lemma 3.3 cycle-level verification on all cycles ell = 10..18
# ---------------------------------------------------------------------------

def section5_run_cover_check(ac: dict[int, dict[int, int]]) -> None:
    print("=== SECTION 5: Lemma 3.3 check on all cycles ell=10..18 (consistency check) ===")
    # Enumerate all simple cycles x_0=V0, x_1=V1, ..., x_{ell-1}=V2 (allowing U0 in L).
    e_all = {1: 1, 2: 1, 3: 1, 4: 2}
    e_fp = {1: 0, 2: 1, 4: 2}
    y_test = Fraction(5, 4)
    r_all_test = Fraction(222, 100)
    require(r_all_test ** 4 >= y_test * (r_all_test ** 3 + r_all_test ** 2 + r_all_test) + y_test ** 2, "r_all_test")
    r_fp_test = Fraction(19, 10)
    require(r_fp_test ** 4 >= r_fp_test ** 3 + y_test * (r_fp_test ** 2) + y_test ** 2, "r_fp_test")
    c_fp_test = sum(
        (y_test ** ((a1 + ar + 3) // 2)) / (r_fp_test ** (a1 + ar))
        for a1 in (1, 2, 3, 4)
        for ar in (1, 2, 3, 4)
    )

    seen_w: dict[int, set[tuple[int, ...]]] = defaultdict(set)
    sum_all: dict[int, Fraction] = defaultdict(lambda: ZERO)
    sum_fp: dict[int, Fraction] = defaultdict(lambda: ZERO)
    total_cycles = 0
    chord_u0_cycles = 0

    path = [V0, V1]
    vis = {V0, V1}
    max_ell = 18

    def check_cycle(cyc: list[tuple[int, int, int]]) -> None:
        nonlocal total_cycles, chord_u0_cycles
        ell = len(cyc)
        total_cycles += 1
        lv = set(cyc)
        if U0 in lv:
            chord_u0_cycles += 1
        tr = [turn_bit_raw(cyc[(i - 1) % ell], cyc[i], cyc[(i + 1) % ell]) for i in range(ell)]
        w_pref = tuple(tr[: ell - 3])
        require(w_pref not in seen_w[ell], f"W not injective at ell={ell}")
        seen_w[ell].add(w_pref)
        # Third neighbor w_i of each cyc[i].
        third = []
        for i in range(ell):
            p, nx = cyc[(i - 1) % ell], cyc[(i + 1) % ell]
            ws = [w for w in h_nbrs(cyc[i]) if w != p and w != nx]
            require(len(ws) == 1, "third neighbor")
            third.append(ws[0])
        nl = {w for w in third if w not in lv}
        is_fp = all(sum(1 for nb in h_nbrs(w) if nb in lv) == 1 for w in nl)
        # Decompose cyclic turn word into maximal runs.
        st = 0
        while tr[st] == tr[0]:
            st += 1
        runs: list[tuple[int, int]] = []  # (start_idx, length)
        cur_s = st
        cur_len = 1
        for k in range(1, ell):
            idx = (st + k) % ell
            if tr[idx] == tr[(idx - 1) % ell]:
                cur_len += 1
            else:
                runs.append((cur_s, cur_len))
                cur_s = idx
                cur_len = 1
        runs.append((cur_s, cur_len))
        covered: set[tuple[int, int, int]] = set()
        ea = 0
        ef = 0
        for rs, m in runs:
            require(1 <= m <= 4, f"run length {m}")
            a = (rs - 1) % ell
            b = (rs + m) % ell
            wa, wb = third[a], third[b]
            ea += e_all[m]
            if is_fp:
                require(m in (1, 2, 4), "FP run length 3")
                ef += e_fp[m]
            if m == 1:
                require(wa != wb, "m=1 distinct")
                if wa not in lv:
                    fva = set(f_verts_ccw(opp_face(cyc[a], wa)))
                    require(wb not in fva and any(q in fva for q in h_nbrs(wb)), "m=1 a->b")
                    covered.add(wa)
                if wb not in lv:
                    fvb = set(f_verts_ccw(opp_face(cyc[b], wb)))
                    require(wa not in fvb and any(q in fvb for q in h_nbrs(wa)), "m=1 b->a")
                    covered.add(wb)
            elif m == 2:
                za = opp_face(cyc[a], wa)
                zb = opp_face(cyc[b], wb)
                require(za == zb and wa != wb and wb in h_nbrs(wa), "m=2 same hex")
                if wa not in lv:
                    covered.add(wa)
                if wb not in lv:
                    covered.add(wb)
            elif m == 3:
                require(wa == wb and wa not in lv, "m=3 forced iso")
                covered.add(wa)
                wi = third[(rs + 1) % ell]
                if wi not in lv:
                    covered.add(wi)
            else:
                require(wa == cyc[b] and wb == cyc[a], "m=4 chord")
                for off in (1, 2):
                    wi = third[(rs + off) % ell]
                    if wi not in lv:
                        covered.add(wi)
        require(covered == nl, "tasks_run does not cover N_H(L)")
        sum_all[ell] += y_test ** ea
        if is_fp:
            sum_fp[ell] += y_test ** ef

    def dfs(cur: tuple[int, int, int], depth: int) -> None:
        rem = (max_ell - 1) - depth
        di, dj = cur[0], cur[1] + 1
        if 2 * max(abs(di), abs(dj), abs(di + dj)) - 1 > rem:
            return
        for nxt in h_nbrs(cur):
            if nxt == V2:
                ell = depth + 2
                if ell >= 10:
                    path.append(V2)
                    check_cycle(path)
                    path.pop()
            elif nxt not in vis and depth + 2 < max_ell:
                vis.add(nxt)
                path.append(nxt)
                dfs(nxt, depth + 1)
                path.pop()
                vis.remove(nxt)

    dfs(V1, 1)
    require(
        total_cycles - chord_u0_cycles == sum(sum(ac[ell].values()) for ell in range(10, max_ell + 1, 2)),
        "DFS vs MITM count mismatch on ell=10..18",
    )
    for ell in range(10, max_ell + 1, 2):
        require(sum_all[ell] <= (y_test ** 3) * (r_all_test ** (ell - 3)), f"tail all {ell}")
        require(sum_fp[ell] <= c_fp_test * (r_fp_test ** (ell - 3)), f"tail fp {ell}")
    print(
        f"Checked {total_cycles} cycles (incl. {chord_u0_cycles} containing U0): "
        f"injectivity, run-cover preconditions, and tail bounds [OK]"
    )


# ---------------------------------------------------------------------------
# Section 6: Deterministic finite-lattice consistency checks (not proof steps)
# ---------------------------------------------------------------------------

class LCG:
    """Deterministic 64-bit linear congruential generator (no stdlib random)."""

    def __init__(self, seed: int) -> None:
        self.state = seed & ((1 << 64) - 1)

    def next_u64(self) -> int:
        self.state = (6364136223846793005 * self.state + 1442695040888963407) & ((1 << 64) - 1)
        return self.state

    def randbelow(self, n: int) -> int:
        return (self.next_u64() >> 16) % n


def count_loops_and_check(
    edges: set[tuple[tuple[int, int, int], tuple[int, int, int]]],
) -> tuple[int, set[tuple[int, int, int]]]:
    adj: dict[tuple[int, int, int], list[tuple[int, int, int]]] = defaultdict(list)
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    for u, nbs in adj.items():
        require(len(nbs) == 2, f"not a loop config: deg({u})={len(nbs)}")
    seen: set[tuple[int, int, int]] = set()
    loops = 0
    for u in adj:
        if u in seen:
            continue
        loops += 1
        stack = [u]
        seen.add(u)
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
    return loops, set(adj)


def z_polyhex_exact(faces: list[tuple[int, int]], n: Fraction, x: Fraction) -> Fraction:
    """Exact Z(G(faces)) by summing over all 2^|faces| face-spin subsets."""
    fe = [set(f_edges(z)) for z in faces]
    m = len(faces)
    total = ZERO
    for mask in range(1 << m):
        om: set[tuple[tuple[int, int, int], tuple[int, int, int]]] = set()
        for i in range(m):
            if (mask >> i) & 1:
                om ^= fe[i]
        nl, _ = count_loops_and_check(om)
        total += (n ** nl) * (x ** len(om))
    return total


def z_rec(m: int, n: Fraction, x: Fraction) -> Fraction:
    if m == 0:
        return ONE
    x4 = x ** 4
    x6 = x ** 6
    a, b = ONE, ONE + n * x6
    for _ in range(2, m + 1):
        a, b = b, (ONE + x4) * b + (n * x6 - x4) * a
    return b


def check_polyhex_shift_and_runs(faces: set[tuple[int, int]]) -> bool:
    """Verify boundary is a single simple cycle; if so check Lemmas 1.1, 2.1, 2.2, 2.3."""
    bd: set[tuple[tuple[int, int, int], tuple[int, int, int]]] = set()
    for z in faces:
        bd ^= set(f_edges(z))
    adj: dict[tuple[int, int, int], list[tuple[int, int, int]]] = defaultdict(list)
    for u, v in bd:
        adj[u].append(v)
        adj[v].append(u)
    if any(len(nbs) != 2 for nbs in adj.values()):
        return False
    # Trace cycle starting at min vertex, orient CCW.
    start = min(adj)
    cyc = [start, min(adj[start])]
    while True:
        cur, prev = cyc[-1], cyc[-2]
        nxt = adj[cur][0] if adj[cur][1] == prev else adj[cur][1]
        if nxt == start:
            break
        cyc.append(nxt)
    if len(cyc) != len(bd):
        return False
    ell = len(cyc)
    area2 = sum(
        x2_coord(cyc[k]) * y_scaled(cyc[(k + 1) % ell])
        - x2_coord(cyc[(k + 1) % ell]) * y_scaled(cyc[k])
        for k in range(ell)
    )
    if area2 < 0:
        cyc.reverse()
    vc = set(cyc)
    v_dc = {v for z in faces for v in f_verts_ccw(z)}
    e_dc = {e for z in faces for e in f_edges(z)}
    v_in = v_dc - vc
    # Check Lemma 1.1 ray intersection for all u in v_dc.
    for u in v_dc:
        cur = u
        hit = False
        for _ in range(ell // 2 + 1):
            if cur in vc:
                hit = True
                break
            i, j, s = cur
            cur = (i, j, 1) if s == 0 else (i + 1, j, 0)
        require(hit, "Lemma 1.1 ray intersection")
    # Check S_e induced paths, shift containment, and disjointness.
    f_in = [z for z in faces if all(v in v_in for v in f_verts_ccw(z))]
    se_lens: list[int] = []
    for dx, dy in TDIRS:
        se = {z for z in faces if (z[0] - dx, z[1] - dy) not in faces}
        v_se = {v for z in se for v in f_verts_ccw(z)}
        v_in_sh = {(i + dx, j + dy, s) for (i, j, s) in v_in}
        require(not (v_se & v_in_sh), "V(G(S_e)) meets V(H_in)+e")
        for z in f_in:
            zs = (z[0] + dx, z[1] + dy)
            require(zs in faces and set(f_edges(zs)) <= e_dc, "shifted interior face")
        seen: set[tuple[int, int]] = set()
        for z in se:
            nbs = [w for w in t_nbrs(z) if w in se]
            require(len(nbs) <= 2, "S_e deg > 2")
            if z in seen:
                continue
            comp = []
            st = [z]
            seen.add(z)
            while st:
                cur_z = st.pop()
                comp.append(cur_z)
                for w in t_nbrs(cur_z):
                    if w in se and w not in seen:
                        seen.add(w)
                        st.append(w)
            ecnt = sum(1 for a in comp for w in t_nbrs(a) if w in se) // 2
            require(ecnt == len(comp) - 1, "S_e component not an induced path")
            se_lens.append(len(comp))
    # Compare with cyclic runs of b_even and b_odd.
    # f_i = (cyc[i], cyc[i+1]), t_i = turn at cyc[i+1].
    tr = [turn_bit_raw(cyc[i], cyc[(i + 1) % ell], cyc[(i + 2) % ell]) for i in range(ell)]
    b = [1 if tr[i] != tr[(i + 1) % ell] else 0 for i in range(ell)]
    run_lens: list[int] = []
    for par in (0, 1):
        word = b[par::2]
        require(0 in word, "b_even or b_odd is all-1")
        s0 = word.index(0)
        rot = word[s0 + 1 :] + word[: s0 + 1]
        cur_m = 1
        for bit in rot:
            if bit == 1:
                cur_m += 1
            else:
                run_lens.append(cur_m)
                cur_m = 1
    require(sorted(se_lens) == sorted(run_lens), "Lemma 2.3 run multiset mismatch")
    return True


def check_repair_and_jumps() -> tuple[int, int, int]:
    """Check Lemmas 3.1 and 3.2 on a type-0 domain with 200 deterministic configs."""
    # Type-0 domain D = union of V(z) for z in T^0 with hex-norm <= 5.
    def hnorm(z: tuple[int, int]) -> int:
        return max(abs(z[0]), abs(z[1]), abs(z[0] + z[1]))

    z0_dom = sorted(
        (i, j) for i in range(-5, 6) for j in range(-5, 6)
        if hnorm((i, j)) <= 5 and t_col((i, j)) == 0
    )
    v_dom = {v for z in z0_dom for v in f_verts_ccw(z)}
    # Verify D is connected and H \ V(D) is connected (within a bounding box).
    box_z = [(i, j) for i in range(-7, 8) for j in range(-7, 8) if hnorm((i, j)) <= 7]
    v_box = {v for z in box_z for v in f_verts_ccw(z)}
    e_dom = {
        canon_edge(u, v) for u in v_dom for v in h_nbrs(u) if v in v_dom
    }
    f_dom = sorted(
        z for z in box_z if all(v in v_dom for v in f_verts_ccw(z))
    )
    bd_dom = {u for u in v_dom if any(w not in v_dom for w in h_nbrs(u))}
    # Verify D connected.
    def is_conn(vs: set[tuple[int, int, int]]) -> bool:
        if not vs:
            return False
        s0 = next(iter(vs))
        seen = {s0}
        dq = deque([s0])
        while dq:
            x = dq.popleft()
            for y in h_nbrs(x):
                if y in vs and y not in seen:
                    seen.add(y)
                    dq.append(y)
        return len(seen) == len(vs)

    require(is_conn(v_dom) and is_conn(v_box - v_dom), "type-0 domain check")

    def shift_v(v: tuple[int, int, int], dx: int) -> tuple[int, int, int]:
        return (v[0] + dx, v[1], v[2])

    def shift_e(e, dx: int):
        return canon_edge(shift_v(e[0], dx), shift_v(e[1], dx))

    # Find clusters of omega inside D = Int(gamma) (when bd_dom subset V, i.e., no
    # boundary 0-flower): flood-fill from outside D using flowers of each color!
    # A vertex is in a c-cluster iff, starting from all c-flowers, we take connected
    # components of (union of V(z) for c-flowers z) in H, fill in their finite holes
    # in H, and keep inclusion-maximal ones across c in {0, 1, 2}.
    def find_clusters(om: set):
        flowers = {0: set(), 1: set(), 2: set()}
        for z in f_dom:
            if all(e in om for e in f_edges(z)):
                flowers[t_col(z)].add(z)
        cands: list[tuple[int, set[tuple[int, int, int]]]] = []
        ext_seed = (-7, 0, 0)
        require(ext_seed in v_box and ext_seed not in v_dom, "ext_seed")
        for c in (0, 1, 2):
            fv = {v for z in flowers[c] for v in f_verts_ccw(z)}
            # Flood-fill v_box \ fv from ext_seed; complement in v_box is union of c-gardens.
            seen = {ext_seed}
            dq = deque([ext_seed])
            while dq:
                x = dq.popleft()
                for y in h_nbrs(x):
                    if y in v_box and y not in fv and y not in seen:
                        seen.add(y)
                        dq.append(y)
            inside = v_box - seen
            rem = set(inside)
            while rem:
                s0 = min(rem)
                comp = {s0}
                rem.remove(s0)
                dq = deque([s0])
                while dq:
                    x = dq.popleft()
                    for y in h_nbrs(x):
                        if y in rem:
                            rem.remove(y)
                            comp.add(y)
                            dq.append(y)
                cands.append((c, comp))
        # Keep maximal under inclusion.
        maximal = []
        for i, (ci, vi) in enumerate(cands):
            if any(j != i and vi < vj for j, (_, vj) in enumerate(cands)):
                continue
            maximal.append((ci, vi))
        return maximal

    bd_z0 = {z for z in z0_dom if any(v in bd_dom for v in f_verts_ccw(z))}
    inner_f = [z for z in f_dom if z not in bd_z0]
    rng = LCG(85282026)
    n_tested = 0
    total_jumps = 0
    total_dbl = 0
    gnd0 = {e for z in z0_dom for e in f_edges(z)}

    for trial in range(200):
        om: set = set()
        if trial < 100:
            # Greedy random packing of 0/1/2-flowers (avoiding bd_z0) to maximize jumps & dbl.
            order = list(inner_f)
            for i in range(len(order) - 1, 0, -1):
                j = rng.randbelow(i + 1)
                order[i], order[j] = order[j], order[i]
            used_v: set = set()
            # On trial 0, force a double-clustered hexagon at (0,0): 1-flower (1,0), 2-flower (-1,0).
            if trial == 0:
                order = [(1, 0), (-1, 0)] + [z for z in order if z not in ((1, 0), (-1, 0))]
            for z in order:
                if trial >= 50 and rng.randbelow(5) == 0:
                    continue
                vs = set(f_verts_ccw(z))
                if not (vs & used_v):
                    used_v |= vs
                    om |= set(f_edges(z))
        else:
            # Random face-spin config in f_dom (then drop any boundary 0-flower by flipping).
            for z in f_dom:
                if rng.randbelow(3) == 0:
                    om ^= set(f_edges(z))
            for z in sorted(bd_z0):
                if all(e in om for e in f_edges(z)):
                    om ^= set(f_edges(z))
        # Ensure no boundary 0-flower remains.
        if any(all(e in om for e in f_edges(z)) for z in bd_z0):
            continue
        clusters = find_clusters(om)
        v_cl = set().union(*(vc for _, vc in clusters)) if clusters else set()
        v_set = v_dom - v_cl
        require(bd_dom <= v_set, "bd_dom subset V")
        e_v = {canon_edge(u, v) for u in v_set for v in h_nbrs(u) if v in v_set}
        eta = om & e_v
        l_eta, v_eta = count_loops_and_check(eta)
        v_prime = v_set - v_eta

        # Check unique recovery of Ext^V(gamma) from V (within v_box).
        ext_seen = {(-7, 0, 0)}
        dq_e = deque([(-7, 0, 0)])
        while dq_e:
            x = dq_e.popleft()
            for y in h_nbrs(x):
                if y in v_box and y not in v_set and y not in ext_seen:
                    ext_seen.add(y)
                    dq_e.append(y)
        require(ext_seen == v_box - v_dom, "Ext^V(gamma) recovery failed")

        # Check Excluded-Hexagon rule, conflict consequence, forced-jump rule, and H_jump connectivity.
        j_adj: dict[tuple[int, int, int], list[tuple[int, int, int]]] = defaultdict(list)
        for u in v_set:
            for w in h_nbrs(u):
                if w in v_set:
                    j_adj[u].append(w)
                else:
                    require(canon_edge(u, w) not in om, "boundary edge not vacant")
                    zw_v = set(f_verts_ccw(opp_face(u, w)))
                    require(not (zw_v & v_set), "excluded-hex rule")
                    if u in v_eta:
                        for qv in zw_v:
                            for y in h_nbrs(qv):
                                if y not in zw_v and any(
                                    vp in v_eta and canon_edge(vp, y) not in eta
                                    for vp in h_nbrs(y)
                                ):
                                    require(y in v_prime, "conflict consequence")
            for h in v_faces(u):
                hv = f_verts_ccw(h)
                idx = hv.index(u)
                a, b = hv[(idx - 1) % 6], hv[(idx + 1) % 6]
                up = hv[(idx + 3) % 6]
                if a not in v_set and b not in v_set:
                    require(u in v_prime and up in v_prime, "forced-jump rule")
                    j_adj[u].append(up)
                    total_jumps += 1
        # Check H_jump(V) connected.
        s0 = min(v_set)
        seen = {s0}
        dq = deque([s0])
        while dq:
            x = dq.popleft()
            for y in j_adj[x]:
                if y not in seen:
                    seen.add(y)
                    dq.append(y)
        require(len(seen) == len(v_set), "H_jump(V) disconnected")

        # Apply DCPSS repair map R_gamma (up = (+1, 0), down = (-1, 0)).
        ec = {0: set(), 1: set(), 2: set()}
        for c, vc in clusters:
            for u in vc:
                for w in h_nbrs(u):
                    ec[c].add(canon_edge(u, w))
        require(not (ec[0] & ec[1]) and not (ec[0] & ec[2]) and not (ec[1] & ec[2]), "clusters disjoint")
        e1_dn = {shift_e(e, -1) for e in ec[1]}
        e2_up = {shift_e(e, 1) for e in ec[2]}
        om1_dn = {shift_e(e, -1) for e in (om & ec[1])}
        om2_up = {shift_e(e, 1) for e in (om & ec[2])}
        ov = om1_dn & om2_up
        require(len(ov) % 6 == 0, "dbl intersection multiple of 6")
        total_dbl += len(ov) // 6
        bad_e = e_dom - (ec[0] | e1_dn | e2_up)
        r_om = (om & ec[0]) | om1_dn | om2_up | (gnd0 & bad_e)
        require(r_om <= e_dom, "R(omega) subset E(D)")
        l_om, _ = count_loops_and_check(om)
        l_rom, _ = count_loops_and_check(r_om)
        require(len(r_om) - len(om) == len(v_prime), "Delta o == |V'|")
        require(6 * (l_rom - l_om) == len(v_set) - 6 * l_eta, "Delta L == |V|/6 - L(eta)")

        # Reconstruct omega from (r_om, v_set, eta) alone (no access to clusters!).
        rec_om = set(eta)
        comp_col: dict[tuple[int, int, int], int] = {}
        for u0 in v_dom - v_set:
            if u0 in comp_col:
                continue
            comp = [u0]
            seen_c = {u0}
            dq = deque([u0])
            found_c = -1
            while dq:
                x = dq.popleft()
                for y in h_nbrs(x):
                    if y in v_set:
                        z1, z2 = edge_dual_faces(x, y)
                        cc = 3 - t_col(z1) - t_col(z2)
                        if found_c == -1:
                            found_c = cc
                        else:
                            require(found_c == cc, "consistent cluster color")
                    elif y not in seen_c:
                        seen_c.add(y)
                        comp.append(y)
                        dq.append(y)
            require(found_c in (0, 1, 2), "found cluster color")
            for x in comp:
                comp_col[x] = found_c
        for e in e_dom - e_v:
            u0 = e[0] if e[0] not in v_set else e[1]
            cc = comp_col[u0]
            dx = 0 if cc == 0 else (-1 if cc == 1 else 1)
            if shift_e(e, dx) in r_om:
                rec_om.add(e)
        require(rec_om == om, "exact reconstruction of omega failed")
        n_tested += 1
    require(total_jumps % 2 == 0, "forced jumps symmetric")
    require(n_tested >= 180 and total_jumps > 0 and total_dbl > 0, "nontrivial repair coverage")
    return n_tested, total_jumps // 2, total_dbl


def section6_consistency_checks() -> None:
    print("=== SECTION 6: Finite-lattice consistency checks (not used in proof) ===")
    # 6a. Exact Z_m on straight and bent induced paths (m = 1..7).
    straight = [(k, 0) for k in range(7)]
    bent = [(0, 0), (1, 0), (1, 1), (2, 1), (2, 2), (3, 2), (3, 3)]
    for n_f, x_f in ((Fraction(3), Fraction(1, 2)), (Fraction(10), Fraction(5, 3)), (Fraction(5), Fraction(2))):
        for m in range(1, 8):
            zr = z_rec(m, n_f, x_f)
            require(z_polyhex_exact(straight[:m], n_f, x_f) == zr, f"Z_m straight m={m}")
            require(z_polyhex_exact(bent[:m], n_f, x_f) == zr, f"Z_m bent m={m}")
            if m % 2 == 1:
                j = (m + 1) // 2
                require(zr >= (n_f ** j) * (x_f ** (6 * j)), "Z_{2j-1} bound")
            else:
                j = m // 2
                require(zr >= (n_f ** j) * (x_f ** (6 * j + 4)), "Z_{2j} bound")
    # Also verify Z_m against all 2^|E| edge subsets for m = 1, 2 (6 and 11 edges).
    for m in (1, 2):
        es = sorted({e for z in straight[:m] for e in f_edges(z)})
        require(len(es) == 5 * m + 1, "edge count 5m+1")
        z_edge = ZERO
        for mask in range(1 << len(es)):
            deg: dict[tuple[int, int, int], int] = defaultdict(int)
            sub = set()
            for i, e in enumerate(es):
                if (mask >> i) & 1:
                    sub.add(e)
                    deg[e[0]] += 1
                    deg[e[1]] += 1
            if all(d == 2 for d in deg.values()):
                nl, _ = count_loops_and_check(sub)
                z_edge += (Fraction(7) ** nl) * (Fraction(3, 2) ** len(sub))
        require(z_edge == z_rec(m, Fraction(7), Fraction(3, 2)), f"Z_m 2^|E| m={m}")
    print("Z_m exact vs brute-force on straight & bent induced paths (m=1..7, 3 params; 2^|E| for m=1,2) [OK]")

    # 6b. Exact Z(D_C) >= Z(H_in) * Z(G(S_e)) on small polyhexes (incl. non-induced C-shape
    # and 7-hex coronene and 10-hex ovalene with nontrivial H_in).
    c_shape = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1)]  # non-induced: exterior chord at (0,0)/(1,-1)
    coronene = [(0, 0)] + list(TDIRS)  # 7 hexes, H_in = 1 hex
    ovalene = sorted({(0, 0), (1, 0)} | set(t_nbrs((0, 0))) | set(t_nbrs((1, 0))))  # 10 hexes, H_in = 2 hexes
    # Verify c_shape is genuinely non-induced in H.
    vc_s = {v for z in c_shape for v in f_verts_ccw(z)}
    ec_s = {e for z in c_shape for e in f_edges(z)}
    require(any(canon_edge(u, v) not in ec_s for u in vc_s for v in h_nbrs(u) if v in vc_s), "c_shape non-induced")
    for poly in (c_shape, coronene, ovalene):
        fs = set(poly)
        require(check_polyhex_shift_and_runs(fs), "small polyhex valid")
        bd: set = set()
        for z in fs:
            bd ^= set(f_edges(z))
        vc = {u for e in bd for u in e}
        f_in = [z for z in poly if not (set(f_verts_ccw(z)) & vc)]
        for n_f, x_f in ((Fraction(4), Fraction(1)), (Fraction(20), Fraction(3, 2))):
            z_dc = z_polyhex_exact(poly, n_f, x_f)
            z_in = z_polyhex_exact(f_in, n_f, x_f)
            for dx, dy in TDIRS:
                se = [z for z in poly if (z[0] - dx, z[1] - dy) not in fs]
                z_se = z_polyhex_exact(se, n_f, x_f)
                require(z_dc >= z_in * z_se, "Z(D_C) >= Z(H_in) * Z(G(S_e))")
    print("Exact Z(D_C) >= Z(H_in)*Z(G(S_e)) on C-shape (non-induced), coronene, ovalene [OK]")

    # 6c. 500 deterministic simply connected polyhexes (incl. non-induced ones).
    rng = LCG(14128326)
    ok_cnt = 0
    non_ind_cnt = 0
    while ok_cnt < 500:
        target = 1 + rng.randbelow(35)
        fs = {(0, 0)}
        while len(fs) < target:
            cand = sorted({w for z in fs for w in t_nbrs(z) if w not in fs})
            fs.add(cand[rng.randbelow(len(cand))])
        if check_polyhex_shift_and_runs(fs):
            ok_cnt += 1
            v_dc = {v for z in fs for v in f_verts_ccw(z)}
            e_dc = {e for z in fs for e in f_edges(z)}
            if any(canon_edge(u, v) not in e_dc for u in v_dc for v in h_nbrs(u) if v in v_dc):
                non_ind_cnt += 1
    require(non_ind_cnt > 0, "expected non-induced polyhexes")
    print(f"Lemmas 1.1, 2.1-2.3 on {ok_cnt} polyhexes ({non_ind_cnt} non-induced) [OK]")

    # 6d. Repair map and forced-jump connectivity on type-0 domain.
    nt, nj, nd = check_repair_and_jumps()
    print(
        f"Lemmas 3.1-3.2 on {nt} type-0 configs "
        f"({nj} forced jumps, {nd} double-clustered hexagons) [OK]"
    )


def main() -> None:
    section1_theorem1_and_constants()
    section2_geometry_and_10gons()
    ac, lc, fc = section3_enumerate_saps()
    section4_theorem2(ac, lc, fc)
    section5_run_cover_check(ac)
    section6_consistency_checks()
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
