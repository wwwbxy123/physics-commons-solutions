"""Exact integer and rational verification for PC-90738 (release_v1).

Part A certifies every numerical and polynomial inequality invoked in PROOF.md
(the upper bound J_+ < 19/50, the resulting spin-stiffness and susceptibility
constants in Theorem 1, and every explicit constant in Theorem 2).

Part B runs supplementary exact algebraic checks in Q and Q[i] on small finite
systems (not premises of the proof, which proves the identities for all L, S).

Uses only the Python standard library, with zero floating-point arithmetic and
zero assert statements (safe under `python3 -W error -I -B -O`).
"""

from fractions import Fraction
import math
import sys


def fail(msg: str) -> None:
    print(f"FAIL: {msg}")
    print("NOT VERIFIED")
    sys.exit(1)


def require(cond: bool, msg: str) -> None:
    if not cond:
        fail(msg)


def fmt_dec_bounds(q: Fraction, digits: int = 10) -> str:
    """Return exact truncated-down and rounded-up decimal bracket for q >= 0."""
    require(q >= 0, "fmt_dec_bounds expects nonnegative Fraction")
    scale = 10**digits
    num = q.numerator * scale
    den = q.denominator
    lo, rem = divmod(num, den)
    hi = lo if rem == 0 else lo + 1

    def fmt_int(v: int) -> str:
        ip, fp = divmod(v, scale)
        return f"{ip}.{fp:0{digits}d}"

    return f"[{fmt_int(lo)}, {fmt_int(hi)}]"


def poly_mul(a: list[int], b: list[int]) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def poly_add(a: list[int], b: list[int], sign: int = 1) -> list[int]:
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += sign * b[i]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def check_part_a() -> None:
    # 1. Exact identity proving pi < 22/7:
    #    x^4 (1 - x)^4 = (1 + x^2)(x^6 - 4x^5 + 5x^4 - 4x^2 + 4) - 4,
    #    so int_0^1 x^4(1-x)^4 / (1+x^2) dx = 22/7 - pi > 0.
    one_minus_x = [1, -1]
    p = [1]
    for _ in range(4):
        p = poly_mul(p, one_minus_x)
    lhs_pi = [0, 0, 0, 0] + p
    quot = [4, 0, -4, 0, 5, -4, 1]
    rhs_pi = poly_add(poly_mul([1, 0, 1], quot), [-4])
    require(lhs_pi == rhs_pi, "pi < 22/7 polynomial division mismatch")
    int_quot = sum(
        (Fraction(c, k + 1) for k, c in enumerate(quot)), Fraction(0)
    )
    require(int_quot == Fraction(22, 7), "pi < 22/7 integral mismatch")

    # 2. Tail-bound constants: (3*pi)^(3/2) / 32 < 1 and 1/sqrt(3) < 7/12.
    require(27 * 22**3 == 287496, "27 * 22^3 arithmetic mismatch")
    require(1024 * 7**3 == 351232, "1024 * 7^3 arithmetic mismatch")
    require(27 * 22**3 < 1024 * 7**3, "Gaussian tail prefactor >= 1")
    require(3 * 7**2 == 147 and 12**2 == 144 and 147 > 144, "1/sqrt(3) < 7/12")

    # 3. Shell count identity: (2j + 1)^3 - (2j - 1)^3 = 24 j^2 + 2.
    jp = poly_mul(poly_mul([1, 2], [1, 2]), [1, 2])
    jm = poly_mul(poly_mul([-1, 2], [-1, 2]), [-1, 2])
    require(poly_add(jp, jm, -1) == [2, 0, 24], "shell count identity mismatch")

    # 4. Central binomial bound c_n = binom(2n, n)/4^n <= (3n + 1)^(-1/2):
    #    (3n + 1)(2n + 2)^2 - (3n + 4)(2n + 1)^2 = n.
    t1 = poly_mul([1, 3], poly_mul([2, 2], [2, 2]))
    t2 = poly_mul([4, 3], poly_mul([1, 2], [1, 2]))
    require(poly_add(t1, t2, -1) == [0, 1], "central binomial induction poly")
    for n in range(102):
        cn_num = math.comb(2 * n, n)
        require(
            cn_num * cn_num * (3 * n + 1) <= 16**n,
            f"c_n bound failed at n={n}",
        )

    # 5. Quartic majorants of x on [0, 1].
    q1 = poly_mul(
        poly_mul([1, -1], poly_mul([-1, 3], [-1, 3])),
        [5, 3],
    )
    require(q1 == [5, -32, 54, 0, -27], "first quartic majorant mismatch")
    q2 = poly_mul(
        poly_mul([1, -1], poly_mul([-1, 2], [-1, 2])),
        [2, 1],
    )
    require(q2 == [2, -9, 11, 0, -4], "second quartic majorant mismatch")

    # 6. Exact even moments mu_{2n} = int gamma^{2n} dk/(2pi)^3 for 0 <= n <= 101.
    n0 = 100
    mu: list[Fraction] = []
    for n in range(n0 + 2):
        s = 0
        for a in range(n + 1):
            ca = math.comb(n, a)
            s += ca * ca * math.comb(2 * (n - a), n - a)
        mu.append(Fraction(math.comb(2 * n, n) * s, 6 ** (2 * n)))

    # Cross-check against the direct multinomial triple sum for 0 <= n <= 25.
    fac = [math.factorial(k) for k in range(51)]
    for n in range(26):
        inner = Fraction(0)
        for a in range(n + 1):
            fa2 = fac[a] * fac[a]
            for b in range(n - a + 1):
                c = n - a - b
                inner += Fraction(1, fa2 * fac[b] * fac[b] * fac[c] * fac[c])
        mu_direct = Fraction(fac[2 * n], 6 ** (2 * n)) * inner
        require(mu[n] == mu_direct, f"moment cross-check failed at n={n}")

    require(mu[0] == Fraction(1), "mu_0 != 1")
    require(mu[1] == Fraction(1, 6), "mu_2 != 1/6")
    require(mu[2] == Fraction(5, 72), "mu_4 != 5/72")
    for n in range(1, n0 + 2):
        require(mu[n] * mu[n] * (n**3) < 1, f"mu_{{2n}} < n^(-3/2) failed at {n}")

    # 7. Exact upper bound on J_+.
    m0 = (5 * mu[0] + 54 * mu[1] - 27 * mu[2]) / 32
    require(m0 == Fraction(97, 256), "m_0 != 97/256")
    s100 = Fraction(0)
    for n in range(n0):
        cn = Fraction(math.comb(2 * n, n), 4**n)
        if n == 0:
            mn = m0
        else:
            mn = (2 * mu[n] + 11 * mu[n + 1] - 4 * mu[n + 2]) / 9
        s100 += Fraction(1, 2) * cn * (mn + mu[n + 1])

    t100 = Fraction(7, 12 * (n0 - 1))
    require(t100 == Fraction(7, 1188), "tail fraction mismatch")
    j_ub = s100 + t100
    target = Fraction(19, 50)
    require(j_ub < target, "J_+ upper bound >= 19/50")
    margin = target - j_ub
    require(margin > Fraction(19, 10000), "unexpectedly small J_+ margin")

    # 8. Theorem 1 constants: sqrt(3/2) * (19/50) < 7/15 and monotonicity.
    lhs_sq = Fraction(3, 2) * target * target
    rhs_sq = Fraction(7, 15) ** 2
    require(lhs_sq == Fraction(1083, 5000), "lhs_sq mismatch")
    require(rhs_sq == Fraction(49, 225), "rhs_sq mismatch")
    require(lhs_sq < rhs_sq, "sqrt(3/2)*(19/50) >= 7/15")
    require(1083 * 225 == 243675 and 49 * 5000 == 245000, "cross-mul mismatch")
    # Monotonicity of y -> y^2/3 - J_+ y / sqrt(2) for y >= sqrt(3)*S >= sqrt(3)/2:
    # 2*y_0/3 >= 1/sqrt(3) > (19/50)/sqrt(2)  <=>  2 * 50^2 > 3 * 19^2.
    require(2 * 50**2 == 5000 and 3 * 19**2 == 1083 and 5000 > 1083, "mono")
    # Sample values of R_S = S(S - 7/15) and R_S / (12 S (S + 1)).
    r_half = Fraction(1, 2) * (Fraction(1, 2) - Fraction(7, 15))
    r_one = Fraction(1) * (Fraction(1) - Fraction(7, 15))
    require(r_half == Fraction(1, 60), "R_{1/2} mismatch")
    require(r_one == Fraction(8, 15), "R_1 mismatch")
    require(r_half / Fraction(1, 4) == Fraction(1, 15), "R_S/S^2 at S=1/2")
    require(
        (Fraction(1, 2) - Fraction(7, 15)) / (12 * Fraction(3, 2))
        == Fraction(1, 540),
        "chi_lb at S=1/2",
    )
    require(
        (Fraction(1) - Fraction(7, 15)) / (12 * Fraction(2)) == Fraction(1, 45),
        "chi_lb at S=1",
    )

    # 9. Theorem 2 explicit constants (all S >= 1/2, all beta * S >= 1).
    require(Fraction(8, 3) < 4, "8/3 < 4")
    # Using 3 < pi < 22/7: 13/(4*pi^2) + pi < 13/36 + 22/7 = 883/252 < 4.
    var_c = Fraction(13, 36) + Fraction(22, 7)
    require(var_c == Fraction(883, 252) and var_c < 4, "variance constant")
    ell0 = 120
    # t = 1/(sqrt(S)*ell) <= sqrt(2)/120 < 1/4.
    require(Fraction(2, ell0 * ell0) < Fraction(1, 16), "t < 1/4")
    # Weight product (95/96)*(1/8)*(31/32) = 2945/24576 > 1/9.
    w_prod = Fraction(95, 96) * Fraction(1, 8) * Fraction(31, 32)
    require(w_prod == Fraction(2945, 24576) and w_prod > Fraction(1, 9), "w_prod")
    # (1/3) * (1/15) = 1/45 > 1/50; (1/9)*(1/50) = 1/450; 16/120^2 = 1/900.
    require(Fraction(1, 3) * Fraction(1, 15) == Fraction(1, 45), "1/45")
    require(Fraction(1, 45) > Fraction(1, 50), "1/45 > 1/50")
    require(Fraction(1, 9) * Fraction(1, 50) == Fraction(1, 450), "1/450")
    require(Fraction(16, ell0 * ell0) == Fraction(1, 900), "16/ell0^2")
    require(Fraction(1, 450) - Fraction(1, 900) == Fraction(1, 900), "1/900")
    # Commutator term: sqrt(S) * ell^2 >= ell0^2 / sqrt(2) > 1.
    require(ell0**4 > 2, "sqrt(S)*ell^2 > 1")
    # Mutual information constant c_3.
    mi_lb = Fraction(1, 900) ** 2 / (2 * Fraction(7, 2) ** 2)
    c3 = Fraction(5, 10**8)
    require(mi_lb == Fraction(1, 19845000) and mi_lb > c3, "c_3 mismatch")
    # Energy constant C_E.
    require(Fraction(22, 7) ** 2 == Fraction(484, 49), "(22/7)^2")
    require(Fraction(484, 49) < 10, "pi^2 < 10")
    require(6 + Fraction(18, ell0) == Fraction(123, 20), "6 + 18/ell0")
    require(Fraction(123, 20) < Fraction(25, 4), "123/20 < 25/4")
    ce_raw = Fraction(4, 9) * 10 * Fraction(25, 4)
    ce = Fraction(30)
    require(ce_raw == Fraction(250, 9) and ce_raw < ce, "C_E mismatch")
    # Scale A = 2*C_E/c_3 and final constant c = 10^(-36).
    a_scale = 2 * ce / c3
    require(a_scale == Fraction(12 * 10**8) and a_scale >= ell0, "A mismatch")
    c_raw = c3 / (16 * a_scale**3)
    c_claim = Fraction(1, 10**36)
    require(c_raw > c_claim, "final constant c <= 10^(-36)")

    print("PART A (exact proof inequalities): OK")
    print(f"  mu_0={mu[0]}, mu_2={mu[1]}, mu_4={mu[2]}, m_0={m0}")
    print(f"  moments_checked=0..{n0 + 1}, triple_sum_crosscheck=0..25")
    print(f"  S_100 in {fmt_dec_bounds(s100, 10)}")
    print(f"  T_100 = {t100} in {fmt_dec_bounds(t100, 10)}")
    print(f"  S_100 + T_100 in {fmt_dec_bounds(j_ub, 10)} < 19/50")
    print(f"  margin (19/50 - (S_100 + T_100)) in {fmt_dec_bounds(margin, 10)}")
    print(f"  (3/2)*(19/50)^2 = {lhs_sq} < {rhs_sq} = (7/15)^2")
    print(f"  R_(1/2) = {r_half}, R_1 = {r_one}, chi_lb(1/2) = 1/540, chi_lb(1) = 1/45")
    print(f"  Thm2: var_c={var_c}<4, w_prod={w_prod}>1/9, mi_lb={mi_lb}>{c3},")
    print(f"        ce_raw={ce_raw}<{ce}, A={a_scale}, c_raw={c_raw} > 10^-36")


# --- Exact Gaussian rational Q[i] matrix utilities for Part B ---

GQ = tuple[Fraction, Fraction]
Mat = list[list[GQ]]
ZERO: GQ = (Fraction(0), Fraction(0))
ONE: GQ = (Fraction(1), Fraction(0))


def gq(re: Fraction | int, im: Fraction | int = 0) -> GQ:
    return (Fraction(re), Fraction(im))


def gadd(a: GQ, b: GQ) -> GQ:
    return (a[0] + b[0], a[1] + b[1])


def gsub(a: GQ, b: GQ) -> GQ:
    return (a[0] - b[0], a[1] - b[1])


def gmul(a: GQ, b: GQ) -> GQ:
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def mzero(n: int) -> Mat:
    return [[ZERO] * n for _ in range(n)]


def meye(n: int) -> Mat:
    m = mzero(n)
    for i in range(n):
        m[i][i] = ONE
    return m


def madd(a: Mat, b: Mat) -> Mat:
    n = len(a)
    return [[gadd(a[i][j], b[i][j]) for j in range(n)] for i in range(n)]


def msub(a: Mat, b: Mat) -> Mat:
    n = len(a)
    return [[gsub(a[i][j], b[i][j]) for j in range(n)] for i in range(n)]


def mscale(s: GQ, a: Mat) -> Mat:
    n = len(a)
    return [[gmul(s, a[i][j]) for j in range(n)] for i in range(n)]


def mmul(a: Mat, b: Mat) -> Mat:
    n = len(a)
    out = mzero(n)
    for i in range(n):
        ai = a[i]
        oi = out[i]
        for k in range(n):
            aik = ai[k]
            if aik == ZERO:
                continue
            bk = b[k]
            for j in range(n):
                bkj = bk[j]
                if bkj != ZERO:
                    oi[j] = gadd(oi[j], gmul(aik, bkj))
    return out


def mcomm(a: Mat, b: Mat) -> Mat:
    return msub(mmul(a, b), mmul(b, a))


def mkron(a: Mat, b: Mat) -> Mat:
    na, nb = len(a), len(b)
    out = mzero(na * nb)
    for i in range(na):
        for j in range(na):
            aij = a[i][j]
            if aij == ZERO:
                continue
            for p in range(nb):
                row = out[i * nb + p]
                bp = b[p]
                for q in range(nb):
                    if bp[q] != ZERO:
                        row[j * nb + q] = gmul(aij, bp[q])
    return out


def embed(op: Mat, site: int, n_sites: int, d: int) -> Mat:
    ident = meye(d)
    res: Mat = [[ONE]]
    for x in range(n_sites):
        res = mkron(res, op if x == site else ident)
    return res


def spin_half() -> list[Mat]:
    h = Fraction(1, 2)
    sx = [[ZERO, gq(h)], [gq(h), ZERO]]
    sy = [[ZERO, gq(0, -h)], [gq(0, h), ZERO]]
    sz = [[gq(h), ZERO], [ZERO, gq(-h)]]
    return [sx, sy, sz]


def spin_one_cartesian() -> list[Mat]:
    """Spin-1 matrices in the adjoint basis: (S^a)_{bc} = -i eps_{abc}."""
    ops = [mzero(3) for _ in range(3)]
    for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        ops[a][b][c] = gq(0, -1)
        ops[a][c][b] = gq(0, 1)
    return ops


def check_part_b() -> None:
    # B1. Check 4x4 Trotter link expansion modulo s^4 (s = sqrt(delta))
    #     for a rational R in O(3, Q) with det = -1 and a rational v in Q^3.
    #     Householder reflection I - 2 u u^T / |u|^2 with u = (1, 2, 2), |u|^2 = 9,
    #     times a rational rotation (3/5, 4/5) gives det = -1.
    u = [Fraction(1), Fraction(2), Fraction(2)]
    hh = [
        [Fraction(1 if i == j else 0) - Fraction(2, 9) * u[i] * u[j] for j in range(3)]
        for i in range(3)
    ]
    rot = [
        [Fraction(3, 5), Fraction(4, 5), Fraction(0)],
        [Fraction(-4, 5), Fraction(3, 5), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1)],
    ]
    rmat = [
        [sum(hh[i][k] * rot[k][j] for k in range(3)) for j in range(3)]
        for i in range(3)
    ]
    for i in range(3):
        for j in range(3):
            dot = sum(rmat[k][i] * rmat[k][j] for k in range(3))
            require(dot == (1 if i == j else 0), "R not orthogonal")
    v = [Fraction(2, 3), Fraction(-5, 7), Fraction(11, 13)]
    jv = [[Fraction(0)] * 4 for _ in range(4)]
    for a in range(3):
        jv[0][a + 1] = -v[a]
        jv[a + 1][0] = v[a]

    def rmat_mul4(x: list[list[Fraction]], y: list[list[Fraction]]) -> list[list[Fraction]]:
        return [
            [sum(x[i][k] * y[k][j] for k in range(4)) for j in range(4)]
            for i in range(4)
        ]

    i4 = [[Fraction(1 if i == j else 0) for j in range(4)] for i in range(4)]
    j2 = rmat_mul4(jv, jv)
    j3 = rmat_mul4(j2, jv)
    dr = [[Fraction(0)] * 4 for _ in range(4)]
    dr[0][0] = Fraction(1)
    for a in range(3):
        for b in range(3):
            dr[a + 1][b + 1] = rmat[a][b]
    # Coefficient of s^p in exp(s J_v) diag(1, R) for p = 0, 1, 2, 3.
    q_pow = [
        rmat_mul4(i4, dr),
        rmat_mul4(jv, dr),
        [[c / 2 for c in row] for row in rmat_mul4(j2, dr)],
        [[c / 6 for c in row] for row in rmat_mul4(j3, dr)],
    ]
    # Check orthogonality of exp(s J_v) diag(1, R) modulo s^4.
    for deg in range(4):
        for i in range(4):
            for j in range(4):
                val = Fraction(0)
                for p in range(deg + 1):
                    q = deg - p
                    val += sum(q_pow[p][k][i] * q_pow[q][k][j] for k in range(4))
                exp_val = Fraction(1 if (deg == 0 and i == j) else 0)
                require(val == exp_val, f"O(4) check failed at deg={deg}")

    # Evaluate A_x^T O(s) A_y on a 2-site S=1/2 bond (and S=1 bond) modulo s^4,
    # where A_{x,0} = I (deg 0) and A_{x,a+1} = s M_x^a (deg 1).
    for label, loc, d in (("S=1/2", spin_half(), 2), ("S=1", spin_one_cartesian(), 3)):
        # Verify [S^a, S^b] = i eps_{abc} S^c.
        for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            require(mcomm(loc[a], loc[b]) == mscale(gq(0, 1), loc[c]), f"su2 {label}")
        dim = d * d
        ident = meye(dim)
        sx = [embed(loc[a], 0, 2, d) for a in range(3)]
        sy = [embed(loc[a], 1, 2, d) for a in range(3)]
        mx = sx
        my = [mscale(gq(-1), sy[a]) for a in range(3)]
        ax = [ident] + mx
        ay = [ident] + my
        coeffs = [mzero(dim) for _ in range(4)]
        for al in range(4):
            da = 0 if al == 0 else 1
            for ga in range(4):
                dg = 0 if ga == 0 else 1
                prod = mmul(ax[al], ay[ga])
                for p in range(4 - da - dg):
                    c = q_pow[p][al][ga]
                    if c != 0:
                        coeffs[p + da + dg] = madd(
                            coeffs[p + da + dg], mscale(gq(c), prod)
                        )
        # Expected W_{xy} = M_x . R M_y + v . (M_x - R M_y) - |v|^2 / 2.
        rmy = [mzero(dim) for _ in range(3)]
        for a in range(3):
            for b in range(3):
                rmy[a] = madd(rmy[a], mscale(gq(rmat[a][b]), my[b]))
        wxy = mscale(gq(-sum(va * va for va in v) / 2), ident)
        for a in range(3):
            wxy = madd(wxy, mmul(mx[a], rmy[a]))
            wxy = madd(wxy, mscale(gq(v[a]), msub(mx[a], rmy[a])))
        require(coeffs[0] == ident, f"Trotter s^0 {label}")
        require(coeffs[1] == mzero(dim), f"Trotter s^1 {label}")
        require(coeffs[2] == wxy, f"Trotter s^2 {label}")
        require(coeffs[3] == mzero(dim), f"Trotter s^3 {label}")

        # Orientation reversal (R^T, -R^T v) gives identical W_{yx}.
        rt = [[rmat[j][i] for j in range(3)] for i in range(3)]
        vr = [-sum(rt[a][b] * v[b] for b in range(3)) for a in range(3)]
        vrr = [-sum(rmat[a][b] * vr[b] for b in range(3)) for a in range(3)]
        require(vrr == v, "reversal not an involution")
        rtmx = [mzero(dim) for _ in range(3)]
        for a in range(3):
            for b in range(3):
                rtmx[a] = madd(rtmx[a], mscale(gq(rt[a][b]), mx[b]))
        wyx = mscale(gq(-sum(va * va for va in vr) / 2), ident)
        for a in range(3):
            wyx = madd(wyx, mmul(my[a], rtmx[a]))
            wyx = madd(wyx, mscale(gq(vr[a]), msub(my[a], rtmx[a])))
        require(wyx == wxy, f"reversal W mismatch {label}")

        # Bond double commutator identity for (u_x, u_y) = (3/7, -5/11).
        ux, uy = Fraction(3, 7), Fraction(-5, 11)
        h_bond = mzero(dim)
        for a in range(3):
            h_bond = madd(h_bond, mmul(sx[a], sy[a]))
        for a in range(3):
            ba = madd(mscale(gq(ux), mx[a]), mscale(gq(uy), my[a]))
            dc = mcomm(ba, mcomm(h_bond, ba))
            rhs = mzero(dim)
            for b in range(3):
                if b != a:
                    rhs = madd(rhs, mmul(sx[b], sy[b]))
            rhs = mscale(gq(-((ux + uy) ** 2)), rhs)
            require(dc == rhs, f"bond double comm {label} a={a}")

        # Twisted bond double commutator: (1/2) sum_{z in {x,y}, a=1,2} [S_z^a, [h_th, S_z^a]] = -h_th - S_x^3 S_y^3.
        ct, st = Fraction(3, 5), Fraction(4, 5)
        hz = mmul(sx[2], sy[2])
        hth = madd(
            madd(
                mscale(gq(ct), madd(mmul(sx[0], sy[0]), mmul(sx[1], sy[1]))),
                mscale(gq(st), msub(mmul(sx[0], sy[1]), mmul(sx[1], sy[0]))),
            ),
            hz,
        )
        dc_th = mzero(dim)
        for sz_list in (sx, sy):
            for a in (0, 1):
                dc_th = madd(dc_th, mcomm(sz_list[a], mcomm(hth, sz_list[a])))
        dc_th = mscale(gq(Fraction(1, 2)), dc_th)
        require(dc_th == mscale(gq(-1), madd(hth, hz)), f"twisted dc {label}")

        # Canting algebra on a bond (eps_x = +1, eps_y = -1) at (cos a, sin a) = (3/5, 4/5).
        ca, sa = Fraction(3, 5), Fraction(4, 5)
        c2a, s2a = ca * ca - sa * sa, 2 * sa * ca
        sx1_c = msub(mscale(gq(ca), sx[0]), mscale(gq(sa), sx[2]))
        sx3_c = madd(mscale(gq(ca), sx[2]), mscale(gq(sa), sx[0]))
        sy1_c = madd(mscale(gq(ca), sy[0]), mscale(gq(sa), sy[2]))
        sy3_c = msub(mscale(gq(ca), sy[2]), mscale(gq(sa), sy[0]))
        diff_c = msub(
            madd(mmul(sx1_c, sy1_c), mmul(sx3_c, sy3_c)),
            madd(mmul(sx[0], sy[0]), mmul(sx[2], sy[2])),
        )
        exp_c = madd(
            mscale(gq(c2a - 1), madd(mmul(sx[0], sy[0]), mmul(sx[2], sy[2]))),
            mscale(gq(s2a), msub(mmul(sx[0], sy[2]), mmul(sx[2], sy[0]))),
        )
        require(diff_c == exp_c, f"canting bond {label}")

        # Local rotation algebra about axis 3 at (5/13, 12/13) and (8/17, 15/17).
        c1, s1 = Fraction(5, 13), Fraction(12, 13)
        c2, s2 = Fraction(8, 17), Fraction(15, 17)
        cd, sd = c1 * c2 + s1 * s2, s1 * c2 - c1 * s2
        rx1 = msub(mscale(gq(c1), sx[0]), mscale(gq(s1), sx[1]))
        rx2 = madd(mscale(gq(c1), sx[1]), mscale(gq(s1), sx[0]))
        ry1 = msub(mscale(gq(c2), sy[0]), mscale(gq(s2), sy[1]))
        ry2 = madd(mscale(gq(c2), sy[1]), mscale(gq(s2), sy[0]))
        rot_lhs = madd(mmul(rx1, ry1), mmul(rx2, ry2))
        rot_rhs = madd(
            mscale(gq(cd), madd(mmul(sx[0], sy[0]), mmul(sx[1], sy[1]))),
            mscale(gq(sd), msub(mmul(sx[0], sy[1]), mmul(sx[1], sy[0]))),
        )
        require(rot_lhs == rot_rhs, f"local rot bond {label}")

    # B2. Exact [C, [C, B^2]] = (2/N) B^2 - 2 Z^2 and [B, [B, C^2]] = (2/N) C^2 - 2 Z^2
    #     on N = 4, S = 1/2 (sqrt(N) = 2 is exact).
    sh = spin_half()
    n_sites = 4
    dim4 = 16
    b_op = mzero(dim4)
    c_op = mzero(dim4)
    z_op = mzero(dim4)
    for x in range(n_sites):
        eps = 1 if x % 2 == 0 else -1
        b_op = madd(b_op, mscale(gq(Fraction(eps, 2)), embed(sh[0], x, n_sites, 2)))
        c_op = madd(c_op, mscale(gq(Fraction(eps, 2)), embed(sh[1], x, n_sites, 2)))
        z_op = madd(z_op, mscale(gq(Fraction(1, 4)), embed(sh[2], x, n_sites, 2)))
    b2 = mmul(b_op, b_op)
    c2 = mmul(c_op, c_op)
    z2 = mmul(z_op, z_op)
    require(mcomm(b_op, c_op) == mscale(gq(0, 1), z_op), "[B, C] != i Z")
    require(
        mcomm(c_op, mcomm(c_op, b2))
        == msub(mscale(gq(Fraction(2, 4)), b2), mscale(gq(2), z2)),
        "[C, [C, B^2]] mismatch",
    )
    require(
        mcomm(b_op, mcomm(b_op, c2))
        == msub(mscale(gq(Fraction(2, 4)), c2), mscale(gq(2), z2)),
        "[B, [B, C^2]] mismatch",
    )

    # B3. Exact 3D torus Lambda_4 = (Z/4Z)^3 checks (N = 64):
    #     - K_R on constant e_1, e_2 gives 2(1 - cos theta), on e_3 gives 0;
    #     - K_I on checkerboard gives 12;
    #     - Real cos/sin Fourier basis identity sum_nu W(gamma_nu)(u_nu(x)+u_nu(x+e_j))^2
    #       = (2/N) sum_k W(gamma(k))(1 + gamma(k)) for all x in Lambda_4, j in {0,1,2}.
    #     At L = 4, cos(pi*r/2) and sin(pi*r/2) lie in {-1, 0, 1}.
    cos4 = [1, 0, -1, 0]
    sin4 = [0, 1, 0, -1]
    grid = [(a, b, c) for a in range(4) for b in range(4) for c in range(4)]
    n3 = 64

    def gam4(k: tuple[int, int, int]) -> Fraction:
        return Fraction(cos4[k[0]] + cos4[k[1]] + cos4[k[2]], 3)

    def w_test(g: Fraction) -> Fraction:
        return g**3 + Fraction(7, 11) * abs(g) + Fraction(2, 5)

    # Partition dual grid into self-inverse modes and unordered {k, -k} pairs.
    seen: set[tuple[int, int, int]] = set()
    modes: list[tuple[tuple[int, int, int], bool]] = []
    for k in grid:
        if k in seen:
            continue
        mk = ((-k[0]) % 4, (-k[1]) % 4, (-k[2]) % 4)
        seen.add(k)
        seen.add(mk)
        modes.append((k, k == mk))
    require(sum(1 if si else 2 for _, si in modes) == n3, "mode count != 64")

    rhs_w = Fraction(2, n3) * sum(w_test(gam4(k)) * (1 + gam4(k)) for k in grid)
    for x in ((0, 0, 0), (1, 2, 3), (3, 0, 2)):
        for j in range(3):
            y = list(x)
            y[j] = (y[j] + 1) % 4
            lhs_w = Fraction(0)
            for k, self_inv in modes:
                kx = (k[0] * x[0] + k[1] * x[1] + k[2] * x[2]) % 4
                ky = (k[0] * y[0] + k[1] * y[1] + k[2] * y[2]) % 4
                wk = w_test(gam4(k))
                if self_inv:
                    lhs_w += wk * Fraction((cos4[kx] + cos4[ky]) ** 2, n3)
                else:
                    sq = (cos4[kx] + cos4[ky]) ** 2 + (sin4[kx] + sin4[ky]) ** 2
                    lhs_w += wk * Fraction(2 * sq, n3)
            require(lhs_w == rhs_w, f"Lambda_4 W(gamma) identity at x={x}, j={j}")

    # K_R on constant fields and K_I on checkerboard at (cos theta, sin theta) = (3/5, 4/5).
    ct, st = Fraction(3, 5), Fraction(4, 5)
    rth = [[ct, st, Fraction(0)], [-st, ct, Fraction(0)], [Fraction(0), Fraction(0), Fraction(1)]]
    for a, exp_lam in ((0, 2 * (1 - ct)), (1, 2 * (1 - ct)), (2, Fraction(0))):
        vec = [Fraction(1 if i == a else 0) for i in range(3)]
        out = [
            2 * vec[i] - sum((rth[i][m] + rth[m][i]) * vec[m] for m in range(3))
            for i in range(3)
        ]
        require(out == [exp_lam * vec[i] for i in range(3)], f"K_R const a={a}")
    for x in grid:
        ex = 1 if (x[0] + x[1] + x[2]) % 2 == 0 else -1
        lap = 0
        for j in range(3):
            for step in (-1, 1):
                y = list(x)
                y[j] = (y[j] + step) % 4
                ey = 1 if (y[0] + y[1] + y[2]) % 2 == 0 else -1
                lap += ex - ey
        require(lap == 12 * ex, "checkerboard eigenvalue != 12")

    # B4. Exact Lemma 5 quadratic form on the 4-site S=1/2 ring (S^z_tot = 0, dim 6).
    #     Configurations with two +1/2 and two -1/2; after Marshall sign,
    #     H_0 = (S_0+S_2).(S_1+S_3) has E_0 = -2 and unique positive singlet
    #     Omega = (2, 1, 1, 1, 1, 2)/sqrt(12) on (0101, 0011, 0110, 1001, 1100, 1010).
    confs = [c for c in range(16) if c.bit_count() == 2]
    require(len(confs) == 6, "dim(H_0) != 6")
    # Unnormalized Omega in Marshall basis: 2 for Neel (5=0101, 10=1010), 1 otherwise.
    om = [2 if c in (5, 10) else 1 for c in confs]
    om_norm2 = sum(v * v for v in om)
    require(om_norm2 == 12, "||om||^2 != 12")
    edges4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    w_mat = [[Fraction(0)] * 6 for _ in range(6)]
    d_mat = [[0] * 6 for _ in range(6)]
    v_diag = [Fraction(0)] * 6
    idx_of = {c: i for i, c in enumerate(confs)}
    for i, c in enumerate(confs):
        bits = [(c >> x) & 1 for x in range(4)]
        for x, y in edges4:
            v_diag[i] += Fraction(1, 4) if bits[x] == bits[y] else Fraction(-1, 4)
            if bits[x] == 1 and bits[y] == 0:
                c2_int = c ^ (1 << x) ^ (1 << y)
                j = idx_of[c2_int]
                w_mat[i][j] = Fraction(1, 2)
                d_mat[i][j] = 1
            elif bits[x] == 0 and bits[y] == 1:
                c2_int = c ^ (1 << x) ^ (1 << y)
                j = idx_of[c2_int]
                w_mat[i][j] = Fraction(1, 2)
                d_mat[i][j] = -1
    e0 = Fraction(-2)
    for i in range(6):
        h_om = v_diag[i] * om[i] - sum(w_mat[i][j] * om[j] for j in range(6))
        require(h_om == e0 * om[i], f"ring4 eigenvector mismatch at i={i}")
        # Check (H'_0 om)_i = -i sum_j w_{ij} d_{ij} om_j = 0, so u = 0 is exact here.
        hp_om = sum(w_mat[i][j] * d_mat[i][j] * om[j] for j in range(6))
        require(hp_om == 0, f"ring4 H'_0 om != 0 at i={i}")
    half_epp = Fraction(0)
    for i in range(6):
        for j in range(i + 1, 6):
            half_epp += w_mat[i][j] * Fraction(om[i] * om[j], om_norm2) * (d_mat[i][j] ** 2)
    # Since H'_0 om = 0, E''_0 = <om, H''_0 om> = -(2/3) E_0 = 4/3 (in 1D).
    require(2 * half_epp == Fraction(4, 3), "ring4 E''_0 != 4/3")

    print("PART B (supplementary exact Q / Q[i] algebraic checks): OK")
    print("  Trotter O(4) expansion mod s^4, reversal, bond/twisted double commutators,")
    print("  canting & local rotation (S=1/2, S=1); [C,[C,B^2]] (N=4, S=1/2);")
    print("  Lambda_4 W(gamma) & K_R/K_I eigenvalues; ring4 Lemma 5 E''_0 = 4/3.")


def main(argv: list[str]) -> int:
    if len(argv) == 2 and argv[1] in ("-h", "--help"):
        print("Usage: python3 -W error -I -B -O verify.py")
        return 0
    if len(argv) != 1:
        print(f"ERROR: unexpected arguments: {argv[1:]}", file=sys.stderr)
        return 2
    check_part_a()
    check_part_b()
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
