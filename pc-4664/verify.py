"""Standalone offline exact verifier for PC-4664.

Verifies all algebraic/symbolic certificates used in proof.md and performs
independent exact-rational (QQ) and finite-field (F_p) D-dimensional one-loop
OPP generalized-unitarity and F^3 KLT checks for pure 4D N = 4 supergravity.

Dependencies: Python 3 standard library (fractions, itertools), sympy, python-flint.
Zero floating-point literals, zero float(), zero assert, zero randomness, zero network.
"""

from fractions import Fraction
import itertools
from flint import arb, ctx, fmpq, fmpq_mat, fmpz, fmpz_mat, nmod_mat
import sympy as sp


def require(cond, msg):
    if type(cond) is not bool:
        raise RuntimeError("require received non-bool: " + msg)
    if not cond:
        raise RuntimeError("Verification check did not hold: " + msg)


def fact_int(n):
    require(n >= 0, "fact_int negative")
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def eps4_int(a, b, c, d):
    p = (a, b, c, d)
    if len(set(p)) < 4:
        return 0
    inv = 0
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]:
                inv ^= 1
    return -1 if inv else 1


class DetLCG:
    """Deterministic linear congruential generator for reproducible test points."""

    def __init__(self, seed):
        self.state = seed % (1 << 64)

    def next_u64(self):
        self.state = (6364136223846793005 * self.state + 1442695040888963407) % (1 << 64)
        return self.state

    def small(self, bound):
        return int((self.next_u64() >> 17) % (2 * bound + 1)) - bound

    def mod_nz(self, p):
        return int(self.next_u64() % (p - 1)) + 1


def mod_sqrt(a, p):
    """Tonelli-Shanks square root modulo odd prime p; returns None if non-residue."""
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tt = (t * t) % p
        while tt != 1:
            tt = (tt * tt) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    require((r * r) % p == a, "mod_sqrt postcondition")
    return r


def sp_to_fmpq_mat(mat):
    rows = []
    for i in range(mat.rows):
        row = []
        for j in range(mat.cols):
            val = sp.Rational(mat[i, j])
            row.append(fmpq(int(val.p), int(val.q)))
        rows.append(row)
    return fmpq_mat(rows)


def mat_trace_q(mat):
    tot = fmpq(0)
    for i in range(mat.nrows()):
        tot += mat[i, i]
    return tot


def mat_trace_mod(mat, p):
    tot = 0
    for i in range(mat.nrows()):
        tot += int(mat[i, i])
    return tot % p


# ============================================================================
# Part 1: Exact algebraic and symbolic certificates
# ============================================================================

def check_s3_abelian_lemma():
    """Schwartz-Zippel-free 18 + 12 + 30 = 60 certificate for s=3 (F1 F2 F3 q)."""
    def dual4(f):
        return [
            [0, f[2][3], -f[1][3], f[1][2]],
            [-f[2][3], 0, f[0][3], -f[0][2]],
            [f[1][3], -f[0][3], 0, f[0][1]],
            [-f[1][2], f[0][2], -f[0][1], 0],
        ]

    def mm(a, b):
        return [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]

    def mv(a, v):
        return [sum(a[i][j] * v[j] for j in range(4)) for i in range(4)]

    def tr(a):
        return a[0][0] + a[1][1] + a[2][2] + a[3][3]

    def ms(c, a):
        return [[c * a[i][j] for j in range(4)] for i in range(4)]

    def ma(a, b, s):
        return [[a[i][j] + s * b[i][j] for j in range(4)] for i in range(4)]

    def sd_parts(f):
        ft = dual4(f)
        return ma(f, ft, 1), ma(f, ft, -1)

    id4 = [[1 if i == j else 0 for j in range(4)] for i in range(4)]

    def basis_20(f1, f2, f3):
        p1, m1 = sd_parts(f1)
        p2, m2 = sd_parts(f2)
        p3, m3 = sd_parts(f3)
        ops = []
        for x, y, z in ((p1, p2, p3), (m1, m2, m3)):
            ops.append(ms(tr(mm(mm(x, y), z)), id4))
            ops.append(ms(tr(mm(x, y)), z))
            ops.append(ms(tr(mm(y, z)), x))
            ops.append(ms(tr(mm(z, x)), y))
        for x, y, z in ((p1, p2, m3), (p2, p3, m1), (p3, p1, m2),
                        (m1, m2, p3), (m2, m3, p1), (m3, m1, p2)):
            ops.append(ms(tr(mm(x, y)), z))
            ops.append(mm(ma(mm(x, y), mm(y, x), -1), z))
        return ops

    def basis_18_bianchi(fs, qs):
        out = []
        for a in range(3):
            b, c = [i for i in range(3) if i != a]
            ra = mv(dual4(fs[a]), qs[a])
            pb, mb = sd_parts(fs[b])
            pc, mc = sd_parts(fs[c])
            for op in (ms(tr(mm(pb, pc)), id4), ma(mm(pb, pc), mm(pc, pb), -1),
                       ms(tr(mm(mb, mc)), id4), ma(mm(mb, mc), mm(mc, mb), -1),
                       mm(pb, mc), mm(mb, pc)):
                out.append(mv(op, ra))
        return out

    def basis_12_pb(fs, qs):
        p1, m1 = sd_parts(fs[0])
        p2, m2 = sd_parts(fs[1])
        p3, m3 = sd_parts(fs[2])
        ptot = [qs[0][i] + qs[1][i] + qs[2][i] for i in range(4)]
        bs = []
        for x, y, z in ((p1, p2, p3), (m1, m2, m3)):
            bs.append(ms(tr(mm(x, y)), z))
            bs.append(ms(tr(mm(y, z)), x))
            bs.append(ms(tr(mm(z, x)), y))
        for x, y, z in ((p1, p2, m3), (p2, p3, m1), (p3, p1, m2),
                        (m1, m2, p3), (m2, m3, p1), (m3, m1, p2)):
            bs.append(ms(tr(mm(x, y)), z))
        return [mv(bmat, ptot) for bmat in bs]

    gen = DetLCG(1234567)
    rows_m, rows_r, rows_b, rows_pj = [], [], [], []
    for _ in range(25):
        fs = []
        for _ in range(3):
            mat = [[0] * 4 for _ in range(4)]
            for i in range(4):
                for j in range(i + 1, 4):
                    v = gen.small(3)
                    mat[i][j] = v
                    mat[j][i] = -v
            fs.append(mat)
        qs = [[gen.small(3) for _ in range(4)] for _ in range(3)]
        ops = basis_20(fs[0], fs[1], fs[2])
        v60 = [mv(op, qs[b]) for b in range(3) for op in ops]
        v18 = basis_18_bianchi(fs, qs)
        for mu in range(4):
            rows_m.append([v[mu] for v in v60])
            rows_r.append([v[mu] for v in v18])
    for _ in range(45):
        qs = [[gen.small(3) for _ in range(4)] for _ in range(3)]
        avec = [[gen.small(3) for _ in range(4)] for _ in range(3)]
        fs = [[[qs[k][i] * avec[k][j] - qs[k][j] * avec[k][i] for j in range(4)]
               for i in range(4)] for k in range(3)]
        ptot = [qs[0][i] + qs[1][i] + qs[2][i] for i in range(4)]
        ops = basis_20(fs[0], fs[1], fs[2])
        v60 = [mv(op, qs[b]) for b in range(3) for op in ops]
        rows_pj.append([sum(ptot[i] * v[i] for i in range(4)) for v in v60])
        v18 = basis_18_bianchi(fs, qs)
        require(all(x == 0 for v in v18 for x in v), "Bianchi vector nonzero on closed F")
        v12 = basis_12_pb(fs, qs)
        require(all(sum(ptot[i] * v[i] for i in range(4)) == 0 for v in v12), "P.(B.P) nonzero")
        for mu in range(4):
            rows_b.append([v[mu] for v in v12])

    rk_m = int(fmpz_mat(rows_m).rank())
    rk_r = int(fmpz_mat(rows_r).rank())
    rk_b = int(fmpz_mat(rows_b).rank())
    rk_pj = int(fmpz_mat(rows_pj).rank())
    require(rk_m == 60 and rk_r == 18 and rk_b == 12 and rk_pj == 30, "s=3 rank mismatch")
    print(f"[1a] s=3 abelian lemma (exact ZZ): rk(M)={rk_m}, rk(R_Bianchi)={rk_r}, "
          f"rk(P.B_closed)={rk_b}, rk(P.J_closed)={rk_pj}, sum={rk_r + rk_b + rk_pj} PASS")


def check_sl2r_and_cayley():
    """Verify g_theta = T D S T, Cayley identities, Borel seed identity, and -i*tau/2."""
    z = sp.Rational(4, 5) + sp.I * sp.Rational(3, 5)
    require(bool(sp.expand(z * sp.conjugate(z)) == 1), "|z| != 1")
    x = sp.Symbol("x")
    mp = sp.Poly(5 * x * x - 8 * x + 5, x, domain="ZZ")
    require(bool(mp.is_irreducible), "5x^2 - 8x + 5 not irreducible")
    require(bool(sp.expand(5 * z * z - 8 * z + 5) == 0), "z not root of 5x^2 - 8x + 5")
    w = sp.expand(z * z)
    ct, st = sp.re(w), sp.im(w)
    require(bool(ct == sp.Rational(7, 25) and st == sp.Rational(24, 25)), "e^{i theta} wrong")
    b_cot = ct / st
    a_csc = sp.Integer(1) / st
    t_mat = sp.Matrix([[1, b_cot], [0, 1]])
    d_mat = sp.Matrix([[a_csc, 0], [0, sp.Integer(1) / a_csc]])
    s_mat = sp.Matrix([[0, -1], [1, 0]])
    g_th = sp.Matrix([[ct, -st], [st, ct]])
    require(bool(t_mat * d_mat * s_mat * t_mat == g_th), "T D S T != g_theta")
    require(bool(b_cot * b_cot + 1 == a_csc * a_csc), "|cot + i| != csc")

    t, tb, dt, dtb = sp.symbols("t tb dt dtb")
    tau = sp.I * (1 + t) / (1 - t)
    taub = -sp.I * (1 + tb) / (1 - tb)
    tau_p = (ct * tau - st) / (st * tau + ct)
    t_p = (tau_p - sp.I) / (tau_p + sp.I)
    wc = sp.conjugate(w)
    require(bool(sp.cancel(t_p - wc * wc * t) == 0), "t' != e^{-2i theta} t")
    require(bool(sp.cancel((st * tau + ct) - w * (1 - wc * wc * t) / (1 - t)) == 0), "c tau + d")

    # General symbolic Borel identity
    tc, tbc, cc, dd = sp.symbols("tc tbc cc dd")
    yc = (tc - tbc) / (2 * sp.I)
    borel = (sp.Integer(1) / yc) * ((cc * tbc + dd) / (cc * tc + dd) - 1) + 2 * sp.I * cc / (cc * tc + dd)
    require(bool(sp.cancel(borel) == 0), "Borel identity")

    # Cayley identities: 1/y, kinetic metric, e^phi dB, and (-i tau)/2
    b_ax = (tau + taub) * sp.Rational(1, 2)
    y = (tau - taub) / (2 * sp.I)
    db_ax = sp.diff(b_ax, t) * dt + sp.diff(b_ax, tb) * dtb
    rhs_db = -sp.I * (-dt / (1 - t) + dtb / (1 - tb)) - sp.I * (tb * dt - t * dtb) / (1 - t * tb)
    require(bool(sp.cancel(db_ax / y - rhs_db) == 0), "e^phi dB identity")
    require(bool(sp.cancel(sp.Integer(1) / y - (1 - t) * (1 - tb) / (1 - t * tb)) == 0), "1/y")
    require(bool(sp.cancel(sp.diff(tau, t) * sp.diff(taub, tb) / (y * y) - 4 / (1 - t * tb) ** 2) == 0),
            "Cayley kinetic metric")
    require(bool(sp.cancel(-sp.I * tau * sp.Rational(1, 2) - (sp.Rational(1, 2) + t / (1 - t))) == 0),
            "-i tau / 2 expansion")
    # Also check D_{a0} S sends tau_0 = cot + i to -cot + i (Im = 1)
    tau0 = b_cot + sp.I
    require(bool(sp.expand(-a_csc * a_csc / tau0 - (-b_cot + sp.I)) == 0), "D S tau_0")
    print("[1b] SL(2,R) factorization, non-root-of-unity z=(4+3i)/5, Borel, and Cayley identities PASS")


def check_h2_duality_and_so61():
    """Verify Lorentzian H_2(tau; a_0) on a 3-site discrete torus and SO(6,1) O(V^2) GZ duality."""
    n_s = 6
    i3, i2 = sp.eye(3), sp.eye(2)
    j2 = sp.Matrix([[0, 1], [-1, 0]])
    s3 = sp.Matrix([[0, 1, -1], [-1, 0, 1], [1, -1, 0]])
    ds = [
        sp.kronecker_product(i3, 2 * j2),
        sp.kronecker_product(i3, j2),
        sp.kronecker_product(i3, 3 * j2),
        sp.kronecker_product(s3, i2),
    ]
    eta = [1, -1, -1, -1]
    p2 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    g1 = sp.diag(*[eta[m] for m in range(4) for _ in range(n_s)])
    g2_6 = [eta[a] * eta[b] for a, b in p2]
    g2 = sp.diag(*[g for g in g2_6 for _ in range(n_s)])
    star6 = sp.zeros(6, 6)
    for i, (a, b) in enumerate(p2):
        for j, (c, d) in enumerate(p2):
            star6[i, j] = eps4_int(a, b, c, d) * eta[c] * eta[d]
    require(bool(star6 * star6 == -sp.eye(6)), "star^2 != -I")
    require(bool((sp.diag(*g2_6) * star6).T == sp.diag(*g2_6) * star6), "star not G2-symmetric")
    star = sp.kronecker_product(star6, sp.eye(n_s))

    d0 = sp.Matrix.vstack(*ds)
    d1 = sp.Matrix.vstack(*[sp.Matrix.hstack(*[
        (ds[a] if m == b else (-ds[b] if m == a else sp.zeros(n_s))) for m in range(4)
    ]) for (a, b) in p2])
    d0s = d0.T * g1
    d1s = g1 * d1.T * g2
    require(bool(d1 * d0 == sp.zeros(36, 6)), "d1 d0 != 0")
    require(bool(d1s * star * d1 == sp.zeros(24, 24)), "d1* star d1 != 0")

    def mk_op(us, vs):
        u_m = sp.kronecker_product(sp.diag(*us), i2)
        v_m = sp.kronecker_product(sp.diag(*vs), i2)
        return sp.kronecker_product(sp.eye(6), u_m) + sp.kronecker_product(star6, v_m)

    u_s = [sp.Rational(1), sp.Rational(2), sp.Rational(3, 2)]
    v_s = [sp.Rational(1, 2), sp.Rational(-1, 3), sp.Rational(1)]
    du_s = [sp.Rational(1), sp.Rational(-1), sp.Rational(2)]
    dv_s = [sp.Rational(2), sp.Rational(1), sp.Rational(-1)]
    mh = mk_op(u_s, v_s)
    dmh = mk_op(du_s, dv_s)
    m_op = mh * mh
    dm_op = 2 * mh * dmh
    mhi = mk_op([u / (u * u + v * v) for u, v in zip(u_s, v_s)],
                [-v / (u * u + v * v) for u, v in zip(u_s, v_s)])
    mi = mhi * mhi
    a0 = sp.Rational(5, 3)
    mu2 = sp.Rational(7)
    l1 = d1s * m_op * d1 + d0 * d0s - mu2 * sp.eye(24)
    l2 = a0 * a0 * d1s * mi * d1 + d0 * d0s - mu2 * sp.eye(24)
    h2 = mh * d1 * d1s * mh - a0 * a0 * mhi * star * d1 * d1s * star * mhi

    l1q, l2q, h2q = sp_to_fmpq_mat(l1), sp_to_fmpq_mat(l2), sp_to_fmpq_mat(h2)
    dl1q = sp_to_fmpq_mat(d1s * dm_op * d1)
    dl2q = sp_to_fmpq_mat(-a0 * a0 * d1s * mi * dm_op * mi * d1)
    l1i, l2i = l1q.inv(), l2q.inv()
    lhs = mat_trace_q(l1i * dl1q) - mat_trace_q(l2i * dl2q)
    i36 = fmpq_mat([[fmpq(1 if i == j else 0) for j in range(36)] for i in range(36)])
    hmi = (h2q - fmpq(7) * i36).inv()
    midmq = sp_to_fmpq_mat(mi * dm_op)
    rhs = mat_trace_q(midmq) + fmpq(7) * mat_trace_q(midmq * hmi)
    require(bool(lhs == rhs), "H_2 log-det derivative identity")

    d1q, d1sq = sp_to_fmpq_mat(d1), sp_to_fmpq_mat(d1s)
    mhiq, miq, stq = sp_to_fmpq_mat(mhi), sp_to_fmpq_mat(mi), sp_to_fmpq_mat(star)
    s1 = d1q * l1i * d1sq
    s2 = fmpq(25, 9) * miq * stq * d1q * l2i * d1sq * stq * miq
    require(bool(s1 - s2 - miq == fmpq(7) * mhiq * hmi * mhiq), "H_2 Schur complement identity")

    # Constant tau_0 with a0 = |tau_0|: L1(0) == L2(0), H2 == y0 * Lap2, Lap2 == k^2 I_6
    u0, v0 = sp.Rational(1), sp.Rational(1, 2)
    a00 = u0 * u0 + v0 * v0
    y0 = u0 * u0 - v0 * v0
    mh0 = mk_op([u0] * 3, [v0] * 3)
    mhi0 = mk_op([u0 / a00] * 3, [-v0 / a00] * 3)
    l1_0 = d1s * (mh0 * mh0) * d1 + d0 * d0s - mu2 * sp.eye(24)
    l2_0 = a00 * a00 * d1s * (mhi0 * mhi0) * d1 + d0 * d0s - mu2 * sp.eye(24)
    require(bool(l1_0 == l2_0), "L1(0) != L2(0)")
    h2_0 = mh0 * d1 * d1s * mh0 - a00 * a00 * mhi0 * star * d1 * d1s * star * mhi0
    lap1 = d1s * d1 + d0 * d0s
    lap2 = d1 * d1s - star * d1 * d1s * star
    k2_op = -(ds[0] * ds[0] - ds[1] * ds[1] - ds[2] * ds[2] - ds[3] * ds[3])
    require(bool(lap1 == sp.kronecker_product(sp.eye(4), k2_op)), "Lap1 != k^2 I_4")
    require(bool(lap2 == sp.kronecker_product(sp.eye(6), k2_op)), "Lap2 != k^2 I_6")
    require(bool(h2_0 == y0 * lap2), "H2(tau_0; |tau_0|) != y0 Lap2")

    # SO(1,1) slice of SO(6,1) O(V^2) Gaillard-Zumino dualization (on F^+, where * = -i)
    t1, t2, aa, f0 = sp.symbols("t1 t2 aa f0")
    # G(phi) = [[1 + phi^2/2, phi], [phi, 1 + phi^2/2]] to O(phi^2), eta = diag(+1, -1).
    # M_11 = t2 + t1 (*) = t2 - i t1, M_77 = t2 - t1 (*) = t2 + i t1 on * = -i.
    # Lagrange multiplier +aa * sum eta_MM <F^M, * F'^M>: -M_11 f0 + aa * (-i) f0' = 0 => f0' = i M_11 f0 / aa.
    m11 = t2 - sp.I * t1
    m77 = t2 + sp.I * t1
    f0p = sp.I * m11 * f0 / aa
    # Dual tau' = -aa^2 / (t1 + i t2): t1' = -aa^2 t1 / (t1^2+t2^2), t2' = aa^2 t2 / (t1^2+t2^2)
    den = t1 * t1 + t2 * t2
    t1p = -aa * aa * t1 / den
    t2p = aa * aa * t2 / den
    m77p = t2p + sp.I * t1p
    # O(V^2) of -1/2 F^T M F: M_1 = m77, K_1 = -t2 f0 (coeff of f_hat * phi), Q_1 = -t2 f0^2 / 2 (in 1/2 Q_1 phi^2)
    k1 = -t2 * f0
    q1 = -t2 * f0 * f0 * sp.Rational(1, 2)
    k1p = -t2p * f0p
    q1p = -t2p * f0p * f0p * sp.Rational(1, 2)
    # From single-vector dualization of f_hat (eta_77 = -1, K_2 = -aa (*) K_1 / M_1):
    # M_2 = aa^2 / m77, K_2 = aa * i * k1 / m77, Q_2 = q1 + k1^2 / m77
    require(bool(sp.cancel(aa * aa / m77 - m77p) == 0), "SO(6,1) M_2 != M_1'")
    require(bool(sp.cancel(aa * sp.I * k1 / m77 - k1p) == 0), "SO(6,1) K_2 != K_1'")
    require(bool(sp.cancel(q1 + k1 * k1 / m77 - q1p) == 0), "SO(6,1) Q_2 != Q_1'")
    print("[1c] Lorentzian H_2(tau; a_0) (3-site torus, exact QQ) and SO(6,1) O(V^2) GZ duality PASS")


def check_two_point_rs_and_gf():
    """Verify L^(2)(h,h), RS propagator/polarization/factorization, chiral prop, and 5D GF."""
    # L^(2)(h,h) linearized diffeomorphism invariance
    m_hh = sp.Matrix([[4, 0, 2, 0, 0], [0, 4, 0, 2, 0], [0, 0, 2, 2, 4]])
    v_ric = sp.Matrix([1, 1, -2, -2, 2])
    v_r2 = sp.Matrix([0, 1, 0, -2, 1])
    require(m_hh.rank() == 3, "L2(h,h) rank")
    require(bool(m_hh * v_ric == sp.zeros(3, 1) and m_hh * v_r2 == sp.zeros(3, 1)), "L2(h,h) ker")
    require(sp.Matrix.hstack(v_ric, v_r2).rank() == 2, "Ric^2, R^2 independent")

    # 4D Weyl-basis gamma matrices, (+,-,-,-)
    s0 = sp.eye(2)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    z2 = sp.zeros(2)
    eta = [1, -1, -1, -1]
    gam = [sp.Matrix.vstack(sp.Matrix.hstack(z2, s), sp.Matrix.hstack(sb, z2))
           for s, sb in ((s0, s0), (s1, -s1), (s2, -s2), (s3, -s3))]
    gl = [eta[m] * gam[m] for m in range(4)]
    g5 = sp.I * gam[0] * gam[1] * gam[2] * gam[3]
    for m in range(4):
        for n in range(4):
            exp = (2 * eta[m] if m == n else 0) * sp.eye(4)
            require(bool(gam[m] * gam[n] + gam[n] * gam[m] == exp), "4D Clifford")

    p0, p1, p2, p3 = sp.symbols("p0 p1 p2 p3")
    pu = [p0, p1, p2, p3]
    pl = [p0, -p1, -p2, -p3]
    psl = sum((pl[m] * gam[m] for m in range(4)), sp.zeros(4))
    p2s = p0 * p0 - p1 * p1 - p2 * p2 - p3 * p3

    # K_{a,n} = gamma_{a r n} P^r, K_gf = K - (1/2) g_a Psl g_n, N_{m,n} = g_n Psl g_m
    k_rs = [[sp.expand(gl[a] * psl * gl[n] - pl[a] * gl[n] - pl[n] * gl[a]
                       + (eta[a] if a == n else 0) * psl)
             for n in range(4)] for a in range(4)]
    k_gf = [[sp.expand(k_rs[a][n] - sp.Rational(1, 2) * gl[a] * psl * gl[n])
             for n in range(4)] for a in range(4)]
    n_rs = [[sp.expand(gl[n] * psl * gl[m]) for n in range(4)] for m in range(4)]
    for a in range(4):
        require(bool(sp.expand(sum((k_rs[a][n] * pu[n] for n in range(4)), sp.zeros(4))) == sp.zeros(4)),
                "K_rs P != 0")
        for n in range(4):
            prod = sum((eta[m] * k_gf[a][m] * n_rs[m][n] for m in range(4)), sp.zeros(4))
            exp = (-2 * p2s * eta[a] if a == n else 0) * sp.eye(4)
            require(bool(sp.expand(prod - exp) == sp.zeros(4)), "K_gf * N_rs != -2 P^2 eta")
            # eps_{anrs} P^r g^s g5 == +i gamma_{anr} P^r == -i K_{a,n}
            lhs_e = sum((eps4_int(a, n, r, s) * pu[r] * gam[s] * g5
                         for r in range(4) for s in range(4)), sp.zeros(4))
            require(bool(sp.expand(lhs_e + sp.I * k_rs[a][n]) == sp.zeros(4)), "eps g5 != -i K_rs")
            # Exact polynomial factorization (P^2 eta_{an} - P_a P_n) Psl = M_a^b K_{bn}
            lhs_f = sp.zeros(4)
            for b in range(4):
                mab = (p2s * (eta[a] if a == b else 0) * sp.eye(4)
                       - sp.Rational(1, 2) * p2s * gl[a] * gl[b]
                       + sp.Rational(1, 2) * pl[a] * psl * gl[b])
                lhs_f += eta[b] * mab * k_rs[b][n]
            rhs_f = (p2s * (eta[a] if a == n else 0) - pl[a] * pl[n]) * psl
            require(bool(sp.expand(lhs_f - rhs_f) == sp.zeros(4)), "RS polynomial factorization")
            # Psl N_{a,n}
            require(bool(sp.expand(psl * n_rs[a][n] - (2 * pl[n] * psl * gl[a] - p2s * gl[n] * gl[a]))
                         == sp.zeros(4)), "Psl N_rs")
        require(bool(sp.expand(sum((pu[m] * n_rs[m][a] for m in range(4)), sp.zeros(4))
                               - p2s * gl[a]) == sp.zeros(4)), "P^m N_rs")
        require(bool(sp.expand(sum((gam[m] * n_rs[m][a] for m in range(4)), sp.zeros(4))
                               - 4 * pl[a] * sp.eye(4)) == sp.zeros(4)), "g^m N_rs")

    # RS polarization sum at P^mu = (1, 0, 0, 1), P_mu = (1, 0, 0, -1), P_nu J^nu = 0 (J^3 = J^0)
    psub = {p0: 1, p1: 0, p2: 0, p3: 1}
    psl0 = psl.subs(psub, simultaneous=True)
    pl0 = [1, 0, 0, -1]
    # Helicity +-1/2 spinors with u_+ ubar_+ + u_- ubar_- = psl0 (P = (1,0,0,1))
    # psl0 = g0 - g3 = diag_anti(s0 - s3, s0 + s3) = [[0,0,0,0],[0,0,0,2],[2,0,0,0],[0,0,0,0]]
    u_m = sp.Matrix([0, sp.sqrt(2), 0, 0])   # h = -1/2 (J_3 = -1/2)
    u_p = sp.Matrix([0, 0, sp.sqrt(2), 0])   # h = +1/2 (J_3 = +1/2)
    require(bool(u_p * u_p.H * gam[0] + u_m * u_m.H * gam[0] == psl0), "spin-1/2 sum")
    ep_p = [0, -sp.Integer(1) / sp.sqrt(2), -sp.I / sp.sqrt(2), 0]  # upper, J_3 = +1
    ep_m = [0, sp.Integer(1) / sp.sqrt(2), -sp.I / sp.sqrt(2), 0]   # upper, J_3 = -1
    # Lower-index gravitino wavefunctions u_{mu}^{+-3/2}
    up_l = [eta[m] * ep_p[m] * u_p for m in range(4)]
    um_l = [eta[m] * ep_m[m] * u_m for m in range(4)]
    require(bool(sp.expand(sum((gam[m] * up_l[m] for m in range(4)), sp.zeros(4, 1))) == sp.zeros(4, 1)),
            "g.u_+3/2 != 0")
    require(bool(sp.expand(sum((gam[m] * um_l[m] for m in range(4)), sp.zeros(4, 1))) == sp.zeros(4, 1)),
            "g.u_-3/2 != 0")
    j_syms = [sp.Matrix([sp.Symbol(f"j_{m}_{a}") for a in range(4)]) for m in range(3)]
    ju = [j_syms[0], j_syms[1], j_syms[2], j_syms[0]]  # P_nu J^nu = J^0 - J^3 = 0
    res_l = [sp.expand(-sp.Rational(1, 2) * sum(
        (n_rs[m][n].subs(psub, simultaneous=True) * ju[n] for n in range(4)), sp.zeros(4, 1)))
        for m in range(4)]
    phys_l = [sp.expand(-sum(
        (up_l[m] * (up_l[n].H * gam[0] * ju[n]) + um_l[m] * (um_l[n].H * gam[0] * ju[n])
         for n in range(4)), sp.zeros(4, 1)))
        for m in range(4)]
    eps_0 = sp.expand(res_l[0] - phys_l[0])
    for m in range(4):
        require(bool(sp.expand(res_l[m] - phys_l[m] - pl0[m] * eps_0) == sp.zeros(4, 1)),
                "RS polarization sum")
    require(bool(sp.expand(psl0 * eps_0) == sp.zeros(4, 1)), "Psl eps_0 != 0")

    # Chiral-rotation propagator (using 8x8 Gamma^mu = g^mu x I_2, Gamma^y = i g5 x s1)
    g_mu8 = [sp.kronecker_product(g, s0) for g in gam]
    g5_8 = sp.kronecker_product(g5, s0)
    gy_8 = sp.kronecker_product(sp.I * g5, s1)
    require(bool(gy_8 * gy_8 == -sp.eye(8) and g5_8 * gy_8 == gy_8 * g5_8), "Gamma^y algebra")
    for g in g_mu8:
        require(bool(g * gy_8 + gy_8 * g == sp.zeros(8)), "{Gamma^mu, Gamma^y} != 0")
    mu, ca, sa = sp.symbols("mu ca sa")
    lsl8 = sum((pl[m] * g_mu8[m] for m in range(4)), sp.zeros(8))
    e_pos = ca * sp.eye(8) + sp.I * sa * g5_8
    e_neg = ca * sp.eye(8) - sp.I * sa * g5_8
    cprod = sp.expand(sp.expand((lsl8 - mu * e_pos * gy_8) * (lsl8 - mu * e_neg * gy_8))
                      .subs({ca * ca: 1 - sa * sa}, simultaneous=True))
    require(bool(cprod == (p2s - mu * mu) * sp.eye(8)), "chiral-rotation propagator")

    # 5D-KK gauge fixing (both W = 1 and W = y = e^{-2 Phi})
    k0, am, a4, ams, a4s, y_d = sp.symbols("k0 am a4 ams a4s y_d")
    fm4 = sp.I * k0 * a4 - sp.I * mu * am
    fm4c = -sp.I * k0 * a4s + sp.I * mu * ams
    gf_w = sp.I * k0 * am - sp.I * mu * a4 / y_d
    gf_wc = -sp.I * k0 * ams + sp.I * mu * a4s / y_d
    l5 = sp.cancel(sp.Rational(1, 2) * fm4c * fm4 - sp.Rational(1, 2) * y_d * gf_wc * gf_w)
    exp_l5 = sp.cancel(sp.Rational(1, 2) * a4 * a4s * (k0 * k0 - mu * mu / y_d)
                       - sp.Rational(1, 2) * am * ams * (y_d * k0 * k0 - mu * mu))
    require(bool(sp.cancel(l5 - exp_l5) == 0), "5D-KK gauge fixing")
    print("[1d] L^(2)(h,h), RS propagator/factorization/pol-sum, chiral prop, and 5D-KK GF PASS")


def check_ngon_and_arithmetic():
    """Verify R^{2,2} n-gon planar positivity (n=4..12, arb) and index/multiplet arithmetic."""
    ctx.dps = 50
    pi = arb.pi()
    for n in range(4, 13):
        r = n // 2
        s1 = (pi / n).sin()
        sr = (pi * r / n).sin()
        for d in range(2, n - 1):
            sd = (pi * d / n).sin()
            srd = (pi * r * d / n).sin()
            val = 4 * (sr * sr * sd * sd - s1 * s1 * srd * srd)
            require(bool(val.is_finite()) and bool(val > 0), f"R^(2,2) n-gon n={n} d={d}")
    # Check multiplet decomposition: 2*(g6 - 2f) - (g6 + 4s - 4f) + 2s == g6 - 2s
    c_g6 = 2 * 1 - 1 + 0
    c_f = 2 * (-2) - (-4) + 0
    c_s = 2 * 0 - 4 + 2
    require((c_g6, c_f, c_s) == (1, 0, -2), "multiplet decomposition")
    # BHS Eq. (4.8) anomaly index (in units of p_1)
    idx_pure = Fraction(-3 * 4, 24) + Fraction(-2 * 6, 6) + Fraction(1 * 4 * 7, 8)
    idx_vec = Fraction(1 * 4, 24) + Fraction(2, 6)
    require(idx_pure == Fraction(1, 1) and idx_vec == Fraction(1, 2), "BHS index")
    # Check (1/2) per vector multiplet spin sum: 6*(-1/180) + 4*(-11/360) + (-31/90) = -1/2
    require(6 * Fraction(-1, 180) + 4 * Fraction(-11, 360) + Fraction(-31, 90) == Fraction(-1, 2),
            "vector-multiplet spin sum")
    print("[1e] R^{2,2} n-gon S_d > 0 (n=4..12, certified arb) and multiplet/index arithmetic PASS")


# ============================================================================
# Shared cycle/combinatorics and pure-QQ (fmpq) BG + F^3 KLT + OPP engine
# ============================================================================

def set_partitions(elems, m):
    if m == 1:
        yield (elems,)
        return
    if len(elems) == m:
        yield tuple((x,) for x in elems)
        return
    first = elems[0]
    rest = elems[1:]
    for part in set_partitions(rest, m - 1):
        yield ((first,),) + part
    for part in set_partitions(rest, m):
        for i in range(m):
            yield part[:i] + ((first,) + part[i],) + part[i + 1:]


def canon_cycle(cycle):
    for i, corner in enumerate(cycle):
        if 0 in corner:
            return cycle[i:] + cycle[:i]
    raise RuntimeError("0 not in cycle")


def rev_cycle(cyc):
    return (cyc[0],) + cyc[1:][::-1]


def directed_cycles(n, m):
    res = []
    for part in set_partitions(tuple(range(n)), m):
        part = canon_cycle(part)
        c0 = part[0]
        if m == 2 and (len(c0) == 1 or len(part[1]) == 1):
            continue
        for perm in itertools.permutations(part[1:]):
            res.append((c0,) + perm)
    return res


Q0 = fmpq(0)
Q1 = fmpq(1)
QHALF = fmpq(1, 2)


def q_ang(a, b):
    return a[0] * b[1] - a[1] * b[0]


def q_sq(a, b):
    return a[1] * b[0] - a[0] * b[1]


def q_dot2(x, y):
    return x[0] * y[3] + x[3] * y[0] - x[1] * y[2] - x[2] * y[1]


def q_dot(x, y):
    return (x[0] * y[3] + x[3] * y[0] - x[1] * y[2] - x[2] * y[1]) * QHALF


def q_sq4(x):
    return x[0] * x[3] - x[1] * x[2]


def q_add(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3])


def q_sub(x, y):
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2], x[3] - y[3])


def q_scale(c, x):
    return (c * x[0], c * x[1], c * x[2], c * x[3])


def q_pol_hat(l, lt, h, q, qt):
    if h == 1:
        c = Q1 / q_ang(q, l)
        return (c * q[0] * lt[0], c * q[0] * lt[1], c * q[1] * lt[0], c * q[1] * lt[1])
    c = Q1 / q_sq(lt, qt)
    return (c * l[0] * qt[0], c * l[0] * qt[1], c * l[1] * qt[0], c * l[1] * qt[1])


def q_precompute_bg(ks, epss, max_len):
    n = len(ks)
    k_map, j_map, v4s = {}, {}, {}
    for i in range(n):
        k_map[(i,)] = ks[i]
        j_map[(i,)] = epss[i]
        v4s[(i,)] = Q0
    for length in range(2, max_len + 1):
        rsgn = 1 if (length - 1) % 2 == 0 else -1
        for w in itertools.permutations(range(n), length):
            rw = w[::-1]
            if rw in j_map:
                k_map[w] = k_map[rw]
                jr = j_map[rw]
                j_map[w] = jr if rsgn == 1 else (-jr[0], -jr[1], -jr[2], -jr[3])
                v4s[w] = v4s[rw] if length % 2 == 0 else -v4s[rw]
                continue
            kp = q_add(k_map[w[:length - 1]], ks[w[length - 1]])
            k_map[w] = kp
            a0 = a1 = a2 = a3 = Q0
            sc = Q0
            for s in range(1, length):
                wx, wy = w[:s], w[s:]
                kx, ky = k_map[wx], k_map[wy]
                jx, jy = j_map[wx], j_map[wy]
                dxy = q_dot(jx, jy)
                sc += dxy
                cx = q_dot2(kx, jy)
                cy = q_dot2(ky, jx)
                a0 += (ky[0] - kx[0]) * dxy + cx * jx[0] - cy * jy[0]
                a1 += (ky[1] - kx[1]) * dxy + cx * jx[1] - cy * jy[1]
                a2 += (ky[2] - kx[2]) * dxy + cx * jx[2] - cy * jy[2]
                a3 += (ky[3] - kx[3]) * dxy + cx * jx[3] - cy * jy[3]
            for s1 in range(1, length - 1):
                jx = j_map[w[:s1]]
                for s2 in range(s1 + 1, length):
                    jy, jz = j_map[w[s1:s2]], j_map[w[s2:]]
                    dxz = q_dot2(jx, jz)
                    dxy = q_dot(jx, jy)
                    dyz = q_dot(jy, jz)
                    a0 += dxz * jy[0] - dxy * jz[0] - dyz * jx[0]
                    a1 += dxz * jy[1] - dxy * jz[1] - dyz * jx[1]
                    a2 += dxz * jy[2] - dxy * jz[2] - dyz * jx[2]
                    a3 += dxz * jy[3] - dxy * jz[3] - dyz * jx[3]
            isp = Q1 / q_sq4(kp)
            j_map[w] = (a0 * isp, a1 * isp, a2 * isp, a3 * isp)
            v4s[w] = sc
    return k_map, j_map, v4s


def q_amp_ym(ks, epss, order, bg=None):
    n = len(order)
    require(n >= 3, "q_amp_ym n >= 3")
    if bg is not None:
        k_map, j_map, _ = bg
        length = n - 1
        w = order[:length]
        a0 = a1 = a2 = a3 = Q0
        for s in range(1, length):
            wx, wy = w[:s], w[s:]
            kx, ky = k_map[wx], k_map[wy]
            jx, jy = j_map[wx], j_map[wy]
            dxy = q_dot(jx, jy)
            cx = q_dot2(kx, jy)
            cy = q_dot2(ky, jx)
            a0 += (ky[0] - kx[0]) * dxy + cx * jx[0] - cy * jy[0]
            a1 += (ky[1] - kx[1]) * dxy + cx * jx[1] - cy * jy[1]
            a2 += (ky[2] - kx[2]) * dxy + cx * jx[2] - cy * jy[2]
            a3 += (ky[3] - kx[3]) * dxy + cx * jx[3] - cy * jy[3]
        for s1 in range(1, length - 1):
            jx = j_map[w[:s1]]
            for s2 in range(s1 + 1, length):
                jy, jz = j_map[w[s1:s2]], j_map[w[s2:]]
                dxz = q_dot2(jx, jz)
                dxy = q_dot(jx, jy)
                dyz = q_dot(jy, jz)
                a0 += dxz * jy[0] - dxy * jz[0] - dyz * jx[0]
                a1 += dxz * jy[1] - dxy * jz[1] - dyz * jx[1]
                a2 += dxz * jy[2] - dxy * jz[2] - dyz * jx[2]
                a3 += dxz * jy[3] - dxy * jz[3] - dyz * jx[3]
        return 2 * q_dot((a0, a1, a2, a3), epss[order[n - 1]])
    m = n - 1
    k_map, j_map = {}, {}
    for i in range(m):
        k_map[(i, i + 1)] = ks[order[i]]
        j_map[(i, i + 1)] = epss[order[i]]
    for length in range(2, m + 1):
        for i in range(m - length + 1):
            j = i + length
            kp = q_add(k_map[(i, j - 1)], ks[order[j - 1]])
            k_map[(i, j)] = kp
            a0 = a1 = a2 = a3 = Q0
            for a in range(i + 1, j):
                kx, ky = k_map[(i, a)], k_map[(a, j)]
                jx, jy = j_map[(i, a)], j_map[(a, j)]
                dxy = q_dot(jx, jy)
                cx = q_dot2(kx, jy)
                cy = q_dot2(ky, jx)
                a0 += (ky[0] - kx[0]) * dxy + cx * jx[0] - cy * jy[0]
                a1 += (ky[1] - kx[1]) * dxy + cx * jx[1] - cy * jy[1]
                a2 += (ky[2] - kx[2]) * dxy + cx * jx[2] - cy * jy[2]
                a3 += (ky[3] - kx[3]) * dxy + cx * jx[3] - cy * jy[3]
            for a in range(i + 1, j - 1):
                jx = j_map[(i, a)]
                for b in range(a + 1, j):
                    jy, jz = j_map[(a, b)], j_map[(b, j)]
                    dxz = q_dot2(jx, jz)
                    dxy = q_dot(jx, jy)
                    dyz = q_dot(jy, jz)
                    a0 += dxz * jy[0] - dxy * jz[0] - dyz * jx[0]
                    a1 += dxz * jy[1] - dxy * jz[1] - dyz * jx[1]
                    a2 += dxz * jy[2] - dxy * jz[2] - dyz * jx[2]
                    a3 += dxz * jy[3] - dxy * jz[3] - dyz * jx[3]
            if length < m:
                isp = Q1 / q_sq4(kp)
                j_map[(i, j)] = (a0 * isp, a1 * isp, a2 * isp, a3 * isp)
            else:
                j_map[(i, j)] = (a0, a1, a2, a3)
    return 2 * q_dot(j_map[(0, m)], epss[order[m]])


def q_raise(v):
    return (v[3] * QHALF, -v[2] * QHALF, -v[1] * QHALF, v[0] * QHALF)


def q_amp_f3_scaled(ks, epss, order):
    """Single insertion of (2/3) g Tr(F^3) in rescaled units: 4 * A_hat_n^{F^3}."""
    n = len(order)
    require(n >= 3, "q_amp_f3 n >= 3")
    k_map, j_map = {}, {}
    for i in range(n):
        idx = order[i]
        k_map[(i, 1)] = ks[idx]
        j_map[(i, 1)] = epss[idx]
    for length in range(2, n - 1):
        for i in range(n):
            kp = q_add(k_map[(i, length - 1)], k_map[((i + length - 1) % n, 1)])
            k_map[(i, length)] = kp
            a0 = a1 = a2 = a3 = Q0
            for l1 in range(1, length):
                l2 = length - l1
                i2 = (i + l1) % n
                kx, ky = k_map[(i, l1)], k_map[(i2, l2)]
                jx, jy = j_map[(i, l1)], j_map[(i2, l2)]
                dxy = q_dot(jx, jy)
                cx = q_dot2(kx, jy)
                cy = q_dot2(ky, jx)
                a0 += (ky[0] - kx[0]) * dxy + cx * jx[0] - cy * jy[0]
                a1 += (ky[1] - kx[1]) * dxy + cx * jx[1] - cy * jy[1]
                a2 += (ky[2] - kx[2]) * dxy + cx * jx[2] - cy * jy[2]
                a3 += (ky[3] - kx[3]) * dxy + cx * jx[3] - cy * jy[3]
            for l1 in range(1, length - 1):
                jx = j_map[(i, l1)]
                i2 = (i + l1) % n
                for l2 in range(1, length - l1):
                    l3 = length - l1 - l2
                    i3 = (i2 + l2) % n
                    jy, jz = j_map[(i2, l2)], j_map[(i3, l3)]
                    dxz = q_dot2(jx, jz)
                    dxy = q_dot(jx, jy)
                    dyz = q_dot(jy, jz)
                    a0 += dxz * jy[0] - dxy * jz[0] - dyz * jx[0]
                    a1 += dxz * jy[1] - dxy * jz[1] - dyz * jx[1]
                    a2 += dxz * jy[2] - dxy * jz[2] - dyz * jx[2]
                    a3 += dxz * jy[3] - dxy * jz[3] - dyz * jx[3]
            isp = Q1 / q_sq4(kp)
            j_map[(i, length)] = (a0 * isp, a1 * isp, a2 * isp, a3 * isp)
    ku_map = {k: q_raise(v) for k, v in k_map.items()}
    ju_map = {k: q_raise(v) for k, v in j_map.items()}
    f_map = {}
    for length in range(1, n - 1):
        for i in range(n):
            k, ku = k_map[(i, length)], ku_map[(i, length)]
            j, ju = j_map[(i, length)], ju_map[(i, length)]
            mat = [[ku[a] * j[b] - ju[a] * k[b] for b in range(4)] for a in range(4)]
            for l1 in range(1, length):
                l2 = length - l1
                i2 = (i + l1) % n
                j1, ju1 = j_map[(i, l1)], ju_map[(i, l1)]
                j2, ju2 = j_map[(i2, l2)], ju_map[(i2, l2)]
                for a in range(4):
                    ra = mat[a]
                    for b in range(4):
                        ra[b] += ju1[a] * j2[b] - ju2[a] * j1[b]
            f_map[(i, length)] = fmpq_mat(mat)
    tot = Q0
    for c1 in range(n - 2):
        for c2 in range(c1 + 1, n - 1):
            fx = f_map[(c1, c2 - c1)]
            for c3 in range(c2 + 1, n):
                fxy = fx * f_map[(c2, c3 - c2)]
                fz = f_map[(c3, n - c3 + c1)]
                for a in range(4):
                    for c in range(4):
                        tot += fxy[a, c] * fz[c, a]
    return 4 * tot


def q_klt_kernel(a, b, p0, smat):
    pos = {x: i for i, x in enumerate(b)}
    res = Q1
    for t, at in enumerate(a):
        s = smat[p0][at]
        pt = pos[at]
        for q in range(t):
            aq = a[q]
            if pos[aq] < pt:
                s += smat[at][aq]
        res *= s
    return res


def q_klt_raw(n, smat, al_fn, ar_fn):
    require(n >= 3, "q_klt_raw n >= 3")
    perms = list(itertools.permutations(range(1, n - 2)))
    al = [al_fn((0,) + a + (n - 2, n - 1)) for a in perms]
    ar = [ar_fn((0,) + b + (n - 1, n - 2)) for b in perms]
    tot = Q0
    for ia, a in enumerate(perms):
        ala = al[ia]
        if not ala:
            continue
        for ib, b in enumerate(perms):
            arb_v = ar[ib]
            if arb_v:
                tot += ala * q_klt_kernel(a, b, 0, smat) * arb_v
    return tot


def q_hodges_minor(lams, lts, plus_set, x, y):
    n = len(lams)
    ps = list(plus_set)
    m = len(ps)
    if m == 0:
        return Q1
    mat = [[Q0] * m for _ in range(m)]
    for a, i in enumerate(ps):
        for b, j in enumerate(ps):
            if i != j:
                mat[a][b] = q_sq(lts[i], lts[j]) / q_ang(lams[i], lams[j])
            else:
                s = Q0
                dix = q_ang(lams[i], x)
                diy = q_ang(lams[i], y)
                for r in range(n):
                    if r != i:
                        s -= (q_sq(lts[i], lts[r]) * q_ang(lams[r], x) * q_ang(lams[r], y)
                              / (q_ang(lams[i], lams[r]) * dix * diy))
                mat[a][b] = s
    return fmpq_mat(mat).det()


def q_line_s(l4, w, bg, dc):
    k_map, j_map, v4s = bg
    r = len(w)
    if r == 1:
        return q_dot2(l4, j_map[w])
    phi = [Q0] * (r + 1)
    phi[0] = Q1
    p4 = [l4]
    for t in range(1, r):
        p4.append(q_add(p4[t - 1], k_map[(w[t - 1],)]))
    mask = 0
    for t in range(1, r + 1):
        mask |= 1 << w[t - 1]
        acc = Q0
        for a in range(t):
            pa = phi[a]
            if pa:
                wy = w[a:t]
                acc += pa * (q_dot2(p4[a], j_map[wy]) - v4s[wy])
        if t < r:
            phi[t] = acc * dc[mask]
        else:
            return acc
    raise RuntimeError("unreachable")


def q_line_g6(l4, w, bg, dc):
    k_map, j_map, v4s = bg
    r = len(w)
    if r == 1:
        ky, jy = k_map[w], j_map[w]
        cx = q_dot2(l4, jy)
        dj2 = (jy[3], -jy[2], -jy[1], jy[0])
        dk2 = (ky[3], -ky[2], -ky[1], ky[0])
        return fmpq_mat([
            [dj2[ir] * ky[s] - dk2[ir] * jy[s] + (cx if s == ir else Q0) for ir in range(4)]
            for s in range(4)
        ])
    p4 = [l4]
    for t in range(1, r + 1):
        p4.append(q_add(p4[t - 1], k_map[(w[t - 1],)]))
    lout = p4[r]
    jt = [None] * (r + 1)
    jt[0] = [(Q1, Q0, Q0, Q0, Q0), (Q0, Q1, Q0, Q0, Q0),
             (Q0, Q0, Q1, Q0, Q0), (Q0, Q0, Q0, Q1, Q0)]
    mask = 0
    for t in range(1, r + 1):
        mask |= 1 << w[t - 1]
        acc = [[Q0, Q0, Q0, Q0, Q0] for _ in range(4)]
        for a in range(t):
            wy = w[a:t]
            ky, jy = k_map[wy], j_map[wy]
            pa = p4[a]
            dk0, dk1, dk2, dk3 = ky[0] - pa[0], ky[1] - pa[1], ky[2] - pa[2], ky[3] - pa[3]
            sc = q_dot2(pa, jy) - v4s[wy]
            v4p = [(j_map[w[a:b]], j_map[w[b:t]]) for b in range(a + 1, t)]
            ja = jt[a]
            for ir in range(4):
                jx = ja[ir]
                ac = acc[ir]
                dxy = q_dot(jx, jy)
                cy = q_dot2(ky, jx)
                ac[0] += dk0 * dxy + sc * jx[0] - cy * jy[0]
                ac[1] += dk1 * dxy + sc * jx[1] - cy * jy[1]
                ac[2] += dk2 * dxy + sc * jx[2] - cy * jy[2]
                ac[3] += dk3 * dxy + sc * jx[3] - cy * jy[3]
                ac[4] += sc * jx[4] - dxy
                for jy4, jz4 in v4p:
                    dxz = q_dot2(jx, jz4)
                    dxy4 = q_dot(jx, jy4)
                    ac[0] += dxz * jy4[0] - dxy4 * jz4[0]
                    ac[1] += dxz * jy4[1] - dxy4 * jz4[1]
                    ac[2] += dxz * jy4[2] - dxy4 * jz4[2]
                    ac[3] += dxz * jy4[3] - dxy4 * jz4[3]
        if t < r:
            idn = dc[mask]
            jt[t] = [tuple(v * idn for v in ac) for ac in acc]
        else:
            return fmpq_mat([
                [acc[ir][s] - acc[ir][4] * lout[s] for ir in range(4)]
                for s in range(4)
            ])
    raise RuntimeError("unreachable")


def q_sj_mat(j, p4, mu2):
    j0, j1, j2, j3 = j
    p0, p1, p2, p3 = p4
    return fmpq_mat([
        [j0 * p3 - j1 * p2, -j0 * p1 + j1 * p0, mu2 * j0, mu2 * j1],
        [j2 * p3 - j3 * p2, -j2 * p1 + j3 * p0, mu2 * j2, mu2 * j3],
        [j3, -j1, j3 * p0 - j1 * p2, j3 * p1 - j1 * p3],
        [-j2, j0, -j2 * p0 + j0 * p2, -j2 * p1 + j0 * p3],
    ])


def q_line_f(l4, mu2, w, bg, dc):
    k_map, j_map, _ = bg
    r = len(w)
    if r == 1:
        return q_sj_mat(j_map[w], l4, mu2)
    p4 = [l4]
    for t in range(1, r):
        p4.append(q_add(p4[t - 1], k_map[(w[t - 1],)]))
    psi = [None] * (r + 1)
    mask = 0
    for t in range(1, r + 1):
        mask |= 1 << w[t - 1]
        acc = q_sj_mat(j_map[w[:t]], l4, mu2)
        for a in range(1, t):
            acc += q_sj_mat(j_map[w[a:t]], p4[a], mu2) * psi[a]
        if t < r:
            psi[t] = acc * dc[mask]
        else:
            return acc
    raise RuntimeError("unreachable")


def q_cut_geom(qs):
    k = len(qs) - 1
    vs = qs[1:]
    gram = fmpq_mat([[q_dot(vs[i], vs[j]) for j in range(k)] for i in range(k)])
    require(bool(gram.det() != 0), "singular Gram matrix")
    rhs = fmpq_mat([[-q_sq4(vs[i]) * QHALF] for i in range(k)])
    al = gram.solve(rhs)
    lstar = (Q0, Q0, Q0, Q0)
    for i, v in enumerate(vs):
        lstar = q_add(lstar, q_scale(al[i, 0], v))
    lstar2 = q_sq4(lstar)
    cands = (
        (1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0),
        (1, 1, 0, 1), (1, 2, 3, 5), (2, 1, 5, 3), (3, 5, 1, 7),
    )
    ns, gs = [], []
    for c in cands:
        if len(ns) == 4 - k:
            break
        cq = tuple(fmpq(x) for x in c)
        b = fmpq_mat([[q_dot(cq, vs[i])] for i in range(k)])
        cs = gram.solve(b)
        w = cq
        for i, v in enumerate(vs):
            w = q_sub(w, q_scale(cs[i, 0], v))
        for ni, gi in zip(ns, gs):
            w = q_sub(w, q_scale(q_dot(w, ni) / gi, ni))
        gw = q_sq4(w)
        if gw != 0:
            den = fmpz(1)
            for x in w:
                den = den.lcm(x.q)
            wi = [x.p * (den // x.q) for x in w]
            g0 = fmpz(0)
            for x in wi:
                g0 = g0.gcd(x)
            w = tuple(fmpq(x // g0) for x in wi)
            ns.append(w)
            gs.append(q_sq4(w))
    require(len(ns) == 4 - k, "orthogonal complement basis incomplete")
    return lstar, lstar2, ns, gs


def q_basis_m4(t1, mu2):
    return [Q1, t1, mu2, t1 * mu2, mu2 * mu2]


def q_basis_m3(t1, t2, g1, g2, mu2):
    return [Q1, mu2, t1, t2, g1 * t1 * t1 - g2 * t2 * t2, 2 * t1 * t2]


def q_i_mu2r(qs, r):
    """Exact O(eps^0) value of I_m[(mu^2)^r] in units of i/(4 pi)^2 for r >= 1."""
    require(r >= 1, "q_i_mu2r r >= 1")
    m = len(qs)
    k = 2 + r - m
    if k < 0:
        return Q0
    sgn = -1 if (m + k) % 2 == 0 else 1
    pref = fmpq(sgn * fact_int(r - 1), fact_int(k))
    if k == 0:
        return pref / fact_int(m - 1)
    pairs = []
    for i in range(m):
        for j in range(i + 1, m):
            sij = q_sq4(q_sub(qs[i], qs[j]))
            if sij:
                pairs.append((i, j, -sij))
    tot = Q0
    for combo in itertools.product(pairs, repeat=k):
        exps = [0] * m
        c = Q1
        for i, j, val in combo:
            exps[i] += 1
            exps[j] += 1
            c *= val
        num = 1
        for e in exps:
            num *= fact_int(e)
        tot += c * num
    return pref * tot / fact_int(m - 1 + 2 * k)


def q_run_opp_batched(n, ks, smat, bgl_list, bgr_list, pairs, check_extra=1,
                      return_boxes=False, certify_432=False, hl_tags=None, hr_tags=None):
    """Batched exact-QQ D-dim OPP for (N=4 SYM) x right species ('s', 'g6', 'f').

    Uses degs = (4, 2, 0), reflection symmetry for m >= 3, loop-momentum-independent
    KLT kernel, and KLT-rank factorization.
    """
    nch = len(pairs)
    k_set, k_m, k2_m = {}, {}, {}
    for r in range(1, n):
        for sub in itertools.combinations(range(n), r):
            v = (Q0, Q0, Q0, Q0)
            mk = 0
            for i in sub:
                v = q_add(v, ks[i])
                mk |= 1 << i
            k_set[sub] = v
            k_m[mk] = v
            k2_m[mk] = q_sq4(v)

    sub_masks = {}
    klt_cache = {}
    for r in range(2, n - 1):
        sgn = 1 if (r + 1) % 2 == 0 else -1
        for corner in itertools.combinations(range(n), r):
            ms = []
            for sz in range(1, r):
                for sub in itertools.combinations(corner, sz):
                    mk = 0
                    for i in sub:
                        mk |= 1 << i
                    ms.append(mk)
            sub_masks[corner] = ms
            c0 = corner[0]
            perms = list(itertools.permutations(corner[1:]))
            np_ = len(perms)
            s_mat = [[sgn * q_klt_kernel(perms[ia], perms[ib], c0, smat)
                      for ib in range(np_)] for ia in range(np_)]
            klt_cache[corner] = ([a[::-1] + (c0,) for a in perms],
                                 [(c0,) + b for b in perms], s_mat, np_)

    def cycle_qs(cyc):
        qs = [(Q0, Q0, Q0, Q0)]
        for idx in range(len(cyc) - 1):
            qs.append(q_add(qs[idx], k_set[cyc[idx]]))
        return qs

    need_l = sorted({il for il, _, _ in pairs})
    need_r = sorted({(ir, md) for _, ir, md in pairs})

    def compute_cuts(l0, mu2, cyc):
        m = len(cyc)
        ls, dcs = [], []
        cur = l0
        for corner in cyc:
            if len(corner) == 1:
                dc = None
            else:
                dc = {}
                for mk in sub_masks[corner]:
                    d = q_dot2(cur, k_m[mk]) + k2_m[mk]
                    if d == 0:
                        return None
                    dc[mk] = Q1 / d
            ls.append(cur)
            dcs.append(dc)
            cur = q_add(cur, k_set[corner])

        l_data = [None] * m
        r_data = [None] * m
        for ic, corner in enumerate(cyc):
            lc, dc = ls[ic], dcs[ic]
            ld, rd = {}, {}
            if len(corner) == 1:
                c_cache = {}
                for il in need_l:
                    tag = hl_tags[il][corner[0]] if hl_tags is not None else ("L", il)
                    hit = c_cache.get(tag)
                    if hit is None:
                        bg = bgl_list[il]
                        hit = ([q_line_s(lc, corner, bg, None)],
                               [q_line_g6(lc, corner, bg, None)],
                               [q_line_f(lc, mu2, corner, bg, None)])
                        c_cache[tag] = hit
                    ld[il] = hit
                for ir, md in need_r:
                    tag = hr_tags[ir][corner[0]] if hr_tags is not None else ("R", ir)
                    hit = c_cache.get(tag)
                    if hit is not None:
                        rd[(ir, md)] = hit[0] if md == "s" else (hit[1] if md == "g6" else hit[2])
                    else:
                        bg = bgr_list[ir]
                        if md == "s":
                            rd[(ir, md)] = [q_line_s(lc, corner, bg, None)]
                        elif md == "g6":
                            rd[(ir, md)] = [q_line_g6(lc, corner, bg, None)]
                        else:
                            rd[(ir, md)] = [q_line_f(lc, mu2, corner, bg, None)]
            else:
                wl, wr, s_mat, np_ = klt_cache[corner]
                l_cache, r_cache = {}, {}
                for il in need_l:
                    tag = tuple(hl_tags[il][x] for x in corner) if hl_tags is not None else il
                    hit = l_cache.get(tag)
                    if hit is None:
                        bg = bgl_list[il]
                        hit = ([q_line_s(lc, w, bg, dc) for w in wl],
                               [q_line_g6(lc, w, bg, dc) for w in wl],
                               [q_line_f(lc, mu2, w, bg, dc) for w in wl])
                        l_cache[tag] = hit
                    ld[il] = hit
                for ir, md in need_r:
                    tag = (tuple(hr_tags[ir][x] for x in corner), md) if hr_tags is not None else (ir, md)
                    hit = r_cache.get(tag)
                    if hit is None:
                        bg = bgr_list[ir]
                        if md == "s":
                            ar = [q_line_s(lc, w, bg, dc) for w in wr]
                            hit = [sum((s_mat[ia][ib] * ar[ib] for ib in range(np_)), Q0)
                                   for ia in range(np_)]
                        else:
                            if md == "g6":
                                ar = [q_line_g6(lc, w, bg, dc) for w in wr]
                            else:
                                ar = [q_line_f(lc, mu2, w, bg, dc) for w in wr]
                            ws = []
                            for ia in range(np_):
                                acc = s_mat[ia][0] * ar[0]
                                for ib in range(1, np_):
                                    acc = acc + s_mat[ia][ib] * ar[ib]
                                ws.append(acc)
                            hit = ws
                        r_cache[tag] = hit
                    rd[(ir, md)] = hit
            l_data[ic] = ld
            r_data[ic] = rd

        # Precompute L supertraces and R traces over KLT index tuples (for n <= 6, <= 6 tuples)
        shapes = [1 if len(c) == 1 else klt_cache[c][3] for c in cyc]
        tuples = list(itertools.product(*(range(sh) for sh in shapes)))
        str_l_cache = {}
        for il in need_l:
            vals = []
            for idxs in tuples:
                acc_s = Q1
                acc_g = None
                acc_f = None
                for ic, ia in enumerate(idxs):
                    ls_, lg_, lf_ = l_data[ic][il]
                    acc_s *= ls_[ia]
                    acc_g = lg_[ia] if acc_g is None else lg_[ia] * acc_g
                    acc_f = lf_[ia] if acc_f is None else lf_[ia] * acc_f
                vals.append(mat_trace_q(acc_g) + 4 * acc_s - 4 * mat_trace_q(acc_f))
            str_l_cache[il] = vals
        tr_r_cache = {}
        for ir, md in need_r:
            vals = []
            if md == "s":
                for idxs in tuples:
                    pr = Q1
                    for ic, ia in enumerate(idxs):
                        pr *= r_data[ic][(ir, md)][ia]
                    vals.append(pr)
            else:
                for idxs in tuples:
                    acc_r = None
                    for ic, ia in enumerate(idxs):
                        mr = r_data[ic][(ir, md)][ia]
                        acc_r = mr if acc_r is None else mr * acc_r
                    vals.append(mat_trace_q(acc_r))
            tr_r_cache[(ir, md)] = vals
        nt = len(tuples)
        out = []
        for il, ir, md in pairs:
            sl = str_l_cache[il]
            tr = tr_r_cache[(ir, md)]
            tot = Q0
            for it in range(nt):
                if sl[it] and tr[it]:
                    tot += sl[it] * tr[it]
            out.append(tot)
        return out

    parents_of = {}

    def register_parents(pcyc, pqs):
        mp = len(pcyc)
        for mc in range(2, mp):
            for idxs in itertools.combinations(range(mp), mc):
                rot = idxs if idxs[0] == 0 else (idxs[mc - 1],) + idxs[:mc - 1]
                corners = []
                for t in range(mc):
                    a = rot[t]
                    b = rot[(t + 1) % mc]
                    elems = []
                    cur = a
                    while True:
                        elems.extend(pcyc[cur])
                        cur = (cur + 1) % mp
                        if cur == b:
                            break
                    corners.append(tuple(sorted(elems)))
                ccyc = tuple(corners)
                if mc == 2 and (len(ccyc[0]) == 1 or len(ccyc[1]) == 1):
                    continue
                if mc >= 3 and ccyc > rev_cycle(ccyc):
                    continue
                iset = set(idxs)
                extras = tuple(pqs[j] for j in range(mp) if j not in iset)
                parents_of.setdefault(ccyc, []).append((pcyc, pqs[rot[0]], extras))

    delta_data = {}

    def compute_sub(ccyc, l0_c, mu2):
        tot = [Q0] * nch
        for pcyc, shift, extras in parents_of.get(ccyc, ()):
            l0_p = q_sub(l0_c, shift)
            den = Q1
            for eq in extras:
                d = q_sq4(q_add(l0_p, eq)) - mu2
                if d == 0:
                    return None
                den *= d
            iden = Q1 / den
            rc = rev_cycle(pcyc)
            if pcyc <= rc:
                key = pcyc
                lp_use = l0_p
            else:
                key = rc
                k0 = k_set[pcyc[0]]
                lp_use = (-l0_p[0] - k0[0], -l0_p[1] - k0[1],
                          -l0_p[2] - k0[2], -l0_p[3] - k0[3])
            mp, geom, coeffs = delta_data[key]
            if mp == 5:
                fac = mu2 * iden
                for ich in range(nch):
                    c = coeffs[ich]
                    if c:
                        tot[ich] += c * fac
            elif mp == 4:
                ns, _, igs = geom
                t1 = q_dot(lp_use, ns[0]) * igs[0]
                bv = [x * iden for x in q_basis_m4(t1, mu2)]
                for ich in range(nch):
                    cc = coeffs[ich]
                    for j in range(5):
                        if cc[j]:
                            tot[ich] += cc[j] * bv[j]
            else:
                ns, gs, igs = geom
                t1 = q_dot(lp_use, ns[0]) * igs[0]
                t2 = q_dot(lp_use, ns[1]) * igs[1]
                bv = [x * iden for x in q_basis_m3(t1, t2, gs[0], gs[1], mu2)]
                for ich in range(nch):
                    cc = coeffs[ich]
                    for j in range(6):
                        if cc[j]:
                            tot[ich] += cc[j] * bv[j]
        return tot

    amp_rat = [Q0] * nch
    nz4 = [0] * nch
    box_d4 = []
    tri_c2 = []

    if n >= 5:
        for cyc in directed_cycles(n, 5):
            rc = rev_cycle(cyc)
            if cyc > rc:
                continue
            qs = cycle_qs(cyc)
            lstar, lstar2, _, _ = q_cut_geom(qs)
            require(bool(lstar2 != 0), "zero pentagon mu2")
            cv = compute_cuts(lstar, lstar2, cyc)
            require(cv is not None, "singular pentagon cut")
            il2 = Q1 / lstar2
            e0 = [v * il2 for v in cv]
            delta_data[cyc] = (5, None, e0)
            if any(e0):
                register_parents(cyc, qs)
                register_parents(rc, cycle_qs(rc))

    t1_pool = (0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6, -6, 7, -7, 8, -8, 9, -9)
    i42 = fmpq(-1, 6)
    for cyc in directed_cycles(n, 4):
        rc = rev_cycle(cyc)
        if cyc > rc:
            continue
        qs = cycle_qs(cyc)
        lstar, lstar2, ns, gs = q_cut_geom(qs)
        igs = [Q1 / gs[0]]
        a_rows, b_rows = [], []
        for tv in t1_pool:
            if len(a_rows) == 5 + check_extra:
                break
            t1 = fmpq(tv)
            l0 = q_add(lstar, q_scale(t1, ns[0]))
            mu2 = lstar2 + gs[0] * t1 * t1
            cv = compute_cuts(l0, mu2, cyc)
            if cv is None:
                continue
            sv = compute_sub(cyc, l0, mu2)
            if sv is None:
                continue
            a_rows.append(q_basis_m4(t1, mu2))
            b_rows.append([cv[i] - sv[i] for i in range(nch)])
        require(len(a_rows) == 5 + check_extra, "insufficient m=4 samples")
        xm = fmpq_mat(a_rows[:5]).solve(fmpq_mat(b_rows[:5]))
        for ex in range(5, 5 + check_extra):
            ar, br = a_rows[ex], b_rows[ex]
            for ich in range(nch):
                pred = sum((ar[j] * xm[j, ich] for j in range(5)), Q0)
                require(bool(pred == br[ich]), f"m=4 OPP mismatch {cyc} ch={ich}")
        coeffs = [[xm[j, ich] for j in range(5)] for ich in range(nch)]
        delta_data[cyc] = (4, (ns, gs, igs), coeffs)
        if any(any(cc) for cc in coeffs):
            register_parents(cyc, qs)
            register_parents(rc, cycle_qs(rc))
        if return_boxes:
            box_d4.append([coeffs[ich][4] for ich in range(nch)])
        for ich in range(nch):
            if coeffs[ich][0] or coeffs[ich][1]:
                nz4[ich] += 1
            if coeffs[ich][4]:
                amp_rat[ich] += coeffs[ich][4] * i42

    t2_pool = ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1),
               (2, 0), (0, 2), (2, 1), (1, 2), (-2, 1), (2, -1), (3, 1), (1, 3),
               (-2, 0), (0, -2), (3, 0), (0, 3), (2, 2), (-1, -1))
    mon3_d3 = [(a, b) for a in range(4) for b in range(4 - a)]
    need3 = 10 if certify_432 else 6 + check_extra
    i31 = fmpq(1, 2)
    for cyc in directed_cycles(n, 3):
        rc = rev_cycle(cyc)
        if cyc > rc:
            continue
        qs = cycle_qs(cyc)
        lstar, lstar2, ns, gs = q_cut_geom(qs)
        igs = [Q1 / gs[0], Q1 / gs[1]]
        a_rows, b_rows, v3_rows = [], [], []
        for u1, u2 in t2_pool:
            if len(a_rows) == need3:
                break
            t1, t2 = fmpq(u1), fmpq(u2)
            mu2 = lstar2 + gs[0] * t1 * t1 + gs[1] * t2 * t2
            bv = q_basis_m3(t1, t2, gs[0], gs[1], mu2)
            if len(a_rows) < 6 and int(fmpq_mat(a_rows + [bv]).rank()) <= len(a_rows):
                continue
            mv3 = [(t1 ** a) * (t2 ** b) for a, b in mon3_d3] if certify_432 else None
            if certify_432 and int(fmpq_mat(v3_rows + [mv3]).rank()) <= len(v3_rows):
                continue
            l0 = q_add(q_add(lstar, q_scale(t1, ns[0])), q_scale(t2, ns[1]))
            cv = compute_cuts(l0, mu2, cyc)
            if cv is None:
                continue
            sv = compute_sub(cyc, l0, mu2)
            if sv is None:
                continue
            a_rows.append(bv)
            b_rows.append([cv[i] - sv[i] for i in range(nch)])
            if certify_432:
                v3_rows.append(mv3)
        require(len(a_rows) == need3, "insufficient m=3 samples")
        if certify_432:
            require(int(fmpq_mat(v3_rows).rank()) == 10, "m=3 deg-3 not unisolvent")
        xm = fmpq_mat(a_rows[:6]).solve(fmpq_mat(b_rows[:6]))
        for ex in range(6, need3):
            ar, br = a_rows[ex], b_rows[ex]
            for ich in range(nch):
                pred = sum((ar[j] * xm[j, ich] for j in range(6)), Q0)
                require(bool(pred == br[ich]), f"m=3 OPP mismatch {cyc} ch={ich}")
        coeffs = [[xm[j, ich] for j in range(6)] for ich in range(nch)]
        delta_data[cyc] = (3, (ns, gs, igs), coeffs)
        if any(any(cc) for cc in coeffs):
            register_parents(cyc, qs)
            register_parents(rc, cycle_qs(rc))
        if return_boxes:
            tri_c2.append([coeffs[ich][1] for ich in range(nch)])
        for ich in range(nch):
            if coeffs[ich][0] or coeffs[ich][2] or coeffs[ich][3] or coeffs[ich][4] or coeffs[ich][5]:
                nz4[ich] += 1
            if coeffs[ich][1]:
                amp_rat[ich] += coeffs[ich][1] * i31

    t3_pool = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (0, -1, 0),
               (0, 0, -1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1), (2, 1, -1),
               (-1, 2, 1), (2, 0, 0), (0, 2, 0), (0, 0, 2), (1, -1, 2), (2, -1, 3))
    mon2_d2 = [(a, b, c) for a in range(3) for b in range(3 - a) for c in range(3 - a - b)]
    need2 = 10 if certify_432 else 1 + check_extra
    for cyc in directed_cycles(n, 2):
        qs = cycle_qs(cyc)
        lstar, lstar2, ns, gs = q_cut_geom(qs)
        b_rows, v2_rows = [], []
        for u1, u2, u3 in t3_pool:
            if len(b_rows) == need2:
                break
            t1, t2, t3 = fmpq(u1), fmpq(u2), fmpq(u3)
            mv2 = [(t1 ** a) * (t2 ** b) * (t3 ** c) for a, b, c in mon2_d2] if certify_432 else None
            if certify_432 and int(fmpq_mat(v2_rows + [mv2]).rank()) <= len(v2_rows):
                continue
            l0 = q_add(q_add(q_add(lstar, q_scale(t1, ns[0])), q_scale(t2, ns[1])), q_scale(t3, ns[2]))
            mu2 = lstar2 + gs[0] * t1 * t1 + gs[1] * t2 * t2 + gs[2] * t3 * t3
            cv = compute_cuts(l0, mu2, cyc)
            if cv is None:
                continue
            sv = compute_sub(cyc, l0, mu2)
            if sv is None:
                continue
            b_rows.append([cv[i] - sv[i] for i in range(nch)])
            if certify_432:
                v2_rows.append(mv2)
        require(len(b_rows) == need2, "insufficient m=2 samples")
        if certify_432:
            require(int(fmpq_mat(v2_rows).rank()) == 10, "m=2 deg-2 not unisolvent")
        for ex in range(1, need2):
            for ich in range(nch):
                require(bool(b_rows[ex][ich] == b_rows[0][ich]), f"m=2 OPP mismatch {cyc} ch={ich}")
        for ich in range(nch):
            if b_rows[0][ich]:
                nz4[ich] += 1

    if return_boxes:
        return amp_rat, nz4, box_d4, tri_c2
    return amp_rat, nz4


# Fixed non-degenerate small-integer exact-QQ kinematic points
KIN_QQ = {
    4: ([(1, 0), (1, 1), (1, 2), (0, 1)],
        [(1, 2), (2, -1), (-3, -1), (4, 3)]),
    5: ([(1, 0), (1, 1), (1, -1), (1, 2), (0, 1)],
        [(1, 2), (2, -1), (1, 3), (-4, -4), (7, 12)]),
    6: ([(1, 0), (1, 1), (1, -1), (1, 2), (1, -2), (0, 1)],
        [(4, 0), (3, -4), (5, -1), (0, -4), (-12, 9), (-22, 29)]),
    7: ([(1, 0), (1, 1), (1, -1), (1, 2), (1, -2), (1, 3), (0, 1)],
        [(2, 0), (4, -4), (4, -1), (7, -4), (-1, -4), (-16, 13), (32, -36)]),
}


def load_kin_qq(n, q, qt):
    li, lti = KIN_QQ[n]
    lams = [(fmpq(a), fmpq(b)) for a, b in li]
    lts = [(fmpq(a), fmpq(b)) for a, b in lti]
    ks = [(lams[i][0] * lts[i][0], lams[i][0] * lts[i][1],
           lams[i][1] * lts[i][0], lams[i][1] * lts[i][1]) for i in range(n)]
    for m in range(4):
        require(bool(sum((ks[i][m] for i in range(n)), Q0) == 0), f"mom cons n={n}")
    for i in range(n):
        require(bool(q_ang(q, lams[i]) != 0 and q_sq(lts[i], qt) != 0), f"ref spinor n={n}")
        for j in range(i + 1, n):
            require(bool(q_ang(lams[i], lams[j]) != 0 and q_sq(lts[i], lts[j]) != 0),
                    f"collinear n={n}")
    smat = [[q_dot2(ks[i], ks[j]) for j in range(n)] for i in range(n)]
    return lams, lts, ks, smat


def check_conventions_and_hodges():
    """Verify eps(1,2,3,4), R^+- duality/norm, I_m[mu^{2r}], t-sign, M_4^tree, and S[M] residues."""
    q = (fmpq(1), fmpq(5))
    qt = (fmpq(1), fmpq(7))
    eta = [1, -1, -1, -1]

    def to_m4(x):
        h = sp.Rational(1, 2)
        return [(x[0] + x[3]) * h, (x[1] + x[2]) * h, sp.I * (x[1] - x[2]) * h, (x[0] - x[3]) * h]

    li5, lti5 = KIN_QQ[5]
    ks5_m = [to_m4((sp.Integer(li5[i][0] * lti5[i][0]), sp.Integer(li5[i][0] * lti5[i][1]),
                    sp.Integer(li5[i][1] * lti5[i][0]), sp.Integer(li5[i][1] * lti5[i][1])))
             for i in range(5)]
    e_4i = sp.expand(4 * sp.I * sp.Matrix(ks5_m[:4]).det())
    sa = lambda i, j: li5[i][0] * li5[j][1] - li5[i][1] * li5[j][0]
    sb = lambda i, j: lti5[i][1] * lti5[j][0] - lti5[i][0] * lti5[j][1]
    e_ba = sb(0, 1) * sa(1, 2) * sb(2, 3) * sa(3, 0) - sa(0, 1) * sb(1, 2) * sa(2, 3) * sb(3, 0)
    require(bool(e_4i == e_ba and e_ba != 0), "eps(1,2,3,4) sign")

    # Self-duality of f^+- (lower indices, eps_{0123} = +1)
    for h in (-1, 1):
        eh = q_pol_hat((fmpq(li5[0][0]), fmpq(li5[0][1])),
                       (fmpq(lti5[0][0]), fmpq(lti5[0][1])), h, q, qt)
        em = to_m4([sp.Rational(int(v.p), int(v.q)) for v in eh])
        km = ks5_m[0]
        kl = [eta[m] * km[m] for m in range(4)]
        el = [eta[m] * em[m] for m in range(4)]
        fl = [[sp.expand(kl[m] * el[n] - kl[n] * el[m]) for n in range(4)] for m in range(4)]
        fu = [[sp.expand(km[m] * em[n] - km[n] * em[m]) for n in range(4)] for m in range(4)]
        dfl = [[sp.expand(sp.I * sp.Rational(1, 2) * sum(
            (eps4_int(m, n, c, d) * fu[c][d] for c in range(4) for d in range(4)), sp.Integer(0)))
            for n in range(4)] for m in range(4)]
        require(bool(dfl == [[h * v for v in row] for row in fl]), f"f^{h} self-duality")

    # (R^-)^2 normalization, I_m[mu^{2r}], M_4^tree, and t-sign via M_3(s,t,s), M_4(s,t,t,s), M_4(s,t,tb,s)
    l4, t4, ks4, sm4 = load_kin_qq(4, q, qt)
    e1m = q_pol_hat(l4[0], t4[0], -1, q, qt)
    e2m = q_pol_hat(l4[1], t4[1], -1, q, qt)
    f1f2 = 4 * (q_dot(ks4[0], ks4[1]) * q_dot(e1m, e2m) - q_dot(ks4[0], e2m) * q_dot(ks4[1], e1m))
    require(bool(f1f2 * f1f2 == q_ang(l4[0], l4[1]) ** 4), "(R^-)^2 norm")
    e1p = q_pol_hat(l4[0], t4[0], 1, q, qt)
    e2p = q_pol_hat(l4[1], t4[1], 1, q, qt)
    f1f2p = 4 * (q_dot(ks4[0], ks4[1]) * q_dot(e1p, e2p) - q_dot(ks4[0], e2p) * q_dot(ks4[1], e1p))
    require(bool(f1f2p * f1f2p == q_sq(t4[0], t4[1]) ** 4), "(R^+)^2 norm")

    z4 = (Q0, Q0, Q0, Q0)
    k01 = q_add(ks4[0], ks4[1])
    require(bool(q_i_mu2r([z4, k01], 1) == -sm4[0][1] * fmpq(1, 6)), "I_2[mu^2]")
    require(bool(q_i_mu2r([z4, ks4[0], k01], 1) == fmpq(1, 2)), "I_3[mu^2]")
    require(bool(q_i_mu2r([z4, ks4[0], k01, q_add(k01, ks4[2])], 1) == Q0), "I_4[mu^2]")
    require(bool(q_i_mu2r([z4, ks4[0], k01, q_add(k01, ks4[2])], 2) == fmpq(-1, 6)), "I_4[mu^4]")
    require(bool(q_i_mu2r([z4, z4, z4, z4, z4], 1) == Q0), "I_5[mu^2]")

    s, tt, u = sm4[0][1], sm4[1][2], sm4[0][2]
    def mtree4(hl, hr):
        el = [q_pol_hat(l4[i], t4[i], hl[i], q, qt) for i in range(4)]
        er = [q_pol_hat(l4[i], t4[i], hr[i], q, qt) for i in range(4)]
        return q_klt_raw(4, sm4, lambda o: q_amp_ym(ks4, el, o), lambda o: q_amp_ym(ks4, er, o))
    require(bool(mtree4((-1, -1, 1, 1), (-1, -1, 1, 1))
                 == q_ang(l4[0], l4[1]) ** 4 * q_sq(t4[2], t4[3]) ** 4 / (s * tt * u)), "M4_tree --++")
    require(bool(mtree4((1, -1, 1, -1), (-1, 1, -1, 1)) == u ** 3 / (s * tt)), "M4_tree t tb t tb")

    # 3-pt and 4-pt KK-scalar couplings to t, t_bar (fixing t = +(tau - i)/(tau + i))
    lk = (Q1, Q0)
    lp = (fmpq(2), fmpq(3), fmpq(-5), Q0)
    require(bool(q_dot2(lp, q_pol_hat(lk, lk, 1, q, qt)) * q_dot2(lp, q_pol_hat(lk, lk, -1, q, qt))
                 == -q_sq4(lp)), "M_3(s, t, s) != -mu^2")
    ls, _, ns, _ = q_cut_geom([z4, k01])
    l0 = q_add(ls, ns[0])
    m2 = q_sq4(l0)
    d0 = q_dot2(l0, ks4[0])
    d1 = q_dot2(l0, ks4[1])
    dc = {1: Q1 / d0, 2: Q1 / d1}
    bgl_p = q_precompute_bg(ks4, [q_pol_hat(l4[i], t4[i], 1, q, qt) for i in range(4)], 2)
    bgr_m = q_precompute_bg(ks4, [q_pol_hat(l4[i], t4[i], -1, q, qt) for i in range(4)], 2)
    bgl_pm = q_precompute_bg(ks4, [q_pol_hat(l4[i], t4[i], 1 if i == 0 else -1, q, qt) for i in range(4)], 2)
    bgr_mp = q_precompute_bg(ks4, [q_pol_hat(l4[i], t4[i], -1 if i == 0 else 1, q, qt) for i in range(4)], 2)
    m_tt = -s * q_line_s(l0, (1, 0), bgl_p, dc) * q_line_s(l0, (0, 1), bgr_m, dc)
    m_ttb = -s * q_line_s(l0, (1, 0), bgl_pm, dc) * q_line_s(l0, (0, 1), bgr_mp, dc)
    exch = m2 * m2 * (Q1 / d0 + Q1 / d1)
    require(bool(m_tt == exch), "M_4(s, t, t, s)")
    require(bool(m_ttb == exch - d0 * d1 / s + 2 * m2), "M_4(s, t, tbar, s)")

    # Symbolic S[M] collinear residues at <01> -> 0 (n=5, PP and PM) and ref-spinor independence
    eps = sp.Symbol("eps")
    al, be = sp.Rational(2), sp.Rational(3)
    l5s = [(al, sp.Integer(0)), (be, eps), (sp.Integer(1), sp.Integer(1)),
           (sp.Integer(1), sp.Integer(2)), (sp.Integer(0), sp.Integer(1))]
    t5_0 = [(sp.Integer(1), sp.Integer(2)), (sp.Integer(2), sp.Integer(-1)), (sp.Integer(1), sp.Integer(3))]
    t3s = [-sum(l5s[i][0] * t5_0[i][ad] for i in range(3)) for ad in (0, 1)]
    t4s = [-sum(l5s[i][1] * t5_0[i][ad] for i in range(3)) - 2 * t3s[ad] for ad in (0, 1)]
    t5s = t5_0 + [tuple(t3s), tuple(t4s)]
    ang_s = lambda x, y: x[0] * y[1] - x[1] * y[0]
    sq_s = lambda x, y: x[1] * y[0] - x[0] * y[1]

    def s_minor(ls_, ts_, ps):
        xr, yr = (sp.Integer(1), sp.Integer(5)), (sp.Integer(2), sp.Integer(9))
        nn, mm_ = len(ls_), len(ps)
        mat = sp.zeros(mm_, mm_)
        for ia, i in enumerate(ps):
            for ib, j in enumerate(ps):
                if i != j:
                    mat[ia, ib] = sq_s(ts_[i], ts_[j]) / ang_s(ls_[i], ls_[j])
                else:
                    mat[ia, ib] = -sum(
                        (sq_s(ts_[i], ts_[r]) * ang_s(ls_[r], xr) * ang_s(ls_[r], yr)
                         / (ang_s(ls_[i], ls_[r]) * ang_s(ls_[i], xr) * ang_s(ls_[i], yr))
                         for r in range(nn) if r != i), sp.Integer(0))
        return mat.det()

    l4r = [(sp.Integer(1), sp.Integer(0)), l5s[2], l5s[3], l5s[4]]
    t4r = [(al * t5s[0][0] + be * t5s[1][0], al * t5s[0][1] + be * t5s[1][1]), t5s[2],
           tuple(v.subs({eps: 0}, simultaneous=True) for v in t5s[3]),
           tuple(v.subs({eps: 0}, simultaneous=True) for v in t5s[4])]
    a01, b01 = ang_s(l5s[0], l5s[1]), sq_s(t5s[0], t5s[1])
    res_pp = sp.cancel(a01 * s_minor(l5s, t5s, [0, 1])).subs({eps: 0}, simultaneous=True)
    res_pm = sp.cancel(a01 * s_minor(l5s, t5s, [0, 2])).subs({eps: 0}, simultaneous=True)
    require(bool(sp.cancel(res_pp + b01 / (al * al * be * be) * s_minor(l4r, t4r, [0])) == 0),
            "S[M] PP residue")
    require(bool(sp.cancel(res_pm + b01 * be * be / (al * al) * s_minor(l4r, t4r, [1])) == 0),
            "S[M] PM residue")
    print("[1f] eps(1,2,3,4), R^+- norm/duality, I_m[mu^{2r}], M_4^tree, t-sign, and S[M] residues PASS")


# ============================================================================
# Part 2: Exact-QQ F^3 KLT (n=3..7) and D-dim 1-loop OPP (n=4, 5, 6)
# ============================================================================

def check_qq_amplitudes():
    q = (fmpq(1), fmpq(5))
    qt = (fmpq(1), fmpq(7))
    y_ref = (fmpq(2), fmpq(9))
    x_alt, y_alt = (fmpq(3), fmpq(11)), (fmpq(2), fmpq(13))

    # [2a] n=3..7 F^3 KLT seeds and n=7 MHV/NMHV F^3 KLT over exact QQ
    l3 = [(Q1, Q0), (Q1, Q1), (Q0, Q1)]
    c3 = [q_ang(l3[1], l3[2]), q_ang(l3[2], l3[0]), q_ang(l3[0], l3[1])]
    t3 = [(ci * fmpq(2), ci * fmpq(3)) for ci in c3]
    ks3 = [(l3[i][0] * t3[i][0], l3[i][0] * t3[i][1], l3[i][1] * t3[i][0], l3[i][1] * t3[i][1]) for i in range(3)]
    el3 = [q_pol_hat(l3[i], t3[i], h, q, qt) for i, h in enumerate((-1, -1, 1))]
    er3 = [q_pol_hat(l3[i], t3[i], -1, q, qt) for i in range(3)]
    require(bool(q_amp_ym(ks3, el3, (0, 1, 2)) * q_amp_f3_scaled(ks3, er3, (0, 2, 1))
                 == q_ang(l3[0], l3[1]) ** 4), "n=3 F3 (0,3) seed")
    t3p = [(Q1, Q0), (Q1, Q1), (Q0, Q1)]
    c3p = [q_sq(t3p[1], t3p[2]), q_sq(t3p[2], t3p[0]), q_sq(t3p[0], t3p[1])]
    l3p = [(ci * fmpq(2), ci * fmpq(3)) for ci in c3p]
    ks3p = [(l3p[i][0] * t3p[i][0], l3p[i][0] * t3p[i][1], l3p[i][1] * t3p[i][0], l3p[i][1] * t3p[i][1]) for i in range(3)]
    el3p = [q_pol_hat(l3p[i], t3p[i], h, q, qt) for i, h in enumerate((1, 1, -1))]
    er3p = [q_pol_hat(l3p[i], t3p[i], 1, q, qt) for i in range(3)]
    require(bool(q_amp_ym(ks3p, el3p, (0, 1, 2)) * q_amp_f3_scaled(ks3p, er3p, (0, 2, 1))
                 == q_sq(t3p[0], t3p[1]) ** 4), "n=3 F3 (3,0) seed")

    for n in (4, 5, 6, 7):
        ln, tn, ksn, smn = load_kin_qq(n, q, qt)
        elm = [q_pol_hat(ln[i], tn[i], -1 if i < 2 else 1, q, qt) for i in range(n)]
        erm = [q_pol_hat(ln[i], tn[i], -1, q, qt) for i in range(n)]
        elp = [q_pol_hat(ln[i], tn[i], 1 if i < 2 else -1, q, qt) for i in range(n)]
        erp = [q_pol_hat(ln[i], tn[i], 1, q, qt) for i in range(n)]
        mm_v = q_klt_raw(n, smn, lambda o: q_amp_ym(ksn, elm, o), lambda o: q_amp_f3_scaled(ksn, erm, o))
        mp_v = q_klt_raw(n, smn, lambda o: q_amp_ym(ksn, elp, o), lambda o: q_amp_f3_scaled(ksn, erp, o))
        fac = fmpq(fact_int(n - 2))
        require(bool(mm_v == fac * q_ang(ln[0], ln[1]) ** 4), f"n={n} F3 (0,n) seed")
        require(bool(mp_v == fac * q_sq(tn[0], tn[1]) ** 4), f"n={n} F3 (n,0) seed")

    l7, t7, ks7, sm7 = load_kin_qq(7, q, qt)
    el7_0 = [q_pol_hat(l7[i], t7[i], -1 if i < 2 else 1, q, qt) for i in range(7)]
    el7_1 = [q_pol_hat(l7[i], t7[i], -1 if i < 3 else 1, q, qt) for i in range(7)]
    d8_7 = q_ang(l7[0], l7[1]) ** 4
    for nm in range(8):
        er7 = [q_pol_hat(l7[i], t7[i], 1 if i < 7 - nm else -1, q, qt) for i in range(7)]
        mf3 = q_klt_raw(7, sm7, lambda o: q_amp_ym(ks7, el7_0, o), lambda o: q_amp_f3_scaled(ks7, er7, o))
        if nm == 2:
            require(bool(mf3 == 0), "n=7 k=0 (5,2) F3 != 0")
        elif nm >= 3:
            sm_a = q_hodges_minor(l7, t7, range(7 - nm), q, y_ref)
            sm_b = q_hodges_minor(l7, t7, range(7 - nm), x_alt, y_alt)
            require(bool(sm_a == sm_b and mf3 == fact_int(nm - 2) * sm_a * d8_7), f"n=7 F3 S[M] nm={nm}")
        else:
            require(bool(mf3 != 0), f"n=7 F3 nm={nm} zero")
    er7_3 = [q_pol_hat(l7[i], t7[i], 1 if i < 4 else -1, q, qt) for i in range(7)]
    require(bool(q_klt_raw(7, sm7, lambda o: q_amp_ym(ks7, el7_1, o),
                           lambda o: q_amp_f3_scaled(ks7, er7_3, o)) == 0), "n=7 k=1 (4,3) F3 != 0")
    print("[2a] Exact-QQ F^3 KLT seeds (0,n) and (n,0) = (n-2)! for n=3..7; n=7 S[M] and m=0=0 PASS")

    # [2b] n=4 exact-QQ OPP (all 4 anomalous sectors, s/g6/f, BPR Eq. (4), box-level gamma_0)
    l4, t4, ks4, sm4 = load_kin_qq(4, q, qt)
    el4 = [q_pol_hat(l4[i], t4[i], -1 if i < 2 else 1, q, qt) for i in range(4)]
    hr4 = [(-1, -1, -1, -1), (1, -1, -1, -1), (1, 1, 1, -1), (1, 1, 1, 1)]
    er4 = [[q_pol_hat(l4[i], t4[i], h[i], q, qt) for i in range(4)] for h in hr4]
    bgl4 = [q_precompute_bg(ks4, el4, 2)]
    bgr4 = [q_precompute_bg(ks4, e, 2) for e in er4]
    pairs4 = [(0, ir, md) for ir in range(4) for md in ("s", "g6", "f")]
    amps4, nz4, bd4, tc4 = q_run_opp_batched(4, ks4, sm4, bgl4, bgr4, pairs4,
                                             check_extra=2, return_boxes=True, certify_432=True)
    d8_4 = q_ang(l4[0], l4[1]) ** 4
    d8b_4 = q_sq(t4[2], t4[3]) ** 4
    # Check 3 undirected boxes for (0,4) and (4,0) 1 vector multiplet: d_4 = <01>^4 / [23]^4, tri c_2 = 0
    require(len(bd4) == 3 and all(bool(row[0] == d8_4 and row[9] == d8b_4) for row in bd4), "n=4 box d4")
    require(all(bool(row[0] == 0 and row[9] == 0) for row in tc4), "n=4 tri c2")
    require(bool(2 * amps4[0] == -d8_4), "n=4 (0,4) seed != -<01>^4")
    require(bool(2 * amps4[9] == -q_sq(t4[2], t4[3]) ** 4), "n=4 (4,0) seed != -[23]^4")
    eq4_13 = -q_sq(t4[0], t4[1]) * q_ang(l4[1], l4[2]) * q_ang(l4[1], l4[3]) / (
        q_ang(l4[0], l4[1]) * q_ang(l4[0], l4[2]) * q_ang(l4[0], l4[3])) * d8_4
    require(bool(2 * amps4[3] == -eq4_13), "n=4 (1,3) BPR Eq. (4)")
    er4_22 = [q_pol_hat(l4[i], t4[i], h, q, qt) for i, h in enumerate((1, 1, -1, -1))]
    require(bool(q_klt_raw(4, sm4, lambda o: q_amp_ym(ks4, el4, o, bgl4[0]),
                           lambda o: q_amp_f3_scaled(ks4, er4_22, o)) == 0), "n=4 (2,2) F3 != 0")
    for ir, hr in enumerate(hr4):
        mf3 = q_klt_raw(4, sm4, lambda o: q_amp_ym(ks4, el4, o, bgl4[0]),
                        lambda o: q_amp_f3_scaled(ks4, er4[ir], o))
        rs, rg, rf = amps4[3 * ir], amps4[3 * ir + 1], amps4[3 * ir + 2]
        ym = rg - 2 * rs
        nm = sum(1 for x in hr if x == -1)
        m = nm - 2
        exp_r = fmpq(-1, abs(m))
        require(bool(mf3 != 0 and 2 * rs == exp_r * mf3 and ym == exp_r * mf3), f"n=4 ratio {hr}")
        require(bool(ym - rf == 0 and rg - 2 * rf == 0 and rg + 4 * rs - 4 * rf == 0), f"n=4 N5/6/8 {hr}")
        require(nz4[3 * ir] == 0 and nz4[3 * ir + 1] == 0 and nz4[3 * ir + 2] == 0, f"n=4 nz4 {hr}")
    print("[2b] Exact-QQ n=4 OPP (4 sectors, s/g6/f, 12 ch, unisolvent deg 4/3/2): "
          "2s=YM=-F3/|m|, N5=N6=N8=0, nz4=0, 3 boxes d4=<12>^4 & [34]^4, BPR Eq.(4) PASS")

    # [2c] n=5 exact-QQ OPP (k=0 all 5 with s/g6/f + k=1 all 5 with s + BPR Eq. (5))
    l5, t5, ks5, sm5 = load_kin_qq(5, q, qt)
    hl5 = [(-1, -1, 1, 1, 1), (-1, -1, -1, 1, 1)]
    hr5 = [tuple([1] * (5 - nm) + [-1] * nm) for nm in range(6)]
    el5 = [[q_pol_hat(l5[i], t5[i], h[i], q, qt) for i in range(5)] for h in hl5]
    er5 = [[q_pol_hat(l5[i], t5[i], h[i], q, qt) for i in range(5)] for h in hr5]
    bgl5 = [q_precompute_bg(ks5, e, 3) for e in el5]
    bgr5 = [q_precompute_bg(ks5, e, 3) for e in er5]
    pairs5 = []
    for nm in (0, 1, 3, 4, 5):
        for md in ("s", "g6", "f"):
            pairs5.append((0, nm, md))
    for nm in (0, 1, 2, 4, 5):
        pairs5.append((1, nm, "s"))
    amps5, nz5 = q_run_opp_batched(5, ks5, sm5, bgl5, bgr5, pairs5, check_extra=1)
    rm5 = {pairs5[i]: (amps5[i], nz5[i]) for i in range(len(pairs5))}
    d8_5 = q_ang(l5[0], l5[1]) ** 4
    for il, k in ((0, 0), (1, 1)):
        for nm in range(6):
            mf3 = q_klt_raw(5, sm5, lambda o: q_amp_ym(ks5, el5[il], o, bgl5[il]),
                            lambda o: q_amp_f3_scaled(ks5, er5[nm], o))
            if nm == k + 2:
                require(bool(mf3 == 0), f"n=5 k={k} m=0 F3 != 0")
                continue
            m = nm - k - 2
            exp_r = fmpq(-1, abs(m))
            rs, nzs = rm5[(il, nm, "s")]
            require(bool(mf3 != 0 and 2 * rs == exp_r * mf3) and nzs == 0, f"n=5 k={k} nm={nm}")
            if il == 0:
                rg, nzg = rm5[(0, nm, "g6")]
                rf, nzf = rm5[(0, nm, "f")]
                ym = rg - 2 * rs
                require(bool(ym == exp_r * mf3 and ym - rf == 0 and rg - 2 * rf == 0
                             and rg + 4 * rs - 4 * rf == 0), f"n=5 full nm={nm}")
                require(nzg == 0 and nzf == 0, f"n=5 full nz4 nm={nm}")
                if nm >= 3:
                    sm_v = q_hodges_minor(l5, t5, range(5 - nm), q, y_ref)
                    require(bool(2 * rs == -fact_int(nm - 3) * sm_v * d8_5), f"n=5 S[M] nm={nm}")
    # BPR Eq. (5) exact comparison (all 5 formulas, 1-indexed)
    a5 = lambda i, j: q_ang(l5[i - 1], l5[j - 1])
    b5 = lambda i, j: q_sq(t5[i - 1], t5[j - 1])
    s5 = lambda i, j: sm5[i - 1][j - 1]
    eps5 = b5(1, 2) * a5(2, 3) * b5(3, 4) * a5(4, 1) - a5(1, 2) * b5(2, 3) * a5(3, 4) * b5(4, 1)
    pa5 = Q1
    for i in range(1, 6):
        for j in range(i + 1, 6):
            pa5 *= a5(i, j)
    eq5_05 = 2 * d8_5
    eq5_14 = -(b5(1, 2) * a5(2, 4) * a5(2, 5) / (a5(1, 2) * a5(1, 4) * a5(1, 5))
               + b5(1, 3) * a5(3, 4) * a5(3, 5) / (a5(1, 3) * a5(1, 4) * a5(1, 5))) * d8_5
    eq5_23 = -eps5 * (a5(3, 4) ** 2 * a5(4, 5) ** 2 * a5(5, 3) ** 2) / pa5 * d8_5
    def term41(i2, i3):
        pref = s5(1, i2) * s5(i3, 4) * d8_5 / (a5(1, 4) * a5(4, i3) * a5(i3, 5) * a5(5, i2) * a5(i2, 1))
        u1 = 2 * b5(1, 4) ** 2 * b5(1, i3) * b5(i2, 4) / (a5(i2, i3) * b5(4, 5) * b5(1, 5))
        u2 = (b5(1, i2) ** 2 * a5(i2, 5) ** 2 * a5(5, 1) ** 2
              + b5(i3, 4) ** 2 * a5(4, 5) ** 2 * a5(5, i3) ** 2) / (
                  a5(1, i2) * a5(i2, i3) * a5(i3, 4) * a5(4, 5) * a5(5, 1))
        return -pref * (u1 - u2)
    eq5_41 = term41(2, 3) + term41(3, 2)
    eq5_50 = Q0
    for i in range(1, 6):
        for j in range(i + 1, 6):
            r1, r2, r3 = [x for x in range(1, 6) if x != i and x != j]
            gij = b5(i, j) ** 2 * b5(r1, r2) * b5(r2, r3) * b5(r1, r3) / eps5
            eq5_50 += gij * gij / s5(i, j)
    eq5_50 *= d8_5
    for nm, eqv in ((5, eq5_05), (4, eq5_14), (3, eq5_23), (1, eq5_41), (0, eq5_50)):
        require(bool(2 * rm5[(0, nm, "s")][0] == -eqv), f"BPR Eq.(5) nm={nm}")
    print("[2c] Exact-QQ n=5 OPP (k=0 full s/g6/f + k=1 s, 20 ch): 2s=YM=-F3/|m|, "
          "N5=N6=N8=0, nz4=0, all 5 BPR Eq.(5) & S[M] PASS")

    # [2d] n=6 exact-QQ OPP (k=0 MHV, 5 spanning k=1 NMHV, k=2 MHVbar, + full s/g6/f)
    l6, t6, ks6, sm6 = load_kin_qq(6, q, qt)
    hl6 = [
        (-1, -1, 1, 1, 1, 1),    # k=0 MHV
        (-1, -1, -1, 1, 1, 1),   # k=1 NMHV #1
        (1, -1, -1, -1, 1, 1),   # k=1 NMHV #2
        (-1, 1, -1, 1, -1, 1),   # k=1 NMHV #3
        (-1, -1, 1, -1, 1, 1),   # k=1 NMHV #4
        (1, 1, -1, -1, -1, 1),   # k=1 NMHV #5
        (1, 1, -1, -1, -1, -1),  # k=2 MHVbar
    ]
    # Verify the 5 NMHV gluon configs span Sym^4(S_4 / S_2) over QQ
    li6, lti6 = KIN_QQ[6]
    ns_vecs = sp.Matrix([[lti6[i][0] for i in range(6)], [lti6[i][1] for i in range(6)]]).nullspace()
    require(len(ns_vecs) == 4, "dim S_4 != 4")
    lam_rows = [[fmpq(li6[i][0]) for i in range(6)], [fmpq(li6[i][1]) for i in range(6)]]
    basis_s4 = list(lam_rows)
    us = []
    for vec in ns_vecs:
        v = [fmpq(int(vec[r].p), int(vec[r].q)) for r in range(6)]
        if int(fmpq_mat(basis_s4 + [v]).rank()) > len(basis_s4):
            basis_s4.append(v)
            us.append(v)
    require(len(us) == 2, "dim S_4/S_2 != 2")
    v5_rows = []
    for h in hl6[1:6]:
        tri = [i for i in range(6) if h[i] == -1]
        c1 = fmpq_mat([[lam_rows[0][i] for i in tri], [lam_rows[1][i] for i in tri],
                       [us[0][i] for i in tri]]).det()
        c2 = fmpq_mat([[lam_rows[0][i] for i in tri], [lam_rows[1][i] for i in tri],
                       [us[1][i] for i in tri]]).det()
        v5_rows.append([c1 ** 4, c1 ** 3 * c2, c1 * c1 * c2 * c2, c1 * c2 ** 3, c2 ** 4])
    det_v5 = fmpq_mat(v5_rows).det()
    require(bool(det_v5 != 0), "Sym^4(S_4/S_2) 5x5 singular")

    hr6 = [tuple([1] * (6 - nm) + [-1] * nm) for nm in range(7)]
    el6 = [[q_pol_hat(l6[i], t6[i], h[i], q, qt) for i in range(6)] for h in hl6]
    er6 = [[q_pol_hat(l6[i], t6[i], h[i], q, qt) for i in range(6)] for h in hr6]
    bgl6 = [q_precompute_bg(ks6, e, 4) for e in el6]
    bgr6 = [q_precompute_bg(ks6, e, 4) for e in er6]
    pairs6 = []
    for il, h in enumerate(hl6):
        k = sum(1 for x in h if x == -1) - 2
        for nm in range(7):
            if nm != k + 2:
                pairs6.append((il, nm, "s"))
    full6 = ((0, 3), (1, 0), (1, 1), (1, 2), (1, 4), (1, 5), (1, 6))
    for il, nm in full6:
        pairs6.append((il, nm, "g6"))
        pairs6.append((il, nm, "f"))
    amps6, nz6 = q_run_opp_batched(6, ks6, sm6, bgl6, bgr6, pairs6, check_extra=1,
                                   hl_tags=hl6, hr_tags=hr6)
    rm6 = {pairs6[i]: (amps6[i], nz6[i]) for i in range(len(pairs6))}
    d8_6 = q_ang(l6[0], l6[1]) ** 4
    perms6 = list(itertools.permutations(range(1, 4)))
    al6_c = [[q_amp_ym(ks6, el6[il], (0,) + a + (4, 5), bgl6[il]) for a in perms6]
             for il in range(len(hl6))]
    ar6_c = [[q_amp_f3_scaled(ks6, er6[nm], (0,) + b + (5, 4)) for b in perms6]
             for nm in range(7)]
    sk6 = [[q_klt_kernel(a, b, 0, sm6) for b in perms6] for a in perms6]
    mf3_cache = {}
    for il, h in enumerate(hl6):
        k = sum(1 for x in h if x == -1) - 2
        for nm in range(7):
            mf3 = sum((al6_c[il][ia] * sk6[ia][ib] * ar6_c[nm][ib]
                       for ia in range(6) for ib in range(6)), Q0)
            mf3_cache[(il, nm)] = mf3
            if nm == k + 2:
                require(bool(mf3 == 0), f"n=6 il={il} m=0 F3 != 0")
                continue
            m = nm - k - 2
            rs, nzs = rm6[(il, nm, "s")]
            require(bool(mf3 != 0 and 2 * rs == fmpq(-1, abs(m)) * mf3) and nzs == 0,
                    f"n=6 il={il} nm={nm}")
            if il == 0 and nm >= 3:
                sm_v = q_hodges_minor(l6, t6, range(6 - nm), q, y_ref)
                require(bool(2 * rs == -fact_int(nm - 3) * sm_v * d8_6), f"n=6 S[M] nm={nm}")
    for il, nm in full6:
        k = sum(1 for x in hl6[il] if x == -1) - 2
        m = nm - k - 2
        mf3 = mf3_cache[(il, nm)]
        rs = rm6[(il, nm, "s")][0]
        rg, nzg = rm6[(il, nm, "g6")]
        rf, nzf = rm6[(il, nm, "f")]
        ym = rg - 2 * rs
        require(bool(ym == fmpq(-1, abs(m)) * mf3 and ym - rf == 0 and rg - 2 * rf == 0
                     and rg + 4 * rs - 4 * rf == 0), f"n=6 full il={il} nm={nm}")
        require(nzg == 0 and nzf == 0, f"n=6 full nz4 il={il} nm={nm}")
    print(f"[2d] Exact-QQ n=6 OPP (k=0, 5x k=1 [Sym^4 rk=5], k=2, + 7 full s/g6/f, {len(pairs6)} ch): "
          "2s=YM=-F3/|m|, N5=N6=N8=0, nz4=0, m=0 F3=0, S[M] PASS")


# ============================================================================
# Part 3: Finite-field (F_p) helpers, 10D N=1 SYM ([1g], [3a]), and n=7 ([3b])
# ============================================================================

def fp_dot2(x, y, p):
    return (x[0] * y[3] + x[3] * y[0] - x[1] * y[2] - x[2] * y[1]) % p


def fp_sq4(x, p):
    return (x[0] * x[3] - x[1] * x[2]) % p


def fp_pol_hat(l, lt, h, q, qt, p):
    if h == 1:
        c = pow((q[0] * l[1] - q[1] * l[0]) % p, -1, p)
        return (c * q[0] * lt[0] % p, c * q[0] * lt[1] % p,
                c * q[1] * lt[0] % p, c * q[1] * lt[1] % p)
    c = pow((lt[1] * qt[0] - lt[0] * qt[1]) % p, -1, p)
    return (c * l[0] * qt[0] % p, c * l[0] * qt[1] % p,
            c * l[1] * qt[0] % p, c * l[1] * qt[1] % p)


def fp_make_kin(n, p, seed, q, qt):
    require(n >= 4, "fp_make_kin n >= 4")
    gen = DetLCG(seed)
    lams = [(gen.mod_nz(p), gen.mod_nz(p)) for _ in range(n)]
    lts = [(gen.mod_nz(p), gen.mod_nz(p)) for _ in range(n - 2)]
    ia, ib = n - 2, n - 1
    la, lb = lams[ia], lams[ib]
    det = (la[0] * lb[1] - la[1] * lb[0]) % p
    require(det != 0, "fp_make_kin singular last pair")
    idet = pow(det, -1, p)
    lta, ltb = [0, 0], [0, 0]
    for ad in (0, 1):
        r0 = (-sum(lams[i][0] * lts[i][ad] for i in range(ia))) % p
        r1 = (-sum(lams[i][1] * lts[i][ad] for i in range(ia))) % p
        lta[ad] = (lb[1] * r0 - lb[0] * r1) * idet % p
        ltb[ad] = (-la[1] * r0 + la[0] * r1) * idet % p
    lts.append((lta[0], lta[1]))
    lts.append((ltb[0], ltb[1]))
    ks = [(lams[i][0] * lts[i][0] % p, lams[i][0] * lts[i][1] % p,
           lams[i][1] * lts[i][0] % p, lams[i][1] * lts[i][1] % p) for i in range(n)]
    for m in range(4):
        require(sum(ks[i][m] for i in range(n)) % p == 0, "fp mom cons")
    for i in range(n):
        require((q[0] * lams[i][1] - q[1] * lams[i][0]) % p != 0, "fp ref q")
        require((lts[i][1] * qt[0] - lts[i][0] * qt[1]) % p != 0, "fp ref qt")
        for j in range(i + 1, n):
            require((lams[i][0] * lams[j][1] - lams[i][1] * lams[j][0]) % p != 0, "fp ang")
            require((lts[i][1] * lts[j][0] - lts[i][0] * lts[j][1]) % p != 0, "fp sq")
    smat = [[fp_dot2(ks[i], ks[j], p) for j in range(n)] for i in range(n)]
    return lams, lts, ks, smat


def fp_precompute_bg(ks, epss, max_len, p, inv2, top_words=None, shared=None, h_tag=None):
    """Precompute sqrt(2)-free BG currents over F_p, with optional restricted top_words."""
    n = len(ks)
    k_map, j_map, v4s = {}, {}, {}
    for i in range(n):
        k_map[(i,)] = ks[i]
        j_map[(i,)] = epss[i]
        v4s[(i,)] = 0

    def fill_word(w, length, rsgn, vsgn):
        if w in j_map:
            return
        rw = w[::-1]
        if rw in j_map:
            k_map[w] = k_map[rw]
            jr = j_map[rw]
            j_map[w] = jr if rsgn == 1 else ((-jr[0]) % p, (-jr[1]) % p, (-jr[2]) % p, (-jr[3]) % p)
            v4s[w] = v4s[rw] if vsgn == 1 else (-v4s[rw]) % p
            return
        if shared is not None:
            skey = (w, tuple(h_tag[i] for i in w))
            hit = shared.get(skey)
            if hit is not None:
                k_map[w], j_map[w], v4s[w] = hit
                return
        prev = k_map[w[:length - 1]]
        kl = ks[w[length - 1]]
        kp = ((prev[0] + kl[0]) % p, (prev[1] + kl[1]) % p,
              (prev[2] + kl[2]) % p, (prev[3] + kl[3]) % p)
        k_map[w] = kp
        a0 = a1 = a2 = a3 = 0
        sc2 = 0
        for s in range(1, length):
            wx, wy = w[:s], w[s:]
            kx0, kx1, kx2, kx3 = k_map[wx]
            ky0, ky1, ky2, ky3 = k_map[wy]
            jx0, jx1, jx2, jx3 = j_map[wx]
            jy0, jy1, jy2, jy3 = j_map[wy]
            dxy2 = (jx0 * jy3 + jx3 * jy0 - jx1 * jy2 - jx2 * jy1) % p
            sc2 += dxy2
            cx2 = (2 * (kx0 * jy3 + kx3 * jy0 - kx1 * jy2 - kx2 * jy1)) % p
            cy2 = (2 * (ky0 * jx3 + ky3 * jx0 - ky1 * jx2 - ky2 * jx1)) % p
            a0 += (ky0 - kx0) * dxy2 + cx2 * jx0 - cy2 * jy0
            a1 += (ky1 - kx1) * dxy2 + cx2 * jx1 - cy2 * jy1
            a2 += (ky2 - kx2) * dxy2 + cx2 * jx2 - cy2 * jy2
            a3 += (ky3 - kx3) * dxy2 + cx2 * jx3 - cy2 * jy3
        for s1 in range(1, length - 1):
            jx0, jx1, jx2, jx3 = j_map[w[:s1]]
            for s2 in range(s1 + 1, length):
                jy0, jy1, jy2, jy3 = j_map[w[s1:s2]]
                jz0, jz1, jz2, jz3 = j_map[w[s2:]]
                dxz4 = (2 * (jx0 * jz3 + jx3 * jz0 - jx1 * jz2 - jx2 * jz1)) % p
                dxy2 = (jx0 * jy3 + jx3 * jy0 - jx1 * jy2 - jx2 * jy1) % p
                dyz2 = (jy0 * jz3 + jy3 * jz0 - jy1 * jz2 - jy2 * jz1) % p
                a0 += dxz4 * jy0 - dxy2 * jz0 - dyz2 * jx0
                a1 += dxz4 * jy1 - dxy2 * jz1 - dyz2 * jx1
                a2 += dxz4 * jy2 - dxy2 * jz2 - dyz2 * jx2
                a3 += dxz4 * jy3 - dxy2 * jz3 - dyz2 * jx3
        isp = pow((kp[0] * kp[3] - kp[1] * kp[2]) % p, -1, p) * inv2 % p
        jv = (a0 % p * isp % p, a1 % p * isp % p, a2 % p * isp % p, a3 % p * isp % p)
        vv = sc2 % p * inv2 % p
        j_map[w] = jv
        v4s[w] = vv
        if shared is not None:
            shared[(w, tuple(h_tag[i] for i in w))] = (kp, jv, vv)

    for length in range(2, max_len + 1):
        rsgn = 1 if (length - 1) % 2 == 0 else -1
        vsgn = 1 if length % 2 == 0 else -1
        words = top_words if (length == max_len and top_words is not None) else itertools.permutations(range(n), length)
        for w in words:
            fill_word(w, length, rsgn, vsgn)
    return k_map, j_map, v4s


def fp_amp_ym(ks, epss, order, p, inv2):
    n = len(order)
    require(n >= 3, "fp_amp_ym n >= 3")
    m = n - 1
    k_map, j_map = {}, {}
    for i in range(m):
        k_map[(i, i + 1)] = ks[order[i]]
        j_map[(i, i + 1)] = epss[order[i]]
    for length in range(2, m + 1):
        for i in range(m - length + 1):
            j = i + length
            pr = k_map[(i, j - 1)]
            kl = ks[order[j - 1]]
            kp = ((pr[0] + kl[0]) % p, (pr[1] + kl[1]) % p,
                  (pr[2] + kl[2]) % p, (pr[3] + kl[3]) % p)
            k_map[(i, j)] = kp
            a0 = a1 = a2 = a3 = 0
            for a in range(i + 1, j):
                kx, ky = k_map[(i, a)], k_map[(a, j)]
                jx, jy = j_map[(i, a)], j_map[(a, j)]
                dxy = fp_dot2(jx, jy, p) * inv2 % p
                cx = fp_dot2(kx, jy, p)
                cy = fp_dot2(ky, jx, p)
                a0 += (ky[0] - kx[0]) * dxy + cx * jx[0] - cy * jy[0]
                a1 += (ky[1] - kx[1]) * dxy + cx * jx[1] - cy * jy[1]
                a2 += (ky[2] - kx[2]) * dxy + cx * jx[2] - cy * jy[2]
                a3 += (ky[3] - kx[3]) * dxy + cx * jx[3] - cy * jy[3]
            for a in range(i + 1, j - 1):
                jx = j_map[(i, a)]
                for b in range(a + 1, j):
                    jy, jz = j_map[(a, b)], j_map[(b, j)]
                    dxz = fp_dot2(jx, jz, p)
                    dxy = fp_dot2(jx, jy, p) * inv2 % p
                    dyz = fp_dot2(jy, jz, p) * inv2 % p
                    a0 += dxz * jy[0] - dxy * jz[0] - dyz * jx[0]
                    a1 += dxz * jy[1] - dxy * jz[1] - dyz * jx[1]
                    a2 += dxz * jy[2] - dxy * jz[2] - dyz * jx[2]
                    a3 += dxz * jy[3] - dxy * jz[3] - dyz * jx[3]
            if length < m:
                isp = pow(fp_sq4(kp, p), -1, p)
                j_map[(i, j)] = (a0 % p * isp % p, a1 % p * isp % p,
                                 a2 % p * isp % p, a3 % p * isp % p)
            else:
                j_map[(i, j)] = (a0 % p, a1 % p, a2 % p, a3 % p)
    return fp_dot2(j_map[(0, m)], epss[order[m]], p)


def fp_amp_f3_scaled(ks, epss, order, p, inv2):
    n = len(order)
    require(n >= 3, "fp_amp_f3 n >= 3")
    k_map, j_map = {}, {}
    for i in range(n):
        idx = order[i]
        k_map[(i, 1)] = ks[idx]
        j_map[(i, 1)] = epss[idx]
    for length in range(2, n - 1):
        for i in range(n):
            pr = k_map[(i, length - 1)]
            kl = k_map[((i + length - 1) % n, 1)]
            kp = ((pr[0] + kl[0]) % p, (pr[1] + kl[1]) % p,
                  (pr[2] + kl[2]) % p, (pr[3] + kl[3]) % p)
            k_map[(i, length)] = kp
            a0 = a1 = a2 = a3 = 0
            for l1 in range(1, length):
                l2 = length - l1
                i2 = (i + l1) % n
                kx, ky = k_map[(i, l1)], k_map[(i2, l2)]
                jx, jy = j_map[(i, l1)], j_map[(i2, l2)]
                dxy = fp_dot2(jx, jy, p) * inv2 % p
                cx = fp_dot2(kx, jy, p)
                cy = fp_dot2(ky, jx, p)
                a0 += (ky[0] - kx[0]) * dxy + cx * jx[0] - cy * jy[0]
                a1 += (ky[1] - kx[1]) * dxy + cx * jx[1] - cy * jy[1]
                a2 += (ky[2] - kx[2]) * dxy + cx * jx[2] - cy * jy[2]
                a3 += (ky[3] - kx[3]) * dxy + cx * jx[3] - cy * jy[3]
            for l1 in range(1, length - 1):
                jx = j_map[(i, l1)]
                i2 = (i + l1) % n
                for l2 in range(1, length - l1):
                    l3 = length - l1 - l2
                    i3 = (i2 + l2) % n
                    jy, jz = j_map[(i2, l2)], j_map[(i3, l3)]
                    dxz = fp_dot2(jx, jz, p)
                    dxy = fp_dot2(jx, jy, p) * inv2 % p
                    dyz = fp_dot2(jy, jz, p) * inv2 % p
                    a0 += dxz * jy[0] - dxy * jz[0] - dyz * jx[0]
                    a1 += dxz * jy[1] - dxy * jz[1] - dyz * jx[1]
                    a2 += dxz * jy[2] - dxy * jz[2] - dyz * jx[2]
                    a3 += dxz * jy[3] - dxy * jz[3] - dyz * jx[3]
            isp = pow(fp_sq4(kp, p), -1, p)
            j_map[(i, length)] = (a0 % p * isp % p, a1 % p * isp % p,
                                  a2 % p * isp % p, a3 % p * isp % p)

    def raise_v(v):
        return (v[3] * inv2 % p, (-v[2]) * inv2 % p, (-v[1]) * inv2 % p, v[0] * inv2 % p)

    ku_map = {k: raise_v(v) for k, v in k_map.items()}
    ju_map = {k: raise_v(v) for k, v in j_map.items()}
    f_map = {}
    for length in range(1, n - 1):
        for i in range(n):
            k, ku = k_map[(i, length)], ku_map[(i, length)]
            j, ju = j_map[(i, length)], ju_map[(i, length)]
            mat = [[(ku[a] * j[b] - ju[a] * k[b]) % p for b in range(4)] for a in range(4)]
            for l1 in range(1, length):
                l2 = length - l1
                i2 = (i + l1) % n
                j1, ju1 = j_map[(i, l1)], ju_map[(i, l1)]
                j2, ju2 = j_map[(i2, l2)], ju_map[(i2, l2)]
                for a in range(4):
                    ra = mat[a]
                    for b in range(4):
                        ra[b] = (ra[b] + ju1[a] * j2[b] - ju2[a] * j1[b]) % p
            f_map[(i, length)] = nmod_mat(mat, p)
    tot = 0
    for c1 in range(n - 2):
        for c2 in range(c1 + 1, n - 1):
            fx = f_map[(c1, c2 - c1)]
            for c3 in range(c2 + 1, n):
                tot += mat_trace_mod(fx * f_map[(c2, c3 - c2)] * f_map[(c3, n - c3 + c1)], p)
    return (4 * tot) % p


def fp_klt_kernel(a, b, p0, smat, p):
    pos = {x: i for i, x in enumerate(b)}
    res = 1
    for t, at in enumerate(a):
        s = smat[p0][at]
        pt = pos[at]
        for q in range(t):
            aq = a[q]
            if pos[aq] < pt:
                s += smat[at][aq]
        res = res * (s % p) % p
    return res


def fp_klt_raw(n, smat, al_fn, ar_fn, p):
    require(n >= 3, "fp_klt_raw n >= 3")
    perms = list(itertools.permutations(range(1, n - 2)))
    al = [al_fn((0,) + a + (n - 2, n - 1)) for a in perms]
    ar = [ar_fn((0,) + b + (n - 1, n - 2)) for b in perms]
    tot = 0
    for ia, a in enumerate(perms):
        ala = al[ia]
        if not ala:
            continue
        for ib, b in enumerate(perms):
            arb_v = ar[ib]
            if arb_v:
                tot += ala * fp_klt_kernel(a, b, 0, smat, p) % p * arb_v
    return tot % p


def fp_line_s(l4, w, bg, dc, p):
    k_map, j_map, v4s = bg
    r = len(w)
    if r == 1:
        j = j_map[w]
        return (l4[0] * j[3] + l4[3] * j[0] - l4[1] * j[2] - l4[2] * j[1]) % p
    phi = [0] * (r + 1)
    phi[0] = 1
    p4 = [l4]
    for t in range(1, r):
        pr = p4[t - 1]
        kw = k_map[(w[t - 1],)]
        p4.append(((pr[0] + kw[0]) % p, (pr[1] + kw[1]) % p,
                   (pr[2] + kw[2]) % p, (pr[3] + kw[3]) % p))
    mask = 0
    for t in range(1, r + 1):
        mask |= 1 << w[t - 1]
        acc = 0
        for a in range(t):
            pa = phi[a]
            if pa:
                wy = w[a:t]
                pv = p4[a]
                j = j_map[wy]
                acc += pa * ((pv[0] * j[3] + pv[3] * j[0] - pv[1] * j[2] - pv[2] * j[1] - v4s[wy]) % p)
        if t < r:
            phi[t] = acc % p * dc[mask] % p
        else:
            return acc % p
    raise RuntimeError("unreachable")


def fp_cut_geom(qs, p, inv2):
    k = len(qs) - 1
    vs = qs[1:]
    gram = nmod_mat([[fp_dot2(vs[i], vs[j], p) for j in range(k)] for i in range(k)], p)
    require(int(gram.det()) != 0, "fp singular Gram")
    rhs = nmod_mat([[(-fp_sq4(vs[i], p)) % p] for i in range(k)], p)
    al = gram.solve(rhs)
    ls0 = ls1 = ls2 = ls3 = 0
    for i, v in enumerate(vs):
        ci = int(al[i, 0])
        ls0 += ci * v[0]
        ls1 += ci * v[1]
        ls2 += ci * v[2]
        ls3 += ci * v[3]
    lstar = (ls0 % p, ls1 % p, ls2 % p, ls3 % p)
    lstar2 = (lstar[0] * lstar[3] - lstar[1] * lstar[2]) % p
    if k == 4:
        return lstar, lstar2, [], []
    cands = (
        (1, 0, 0, 1), (1, 0, 0, p - 1), (0, 1, 1, 0), (0, 1, p - 1, 0),
        (1, 1, 0, 1), (1, 2, 3, 5), (2, 1, 5, 3), (3, 5, 1, 7),
    )
    ns, gs = [], []
    for cq in cands:
        if len(ns) == 4 - k:
            break
        b = nmod_mat([[fp_dot2(cq, vs[i], p)] for i in range(k)], p)
        cs = gram.solve(b)
        w0, w1, w2, w3 = cq
        for i, v in enumerate(vs):
            ci = int(cs[i, 0])
            w0 -= ci * v[0]
            w1 -= ci * v[1]
            w2 -= ci * v[2]
            w3 -= ci * v[3]
        w = (w0 % p, w1 % p, w2 % p, w3 % p)
        for ni, gi in zip(ns, gs):
            cf = fp_dot2(w, ni, p) * inv2 % p * pow(gi, -1, p) % p
            w = ((w[0] - cf * ni[0]) % p, (w[1] - cf * ni[1]) % p,
                 (w[2] - cf * ni[2]) % p, (w[3] - cf * ni[3]) % p)
        gw = (w[0] * w[3] - w[1] * w[2]) % p
        if gw != 0:
            ns.append(w)
            gs.append(gw)
    require(len(ns) == 4 - k, "fp orthogonal basis incomplete")
    return lstar, lstar2, ns, gs


def fp_opp_driver(n, k_set, nch, cut_fn, p, inv2, check_extra=1, require_qr=False):
    """Generic F_p D-dim OPP driver (degs = 4, 2, 0, reflection symmetry for m >= 3)."""
    def cycle_qs(cyc):
        qs = [(0, 0, 0, 0)]
        for idx in range(len(cyc) - 1):
            pr = qs[idx]
            kc = k_set[cyc[idx]]
            qs.append(((pr[0] + kc[0]) % p, (pr[1] + kc[1]) % p,
                       (pr[2] + kc[2]) % p, (pr[3] + kc[3]) % p))
        return qs

    parents_of = {}
    delta_data = {}

    def register_parents(pcyc, pqs, rec, is_rev, k0):
        mp = len(pcyc)
        for mc in range(2, mp):
            for idxs in itertools.combinations(range(mp), mc):
                rot = idxs if idxs[0] == 0 else (idxs[mc - 1],) + idxs[:mc - 1]
                corners = []
                for t in range(mc):
                    a = rot[t]
                    b = rot[(t + 1) % mc]
                    elems = []
                    cur = a
                    while True:
                        elems.extend(pcyc[cur])
                        cur = (cur + 1) % mp
                        if cur == b:
                            break
                    corners.append(tuple(sorted(elems)))
                ccyc = tuple(corners)
                if mc == 2 and (len(ccyc[0]) == 1 or len(ccyc[1]) == 1):
                    continue
                if mc >= 3 and ccyc > rev_cycle(ccyc):
                    continue
                iset = set(idxs)
                extras = tuple(pqs[j] for j in range(mp) if j not in iset)
                parents_of.setdefault(ccyc, []).append((rec, pqs[rot[0]], extras, is_rev, k0))

    def compute_sub(ccyc, l0_c, mu2):
        tot = [0] * nch
        c0, c1, c2, c3 = l0_c
        mu4 = mu2 * mu2 % p
        for rec, sh, extras, is_rev, k0 in parents_of.get(ccyc, ()):
            p0 = (c0 - sh[0]) % p
            p1 = (c1 - sh[1]) % p
            p2 = (c2 - sh[2]) % p
            p3 = (c3 - sh[3]) % p
            den = 1
            for eq in extras:
                x0 = p0 + eq[0]
                x1 = p1 + eq[1]
                x2 = p2 + eq[2]
                x3 = p3 + eq[3]
                d = (x0 * x3 - x1 * x2 - mu2) % p
                if d == 0:
                    return None
                den = den * d % p
            iden = pow(den, -1, p)
            mp, geom, coeffs = rec
            if mp == 5:
                fac = mu2 * iden % p
                for ich in range(nch):
                    cv = coeffs[ich]
                    if cv:
                        tot[ich] += cv * fac
            elif mp == 4:
                if is_rev:
                    u0, u1, u2, u3 = -p0 - k0[0], -p1 - k0[1], -p2 - k0[2], -p3 - k0[3]
                else:
                    u0, u1, u2, u3 = p0, p1, p2, p3
                n0, ih0 = geom
                t1 = (u0 * n0[3] + u3 * n0[0] - u1 * n0[2] - u2 * n0[1]) % p * ih0 % p
                b0 = iden
                b1 = t1 * iden % p
                b2 = mu2 * iden % p
                b3 = t1 * b2 % p
                b4 = mu4 * iden % p
                for ich in range(nch):
                    cc = coeffs[ich]
                    if cc is not None:
                        tot[ich] += cc[0] * b0 + cc[1] * b1 + cc[2] * b2 + cc[3] * b3 + cc[4] * b4
            else:
                if is_rev:
                    u0, u1, u2, u3 = -p0 - k0[0], -p1 - k0[1], -p2 - k0[2], -p3 - k0[3]
                else:
                    u0, u1, u2, u3 = p0, p1, p2, p3
                n0, n1, g0, g1, ih0, ih1 = geom
                t1 = (u0 * n0[3] + u3 * n0[0] - u1 * n0[2] - u2 * n0[1]) % p * ih0 % p
                t2 = (u0 * n1[3] + u3 * n1[0] - u1 * n1[2] - u2 * n1[1]) % p * ih1 % p
                b0 = iden
                b1 = mu2 * iden % p
                b2 = t1 * iden % p
                b3 = t2 * iden % p
                b4 = (g0 * t1 * t1 - g1 * t2 * t2) % p * iden % p
                b5 = (2 * t1 * t2) % p * iden % p
                for ich in range(nch):
                    cc = coeffs[ich]
                    if cc is not None:
                        tot[ich] += (cc[0] * b0 + cc[1] * b1 + cc[2] * b2
                                     + cc[3] * b3 + cc[4] * b4 + cc[5] * b5)
        return [x % p for x in tot]

    amp_rat = [0] * nch
    nz4 = 0

    if n >= 5:
        require(not require_qr, "require_qr only for n=4")
        for cyc in directed_cycles(n, 5):
            rc = rev_cycle(cyc)
            if cyc > rc:
                continue
            qs = cycle_qs(cyc)
            lstar, lstar2, _, _ = fp_cut_geom(qs, p, inv2)
            require(lstar2 != 0, "fp zero pentagon mu2")
            cv = cut_fn(lstar, lstar2, cyc, None)
            require(cv is not None, "fp singular pentagon cut")
            il2 = pow(lstar2, -1, p)
            e0 = [v * il2 % p for v in cv]
            rec = (5, None, e0)
            delta_data[cyc] = rec
            if any(e0):
                k0 = k_set[cyc[0]]
                register_parents(cyc, qs, rec, False, k0)
                register_parents(rc, cycle_qs(rc), rec, True, k0)

    i42 = (-pow(6, -1, p)) % p
    for cyc in directed_cycles(n, 4):
        rc = rev_cycle(cyc)
        if cyc > rc:
            continue
        qs = cycle_qs(cyc)
        lstar, lstar2, ns, gs = fp_cut_geom(qs, p, inv2)
        n0, g0 = ns[0], gs[0]
        ih0 = pow(g0, -1, p) * inv2 % p
        a_rows, b_rows = [], []
        for tv in range(0, 200):
            if len(a_rows) == 5 + check_extra:
                break
            t1 = tv if tv % 2 == 0 else (p - (tv + 1) // 2)
            if tv % 2 == 0:
                t1 = tv // 2
            mu2 = (lstar2 + g0 * t1 * t1) % p
            mu_val = None
            if require_qr:
                if mu2 == 0:
                    continue
                mu_val = mod_sqrt(mu2, p)
                if mu_val is None:
                    continue
            l0 = ((lstar[0] + t1 * n0[0]) % p, (lstar[1] + t1 * n0[1]) % p,
                  (lstar[2] + t1 * n0[2]) % p, (lstar[3] + t1 * n0[3]) % p)
            cv = cut_fn(l0, mu2, cyc, mu_val)
            if cv is None:
                continue
            sv = compute_sub(cyc, l0, mu2)
            if sv is None:
                continue
            a_rows.append([1, t1, mu2, t1 * mu2 % p, mu2 * mu2 % p])
            b_rows.append([(cv[i] - sv[i]) % p for i in range(nch)])
        require(len(a_rows) == 5 + check_extra, "fp insufficient m=4 samples")
        xm = nmod_mat(a_rows[:5], p).solve(nmod_mat(b_rows[:5], p))
        for ex in range(5, 5 + check_extra):
            ar, br = a_rows[ex], b_rows[ex]
            for ich in range(nch):
                pred = sum(ar[j] * int(xm[j, ich]) for j in range(5)) % p
                require(pred == br[ich], f"fp m=4 OPP mismatch {cyc} ch={ich}")
        coeffs = []
        any_nz = False
        for ich in range(nch):
            cc = tuple(int(xm[j, ich]) for j in range(5))
            if cc[0] or cc[1]:
                nz4 += 1
            if cc[4]:
                amp_rat[ich] = (amp_rat[ich] + cc[4] * i42) % p
            if any(cc):
                coeffs.append(cc)
                any_nz = True
            else:
                coeffs.append(None)
        rec = (4, (n0, ih0), coeffs)
        delta_data[cyc] = rec
        if any_nz:
            k0 = k_set[cyc[0]]
            register_parents(cyc, qs, rec, False, k0)
            register_parents(rc, cycle_qs(rc), rec, True, k0)

    t2_base = [(0, 0), (1, 0), (p - 1, 0), (0, 1), (0, p - 1), (1, 1), (2, 1), (1, 2)]
    gen2 = DetLCG(314159)
    for _ in range(120):
        t2_base.append((gen2.small(50) % p, gen2.small(50) % p))
    for cyc in directed_cycles(n, 3):
        rc = rev_cycle(cyc)
        if cyc > rc:
            continue
        qs = cycle_qs(cyc)
        lstar, lstar2, ns, gs = fp_cut_geom(qs, p, inv2)
        n0, n1 = ns[0], ns[1]
        g0, g1 = gs[0], gs[1]
        ih0 = pow(g0, -1, p) * inv2 % p
        ih1 = pow(g1, -1, p) * inv2 % p
        a_rows, b_rows = [], []
        for t1, t2 in t2_base:
            if len(a_rows) == 6 + check_extra:
                break
            mu2 = (lstar2 + g0 * t1 * t1 + g1 * t2 * t2) % p
            mu_val = None
            if require_qr:
                if mu2 == 0:
                    continue
                mu_val = mod_sqrt(mu2, p)
                if mu_val is None:
                    continue
            bv = [1, mu2, t1, t2, (g0 * t1 * t1 - g1 * t2 * t2) % p, (2 * t1 * t2) % p]
            if len(a_rows) < 6 and int(nmod_mat(a_rows + [bv], p).rank()) <= len(a_rows):
                continue
            l0 = ((lstar[0] + t1 * n0[0] + t2 * n1[0]) % p,
                  (lstar[1] + t1 * n0[1] + t2 * n1[1]) % p,
                  (lstar[2] + t1 * n0[2] + t2 * n1[2]) % p,
                  (lstar[3] + t1 * n0[3] + t2 * n1[3]) % p)
            cv = cut_fn(l0, mu2, cyc, mu_val)
            if cv is None:
                continue
            sv = compute_sub(cyc, l0, mu2)
            if sv is None:
                continue
            a_rows.append(bv)
            b_rows.append([(cv[i] - sv[i]) % p for i in range(nch)])
        require(len(a_rows) == 6 + check_extra, "fp insufficient m=3 samples")
        xm = nmod_mat(a_rows[:6], p).solve(nmod_mat(b_rows[:6], p))
        for ex in range(6, 6 + check_extra):
            ar, br = a_rows[ex], b_rows[ex]
            for ich in range(nch):
                pred = sum(ar[j] * int(xm[j, ich]) for j in range(6)) % p
                require(pred == br[ich], f"fp m=3 OPP mismatch {cyc} ch={ich}")
        coeffs = []
        any_nz = False
        for ich in range(nch):
            cc = tuple(int(xm[j, ich]) for j in range(6))
            if cc[0] or cc[2] or cc[3] or cc[4] or cc[5]:
                nz4 += 1
            if cc[1]:
                amp_rat[ich] = (amp_rat[ich] + cc[1] * inv2) % p
            if any(cc):
                coeffs.append(cc)
                any_nz = True
            else:
                coeffs.append(None)
        rec = (3, (n0, n1, g0, g1, ih0, ih1), coeffs)
        delta_data[cyc] = rec
        if any_nz:
            k0 = k_set[cyc[0]]
            register_parents(cyc, qs, rec, False, k0)
            register_parents(rc, cycle_qs(rc), rec, True, k0)

    t3_base = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (2, 1, p - 1)]
    for _ in range(80):
        t3_base.append((gen2.small(50) % p, gen2.small(50) % p, gen2.small(50) % p))
    for cyc in directed_cycles(n, 2):
        qs = cycle_qs(cyc)
        lstar, lstar2, ns, gs = fp_cut_geom(qs, p, inv2)
        n0, n1, n2 = ns[0], ns[1], ns[2]
        g0, g1, g2 = gs[0], gs[1], gs[2]
        b_rows = []
        for t1, t2, t3 in t3_base:
            if len(b_rows) == 1 + check_extra:
                break
            mu2 = (lstar2 + g0 * t1 * t1 + g1 * t2 * t2 + g2 * t3 * t3) % p
            mu_val = None
            if require_qr:
                if mu2 == 0:
                    continue
                mu_val = mod_sqrt(mu2, p)
                if mu_val is None:
                    continue
            l0 = ((lstar[0] + t1 * n0[0] + t2 * n1[0] + t3 * n2[0]) % p,
                  (lstar[1] + t1 * n0[1] + t2 * n1[1] + t3 * n2[1]) % p,
                  (lstar[2] + t1 * n0[2] + t2 * n1[2] + t3 * n2[2]) % p,
                  (lstar[3] + t1 * n0[3] + t2 * n1[3] + t3 * n2[3]) % p)
            cv = cut_fn(l0, mu2, cyc, mu_val)
            if cv is None:
                continue
            sv = compute_sub(cyc, l0, mu2)
            if sv is None:
                continue
            b_rows.append([(cv[i] - sv[i]) % p for i in range(nch)])
        require(len(b_rows) == 1 + check_extra, "fp insufficient m=2 samples")
        for ex in range(1, 1 + check_extra):
            for ich in range(nch):
                require(b_rows[ex][ich] == b_rows[0][ich], f"fp m=2 OPP mismatch {cyc} ch={ich}")
        for ich in range(nch):
            if b_rows[0][ich]:
                nz4 += 1
    return amp_rat, nz4


def build_10d_sigma():
    """Build real symmetric 16x16 10D Pauli matrices (entries in {-1, 0, 1}) via octonions."""
    triples = ((1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 7), (5, 6, 1), (6, 7, 2), (7, 1, 3))

    def oct_mul(i, j):
        if i == 0:
            return 1, j
        if j == 0:
            return 1, i
        if i == j:
            return -1, 0
        for a, b, c in triples:
            if (i, j) in ((a, b), (b, c), (c, a)):
                return 1, ({a, b, c} - {i, j}).pop()
            if (i, j) in ((b, a), (c, b), (a, c)):
                return -1, ({a, b, c} - {i, j}).pop()
        raise RuntimeError("oct_mul invalid")

    sig_up = [[[0] * 16 for _ in range(16)] for _ in range(10)]
    sbar_up = [[[0] * 16 for _ in range(16)] for _ in range(10)]
    for a in range(16):
        sig_up[0][a][a] = 1
        sbar_up[0][a][a] = 1
        sig_up[3][a][a] = 1 if a < 8 else -1
        sbar_up[3][a][a] = -1 if a < 8 else 1
    idx8 = (1, 2, 4, 5, 6, 7, 8, 9)
    for ii, m in enumerate(idx8):
        for ad in range(8):
            s, a = oct_mul(ii, ad)
            sig_up[m][a][8 + ad] = s
            sig_up[m][8 + ad][a] = s
            sbar_up[m][a][8 + ad] = -s
            sbar_up[m][8 + ad][a] = -s
    sig_row = [[None] * 16 for _ in range(10)]
    for m in range(10):
        for a in range(16):
            nz = [(b, sig_up[m][a][b]) for b in range(16) if sig_up[m][a][b]]
            require(len(nz) == 1, "sig_row sparsity")
            sig_row[m][a] = nz[0]
    return sig_up, sbar_up, sig_row


class Sym10Engine:
    """10D N=1 SYM Berends-Giele and line-amplitude engine over F_p (p = 10^9 + 9)."""

    def __init__(self, sig_up, sbar_up, sig_row):
        self.p = 1000000009
        p = self.p
        self.inv2 = (p + 1) // 2
        self.ii = mod_sqrt(p - 1, p)
        self.r2 = mod_sqrt(2, p)
        require(self.ii is not None and self.r2 is not None, "sqrt(-1) or sqrt(2) missing")
        self.g = pow(self.r2, -1, p)
        self.g2 = self.inv2
        self.eta = (1, -1, -1, -1, -1, -1, -1, -1, -1, -1)
        self.sig_row = sig_row
        self.sig_m = [nmod_mat(sig_up[m], p) for m in range(10)]
        self.sbar_m = [nmod_mat(sbar_up[m], p) for m in range(10)]
        self.i10 = nmod_mat([[1 if i == j else 0 for j in range(10)] for i in range(10)], p)
        self.i16 = nmod_mat([[1 if i == j else 0 for j in range(16)] for i in range(16)], p)
        self.sa0 = nmod_mat([[1 if i == j else 0 for j in range(26)] for i in range(10)], p)
        self.sf0 = nmod_mat([[1 if i + 10 == j else 0 for j in range(26)] for i in range(16)], p)

    def dot10(self, x, y):
        return (x[0] * y[0] - sum(x[i] * y[i] for i in range(1, 10))) % self.p

    def to_mink4(self, v):
        p, h = self.p, self.inv2
        return [(v[0] + v[3]) * h % p, (v[1] + v[2]) * h % p,
                (v[1] - v[2]) * self.ii % p * h % p, (v[0] - v[3]) * h % p]

    def slash(self, v):
        p = self.p
        res = [[0] * 16 for _ in range(16)]
        for m in range(10):
            c = v[m]
            if not c:
                continue
            if m > 0:
                c = -c
            sr = self.sig_row[m]
            for a in range(16):
                b, s = sr[a]
                res[a][b] += c if s == 1 else -c
        return nmod_mat([[x % p for x in row] for row in res], p)

    def bslash(self, v):
        p = self.p
        res = [[0] * 16 for _ in range(16)]
        for m in range(10):
            c = v[m]
            if not c:
                continue
            sr = self.sig_row[m]
            for a in range(16):
                b, s = sr[a]
                res[a][b] += c if s == 1 else -c
        return nmod_mat([[x % p for x in row] for row in res], p)

    def apply_slash(self, v, psi):
        p = self.p
        out = [0] * 16
        for m in range(10):
            c = v[m]
            if not c:
                continue
            if m > 0:
                c = -c
            sr = self.sig_row[m]
            for a in range(16):
                b, s = sr[a]
                out[a] += (c if s == 1 else -c) * psi[b]
        return [x % p for x in out]

    def apply_bslash(self, v, chi):
        p = self.p
        out = [0] * 16
        for m in range(10):
            c = v[m]
            if not c:
                continue
            sr = self.sig_row[m]
            for a in range(16):
                b, s = sr[a]
                out[a] += (c if s == 1 else -c) * chi[b]
        return [x % p for x in out]

    def psi_sig_psi(self, px, py):
        p = self.p
        out = [0] * 10
        for m in range(10):
            sr = self.sig_row[m]
            acc = 0
            for a in range(16):
                b, s = sr[a]
                acc += px[a] * py[b] if s == 1 else -px[a] * py[b]
            out[m] = acc % p
        return out

    @staticmethod
    def inv_sign(fx, fy):
        c = 0
        for x in fx:
            for y in fy:
                if x > y:
                    c ^= 1
        return -1 if c else 1

    def precompute_bg(self, ks10, ext, max_len):
        """BG currents with calibrated (c_af, c_ff) = (-1, 1) and cached line vertices."""
        p, g, g2, eta = self.p, self.g, self.g2, self.eta
        n = len(ks10)
        km, am, pm, fm = {}, {}, {}, {}
        for i in range(n):
            km[(i,)] = ks10[i]
            if ext[i][0] == "b":
                am[(i,)] = ext[i][1]
                pm[(i,)] = None
                fm[(i,)] = ()
            else:
                am[(i,)] = None
                pm[(i,)] = ext[i][1]
                fm[(i,)] = (i,)
        for length in range(2, max_len + 1):
            for w in itertools.permutations(range(n), length):
                pr = km[w[:length - 1]]
                kl = ks10[w[length - 1]]
                kp = [(pr[m] + kl[m]) % p for m in range(10)]
                km[w] = kp
                fs = tuple(sorted(i for i in w if ext[i][0] == "f"))
                fm[w] = fs
                ik2 = pow(self.dot10(kp, kp), -1, p)
                if len(fs) % 2 == 0:
                    acc = [0] * 10
                    for s in range(1, length):
                        wx, wy = w[:s], w[s:]
                        sgn = self.inv_sign(fm[wx], fm[wy])
                        ax, ay = am[wx], am[wy]
                        if ax is not None and ay is not None:
                            kx, ky = km[wx], km[wy]
                            dxy = self.dot10(ax, ay)
                            cx = (2 * self.dot10(kx, ay) + self.dot10(ky, ay)) % p
                            cy = (2 * self.dot10(ky, ax) + self.dot10(kx, ax)) % p
                            gs = g if sgn == 1 else -g
                            for m in range(10):
                                acc[m] += gs * ((ky[m] - kx[m]) * dxy + cx * ax[m] - cy * ay[m])
                        px, py = pm[wx], pm[wy]
                        if px is not None and py is not None:
                            vv = self.psi_sig_psi(px, py)
                            gs = g if sgn == 1 else -g
                            for m in range(10):
                                acc[m] += gs * vv[m]
                    for s1 in range(1, length - 1):
                        wx = w[:s1]
                        ax = am[wx]
                        if ax is None:
                            continue
                        for s2 in range(s1 + 1, length):
                            wy, wz = w[s1:s2], w[s2:]
                            ay, az = am[wy], am[wz]
                            if ay is None or az is None:
                                continue
                            sgn = self.inv_sign(fm[wx], fm[wy]) * self.inv_sign(fm[wx] + fm[wy], fm[wz])
                            dxz = self.dot10(ax, az)
                            dxy = self.dot10(ax, ay)
                            dyz = self.dot10(ay, az)
                            gs = g2 if sgn == 1 else -g2
                            for m in range(10):
                                acc[m] += gs * (2 * dxz * ay[m] - dxy * az[m] - dyz * ax[m])
                    am[w] = [x % p * ik2 % p for x in acc]
                    pm[w] = None
                else:
                    acc = [0] * 16
                    for s in range(1, length):
                        wx, wy = w[:s], w[s:]
                        sgn = self.inv_sign(fm[wx], fm[wy])
                        ax, py = am[wx], pm[wy]
                        if ax is not None and py is not None:
                            vv = self.apply_slash(ax, py)
                            gs = -g if sgn == 1 else g
                            for a in range(16):
                                acc[a] += gs * vv[a]
                        px, ay = pm[wx], am[wy]
                        if px is not None and ay is not None:
                            vv = self.apply_slash(ay, px)
                            gs = g if sgn == 1 else -g
                            for a in range(16):
                                acc[a] += gs * vv[a]
                    bv = self.apply_bslash(kp, [x % p for x in acc])
                    pm[w] = [x * ik2 % p for x in bv]
                    am[w] = None
        # Cache loop-momentum-independent vertex matrices per word
        vff, vbf, vfb, vbb4, kay = {}, {}, {}, {}, {}
        for w in km:
            ay, py = am[w], pm[w]
            if ay is not None:
                vff[w] = g * self.slash(ay)
                kay[w] = self.dot10(km[w], ay)
            if py is not None:
                mbf = [[0] * 16 for _ in range(10)]
                mfb = [[0] * 10 for _ in range(16)]
                for m in range(10):
                    sr = self.sig_row[m]
                    cf = (-g) % p if m == 0 else g
                    for a in range(16):
                        b, s = sr[a]
                        pv = py[b] if s == 1 else -py[b]
                        mbf[m][a] = (g * pv) % p
                        mfb[a][m] = (cf * pv) % p
                vbf[w] = nmod_mat(mbf, p)
                vfb[w] = nmod_mat(mfb, p)
            lw = len(w)
            if lw >= 2:
                acc4 = None
                for k in range(1, lw):
                    w1, w2 = w[:k], w[k:]
                    a1, a2 = am[w1], am[w2]
                    if a1 is None or a2 is None:
                        continue
                    s12 = self.inv_sign(fm[w1], fm[w2])
                    gg = g2 if s12 == 1 else (-g2) % p
                    dyz = (-gg * self.dot10(a1, a2)) % p
                    a2l = [2 * gg * eta[c] * a2[c] % p for c in range(10)]
                    a1l = [gg * eta[c] * a1[c] % p for c in range(10)]
                    mt = nmod_mat([[(a1[r] * a2l[c] - a2[r] * a1l[c] + (dyz if r == c else 0)) % p
                                    for c in range(10)] for r in range(10)], p)
                    acc4 = mt if acc4 is None else acc4 + mt
                if acc4 is not None:
                    vbb4[w] = acc4
        return (km, am, pm, fm, vff, vbf, vfb, vbb4, kay)

    def amp10(self, order, bg, ext):
        p, g, g2 = self.p, self.g, self.g2
        km, am, pm, fm = bg[0], bg[1], bg[2], bg[3]
        n = len(order)
        require(n >= 3, "amp10 n >= 3")
        length = n - 1
        w = order[:length]
        last = order[length]
        if ext[last][0] == "b":
            acc = [0] * 10
            for s in range(1, length):
                wx, wy = w[:s], w[s:]
                sgn = self.inv_sign(fm[wx], fm[wy])
                ax, ay = am[wx], am[wy]
                if ax is not None and ay is not None:
                    kx, ky = km[wx], km[wy]
                    dxy = self.dot10(ax, ay)
                    cx = (2 * self.dot10(kx, ay) + self.dot10(ky, ay)) % p
                    cy = (2 * self.dot10(ky, ax) + self.dot10(kx, ax)) % p
                    gs = g if sgn == 1 else -g
                    for m in range(10):
                        acc[m] += gs * ((ky[m] - kx[m]) * dxy + cx * ax[m] - cy * ay[m])
                px, py = pm[wx], pm[wy]
                if px is not None and py is not None:
                    vv = self.psi_sig_psi(px, py)
                    gs = g if sgn == 1 else -g
                    for m in range(10):
                        acc[m] += gs * vv[m]
            for s1 in range(1, length - 1):
                wx = w[:s1]
                ax = am[wx]
                if ax is None:
                    continue
                for s2 in range(s1 + 1, length):
                    wy, wz = w[s1:s2], w[s2:]
                    ay, az = am[wy], am[wz]
                    if ay is None or az is None:
                        continue
                    sgn = self.inv_sign(fm[wx], fm[wy]) * self.inv_sign(fm[wx] + fm[wy], fm[wz])
                    dxz = self.dot10(ax, az)
                    dxy = self.dot10(ax, ay)
                    dyz = self.dot10(ay, az)
                    gs = g2 if sgn == 1 else -g2
                    for m in range(10):
                        acc[m] += gs * (2 * dxz * ay[m] - dxy * az[m] - dyz * ax[m])
            return self.dot10([x % p for x in acc], ext[last][1])
        acc = [0] * 16
        for s in range(1, length):
            wx, wy = w[:s], w[s:]
            sgn = self.inv_sign(fm[wx], fm[wy])
            ax, py = am[wx], pm[wy]
            if ax is not None and py is not None:
                vv = self.apply_slash(ax, py)
                gs = -g if sgn == 1 else g
                for a in range(16):
                    acc[a] += gs * vv[a]
            px, ay = pm[wx], am[wy]
            if px is not None and ay is not None:
                vv = self.apply_slash(ay, px)
                gs = g if sgn == 1 else -g
                for a in range(16):
                    acc[a] += gs * vv[a]
        fsw = tuple(sorted(i for i in w if ext[i][0] == "f"))
        sgn = -self.inv_sign(fsw, (last,))
        pl = ext[last][1]
        return (sgn * sum(acc[a] * pl[a] for a in range(16))) % p

    def line10(self, l_in, w, bg, xi, bos_only, dc=None):
        p, g, eta = self.p, self.g, self.eta
        km, am, pm, fm, vff, vbf, vfb, vbb4, kay = bg
        r = len(w)
        ps = [l_in]
        for j in range(1, r + 1):
            kw = km[w[:j]]
            ps.append([(l_in[m] + kw[m]) % p for m in range(10)])
        l_out = ps[r]
        lxi = self.dot10(l_out, xi)
        if lxi == 0:
            return None
        lxi_inv = pow(lxi, -1, p)
        pa_mat = nmod_mat([
            [((1 if m == c else 0) - (l_out[m] * eta[c] * xi[c] + xi[m] * eta[c] * l_out[c]) * lxi_inv) % p
             for c in range(10)] for m in range(10)
        ], p)
        pf_mat = self.bslash(l_out)

        def vbb3(kx, wy):
            ky, ay = km[wy], am[wy]
            cd = g * (2 * self.dot10(kx, ay) + kay[wy]) % p
            dk = [g * (ky[m] - kx[m]) % p for m in range(10)]
            ayl = [eta[c] * ay[c] for c in range(10)]
            k2l = [g * eta[c] * (2 * ky[c] + kx[c]) % p for c in range(10)]
            return nmod_mat([[(dk[m] * ayl[c] - ay[m] * k2l[c] + (cd if m == c else 0)) % p
                              for c in range(10)] for m in range(10)], p)

        if bos_only:
            sa = [self.i10]
            sf = [self.i16]
            mask = 0
            for j in range(1, r + 1):
                mask |= 1 << w[j - 1]
                acc_a = nmod_mat(10, 10, p)
                acc_f = nmod_mat(16, 16, p)
                for i in range(j):
                    wy = w[i:j]
                    vb = vbb3(ps[i], wy)
                    m4 = vbb4.get(wy)
                    if m4 is not None:
                        vb = vb + m4
                    acc_a = acc_a + (vb if i == 0 else vb * sa[i])
                    vf = vff[wy]
                    acc_f = acc_f + (vf if i == 0 else vf * sf[i])
                if j < r:
                    ip2 = dc[mask] if dc is not None else pow(self.dot10(ps[j], ps[j]), -1, p)
                    sa.append(ip2 * acc_a)
                    sf.append(ip2 * (self.bslash(ps[j]) * acc_f))
                else:
                    return pa_mat * acc_a, pf_mat * acc_f
            raise RuntimeError("unreachable")

        sa = [self.sa0]
        sf = [self.sf0]
        fpref = [()] + [fm[w[:j]] for j in range(1, r + 1)]
        mask = 0
        for j in range(1, r + 1):
            mask |= 1 << w[j - 1]
            acc_a = nmod_mat(10, 26, p)
            acc_f = nmod_mat(16, 26, p)
            for i in range(j):
                wy = w[i:j]
                sgn = self.inv_sign(fpref[i], fm[wy])
                sm = 1 if sgn == 1 else p - 1
                if am[wy] is not None:
                    vb = vbb3(ps[i], wy)
                    m4 = vbb4.get(wy)
                    if m4 is not None:
                        vb = vb + m4
                    if sm != 1:
                        vb = sm * vb
                    acc_a = acc_a + vb * sa[i]
                    vf = vff[wy] if sm == 1 else sm * vff[wy]
                    acc_f = acc_f + vf * sf[i]
                if pm[wy] is not None:
                    mb = vbf[wy] if sm == 1 else sm * vbf[wy]
                    mf = vfb[wy] if sm == 1 else sm * vfb[wy]
                    acc_a = acc_a + mb * sf[i]
                    acc_f = acc_f + mf * sa[i]
            if j < r:
                ip2 = dc[mask] if dc is not None else pow(self.dot10(ps[j], ps[j]), -1, p)
                sa.append(ip2 * acc_a)
                sf.append(ip2 * (self.bslash(ps[j]) * acc_f))
            else:
                oa = pa_mat * acc_a
                of = pf_mat * acc_f
                rows = [[int(oa[a, b]) for b in range(26)] for a in range(10)]
                rows += [[int(of[a, b]) for b in range(26)] for a in range(16)]
                return nmod_mat(rows, p)
        raise RuntimeError("unreachable")


def check_10d_clifford_and_ward(sig_up, sbar_up, eng):
    """[1g] Exhaustive 10D Clifford/Fierz over ZZ, b_K Cl_8, Str, 6D (1,0) Z_2, and Ward id."""
    eta = eng.eta
    sz = [fmpz_mat(sig_up[m]) for m in range(10)]
    sbz = [fmpz_mat(sbar_up[m]) for m in range(10)]
    i16z = fmpz_mat([[1 if i == j else 0 for j in range(16)] for i in range(16)])
    z16z = fmpz_mat(16, 16)
    for m in range(10):
        require(bool(sz[m] == sz[m].transpose() and sbz[m] == sbz[m].transpose()), "10D sigma sym")
        for n in range(10):
            exp = (2 * eta[m]) * i16z if m == n else z16z
            require(bool(sz[m] * sbz[n] + sz[n] * sbz[m] == exp), "10D Clifford ZZ")
    n_fierz = 0
    for a in range(16):
        for b in range(a, 16):
            for c in range(b, 16):
                for d in range(16):
                    tot = 0
                    for m in range(10):
                        sm = sig_up[m]
                        tot += eta[m] * (sm[a][b] * sm[c][d] + sm[b][c] * sm[a][d] + sm[c][a] * sm[b][d])
                    require(tot == 0, "10D Fierz ZZ")
                    n_fierz += 1
    require(n_fierz == 13056, "10D Fierz count")

    p, inv2, ii = eng.p, eng.inv2, eng.ii
    qv = [1, 0, 0, 0, 1, 0, 0, 0, 0, 0]
    xiv = [(-inv2) % p, 0, 0, 0, inv2, 0, 0, 0, 0, 0]
    require(eng.dot10(qv, qv) == 0 and eng.dot10(xiv, xiv) == 0 and eng.dot10(qv, xiv) == p - 1,
            "q, xi null frame")
    e_idxs = (1, 2, 3, 5, 6, 7, 8, 9)
    es = [[1 if m == idx else 0 for m in range(10)] for idx in e_idxs]
    sxi = eng.slash(xiv)
    proj_v = (p - 1) * sxi
    proj_e = eng.i16 - proj_v
    require(bool(proj_v * proj_v == proj_v and sxi * proj_e == nmod_mat(16, 16, p)), "proj_v/e")

    def orth_basis(proj, target_norm):
        vecs = []
        for i in range(16):
            col = [int(proj[r, i]) for r in range(16)]
            for prev in vecs:
                dp = sum(col[r] * prev[r] for r in range(16)) % p
                cf = dp * pow(target_norm, -1, p) % p
                col = [(col[r] - cf * prev[r]) % p for r in range(16)]
            nn = sum(col[r] * col[r] for r in range(16)) % p
            if nn != 0:
                sc = mod_sqrt(target_norm * pow(nn, -1, p) % p, p)
                require(sc is not None, "orth_basis sqrt")
                vecs.append([x * sc % p for x in col])
        require(len(vecs) == 8, "orth_basis dim != 8")
        return vecs

    vs = orth_basis(proj_v, inv2)
    eps_list = orth_basis(proj_e, 1)
    vmat = nmod_mat([[vs[a][r] for a in range(8)] for r in range(16)], p)
    i8 = nmod_mat([[1 if i == j else 0 for j in range(8)] for i in range(8)], p)
    require(bool(vmat * vmat.transpose() == ((-inv2) % p) * sxi), "V V^T != -1/2 slash(xi)")
    require(bool(vmat.transpose() * vmat == inv2 * i8), "V^T V != 1/2 I_8")

    def make_b(p0, rt):
        tt = rt * rt % p
        itt = pow(tt, -1, p)
        irt = pow(rt, -1, p)
        delta = eng.dot10(p0, p0) * inv2 % p * itt % p
        pa = [(tt * qv[m] + p0[m] + delta * xiv[m]) % p for m in range(10)]
        require(eng.dot10(pa, pa) == 0, "pa^2 != 0")
        eps_i = [[(es[i][m] + eng.dot10(p0, es[i]) * itt * xiv[m]) % p for m in range(10)]
                 for i in range(8)]
        for m in range(10):
            for n in range(10):
                lhs = sum(eps_i[i][m] * eps_i[i][n] for i in range(8)) % p
                rhs = ((-eta[m] if m == n else 0) - (pa[m] * xiv[n] + xiv[m] * pa[n]) * itt) % p
                require(lhs == rhs, "eps_I completeness")
        bpa = eng.bslash(pa)
        u_mat = irt * (bpa * vmat)
        require(bool(u_mat * u_mat.transpose() == bpa), "U U^T != bslash(pa)")
        bs = []
        for k in range(8):
            epm = nmod_mat([[x] for x in eps_list[k]], p)
            require(bool(epm.transpose() * sxi * u_mat == nmod_mat(1, 8, p)), "xi.delta A != 0")
            mat = [[0] * 16 for _ in range(16)]
            for i in range(8):
                row = epm.transpose() * eng.slash(eps_i[i]) * u_mat
                dpsi = bpa * eng.slash(eps_i[i]) * epm
                cv = 2 * (vmat.transpose() * eng.slash(es[i]) * epm)
                require(bool(dpsi == rt * (u_mat * cv)), "delta psi != rt U C")
                for a in range(8):
                    mat[i][8 + a] = (-irt * int(row[0, a])) % p
                    mat[8 + a][i] = int(cv[a, 0]) % p
            bs.append(nmod_mat(mat, p))
        return bs

    b1 = make_b([0, 3, -5, 7, 0, 0, 0, 0, 0, 0], 13)
    b2 = make_b([0, 11, 2, -9, 0, 0, 0, 0, 0, 0], 29)
    require(all(bool(b1[k] == b2[k]) for k in range(8)), "b_K not (p0, t)-independent")
    for j in range(8):
        for k in range(8):
            exp = ((p - 4) * eng.i16) if j == k else nmod_mat(16, 16, p)
            require(bool(b1[j] * b1[k] + b1[k] * b1[j] == exp), "{b_J, b_K} != -4 delta")

    sc_b = mod_sqrt(pow(p - 2, -1, p), p)
    require(sc_b is not None, "sc_b sqrt")
    bn = [sc_b * b for b in b1]
    gen = DetLCG(777)
    y_mat = nmod_mat([[gen.mod_nz(p) if (i < 8) == (j < 8) else 0 for j in range(16)]
                      for i in range(16)], p)

    def str16(mat):
        return (sum(int(mat[i, i]) for i in range(8))
                - sum(int(mat[i, i]) for i in range(8, 16))) % p

    for m in range(1, 9):
        wm = y_mat
        par = 0
        for k in range(m):
            wm = bn[k] * wm - wm * bn[k] if par == 0 else bn[k] * wm + wm * bn[k]
            par ^= 1
        pb = eng.i16
        for k in range(m - 1, -1, -1):
            pb = pb * bn[k]
        sg = 1 if (m * (m - 1) // 2) % 2 == 0 else p - 1
        require(str16(y_mat) == sg * pow(1 << m, -1, p) % p * str16(pb * wm) % p,
                f"Str identity m={m}")

    # 6D (1,0) Z_2 truncation via Gamma_{6789}
    z_e = eng.sbar_m[6] * eng.sig_m[7] * eng.sbar_m[8] * eng.sig_m[9]
    z_v = eng.sig_m[6] * eng.sbar_m[7] * eng.sig_m[8] * eng.sbar_m[9]
    require(bool(z_e * z_e == eng.i16 and z_v * z_v == eng.i16), "Gamma_6789^2 != I")
    require(bool(z_e * proj_e == proj_e * z_e and z_v * proj_v == proj_v * z_v), "Gamma_6789 comm")
    require(int(((eng.i16 + z_e) * proj_e).rank()) == 4, "6D (1,0) rk(e) != 4")
    require(int(((eng.i16 + z_v) * proj_v).rank()) == 4, "6D (1,0) rk(v) != 4")
    for m in (0, 1, 2, 3, 4, 5):
        require(bool(z_v * eng.sig_m[m] == eng.sig_m[m] * z_e), "6D sigma_m Z_2")

    # Exact [b_K, A_L(k)] = t^{-1/2} A_L(Q_K . k) for all K = 0..7 (incl. A_{y^1} component)
    p0 = [0, 0, 0, 5, 0, 0, 0, 0, 0, 0]
    kv = [0, 1, ii, 0, 0, 0, 0, 0, 0, 0]
    p1 = [(p0[m] + kv[m]) % p for m in range(10)]
    ek = [0, 0, 0, 2, 5, 3, 0, 0, 0, 0]
    rt = 17
    tt = rt * rt % p
    itt = pow(tt, -1, p)
    irt = pow(rt, -1, p)
    delta = eng.dot10(p0, p0) * inv2 % p * itt % p
    pa = [(tt * qv[m] + p0[m] + delta * xiv[m]) % p for m in range(10)]
    pb_ = [(tt * qv[m] + p1[m] + delta * xiv[m]) % p for m in range(10)]
    ea = [[(es[i][m] + eng.dot10(p0, es[i]) * itt * xiv[m]) % p for m in range(10)] for i in range(8)]
    eb = [[(es[i][m] + eng.dot10(p1, es[i]) * itt * xiv[m]) % p for m in range(10)] for i in range(8)]
    ua = irt * (eng.bslash(pa) * vmat)
    ub = irt * (eng.bslash(pb_) * vmat)
    ub_dual = ((-irt) % p) * (vmat.transpose() * sxi)
    require(bool(ub_dual * ub == i8), "U_B dual")
    ein = [[0] * 16 for _ in range(26)]
    eout = [[0] * 26 for _ in range(16)]
    for i in range(8):
        for m in range(10):
            ein[m][i] = ea[i][m]
            eout[i][m] = (-eta[m] * eb[i][m]) % p
    for a in range(8):
        for r in range(16):
            ein[10 + r][8 + a] = int(ua[r, a])
            eout[8 + a][10 + r] = int(ub_dual[a, r])
    ein_m, eout_m = nmod_mat(ein, p), nmod_mat(eout, p)

    def corner_16(ext_k):
        bg = eng.precompute_bg([kv], [ext_k], 1)
        m26 = eng.line10(pa, (0,), bg, xiv, False)
        require(m26 is not None, "corner_16 l.xi=0")
        return eout_m * m26 * ein_m

    mb = corner_16(("b", ek))
    for k in range(8):
        epm = nmod_mat([[x] for x in eps_list[k]], p)
        dpsi_k = eng.bslash(kv) * eng.slash(ek) * epm
        mf = corner_16(("f", [int(dpsi_k[r, 0]) for r in range(16)]))
        mf_l = nmod_mat([[(int(mf[i, j]) if j < 8 else (-int(mf[i, j])) % p)
                          for j in range(16)] for i in range(16)], p)
        require(bool(b1[k] * mb - mb * b1[k] == irt * mf_l), f"Ward id K={k}")

    # 4-pt 2f2g GI/cyc/BCJ and 4f cyc/BCJ
    q, qt = (3, 7), (11, 5)
    l4, t4, ks4, sm4 = fp_make_kin(4, p, 4040, q, qt)
    ks10 = [eng.to_mink4(k) + [0] * 6 for k in ks4]
    ps = [eng.apply_bslash(ks10[i], [gen.mod_nz(p) for _ in range(16)]) for i in range(4)]
    e2 = [x * eng.r2 % p for x in eng.to_mink4(fp_pol_hat(l4[2], t4[2], 1, q, qt, p))] + [0] * 6
    e3 = [x * eng.r2 % p for x in eng.to_mink4(fp_pol_hat(l4[3], t4[3], -1, q, qt, p))] + [0] * 6
    ext_2f = [("f", ps[0]), ("f", ps[1]), ("b", e2), ("b", e3)]
    ext_gi = [("f", ps[0]), ("f", ps[1]), ("b", ks10[2]), ("b", e3)]
    bg2 = eng.precompute_bg(ks10, ext_2f, 2)
    bgg = eng.precompute_bg(ks10, ext_gi, 2)
    require(eng.amp10((0, 1, 2, 3), bgg, ext_gi) == 0, "2f2g GI")
    for ext_t, bg_t, tag in ((ext_2f, bg2, "2f2g"),
                             ([("f", ps[i]) for i in range(4)],
                              eng.precompute_bg(ks10, [("f", ps[i]) for i in range(4)], 2), "4f")):
        v1 = eng.amp10((0, 1, 2, 3), bg_t, ext_t)
        v2 = eng.amp10((1, 2, 3, 0), bg_t, ext_t)
        v3 = eng.amp10((0, 1, 3, 2), bg_t, ext_t)
        require(v1 != 0 and v1 == v2 and (sm4[1][2] * v1 - sm4[0][2] * v3) % p == 0, f"{tag} cyc/BCJ")
    print(f"[1g] 10D Clifford & exhaustive Fierz ({n_fierz} tuples, ZZ), b_K Cl_8, Str (m=1..8), "
          "6D (1,0) Z_2, Ward (K=0..7), 2f2g/4f BCJ PASS")


def _fp_prep_corners(n, ks, smat, p):
    k_set, k_m, k2_m = {}, {}, {}
    for r in range(1, n):
        for sub in itertools.combinations(range(n), r):
            v0 = v1 = v2 = v3 = mk = 0
            for i in sub:
                ki = ks[i]
                v0 += ki[0]
                v1 += ki[1]
                v2 += ki[2]
                v3 += ki[3]
                mk |= 1 << i
            vv = (v0 % p, v1 % p, v2 % p, v3 % p)
            k_set[sub] = vv
            k_m[mk] = vv
            k2_m[mk] = (vv[0] * vv[3] - vv[1] * vv[2]) % p
    sub_masks, klt_cache = {}, {}
    for r in range(2, n - 1):
        sgn = 1 if (r + 1) % 2 == 0 else p - 1
        for corner in itertools.combinations(range(n), r):
            ms = []
            for sz in range(1, r):
                for sub in itertools.combinations(corner, sz):
                    mk = 0
                    for i in sub:
                        mk |= 1 << i
                    ms.append(mk)
            sub_masks[corner] = ms
            c0 = corner[0]
            perms = list(itertools.permutations(corner[1:]))
            np_ = len(perms)
            s_mat = [[sgn * fp_klt_kernel(perms[ia], perms[ib], c0, smat, p) % p
                      for ib in range(np_)] for ia in range(np_)]
            klt_cache[corner] = ([a[::-1] + (c0,) for a in perms],
                                 [(c0,) + b for b in perms], s_mat, np_)
    return k_set, k_m, k2_m, sub_masks, klt_cache


def check_10d_5dkk_opp(eng):
    """[3a] 10D SYM x 2s OPP over F_{10^9+9}: n=4 pure 5D-KK (11) + n=5 6D-KK (11)."""
    p, inv2, ii = eng.p, eng.inv2, eng.ii
    q, qt = (3, 7), (11, 5)
    xi = [1, 0, 0, 1, 0, 0, 0, 0, 0, 0]
    yvec = lambda idx: [1 if m == idx else 0 for m in range(10)]
    gen = DetLCG(50505)

    def run_batch(n, ks4, ks10, smat, l_specs, hr_list, er_list, pairs, pure_5d):
        k_set, k_m, k2_m, sub_masks, klt_cache = _fp_prep_corners(n, ks4, smat, p)
        bgl = [eng.precompute_bg(ks10, ext, n - 2) for ext, _, _ in l_specs]
        bgr = [fp_precompute_bg(ks4, er, n - 2, p, inv2) for er in er_list]
        roots4 = (1, ii, p - 1, p - ii)
        inv4 = pow(4, -1, p)

        def cut_fn(l0, mu2, cyc, mu_val):
            m = len(cyc)
            ls, dcs = [], []
            cur = l0
            for corner in cyc:
                if len(corner) == 1:
                    dc = None
                else:
                    dc = {}
                    for mk in sub_masks[corner]:
                        kv = k_m[mk]
                        d = (cur[0] * kv[3] + cur[3] * kv[0] - cur[1] * kv[2] - cur[2] * kv[1] + k2_m[mk]) % p
                        if d == 0:
                            return None
                        dc[mk] = pow(d, -1, p)
                ls.append(cur)
                dcs.append(dc)
                kc = k_set[corner]
                cur = ((cur[0] + kc[0]) % p, (cur[1] + kc[1]) % p,
                       (cur[2] + kc[2]) % p, (cur[3] + kc[3]) % p)
            shapes = [1 if len(c) == 1 else klt_cache[c][3] for c in cyc]
            tuples = list(itertools.product(*(range(sh) for sh in shapes)))
            nt = len(tuples)
            ls_m = [eng.to_mink4(lc) for lc in ls]
            str_l = []
            for il, (_, bo, nr) in enumerate(l_specs):
                bg = bgl[il]
                ksgn = 1
                if not bo:
                    fm = bg[3]
                    seen = ()
                    for corner in cyc:
                        fc = fm[corner]
                        ksgn *= eng.inv_sign(seen, fc)
                        seen = seen + fc
                if pure_5d:
                    y_pts = ((mu_val, 0), ((p - mu_val) % p, 0))
                    inv_y = inv2
                elif nr == 1:
                    y_pts = (((1 + mu2) * inv2 % p, (1 - mu2) * ii % p * inv2 % p),)
                    inv_y = 1
                else:
                    y_pts = tuple(((u + mu2 * pow(u, -1, p)) * inv2 % p,
                                   (u - mu2 * pow(u, -1, p)) * ii % p * inv2 % p) for u in roots4)
                    inv_y = inv4
                acc_t = [0] * nt
                for y1, y2 in y_pts:
                    cmats = []
                    for ic, corner in enumerate(cyc):
                        l10 = ls_m[ic] + [y1, y2, 0, 0, 0, 0]
                        wl = (corner,) if len(corner) == 1 else klt_cache[corner][0]
                        ml = []
                        for w in wl:
                            res = eng.line10(l10, w, bg, xi, bo, dcs[ic])
                            if res is None:
                                return None
                            ml.append(res)
                        cmats.append(ml)
                    for it, idxs in enumerate(tuples):
                        if bo:
                            aa = af = None
                            for ic, ia in enumerate(idxs):
                                ma, mf = cmats[ic][ia]
                                if aa is None:
                                    aa, af = ma, mf
                                else:
                                    aa = ma * aa
                                    af = mf * af
                            acc_t[it] += mat_trace_mod(aa, p) - mat_trace_mod(af, p)
                        else:
                            am_ = None
                            for ic, ia in enumerate(idxs):
                                mm_ = cmats[ic][ia]
                                am_ = mm_ if am_ is None else mm_ * am_
                            acc_t[it] += (sum(int(am_[i, i]) for i in range(10))
                                          - sum(int(am_[i, i]) for i in range(10, 26)))
                fac = (2 * ksgn * inv_y) % p
                str_l.append([v % p * fac % p for v in acc_t])
            tr_r = []
            for ir in range(len(hr_list)):
                bg = bgr[ir]
                ws_c = []
                for ic, corner in enumerate(cyc):
                    if len(corner) == 1:
                        ws_c.append([fp_line_s(ls[ic], corner, bg, None, p)])
                    else:
                        _, wr, s_mat, np_ = klt_cache[corner]
                        ar = [fp_line_s(ls[ic], w, bg, dcs[ic], p) for w in wr]
                        ws_c.append([sum(s_mat[ia][ib] * ar[ib] for ib in range(np_)) % p
                                     for ia in range(np_)])
                vals = []
                for idxs in tuples:
                    pr = 1
                    for ic, ia in enumerate(idxs):
                        pr = pr * ws_c[ic][ia] % p
                    vals.append(pr)
                tr_r.append(vals)
            return [sum(str_l[il][it] * tr_r[ir][it] for it in range(nt)) % p for il, ir in pairs]

        amps, nz4 = fp_opp_driver(n, k_set, len(pairs), cut_fn, p, inv2,
                                  check_extra=1, require_qr=pure_5d)
        require(nz4 == 0, f"10D n={n} nz4={nz4}")
        for ich, (il, ir) in enumerate(pairs):
            ext = l_specs[il][0]
            bg = bgl[il]
            mf3 = fp_klt_raw(n, smat, lambda o: eng.amp10(o, bg, ext),
                             lambda o: fp_amp_f3_scaled(ks4, er_list[ir], o, p, inv2), p)
            nm = sum(1 for x in hr_list[ir] if x == -1)
            m_val = nm - 2
            exp = (-mf3 * pow(abs(m_val), -1, p)) % p
            require(mf3 != 0 and amps[ich] == exp, f"10D n={n} il={il} ir={ir} mismatch")

    # n = 4 pure 5D-KK (l_4 = +-mu, l_5 = 0, no SO(2) averaging), 11 cases
    l4, t4, ks4, sm4 = fp_make_kin(4, p, 4141, q, qt)
    ks10_4 = [eng.to_mink4(k) + [0] * 6 for k in ks4]
    ep4 = [[x * eng.r2 % p for x in eng.to_mink4(fp_pol_hat(l4[i], t4[i], 1, q, qt, p))] + [0] * 6
           for i in range(4)]
    em4 = [[x * eng.r2 % p for x in eng.to_mink4(fp_pol_hat(l4[i], t4[i], -1, q, qt, p))] + [0] * 6
           for i in range(4)]
    ps4 = [eng.apply_bslash(ks10_4[i], [gen.mod_nz(p) for _ in range(16)]) for i in range(4)]
    l_specs4 = [
        ([("b", yvec(4))] * 4, True, 0),
        ([("b", yvec(4)), ("b", yvec(4)), ("b", yvec(5)), ("b", yvec(5))], True, 0),
        ([("b", em4[0]), ("b", ep4[1]), ("b", yvec(4)), ("b", yvec(4))], True, 0),
        ([("f", ps4[0]), ("f", ps4[1]), ("b", em4[2]), ("b", ep4[3])], False, 0),
        ([("f", ps4[i]) for i in range(4)], False, 0),
    ]
    hr4 = [(-1, -1, -1, -1), (1, -1, -1, -1), (1, 1, 1, -1), (1, 1, 1, 1)]
    er4 = [[fp_pol_hat(l4[i], t4[i], h[i], q, qt, p) for i in range(4)] for h in hr4]
    pairs4 = [(0, 0), (0, 1), (0, 3), (1, 0), (1, 1), (1, 2), (2, 0),
              (3, 0), (3, 1), (4, 0), (4, 1)]
    run_batch(4, ks4, ks10_4, sm4, l_specs4, hr4, er4, pairs4, True)

    # n = 5 SO(2)-averaged 6D-KK (A_4 along (y^1, y^2), A_6 orth, and 2 chiral fermions), 11 cases
    l5, t5, ks5, sm5 = fp_make_kin(5, p, 5151, q, qt)
    ks10_5 = [eng.to_mink4(k) + [0] * 6 for k in ks5]
    ep5 = [[x * eng.r2 % p for x in eng.to_mink4(fp_pol_hat(l5[i], t5[i], 1, q, qt, p))] + [0] * 6
           for i in range(5)]
    em5 = [[x * eng.r2 % p for x in eng.to_mink4(fp_pol_hat(l5[i], t5[i], -1, q, qt, p))] + [0] * 6
           for i in range(5)]
    g5_psi = ii * (eng.sbar_m[0] * eng.sig_m[1] * eng.sbar_m[2] * eng.sig_m[3])
    require(bool(g5_psi * g5_psi == eng.i16), "g5_psi^2 != I")

    def chiral_psi(k10, sgn):
        raw = eng.apply_bslash(k10, [gen.mod_nz(p) for _ in range(16)])
        pv = nmod_mat([[x] for x in raw], p)
        pr = inv2 * (pv + (sgn % p) * (g5_psi * pv))
        out = [int(pr[a, 0]) for a in range(16)]
        require(all(x == 0 for x in eng.apply_slash(k10, out)) and any(out), "chiral_psi")
        return out

    fp0 = chiral_psi(ks10_5[0], 1)
    fm1 = chiral_psi(ks10_5[1], -1)
    l_specs5 = [
        ([("b", yvec(4)), ("b", yvec(4)), ("b", em5[2]), ("b", ep5[3]), ("b", ep5[4])], True, 4),
        ([("b", yvec(6)), ("b", yvec(6)), ("b", em5[2]), ("b", ep5[3]), ("b", ep5[4])], True, 1),
        ([("f", fp0), ("f", fm1), ("b", em5[2]), ("b", ep5[3]), ("b", ep5[4])], False, 4),
    ]
    hr5 = [(1, 1, 1, 1, 1), (1, 1, 1, 1, -1), (1, 1, -1, -1, -1),
           (1, -1, -1, -1, -1), (-1, -1, -1, -1, -1)]
    er5 = [[fp_pol_hat(l5[i], t5[i], h[i], q, qt, p) for i in range(5)] for h in hr5]
    pairs5 = [(0, ir) for ir in range(5)] + [(1, 2)] + [(2, ir) for ir in range(5)]
    run_batch(5, ks5, ks10_5, sm5, l_specs5, hr5, er5, pairs5, False)
    print(f"[3a] 10D SYM x 2s OPP (F_1000000009): n=4 pure 5D-KK ({len(pairs4)} cases) + "
          f"n=5 6D-KK ({len(pairs5)} cases), all M1/M_F3=-1/|m|, nz4=0 PASS")


def check_n7_fp():
    """[3b] Batched n=7 MHV (7) + NMHV (7) 1-loop OPP over F_{2^61 - 1}."""
    p = (1 << 61) - 1
    inv2 = (p + 1) // 2
    n = 7
    q, qt = (3, 7), (11, 5)
    l7, t7, ks7, sm7 = fp_make_kin(n, p, 70707, q, qt)
    k_set, k_m, k2_m, sub_masks, klt_cache = _fp_prep_corners(n, ks7, sm7, p)
    top_l, top_r = [], []
    for corner in itertools.combinations(range(n), 5):
        wl, wr, _, _ = klt_cache[corner]
        top_l.extend(wl)
        top_r.extend(wr)
    hl7 = [(-1, -1, 1, 1, 1, 1, 1), (-1, -1, -1, 1, 1, 1, 1)]
    hr7 = [tuple([1] * (7 - nm) + [-1] * nm) for nm in range(8)]
    el7 = [[fp_pol_hat(l7[i], t7[i], h[i], q, qt, p) for i in range(n)] for h in hl7]
    er7 = [[fp_pol_hat(l7[i], t7[i], h[i], q, qt, p) for i in range(n)] for h in hr7]
    shared = {}
    bgl = [fp_precompute_bg(ks7, el7[i], 5, p, inv2, top_l, shared, hl7[i]) for i in range(2)]
    bgr = [fp_precompute_bg(ks7, er7[i], 5, p, inv2, top_r, shared, hr7[i]) for i in range(8)]
    shared.clear()

    def line_g6(l4, w, bg, dc):
        km, jm, v4s = bg
        r = len(w)
        if r == 1:
            ky0, ky1, ky2, ky3 = km[w]
            jy0, jy1, jy2, jy3 = jm[w]
            cx = (l4[0] * jy3 + l4[3] * jy0 - l4[1] * jy2 - l4[2] * jy1) % p
            dj0, dj1, dj2, dj3 = jy3, -jy2, -jy1, jy0
            dk0, dk1, dk2, dk3 = ky3, -ky2, -ky1, ky0
            return nmod_mat([
                [(dj0 * ky0 - dk0 * jy0 + cx) % p, (dj1 * ky0 - dk1 * jy0) % p,
                 (dj2 * ky0 - dk2 * jy0) % p, (dj3 * ky0 - dk3 * jy0) % p],
                [(dj0 * ky1 - dk0 * jy1) % p, (dj1 * ky1 - dk1 * jy1 + cx) % p,
                 (dj2 * ky1 - dk2 * jy1) % p, (dj3 * ky1 - dk3 * jy1) % p],
                [(dj0 * ky2 - dk0 * jy2) % p, (dj1 * ky2 - dk1 * jy2) % p,
                 (dj2 * ky2 - dk2 * jy2 + cx) % p, (dj3 * ky2 - dk3 * jy2) % p],
                [(dj0 * ky3 - dk0 * jy3) % p, (dj1 * ky3 - dk1 * jy3) % p,
                 (dj2 * ky3 - dk2 * jy3) % p, (dj3 * ky3 - dk3 * jy3 + cx) % p],
            ], p)
        p4 = [l4]
        for t in range(1, r + 1):
            pr = p4[t - 1]
            kw = km[(w[t - 1],)]
            p4.append(((pr[0] + kw[0]) % p, (pr[1] + kw[1]) % p,
                       (pr[2] + kw[2]) % p, (pr[3] + kw[3]) % p))
        lo0, lo1, lo2, lo3 = p4[r]
        jt = [None] * (r + 1)
        jt[0] = ((1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (0, 0, 1, 0, 0), (0, 0, 0, 1, 0))
        mask = 0
        for t in range(1, r + 1):
            mask |= 1 << w[t - 1]
            acc = [[0, 0, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0]]
            for a in range(t):
                wy = w[a:t]
                ky0, ky1, ky2, ky3 = km[wy]
                jy0, jy1, jy2, jy3 = jm[wy]
                pa0, pa1, pa2, pa3 = p4[a]
                dk0, dk1, dk2, dk3 = ky0 - pa0, ky1 - pa1, ky2 - pa2, ky3 - pa3
                sc = (pa0 * jy3 + pa3 * jy0 - pa1 * jy2 - pa2 * jy1 - v4s[wy]) % p
                v4p = [(jm[w[a:b]], jm[w[b:t]]) for b in range(a + 1, t)]
                ja = jt[a]
                for ir in range(4):
                    jx0, jx1, jx2, jx3, jx4 = ja[ir]
                    ac = acc[ir]
                    dxy = (jx0 * jy3 + jx3 * jy0 - jx1 * jy2 - jx2 * jy1) % p * inv2 % p
                    cy = (ky0 * jx3 + ky3 * jx0 - ky1 * jx2 - ky2 * jx1) % p
                    ac[0] += dk0 * dxy + sc * jx0 - cy * jy0
                    ac[1] += dk1 * dxy + sc * jx1 - cy * jy1
                    ac[2] += dk2 * dxy + sc * jx2 - cy * jy2
                    ac[3] += dk3 * dxy + sc * jx3 - cy * jy3
                    ac[4] += sc * jx4 - dxy
                    for jy4, jz4 in v4p:
                        dxz = (jx0 * jz4[3] + jx3 * jz4[0] - jx1 * jz4[2] - jx2 * jz4[1]) % p
                        dxy4 = (jx0 * jy4[3] + jx3 * jy4[0] - jx1 * jy4[2] - jx2 * jy4[1]) % p * inv2 % p
                        ac[0] += dxz * jy4[0] - dxy4 * jz4[0]
                        ac[1] += dxz * jy4[1] - dxy4 * jz4[1]
                        ac[2] += dxz * jy4[2] - dxy4 * jz4[2]
                        ac[3] += dxz * jy4[3] - dxy4 * jz4[3]
            if t < r:
                idn = dc[mask]
                jt[t] = tuple((ac[0] % p * idn % p, ac[1] % p * idn % p, ac[2] % p * idn % p,
                               ac[3] % p * idn % p, ac[4] % p * idn % p) for ac in acc)
            else:
                a0, a1, a2, a3 = acc
                return nmod_mat([
                    [(a0[0] - a0[4] * lo0) % p, (a1[0] - a1[4] * lo0) % p,
                     (a2[0] - a2[4] * lo0) % p, (a3[0] - a3[4] * lo0) % p],
                    [(a0[1] - a0[4] * lo1) % p, (a1[1] - a1[4] * lo1) % p,
                     (a2[1] - a2[4] * lo1) % p, (a3[1] - a3[4] * lo1) % p],
                    [(a0[2] - a0[4] * lo2) % p, (a1[2] - a1[4] * lo2) % p,
                     (a2[2] - a2[4] * lo2) % p, (a3[2] - a3[4] * lo2) % p],
                    [(a0[3] - a0[4] * lo3) % p, (a1[3] - a1[4] * lo3) % p,
                     (a2[3] - a2[4] * lo3) % p, (a3[3] - a3[4] * lo3) % p],
                ], p)
        raise RuntimeError("unreachable")

    def sj_mat(j, pv, mu2):
        j0, j1, j2, j3 = j
        p0, p1, p2, p3 = pv
        return nmod_mat([
            [(j0 * p3 - j1 * p2) % p, (-j0 * p1 + j1 * p0) % p, mu2 * j0 % p, mu2 * j1 % p],
            [(j2 * p3 - j3 * p2) % p, (-j2 * p1 + j3 * p0) % p, mu2 * j2 % p, mu2 * j3 % p],
            [j3, (-j1) % p, (j3 * p0 - j1 * p2) % p, (j3 * p1 - j1 * p3) % p],
            [(-j2) % p, j0, (-j2 * p0 + j0 * p2) % p, (-j2 * p1 + j0 * p3) % p],
        ], p)

    def line_f(l4, mu2, w, bg, dc):
        km, jm, _ = bg
        r = len(w)
        if r == 1:
            return sj_mat(jm[w], l4, mu2)
        p4 = [l4]
        for t in range(1, r):
            pr = p4[t - 1]
            kw = km[(w[t - 1],)]
            p4.append(((pr[0] + kw[0]) % p, (pr[1] + kw[1]) % p,
                       (pr[2] + kw[2]) % p, (pr[3] + kw[3]) % p))
        psi = [None] * (r + 1)
        mask = 0
        for t in range(1, r + 1):
            mask |= 1 << w[t - 1]
            acc = sj_mat(jm[w[:t]], l4, mu2)
            for a in range(1, t):
                acc = acc + sj_mat(jm[w[a:t]], p4[a], mu2) * psi[a]
            if t < r:
                psi[t] = dc[mask] * acc
            else:
                return acc
        raise RuntimeError("unreachable")

    pairs = [(0, nm) for nm in range(8) if nm != 2] + [(1, nm) for nm in range(8) if nm != 3]

    def cut_fn(l0, mu2, cyc, _mu):
        m = len(cyc)
        ls, dcs = [], []
        cur = l0
        for corner in cyc:
            if len(corner) == 1:
                dc = None
            else:
                dc = {}
                c0, c1, c2, c3 = cur
                for mk in sub_masks[corner]:
                    kv = k_m[mk]
                    d = (c0 * kv[3] + c3 * kv[0] - c1 * kv[2] - c2 * kv[1] + k2_m[mk]) % p
                    if d == 0:
                        return None
                    dc[mk] = pow(d, -1, p)
            ls.append(cur)
            dcs.append(dc)
            kc = k_set[corner]
            cur = ((cur[0] + kc[0]) % p, (cur[1] + kc[1]) % p,
                   (cur[2] + kc[2]) % p, (cur[3] + kc[3]) % p)
        l_data = [None] * m
        r_data = [None] * m
        shapes = []
        nt = 1
        for ic, corner in enumerate(cyc):
            lc, dc = ls[ic], dcs[ic]
            if len(corner) == 1:
                shapes.append(1)
                c0 = corner[0]
                ld0 = ([fp_line_s(lc, corner, bgl[0], None, p)],
                       [line_g6(lc, corner, bgl[0], None)],
                       [line_f(lc, mu2, corner, bgl[0], None)])
                if c0 == 2:
                    ld1 = ([fp_line_s(lc, corner, bgl[1], None, p)],
                           [line_g6(lc, corner, bgl[1], None)],
                           [line_f(lc, mu2, corner, bgl[1], None)])
                    l_data[ic] = [ld0, ld1]
                else:
                    l_data[ic] = [ld0, ld0]
                vp = [fp_line_s(lc, corner, bgr[0], None, p)]
                vm = [fp_line_s(lc, corner, bgr[7], None, p)]
                r_data[ic] = [vp if c0 < 7 - nm else vm for nm in range(8)]
            else:
                wl, wr, s_mat, np_ = klt_cache[corner]
                shapes.append(np_)
                nt *= np_
                ld0 = ([fp_line_s(lc, w, bgl[0], dc, p) for w in wl],
                       [line_g6(lc, w, bgl[0], dc) for w in wl],
                       [line_f(lc, mu2, w, bgl[0], dc) for w in wl])
                if 2 in corner:
                    ld1 = ([fp_line_s(lc, w, bgl[1], dc, p) for w in wl],
                           [line_g6(lc, w, bgl[1], dc) for w in wl],
                           [line_f(lc, mu2, w, bgl[1], dc) for w in wl])
                    l_data[ic] = [ld0, ld1]
                else:
                    l_data[ic] = [ld0, ld0]
                rc_map = {}
                rd = []
                for nm in range(8):
                    tag = tuple(hr7[nm][x] for x in corner)
                    hit = rc_map.get(tag)
                    if hit is None:
                        bg = bgr[nm]
                        ar = [fp_line_s(lc, w, bg, dc, p) for w in wr]
                        hit = [sum(s_mat[ia][ib] * ar[ib] for ib in range(np_)) % p
                               for ia in range(np_)]
                        rc_map[tag] = hit
                    rd.append(hit)
                r_data[ic] = rd
        if nt <= 6:
            tuples = list(itertools.product(*(range(sh) for sh in shapes)))
            str_l = []
            for il in (0, 1):
                vals = []
                for idxs in tuples:
                    as_ = 1
                    ag = af = None
                    for ic, ia in enumerate(idxs):
                        ls_, lg_, lf_ = l_data[ic][il]
                        as_ = as_ * ls_[ia] % p
                        ag = lg_[ia] if ag is None else lg_[ia] * ag
                        af = lf_[ia] if af is None else lf_[ia] * af
                    tg = int(ag[0, 0]) + int(ag[1, 1]) + int(ag[2, 2]) + int(ag[3, 3])
                    tf = int(af[0, 0]) + int(af[1, 1]) + int(af[2, 2]) + int(af[3, 3])
                    vals.append((tg + 4 * as_ - 4 * tf) % p)
                str_l.append(vals)
            tr_r = []
            for ir in range(8):
                vals = []
                for idxs in tuples:
                    pr = 1
                    for ic, ia in enumerate(idxs):
                        pr = pr * r_data[ic][ir][ia] % p
                    vals.append(pr)
                tr_r.append(vals)
            return [sum(str_l[il][it] * tr_r[ir][it] for it in range(nt)) % p for il, ir in pairs]
        out = []
        for il, ir in pairs:
            as_ = 1
            ag = af = None
            for ic in range(m):
                ls_, lg_, lf_ = l_data[ic][il]
                ws = r_data[ic][ir]
                nw = len(ws)
                if nw == 1:
                    w0 = ws[0]
                    ms, mg, mf = w0 * ls_[0] % p, w0 * lg_[0], w0 * lf_[0]
                else:
                    ms = ws[0] * ls_[0]
                    mg = ws[0] * lg_[0]
                    mf = ws[0] * lf_[0]
                    for ia in range(1, nw):
                        wa = ws[ia]
                        if wa:
                            ms += wa * ls_[ia]
                            mg = mg + wa * lg_[ia]
                            mf = mf + wa * lf_[ia]
                    ms %= p
                as_ = as_ * ms % p
                ag = mg if ag is None else mg * ag
                af = mf if af is None else mf * af
            tg = int(ag[0, 0]) + int(ag[1, 1]) + int(ag[2, 2]) + int(ag[3, 3])
            tf = int(af[0, 0]) + int(af[1, 1]) + int(af[2, 2]) + int(af[3, 3])
            out.append((tg + 4 * as_ - 4 * tf) % p)
        return out

    amps, nz4 = fp_opp_driver(n, k_set, len(pairs), cut_fn, p, inv2, check_extra=1)
    require(nz4 == 0, f"n=7 nz4={nz4}")
    for ich, (il, nm) in enumerate(pairs):
        mf3 = fp_klt_raw(n, sm7, lambda o: fp_amp_ym(ks7, el7[il], o, p, inv2),
                         lambda o: fp_amp_f3_scaled(ks7, er7[nm], o, p, inv2), p)
        m_val = nm - il - 2
        exp = (-mf3 * pow(abs(m_val), -1, p)) % p
        require(mf3 != 0 and (2 * amps[ich]) % p == exp, f"n=7 k={il} nm={nm} mismatch")
    print("[3b] F_(2^61-1) n=7 OPP (k=0 MHV 7 sectors + k=1 NMHV 7 sectors, 14 ch): "
          "all 2s/F3=-1/|m|, nz4=0 PASS")


def main():
    sig_up, sbar_up, sig_row = build_10d_sigma()
    eng = Sym10Engine(sig_up, sbar_up, sig_row)
    check_s3_abelian_lemma()
    check_sl2r_and_cayley()
    check_h2_duality_and_so61()
    check_two_point_rs_and_gf()
    check_ngon_and_arithmetic()
    check_conventions_and_hodges()
    check_10d_clifford_and_ward(sig_up, sbar_up, eng)
    check_qq_amplitudes()
    check_10d_5dkk_opp(eng)
    check_n7_fp()
    print("ALL CHECKS PASS")


if __name__ == "__main__":
    main()
