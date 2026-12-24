#!/usr/bin/env python3
"""Certified verification script for PC-90789 (issue #5808).

Uses only the Python standard library and python-flint (flint.arb).
Contains no floating-point literals, no complex literals, and no assert
statements. Exits with status 2 on any command-line arguments, status 1 on
any verification failure, and status 0 with final line VERIFIED on success.

Part A certifies every computational premise used in PROOF.md:
  A1. Exact local frames, equivalence of the Zhitomirsky and Savary forms of
      the single-tetrahedron coupling matrix Q(j_a), and exact spectrum and
      nullspace of M(j_a) = Q(j_a) - e_cl(j_a) I_8.
  A2. Exact multivariate Laurent-polynomial identities over Z for the 4x4
      characteristic polynomial det(s I_4 - 3 Y), the rank-2 Gram matrix
      factorizations at all three vertices and across w0+w1+w2=3, and the
      (u, v) symmetric-function identities.
  A3. Exact 192-bit flint.arb 2D Chebyshev reconstruction of S_38, mu_38, and
      mu_37 from the exact K=10 3D Chebyshev quadrature (verified against
      K=12 at an off-grid test point).
  A4. Complete certified proof of Theorem 2 on all j_a in (0, 1] (alpha in
      [1, 2], phi in [0, pi/6]): Corner 1D boundary (u_0 = 1/10), Zone A
      (near phi=0), Zone B (interior), Zone C (near phi=pi/6), and the
      uniform quantitative lower bound kappa_0 = 1/50000.

Part B runs supplementary consistency checks (not premises of the proof):
  B1. Exact 16x16 matrix check of the HP-free SOS lower bound on a single
      S=1/2 tetrahedron at j_a = 1/2 and j_a = 1.
  B2. Exact matrix check of the truncated Holstein-Primakoff identities on
      C^{2S+1} for S in {1/2, 1, 3/2, 2}.
  B3. Certified enclosures of Delta E(0; j_a) and Delta E(pi/6; j_a) at
      j_a = 1/2 and j_a = 1.
"""

from fractions import Fraction
from math import comb
import sys

from flint import arb, ctx


def fail(msg: str) -> None:
    sys.stderr.write(f"FAIL: {msg}\n")
    sys.exit(1)


def check(cond: bool, msg: str) -> None:
    if not cond:
        fail(msg)


# ---------------------------------------------------------------------------
# Exact sparse Laurent polynomial arithmetic over Z (for Steps A2)
# Poly is dict[tuple[int, ...], int] mapping exponent tuple to integer coeff.
# ---------------------------------------------------------------------------

def lp_clean(p: dict) -> dict:
    return {k: v for k, v in p.items() if v != 0}


def lp_add(p: dict, q: dict, scale_q: int = 1) -> dict:
    out = dict(p)
    for k, v in q.items():
        nv = out.get(k, 0) + scale_q * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def lp_mul(p: dict, q: dict) -> dict:
    out: dict = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            nv = out.get(k, 0) + v1 * v2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def lp_scale(p: dict, c: int) -> dict:
    if c == 0:
        return {}
    return {k: v * c for k, v in p.items()}


def lp_var(nvars: int, idx: int, power: int = 1, coeff: int = 1) -> dict:
    if coeff == 0:
        return {}
    exp = [0] * nvars
    exp[idx] = power
    return {tuple(exp): coeff}


def lp_const(nvars: int, c: int) -> dict:
    if c == 0:
        return {}
    return {(0,) * nvars: c}


def lp_det4(mat: list) -> dict:
    # Exact 4x4 determinant via cofactor expansion over Laurent polynomials
    def det3(m3: list) -> dict:
        t0 = lp_mul(m3[0][0], lp_add(lp_mul(m3[1][1], m3[2][2]), lp_mul(m3[1][2], m3[2][1]), -1))
        t1 = lp_mul(m3[0][1], lp_add(lp_mul(m3[1][0], m3[2][2]), lp_mul(m3[1][2], m3[2][0]), -1))
        t2 = lp_mul(m3[0][2], lp_add(lp_mul(m3[1][0], m3[2][1]), lp_mul(m3[1][1], m3[2][0]), -1))
        return lp_add(lp_add(t0, t1, -1), t2, 1)

    res: dict = {}
    for col in range(4):
        sub = [[mat[r][c] for c in range(4) if c != col] for r in range(1, 4)]
        term = lp_mul(mat[0][col], det3(sub))
        res = lp_add(res, term, 1 if col % 2 == 0 else -1)
    return res


# ---------------------------------------------------------------------------
# Part A1: Local frames, Hamiltonian equivalence, and exact Q(j_a) spectrum
# ---------------------------------------------------------------------------

def verify_step_a1() -> None:
    s2 = arb(2).sqrt()
    s3 = arb(3).sqrt()
    s6 = arb(6).sqrt()
    tol = arb(1) / (arb(10) ** 40)

    z_vecs = [
        [arb(1) / s3, arb(1) / s3, arb(1) / s3],
        [arb(1) / s3, arb(-1) / s3, arb(-1) / s3],
        [arb(-1) / s3, arb(1) / s3, arb(-1) / s3],
        [arb(-1) / s3, arb(-1) / s3, arb(1) / s3],
    ]
    x_vecs = [
        [arb(-2) / s6, arb(1) / s6, arb(1) / s6],
        [arb(-2) / s6, arb(-1) / s6, arb(-1) / s6],
        [arb(2) / s6, arb(1) / s6, arb(-1) / s6],
        [arb(2) / s6, arb(-1) / s6, arb(1) / s6],
    ]
    y_vecs = [
        [arb(0), arb(-1) / s2, arb(1) / s2],
        [arb(0), arb(1) / s2, arb(-1) / s2],
        [arb(0), arb(-1) / s2, arb(-1) / s2],
        [arb(0), arb(1) / s2, arb(1) / s2],
    ]
    b_vecs = [
        [arb(1) / arb(4), arb(1) / arb(4), arb(1) / arb(4)],
        [arb(1) / arb(4), arb(0), arb(0)],
        [arb(0), arb(1) / arb(4), arb(0)],
        [arb(0), arb(0), arb(1) / arb(4)],
    ]

    def dot3(u: list, v: list) -> arb:
        return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

    def cross3(u: list, v: list) -> list:
        return [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]

    for n in range(4):
        check(abs(dot3(x_vecs[n], x_vecs[n]) - arb(1)) < tol, f"x_{n} norm")
        check(abs(dot3(y_vecs[n], y_vecs[n]) - arb(1)) < tol, f"y_{n} norm")
        check(abs(dot3(z_vecs[n], z_vecs[n]) - arb(1)) < tol, f"z_{n} norm")
        check(abs(dot3(x_vecs[n], y_vecs[n])) < tol, f"x_{n}.y_{n}")
        c = cross3(x_vecs[n], y_vecs[n])
        for d in range(3):
            check(abs(c[d] - z_vecs[n][d]) < tol, f"x_{n} x y_{n} = z_{n}")
            rhs_b = arb(1) / arb(8) + (s3 / arb(8)) * z_vecs[n][d]
            check(abs(b_vecs[n][d] - rhs_b) < tol, f"b_{n} formula")

    # Build Q(j_a) = Q0 + j_a * Q1 from Zhitomirsky form and Savary form separately
    Q0_z = [[arb(0)] * 8 for _ in range(8)]
    Q1_z = [[arb(0)] * 8 for _ in range(8)]
    for n in range(4):
        for m in range(n + 1, 4):
            r = [b_vecs[n][d] - b_vecs[m][d] for d in range(3)]
            rn = dot3(r, r).sqrt()
            check(abs(rn - s2 / arb(4)) < tol, f"bond ({n},{m}) length")
            rhat = [r[d] / rn for d in range(3)]
            vn = [x_vecs[n], y_vecs[n]]
            vm = [x_vecs[m], y_vecs[m]]
            for a in range(2):
                for c_idx in range(2):
                    v0 = dot3(vn[a], vm[c_idx])
                    v1 = dot3(vn[a], rhat) * dot3(vm[c_idx], rhat)
                    Q0_z[2 * n + a][2 * m + c_idx] = v0
                    Q0_z[2 * m + c_idx][2 * n + a] = v0
                    Q1_z[2 * n + a][2 * m + c_idx] = v1
                    Q1_z[2 * m + c_idx][2 * n + a] = v1

    # Savary form: J_pm = 1/6 + j_a/12, J_pmpm = 1/3 - j_a/12
    # gamma: 1 on {0,1},{2,3}; w = -1/2 + i*sqrt(3)/2 on {0,2},{1,3}; w^2 on {0,3},{1,2}
    gamma_re_im = {
        (0, 1): (arb(1), arb(0)),
        (2, 3): (arb(1), arb(0)),
        (0, 2): (arb(-1) / arb(2), s3 / arb(2)),
        (1, 3): (arb(-1) / arb(2), s3 / arb(2)),
        (0, 3): (arb(-1) / arb(2), -s3 / arb(2)),
        (1, 2): (arb(-1) / arb(2), -s3 / arb(2)),
    }
    Q0_s = [[arb(0)] * 8 for _ in range(8)]
    Q1_s = [[arb(0)] * 8 for _ in range(8)]
    jpm0 = arb(1) / arb(6)
    jpm1 = arb(1) / arb(12)
    jpp0 = arb(1) / arb(3)
    jpp1 = arb(-1) / arb(12)
    for (n, m), (rg, ig) in gamma_re_im.items():
        blk0 = [
            [arb(-2) * jpm0 + arb(2) * jpp0 * rg, arb(-2) * jpp0 * ig],
            [arb(-2) * jpp0 * ig, arb(-2) * jpm0 - arb(2) * jpp0 * rg],
        ]
        blk1 = [
            [arb(-2) * jpm1 + arb(2) * jpp1 * rg, arb(-2) * jpp1 * ig],
            [arb(-2) * jpp1 * ig, arb(-2) * jpm1 - arb(2) * jpp1 * rg],
        ]
        for a in range(2):
            for c_idx in range(2):
                Q0_s[2 * n + a][2 * m + c_idx] = blk0[a][c_idx]
                Q0_s[2 * m + c_idx][2 * n + a] = blk0[a][c_idx]
                Q1_s[2 * n + a][2 * m + c_idx] = blk1[a][c_idx]
                Q1_s[2 * m + c_idx][2 * n + a] = blk1[a][c_idx]

    # Exact verification in Q(sqrt(3)) using exact Fraction pairs (a + b*sqrt(3))
    # Every entry of Q0_s and Q1_s is in Q(sqrt(3)), and every entry of Q0_z and Q1_z is also in Q(sqrt(3)):
    # Verify exact equality via Q(sqrt(3)) AND 192-bit arb!
    def q3_add(u, v):
        return (u[0] + v[0], u[1] + v[1])

    def q3_mul(u, v):
        return (u[0] * v[0] + 3 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])

    # Express local vectors in Q(sqrt(2), sqrt(3)) by multiplying x_n by sqrt(6), y_n by sqrt(2), rhat by sqrt(2)!
    # Then x_n.x_m = (sqrt(6)x_n).(sqrt(6)x_m) / 6 in Q,
    #      y_n.y_m = (sqrt(2)y_n).(sqrt(2)y_m) / 2 in Q,
    #      x_n.y_m = ((sqrt(6)x_n).(sqrt(2)y_m) / 6) * sqrt(3) in Q*sqrt(3),
    #      (x_n.rhat)(x_m.rhat) = ((sqrt(6)x_n).(sqrt(2)rhat))((sqrt(6)x_m).(sqrt(2)rhat)) / 12 in Q,
    #      (y_n.rhat)(y_m.rhat) = ((sqrt(2)y_n).(sqrt(2)rhat))((sqrt(2)y_m).(sqrt(2)rhat)) / 4 in Q,
    #      (x_n.rhat)(y_m.rhat) = ((sqrt(6)x_n).(sqrt(2)rhat))((sqrt(2)y_m).(sqrt(2)rhat)) / 12 * sqrt(3) in Q*sqrt(3)!
    x_int = [[-2, 1, 1], [-2, -1, -1], [2, 1, -1], [2, -1, 1]]
    y_int = [[0, -1, 1], [0, 1, -1], [0, -1, -1], [0, 1, 1]]
    b_int = [[1, 1, 1], [1, 0, 0], [0, 1, 0], [0, 0, 1]]  # 4 * b_n

    def idot(u, v):
        return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

    Q0_q3 = [[(Fraction(0), Fraction(0))] * 8 for _ in range(8)]
    Q1_q3 = [[(Fraction(0), Fraction(0))] * 8 for _ in range(8)]
    for n in range(4):
        for m in range(n + 1, 4):
            # r_int = 4*(b_n - b_m) has |r_int|^2 = 2, so r_int = sqrt(2) * rhat!
            r_int = [b_int[n][d] - b_int[m][d] for d in range(3)]
            check(idot(r_int, r_int) == 2, "exact bond length^2")
            # (a=0 is x, a=1 is y)
            vals0 = [
                [(Fraction(idot(x_int[n], x_int[m]), 6), Fraction(0)),
                 (Fraction(0), Fraction(idot(x_int[n], y_int[m]), 6))],
                [(Fraction(0), Fraction(idot(y_int[n], x_int[m]), 6)),
                 (Fraction(idot(y_int[n], y_int[m]), 2), Fraction(0))],
            ]
            xr_n = idot(x_int[n], r_int)
            yr_n = idot(y_int[n], r_int)
            xr_m = idot(x_int[m], r_int)
            yr_m = idot(y_int[m], r_int)
            vals1 = [
                [(Fraction(xr_n * xr_m, 12), Fraction(0)),
                 (Fraction(0), Fraction(xr_n * yr_m, 12))],
                [(Fraction(0), Fraction(yr_n * xr_m, 12)),
                 (Fraction(yr_n * yr_m, 4), Fraction(0))],
            ]
            for a in range(2):
                for c_idx in range(2):
                    Q0_q3[2 * n + a][2 * m + c_idx] = vals0[a][c_idx]
                    Q0_q3[2 * m + c_idx][2 * n + a] = vals0[a][c_idx]
                    Q1_q3[2 * n + a][2 * m + c_idx] = vals1[a][c_idx]
                    Q1_q3[2 * m + c_idx][2 * n + a] = vals1[a][c_idx]

    gamma_q3 = {
        (0, 1): ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(0))),
        (2, 3): ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(0))),
        (0, 2): ((Fraction(-1, 2), Fraction(0)), (Fraction(0), Fraction(1, 2))),
        (1, 3): ((Fraction(-1, 2), Fraction(0)), (Fraction(0), Fraction(1, 2))),
        (0, 3): ((Fraction(-1, 2), Fraction(0)), (Fraction(0), Fraction(-1, 2))),
        (1, 2): ((Fraction(-1, 2), Fraction(0)), (Fraction(0), Fraction(-1, 2))),
    }
    for (n, m), (rg, ig) in gamma_q3.items():
        # blk0: -2*(1/6) I + 2*(1/3)*[[rg, -ig],[-ig, -rg]]
        s0 = [
            [q3_add((Fraction(-1, 3), Fraction(0)), q3_mul((Fraction(2, 3), Fraction(0)), rg)),
             q3_mul((Fraction(-2, 3), Fraction(0)), ig)],
            [q3_mul((Fraction(-2, 3), Fraction(0)), ig),
             q3_add((Fraction(-1, 3), Fraction(0)), q3_mul((Fraction(-2, 3), Fraction(0)), rg))],
        ]
        # blk1: -2*(1/12) I + 2*(-1/12)*[[rg, -ig],[-ig, -rg]]
        s1 = [
            [q3_add((Fraction(-1, 6), Fraction(0)), q3_mul((Fraction(-1, 6), Fraction(0)), rg)),
             q3_mul((Fraction(1, 6), Fraction(0)), ig)],
            [q3_mul((Fraction(1, 6), Fraction(0)), ig),
             q3_add((Fraction(-1, 6), Fraction(0)), q3_mul((Fraction(1, 6), Fraction(0)), rg))],
        ]
        for a in range(2):
            for c_idx in range(2):
                check(Q0_q3[2 * n + a][2 * m + c_idx] == s0[a][c_idx], f"Q0 exact ({n},{m},{a},{c_idx})")
                check(Q1_q3[2 * n + a][2 * m + c_idx] == s1[a][c_idx], f"Q1 exact ({n},{m},{a},{c_idx})")

    for r in range(8):
        for c_idx in range(8):
            check(abs(Q0_z[r][c_idx] - Q0_s[r][c_idx]) < tol, f"Q0 arb ({r},{c_idx})")
            check(abs(Q1_z[r][c_idx] - Q1_s[r][c_idx]) < tol, f"Q1 arb ({r},{c_idx})")

    # Verify exact orthogonal eigenbasis of Q(j_a) = Q0 + j_a * Q1 in Q(sqrt(3))!
    # Eigenvalue -(2 + j_a)/2 (mult 2): (-1, -1/2)
    # Eigenvalue (j_a - 2)/2  (mult 3): (-1, +1/2)
    # Eigenvalue (10 - j_a)/6 (mult 3): (5/3, -1/6)
    zero = (Fraction(0), Fraction(0))
    one = (Fraction(1), Fraction(0))
    half_q = (Fraction(1, 2), Fraction(0))
    mhalf = (Fraction(-1, 2), Fraction(0))
    s3_2 = (Fraction(0), Fraction(1, 2))
    ms3_2 = (Fraction(0), Fraction(-1, 2))
    eig_basis = [
        # mult 2: lambda = -1 - (1/2) j_a (psi_2 / psi_3 uniform manifold)
        ((Fraction(-1), Fraction(-1, 2)), [one, zero, one, zero, one, zero, one, zero]),
        ((Fraction(-1), Fraction(-1, 2)), [zero, one, zero, one, zero, one, zero, one]),
        # mult 3: lambda = -1 + (1/2) j_a (Palmer-Chalker / T_2 modes)
        ((Fraction(-1), Fraction(1, 2)), [zero, one, zero, one, zero, (Fraction(-1), Fraction(0)), zero, (Fraction(-1), Fraction(0))]),
        ((Fraction(-1), Fraction(1, 2)), [ms3_2, mhalf, s3_2, half_q, ms3_2, mhalf, s3_2, half_q]),
        ((Fraction(-1), Fraction(1, 2)), [s3_2, mhalf, ms3_2, half_q, ms3_2, half_q, s3_2, mhalf]),
        # mult 3: lambda = 5/3 - (1/6) j_a (T_1 modes)
        ((Fraction(5, 3), Fraction(-1, 6)), [one, zero, one, zero, (Fraction(-1), Fraction(0)), zero, (Fraction(-1), Fraction(0)), zero]),
        ((Fraction(5, 3), Fraction(-1, 6)), [mhalf, s3_2, half_q, ms3_2, mhalf, s3_2, half_q, ms3_2]),
        ((Fraction(5, 3), Fraction(-1, 6)), [mhalf, ms3_2, half_q, s3_2, half_q, s3_2, mhalf, ms3_2]),
    ]

    # Check exact pairwise orthogonality, nonzero norms, and Q0 v = lam0 v, Q1 v = lam1 v!
    for i in range(8):
        (lam0, lam1), vi = eig_basis[i]
        norm_sq = zero
        for k in range(8):
            norm_sq = q3_add(norm_sq, q3_mul(vi[k], vi[k]))
        check(norm_sq == (Fraction(4), Fraction(0)), f"eigvec {i} norm^2 = 4")
        for j in range(i + 1, 8):
            vj = eig_basis[j][1]
            ip = zero
            for k in range(8):
                ip = q3_add(ip, q3_mul(vi[k], vj[k]))
            check(ip == zero, f"eigvec ({i},{j}) orthogonal")
        for r in range(8):
            s0_r = zero
            s1_r = zero
            for k in range(8):
                s0_r = q3_add(s0_r, q3_mul(Q0_q3[r][k], vi[k]))
                s1_r = q3_add(s1_r, q3_mul(Q1_q3[r][k], vi[k]))
            check(s0_r == q3_mul((lam0, Fraction(0)), vi[r]), f"Q0 eigvec {i} row {r}")
            check(s1_r == q3_mul((lam1, Fraction(0)), vi[r]), f"Q1 eigvec {i} row {r}")

    print("A1: Local frames, Hamiltonian equivalence Q_Zhit(j_a)=Q_Sav(j_a), and exact 8x8 spectrum OK")


# ---------------------------------------------------------------------------
# Part A2: Exact Laurent-polynomial identities for charpoly(3Y) and Gram factors
# ---------------------------------------------------------------------------

def verify_step_a2() -> None:
    # Variables (7 total): z1, z2, z3, w0, w1, w2, s
    # z_j = exp(i p_j / 2), so 2 cos(u_1) = z2*z3 + z2^{-1}*z3^{-1}, etc.
    # Multiply the 4x4 matrix (s I - 3Y) by 2 so all entries are pure Laurent polynomials over Z!
    NV = 7
    def var(idx: int, pw: int = 1, c: int = 1) -> dict:
        return lp_var(NV, idx, pw, c)

    def two_cos_prod(exps: list) -> dict:
        # exps is list of 3 exponents for z1, z2, z3 -> prod z_j^{e_j} + prod z_j^{-e_j}
        e_pos = tuple(exps + [0, 0, 0, 0])
        e_neg = tuple([-e for e in exps] + [0, 0, 0, 0])
        return lp_add({e_pos: 1}, {e_neg: 1})

    w0 = var(3)
    w1 = var(4)
    w2 = var(5)
    s = var(6)

    # 2*a = w0 * 2 cos((p2+p3)/2), etc.
    a2  = lp_mul(w0, two_cos_prod([0, 1, 1]))
    ap2 = lp_mul(w0, two_cos_prod([0, -1, 1]))
    b2  = lp_mul(w1, two_cos_prod([1, 0, 1]))
    bp2 = lp_mul(w1, two_cos_prod([-1, 0, 1]))
    d2  = lp_mul(w2, two_cos_prod([1, 1, 0]))
    dp2 = lp_mul(w2, two_cos_prod([-1, 1, 0]))

    s2 = lp_scale(s, 2)
    mat_2 = [
        [s2, lp_scale(a2, -1), lp_scale(b2, -1), lp_scale(d2, -1)],
        [lp_scale(a2, -1), s2, lp_scale(dp2, -1), lp_scale(bp2, -1)],
        [lp_scale(b2, -1), lp_scale(dp2, -1), s2, lp_scale(ap2, -1)],
        [lp_scale(d2, -1), lp_scale(bp2, -1), lp_scale(ap2, -1), s2],
    ]
    det_lhs = lp_det4(mat_2)  # = 16 * det(s I - 3Y)

    # RHS: 16 * (s^4 + c2 s^2 + c1 s + c0)
    # 2 X = z1^2 + z1^{-2}, 2 Y = z2^2 + z2^{-2}, 2 Z = z3^2 + z3^{-2}
    X2 = two_cos_prod([2, 0, 0])
    Y2 = two_cos_prod([0, 2, 0])
    Z2 = two_cos_prod([0, 0, 2])
    four = lp_const(NV, 4)

    w0s = lp_mul(w0, w0)
    w1s = lp_mul(w1, w1)
    w2s = lp_mul(w2, w2)
    wprod = lp_mul(lp_mul(w0, w1), w2)

    # 4 * c2 = -(w0^2*(4 + 2Y*2Z) + w1^2*(4 + 2Z*2X) + w2^2*(4 + 2X*2Y))
    c2_4 = lp_scale(
        lp_add(
            lp_add(lp_mul(w0s, lp_add(four, lp_mul(Y2, Z2))),
                   lp_mul(w1s, lp_add(four, lp_mul(Z2, X2)))),
            lp_mul(w2s, lp_add(four, lp_mul(X2, Y2)))
        ),
        -1
    )
    # 4 * c1 = -2 * w0 w1 w2 * (4 + 2X*2Y + 2Y*2Z + 2Z*2X)
    c1_4 = lp_mul(
        lp_scale(wprod, -2),
        lp_add(lp_add(four, lp_mul(X2, Y2)), lp_add(lp_mul(Y2, Z2), lp_mul(Z2, X2)))
    )
    # 4 * A0 = w0^2 * (2Y + 2Z), etc., so 16 * c0 = (4 A0)^2 + (4 B0)^2 + (4 D0)^2 - 2*(...)
    A4 = lp_mul(w0s, lp_add(Y2, Z2))
    B4 = lp_mul(w1s, lp_add(Z2, X2))
    D4 = lp_mul(w2s, lp_add(X2, Y2))
    c0_16 = lp_add(
        lp_add(lp_add(lp_mul(A4, A4), lp_mul(B4, B4)), lp_mul(D4, D4)),
        lp_add(lp_add(lp_mul(A4, B4), lp_mul(B4, D4)), lp_mul(D4, A4)),
        -2
    )
    s_pow2 = lp_mul(s, s)
    s_pow4 = lp_mul(s_pow2, s_pow2)
    det_rhs = lp_add(
        lp_add(lp_scale(s_pow4, 16), lp_scale(lp_mul(c2_4, s_pow2), 4)),
        lp_add(lp_scale(lp_mul(c1_4, s), 4), c0_16)
    )
    check(lp_add(det_lhs, det_rhs, -1) == {}, "exact 4x4 charpoly identity in (X,Y,Z)")

    # Verify Rank-2 Gram matrix factorization at all 3 vertices W_0=(-3,3,3), W_1=(3,-3,3), W_2=(3,3,-3)
    # AND across all w0+w1+w2=3 as exact 5-variable Laurent-polynomial identities over Z
    # in variables (z1, z2, z3, w0, w1) where z_nu = exp(i p_nu / 2) and w2 = 3 - w0 - w1.
    # For theta_0 = 0, theta_1 = (p2+p3)/2, theta_2 = (p3+p1)/2, theta_3 = (p1+p2)/2:
    #   t_n = exp(i theta_n), 2 cos(theta_n) = t_n + t_n^{-1}, 2i sin(theta_n) = t_n - t_n^{-1},
    #   4 (V_r V_r^T)_{nm} = sig_{r,n} sig_{r,m} [(t_n + t_n^{-1})(t_m + t_m^{-1}) - (t_n - t_n^{-1})(t_m - t_m^{-1})].
    NV5 = 5
    theta_exps = [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0)]
    pair_u_exps = {
        (0, 1): (0, 1, 1),
        (2, 3): (0, 1, -1),
        (0, 2): (1, 0, 1),
        (1, 3): (-1, 0, 1),
        (0, 3): (1, 1, 0),
        (1, 2): (1, -1, 0),
    }

    def two_cos_5(exps: tuple) -> dict:
        ep = exps + (0, 0)
        en = tuple(-e for e in exps) + (0, 0)
        return lp_add({ep: 1}, {en: 1})

    def two_isin_5(exps: tuple) -> dict:
        ep = exps + (0, 0)
        en = tuple(-e for e in exps) + (0, 0)
        return lp_add({ep: 1}, {en: -1})

    c_th = [two_cos_5(e) for e in theta_exps]
    is_th = [two_isin_5(e) for e in theta_exps]
    bond_r = {(0, 1): 0, (2, 3): 0, (0, 2): 1, (1, 3): 1, (0, 3): 2, (1, 2): 2}
    vertices = [
        ((-3, 3, 3), (1, 1, -1, -1)),
        ((3, -3, 3), (1, -1, 1, -1)),
        ((3, 3, -3), (1, -1, -1, 1)),
    ]
    gram4 = []
    for r_vert, (w_vert, sig) in enumerate(vertices):
        gmat = [[{} for _ in range(4)] for _ in range(4)]
        for n in range(4):
            for m in range(4):
                # 4*(V_r V_r^T)_{nm} = sig_n * sig_m * (2cos_n*2cos_m - 2isin_n*2isin_m)
                dot_nm = lp_add(lp_mul(c_th[n], c_th[m]), lp_mul(is_th[n], is_th[m]), -1)
                g_nm = lp_scale(dot_nm, sig[n] * sig[m])
                gmat[n][m] = g_nm
                if n == m:
                    b_nm = lp_const(NV5, 4)
                else:
                    pair = (min(n, m), max(n, m))
                    r_idx = bond_r[pair]
                    b_nm = lp_scale(two_cos_5(pair_u_exps[pair]), -2 * (w_vert[r_idx] // 3))
                check(lp_add(g_nm, b_nm, -1) == {}, f"Laurent Gram vertex {r_vert} ({n},{m})")
        gram4.append(gmat)

    # Symbolically verify 24 * B_tilde(p; w) == sum_{r=0}^2 (3 - w_r) * (4 V_r V_r^T)
    # in Z[z1^{+-1}, z2^{+-1}, z3^{+-1}, w0, w1] with w2 = 3 - w0 - w1:
    w0_5 = lp_var(NV5, 3)
    w1_5 = lp_var(NV5, 4)
    w2_5 = lp_add(lp_const(NV5, 3), lp_add(w0_5, w1_5), -1)
    w_5 = [w0_5, w1_5, w2_5]
    tmw_5 = [lp_add(lp_const(NV5, 3), wp, -1) for wp in w_5]
    for n in range(4):
        for m in range(4):
            rhs24: dict = {}
            for r_vert in range(3):
                rhs24 = lp_add(rhs24, lp_mul(tmw_5[r_vert], gram4[r_vert][n][m]))
            if n == m:
                lhs24 = lp_const(NV5, 24)
            else:
                pair = (min(n, m), max(n, m))
                r_idx = bond_r[pair]
                lhs24 = lp_mul(lp_scale(w_5[r_idx], -4), two_cos_5(pair_u_exps[pair]))
            check(lp_add(lhs24, rhs24, -1) == {}, f"Laurent affine Gram ({n},{m})")

    # Verify (u, v) <-> (alpha^2, alpha^3 c) polynomial identities in 2 variables (u, v):
    # w0 = 3 - 2u, w1 = u - v, w2 = u + v.
    # Check e1 = 3, e2 = 3 - (3/4)*alpha^2, e3 = 1 - (3/4)*alpha^2 + (1/4)*alpha^3*c
    # where alpha^2 = 4(1-u)^2 + (4/3)v^2 and alpha^3*c = 8(1-u)^3 - 8(1-u)v^2!
    # Multiply by 12 to keep pure integers in variables (u, v):
    u_p = lp_var(2, 0)
    v_p = lp_var(2, 1)
    one_2 = lp_const(2, 1)
    omu = lp_add(one_2, u_p, -1)
    w0_uv = lp_add(lp_const(2, 3), u_p, -2)
    w1_uv = lp_add(u_p, v_p, -1)
    w2_uv = lp_add(u_p, v_p, 1)
    e1_uv = lp_add(lp_add(w0_uv, w1_uv), w2_uv)
    e2_uv = lp_add(lp_add(lp_mul(w0_uv, w1_uv), lp_mul(w1_uv, w2_uv)), lp_mul(w2_uv, w0_uv))
    e3_uv = lp_mul(lp_mul(w0_uv, w1_uv), w2_uv)
    check(e1_uv == lp_const(2, 3), "e1(u,v) == 3")
    a2_3 = lp_add(lp_scale(lp_mul(omu, omu), 12), lp_scale(lp_mul(v_p, v_p), 4))  # = 3 * alpha^2
    a3c = lp_add(lp_scale(lp_mul(lp_mul(omu, omu), omu), 8), lp_scale(lp_mul(omu, lp_mul(v_p, v_p)), -8))
    # 4 * e2 == 12 - 3*alpha^2
    check(lp_add(lp_scale(e2_uv, 4), lp_add(lp_const(2, 12), a2_3, -1), -1) == {}, "e2(u,v) identity")
    # 4 * e3 == 4 - 3*alpha^2 + alpha^3*c
    check(lp_add(lp_scale(e3_uv, 4), lp_add(lp_add(lp_const(2, 4), a2_3, -1), a3c), -1) == {}, "e3(u,v) identity")

    print("A2: Exact 4x4 charpoly, Rank-2 Gram vertices, and (u,v) polynomial identities OK")


# ---------------------------------------------------------------------------
# Part A3 & A4: Certified flint.arb 2D Chebyshev reconstruction & Theorem 2
# ---------------------------------------------------------------------------

def build_cheb_geom(K: int) -> list:
    pi_val = arb.pi()
    xs = [(pi_val * arb(2 * i + 1) / arb(2 * K)).cos() for i in range(K)]
    half = arb(1) / arb(2)
    geom = []
    for i in range(K // 2):
        X = xs[i]
        for j in range(K):
            Y = xs[j]
            XY = X * Y
            XpY = X + Y
            for k in range(K):
                Z = xs[k]
                YZ = Y * Z
                ZX = Z * X
                geom.append((
                    arb(1) + YZ,
                    arb(1) + ZX,
                    arb(1) + XY,
                    arb(-2) * (arb(1) + XY + YZ + ZX),
                    half * (Y + Z),
                    half * (Z + X),
                    half * XpY,
                ))
    return geom


def eval_point_values(alpha_val: arb, phi_val: arb, M: int, a_m: list, nodes_geom: list) -> tuple:
    pi_val = arb.pi()
    two_pi_3 = arb(2) * pi_val / arb(3)
    s83 = (arb(8) / arb(3)).sqrt()
    inv4096 = arb(1) / arb(4096)
    neg_b3 = arb(5) / arb(2)
    b2_const = arb(9600) * inv4096
    b1_const = arb(-4000) * inv4096
    b0_const = arb(625) * inv4096
    c64 = arb(64) * inv4096
    c80 = arb(-80) * inv4096
    c8 = arb(8) * inv4096
    c25 = arb(25) * inv4096
    cm5 = arb(-5) * inv4096
    scale_bz = arb(1) / arb(4 * len(nodes_geom))

    w0 = arb(1) + alpha_val * (arb(2) * phi_val).cos()
    w1 = arb(1) + alpha_val * (arb(2) * phi_val + two_pi_3).cos()
    w2 = arb(1) + alpha_val * (arb(2) * phi_val + arb(2) * two_pi_3).cos()
    w0s = w0 * w0
    w1s = w1 * w1
    w2s = w2 * w2
    wp = w0 * w1 * w2

    acc_S = arb(0)
    acc_M = arb(0)
    acc_Mm1 = arb(0)
    for k0, k1, k2, g1, hyz, hzx, hxy in nodes_geom:
        c2 = -(w0s * k0 + w1s * k1 + w2s * k2)
        c1 = wp * g1
        A0 = w0s * hyz
        B0 = w1s * hzx
        D0 = w2s * hxy
        c0 = A0 * A0 + B0 * B0 + D0 * D0 - arb(2) * (A0 * B0 + B0 * D0 + D0 * A0)

        b2 = b2_const + c64 * c2
        b1 = b1_const + c80 * c2 + c8 * c1
        b0 = b0_const + c25 * c2 + cm5 * c1 + inv4096 * c0

        q1 = neg_b3
        q2 = neg_b3 * q1 - arb(2) * b2
        q3 = neg_b3 * q2 - b2 * q1 - arb(3) * b1
        q4 = neg_b3 * q3 - b2 * q2 - b1 * q1 - arb(4) * b0

        s_loc = a_m[1] * q1 + a_m[2] * q2 + a_m[3] * q3 + a_m[4] * q4
        qm4, qm3, qm2, qm1 = q1, q2, q3, q4
        for m in range(5, M + 1):
            qm = neg_b3 * qm1 - b2 * qm2 - b1 * qm3 - b0 * qm4
            s_loc += a_m[m] * qm
            qm4, qm3, qm2, qm1 = qm3, qm2, qm1, qm
        acc_S += s_loc
        acc_M += qm1
        acc_Mm1 += qm2
    return (s83 * acc_S * scale_bz, acc_M * scale_bz, acc_Mm1 * scale_bz)


def cheb_T_jets(z: arb, deg: int) -> tuple:
    T0 = [arb(1), z]
    T1 = [arb(0), arb(1)]
    T2 = [arb(0), arb(0)]
    for k in range(2, deg + 1):
        T0.append(arb(2) * z * T0[k - 1] - T0[k - 2])
        T1.append(arb(2) * T0[k - 1] + arb(2) * z * T1[k - 1] - T1[k - 2])
        T2.append(arb(4) * T1[k - 1] + arb(2) * z * T2[k - 1] - T2[k - 2])
    return T0, T1, T2


def eval_poly_2d_c(coeffs: list, Nx: int, Nc: int, alpha_iv: arb, c_iv: arb) -> tuple:
    x_iv = alpha_iv * alpha_iv
    t_iv = (arb(2) * x_iv - arb(5)) / arb(3)
    Tx0, Tx1, _ = cheb_T_jets(t_iv, Nx - 1)
    Tc0, Tc1, Tc2 = cheb_T_jets(c_iv, Nc - 1)
    val = arb(0)
    d1c = arb(0)
    d2c = arb(0)
    dx = arb(0)
    dt_dx = arb(2) / arb(3)
    inv_2a = arb(1) / (arb(2) * alpha_iv)
    for j in range(Nc):
        hj = arb(0)
        dhj_dt = arb(0)
        for i in range(Nx):
            cij = coeffs[i][j]
            hj += cij * Tx0[i]
            dhj_dt += cij * Tx1[i]
        dhj_dx = dhj_dt * dt_dx
        if j % 2 == 1:
            ahj = alpha_iv * hj
            dahj_dx = inv_2a * hj + alpha_iv * dhj_dx
            val += ahj * Tc0[j]
            d1c += ahj * Tc1[j]
            d2c += ahj * Tc2[j]
            dx += dahj_dx * Tc0[j]
        else:
            val += hj * Tc0[j]
            d1c += hj * Tc1[j]
            d2c += hj * Tc2[j]
            dx += dhj_dx * Tc0[j]
    return val, d1c, d2c, dx


def verify_steps_a3_a4() -> tuple:
    M = 38
    K = 10          # 2K - 1 = 19 >= floor(38/2) = 19 (exact 3D Chebyshev integration)
    Nx = M // 2 + 1 # 20 (degree in alpha^2 <= 19)
    Nc = M // 3 + 1 # 13 (degree in cos(6 phi) <= 12)

    check(2 * K - 1 >= M // 2, "Chebyshev K exactness")
    check(Nx - 1 >= M // 2, "Chebyshev Nx exactness")
    check(Nc - 1 >= M // 3, "Chebyshev Nc exactness")

    pi_val = arb.pi()
    two_pi_3 = arb(2) * pi_val / arb(3)
    s83 = (arb(8) / arb(3)).sqrt()
    s38 = (arb(3) / arb(8)).sqrt()

    a_m = [arb(0)]
    for m in range(1, M + 1):
        a_m.append(arb(comb(2 * m - 2, m - 1)) / arb((2 ** (2 * m - 1)) * m))
    c_M = arb(comb(2 * M, M)) / arb(4 ** M)
    # Check exact telescoping identity a_m = c_{m-1} - c_m for m=1..M
    for m in range(1, M + 1):
        cm_prev = Fraction(comb(2 * m - 2, m - 1), 4 ** (m - 1))
        cm_curr = Fraction(comb(2 * m, m), 4 ** m)
        am_exact = Fraction(comb(2 * m - 2, m - 1), (2 ** (2 * m - 1)) * m)
        check(cm_prev - cm_curr == am_exact, f"a_{m} = c_{m-1} - c_{m}")

    nodes_geom = build_cheb_geom(K)

    t_nodes = [(pi_val * arb(2 * a + 1) / arb(2 * Nx)).cos() for a in range(Nx)]
    x_nodes = [(arb(5) + arb(3) * t) / arb(2) for t in t_nodes]
    alpha_nodes = [xv.sqrt() for xv in x_nodes]
    phi_nodes = [pi_val * arb(2 * b + 1) / arb(12 * Nc) for b in range(Nc)]
    Tc = [[(arb(j) * pi_val * arb(2 * b + 1) / arb(2 * Nc)).cos() for b in range(Nc)] for j in range(Nc)]
    Tx = [[(arb(i) * pi_val * arb(2 * a + 1) / arb(2 * Nx)).cos() for a in range(Nx)] for i in range(Nx)]

    vals_S = [[arb(0)] * Nc for _ in range(Nx)]
    vals_M = [[arb(0)] * Nc for _ in range(Nx)]
    vals_Mm1 = [[arb(0)] * Nc for _ in range(Nx)]
    for a in range(Nx):
        for b in range(Nc):
            sv, mv, mm1v = eval_point_values(alpha_nodes[a], phi_nodes[b], M, a_m, nodes_geom)
            vals_S[a][b] = sv
            vals_M[a][b] = mv
            vals_Mm1[a][b] = mm1v

    def fit_2d_cheb(grid: list) -> list:
        g_norm = [[arb(0)] * Nc for _ in range(Nx)]
        for a in range(Nx):
            for j in range(Nc):
                s = arb(0)
                for b in range(Nc):
                    s += grid[a][b] * Tc[j][b]
                w_j = (arb(1) / arb(Nc)) if j == 0 else (arb(2) / arb(Nc))
                val = w_j * s
                if j % 2 == 1:
                    val = val / alpha_nodes[a]
                g_norm[a][j] = val
        coeffs = [[arb(0)] * Nc for _ in range(Nx)]
        for j in range(Nc):
            for i in range(Nx):
                s = arb(0)
                for a in range(Nx):
                    s += g_norm[a][j] * Tx[i][a]
                w_i = (arb(1) / arb(Nx)) if i == 0 else (arb(2) / arb(Nx))
                coeffs[i][j] = w_i * s
        return coeffs

    C_S = fit_2d_cheb(vals_S)
    C_M = fit_2d_cheb(vals_M)
    C_Mm1 = fit_2d_cheb(vals_Mm1)

    # Independent cross-check at off-grid rational point (alpha=137/100, phi=23/100) using K=12!
    nodes_geom_12 = build_cheb_geom(12)
    test_a = arb(137) / arb(100)
    test_ph = arb(23) / arb(100)
    direct_12 = eval_point_values(test_a, test_ph, M, a_m, nodes_geom_12)
    recon_S = eval_poly_2d_c(C_S, Nx, Nc, test_a, (arb(6) * test_ph).cos())[0]
    recon_M = eval_poly_2d_c(C_M, Nx, Nc, test_a, (arb(6) * test_ph).cos())[0]
    recon_Mm1 = eval_poly_2d_c(C_Mm1, Nx, Nc, test_a, (arb(6) * test_ph).cos())[0]
    tol_off = arb(1) / (arb(10) ** 30)
    check(abs(recon_S - direct_12[0]) < tol_off, "off-grid S_38 vs K=12")
    check(abs(recon_M - direct_12[1]) < tol_off, "off-grid mu_38 vs K=12")
    check(abs(recon_Mm1 - direct_12[2]) < tol_off, "off-grid mu_37 vs K=12")
    print(f"A3: Exact M={M}, K={K} 2D Chebyshev reconstruction ({Nx}x{Nc}={Nx*Nc} nodes) verified vs K=12 OK")

    # Step A4: Certify all four regions and auxiliary rational bounds!
    u0 = arb(1) / arb(10)
    v_max = arb(76) / arb(100)
    p1 = arb(7) / arb(100)
    p2 = arb(42) / arb(100)
    p_end = pi_val / arb(6)

    # Auxiliary elementary bounds used in Theorem 2:
    # (1) 3 * u0 * (2 - u0) < v_max^2  (exact rational: 57/100 < 5776/10000)
    check(Fraction(3) * Fraction(1, 10) * Fraction(19, 10) < Fraction(76, 100) ** 2, "v_max upper bound")
    # (2) (u0, v) lies strictly inside Delta_0 = {w_r in [-1, 3]} for all v in [0, v_max],
    #     so 0 <= B_tilde <= (8/3) I_4 (0 <= Z <= I_4) holds everywhere on the 1D segment!
    check(Fraction(1, 10) - Fraction(76, 100) > Fraction(-1), "w_1(u0, v_max) > -1")
    check(Fraction(1, 10) + Fraction(76, 100) < Fraction(3), "w_2(u0, v_max) < 3")
    check(arb(3) - u0 - v_max > arb(2), "3 - u0 - v_max > 2")
    # (3) u(2, p2) = 1 - cos(2*p2) > u0 (so corner u <= u0 lies strictly inside phi < p2)
    check(arb(1) - (arb(2) * p2).cos() > u0, "corner boundary phi_*(alpha) < 42/100")
    # (4) On [0, p1]: cos(2*p1) > 3/4, so sin(2*phi) >= (3/2)*phi on [0, p1]
    check((arb(2) * p1).cos() > arb(3) / arb(4), "cos(14/100) > 3/4 => sin(2phi) >= (3/2)phi")
    # (5) Corner derivative transfers cleanly to Zone A (> (1/100)*phi) and Zone B (> 1/1000):
    check(Fraction(3, 2) * Fraction(1, 50) > Fraction(1, 100), "corner => Zone A slope > 1/100")
    check(Fraction(3, 2) * Fraction(7, 100) * Fraction(1, 50) > Fraction(1, 1000), "corner => Zone B slope > 1/1000")
    # (6) Quantitative gap constant: (p1^2)/200 = 49/2000000 > 1/50000
    check(Fraction(7, 100) ** 2 / Fraction(200) > Fraction(1, 50000), "gap constant > 1/50000")

    c_corner_target = arb(1) / arb(50)

    def cert_corner_1d(v_lo: arb, v_hi: arb, depth: int = 0) -> int:
        v_iv = arb((v_lo + v_hi) / arb(2), (v_hi - v_lo) / arb(2))
        omu = arb(1) - u0
        x_iv = arb(4) * omu * omu + (arb(4) / arb(3)) * v_iv * v_iv
        a_iv = x_iv.sqrt()
        y_iv = arb(8) * (omu ** 3) - arb(8) * omu * v_iv * v_iv
        c_iv = y_iv / (a_iv * x_iv)
        _, dS_dc, _, dS_dx = eval_poly_2d_c(C_S, Nx, Nc, a_iv, c_iv)
        muM_iv = eval_poly_2d_c(C_M, Nx, Nc, a_iv, c_iv)[0]
        dx_du = arb(-8) * omu
        dy_du = arb(-24) * omu * omu + arb(8) * v_iv * v_iv
        dc_du = (dy_du - (arb(3) / arb(2)) * c_iv * a_iv * dx_du) / (a_iv * x_iv)
        dF_du = -(dS_dx * dx_du + dS_dc * dc_du)
        tail_du = s38 * (arb(4) / arb(3)) * (arb(1) / (arb(3) - u0 - v_iv)) * c_M * muM_iv
        corner_rhs_iv = arb(3) / (arb(4) * (arb(3) - u0) * (arb(3) - u0 - v_iv))
        if dF_du - tail_du - corner_rhs_iv > c_corner_target:
            return 1
        if depth >= 14:
            fail(f"Corner 1D failed on [{v_lo}, {v_hi}]")
        vm = (v_lo + v_hi) / arb(2)
        return cert_corner_1d(v_lo, vm, depth + 1) + cert_corner_1d(vm, v_hi, depth + 1)

    def cert_2d(a_lo: arb, a_hi: arb, p_lo: arb, p_hi: arb, mode: str, depth: int = 0) -> int:
        a_iv = arb((a_lo + a_hi) / arb(2), (a_hi - a_lo) / arb(2))
        p_iv = arb((p_lo + p_hi) / arb(2), (p_hi - p_lo) / arb(2))
        if mode in ("mid", "near0"):
            u_iv = arb(1) - (a_iv / arb(2)) * (arb(2) * p_iv).cos()
            if u_iv < u0:
                return 1
        c6 = (arb(6) * p_iv).cos()
        s6 = (arb(6) * p_iv).sin()
        _, dS_dc, d2S_dc2, _ = eval_poly_2d_c(C_S, Nx, Nc, a_iv, c6)
        muM_iv = eval_poly_2d_c(C_M, Nx, Nc, a_iv, c6)[0]
        w_iv = [arb(1) + a_iv * (arb(2) * p_iv + arb(r) * two_pi_3).cos() for r in range(3)]
        if mode == "mid":
            dF = arb(6) * s6 * dS_dc
            g_m = arb(2) * a_iv * (arb(2) * p_iv + pi_val / arb(3)).sin() / (arb(3) - w_iv[2])
            tail = s38 * (arb(4) / arb(3)) * g_m * c_M * muM_iv
            if dF - tail > arb(1) / arb(1000):
                return 1
        elif mode == "near0":
            d2F = arb(36) * c6 * dS_dc - arb(36) * s6 * s6 * d2S_dc2
            muMm1_iv = eval_poly_2d_c(C_Mm1, Nx, Nc, a_iv, c6)[0]
            g_list = [
                arb(2) * a_iv * abs((arb(2) * p_iv + arb(r) * two_pi_3).sin()) / (arb(3) - w_iv[r])
                for r in range(3)
            ]
            g_phi = g_list[0].max(g_list[1]).max(g_list[2])
            tail = s83 * (
                arb(2) * c_M * muM_iv
                + g_phi * g_phi * c_M * (arb(M) * (muMm1_iv - muM_iv) + arb(2) * muM_iv)
            )
            if d2F - tail > arb(1) / arb(100):
                return 1
        elif mode == "near6":
            d2F = arb(36) * c6 * dS_dc - arb(36) * s6 * s6 * d2S_dc2
            d0_iv = (arb(3) - w_iv[0]).min(arb(3) - w_iv[1]).min(arb(3) - w_iv[2])
            fac = (arb(2) / d0_iv - arb(1)).max(arb(0))
            tail = s83 * arb(2) * fac * c_M * muM_iv
            if d2F + tail < arb(-1) / arb(100):
                return 1
        else:
            fail(f"Unknown mode {mode}")

        if depth >= 16:
            fail(f"Zone {mode} failed on a=[{a_lo},{a_hi}], p=[{p_lo},{p_hi}]")
        if (a_hi - a_lo) >= arb(2) * (p_hi - p_lo):
            am = (a_lo + a_hi) / arb(2)
            return cert_2d(a_lo, am, p_lo, p_hi, mode, depth + 1) + cert_2d(am, a_hi, p_lo, p_hi, mode, depth + 1)
        else:
            pm = (p_lo + p_hi) / arb(2)
            return cert_2d(a_lo, a_hi, p_lo, pm, mode, depth + 1) + cert_2d(a_lo, a_hi, pm, p_hi, mode, depth + 1)

    n_corner = cert_corner_1d(arb(0), v_max)
    n_A = cert_2d(arb(1), arb(2), arb(0), p1, "near0")
    n_B = cert_2d(arb(1), arb(2), p1, p2, "mid")
    n_C = cert_2d(arb(1), arb(2), p2, p_end, "near6")
    print(f"A4: Theorem 2 certified on alpha in [1,2] x phi in [0,pi/6]: "
          f"Corner1D={n_corner}, ZoneA={n_A}, ZoneB={n_B}, ZoneC={n_C}, Total={n_corner+n_A+n_B+n_C} leaves OK")
    return C_S, C_M, Nx, Nc, c_M


# ---------------------------------------------------------------------------
# Part B: Supplementary exact consistency checks (not premises of the proof)
# ---------------------------------------------------------------------------

def verify_part_b(C_S: list, C_M: list, Nx: int, Nc: int, c_M: arb) -> None:
    s3 = arb(3).sqrt()
    s83 = (arb(8) / arb(3)).sqrt()
    tol = arb(1) / (arb(10) ** 35)

    # B1: Single-tetrahedron S=1/2 (16x16 real/complex Hermitian) exact HP-free SOS lower bound check!
    # In S^z basis, S^x = (1/2)[[0,1],[1,0]], S^y = (1/2)[[0,-i],[i,0]], S^z = (1/2)[[1,0],[0,-1]].
    # Represent 16x16 Hermitian matrices as pairs (Re, Im) of arb matrices.
    def mat_mul_c(A, B):
        n = len(A[0])
        Ar, Ai = A
        Br, Bi = B
        Cr = [[arb(0)] * n for _ in range(n)]
        Ci = [[arb(0)] * n for _ in range(n)]
        for i in range(n):
            for k in range(n):
                ark, aik = Ar[i][k], Ai[i][k]
                if ark == arb(0) and aik == arb(0):
                    continue
                for j in range(n):
                    Cr[i][j] += ark * Br[k][j] - aik * Bi[k][j]
                    Ci[i][j] += ark * Bi[k][j] + aik * Br[k][j]
        return (Cr, Ci)

    def kron_c(A, B):
        na = len(A[0])
        nb = len(B[0])
        n = na * nb
        Ar, Ai = A
        Br, Bi = B
        Cr = [[arb(0)] * n for _ in range(n)]
        Ci = [[arb(0)] * n for _ in range(n)]
        for ia in range(na):
            for ja in range(na):
                for ib in range(nb):
                    for jb in range(nb):
                        Cr[ia * nb + ib][ja * nb + jb] = Ar[ia][ja] * Br[ib][jb] - Ai[ia][ja] * Bi[ib][jb]
                        Ci[ia * nb + ib][ja * nb + jb] = Ar[ia][ja] * Bi[ib][jb] + Ai[ia][ja] * Br[ib][jb]
        return (Cr, Ci)

    half = arb(1) / arb(2)
    I2 = ([[arb(1), arb(0)], [arb(0), arb(1)]], [[arb(0), arb(0)], [arb(0), arb(0)]])
    sx = ([[arb(0), half], [half, arb(0)]], [[arb(0), arb(0)], [arb(0), arb(0)]])
    sy = ([[arb(0), arb(0)], [arb(0), arb(0)]], [[arb(0), -half], [half, arb(0)]])
    sz = ([[half, arb(0)], [arb(0), -half]], [[arb(0), arb(0)], [arb(0), arb(0)]])

    def site_op(op, idx: int):
        res = op if idx == 0 else I2
        for k in range(1, 4):
            res = kron_c(res, op if k == idx else I2)
        return res

    Sx = [site_op(sx, k) for k in range(4)]
    Sy = [site_op(sy, k) for k in range(4)]
    Sz = [site_op(sz, k) for k in range(4)]

    gamma_map = {
        (0, 1): (arb(1), arb(0)), (2, 3): (arb(1), arb(0)),
        (0, 2): (-half, s3 * half), (1, 3): (-half, s3 * half),
        (0, 3): (-half, -s3 * half), (1, 2): (-half, -s3 * half),
    }

    for ja_num, ja_den in [(1, 2), (1, 1)]:
        ja = arb(ja_num) / arb(ja_den)
        e_cl = -(arb(2) + ja) / arb(2)
        abs_ecl = -e_cl
        jpm = (arb(2) + ja) / arb(12)
        jpp = (arb(4) - ja) / arb(12)
        # Build Q_tet (8x8) and M = Q_tet - e_cl I_8
        Q = [[arb(0)] * 8 for _ in range(8)]
        for (n, m), (rg, ig) in gamma_map.items():
            blk = [
                [arb(-2) * jpm + arb(2) * jpp * rg, arb(-2) * jpp * ig],
                [arb(-2) * jpp * ig, arb(-2) * jpm - arb(2) * jpp * rg],
            ]
            for a in range(2):
                for c_idx in range(2):
                    Q[2 * n + a][2 * m + c_idx] = blk[a][c_idx]
                    Q[2 * m + c_idx][2 * n + a] = blk[a][c_idx]
        # Build H_tet = sum_{n<m} sum_{a,c} Q_{2n+a, 2m+c} S_n^a S_m^c
        # and H_tet_pos = H_tet - (e_cl / 2) * sum_n ((S_n^x)^2 + (S_n^y)^2)
        #               = H_tet - 2*e_cl*S(S+1) + (|e_cl|/2) * sum_n (S_n^z)^2
        # (On a single tetrahedron, each site is in 1 tet, so (1/2) v^T M v = H_tet + (|e_cl|/2) sum (Sx^2+Sy^2).)
        Hr = [[arb(0)] * 16 for _ in range(16)]
        Hi = [[arb(0)] * 16 for _ in range(16)]
        S_xy = [[Sx[n], Sy[n]] for n in range(4)]
        for n in range(4):
            for m in range(n + 1, 4):
                for a in range(2):
                    for c_idx in range(2):
                        coef = Q[2 * n + a][2 * m + c_idx]
                        pr, pi_ = mat_mul_c(S_xy[n][a], S_xy[m][c_idx])
                        for r in range(16):
                            for col in range(16):
                                Hr[r][col] += coef * pr[r][col]
                                Hi[r][col] += coef * pi_[r][col]
        # Add (|e_cl|/2) * sum_n (Sx^2 + Sy^2) = 2 * |e_cl| * S(S+1) - (|e_cl|/2) sum_n Sz^2,
        # then add ANOTHER (|e_cl|/2) sum_n Sz^2 to form Z_n^2 + sum Y_alpha^2 where Z_n = sqrt(|e_cl|/2) S_n^z!
        # Wait: on a single tetrahedron with Z_n = sqrt(|e_cl|/2) S_n^z:
        #   sum_n Z_n^2 + (1/2) v^T M v = H_tet + 2 |e_cl| S(S+1) I  (exact!)
        # Here S(S+1) = 3/4, so 2 |e_cl| S(S+1) = (3/2) |e_cl|!
        shift = (arb(3) / arb(2)) * abs_ecl
        Hpos_r = [[Hr[r][c_idx] + (shift if r == c_idx else arb(0)) for c_idx in range(16)] for r in range(16)]
        Hpos_i = [[Hi[r][c_idx] for c_idx in range(16)] for r in range(16)]

        # Construct explicit W (6x8) with W^T W = M from the exact orthogonal eigenbasis in A1!
        # Norm of each vector in eig_basis was 2, so divide by 2 to normalize!
        lam_a = ja.sqrt() / arb(2)
        lam_b = ((arb(8) + ja) / arb(3)).sqrt() / arb(2)
        s3_2 = s3 / arb(2)
        W = [
            [lam_a * v for v in [arb(0), arb(1), arb(0), arb(1), arb(0), arb(-1), arb(0), arb(-1)]],
            [lam_a * v for v in [-s3_2, -half, s3_2, half, -s3_2, -half, s3_2, half]],
            [lam_a * v for v in [s3_2, -half, -s3_2, half, -s3_2, half, s3_2, -half]],
            [lam_b * v for v in [arb(1), arb(0), arb(1), arb(0), arb(-1), arb(0), arb(-1), arb(0)]],
            [lam_b * v for v in [-half, s3_2, half, -s3_2, -half, s3_2, half, -s3_2]],
            [lam_b * v for v in [-half, -s3_2, half, s3_2, half, s3_2, -half, -s3_2]],
        ]
        # Verify W^T W == Q - e_cl I_8
        for r in range(8):
            for c_idx in range(8):
                wt = sum(W[k][r] * W[k][c_idx] for k in range(6))
                target = Q[r][c_idx] - (e_cl if r == c_idx else arb(0))
                check(abs(wt - target) < tol, "W^T W == M")

        # Build Y_alpha = (1/sqrt(2)) sum_k W_{alpha, k} v_k, and Z_n = sqrt(|e_cl|/2) S_n^z
        inv_s2 = arb(1) / arb(2).sqrt()
        s_ecl2 = (abs_ecl / arb(2)).sqrt()
        Y_ops = []
        for alpha_idx in range(6):
            Yr = [[arb(0)] * 16 for _ in range(16)]
            Yi = [[arb(0)] * 16 for _ in range(16)]
            for n in range(4):
                for a in range(2):
                    coef = inv_s2 * W[alpha_idx][2 * n + a]
                    op_r, op_i = S_xy[n][a]
                    for r in range(16):
                        for c_idx in range(16):
                            Yr[r][c_idx] += coef * op_r[r][c_idx]
                            Yi[r][c_idx] += coef * op_i[r][c_idx]
            Y_ops.append((Yr, Yi))

        # Check sum_n Z_n^2 + sum_alpha Y_alpha^2 == Hpos!
        sum_r = [[arb(0)] * 16 for _ in range(16)]
        sum_i = [[arb(0)] * 16 for _ in range(16)]
        for n in range(4):
            zr, zi = mat_mul_c(Sz[n], Sz[n])
            for r in range(16):
                for c_idx in range(16):
                    sum_r[r][c_idx] += (abs_ecl / arb(2)) * zr[r][c_idx]
                    sum_i[r][c_idx] += (abs_ecl / arb(2)) * zi[r][c_idx]
        for Yop in Y_ops:
            yr, yi = mat_mul_c(Yop, Yop)
            for r in range(16):
                for c_idx in range(16):
                    sum_r[r][c_idx] += yr[r][c_idx]
                    sum_i[r][c_idx] += yi[r][c_idx]
        for r in range(16):
            for c_idx in range(16):
                check(abs(sum_r[r][c_idx] - Hpos_r[r][c_idx]) < tol, "single-tet SOS identity Re")
                check(abs(sum_i[r][c_idx] - Hpos_i[r][c_idx]) < tol, "single-tet SOS identity Im")

        # Test HP-free SOS commutator bound with K_{n, alpha} = (1/4) W_{alpha, 2n+1} / ||W|| (norm <= 1)!
        # Exact operator residual = sum_n (Z_n - i sum_a K_{na} Y_a)^dag (Z_n - i sum_a K_{na} Y_a)
        # + sum_{a,b} (I - K^T K)_{ab} Y_a Y_b == Hpos - sum_{n,a} K_{na} (i [Z_n, Y_a])!
        # Take K = (1/3) * P_perp^T W^T (where P_perp picks y-components at phi=0); check ||K||_op <= 1 via Tr(K K^T) <= 1?
        # Here sum_{n, a} K_{n, a}^2 = (1/9) sum_{n} (W^T W)_{2n+1, 2n+1} = (4/9) |e_cl| <= 4/9 * 3/2 = 2/3 < 1!
        # So ||K||_F^2 < 1 => ||K||_op < 1 strictly!
        K_mat = [[W[a][2 * n + 1] / arb(3) for a in range(6)] for n in range(4)]
        frob_sq = sum(K_mat[n][a] * K_mat[n][a] for n in range(4) for a in range(6))
        check(frob_sq < arb(1), "||K||_F < 1 => ||K||_op < 1")

        # Compute LHS_rem = Hpos - sum_{n,a} K_{n,a} (i [Z_n, Y_a])
        # Note i [S_n^z, S_n^y] = +S_n^x, i [S_n^z, S_n^x] = -S_n^y!
        rem_r = [[Hpos_r[r][c_idx] for c_idx in range(16)] for r in range(16)]
        rem_i = [[Hpos_i[r][c_idx] for c_idx in range(16)] for r in range(16)]
        for n in range(4):
            cx = arb(0)
            cy = arb(0)
            for a in range(6):
                # i [sqrt(|e_cl|/2) S_n^z, (1/sqrt(2)) (W_{a,2n} S_n^x + W_{a,2n+1} S_n^y)]
                # = (sqrt(|e_cl|)/2) (W_{a,2n+1} S_n^x - W_{a,2n} S_n^y)
                cx += K_mat[n][a] * (abs_ecl.sqrt() / arb(2)) * W[a][2 * n + 1]
                cy -= K_mat[n][a] * (abs_ecl.sqrt() / arb(2)) * W[a][2 * n]
            for r in range(16):
                for c_idx in range(16):
                    rem_r[r][c_idx] -= cx * Sx[n][0][r][c_idx] + cy * Sy[n][0][r][c_idx]
                    rem_i[r][c_idx] -= cx * Sx[n][1][r][c_idx] + cy * Sy[n][1][r][c_idx]
        # Verify strict positive definiteness of rem via exact complex Cholesky L L^\dagger = rem!
        # (Here ||K||_op < 1 and Hpos has strictly positive lowest eigenvalue on single tet!)
        # Actually check rem + 10^{-30} I or direct Cholesky on rem:
        Lr = [[arb(0)] * 16 for _ in range(16)]
        Li = [[arb(0)] * 16 for _ in range(16)]
        for i in range(16):
            for j in range(i + 1):
                sr = rem_r[i][j]
                si = rem_i[i][j]
                for k in range(j):
                    # subtract L[i][k] * conj(L[j][k])
                    sr -= Lr[i][k] * Lr[j][k] + Li[i][k] * Li[j][k]
                    si -= Li[i][k] * Lr[j][k] - Lr[i][k] * Li[j][k]
                if i == j:
                    check(sr > arb(0), f"Cholesky pivot {i} > 0 at j_a={ja_num}/{ja_den}")
                    Lr[i][i] = sr.sqrt()
                else:
                    Lr[i][j] = sr / Lr[j][j]
                    Li[i][j] = si / Lr[j][j]
    print("B1: Exact 16x16 S=1/2 single-tetrahedron SOS and HP-free commutator lower bound OK")

    # B2: Exact Holstein-Primakoff operator identities on C^{2S+1} for S = 1/2, 1, 3/2, 2
    for two_S in [1, 2, 3, 4]:
        dim = two_S + 1
        S_val = arb(two_S) / arb(2)
        # Basis |n>, n = 0..2S: S^par = S - n;
        # L_+ |n> = sqrt(n*(2S - n + 1)) |n - 1>, L_- = L_+^T
        # S^perp = (L_+ + L_-)/2, S^z = (L_+ - L_-)/(2i)
        Sp_r = [[S_val - arb(n) if r == n else arb(0) for n in range(dim)] for r in range(dim)]
        Sq_r = [[arb(0)] * dim for _ in range(dim)]
        Sz_i = [[arb(0)] * dim for _ in range(dim)]  # S^z is purely imaginary in this basis!
        for n in range(1, dim):
            elem = (arb(n) * arb(two_S - n + 1)).sqrt() / arb(2)
            Sq_r[n - 1][n] = elem
            Sq_r[n][n - 1] = elem
            # (L_+ - L_-)/(2i) = -i*(L_+ - L_-)/2 -> imaginary part is -(L_+ - L_-)/2
            Sz_i[n - 1][n] = -elem
            Sz_i[n][n - 1] = elem
        # Check [S^perp, S^z] = i S^par (i.e. i * (Sq_r * Sz_i - Sz_i * Sq_r) = i S^par => Sq_r*Sz_i - Sz_i*Sq_r == Sp_r)
        # and (S^par)^2 + (S^perp)^2 + (S^z)^2 = S(S+1) I (note (i Sz_i)^2 = -Sz_i^2)!
        for r in range(dim):
            for c_idx in range(dim):
                comm = sum(Sq_r[r][k] * Sz_i[k][c_idx] - Sz_i[r][k] * Sq_r[k][c_idx] for k in range(dim))
                check(abs(comm - Sp_r[r][c_idx]) < tol, f"HP [S^perp, S^z] = i S^par at 2S={two_S}")
                cas = sum(
                    Sp_r[r][k] * Sp_r[k][c_idx] + Sq_r[r][k] * Sq_r[k][c_idx] - Sz_i[r][k] * Sz_i[k][c_idx]
                    for k in range(dim)
                )
                target = S_val * (S_val + arb(1)) if r == c_idx else arb(0)
                check(abs(cas - target) < tol, f"HP Casimir at 2S={two_S}")
    print("B2: Exact truncated Holstein-Primakoff algebra on C^{2S+1} for S=1/2,1,3/2,2 OK")

    # B3: Certified enclosures of Delta E(0; j_a) and Delta E(pi/6; j_a) at j_a = 1/2 and j_a = 1
    # Using exact 0 <= sum_{m>M} a_m mu_m <= c_M * mu_M, so F = sqrt(8/3) - S_M - tail with tail in [0, sqrt(8/3)*c_M*mu_M]!
    for label, ja_num, ja_den in [("1/2", 1, 2), ("1", 1, 1)]:
        ja = arb(ja_num) / arb(ja_den)
        alpha = (arb(4) - ja) / (arb(2) + ja)
        pref = (arb(2) + ja) / arb(2)
        for ph_lbl, c_val in [("0", arb(1)), ("pi/6", arb(-1))]:
            S_val = eval_poly_2d_c(C_S, Nx, Nc, alpha, c_val)[0]
            muM = eval_poly_2d_c(C_M, Nx, Nc, alpha, c_val)[0]
            tail_iv = arb(s83 * c_M * muM / arb(2), s83 * c_M * muM / arb(2))
            F_iv = s83 - S_val - tail_iv
            dE_iv = pref * (F_iv - arb(1))
            print(f"B3: j_a={label}, phi={ph_lbl:4s}: Delta E in [{dE_iv.lower().str(7)}, {dE_iv.upper().str(7)}]")


def main() -> None:
    if len(sys.argv) != 1:
        sys.stderr.write("NOT VERIFIED: verify.py takes no arguments\n")
        sys.exit(2)
    ctx.prec = 192
    verify_step_a1()
    verify_step_a2()
    C_S, C_M, Nx, Nc, c_M = verify_steps_a3_a4()
    verify_part_b(C_S, C_M, Nx, Nc, c_M)
    print("VERIFIED")


if __name__ == "__main__":
    main()
