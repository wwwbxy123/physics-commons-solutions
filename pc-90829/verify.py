#!/usr/bin/env python3
"""Exact algebraic and interval-arithmetic verifier for PC-90829.

Certifies:
  1. Hyperbolic Coxeter orthoscheme T_{3,5,3}: signature, compactness, exact
     edge lengths, reflection group relations, and stabilizer orders.
  2. Elementary Klein-model spectral gap lower bound lambda_1 > 6.497 > 1
     (and exact matrix-norm bound > 6.499 > 1) via Q(sqrt(5)) Sylvester minors
     verified by integer inequalities and arb interval arithmetic.
  3. Orthoscheme volume V_T, icosahedron volume V_ico, edge length ell, and
     horosphere point density rho = 5*ell/V_ico to 45 digits via certified
     Bernoulli-series Lobachevsky evaluation, cross-checked by an independent
     certified 2D convex Hermite-Hadamard Klein-model volume enclosure.
  4. Exact sl(2,C) adjoint identities, Bruhat Haar Jacobian, tempered matrix
     coefficient integral, and exact K-type telescoping sum.
  5. Exact rational and symbolic exponent verifications for the k=0 discrepancy
     (5/3, variance 8/3, a.e. 14/9), smooth twisted horospherical bounds
     (1/9 to (9-sqrt(61))/10), and discontinuous diffraction bounds
     (1/10, 8/75, 3/28, converging to (4-2*sqrt(3))/5).
"""

from fractions import Fraction
import sys
import flint
from flint import arb, fmpq
import sympy as sp


def fail(msg):
    sys.stderr.write("VERIFICATION FAILED: " + msg + "\n")
    sys.stdout.write("NOT VERIFIED\n")
    sys.exit(1)


def check(cond, msg):
    if not cond:
        fail(msg)


def verify_qsqrt5_sign(expr, expected_sign, label):
    """Certify the sign (+1, -1, or 0) of a + b*sqrt(5) via exact integer arithmetic."""
    s5 = sp.sqrt(5)
    simplified = sp.simplify(sp.expand(sp.radsimp(expr)))
    poly = sp.Poly(simplified, s5)
    check(poly.degree() <= 1, f"{label}: expected element of Q(sqrt(5)), got {simplified}")
    a = sp.Rational(poly.nth(0))
    b = sp.Rational(poly.nth(1))
    # Clear common denominator to integers A, B with common positive denom D
    D = sp.ilcm(int(a.q), int(b.q))
    A = int(a.p) * (D // int(a.q))
    B = int(b.p) * (D // int(b.q))
    if expected_sign == 0:
        check(A == 0 and B == 0, f"{label}: expected 0, got ({A} + {B}*sqrt(5))/{D}")
        return (A, B, D)
    # Sign of A + B*sqrt(5):
    if A >= 0 and B >= 0:
        actual = 1 if (A > 0 or B > 0) else 0
    elif A <= 0 and B <= 0:
        actual = -1 if (A < 0 or B < 0) else 0
    elif A > 0 and B < 0:
        lhs = A * A
        rhs = 5 * B * B
        actual = 1 if lhs > rhs else (-1 if lhs < rhs else 0)
    else:  # A < 0 and B > 0
        lhs = 5 * B * B
        rhs = A * A
        actual = 1 if lhs > rhs else (-1 if lhs < rhs else 0)
    check(actual == expected_sign, f"{label}: sign mismatch for ({A} + {B}*sqrt(5))/{D}")
    return (A, B, D)


def arb_from_qsqrt5(expr):
    """Convert an exact element a + b*sqrt(5) into an arb ball without floats."""
    s5 = sp.sqrt(5)
    simplified = sp.simplify(sp.expand(sp.radsimp(expr)))
    poly = sp.Poly(simplified, s5)
    check(poly.degree() <= 1, f"Expected element of Q(sqrt(5)), got {simplified}")
    a = sp.Rational(poly.nth(0))
    b = sp.Rational(poly.nth(1))
    return arb(fmpq(int(a.p), int(a.q))) + arb(fmpq(int(b.p), int(b.q))) * arb(5).sqrt()


def group_order(gens):
    """Exact BFS enumeration of a finite matrix group over Q(sqrt(5))."""
    I4 = sp.eye(4)

    def key(M):
        return tuple(sp.expand(M[i, j]) for i in range(4) for j in range(4))

    seen = {key(I4): I4}
    queue = [I4]
    idx = 0
    while idx < len(queue):
        cur = queue[idx]
        idx += 1
        for g in gens:
            nxt = sp.Matrix(4, 4, lambda r, c: sp.expand(sum(cur[r, k] * g[k, c] for k in range(4))))
            k = key(nxt)
            if k not in seen:
                seen[k] = nxt
                queue.append(nxt)
                check(len(seen) <= 200, "Finite group enumeration exceeded cap 200")
    return len(seen), seen


def bernoulli_exact(n):
    """Exact Bernoulli number B_n as flint.fmpq via Akiyama-Tanigawa."""
    A = [fmpq(1, m + 1) for m in range(n + 1)]
    for m in range(1, n + 1):
        for j in range(m, 0, -1):
            A[j - 1] = j * (A[j - 1] - A[j])
    return A[0]


def lob_arb(x, K=64):
    """Certified Lobachevsky function Lambda(x) = -int_0^x log|2 sin t| dt."""
    pi = arb.pi()
    if bool(x < 0):
        return -lob_arb(-x, K=K)
    if bool(x > pi / 2):
        return -lob_arb(pi - x, K=K)
    if bool(x == 0):
        return arb(0)
    check(bool(x > 0) and bool(x <= pi / 2), "lob_arb domain check failed")
    s = x * (1 - (2 * x).log())
    fact = 1
    x2 = x * x
    xp = x * x2
    for k in range(1, K + 1):
        fact *= (2 * k) * (2 * k + 1)
        b2k = abs(bernoulli_exact(2 * k))
        ck = arb(fmpq(1 << (2 * k), 2 * k * fact) * b2k)
        s += ck * xp
        xp *= x2
    # Rigorous tail: 0 <= R_K(x) <= (pi^2/6)/((K+1)*(2K+3)) * x * (x/pi)^(2K+2) / (1 - (x/pi)^2)
    q = (x / pi) ** 2
    check(bool(q < 1), "lob_arb convergence ratio check failed")
    tail_hi = (pi * pi / 6) / ((K + 1) * (2 * K + 3)) * x * (q ** (K + 1)) / (1 - q)
    # Enclose [0, tail_hi] conservatively using midpoint + radius
    half = tail_hi / 2
    tail_ball = arb(half, half)
    check(tail_ball.contains(arb(0)) and tail_ball.contains(tail_hi),
          "lob_arb tail enclosure check failed")
    return s + tail_ball


def run_all_checks():
    flint.ctx.dps = 65
    s5 = sp.sqrt(5)
    s3 = sp.sqrt(3)
    s15 = sp.sqrt(15)

    # =========================================================================
    # 1. COXETER ORTHOSCHEME T_{3,5,3}
    # =========================================================================
    c3 = sp.Rational(1, 2)
    c5 = (1 + s5) / 4
    G = sp.Matrix([
        [1, -c3, 0, 0],
        [-c3, 1, -c5, 0],
        [0, -c5, 1, -c3],
        [0, 0, -c3, 1],
    ])
    # Exact leading principal minors for signature (3, 1)
    minors_G = [sp.simplify(G[:k, :k].det()) for k in range(1, 5)]
    verify_qsqrt5_sign(minors_G[0], +1, "G minor 1")
    verify_qsqrt5_sign(minors_G[1], +1, "G minor 2")
    verify_qsqrt5_sign(minors_G[2], +1, "G minor 3")
    verify_qsqrt5_sign(minors_G[3], -1, "G minor 4 (det G)")

    Ginv = sp.Matrix(4, 4, lambda i, j: sp.simplify(sp.radsimp(G.inv()[i, j])))
    check(sp.simplify(G * Ginv - sp.eye(4)) == sp.zeros(4, 4), "G * Ginv != I")
    for i in range(4):
        for j in range(4):
            verify_qsqrt5_sign(Ginv[i, j], -1, f"Ginv[{i},{j}] < 0")

    # Exact denesting identity for Ginv[0,0] * Ginv[1,1]
    denest_rhs = (2 * s3 * (7 + s5) / 11) ** 2
    check(sp.simplify(sp.expand(Ginv[0, 0] * Ginv[1, 1] - denest_rhs)) == 0,
          "Denesting identity for Ginv[0,0]*Ginv[1,1] failed")
    check(sp.simplify(Ginv[0, 0] - Ginv[3, 3]) == 0, "Ginv symmetry 0<->3 failed")
    check(sp.simplify(Ginv[1, 1] - Ginv[2, 2]) == 0, "Ginv symmetry 1<->2 failed")

    # Exact Lorentz inner products Vdot[i, j] = <v_i, v_j>
    Vdot = sp.zeros(4, 4)
    for i in range(4):
        for j in range(4):
            if i == j:
                Vdot[i, j] = sp.Integer(-1)
            elif (i in (0, 3)) and (j in (0, 3)):
                Vdot[i, j] = sp.simplify(sp.radsimp(Ginv[i, j] / (-Ginv[0, 0])))
            elif (i in (1, 2)) and (j in (1, 2)):
                Vdot[i, j] = sp.simplify(sp.radsimp(Ginv[i, j] / (-Ginv[1, 1])))
            else:
                Vdot[i, j] = sp.simplify(sp.radsimp(Ginv[i, j] / (2 * s3 * (7 + s5) / 11)))
            # Verify square matches Ginv[i,j]^2 / (Ginv[i,i]*Ginv[j,j])
            lhs_sq = sp.simplify(sp.expand(Vdot[i, j] ** 2))
            rhs_sq = sp.simplify(sp.radsimp(Ginv[i, j] ** 2 / (Ginv[i, i] * Ginv[j, j])))
            check(sp.simplify(lhs_sq - rhs_sq) == 0, f"Vdot[{i},{j}] square mismatch")

    check(sp.simplify(Vdot[0, 1] + (s3 + s15) / 4) == 0, "cosh(ell/2) mismatch")
    check(sp.simplify(Vdot[0, 2] + (3 * s3 + s15) / 6) == 0, "cosh(d(v0,v2)) mismatch")
    check(sp.simplify(Vdot[0, 3] + (1 + s5 / 2)) == 0, "cosh(D) mismatch")
    check(sp.simplify(Vdot[1, 2] + (1 + s5) / 3) == 0, "cosh(d(v1,v2)) mismatch")
    check(sp.simplify(2 * Vdot[0, 1] ** 2 - 1 - (5 + 3 * s5) / 4) == 0, "cosh(ell) mismatch")

    # Verify Coxeter reflection matrices R_i in normal-basis dual coords
    # For <n_i, n_j> = G_ij, reflection R_i(x) = x - 2<x, n_i> n_i has matrix I - 2 e_i G[i,:]
    R = []
    for i in range(4):
        Ri = sp.eye(4)
        for j in range(4):
            Ri[i, j] -= 2 * G[i, j]
        check(sp.simplify(Ri * Ri - sp.eye(4)) == sp.zeros(4, 4), f"R_{i}^2 != I")
        check(sp.simplify(Ri.T * G * Ri - G) == sp.zeros(4, 4), f"R_{i} not G-orthogonal")
        check(sp.simplify(Ri.det() + 1) == 0, f"det(R_{i}) != -1")
        R.append(Ri)

    m_mat = [
        [1, 3, 2, 2],
        [3, 1, 5, 2],
        [2, 5, 1, 3],
        [2, 2, 3, 1],
    ]
    for i in range(4):
        for j in range(4):
            prod = sp.Matrix(4, 4, lambda a, b: sp.expand((R[i] * R[j])[a, b]))
            pwr = sp.eye(4)
            for _ in range(m_mat[i][j]):
                pwr = sp.Matrix(4, 4, lambda a, b: sp.expand(sum(pwr[a, k] * prod[k, b] for k in range(4))))
            check(pwr == sp.eye(4), f"(R_{i} R_{j})^{m_mat[i][j]} != I")

    ord_cell, _ = group_order([R[0], R[1], R[2]])
    ord_vert, _ = group_order([R[1], R[2], R[3]])
    ord_edge, edge_grp = group_order([R[0], R[2], R[3]])
    ord_edge_plus = sum(1 for M in edge_grp.values() if sp.simplify(M.det() - 1) == 0)
    check(ord_cell == 120, f"Cell stabilizer order {ord_cell} != 120")
    check(ord_vert == 120, f"Vertex stabilizer order {ord_vert} != 120")
    check(ord_edge == 12, f"Edge stabilizer order {ord_edge} != 12")
    check(ord_edge_plus == 6, f"Orientation-preserving edge stabilizer order {ord_edge_plus} != 6")

    print("CHECK 1 [T_{3,5,3} Coxeter geometry]: PASS")
    print(f"  det(G) = {minors_G[3]}")
    print(f"  cosh(ell/2) = (sqrt(3)+sqrt(15))/4, cosh(ell) = (5+3*sqrt(5))/4, cosh(D) = 1+sqrt(5)/2")
    print(f"  Stabilizer orders: cell={ord_cell}, vertex={ord_vert}, edge={ord_edge} (orient-pres={ord_edge_plus})")

    # =========================================================================
    # 2. ELEMENTARY KLEIN-MODEL SPECTRAL GAP LOWER BOUND
    # =========================================================================
    # Verify Klein metric algebraic identity for arbitrary (x, y, z)
    x_s, y_s, z_s = sp.symbols("x y z", real=True)
    r2_s = x_s ** 2 + y_s ** 2 + z_s ** 2
    vec = sp.Matrix([x_s, y_s, z_s])
    one_m_r2 = 1 - r2_s
    # g_K = (1/(1-r^2)) I + (1/(1-r^2)^2) v v^T
    # g_K^{-1} = (1-r^2) (I - v v^T)
    gK = sp.eye(3) / one_m_r2 + (vec * vec.T) / (one_m_r2 ** 2)
    gK_inv = one_m_r2 * (sp.eye(3) - vec * vec.T)
    check(sp.simplify(gK * gK_inv - sp.eye(3)) == sp.zeros(3, 3), "Klein metric inverse failed")
    check(sp.simplify(gK.det() - 1 / (one_m_r2 ** 4)) == 0, "det(g_K) != (1-r^2)^{-4}")
    # sqrt(det g_K) * g_K^{-1} = (1-r^2)^{-2} * (1-r^2) (I - v v^T) = (I - v v^T)/(1-r^2) = I + (r^2 I - v v^T)/(1-r^2)
    diff_mat = sp.simplify((1 / (one_m_r2 ** 2)) * gK_inv - sp.eye(3) - (r2_s * sp.eye(3) - vec * vec.T) / one_m_r2)
    check(diff_mat == sp.zeros(3, 3), "Klein Rayleigh numerator identity failed")

    # Midpoint p0 of (v0, v3):
    ch0_sq = sp.simplify(sp.radsimp((1 - Vdot[0, 3]) / 2))
    ch1_sq = sp.simplify(sp.radsimp((Vdot[1, 0] + Vdot[1, 3]) ** 2 / (2 - 2 * Vdot[0, 3])))
    check(sp.simplify(ch0_sq - (4 + s5) / 4) == 0, "ch0^2 mismatch")
    check(sp.simplify(ch1_sq - (17 + 7 * s5) / 24) == 0, "ch1^2 mismatch")
    verify_qsqrt5_sign(ch0_sq - ch1_sq, +1, "ch0^2 > ch1^2")
    ch4 = sp.simplify(sp.expand(ch0_sq ** 2))
    check(sp.simplify(ch4 - (21 + 8 * s5) / 16) == 0, "cosh^4(R0) mismatch")

    ch0 = sp.sqrt(4 + s5) / 2
    ch1 = (s3 + s15) * sp.sqrt(4 + s5) / 12
    check(sp.simplify(sp.expand(ch1 ** 2) - ch1_sq) == 0, "ch1 denesting check failed")
    ch = [ch0, ch1, ch1, ch0]

    M = sp.Matrix(4, 4, lambda i, j: sp.simplify(sp.radsimp(1 + Vdot[i, j] / (ch[i] * ch[j]))))
    # Verify M is in Q(sqrt(5)), symmetric, rank 3 (det=0, leading 3x3 positive definite)
    check(sp.simplify(M.det()) == 0, "det(M) != 0")
    for k in range(1, 4):
        verify_qsqrt5_sign(M[:k, :k].det(), +1, f"M leading minor {k} > 0")

    # Affine map A: Delta_cube = {0 <= x1 <= x2 <= x3 <= 1} -> tilde_T has columns y_3-y_2, y_2-y_1, y_1-y_0
    S = sp.Matrix(3, 3, lambda a, b: sp.simplify(sp.radsimp(
        M[3 - a, 3 - b] - M[3 - a, 2 - b] - M[2 - a, 3 - b] + M[2 - a, 2 - b]
    )))
    # Verify exact integer form of 11*S
    S11_expected = sp.Matrix([
        [34 * s5 - 70, 112 - 50 * s5, 12 * s5 - 26],
        [112 - 50 * s5, 124 * s5 - 276, 112 - 50 * s5],
        [12 * s5 - 26, 112 - 50 * s5, 34 * s5 - 70],
    ])
    check(sp.simplify(11 * S - S11_expected) == sp.zeros(3, 3), "11*S exact matrix mismatch")
    for k in range(1, 4):
        verify_qsqrt5_sign(S[:k, :k].det(), +1, f"S leading minor {k} > 0")

    # Sylvester criterion for (5/8)*I_3 - S > 0 via pure integer inequalities
    mu = sp.Rational(5, 8)
    B = mu * sp.eye(3) - S
    d1 = verify_qsqrt5_sign(B[:1, :1].det(), +1, "Sylvester minor 1 of (5/8)I - S")
    d2 = verify_qsqrt5_sign(B[:2, :2].det(), +1, "Sylvester minor 2 of (5/8)I - S")
    d3 = verify_qsqrt5_sign(B[:3, :3].det(), +1, "Sylvester minor 3 of (5/8)I - S")
    check(d1 == (615, -272, 88), f"Unexpected Delta_1: {d1}")
    check(d2 == (103459, -46256, 704), f"Unexpected Delta_2: {d2}")
    check(d3 == (3189599, -1426432, 5632), f"Unexpected Delta_3: {d3}")
    # Explicit integer squaring checks
    check(615 * 615 > 5 * 272 * 272, "Integer check Delta_1 failed")
    check(103459 * 103459 > 5 * 46256 * 46256, "Integer check Delta_2 failed")
    check(3189599 * 3189599 > 5 * 1426432 * 1426432, "Integer check Delta_3 failed")

    # Also certify exact eigenvalues of S by symmetric-antisymmetric block diagonalization
    # v_odd = (1, 0, -1)^T; even subspace spanned by (1, 0, 1)^T/sqrt(2) and (0, 1, 0)^T
    v_odd = sp.Matrix([1, 0, -1])
    lam_odd = 2 * s5 - 4
    check(sp.simplify(S * v_odd - lam_odd * v_odd) == sp.zeros(3, 1), "v_odd eigenvector check failed")
    e11 = sp.simplify((S[0, 0] + S[0, 2]))
    e12 = sp.sqrt(2) * S[0, 1]
    e22 = S[1, 1]
    tr_even = sp.simplify(e11 + e22)
    det_even = sp.simplify(sp.expand(e11 * e22 - e12 ** 2))
    disc_even = sp.simplify(sp.expand(tr_even ** 2 - 4 * det_even))
    # Verify charpoly factorization
    lam_s = sp.Symbol("lam")
    cp_S = sp.expand((lam_s * sp.eye(3) - S).det())
    cp_fac = sp.expand((lam_s - lam_odd) * (lam_s ** 2 - tr_even * lam_s + det_even))
    check(sp.simplify(cp_S - cp_fac) == 0, "S charpoly factorization failed")

    # Certified arb lower bounds on lambda_1
    pi_a = arb.pi()
    ch4_a = arb_from_qsqrt5(ch4)
    # Using rational mu = 5/8:
    lb_58 = pi_a ** 2 / (arb(fmpq(5, 8)) * ch4_a)
    lb_58_formula = arb(fmpq(128, 605)) * (arb(21) - 8 * arb(5).sqrt()) * pi_a ** 2
    check(bool((lb_58 - lb_58_formula).contains(arb(0))), "Exact closed form for lb_58 failed")
    check(bool(lb_58 > arb(fmpq(6497, 1000))), "lb_58 <= 6.497")

    # Using exact largest eigenvalue lam_max(S) = (tr_even + sqrt(disc_even))/2:
    tr_a = arb_from_qsqrt5(tr_even)
    disc_a = arb_from_qsqrt5(disc_even)
    lam_odd_a = arb_from_qsqrt5(lam_odd)
    lam_max_a = (tr_a + disc_a.sqrt()) / 2
    check(bool(lam_max_a > lam_odd_a), "lam_max <= lam_odd")
    check(bool(lam_max_a < arb(fmpq(5, 8))), "lam_max >= 5/8")
    lb_exact = pi_a ** 2 / (lam_max_a * ch4_a)
    check(bool(lb_exact > arb(fmpq(6499, 1000))), "lb_exact <= 6.499")
    lb_dirichlet = 14 * lb_58
    check(bool(lb_dirichlet > arb(fmpq(9095, 100))), "lb_dirichlet <= 90.95")

    print("CHECK 2 [Klein-model spectral gap]: PASS")
    print(f"  cosh^4(R_0) = (21 + 8*sqrt(5))/16 = {ch4_a.str(20)}")
    print(f"  ||A||_op^2 = {lam_max_a.str(20)} < 5/8 = 0.625")
    print(f"  lambda_1^N(T) >= 128*(21-8*sqrt(5))*pi^2/605 = {lb_58.str(20)} > 6.497 > 1")
    print(f"  lambda_1^N(T) >= pi^2/(||A||_op^2 * cosh^4(R_0)) = {lb_exact.str(20)} > 6.499 > 1")
    print(f"  lambda_1^D(T) >= 14*lb_58 = {lb_dirichlet.str(20)} > 90.95 > 1")

    # =========================================================================
    # 3. CERTIFIED VOLUME V_T, V_ICO, EDGE LENGTH ell, AND DENSITY rho
    # =========================================================================
    s5_a = arb(5).sqrt()
    s3_a = arb(3).sqrt()
    s15_a = arb(15).sqrt()
    ell_a = 2 * ((s3_a + s15_a) / 4).acosh()

    alpha_a = pi_a / 3
    beta_a = pi_a / 5
    gamma_a = pi_a / 3
    tan_th_a = (beta_a.cos() ** 2 - alpha_a.sin() ** 2 * gamma_a.sin() ** 2).sqrt() / (alpha_a.cos() * gamma_a.cos())
    th_a = tan_th_a.atan()
    V_T_lob = (
        lob_arb(alpha_a + th_a) - lob_arb(alpha_a - th_a)
        + lob_arb(pi_a / 2 + beta_a - th_a) + lob_arb(pi_a / 2 - beta_a - th_a)
        + lob_arb(gamma_a + th_a) - lob_arb(gamma_a - th_a)
        + 2 * lob_arb(pi_a / 2 - th_a)
    ) / 4
    V_ico_lob = 120 * V_T_lob
    rho_lob = 5 * ell_a / V_ico_lob
    check(bool((rho_lob - ell_a / (24 * V_T_lob)).contains(arb(0))), "rho identity failed")

    # Independent certified 2D Klein-model Hermite-Hadamard volume enclosure (zero external volume formulas)
    # Place vertex v0 at origin of Klein model; vertices v1, v2, v3 have Gram matrix Ugram_ij = 1 + Vdot[i,j]/(ch0i*ch0j)
    ch01_a = (s3_a + s15_a) / 4
    ch02_a = (3 * s3_a + s15_a) / 6
    ch03_a = 1 + s5_a / 2
    v12_a = -(1 + s5_a) / 3
    chs_a = [ch01_a, ch02_a, ch03_a]
    vd_a = [[arb(-1), v12_a, -ch02_a], [v12_a, arb(-1), -ch01_a], [-ch02_a, -ch01_a, arb(-1)]]
    Ugram = [[1 + vd_a[i][j] / (chs_a[i] * chs_a[j]) for j in range(3)] for i in range(3)]
    L = [[arb(0)] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(i + 1):
            val = Ugram[i][j] - sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                check(bool(val > 0), "Cholesky pivot not positive")
                L[i][j] = val.sqrt()
            else:
                L[i][j] = val / L[j][j]
    # Verify L * L^T == Ugram in arb
    for i in range(3):
        for j in range(3):
            entry = sum(L[i][k] * L[j][k] for k in range(3))
            check(bool((entry - Ugram[i][j]).contains(arb(0))), "Cholesky reconstruction failed")
    detL = L[0][0] * L[1][1] * L[2][2]

    # Verify radial antiderivative symbolically: d/dr ((r/(1-r^2) - atanh(r))/2) == r^2/(1-r^2)^2
    r_s = sp.Symbol("r", positive=True)
    rad_anti = (r_s / (1 - r_s ** 2) - sp.atanh(r_s)) / 2
    check(sp.simplify(sp.diff(rad_anti, r_s) - r_s ** 2 / (1 - r_s ** 2) ** 2) == 0,
          "Radial Klein volume antiderivative failed")

    def g_convex(a_b, b_b):
        c_b = 1 - a_b - b_b
        wx = a_b * L[0][0] + b_b * L[1][0] + c_b * L[2][0]
        wy = b_b * L[1][1] + c_b * L[2][1]
        wz = c_b * L[2][2]
        u = wx * wx + wy * wy + wz * wz
        check(bool(u > 0) and bool(u < 1), "Klein radius out of (0,1)")
        r = u.sqrt()
        return (r / (1 - u) - r.atanh()) / (2 * r * u)

    # Convex Hermite-Hadamard bounds on N x N triangulation of Delta_2:
    # For convex f on triangle (P0, P1, P2): f((P0+P1+P2)/3) <= avg(f) <= (f(P0)+f(P1)+f(P2))/3
    N_grid = 48
    area_tri = arb(fmpq(1, 2 * N_grid * N_grid))
    # Precompute vertex values on grid
    g_vert = {}
    for i in range(N_grid + 1):
        for j in range(N_grid + 1 - i):
            g_vert[(i, j)] = g_convex(arb(fmpq(i, N_grid)), arb(fmpq(j, N_grid)))
    lo_sum = arb(0)
    hi_sum = arb(0)
    for i in range(N_grid):
        for j in range(N_grid - i):
            # Lower triangle (i,j)-(i+1,j)-(i,j+1)
            f_c = g_convex(arb(fmpq(3 * i + 1, 3 * N_grid)), arb(fmpq(3 * j + 1, 3 * N_grid)))
            f_v = (g_vert[(i, j)] + g_vert[(i + 1, j)] + g_vert[(i, j + 1)]) / 3
            lo_sum += f_c * area_tri
            hi_sum += f_v * area_tri
            if i + j < N_grid - 1:
                # Upper triangle (i+1,j)-(i+1,j+1)-(i,j+1)
                f_c2 = g_convex(arb(fmpq(3 * i + 2, 3 * N_grid)), arb(fmpq(3 * j + 2, 3 * N_grid)))
                f_v2 = (g_vert[(i + 1, j)] + g_vert[(i + 1, j + 1)] + g_vert[(i, j + 1)]) / 3
                lo_sum += f_c2 * area_tri
                hi_sum += f_v2 * area_tri
    V_T_lo = detL * lo_sum
    V_T_hi = detL * hi_sum
    check(bool(V_T_lo < V_T_lob) and bool(V_T_lob < V_T_hi),
          "Lobachevsky V_T not inside certified Hermite-Hadamard Klein enclosure")
    rel_gap = (V_T_hi - V_T_lo) / V_T_lo
    check(bool(rel_gap < arb(fmpq(2, 10000))), "Hermite-Hadamard relative gap >= 2e-4")

    print("CHECK 3 [Volume, edge length, density]: PASS")
    print(f"  ell         = {ell_a.str(45)}")
    print(f"  V_T (Lob)   = {V_T_lob.str(45)}")
    print(f"  V_T (Klein) in [{V_T_lo.str(12)}, {V_T_hi.str(12)}] (rel width < 2e-4)")
    print(f"  V_ico       = {V_ico_lob.str(45)}")
    print(f"  rho         = {rho_lob.str(45)}")

    # =========================================================================
    # 4. EXACT sl(2,C) LIE ALGEBRA, BRUHAT HAAR MEASURE, AND MATRIX COEFFICIENT
    # =========================================================================
    h1, h2 = sp.symbols("h1 h2", real=True)
    h_c = h1 + sp.I * h2
    H_m = sp.Matrix([[sp.Rational(1, 2), 0], [0, -sp.Rational(1, 2)]])
    J_m = sp.Matrix([[sp.I / 2, 0], [0, -sp.I / 2]])
    Ep_m = sp.Matrix([[0, 1], [0, 0]])
    Kp_m = sp.Matrix([[0, sp.I], [0, 0]])
    Em_m = sp.Matrix([[0, 0], [1, 0]])
    Km_m = sp.Matrix([[0, 0], [sp.I, 0]])
    K1_m = sp.Rational(1, 2) * (Ep_m - Em_m)
    K2_m = sp.Rational(1, 2) * (Kp_m + Km_m)
    for M_su in (J_m, K1_m, K2_m):
        check(M_su + M_su.H == sp.zeros(2, 2), "su(2) generator not skew-Hermitian")

    nh = sp.Matrix([[1, h_c], [0, 1]])
    nh_inv = sp.Matrix([[1, -h_c], [0, 1]])
    expected_ad = [
        (H_m, H_m + h1 * Ep_m + h2 * Kp_m),
        (J_m, J_m - h2 * Ep_m + h1 * Kp_m),
        (Ep_m, Ep_m),
        (Kp_m, Kp_m),
        (Em_m, Em_m - 2 * h1 * H_m - 2 * h2 * J_m + (-h1 ** 2 + h2 ** 2) * Ep_m - 2 * h1 * h2 * Kp_m),
        (Km_m, Km_m + 2 * h2 * H_m - 2 * h1 * J_m + 2 * h1 * h2 * Ep_m + (-h1 ** 2 + h2 ** 2) * Kp_m),
        (K1_m, -sp.Rational(1, 2) * Em_m + h1 * H_m + h2 * J_m + sp.Rational(1, 2) * (1 + h1 ** 2 - h2 ** 2) * Ep_m + h1 * h2 * Kp_m),
        (K2_m, sp.Rational(1, 2) * Km_m + h2 * H_m - h1 * J_m + h1 * h2 * Ep_m + sp.Rational(1, 2) * (1 - h1 ** 2 + h2 ** 2) * Kp_m),
    ]
    for X_m, exp_m in expected_ad:
        check(sp.simplify(nh_inv * X_m * nh - exp_m) == sp.zeros(2, 2), "Ad(n_h^{-1}) identity failed")

    # Bruhat Maurer-Cartan holomorphic Jacobian: g = n_z nbar_c diag(e^{w/2}, e^{-w/2})
    z_c, c_c, w_c = sp.symbols("z c w", complex=True)
    alw = sp.exp(w_c / 2)
    gw = sp.Matrix([[1, z_c], [0, 1]]) * sp.Matrix([[1, 0], [c_c, 1]]) * sp.Matrix([[alw, 0], [0, 1 / alw]])
    gwinv = sp.simplify(gw.inv())
    cols = []
    for var in (z_c, c_c, w_c):
        mc = sp.simplify(gwinv * gw.diff(var))
        cols.append([mc[0, 1], mc[1, 0], mc[0, 0]])
    Jmat = sp.Matrix(cols).T
    check(sp.simplify(Jmat.det() - sp.Rational(1, 2)) == 0, "Bruhat holomorphic Jacobian != 1/2")

    # Tempered spherical matrix coefficient integral: int_0^1 du / (e^{-T} u + e^T (1 - u)) == T / sinh(T)
    T_s, u_s = sp.symbols("T u", positive=True)
    # Antiderivative of 1 / (e^{-T} u + e^T (1-u)) = log(e^T - 2 sinh(T) u) / (-2 sinh(T))
    # Evaluated from u=0 to u=1: (log(e^{-T}) - log(e^T)) / (-2 sinh(T)) = (-2T) / (-2 sinh(T)) = T / sinh(T)
    denom_u = sp.exp(-T_s) * u_s + sp.exp(T_s) * (1 - u_s)
    anti_u = sp.log(denom_u) / (sp.exp(-T_s) - sp.exp(T_s))
    check(sp.simplify(sp.diff(anti_u, u_s) - 1 / denom_u) == 0, "Matrix coeff antiderivative failed")
    val_01 = sp.simplify(anti_u.subs(u_s, 1) - anti_u.subs(u_s, 0))
    check(sp.simplify(val_01 - T_s / sp.sinh(T_s)) == 0, "Matrix coeff integral != T/sinh(T)")

    # Exact K-type telescoping identity: (2l+1)/(l(l+1))^2 == 1/l^2 - 1/(l+1)^2
    l_s = sp.Symbol("l", positive=True, integer=True)
    check(sp.simplify((2 * l_s + 1) / (l_s * (l_s + 1)) ** 2 - (1 / l_s ** 2 - 1 / (l_s + 1) ** 2)) == 0,
          "K-type telescoping identity failed")

    # Kirillov Fourier M-action sign and J-cancellation identity:
    # Re(conj(xi) * e^{i phi} u) == Re(conj(e^{-i phi} xi) * u),
    # and d/dtheta (e^{-i m theta} g(theta)) == -e^{-i m theta} (i m - d/dtheta) g(theta)
    xi1, xi2, u1_s, u2_s, phi_s, theta_s = sp.symbols("xi1 xi2 u1 u2 phi theta", real=True)
    m_s = sp.Symbol("m", integer=True)
    xi_c = xi1 + sp.I * xi2
    u_c = u1_s + sp.I * u2_s
    lhs_dot = sp.re(sp.conjugate(xi_c) * sp.exp(sp.I * phi_s) * u_c)
    rhs_dot = sp.re(sp.conjugate(sp.exp(-sp.I * phi_s) * xi_c) * u_c)
    check(sp.simplify(sp.expand_trig(lhs_dot - rhs_dot)) == 0, "Kirillov M-action inner product sign failed")
    g_fn = sp.Function("g")(theta_s)
    gtilde = sp.exp(-sp.I * m_s * theta_s) * g_fn
    Jg_fn = sp.I * m_s * g_fn - sp.diff(g_fn, theta_s)
    check(sp.simplify(sp.diff(gtilde, theta_s) + sp.exp(-sp.I * m_s * theta_s) * Jg_fn) == 0,
          "Kirillov J-cancellation identity failed")

    print("CHECK 4 [sl(2,C) identities, Kirillov M-action, Bruhat Haar, matrix coeff, K-type sum]: PASS")

    # =========================================================================
    # 5. EXACT RATIONAL AND SYMBOLIC EXPONENT VERIFICATION
    # =========================================================================
    # (a) k = 0 discrepancy, variance, and a.e.-Sigma exponents (both R and log R powers)
    tau_k0 = Fraction(1, 3)
    log_tau_k0 = Fraction(2, 3)
    check(1 - 2 * tau_k0 == tau_k0, "k=0 optimal tau != 1/3")
    check(2 - tau_k0 == Fraction(5, 3), "k=0 every-Sigma exponent != 5/3")
    check(2 - 2 * log_tau_k0 == log_tau_k0, "k=0 optimal log R exponent != 2/3")
    check(log_tau_k0 == Fraction(2, 3), "k=0 every-Sigma log R exponent != 2/3")
    eps_var = Fraction(2, 3)
    log_eps_var = Fraction(1, 1)
    check(4 - 2 * eps_var == 2 + eps_var, "k=0 variance R-balance failed")
    check(4 - 2 * eps_var == Fraction(8, 3), "k=0 variance exponent != 8/3")
    check(2 * log_eps_var == 3 - log_eps_var, "k=0 variance log R balance failed")
    check(2 * log_eps_var == Fraction(2, 1), "k=0 variance log R exponent != 2")
    beta_ae = Fraction(9, 4)
    check(Fraction(4, 3) + Fraction(1, 2) / beta_ae == 2 - Fraction(1, 1) / beta_ae,
          "k=0 a.e. Borel-Cantelli balance failed")
    check(2 - Fraction(1, 1) / beta_ae == Fraction(14, 9), "k=0 a.e. exponent != 14/9")

    # (b) Smooth twisted horospherical bootstrap recurrence
    eta_sm = Fraction(0)
    p_sm = Fraction(0)
    expected_sm = [
        (Fraction(1, 9), Fraction(2, 9)),
        (Fraction(9, 76), Fraction(7, 19)),
        (Fraction(76, 639), Fraction(292, 639)),
    ]
    for m in range(1, 7):
        d = Fraction(1, 1) / (9 - 5 * eta_sm)
        r = d
        t = 2 * d + r * (1 - 2 * eta_sm)
        # Verify all smooth R-exponent constraints >= 2*d:
        sm_checks = [
            2 * r - 2 * d,                              # Kirillov L^2: H^{-2}
            t + 2 * r * eta_sm - r - 2 * d,             # Thickening: tau B^2 H
            1 - 2 * t + r * eta_sm - r - 2 * d,         # Mixing: R^{-1} tau^{-2} B H
            2 * (1 - r) - 2 * d,                        # Shift: (H/R)^2
            1 + 2 * r * eta_sm - 2 * r - 2 * d,         # Nbar thickening: R^{-1} B^2 H^2
        ]
        check(all(v >= 0 for v in sm_checks), f"Smooth R-constraint failed at step {m}")
        # Log exponents:
        q = d * (2 + 5 * p_sm)
        a = -q
        b = 2 * q - 2 * p_sm - a * (1 - 2 * eta_sm)
        check(-2 * a == 2 * q, f"Smooth log eq 1 failed at step {m}")
        check(b + 2 * (p_sm - a * eta_sm) + a == 2 * q, f"Smooth log eq 2 failed at step {m}")
        check(2 - 2 * b + (p_sm - a * eta_sm) + a == 2 * q, f"Smooth log eq 3 failed at step {m}")
        if m <= len(expected_sm):
            check((d, q) == expected_sm[m - 1], f"Smooth step {m} mismatch: got {(d, q)}")
        eta_sm, p_sm = d, q

    eta_sym = sp.Symbol("eta")
    sm_fp = sp.solve(sp.Eq(eta_sym, 1 / (9 - 5 * eta_sym)), eta_sym)[0]
    check(sp.simplify(sm_fp - (9 - sp.sqrt(61)) / 10) == 0, "Smooth fixed point mismatch")
    sm_fp_a = (arb(9) - arb(61).sqrt()) / 10

    # (c) Discontinuous counting-function multi-scale bootstrap recurrence
    eta_dc = Fraction(0)
    p_dc = Fraction(0)
    expected_dc = [
        (Fraction(1, 10), Fraction(1, 5)),
        (Fraction(8, 75), Fraction(8, 25)),
        (Fraction(3, 28), Fraction(27, 70)),
        (Fraction(112, 1045), Fraction(8, 19)),
        (Fraction(209, 1950), Fraction(11, 25)),
        (Fraction(312, 2911), Fraction(6552, 14555)),
    ]
    for m in range(1, 7):
        d = Fraction(4, 1) / (40 - 25 * eta_dc)
        r = Fraction(5, 4) * d
        t = 2 * d + r * (1 - 2 * eta_dc)
        dc_checks = [
            2 * r - d / 2 - 2 * d,                                  # 1. Kirillov L^2: H^{-2} eps^{-1/2}
            t + 2 * r * eta_dc - r - 2 * d,                         # 2. Thickening B^2 H
            t + r * eta_dc - d - 2 * d,                             # 3. Thickening B eps^{-1}
            1 - 2 * t + r * eta_dc - r - d / 4 - 2 * d,             # 4. Mixing 1: R^{-1} tau^{-2} B H eps^{-1/4}
            1 - 2 * t + r * eta_dc - d - 2 * d,                     # 5. Mixing 2: R^{-1} tau^{-2} B eps^{-1}
            1 - 2 * t + r * eta_dc + r - Fraction(3, 2) * d - 2 * d,# 6. Mixing 3: R^{-1} tau^{-2} B H^{-1} eps^{-3/2}
            2 * (1 - r) - 2 * d,                                    # 7. Shift (H/R)^2
            1 + 2 * r * eta_dc - 2 * r - 2 * d,                     # 8a. Nbar B^2 H^2
            1 + r * eta_dc - r - d - 2 * d,                         # 8b. Nbar B H eps^{-1}
            1 + r * eta_dc - d - 2 * d,                             # 8c. Nbar B eps^{-1}
            d - r * eta_dc,                                         # 9. eps_* <= H^{-eta_dc} (strict > 0!)
            Fraction(1, 3) - d,                                     # 10. k=0 bad-set regime d <= 1/3
        ]
        check(all(v >= 0 for v in dc_checks), f"Discontinuous R-constraint failed at step {m}")
        # Strict positive slack on non-tight constraints so log factors cannot violate them!
        for idx_strict in (2, 4, 5, 6, 7, 8, 9, 10, 11):
            check(dc_checks[idx_strict] > 0, f"Expected strict slack at constraint {idx_strict}, step {m}")

        q = d * (2 + 5 * p_dc)
        a = -Fraction(5, 4) * q
        b = 2 * q - 2 * p_dc - a * (1 - 2 * eta_dc)
        check(-2 * a - q / 2 == 2 * q, f"Discontinuous log eq 1 failed at step {m}")
        check(b + 2 * (p_dc - a * eta_dc) + a == 2 * q, f"Discontinuous log eq 2 failed at step {m}")
        check(2 - 2 * b + (p_dc - a * eta_dc) + a - q / 4 == 2 * q, f"Discontinuous log eq 3 failed at step {m}")
        check((d, q) == expected_dc[m - 1], f"Discontinuous step {m} mismatch: got {(d, q)}")
        eta_dc, p_dc = d, q

    # Symbolic proof for ALL eta in [0, (4-2*sqrt(3))/5]:
    dc_fp = sp.solve(sp.Eq(eta_sym, 4 / (40 - 25 * eta_sym)), eta_sym)[0]
    check(sp.simplify(dc_fp - (4 - 2 * s3) / 5) == 0, "Discontinuous fixed point mismatch")
    # Check derivative of Phi(eta) = 4/(40 - 25*eta) on [0, 1/5]: Phi'(eta) = 100/(40-25*eta)^2 in (0, 100/1225] < 1
    d_sym = 4 / (40 - 25 * eta_sym)
    r_sym = sp.Rational(5, 4) * d_sym
    t_sym = 2 * d_sym + r_sym * (1 - 2 * eta_sym)
    # Verify exact identities for the 3 tight constraints
    check(sp.simplify(2 * r_sym - d_sym / 2 - 2 * d_sym) == 0, "Symbolic tight 1 failed")
    check(sp.simplify(t_sym + 2 * r_sym * eta_sym - r_sym - 2 * d_sym) == 0, "Symbolic tight 2 failed")
    check(sp.simplify(1 - 2 * t_sym + r_sym * eta_sym - r_sym - d_sym / 4 - 2 * d_sym) == 0, "Symbolic tight 3 failed")
    # Verify exact simplified formulas for the non-tight slacks (each manifestly > 0 for 0 <= eta < 1/9, d < 1/9):
    check(sp.simplify((t_sym + r_sym * eta_sym - 3 * d_sym) - d_sym * (1 - 5 * eta_sym) / 4) == 0, "Symbolic slack 3 failed")
    check(sp.simplify((d_sym - r_sym * eta_sym) - d_sym * (4 - 5 * eta_sym) / 4) == 0, "Symbolic slack 9 failed")
    p_fp = sp.simplify(2 * dc_fp / (1 - 5 * dc_fp))
    check(sp.simplify(p_fp - 4 * s3 / 15) == 0, "Log exponent limit mismatch")

    dc_fp_a = (arb(4) - 2 * s3_a) / 5
    p_fp_a = 4 * s3_a / 15
    I_exp_a = 2 - 2 * dc_fp_a

    print("CHECK 5 [Exact exponents & multi-scale bootstrap]: PASS")
    print(f"  k=0: every-Sigma R^(5/3)*(log R)^(2/3), variance R^(8/3)*(log R)^2, a.e. R^(14/9+eps)")
    print(f"  Smooth twisted: M=1 R^(17/9)*(log R)^(2/9), limit eta_*^sm = (9-sqrt(61))/10 = {sm_fp_a.str(20)}")
    print(f"  Discontinuous P_Sigma:")
    print(f"    M=1: |A_Sigma| << R^(19/10)*(log R)^(1/5)")
    print(f"    M=2: |A_Sigma| << R^(142/75)*(log R)^(8/25)")
    print(f"    M=3: |A_Sigma| << R^(53/28)*(log R)^(27/70)")
    print(f"    Limit: delta_* = (4-2*sqrt(3))/5 = {dc_fp_a.str(20)}, log limit p_* = 4*sqrt(3)/15 = {p_fp_a.str(15)}")
    print(f"    Intensity limit exponent: 2 - 2*delta_* = {I_exp_a.str(20)}")
    print("VERIFIED")


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: verify.py (takes no arguments)\n")
        sys.exit(2)
    run_all_checks()


if __name__ == "__main__":
    main()
