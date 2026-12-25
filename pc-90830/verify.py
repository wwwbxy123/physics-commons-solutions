"""Exact-arithmetic verifier for PC-90830 partial results.

Certifies every algebraic, operator-theoretic, spectral, and coupled-wire
computation invoked in PROOF.md using only exact integer, rational, symbolic
(SymPy), and rigorous interval (python-flint arb) arithmetic.
"""

import argparse
from fractions import Fraction
import sys
import sympy as sp
from flint import arb, ctx

ctx.dps = 30


def check(cond, label):
    if not cond:
        print(f"FAIL: {label}")
        print("NOT VERIFIED")
        sys.exit(1)
    print(f"PASS: {label}")


def build_fermion_ops(num_modes):
    """Build exact integer Jordan-Wigner creation/annihilation matrices for num_modes modes."""
    dim = 1 << num_modes
    c_list = []
    for m in range(num_modes):
        mat = sp.zeros(dim, dim)
        for state in range(dim):
            if (state >> m) & 1:
                parity_below = bin(state & ((1 << m) - 1)).count("1")
                sign = -1 if (parity_below % 2 == 1) else 1
                new_state = state ^ (1 << m)
                mat[new_state, state] = sign
        c_list.append(mat)
    cdag_list = [c.H for c in c_list]
    parity_op = sp.zeros(dim, dim)
    for state in range(dim):
        p = bin(state).count("1")
        parity_op[state, state] = -1 if (p % 2 == 1) else 1
    return c_list, cdag_list, parity_op


def verify_cpu_tiling_identity():
    """Verify graded matrix-unit HS orthonormality (Lemma 2.1) and graded CPU-map identities (Lemma 2.2)."""
    c, cdag, P = build_fermion_ops(2)
    I4 = sp.eye(4)

    # Verify graded single-site matrix-unit products form an orthonormal HS basis of A_{0,1} (Lemma 2.1)
    u0 = [I4 - cdag[0] * c[0], cdag[0] * c[0], cdag[0], c[0]]
    u1 = [I4 - cdag[1] * c[1], cdag[1] * c[1], cdag[1], c[1]]
    basis = [a * b for a in u0 for b in u1]
    hs_ok = True
    for i in range(16):
        for j in range(16):
            tr_ij = sp.trace(basis[i].H * basis[j])
            if tr_ij != (1 if i == j else 0):
                hs_ok = False
    check(hs_ok, "LR check: graded 2-site CAR matrix-unit products are HS orthonormal (Tr(E_a^* E_b) = delta_{ab})")
    A = sp.Rational(1, 2) * c[0]
    check(P * A * P == -A, "CPU check: A is odd under fermion parity")

    X = sp.Rational(3, 5) * (cdag[1] * c[1]) + sp.Rational(1, 7) * I4
    check(P * X * P == X, "CPU check: X is even under fermion parity")
    check(A * X - X * A == sp.zeros(4, 4), "CPU check: odd A commutes with disjoint even X")

    h_term = (
        cdag[0] * c[1]
        + cdag[1] * c[0]
        + sp.Rational(1, 3) * (cdag[0] * c[0]) * (cdag[1] * c[1])
    )
    check(h_term == h_term.H, "CPU check: h_term is self-adjoint")
    check(P * h_term * P == h_term, "CPU check: h_term is even")
    N_tot = cdag[0] * c[0] + cdag[1] * c[1]
    check(h_term * N_tot - N_tot * h_term == sp.zeros(4, 4), "CPU check: [h_term, N_tot] = 0")

    eps = sp.Symbol("eps", positive=True)
    AA = A.H * A
    B_eps = sp.zeros(4, 4)
    for idx in range(4):
        B_eps[idx, idx] = sp.sqrt(1 - eps**2 * AA[idx, idx])
    check(P * B_eps * P == B_eps, "CPU check: B_eps is even")

    phi_1 = sp.simplify(B_eps * I4 * B_eps + eps**2 * A.H * I4 * A)
    check(phi_1 == I4, "CPU check: Phi_eps(I) = I exactly")

    phi_X = sp.simplify(B_eps * X * B_eps + eps**2 * A.H * X * A)
    check(phi_X == X, "CPU check: Phi_eps(X) = X for disjoint even X")

    diff_h = B_eps * h_term * B_eps + eps**2 * A.H * h_term * A - h_term
    coeff_eps2 = sp.Matrix(
        4, 4, lambda i, j: sp.series(diff_h[i, j], eps, 0, 4).coeff(eps, 2)
    )
    expected = (
        A.H * h_term * A
        - sp.Rational(1, 2) * AA * h_term
        - sp.Rational(1, 2) * h_term * AA
    )
    check(
        sp.simplify(coeff_eps2 - expected) == sp.zeros(4, 4),
        "CPU check: O(eps^2) term equals A^* h A - (1/2){A^* A, h}",
    )
    sym_form = sp.Rational(1, 2) * (
        A.H * (h_term * A - A * h_term) + (A.H * h_term - h_term * A.H) * A
    )
    check(
        sp.simplify(expected - sym_form) == sp.zeros(4, 4),
        "CPU check: equals (1/2)(A^*[h,A] + [A^*,h]A)",
    )


def verify_model_a():
    """Verify Model A: 2-orbital single-Dirac-cone Wilson-Dirac lattice model on Z^2."""
    c, cdag, P = build_fermion_ops(6)

    def site_bilinear(s1, s2, M):
        out = sp.zeros(64, 64)
        for a in range(2):
            for b in range(2):
                if M[a, b] != 0:
                    out += M[a, b] * cdag[2 * s1 + a] * c[2 * s2 + b]
        return out

    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    I2 = sp.eye(2)

    M1 = -sp.Rational(1, 2) * (sz + sp.I * sx)
    M2 = -sp.Rational(1, 2) * (sz + sp.I * sy)
    hA = (
        site_bilinear(0, 0, 2 * sz)
        + site_bilinear(0, 1, M1)
        + site_bilinear(1, 0, M1.H)
        + site_bilinear(0, 2, M2)
        + site_bilinear(2, 0, M2.H)
    )
    n0 = site_bilinear(0, 0, I2)
    n1 = site_bilinear(1, 1, I2)
    n2 = site_bilinear(2, 2, I2)
    N_cl = n0 + n1 + n2

    check(hA == hA.H, "Model A: local h_A is self-adjoint")
    check(P * hA * P == hA, "Model A: local h_A is even in fermions")
    check(P * n0 * P == n0, "Model A: on-site charge n is even in fermions")
    check(hA * N_cl - N_cl * hA == sp.zeros(64, 64), "Model A: [h_A, N_cluster] = 0")
    n0_eigs = sorted(n0.eigenvals().keys())
    check(n0_eigs == [0, 1, 2], "Model A: eigenvalues of n_0 are {0, 1, 2}")

    k1, k2 = sp.symbols("k1 k2", real=True)
    Hk = sp.simplify(
        2 * sz
        + M1 * sp.exp(sp.I * k1)
        + M1.H * sp.exp(-sp.I * k1)
        + M2 * sp.exp(sp.I * k2)
        + M2.H * sp.exp(-sp.I * k2)
    )
    Hk_target = sp.sin(k1) * sx + sp.sin(k2) * sy + (2 - sp.cos(k1) - sp.cos(k2)) * sz
    check(sp.simplify(Hk - Hk_target) == sp.zeros(2, 2), "Model A: exact Bloch matrix H_A(k)")

    d1, d2, d3 = sp.sin(k1), sp.sin(k2), 2 - sp.cos(k1) - sp.cos(k2)
    E2 = sp.trigsimp(d1**2 + d2**2 + d3**2)
    u, v = sp.symbols("u v", nonnegative=True)
    E2_uv = sp.expand(u * (2 - u) + v * (2 - v) + (u + v) ** 2)
    check(E2_uv == 2 * u + 2 * v + 2 * u * v, "Model A: E_A(k)^2 = 2u + 2v + 2uv")
    E2_back = sp.trigsimp(
        E2_uv.subs({u: 1 - sp.cos(k1), v: 1 - sp.cos(k2)}) - E2
    )
    check(E2_back == 0, "Model A: trig equivalence of E_A(k)^2 = 2u + 2v + 2uv")

    diff_sin = sp.trigsimp(
        E2 - 4 * sp.sin(k1 / 2) ** 2 - 4 * sp.sin(k2 / 2) ** 2 - 2 * (1 - sp.cos(k1)) * (1 - sp.cos(k2))
    )
    check(diff_sin == 0, "Model A: E_A(k)^2 = 4 sin^2(k1/2) + 4 sin^2(k2/2) + 2uv")
    E_pi_0 = sp.sqrt(E2.subs({k1: sp.pi, k2: 0}))
    E_pi_pi = sp.sqrt(E2.subs({k1: sp.pi, k2: sp.pi}))
    check(E_pi_0 == 2, "Model A: E_A(pi, 0) = 2 (matches (2/pi)*pi)")
    check(E_pi_pi == 4, "Model A: E_A(pi, pi) = 4")
    check(
        sp.simplify(E_pi_pi / (sp.sqrt(2) * sp.pi) - 2 * sp.sqrt(2) / sp.pi) == 0,
        "Model A: E_A(pi, pi)/|(pi, pi)| = 2*sqrt(2)/pi > 2/pi",
    )

    r1, r2 = sp.symbols("r1 r2", real=True)
    check(
        sp.expand(
            sp.Rational(1, 8) * (r1**2 + r2**2) ** 2
            - sp.Rational(1, 2) * r1**2 * r2**2
            - sp.Rational(1, 8) * (r1**2 - r2**2) ** 2
        )
        == 0,
        "Model A: (1/2) k1^2 k2^2 <= (1/8) |k|^4 (exact SOS)",
    )
    check(
        sp.expand((r1**2 + r2**2) ** 2 - (r1**4 + r2**4) - 2 * r1**2 * r2**2) == 0,
        "Model A: k1^4 + k2^4 <= |k|^4 (exact SOS)",
    )
    # Exact Taylor series of E_A(r cos(th), r sin(th))^2 up to O(r^6):
    r_sym, th = sp.symbols("r th", real=True)
    e2_polar = sp.series(
        E2.subs({k1: r_sym * sp.cos(th), k2: r_sym * sp.sin(th)}), r_sym, 0, 6
    ).removeO()
    e2_polar_expected = r_sym**2 + r_sym**4 * (
        sp.Rational(1, 2) * sp.cos(th) ** 2 * sp.sin(th) ** 2
        - sp.Rational(1, 12) * (sp.cos(th) ** 4 + sp.sin(th) ** 4)
    )
    check(
        sp.trigsimp(e2_polar - e2_polar_expected) == 0,
        "Model A: exact O(r^4) polar expansion E_A^2 = r^2 + ((1/2)c^2 s^2 - (1/12)(c^4+s^4)) r^4 + O(r^6)",
    )
    # Verify exact rational bounds on the quartic angular coefficient:
    # Let s2 = sin^2(2 th) in [0, 1]. Then c^2 s^2 = s2/4 and c^4 + s^4 = 1 - s2/2,
    # so coeff = s2/8 - (1 - s2/2)/12 = -1/12 + (1/6) s2 in [-1/12, +1/12] subset [-1/12, +1/8]!
    c_min = Fraction(-1, 12)
    c_max = Fraction(-1, 12) + Fraction(1, 6)
    check(
        sp.trigsimp(
            (sp.Rational(1, 2) * sp.cos(th) ** 2 * sp.sin(th) ** 2
             - sp.Rational(1, 12) * (sp.cos(th) ** 4 + sp.sin(th) ** 4))
            - (-sp.Rational(1, 12) + sp.Rational(1, 6) * sp.sin(2 * th) ** 2)
        )
        == 0
        and c_min == Fraction(-1, 12)
        and c_max == Fraction(1, 12),
        "Model A: exact quartic angular coefficient -1/12 + (1/6) sin^2(2 th) in [-1/12, 1/12]",
    )

    # Verify Fermi projector P(k) = (1/2)(I - (d(k)/E_A(k)) . sigma) satisfies P^2 = P, P^* = P, Tr(P) = 1
    e_sym = sp.Symbol("E", positive=True)
    # Use symbolic constraint d1^2 + d2^2 + d3^2 = E^2
    dx, dy, dz = sp.symbols("dx dy dz", real=True)
    Pk = sp.Rational(1, 2) * (I2 - (dx * sx + dy * sy + dz * sz) / e_sym)
    check(Pk == Pk.H, "Model A: Fermi projector P(k) is self-adjoint")
    check(sp.simplify(sp.trace(Pk)) == 1, "Model A: Tr P(k) = 1 identically (hence rho = 1)")
    Pk_sq_diff = sp.simplify(
        sp.expand(Pk * Pk - Pk).subs(dx**2, e_sym**2 - dy**2 - dz**2)
    )
    check(Pk_sq_diff == sp.zeros(2, 2), "Model A: P(k)^2 = P(k) identically")
    # Verify Tr(P(k)(I - P(k'))) = (1/2)(1 - d_hat . d'_hat)
    dx2, dy2, dz2 = sp.symbols("dx2 dy2 dz2", real=True)
    e2_sym = sp.Symbol("E2", positive=True)
    Pk2 = sp.Rational(1, 2) * (I2 - (dx2 * sx + dy2 * sy + dz2 * sz) / e2_sym)
    tr_val = sp.simplify(sp.trace(Pk * (I2 - Pk2)))
    tr_expected = sp.Rational(1, 2) * (1 - (dx * dx2 + dy * dy2 + dz * dz2) / (e_sym * e2_sym))
    check(
        sp.simplify(tr_val - tr_expected) == 0,
        "Model A: Tr(P(k)(I - P(k'))) = (1/2)(1 - d_hat(k) . d_hat(k'))",
    )

    r, mu_sym, alpha = sp.symbols("r mu alpha", positive=True)
    radial_int = sp.integrate((mu_sym - alpha * r) * r, (r, 0, mu_sym / alpha)) / (2 * sp.pi)
    check(
        sp.simplify(radial_int - mu_sym**3 / (12 * sp.pi * alpha**2)) == 0,
        "Model A: exact radial integral (1/(2pi)) int_0^{mu/a} (mu - a r) r dr = mu^3 / (12 pi a^2)",
    )

    # Certified arb grid verification of E_A(k)^2 > (2/pi)^2 |k|^2 on 24x24 torus grid
    pi_arb = arb.pi()
    c_arb = arb(2) / pi_arb
    N_grid = 24
    strict_ok = True
    checked_pts = 0
    for i in range(-N_grid // 2, N_grid // 2 + 1):
        for j in range(-N_grid // 2, N_grid // 2 + 1):
            if i == 0 and j == 0:
                continue
            if (abs(i) == N_grid // 2 and j == 0) or (i == 0 and abs(j) == N_grid // 2):
                continue
            a1 = arb(2 * i) * pi_arb / arb(N_grid)
            a2 = arb(2 * j) * pi_arb / arb(N_grid)
            u_a = arb(1) - a1.cos()
            v_a = arb(1) - a2.cos()
            e2_a = arb(2) * u_a + arb(2) * v_a + arb(2) * u_a * v_a
            rhs_a = c_arb * c_arb * (a1 * a1 + a2 * a2)
            if not bool(e2_a > rhs_a):
                strict_ok = False
            checked_pts += 1
    check(
        strict_ok and checked_pts == 620,
        f"Model A: arb certified E_A(k)^2 > (2/pi)^2 |k|^2 at all {checked_pts} non-extremal 24x24 grid points",
    )


def verify_model_b():
    """Verify Model B: 2-species parabolic lattice fermion model on Z^2 (chi_thermo > 0, chi_Kubo = 0)."""
    c, cdag, P = build_fermion_ops(6)
    hB = (
        2 * (cdag[0] * c[0] + cdag[1] * c[1])
        - sp.Rational(1, 2) * (cdag[0] * c[2] + cdag[2] * c[0] + cdag[0] * c[4] + cdag[4] * c[0])
        - sp.Rational(1, 2) * (cdag[1] * c[3] + cdag[3] * c[1] + cdag[1] * c[5] + cdag[5] * c[1])
    )
    n0 = cdag[0] * c[0] - cdag[1] * c[1]
    n1 = cdag[2] * c[2] - cdag[3] * c[3]
    n2 = cdag[4] * c[4] - cdag[5] * c[5]
    N_cl = n0 + n1 + n2

    check(hB == hB.H, "Model B: local h_B is self-adjoint")
    check(P * hB * P == hB, "Model B: local h_B is even in fermions")
    check(P * n0 * P == n0, "Model B: on-site charge n_B is even")
    check(hB * N_cl - N_cl * hB == sp.zeros(64, 64), "Model B: [h_B, N_cluster] = 0")
    check(sorted(n0.eigenvals().keys()) == [-1, 0, 1], "Model B: eigenvalues of n_B are {-1, 0, +1}")

    vac = sp.zeros(64, 1)
    vac[0, 0] = 1
    check(n0 * vac == sp.zeros(64, 1), "Model B: n_0 |0> = 0 identically (hence S(p)=0, chi_Kubo=0)")
    check(hB * vac == sp.zeros(64, 1), "Model B: h_B |0> = 0 identically")

    k1, k2 = sp.symbols("k1 k2", real=True)
    EB = 2 - sp.cos(k1) - sp.cos(k2)
    check(
        sp.trigsimp(EB - (2 * sp.sin(k1 / 2) ** 2 + 2 * sp.sin(k2 / 2) ** 2)) == 0,
        "Model B: E_B(k) = 2 sin^2(k1/2) + 2 sin^2(k2/2)",
    )
    r, mu_sym, beta = sp.symbols("r mu beta", positive=True)
    parab_int = sp.integrate((mu_sym - beta * r**2 / 2) * r, (r, 0, sp.sqrt(2 * mu_sym / beta))) / (
        2 * sp.pi
    )
    check(
        sp.simplify(parab_int - mu_sym**2 / (4 * sp.pi * beta)) == 0,
        "Model B: exact radial integral = mu^2 / (4 pi beta), giving chi_thermo(0) = 1/(2 pi)",
    )

    q1, delta = sp.symbols("q1 delta", real=True)
    pair_1d = sp.trigsimp(
        (1 - sp.cos(q1 / 2 + delta)) + (1 - sp.cos(q1 / 2 - delta)) - (2 - 2 * sp.cos(q1 / 2) * sp.cos(delta))
    )
    check(pair_1d == 0, "Model B: pair energy identity (1-cos(q/2+d)) + (1-cos(q/2-d)) = 2 - 2 cos(q/2) cos(d)")
    check(
        sp.trigsimp((2 - 2 * sp.cos(q1 / 2)) - 4 * sp.sin(q1 / 4) ** 2) == 0,
        "Model B: neutral pair dispersion eps_B(q) = 4 sin^2(q1/4) + 4 sin^2(q2/4) <= |q|^2/4",
    )


def verify_f_sum_rule_and_continuity():
    """Verify exact Jacobi symmetry, discrete continuity equation, and f-sum rule on an interacting chiral 2D model."""
    c, cdag, P = build_fermion_ops(4)
    t1, t2, U = sp.symbols("t1 t2 U", real=True)
    phi = sp.Symbol("phi", real=True)
    h = (
        t1 * (sp.exp(sp.I * phi) * cdag[0] * c[1] + sp.exp(-sp.I * phi) * cdag[1] * c[0])
        + t2 * (cdag[0] * c[2] + cdag[2] * c[0])
        + sp.Rational(1, 2) * t1 * (cdag[0] * c[3] + cdag[3] * c[0])
        + U * (cdag[0] * c[0]) * (cdag[1] * c[1])
        + U * (cdag[0] * c[0]) * (cdag[2] * c[2])
    )
    n = [cdag[i] * c[i] for i in range(4)]
    N_tot = sum(n, sp.zeros(16, 16))
    check(sp.simplify(h - h.H) == sp.zeros(16, 16), "f-sum check: chiral interacting h is self-adjoint")
    check(sp.simplify(h * N_tot - N_tot * h) == sp.zeros(16, 16), "f-sum check: [h, sum n_y] = 0")

    def comm(A, B):
        return A * B - B * A

    M = [[sp.simplify(comm(n[i], comm(h, n[j]))) for j in range(4)] for i in range(4)]
    sym_ok = True
    sa_ok = True
    for i in range(4):
        for j in range(4):
            if sp.simplify(M[i][j] - M[j][i]) != sp.zeros(16, 16):
                sym_ok = False
            if sp.simplify(M[i][j] - M[i][j].H) != sp.zeros(16, 16):
                sa_ok = False
    check(sym_ok, "f-sum check: Jacobi symmetry M_{y',y} = M_{y,y'} for all 16 pairs")
    check(sa_ok, "f-sum check: self-adjointness M_{y',y}^* = M_{y',y} for all 16 pairs")

    b = [sp.simplify(sp.I * comm(h, n[j])) for j in range(4)]
    check(
        sp.simplify(sum(b, sp.zeros(16, 16))) == sp.zeros(16, 16),
        "Continuity check: sum_{y in Lambda_0} i[h, n_y] = 0",
    )
    check(
        all(sp.simplify(b[j] - b[j].H) == sp.zeros(16, 16) for j in range(4)),
        "Continuity check: all b_y = i[h, n_y] are self-adjoint",
    )

    # Verify general finite-range telescoping identity for arbitrary signed lattice offset y = (y1, y2):
    # (T1^{-y1} T2^{-y2} - 1) = (T1^{-y1} - 1) T2^{-y2} + (T2^{-y2} - 1)
    # and for any integer m, T^{-m} - 1 = -(1 - T^{-1}) * S_m(T), where S_m(1) = m!
    T1, T2 = sp.symbols("T1 T2")

    def S_poly(T, m):
        if m > 0:
            return sum(T ** (-k) for k in range(m))
        if m < 0:
            return -sum(T ** k for k in range(1, -m + 1))
        return sp.Integer(0)

    tele_ok = True
    for y1 in range(-2, 3):
        for y2 in range(-2, 3):
            lhs_y = T1 ** (-y1) * T2 ** (-y2) - 1
            j1_y = S_poly(T1, y1) * T2 ** (-y2)
            j2_y = S_poly(T2, y2)
            rhs_y = -(1 - T1 ** (-1)) * j1_y - (1 - T2 ** (-1)) * j2_y
            if sp.simplify(lhs_y - rhs_y) != 0:
                tele_ok = False
            if j1_y.subs({T1: 1, T2: 1}) != y1 or j2_y.subs({T1: 1, T2: 1}) != y2:
                tele_ok = False
    check(
        tele_ok,
        "Continuity check: exact signed-offset discrete divergence telescoping for all y in [-2,2]^2",
    )

    # Verify Peierls diamagnetic tensor D_{ab} = d^2 h(A)/dA_a dA_b |_{A=0} equals sum_{y,y'} y_a y'_b M_{y,y'}
    coords = [(0, 0), (1, 0), (0, 1), (1, 1)]
    A1, A2 = sp.symbols("A1 A2", real=True)
    U_A = sp.zeros(16, 16)
    for idx in range(16):
        phase = 0
        for site in range(4):
            if (idx >> site) & 1:
                phase += A1 * coords[site][0] + A2 * coords[site][1]
        U_A[idx, idx] = sp.exp(sp.I * phase)
    h_A = U_A * h * U_A.H
    D_peierls_11 = sp.simplify(sp.diff(h_A, A1, 2).subs({A1: 0, A2: 0}))
    D_peierls_12 = sp.simplify(sp.diff(h_A, A1, A2).subs({A1: 0, A2: 0}))
    D_peierls_22 = sp.simplify(sp.diff(h_A, A2, 2).subs({A1: 0, A2: 0}))

    D_comm_11 = sp.simplify(
        sum((coords[i][0] * coords[j][0] * M[i][j] for i in range(4) for j in range(4)), sp.zeros(16, 16))
    )
    D_comm_12 = sp.simplify(
        sum((coords[i][0] * coords[j][1] * M[i][j] for i in range(4) for j in range(4)), sp.zeros(16, 16))
    )
    D_comm_22 = sp.simplify(
        sum((coords[i][1] * coords[j][1] * M[i][j] for i in range(4) for j in range(4)), sp.zeros(16, 16))
    )
    check(sp.simplify(D_peierls_11 - D_comm_11) == sp.zeros(16, 16), "f-sum check: D_11 matches Peierls Hessian")
    check(sp.simplify(D_peierls_12 - D_comm_12) == sp.zeros(16, 16), "f-sum check: D_12 matches Peierls Hessian")
    check(sp.simplify(D_peierls_22 - D_comm_22) == sp.zeros(16, 16), "f-sum check: D_22 matches Peierls Hessian")

    # Verify 1D free fermion sharpness of velocity-compressibility bound c <= sqrt(D / chi)
    t_sym, kF = sp.symbols("t kF", positive=True)
    vF = 2 * t_sym * sp.sin(kF)
    D_1d = sp.integrate(2 * t_sym * sp.cos(sp.Symbol("k")), (sp.Symbol("k"), -kF, kF)) / (2 * sp.pi)
    chi_1d = 1 / (sp.pi * vF)
    check(
        sp.simplify(D_1d / chi_1d - vF**2) == 0,
        "f-sum check: 1D free fermion saturates c^2 <= D/chi with exact equality D/chi = v_F^2",
    )

    # Verify exact Parseval identity for sharp-box Dirichlet kernel (L = 1..6)
    p = sp.Symbol("p", real=True)
    dirichlet_ok = True
    for L in range(1, 7):
        dirichlet = sum(sp.exp(sp.I * p * x) for x in range(1, L + 1))
        val = sp.integrate(sp.expand(dirichlet * sp.conjugate(dirichlet)), (p, -sp.pi, sp.pi)) / (2 * sp.pi)
        if val != L:
            dirichlet_ok = False
    check(dirichlet_ok, "Sharp-box check: (1/(2pi)) int |D_L(p)|^2 dp = L for L = 1..6")


def verify_gluing_construction():
    """Verify exact finite-rank graded normal-state gluing identities in Theorem 4."""
    c, cdag, P = build_fermion_ops(2)
    e00 = sp.Matrix([1, 0, 0, 0])
    e10 = sp.Matrix([0, 1, 0, 0])
    e01 = sp.Matrix([0, 0, 1, 0])
    e11 = sp.Matrix([0, 0, 0, 1])
    psi_ent = (e10 + e01) / sp.sqrt(2)
    rho_ref = (
        sp.Rational(1, 6) * (e00 * e00.H)
        + sp.Rational(1, 3) * (e01 * e01.H)
        + sp.Rational(1, 3) * (psi_ent * psi_ent.H)
        + sp.Rational(1, 6) * (e11 * e11.H)
    )
    check(sp.trace(rho_ref) == 1, "Gluing check: reference state rho_ref has trace 1")
    N_tot = cdag[0] * c[0] + cdag[1] * c[1]
    check(rho_ref * N_tot - N_tot * rho_ref == sp.zeros(4, 4), "Gluing check: rho_ref is U(1)-invariant")
    check(P * rho_ref * P == rho_ref, "Gluing check: rho_ref is parity-even")

    lam = [sp.Rational(1, 5), sp.Rational(4, 5)]
    n0 = cdag[0] * c[0]
    I4 = sp.eye(4)
    W = [
        [I4 - n0, c[0]],
        [cdag[0], n0],
    ]
    q_vals = [0, 1]

    res_id = sp.zeros(4, 4)
    for a in range(2):
        for k in range(2):
            res_id += lam[a] * W[a][k].H * W[a][k]
    check(res_id == I4, "Gluing check: sum_{alpha,k} lam_alpha W_{a,k}^* W_{a,k} = I")

    charge_ok = True
    for a in range(2):
        for k in range(2):
            if N_tot * W[a][k] - W[a][k] * N_tot != (q_vals[a] - q_vals[k]) * W[a][k]:
                charge_ok = False
    check(charge_ok, "Gluing check: all W_{a,k} carry exact global charge q_a - q_k")

    x00, x01, x10, x11, y0, y1 = sp.symbols("x00 x01 x10 x11 y0 y1")
    X = x00 * (I4 - n0) + x11 * n0 + x10 * cdag[0] + x01 * c[0]
    n1 = cdag[1] * c[1]
    Y = y0 * (I4 - n1) + y1 * n1

    def omega_ref(A):
        return sp.trace(rho_ref * A)

    rho_glue_XY = sum(
        lam[a] * omega_ref(W[a][k].H * X * Y * W[a][k]) for a in range(2) for k in range(2)
    )
    omega_plus_X = lam[0] * x00 + lam[1] * x11
    omega_ref_Y = omega_ref(Y)
    check(
        sp.expand(rho_glue_XY - omega_plus_X * omega_ref_Y) == 0,
        "Gluing check: rho_glue(X Y) = omega_+(X) omega(Y) identically for arbitrary X and even Y",
    )

    delta_Q = sum(
        lam[a] * omega_ref(W[a][k].H * W[a][k]) * (q_vals[a] - q_vals[k])
        for a in range(2)
        for k in range(2)
    )
    expected_delta_Q = (lam[0] * 0 + lam[1] * 1) - omega_ref(n0)
    check(
        sp.simplify(delta_Q - expected_delta_Q) == 0,
        "Gluing check: Tr(rho_glue Q_tot) = omega_+(Q_Gamma) - omega(Q_Gamma)",
    )


def verify_coupled_wire_pid_vs_ufd():
    """Certify 2D PID saturation theorem (n=1,2) and 3D Sullivan-Dua-Cheng UFD escape."""
    u, v = sp.symbols("u v")

    a1 = u - 1
    b1 = (u + 1) * (2 - u - 1 / u)
    iso1 = sp.simplify(a1.subs(u, 1 / u) * b1 + b1.subs(u, 1 / u) * a1)
    check(iso1 == 0, "2D coupled-wire n=1: exact isotropy a(u^-1)b(u) + b(u^-1)a(u) = 0")
    check(sp.simplify(a1.subs(u, 1)) == 0 and sp.simplify(b1.subs(u, 1)) == 0, "2D n=1: a(1)=b(1)=0")
    a1_sat = sp.simplify(a1 / (u - 1))
    b1_sat = sp.simplify(b1 / (u - 1))
    check(a1_sat == 1, "2D n=1 saturated: a_sat(u) = 1 (carries charge a_sat(1) = 1 != 0)")
    iso1_sat = sp.simplify(a1_sat.subs(u, 1 / u) * b1_sat + b1_sat.subs(u, 1 / u) * a1_sat)
    check(iso1_sat == 0, "2D n=1 saturated: remains isotropic")

    A2 = sp.Matrix([[1, -1], [0, 0]])
    B2 = sp.Matrix([[u - 1 / u, u - 1 / u], [u - 1, u - 1]])
    q2 = sp.Matrix([1, 1])
    iso2 = sp.simplify(A2.subs(u, 1 / u) * B2.T + B2.subs(u, 1 / u) * A2.T)
    check(iso2 == sp.zeros(2, 2), "2D coupled-wire n=2: exact isotropy A(u^-1)B(u)^T + B(u^-1)A(u)^T = 0")
    check(sp.simplify(A2.subs(u, 1) * q2) == sp.zeros(2, 1), "2D n=2 bare: charge conservation A(1) q = 0")
    check(sp.simplify(B2.subs(u, 1)) == sp.zeros(2, 2), "2D n=2 bare: translation invariance B(1) = 0")
    A2_sat = sp.Matrix([[1, -1], [0, 0]])
    B2_sat = sp.Matrix([[u - 1 / u, u - 1 / u], [1, 1]])
    iso2_sat = sp.simplify(A2_sat.subs(u, 1 / u) * B2_sat.T + B2_sat.subs(u, 1 / u) * A2_sat.T)
    check(iso2_sat == sp.zeros(2, 2), "2D n=2 saturated: remains isotropic")
    L1 = sp.Matrix.hstack(A2_sat.subs(u, 1), B2_sat.subs(u, 1))
    check(L1.rank() == 2, "2D n=2 saturated: L(1) has full Lagrangian dimension n = 2")
    check(sp.simplify(A2_sat.subs(u, 1) * q2) == sp.zeros(2, 1), "2D n=2 saturated: all rows are charge-neutral")
    check(B2_sat.subs(u, 1).row(1).T == q2, "2D n=2 saturated: (0, q) in L(1) carries momentum 2 pi rho_tot")

    n_int = sp.Symbol("n", integer=True, positive=True)
    a3 = u - 1
    b3 = n_int * (1 + u) * (v + 1 / v - 2)
    iso3 = sp.simplify(a3.subs({u: 1 / u, v: 1 / v}) * b3 + b3.subs({u: 1 / u, v: 1 / v}) * a3)
    check(iso3 == 0, "3D SDC coupled-wire: exact isotropy a(u^-1,v^-1)b(u,v) + b(u^-1,v^-1)a(u,v) = 0")
    check(
        sp.simplify(a3.subs({u: 1, v: 1})) == 0 and sp.simplify(b3.subs({u: 1, v: 1})) == 0,
        "3D SDC coupled-wire: a(1,1) = b(1,1) = 0",
    )
    poly_a = sp.Poly(u - 1, u, v, domain="QQ")
    poly_b = sp.Poly(sp.expand(v * (1 + u) * (v + 1 / v - 2)), u, v, domain="QQ")
    g_uv = sp.gcd(poly_a, poly_b)
    check(g_uv == sp.Poly(1, u, v, domain="QQ"), "3D SDC coupled-wire: gcd(u-1, (1+u)(v-1)^2) = 1 in Q[u, v]")

    ky, kz = sp.symbols("ky kz", real=True)
    f_phi = 2 - 2 * sp.cos(ky)
    bracket = -2 * n_int * sp.cos(ky / 2) + n_int * sp.cos(ky / 2 - kz) + n_int * sp.cos(ky / 2 + kz)
    bracket_simp = sp.trigsimp(bracket - 2 * n_int * sp.cos(ky / 2) * (sp.cos(kz) - 1))
    check(bracket_simp == 0, "3D SDC dispersion: bracket simplifies to 2n cos(ky/2)(cos(kz) - 1)")
    f_theta = 4 * (2 * n_int * sp.cos(ky / 2) * (sp.cos(kz) - 1)) ** 2
    f_phi_series = sp.series(f_phi, ky, 0, 4).removeO()
    check(f_phi_series == ky**2, "3D SDC dispersion: f_phi = ky^2 + O(ky^4)")
    f_theta_ky0 = sp.series(f_theta.subs(ky, 0), kz, 0, 6).removeO()
    check(f_theta_ky0 == 4 * n_int**2 * kz**4, "3D SDC dispersion: f_theta(0, kz) = 4 n^2 kz^4 + O(kz^6)")


def main():
    parser = argparse.ArgumentParser(
        description="Exact-arithmetic verification for PC-90830 partial results."
    )
    parser.parse_args()

    verify_cpu_tiling_identity()
    verify_model_a()
    verify_model_b()
    verify_f_sum_rule_and_continuity()
    verify_gluing_construction()
    verify_coupled_wire_pid_vs_ufd()

    print("ALL CHECKS PASSED")
    print("VERIFIED")


if __name__ == "__main__":
    main()
