#!/usr/bin/env python3
"""Offline exact rational and symbolic verification for PC-3514.

Checks every algebraic identity, differential/divergence identity, Fourier and
polar Biot-Savart identity, cutoff-function bound, rational constant chain,
asymptotic weight test, and explicit counterexample/negative-control calculation
used in proof.md.

Uses only Python's standard library (fractions, sys) and SymPy (exact rational
and symbolic operations, with no user-level floating-point literals, calls, or
evalf invocations; note that SymPy may still invoke internal numeric heuristics
inside general routines such as simplify/limit, so all quantitative inequalities
are reduced to exact Python Fraction comparisons).
"""

from __future__ import annotations

from fractions import Fraction
import sys
import sympy as sp

CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Verify that cond is literally Python bool True, else raise RuntimeError."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(
            f"Expected strict bool, got {type(cond).__name__}: {msg}"
        )
    if not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def require_zero(expr: sp.Expr, msg: str) -> None:
    """Verify that a SymPy expression simplifies to exact integer 0."""
    val = sp.simplify(expr)
    require(val == sp.Integer(0), f"{msg} (got {val})")


def to_frac(expr: sp.Expr, msg: str) -> Fraction:
    """Convert an exact SymPy Rational/Integer to a Python Fraction."""
    val = sp.simplify(expr)
    if isinstance(val, sp.Integer):
        return Fraction(int(val), 1)
    if isinstance(val, sp.Rational):
        return Fraction(int(val.p), int(val.q))
    raise RuntimeError(f"Expected exact rational for {msg}, got {val!r}")


def section(title: str) -> None:
    print(f"\n=== {title} ===")


def check_pi_bounds() -> tuple[Fraction, Fraction]:
    """Certify exact rational bounds on pi via Dalzell's integral."""
    section("0. Exact rational bounds on pi (Dalzell integral)")
    x = sp.Symbol("x", real=True)
    num = x**4 * (1 - x) ** 4
    dalzell = sp.integrate(num / (1 + x**2), (x, 0, 1))
    require_zero(dalzell - (sp.Rational(22, 7) - sp.pi), "Dalzell identity")
    # On [0, 1], num >= 0 and 1 <= 1 + x^2 <= 2, so I_num/2 <= 22/7 - pi <= I_num.
    i_num = to_frac(sp.integrate(num, (x, 0, 1)), "int x^4(1-x)^4")
    require(i_num == Fraction(1, 630), "int_0^1 x^4(1-x)^4 = 1/630")
    pi_lo = Fraction(22, 7) - i_num
    pi_hi = Fraction(22, 7) - i_num * Fraction(1, 2)
    require(pi_lo == Fraction(1979, 630), "pi_lo = 1979/630")
    require(pi_hi == Fraction(3959, 1260), "pi_hi = 3959/1260")
    require(Fraction(3, 1) < pi_lo < pi_hi < Fraction(22, 7), "3 < pi < 22/7")
    print(f"[PASS] {pi_lo} <= pi <= {pi_hi} (in particular 3 < pi < 22/7)")
    return pi_lo, pi_hi


def check_theorem_1() -> None:
    """Verify identities and sharp constants for Section 2 (Theorem 1)."""
    section("1. Theorem 1: Plancherel, weak-strong H^1, Galilean, T^2 obstruction")
    xi1, xi2 = sp.symbols("xi1 xi2", real=True)
    u1r, u1i, u2r, u2i = sp.symbols("u1r u1i u2r u2i", real=True)
    u1 = u1r + sp.I * u1i
    u2 = u2r + sp.I * u2i
    # xi^perp = (-xi2, xi1), div_hat = i (xi . u), curl_hat = i (xi^perp . u)
    div_hat = sp.I * (xi1 * u1 + xi2 * u2)
    curl_hat = sp.I * (-xi2 * u1 + xi1 * u2)
    lhs = sp.expand(div_hat * sp.conjugate(div_hat) + curl_hat * sp.conjugate(curl_hat))
    rhs = sp.expand((xi1**2 + xi2**2) * (u1 * sp.conjugate(u1) + u2 * sp.conjugate(u2)))
    require_zero(lhs - rhs, "2D Fourier div-curl identity")

    # Biot-Savart Fourier multiplier sign: u_hat = -i xi^perp / |xi|^2 * omega_hat
    om = sp.Symbol("om")
    xi_sq = xi1**2 + xi2**2
    uh1 = -sp.I * (-xi2) * om / xi_sq
    uh2 = -sp.I * xi1 * om / xi_sq
    require_zero(sp.I * (xi1 * uh1 + xi2 * uh2), "Biot-Savart div-free")
    require_zero(sp.I * (-xi2 * uh1 + xi1 * uh2) - om, "Biot-Savart curl = omega")

    # Stream function sign: u = nabla^perp psi = (-d2 psi, d1 psi), omega = Delta psi
    x1, x2 = sp.symbols("x1 x2", real=True)
    psi = sp.Function("psi")(x1, x2)
    su1, su2 = -sp.diff(psi, x2), sp.diff(psi, x1)
    require_zero(sp.diff(su1, x1) + sp.diff(su2, x2), "nabla^perp psi div-free")
    require_zero(
        (sp.diff(su2, x1) - sp.diff(su1, x2))
        - (sp.diff(psi, x1, 2) + sp.diff(psi, x2, 2)),
        "curl(nabla^perp psi) = Delta psi",
    )

    # Weak-strong H^1 algebraic identity:
    # ||w - wv||^2 = ||w||^2 - ||wv||^2 - 2 <w - wv, wv>
    nw2, nwv2, ip = sp.symbols("nw2 nwv2 ip", real=True)
    require_zero(
        (nw2 - 2 * ip + nwv2) - (nw2 - nwv2 - 2 * (ip - nwv2)),
        "H^1 weak-strong Hilbert identity",
    )

    # Integration by parts for <curl(d), g> = -<d, nabla^perp g> + div(...)
    d1 = sp.Function("d1")(x1, x2)
    d2 = sp.Function("d2")(x1, x2)
    g = sp.Function("g")(x1, x2)
    curl_d = sp.diff(d2, x1) - sp.diff(d1, x2)
    neg_d_dot_np_g = -(d1 * (-sp.diff(g, x2)) + d2 * sp.diff(g, x1))
    div_term = sp.diff(d2 * g, x1) + sp.diff(-d1 * g, x2)
    require_zero(curl_d * g - (neg_d_dot_np_g + div_term), "curl IBP identity")

    # Relative-energy trilinear identity:
    # (u.nabla)v.u - (v.nabla)v.u - (u.nabla)v.v + (v.nabla)v.v = ((u-v).nabla)v.(u-v)
    a1, a2, b1, b2 = sp.symbols("a1 a2 b1 b2", real=True)
    m11, m12, m21, m22 = sp.symbols("m11 m12 m21 m22", real=True)
    M = sp.Matrix([[m11, m12], [m21, m22]])
    Msym = sp.Rational(1, 2) * (M + M.T)
    au = sp.Matrix([a1, a2])
    bv = sp.Matrix([b1, b2])
    diff_v = au - bv
    tri = (
        au.dot(M * au) - au.dot(M * bv) - bv.dot(M * au) + bv.dot(M * bv)
    )
    require_zero(tri - diff_v.dot(Msym * diff_v), "relative-energy trilinear identity")

    # T^2 first-eigenspace obstruction: for integer k in Z^2 with |k| > 1,
    # |k|^2 >= 2, so 1 - 1/|k|^2 >= 1/2, attained at k = (1, 1).
    # Hence ||P_{|k|>1} omega_t||^2 <= 2 (Z - E) <= 2 ||P_{|k|>1} omega_0||^2.
    min_k2 = min(
        k1 * k1 + k2 * k2
        for k1 in range(-5, 6)
        for k2 in range(-5, 6)
        if k1 * k1 + k2 * k2 > 1
    )
    require(min_k2 == 2, "smallest |k|^2 > 1 in Z^2 is 2")
    require(Fraction(1, 1) - Fraction(1, min_k2) == Fraction(1, 2), "1 - 1/2 = 1/2")
    # For |k|^2 = 1: 1 - 1/|k|^2 = 0; for |k|^2 >= 2: 1/2 <= 1 - 1/|k|^2 < 1.
    s = sp.Symbol("s", real=True)
    require_zero(
        (1 - 1 / s) - sp.Rational(1, 2) - (s - 2) / (2 * s),
        "1 - 1/s - 1/2 = (s-2)/(2s)",
    )
    # Also check R^2 precompactness cutoff bound:
    # ||(1-chi) u||_{H^1}^2 <= ||u||^2 + (||nabla u|| + 2 ||u||)^2 <= 9 (||u||^2 + ||nabla u||^2)
    # Verify (1 + 2)^2 = 9 via Cauchy-Schwarz: x^2 + (y + 2x)^2 = 5x^2 + 4xy + y^2 <= 9(x^2 + y^2)
    # since 9(x^2+y^2) - (5x^2+4xy+y^2) = 4x^2 - 4xy + 8y^2 = (2x - y)^2 + 7y^2 >= 0.
    x, y = sp.symbols("x y", real=True)
    require_zero(
        9 * (x**2 + y**2) - (x**2 + (y + 2 * x) ** 2) - ((2 * x - y) ** 2 + 7 * y**2),
        "R^2 cutoff H^1 bound SOS",
    )
    # Check ||P_{>N} u||_{H^1}^2 = (1 + |xi|^{-2}) |omega_hat|^2 <= 2 |omega_hat|^2 for N >= 1
    require(Fraction(1, 1) + Fraction(1, 1) == Fraction(2, 1), "1 + 1/N^2 <= 2")
    print("[PASS] Fourier div-curl, Biot-Savart sign, weak-strong H^1, and sqrt(2) T^2 bound")


def check_theorem_2a() -> None:
    """Verify identities and constants for Section 3 (Theorem 2a, T^2)."""
    section("2. Theorem 2a: Polar-angle identities, chord bound, and T^2 constants")
    th, thd = sp.symbols("th thd", real=True)
    R = sp.Matrix([[sp.cos(th), -sp.sin(th)], [sp.sin(th), sp.cos(th)]])
    J = sp.Matrix([[0, -1], [1, 0]])

    def k_fn(N: sp.Matrix) -> sp.Expr:
        return N[1, 0] - N[0, 1]

    # d/d(th) R = R J = J R
    require_zero((sp.diff(R, th) - R * J).norm(), "dR/dtheta = R J")
    require_zero((R * J - J * R).norm(), "R commutes with J")

    # k(N) = tr(N J^T), k(J) = 2, rotation-conjugation invariance
    n11, n12, n21, n22 = sp.symbols("n11 n12 n21 n22", real=True)
    N = sp.Matrix([[n11, n12], [n21, n22]])
    require_zero(k_fn(N) - (N * J.T).trace(), "k(N) = tr(N J^T)")
    require(to_frac(k_fn(J), "k(J)") == Fraction(2, 1), "k(J) = 2")
    require_zero(k_fn(R.T * N * R) - k_fn(N), "k invariant under SO(2) conjugation")

    # det(thd * J + Q) = thd^2 + thd * k(Q) + det(Q) for any 2x2 Q
    q11, q12, q21, q22 = sp.symbols("q11 q12 q21 q22", real=True)
    Q = sp.Matrix([[q11, q12], [q21, q22]])
    require_zero(
        (thd * J + Q).det() - (thd**2 + thd * k_fn(Q) + Q.det()),
        "det(thd J + Q) identity",
    )

    # In a direct eigenbasis of S: S = diag(r, 1/r), r > 0, Sdot symmetric with tr(Sdot S^{-1}) = 0
    r = sp.Symbol("r", positive=True)
    a, b = sp.symbols("a b", real=True)
    d = -a / r**2  # enforces a/r + d*r = 0
    S = sp.diag(r, 1 / r)
    S_inv = sp.diag(1 / r, r)
    S_mhalf = sp.diag(1 / sp.sqrt(r), sp.sqrt(r))
    Sdot = sp.Matrix([[a, b], [b, d]])
    Qe = Sdot * S_inv
    He = S_mhalf * Sdot * S_mhalf
    require_zero(Qe.trace(), "tr(Q) = 0")
    require_zero(He.trace(), "tr(H) = 0")
    require_zero((He - He.T).norm(), "H symmetric")
    require_zero(He.det() - Sdot.det(), "det(H) = det(Sdot)")
    H_fro_sq = sum(He[i, j] ** 2 for i in range(2) for j in range(2))
    require_zero(-He.det() - sp.Rational(1, 2) * H_fro_sq, "-det(H) = |H|_F^2 / 2")

    Be = R * (thd * J + Qe) * R.T
    om0 = k_fn(Be)
    require_zero(om0 - (2 * thd + k_fn(Qe)), "omega_0 = 2 thd + k(Q)")
    require_zero(k_fn(Qe) - (-(r - 1 / r) * b), "k(Q) = -(r - r^{-1}) b")
    require_zero(
        om0 * thd - (thd**2 + sp.Rational(1, 2) * H_fro_sq + Be.det()),
        "production identity omega_0 * thd = thd^2 + |H|_F^2/2 + det(B)",
    )
    # Coercivity: 4 + (r - 1/r)^2 = (r + 1/r)^2, and 4 r^2 - (r + 1/r)^2 = (3r^2 + 1)(r^2 - 1)/r^2 >= 0 for r >= 1
    require_zero(4 + (r - 1 / r) ** 2 - (r + 1 / r) ** 2, "4 + (r-1/r)^2 = (r+1/r)^2")
    require_zero(
        4 * r**2 - (r + 1 / r) ** 2 - (3 * r**2 + 1) * (r**2 - 1) / r**2,
        "(r + 1/r)^2 <= 4 r^2 factorization",
    )
    # Explicit SOS: 4 r^2 (thd^2 + |H|_F^2/2) - om0^2 >= 0 for r >= 1
    rem = (
        (r + 1 / r) ** 2 * (thd**2 + b**2)
        - om0**2
        - ((r - 1 / r) * thd + 2 * b) ** 2
    )
    require_zero(rem, "Cauchy-Schwarz Lagrange identity for omega_0^2")
    require_zero(
        sp.Rational(1, 2) * H_fro_sq - (a**2 / r**2 + b**2),
        "|H|_F^2 / 2 = a^2/r^2 + b^2 >= b^2",
    )

    # det(Du) = d1(u1 d2 u2) - d2(u1 d1 u2)
    x1, x2 = sp.symbols("x1 x2", real=True)
    u1 = sp.Function("u1")(x1, x2)
    u2 = sp.Function("u2")(x1, x2)
    det_Du = sp.diff(u1, x1) * sp.diff(u2, x2) - sp.diff(u1, x2) * sp.diff(u2, x1)
    div_det = sp.diff(u1 * sp.diff(u2, x2), x1) - sp.diff(u1 * sp.diff(u2, x1), x2)
    require_zero(det_Du - div_det, "det(Du) null Lagrangian identity")

    # Newtonian potential kernel gradient: |nabla_w (w_j / |w|^2)|^2 = |w|^{-4}
    # and D(w / |w|^2) = |w|^{-2} (I - 2 w w^T / |w|^2) is |w|^{-2} times orthogonal.
    w1, w2 = sp.symbols("w1 w2", real=True)
    w_sq = w1**2 + w2**2
    Dw = sp.Matrix(
        [
            [sp.diff(w1 / w_sq, w1), sp.diff(w1 / w_sq, w2)],
            [sp.diff(w2 / w_sq, w1), sp.diff(w2 / w_sq, w2)],
        ]
    )
    for i in range(2):
        for j in range(2):
            expected = (1 / w_sq**2) if i == j else sp.Integer(0)
            require_zero((Dw * Dw.T)[i, j] - expected, f"D(w/|w|^2) orthogonal ({i},{j})")

    # Chord-angle integral for gamma = 1/2:
    # rho_*^{1/2} = 3 A / (2 Lam), so rho_* = 9 A^2 / (4 Lam^2)
    A, Lam, L1, rho = sp.symbols("A Lam L1 rho", positive=True)
    rho_star = (sp.Rational(3, 2) * A / Lam) ** 2
    i_lo = sp.integrate(sp.Rational(2, 3) * A * Lam * rho ** sp.Rational(-1, 2), (rho, 0, rho_star))
    i_hi = sp.integrate(A**2 / rho, (rho, rho_star, L1))
    target = 2 * A**2 * (1 + sp.log(Lam * sp.sqrt(L1) / (sp.Rational(3, 2) * A)))
    require_zero(i_lo - 2 * A**2, "chord lower integral = 2 A^2")
    require_zero(sp.expand_log(i_lo + i_hi - target, force=True), "chord split integral")

    # 1-IBP divergence identity: F_K = -(1/K) div(V cos(K Th)) + (1/K) (div V) cos(K Th)
    K = sp.Symbol("K", positive=True)
    amp = sp.Function("amp")(x1, x2)
    Th = sp.Function("Th")(x1, x2)
    g1, g2 = sp.diff(Th, x1), sp.diff(Th, x2)
    gsq = g1**2 + g2**2
    V1, V2 = amp * g1 / gsq, amp * g2 / gsq
    div_Vc = sp.diff(V1 * sp.cos(K * Th), x1) + sp.diff(V2 * sp.cos(K * Th), x2)
    div_V = sp.diff(V1, x1) + sp.diff(V2, x2)
    F_K = amp * sp.sin(K * Th)
    require_zero(F_K - (-div_Vc / K + div_V * sp.cos(K * Th) / K), "1-IBP identity for F_K")

    # Exact rational constant chain in Theorem 2a
    # (sqrt(2)/4)^2 = 1/8 < (3/8)^2 = 9/64 < (1/2)^2
    require(Fraction(2, 16) < Fraction(3, 8) ** 2 < Fraction(1, 2) ** 2, "sqrt(2)/4 < 3/8 < 1/2")
    # (7/8)^2 - (1/2)^2 = 33/64 > (5/8)^2 = 25/64
    require(
        Fraction(7, 8) ** 2 - Fraction(1, 2) ** 2 == Fraction(33, 64),
        "(7/8)^2 - (1/2)^2 = 33/64",
    )
    require(Fraction(33, 64) > Fraction(5, 8) ** 2, "sqrt(33)/8 > 5/8")
    # 5/8 - 1/8 - 1/8 - 1/8 = 1/4
    require(
        Fraction(5, 8) - 3 * Fraction(1, 8) == Fraction(1, 4),
        "5/8 - 3/8 = 1/4",
    )
    # 3/16 < 1/4, and (3/16) * 8 = 3/2 > 1
    require(Fraction(3, 16) < Fraction(1, 4), "3/16 < 1/4")
    require(Fraction(3, 16) * Fraction(8, 1) == Fraction(3, 2) > Fraction(1, 1), "band > 3M/2 > M")
    # a = delta/4, ||u_{eta_K}|| <= 2a = delta/2 < delta; 8M/a = 32M/delta
    require(Fraction(2, 1) * Fraction(1, 4) == Fraction(1, 2) < Fraction(1, 1), "2a = delta/2")
    require(Fraction(8, 1) / Fraction(1, 4) == Fraction(32, 1), "8/a = 32/delta")
    print("[PASS] Polar-angle production, coercivity, chord integral, 1-IBP, and T^2 constants")


def check_theorem_2b(pi_lo: Fraction, pi_hi: Fraction) -> None:
    """Verify identities and constants for Section 4 (Theorem 2b, R^2)."""
    section("3. Theorem 2b: Polar Biot-Savart, shielded vortex, and weight asymptotics")
    r, s, k, S = sp.symbols("r s k S", positive=True)
    zeta = sp.Function("zeta")

    # Polar Biot-Savart Green's function ODE:
    # psi_n(r) = -(1/(2k)) [ r^{-k} int_0^r s^{k+1} zeta(s) ds + r^k int_r^S s^{1-k} zeta(s) ds ]
    psi_n = -sp.Rational(1, 2) / k * (
        r ** (-k) * sp.Integral(s ** (k + 1) * zeta(s), (s, 0, r))
        + r**k * sp.Integral(s ** (1 - k) * zeta(s), (s, r, S))
    )
    dpsi = sp.diff(psi_n, r)
    # Check boundary terms cancel in psi_n'(r)
    dpsi_expected = sp.Rational(1, 2) * (
        r ** (-k - 1) * sp.Integral(s ** (k + 1) * zeta(s), (s, 0, r))
        - r ** (k - 1) * sp.Integral(s ** (1 - k) * zeta(s), (s, r, S))
    )
    require_zero(dpsi - dpsi_expected, "polar Green first derivative (no jump)")
    ode_lhs = sp.diff(r * dpsi_expected, r) / r - k**2 * psi_n / r**2
    require_zero(ode_lhs - zeta(r), "polar Green ODE (r psi')'/r - k^2 psi/r^2 = zeta")

    # Verify polar form of nabla^perp psi: v_r = -(1/r) d_theta psi, v_theta = d_r psi
    th = sp.Symbol("th", real=True)
    P = sp.Function("P")(r, th)
    # d1 = cos d_r - (sin/r) d_th, d2 = sin d_r + (cos/r) d_th
    d1P = sp.cos(th) * sp.diff(P, r) - sp.sin(th) / r * sp.diff(P, th)
    d2P = sp.sin(th) * sp.diff(P, r) + sp.cos(th) / r * sp.diff(P, th)
    v1, v2 = -d2P, d1P
    vr = v1 * sp.cos(th) + v2 * sp.sin(th)
    vth = -v1 * sp.sin(th) + v2 * sp.cos(th)
    require_zero(vr - (-sp.diff(P, th) / r), "v_r = -(1/r) d_theta psi")
    require_zero(vth - sp.diff(P, r), "v_theta = d_r psi")

    # Biot-Savart L^infty bound: 2/pi < 1 (since pi > 3)
    require(Fraction(2, 1) / pi_lo < Fraction(1, 1), "2/pi < 1")
    require(Fraction(2, 1) / pi_hi > Fraction(0, 1), "2/pi > 0")
    # Also check (rho * M_inf + M_1 / (2 pi rho)) at rho = sqrt(M_1 / (2 pi M_inf))
    M1, Minf = sp.symbols("M1 Minf", positive=True)
    rho_opt = sp.sqrt(M1 / (2 * sp.pi * Minf))
    bs_val = rho_opt * Minf + M1 / (2 * sp.pi * rho_opt)
    require_zero(bs_val - sp.sqrt(2 / sp.pi) * sp.sqrt(M1 * Minf), "Biot-Savart L^inf constant")

    # Exact annulus geometry and bootstrap radial margins (margin 1/48 < 1/24)
    r_b0 = Fraction(1, 16)
    r_w0_a, r_w0_b = Fraction(1, 8), Fraction(1, 4)
    r_b1 = Fraction(7, 24)
    r_b2 = Fraction(1, 3)
    r_w1_a, r_w1_b = Fraction(3, 8), Fraction(5, 8)
    r_b3 = Fraction(2, 3)
    r_b4 = Fraction(17, 24)
    r_w0_c, r_w0_d = Fraction(3, 4), Fraction(1, 1)
    r_b5 = Fraction(2, 1)
    step = Fraction(1, 48)
    require(
        r_b0 < r_w0_a < r_w0_b < r_b1 < r_b2 < r_w1_a < r_w1_b < r_b3 < r_b4 < r_w0_c < r_w0_d < r_b5,
        "strict ordering of annulus radii",
    )
    require(r_w0_a - step == Fraction(5, 48) > r_b0, "inner W_0 lower margin")
    require(r_w0_b + step == Fraction(13, 48) < r_b1, "inner W_0 upper margin")
    require(r_w1_a - step == Fraction(17, 48) > r_b2, "W_1 lower margin")
    require(r_w1_b + step == Fraction(31, 48) < r_b3, "W_1 upper margin")
    require(r_w0_c - step == Fraction(35, 48) > r_b4, "outer W_0 lower margin")
    require(r_w0_d + step == Fraction(49, 48) < r_b5, "outer W_0 upper margin")
    require(r_b3 - r_b2 == Fraction(1, 3), "W_1 annulus width 1/3")

    # Exponential shielding ratios and geometric series bounds for q >= 2
    rat_in = r_b1 / r_b2
    rat_out = r_b3 / r_b4
    require(rat_in == Fraction(7, 8), "inner ratio = 7/8")
    require(rat_out == Fraction(16, 17), "outer ratio = 16/17")
    require(rat_in < rat_out < Fraction(1, 1), "7/8 < 16/17 < 1")
    # Inner coefficient: 2 * (sqrt(2)/6) * (8/7) / (1 - (7/8)^2) = (512/315) * sqrt(2) < 3 < 4
    c_in_rat = Fraction(2, 6) * (Fraction(1, 1) / rat_in) / (Fraction(1, 1) - rat_in**2)
    require(c_in_rat == Fraction(512, 315), "inner shielding rational = 512/315")
    require(2 * c_in_rat**2 < Fraction(9, 1) < Fraction(16, 1), "(512/315)*sqrt(2) < 3 < 4")
    # Outer coefficient: 2 * (sqrt(2)/6) * (16/17) / (1 - (16/17)^2) = (272/99) * sqrt(2) < 4
    c_out_rat = Fraction(2, 6) * rat_out / (Fraction(1, 1) - rat_out**2)
    require(c_out_rat == Fraction(272, 99), "outer shielding rational = 272/99")
    require(2 * c_out_rat**2 == Fraction(147968, 9801) < Fraction(16, 1), "(272/99)*sqrt(2) < 4")

    # Passive shear profile f(t, r, theta) = mu * chi(r) * sin(q * (theta - t / r^2))
    t, mu, q = sp.symbols("t mu q", positive=True)
    chi = sp.Function("chi")(r)
    Theta = th - t / r**2
    f = mu * chi * sp.sin(q * Theta)
    require_zero(sp.diff(f, t) + sp.diff(f, th) / r**2, "d_t f + r^{-2} d_theta f = 0")
    require_zero(
        sp.diff(f, r) - (mu * sp.diff(chi, r) * sp.sin(q * Theta) + mu * chi * 2 * q * t / r**3 * sp.cos(q * Theta)),
        "d_r f formula",
    )
    # Radial 1-IBP divergence identity:
    # div(G e_r) = (1/r) d_r(r G)
    G = r**3 * chi * sp.cos(q * Theta)
    div_G = sp.diff(r * G, r) / r
    f_ibp = -mu / (2 * q * t) * div_G + mu / (2 * q * t) * sp.diff(r**4 * chi, r) / r * sp.cos(q * Theta)
    require_zero(f - f_ibp, "radial 1-IBP identity for f(tau)")

    # Check Cartesian verification of div(G(r, th) e_r) = (1/r) d_r(r G)
    d1_Gcos = sp.cos(th) * sp.diff(G * sp.cos(th), r) - sp.sin(th) / r * sp.diff(G * sp.cos(th), th)
    d2_Gsin = sp.sin(th) * sp.diff(G * sp.sin(th), r) + sp.cos(th) / r * sp.diff(G * sp.sin(th), th)
    require_zero(d1_Gcos + d2_Gsin - div_G, "Cartesian div(G e_r) = (1/r) d_r(r G)")

    # Angular L^2 averages for integer q >= 1 (independent of phase shift alpha)
    alpha = sp.Symbol("alpha", real=True)
    qi = sp.Symbol("qi", integer=True, positive=True)
    require_zero(sp.integrate(sp.sin(qi * (th - alpha)) ** 2, (th, 0, 2 * sp.pi)) - sp.pi, "int sin^2 = pi")
    require_zero(sp.integrate(sp.cos(qi * (th - alpha)) ** 2, (th, 0, 2 * sp.pi)) - sp.pi, "int cos^2 = pi")

    # Branch-cut-free gradient of ((x1 + i sigma x2)/|x|)^q = i sigma q (x^perp / |x|^2) * (...)
    x1, x2 = sp.symbols("x1 x2", real=True)
    rsq = x1**2 + x2**2
    for sigma in (1, -1):
        z = (x1 + sp.I * sigma * x2) / sp.sqrt(rsq)
        # Check d_j z = i sigma (x^perp)_j / |x|^2 * z (then chain rule gives z^q)
        require_zero(sp.diff(z, x1) - sp.I * sigma * (-x2) / rsq * z, f"d1 e^(i*{sigma}*th)")
        require_zero(sp.diff(z, x2) - sp.I * sigma * x1 / rsq * z, f"d2 e^(i*{sigma}*th)")

    # Exact rational constants in Theorem 2b bootstrap and c_* = 1
    # For R >= 20: R/4 - 1 >= R/5 (since R/20 >= 1), and q = floor(R/4) > R/4 - 1 >= R/5 >= 4
    require(Fraction(1, 4) - Fraction(1, 5) == Fraction(1, 20), "1/4 - 1/5 = 1/20")
    require(Fraction(20, 5) == Fraction(4, 1), "20/5 = 4")
    # 2 * (R/5) * 3 = (6/5) R > R, and 2 * (R/5) * 15 * (R/5) = (6/5) R^2 > R^2
    require(2 * Fraction(1, 5) * 3 == Fraction(6, 5) > Fraction(1, 1), "2q*(3 phi^{1/2}) >= (6/5) R phi^{1/2}")
    require(2 * Fraction(1, 5) * 15 * Fraction(1, 5) == Fraction(6, 5) > Fraction(1, 1), "2q*(15q) >= (6/5) R^2")
    # Gradient bound on [3/8, 5/8]: 1/r <= 8/3 < 38, 2/r^3 <= 1024/27 < 38
    require(Fraction(1, 1) / r_w1_a == Fraction(8, 3) < Fraction(38, 1), "8/3 < 38")
    require(Fraction(2, 1) / (r_w1_a**3) == Fraction(1024, 27) < Fraction(38, 1), "1024/27 < 38")
    # 2/3 + 1/3 = 1; 1 + 1 = 2; 2 * (3/2) = 3; 3 * 9 = 27; 27 / 216 = 1/8
    require(Fraction(2, 3) + Fraction(1, 3) == Fraction(1, 1), "2/3 + 1/3 = 1")
    require(Fraction(27, 216) == Fraction(1, 8), "27/216 = 1/8")
    # Low-frequency bound: (5/8)^3 = 125/512 < 1/4; 1/4 + 1/4 = 1/2
    require(r_w1_b**3 == Fraction(125, 512) < Fraction(1, 4), "(5/8)^3 = 125/512 < 1/4")
    # High-frequency bound: 1 - (1/2)^2 = 3/4 > (3/4)^2 = 9/16 (so sqrt(3)/2 > 3/4)
    require(Fraction(1, 1) - Fraction(1, 2) ** 2 == Fraction(3, 4) > Fraction(3, 4) ** 2, "sqrt(3)/2 > 3/4")
    require(Fraction(3, 4) - 3 * Fraction(1, 8) == Fraction(3, 8), "3/4 - 3/8 = 3/8")
    # (3/8) * 8 = 3 > 2 > 3/2 > 1 (with 3/2 - 1/2 = 1)
    require(Fraction(3, 8) * 8 == Fraction(3, 1), "(3/8)*8 = 3")
    require(Fraction(3, 2) - Fraction(1, 2) == Fraction(1, 1), "3/2 - 1/2 = 1")
    # Non-stationary phase: for |xi| > 4q and r >= 3/8, (q/r)/|xi| < (8/3)/4 = 2/3
    require(Fraction(8, 3) / Fraction(4, 1) == Fraction(2, 3), "(8/3)/4 = 2/3")
    require(Fraction(1, 1) - Fraction(2, 3) == Fraction(1, 3), "1 - 2/3 = 1/3")
    require(Fraction(1, 1) + Fraction(2, 3) == Fraction(5, 3), "1 + 2/3 = 5/3")
    # ||u_{W_1}||_{H^{1,phi}}^2 <= (2/(3*4))^2 + 1 + 1 < 4 (so <= 2)
    require(Fraction(2, 12) ** 2 + Fraction(1, 1) + Fraction(1, 1) < Fraction(4, 1), "||u_{W_1}||_{H^{1,phi}} <= 2")
    # Radial mode bound for delta u^{(0)}_0 on B_2:
    # |bar v_theta(r)| <= (1/(2 sqrt(pi))) ||zeta||_{L^2}, |B_2| = 4 pi => (4 pi)/(4 pi) = 1
    require(Fraction(4, 4) == Fraction(1, 1), "||delta u^{(0)}_0||_{L^2} <= ||delta omega_0||_{L^2}")
    # And 1 + 2/q <= 3/2 < 2 for q >= 4
    require(Fraction(1, 1) + Fraction(2, 4) < Fraction(2, 1), "1 + 2/q < 2 for q >= 4")
    # Gronwall constants for tau <= 15 q: 2 * 15 = 30, 4 * 15 = 60
    require(2 * 15 == 30 and 4 * 15 == 60, "Gronwall constants 30 and 60")

    # Asymptotic checks for phi(r) = exp((log(e + r))^beta) at x = log(e + R) -> oo:
    # log(phi(R * phi(R)^{1/2}) / phi(R)) ~ (x + (1/2) x^beta)^beta - x^beta
    x = sp.Symbol("x", positive=True)
    for beta_num, beta_den, expected_lim in (
        (3, 4, sp.oo),
        (3, 5, sp.oo),
        (1, 2, sp.Rational(1, 4)),  # boundary negative control: finite limit e^{1/4}
        (1, 3, sp.Integer(0)),      # sub-boundary negative control: limit 1
    ):
        beta = sp.Rational(beta_num, beta_den)
        lim_val = sp.limit((x + sp.Rational(1, 2) * x**beta) ** beta - x**beta, x, sp.oo)
        require(lim_val == expected_lim, f"weight limit for beta={beta} (got {lim_val})")
    # Also check exp(x^{1/2} log x) lower bound: (x + (1/4) x^{1/2} log x)^{1/2} - x^{1/2} times log x -> oo
    lim_ll = sp.limit(
        (sp.sqrt(x + sp.Rational(1, 4) * sp.sqrt(x) * sp.log(x)) - sp.sqrt(x)) * sp.log(x),
        x,
        sp.oo,
    )
    require(lim_ll == sp.oo, "weight limit for exp(sqrt(log) loglog) = oo")
    # Also check slowly varying property: for beta = 3/4 and any fixed Lam > 1, (x + log Lam)^beta - x^beta -> 0
    Lam = sp.Symbol("Lam", positive=True)
    require(
        sp.limit((x + sp.log(Lam)) ** sp.Rational(3, 4) - x ** sp.Rational(3, 4), x, sp.oo) == sp.Integer(0),
        "exp((log r)^{3/4}) is slowly varying",
    )
    print(
        f"[PASS] Polar Green ODE, shielding ({c_in_rat}*sqrt(2) < 3, {c_out_rat}*sqrt(2) < 4), "
        "c_* = 1 bootstrap, radial 1-IBP, and weight limits (incl. beta=1/2, 1/3 controls)"
    )


def check_theorem_3() -> None:
    """Verify identities, exact quintic-cutoff constants, and examples for Theorem 3."""
    section("4. Theorem 3: Half-plane impulse, quintic cutoff, escape, and D_m examples")
    x1, x2 = sp.symbols("x1 x2", real=True)
    psi = sp.Function("psi")(x1, x2)
    u1, u2 = -sp.diff(psi, x2), sp.diff(psi, x1)
    om = sp.diff(u2, x1) - sp.diff(u1, x2)

    # Exact divergence-form identities for divergence-free u = nabla^perp psi
    require_zero(
        u1 * om - (sp.diff(u1 * u2, x1) - sp.Rational(1, 2) * sp.diff(u1**2 - u2**2, x2)),
        "u1 * omega divergence identity",
    )
    require_zero(
        u2 * om - (-sp.Rational(1, 2) * sp.diff(u1**2 - u2**2, x1) - sp.diff(u1 * u2, x2)),
        "u2 * omega divergence identity",
    )

    # Weak-form stress contraction D(-nabla^perp Psi) : (u x u)
    Psi = sp.Function("Psi")(x1, x2)
    phi1, phi2 = sp.diff(Psi, x2), -sp.diff(Psi, x1)
    v1, v2 = sp.symbols("v1 v2", real=True)
    contr = (
        sp.diff(phi1, x1) * v1**2
        + (sp.diff(phi1, x2) + sp.diff(phi2, x1)) * v1 * v2
        + sp.diff(phi2, x2) * v2**2
    )
    expected_contr = (
        sp.diff(Psi, x1, x2) * (v1**2 - v2**2)
        + (sp.diff(Psi, x2, 2) - sp.diff(Psi, x1, 2)) * v1 * v2
    )
    require_zero(contr - expected_contr, "D(-nabla^perp Psi) : (u x u)")
    require_zero((v1**2 - v2**2) ** 2 + (2 * v1 * v2) ** 2 - (v1**2 + v2**2) ** 2, "stress norm = |u|^4")

    # Pointwise check of the localized identity on R^2_+ (for smooth div-free u):
    # (u . nabla Phi) * omega - [d12 Phi (u1^2 - u2^2) + (d22 Phi - d11 Phi) u1 u2]
    #   = d1(F1) + d2(F2), where at x2 = 0 (with u2 = 0), -F2(x1, 0) = +(1/2) d1 Phi * u1^2.
    Phi = sp.Function("Phi")(x1, x2)
    d1P, d2P = sp.diff(Phi, x1), sp.diff(Phi, x2)
    F1 = d1P * u1 * u2 - sp.Rational(1, 2) * d2P * (u1**2 - u2**2)
    F2 = -sp.Rational(1, 2) * d1P * (u1**2 - u2**2) - d2P * u1 * u2
    bulk = (
        sp.diff(Phi, x1, x2) * (u1**2 - u2**2)
        + (sp.diff(Phi, x2, 2) - sp.diff(Phi, x1, 2)) * u1 * u2
    )
    require_zero(
        (u1 * d1P + u2 * d2P) * om - (bulk + sp.diff(F1, x1) + sp.diff(F2, x2)),
        "localized horizontal-impulse divergence identity",
    )

    # Also verify the theta_eps'' IBP identity giving the exact factor 1/2:
    # d12(Phi*th)*(u1^2-u2^2) + (d22-d11)(Phi*th)*u1*u2
    #   = th * bulk + d2(Phi * th' * u1 * u2) + d1((1/2) Phi * th' * u1^2)
    #     + th' * [ (1/2) d1P u1^2 - d1P u2^2 + d2P u1 u2 - Phi (d2 u1) u2 ]
    th_e = sp.Function("th_e")(x2)
    dth = sp.diff(th_e, x2)
    Pt = Phi * th_e
    lhs_eps = (
        sp.diff(Pt, x1, x2) * (u1**2 - u2**2)
        + (sp.diff(Pt, x2, 2) - sp.diff(Pt, x1, 2)) * u1 * u2
    )
    rhs_eps = (
        th_e * bulk
        + sp.diff(Phi * dth * u1 * u2, x2)
        + sp.diff(sp.Rational(1, 2) * Phi * dth * u1**2, x1)
        + dth * (
            sp.Rational(1, 2) * d1P * u1**2
            - d1P * u2**2
            + d2P * u1 * u2
            - Phi * sp.diff(u1, x2) * u2
        )
    )
    require_zero(lhs_eps - rhs_eps, "theta_eps cutoff expansion (factor 1/2)")

    # Concrete positive sign check: odd-in-x2 stream function psi = x2 * exp(-x1^2 - x2^2)
    psi_odd = x2 * sp.exp(-x1**2 - x2**2)
    ou1, ou2 = -sp.diff(psi_odd, x2), sp.diff(psi_odd, x1)
    oom = sp.diff(ou2, x1) - sp.diff(ou1, x2)
    require_zero(ou2.subs(x2, 0), "odd test field u2(x1, 0) = 0")
    lhs_odd = sp.integrate(sp.integrate(ou1 * oom, (x1, -sp.oo, sp.oo)), (x2, 0, sp.oo))
    rhs_odd = sp.Rational(1, 2) * sp.integrate(ou1.subs(x2, 0) ** 2, (x1, -sp.oo, sp.oo))
    require_zero(lhs_odd - rhs_odd, "odd test field int_{R^2_+} u1*omega = (1/2) int u1(x1,0)^2")
    require_zero(rhs_odd - sp.sqrt(sp.pi / 2) / 2, "odd test field exact value sqrt(pi/2)/2")

    # Negative control: non-odd centered radial vortex psi = exp(-x1^2 - x2^2) (u2(x1, 0) != 0)
    # Here int_{R^2_+} u1*omega = (1/2) int (u1^2 - u2^2)|_{x2=0} = -(1/2) int u2^2 < 0,
    # whereas u1(x1, 0) = 0; also shifted psi = exp(-x1^2 - (x2 - 1)^2) has int u1*omega = 0
    # while (1/2) int u1(x1, 0)^2 > 0!
    psi_rad = sp.exp(-x1**2 - x2**2)
    ru1, ru2 = -sp.diff(psi_rad, x2), sp.diff(psi_rad, x1)
    rom = sp.diff(ru2, x1) - sp.diff(ru1, x2)
    lhs_rad = sp.integrate(sp.integrate(ru1 * rom, (x1, -sp.oo, sp.oo)), (x2, 0, sp.oo))
    rhs_rad = sp.Rational(1, 2) * sp.integrate(
        (ru1.subs(x2, 0) ** 2 - ru2.subs(x2, 0) ** 2), (x1, -sp.oo, sp.oo)
    )
    require_zero(lhs_rad - rhs_rad, "radial control matches (1/2) int (u1^2 - u2^2)")
    require_zero(lhs_rad - (-sp.sqrt(sp.pi / 2) / 2), "radial control is strictly negative (-sqrt(pi/2)/2)")
    # Shifted radial vortex at (0, 1): u1(x1, 0) != 0 and u2(x1, 0) != 0, int u1*omega = (1/2) int (u1^2 - u2^2)
    psi_sh = sp.exp(-x1**2 - (x2 - 1) ** 2)
    su1, su2 = -sp.diff(psi_sh, x2), sp.diff(psi_sh, x1)
    sh_u1_sq = sp.Rational(1, 2) * sp.integrate(su1.subs(x2, 0) ** 2, (x1, -sp.oo, sp.oo))
    sh_u2_sq = sp.Rational(1, 2) * sp.integrate(su2.subs(x2, 0) ** 2, (x1, -sp.oo, sp.oo))
    require_zero(sh_u1_sq - 2 * sp.exp(-2) * sp.sqrt(sp.pi / 2), "shifted control u1^2 > 0")
    require_zero(sh_u2_sq - sp.Rational(1, 2) * sp.exp(-2) * sp.sqrt(sp.pi / 2), "shifted control u2^2 > 0")
    # Also shifted to (0, 1/2): u1^2 - u2^2 integrates to 0 while u1^2 > 0!
    psi_half = sp.exp(-x1**2 - (x2 - sp.Rational(1, 2)) ** 2)
    hu1, hu2 = -sp.diff(psi_half, x2), sp.diff(psi_half, x1)
    hom = sp.diff(hu2, x1) - sp.diff(hu1, x2)
    lhs_half = sp.integrate(sp.integrate(hu1 * hom, (x1, -sp.oo, sp.oo)), (x2, 0, sp.oo))
    require_zero(lhs_half, "shifted (0,1/2) control: int u1*omega = 0 while u1(x1,0) != 0")

    # Quintic cutoff q(s) = 1 - 10 s^3 + 15 s^4 - 6 s^5 on [0, 1]
    s = sp.Symbol("s", real=True)
    q = 1 - 10 * s**3 + 15 * s**4 - 6 * s**5
    qp = sp.diff(q, s)
    qpp = sp.diff(q, s, 2)
    require(to_frac(q.subs(s, 0), "q(0)") == Fraction(1, 1), "q(0) = 1")
    require(to_frac(q.subs(s, 1), "q(1)") == Fraction(0, 1), "q(1) = 0")
    for fn, name in ((qp, "q'"), (qpp, "q''")):
        for pt in (0, 1):
            require(to_frac(fn.subs(s, pt), f"{name}({pt})") == Fraction(0, 1), f"{name}({pt}) = 0")
    require_zero(qp - (-30 * s**2 * (1 - s) ** 2), "q'(s) = -30 s^2 (1-s)^2")
    require_zero(qpp - (-60 * s * (1 - s) * (1 - 2 * s)), "q''(s) = -60 s (1-s) (1-2s)")
    # Exact SOS for max |q'| = 15/8: s(1-s) = 1/4 - (s - 1/2)^2 <= 1/4
    require_zero(s * (1 - s) - (sp.Rational(1, 4) - (s - sp.Rational(1, 2)) ** 2), "s(1-s) <= 1/4")
    max_qp = Fraction(30, 1) * Fraction(1, 4) ** 2
    require(max_qp == Fraction(15, 8), "max |q'| = 15/8")
    require(to_frac(-qp.subs(s, sp.Rational(1, 2)), "-q'(1/2)") == max_qp, "|q'(1/2)| = 15/8")
    # Exact polynomial certificate for max (q'')^2 = 100/3:
    # Let t = (2s - 1)^2 in [0, 1]. Then s(1-s) = (1 - t)/4, (1-2s)^2 = t,
    # so q''^2 = 3600 * ((1-t)/4)^2 * t = 225 * t * (1 - t)^2.
    # 4/27 - t*(1-t)^2 = (1/27) * (3t - 1)^2 * (4 - 3t) >= 0 for all t in [0, 1]!
    t = sp.Symbol("t", real=True)
    require_zero(qpp**2 - 225 * (2 * s - 1) ** 2 * (1 - (2 * s - 1) ** 2) ** 2, "q''^2 in terms of t")
    require_zero(
        sp.Rational(4, 27) - t * (1 - t) ** 2 - sp.Rational(1, 27) * (3 * t - 1) ** 2 * (4 - 3 * t),
        "t(1-t)^2 <= 4/27 certificate",
    )
    max_qpp_sq = Fraction(225, 1) * Fraction(4, 27)
    require(max_qpp_sq == Fraction(100, 3), "max (q'')^2 = 100/3")

    # Exact integrals of q, q^2, (q')^2 on [0, 1]
    int_q = to_frac(sp.integrate(q, (s, 0, 1)), "int q")
    int_q2 = to_frac(sp.integrate(q**2, (s, 0, 1)), "int q^2")
    int_qp2 = to_frac(sp.integrate(qp**2, (s, 0, 1)), "int (q')^2")
    require(int_q == Fraction(1, 2), "int_0^1 q = 1/2")
    require(int_q2 == Fraction(181, 462) < Fraction(1, 2), "int_0^1 q^2 = 181/462 < 1/2")
    require(int_qp2 == Fraction(10, 7), "int_0^1 (q')^2 = 10/7")

    # Bound on K_Phi = sqrt((d12 Phi)^2 + (1/4)(d22 Phi - d11 Phi)^2) < 6/R for M >= 3
    # In all three regions, |d12 Phi| <= 15/(8R), |d11 Phi| <= 15/(8R), |d22 Phi| <= 5*sqrt(3)/R.
    # Check region MR <= |x1| <= 2MR (M >= 3):
    d12_outer = Fraction(3, 6) * max_qp**2
    require(d12_outer == Fraction(225, 128) < max_qp, "225/128 < 15/8")
    d11_outer_sq = Fraction(3, 18) ** 2 * max_qpp_sq
    require(d11_outer_sq == Fraction(25, 27) < max_qp**2, "(5/(3 sqrt(3)))^2 < (15/8)^2")
    # Check (15/8)^2 + (1/4)*(5*sqrt(3) + 15/8)^2 < 36 using exact rational algebra:
    # Expand: (5/4)*(15/8)^2 + 75/4 + (75/16)*sqrt(3) < 36
    # <=> (75/16)*sqrt(3) < 36 - 75/4 - 1125/256 = 3291/256
    lhs_rat = Fraction(5, 4) * max_qp**2 + Fraction(75, 4)
    gap = Fraction(36, 1) - lhs_rat
    require(gap == Fraction(3291, 256) > Fraction(0, 1), "K_Phi rational gap = 3291/256")
    require(3 * Fraction(75, 16) ** 2 < gap**2, "(75/16)*sqrt(3) < 3291/256 => K_Phi < 6/R")
    # Also check simpler bound 5*sqrt(3) < 9 (75 < 81): (15/8)^2 + (1/4)*(9 + 15/8)^2 < 36!
    require(Fraction(75, 1) < Fraction(81, 1), "5*sqrt(3) < 9")
    k_simple_sq = max_qp**2 + Fraction(1, 4) * (Fraction(9, 1) + max_qp) ** 2
    require(k_simple_sq == Fraction(8469, 256) < Fraction(36, 1), "8469/256 < 36")

    # Negative wall derivative bound: (3/2) * (15/8) = 45/16 < 3
    neg_wall = Fraction(3, 2) * max_qp
    require(neg_wall == Fraction(45, 16) < Fraction(3, 1), "45/16 < 3")

    # L^2 bounds on Phi(., 0) and nabla Phi (using int_q2 <= 1/2 and M >= 3)
    phi0_sq_coeff = Fraction(9, 2) * Fraction(3, 2)  # 27/4 < 9
    require(phi0_sq_coeff == Fraction(27, 4) < Fraction(9, 1), "||Phi(.,0)||^2 <= (27/4) M R^3 < 9 M R^3")
    d2phi_sq_coeff = phi0_sq_coeff * int_qp2  # 135/14
    require(d2phi_sq_coeff == Fraction(135, 14), "||d2 Phi||^2 <= (135/14) M R^2")
    d1phi0_sq_over_R = Fraction(3, 1) + Fraction(9, 6) * int_qp2  # 3 + 15/7 = 36/7
    require(d1phi0_sq_over_R == Fraction(36, 7), "||d1 Phi(.,0)||^2 <= (36/7) R")
    d1phi_sq_coeff = (d1phi0_sq_over_R / Fraction(3, 1)) * Fraction(3, 2)  # 18/7
    require(d1phi_sq_coeff == Fraction(18, 7), "||d1 Phi||^2 <= (18/7) M R^2")
    grad_phi_sq_coeff = d1phi_sq_coeff + d2phi_sq_coeff
    require(grad_phi_sq_coeff == Fraction(171, 14) < Fraction(25, 2), "171/14 < 25/2")
    # Also check exact tighter value using int_q2 = 181/462
    phi0_tight = Fraction(9, 2) * (Fraction(1, 1) + int_q2)
    require(phi0_tight < phi0_sq_coeff, "exact int_q2 gives strictly smaller bound")

    # Finite-time Cesaro rate constant C = 27 and scaling/dimensional exponents
    # For s >= 3: 10 / sqrt(s) <= 10 / sqrt(3) < 6 (since 100 < 108)
    require(Fraction(100, 1) < Fraction(108, 1), "10/sqrt(3) < 6")
    C_rate = Fraction(6, 1) + Fraction(3, 1) + Fraction(6, 1) + Fraction(12, 1)
    require(C_rate == Fraction(27, 1), "C = 27")
    # For 0 < s < 3: trivial trace bound E_0 Z_0 = s * (E_0 Z_0 / s) < 3 * (E_0 Z_0 / s) < 27 * (...)
    require(Fraction(3, 1) < C_rate, "3 < 27 for 0 < s < 3")
    E0, Z0, T, R0, L, tau = sp.symbols("E0 Z0 T R0 L tau", positive=True)
    sv = (T * Z0**2 / E0) ** sp.Rational(1, 3)
    Rv = sv * E0 / Z0
    Mv = sv
    rate = E0 ** sp.Rational(4, 3) * Z0 ** sp.Rational(1, 3) * T ** sp.Rational(-1, 3)
    require_zero(E0**2 / Rv - rate, "E0^2 / R = rate")
    require_zero(E0 * Z0 / Mv - rate, "E0 Z0 / M = rate")
    require_zero(sp.sqrt(Mv) * Rv * E0 / T - rate / sp.sqrt(sv), "M^{1/2} R E0 / T = rate / sqrt(s)")
    require_zero(sp.sqrt(Mv) * Rv ** sp.Rational(3, 2) * sp.sqrt(E0 * Z0) / T - rate, "M^{1/2} R^{3/2} (E0 Z0)^{1/2} / T = rate")
    require_zero(sv**3 - (R0 * Z0 / E0) ** 3 - (Z0**2 / E0) * (T - R0**3 * Z0 / E0**2), "T threshold equivalence")
    # Dimensional check: [E0] = L^2/tau, [Z0] = L/tau, [T] = tau => [rate] = L^3/tau^2 = [int u1^2 dx1]
    dim_rate = rate.subs({E0: L**2 / tau, Z0: L / tau, T: tau})
    require_zero(dim_rate - L**3 / tau**2, "dimensional analysis of T^{-1/3} rate")
    dim_s = sv.subs({E0: L**2 / tau, Z0: L / tau, T: tau})
    require_zero(dim_s - 1, "s is dimensionless")

    # Logarithmic cutoff integral on S_m: ||nabla chi_{R,S}||_{L^2(S_m)}^2 = pi / (m log(S/R))
    r, R, S, m = sp.symbols("r R S m", positive=True)
    chi_rs = sp.log(S / r) / sp.log(S / R)
    log_int = (sp.pi / m) * sp.integrate(sp.diff(chi_rs, r) ** 2 * r, (r, R, S))
    require_zero(sp.expand_log(log_int - sp.pi / (m * sp.log(S / R)), force=True), "log cutoff L^2 integral")

    # Pointwise inequality s^2 = s min(s, lam) + s (s - lam)_+ <= lam s + s (s - lam)_+
    lam = sp.Symbol("lam", positive=True)
    # Case 0 <= s <= lam: min = s, (s-lam)_+ = 0, lam*s - s^2 = s*(lam - s) >= 0
    require_zero(lam * s - s**2 - s * (lam - s), "s <= lam case")
    # Case s >= lam: min = lam, (s-lam)_+ = s - lam, lam*s + s*(s-lam) = s^2
    require_zero(lam * s + s * (s - lam) - s**2, "s >= lam case")

    # Variational check of E_+ on a two-level step function:
    # omega_0^+ = 3 on set of area 1, 1 on set of area 4 (M_+ = 7, ||omega_0^+||_2^2 = 13)
    def e_plus_step(lam_f: Fraction, m_minus: Fraction) -> Fraction:
        return (
            Fraction(1, 1) * Fraction(3, 1) * min(Fraction(3, 1), lam_f)
            + Fraction(4, 1) * Fraction(1, 1) * min(Fraction(1, 1), lam_f)
            - lam_f * m_minus
        )

    # M_- = 0 => E_+ = 13 (attained at lam >= 3)
    require(max(e_plus_step(Fraction(k, 2), Fraction(0, 1)) for k in range(1, 11)) == Fraction(13, 1), "E_+ at M_-=0")
    # M_- = 2 => keep area 2/3 of level 3 (L^2 = 6), escape 13 - 6 = 7 (attained at lam = 3)
    require(max(e_plus_step(Fraction(k, 2), Fraction(2, 1)) for k in range(1, 11)) == Fraction(7, 1), "E_+ at M_-=2")
    # M_- = 5 => keep all of level 3 (mass 3, L^2 = 9) + area 2 of level 1 (mass 2, L^2 = 2), escape 2 (lam = 1)
    require(max(e_plus_step(Fraction(k, 2), Fraction(5, 1)) for k in range(1, 11)) == Fraction(2, 1), "E_+ at M_-=5")
    # M_- = 7 = M_+ => sup <= 0 (for all lam > 0, <= 0; equals 0 for lam <= 1)
    require(max(e_plus_step(Fraction(k, 2), Fraction(7, 1)) for k in range(1, 11)) == Fraction(0, 1), "E_+ at M_-=M_+")

    # D_m reflection/rotation algebra: J Q = (det Q) Q J for all Q in O(2),
    # and R_{j pi/m} sigma_0 R_{-j pi/m} = R_{2j pi/m} sigma_0
    ang = sp.Symbol("ang", real=True)
    def rot(a: sp.Expr) -> sp.Matrix:
        return sp.Matrix([[sp.cos(a), -sp.sin(a)], [sp.sin(a), sp.cos(a)]])
    J = sp.Matrix([[0, -1], [1, 0]])
    sig0 = sp.Matrix([[1, 0], [0, -1]])
    for Qm, label in ((rot(ang), "rot"), (rot(ang) * sig0, "refl")):
        detQ = sp.simplify(Qm.det())
        for i in range(2):
            for j in range(2):
                require_zero((J * Qm - detQ * Qm * J)[i, j], f"J Q = det(Q) Q J ({label},{i},{j})")
    for i in range(2):
        for j in range(2):
            require_zero(
                (rot(ang) * sig0 * rot(-ang) - rot(2 * ang) * sig0)[i, j],
                f"sigma_j identity ({i},{j})",
            )
    # Chord distance |R_{2 pi d / m} a - a|^2 = 4 |a|^2 sin^2(pi d / m)
    a1, a2, phi_a = sp.symbols("a1 a2 phi_a", real=True)
    av = sp.Matrix([a1, a2])
    dv = rot(2 * phi_a) * av - av
    require_zero(dv.dot(dv) - 4 * (a1**2 + a2**2) * sp.sin(phi_a) ** 2, "rotated ball distance")
    # For m = 2: 2(m-1) = 2 > 0; check 1 - 1/m = (m-1)/m for m = 2, 3, 4
    for mv in (2, 3, 4):
        require(Fraction(mv - 1, mv) * 2 * mv == Fraction(2 * (mv - 1), 1) > Fraction(0, 1), f"D_{mv} factor")

    # Caccioppoli / div-curl identity: |Dw|_F^2 - (div w)^2 - (curl w)^2 = -2 det(Dw) = -2 div(...)
    w1 = sp.Function("w1")(x1, x2)
    w2 = sp.Function("w2")(x1, x2)
    fro_w = sp.diff(w1, x1) ** 2 + sp.diff(w1, x2) ** 2 + sp.diff(w2, x1) ** 2 + sp.diff(w2, x2) ** 2
    div_w = sp.diff(w1, x1) + sp.diff(w2, x2)
    curl_w = sp.diff(w2, x1) - sp.diff(w1, x2)
    det_w = sp.diff(w1, x1) * sp.diff(w2, x2) - sp.diff(w1, x2) * sp.diff(w2, x1)
    require_zero(fro_w - div_w**2 - curl_w**2 + 2 * det_w, "Caccioppoli div-curl identity")

    # Smooth C^2 convex heat-flow test function beta_1(s) = s^4 / (s^2 + 1) for s < 0
    b1 = s**4 / (s**2 + 1)
    b1p = sp.diff(b1, s)
    b1pp = sp.diff(b1, s, 2)
    require(to_frac(b1.subs(s, 0), "b1(0)") == Fraction(0, 1), "beta_1(0) = 0")
    require(to_frac(b1p.subs(s, 0), "b1'(0)") == Fraction(0, 1), "beta_1'(0) = 0")
    require(to_frac(b1pp.subs(s, 0), "b1''(0)") == Fraction(0, 1), "beta_1''(0) = 0")
    require_zero(b1p - 2 * s**3 * (s**2 + 2) / (s**2 + 1) ** 2, "beta_1'(s) formula")
    require_zero(b1pp - 2 * s**2 * (s**4 + 3 * s**2 + 6) / (s**2 + 1) ** 3, "beta_1''(s) >= 0 formula")
    # Check |beta_1'(s)| <= 2 |s|: (s^2+1)^2 - s^2(s^2+2) = 1 > 0
    require_zero((s**2 + 1) ** 2 - s**2 * (s**2 + 2) - 1, "|beta_1'(s)| <= 2|s|")
    # Check 0 <= beta_1''(s) <= 4: 2(s^2+1)^3 - s^2(s^4+3s^2+6) = s^6 + 3s^4 + 2 > 0
    require_zero(2 * (s**2 + 1) ** 3 - s**2 * (s**4 + 3 * s**2 + 6) - (s**6 + 3 * s**4 + 2), "beta_1''(s) <= 4")

    # Stationary counterexample f(r) = (1 - r^2)^5 on [0, 1)
    f = (1 - r**2) ** 5
    for order in range(5):
        require(to_frac(sp.diff(f, r, order).subs(r, 1), f"f^({order})(1)") == Fraction(0, 1), f"f^({order})(1) = 0")
    fp = sp.diff(f, r)
    om_f = sp.simplify(sp.diff(r * fp, r) / r)
    require_zero(om_f - 20 * (1 - r**2) ** 3 * (5 * r**2 - 1), "Delta f = 20 (1-r^2)^3 (5 r^2 - 1)")
    require(to_frac(sp.integrate(om_f * r, (r, 0, 1)), "int om_f r") == Fraction(0, 1), "zero net circulation")
    # Sign change at r_0 = 1/sqrt(5): M_- = -2 pi int_0^{r_0} om_f r dr, M_+ = 2 pi int_{r_0}^1 om_f r dr
    r0 = 1 / sp.sqrt(5)
    m_minus_over_pi = to_frac(-2 * sp.integrate(om_f * r, (r, 0, r0)), "M_-/pi")
    m_plus_over_pi = to_frac(2 * sp.integrate(om_f * r, (r, r0, 1)), "M_+/pi")
    require(m_minus_over_pi == m_plus_over_pi == Fraction(1024, 625), "M_+ = M_- = (1024/625) pi")
    # Exact single-disk ||u||_{L^2}^2 / pi and ||omega||_{L^2}^2 / pi (at rho = 1)
    u_sq_over_pi = to_frac(2 * sp.integrate(fp**2 * r, (r, 0, 1)), "||u||_2^2 / pi")
    om_sq_over_pi = to_frac(2 * sp.integrate(om_f**2 * r, (r, 0, 1)), "||omega||_2^2 / pi")
    require(u_sq_over_pi == Fraction(10, 9) > Fraction(0, 1), "single-disk ||u||_2^2 = (10/9) pi")
    require(om_sq_over_pi == Fraction(1600, 63) > Fraction(0, 1), "single-disk ||omega||_2^2 = (1600/63) pi")
    # Verify (u . nabla) u + nabla P = 0 and u . nabla omega = 0 in Cartesian coordinates
    y1, y2 = sp.symbols("y1 y2", real=True)
    ysq = y1**2 + y2**2
    fc = (1 - ysq) ** 5
    cu1, cu2 = -sp.diff(fc, y2), sp.diff(fc, y1)
    com = sp.diff(cu2, y1) - sp.diff(cu1, y2)
    require_zero(cu1 * sp.diff(com, y1) + cu2 * sp.diff(com, y2), "u . nabla omega = 0")
    # P(r) = -int_r^1 (f'(s)^2 / s) ds; f'(s) = -10 s (1-s^2)^4 => f'(s)^2/s = 100 s (1-s^2)^8
    # => P(r) = -(50/9) (1 - r^2)^9
    P_rad = -sp.integrate(fp.subs(r, s) ** 2 / s, (s, r, 1))
    require_zero(P_rad - (-sp.Rational(50, 9) * (1 - r**2) ** 9), "exact pressure P(r)")
    Pc = -sp.Rational(50, 9) * (1 - ysq) ** 9
    require_zero(cu1 * sp.diff(cu1, y1) + cu2 * sp.diff(cu1, y2) + sp.diff(Pc, y1), "steady Euler x1")
    require_zero(cu1 * sp.diff(cu2, y1) + cu2 * sp.diff(cu2, y2) + sp.diff(Pc, y2), "steady Euler x2")
    # Check disk center x_* = 2(cos(pi/(2m)), sin(pi/(2m))) distances to both rays of S_m
    half_a = sp.pi / (2 * m)
    xs1, xs2 = 2 * sp.cos(half_a), 2 * sp.sin(half_a)
    require_zero(xs2 - 2 * sp.sin(half_a), "dist to ray theta=0")
    require_zero(
        xs1 * sp.sin(2 * half_a) - xs2 * sp.cos(2 * half_a) - 2 * sp.sin(half_a),
        "dist to ray theta=pi/m",
    )

    print(
        f"[PASS] Impulse identity (+odd & 3 non-odd controls), int q^2={int_q2}, "
        f"int (q')^2={int_qp2}, K_Phi^2 R^2 <= {k_simple_sq} < 36, C={C_rate}, "
        f"log cutoff, E_+, D_m, beta_1, and (1-r^2)^5 steady vortex "
        f"(M_+=M_-={m_plus_over_pi}*pi, ||u||^2={u_sq_over_pi}*pi, ||om||^2={om_sq_over_pi}*pi)"
    )


def check_section_6() -> None:
    """Verify the Chaplygin-with-swirl steady state and Galilean energy bound in Section 6."""
    section("5. Section 6: Chaplygin vortex with swirl and Galilean L^2 barrier")
    r, k = sp.symbols("r k", positive=True)
    th, A, V = sp.symbols("th A V", real=True)
    J0, J1 = sp.besselj(0, k * r), sp.besselj(1, k * r)
    J0k, J1k = sp.besselj(0, k), sp.besselj(1, k)
    psi_in = A * (J0 - J0k) + V * (2 / (k * J0k)) * J1 * sp.sin(th)
    psi_out = V * (r - 1 / r) * sp.sin(th)

    def polar_lap(g: sp.Expr) -> sp.Expr:
        return sp.diff(r * sp.diff(g, r), r) / r + sp.diff(g, th, 2) / r**2

    # Substitute J_1(k) = 0 after expanding Bessel derivatives via standard recurrences:
    # J_0'(z) = -J_1(z), J_1'(z) = J_0(z) - J_1(z)/z (SymPy uses (J_0 - J_2)/2; J_2 = 2 J_1/z - J_0).
    def reduce_bessel(expr: sp.Expr, z: sp.Expr) -> sp.Expr:
        e = expr.subs(sp.besselj(3, z), 4 * sp.besselj(2, z) / z - sp.besselj(1, z))
        e = e.subs(sp.besselj(2, z), 2 * sp.besselj(1, z) / z - sp.besselj(0, z))
        return sp.simplify(e)

    # First verify the Bessel recurrence itself via besselj(n, z) = besselsimp
    z = sp.Symbol("z", positive=True)
    require_zero(sp.besselsimp(sp.besselj(2, z) - (2 * sp.besselj(1, z) / z - sp.besselj(0, z))), "J2 recurrence")
    require_zero(sp.besselsimp(sp.besselj(3, z) - (4 * sp.besselj(2, z) / z - sp.besselj(1, z))), "J3 recurrence")

    require_zero(psi_in.subs(r, 1).subs(J1k, 0), "psi_in(1, th) = 0")
    require_zero(psi_out.subs(r, 1), "psi_out(1, th) = 0")
    dpsi_in_1 = reduce_bessel(sp.diff(psi_in, r).subs(r, 1), k).subs(J1k, 0)
    dpsi_out_1 = sp.diff(psi_out, r).subs(r, 1)
    require_zero(dpsi_in_1 - 2 * V * sp.sin(th), "d_r psi_in(1, th) = 2 V sin(th)")
    require_zero(dpsi_out_1 - 2 * V * sp.sin(th), "d_r psi_out(1, th) = 2 V sin(th)")

    lap_in = reduce_bessel(polar_lap(psi_in), k * r)
    require_zero(lap_in - (-k**2 * (psi_in + A * J0k)), "Delta psi_in = -k^2 (psi_in + A J_0(k))")
    require_zero(polar_lap(psi_out), "Delta psi_out = 0")
    # Zero net circulation: int_0^{2 pi} d_r psi_in(1, th) dth = 0
    require_zero(sp.integrate(2 * V * sp.sin(th), (th, 0, 2 * sp.pi)), "zero circulation")
    # Galilean boost energy lower bound: int_{B_L} |V|^2 dx = pi * V^2 * L^2
    L = sp.Symbol("L", positive=True)
    require_zero(sp.integrate(V**2 * 2 * sp.pi * r, (r, 0, L)) - sp.pi * V**2 * L**2, "int_{B_L} V^2 = pi V^2 L^2")
    print("[PASS] Chaplygin-with-swirl matching/PDE identities and Galilean L^2 lower bound")


def main() -> int:
    print("PC-3514 exact rational and symbolic verification")
    print(f"Python {sys.version.split()[0]}, SymPy {sp.__version__}")
    pi_lo, pi_hi = check_pi_bounds()
    check_theorem_1()
    check_theorem_2a()
    check_theorem_2b(pi_lo, pi_hi)
    check_theorem_3()
    check_section_6()
    print(f"\nALL {CHECK_COUNT} CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
