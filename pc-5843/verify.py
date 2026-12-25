#!/usr/bin/env python3
"""Standalone exact symbolic and rational verification for PC-5843.

Classification and uniqueness of supersymmetric black holes in five-dimensional
gauged supergravity without toroidal symmetry (minimal and U(1)^3 STU models).

Uses exact SymPy symbolic algebra and exact rational arithmetic (Fraction)
only; zero uncertified floating-point operations, zero assert statements, zero
network/subprocess/file I/O.
"""

from fractions import Fraction
import sympy as sp

CHECKS = 0


def require(cond, msg):
    """Strict boolean guard (no assert; rejects truthy non-bools)."""
    global CHECKS
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}) in {msg}")
    if not cond:
        raise RuntimeError(f"Check failed: {msg}")
    CHECKS += 1


def verify_section_1():
    """Theorem 1: SU(2,2) orbit classes, f_infty=0 branch charge vanishing, interior null-locus trichotomy."""
    I = sp.I
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -I], [I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    I2 = sp.eye(2)
    I4 = sp.eye(4)
    Z4 = sp.zeros(4, 4)

    gam0 = sp.kronecker_product(I * s2, I2)
    gam1 = sp.kronecker_product(s1, s1)
    gam2 = sp.kronecker_product(s1, s2)
    gam3 = sp.kronecker_product(s1, s3)
    gam4 = sp.kronecker_product(s3, I2)
    gam = [gam0, gam1, gam2, gam3, gam4]
    eta5 = [-1, 1, 1, 1, 1]

    for a in range(5):
        for b in range(5):
            ac = gam[a] * gam[b] + gam[b] * gam[a]
            exp = 2 * eta5[a] * I4 if a == b else Z4
            require(bool(ac == exp), f"Clifford relation ({a},{b})")

    A = I * gam0
    require(bool(A.H == A), "Dirac adjoint A is Hermitian")
    for a in range(5):
        require(bool(A * gam[a] * A.inv() == -gam[a].H), f"Dirac adjoint gamma_{a}")

    eta6 = sp.diag(-1, -1, 1, 1, 1, 1)
    Sig = [[Z4 for _ in range(6)] for _ in range(6)]
    for a in range(5):
        Sig[0][a + 1] = sp.Rational(1, 2) * gam[a]
        Sig[a + 1][0] = -sp.Rational(1, 2) * gam[a]
        for b in range(5):
            if a != b:
                Sig[a + 1][b + 1] = sp.Rational(1, 4) * (gam[a] * gam[b] - gam[b] * gam[a])

    for P in range(6):
        for Q in range(6):
            M = I * A * Sig[P][Q]
            require(bool(M.H == M), f"i*A*Sig[{P},{Q}] Hermitian")

    # 1.1 Symbolic 8-real-variable identity K * eta6 * K = -(f_inf^2 / 4) * eta6
    xs = sp.symbols("x0:4", real=True)
    ys = sp.symbols("y0:4", real=True)
    eps = sp.Matrix([xs[k] + I * ys[k] for k in range(4)])
    f_inf = sp.expand((eps.H * A * eps)[0, 0])
    K = sp.Matrix(6, 6, lambda P, Q: sp.expand((I * eps.H * A * Sig[P][Q] * eps)[0, 0]))
    for P in range(6):
        for Q in range(6):
            require(bool(sp.expand(K[P, Q] + K[Q, P]) == 0), f"K skew ({P},{Q})")
            lhs = sp.expand(sum(K[P, R] * eta6[R, R] * K[R, Q] for R in range(6)))
            rhs = sp.expand(-sp.Rational(1, 4) * f_inf**2 * eta6[P, Q])
            require(bool(sp.expand(lhs - rhs) == 0), f"K*eta6*K identity ({P},{Q})")

    # 1.2 Three SU(2,2) orbits (f_inf > 0, f_inf < 0, f_inf = 0)
    orbit_reps = [
        ("f>0", {xs[0]: 1, xs[1]: 0, xs[2]: 0, xs[3]: 0, ys[0]: 0, ys[1]: 0, ys[2]: -1, ys[3]: 0}, 2, 6),
        ("f<0", {xs[0]: 1, xs[1]: 0, xs[2]: 0, xs[3]: 0, ys[0]: 0, ys[1]: 0, ys[2]: 1, ys[3]: 0}, -2, 6),
        ("f=0", {xs[0]: 1, xs[1]: 0, xs[2]: 1, xs[3]: 0, ys[0]: 0, ys[1]: 0, ys[2]: 0, ys[3]: 0}, 0, 2),
    ]
    for label, sub, f_exp, r_exp in orbit_reps:
        fv = sp.simplify(f_inf.subs(sub))
        Kv = K.subs(sub)
        require(bool(fv == f_exp), f"Orbit {label} f_inf")
        require(bool(Kv.rank() == r_exp), f"Orbit {label} rank(K)")
        if f_exp == 0:
            Kup = eta6 * Kv
            require(bool(Kup * Kup == sp.zeros(6, 6)), "Null orbit (eta6*K)^2 = 0")
            # Every pair of columns of Kup is eta6-orthogonal (totally isotropic 2-plane)
            for c1 in range(6):
                for c2 in range(6):
                    ip = (Kup.col(c1).T * eta6 * Kup.col(c2))[0, 0]
                    require(bool(ip == 0), f"Null orbit isotropic ({c1},{c2})")

    # 1.3 Poincare-ESU boundary conformal blow-up at null lightcone gamma
    # Projective null-Poincare map on the R^{2,4} lightcone (-X_{-1}^2 - X_0^2 + X_1^2 + X_2^2 + X_3^2 + X_4^2 = 0):
    #   X^{-1} = cos(t), X^0 = sin(t), X^1..X^4 = x1..x4 (x1^2+x2^2+x3^2+x4^2 = 1)
    #   Omega = X^1 - X^0 = x1 - sin(t) != 0, u = (x2 - cos(t)) / Omega, v = (x2 + cos(t)) / Omega,
    #   y2 = x3 / Omega, y3 = x4 / Omega  =>  ds^2_{ESU} = Omega^2 (du dv + dy2^2 + dy3^2).
    t, x1, x3, x4, ep, Y2, Y3 = sp.symbols("t x1 x3 x4 ep Y2 Y3", real=True)
    ct, st = sp.symbols("ct st", positive=True)  # ct = cos(t0) > 0, st = sin(t0), ct^2 + st^2 = 1
    # Use local ESU coords (t, x1, x3, x4) with x2 = sqrt(1 - x1^2 - x3^2 - x4^2):
    x2 = sp.sqrt(1 - x1**2 - x3**2 - x4**2)
    Om = x1 - sp.sin(t)
    u_map = (x2 - sp.cos(t)) / Om
    v_map = (x2 + sp.cos(t)) / Om
    y2_map = x3 / Om
    y3_map = x4 / Om

    esu_coords = [t, x1, x3, x4]
    mink_maps = [u_map, v_map, y2_map, y3_map]
    J_mat = sp.Matrix(4, 4, lambda a, b: sp.diff(mink_maps[a], esu_coords[b]))

    # Check conformal metric identity: J^T * g_Mink * J == Om^{-2} * g_ESU
    # where g_Mink = [[0, 1/2, 0, 0], [1/2, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]] (du dv + dy2^2 + dy3^2)
    # and g_ESU = diag(-1, 1, 1, 1) + (dx2)^2 (with dx2 = (-x1 dx1 - x3 dx3 - x4 dx4)/x2).
    g_Mink = sp.Matrix([
        [0, sp.Rational(1, 2), 0, 0],
        [sp.Rational(1, 2), 0, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])
    dx2_vec = sp.Matrix([0, -x1 / x2, -x3 / x2, -x4 / x2])
    g_ESU = sp.diag(-1, 1, 1, 1) + dx2_vec * dx2_vec.T
    # Verify at a generic rational point (sin t = 3/5, cos t = 4/5, x1 = 4/5, x3 = 1/5, x4 = 2/5 => x2 = sqrt(1 - 21/25) = 2/5):
    # Verify at a general rational point and symbolically at x4 = 0.
    pt_conf = {sp.sin(t): sp.Rational(3, 5), sp.cos(t): sp.Rational(4, 5),
               x1: sp.Rational(4, 5), x3: sp.Rational(1, 5), x4: sp.Rational(2, 5)}
    lhs_conf = sp.simplify((J_mat.T * g_Mink * J_mat).subs(pt_conf))
    rhs_conf = sp.simplify((g_ESU / Om**2).subs(pt_conf))
    require(bool(lhs_conf == rhs_conf), "Poincare-ESU conformal metric identity at rational point")
    # Also verify symbolically at general (t, x1, x3, x4):
    # Simplify numerator of (Om^2 * J^T g_Mink J - g_ESU) at x4 = 0 (general 3-var check):
    diff_conf_sym = (Om**2 * J_mat.T * g_Mink * J_mat - g_ESU).subs(x4, 0)
    for a in range(4):
        for b in range(4):
            require(bool(sp.simplify(diff_conf_sym[a, b]) == 0), f"Conformal metric sym ({a},{b})")

    # Approach curve gamma: t = t0, x1 = sin(t0) + ep, x3 = ep*Y2, x4 = ep*Y3, ep -> 0^+-
    # Substitute sin(t) -> st, cos(t) -> ct (with st^2 = 1 - ct^2, ct > 0).
    # Note x2 = sqrt(1 - (st + ep)^2 - ep^2*(Y2^2 + Y3^2)) = sqrt(ct^2 - 2*st*ep - ep^2*(1 + Y2^2 + Y3^2))
    # Expand u_map, v_map, y2_map, y3_map and J_mat in powers of ep using exact substitution.
    sub_curve = {
        sp.sin(t): st,
        sp.cos(t): ct,
        x1: st + ep,
        x3: ep * Y2,
        x4: ep * Y3,
    }
    def sub_on_curve(expr):
        e = expr.subs(sub_curve)
        e = e.subs(1 - (st + ep)**2 - ep**2 * Y2**2 - ep**2 * Y3**2, ct**2 - 2 * st * ep - ep**2 * (1 + Y2**2 + Y3**2))
        return e

    u_lim = sp.simplify(sp.series(sub_on_curve(u_map), ep, 0, 1).removeO())
    y2_lim = sp.simplify(sub_on_curve(y2_map))
    y3_lim = sp.simplify(sub_on_curve(y3_map))
    v_lead = sp.simplify(sp.series(ep * sub_on_curve(v_map), ep, 0, 1).removeO())
    require(bool(sp.simplify(u_lim + st / ct) == 0), "u -> -tan(t0) along approach curve")
    require(bool(y2_lim == Y2 and y3_lim == Y3), "(y2, y3) = (Y2, Y3) along approach curve")
    require(bool(v_lead == 2 * ct), "ep * v -> 2*cos(t0) along approach curve")

    # Scaled Jacobian L = diag(1, ep^2, ep, ep) * J |_{ep -> 0}:
    scales = [sp.Integer(1), ep**2, ep, ep]
    L_mat = sp.Matrix(4, 4, lambda a, b: sp.simplify(
        sp.series(scales[a] * sub_on_curve(J_mat[a, b]), ep, 0, 1).removeO().subs(st**2, 1 - ct**2)
    ))
    detL = sp.simplify(L_mat.det().subs(st**2, 1 - ct**2))
    require(bool(sp.simplify(detL - 2 / ct) == 0), "det(L) == +2 / cos(t0) != 0")

    # Boundedness of T_ESU = ep^{-2} J^T T_Mink J and J_ESU = ep^{-2} J^T J_Mink:
    T_Mink = sp.zeros(4, 4)
    t_list = []
    for a in range(4):
        for b in range(a, 4):
            sym = sp.Symbol(f"T_{a}{b}")
            t_list.append(sym)
            T_Mink[a, b] = sym
            T_Mink[b, a] = sym

    J_ser = sp.Matrix(4, 4, lambda a, b: sp.series(sub_on_curve(J_mat[a, b]), ep, 0, 2).removeO().subs(st**2, 1 - ct**2))
    # Extract exact coefficients of ep^{-k} (k >= 2) in ep^{-2} * J_ser^T * T_Mink * J_ser;
    # since J_ser is exact through O(ep^1) with poles up to ep^{-2}, all poles of order k >= 2 are exact.
    T_esu_ser = sp.expand(ep**(-2) * J_ser.T * T_Mink * J_ser)
    eqs_T = []
    for a in range(4):
        for b in range(a, 4):
            p_ab = sp.expand(T_esu_ser[a, b])
            for k in range(2, 7):
                c = sp.simplify(p_ab.coeff(ep, -k).subs(st**2, 1 - ct**2))
                if c != 0:
                    eqs_T.append(c)
    sol_T = sp.linsolve(eqs_T, t_list)
    require(bool(sol_T == sp.FiniteSet(tuple([0] * 10))), "Boundedness of T_ESU forces all 10 T_Mink = 0")

    # Same for current J_ESU = ep^{-2} J^T J_Mink (all 4 components forced to 0 by ep^{-k}, k >= 2):
    j_list = list(sp.symbols("J0:4"))
    J_esu_ser = sp.expand(ep**(-2) * J_ser.T * sp.Matrix(j_list))
    eqs_J = []
    for a in range(4):
        for k in range(2, 5):
            c = sp.simplify(J_esu_ser[a, 0].coeff(ep, -k).subs(st**2, 1 - ct**2))
            if c != 0:
                eqs_J.append(c)
    sol_J = sp.linsolve(eqs_J, j_list)
    require(bool(sol_J == sp.FiniteSet(tuple([0] * 4))), "Boundedness of J_ESU forces all 4 J_Mink = 0")

    # 1.4 STU scalar identity Q_{IJ} X^I X^J = 3/2 and 1510.01380 topological soliton evanescent ergosurface
    X1, X2 = sp.symbols("X1 X2", positive=True)
    X3 = 1 / (X1 * X2)
    Xv = [X1, X2, X3]
    # C_{IJK} = |eps_{IJK}|, X_I = (1/6) C_{IJK} X^J X^K = (1/3) / X^I
    X_low = [sp.Rational(1, 3) / Xv[i] for i in range(3)]
    require(bool(sp.simplify(sum(Xv[i] * X_low[i] for i in range(3)) - 1) == 0), "X^I X_I == 1")
    Q_mat = sp.Matrix(3, 3, lambda i, j: sp.Rational(9, 2) * X_low[i] * X_low[j]
                      - sp.Rational(1, 2) * (0 if i == j else Xv[3 - i - j]))
    QXX = sp.simplify(sum(Q_mat[i, j] * Xv[i] * Xv[j] for i in range(3) for j in range(3)))
    require(bool(QXX == sp.Rational(3, 2)), "Q_{IJ} X^I X^J == 3/2 identically for STU")

    # Explicit 5D horizonless topological soliton of Cassani-Lorenzen-Martelli (1510.01380 eqs (5.11)-(5.20), g=1, q=1/9, alpha=1/27)
    r, th, psi, phi_a = sp.symbols("r th psi phi_a", real=True)
    q_s = sp.Rational(1, 9)
    al_s = sp.Rational(1, 27)
    r2q = r**2 + q_s
    V_fn = sp.simplify((r**4 + r2q**3 - al_s**2) / (r**2 * r2q))
    B_fn = sp.simplify((r2q**3 - al_s**2) / (4 * r2q**2))
    fs_fn = sp.simplify(2 * al_s * r**2 / (al_s**2 - r2q**3))
    g_sol = sp.Matrix([
        [sp.simplify(-r**2 * V_fn / (4 * B_fn) + B_fn * fs_fn**2), 0, 0, sp.simplify(B_fn * fs_fn), sp.simplify(B_fn * fs_fn * sp.cos(th))],
        [0, sp.simplify(1 / V_fn), 0, 0, 0],
        [0, 0, sp.simplify(r2q / 4), 0, 0],
        [sp.simplify(B_fn * fs_fn), 0, 0, B_fn, sp.simplify(B_fn * sp.cos(th))],
        [sp.simplify(B_fn * fs_fn * sp.cos(th)), 0, 0, sp.simplify(B_fn * sp.cos(th)), sp.simplify(B_fn * sp.cos(th)**2 + (r2q / 4) * sp.sin(th)**2)],
    ])
    VK = sp.Matrix([1, 0, 0, 0, -2])
    f_sol = (27 * r**2 - sp.cos(th)) / (27 * r**2 + 3)
    require(bool(sp.simplify((VK.T * g_sol * VK)[0, 0] + f_sol**2) == 0), "Soliton g(V,V) == -f^2")

    # Verify |nabla f|^2 = 4 and (nabla_a V_b)^2 = 2 (exact ratio 1/2) at three rational points on {27 r^2 = cos(th)}
    V_flat = [sp.simplify(sum(g_sol[a, b] * VK[b] for b in range(5))) for a in range(5)]
    sc = [t, r, th, psi, phi_a]
    dV = sp.Matrix(5, 5, lambda a, b: sp.diff(V_flat[b], sc[a]) - sp.diff(V_flat[a], sc[b]))
    df_v = [sp.diff(f_sol, sc[a]) for a in range(5)]
    for rv, cth, sth in [
        (sp.Rational(1, 6), sp.Rational(3, 4), sp.sqrt(7) / 4),
        (sp.Rational(1, 9), sp.Rational(1, 3), 2 * sp.sqrt(2) / 3),
        (sp.Rational(1, 12), sp.Rational(3, 16), sp.sqrt(247) / 16),
    ]:
        require(bool(27 * rv**2 == cth), "Soliton test point lies on f = 0")
        sub_p = {r: rv, sp.cos(th): cth, sp.sin(th): sth}
        g_p = g_sol.subs(sub_p)
        ginv_p = sp.simplify(g_p.inv())
        dV_p = dV.subs(sub_p)
        df_p = [e.subs(sub_p) for e in df_v]
        gf2 = sp.simplify(sum(ginv_p[a, b] * df_p[a] * df_p[b] for a in range(5) for b in range(5)))
        nV2 = sp.simplify(sp.Rational(1, 4) * sum(
            ginv_p[a, c] * ginv_p[b, d] * dV_p[a, b] * dV_p[c, d]
            for a in range(5) for b in range(5) for c in range(5) for d in range(5)
        ))
        require(bool(gf2 == 4), f"Soliton |nabla f|^2 == 4 at r={rv}")
        require(bool(nV2 == 2), f"Soliton (nabla V)^2 == 2 at r={rv}")
        require(bool(sp.simplify(nV2 / gf2 - sp.Rational(1, 2)) == 0), f"Soliton ratio == 1/2 at r={rv}")


def verify_section_2_and_3():
    """Theorems 2 & 3: Single-U(1) Calabi-type minimal & block-diagonal STU PDEs, Bochner, Liouville, Seifert, CTC."""
    rho, psi, x, y, ell = sp.symbols("rho psi x y ell", positive=True)
    F = sp.Function("F")(rho)
    u = sp.Function("u")(x, y)
    A = sp.Function("A")(x, y)  # A_x = e^u, A_y = 0 -> gauge A_x = 0, A_y = A so dA = A_x dx^dy = e^u dx^dy
    sig = sp.Function("sig")(rho, x, y)
    eu = sp.exp(u)

    # 2.1 Verify exact divergence operator in STU eq (36) on general non-toric Calabi base
    coords = [rho, psi, x, y]
    h = sp.Matrix([
        [rho / F, 0, 0, 0],
        [0, F / rho, 0, (F / rho) * A],
        [0, 0, rho * eu, 0],
        [0, (F / rho) * A, 0, (F / rho) * A**2 + rho * eu],
    ])
    hinv = sp.simplify(h.inv())
    sqrt_h = rho * eu
    require(bool(sp.simplify(h.det() - sqrt_h**2) == 0), "Calabi det(h) == (rho*e^u)^2")

    P_mat = sp.Matrix([
        [-rho / F, 0, 0, 0],
        [0, -F / rho, 0, -(F / rho) * A],
        [0, 0, rho * eu, 0],
        [0, -(F / rho) * A, 0, -(F / rho) * A**2 + rho * eu],
    ])
    T_up = sig * sp.simplify(hinv * P_mat * hinv)
    Gamma = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(b, 4):
                val = sp.simplify(sum(
                    sp.Rational(1, 2) * hinv[a, d] * (
                        sp.diff(h[d, b], coords[c]) + sp.diff(h[d, c], coords[b]) - sp.diff(h[b, c], coords[d])
                    ) for d in range(4)
                ))
                Gamma[a][b][c] = val
                Gamma[a][c][b] = val

    V_div = [
        sp.simplify(
            sum(sp.diff(sqrt_h * T_up[a, c], coords[a]) for a in range(4)) / sqrt_h
            + sum(Gamma[c][a][b] * T_up[a, b] for a in range(4) for b in range(4))
        )
        for c in range(4)
    ]
    divV = sp.simplify(sum(sp.diff(sqrt_h * V_div[c], coords[c]) for c in range(4)) / sqrt_h)
    divV_sub = sp.simplify(divV.subs({
        sp.diff(A, x, 2): sp.diff(u, x) * eu,
        sp.diff(A, x, y): sp.diff(u, y) * eu,
        sp.diff(A, x): eu,
    }, simultaneous=True))
    Delta_sig = (sp.diff(sig, x, 2) + sp.diff(sig, y, 2)) / eu
    cand_div = -(1 / rho) * sp.diff(F * sp.diff(sig, rho) + 2 * (F / rho) * sig, rho) + (1 / rho) * Delta_sig
    require(bool(sp.simplify(divV_sub - cand_div) == 0), "Exact non-toric Calabi eq (36) divergence identity")

    # 2.2 Full single-U(1) Calabi-type block-diagonal STU Maxwell E_I and integrability E_int (contains minimal at w=v=0)
    w1 = sp.Function("w1")(rho)
    w2 = sp.Function("w2")(rho)
    w = [w1, w2, -w1 - w2]
    K, v1, v2 = sp.symbols("K v1 v2")
    v = [v1, v2, -v1 - v2]
    DK, Dv1, Dv2 = sp.symbols("DK Dv1 Dv2")
    DDK, DDv1, DDv2 = sp.symbols("DDK DDv1 DDv2")
    D_K2, D_Kv1, D_Kv2, D_v12, D_v1v2, D_v22 = sp.symbols("D_K2 D_Kv1 D_Kv2 D_v12 D_v1v2 D_v22")

    # Gauge invariance check for theta^I, Phi^I
    a1_g = sp.Symbol("a1_g")
    def theta_of(mr, ms):
        return sp.Rational(1, 2) * (sp.diff(mr, rho) / rho - 2 * mr / rho**2 - ms / rho)
    def Phi_of(mr, ms):
        return -sp.Rational(1, 2) / rho * (sp.diff(mr, rho) + ms)

    mu_t = sp.Function("mu_t")(rho)
    ms_t = sp.Symbol("ms_t")
    require(bool(sp.simplify(theta_of(mu_t - a1_g * rho, ms_t + a1_g) - theta_of(mu_t, ms_t)) == 0), "theta^I gauge inv")
    require(bool(sp.simplify(Phi_of(mu_t - a1_g * rho, ms_t + a1_g) - Phi_of(mu_t, ms_t)) == 0), "Phi^I gauge inv")

    # Set ell = 1 (scales out identically): mu^I = -F'/6 + w^I, m^I = K/3 + v^I
    mu = [-sp.diff(F, rho) / 6 + w[i] for i in range(3)]
    m_s = [K / 3 + v[i] for i in range(3)]
    theta = [sp.simplify(theta_of(mu[i], m_s[i])) for i in range(3)]
    Phi = [sp.simplify(Phi_of(mu[i], m_s[i])) for i in range(3)]
    R = (2 * K - sp.diff(F, rho, 2)) / rho
    require(bool(sp.simplify(sum(Phi) + R / 4) == 0), "STU eq (31) R = -4 sum Phi^I")

    # Check eq (19): sum theta^I == (2 F' - rho F'' - 2 rho K)/(4 rho^2) = (R11 - R33)/2
    require(bool(sp.simplify(sum(theta) - (2 * sp.diff(F, rho) - rho * sp.diff(F, rho, 2) - 2 * rho * K) / (4 * rho**2)) == 0),
            "STU eq (19) sum theta^I")

    def delta_sigma(expr):
        poly = sp.Poly(sp.expand(expr), K, v1, v2, DK, Dv1, Dv2)
        mapping = {
            (0, 0, 0, 0, 0, 0): sp.Integer(0),
            (1, 0, 0, 0, 0, 0): DK,
            (0, 1, 0, 0, 0, 0): Dv1,
            (0, 0, 1, 0, 0, 0): Dv2,
            (0, 0, 0, 1, 0, 0): DDK,
            (0, 0, 0, 0, 1, 0): DDv1,
            (0, 0, 0, 0, 0, 1): DDv2,
            (2, 0, 0, 0, 0, 0): D_K2,
            (1, 1, 0, 0, 0, 0): D_Kv1,
            (1, 0, 1, 0, 0, 0): D_Kv2,
            (0, 2, 0, 0, 0, 0): D_v12,
            (0, 1, 1, 0, 0, 0): D_v1v2,
            (0, 0, 2, 0, 0, 0): D_v22,
        }
        res = sp.Integer(0)
        for mon, c in poly.terms():
            require(mon in mapping, f"Monomial {mon} in delta_sigma")
            res += c * mapping[mon]
        return res

    def lap4(expr):
        return sp.diff(F * sp.diff(expr, rho), rho) / rho + delta_sigma(expr) / rho

    C_sum = 2 * (theta[1] * theta[2] + theta[2] * theta[0] + theta[0] * theta[1]
                 - Phi[1] * Phi[2] - Phi[2] * Phi[0] - Phi[0] * Phi[1])
    lam1 = sp.simplify(sp.Rational(1, 2) * lap4(R) + 4 * C_sum)

    E_max = []
    for idx in range(3):
        j1, j2 = [k for k in range(3) if k != idx]
        eI = sp.simplify(-lap4(Phi[idx] + R / 8) + 2 * (Phi[j1] * Phi[j2] - theta[j1] * theta[j2]) + sp.Rational(1, 12) * lam1)
        E_max.append(eI)
    require(bool(sp.simplify(sum(E_max)) == 0), "Trace of STU Maxwell equations vanishes identically")

    # Verify exact closed form of 2*rho^2*E_1 (all quadratic m^J m^K cancelled)
    b_F = sp.Rational(4, 3) * (rho**2 * sp.diff(F, rho, 2) - 4 * rho * sp.diff(F, rho) + 6 * F) / rho**2
    u_w = [rho * sp.diff(w[i] / rho, rho) for i in range(3)]
    # Expected Sigma-dependent part of 2*rho^2*E_1:
    #   Dv1 + (b_F/4)*v1 - (2/3)*u1*K + 2*( (u2*v3 + u3*v2) + (1/3)*(u1*v1 + u2*v2 + u3*v3) )
    sig_E1_exp = Dv1 + (b_F / 4) * v1 - sp.Rational(2, 3) * u_w[0] * K + 2 * (
        u_w[1] * v[2] + u_w[2] * v[1] + sp.Rational(1, 3) * (u_w[0] * v[0] + u_w[1] * v[1] + u_w[2] * v[2])
    )
    diff_E1 = sp.expand(2 * rho**2 * E_max[0] - sig_E1_exp)
    for sym in [K, v1, v2, DK, Dv1, Dv2]:
        require(bool(sp.simplify(sp.diff(diff_E1, sym)) == 0), f"2*rho^2*E_1 exact coeff of {sym}")

    # Verify exact closed form of rho^2 * E_int
    S_val = sp.simplify(-24 * sum((Phi[i] + R / 8) * theta[i] for i in range(3)))
    E_int = sp.diff((F / rho) * (rho * sp.diff(lam1 - S_val, rho) - 2 * S_val), rho) + delta_sigma(lam1 + S_val)
    pe = sp.Poly(sp.expand(sp.simplify(rho**2 * E_int)),
                 K, v1, v2, DK, Dv1, Dv2, DDK, DDv1, DDv2, D_K2, D_Kv1, D_Kv2, D_v12, D_v1v2, D_v22)
    def get_c(idx_pos):
        mon = tuple(1 if i == idx_pos else 0 for i in range(15))
        return sp.simplify(pe.coeff_monomial(mon))

    require(bool(get_c(6) == 1), "E_int coeff(DDK) == 1")
    require(bool(get_c(9) == 1), "E_int coeff(D_K2) == 1")
    require(bool(get_c(7) == 0 and get_c(8) == 0), "E_int coeff(DDv1)=coeff(DDv2)=0")
    require(bool(get_c(10) == 0 and get_c(11) == 0), "E_int coeff(D_Kv1)=coeff(D_Kv2)=0")
    require(bool(get_c(12) == -12 and get_c(13) == -12 and get_c(14) == -12), "E_int coeff(-6 sum v_I^2)")
    require(bool(sp.simplify(get_c(3) - b_F) == 0), "E_int coeff(DK) == b(rho)")
    # Exact verification of Delta_Sigma v^I and v^I coefficients in rho^2 * E_int (Theorem 3(1)):
    #   4 * sum_I (w_I' - (4/rho)*w_I) * Delta_Sigma v^I  +  4 * sum_I rho^2 * (F * w_I'' / rho^2)' * v^I
    # Using v_3 = -v_1 - v_2 and w_3 = -w_1 - w_2:
    c_Dv1_exp = 4 * (sp.diff(w[0] - w[2], rho) - 4 * (w[0] - w[2]) / rho)
    c_Dv2_exp = 4 * (sp.diff(w[1] - w[2], rho) - 4 * (w[1] - w[2]) / rho)
    c_v1_exp = 4 * rho**2 * sp.diff(F * sp.diff(w[0] - w[2], rho, 2) / rho**2, rho)
    c_v2_exp = 4 * rho**2 * sp.diff(F * sp.diff(w[1] - w[2], rho, 2) / rho**2, rho)
    require(bool(sp.simplify(get_c(4) - c_Dv1_exp) == 0), "E_int coeff(Dv1) == 4*((w1-w3)' - 4*(w1-w3)/rho)")
    require(bool(sp.simplify(get_c(5) - c_Dv2_exp) == 0), "E_int coeff(Dv2) == 4*((w2-w3)' - 4*(w2-w3)/rho)")
    require(bool(sp.simplify(get_c(1) - c_v1_exp) == 0), "E_int coeff(v1) == 4*rho^2*(F*(w1-w3)''/rho^2)'")
    require(bool(sp.simplify(get_c(2) - c_v2_exp) == 0), "E_int coeff(v2) == 4*rho^2*(F*(w2-w3)''/rho^2)'")

    A1_min = get_c(0)
    # Check A1_min independent of w1, w2 and matches printed Theorem 2(1) formula exactly:
    A1_printed = -sp.Rational(4, 3) * (
        -rho**4 * F * sp.diff(F, rho, 4) - rho**4 * sp.diff(F, rho) * sp.diff(F, rho, 3)
        + 5 * rho**3 * F * sp.diff(F, rho, 3) + 3 * rho**3 * sp.diff(F, rho) * sp.diff(F, rho, 2)
        - 15 * rho**2 * F * sp.diff(F, rho, 2) - 6 * rho**2 * sp.diff(F, rho)**2
        + 36 * rho * F * sp.diff(F, rho) - 30 * F**2
    ) / rho**4
    require(bool(sp.simplify(A1_min - A1_printed) == 0), "E_int coeff(K) matches printed A_1(rho)")
    require(not A1_min.has(w1) and not A1_min.has(w2), "E_int coeff(K) independent of w^I")
    # Check b(rho) = b0 (const) -> F = F2*rho^2 + F3*rho^3 - (3/4)*b0*rho^2*log(rho) gives A1'(rho) = (3/4)*b0^2/rho
    F2, F3, b0 = sp.symbols("F2 F3 b0", real=True)
    F_log = F2 * rho**2 + F3 * rho**3 - sp.Rational(3, 4) * b0 * rho**2 * sp.log(rho)
    require(bool(sp.simplify(b_F.subs(F, F_log).doit() - b0) == 0), "b(F_log) == b0")
    A1_log = sp.simplify(A1_min.subs(F, F_log).doit())
    require(bool(sp.simplify(sp.diff(A1_log, rho) - sp.Rational(3, 4) * b0**2 / rho) == 0), "A1'(F_log) == 3*b0^2/(4*rho)")
    # Check b(rho) == 0 (F = F2*rho^2 + F3*rho^3) makes A1 == 0 and minimal A0 == 0 identically
    F_quad = F2 * rho**2 + F3 * rho**3
    require(bool(sp.simplify(A1_min.subs(F, F_quad).doit()) == 0), "A1(F2*rho^2+F3*rho^3) == 0")
    A0_min = sp.simplify(pe.coeff_monomial((0,) * 15).subs({w1: 0, w2: 0}).doit())
    require(bool(sp.simplify(A0_min.subs(F, F_quad).doit()) == 0), "Minimal A0(F2*rho^2+F3*rho^3) == 0")

    # 2.3 Exact 2D Bochner divergence identity on arbitrary conformal 2-metric g_Sigma = e^{u(x,y)} (dx^2 + dy^2)
    f_2d = sp.Function("f_2d")(x, y)
    # Christoffel symbols of g_Sigma = e^u (dx^2+dy^2):
    #   G^x_{xx} = u_x/2, G^x_{xy} = u_y/2, G^x_{yy} = -u_x/2
    #   G^y_{xx} = -u_y/2, G^y_{xy} = u_x/2, G^y_{yy} = u_y/2
    ux, uy = sp.diff(u, x), sp.diff(u, y)
    fx, fy = sp.diff(f_2d, x), sp.diff(f_2d, y)
    fxx, fxy, fyy = sp.diff(f_2d, x, 2), sp.diff(f_2d, x, y), sp.diff(f_2d, y, 2)
    Hxx = fxx - (ux * fx - uy * fy) / 2
    Hxy = fxy - (uy * fx + ux * fy) / 2
    Hyy = fyy - (-ux * fx + uy * fy) / 2
    Lap_f = (fxx + fyy) / eu
    K_2d = -(sp.diff(u, x, 2) + sp.diff(u, y, 2)) / (2 * eu)
    # Traceless Hessian norm squared * dA = (|Hess_0(f)|^2) * e^u dx dy
    # H0_xx = (Hxx - Hyy)/2, H0_xy = Hxy, so |Hess_0|^2 = e^{-2u} * (2*(H0_xx)^2 + 2*(H0_xy)^2)
    hess0_sq_dA = sp.expand((sp.Rational(1, 2) * (Hxx - Hyy)**2 + 2 * Hxy**2) / eu)
    rhs_boch_dA = sp.expand((sp.Rational(1, 2) * Lap_f**2 - K_2d * (fx**2 + fy**2) / eu) * eu)
    # Exact divergence vector (P_x, P_y) such that hess0_sq_dA - rhs_boch_dA == d_x(P_x) + d_y(P_y):
    # Recall in 2D: |Hess(f)|^2 - (Delta f)^2 + K |grad f|^2 = div( (Hess f)(grad f) - (Delta f) grad f ) ->
    # Using |Hess_0|^2 = |Hess|^2 - (1/2)(Delta f)^2 gives |Hess_0|^2 - (1/2)(Delta f)^2 + K |grad f|^2 = div((Hess f)(grad f) - (Delta f) grad f).
    # In conformal coords, ((Hess f)(grad f) - (Delta f) grad f)^x * e^u = (Hxx*fx + Hxy*fy - (fxx+fyy)*fx)/e^u.
    Px = (Hxx * fx + Hxy * fy - (fxx + fyy) * fx) / eu
    Py = (Hxy * fx + Hyy * fy - (fxx + fyy) * fy) / eu
    boch_diff = sp.simplify(hess0_sq_dA - rhs_boch_dA - (sp.diff(Px, x) + sp.diff(Py, y)))
    require(bool(boch_diff == 0), "Exact 2D Bochner divergence identity on general metric e^u(dx^2+dy^2)")

    # 2.4 Cubic G(eta) satisfies Delta_Sigma K + K^2 = const, and smooth-manifold obstruction |G'(e1)| != |G'(e2)|
    eta, c_g, e1, e2, e3 = sp.symbols("eta c_g e1 e2 e3", real=True)
    G_cub = c_g * (eta - e1) * (e2 - eta) * (e3 - eta)
    K_cub = -sp.Rational(1, 2) * sp.diff(G_cub, eta, 2)
    DK_cub = sp.diff(G_cub * sp.diff(K_cub, eta), eta)
    require(bool(sp.simplify(sp.diff(DK_cub + K_cub**2, eta)) == 0), "Cubic G(eta) solves DK + K^2 = const")
    Gp1 = sp.factor(sp.diff(G_cub, eta).subs(eta, e1))
    Gp2 = sp.factor(sp.diff(G_cub, eta).subs(eta, e2))
    require(bool(sp.simplify(Gp1 / (-Gp2) - (e3 - e1) / (e3 - e2)) == 0), "Cubic pole ratio |G'(e1)/G'(e2)| = |(e3-e1)/(e3-e2)|")

    # 2.5 Holomorphic (2,0)-form Theta and Seifert abelianization determinant
    Hr, Hp, Hx, Hy = sp.symbols("Hr Hp Hx Hy")
    c_rpx = Hr * sp.I - Hp * (rho / F)
    c_rpy = -Hr - Hp * (sp.I * rho / F)
    c_rxy = -sp.I * A * Hr + (sp.I * rho / F) * Hx - (rho / F) * Hy
    c_pxy = -sp.I * A * Hp - Hx - sp.I * Hy
    sol_hol = sp.solve([c_rpx.subs(Hp, 0), c_rpy.subs(Hp, 0), c_rxy.subs(Hp, 0), c_pxy.subs(Hp, 0)], [Hr, Hx])
    require(bool(sol_hol == {Hr: 0, Hx: -sp.I * Hy}), "d(H*Theta)=0 with Hp=0 forces H_rho=0 and d_{bar z} H = 0")

    p_s, q_s_i, b1_s, b2_s, b_s = sp.symbols("p_s q_s_i b1_s b2_s b_s")
    seif_M = sp.Matrix([[p_s, 0, b1_s], [0, q_s_i, b2_s], [1, 1, -b_s]])
    require(bool(sp.simplify(seif_M.det() + p_s * q_s_i * (b_s + b1_s / p_s + b2_s / q_s_i)) == 0),
            "Seifert abelianization determinant == -p*q*e")

    # 3.1 STU horizon (rho -> 0^+) and AdS_5 (rho -> inf) limits of b, u_I, c^I, plus pure-bulk log branch
    F4, F1_c, F0_c, s_c = sp.symbols("F4 F1_c F0_c s_c")
    a1_c, a2_c, b1_c, b2_c, c1_c, c2_c, d1_c, d2_c, e1_c, e2_c = sp.symbols("a1_c a2_c b1_c b2_c c1_c c2_c d1_c d2_c e1_c e2_c")
    c_E1_1 = sp.simplify(diff_E1)  # purely rho-dependent constant term of 2*rho^2*E_1
    F_hor = F2 * rho**2 + F3 * rho**3 + F4 * rho**4
    w1_hor = a1_c * rho + b1_c * rho**2 + c1_c * rho**3
    w2_hor = a2_c * rho + b2_c * rho**2 + c2_c * rho**3
    require(bool(sp.limit(b_F.subs(F, F_hor).doit(), rho, 0) == 0), "Horizon limit b(0) = 0")
    require(bool(sp.limit(u_w[0].subs(w1, w1_hor).doit(), rho, 0) == 0), "Horizon limit u_1(0) = 0")
    require(bool(sp.limit(c_E1_1.subs({F: F_hor, w1: w1_hor, w2: w2_hor}).doit(), rho, 0) == 0), "Horizon limit c^1(0) = 0")

    F_inf = s_c * rho**3 + F2 * rho**2 + F1_c * rho + F0_c
    w1_inf = a1_c * rho + d1_c + e1_c / rho
    w2_inf = a2_c * rho + d2_c + e2_c / rho
    require(bool(sp.limit(b_F.subs(F, F_inf).doit(), rho, sp.oo) == 0), "AdS5 limit b(oo) = 0")
    require(bool(sp.limit(u_w[0].subs(w1, w1_inf).doit(), rho, sp.oo) == 0), "AdS5 limit u_1(oo) = 0")
    require(bool(sp.limit(c_E1_1.subs({F: F_inf, w1: w1_inf, w2: w2_inf}).doit(), rho, sp.oo) == 0), "AdS5 limit c^1(oo) = 0")

    # Pure-bulk log branch u = (-b0/4, b0/8, b0/8) cancels d/drho(c^1) and satisfies on-shell d_rho(rho^2*E) - (9*b0/(2*rho))*(2*rho^2*E_1) == 0
    w1_lb = -sp.Rational(1, 4) * b0 * rho * sp.log(rho)
    w2_lb = sp.Rational(1, 8) * b0 * rho * sp.log(rho)
    require(bool(sp.simplify(sp.diff(c_E1_1.subs({F: F_log, w1: w1_lb, w2: w2_lb}).doit(), rho)) == 0),
            "Pure-bulk log branch u=(-b0/4, b0/8, b0/8) satisfies d_rho(c^1) = 0")
    E_int_lb = sp.simplify((rho**2 * E_int).subs({F: F_log, w1: w1_lb, w2: w2_lb, DK: 0, Dv1: 0, Dv2: 0, DDK: 0, DDv1: 0, DDv2: 0,
                                                  D_K2: 0, D_Kv1: 0, D_Kv2: 0, D_v12: 0, D_v1v2: 0, D_v22: 0}).doit())
    E1_lb = sp.simplify((2 * rho**2 * E_max[0]).subs({F: F_log, w1: w1_lb, w2: w2_lb, Dv1: 0}).doit())
    require(bool(sp.simplify(sp.diff(E_int_lb, rho) - sp.Rational(9, 2) * (b0 / rho) * E1_lb) == 0),
            "On-shell pure-bulk log-branch identity d_rho(rho^2*E) - (9*b0/(2*rho))*(2*rho^2*E_1) == 0")

    # 3.2 Constant-curvature K0 STU no-CTC discriminant D(rho) = f^{-3}*(F/rho) - W^2 and d(W_cc*(dpsi+A)) == d omega
    K0, a1_p, a2_p, a3_p = sp.symbols("K0 a1_p a2_p a3_p", real=True)
    F2_s = K0 + (a1_p + a2_p + a3_p) / 3
    F_cc = F2_s * rho**2 + s_c * rho**3
    Y_cc = [ell * (a_i + 3 * rho * s_c) / (12 * rho) for a_i in (a1_p, a2_p, a3_p)]
    f_inv3 = ell**3 * Y_cc[0] * Y_cc[1] * Y_cc[2]
    W_cc = ell**3 * (a1_p * a2_p + a1_p * a3_p + a2_p * a3_p + 6 * (a1_p + a2_p + a3_p) * rho * s_c + 18 * rho**2 * s_c**2) / (144 * rho)
    # Verify both components of d(W_cc*(dpsi+A)) = d omega at ell = 1:
    a_avg = (a1_p + a2_p + a3_p) / 3
    cc_subs = {F: F_cc, K: K0, v1: (a1_p - a_avg) / 6, v2: (a2_p - a_avg) / 6, w1: 0, w2: 0, DK: 0, Dv1: 0, Dv2: 0}
    lam1_cc = sp.simplify(lam1.subs(cc_subs).doit())
    S_cc = sp.simplify(S_val.subs(cc_subs).doit())
    W_cc_1 = W_cc.subs(ell, 1)
    require(bool(sp.simplify(sp.diff(W_cc_1, rho) + (S_cc + lam1_cc) / 48) == 0),
            "Constant-K0 STU d(W_cc*(dpsi+A)) == d omega (d_rho ^ (dpsi+A) component)")
    require(bool(sp.simplify(W_cc_1 - rho * (S_cc - lam1_cc) / 48) == 0),
            "Constant-K0 STU d(W_cc*(dpsi+A)) == d omega (omega_Sigma component)")

    D_cc = sp.Poly(sp.expand(rho**2 * (f_inv3 * (F_cc / rho) - W_cc**2)), rho)
    require(bool(sp.simplify(D_cc.nth(3) - K0 * ell**6 * s_c**3 / 64) == 0), "STU D(rho) leading rho^1 coeff == K0*ell^6*s^3/64")
    require(bool(sp.simplify(D_cc.nth(2) - K0 * ell**6 * s_c**2 * (a1_p + a2_p + a3_p) / 192) == 0), "STU D(rho) rho^0 coeff")
    require(bool(sp.simplify(D_cc.nth(1) - ell**6 * s_c * (3 * K0 * (a1_p * a2_p + a2_p * a3_p + a3_p * a1_p) + a1_p * a2_p * a3_p) / 1728) == 0),
            "STU D(rho) rho^{-1} coeff matches printed Theorem 3(4)")
    require(bool(sp.simplify(D_cc.nth(0) - ell**6 * (12 * K0 * a1_p * a2_p * a3_p + 4 * a1_p * a2_p * a3_p * (a1_p + a2_p + a3_p)
                                                     - (a1_p * a2_p + a2_p * a3_p + a3_p * a1_p)**2) / 20736) == 0),
            "STU D(rho) rho^{-2} coeff matches printed Theorem 3(4)")
    # Minimal truncation a1=a2=a3=a: verify all 4 terms of printed Theorem 2(3) D(rho)
    a_m = sp.Symbol("a_m")
    D_min_sub = {a1_p: a_m, a2_p: a_m, a3_p: a_m}
    require(bool(sp.simplify(D_cc.nth(0).subs(D_min_sub) - a_m**3 * ell**6 * (4 * K0 + a_m) / 6912) == 0),
            "Minimal constant-K0 horizon no-CTC coeff == a^3*ell^6*(4*K0+a)/6912")
    require(bool(sp.simplify(D_cc.nth(1).subs(D_min_sub) - a_m**2 * ell**6 * s_c * (9 * K0 + a_m) / 1728) == 0),
            "Minimal constant-K0 rho^{-1} coeff == a^2*ell^6*s*(9*K0+a)/1728")
    require(bool(sp.simplify(D_cc.nth(2).subs(D_min_sub) - K0 * a_m * ell**6 * s_c**2 / 64) == 0),
            "Minimal constant-K0 rho^0 coeff == K0*a*ell^6*s^2/64")


def verify_section_4_and_5():
    """Theorems 4 & 5: LeBrun-Toda Calabi slice, fixed-J0 NH-GR spectra, A^2=1/6 formal bulk-extension series."""
    # 4.1 LeBrun-Toda to Calabi reduction
    x, y, z = sp.symbols("x y z", real=True)
    Fz = sp.Function("Fz")(z)
    u0 = sp.Function("u0")(x, y)
    W_cal = z / Fz
    eu_cal = Fz * sp.exp(u0)
    require(bool(sp.simplify(sp.diff(W_cal * eu_cal, z, 2)) == 0), "LeBrun monopole eq (W*e^u)_{zz} == 0 on Calabi")
    K_S = sp.Symbol("K_S")
    R_lb = sp.simplify(-(sp.diff(sp.log(eu_cal), x, 2) + sp.diff(sp.log(eu_cal), y, 2) + sp.diff(eu_cal, z, 2)) / (W_cal * eu_cal))
    R_lb_K = sp.simplify(R_lb.subs(sp.diff(u0, x, 2) + sp.diff(u0, y, 2), -2 * K_S * sp.exp(u0)))
    require(bool(sp.simplify(R_lb_K - (2 * K_S - sp.diff(Fz, z, 2)) / z) == 0), "LeBrun R == (2*K_S - F'')/z")

    # 4.2 Exact NH-GR gravitational (8th-order) and STU vector (4th-order) indicial polynomials on C^2 \ {0}
    z1, z2, zb1, zb2 = sp.symbols("z1 z2 zb1 zb2")
    beta, alpha, p, q, s, j, m, A2 = sp.symbols("beta alpha p q s j m A2")
    r2 = z1 * zb1 + z2 * zb2
    zs = [z1, z2]
    zbs = [zb1, zb2]

    def Dz(Ae, u_e, a):
        return sp.diff(Ae, zs[a]) + Ae * (u_e * zbs[a] / r2 + (p / z1 if a == 0 else 0))
    def Dzb(Ae, u_e, b):
        return sp.diff(Ae, zbs[b]) + Ae * (u_e * zs[b] / r2 + (q / zb2 if b == 1 else 0))
    def d2_mode(u_e):
        return sp.Matrix(2, 2, lambda a, b: Dz(Dzb(sp.Integer(1), u_e, b), u_e, a))

    Ginv = sp.Matrix(2, 2, lambda b, a: r2 * ((1 if a == b else 0) - ((beta - 1) / beta) * zbs[b] * zs[a] / r2) / beta)
    Ric0 = sp.Matrix(2, 2, lambda a, b: -2 * (beta - 1) * ((1 if a == b else 0) / r2 - zbs[a] * zs[b] / r2**2))
    R0_rat = -4 * (beta - 1) / beta
    dR0_z = [-beta * R0_rat * zbs[c] / r2 for c in range(2)]
    dR0_zb = [-beta * R0_rat * zs[d] / r2 for d in range(2)]
    d2R0 = sp.Matrix(2, 2, lambda a, b: sp.diff(dR0_zb[b], zs[a]) + (-beta * zbs[a] / r2) * dR0_zb[b])
    dlog_z = [(2 * beta - 2) * zbs[a] / r2 for a in range(2)]
    dlog_zb = [(2 * beta - 2) * zs[b] / r2 for b in range(2)]

    # Verify background S0 = 0 and V0 = 0 on K0 = r2^beta
    lapR0 = sp.simplify(2 * sum(Ginv[b, a] * d2R0[a, b] for a in range(2) for b in range(2)))
    Ric2_0 = sp.simplify(2 * (Ginv * Ric0 * Ginv * Ric0).trace())
    S0_rat = sp.simplify(sp.Rational(1, 2) * lapR0 + sp.Rational(2, 3) * Ric2_0 - sp.Rational(1, 3) * R0_rat**2)
    require(bool(S0_rat == 0), "NH-GR background S0 == 0")
    for b in range(2):
        require(bool(sp.simplify(sum(Ric0[c, b] * Ginv[d, c] * dR0_zb[d] for c in range(2) for d in range(2))) == 0),
                f"NH-GR background Ric0*dR0 == 0 (comp {b})")

    dg = d2_mode(s)
    d_Ric_unit = -d2_mode(s - beta)
    ddR_zb_unit = [Dzb(sp.Integer(1), s - 2 * beta, d) for d in range(2)]
    ddR_z_unit = [Dz(sp.Integer(1), s - 2 * beta, c) for c in range(2)]

    def eval_indicial_at(pt):
        sub = {z1: pt[0], z2: pt[1], zb1: pt[2], zb2: pt[3]}
        def ev(obj):
            if isinstance(obj, sp.MatrixBase): return obj.applyfunc(lambda e: sp.cancel(e.subs(sub)))
            if isinstance(obj, list): return [sp.cancel(e.subs(sub)) for e in obj]
            return sp.cancel(obj.subs(sub))
        def ev_dz(obj, a):
            if isinstance(obj, sp.MatrixBase): return obj.applyfunc(lambda e: sp.cancel(sp.diff(e, zs[a]).subs(sub)))
            if isinstance(obj, list): return [sp.cancel(sp.diff(e, zs[a]).subs(sub)) for e in obj]
            return sp.cancel(sp.diff(obj, zs[a]).subs(sub))
        def ev_dzb(obj, b):
            if isinstance(obj, sp.MatrixBase): return obj.applyfunc(lambda e: sp.cancel(sp.diff(e, zbs[b]).subs(sub)))
            if isinstance(obj, list): return [sp.cancel(sp.diff(e, zbs[b]).subs(sub)) for e in obj]
            return sp.cancel(sp.diff(obj, zbs[b]).subs(sub))

        Gi = ev(Ginv); R0m = ev(Ric0); dgm = ev(dg); dGinv = -Gi * dgm * Gi
        dRic_u = ev(d_Ric_unit); dR0zb = ev(dR0_zb); dR0z = ev(dR0_z); d2R0m = ev(d2R0)
        ddRzb_u = ev(ddR_zb_unit); ddRz_u = ev(ddR_z_unit); dlz = ev(dlog_z); dlzb = ev(dlog_zb)
        r2v = pt[0] * pt[2] + pt[1] * pt[3]

        def lap_e(u_e):
            mm = ev(d2_mode(u_e))
            return sp.cancel(2 * sum(Gi[b, a] * mm[a, b] for a in range(2) for b in range(2)))

        lam_s = lap_e(s); CL_val = sp.Rational(1, 2) * lam_s; dRic = CL_val * dRic_u
        c_R = sp.cancel(2 * sum(dGinv[b, a] * R0m[a, b] + Gi[b, a] * dRic[a, b] for a in range(2) for b in range(2)))
        M0 = Gi * R0m
        c_Ric2 = sp.cancel(4 * ((dGinv * R0m * M0).trace() + (Gi * dRic * M0).trace()))
        c_dlapR = sp.cancel(2 * sum(dGinv[b, a] * d2R0m[a, b] for a in range(2) for b in range(2)) + lap_e(s - 2 * beta) * c_R)
        c_S = sp.cancel(sp.Rational(1, 2) * c_dlapR + sp.Rational(2, 3) * c_Ric2 - sp.Rational(2, 3) * R0_rat * c_R)
        c_term1 = sp.cancel(lap_e(s - 3 * beta) * c_S)

        v_dR0zb = sp.Matrix(dR0zb); v_dR0z = sp.Matrix(dR0z)
        v_ddRzb = c_R * sp.Matrix(ddRzb_u); v_ddRz = c_R * sp.Matrix(ddRz_u)
        dVa_0 = v_dR0zb.T * (Gi * dRic * Gi + dGinv * R0m * Gi) + v_ddRzb.T * (Gi * R0m * Gi)
        dVb_0 = (Gi * dRic * Gi + Gi * R0m * dGinv) * v_dR0z + (Gi * R0m * Gi) * v_ddRz
        c_term2 = sp.Integer(0)
        for a in range(2):
            Gi_a = ev_dz(Ginv, a); R0_a = ev_dz(Ric0, a); dg_a = ev_dz(dg, a)
            dGinv_a = -(Gi_a * dgm * Gi + Gi * dg_a * Gi + Gi * dgm * Gi_a)
            dRic_a = CL_val * ev_dz(d_Ric_unit, a)
            v_dR0zb_a = sp.Matrix(ev_dz(dR0_zb, a)); v_ddRzb_a = c_R * sp.Matrix(ev_dz(ddR_zb_unit, a))
            M_A = Gi * dRic * Gi; M_A_a = Gi_a * dRic * Gi + Gi * dRic_a * Gi + Gi * dRic * Gi_a
            M_B = dGinv * R0m * Gi; M_B_a = dGinv_a * R0m * Gi + dGinv * R0_a * Gi + dGinv * R0m * Gi_a
            M_C = Gi * R0m * Gi; M_C_a = Gi_a * R0m * Gi + Gi * R0_a * Gi + Gi * R0m * Gi_a
            dVa_da = (v_dR0zb_a.T * (M_A + M_B) + v_dR0zb.T * (M_A_a + M_B_a) + v_ddRzb_a.T * M_C + v_ddRzb.T * M_C_a)[0, a]
            factor_a = (s - 4 * beta) * pt[2 + a] / r2v + (p / pt[0] if a == 0 else 0) + dlz[a]
            c_term2 += dVa_da + factor_a * dVa_0[0, a]
        for b in range(2):
            Gi_b = ev_dzb(Ginv, b); R0_b = ev_dzb(Ric0, b); dg_b = ev_dzb(dg, b)
            dGinv_b = -(Gi_b * dgm * Gi + Gi * dg_b * Gi + Gi * dgm * Gi_b)
            dRic_b = CL_val * ev_dzb(d_Ric_unit, b)
            v_dR0z_b = sp.Matrix(ev_dzb(dR0_z, b)); v_ddRz_b = c_R * sp.Matrix(ev_dzb(ddR_z_unit, b))
            M_A = Gi * dRic * Gi; M_A_b = Gi_b * dRic * Gi + Gi * dRic_b * Gi + Gi * dRic * Gi_b
            M_B = Gi * R0m * dGinv; M_B_b = Gi_b * R0m * dGinv + Gi * R0_b * dGinv + Gi * R0m * dGinv_b
            M_C = Gi * R0m * Gi; M_C_b = Gi_b * R0m * Gi + Gi * R0_b * Gi + Gi * R0m * Gi_b
            dVb_db = ((M_A_b + M_B_b) * v_dR0z + (M_A + M_B) * v_dR0z_b + M_C_b * v_ddRz + M_C * v_ddRz_b)[b, 0]
            factor_b = (s - 4 * beta) * pt[b] / r2v + (q / pt[3] if b == 1 else 0) + dlzb[b]
            c_term2 += dVb_db + factor_b * dVb_0[b, 0]

        # Also STU vector-multiplet indicial polynomial at same point:
        dPhi_v = -sp.Rational(1, 4) * lam_s
        tr_v = (Gi * R0m * Gi * dgm).trace()
        p_vec = sp.cancel(-lap_e(s - beta) * dPhi_v + sp.Rational(1, 3) * R0_rat * dPhi_v + sp.Rational(1, 3) * tr_v)
        return sp.cancel(c_term1 + c_term2), p_vec

    P_g1, P_v1 = eval_indicial_at((1, 1, 1, 1))
    P_g2, P_v2 = eval_indicial_at((2, 3, 5, 7))
    require(bool(sp.cancel(P_g1 - P_g2) == 0), "P_grav coordinate-independent at 2 points")
    require(bool(sp.cancel(P_v1 - P_v2) == 0), "P_vec coordinate-independent at 2 points")

    sub_ajm = {s: alpha / A2 - j, p: j + m, q: j - m, beta: 1 / A2}
    P_grav = sp.expand(P_g1.subs(sub_ajm))
    P_vec = sp.expand(P_v1.subs(sub_ajm))

    # Symmetries and exact closed forms
    require(bool(sp.expand(P_grav - P_grav.subs(alpha, 2 - alpha)) == 0), "P_grav alpha <-> 2-alpha symmetry")
    require(bool(sp.expand(P_grav - P_grav.subs(m, -m)) == 0), "P_grav m <-> -m symmetry")
    require(bool(sp.expand(P_grav - P_grav.subs(j, -1 - j)) == 0), "P_grav j <-> -1-j symmetry")

    # Exact radial j=0, m=0 match with 2311.06124 eq (221)
    P_g00 = sp.factor(P_grav.subs({j: 0, m: 0}))
    P_g00_exp = sp.Rational(4, 3) * alpha**2 * (alpha - 1)**2 * (alpha - 2)**2 * (8 * A2 - 3 * alpha**2 + 6 * alpha + 1)
    require(bool(sp.expand(P_g00 - P_g00_exp) == 0), "P_grav(alpha,0,0,A2) exact formula")

    # Exact m=0, alpha=2 formula & j=1, j=2, j=3 roots
    D2, M2, K_var, t_var = sp.symbols("D2 M2 K_var t_var", real=True)
    D2_j = A2 * j * (j + 1)
    P_g_a2_m0_exp = -sp.Rational(4, 3) * D2_j**2 * (3 * D2_j**2 - 12 * (1 + A2) * D2_j + 12 * A2**2 + 16 * A2 + 8)
    require(bool(sp.expand(P_grav.subs({alpha: 2, m: 0}) - P_g_a2_m0_exp) == 0), "P_grav(2, j, 0, A2) exact formula")
    require(bool(sp.expand(P_grav.subs({alpha: 1, j: 1, m: 0})) == 0), "(alpha=1, j=1, m=0) SL(2,C) / CCLP-log double-root zero mode")
    require(bool(sp.expand(P_grav.subs({alpha: 2, j: 2, m: 0, A2: sp.Rational(1, 6)})) == 0), "Exact resonance A^2=1/6 at (2,2,0)")

    # Exact closed form of P_grav in (U, D2, M2, A2) matching printed Theorem 4(1)
    D2_jm = A2 * (j * (j + 1) - m**2)
    M2_jm = A2**2 * m**2
    U_jm = (alpha - 1)**2 - D2_jm - M2_jm
    P_grav_printed = (
        -4 * U_jm**4
        + sp.Rational(8, 3) * (4 * A2 + 5) * U_jm**3
        + sp.Rational(4, 3) * (20 * A2 * D2_jm - 16 * A2 + 10 * D2_jm + 30 * M2_jm - 11) * U_jm**2
        - sp.Rational(8, 3) * (14 * A2 * D2_jm + 12 * A2 * M2_jm - 4 * A2 + 7 * D2_jm + 9 * M2_jm - 2) * U_jm
        - sp.Rational(4, 3) * (
            12 * A2**2 * D2_jm**2 - 12 * A2**2 * M2_jm + 12 * A2 * D2_jm**2 + 36 * A2 * D2_jm * M2_jm
            - 8 * A2 * D2_jm + 3 * D2_jm**2 + 18 * D2_jm * M2_jm - 4 * D2_jm + 27 * M2_jm**2
        )
    )
    require(bool(sp.expand(P_grav - P_grav_printed) == 0), "P_grav matches printed 5-line closed form in (U, D2, M2, A2)")

    # Exact closed form of P_vec in (alpha, D2, M2, A2)
    P_vec_exp = sp.Rational(1, 3) * (3 * (alpha**2 - D2_jm - M2_jm)**2 - (2 * A2 + 1) * alpha**2 + 2 * (A2 - 1) * M2_jm)
    require(bool(sp.expand(P_vec - P_vec_exp) == 0), "P_vec exact 3-term closed form")
    # Match radial P_vec(n+1, 0, 0, A2) with 2311.06124 a_n = 3n^2 + 6n + 2 - 2 A^2
    n_s = sp.Symbol("n_s")
    require(bool(sp.expand(P_vec.subs({alpha: n_s + 1, j: 0, m: 0}) - sp.Rational(1, 3) * (n_s + 1)**2 * (3 * n_s**2 + 6 * n_s + 2 - 2 * A2)) == 0),
            "P_vec(n+1,0,0,A2) matches 2311.06124 eq (218)-(219)")
    # Exact infinite rational family A^2_k = (3k^2 - 1)/(3(k+1)^2) at (alpha=k, j=k, m=0)
    k_s = sp.Symbol("k_s", positive=True)
    A2_k = (3 * k_s**2 - 1) / (3 * (k_s + 1)**2)
    require(bool(sp.simplify(P_vec.subs({alpha: k_s, j: k_s, m: 0, A2: A2_k})) == 0),
            "Infinite rational STU vector resonance family A^2_k = (3k^2-1)/(3(k+1)^2)")

    # Exact Sturm certification (pure rational arithmetic, zero floats) for alpha=1 and alpha=2 non-resonance windows:
    # (a) At alpha=1, for 2j <= 10, every root in (0, 1) of P_grav(1, j, m, A2) = 0 is a gauge root (m=j, A^2=1/j)
    for two_j in range(1, 11):
        jv = sp.Rational(two_j, 2)
        for two_m in range(two_j % 2, two_j + 1, 2):
            mv = sp.Rational(two_m, 2)
            if jv == 1 and mv == 0:
                continue  # (j=1, m_R=0) SL(2,C) / CCLP-log double-root mode (identically zero)
            poly_A = sp.Poly(sp.expand(P_grav.subs({alpha: 1, j: jv, m: mv})), A2)
            # Divide out exact gauge factor (j*A2 - 1) if m == j
            if mv == jv and jv > 1:
                gfac = sp.Poly(jv * A2 - 1, A2)
                while poly_A.rem(gfac).is_zero:
                    poly_A = poly_A.quo(gfac)
            n_rts = poly_A.count_roots(0, 1)
            # Exclude endpoint roots at 0 and 1
            if poly_A.as_expr().subs(A2, 0) == 0:
                n_rts -= 1
            if poly_A.as_expr().subs(A2, 1) == 0:
                n_rts -= 1
            require(bool(n_rts == 0), f"Zero physical roots at alpha=1, j={jv}, m={mv}")

    # (b) At alpha=2, exact algebraic bound K >= 11 => (-3/4)*P_grav(alpha=2) > 0 for all A2 in (0, 1), t in [0, 1]:
    Q_a2_DM = (
        12 * A2**2 * D2**2 - 12 * A2**2 * M2 - 12 * A2 * D2**3 - 16 * A2 * D2**2 * M2 + 16 * A2 * D2**2
        + 4 * A2 * D2 * M2**2 + 8 * A2 * D2 * M2 + 8 * A2 * M2**3 - 32 * A2 * M2**2 + 24 * A2 * M2
        + 3 * D2**4 + 12 * D2**3 * M2 - 12 * D2**3 + 18 * D2**2 * M2**2 - 56 * D2**2 * M2 + 8 * D2**2
        + 12 * D2 * M2**3 - 76 * D2 * M2**2 + 64 * D2 * M2 + 3 * M2**4 - 32 * M2**3 + 68 * M2**2 - 12 * M2
    )
    require(bool(sp.expand(-sp.Rational(3, 4) * P_grav.subs(alpha, 2) - Q_a2_DM.subs({D2: D2_jm, M2: M2_jm})) == 0),
            "Exact Q_a2(D2, M2, A2) identity")
    Q_a2_Kt = sp.Poly(sp.expand(Q_a2_DM.subs({D2: K_var * (1 - t_var), M2: K_var * t_var})), K_var)
    c4_K = sp.simplify(Q_a2_Kt.nth(4))
    c3_K = sp.expand(Q_a2_Kt.nth(3))
    c2_K = sp.expand(Q_a2_Kt.nth(2))
    c1_K = sp.expand(Q_a2_Kt.nth(1))
    c0_K = sp.simplify(Q_a2_Kt.nth(0))
    require(bool(c4_K == 3 and c0_K == 0), "Q_a2(K, t) leading 3*K^4 and constant 0")
    require(bool(sp.expand((c3_K + 32) - (20 * (1 - A2) * (1 - t_var) + 8 * A2)) == 0), "c3_K >= -32 identically on [0,1]^2")

    def bernstein_22_coeffs(expr):
        poly_f = sp.Poly(sp.expand(expr), A2, t_var)
        m_c = {(p_i, q_i): poly_f.coeff_monomial((p_i, q_i)) for p_i in range(3) for q_i in range(3)}
        comb2 = {0: 1, 1: 2, 2: 1}
        def comb_s(nn, kk):
            if kk < 0 or kk > nn:
                return 0
            return 1 if kk in (0, nn) else nn
        b = {}
        for ii in range(3):
            for kk in range(3):
                val = sp.Integer(0)
                for pp in range(ii + 1):
                    for qq in range(kk + 1):
                        val += sp.Rational(comb_s(ii, pp), comb2[pp]) * sp.Rational(comb_s(kk, qq), comb2[qq]) * m_c[(pp, qq)]
                b[(ii, kk)] = val
        rec = sum(b[(ii, kk)] * comb2[ii] * A2**ii * (1 - A2)**(2 - ii) * comb2[kk] * t_var**kk * (1 - t_var)**(2 - kk)
                  for ii in range(3) for kk in range(3))
        require(bool(sp.expand(rec - expr) == 0), "Bernstein (2,2) exact reconstruction")
        return b

    b_c2 = bernstein_22_coeffs(c2_K - 8)
    for key, val in b_c2.items():
        require(bool(val >= 0), f"Bernstein coeff of (c2_K - 8) at {key} >= 0 (val={val})")
    require(bool(sp.expand((c1_K + 12) - 12 * (1 - t_var * (1 - A2)**2)) == 0), "c1_K >= -12 on [0,1]^2")
    # Therefore for K >= 11: Q_a2 / K >= 3*K^3 - 32*K^2 + 8*K - 12 = 3*(K-11)^3 + 67*(K-11)^2 + 393*(K-11) + 197 > 0.
    dK = sp.Symbol("dK")
    require(bool(sp.expand((3 * (11 + dK)**3 - 32 * (11 + dK)**2 + 8 * (11 + dK) - 12)
                           - (3 * dK**3 + 67 * dK**2 + 393 * dK + 197)) == 0),
            "Lower bound 3*K^3 - 32*K^2 + 8*K - 12 > 0 for all K >= 11")
    # For A2 >= 11/20 and j >= 11/2: K >= A2*(A2*j^2 + j) >= (11/20)*((11/20)*(121/4) + 11/2) = 19481/1600 > 11.
    k_min_112 = Fraction(11, 20) * (Fraction(11, 20) * Fraction(121, 4) + Fraction(11, 2))
    require(k_min_112 == Fraction(19481, 1600) and k_min_112 > Fraction(11, 1),
            "For A2 >= 11/20 and j >= 11/2, K >= 19481/1600 > 11 strictly")

    # Exhaustive exact Sturm root count on [11/20, 1) for all 1 <= 2j <= 10 at alpha = 2:
    lo_2 = sp.Rational(558029, 1000000)
    hi_2 = sp.Rational(558030, 1000000)
    for two_j in range(1, 11):
        jv = sp.Rational(two_j, 2)
        for two_m in range(two_j % 2, two_j + 1, 2):
            mv = sp.Rational(two_m, 2)
            poly_A = sp.Poly(sp.expand(P_grav.subs({alpha: 2, j: jv, m: mv})), A2)
            # Divide out exact gauge factors: m=j -> (j*A2-1), (j*A2-2); m=j-1 (m>0) -> (m*A2-1)
            g_factors = []
            if mv == jv:
                g_factors.extend([sp.Poly(jv * A2 - 1, A2), sp.Poly(jv * A2 - 2, A2)])
            if mv == jv - 1 and mv > 0:
                g_factors.append(sp.Poly(mv * A2 - 1, A2))
            for gf in g_factors:
                while poly_A.rem(gf).is_zero:
                    poly_A = poly_A.quo(gf)
            # Count roots in [hi_2, 1) (strictly excluding 1)
            n_above = poly_A.count_roots(hi_2, 1)
            if poly_A.as_expr().subs(A2, 1) == 0:
                n_above -= 1
            require(bool(n_above == 0), f"Zero physical alpha=2 roots in [{hi_2}, 1) for j={jv}, m={mv}")
            if jv == sp.Rational(5, 2) and mv == sp.Rational(1, 2):
                require(bool(poly_A.count_roots(lo_2, hi_2) == 1),
                        "Exact unique max physical alpha=2 root bracketed in (0.558029, 0.558030) at (j=5/2, m=1/2)")

    # Exact m=0, alpha=2 threshold: j=3 root A2_* = (16 + sqrt(106))/75
    q2_j3 = sp.Poly(75 * A2**2 - 32 * A2 + 2, A2)
    require(bool(q2_j3.count_roots(sp.Rational(350608, 1000000), sp.Rational(350609, 1000000)) == 1),
            "Exact m=0 alpha=2 threshold (16+sqrt(106))/75 bracketed in (0.350608, 0.350609)")
    # Density IVT check: asymptotic leading polynomial of P_grav(m=0)/D2^2 along U = c*sqrt(D2)
    c_iv = sp.Symbol("c_iv", real=True)
    P_m0_U = sp.expand(P_grav.subs({m: 0, j: (-1 + sp.sqrt(1 + 4 * D2 / A2)) / 2, alpha: 1 + sp.sqrt(D2 + c_iv * sp.sqrt(D2))}))
    lead_c = sp.factor(sp.limit(P_m0_U / D2**2, D2, sp.oo))
    lead_exp = -sp.Rational(4, 3) * (c_iv**2 - 6 * A2 - 3) * (3 * c_iv**2 - 2 * A2 - 1)
    require(bool(sp.expand(lead_c - lead_exp) == 0), "Density IVT leading asymptotics lead(c)")
    require(bool(sp.expand(lead_c.subs(c_iv, 0) + 4 * (2 * A2 + 1)**2) == 0), "lead(0) = -4*(2*A2+1)^2 < 0")
    require(bool(sp.expand(lead_c.subs(c_iv, sp.sqrt(2)) - sp.Rational(4, 3) * (6 * A2 + 1) * (5 - 2 * A2)) == 0),
            "lead(sqrt(2)) = (4/3)*(6*A2+1)*(5-2*A2) > 0 for all A2 in (0,1)")

    # 5.1 Theorem 5: Exhaustive Diophantine proof that P_grav(n, j, 0, 1/6) != 0 for ALL n >= 3, j >= 0
    C_s = sp.Symbol("C_s")
    F1_16 = C_s**2 - (12 * n_s**2 - 32 * n_s + 22) * C_s + (36 * n_s**4 - 192 * n_s**3 + 324 * n_s**2 - 168 * n_s)
    F2_16 = C_s**2 - (12 * n_s**2 - 16 * n_s + 6) * C_s + (36 * n_s**4 - 96 * n_s**3 + 36 * n_s**2 + 24 * n_s)
    require(bool(sp.expand(P_grav.subs({alpha: n_s, m: 0, A2: sp.Rational(1, 6)})
                           + sp.Rational(1, 324) * F1_16.subs(C_s, j * (j + 1)) * F2_16.subs(C_s, j * (j + 1))) == 0),
            "Exact factorization P_grav(n, j, 0, 1/6) == -(1/324)*F1*F2")
    D1_16 = (12 * n_s**2 - 32 * n_s + 22)**2 - 4 * (36 * n_s**4 - 192 * n_s**3 + 324 * n_s**2 - 168 * n_s)
    D2_16 = (12 * n_s**2 - 16 * n_s + 6)**2 - 4 * (36 * n_s**4 - 96 * n_s**3 + 36 * n_s**2 + 24 * n_s)
    require(bool(sp.expand(D1_16 - ((16 * n_s - 23)**2 - 45)) == 0), "Disc_C(F1) == (16n-23)^2 - 45")
    require(bool(sp.expand(D2_16 - ((16 * n_s - 9)**2 - 45)) == 0), "Disc_C(F2) == (16n-9)^2 - 45")

    # Exhaustively enumerate ALL divisor pairs d1*d2 = 45 (d1, d2 in Z, |d1| <= |d2|) giving a = (d1+d2)/2:
    a_vals = set()
    for d1 in range(1, 46):
        if 45 % d1 == 0:
            d2 = 45 // d1
            if (d1 + d2) % 2 == 0:
                av = (d1 + d2) // 2
                a_vals.add(av)
                a_vals.add(-av)
    require(bool(a_vals == {-23, -9, -7, 7, 9, 23}), "Complete set of integer solutions to a^2 - y^2 = 45")
    valid_n_ge3 = []
    for shift in (23, 9):
        for av in sorted(a_vals):
            if (av + shift) % 16 == 0:
                nv = (av + shift) // 16
                if nv >= 3:
                    valid_n_ge3.append(nv)
    require(bool(len(valid_n_ge3) == 0), "Zero integer solutions (n >= 3, j >= 0) of P_grav(n, j, 0, 1/6) == 0")

    # 5.2 Explicit smooth-on-C^2\{0} REAL non-toric linearized bulk-order (alpha=2) mode at A^2 = 1/6 (j=2, m_R=0, m_L=+-2)
    coords4 = [z1, z2, zb1, zb2]
    K0_6 = r2**6
    g0_6 = sp.Matrix(2, 2, lambda a, b: sp.diff(K0_6, zs[a], zbs[b]))
    g0inv_6 = sp.Matrix(2, 2, lambda b, a: ((1 if a == b else 0) - sp.Rational(5, 6) * zbs[b] * zs[a] / r2) / (6 * r2**5))
    Ric0_6 = sp.Matrix(2, 2, lambda a, b: -10 * ((1 if a == b else 0) / r2 - zbs[a] * zs[b] / r2**2))
    R0_6 = -sp.Rational(10, 3) / r2**6
    require(bool(sp.simplify(g0_6 * g0inv_6 - sp.eye(2)) == sp.zeros(2, 2)), "g0_6 inverse at beta=6")

    # REAL non-toric quadrupolar perturbation phi_real = r2^10 * (z1^2 * zb2^2 + zb1^2 * z2^2)
    phi_r = r2**10 * (z1**2 * zb2**2 + zb1**2 * z2**2)
    dg_r = sp.Matrix(2, 2, lambda a, b: sp.diff(phi_r, zs[a], zbs[b]))
    d_ginv_r = -g0inv_6 * dg_r * g0inv_6
    d_logdet_r = sp.factor(sum(g0inv_6[b, a] * dg_r[a, b] for a in range(2) for b in range(2)))
    d_Ric_r = sp.Matrix(2, 2, lambda a, b: -sp.diff(d_logdet_r, zs[a], zbs[b]))
    d_R_r = sp.factor(2 * sum(d_ginv_r[b, a] * Ric0_6[a, b] + g0inv_6[b, a] * d_Ric_r[a, b] for a in range(2) for b in range(2)))
    require(bool(sp.simplify(d_R_r + sp.Rational(20, 3) * (z1**2 * zb2**2 + zb1**2 * z2**2) / r2**2) == 0),
            "Non-toric real mode has exact nonzero dR = -(20/3)*(z1^2 zb2^2 + zb1^2 z2^2)/r^4")
    M0_6 = g0inv_6 * Ric0_6
    d_Ric2_r = sp.factor(4 * ((d_ginv_r * Ric0_6 * M0_6).trace() + (g0inv_6 * d_Ric_r * M0_6).trace()))
    d_lapR_r = sp.factor(2 * sum(d_ginv_r[b, a] * sp.diff(R0_6, zs[a], zbs[b]) + g0inv_6[b, a] * sp.diff(d_R_r, zs[a], zbs[b])
                                 for a in range(2) for b in range(2)))
    d_lam1_r = sp.factor(sp.Rational(1, 2) * d_lapR_r + sp.Rational(2, 3) * d_Ric2_r - sp.Rational(2, 3) * R0_6 * d_R_r)
    dA_r = sp.Matrix(2, 2, lambda a, b: sp.factor(
        d_R_r * Ric0_6[a, b] + R0_6 * d_Ric_r[a, b]
        - sp.Rational(1, 2) * R0_6 * d_R_r * g0_6[a, b] - sp.Rational(1, 4) * R0_6**2 * dg_r[a, b]
        - d_lam1_r * g0_6[a, b]
    ))

    # Smooth (2,0) and (0,2) components for REAL mode phi_r = phi_c + conj(phi_c):
    W_r = sp.zeros(4, 4)
    for a in range(2):
        for b in range(2):
            W_r[a, 2 + b] = sp.I * dA_r[a, b]
            W_r[2 + b, a] = -sp.I * dA_r[a, b]
    W_r[0, 1] = -sp.I * sp.Rational(400, 3) * (z1 * zb2**3 - zb1**3 * z2) / r2**3
    W_r[1, 0] = -W_r[0, 1]
    W_r[2, 3] = -sp.I * sp.Rational(400, 3) * (z1**3 * zb2 - zb1 * z2**3) / r2**3
    W_r[3, 2] = -W_r[2, 3]

    # Verify full 4D closure d(W_r) == 0 in all 4 components and i_E(W_r) == 0.
    for I_i in range(4):
        for J_i in range(I_i + 1, 4):
            for K_i in range(J_i + 1, 4):
                c_cl = sp.simplify(sp.diff(W_r[J_i, K_i], coords4[I_i])
                                   + sp.diff(W_r[K_i, I_i], coords4[J_i])
                                   + sp.diff(W_r[I_i, J_i], coords4[K_i]))
                require(bool(c_cl == 0), f"Real non-toric A^2=1/6 d(Omega2)==0 at ({I_i},{J_i},{K_i})")

    E_vec = [z1, z2, zb1, zb2]
    for J_i in range(4):
        require(bool(sp.simplify(sum(E_vec[I_i] * W_r[I_i, J_i] for I_i in range(4))) == 0),
                f"Real non-toric i_E(Omega2)[{J_i}] == 0")

    # Explicit smooth REAL 1-form delta(omega) on C^2 \ {0} (combining +4i and -4i L3-eigenspaces):
    # Split W_r into m_L = +2 part (from phi_c) and m_L = -2 part (from conj(phi_c)) via om_r = om_c + conj(om_c):
    om_c = [
        -25 * sp.I * z1 * zb2**2 * (8 * z1**2 * zb1**2 - z1 * z2 * zb1 * zb2 + 8 * z2**2 * zb2**2) / (3 * r2**4),
        -425 * sp.I * z1**3 * zb1 * zb2**3 / (3 * r2**4),
        425 * sp.I * z1**3 * z2 * zb2**3 / (3 * r2**4),
        25 * sp.I * z1**2 * zb2 * (8 * z1**2 * zb1**2 - z1 * z2 * zb1 * zb2 + 8 * z2**2 * zb2**2) / (3 * r2**4),
    ]
    # Complex conjugate 1-form swaps (dz1, dz2) <-> (dzb1, dzb2) and conjugates coeffs (z <-> zb, i -> -i):
    def conj_expr(e):
        t1, t2 = sp.symbols("_t1 _t2")
        return e.subs({sp.I: -sp.I, z1: t1, z2: t2}).subs({zb1: z1, zb2: z2}).subs({t1: zb1, t2: zb2})
    om_r = [
        sp.factor(om_c[0] + conj_expr(om_c[2])),
        sp.factor(om_c[1] + conj_expr(om_c[3])),
        sp.factor(om_c[2] + conj_expr(om_c[0])),
        sp.factor(om_c[3] + conj_expr(om_c[1])),
    ]
    for I_i in range(4):
        for J_i in range(I_i + 1, 4):
            require(bool(sp.simplify(sp.diff(om_r[J_i], coords4[I_i]) - sp.diff(om_r[I_i], coords4[J_i]) - W_r[I_i, J_i]) == 0),
                    f"Real smooth d(delta_omega) == Omega2 at ({I_i},{J_i})")
    require(bool(sp.simplify(sum(E_vec[I_i] * om_r[I_i] for I_i in range(4))) == 0),
            "Real smooth i_E(delta_omega) == 0")
    # Verify reality of om_r: conj(om_r[0]) == om_r[2] and conj(om_r[1]) == om_r[3].
    require(bool(sp.simplify(conj_expr(om_r[0]) - om_r[2]) == 0), "delta_omega reality comp 0<->2")
    require(bool(sp.simplify(conj_expr(om_r[1]) - om_r[3]) == 0), "delta_omega reality comp 1<->3")

    # 5.3 Symbolic verification of 3-line Euler dbar-homotopy solver for weight k > 0
    k_w = sp.Symbol("k_w", positive=True)
    G1_f = sp.Function("G1_f")(z1, z2, zb1, zb2)
    G2_f = sp.Function("G2_f")(z1, z2, zb1, zb2)
    H_eul = (2 / k_w) * (zb1 * G1_f + zb2 * G2_f)
    d1_H = sp.expand(sp.diff(H_eul, zb1).subs(sp.diff(G2_f, zb1), sp.diff(G1_f, zb2)))
    d1_H = sp.simplify(d1_H.subs(sp.diff(G1_f, zb1), ((k_w / 2 - 1) * G1_f - zb2 * sp.diff(G1_f, zb2)) / zb1))
    d2_H = sp.expand(sp.diff(H_eul, zb2).subs(sp.diff(G1_f, zb2), sp.diff(G2_f, zb1)))
    d2_H = sp.simplify(d2_H.subs(sp.diff(G2_f, zb2), ((k_w / 2 - 1) * G2_f - zb1 * sp.diff(G2_f, zb1)) / zb2))
    require(bool(sp.simplify(d1_H - G1_f) == 0 and sp.simplify(d2_H - G2_f) == 0),
            "Exact Euler dbar-homotopy solver d_{zb_a} H = G_a for all weight k > 0")


def verify_section_6():
    """Theorem 6: Linearized ddbar-exact trace-free STU vector-multiplet rigidity on fixed full GR (s > 0)."""
    rho, beta, s, j, m, ep, d = sp.symbols("rho beta s j m ep d", positive=True)
    u = sp.Function("u")(rho)
    F = beta * rho**2 + s * rho**3
    R11 = -sp.Rational(3, 2) * s
    R33 = (1 - beta) / rho - sp.Rational(3, 2) * s
    R = 2 * R11 + 2 * R33
    C_ang = j * (j + 1) - m**2

    def Lap(f):
        return (1 / rho) * sp.diff(F * sp.diff(f, rho), rho) - (rho / F) * m**2 * f - (1 / rho) * C_ang * f
    def ddbar_12(f):
        return sp.Rational(1, 2) * (sp.diff(F * sp.diff(f, rho) / rho, rho) - (rho / F) * m**2 * f)
    def ddbar_34(f):
        return sp.Rational(1, 2) * (F * sp.diff(f, rho) / rho**2 - (1 / rho) * C_ang * f)

    M_u = sp.expand(rho * (sp.Rational(1, 4) * Lap(Lap(u)) - (R / 12) * Lap(u)
                           + sp.Rational(1, 3) * (R11 * ddbar_12(u) + R33 * ddbar_34(u))))

    # 6.1 Formal self-adjointness in L^2(vol_h = rho drho)
    coeffs = [
        sp.simplify(M_u.coeff(sp.diff(u, rho, k)) if k > 0
                    else M_u.subs({sp.diff(u, rho, r_k): 0 for r_k in range(1, 5)}, simultaneous=True).coeff(u))
        for k in range(5)
    ]
    require(bool(sp.simplify(M_u - sum(coeffs[k] * sp.diff(u, rho, k) for k in range(5))) == 0), "M_u coeff decomposition")
    M_adj = sum((-1)**k * sp.diff(coeffs[k] * u, rho, k) for k in range(5))
    require(bool(sp.simplify(M_u - M_adj) == 0), "Full-GR STU vector operator M is formally self-adjoint")

    # 6.2 Exact Sturm-Liouville + 1-step Hardy-SOS differential identity
    a2 = rho**3 * (beta + rho * s)**2 / 4
    a1 = -rho * (beta**2 - 3 * beta * j**2 - 3 * beta * j + 3 * beta * m**2 + 7 * beta * rho * s - beta
                 - 3 * j**2 * rho * s - 3 * j * rho * s + 3 * m**2 * rho * s - 3 * m**2 + 6 * rho**2 * s**2 - rho * s) / 6
    a0 = (
        3 * beta**2 * j**4 + 6 * beta**2 * j**3 - 6 * beta**2 * j**2 * m**2 + 3 * beta**2 * j**2 - 6 * beta**2 * j * m**2
        + 3 * beta**2 * m**4 - 2 * beta**2 * m**2 + 6 * beta * j**4 * rho * s + 12 * beta * j**3 * rho * s
        - 12 * beta * j**2 * m**2 * rho * s + 6 * beta * j**2 * m**2 + 6 * beta * j**2 * rho * s
        - 12 * beta * j * m**2 * rho * s + 6 * beta * j * m**2 + 6 * beta * m**4 * rho * s - 6 * beta * m**4
        - 2 * beta * m**2 * rho * s + 2 * beta * m**2 + 3 * j**4 * rho**2 * s**2 + 6 * j**3 * rho**2 * s**2
        - 6 * j**2 * m**2 * rho**2 * s**2 + 6 * j**2 * m**2 * rho * s + 3 * j**2 * rho**2 * s**2
        - 6 * j * m**2 * rho**2 * s**2 + 6 * j * m**2 * rho * s + 3 * m**4 * rho**2 * s**2 - 6 * m**4 * rho * s
        + 3 * m**4 - 3 * m**2 * rho**2 * s**2 + 2 * m**2 * rho * s
    ) / (12 * rho * (beta + rho * s)**2)
    p_fn = sp.Rational(1, 4) * rho**2 * (beta + rho * s) * (beta + 2 * rho * s)
    a1_eff = sp.expand(a1 + sp.diff(p_fn, rho) - p_fn**2 / a2)
    B_expr = (u * sp.diff(a2 * sp.diff(u, rho, 2), rho) - sp.diff(u, rho) * a2 * sp.diff(u, rho, 2)
              - a1 * u * sp.diff(u, rho) - p_fn * sp.diff(u, rho)**2)

    ident = sp.simplify(
        u * M_u - (a2 * (sp.diff(u, rho, 2) + (p_fn / a2) * sp.diff(u, rho))**2
                   + a1_eff * sp.diff(u, rho)**2 + a0 * u**2 + sp.diff(B_expr, rho))
    )
    require(bool(ident == 0), "Exact full-GR STU vector Hardy-SOS differential identity")

    # 6.3 Monomial-by-monomial strict positivity of a1_eff (18 terms) and nonnegativity of a0 (60 terms)
    a1_printed = (
        rho**2 * s * (d**2 / 2 + d * m + d / 2 + ep / 12 + m / 2 + sp.Rational(1, 4))
        + rho * (d**2 * (ep + 1) / 2 + d * m * (ep + 1) + d * (ep + 1) / 2 + ep**2 / 12
                 + ep * m / 2 + ep / 3 + m**2 / 2 + m / 2 + sp.Rational(1, 4))
    )
    require(bool(sp.expand(a1_eff.subs({beta: 1 + ep, j: m + d}) - a1_printed) == 0),
            "a1_eff matches printed 18-monomial Theorem 6 expression")
    a1_sub = sp.Poly(sp.expand(a1_eff.subs({beta: 1 + ep, j: m + d})), ep, m, d, rho, s)
    require(len(a1_sub.terms()) == 18, "a1_eff has exactly 18 monomials")
    for mon, c in a1_sub.terms():
        require(bool(c > 0), f"a1_eff monomial {mon} strictly positive (c={c})")

    a0_num_sub = sp.Poly(sp.expand((a0 * 12 * rho * (beta + rho * s)**2).subs({beta: 1 + ep, j: m + d})), ep, m, d, rho, s)
    require(len(a0_num_sub.terms()) == 60, "a0_num has exactly 60 monomials")
    for mon, c in a0_num_sub.terms():
        require(bool(c > 0), f"a0_num monomial {mon} strictly positive (c={c})")

    # 6.4 Asymptotic AdS_5 indicial roots and boundary term vanishing at rho -> 0^+ and rho -> inf
    g_s = sp.Symbol("g_s", real=True)
    M_pow = sp.expand(M_u.subs(u, rho**g_s).doit())
    lead_inf = sp.factor(sp.limit(M_pow / rho**(g_s + 1), rho, sp.oo))
    require(bool(sp.expand(lead_inf - sp.Rational(1, 4) * s**2 * g_s * (g_s + 1)**2 * (g_s + 2)) == 0),
            "AdS_5 asymptotic indicial polynomial == (1/4)*s^2*g*(g+1)^2*(g+2)")

    c1, c2, c3, k0, k1, k2 = sp.symbols("c1 c2 c3 k0 k1 k2", real=True)
    z_inv = sp.Symbol("z_inv", positive=True)
    B_ads = sp.expand(B_expr.subs(u, c1 / rho + c2 / rho**2 + c3 / rho**3).doit()).subs(rho, 1 / z_inv)
    require(bool(sp.limit(B_ads, z_inv, 0) == 0), "Boundary term B(oo) == 0 for normalizable AdS_5 decay")
    B_hor = sp.expand(B_expr.subs(u, k0 + k1 * rho + k2 * rho**2).doit())
    require(bool(sp.limit(B_hor, rho, 0) == 0), "Boundary term B(0^+) == 0 for smooth-at-horizon perturbation")


def main():
    verify_section_1()
    print(f"[PASS] Section 1 (Theorem 1: SU(2,2) orbits, f_infty=0 branch, interior null-locus trichotomy) [{CHECKS} checks]")
    c1 = CHECKS
    verify_section_2_and_3()
    print(f"[PASS] Sections 2-3 (Theorems 2-3: Single-U(1) Calabi minimal & STU, Bochner, Liouville, Seifert, CTC) [{CHECKS - c1} checks]")
    c2 = CHECKS
    verify_section_4_and_5()
    print(f"[PASS] Sections 4-5 (Theorems 4-5: LeBrun-Toda slice, fixed-J0 NH-GR spectra, A^2=1/6 formal bulk series) [{CHECKS - c2} checks]")
    c3 = CHECKS
    verify_section_6()
    print(f"[PASS] Section 6 (Theorem 6: Linearized trace-free STU vector-multiplet rigidity on full GR) [{CHECKS - c3} checks]")
    print(f"ALL {CHECKS} EXACT CHECKS PASSED.")


if __name__ == "__main__":
    main()
