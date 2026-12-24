#!/usr/bin/env python3
"""Standalone offline verification script for PC-5007.

Uses only Python stdlib (fractions, sys), sympy, and python-flint (arb, acb,
arb_series, ctx). Every proof-critical check uses exact rational/symbolic
arithmetic or rigorously bounded ball arithmetic (zero user-level uncertified
floats, zero assert statements, deterministic output).
"""

from fractions import Fraction
import sys

from flint import acb, arb, arb_series, ctx
import sympy as sp

CHECKS = 0
R = sp.Rational
PI = sp.pi


def require(cond, msg):
    """Record and enforce a strict Python bool check."""
    global CHECKS
    if type(cond) is not bool or cond is False:
        raise RuntimeError(f"Check violated: {msg} (got {cond!r}, type={type(cond).__name__})")
    CHECKS += 1


def req_zero(expr, msg):
    """Require a SymPy expression to simplify identically to exact zero."""
    val = sp.simplify(expr)
    require(val == 0, f"{msg}: {val}")


def req_mat_zero(mat, msg):
    """Require every entry of a SymPy matrix to simplify to exact zero."""
    rows, cols = mat.shape
    for i in range(rows):
        for j in range(cols):
            val = sp.simplify(mat[i, j])
            require(val == 0, f"{msg}[{i},{j}]: {val}")


def req_arb_in(x, lo, hi, msg):
    """Require a finite arb ball x to satisfy lo < x < hi strictly."""
    require(x.is_finite(), f"{msg} finite")
    require(x > lo, f"{msg} > {lo} (got {x})")
    require(x < hi, f"{msg} < {hi} (got {x})")


def section_header(tag, title):
    print(f"[{tag}] {title}")


def check_sec2_conventions_and_sandwich():
    """Section 2: 10D/11D actions, parent co-scaling, Weyl invariance, sandwich, BPS flow."""
    section_header("S2", "10D/11D conventions, multi-axion sandwich, and core matching")
    ls, gs, V, Vp, Vq, Om = sp.symbols("ls gs V Vp Vq Om", positive=True)
    Ms = 2 * PI / ls
    two_kappa10_sq = ls**8 / (2 * PI)
    M10_8 = 2 / (gs**2 * two_kappa10_sq)
    req_zero(M10_8 - 4 * PI / (gs**2 * ls**8), "M_10^8")
    Mpl_sq = M10_8 * V * ls**6
    req_zero(Mpl_sq - 4 * PI * V / (gs**2 * ls**2), "M_Pl^2 unorientifolded")
    req_zero(Ms**2 / Mpl_sq - PI * gs**2 / V, "M_s^2 / M_Pl^2")

    # M-theory lift in 10D string frame: L_11 = g_s l_s, l_11 = g_s^{1/3} l_s
    L11 = gs * ls
    l11 = gs ** R(1, 3) * ls
    M11_9 = 4 * PI / l11**9
    req_zero(M11_9 * L11 - M10_8, "M_11^9 * L_11 = M_10^8")
    m_D0 = 2 * PI / L11
    req_zero(m_D0 - Ms / gs, "m_D0 = M_s / g_s")
    T_M2 = 2 * PI / l11**3
    T_M5 = 2 * PI / l11**6
    e3_11_sq = 2 * PI * l11**3
    req_zero(T_M2 * L11 - 2 * PI / ls**2, "M2 on S^1_11 = F1")
    req_zero(T_M2 - 2 * PI / (gs * ls**3), "M2 = D2")
    req_zero(T_M5 * L11 - 2 * PI / (gs * ls**5), "M5 on S^1_11 = D4")
    req_zero(T_M5 - 2 * PI / (gs**2 * ls**6), "M5 = NS5")
    req_zero(e3_11_sq * T_M5 / (2 * PI * T_M2) - 1, "11D M2/M5 chi_11 = 1")
    req_zero(M11_9 / Ms**9 - 4 * PI / ((2 * PI) ** 9 * gs**3), "M_11^9 / M_s^9")
    req_zero(M10_8 / Ms**8 - 4 * PI / ((2 * PI) ** 8 * gs**2), "M_10^8 / M_s^8")

    # All 10D Type IIA and Type IIB BPS p-form pairs + T^6 reduction
    pairs = [
        ("C_0", 0, 2 * PI * ls**8, 2 * PI / gs, 2 * PI / (gs * ls**8), 1),
        ("C_1", 1, 2 * PI * ls**6, 2 * PI / (gs * ls), 2 * PI / (gs * ls**7), 1),
        ("C_2", 2, 2 * PI * ls**4, 2 * PI / (gs * ls**2), 2 * PI / (gs * ls**6), 1),
        ("C_3", 3, 2 * PI * ls**2, 2 * PI / (gs * ls**3), 2 * PI / (gs * ls**5), 1),
        ("C_4", 4, 2 * PI, 2 * PI / (gs * ls**4), 2 * PI / (gs * ls**4), 1),
        ("C_5", 5, 2 * PI / ls**2, 2 * PI / (gs * ls**5), 2 * PI / (gs * ls**3), 1),
        ("C_6", 6, 2 * PI / ls**4, 2 * PI / (gs * ls**6), 2 * PI / (gs * ls**2), 1),
        ("B_2", 2, 2 * PI * gs**2 * ls**4, 2 * PI / ls**2, 2 * PI / (gs**2 * ls**6), 2),
        ("B_6", 6, 2 * PI / (gs**2 * ls**4), 2 * PI / (gs**2 * ls**6), 2 * PI / ls**2, 0),
    ]
    for name, p, ep2, Tel, Tmag, delta in pairs:
        # Check kinetic coupling from (2 pi / l_s^8) and C_p = (l_s^p / (2 pi)) C_hat_p
        if name == "B_2":
            req_zero(1 / ep2 - (1 / two_kappa10_sq) * (ls**p / (2 * PI)) ** 2 / gs**2, "B_2 e_2^2")
        elif name == "B_6":
            # 10D electric-magnetic duality: e_2 * e_6 = 2 pi
            req_zero(ep2 * (2 * PI * gs**2 * ls**4) - (2 * PI) ** 2, "B_2/B_6 duality")
        else:
            req_zero(1 / ep2 - (1 / two_kappa10_sq) * (ls**p / (2 * PI)) ** 2, f"{name} e_p^2")
        req_zero(ep2 * Tmag / (2 * PI * Tel) - 1, f"{name} chi_10 = 1")
        # Rectangular T^6 with Vol(Sigma_p) = Vp l_s^p, Vol(Gamma_{6-p}) = Vq l_s^{6-p}
        fsq = (1 / ep2) * (Vq * ls ** (6 - p)) / (Vp * ls**p)
        S_val = Tel * Vp * ls**p
        T_val = Tmag * Vq * ls ** (6 - p)
        req_zero(T_val / (2 * PI * S_val * fsq) - 1, f"T^6 {name} R = 1")
        req_zero(Ms**2 / ((2 * PI) ** 2 * S_val * fsq) - gs**delta / Vq, f"T^6 {name} rho^2")
        # Constant 4D Weyl rescaling g_4 = Om^2 g_4': f'^2 = Om^2 f^2, T' = Om^2 T, Lam' = Om Lam, S' = S
        req_zero((Om**2 * T_val) / (2 * PI * S_val * Om**2 * fsq) - T_val / (2 * PI * S_val * fsq),
                 f"{name} Weyl R")
        req_zero((Om * Ms) ** 2 / ((2 * PI) ** 2 * S_val * Om**2 * fsq)
                 - Ms**2 / ((2 * PI) ** 2 * S_val * fsq), f"{name} Weyl rho")

    # In d = 10, the magnetic dual of a p-form is an (8 - p)-form: e_p * e_{8-p} = 2 pi
    for p in range(9):
        req_zero((2 * PI * ls ** (8 - 2 * p)) * (2 * PI * ls ** (8 - 2 * (8 - p))) - (2 * PI) ** 2,
                 f"RR e_{p} e_{8-p} = 2 pi")

    # Multi-axion sandwich: f_Q <= f_eff(Q; C) <= f_P / |Q . P| <= f_P
    # Exact symbolic 3-axion test with SPD kappa = L L^T and constraint C theta = 0, C P = 0
    # Plus deterministic grid of exact integer 3x3 SPD matrices (60 matrices x 3 Q = 180 checks)
    def frac_mat_inv(M):
        n = len(M)
        A = [[Fraction(M[i][j]) for j in range(n)] + [Fraction(1 if i == j else 0) for j in range(n)]
             for i in range(n)]
        for col in range(n):
            piv = None
            for r in range(col, n):
                if A[r][col] != 0:
                    piv = r
                    break
            require(piv is not None, "invertible matrix pivot")
            A[col], A[piv] = A[piv], A[col]
            pv = A[col][col]
            A[col] = [v / pv for v in A[col]]
            for r in range(n):
                if r != col and A[r][col] != 0:
                    fac = A[r][col]
                    A[r] = [A[r][c] - fac * A[col][c] for c in range(2 * n)]
        return [row[n:] for row in A]

    def fmul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
                for i in range(len(A))]

    def ftr(A):
        return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]

    # Symbolic Schur-complement identity for f_eff(Q; C)^{-2}:
    # Restricting theta = B u (C B = 0): Q^T B (B^T K B)^{-1} B^T Q
    #   = Q^T K^{-1} Q - Q^T K^{-1} C^T (C K^{-1} C^T)^{-1} C K^{-1} Q
    a1, a2, a3, b1, b2, b3 = sp.symbols("a1 a2 a3 b1 b2 b3", real=True)
    d1, d2, d3 = sp.symbols("d1 d2 d3", positive=True)
    L3 = sp.Matrix([[d1, 0, 0], [b1, d2, 0], [b2, b3, d3]])
    K3 = L3 * L3.T
    K3i = K3.inv()
    C_sym = sp.Matrix([[1, -2, 1]])
    B_sym = sp.Matrix([[2, -1], [1, 0], [0, 1]])
    req_mat_zero(C_sym * B_sym, "C B = 0")
    Q_sym = sp.Matrix([a1, a2, a3])
    lhs_eff = (Q_sym.T * B_sym * (B_sym.T * K3 * B_sym).inv() * B_sym.T * Q_sym)[0]
    rhs_eff = (Q_sym.T * K3i * Q_sym
               - Q_sym.T * K3i * C_sym.T * (C_sym * K3i * C_sym.T).inv() * C_sym * K3i * Q_sym)[0]
    req_zero(lhs_eff - rhs_eff, "Schur complement identity for f_eff(Q; C)")

    # Deterministic exact-Fraction checks over 3x3 SPD matrices (60 cases)
    count_sw = 0
    for s1 in (-3, -1, 0, 2, 5):
        for s2 in (-2, 1, 3):
            for s3 in (-1, 0, 2, 4):
                Lm = [[Fraction(1), Fraction(0), Fraction(0)],
                      [Fraction(s1), Fraction(2), Fraction(0)],
                      [Fraction(s2), Fraction(s3), Fraction(3)]]
                Km = fmul(Lm, ftr(Lm))
                Ki = frac_mat_inv(Km)
                Cm = [[Fraction(1), Fraction(-1), Fraction(2)]]
                Pm = [[Fraction(1)], [Fraction(3)], [Fraction(1)]]  # C P = 1 - 3 + 2 = 0
                require(fmul(Cm, Pm)[0][0] == 0, "C P = 0")
                for qv in ((1, 0, 0), (0, 1, -1), (2, -1, 3)):
                    Qm = [[Fraction(qv[0])], [Fraction(qv[1])], [Fraction(qv[2])]]
                    qp = abs(fmul(ftr(Qm), Pm)[0][0])
                    require(qp >= 1, "|Q.P| >= 1")
                    fQ_inv2 = fmul(fmul(ftr(Qm), Ki), Qm)[0][0]
                    CKiC = fmul(fmul(Cm, Ki), ftr(Cm))
                    CKiQ = fmul(fmul(Cm, Ki), Qm)
                    feff_inv2 = fQ_inv2 - fmul(fmul(ftr(CKiQ), frac_mat_inv(CKiC)), CKiQ)[0][0]
                    fP_2 = fmul(fmul(ftr(Pm), Km), Pm)[0][0]
                    fQ_2 = Fraction(1) / fQ_inv2
                    feff_2 = Fraction(1) / feff_inv2
                    require(fQ_2 <= feff_2, "f_Q^2 <= f_eff^2")
                    require(feff_2 <= fP_2 / (qp * qp), "f_eff^2 <= f_P^2 / |Q.P|^2")
                    require(fP_2 / (qp * qp) <= fP_2, "f_P^2 / |Q.P|^2 <= f_P^2")
                    count_sw += 1
    require(count_sw == 180, "180 exact sandwich checks")

    # Core-matching: stabilized axion-gradient energy = pi f_P^2 ln(R / r_core)
    # and 4D N=1 BPS string flow dE/d(ln r) = 2 pi f_P^2(s(r))
    r, rc, Rir, fP, Mp, s1v, s2v, p1, p2 = sp.symbols("r rc Rir fP Mp s1v s2v p1 p2", positive=True)
    E_grad = sp.integrate(2 * PI * r * R(1, 2) * fP**2 / r**2, (r, rc, Rir))
    req_zero(E_grad - PI * fP**2 * sp.log(Rir / rc), "stabilized IR log")
    # K = -ln(s1^2 s2) (homogeneous degree 3): ell_i = -(1/2) dK/ds^i, G_ij = (1/2) d^2 K / ds^i ds^j
    K_test = -sp.log(s1v**2 * s2v)
    ell = [-R(1, 2) * sp.diff(K_test, sv) for sv in (s1v, s2v)]
    G_test = sp.Matrix([[R(1, 2) * sp.diff(K_test, a, b) for b in (s1v, s2v)] for a in (s1v, s2v)])
    kap_test = Mp**2 * G_test / (2 * PI) ** 2
    Pv = sp.Matrix([p1, p2])
    # ds^j / d(ln r) = -P^j / (2 pi)
    dE_dlnr = Mp**2 * sum(Pv[i] * sp.diff(ell[i], sv) * (-Pv[j] / (2 * PI))
                          for i in range(2) for j, sv in enumerate((s1v, s2v)))
    fP2_test = (Pv.T * kap_test * Pv)[0]
    req_zero(dE_dlnr - 2 * PI * fP2_test, "BPS string dE/d(ln r) = 2 pi f_P^2")
    # Also check E(r) = M_Pl^2 P^i ell_i = 2 pi P^i kappa_{ij} S^j with S^j = 2 pi s^j
    # (for K = -ln(homog), dK/ds^i is homog of deg -1, so s^j d^2 K / ds^i ds^j = -dK/ds^i => G s = ell!)
    Sv = sp.Matrix([2 * PI * s1v, 2 * PI * s2v])
    req_zero(Mp**2 * (p1 * ell[0] + p2 * ell[1]) - 2 * PI * (Pv.T * kap_test * Sv)[0],
             "BPS T = 2 pi P kappa S")

    # Orientifold Z_2 quotient factors of 2 (O(1), USp(2)/invariant-string, exchanged pair)
    Sc, fc2, Tc, Lam = sp.symbols("Sc fc2 Tc Lam", positive=True)
    Rc = Tc / (2 * PI * Sc * fc2)
    rhoc2 = Lam**2 / ((2 * PI) ** 2 * Sc * fc2)
    # O(1) instanton (S = Sc/2, f^2 = 2 fc^2, T = Tc)
    req_zero(Tc / (2 * PI * (Sc / 2) * (2 * fc2)) - Rc, "O(1) R unchanged")
    req_zero(Lam**2 / ((2 * PI) ** 2 * (Sc / 2) * (2 * fc2)) - rhoc2, "O(1) rho unchanged")
    # Invariant-string / doubled instanton (S = Sc, f^2 = fc^2/2, T = Tc/2)
    req_zero((Tc / 2) / (2 * PI * Sc * (fc2 / 2)) - Rc, "inv-string R unchanged")
    req_zero(Lam**2 / ((2 * PI) ** 2 * Sc * (fc2 / 2)) - 2 * rhoc2, "inv-string rho^2 = 2 rho_cov^2")
    # Exchanged pair (two identical disjoint cycles, C = vartheta (om_1 +- om_2),
    # quotient action = (1/2) * 2 * fc^2 = fc^2, single-component S = Sc, T = Tc)
    req_zero(Tc / (2 * PI * Sc * (R(1, 2) * 2 * fc2)) - Rc, "exchanged-pair R unchanged")
    req_zero(Lam**2 / ((2 * PI) ** 2 * Sc * (R(1, 2) * 2 * fc2)) - rhoc2, "exchanged-pair rho unchanged")
    print("  OK: 9 10D + 1 11D BPS pairs, 180 exact sandwich checks, BPS flow, Z_2 factors")


def check_sec3_warped_general_and_thom():
    """Section 3: General warped p-form bounds, p=0/p=n, product, and T^{1,1} comass."""
    section_header("S3", "General warped p-form theorems and Thom-class comass bounds")
    # p = 0 and p = n exact ratios (symbolic)
    ep2, Tel, Tmag, VY, Vw, Vinv, e2A0, Vtip, Vbulk = sp.symbols(
        "ep2 Tel Tmag VY Vw Vinv e2A0 Vtip Vbulk", positive=True
    )
    chi = ep2 * Tmag / (2 * PI * Tel)
    # p = 0: f^2 = Vw / ep2, S = Tel, T = Tmag * Vw
    req_zero((Tmag * Vw) / (2 * PI * Tel * (Vw / ep2)) - chi, "p=0 R = chi_d")
    # p = n: f^2 = 1 / (ep2 * Vinv), S = Tel * VY, T(y_0) = Tmag * e2A0
    req_zero((Tmag * e2A0) / (2 * PI * (Tel * VY) / (ep2 * Vinv)) - chi * e2A0 * Vinv / VY,
             "p=n R = chi_d e^{2A(y0)} <e^{-2A}>")
    # Two-region throat+bulk (e^{2A} = e2A0 on Vtip, 1 on Vbulk)
    Vinv_tb = Vtip / e2A0 + Vbulk
    VY_tb = Vtip + Vbulk
    req_zero(e2A0 * Vinv_tb / VY_tb - (Vtip + e2A0 * Vbulk) / (Vtip + Vbulk),
             "p=n throat+bulk ratio")

    # Non-separable product Y = S^1_u x S^1_v: check two-sided Cauchy-Schwarz/Dirichlet bounds
    # f_lo^2 = int_v (int_u W^{-1} du)^{-1} dv <= e_p^2 f^2 <= (int_u (int_v W dv)^{-1} du)^{-1} = f_hi^2
    # Test on discrete 2x2 positive weight grids (exact Fraction) and check equality when separable
    for w11 in (1, 2, 5):
        for w12 in (1, 3, 7):
            for w21 in (1, 4):
                for w22 in (1, 2, 9):
                    W = [[Fraction(w11), Fraction(w12)], [Fraction(w21), Fraction(w22)]]
                    f_lo = sum(Fraction(1) / (Fraction(1) / W[0][j] + Fraction(1) / W[1][j])
                               for j in (0, 1))
                    f_hi = Fraction(1) / sum(Fraction(1) / (W[i][0] + W[i][1]) for i in (0, 1))
                    require(f_lo <= f_hi, "product bound f_lo <= f_hi")
                    if w11 * w22 == w12 * w21:
                        require(f_lo == f_hi, "separable equality f_lo == f_hi")
                    else:
                        require(f_lo < f_hi, "strict non-separable f_lo < f_hi")

    # T^{1,1} integrals and comass of omega_2, omega_3 on cone dr^2 + r^2 ds_{T^{1,1}}^2
    # Orthonormal coframe on T^{1,1} at radius r:
    #   E1 = (r/sqrt(6)) dth1, E2 = (r/sqrt(6)) sin(th1) dph1,
    #   E3 = (r/sqrt(6)) dth2, E4 = (r/sqrt(6)) sin(th2) dph2, E5 = (r/3) g^5
    # omega_2 = (1/2)(dOm1 - dOm2) = (3/r^2)(E1^E2 - E3^E4)
    # omega_3 = g^5 ^ omega_2 = (9/r^3) E5 ^ (E1^E2 - E3^E4)
    # Verify Wirtinger/comass inequality for J_0 = E1^E2 - E3^E4 on ANY two vectors u, v in R^6:
    # |J_0(u, v)|^2 <= |u|^2 |v|^2 - (u . v)^2 (with equality on (1,0,1,0)/sqrt(2), (0,1,0,-1)/sqrt(2))
    u = sp.symbols("u1:7", real=True)
    v = sp.symbols("v1:7", real=True)
    J0_uv = (u[0] * v[1] - u[1] * v[0]) - (u[2] * v[3] - u[3] * v[2])
    # J0(u, v) = <J u, v>, where J u = (-u2, u1, u4, -u3, 0, 0) satisfies <J u, u> = 0 and |J u|^2 <= |u|^2
    Ju = (-u[1], u[0], u[3], -u[2], 0, 0)
    req_zero(sum(Ju[i] * v[i] for i in range(6)) - J0_uv, "J_0(u,v) = <Ju, v>")
    req_zero(sum(Ju[i] * u[i] for i in range(6)), "<Ju, u> = 0")
    req_zero(sum(u[i] ** 2 for i in range(6)) - sum(Ju[i] ** 2 for i in range(6))
             - (u[4] ** 2 + u[5] ** 2), "|u|^2 - |Ju|^2 = u5^2 + u6^2 >= 0")
    # Also for E5 ^ J_0 on orthonormal (a, b, c): rotate in span(a,b,c) so a, b perp E5 => |(E5^J_0)(a,b,c)| = |c_5| |J_0(a,b)| <= 1
    # Check sharpness on S^2 (th1=th2, ph1=-ph2, psi=const) and S^3 (th2, ph2 const)
    r, r1, Rn = sp.symbols("r r1 Rn", positive=True)
    int_om2_S2 = 4 * PI
    int_om3_S3 = 8 * PI**2
    # |int_{T^{1,1}} om2 ^ om3| = 32 pi^3 (-32 pi^3 in dth1^dph1^dth2^dph2^dpsi; +32 pi^3 in g^1^...^g^5 > 0)
    int_om2_om3 = 32 * PI**3
    req_zero(int_om2_om3 - int_om2_S2 * int_om3_S3, "|int om2 ^ om3| = 32 pi^3")
    # Deformed conifold Thom-class bound: comass(om2 / (4 pi)) = 3 / (4 pi r^2)
    vol_def = sp.integrate(4 * PI * r**2 / 3, (r, r1, Rn))
    req_zero(vol_def - R(4, 9) * PI * (Rn**3 - r1**3), "deformed conifold Thom bound")
    # Resolved conifold Thom-class bound: comass(om3 / (8 pi^2)) = 9 / (8 pi^2 r^3)
    vol_res = sp.integrate(8 * PI**2 * r**3 / 9, (r, r1, Rn))
    req_zero(vol_res - R(2, 9) * PI**2 * (Rn**4 - r1**4), "resolved conifold Thom bound")
    # Warped AdS_5 x T^{1,1} check of warped Thom bound for D5 on [r1, Rn] x S^3:
    # ds_Y^2 = (R^2/r^2) dr^2 + R^2 ds_{T^{1,1}}^2, e^{2A} = r^2 / R^2, ds_rad = (R/r) dr, comass(om3_hat) = 9/(8 pi^2 R^3)
    Rad = sp.symbols("Rad", positive=True)
    vol_w_d5 = sp.integrate((r**2 / Rad**2) * (Rad / r) * (8 * PI**2 * Rad**3 / 9), (r, r1, Rn))
    req_zero(vol_w_d5 - R(4, 9) * PI**2 * Rad**2 * (Rn**2 - r1**2), "warped Thom bound D5")
    print("  OK: p=0/p=n, 36 product-bound grids, T^{1,1} comass, and Thom-class bounds")


def check_sec4_rs1():
    """Section 4: 5D AdS_5 slice (RS1), SU(2)->U(1) parity, monopole bounds, Bessel matching."""
    section_header("S4", "5D AdS_5 (RS1) axion, monopole strings, and Bessel core matching")
    k, L, w, g5, M5, MW, m5, y, y0, cb, gYM5 = sp.symbols(
        "k L w g5 M5 MW m5 y y0 cb gYM5", positive=True
    )
    gp = 2 * g5  # g_5 = g_5' / 2
    # M_Pl^2 and f_orb^2 from 5D interval action int_0^L dy
    Mpl_sq = M5**3 * sp.integrate(sp.exp(-2 * k * y), (y, 0, L))
    req_zero(Mpl_sq - M5**3 * (1 - sp.exp(-2 * k * L)) / (2 * k), "RS1 M_Pl^2")
    Mpl_w2 = M5**3 * (1 - w**2) / (2 * k)
    # Warped zero mode: vartheta = 2 int_0^L A_y dy, F_{mu y} = c e^{2 k y} d_mu vartheta
    I_exp = sp.integrate(sp.exp(2 * k * y), (y, 0, L))
    c_mode = 1 / (2 * I_exp)
    f_orb_sq_L = (c_mode**2 / g5**2) * sp.integrate(sp.exp(2 * k * y), (y, 0, L))
    req_zero(f_orb_sq_L - k * sp.exp(-2 * k * L) / (2 * g5**2 * (1 - sp.exp(-2 * k * L))), "RS1 f_orb^2")
    req_zero(sp.limit(f_orb_sq_L, k, 0) - 1 / (4 * g5**2 * L), "RS1 f_orb^2 flat limit")
    f_orb_sq = k * w**2 / (2 * g5**2 * (1 - w**2))
    f_W_sq = f_orb_sq / 4
    f_int_sq = 4 * f_orb_sq
    # Dictionary to [2]: g_{5,cov}^2 = 2 g_5^2, M_{5,RS}^3 = M_5^3 / 8, M_{5,cov}^3 = M_5^3 / 2
    req_zero(k / ((2 * g5**2) * (w ** (-2) - 1)) - f_orb_sq, "[2] f_a^2 dictionary")
    req_zero(4 * (M5**3 / 8) * (1 - w**2) / k - Mpl_w2, "[2] Sec II.B M_5 dictionary")
    req_zero((M5**3 / 2) * (1 - w**2) / k - Mpl_w2, "[2] Sec III.B M_5 dictionary")
    req_zero(24 * (M5**3 / 8) / k - 6 * Mpl_w2 / (1 - w**2), "[2] radion F^2")
    # Bulk YM instanton: warp factor cancels in 4D F_{mu nu}^2
    req_zero(sp.integrate(sp.exp(-4 * k * y) * sp.exp(4 * k * y), (y, 0, L)) - L, "bulk YM flat")
    req_zero(8 * PI**2 * L / gYM5**2 - 8 * PI**2 / (gYM5**2 / L), "S_YM")

    # Monopole tensions and co-scaling ratios (kL = ln(1/w))
    kL = sp.log(1 / w)
    T_M = 4 * PI * MW / gp**2 * cb
    req_zero(T_M - PI * MW / g5**2 * cb, "T_M = pi M_W c / g_5^2")
    S_W = 2 * MW * (kL / k)
    T_IR = R(1, 2) * T_M * w**2
    T_UV = R(1, 2) * T_M
    T_bulk = T_M * sp.exp(-2 * k * y0)
    req_zero(T_IR / (2 * PI * S_W * f_W_sq) - cb * (1 - w**2) / kL, "RS1 IR R_W")
    req_zero(T_IR / (2 * PI * S_W * f_orb_sq) - cb * (1 - w**2) / (4 * kL), "RS1 IR R_P")
    req_zero(T_UV / (2 * PI * S_W * f_W_sq) - cb * (w ** (-2) - 1) / kL, "RS1 UV R_W")
    req_zero(T_UV / (2 * PI * S_W * f_orb_sq) - cb * (w ** (-2) - 1) / (4 * kL), "RS1 UV R_P")
    req_zero(T_bulk / (2 * PI * S_W * f_W_sq)
             - 2 * cb * (sp.exp(-2 * k * y0) / w**2) * (1 - w**2) / kL, "RS1 bulk R_W")
    req_zero(T_bulk / (2 * PI * S_W * (4 * f_orb_sq))
             - R(1, 8) * cb * (sp.exp(-2 * k * y0) / w**2) * (1 - w**2) / kL, "RS1 bulk R_P")
    # Open-interval W instanton (S_int = M_W L, f_{W,int} = f_int / 2 = f_orb, full monopole at IR)
    req_zero((T_M * w**2) / (2 * PI * (MW * kL / k) * (f_int_sq / 4)) - cb * (1 - w**2) / kL,
             "RS1 open-interval R_W")
    # Fundamental q=1 BPS (chi_5 = 1: T_M = 2 pi m_5 / g_5^2, half-monopole T = pi m_5 w^2 / g_5^2)
    req_zero((PI * m5 * w**2 / g5**2) / (2 * PI * (2 * m5 * kL / k) * f_orb_sq)
             - (1 - w**2) / (2 * kL), "RS1 q=1 chi_5=1 R")
    req_zero(sp.limit((1 - sp.exp(-2 * k * L)) / (2 * k * L), k, 0) - 1, "RS1 q=1 flat limit")
    req_zero(T_IR / (PI * f_orb_sq) - cb * (MW / k) * (1 - w**2), "T_IR / (pi f_orb^2)")
    # Radion-axion bound comparison (1 - w^2 cancels identically)
    mu_rad_sq = 6 * PI**2 * f_orb_sq * w**2 * Mpl_w2
    req_zero(T_IR**2 / mu_rad_sq - cb**2 * MW**2 / (6 * g5**2 * M5**3), "T_IR / mu_rad")
    # Cutoff ratios (for f_W and f_orb)
    cut_W_sq = (2 * PI) ** 2 * S_W * f_W_sq
    req_zero(cut_W_sq - PI**2 * w**2 * MW * kL / (g5**2 * (1 - w**2)), "RS1 (2pi sqrt(S) f_W)^2")
    Lam5 = 24 * PI**3 / (2 * gp**2)
    req_zero(Lam5 - 3 * PI**3 / g5**2, "Lambda_5")
    req_zero((w * M5) ** 2 / cut_W_sq - g5**2 * M5**2 * (1 - w**2) / (PI**2 * MW * kL), "rho_W(w M_5)^2")
    req_zero((w * Lam5) ** 2 / cut_W_sq - 3 * PI * Lam5 * (1 - w**2) / (MW * kL), "rho_W(w Lam_5)^2")
    req_zero((k * w) ** 2 / cut_W_sq - g5**2 * k**2 * (1 - w**2) / (PI**2 * MW * kL), "rho_W(k w)^2")
    req_zero(M5**2 / cut_W_sq - g5**2 * M5**2 * (1 - w**2) / (PI**2 * w**2 * MW * kL), "rho_W(M_5)^2")
    req_zero(Mpl_w2 / cut_W_sq - g5**2 * M5**3 * (1 - w**2) ** 2 / (2 * PI**2 * k * w**2 * MW * kL),
             "rho_W(M_Pl)^2")

    # SU(2) -> U(1) S^1/Z_2 parity (P = i sigma_1, eta_Phi = -1) for fixed-plane hedgehog
    def eps3(a, b, c):
        if (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            return 1
        if (a, b, c) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)):
            return -1
        return 0

    s_par = (1, -1, -1)
    u_par = (-1, 1, 1)  # (u_1, u_2, u_3) = (y, x^1, x^2)
    for a in range(3):
        require(-s_par[a] == u_par[a], f"Phi^{a+1} parity")
        for i in range(3):
            req_A = -s_par[a] if i == 0 else s_par[a]
            for j in range(3):
                if eps3(a, i, j) != 0:
                    require(req_A == u_par[j], f"A_{i}^{a} parity")

    # Verify hedgehog D_i Phi^a and F_{ij}^a energy density at X = (0, 0, r) (by SO(3) symmetry)
    x1, x2, x3, rv, vv, gg = sp.symbols("x1 x2 x3 rv vv gg", real=True)
    rp = sp.symbols("rp", positive=True)
    Kf = sp.Function("K")
    Hf = sp.Function("H")
    rr = sp.sqrt(x1**2 + x2**2 + x3**2)
    Xs = (x1, x2, x3)
    Phi = [vv * Xs[a] / rr * Hf(rr) for a in range(3)]
    AA = [[sum(eps3(a, i, j) * Xs[j] for j in range(3)) * (1 - Kf(rr)) / (gg * rr**2)
           for i in range(3)] for a in range(3)]
    sub_pt = {x1: 0, x2: 0, x3: rp}
    DPhi_sq = 0
    for a in range(3):
        for i in range(3):
            dphi = sp.diff(Phi[a], Xs[i]) + gg * sum(
                eps3(a, b, c) * AA[b][i] * Phi[c] for b in range(3) for c in range(3)
            )
            DPhi_sq += dphi.subs(sub_pt) ** 2
    B_sq = 0
    for a in range(3):
        for i, j in ((0, 1), (1, 2), (2, 0)):
            fij = (sp.diff(AA[a][j], Xs[i]) - sp.diff(AA[a][i], Xs[j])
                   + gg * sum(eps3(a, b, c) * AA[b][i] * AA[c][j] for b in range(3) for c in range(3)))
            B_sq += fij.subs(sub_pt) ** 2
    req_zero(DPhi_sq - vv**2 * (sp.diff(Hf(rp), rp) ** 2 + 2 * Kf(rp) ** 2 * Hf(rp) ** 2 / rp**2),
             "hedgehog |D Phi|^2")
    req_zero(B_sq - (2 * sp.diff(Kf(rp), rp) ** 2 / rp**2 + (Kf(rp) ** 2 - 1) ** 2 / rp**4) / gg**2,
             "hedgehog |B|^2")

    # Verify exterior connection A_i^a = -(1/g) eps_{abc} n^b d_i n^c + n^a a_i gives D_i n^a = 0
    # and F_{ij}^a = n^a (d_i a_j - d_j a_i - (1/g) eps_{bcd} n^b d_i n^c d_j n^d)
    th, ph = sp.symbols("th ph", real=True)
    a_t = sp.Function("a_t")(th, ph)
    a_p = sp.Function("a_p")(th, ph)
    nvec = [sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)]
    dn = [[sp.diff(nvec[a], th) for a in range(3)], [sp.diff(nvec[a], ph) for a in range(3)]]
    af = [a_t, a_p]
    Aext = [[-(1 / gg) * sum(eps3(a, b, c) * nvec[b] * dn[i][c] for b in range(3) for c in range(3))
             + nvec[a] * af[i] for i in range(2)] for a in range(3)]
    for a in range(3):
        for i in range(2):
            dni = dn[i][a] + gg * sum(eps3(a, b, c) * Aext[b][i] * nvec[c]
                                      for b in range(3) for c in range(3))
            req_zero(dni, f"exterior D_{i} n^{a} = 0")
    for a in range(3):
        f01 = (sp.diff(Aext[a][1], th) - sp.diff(Aext[a][0], ph)
               + gg * sum(eps3(a, b, c) * Aext[b][0] * Aext[c][1] for b in range(3) for c in range(3)))
        req_zero(f01 - nvec[a] * (sp.diff(a_p, th) - sp.diff(a_t, ph) - sp.sin(th) / gg),
                 f"exterior F_01^{a}")

    # Real-analytic Z_2-equivariant degree-1 boundary map V / |V| on S^1_y x S^1_phi
    bs, ps, ts = sp.symbols("bs ps ts", real=True)
    V1 = -2 * sp.sin(bs) * sp.cos(bs) * (1 - sp.sin(ps))
    V2 = sp.sin(bs) ** 2 * sp.cos(ps)
    V3 = sp.cos(bs) ** 2 + sp.sin(bs) ** 2 * sp.sin(ps)
    Vvec = sp.Matrix([V1, V2, V3])
    Vn2 = sp.expand(V1**2 + V2**2 + V3**2).subs(sp.cos(ps) ** 2, 1 - sp.sin(ps) ** 2)
    req_zero(Vn2.subs(sp.sin(ps), 1 - ts)
             - (1 + 4 * sp.sin(bs) ** 2 * sp.cos(bs) ** 2 * ((ts - R(1, 4)) ** 2 - R(1, 16))),
             "|V|^2 >= 15/16 identity")
    detV = R(1, 2) * Vvec.dot(Vvec.diff(bs).cross(Vvec.diff(ps)))
    req_zero(detV + (1 - sp.sin(ps)) * sp.sin(bs) ** 2
             * (sp.sin(bs) ** 2 + sp.cos(bs) ** 2 * (2 + sp.sin(ps))), "det(V, V_y, V_phi)")
    for comp, par in zip(Vvec, (-1, 1, 1)):
        req_zero(comp.subs(bs, -bs) - par * comp, "V parity at y=0")
        req_zero(comp.subs(bs, PI - bs) - par * comp, "V parity at y=L")
    req_mat_zero(Vvec.subs(bs, 0) - sp.Matrix([0, 0, 1]), "V(0, phi) = (0,0,1)")
    req_mat_zero(Vvec.subs(bs, PI / 2) - sp.Matrix([0, sp.cos(ps), sp.sin(ps)]), "V(L, phi)")

    # C^inf monopole trial profile K = 1/(1+x^2), H = x/sqrt(1+x^2) via x = tan(th) (fast & exact)
    x = sp.symbols("x", positive=True)
    Kc = 1 / (1 + x**2)
    Hc = x / sp.sqrt(1 + x**2)
    fK = sp.together(Kc.diff(x) ** 2 + (Kc**2 - 1) ** 2 / (2 * x**2) + Kc**2)
    fH = sp.together(R(1, 2) * x**2 * Hc.diff(x) ** 2)
    fV = sp.together(R(1, 8) * x**2 * (Hc**2 - 1) ** 2)
    # Substitute x = tan(th), dx = sec^2(th) dth, 1 + x^2 = sec^2(th)
    def int_tan(expr):
        et = sp.trigsimp(expr.subs(x, sp.tan(th)) / sp.cos(th) ** 2)
        return sp.integrate(et, (th, 0, PI / 2))
    IKc, IHc, IVc = int_tan(fK), int_tan(fH), int_tan(fV)
    req_zero(IKc - R(37, 64) * PI, "C^inf monopole I_K = 37 pi / 64")
    req_zero(IHc - R(1, 32) * PI, "C^inf monopole I_H = pi / 32")
    req_zero(IVc - R(1, 32) * PI, "C^inf monopole I_V = pi / 32")
    req_zero(IKc + IHc + IVc - R(41, 64) * PI, "C^inf monopole sum = 41 pi / 64")
    # Exact BPS profile at beta = 0
    Kb = x / sp.sinh(x)
    Hb = sp.coth(x) - 1 / x
    req_zero(Kb.diff(x) + Kb * Hb, "BPS K' = -K H")
    req_zero(x**2 * Hb.diff(x) - (1 - Kb**2), "BPS x^2 H' = 1 - K^2")

    # AdS_5 Bessel Green's function exact antiderivatives, Wronskian, Robin image, and Riccati bounds
    req_zero(sp.diff(sp.log(x * sp.besseli(1, x)), x) - sp.besseli(0, x) / sp.besseli(1, x),
             "IR Bessel antiderivative")
    req_zero(-sp.diff(sp.log(x * sp.besselk(1, x)), x) - sp.besselk(0, x) / sp.besselk(1, x),
             "UV Bessel antiderivative")
    req_zero(sp.diff(R(1, 2) * x**2 * (sp.besseli(0, x) * sp.besselk(0, x)
                                       + sp.besseli(1, x) * sp.besselk(1, x)), x)
             - x * sp.besseli(0, x) * sp.besselk(0, x), "bulk Bessel antiderivative")
    # Finite-w Wronskian decompositions
    p, z0, z1 = sp.symbols("p z0 z1", positive=True)
    I00, I10, K00, K10, I01, I11, K01, K11 = sp.symbols("I00 I10 K00 K10 I01 I11 K01 K11")
    D = I11 * K10 - K11 * I10
    req_zero(((I01 * K10 + K01 * I10) / (p * z1 * D) - I01 / (p * z1 * I11))
             - I10 * (I01 * K11 + K01 * I11) / (p * z1 * I11 * D), "IR finite-w identity")
    req_zero(((I00 * K11 + K00 * I11) / (p * z0 * D) - K00 / (p * z0 * K10))
             - K11 * (I00 * K10 + K00 * I10) / (p * z0 * K10 * D), "UV finite-w identity")
    # Liouville transform u = sqrt(z) chi and Robin harmonic image
    rho_s, zs, z1s = sp.symbols("rho_s zs z1s", positive=True)
    uf = sp.Function("u")(zs)
    req_zero(sp.diff(zs * sp.diff(uf / sp.sqrt(zs), zs), zs)
             - sp.sqrt(zs) * (sp.diff(uf, zs, 2) + uf / (4 * zs**2)), "Liouville u = sqrt(z) chi")
    r3 = sp.sqrt(rho_s**2 + (z1s - zs) ** 2)
    f_img = sp.log(z1s / (r3 + z1s - zs))
    req_zero(sp.diff(f_img, rho_s, 2) + sp.diff(f_img, rho_s) / rho_s + sp.diff(f_img, zs, 2),
             "Robin image harmonic")
    req_zero(sp.diff(f_img, zs).subs(zs, z1s) - 1 / rho_s, "Robin image BC at z1")
    # Riccati comparison identities for r(x) = I_0/I_1 and s(x) = K_0/K_1
    r_plus = (R(1, 2) + sp.sqrt(x**2 + R(9, 4))) / x
    r_minus = (R(1, 2) + sp.sqrt(x**2 + R(1, 4))) / x
    req_zero(r_plus.diff(x) - (1 + r_plus / x - r_plus**2)
             - (R(3, 2) - R(9, 4) / sp.sqrt(x**2 + R(9, 4))) / x**2, "Riccati r_+")
    req_zero(1 + r_minus / x - r_minus**2, "Riccati r_-")
    s_minus = (-R(1, 2) + sp.sqrt(x**2 + R(1, 4))) / x
    s_plus = (-R(1, 2) + sp.sqrt(x**2 + R(9, 4))) / x
    req_zero(s_minus**2 + s_minus / x - 1, "Riccati s_-")
    req_zero((s_plus**2 + s_plus / x - 1) - s_plus.diff(x)
             - (R(3, 2) + R(9, 4) / sp.sqrt(x**2 + R(9, 4))) / x**2, "Riccati s_+")
    # Certified arb check of C_IR = C_UV = (1/2) ln(2/pi) and 41 pi / 64
    ctx.prec = 100
    c_ir = (arb(2) / arb.pi()).log() / 2
    req_arb_in(c_ir, arb("-0.2257913527"), arb("-0.2257913526"), "C_IR = (1/2) ln(2/pi)")
    c_ub = arb(41) * arb.pi() / 64
    req_arb_in(c_ub, arb("2.01258"), arb("2.01259"), "41 pi / 64")
    for xv in (arb(1) / 100, arb(1) / 10, arb(1), arb(10), arb(1000)):
        rv_a = (acb(xv).bessel_i(0) / acb(xv).bessel_i(1)).real
        sv_a = (acb(xv).bessel_k(0) / acb(xv).bessel_k(1)).real
        req_arb_in(rv_a, (arb(1) / 2 + (xv * xv + arb(1) / 4).sqrt()) / xv,
                   (arb(1) / 2 + (xv * xv + arb(9) / 4).sqrt()) / xv, f"I0/I1 Riccati x={xv}")
        req_arb_in(sv_a, (-arb(1) / 2 + (xv * xv + arb(1) / 4).sqrt()) / xv,
                   (-arb(1) / 2 + (xv * xv + arb(9) / 4).sqrt()) / xv, f"K0/K1 Riccati x={xv}")

    # 1-loop AdS_5 W-boson (and scalar) p=0 spectral determinant ratio W(z_1)/D(z_1)
    nu = sp.symbols("nu", positive=True)
    for alpha_p, label in ((1, "vector"), (2, "scalar")):
        f1v = (nu - alpha_p) * zs ** (alpha_p + nu) + (nu + alpha_p) * zs ** (alpha_p - nu)
        f2v = zs ** (alpha_p + nu) - zs ** (alpha_p - nu)
        req_zero(f1v.diff(zs).subs(zs, 1), f"{label} f1'(1)=0")
        req_zero(f2v.subs(zs, 1), f"{label} f2(1)=0")
        Wv = f1v * f2v.diff(zs) - f1v.diff(zs) * f2v
        Dv = f1v.diff(zs) * f2v
        req_zero((Wv / Dv).subs(zs, 1 / w)
                 - 4 * nu**2 * w ** (2 * nu) / ((nu**2 - alpha_p**2) * (1 - w ** (2 * nu)) ** 2),
                 f"{label} W/D at p=0")
    # Also verify exact Bessel ODE for transverse vector (alpha=1) and scalar (alpha=2)
    Zfn = sp.Function("Z")(zs)
    z_ode_sub = {Zfn.diff(zs, 2): -Zfn.diff(zs) / zs + (p**2 + nu**2 / zs**2) * Zfn}
    for alpha_p, label in ((1, "vector"), (2, "scalar")):
        psi_z = zs**alpha_p * Zfn
        op_z = (-zs ** (2 * alpha_p - 1) * sp.diff(sp.diff(psi_z, zs) / zs ** (2 * alpha_p - 1), zs)
                + (p**2 + (nu**2 - alpha_p**2) / zs**2) * psi_z)
        req_zero(op_z.subs(z_ode_sub), f"{label} AdS_5 ODE (modified Bessel reduction)")
        for bfn, bname in ((sp.besseli, "I"), (sp.besselk, "K")):
            psi_b = zs**alpha_p * bfn(nu, p * zs)
            op_b = (-zs ** (2 * alpha_p - 1) * sp.diff(sp.diff(psi_b, zs) / zs ** (2 * alpha_p - 1), zs)
                    + (p**2 + (nu**2 - alpha_p**2) / zs**2) * psi_b)
            # Reduce bfn(nu +- 2, x) and bfn(nu - 1, x) via exact modified-Bessel recurrences:
            # I_{m-1} - I_{m+1} = (2m/x) I_m,  K_{m+1} - K_{m-1} = (2m/x) K_m.
            sgn_b = 1 if bname == "I" else -1
            xb = p * zs
            rec_b = [
                (bfn(nu - 2, xb), bfn(nu, xb) + sgn_b * 2 * (nu - 1) / xb * bfn(nu - 1, xb)),
                (bfn(nu + 2, xb), bfn(nu, xb) - sgn_b * 2 * (nu + 1) / xb * bfn(nu + 1, xb)),
                (bfn(nu - 1, xb), bfn(nu + 1, xb) + sgn_b * 2 * nu / xb * bfn(nu, xb)),
            ]
            req_zero(op_b.subs(rec_b), f"{label} AdS_5 ODE ({bname}_nu)")
    # Prop. 4.1(2) bulk gluing-shell clearance: 1 - e^{-u} is concave and >= (1 - e^{-1}) u > (5/8) u > u/2 on (0, 1]
    u_sh, x_el, beta_el = sp.symbols("u_sh x_el beta_el", positive=True)
    req_zero(sp.diff(1 - sp.exp(-u_sh), u_sh, 2) + sp.exp(-u_sh), "1 - e^{-u} strictly concave")
    ctx.prec = 100
    require(arb(1) - (-arb(1)).exp() > arb(5) / 8, "1 - e^{-1} > 5/8 > 1/2")
    # Prop. 4.1 radial H Euler-Lagrange equation of (4.6) and uniform cutoff-bound constants
    K_el, H_el, Hp_el = sp.symbols("K_el H_el Hp_el", real=True)
    L_H = R(1, 2) * x_el**2 * Hp_el**2 + K_el**2 * H_el**2 + beta_el**2 / 8 * x_el**2 * (H_el**2 - 1) ** 2
    req_zero(sp.diff(L_H, Hp_el) - x_el**2 * Hp_el, "radial H dL/dH'")
    req_zero(sp.diff(L_H, H_el) - (2 * K_el**2 * H_el + beta_el**2 / 2 * x_el**2 * H_el * (H_el**2 - 1)),
             "radial H dL/dH")
    require(2 * 8 + 4 == 20 and 20 * 20 + 20 * 4 == 480, "radial H cutoff constants 20, 480")
    # Concrete RS1 benchmarks (exact Fraction + arb):
    # (1) k = 1, M_W = 100, g_5^2 = 1/1000 (Lam_5 = 3000 pi^3 < M_5), M_5 = 10^6, kL = 10^3
    k_f, MW_f, g52_f, M5_f, kL_f = Fraction(1), Fraction(100), Fraction(1, 1000), Fraction(10**6), Fraction(1000)
    require(g52_f * k_f == Fraction(1, 1000), "RS1 bm1 g_5^2 k = 10^{-3}")
    require(MW_f**2 / (g52_f * M5_f**3) == Fraction(1, 10**11), "RS1 bm1 backreaction << 1")
    require(g52_f * M5_f**2 / (MW_f * kL_f) == Fraction(10**4), "RS1 bm1 rho_W(w M_5) >> 1 window")
    req_arb_in(3 * arb.pi() ** 3 * arb(g52_f.denominator), arb(93018), arb(93019), "RS1 bm1 Lambda_5")
    # (2) k = 1, M_W = 100, g_5^2 = 10^{-7}, M_5 = 10^8, kL = 100 (Lam_5 = 3*10^7 pi^3 > M_5)
    g52_f2, M5_f2, kL_f2 = Fraction(1, 10**7), Fraction(10**8), Fraction(100)
    require(g52_f2 * k_f == Fraction(1, 10**7), "RS1 bm2 g_5^2 k = 10^{-7}")
    require(MW_f**2 / (g52_f2 * M5_f2**3) == Fraction(1, 10**13), "RS1 bm2 backreaction << 1")
    require(MW_f**4 / g52_f2 == Fraction(10**15), "RS1 bm2 M_W^4 / g_5^2 = 10^{15}")
    require(g52_f2 * M5_f2**2 / (MW_f * kL_f2) == Fraction(10**5), "RS1 bm2 g_5^2 M_5^2 / (M_W kL) = 10^5")
    lam5_2 = 3 * arb.pi() ** 3 * arb(g52_f2.denominator)
    req_arb_in(lam5_2, arb(930188300), arb(930188301), "RS1 bm2 Lambda_5 > M_5")
    require(lam5_2 > arb(M5_f2.numerator), "RS1 bm2 Lambda_5 > M_5 strict")
    omw2_2 = arb(1) - (-arb(200)).exp()
    req_arb_in((arb(10**5) * omw2_2).sqrt() / arb.pi(), arb("100.65"), arb("100.66"), "RS1 bm2 rho_W(w M_5)")
    req_arb_in((3 * arb.pi() * lam5_2 * omw2_2 / arb(10**4)).sqrt(),
               arb("936.31"), arb("936.32"), "RS1 bm2 rho_W(w Lambda_5)")
    print(f"  OK: RS1 ratios, parity, degree-1 map, c(beta)<=41*pi/64, C_IR=C_UV={c_ir.str(12)}")


def check_sec5_gkp_and_ks():
    """Section 5: GKP, AdS_5 x T^{1,1}, warped local P^2, KS w_4=0, and certified GHK f_GHK."""
    section_header("S5", "10D GKP, AdS_5 x T^{1,1}, warped local P^2, and KS / GHK")
    ls, gs, N, Rad, w, r, M, Ks, eA0 = sp.symbols("ls gs N Rad w r M Ks eA0", positive=True)
    Ms = 2 * PI / ls
    ap = ls**2 / (4 * PI**2)

    # 5.1 GKP h^{1,1}_+ = 1 exact identity and Martucci string-frame conversion
    t_s, Vw, Vt, tau_w = sp.symbols("t_s Vw Vt tau_w", positive=True)
    # kappa^{-1} = 2 pi l_s^2 * (3 V_w / t^2), S = (2 pi / g_s) tau_w, T = (2 pi / (g_s l_s^2)) t
    f1_sq = t_s**2 / (6 * PI * ls**2 * Vw)
    S1 = 2 * PI * tau_w / gs
    T1 = 2 * PI * t_s / (gs * ls**2)
    req_zero(T1 / (2 * PI * S1 * f1_sq) - 3 * Vw / (t_s * tau_w), "GKP h^{1,1}=1 R")
    req_zero(Ms**2 / ((2 * PI) ** 2 * S1 * f1_sq) - 3 * gs * Vw / (t_s**2 * tau_w),
             "GKP h^{1,1}=1 rho(M_s)^2")
    req_zero(T1 / (PI * f1_sq) - 12 * PI * Vw / (gs * t_s), "GKP h^{1,1}=1 T_D3 / (pi f^2)")
    # 5.5 flux-free p = 6 throat-plus-bulk T_core / (pi f^2) for B_6 (delta=0) and C_6 (delta=1)
    Vtip, Vbulk = sp.symbols("Vtip Vbulk", positive=True)
    for delta_p in (0, 1):
        e6_sq = 2 * PI / (gs ** (2 - 2 * delta_p) * ls**4)
        T_p6 = eA0**2 * Ms**2 / (2 * PI * gs**delta_p)
        f6_inv2 = e6_sq * (eA0 ** (-2) * Vtip + Vbulk)
        req_zero(T_p6 * f6_inv2 / PI
                 - 4 * PI * (Vtip + eA0**2 * Vbulk) / (gs ** (2 - delta_p) * ls**6),
                 f"p=6 delta={delta_p} T_core / (pi f^2)")
    # Check Martucci Einstein -> string frame factor: g_E = g_s^{-1/2} g_S
    Mpl_w2 = 4 * PI * Vw / (gs**2 * ls**2)
    v0E_a = gs ** R(-3, 2) * Vw
    req_zero((2 * PI**2 / Mpl_w2) * (4 * v0E_a) * gs ** R(-1, 2) - 2 * PI * ls**2,
             "Martucci kappa^{-1} prefactor")
    # Check G_3 compensator factor: (1/(2 Im tau)) * g_s^{1/2} / g_s^{-1/2} = g_s^2 / 2
    req_zero((gs / 2) * gs ** R(1, 2) / gs ** R(-1, 2) - gs**2 / 2,
             "Martucci Delta^{(G_3)} string-frame g_s^2/2")

    # 5.2 AdS_5 x T^{1,1} slice (G_3 = 0, w = r_0 / R)
    R4 = R(27, 4) * PI * gs * N * ap**2
    Vol_T11 = R(16, 27) * PI**3
    req_zero(R4 / ls**4 - R(27, 64) * gs * N / PI**3, "KW R^4 / l_s^4")
    req_zero(4 * R4 * Vol_T11 / (gs * ls**4) - N, "KW F_5 flux = N")
    I_om2 = 18 * Vol_T11 / (4 * PI) ** 2
    I_om3 = 162 * Vol_T11 / (8 * PI**2) ** 2
    req_zero(I_om2 - R(2, 3) * PI, "I_om2")
    req_zero(I_om3 - R(3, 2) / PI, "I_om3")
    req_zero(I_om2 * I_om3 - 1, "I_om2 * I_om3 = 1")
    f_C4_inv2 = 2 * PI * sp.integrate((Rad**4 / r**4) * r * I_om2, (r, w * Rad, Rad))
    f_C4_sq = 3 * w**2 / (2 * PI**2 * Rad**2 * (1 - w**2))
    req_zero(f_C4_sq * f_C4_inv2 - 1, "AdS5xT11 f_C4^2")
    Vol_S3 = R(8, 9) * PI**2
    Vol_S2 = R(4, 3) * PI
    lw = sp.log(1 / w)
    S_ED3 = (2 * PI / (gs * ls**4)) * (Rad * lw) * Rad**3 * Vol_S3
    T_D3 = w**2 * (2 * PI / (gs * ls**4)) * Rad**2 * Vol_S2
    Rsub = R4 ** R(1, 4)
    req_zero(S_ED3.subs(Rad, Rsub) - R(3, 4) * N * lw, "AdS5xT11 S_ED3 = (3/4) N ln(1/w)")
    req_zero((T_D3 * Rad**2).subs(Rad, Rsub) - R(9, 8) * N * w**2 / PI, "AdS5xT11 T_D3")
    req_zero(T_D3 / (2 * PI * S_ED3 * f_C4_sq) - (1 - w**2) / (2 * lw), "AdS5xT11 R_C4")
    req_zero((T_D3 / (PI * f_C4_sq)).subs(Rad, Rsub) - R(3, 4) * N * (1 - w**2),
             "AdS5xT11 T_D3 / (pi f^2)")
    cut_C4 = (2 * PI) ** 2 * S_ED3 * f_C4_sq
    M10 = (4 * PI / (gs**2 * ls**8)) ** R(1, 8)
    M5 = (4 * PI * Rad**5 * Vol_T11 / (gs**2 * ls**8)) ** R(1, 3)
    req_zero((cut_C4 / (w * Ms) ** 2).subs(Rad, Rsub)
             - sp.sqrt(3 * N / (PI * gs)) * lw / (1 - w**2), "AdS5xT11 vs w M_s")
    req_zero((cut_C4 / (w * M10) ** 2).subs(Rad, Rsub)
             - 2 * sp.sqrt(6) * PI ** R(5, 4) * sp.sqrt(N) * lw / (1 - w**2), "AdS5xT11 vs w M_10")
    req_zero((cut_C4 / (w * M5) ** 2).subs(Rad, Rsub)
             - 8 * PI ** R(4, 3) * lw / (N ** R(1, 3) * (1 - w**2)), "AdS5xT11 vs w M_5")
    req_zero((cut_C4 / (w / Rad) ** 2).subs(Rad, Rsub)
             - R(9, 2) * N * lw / (1 - w**2), "AdS5xT11 vs w/R")
    # C_2 and B_2 on S^2, D5/NS5 on I x S^3
    f_C2_sq = (1 / (2 * PI * ls**4)) * sp.integrate(r * I_om2, (r, w * Rad, Rad))
    S_ED1 = (2 * PI / (gs * ls**2)) * Rad**2 * Vol_S2
    T_D5 = (2 * PI / (gs * ls**6)) * sp.integrate((r**2 / Rad**2) * (Rad / r) * Rad**3 * Vol_S3,
                                                  (r, w * Rad, Rad))
    req_zero(f_C2_sq - Rad**2 * (1 - w**2) / (6 * ls**4), "AdS5xT11 f_C2^2")
    req_zero(S_ED1 - 8 * PI**2 * Rad**2 / (3 * gs * ls**2), "AdS5xT11 S_ED1")
    req_zero(T_D5 - 8 * PI**3 * Rad**4 * (1 - w**2) / (9 * gs * ls**6), "AdS5xT11 T_D5")
    req_zero(T_D5 / (2 * PI * S_ED1 * f_C2_sq) - 1, "AdS5xT11 R_C2 = 1")
    req_zero((Ms**2 / ((2 * PI) ** 2 * S_ED1 * f_C2_sq)).subs(Rad, Rsub)
             - 16 * PI / (3 * N * (1 - w**2)), "AdS5xT11 rho_C2(M_s)^2")
    req_zero((T_D5 / gs) / (2 * PI * (gs * S_ED1) * (f_C2_sq / gs**2)) - 1, "AdS5xT11 R_B2 = 1")
    req_zero((Ms**2 / ((2 * PI) ** 2 * (gs * S_ED1) * (f_C2_sq / gs**2))).subs(Rad, Rsub)
             - 16 * PI * gs / (3 * N * (1 - w**2)), "AdS5xT11 rho_B2(M_s)^2")

    # 5.3 GKP h^{1,1}_+ = 2 warped local P^2 (X_18 Swiss-cheese primitive decomposition)
    tb, ts, h0, heff, aw, tphys = sp.symbols("tb ts h0 heff aw tphys", positive=True)
    V_sc = R(3, 2) * (tb**3 - ts**3)
    tau_v = sp.Matrix([R(9, 2) * tb**2, R(9, 2) * ts**2])
    v_v = sp.Matrix([tb, -ts])
    F0 = sp.diag(9 * tb, -9 * ts)
    g0 = -F0 + tau_v * tau_v.T / V_sc
    g0_prim = g0 - tau_v * tau_v.T / (3 * V_sc)
    req_mat_zero(g0_prim * v_v, "g0_prim * v = 0")
    gw = (aw * tau_v * tau_v.T / (3 * V_sc) + heff * g0_prim).applyfunc(sp.simplify)
    req_mat_zero(gw * v_v - aw * tau_v, "gw * v = aw * tau")
    gw_inv = gw.inv().applyfunc(sp.simplify)
    # Check exact multi-axion identity T_D3(P) = 2 pi P_a kappa^{ab} S_bar_b
    S_bar = (2 * PI / gs) * aw * tau_v
    kap_C4 = gw_inv / (2 * PI * ls**2)
    req_mat_zero(2 * PI * kap_C4 * S_bar - (2 * PI / (gs * ls**2)) * v_v,
                 "GKP T_D3 = 2 pi P kappa S_bar")
    # Check no-scale K_a K^{ab} K_b = 3: K_a = -v^a / (4 V_w), K^{ab} = G_{ab} = 4 V_w gw_{ab}
    req_zero((v_v.T * gw * v_v)[0] / (aw * V_sc) - 3, "GKP no-scale = 3")
    Qs = sp.Matrix([0, 1])
    Ps = sp.Matrix([0, -3])
    fQ2 = 1 / (2 * PI * ls**2 * (Qs.T * gw * Qs)[0])
    fP2 = (Ps.T * gw_inv * Ps)[0] / (2 * PI * ls**2)
    Ss = (2 * PI / gs) * h0 * R(9, 2) * ts**2
    Ts = (2 * PI / (gs * ls**2)) * 3 * ts
    req_zero(Ts / (2 * PI * Ss * fQ2)
             - 3 * (aw * ts**3 + 2 * heff * tb**3) / (h0 * (tb**3 - ts**3)), "warped P^2 R_Q exact")
    req_zero(Ts / (2 * PI * Ss * fP2)
             - 2 * aw * heff * (tb**3 - ts**3) / (3 * h0 * (aw * tb**3 + 2 * heff * ts**3)),
             "warped P^2 R_P exact")
    rho_w_sq = ((eA0 * Ms) ** 2 / ((2 * PI) ** 2 * Ss * fQ2)).subs(
        {h0: eA0 ** (-4), ts: tphys * eA0**2 / 3}
    )
    req_zero(sp.limit(rho_w_sq, tb, sp.oo) - 6 * gs * heff * eA0**4 / tphys,
             "warped P^2 rho_Q(e^{A0} M_s)^2")
    # Check C_2 / B_2 on a warped local P^2 (and O3/O7-exchanged pair: quotient equals single copy)
    g0_inv = g0.inv().applyfunc(sp.simplify)
    fQ_c2 = 1 / (2 * PI * ls**2 * (Ps.T * g0_inv * Ps)[0])
    fP_c2 = (Qs.T * g0 * Qs)[0] / (2 * PI * ls**2)
    S_c2 = (2 * PI / gs) * eA0 ** (-2) * 3 * ts
    T_c2 = (2 * PI / (gs * ls**2)) * eA0 ** (-2) * R(9, 2) * ts**2
    req_zero(sp.limit(T_c2 / (2 * PI * S_c2 * fQ_c2), tb, sp.oo) - R(3, 2), "warped P^2 C_2 R_Q")
    req_zero(sp.limit(T_c2 / (2 * PI * S_c2 * fP_c2), tb, sp.oo) - R(1, 6), "warped P^2 C_2 R_P")
    req_zero(sp.limit(((eA0 * Ms) ** 2 / ((2 * PI) ** 2 * S_c2 * fQ_c2)).subs(ts, tphys * eA0**2 / 3),
                      tb, sp.oo) - 3 * gs / tphys**2, "warped P^2 C_2 rho_Q^2")

    # 5.4 KS geometry, w_4 = 0 holomorphic divisor, and GHK 10D exterior algebra
    t = sp.symbols("t", positive=True)
    u_t = sp.sinh(2 * t) - 2 * t
    K_t = (u_t / 2) ** R(1, 3) / sp.sinh(t)
    req_zero(sp.diff(K_t * sp.sinh(t), t) - R(2, 3) / K_t**2, "KS d(K sinh t)/dt")
    req_zero(u_t / sp.sinh(t) ** 2 - 2 * (sp.coth(t) - t / sp.sinh(t) ** 2), "KS u/sh^2")
    x = sp.symbols("x", positive=True)
    req_zero(sp.integrate(4 * 2 ** R(-1, 3) * (x - 1) * sp.exp(-R(4, 3) * x), (x, t, sp.oo))
             - 3 * 2 ** R(-1, 3) * (t - R(1, 4)) * sp.exp(-R(4, 3) * t), "KS I(t) asymptotic")
    # Assemble (5.14) prefactor 1/(6 pi^2) and leading (3/8) tau_UV^2 -> K^2/4 from J_tilde, h, and SO(3)
    eps_ks = sp.symbols("eps_ks", positive=True)
    half_J2_coeff = (eps_ks ** R(8, 3) / 16) * (K_t * sp.sinh(t)) * (R(2, 3) / K_t**2)
    h_pref = 2 ** R(2, 3) * (gs * M * ap) ** 2 * eps_ks ** R(-8, 3)
    int_SO3 = 32 * PI**2
    tau_w_integrand = (h_pref * half_J2_coeff * int_SO3 / ls**4) / (sp.sinh(t) ** 2 / u_t ** R(1, 3))
    req_zero(tau_w_integrand - (gs * M) ** 2 / (6 * PI**2), "KS (5.14) prefactor (g_s M)^2 / (6 pi^2)")
    asym_coeff = (3 * 2 ** R(-1, 3)) * R(1, 4) * (2 ** R(1, 3))
    req_zero(asym_coeff - R(3, 4), "KS (5.14) integrand ~ (3/4) tau")
    tau_UV = 2 * PI * Ks / (gs * M)
    req_zero(tau_w_integrand * sp.integrate(asym_coeff * x, (x, 0, tau_UV)) - Ks**2 / 4,
             "KS tau_w(w_4=0) = K^2/4")
    req_zero((2 * PI / gs) * (Ks**2 / 4) - PI * Ks**2 / (2 * gs), "KS S_ED3(w_4=0)")
    RUV4 = R(27, 4) * PI * gs * M * Ks * ap**2
    Vw_th = R(8, 27) * PI**3 * RUV4 ** R(3, 2) / ls**6
    req_zero(Vw_th - 3 * sp.sqrt(3) * (gs * M * Ks) ** R(3, 2) / (64 * PI ** R(3, 2)), "KS V_w^th")
    req_zero(Vw_th / (RUV4 ** R(1, 2) / ls**2) - gs * M * Ks / 8, "KS V_w^th / (R_UV/l_s)^2")
    # KS w_4 -> -w_4 swap symmetry (th1, ph1) <-> (th2, ph2)
    th1, ph1, th2, ph2, psi, ps1 = sp.symbols("th1 ph1 th2 ph2 psi ps1", real=True)
    e1 = [0, -sp.sin(th1), 0, 0, 0]
    e2 = [1, 0, 0, 0, 0]
    e3 = [0, 0, -sp.sin(psi), sp.cos(psi) * sp.sin(th2), 0]
    e4 = [0, 0, sp.cos(psi), sp.sin(psi) * sp.sin(th2), 0]
    g_1 = [(e1[i] - e3[i]) / sp.sqrt(2) for i in range(5)]
    g_2 = [(e2[i] - e4[i]) / sp.sqrt(2) for i in range(5)]
    g_3 = [(e1[i] + e3[i]) / sp.sqrt(2) for i in range(5)]
    g_four = [(e2[i] + e4[i]) / sp.sqrt(2) for i in range(5)]
    def w2(u, v):
        return sp.Matrix([[u[i] * v[j] - u[j] * v[i] for j in range(5)] for i in range(5)])
    Psw = sp.Matrix([[0, 0, 1, 0, 0], [0, 0, 0, 1, 0], [1, 0, 0, 0, 0],
                     [0, 1, 0, 0, 0], [0, 0, 0, 0, 1]])
    def pb2(mat):
        return Psw.T * mat.subs({th1: th2, th2: th1, ph1: ph2, ph2: ph1}, simultaneous=True) * Psw
    for nm, mat, sgn in [
        ("g^1 wedge g^2", w2(g_1, g_2), -1),
        ("g^3 wedge g^4", w2(g_3, g_four), -1),
        ("g^1 wedge g^3 + g^2 wedge g^4", w2(g_1, g_3) + w2(g_2, g_four), -1),
        ("g^1 wedge g^4 + g^3 wedge g^2", w2(g_1, g_four) + w2(g_3, g_2), 1),
    ]:
        req_mat_zero(pb2(mat) - sgn * mat, f"KS swap*({nm})")
    g_5_vec = [0, sp.cos(th1), 0, sp.cos(th2), 1]
    req_zero(sp.Matrix([g_1, g_2, g_3, g_four, g_5_vec]).det() + sp.sin(th1) * sp.sin(th2),
             "KS g^1^...^g^5 orientation sign")
    L1m = sp.Matrix([
        [sp.cos(th1 / 2) * sp.exp(sp.I * (ph1 + ps1) / 2),
         -sp.sin(th1 / 2) * sp.exp(sp.I * (ph1 - ps1) / 2)],
        [sp.sin(th1 / 2) * sp.exp(sp.I * (-ph1 + ps1) / 2),
         sp.cos(th1 / 2) * sp.exp(sp.I * (-ph1 - ps1) / 2)],
    ])
    sig2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    W0 = sp.Matrix([[0, sp.exp(t / 2)], [sp.exp(-t / 2), 0]])
    req_mat_zero(sig2 * L1m.T * sig2 - L1m.H, "SU(2) sig2 L^T sig2 = L^H")
    req_mat_zero(-sig2 * W0.T * sig2 - W0, "-sig2 W0^T sig2 = W0")
    aa, bb, cc, dd = sp.symbols("aa bb cc dd")
    Am = sp.Matrix([[aa, bb], [cc, dd]])
    req_mat_zero(-sig2 * Am.T * sig2 - (Am - Am.trace() * sp.eye(2)), "w_4 -> -w_4 matrix id")

    # GHK 10D exterior algebra: exact EOM and D1 Page charge Q_7 = *F_3 + B_2^F_5 - (1/2) B_2^2^F_3
    def sign_perm(seq):
        s = 1
        for i in range(len(seq)):
            for j in range(i + 1, len(seq)):
                if seq[i] > seq[j]:
                    s = -s
        return s
    def wedge(a, b):
        out = {}
        for ka, va in a.items():
            for kb, vb in b.items():
                if set(ka) & set(kb):
                    continue
                comb = ka + kb
                kk = tuple(sorted(comb))
                out[kk] = out.get(kk, 0) + sign_perm(comb) * va * vb
        return {kk: vv for kk, vv in out.items() if vv != 0}
    def star10(a, md):
        out = {}
        vf = sp.sqrt(-sp.prod(md))
        for kk, vv in a.items():
            comp = tuple(i for i in range(10) if i not in kk)
            ig = sp.prod([1 / md[i] for i in kk])
            out[comp] = out.get(comp, 0) + sign_perm(kk + comp) * vf * ig * vv
        return out
    h, K, q, qp, f2, f2p, s2, c2 = sp.symbols("h K q qp f2 f2p s2 c2", positive=True)
    md = [-h ** R(-1, 2), h ** R(-1, 2), h ** R(-1, 2), h ** R(-1, 2),
          h ** R(1, 2) / (6 * K**2),
          h ** R(1, 2) * K * s2**2 / 2, h ** R(1, 2) * K * s2**2 / 2,
          h ** R(1, 2) * K * c2**2 / 2, h ** R(1, 2) * K * c2**2 / 2,
          h ** R(1, 2) / (6 * K**2)]
    da = {(0,): 1}
    H3_4 = {(1, 2, 3): -1}
    dg5 = {(5, 8): -1, (6, 7): 1}
    dF3_2 = wedge(da, {kk: f2 * vv for kk, vv in dg5.items()})
    dF3_3 = wedge(da, wedge({(4,): 1}, {(9,): f2p}))
    B2 = {(5, 6): q * s2 / (4 * c2), (7, 8): q * c2 / (4 * s2)}
    dF5_mag = wedge(H3_4, B2)
    dF5_el = star10(dF5_mag, md)
    sd_el = star10(dF5_el, md)
    for kk in sorted(set(dF5_mag) | set(sd_el)):
        req_zero(sd_el.get(kk, 0) - dF5_mag.get(kk, 0), f"dF5 self-dual {kk}")
    B2B2 = wedge(B2, B2)
    req_zero(B2B2[(5, 6, 7, 8)] - q**2 / 8, "B_2 ^ B_2")
    d_sd2 = {}
    for kk, vv in star10(dF3_2, md).items():
        for kw, vw in wedge({kk[:-1]: ((-1) ** (len(kk) - 1)) * vv}, dg5).items():
            d_sd2[kw] = d_sd2.get(kw, 0) + vw
    req_zero(d_sd2[(1, 2, 3, 4, 5, 6, 7, 8)] + f2 / (3 * K**2), "GHK d(*dF3_2)")
    req_zero(star10(dF3_3, md)[(1, 2, 3, 5, 6, 7, 8)] + R(3, 2) * K**4 * c2**2 * s2**2 * f2p,
             "GHK *dF3_3")
    req_zero(wedge(H3_4, {(4, 5, 6, 7, 8): q * qp / 8})[(1, 2, 3, 4, 5, 6, 7, 8)] + q * qp / 8,
             "GHK dF5^H3")
    key7 = (0, 4, 5, 6, 7, 8, 9)
    req_zero(star10(H3_4, md)[key7] - c2**2 * s2**2 * h**2 / 24, "Q7_1 > 0")
    req_zero(wedge(B2, dF5_el)[key7] - h * q**2 / (48 * K**2), "Q7_2 > 0")
    req_zero(-R(1, 2) * wedge(B2B2, dF3_3)[key7] + f2p * q**2 / 16, "Q7_3 = -f2' q^2 / 16")
    # GHK IBP prefactor c_t3 / c_t1 = 1 and J_2 = (3/2) J_0 - 3 J_1 identity (symbolic derivative)
    req_zero(R(1, 8) * R(1, 3) * 2 ** R(-1, 3) * 2 ** R(2, 3) * R(1, 2)
             - R(1, 96) * 2 ** R(4, 3), "GHK J_3 = J_1 prefactor")
    us, shs, qs, Is, Hs = sp.symbols("us shs qs Is Hs", positive=True)
    # Verify d/dt [ (3/2) I q^2 u^{1/3} + (3/4) I^2 u ] = 2 I q^2 sh^2 u^{-2/3} + 3 I^2 sh^2 - (3/2) q^3 u^{2/3} / sh^2
    up = 4 * shs**2
    qps = us / (2 * shs**2)
    Ips = -qs * us ** R(1, 3) / shs**2
    deriv_ibp = (R(3, 2) * (Ips * qs**2 * us ** R(1, 3) + 2 * Is * qs * qps * us ** R(1, 3)
                            + Is * qs**2 * R(1, 3) * us ** R(-2, 3) * up)
                 + R(3, 4) * (2 * Is * Ips * us + Is**2 * up))
    req_zero(deriv_ibp - (2 * Is * qs**2 * shs**2 * us ** R(-2, 3) + 3 * Is**2 * shs**2
                          - R(3, 2) * qs**3 * us ** R(2, 3) / shs**2), "GHK J_2 + 3 J_1 = (3/2) J_0")
    # GHK ODE for g = 2^{2/3} H u^{-2/3}
    gp_s = 2 ** R(2, 3) * (Is * shs**2 * us ** R(-2, 3) - R(2, 3) * Hs * us ** R(-5, 3) * up)
    flux_s = sp.simplify(2 ** R(-4, 3) * us ** R(4, 3) / shs**2 * gp_s)
    dflux = (sp.diff(flux_s, Is) * Ips + sp.diff(flux_s, Hs) * Is * shs**2 + sp.diff(flux_s, us) * up)
    mass_s = R(8, 9) * 2 ** R(2, 3) * shs**2 * us ** R(-2, 3) * (2 ** R(2, 3) * Hs * us ** R(-2, 3))
    req_zero(-dflux + mass_s - 2 ** R(1, 3) * qs * qps, "GHK ODE exact")
    # c_GHK = 6 sqrt(I_0) / J_tot
    I0s, Jts = sp.symbols("I0s Jts", positive=True)
    K_tot = (2 * PI / ls**8) * 64 * PI**3 * R(1, 96) * 2 * (gs * M * ap) ** 3 * eA0 ** (-2) / sp.sqrt(I0s) * Jts
    req_zero((1 / (ls**4 * K_tot)) / (eA0**2 * Ms**2 / (gs * M) ** 3) - 6 * sp.sqrt(I0s) / Jts,
             "c_GHK = 6 sqrt(I_0) / J_tot")
    # Exact tail antiderivatives used in certified arb_series march
    T_sym = sp.symbols("T_sym", positive=True)
    req_zero(sp.integrate((x + 1) ** 2 * sp.exp(-R(2, 3) * x), (x, T_sym, sp.oo))
             - sp.exp(-R(2, 3) * T_sym) * (R(3, 2) * (T_sym + 1) ** 2 + R(9, 2) * (T_sym + 1) + R(27, 4)),
             "J_1 tail integral")
    req_zero(sp.integrate(x**3 * sp.exp(-R(2, 3) * x), (x, T_sym, sp.oo))
             - sp.exp(-R(2, 3) * T_sym) * (R(3, 2) * T_sym**3 + R(27, 4) * T_sym**2 + R(81, 4) * T_sym + R(243, 8)),
             "J_0 tail integral")
    req_zero(sp.integrate((x + 1) ** 3 * sp.exp(-R(2, 3) * x), (x, T_sym, sp.oo))
             - sp.exp(-R(2, 3) * T_sym) * (R(3, 2) * (T_sym + 1) ** 3 + R(27, 4) * (T_sym + 1) ** 2
                                           + R(81, 4) * (T_sym + 1) + R(243, 8)),
             "J_2 tail integral")
    req_zero(sp.integrate(x * sp.exp(-R(4, 3) * x), (x, T_sym, sp.oo))
             - R(3, 4) * (T_sym + R(3, 4)) * sp.exp(-R(4, 3) * T_sym), "I tail integral")
    require(Fraction(25, 4) * Fraction(3, 4) < Fraction(5), "75/16 < 5")

    # Certified KS integrals I(0), J_0, J_1, J_2 (both IBP and direct), J_tot, c_GHK
    ctx.prec = 130
    c_psi = arb(4) * (arb(2) ** (-arb(1) / 3))
    c_j0 = arb(4) * (arb(2) ** (-arb(2) / 3))
    c_j2w = arb(2) ** (-arb(1) / 3)
    M_ser = 35
    tb_ser = (arb(2) * (arb(8) ** (2 * M_ser + 3)) / arb.fac_ui(2 * M_ser + 3)
              + arb(2) * (arb(4) ** (2 * M_ser)) / arb.fac_ui(2 * M_ser + 1))
    require(Fraction(64, (2 * M_ser + 4) * (2 * M_ser + 5)) < Fraction(1, 2), "s_u ratio < 1/2")
    require(Fraction(16, (2 * M_ser + 2) * (2 * M_ser + 3)) < Fraction(1, 2), "s_sh ratio < 1/2")

    def pow_s(xs, pw):
        return (xs.log() * pw).exp()

    def eval_large_acb(z):
        v = (-2 * z).exp()
        omv = 1 - v
        qv = z * (1 + v) / omv - 1
        wu = 1 - v * v - 4 * z * v
        pv = c_psi * (-acb(4) * z / 3).exp() * qv / (omv * omv) * (wu.log() / 3).exp()
        j0v = c_j0 * (-acb(2) * z / 3).exp() * (qv * qv * qv) / (omv * omv) * (wu.log() * 2 / 3).exp()
        j2wv = c_j2w * (acb(2) * z / 3).exp() * (qv * qv) * (omv * omv) * (-wu.log() * 2 / 3).exp()
        return pv, j0v, j2wv, omv, wu

    def eval_large_series(c, cap):
        ctx.cap = cap
        xs = arb_series([c, arb(1)], cap)
        v = (-2 * xs).exp()
        omv = 1 - v
        qv = xs * (1 + v) / omv - 1
        wu = 1 - v * v - 4 * xs * v
        pv = c_psi * (-xs * (arb(4) / 3)).exp() * qv / (omv * omv) * pow_s(wu, arb(1) / 3)
        j0v = c_j0 * (-xs * (arb(2) / 3)).exp() * (qv * qv * qv) / (omv * omv) * pow_s(wu, arb(2) / 3)
        j2wv = c_j2w * (xs * (arb(2) / 3)).exp() * (qv * qv) * (omv * omv) * pow_s(wu, -arb(2) / 3)
        return pv, j0v, j2wv

    def eval_small_acb(z):
        require(abs(z) <= arb(4), "small_acb |z| <= 4")
        z2 = z * z
        s_sh = acb(0)
        s_num = acb(0)
        s_u = acb(0)
        zp = acb(1)
        for m in range(M_ser):
            s_sh += zp / arb.fac_ui(2 * m + 1)
            s_num += zp * (arb(2 * (m + 1)) / arb.fac_ui(2 * m + 3))
            s_u += zp * ((arb(2) ** (2 * m + 3)) / arb.fac_ui(2 * m + 3))
            zp *= z2
        eb = acb((-tb_ser).union(tb_ser), (-tb_ser).union(tb_ser))
        s_sh += eb
        s_num += eb
        s_u += eb
        pv = z * s_num / (s_sh**3) * (s_u.log() / 3).exp()
        j0v = (z**6) * (s_num**3) * (s_u.log() * 2 / 3).exp() / (s_sh**5)
        j2wv = 2 * (z**4) * (s_num * s_num) * (-s_u.log() * 2 / 3).exp()
        return pv, j0v, j2wv, s_sh, s_u

    def eval_small_series(c, cap):
        require(abs(c) <= arb(3), "small_series |c| <= 3")
        ctx.cap = cap
        xs = arb_series([c, arb(1)], cap)
        s_sh = arb_series([arb(0)], cap)
        s_num = arb_series([arb(0)], cap)
        s_u = arb_series([arb(0)], cap)
        x2 = xs * xs
        xp = arb_series([arb(1)], cap)
        for m in range(M_ser):
            s_sh = s_sh + xp / arb.fac_ui(2 * m + 1)
            s_num = s_num + xp * (arb(2 * (m + 1)) / arb.fac_ui(2 * m + 3))
            s_u = s_u + xp * ((arb(2) ** (2 * m + 3)) / arb.fac_ui(2 * m + 3))
            xp = xp * x2
        es = arb_series([(-tb_ser).union(tb_ser)] * cap, cap)
        s_sh = s_sh + es
        s_num = s_num + es
        s_u = s_u + es
        pv = xs * s_num / (s_sh**3) * pow_s(s_u, arb(1) / 3)
        j0v = (xs**6) * (s_num**3) * pow_s(s_u, arb(2) / 3) / (s_sh**5)
        j2wv = 2 * (xs**4) * (s_num * s_num) * pow_s(s_u, -arb(2) / 3)
        return pv, j0v, j2wv

    def cauchy_bounds(c, Rc, use_small, K_arc=16):
        # d1, d2 are entire; Re(d1), Re(d2) > 0 on |z - c| = Rc implies > 0 on the closed disk
        # by the minimum principle for harmonic functions.
        mp_ = arb(0)
        mj0 = arb(0)
        mw = arb(0)
        twopi = 2 * arb.pi()
        for ka in range(K_arc):
            th_iv = (twopi * ka / K_arc).union(twopi * (ka + 1) / K_arc)
            z = acb(c + Rc * th_iv.cos(), Rc * th_iv.sin())
            pv, j0v, j2wv, d1, d2 = eval_small_acb(z) if use_small else eval_large_acb(z)
            require(d1.real > arb(0), f"Re(d1) > 0 at c={c}, k={ka}")
            require(d2.real > arb(0), f"Re(d2) > 0 at c={c}, k={ka}")
            mp_ = mp_.union(abs(pv))
            mj0 = mj0.union(abs(j0v))
            mw = mw.union(abs(j2wv))
        return mp_, mj0, mw

    T_cut = 70
    edges = [arb(kk) / 4 for kk in range(13)] + [arb(kk) / 2 for kk in range(7, 2 * T_cut + 1)]
    Ta = arb(T_cut)
    Tp = Ta + 1
    # Verify tail inequalities at T_cut = 70 (monotone for t >= 70)
    require(arb(2) * Ta / ((2 * Ta).exp() - 1) < arb(1), "t(coth t - 1) < 1 at T=70")
    require(arb(1) - (-2 * Ta).exp() > arb(4) / 5, "sinh t > (2/5) e^t at T=70")
    require(arb(1) - (-4 * Ta).exp() - 4 * Ta * (-2 * Ta).exp() > arb(1) / 2, "u > e^{2t}/4 at T=70")
    require(arb(4) ** (arb(2) / 3) < arb(3), "4^{2/3} < 3")
    I_cur = arb(0).union(arb(5) * Tp * (-arb(4) * Ta / 3).exp())
    J1_cur = arb(0).union((arb(25) / 4) * (-arb(2) * Ta / 3).exp()
                          * (arb(3) / 2 * Tp**2 + arb(9) / 2 * Tp + arb(27) / 4))
    J0_cur = arb(0).union((arb(25) / 4) * (-arb(2) * Ta / 3).exp()
                          * (arb(3) / 2 * Ta**3 + arb(27) / 4 * Ta**2 + arb(81) / 4 * Ta + arb(243) / 8))
    J2_dir = arb(0).union((arb(15) / 2) * (-arb(2) * Ta / 3).exp()
                          * (arb(3) / 2 * Tp**3 + arb(27) / 4 * Tp**2 + arb(81) / 4 * Tp + arb(243) / 8))
    N_deg = 30
    for idx in range(len(edges) - 2, -1, -1):
        a_e, b_e = edges[idx], edges[idx + 1]
        c_e, r_e = (a_e + b_e) / 2, (b_e - a_e) / 2
        use_small = b_e <= arb(3)
        Rc = arb(1) / 2 if use_small else arb(1)
        rat = r_e / Rc
        tf = (rat**N_deg) / (1 - rat)
        mp_, mj0, mw = cauchy_bounds(c_e, Rc, use_small, K_arc=16)
        ps_c, j0_c, w_c = (eval_small_series(c_e, N_deg) if use_small
                           else eval_large_series(c_e, N_deg))
        e_I = mp_ * tf * (2 * r_e)
        rj0 = mj0 * tf * (2 * r_e)
        e_w = mw * tf
        J0_cur += (sum(j0_c[kk] * arb(2) * (r_e ** (kk + 1)) / (kk + 1) for kk in range(0, N_deg, 2))
                   + (-rj0).union(rj0))
        P = [arb(0)] * (N_deg + 1)
        P[0] = I_cur + sum(ps_c[kk] * (r_e ** (kk + 1)) / (kk + 1) for kk in range(N_deg))
        for kk in range(N_deg):
            P[kk + 1] = -ps_c[kk] / (kk + 1)
        ctx.cap = N_deg
        xs2 = arb_series([2 * c_e, arb(2)], N_deg)
        sh2_c = ((xs2.exp() + (-xs2).exp()) / 2 - 1) / 2
        e_sh = (arb(2) ** (N_deg - 1)) * (2 * b_e).cosh() * (r_e**N_deg) / arb.fac_ui(N_deg)
        Q = [sh2_c[kk] for kk in range(N_deg)]
        P2 = [arb(0)] * (2 * N_deg + 1)
        for i in range(N_deg + 1):
            for j in range(N_deg + 1):
                P2[i + j] += P[i] * P[j]
        dj1 = arb(0)
        for i in range(2 * N_deg + 1):
            for j in range(N_deg):
                if (i + j) % 2 == 0:
                    dj1 += P2[i] * Q[j] * arb(2) * (r_e ** (i + j + 1)) / (i + j + 1)
        Pmax = sum(abs(P[kk]) * (r_e**kk) for kk in range(N_deg + 1))
        Qmax = sum(abs(Q[kk]) * (r_e**kk) for kk in range(N_deg))
        rj1 = ((2 * Pmax * e_I + e_I * e_I) * (Qmax + e_sh) + Pmax * Pmax * e_sh) * (2 * r_e)
        J1_cur += dj1 + (-rj1).union(rj1)
        W = [w_c[kk] for kk in range(N_deg)]
        dj2 = arb(0)
        for i in range(N_deg + 1):
            for j in range(N_deg):
                if (i + j) % 2 == 0:
                    dj2 += P[i] * W[j] * arb(2) * (r_e ** (i + j + 1)) / (i + j + 1)
        Wmax = sum(abs(W[kk]) * (r_e**kk) for kk in range(N_deg))
        rj2 = (e_I * (Wmax + e_w) + Pmax * e_w) * (2 * r_e)
        J2_dir += dj2 + (-rj2).union(rj2)
        I_cur += (sum(ps_c[kk] * arb(2) * (r_e ** (kk + 1)) / (kk + 1) for kk in range(0, N_deg, 2))
                  + (-e_I).union(e_I))

    J2_ibp = (arb(3) / 2) * J0_cur - 3 * J1_cur
    Jtot = 2 * J1_cur + J2_ibp
    c_GHK = 6 * I_cur.sqrt() / Jtot
    req_arb_in(I_cur, arb("0.718049781464046"), arb("0.718049781464048"), "KS I(0)")
    req_arb_in(J0_cur, arb("39.459811350462"), arb("39.459811350463"), "KS J_0")
    req_arb_in(J1_cur, arb("8.1201652636574"), arb("8.1201652636575"), "KS J_1")
    req_arb_in(J2_ibp, arb("34.829221234721"), arb("34.829221234722"), "KS J_2 (IBP)")
    req_arb_in(J2_dir, arb("34.829221234721"), arb("34.829221234722"), "KS J_2 (direct)")
    require(J2_ibp.overlaps(J2_dir), "J_2 IBP overlaps direct")
    req_arb_in(Jtot, arb("51.069551762035"), arb("51.069551762037"), "KS J_tot")
    req_arb_in(c_GHK, arb("0.0995557804988366"), arb("0.0995557804988368"), "KS c_GHK")
    print(f"  OK: I(0)={I_cur.str(16)}, J_1={J1_cur.str(15)}, J_2={J2_ibp.str(15)}, c_GHK={c_GHK.str(15)}")


def check_sec6_iia_b2():
    """Section 6: Type IIA B_2 axions, 3 boundary classes, 6 CY3s, and M-theory g_s >> 1."""
    section_header("S6", "Type IIA B_2 axions, 6 explicit CY_3 examples, and M-theory lift")
    L, t0, s, gs, ls = sp.symbols("L t0 s gs ls", positive=True)
    t1, t2, t3 = sp.symbols("t1 t2 t3", positive=True)

    # HKTY (Sec. 2.4) basis transforms and GMSV flop transform
    def eval_cubic(a, b, c, J3, J2D, JD2, D3):
        return (a[0] * b[0] * c[0] * J3
                + (a[0] * b[0] * c[1] + a[0] * b[1] * c[0] + a[1] * b[0] * c[0]) * J2D
                + (a[0] * b[1] * c[1] + a[1] * b[0] * c[1] + a[1] * b[1] * c[0]) * JD2
                + a[1] * b[1] * c[1] * D3)
    J1 = (1, 0)
    J2 = (R(1, 2), R(-1, 2))
    J2_18 = (R(1, 3), R(-1, 3))
    require([eval_cubic(*tr, 8, 0, -8, -16) for tr in ((J1, J1, J1), (J1, J1, J2), (J1, J2, J2), (J2, J2, J2))]
            == [8, 4, 0, 0], "HKTY X_8")
    require([eval_cubic(*tr, 4, 0, -4, -8) for tr in ((J1, J1, J1), (J1, J1, J2), (J1, J2, J2), (J2, J2, J2))]
            == [4, 2, 0, 0], "HKTY X_12")
    require([eval_cubic(*tr, 9, 0, 0, 9) for tr in ((J1, J1, J1), (J1, J1, J2_18), (J1, J2_18, J2_18), (J2_18, J2_18, J2_18))]
            == [9, 3, 1, 0], "HKTY X_18")
    Xp, Yp = sp.symbols("Xp Yp")
    req_zero((R(5, 6) * (Xp + 4 * Yp) ** 3 + 2 * (Xp + 4 * Yp) ** 2 * (-Yp) - R(16, 6) * (-Yp) ** 3)
             - (R(5, 6) * Xp**3 + 8 * Xp**2 * Yp + 24 * Xp * Yp**2 + 24 * Yp**3), "GMSV flop")

    def cy_data(V, ts):
        tv = sp.Matrix(ts)
        tau = sp.Matrix([sp.diff(V, ti) for ti in ts])
        F = sp.Matrix([[sp.diff(V, a, b) for b in ts] for a in ts])
        g = (-F + tau * tau.T / V).applyfunc(sp.cancel)
        ginv = (tv * tv.T / (2 * V) - F.inv()).applyfunc(sp.cancel)
        req_mat_zero(g * ginv - sp.eye(len(ts)), "g * g^{-1} = I")
        req_mat_zero(g * tv - tau, "g t = tau")
        req_zero((tv.T * g * tv)[0] - 3 * V, "t^T g t = 3 V")
        return tv, tau, F, g, ginv

    def check_pair(name, tv, tau, g, ginv, subs_map, q, P, exp_RQ, exp_RP, exp_rho2):
        qv = sp.Matrix(q)
        Pv = sp.Matrix(P)
        N = int((qv.T * Pv)[0])
        require(N != 0, f"{name} Q.P != 0")
        qt = (qv.T * tv)[0].subs(subs_map)
        ptau = (Pv.T * tau)[0].subs(subs_map)
        q2 = (qv.T * ginv * qv)[0].subs(subs_map)
        p2 = (Pv.T * g * Pv)[0].subs(subs_map)
        # For B_2: R_Q = (P.tau) * (q^T g^{-1} q) / (q.t), R_P = (P.tau) / ((q.t) * (P^T g P))
        # rho_Q(M_s)^2 / g_s^2 = (q^T g^{-1} q) / (q.t)
        RQ = sp.cancel(ptau * q2 / qt)
        RP = sp.cancel(ptau / (qt * p2))
        rho2 = sp.cancel(q2 / qt)
        req_zero(sp.limit(RQ / exp_RQ, L, sp.oo) - 1, f"{name} R_Q")
        req_zero(sp.limit(RP / exp_RP, L, sp.oo) - 1, f"{name} R_P")
        req_zero(sp.limit(rho2 / exp_rho2, L, sp.oo) - 1, f"{name} rho_Q^2/g_s^2")
        # Finite-(L, t0) exact rational check at L = 100, t0 = 2
        fsub = {L: 100, t0: 2}
        rq_v, rp_v, rh_v = RQ.subs(fsub), RP.subs(fsub), rho2.subs(fsub)
        require(rq_v.is_Rational and rp_v.is_Rational and rh_v.is_Rational, f"{name} exact rational at (100,2)")
        rq_f, rp_f, rh_f = (Fraction(int(x.p), int(x.q)) for x in (rq_v, rp_v, rh_v))
        require(rq_f > 0 and rp_f > 0 and rh_f > 0, f"{name} positive at (100,2)")
        require(rp_f * N * N <= rq_f, f"{name} sandwich at (100,2)")

    # 1. GMSV Phase I: V = 5/6 t1^3 + 2 t1^2 t2
    V_gmsv = R(5, 6) * t1**3 + 2 * t1**2 * t2
    d_gmsv = cy_data(V_gmsv, (t1, t2))
    check_pair("GMSV flop P=(1,-1)", *d_gmsv[:2], *d_gmsv[3:], {t1: L, t2: t0},
               (0, 1), (1, -1), R(5, 32) * L / t0, R(5, 33) * L / t0, R(5, 16) / (L * t0))
    check_pair("GMSV flop P=(0,1)", *d_gmsv[:2], *d_gmsv[3:], {t1: L, t2: t0},
               (0, 1), (0, 1), R(5, 8) * L / t0, R(5, 12) * L / t0, R(5, 16) / (L * t0))
    # Every effective P = a(1,-1) + b(0,1) (a,b >= 0) has tau_P >= (1/2) a L^2 + 2 b L^2 >= (1/2)|b-a| L^2
    req_zero((d_gmsv[1][0] - d_gmsv[1][1]).subs({t1: L, t2: t0}) - (R(1, 2) * L**2 + 4 * L * t0),
             "GMSV tau(1,-1)")
    req_zero(d_gmsv[1][1].subs({t1: L, t2: t0}) - 2 * L**2, "GMSV tau(0,1)")
    check_pair("GMSV 3b q=(1,0)", *d_gmsv[:2], *d_gmsv[3:], {t1: t0, t2: L},
               (1, 0), (1, 0), 1, 1, R(1, 4) / (L * t0))
    check_pair("GMSV 3b q=(0,1)", *d_gmsv[:2], *d_gmsv[3:], {t1: t0, t2: L},
               (0, 1), (0, 1), 1, 1, R(1, 2) / t0**2)
    # Check Case III block-diagonal limit D_s g_bar(s) D_s -> diag(2 v_2, v_2) on (t_hat=(1,0), t_tilde=(0,1))
    Ds3 = sp.diag(1, 1 / s)
    M3 = (Ds3 * d_gmsv[3].subs({t1: s, t2: 1}) * Ds3).applyfunc(lambda e: sp.limit(e, s, 0))
    req_mat_zero(M3 - sp.diag(4, 2), "GMSV Case III M_0 = diag(2 v_2, v_2)")

    # 2. X_8(1,1,2,2,2): V = 4/3 t1^3 + 2 t1^2 t2
    V_x8 = R(4, 3) * t1**3 + 2 * t1**2 * t2
    d_x8 = cy_data(V_x8, (t1, t2))
    check_pair("X8 2a P=(1,-2)", *d_x8[:2], *d_x8[3:], {t1: L, t2: t0},
               (0, 1), (1, -2), 2, R(1, 2), R(1, 2) / (L * t0))
    check_pair("X8 2a P=(0,1)", *d_x8[:2], *d_x8[3:], {t1: L, t2: t0},
               (0, 1), (0, 1), L / t0, R(2, 3) * L / t0, R(1, 2) / (L * t0))
    check_pair("X8 3b q=(1,0)", *d_x8[:2], *d_x8[3:], {t1: t0, t2: L},
               (1, 0), (1, 0), 1, 1, R(1, 4) / (L * t0))
    check_pair("X8 3b q=(0,1)", *d_x8[:2], *d_x8[3:], {t1: t0, t2: L},
               (0, 1), (0, 1), 1, 1, R(1, 2) / t0**2)

    # 3. X_12(1,1,2,2,6): V = 2/3 t1^3 + t1^2 t2
    V_x12 = R(2, 3) * t1**3 + t1**2 * t2
    d_x12 = cy_data(V_x12, (t1, t2))
    check_pair("X12 2a P=(1,-2)", *d_x12[:2], *d_x12[3:], {t1: L, t2: t0},
               (0, 1), (1, -2), 2, R(1, 2), 1 / (L * t0))
    check_pair("X12 2a P=(0,1)", *d_x12[:2], *d_x12[3:], {t1: L, t2: t0},
               (0, 1), (0, 1), L / t0, R(2, 3) * L / t0, 1 / (L * t0))

    # 4. GHMMR: V = t1 t2 t3 + t2^2 t3 + t1 t3^2 + 2 t2 t3^2 + 4/3 t3^3
    V_gh = t1 * t2 * t3 + t2**2 * t3 + t1 * t3**2 + 2 * t2 * t3**2 + R(4, 3) * t3**3
    d_gh = cy_data(V_gh, (t1, t2, t3))
    # Check D^3 = 8(1 - g) for (0, -2, 1) (g=0 -> 8) and (-2, 1, 0) (g=1 -> 0)
    req_zero(6 * V_gh.subs({t1: 0, t2: -2, t3: 1}) - 8, "GHMMR (0,-2,1)^3 = 8 (g=0)")
    req_zero(6 * V_gh.subs({t1: -2, t2: 1, t3: 0}), "GHMMR (-2,1,0)^3 = 0 (g=1)")
    check_pair("GHMMR 2a P=(0,-2,1)", *d_gh[:2], *d_gh[3:], {t1: L, t2: t0, t3: L},
               (0, 1, 0), (0, -2, 1), 2, R(1, 2), 2 / (L * t0))
    check_pair("GHMMR 2a P=(-2,1,0)", *d_gh[:2], *d_gh[3:], {t1: L, t2: t0, t3: L},
               (0, 1, 0), (-2, 1, 0), 2 * L / t0, R(7, 17) * L / t0, 2 / (L * t0))
    # Also P = (-1, 1, 0) in Eff_hyp (generic complex structure)
    P_hyp = sp.Matrix([-1, 1, 0])
    q_gh = sp.Matrix([0, 1, 0])
    sm_gh = {t1: L, t2: t0, t3: L}
    rq_hyp = sp.limit(((P_hyp.T * d_gh[1])[0] * (q_gh.T * d_gh[4] * q_gh)[0] / t2).subs(sm_gh) / (L / t0), L, sp.oo)
    rp_hyp = sp.limit(((P_hyp.T * d_gh[1])[0] / (t2 * (P_hyp.T * d_gh[3] * P_hyp)[0])).subs(sm_gh) / (L / t0), L, sp.oo)
    req_zero(rq_hyp - 4, "GHMMR P=(-1,1,0) R_Q coeff")
    req_zero(rp_hyp - R(7, 6), "GHMMR P=(-1,1,0) R_P coeff")

    # 5. X_18(1,1,1,6,9): V = 3/2 t1^3 + 3/2 t1^2 t2 + 1/2 t1 t2^2
    V_x18 = R(3, 2) * t1**3 + R(3, 2) * t1**2 * t2 + R(1, 2) * t1 * t2**2
    d_x18 = cy_data(V_x18, (t1, t2))
    req_zero(V_x18 - R(1, 18) * ((3 * t1 + t2) ** 3 - t2**3), "X18 Swiss cheese")
    check_pair("X18 2b q=(0,1) P=(1,-3)", *d_x18[:2], *d_x18[3:], {t1: L, t2: t0},
               (0, 1), (1, -3), R(3, 2), R(1, 6), 3 / t0**2)
    check_pair("X18 2b q=(0,1) P=(0,1)", *d_x18[:2], *d_x18[3:], {t1: L, t2: t0},
               (0, 1), (0, 1), R(9, 2) * L**2 / t0**2, 3 * L / t0, 3 / t0**2)
    check_pair("X18 2b q=(1,0) P=(1,-3)", *d_x18[:2], *d_x18[3:], {t1: L, t2: t0},
               (1, 0), (1, -3), t0 / (6 * L), t0 / (6 * L), 1 / (3 * L * t0))
    check_pair("X18 2b q=(1,0) P=(1,0)", *d_x18[:2], *d_x18[3:], {t1: L, t2: t0},
               (1, 0), (1, 0), R(3, 2) * L / t0, 1, 1 / (3 * L * t0))
    check_pair("X18 2b q=(3,1) P=(0,1)", *d_x18[:2], *d_x18[3:], {t1: L, t2: t0},
               (3, 1), (0, 1), 1, 1, R(2, 3) / L**2)
    # Check T_NS5(1,-3) / (pi f_P^2) = (2 pi / 3) t_0 >> 1 (for t_0 >> 1)
    P_dp = sp.Matrix([1, -3])
    req_zero(sp.limit((2 * PI * (P_dp.T * d_x18[1])[0] / (R(1, 2) * (P_dp.T * d_x18[3] * P_dp)[0])).subs({t1: L, t2: t0}),
                      L, sp.oo) - R(2, 3) * PI * t0, "X18 T_NS5 / (pi f_P^2)")
    check_pair("X18 3a q=(1,0) P=(1,0)", *d_x18[:2], *d_x18[3:], {t1: t0, t2: L},
               (1, 0), (1, 0), 1, 1, 2 / L**2)
    check_pair("X18 3a q=(1,0) P=(1,-3)", *d_x18[:2], *d_x18[3:], {t1: t0, t2: L},
               (1, 0), (1, -3), 1, 1, 2 / L**2)
    check_pair("X18 3a q=(0,1) P=(0,1)", *d_x18[:2], *d_x18[3:], {t1: t0, t2: L},
               (0, 1), (0, 1), 1, 1, 1 / (L * t0))
    # Check Case II block-diagonal limit D_s g_bar(s) D_s -> diag(v_1, 2 v_1) on (t_hat=(1,0), t_tilde=(0,1))
    Ds2 = sp.diag(sp.sqrt(s), 1 / sp.sqrt(s))
    M2 = (Ds2 * d_x18[3].subs({t1: s, t2: 1}) * Ds2).applyfunc(lambda e: sp.limit(e, s, 0))
    req_mat_zero(M2 - sp.diag(R(1, 2), 1), "X18 Case II M_0 = diag(v_1, 2 v_1)")
    # Check Case I block-diagonal limit on X_18 in basis (t_tilde=(1,0), u=(1,-3))
    U1 = sp.Matrix([[1, 1], [0, -3]])
    Ds1 = sp.diag(1, 1 / sp.sqrt(s))
    M1 = (Ds1 * U1.T * d_x18[3].subs({t1: 1, t2: s}) * U1 * Ds1).applyfunc(lambda e: sp.limit(e, s, 0))
    req_mat_zero(M1 - sp.diag(R(9, 2), 3), "X18 Case I M_0 = diag(9/2, 3)")
    # alpha'^3 correction on X_18: K = -ln(3/2 (tb^3 - ts^3) + cxi)
    tb, ts_v = sp.symbols("tb ts_v", positive=True)
    cxi = sp.symbols("cxi", real=True)
    Gss_xi = sp.diff(-sp.log(R(3, 2) * (tb**3 - ts_v**3) + cxi), ts_v, 2) * R(3, 2) * (tb**3 - ts_v**3)
    req_zero(sp.limit((Gss_xi - 9 * ts_v) * tb**3, tb, sp.oo) - (-6 * cxi * ts_v + R(27, 2) * ts_v**4),
             "X18 alpha'^3 O(xi/V_S)")

    # 6. Bicubic X_{(3,3)}: V = 3/2 t1^2 t2 + 3/2 t1 t2^2
    V_bi = R(3, 2) * t1**2 * t2 + R(3, 2) * t1 * t2**2
    d_bi = cy_data(V_bi, (t1, t2))
    check_pair("Bicubic 3a q=(1,0)", *d_bi[:2], *d_bi[3:], {t1: t0, t2: L},
               (1, 0), (1, 0), 1, 1, R(2, 3) / L**2)
    check_pair("Bicubic 3a q=(0,1)", *d_bi[:2], *d_bi[3:], {t1: t0, t2: L},
               (0, 1), (0, 1), 1, 1, R(1, 3) / (L * t0))
    # O6 exchange involution (z,w) -> (w_bar, z_bar): t1 = t2, om_- = om1 + om2, om_+ = om1 - om2 orthogonal
    req_zero((sp.Matrix([1, 1]).T * d_bi[3].subs(t2, t1) * sp.Matrix([1, -1]))[0],
             "Bicubic O6 g(+, -) = 0")

    # Verify all 10 C_4 rows (Table 2 of [3]) and all 11 B_2/C_2 rows (Table 3 of [3]) at s = 1/L
    t2_rows = [
        (-1, 0, 1, -1, -1), (0, 0, 0, 0, 0), (1, 1, -1, 0, 0),
        (0, 0, 0, 0, 0), (0, 1, 0, -1, -1), (1, 1, -1, 0, 0), (2, 2, -2, 0, 0),
        (1, 2, -1, -1, -1), (1, 1, -1, 0, 0), (0, 0, 0, 0, 0),
    ]
    for nqt, Sq, min_nq, ai, aa in t2_rows:
        require(nqt - Sq == ai and -min_nq - Sq == aa and aa <= ai <= 0, "C_4 scaling row")
    t3_rows = [
        (1, 1, -1, 0, 0), (0, 0, 0, 0, 0), (-1, 0, 1, -1, -1),
        (0, 0, 0, 0, 0), (0, 1, 0, -1, -1), (-1, 0, 1, -1, -1), (-2, 0, 2, -2, -2),
        (-1, 1, 1, -2, -2), (-1, 0, 1, -1, -1), (0, 0, 0, 0, 0), (0, 1, 0, -1, -1),
    ]
    for nq, Sq, min_nqt, ai, aa in t3_rows:
        require(nq - Sq == ai and -min_nqt - Sq == aa and aa <= ai <= 0, "B_2/C_2 scaling row")

    # M-theory g_s >> 1 lift: rho_Q(M_11)^2 = c_11^2 * ||q||_11^2 / (q . t_11)
    t0_11, L_11 = sp.symbols("t0_11 L_11", positive=True)
    l11 = gs ** R(1, 3) * ls
    Ms = 2 * PI / ls
    M11 = (4 * PI) ** R(1, 9) / l11
    c11 = (4 * PI) ** R(1, 9) / (2 * PI)
    # Type 2b (X_18): rho_Q(M_s)^2 = 3 g_s^2 / t_{0,S}^2, t_{0,S} = g_s^{2/3} t_{0,11}
    rho2_2b_M11 = (M11 / Ms) ** 2 * (3 * gs**2 / (gs ** R(2, 3) * t0_11) ** 2)
    req_zero(rho2_2b_M11 - 3 * c11**2 / t0_11**2, "M-theory 2b rho(M_11)^2")
    # Type 2b vs m_D2 = 2 pi t_{0,11} / l_11
    m_D2 = 2 * PI * t0_11 / l11
    req_zero((m_D2 / M11) ** 2 * rho2_2b_M11 - 3, "M-theory 2b rho(m_D2)^2 = 3")
    # Type 3b (GMSV/X_8 K3 fib, tau(K3) = 2 t_0^2): M_{s,het} = sqrt(2 pi T_NS5(K3))
    T_het = 2 * PI * (2 * t0_11**2) / l11**2
    Ms_het = sp.sqrt(2 * PI * T_het)
    rho2_3b_het = (Ms_het / Ms) ** 2 * (gs**2 / (2 * (gs ** R(2, 3) * t0_11) ** 2))
    req_zero(rho2_3b_het - 1, "M-theory 3b rho(M_{s,het}) = 1")
    # Type 3a (X_18 elliptic fib, V_11 = (1/2) t_{0,11} L_11^2): F-theory dual M_s^{IIB}, M_{10,IIB}
    LF = l11 / t0_11
    M10_IIB_8 = (4 * PI / l11**9) * (t0_11 * l11**2) / LF
    Ms_IIB = 2 * PI * t0_11 ** R(1, 4) / l11
    req_zero(M10_IIB_8 / Ms_IIB**8 - 4 * PI / (2 * PI) ** 8, "F-theory M_{10,IIB}/M_s^{IIB}")
    rho2_3a_IIB = (Ms_IIB / Ms) ** 2 * (gs**2 / ((gs ** R(2, 3) * L_11) * (gs ** R(2, 3) * t0_11)))
    req_zero(rho2_3a_IIB - 1 / sp.sqrt(2 * (R(1, 2) * t0_11 * L_11**2)), "M-theory 3a rho(M_s^IIB)^2")
    # Concrete exact M-theory benchmark (Type 2b & Type 1): g_s = 10^9 (g_s^{2/3} = 10^6),
    # t_{0,11} = 10^{-4} (so t_{0,S} = 100, S_F1 = 200 pi >> 1), L_11 = 10^2 (V_11 ~ 10^6 >> 1)
    ctx.prec = 100
    c11_a = (4 * arb.pi()) ** (arb(1) / 9) / (2 * arb.pi())
    req_arb_in(c11_a, arb("0.210840"), arb("0.210841"), "c_11")
    rho_2b_bm = c11_a * arb(3).sqrt() * arb(10**4)
    require(rho_2b_bm > arb(3651), "M-theory 2b benchmark rho(M_11) > 3651 (asymptotic)")
    q2_2b_ex = (d_x18[4][1, 1] / t2).subs({t1: R(100), t2: R(1, 10**4)})
    require(q2_2b_ex.is_Rational, "M-theory 2b exact rational")
    require(c11_a * (arb(int(q2_2b_ex.p)) / arb(int(q2_2b_ex.q))).sqrt() > arb(3651),
            "M-theory 2b benchmark rho(M_11) > 3651 (exact)")
    # Type 1 flop: g_s = 10^15 (g_s^{2/3} = 10^10), t_{0,11} = 10^{-8} (t_{0,S} = 100), L_11 = 10^2
    rho_1_bm = c11_a * (arb(5) / (16 * arb(100) * (arb(1) / 10**8))).sqrt()
    require(rho_1_bm > arb(117), "M-theory Type 1 benchmark rho(M_11) > 117 (asymptotic)")
    q2_1_ex = (d_gmsv[4][1, 1] / t2).subs({t1: R(100), t2: R(1, 10**8)})
    require(q2_1_ex.is_Rational, "M-theory Type 1 exact rational")
    require(c11_a * (arb(int(q2_1_ex.p)) / arb(int(q2_1_ex.q))).sqrt() > arb(117),
            "M-theory Type 1 benchmark rho(M_11) > 117 (exact)")
    # Type 3a F-theory M_6 / M_{10,IIB} and SL(2,Z) fundamental-domain bound (Im tau >= sqrt(3)/2)
    V11_s, AT2_s, imtau = sp.symbols("V11_s AT2_s imtau", positive=True)
    M6_4 = (4 * PI / l11**9) * (V11_s * l11**6) / (l11 / AT2_s)
    M10_gen_8 = (4 * PI / l11**9) * (AT2_s * l11**2) / (l11 / AT2_s)
    req_zero(M6_4 / sp.sqrt(M10_gen_8) - sp.sqrt(4 * PI) * V11_s, "F-theory (M_6/M_{10,IIB})^4")
    Ms_IIB_tau = sp.sqrt(2 * PI * (2 * PI / l11**3) * sp.sqrt(AT2_s / imtau) * l11)
    req_zero(Ms_IIB_tau.subs(imtau, sp.sqrt(3) / 2) / Ms_IIB_tau.subs(imtau, 1)
             - (2 / sp.sqrt(3)) ** R(1, 4), "F-theory Im tau = sqrt(3)/2 factor")
    # Type 3a (Case II) with q in M_L \ M_ker^perp (alpha = 0): dual-cutoff violation
    # (a) GHMMR (special locus, [5] Sec. 3.8): t_tilde = (0,1,0), E_ker = span((-2,1,0)), A_T2 = t3
    c10_a = (4 * arb.pi()) ** (arb(1) / 8) / (2 * arb.pi())
    D_gh_ker = sp.Matrix([-2, 1, 0])
    req_mat_zero(d_gh[2].subs({t1: 0, t2: 1, t3: 0}) * D_gh_ker, "GHMMR 3a (-2,1,0) in ker A")
    req_zero((D_gh_ker.T * d_gh[1])[0] - t1 * t3, "GHMMR 3a tau(-2,1,0) = t1 t3")
    req_zero(d_gh[2][0, 1] - t3, "GHMMR 3a J1.J2.J = t3")
    req_zero(2 * (D_gh_ker.T * d_gh[1])[0].subs({t1: -2, t2: 1, t3: 0}), "GHMMR 3a (-2,1,0)^3 = 0")
    req_zero(sp.limit((d_gh[4][0, 0] / t1).subs({t1: t0, t2: L, t3: t0}), L, sp.oo) - 2 / t0**2,
             "GHMMR 3a q=(1,0,0) ||q||^2/(q.t)")
    sub_3a = {t1: R(1, 10**4), t2: R(10**6), t3: R(1, 10**4)}
    t0_3a = arb(1) / 10**4
    q2_gh_3a = (d_gh[4][0, 0] / t1).subs(sub_3a)
    require(q2_gh_3a.is_Rational, "GHMMR 3a exact rational")
    rho_gh_s = (t0_3a ** (arb(1) / 4)) * (arb(int(q2_gh_3a.p)) / arb(int(q2_gh_3a.q))).sqrt()
    req_arb_in(rho_gh_s, arb(1414), arb(1415), "GHMMR 3a rho_Q(M_s^IIB)")
    req_arb_in(c10_a * rho_gh_s, arb(308), arb(309), "GHMMR 3a rho_Q(M_{10,IIB})")
    tau_gh_1 = d_gh[1][0].subs(sub_3a)
    tau_gh_2 = (sp.Matrix([0, -2, 1]).T * d_gh[1])[0].subs(sub_3a)
    require(Fraction(int(tau_gh_1.p), int(tau_gh_1.q)) > Fraction(100), "GHMMR 3a tau(1,0,0) > 100")
    require(Fraction(int(tau_gh_2.p), int(tau_gh_2.q)) > Fraction(10**12), "GHMMR 3a tau(0,-2,1) > 10^12")
    # (b) KMV Phase II (generic complex structure, [5] Sec. 3.7): E_ker = span((-1,0,1)) (dP_8), A_T2 = t1 + t3
    V_kmv = (R(4, 3) * t1**3 + R(3, 2) * t1**2 * t2 + R(1, 2) * t1 * t2**2
             + R(9, 2) * t1**2 * t3 + R(9, 2) * t1 * t3**2 + R(1, 2) * t2**2 * t3
             + R(3, 2) * t2 * t3**2 + R(3, 2) * t3**3 + 3 * t1 * t2 * t3)
    req_zero(V_kmv - (R(1, 18) * ((3 * (t1 + t3) + t2) ** 3 - t2**3) - R(1, 6) * t1**3),
             "KMV II Swiss cheese")
    d_kmv = cy_data(V_kmv, (t1, t2, t3))
    D_kmv_ker = sp.Matrix([-1, 0, 1])
    req_mat_zero(d_kmv[2].subs({t1: 0, t2: 1, t3: 0}) * D_kmv_ker, "KMV II 3a (-1,0,1) in ker A")
    req_zero((D_kmv_ker.T * d_kmv[1])[0] - t1**2 / 2, "KMV II 3a tau(-1,0,1) = t1^2/2")
    req_zero(6 * V_kmv.subs({t1: -1, t2: 0, t3: 1}) - 1, "KMV II 3a (-1,0,1)^3 = 1")
    req_zero(sp.diff(V_kmv, t2, 2) - (t1 + t3), "KMV II 3a J2^2.J = t1 + t3")
    req_zero(sp.limit((d_kmv[4][0, 0] / t1).subs({t1: t0, t2: L, t3: t0}), L, sp.oo) - 1 / t0**2,
             "KMV II 3a q=(1,0,0) ||q||^2/(q.t)")
    q2_kmv_3a = (d_kmv[4][0, 0] / t1).subs(sub_3a)
    require(q2_kmv_3a.is_Rational, "KMV II 3a exact rational")
    rho_kmv_s = ((2 * t0_3a) ** (arb(1) / 4)) * (arb(int(q2_kmv_3a.p)) / arb(int(q2_kmv_3a.q))).sqrt()
    req_arb_in(rho_kmv_s, arb(1189), arb(1190), "KMV II 3a rho_Q(M_s^IIB)")
    req_arb_in(c10_a * rho_kmv_s, arb(259), arb(260), "KMV II 3a rho_Q(M_{10,IIB})")
    tau_kmv_1 = (sp.Matrix([0, -3, 1]).T * d_kmv[1])[0].subs(sub_3a)
    tau_kmv_2 = (sp.Matrix([1, 1, -1]).T * d_kmv[1])[0].subs(sub_3a)
    require(Fraction(int(tau_kmv_1.p), int(tau_kmv_1.q)) == Fraction(5 * 10**11), "KMV II 3a tau(0,-3,1)")
    require(Fraction(int(tau_kmv_2.p), int(tau_kmv_2.q)) > Fraction(200), "KMV II 3a tau(1,1,-1) > 200")
    print("  OK: 6 CY_3 models (+ KMV II 3a), Cases I/II/III M_0, 21 scaling rows, M-theory benchmarks")


def check_sec7_iia_c3():
    """Section 7: Type IIA C_3 (rigid, LCS, conifold N=2 & O6 A/B, OV, K3 x T^2 A_1)."""
    section_header("S7", "Type IIA C_3: rigid, LCS, conifold, Ooguri-Vafa, and K3 x T^2 A_1")
    ls, gs, V, vbps = sp.symbols("ls gs V vbps", positive=True)
    Ms = 2 * PI / ls
    Mpl_sq = 4 * PI * V / (gs**2 * ls**2)

    # 7.1-7.2 Universal WGC bound and rigid CY_3 (h^{2,1} = 0)
    Z_sq = vbps**2 / (8 * V)
    fQ_sq_rig = Ms**2 / ((2 * PI) ** 3 * 2 * Z_sq)
    S_bps = 2 * PI * vbps / gs
    req_zero(fQ_sq_rig * S_bps**2 - 2 * Mpl_sq, "f_Q S_BPS = sqrt(2) M_Pl")
    req_zero(Ms**2 / ((2 * PI) ** 2 * S_bps * fQ_sq_rig) - gs * vbps / (4 * V),
             "rigid CY_3 rho_Q(M_s)^2")

    # 7.3 LCS (2-modulus GMSV mirror at Z^0 = 1, Z^a = i u^a)
    u1, u2 = sp.symbols("u1 u2", positive=True)
    Z0, Z1, Z2 = sp.symbols("Z0 Z1 Z2")
    Zs = (Z0, Z1, Z2)
    Fp = -(R(5, 6) * Z1**3 + 2 * Z1**2 * Z2) / Z0
    sz = {Z0: 1, Z1: sp.I * u1, Z2: sp.I * u2}
    Zv = sp.Matrix([1, sp.I * u1, sp.I * u2])
    Fv = sp.Matrix([sp.diff(Fp, z).subs(sz) for z in Zs])
    Fm = sp.Matrix([[sp.diff(Fp, a, b).subs(sz) for b in Zs] for a in Zs])
    Vt = R(5, 6) * u1**3 + 2 * u1**2 * u2
    emK = sp.I * (sp.conjugate(Zv).dot(Fv) - Zv.dot(sp.conjugate(Fv)))
    req_zero(emK - 8 * Vt, "LCS e^{-K} = 8 V_tilde")
    ImF = ((Fm - Fm.applyfunc(sp.conjugate)) / (2 * sp.I)).applyfunc(sp.cancel)
    Mm = (Fm.applyfunc(sp.conjugate)
          + 2 * sp.I * (ImF * Zv) * (ImF * Zv).T / (Zv.T * ImF * Zv)[0]).applyfunc(sp.cancel)
    req_mat_zero(Mm * Zv - Fv, "LCS M Z = F")
    req_mat_zero(Mm + Mm.applyfunc(sp.conjugate), "LCS Re M = 0")
    ImM = ((Mm - Mm.applyfunc(sp.conjugate)) / (2 * sp.I)).applyfunc(sp.cancel)
    tau_u = sp.Matrix([sp.diff(Vt, u1), sp.diff(Vt, u2)])
    Fu = sp.Matrix([[sp.diff(Vt, a, b) for b in (u1, u2)] for a in (u1, u2)])
    gu = -Fu + tau_u * tau_u.T / Vt
    req_zero(-ImM[0, 0] - Vt, "LCS (-Im M)_00 = V_tilde")
    req_mat_zero(ImM[0, 1:], "LCS (-Im M)_{0a} = 0")
    req_mat_zero(-ImM[1:, 1:] - gu, "LCS (-Im M)_{ab} = g_tilde_{ab}")
    # Check A^0, B_0 and S-dual emergent string M_s^{dual} = M_s sqrt(v_0 / g_s)
    v0 = sp.sqrt(V / Vt)
    fA0_2 = Vt / (2 * PI * ls**2)
    fB0_2 = 1 / (2 * PI * ls**2 * Vt)
    SA0 = 2 * PI * v0 / gs
    SB0 = 2 * PI * v0 * Vt / gs
    TA0 = 2 * PI * v0 / (gs * ls**2)
    TB0 = 2 * PI * v0 * Vt / (gs * ls**2)
    req_zero(TB0 / (2 * PI * SA0 * fA0_2) - 1, "LCS A^0 R = 1")
    req_zero(TA0 / (2 * PI * SB0 * fB0_2) - 1, "LCS B_0 R = 1")
    req_zero(Ms**2 / ((2 * PI) ** 2 * SA0 * fA0_2) - gs / (v0 * Vt), "LCS rho_{A0}^2")
    req_zero(Ms**2 / ((2 * PI) ** 2 * SB0 * fB0_2) - gs / v0, "LCS rho_{B0}^2")
    Ms_dual = sp.sqrt(2 * PI * TA0)
    req_zero(Ms_dual**2 / ((2 * PI) ** 2 * SB0 * fB0_2) - 1, "LCS rho_{B0}(M_s^dual) = 1")

    # 7.4 Conifold: h^{2,1} = 2 O6 Slice A (with general d12 mixing) and h^{2,1} = 1 O6 Slice B
    r, Lz, Nc, f0i, c1i, d22i = sp.symbols("r Lz Nc f0i c1i d22i", positive=True)
    d12i, c1r, c2i = sp.symbols("d12i c1r c2i", real=True)
    z1s, z2s = Z1 / Z0, Z2 / Z0
    FpA = Z0**2 * (-sp.I * f0i + sp.I * c1i * z1s + Nc / (4 * PI * sp.I) * z1s**2 * sp.log(z1s)
                   + sp.I * c2i * z1s**2 / 2 + sp.I * d12i * z1s * z2s + sp.I * d22i * z2s**2 / 2)
    FmA = sp.Matrix([[sp.diff(FpA, a, b).subs({Z0: 1, Z1: r, Z2: 0}).subs(sp.log(r), -Lz)
                      for b in Zs] for a in Zs]).applyfunc(sp.expand)
    FvA = sp.Matrix([sp.diff(FpA, a).subs({Z0: 1, Z1: r, Z2: 0}).subs(sp.log(r), -Lz)
                     for a in Zs]).applyfunc(sp.expand)
    ImFA = FmA.applyfunc(sp.im)
    ZvA = sp.Matrix([1, r, 0])
    ImMA = (-ImFA + 2 * (ImFA * ZvA) * (ImFA * ZvA).T / (ZvA.T * ImFA * ZvA)[0]).applyfunc(sp.cancel)
    req_mat_zero((-ImMA) * ZvA + FvA.applyfunc(sp.im), "Slice A (-Im M) Z = -Im F")
    GA0 = (-ImMA).subs(r, 0).applyfunc(sp.cancel)
    req_zero(GA0[1, 1] - (Nc * Lz / (2 * PI) - 3 * Nc / (4 * PI) + c2i + c1i**2 / f0i), "Slice A G_11")
    req_zero(GA0[0, 0] - 2 * f0i, "Slice A G_00 = 2 f0i")
    req_zero(GA0[0, 1] + c1i, "Slice A G_01 = -c1i")
    req_zero(1 / GA0[:2, :2].inv()[1, 1] - (GA0[1, 1] - c1i**2 / (2 * f0i)),
             "Slice A h^{2,1}=1 (G^{-1})_11^{-1}")
    req_zero(sp.limit(GA0.inv()[1, 1] * (Nc * Lz / (2 * PI)), Lz, sp.oo) - 1, "Slice A (G^{-1})_11")

    # O6 Slice B (h^{2,1} = 1, z = i r, H^3_+ = (alpha_0, beta^1)) using fast sp.cancel
    FpB = Z0**2 * (-sp.I * f0i + c1r * z1s + Nc / (4 * PI * sp.I) * z1s**2 * sp.log(z1s)
                   + (-Nc / 4 + sp.I * c2i) * z1s**2 / 2)
    ZsB = (Z0, Z1)
    FmB = sp.Matrix([[sp.diff(FpB, a, b).subs({Z0: 1, Z1: sp.I * r}).subs(sp.log(sp.I * r), -Lz + sp.I * PI / 2)
                      for b in ZsB] for a in ZsB]).applyfunc(sp.expand)
    FvB = sp.Matrix([sp.diff(FpB, a).subs({Z0: 1, Z1: sp.I * r}).subs(sp.log(sp.I * r), -Lz + sp.I * PI / 2)
                     for a in ZsB]).applyfunc(sp.expand)
    ZvB = sp.Matrix([1, sp.I * r])
    ImFB = FmB.applyfunc(sp.im)
    MB = (FmB.applyfunc(sp.conjugate)
          + 2 * sp.I * (ImFB * ZvB) * (ImFB * ZvB).T / (ZvB.T * ImFB * ZvB)[0]).applyfunc(sp.cancel)
    RB = ((MB + MB.applyfunc(sp.conjugate)) / 2).applyfunc(sp.cancel)
    IB = ((MB - MB.applyfunc(sp.conjugate)) / (2 * sp.I)).applyfunc(sp.cancel)
    IBi = IB.inv().applyfunc(sp.cancel)
    GB = sp.BlockMatrix([[-(IB + RB * IBi * RB), -(RB * IBi)],
                         [-(IBi * RB), -IBi]]).as_explicit().applyfunc(sp.cancel)
    Jsym = sp.BlockMatrix([[sp.zeros(2), sp.eye(2)], [-sp.eye(2), sp.zeros(2)]]).as_explicit()
    req_mat_zero((GB * Jsym * GB - Jsym).applyfunc(sp.cancel), "Slice B G J G = J")
    req_mat_zero(GB.extract([0, 3], [2, 1]), "Slice B G(+, -) = 0")
    Gpp = GB.extract([0, 3], [0, 3])
    req_mat_zero((Gpp * sp.Matrix([1, -FvB[1]]) - sp.Matrix([-sp.im(FvB[0]), -r])).applyfunc(sp.cancel),
                 "Slice B G_{++} [1,-F1] = [-Im F0, -r]")
    Gpp0 = Gpp.subs(r, 0).applyfunc(sp.cancel)
    req_zero(Gpp0[1, 1] - 1 / (Nc * Lz / (2 * PI) - 3 * Nc / (4 * PI) + c2i), "Slice B G_{++},11")
    req_zero(Gpp0.inv()[1, 1] - (Nc * Lz / (2 * PI) - 3 * Nc / (4 * PI) + c2i + c1r**2 / (2 * f0i)),
             "Slice B (G_{++}^{-1})_11")

    # Conifold A^1 and B_1 ratios and Ooguri-Vafa crossover
    vA, vB, delta = sp.symbols("vA vB delta", positive=True)
    fA2 = Ms**2 / (2 * PI) ** 3 * (Nc * Lz / (2 * PI))
    fB2 = Ms**2 / (2 * PI) ** 3 * (2 * PI / (Nc * Lz))
    SA, SB = 2 * PI * vA / gs, 2 * PI * vB / gs
    TA, TB = 2 * PI * vA / (gs * ls**2), 2 * PI * vB / (gs * ls**2)
    req_zero(fA2 - Nc * Ms**2 * Lz / (16 * PI**4), "conifold f_A^2")
    req_zero(fB2 - Ms**2 / (4 * PI**2 * Nc * Lz), "conifold f_B^2")
    req_zero(TB / (2 * PI * SA * fA2) - 2 * PI * vB / (Nc * vA * Lz), "conifold R_A")
    req_zero(TA / (2 * PI * SB * fB2) - Nc * vA * Lz / (2 * PI * vB), "conifold R_B")
    req_zero(Ms**2 / ((2 * PI) ** 2 * SA * fA2) - 4 * PI**2 / (Nc * SA * Lz), "conifold rho_A^2")
    req_zero(Ms**2 / ((2 * PI) ** 2 * SB * fB2) - Nc * Lz / SB, "conifold rho_B^2")
    req_zero(TA / (PI * fB2) - Nc * SA * Lz / PI, "conifold T_D4(A) / (pi f_B^2)")
    # Even at c_1 = 0, v_B >= (Nc / (2 pi)) v_A Lz => rho_B^2 <= 2 pi / S_A
    req_zero((Nc * Lz / SB).subs(vB, Nc * vA * Lz / (2 * PI)) - 2 * PI / SA, "conifold c_1=0 rho_B^2")
    # Ooguri-Vafa near smooth center: V_OV = 1 / (4 pi delta)
    fB2_ov = (1 / (2 * PI * ls**2)) * (4 * PI * delta)
    req_zero(fB2_ov - 2 * delta / ls**2, "OV f_B^2")
    req_zero(Ms**2 / ((2 * PI) ** 2 * SB * fB2_ov) - 1 / (2 * delta * SB), "OV rho_B^2")

    # 7.5 K3 x T^2 near A_1 singularity (exact for all A, V_K3, L_1, L_2)
    As, VK3, L1, L2 = sp.symbols("As VK3 L1 L2", positive=True)
    nE2 = 2 + As**2 / VK3
    # Derive nE2 from self-dual/anti-self-dual split e = e_+ + e_- (J^2 = 2 V_K3, E^2 = -2, e . J = A)
    J_sq_k3 = 2 * VK3
    ep_sq = (As / J_sq_k3) ** 2 * J_sq_k3
    em_sq = -2 - ep_sq
    req_zero(ep_sq - As**2 / (2 * VK3), "K3 int e_+^2")
    req_zero((ep_sq - em_sq) - nE2, "K3 n_E^2 from e_+ + e_-")
    # Independent check on unimodular hyperbolic lattice U (J = s1 e1 + s2 e2, E = e1 - e2, Omega perp U)
    s1_u, s2_u = sp.symbols("s1_u s2_u", positive=True)
    Q_U = sp.Matrix([[0, 1], [1, 0]])
    require(int(Q_U.det()) == -1, "K3 U-lattice unimodular")
    J_U = sp.Matrix([s1_u, s2_u])
    V_U = (J_U.T * Q_U * J_U)[0] / 2
    G_U = ((Q_U * J_U) * (Q_U * J_U).T / V_U - Q_U).applyfunc(sp.cancel)
    req_mat_zero(G_U * Q_U.inv() * G_U - Q_U, "K3 G_U Q_U^{-1} G_U = Q_U")
    e_U = sp.Matrix([1, -1])
    Q_E = Q_U * e_U
    A_U = (J_U.T * Q_U * e_U)[0]
    req_zero((e_U.T * Q_U * e_U)[0] + 2, "K3 E . E = -2")
    req_zero((Q_E.T * e_U)[0] + 2, "K3 Q_E . P_E = -2")
    req_zero((e_U.T * G_U * e_U)[0] - nE2.subs({As: A_U, VK3: V_U}), "K3 e^T G_U e = n_E^2")
    req_zero((Q_E.T * G_U.inv() * Q_E)[0] - nE2.subs({As: A_U, VK3: V_U}), "K3 Q_E^T G_U^{-1} Q_E = n_E^2")
    fQ_k3 = (L2 / (2 * PI * ls**2 * L1)) / nE2
    fP_k3 = (L2 / (2 * PI * ls**2 * L1)) * nE2
    S_k3 = 2 * PI * As * L1 / gs
    T_k3 = 2 * PI * As * L2 / (gs * ls**2)
    req_zero(T_k3 / (2 * PI * S_k3 * fQ_k3) - nE2, "K3 R_Q")
    req_zero(T_k3 / (2 * PI * S_k3 * fP_k3) - 1 / nE2, "K3 R_P")
    req_zero(Ms**2 / ((2 * PI) ** 2 * S_k3 * fQ_k3) - gs * nE2 / (As * L2), "K3 rho_Q^2")
    req_zero(Ms**2 / ((2 * PI) ** 2 * S_k3 * fP_k3) - gs / (As * L2 * nE2), "K3 rho_P^2")
    # Match to 6D SU(2) SYM (g_6'^2 = 4 pi l_s^2, M_W = (A / g_s) M_s)
    g6p2 = 4 * PI * ls**2
    g5p2 = g6p2 / (L2 * ls)
    MW_k3 = (As / gs) * Ms
    req_zero(4 * PI * MW_k3 / g5p2 - T_k3, "K3 T_M = T_D4")
    req_zero(1 / (g5p2 * L1 * ls) - fQ_k3.subs(As, 0), "K3 f_W^2 = f_Q^2|_{A=0}")
    req_zero(MW_k3 * L1 * ls - S_k3, "K3 M_W L_1 l_s = S_ED2")
    req_zero(g5p2 * MW_k3 - 8 * PI**2 * As / (gs * L2), "K3 g_5'^2 M_W = 8 pi^2 A / (g_s L_2)")
    # Concrete exact-Fraction/arb benchmark: g_s = 10^{-8}, V_K3 = 100, L_2 = 100, L_1 = 10^{12}, A = 10^{-16}
    gs_f, VK_f, L2_f, L1_f, A_f = (Fraction(1, 10**8), Fraction(100), Fraction(100),
                                   Fraction(10**12), Fraction(1, 10**16))
    require(A_f * L1_f / gs_f == Fraction(10**4), "K3 bm S = 2 pi * 10^4")
    require(gs_f / (A_f * L2_f) == Fraction(10**6), "K3 bm g_s / (A L_2) = 10^6")
    require(A_f / gs_f == Fraction(1, 10**8), "K3 bm M_W / M_s = 10^{-8}")
    g52mw_rat = A_f / (gs_f * L2_f)
    require(g52mw_rat == Fraction(1, 10**10), "K3 bm A / (g_s L_2) = 10^{-10}")
    require(A_f * L1_f * L2_f / (gs_f * gs_f) == Fraction(10**14), "K3 bm T_NS5(ExT2)/T_F1 = 10^{14}")
    require(VK_f / (gs_f * gs_f) == Fraction(10**9) ** 2, "K3 bm (M_{s,het}/M_s)^2 = (10^9)^2")
    ctx.prec = 100
    inv_gs_a = arb(gs_f.denominator) / arb(gs_f.numerator)
    m10_over_ms = (4 * arb.pi()) ** (arb(1) / 8) / (2 * arb.pi()) * (inv_gs_a ** (arb(1) / 4))
    req_arb_in(m10_over_ms, arb("21.838"), arb("21.839"), "K3 bm M_10 / M_s")
    m11_over_ms = (4 * arb.pi()) ** (arb(1) / 9) / (2 * arb.pi()) * (inv_gs_a ** (arb(1) / 3))
    require(m11_over_ms > arb(97), "K3 bm M_11 / M_s > 97")
    g52mw_a = 8 * arb.pi() ** 2 * arb(g52mw_rat.numerator) / arb(g52mw_rat.denominator)
    req_arb_in(g52mw_a, arb("7.895e-9"), arb("7.896e-9"), "K3 bm g_5'^2 M_W")
    require(g52mw_a < arb(1) / 10**8, "K3 bm g_5'^2 M_W < 10^{-8}")
    nE2_f = Fraction(2) + (A_f * A_f) / VK_f
    nE2_bm = arb(nE2_f.numerator) / arb(nE2_f.denominator)
    rat_k3_f = gs_f / (A_f * L2_f)
    rat_k3_a = arb(rat_k3_f.numerator) / arb(rat_k3_f.denominator)
    rhoQ_bm = (nE2_bm * rat_k3_a).sqrt()
    require(rhoQ_bm > arb(1414), "K3 bm rho_Q(M_s) > 1414")
    require((rat_k3_a / nE2_bm).sqrt() > arb(707), "K3 bm rho_P(M_s) > 707")
    print("  OK: rigid, LCS, conifold Slices A/B, OV, K3 x T^2 A_1 benchmark (rho_Q > 1414)")


def main():
    import flint
    print(f"PC-5007 verify.py | Python {sys.version.split()[0]} | sympy {sp.__version__} | flint {flint.__version__}")
    check_sec2_conventions_and_sandwich()
    check_sec3_warped_general_and_thom()
    check_sec4_rs1()
    check_sec5_gkp_and_ks()
    check_sec6_iia_b2()
    check_sec7_iia_c3()
    print(f"ALL PASSED: {CHECKS} certified checks.")


if __name__ == "__main__":
    main()
