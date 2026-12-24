#!/usr/bin/env python3
"""Standalone offline exact symbolic verifier for PC-5378.

Verifies the algebraic, spinorial, differential-form, Carleman, polynomial,
and linearized five-dimensional supergravity identities used in proof.md.
Uses only the Python standard library (itertools, sys) and SymPy, with exact
integer, rational, and symbolic inputs (no user-level floating-point calls
or floating-point literals; SymPy internal routines are not audited here).
"""

import itertools
import sys
import sympy as sp

CHECK_COUNT = 0
R = sp.Rational
I = sp.I
ZERO4 = sp.zeros(4, 4)
ZERO41 = sp.zeros(4, 1)
I2 = sp.eye(2)
Z2 = sp.zeros(2, 2)
I4 = sp.eye(4)
S2 = sp.sqrt(2)

EPS3 = {
    (i, j, k): int(sp.LeviCivita(i, j, k))
    for i in range(3)
    for j in range(3)
    for k in range(3)
}

ETA = sp.Matrix([
    [0, 1, 0, 0, 0],
    [1, 0, 0, 0, 0],
    [0, 0, 1, 0, 0],
    [0, 0, 0, 1, 0],
    [0, 0, 0, 0, 1],
])

SIG = [
    sp.Matrix([[0, 1], [1, 0]]),
    sp.Matrix([[0, -I], [I, 0]]),
    sp.Matrix([[1, 0], [0, -1]]),
]

GP = sp.BlockMatrix([[Z2, Z2], [S2 * I2, Z2]]).as_explicit()
GM = sp.BlockMatrix([[Z2, S2 * I2], [Z2, Z2]]).as_explicit()
GI = [sp.BlockMatrix([[sg, Z2], [Z2, -sg]]).as_explicit() for sg in SIG]
GAM = [GP, GM] + GI
GAMU = [sum((ETA[a, b] * GAM[b] for b in range(5)), ZERO4) for a in range(5)]
BMAT = (GP - GM).H
CMAT = I * GI[1]


def require(cond, msg):
    """Strict boolean check (raises RuntimeError even under python -O)."""
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def gam2(a, b):
    return R(1, 2) * (GAM[a] * GAM[b] - GAM[b] * GAM[a])


def gam2u(a, b):
    return R(1, 2) * (GAMU[a] * GAMU[b] - GAMU[b] * GAMU[a])


def gam3(a, b, c):
    return R(1, 6) * (
        GAM[a] * GAM[b] * GAM[c] - GAM[a] * GAM[c] * GAM[b]
        + GAM[b] * GAM[c] * GAM[a] - GAM[b] * GAM[a] * GAM[c]
        + GAM[c] * GAM[a] * GAM[b] - GAM[c] * GAM[b] * GAM[a]
    )


def dot3(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def cross3(u, v):
    return [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]


def build_flux_kernel():
    """Return K[(a, b, c)] = (i/8) (Gamma_a^{bc} - 4 delta_a^b Gamma^c)."""
    kern = {}
    for a in range(5):
        for b in range(5):
            for c in range(5):
                if b == c:
                    continue
                mat = ZERO4
                for d in range(5):
                    if ETA[b, d] == 0:
                        continue
                    for e in range(5):
                        if ETA[c, e] == 0:
                            continue
                        mat = mat + ETA[b, d] * ETA[c, e] * gam3(a, d, e)
                if a == b:
                    mat = mat - 4 * GAMU[c]
                kern[(a, b, c)] = sp.expand(I * R(1, 8) * mat)
    return kern


def flux_term(kern, a, fmat):
    res = ZERO4
    for b in range(5):
        for c in range(b + 1, 5):
            val = fmat[b, c]
            if val != 0:
                res = res + val * (kern[(a, b, c)] - kern[(a, c, b)])
    return sp.expand(res)


def section1_clifford_and_gnc(kern):
    print("=== Section 1: 5D Clifford algebra, KSE bilinears, GNC, and KL (32)-(33) ===")
    # 1.1 Clifford algebra, chirality, charge conjugation, Hermiticity
    for a in range(5):
        for b in range(5):
            require(
                sp.expand(GAM[a] * GAM[b] + GAM[b] * GAM[a] - 2 * ETA[a, b] * I4) == ZERO4,
                f"Clifford ({a},{b})",
            )
        require(sp.expand(CMAT * GAM[a].conjugate() + GAM[a] * CMAT) == ZERO4, f"C Gamma_{a}")
        require(sp.expand(BMAT * GAM[a] - (BMAT * GAM[a]).H) == ZERO4, f"B Gamma_{a} Herm")
    require(sp.expand(gam2(0, 1) * GAM[2] * GAM[3] * GAM[4] + I * I4) == ZERO4, "Gamma_{+-123}")
    require(sp.expand((I * BMAT) - (I * BMAT).H) == ZERO4, "iB Herm")
    require(sp.expand(CMAT * CMAT.conjugate() + I4) == ZERO4, "C C* = -I")
    for a in range(5):
        for b in range(a + 1, 5):
            m1 = BMAT * gam2(a, b)
            mc = CMAT.H * BMAT * gam2(a, b)
            require(sp.expand(m1 - m1.H) == ZERO4, f"B Gamma_{a}{b} Herm")
            require(sp.expand(mc - mc.T) == ZERO4, f"C^H B Gamma_{a}{b} sym")
            require(sp.expand(gam2(a, b).H * BMAT + BMAT * gam2(a, b)) == ZERO4, f"Spin inv B ({a},{b})")
            require(sp.expand(gam2(a, b).T * CMAT.H * BMAT + CMAT.H * BMAT * gam2(a, b)) == ZERO4,
                    f"Spin inv C^H B ({a},{b})")

    # 1.2 General 5D KSE (3.5)-(3.6): charge conjugation flips chi -> -chi,
    #     and all bilinear differential identities hold for arbitrary F, A, Phi.
    a_sym = sp.symbols("A0:5", real=True)
    phi_k = sp.Symbol("PhiK", real=True)
    fgen = sp.zeros(5, 5)
    for a in range(5):
        for b in range(a + 1, 5):
            s = sp.Symbol(f"F{a}{b}", real=True)
            fgen[a, b] = s
            fgen[b, a] = -s
    m_op = [
        sp.expand(flux_term(kern, a, fgen) - I * R(1, 2) * a_sym[a] * I4 + R(1, 2) * phi_k * GAM[a])
        for a in range(5)
    ]
    m_op_neg = [
        sp.expand(flux_term(kern, a, fgen) + I * R(1, 2) * a_sym[a] * I4 - R(1, 2) * phi_k * GAM[a])
        for a in range(5)
    ]
    for a in range(5):
        require(sp.expand(CMAT * m_op[a].conjugate() - m_op_neg[a] * CMAT) == ZERO4, f"CC D_{a}")
    for a in range(5):
        for b in range(a + 1, 5):
            require(
                sp.expand(CMAT * gam2u(a, b).conjugate() - gam2u(a, b) * CMAT) == ZERO4,
                f"CC spin ({a},{b})",
            )

    v_op = [-R(1, 2) * BMAT * GAM[a] for a in range(5)]
    f_op = R(1, 2) * I * BMAT
    j1_op = [[R(1, 2) * BMAT * gam2(a, b) for b in range(5)] for a in range(5)]
    jc_op = [[sp.expand(R(1, 2) * CMAT.H * BMAT * gam2(a, b)) for b in range(5)] for a in range(5)]

    # Killing equation (15 components) and df = -i_V F (5 components)
    for a in range(5):
        dfa = -(m_op[a].H * f_op + f_op * m_op[a])
        ivfa = sum((ETA[b, c] * v_op[c] * fgen[b, a] for b in range(5) for c in range(5)), ZERO4)
        require(sp.expand(dfa + ivfa) == ZERO4, f"df = -i_V F ({a})")
        for b in range(a, 5):
            sym_ab = (
                m_op[a].H * v_op[b] + v_op[b] * m_op[a]
                + m_op[b].H * v_op[a] + v_op[a] * m_op[b]
            )
            require(sp.expand(sym_ab) == ZERO4, f"Killing ({a},{b})")

    # dV = -2 f F + *_{5,K}(F ^ V) - 2 PhiK J^1 (all 10 components)
    for a, b in itertools.combinations(range(5), 2):
        dv = -(m_op[a].H * v_op[b] + v_op[b] * m_op[a]) + (m_op[b].H * v_op[a] + v_op[a] * m_op[b])
        sfv = ZERO4
        for c, d, e in itertools.permutations(range(5), 3):
            lv = int(sp.LeviCivita(a, b, c, d, e))
            if lv == 0:
                continue
            fcd = sum(ETA[c, p] * ETA[d, q] * fgen[p, q] for p in range(5) for q in range(5))
            ve = sum((ETA[e, p] * v_op[p] for p in range(5)), ZERO4)
            sfv = sfv + R(1, 2) * lv * fcd * ve
        rhs = -2 * f_op * fgen[a, b] + sfv - 2 * phi_k * j1_op[a][b]
        require(sp.expand(dv - rhs) == ZERO4, f"dV ({a},{b})")

    # dJ^1 = 0 and dJ_c = i (A ^ J_c - 3 PhiK *_{5,K} J_c) (all 10 components each)
    for a, b, c in itertools.combinations(range(5), 3):
        dj1 = ZERO4
        djc = ZERO4
        awj = ZERO4
        for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
            dj1 = dj1 - (m_op[x].H * j1_op[y][z] + j1_op[y][z] * m_op[x])
            djc = djc - (m_op[x].T * jc_op[y][z] + jc_op[y][z] * m_op[x])
            awj = awj + a_sym[x] * jc_op[y][z]
        require(sp.expand(dj1) == ZERO4, f"dJ1 ({a},{b},{c})")
        sjc = ZERO4
        for d, e in itertools.combinations(range(5), 2):
            lv = int(sp.LeviCivita(a, b, c, d, e))
            if lv == 0:
                continue
            for p in range(5):
                if ETA[d, p] == 0:
                    continue
                for q in range(5):
                    if ETA[e, q] == 0:
                        continue
                    sjc = sjc + lv * ETA[d, p] * ETA[e, q] * jc_op[p][q]
        diff = djc - I * (awj - 3 * phi_k * sjc)
        require(sp.expand(diff + diff.T) == ZERO4, f"dJc ({a},{b},{c})")

    # Dilatino KSE (3.6): CC flip, L_V X^I = 0, and i_V G^I + f dX^I = 0 (all 5)
    ggen = sp.zeros(5, 5)
    for a in range(5):
        for b in range(a + 1, 5):
            s = sp.Symbol(f"G{a}{b}", real=True)
            ggen[a, b] = s
            ggen[b, a] = -s
    dx = sp.symbols("dX0:5", real=True)
    ci = sp.Symbol("cI", real=True)
    aop = (
        sum((ggen[a, b] * gam2u(a, b) for a in range(5) for b in range(5)), ZERO4)
        + 2 * I * sum((dx[a] * GAMU[a] for a in range(5)), ZERO4)
        - 6 * I * ci * I4
    )
    aop_neg = aop.subs(ci, -ci)
    require(sp.expand(CMAT * aop.conjugate() - aop_neg * CMAT) == ZERO4, "CC A^I")
    vdx = sum((dx[a] * ETA[a, b] * v_op[b] for a in range(5) for b in range(5)), ZERO4)
    require(sp.expand((I * BMAT * aop + (I * BMAT * aop).H) - 8 * vdx) == ZERO4, "L_V X^I = 0")
    for c in range(5):
        hc = BMAT * GAM[c] * aop + (BMAT * GAM[c] * aop).H
        ivgc = sum((ETA[b, d] * v_op[d] * ggen[b, c] for b in range(5) for d in range(5)), ZERO4)
        require(sp.expand(hc - 8 * (ivgc + dx[c] * f_op)) == ZERO4, f"i_V G + f dX ({c})")
    print("[PASS] 1.1-1.2 Clifford algebra, CC symmetry, and all 5D bilinear identities")

    # 1.3 GNC spinor characterization (all f in R) and J^m = (dr + r h) ^ Z^m + f *_{3,K} Z^m
    a1, a2, b1, b2, c1, c2, d1, d2, f = sp.symbols("a1 a2 b1 b2 c1 c2 d1 d2 f", real=True)
    cp = sp.Matrix([a1 + I * a2, b1 + I * b2])
    cm = sp.Matrix([c1 + I * c2, d1 + I * d2])
    cp_perp = sp.Matrix([-sp.conjugate(cp[1]), sp.conjugate(cp[0])])
    eps = sp.Matrix([cm[0], cm[1], cp[0], cp[1]])
    require(sp.expand((eps.H * CMAT * eps.conjugate())[0]) == 0, "<eps, C eps*> = 0")
    vp = sp.expand((eps.H * v_op[0] * eps)[0])
    vm = sp.expand((eps.H * v_op[1] * eps)[0])
    vi = [sp.expand((eps.H * v_op[2 + i] * eps)[0]) for i in range(3)]
    fv_e = sp.expand((eps.H * f_op * eps)[0])
    require(sp.expand(vp + (cm.H * cm)[0]) == 0, "V_+ = -|chi_-|^2")
    require(sp.expand(vm - (cp.H * cp)[0]) == 0, "V_- = |chi_+|^2")
    require(sp.expand(fv_e + S2 * sp.im((cm.H * cp)[0])) == 0, "f = -sqrt(2) Im(chi_-^H chi_+)")
    m22 = cp * cm.H + cm * cp.H
    for i in range(3):
        require(sp.expand((m22 * SIG[i]).trace() - S2 * vi[i]) == 0, f"Tr(M sig_{i})")
    ov = (cm.H * cp_perp)[0]
    require(sp.expand(m22.det() + ov * sp.conjugate(ov)) == 0, "det(M) = -|chi_-^H chi_+_perp|^2")
    require(sp.expand(2 * vp * vm + dot3(vi, vi) + fv_e**2) == 0, "V^2 = -f^2")

    norm_cp = a1**2 + a2**2 + b1**2 + b2**2
    eps_gnc = sp.Matrix([I * f * cp[0] / S2, I * f * cp[1] / S2, cp[0], cp[1]])
    require(sp.expand((eps_gnc.H * f_op * eps_gnc)[0] - f * norm_cp) == 0, "GNC f")
    require(sp.expand((eps_gnc.H * v_op[0] * eps_gnc)[0] + R(1, 2) * f**2 * norm_cp) == 0, "GNC V_+")
    require(sp.expand((eps_gnc.H * v_op[1] * eps_gnc)[0] - norm_cp) == 0, "GNC V_-")
    for i in range(3):
        require(sp.expand((eps_gnc.H * v_op[2 + i] * eps_gnc)[0]) == 0, f"GNC V_{i}")
    j1 = [[sp.expand((eps_gnc.H * j1_op[a][b] * eps_gnc)[0]) for b in range(5)] for a in range(5)]
    jc = [[sp.expand((eps_gnc.T * jc_op[a][b] * eps_gnc)[0]) for b in range(5)] for a in range(5)]
    js = [j1, [[sp.re(jc[a][b]) for b in range(5)] for a in range(5)],
          [[sp.im(jc[a][b]) for b in range(5)] for a in range(5)]]
    zs = [[js[m][1][2 + i] for i in range(3)] for m in range(3)]
    for i in range(3):
        require(sp.expand(zs[0][i] - (cp.H * SIG[i] * cp)[0]) == 0, f"Z^1 = -Z_K ({i})")
    for m in range(3):
        for n in range(3):
            target = norm_cp**2 if m == n else 0
            require(sp.expand(dot3(zs[m], zs[n]) - target) == 0, f"Z ortho ({m},{n})")
        require(js[m][0][1] == 0, f"J^{m}_{{+-}} = 0")
        for i in range(3):
            require(sp.expand(js[m][0][2 + i] - R(1, 2) * f**2 * zs[m][i]) == 0, f"J^{m}_{{+{i}}}")
            for j in range(3):
                sz = sum(EPS3[(i, j, k)] * zs[m][k] for k in range(3))
                require(sp.expand(js[m][2 + i][2 + j] - f * sz) == 0, f"J^{m}_{{{i}{j}}}")
    require(sp.expand(sp.Matrix(zs).det() - norm_cp**3) == 0, "det(Z) = +1")

    # 1.4 Bulk GNC Koszul spin connection at r = 0, Theta_pm, Psi_i^{(pm)}, and r = 0 KSE restriction
    h = list(sp.symbols("h1 h2 h3", real=True))
    fv = list(sp.symbols("f1 f2 f3", real=True))
    qv = list(sp.symbols("q1 q2 q3", real=True))
    alpha = sp.Symbol("alpha", real=True)
    # Anholonomy C^d_{bc} at r = 0: de^+ = 0, de^- = e^- ^ h, de^i = e^- ^ (N^i_j e^j) + (1/2) c^i_{jk} e^j ^ e^k
    cu = [[[sp.Integer(0)] * 5 for _ in range(5)] for _ in range(5)]
    for i in range(3):
        cu[1][1][2 + i] = h[i]
        cu[1][2 + i][1] = -h[i]
        for j in range(3):
            nij = sp.Symbol(f"N{i}{j}", real=True)
            cu[2 + i][1][2 + j] = nij
            cu[2 + i][2 + j][1] = -nij
            for k in range(j + 1, 3):
                cijk = sp.Symbol(f"c{i}{j}{k}", real=True)
                cu[2 + i][2 + j][2 + k] = cijk
                cu[2 + i][2 + k][2 + j] = -cijk

    def cl(a, b, c):
        return sum(ETA[a, d] * cu[d][b][c] for d in range(5) if ETA[a, d] != 0)

    def om_r0(a, b, c):
        return R(1, 2) * (cl(c, a, b) - cl(b, a, c) - cl(a, b, c))

    for i in range(3):
        require(om_r0(2 + i, 0, 1) == R(1, 2) * h[i], f"Om_{i},+-")
        require(om_r0(1, 0, 2 + i) == -R(1, 2) * h[i], f"Om_-,+{i}")
        require(om_r0(0, 1, 2 + i) == -R(1, 2) * h[i], f"Om_+,-{i}")
        for j in range(3):
            require(om_r0(2 + i, 0, 2 + j) == 0, f"Om_{i},+{j}")
            for k in range(3):
                require(
                    not any(om_r0(2 + i, 2 + j, 2 + k).has(cu[2 + p][1][2 + q])
                            for p in range(3) for q in range(3)),
                    f"Om_{i},{j}{k} intrinsic",
                )

    fnh = sp.zeros(5, 5)
    fnh[0, 1] = alpha
    fnh[1, 0] = -alpha
    for i in range(3):
        for j in range(3):
            fnh[2 + i, 2 + j] = sum(EPS3[(i, j, k)] * fv[k] for k in range(3))
    fbulk = fnh.copy()
    for i in range(3):
        fbulk[1, 2 + i] = qv[i]
        fbulk[2 + i, 1] = -qv[i]
    fgg = sum((fnh[2 + j, 2 + k] * gam2(2 + j, 2 + k) for j in range(3) for k in range(3)), ZERO4)
    hg = sum((h[i] * GI[i] for i in range(3)), ZERO4)
    th_p = R(1, 4) * hg - I * R(1, 8) * (fgg + 4 * alpha * I4) - R(1, 2) * phi_k * I4
    th_m = R(1, 4) * hg - I * R(1, 8) * (fgg - 4 * alpha * I4) - R(1, 2) * phi_k * I4
    p1, p2, m1, m2 = sp.symbols("p1 p2 m1 m2")
    ep = sp.Matrix([0, 0, p1, p2])
    em = sp.Matrix([m1, m2, 0, 0])
    sp_m = sum((R(1, 2) * (-R(1, 2) * h[i]) * gam2u(0, 2 + i) for i in range(3)), ZERO4)
    sp_p = sum((R(1, 2) * (-R(1, 2) * h[i]) * gam2u(1, 2 + i) for i in range(3)), ZERO4)
    require(sp.expand((GM * th_p + sp_m + flux_term(kern, 1, fnh) + R(1, 2) * phi_k * GM) * ep) == ZERO41, "Theta_+")
    require(sp.expand((GP * th_m + sp_p + flux_term(kern, 0, fnh) + R(1, 2) * phi_k * GP) * em) == ZERO41, "Theta_-")
    for i in range(3):
        sp_i = R(1, 2) * om_r0(2 + i, 0, 1) * gam2u(0, 1)
        sp_i_bulk = sp_i + sum((R(1, 2) * om_r0(2 + i, 1, 2 + j) * gam2u(1, 2 + j) for j in range(3)), ZERO4)
        op_nh = sp_i + flux_term(kern, 2 + i, fnh) + R(1, 2) * phi_k * GI[i]
        op_bk = sp_i_bulk + flux_term(kern, 2 + i, fbulk) + R(1, 2) * phi_k * GI[i]
        require(sp.expand((op_bk - op_nh) * ep) == ZERO41, f"bulk D_{i} at r=0")
        for sgn, vec in ((1, ep), (-1, em)):
            psi_i = (
                -sgn * R(1, 4) * h[i] * I4 - sgn * I * R(1, 4) * alpha * GI[i]
                + I * R(1, 8) * sum((fnh[2 + j, 2 + k] * gam3(2 + i, 2 + j, 2 + k)
                                     for j in range(3) for k in range(3)), ZERO4)
                - I * R(1, 2) * sum((fnh[2 + i, 2 + j] * GI[j] for j in range(3)), ZERO4)
                + R(1, 2) * phi_k * GI[i]
            )
            require(sp.expand((op_nh - psi_i) * vec) == ZERO41, f"Psi_{i} sgn={sgn}")
        require(gam2u(1, 2 + i) * ep == ZERO41, f"G^{{-{i}}} ep = 0")
    require(GAMU[1] * ep == ZERO41, "Gamma^- d_r X^I kills ep")

    # 1.5 Exact all-orders KL (32)-(33) and U(1)_R gauge invariance of T + 2 A_r Z^1
    # Check Hodge dual *_{5,KL} J^i in frame (e^+, e^-, Z^1, Z^2, Z^3) with eps_{+-123} = +1:
    r, dl, dlp, phi, ar = sp.symbols("r dl dlp Phi Ar", real=True)
    fs = r * dl
    for idx in range(3):
        jm = sp.zeros(5, 5)
        jm[1, 2 + idx] = 1
        jm[2 + idx, 1] = -1
        jm[0, 2 + idx] = R(1, 2) * fs**2
        jm[2 + idx, 0] = -R(1, 2) * fs**2
        for j in range(3):
            for k in range(3):
                jm[2 + j, 2 + k] = -fs * EPS3[(idx, j, k)]
        ju = ETA * jm * ETA
        # Expected: (-e^- + (1/2) f^2 e^+) ^ *_3 Z^i - f e^+ ^ e^- ^ Z^i
        for a, b, c in itertools.combinations(range(5), 3):
            st = sum(
                int(sp.LeviCivita(a, b, c, d, e)) * ju[d, e]
                for d, e in itertools.combinations(range(5), 2)
            )
            exp_v = sp.Integer(0)
            if (a, b) == (0, 1) and c == 2 + idx:
                exp_v = -fs
            elif a == 0 and b >= 2 and c >= 2:
                exp_v = R(1, 2) * fs**2 * EPS3[(idx, b - 2, c - 2)]
            elif a == 1 and b >= 2 and c >= 2:
                exp_v = -EPS3[(idx, b - 2, c - 2)]
            require(sp.expand(st - exp_v) == 0, f"*_5 J^{idx} ({a},{b},{c})")

    hp = list(sp.symbols("hp1 hp2 hp3", real=True))
    ddl = list(sp.symbols("dD1 dD2 dD3", real=True))
    dhh = list(sp.symbols("dh1 dh2 dh3", real=True))
    av = list(sp.symbols("a1 a2 a3", real=True))
    mmat = sp.Matrix([[sp.Symbol(f"M{i}{j}", real=True) for j in range(3)] for i in range(3)])
    eb = [[1 if i == j else 0 for j in range(3)] for i in range(3)]
    dz = []
    for i in range(3):
        dsz = [sp.Integer(0)] * 3
        for j in range(3):
            for k in range(3):
                lv = EPS3[(i, j, k)]
                if lv != 0:
                    wk = cross3([mmat[j, q] for q in range(3)], eb[k])
                    dsz = [dsz[q] + lv * wk[q] for q in range(3)]
        hz = cross3(h, eb[i])
        hpz = cross3(hp, eb[i])
        hdz = cross3(h, [mmat[i, q] for q in range(3)])
        val = [hz[q] - dl * eb[i][q] + r * (hpz[q] + hdz[q] - dlp * eb[i][q] - dl * dsz[q]) for q in range(3)]
        for j in range(3):
            lv = EPS3[(0, i, j)]
            if lv != 0:
                az = cross3(av, eb[j])
                hzj = cross3(h, eb[j])
                val = [val[q] + lv * (phi * eb[j][q] + az[q] - r * ar * (hzj[q] - dl * eb[j][q])) for q in range(3)]
        dz.append([sp.expand(x) for x in val])
    tvec = [sum(EPS3[(i, j, k)] * mmat[k, j] for j in range(3) for k in range(3)) for i in range(3)]
    hhp = cross3(h, hp)
    for i in range(3):
        dstar_i = sum(EPS3[(i, j, k)] * dot3(eb[k], dz[j]) for j in range(3) for k in range(3))
        lhs_i = dot3(eb[i], dhh) - dot3(h, dz[i]) - dot3(ddl, eb[i]) - dl * dstar_i
        rhs_i = sp.Integer(0)
        for j in range(3):
            lv = EPS3[(0, i, j)]
            if lv != 0:
                hzj = cross3(h, eb[j])
                rhs_i = rhs_i + lv * (dot3(av, [hzj[q] - dl * eb[j][q] for q in range(3)]) - phi * dot3(h, eb[j]))
        kl33_i = dhh[i] - r * hhp[i] - (
            ddl[i] - r * dlp * h[i]
            + dl * (h[i] + 2 * r * hp[i] + 2 * phi * eb[0][i] + r * dl * (tvec[i] + 2 * ar * eb[0][i]))
        )
        require(sp.expand((lhs_i - rhs_i) - kl33_i) == 0, f"KL (33) comp {i}")

    # Gauge invariance under A -> A + d(Lam), Z^2 + i Z^3 -> e^{-i Lam}(Z^2 + i Z^3)
    cl_, sl_, lp = sp.symbols("cL sL Lp", real=True)
    rot = sp.Matrix([[1, 0, 0], [0, cl_, sl_], [0, -sl_, cl_]])
    rotp = sp.Matrix([[0, 0, 0], [0, -sl_ * lp, cl_ * lp], [0, -cl_ * lp, -sl_ * lp]])
    mp = sp.expand((rotp + rot * mmat) * rot.T)
    tp = [sum(EPS3[(i, j, k)] * mp[k, j] for j in range(3) for k in range(3)) for i in range(3)]
    tdiff = sp.expand(rot.T * sp.Matrix(tp) + sp.Matrix([2 * (ar + lp), 0, 0])
                      - sp.Matrix([tvec[0] + 2 * ar, tvec[1], tvec[2]]))
    for i in range(3):
        p = sp.Poly(tdiff[i], cl_)
        red = sp.expand(sum(cf * (cl_ if d % 2 else 1) * (1 - sl_**2)**(d // 2) for (d,), cf in p.terms()))
        require(red == 0, f"gauge inv T+2Ar Z^1 ({i})")
    print("[PASS] 1.3-1.5 GNC spinor (all f in R), r=0 KSE restriction, KL (32)-(33), gauge invariance")


def section2_theorem1():
    print("=== Section 2: Theorem 1 (NHG classification without rotational symmetry) ===")
    h = list(sp.symbols("h1 h2 h3", real=True))
    fv = list(sp.symbols("f1 f2 f3", real=True))
    av = list(sp.symbols("A1 A2 A3", real=True))
    alpha, phi_k = sp.symbols("alpha PhiK", real=True)
    ft = [[sum(EPS3[(i, j, k)] * fv[k] for k in range(3)) for j in range(3)] for i in range(3)]
    fgg = sum((ft[j][k] * gam2(2 + j, 2 + k) for j in range(3) for k in range(3)), ZERO4)
    hg = sum((h[i] * GI[i] for i in range(3)), ZERO4)
    ag = sum((av[i] * GI[i] for i in range(3)), ZERO4)
    g123 = GI[0] * GI[1] * GI[2]

    def psi_i(sgn, i, with_a=True):
        res = (
            -sgn * R(1, 4) * h[i] * I4 - sgn * I * R(1, 4) * alpha * GI[i]
            + I * R(1, 8) * sum((ft[j][k] * EPS3[(i, j, k)] * g123
                                 for j in range(3) for k in range(3)), ZERO4)
            - I * R(1, 2) * sum((ft[i][j] * GI[j] for j in range(3)), ZERO4)
            + R(1, 2) * phi_k * GI[i]
        )
        if with_a:
            res = res - I * R(1, 2) * av[i] * I4
        return res

    def psi_sl(sgn):
        return sp.expand(sum((GI[i] * psi_i(sgn, i) for i in range(3)), ZERO4))

    # 2.1 Kayani (4.2), (4.8)-(4.9), (5.4), and full STU Lichnerowicz (4.12)-(4.18)
    for sgn in (1, -1):
        psl = psi_sl(sgn)
        psl_42 = (
            -sgn * R(1, 4) * hg - sgn * I * R(3, 4) * alpha * I4
            - I * R(3, 8) * fgg - I * R(1, 2) * ag + R(3, 2) * phi_k * I4
        )
        require(sp.expand(psl - psl_42) == ZERO4, f"Kayani (4.2) sgn={sgn}")
        fop = (
            -sgn * R(1, 4) * hg + sgn * I * R(1, 4) * alpha * I4
            + I * R(1, 8) * fgg - I * R(1, 2) * ag - R(5, 2) * phi_k * I4
        )
        for i in range(3):
            require(
                sp.expand(GI[i] * (-psl) - 2 * psi_i(sgn, i).H - (fop * GI[i] + sgn * h[i] * I4)) == ZERO4,
                f"Kayani (4.8) sgn={sgn} i={i}",
            )
    require(sp.expand(GM * psi_sl(1).H - psi_sl(-1) * GM) == ZERO4, "Kayani (5.4)")

    g, x1, x2, x3 = sp.symbols("g X1 X2 X3", positive=True)
    xs = [x1, x2, x3]
    xtot = x1 + x2 + x3
    phi_stu = g * xtot / 3
    chi2u = 2 * g**2 * (x1 * x2 + x2 * x3 + x3 * x1)
    c_stu = [R(2, 3) * g * xi**2 - R(2, 3) * xi * phi_stu for xi in xs]
    dh_m = [[sp.Symbol(f"dh{i}{j}", real=True) for j in range(3)] for i in range(3)]
    da = list(sp.symbols("da1 da2 da3", real=True))
    df_m = [[sp.Symbol(f"df{i}{j}", real=True) for j in range(3)] for i in range(3)]
    da_m = [[sp.Symbol(f"dA{i}{j}", real=True) for j in range(3)] for i in range(3)]
    y1 = list(sp.symbols("y1_1:4", real=True))
    y2 = list(sp.symbols("y2_1:4", real=True))
    ys = [y1, y2, [-y1[k] - y2[k] for k in range(3)]]
    w1 = list(sp.symbols("w1_1:4", real=True))
    w2 = list(sp.symbols("w2_1:4", real=True))
    ws = [w1, w2, [-w1[k] - w2[k] for k in range(3)]]
    l1, l2 = sp.symbols("l1 l2", real=True)
    ls = [l1, l2, -l1 - l2]
    df_m[2][2] = -df_m[0][0] - df_m[1][1] - R(1, 3) * sum(dot3(ys[m], ws[m]) for m in range(3))
    curl_a = [g * sum(xs[m] * (fv[k] + ws[m][k]) for m in range(3)) for k in range(3)]
    da_m[0][1] = da_m[1][0] + curl_a[2]
    da_m[1][2] = da_m[2][1] + curl_a[0]
    da_m[2][0] = da_m[0][2] + curl_a[1]
    dphi = [g * sum(xs[m] * ys[m][k] for m in range(3)) / 3 for k in range(3)]
    divh = dh_m[0][0] + dh_m[1][1] + dh_m[2][2]
    rtilde = (
        -divh + R(1, 2) * dot3(h, h) + R(3, 2) * alpha**2 + R(3, 2) * dot3(fv, fv) - 2 * chi2u
        + R(1, 2) * sum(dot3(ys[m], ys[m]) + ls[m]**2 + dot3(ws[m], ws[m]) for m in range(3))
    )
    for sgn in (1, -1):
        psl = psi_sl(sgn).subs(phi_k, phi_stu)
        fop = (
            -sgn * R(1, 4) * hg + sgn * I * R(1, 4) * alpha * I4
            + I * R(1, 8) * fgg - I * R(1, 2) * ag - R(5, 2) * phi_stu * I4
        )
        gdp = ZERO4
        for i in range(3):
            dpi = (
                -sgn * R(1, 4) * sum((dh_m[i][j] * GI[j] for j in range(3)), ZERO4)
                - sgn * I * R(3, 4) * da[i] * I4
                - I * R(3, 8) * sum((EPS3[(j, k, l)] * df_m[i][l] * gam2(2 + j, 2 + k)
                                     for j in range(3) for k in range(3) for l in range(3)), ZERO4)
                - I * R(1, 2) * sum((da_m[i][j] * GI[j] for j in range(3)), ZERO4)
                + R(3, 2) * dphi[i] * I4
            )
            gdp = gdp + GI[i] * (-dpi)
        pdagp = sum((psi_i(sgn, i).subs(phi_k, phi_stu).H * psi_i(sgn, i).subs(phi_k, phi_stu)
                     for i in range(3)), ZERO4)
        br = R(1, 4) * rtilde * I4 + gdp - pdagp + fop * (-psl)
        br_h = sp.expand(R(1, 2) * (br + br.H))
        qaa = ZERO4
        for m in range(3):
            am = (
                sum((EPS3[(j, k, l)] * xs[m] * ws[m][l] * gam2(2 + j, 2 + k)
                     for j in range(3) for k in range(3) for l in range(3)), ZERO4)
                - sgn * 2 * xs[m] * ls[m] * I4
                + 2 * I * sum((xs[m] * ys[m][j] * GI[j] for j in range(3)), ZERO4)
                - 6 * I * c_stu[m] * I4
            )
            qaa = qaa + (sp.Integer(1) / (2 * xs[m]**2)) * (am.H * am)
        exp_h = sp.expand(R(1, 16) * qaa - R(1, 4) * (1 - sgn) * divh * I4)
        require(sp.expand(br_h - exp_h) == ZERO4, f"Lichnerowicz sgn={sgn}")
    print("[PASS] 2.1 Kayani (4.2), (4.8)-(4.9), (5.4), and STU Lichnerowicz (coeff 1/8 in (4.16)/(4.18))")

    # 2.2 Horizon KSE consequences, (3.19), (5.7)-(5.8), and K_4 for general eta_-
    a1, a2, b1, b2, c1, c2, d1, d2 = sp.symbols("a1 a2 b1 b2 c1 c2 d1 d2", real=True)
    cp = sp.Matrix([a1 + I * a2, b1 + I * b2])
    cm = sp.Matrix([c1 + I * c2, d1 + I * d2])
    ep = sp.Matrix([0, 0, cp[0], cp[1]])
    em = sp.Matrix([cm[0], cm[1], 0, 0])
    ncp = a1**2 + a2**2 + b1**2 + b2**2
    sig_m = c1**2 + c2**2 + d1**2 + d2**2
    zk_ep = [sp.expand((ep.H * GI[i] * ep)[0]) for i in range(3)]
    wk_em = [sp.expand((em.H * GI[i] * em)[0]) for i in range(3)]
    th_p = R(1, 4) * hg - I * R(1, 8) * (fgg + 4 * alpha * I4) - R(1, 2) * phi_k * I4
    th_m = R(1, 4) * hg - I * R(1, 8) * (fgg - 4 * alpha * I4) - R(1, 2) * phi_k * I4

    for i in range(3):
        dnp = -(ep.H * (psi_i(1, i) + psi_i(1, i).H) * ep)[0]
        dnm = -(em.H * (psi_i(-1, i) + psi_i(-1, i).H) * em)[0]
        require(sp.expand(dnp - (R(1, 2) * (h[i] - fv[i]) * ncp - phi_k * zk_ep[i])) == 0, f"d|ep|^2 ({i})")
        require(sp.expand(dnm - (-R(1, 2) * (h[i] - fv[i]) * sig_m - phi_k * wk_em[i])) == 0, f"d|em|^2 ({i})")
        # (5.7): Re <em, G_i Theta_- em> = (1/4)(h_i + f_i) sig_m - (1/2) phi_k wk_em[i]
        rtm = sp.re((em.H * GI[i] * th_m * em)[0])
        require(sp.expand(rtm - (R(1, 4) * (h[i] + fv[i]) * sig_m - R(1, 2) * phi_k * wk_em[i])) == 0, f"(5.7) {i}")
    # (3.21) real part when Theta_- em = 0: -(1/2) DelK sig_m
    del_k, via = sp.symbols("DelK VIa", real=True)
    dhv = list(sp.symbols("dhv1 dhv2 dhv3", real=True))
    bet = list(sp.symbols("bet1 bet2 bet3", real=True))
    dhgg = sum((EPS3[(i, j, k)] * dhv[k] * gam2(2 + i, 2 + j)
                for i in range(3) for j in range(3) for k in range(3)), ZERO4)
    betg = sum((bet[i] * GI[i] for i in range(3)), ZERO4)
    eq321_0 = (-R(1, 2) * del_k * I4 - R(1, 8) * dhgg - I * R(3, 4) * betg + I * R(3, 2) * via * I4) * em
    require(sp.expand(sp.re((em.H * eq321_0)[0]) + R(1, 2) * del_k * sig_m) == 0, "(3.21) Re")

    fsub = {fv[i]: h[i] - 2 * phi_k * zk_ep[i] / ncp for i in range(3)}
    require(sp.cancel((th_p * ep + I * R(1, 2) * alpha * ep).subs(fsub)) == ZERO41, "Theta_+ ep")
    # nabla_i Z_{K,j} for general ep
    for i in range(3):
        for j in range(3):
            dz_ij = -(ep.H * (psi_i(1, i).H * GI[j] + GI[j] * psi_i(1, i)) * ep)[0]
            cand = (
                -R(1, 2) * alpha * sum(EPS3[(i, j, k)] * zk_ep[k] for k in range(3))
                + (1 if i == j else 0) * (dot3(h, zk_ep) - 3 * phi_k * ncp)
                - zk_ep[i] * (h[j] - 3 * phi_k * zk_ep[j] / ncp)
            )
            require(sp.cancel(dz_ij.subs(fsub) - cand) == 0, f"nabla Z_K ({i},{j})")
    # (3.19) for general ep with beta = d(alpha) - alpha h, L^I = 0
    bet_a = sum(((da[i] - alpha * h[i]) * GI[i] for i in range(3)), ZERO4)
    eq319 = (
        (R(1, 2) * del_k * I4 - R(1, 8) * dhgg - I * R(1, 4) * bet_a + I * R(3, 2) * phi_k * alpha * I4) * ep
        + 2 * (R(1, 4) * hg - I * R(1, 8) * (-fgg + 4 * alpha * I4) + R(1, 2) * phi_k * I4)
        * (-I * R(1, 2) * alpha * ep)
    ).subs(fsub)
    require(sp.expand(sp.re((ep.H * eq319)[0]) - R(1, 2) * (del_k - alpha**2) * ncp) == 0, "(3.19) DelK")
    for i in range(3):
        im_i = sp.cancel(sp.im((ep.H * GI[i] * eq319)[0]).subs(del_k, alpha**2))
        exp_i = R(1, 4) * ((dhv[i] - da[i] - alpha * h[i]) * ncp + 6 * alpha * phi_k * zk_ep[i])
        require(sp.cancel(im_i - exp_i) == 0, f"(3.19) dh ({i})")

    # A^{I,(+-)} -> L^I = 0, dX^I - g^I = 3 c^I Z_K, dX^I + g^I = 3 c^I W_K
    gv = list(sp.symbols("gv1 gv2 gv3", real=True))
    dxv = list(sp.symbols("dx1 dx2 dx3", real=True))
    li, ci = sp.symbols("LI cI", real=True)
    ggg = sum((EPS3[(i, j, k)] * gv[k] * gam2(2 + i, 2 + j)
               for i in range(3) for j in range(3) for k in range(3)), ZERO4)
    dxg = sum((dxv[i] * GI[i] for i in range(3)), ZERO4)
    aip = ggg - 2 * li * I4 + 2 * I * dxg - 6 * I * ci * I4
    aim = ggg + 2 * li * I4 + 2 * I * dxg - 6 * I * ci * I4
    require(sp.expand(sp.re((ep.H * aip * ep)[0]) + 2 * li * ncp) == 0, "L^I = 0")
    for i in range(3):
        require(
            sp.expand(sp.im((ep.H * GI[i] * aip.subs(li, 0) * ep)[0])
                      - 2 * ((dxv[i] - gv[i]) * ncp - 3 * ci * zk_ep[i])) == 0,
            f"A^+ ({i})",
        )
        require(
            sp.expand(sp.im((em.H * GI[i] * aim.subs(li, 0) * em)[0])
                      - 2 * ((dxv[i] + gv[i]) * sig_m - 3 * ci * wk_em[i])) == 0,
            f"A^- ({i})",
        )

    # Theta_- em and K_4 = K(i eps_1, eps_2) for general em (4 real params) and (u, alpha)
    u = list(sp.symbols("u1 u2 u3", real=True))
    zks = list(sp.symbols("Z1 Z2 Z3", real=True))
    ug = sum((u[i] * GI[i] for i in range(3)), ZERO4)
    tm_lhs = th_m.subs({fv[i]: h[i] - 2 * phi_k * zks[i] for i in range(3)}).subs(
        {h[i]: phi_k * (zks[i] + wk_em[i] / sig_m) - u[i] for i in range(3)}
    ) * em
    tm_rhs = R(1, 2) * (-ug + I * alpha * I4) * em
    require(sp.cancel(tm_lhs - tm_rhs) == ZERO41, "Theta_- em")

    eta_p = sp.expand(GP * tm_rhs)
    np2 = sp.expand((eta_p.H * eta_p)[0])
    u2 = dot3(u, u)
    require(sp.expand(np2 - R(1, 2) * sig_m * (u2 + alpha**2)) == 0, "||eta_+||^2")
    zk_num = [sp.expand((eta_p.H * GI[i] * eta_p)[0]) for i in range(3)]
    p_num = [sp.expand(sig_m * zk_num[i] + np2 * wk_em[i]) for i in range(3)]
    uu, rr = sp.symbols("uu rr", real=True)
    tau_p = -I * R(1, 2) * alpha * eta_p
    eps2 = eta_p + rr * GM * tau_p
    eps1 = em + uu * eps2
    om1 = [sp.expand(sp.re((eps1.H * BMAT * GAM[a] * eps2)[0])) for a in range(5)]
    om4 = [sp.expand(sp.re(((I * eps1).H * BMAT * GAM[a] * eps2)[0])) for a in range(5)]
    vt = [sig_m * u[i] for i in range(3)]
    uvec = [om4[2 + i] for i in range(3)]
    uxw = cross3(u, wk_em)
    zxu = cross3(zk_num, u)
    require(om4[1] == 0, "om4_- = 0")
    require(sp.expand(om4[0] + rr * dot3(u, uvec)) == 0, "om4_+ = r (h.U)")
    require(sp.expand(om1[1] + 2 * uu * np2) == 0, "om1_-")
    require(sp.expand(om1[0] - (rr * alpha**2 * sig_m + uu * rr**2 * alpha**2 * np2)) == 0, "om1_+")
    for i in range(3):
        require(sp.expand(om1[2 + i] - vt[i]) == 0, f"om1_{i}")
        require(sp.expand(uvec[i] - (-alpha * wk_em[i] + uxw[i])) == 0, f"U(W)_{i}")
        require(sp.expand(np2 * uvec[i] - sig_m * (alpha * zk_num[i] - zxu[i])) == 0, f"U(Z)_{i}")
    require(sp.expand(dot3(u, p_num)) == 0, "u.P = 0")
    require(sp.expand(dot3(uvec, p_num)) == 0, "U.P = 0")
    require(sp.expand(dot3(p_num, p_num) - 2 * sig_m * np2 * dot3(uxw, uxw)) == 0, "|P|^2")
    require(sp.expand(dot3(uxw, uxw) - (u2 * sig_m**2 - dot3(u, wk_em)**2)) == 0, "|u x W|^2")
    require(sp.expand(dot3(uvec, uvec) - (alpha**2 * sig_m**2 + dot3(uxw, uxw))) == 0, "|U|^2")
    require(sp.expand(np2 * dot3(vt, uvec) - sig_m**2 * alpha * dot3(u, zk_num)) == 0, "Vt.U")
    vtxu = cross3(vt, uvec)
    uxz = cross3(u, zk_num)
    uz = dot3(u, zk_num)
    for i in range(3):
        require(sp.expand(vtxu[i] + p_num[i]) == 0, f"Vt x U ({i})")
        # d(sigma (Vt . Z_K)) = sigma ||eta_+||^2 P
        ds_vtz = sig_m**2 * (-alpha * uxz[i] + u2 * zk_num[i] - uz * u[i])
        require(sp.expand(ds_vtz - np2 * p_num[i]) == 0, f"d(sig Vt.Z) ({i})")
    # (h - 6 PhiK Z_K) . P = -2 PhiK |P|^2, since 2 Z_K . P = |P|^2
    require(sp.expand(2 * sig_m * dot3(zk_num, p_num) - dot3(p_num, p_num)) == 0, "2 Z.P = |P|^2")
    print("[PASS] 2.2 (3.19), (5.7), K_1, K_4 (general eta_-), and d(sigma Vt.Z_K) = sigma ||eta_+||^2 P")

    # 2.3 Global STU 1-forms, Gram matrix, L_i, kappa_i, P == 0, Nil commutator, KL (104) Maxwell
    s = sp.Symbol("sigma", positive=True)
    ds = -s * phi_stu
    dxs = [R(3, 2) * c_stu[i] for i in range(3)]
    require(sp.expand(dxs[0] * x2 * x3 + x1 * dxs[1] * x3 + x1 * x2 * dxs[2]) == 0, "d(X1 X2 X3) = 0")
    for i in range(3):
        require(sp.cancel(ds / xs[i] - s * dxs[i] / xs[i]**2 + g * s) == 0, f"d(sig/X^{i})")
    x, k1, k2, a0, ac = sp.symbols("x k1 k2 a0 ac", real=True)
    k3 = -k1 - k2
    hx = (x + k1) * (x + k2) * (x + k3)
    px = hx - (x - a0)**2 / (2 * g**2) - ac**2 / 2
    p2 = sp.cancel(2 * s * (2 / s - ac**2 / s**4 - (x - a0)**2 / (g**2 * s**4)))
    require(sp.cancel(p2.subs(s**3, hx) - 4 * px / hx) == 0, "|P|^2 = 4 P(x)/H(x)")
    g11 = (2 * px + (x - a0)**2 / g**2) / s**2
    g12 = -ac * (x - a0) / (g * s**2)
    g22 = (2 * px + ac**2) / s**2
    require(sp.expand(2 * hx - ac**2 - (2 * px + (x - a0)**2 / g**2)) == 0, "G11")
    require(sp.expand(2 * hx - (x - a0)**2 / g**2 - (2 * px + ac**2)) == 0, "G22")
    require(sp.expand(sp.cancel((g11 * g22 - g12**2) * s**4) - 4 * hx * px) == 0, "det G")
    require(sp.expand((g11 + g22) * s**2 - (2 * px + 2 * hx)) == 0, "tr G")
    wn2 = ac**2 * g11 + 2 * ac * ((x - a0) / g) * g12 + ((x - a0) / g)**2 * g22
    yn2 = ((x - a0) / g)**2 * g11 - 2 * ac * ((x - a0) / g) * g12 + ac**2 * g22
    require(sp.cancel(wn2 - 2 * px * (ac**2 + (x - a0)**2 / g**2) / s**2) == 0, "|L_i|^2")
    require(sp.cancel(yn2 - 2 * hx * (ac**2 + (x - a0)**2 / g**2) / s**2) == 0, "|Y_i|^2")
    r1, r2, r3 = sp.symbols("r1 r2 r3", real=True)
    require(sp.expand(sp.Matrix([[ac, (r1 - a0) / g], [ac, (r2 - a0) / g]]).det()
                      - ac * (r2 - r1) / g) == 0, "det(L1, L2)")
    pfac = (x - r1) * (x - r2) * (x - r3)
    # kappa_i^2 = lim_{x->r_i} |d(|U|^2)|^2 / (4 |U|^2) at ac = 0
    hf = sp.Function("Hf")(x)
    pf = sp.Function("Pf")(x)
    u2_fn = 2 * pf * hf**R(-2, 3)
    kap_expr = sp.cancel(sp.diff(u2_fn, x)**2 * (4 * g**2 * pf * hf**R(-1, 3)) / (4 * u2_fn))
    pfp = sp.Symbol("pfp", real=True)
    kap_lim = kap_expr.subs(sp.diff(pf, x), pfp).subs(pf, 0)
    require(sp.cancel(kap_lim - 2 * g**2 * pfp**2 / hf) == 0, "kappa_i^2")
    require(
        sp.cancel(sp.diff(pfac, x).subs(x, r2)**2 / sp.diff(pfac, x).subs(x, r1)**2
                  - ((r3 - r2) / (r3 - r1))**2) == 0,
        "KL (118) ratio",
    )

    # P == 0: Ftilde^I, Rtilde_{ij}, (C.5), (C.3) Maxwell with alpha != 0, and Nil commutator
    lam = x1**2 + x2**2 + x3**2 - 2 * (x1 * x2 + x2 * x3 + x3 * x1)
    fi = [sp.expand(xs[i] * phi_stu - 3 * c_stu[i]) for i in range(3)]
    for i in range(3):
        require(sp.expand(fi[i] - g * xs[i] * (xtot - 2 * xs[i])) == 0, f"P=0 f^{i}")
    qdiag = [sp.Integer(1) / (2 * xi**2) for xi in xs]
    qff = sum(qdiag[i] * fi[i]**2 for i in range(3))
    qaa = sum(qdiag[i] * (alpha * xs[i])**2 for i in range(3))
    r11 = -R(2, 3) * chi2u + R(2, 3) * qff + R(1, 3) * qaa
    r33 = R(1, 2) * (3 * phi_stu)**2 - R(2, 3) * chi2u + R(1, 3) * qaa - R(1, 3) * qff
    require(sp.expand(r11 - (g**2 * lam + R(1, 2) * alpha**2)) == 0, "P=0 R11")
    require(sp.expand(r33 - R(1, 2) * alpha**2) == 0, "P=0 R33")
    require(sp.expand(-alpha**2 - R(1, 2) * (3 * phi_stu)**2 + R(2, 3) * qaa
                      + R(1, 3) * qff + R(2, 3) * chi2u) == 0, "P=0 (C.5)")
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        lhs_m = qdiag[i] * (-alpha * fi[i] + 3 * alpha * phi_stu * xs[i])
        rhs_m = R(1, 2) * alpha * (xs[j] * fi[k] + xs[k] * fi[j])
        require(sp.cancel((lhs_m - rhs_m).subs(x3, sp.Integer(1) / (x1 * x2))) == 0, f"P=0 (C.3) {i}")
    # Nil: T_{(a,b,c)}(x,y,z) = (x+a, y+b, z+c+(dl0/2)*(a y - b x)) preserves dz + (dl0/2)(y dx - x dy)
    nx, ny, nz, na1, nb1, nc1, na2, nb2, nc2, dl0 = sp.symbols("nx ny nz na1 nb1 nc1 na2 nb2 nc2 dl0")
    def tnil(pt, ta, tb, tc):
        return (pt[0] + ta, pt[1] + tb, pt[2] + tc + R(1, 2) * dl0 * (ta * pt[1] - tb * pt[0]))
    p12 = tnil(tnil((nx, ny, nz), na2, nb2, nc2), na1, nb1, nc1)
    p21 = tnil(tnil((nx, ny, nz), na1, nb1, nc1), na2, nb2, nc2)
    require(sp.expand(p12[2] - p21[2] - dl0 * (na1 * nb2 - na2 * nb1)) == 0, "Nil commutator")
    # Also check T preserves Z = dz + (dl0/2)(y dx - x dy)
    pt1 = tnil((nx, ny, nz), na1, nb1, nc1)
    require(sp.expand(sp.diff(pt1[2], nx) + R(1, 2) * dl0 * pt1[1] - R(1, 2) * dl0 * ny) == 0, "Nil Z_x")
    require(sp.expand(sp.diff(pt1[2], ny) - R(1, 2) * dl0 * pt1[0] + R(1, 2) * dl0 * nx) == 0, "Nil Z_y")

    # KL (104) explicit Ftilde^I and Maxwell (C.3) (g = 1, all 3 components, general k1, k2, a0, ac)
    px1 = px.subs(g, 1)
    gg11, gg12, gg22 = g11.subs(g, 1), g12.subs(g, 1), g22.subs(g, 1)
    f1_1 = (s / (x + k1))**2 * (2 * (x - a0) / s) - gg11 / (x + k1)
    f1_2 = (s / (x + k1))**2 * (-2 * ac / s) - gg12 / (x + k1)
    fu1 = sp.cancel(sp.cancel((s / (4 * px1)) * (gg22 * f1_1 - gg12 * f1_2)).subs(s**3, hx))
    fu2 = sp.cancel(sp.cancel((s / (4 * px1)) * (-gg12 * f1_1 + gg11 * f1_2)).subs(s**3, hx))
    require(sp.cancel(fu2 - sp.diff(ac / (x + k1), x)) == 0, "KL (104) F_{x,y1}")
    require(sp.cancel(-fu1 - sp.diff((x - a0) / (x + k1), x)) == 0, "KL (104) F_{x,y2}")
    q1 = (x + k1)**2 / (2 * s**2)
    sqf1 = sp.cancel(sp.cancel(s * q1 * f1_1).subs(s**3, hx))
    sqf2 = sp.cancel(sp.cancel(s * q1 * f1_2).subs(s**3, hx))
    rhs_1 = R(1, 2) * (ac / (x + k2) * sp.diff(ac / (x + k3), x) + ac / (x + k3) * sp.diff(ac / (x + k2), x))
    rhs_2 = R(1, 2) * (ac / (x + k2) * sp.diff((x - a0) / (x + k3), x)
                       + ac / (x + k3) * sp.diff((x - a0) / (x + k2), x))
    bterm = sp.cancel(sp.cancel(s * q1 * (-ac / (s**2 * (x + k1)))).subs(s**3, hx))
    require(sp.cancel(sp.diff(sqf1, x) - rhs_1) == 0, "KL (104) Maxwell xy1")
    require(sp.cancel(sp.diff(sqf2, x) - bterm - rhs_2) == 0, "KL (104) Maxwell xy2")
    y12 = sp.cancel((-((-gg11 / s) * q1 * f1_2 - (-gg12 / s) * q1 * f1_1)
                     - q1 * (-4 * px1 * ac / (s**2 * (x + k1)**2))) * s**4)
    require(sp.cancel(y12.subs(s**3, hx)) == 0, "KL (104) Maxwell y12")
    print("[PASS] 2.3 Global STU 1-forms, L_i, kappa_i, P=0 curvature/Maxwell, Nil, KL (104) Maxwell")


def section3_theorem2():
    print("=== Section 3: Theorem 2 (helicity-Gronwall and consistency checks) ===")
    r, x1, x2, x3 = sp.symbols("r x1 x2 x3", real=True)
    hf = [sp.Function(f"hf{i}")(r, x1, x2, x3) for i in range(3)]
    hfp = [sp.diff(hf[i], r) for i in range(3)]
    def dhat1(u):
        return [sp.diff(u[2], x2) - sp.diff(u[1], x3),
                sp.diff(u[0], x3) - sp.diff(u[2], x1),
                sp.diff(u[1], x1) - sp.diff(u[0], x2)]
    def dhat2(w):
        return sp.diff(w[0], x1) + sp.diff(w[1], x2) + sp.diff(w[2], x3)
    dhf = dhat1(hf)
    hhp_w = cross3(hf, hfp)
    om = [dhf[i] - r * hhp_w[i] for i in range(3)]
    omp = [sp.diff(om[i], r) for i in range(3)]
    require(sp.expand(dot3(hf, om) - dot3(hf, dhf)) == 0, "h ^ Omega = h ^ dhat h")
    require(sp.expand(sp.diff(dot3(hf, dhf), r) - (2 * dot3(hfp, om) - dhat2(hhp_w))) == 0, "d_r(h ^ dhat h)")
    require(sp.expand(dhat2(om) - r * dot3(hf, omp) + r * dot3(hfp, om)) == 0, "Omega Bianchi")

    # Exact A(r,x) and B(r,x) IBP identities
    w = sp.Function("w")(r, x1)
    dl = sp.Function("dl")(r, x1)
    h2 = sp.Function("h2")(r, x1)
    hhp = sp.Function("hhp")(r, x1)
    hb = sp.Function("hb")(r, x1)
    hpb = sp.Function("hpb")(r, x1)
    divh = sp.Function("divh")(r, x1)
    divhp = sp.Function("divhp")(r, x1)
    j_int = (-dl * divh - r * sp.diff(dl, r) * h2 + hb * dl) * w
    i_int = dl * h2 * w
    rem_a = (hb + h2 - divh) * w + r * sp.diff(h2 * w, r)
    require(sp.expand(j_int - (-sp.diff(r * i_int, r) + dl * rem_a)) == 0, "J = -(r I)' + rem_A")
    jp_int = 2 * (-dl * divhp - r * sp.diff(dl, r) * hhp + hpb * dl) * w
    k_int = 2 * dl * hhp * w
    b_w = (-2 * divhp + 2 * hpb) * w + 2 * r * sp.diff(hhp * w, r)
    require(sp.expand(jp_int - (-sp.diff(r * k_int, r) + k_int + dl * b_w)) == 0, "J' = -(r K)' + K + B")

    # Consistency and negative controls for c_0 = |h_0|^2 - div h_0 + 2 Phi_0 <h_0, Z^1_0>
    phi0, c_flat, dl0 = sp.symbols("Phi0 c_flat dl0", positive=True)
    h0_sq, div_h0, phi_s, h0_z = sp.symbols("h0_sq div_h0 phi_s h0_z", real=True)
    c0_expr = h0_sq - div_h0 + 2 * phi_s * h0_z
    require(
        sp.expand(c0_expr.subs({h0_sq: phi0**2, div_h0: 0, phi_s: phi0, h0_z: -phi0}) + phi0**2) == 0,
        "AdS3 x Sigma c_0 = -Phi0^2",
    )
    require(
        sp.expand(c0_expr.subs({h0_sq: c_flat**2, div_h0: 0, phi_s: 0, h0_z: -c_flat}) - c_flat**2) == 0,
        "flat-space Phi0=0 c_0 = +|h_0|^2",
    )
    require(
        sp.expand(c0_expr.subs({h0_sq: phi0**2, div_h0: 0, phi_s: phi0, h0_z: phi0}) - 3 * phi0**2) == 0,
        "wrong-sign h_0=+Phi0 Z^1 c_0 = +3 Phi0^2",
    )
    # Flat-space O(r) mode: Delta = r d1 (const), h = -c_flat Z^1, Phi = 0 -> W = 0
    d1 = sp.Symbol("d1", real=True)
    require(sp.expand(-r * d1 * (-c_flat) + (-c_flat) * (r * d1)) == 0, "flat-space W_1 = 0")
    # GR BH NHG: h_0 = -Phi0 Z^1, *_3 dh_0 = dl0 (h_0 + 2 Phi0 Z^1) = +Phi0 dl0 Z^1 -> h_0 ^ dh_0 = -Phi0^2 dl0
    require(sp.expand((-phi0) * (dl0 * (-phi0 + 2 * phi0)) + phi0**2 * dl0) == 0, "GR BH J(0) = -I(0)")
    # Spindle KL (119): g = 1, c1 = c2 = 0, C^2 = 40, a0 = 1, x = 1
    xs = sp.Symbol("xs")
    ps = xs**3 - 10 * (xs - 1)**2
    require([int(ps.subs(xs, v)) for v in (0, 1, 2, 10)] == [-10, 1, -2, 190], "spindle P values")
    g_sp_11 = 40 * xs
    h_sp_1 = sp.Integer(40)
    z_sp_1 = -20 * (xs - 1) / xs
    require(sp.cancel(ps / xs**3 + z_sp_1**2 / g_sp_11 - 1) == 0, "spindle |Z^1|^2 = 1")
    hz_sp = -2 * ps / xs**3 + h_sp_1 * z_sp_1 / g_sp_11
    require(sp.cancel(hz_sp - (-2 * ps / xs**3 - 20 * (xs - 1) / xs**2)) == 0, "spindle <h_0, Z^1_0>")
    c_sp = c0_expr.subs({
        h0_sq: h_sp_1**2 / g_sp_11 + 4 * ps / xs**3,
        div_h0: sp.diff(-4 * ps / xs**2, xs),
        phi_s: 3,
        h0_z: hz_sp,
    })
    require(int(sp.cancel(c_sp).subs(xs, 1)) == 36, "spindle c_0(1) = +36")
    print("[PASS] 3.1-3.2 3-form identities, A/B IBP, and flat-space/GR-BH/spindle controls")


def section4_theorem3():
    print("=== Section 4: Theorem 3 (3D+1 Carleman identity, O(r^k) PDE, dipole map) ===")
    t, x1, x2, x3 = sp.symbols("t x1 x2 x3", real=True)
    xs = [x1, x2, x3]
    w = sp.Function("w")(t, x1, x2, x3)
    h = [sp.Function(f"h{a}")(t, x1, x2, x3) for a in range(3)]
    gu = [[None] * 3 for _ in range(3)]
    for a in range(3):
        for b in range(a, 3):
            fn = sp.Function(f"gu{a}{b}")(t, x1, x2, x3)
            gu[a][b] = fn
            gu[b][a] = fn
    phi = sp.Function("phi")(t)
    v = sp.Function("v")(t, x1, x2, x3)
    q = sp.Function("q")(t, x1, x2, x3)

    def xop(a, expr):
        return sp.diff(expr, xs[a]) + h[a] * sp.diff(expr, t)

    def wdivx(vec):
        return sum(sp.diff(w * vec[a], xs[a]) + sp.diff(w * h[a] * vec[a], t) for a in range(3))

    om = [[sp.expand(xop(a, h[b]) - xop(b, h[a])) for b in range(3)] for a in range(3)]
    for a in range(3):
        for b in range(3):
            require(sp.expand(xop(a, xop(b, v)) - xop(b, xop(a, v)) - om[a][b] * sp.diff(v, t)) == 0,
                    f"[X_{a}, X_{b}]")
    wv = [sp.Function(f"W{a}")(t, x1, x2, x3) for a in range(3)]
    bi = sum(sp.diff(w * wv[a], xs[a]) + h[a] * sp.diff(w * wv[a], t) - sp.diff(h[a], t) * w * wv[a]
             for a in range(3))
    require(sp.expand(bi - (wdivx(wv) - 2 * w * sum(sp.diff(h[a], t) * wv[a] for a in range(3)))) == 0,
            "Bianchi divX")

    # u = e^{-t/2} Delta reduction including rho_a remainder
    u = sp.Function("u")(t, x1, x2, x3)
    rho = [sp.Function(f"rho{a}")(t, x1, x2, x3) for a in range(3)]
    hu = [sum(gu[a][b] * h[b] for b in range(3)) for a in range(3)]
    rhou = [sum(gu[a][b] * rho[b] for b in range(3)) for a in range(3)]
    h2 = sum(h[a] * hu[a] for a in range(3))
    dl = sp.exp(t / 2) * u
    wfull = [sum(gu[a][b] * (xop(b, dl) + (-h[b] + rho[b]) * dl) for b in range(3)) for a in range(3)]
    wt = [sum(gu[a][b] * (xop(b, u) + (-R(1, 2) * h[b] + rho[b]) * u) for b in range(3)) for a in range(3)]
    gxu = [sum(gu[a][b] * xop(b, u) for b in range(3)) for a in range(3)]
    lhs_u = sp.exp(-t / 2) * (wdivx(wfull) - 2 * w * sum(sp.diff(h[a], t) * wfull[a] for a in range(3)))
    rhs_u = (
        wdivx(gxu) - R(1, 4) * w * h2 * u
        - R(1, 2) * wdivx(hu) * u + wdivx(rhou) * u
        + w * sum(rhou[a] * xop(a, u) + R(1, 2) * h[a] * rhou[a] * u - 2 * sp.diff(h[a], t) * wt[a]
                  for a in range(3))
    )
    require(sp.expand(lhs_u - rhs_u) == 0, "u = e^{-t/2} Delta PDE with rho")

    # Conjugation e^phi L_0 e^{-phi} = S + A
    p1 = sp.diff(phi, t)
    p2 = sp.diff(p1, t)
    yv = [p1 * hu[a] for a in range(3)]
    xv = [xop(a, v) for a in range(3)]
    gxv = [sum(gu[a][b] * xv[b] for b in range(3)) for a in range(3)]
    gx_emv = [sum(gu[a][b] * xop(b, sp.exp(-phi) * v) for b in range(3)) for a in range(3)]
    conj_lhs = sp.exp(phi) * (wdivx(gx_emv) + w * q * sp.exp(-phi) * v)
    conj_rhs = wdivx(gxv) + w * (p1**2 * h2 + q) * v - (2 * w * sum(yv[a] * xv[a] for a in range(3)) + wdivx(yv) * v)
    require(sp.expand(conj_lhs - conj_rhs) == 0, "e^phi L_0 e^{-phi} = S + A")

    # Full 3D+1 Rellich divergence identity and auxiliary identity
    ya = [sp.Function(f"Y{a}")(t, x1, x2, x3) for a in range(3)]
    va = sp.Function("Va")(t, x1, x2, x3)
    sf = sp.Function("sf")(t, x1, x2, x3)
    xv2 = sum(gu[a][b] * xv[a] * xv[b] for a in range(3) for b in range(3))
    yxva = sum(ya[c] * xv[c] for c in range(3))
    gxs = [sum(gu[a][b] * xop(b, sf) for b in range(3)) for a in range(3)]
    flux_s = [
        -4 * yxva * gxv[a] + 2 * xv2 * ya[a] - 2 * sf * v * gxv[a] + v**2 * gxs[a] - 2 * va * v**2 * ya[a]
        for a in range(3)
    ]
    lhs_r = 2 * (wdivx(gxv) + w * va * v) * (-2 * yxva - sf * v)
    bulk_s = (
        4 * w * sum(gu[a][b] * xop(a, ya[c]) * xv[b] * xv[c] for a in range(3) for b in range(3) for c in range(3))
        - 2 * w * sum(ya[c] * xop(c, gu[a][b]) * xv[a] * xv[b] for a in range(3) for b in range(3) for c in range(3))
        + 4 * w * sum(gu[a][b] * xv[b] * ya[c] * om[a][c] * sp.diff(v, t)
                      for a in range(3) for b in range(3) for c in range(3))
        + 2 * w * sum(ya[c] * xop(c, va) for c in range(3)) * v**2
        - wdivx(gxs) * v**2
        + 2 * (w * sf - wdivx(ya)) * (xv2 - va * v**2)
    )
    require(sp.expand(lhs_r - (wdivx(flux_s) + bulk_s)) == 0, "3D+1 Rellich identity")

    psi = sp.Function("psi")(t, x1, x2, x3)
    gxpsi = [sum(gu[a][b] * xop(b, psi) for b in range(3)) for a in range(3)]
    lhs_aux = -2 * (wdivx(gxv) + w * va * v) * psi * v
    flux_aux = [-2 * psi * v * gxv[a] + v**2 * gxpsi[a] for a in range(3)]
    bulk_aux = 2 * w * psi * xv2 - 2 * w * psi * va * v**2 - wdivx(gxpsi) * v**2
    require(sp.expand(lhs_aux - (wdivx(flux_aux) + bulk_aux)) == 0, "auxiliary identity")

    # Deformation tensor, V-term, and sigma_Y decompositions for Y = phi' h^sharp
    def_t = sum(
        4 * gu[a][b] * xop(a, p1 * hu[c]) * xv[b] * xv[c] - 2 * p1 * hu[c] * xop(c, gu[a][b]) * xv[a] * xv[b]
        for a in range(3) for b in range(3) for c in range(3)
    )
    hxv = sum(hu[a] * xv[a] for a in range(3))
    def_exp = (
        4 * p2 * hxv**2
        + 2 * p1 * sum(
            (gu[a][b] * sp.diff(hu[c], xs[a]) + gu[a][c] * sp.diff(hu[b], xs[a]) - hu[a] * sp.diff(gu[b][c], xs[a]))
            * xv[b] * xv[c]
            for a in range(3) for b in range(3) for c in range(3)
        )
        + 2 * p1 * sum((2 * hu[b] * sp.diff(hu[c], t) - h2 * sp.diff(gu[b][c], t)) * xv[b] * xv[c]
                       for b in range(3) for c in range(3))
    )
    require(sp.expand(def_t - def_exp) == 0, "deformation tensor")
    v2_t = 2 * sum(p1 * hu[c] * xop(c, p1**2 * h2 + q) for c in range(3))
    v2_e = 4 * p1**2 * p2 * h2**2 + 2 * p1**3 * sum(hu[c] * xop(c, h2) for c in range(3)) + 2 * p1 * sum(hu[c] * xop(c, q) for c in range(3))
    require(sp.expand(v2_t - v2_e) == 0, "V-term decomposition")
    require(sp.expand(wdivx(yv) - (w * p2 * h2 + p1 * wdivx(hu))) == 0, "sigma_Y decomposition")
    tau = sp.Symbol("tau", positive=True)
    ph = tau * (t + sp.exp(-t / 2))
    require(sp.expand(sp.diff(ph, t) - tau * (1 - R(1, 2) * sp.exp(-t / 2))) == 0, "phi'")
    require(sp.expand(sp.diff(ph, t, 2) - R(1, 4) * tau * sp.exp(-t / 2)) == 0, "phi''")
    require(sp.expand(sp.diff(ph, t, 3) + R(1, 8) * tau * sp.exp(-t / 2)) == 0, "phi'''")
    require(sp.expand(sp.diff(ph, t, 4) - R(1, 16) * tau * sp.exp(-t / 2)) == 0, "phi''''")
    require(R(1, 4) * R(1, 2) == R(1, 8), "bulk |Xv|^2 coeff 1/8")
    require(3 * R(1, 2)**2 * R(1, 4) * R(1, 2)**2 == R(3, 64), "bulk v^2 coeff 3/64")
    print("[PASS] 4.1 Full 3D+1 Carleman Rellich identity, auxiliary identity, and weight constants")

    # 4.2 O(r^k) PDE, Heron factorization, dipole-charge map, ray monotonicity, and integer dipoles
    z, th, ks, phi0, r2s = sp.symbols("z th k Phi0 R2", real=True)
    dk = sp.Function("dk")(z, th)
    wk_z = sp.diff(dk, z) + (ks + 1) * phi0 * dk
    pde_z = sp.diff(wk_z, z) - ks * (-phi0) * wk_z
    require(
        sp.expand(pde_z - (sp.diff(dk, z, 2) + (2 * ks + 1) * phi0 * sp.diff(dk, z) + ks * (ks + 1) * phi0**2 * dk)) == 0,
        "O(r^k) z-operator",
    )
    # Also check O(r^k) h_{psi,k} and Z^1_{psi,k} in Theorem 4
    d0s = sp.Symbol("d0", real=True)
    require(sp.cancel((ks + 1) * phi0 * d0s * r2s**2 / (ks * (ks + 1) * phi0**2 * r2s**2) - d0s / (ks * phi0)) == 0,
            "h_{psi,k} prefactor")

    xx1, xx2, xx3 = sp.symbols("X1 X2 X3", positive=True)
    xxs = [xx1, xx2, xx3]
    xt = xx1 + xx2 + xx3
    lam = xx1**2 + xx2**2 + xx3**2 - 2 * (xx1 * xx2 + xx2 * xx3 + xx3 * xx1)
    require(sp.expand(xt**2 - lam - 4 * (xx1 * xx2 + xx2 * xx3 + xx3 * xx1)) == 0, "X^2 - lam")
    s1, s2, s3 = sp.symbols("s1 s2 s3")
    require(
        sp.expand(lam.subs({xx1: s1**2, xx2: s2**2, xx3: s3**2})
                  + (s1 + s2 + s3) * (s1 + s2 - s3) * (s1 - s2 + s3) * (-s1 + s2 + s3)) == 0,
        "Heron factorization",
    )
    pv = [-2 * xi * (xt - 2 * xi) / lam for xi in xxs]
    require(sp.cancel(sum(pv) - 2) == 0, "sum p^I = 2")
    rats = [sp.cancel(pv[i] * (pv[i] - 1) / xxs[i]) for i in range(3)]
    rat_exp = 2 * (xx1 - xx2 - xx3) * (xx1 - xx2 + xx3) * (xx1 + xx2 - xx3) / lam**2
    require(all(sp.cancel(rats[i] - rat_exp) == 0 for i in range(3)), "X^I ~ p^I(p^I-1)")
    require(
        sp.cancel(4 * (pv[0] - 1) * (pv[1] - 1) * (pv[2] - 1) / sum(pi * (pi - 1) for pi in pv)**2 - lam / xt**2) == 0,
        "lam/X^2 in p^I",
    )
    a_s, b_s, u_s, v_s = sp.symbols("a b u v")
    pp = [-a_s, -b_s, 2 + a_s + b_s]
    yy = [pi * (pi - 1) for pi in pp]
    yt = sum(yy)
    lam_y = yy[0]**2 + yy[1]**2 + yy[2]**2 - 2 * (yy[0] * yy[1] + yy[1] * yy[2] + yy[2] * yy[0])
    require(sp.expand((yy[2] - yy[0] - yy[1]) - 2 * (a_s + 1) * (b_s + 1)) == 0, "Y3 - Y1 - Y2")
    require(
        sp.expand((yy[2] - yy[0] - yy[1])**2 - 4 * yy[0] * yy[1] - lam_y) == 0
        and sp.expand(lam_y - 4 * (a_s + 1) * (b_s + 1) * (a_s + b_s + 1)) == 0,
        "lambda(Y) in M_3",
    )
    rho_ab = (a_s + 1) * (b_s + 1) * (a_s + b_s + 1) / (a_s**2 + a_s * b_s + b_s**2 + 2 * a_s + 2 * b_s + 1)**2
    require(sp.cancel(lam_y / yt**2 - rho_ab) == 0, "rho(a,b)")
    for i in range(3):
        require(sp.cancel(-2 * yy[i] * (yt - 2 * yy[i]) / lam_y - pp[i]) == 0, f"inverse p^{i}")
    # Ray derivative a d_a rho + b d_b rho < 0 for all a, b > 0
    nr, dr = sp.fraction(sp.together(a_s * sp.diff(rho_ab, a_s) + b_s * sp.diff(rho_ab, b_s)))
    nr_compact = -(
        a_s * b_s * (a_s + b_s) * (a_s**2 + a_s * b_s + b_s**2)
        + 2 * (a_s**4 + b_s**4)
        + 6 * a_s * b_s * (a_s**2 + a_s * b_s + b_s**2)
        + 6 * (a_s**3 + b_s**3)
        + 9 * a_s * b_s * (a_s + b_s)
        + 6 * (a_s**2 + a_s * b_s + b_s**2)
        + 2 * (a_s + b_s)
    )
    require(sp.expand(nr - nr_compact) == 0, "ray deriv compact form")
    require(sp.expand(dr - (a_s**2 + a_s * b_s + b_s**2 + 2 * a_s + 2 * b_s + 1)**3) == 0, "ray deriv den form")
    require(all(int(cf) < 0 for cf in sp.Poly(sp.expand(nr), a_s, b_s).coeffs()), "ray deriv num < 0")
    require(all(int(cf) > 0 for cf in sp.Poly(sp.expand(dr), a_s, b_s).coeffs()), "ray deriv den > 0")
    # Symmetric-variable proof of rho(a, b) <= 3/16 for a, b >= 1
    sv, pv_s = sp.symbols("sv pv_s")
    rho_sp = (1 + sv) * (1 + sv + pv_s) / ((1 + sv)**2 - pv_s)**2
    require(sp.cancel(rho_sp.subs({sv: a_s + b_s, pv_s: a_s * b_s}) - rho_ab) == 0, "rho(s,p)")
    require(sp.cancel(rho_sp.subs(pv_s, sv**2 / 4) - 4 * (sv + 1) / (3 * sv + 2)**2) == 0, "rho(s,s^2/4)")
    require(
        sp.cancel(R(3, 16) - 4 * (sv + 1) / (3 * sv + 2)**2
                  - (sv - 2) * (27 * sv + 26) / (16 * (3 * sv + 2)**2)) == 0,
        "3/16 - rho(s,s^2/4)",
    )
    # 3/16 - rho(1+u, 1+v) >= 0 for u, v >= 0 with equality iff u = v = 0
    n3, d3 = sp.fraction(sp.together((R(3, 16) - rho_ab).subs({a_s: 1 + u_s, b_s: 1 + v_s})))
    p_n3 = sp.Poly(sp.expand(n3), u_s, v_s)
    require(int(n3.subs({u_s: 0, v_s: 0})) == 0, "3/16 tight at (1,1)")
    require(all(int(cf) > 0 for cf in p_n3.coeffs()), "3/16 - rho num > 0")
    require(all(int(cf) > 0 for cf in sp.Poly(sp.expand(d3), u_s, v_s).coeffs()), "3/16 - rho den > 0")
    require(int(p_n3.coeff_monomial(u_s)) > 0 and int(p_n3.coeff_monomial(v_s)) > 0, "3/16 strict")
    # Symmetric square-rho family a = b = (s^2 - 1)/2
    ss = sp.Symbol("ss")
    require(sp.cancel(rho_ab.subs({a_s: (ss**2 - 1) / 2, b_s: (ss**2 - 1) / 2}) - (2 * ss / (3 * ss**2 - 1))**2) == 0,
            "symmetric square rho")

    def first_res(rv, kmax):
        pn, qn = int(rv.p), int(rv.q)
        for kk in range(1, kmax + 1):
            if (qn * kk * (kk + 1)) % pn == 0:
                mm = (qn * kk * (kk + 1)) // pn
                si, ex = sp.integer_nthroot(4 * mm + 1, 2)
                if ex and (int(si) - 1) % 2 == 0:
                    return (kk, (int(si) - 1) // 2)
        return None

    def all_square_res(m, n):
        disc = n * n - m * m
        lim, _ = sp.integer_nthroot(disc, 2)
        sols = []
        for d in range(1, int(lim) + 1):
            if disc % d == 0:
                e = disc // d
                if (d + e) % (2 * n) == 0 and (e - d) % (2 * m) == 0:
                    xk = (d + e) // (2 * n)
                    yl = (e - d) // (2 * m)
                    if xk % 2 == 1 and yl % 2 == 1 and xk >= 3:
                        sols.append(((xk - 1) // 2, (yl - 1) // 2))
        return sols

    require(rho_ab.subs({a_s: 1, b_s: 1}) == R(3, 16) and first_res(R(3, 16), 30) == (27, 63), "p=(-1,-1,4)")
    require(rho_ab.subs({a_s: 3, b_s: 3}) == R(7, 100) and first_res(R(7, 100), 10) == (6, 24), "p=(-3,-3,8)")
    require(rho_ab.subs({a_s: 5, b_s: 9}) == R(1, 36) and all_square_res(1, 6) == [(1, 8)], "p=(-5,-9,16)")
    require(rho_ab.subs({a_s: 2, b_s: 5}) == R(4, 81) and all_square_res(2, 9) == [], "p=(-2,-5,9) excluded")
    require(rho_ab.subs({a_s: 4, b_s: 4}) == R(9, 169) and all_square_res(3, 13) == [], "p=(-4,-4,10) excluded")
    require(rho_ab.subs({a_s: 1, b_s: 7}) == R(36, 1369) and all_square_res(6, 37) == [], "p=(-1,-7,10) excluded")
    print("[PASS] 4.2 O(r^k) PDE, Heron, dipole bijection, ray monotonicity, 3/16 bound, integer examples")


def section5_theorem4():
    print("=== Section 5: Theorem 4 (separable toric Kahler base exclusion) ===")
    u01, u02, v01, v02, b1, b2, c1, c2, xi, et = sp.symbols("u01 u02 v01 v02 b1 b2 c1 c2 xi et")
    g11, g12, g22 = sp.symbols("G11 G12 G22")
    def qform(v, w):
        return g11 * v[1] * w[1] - g12 * (v[0] * w[1] + v[1] * w[0]) + g22 * v[0] * w[0]
    def br(v, w):
        return v[0] * w[1] - v[1] * w[0]
    u0, v0, b, c = (u01, u02), (v01, v02), (b1, b2), (c1, c2)
    x = tuple(c[i] + u0[i] * xi + v0[i] * et + b[i] * xi * et for i in range(2))
    p = tuple(sp.diff(x[i], xi) for i in range(2))
    q = tuple(sp.diff(x[i], et) for i in range(2))
    xmc = tuple(x[i] - c[i] for i in range(2))
    require(sp.expand(qform(p, q) - (qform(u0, v0) + qform(xmc, b))) == 0, "unified Q(p,q)")
    d1 = u01 * v01 - c1 * b1
    d12 = u01 * v02 + u02 * v01 - c1 * b2 - c2 * b1
    d2 = u02 * v02 - c2 * b2
    require(
        sp.expand(qform(p, q) - (g11 * (d2 + b2 * x[1]) - g12 * (d12 + b2 * x[0] + b1 * x[1])
                                 + g22 * (d1 + b1 * x[0]))) == 0,
        "Q(p,q) expanded",
    )
    require(sp.expand((d12**2 - 4 * d1 * d2).subs({b1: 0, b2: 0}) - br(u0, v0)**2) == 0, "Omega^2 at b=0")
    gm = sp.Matrix([[g11, g12], [g12, g22]])
    hd = (sp.Matrix([q[1], -q[0]]).T * gm * sp.Matrix([-p[1], p[0]]))[0]
    require(sp.expand(hd + qform(p, q)) == 0, "Omega^2 h(dxi,deta) = -Q(p,q)")

    # h_tilde(dx_i, dx_j) = h_tilde(K_i, K_j) for both sgn(f) = +-1
    for sgn in (1, -1):
        jm = sp.Matrix([[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, -sgn], [0, 0, sgn, 0]])
        require(jm.T == -jm and jm.T * jm == I4, f"J^1 orthogonal sgn={sgn}")

    # LNO (3.28) det G = N^2 F G for PT, CT, OT
    ff, gg = sp.symbols("F G")
    for name, av, atv, bv, sig in (
        ("PT", (u01, u02), (v01, v02), (0, 0), sp.Integer(1)),
        ("CT", (u01, u02), (0, 0), (b1, b2), xi),
        ("OT", (0, 0), (v01, v02), (b1, b2), xi - et),
    ):
        pv = [av[i] + atv[i] + bv[i] * et for i in range(2)]
        qv = [atv[i] + bv[i] * xi for i in range(2)]
        nv = br(av, atv) if name == "PT" else (br(av, bv) if name == "CT" else br(atv, bv))
        require(sp.expand(br(pv, qv) - nv * sig) == 0, f"LNO {name} Omega")
        lmat = sp.Matrix([[ff / sig * pv[i] * pv[j] + gg / sig * qv[i] * qv[j] for j in range(2)] for i in range(2)])
        require(sp.cancel(lmat.det() - nv**2 * ff * gg) == 0, f"LNO {name} det G = N^2 F G")

    # Leading coefficients of G_B and x_i (valid for both signs of d0 and r)
    k, phi0, r2, d0, pl, us, sn = sp.symbols("k Phi0 R2 d0 Pl u sn")
    h1_0 = -phi0
    h2_k = -d0 * us / (k * phi0)
    z2_k = h2_k / h1_0
    c2_u = z2_k / (k + 1)
    gb11 = phi0**2 / (d0 * pl)
    gb12 = h1_0 * h2_k / (d0 * pl)
    gb22 = d0 * r2**2 * sn**2 * pl + h2_k**2 / (d0 * pl)
    require(sp.cancel(gb11 * c2_u - gb12 + us / ((k + 1) * pl)) == 0, "O(r^2) b2 coeff")
    require(sp.cancel(-gb12 * c2_u + gb22 - d0 * (r2**2 * sn**2 * pl + us**2 / (k * (k + 1) * phi0**2 * pl))) == 0,
            "O(r^{k+2}) b1 coeff")
    # k = 1 polynomial leading coeff and l = 1..5 (l = 1 is negative control: poly == 1)
    ell_s, kap, ct = sp.symbols("ell kap ct")
    require(sp.expand(kap**2 * (ell_s * (ell_s + 1) / 2 - ell_s**2) + R(1, 2) * ell_s * (ell_s - 1) * kap**2) == 0,
            "c^{2l} leading coeff")
    for ell in range(1, 6):
        ple = sp.legendre(ell, ct)
        plp = sp.diff(ple, ct)
        poly = sp.expand(R(ell * (ell + 1), 2) * ple**2 + (1 - ct**2) * plp**2)
        if ell == 1:
            require(poly == 1 and plp == 1, "l=1 control")
        else:
            require(int(sp.Poly(poly, ct).degree()) == 2 * ell, f"l={ell} deg 2l")
            require(int(sp.Poly(plp, ct).degree()) == ell - 1, f"l={ell} deg l-1")

    # Negative/consistency control: k = 0 KL (104) NHG is Calabi-toric with b = (1, 0)
    r, y, a0, ac, s, pp = sp.symbols("r y a0 ac s P")
    ng11 = (2 * pp + (y - a0)**2) / s**2
    ng12 = -ac * (y - a0) / s**2
    ng22 = (2 * pp + ac**2) / s**2
    nh1, nh2, ndl = -ng11 / s, -ng12 / s, -ac / s**2
    nz1, nz2 = (y - a0) / s, -ac / s
    require(sp.cancel(nh1 * nz2 - nh2 * nz1 - ndl * (-2 * pp / s**2)) == 0, "KL (104) J^1(Vt,U)=0")
    ngb12 = r * (ndl * ng12 + nh1 * nh2 / ndl)
    ngb22 = r * (ndl * ng22 + nh2**2 / ndl)
    require(sp.cancel(-ngb12 * (r * nz2) + ngb22 * (r * nz1)) == 0, "KL (104) CT Q(x,b)=0")
    print("[PASS] 5.1-5.2 Unified Q(p,q)=0, LNO N^2, k=1 Legendre (l=1 control), k=0 CT control")


def section6_proposition5(kern):
    print("=== Section 6: Proposition 5 (full 5D linearized resonant mode, g=1, d0=1) ===")
    k, x1, x2, x3, xt, lam, r2, r, rk, sn, cs, y, yp = sp.symbols(
        "k X1 X2 X3 X lam R2 r rk sn cs Y Yp"
    )
    xs = [x1, x2, x3]
    x_expr = x1 + x2 + x3
    lam_expr = x1**2 + x2**2 + x3**2 - 2 * (x1 * x2 + x2 * x3 + x3 * x1)
    lval = k * (k + 1) * xt**2 / lam
    tfn = -lval * y - 2 * (cs / sn) * yp

    def dmu(mu, expr):
        if expr == 0 or mu in (0, 2, 4):
            return sp.Integer(0)
        if mu == 1:
            return sp.diff(expr, r) + sp.diff(expr, rk) * (k * rk / r)
        return (sp.diff(expr, sn) * cs - sp.diff(expr, cs) * sn
                + sp.diff(expr, y) * yp + sp.diff(expr, yp) * (-(cs / sn) * yp - lval * y))

    allowed_den_bases = {k, 2 * k + 1, r2, xt, x1, x2, x3, lam, r, sn}

    def safe_numer(val):
        num_v, den_v = sp.fraction(sp.together(val))
        den_ok = all(
            ((isinstance(base, sp.Integer) and int(base) != 0) or (base in allowed_den_bases))
            and isinstance(exp, sp.Integer)
            and int(exp) > 0
            for base, exp in den_v.as_powers_dict().items()
        )
        require(den_ok, f"is_zero_mod denominator nonzero: {den_v}")
        return sp.expand(num_v)

    def is_zero_mod(expr):
        if expr == 0:
            return True
        num = safe_numer(expr)
        if num == 0:
            return True
        if num.has(cs):
            p = sp.Poly(num, cs)
            num = sp.expand(sum(cf * (cs if d % 2 else 1) * (1 - sn**2)**(d // 2) for (d,), cf in p.terms()))
        if num == 0:
            return True
        if num.has(r2):
            p = sp.Poly(num, r2)
            acc = sum(cf * (r2 if d % 2 else 1) / lam**(d // 2) for (d,), cf in p.terms())
            num = safe_numer(acc)
        if num == 0:
            return True
        num = sp.expand(num.subs({xt: x_expr, lam: lam_expr}))
        if num == 0:
            return True
        num = safe_numer(num.subs(x3, sp.Integer(1) / (x1 * x2)))
        return num == 0

    h_p = -sp.Integer(1) / (k * xt)
    z1o = sp.Integer(1) / (k * xt**2)
    delta = -lam / (2 * k * (2 * k + 1) * xt**3)
    su = -sp.Integer(1) / ((2 * k + 1) * xt**2 * r2)
    sw = R(3, 2) * (k + 1) / ((2 * k + 1) * xt)
    ae = [xs[i] * ((k + 1) * xt - 2 * xs[i]) / (k * (2 * k + 1) * xt**3) for i in range(3)]
    az = [-xs[i] * (k + 1) / ((2 * k + 1) * xt) for i in range(3)]

    e0 = sp.Matrix([
        [1, 0, 0, 0, 0],
        [0, 1, -r * xt, 0, 0],
        [0, 0, 0, r2, 0],
        [0, 0, 0, 0, -r2 * sn],
        [0, 0, 1, 0, 0],
    ])
    e1 = rk * sp.Matrix([
        [0, 0, 0, 0, 0],
        [0, 0, 0, 0, r * h_p * sn * yp],
        [0, 0, 0, 0, r2 * sn * (delta * tfn + sw * y)],
        [0, 0, -su * yp, -r2 * (delta * tfn - sw * y), 0],
        [0, 0, 0, 0, z1o * sn * yp],
    ])
    ei0 = sp.Matrix([
        [1, 0, 0, 0, 0],
        [0, 1, 0, 0, r * xt],
        [0, 0, 0, 0, 1],
        [0, 0, sp.Integer(1) / r2, 0, 0],
        [0, 0, 0, -sp.Integer(1) / (r2 * sn), 0],
    ])
    require(e0 * ei0 == sp.eye(5), "e0 * ei0 = I")
    ei1 = -ei0 * e1 * ei0
    require(sp.expand((ei0 * e1).trace()) == 0, "tr(ei0 e1) = 0")

    def to_frame(t0, t1):
        m0 = ei0.T * t0 * ei0
        m1 = ei1.T * t0 * ei0 + ei0.T * t0 * ei1 + ei0.T * t1 * ei0
        return m0, m1

    cu0, cu1 = [], []
    for d in range(5):
        de0 = sp.Matrix([[dmu(mu, e0[d, nu]) - dmu(nu, e0[d, mu]) for nu in range(5)] for mu in range(5)])
        de1 = sp.Matrix([[dmu(mu, e1[d, nu]) - dmu(nu, e1[d, mu]) for nu in range(5)] for mu in range(5)])
        c0, c1 = to_frame(de0, de1)
        cu0.append(c0)
        cu1.append(c1)

    def make_om(cu):
        def cl(a, b, c):
            return sum(ETA[a, d] * cu[d][b, c] for d in range(5) if ETA[a, d] != 0)
        return [[[R(1, 2) * (cl(c, a, b) - cl(b, a, c) - cl(a, b, c))
                  for c in range(5)] for b in range(5)] for a in range(5)]

    om0, om1 = make_om(cu0), make_om(cu1)
    a0 = [[0, 0, 0, 0, -xs[i] * (xt - 2 * xs[i]) * cs / lam] for i in range(3)]
    a1 = [[rk * r * xs[i] * y, 0, rk * az[i] * y, rk * ae[i] * yp, 0] for i in range(3)]
    f0c = [sp.Matrix([[dmu(mu, a0[i][nu]) - dmu(nu, a0[i][mu]) for nu in range(5)] for mu in range(5)]) for i in range(3)]
    f1c = [sp.Matrix([[dmu(mu, a1[i][nu]) - dmu(nu, a1[i][mu]) for nu in range(5)] for mu in range(5)]) for i in range(3)]
    f0f, f1f = zip(*(to_frame(f0c[i], f1c[i]) for i in range(3)))
    ar0c = [sum(a0[i][mu] for i in range(3)) for mu in range(5)]
    ar1c = [sum(a1[i][mu] for i in range(3)) for mu in range(5)]
    ar0f = [sum(ar0c[mu] * ei0[mu, a] for mu in range(5)) for a in range(5)]
    ar1f = [sum(ar0c[mu] * ei1[mu, a] + ar1c[mu] * ei0[mu, a] for mu in range(5)) for a in range(5)]
    fg0 = sp.Matrix([[R(1, 3) * sum(f0f[i][a, b] / xs[i] for i in range(3)) for b in range(5)] for a in range(5)])
    fg1 = sp.Matrix([[R(1, 3) * sum(f1f[i][a, b] / xs[i] for i in range(3)) for b in range(5)] for a in range(5)])
    phi_k = xt / 3

    def conn(a, om, fg, ar, with_phi):
        res = ZERO4
        for b in range(5):
            for c in range(b + 1, 5):
                if om[a][b][c] != 0:
                    res = res + R(1, 2) * om[a][b][c] * gam2u(b, c)
                if fg[b, c] != 0:
                    res = res + fg[b, c] * (kern[(a, b, c)] - kern[(a, c, b)])
        if ar[a] != 0:
            res = res - I * R(1, 2) * ar[a] * I4
        if with_phi:
            res = res + R(1, 2) * phi_k * GAM[a]
        return res

    eps0 = sp.Matrix([0, 0, 1, 0])
    eps1 = sp.Matrix([I * r * rk * y / S2, 0, 0, 0])
    for a in range(5):
        d0_op = conn(a, om0, fg0, ar0f, True)
        d1_op = conn(a, om1, fg1, ar1f, False)
        r0 = d0_op * eps0
        de_a = sp.Matrix([sum(ei0[mu, a] * dmu(mu, eps1[q]) for mu in range(5)) for q in range(4)])
        r1 = de_a + d0_op * eps1 + d1_op * eps0
        for q in range(4):
            require(is_zero_mod(r0[q]), f"gravitino O(1) ({a},{q})")
            require(is_zero_mod(r1[q]), f"gravitino O(eps) ({a},{q})")
    for idx in range(3):
        ci = R(2, 3) * xs[idx]**2 - R(2, 3) * xs[idx] * phi_k
        ao0 = -6 * I * ci * I4
        ao1 = ZERO4
        for b in range(5):
            for c in range(b + 1, 5):
                g0 = f0f[idx][b, c] - xs[idx] * fg0[b, c]
                g1 = f1f[idx][b, c] - xs[idx] * fg1[b, c]
                if g0 != 0:
                    ao0 = ao0 + 2 * g0 * gam2u(b, c)
                if g1 != 0:
                    ao1 = ao1 + 2 * g1 * gam2u(b, c)
        r0 = ao0 * eps0
        r1 = ao0 * eps1 + ao1 * eps0
        for q in range(4):
            require(is_zero_mod(r0[q]), f"dilatino O(1) ({idx},{q})")
            require(is_zero_mod(r1[q]), f"dilatino O(eps) ({idx},{q})")
    print("[PASS] 6.1 Full 5D gravitino (20) and dilatino (12) KSEs at O(1) and O(eps)")

    # 6.2 Metric match, direct 4-form Maxwell (15), Einstein (15), scalar EOM, circularity
    g0m = (e0.T * ETA * e0).subs(r2**2, sp.Integer(1) / lam)
    g1m = sp.Matrix([[sp.cancel((e1.T * ETA * e0 + e0.T * ETA * e1)[a, b]).subs(r2**2, sp.Integer(1) / lam)
                      for b in range(5)] for a in range(5)])
    require((not g0m.has(r2)) and (not g1m.has(r2)), "no leftover R2 in g0, g1")
    g1_exp = sp.zeros(5, 5)
    g1_exp[0, 4] = g1_exp[4, 0] = -rk * r / (k * xt) * sn * yp
    g1_exp[2, 4] = g1_exp[4, 2] = rk * (k + 1) / (k * (2 * k + 1) * xt**2) * sn * yp
    g1_exp[3, 4] = g1_exp[4, 3] = -rk / (k * (2 * k + 1) * xt**3) * sn * tfn
    for a in range(5):
        for b in range(a, 5):
            require(sp.cancel(g1m[a, b] - g1_exp[a, b]) == 0, f"g1_{{{a},{b}}}")
    require(g1m == g1m.T, "g1 symmetric")
    g0i = sp.Matrix([
        [0, 1, 0, 0, 0],
        [1, r**2 * xt**2, r * xt, 0, 0],
        [0, r * xt, 1, 0, 0],
        [0, 0, 0, lam, 0],
        [0, 0, 0, 0, lam / sn**2],
    ])
    require(g0m * g0i == sp.eye(5), "g0 * g0i = I")
    g1i = -g0i * g1m * g0i
    sg = sn / lam
    fu0 = [g0i * f0c[i] * g0i for i in range(3)]
    fu1 = [g1i * f0c[i] * g0i + g0i * f0c[i] * g1i + g0i * f1c[i] * g0i for i in range(3)]

    def star2(fu, a, b, c):
        res = sp.Integer(0)
        for d, e in itertools.combinations(range(5), 2):
            lv = int(sp.LeviCivita(a, b, c, d, e))
            if lv != 0 and fu[d, e] != 0:
                res = res + lv * sg * fu[d, e]
        return res

    def wedge22(pm, qm, quad):
        a, b, c, d = quad
        return (pm[a, b] * qm[c, d] - pm[a, c] * qm[b, d] + pm[a, d] * qm[b, c]
                + pm[c, d] * qm[a, b] - pm[b, d] * qm[a, c] + pm[b, c] * qm[a, d])

    for i in range(3):
        j, m = (i + 1) % 3, (i + 2) % 3
        qi = sp.Integer(1) / (2 * xs[i]**2)
        for quad in itertools.combinations(range(5), 4):
            a, b, c, d = quad
            ds0 = (dmu(a, star2(fu0[i], b, c, d)) - dmu(b, star2(fu0[i], a, c, d))
                   + dmu(c, star2(fu0[i], a, b, d)) - dmu(d, star2(fu0[i], a, b, c)))
            ds1 = (dmu(a, star2(fu1[i], b, c, d)) - dmu(b, star2(fu1[i], a, c, d))
                   + dmu(c, star2(fu1[i], a, b, d)) - dmu(d, star2(fu1[i], a, b, c)))
            ff1 = R(1, 2) * (wedge22(f0c[j], f1c[m], quad) + wedge22(f1c[j], f0c[m], quad))
            require(is_zero_mod(qi * ds0 + R(1, 2) * wedge22(f0c[j], f0c[m], quad)), f"Max O(1) {i} {quad}")
            require(is_zero_mod(qi * ds1 + ff1), f"Max O(eps) {i} {quad}")
            if i == 0 and quad == (1, 2, 3, 4):
                # Negative control: flipping the Chern-Simons sign gives a nonzero residual
                require(not is_zero_mod(qi * ds1 - ff1), "Max CS-sign negative control")

    dg0 = [[[dmu(a, g0m[b, c]) for c in range(5)] for b in range(5)] for a in range(5)]
    dg1 = [[[dmu(a, g1m[b, c]) for c in range(5)] for b in range(5)] for a in range(5)]
    ch0 = [[[R(1, 2) * sum(g0i[a, d] * (dg0[b][c][d] + dg0[c][b][d] - dg0[d][b][c]) for d in range(5))
            for c in range(5)] for b in range(5)] for a in range(5)]
    ch1 = [[[R(1, 2) * sum(
                g1i[a, d] * (dg0[b][c][d] + dg0[c][b][d] - dg0[d][b][c])
                + g0i[a, d] * (dg1[b][c][d] + dg1[c][b][d] - dg1[d][b][c])
                for d in range(5))
            for c in range(5)] for b in range(5)] for a in range(5)]
    qf2_0 = sum((sp.Integer(1) / (2 * xs[i]**2)) * 2 * f0c[i][3, 4] * fu0[i][3, 4] for i in range(3))
    chi2u = (xt**2 - lam) / 2
    for b in range(5):
        for c in range(b, 5):
            ric0 = (sum(dmu(a, ch0[a][b][c]) - dmu(c, ch0[a][b][a]) for a in range(5))
                    + sum(ch0[a][a][d] * ch0[d][b][c] - ch0[a][c][d] * ch0[d][b][a]
                          for a in range(5) for d in range(5)))
            ff0 = sum((sp.Integer(1) / (2 * xs[i]**2)) * f0c[i][b, d] * f0c[i][c, e] * g0i[d, e]
                      for i in range(3) for d in range(5) for e in range(5))
            require(is_zero_mod(ric0 - ff0 + (R(1, 6) * qf2_0 + R(2, 3) * chi2u) * g0m[b, c]),
                    f"Ein O(1) ({b},{c})")
            ric1 = (sum(dmu(a, ch1[a][b][c]) - dmu(c, ch1[a][b][a]) for a in range(5))
                    + sum(ch0[a][a][d] * ch1[d][b][c] + ch1[a][a][d] * ch0[d][b][c]
                          - ch0[a][c][d] * ch1[d][b][a] - ch1[a][c][d] * ch0[d][b][a]
                          for a in range(5) for d in range(5)))
            ff1 = sum((sp.Integer(1) / (2 * xs[i]**2)) * (
                f1c[i][b, d] * f0c[i][c, e] * g0i[d, e]
                + f0c[i][b, d] * f1c[i][c, e] * g0i[d, e]
                + f0c[i][b, d] * f0c[i][c, e] * g1i[d, e]
            ) for i in range(3) for d in range(5) for e in range(5))
            require(is_zero_mod(ric1 - ff1 + (R(1, 6) * qf2_0 + R(2, 3) * chi2u) * g1m[b, c]),
                    f"Ein O(eps) ({b},{c})")

    sc0 = [sp.expand((x_expr - 2 * xs[i])**2 - 4 * (x1 * x2 * x3) / xs[i]) for i in range(3)]
    require(all(sp.expand(sc0[i] - lam_expr) == 0 for i in range(3)), "scalar O(1) = lam")
    for i in range(3):
        for j in range(3):
            ff = sum(f1c[i][a, b] * fu0[j][a, b] + f0c[i][a, b] * fu1[j][a, b]
                     for a in range(5) for b in range(5))
            require(is_zero_mod(ff), f"scalar O(eps) ({i},{j})")

    # Circularity: Frobenius for orthogonal 2-plane to span(d_v, d_z, d_psi) and F^I
    kidx = [0, 2, 4]
    gk0 = sp.Matrix([[g0m[a, b] for b in kidx] for a in kidx])
    gk1 = sp.Matrix([[g1m[a, b] for b in kidx] for a in kidx])
    gk0i = gk0.inv()
    gk1i = -gk0i * gk1 * gk0i
    def ortho_c(p):
        v0 = sp.Matrix([g0m[a, p] for a in kidx])
        v1 = sp.Matrix([g1m[a, p] for a in kidx])
        return -gk0i * v0, -(gk1i * v0 + gk0i * v1)
    c1_0, c1_1 = ortho_c(1)
    c3_0, c3_1 = ortho_c(3)
    for idx in range(3):
        require(is_zero_mod(dmu(1, c3_0[idx]) - dmu(3, c1_0[idx])), f"Frobenius O(1) {idx}")
        require(is_zero_mod(dmu(1, c3_1[idx]) - dmu(3, c1_1[idx])), f"Frobenius O(eps) {idx}")
    w1_0, w1_1 = [0, 1, 0, 0, 0], [0] * 5
    w3_0, w3_1 = [0, 0, 0, 1, 0], [0] * 5
    for idx, a in enumerate(kidx):
        w1_0[a], w1_1[a] = c1_0[idx], c1_1[idx]
        w3_0[a], w3_1[a] = c3_0[idx], c3_1[idx]
    for i in range(3):
        fw0 = sum(f0c[i][a, b] * w1_0[a] * w3_0[b] for a in range(5) for b in range(5))
        require(is_zero_mod(fw0), f"F^{i}(w1,w2) O(1) = 0")
        fw = sum(f1c[i][a, b] * w1_0[a] * w3_0[b] + f0c[i][a, b] * (w1_1[a] * w3_0[b] + w1_0[a] * w3_1[b])
                 for a in range(5) for b in range(5))
        require(is_zero_mod(fw), f"F^{i}(w1,w2) = 0")
        for a in kidx:
            for b in kidx:
                require(f0c[i][a, b] == 0 and f1c[i][a, b] == 0, f"F^{i}({a},{b}) = 0")
    # Negative control: off-resonance L = lval + 1 violates KL (32) (i=1, th-psi)
    require(not is_zero_mod(-z1o * (lval + 1) + (k + 1) / lam), "off-resonance negative control")
    print("[PASS] 6.2 Full 5D Maxwell (15), Einstein (15), scalar EOM, circularity, negative controls")


def main():
    print(f"PC-5378 exact symbolic verifier (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    kern = build_flux_kernel()
    section1_clifford_and_gnc(kern)
    section2_theorem1()
    section3_theorem2()
    section4_theorem3()
    section5_theorem4()
    section6_proposition5(kern)
    print(f"ALL {CHECK_COUNT} CHECKS PASSED")


if __name__ == "__main__":
    main()
