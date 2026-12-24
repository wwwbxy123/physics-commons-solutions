#!/usr/bin/env python3
"""Standalone offline exact and certified-interval verifier for PC-5010.

Uses only Python standard-library fractions/sys, SymPy (exact symbolic and
rational arithmetic), and python-flint (arb/acb ball arithmetic). Contains
no floating-point literals, no float() calls, and no assert statements.
"""

from fractions import Fraction
import sys

import flint
from flint import acb, arb, ctx
import sympy as sp

CHECKS = 0
R = sp.Rational


def require(cond, msg):
    global CHECKS
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECKS += 1


def req_zero(expr, msg, mode="cancel"):
    if mode == "cancel":
        res = sp.cancel(expr)
    elif mode == "expand":
        res = sp.expand(expr)
    elif mode == "trig":
        res = sp.trigsimp(expr)
    elif mode == "simplify":
        res = sp.simplify(expr)
    else:
        raise RuntimeError(f"Unknown mode: {mode}")
    require(res == 0, f"{msg} (got {res})")


def req_mat_zero(mat, msg, mode="cancel"):
    for i in range(mat.rows):
        for j in range(mat.cols):
            req_zero(mat[i, j], f"{msg}[{i},{j}]", mode=mode)


def frac_to_arb(q):
    return arb(q.numerator) / arb(q.denominator)


def bisect_root_decreasing(fn, lo, hi, steps):
    """Bisect a strictly decreasing function with fn(lo) > 0 > fn(hi)."""
    require(fn(frac_to_arb(lo)) > 0, "bisect_dec: fn(lo) not strictly positive")
    require(fn(frac_to_arb(hi)) < 0, "bisect_dec: fn(hi) not strictly negative")
    for _ in range(steps):
        center = (lo + hi) * Fraction(1, 2)
        val = fn(frac_to_arb(center))
        if val > 0:
            lo = center
        elif val < 0:
            hi = center
        else:
            break
    a_lo = frac_to_arb(lo)
    a_hi = frac_to_arb(hi)
    require(fn(a_lo) > 0, "bisect_dec: final fn(lo) not > 0")
    require(fn(a_hi) < 0, "bisect_dec: final fn(hi) not < 0")
    return a_lo.union(a_hi), lo, hi


def ricci_diag(diag_entries, coords):
    """Exact Ricci tensor for a diagonal metric in MTW conventions."""
    n = len(coords)
    gam = [[[sp.Integer(0)] * n for _ in range(n)] for _ in range(n)]
    for l in range(n):
        gl = diag_entries[l]
        for i in range(n):
            for j in range(n):
                term = sp.Integer(0)
                if l == i:
                    term += sp.diff(gl, coords[j])
                if l == j:
                    term += sp.diff(gl, coords[i])
                if i == j:
                    term -= sp.diff(diag_entries[i], coords[l])
                if term != 0:
                    gam[l][i][j] = sp.cancel(term / (2 * gl))
    ric = sp.zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            val = sp.Integer(0)
            for l in range(n):
                val += sp.diff(gam[l][i][j], coords[l]) - sp.diff(gam[l][i][l], coords[j])
                for m in range(n):
                    val += gam[l][l][m] * gam[m][i][j] - gam[l][j][m] * gam[m][i][l]
            val = sp.cancel(sp.expand(val))
            ric[i, j] = val
            ric[j, i] = val
    return ric


def check_section_2():
    print("[Section 2] Linearized force balance, Schur complements, S^1, Kahler BPS")

    # 2.1: General 2-saxion, 2-axion Schur complement & Woodbury identity
    g11, g12, g22 = sp.symbols("g11 g12 g22", real=True)
    m11, m12, m21, m22 = sp.symbols("m11 m12 m21 m22", real=True)
    f11, f12, f22 = sp.symbols("f11 f12 f22", real=True)
    G = sp.Matrix([[g11, g12], [g12, g22]])
    M = sp.Matrix([[m11, m12], [m21, m22]])
    F = sp.Matrix([[f11, f12], [f12, f22]])
    Ginv = G.inv()
    Finv = F.inv()
    Gsch = (G - M * Finv * M.T).applyfunc(sp.cancel)
    Fsch = (F - M.T * Ginv * M).applyfunc(sp.cancel)
    C = (M * Finv).applyfunc(sp.cancel)  # C_{i, a} = M_{ib} f^{ba}
    Gsch_inv = Gsch.inv(method="ADJ").applyfunc(sp.cancel)
    Fsch_inv = Fsch.inv(method="ADJ").applyfunc(sp.cancel)
    g_full = sp.Matrix.vstack(sp.Matrix.hstack(G, M), sp.Matrix.hstack(M.T, F))
    g_inv_pred = sp.Matrix.vstack(
        sp.Matrix.hstack(Gsch_inv, -Gsch_inv * C),
        sp.Matrix.hstack(-C.T * Gsch_inv, Fsch_inv),
    )
    req_mat_zero(g_full * g_inv_pred - sp.eye(4), "block inverse of g_full")
    req_mat_zero(Fsch_inv - (Finv + C.T * Gsch_inv * C), "Woodbury F_Sch^-1")

    # Complex-action instanton I = S(phi) + i q_a theta^a:
    # I_int / D_D = - dI^T g^{-1} dI (use abstract symmetric symbols for Gsch_inv, Finv, C
    # after verifying the block inverse and Woodbury identity above)
    s1, s2, q1, q2 = sp.symbols("s1 s2 q1 q2", real=True)
    h11, h12, h22 = sp.symbols("h11 h12 h22", real=True)
    k11, k12, k22 = sp.symbols("k11 k12 k22", real=True)
    c11, c12, c21, c22 = sp.symbols("c11 c12 c21 c22", real=True)
    Hs = sp.Matrix([[h11, h12], [h12, h22]])
    Ks_m = sp.Matrix([[k11, k12], [k12, k22]])
    Cs = sp.Matrix([[c11, c12], [c21, c22]])
    Fs_inv = Ks_m + Cs.T * Hs * Cs
    gi_sym = sp.Matrix.vstack(
        sp.Matrix.hstack(Hs, -Hs * Cs),
        sp.Matrix.hstack(-Cs.T * Hs, Fs_inv),
    )
    ds = sp.Matrix([s1, s2])
    qv = sp.Matrix([q1, q2])
    dI = sp.Matrix([s1, s2, sp.I * q1, sp.I * q2])
    re_pred = (qv.T * Fs_inv * qv - ds.T * Hs * ds)[0]
    im_pred = 2 * (ds.T * Hs * Cs * qv)[0]
    val_I = -(dI.T * gi_sym * dI)[0]
    req_zero(val_I - (re_pred + sp.I * im_pred), "complex-action I_int Re/Im", mode="expand")

    # Dual-frame effective scalar coupling (dS - i C q) + H_{D-1} term:
    jeff = ds - sp.I * Cs * qv
    val_dual = (qv.T * Ks_m * qv - jeff.T * Hs * jeff)[0]
    req_zero(val_dual - (re_pred + sp.I * im_pred), "dual-frame instanton I_int", mode="expand")

    # Completing the square for G dphi^2 + 2 M dphi dtheta + f dtheta^2
    dp1, dp2, dt1, dt2 = sp.symbols("dp1 dp2 dt1 dt2", real=True)
    dp = sp.Matrix([dp1, dp2])
    dt = sp.Matrix([dt1, dt2])
    Dth = dt + C.T * dp
    req_zero(
        (dp.T * G * dp + 2 * dp.T * M * dt + dt.T * F * dt)[0]
        - (dp.T * Gsch * dp + Dth.T * F * Dth)[0],
        "Kaluza-Klein square completion for M_{ia}",
    )

    # S^1 reduction from D+1 to D (D >= 3):
    # ds_{D+1}^2 = exp(2 a sig) ds_D^2 + exp(2 b sig) dy^2
    # Einstein frame: (D-2) a + b = 0; canonical radion:
    # (1/2) [ (D-1)(D-2) a^2 + 2(D-1) a b ] = -(1/2) => -(D-1)(D-2) a^2 = -1
    # Check: (D-1) a ((D-2) a + 2 b) = (D-1) a (-(D-2) a) = -(D-1)(D-2) a^2
    D = sp.symbols("D", integer=True, positive=True)
    a_kk = -1 / sp.sqrt((D - 1) * (D - 2))
    b_kk = sp.sqrt(D - 2) / sp.sqrt(D - 1)
    req_zero((D - 2) * a_kk + b_kk, "S^1 Einstein-frame condition", mode="simplify")
    req_zero((D - 1) * (D - 2) * a_kk**2 - 1, "S^1 canonical radion", mode="simplify")
    # Wrapped particle: S = 2 pi R0 exp(b sig) m => (d_sig log S)^2 = b^2 = (D-2)/(D-1)
    req_zero(b_kk**2 - (D - 2) / (D - 1), "S^1 wrapped particle radion coupling", mode="simplify")
    # Unwrapped (p-1)-brane of worldvolume dim p: T_D = exp(p a sig) T_{D+1}
    p = sp.symbols("p", integer=True)
    grav_Dp1 = p * (D + 1 - 2 - p) / (D + 1 - 2)
    grav_D = p * (D - 2 - p) / (D - 2)
    req_zero(grav_D + (p * a_kk) ** 2 - grav_Dp1, "S^1 unwrapped p-brane RFC", mode="simplify")
    # In D=4, p=2: grav_D = 0, (2 a_kk)^2 = 2/3, f_4^2 ~ exp((D-2)a - b) = exp(-2 b)
    req_zero((2 * a_kk).subs(D, 4) ** 2 - R(2, 3), "5D->4D unwrapped string radion", mode="simplify")
    req_zero(((D - 2) * a_kk - b_kk) + 2 * b_kk, "S^1 axion kinetic exponent", mode="simplify")

    # 2.2: Linearized graviton exchange for parallel strings (p=2) in D dims
    E1, T1, E2, T2 = sp.symbols("E1 T1 E2 T2", real=True)
    # T_{mu nu} = diag(E, -T), eta = diag(-1, 1): T^{mu nu} T_{mu nu} = E1 E2 + T1 T2,
    # T^mu_mu = -E - T.
    P_grav = (E1 * E2 + T1 * T2) - (-E1 - T1) * (-E2 - T2) / (D - 2)
    req_zero(P_grav.subs(D, 4) - (E1 - T1) * (E2 - T2) / 2, "4D non-boost-inv string grav")
    req_zero(
        P_grav.subs({E1: T1, E2: T2}, simultaneous=True) - 2 * (D - 4) * T1 * T2 / (D - 2),
        "D-dim boost-inv string grav",
    )

    # 2.3: 4D N=1 Kahler K(s, z, zbar) with T = s - i a (a = theta/(2pi)), z = x + i y
    Kss, Ksx, Ksy, Kxx, Kyy = sp.symbols("Kss Ksx Ksy Kxx Kyy", real=True)
    # L = -K_{T Tbar} |dT|^2 - (K_{T zbar} dT dzbar + c.c.) - K_{z zbar} |dz|^2
    # Basis (s, x, y, a), M_P = 1:
    g_kah = R(1, 2) * sp.Matrix([
        [Kss, Ksx, Ksy, 0],
        [Ksx, Kxx + Kyy, 0, Ksy],
        [Ksy, 0, Kxx + Kyy, -Ksx],
        [0, Ksy, -Ksx, Kss],
    ])
    g_kah_inv = g_kah.inv()
    dTw = -R(1, 2) * sp.Matrix([Kss, Ksx, Ksy, 0])
    # Moment-map BPS string: ||dT_w||_g^2 = (2 pi f_w)^2 = g_kah[3, 3]
    req_zero((dTw.T * g_kah_inv * dTw)[0] - g_kah[3, 3], "Kahler BPS string ||dT||_g^2")
    req_mat_zero(g_kah_inv * dTw - sp.Matrix([-1, 0, 0, 0]), "Kahler grad T_w = -d_s")
    G3 = g_kah[:3, :3]
    req_zero((dTw[:3, :].T * G3.inv() * dTw[:3, :])[0] - g_kah[3, 3], "Kahler BPS string G3")

    # Holomorphic I(T, z) = 2 pi q T - ln A(z), with d_z ln A = u + i v:
    # d(ln A) = (u + i v)(dx + i dy) = (u dx - v dy) + i (v dx + u dy)
    # S = 2 pi q s - Re ln A, Theta = -2 pi q a - Im ln A
    q, ua, va = sp.symbols("q ua va", real=True)
    dS = sp.Matrix([2 * sp.pi * q, -ua, va, 0])
    dTh = sp.Matrix([0, -va, -ua, -2 * sp.pi * q])
    req_zero((dS.T * g_kah_inv * dS - dTh.T * g_kah_inv * dTh)[0], "Kahler holom ||dS||=||dTh||")
    req_zero((dS.T * g_kah_inv * dTh)[0], "Kahler holom <dS, dTh>=0")
    req_zero((dS.T * g_kah_inv * dTw)[0] + 2 * sp.pi * q, "Kahler <dS, dT_w> = -2pi q")

    # Spurious f^{-1} deficit when A = const and K_{sz} != 0 (in a = theta/(2pi) units,
    # so (2pi)^2 (f_Sch^{-1} - f^{-1}) = g_kah_inv[3,3] - 1/g_kah[3,3]):
    deficit = g_kah_inv[3, 3] - 1 / g_kah[3, 3]
    deficit_pred = 2 * (Ksx**2 + Ksy**2) / (Kss * (Kss * (Kxx + Kyy) - Ksx**2 - Ksy**2))
    req_zero(deficit - deficit_pred, "Kahler f_Sch^-1 - f^-1 deficit")

    # Dropping arg A(z) when Ksx = Ksy = 0:
    # K_{z zbar} = (Kxx + Kyy)/4, so K^{z zbar} |d_z ln A|^2 = 4 (u^2 + v^2)/(Kxx + Kyy)
    dS_blk = (dS.T * g_kah_inv * dS)[0].subs({Ksx: 0, Ksy: 0}, simultaneous=True)
    Q_ax_blk = (2 * sp.pi * q) ** 2 / g_kah[3, 3]
    Kzz_inv_dA2 = 4 * (ua**2 + va**2) / (Kxx + Kyy)
    req_zero(dS_blk - Q_ax_blk - R(1, 2) * Kzz_inv_dA2, "Kahler arg A(z) deficit factor 1/2")

    # Cauchy-Schwarz ceiling factor for ||dK||_g^2 vs K^{I Jbar} K_I K_{Jbar}:
    Ks, Kx, Ky = sp.symbols("Ks Kx Ky", real=True)
    dK_real = sp.Matrix([Ks, Kx, Ky, 0])
    K_herm = R(1, 4) * sp.Matrix([
        [Kss, Ksx + sp.I * Ksy],
        [Ksx - sp.I * Ksy, Kxx + Kyy],
    ])
    K_hol = R(1, 2) * sp.Matrix([Ks, Kx - sp.I * Ky])
    K_ahol = R(1, 2) * sp.Matrix([Ks, Kx + sp.I * Ky])
    # K_herm[I, Jbar] = K_{I Jbar}, so K_herm.inv()[Jbar, I] = K^{I Jbar}
    K_norm_c = (K_ahol.T * K_herm.inv() * K_hol)[0]
    req_zero(R(1, 4) * (dK_real.T * g_kah_inv * dK_real)[0] - R(1, 2) * K_norm_c, "Kahler ||dK||^2 ceiling")
    print("  PASS: Section 2 identities verified.")


def check_section_3():
    print("[Section 3] Optical-distance bounds, instanton hierarchy, multi-center, wormholes")

    # 3.1: (alpha, eta) comparison integrals
    u, a0, eta, kap, MP, L = sp.symbols("u a0 eta kap MP L", positive=True)
    # eta > 0: antiderivative of (1 - eta a0 u / MP)^(1/eta)
    F_pos = -MP * (1 - eta * a0 * u / MP) ** (1 + 1 / eta) / ((1 + eta) * a0)
    req_zero(sp.diff(F_pos, u) - (1 - eta * a0 * u / MP) ** (1 / eta), "eta>0 electric antideriv", mode="simplify")
    req_zero(0 - F_pos.subs(u, 0) - MP / ((1 + eta) * a0), "eta>0 electric bound")
    # eta = -kap in (-1, 0): antiderivative of (1 + kap a0 u / MP)^(-1/kap)
    F_neg = -MP * (1 + kap * a0 * u / MP) ** (1 - 1 / kap) / ((1 - kap) * a0)
    req_zero(sp.diff(F_neg, u) - (1 + kap * a0 * u / MP) ** (-1 / kap), "eta<0 electric antideriv", mode="simplify")
    req_zero(0 - F_neg.subs(u, 0) - MP / ((1 - kap) * a0), "eta<0 electric bound")
    # eta = 0:
    req_zero(sp.integrate(sp.exp(-a0 * u / MP), (u, 0, L)) - (MP / a0) * (1 - sp.exp(-a0 * L / MP)), "eta=0 bound")
    # Magnetic finite-distance wall, eta > 1:
    F_mag = -MP * (1 - eta * a0 * u / MP) ** (1 - 1 / eta) / ((eta - 1) * a0)
    req_zero(sp.diff(F_mag, u) - (1 - eta * a0 * u / MP) ** (-1 / eta), "eta>1 magnetic antideriv", mode="simplify")
    req_zero(0 - F_mag.subs(u, 0) - MP / ((eta - 1) * a0), "eta>1 magnetic bound")

    # Remark 3.1: power-law instanton ODE 2 pi M^2 varphi^{2 gamma} d(varphi)/d(lambda) = -1
    vp, gam_p, M_p = sp.symbols("vp gam_p M_p", positive=True)
    req_zero(
        sp.diff(vp ** (1 + 2 * gam_p) / (1 + 2 * gam_p), vp) - vp ** (2 * gam_p),
        "Remark 3.1 power-law ODE antideriv",
        mode="simplify",
    )
    require(Fraction(1, 2) * Fraction(1, 4) == Fraction(1, 8), "Remark 3.1 8 pi^3 factor")

    # 3.2: Single-dilaton hierarchy c_WH < c_cored < c_ext (x = alpha / alpha_c)
    x, psi0 = sp.symbols("x psi0", positive=True)
    s_cored = sp.exp(-psi0) / x + sp.sinh(psi0)
    req_zero(
        s_cored - ((1 / x - R(1, 2)) * sp.exp(-psi0) + R(1, 2) * sp.exp(psi0)),
        "cored action rewrite",
        mode="simplify",
    )
    psi_min = R(1, 2) * sp.log(2 / x - 1)
    # Substitute x = 1/(1 + y) so 2/x - 1 = 1 + 2 y > 0
    yv = sp.symbols("yv", positive=True)
    req_zero(
        s_cored.rewrite(sp.exp).subs(psi0, psi_min).subs(x, 1 / (1 + yv)) - sp.sqrt(1 + 2 * yv),
        "cored action minimum",
        mode="simplify",
    )
    c_wh = sp.sin(sp.pi * x / 2) / x
    c_co = sp.sqrt(2 / x - 1)
    c_ex = 1 / x
    # C^1 matching at x = 1, distinct C^2 derivatives
    for fn, nm in [(c_wh, "WH"), (c_co, "cored"), (c_ex, "ext")]:
        req_zero(fn.subs(x, 1) - 1, f"{nm}(1)=1", mode="simplify")
        req_zero(sp.diff(fn, x).subs(x, 1) + 1, f"{nm}'(1)=-1", mode="simplify")
    d2_wh = sp.simplify(sp.diff(c_wh, x, 2).subs(x, 1))
    d2_co = sp.simplify(sp.diff(c_co, x, 2).subs(x, 1))
    d2_ex = sp.simplify(sp.diff(c_ex, x, 2).subs(x, 1))
    req_zero(d2_wh - (2 - sp.pi**2 / 4), "c_WH''(1)")
    req_zero(d2_co - 1, "c_cored''(1)")
    req_zero(d2_ex - 2, "c_ext''(1)")
    # Jordan equivalence identity: (2x - x^2) - sin^2(pi x/2) = cos^2(pi x/2) - (1-x)^2
    req_zero(
        (2 * x - x**2) - sp.sin(sp.pi * x / 2) ** 2 - (sp.cos(sp.pi * x / 2) ** 2 - (1 - x) ** 2),
        "Jordan equivalence",
        mode="trig",
    )

    # 3.3: Euclidean 4D H_3 stress-energy cancellation for H_3 = -q * dH
    # For S_E = int sqrt(g) [ (1/2) G |dphi|^2 + (1/12) f^{-2} H_{mnp} H^{mnp} ],
    # T^E_{mu nu} = (2/sqrt(g)) dS_E/dg^{mu nu}
    #   = G d_mu phi d_nu phi + (1/2) f^{-2} H_{mu rho sig} H_{nu}^{rho sig}
    #     - (1/2) g_{mu nu} [ G |dphi|^2 + (1/6) f^{-2} H^2 ]
    h0, h1, h2, h3 = sp.symbols("h0 h1 h2 h3", real=True)
    hv = [h0, h1, h2, h3]
    h2_norm = sum(v**2 for v in hv)
    # In flat R^4, H_{mnp} = -eps_{mnpq} h_q
    for mu in range(4):
        for nu in range(4):
            hh = sp.Integer(0)
            for rho in range(4):
                for sig in range(4):
                    if len({mu, rho, sig}) == 3 and len({nu, rho, sig}) == 3:
                        q_a = next(k for k in range(4) if k not in (mu, rho, sig))
                        q_b = next(k for k in range(4) if k not in (nu, rho, sig))
                        hh += sp.LeviCivita(mu, rho, sig, q_a) * sp.LeviCivita(nu, rho, sig, q_b) * hv[q_a] * hv[q_b]
            delta = 1 if mu == nu else 0
            # With ||dot_phi||_G^2 = Q^2 = 1 (normalized):
            T_E = hv[mu] * hv[nu] + R(1, 2) * hh - R(1, 2) * delta * (h2_norm + h2_norm)
            req_zero(T_E, f"Euclidean extremal instanton T_E[{mu},{nu}]", mode="expand")

    # 3.4(a): Sturm identity on a non-flat 2-saxion metric (hyperbolic plane G = diag(1, exp(2 p1)))
    p1, p2, v1, v2 = sp.symbols("p1 p2 v1 v2", real=True)
    fq = sp.Function("fq")(p1, p2)
    lf = sp.log(fq)
    # G = diag(1, exp(2 p1)): Gamma^1_{22} = -exp(2 p1), Gamma^2_{12} = Gamma^2_{21} = 1
    e2 = sp.exp(2 * p1)
    vnorm2 = v1**2 + e2 * v2**2
    dl1, dl2 = sp.diff(lf, p1), sp.diff(lf, p2)
    gnorm2 = dl1**2 + dl2**2 / e2
    # D dot_phi / dtau = -(1 + vnorm2) grad(log f_q)
    a1 = e2 * v2**2 - (1 + vnorm2) * dl1
    a2 = -2 * v1 * v2 - (1 + vnorm2) * dl2 / e2
    ddot_f = (
        sp.diff(fq, p1, 2) * v1**2
        + 2 * sp.diff(fq, p1, p2) * v1 * v2
        + sp.diff(fq, p2, 2) * v2**2
        + sp.diff(fq, p1) * a1
        + sp.diff(fq, p2) * a2
    )
    hess_lf = (
        sp.diff(lf, p1, 2) * v1**2
        + 2 * (sp.diff(lf, p1, p2) - dl2) * v1 * v2
        + (sp.diff(lf, p2, 2) + e2 * dl1) * v2**2
    )
    vdotg = v1 * dl1 + v2 * dl2
    rhs_sturm = hess_lf - (gnorm2 * vnorm2 - vdotg**2) - gnorm2
    req_zero(ddot_f / fq - rhs_sturm, "Sturm ddot(f_q)/f_q identity on H^2")

    # 3.4(b): Homogeneous K = -log P(s) of degree p: verify Delta tau_WH integral
    # int_1^A da / (a sqrt(a^{2(D-2)} - 1)) = (1/(D-2)) arccos(A^{-(D-2)})
    A_s, n_s = sp.symbols("A_s n_s", positive=True)
    # Substitute A_s = (1 + yv) so A_s > 1
    ant = sp.acos(A_s ** (-n_s)) / n_s
    req_zero(
        sp.diff(ant, A_s) - 1 / (A_s * sp.sqrt(A_s ** (2 * n_s) - 1)),
        "wormhole proper-time antiderivative",
        mode="simplify",
    )

    # 3.4(c): Power-law f = c phi^{-1/3} exact g(cosh^2 t) and arb certification of g_max
    tt = sp.symbols("tt", positive=True)
    gt = R(3, 2) * (sp.sinh(tt) * sp.cosh(tt) + tt) / sp.cosh(tt) ** 3
    ht = 2 - sp.sinh(tt) ** 2 - 3 * tt * sp.tanh(tt)
    # Check integral: phi = phi_0 cosh^3(w), dphi = 3 phi_0 cosh^2(w) sinh(w) dw,
    # sqrt((phi/phi_0)^(2/3) - 1) = sinh(w), int_0^t 3 cosh^2(w) dw = (3/2)(sinh t cosh t + t)
    req_zero(sp.diff(R(3, 2) * (sp.sinh(tt) * sp.cosh(tt) + tt), tt) - 3 * sp.cosh(tt) ** 2, "g(t) integral", mode="trig")
    req_zero(sp.diff(gt, tt) - R(3, 2) * ht / sp.cosh(tt) ** 3, "g'(t) formula", mode="trig")
    req_zero(
        sp.diff(ht, tt) + (sp.sinh(2 * tt) + 3 * sp.tanh(tt) + 3 * tt / sp.cosh(tt) ** 2),
        "h'(t) strictly negative",
        mode="trig",
    )
    req_zero(
        gt - 1 / sp.sinh(tt) + ht / (2 * sp.sinh(tt) * sp.cosh(tt) ** 2),
        "g(t_*) = 1/sinh(t_*) identity",
        mode="trig",
    )

    def h_arb(z):
        sh = z.sinh()
        return arb(2) - sh * sh - arb(3) * z * z.tanh()

    t_ball, _, _ = bisect_root_decreasing(h_arb, Fraction(0, 1), Fraction(1, 1), 120)
    g_max = arb(1) / t_ball.sinh()
    y_star = t_ball.cosh() ** 2
    phi_ratio = t_ball.cosh() ** 3
    dtau_wh = arb.pi() * (arb(3) / arb(2)).sqrt()
    phi_crit = dtau_wh / (arb(2) * g_max)
    x_crit = ((arb(3).sqrt() * phi_crit) / arb(2)).tanh() ** 2
    c_ir = arb(2) * g_max**2 / arb(9)

    require(t_ball > arb("0.73017877453016732412"), "t_* lower bound")
    require(t_ball < arb("0.73017877453016732414"), "t_* upper bound")
    require(g_max > arb("1.25499742511384214919"), "g_max lower bound")
    require(g_max < arb("1.25499742511384214920"), "g_max upper bound")
    require(phi_crit > arb("1.53293122897705065621"), "phi_crit lower")
    require(phi_crit < arb("1.53293122897705065622"), "phi_crit upper")
    require(x_crit > arb("0.75455469130791244230"), "x_crit lower")
    require(x_crit < arb("0.75455469130791244231"), "x_crit upper")
    require(c_ir > arb("0.35000411934274974071"), "2g^2/9 lower")
    require(c_ir < arb("0.35000411934274974072"), "2g^2/9 upper")
    require(arb(2) * g_max < arb(2) * arb(3).sqrt(), "2 g_max < 2 sqrt(3)")
    print(f"  t_*      = {t_ball.str(25)}")
    print(f"  y_*      = {y_star.str(25)}")
    print(f"  cosh^3   = {phi_ratio.str(25)}")
    print(f"  g_max    = {g_max.str(25)}")
    print(f"  2*g_max  = {(arb(2) * g_max).str(25)}")
    print(f"  phi_crit = {phi_crit.str(25)}")
    print(f"  x_crit   = {x_crit.str(25)}")
    print(f"  2g^2/9   = {c_ir.str(25)}")
    print("  PASS: Section 3 identities and arb bounds verified.")


def check_section_4():
    print("[Section 4] 4D nonlinear codim-2 strings, Komar-Pohozaev, HJ RG, Lax-Oleinik")

    # 4.1: Exact ISO(1,1) x SO(2) Einstein tensor & GHY-reduced 1D action
    t, y, u, ph = sp.symbols("t y u ph", real=True)
    A = sp.Function("A")(u)
    B = sp.Function("B")(u)
    N = sp.Function("N")(u)  # radial lapse: ds^2 = e^{2A}(-dt^2+dy^2) + e^{2B}(N^2 du^2 + dph^2)
    diag_g = [-sp.exp(2 * A), sp.exp(2 * A), N**2 * sp.exp(2 * B), sp.exp(2 * B)]
    ric = ricci_diag(diag_g, [t, y, u, ph])
    for i in range(4):
        for j in range(4):
            if i != j:
                req_zero(ric[i, j], f"ISO(1,1)xSO(2) Ric[{i},{j}]")
    R_up = [sp.cancel(ric[i, i] / diag_g[i]) for i in range(4)]
    Rsc = sum(R_up)
    # Check at N = 1:
    subN1 = {N.diff(u, 2): 0, N.diff(u): 0, N: 1}
    Ap, App = A.diff(u), A.diff(u, 2)
    Bp, Bpp = B.diff(u), B.diff(u, 2)
    req_zero(sp.exp(2 * B) * R_up[0].subs(subN1, simultaneous=True) + (App + 2 * Ap**2), "R^t_t")
    req_zero(sp.exp(2 * B) * R_up[3].subs(subN1, simultaneous=True) + (Bpp + 2 * Ap * Bp), "R^ph_ph")
    req_zero(sp.exp(2 * B) * (R_up[0] - Rsc / 2).subs(subN1, simultaneous=True) - (App + Ap**2 + Bpp), "G^t_t")
    req_zero(sp.exp(2 * B) * (R_up[2] - Rsc / 2).subs(subN1, simultaneous=True) - (Ap**2 + 2 * Ap * Bp), "G^u_u")

    # GHY-reduced 1D gravitational action with lapse N > 0:
    # sqrt(-g) = N e^{2A+2B}, sqrt(-h) = e^{2A+B}, n^u = e^{-B}/N, K = (2 A' + B') e^{-B}/N
    sqrtg = N * sp.exp(2 * A + 2 * B)
    sqrth_K = sp.exp(2 * A) * (2 * Ap + Bp) / N
    L_grav = sqrtg * Rsc + 2 * sp.diff(sqrth_K, u)
    req_zero(L_grav - sp.exp(2 * A) * (2 * Ap**2 + 4 * Ap * Bp) / N, "1D EH+GHY Lagrangian")

    # 4.2(a): Canonical momenta and exact 4D gravitational radial HJ PDE
    # S_1D / (int dt dy) = int du [ pi M_P^2 (W'^2/(2W) + 2 W' B') / N
    #   - pi W G phi'^2 / N - pi N W f_w^2 ]
    # With I = -S_on-shell (so S_core = -int dt dy W T(phi, B), and subtracting
    # flat-cylinder GHY 2 pi M_P^2 W gives I(W, B, phi) = W (T(phi, B) - 2 pi M_P^2)):
    W, Wp, Bps, phip, MP, fw, T, dBT, dphiT, Nv = sp.symbols(
        "W Wp Bps phip MP fw T dBT dphiT Nv", real=True
    )
    # Verify (2 A'^2 + 4 A' B') W = W'^2/(2W) + 2 W' B' with A' = W'/(2W)
    req_zero(W * (2 * (Wp / (2 * W)) ** 2 + 4 * (Wp / (2 * W)) * Bps) - (Wp**2 / (2 * W) + 2 * Wp * Bps), "W-form L_grav")
    # L_E_1D = -L_1D (so I = int L_E_1D du, dI/dq = p_q = dL_E_1D/dq')
    LE = (
        -sp.pi * MP**2 * (Wp**2 / (2 * W) + 2 * Wp * Bps) / Nv
        + sp.pi * W * phip**2 / Nv
        + sp.pi * Nv * W * fw**2
    )
    pW = sp.diff(LE, Wp)
    pB = sp.diff(LE, Bps)
    pphi = sp.diff(LE, phip)
    # Invert momenta at Nv = 1:
    # pB = -2 pi M_P^2 W' => W' = -pB / (2 pi M_P^2)
    # pW = -pi M_P^2 (W'/W + 2 B') => B' = -pW / (2 pi M_P^2) - W'/(2W)
    # pphi = 2 pi W phi' => phi' = pphi / (2 pi W)
    # With I = W (T - 2 pi M_P^2): pW = T - 2 pi M_P^2, pB = W dBT, pphi = W dphiT
    pW_val = T - 2 * sp.pi * MP**2
    pB_val = W * dBT
    pphi_val = W * dphiT
    Wp_sol = -pB_val / (2 * sp.pi * MP**2)
    Bp_sol = -pW_val / (2 * sp.pi * MP**2) - Wp_sol / (2 * W)
    phip_sol = pphi_val / (2 * sp.pi * W)
    sub_vel = {Wp: Wp_sol, Bps: Bp_sol, phip: phip_sol, Nv: 1}
    req_zero(pW.subs(sub_vel, simultaneous=True) - pW_val, "HJ momentum p_W")
    req_zero(pB.subs(sub_vel, simultaneous=True) - pB_val, "HJ momentum p_B")
    req_zero(pphi.subs(sub_vel, simultaneous=True) - pphi_val, "HJ momentum p_phi")
    req_zero(Bp_sol - (1 - T / (2 * sp.pi * MP**2) + dBT / (4 * sp.pi * MP**2)), "HJ B' formula")
    # Hamiltonian constraint H = dLE/dN = 0 (equivalently p.q' - LE = 0)
    H_con = (pW * Wp + pB * Bps + pphi * phip - LE).subs(sub_vel, simultaneous=True)
    Fw_expr = (2 * sp.pi * fw) ** 2 - dphiT**2
    hj_lhs = (1 - T / (2 * sp.pi * MP**2)) * dBT + dBT**2 / (8 * sp.pi * MP**2)
    req_zero(H_con / W - (hj_lhs - Fw_expr / (4 * sp.pi)), "exact 4D gravitational radial HJ PDE")
    # Check quadratic root on expanding branch:
    MPp = sp.symbols("MPp", positive=True)
    disc = (2 * sp.pi * MPp**2 - T) ** 2 + (MPp**2 / 2) * Fw_expr
    dBT_plus = 2 * (sp.sqrt(disc) - (2 * sp.pi * MPp**2 - T))
    req_zero(
        (hj_lhs - Fw_expr / (4 * sp.pi)).subs({MP: MPp, dBT: dBT_plus}, simultaneous=True),
        "HJ expanding-branch root",
        mode="expand",
    )
    req_zero(
        Bp_sol.subs({MP: MPp, dBT: dBT_plus}, simultaneous=True) - sp.sqrt(disc) / (2 * sp.pi * MPp**2),
        "HJ expanding-branch B' >= 0",
    )

    # 4.1(b): Komar-Pohozaev stress tensor & boundary identity
    kr, kph, Vp, Bz2 = sp.symbols("kr kph Vp Bz2", real=True)
    Lm = -kr - kph - Vp - Bz2 / 2
    rho_m, py_m, pr_m, pph_m = -Lm, Lm, 2 * kr + Bz2 + Lm, 2 * kph + Bz2 + Lm
    Ttr = -rho_m + py_m + pr_m + pph_m
    req_zero(pr_m + pph_m - (Bz2 - 2 * Vp), "p_r + p_ph = B_z^2 - 2 V")
    req_zero((-rho_m - Ttr / 2) + (pr_m + pph_m) / 2, "T^t_t - T/2 = -(p_r + p_ph)/2")
    req_zero(pr_m - (kr - kph - Vp + Bz2 / 2), "p_r formula")
    beta, c, b0 = sp.symbols("beta c b0", real=True)
    req_zero((b0 + c / 2) ** 2 - b0**2 - c * (b0 + c / 4), "beta^2 - b^2 in terms of b0, c")
    req_zero(beta**2 - (beta - c / 2) ** 2 - c * (beta - c / 4), "beta^2 - b^2 in terms of beta, c")

    # 4.2(c): Exact decoupled-saxion solution
    f_c, mu0 = sp.symbols("f_c mu0", positive=True)
    Wp_pos, cp = sp.symbols("Wp_pos cp", positive=True)
    B_W = -(R(1, 4) - mu0**2 / (8 * sp.pi**2 * MPp**2 * cp**2)) * sp.log(Wp_pos) + (
        f_c**2 / (4 * MPp**2 * cp**2)
    ) * (1 - Wp_pos**2)
    # W = 1 - c u => d/du = -c d/dW
    Bp_W = -cp * sp.diff(B_W, Wp_pos)
    WBp_W = Wp_pos * Bp_W
    req_zero(-cp * sp.diff(WBp_W, Wp_pos) + Wp_pos * f_c**2 / MPp**2, "decoupled (W B')' EOM")
    Fw_W = ((2 * sp.pi * f_c) ** 2 * Wp_pos**2 - mu0**2) / Wp_pos**2
    b_W = Bp_W - cp / (2 * Wp_pos)
    req_zero(Bp_W**2 - b_W**2 - Fw_W / (8 * sp.pi**2 * MPp**2), "decoupled Hamiltonian constraint")
    req_zero(-cp * sp.diff(Wp_pos**2 * Fw_W, Wp_pos) + 2 * cp * Wp_pos * (2 * sp.pi * f_c) ** 2, "d(W^2 F_w)/du")
    phi_W = -(mu0 / (2 * sp.pi * cp)) * sp.log(Wp_pos)
    req_zero(Wp_pos * (-cp * sp.diff(phi_W, Wp_pos)) - mu0 / (2 * sp.pi), "decoupled W phi'")
    W_star = mu0 / (2 * sp.pi * f_c)
    T_BY_W = 2 * sp.pi * MPp**2 * (1 - b_W)
    req_zero(Fw_W.subs(Wp_pos, W_star), "decoupled F_w(W_*) = 0")
    req_zero(
        T_BY_W.subs(Wp_pos, W_star) - (2 * sp.pi * MPp**2 + sp.pi**2 * MPp**2 * cp * f_c / mu0),
        "decoupled T_BY(W_*)",
    )
    req_zero(Bp_W.subs(Wp_pos, W_star) - sp.pi * cp * f_c / (2 * mu0), "decoupled beta(W_*)")
    req_zero(B_W.subs(Wp_pos, 1), "decoupled B(1) = 0")

    # 4.2(d): Exact probe-string force at fixed B_p = B(u)
    Fw_gen = 8 * sp.pi**2 * MP**2 * (beta**2 - (beta - c / (2 * W)) ** 2)
    T_BY_gen = 2 * sp.pi * MP**2 * (1 - beta + c / (2 * W))
    req_zero(c * T_BY_gen + W * Fw_gen / (2 * sp.pi) - 2 * sp.pi * MP**2 * c * (1 + beta), "probe-string force")

    # 4.3: Flat-space Lax-Oleinik closed-form solutions (a = alpha / M_P > 0)
    phi, s, f0, a, psi0, chi0, psi, chi = sp.symbols("phi s f0 a psi0 chi0 psi chi", positive=True)
    ff = f0 * sp.exp(a * phi)
    # 0 <= c0 < 1
    G1 = (psi - psi0) / sp.cos(psi) - a * ff * s
    s1 = (psi - psi0) / (a * ff * sp.cos(psi))
    dpsi_dphi = sp.cancel((-sp.diff(G1, phi) / sp.diff(G1, psi)).subs(s, s1))
    dpsi_ds = sp.cancel((-sp.diff(G1, s) / sp.diff(G1, psi)).subs(s, s1))
    T_sub = (sp.pi * ff / a) * (2 * sp.sin(psi) - (psi - psi0) * sp.cos(psi))
    dT_sub_phi = sp.diff(T_sub, phi) + sp.diff(T_sub, psi) * dpsi_dphi
    dT_sub_s = sp.diff(T_sub, psi) * dpsi_ds
    req_zero(dT_sub_phi - 2 * sp.pi * ff * sp.sin(psi), "LO c0<1 dT/dphi", mode="trig")
    req_zero(dT_sub_s - sp.pi * ff**2 * sp.cos(psi) ** 2, "LO c0<1 dT/ds", mode="trig")
    req_zero(dT_sub_s + dT_sub_phi**2 / (4 * sp.pi) - sp.pi * ff**2, "LO c0<1 HJ", mode="trig")
    req_zero(T_sub.subs(psi, psi0) - 2 * sp.pi * ff * sp.sin(psi0) / a, "LO c0<1 init")
    # c0 > 1
    G2 = (chi0 - chi) / sp.sinh(chi) - a * ff * s
    s2 = (chi0 - chi) / (a * ff * sp.sinh(chi))
    dchi_dphi = sp.cancel((-sp.diff(G2, phi) / sp.diff(G2, chi)).subs(s, s2))
    dchi_ds = sp.cancel((-sp.diff(G2, s) / sp.diff(G2, chi)).subs(s, s2))
    T_sup = (sp.pi * ff / a) * (2 * sp.cosh(chi) + (chi0 - chi) * sp.sinh(chi))
    dT_sup_phi = sp.diff(T_sup, phi) + sp.diff(T_sup, chi) * dchi_dphi
    dT_sup_s = sp.diff(T_sup, chi) * dchi_ds
    req_zero(dT_sup_phi - 2 * sp.pi * ff * sp.cosh(chi), "LO c0>1 dT/dphi", mode="trig")
    req_zero(dT_sup_s + sp.pi * ff**2 * sp.sinh(chi) ** 2, "LO c0>1 dT/ds", mode="trig")
    req_zero(dT_sup_s + dT_sup_phi**2 / (4 * sp.pi) - sp.pi * ff**2, "LO c0>1 HJ", mode="trig")
    req_zero(T_sup.subs(chi, chi0) - 2 * sp.pi * ff * sp.cosh(chi0) / a, "LO c0>1 init")
    # s_cr extremal characteristic for b != a
    phistar, phicr, uu = sp.symbols("phistar phicr uu", real=True)
    scr = (sp.exp(-a * phicr) - sp.exp(-a * phistar)) / (a * f0)
    phi_u = -sp.log(sp.exp(-a * phistar) + a * f0 * (scr - uu)) / a
    req_zero(phi_u.subs(uu, 0) - phicr, "LO s_cr phi(0)", mode="simplify")
    req_zero(phi_u.subs(uu, scr) - phistar, "LO s_cr phi(s_cr)", mode="simplify")
    req_zero(sp.diff(phi_u, uu) - f0 * sp.exp(a * phi_u), "LO s_cr phi'=f", mode="simplify")
    req_zero(sp.diff(phi_u, uu, 2) - a * f0**2 * sp.exp(2 * a * phi_u), "LO s_cr phi''=f f'", mode="simplify")

    # 4.4: Multi-center non-Kahler extremal string Ricci tensor & M_{ia} != 0 EOM
    x1, x2 = sp.symbols("x1 x2", real=True)
    Df = sp.Function("Df")(x1, x2)
    ric_mc = ricci_diag([-1, 1, sp.exp(2 * Df), sp.exp(2 * Df)], [t, y, x1, x2])
    lapD = sp.diff(Df, x1, 2) + sp.diff(Df, x2, 2)
    req_zero(ric_mc[0, 0], "MC Ric_tt")
    req_zero(ric_mc[1, 1], "MC Ric_yy")
    req_zero(ric_mc[2, 2] + lapD, "MC Ric_11")
    req_zero(ric_mc[3, 3] + lapD, "MC Ric_22")
    req_zero(ric_mc[2, 3], "MC Ric_12")

    # M_{ia} != 0 nonlinear EOM with nonzero curl C_i (2 saxions, 1 axion)
    p1f = sp.Function("p1f")(u)
    p2f = sp.Function("p2f")(u)
    etf = sp.Function("etf")(u)
    Wf = sp.Function("Wf")(u)
    w = sp.symbols("w", real=True)
    fa = 1 + p1f**2 + 2 * p2f**2
    C1, C2 = p2f**2, -p1f * p2f
    M1, M2 = fa * C1, fa * C2
    G11, G12, G22 = 1 + fa * C1**2, fa * C1 * C2, 2 + fa * C2**2
    L_m = Wf * (
        R(1, 2) * (G11 * p1f.diff(u) ** 2 + 2 * G12 * p1f.diff(u) * p2f.diff(u) + G22 * p2f.diff(u) ** 2)
        + (M1 * p1f.diff(u) + M2 * p2f.diff(u)) * etf.diff(u)
        + R(1, 2) * fa * (etf.diff(u) ** 2 + w**2)
    )
    etp = -(C1 * p1f.diff(u) + C2 * p2f.diff(u))
    sub_et = {etf.diff(u, 2): sp.diff(etp, u), etf.diff(u): etp}
    req_zero((sp.diff(sp.diff(L_m, etf.diff(u)), u) - sp.diff(L_m, etf)).subs(sub_et, simultaneous=True), "M!=0 eta EOM")
    req_zero(
        (sp.diff(sp.diff(L_m, p1f.diff(u)), u) - sp.diff(L_m, p1f)).subs(sub_et, simultaneous=True)
        - (sp.diff(Wf * p1f.diff(u), u) - R(1, 2) * Wf * w**2 * sp.diff(fa, p1f)),
        "M!=0 phi1 EOM",
    )
    req_zero(
        (sp.diff(sp.diff(L_m, p2f.diff(u)), u) - sp.diff(L_m, p2f)).subs(sub_et, simultaneous=True)
        - (sp.diff(2 * Wf * p2f.diff(u), u) - R(1, 2) * Wf * w**2 * sp.diff(fa, p2f)),
        "M!=0 phi2 EOM",
    )
    print("  PASS: Section 4 identities verified.")


def cy_from_prepotential(V_expr, t_vars):
    """Return (tau, M, Kinv, K, G_t_inv) for K = -2 log V(t) in t-coordinates.

    Here tau_i = dV/dt_i, M_{ij} = d^2 V / (dt_i dt_j),
    K^{ij} = (d^2 K / dtau_i dtau_j)^{-1} = tau_i tau_j - V M_{ij},
    G_{ij} = (1/2) K_{ij} (in tau), so in t-coords G_t = (1/2) M K M,
    and G_t^{-1} = 2 M^{-1} K^{-1} M^{-1}.
    """
    n = len(t_vars)
    tau = sp.Matrix([sp.diff(V_expr, a) for a in t_vars])
    M = sp.Matrix([[sp.diff(V_expr, a, b) for b in t_vars] for a in t_vars])
    Kinv = (tau * tau.T - V_expr * M).applyfunc(sp.expand)
    Minv = M.inv(method="ADJ").applyfunc(sp.cancel)
    tv = sp.Matrix(t_vars)
    # Since dV = (1/2) t_j dtau_j, K_{ij} = -d(t_i/V)/dtau_j = -Minv_{ij}/V + t_i t_j / (2 V^2)
    K = (-Minv / V_expr + (tv * tv.T) / (2 * V_expr**2)).applyfunc(sp.cancel)
    req_mat_zero(K * Kinv - sp.eye(n), f"CY K * Kinv = I (n={n})")
    # Since M t = 2 tau, 2 Minv (tau tau^T - V M) Minv = (1/2) t t^T - 2 V Minv
    Gt_inv = (R(1, 2) * (tv * tv.T) - 2 * V_expr * Minv).applyfunc(sp.cancel)
    req_mat_zero(M * tv - 2 * tau, f"CY M t = 2 tau (n={n})", mode="expand")
    return tau, M, Kinv, K, Gt_inv


def check_section_5():
    print("[Section 5] Exact string/CY3 saturation tests and BBHL")

    # 5.1: Universal diagonal blow-up Swiss-cheese (check 3-mod warped product & formulas)
    t1, t2, ts, cs = sp.symbols("t1 t2 ts cs", positive=True)
    a, b, z = sp.symbols("a b z", positive=True)
    V3 = sp.sqrt(t1) * t2 - cs * ts ** R(3, 2)
    k3 = -2 * sp.log(V3)
    K3 = sp.Matrix([[sp.diff(k3, p, q) for q in (t1, t2, ts)] for p in (t1, t2, ts)])
    sub3 = {t1: a**2 * z**2, t2: a**2 / z, ts: b**2}
    J3 = sp.Matrix([[sp.diff(sub3[p], q) for q in (a, b, z)] for p in (t1, t2, ts)])
    K3_s = K3.applyfunc(lambda e: sp.cancel(e.subs(sub3, simultaneous=True)))
    G_abz = (R(1, 2) * J3.T * K3_s * J3).applyfunc(sp.cancel)
    Vab = a**3 - cs * b**3
    xab = cs * b**3 / a**3
    dV = sp.Matrix([sp.diff(Vab, a), sp.diff(Vab, b), 0])
    dx = sp.Matrix([sp.diff(xab, a), sp.diff(xab, b), 0])
    dz = sp.Matrix([0, 0, 1])
    G_pred = R(2, 3) * (dV * dV.T) / Vab**2 + (dx * dx.T) / (3 * xab * (1 - xab) ** 2) + (3 / z**2) / (1 - xab) * (dz * dz.T)
    req_mat_zero(G_abz - G_pred, "3-mod Swiss-cheese warped-product metric")

    # Verify exact universal formulas in x = cs * b^3 / a^3
    x = sp.symbols("x", positive=True)
    muS2_sc = 2 * (x + 2) / (3 * x)
    muT2_sc = (2 * x + 1) / (3 * x)
    alQ2_sc = (2 * x + 1) * (x**2 + 16 * x + 1) / (3 * x * (x + 2) ** 2)
    alW2_sc = (32 * x**3 + 81 * x**2 - 6 * x + 1) / (12 * x * (2 * x + 1) ** 2)
    req_zero(muS2_sc - alQ2_sc - (1 - x) * (7 * x + 5) / (x * (x + 2) ** 2), "SC mu_S^2 - alpha_q^2")
    req_zero(muT2_sc - alW2_sc - (1 - x) * (11 * x + 1) / (4 * x * (2 * x + 1) ** 2), "SC mu_T^2 - alpha_w^2")
    req_zero(sp.diff(2 * sp.atanh(sp.sqrt(x)) / sp.sqrt(3), x) - 1 / (sp.sqrt(3 * x) * (1 - x)), "SC phi_hat'", mode="simplify")
    # Check 1/(1-x) = cosh^2(sqrt(3) phi_hat / 2)
    ph = sp.symbols("ph", positive=True)
    req_zero(1 / (1 - sp.tanh(sp.sqrt(3) * ph / 2) ** 2) - sp.cosh(sp.sqrt(3) * ph / 2) ** 2, "SC cosh^2 warp", mode="trig")
    req_zero(
        sp.diff(R(1, 2) * sp.cosh(sp.sqrt(3) * ph / 2) ** 2, ph) - sp.sqrt(3) * sp.sinh(sp.sqrt(3) * ph) / 4,
        "SC warp Christoffel",
        mode="trig",
    )
    # Check cos^2 theta_{q_s, w_s} = 1 / (K_{ss} (K^{-1})^{ss})
    K3_inv = K3_s.inv(method="ADJ").applyfunc(sp.cancel)
    req_zero(K3_s[2, 2] * K3_inv[2, 2] - (xab + 2) * (2 * xab + 1) / (2 * (1 - xab) ** 2), "SC K_ss K^{ss}")
    req_zero(1 - 2 * (1 - x) ** 2 / ((x + 2) * (2 * x + 1)) - 9 * x / ((x + 2) * (2 * x + 1)), "SC sin^2 theta")
    # Check IR-regulated wormhole expansion: (cos(sqrt(2/3) g * (2/sqrt(3)) atanh(ux)))^(-1/2)
    gm_s, ux = sp.symbols("gm_s ux", real=True)
    ir_expr = sp.cos(2 * sp.sqrt(2) * gm_s * sp.atanh(ux) / 3) ** R(-1, 2)
    req_zero(ir_expr.subs(ux, 0) - 1, "SC a_IR/a_0 c0")
    req_zero(sp.diff(ir_expr, ux).subs(ux, 0), "SC a_IR/a_0 c1")
    req_zero(sp.diff(ir_expr, ux, 2).subs(ux, 0) / 2 - R(2, 9) * gm_s**2, "SC a_IR/a_0 c2")
    req_zero(sp.diff(ir_expr, ux, 3).subs(ux, 0), "SC a_IR/a_0 c3")
    # Check d(log Q_s)/d(phi_hat) and lower bound 1/3 + 3x/(x+2)
    Q2_x = x ** R(1, 3) * (x + 2) / (1 - x) ** R(4, 3)
    dlogQ_dph = sp.cancel(sp.diff(sp.log(Q2_x) / 2, x) * sp.sqrt(3 * x) * (1 - x))
    req_zero(dlogQ_dph - (5 * x + 1) / (sp.sqrt(3 * x) * (x + 2)), "SC dlogQ/dphi_hat")
    req_zero(R(2, 3) + dlogQ_dph**2 - alQ2_sc, "SC alpha_q^2 from (rho, phi_hat)")
    req_zero(dlogQ_dph * (2 * sp.sqrt(x) / sp.sqrt(3)) - (R(1, 3) + 3 * x / (x + 2)), "SC wormhole r(x)")
    fw2_x = x ** R(-1, 3) * (2 * x + 1) / (1 - x) ** R(2, 3)
    dlogfw_dph = sp.cancel(sp.diff(sp.log(fw2_x) / 2, x) * sp.sqrt(3 * x) * (1 - x))
    req_zero(dlogfw_dph - (7 * x - 1) / (2 * sp.sqrt(3 * x) * (2 * x + 1)), "SC dlogfw/dphi_hat")
    req_zero(R(2, 3) + dlogfw_dph**2 - alW2_sc, "SC alpha_w^2 from (rho, phi_hat)")

    # 5.1(2): Exact dual-saxion scaling and extremal instanton flow (n = 3 symbolic and n = 2 exact)
    c3, kq, kw, MP_s, a_inf, u_inf, u_s, lam = sp.symbols(
        "c3 kq kw MP_s a_inf u_inf u_s lam", positive=True
    )
    ell3_s = sp.Matrix([sp.cancel(-R(1, 2) * sp.diff(k3, p).subs(sub3, simultaneous=True)) for p in (t1, t2, ts)])
    # Here V_0 = a^3, hat_tau = (z^2, 1/z), V_{0,1}(hat_tau) = 1/(2 z^2), V_{0,2}(hat_tau) = z.
    req_zero(ell3_s[0] - (1 / (a**2 * (1 - xab))) * (1 / (2 * z**2)), "SC ell_1 V_0^(-2/3) scaling")
    req_zero(ell3_s[1] - (1 / (a**2 * (1 - xab))) * z, "SC ell_2 V_0^(-2/3) scaling")
    sub_cu = {cs: c3**3, b: a * u_s / c3}
    ell3_cu = ell3_s.applyfunc(lambda e: sp.cancel(e.subs(sub_cu, simultaneous=True)))
    Tw_cu = R(3, 2) * kw * MP_s**2 * c3**2 * u_s / (a**2 * (1 - u_s**3))
    req_zero(ell3_cu[2] + Tw_cu / (kw * MP_s**2), "SC ell_s V_0^(-2/3) scaling and T_w match")
    Tw_inf = Tw_cu.subs({a: a_inf, u_s: u_inf}, simultaneous=True)
    lam_star = Tw_inf / (2 * sp.pi * kq * kw)
    rc2_sc = 1 / (4 * sp.pi**2 * lam_star)
    req_zero(rc2_sc - kq * kw / (2 * sp.pi * Tw_inf), "SC instanton exit r_c^2")
    u_lam = u_inf * (1 - lam / lam_star)
    du_dlam = sp.diff(u_lam, lam)
    # Parameterize the flow by u_s = x(lam)^(1/3) = u_lam so d/dlam = (du/dlam) d/du_s.
    a2_u = a_inf**2 * (1 - u_inf**3) / (1 - u_s**3)
    tau3_u = sp.Matrix([a2_u * z**2, a2_u / z, a2_u * u_s**2 / c3**2])
    K3_inv_col_u = sp.Matrix([
        sp.cancel(K3_inv[i, 2].subs(sub_cu, simultaneous=True)).subs(a, sp.sqrt(a2_u))
        for i in range(3)
    ])
    for i in range(3):
        req_zero(
            sp.diff(tau3_u[i], u_s) * du_dlam + (4 * sp.pi * kq / MP_s**2) * K3_inv_col_u[i],
            f"SC n=3 instanton ODE[{i}]",
        )
    ell3_u = ell3_cu.applyfunc(lambda e: sp.cancel(e.subs(a, sp.sqrt(a2_u))))
    req_zero(sp.diff(ell3_u[0], u_s) * du_dlam, "SC n=3 d(ell_1)/dlam = 0")
    req_zero(sp.diff(ell3_u[1], u_s) * du_dlam, "SC n=3 d(ell_2)/dlam = 0")
    req_zero(sp.diff(ell3_u[2], u_s) * du_dlam - 2 * sp.pi * kq / MP_s**2, "SC n=3 d(ell_s)/dlam")
    req_zero(u_lam.subs(lam, lam_star), "SC n=3 x(lam_*)^(1/3) = 0")
    req_zero(tau3_u[2].subs(u_s, 0), "SC n=3 tau_s(lam_*) = 0")
    req_zero(a2_u.subs(u_s, 0) - a_inf**2 * (1 - u_inf**3), "SC n=3 V_0(lam_*)^(2/3)")
    omx = sp.symbols("omx", positive=True)
    req_zero((a_inf**2 * omx) ** R(3, 2) - a_inf**3 * omx ** R(3, 2), "SC V_0(lam_*) = V_0^inf (1-x_inf)^(3/2)")
    # Exact n = 2 test point: V = tau_b^(3/2) - tau_s^(3/2), V_0^inf = 8, x_inf = 1/8, k_q = k_w = M_P = 1
    tb2, ts2 = sp.symbols("tb2 ts2", positive=True)
    k2_sc = -2 * sp.log(tb2 ** R(3, 2) - ts2 ** R(3, 2))
    K2_sc = sp.Matrix([[sp.diff(k2_sc, p, q) for q in (tb2, ts2)] for p in (tb2, ts2)])
    lam_star_2 = R(3, 28) / sp.pi
    req_zero(
        lam_star.subs({a_inf: 2, u_inf: R(1, 2), c3: 1, kq: 1, kw: 1, MP_s: 1}, simultaneous=True) - lam_star_2,
        "SC n=2 test point lam_* = 3/(28 pi)",
    )
    req_zero(1 / (4 * sp.pi**2 * lam_star_2) - R(7, 3) / sp.pi, "SC n=2 test point r_c^2")
    u2_lam = R(1, 2) * (1 - lam / lam_star_2)
    tb2_lam = 4 * (1 - R(1, 8)) / (1 - u2_lam**3)
    ts2_lam = tb2_lam * u2_lam**2
    lam_pt = lam_star_2 / 3
    sub_pt = {tb2: tb2_lam.subs(lam, lam_pt), ts2: ts2_lam.subs(lam, lam_pt)}
    K2_pt_inv = K2_sc.subs(sub_pt, simultaneous=True).applyfunc(sp.cancel).inv(method="ADJ")
    for i, expr_i in enumerate((tb2_lam, ts2_lam)):
        req_zero(
            sp.diff(expr_i, lam).subs(lam, lam_pt) + 4 * sp.pi * K2_pt_inv[i, 1],
            f"SC n=2 test point ODE[{i}] at lam_*/3",
            mode="simplify",
        )
    V0_exit_2 = tb2_lam.subs(lam, lam_star_2) ** R(3, 2)
    req_zero(V0_exit_2 - 7 * sp.sqrt(14) / 4, "SC n=2 test point V_0(lam_*) = 7 sqrt(14)/4", mode="simplify")
    req_zero(V0_exit_2 - 8 * (1 - R(1, 8)) ** R(3, 2), "SC n=2 test point V_0(lam_*) formula", mode="simplify")
    require(bool(V0_exit_2**2 != R(343, 64) ** 2), "SC n=2 V_0(lam_*) != 343/64")

    # 5.2: CMS 3-axion K3-fibered Swiss-cheese: V = (1/6) sqrt(t1) t2 - (sqrt(2)/3) t3^(3/2)
    # Note: K = -2 log(6 V) = -2 log(sqrt(t1) t2 - 2 sqrt(2) t3^(3/2)) + const,
    # so K3 with cs = 2 sqrt(2) gives the exact CMS Hessian. Use x = cs * b^3 / a^3.
    G_abz_inv = G_abz.inv(method="ADJ").applyfunc(sp.cancel)
    dk3_s = sp.Matrix([sp.cancel(sp.diff(k3, p).subs(sub3, simultaneous=True)) for p in (t1, t2, ts)])
    tau3_s = sp.Matrix([sub3[t1], sub3[t2], sub3[ts]])
    cms_vars = (a, b, z)

    def cms_alpha2(expr):
        dl = sp.Matrix([sp.cancel(sp.diff(expr, v) / (2 * expr)) for v in cms_vars])
        return sp.factor(sp.cancel((dl.T * G_abz_inv * dl)[0]).subs(cs, x * a**3 / b**3))

    for qt in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        qv = sp.Matrix(qt)
        qKq = sp.cancel((qv.T * K3_inv * qv)[0])
        mu2 = sp.factor(sp.cancel(2 * qKq / (qv.T * tau3_s)[0] ** 2).subs(cs, x * a**3 / b**3))
        al2 = cms_alpha2(qKq)
        # Print CMS mu^2, alpha^2, and difference
        print(f"  CMS q={qt}: mu_S^2 = {mu2}, alpha_q^2 = {al2}, diff = {sp.factor(mu2 - al2)}")
        if qt == (1, 0, 0):
            req_zero(mu2 - 2, "CMS q=(1,0,0) mu2")
            req_zero(al2 - 2, "CMS q=(1,0,0) al2")
        elif qt == (0, 1, 0):
            req_zero(mu2 - (1 + x), "CMS q=(0,1,0) mu2")
            req_zero(al2 - (4 + 23 * x + 6 * x**2 - x**3) / (4 * (1 + x) ** 2), "CMS q=(0,1,0) al2")
            req_zero(mu2 - al2 + x * (1 - x) * (5 * x + 11) / (4 * (1 + x) ** 2), "CMS q=(0,1,0) diff")
        elif qt == (0, 0, 1):
            req_zero(mu2 - muS2_sc, "CMS q=(0,0,1) mu2")
            req_zero(al2 - alQ2_sc, "CMS q=(0,0,1) al2")

    for wt in [(1, 0, 0), (0, 1, 0), (0, 0, -1)]:
        wv = sp.Matrix(wt)
        wKw = sp.cancel((wv.T * K3_s * wv)[0])
        Tw = -R(1, 2) * (wv.T * dk3_s)[0]
        mu2 = sp.factor(sp.cancel(R(1, 2) * wKw / Tw**2).subs(cs, x * a**3 / b**3))
        al2 = cms_alpha2(wKw)
        print(f"  CMS w={wt}: mu_T^2 = {mu2}, alpha_w^2 = {al2}, diff = {sp.factor(mu2 - al2)}")
        if wt == (1, 0, 0):
            req_zero(mu2 - (2 - x), "CMS w=(1,0,0) mu2")
            req_zero(al2 - (32 - 53 * x + 30 * x**2 - 5 * x**3) / (4 * (2 - x) ** 2), "CMS w=(1,0,0) al2")
            req_zero(mu2 - al2 - x * (1 - x) * (5 - x) / (4 * (2 - x) ** 2), "CMS w=(1,0,0) diff")
        elif wt == (0, 1, 0):
            req_zero(mu2 - 1, "CMS w=(0,1,0) mu2")
            req_zero(al2 - 1, "CMS w=(0,1,0) al2")
        elif wt == (0, 0, -1):
            req_zero(mu2 - muT2_sc, "CMS w=(0,0,-1) mu2")
            req_zero(al2 - alW2_sc, "CMS w=(0,0,-1) al2")

    # CMS leading small-cycle check against 2406.08543 JHEP Eq. (5.31):
    # x = (sqrt(2)/3) (tau3)^(3/2) / V0 => sqrt(3x/4) = (tau3)^(3/4) / (2^(3/4) sqrt(V0))
    # sqrt(3x) = 2^(1/4) (tau3)^(3/4) / sqrt(V0)
    req_zero(sp.sqrt(R(3, 4) * sp.sqrt(2) / 3) - 2 ** R(-3, 4), "CMS Eq (5.31) f3 S3", mode="simplify")
    req_zero(sp.sqrt(3 * sp.sqrt(2) / 3) - 2 ** R(1, 4), "CMS Eq (5.31) T3/(2pi f3)", mode="simplify")

    # CMS integral toric basis {D1, D3, D6} from 1611.04612 Eqs. (3.1), (3.3), (3.8):
    # J = t1 D1 + t6 D6 + t7 D7, D7 = 3 D3 + D6, so J = s1 D1 + s3 D3 + s6 D6
    # has s1 = t1, s3 = 3 t7, s6 = t6 + t7 => t1 = s1, t7 = s3/3, t6 = s6 - s3/3.
    s1, s3, s6 = sp.symbols("s1 s3 s6", real=True)
    tt1, tt6, tt7 = s1, s6 - s3 / 3, s3 / 3
    V_cms_int = sp.expand(R(27, 2) * tt7**3 + 9 * tt7**2 * tt6 + R(9, 2) * tt7**2 * tt1 - R(3, 2) * tt7 * tt1**2 + R(1, 6) * tt1**3)
    req_zero(
        V_cms_int - (R(1, 6) * s1**3 - R(1, 2) * s1**2 * s3 + R(1, 2) * s1 * s3**2 + R(1, 6) * s3**3 + s3**2 * s6),
        "CMS V in {D1, D3, D6}",
    )
    # Check all triple intersections kappa_{ijk} = d^3 V / ds_i ds_j ds_k are integers
    for vi in (s1, s3, s6):
        for vj in (s1, s3, s6):
            for vk in (s1, s3, s6):
                kap_ijk = sp.diff(V_cms_int, vi, vj, vk)
                require(kap_ijk.is_integer is True, f"CMS triple intersection not integer: {kap_ijk}")
    # Check Dx = D7 - 2 D6 + 3 D1 = 3 D1 + 3 D3 - D6 and V = 9 tb tf^2 + ts^3/6:
    tb, tf, tsm = sp.symbols("tb tf tsm", real=True)
    V_cms_dx = sp.expand(V_cms_int.subs({s1: tsm + 3 * tf, s3: 3 * tf, s6: tb - tf}, simultaneous=True))
    req_zero(V_cms_dx - (9 * tb * tf**2 + R(1, 6) * tsm**3), "CMS V in {D6, Dx, D1}")
    # Basis matrix of (D6, Dx, D1) in (D1, D3, D6): det = +-3
    B_cms = sp.Matrix([[0, 0, 1], [3, 3, -1], [1, 0, 0]])
    require(abs(int(B_cms.det())) == 3, "CMS index-3 sublattice")
    # C = D1 . D3: (C.D1, C.D3, C.D6) = (d^3 V / ds1^2 ds3, d^3 V / ds1 ds3^2, d^3 V / ds1 ds3 ds6)
    c_13 = sp.Matrix([
        sp.diff(V_cms_int, s1, s1, s3),
        sp.diff(V_cms_int, s1, s3, s3),
        sp.diff(V_cms_int, s1, s3, s6),
    ])
    req_mat_zero(c_13 - sp.Matrix([-1, 1, 0]), "CMS C=D1.D3 in {D1,D3,D6}")
    req_mat_zero(B_cms * c_13 - sp.Matrix([0, 0, -1]), "CMS C=D1.D3 in {D6,Dx,D1}")

    # 5.3: P^4_{[1,1,1,6,9]}[18]
    pt1, pt2 = sp.symbols("pt1 pt2", positive=True)
    Vp = R(1, 18) * (pt1**3 - (pt1 - 3 * pt2) ** 3)
    taup, Mp, Kinvp, Kp, Gtp_inv = cy_from_prepotential(Vp, (pt1, pt2))
    L, s = sp.symbols("L s", positive=True)
    sub_p = {pt1: L, pt2: L * (1 - s) / 3}
    Vp_s = sp.factor(Vp.subs(sub_p, simultaneous=True))
    req_zero(Vp_s - L**3 * (1 - s**3) / 18, "P11169 V(L, s)")
    taup_s = taup.applyfunc(lambda e: sp.factor(e.subs(sub_p, simultaneous=True)))
    req_mat_zero(taup_s - sp.Matrix([L**2 * (1 - s**2) / 6, L**2 * s**2 / 2]), "P11169 tau(L, s)")
    Kp_s = Kp.applyfunc(lambda e: sp.factor(e.subs(sub_p, simultaneous=True)))
    Kinvp_s = Kinvp.applyfunc(lambda e: sp.factor(e.subs(sub_p, simultaneous=True)))
    Gtp_inv_s = Gtp_inv.applyfunc(lambda e: sp.cancel(e.subs(sub_p, simultaneous=True)))
    # Also verify K in terms of (L, s) gives exact alpha^2
    def p_alpha2(expr_t):
        dl = sp.Matrix([sp.cancel(sp.diff(expr_t, v) / (2 * expr_t)).subs(sub_p, simultaneous=True) for v in (pt1, pt2)])
        return sp.factor((dl.T * Gtp_inv_s * dl)[0])

    # Check Eq. (5.41) / (121) correction and Eq. (5.42)-(5.43)
    T01 = R(1, 2) * (L * (1 - s) / 3) / Vp_s
    T1m3 = R(1, 2) * (L * s) / Vp_s
    Q1_2 = R(1, 2) * Kp_s[0, 0]
    Q2_2 = R(1, 2) * Kp_s[1, 1]
    req_zero(T01**2 / Q2_2 - 3 * s / (s**2 + 4 * s + 1), "P11169 T^{0,1}/(2pi f2)^2")
    req_zero(T01**2 / Q1_2 - (1 - s) ** 2 / (3 * (s**3 + 2)), "P11169 T^{0,1}/(2pi f1)^2")
    # Expand T^{0,1}/(2pi f2) in r = (tau2 / tau1)^(1/4): tau2/tau1 = r^4, s = r^2 / sqrt(3 + r^4)
    rr = sp.symbols("rr", positive=True)
    s_of_r = rr**2 / sp.sqrt(3 + rr**4)
    ratio_01_r = sp.sqrt(3 * s_of_r / (s_of_r**2 + 4 * s_of_r + 1))
    ser_01 = sp.series(ratio_01_r, rr, 0, 6).removeO()
    req_zero(
        ser_01 - (3 ** R(1, 4) * rr - R(2, 3) * 3 ** R(3, 4) * rr**3 + R(7, 4) * 3 ** R(1, 4) * rr**5),
        "P11169 T^{0,1}/(2pi f2) series in (tau2/tau1)^(1/4)",
        mode="simplify",
    )
    # Also check leading coefficient in (tau2)^(1/4) / V^(1/6):
    # sqrt(3 s) / ((tau2)^(1/4) / V^(1/6)) at s -> 0:
    req_zero(
        sp.sqrt(3 * s) / ((L**2 * s**2 / 2) ** R(1, 4) / (L**3 / 18) ** R(1, 6)) - 2 ** R(1, 12) * 3 ** R(1, 6),
        "P11169 T^{0,1}/(2pi f2) in (tau2, V)",
        mode="simplify",
    )
    # Check f2 S^{(2)} and T^{1,-3}/(2pi f2) and T^{1,-3}/(2pi f2^2 S^{(2)})
    req_zero(sp.sqrt(R(3, 4) * sp.sqrt(2) / 9) - 1 / (2 ** R(3, 4) * sp.sqrt(3)), "P11169 Eq (5.41) f2 S2", mode="simplify")
    req_zero(3 * sp.sqrt(3 * sp.sqrt(2) / 9) - sp.sqrt(3) * 2 ** R(1, 4), "P11169 Eq (5.42) T^{1,-3}/(2pi f2)", mode="simplify")
    S2 = 2 * sp.pi * taup_s[1]
    f2_sq = Q2_2 / (4 * sp.pi**2)
    req_zero(sp.limit(T1m3 / (2 * sp.pi * f2_sq * S2), s, 0) - 6, "P11169 Eq (5.43) = 6")
    # Exact T^{1,-3}/(2pi f_{(1,-3)}) = sqrt(3 s^3 / (2 s^3 + 1))
    w1m3 = sp.Matrix([1, -3])
    req_zero(T1m3**2 / (R(1, 2) * (w1m3.T * Kp_s * w1m3)[0]) - 3 * s**3 / (2 * s**3 + 1), "P11169 w=(1,-3) ratio")

    # Verify exact mu^2 - alpha^2 factorizations in P11169
    exp_w = {
        (1, 0): ((s**3 + 2) / 3, -s**3 * (1 - s**3) * (s**3 + 11) / (4 * (s**3 + 2) ** 2)),
        (0, 1): (
            (s**2 + 4 * s + 1) / (3 * s),
            -(1 - s**2) ** 2 * (s**2 + s + 1) * (s**4 + 3 * s**3 + 16 * s**2 + 3 * s + 1)
            / (12 * s**3 * (s**2 + 4 * s + 1) ** 2),
        ),
        (1, -3): ((2 * s**3 + 1) / (3 * s**3), (1 - s**3) * (11 * s**3 + 1) / (4 * s**3 * (2 * s**3 + 1) ** 2)),
    }
    for wt, (mu_e, diff_e) in exp_w.items():
        wv = sp.Matrix(wt)
        wKw_t = (wv.T * Kp * wv)[0]
        Tw_s = R(1, 2) * (wt[0] * L + wt[1] * L * (1 - s) / 3) / Vp_s
        mu2 = sp.factor(R(1, 2) * (wv.T * Kp_s * wv)[0] / Tw_s**2)
        al2 = p_alpha2(wKw_t)
        req_zero(mu2 - mu_e, f"P11169 w={wt} mu2")
        req_zero(mu2 - al2 - diff_e, f"P11169 w={wt} mu2-al2")
        if wt == (0, 1):
            req_zero(sp.series(mu2 / al2, s, 0, 4).removeO() - (4 * s**2 + 32 * s**3), "P11169 w=(0,1) mu2/al2 series")

    exp_q = {
        (1, 0): (
            2 * (s**2 + 4 * s + 1) / (3 * (s + 1) ** 2),
            -(1 - s) ** 2 * (s**2 + s + 1) * (s**4 - 5 * s**3 - 16 * s**2 - 5 * s + 1)
            / (3 * s * (s + 1) ** 2 * (s**2 + 4 * s + 1) ** 2),
        ),
        (0, 1): (2 * (s**3 + 2) / (3 * s**3), (1 - s**3) * (7 * s**3 + 5) / (s**3 * (s**3 + 2) ** 2)),
        (3, 1): (2 * (2 * s**3 + 1) / 3, -s**3 * (1 - s**3) * (5 * s**3 + 7) / (2 * s**3 + 1) ** 2),
    }
    for qt, (mu_e, diff_e) in exp_q.items():
        qv = sp.Matrix(qt)
        qKq_t = (qv.T * Kinvp * qv)[0]
        mu2 = sp.factor(2 * (qv.T * Kinvp_s * qv)[0] / (qv.T * taup_s)[0] ** 2)
        al2 = p_alpha2(qKq_t)
        req_zero(mu2 - mu_e, f"P11169 q={qt} mu2")
        req_zero(mu2 - al2 - diff_e, f"P11169 q={qt} mu2-al2")
        if qt == (1, 0):
            req_zero(sp.series(mu2 / al2, s, 0, 3).removeO() - (2 * s + 32 * s**2), "P11169 q=(1,0) mu2/al2 series")

    # Exact s_* for q = (1, 0) and arb certification
    poly_q10 = sp.Poly(s**4 - 5 * s**3 - 16 * s**2 - 5 * s + 1, s)
    require(int(poly_q10.count_roots(0, 1)) == 1, "q=(1,0) unique root in [0, 1]")
    u_st = (5 + sp.sqrt(97)) / 2
    s_st = (u_st - sp.sqrt(u_st**2 - 4)) / 2
    req_zero(poly_q10.as_expr().subs(s, s_st), "q=(1,0) exact radical root", mode="simplify")
    u_a = (arb(5) + arb(97).sqrt()) / arb(2)
    s_a = (u_a - (u_a**2 - arb(4)).sqrt()) / arb(2)
    require(s_a > arb("0.13722688038356293868"), "s_* lower")
    require(s_a < arb("0.13722688038356293870"), "s_* upper")
    print(f"  s_* (P11169 q=(1,0)) = {s_a.str(25)}")

    # w = (1, -2) calibration gap and root s_{12}
    ep = sp.symbols("ep", real=True)
    w12 = sp.Matrix([1, -2])
    w12e = sp.Matrix([1, -2 + ep])
    cal_diff = R(1, 2) * (w12e.T * Kp_s * w12e - w12.T * Kp_s * w12)[0]
    req_zero(
        cal_diff - 3 * ep * ((ep + 2) * s**2 + 4 * (ep - 1) * s + (ep - 4)) / (L**4 * s * (s**2 + s + 1) ** 2),
        "P11169 w=(1,-2) calibration all ep",
    )
    req_zero(
        cal_diff.subs(ep, 1) + 9 * (1 - s**2) / (L**4 * s * (s**2 + s + 1) ** 2),
        "P11169 w=(1,-2) calibration at ep=1",
    )
    req_zero(sp.cancel(cal_diff / ep).subs(s, 1) - 2 * (ep - 1) / L**4, "P11169 w=(1,-2) ep=1 sharpness")
    T11 = R(1, 2) * (L - L * (1 - s) / 3) / Vp_s
    T12 = R(1, 2) * (L - 2 * L * (1 - s) / 3) / Vp_s
    req_zero(T11 / T12 - (2 + s) / (1 + 2 * s), "P11169 T(1,-1)/T(1,-2)")
    mu2_12 = sp.factor(R(1, 2) * (w12.T * Kp_s * w12)[0] / T12**2)
    al2_12 = p_alpha2((w12.T * Kp * w12)[0])
    diff_12 = sp.factor(mu2_12 - al2_12)
    p12_num = sp.Poly(sp.numer(diff_12), s)
    p12_den_expr = sp.denom(diff_12)
    req_zero(
        p12_den_expr - 12 * s**3 * (s + 2) ** 2 * (2 * s + 1) ** 2 * (s**3 + 6 * s**2 + 2) ** 2,
        "w=(1,-2) exact denominator",
        mode="expand",
    )
    p12_den = sp.Poly(p12_den_expr, s)
    require(int(p12_den.count_roots(0, 1)) == 1 and p12_den_expr.subs(s, 0) == 0, "w=(1,-2) denom nonzero on (0, 1]")
    require(all(bool(c > 0) for c in p12_den.coeffs()), "w=(1,-2) denom positive coeffs")
    require(int(p12_num.count_roots(R(11, 51), R(8, 37))) == 1, "w=(1,-2) root in (11/51, 8/37)")
    require(int(p12_num.count_roots(0, R(11, 51))) == 0, "w=(1,-2) no root in [0, 11/51]")
    require(int(p12_num.count_roots(R(8, 37), 1)) == 1, "w=(1,-2) only s=1 in [8/37, 1]")
    require(p12_num.as_expr().subs(s, 1) == 0, "w=(1,-2) vanishes at s=1")
    require(p12_num.as_expr().subs(s, R(11, 51)) != 0, "w=(1,-2) nonzero at 11/51")
    require(p12_num.as_expr().subs(s, R(8, 37)) != 0, "w=(1,-2) nonzero at 8/37")
    require(bool((mu2_12 - al2_12).subs(s, R(1, 10)) < 0), "w=(1,-2) mu<alpha at s=1/10")
    require(bool((mu2_12 - al2_12).subs(s, R(1, 2)) > 0), "w=(1,-2) mu>alpha at s=1/2")
    # Also check w = (1, -2) boundary tension at tau^2 = 0 (sigma_* = tau^2/2)
    # 3 tau^1(sigma_*) = 3 (tau^1 + tau^2/2) = L^2 (1 + s^2/2) / 2 => L_* = L sqrt(1 + s^2/2)
    req_zero(3 * (taup_s[0] + taup_s[1] / 2) - L**2 * (2 + s**2) / 4, "P11169 w=(1,-2) wall L_*^2")

    # 5.4(a): GHMMR V = X Y Z + Y^2 Z + X Z^2 + 2 Y Z^2 + (4/3) Z^3
    X, Y, Z = sp.symbols("X Y Z", positive=True)
    Vh = X * Y * Z + Y**2 * Z + X * Z**2 + 2 * Y * Z**2 + R(4, 3) * Z**3
    tauh, Mh, Kinvh, Kh, Gth_inv = cy_from_prepotential(Vh, (X, Y, Z))
    Gth = (R(1, 2) * Mh * Kh * Mh).applyfunc(sp.cancel)

    def gh_check(sub_w, wt, qt, mu_lead, al_lead, wall_idx, label):
        wv, qv = sp.Matrix(wt), sp.Matrix(qt)
        wKw = sp.cancel((wv.T * Kh * wv)[0])
        qKq = sp.cancel((qv.T * Kinvh * qv)[0])
        Tw = R(1, 2) * (wv.T * sp.Matrix([X, Y, Z]))[0] / Vh
        muT2 = sp.cancel((R(1, 2) * wKw / Tw**2).subs(sub_w, simultaneous=True))
        muS2 = sp.cancel((2 * qKq / (qv.T * tauh)[0] ** 2).subs(sub_w, simultaneous=True))
        dlw = sp.Matrix([sp.cancel(sp.diff(wKw, v) / (2 * wKw)).subs(sub_w, simultaneous=True) for v in (X, Y, Z)])
        dlq = sp.Matrix([sp.cancel(sp.diff(qKq, v) / (2 * qKq)).subs(sub_w, simultaneous=True) for v in (X, Y, Z)])
        Gi = Gth_inv.applyfunc(lambda e: sp.cancel(e.subs(sub_w, simultaneous=True)))
        alT2 = sp.cancel((dlw.T * Gi * dlw)[0])
        alS2 = sp.cancel((dlq.T * Gi * dlq)[0])
        req_zero(sp.limit(s**2 * muT2, s, 0) - mu_lead, f"GHMMR {label} muT2 lead")
        req_zero(sp.limit(s**2 * muS2, s, 0) - mu_lead, f"GHMMR {label} muS2 lead")
        req_zero(sp.limit(alT2, s, 0) - al_lead, f"GHMMR {label} alT2 lead")
        req_zero(sp.limit(alS2, s, 0) - al_lead, f"GHMMR {label} alS2 lead")
        # Distance to wall {t_{wall_idx} = 0}: ||nabla t_i||_G^2 = Gi[i, i], so d_G ~ s / sqrt(Gi[i, i])
        req_zero(sp.limit(Gi[wall_idx, wall_idx], s, 0) - mu_lead, f"GHMMR {label} wall distance")
        # Check metric is positive definite at s = 0 (leading principal minors of Gth)
        G0 = Gth.applyfunc(lambda e: sp.cancel(e.subs(sub_w, simultaneous=True).subs(s, 0)))
        for k in (1, 2, 3):
            require(bool(G0[:k, :k].det() > 0), f"GHMMR {label} G0 minor {k} > 0")
        print(f"  GHMMR {label}: s^2 mu_T^2 -> {mu_lead}, s^2 mu_S^2 -> {mu_lead}, alpha_w^2 -> {al_lead}, alpha_q^2 -> {al_lead}")

    gh_check({X: 1, Y: s, Z: 1}, (0, 1, 0), (0, -2, 1), R(28, 3), R(13, 1), 1, "Y=s")
    gh_check({X: s, Y: 1, Z: 1}, (1, 0, 0), (-2, 1, 0), R(52, 3), R(10, 9), 0, "X=s")
    # Symbolic leading principal minors of G_t on both full open codim-1 walls
    Gth_Y0 = Gth.applyfunc(lambda e: sp.cancel(e.subs(Y, 0)))
    Gth_X0 = Gth.applyfunc(lambda e: sp.cancel(e.subs(X, 0)))
    gh_Y0_pred = [
        9 / (3 * X + 4 * Z) ** 2,
        9 * (9 * X + 8 * Z) / (4 * Z**2 * (3 * X + 4 * Z) ** 3),
        27 * X / (2 * Z**4 * (3 * X + 4 * Z) ** 3),
    ]
    gh_X0_pred = [
        9 * (Y + Z) ** 2 / (3 * Y**2 + 6 * Y * Z + 4 * Z**2) ** 2,
        9 * (3 * Y + 2 * Z) * (3 * Y + 4 * Z) / (4 * (3 * Y**2 + 6 * Y * Z + 4 * Z**2) ** 3),
        27 * Y * (Y + 2 * Z) / (2 * Z**2 * (3 * Y**2 + 6 * Y * Z + 4 * Z**2) ** 3),
    ]
    for label_w, Gw, preds, gens in (
        ("Y=0", Gth_Y0, gh_Y0_pred, (X, Z)),
        ("X=0", Gth_X0, gh_X0_pred, (Y, Z)),
    ):
        for k in (1, 2, 3):
            mk = sp.cancel(Gw[:k, :k].det())
            req_zero(mk - preds[k - 1], f"GHMMR open wall {label_w} minor {k}")
            num_k, den_k = sp.fraction(mk)
            require(
                all(bool(c > 0) for c in sp.Poly(num_k, *gens).coeffs())
                and all(bool(c > 0) for c in sp.Poly(den_k, *gens).coeffs()),
                f"GHMMR open wall {label_w} minor {k} strictly positive",
            )
    req_zero(gh_Y0_pred[2].subs(X, 0), "GHMMR det G_t vanishes at X=Y=0 (from Y=0)")
    req_zero(gh_X0_pred[2].subs(Y, 0), "GHMMR det G_t vanishes at X=Y=0 (from X=0)")

    # 5.4(b): GMSV phase II V = (5/6) X^3 + 8 X^2 Y + 24 X Y^2 + 24 Y^3
    Vg = R(5, 6) * X**3 + 8 * X**2 * Y + 24 * X * Y**2 + 24 * Y**3
    req_zero(Vg - (R(8, 9) * (X + 3 * Y) ** 3 - R(1, 18) * X**3), "GMSV Swiss-cheese form", mode="expand")
    taug, Mg, Kinvg, Kg, Gtg_inv = cy_from_prepotential(Vg, (X, Y))
    # Verify Swiss-cheese divisor volumes: (-3, 1).tau = X^2/2, (0, 1).tau = 8 (X + 3 Y)^2
    req_zero((-3 * taug[0] + taug[1]) - X**2 / 2, "GMSV (-3,1).tau = X^2/2", mode="expand")
    req_zero(taug[1] - 8 * (X + 3 * Y) ** 2, "GMSV (0,1).tau = 8(X+3Y)^2", mode="expand")
    # SCFT wall X = s, Y = 1: x = s^3 / (16 (s + 3)^3)
    sub_scft = {X: s, Y: 1}
    x_g = s**3 / (16 * (s + 3) ** 3)
    for wt in [(1, 0), (0, 1)]:
        wv = sp.Matrix(wt)
        wKw = sp.cancel((wv.T * Kg * wv)[0])
        Tw = R(1, 2) * (wv.T * sp.Matrix([X, Y]))[0] / Vg
        mu2 = sp.factor((R(1, 2) * wKw / Tw**2).subs(sub_scft, simultaneous=True))
        dl = sp.Matrix([sp.cancel(sp.diff(wKw, v) / (2 * wKw)).subs(sub_scft, simultaneous=True) for v in (X, Y)])
        al2 = sp.factor((dl.T * Gtg_inv.subs(sub_scft, simultaneous=True) * dl)[0])
        if wt == (1, 0):
            req_zero(mu2 - muT2_sc.subs(x, x_g), "GMSV SCFT w=(1,0) mu2")
            req_zero(al2 - alW2_sc.subs(x, x_g), "GMSV SCFT w=(1,0) al2")
        else:
            req_zero(sp.limit(s * mu2, s, 0) - 16, "GMSV SCFT w=(0,1) s*mu2 -> 16")
            req_zero(sp.limit(s**3 * al2, s, 0) - 36, "GMSV SCFT w=(0,1) s^3*al2 -> 36")
            print(f"  GMSV SCFT w=(0,1): s*mu_T^2 -> 16, s^3*alpha_w^2 -> 36, mu_T/alpha_w ~ (2/3) s")
    for qt in [(-3, 1), (4, -1)]:
        qv = sp.Matrix(qt)
        qKq = sp.cancel((qv.T * Kinvg * qv)[0])
        mu2 = sp.factor((2 * qKq / (qv.T * taug)[0] ** 2).subs(sub_scft, simultaneous=True))
        dl = sp.Matrix([sp.cancel(sp.diff(qKq, v) / (2 * qKq)).subs(sub_scft, simultaneous=True) for v in (X, Y)])
        al2 = sp.factor((dl.T * Gtg_inv.subs(sub_scft, simultaneous=True) * dl)[0])
        if qt == (-3, 1):
            req_zero(mu2 - muS2_sc.subs(x, x_g), "GMSV SCFT q=(-3,1) mu2")
            req_zero(al2 - alQ2_sc.subs(x, x_g), "GMSV SCFT q=(-3,1) al2")
        else:
            req_zero(sp.limit(mu2, s, 0) - R(2, 3), "GMSV SCFT q=(4,-1) mu2 -> 2/3")
            req_zero(sp.limit(s * al2, s, 0) - 16, "GMSV SCFT q=(4,-1) s*al2 -> 16")
            print(f"  GMSV SCFT q=(4,-1): mu_S^2 -> 2/3, s*alpha_q^2 -> 16, mu_S/alpha_q ~ sqrt(s/24)")

    # Flop wall X = 1, Y = s
    sub_flop = {X: 1, Y: s}
    w01 = sp.Matrix([0, 1])
    wKw_f = sp.cancel((w01.T * Kg * w01)[0])
    Tw_f = R(1, 2) * Y / Vg
    muT2_f = sp.cancel((R(1, 2) * wKw_f / Tw_f**2).subs(sub_flop, simultaneous=True))
    dl_f = sp.Matrix([sp.cancel(sp.diff(wKw_f, v) / (2 * wKw_f)).subs(sub_flop, simultaneous=True) for v in (X, Y)])
    alT2_f = sp.cancel((dl_f.T * Gtg_inv.subs(sub_flop, simultaneous=True) * dl_f)[0])
    req_zero(sp.limit(s**2 * muT2_f, s, 0) - R(25, 48), "GMSV flop w=(0,1) muT2")
    req_zero(sp.limit(alT2_f, s, 0) - R(139, 64), "GMSV flop w=(0,1) alT2")
    req_zero(sp.limit(Gtg_inv[1, 1].subs(sub_flop, simultaneous=True), s, 0) - R(25, 48), "GMSV flop wall dist")
    # Check w=(0,1) string flow tau(sig) = (tau0, tau1 + sig):
    # X^2/2 = -3 tau0 + tau1 + sig, 8(X+3Y)^2 = tau1 + sig => at Y=0, 16(-3 tau0 + tau1 + sig) = tau1 + sig
    # => 15 sig_* = 48 tau0 - 15 tau1 = 3(16 tau0 - 5 tau1).
    sig_star = sp.factor((48 * taug[0] - 15 * taug[1]) / 15)
    req_zero(sig_star - (16 * X * Y + 24 * Y**2) / 5, "GMSV flop w=(0,1) exit sigma_*")
    # Check effective cone E = <(-3, 1), (4, -1)> at X = 1, Y = 0:
    ca, cb = sp.symbols("ca cb", nonnegative=True)
    q_eff = ca * sp.Matrix([-3, 1]) + cb * sp.Matrix([4, -1])
    Kinvg0 = Kinvg.subs({X: 1, Y: 0}, simultaneous=True)
    taug0 = taug.subs({X: 1, Y: 0}, simultaneous=True)
    muS2_eff = sp.factor(2 * (q_eff.T * Kinvg0 * q_eff)[0] / (q_eff.T * taug0)[0] ** 2)
    req_zero(muS2_eff.subs({ca: 1, cb: 0}, simultaneous=True) - 22, "GMSV flop q=(-3,1) muS2=22")
    req_zero(muS2_eff.subs({ca: 0, cb: 1}, simultaneous=True) - 2, "GMSV flop q=(4,-1) muS2=2")
    # Check 22 * (q.tau)^2 - 2 q^T Kinv q >= 0 for all ca, cb >= 0
    gap_eff = sp.expand(22 * (q_eff.T * taug0)[0] ** 2 - 2 * (q_eff.T * Kinvg0 * q_eff)[0])
    print(f"  GMSV flop 22*(q.tau)^2 - 2*q^T Kinv q = {gap_eff}")
    for coeff in sp.Poly(gap_eff, ca, cb).coeffs():
        require(bool(coeff > 0), f"GMSV flop cone bound coeff not > 0: {coeff}")
    # Non-BPS pair q = (16, -5) = (4, -1) - 4(-3, 1)
    qp, qm = sp.Matrix([4, -1]), sp.Matrix([-12, 4])
    req_mat_zero(qp - qm - sp.Matrix([16, -5]), "GMSV q_+ - q_- = (16, -5)")
    req_zero((qp.T * Kinvg0 * qm)[0] + R(28, 3), "GMSV q_+^T Kinv q_- = -28/3")
    req_zero(((qp + qm).T * Kinvg0 * (qp + qm))[0] - R(88, 3), "GMSV ||q_+ + q_-||^2 = 88/3")
    req_zero(((qp - qm).T * Kinvg0 * (qp - qm))[0] - R(200, 3), "GMSV ||q_+ - q_-||^2 = 200/3")
    req_zero(((qp - qm).T * taug)[0] - (16 * X * Y + 24 * Y**2), "GMSV (16,-5).tau = O(Y)", mode="expand")

    # 5.5: General-h^{1,1} BBHL (abstract 2x2 (tau, s0) block and concrete 2-mod + s0 3x3 check)
    Vv, xih, s0, mS, mT = sp.symbols("Vv xih s0 mS mT", real=True)
    # In the 2D subspace spanned by (e_tau = tau/sqrt(3), e_s = s0 d_{s0}),
    # K_{ij} = c_P P_{ij} + c_k k0_i k0_j, tau.k0 = -3, so:
    # H_11 = (1/3) tau^T K tau = 3 c_k = V(4V - xih)/(2V + xih)^2
    # H_12 = (1/sqrt(3)) s0 tau^i K_{i, s0} = (1/sqrt(3)) (-3) (-3 V xih / (2V + xih)^2) = 3 sqrt(3) V xih / (2V + xih)^2
    # H_22 = s0^2 K_{s0, s0} = (4 V^2 + V xih + 4 xih^2) / (2V + xih)^2
    H2 = sp.Matrix([
        [Vv * (4 * Vv - xih), 3 * sp.sqrt(3) * Vv * xih],
        [3 * sp.sqrt(3) * Vv * xih, 4 * Vv**2 + Vv * xih + 4 * xih**2],
    ]) / (2 * Vv + xih) ** 2
    H2_inv_pred = sp.Matrix([
        [(4 * Vv**2 + Vv * xih + 4 * xih**2) / (4 * Vv * (Vv - xih)), -3 * sp.sqrt(3) * xih / (4 * (Vv - xih))],
        [-3 * sp.sqrt(3) * xih / (4 * (Vv - xih)), (4 * Vv - xih) / (4 * (Vv - xih))],
    ])
    req_mat_zero(H2 * H2_inv_pred - sp.eye(2), "BBHL general-h^{1,1} (tau, s0) block inverse")
    req_zero(H2.det() - 4 * Vv * (Vv - xih) / (2 * Vv + xih) ** 2, "BBHL (tau, s0) det")
    # Also check K_{s0, s0} directly from K = -2 log(V + (xi/2) s0^(3/2)) - log(2 s0)
    u0, xi_s = sp.symbols("u0 xi_s", positive=True)
    ss = sp.symbols("ss", positive=True)
    K_s0 = -2 * sp.log(Vv + xi_s * ss ** R(3, 2) / 2) - sp.log(2 * ss)
    req_zero(
        (sp.diff(K_s0, ss, 2) * ss**2).subs(ss, u0**2).subs(xi_s, xih / u0**3) - H2[1, 1],
        "BBHL K_{s0, s0}",
    )
    # Concrete 2-modulus + s0 (3x3) check: V = sqrt(tb_1) * tb_2 (degree 3/2)
    bt1, bt2, bu1, bu2 = sp.symbols("bt1 bt2 bu1 bu2", positive=True)
    Vb2 = sp.sqrt(bt1) * bt2
    Kb2 = -2 * sp.log(Vb2 + xi_s * ss ** R(3, 2) / 2) - sp.log(2 * ss)
    sub_b2 = {bt1: bu1**2, bt2: bu2, ss: u0**2, xi_s: xih / u0**3}
    Hb2 = sp.Matrix([
        [sp.cancel(sp.diff(Kb2, p, q).subs(sub_b2, simultaneous=True)) for q in (bt1, bt2, ss)]
        for p in (bt1, bt2, ss)
    ])
    V_b = bu1 * bu2
    s_b = u0**2
    tau_b = sp.Matrix([bu1**2, bu2])
    k0_b = sp.Matrix([-1 / bu1**2, -2 / bu2])
    K0_b = sp.diag(1 / bu1**4, 2 / bu2**2)
    K0_b_inv = sp.diag(bu1**4, bu2**2 / 2)
    P_b = K0_b - R(1, 3) * (k0_b * k0_b.T)
    Pp_b = K0_b_inv - R(1, 3) * (tau_b * tau_b.T)
    Htt_p = (2 * V_b / (2 * V_b + xih)) * P_b + (V_b * (4 * V_b - xih) / (3 * (2 * V_b + xih) ** 2)) * (k0_b * k0_b.T)
    Hts_p = (-3 * V_b * xih / (s_b * (2 * V_b + xih) ** 2)) * k0_b
    Hss_p = sp.Matrix([[(4 * V_b**2 + V_b * xih + 4 * xih**2) / (s_b**2 * (2 * V_b + xih) ** 2)]])
    Hb2_pred = sp.Matrix.vstack(sp.Matrix.hstack(Htt_p, Hts_p), sp.Matrix.hstack(Hts_p.T, Hss_p))
    req_mat_zero(Hb2 - Hb2_pred, "BBHL concrete 2-mod + s0 H")
    Hitt_p = ((2 * V_b + xih) / (2 * V_b)) * Pp_b + ((4 * V_b**2 + V_b * xih + 4 * xih**2) / (12 * V_b * (V_b - xih))) * (tau_b * tau_b.T)
    Hits_p = (-3 * xih * s_b / (4 * (V_b - xih))) * tau_b
    Hiss_p = sp.Matrix([[(4 * V_b - xih) * s_b**2 / (4 * (V_b - xih))]])
    Hb2_inv_pred = sp.Matrix.vstack(sp.Matrix.hstack(Hitt_p, Hits_p), sp.Matrix.hstack(Hits_p.T, Hiss_p))
    req_mat_zero(Hb2 * Hb2_inv_pred - sp.eye(3), "BBHL concrete 2-mod + s0 H * H_inv = I")
    # Check degree-4 homogeneity: (1/2) (sqrt(3), 1) H2 (sqrt(3), 1)^T = 2
    sv2 = sp.Matrix([sp.sqrt(3), 1])
    req_zero(R(1, 2) * (sv2.T * H2 * sv2)[0] - 2, "BBHL degree-4 s^T H s / 2 = 2")
    # Check no-scale breaking K^{ij} K_i K_j - 3:
    ns = 3 * Vv * (4 * Vv**2 + Vv * xih + 4 * xih**2) / ((Vv - xih) * (2 * Vv + xih) ** 2) - 3
    req_zero(ns - 3 * xih * (Vv**2 + 7 * Vv * xih + xih**2) / ((Vv - xih) * (2 * Vv + xih) ** 2), "BBHL Eq (3.31)")
    # Check ceilings & differences
    fS2_dyn = 6 * Vv * (Vv - xih) / (4 * Vv**2 + Vv * xih + 4 * xih**2)
    fS2_fix = 3 * Vv * (4 * Vv - xih) / (2 * (2 * Vv + xih) ** 2)
    Tf2 = 6 * Vv / (4 * Vv - xih)
    req_zero(2 - fS2_dyn - 2 * (Vv + 2 * xih) ** 2 / (4 * Vv**2 + Vv * xih + 4 * xih**2), "BBHL 2 - fS2_dyn")
    req_zero(2 - Tf2 - 2 * (Vv - xih) / (4 * Vv - xih), "BBHL 2 - Tf2")
    req_zero(fS2_dyn - R(3, 2) + 3 * xih * (5 * Vv + 4 * xih) / (2 * (4 * Vv**2 + Vv * xih + 4 * xih**2)), "BBHL fS2_dyn - 3/2")
    req_zero(fS2_fix - R(3, 2) + 3 * xih * (5 * Vv + xih) / (2 * (2 * Vv + xih) ** 2), "BBHL fS2_fix - 3/2")
    req_zero(Tf2 - R(3, 2) - 3 * xih / (2 * (4 * Vv - xih)), "BBHL Tf2 - 3/2")
    req_zero(1 / fS2_dyn - 1 / fS2_fix - 9 * xih**2 / (2 * (Vv - xih) * (4 * Vv - xih)), "BBHL selective stab gap")
    # Uncorrected T_tree violation for all mT >= 0, 0 < xih < V
    gT_fix = (2 * Vv + xih) / (2 * Vv) * mT + 1 / fS2_fix
    gT_dyn = (2 * Vv + xih) / (2 * Vv) * mT + 1 / fS2_dyn
    Qw_b = 2 * Vv / (2 * Vv + xih) * mT + 2 * Vv * (4 * Vv - xih) / (3 * (2 * Vv + xih) ** 2)
    req_zero(
        (gT_fix - Qw_b)
        - (
            mT * xih * (4 * Vv + xih) / (2 * Vv * (2 * Vv + xih))
            + 2 * xih * (5 * Vv + xih) * (8 * Vv**2 + 3 * Vv * xih + xih**2)
            / (3 * Vv * (2 * Vv + xih) ** 2 * (4 * Vv - xih))
        ),
        "BBHL T_tree diff (fix)",
    )
    req_zero(
        (gT_dyn - Qw_b)
        - (
            mT * xih * (4 * Vv + xih) / (2 * Vv * (2 * Vv + xih))
            + xih * (40 * Vv**3 + 20 * Vv**2 * xih + 17 * Vv * xih**2 + 4 * xih**3)
            / (6 * Vv * (Vv - xih) * (2 * Vv + xih) ** 2)
        ),
        "BBHL T_tree diff (dyn)",
    )
    req_zero(sp.series((gT_dyn / Qw_b).subs({mT: 0, Vv: 1}, simultaneous=True), xih, 0, 2).removeO() - (1 + R(5, 2) * xih), "BBHL T_tree series dyn")
    req_zero(sp.series((gT_fix / Qw_b).subs({mT: 0, Vv: 1}, simultaneous=True), xih, 0, 2).removeO() - (1 + R(5, 2) * xih), "BBHL T_tree series fix")
    # P11169 aligned string w = (k^2 - 1, 3) at s = 1/k
    kk = sp.symbols("kk", positive=True)
    wk = sp.Matrix([kk**2 - 1, 3])
    Twk = R(1, 2) * (wk[0] * L + wk[1] * L * (1 - s) / 3) / Vp_s
    req_zero((R(1, 2) * (wk.T * Kp_s * wk)[0] / Twk**2).subs(s, 1 / kk) - R(2, 3), "P11169 w=(k^2-1,3) m_T=0")
    # P11169 xi = -zeta(3)*(-540)/(2*(2*pi)^3) = 135 zeta(3) / (4 pi^3)
    require(Fraction(540, 16) == Fraction(135, 4), "P11169 xi prefactor")
    xi_a = arb(135) * arb(3).zeta() / (arb(4) * arb.pi() ** 3)
    require(xi_a > arb("1.308426061598441964"), "xi lower")
    require(xi_a < arb("1.308426061598441965"), "xi upper")
    print(f"  xi (P11169, chi=-540) = {xi_a.str(25)}")
    print("  PASS: Section 5 identities and arb bounds verified.")
    return Kp_s.subs(L, 1), s


def check_section_6(kp1_ref=None):
    print("[Section 6] Non-BPS obstructions and 4D Yukawa screening")

    # 6.1(a): P11169 BPS+anti-BPS pair inner products (at L = 1)
    s = sp.symbols("s", positive=True)
    Kp1 = sp.Matrix([
        [54 * (s**3 + 2) / ((s - 1) ** 2 * (s**2 + s + 1) ** 2), 18 * (s + 2) / (s**2 + s + 1) ** 2],
        [18 * (s + 2) / (s**2 + s + 1) ** 2, 6 * (s**2 + 4 * s + 1) / (s * (s**2 + s + 1) ** 2)],
    ])
    if kp1_ref is None:
        pt1, pt2 = sp.symbols("pt1 pt2", positive=True)
        _, _, _, Kp_tmp, _ = cy_from_prepotential(R(1, 18) * (pt1**3 - (pt1 - 3 * pt2) ** 3), (pt1, pt2))
        kp1_mat = Kp_tmp.subs({pt1: 1, pt2: (1 - s) / 3}, simultaneous=True)
    else:
        kp1_mat, s_ref = kp1_ref
        kp1_mat = kp1_mat.subs(s_ref, s)
    req_mat_zero(Kp1 - kp1_mat, "P11169 Kp1 matches Kp_s(L=1)")
    Kinv1 = Kp1.inv().applyfunc(sp.factor)
    req_zero((sp.Matrix([3, 1]).T * Kinv1 * sp.Matrix([0, 1]))[0] - s**2 / 4, "P11169 (3,1).(0,1)")
    req_zero(
        (sp.Matrix([1, 0]).T * Kinv1 * sp.Matrix([0, 1]))[0] + s * (1 - s) ** 2 * (s + 2) / 36,
        "P11169 (1,0).(0,1)",
    )
    req_zero(
        (sp.Matrix([1, -3]).T * Kp1 * sp.Matrix([0, 1]))[0] + 18 * (2 * s + 1) / (s * (s**2 + s + 1) ** 2),
        "P11169 (1,-3).(0,1)",
    )
    req_zero(
        (sp.Matrix([1, 0]).T * Kp1 * sp.Matrix([0, 1]))[0] - 18 * (s + 2) / (s**2 + s + 1) ** 2,
        "P11169 (1,0).(0,1) string",
    )

    # 6.1(b): Non-Kahler G-f misalignment (2x2 diagonalized in f^{-1/2} frame)
    l1, l2, u1, u2 = sp.symbols("l1 l2 u1 u2", positive=True)
    Rmat = sp.diag(l1, l2)
    uv = sp.Matrix([u1, u2])
    req_zero((uv.T * Rmat.inv() * uv)[0] - (u1**2 / l1 + u2**2 / l2), "misalignment R^-1")
    req_zero((uv.T * Rmat * uv)[0] - (l1 * u1**2 + l2 * u2**2), "misalignment R")

    # 6.2: Bessel K_0, K_1, K_2 identities and 4D/2D Yukawa Green's functions
    z, m, r = sp.symbols("z m r", positive=True)
    chi1 = z * sp.besselk(1, z)
    chi2 = R(1, 2) * z**2 * sp.besselk(2, z)
    req_zero(chi2 - chi1 - R(1, 2) * z**2 * sp.besselk(0, z), "chi2 - chi1 = (1/2) z^2 K0", mode="simplify")
    req_zero(sp.diff(chi1, z) + z * sp.besselk(0, z), "chi1' = -z K0", mode="simplify")
    req_zero(sp.diff(chi2, z) + R(1, 2) * z**2 * sp.besselk(1, z), "chi2' = -(1/2) z^2 K1", mode="simplify")
    D4 = m * sp.besselk(1, m * r) / (4 * sp.pi**2 * r)
    D2 = sp.besselk(0, m * r) / (2 * sp.pi)
    req_zero(-sp.diff(D4, r) - chi2.subs(z, m * r) / (2 * sp.pi**2 * r**3), "-d_r D4", mode="simplify")
    req_zero(-sp.diff(D2, r) - chi1.subs(z, m * r) / (2 * sp.pi * r), "-d_r D2", mode="simplify")
    # Verify (-nabla^2 + m^2) D4 = 0 and (-nabla^2 + m^2) D2 = 0 for r > 0
    req_zero(-(sp.diff(D4, r, 2) + 3 * sp.diff(D4, r) / r) + m**2 * D4, "4D Yukawa PDE", mode="simplify")
    req_zero(-(sp.diff(D2, r, 2) + sp.diff(D2, r) / r) + m**2 * D2, "2D Yukawa PDE", mode="simplify")

    # Certified numerical illustration of the (x_1, x_2) window for g^2 / Q^2 = 2
    def chi1_arb(za):
        kv = acb(za).bessel_k(acb(1))
        require(kv.real.is_finite() and kv.imag.is_finite() and kv.imag.contains(0), "K_1(real) finite and imag contains 0")
        return za * kv.real

    def chi2_arb(za):
        kv = acb(za).bessel_k(acb(2))
        require(kv.real.is_finite() and kv.imag.is_finite() and kv.imag.contains(0), "K_2(real) finite and imag contains 0")
        return (za * za / arb(2)) * kv.real

    half = arb(1) / arb(2)
    x1_ball, _, _ = bisect_root_decreasing(lambda za: chi1_arb(za) - half, Fraction(1, 2), Fraction(2, 1), 100)
    x2_ball, _, _ = bisect_root_decreasing(lambda za: chi2_arb(za) - half, Fraction(1, 1), Fraction(3, 1), 100)
    require(x1_ball < x2_ball, "x_1 < x_2 for g^2/Q^2 = 2")
    require(x1_ball > arb("1.257151390677570459"), "x_1 lower")
    require(x1_ball < arb("1.257151390677570460"), "x_1 upper")
    require(x2_ball > arb("2.026996389655237572"), "x_2 lower")
    require(x2_ball < arb("2.026996389655237573"), "x_2 upper")
    print(f"  Yukawa (g^2/Q^2=2): x_1 = {x1_ball.str(20)}, x_2 = {x2_ball.str(20)}")
    print("  PASS: Section 6 identities and arb bounds verified.")


def main():
    ctx.dps = 60
    print("PC-5010 exact and certified-interval verification")
    print(
        f"Environment: Python {sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}, "
        f"SymPy {sp.__version__}, python-flint {flint.__version__}, arb dps={ctx.dps}"
    )
    check_section_2()
    check_section_3()
    check_section_4()
    kp1_ref = check_section_5()
    check_section_6(kp1_ref)
    print(f"ALL {CHECKS} CHECKS PASSED.")


if __name__ == "__main__":
    main()
