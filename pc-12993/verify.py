"""Standalone exact offline verifier for PC-12993.

Uses only exact integer, rational, and symbolic arithmetic (Python standard
library fractions/itertools/sys, SymPy, and python-flint fmpq/fmpz_mpoly_ctx).
No floating-point arithmetic, no file I/O, no randomness, and no network access.
"""

from fractions import Fraction
from itertools import permutations
import sys

import flint
from flint import fmpq, fmpz_mpoly_ctx
import sympy as sp

CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean guard raising RuntimeError on any non-True input."""
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError("verification error: " + msg)
    CHECK_COUNT += 1


def require_zero(expr, msg):
    """Check that a SymPy expression equals zero."""
    require(expr == 0, msg)


def require_mat_zero(mat, msg):
    """Check that every entry of a SymPy Matrix is identically zero."""
    require(mat.is_zero_matrix is True, msg)


def eps3(i, j, k):
    """Three-dimensional Levi-Civita symbol."""
    if (i, j, k) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        return 1
    if (i, j, k) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)):
        return -1
    return 0


def d_poly(h, k, l, m, c34):
    """Quartic invariant D(H, K, L, M) with caller-supplied exact 3/4."""
    return (
        h * l * l * l
        + c34 * k * k * l * l
        - 2 * k * k * k * m
        - 3 * h * k * l * m
        - h * h * m * m
    )


def p_poly(h, k, l, m, c32):
    """Cubic invariant P(H, K, L, M) = K^3 + (3/2) H K L + H^2 M."""
    return k * k * k + c32 * h * k * l + h * h * m


def c_pair(hi, ki, li, mi, hj, kj, lj, mj, c32):
    """Symplectic pairing c_{ij} = h_i m_j - m_i h_j + (3/2)(k_i l_j - k_j l_i)."""
    return hi * mj - mi * hj + c32 * (ki * lj - kj * li)


def verify_section1_core():
    """Verify core GH metric, gauge, scaling, beta_ij, Hopf, horizon, and KSE identities."""
    print("[Section 1] Core GH identities, smoothness, and Killing spinor")
    r34 = sp.Rational(3, 4)
    r32 = sp.Rational(3, 2)
    r12 = sp.Rational(1, 2)

    h, k, l, m, c = sp.symbols("H K L M c")
    q = k * k + h * l
    p = p_poly(h, k, l, m, r32)
    d = d_poly(h, k, l, m, r34)

    # 1a. Fundamental algebraic identity and metric/inverse in (t, psi, x1, x2, x3).
    require_zero(sp.expand(q**3 - p**2 - h**2 * d), "Q^3 - P^2 = H^2 D")
    f = h / q
    w_psi = k**3 / h**2 + r32 * k * l / h + m
    require_zero(sp.cancel(-f**2 - (-h**2 / q**2)), "g00")
    require_zero(sp.cancel(-f**2 * w_psi - (-p / q**2)), "g01")
    require_zero(sp.cancel(-f**2 * w_psi**2 + 1 / (f * h) - d / q**2), "g11")
    require_zero(sp.cancel(h / f - q), "g_ab = Q delta_ab")
    require_zero(sp.cancel((-h**2 / q**2) * (d / q**2) - (-p / q**2)**2 + 1 / q), "det g01 = -1/Q")
    require_zero(sp.cancel(f * w_psi - k / h - (r12 * k * l + h * m) / q), "A_psi smooth")
    require_zero(
        sp.expand(d.subs({h: 0}, simultaneous=True) - k**2 * (r34 * l**2 - 2 * k * m)),
        "D at h=0",
    )

    # Full 5x5 metric and inverse metric with abstract (Q, H, P, D) and Q^3 = P^2 + H^2 D.
    qs, ps, ds = sp.symbols("Qs Ps Ds")
    wh = sp.symbols("w1 w2 w3")
    ch = sp.symbols("c1 c2 c3")
    g00 = -h**2 / qs**2
    g01 = -ps / qs**2
    g11 = ds / qs**2
    gmat = sp.zeros(5, 5)
    gmat[0, 0] = g00
    gmat[0, 1] = g01
    gmat[1, 0] = g01
    gmat[1, 1] = g11
    for a in range(3):
        gmat[0, 2 + a] = g00 * wh[a] + g01 * ch[a]
        gmat[2 + a, 0] = gmat[0, 2 + a]
        gmat[1, 2 + a] = g01 * wh[a] + g11 * ch[a]
        gmat[2 + a, 1] = gmat[1, 2 + a]
        for b in range(3):
            gmat[2 + a, 2 + b] = (
                (qs if a == b else 0)
                + g00 * wh[a] * wh[b]
                + g01 * (wh[a] * ch[b] + wh[b] * ch[a])
                + g11 * ch[a] * ch[b]
            )
    w2 = sum(wh[a]**2 for a in range(3))
    c2 = sum(ch[a]**2 for a in range(3))
    wc = sum(wh[a] * ch[a] for a in range(3))
    ginv = sp.zeros(5, 5)
    ginv[0, 0] = (w2 - ds) / qs
    ginv[0, 1] = (wc - ps) / qs
    ginv[1, 0] = ginv[0, 1]
    ginv[1, 1] = (c2 + h**2) / qs
    for a in range(3):
        ginv[0, 2 + a] = -wh[a] / qs
        ginv[2 + a, 0] = -wh[a] / qs
        ginv[1, 2 + a] = -ch[a] / qs
        ginv[2 + a, 1] = -ch[a] / qs
        ginv[2 + a, 2 + a] = 1 / qs
    prod = (gmat * ginv - sp.eye(5)).applyfunc(
        lambda z: sp.cancel(z.subs({ds: (qs**3 - ps**2) / h**2}, simultaneous=True))
    )
    require_mat_zero(prod, "5x5 g * ginv = I")

    # 1b. Gauge invariance, discrete sign flip, and scaling.
    kp = k + c * h
    lp = l - 2 * c * k - c**2 * h
    mp = m - r32 * c * l + r32 * c**2 * k + r12 * c**3 * h
    require_zero(sp.expand((kp**2 + h * lp) - q), "gauge Q")
    require_zero(sp.expand(p_poly(h, kp, lp, mp, r32) - p), "gauge P")
    require_zero(sp.expand(d_poly(h, kp, lp, mp, r34) - d), "gauge D")
    require_zero(
        sp.cancel((r12 * kp * lp + h * mp) / (kp**2 + h * lp) - (r12 * k * l + h * m) / q + c),
        "gauge A_psi shift -c",
    )
    h1, k1, l1, m1, h2, k2, l2, m2 = sp.symbols("h1 k1 l1 m1 h2 k2 l2 m2")
    k1p, l1p, m1p = k1 + c * h1, l1 - 2 * c * k1 - c**2 * h1, m1 - r32 * c * l1 + r32 * c**2 * k1 + r12 * c**3 * h1
    k2p, l2p, m2p = k2 + c * h2, l2 - 2 * c * k2 - c**2 * h2, m2 - r32 * c * l2 + r32 * c**2 * k2 + r12 * c**3 * h2
    require_zero(
        sp.expand(c_pair(h1, k1p, l1p, m1p, h2, k2p, l2p, m2p, r32) - c_pair(h1, k1, l1, m1, h2, k2, l2, m2, r32)),
        "gauge c_ij",
    )
    # Fixed-point relations preserved by gauge shift for h_i = +-1.
    for hi_val in (1, -1):
        li_v = -hi_val * k1**2
        mi_v = r12 * k1**3
        kip = k1 + c * hi_val
        lip = li_v - 2 * c * k1 - c**2 * hi_val
        mip = mi_v - r32 * c * li_v + r32 * c**2 * k1 + r12 * c**3 * hi_val
        require_zero(sp.expand(lip - (-hi_val * kip**2)), "gauge fp l_i")
        require_zero(sp.expand(mip - r12 * kip**3), "gauge fp m_i")
        # Fixed-point limit r_i Q matches KL eq. (144).
        qij_raw = 2 * k1 * k2 + hi_val * l2 + li_v * h2
        qij_kl = 2 * k1 * k2 - hi_val * (h2 * k1**2 - l2)
        require_zero(sp.expand(qij_raw - qij_kl), "fp eq 144")
    # ADM mass invariance when sum h_i = 1.
    ks, ls = sp.symbols("ks ls")
    require_zero(sp.expand((ks + c)**2 + (ls - 2 * c * ks - c**2) - (ks**2 + ls)), "gauge M_ADM")
    # Discrete sign flip (K, M) -> (-K, -M).
    require_zero(sp.expand((-k)**2 + h * l - q), "flip Q")
    require_zero(sp.expand(d_poly(h, -k, l, -m, r34) - d), "flip D")
    require_zero(
        sp.expand(c_pair(h1, -k1, l1, -m1, h2, -k2, l2, -m2, r32) + c_pair(h1, k1, l1, m1, h2, k2, l2, m2, r32)),
        "flip c_ij",
    )
    # Scaling x = s^2 x_tilde.
    sc = sp.Symbol("sc")
    require_zero(sp.expand((k / sc)**2 + (h / sc**2) * l - q / sc**2), "scale Q")
    require_zero(sp.expand(d_poly(h / sc**2, k / sc, l, sc * m, r34) - d / sc**2), "scale D")
    require_zero(
        sp.expand(c_pair(h1, sc * k1, sc**2 * l1, sc**3 * m1, h2, sc * k2, sc**2 * l2, sc**3 * m2, r32)
                  - sc**3 * c_pair(h1, k1, l1, m1, h2, k2, l2, m2, r32)),
        "scale c_ij",
    )
    require_zero(
        sp.expand(d_poly(h1, sc * k1, sc**2 * l1, sc**3 * m1, r34) - sc**6 * d_poly(h1, k1, l1, m1, r34)),
        "scale D_i",
    )

    # 1c. Completion of the square (Theorem 3) and global timelike field T = V + eta * alpha * W.
    th0, th1, dx2, et = sp.symbols("th0 th1 dx2 et")
    gxx = g00 * th0**2 + 2 * g01 * th0 * th1 + g11 * th1**2 + qs * dx2
    gxx_sq = (ds / qs**2) * (th1 - (ps / ds) * th0)**2 + (qs / ds) * (ds * dx2 - th0**2)
    require_zero(
        sp.cancel((gxx - gxx_sq).subs({h**2: (qs**3 - ps**2) / ds}, simultaneous=True)),
        "4D completion of square",
    )
    alpha = ps / (1 + ps**2 + ds**2)
    gtt_t = -h**2 - 2 * ps * (et * alpha) + ds * (et * alpha)**2
    gtt_t_exp = -h**2 - et * ps**2 * (2 + 2 * ps**2 + 2 * ds**2 - et * ds) / (1 + ps**2 + ds**2)**2
    require_zero(sp.cancel(gtt_t - gtt_t_exp), "g(T, T) identity")
    require_zero(
        sp.expand((2 + 2 * ds**2 - et * ds) - (2 * (ds - et / 4)**2 + 2 - et**2 / 8)),
        "g(T, T) quadratic bound",
    )
    require_zero(sp.cancel((-h**2 - ps * et * alpha) - (-h**2 - et * ps**2 / (1 + ps**2 + ds**2))), "g(V, T)")

    # 1d. Manifestly smooth beta_ij formula, |beta_ij|^2, and *_3 d(beta_ij) = KL eq. (147).
    ri, rj, aa = sp.symbols("ri rj aa")
    ud = (rj**2 - ri**2 - aa**2) / 2
    vd = (rj**2 - ri**2 + aa**2) / 2
    uv = (ri**2 + rj**2 - aa**2) / 2
    cross2 = (ri + rj + aa) * (ri + rj - aa) * (aa + ri - rj) * (aa + rj - ri) / 4
    require_zero(sp.expand(aa**2 * rj**2 - vd**2 - cross2), "Heron |d x v|^2")
    bracket = ud / (ri * aa) - vd / (rj * aa) - uv / (ri * rj) + 1
    require_zero(sp.cancel(bracket / cross2 - (-2 / (aa * ri * rj * (ri + rj + aa)))), "smooth beta_ij")
    require_zero(
        sp.cancel(
            4 * cross2 / (aa**2 * ri**2 * rj**2 * (ri + rj + aa)**2)
            - (ri + rj - aa) * (aa + ri - rj) * (aa + rj - ri) / (aa**2 * ri**2 * rj**2 * (ri + rj + aa))
        ),
        "|beta_ij|^2",
    )
    # Symbolic curl of beta_ij for a_i = (0, 0, a), a_j = (0, 0, 0), d = (0, 0, a) (SO(3)-covariant).
    x, y, z = sp.symbols("x y z")
    # Express d(beta_ij) using implicit derivatives d(ri)/dx_k = u_k/ri, d(rj)/dx_k = v_k/rj.
    uvec = (x, y, z - aa)
    vvec = (x, y, z)
    bfac = -2 / (ri * rj * (ri + rj + aa))
    bvec = (-y * bfac, x * bfac, sp.Integer(0))
    coords = (x, y, z)

    def d_imp(expr, idx):
        return (
            sp.diff(expr, coords[idx])
            + sp.diff(expr, ri) * uvec[idx] / ri
            + sp.diff(expr, rj) * vvec[idx] / rj
        )

    curl_b = [
        d_imp(bvec[2], 1) - d_imp(bvec[1], 2),
        d_imp(bvec[0], 2) - d_imp(bvec[2], 0),
        d_imp(bvec[1], 0) - d_imp(bvec[0], 1),
    ]
    # Substitute z = (rj^2 - ri^2 + a^2)/(2a) and x^2 + y^2 = rj^2 - z^2.
    z_sub = (rj**2 - ri**2 + aa**2) / (2 * aa)
    for idx in range(3):
        rhs_i = (
            (1 / ri) * (-vvec[idx] / rj**3)
            - (1 / rj) * (-uvec[idx] / ri**3)
            + (1 / aa) * (-uvec[idx] / ri**3 + vvec[idx] / rj**3)
        )
        diff_i = (curl_b[idx] - rhs_i).subs({z: z_sub}, simultaneous=True)
        num_i, _ = sp.fraction(sp.together(diff_i))
        num_i = sp.expand(num_i)
        if idx == 2:
            num_i = sp.expand(num_i.subs({x**2: rj**2 - z_sub**2 - y**2}, simultaneous=True))
        require_zero(num_i, f"*_3 d(beta_ij) comp {idx}")

    # Verify *_3 d(omega_hat) = H dM - M dH + (3/2)(K dL - L dK) for symbolic N = 3 with bubble eqs.
    hs = sp.symbols("ha hb hc")
    ks3 = sp.symbols("ka kb kc")
    ls3 = sp.symbols("la lb lc")
    ms3 = sp.symbols("ma mb mc")
    ir = sp.symbols("ir0 ir1 ir2")
    dir_ = sp.symbols("dr0 dr1 dr2")
    aij = {(0, 1): sp.Symbol("a01"), (0, 2): sp.Symbol("a02"), (1, 2): sp.Symbol("a12")}
    for (i, j), val in list(aij.items()):
        aij[(j, i)] = val
    m_inf3 = sp.Symbol("minf3")
    h_tot = sum(hs[i] * ir[i] for i in range(3))
    k_tot = sum(ks3[i] * ir[i] for i in range(3))
    l_tot = 1 + sum(ls3[i] * ir[i] for i in range(3))
    m_tot = m_inf3 + sum(ms3[i] * ir[i] for i in range(3))
    dh_tot = sum(hs[i] * dir_[i] for i in range(3))
    dk_tot = sum(ks3[i] * dir_[i] for i in range(3))
    dl_tot = sum(ls3[i] * dir_[i] for i in range(3))
    dm_tot = sum(ms3[i] * dir_[i] for i in range(3))
    jw_rhs = h_tot * dm_tot - m_tot * dh_tot + r32 * (k_tot * dl_tot - l_tot * dk_tot)
    jw_lhs = sp.Integer(0)
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            wij = hs[i] * ms3[j] + r32 * ks3[i] * ls3[j]
            jw_lhs += wij * (ir[i] * dir_[j] - ir[j] * dir_[i] + (dir_[i] - dir_[j]) / aij[(i, j)])
    bub_rem = sp.Integer(0)
    for i in range(3):
        bi = hs[i] * m_inf3 + r32 * ks3[i] + sum(
            c_pair(hs[i], ks3[i], ls3[i], ms3[i], hs[j], ks3[j], ls3[j], ms3[j], r32) / aij[(i, j)]
            for j in range(3) if j != i
        )
        bub_rem -= bi * dir_[i]
    require_zero(sp.expand(jw_rhs - (jw_lhs + bub_rem)), "N=3 *_3 d(omega_hat) with bubble remainder")

    # 1e. Fixed-point Hopf coordinates (both h_i = +-1), omega analyticity, and Spin(4) lift.
    u1, u2, u3, u4 = sp.symbols("u1 u2 u3 u4")
    du = sp.symbols("du1 du2 du3 du4")
    us = (u1, u2, u3, u4)
    d1, d2, d3 = sp.symbols("d1 d2 d3")
    r2u = u1**2 + u2**2 + u3**2 + u4**2
    ri_u = r2u / 4

    # Clifford algebra (mostly plus): {GAM_a, GAM_b} = 2 eta_{ab}, GAM_{01234} = +i I_4.
    im = sp.I
    sig1 = sp.Matrix([[0, 1], [1, 0]])
    sig2 = sp.Matrix([[0, -im], [im, 0]])
    sig3 = sp.Matrix([[1, 0], [0, -1]])
    id2 = sp.eye(2)
    z2 = sp.zeros(2)

    def blk(a, b, c_, d_):
        return sp.BlockMatrix([[a, b], [c_, d_]]).as_explicit()

    gam = [
        im * blk(id2, z2, z2, -id2),
        blk(z2, id2, id2, z2),
        blk(z2, im * sig1, -im * sig1, z2),
        blk(z2, im * sig2, -im * sig2, z2),
        blk(z2, im * sig3, -im * sig3, z2),
    ]
    eta_m = (-1, 1, 1, 1, 1)
    for a in range(5):
        for b in range(5):
            require_mat_zero(
                gam[a] * gam[b] + gam[b] * gam[a] - (2 * eta_m[a] if a == b else 0) * sp.eye(4),
                f"Clifford ({a},{b})",
            )
    require_mat_zero(gam[0] * gam[1] * gam[2] * gam[3] * gam[4] - im * sp.eye(4), "GAM_01234 = i")
    require_mat_zero(gam[1] * gam[2] * gam[3] * gam[4] - blk(id2, z2, z2, -id2), "GAM_1234")
    gam_u = [eta_m[a] * gam[a] for a in range(5)]
    g01_m = gam[0] * gam[1]
    require_mat_zero(g01_m * g01_m - sp.eye(4), "(GAM_0 GAM_1)^2 = I")
    pp = (sp.eye(4) + g01_m) * r12
    pm = (sp.eye(4) - g01_m) * r12

    # Check symplectic-Majorana charge-conjugation matrix B: B GAM_a^* B^{-1} = -GAM_a, B^* B = -I.
    # Conjugating the KSE flips +i F to -i F, while odd products of GAM_a flip sign under B.
    b_cc = blk(im * sig2, z2, z2, -im * sig2)
    require_mat_zero(b_cc.conjugate() * b_cc + sp.eye(4), "B^* B = -I")
    for a in range(5):
        require_mat_zero(b_cc * gam[a].conjugate() * b_cc.inv() + gam[a], f"B GAM_{a}^* B^-1 = -GAM_{a}")
    # Verify B maps (e_0, e_1) into span(e_0, e_1) (since B is block diagonal and B (G01)^* B^-1 = +G01).
    require_mat_zero(b_cc * g01_m.conjugate() * b_cc.inv() - g01_m, "B commutes with G01 conj")

    # Verify (GAM_12 + GAM_34) annihilates upper chirality, (GAM_12 - GAM_34) annihilates lower chirality.
    for (i, j, k_, l_) in ((1, 2, 3, 4), (1, 3, 4, 2), (1, 4, 2, 3)):
        sd_gen = gam[i] * gam[j] + gam[k_] * gam[l_]
        asd_gen = gam[i] * gam[j] - gam[k_] * gam[l_]
        require_mat_zero(sd_gen[:, :2], f"SD kills upper ({i},{j})")
        require_mat_zero(asd_gen[:, 2:], f"ASD kills lower ({i},{j})")

    # Verify horizon spinor non-vanishing: (GAM_1 GAM_r)^2 = -I for unit n in S^2.
    n1, n2, n3 = sp.symbols("n1 n2 n3")
    gam_r = n1 * gam[2] + n2 * gam[3] + n3 * gam[4]
    require_mat_zero(
        ((gam[1] * gam_r)**2 + (n1**2 + n2**2 + n3**2) * sp.eye(4)).applyfunc(sp.expand),
        "(GAM_1 GAM_r)^2 = -|n|^2 I",
    )
    require_mat_zero(
        ((gam[0] * gam_r) * g01_m + g01_m * (gam[0] * gam_r)).applyfunc(sp.expand),
        "{GAM_0 GAM_r, GAM_0 GAM_1} = 0",
    )
    require_mat_zero(
        ((gam[0] * gam_r)**2 - (n1**2 + n2**2 + n3**2) * sp.eye(4)).applyfunc(sp.expand),
        "(GAM_0 GAM_r)^2 = |n|^2 I",
    )
    # Check pp * gam_0 * gam_r = (1/2)(gam_0 gam_r + gam_1 gam_r) (note g01 * g0 * gr = -g0^2 g1 gr = g1 gr).
    require_mat_zero(
        (g01_m * gam[0] * gam_r - gam[1] * gam_r).applyfunc(sp.expand),
        "G01 G0 Gr = G1 Gr",
    )

    for hi_val in (1, -1):
        x1 = (u1 * u3 + u2 * u4) * r12
        x2 = hi_val * (u2 * u3 - u1 * u4) * r12
        x3 = (u1**2 + u2**2 - u3**2 - u4**2) * sp.Rational(1, 4)
        require_zero(sp.expand(x1**2 + x2**2 + x3**2 - ri_u**2), f"Hopf r^2 hi={hi_val}")
        dx = [sum(sp.diff(xv, us[idx]) * du[idx] for idx in range(4)) for xv in (x1, x2, x3)]
        rb0 = (u1 * du[1] - u2 * du[0] + u3 * du[3] - u4 * du[2]) * r12
        require_zero(
            sp.expand(rb0**2 + dx[0]**2 + dx[1]**2 + dx[2]**2 - ri_u * sum(w**2 for w in du)),
            f"Hopf flat metric hi={hi_val}",
        )
        # Check d(B0) = hi * *_3 d(1/r) = -hi * (x1 dx2^dx3 + x2 dx3^dx1 + x3 dx1^dx2) / r^3 on R^4 \ {0}.
        b0_c = [(-u2 * r12) / ri_u, (u1 * r12) / ri_u, (-u4 * r12) / ri_u, (u3 * r12) / ri_u]
        xv_list = (x1, x2, x3)
        jac = [[sp.diff(xv_list[a], us[idx]) for idx in range(4)] for a in range(3)]
        for p_i in range(4):
            for q_i in range(p_i + 1, 4):
                db0_pq = sp.diff(b0_c[q_i], us[p_i]) - sp.diff(b0_c[p_i], us[q_i])
                star_pq = sp.Integer(0)
                for (a, b, c_) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                    star_pq += -hi_val * xv_list[a] * (jac[b][p_i] * jac[c_][q_i] - jac[b][q_i] * jac[c_][p_i]) / ri_u**3
                require_zero(sp.cancel(db0_pq - star_pq), f"dB0 hi={hi_val} ({p_i},{q_i})")
        # Check exact polynomial identity for h_i (d.x)(r_i B_0) + (d x x).dx.
        ddotx = d1 * x1 + d2 * x2 + d3 * x3
        dcross = (
            (d2 * x3 - d3 * x2) * dx[0]
            + (d3 * x1 - d1 * x3) * dx[1]
            + (d1 * x2 - d2 * x1) * dx[2]
        )
        sigma_d = r12 * (
            hi_val * d1 * (u1 * du[3] - u4 * du[0] + u3 * du[1] - u2 * du[2])
            + d2 * (u1 * du[2] - u3 * du[0] + u2 * du[3] - u4 * du[1])
            + hi_val * d3 * (u1 * du[1] - u2 * du[0] - u3 * du[3] + u4 * du[2])
        )
        require_zero(sp.expand(hi_val * ddotx * rb0 + dcross - ri_u * sigma_d), f"Hopf sigma_d hi={hi_val}")
        # Check full fixed-point pair 1-form identity (with rj^2 = ri^2 + 2 d.x + a^2).
        alpha_raw = hi_val * (1 / rj - 1 / aa) * (rb0 / ri_u) - 2 * dcross / (aa * ri_u * rj * (ri_u + rj + aa))
        alpha_smooth = (
            -hi_val * ri_u * rb0 / (aa * rj * (aa + rj))
            - 2 * hi_val * ddotx * rb0 / (aa * rj * (aa + rj) * (ri_u + rj + aa))
            - 2 * sigma_d / (aa * rj * (ri_u + rj + aa))
        )
        num_a, _ = sp.fraction(sp.together(alpha_raw - alpha_smooth))
        _, rem_a = sp.div(sp.Poly(sp.expand(num_a), rj), sp.Poly(rj**2 - (ri_u**2 + 2 * ddotx + aa**2), rj))
        require(rem_a.is_zero is True, f"Hopf alpha_ij smooth hi={hi_val}")
        # Check north/south-pole Hopf relation: z1 = u1+i u2, z2 = u3+i u4 => z1 conj(z2) = 2(x1 + i hi x2).
        z1_c = u1 + im * u2
        z2_c = u3 + im * u4
        require_zero(sp.expand(z1_c * (u3 - im * u4) - 2 * (x1 + im * hi_val * x2)), f"Hopf z1 z2* hi={hi_val}")
        require_zero(sp.expand(u1**2 + u2**2 - 2 * (ri_u + x3)), f"Hopf |z1|^2 hi={hi_val}")
        require_zero(sp.expand(u3**2 + u4**2 - 2 * (ri_u - x3)), f"Hopf |z2|^2 hi={hi_val}")
        # Check oriented SO(4) matrix M(u) and explicit Spin(4) lift.
        # Oriented Cartesian coords: w = (hi*u1, u2, u3, u4).
        m_mat = sp.Matrix([
            [-u2, u1, -u4, u3],
            [2 * jac[0][idx] for idx in range(4)],
            [2 * jac[1][idx] for idx in range(4)],
            [2 * jac[2][idx] for idx in range(4)],
        ])
        if hi_val == -1:
            m_mat = m_mat * sp.diag(-1, 1, 1, 1)
        require_mat_zero((m_mat * m_mat.T - r2u * sp.eye(4)).applyfunc(sp.expand), f"Hopf M M^T hi={hi_val}")
        require_zero(sp.cancel(m_mat.det() - r2u**2), f"Hopf det M hi={hi_val}")
        # Explicit Spin(4) lift of R(u) = M(u)/|u| (up to constant SO(4) permutation):
        # Verify M(u) * M(u_0)^T lies in the exact SU(2)_+ (hi=+1) or SU(2)_- (hi=-1) subgroup
        # by checking S_u^{-1} GAM_{1+a} S_u = sum_b (N(u)/|u|)_{a,b} GAM_{1+b} with S_u = diag(I_2, U) or diag(U^dag, I_2).
        # Normalize at u_0 = (0, 1, 0, 0) so R_0 = M(u_0) in SO(4), then N(u) = M(u) R_0^T has N(u_0) = I_4.
        r0_mat = m_mat.subs({u1: 0, u2: 1, u3: 0, u4: 0}, simultaneous=True)
        n_mat = (m_mat * r0_mat.T).applyfunc(sp.expand)
        require_mat_zero(
            n_mat.subs({u1: 0, u2: 1, u3: 0, u4: 0}, simultaneous=True) - sp.eye(4),
            f"Hopf N(u0)=I hi={hi_val}",
        )
        # In our chiral basis, GAM_{1+a} = blk(0, q_a, q_a^dag, 0) with q = (I, i s1, i s2, i s3).
        # For S = blk(L_s, 0, 0, R_s), S^{-1} GAM_{1+a} S has upper-right L_s^dag q_a R_s.
        # For a=0 (q_0 = I): L_s^dag R_s = sum_b N_{0,b} q_b.
        q_basis = (id2, im * sig1, im * sig2, im * sig3)
        u_su2 = sum((n_mat[0, b] * q_basis[b] for b in range(4)), z2)
        u_su2_dag = n_mat[0, 0] * id2 - sum((n_mat[0, b] * q_basis[b] for b in range(1, 4)), z2)
        require_mat_zero((u_su2 * u_su2_dag - r2u * id2).applyfunc(sp.expand), f"U_su2 unitary hi={hi_val}")
        require_zero(sp.expand(u_su2.det() - r2u), f"U_su2 det hi={hi_val}")
        if hi_val == 1:
            # S = blk(I_2, 0, 0, U/|u|) fixes upper chirality (eta) identically.
            for a in range(4):
                lhs_ur = (q_basis[a] * u_su2).applyfunc(sp.expand)
                rhs_ur = sum((n_mat[a, b] * q_basis[b] for b in range(4)), z2).applyfunc(sp.expand)
                require_mat_zero(lhs_ur - rhs_ur, f"Spin(4) lift hi=+1 a={a}")
                lhs_ll = (u_su2_dag * q_basis[a].H).applyfunc(sp.expand)
                rhs_ll = sum((n_mat[a, b] * q_basis[b].H for b in range(4)), z2).applyfunc(sp.expand)
                require_mat_zero(lhs_ll - rhs_ll, f"Spin(4) lift LL hi=+1 a={a}")
        else:
            # S = blk(U^dag/|u|, 0, 0, I_2) fixes lower chirality (G01 eta) identically.
            for a in range(4):
                lhs_ur = (u_su2 * q_basis[a]).applyfunc(sp.expand)
                rhs_ur = sum((n_mat[a, b] * q_basis[b] for b in range(4)), z2).applyfunc(sp.expand)
                require_mat_zero(lhs_ur - rhs_ur, f"Spin(4) lift hi=-1 a={a}")
                lhs_ll = (q_basis[a].H * u_su2_dag).applyfunc(sp.expand)
                rhs_ll = sum((n_mat[a, b] * q_basis[b].H for b in range(4)), z2).applyfunc(sp.expand)
                require_mat_zero(lhs_ll - rhs_ll, f"Spin(4) lift LL hi=-1 a={a}")
        # Verify (i*sig2) q_a^* (i*sig2)^{-1} = q_a, so S_u commutes with symplectic-Majorana conjugation.
        for a in range(4):
            require_mat_zero((im * sig2) * q_basis[a].conjugate() * (-im * sig2) - q_basis[a], f"SU2 B_cc a={a}")
        # Also verify (1/(1 + hi*r*H0)^2 - 1)/r = -hi*H0*(2 + hi*r*H0)/(1 + hi*r*H0)^2.
        h0s = sp.Symbol("h0s")
        require_zero(
            sp.cancel((1 / (1 + hi_val * ri * h0s)**2 - 1) / ri + hi_val * h0s * (2 + hi_val * ri * h0s) / (1 + hi_val * ri * h0s)**2),
            f"Hopf metric analyticity hi={hi_val}",
        )

    # 1f. Horizon chart (KL eqs. (93)-(98)) and equivalence A1 = -d1.
    r, a0, a1, b0, b1, g0, g1, hm1, h0, sb0 = sp.symbols("r a0 a1 b0 b1 g0 g1 hm1 h0 sb0")
    for sgn in (-1, 1):
        a0_c = sgn * a0 * sb0
        b0_c = -a0_c * g0 / b0
        a1_kl = (a0 * b0 / (2 * a0_c)) * (
            b0_c**2 * b1 + 2 * b0_c * a0_c * g1 + a1 - 2 * hm1 * (h0 * a0 - hm1 * a1) / a0**3 * a0_c**2
        )
        a1_simple = sgn * (a1 * sb0 + a0 * b1 / (2 * sb0))
        g1_sub = (-a1 / a0**2 - 2 * hm1 * (h0 * a0 - hm1 * a1) * b0 / a0**3 - hm1**2 * b1 / a0**2) / (2 * g0)
        diff_a1 = sp.cancel(
            (a1_kl - a1_simple).subs({g1: g1_sub}, simultaneous=True)
            .subs({hm1**2: a0 * (1 - a0 * g0**2) / b0}, simultaneous=True)
            .subs({b0: sb0**2}, simultaneous=True)
        )
        require_zero(diff_a1, f"A1_KL == A1_simple sgn={sgn}")
        # Check g_vr, g_psi'r, g_rr in completed-square form directly (covers g0 = 0 and h_i = 0).
        qt, dt_s, pt_s, d1s, dv, dr, bp, whs = sp.symbols("qt dt_s pt_s d1s dv dr bp whs")
        sd = sp.Symbol("sd")  # sqrt(r^4 D) = sd0 + d1s*r + r^2*sd2
        sd0, sd2, p0, p1 = sp.symbols("sd0 sd2 p0 p1")
        sd_e = sd0 + d1s * r + sd2 * r**2
        pt_e = p0 + p1 * r
        a0_h = sgn * sd0
        a1_h = sgn * d1s
        b0_h = a0_h * p0 / sd0**2
        # th0 = dv + whs + (a0_h/r^2 + a1_h/r) dr, th1 = bp + (b0_h/r) dr
        th0_h = dv + whs + (a0_h / r**2 + a1_h / r) * dr
        th1_h = bp + (b0_h / r) * dr
        # Check -(Q/D) th0^2 + Q dr^2 and (sqrt(D)/Q)(th1 - (P/D) th0) have no poles at r = 0.
        # Q = qt/r^2, D = sd_e^2/r^4, P = pt_e/r^3.
        if sgn == -1:
            ep_h = (dv + whs + sd2 * dr) / sd_e  # times sqrt(qt)
            em_h = (r**2 * (dv + whs) + (a0_h + a1_h * r - sd_e) * dr) / sd_e  # times sqrt(qt)
            require_zero(
                sp.cancel(-qt * ep_h * em_h - (-(qt * r**2 / sd_e**2) * th0_h**2 + (qt / r**2) * dr**2)),
                "ingoing horizon null frame",
            )
        else:
            ep_h = (r**2 * (dv + whs) + (a0_h + a1_h * r + sd_e) * dr) / sd_e
            em_h = (dv + whs - sd2 * dr) / sd_e
            require_zero(
                sp.cancel(-qt * ep_h * em_h - (-(qt * r**2 / sd_e**2) * th0_h**2 + (qt / r**2) * dr**2)),
                "outgoing horizon null frame",
            )
        e1_dr_num = sp.expand(b0_h * sd_e**2 - pt_e * (a0_h + a1_h * r))
        require_zero(e1_dr_num.subs({r: 0}, simultaneous=True), f"horizon e1 dr O(1) sgn={sgn}")

    # 1g. Null frames U_+, U_-, boost transition, symbolic 5D KSE (all 960 comps), and L_W eps = 0.
    qr = sp.Symbol("qr")
    q_r = qr**2
    l_r = (q_r - k**2) / h
    p_r = p_poly(h, k, l_r, m, r32)
    d_r = (q_r**3 - p_r**2) / h**2
    sp_s = p_r + qr**3
    sm_s = qr**3 - p_r
    ep_p = (h**2 / q_r, sp_s / q_r)
    em_p = (1 / q_r, -d_r / (q_r * sp_s))
    ep_m = (1 / q_r, d_r / (q_r * sm_s))
    em_m = (h**2 / q_r, -sm_s / q_r)
    for idx in range(2):
        require_zero(sp.cancel(ep_p[idx] - h**2 * ep_m[idx]), f"U+/U- E+ {idx}")
        require_zero(sp.cancel(em_p[idx] - em_m[idx] / h**2), f"U+/U- E- {idx}")
    # Also check -E^+ E^- = g_{01} on both charts.
    for lbl, ep_, em_ in (("+", ep_p, em_p), ("-", ep_m, em_m)):
        g_diff = -(ep_[0] * th0 + ep_[1] * th1) * (em_[0] * th0 + em_[1] * th1) - (
            -h**2 / q_r**2 * th0**2 - 2 * p_r / q_r**2 * th0 * th1 + d_r / q_r**2 * th1**2
        )
        require_zero(sp.cancel(g_diff), f"-E+ E- = g01 on U_{lbl}")
    # Spin boost S(t) = t P_+ + t^{-1} P_- for e^{phi/2} = t (e^phi = t^2).
    tb = sp.Symbol("tb")
    s_boost = tb * pp + (1 / tb) * pm
    s_boost_inv = (1 / tb) * pp + tb * pm
    ch_b = (tb**2 + 1 / tb**2) * r12
    sh_b = (tb**2 - 1 / tb**2) * r12
    require_mat_zero((s_boost * s_boost_inv - sp.eye(4)).applyfunc(sp.cancel), "S S^-1 = I")
    require_mat_zero(
        (s_boost_inv * gam_u[0] * s_boost - (ch_b * gam_u[0] + sh_b * gam_u[1])).applyfunc(sp.cancel),
        "boost GAM^0",
    )
    require_mat_zero(
        (s_boost_inv * gam_u[1] * s_boost - (sh_b * gam_u[0] + ch_b * gam_u[1])).applyfunc(sp.cancel),
        "boost GAM^1",
    )
    # Check sgn(H) S(|H|) = H P_+ + H^{-1} P_- maps eps_- to eps_+.
    s_h = h * pp + (1 / h) * pm
    require_mat_zero((s_h * (h * pm + pp) - (pm + h * pp)).applyfunc(sp.cancel), "U+/U- spinor glue")
    # Check horizon boost from (e^0_+, e^1_+) to (bar e^0, bar e^1): ratio = sqrt(D)/(P + q^3).
    sd_sym = sp.Symbol("sd_sym")
    bar_ep0 = (qr**3 - p_r) / (q_r * sd_sym)
    bar_ep1 = sd_sym / q_r
    bar_em0 = (qr**3 + p_r) / (q_r * sd_sym)
    bar_em1 = -sd_sym / q_r
    rat_p = sd_sym / sp_s
    require_zero(
        sp.cancel(sp.cancel((bar_ep0 - rat_p * ep_p[0]) * sd_sym).subs({sd_sym**2: d_r}, simultaneous=True)),
        "hor boost E+ 0",
    )
    require_zero(sp.cancel(bar_ep1 - rat_p * ep_p[1]), "hor boost E+ 1")
    require_zero(sp.cancel(bar_em0 - em_p[0] / rat_p), "hor boost E- 0")
    require_zero(
        sp.cancel(sp.cancel((bar_em1 - em_p[1] / rat_p) * sd_sym).subs({sd_sym**2: d_r}, simultaneous=True)),
        "hor boost E- 1",
    )
    # Also check horizon boost from U_- (covers h_i = 0, k_i < 0): ratio = (q^3 - P)/sqrt(D).
    rat_m = sm_s / sd_sym
    require_zero(sp.cancel(bar_ep0 - rat_m * ep_m[0]), "hor boost U- E+ 0")
    require_zero(
        sp.cancel(sp.cancel((bar_ep1 - rat_m * ep_m[1]) * sd_sym).subs({sd_sym**2: d_r}, simultaneous=True)),
        "hor boost U- E+ 1",
    )
    require_zero(
        sp.cancel(sp.cancel((bar_em0 - em_m[0] / rat_m) * sd_sym).subs({sd_sym**2: d_r}, simultaneous=True)),
        "hor boost U- E- 0",
    )
    require_zero(sp.cancel(bar_em1 - em_m[1] / rat_m), "hor boost U- E- 1")
    # Also check fixed-point boost from U_+ to (tilde e^0, tilde e^1) for both signs of H (|H| = sgn*H).
    for sgn_h in (1, -1):
        ah = sgn_h * h
        te0 = (ah / q_r, ah * (p_r / (h**2 * q_r)))
        te1 = (sp.Integer(0), qr / ah)
        for idx in range(2):
            require_zero(sp.cancel((te0[idx] + te1[idx]) - ep_p[idx] / ah), f"fp boost E+ s={sgn_h} {idx}")
            require_zero(sp.cancel((te0[idx] - te1[idx]) - ah * em_p[idx]), f"fp boost E- s={sgn_h} {idx}")
    # Verify Kosmann sign convention: S_rot = exp((phi/2) GAM_1 GAM_2) gives [GAM^1, GAM_1 GAM_2]/2 = +GAM^2,
    # so L_W eps = nabla_W eps + (1/4)(nabla_a W_b) GAM^a GAM^b eps = nabla_W eps + (1/8)(d W_flat)_{ab} GAM^a GAM^b eps.
    require_mat_zero((gam_u[1] * gam[1] * gam[2] - gam[1] * gam[2] * gam_u[1]) * r12 - gam_u[2], "Kosmann rot sign")

    # Symbolic 5D KSE on U_+ and U_- (12 basis 1-jets x 2 spinors x 5 frame dirs x 4 comps = 480 each)
    # plus Kosmann Lie derivative identity W^c w_{c,ab} + (1/2)(d W_flat)_{ab} = 0 (so L_W eps = 0).
    vars4 = (h, k, qr, m)
    dl_r = [sp.cancel(sp.diff(l_r, v)) for v in vars4]
    jw = [
        sp.cancel(
            h * (1 if vi == 3 else 0)
            - m * (1 if vi == 0 else 0)
            + r32 * (k * dl_r[vi] - l_r * (1 if vi == 1 else 0))
        )
        for vi in range(4)
    ]
    at_s = h / (2 * q_r)
    ap_s = sp.cancel((k * l_r * r12 + h * m) / (2 * q_r))
    dat_s = [sp.cancel(sp.diff(at_s, v)) for v in vars4]
    dap_s = [sp.cancel(sp.diff(ap_s, v)) for v in vars4]
    # Precompute gamma products for speed.
    gu_ab = [[gam_u[a] * gam_u[b] for b in range(5)] for a in range(5)]
    gc_ab = [[[gam[c_] * gu_ab[a][b] for b in range(5)] for a in range(5)] for c_ in range(5)]
    kse_count = 0
    for chart, ep_, em_ in (("+", ep_p, em_p), ("-", ep_m, em_m)):
        amat = [
            [sp.cancel((ep_[0] + em_[0]) * r12), sp.cancel((ep_[1] + em_[1]) * r12)],
            [sp.cancel((ep_[0] - em_[0]) * r12), sp.cancel((ep_[1] - em_[1]) * r12)],
        ]
        require_zero(sp.cancel(amat[0][0] * amat[1][1] - amat[0][1] * amat[1][0] - 1 / qr), f"det A U_{chart}")
        ainv = [
            [sp.cancel(qr * amat[1][1]), sp.cancel(-qr * amat[0][1])],
            [sp.cancel(-qr * amat[1][0]), sp.cancel(qr * amat[0][0])],
        ]
        damat = [[[sp.cancel(sp.diff(amat[a][b], v)) for b in range(2)] for a in range(2)] for v in vars4]
        for vi in range(4):
            for di in range(3):
                cc = [[[sp.Integer(0)] * 5 for _ in range(5)] for _ in range(5)]
                for a in range(2):
                    for b in range(2):
                        val = sp.cancel(eta_m[a] * (damat[vi][a][0] * ainv[0][b] + damat[vi][a][1] * ainv[1][b]) / qr)
                        cc[a][2 + di][b] = val
                        cc[a][b][2 + di] = -val
                    curl_a = sp.cancel(eta_m[a] * (amat[a][0] * jw[vi] + amat[a][1] * (1 if vi == 0 else 0)) / q_r)
                    for j in range(3):
                        for k_ in range(3):
                            sv = eps3(di, j, k_)
                            if sv != 0:
                                cc[a][2 + j][2 + k_] = sv * curl_a
                if vi == 2:
                    for j in range(3):
                        if j != di:
                            cc[2 + j][2 + di][2 + j] = 1 / q_r
                            cc[2 + j][2 + j][2 + di] = -1 / q_r
                wc_m = [
                    [[sp.cancel((cc[a][b][c_] - cc[b][a][c_] - cc[c_][a][b]) * r12) for b in range(5)] for a in range(5)]
                    for c_ in range(5)
                ]
                # Check Kosmann identity for W = d_psi across all 12 basis 1-jets:
                # L_W eps = nabla_W eps + (1/4)(nabla_a W_b) GAM^a GAM^b eps, with nabla_a W_b = (1/2)(d W_flat)_{ab}.
                wu = (amat[0][1], amat[1][1], sp.Integer(0), sp.Integer(0), sp.Integer(0))
                dwu = (damat[vi][0][1], damat[vi][1][1], sp.Integer(0), sp.Integer(0), sp.Integer(0))
                for a in range(5):
                    for b in range(a + 1, 5):
                        ea_wb = eta_m[b] * dwu[b] / qr if a == 2 + di else sp.Integer(0)
                        eb_wa = eta_m[a] * dwu[a] / qr if b == 2 + di else sp.Integer(0)
                        dwf_ab = ea_wb - eb_wa + wu[0] * cc[0][a][b] + wu[1] * cc[1][a][b]
                        iw_w = wu[0] * wc_m[0][a][b] + wu[1] * wc_m[1][a][b]
                        require_zero(sp.cancel(iw_w + r12 * dwf_ab), f"Kosmann U_{chart} vi={vi} di={di} ({a},{b})")
                ftf = [[sp.Integer(0)] * 5 for _ in range(5)]
                for b in range(2):
                    val = sp.cancel((dat_s[vi] * ainv[0][b] + dap_s[vi] * ainv[1][b]) / qr)
                    ftf[2 + di][b] = val
                    ftf[b][2 + di] = -val
                curl_f = sp.cancel((at_s * jw[vi] + ap_s * (1 if vi == 0 else 0) + r12 * (1 if vi == 1 else 0)) / q_r)
                for j in range(3):
                    for k_ in range(3):
                        sv = eps3(di, j, k_)
                        if sv != 0:
                            ftf[2 + j][2 + k_] = sv * curl_f
                for s_idx in (0, 1):
                    eta_v = sp.Matrix([1 if j == s_idx else 0 for j in range(4)])
                    if chart == "+":
                        v0 = pm * eta_v + h * pp * eta_v
                        dv0 = pp * eta_v if vi == 0 else sp.zeros(4, 1)
                    else:
                        v0 = h * pm * eta_v + pp * eta_v
                        dv0 = pm * eta_v if vi == 0 else sp.zeros(4, 1)
                    for c_ in range(5):
                        res = sp.zeros(4, 1)
                        if c_ == 2 + di:
                            res += dv0 / qr
                            if vi == 2:
                                res -= v0 / q_r
                        for a in range(5):
                            for b in range(5):
                                if a == b:
                                    continue
                                if wc_m[c_][a][b] != 0:
                                    res += sp.Rational(1, 4) * wc_m[c_][a][b] * (gu_ab[a][b] * v0)
                                if ftf[a][b] != 0:
                                    if c_ != a and c_ != b:
                                        res += im * sp.Rational(1, 4) * ftf[a][b] * (gc_ab[c_][a][b] * v0)
                                    if c_ == a:
                                        res -= im * ftf[a][b] * (gam_u[b] * v0)
                        for row in range(4):
                            require_zero(sp.cancel(res[row, 0]), f"KSE U_{chart} vi={vi} di={di} s={s_idx} c={c_} r={row}")
                            kse_count += 1
    require(kse_count == 960, "KSE total count")
    # Also check differential-form sign of d(*_5 F) + (2/sqrt(3)) F ^ F = 0
    # with vol_5 = sqrt(-g) dt ^ dpsi ^ dx1 ^ dx2 ^ dx3 (eps_{01234} = +sqrt(-g), eps^{01234} = -1/sqrt(-g)):
    # (*F)_{bcd} = (1/2) eps_{mn bcd} F^{mn}, so for F = F_{01} dx^0^dx^1: (*F) = sqrt(-g) F^{01} dx^2^dx^3^dx^4,
    # d(*F) = d_0(sqrt(-g) F^{01}) dx^0^dx^2^dx^3^dx^4 = -d_0(sqrt(-g) F^{01}) * (-dx^0^dx^2^dx^3^dx^4).
    # For (F^F)_{0234}: F = (1/2) F_{ab} dx^a^dx^b, (F^F) = (1/4) F_{ab} F_{cd} dx^a^dx^b^dx^c^dx^d,
    # coeff of dx^0^dx^2^dx^3^dx^4 is (1/4) sum sgn(0,2,3,4) F_{ab} F_{cd} = -(1/4) eps^{1 abcd} F_{ab} F_{cd}
    # (since sgn(1,0,2,3,4) = -1). So d_0(sqrt(-g) F^{01}) - (1/(2 sqrt(3))) eps^{1 abcd} F_{ab} F_{cd} = 0
    # corresponds to d(*_5 F) + (2/sqrt(3)) F ^ F = 0. Verify algebraically on all 5 components n=0..4:
    for n in range(5):
        rest = [i for i in range(5) if i != n]
        # sgn(n, *rest) = (-1)^n; for each m in rest at position pos, d_m (*F)_{rest \ {m}} has
        # (*F)_{rest \ {m}} = sgn(m, n, *(rest\{m})) * sqrt(-g) F^{mn}, and dx^m ^ dx^{rest\{m}} = (-1)^pos dx^{rest}.
        for pos, m_i in enumerate(rest):
            rem3 = [i for i in rest if i != m_i]
            perm_mn = [m_i, n] + rem3
            inv_mn = sum(1 for i in range(5) for j in range(i + 1, 5) if perm_mn[i] > perm_mn[j])
            sgn_dstar = (-1 if inv_mn % 2 == 1 else 1) * (-1 if pos % 2 == 1 else 1)
            sgn_n = -1 if n % 2 == 1 else 1
            # Expect sgn_dstar == -sgn_n, so d(*F)_{rest} + (2/sqrt(3)) (F^F)_{rest}
            # = -sgn_n * [ d_m(sqrt(-g) F^{mn}) - (1/(2 sqrt(3))) eps^{n abcd} F_{ab} F_{cd} ].
            require(sgn_dstar == -sgn_n, f"Hodge-CS sign n={n} m={m_i}")
    print(f"  OK: core identities, Hopf (h_i=+-1), Spin(4) lifts, horizon charts, KSE ({kse_count} symbolic comps), Kosmann L_W=0")


class Jet2:
    """Exact 2-jet f(x+dx) = v + g_a dx_a + (1/2) h_{ab} dx_a dx_b over fmpq."""

    __slots__ = ("v", "g", "h")
    _Z = fmpq(0)
    _ZG = (fmpq(0), fmpq(0), fmpq(0))
    _ZH = ((fmpq(0), fmpq(0), fmpq(0)), (fmpq(0), fmpq(0), fmpq(0)), (fmpq(0), fmpq(0), fmpq(0)))

    def __init__(self, v, g=None, h=None):
        self.v = v if isinstance(v, fmpq) else fmpq(v)
        self.g = self._ZG if g is None else g
        self.h = self._ZH if h is None else h

    def __add__(self, o):
        if not isinstance(o, Jet2):
            return Jet2(self.v + o, self.g, self.h)
        return Jet2(
            self.v + o.v,
            (self.g[0] + o.g[0], self.g[1] + o.g[1], self.g[2] + o.g[2]),
            tuple(tuple(self.h[a][b] + o.h[a][b] for b in range(3)) for a in range(3)),
        )

    def __radd__(self, o):
        return self + o

    def __neg__(self):
        return Jet2(-self.v, (-self.g[0], -self.g[1], -self.g[2]), tuple(tuple(-x for x in row) for row in self.h))

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, Jet2):
            c = o if isinstance(o, fmpq) else fmpq(o)
            return Jet2(self.v * c, (self.g[0] * c, self.g[1] * c, self.g[2] * c),
                        tuple(tuple(x * c for x in row) for row in self.h))
        return Jet2(
            self.v * o.v,
            tuple(self.g[a] * o.v + self.v * o.g[a] for a in range(3)),
            tuple(
                tuple(self.h[a][b] * o.v + self.g[a] * o.g[b] + self.g[b] * o.g[a] + self.v * o.h[a][b]
                      for b in range(3))
                for a in range(3)
            ),
        )

    def __rmul__(self, o):
        return self * o

    def inv(self):
        require(self.v != 0, "Jet2.inv nonzero")
        iv = fmpq(1) / self.v
        iv2 = iv * iv
        iv3 = iv2 * iv
        g = tuple(-iv2 * self.g[a] for a in range(3))
        h = tuple(tuple(-iv2 * self.h[a][b] + 2 * iv3 * self.g[a] * self.g[b] for b in range(3)) for a in range(3))
        return Jet2(iv, g, h)


def jet2_sqrt(s, r0):
    """Exact 2-jet square root given verified exact rational root r0 > 0."""
    require(r0 > 0 and r0 * r0 == s.v, "jet2_sqrt exact root")
    inv2r = fmpq(1) / (2 * r0)
    g = tuple(s.g[a] * inv2r for a in range(3))
    h = tuple(tuple((s.h[a][b] - 2 * g[a] * g[b]) * inv2r for b in range(3)) for a in range(3))
    return Jet2(r0, g, h)


def mat_inv_5_fmpq(mat):
    """Exact 5x5 Gauss-Jordan inverse over fmpq, also returning determinant."""
    aug = [[mat[i][j] for j in range(5)] + [fmpq(1 if i == j else 0) for j in range(5)] for i in range(5)]
    det = fmpq(1)
    for col in range(5):
        piv = -1
        for row in range(col, 5):
            if aug[row][col] != 0:
                piv = row
                break
        require(piv >= 0, "mat_inv_5 invertible")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
            det = -det
        pv = aug[col][col]
        det = det * pv
        ipv = fmpq(1) / pv
        aug[col] = [x * ipv for x in aug[col]]
        for row in range(5):
            if row != col and aug[row][col] != 0:
                fac = aug[row][col]
                aug[row] = [aug[row][c] - fac * aug[col][c] for c in range(10)]
    return [row[5:] for row in aug], det


def to_fmpq(fr):
    """Convert Fraction or int to fmpq."""
    if isinstance(fr, fmpq):
        return fr
    if isinstance(fr, Fraction):
        return fmpq(fr.numerator, fr.denominator)
    return fmpq(fr)


def check_eom_2jet(label, centres_in, pt_in, r0s_in, dmap_in):
    """Verify exact 5D Einstein-Maxwell-CS and GH 1-form equations at pt in south-string chart."""
    z0 = fmpq(0)
    o1 = fmpq(1)
    c12 = fmpq(1, 2)
    c32 = fmpq(3, 2)
    c34 = fmpq(3, 4)
    centres = [tuple(to_fmpq(v) for v in c) for c in centres_in]
    px, py, pz = (to_fmpq(v) for v in pt_in)
    r0s = [to_fmpq(v) for v in r0s_in]
    dmap = {k: to_fmpq(v) for k, v in dmap_in.items()}
    xj = [
        Jet2(px, (o1, z0, z0)),
        Jet2(py, (z0, o1, z0)),
        Jet2(pz, (z0, z0, o1)),
    ]
    nc = len(centres)
    rs = []
    for idx, (ax, ay, az, _hi, _ki, _li, _mi) in enumerate(centres):
        dx, dy, dz = xj[0] - ax, xj[1] - ay, xj[2] - az
        rs.append(jet2_sqrt(dx * dx + dy * dy + dz * dz, r0s[idx]))
        require(r0s[idx] + pz - az > 0, f"{label} off south string {idx}")
    m_inf = -c32 * sum((c[4] for c in centres), z0)
    hj, kj, lj, mj = Jet2(z0), Jet2(z0), Jet2(o1), Jet2(m_inf)
    chi = [Jet2(z0), Jet2(z0), Jet2(z0)]
    xi = [Jet2(z0), Jet2(z0), Jet2(z0)]
    for idx, (ax, ay, az, hi, ki, li, mi) in enumerate(centres):
        ri = rs[idx]
        ir = ri.inv()
        hj = hj + hi * ir
        kj = kj + ki * ir
        lj = lj + li * ir
        mj = mj + mi * ir
        dx, dy, dz = xj[0] - ax, xj[1] - ay, xj[2] - az
        fac = (ri * (ri + dz)).inv()
        chi[0] = chi[0] + hi * dy * fac
        chi[1] = chi[1] - hi * dx * fac
        xi[0] = xi[0] - ki * dy * fac
        xi[1] = xi[1] + ki * dx * fac
    wh = [Jet2(z0), Jet2(z0), Jet2(z0)]
    for i in range(nc):
        for j in range(i + 1, nc):
            ai, aj = centres[i], centres[j]
            cij = c_pair(ai[3], ai[4], ai[5], ai[6], aj[3], aj[4], aj[5], aj[6], c32)
            if cij == 0:
                continue
            aij = dmap[(i, j)]
            dv = (ai[0] - aj[0], ai[1] - aj[1], ai[2] - aj[2])
            require(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2] == aij * aij and aij > 0, f"{label} d_{i}{j}")
            vv = (xj[0] - aj[0], xj[1] - aj[1], xj[2] - aj[2])
            cr = (dv[1] * vv[2] - dv[2] * vv[1], dv[2] * vv[0] - dv[0] * vv[2], dv[0] * vv[1] - dv[1] * vv[0])
            bf = (-2 * cij / aij) * (rs[i] * rs[j] * (rs[i] + rs[j] + aij)).inv()
            for a in range(3):
                wh[a] = wh[a] + bf * cr[a]

    # Check harmonicity and GH 1-form equations at pt.
    for nm, fn in (("H", hj), ("K", kj), ("L", lj), ("M", mj)):
        require(fn.h[0][0] + fn.h[1][1] + fn.h[2][2] == 0, f"{label} lap {nm}")
    for (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        require(chi[c].g[b] - chi[b].g[c] == hj.g[a], f"{label} dchi {a}")
        require(xi[c].g[b] - xi[b].g[c] == -kj.g[a], f"{label} dxi {a}")
        jw_a = hj.v * mj.g[a] - mj.v * hj.g[a] + c32 * (kj.v * lj.g[a] - lj.v * kj.g[a])
        require(wh[c].g[b] - wh[b].g[c] == jw_a, f"{label} dwh {a}")

    qj = kj * kj + hj * lj
    pj = p_poly(hj, kj, lj, mj, c32)
    dj = d_poly(hj, kj, lj, mj, c34)
    require(qj.v > 0, f"{label} Q > 0")
    iq = qj.inv()
    iq2 = iq * iq
    gtt = -hj * hj * iq2
    gtp = -pj * iq2
    gpp = dj * iq2
    g = [[Jet2(z0) for _ in range(5)] for _ in range(5)]
    g[0][0] = gtt
    g[0][1] = gtp
    g[1][0] = gtp
    g[1][1] = gpp
    for a in range(3):
        g[0][2 + a] = gtt * wh[a] + gtp * chi[a]
        g[2 + a][0] = g[0][2 + a]
        g[1][2 + a] = gtp * wh[a] + gpp * chi[a]
        g[2 + a][1] = g[1][2 + a]
        for b in range(3):
            g[2 + a][2 + b] = (
                (qj if a == b else Jet2(z0))
                + gtt * wh[a] * wh[b]
                + gtp * (wh[a] * chi[b] + wh[b] * chi[a])
                + gpp * chi[a] * chi[b]
            )
    at = c12 * hj * iq
    ap = c12 * (c12 * kj * lj + hj * mj) * iq
    atil = [at, ap] + [at * wh[a] + ap * chi[a] - c12 * xi[a] for a in range(3)]
    g0 = [[g[m][n].v for n in range(5)] for m in range(5)]
    gi, det_g = mat_inv_5_fmpq(g0)
    require(det_g == -qj.v * qj.v, f"{label} det g = -Q^2")
    w2 = wh[0].v * wh[0].v + wh[1].v * wh[1].v + wh[2].v * wh[2].v
    require(gi[0][0] == (w2 - dj.v) / qj.v, f"{label} g^tt")
    require(g0[1][1] == dj.v / (qj.v * qj.v), f"{label} g_psipsi")

    # Pre-tabulate 5-indexed derivatives (no subtraction subscripts).
    dg = [[[z0] * 5 for _ in range(5)] for _ in range(5)]
    ddg = [[[[z0] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
    da = [[z0] * 5 for _ in range(5)]
    dda = [[[z0] * 5 for _ in range(5)] for _ in range(5)]
    for ka in range(3):
        for m in range(5):
            da[2 + ka][m] = atil[m].g[ka]
            for n in range(5):
                dg[2 + ka][m][n] = g[m][n].g[ka]
        for kb in range(3):
            for m in range(5):
                dda[2 + ka][2 + kb][m] = atil[m].h[ka][kb]
                for n in range(5):
                    ddg[2 + ka][2 + kb][m][n] = g[m][n].h[ka][kb]
    dgi = [[[z0] * 5 for _ in range(5)] for _ in range(5)]
    for ka in range(3):
        a = 2 + ka
        tmp = [[sum((gi[m][p] * dg[a][p][q] for p in range(5)), z0) for q in range(5)] for m in range(5)]
        for m in range(5):
            for n in range(5):
                dgi[a][m][n] = -sum((tmp[m][q] * gi[q][n] for q in range(5)), z0)
    gam_c = [
        [
            [c12 * sum((gi[l][s] * (dg[m][n][s] + dg[n][m][s] - dg[s][m][n]) for s in range(5)), z0)
             for n in range(5)]
            for m in range(5)
        ]
        for l in range(5)
    ]

    def dgam(a, l, m, n):
        if a < 2:
            return z0
        return c12 * sum(
            (
                dgi[a][l][s] * (dg[m][n][s] + dg[n][m][s] - dg[s][m][n])
                + gi[l][s] * (ddg[a][m][n][s] + ddg[a][n][m][s] - ddg[a][s][m][n])
                for s in range(5)
            ),
            z0,
        )

    ft = [[da[m][n] - da[n][m] for n in range(5)] for m in range(5)]
    # Check iota_V F = -(sqrt(3)/2) df, i.e. Ftilde_{0, 2+ka} = -(1/2) d_{ka}(H/Q).
    for ka in range(3):
        require(ft[0][2 + ka] == -at.g[ka], f"{label} iota_V F {ka}")
    require(ft[0][1] == 0, f"{label} iota_V F psi")
    ft_gi = [[sum((ft[m][r] * gi[r][s] for r in range(5)), z0) for s in range(5)] for m in range(5)]
    ftu = [[sum((gi[m][p] * ft_gi[p][n] for p in range(5)), z0) for n in range(5)] for m in range(5)]
    ft2 = sum((ft[m][n] * ftu[m][n] for m in range(5) for n in range(5)), z0)
    for m in range(5):
        for n in range(m, 5):
            ric = sum(
                (
                    dgam(l, l, m, n)
                    - dgam(n, l, m, l)
                    + sum((gam_c[l][l][s] * gam_c[s][m][n] - gam_c[l][n][s] * gam_c[s][m][l] for s in range(5)), z0)
                    for l in range(5)
                ),
                z0,
            )
            tmn = 6 * sum((ft_gi[m][s] * ft[n][s] for s in range(5)), z0) - g0[m][n] * ft2
            require(ric == tmn, f"{label} Einstein ({m},{n})")
    cs = [z0] * 5
    for perm in permutations(range(5)):
        inv = sum(1 for i in range(5) for j in range(i + 1, 5) if perm[i] > perm[j])
        sgn = -1 if inv % 2 == 1 else 1
        n, a, b, c, d_ = perm
        cs[n] = cs[n] + sgn * ft[a][b] * ft[c][d_]
    for n in range(5):
        divn = z0
        for km in range(3):
            m = 2 + km
            dftu = sum(
                (
                    dgi[m][m][p] * ft[p][q] * gi[q][n]
                    + gi[m][p] * (dda[m][p][q] - dda[m][q][p]) * gi[q][n]
                    + gi[m][p] * ft[p][q] * dgi[m][q][n]
                    for p in range(5)
                    for q in range(5)
                ),
                z0,
            )
            divn = divn + qj.g[km] * ftu[m][n] + qj.v * dftu
        require(divn == c12 * cs[n], f"{label} Maxwell-CS ({n})")
    return hj.v, kj.v, lj.v, mj.v, qj.v, dj.v, w2, gi[0][0]


def verify_section2_thm1():
    """Verify Theorem 1: 2-centre (p >= 2) family and 3-centre all-S^3 counterexamples."""
    print("[Section 2] Theorem 1: 2-centre (p >= 2) and 3-centre all-S^3 counterexamples")
    r32 = sp.Rational(3, 2)
    r34 = sp.Rational(3, 4)
    q, s, t, h = sp.symbols("q s t H")
    p = q + 1
    # General s family: (p, 0, s*p, 0) at (0,0,0), (-q, q, -s*q, (3/2)(s+1)q) at (0,0,1).
    m2_s = r32 * (s + 1) * q
    m_inf = -r32 * q
    c12 = c_pair(p, 0, s * p, 0, -q, q, -s * q, m2_s, r32)
    require_zero(sp.expand(c12 - r32 * p * q), "Thm1 c12")
    require_zero(sp.expand(p * m_inf + c12), "Thm1 bubble 1")
    require_zero(sp.expand(-q * m_inf + r32 * q - c12), "Thm1 bubble 2")
    d1_s = d_poly(p, 0, s * p, 0, r34)
    d2_s = d_poly(-q, q, -s * q, m2_s, r34)
    require_zero(sp.expand(d1_s - s**3 * p**4), "Thm1 D1")
    require_zero(sp.expand(d2_s - q**4 * (s**3 - 6 * s**2 - 12 * s - sp.Rational(21, 4))), "Thm1 D2")
    require_zero(
        sp.expand((s**3 - 6 * s**2 - 12 * s - sp.Rational(21, 4)).subs({s: 8 + t}, simultaneous=True)
                  - (t**3 + 18 * t**2 + 84 * t + sp.Rational(107, 4))),
        "Thm1 D2 for s >= 8",
    )
    require(d_poly(-1, 1, -7, Fraction(12), Fraction(3, 4)) == Fraction(-161, 4), "Thm1 s=7 neg")
    require(d_poly(-1, 1, -8, Fraction(27, 2), Fraction(3, 4)) == Fraction(107, 4), "Thm1 s=8 pos")
    # Specialize to s = 11.
    require_zero(sp.expand(d1_s.subs({s: 11}, simultaneous=True) - 1331 * p**4), "Thm1 s=11 D1")
    require_zero(sp.expand(d2_s.subs({s: 11}, simultaneous=True) - sp.Rational(1871, 4) * q**4), "Thm1 s=11 D2")
    d2_typo = -q**2 * (18 * q)**2 - 3 * (-q) * q * (-11 * q) * (18 * q) + (-q) * (-11 * q)**3 - 2 * q**2 * (18 * q) + r34 * q**2 * (-11 * q)**2
    require_zero(sp.expand(d2_typo - (sp.Rational(1871, 4) * q**4 + 36 * q**3 * (q - 1))), "Thm1 D2 typo (145)")
    require_zero(sp.expand(h + 11 * h**2 - (11 * (h + sp.Rational(1, 22))**2 - sp.Rational(1, 44))), "Thm1 Q sq")
    # At (r1, r2) = (p/q, 1): H = 0, K = q, L = 1, M = (33/2) q.
    require_zero(
        sp.expand(d_poly(0, q, 1, sp.Rational(33, 2) * q, r34) - (-r34 * q**2 * (44 * q**2 - 1))),
        "Thm1 D at (p/q, 1)",
    )
    # Also for general s >= 8: at (r1, r2) = (p/q, 1), M = (3/2) s q, D = -(3/4) q^2 (4 s q^2 - 1).
    require_zero(
        sp.expand(d_poly(0, q, 1, r32 * s * q, r34) - (-r34 * q**2 * (4 * s * q**2 - 1))),
        "Thm1 D(s) at (p/q, 1)",
    )
    # On-axis point x = (0, 0, p) has r1 = p, r2 = q, H = 0, K = 1, L = 1, M = 18 - (3/2) q.
    # For general p >= 2, (r1, r2) = (p/q, 1) satisfies triangle inequality: r1 + r2 = 2 + 1/q > 1, r1 - r2 = 1/q in (0, 1].
    # Explicit p = 2, s = 11 charges:
    require(1331 * 16 == 21296, "p=2 D1")
    require(2 * 22 == 44 and 1 + (-1) * (-11) == 12, "p=2 Q1, Q2")
    mass_p2 = 3 * (1**2 + 22 - 11)  # times pi
    jpsi_p2 = 2 * (1**3 + Fraction(3, 2) * 1 * 11 + 18)  # times pi
    # D_vec = (k1 - h1*1)*a1 + (k2 - h2*1)*a2 = (1 - (-1))*(0,0,1) = (0,0,2)
    jphi_p2 = 3 * 2  # times pi
    require(mass_p2 == 36 and jpsi_p2 == 71 and jphi_p2 == 6, "p=2 charges")
    # p = 2: P + Q^{3/2} > 0 global check (3 lines).
    r2s = sp.Symbol("r2s")
    p_p2 = p_poly(h, 1 / r2s, 1 + 11 * h, -r32 + 18 / r2s, r32)
    require_zero(sp.expand(p_p2 - (1 / r2s**3 + r32 * h / r2s + h**2 * (sp.Rational(69, 2) / r2s - r32))), "p=2 P")
    require_zero(
        sp.expand(33 * h**2 + r32 * h + 1 - (33 * (h + sp.Rational(1, 44))**2 + sp.Rational(173, 176))),
        "p=2 P r2<=1",
    )
    require(Fraction(2, 22) - Fraction(1, 23) < Fraction(1, 11) and Fraction(1) - Fraction(9, 44) > 0, "p=2 D r2>23")

    # Exact 2-jet 5D EOM for p = 2, s = 11 at H > 0, H = 0, and H < 0.
    f0, f1 = Fraction(0), Fraction(1)
    c2 = [
        (f0, f0, f0, Fraction(2), f0, Fraction(22), f0),
        (f0, f0, f1, Fraction(-1), f1, Fraction(-11), Fraction(18)),
    ]
    res_x0 = check_eom_2jet("2c_x0", c2, (Fraction(3, 4), f0, f1), [Fraction(5, 4), Fraction(3, 4)], {(0, 1): f1})
    require(res_x0 == (fmpq(4, 15), fmpq(4, 3), fmpq(59, 15), fmpq(45, 2),
                       fmpq(212, 75), fmpq(-10135684, 50625), fmpq(64, 25), fmpq(2566321, 35775)), "2c_x0 values")
    res_x1 = check_eom_2jet("2c_x1", c2, (f0, f0, Fraction(2)), [Fraction(2), f1], {(0, 1): f1})
    require(res_x1 == (fmpq(0), fmpq(1), fmpq(1), fmpq(33, 2),
                       fmpq(1), fmpq(-129, 4), fmpq(0), fmpq(129, 4)), "2c_x1 values")
    res_x2 = check_eom_2jet("2c_x2", c2, (f0, f0, Fraction(3, 2)), [Fraction(3, 2), Fraction(1, 2)], {(0, 1): f1})
    require(res_x2[0] == fmpq(-2, 3) and res_x2[4] == fmpq(74, 9) and res_x2[5] == fmpq(-134890, 81), "2c_x2 values")
    # Also verify raw problem-statement beta_12 formula at x0 = (3/4, 0, 1).
    u_x0 = (Fraction(3, 4), f0, f1)
    v_x0 = (Fraction(3, 4), f0, f0)
    d_x0 = (f0, f0, -f1)
    r1_x0, r2_x0 = Fraction(5, 4), Fraction(3, 4)
    ud_x0 = sum(u_x0[a] * d_x0[a] for a in range(3))
    vd_x0 = sum(v_x0[a] * d_x0[a] for a in range(3))
    uv_x0 = sum(u_x0[a] * v_x0[a] for a in range(3))
    cr_x0 = (
        d_x0[1] * v_x0[2] - d_x0[2] * v_x0[1],
        d_x0[2] * v_x0[0] - d_x0[0] * v_x0[2],
        d_x0[0] * v_x0[1] - d_x0[1] * v_x0[0],
    )
    cr2_x0 = sum(w * w for w in cr_x0)
    br_x0 = ud_x0 / r1_x0 - vd_x0 / r2_x0 - uv_x0 / (r1_x0 * r2_x0) + 1
    b12_raw = tuple(br_x0 * w / cr2_x0 for w in cr_x0)
    # omega_hat = (h1*m2 + 3/2 k1*l2) beta_12 + (h2*m1 + 3/2 k2*l1) beta_21 = (36 - 33) beta_12 = 3 beta_12.
    require(b12_raw == (f0, Fraction(8, 15), f0), "2c_x0 raw beta_12")
    require(sum((3 * w)**2 for w in b12_raw) == Fraction(64, 25), "2c_x0 raw |wh|^2")
    # General p >= 2 explicit coordinates of (r1, r2) = (p/q, 1): z = p^2/(2 q^2), rho^2 = p^2 (q-1)(3q+1)/(4 q^4).
    z_pq = p**2 / (2 * q**2)
    rho2_pq = p**2 * (q - 1) * (3 * q + 1) / (4 * q**4)
    require_zero(sp.cancel(rho2_pq + z_pq**2 - p**2 / q**2), "Thm1 (p/q,1) r1^2")
    require_zero(sp.cancel(rho2_pq + (z_pq - 1)**2 - 1), "Thm1 (p/q,1) r2^2")
    print(f"  2c p=2 s=11 x0=(3/4,0,1): H={res_x0[0]}, Q={res_x0[4]}, D={res_x0[5]}, |wh|^2={res_x0[6]}, g^tt={res_x0[7]}, g_psipsi={res_x0[5]/(res_x0[4]*res_x0[4])}")
    print(f"  2c p=2 s=11 x1=(0,0,2):   H={res_x1[0]}, Q={res_x1[4]}, D={res_x1[5]}, |wh|^2={res_x1[6]}, g^tt={res_x1[7]}")
    print(f"  2c p=2 s=11 x2=(0,0,3/2): H={res_x2[0]}, Q={res_x2[4]}, D={res_x2[5]}, |wh|^2={res_x2[6]}, g^tt={res_x2[7]}")

    # 3-centre all-S^3 (collinear and non-collinear).
    c3_coll = [
        (f1, f0, f0, f1, f0, Fraction(11), f0),
        (-f1, f0, f0, f1, f0, Fraction(11), f0),
        (f0, f0, f0, -f1, f1, Fraction(-11), Fraction(18)),
    ]
    c3_non = [
        (f1, f0, f0, f1, f0, Fraction(11), f0),
        (f0, f1, f0, f1, f0, Fraction(11), f0),
        (f0, f0, f0, -f1, f1, Fraction(-11), Fraction(18)),
    ]
    for lbl, cfg, exp_w2, exp_gtt in (
        ("3c_coll", c3_coll, fmpq(0), fmpq(2533921, 35775)),
        ("3c_noncoll", c3_non, fmpq(32, 25), fmpq(2550121, 35775)),
    ):
        require(sum(c[3] for c in cfg) == 1, f"{lbl} sum h")
        require(c_pair(1, 0, 11, 0, 1, 0, 11, 0, Fraction(3, 2)) == 0, f"{lbl} c12=0")
        c13 = c_pair(1, 0, 11, 0, -1, 1, -11, 18, Fraction(3, 2))
        require(c13 == Fraction(3, 2), f"{lbl} c13")
        mi3 = Fraction(-3, 2)
        require(1 * mi3 + c13 == 0 and (-1) * mi3 + Fraction(3, 2) - 2 * c13 == 0, f"{lbl} bubbles")
        require(d_poly(1, 0, 11, 0, Fraction(3, 4)) == 1331, f"{lbl} D1=D2")
        res3 = check_eom_2jet(
            lbl, cfg, (f0, f0, Fraction(3, 4)),
            [Fraction(5, 4), Fraction(5, 4), Fraction(3, 4)],
            {(0, 2): f1, (1, 2): f1},
        )
        require(res3[0] == fmpq(4, 15) and res3[4] == fmpq(212, 75) and res3[5] == fmpq(-10135684, 50625), f"{lbl} HQD")
        require(res3[6] == exp_w2 and res3[7] == exp_gtt, f"{lbl} w2 gtt")
        print(f"  {lbl} (0,0,3/4): H={res3[0]}, Q={res3[4]}, D={res3[5]}, |wh|^2={res3[6]}, g^tt={res3[7]}")
    # Ray bound: for tau >= 3/4, 4*tau^2 - (tau^2 + 1) = 3*tau^2 - 1 >= 11/16 > 0.
    require(3 * Fraction(3, 4)**2 - 1 == Fraction(11, 16), "ray H > 0")
    print("  OK: Theorem 1 verified (all 5 exact 2-jet 5D EOM checks exact over Q)")


def verify_section3_thm2():
    """Verify Theorem 2: exact rational 8-centre single connected L(4,1) black hole."""
    print("[Section 3] Theorem 2: 8-centre single connected L(4,1) black hole")
    # 3a. Symbolic Q expansion in gauge k0' = 0.
    ce, be, l0e = sp.symbols("ce be l0e")
    ir0, irp, irm = sp.symbols("ir0 irp irm")
    irj = sp.symbols("irj1 irj2 irj3 irj4 irj5")
    sj = sum(irj)
    h_s = 4 * ir0 - sj + irp + irm
    k_s = (-ce) * sj + (ce + be) * irp + (ce - be) * irm
    l_s = 1 + l0e * ir0 + ce**2 * sj - (ce + be)**2 * irp - (ce - be)**2 * irm
    q_exp = (
        4 * ir0 - sj + irp + irm
        + 4 * l0e * ir0**2
        + (4 * ce**2 - l0e) * ir0 * sj
        + (l0e - 4 * (ce + be)**2) * ir0 * irp
        + (l0e - 4 * (ce - be)**2) * ir0 * irm
        + be**2 * (sj * (irp + irm) - 4 * irp * irm)
    )
    require_zero(sp.expand(k_s**2 + h_s * l_s - q_exp), "8c symbolic Q expansion")
    # Also check completing the square Q = K^2 + s'(H + (L - s'H)/(2s'))^2 - (L - s'H)^2/(4s').
    se, hs, ks, ls = sp.symbols("se hs ks ls")
    require_zero(
        sp.expand(ks**2 + hs * ls - (ks**2 + se * (hs + (ls - se * hs) / (2 * se))**2 - (ls - se * hs)**2 / (4 * se))),
        "8c Q completing square",
    )

    # 3b. Exact rational geometry and 3x3 linear solve.
    u_int = 1000
    tp = Fraction(257, 86)
    tm = Fraction(277, 93)
    tz = 4001
    rc = Fraction(2, u_int)
    zc = Fraction(u_int * u_int - 1, u_int * u_int)
    d0j = Fraction(u_int * u_int + 1, u_int * u_int)
    require(rc * rc + zc * zc == d0j * d0j, "8c Pyth (rc, zc, d0j)")
    hp = rc * (tp * tp - 1) / (2 * tp)
    dp = rc * (tp * tp + 1) / (2 * tp)
    hm = rc * (tm * tm - 1) / (2 * tm)
    dm = rc * (tm * tm + 1) / (2 * tm)
    require(rc * rc + hp * hp == dp * dp and hp > 0, "8c Pyth +")
    require(rc * rc + hm * hm == dm * dm and hm > 0, "8c Pyth -")
    dpm = hp + hm
    d0p = zc + hp
    d0m = zc - hm
    require(d0m > 0, "8c d0m > 0")

    b_q = Fraction(10)
    c_q = Fraction(-1)
    h0 = Fraction(4)
    kj, lj, mj = -c_q, c_q * c_q, -c_q**3 / 2
    kp, lp, mp_ = c_q + b_q, -(c_q + b_q)**2, (c_q + b_q)**3 / 2
    km, lm, mm = c_q - b_q, -(c_q - b_q)**2, (c_q - b_q)**3 / 2
    kc = 5 * kj + kp + km
    require(kc == 3, "8c kc = 3")
    c32 = Fraction(3, 2)
    c34 = Fraction(3, 4)

    rows, rhs = [], []
    for hi, ki, li, mi, d0i, inti in (
        (Fraction(-1), kj, lj, mj, d0j, -b_q**3 / (2 * dp) + b_q**3 / (2 * dm)),
        (Fraction(1), kp, lp, mp_, d0p, 5 * b_q**3 / (2 * dp) - 4 * b_q**3 / dpm),
        (Fraction(1), km, lm, mm, d0m, -5 * b_q**3 / (2 * dm) + 4 * b_q**3 / dpm),
    ):
        ak = -c32 * hi - c32 * li / d0i
        al = c32 * ki / d0i
        am = hi / d0i
        const = -c32 * hi * kc + c32 * ki - mi * h0 / d0i + inti
        rows.append([sp.Rational(ak.numerator, ak.denominator),
                     sp.Rational(al.numerator, al.denominator),
                     sp.Rational(am.numerator, am.denominator)])
        rhs.append(sp.Rational(-const.numerator, const.denominator))
    mat3 = sp.Matrix(rows)
    det3 = mat3.det()
    require(det3 != 0, "8c 3x3 det != 0")
    sol = mat3.LUsolve(sp.Matrix(rhs))
    k0, l0, m0 = (Fraction(int(v.p), int(v.q)) for v in sol)
    require(k0 == Fraction(61049973152677588964163, 4462852180930651496497553), "8c k0 exact")
    require(l0 == Fraction(2649628449631513599476230643654689536066853, 10093847305799478780813289383348321750000), "8c l0 exact")
    require(m0 == Fraction(21420634778803125869072451514993547604638037, 26916926148798610082168771688928858000000), "8c m0 exact")

    # Simple rational brackets for hand-checkable bounds in proof.md.
    require(Fraction(136, 10000) < k0 < Fraction(137, 10000), "8c k0 bracket")
    require(Fraction(26249, 100) < l0 < Fraction(26251, 100), "8c l0 bracket")
    require(Fraction(79580, 100) < m0 < Fraction(79582, 100), "8c m0 bracket")

    # Assemble all 8 centres and check distinctness, non-collinearity, bubbles, fixed points.
    f0, f1 = Fraction(0), Fraction(1)
    pts_xy = ((f1, f0), (-f1, f0), (f0, f1), (f0, -f1), (Fraction(3, 5), Fraction(4, 5)))
    for cx, cy in pts_xy:
        require(cx * cx + cy * cy == 1, "8c circle unit")
    centres = [(f0, f0, f0, h0, k0, l0, m0)]
    for cx, cy in pts_xy:
        centres.append((rc * cx, rc * cy, zc, -f1, kj, lj, mj))
    centres.append((f0, f0, zc + hp, f1, kp, lp, mp_))
    centres.append((f0, f0, zc - hm, f1, km, lm, mm))
    for i in range(8):
        for j in range(i + 1, 8):
            d2_ij = sum((centres[i][a] - centres[j][a])**2 for a in range(3))
            require(d2_ij > 0, f"8c distinct ({i},{j})")
    require(sum(c[3] for c in centres) == 1, "8c sum h = 1")
    dmap = {}
    for j in range(1, 6):
        dmap[(0, j)] = d0j
        dmap[(j, 0)] = d0j
        dmap[(j, 6)] = dp
        dmap[(6, j)] = dp
        dmap[(j, 7)] = dm
        dmap[(7, j)] = dm
    dmap[(0, 6)] = d0p
    dmap[(6, 0)] = d0p
    dmap[(0, 7)] = d0m
    dmap[(7, 0)] = d0m
    dmap[(6, 7)] = dpm
    dmap[(7, 6)] = dpm
    for (i, j), dij in dmap.items():
        require(sum((centres[i][a] - centres[j][a])**2 for a in range(3)) == dij * dij, f"8c dist ({i},{j})")
    m_inf = -c32 * sum(c[4] for c in centres)
    for i in range(8):
        ai = centres[i]
        bub = ai[3] * m_inf + c32 * ai[4]
        for j in range(8):
            if i == j:
                continue
            aj = centres[j]
            cij = c_pair(ai[3], ai[4], ai[5], ai[6], aj[3], aj[4], aj[5], aj[6], c32)
            if 1 <= i <= 5 and 1 <= j <= 5:
                require(cij == 0, f"8c c_{i}{j}=0")
            else:
                bub += cij / dmap[(i, j)]
        require(bub == 0, f"8c bubble {i}")
    q_fps = []
    for i in range(1, 8):
        ai = centres[i]
        require(ai[3] in (f1, -f1), f"8c fp h_{i}")
        require(ai[5] == -ai[3] * ai[4]**2 and ai[6] == ai[4]**3 / 2, f"8c fp l,m {i}")
        qi = ai[3]
        for j in range(8):
            if i == j:
                continue
            aj = centres[j]
            qij = 2 * ai[4] * aj[4] - ai[3] * (aj[3] * ai[4]**2 - aj[5])
            if 1 <= i <= 5 and 1 <= j <= 5:
                require(qij == 0, f"8c q_{i}{j}=0")
            else:
                qi += qij / dmap[(i, j)]
        require(qi > 0, f"8c q_{i} > 0")
        q_fps.append(qi)
    require(all(q_fps[j] == q_fps[0] for j in range(5)), "8c q_1..q_5 equal")
    require(60006 < q_fps[0] < 60007 and 74884 < q_fps[5] < 74885 and 75121 < q_fps[6] < 75122, "8c q_i brackets")

    # Horizon centre a_0 and ADM mass.
    q0 = k0 * k0 + h0 * l0
    d0 = d_poly(h0, k0, l0, m0, c34)
    d0_typo = h0 * l0**3 + c34 * k0**2 * l0**2 - 2 * k0**2 * m0 - 3 * h0 * k0 * l0 * m0 - h0**2 * m0**2
    mass_over_3pi = (k0 + kc)**2 + l0 + 5 * lj + lp + lm
    require(q0 > 1049 and 62183800 < d0 < 62183900 and 62183800 < d0_typo < 62183900, "8c D0 brackets")
    require(Fraction(7458, 100) < mass_over_3pi < Fraction(7459, 100), "8c mass bracket")

    # 3c. Three-region global Q > 0 proof in gauge k0' = 0.
    g_sh = -k0 / h0
    c_eff = c_q + g_sh
    l0_eff = l0 - 2 * g_sh * k0 - g_sh * g_sh * h0
    require(l0_eff == l0 + k0 * k0 / 4, "8c l0_eff")
    lc_eff = 3 * c_eff**2 - 2 * b_q**2
    kc_eff = -3 * c_eff
    s_eff = l0_eff / 4
    alpha_eff = lc_eff + 3 * s_eff
    require(Fraction(6562, 100) < s_eff < Fraction(6563, 100), "8c s_eff bracket")
    require(Fraction(-11, 100) < alpha_eff < Fraction(-10, 100), "8c alpha_eff bracket")
    delta = max(rc, hp, hm)
    require(delta == hp and delta < Fraction(27, 10000), "8c delta")
    r1_q = Fraction(1, 10)
    r2_q = Fraction(4)
    # Region 1: |x - a_c| <= R1 = 1/10.
    lam_p = dpm / max(dp, dm)
    require(dp > dm and lam_p > Fraction(159, 100), "8c lambda")
    theta = Fraction(4, 5) / lam_p
    require(0 < theta < 1, "8c theta in (0,1)")
    wj = (1 - theta) * Fraction(2, 3)
    wpm = (1 - theta) * Fraction(1, 3)
    rmax = r1_q + delta
    r0_min = zc - r1_q
    q0j = 4 * c_eff**2 - l0_eff
    q0p = l0_eff - 4 * (c_eff + b_q)**2
    q0m = l0_eff - 4 * (c_eff - b_q)**2
    require(q0j < 0 and q0p < 0 and q0m < 0, "8c q0i signs")
    cj = 2 * wj * b_q**2 / rmax - 1 + q0j / r0_min
    cp = 5 * wpm * b_q**2 / rmax + 1 + q0p / r0_min
    cm = 5 * wpm * b_q**2 / rmax + 1 + q0m / r0_min
    require(cj > 358 and cp > 741 and cm > 563, "8c Reg1 coeffs")
    # Region 2a: R1 <= |x - a_c| <= R2 = 4.
    kj_e, lj_e = -c_eff, c_eff**2
    kp_e, lp_e = c_eff + b_q, -(c_eff + b_q)**2
    km_e, lm_e = c_eff - b_q, -(c_eff - b_q)**2
    require(5 * kj_e + kp_e + km_e == kc_eff, "8c kc_eff sum")
    require(5 * (lj_e + s_eff) + (lp_e - s_eff) + (lm_e - s_eff) == alpha_eff, "8c alpha_eff sum")
    ck = 5 * abs(kj_e) + abs(kp_e) + abs(km_e)
    cl = 5 * abs(lj_e + s_eff) + abs(lp_e - s_eff) + abs(lm_e - s_eff)
    k_lo = abs(kc_eff) - ck * delta / (r1_q - delta)
    l_hi = r2_q + abs(alpha_eff) + cl * delta / (r1_q - delta)
    margin_2a = k_lo * k_lo - l_hi * l_hi / (4 * s_eff)
    require(k_lo > Fraction(232, 100) and l_hi < Fraction(223, 10) and margin_2a > Fraction(352, 100), "8c Reg2a")
    # Region 2b: |x - a_c| >= R2 = 4.
    h_lo = 4 * r2_q / (r2_q + zc) - 3 - 7 * delta / (r2_q - delta)
    lsh_lo = 1 - abs(alpha_eff) / r2_q - cl * delta / (r2_q * (r2_q - delta))
    require(h_lo > Fraction(195, 1000) and lsh_lo > Fraction(862, 1000), "8c Reg2b")

    # Also verify conservative hand-checkable bounds from the simple rational brackets alone.
    require(Fraction(-1004, 1000) < c_eff < Fraction(-1), "8c c_eff bracket")
    require(q0j > -259 and q0p > -62 and q0m > -222, "8c q0i lower bounds")
    require(ck < 26 and cl < 668, "8c ck cl simple")
    th_h = Fraction(80, 159)
    require(th_h > theta, "8c th_h > theta")
    require(d0p == Fraction(11080315449, 11051000000) and d0m == Fraction(25692894239, 25761000000), "8c d0pm")
    # Hand-checkable Region 1, 2a, 2b, and D(x_*) bounds from simple brackets.
    wj_h = (1 - th_h) * Fraction(2, 3)
    wpm_h = (1 - th_h) * Fraction(1, 3)
    rmax_h = Fraction(1027, 10000)
    r0min_h = Fraction(899, 1000)
    require(rmax < rmax_h and r0_min > r0min_h, "8c rmax r0min simple")
    require(2 * wj_h * 100 / rmax_h - 1 - Fraction(259) / r0min_h > 355, "8c hand cj")
    require(5 * wpm_h * 100 / rmax_h + 1 - Fraction(62) / r0min_h > 738, "8c hand cp")
    require(5 * wpm_h * 100 / rmax_h + 1 - Fraction(222) / r0min_h > 560, "8c hand cm")
    k_lo_h = Fraction(3) - Fraction(26) * Fraction(27, 973)
    l_hi_h = Fraction(4) + Fraction(1, 5) + Fraction(668) * Fraction(27, 973)
    require(k_lo_h > Fraction(22, 10) and l_hi_h < Fraction(23) and k_lo_h**2 - l_hi_h**2 / (4 * 65) > 3, "8c hand 2a")
    require(Fraction(16, 5) - 3 - Fraction(7) * Fraction(27, 39973) > Fraction(19, 100), "8c hand 2b H")
    require(1 - Fraction(1, 20) - Fraction(668) * Fraction(27, 4 * 39973) > Fraction(4, 5), "8c hand 2b L-sH")
    d_ub_h = (
        Fraction(51, 1000) * Fraction(43, 10)**3
        + Fraction(3, 4) * Fraction(76, 100)**2 * Fraction(43, 10)**2
        - 2 * Fraction(3, 4)**3 * 79
        - 3 * Fraction(1, 20) * Fraction(3, 4) * Fraction(42, 10) * 79
        - Fraction(1, 20)**2 * 79**2
    )
    require(d_ub_h == Fraction(-4300861, 40000) and d_ub_h < -107, "8c hand D_ub")
    # Non-collinearity of (a_0, a_1, a_3): (a_1 x a_3)_z = rc^2 > 0.
    require(centres[1][0] * centres[3][1] - centres[1][1] * centres[3][0] == rc * rc, "8c non-collinear")
    # 3d. Witness x_* = (0, 0, z_*) and exact 2-jet 5D EOM over Q.
    dz = rc * Fraction(tz * tz - 1, 2 * tz)
    rjv = rc * Fraction(tz * tz + 1, 2 * tz)
    require(dz == Fraction(16008, 4001) and dz > 4 and rc * rc + dz * dz == rjv * rjv, "8c x_* Pyth")
    zs = zc + dz
    require(zs == Fraction(20008995999, 4001000000), "8c zs")
    r0s = [zs] + [rjv] * 5 + [dz - hp, dz + hm]
    hv, kv, lv, mv, qv, dv, w2v, gttv = check_eom_2jet("8c_xstar", centres, (f0, f0, zs), r0s, dmap)
    require(fmpq(50, 1000) < hv < fmpq(51, 1000), "8c H(x_*) bracket")
    require(fmpq(784, 1000) < qv < fmpq(785, 1000), "8c Q(x_*) bracket")
    require(fmpq(-11243, 100) < dv < fmpq(-11242, 100), "8c D(x_*) bracket")
    require(fmpq(0) < w2v < fmpq(1, 100000), "8c |wh|^2(x_*) bracket")
    require(fmpq(14333, 100) < gttv < fmpq(14334, 100), "8c g^tt(x_*) bracket")
    require(fmpq(75, 100) < kv < fmpq(76, 100), "8c K(x_*) bracket")
    require(fmpq(42, 10) < lv < fmpq(43, 10), "8c L(x_*) bracket")
    require(fmpq(79, 1) < mv < fmpq(81, 1), "8c M(x_*) bracket")
    require(fmpq(-183, 1) < dv / (qv * qv) < fmpq(-182, 1), "8c g_psipsi(x_*) bracket")
    print(f"  hp={hp}, dp={dp}, hm={hm}, dm={dm}, dpm={dpm}")
    print(f"  d0p={d0p}, d0m={d0m}")
    print(f"  k0={k0}")
    print(f"  l0={l0}")
    print(f"  m0={m0}")
    print(f"  M_ADM/(3*pi)={mass_over_3pi}")
    print(f"  D_0={d0}")
    print(f"  D_0_typo={d0_typo}")
    print(f"  z_*={zs}, dz={dz}, r_j(x_*)={rjv}")
    print(f"  D(x_*)={dv}")
    print(f"  Q(x_*)={qv}")
    print(f"  H(x_*)={hv}")
    print(f"  |wh(x_*)|^2={w2v}")
    print(f"  g^tt(x_*)={gttv}")
    print("  OK: Theorem 2 verified (8 bubbles, 7 fp limits, 3-region Q>0, exact 2-jet 5D EOM at x_*)")


def raw_two_centre_eval(a_sep, c1, c2, r1, r2):
    """Evaluate (H, Q, D, |wh|^2, g^tt) directly from the problem statement formulas for N = 2."""
    c32 = Fraction(3, 2)
    c34 = Fraction(3, 4)
    h1, k1, l1, m1 = c1
    h2, k2, l2, m2 = c2
    require(h1 + h2 == 1, "raw sum h")
    m_inf = -c32 * (k1 + k2)
    c12 = c_pair(h1, k1, l1, m1, h2, k2, l2, m2, c32)
    require(h1 * m_inf + c32 * k1 + c12 / a_sep == 0, "raw bub 1")
    require(h2 * m_inf + c32 * k2 - c12 / a_sep == 0, "raw bub 2")
    require(r1 > 0 and r2 > 0 and r1 + r2 >= a_sep and abs(r1 - r2) <= a_sep, "raw triangle")
    hv = h1 / r1 + h2 / r2
    kv = k1 / r1 + k2 / r2
    lv = 1 + l1 / r1 + l2 / r2
    mv = m_inf + m1 / r1 + m2 / r2
    qv = kv * kv + hv * lv
    dv = d_poly(hv, kv, lv, mv, c34)
    b2 = (r1 + r2 - a_sep) * (a_sep + r1 - r2) * (a_sep + r2 - r1) / (a_sep**2 * r1**2 * r2**2 * (r1 + r2 + a_sep))
    w2 = c12 * c12 * b2
    return hv, qv, dv, w2, (w2 - dv) / qv


def verify_section4_thm4():
    """Verify Theorem 4: complete N = 1 and N = 2 classification."""
    print("[Section 4] Theorem 4: complete N = 1 and N = 2 classification")
    r32 = sp.Rational(3, 2)
    r34 = sp.Rational(3, 4)
    r12 = sp.Rational(1, 2)

    # 4a. N = 1 (BMPV, h1 = 1, gauge k1 = 0, m_inf = 0).
    r, l1, m1 = sp.symbols("r l1 m1")
    d_bmpv = d_poly(1 / r, 0, 1 + l1 / r, m1 / r, r34)
    q_bmpv = (1 / r) * (1 + l1 / r)
    require_zero(
        sp.expand(d_bmpv - q_bmpv - ((l1**3 - m1**2) / r**4 + 3 * l1**2 / r**3 + 2 * l1 / r**2)),
        "N=1 BMPV D - Q",
    )

    # 4b. N = 2, (h1, h2) = (1, 0): Families A (c = m1 = 0) and B (c > 0, |m1| < c^3).
    r1, r2, c, s, kk, e, u1, u2 = sp.symbols("r1 r2 c s kk e u1 u2")
    # l2 < 0 impossibility: at r2 = lam * r1 with lam = 2 k^2 / (-l2), r1^2 Q = r1 + l1 - l2^2/(4 k^2).
    l2_s = sp.Symbol("l2_s")
    lam_s = 2 * kk**2 / (-l2_s)
    require_zero(
        sp.cancel(r1**2 * ((kk / (lam_s * r1))**2 + (1 / r1) * (1 + l1 / r1 + l2_s / (lam_s * r1)))
                  - (r1 + l1 - l2_s**2 / (4 * kk**2))),
        "Fam B l2<0 Q identity",
    )
    # Bubble eq for (1, 0) at a = 1, gauge k1 = 0: m2 = (3/2) k (1 + l1), c12 = (3/2) k.
    m2_b = r32 * kk * (1 + l1)
    require_zero(sp.expand(c_pair(1, 0, l1, m1, 0, kk, l2_s, m2_b, r32) - r32 * kk), "Fam B c12")
    require_zero(
        sp.expand(d_poly(0, kk, l2_s, m2_b, r34) - r34 * kk**2 * (l2_s**2 - 4 * kk**2 * (1 + l1))),
        "Fam B D2",
    )
    # Triangle-inequality identity for the omega_hat block.
    b2_num = (r1 + r2 - 1) * (1 + r1 - r2) * (1 + r2 - r1) / (r1 + r2 + 1)
    id2 = (r2 - 1)**2 + b2_num
    require_zero(
        sp.cancel(9 * (2 * r1 * (r2 + 1) - id2) - r1**2 - 8 * r1 * (r1**2 + r1 * r2 + r1 + 9 * r2) / (r1 + r2 + 1)),
        "Fam B omega_hat block",
    )
    # Full compact identity for G - Q - D1/r1^4 - D2/r2^4 (with s^2 = 1 + c^2, l2 = 2 k s + e).
    hb = u1
    kb = kk * u2
    lb = 1 + c**2 * u1 + (2 * kk * s + e) * u2
    mb = -r32 * kk + m1 * u1 + r32 * kk * s**2 * u2
    db = d_poly(hb, kb, lb, mb, r34)
    qb = kb**2 + hb * lb
    d1b = c**6 - m1**2
    d2b = r34 * kk**2 * e * (4 * kk * s + e)
    require_zero(sp.expand(d_poly(0, kk, 2 * kk * s + e, r32 * kk * s**2, r34) - d2b), "Fam B D2 factored")
    # Note: (9/2) k^2 (u1 u2 + u1 u2^2) - (1/4) k^2 u2^2 - (9/4) k^2 (u2-1)^2 u1^2 - (9/4) k^2 beta^2
    #       = 2 k^2 (r1^2 + r1 r2 + r1 + 9 r2) / (r1 r2^2 (r1 + r2 + 1)).
    w_block_b = sp.Rational(9, 2) * kk**2 * (u1 * u2 + u1 * u2**2) - sp.Rational(1, 4) * kk**2 * u2**2 - sp.Rational(9, 4) * kk**2 * (u2 - 1)**2 * u1**2
    rhs_b = (
        w_block_b
        + kk**3 * s * (u2**3 + u1 * u2**2 - u1 * u2**3)
        + 3 * kk * m1 * (u1**3 - u1**3 * u2)
        + (3 * c**4 * e + 6 * kk * c**2 * (c**2 * s - m1)) * u1**3 * u2
        + (3 * c**2 * e**2 + 3 * kk**2 * (c**2 * (s - c)**2 + 2 * s * (c**3 - m1)) + 3 * kk * e * (4 * c**2 * s - m1)) * u1**2 * u2**2
        + (e**3 + 6 * e**2 * kk * s + 2 * kk**3 * (c**2 * s - m1) + kk**2 * e * (9 * c**2 + sp.Rational(15, 2))) * u1 * u2**3
        + 3 * c**4 * u1**3
        + (6 * c**2 * e + 9 * c**2 * kk**2 + 3 * kk * (4 * c**2 * s - m1)) * u1**2 * u2
        + (3 * e**2 + 12 * e * kk * s + 8 * kk**3 * s + kk**2 * (9 * c**2 + sp.Rational(9, 2) * e + 3)) * u1 * u2**2
        + (r32 * e * kk**2 + 3 * kk**4 + 2 * kk**3 * s) * u2**3
        + 2 * c**2 * u1**2
        + (2 * e + 4 * kk * s) * u1 * u2
    )
    _, rem_b = sp.div(sp.Poly(sp.expand(db - qb - d1b * u1**4 - d2b * u2**4 - rhs_b), s), sp.Poly(s**2 - c**2 - 1, s))
    require(rem_b.is_zero is True, "Fam B exact compact identity")
    # Independent fmpz_mpoly positivity cross-check for Family B at m1 = +-c^3.
    ctx_b = fmpz_mpoly_ctx.get(["x", "p", "q", "g", "k", "e"], "lex")
    xf, pf, qf, gf, kf, ef = ctx_b.gens()
    sf = pf + qf
    af = xf + pf
    bf = xf + qf
    cf = xf + sf
    dg = 2 * (gf + 1)
    cn = gf * (gf + 2)
    sn = gf * gf + 2 * gf + 2
    require(cn * cn + dg * dg == sn * sn, "Fam B Pyth c,s")
    ln = dg * dg * af * bf + cn * cn * sf * bf + (2 * kf * sn * dg + ef * dg * dg) * sf * af
    fb_counts = []
    for sgn in (1, -1):
        mn = -3 * kf * dg**3 * af * bf + 2 * sgn * cn**3 * sf * bf + 3 * kf * sn * sn * dg * sf * af
        t1 = 4 * sf * ln**3 * bf
        t2 = 3 * kf * kf * sf * sf * ln * ln * dg * dg * af * af
        t3 = -4 * kf**3 * sf**3 * mn * dg**3 * af**3
        t4 = -6 * sf * sf * kf * ln * mn * dg * af * bf
        t5 = -sf * sf * mn * mn * bf * bf
        tq = -4 * (kf * kf * sf * sf * dg**6 * af**4 * bf * bf + sf * ln * dg**4 * af * af * bf**3)
        tw = -36 * kf * kf * xf * pf * qf * sf * sf * dg**6 * af * af * bf * bf
        pb = (t1 + t2 + t3 + t4 + t5 + tq) * cf + tw
        q_div, r_div = divmod(pb, af)
        require(r_div == 0, f"Fam B div A sgn={sgn}")
        cs_b = q_div.coeffs()
        require(all(v > 0 for v in cs_b), f"Fam B all coeffs > 0 sgn={sgn}")
        fb_counts.append(len(cs_b))
        # Cross-check q_div against raw_two_centre_eval at (x,p,q,g,k,e) = (2,3,1,1,1,1):
        # r1 = 5/4, r2 = 3/4, c = 3/4, s = 5/4, l1 = 9/16, m1 = sgn*27/64, l2 = 7/2, m2 = 75/32.
        qv_b = q_div(2, 3, 1, 1, 1, 1)
        _hb, qb_r, db_r, w2b_r, _gb = raw_two_centre_eval(
            Fraction(1), (Fraction(1), Fraction(0), Fraction(9, 16), Fraction(sgn * 27, 64)),
            (Fraction(0), Fraction(1), Fraction(7, 2), Fraction(75, 32)),
            Fraction(5, 4), Fraction(3, 4),
        )
        require(
            4 * (db_r - w2b_r - qb_r) * (4**6 * 5**3 * 3**4 * 6) == Fraction(int(qv_b)),
            f"Fam B q_div matches raw sgn={sgn}",
        )
    require(fb_counts == [3678, 3860], "Fam B term counts")

    # 4c. N = 2, (h1, h2) = (p, 1-p), p >= 2, q = p - 1: Families C and D.
    u, v, k, q_, x, h_s, nu1, nu2 = sp.symbols("u v k q_ x h_s nu1 nu2")
    p_ = q_ + 1
    # Check parametrization in gauge k1 = 0, a = 1:
    # (p, 0, p u^2, p nu1), (-q, q k, q(k^2 - v^2), q(k^3/2 - (3/2) k v^2 + nu2)).
    l2_d = q_ * (k**2 - v**2)
    m2_d = q_ * (r12 * k**3 - r32 * k * v**2 + nu2)
    require_zero(sp.expand(d_poly(p_, 0, p_ * u**2, p_ * nu1, r34) - p_**4 * (u**6 - nu1**2)), "Fam D D1")
    require_zero(sp.expand(d_poly(-q_, q_ * k, l2_d, m2_d, r34) - q_**4 * (v**6 - nu2**2)), "Fam D D2")
    require_zero(sp.expand((q_ * k)**2 + (-q_) * l2_d - q_**2 * v**2), "Fam D Q2")
    c12_d = c_pair(p_, 0, p_ * u**2, p_ * nu1, -q_, q_ * k, l2_d, m2_d, r32)
    require_zero(
        sp.expand((p_ * (-r32 * q_ * k) + c12_d) - r12 * p_ * q_ * (k**3 - 3 * k * (1 + u**2 + v**2) + 2 * (nu1 + nu2))),
        "Fam D bubble eq",
    )
    # Cubic factorization and gap [k_*, u + v].
    require_zero(
        sp.expand(
            (2 * (u**3 + v**3) - k * (3 * u**2 + 3 * v**2 - k**2))
            - (u + v - k) * (2 * u**2 - 2 * u * v + 2 * v**2 - k * (u + v) - k**2)
        ),
        "Fam D cubic factorization",
    )
    require_zero(
        sp.expand((u + v)**2 + 4 * (2 * u**2 - 2 * u * v + 2 * v**2) - (9 * u**2 - 6 * u * v + 9 * v**2)),
        "Fam D k_* disc",
    )
    require_zero(sp.expand(9 * (u + v)**2 - (9 * u**2 - 6 * u * v + 9 * v**2) - 24 * u * v), "Fam D k_* < u+v")
    require_zero(sp.expand((9 * u**2 - 6 * u * v + 9 * v**2) - (u + v)**2 - 8 * ((u - v)**2 + u * v)), "Fam D k_* > 0")

    # Branch I exact identities (all 6).
    al = k**2 + u**2 - v**2
    be = k**2 + v**2 - u**2
    x1, x2 = sp.symbols("X1 X2")
    require_zero(
        sp.expand((k * x2)**2 + (x1 - x2) * (1 + u**2 * x1 + (k**2 - v**2) * x2)
                  - (x1 - x2 + u**2 * x1**2 + v**2 * x2**2 + (k**2 - u**2 - v**2) * x1 * x2)),
        "Fam D Q(X1, X2)",
    )
    # On H = 0 (X1 = X2 = x), mu1 + mu2 = (3/2) k (1 + u^2).
    require_zero(
        sp.expand(nu1 + (r12 * k**3 - r32 * k * v**2 + nu2) - r32 * k * (1 + u**2)
                  - r12 * (k**3 - 3 * k * (1 + u**2 + v**2) + 2 * (nu1 + nu2))),
        "Fam D mu1+mu2",
    )
    d_h0 = r34 * (k * x)**2 * (1 + al * x)**2 - 2 * (k * x)**3 * (-r32 * q_ * k + r32 * k * (1 + u**2) * x)
    require_zero(
        sp.expand(d_h0.subs({x: q_}, simultaneous=True) - r34 * k**2 * q_**2 * ((1 + al * q_)**2 - 4 * k**2 * u**2 * q_**2)),
        "Branch I D(x=q)",
    )
    require_zero(
        sp.expand(d_h0.subs({x: p_}, simultaneous=True) - r34 * k**2 * p_**2 * ((1 - be * p_)**2 - 4 * k**2 * v**2 * p_**2)),
        "Branch I D(x=p)",
    )
    q_x1x2 = x1 - x2 + u**2 * x1**2 + v**2 * x2**2 + (k**2 - u**2 - v**2) * x1 * x2
    require_zero(
        sp.expand(q_x1x2.subs({x1: x + h_s, x2: x}, simultaneous=True) - (u**2 * h_s**2 + h_s * (1 + al * x) + k**2 * x**2)),
        "Branch I Q(X2=x)",
    )
    require_zero(
        sp.expand(q_x1x2.subs({x1: x, x2: x - h_s}, simultaneous=True) - (v**2 * h_s**2 + h_s * (1 - be * x) + k**2 * x**2)),
        "Branch I Q(X1=x)",
    )
    require_zero(sp.expand((v**2 - (u - k)**2) - ((v - k)**2 - u**2) - 2 * k * (u + v - k)), "Branch I Case 3 diff")
    require_zero(sp.expand((1 + al * p_) + (be * p_ - 1 - 2 * k * v * p_) + 2 * p_ * k * (v - k)), "Branch I Case 3 sum")
    require_zero(sp.expand(be - 2 * k * v - ((v - k)**2 - u**2)), "Branch I beta-2kv")
    require_zero(sp.expand(2 * k * u - al - (v**2 - (u - k)**2)), "Branch I 2ku-alpha")

    # Branch II exact 10-line identity (covers Family C at p=2, q=1, v=0, s2=0 as well).
    s1, s2 = sp.symbols("s1 s2")
    dd = k - u - v
    l0_d = dd * (dd**2 + 3 * dd * (u + v) + 6 * u * v)
    require_zero(sp.expand(l0_d - (k**3 - 3 * k * (u**2 + v**2) + 2 * (u**3 + v**3))), "Branch II L0")
    require_zero(sp.expand(k * (k**2 - u**2 - v**2) - l0_d - (2 * u**2 * (k - u) + 2 * v**2 * (k - v))), "Branch II k^2-u^2-v^2")
    require_zero(sp.cancel(p_ * q_ * (1 + r2 / q_ - r1 / p_) - (q_**2 + r2 + q_ * (1 + r2 - r1))), "Branch II auto Q>0")
    require_zero(sp.expand((q_ * k)**2 + p_ * u**2 + q_ * (k**2 - v**2) - (p_ * q_ * k**2 + p_ * u**2 - q_ * v**2)), "Branch II M_ADM")
    l3_block = -1 + 2 * r1 + 2 * r2 - (r1 - r2)**2 - b2_num
    require_zero(sp.cancel(l3_block - (2 * (r1 + r2 - 1) + 2 * (1 - (r1 - r2)**2) / (r1 + r2 + 1))), "Branch II L3_block")
    l3 = l0_d - s1 - s2
    lam_d = l3 / (3 * k)
    nu1_d = u**3 - s1 * r12
    nu2_d = v**3 - s2 * r12
    hd = x1 - x2
    kd = k * x2
    ld = lam_d + u**2 * x1 + (k**2 - v**2) * x2
    md = -q_ * l3 * r12 + nu1_d * x1 + (r12 * k**3 - r32 * k * v**2 + nu2_d) * x2
    ed = d_poly(hd, kd, ld, md, r34) - lam_d**2 * (kd**2 + hd * ld) - (u**6 - nu1_d**2) * x1**4 - (v**6 - nu2_d**2) * x2**4
    t0_d = sp.Rational(1, 4) * l3**2 * (-x1**2 * x2**2 + 2 * p_ * x1 * x2**2 + 2 * q_ * x1**2 * x2 - p_**2 * x2**2 + 2 * p_ * q_ * x1 * x2 - q_**2 * x1**2)
    t1_d = u**3 * (dd + v) / k * l3 * (p_ * x1**2 * x2 + q_ * x1**3 - x1**3 * x2)
    t2_d = v**3 * (dd + u) / k * l3 * (p_ * x2**3 + q_ * x1 * x2**2 - x1 * x2**3)
    t3_d = r12 * l3 * s1 * (x1**3 * x2 + p_ * x1**2 * x2 - q_ * x1**3)
    t4_d = r12 * l3 * s2 * (x1 * x2**3 + q_ * x1 * x2**2 - p_ * x2**3)
    r_claim = (
        (2 * dd * u**4 * (dd**2 + 3 * dd * v + 3 * v**2) + s1 * u**2 * (dd + v) * (3 * dd + 2 * u + 3 * v) + s2 * u**4 + k * s1**2) / k * x1**3 * x2
        + (3 * dd**2 * u**2 * v**2 + 3 * s1 * v**2 * (dd + u) + 3 * s2 * u**2 * (dd + v) + r32 * s1 * s2) * x1**2 * x2**2
        + (2 * dd * v**4 * (dd**2 + 3 * dd * u + 3 * u**2) + s2 * v**2 * (dd + u) * (3 * dd + 3 * u + 2 * v) + s1 * v**4 + k * s2**2) / k * x1 * x2**3
        + (l3 / k) * p_ * u**4 * x1**3
        + (l3 / k) * (q_ * k * s1 + u**2 * (dd + v) * (3 * q_ * (dd + v) + 2 * p_ * u) + 2 * dd * u**2 * (dd + 2 * v)) * x1**2 * x2
        + (l3 / k) * (p_ * k * s2 + v**2 * (dd + u) * (3 * q_ * (dd + u) + 2 * q_ * v) + v**2 * (dd**2 + 2 * dd * u + 3 * u**2)) * x1 * x2**2
        + (l3 / k) * q_ * v**4 * x2**3
        + 2 * lam_d**2 * (u**2 * x1**2 + (k**2 - u**2 - v**2) * x1 * x2 + v**2 * x2**2)
    )
    require_zero(sp.expand(ed - (t0_d + t1_d + t2_d + t3_d + t4_d + r_claim)), "Branch II exact identity")
    # Also check T0..T4 match their (r1, r2) triangle forms when X1 = p/r1, X2 = q/r2.
    sub_x = {x1: p_ / r1, x2: q_ / r2}
    require_zero(sp.cancel((t0_d / (sp.Rational(1, 4) * l3**2 * x1**2 * x2**2)).subs(sub_x, simultaneous=True) - (-1 + 2 * r1 + 2 * r2 - (r1 - r2)**2)), "T0 form")
    require_zero(sp.cancel(((p_ * x1**2 * x2 + q_ * x1**3 - x1**3 * x2) / (x1**3 * x2)).subs(sub_x, simultaneous=True) - (r1 + r2 - 1)), "T1 form")
    require_zero(sp.cancel(((p_ * x2**3 + q_ * x1 * x2**2 - x1 * x2**3) / (x1 * x2**3)).subs(sub_x, simultaneous=True) - (r1 + r2 - 1)), "T2 form")
    require_zero(sp.cancel(((x1**3 * x2 + p_ * x1**2 * x2 - q_ * x1**3) / (x1**3 * x2)).subs(sub_x, simultaneous=True) - (1 + r1 - r2)), "T3 form")
    require_zero(sp.cancel(((x1 * x2**3 + q_ * x1 * x2**2 - p_ * x2**3) / (x1 * x2**3)).subs(sub_x, simultaneous=True) - (1 + r2 - r1)), "T4 form")

    # Family C fixed-point limit at p = 2, q = 1, v = 0, nu2 = 0: q_2 = 2(k^2 - u^2) - 1.
    require_zero(
        sp.expand(q_x1x2.subs({q_: 1, v: 0, x1: 2, x2: 1 / r2}, simultaneous=True) * r2).subs({r2: 0}, simultaneous=True)
        - (2 * (k**2 - u**2) - 1),
        "Fam C q2",
    )

    # Independent fmpz_mpoly one-shot positivity cross-check for Branch II (21,780 terms).
    ctx_d = fmpz_mpoly_ctx.get(["x", "p", "q", "n", "u", "v", "d", "r1", "r2"], "lex")
    xd, pd, qd, nd, ud, vd, df, r1f, r2f = ctx_d.gens()
    sd_f = pd + qd
    ad = xd + pd
    bd = xd + qd
    cd = xd + sd_f
    qi_f = 1 + nd
    pi_f = 2 + nd
    kd_f = ud + vd + df
    dk_f = 3 * kd_f
    l0_f = df * (df * df + 3 * df * (ud + vd) + 6 * ud * vd)
    wf = 1 + r1f + r2f
    tn1w = 2 * ud**3 * wf - r1f * l0_f
    tn2w = 2 * vd**3 * wf - r2f * l0_f
    require(l0_f == wf * (kd_f**3 - 3 * kd_f * (ud * ud + vd * vd)) + tn1w + tn2w, "Branch II fmpz bubble")
    hn = (pi_f * bd - qi_f * ad) * sd_f
    kn = kd_f * qi_f * sd_f
    ln_d = l0_f * ad * bd + wf * dk_f * (ud * ud * pi_f * sd_f * bd + (kd_f * kd_f - vd * vd) * qi_f * sd_f * ad)
    mn_d = -qi_f * l0_f * ad * bd + tn1w * pi_f * sd_f * bd + (wf * (kd_f**3 - 3 * kd_f * vd * vd) + tn2w) * qi_f * sd_f * ad
    p_bii = (
        4 * hn * ln_d**3
        + 3 * kn * kn * ln_d * ln_d * dk_f * ad * ad * wf
        - 4 * kn**3 * mn_d * dk_f**3 * ad**3 * wf * wf
        - 6 * hn * kn * ln_d * mn_d * dk_f * dk_f * ad * wf
        - hn * hn * mn_d * mn_d * dk_f**3 * wf
        - 4 * l0_f * l0_f * (kn * kn * dk_f * ad**4 * bd * bd * wf + hn * ln_d * ad * ad * bd * bd)
        - ((4 * ud**6 * wf * wf - tn1w**2) * pi_f**4 * sd_f**4 * bd**4
           + (4 * vd**6 * wf * wf - tn2w**2) * qi_f**4 * sd_f**4 * ad**4) * dk_f**3 * wf
    ) * cd - 4 * pi_f * pi_f * qi_f * qi_f * l0_f * l0_f * xd * pd * qd * sd_f * sd_f * dk_f**3 * ad * ad * bd * bd * wf
    p1_d, rem_d = divmod(p_bii, wf * ad * bd * sd_f * sd_f)
    require(rem_d == 0, "Branch II fmpz exact div")
    cs_d = p1_d.coeffs()
    require(all(val > 0 for val in cs_d) and len(cs_d) == 21780, "Branch II fmpz 21780 all > 0")

    # Verify |beta_12|^2 parametrization r1 = (x+p)/S, r2 = (x+q)/S, S = p+q.
    xs_p, ps_p, qs_p = sp.symbols("xs_p ps_p qs_p")
    ss_p = ps_p + qs_p
    require_zero(
        sp.cancel(
            (b2_num / (r1**2 * r2**2)).subs({r1: (xs_p + ps_p) / ss_p, r2: (xs_p + qs_p) / ss_p}, simultaneous=True)
            - 4 * xs_p * ps_p * qs_p * ss_p**2 / ((xs_p + ps_p)**2 * (xs_p + qs_p)**2 * (xs_p + ss_p))
        ),
        "beta^2 (x,p,q) form",
    )
    # Cross-check p1_d directly against raw_two_centre_eval at (p=2, u=v=1, k=3, d=1, nu1=-1/2, nu2=1/2, r1=5/4, r2=3/4).
    # Here L0 = 1*(1+6+6) = 13, L3 = 9, s1 = 3, s2 = 1 => r1f = 1/3, r2f = 1/9; (x, p, q) = (2, 3, 1).
    # Evaluate p1_d at (2, 3, 1, 0, 1, 1, 1, 1/3, 1/9) via exact fmpq summation over its monomials.
    ev_args = (fmpq(2), fmpq(3), fmpq(1), fmpq(0), fmpq(1), fmpq(1), fmpq(1), fmpq(1, 3), fmpq(1, 9))
    p1_val = fmpq(0)
    for exps, coeff in p1_d.to_dict().items():
        if exps[3] != 0:
            continue
        term = fmpq(coeff)
        for idx in (0, 1, 7, 8):
            if exps[idx] != 0:
                term = term * (ev_args[idx] ** exps[idx])
        p1_val = p1_val + term
    w_ev = fmpq(13, 9)
    dk_ev = fmpq(9)
    a_ev, b_ev, c_ev, s_ev = fmpq(5), fmpq(3), fmpq(6), fmpq(4)
    _h_ev, q_ev, d_ev, w2_ev, _g_ev = raw_two_centre_eval(
        Fraction(1), (Fraction(2), Fraction(0), Fraction(2), Fraction(-1)),
        (Fraction(-1), Fraction(3), Fraction(8), Fraction(19, 2)),
        Fraction(5, 4), Fraction(3, 4),
    )
    lhs_ev = 4 * (
        to_fmpq(d_ev - w2_ev - q_ev)
        - fmpq(3, 4) * fmpq(8, 5)**4
        - fmpq(3, 4) * fmpq(4, 3)**4
    ) * (w_ev**3 * dk_ev**3 * a_ev**4 * b_ev**4 * c_ev)
    require(lhs_ev == p1_val * w_ev * a_ev * b_ev * s_ev * s_ev, "Branch II p1_d matches raw")

    # Branch II nonemptiness witness for all p >= 2: u = v = 1, k = 3, nu1 = nu2 = 0, a = 1:
    # (p, 0, p, 0) and (-q, 3q, 8q, 9q), m_inf = -(9/2) q.
    require_zero(sp.expand(d_poly(p_, 0, p_, 0, r34) - p_**4), "Branch II witness D1")
    require_zero(sp.expand(d_poly(-q_, 3 * q_, 8 * q_, 9 * q_, r34) - q_**4), "Branch II witness D2")
    require_zero(sp.expand(p_ * (-sp.Rational(9, 2) * q_) + c_pair(p_, 0, p_, 0, -q_, 3 * q_, 8 * q_, 9 * q_, r32)), "Branch II witness bub")
    # Tomizawa-Okuda (1701.06402) Fig. 2: n1=2, n2=-1, k1=k2=4, l1=l2=1, m1=0, m2=1/1000.
    z21_to = (Fraction(4) * 1 - 4 * 1 + Fraction(2, 3) * 2 * Fraction(1, 1000)) / (2 * 4 - (-1) * 4)
    require(z21_to == Fraction(1, 9000), "TO Fig 2 z21")
    require(Fraction(33, 2)**2 == Fraction(1089, 4) and Fraction(1089, 4) > 270, "TO Fig 2 k=6 > u+v")
    require(d_poly(2, 4, 1, 0, Fraction(3, 4)) == 14, "TO Fig 2 D1")
    require(d_poly(-1, 4, 1, Fraction(1, 1000), Fraction(3, 4)) == Fraction(10883999, 1000000), "TO Fig 2 D2")
    _ht, qt_to, dt_to, _wt, gtt_to = raw_two_centre_eval(
        z21_to, (Fraction(2), Fraction(4), Fraction(1), Fraction(0)),
        (Fraction(-1), Fraction(4), Fraction(1), Fraction(1, 1000)),
        2 * z21_to, z21_to,
    )
    require(qt_to > 0 and dt_to > 0 and gtt_to < -1, "TO Fig 2 H=0 g^tt < -1")

    # Raw problem-statement rational spot-checks across Families A, B, C, D (incl. a != 1, k2 < 0, nu < 0, p = 2, 3, 5).
    f0, f1 = Fraction(0), Fraction(1)
    spot_cases = [
        # Family A: a = 4, k2 = -1, l2 = 5 > 2*1*sqrt(4) = 4, m2 = (3/2)*(-1)*4 = -6
        (Fraction(4), (f1, f0, f0, f0), (f0, -f1, Fraction(5), Fraction(-6))),
        # Family B: a = 1, l1 = 3, m1 = -5 (|m1|<3*sqrt(3)), k2 = -1, l2 = 5 > 4, m2 = -6
        (f1, (f1, f0, Fraction(3), Fraction(-5)), (f0, -f1, Fraction(5), Fraction(-6))),
        # Family B: a = 1, l1 = 3, m1 = +5, k2 = 1, l2 = 5, m2 = 6
        (f1, (f1, f0, Fraction(3), Fraction(5)), (f0, f1, Fraction(5), Fraction(6))),
        # Family C: p=2, q=1, a=1, u=2, v=0, k=4, nu1=-2 (|nu1| < 8).
        (f1, (Fraction(2), f0, Fraction(8), Fraction(-4)), (-f1, Fraction(4), Fraction(16), Fraction(32))),
        # Family D Branch II: p=2, 3, 5, u=v=1, k=3 (incl. nu1=-1/2, nu2=1/2, and k=-3 at a=4).
        (f1, (Fraction(2), f0, Fraction(2), -f1), (-f1, Fraction(3), Fraction(8), Fraction(19, 2))),
        (f1, (Fraction(3), f0, Fraction(3), f0), (Fraction(-2), Fraction(6), Fraction(16), Fraction(18))),
        (Fraction(4), (Fraction(5), f0, Fraction(20), f0), (Fraction(-4), Fraction(-24), Fraction(128), Fraction(-288))),
        # Family D Branch II with both nu1 < 0 and nu2 < 0: u=2, v=2, k=11/2, a=1, nu1=-5, nu2=-63/16.
        (
            f1,
            (Fraction(2), f0, Fraction(8), Fraction(-10)),
            (-f1, Fraction(11, 2), Fraction(105, 4), Fraction(1331, 16) - Fraction(33) - Fraction(63, 16)),
        ),
    ]
    pts_unit = (
        (Fraction(1, 2), Fraction(1, 2)),
        (Fraction(2), Fraction(1)),
        (Fraction(1), Fraction(1, 2)),
        (Fraction(5, 4), Fraction(3, 4)),
        (Fraction(3, 2), Fraction(1)),
        (Fraction(10), Fraction(10)),
        (Fraction(1, 10), Fraction(1)),
        (Fraction(1), Fraction(1, 10)),
    )
    spot_n = 0
    for a_sep, c1, c2 in spot_cases:
        for r1u, r2u_ in pts_unit:
            _hv, qv, dv, _w2, gttv = raw_two_centre_eval(a_sep, c1, c2, a_sep * r1u, a_sep * r2u_)
            require(qv > 0 and dv > 0 and gttv < -1, "spot g^tt < -1")
            spot_n += 1
    # Also verify Family C witness has D1 > 0 and q2 > 5, and nu1,nu2<0 witness has D1,D2 > 0.
    require(d_poly(2, 0, 8, -4, Fraction(3, 4)) == 16 * 60, "Fam C witness D1")
    require(d_poly(2, 0, 8, -10, Fraction(3, 4)) == 16 * 39, "nu<0 witness D1")
    require(d_poly(-1, Fraction(11, 2), Fraction(105, 4), Fraction(1331, 16) - 33 - Fraction(63, 16), Fraction(3, 4)) > 0, "nu<0 witness D2")
    print(f"  OK: N=1 BMPV, Fam A/B compact + fmpz_mpoly ({fb_counts[0]}, {fb_counts[1]} pos terms), "
          f"Branch I, Branch II compact + fmpz_mpoly ({len(cs_d)} pos terms), {spot_n} raw spot-checks")


def main():
    print("PC-12993 exact offline verification")
    print(f"Python {sys.version.split()[0]}, SymPy {sp.__version__}, python-flint {flint.__version__}")
    verify_section1_core()
    verify_section2_thm1()
    verify_section3_thm2()
    verify_section4_thm4()
    print(f"ALL CHECKS PASSED: {CHECK_COUNT} exact checks")


if __name__ == "__main__":
    main()
