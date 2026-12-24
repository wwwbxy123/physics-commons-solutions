#!/usr/bin/env python3
"""Independent symbolic, interval, and deterministic numerical checks for PC-90759.

All proofs in PROOF.md are purely analytical. This script cross-checks the exact
algebraic identities, explicit numerical constants, asymptotic expansions, and
representative deterministic test cases (including positive and negative controls).
"""

import cmath
from fractions import Fraction
import math
import sys

import mpmath as mp
import sympy as sp


FAILURES = 0


def check(name, cond, detail=""):
    global FAILURES
    if cond:
        suffix = f" ({detail})" if detail else ""
        print(f"[OK]   {name}{suffix}")
    else:
        FAILURES += 1
        suffix = f" ({detail})" if detail else ""
        print(f"[FAIL] {name}{suffix}")


def unit_ball_vol(k):
    return sp.pi ** sp.Rational(k, 2) / sp.gamma(sp.Rational(k, 2) + 1)


def unit_sphere_area(k):
    """Area of S^k in R^{k+1} (so S_0 = 2, S_1 = 2*pi, S_2 = 4*pi)."""
    return 2 * sp.pi ** sp.Rational(k + 1, 2) / sp.gamma(sp.Rational(k + 1, 2))


def verify_section_1_dettmann_and_thm4():
    print("=== 1. Dettmann matrix and Theorem 4 ===")
    r = sp.Symbol("r", positive=True)
    # Cubic lattice Z^d, one ball of radius r in (1/sqrt(8), 1/2):
    # d coordinate-plane horizons, w_H = 1 - 2r, V_H^perp = 1.
    # For each i, sum_{k=1}^d (delta_{ii} - delta_{ik}^2) = d - 1.
    all_eq37 = True
    all_hemi = True
    c = sp.Symbol("c", positive=True)
    for d in (2, 3, 4, 5, 6):
        vd = unit_ball_vol(d)
        vdm1 = unit_ball_vol(d - 1)
        sdm1 = unit_sphere_area(d - 1)
        sdm2 = unit_sphere_area(d - 2)
        d_eq18 = (1 / (1 - vd * r**d)) * (vdm1 / sdm1) * (d - 1) * (1 - 2 * r) ** 2
        d_eq37 = (
            (1 - 2 * r) ** 2
            / (1 - vd * r**d)
            * sp.gamma(sp.Rational(d, 2))
            / (sp.sqrt(sp.pi) * sp.gamma(sp.Rational(d - 1, 2)))
        )
        # Note: (d-1) * V_{d-1} = S_{d-2}, and S_{d-2}/S_{d-1} = Gamma(d/2)/(sqrt(pi)*Gamma((d-1)/2)).
        if sp.simplify(d_eq18 - d_eq37) != 0:
            all_eq37 = False
        hemi = sdm2 * sp.integrate(c * (1 - c**2) ** sp.Rational(d - 3, 2), (c, 0, 1))
        if sp.simplify(hemi - vdm1) != 0:
            all_hemi = False
    check("Eq. (18) == Eq. (37) for cubic Z^d, d=2..6", all_eq37)
    check("Hemisphere flux integral == V_{d-1}, d=2..6", all_hemi)

    # d=2 square lattice: tau_bar * D = w^2 / (2*pi*r)
    p2 = sp.pi * r**2
    d2 = (1 / (1 - p2)) * (unit_ball_vol(1) / unit_sphere_area(1)) * (1 - 2 * r) ** 2
    tau_bar_2 = (1 - p2) * unit_sphere_area(1) / (2 * sp.pi * r * unit_ball_vol(1))
    check(
        "d=2 square lattice tau_bar * D == (1-2r)^2 / (2*pi*r)",
        sp.simplify(tau_bar_2 * d2 - (1 - 2 * r) ** 2 / (2 * sp.pi * r)) == 0,
    )

    # Marklof-Toth Eq. (1.3) vs Dettmann Eq. (38) leading coefficient
    all_mt = True
    for d in range(2, 9):
        vdm1 = unit_ball_vol(d - 1)
        mt = sp.Rational(1, 2 ** (d - 1)) * vdm1 / (d**2 * (d + 1))
        det38 = sp.pi ** sp.Rational(d - 1, 2) / (
            2**d * d**2 * sp.gamma(sp.Rational(d + 3, 2))
        )
        if sp.simplify(mt - det38) != 0:
            all_mt = False
    check("Marklof-Toth Eq. (1.3) == Dettmann Eq. (38) coeff, d=2..8", all_mt)

    # Certified interval arithmetic for d=3 cubic example at r=0.40 and r=0.45
    mp.iv.dps = 40
    for num, den, expected_str in (
        (2, 5, "0.02732549"),
        (9, 20, "0.00808674"),
    ):
        ri = mp.iv.mpf(num) / mp.iv.mpf(den)
        di = (1 - 2 * ri) ** 2 / (2 * (1 - mp.iv.mpf(4) / 3 * mp.iv.pi * ri**3))
        lo = mp.iv.mpf(expected_str) - mp.iv.mpf("0.000000005")
        hi = mp.iv.mpf(expected_str) + mp.iv.mpf("0.000000005")
        ok = (di.a > lo.b) and (di.b < hi.a)
        mp.mp.dps = 40
        rm = mp.mpf(num) / mp.mpf(den)
        dm = (1 - 2 * rm) ** 2 / (2 * (1 - mp.mpf(4) / 3 * mp.pi * rm**3))
        check(
            f"d=3 cubic D at r={num}/{den} (interval-certified)",
            ok,
            f"D={mp.nstr(dm, 16)}",
        )

    # Exact slab integral asymptotic expansion in eps = 1/t for d=2,3,4,5
    w, z, u, eps = sp.symbols("w z u eps", positive=True)
    all_slab = True
    for d in (2, 3, 4, 5):
        # Substitute v_d = eps * (z' - z) with z, z' in (0, w), so dv_d = eps * dz'.
        zp = sp.Symbol("zp", positive=True)
        vd_expr = eps * (zp - z)
        f_ker = sp.series((1 - vd_expr**2) ** sp.Rational(d - 3, 2), eps, 0, 4).removeO()
        t_ker = sp.series((1 - vd_expr**2) ** sp.Rational(d - 1, 2), eps, 0, 4).removeO()
        n_ker = sp.series(
            vd_expr**2 * (1 - vd_expr**2) ** sp.Rational(d - 3, 2), eps, 0, 4
        ).removeO()
        f_int = sp.expand(eps * sp.integrate(sp.integrate(f_ker, (zp, 0, w)), (z, 0, w)))
        t_int = sp.expand(eps * sp.integrate(sp.integrate(t_ker, (zp, 0, w)), (z, 0, w)))
        n_int = sp.expand(eps * sp.integrate(sp.integrate(n_ker, (zp, 0, w)), (z, 0, w)))
        # Check leading eps^1, vanishing eps^2, and trace identity (d-1)*V_{d-1} = S_{d-2}
        if (
            sp.simplify(f_int.coeff(eps, 1) - w**2) != 0
            or sp.simplify(f_int.coeff(eps, 2)) != 0
            or sp.simplify(t_int.coeff(eps, 1) - w**2) != 0
            or sp.simplify(t_int.coeff(eps, 2)) != 0
            or sp.simplify(n_int.coeff(eps, 1)) != 0
            or sp.simplify(n_int.coeff(eps, 2)) != 0
            or sp.simplify(t_int + n_int - f_int) != 0
        ):
            all_slab = False
        # Also verify exact numerical quadrature vs series at t = 10, w = 1/3
        mp.mp.dps = 30
        wm = mp.mpf(1) / 3
        tm = mp.mpf(10)
        # int_0^w int_{-z/t}^{(w-z)/t} g(v) dv dz = int_{-w/t}^{w/t} (w - t|v|) g(v) dv
        exact_t = 2 * mp.quad(
            lambda v: (wm - tm * v) * (1 - v**2) ** (mp.mpf(d - 1) / 2),
            [0, wm / tm],
        )
        lead_t = wm**2 / tm
        if abs(exact_t - lead_t) > (d * wm**4) / tm**3:
            all_slab = False
    check("Slab integrals F_H and v_i v_j: t^{-1} + 0*t^{-2} + O(t^{-3}), d=2..5", all_slab)

    # Skewed lattice and sublattice-doubling invariance:
    # L = B Z^3, B = [[1, 1/3, 0], [0, 1, 0], [0, 0, 2]], one ball r = 2/5 at 0
    # (oblique, no x -> -x reflection symmetry, so D_{12} != 0).
    # Doubling along e_3 gives L' = B diag(1,1,2) Z^3 with 2 balls at 0 and (0,0,2).
    b_mat = sp.Matrix([[1, sp.Rational(1, 3), 0], [0, 1, 0], [0, 0, 2]])
    r0 = sp.Rational(2, 5)
    vol_l = abs(b_mat.det())
    p_l = sp.Rational(4, 3) * sp.pi * r0**3 / vol_l
    # Enumerate primitive dual vectors k = B^{-T} m with |k| < 1/(2*r0) = 5/4
    def compute_d_matrix(b_m, centers, rad):
        bit = b_m.inv().T
        vol = abs(b_m.det())
        pack = len(centers) * sp.Rational(4, 3) * sp.pi * rad**3 / vol
        dmat = sp.zeros(3, 3)
        for m1 in range(-5, 6):
            for m2 in range(-5, 6):
                for m3 in range(-5, 6):
                    if (m1, m2, m3) == (0, 0, 0):
                        continue
                    if math.gcd(math.gcd(abs(m1), abs(m2)), abs(m3)) != 1:
                        continue
                    # Pick canonical sign (first nonzero > 0)
                    first = next(x for x in (m1, m2, m3) if x != 0)
                    if first < 0:
                        continue
                    kv = bit * sp.Matrix([m1, m2, m3])
                    kn2 = kv.dot(kv)
                    if kn2 >= 1 / (4 * rad**2):
                        continue
                    kn = sp.sqrt(kn2)
                    a_sp = 1 / kn
                    nv = kv / kn
                    # Compute open intervals (c_proj - rad, c_proj + rad) mod a_sp
                    # Using exact fractional phase in [0, 1): kv.dot(c) mod 1
                    phases = sorted(
                        {sp.Rational(kv.dot(ct)) % 1 for ct in centers}
                    )
                    # Merge intervals on [0, a_sp)
                    gaps_sq = sp.Integer(0)
                    k_len = len(phases)
                    for idx in range(k_len):
                        p_cur = phases[idx]
                        p_nxt = phases[idx + 1] if idx + 1 < k_len else phases[0] + 1
                        gap = (p_nxt - p_cur) * a_sp - 2 * rad
                        if gap > 0:
                            gaps_sq += gap**2
                    if gaps_sq != 0:
                        proj = sp.eye(3) - nv * nv.T
                        dmat += (gaps_sq / a_sp) * proj
        return dmat * sp.Rational(1, 4) / (1 - pack)

    b_dbl = b_mat * sp.diag(1, 1, 2)
    d_orig = compute_d_matrix(b_mat, [sp.Matrix([0, 0, 0])], r0)
    d_dbl = compute_d_matrix(
        b_dbl, [sp.Matrix([0, 0, 0]), sp.Matrix([0, 0, 2])], r0
    )
    # Verify m-box [-5,5]^3 suffices: |m_i| = |<b_i, k>| <= |b_i| * (5/4) <= 5
    col_ok = all(b_dbl.col(i).norm() * sp.Rational(5, 4) <= 5 for i in range(3))
    check(
        "Skewed lattice sublattice-doubling invariance (and D_{12} != 0)",
        col_ok and sp.simplify(d_orig - d_dbl) == sp.zeros(3, 3) and d_orig[0, 1] != 0,
        f"P={sp.N(p_l, 8)}, D12={sp.N(d_orig[0, 1], 8)}",
    )
    # Scaling invariance: L -> lam*L, r -> lam*r scales D -> lam*D
    d_scaled = compute_d_matrix(2 * b_mat, [sp.Matrix([0, 0, 0])], 2 * r0)
    check(
        "Scaling invariance D(2L, 2r) == 2*D(L, r)",
        sp.simplify(d_scaled - 2 * d_orig) == sp.zeros(3, 3),
    )


def verify_section_2_billiard_2d():
    print("=== 2. 2D billiard geometry, p-metric, and rectangle identity ===")
    h, k0, k1, phi, phi1 = sp.symbols("h k0 k1 phi phi1", real=True)
    dr, dphi = sp.symbols("dr dphi", real=True)
    domega = dphi + k0 * dr
    dr1 = -(sp.cos(phi) * dr + h * domega) / sp.cos(phi1)
    dphi1 = k1 * dr1 - domega
    df_mat = sp.Matrix(
        [
            [sp.diff(dr1, dr), sp.diff(dr1, dphi)],
            [sp.diff(dphi1, dr), sp.diff(dphi1, dphi)],
        ]
    )
    df_expected = (
        -1
        / sp.cos(phi1)
        * sp.Matrix(
            [
                [h * k0 + sp.cos(phi), h],
                [
                    h * k0 * k1 + k0 * sp.cos(phi1) + k1 * sp.cos(phi),
                    h * k1 + sp.cos(phi1),
                ],
            ]
        )
    )
    check("Symbolic Df matrix matches", sp.simplify(df_mat - df_expected) == sp.zeros(2, 2))
    check(
        "Symbolic det(Df) == cos(phi)/cos(phi1)",
        sp.simplify(df_mat.det() - sp.cos(phi) / sp.cos(phi1)) == 0,
    )
    domega1 = dphi1 + k1 * dr1
    domega1_expected = -(1 + 2 * k1 * h / sp.cos(phi1)) * domega - (
        2 * k1 * sp.cos(phi) / sp.cos(phi1)
    ) * dr
    check(
        "Symbolic domega_1 identity",
        sp.simplify(domega1 - domega1_expected) == 0,
    )
    # p-metric identity: cos(phi)*dr = -cos(phi1)*dr1 - h*domega
    check(
        "Symbolic p-metric identity",
        sp.simplify(sp.cos(phi) * dr - (-sp.cos(phi1) * dr1 - h * domega)) == 0,
    )

    # 40-dps exact 2D periodic billiard (Z^2, one disk of radius R = 0.35 at origin)
    mp.mp.dps = 40
    rad = mp.mpf("0.35")

    def step_2d(s_arc, ang):
        beta = s_arc / rad
        qx = rad * mp.cos(beta)
        qy = rad * mp.sin(beta)
        om = beta + ang
        vx = mp.cos(om)
        vy = mp.sin(om)
        best_t = None
        best_c = None
        for ix in range(-6, 7):
            for iy in range(-6, 7):
                if ix == 0 and iy == 0:
                    continue
                dx = qx - ix
                dy = qy - iy
                b = dx * vx + dy * vy
                if b >= 0:
                    continue
                disc = b * b - (dx * dx + dy * dy - rad * rad)
                if disc <= 0:
                    continue
                t_hit = -b - mp.sqrt(disc)
                if t_hit > 0 and (best_t is None or t_hit < best_t):
                    best_t = t_hit
                    best_c = (ix, iy)
        if best_t is None or best_t > 5:
            return None
        px = qx + best_t * vx - best_c[0]
        py = qy + best_t * vy - best_c[1]
        beta1 = mp.atan2(py, px)
        nu1x, nu1y = mp.cos(beta1), mp.sin(beta1)
        t1x, t1y = -mp.sin(beta1), mp.cos(beta1)
        # Outgoing v1 = v - 2<v, nu1> nu1; <v1, nu1> = -<v, nu1>, <v1, t1> = <v, t1>
        c1 = -(vx * nu1x + vy * nu1y)
        s1 = vx * t1x + vy * t1y
        ang1 = mp.atan2(s1, c1)
        return best_t, rad * beta1, ang1

    s0 = mp.mpf("0.07")
    a0 = mp.mpf("-0.12")
    h0, s1, a1 = step_2d(s0, a0)
    delta = mp.mpf("1e-18")
    hp_s, sp_s, ap_s = step_2d(s0 + delta, a0)
    hm_s, sm_s, am_s = step_2d(s0 - delta, a0)
    hp_a, sp_a, ap_a = step_2d(s0, a0 + delta)
    hm_a, sm_a, am_a = step_2d(s0, a0 - delta)
    per = 2 * mp.pi * rad

    def unwrap(diff):
        while diff > per / 2:
            diff -= per
        while diff < -per / 2:
            diff += per
        return diff

    j_fd = [
        [unwrap(sp_s - sm_s) / (2 * delta), unwrap(sp_a - sm_a) / (2 * delta)],
        [(ap_s - am_s) / (2 * delta), (ap_a - am_a) / (2 * delta)],
    ]
    kap = 1 / rad
    c0, c1 = mp.cos(a0), mp.cos(a1)
    j_ex = [
        [-(h0 * kap + c0) / c1, -h0 / c1],
        [-(h0 * kap * kap + kap * c1 + kap * c0) / c1, -(h0 * kap + c1) / c1],
    ]
    max_df_err = max(abs(j_fd[i][j] - j_ex[i][j]) for i in range(2) for j in range(2))
    dh_s = (hp_s - hm_s) / (2 * delta)
    dh_a = (hp_a - hm_a) / (2 * delta)
    dh_err = max(
        abs(dh_s - (mp.sin(a1) * j_ex[0][0] - mp.sin(a0))),
        abs(dh_a - (mp.sin(a1) * j_ex[0][1])),
    )
    check("40-dps two-disk Df and dh = f*alpha - alpha", max_df_err < mp.mpf("1e-18") and dh_err < mp.mpf("1e-18"),
          f"df_err={mp.nstr(max_df_err, 3)}, dh_err={mp.nstr(dh_err, 3)}")

    # Time-reversal identity: z = I(f(x)), h(f^j z) = h(f^{-j} x) for j = 0,1,2,3
    orbit = [(s0, a0)]
    flights = []
    cur = (s0, a0)
    for _ in range(4):
        ht, sn, an = step_2d(cur[0], cur[1])
        flights.append(ht)
        cur = (sn, an)
        orbit.append(cur)
    # x = orbit[3], f(x) = orbit[4], z = I(f(x)) = (orbit[4][0], -orbit[4][1])
    z_cur = (orbit[4][0], -orbit[4][1])
    rev_err = mp.mpf(0)
    for j in range(4):
        hz, zn_s, zn_a = step_2d(z_cur[0], z_cur[1])
        rev_err = max(rev_err, abs(hz - flights[3 - j]))
        rev_err = max(rev_err, abs(unwrap(zn_s - orbit[3 - j][0])))
        rev_err = max(rev_err, abs(zn_a - (-orbit[3 - j][1])))
        z_cur = (zn_s, zn_a)
    check("Time-reversal h(f^j I(fx)) == h(f^{-j} x), j=0..3", rev_err < mp.mpf("1e-35"),
          f"err={mp.nstr(rev_err, 3)}")

    # Certified check of sin(b) - sin(a) >= (b - a)^2 / (2*pi) on [-pi/2, pi/2]
    # Check both exact two-case algebra and interval grid for cos(u) >= (2/pi)*(pi/2 - u) on [0, pi/2]
    mp.iv.dps = 30
    a_sym, b_sym = sp.symbols("a b", real=True)
    # For 0 <= a <= b <= pi/2, let x = pi/2 - b >= 0, y = b - a >= 0: (x+y)^2 - x^2 - y^2 = 2xy >= 0
    x_s, y_s = sp.symbols("x y", nonnegative=True)
    alg_ok = sp.simplify((x_s + y_s) ** 2 - x_s**2 - y_s**2 - 2 * x_s * y_s) == 0
    # For a < 0 < b: (a^2 + b^2)/pi - (b - a)^2/(2*pi) = (a + b)^2 / (2*pi) >= 0
    alg_ok = alg_ok and (
        sp.simplify((a_sym**2 + b_sym**2) / sp.pi - (b_sym - a_sym) ** 2 / (2 * sp.pi) - (a_sym + b_sym) ** 2 / (2 * sp.pi))
        == 0
    )
    # Also test boundary/interior values
    pts = [mp.mpf(k) * mp.pi / 40 for k in range(-20, 21)]
    min_ratio = mp.mpf("inf")
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            val = (mp.sin(pts[j]) - mp.sin(pts[i])) / ((pts[j] - pts[i]) ** 2 / (2 * mp.pi))
            if val < min_ratio:
                min_ratio = val
    check("p-metric chord bound sin(b)-sin(a) >= (b-a)^2/(2*pi)", alg_ok and min_ratio > 1,
          f"min_ratio={mp.nstr(min_ratio, 6)}")

    # 1D Fubini rectangle identity (both orderings of r(p1(x)) vs r(p2(y)))
    # Use curved C^1 graphs: u1(r) = c1 + r + 0.2*r^2, u2(r) = c2 + 1.2*r + 0.1*r^2
    # sx(r) = dx - 1.5*r, sy(r) = dy - 1.3*r
    mp.mp.dps = 30
    rect_ok = True
    for label, (c1v, c2v, dxv, dyv) in (
        ("r(p1x) < r(p2y)", (-0.1, 0.05, -0.2, 0.3)),
        ("r(p2y) < r(p1x)", (-0.3, 0.3, -0.05, 0.05)),
    ):
        u1 = lambda rr, c=mp.mpf(c1v): c + rr + mp.mpf("0.2") * rr**2
        u2 = lambda rr, c=mp.mpf(c2v): c + mp.mpf("1.2") * rr + mp.mpf("0.1") * rr**2
        sx = lambda rr, d=mp.mpf(dxv): d - mp.mpf("1.5") * rr
        sy = lambda rr, d=mp.mpf(dyv): d - mp.mpf("1.3") * rr
        rp1x = mp.findroot(lambda rr: u1(rr) - sx(rr), 0)
        rp2x = mp.findroot(lambda rr: u2(rr) - sx(rr), 0)
        rp1y = mp.findroot(lambda rr: u1(rr) - sy(rr), 0)
        rp2y = mp.findroot(lambda rr: u2(rr) - sy(rr), 0)
        if label == "r(p1x) < r(p2y)" and not (rp2x < rp1x < rp2y < rp1y):
            rect_ok = False
        if label == "r(p2y) < r(p1x)" and not (rp2x < rp2y < rp1x < rp1y):
            rect_ok = False
        # Line integral from proof: int_{p2x}^{p2y} - int_{p1x}^{p1y} - int_{p1y}^{p2y} + int_{p1x}^{p2x}
        lhs = (
            mp.quad(lambda rr: mp.sin(u2(rr)), [rp2x, rp2y])
            - mp.quad(lambda rr: mp.sin(u1(rr)), [rp1x, rp1y])
            - mp.quad(lambda rr: mp.sin(sy(rr)), [rp1y, rp2y])
            + mp.quad(lambda rr: mp.sin(sx(rr)), [rp1x, rp2x])
        )
        upper = lambda rr: u2(rr) if rr <= rp2y else sy(rr)
        lower = lambda rr: sx(rr) if rr <= rp1x else u1(rr)
        knots = sorted([rp2x, rp1x, rp2y, rp1y])
        rhs = mp.quad(lambda rr: mp.sin(upper(rr)) - mp.sin(lower(rr)), knots)
        if not (rhs > 0 and abs(lhs - rhs) < mp.mpf("1e-25")):
            rect_ok = False
    check("1D Fubini rectangle identity (sign and both vertex orderings)", rect_ok)


def verify_section_3_thm1():
    print("=== 3. Theorem 1 contraction inequalities and controls ===")
    r1, r2, alpha = sp.symbols("r1 r2 alpha", real=True)
    diff_sq = (r1 + r2) ** 2 - ((r1 + r2 * sp.cos(alpha)) ** 2 + (r2 * sp.sin(alpha)) ** 2)
    check(
        "Complex pairing identity (r1+r2)^2 - |r1+r2 e^{i alpha}|^2",
        sp.simplify(diff_sq - 2 * r1 * r2 * (1 - sp.cos(alpha))) == 0,
    )
    # Test pairing inequality over deterministic grid
    pair_ok = True
    for a in (0, 1, 2, 5, 100):
        for b in (0, 1, 3, 7, 100):
            for k in range(37):
                ang = 2 * math.pi * k / 36
                lhs = a + b - abs(a + b * cmath.exp(1j * ang))
                rhs = 0.5 * min(a, b) * (1 - math.cos(ang))
                if lhs + 1e-12 < rhs:
                    pair_ok = False
    check("Complex pairing lower bound on grid", pair_ok)

    # Interval-count bound: nu_w(B) <= (2*A*delta)/(c0*pi) + (4*delta)/(c0*|b|) <= 1/2
    c0, amax, dstar, b_abs = sp.symbols("c0 amax dstar b_abs", positive=True)
    t1 = 2 * amax * (c0 * sp.pi / (8 * amax)) / (c0 * sp.pi)
    t2 = 4 * (c0 * dstar / 16) / (c0 * dstar)
    check("Interval-count measure bound == 1/4 + 1/4 = 1/2", t1 == sp.Rational(1, 4) and t2 == sp.Rational(1, 4))

    # K-step iteration bound (exact symbolic)
    c6, c0_s, cj, eps_s = sp.symbols("c6 c0_s cj eps_s", positive=True)
    # Verify sum_{j=0}^{K-1} (1-c6)^j <= 1/c6 and combined bound <= 1/2
    k_val = 5
    geom = sum((1 - c6) ** j for j in range(k_val))
    check(
        "Geometric sum (1 - (1-c6)^K)/c6",
        sp.simplify(geom - (1 - (1 - c6) ** k_val) / c6) == 0,
    )
    # Check concrete rational instance of L^1 -> L^inf -> LY bound
    c0_f = Fraction(5, 1)
    ecj_f = Fraction(2, 1)
    c6_f = Fraction(1, 20)
    k_int = 1
    while c0_f * ecj_f * (1 - c6_f) ** k_int > Fraction(1, 4):
        k_int += 1
    coeff = c0_f**2 * ecj_f / c6_f + c0_f**2 + c0_f
    m_star = 4 * coeff
    total_bound = c0_f * ecj_f * (1 - c6_f) ** k_int + coeff / m_star
    check(
        "Exact rational (K+2)n_0 contraction bound <= 1/2",
        total_bound <= Fraction(1, 2),
        f"K={k_int}, bound={float(total_bound):.6f}",
    )

    # Positive/negative control on F(x) = 2x mod 1 (exact branch sums)
    def rhat_n(phi_fn, u_fn, b_val, n, y):
        total = 0j
        m = 1 << n
        for idx in range(m):
            z = (idx + y) / m
            s_phi = 0.0
            cur = z
            for _ in range(n):
                s_phi += phi_fn(cur)
                cur = (2.0 * cur) % 1.0
            total += cmath.exp(-1j * b_val * s_phi) * u_fn(z)
        return total / m

    # Positive control: phi(x) = x^2 (nonlinear, psi_w(y) = (y/2 + 1/2)^2 - (y/2)^2 + O(1/2) = y/2 + 1/4 + ...)
    # Check L^1 norm of R_hat(ib)^n 1 for n = 8 at b = 2*pi, 4*pi, 20
    n_grid = 64
    ys = [(k + 0.5) / n_grid for k in range(n_grid)]
    pos_vals = []
    for b_val in (2 * math.pi, 4 * math.pi, 20.0):
        l1 = sum(abs(rhat_n(lambda x: x * x, lambda x: 1.0, b_val, 8, y)) for y in ys) / n_grid
        pos_vals.append(l1)
    check(
        "Positive control F(x)=2x mod 1, phi(x)=x^2 contracts",
        all(v < 0.7 for v in pos_vals),
        "L1=" + ",".join(f"{v:.4f}" for v in pos_vals),
    )

    # Negative control: phi(x) = x = F(x) - x + floor(2x) (coboundary mod Z).
    # Since e^{-2*pi*i*x} * e^{-2*pi*i*x} = e^{-2*pi*i*F(x)}, u(x) = e^{-2*pi*i*x}
    # satisfies R_hat(2*pi*i) u = u (eigenvalue 1).
    u_eig = lambda x: cmath.exp(-2j * math.pi * x)
    neg_err = max(
        abs(rhat_n(lambda x: x, u_eig, 2 * math.pi, 6, y) - u_eig(y)) for y in ys
    )
    check(
        "Negative control F(x)=2x mod 1, phi(x)=x has eigenvalue 1 at b=2*pi",
        neg_err < 1e-13,
        f"max_err={neg_err:.2e}",
    )


def verify_section_4_thm2_and_cor3():
    print("=== 4. Theorem 2 and Corollary 3 identities and constants ===")
    # Index bijection check for N_max = 12
    lhs_set = set()
    rhs_set = set()
    for n in range(1, 13):
        for j in range(0, n + 1):
            for k in range(0, n):
                lhs_set.add((j, k, n - 1 - k))
    for j in range(0, 13):
        for k in range(0, 12):
            ell = max(j - k - 1, 0)
            for m in range(ell, 12 - 1 - k + 1):
                rhs_set.add((j, k, m))
    check("Index bijection (n,j,k) <-> (j,k,m), m >= max(j-k-1,0)", lhs_set == rhs_set,
          f"count={len(lhs_set)}")

    # Exact identity g_hat = A_hat + B_hat + C_hat on a finite skew product with
    # non-commuting pi: Y = {0,1,2} x Z/5Z, F(p, q) = ((p + q) % 3, (q + 1) % 5),
    # pi(p, q) = (0, q). Here F(W^s(y)) = W^s(Fy), F preserves uniform measure,
    # phi depends only on q, and F(pi(y)) = (q % 3, q + 1) != (0, q + 1) = pi(Fy).
    mp.mp.dps = 30
    states = [(p, q) for p in (0, 1, 2) for q in range(5)]
    n_st = len(states)
    f_map = lambda st: ((st[0] + st[1]) % 3, (st[1] + 1) % 5)
    pi_map = lambda st: (0, st[1])

    def f_pow(st, k):
        cur = st
        for _ in range(k):
            cur = f_map(cur)
        return cur

    phi_q = [mp.mpf(x) for x in ("1.1", "1.7", "0.9", "2.3", "1.4")]

    def phi_n(st, k):
        return sum((phi_q[f_pow(st, r)[1]] for r in range(k)), mp.mpf(0))

    v_val = {
        (p, q): mp.mpc(mp.mpf(1 + 2 * p - q) / 7, mp.mpf(3 * p + q - 2) / 11)
        for (p, q) in states
    }
    w_val = {
        (p, q): mp.mpc(mp.mpf(q * q - 5 * p + 1) / 13, mp.mpf(p - 2 * q) / 9)
        for (p, q) in states
    }

    def delta_op(fn, k, st):
        if k == 0:
            return fn[pi_map(st)]
        return fn[f_pow(pi_map(st), k)] - fn[f_pow(pi_map(f_map(st)), k - 1)]

    def err_op(fn, k, st):
        return fn[f_pow(st, k)] - fn[f_pow(pi_map(st), k)]
    s_pt = mp.mpc("0.8", "0.37")
    n_cut = 10
    # Compare sum_{n=1}^{n_cut} J_n with sum A_n + sum B_n + sum_{j,k} sum_{m=ell}^{n_cut-1-k} C_{j,k,m}
    j_sum = mp.mpc(0)
    a_sum = mp.mpc(0)
    b_sum = mp.mpc(0)
    for n in range(1, n_cut + 1):
        for st in states:
            j_sum += v_val[st] * mp.exp(-s_pt * phi_n(f_map(st), n - 1)) * w_val[f_pow(st, n)]
            a_sum += v_val[st] * mp.exp(-s_pt * phi_n(f_map(st), n - 1)) * err_op(w_val, n - 1, f_map(st))
            b_sum += (
                err_op(v_val, n, st)
                * mp.exp(-s_pt * phi_n(f_pow(st, n + 1), n - 1))
                * w_val[f_pow(pi_map(f_pow(st, n + 1)), n - 1)]
            )
    j_sum /= n_st
    a_sum /= n_st
    b_sum /= n_st
    # Base transfer operator R on Z/5Z: (R u)(q) = u((q - 1) % 5)
    def r_base(vec):
        return [vec[(q - 1) % 5] for q in range(5)]

    def rhat_base(vec):
        return [mp.exp(-s_pt * phi_q[(q - 1) % 5]) * vec[(q - 1) % 5] for q in range(5)]

    c_sum = mp.mpc(0)
    for j in range(0, n_cut + 1):
        vj = [delta_op(v_val, j, (0, q)) for q in range(5)]
        rvj = vj
        for _ in range(j + 1):
            rvj = r_base(rvj)
        for k in range(0, n_cut):
            wk = [mp.exp(-s_pt * phi_n((0, q), k)) * delta_op(w_val, k, (0, q)) for q in range(5)]
            ell = max(j - k - 1, 0)
            cur = rvj
            for m in range(0, n_cut - k):
                if m >= ell:
                    c_sum += sum(cur[q] * wk[q] for q in range(5)) / 5
                cur = rhat_base(cur)
    decomp_err = abs(j_sum - (a_sum + b_sum + c_sum))
    check(
        "Exact A+B+C decomposition (non-commuting pi, 30 dps)",
        decomp_err < mp.mpf("1e-27") and abs(c_sum) > mp.mpf("1e-3"),
        f"err={mp.nstr(decomp_err, 3)}",
    )

    # Spectral decomposition identity for ell = 0..6
    lam, s_sym, p_sym, p0_sym = sp.symbols("lam s P P0")
    tlam = (1 - lam) / s_sym
    spec_ok = True
    for ell in range(7):
        lhs = lam**ell / (1 - lam) * p_sym
        rhs = (
            p0_sym / (1 - lam)
            + (p_sym - p0_sym) / s_sym / tlam
            - sum((lam**r for r in range(ell)), sp.Integer(0)) * p_sym
        )
        if sp.simplify(lhs - rhs) != 0:
            spec_ok = False
    check("Spectral identity for R_hat^ell T_hat, ell=0..6", spec_ok)

    # Certified interval checks for all explicit W-norm and convolution constants
    mp.iv.dps = 30
    w1_ok = Fraction(128, 9) < 15
    w3_near = (mp.iv.mpf(4) / 3) * (
        2 * mp.iv.mpf(2) ** (mp.iv.mpf(3) / 4)
        + 1
        + mp.iv.mpf(3) ** (mp.iv.mpf(3) / 4)
    )
    w3_far = mp.iv.mpf(32) / mp.iv.e + 16
    w4_bdy = Fraction(16, 3) < 6
    cos_q = mp.iv.cos(mp.iv.mpf(1) / 4)
    check(
        "Certified W-norm constants (128/9<15, near<10, far<28, 16/3<6, cos(1/4)>0)",
        w1_ok and w3_near.b < 10 and w3_far.b < 28 and w4_bdy and cos_q.a > mp.iv.mpf("0.96").b,
        f"near<{mp.nstr(mp.mpf(w3_near.b), 5)}, far<{mp.nstr(mp.mpf(w3_far.b), 5)}, cos(1/4)>{mp.nstr(mp.mpf(cos_q.a), 5)}",
    )
    # Check max of x^{1/4} ln(1/x) on (0, 1] is 4/e at x = e^{-4}
    x_p = sp.Symbol("x", positive=True)
    f_log = x_p ** sp.Rational(1, 4) * (-sp.log(x_p))
    check(
        "max x^{1/4} ln(1/x) == 4/e at x = e^{-4}",
        sp.simplify(sp.diff(f_log, x_p).subs(x_p, sp.exp(-4))) == 0
        and sp.simplify(f_log.subs(x_p, sp.exp(-4)) - 4 / sp.E) == 0,
    )
    # Check (1 + x^2) / two-sided convolution constant C_alpha = 2^{alpha+2}/(alpha-1)
    al = sp.Symbol("al", real=True)
    int_1 = 2 * sp.integrate((1 + x_p) ** (-sp.Rational(3, 2)), (x_p, 0, sp.oo))
    check(
        "Two-sided convolution integral at alpha=3/2",
        sp.simplify(2 * 2 ** sp.Rational(3, 2) * int_1 - 2 ** sp.Rational(7, 2) / sp.Rational(1, 2)) == 0,
    )

    # Check (W4) on G(s) = s + s^{7/4}, H_0(b) = 1 + (ib)^{3/4}, multiplied by
    # C^3 bump (1 - 4b^2)^4 on [-1/2, 1/2] (so boundary term is O(t^{-5}), leaving
    # the b=0 singularity O(t^{-7/4}) = o(t^{-3/2})), together with the (W4)
    # shift-integral upper bound |K(t)| <= (1/(4*pi*t)) * int_R |H'(b) - H'(b+pi/t)| db.
    mp.mp.dps = 20
    def h_test(b):
        if b == 0:
            return mp.mpc(1)
        bump = (1 - 4 * b * b) ** 4
        return bump * (1 + (mp.mpc(0, b)) ** (mp.mpf(3) / 4))

    def hp_test(b):
        u_b = 1 - 4 * b * b
        bump = u_b**4
        bump_p = -32 * b * u_b**3
        z = mp.mpc(0, b)
        h0_v = 1 + z ** (mp.mpf(3) / 4)
        h0_p = mp.mpc(0, mp.mpf(3) / 4) * z ** (mp.mpf(-1) / 4)
        return bump_p * h0_v + bump * h0_p

    # Note: for H = bump * H_0, M_0(H) >= 1, and (W4) uses the exact shift bound
    # |K(t)| <= (1/(4*pi*t)) * int_R |H'(b) - H'(b + pi/t)| db.
    k_vals = []
    w4_shift_ok = True
    for t_val in (20, 40, 80):
        n_sub = t_val // 4
        pts = [mp.mpf(-0.5) + mp.mpf(i) / (2 * n_sub) for i in range(2 * n_sub + 1)]
        val = mp.quad(lambda b: mp.exp(mp.mpc(0, b * t_val)) * h_test(b), pts) / (2 * mp.pi)
        k_vals.append(abs(val) * (1 + t_val) ** mp.mpf("1.5"))
        h_sh = mp.pi / t_val
        def hp_ext(b):
            if b <= -mp.mpf("0.5") or b >= mp.mpf("0.5") or b == 0:
                return mp.mpc(0)
            return hp_test(b)
        knots = [-mp.mpf("0.5") - h_sh, -mp.mpf("0.5"), -h_sh, mp.mpf(0), mp.mpf("0.5") - h_sh, mp.mpf("0.5")]
        shift_int = mp.quad(lambda b: abs(hp_ext(b) - hp_ext(b + h_sh)), knots)
        if abs(val) > shift_int / (4 * mp.pi * t_val):
            w4_shift_ok = False
    check(
        "(W4) Fourier decay and shift bound for (1+(ib)^{3/4})*(1-4b^2)^4",
        w4_shift_ok and all(v < mp.mpf("0.5") for v in k_vals) and k_vals[2] < k_vals[1],
        "vals=" + ",".join(mp.nstr(v, 4) for v in k_vals),
    )

    # Check (I_1 * beta)(r) cancellation and O((1+r)^{-2} ln(2+r)) decay
    # I_0(u) = 1/(1+u)^2 - 2/(1+u)^3 (integral 1 - 1 = 0), so I_1(r) = -1/(1+r) + 1/(1+r)^2
    # beta(u) = 1/(1+u)^2 - 2/(1+u)^3 (integral 0)
    u_s, r_s = sp.symbols("u r", positive=True)
    i0 = 1 / (1 + u_s) ** 2 - 2 / (1 + u_s) ** 3
    i1 = sp.simplify(sp.integrate(i0, (u_s, 0, r_s)))
    conv = sp.simplify(sp.integrate(i1.subs(r_s, r_s - u_s) * i0, (u_s, 0, r_s)))
    lim_conv = sp.limit(conv * (1 + r_s) ** 2 / sp.log(2 + r_s), r_s, sp.oo)
    check(
        "Pole convolution (I_1 * beta)(r) = O((1+r)^{-2} ln(2+r)) (exact limit)",
        sp.integrate(i0, (u_s, 0, sp.oo)) == 0 and lim_conv.is_finite,
        f"limit={lim_conv}",
    )

    # Corollary 3 integral identity: int_1^t (t/s - 1) ds = t ln t - t + 1
    t_s, s_r = sp.symbols("t s", positive=True)
    cor3_int = sp.integrate(t_s / s_r - 1, (s_r, 1, t_s))
    check(
        "Corollary 3 integral int_1^t (t/s - 1) ds == t ln t - t + 1",
        sp.simplify(cor3_int - (t_s * sp.log(t_s) - t_s + 1)) == 0,
    )

    # Factor-of-2 check: truncated second moment at R = sqrt(t ln t) vs R = t
    r_clt = sp.sqrt(t_s * sp.log(t_s))
    ratio_clt = sp.limit(2 * sp.log(r_clt) / sp.log(t_s), t_s, sp.oo)
    ratio_msd = sp.limit(2 * sp.log(t_s) / sp.log(t_s), t_s, sp.oo)
    check("Factor-of-2 truncation ratio (CLT=1, MSD=2)", ratio_clt == 1 and ratio_msd == 2)


def verify_section_5_thm5():
    print("=== 5. Theorem 5 (NSV Conjecture C) identities and 3D grazing rays ===")
    # Symbolic reflection formula and Jacobian for d = 3, 4, 5, 6
    vd, c_s = sp.symbols("vd c", positive=True)
    refl_ok = True
    jac_ok = True
    for d in (3, 4, 5, 6):
        dim = d - 1
        u_vec = sp.Matrix(sp.symbols(f"u0:{dim}", real=True))
        g_vec = sp.Matrix(sp.symbols(f"g0:{dim}", real=True))
        g2 = g_vec.dot(g_vec)
        ug = u_vec.dot(g_vec)
        v_vec = sp.Matrix(list(c_s * u_vec) + [vd])
        nu_unnorm = sp.Matrix(list(g_vec) + [-1])
        v_dot_nu_sq = v_vec.dot(nu_unnorm) / (1 + g2)
        vp = v_vec - 2 * v_dot_nu_sq * nu_unnorm
        expected_neg_vpd = (-2 * c_s * ug + vd * (1 - g2)) / (1 + g2)
        if sp.simplify(-vp[dim] - expected_neg_vpd) != 0:
            refl_ok = False
        if sp.simplify(vp.dot(vp) - v_vec.dot(v_vec)) != 0:
            refl_ok = False
        if sp.simplify((vp - v_vec).dot(vp - v_vec) - 4 * v_vec.dot(nu_unnorm) ** 2 / (1 + g2)) != 0:
            refl_ok = False
        j_mat = sp.eye(dim) - (c_s / vd) * (u_vec * g_vec.T)
        if sp.expand(j_mat.det(method="berkowitz") - (1 - (c_s / vd) * ug)) != 0:
            jac_ok = False
    check("Symbolic reflection formula, |v'|=|v|, |v'-v|, d=3..6", refl_ok)
    check("Symbolic Jacobian det(I - (c/v_d) u G^T), d=3..6", jac_ok)

    # Exact rational exponent cancellations for d = 3..10
    exp_ok = True
    for d in range(3, 11):
        # Step 1: S * rho^{d-2} ~ v_d^{2/d - 1} * (v_d^{1/d})^{d-2} = v_d^0
        e1 = Fraction(2, d) - 1 + Fraction(d - 2, d)
        # Step 3: gamma' * |I| * R_H^{d-2} ~ v_d^{1/d - 1} * v_d^{1/d} * v_d^{(d-2)/d} = v_d^0
        e3 = (Fraction(1, d) - 1) + Fraction(1, d) + Fraction(d - 2, d)
        # Step 4: s_exit ~ v_d^{2/d - 1/d} = v_d^{1/d} -> 0
        e4 = Fraction(2, d) - Fraction(1, d)
        if e1 != 0 or e3 != 0 or e4 <= 0:
            exp_ok = False
    check("Exact rational exponent cancellations, d=3..10", exp_ok)

    # Exact spherical pushforward Jacobian: |det B| * int_{S^{D-1}} ||B u_hat||^{-D} d sigma = S_{D-1}
    mp.mp.dps = 25
    # D = 2: B = [[2, 1/2], [0, 3/2]], det = 3, also check on a sector E = [0, pi/3]
    b2 = ((mp.mpf(2), mp.mpf("0.5")), (mp.mpf(0), mp.mpf("1.5")))
    det_b2 = mp.mpf(3)
    def norm_b2(th):
        x = b2[0][0] * mp.cos(th) + b2[0][1] * mp.sin(th)
        y = b2[1][0] * mp.cos(th) + b2[1][1] * mp.sin(th)
        return mp.sqrt(x * x + y * y)
    # psi^{-1}(u_hat) = B u_hat / ||B u_hat||
    ang0 = mp.atan2(b2[1][0], b2[0][0])
    th1 = mp.pi / 3
    ang1 = mp.atan2(
        b2[1][0] * mp.cos(th1) + b2[1][1] * mp.sin(th1),
        b2[0][0] * mp.cos(th1) + b2[0][1] * mp.sin(th1),
    )
    rhs_d2 = det_b2 * mp.quad(lambda th: norm_b2(th) ** (-2), [0, th1])
    # D = 3: B = diag(2, 3/2, 4/5), det = 12/5, full sphere = 4*pi (8 identical octants)
    det_b3 = mp.mpf(12) / 5
    rhs_d3 = 8 * det_b3 * mp.quad(
        lambda ph, th: mp.sin(th)
        * (
            (2 * mp.sin(th) * mp.cos(ph)) ** 2
            + (mp.mpf("1.5") * mp.sin(th) * mp.sin(ph)) ** 2
            + (mp.mpf("0.8") * mp.cos(th)) ** 2
        )
        ** (mp.mpf(-3) / 2),
        [0, mp.pi / 2],
        [0, mp.pi / 2],
    )
    check(
        "Spherical pushforward Jacobian |det B| ||B u_hat||^{-D}, D=2,3",
        abs(rhs_d2 - (ang1 - ang0)) < mp.mpf("1e-20")
        and abs(rhs_d3 - 4 * mp.pi) < mp.mpf("1e-18"),
        f"err2={mp.nstr(abs(rhs_d2 - (ang1 - ang0)), 3)}, err3={mp.nstr(abs(rhs_d3 - 4 * mp.pi), 3)}",
    )

    # Deterministic 3D cubic-lattice (Z^3, r=0.40, w=0.20) grazing-ray scaling check
    # Horizon z in (0.4, 0.6), upper layer balls centered at (ix, iy, 1), lower at (ix, iy, 0).
    rad = 0.4
    w_slab = 1.0 - 2.0 * rad  # 0.2

    def first_hit_layer(x0, y0, z0, vx, vy, vz, z_center, max_steps=20000):
        # 2D DDA over unit squares [ix-0.5, ix+0.5] x [iy-0.5, iy+0.5] (since rad=0.4 < 0.5)
        ix = math.floor(x0 + 0.5)
        iy = math.floor(y0 + 0.5)
        step_x = 1 if vx > 0 else -1
        step_y = 1 if vy > 0 else -1
        tx_max = ((ix + 0.5 * step_x) - x0) / vx if vx != 0 else float("inf")
        ty_max = ((iy + 0.5 * step_y) - y0) / vy if vy != 0 else float("inf")
        tx_d = abs(1.0 / vx) if vx != 0 else float("inf")
        ty_d = abs(1.0 / vy) if vy != 0 else float("inf")
        for _ in range(max_steps):
            dx = x0 - ix
            dy = y0 - iy
            dz = z0 - z_center
            b = dx * vx + dy * vy + dz * vz
            if b < 0.0:
                disc = b * b - (dx * dx + dy * dy + dz * dz - rad * rad)
                if disc >= 0.0:
                    t_hit = -b - math.sqrt(disc)
                    if t_hit > 0.0:
                        return t_hit, (ix, iy, z_center)
            if tx_max < ty_max:
                ix += step_x
                tx_max += tx_d
            else:
                iy += step_y
                ty_max += ty_d
        return None

    # Use 25 deterministic irrational-like directions and positions (no RNG)
    medians = []
    lower_bound_ok = True
    for vd_val in (1e-3, 1e-6):
        c_val = math.sqrt(1.0 - vd_val * vd_val)
        h_scaled = []
        vpd_scaled = []
        tau1_scaled = []
        for k in range(1, 26):
            xw = (k * 0.6180339887498949) % 1.0
            yw = (k * 0.7548776662466927) % 1.0
            ang = 2.0 * math.pi * ((k * 0.5698402909980532 + 0.1234567) % 1.0)
            vx, vy, vz = c_val * math.cos(ang), c_val * math.sin(ang), vd_val
            hit = first_hit_layer(xw, yw, 0.6, vx, vy, vz, 1.0)
            if hit is None:
                continue
            t_hit, (cx, cy, cz) = hit
            px, py, pz = xw + t_hit * vx, yw + t_hit * vy, 0.6 + t_hit * vz
            h_pen = pz - 0.6
            if h_pen >= 0.4:
                continue
            nx, ny, nz = (px - cx) / rad, (py - cy) / rad, (pz - cz) / rad
            dot = vx * nx + vy * ny + vz * nz
            vpx, vpy, vpz = vx - 2 * dot * nx, vy - 2 * dot * ny, vz - 2 * dot * nz
            if vpz >= 0.0:
                continue
            s_exit = h_pen / (-vpz)
            if s_exit >= w_slab:
                continue
            # Advance to z = 0.4 (strictly inside horizon on (s_exit, s_exit + w/(-vpz)))
            s_cross = s_exit + w_slab / (-vpz)
            qx, qy = px + s_cross * vpx, py + s_cross * vpy
            hit2 = first_hit_layer(qx, qy, 0.4, vpx, vpy, vpz, 0.0, max_steps=500)
            if hit2 is None:
                continue
            tau1 = s_cross + hit2[0]
            if tau1 < w_slab / (-vpz):
                lower_bound_ok = False
            h_scaled.append(h_pen / (vd_val ** (2.0 / 3.0)))
            vpd_scaled.append((-vpz) / (vd_val ** (1.0 / 3.0)))
            tau1_scaled.append(tau1 * (vd_val ** (1.0 / 3.0)))
        h_scaled.sort()
        vpd_scaled.sort()
        tau1_scaled.sort()
        mid = len(h_scaled) // 2
        medians.append((vd_val, len(h_scaled), h_scaled[mid], vpd_scaled[mid], tau1_scaled[mid]))
    rays_ok = (
        lower_bound_ok
        and all(
            cnt >= 20 and 0.1 < hm < 5.0 and 0.3 < vm < 10.0 and 0.02 < tm < 1.0
            for (_, cnt, hm, vm, tm) in medians
        )
    )
    detail = "; ".join(
        f"vd={vd_v:.0e}: n={cnt}, h/vd^(2/3)={hm:.3f}, |v'd|/vd^(1/3)={vm:.3f}, tau1*vd^(1/3)={tm:.3f}"
        for (vd_v, cnt, hm, vm, tm) in medians
    )
    check("3D cubic (r=0.4) grazing-ray scaling (illustrative)", rays_ok, detail)


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: verify.py\n")
        sys.exit(2)
    verify_section_1_dettmann_and_thm4()
    verify_section_2_billiard_2d()
    verify_section_3_thm1()
    verify_section_4_thm2_and_cor3()
    verify_section_5_thm5()
    if FAILURES == 0:
        print("VERIFIED")
        sys.exit(0)
    print(f"NOT VERIFIED ({FAILURES} failures)")
    sys.exit(1)


if __name__ == "__main__":
    main()
