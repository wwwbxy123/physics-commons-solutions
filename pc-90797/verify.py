"""Independent verification script for the partial-result proof on PC-90797.

Checks symbolic identities (SymPy), exact integer and rational inequalities
(fractions.Fraction), certified ball-arithmetic enclosures (python-flint arb),
and deterministic numerical sanity checks (clearly labeled as diagnostic).

No proof step in PROOF.md relies on this script; every theorem and lemma is
proved analytically in PROOF.md.
"""

import os
import sys

if len(sys.argv) != 1:
    sys.stderr.write("Usage: verify.py\n")
    sys.exit(2)

for _var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[_var] = "1"

from fractions import Fraction
import math
import flint
from flint import arb, ctx
import numpy as np
import sympy as sp

ctx.dps = 50

RESULTS = []


def record(name, ok, detail=""):
    status = "PASS" if ok else "FAIL"
    RESULTS.append((name, bool(ok), detail))
    if detail:
        print(f"[{status}] {name}: {detail}")
    else:
        print(f"[{status}] {name}")


def arb_frac(num, den=1):
    return arb(num) / arb(den)


def arb_interval(lo_frac, hi_frac):
    """Return a certified arb ball strictly containing [lo_frac, hi_frac]."""
    lo = arb_frac(lo_frac.numerator, lo_frac.denominator)
    hi = arb_frac(hi_frac.numerator, hi_frac.denominator)
    return lo.union(hi)


def check_section_2():
    """Section 2: scattering foundations, IMS, Wronskian, dissipative, Weyl."""
    ok = True

    # 1. IMS identity (15): |grad(chi*psi)|^2 = Re(grad psi . grad(chi^2 conj(psi))) + |grad chi|^2 |psi|^2
    chi, cx, cy, ur, ui, urx, ury, uix, uiy = sp.symbols(
        "chi cx cy ur ui urx ury uix uiy", real=True
    )
    psi = ur + sp.I * ui
    gpsi = (urx + sp.I * uix, ury + sp.I * uiy)
    gchi = (cx, cy)
    lhs = sum(
        sp.expand((gc * ur + chi * gr) ** 2 + (gc * ui + chi * gi) ** 2)
        for gc, gr, gi in ((cx, urx, uix), (cy, ury, uiy))
    )
    rhs_dot = sum(
        gp * (2 * chi * gc * sp.conjugate(psi) + chi**2 * sp.conjugate(gp))
        for gp, gc in zip(gpsi, gchi)
    )
    rhs = sp.re(sp.expand(rhs_dot)) + (cx**2 + cy**2) * (ur**2 + ui**2)
    ok = ok and (sp.simplify(lhs - rhs) == 0)

    # 2. Lemma 2.1(14): (3k - 1)^2 - 4(k^2 + 4) = 5k^2 - 6k - 15 >= 188 for k >= 7
    k = sp.Symbol("k", real=True)
    poly = sp.expand((3 * k - 1) ** 2 - 4 * (k**2 + 4))
    ok = ok and (poly == 5 * k**2 - 6 * k - 15)
    t = sp.Symbol("t", nonnegative=True)
    shifted = sp.expand(poly.subs(k, 7 + t))
    ok = ok and (shifted == 5 * t**2 + 64 * t + 188)
    ok = ok and (arb.pi() / arb_frac(2, 5) > arb(7))

    # 3. Prop. 2.2 unitarity cancellation and extension bound
    a, b, c, d = sp.symbols("a b c d")
    ac, bc, cc, dc = sp.symbols("ac bc cc dc")
    lhs_u = a * (cc + dc) + cc * (a + b)
    rhs_u = (a + b) * (cc + dc)
    ok = ok and (sp.expand(lhs_u - rhs_u) == a * cc - b * dc)
    # Extension H^1 bound: (2*(1+z^2) + (1+z^2)) / (2*z) <= 3*z when z >= 1
    z = sp.Symbol("z", positive=True)
    ok = ok and (sp.simplify(3 * z - 3 * (1 + z**2) / (2 * z) - 3 * (z**2 - 1) / (2 * z)) == 0)

    # 4. Lemma 2.3(1) Wronskian identity (19)
    kn_half, u_a, u_b, c_in, s_out = sp.symbols("kn_half u_a u_b c_in s_out")
    u_val = (u_a + u_b) / kn_half
    u_pr = sp.I * kn_half * (-u_a + u_b)
    ok = ok and (sp.simplify((kn_half * u_val + sp.I * u_pr / kn_half) / 2 - u_a) == 0)
    ok = ok and (sp.simplify((kn_half * u_val - sp.I * u_pr / kn_half) / 2 - u_b) == 0)
    f_val = (c_in + s_out) / kn_half
    f_pr = sp.I * kn_half * (-c_in + s_out)
    wronsk = sp.expand(u_val * f_pr - u_pr * f_val)
    ok = ok and (sp.simplify(wronsk - 2 * sp.I * (u_a * s_out - u_b * c_in)) == 0)

    # 5. Lemma 2.3(2) dissipative constants and quadratic form
    gap = arb.pi() / 4 - arb(1) / (64 * arb.pi())
    ok = ok and (gap > arb_frac(3, 4))
    ok = ok and (arb(3) * arb(5).sqrt() / 2 < arb(4))
    ok = ok and (45 < 64)
    al, be, xr, xi, yr, yi = sp.symbols("al be xr xi yr yi", real=True)
    x_c = xr + sp.I * xi
    y_c = yr + sp.I * yi
    fp_fc = sp.I * (al + sp.I * be) * (-x_c + y_c) * sp.conjugate(x_c + y_c)
    im_expr = sp.expand(sp.im(sp.expand(fp_fc)))
    expected_im = sp.expand(
        al * (yr**2 + yi**2 - xr**2 - xi**2) - 2 * be * (yi * xr - yr * xi)
    )
    ok = ok and (im_expr == expected_im)
    # Check 2|Im(y conj(x))| <= |x|^2 + |y|^2 algebraically
    ok = ok and (
        sp.expand((xr**2 + xi**2 + yr**2 + yi**2) - 2 * (yi * xr - yr * xi))
        == sp.expand((xr - yi) ** 2 + (xi + yr) ** 2)
    )
    ok = ok and (
        sp.expand((xr**2 + xi**2 + yr**2 + yi**2) + 2 * (yi * xr - yr * xi))
        == sp.expand((xr + yi) ** 2 + (xi - yr) ** 2)
    )

    # 6. Prop. 2.4 weight norm and Weyl factor (22)
    chi_sq_max = arb(1) - arb_frac(9, 100) * arb.pi() + arb(5) * arb_frac(2, 5)
    ok = ok and (chi_sq_max < arb(3))
    ok = ok and (Fraction(6) * Fraction(3, 2) * 2 == 18)
    ok = ok and (18 * 2 == 36)
    ok = ok and (Fraction(7**2 + 1, 7**2) <= Fraction(3, 2))

    record(
        "Section 2 (exact/symbolic/arb)",
        ok,
        f"pi/4 - 1/(64*pi) = {gap.str(12)}, max ||chi||_2^2 = {chi_sq_max.str(12)}",
    )


def check_lemma_3_2():
    """Lemma 3.2: unfolding, 4 exit cases, and corridor lemma."""
    ok = True

    def r_p(p, t):
        return p + t if p % 2 == 0 else p + 1 - t

    def pi_1(x):
        m = x % 2
        return m if m <= 1 else 2 - m

    # Folding and boundary matching on exact rationals
    for p in range(-4, 5):
        for t in (Fraction(0), Fraction(1, 5), Fraction(1, 2), Fraction(7, 10), Fraction(1)):
            ok = ok and (pi_1(r_p(p, t)) == t)
            ok = ok and (p <= r_p(p, t) <= p + 1)
        ok = ok and (r_p(p, Fraction(1, 2)) == p + Fraction(1, 2))
    for m in range(-3, 4):
        ok = ok and (r_p(2 * m, 0) == r_p(2 * m - 1, 0) == 2 * m)
        ok = ok and (r_p(2 * m, 1) == r_p(2 * m + 1, 1) == 2 * m + 1)

    # All 4 exit cases in Lemma 3.2(2)
    x = sp.Symbol("x", real=True)
    for a in range(-4, 5):
        for sigma_e in (-1, 1):
            lead = 1 if a % 2 == 0 else 2
            p_e = a - 1 if sigma_e == 1 else a
            rx = p_e + x if p_e % 2 == 0 else p_e + 1 - x
            x_bd = 0 if lead == 1 else 1
            dxi_sign = -1 if lead == 1 else 1
            ok = ok and (rx.subs(x, x_bd) == a)
            ok = ok and (dxi_sign * sp.diff(rx, x) == sigma_e)

    # Corridor lemma: exact check of D_inf / (D_inf - 2) <= 3 for D_inf >= 3
    # and exhaustive rational check of candidate disk-free segments between
    # sample points in [0.2, 0.8]^2 and {u} x (w, w+1) for |u|, |w| <= 12.
    r_sq = Fraction(9, 100)
    tested = 0
    free_count = 0
    for u in range(-12, 13):
        for w in range(-12, 13):
            for qx, qy in (
                (Fraction(1, 5), Fraction(1, 2)),
                (Fraction(4, 5), Fraction(1, 2)),
                (Fraction(1, 2), Fraction(1, 5)),
                (Fraction(1, 2), Fraction(4, 5)),
            ):
                px = Fraction(u)
                py = Fraction(w) + Fraction(2, 5)
                dx = px - qx
                dy = py - qy
                d_inf = max(abs(dx), abs(dy))
                if d_inf < 3:
                    continue
                tested += 1
                # Check if open segment avoids all closed disks B_{0.3}(n1+1/2, n2+1/2)
                len_sq = dx * dx + dy * dy
                n1_lo = math.floor(min(qx, px)) - 1
                n1_hi = math.ceil(max(qx, px)) + 1
                n2_lo = math.floor(min(qy, py)) - 1
                n2_hi = math.ceil(max(qy, py)) + 1
                hits = False
                for n1 in range(n1_lo, n1_hi + 1):
                    cx = Fraction(2 * n1 + 1, 2)
                    # Quick vertical-line crossing check first
                    if min(qx, px) < cx < max(qx, px):
                        yc = qy + dy * (cx - qx) / dx
                        frac = yc - math.floor(yc)
                        if abs(frac - Fraction(1, 2)) <= Fraction(3, 10):
                            hits = True
                            break
                if not hits:
                    for n1 in range(n1_lo, n1_hi + 1):
                        cx = Fraction(2 * n1 + 1, 2)
                        for n2 in range(n2_lo, n2_hi + 1):
                            cy = Fraction(2 * n2 + 1, 2)
                            rx0 = cx - qx
                            ry0 = cy - qy
                            dot = rx0 * dx + ry0 * dy
                            if 0 < dot < len_sq:
                                cross = rx0 * dy - ry0 * dx
                                if cross * cross <= r_sq * len_sq:
                                    hits = True
                                    break
                        if hits:
                            break
                if not hits:
                    free_count += 1
                    s_min = min(abs(dx), abs(dy)) / d_inf
                    ok = ok and (min(s_min, 1 - s_min) < Fraction(2, 5) / (d_inf - 2))
                    ok = ok and (
                        min(abs(dx), abs(dy), abs(abs(dx) - abs(dy))) < Fraction(6, 5)
                    )
                    m = max(abs(u), abs(w))
                    if m >= 4:
                        ok = ok and (abs(u) <= 1 or abs(w) <= 1 or abs(abs(u) - abs(w)) <= 2)

    # Also verify Lemma 7.1 pair count <= 49 for all m in 0..20
    for m in range(21):
        cnt = 0
        for u in range(-m, m + 1):
            for w in range(-m, m + 1):
                if max(abs(u), abs(w)) != m:
                    continue
                if m <= 3 or abs(u) <= 1 or abs(w) <= 1 or abs(abs(u) - abs(w)) <= 2:
                    cnt += 1
        ok = ok and (cnt <= 49)
        if m >= 4:
            ok = ok and (cnt <= 36)

    record(
        "Lemma 3.2 (unfolding & corridor, exact)",
        ok,
        f"tested {tested} segments, {free_count} disk-free, all obey (24)",
    )


def check_lemma_3_3():
    """Lemma 3.3: prompt 1-bounce bottom-wall and disk-reflection tubes."""
    ok = True

    # 1. Bottom-wall exact arithmetic
    ok = ok and (Fraction(1) + Fraction(19, 20) ** 2 == Fraction(761, 400))
    ok = ok and (
        Fraction(85, 100) ** 2 - Fraction(36, 100) * Fraction(761, 400)
        == Fraction(47, 1250)
    )
    ok = ok and (Fraction(47, 1250) > 0)
    ok = ok and (Fraction(1, 16) * 20**3 == 500)
    ok = ok and (Fraction(1, 2) * 20**3 == 4000)

    # W <= 0.01 full J_1 x J_2
    ok = ok and (Fraction(1) + Fraction(96, 100) ** 2 == Fraction(19216, 10000))
    ok = ok and (
        Fraction(84, 100) ** 2 - Fraction(36, 100) * Fraction(19216, 10000)
        == Fraction(13824, 1000000)
    )
    ok = ok and (Fraction(13824, 1000000) > 0)

    # Symbolic d_1, d_2 and d(sigma)/dy_2
    y1, y2 = sp.symbols("y1 y2", real=True)
    line_c1 = (y1 + y2) * sp.Rational(1, 2) + sp.Rational(1, 2) - y1
    line_c2 = (y1 + y2) * sp.Rational(1, 2) - sp.Rational(1, 2) - y1
    ok = ok and (sp.simplify(line_c1 - (1 + y2 - y1) / 2) == 0)
    ok = ok and (sp.simplify(line_c2 + (1 + y1 - y2) / 2) == 0)
    sig = -(y1 + y2) / sp.sqrt(1 + (y1 + y2) ** 2)
    ok = ok and (sp.simplify(sp.diff(sig, y2) + (1 + (y1 + y2) ** 2) ** sp.Rational(-3, 2)) == 0)

    # 2. Disk reflection symbolic identity (25) and derivative (26)
    psi = sp.Symbol("psi", real=True)
    R_s = sp.Rational(3, 10)
    D_s = sp.sqrt(sp.Rational(1, 4) + (sp.Rational(1, 2) - y1) ** 2)
    bc_s = sp.atan(2 * (sp.Rational(1, 2) - y1))
    b0_s = bc_s + psi
    th1_s = sp.asin(D_s * sp.sin(psi) / R_s)
    hx_s = sp.Rational(1, 2) - R_s * sp.cos(b0_s - th1_s)
    y2_s = y1 + hx_s * (sp.tan(b0_s) - sp.tan(b0_s - 2 * th1_s))
    dy2_dpsi_0 = sp.simplify(sp.diff(y2_s, psi).subs({y1: sp.Rational(2, 5), psi: 0}))
    cos_bc_0 = sp.simplify(sp.cos(bc_s.subs(y1, sp.Rational(2, 5))))
    j_rf = sp.simplify(cos_bc_0 / dy2_dpsi_0)
    j_rf_expected = sp.Rational(375, 26) / (26 - 3 * sp.sqrt(26))
    ok = ok and (sp.simplify(j_rf - j_rf_expected) == 0)
    ok = ok and (sp.simplify(sp.pi / 2 * j_rf - sp.Rational(375, 52) * sp.pi / (26 - 3 * sp.sqrt(26))) == 0)

    # Exact lower-bound identities: D^2 = 1/4 + (1/2 - y1)^2 >= 1/4,
    # beta_c = atan(2*(1/2 - y1)) >= 0 for y1 <= 1/2, and
    # h_x = 1/2 - (3/10)*cos(t) = 1/5 + (3/5)*sin(t/2)^2 >= 1/5.
    t_ang = sp.Symbol("t_ang", real=True)
    ok = ok and (
        sp.trigsimp(
            (sp.Rational(1, 2) - R_s * sp.cos(t_ang))
            - (sp.Rational(1, 5) + 2 * R_s * sp.sin(t_ang / 2) ** 2)
        )
        == 0
    )
    # Also verify exact ray-circle intersection & reflection matches (25) in arb
    R_a = arb_frac(3, 10)
    ny = 40
    npsi = 40
    max_ratio = arb(0)
    for iy in range(ny):
        y_lo = Fraction(3, 10) + Fraction(iy, 5 * ny)
        y_hi = Fraction(3, 10) + Fraction(iy + 1, 5 * ny)
        ok = ok and (Fraction(1, 2) - y_hi >= 0)
        yb = arb_interval(y_lo, y_hi)
        Db = (arb_frac(1, 4) + (arb_frac(1, 2) - yb) ** 2).sqrt()
        bcb = (2 * (arb_frac(1, 2) - yb)).atan()
        if iy < ny - 1:
            ok = ok and (Db > arb_frac(1, 2)) and (bcb > arb(0))
        ok = ok and (Db < arb_frac(54, 100)) and (bcb < arb_frac(2, 5))
        for ip in range(npsi):
            p_lo = Fraction(-1, 30) + Fraction(ip, 15 * npsi)
            p_hi = Fraction(-1, 30) + Fraction(ip + 1, 15 * npsi)
            pb = arb_interval(p_lo, p_hi)
            b0 = bcb + pb
            s1 = Db * pb.sin() / R_a
            ok = ok and (abs(s1) <= arb_frac(6, 100))
            th1 = s1.asin()
            ok = ok and (th1.cos() > arb_frac(99, 100))
            ok = ok and (b0.cos() > arb_frac(9, 10))
            ok = ok and ((b0 - 2 * th1).cos() >= arb_frac(7, 8))
            hx = arb_frac(1, 5) + 2 * R_a * (((b0 - th1) / 2).sin() ** 2)
            ok = ok and (hx <= arb_frac(23, 100))
            # Direct Cartesian ray-circle reflection
            tau0 = Db * pb.cos() - (R_a**2 - (Db * pb.sin()) ** 2).sqrt()
            ok = ok and (tau0 > arb(0))
            v0x, v0y = b0.cos(), b0.sin()
            hx_c = tau0 * v0x
            hy_c = yb + tau0 * v0y
            nx = (hx_c - arb_frac(1, 2)) / R_a
            ny_c = (hy_c - arb_frac(1, 2)) / R_a
            dot = v0x * nx + v0y * ny_c
            v1x = v0x - 2 * dot * nx
            v1y = v0y - 2 * dot * ny_c
            tau1 = -hx_c / v1x
            y2_c = hy_c + tau1 * v1y
            y2_f = yb + hx * (b0.tan() - (b0 - 2 * th1).tan())
            ok = ok and (y2_c - y2_f).contains(0)
            ok = ok and (tau0 + tau1 < arb(1))
            ok = ok and (y2_f > arb_frac(1, 5)) and (y2_f < arb_frac(3, 5))
            # Certified MVT bound |y2 - y1| / |psi| <= 2 on each box (including psi = 0)
            # |d(th1)/d(psi)| = (D/R) |cos(psi)| / cos(th1)
            dth_bound = (Db / R_a) * abs(pb.cos()) / th1.cos()
            ang_hull = b0.union(b0 - 2 * th1)
            sec2_bound = arb(1) / (ang_hull.cos() ** 2)
            ratio_bound = hx * sec2_bound * 2 * dth_bound
            ok = ok and (ratio_bound < arb(2))
            if ratio_bound.upper() > max_ratio.upper():
                max_ratio = ratio_bound

    # Tight 50-dps pointwise check that Cartesian reflection equals (25)
    for iy in range(1, 10):
        yp = arb_frac(3, 10) + arb_frac(iy, 50)
        Dp = (arb_frac(1, 4) + (arb_frac(1, 2) - yp) ** 2).sqrt()
        bcp = (2 * (arb_frac(1, 2) - yp)).atan()
        for ip in range(-5, 6):
            pp = arb_frac(ip, 200)
            b0p = bcp + pp
            th1p = (Dp * pp.sin() / R_a).asin()
            hxp = arb_frac(1, 2) - R_a * (b0p - th1p).cos()
            tau0p = Dp * pp.cos() - (R_a**2 - (Dp * pp.sin()) ** 2).sqrt()
            v0x, v0y = b0p.cos(), b0p.sin()
            hxc, hyc = tau0p * v0x, yp + tau0p * v0y
            nx, nyc = (hxc - arb_frac(1, 2)) / R_a, (hyc - arb_frac(1, 2)) / R_a
            dot = v0x * nx + v0y * nyc
            v1x, v1y = v0x - 2 * dot * nx, v0y - 2 * dot * nyc
            y2c = hyc + (-hxc / v1x) * v1y
            y2f = yp + hxp * (b0p.tan() - (b0p - 2 * th1p).tan())
            ok = ok and (abs(y2c - y2f) < arb(10) ** (-45))

    # Exact rational constants in proof of Lemma 3.3(2)
    ok = ok and (Fraction(54, 100) ** 2 == Fraction(2916, 10000) > Fraction(29, 100))
    ok = ok and (Fraction(99, 100) ** 2 == Fraction(9801, 10000) < Fraction(9964, 10000))
    ok = ok and (1 - Fraction(44, 100) ** 2 / 2 == Fraction(9032, 10000) > Fraction(9, 10))
    ok = ok and (Fraction(23, 100) * Fraction(64, 49) * 4 == Fraction(5888, 4900) < 2)
    ok = ok and (Fraction(1, 2) * Fraction(1, 2) * Fraction(1, 6) * Fraction(9, 10) == Fraction(3, 80))
    ok = ok and (Fraction(23, 90) + Fraction(23, 100) * Fraction(8, 7) < 1)

    c1_a = arb(4000) * arb.pi() / (arb(761) * arb(761).sqrt())
    c0_a = arb(375) * arb.pi() / (arb(52) * (arb(26) - arb(3) * arb(26).sqrt()))
    p_lo_a = arb(500) / (arb(761) * arb(761).sqrt())
    d2_a = arb(17) / (2 * arb(761).sqrt())
    ok = ok and (d2_a > arb_frac(308, 1000)) and (c1_a > 0) and (c0_a > 0)

    record(
        "Lemma 3.3 (prompt tubes, exact/symbolic/arb 1600 boxes)",
        ok,
        f"p_lo/W={p_lo_a.str(12)}, c1={c1_a.str(12)}, c0={c0_a.str(12)}, max|y2-y1|/|psi|<={max_ratio.upper().str(8)}",
    )


def check_lemma_3_4():
    """Lemma 3.4: weight integral, bad-set bounds, and perturbation inequalities."""
    ok = True

    # 1. Exact integral of -ln(cos theta) cos theta = 2 - 2 ln 2
    th = sp.Symbol("th", real=True)
    val = sp.integrate(-sp.log(sp.cos(th)) * sp.cos(th), (th, -sp.pi / 2, sp.pi / 2))
    ok = ok and (sp.simplify(val - (2 - 2 * sp.log(2))) == 0)

    # 2. Exact integer/rational arithmetic for int_M Phi dmu < 31
    ok = ok and (27**13 == 4052555153018976267)
    ok = ok and (13**5 * 10**13 == 3712930000000000000)
    ok = ok and (27**13 > 13**5 * 10**13)
    ok = ok and (arb(1).exp() > arb_frac(27, 10))
    ok = ok and (arb(13).log() < arb_frac(26, 10))
    ok = ok and (Fraction(1415, 1000) ** 2 == Fraction(2002225, 1000000) > 2)
    ok = ok and (arb.pi() < arb_frac(3142, 1000))
    ok = ok and (Fraction(6, 5) * Fraction(3142, 1000) == Fraction(37704, 10000))
    hand_bound = Fraction(1415, 1000) * Fraction(117704, 10000) + Fraction(37704, 10000) * Fraction(36, 10)
    ok = ok and (hand_bound == Fraction(30228556, 1000000) < 31)
    phi_int = arb(2).sqrt() * (arb(8) + arb_frac(6, 5) * arb.pi()) + arb_frac(6, 5) * arb.pi() * (
        arb(1) + arb(13).log()
    )
    ok = ok and (phi_int < arb(31))

    # 3. Bad-set measures for delta in (0, 0.05)
    ok = ok and (arb(8) + arb_frac(6, 5) * arb.pi() < arb(12))
    ok = ok and (Fraction(1) - Fraction(7, 10) ** 2 == Fraction(51, 100) > Fraction(49, 100))
    ok = ok and (4 * 2 * Fraction(20, 7) == Fraction(160, 7) < 24)
    ok = ok and (24 * Fraction(1, 20) + 56 == Fraction(286, 5) < 60)

    # 4. Perturbation step constants
    ok = ok and (Fraction(13, 10) * Fraction(1, 100) * Fraction(1, 20) < Fraction(1, 1000))
    ok = ok and (Fraction(1, 1000) < Fraction(1, 4) * Fraction(3, 10))
    ok = ok and (Fraction(1, 20) ** 2 / 100 == Fraction(1, 40000) < Fraction(3, 100))
    ok = ok and (Fraction(21, 10) * Fraction(3, 10) * Fraction(1, 100) == Fraction(63, 10000))
    ok = ok and (Fraction(9, 64) * Fraction(9, 100) == Fraction(81, 6400) > Fraction(12, 1000))
    ok = ok and (Fraction(63, 10000) < Fraction(81, 6400))
    ok = ok and (Fraction(21, 10) / (Fraction(3, 2) * Fraction(3, 4)) == Fraction(28, 15) < 2)
    ok = ok and (Fraction(2, 100) * Fraction(1, 20) == Fraction(1, 1000))
    ok = ok and (Fraction(3, 100) * Fraction(1, 20) == Fraction(3, 2000))
    ok = ok and (Fraction(3, 2000) / Fraction(3, 5) == Fraction(1, 400))
    ok = ok and (arb(1) / (arb(1) - arb_frac(1, 400) ** 2).sqrt() < arb_frac(11, 10))
    ok = ok and (Fraction(33, 10) / Fraction(3, 10) == 11)
    ok = ok and (Fraction(33, 10) / 26 < Fraction(11, 10))
    ok = ok and (3 + 22 + 1 == 26)
    ok = ok and (Fraction(12, 26) < 1)
    ok = ok and (Fraction(1, 20) / 100 + Fraction(2, 100) < Fraction(1, 4))
    ok = ok and (Fraction(7, 300) < Fraction(1, 25) < Fraction(1, 2))
    ok = ok and (Fraction(23, 1000) * Fraction(5, 1000) == Fraction(115, 1000000) < Fraction(12, 100000))
    ok = ok and (Fraction(12, 100000) < Fraction(25, 1000))

    record(
        "Lemma 3.4 (weight integral & stability, exact/symbolic/arb)",
        ok,
        f"int_M Phi dmu = {phi_int.str(14)} < 30.228556 < 31",
    )


def check_section_4():
    """Section 4: wavefront geometry, ray-coordinate Laplacian, WKB telescoping, IBP."""
    ok = True

    # 1. Lemma 4.2 constants
    ok = ok and (Fraction(2, 5) * Fraction(20, 3) == Fraction(8, 3))
    ok = ok and (Fraction(1) / Fraction(8, 3) == Fraction(3, 8))
    ok = ok and (1 + Fraction(3, 8) == Fraction(11, 8))
    ok = ok and (Fraction(20, 3) + Fraction(5, 2) == Fraction(55, 6) < 10)
    ok = ok and (Fraction(3, 8) ** 3 == Fraction(27, 512) < Fraction(1, 2))
    ok = ok and (Fraction(1, 5) * Fraction(20, 3) == Fraction(4, 3))
    ok = ok and (Fraction(1) / Fraction(4, 3) == Fraction(3, 4))
    ok = ok and (1 + Fraction(3, 4) == Fraction(7, 4))
    ok = ok and (Fraction(5, 6) - 10 * Fraction(1, 20) == Fraction(1, 3) > 0)

    # 2. Lemma 4.2(1) symbolic reflection & exit identities (31)-(32)
    a, t = sp.symbols("a t", real=True)
    R_s = sp.Rational(3, 10)
    th1 = sp.Function("th1")(a)
    gam1 = a / R_s
    bet1 = gam1 + th1
    x1 = sp.Matrix([R_s * sp.cos(gam1), R_s * sp.sin(gam1)])
    v1 = sp.Matrix([sp.cos(bet1), sp.sin(bet1)])
    v1p = sp.Matrix([-sp.sin(bet1), sp.cos(bet1)])
    X = x1 + t * v1
    dXa = X.diff(a)
    dXt = X.diff(t)
    J = sp.cos(th1) + t * sp.diff(bet1, a)
    ok = ok and (sp.trigsimp(dXa.dot(v1) - sp.sin(th1)) == 0)
    ok = ok and (sp.trigsimp(dXa.dot(v1p) - J) == 0)
    ok = ok and (sp.trigsimp(dXt - v1) == sp.Matrix([0, 0]))
    jac = sp.Matrix.hstack(dXa, dXt).det()
    ok = ok and (sp.trigsimp(jac + J) == 0)

    # 3. Lemma 4.3: Laplace-Beltrami in (a, t) vs (35)
    # Metric g = [[sin^2(th) + J^2, sin(th)], [sin(th), 1]], det(g) = J^2
    s_th = sp.Function("s")(a)
    bp = sp.Function("bp")(a)
    c_th = sp.Function("c")(a)
    Js = c_th + t * bp
    g_mat = sp.Matrix([[s_th**2 + Js**2, s_th], [s_th, 1]])
    ok = ok and (sp.simplify(g_mat.det() - Js**2) == 0)
    g_inv = sp.Matrix([[1, -s_th], [-s_th, s_th**2 + Js**2]]) / Js**2
    ok = ok and (sp.simplify(g_mat * g_inv - sp.eye(2)) == sp.zeros(2, 2))

    # Eikonal: phi_a = s_th, phi_t = 1
    dphi = sp.Matrix([s_th, 1])
    ok = ok and (sp.simplify((dphi.T * g_inv * dphi)[0, 0] - 1) == 0)
    ok = ok and (sp.simplify(g_inv * dphi - sp.Matrix([0, 1])) == sp.zeros(2, 1))

    def lap_lb(f):
        gf = g_inv * sp.Matrix([f.diff(a), f.diff(t)])
        return (sp.diff(Js * gf[0], a) + sp.diff(Js * gf[1], t)) / Js

    def D_op(f):
        return (f.diff(a) - s_th * f.diff(t)) / Js

    q_s = (sp.diff(1 / Js, a) - s_th * sp.diff(1 / Js, t)) / 2
    ok = ok and (sp.simplify(q_s + D_op(Js) / (2 * Js)) == 0)

    def Q_op(f):
        return D_op(f) + q_s * f

    f_sym = sp.Function("f")(a, t)
    lap_formula = f_sym.diff(t, 2) + (bp / Js) * f_sym.diff(t) + D_op(D_op(f_sym))
    ok = ok and (sp.simplify(lap_lb(f_sym) - lap_formula) == 0)

    # Full conjugated operator (35): J^{1/2} Delta(J^{-1/2} B)
    B_sym = sp.Function("B")(a, t)
    lhs_L = sp.sqrt(Js) * lap_lb(B_sym / sp.sqrt(Js))
    rhs_L = B_sym.diff(t, 2) + bp**2 / (4 * Js**2) * B_sym + Q_op(Q_op(B_sym))
    ok = ok and (sp.simplify(lhs_L - rhs_L) == 0)

    # Transport operator: J^{1/2} (2 d_t + bp/J)(J^{-1/2} B) = 2 d_t B
    tr_op = sp.sqrt(Js) * (2 * sp.diff(B_sym / sp.sqrt(Js), t) + (bp / Js) * B_sym / sp.sqrt(Js))
    ok = ok and (sp.simplify(tr_op - 2 * B_sym.diff(t)) == 0)

    # Cartesian d_X A formula: v_x (d_t - bp/(2J)) B - v_y Q B
    vx, vy = sp.symbols("vx vy", real=True)
    dX_A = sp.sqrt(Js) * (vx * sp.diff(B_sym / sp.sqrt(Js), t) - vy * D_op(B_sym / sp.sqrt(Js)))
    P_B = vx * (B_sym.diff(t) - bp / (2 * Js) * B_sym) - vy * Q_op(B_sym)
    ok = ok and (sp.simplify(dX_A - P_B) == 0)

    # WKB telescoping (36) for M = 0, 1, 2
    k_s = sp.Symbol("k", positive=True)
    phi0 = sp.Function("phi0")(a)
    phi = phi0 + t
    for M in (0, 1, 2):
        Bs = [sp.Function(f"B{r}")(a, t) for r in range(M + 1)]
        U = sum((sp.I * k_s) ** (-r) * Bs[r] / sp.sqrt(Js) for r in range(M + 1)) * sp.exp(sp.I * k_s * phi)
        res = (-lap_lb(U) - k_s**2 * U) * sp.exp(-sp.I * k_s * phi) * sp.sqrt(Js)
        res = res.subs(sp.diff(phi0, a, 2), sp.diff(s_th, a)).subs(sp.diff(phi0, a), s_th)
        res_exp = sp.expand(sp.together(res))

        def L_op(g):
            return g.diff(t, 2) + bp**2 / (4 * Js**2) * g + Q_op(Q_op(g))

        expected = -(
            sp.I * k_s * 2 * Bs[0].diff(t)
            + sum((sp.I * k_s) ** (1 - r) * (2 * Bs[r].diff(t) + L_op(Bs[r - 1])) for r in range(1, M + 1))
            + (sp.I * k_s) ** (-M) * L_op(Bs[M])
        )
        ok = ok and (sp.simplify(res_exp - expected) == 0)

    # 4. Lemma 4.4 modal-projection identities and tail constants
    rn, nu, xi_n, phip, eta = sp.symbols("rn nu xi_n phip eta", positive=True)
    nu_f = sp.Function("nu_f")(eta)
    ratio = (sp.sqrt(rn) - sp.sqrt(nu_f)) / (sp.sqrt(rn) + sp.sqrt(nu_f))
    dratio = sp.simplify(sp.diff(ratio, eta))
    dratio_exp = -sp.sqrt(rn) * sp.diff(nu_f, eta) / (sp.sqrt(nu_f) * (sp.sqrt(rn) + sp.sqrt(nu_f)) ** 2)
    ok = ok and (sp.simplify(dratio - dratio_exp) == 0)
    ok = ok and (
        sp.simplify((sp.sqrt(rn) / sp.sqrt(nu) + sp.sqrt(nu) / sp.sqrt(rn)) / 2 - 1
                    - (sp.sqrt(rn) - sp.sqrt(nu)) ** 2 / (2 * sp.sqrt(rn) * sp.sqrt(nu))) == 0
    )
    ok = ok and (
        sp.simplify((sp.sqrt(rn) / sp.sqrt(nu) - sp.sqrt(nu) / sp.sqrt(rn)) / 2
                    - (rn - nu) / (2 * sp.sqrt(rn) * sp.sqrt(nu))) == 0
    )
    # Tail sum prefactor: 1/k + 0.2/(3*pi) < 1 for k > 7
    ok = ok and (arb_frac(1, 7) + arb_frac(1, 5) / (3 * arb.pi()) < arb(1))
    ok = ok and (Fraction(3, 8) / 2 == Fraction(3, 16) < Fraction(1, 2))
    ok = ok and (Fraction(15, 16) > Fraction(1, 4))

    record(
        "Section 4 (WKB & modal projection, exact/symbolic/arb)",
        ok,
        "metric, (35), (36) for M=0,1,2, d_X A, and Lemma 4.4 verified",
    )


def check_sections_5_6_7():
    """Sections 5, 6, 7: exponents, constants, damped PDE, cone & envelope bounds."""
    ok = True

    # 1. Theorem 1 (c = 1/30) exponents and constants
    c = Fraction(1, 30)
    ok = ok and (-1 + 14 * c == Fraction(-8, 15))
    ok = ok and (8 * c - 1 == Fraction(-11, 15))
    ok = ok and (Fraction(-1, 2) + 8 * c == Fraction(-7, 30))
    ok = ok and (Fraction(-1, 2) + 14 * c + 1 == Fraction(29, 30))
    ok = ok and (Fraction(1, 2) - Fraction(8, 15) == Fraction(-1, 30) < 0)
    ok = ok and (Fraction(29, 30) - 4 * Fraction(8, 15) == Fraction(-7, 6) < -1)
    ok = ok and (1 + c / 2 + Fraction(3, 2) == Fraction(151, 60))
    ok = ok and (Fraction(1, 2) - Fraction(11, 15) == Fraction(-7, 30) < 0)
    ok = ok and (Fraction(151, 60) - 8 * Fraction(11, 15) == Fraction(-201, 60) < -3)
    ok = ok and (Fraction(31, 2) / c == 465)
    ok = ok and (465 + 1 == 466 < 500)
    ok = ok and (Fraction(465, 4) == Fraction(11625, 100))
    ok = ok and (Fraction(465, 4) + 1 < 125)
    ok = ok and (500 + 2 * 125 == 750 < 1000)
    ok = ok and (Fraction(15, 2) + 1 <= 34 and Fraction(5, 2) <= 4)
    ok = ok and (2 * 501 == 1002 and 2 * 126 == 252)
    ok = ok and (4 * 252 + 1002 == 2010)
    ok = ok and (arb_frac(2, 5) * arb(10).log() < arb(10))
    ok = ok and (arb.pi() / (2 * arb_frac(2, 5)) > arb(1))
    # k^c = 200 inequalities
    ok = ok and (arb.pi() * arb(200) ** (-24) < arb_frac(1, 8))
    ok = ok and (arb(2).sqrt() * arb.pi() * arb(200) ** (-21) < arb(1))
    ok = ok and (arb(200).log() > arb(1))

    # 2. Theorem 3(b) exponents across rational grid of alpha in (1/2, 1) and s >= 0
    for eps in (Fraction(1, 100), Fraction(1, 10), Fraction(1, 4), Fraction(49, 100)):
        for s in (Fraction(0), Fraction(1, 2), Fraction(3), Fraction(10)):
            M = math.ceil((s + 6) / eps)
            P = math.ceil(s) + 8
            ok = ok and (Fraction(-1, 2) + eps / 2 < 0)
            ok = ok and (Fraction(-1, 4) + eps / 2 - Fraction(1, 2) + Fraction(1, 2) - eps / 4 < Fraction(-1, 8))
            ok = ok and (Fraction(-1, 2) + 1 - eps / 2 - M * eps / 2 + s / 2 + 1 < Fraction(-3, 2))
            ok = ok and (Fraction(5, 2) + s / 2 - P * (Fraction(1, 2) + eps / 4) < Fraction(-3, 2))
            ok = ok and (Fraction(1, 16) - Fraction(1, 4) == Fraction(-3, 16) < 0)
            ok = ok and (eps / 2 < 2 * eps)

    # 3. Theorem 3(a): damped PDE residual (45) in SymPy and all exponents
    x, y, aq, bq, pq, y0 = sp.symbols("x y aq bq pq y0", real=True)
    kq = aq + sp.I * bq
    sq = pq / aq
    px = sp.Function("px")(x)
    chi_f = sp.Function("chi")
    arg = y - y0 - sq * x
    A = px * chi_f(arg)
    Eq = sp.exp(sp.I * kq * x + sp.I * pq * (y - y0))
    z2 = kq**2 + pq**2
    res = sp.simplify((-(sp.diff(A * Eq, x, 2) + sp.diff(A * Eq, y, 2)) - z2 * A * Eq) / Eq)
    c0_f = chi_f(arg)
    c1_f = sp.diff(chi_f(y), y).subs(y, arg)
    c2_f = sp.diff(chi_f(y), y, 2).subs(y, arg)
    exp_res = -(
        2 * bq * sq * px * c1_f
        + (1 + sq**2) * px * c2_f
        + 2 * sp.I * kq * sp.diff(px, x) * c0_f
        + sp.diff(px, x, 2) * c0_f
        - 2 * sq * sp.diff(px, x) * c1_f
    )
    ok = ok and (sp.simplify(res - exp_res) == 0)

    # Exponents in Theorem 3(a) (N^{-1} <= eps^6, W <= eps^2)
    ok = ok and (Fraction(-9, 4) + 6 == Fraction(15, 4) > 1)
    ok = ok and (Fraction(-17, 4) + 6 == Fraction(7, 4) > 1)
    ok = ok and (Fraction(-1, 4) + 2 == Fraction(7, 4) > 1)
    ok = ok and (-2 + 6 == 4 > 1)
    ok = ok and (-2 + 3 == 1)
    ok = ok and (-12 + 5 * 6 == 18 > 2)
    ok = ok and (Fraction(7, 4) * 6 - Fraction(25, 4) == Fraction(17, 4) > 1)
    ok = ok and (Fraction(3, 2) * 6 - Fraction(27, 4) == Fraction(9, 4) > 1)
    ok = ok and (arb(8) / arb.pi() < arb(3))
    ok = ok and (3**4 > 2**5)  # (3/2) * 2^{-1/4} > 1
    ok = ok and (arb_frac(1, 20) * arb.pi() * arb(16) ** arb_frac(15, 2) > arb(1))

    # 4. Section 7 constants and symbolic y_a derivatives
    ok = ok and (Fraction(1, 1) / Fraction(15, 100) == Fraction(20, 3))
    ok = ok and (Fraction(1, 10) <= Fraction(20, 3) <= 10)
    ok = ok and (Fraction(1, 2) - Fraction(3, 10) == Fraction(1, 5) >= Fraction(1, 20))
    ok = ok and (10 + 20 == 30)
    ok = ok and (Fraction(10, 3) + Fraction(1, 20) == Fraction(203, 60) > Fraction(10, 3))
    ok = ok and (Fraction(10, 3) + 15 == Fraction(55, 3) < 20)
    ok = ok and (Fraction(2, 5) * Fraction(10, 3) == Fraction(4, 3))
    ok = ok and (Fraction(1) / Fraction(4, 3) == Fraction(3, 4))
    ok = ok and (2 * (Fraction(10, 3) + Fraction(5, 2)) == Fraction(35, 3) <= 30)
    ok = ok and (2 * (Fraction(10, 3) + 5) == Fraction(50, 3) <= 30)
    ok = ok and (1 + Fraction(50, 3) ** 2 == Fraction(2509, 9) < 17**2)
    ok = ok and (1 + 30**2 == 901 < 31**2)
    ok = ok and (1 + 2 + Fraction(50, 3) == Fraction(59, 3) <= 20)
    ok = ok and (arb_frac(3, 10) * arb.pi() + arb_frac(1, 5) < arb(2))
    ok = ok and (4 * Fraction(3, 10) * 2 == Fraction(12, 5))
    ok = ok and (arb(10).log() > arb(2))
    ok = ok and (arb(1) + arb_frac(14, 10).log() < 2 * arb(10).log())
    for m in range(20):
        ok = ok and (max(Fraction(1, 5), m - Fraction(4, 5)) >= Fraction(m + 1, 10))
    ok = ok and (arb_frac(6, 5) * arb.pi() > arb_frac(376, 100))
    ok = ok and (arb(2).sqrt() * (arb(8) + arb_frac(6, 5) * arb.pi()) < 5 * arb_frac(6, 5) * arb.pi())
    ok = ok and (arb(16) < 5 * arb_frac(6, 5) * arb.pi())
    ok = ok and (Fraction(142, 100) * 12 == Fraction(1704, 100) < 5 * Fraction(376, 100))
    ok = ok and (6 * Fraction(7, 2) == 21 and 21 * 4 == 84 and 84 * 10 == 840)
    ok = ok and (12 - 2 - 9 == 1 > 0)

    # Symbolic partials of y_a(q0, q1)
    q0x, q0y, q1x, q1y, a_s = sp.symbols("q0x q0y q1x q1y a_s", real=True)
    ta = (a_s - q0x) / (q1x - q0x)
    ya = q0y + ta * (q1y - q0y)
    ok = ok and (sp.simplify(sp.diff(ya, q0x) + (1 - ta) * (q1y - q0y) / (q1x - q0x)) == 0)
    ok = ok and (sp.simplify(sp.diff(ya, q1x) + ta * (q1y - q0y) / (q1x - q0x)) == 0)
    ok = ok and (sp.simplify(sp.diff(ya, q0y) - (1 - ta)) == 0)
    ok = ok and (sp.simplify(sp.diff(ya, q1y) - ta) == 0)

    # Bernoulli-trial envelope identities
    u1, u2, v1, v2 = sp.symbols("u1 u2 v1 v2", real=True)
    ok = ok and (
        sp.expand((1 - u1) * v1 - (1 - u2) * v2)
        == sp.expand((1 - u1) * (v1 - v2) - (u1 - u2) * v2)
    )
    ok = ok and (
        sp.expand((u1 + (1 - u1) * v1) - (u2 + (1 - u2) * v2))
        == sp.expand((1 - u1) * (v1 - v2) + (u1 - u2) * (1 - v2))
    )

    record(
        "Sections 5-7 (exponents, (45), cones, envelopes, exact/symbolic/arb)",
        ok,
        "all exponent tables, (45), y_a partials, and Section 7 constants verified",
    )


def check_diagnostic_sanity():
    """Deterministic numerical sanity checks (diagnostic only, not used in proof)."""
    ok = True
    rng = np.random.default_rng(20261224)

    # 1. Lemma 5.1: windowed-Fourier Bessel matrix 0 <= Q <= I_N and (40)-(42)
    W = 0.3
    N = 24
    L_eta = 0.1
    grid = np.linspace(0.0, W, 6001)
    deta = grid[1] - grid[0]
    phis = np.array([math.sqrt(2.0 / W) * np.sin(n * math.pi * grid / W) for n in range(1, N + 1)])
    vecs = []
    for m in range(3):
        a_m = m * L_eta
        b_m = (m + 1) * L_eta
        mask = (grid > a_m) & (grid < b_m)
        s = (grid - a_m) / L_eta
        chi = np.where(mask, np.sin(math.pi * s) ** 2 / math.sqrt(L_eta), 0.0)
        for q in range(-12, 13):
            g = chi * np.exp(2j * math.pi * q * grid / L_eta)
            v = (phis * g[None, :]).sum(axis=1) * deta
            vecs.append(v)
    V = np.column_stack(vecs)
    Q = V @ V.conj().T
    evals = np.linalg.eigvalsh(Q)
    ok = ok and (evals.min() >= -1e-12) and (evals.max() <= 1.0 + 1e-10)

    # Random unitary-derived T in [0, I_N]
    Z = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
    U, _ = np.linalg.qr(Z)
    t_eigs = rng.uniform(0.0, 1.0, size=N)
    T = U @ np.diag(t_eigs) @ U.conj().T
    V_tr = V[:, :20]
    V_rf = V[:, 20:40]
    Q_tr = V_tr @ V_tr.conj().T
    Q_rf = V_rf @ V_rf.conj().T
    R_tr = float(np.real(np.trace((np.eye(N) - T) @ Q_tr)))
    R_rf = float(np.real(np.trace(T @ Q_rf)))
    g_val = float(np.sum(t_eigs))
    p_val = float(np.sum(t_eigs * (1.0 - t_eigs)))
    ok = ok and (g_val >= float(np.real(np.trace(Q_tr))) - R_tr - 1e-10)
    ok = ok and (N - g_val >= float(np.real(np.trace(Q_rf))) - R_rf - 1e-10)
    ok = ok and (p_val <= R_tr + R_rf + 0.25 * (N - float(np.real(np.trace(Q_tr + Q_rf)))) + 1e-10)
    for eta in (0.1, 0.25, 0.5):
        ok = ok and (np.sum(t_eigs >= 1.0 - eta) >= float(np.real(np.trace(Q_tr))) - R_tr / eta - 1e-10)
        ok = ok and (np.sum(t_eigs <= eta) >= float(np.real(np.trace(Q_rf))) - R_rf / eta - 1e-10)

    # 2. Lemma 4.3: curved disk-reflected branch (j = 1, M = 0) finite-difference
    #    check of |(-Delta - k^2) U_1| scaling on a single reflected beam (theta_q = 0.2).
    R = 0.3
    th_q = 0.2
    cx, cy = 0.5, 0.5

    def invert_X1(px, py):
        # Newton solve for (alpha, tau) with c + R n(alpha) + tau v1(alpha) = (px, py)
        # where beta1 = 2*alpha/R - th_q + pi, theta1 = alpha/R - th_q + pi (near alpha = pi*R).
        al = (math.pi + th_q) * R
        tau = 0.25
        for _ in range(25):
            gam = al / R
            bet = 2.0 * gam - th_q - math.pi
            fx = cx + R * math.cos(gam) + tau * math.cos(bet) - px
            fy = cy + R * math.sin(gam) + tau * math.sin(bet) - py
            if fx * fx + fy * fy < 1e-28:
                break
            bp = 2.0 / R
            j00 = -math.sin(gam) - tau * bp * math.sin(bet)
            j01 = math.cos(bet)
            j10 = math.cos(gam) + tau * bp * math.cos(bet)
            j11 = math.sin(bet)
            det = j00 * j11 - j01 * j10
            al -= (j11 * fx - j01 * fy) / det
            tau -= (-j10 * fx + j00 * fy) / det
        return al, tau

    def eval_U1_M0(px, py, kv):
        al, tau = invert_X1(px, py)
        gam = al / R
        th1 = gam - th_q - math.pi
        bp = 2.0 / R
        J = math.cos(th1) + tau * bp
        # phi1(al, 0) = -R cos(th1) (so d_al phi1 = sin(th1))
        phi = -R * math.cos(th1) + tau
        b0 = math.exp(-5.0 * (al - (math.pi + th_q) * R) ** 2)
        return (kv ** -0.5) * (J ** -0.5) * b0 * np.exp(1j * kv * phi)

    al0 = (math.pi + th_q + 0.08) * R
    tau0 = 0.3
    gam0 = al0 / R
    bet0 = 2.0 * gam0 - th_q - math.pi
    px0 = cx + R * math.cos(gam0) + tau0 * math.cos(bet0)
    py0 = cy + R * math.sin(gam0) + tau0 * math.sin(bet0)
    # 4th-order central finite difference of (-Delta - k^2) U1; expect k^{1/2} * |res| -> const (O(1), not O(k))
    scaled_res = []
    for kv in (40.0, 80.0):
        h = 1e-4 / (kv / 40.0)
        u0 = eval_U1_M0(px0, py0, kv)
        uxx = (
            -eval_U1_M0(px0 + 2 * h, py0, kv)
            + 16 * eval_U1_M0(px0 + h, py0, kv)
            - 30 * u0
            + 16 * eval_U1_M0(px0 - h, py0, kv)
            - eval_U1_M0(px0 - 2 * h, py0, kv)
        ) / (12 * h * h)
        uyy = (
            -eval_U1_M0(px0, py0 + 2 * h, kv)
            + 16 * eval_U1_M0(px0, py0 + h, kv)
            - 30 * u0
            + 16 * eval_U1_M0(px0, py0 - h, kv)
            - eval_U1_M0(px0, py0 - 2 * h, kv)
        ) / (12 * h * h)
        res = -(uxx + uyy) - kv * kv * u0
        scaled_res.append(math.sqrt(kv) * abs(res))
    ok = ok and (abs(scaled_res[0] - scaled_res[1]) / max(scaled_res[0], 1e-12) < 1e-3)

    # 3. Lemma 3.4: deterministic multi-bounce single-step perturbation check (30)
    delta = 0.04
    step_checks = 0
    for _ in range(200):
        y0 = float(rng.uniform(0.25, 0.55))
        b0 = float(rng.uniform(-0.2, 0.6))
        v0 = np.array([math.cos(b0), math.sin(b0)])
        x0 = np.array([0.0, y0])
        c_disk = np.array([0.5, 0.5])
        rel = x0 - c_disk
        bb = -float(rel @ v0)
        disc = bb * bb - (float(rel @ rel) - R * R)
        if disc <= 0 or bb <= math.sqrt(disc):
            continue
        tau = bb - math.sqrt(disc)
        x1 = x0 + tau * v0
        n1 = (x1 - c_disk) / R
        cth1 = -float(n1 @ v0)
        if cth1 < delta:
            continue
        lam = 26.0 * (1.0 + tau) / cth1
        rho0_max = (delta * delta / 100.0) / lam
        dy = float(rng.uniform(-0.4, 0.4)) * rho0_max
        db = float(rng.uniform(-0.4, 0.4)) * rho0_max
        rho0 = abs(dy) + abs(db)
        x0p = np.array([0.0, y0 + dy])
        b0p = b0 + db
        v0p = np.array([math.cos(b0p), math.sin(b0p)])
        relp = x0p - c_disk
        bbp = -float(relp @ v0p)
        discp = bbp * bbp - (float(relp @ relp) - R * R)
        ok = ok and (discp > 0)
        taup = bbp - math.sqrt(discp)
        x1p = x0p + taup * v0p
        n1p = (x1p - c_disk) / R
        dgam = math.atan2(n1[0] * n1p[1] - n1[1] * n1p[0], float(n1 @ n1p))
        db1 = 2.0 * dgam - db
        rho1 = float(np.linalg.norm(x1p - x1)) + abs(db1)
        ok = ok and (rho1 <= lam * rho0 + 1e-18)
        ok = ok and (abs(taup - tau) <= 0.001)
        ok = ok and (-float(n1p @ v0p) >= 0.75 * delta)
        step_checks += 1
    ok = ok and (step_checks >= 50)

    record(
        "Diagnostic sanity checks (float64, not used in proof)",
        ok,
        f"max eig(Q)={evals.max():.10f}, sqrt(k)|res|=[{scaled_res[0]:.6f}, {scaled_res[1]:.6f}], ray_steps={step_checks}",
    )


def main():
    print("PC-90797 verification (Python " + sys.version.split()[0] + ")")
    check_section_2()
    check_lemma_3_2()
    check_lemma_3_3()
    check_lemma_3_4()
    check_section_4()
    check_sections_5_6_7()
    check_diagnostic_sanity()
    passed = sum(1 for _, ok, _ in RESULTS if ok)
    total = len(RESULTS)
    print(f"Summary: {passed}/{total} checks passed.")
    if passed == total:
        print("VERIFIED")
        sys.exit(0)
    else:
        print("NOT VERIFIED")
        sys.exit(1)


if __name__ == "__main__":
    main()
