"""Certified interval-arithmetic verifier for PC-90828 (Milestone).

Proves all finite-scale spectral, concavity, Green's function, measure,
and multiscale-induction inequalities required for the positive-measure
interval-spectrum theorem for the two-flux Hofstadter ("moth") model.
"""

from fractions import Fraction
import math
import sys
import numpy as np
from scipy.linalg import eigh_tridiagonal
from flint import arb, ctx


def fail(msg: str) -> None:
    print(f"NOT VERIFIED: {msg}")
    sys.exit(1)


def require(cond: bool, msg: str) -> None:
    if not cond:
        fail(msg)


def frac_to_arb(f: Fraction) -> arb:
    return arb(f.numerator) / arb(f.denominator)


def box_arb(lo: Fraction, hi: Fraction) -> arb:
    mid = (lo + hi) / 2
    rad = (hi - lo) / 2
    return arb(frac_to_arb(mid), frac_to_arb(rad))


def arb_upper(x: arb) -> arb:
    return x.mid() + x.rad()


def arb_lower(x: arb) -> arb:
    return x.mid() - x.rad()


def torus_dist_lower_rat(lo: Fraction, hi: Fraction, j: int) -> Fraction:
    x_lo = 2 * j * lo
    x_hi = 2 * j * hi
    k_lo = x_lo.numerator // x_lo.denominator
    if k_lo < x_lo:
        k_lo += 1
    if k_lo <= x_hi:
        return Fraction(0)
    return min(x_lo - (k_lo - 1), k_lo - x_hi)


def bad_1d_rat(lo: Fraction, hi: Fraction, j: int, a_sim: Fraction) -> Fraction:
    rad = a_sim / (2 * j * j)
    xlo = 2 * j * (lo - rad)
    xhi = 2 * j * (hi + rad)
    p_min = xlo.numerator // xlo.denominator
    p_max = xhi.numerator // xhi.denominator + 1
    tot = Fraction(0)
    for p in range(p_min, p_max + 1):
        c = Fraction(p, 2 * j)
        u = max(lo, c - rad)
        v = min(hi, c + rad)
        if v > u:
            tot += v - u
    return tot


def pot_upper_bounds(
    n1: int, n2: int, y1_b: arb, y2_b: arb, a1_b: arb, a2_b: arb, two_pi: arb
) -> list:
    out = []
    for m in range(n1, n2 + 1):
        if m % 2 == 0:
            v = 2 * (two_pi * (y1_b + m * a1_b)).cos()
        else:
            v = 2 * (two_pi * (y2_b + m * a2_b)).cos()
        out.append(arb_upper(v))
    return out


def m_matrix_ldlt(diag_a: list):
    n = len(diag_a)
    d = [None] * n
    d[0] = diag_a[0]
    if not (d[0] > 0):
        return False, None, None
    for i in range(1, n):
        d[i] = diag_a[i] - (1 / d[i - 1])
        if not (d[i] > 0):
            return False, None, None
    e = [None] * n
    e[n - 1] = diag_a[n - 1]
    if not (e[n - 1] > 0):
        return False, None, None
    for i in range(n - 2, -1, -1):
        e[i] = diag_a[i] - (1 / e[i + 1])
        if not (e[i] > 0):
            return False, None, None
    return True, d, e


def count_neg_pivots(diag_a: list):
    neg = 0
    d = diag_a[0]
    if d > 0:
        pass
    elif d < 0:
        neg += 1
    else:
        return None
    for i in range(1, len(diag_a)):
        d = diag_a[i] - (1 / d)
        if d > 0:
            pass
        elif d < 0:
            neg += 1
        else:
            return None
    return neg


def arb_dot(u: list, v: list) -> arb:
    s = arb(0)
    for x, y in zip(u, v):
        s += x * y
    return s


def arb_norm2(u: list) -> arb:
    return arb_dot(u, u)


def arb_tridiag_mv(diag_v: list, x: list) -> list:
    n = len(diag_v)
    out = [None] * n
    for i in range(n):
        s = diag_v[i] * x[i]
        if i > 0:
            s += x[i - 1]
        if i + 1 < n:
            s += x[i + 1]
        out[i] = s
    return out


def arb_vec_l2_upper(vec: list) -> arb:
    s = arb(0)
    for x in vec:
        au = arb_upper(abs(x))
        s += au * au
    return arb_upper(s.sqrt())


def rayleigh_lb_peak(
    l_rad: int, a1_b: arb, a2_b: arb, a1_c_f: float, a2_c_f: float, two_pi: arb
) -> arb:
    ms = np.arange(-l_rad, l_rad + 1)
    v_mid = np.where(
        ms % 2 == 0,
        2.0 * np.cos(2.0 * np.pi * ms * a1_c_f),
        2.0 * np.cos(2.0 * np.pi * (0.5 + ms * a2_c_f)),
    )
    _, u_np = eigh_tridiagonal(
        v_mid,
        np.ones(len(v_mid) - 1),
        select="i",
        select_range=(len(v_mid) - 1, len(v_mid) - 1),
    )
    u_int = [
        int(round(float(u_np[i, 0]) * 10**8)) if abs(i - l_rad) <= 30 else 0
        for i in range(len(v_mid))
    ]
    u_arb = [arb(c) for c in u_int]
    norm2 = sum(c * c for c in u_arb)
    num = arb(0)
    half = arb("0.5")
    for idx, m in enumerate(range(-l_rad, l_rad + 1)):
        if u_int[idx] == 0:
            continue
        if m % 2 == 0:
            vm = 2 * (two_pi * (m * a1_b)).cos()
        else:
            vm = 2 * (two_pi * (half + m * a2_b)).cos()
        num += vm * u_arb[idx] * u_arb[idx]
        if idx + 1 < len(u_arb) and u_int[idx + 1] != 0:
            num += 2 * u_arb[idx] * u_arb[idx + 1]
    return arb_lower(num / norm2)


def main() -> None:
    if len(sys.argv) != 1:
        sys.exit(2)

    ctx.dps = 35
    two_pi = 2 * arb.pi()
    four_pi = 4 * arb.pi()
    eight_pi2 = 8 * arb.pi() * arb.pi()
    half = arb("0.5")

    # Exact rational problem parameters
    a1_c = Fraction(19422, 100000)
    a2_c = Fraction(45455, 100000)
    rho0 = Fraction(8, 100000)
    r_peak = Fraction(34, 1000)
    r_inner = Fraction(6, 1000)
    a_sim = Fraction(1, 5)
    l_bulk = 20
    l_small = 36
    l_0 = 100
    j_clear = 120
    j_cut = 15000

    a1_lo, a1_hi = a1_c - rho0, a1_c + rho0
    a2_lo, a2_hi = a2_c - rho0, a2_c + rho0
    a1_box = box_arb(a1_lo, a1_hi)
    a2_box = box_arb(a2_lo, a2_hi)

    # =========================================================================
    # CHECK 1: Exact rational Diophantine clearance and positive measure of E
    # =========================================================================
    min_clear = Fraction(1)
    min_j = 0
    for j in range(1, j_clear + 1):
        d1 = torus_dist_lower_rat(a1_lo, a1_hi, j)
        d2 = torus_dist_lower_rat(a2_lo, a2_hi, j)
        d = max(d1, d2)
        if d < min_clear:
            min_clear = d
            min_j = j
        require(d >= 2 * r_peak, f"Clearance failed at j={j}")
        require(d >= a_sim / j, f"Simultaneous Diophantine failed at j={j}")

    exact_bad = Fraction(0)
    for j in range(j_clear + 1, j_cut + 1):
        b1 = bad_1d_rat(a1_lo, a1_hi, j, a_sim)
        if b1 == 0:
            continue
        b2 = bad_1d_rat(a2_lo, a2_hi, j, a_sim)
        exact_bad += b1 * b2

    # For j > j_cut: b_i(j) <= ceil(4*j*rho0) * a_sim / j^2 <= (4*j*rho0 + 1)*a_sim/j^2,
    # so b_1(j)*b_2(j) <= a_sim^2 * (16*rho0^2/j^2 + 8*rho0/j^3 + 1/j^4).
    # Integral comparison over [j_cut, inf) gives the exact rational upper bound:
    tail_bad = (a_sim**2) * (
        16 * (rho0**2) / j_cut
        + 4 * rho0 / (j_cut**2)
        + Fraction(1, 3 * (j_cut**3))
    )
    area_q = (2 * rho0) ** 2
    meas_e_lb = area_q - exact_bad - tail_bad
    require(meas_e_lb >= Fraction(25, 10**9), "Measure lower bound below 2.5e-8")
    print(
        f"Check 1 PASS: clearance min_{{1<=j<=120}} ||2j*alpha|| >= {float(min_clear):.6f} (j={min_j}) > 2*r_peak={float(2*r_peak):.4f}; "
        f"mes_2(E) >= {float(meas_e_lb):.6e} ({float(meas_e_lb/area_q)*100:.3f}% of Q)"
    )

    # =========================================================================
    # CHECK 2: Peak energy lower bound, Herman Lyapunov bound, and collars
    # =========================================================================
    e0_lb_global = rayleigh_lb_peak(
        l_0, a1_box, a2_box, float(a1_c), float(a2_c), two_pi
    )
    e_lo = Fraction(3486, 1000)      # 3.486
    e_cut = Fraction(34855, 10000)   # 3.4855
    e_low36 = Fraction(3483, 1000)   # 3.483
    e_cut_arb = frac_to_arb(e_cut)
    e_low36_arb = frac_to_arb(e_low36)
    require(e0_lb_global > frac_to_arb(e_lo), f"E_0 lower bound {e0_lb_global} <= 3.486")

    # Herman lower bound for |E| >= 3.45: (1/2) arccosh(3.45/2) > 0.50
    e_herman = frac_to_arb(Fraction(345, 100))
    l_herman = half * (e_herman / 2).acosh()
    require(l_herman > half, f"Herman lower bound {l_herman} <= 0.5")

    # Derivative perturbation bound 4*pi*cosh(2*pi/100) < 13
    c_pert = four_pi * (two_pi / 100).cosh()
    require(c_pert < arb(13), "Perturbation constant >= 13")

    # Collars, wings, and wing l^2 sums on inner square |u|_inf <= 0.006 at E_low36 = 3.483
    u_in = box_arb(-r_inner, r_inner)
    y1_in, y2_in = u_in, half + u_in

    g_col36_max = arb(0)
    for n1, n2 in [(2, l_small), (-l_small, -2)]:
        v_hi = pot_upper_bounds(n1, n2, y1_in, y2_in, a1_box, a2_box, two_pi)
        diag_a = [e_low36_arb - vh for vh in v_hi]
        ok, _, e_vec = m_matrix_ldlt(diag_a)
        require(ok, f"Collar [{n1},{n2}] not SPD at E_low36")
        g = 1 / e_vec[0]
        for i in range(1, len(e_vec)):
            g /= e_vec[i]
        gu = arb_upper(g)
        if gu > g_col36_max:
            g_col36_max = gu
    require(g_col36_max < arb("1e-15"), f"Collar [2,36] too large: {g_col36_max}")

    g_wing36_max = arb(0)
    wing36_l2_sum = arb(0)
    for n1, n2, idx_row, idx_col, is_wing in [
        (l_small + 1, l_0, 0, 0, True),
        (-l_0, -(l_small + 1), l_0 - l_small - 1, l_0 - l_small - 1, True),
        (2, l_0, l_small - 2, l_small - 1, False),
        (-l_0, -2, l_0 - l_small - 1, l_0 - l_small, False),
    ]:
        v_hi = pot_upper_bounds(n1, n2, y1_in, y2_in, a1_box, a2_box, two_pi)
        diag_a = [e_low36_arb - vh for vh in v_hi]
        ok, d_vec, e_vec = m_matrix_ldlt(diag_a)
        require(ok, f"Wing [{n1},{n2}] not SPD at E_low36")
        gii = 1 / (d_vec[idx_row] + e_vec[idx_row] - diag_a[idx_row])
        if idx_col == idx_row:
            val = gii
        elif idx_col == idx_row + 1:
            val = gii / e_vec[idx_col]
        else:
            fail("Unexpected wing index")
        vu = arb_upper(val)
        if vu > g_wing36_max:
            g_wing36_max = vu
        if is_wing:
            s2 = arb(0)
            if idx_row == 0:
                col_g = 1 / e_vec[0]
                s2 += arb_upper(col_g) ** 2
                for k in range(1, len(e_vec)):
                    col_g = col_g / e_vec[k]
                    s2 += arb_upper(col_g) ** 2
            else:
                col_g = 1 / d_vec[-1]
                s2 += arb_upper(col_g) ** 2
                for k in range(len(d_vec) - 2, -1, -1):
                    col_g = col_g / d_vec[k]
                    s2 += arb_upper(col_g) ** 2
            wing36_l2_sum += arb_upper(s2)
    require(g_wing36_max < arb(10), f"Wing bound too large: {g_wing36_max}")

    # Lower bound on E_36(ox + u) on [-0.006, 0.006]^2 x Q via 4x4 subgrid
    ms36 = np.arange(-l_small, l_small + 1)
    v36_c = np.where(
        ms36 % 2 == 0,
        2 * np.cos(2 * np.pi * ms36 * float(a1_c)),
        2 * np.cos(2 * np.pi * (0.5 + ms36 * float(a2_c))),
    )
    _, u36_np = eigh_tridiagonal(
        v36_c,
        np.ones(len(v36_c) - 1),
        select="i",
        select_range=(len(v36_c) - 1, len(v36_c) - 1),
    )
    u36_int = [int(round(float(u36_np[i, 0]) * 10**8)) for i in range(len(v36_c))]
    u36_arb = [arb(c) for c in u36_int]
    n36_2 = sum(c * c for c in u36_arb)
    e36_in_lb = arb(10)
    for i in range(4):
        for j in range(4):
            u1_sub = box_arb(
                -r_inner + 2 * r_inner * Fraction(i, 4),
                -r_inner + 2 * r_inner * Fraction(i + 1, 4),
            )
            u2_sub = box_arb(
                -r_inner + 2 * r_inner * Fraction(j, 4),
                -r_inner + 2 * r_inner * Fraction(j + 1, 4),
            )
            num = arb(0)
            for idx, m in enumerate(range(-l_small, l_small + 1)):
                if m % 2 == 0:
                    vm = 2 * (two_pi * (u1_sub + m * a1_box)).cos()
                else:
                    vm = 2 * (two_pi * (half + u2_sub + m * a2_box)).cos()
                num += vm * u36_arb[idx] * u36_arb[idx]
                if idx + 1 < len(u36_arb):
                    num += 2 * u36_arb[idx] * u36_arb[idx + 1]
            lb_sub = arb_lower(num / n36_2)
            if lb_sub < e36_in_lb:
                e36_in_lb = lb_sub
    require(e36_in_lb > e_low36_arb, f"E_36 on inner square {e36_in_lb} <= 3.483")

    # Collar [2, 100] and [-100, -2] at E_cut = 3.4855 on [-1e-4, 1e-4]^2 x Q
    r_tiny_s0 = Fraction(1, 10000)
    u_s0 = box_arb(-r_tiny_s0, r_tiny_s0)
    g_col100_max = arb(0)
    for n1, n2 in [(2, l_0), (-l_0, -2)]:
        v_hi = pot_upper_bounds(n1, n2, u_s0, half + u_s0, a1_box, a2_box, two_pi)
        diag_a = [e_cut_arb - vh for vh in v_hi]
        ok, _, e_vec = m_matrix_ldlt(diag_a)
        require(ok, f"Collar [{n1},{n2}] not SPD at E_cut")
        g = 1 / e_vec[0]
        for i in range(1, len(e_vec)):
            g /= e_vec[i]
        gu = arb_upper(g)
        if gu > g_col100_max:
            g_col100_max = gu
    require(
        g_col100_max.log() < arb("-96.0"),
        f"Collar [2,100] log too large: {g_col100_max.log()}",
    )

    print(
        f"Check 2 PASS: E_0(ox) >= {float(e0_lb_global):.6f} > 3.486; L_Herman(3.45) >= {float(arb_lower(l_herman)):.6f} > 0.5; "
        f"E_36(inner) >= {float(e36_in_lb):.6f} > 3.483; G_col36 <= {float(g_col36_max):.3e}; "
        f"G_wing36 <= {float(g_wing36_max):.3f}; log G_col100 <= {float(arb_upper(g_col100_max.log())):.2f}"
    )

    # =========================================================================
    # CHECK 3: Adaptive quadtree on T^2 \ U_bulk(0.034) at L_bulk = 20
    # =========================================================================
    gamma_b_frac = Fraction(68, 100)
    m_bulk_frac = Fraction(120, 1)
    gamma_b = frac_to_arb(gamma_b_frac)
    m_bulk = frac_to_arb(m_bulk_frac)
    m_glued = 2 * m_bulk  # 240
    exp_g = [(gamma_b * k).exp() for k in range(2 * l_bulk + 3)]

    def box_inside_u_bulk(
        y1_l: Fraction, y1_h: Fraction, y2_l: Fraction, y2_h: Fraction
    ) -> bool:
        for k in range(-(l_bulk // 2), (l_bulk // 2) + 1):
            if k >= 0:
                s1_l, s1_h = y1_l + 2 * k * a1_lo, y1_h + 2 * k * a1_hi
                s2_l = y2_l - Fraction(1, 2) + 2 * k * a2_lo
                s2_h = y2_h - Fraction(1, 2) + 2 * k * a2_hi
            else:
                s1_l, s1_h = y1_l + 2 * k * a1_hi, y1_h + 2 * k * a1_lo
                s2_l = y2_l - Fraction(1, 2) + 2 * k * a2_hi
                s2_h = y2_h - Fraction(1, 2) + 2 * k * a2_lo
            m1 = (s1_l + s1_h) / 2
            n1 = (2 * m1.numerator + m1.denominator) // (2 * m1.denominator)
            d1 = max(abs(s1_l - n1), abs(s1_h - n1))
            if d1 >= r_peak:
                continue
            m2 = (s2_l + s2_h) / 2
            n2 = (2 * m2.numerator + m2.denominator) // (2 * m2.denominator)
            d2 = max(abs(s2_l - n2), abs(s2_h - n2))
            if d2 < r_peak:
                return True
        return False

    def check_bulk_box(
        y1_l: Fraction, y1_h: Fraction, y2_l: Fraction, y2_h: Fraction
    ) -> bool:
        y1_b = box_arb(y1_l, y1_h)
        y2_b = box_arb(y2_l, y2_h)
        v_hi = pot_upper_bounds(-l_bulk, l_bulk, y1_b, y2_b, a1_box, a2_box, two_pi)
        diag_a = [e_cut_arb - vh for vh in v_hi]
        ok, d_vec, e_vec = m_matrix_ldlt(diag_a)
        if not ok:
            return False
        n = len(diag_a)
        # Boundary contraction for all interior sites at distance >= l_bulk - 1
        # (accommodating odd sites inside even-centered blocks 2m + [-l_bulk, l_bulk])
        g_i0 = 1 / e_vec[0]
        for i in range(1, n):
            g_i0 = g_i0 / e_vec[i]
            if i >= l_bulk - 1 and not (4 * g_i0 * exp_g[i + 1] < 1):
                return False
        g_in = 1 / d_vec[n - 1]
        for i in range(n - 2, -1, -1):
            g_in = g_in / d_vec[i]
            dist_r = (n - 1) - i
            if dist_r >= l_bulk - 1 and not (4 * g_in * exp_g[dist_r + 1] < 1):
                return False
        for i in range(n):
            gii = 1 / (d_vec[i] + e_vec[i] - diag_a[i])
            if not (gii < m_bulk):
                return False
            g = gii
            for j in range(i + 1, n):
                g = g / e_vec[j]
                if not (g * exp_g[j - i] < m_bulk):
                    return False
        return True

    n0_grid = 16
    stack = []
    for i in range(n0_grid):
        for j in range(n0_grid):
            stack.append(
                (
                    Fraction(i, n0_grid),
                    Fraction(i + 1, n0_grid),
                    Fraction(j, n0_grid),
                    Fraction(j + 1, n0_grid),
                    0,
                )
            )
    n_passed = 0
    n_excluded = 0
    max_depth = 0
    while stack:
        y1_l, y1_h, y2_l, y2_h, depth = stack.pop()
        if depth > max_depth:
            max_depth = depth
        if box_inside_u_bulk(y1_l, y1_h, y2_l, y2_h):
            n_excluded += 1
            continue
        if check_bulk_box(y1_l, y1_h, y2_l, y2_h):
            n_passed += 1
            continue
        require(depth < 8, f"Bulk quadtree failed at depth {depth}")
        y1_m, y2_m = (y1_l + y1_h) / 2, (y2_l + y2_h) / 2
        stack.append((y1_l, y1_m, y2_l, y2_m, depth + 1))
        stack.append((y1_m, y1_h, y2_l, y2_m, depth + 1))
        stack.append((y1_l, y1_m, y2_m, y2_h, depth + 1))
        stack.append((y1_m, y1_h, y2_m, y2_h, depth + 1))

    print(
        f"Check 3 PASS: bulk quadtree at L_bulk={l_bulk} certified (gamma_b=0.68, M_bulk=120, M_glued=240); "
        f"passed={n_passed}, excluded={n_excluded}, max_depth={max_depth}"
    )

    # =========================================================================
    # CHECK 4: Peak gap at L_0=100, inner Hessian at L_small=36, outer annulus
    # =========================================================================
    # 4a: Spectral gap of h_{[-100,100]}(ox; alpha) >= 0.096 across Q
    gap100_cut = frac_to_arb(Fraction(339, 100))
    delta100_lb = frac_to_arb(e_lo - Fraction(339, 100))
    n_q_gap = 16
    for iq in range(n_q_gap):
        for jq in range(n_q_gap):
            q1_l = a1_lo + (a1_hi - a1_lo) * Fraction(iq, n_q_gap)
            q1_h = a1_lo + (a1_hi - a1_lo) * Fraction(iq + 1, n_q_gap)
            q2_l = a2_lo + (a2_hi - a2_lo) * Fraction(jq, n_q_gap)
            q2_h = a2_lo + (a2_hi - a2_lo) * Fraction(jq + 1, n_q_gap)
            v_hi = pot_upper_bounds(
                -l_0, l_0, arb(0), half, box_arb(q1_l, q1_h), box_arb(q2_l, q2_h), two_pi
            )
            neg = count_neg_pivots([gap100_cut - vh for vh in v_hi])
            require(neg is not None and neg <= 1, f"Gap100 failed at ({iq},{jq}): neg={neg}")

    # 4b: Concavity -Hess(E_36)(ox + u; alpha) >= 24.2 * I and Delta_36 >= 0.20 on [-0.006, 0.006]^2 x Q
    nu36_target = frac_to_arb(Fraction(242, 10))
    gap36_try = frac_to_arb(Fraction(20, 100))
    require(gap36_try > delta100_lb, "Delta_36 bound must exceed Delta_100 bound")

    def certify_hess36_box(
        u1_l: Fraction, u1_h: Fraction, u2_l: Fraction, u2_h: Fraction
    ) -> arb:
        u1_c, u2_c = (u1_l + u1_h) / 2, (u2_l + u2_h) / 2
        n = 2 * l_small + 1
        ms = np.arange(-l_small, l_small + 1)
        vc = np.where(
            ms % 2 == 0,
            2.0 * np.cos(2.0 * np.pi * (float(u1_c) + ms * float(a1_c))),
            2.0 * np.cos(2.0 * np.pi * (0.5 + float(u2_c) + ms * float(a2_c))),
        )
        w_np, u_np = eigh_tridiagonal(
            vc, np.ones(n - 1), select="i", select_range=(n - 1, n - 1)
        )
        ec_f = float(w_np[0])
        psi_f = u_np[:, 0]
        d1v_f = np.where(
            ms % 2 == 0,
            -4.0 * np.pi * np.sin(2.0 * np.pi * (float(u1_c) + ms * float(a1_c))),
            0.0,
        )
        d2v_f = np.where(
            ms % 2 != 0,
            -4.0 * np.pi * np.sin(2.0 * np.pi * (0.5 + float(u2_c) + ms * float(a2_c))),
            0.0,
        )
        rhs1 = d1v_f * psi_f - np.dot(psi_f, d1v_f * psi_f) * psi_f
        rhs2 = d2v_f * psi_f - np.dot(psi_f, d2v_f * psi_f) * psi_f
        hc_dense = (
            np.diag(vc) + np.diag(np.ones(n - 1), 1) + np.diag(np.ones(n - 1), -1)
        )
        m_sys = ec_f * np.eye(n) - hc_dense + np.outer(psi_f, psi_f)
        z1_f = np.linalg.solve(m_sys, rhs1)
        z2_f = np.linalg.solve(m_sys, rhs2)
        z1_f -= np.dot(psi_f, z1_f) * psi_f
        z2_f -= np.dot(psi_f, z2_f) * psi_f

        psi_a = [arb(float(x)) for x in psi_f]
        pnorm = arb_norm2(psi_a).sqrt()
        psi_a = [x / pnorm for x in psi_a]
        z1_a = [arb(float(x)) for x in z1_f]
        z2_a = [arb(float(x)) for x in z2_f]
        c1, c2 = arb_dot(psi_a, z1_a), arb_dot(psi_a, z2_a)
        z1_a = [z - c1 * p for z, p in zip(z1_a, psi_a)]
        z2_a = [z - c2 * p for z, p in zip(z2_a, psi_a)]

        u1_b, u2_b = box_arb(u1_l, u1_h), box_arb(u2_l, u2_h)
        v_b, d1_b, d2_b, d11_b, d22_b, v_hi = [], [], [], [], [], []
        for m in range(-l_small, l_small + 1):
            if m % 2 == 0:
                ang = two_pi * (u1_b + m * a1_box)
                c, s = ang.cos(), ang.sin()
                vm = 2 * c
                v_b.append(vm)
                v_hi.append(arb_upper(vm))
                d1_b.append(-four_pi * s)
                d2_b.append(arb(0))
                d11_b.append(-eight_pi2 * c)
                d22_b.append(arb(0))
            else:
                ang = two_pi * (half + u2_b + m * a2_box)
                c, s = ang.cos(), ang.sin()
                vm = 2 * c
                v_b.append(vm)
                v_hi.append(arb_upper(vm))
                d1_b.append(arb(0))
                d2_b.append(-four_pi * s)
                d11_b.append(arb(0))
                d22_b.append(-eight_pi2 * c)

        hpsi_b = arb_tridiag_mv(v_b, psi_a)
        e_ray_b = arb_dot(psi_a, hpsi_b)
        e_ray_mid = e_ray_b.mid()
        e_ray_lo = arb_lower(e_ray_b)
        r_box = arb_vec_l2_upper(
            [hp - e_ray_mid * p for hp, p in zip(hpsi_b, psi_a)]
        )

        lam_cut = e_ray_lo - gap36_try
        neg = count_neg_pivots([lam_cut - vh for vh in v_hi])
        require(neg is not None and neg <= 1, "Gap36 inertia failed")
        delta_lo = e_ray_lo - lam_cut
        eta_dk = e_ray_mid - lam_cut
        require(r_box < eta_dk / 2, "Residual too large in Hess36")

        e_b = arb(e_ray_mid, r_box)
        d_psi = arb_upper(arb(2).sqrt() * r_box / eta_dk)

        def quad_diag_upper(d_mat: list) -> arb:
            d_psi_vec = [d * p for d, p in zip(d_mat, psi_a)]
            base = arb_dot(psi_a, d_psi_vec)
            err = (
                2 * arb_vec_l2_upper(d_psi_vec) * d_psi
                + eight_pi2 * (d_psi * d_psi)
            )
            return arb_upper(base + err)

        a11_first = quad_diag_upper(d11_b)
        a22_first = quad_diag_upper(d22_b)

        w_bs = [d1_b, d2_b]
        zs = [z1_a, z2_a]
        az_list = []
        for k in range(2):
            hz = arb_tridiag_mv(v_b, zs[k])
            az_list.append([e_b * z - hzi for z, hzi in zip(zs[k], hz)])

        r_norms = []
        for j in range(2):
            wp_j = [w * p for w, p in zip(w_bs[j], psi_a)]
            c_j = arb_dot(psi_a, wp_j).mid()
            r0 = [wp - c_j * p - az for wp, p, az in zip(wp_j, psi_a, az_list[j])]
            rn = arb_vec_l2_upper(r0) + (four_pi + abs(c_j)) * d_psi
            r_norms.append(arb_upper(rn))

        m2 = [[None, None], [None, None]]
        for j in range(2):
            wp_j = [w * p for w, p in zip(w_bs[j], psi_a)]
            wj_mean = arb_upper(abs(arb_dot(psi_a, wp_j)) + 2 * four_pi * d_psi)
            for k in range(2):
                base_wz = arb_dot(wp_j, zs[k])
                wz_jk = [w * z for w, z in zip(w_bs[j], zs[k])]
                orth_k = arb_upper(abs(arb_dot(psi_a, zs[k])))
                err_wz = (
                    arb_vec_l2_upper(wz_jk) * d_psi
                    + wj_mean * (arb_norm2(zs[k]).sqrt() * d_psi + orth_k)
                )
                wz_b = arb(base_wz.mid(), base_wz.rad() + arb_upper(err_wz))
                zaz = arb_dot(zs[j], az_list[k])
                m2[j][k] = 2 * (2 * wz_b - zaz)

        res_add = 2 * (r_norms[0] ** 2 + r_norms[1] ** 2) / delta_lo
        h11_u = arb_upper(a11_first + m2[0][0] + res_add)
        h22_u = arb_upper(a22_first + m2[1][1] + res_add)
        h12_u = arb_upper(abs((m2[0][1] + m2[1][0]) / 2))
        lam_max = arb_upper(
            ((h11_u + h22_u) + ((h11_u - h22_u) ** 2 + 4 * h12_u**2).sqrt()) / 2
        )
        return lam_max

    n_h_grid = 12
    worst_hess36 = arb("-1000")
    for i in range(n_h_grid):
        for j in range(n_h_grid):
            u1_l = -r_inner + 2 * r_inner * Fraction(i, n_h_grid)
            u1_h = -r_inner + 2 * r_inner * Fraction(i + 1, n_h_grid)
            u2_l = -r_inner + 2 * r_inner * Fraction(j, n_h_grid)
            u2_h = -r_inner + 2 * r_inner * Fraction(j + 1, n_h_grid)
            lam = certify_hess36_box(u1_l, u1_h, u2_l, u2_h)
            require(lam < -nu36_target, f"Hess36 failed at ({i},{j}): lam={lam}")
            if lam > worst_hess36:
                worst_hess36 = lam

    # 4c: Outer annulus ([-0.034, 0.034]^2 \ (-0.006, 0.006)^2) x Q:
    # Certify sup spec(h_{[-100,100]}(ox + u; alpha)) < inf_Q E_0(alpha) - 1e-5 via M-matrix LDL^T
    ann_margin = frac_to_arb(Fraction(1, 100000))
    e_ann_cut = e0_lb_global - ann_margin
    ann_stack = [
        (-r_peak, -r_inner, -r_peak, r_peak, 0),
        (r_inner, r_peak, -r_peak, r_peak, 0),
        (-r_inner, r_inner, -r_peak, -r_inner, 0),
        (-r_inner, r_inner, r_inner, r_peak, 0),
    ]
    n_ann_boxes = 0
    ann_max_d = 0
    while ann_stack:
        u1_l, u1_h, u2_l, u2_h, d = ann_stack.pop()
        if d > ann_max_d:
            ann_max_d = d
        v_hi = pot_upper_bounds(
            -l_0, l_0, box_arb(u1_l, u1_h), half + box_arb(u2_l, u2_h), a1_box, a2_box, two_pi
        )
        ok, _, _ = m_matrix_ldlt([e_ann_cut - vh for vh in v_hi])
        if ok:
            n_ann_boxes += 1
            continue
        require(d < 18, f"Outer annulus failed at d={d}")
        if (u1_h - u1_l) >= (u2_h - u2_l):
            u1_m = (u1_l + u1_h) / 2
            ann_stack.append((u1_l, u1_m, u2_l, u2_h, d + 1))
            ann_stack.append((u1_m, u1_h, u2_l, u2_h, d + 1))
        else:
            u2_m = (u2_l + u2_h) / 2
            ann_stack.append((u1_l, u1_h, u2_l, u2_m, d + 1))
            ann_stack.append((u1_l, u1_h, u2_m, u2_h, d + 1))

    print(
        f"Check 4 PASS: Delta_100 >= {float(delta100_lb):.4f}; "
        f"-Hess(E_36) >= 24.2*I on [-0.006,0.006]^2 (worst={float(worst_hess36):.3f}); "
        f"outer annulus E_100 < E_0 - 1e-5 certified ({n_ann_boxes} boxes, max_d={ann_max_d})"
    )

    # =========================================================================
    # CHECK 5: Exact arb transfer L_small=36 -> L_0=100 on [-0.006, 0.006]^2
    # =========================================================================
    psi36_bd = arb_upper(g_col36_max * (1 + g_wing36_max))
    tail_mass_36 = arb_upper(wing36_l2_sum * (psi36_bd**2))
    require(tail_mass_36 < half, f"Tail mass at L=36->100 too large: {tail_mass_36}")

    eta_init = arb_upper(4 * g_wing36_max * (psi36_bd**2))
    r_hol_100 = min(frac_to_arb(Fraction(1, 100)), delta100_lb / 52)
    m3_100 = arb_upper(24 * delta100_lb / (r_hol_100**3))
    t_opt_init = (6 * eta_init / m3_100) ** (arb(1) / 3)
    require(
        t_opt_init < min(frac_to_arb(r_inner), r_hol_100 / 2),
        "t_opt_init out of range",
    )
    dh_init = arb_upper(2 * (m3_100 ** (arb(2) / 3)) * (eta_init ** (arb(1) / 3)))
    nu_0_lb = arb_lower(nu36_target - dh_init)
    require(nu_0_lb > arb("24.1"), f"nu_0_lb={nu_0_lb} <= 24.1")

    nu_0 = arb(24)
    rho_init = min(r_hol_100 / 2, (3 * nu_0) / (2 * m3_100))
    nu_reg2 = arb_lower(nu36_target / 2 - eta_init / (rho_init**2))
    require(nu_reg2 > nu_0 / 4, f"Region 2 transfer failed: {nu_reg2}")
    print(
        f"Check 5 PASS: L=36 -> L_0=100 transfer: tail_mass <= {float(tail_mass_36):.3e}, "
        f"eta_init <= {float(eta_init):.3e}, dH <= {float(dh_init):.4f}, "
        f"-Hess(E_100)(ox) >= {float(nu_0_lb):.4f}*I > 24*I"
    )

    # =========================================================================
    # CHECK 6: Exact arb verification of bootstrap + scales s=0..2 + J(s) (s>=3)
    # =========================================================================
    c_t = Fraction(11, 10)  # 1.1
    ls = [100, 2000]
    for _ in range(5):
        l_prev = ls[-1]
        val = (arb(l_prev) ** frac_to_arb(Fraction(135, 100))) / 2
        k_next = int(math.ceil(float(arb_upper(val))))
        require(
            arb(2 * k_next) >= arb(l_prev) ** frac_to_arb(Fraction(135, 100)),
            "Scale power lower check",
        )
        require(
            arb(2 * k_next) < arb(l_prev) ** frac_to_arb(Fraction(135, 100)) + 2,
            "Scale power upper check",
        )
        ls.append(2 * k_next)

    a_sim_a = frac_to_arb(a_sim)
    eps_list = []
    for s in range(len(ls) - 1):
        m_max_f = Fraction(1, 2) * (1 + c_t) * ls[s + 1] + Fraction(1, 2) * c_t * ls[s]
        m_max = m_max_f.numerator // m_max_f.denominator
        eps_list.append(a_sim_a / (frac_to_arb(Fraction(201, 100)) * arb(m_max)))

    require(eps_list[0] < frac_to_arb(r_inner), "eps_0 >= r_inner")
    nu_cur = arb(24)
    delta_0 = (nu_cur / 16) * (eps_list[0] ** 2)
    require(4 * delta_0 < ann_margin, "4*delta_0 >= 1e-5")
    require(e0_lb_global - delta_0 > e_cut_arb, "E_0 - delta_0 <= E_cut")
    require(delta_0 / 2 < delta100_lb, "Delta_1 >= Delta_0")

    # Bootstrap L_bulk=20 -> L_0=100:
    # Core C = [2r_0 - 1, 2r_0 + 1] (w_core = 2), collar distance d_col = L_0 - 1 = 99
    cond_boot = arb_upper(2 * m_glued * (-gamma_b * (l_0 - 1)).exp() / (3 * delta_0))
    require(cond_boot < arb("0.25"), f"Bootstrap contraction failed: {cond_boot}")
    gmax_0 = max(m_glued, 2 / (3 * delta_0))
    log_m_cur = arb_upper(
        (4 * (m_glued**2) * gmax_0 * (gamma_b * (2 + 2)).exp()).log()
    )
    gamma_cur = gamma_b

    # Mixed-block s=0 wing bound on [2r_0+2, 2r_0+180]
    tail_101 = arb_upper(m_glued * (-gamma_b * 79).exp() * 2 * log_m_cur.exp())
    require(tail_101 < arb(1), f"Wing tail at 101 failed: {tail_101}")
    g101_ub = m_glued + 1  # 241

    # Verify steps s = 0, 1, 2 (producing scale L_3 = 1,037,852) in exact arb
    delta_prev = None
    for s in range(3):
        l_s = ls[s]
        l_next = ls[s + 1]
        eps_s = eps_list[s]
        eps_next = eps_list[s + 1]
        delta_s = (nu_cur / 16) * (eps_s**2)
        # Auxiliary margin tilde_delta_{s+1} = (nu_s/16)*eps_{s+1}^2 >= delta_{s+1};
        # upward M-matrix monotonicity (Lemma 3.1(1)) transfers decay to E_{s+1}^test
        delta_next = (nu_cur / 16) * (eps_next**2)
        if delta_prev is not None:
            require(delta_s < delta_prev / 4, f"delta did not shrink by 4x at s={s}")

        gamma_next = arb_lower(gamma_cur - (arb(4).log() + log_m_cur + gamma_cur) / l_s)
        require(gamma_next > arb("0.23"), f"gamma dropped too low at s={s}: {gamma_next}")

        if s == 0:
            w_core = 2
            term1 = m_glued * (-99 * gamma_b).exp()
            term2 = m_glued * (-79 * gamma_b).exp() * (2 * log_m_cur.exp() * (-179 * gamma_next).exp())
            g_col_s0_wr = arb_upper(term1 + term2)
            kappa_s = arb_upper(2 * g_col_s0_wr / (3 * delta_next))
            log_kappa = arb_upper(kappa_s.log())
            require(kappa_s < arb("0.25"), f"s=0 contraction failed: {kappa_s}")
        else:
            q_s = (int(c_t * l_s) // 2) + 1
            require(2 * q_s > c_t * l_s, "2*q_s <= c_T*L_s")
            r_core = 2 * q_s - l_s - 1
            w_core = 2 * r_core
            d_col = l_s - r_core
            log_kappa = arb_upper(
                arb(4).log() + log_m_cur - (3 * delta_next).log() - gamma_next * d_col
            )
            require(log_kappa < arb("-1.5"), f"Contraction failed at s={s}: {log_kappa}")

        log_gmax = arb_upper(arb(2).log() + max(log_m_cur, -(3 * delta_next).log()))
        log_m_next = arb_upper(
            arb(16).log() + 2 * log_m_cur + log_gmax + gamma_next * (w_core + 2)
        )

        if s == 0:
            require(eps_next < frac_to_arb(r_tiny_s0), "eps_1 >= 1e-4")
            log_psi_bd = arb_upper(g_col100_max.log() + (1 + g101_ub).log())
            log_tail_mass = arb_upper(
                arb(8).log() + 2 * log_m_cur - (1 - (-2 * gamma_next).exp()).log() + 2 * log_psi_bd
            )
            log_eta = arb_upper(arb(4).log() + g101_ub.log() + 2 * log_psi_bd)
        else:
            log_psi_bd = arb_upper(arb(2).log() + log_m_cur - gamma_next * (d_col - 1))
            log_tail_mass = arb_upper(
                arb(8).log() + 2 * log_m_cur - (1 - (-2 * gamma_next).exp()).log() + 2 * log_psi_bd
            )
            log_eta = arb_upper(
                arb(32).log() + 3 * log_m_cur - 2 * gamma_next * (d_col - 1)
            )
        require(log_tail_mass < arb(-2), f"Tail mass too large at s={s}: {log_tail_mass}")
        require(
            arb(2).log() + log_eta < (delta_s / 2).log(),
            f"Gap preservation failed at s={s}",
        )

        delta_gap_next = delta_s / 2
        r_hol_next = min(frac_to_arb(Fraction(1, 100)), delta_gap_next / 52)
        log_m3_next = arb_upper((24 * delta_gap_next).log() - 3 * r_hol_next.log())

        log_t_opt = arb_upper((arb(6).log() + log_eta - log_m3_next) / 3)
        require(
            log_t_opt < arb_lower(min(eps_next, r_hol_next / 2).log()),
            f"t_opt out of range at s={s}",
        )

        log_dh = arb_upper(
            arb(2).log() + (arb(2) / 3) * log_m3_next + (arb(1) / 3) * log_eta
        )
        dh_s = arb_upper(log_dh.exp())

        nu_after_h = arb_lower(nu_cur - dh_s)
        log_rho = arb_lower(
            min((r_hol_next / 2).log(), (3 * nu_after_h / 2).log() - log_m3_next)
        )
        log_dnu2 = arb_upper(arb(4).log() + log_eta - 2 * log_rho)
        dnu2_s = arb_upper(log_dnu2.exp())

        nu_next = arb_lower(nu_cur - dh_s - dnu2_s)
        require(nu_next > arb("23.9"), f"nu dropped too low at s={s}: {nu_next}")

        print(
            f"  Step s={s} (L={l_s}->{l_next}): gamma={float(gamma_next):.4f}, logM={float(log_m_next):.1f}, "
            f"log_kappa={float(log_kappa):.1f}, log_eta={float(log_eta):.1f}, "
            f"log_dH={float(log_dh):.1f}, log_dnu2={float(log_dnu2):.1f}, nu={float(nu_next):.4f}"
        )
        gamma_cur = gamma_next
        log_m_cur = log_m_next
        nu_cur = nu_next
        delta_prev = delta_s

    # Verify closed analytic invariant J(3) at s = 3 (L_3 = ls[3] = 1,037,852):
    #   (1) L_s >= 10^6,
    #   (2) 0.22 + 0.14 * L_s^{-0.15} <= gamma_s <= 0.30,
    #   (3) log M_s <= 0.05 * L_s^{0.85},
    #   (4) 23.5 + 1 / L_s <= nu_s <= 24.
    l_3 = arb(ls[3])
    require(l_3 >= arb(10**6), "L_3 < 10^6")
    gamma_j3 = arb("0.22") + arb("0.14") * (l_3 ** arb("-0.15"))
    logm_j3 = arb("0.05") * (l_3 ** arb("0.85"))
    nu_j3 = arb("23.5") + 1 / l_3
    require(gamma_cur >= gamma_j3 and gamma_cur <= arb("0.30"), f"J(3) gamma failed: {gamma_cur}")
    require(log_m_cur <= logm_j3, f"J(3) logM failed: {log_m_cur} > {logm_j3}")
    require(nu_cur >= nu_j3 and nu_cur <= arb(24), f"J(3) nu failed: {nu_cur}")

    # Verify ALL threshold inequalities (A)-(H) proving J(s) => J(s+1) for every L >= 10^6:
    l_min = arb(10**6)
    log_lmin = l_min.log()
    # (A) Scale growth L_{s+1} >= L^{1.35} > 100 * L, L_{s+1} < 1.0001 * L^{1.35}, L_{s+2} < 1.0003 * L^{1.8225}
    require(l_min ** arb("0.35") > arb(100), "(A) L^{0.35} <= 100")
    require(2 / (l_min ** arb("1.35")) < arb("0.0001"), "(A) L_{s+1} ratio")
    require((arb("1.0001") ** arb("1.35")) + 2 / (l_min ** arb("1.8225")) < arb("1.0003"), "(A) L_{s+2} ratio")
    # (B) gamma_{s+1} >= 0.22 + 0.14 * L_{s+1}^{-0.15}
    require(arb("0.05") + (arb(4).log() + arb("0.30")) / (l_min ** arb("0.85")) < arb("0.06"), "(B) gamma drop")
    require(arb("0.14") * (1 - (arb(100) ** arb("-0.15"))) > arb("0.06"), "(B) gamma series")
    # (C) eps and delta constants
    require(arb("1.05") * arb("1.0001") + arb("0.55") / 100 < arb("1.06"), "(C) m_max(s) ratio")
    require(arb("1.05") * arb("1.0003") + arb("0.55") * arb("1.0001") / (l_min ** arb("0.4725")) < arb("1.07"), "(C) m_max(s+1) ratio")
    require(arb("0.20") / (arb("2.01") * arb("1.07")) > arb("0.09"), "(C) eps lower const")
    require((3 * arb("23.5") / 16) * (arb("0.09") ** 2) > arb("0.035"), "(C) 3*delta const")
    require(-arb("0.035").log() < arb(4), "(C) -log(3*delta) const")
    require((arb("23.5") / 32) * (arb("0.09") ** 2) > arb("0.005"), "(C) Delta_gap const")
    require(-arb("0.005").log() < arb(6), "(C) -log(Delta_gap) const")
    # (D) 1-bad-block contraction log_kappa <= -0.18 * L < -log 4
    lhs_d = (arb(4).log() + arb("0.05") * (l_min ** arb("0.85")) + 4 + arb("3.65") * log_lmin + arb("0.22")) / l_min
    require(lhs_d < arb("0.22") * arb("0.9") - arb("0.18"), "(D) contraction const")
    # (E) log M_{s+1} <= 0.08 * L <= 0.05 * L_{s+1}^{0.85}
    require(arb("0.05") * (l_min ** arb("0.85")) > 4 + arb("3.65") * log_lmin, "(E) max in G_max")
    lhs_e = (arb(32).log() + arb("0.15") * (l_min ** arb("0.85")) + arb("0.30") * (arb("0.20") * l_min + 4)) / l_min
    require(lhs_e < arb("0.08"), "(E) logM/L const")
    require(arb("0.05") * (l_min ** arb("0.1475")) > arb("0.08"), "(E) L^{0.1475} growth")
    # (F) Eigenvalue shift log_eta <= -0.36 * L, tail mass < 1/2, gap preservation 2*eta < Delta/2
    lhs_f = (arb(32).log() + arb("0.15") * (l_min ** arb("0.85")) + arb("0.88")) / l_min
    require(lhs_f < arb("0.44") * arb("0.9") - arb("0.36"), "(F) log_eta const")
    tail_f = (arb(32) / (1 - arb("-0.44").exp())).log() + arb("0.20") * (l_min ** arb("0.85")) + arb("0.88") - arb("0.44") * arb("0.9") * l_min
    require(tail_f < arb(-2), "(F) tail mass const")
    require(arb(2).log() - arb("0.36") * l_min < -(6 + arb("2.70") * log_lmin), "(F) gap pres")
    # (G) M3 and t_opt in range
    require((arb(24) * (arb(52) ** 3)).log() + 12 < arb(30), "(G) log M3 const")
    require(-(arb(104).log() + 6) > arb(-11), "(G) log r_hol/2 const")
    require((arb(6).log() - arb("0.36") * l_min) / 3 < -11 - arb("2.70") * log_lmin, "(G) t_opt range")
    # (H) Concavity loss dH + dnu2 <= 2*exp(-0.10*L) < 0.99/L <= 1/L - 1/L_{s+1}
    require(arb(2).log() + 20 + arb("3.60") * log_lmin - (arb("0.36") / 3) * l_min < -arb("0.10") * l_min, "(H) log dH")
    require(arb(4).log() + 60 + arb("10.80") * log_lmin - arb("0.36") * l_min < -arb("0.25") * l_min, "(H) log dnu2")
    require(2 * (-arb("0.10") * l_min).exp() < arb("0.99") / l_min, "(H) total concavity drop")

    print(
        f"Check 6 PASS: Bootstrap + steps s=0,1,2 + J(3) at L_3={ls[3]} + thresholds (A)-(H) certified "
        f"(gamma_3={float(gamma_cur):.4f} >= {float(arb_upper(gamma_j3)):.4f}, "
        f"logM_3={float(log_m_cur):.1f} <= {float(arb_lower(logm_j3)):.1f}, "
        f"nu_3={float(nu_cur):.4f} >= {float(arb_upper(nu_j3)):.4f})"
    )
    print("VERIFIED")


if __name__ == "__main__":
    main()
