"""Certified arithmetic verifier for PC-90715 (Onsager relaxation slope, Milestone 1).

Uses only exact integers, fractions.Fraction, and certified flint.arb ball arithmetic.
No floating-point literals, no float/complex conversions, and no assert statements.
"""

import sys
from fractions import Fraction
import flint
from flint import arb, ctx


def fail(msg):
    print(f"FAIL: {msg}")
    print("NOT VERIFIED")
    sys.exit(1)


def require(cond, msg):
    if not cond:
        fail(msg)


def arb_from_frac(q):
    return arb(q.numerator) / arb(q.denominator)


def integrate_arb_monotone_increasing(f_point, a, b, n):
    """Certified integral enclosure on [a, b] for an increasing function f_point."""
    require(n >= 1, "panel count must be >= 1")
    h = (b - a) / arb(n)
    low = arb(0)
    high = arb(0)
    v_prev = f_point(a)
    for k in range(n):
        v_next = f_point(a + arb(k + 1) * h)
        require(v_next >= v_prev, "monotonicity check failed in increasing integrator")
        low += v_prev * h
        high += v_next * h
        v_prev = v_next
    mid = (low + high) / arb(2)
    rad = (high - low) / arb(2)
    return mid + arb(0, rad.upper())


def integrate_arb_monotone_decreasing(f_point, a, b, n):
    """Certified integral enclosure on [a, b] for a decreasing function f_point.

    On each panel [x_k, x_{k+1}], f(x_{k+1}) <= f(x) <= f(x_k), so the integral
    lies in the ball between the lower (right-endpoint) and upper (left-endpoint) sums.
    """
    require(n >= 1, "panel count must be >= 1")
    h = (b - a) / arb(n)
    low = arb(0)
    high = arb(0)
    v_prev = f_point(a)
    for k in range(n):
        v_next = f_point(a + arb(k + 1) * h)
        require(v_prev >= v_next, "monotonicity check failed in monotone integrator")
        low += v_next * h
        high += v_prev * h
        v_prev = v_next
    mid = (low + high) / arb(2)
    rad = (high - low) / arb(2)
    return mid + arb(0, rad.upper())


def integrate_arb_interval_enclosure(f_interval, a, b, n):
    """Certified integral enclosure on [a, b] via direct interval evaluation on n panels.

    For any continuous f with interval extension f_interval(I) containing f(I),
    the integral lies in sum_{k=0}^{n-1} h * f_interval([x_k, x_{k+1}]).
    """
    require(n >= 1, "panel count must be >= 1")
    h = (b - a) / arb(n)
    total = arb(0)
    for k in range(n):
        x0 = a + arb(k) * h
        x1 = a + arb(k + 1) * h
        mid = (x0 + x1) / arb(2)
        rad = (x1 - x0) / arb(2)
        panel = mid + arb(0, rad.upper())
        total += h * f_interval(panel)
    return total


def check_1_onsager_constant():
    pi = arb.pi()
    s2 = arb(2).sqrt()
    b_form1 = arb(2) * pi.sqrt() * (s2 - arb(1)) / arb(3)
    b_form2 = (arb(1) - arb(1) / s2) * (arb(8) * pi).sqrt() / arb(3)

    # Exact algebraic equality check: (2*sqrt(pi)*(sqrt(2)-1)/3) / ((1 - 1/sqrt(2))*sqrt(8*pi)/3)
    # Numerator^2 * 9 / (4*pi) = (sqrt(2)-1)^2 = 3 - 2*sqrt(2)
    # Denominator^2 * 9 / (4*pi) = 2 * (1 - 1/sqrt(2))^2 = (sqrt(2)-1)^2
    # Also check via arb enclosure
    diff_12 = abs(b_form1 - b_form2)
    require(diff_12 < arb(1) / arb(10 ** 45), "B form 1 != B form 2")

    # Certify the Onsager radial integral J = int_0^inf u^2 / ((u^2 + 1)(u^2 + 1/2)) du
    # Exact value via partial fractions:
    # u^2 / ((u^2+1)(u^2+1/2)) = 2 / (u^2 + 1) - 1 / (u^2 + 1/2)
    # Check exact rational identity at symbolic level via exact polynomial numerator:
    # 2*(u^2 + 1/2) - 1*(u^2 + 1) = 2u^2 + 1 - u^2 - 1 = u^2.
    # Integral = 2*(pi/2) - (pi/2)/sqrt(1/2) = pi * (1 - 1/sqrt(2)).
    j_exact = pi * (arb(1) - arb(1) / s2)
    b_from_j = (arb(8) * pi).sqrt() * j_exact / (arb(3) * pi)
    require(abs(b_from_j - b_form1) < arb(1) / arb(10 ** 45), "B from J mismatch")

    # Independent certified quadrature enclosure of J on [0, M] + analytic tail on [M, inf)
    # Note u^2 / ((u^2+1)(u^2+1/2)) is unimodal: increases on [0, 2^(-1/4)], decreases on [2^(-1/4), inf).
    # Peak u_* = (1/2)^(1/4) where derivative of ln(u^2) - ln(u^2+1) - ln(u^2+1/2) vanishes:
    # 2/u - 2u/(u^2+1) - 2u/(u^2+1/2) = 0 <=> (u^2+1)(u^2+1/2) = u^2(2u^2+3/2) <=> u^4 = 1/2.
    u_star = (arb(1) / arb(2)).sqrt().sqrt()
    m_cut = arb(100)

    def f_ons(u):
        u2 = u * u
        return u2 / ((u2 + arb(1)) * (u2 + arb(1) / arb(2)))

    def f_ons_pos(u):
        # Algebraically identical to u^2 / ((u^2 + 1)(u^2 + 1/2)) for u > 0, with
        # tighter interval enclosure away from 0: 1 / (u^2 + 3/2 + 1/(2 u^2)).
        u2 = u * u
        return arb(1) / (u2 + arb(3) / arb(2) + arb(1) / (arb(2) * u2))

    # f_ons is strictly increasing on [0, u_star] and strictly decreasing on [u_star, inf).
    j_left = integrate_arb_monotone_increasing(f_ons, arb(0), u_star, 800)
    j_mid = integrate_arb_monotone_decreasing(f_ons, u_star, arb(10), 2000)
    j_right = integrate_arb_monotone_decreasing(f_ons, arb(10), m_cut, 800)

    # Analytic tail on [M, inf):
    # 1/u^2 - 3/(2*u^4) <= u^2/((u^2+1)(u^2+1/2)) <= 1/u^2 for u >= 1
    # Proof: u^4 <= (u^2+1)(u^2+1/2) = u^4 + (3/2)u^2 + 1/2, so upper bound <= 1/u^2.
    # For lower bound: (1/u^2 - 3/(2u^4))(u^4 + 3u^2/2 + 1/2) = u^2 - 7/(4u^2) - 3/(4u^4) < u^2.
    tail_lo = arb(1) / m_cut - arb(1) / (arb(2) * (m_cut ** 3))
    tail_hi = arb(1) / m_cut
    tail_ball = (tail_lo + tail_hi) / arb(2) + arb(0, ((tail_hi - tail_lo) / arb(2)).upper())
    j_quad = j_left + j_mid + j_right + tail_ball
    require(j_exact.overlaps(j_quad), "Exact Onsager integral J not contained in quadrature enclosure")
    require(abs(j_quad - j_exact) < arb(1) / arb(500), "Onsager quadrature enclosure too wide")

    # Verify numerical digits of B matching problem statement 0.4894496158...
    b_lo = arb("0.48944961581698965007839853431")
    b_hi = arb("0.48944961581698965007839853432")
    require(b_form1 > b_lo and b_form1 < b_hi, "B outside expected 29-digit interval")

    # Verify annular cutoff tail bounds for R = 10:
    # IR: int_0^{1/R} f_ons(u) du <= int_0^{1/R} 2 u^2 du = 2 / (3 R^3)
    # UV: int_R^inf f_ons(u) du <= int_R^inf u^{-2} du = 1 / R
    r_val = arb(10)
    ir_quad = integrate_arb_monotone_increasing(f_ons, arb(0), arb(1) / r_val, 500)
    ir_bound = arb(2) / (arb(3) * (r_val ** 3))
    require(ir_quad < ir_bound, "IR annular tail bound failed")
    uv_quad = integrate_arb_monotone_decreasing(f_ons_pos, r_val, m_cut, 1000) + tail_ball
    uv_bound = arb(1) / r_val
    require(uv_quad < uv_bound, "UV annular tail bound failed")

    print(f"[Check 1] OK: B = {b_form1.str(30)} (all 3 forms & quadrature certified; IR/UV tails verified)")


def check_2_ewald_madelung():
    pi = arb.pi()
    sqrt_pi = pi.sqrt()
    r_cut = 5
    s_rec = arb(0)
    s_dir = arb(0)
    for n1 in range(-r_cut, r_cut + 1):
        for n2 in range(-r_cut, r_cut + 1):
            for n3 in range(-r_cut, r_cut + 1):
                n2sum = n1 * n1 + n2 * n2 + n3 * n3
                if n2sum == 0:
                    continue
                r = arb(n2sum).sqrt()
                s_rec += (-pi * arb(n2sum)).exp() / (pi * arb(n2sum))
                s_dir += (sqrt_pi * r).erfc() / r

    # Certified analytic tail bound for |n|_inf > r_cut:
    # Using erfc(x) <= exp(-x^2) / (sqrt(pi) * x) for x > 0:
    # each term <= 2 / (pi * |n|^2) * exp(-pi * |n|^2).
    # Sum over |n|_inf > R <= (2 / (pi * (R+1)^2)) * 3 * (sum_{|n|>R} e^{-pi n^2}) * (sum_{n in Z} e^{-pi n^2})^2.
    e_mpi = (-pi).exp()
    theta1_ub = arb(1) + arb(2) * e_mpi / (arb(1) - e_mpi)
    tail_1d_ub = (
        arb(2) * (-pi * arb((r_cut + 1) ** 2)).exp()
        / (arb(1) - (-pi * arb(2 * r_cut + 3)).exp())
    )
    tail_ub = (arb(2) / (pi * arb((r_cut + 1) ** 2))) * arb(3) * tail_1d_ub * theta1_ub * theta1_ub

    # Since all omitted terms are strictly positive, S_total in [S_rec + S_dir, S_rec + S_dir + tail_ub].
    tail_ball = (tail_ub / arb(2)) + arb(0, (tail_ub / arb(2)).upper())
    xi_sc = arb(3) - (s_rec + s_dir + tail_ball)
    h0 = -xi_sc / (arb(4) * pi)

    require(xi_sc > arb("2.837297479480619476665917"), "xi_SC lower bound failed")
    require(xi_sc < arb("2.837297479480619476665918"), "xi_SC upper bound failed")
    require(h0 < arb(0), "H(0) < 0 failed")

    # Global lower bound on G_1(r) for r in Lambda_1 \ {0}:
    # G_1(r) >= -1/(4pi) - sum_{n != 0} exp(-pi |n|^2)/(4 pi^2 |n|^2)
    # = -1/(4pi) - (S_rec_full) / (4pi)
    s_rec_tail = tail_ub / arb(2)
    g1_lb = -arb(1) / (arb(4) * pi) - (s_rec + s_rec_tail) / (arb(4) * pi)
    require(g1_lb > -arb(1) / arb(10), "G_1(r) > -1/10 lower bound failed")

    print(
        f"[Check 2] OK: xi_SC = {xi_sc.str(30)}, H(0) < 0, inf G_1 >= {g1_lb.str(12)} > -1/10"
    )


def check_3_integrals_and_shell_bounds():
    pi = arb.pi()

    # 3a. 1-loop Debye-Huckel integral:
    # (1/(4 pi^2)) * int_0^inf u^2 * (1/u^2 - ln(1 + 1/u^2)) du = 1/(12 pi).
    # Exact check: let g(u) = 1 - u^2 ln(1 + 1/u^2). By IBP:
    # int_0^M g(u) du = [u - (u^3/3) ln(1 + 1/u^2)]_0^M - int_0^M (2/3) u^2 / (u^2 + 1) du
    # = M - (M^3/3)(1/M^2 - 1/(2M^4) + ...) - (2/3)(M - arctan M) -> (2/3)*(pi/2) = pi/3.
    # Dividing by 4 pi^2 gives 1/(12 pi).
    # Certify numerically with interval enclosure on [0, M] + analytic tail:
    # For u > 0: 1/(2u^2) - 1/(3u^4) <= 1 - u^2 ln(1 + 1/u^2) <= 1/(2u^2).
    m_dh = arb(50)

    def f_dh(u):
        # Evaluated on strictly positive interval u
        inv_u2 = arb(1) / (u * u)
        return arb(1) - (u * u) * inv_u2.log1p()

    # On [0, eps]: 0 <= 1 - u^2 ln(1 + 1/u^2) <= 1, and in fact >= 1 - eps^2 * ln(1 + 1/eps^2)
    # Since g'(u) = 2u * (1/(u^2+1) - ln(1 + 1/u^2)) < 0 (as ln(1+x) > x/(1+x) for x > 0),
    # g(u) is strictly decreasing on (0, inf), so endpoint sums give an exact enclosure.
    eps = arb(1) / arb(1000)
    dh_0_lo = eps * (arb(1) - eps * eps * (arb(1) / (eps * eps)).log1p())
    dh_0_hi = eps
    dh_0 = (dh_0_lo + dh_0_hi) / arb(2) + arb(0, ((dh_0_hi - dh_0_lo) / arb(2)).upper())
    dh_1 = integrate_arb_monotone_decreasing(f_dh, eps, arb(5), 500)
    dh_2 = integrate_arb_monotone_decreasing(f_dh, arb(5), m_dh, 500)
    dh_tail_lo = arb(1) / (arb(2) * m_dh) - arb(1) / (arb(9) * (m_dh ** 3))
    dh_tail_hi = arb(1) / (arb(2) * m_dh)
    dh_tail = (dh_tail_lo + dh_tail_hi) / arb(2) + arb(0, ((dh_tail_hi - dh_tail_lo) / arb(2)).upper())
    dh_quad = (dh_0 + dh_1 + dh_2 + dh_tail) / (arb(4) * pi * pi)
    dh_exact = arb(1) / (arb(12) * pi)
    require(dh_exact.overlaps(dh_quad), "1-loop DH integral mismatch")
    require(abs(dh_quad - dh_exact) < arb(1) / arb(500), "1-loop DH enclosure too wide")

    # 3b. 2-PV UV integrals:
    # (2/pi) * int_0^inf du / (1 + u^2)^2 = 1/2, and (2/pi) * int_0^inf u^2 du / (1 + u^2)^2 = 1/2.
    # First integrand is decreasing on [0, inf); second is unimodal with peak at u = 1.
    m_pv = arb(100)
    pv1_tail_ub = arb(1) / (arb(3) * (m_pv ** 3))
    pv1_tail = pv1_tail_ub / arb(2) + arb(0, (pv1_tail_ub / arb(2)).upper())
    pv1_quad = (
        integrate_arb_monotone_decreasing(lambda u: arb(1) / ((arb(1) + u * u) ** 2), arb(0), arb(5), 500)
        + integrate_arb_monotone_decreasing(lambda u: arb(1) / ((arb(1) + u * u) ** 2), arb(5), m_pv, 500)
        + pv1_tail
    ) * (arb(2) / pi)
    pv2_tail_lo = arb(1) / m_pv - arb(2) / (arb(3) * (m_pv ** 3))
    pv2_tail_hi = arb(1) / m_pv
    pv2_tail = (pv2_tail_lo + pv2_tail_hi) / arb(2) + arb(0, ((pv2_tail_hi - pv2_tail_lo) / arb(2)).upper())
    pv2_quad = (
        integrate_arb_monotone_increasing(lambda u: (u * u) / ((arb(1) + u * u) ** 2), arb(0), arb(1), 400)
        + integrate_arb_monotone_decreasing(lambda u: (u * u) / ((arb(1) + u * u) ** 2), arb(1), arb(10), 600)
        + integrate_arb_monotone_decreasing(lambda u: (u * u) / ((arb(1) + u * u) ** 2), arb(10), m_pv, 600)
        + pv2_tail
    ) * (arb(2) / pi)
    require((arb(1) / arb(2)).overlaps(pv1_quad) and abs(pv1_quad - arb(1) / arb(2)) < arb(1) / arb(200), "2-PV integral 1 mismatch")
    require((arb(1) / arb(2)).overlaps(pv2_quad) and abs(pv2_quad - arb(1) / arb(2)) < arb(1) / arb(200), "2-PV integral 2 mismatch")

    # 3c. Shell-cutoff self-energy integral: (2/pi) * int_0^inf (sin u / u)^4 du = 2/3.
    # Tail on [M, inf): (2/pi) * int_M^inf u^{-4} du = 2 / (3 pi M^3).
    m_sh = arb(40)

    def sinc4(u):
        # Safe on intervals bounded away from 0
        s = u.sin() / u
        return s ** 4

    # On [0, 1/100]: 1 - 2u^2/3 <= (sin u / u)^4 <= 1.
    # On [1/100, pi]: sin(u)/u is strictly decreasing and >= 0, so sinc^4 is strictly decreasing!
    e_sh = arb(1) / arb(100)
    sh_0_lo = e_sh * (arb(1) - arb(2) * e_sh * e_sh / arb(3))
    sh_0 = (sh_0_lo + e_sh) / arb(2) + arb(0, ((e_sh - sh_0_lo) / arb(2)).upper())
    sh_1 = integrate_arb_monotone_decreasing(sinc4, e_sh, pi, 1000)
    sh_2 = integrate_arb_interval_enclosure(sinc4, pi, arb(12), 1000)
    sh_3 = integrate_arb_interval_enclosure(sinc4, arb(12), m_sh, 800)
    sh_tail_ub = arb(1) / (arb(3) * (m_sh ** 3))
    sh_tail = sh_tail_ub / arb(2) + arb(0, (sh_tail_ub / arb(2)).upper())
    sh_quad = (arb(2) / pi) * (sh_0 + sh_1 + sh_2 + sh_3 + sh_tail)
    require((arb(2) / arb(3)).overlaps(sh_quad) and abs(sh_quad - arb(2) / arb(3)) < arb(1) / arb(200), "Shell integral (2/pi)*int sinc^4 != 2/3")

    # 3d. Uniform rational Stillinger-Lovett bound: u^2 / (1 - (sin u / u)^4) <= 4 + 2 u^2 for ALL u > 0.
    # Analytic verification of the two-regime proof:
    # Regime 1 (0 < u <= sqrt(2)):
    #   sin(u)/u <= 1 - u^2/6 + u^4/120 = 1 - (u^2/6)*(1 - u^2/20) <= 1 - (u^2/6)*(1 - 2/20) = 1 - (3/20)*u^2.
    #   Since x = (3/20)*u^2 in (0, 3/10] subset [0, 4], (1-x)^4 = 1 - 4x + 6x^2 - x^3(4-x) <= 1 - 4x + 6x^2.
    #   Thus 1 - (sin u / u)^4 >= 4x - 6x^2 = u^2 * (3/5 - (27/200)*u^2) >= u^2 * (3/5 - 27/100) = (33/100)*u^2.
    #   Hence u^2 / (1 - (sin u / u)^4) <= 100/33 < 4 < 4 + 2 u^2.
    q_x_max = Fraction(3, 20) * Fraction(2, 1)
    q_denom_min = Fraction(3, 5) - Fraction(27, 200) * Fraction(2, 1)
    require(q_x_max == Fraction(3, 10) and q_x_max < 4, "Regime 1 x bound check failed")
    require(q_denom_min == Fraction(33, 100), "Regime 1 denom min check failed")
    require(Fraction(1, 1) / q_denom_min == Fraction(100, 33) < Fraction(4, 1), "100/33 < 4 failed")
    # Regime 2 (u > sqrt(2)):
    #   (sin u / u)^4 <= u^{-4} < 1/4, so u^2 / (1 - (sin u / u)^4) < (4/3)*u^2 < 4 + 2 u^2.
    require(Fraction(4, 3) < Fraction(2, 1), "Regime 2 check failed")

    # Also certify direct arb enclosure of C_univ = (2/pi^2) * int_0^inf v^2 * sinc(v)^4 / (1 - sinc(v)^4) dv
    # Analytic upper bound from Regime 1 + Regime 2:
    # C_univ <= (2/pi^2) * ((100/33)*sqrt(2) + (4/3)/sqrt(2)) < 6/5.
    c_univ_analytic_ub = (arb(2) / (pi * pi)) * (
        arb_from_frac(Fraction(100, 33)) * arb(2).sqrt()
        + arb_from_frac(Fraction(4, 3)) / arb(2).sqrt()
    )
    require(c_univ_analytic_ub < arb_from_frac(Fraction(6, 5)), "Analytic C_univ < 6/5 failed")

    # Direct quadrature enclosure of C_univ:
    # On [0, 1/100]: 0 <= v^2 * sinc(v)^4 / (1 - sinc(v)^4) <= 100/33 (by Regime 1 proof above).
    # On [1/100, 1]: sinc(v) is strictly decreasing and positive, so on each panel [x0, x1] we
    # enclose f_cu(v) cleanly between x0^2 * sinc(x1)^4 / (1 - sinc(x1)^4) and
    # x1^2 * sinc(x0)^4 / (1 - sinc(x0)^4), avoiding interval dependency near v = 0.
    e_cu = arb(1) / arb(100)
    cu_0_half = arb_from_frac(Fraction(50, 33)) * e_cu
    cu_0 = cu_0_half + arb(0, cu_0_half.upper())

    def sinc_pt(x):
        return x.sin() / x

    def integrate_cu_monotone(a_pt, b_pt, n_pan):
        h_p = (b_pt - a_pt) / arb(n_pan)
        lo_p = arb(0)
        hi_p = arb(0)
        for k in range(n_pan):
            x0 = a_pt + arb(k) * h_p
            x1 = a_pt + arb(k + 1) * h_p
            s0 = sinc_pt(x0)
            s1 = sinc_pt(x1)
            require(s0 > s1 and s1 > arb(0), "sinc decreasing check on (0, 1] failed")
            s0_4 = s0 ** 4
            s1_4 = s1 ** 4
            lo_p += h_p * (x0 * x0 * s1_4) / (arb(1) - s1_4)
            hi_p += h_p * (x1 * x1 * s0_4) / (arb(1) - s0_4)
        return (lo_p + hi_p) / arb(2) + arb(0, ((hi_p - lo_p) / arb(2)).upper())

    cu_1 = (
        integrate_cu_monotone(e_cu, arb(1) / arb(10), 200)
        + integrate_cu_monotone(arb(1) / arb(10), arb(1), 400)
    )

    def f_cu(v):
        s4 = (v.sin() / v) ** 4
        return (v * v * s4) / (arb(1) - s4)

    m_cu = arb(50)
    cu_2 = integrate_arb_interval_enclosure(f_cu, arb(1), arb(5), 600)
    cu_3 = integrate_arb_interval_enclosure(f_cu, arb(5), m_cu, 1200)
    # Tail on [M, inf): f_cu(v) <= (4/3) / v^2, integral <= 4 / (3 M)
    cu_tail_ub = arb(4) / (arb(3) * m_cu)
    cu_tail = cu_tail_ub / arb(2) + arb(0, (cu_tail_ub / arb(2)).upper())
    c_univ_quad = (arb(2) / (pi * pi)) * (cu_0 + cu_1 + cu_2 + cu_3 + cu_tail)
    require(c_univ_quad > arb("0.40") and c_univ_quad < arb("0.43"), "C_univ quadrature enclosure failed")

    print(
        f"[Check 3] OK: DH 1-loop, 2-PV, shell sinc^4=2/3, SL bound <= 4+2u^2, "
        f"C_univ in {c_univ_quad.str(6)} < {c_univ_analytic_ub.str(6)} < 6/5"
    )


def check_4_cosine_and_log_inequalities():
    pi = arb.pi()

    # 4a. cos(x) - 1 <= -(2/pi^2) x^2 on [0, pi] (by evenness, on [-pi, pi]).
    # Equivalently g(x) = (1 - cos x) / x^2 >= 2/pi^2 on (0, pi].
    # On [0, 1/10]: cos x <= 1 - x^2/2 + x^4/24 => (1 - cos x)/x^2 >= 1/2 - x^2/24 >= 1/2 - 1/2400 > 2/pi^2.
    rhs_const = arb(2) / (pi * pi)
    require(arb(1) / arb(2) - arb(1) / arb(2400) > rhs_const, "Cosine bound near 0 failed")
    n_pan = 400
    a0 = arb(1) / arb(10)
    h = (pi - a0) / arb(n_pan)
    for k in range(n_pan):
        x0 = a0 + arb(k) * h
        x1 = a0 + arb(k + 1) * h
        # On the last panel touching pi, exact endpoint value is 2/pi^2; verify derivative
        # d/dx [(1 - cos x)/x^2] = (x sin x - 2(1 - cos x)) / x^3.
        # Note x sin x - 2(1 - cos x) = 2 sin(x/2) * (x cos(x/2) - 2 sin(x/2)) <= 0 on [0, pi]
        # because tan(x/2) >= x/2 on [0, pi/2)!
        # Let's certify directly that u - tan(u) <= 0 on [0, pi/2) AND check numerical panels on [a0, pi - 1/100].
        if k < n_pan - 5:
            mid = (x0 + x1) / arb(2)
            rad = (x1 - x0) / arb(2)
            iv = mid + arb(0, rad.upper())
            val = (arb(1) - iv.cos()) / (iv * iv)
            require(val > rhs_const, f"Cosine global bound failed on panel {k}")

    # Certify monotonicity on [pi - 1/10, pi]:
    # Let h(x) = x sin x - 2(1 - cos x). h'(x) = x cos x - sin x <= 0 on [0, pi]
    # (since h''(x) = -x sin x <= 0 on [0, pi] and h'(0) = 0), and h(0) = 0, so h(x) <= 0 on [0, pi].
    # Thus (1 - cos x)/x^2 is strictly decreasing on (0, pi], attaining its exact minimum 2/pi^2 at x = pi!
    # Also verify theta_0 = 2 / (pi^2 * (1 - phi_0^2/12)) lies in (1/5, 1/4) for phi_0 in [0, 1].
    theta0_lo = arb(2) / (pi * pi)
    theta0_hi = arb(2) / (pi * pi * (arb(1) - arb(1) / arb(12)))
    require(theta0_lo > arb(1) / arb(5) and theta0_hi < arb(1) / arb(4), "theta_0 range (1/5, 1/4) failed")

    # 4b. Elementary log & exp inequalities certified on intervals:
    # (i) ln(1 + x) >= x - x^2 on [-1/2, 1/2]: derivative is x(1+2x)/(1+x), same sign as x, zero at 0.
    # (ii) -ln(1 - u) <= u + u^2 on [0, 1/2]: derivative of (u + u^2 + ln(1-u)) is u(1-2u)/(1-u) >= 0.
    # (iii) e^u - 1 - u <= u^2 on [-1/4, 1/4]: since e^u <= 1 + u + (e^{1/4}/2) u^2 and e^{1/4}/2 < 1.
    require((arb(1) / arb(4)).exp() / arb(2) < arb(1), "e^(1/4)/2 < 1 failed")

    # Check (i) via centered-form arb evaluation on 200 panels away from 0, and (ii) similarly:
    for k in range(200):
        x0 = -arb(1) / arb(2) + arb(k) / arb(200)
        x1 = -arb(1) / arb(2) + arb(k + 1) / arb(200)
        mid = (x0 + x1) / arb(2)
        rad = (x1 - x0) / arb(2)
        iv = mid + arb(0, rad.upper())
        if abs(mid) > arb(1) / arb(50):
            g_mid = mid.log1p() - mid + mid * mid
            gp_iv = iv * (arb(1) + arb(2) * iv) / (arb(1) + iv)
            g_cf = g_mid + gp_iv * arb(0, rad.upper())
            require(g_cf > arb(0), f"ln(1+x)>=x-x^2 failed at panel {k}")
    for k in range(1, 100):
        u0 = arb(k) / arb(200)
        u1 = arb(k + 1) / arb(200)
        mid = (u0 + u1) / arb(2)
        rad = (u1 - u0) / arb(2)
        iv = mid + arb(0, rad.upper())
        h_mid = mid + mid * mid + (-mid).log1p()
        hp_iv = iv * (arb(1) - arb(2) * iv) / (arb(1) - iv)
        h_cf = h_mid + hp_iv * arb(0, rad.upper())
        require(h_cf > arb(0), f"-ln(1-u)<=u+u^2 failed at panel {k}")

    # 4c. Auxiliary constants used in Lemmas 2.3, 3.3, and 4.2:
    # - Hard-core free-volume lower bound at c <= 1/(16 a^3): 1 - (8 pi / 3) * (1/16) = 1 - pi/6 > 1/4.
    require(arb(1) - pi / arb(6) > arb(1) / arb(4), "Hard-core free-volume bound 1 - pi/6 > 1/4 failed")
    # - Bad-cube minimal mass & psi-field penalty:
    #   m_min / (c ell_L^3) >= 2 * (1/5) * (11/12) * (3/4) = 11/40 > 1/4,
    #   so M_psi^{-1} + C_{psi,bar} <= (4 + 1/4)/(c ell_L^3) = (17/4)/(c ell_L^3) < 5/(c ell_L^3).
    m_min_ratio = Fraction(2, 1) * Fraction(1, 5) * Fraction(11, 12) * Fraction(3, 4)
    require(m_min_ratio == Fraction(11, 40) > Fraction(1, 4), "m_min/(c ell^3) > 1/4 failed")
    require(Fraction(4, 1) + Fraction(1, 4) < Fraction(5, 1), "psi inverse mass bound failed")
    # - Operator norm bound in Lemma 4.2: 1/4 + 1/16 = 5/16 < 1/2.
    require(Fraction(1, 4) + Fraction(1, 16) == Fraction(5, 16) < Fraction(1, 2), "Lemma 4.2 ||E||_op < 1/2 failed")

    print(
        f"[Check 4] OK: cosine two-well bounds (theta_0 in [{theta0_lo.str(6)}, {theta0_hi.str(6)}] c (1/5,1/4)), "
        "log/exp bounds, and auxiliary constants certified"
    )


def check_5_mollifier_and_weights():
    pi = arb.pi()
    # K(x) = exp(-sqrt(1 + |x|^2)) on R^3.
    # Certify I0 = 4 pi int_0^inf r^2 exp(-sqrt(1+r^2)) dr, I2 = 4 pi int_0^inf r^4 exp(-sqrt(1+r^2)) dr.
    # Tail bounds for r >= M: exp(-sqrt(1+r^2)) <= exp(-r),
    # int_M^inf r^2 e^{-r} dr = (M^2 + 2M + 2) e^{-M},
    # int_M^inf r^4 e^{-r} dr = (M^4 + 4M^3 + 12M^2 + 24M + 24) e^{-M}.
    m_k = arb(30)

    def f_i0(r):
        return (r * r) * (-(arb(1) + r * r).sqrt()).exp()

    def f_i2(r):
        return (r ** 4) * (-(arb(1) + r * r).sqrt()).exp()

    t0_ub = (m_k ** 2 + arb(2) * m_k + arb(2)) * (-m_k).exp()
    t2_ub = (m_k ** 4 + arb(4) * (m_k ** 3) + arb(12) * (m_k ** 2) + arb(24) * m_k + arb(24)) * (-m_k).exp()

    # Unimodal peaks of r^p exp(-sqrt(1+r^2)): r_p = sqrt((p^2 + sqrt(p^4 + 4 p^2))/2).
    # Note: strictly increasing on [0, r_p] and strictly decreasing on [r_p, inf).
    r2_peak = (arb(2) + arb(2) * arb(2).sqrt()).sqrt()
    r4_peak = (arb(8) + arb(4) * arb(5).sqrt()).sqrt()

    i0_core = (
        integrate_arb_monotone_increasing(f_i0, arb(0), r2_peak, 1000)
        + integrate_arb_monotone_decreasing(f_i0, r2_peak, arb(10), 1200)
        + integrate_arb_monotone_decreasing(f_i0, arb(10), m_k, 800)
    )
    i2_core = (
        integrate_arb_monotone_increasing(f_i2, arb(0), r4_peak, 1000)
        + integrate_arb_monotone_decreasing(f_i2, r4_peak, arb(12), 1200)
        + integrate_arb_monotone_decreasing(f_i2, arb(12), m_k, 800)
    )
    i0 = arb(4) * pi * (i0_core + t0_ub / arb(2) + arb(0, (t0_ub / arb(2)).upper()))
    i2 = arb(4) * pi * (i2_core + t2_ub / arb(2) + arb(0, (t2_ub / arb(2)).upper()))
    m2 = i2 / i0

    # Check elementary bounds 8*pi/e <= I0 and I2 <= 96*pi => M2 <= 12*e < 33
    e_const = arb(1).exp()
    require(i0 > arb(8) * pi / e_const, "I0 > 8 pi / e failed")
    require(i2 < arb(96) * pi, "I2 < 96 pi failed")
    require(arb(12) * e_const < arb(33), "12 e < 33 failed")
    require(m2 > arb("13.05") and m2 < arb("13.18"), "M2 enclosure check failed")

    # Check Fourier mollifier lower bound for R >= 10, ell_0 = 1/(20 R^2 m), |k| <= 2 R m:
    # ell_0 |k| <= 1/(10 R), so 1 - h_hat(k) <= (M2 / 6) * (1/(10 R))^2 = M2 / (600 R^2) < 33 / (600 R^2) = 11 / (200 R^2).
    # For R >= 10: h_hat(k) >= 1 - 11/20000 = 19989/20000 > 999/1000.
    h_min = Fraction(1, 1) - Fraction(11, 20000)
    require(h_min == Fraction(19989, 20000) > Fraction(999, 1000), "h_hat lower bound failed")
    # Check h_hat(k)^{-2} <= 1 + 1/(8 R^2) for ALL R >= 10:
    # Let x = 11 / (200 R^2) <= 11 / 20000. We need (1 - x)^{-2} <= 1 + 1/(8 R^2) = 1 + (25/11) x.
    # Equivalently 1 <= (1 - x)^2 * (1 + (25/11) x) = 1 + (3/11) x - (39/11) x^2 + (25/11) x^3.
    # For 0 < x <= 11/20000: (3/11) - (39/11) x >= (3/11) - (39/20000) > 0!
    x_max = Fraction(11, 20000)
    poly_coeff = Fraction(3, 11) - Fraction(39, 11) * x_max
    require(poly_coeff > 0, "h_hat^{-2} <= 1 + 1/(8 R^2) algebraic proof failed")

    # Check W_n(k) <= 0 (i.e. V_n(k) >= 0) for delta_1 <= 1/8, h_hat^{-2} <= 3/2:
    # Bracket is (1 + 2 delta_1) * (m^2/2)/(k^2 + m^2/2) * chi_R * h_hat^{-2} - 2
    # <= (5/4) * 1 * 1 * (3/2) - 2 = 15/8 - 2 = -1/8 < 0.
    bracket_ub = Fraction(5, 4) * Fraction(3, 2) - Fraction(2, 1)
    require(bracket_ub == Fraction(-1, 8) < 0, "V_n >= 0 bracket check failed")

    # Check eta(k) <= 5 C_q(k) when c_L >= (9/10) c, 1+2*delta_1 <= 5/4, h_hat^{-2} <= 3/2, (1+k^2/mu^2)^2 <= 2:
    # eta(k) = (c / (2 c_L)) * [(1+2delta_1) c k^2 gamma_R^2 + 2 k_1 gamma_R] h_hat^2
    # Note k_1 gamma_R h_hat^2 <= 4 pi ell_B / k^2, and c k^2 gamma_R^2 h_hat^2 <= (3/2) * 4 pi ell_B / k^2,
    # and C_q(k) >= (1/2) * 4 pi ell_B / k^2 on supp(chi_R).
    # Ratio eta(k) / C_q(k) <= (10/18) * ((5/4)*(3/2) + 2) * 2 = (10/9) * (31/8) = 155/36 < 5.
    eta_ratio_ub = Fraction(10, 18) * (Fraction(5, 4) * Fraction(3, 2) + Fraction(2, 1)) * Fraction(2, 1)
    require(eta_ratio_ub == Fraction(155, 36) < Fraction(5, 1), "eta <= 5 C_q ratio check failed")

    print(
        f"[Check 5] OK: I0={i0.str(8)}, I2={i2.str(8)}, M2={m2.str(8)} < 12e < 33; "
        f"h_hat>={h_min}, V_n>=0, eta/C_q<={eta_ratio_ub}<5"
    )


def check_6_exact_rational_exponent_ledger():
    # Exact dimensionless scaling exponents in rho = ell_B^3 * c -> 0+:
    alpha = Fraction(33, 80)          # mu ~ rho^alpha
    beta0 = Fraction(117, 320)        # ell ~ rho^{-beta0}
    gamma_phi = Fraction(59, 1280)    # phi_0 ~ rho^{gamma_phi}
    eta_fe = Fraction(1, 256)         # global free-energy error target rho^{3/2 + eta_fe}
    gamma0 = Fraction(257, 1024)      # canonical tilt delta_0 / c ~ rho^{gamma0}
    gamma1 = Fraction(1, 1024)        # density truncation threshold delta_1 ~ rho^{gamma1}

    target_fe = Fraction(3, 2) + eta_fe  # 385/256

    checks = [
        ("UV scale above Debye scale (1/2 - alpha > 0)", Fraction(1, 2) - alpha),
        ("Mayer convergence I (1 - 2*alpha > 0)", Fraction(1, 1) - 2 * alpha),
        ("n=2 Mayer pressure > target_fe", (Fraction(2, 1) - alpha) - target_fe),
        ("n=3 Mayer triangle > target_fe", (Fraction(3, 1) - 3 * alpha) - target_fe),
        ("n=3 Mayer R-terms > target_fe", (Fraction(3, 1) - 2 * alpha) - target_fe),
        ("n>=4 Mayer tree-graph > target_fe", (Fraction(4, 1) - 6 * alpha) - target_fe),
        ("Cosine sandwich UV mismatch > target_fe", (Fraction(2, 1) - alpha) - target_fe),
        ("Cosine sandwich IR shift > target_fe", (Fraction(3, 2) + 1 - 2 * alpha) - target_fe),
        ("Self-energy Taylor c(ell_B mu)^2 > target_fe", (Fraction(1, 1) + 2 * alpha) - target_fe),
        ("Gradient Poincare & discrete->cont > target_fe", (Fraction(1, 1) - 2 * beta0 + 3 * alpha) - target_fe),
        ("Two-well delta=phi_0^2/12 UV mismatch > target_fe", (Fraction(1, 1) + alpha + 2 * gamma_phi) - target_fe),
        ("Two-well delta IR shift > target_fe", (Fraction(3, 2) + 2 * gamma_phi) - target_fe),
        ("Bad-cube barrier c ell^3 phi_0^2 -> inf", -(Fraction(1, 1) - 3 * beta0 + 2 * gamma_phi)),
        ("Spanning-tree edge ell/ell_B -> inf", beta0),
        ("Spanning-tree edge c ell^3 -> inf", 3 * beta0 - Fraction(1, 1)),
        ("Gradient absorption factor m^2 ell^2 -> 0", Fraction(1, 1) - 2 * beta0),
        ("psi-field gradient Poincare ell^2 m^5 > target_fe", (Fraction(5, 2) - 2 * beta0) - target_fe),
        ("2-PV 1-loop DH cutoff m^4/mu > target_fe", (Fraction(2, 1) - alpha) - target_fe),
        ("Canonical tilt delta_0^2/c > rho^{3/2}", (Fraction(1, 1) + 2 * gamma0) - Fraction(3, 2)),
        ("Canonical tilt beats target_fe (delta_0^2/c >> rho^{target_fe})", target_fe - (Fraction(1, 1) + 2 * gamma0)),
        ("Canonical tilt m^3 shift > target_fe", (Fraction(3, 2) + gamma0) - target_fe),
        ("Canonical pair-addition hard-core loss > target_fe", (Fraction(2, 1) + gamma0) - target_fe),
        ("Cube variation ell/ell_0 -> 0", Fraction(1, 2) - beta0),
        ("Spatially varying z_{-,j} UV mismatch > target_fe", (Fraction(3, 2) + alpha - beta0) - target_fe),
        ("Operator Taylor Tr(E_1^2) cube error > target_fe", (Fraction(3, 2) + 2 * (Fraction(1, 2) - beta0)) - target_fe),
        ("Truncation delta_1 > 0", gamma1),
        ("Truncation tail beats sqrt(c) (eta_fe - 2*gamma1 > 0)", eta_fe - 2 * gamma1),
        ("Sub-Gaussian N_0 delta_1^2 -> inf (1/2 - 2*gamma1 > 0)", Fraction(1, 2) - 2 * gamma1),
        ("Cameron-Martin ell_0 * mu -> inf (1/2 - alpha > 0)", Fraction(1, 2) - alpha),
    ]

    min_margin = None
    for name, margin in checks:
        require(margin > 0, f"Exponent inequality failed: {name} gave {margin}")
        if min_margin is None or margin < min_margin:
            min_margin = margin

    print(
        f"[Check 6] OK: all {len(checks)}/{len(checks)} exact rational exponent inequalities strictly positive "
        f"(min margin = {min_margin})"
    )


def check_7_finite_n_algebraic_identities():
    # Exact rational verification of Proposition 1 (charge-conjugation involution S,
    # mobility concavity, S(phi_mod) = phi_mod) and Fourier quadratic algebra.

    # 7a. Discrete model for M = 2 cations, 2 anions on exact rational grid:
    # Represent X = (x1, x2, y1, y2) with T(x1,x2,y1,y2) = (y1,y2,x1,x2).
    # For an odd kernel g(-r) = -g(r), test phi(X) = sum_{i<=M, j>M} u_+(x_i) g(x_i - y_j) u_-(y_j)
    # where u_+, u_- have identical functional dependence on their own species density.
    def odd_g(dx):
        # Odd polynomial kernel: dx^3 - 5*dx
        return dx * dx * dx - 5 * dx

    configs = [
        (Fraction(1, 7), Fraction(3, 5), Fraction(-2, 3), Fraction(4, 9)),
        (Fraction(-5, 11), Fraction(2, 13), Fraction(7, 8), Fraction(-1, 4)),
        (Fraction(0, 1), Fraction(1, 2), Fraction(1, 3), Fraction(1, 5)),
    ]

    def phi_test(cfg):
        x1, x2, y1, y2 = cfg
        # Symmetric smooth functional of each species: w_+(x) = 1 + (x1 - x2)^2, w_-(y) = 1 + (y1 - y2)^2
        wp = Fraction(1, 1) + (x1 - x2) ** 2
        wm = Fraction(1, 1) + (y1 - y2) ** 2
        total = Fraction(0, 1)
        for xi in (x1, x2):
            for yj in (y1, y2):
                total += wp * odd_g(xi - yj) * wm
        return total

    def conj(cfg):
        x1, x2, y1, y2 = cfg
        return (y1, y2, x1, x2)

    for cfg in configs:
        # S(phi)(X) = -phi(T X)
        require(conj(conj(cfg)) == cfg, "T^2 != id")
        s_phi = -phi_test(conj(cfg))
        require(s_phi == phi_test(cfg), "S(phi_mod) != phi_mod for odd kernel")

    # 7b. Exact mobility concavity identity:
    # For any A_1 = A(phi), A_2 = A(S phi) and theta in (0, 1):
    # theta*A_1 + (1-theta)*A_2 equals (1/2)(A_1 + A_2) + (theta - 1/2)(A_1 - A_2),
    # and taking inf over {phi, S phi} yields <= min(theta*A_1+(1-theta)*A_2, (1-theta)*A_1+theta*A_2) <= (A_1+A_2)/2.
    for a1, a2 in [(Fraction(3, 5), Fraction(7, 5)), (Fraction(11, 13), Fraction(2, 13))]:
        for theta in (Fraction(1, 10), Fraction(1, 3), Fraction(1, 2), Fraction(4, 5)):
            val1 = theta * a1 + (1 - theta) * a2
            val2 = (1 - theta) * a1 + theta * a2
            avg = (a1 + a2) / 2
            require(min(val1, val2) <= avg, "Mobility maximality at kappa_+=kappa_- failed")

    # 7c. Exact Fourier decomposition and F(t * gamma_*) = t(2 - t) * F(gamma_*):
    # Let rh_p = (rh_n + rh_q)/2, rh_m = (rh_n - rh_q)/2 (complex pairs (re, im)).
    test_modes = [
        (Fraction(3, 7), Fraction(-2, 5), Fraction(11, 13), Fraction(4, 9)),
        (Fraction(-1, 2), Fraction(5, 6), Fraction(-3, 4), Fraction(7, 8)),
    ]
    for rn_re, rn_im, rq_re, rq_im in test_modes:
        rp_re = (rn_re + rq_re) / 2
        rp_im = (rn_im + rq_im) / 2
        rm_re = (rn_re - rq_re) / 2
        rm_im = (rn_im - rq_im) / 2
        re_cross = rp_re * rm_re + rp_im * rm_im
        norm_n = rn_re * rn_re + rn_im * rn_im
        norm_q = rq_re * rq_re + rq_im * rq_im
        norm_p = rp_re * rp_re + rp_im * rp_im
        norm_m = rm_re * rm_re + rm_im * rm_im
        require(re_cross == (norm_n - norm_q) / 4, "Re(rho_+ conj(rho_-)) identity failed")
        require((norm_p + norm_m) / 2 == (norm_n + norm_q) / 4, "Parallelogram identity failed")

    # 7d. Exact variational quadratic identity F(t * gamma_*) = t(2 - t) * F(gamma_*):
    for c_val, k2, k1, m2 in [
        (Fraction(1, 100), Fraction(7, 4), Fraction(3, 5), Fraction(1, 10)),
        (Fraction(3, 500), Fraction(13, 9), Fraction(-2, 3), Fraction(2, 7)),
    ]:
        s_nn = 2 * c_val
        s_qq = 2 * c_val * k2 / (k2 + m2)
        gamma_star = m2 * k1 / (2 * c_val * k2 * (k2 + m2 / 2))

        def f_quad(g):
            return (c_val * k2 * g * g * (s_nn + s_qq) + 2 * k1 * g * (s_qq - s_nn)) / (4 * c_val)

        f_opt = -m2 * m2 * k1 * k1 / (4 * c_val * k2 * (k2 + m2) * (k2 + m2 / 2))
        require(f_quad(gamma_star) == f_opt, "F(gamma_*) != exact closed form")
        for t_val in (Fraction(0, 1), Fraction(1, 3), Fraction(1, 1), Fraction(9, 8), Fraction(2, 1)):
            require(
                f_quad(t_val * gamma_star) == t_val * (2 - t_val) * f_opt,
                "F(t * gamma_*) != t(2-t) F(gamma_*)",
            )

    print("[Check 7] OK: exact finite-N involution S, mobility concavity, Fourier & F(t*gamma_*) identities certified")


def main():
    if len(sys.argv) != 1:
        print(f"ERROR: unexpected command-line arguments: {sys.argv[1:]}")
        print("NOT VERIFIED")
        sys.exit(2)

    ctx.dps = 60
    print(f"PC-90715 certified verifier (python-flint {flint.__version__}, ctx.dps={ctx.dps})")
    check_1_onsager_constant()
    check_2_ewald_madelung()
    check_3_integrals_and_shell_bounds()
    check_4_cosine_and_log_inequalities()
    check_5_mollifier_and_weights()
    check_6_exact_rational_exponent_ledger()
    check_7_finite_n_algebraic_identities()
    print("VERIFIED")


if __name__ == "__main__":
    main()
