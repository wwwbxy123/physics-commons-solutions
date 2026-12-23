#!/usr/bin/env python3
"""Standalone offline certified verification script for PC-2998.

Uses only Python stdlib (sys, fractions), SymPy (exact symbolic algebra),
and python-flint (exact fmpq and certified arb/acb ball arithmetic).
Contains no floating-point literals, no uncertified floats, and no assert
statements; every check calls require() and raises RuntimeError on error.
"""

from fractions import Fraction
import sys

import flint
from flint import acb, arb, ctx, fmpq
import sympy as sp

ctx.prec = 200
I_ACB = acb(0, 1)
PI_ARB = arb.pi()
PI_ACB = acb.pi()
GAMMA_E = arb.const_euler()
R = sp.Rational
Z = sp.Integer

CHECK_COUNT = 0


def require(cond, msg):
    """Verify a boolean condition (for arb, True means strictly certified)."""
    global CHECK_COUNT
    if cond is not True:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def q_arb(num, den=1):
    return arb(fmpq(num, den))


def q_acb(num, den=1):
    return acb(fmpq(num, den))


def arb_close(a, b, tol_exp, msg):
    """Certify |a - b| < 10^(-tol_exp)."""
    tol = arb(10) ** (-tol_exp)
    require(abs(a - b) < tol, f"{msg}: |diff|={abs(a - b)} not < 10^-{tol_exp}")


def acb_close(a, b, tol_exp, msg):
    """Certify |a - b| < 10^(-tol_exp)."""
    tol = arb(10) ** (-tol_exp)
    require(abs(a - b) < tol, f"{msg}: |diff|={abs(a - b)} not < 10^-{tol_exp}")


def g_ij_eq34(z, mi, mj):
    """Bellazzini et al. Eq. (3.4) kernel on C \\ [(mi+mj)^2, inf)."""
    z = acb(z)
    a = acb((mi - mj) ** 2)
    b = acb((mi + mj) ** 2)
    sig = acb(mi * mi + mj * mj)
    za = z - a
    bz = b - z
    denom = (za * bz).sqrt()
    tau = za.sqrt() / bz.sqrt()
    atan_tau = (I_ACB / acb(2)) * ((acb(1) - I_ACB * tau).log() - (acb(1) + I_ACB * tau).log())
    return (z - sig) * atan_tau / denom


def g_ij_zeta(z, mi, mj):
    """Lemma 2.1 zeta-formula for |zeta| > 1, zeta not in (-inf, -1]."""
    z = acb(z)
    sig = acb(mi * mi + mj * mj)
    zeta = (sig - z) / (acb(2) * acb(mi) * acb(mj))
    s_rt = (acb(1) - acb(1) / (zeta * zeta)).sqrt()
    return -((acb(2) * zeta).log() + ((acb(1) + s_rt) / acb(2)).log()) / (acb(2) * s_rt)


def g_ij_integral(z, mi, mj):
    """Lemma 2.1 Feynman-parameter integral via certified acb.integral."""
    z = acb(z)
    mi2 = acb(mi * mi)
    mj2 = acb(mj * mj)
    sig = mi2 + mj2

    def integrand(xi, _analytic):
        return acb(1) / (xi * mi2 + (acb(1) - xi) * mj2 - xi * (acb(1) - xi) * z)

    val = acb.integral(integrand, acb(0), acb(1), rel_tol=arb(2) ** (-120), abs_tol=arb(2) ** (-120), eval_limit=20000)
    return -(sig - z) * val / acb(4)


def g_ij_real_below(x, mi, mj):
    """Certified real arb value of g_ij(x) for x < (mi - mj)^2."""
    sig = mi * mi + mj * mj
    zeta = (sig - x) / (arb(2) * mi * mj)
    beta = (arb(1) - arb(1) / (zeta * zeta)).sqrt()
    return -((arb(1) + beta) / (arb(1) - beta)).log() / (arb(4) * beta)


def A_t_arb(t, m1, m2, q1, q2, alpha):
    """Forward-elastic asymptotic cusp factor A(t) for t < 0."""
    g1 = g_ij_real_below(t, m1, m1)
    g2 = g_ij_real_below(t, m2, m2)
    return -(alpha / (arb(2) * PI_ARB)) * (
        q1 * q1 * (arb(1) + arb(2) * g1) + q2 * q2 * (arb(1) + arb(2) * g2)
    )


def F_qed_acb(s, t, masses, charges, alpha):
    """Full 4-point F_QED(s, t) in all-incoming convention."""
    m1, m2, m3, m4 = masses
    q1, q2, q3, q4 = charges
    sig_tot = acb(m1 * m1 + m2 * m2 + m3 * m3 + m4 * m4)
    u = sig_tot - s - t
    ms = [m1, m2, m3, m4]
    qs = [q1, q2, q3, q4]
    diag = sum((acb(q * q) for q in qs), acb(0))
    pairs = [
        (0, 1, s),
        (2, 3, s),
        (0, 2, t),
        (1, 3, t),
        (0, 3, u),
        (1, 2, u),
    ]
    off = acb(0)
    for i, j, sij in pairs:
        if qs[i] == 0 or qs[j] == 0:
            continue
        off += acb(qs[i] * qs[j]) * g_ij_zeta(sij, ms[i], ms[j])
    return acb(alpha) * (diag / (acb(4) * PI_ACB) - off / PI_ACB)


def check_section_2():
    print("=== Section 2: Lemma 2.1, Theorem 2.2, Lemma 2.3 ===")
    # Symbolic Feynman-parameter substitution
    mi, mj, y, z, xi, m, t, q2 = sp.symbols("mi mj y z xi m t q2", positive=True)
    zc = sp.Symbol("zc")
    a_s = (mi - mj) ** 2
    b_s = (mi + mj) ** 2
    xi_sub = mj * (1 + y) / (mj * (1 + y) + mi * (1 - y))
    dxi = sp.diff(xi_sub, y)
    D_sub = xi_sub * mi**2 + (1 - xi_sub) * mj**2 - xi_sub * (1 - xi_sub) * zc
    diff_sub = sp.simplify(dxi / D_sub - Z(2) / ((b_s - zc) + y**2 * (zc - a_s)))
    require(diff_sub == 0, "Feynman substitution identity")

    # Lower bound on (xi*mi^2 + (1-xi)*mj^2)/(xi*(1-xi))
    diff_lb = sp.simplify(
        (xi * mi**2 + (1 - xi) * mj**2) / (xi * (1 - xi))
        - (mi + mj) ** 2
        - (xi * mi - (1 - xi) * mj) ** 2 / (xi * (1 - xi))
    )
    require(diff_lb == 0, "D(xi; z) threshold identity")

    # Equal-mass -(1 + 2 g_ii(t)) integrand and monotonicity
    tc = sp.Symbol("tc")
    lhs_a = (Z(2) * m**2 - tc) / (Z(2) * (m**2 - xi * (1 - xi) * tc)) - Z(1)
    rhs_a = (-tc) * (R(1, 2) - xi * (1 - xi)) / (m**2 - xi * (1 - xi) * tc)
    require(sp.simplify(lhs_a - rhs_a) == 0, "-(1 + 2 g_ii(t)) integrand")
    d_mono = sp.simplify(
        sp.diff(q2 / (m**2 + xi * (1 - xi) * q2), q2)
        - m**2 / (m**2 + xi * (1 - xi) * q2) ** 2
    )
    require(d_mono == 0, "A(t) monotonicity derivative")

    # Charge conservation identity
    q1s, q2s, q3s = sp.symbols("q1 q2 q3")
    q4s = -(q1s + q2s + q3s)
    require(
        sp.expand((q1s * q2s + q3s * q4s) + (q1s * q4s + q2s * q3s) + (q1s + q3s) ** 2) == 0,
        "Q_t^2 charge identity",
    )

    # Certified numerical constants in Lemma 2.1, Theorem 2.2, and s_0 kinematics
    sq3 = arb(3).sqrt()
    sq2 = arb(2).sqrt()
    require(arb(4) / (arb(3) + arb(2) * sq3) < arb(1), "4/(3+2*sqrt(3)) < 1")
    require(arb(4) * (arb(2) + sq3) > arb(14), "4*(2+sqrt(3)) > 14")
    require(arb(14) / (arb(13) * (arb(2) + sq3)) < q_arb(1, 3), "14/(13*(2+sqrt(3))) < 1/3")
    require(PI_ARB + arb(2) / (arb(3) * sq3) < arb(4), "pi + 2/(3*sqrt(3)) < 4")
    require(Fraction(32, 45) < Fraction(1, 1), "32/45 < 1")
    require(Fraction(128, 9) < Fraction(16, 1), "128/9 < 16")
    require(arb(16).log() > arb(2), "log(16) > 2")
    require(arb(3) / (arb(2) * sq2) > arb(1), "3/(2*sqrt(2)) > 1")
    require(Fraction(11, 16) * 8 > 2 and Fraction(11, 16) * 16 > 8, "s_0 nu bounds")
    require(Fraction(5, 16) > Fraction(1, 4) and Fraction(5, 8) < 1, "s_0 X_u and Sigma bounds")

    # Match Eq. (3.4), Feynman integral, and zeta-formula
    for mi_v, mj_v in [(arb(1), arb(1)), (arb(1), arb(2))]:
        a_v = (mi_v - mj_v) ** 2
        b_v = (mi_v + mj_v) ** 2
        sig_v = mi_v * mi_v + mj_v * mj_v
        pts = [
            acb(-3, 0),
            acb(a_v + (b_v - a_v) / arb(3), 0),
            acb(20, 3),
            acb(20, -3),
            acb(-15, 7),
            acb(-15, -7),
            acb(0, 12),
            acb(20, q_arb(1, 2)),
        ]
        for zp in pts:
            # Principal-branch sqrt identity
            za = zp - acb(a_v)
            bz = acb(b_v) - zp
            acb_close((za * bz).sqrt(), za.sqrt() * bz.sqrt(), 40, f"sqrt branch at {zp}")
            g1 = g_ij_eq34(zp, mi_v, mj_v)
            g2 = g_ij_integral(zp, mi_v, mj_v)
            acb_close(g1, g2, 30, f"g_ij eq34 vs integral at {zp}")
            zeta = (acb(sig_v) - zp) / (acb(2) * acb(mi_v * mj_v))
            if abs(zeta) > q_arb(11, 10):
                g3 = g_ij_zeta(zp, mi_v, mj_v)
                acb_close(g1, g3, 40, f"g_ij eq34 vs zeta at {zp}")
            if abs(zeta) >= arb(2):
                two_z = (acb(sig_v) - zp) / acb(mi_v * mj_v)
                rem = abs(g1 + two_z.log() / acb(2))
                bnd = (arb(2) * (mi_v * mj_v) ** 2 / abs(acb(sig_v) - zp) ** 2) * (
                    abs(two_z).log() + arb(4)
                )
                require(rem < bnd, f"Lemma 2.1 remainder at {zp}")

        # Boundary-value match to Eq. (2.2) at x = 25 + i*10^(-30)
        x_v = arb(25)
        zp = acb(x_v, arb(10) ** (-30))
        zeta_abs = (x_v - sig_v) / (arb(2) * mi_v * mj_v)
        beta = (arb(1) - arb(1) / (zeta_abs * zeta_abs)).sqrt()
        eq22_g = acb(
            -((arb(1) + beta) / (arb(1) - beta)).log() / (arb(4) * beta),
            PI_ARB / (arb(2) * beta),
        )
        acb_close(g_ij_eq34(zp, mi_v, mj_v), eq22_g, 28, "Eq. (3.4) vs Eq. (2.2) at x+i0+")

        # Also check |zeta| = 2 circle for remainder bound
        for k in range(1, 16):
            ang = PI_ARB * q_arb(k, 8) - PI_ARB  # strictly in (-pi, pi)
            zeta_c = acb(2) * (I_ACB * acb(ang)).exp()
            zp = acb(sig_v) - acb(2 * mi_v * mj_v) * zeta_c
            g_val = g_ij_zeta(zp, mi_v, mj_v)
            rem = abs(g_val + (acb(2) * zeta_c).log() / acb(2))
            bnd = (arb(1) / arb(8)) * (arb(4).log() + arb(4))
            require(rem < bnd, f"Lemma 2.1 remainder on |zeta|=2, k={k}")

    # Theorem 2.2 Case A: forward-elastic explicit bound, crossing, Schwarz reflection
    angles = [q_arb(1, 1000), PI_ARB - q_arb(1, 1000)] + [PI_ARB * q_arb(k, 8) for k in range(1, 8)]
    angles = angles + [-th for th in angles]
    for m1, m2, q1, q2_v, t_v in [
        (arb(1), arb(2), arb(1), arb(-2), arb(-3)),
        (arb(1), arb(1), arb(1), arb(1), arb(-1)),
        (arb(1), arb(3), arb(2), arb(0), arb(-5)),
    ]:
        sig12 = m1 * m1 + m2 * m2
        at = A_t_arb(t_v, m1, m2, q1, q2_v, arb(1))
        require(at > arb(0), "A(t) > 0")
        for r_val in [100, 1000, 10000]:
            for th in angles:
                s_c = acb(r_val) * (I_ACB * acb(th)).exp()
                u_c = acb(2 * sig12 - t_v) - s_c
                nu_c = (s_c - u_c) / acb(2)
                sgn = arb(1) if th > arb(0) else arb(-1)
                f_val = F_qed_acb(s_c, acb(t_v), (m1, m2, m1, m2), (q1, q2_v, -q1, -q2_v), arb(1))
                # Crossing and Schwarz reflection
                f_cross = F_qed_acb(u_c, acb(t_v), (m1, m2, m1, m2), (q1, -q2_v, -q1, q2_v), arb(1))
                acb_close(f_val, f_cross, 40, "F_QED s-u crossing")
                f_conj = F_qed_acb(s_c.conjugate(), acb(t_v), (m1, m2, m1, m2), (q1, q2_v, -q1, -q2_v), arb(1))
                acb_close(f_val.conjugate(), f_conj, 40, "F_QED Schwarz reflection")
                # Explicit bound
                pred = -acb(at) - I_ACB * acb(q1 * q2_v * sgn) - acb(q1 * q2_v * t_v) / (PI_ACB * nu_c)
                if q1 * q2_v == 0:
                    acb_close(f_val, pred, 40, "F_QED charged-neutral exact")
                else:
                    nu_abs = abs(nu_c)
                    bnd = (abs(q1 * q2_v) / PI_ARB) * (
                        abs(t_v) ** 3 / (arb(8) * nu_abs**3)
                        + (arb(16) * (m1 * m2) ** 2 / nu_abs**2)
                        * ((arb(2) * nu_abs / (m1 * m2)).log() + arb(4))
                    )
                    require(abs(f_val - pred) < bnd, f"Thm 2.2 Case A bound R={r_val}")

    at_ref = A_t_arb(arb(-3), arb(1), arb(2), arb(1), arb(-2), arb(1))
    print(f"  A(-3)/alpha [m=(1,2), q=(1,-2)] = {at_ref.str(15)}")

    # Theorem 2.2 Case B: backward-labeled AB -> BA, Q_t = 3
    m1, m2, t_v = arb(1), arb(2), arb(-3)
    masses_b = (m1, m2, m2, m1)
    charges_b = (arb(1), arb(-2), arb(2), arb(-1))
    qt = charges_b[0] + charges_b[2]
    require(qt == arb(3), "Q_t = 3")
    g13 = g_ij_real_below(t_v, m1, m2)
    c0 = (
        sum((q * q for q in charges_b), arb(0)) / (arb(4) * PI_ARB)
        - (charges_b[0] * charges_b[2] * g13 + charges_b[1] * charges_b[3] * g13) / PI_ARB
        - (
            charges_b[0] * charges_b[1] * (m1 * m2).log()
            + charges_b[2] * charges_b[3] * (m2 * m1).log()
            + charges_b[0] * charges_b[3] * (m1 * m1).log()
            + charges_b[1] * charges_b[2] * (m2 * m2).log()
        )
        / (arb(2) * PI_ARB)
    )
    for th in [q_arb(1, 100), PI_ARB / arb(4), PI_ARB / arb(2), PI_ARB - q_arb(1, 100), -PI_ARB / arb(3)]:
        r_val = arb(100000)
        s_c = acb(r_val) * (I_ACB * acb(th)).exp()
        sgn = arb(1) if th > arb(0) else arb(-1)
        fb = F_qed_acb(s_c, acb(t_v), masses_b, charges_b, arb(1))
        pred_re = -(qt * qt / (arb(2) * PI_ARB)) * r_val.log() + c0
        pred_im = -(qt * qt / (arb(2) * PI_ARB)) * th - (
            charges_b[0] * charges_b[1] + charges_b[2] * charges_b[3]
        ) * sgn / arb(2)
        acb_close(fb, acb(pred_re, pred_im), 3, "Thm 2.2 Case B asymptotics at R=10^5")
    print("  Section 2 checks passed.")


def check_section_3():
    print("=== Section 3: Lemma 3.1, Lemma 3.2, Theorem 3.3 ===")
    eps = sp.Symbol("eps")
    lam = R(1, 2) + eps
    theta_e = lam / (Z(2) * lam + Z(1))
    require(sp.simplify(theta_e - (Z(1) + Z(2) * eps) / (Z(4) + Z(4) * eps)) == 0, "theta_eps formula")
    require(theta_e.subs(eps, 0) == R(1, 4), "theta_0 = 1/4")
    require(theta_e.subs(eps, R(1, 4)) == R(3, 10), "theta_{1/4} = 3/10")
    require(sp.simplify(lam / (Z(2) * theta_e) - eps - Z(1)) == 0, "Holder x-exponent cancellation")
    require(sp.simplify(Z(2) * (Z(1) + eps) * theta_e - lam) == 0, "Thm 3.3 dimension check")

    # Partial-wave prefactor C_d and constants
    om_d = Z(2) * sp.pi ** (R(3, 2) + eps) / sp.gamma(R(3, 2) + eps)
    cd_def = Z(4) * (Z(2) * sp.pi) ** (Z(2) + Z(2) * eps) / om_d
    cd_simp = Z(2) ** (Z(3) + Z(2) * eps) * sp.pi ** (R(1, 2) + eps) * sp.gamma(R(3, 2) + eps)
    require(sp.simplify(cd_def / cd_simp - Z(1)) == 0, "C_d simplified formula")
    require(sp.simplify(cd_simp.subs(eps, 0) - Z(4) * sp.pi) == 0, "C_d(eps=0) = 4*pi")
    omega_2 = arb(2) * PI_ARB ** q_arb(3, 2) / q_arb(3, 2).gamma()
    arb_close(omega_2, arb(4) * PI_ARB, 40, "Omega_2 = 4*pi")
    c4_pref = arb(4) * (arb(2) * PI_ARB) ** 2 / omega_2
    arb_close(c4_pref, arb(4) * PI_ARB, 40, "C_4 prefactor = 4*pi")
    cd_max = arb(2) * (arb(2) ** q_arb(7, 2)) * (PI_ARB ** q_arb(3, 4))
    require(cd_max < arb(54), "C_d < 54")
    for ev_c in [arb(0), q_arb(1, 8), q_arb(1, 4)]:
        om_ev = arb(2) * PI_ARB ** (q_arb(3, 2) + ev_c) / (q_arb(3, 2) + ev_c).gamma()
        cd_ev = arb(2) * arb(4) * (arb(2) * PI_ARB) ** (arb(2) + arb(2) * ev_c) / om_ev
        require(cd_ev < cd_max, f"C_d(eps={ev_c}) < cd_max")
    require(arb(8) * arb(2).sqrt() < arb(12), "8*sqrt(2) < 12")
    require(96 + 12 == 108 and 54 * 8 == 432, "Thm 3.3 constants 108 and 432")
    require(18 + 72 == 90 and arb(90) / PI_ARB < arb(30), "Stolz dyadic constant 90")
    require(3 * 17 == 51 and 4 * 51 == 204 and 90 * 204 + 90 == 18450, "Vitali constant 18450")
    require(2 * 18450 * 18450 == 680805000, "2 * 18450^2")
    # Stolz cone check: 1 - cos(th) <= sin(th) at th = pi/6 and cos(pi/6) > 3/4
    require((PI_ARB / arb(6)).cos() > q_arb(3, 4), "cos(pi/6) > 3/4")
    require((PI_ARB / arb(12)).tan() < arb(1), "tan(pi/12) < 1")

    # Gegenbauer certified checks for lam in {1/2, 5/8, 3/4, 9/10}, l = 1..40
    ths = [PI_ARB * q_arb(1, 200), PI_ARB * q_arb(1, 20), PI_ARB * q_arb(1, 6), PI_ARB * q_arb(1, 3), PI_ARB * q_arb(1, 2), PI_ARB * q_arb(5, 6)]
    for lv in [q_arb(1, 2), q_arb(5, 8), q_arb(3, 4), q_arb(9, 10)]:
        ck = [arb(1)]
        for k in range(1, 41):
            ck.append(ck[-1] * (arb(k - 1) + lv) / arb(k))
            require(ck[k] <= arb(k) ** (lv - arb(1)), f"c_k bound k={k}")
        for ell in range(1, 41):
            cl1 = (arb(ell) + arb(2) * lv).gamma() / ((arb(2) * lv).gamma() * arb(ell + 1).gamma())
            require(cl1 >= arb(ell) ** (arb(2) * lv - arb(1)) - arb(10) ** (-50), f"C_l(1) near bound l={ell}")
            if lv > q_arb(1, 2):
                require(cl1 > arb(ell) ** (arb(2) * lv - arb(1)), f"C_l(1) strict bound l={ell}")
            else:
                arb_close(cl1, arb(1), 40, f"P_l(1)=1 l={ell}")
        for th in ths:
            x = th.cos()
            st = th.sin()
            c_prev = arb(1)
            c_curr = arb(2) * lv * x
            for ell in range(1, 41):
                bnd = arb(12) * (arb(ell) ** (lv - arb(1))) * (st ** (-lv))
                require(abs(c_curr) < bnd, f"Gegenbauer bound l={ell}")
                nl_pl = ((arb(ell) + lv) / lv) * abs(c_curr)
                require(nl_pl < arb(48) * (arb(ell) ** lv) * (st ** (-lv)), f"N_l|P_l| bound l={ell}")
                c_next = (
                    arb(2) * (arb(ell) + lv) * x * c_curr
                    - (arb(ell) + arb(2) * lv - arb(1)) * c_prev
                ) / arb(ell + 1)
                c_prev, c_curr = c_curr, c_next

    # Symbolic Cauchy-annulus identity and 2SDR on f(w) = 1/(M^2 - w) + 1/(M^2 + w)
    w, z, M = sp.symbols("w z M")
    fw = Z(1) / (M**2 - w) + Z(1) / (M**2 + w)
    # Arc at |w| = s_0 < M^2: Res_{w=0} f(w)/w^3 == 1/M^6 + (-1)/(-M^2)^3 = 2/M^6
    arc_lhs = sp.residue(fw / w**3, w, 0)
    require(sp.simplify(arc_lhs - Z(2) / M**6) == 0, "Cauchy-annulus arc identity")
    # 2SDR: f(z)/z^2 == -Res_{w=0} f(w)/(w^2*(w-z)) + 1/(M^4*(M^2-z)) - 1/(M^4*(-M^2-z))
    sdr_rhs = (
        -sp.residue(fw / (w**2 * (w - z)), w, 0)
        + Z(1) / (M**4 * (M**2 - z))
        - Z(1) / (M**4 * (-M**2 - z))
    )
    require(sp.simplify(fw.subs(w, z) / z**2 - sdr_rhs) == 0, "Cauchy-annulus 2SDR identity")
    print(f"  C_d upper bound 2^(9/2)*pi^(3/4) = {cd_max.str(10)} < 54")
    print("  Section 3 checks passed.")


def h_of_y_acb(y, analytic=False):
    """h(y) = log(4) - (1/v)*log((1+v)/(1-v)) = log(4) - 2*_2F_1(1/2, 1; 3/2; 1-y)."""
    # Holomorphic on C \\ (-inf, 0], including at y = 1 (v = 0)!
    return acb(4).log() - acb(2) * (acb(1) - y).hypgeom_2f1(
        q_acb(1, 2), acb(1), q_acb(3, 2), regularized=False
    )


def J_eps_acb(y, eps_c):
    """J_eps(y) = (1/2) int_{-1}^1 (1-z^2)^eps / (1-v*z)^2 dz via exact _2F_1."""
    pref = q_acb(3, 2).gamma() * (acb(1) + eps_c).gamma() / (q_acb(3, 2) + eps_c).gamma()
    return pref * (acb(1) - y).hypgeom_2f1(acb(1), q_acb(3, 2), q_acb(3, 2) + eps_c)


def check_section_4():
    print("=== Section 4: Lemma 4.1 & Theorem 4.2 ===")
    # Symbolic I_1(v) IBP check
    z, v, r, y, s_sym, eps, p = sp.symbols("z v r y s eps p", positive=True)
    anti = (z - 1) / ((1 - v) * (1 - v * z))
    require(sp.simplify(sp.diff(anti, z) - Z(1) / (1 - v * z) ** 2) == 0, "I_1 antiderivative")
    i_minus = (
        Z(2) * sp.log(2) / (1 - v**2)
        - sp.log((1 + v) / (1 - v)) / (v * (1 - v))
    )
    i_plus = (
        Z(2) * sp.log(2) / (1 - v**2)
        - sp.log((1 + v) / (1 - v)) / (v * (1 + v))
    )
    i1_target = Z(2) / (1 - v**2) * (sp.log(4) - sp.log((1 + v) / (1 - v)) / v)
    require(sp.simplify(i_minus + i_plus - i1_target) == 0, "I_1(v) sum identity")

    # Symbolic h'(y) series and G(r) = (1 - log(1-r))/(1-r) derivatives
    G = (Z(1) - sp.log(1 - r)) / (1 - r)
    ser = sp.series(G, r, 0, 21).removeO()
    hk = R(0, 1)
    for k in range(21):
        if k >= 1:
            hk += R(1, k)
        require(ser.coeff(r, k) == 1 + hk, f"G(r) coeff k={k}")
    require(sp.simplify(G.subs(r, 1 - y) - (1 - sp.log(y)) / y) == 0, "G^(0)")
    require(sp.simplify(sp.diff(G, r, 1).subs(r, 1 - y) - (2 - sp.log(y)) / y**2) == 0, "G^(1)")
    require(sp.simplify(sp.diff(G, r, 2).subs(r, 1 - y) - (5 - 2 * sp.log(y)) / y**3) == 0, "G^(2)")

    # psi'(1/2) = pi^2 / 2 and psi(1/2) - psi(1) = -2 log 2
    require(sp.polygamma(1, R(1, 2)) == sp.pi**2 / Z(2), "psi'(1/2) = pi^2/2")
    require(sp.simplify(sp.digamma(R(1, 2)) - sp.digamma(1) + Z(2) * sp.log(2)) == 0, "psi(1/2)-psi(1)")

    # Photon-mass substitution u = s/sqrt(1-s^2), using 0 < s < 1 via ts = sqrt(1 - s^2)
    u_sub = s_sym / sp.sqrt(1 - s_sym**2)
    du = sp.diff(u_sub, s_sym)
    ts = sp.Symbol("ts", positive=True)
    pm_expr = (Z(1) / ts**3) / ((Z(1) / ts) * (y * (1 - ts**2) / ts**2 + 1))
    require(sp.simplify(pm_expr - Z(1) / (1 - (1 - y) * (1 - ts**2))) == 0, "photon-mass substitution")
    require(sp.simplify(du * (1 - s_sym**2) ** R(3, 2) - Z(1)) == 0, "photon-mass Jacobian")

    # dPi_2 p^(2*eps) cancellation
    w_s = sp.Symbol("w", positive=True)
    om1 = Z(2) * sp.pi ** (1 + eps) / sp.gamma(1 + eps)
    dpi2 = (p ** (1 + 2 * eps) / (Z(4) * (Z(2) * sp.pi) ** (2 + 2 * eps) * sp.sqrt(s_sym))) * om1 * (w_s / p**2) ** eps / (Z(2) * p**2)
    dpi2_t = w_s**eps / (Z(16) * sp.pi * (Z(4) * sp.pi) ** eps * sp.gamma(1 + eps) * p * sp.sqrt(s_sym))
    require(sp.simplify(dpi2 / dpi2_t - 1) == 0, "dPi_2 p^(2*eps) cancellation")

    # Certified h(y) bounds and match to explicit log formula
    for yv in [q_arb(1, 10000), q_arb(1, 100), q_arb(1, 10), q_arb(1, 2), q_arb(9, 10), arb(1)]:
        hy = h_of_y_acb(acb(yv)).real
        if yv < arb(1):
            vv = (arb(1) - yv).sqrt()
            hy_exp = arb(4).log() - ((arb(1) + vv) / (arb(1) - vv)).log() / vv
            arb_close(hy, hy_exp, 40, f"h(y) 2F1 vs log at y={yv}")
        else:
            arb_close(hy, arb(4).log() - arb(2), 40, "h(1) = log 4 - 2")
        gap = yv.log() - hy
        require(gap > arb(0), f"log(y) - h(y) > 0 at y={yv}")
        require(gap < yv * (arb(2) - yv.log()), f"log(y) - h(y) < y(2-log y) at y={yv}")
        if yv < arb(1):
            require(gap < arb(2) - arb(4).log(), f"log(y) - h(y) < 2-log 4 at y={yv}")

    # Certified d_k(eps) bound: 0 < (1 - d_k(eps))/eps < 1 + H_k
    for ev in [q_arb(1, 1000), q_arb(1, 10), q_arb(1, 4)]:
        require((arb(1) + ev).gamma() > (-GAMMA_E * ev).exp(), "Gamma(1+eps) > exp(-gamma*eps)")
        require((-GAMMA_E * ev).exp() > q_arb(3, 4), "exp(-gamma*eps) > 3/4")
        hk_a = arb(0)
        for k in range(51):
            if k >= 1:
                hk_a += arb(1) / arb(k)
            dk = (arb(k) + q_arb(3, 2)).gamma() * (arb(1) + ev).gamma() / (arb(k) + q_arb(3, 2) + ev).gamma()
            ratio = (arb(1) - dk) / ev
            require(ratio > arb(0) and ratio < arb(1) + hk_a, f"d_k bound k={k}, eps={ev}")
        # Check J_eps(y) bound (m=0)
        for yv in [q_arb(1, 100), q_arb(1, 10), q_arb(1, 2)]:
            je = J_eps_acb(acb(yv), acb(ev)).real
            delta0 = (arb(1) / yv - je) / ev
            require(delta0 > arb(0) and delta0 < (arb(1) - yv.log()) / yv, "Delta_eps m=0 bound")

    # Certified C_1(t), b_1(s, t), and uniform Jensen bound for m=(1,2), q=(1,-2), t=-3, alpha=1
    m1, m2, q1, q2_v, t_v = arb(1), arb(2), arb(1), arb(-2), arb(-3)
    at = A_t_arb(t_v, m1, m2, q1, q2_v, arb(1))

    def c1_term(ma):
        ma2 = acb(ma * ma)
        tc_a = acb(t_v)

        def f(xi, analytic):
            q_xi = ma2 - xi * (acb(1) - xi) * tc_a
            return (ma2 - tc_a / acb(2)) / q_xi * (acb(4) * q_xi).log(analytic=analytic)

        iv = acb.integral(f, acb(0), acb(1), rel_tol=arb(2) ** (-100), abs_tol=arb(2) ** (-100), eval_limit=10000).real
        return (arb(4) * ma * ma).log() - iv

    c1 = -(q1 * q1 * c1_term(m1) + q2_v * q2_v * c1_term(m2)) / (arb(2) * PI_ARB)
    print(f"  C_1(-3)/alpha [m=(1,2), q=(1,-2)] = {c1.str(15)}")

    def compute_b1_and_Beps(s_v, eps_list):
        sq_s = s_v.sqrt()
        e1 = (s_v + m1 * m1 - m2 * m2) / (arb(2) * sq_s)
        e2 = (s_v + m2 * m2 - m1 * m1) / (arb(2) * sq_s)
        sig12 = m1 * m1 + m2 * m2
        xs = (s_v - sig12) / arb(2)
        xu = (s_v - sig12 + t_v) / arb(2)
        # (weight, ma, mb, ea, eb, X)
        terms = [
            (arb(2) * q1 * q1, m1, m1, e1, e1, m1 * m1),
            (arb(2) * q2_v * q2_v, m2, m2, e2, e2, m2 * m2),
            (-arb(2) * q1 * q1, m1, m1, e1, e1, m1 * m1 - t_v / arb(2)),
            (-arb(2) * q2_v * q2_v, m2, m2, e2, e2, m2 * m2 - t_v / arb(2)),
            (arb(4) * q1 * q2_v, m1, m2, e1, e2, xs),
            (-arb(4) * q1 * q2_v, m1, m2, e1, e2, xu),
        ]
        b1_sum = arb(0)
        a_sum = arb(0)
        b_eps_sums = [arb(0) for _ in eps_list]
        for wt, ma, mb, ea, eb, xv in terms:
            ma2, mb2, ea_c, eb_c, xc = acb(ma * ma), acb(mb * mb), acb(ea), acb(eb), acb(xv)

            def fa(xi, _an):
                q_xi = xi * xi * ma2 + (acb(1) - xi) ** 2 * mb2 + acb(2) * xi * (acb(1) - xi) * xc
                return xc / q_xi

            def fb1(xi, an):
                q_xi = xi * xi * ma2 + (acb(1) - xi) ** 2 * mb2 + acb(2) * xi * (acb(1) - xi) * xc
                e_xi = xi * ea_c + (acb(1) - xi) * eb_c
                y_xi = q_xi / (e_xi * e_xi)
                if an and (y_xi.real > arb(0)) is not True:
                    return acb("nan")
                return (xc / q_xi) * h_of_y_acb(y_xi, an)

            a_sum += wt * acb.integral(fa, acb(0), acb(1), rel_tol=arb(2) ** (-80), abs_tol=arb(2) ** (-80), eval_limit=20000).real
            b1_sum += wt * acb.integral(fb1, acb(0), acb(1), rel_tol=arb(2) ** (-80), abs_tol=arb(2) ** (-80), eval_limit=20000).real
            for idx, ev in enumerate(eps_list):
                ec = acb(ev)

                def fbe(xi, an, _ec=ec):
                    q_xi = xi * xi * ma2 + (acb(1) - xi) ** 2 * mb2 + acb(2) * xi * (acb(1) - xi) * xc
                    e_xi = xi * ea_c + (acb(1) - xi) * eb_c
                    y_xi = q_xi / (e_xi * e_xi)
                    if an and (y_xi.real > arb(0)) is not True:
                        return acb("nan")
                    return (xc / (e_xi * e_xi)) * J_eps_acb(y_xi, _ec)

                b_eps_sums[idx] += wt * acb.integral(fbe, acb(0), acb(1), rel_tol=arb(2) ** (-80), abs_tol=arb(2) ** (-80), eval_limit=20000).real
        pref = -arb(1) / (arb(4) * PI_ARB)
        return pref * a_sum, pref * b1_sum, [pref * v for v in b_eps_sums]

    eps_list = [q_arb(1, 100), q_arb(1, 10), q_arb(1, 4)]
    for s_int in [100, 1000]:
        sv = arb(s_int)
        ast, b1v, be_list = compute_b1_and_Beps(sv, eps_list)
        # Check A(s,t) == -Re F_QED(s+i0+, t)
        f_re = F_qed_acb(acb(sv, arb(10) ** (-30)), acb(t_v), (m1, m2, m1, m2), (q1, q2_v, -q1, -q2_v), arb(1)).real
        arb_close(ast, -f_re, 18, f"A(s,t) vs -Re F_QED at s={s_int}")
        require(abs(b1v + at * sv.log() - c1) < arb(10) / sv, f"b_1 asymptotic at s={s_int}")
        for ev, bev in zip(eps_list, be_list):
            for lam_v, e_v, mu_v in [
                (q_arb(1, 100), arb(1), arb(1)),
                (q_arb(1, 1000), arb(3), q_arb(1, 2)),
                (arb(5), q_arb(1, 2), arb(2)),
            ]:
                log_r = (
                    (lam_v * lam_v / (arb(4) * PI_ARB * mu_v * mu_v)) ** ev
                    / (ev * (arb(1) + ev).gamma())
                    * bev
                    - (e_v / mu_v) ** (arb(2) * ev) / ev * ast
                )
                jensen_rhs = (e_v / mu_v) ** (arb(2) * ev) * (
                    ast * ((arb(4) * PI_ARB * e_v * e_v / (lam_v * lam_v)).log() - GAMMA_E + PI_ARB * PI_ARB * ev / arb(4))
                    - b1v
                )
                require(-log_r < jensen_rhs, f"Jensen bound s={s_int}, eps={ev}")
        print(f"  s={s_int}: (b_1 + A*log s)/alpha = {(b1v + at * sv.log()).str(10)}")

    # Theorem 4.2(b) constants
    rho = arb(2) + arb(3).sqrt()
    arb_close((rho + arb(1) / rho) / arb(2), arb(2), 40, "(rho+1/rho)/2 = 2")
    require(rho - arb(1) > arb(2), "rho - 1 > 2")
    require(rho.log() > arb(1), "log(rho) > 1")
    require(arb(4) / (rho - arb(1)) < arb(2), "4/(rho-1) < 2")
    print("  Section 4 checks passed.")


def check_section_5():
    print("=== Section 5: Lemmas 5.1-5.2, Prop. 5.3, Theorem 5.4 ===")
    # Symbolic D_{t,eps} and Gegenbauer ODE + IBP
    t, p, eps = sp.symbols("t p eps", real=True)
    w_fn = sp.Function("w")(t)
    phi_fn = sp.Function("phi")(t)
    d_expr = sp.expand(sp.powsimp(sp.expand(sp.diff(w_fn ** (1 + eps) * sp.diff(w_fn ** (-eps) * phi_fn, t), t))))
    d_target = w_fn * sp.diff(phi_fn, t, 2) + (1 - eps) * sp.diff(w_fn, t) * sp.diff(phi_fn, t) - eps * sp.diff(w_fn, t, 2) * phi_fn
    require(sp.simplify(d_expr - d_target) == 0, "D_{t,eps} symbolic identity")

    # Concrete IBP test for l = 1..5, eps = 1/4, p = 3, phi = (t+4)^3 (t+1)^3 on [-4, -1]
    p_v = Z(3)
    ep_v = R(1, 4)
    lam_v = R(1, 2) + ep_v
    wt = -t * (1 + t / (Z(4) * p_v**2))
    xt = 1 + t / (Z(2) * p_v**2)
    phi_c = (t + 4) ** 3 * (t + 1) ** 3
    dphi_c = sp.expand(wt * sp.diff(phi_c, t, 2) + (1 - ep_v) * sp.diff(wt, t) * sp.diff(phi_c, t) - ep_v * sp.diff(wt, t, 2) * phi_c)
    for ell in range(1, 6):
        cl = sp.gegenbauer(ell, lam_v, xt)
        lhs = sp.integrate(phi_c * cl, (t, -4, -1))
        rhs = -Z(4) * p_v**2 / (Z(ell) * (Z(ell) + Z(1) + Z(2) * ep_v)) * sp.integrate(dphi_c * cl, (t, -4, -1))
        require(sp.simplify(lhs - rhs) == 0, f"Gegenbauer 2-IBP l={ell}")

    # Lemma 5.1 constants and p-power cancellation
    lam_s = R(1, 2) + eps
    require(sp.simplify(-(1 + 2 * eps) + lam_s + (lam_s + 1) - 1) == 0, "Lemma 5.1 p-power")
    require(arb(2) ** q_arb(3, 8) < arb(2), "2^(3/8) < 2")
    require(arb(4) * arb(2).sqrt() < arb(6), "4*sqrt(2) < 6")
    require(192 + 192 * 4 * 6 == 4800, "Lemma 5.1 constant 4800")

    # Lemma 5.2: Fejer kernel derivatives and Fourier sums
    u, m_s = sp.symbols("u m", real=True)
    j_s = sp.Symbol("j", integer=True)
    fm = sp.sin(m_s * u) ** 2 / (sp.pi * m_s * sp.sin(u) ** 2)
    fm1_t = (m_s * sp.sin(2 * m_s * u) / sp.sin(u) ** 2 - Z(2) * sp.sin(m_s * u) ** 2 * sp.cos(u) / sp.sin(u) ** 3) / (sp.pi * m_s)
    fm2_t = (
        Z(2) * m_s**2 * sp.cos(2 * m_s * u) / sp.sin(u) ** 2
        - Z(4) * m_s * sp.sin(2 * m_s * u) * sp.cos(u) / sp.sin(u) ** 3
        + Z(2) * sp.sin(m_s * u) ** 2 * (1 + Z(2) * sp.cos(u) ** 2) / sp.sin(u) ** 4
    ) / (sp.pi * m_s)
    require(sp.cancel(sp.expand((sp.diff(fm, u) - fm1_t).rewrite(sp.exp))) == 0, "F_m' identity")
    require(sp.cancel(sp.expand((sp.diff(fm, u, 2) - fm2_t).rewrite(sp.exp))) == 0, "F_m'' identity")
    s1 = sp.summation(j_s * (1 - j_s / m_s), (j_s, 1, m_s - 1))
    s2 = sp.summation(j_s**2 * (1 - j_s / m_s), (j_s, 1, m_s - 1))
    require(sp.simplify(Z(4) * s1 - Z(2) * (m_s**2 - 1) / Z(3)) == 0, "F_m' Fourier sum")
    require(sp.simplify(Z(8) * s2 - Z(2) * m_s * (m_s**2 - 1) / Z(3)) == 0, "F_m'' Fourier sum")
    up_s, mp_s = sp.symbols("up mp", positive=True)
    t1_f = Z(2) * sp.integrate(
        sp.pi / (Z(4) * up_s**2) + sp.pi**2 / (Z(4) * mp_s * up_s**3),
        (up_s, sp.pi / (Z(2) * mp_s), sp.oo),
    )
    t2_f = Z(2) * sp.integrate(
        sp.pi * mp_s / (Z(2) * up_s**2)
        + sp.pi**2 / (Z(2) * up_s**3)
        + Z(3) * sp.pi**3 / (Z(8) * mp_s * up_s**4),
        (up_s, sp.pi / (Z(2) * mp_s), sp.oo),
    )
    require(sp.simplify(t1_f - Z(2) * mp_s) == 0, "F_m' tail integral = 2m")
    require(sp.simplify(t2_f - Z(6) * mp_s**2) == 0, "F_m'' tail integral = 6m^2")
    require(Fraction(2, 3) + 2 == Fraction(8, 3) and Fraction(8, 3) < 3, "||F_m'||_1 < 3m")
    require(Fraction(2, 3) + 6 == Fraction(20, 3) and Fraction(20, 3) < 7, "||F_m''||_1 < 7m^2")
    require(2 * 3 * 2 + 3 == 15 and 2 * 7 * 4 + 7 == 63, "V_N L1 constants")
    require(5 * 3 + 15 == 30 and 5 * 3 + 3 * 15 + 63 == 123, "K_N L1 constants")
    require(Fraction(45, 16) < 5 and arb(27) * arb(3).sqrt() / arb(16) < arb(3), "K_N trig bounds")

    # K_N symbolic derivatives
    V = sp.Function("V")(u)
    k0 = sp.cos(u) ** 5 * V
    k1 = -sp.diff(k0, u) / sp.cos(u)
    k2 = -sp.diff(k1, u) / sp.cos(u)
    require(
        sp.cancel(sp.expand((k1 * sp.cos(u) - (Z(5) * V * sp.sin(u) * sp.cos(u) ** 4 - sp.cos(u) ** 5 * sp.diff(V, u))).rewrite(sp.exp))) == 0,
        "K_N' * cos(u)",
    )
    require(
        sp.cancel(
            sp.expand(
                (
                    k2 * sp.cos(u)
                    - (
                        Z(5) * V * sp.cos(u) ** 2 * (Z(3) - Z(4) * sp.cos(u) ** 2)
                        - Z(9) * sp.sin(u) * sp.cos(u) ** 3 * sp.diff(V, u)
                        + sp.cos(u) ** 4 * sp.diff(V, u, 2)
                    )
                ).rewrite(sp.exp)
            )
        )
        == 0,
        "K_N'' * cos(u)",
    )

    # Exact polynomial reproduction of K_N for N = 5, deg k = 0..4 (6 + k <= 10 = 2N)
    def v_n_sym(n_val, var):
        expr = Z(1)
        for j in range(1, 2 * n_val):
            wt = Z(1) if j <= n_val else Z(2) - R(j, n_val)
            expr += Z(2) * wt * sp.cos(2 * j * var)
        return expr / sp.pi

    v5 = v_n_sym(5, u)
    for k in range(5):
        integrand_exp = sp.expand((sp.cos(u) ** 6 * (-sp.sin(u)) ** k * v5).rewrite(sp.exp))
        val = sp.integrate(integrand_exp, (u, -sp.pi / Z(2), sp.pi / Z(2)))
        expected = Z(1) if k == 0 else Z(0)
        require(sp.cancel(sp.expand(val - expected)) == 0, f"K_5 reproduction k={k}")

    # Tail constant and certified test on F(t) = 1/t at t_0 = -2, r = 1, a = 1/2
    rho = arb(2) + arb(3).sqrt()
    require(arb(128) / (rho * rho - arb(1)) < arb(12), "128/(rho^2-1) < 12")
    require((rho * rho).log() > arb(2), "log(rho^2) > 2")
    for n_val in [1, 3, 6]:
        def fk(uc, _an, _n=n_val):
            vn = acb(1)
            for j in range(1, 2 * _n):
                wt = acb(1) if j <= _n else q_acb(2 * _n - j, _n)
                vn += acb(2) * wt * (acb(2 * j) * uc).cos()
            vn = vn / PI_ACB
            return (uc.cos() ** 6) * vn / (acb(-2) - q_acb(1, 2) * uc.sin())

        approx = acb.integral(fk, -PI_ACB / acb(2), PI_ACB / acb(2), rel_tol=arb(2) ** (-100), abs_tol=arb(2) ** (-100), eval_limit=20000)
        # On D(-2, 1), |1/t| <= 1, so M_2 = 1
        require(abs(q_acb(-1, 2) - approx) < arb(12) * (rho ** (-2 * n_val)), f"K_{n_val} tail on 1/t")

    # Weighted-sup absorption constant
    require(Fraction(3, 12) * Fraction(4, 3) ** 2 == Fraction(4, 9), "Giaquinta 4/9")
    require(Fraction(4, 9) < Fraction(1, 2), "4/9 < 1/2")

    # Prop 5.3 coherent-state algebra (real inner products)
    gi, go, ph = sp.symbols("gi go ph", real=True)
    jc = go - gi
    exp_x = -R(1, 2) * go**2 - R(1, 2) * gi**2 + go * gi + sp.exp(sp.I * ph) * go * jc - sp.exp(-sp.I * ph) * jc * gi
    require(sp.simplify(exp_x.subs(ph, 0) - R(1, 2) * jc**2) == 0, "FK x=0 exponent")
    psi_x = exp_x - R(1, 2) * jc**2
    require(sp.simplify(sp.re(psi_x) + (1 - sp.cos(ph)) * jc**2) == 0, "FK Re Psi_Lambda")
    require(sp.simplify(sp.im(psi_x) - sp.sin(ph) * (go + gi) * jc) == 0, "FK Im Psi_Lambda")

    # Illustrative A(t_0) table for alpha = 1/137, q1 = q2 = 1, m1 = m2 = m
    alpha_em = q_arb(1, 137)
    print("  Illustrative A(t_0) [alpha=1/137, q1=q2=1, m1=m2=m]:")
    for num, den, label in [(1, 10, "1/10"), (1, 1, "1"), (10, 1, "10"), (100, 1, "100"), (1000000, 1, "10^6")]:
        tv = -q_arb(num, den)
        av = A_t_arb(tv, arb(1), arb(1), arb(1), arb(1), alpha_em)
        kmax = (arb(1) / av - arb(1)) / arb(2)
        require(av > arb(0) and av < arb(1), f"0 < A < 1 at -t/m^2={label}")
        print(f"    -t_0/m^2 = {label}: A(t_0) = {av.str(10)}, kappa_max = {kmax.str(10)}")
    print("  Section 5 checks passed.")


def check_section_6():
    print("=== Section 6: Propositions 6.1-6.4 ===")
    # Prop 6.1: symbolic 2-IBP identities
    b, dlt, c_e, eps = sp.symbols("b dlt c_e eps", positive=True)
    g = sp.Function("g")(b)
    gd = sp.exp(-dlt * b) * g
    ibp2 = sp.expand(sp.exp(dlt * b) * sp.diff(sp.diff(gd, b) / b, b))
    ibp2_t = sp.expand(sp.diff(sp.diff(g, b) / b, b) - Z(2) * dlt * sp.diff(g, b) / b + dlt * g / b**2 + dlt**2 * g / b)
    require(sp.simplify(ibp2 - ibp2_t) == 0, "Eikonal 2-IBP delta expansion")
    chi = sp.Function("chi")(b)
    g_chi = sp.exp(sp.I * chi)
    dg_over_b = sp.diff(sp.diff(g_chi, b) / b, b).subs(
        {
            sp.diff(chi, b, 2): c_e * (1 + 2 * eps) * b ** (-2 - 2 * eps),
            sp.diff(chi, b): -c_e * b ** (-1 - 2 * eps),
        }
    )
    dg_t = (sp.I * c_e * (2 + 2 * eps) * b ** (-3 - 2 * eps) - c_e**2 * b ** (-3 - 4 * eps)) * g_chi
    require(sp.simplify(dg_over_b - dg_t) == 0, "Eikonal (g'/b)' identity")

    # Bessel & Schlafli constants
    require(q_arb(1, 4).exp() < arb(2), "e^(1/4) < 2")
    require(arb(4) + arb(1) / PI_ARB < arb(5), "4 + 1/pi < 5")
    require(arb(11) / PI_ARB < arb(4), "11/pi < 4")
    require(PI_ARB / arb(6) > q_arb(1, 4), "pi/6 > 1/4")
    require(Fraction(3, 16) < Fraction(1, 4), "3/16 < 1/4")
    for nu in [arb(0), q_arb(1, 4), arb(2), q_arb(9, 4), arb(3)]:
        for xv in [arb(1), arb(4), arb(16), arb(100), arb(1000)]:
            require(abs(xv.bessel_j(nu)) < arb(5) / xv.sqrt(), f"|J_nu(x)| < 5/sqrt(x) nu={nu}, x={xv}")

    # Weber Mellin transform Gamma identity from Poisson integral of J_2 (for mu in (-2, -1))
    for mu_v in [q_arb(-7, 4), q_arb(-3, 2), q_arb(-5, 4)]:
        # J_2(x) = (2 x^2 / (3 pi)) int_0^1 (1-t^2)^(3/2) cos(x t) dt
        lhs_w = (
            q_arb(2, 3)
            / PI_ARB
            * (mu_v + arb(2)).gamma()
            * (PI_ARB * (mu_v + arb(2)) / arb(2)).cos()
            * q_arb(1, 2)
            * ((-mu_v - arb(1)) / arb(2)).gamma()
            * q_arb(5, 2).gamma()
            / ((arb(4) - mu_v) / arb(2)).gamma()
        )
        rhs_w = (arb(2) ** (mu_v - arb(1))) * ((arb(2) + mu_v) / arb(2)).gamma() / ((arb(4) - mu_v) / arb(2)).gamma()
        arb_close(lhs_w, rhs_w, 40, f"Weber-Poisson Gamma identity mu={mu_v}")

    # Certified I_0(q) via 2-IBP (plus 1 extra IBP for fast tail) and I_eps(q)
    eta = q_arb(1, 5)
    q_v = arb(1)
    e_v = arb(1)
    mu_v = arb(1)
    i0_exact = (
        acb(8)
        * PI_ACB
        * acb(eta)
        / acb(q_v * q_v)
        * (acb(q_v * q_v / (arb(4) * PI_ARB * GAMMA_E.exp() * e_v * e_v)) ** (I_ACB * acb(eta)))
        * (acb(1) - I_ACB * acb(eta)).gamma()
        / (acb(1) + I_ACB * acb(eta)).gamma()
    )

    def eik_i_eps_trunc(ev, b_max):
        ec = acb(ev)
        ce = arb(2) * eta * (arb(1) + ev).gamma() * (PI_ARB * mu_v * mu_v) ** (-ev)
        pref = -acb(2) * I_ACB * (acb(2) * PI_ACB) ** (acb(1) + ec) * acb(q_v) ** (-acb(2) - ec)

        def fi(bc, an):
            if an and (bc.real > arb(0)) is not True:
                return acb("nan")
            if ev == arb(0):
                chi_c = -acb(eta) * (acb(GAMMA_E) + (PI_ACB * acb(e_v * e_v) * bc * bc).log(analytic=an))
            else:
                chi_c = acb(eta) * (
                    (acb(1) + ec).gamma() * (PI_ACB * acb(mu_v * mu_v) * bc * bc).pow(-ec, analytic=an)
                    - acb((e_v / mu_v) ** (arb(2) * ev))
                ) / ec
            j2 = (acb(q_v) * bc).bessel_j(acb(2) + ec)
            fac = (
                I_ACB * acb(ce * (arb(2) + arb(2) * ev)) * bc.pow(-acb(1) - ec, analytic=an)
                - acb(ce * ce) * bc.pow(-acb(1) - acb(3) * ec, analytic=an)
            )
            return j2 * fac * (I_ACB * chi_c).exp()

        # Split off tiny [0, b_min] using certified |J_{2+eps}(x)| <= x^(2+eps)/4
        b_min = q_arb(1, 1000)
        iv = acb.integral(fi, acb(b_min), acb(b_max), rel_tol=arb(2) ** (-40), abs_tol=arb(2) ** (-40), eval_limit=40000)
        head_bnd = abs(pref) * q_arb(1, 4) * (
            abs(ce) * (arb(2) + arb(2) * ev) * b_min**2 / arb(2)
            + ce * ce * b_min ** (arb(2) - arb(2) * ev) / (arb(2) - arb(2) * ev)
        )
        # Certified tail on [b_max, inf) using |J_{2+eps}(b)| <= 5/sqrt(b) (q=1)
        tail_bnd = abs(pref) * arb(5) * (
            abs(ce) * (arb(2) + arb(2) * ev) + ce * ce
        ) * arb(2) / arb(b_max).sqrt()
        return pref * iv, head_bnd + tail_bnd

    i0_num, i0_err = eik_i_eps_trunc(arb(0), 100)
    require(abs(i0_num - i0_exact) < i0_err, "I_0(q) 2-IBP within certified tail")
    require(abs(i0_num - i0_exact) < q_arb(1, 100), "I_0(q) 2-IBP tight match at B=100")
    # Also check I_0(q) at eps=0 to tighter tolerance using 3rd IBP:
    # int_0^inf x^(-1-2i*eta) J_2(x) dx = (4+2i*eta) int_0^inf x^(-2-2i*eta) J_3(x) dx
    def f_j3(xc, an):
        if an and (xc.real > arb(0)) is not True:
            return acb("nan")
        return xc.pow(-acb(2) - acb(2) * I_ACB * acb(eta), analytic=an) * xc.bessel_j(acb(3))

    b_min_3 = q_arb(1, 1000)
    b_max_3 = arb(100)
    w_num = (acb(4) + acb(2) * I_ACB * acb(eta)) * acb.integral(
        f_j3, acb(b_min_3), acb(b_max_3), rel_tol=arb(2) ** (-50), abs_tol=arb(2) ** (-50), eval_limit=40000
    )
    w_exact = (acb(2) ** (-acb(1) - acb(2) * I_ACB * acb(eta))) * (acb(1) - I_ACB * acb(eta)).gamma() / (acb(2) + I_ACB * acb(eta)).gamma()
    # |J_3(x)| <= x^3/24 on [0,1], <= 5/sqrt(x) on [1,inf)
    w_err = abs(acb(4) + acb(2) * I_ACB * acb(eta)) * (
        b_min_3**2 / arb(48) + arb(5) * q_arb(2, 3) * b_max_3 ** q_arb(-3, 2)
    )
    require(abs(w_num - w_exact) < w_err and w_err < q_arb(1, 50), "Weber J_2 via J_3 certified")
    pref_w = (
        acb(16)
        * PI_ACB
        * acb(eta)
        * (acb(1) + I_ACB * acb(eta))
        / acb(q_v * q_v)
        * (acb(q_v * q_v / (PI_ARB * GAMMA_E.exp() * e_v * e_v)) ** (I_ACB * acb(eta)))
    )
    acb_close(i0_exact, pref_w * w_exact, 40, "I_0(q) exact vs pref_w * w_exact")
    require(
        abs(pref_w * w_num - i0_exact) < abs(pref_w) * w_err and abs(pref_w) * w_err < q_arb(1, 4),
        "I_0(q) via J_3 certified tail < 1/4",
    )

    # Schwarz reflection conj(I_0(q; eta)) = -I_0(q; -eta), O(alpha^2) expansion in UHP/LHP,
    # and finite-s massive-eikonal prefactor (2 p sqrt(s))^2 = (s - sigma_12)^2 beta_12^2
    def i0_formula(qv_a, ev_a, eta_a):
        return (
            acb(8)
            * PI_ACB
            * acb(eta_a)
            / acb(qv_a * qv_a)
            * (acb(qv_a * qv_a / (arb(4) * PI_ARB * GAMMA_E.exp() * ev_a * ev_a)) ** (I_ACB * acb(eta_a)))
            * (acb(1) - I_ACB * acb(eta_a)).gamma()
            / (acb(1) + I_ACB * acb(eta_a)).gamma()
        )

    for qv_a, ev_a, eta_a in [
        (arb(1), arb(1), q_arb(1, 5)),
        (arb(2), q_arb(7, 10), q_arb(-1, 5)),
        (arb(2), q_arb(7, 10), q_arb(3, 7)),
    ]:
        acb_close(
            i0_formula(qv_a, ev_a, eta_a).conjugate(),
            -i0_formula(qv_a, ev_a, -eta_a),
            40,
            "conj(I_0(q; eta)) = -I_0(q; -eta)",
        )
    a_sym, q_sym, e_sym, s_eik, m1_e, m2_e = sp.symbols("a_sym q_sym e_sym s_eik m1_e m2_e", positive=True)
    for sgn_i in [Z(1), Z(-1)]:
        eta_s = -a_sym * sgn_i
        m_eik_s = (
            sgn_i
            * s_eik
            * Z(8)
            * sp.pi
            * eta_s
            / q_sym**2
            * (q_sym**2 / (Z(4) * sp.pi * sp.exp(sp.EulerGamma) * e_sym**2)) ** (sp.I * eta_s)
            * sp.gamma(1 - sp.I * eta_s)
            / sp.gamma(1 + sp.I * eta_s)
        )
        ser_eik = sp.expand(sp.series(m_eik_s, a_sym, 0, 3).removeO())
        c1_exp = -Z(8) * sp.pi * s_eik / q_sym**2
        c2_exp = (
            Z(8)
            * sp.pi
            * sp.I
            * sgn_i
            * s_eik
            / q_sym**2
            * (sp.log(q_sym**2 / (Z(4) * sp.pi * e_sym**2)) + sp.EulerGamma)
        )
        require(sp.simplify(ser_eik.coeff(a_sym, 1) - c1_exp) == 0, f"Eikonal O(alpha) sgn={sgn_i}")
        require(sp.simplify(ser_eik.coeff(a_sym, 2) - c2_exp) == 0, f"Eikonal O(alpha^2) sgn={sgn_i}")
    sig12_e = m1_e**2 + m2_e**2
    require(
        sp.expand(
            (s_eik - (m1_e + m2_e) ** 2) * (s_eik - (m1_e - m2_e) ** 2)
            - ((s_eik - sig12_e) ** 2 - Z(4) * m1_e**2 * m2_e**2)
        )
        == 0,
        "2 p sqrt(s) = (s - sigma_12) beta_12",
    )
    ie_small = None
    for idx, ev in enumerate([q_arb(1, 1000), q_arb(1, 100), q_arb(1, 10), q_arb(1, 4)]):
        ie_num, ie_err = eik_i_eps_trunc(ev, 40)
        require(abs(ie_num) + ie_err < arb(100), f"I_eps bounded at eps={ev}")
        if idx == 0:
            ie_small = ie_num
    i0_40, _ = eik_i_eps_trunc(arb(0), 40)
    require(abs(ie_small - i0_40) < q_arb(1, 20), "I_{1/1000} close to I_0 on [10^-3, 40]")
    print(f"  I_0(1) exact [eta=1/5] = {i0_exact.str(10)}")

    # Prop 6.2: scalar QED box D_0 and Eq. (C.1)
    x1, x2, y1, y2, m_s, s_s, t_s, u_s, v_s, tau_s = sp.symbols("x1 x2 y1 y2 m s t u v tau", real=True)
    # Feynman Delta: (x2*q + y1*p1 - y2*p2)^2 - x2*t with p1.q=t/2, p2.q=-t/2, p1.p2=(s-2m^2)/2
    delta_box = (
        x2**2 * t_s + y1**2 * m_s**2 + y2**2 * m_s**2
        + Z(2) * x2 * y1 * (t_s / Z(2))
        - Z(2) * x2 * y2 * (-t_s / Z(2))
        - Z(2) * y1 * y2 * ((s_s - Z(2) * m_s**2) / Z(2))
        - x2 * t_s
    ).subs(x2, 1 - x1 - y1 - y2)
    delta_t = (-x1 * (1 - x1 - y1 - y2) * t_s + (y1 + y2) ** 2 * m_s**2 - y1 * y2 * s_s)
    require(sp.expand(delta_box - delta_t) == 0, "D_0 Feynman polynomial")
    # Jacobian u(1-u) du (1-u)^(2*eps-4) = v (1+v)^(-2*eps) dv
    vp = sp.Symbol("vp", positive=True)
    up = vp / (1 + vp)
    jac = up * (1 - up) * sp.diff(up, vp) * (1 - up) ** (2 * eps - 4)
    require(sp.simplify(jac - vp * (1 + vp) ** (-2 * eps)) == 0, "D_0 v-Jacobian")
    # Soft-point numerator: (p1+p3).(p2+p4) = s - u
    # p1.p2 = p3.p4 = (s-2m^2)/2, p1.p4 = p2.p3 = (2m^2-u)/2
    p13_p24 = Z(2) * (s_s - Z(2) * m_s**2) / Z(2) + Z(2) * (Z(2) * m_s**2 - u_s) / Z(2)
    require(sp.simplify(p13_p24 - (s_s - u_s)) == 0, "(p1+p3).(p2+p4) = s - u")
    # Gamma ratio series: 1 + gamma_E * eps + O(eps^2)
    gr = sp.gamma(1 - eps) * sp.gamma(1 + eps) ** 2 / sp.gamma(1 + 2 * eps)
    gr_ser = sp.series(gr, eps, 0, 2).removeO()
    require(sp.simplify(gr_ser - (1 + sp.EulerGamma * eps)) == 0, "D_0 Gamma ratio O(eps)")
    # Contour z_tau(t) = xi_tau * (1 - xi_tau)
    xi_t = t_s + sp.I * tau_s * t_s * (1 - 2 * t_s)
    z_t = sp.expand(xi_t * (1 - xi_t))
    require(sp.expand(sp.re(z_t) - (t_s * (1 - t_s) + tau_s**2 * t_s**2 * (1 - 2 * t_s) ** 2)) == 0, "Re z_tau")
    require(sp.expand(sp.im(z_t) - tau_s * t_s * (1 - 2 * t_s) ** 2) == 0, "Im z_tau")
    require(Fraction(1, 1) + Fraction(1, 64) + Fraction(1, 4) < 2, "|z| < 2t")
    require(Fraction(1, 16) / 5 == Fraction(1, 80), "1/80 contour bound")
    require(Fraction(1, 8) >= Fraction(1, 80) * (Fraction(1, 16) + Fraction(1, 2)), "1/80 upper-half bound")
    require(Fraction(3, 2) <= 2 and Fraction(9, 2) <= 5, "Lemma 4.1(5) u-pair constants")
    require(PI_ARB / arb(4) < arb(1), "pi/4 < 1")

    # Eq. (C.1) certified large-|s| check (alpha = 1, m = 1, q = 2, t = -4, E = 1)
    mv = arb(1)
    qv = arb(2)
    tv = acb(-4)
    ev_c = arb(1)
    gt = acb(g_ij_real_below(arb(-4), mv, mv))
    for th in [PI_ARB / arb(6), PI_ARB / arb(2), PI_ARB * q_arb(5, 6), -PI_ARB / arb(4)]:
        sc = acb(100000) * (I_ACB * acb(th)).exp()
        uc = acb(4) - sc - tv
        gs = g_ij_zeta(sc, mv, mv)
        gu = g_ij_zeta(uc, mv, mv)
        c1_amp = (
            acb(8)
            * (
                (acb(16) * PI_ACB**2 * acb(ev_c**4) / (acb(4) - sc)).log()
                + (sc - acb(2)) / tv * acb(2) * (acb(4) * PI_ACB * acb(ev_c**2) / (-tv)).log()
                + (sc - acb(2)) / uc * acb(2) * (acb(4) * PI_ACB * acb(ev_c**2) / (-uc)).log()
            )
            * gs
            - acb(8)
            * (
                (sc - acb(2)) / tv * (acb(16) * PI_ACB**2 * acb(ev_c**4) / (acb(4) - tv)).log()
                + (acb(2) - tv) / uc * acb(2) * (acb(4) * PI_ACB * acb(ev_c**2) / (-uc)).log()
            )
            * gt
            - acb(8)
            * (
                (sc - acb(2)) / uc * (acb(16) * PI_ACB**2 * acb(ev_c**4) / (sc + tv)).log()
                + (-acb(2) + sc + tv) / tv * acb(2) * (acb(4) * PI_ACB * acb(ev_c**2) / (-tv)).log()
            )
            * gu
        )
        sgn = arb(1) if th > arb(0) else arb(-1)
        lead = (
            acb(8)
            * sc
            / acb(qv * qv)
            * (
                I_ACB * PI_ACB * acb(sgn) * (acb(qv * qv) / (acb(4) * PI_ACB * acb(ev_c**2))).log()
                + gt * (acb(16) * PI_ACB**2 * acb(ev_c**4) / acb(4 + qv * qv)).log()
            )
        )
        require(abs(c1_amp - lead) / abs(sc) < q_arb(1, 20), "Eq. (C.1) O(s) leading term")

    # Prop 6.3: LLA W+ Regge trajectory
    eps_grid = [arb(10) ** (-8), arb(10) ** (-4), q_arb(1, 100), q_arb(1, 10), q_arb(1, 2), q_arb(99, 100)]
    for case_idx, (M_v, q_w, a_w) in enumerate([
        (arb(1), arb(1), q_arb(1, 10)),
        (arb(1), arb(10), q_arb(1, 2)),
        (arb(1), arb(100), arb(2)),
        (arb(1), q_arb(1, 10), q_arb(1, 100)),
    ]):
        r_w = q_w * q_w / (M_v * M_v + q_w * q_w)
        ell_r = -(arb(1) - r_w).log()
        d_r = ell_r * ell_r + arb(2) * r_w / (arb(1) - r_w)
        l_w = PI_ARB / a_w
        e_star = (M_v * M_v + q_w * q_w) / M_v * (GAMMA_E / arb(2)).exp() / (arb(4) * PI_ARB).sqrt()
        k_mu = d_r / (arb(2) * l_w)  # exact threshold k_mu = D_r / (2L)
        for ev in eps_grid:
            ec = acb(ev)
            h2f1 = acb(r_w).hypgeom_2f1(acb(1) - ec, ec, acb(1) + ec).real
            phi_r = (arb(1) - r_w) ** ev * h2f1
            require(phi_r > arb(1) - d_r * ev * ev, "Phi_r >= 1 - D_r * eps^2")
            gam_fac = (arb(1) - ev).gamma() * (-GAMMA_E * ev).exp()
            require(gam_fac > arb(1), "Gamma(1-eps) e^(-gamma*eps) > 1")
            f_eps = (-k_mu * ev).exp() * (arb(1) - (-arb(2) * l_w * ev).exp() * gam_fac * phi_r) / ev
            j_eff = arb(1) + (a_w / (arb(2) * PI_ARB)) * f_eps
            require(j_eff < arb(2), f"LLA j_eff < 2 at k_mu=D_r/(2L), eps={ev}")
        if case_idx == 0:
            log_ec = e_star.log() + l_w
            # Negative control: mu = M => k_mu = log(M^2 / E_c^2) = -2 log(E_c)
            k_neg = -arb(2) * log_ec
            ev_s = arb(10) ** (-8)
            ec_s = acb(ev_s)
            h_s = acb(r_w).hypgeom_2f1(acb(1) - ec_s, ec_s, acb(1) + ec_s).real
            phi_s = (arb(1) - r_w) ** ev_s * h_s
            gam_s = (arb(1) - ev_s).gamma() * (-GAMMA_E * ev_s).exp()
            f_pos = (-k_mu * ev_s).exp() * (arb(1) - (-arb(2) * l_w * ev_s).exp() * gam_s * phi_s) / ev_s
            j_pos = arb(1) + (a_w / (arb(2) * PI_ARB)) * f_pos
            f_neg = (-k_neg * ev_s).exp() * (arb(1) - (-arb(2) * l_w * ev_s).exp() * gam_s * phi_s) / ev_s
            j_neg = arb(1) + (a_w / (arb(2) * PI_ARB)) * f_neg
            require(j_pos < arb(2), "LLA threshold mu gives j_eff < 2")
            require(j_neg > arb(2), "LLA negative control mu=M gives j_eff > 2")
            print(f"  W+ LLA [M=1, q=1, alpha=1/10]: E_* = {e_star.str(10)}, log E_c = {log_ec.str(10)}, j_eff(mu_*, 10^-8) = {j_pos.str(12)}, j_eff(mu=M, 10^-8) = {j_neg.str(12)}")

    # Prop 6.4: sharpness constants and Q_k checks
    require(arb(2) / (arb(3) * PI_ARB) < arb(1), "2/(3*pi) < 1")
    require(Fraction(16, 15) ** 3 + 1 < 3 and arb(2).log() < arb(1), "Prop 6.4(a) K_eps constant")
    c_int = acb.integral(
        lambda yc, _an: (PI_ACB * yc).sin() ** 2 / (acb(1) + yc),
        acb(0),
        acb(1),
        rel_tol=arb(2) ** (-80),
        abs_tol=arb(2) ** (-80),
        eval_limit=5000,
    ).real
    require(c_int > q_arb(1, 4), "c_infty integral > 1/4")
    require(arb(2).log() / arb(2) - q_arb(5, 32) > q_arb(1, 6), "log(2)/2 - 5/32 > 1/6")
    require(arb(3) / (arb(8) * PI_ARB) < arb(2), "3/(8*pi) < 2")
    require(arb(3) / (arb(8) * arb(2).sqrt()) > q_arb(1, 4), "3/(8*sqrt(2)) > 1/4")
    require(q_arb(3, 2).sqrt() / arb(2) < q_arb(3, 4), "sqrt(3/2)/2 < 3/4")
    require(arb(96) > arb(1).exp(), "96 > e")
    for u_val in [16, 64, 256]:
        uv = arb(u_val)
        qk = acb.integral(
            lambda yc, _an: (yc.sin() + yc.sin() ** 2) / yc,
            acb(uv),
            acb(2 * uv),
            rel_tol=arb(2) ** (-60),
            abs_tol=arb(2) ** (-60),
            eval_limit=20000,
        ).real / uv
        require(qk > arb(1) / (arb(6) * uv), f"Q_k(-q_0^2) > 1/(6 U) at U={u_val}")
    # Check 4D gravity W^GR(iR, t) exponent sign: s log(-s) + u log(-u) + t log(-t) at s = 1000 i, t = -1
    sg = acb(0, 1000)
    tg = acb(-1)
    ug = -sg - tg
    gr_sum = sg * (-sg).log() + ug * (-ug).log() + tg * (-tg).log()
    arb_close(gr_sum.real / (PI_ARB * arb(1000)), arb(1), 2, "W^GR(iR, t) exponent +pi*R")
    # Euler reflection for |Gamma(1-Omega)/Gamma(1+Omega)| at Omega = -(n + 1/2)
    for n_gr in [0, 1, 5, 10]:
        x_gr = arb(n_gr) + q_arb(1, 2)
        lhs_gr = abs((arb(1) + x_gr).gamma() / (arb(1) - x_gr).gamma())
        rhs_gr = (x_gr / PI_ARB) * (x_gr.gamma() ** 2)
        arb_close(lhs_gr / rhs_gr, arb(1), 40, f"GR Gamma reflection n={n_gr}")
    print(f"  Prop 6.4(a) int_0^1 sin^2(pi y)/(1+y) dy = {c_int.str(10)}")
    print("  Section 6 checks passed.")


def main():
    print(
        f"PC-2998 certified verification "
        f"(Python {sys.version.split()[0]}, SymPy {sp.__version__}, python-flint {flint.__version__}, prec={ctx.prec})"
    )
    check_section_2()
    check_section_3()
    check_section_4()
    check_section_5()
    check_section_6()
    print(f"ALL {CHECK_COUNT} CHECKS PASSED.")


if __name__ == "__main__":
    main()
