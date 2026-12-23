#!/usr/bin/env python3
"""Certified interval-arithmetic verifier for PC-90639 (all k >= 84).

Uses python-flint (arb) rigorous ball arithmetic at 128-bit precision and exact
rational arithmetic (fractions.Fraction) to verify every numerical inequality
in proof.md for all integers k >= 84, with:
  s_0 = 2, gamma_0 = 2/5, p = s_0 / k, x_0 = exp(-p), z = (1 - x_0) / x_0^k,
  d = floor(k / 12), m = 11, M_Q = 720, L = M_Q * d.

Also checks:
  - the 8-state to 4-state automaton quotient (unique sign lift and exact
    truncated path-sum identities for n = 0..6) in exact Fraction arithmetic;
  - the exact 1D renewal sequence directly against the proved bounds at sample
    values k in {84, 85, 95, 96, 100, 107, 108, 200, 1000};
  - the exact algebraic 1D tail identity B(J, +) = 1 on small intervals.

Run (offline, single-core):
  python verify.py
"""

from fractions import Fraction
from flint import arb, ctx

ctx.prec = 128


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAILED {msg}")


def check_lt(name: str, lhs: arb, rhs: arb) -> None:
    if not (lhs < rhs):
        raise RuntimeError(f"FAILED {name}: lhs={lhs} not strictly < rhs={rhs}")
    print(f"[PASS] {name}: {lhs.str(10)} < {rhs.str(10)}")


def check_gt(name: str, lhs: arb, rhs: arb) -> None:
    if not (lhs > rhs):
        raise RuntimeError(f"FAILED {name}: lhs={lhs} not strictly > rhs={rhs}")
    print(f"[PASS] {name}: {lhs.str(10)} > {rhs.str(10)}")


def check_le(name: str, lhs: arb, rhs: arb) -> None:
    if not (lhs <= rhs):
        raise RuntimeError(f"FAILED {name}: lhs={lhs} not <= rhs={rhs}")
    print(f"[PASS] {name}: {lhs.str(10)} <= {rhs.str(10)}")


def verify_all_k() -> None:
    k0_int = 84
    d0_int = 7
    q_div = 12
    m = 11
    MQ = 720
    m_k_ub = 14
    s_star = MQ - m_k_ub - 1  # 705

    print(f"=== Certified arb verification (prec={ctx.prec} bits) for all k >= {k0_int} ===")
    k0 = arb(k0_int)
    pi = arb.pi()

    # Fixed exact rational parameters
    s0 = arb(2)
    g0 = arb(2) / arb(5)          # 0.4
    Delta = s0 - g0               # 8/5 = 1.6
    r_hi_q = Fraction(95, 7)      # 12 + 11/7
    r_hi = arb(95) / arb(7)

    eps_c = arb(1) / arb(10000)   # 1e-4
    b0 = arb(1) / arb(20)         # 0.05
    c_b = arb(2).log()            # log 2
    a_b = eps_c
    a_c = arb(11) * eps_c
    lam0 = eps_c / arb(4)         # 2.5e-5
    d1_ub = arb(2) / arb(10**7)   # 2e-7

    eps1 = arb(3) / arb(100)      # 0.03
    eps2 = arb(3) / arb(100)      # 0.03
    Z_star = arb(1) / arb(50)     # 0.02

    # ------------------------------------------------------------------
    # Step 1: Integer/geometric inequalities for all k >= 84
    # ------------------------------------------------------------------
    require(k0_int == q_div * d0_int, "k0 == 12 * 7")
    require(2 <= m and m == q_div - 1, "m == 11 >= 2")
    require(Fraction(q_div) + Fraction(q_div - 1, d0_int) == r_hi_q, "12 + 11/7 == 95/7")
    require(r_hi_q < m_k_ub, "95/7 < 14")
    require(MQ >= 2 * m_k_ub + 1, "MQ >= 2 * m_k_ub + 1")
    require(MQ >= m_k_ub + 2 * m, "MQ >= m_k_ub + 2 * m")
    require(s_star == 705 and s_star >= 1, "s_star == 705")
    Lk_min_q = Fraction(MQ) / r_hi_q
    Lk_max_q = Fraction(MQ, q_div)
    require(Lk_min_q == Fraction(1008, 19) and Lk_min_q > 53, "L/k >= 1008/19 > 53")
    require(Lk_max_q == 60, "L/k <= 60")
    require(Fraction(1, 20) / (2 * 60) == Fraction(1, 2400), "c_k == 1/(2400 k)")
    Lk_lb = arb(53)
    print(f"[PASS] Geometry: d >= {d0_int}, m = {m}, 12 d <= k <= (95/7) d, m_k <= {m_k_ub}, "
          f"s_* = {s_star}, L/k in [{Lk_min_q}, {Lk_max_q}] (>{53}), c_k = 1/(2400 k)")

    # ------------------------------------------------------------------
    # Step 2: 1D renewal lemma (Lemma 2.3: s_0 = 2, gamma_0 = 2/5, k >= 84)
    # ------------------------------------------------------------------
    th0 = arb(1) / arb(4)         # 0.25
    check_lt("pi / k0 < theta_0", pi / k0, th0)
    check_lt("theta_0 < pi / 2", th0, pi / arb(2))
    check_lt("s0 * exp(g0) < pi", s0 * g0.exp(), pi)

    sqrt_r_min = (-s0 / (arb(2) * k0)).exp()   # exp(-1/84)
    r_min = (-s0 / k0).exp()                   # exp(-1/42)
    require(Fraction(1, 4)**2 / 24 == Fraction(1, 384), "th0^2/24 == 1/384")

    m_mid = sqrt_r_min * pi * (arb(1) - th0**2 / arb(24)) - s0 * g0.exp()
    m_big = arb(2) * k0 * sqrt_r_min * (th0 / arb(2)).sin() - s0 * g0.exp()
    m_re = (-Delta - pi**2 / (arb(32) * k0)
            + s0 * (arb(1) - s0 / (arb(2) * k0)) * g0.exp() * (pi / arb(4)).cos())
    m_im = r_min * (pi / arb(4)) * (arb(1) - (pi / (arb(4) * k0))**2 / arb(6))

    m0 = arb(1) / arb(10)         # 0.1
    check_gt("m_mid > 0.11", m_mid, arb(11) / arb(100))
    check_gt("m_mid > m0 = 0.1", m_mid, m0)
    check_gt("m_big > 17", m_big, arb(17))
    check_gt("m_big > m0 = 0.1", m_big, m0)
    check_gt("m_re  > 0.48", m_re, arb(48) / arb(100))
    check_gt("m_re  > m0 = 0.1", m_re, m0)
    check_gt("m_im  > 0.76", m_im, arb(76) / arb(100))
    check_gt("m_im  > m0 = 0.1", m_im, m0)

    A0_raw = (arb(1) + s0) * (
        s0**2 * (arb(2) * g0).exp() / (arb(2) * Delta * (-arb(2) * Delta / k0).exp() * m0)
        + arb(1)
        + (s0 / Delta) * (g0 - arb(1) + Delta / k0).exp()
    )
    A0 = arb(95)
    check_lt("A0_raw < 91.9", A0_raw, arb(919) / arb(10))
    check_lt("A0_raw < A0 = 95", A0_raw, A0)

    # ------------------------------------------------------------------
    # Step 3: Bridge weights and Kotecky-Preiss closure parameters (5.2)
    # ------------------------------------------------------------------
    shift = a_b + b0 + c_b
    rho_ub = (-g0 * Lk_lb + shift).exp()
    check_lt("rho < 1.31e-9", rho_ub, arb(131) / arb(10**11))
    check_lt("rho < 1/2", rho_ub, arb(1) / arb(2))

    d1_raw = A0 * (-g0 * (Lk_lb - arb(1)) + shift).exp()
    check_lt("tilde_delta_1 < 1.86e-7", d1_raw, arb(186) / arb(10**9))
    check_lt("tilde_delta_1 < 2e-7", d1_raw, d1_ub)
    check_lt("tilde_delta_1 < 1/10", d1_ub, arb(1) / arb(10))
    check_lt("exp(1/5) < 2", (arb(1) / arb(5)).exp(), arb(2))

    a_w = arb(2) * d1_ub
    a_v = d1_ub
    check_lt("exp(a_w) < 2", a_w.exp(), arb(2))
    check_le("KP wall-to-wall: d1 * exp(a_w) <= a_w", d1_ub * a_w.exp(), a_w)
    check_le("KP vertical edge: 0.5 * d1 * exp(a_w) <= a_v",
             (arb(1) / arb(2)) * d1_ub * a_w.exp(), a_v)
    eps_c_q = Fraction(1, 10000)
    a_c_q = 11 * eps_c_q
    a_b_q = eps_c_q
    term3b_q = 2 * Fraction(1, 2) / (1 - Fraction(1, 2))
    require((9 + term3b_q) * eps_c_q == a_c_q, "KP contour block exact equality")
    require(eps_c_q == a_b_q, "KP bridge block exact equality")
    require(arb(2) in (arb(2) * (-c_b).exp() / (arb(1) - (-c_b).exp())), "2 in term3b arb ball")
    sig_d_ub = d1_ub / (arb(1) - rho_ub)
    check_lt("Sigma_delta < 2 * d1_ub", sig_d_ub, arb(2) * d1_ub)
    print(f"[PASS] KP exact: (9 + {term3b_q}) * {eps_c_q} == {a_c_q}, a_b == {a_b_q}")

    # ------------------------------------------------------------------
    # Step 4: Peierls constants J, J_E, p d^2 and log K (uniform in d >= 7)
    # ------------------------------------------------------------------
    # 12 d <= k <= (95/7) d  =>  p d = 2 d / k in [14/95, 1/6].
    c_pd2_q = Fraction(2) / r_hi_q     # 14/95
    c_JE_q = c_pd2_q / 2               # 7/95
    require(c_pd2_q == Fraction(14, 95) and c_JE_q == Fraction(7, 95), "c_pd2, c_JE")
    kap_k_lb = (arb(1) - (-s0).exp()) / arb(2) - arb(1) / arb(6)
    kap_m_q = Fraction(m, 2) * c_pd2_q  # 77/95
    require(kap_m_q == Fraction(77, 95) and kap_m_q > Fraction(265, 1000), "kap_m = 77/95 > 0.265")
    kap_star_q = Fraction(265, 1000)
    kap_star = arb(265) / arb(1000)
    check_gt("kap_k_lb > 0.2656", kap_k_lb, arb(2656) / arb(10000))
    check_gt("kap_k_lb > 0.265", kap_k_lb, kap_star)

    # log K = 4 log 4 + 64 L alpha + 16 beta + 36 lam0 = c_0 + c_1 * d (exact, L = 720 d)
    beta = a_c + b0
    c0_K = (arb(4) * arb(4).log()
            + arb(1280) * eps_c
            + arb(16) * beta
            + arb(36) * lam0)
    c1_K_q = Fraction(64 * 6 * MQ * 2, 10**7)
    require(c1_K_q == Fraction(55296, 10**6), "c_1 == 0.055296")
    c1_K = arb(55296) / arb(10**6)
    c_pd2 = arb(14) / arb(95)
    c_JE = arb(7) / arb(95)

    # Exact rational monotonicity slopes (with respect to d >= 7):
    sl_epsK_q = c1_K_q / s_star
    sl_x_q = kap_star_q - sl_epsK_q
    sl_y_q = c_JE_q - sl_epsK_q
    sl_Wy1_q = c_JE_q - 3 * sl_epsK_q
    sl_Wstep_q = c_pd2_q - 2 * sl_epsK_q
    sl_Kgm_q = c1_K_q - 2 * m * sl_x_q
    require(sl_epsK_q < Fraction(1, 10000), "c_1 / s_* < 1e-4")
    require(sl_x_q > Fraction(264, 1000), "slope(J_* - eps_*) > 0.264")
    require(sl_y_q > Fraction(73, 1000), "slope(J_{E,*} - eps_*) > 0.073")
    require(sl_Wy1_q > Fraction(73, 1000), "slope(J_{E,*} - eps_* - 2 eps_K) > 0.073")
    require(sl_Wstep_q > Fraction(147, 1000), "slope(p d^2_* - 2 eps_K) > 0.147")
    require(sl_Kgm_q < Fraction(-577, 100), "slope(log K - 2m(J_* - eps_*)) < -5.77")
    print("[PASS] Exact monotonicity slopes: K_1 = 0.055296, K_1/s_* < 1e-4, sl_x > 0.264, "
          "sl_y > 0.073, sl_Wy1 > 0.073, sl_Wstep > 0.147, sl_Kgm < -5.77")

    # ------------------------------------------------------------------
    # Step 5: 2x2 transfer matrix and E-cluster bound at d = 7, 8, 83
    # ------------------------------------------------------------------
    c1_t = arb(1) / (arb(1).exp() * eps1)
    c2_t = arb(1) / (arb(1).exp() * eps2)
    box_side = 3 * MQ + m_k_ub + 1
    require(box_side == 2175, "3*720 + 14 + 1 == 2175")

    def eval_U(d_int: int):
        da = arb(d_int)
        logK = c0_K + c1_K * da
        epsK = logK / arb(s_star)
        eps = epsK + eps1 + eps2
        J_s = kap_star * da
        JE_s = c_JE * da
        pd2_s = c_pd2 * da
        if d_int == 7:
            check_gt("d=7: J_* - eps > 1.78", J_s - eps, arb(178) / arb(100))
            check_gt("d=7: J_{E,*} - eps > 0.44", JE_s - eps, arb(44) / arb(100))
        check_gt(f"d={d_int}: J_* - eps > 0", J_s - eps, arb(0))
        check_gt(f"d={d_int}: J_{{E,*}} - eps > 0", JE_s - eps, arb(0))
        x = (-(J_s - eps)).exp()
        y = (-(JE_s - eps)).exp()
        W_tilde = sum(
            (-(JE_s - eps) - pd2_s * arb(w - 1) + arb(2) * epsK * arb(w)).exp()
            for w in range(1, m)
        )
        f = [arb(1)] + [y**h + Z_star * W_tilde * (y**(h - 1)) for h in range(1, m)]
        E_val = sum(f)
        g1 = x / (arb(1) - x)
        gm = (x**m) / (arb(1) - x)
        w03 = sum(
            f[h1] * f[h2] * (x**max(1, m - h1 - h2))
            for h1 in range(m) for h2 in range(m)
        ) / (arb(1) - x)
        b00, b01, b10, b11 = E_val * g1, w03, g1, E_val * g1
        a00 = b00 * g1 + b01 * g1
        a01 = b00 * gm + b01 * g1
        a10 = b10 * g1 + b11 * g1
        a11 = b10 * gm + b11 * g1
        row0 = a00 + a01
        row1 = a10 + a11
        check_lt(f"d={d_int}: row0(M_{{0,*}}) < 1", row0, arb(1))
        check_lt(f"d={d_int}: row1(M_{{0,*}}) < 1", row1, arb(1))
        det = (arb(1) - a00) * (arb(1) - a11) - a01 * a10
        check_gt(f"d={d_int}: det(I - M_{{0,*}}) > 0", det, arb(0))
        i00 = (arb(1) - a11) / det
        i10 = a10 / det
        i11 = (arb(1) - a00) / det
        G30 = g1 * i00 + g1 * i10
        G12 = i10 * b00 + i11 * b10
        Z_rhs = c2_t * (arb(2) * (w03 * G30)**2 + (gm * G12)**2)
        check_lt(f"d={d_int}: Z_rhs < Z_* = 0.02", Z_rhs, Z_star)
        K_gm2 = (logK - arb(2 * m) * (J_s - eps)).exp() / ((arb(1) - x)**2)
        U = arb(box_side)**2 * c1_t * K_gm2 * (arb(2) * G30**2 + G12**2)
        check_lt(f"d={d_int}: U(d) < lam0 / 2", U, lam0 / arb(2))
        if d_int == 7:
            check_lt("d=7: log K < 6.879", logK, arb(6879) / arb(1000))
            check_lt("d=7: x_* < 0.168", x, arb(168) / arb(1000))
            check_lt("d=7: y_* < 0.641", y, arb(641) / arb(1000))
            check_lt("d=7: W_tilde_* < 1.026", W_tilde, arb(1026) / arb(1000))
            check_lt("d=7: S_{E,*} < 2.815", E_val, arb(2815) / arb(1000))
            check_lt("d=7: w_{03,*} < 0.072", w03, arb(72) / arb(1000))
            check_lt("d=7: G_{30,*} < 0.273", G30, arb(273) / arb(1000))
            check_lt("d=7: G_{12,*} < 0.343", G12, arb(343) / arb(1000))
        print(f"       (d={d_int}: logK={logK.str(8)}, x={x.str(8)}, y={y.str(8)}, "
              f"W_tilde={W_tilde.str(8)}, S_E={E_val.str(8)}, w03={w03.str(8)}, "
              f"G30={G30.str(8)}, G12={G12.str(8)}, log(U)={U.log().str(8)})")
        return row0, row1, Z_rhs, U

    r0_7, r1_7, Z_7, U_7 = eval_U(7)
    check_lt("d=7: row0(M_{0,*}) < 0.15", r0_7, arb(15) / arb(100))
    check_lt("d=7: row1(M_{0,*}) < 0.27", r1_7, arb(27) / arb(100))
    check_lt("d=7: Z_rhs < 0.0095", Z_7, arb(95) / arb(10000))
    check_lt("d=7: U(7) < 1.90e-7", U_7, arb(190) / arb(10**9))

    _, _, _, U_8 = eval_U(8)
    check_lt("d=8: U(8) < 1.89e-10", U_8, arb(189) / arb(10**12))
    _, _, _, U_83 = eval_U(83)
    check_lt("d=83: U(83) < 3.87e-216", U_83, arb(387) / arb(10**218))

    # ------------------------------------------------------------------
    # Step 6: Perturbation margins and density bound (H3)
    # ------------------------------------------------------------------
    eta_max = arb(1) / arb(1000)
    check_lt("complex factor: exp(4*eta_max)/cos(2*eta_max) < 4",
             (arb(4) * eta_max).exp() / (arb(2) * eta_max).cos(), arb(4))
    check_lt("complex margin: exp(4*eta_max)/cos(2*eta_max) * lam0 < eps_c",
             (arb(4) * eta_max).exp() / (arb(2) * eta_max).cos() * lam0, eps_c)
    check_lt("exp(1) - 1 < 2", arb(1).exp() - arb(1), arb(2))

    eta_d = arb(2).log()
    check_lt("density margin: exp(eta_d) * lam0 < eps_c", eta_d.exp() * lam0, eps_c)
    delta_V = (arb(2) / eta_d) * eps_c / (arb(1) - (-b0).exp())
    check_lt("delta_V < 0.00592", delta_V, arb(592) / arb(10**5))
    check_lt("delta_V < 1", delta_V, arb(1))
    two_delta_V = arb(2) * delta_V
    check_lt("2 * delta_V < 0.0119", two_delta_V, arb(119) / arb(10**4))
    check_lt("2 * delta_V < 0.02", two_delta_V, arb(1) / arb(50))

    # k * z = k * (1 - exp(-2/k)) * exp(2) >= 2 * (1 - 1/84) * exp(2)
    kz_lb = s0 * (arb(1) - s0 / (arb(2) * k0)) * s0.exp()
    check_gt("k * z > 14.6", kz_lb, arb(146) / arb(10))
    k_rho_H_lb = kz_lb * (arb(1) - delta_V) / (arb(1) + arb(2) * kz_lb)
    check_gt("k * rho_H > 0.48", k_rho_H_lb, arb(48) / arb(100))
    require(Fraction(146, 10) * (1 - Fraction(592, 10**5)) / (1 + 2 * Fraction(146, 10))
            > Fraction(48, 100), "14.6*(1-0.00592)/(1+2*14.6) > 0.48")
    check_gt("k * rho_H > 2 * delta_V", k_rho_H_lb, two_delta_V)
    print("[PASS] Exact rational: 14.6 * (1 - 0.00592) / (1 + 2 * 14.6) > 0.48")

    # ------------------------------------------------------------------
    # Step 7: Exact 8-state vs 4-state automaton quotient check (Fraction)
    # ------------------------------------------------------------------
    print("\n=== Exact 8-state vs 4-state automaton quotient check (Fraction) ===")
    verify_8state_quotient()

    # ------------------------------------------------------------------
    # Step 8: Direct spot-checks of the exact 1D renewal sequence (arb)
    # ------------------------------------------------------------------
    print("\n=== Direct 1D renewal spot-checks (arb) ===")
    for k_int in (84, 85, 95, 96, 100, 107, 108, 200, 1000):
        k = arb(k_int)
        p = s0 / k
        x0 = (-p).exp()
        q = arb(1) - x0
        C = arb(1) / (arb(1) + (k - arb(1)) * q)
        ubar = ((-s0).exp() + p - arb(1)).exp()
        d = k_int // q_div
        m_min = (k_int + 1) // d - 1
        m_k = (k_int + d - 1) // d
        require(d >= d0_int and 2 * d - 1 <= k_int and m <= m_min and m_k <= m_k_ub,
                f"geometry at k={k_int}")
        N = 4 * k_int
        u = [arb(0)] * (N + 1)
        u[0] = arb(1)
        for n in range(1, k_int):
            u[n] = x0 * u[n - 1]
        for n in range(k_int, N + 1):
            u[n] = x0 * u[n - 1] + q * u[n - k_int]
        require(C < ubar, f"C < ubar at k={k_int}")
        for n in range(k_int, N + 1):
            require(u[n] < ubar, f"u_{n} < ubar at k={k_int}")
            require(abs(u[n] / C - arb(1)) < A0 * (-g0 * arb(n) / k).exp(),
                    f"|delta_{n}| < bound at k={k_int}")
        print(f"[PASS] k={k_int}: d={d}, m_min={m_min}, m_k={m_k}, "
              f"u_n < ubar and |delta_n| < A0*exp(-g0*n/k) for all n in [{k_int}, {N}]")

    # ------------------------------------------------------------------
    # Step 9: Direct spot-check of 1D tail identity B(J, +) = 1 (arb)
    # ------------------------------------------------------------------
    print("\n=== Direct 1D tail-identity spot-checks (arb) ===")
    for k_int in (3, 4, 5):
        k = arb(k_int)
        p = s0 / k
        x0 = (-p).exp()
        q = arb(1) - x0
        z = q / (x0 ** k_int)
        C = arb(1) / (arb(1) + (k - arb(1)) * q)
        c_a = (k - arb(1)) * p + C.log()
        for M in (k_int - 1, k_int, 6, 10):
            dp = {None: arb(1)}
            for x in range(M):
                ndp = dict(dp)
                for last, w in dp.items():
                    if last is None:
                        dL = max(0, k_int - 1 - x)
                        ndp[x] = ndp.get(x, arb(0)) + w * z * (-p * arb(dL)).exp()
                    elif x >= last + k_int:
                        ndp[x] = ndp.get(x, arb(0)) + w * z
                dp = ndp
            total = arb(0)
            for last, w in dp.items():
                dR = 0 if last is None else max(0, last + k_int - M)
                total += w * (-p * arb(dR)).exp()
            val = total * (c_a - p * arb(M)).exp()
            require(arb(1) in val and abs(val - arb(1)) < arb(1) / arb(10**30),
                    f"B(J, +) == 1 at k={k_int}, M={M}")
    print("[PASS] B(J, +) == 1 contains 1 within 1e-30 for k in {3,4,5}, M in {k-1,k,6,10}")
    print("\nALL CHECKS PASSED.")


def verify_8state_quotient() -> None:
    m_t = 3
    x = Fraction(1, 5)
    y = Fraction(1, 3)
    mu_E = Fraction(7, 5)
    f = [Fraction(1)] + [mu_E * y**h for h in range(1, m_t)]
    E_v = sum(f)
    g1 = x / (1 - x)
    gm = x**m_t / (1 - x)
    w03 = sum(
        f[h1] * f[h2] * x**max(1, m_t - h1 - h2)
        for h1 in range(m_t) for h2 in range(m_t)
    ) / (1 - x)

    cls_map = {
        ("L", "U"): (0, "+"), ("R", "D"): (0, "-"),
        ("R", "U"): (1, "+"), ("L", "D"): (1, "-"),
        ("D", "R"): (2, "+"), ("U", "L"): (2, "-"),
        ("U", "R"): (3, "+"), ("D", "L"): (3, "-"),
    }
    inv_map = {v: k for k, v in cls_map.items()}
    rot180 = {"U": "D", "D": "U", "R": "L", "L": "R"}

    def seg_wt(pd: str, d: str, nd: str) -> Fraction:
        if d in ("D", "L"):
            pd, d, nd = rot180[pd], rot180[d], rot180[nd]
        if d == "U":
            if (pd, nd) == ("L", "L"):
                return E_v * g1
            if (pd, nd) == ("L", "R"):
                return w03
            if (pd, nd) == ("R", "L"):
                return g1
            if (pd, nd) == ("R", "R"):
                return E_v * g1
        else:
            if (pd, nd) == ("D", "U"):
                return gm
            return g1
        raise RuntimeError(f"unexpected transition {(pd, d, nd)}")

    B = [[E_v * g1, w03], [g1, E_v * g1]]
    CM = [[g1, gm], [g1, g1]]
    for (pd, d), (c, _sgn) in cls_map.items():
        nds = ("L", "R") if d in ("U", "D") else ("D", "U")
        seen = set()
        for nd in nds:
            nc, _nsgn = cls_map[(d, nd)]
            require(nc not in seen, f"non-unique lift from {(pd, d)} to {nc}")
            seen.add(nc)
            w4 = B[c][nc - 2] if c in (0, 1) else CM[c - 2][nc]
            require(seg_wt(pd, d, nd) == w4, f"weight mismatch at {(pd, d, nd)}")

    def matmul(X, Y):
        return [[X[i][0] * Y[0][j] + X[i][1] * Y[1][j] for j in range(2)] for i in range(2)]

    def step8(vec):
        out = {st: Fraction(0) for st in cls_map}
        for (pd, d), val in vec.items():
            if val == 0:
                continue
            for nd in (("L", "R") if d in ("U", "D") else ("D", "U")):
                out[(d, nd)] += val * seg_wt(pd, d, nd)
        return out

    A = matmul(B, CM)
    for start, tgt_cls, mode in (((3, "+"), 0, "R30"), ((1, "+"), 2, "R12")):
        v = {st: Fraction(0) for st in cls_map}
        v[inv_map[start]] = Fraction(1)
        v = step8(v)
        Aq = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
        for q in range(7):
            mat = matmul(CM, Aq) if mode == "R30" else matmul(Aq, B)
            tot = v[inv_map[(tgt_cls, "+")]] + v[inv_map[(tgt_cls, "-")]]
            require(tot == mat[1][0], f"{mode} mismatch at q={q}")
            v = step8(step8(v))
            Aq = matmul(Aq, A)
    print("[PASS] 8-state -> 4-state unique lift and exact M_H M_0^n / M_0^n M_V sums for n = 0..6")


if __name__ == "__main__":
    verify_all_k()
