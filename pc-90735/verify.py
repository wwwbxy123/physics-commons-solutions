"""Certified verification for the thermal Casimir force between classical Coulomb slabs.

Uses exact rational arithmetic (fractions.Fraction) and rigorous ball arithmetic
(flint.arb) with zero floating-point operations and zero assert statements.
"""

from fractions import Fraction
import sys
from flint import arb, ctx


def fail(msg):
    sys.stdout.write("FAIL: " + msg + "\nNOT VERIFIED\n")
    sys.exit(1)


def require_true(cond, msg):
    if not cond:
        fail(msg)


def require_arb_pos(val, msg):
    if not (val > 0):
        fail(msg + " (got " + str(val) + ")")


def check_1_ball_self_energy():
    """Exact uniform-ball smearing self-energy C_{0,eta}(0) = 12/(5*sigma)."""
    # For sigma = 1, V_eta(r) = 3 - 4*r^2 on [0, 1/2], V_eta(r) = 1/r on [1/2, infty).
    r_b = Fraction(1, 2)
    v_in = Fraction(3, 1) - Fraction(4, 1) * r_b * r_b
    v_out = Fraction(1, 1) / r_b
    require_true(v_in == v_out, "V_eta continuity at r = sigma/2")
    dv_in = -Fraction(8, 1) * r_b
    dv_out = -Fraction(1, 1) / (r_b * r_b)
    require_true(dv_in == dv_out, "V_eta C^1 continuity at r = sigma/2")

    # C_{0,eta}(0)*sigma = 24 * int_0^{1/2} (3*r^2 - 4*r^4) dr
    #                    = 24 * (r^3 - (4/5)*r^5)|_0^{1/2}
    c0_eta_sigma = Fraction(24, 1) * (
        r_b ** 3 - Fraction(4, 5) * (r_b ** 5)
    )
    require_true(c0_eta_sigma == Fraction(12, 5), "C_{0,eta}(0)*sigma == 12/5")
    sys.stdout.write(
        "Check 1 PASS: C_{0,eta}(0)*sigma = " + str(c0_eta_sigma) + " (exact)\n"
    )


def check_2_mayer_and_ensemble():
    """Certified hard-core Mayer bounds, envelope margins, and canonical tails."""
    c0 = arb(1) / 100
    rho0 = arb(1) / 10000
    pi = arb.pi()
    e1 = arb(1).exp()
    v_sig = arb(4) * pi / 3
    self_fac = (arb(6) * c0 / 5).exp()

    # Check weak-coupling inverse Debye length kappa*sigma = sqrt(4*pi*c0*rho0)
    kappa_sig = (arb(4) * pi * c0 * rho0).sqrt()
    require_arb_pos(arb(1) / 250 - kappa_sig, "kappa*sigma < 1/250")

    # Case A: z_max = 4*rho (covers B = [log(rho/4), log(2*rho)] and P_{R,H} shift)
    m4_v = arb(2) * (arb(4) * rho0) * self_fac * v_sig
    em4_v = e1 * m4_v
    require_arb_pos(arb(1) / 100 - em4_v, "e*M_4*v_sigma < 1/100")
    err_w4 = (e1 / 4) * em4_v / (arb(1) - em4_v)
    require_arb_pos(arb(1) / 100 - err_w4, "W error ratio (4*rho) < 1/100")
    cm4 = arb(1) + (e1 / 2) * em4_v / (arb(1) - em4_v)
    require_arb_pos(arb(102) / 100 - cm4, "C_M (4*rho) < 102/100")
    ball_shift4 = cm4 * m4_v
    require_arb_pos(arb(1) / 100 - ball_shift4, "single-ball shift < 1/100")

    # Case B: z in [rho/4, 2*rho] on R^3 (single-slab pressure and envelope margins)
    m2_v = arb(2) * (arb(2) * rho0) * self_fac * v_sig
    em2_v = e1 * m2_v
    require_arb_pos(arb(1) / 200 - em2_v, "e*M_2*v_sigma < 1/200")
    err_w2 = (e1 / 4) * em2_v / (arb(1) - em2_v)
    c_lo = arb(2) * (arb(1) - self_fac * err_w2)
    c_up = arb(2) * self_fac * (arb(1) + err_w2)
    require_arb_pos(c_lo - arb(199) / 100, "c_lo > 199/100")
    require_arb_pos(arb(204) / 100 - c_up, "c_up < 204/100")

    # Envelope margins on B_1 = [log(rho/4), log(2*rho)] vs mu_0 = log(rho/2),
    # certifying the exact rounded expressions substituted from (15) into Proposition 3.3
    margin_left_rounded = arb(199) / 400 + arb(2).log() - arb(204) / 200
    margin_right_rounded = arb(398) / 100 - arb(4).log() - arb(204) / 200
    require_arb_pos(margin_left_rounded - arb(17) / 100, "rounded left envelope margin > 17/100")
    require_arb_pos(margin_right_rounded - arb(157) / 100, "rounded right envelope margin > 157/100")

    # Canonical tail truncation: rho_1 = 1/(100*sigma^3), rho_1' = 1/(80*sigma^3)
    rho1 = arb(1) / 100
    rho1p = arb(1) / 80
    pack_frac = rho1p * v_sig
    require_arb_pos(arb(1) / 10 - pack_frac, "packing fraction rho_1'*v_sigma < 1/10")
    tail_ratio = arb(2) * e1 * (arb(2) * rho0) * self_fac / rho1
    require_arb_pos(arb(1) / 5 - tail_ratio, "canonical tail base ratio < 1/5")

    # Lemma 2.3(d): under |h_D(r, r)| <= 1/(10*sigma), both C_eta^max <= 5/(2*sigma)
    # and exp((beta/2)*|h_D(r, r)|) <= exp(c0/20) < 101/100 hold.
    c_eta_max = arb(12) / 5 + arb(1) / 10
    z_p_ratio = arb(101) / 100
    require_arb_pos(z_p_ratio - (c0 / 20).exp(), "exp(c0/20) < 101/100")
    mg_v = arb(2) * (z_p_ratio * arb(2) * rho0) * (c0 * c_eta_max / 2).exp() * v_sig
    emg_v = e1 * mg_v
    require_arb_pos(arb(1) / 100 - emg_v, "e*M_G*v_sigma < 1/100")
    cm_g = arb(1) + (e1 / 2) * emg_v / (arb(1) - emg_v)
    ball_shift_g = cm_g * mg_v
    rho1_up_mult = arb(2) * z_p_ratio * (ball_shift_g + c0 * c_eta_max / 2).exp()
    rho1_lo_mult = (arb(2) / z_p_ratio) * (
        arb(1) - v_sig * (arb(2) * rho0) * rho1_up_mult
    )
    require_arb_pos(rho1_lo_mult - arb(19) / 10, "rho_1/z_A lower bound > 19/10")
    require_arb_pos(arb(21) / 10 - rho1_up_mult, "rho_1/z_A upper bound < 21/10")

    # Cavity and 4th-moment exponents (at C_eta^max <= 5/(2*sigma))
    exp_cav = arb(2) * c0 * c_eta_max + arb(2) * ball_shift_g
    exp_4th = arb(8) * c0 * c_eta_max + ball_shift_g
    require_arb_pos(arb(1) / 10 - exp_cav, "cavity exponent < 1/10")
    require_arb_pos(arb(1) / 4 - exp_4th, "4th-moment exponent < 1/4")

    sys.stdout.write(
        "Check 2 PASS: e*M_4*v_sigma < 1/100, C_M < 102/100, margins > (17/100, 157/100), "
        "tail ratio < 1/5, rho_1/z_A in (19/10, 21/10)\n"
    )


def check_3_periodic_greens_constant():
    """Certified upper bound C_G < 27 for the periodic image series of G_{P_{R,H}}."""
    pi = arb.pi()
    n_cut = 20

    # For each m != 0 in Z^2 and H = R, each n >= 1 term is bounded by
    # (2/R) * K_0(pi*n*|m|/4) <= (2/R) * sqrt(2/(n*|m|)) * exp(-pi*n*|m|/4).
    # Summing n >= 1 gives <= (2/R) * sqrt(2/|m|) / (exp(pi*|m|/4) - 1).
    finite_sum = arb(0)
    for m1 in range(-n_cut, n_cut + 1):
        for m2 in range(-n_cut, n_cut + 1):
            if m1 == 0 and m2 == 0:
                continue
            r = arb(m1 * m1 + m2 * m2).sqrt()
            term = arb(2) * (arb(2) / r).sqrt() / ((pi * r / 4).exp() - arb(1))
            finite_sum += term

    # Tail |m|_infty = k >= n_cut + 1: 8*k points per shell, |m| >= k,
    # 2*sqrt(2/k)/(exp(pi*k/4)-1) <= 4*exp(-pi*k/4) for k >= 21 (check factor!).
    k0 = arb(n_cut + 1)
    q = (-pi / 4).exp()
    # Verify 2*sqrt(2/k0) / (1 - exp(-pi*k0/4)) < 4 so each term <= 4*exp(-pi*k/4)
    shell_pref = arb(2) * (arb(2) / k0).sqrt() / (arb(1) - (-pi * k0 / 4).exp())
    require_arb_pos(arb(4) - shell_pref, "tail shell prefactor < 4")

    # sum_{k=k0}^infty 8*k * 4*q^k = 32 * q^{k0} * (k0 - (k0 - 1)*q) / (1 - q)^2
    tail_bound = (
        arb(32)
        * (q ** (n_cut + 1))
        * (k0 - (k0 - arb(1)) * q)
        / ((arb(1) - q) ** 2)
    )
    require_arb_pos(arb(1) / 1000 - tail_bound, "image series tail < 1/1000")

    c_g_bound = finite_sum + tail_bound
    require_arb_pos(arb(27) - c_g_bound, "C_G < 27")
    sys.stdout.write(
        "Check 3 PASS: certified C_G <= " + str(c_g_bound) + " < 27\n"
    )


def check_4_chernoff_and_threshold():
    """Certified Gaussian-to-box threshold and Chernoff lower-tail exponents."""
    c0 = arb(1) / 100
    rho0 = arb(1) / 10000
    pi = arb.pi()
    e1 = arb(1).exp()
    v_sig = arb(4) * pi / 3
    self_fac = (arb(6) * c0 / 5).exp()

    # Gaussian threshold on Q_ell = [-ell/2, ell/2]^2: chi_ell(y) >= exp(-1/4)/(2*pi*ell^2)
    g_thresh = (-arb(1) / 4).exp() / (arb(2) * pi)
    require_arb_pos(g_thresh - arb(1) / 9, "exp(-1/4)/(2*pi) > 1/9")

    # Floor threshold (1/40)*g_{0,M} with g_{0,M} <= (21/10)*|I_M|*z_A
    box_frac = arb(9) * arb(21) / (arb(40) * arb(10))
    require_arb_pos(arb(1) / 2 - box_frac, "box count fraction < 1/2")

    # Chernoff exponent at t = log(2) for Milestone 1 (back buffer delta_x = M/20):
    # With fixed C_ref = 12/(5*sigma) under G_P and |h_P(x,x)| <= 1/(10*sigma):
    # log Xi_{S^circ}^{(1/2)} <= (1/2)*c_up * z_A * |S^circ| <= (102/100) * z_A * |S^circ|,
    # log Xi_{S^circ} >= 2*(z_lo - self_fac*err_w2) * z_A * |S^circ| > (199/101) * z_A * |S^circ|.
    m2_v = arb(2) * (arb(2) * rho0) * self_fac * v_sig
    em2_v = e1 * m2_v
    err_w2 = (e1 / 4) * em2_v / (arb(1) - em2_v)
    z_up = arb(101) / 100
    z_lo = arb(100) / 101
    c_lo_p = arb(2) * (z_lo - self_fac * err_w2)
    require_arb_pos(c_lo_p - arb(199) / 101, "2*(z_lo - self_fac*err_w2) > 199/101")
    iso_rate = arb(102) / 100 - arb(199) / 101
    require_arb_pos(-iso_rate - arb(9) / 10, "isolated Chernoff rate < -9/10")

    # Buffer removal cost for delta_x = M/20 and side buffers (total volume <= (7/100)*M*ell^2
    # for ell >= 100*M): 2 * C_M * (2 * z_up * self_fac) * (7/100) * z_A * M * ell^2
    cm4 = arb(102) / 100
    buf_cost = arb(2) * cm4 * (arb(2) * z_up * self_fac) * (arb(7) / 100)
    # Markov factor: (log 2) * (1/2)
    markov_term = arb(2).log() / 2
    # Fixed-a leading exponent (buffer and decoupling are o(ell^2)):
    fixed_a_exp = markov_term + iso_rate
    require_arb_pos(-fixed_a_exp - arb(1) / 2, "fixed-a Chernoff exponent < -1/2")
    # Combined before decoupling (using |S^circ| >= (93/100)*M*ell^2):
    net_before_dec = markov_term + (arb(93) / 100) * iso_rate + buf_cost
    require_arb_pos(-net_before_dec - arb(2) / 10, "net exponent before decoupling < -2/10")

    # Decoupling cost prefactor: 9*zeta(3)/(2*pi*(1/20)^2) = 1800*zeta(3)/pi < 700
    z3 = arb(3).zeta()
    dec_pref = arb(1800) * z3 / pi
    require_arb_pos(arb(700) - dec_pref, "decoupling prefactor 1800*zeta(3)/pi < 700")

    # If M^3 >= 7000/z_A, decoupling <= (700/M^2)*ell^2 <= (1/10)*z_A*M*ell^2, leaving < -1/10
    final_exp = net_before_dec + arb(1) / 10
    require_arb_pos(-final_exp - arb(1) / 10, "final Milestone 1 Chernoff exponent < -1/10")

    sys.stdout.write(
        "Check 4 PASS: exp(-1/4)/(2*pi) > 1/9, decoupling prefactor < 700, "
        "Chernoff exponent <= " + str(final_exp) + " < -1/10\n"
    )


def check_5_casimir_and_semiconvexity():
    """Certified Casimir constants and semiconvexity kernel inequalities."""
    pi = arb.pi()
    z3 = arb(3).zeta()
    c_free = z3 / (arb(16) * pi)
    c_force = -z3 / (arb(8) * pi)

    require_arb_pos(c_free - arb(239141622519481) / (arb(10) ** 16), "zeta(3)/(16*pi) lower")
    require_arb_pos(arb(239141622519482) / (arb(10) ** 16) - c_free, "zeta(3)/(16*pi) upper")
    require_arb_pos(c_force - arb(-478283245038964) / (arb(10) ** 16), "-zeta(3)/(8*pi) lower")
    require_arb_pos(arb(-478283245038962) / (arb(10) ** 16) - c_force, "-zeta(3)/(8*pi) upper")

    # Step 5 constants: 4*zeta(3)/(3*pi) < 1 and 2*zeta(3)/pi < 1
    require_arb_pos(arb(1) - arb(4) * z3 / (arb(3) * pi), "4*zeta(3)/(3*pi) < 1")
    require_arb_pos(arb(1) - arb(2) * z3 / pi, "2*zeta(3)/pi < 1")

    # Spot-check |e^{-u}(1 +- u/4)| <= e^{-u/2} and |e^{-u}(1 +- u^2/8)| <= e^{-u/2}
    # (proved algebraically for all u >= 0 via e^{u/2} >= 1 + u/2 + u^2/8)
    for k in range(1, 200):
        u = arb(k) / 10
        rhs = (u / 2).exp()
        require_arb_pos(rhs - (arb(1) + u / 4), "e^{u/2} > 1 + u/4")
        require_arb_pos(rhs - (arb(1) + u * u / 8), "e^{u/2} > 1 + u^2/8")

    # Step 4 low-mode hyperbolic constants
    require_arb_pos(arb(1200) - arb(10).sinh() / 10, "sinh(10)/10 < 1200")
    require_arb_pos(arb(10).tanh() - arb(9999) / 10000, "tanh(10) > 9999/10000")

    sys.stdout.write(
        "Check 5 PASS: zeta(3)/(16*pi) = " + str(c_free)
        + ", -zeta(3)/(8*pi) = " + str(c_force) + "\n"
    )


def check_6_exact_gnz_and_schur():
    """Exact rational verification of configuration-dependent GNZ and Schur positivity."""
    # Part A: Exact Fraction verification on a 4-site hard-core model with
    # forbidden pairs (i,i) and (0,1),(1,0), arbitrary rational weights w_ij = exp(-beta*G_ij).
    n_sites = 4
    hc_forbid = {(0, 0), (1, 1), (2, 2), (3, 3), (0, 1), (1, 0)}
    # Symmetric positive rational matrix w[i][j] = exp(-beta*G[i][j])
    w_mat = [
        [Fraction(3, 5), Fraction(4, 5), Fraction(7, 10), Fraction(9, 10)],
        [Fraction(4, 5), Fraction(2, 3), Fraction(5, 6), Fraction(11, 12)],
        [Fraction(7, 10), Fraction(5, 6), Fraction(1, 2), Fraction(3, 4)],
        [Fraction(9, 10), Fraction(11, 12), Fraction(3, 4), Fraction(4, 7)],
    ]
    z = [Fraction(1, 3), Fraction(2, 5), Fraction(1, 4), Fraction(3, 7)]
    e_k = [Fraction(1, 2), Fraction(-3, 4), Fraction(5, 6), Fraction(-2, 3)]
    h_vec = [Fraction(2, 5), Fraction(-1, 3), Fraction(4, 7), Fraction(1, 2)]
    phi_vec = [Fraction(1, 2), Fraction(1, 3), Fraction(2, 5), Fraction(3, 4)]
    chi = [
        [Fraction(1, 2), Fraction(1, 5), Fraction(1, 7), Fraction(1, 9)],
        [Fraction(1, 5), Fraction(1, 2), Fraction(1, 6), Fraction(1, 8)],
        [Fraction(1, 7), Fraction(1, 6), Fraction(1, 2), Fraction(1, 5)],
        [Fraction(1, 9), Fraction(1, 8), Fraction(1, 5), Fraction(1, 2)],
    ]
    floor_val = Fraction(1, 10)

    def rho_tilde(occ, i):
        s = Fraction(0)
        for j in occ:
            s += chi[i][j]
        return s if s > floor_val else floor_val

    def psi(occ, i):
        return e_k[i] / rho_tilde(occ, i)

    def hc_ok(occ, i):
        for j in occ:
            if (i, j) in hc_forbid:
                return False
        return True

    def exp_neg_beta_v(qmap, i):
        # prod_{j in omega} exp(-beta * q_j * G_ij) = prod w_ij^{q_j}
        prod = Fraction(1)
        for j, q in qmap.items():
            if q == 1:
                prod *= w_mat[i][j]
            else:
                prod /= w_mat[i][j]
        return prod

    def xi_hat(occ, qmap, i):
        if not hc_ok(occ, i):
            return Fraction(0)
        e_neg = exp_neg_beta_v(qmap, i)
        return z[i] * (e_neg + Fraction(1) / e_neg)

    def zeta_hat(occ, qmap, i):
        if not hc_ok(occ, i):
            return Fraction(0)
        e_neg = exp_neg_beta_v(qmap, i)
        return z[i] * (e_neg - Fraction(1) / e_neg)

    # Enumerate all valid configurations
    configs = []
    weights = []
    for mask in range(1 << n_sites):
        sites = [i for i in range(n_sites) if (mask >> i) & 1]
        ok = True
        for a in range(len(sites)):
            for b in range(a + 1, len(sites)):
                if (sites[a], sites[b]) in hc_forbid:
                    ok = False
        if not ok:
            continue
        m = len(sites)
        for qbits in range(1 << m):
            qs = [1 if ((qbits >> t) & 1) else -1 for t in range(m)]
            wt = Fraction(1)
            for i in sites:
                wt *= z[i]
            for a in range(m):
                for b in range(a + 1, m):
                    if qs[a] * qs[b] == 1:
                        wt *= w_mat[sites[a]][sites[b]]
                    else:
                        wt /= w_mat[sites[a]][sites[b]]
            configs.append((frozenset(sites), dict(zip(sites, qs))))
            weights.append(wt)

    z_tot = sum(weights, Fraction(0))
    probs = [wt / z_tot for wt in weights]

    # Identity (1): E[F_psi * Q] = sum_i h_i * E[psi_i * xi_i]
    lhs1 = Fraction(0)
    rhs1 = Fraction(0)
    for (occ, qmap), p in zip(configs, probs):
        a_val = sum((q * psi(occ - {i}, i) for i, q in qmap.items()), Fraction(0))
        b_val = sum((psi(occ, i) * zeta_hat(occ, qmap, i) for i in range(n_sites)), Fraction(0))
        q_val = sum((q * h_vec[i] for i, q in qmap.items()), Fraction(0))
        lhs1 += p * (a_val - b_val) * q_val
        rhs1 += p * sum((h_vec[i] * psi(occ, i) * xi_hat(occ, qmap, i) for i in range(n_sites)), Fraction(0))
    require_true(lhs1 == rhs1, "Exact GNZ Identity (1)")

    # Identity (2): E[F_psi^2] with exact cancellation of linear Delta-psi terms
    lhs2 = Fraction(0)
    rhs2 = Fraction(0)
    quad_total = Fraction(0)
    for (occ, qmap), p in zip(configs, probs):
        a_val = sum((q * psi(occ - {i}, i) for i, q in qmap.items()), Fraction(0))
        b_val = sum((psi(occ, i) * zeta_hat(occ, qmap, i) for i in range(n_sites)), Fraction(0))
        lhs2 += p * (a_val - b_val) * (a_val - b_val)

        t1 = sum((psi(occ, i) * psi(occ, i) * xi_hat(occ, qmap, i) for i in range(n_sites)), Fraction(0))
        t2 = Fraction(0)
        for i in range(n_sites):
            for j in range(n_sites):
                p1, p2 = psi(occ, i), psi(occ, j)
                x1, x2 = xi_hat(occ, qmap, i), xi_hat(occ, qmap, j)
                z1, z2 = zeta_hat(occ, qmap, i), zeta_hat(occ, qmap, j)
                if (i, j) in hc_forbid:
                    t2 += p1 * p2 * z1 * z2
                else:
                    sh = (Fraction(1) / w_mat[i][j] - w_mat[i][j]) / 2
                    ch = (Fraction(1) / w_mat[i][j] + w_mat[i][j]) / 2
                    t2 += p1 * p2 * (x1 * x2 * sh - z1 * z2 * (ch - 1))
                    d2_p1 = psi(occ | {j}, i) - p1
                    d1_p2 = psi(occ | {i}, j) - p2
                    q_term = d2_p1 * d1_p2 * (z1 * z2 * ch - x1 * x2 * sh)
                    t2 += q_term
                    quad_total += p * q_term
        rhs2 += p * (t1 + t2)
    require_true(quad_total != Fraction(0), "GNZ quadratic Delta-psi term is non-zero")
    require_true(lhs2 == rhs2, "Exact GNZ Identity (2)")

    # Uncharged GNZ identity: E[(A_0 - B_0)^2]
    lhs3 = Fraction(0)
    rhs3 = Fraction(0)
    for (occ, qmap), p in zip(configs, probs):
        a0 = sum((phi_vec[i] for i in occ), Fraction(0))
        b0 = sum((phi_vec[i] * xi_hat(occ, qmap, i) for i in range(n_sites)), Fraction(0))
        lhs3 += p * (a0 - b0) * (a0 - b0)
        t1 = sum((phi_vec[i] * phi_vec[i] * xi_hat(occ, qmap, i) for i in range(n_sites)), Fraction(0))
        t2 = Fraction(0)
        for i in range(n_sites):
            for j in range(n_sites):
                x1, x2 = xi_hat(occ, qmap, i), xi_hat(occ, qmap, j)
                z1, z2 = zeta_hat(occ, qmap, i), zeta_hat(occ, qmap, j)
                if (i, j) in hc_forbid:
                    t2 += phi_vec[i] * phi_vec[j] * x1 * x2
                else:
                    sh = (Fraction(1) / w_mat[i][j] - w_mat[i][j]) / 2
                    ch = (Fraction(1) / w_mat[i][j] + w_mat[i][j]) / 2
                    t2 += phi_vec[i] * phi_vec[j] * (-x1 * x2 * (ch - 1) + z1 * z2 * sh)
        rhs3 += p * (t1 + t2)
    require_true(lhs3 == rhs3, "Exact Uncharged GNZ Identity")

    # Part B: Exact rational Schur-product positivity check on PSD G = A^T A
    a_mat = [
        [Fraction(1), Fraction(1, 2), Fraction(-1, 3), Fraction(1, 4)],
        [Fraction(0), Fraction(1), Fraction(1, 2), Fraction(-1, 5)],
        [Fraction(1, 3), Fraction(-1, 4), Fraction(1), Fraction(1, 2)],
        [Fraction(-1, 2), Fraction(1, 3), Fraction(1, 4), Fraction(1)],
    ]
    g_psd = [
        [
            sum((a_mat[k][i] * a_mat[k][j] for k in range(n_sites)), Fraction(0))
            for j in range(n_sites)
        ]
        for i in range(n_sites)
    ]
    g_schur = [[g_psd[i][j] * g_psd[i][j] for j in range(n_sites)] for i in range(n_sites)]

    # Verify Sylvester's criterion (all 4 leading principal minors > 0) for g_schur
    def det_frac(mat):
        n = len(mat)
        m = [list(row) for row in mat]
        det = Fraction(1)
        for col in range(n):
            piv = None
            for r in range(col, n):
                if m[r][col] != 0:
                    piv = r
                    break
            if piv is None:
                return Fraction(0)
            if piv != col:
                m[col], m[piv] = m[piv], m[col]
                det = -det
            pv = m[col][col]
            det *= pv
            for r in range(col + 1, n):
                fac = m[r][col] / pv
                for c in range(col, n):
                    m[r][c] -= fac * m[col][c]
        return det

    for k in range(1, n_sites + 1):
        sub = [[g_schur[i][j] for j in range(k)] for i in range(k)]
        require_true(det_frac(sub) > 0, "Schur leading minor k=" + str(k) + " > 0")

    sys.stdout.write(
        "Check 6 PASS: exact Fraction GNZ Identities (1), (2), Uncharged GNZ "
        "(0 error), and Schur-product Sylvester minors > 0\n"
    )


def check_7_slab_greens_identities():
    """Certified arb verification of slab Green's function identities."""
    pi = arb.pi()

    def ghat(x1, x2, q, h_val):
        xg = x1 if x1 >= x2 else x2
        xl = x2 if x1 >= x2 else x1
        return (
            arb(4)
            * pi
            / (q * (arb(2) * q * h_val).sinh())
            * (q * (h_val - xg)).sinh()
            * (q * (h_val + xl)).sinh()
        )

    # Check exact identity 1 - alpha_k^2 = sinh(2*q*H)*sinh(q*d') / (sinh(q*(H-x_A))*sinh(q*(H+x_B)))
    h_val = arb(50)
    x_a = arb(1) / 2
    x_b = arb(19) / 2
    d_p = x_b - x_a
    for q_num in [1, 3, 10, 20]:
        q = arb(q_num) / 20
        ak = ghat(x_a, x_a, q, h_val)
        bk = ghat(x_b, x_b, q, h_val)
        ck = ghat(x_a, x_b, q, h_val)
        alpha2 = ck * ck / (ak * bk)
        lhs = arb(1) - alpha2
        rhs = (
            (arb(2) * q * h_val).sinh()
            * (q * d_p).sinh()
            / ((q * (h_val - x_a)).sinh() * (q * (h_val + x_b)).sinh())
        )
        require_arb_pos(arb(10) ** (-40) - abs(lhs - rhs), "1 - alpha_k^2 exact identity")
        require_arb_pos((-arb(2) * q * d_p).exp() - alpha2, "alpha_k^2 < exp(-2*q*d')")

    # Check 0 <= G_hat(x0, x0; q) - G_hat(x1, x2; q) <= 4*pi*M for both A (x0=0) and B (x0=d)
    # using H = 25 >= 4*(d + M) so exp(-2*q*H) is resolved at 80 digits.
    m_val = arb(1)
    d_val = arb(4)
    h_val = arb(25)
    for q in [arb(1) / 100, arb(1) / 5, arb(1), arb(2)]:
        # Slab A: [-M, 0], x0 = 0
        g00 = ghat(arb(0), arb(0), q, h_val)
        for i in range(5):
            for j in range(5):
                x1 = -m_val * arb(i) / 4
                x2 = -m_val * arb(j) / 4
                xg = x1 if x1 >= x2 else x2
                xl = x2 if x1 >= x2 else x1
                diff_a = g00 - ghat(x1, x2, q, h_val)
                alg_a = (
                    arb(2)
                    * pi
                    / (q * (arb(2) * q * h_val).sinh())
                    * (
                        ((arb(2) * q * h_val).cosh() - (arb(2) * q * h_val - q * (xg - xl)).cosh())
                        + ((q * (xg + xl)).cosh() - arb(1))
                    )
                )
                require_arb_pos(arb(10) ** (-40) - abs(diff_a - alg_a), "alg identity A")
                if i == 0 and j == 0:
                    require_arb_pos(arb(10) ** (-40) - abs(diff_a), "G_hat(0,0) - G_hat(0,0) == 0")
                else:
                    require_arb_pos(diff_a, "G_hat(0,0) - G_hat(x1,x2) > 0")
                require_arb_pos(arb(4) * pi * m_val - diff_a, "G_hat diff A < 4*pi*M")
        # Slab B: [d, d+M], x0 = d
        gdd = ghat(d_val, d_val, q, h_val)
        for i in range(5):
            for j in range(5):
                x1 = d_val + m_val * arb(i) / 4
                x2 = d_val + m_val * arb(j) / 4
                xg = x1 if x1 >= x2 else x2
                xl = x2 if x1 >= x2 else x1
                diff_b = gdd - ghat(x1, x2, q, h_val)
                alg_b = (
                    arb(2)
                    * pi
                    / (q * (arb(2) * q * h_val).sinh())
                    * (
                        ((arb(2) * q * h_val).cosh() - (arb(2) * q * h_val - q * (xg - xl)).cosh())
                        + ((q * (xg + xl)).cosh() - (arb(2) * q * d_val).cosh())
                    )
                )
                require_arb_pos(arb(10) ** (-40) - abs(diff_b - alg_b), "alg identity B")
                if i == 0 and j == 0:
                    require_arb_pos(arb(10) ** (-40) - abs(diff_b), "G_hat(d,d) - G_hat(d,d) == 0")
                else:
                    require_arb_pos(diff_b, "G_hat(d,d) - G_hat(x1,x2) > 0")
                require_arb_pos(arb(4) * pi * m_val - diff_b, "G_hat diff B < 4*pi*M")

    sys.stdout.write(
        "Check 7 PASS: slab Green's function identities and 4*pi*M bounds verified\n"
    )


def main():
    if len(sys.argv) != 1:
        sys.stdout.write("Unexpected command-line arguments\nNOT VERIFIED\n")
        sys.exit(2)

    ctx.dps = 80
    check_1_ball_self_energy()
    check_2_mayer_and_ensemble()
    check_3_periodic_greens_constant()
    check_4_chernoff_and_threshold()
    check_5_casimir_and_semiconvexity()
    check_6_exact_gnz_and_schur()
    check_7_slab_greens_identities()
    sys.stdout.write("VERIFIED\n")


if __name__ == "__main__":
    main()
