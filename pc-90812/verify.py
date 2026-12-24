"""Exact symbolic, rational, combinatorial, and certified ball-arithmetic checks
for PC-90812 (Migdal's theorem for the 3D Holstein model).

Exit codes:
  0: all checks passed (ends with VERIFIED).
  1: a check failed (RuntimeError).
  2: unexpected command-line arguments.
"""

from fractions import Fraction
import itertools
import sys

from flint import acb, arb, ctx
import sympy as sp


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def check_strict_convexity() -> None:
    c1, c2, c3, x = sp.symbols("c1 c2 c3 x", real=True)
    # 1. Minor A = c2(1 - c1^2) + c1(1 - c2^2) = (c1 + c2)(1 - c1*c2)
    A_lhs = c2 * (1 - c1**2) + c1 * (1 - c2**2)
    A_rhs = (c1 + c2) * (1 - c1 * c2)
    require(sp.expand(A_lhs - A_rhs) == 0, "minor A identity")

    # 2. Determinant factor of 2x2 tangent-plane form: A*B - c1^2 s2^2 s3^2 = s1^2 P
    s1sq, s2sq, s3sq = 1 - c1**2, 1 - c2**2, 1 - c3**2
    B = c3 * s1sq + c1 * s3sq
    det2 = sp.expand(A_lhs * B - c1**2 * s2sq * s3sq)
    P_gen = c2 * c3 * s1sq + c1 * c3 * s2sq + c1 * c2 * s3sq
    require(sp.expand(det2 - s1sq * P_gen) == 0, "det2 = s1^2 * P identity")

    # 3. Positivity decomposition for c1 = -x <= 0, S1 = c2 + c3 - x
    P_sub = P_gen.subs({c1: -x}, simultaneous=True)
    S1 = c2 + c3 - x
    P_rhs = (1 - c2) * (1 - c3) * (1 + x * S1) + (S1 - 1) * (1 + x * (S1 - 1) + x**2)
    require(sp.expand(P_sub - P_rhs) == 0, "P positivity identity")

    # 4. Torus-distance bound: delta_0 <= 1/2 implies theta_0 = pi - arccos(-1 + delta_0/2) in (0, pi/2),
    # hence slope = theta_0 / (pi - theta_0) lies in (0, 1).
    pi = arb.pi()
    th_max = pi - (-arb(3) / arb(4)).acos()
    require(bool(th_max > 0) and bool(pi / arb(2) - th_max > 0), "theta_0(delta_0=1/2) in (0, pi/2)")
    for num, den in [(1, 10), (1, 4), (1, 2), (1, 1), (3, 2)]:
        th = arb(num) / arb(den)
        require(bool(th > 0) and bool(pi / arb(2) - th > 0), "theta_0 in (0, pi/2)")
        # On |t| <= pi, slope < 1 gives |t| >= slope * |t|.
        # On pi < t <= 2*pi - 2*th, (2*pi - t)/t is decreasing, minimized at t_end = 2*pi - 2*th.
        slope = th / (pi - th)
        require(bool(slope > 0) and bool(arb(1) - slope > 0), "torus slope in (0, 1)")
        t_end = arb(2) * pi - arb(2) * th
        require(bool(arb(1) / arb(10**40) - abs((arb(2) * pi - t_end) - slope * t_end) > 0), "torus slope endpoint")
    th_s, pi_s = sp.symbols("th_s pi_s", positive=True)
    require(sp.cancel((2 * pi_s - (2 * pi_s - 2 * th_s)) - (th_s / (pi_s - th_s)) * (2 * pi_s - 2 * th_s)) == 0, "torus endpoint exact")
    print("OK 1: strict convexity polynomial identities and torus distance")


def check_phonon_ibp_and_coherent_trace() -> None:
    # Verify exact piecewise-constant identity for M = 1, 2, 3, 4 in pure rational functions
    # of w, d_r = Delta_r, a_r, and e_r = exp(-w * d_r) (so exp(-w * beta) = prod e_r):
    #   (w^2 / 2) int_0^beta int_0^beta D_0(s - s') a(s) a(s') ds ds'
    #   = w sum_r d_r a_r^2 - (1/2) sum_{j,r} delta_j delta_r D_0(|t_r - t_j|).
    w = sp.Symbol("w", positive=True)
    # First verify the 1D elementary integrals used below symbolically:
    u, D_s, L_s, R_s, B_s = sp.symbols("u D_s L_s R_s B_s", positive=True)
    # int_0^D 2*(D - u)*(e^{-wu} + e^{-w(B-u)}) du
    i_diag = sp.integrate(2 * (D_s - u) * (sp.exp(-w * u) + sp.exp(-w * (B_s - u))), (u, 0, D_s))
    i_diag_closed = (2 * w * D_s * (1 - sp.exp(-w * B_s)) - 2 * (1 - sp.exp(-w * D_s)) + 2 * (sp.exp(w * (D_s - B_s)) - sp.exp(-w * B_s))) / w**2
    require(sp.simplify(sp.expand(w**2 * (i_diag - i_diag_closed))) == 0, "diag integral formula")
    # For r > j: int_{t_j}^{t_{j+1}} ds int_{t_r}^{t_{r+1}} ds' e^{-w(s' - s)} = (e^{-wt_r} - e^{-wt_{r+1}})*(e^{wt_{j+1}} - e^{wt_j}) / w^2
    # = e^{-w(t_r - t_{j+1})} * (1 - e_r) * (1 - e_j) / w^2.
    # And int_{t_j}^{t_{j+1}} ds int_{t_r}^{t_{r+1}} ds' e^{-w(B - (s' - s))} = e^{-w(B - t_{r+1} + t_j)} * (1 - e_r) * (1 - e_j) / w^2.
    s1, s2, ej_s, er_s, gap_s = sp.symbols("s1 s2 ej_s er_s gap_s", positive=True)
    t1_s, d1_s, t2_s, d2_s = sp.symbols("t1_s d1_s t2_s d2_s", positive=True)
    i_off = sp.integrate(sp.exp(-w * (s2 - s1)), (s1, t1_s, t1_s + d1_s), (s2, t2_s, t2_s + d2_s))
    i_off_closed = sp.exp(-w * (t2_s - t1_s - d1_s)) * (1 - sp.exp(-w * d1_s)) * (1 - sp.exp(-w * d2_s)) / w**2
    require(sp.simplify(sp.expand(w**2 * (i_off - i_off_closed))) == 0, "off-diag integral formula 1")
    i_off2 = sp.integrate(sp.exp(-w * (B_s - (s2 - s1))), (s1, t1_s, t1_s + d1_s), (s2, t2_s, t2_s + d2_s))
    i_off2_closed = sp.exp(-w * (B_s - t2_s - d2_s + t1_s)) * (1 - sp.exp(-w * d1_s)) * (1 - sp.exp(-w * d2_s)) / w**2
    require(sp.simplify(sp.expand(w**2 * (i_off2 - i_off2_closed))) == 0, "off-diag integral formula 2")

    for M in (1, 2, 3, 4):
        a = sp.symbols(f"a1:{M+1}")
        d = sp.symbols(f"d1:{M+1}")
        e = sp.symbols(f"e1:{M+1}")  # e[r] = exp(-w * d[r])
        q_tot = sp.Integer(1)
        for er in e:
            q_tot *= er
        # E_pref[k] = exp(-w * t_k) for k = 0..M
        E_pref = [sp.Integer(1)]
        for er in e:
            E_pref.append(E_pref[-1] * er)
        # Note denom = 1 - q_tot; work with numerator (multiply both sides by 2 * (1 - q_tot))
        lhs_num = sp.Integer(0)
        for j in range(M):
            for r in range(M):
                if j == r:
                    val = 2 * w * d[j] * (1 - q_tot) - 2 * (1 - e[j]) + 2 * (q_tot / e[j] - q_tot)
                elif r > j:
                    gap_e = E_pref[r] / E_pref[j + 1]
                    comp_e = q_tot * E_pref[j] / E_pref[r + 1]
                    val = (gap_e + comp_e) * (1 - e[j]) * (1 - e[r])
                else:
                    gap_e = E_pref[j] / E_pref[r + 1]
                    comp_e = q_tot * E_pref[r] / E_pref[j + 1]
                    val = (gap_e + comp_e) * (1 - e[j]) * (1 - e[r])
                lhs_num += a[j] * a[r] * val
        delta = [a[r] - a[(r + 1) % M] for r in range(M)]
        rhs_num = 2 * w * (1 - q_tot) * sum(d[r] * a[r] ** 2 for r in range(M))
        for j in range(M):
            for r in range(M):
                if r >= j:
                    ed = E_pref[r + 1] / E_pref[j + 1]
                else:
                    ed = E_pref[j + 1] / E_pref[r + 1]
                rhs_num -= delta[j] * delta[r] * (ed + q_tot / ed)
        require(sp.cancel(lhs_num - rhs_num) == 0, f"phonon IBP identity M={M}")

    # Verify coherent-state symmetrization identity
    q, e_d = sp.symbols("q e_d", positive=True)
    sym_lhs = e_d + (q / e_d + q * e_d) / (1 - q)
    sym_rhs = (e_d + q / e_d) / (1 - q)
    require(sp.cancel(sym_lhs - sym_rhs) == 0, "symmetrization identity")

    # Verify Fourier transform U_hat_1(nu_j) = w^2 / (nu_j^2 + w^2) for general j
    # int_0^beta e^{(i nu - w) s} ds = (e^{-w beta} - 1) / (i nu - w) (since e^{i nu beta} = 1)
    nu_s, eb_s = sp.symbols("nu_s eb_s")
    uhat = sp.Rational(1, 2) * w / (1 - eb_s) * ((eb_s - 1) / (sp.I * nu_s - w) + eb_s * (1 / eb_s - 1) / (sp.I * nu_s + w))
    require(sp.cancel(uhat - w**2 / (nu_s**2 + w**2)) == 0, "Uhat_1 Fourier transform")
    print("OK 2: phonon trace IBP (M=1..4), symmetrization, and Uhat_1")


def check_rumin_and_thmA_algebra() -> None:
    t = sp.Symbol("t", real=True)
    I_rum = sp.integrate(2 * t * (1 - t) ** 2, (t, sp.Rational(1, 2), 1))
    require(I_rum == sp.Rational(5, 96), f"Rumin integral = {I_rum}")
    require(sp.Rational(5, 96) * 16 == sp.Rational(5, 6), "Rumin offset constant 5/6")

    # 4 * (96/5 * Cd) * (5/3 * Cd) = 128 * Cd^2
    require(4 * Fraction(96, 5) * Fraction(5, 3) == 128, "C2 constant 128")

    # Cauchy-Schwarz (a + b + 2c)^2 <= 4(a^2 + b^2 + 2c^2)
    a, b, c = sp.symbols("a b c", real=True)
    quad = sp.expand(4 * (a**2 + b**2 + 2 * c**2) - (a + b + 2 * c) ** 2)
    M_q = sp.Matrix([[3, -1, -2], [-1, 3, -2], [-2, -2, 4]])
    v = sp.Matrix([a, b, c])
    require(sp.expand((v.T * M_q * v)[0] - quad) == 0, "CS quadratic form")
    # Principal minors of M_q: 3 > 0, 8 > 0, 0 >= 0 (PSD; all 2x2 principal minors >= 0)
    require(M_q[0, 0] > 0 and M_q.det() == 0, "CS matrix PSD det")
    for idx in [(0, 1), (0, 2), (1, 2)]:
        sub = M_q.extract(idx, idx)
        require(sub.det() > 0, f"CS 2x2 minor {idx}")

    # Theorem A(b) algebraic identity:
    # p1 - V/2 r1^2 - (p0 - V/2 r0^2) - r0*((u1 - V r1) - (u0 - V r0))
    # = (p1 - r0 u1 - V/2 (r1 - r0)^2) - (p0 - r0 u0)
    p1, p0, r1, r0, u1, u0, V = sp.symbols("p1 p0 r1 r0 u1 u0 V", real=True)
    lhs = p1 - sp.Rational(1, 2) * V * r1**2 - (p0 - sp.Rational(1, 2) * V * r0**2) - r0 * ((u1 - V * r1) - (u0 - V * r0))
    rhs = (p1 - r0 * u1 - sp.Rational(1, 2) * V * (r1 - r0) ** 2) - (p0 - r0 * u0)
    require(sp.expand(lhs - rhs) == 0, "Thm A(b) pressure identity")

    # Theorem A(b) bracket: 3/8 * N_- * (8 * Delta_0 / N_-) = 3 * Delta_0
    require(Fraction(3, 8) * 8 == 3, "Thm A(b) 3 Delta_0")

    # Theorem A(c) sigma polynomial for sigma in (0, 1/4):
    sig = sp.Symbol("sig", positive=True)
    CF, tstar = sp.symbols("CF tstar", positive=True)
    expr = 1 + CF / tstar + (CF + tstar) ** 2 * V / tstar
    expr_sig = expr.subs({tstar: sp.sqrt(CF / V)}, simultaneous=True).subs({CF: sig**2 / V}, simultaneous=True)
    require(sp.simplify(expr_sig - (1 + sig * (2 + 2 * sig + sig**2))) == 0, "Thm A(c) sigma poly")
    val_at_q = 2 + 2 * Fraction(1, 4) + Fraction(1, 16)
    require(val_at_q == Fraction(41, 16) and val_at_q < 3, "41/16 < 3")
    require(Fraction(1, 16) + Fraction(1, 4) == Fraction(5, 16) and Fraction(5, 16) < Fraction(1, 2), "5/16 < 1/2")

    # Proof of -log(1 - u) <= u + u^2 on [0, 1/2]:
    # f(u) = u + u^2 + log(1 - u) has f(0) = 0 and f'(u) = u(1 - 2u)/(1 - u) >= 0 on [0, 1/2],
    # and in particular f(1/2) = 3/4 - log(2) > 0.
    u_s = sp.Symbol("u_s")
    f_expr = u_s + u_s**2 + sp.log(1 - u_s)
    require(f_expr.subs({u_s: 0}, simultaneous=True) == 0, "f(0) = 0")
    require(sp.cancel(sp.diff(f_expr, u_s) - u_s * (1 - 2 * u_s) / (1 - u_s)) == 0, "f'(u) identity")
    require(bool(arb(3) / arb(4) - arb(2).log() > 0), "f(1/2) = 3/4 - log(2) > 0")
    for k in range(1, 51):
        uk = arb(k) / arb(100)
        require(bool(uk + uk**2 + (arb(1) - uk).log() > 0), f"f({k}/100) > 0")

    # Check g_beta(E) = (1/beta) log(1 + exp(-beta*(E - mu))) derivatives
    E_s, mu_s = sp.symbols("E_s mu_s", real=True)
    bet_p = sp.Symbol("bet_p", positive=True)
    f_bet = 1 / (1 + sp.exp(bet_p * (E_s - mu_s)))
    g_bet = sp.log(1 + sp.exp(-bet_p * (E_s - mu_s))) / bet_p
    require(sp.cancel(sp.diff(g_bet, E_s) + f_bet) == 0, "g_beta'(E) = -f_beta(E - mu)")
    require(sp.cancel(sp.diff(g_bet, E_s, 2) - bet_p * f_bet * (1 - f_bet)) == 0, "g_beta''(E) identity")

    # Complex-phase algebraic identity: 1 + y^2 + sqrt(2)*y - (1/sqrt(2))*(1 + y)^2 = (1 - 1/sqrt(2))*(1 + y^2) >= 0
    y_s = sp.Symbol("y_s", real=True)
    s2 = sp.sqrt(2)
    require(sp.simplify((1 + y_s**2 + s2 * y_s) - (1 + y_s) ** 2 / s2 - (1 - 1 / s2) * (1 + y_s**2)) == 0, "phase identity")
    require(bool(arb(1) - arb(1) / arb(2).sqrt() > 0), "1 - 1/sqrt(2) > 0")
    print("OK 3: Rumin integral, g_beta derivatives, and Theorem A algebraic/certified bounds")


def check_one_site_holstein_exact() -> None:
    # Exact 1-site Holstein: K = w b^* b + g n (b + b^*) - mu n, n in {0, 1, 1, 2}, g = sqrt(V*w/2).
    # Lang-Firsov unitary W = exp(-a n (b - b^*)) with a = g/w = sqrt(V/(2*w)) yields:
    #   W K W^* = w b^* b + E_n,  E_n = -mu n - (V/2) n^2,  W X_0 W^* = X_0 - 2 a n.
    # Verify in certified arb/acb arithmetic:
    #   1. Sector-weighted <X_0> = -sqrt(2*V/w) * rho0 and Var(X_0) = coth(1/(2*tau)) + (2*V/w) * Var(n) > coth(1/(2*tau)).
    #   2. Exact Lang-Firsov spectral series (with rigorous remainder enclosures) for
    #      G_CC = <C, R C>_K, G_CJ = <C, R J~>_K, G_JJ = <J~, R J~>_K, and Sigma = i*w_r + mu - 1/G_CC,
    #      checking the Mori-Schur identity (33) and spectral inequality (11) at r = 0, 1.
    #   3. Exact Matsubara phonon sum with explicit integral tail bound.
    old_prec = ctx.prec
    ctx.prec = 320
    try:
        pi = arb.pi()
        tol_eq = arb(1) / arb(10**45)
        tol_rem = arb(1) / arb(10**55)
        J_lf = 60
        for w_f, tau_f, V_f, mu_f in [
            (Fraction(1, 5), Fraction(1, 1), Fraction(1, 10), Fraction(-1, 3)),
            (Fraction(3, 1), Fraction(1, 2), Fraction(1, 2), Fraction(1, 7)),
            (Fraction(7, 10), Fraction(2, 3), Fraction(1, 100), Fraction(0, 1)),
        ]:
            w = arb(w_f.numerator) / arb(w_f.denominator)
            tau = arb(tau_f.numerator) / arb(tau_f.denominator)
            V = arb(V_f.numerator) / arb(V_f.denominator)
            mu = arb(mu_f.numerator) / arb(mu_f.denominator)
            beta = arb(1) / (tau * w)
            g = (V * w / arb(2)).sqrt()
            a_lf = g / w
            q = (-beta * w).exp()
            inv_1mq = arb(1) / (arb(1) - q)
            coth = (arb(1) / (arb(2) * tau)).coth()

            # Sector degeneracies and energies: n = 0 (1), n = 1 (2), n = 2 (1)
            degs = [(0, 1), (1, 2), (2, 1)]
            energies = [-mu * arb(n) - V * arb(n * n) / arb(2) for n, _ in degs]
            wts = [arb(deg) * (-beta * en).exp() for (_, deg), en in zip(degs, energies)]
            Z = sum(wts)
            ps = [wt / Z for wt in wts]
            rho0 = sum(arb(n) * p for (n, _), p in zip(degs, ps))
            var_n = sum((arb(n) - rho0) ** 2 * p for (n, _), p in zip(degs, ps))
            require(bool(var_n > 0), "1-site var_n > 0")

            # 1. Sector-weighted <X_0> and Var(X_0)
            avg_X_sec = sum((-arb(2) * a_lf * arb(n)) * p for (n, _), p in zip(degs, ps))
            avg_X_pred = -(arb(2) * V / w).sqrt() * rho0
            require(bool(tol_eq - abs(avg_X_sec - avg_X_pred) > 0), "1-site <X_0> identity")

            ex2_X_sec = sum((coth + arb(4) * a_lf**2 * arb(n * n)) * p for (n, _), p in zip(degs, ps))
            var_X_sec = ex2_X_sec - avg_X_sec**2
            var_X_pred = coth + (arb(2) * V / w) * var_n
            require(bool(tol_eq - abs(var_X_sec - var_X_pred) > 0), "1-site Var(X_0) identity")
            require(bool(var_X_sec - coth > 0), "1-site Var(X_0) > coth(1/(2*tau))")

            # 2. Certified Lang-Firsov Franck-Condon spectral sums
            # <U_a(s) U_{-a}(0)>_0 = exp(-(a1 + a2)) * exp(a1 * e^{-w*s} + a2 * e^{w*s}),
            # where a1 = a_lf^2 / (1 - q), a2 = a_lf^2 * q / (1 - q) = a1 * q.
            a1 = a_lf**2 * inv_1mq
            a2 = a1 * q
            fc_pref = (-(a1 + a2)).exp()
            t1 = [arb(1)]
            t2 = [arb(1)]
            for j in range(1, J_lf + 1):
                t1.append(t1[-1] * a1 / arb(j))
                t2.append(t2[-1] * a2 / arb(j))
            rem = arb(1) - fc_pref * sum(t1) * sum(t2)
            require(bool(tol_rem - rem > 0), "Lang-Firsov tail remainder < 10^-55")

            # Group t1[j] * t2[k] by d = k - j in [-J_lf, J_lf]; note sum t2[j]*t1[k] = A0[-d].
            A0 = {d: arb(0) for d in range(-J_lf, J_lf + 1)}
            for j in range(J_lf + 1):
                for k in range(J_lf + 1):
                    A0[k - j] += t1[j] * t2[k]

            w_sec = [(-beta * en).exp() / Z for en in energies]
            d_m = inv_1mq
            d_p = q * inv_1mq
            cm = a_lf * inv_1mq
            cp = -a_lf * q * inv_1mq

            for r_idx in (0, 1):
                wn = arb(2 * r_idx + 1) * pi / beta
                G_CC = acb(0)
                G_CJ = acb(0)
                G_JJ = acb(0)
                for m_spin in (0, 1):
                    Delta_m = energies[m_spin] - energies[m_spin + 1]
                    w0_m = w_sec[m_spin]
                    w1_m = w_sec[m_spin + 1]

                    def shifted_sum(s_shift: int) -> acb:
                        q_fac = q ** (-s_shift)
                        total = acb(0)
                        for d in range(-J_lf, J_lf + 1):
                            num = w0_m * A0[d] + w1_m * q_fac * A0[-d]
                            den = acb(Delta_m + arb(d + s_shift) * w, wn)
                            total += acb(num) / den
                        total *= acb(fc_pref)
                        rad = (w0_m + w1_m * q_fac) * tol_rem / wn
                        err = arb(0).union(rad).union(-rad)
                        return total + acb(err, err)

                    I_vals = {sh: shifted_sum(sh) for sh in (-2, -1, 0, 1, 2)}
                    c0 = arb(2) * a_lf * (rho0 - arb(m_spin) - arb(1) / arb(2))
                    # h_m(s) = c0 + cm * e^{-w*s} + cp * e^{w*s}; both G_CJ and G_JC use h_m(s).
                    G_CC += I_vals[0]
                    G_CJ += acb(c0) * I_vals[0] + acb(cm) * I_vals[-1] + acb(cp) * I_vals[1]
                    # G_JJ uses D_0(s) + h_m(s)^2.
                    G_JJ += (
                        acb(cm**2) * I_vals[-2]
                        + acb(arb(2) * c0 * cm + d_m) * I_vals[-1]
                        + acb(c0**2 + arb(2) * cm * cp) * I_vals[0]
                        + acb(arb(2) * c0 * cp + d_p) * I_vals[1]
                        + acb(cp**2) * I_vals[2]
                    )

                Sig = acb(mu, wn) - acb(1) / G_CC
                # Since G_JC = G_CJ and <C, J~>_K = 0, <J~, (i*wn + Q L Q)^{-1} J~>_K = G_JJ - G_CJ^2 / G_CC.
                rhs = acb(-V * rho0) + acb(V * w / arb(2)) * (G_JJ - G_CJ**2 / G_CC)
                require(bool(tol_eq - abs(Sig - rhs) > 0), f"1-site Mori-Schur (33) at n={r_idx}")

                Sig_shift = Sig + acb(V * rho0)
                neg_im = -Sig.imag
                spec_cap = (V * w / (arb(2) * wn)) * var_X_sec
                require(bool(neg_im > 0), f"1-site -Im Sigma > 0 at n={r_idx}")
                require(bool(abs(Sig_shift) - neg_im > 0), f"1-site -Im Sigma < |Sig+V*rho0| at n={r_idx}")
                require(bool(spec_cap - abs(Sig_shift) > 0), f"1-site spectral bound (11) at n={r_idx}")

            # 3. Exact Matsubara sum sum_{j in Z} 1/((2 pi tau j)^2 + 1) = (1/(2 tau)) coth(1/(2 tau))
            # with rigorous integral tail bound 2 * int_J^inf dx / (2 pi tau x)^2 = 1 / (2 pi^2 tau^2 J).
            J_sum = 5000
            a_sum = arb(2) * pi * tau
            psum = arb(1)
            for j in range(1, J_sum + 1):
                psum += arb(2) / ((a_sum * arb(j)) ** 2 + arb(1))
            tail_rad = arb(2) / (a_sum**2 * arb(J_sum))
            exact_sum = coth / (arb(2) * tau)
            diff = exact_sum - psum
            require(bool(diff > 0) and bool(tail_rad - diff > 0), "Matsubara phonon sum identity")
    finally:
        ctx.prec = old_prec
    print("OK 4: exact 1-site Holstein (sector, Lang-Firsov Mori-Schur) and Matsubara phonon sum")


def check_grassmann_and_matsubara_cancellation() -> None:
    # 1. Exact even-sequence cancellation (51)
    for n in range(0, 11):
        J = n + 15
        a = [sp.Symbol(f"a_{k}") for k in range(J + 1)]
        total = sp.Integer(0)
        for j in range(-J, J + 1):
            sgn = 1 if (2 * (n - j) + 1) > 0 else -1
            total += sgn * a[abs(j)]
        target = sum(a[abs(j)] for j in range(-n, n + 1))
        require(sp.expand(total - target) == 0, f"cancellation (51) at n={n}")

    # 2. Exact C(s, E) L^1 and L^2 integrals (symbolic)
    s, bet = sp.symbols("s bet", positive=True)
    E = sp.Symbol("E", real=True, nonzero=True)
    fE = 1 / (1 + sp.exp(bet * E))
    Cpos = -sp.exp(-s * E) * (1 - fE)
    I1 = sp.integrate(-Cpos, (s, 0, bet))
    require(sp.simplify(I1 - sp.tanh(bet * E / 2) / E) == 0, "int |C(s,E)| ds")
    I2 = sp.integrate(Cpos**2, (s, 0, bet))
    require(sp.simplify(I2 - sp.tanh(bet * E / 2) / (2 * E)) == 0, "int |C(s,E)|^2 ds")

    # 3. Exact Grassmann sign check (40) for p = 1..5
    for p in range(1, 6):
        # Moving b_1 x_1 b_2 x_2 ... b_p x_p to b_1...b_p x_1...x_p takes 0+1+...+(p-1) = p(p-1)/2 swaps
        swaps = p * (p - 1) // 2
        sw_sign = p * (p + 1) // 2
        det_sign = p  # from det(-C_L) = (-1)^p det(C_L)
        require((swaps + sw_sign + det_sign) % 2 == 0, f"Grassmann sign p={p}")

    # 4. Exact Grassmann algebra contraction of V_4 on K = 2 distinct time points (a=0, b=1), 1 site, 2 spins.
    # Generators ordered: (b0u, x0u, b0d, x0d, b1u, x1u, b1d, x1d) (8 Grassmann variables -> 2^8 = 256 basis)
    # Use Wick's theorem directly on 4-mode Grassmann algebra to confirm:
    #   < (n0 + n0') (n1 + n1') >_{C_SW} degree-2 external part = 2 C00 (n0_ext + n1_ext) - sum_s (C(0,1) b0s x1s + C(1,0) b1s x0s)
    # where n_a = b_{a,u} x_{a,u} + b_{a,d} x_{a,d}.
    C00, C01, C10 = sp.symbols("C00 C01 C10")
    cov_CL = {}
    for a in (0, 1):
        for b in (0, 1):
            val = C00 if a == b else (C01 if (a == 0 and b == 1) else C10)
            for sig in (0, 1):
                cov_CL[((a, sig), (b, sig))] = val
                cov_CL[((a, sig), (b, 1 - sig))] = sp.Integer(0)

    # Represent a monomial in 16 Grassmann generators (8 ext + 8 int) as (bitmask, coeff)
    # Index 0..7: ext (b0u, x0u, b0d, x0d, b1u, x1u, b1d, x1d)
    # Index 8..15: int (same order)
    def g_mul(poly1, poly2):
        out = {}
        for m1, c1 in poly1.items():
            for m2, c2 in poly2.items():
                if m1 & m2:
                    continue
                # count swaps: bits in m1 above each bit in m2
                sw = 0
                tmp = m2
                while tmp:
                    lsb = tmp & -tmp
                    above = m1 & ~(lsb | (lsb - 1))
                    sw += above.bit_count()
                    tmp ^= lsb
                nm = m1 | m2
                out[nm] = out.get(nm, sp.Integer(0)) + (c1 * c2 if sw % 2 == 0 else -c1 * c2)
        return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}

    def g_add(poly1, poly2):
        out = dict(poly1)
        for k, v in poly2.items():
            out[k] = sp.expand(out.get(k, sp.Integer(0)) + v)
        return {k: v for k, v in out.items() if v != 0}

    def gen(is_int, a, sig, is_x):
        idx = (8 if is_int else 0) + a * 4 + sig * 2 + (1 if is_x else 0)
        return {1 << idx: sp.Integer(1)}

    def idx_to_mode(idx):
        j = idx - 8
        a = j // 4
        sig = (j % 4) // 2
        is_x = j % 2
        return (a, sig, is_x)

    def wick_int(poly):
        # Integrate out int generators (bits 8..15) using (40) via canonical ordering b_1...b_p x_1...x_p
        out = {}
        for mask, coeff in poly.items():
            ext_m = mask & 0xFF
            int_m = mask >> 8
            if int_m == 0:
                out[ext_m] = sp.expand(out.get(ext_m, sp.Integer(0)) + coeff)
                continue
            bits = [8 + i for i in range(8) if (int_m >> i) & 1]
            bs = [i for i in bits if idx_to_mode(i)[2] == 0]
            xs = [i for i in bits if idx_to_mode(i)[2] == 1]
            if len(bs) != len(xs):
                continue
            p = len(bs)
            # Reorder bits (ascending) -> bs (ascending) + xs (ascending)
            target = bs + xs
            # inversion count
            inv = 0
            for i in range(len(target)):
                for j in range(i + 1, len(target)):
                    if target[i] > target[j]:
                        inv += 1
            M = sp.Matrix(p, p, lambda r, c: cov_CL[(idx_to_mode(xs[r])[:2], idx_to_mode(bs[c])[:2])])
            # SW eq (4) with C_SW = -C_L: (-1)^{p(p+1)/2} det(-C_L) = (-1)^{p(p-1)/2} det(C_L)
            sgn = -1 if ((inv + p * (p - 1) // 2) % 2) else 1
            val = sgn * M.det()
            out[ext_m] = sp.expand(out.get(ext_m, sp.Integer(0)) + coeff * val)
        return {k: v for k, v in out.items() if v != 0}

    n_tot = {}
    for a in (0, 1):
        na = {}
        for sig in (0, 1):
            ba = g_add(gen(False, a, sig, False), gen(True, a, sig, False))
            xa = g_add(gen(False, a, sig, True), gen(True, a, sig, True))
            na = g_add(na, g_mul(ba, xa))
        n_tot[a] = na

    V4_shift = g_mul(n_tot[0], n_tot[1])  # equals (1/2) * 2 * n0 * n1 (sum_{a != b} n_a n_b / 2)
    conv = wick_int(V4_shift)
    deg2 = {k: v for k, v in conv.items() if k.bit_count() == 2}

    # Expected: 2*C00 * (n0_ext + n1_ext) - sum_sig (C01 b0s x1s + C10 b1s x0s)
    expected = {}
    for a in (0, 1):
        for sig in (0, 1):
            expected = g_add(expected, {k: 2 * C00 * v for k, v in g_mul(gen(False, a, sig, False), gen(False, a, sig, True)).items()})
    for sig in (0, 1):
        expected = g_add(expected, {k: -C01 * v for k, v in g_mul(gen(False, 0, sig, False), gen(False, 1, sig, True)).items()})
        expected = g_add(expected, {k: -C10 * v for k, v in g_mul(gen(False, 1, sig, False), gen(False, 0, sig, True)).items()})
    require(deg2 == expected, f"Grassmann V4 contraction mismatch: {deg2} vs {expected}")
    # Exact geometric sum C_hat_{L,K} = +Delta / (1 - r^{-1}) where r = e^{(i wn - E) Delta}, r^K = -e^{-beta E}
    r_s, f_s, Del_s = sp.symbols("r_s f_s Del_s")
    # f_s = 1/(1 + e^{beta E}), so (1 - f_s) e^{-beta E} = f_s, hence -r_s^K = e^{-beta E} = f_s / (1 - f_s)
    geom_lhs = Del_s * f_s - Del_s * (1 - f_s) * (r_s + f_s / (1 - f_s)) / (1 - r_s)
    geom_rhs = -Del_s * r_s / (1 - r_s)
    require(sp.cancel(geom_lhs - geom_rhs) == 0, "C_hat_{L,K} geometric sum")
    require(sp.cancel(geom_rhs - Del_s / (1 - 1 / r_s)) == 0, "C_hat_{L,K} rewrite")
    # Note: -r / (1 - r) = +1 / (1 - 1/r), i.e. +Delta / (1 - e^{(E - i wn) Delta}).

    # 5. Exact permutation-determinant Wick expansion at m = 1, 2 for
    #    V_0 = (V/2) sum U(u,v) n(u) n(v) + (-V rho0 + V d1 + V^2 d2) sum n(w),
    #    with C(z, z) = rho0 / 2 and int U(u, v) dv = 1, verifying G = N / Z mod V^3:
    #    all disconnected diagrams and zero-phonon Hartree loops cancel identically, leaving
    #    exact m = 1 Fock (+1) and d1 (-d1), and exact m = 2 1PR, tadpole-bridge (-rho_1),
    #    Fock-d1, d2, RPA (prefactor +1, loop factor (-2)^1 = -2), rainbow (+1), and crossed (+1).
    rho0_s, d1_s, d2_s, vol_s = sp.symbols("rho0_s d1_s d2_s vol_s")

    def canonical_diagram(edges, phonons, ones):
        # edges: list of directed (u, v) where u, v are strings ('X', 'Y') or ints in 1..p.
        # phonons: list of (u, v) pairs; ones: list of single-vertex ints (weight 1 each).
        n_ph = len(phonons)
        n_one = len(ones)
        best = None
        for ph_perm in itertools.permutations(range(n_ph)):
            for flips in itertools.product((0, 1), repeat=n_ph):
                for one_perm in itertools.permutations(range(n_one)):
                    rmap = {"X": "X", "Y": "Y"}
                    for idx, orig in enumerate(ph_perm):
                        u, v = phonons[orig]
                        if flips[idx]:
                            u, v = v, u
                        rmap[u] = f"P{idx}a"
                        rmap[v] = f"P{idx}b"
                    for idx, orig in enumerate(one_perm):
                        rmap[ones[orig]] = f"S{idx}"
                    key = tuple(sorted((rmap[a], rmap[b]) for a, b in edges))
                    if best is None or key < best:
                        best = key
        return best

    def wick_expand(n_ph: int, n_one: int, coeff, has_ext: bool):
        p = 2 * n_ph + n_one
        verts = list(range(0, p + 1)) if has_ext else list(range(1, p + 1))
        out = {}
        for pi_tup in itertools.permutations(verts):
            pi = dict(zip(verts, pi_tup))
            # Count closed cycles not containing 0
            seen = set()
            c_closed = 0
            for v in verts:
                if v in seen:
                    continue
                cur = v
                has0 = False
                while cur not in seen:
                    seen.add(cur)
                    if cur == 0:
                        has0 = True
                    cur = pi[cur]
                if not has0:
                    c_closed += 1
            wt = coeff * ((-1) ** p) * ((-2) ** c_closed)
            # Replace self-loops C(v, v) with rho0 / 2 (recall -2 already absorbed the spin trace and -1 sign)
            self_loops = {v for v in range(1, p + 1) if pi[v] == v}
            wt *= (rho0_s / 2) ** len(self_loops)
            rem_ph = []
            rem_one = []
            for i in range(n_ph):
                u, v = 2 * i + 1, 2 * i + 2
                su, sv = u in self_loops, v in self_loops
                if su and sv:
                    wt *= vol_s
                elif su:
                    rem_one.append(v)
                elif sv:
                    rem_one.append(u)
                else:
                    rem_ph.append((u, v))
            for k in range(n_one):
                w_v = 2 * n_ph + 1 + k
                if w_v in self_loops:
                    wt *= vol_s
                else:
                    rem_one.append(w_v)
            edges = []
            if has_ext:
                edges.append(("X", "Y") if pi[0] == 0 else ("X", pi[0]))
                for v in range(1, p + 1):
                    if pi[v] == 0:
                        edges.append((v, "Y"))
                    elif v not in self_loops:
                        edges.append((v, pi[v]))
            else:
                for v in range(1, p + 1):
                    if v not in self_loops:
                        edges.append((v, pi[v]))
            key = canonical_diagram(edges, rem_ph, rem_one)
            out[key] = sp.expand(out.get(key, sp.Integer(0)) + wt)
        return {k: v for k, v in out.items() if v != 0}

    def diag_add(a_d, b_d, scale=sp.Integer(1)):
        out = dict(a_d)
        for k, v in b_d.items():
            out[k] = sp.expand(out.get(k, sp.Integer(0)) + scale * v)
        return {k: v for k, v in out.items() if v != 0}

    def diag_mul(vac_d, ext_d):
        out = {}
        for kv, cv in vac_d.items():
            for ke, ce in ext_d.items():
                ph_map = {}
                ones = []
                nid = 1
                edges = []
                for tag_i, key in enumerate((kv, ke)):
                    loc = {}
                    for a_n, b_n in key:
                        for node in (a_n, b_n):
                            if node in ("X", "Y") or node in loc:
                                continue
                            loc[node] = nid
                            if node.startswith("P"):
                                ph_key = (tag_i, node[:-1])
                                ph_map.setdefault(ph_key, []).append(nid)
                            else:
                                ones.append(nid)
                            nid += 1
                        edges.append((loc.get(a_n, a_n), loc.get(b_n, b_n)))
                phonons = [tuple(pair) for pair in ph_map.values()]
                ck = canonical_diagram(edges, phonons, ones)
                out[ck] = sp.expand(out.get(ck, sp.Integer(0)) + cv * ce)
        return {k: v for k, v in out.items() if v != 0}

    s1_s = -rho0_s + d1_s
    # Order 0
    G0_d = wick_expand(0, 0, sp.Integer(1), True)
    # Order 1: (1/2) U + s1 * 1
    N1 = diag_add(wick_expand(1, 0, sp.Rational(1, 2), True), wick_expand(0, 1, s1_s, True))
    Z1 = diag_add(wick_expand(1, 0, sp.Rational(1, 2), False), wick_expand(0, 1, s1_s, False))
    G1_d = diag_add(N1, diag_mul(Z1, G0_d), sp.Integer(-1))

    # Expected G1: only Fock (+1) and S0 (-d1); Hartree (-rho0) and disconnected terms vanish.
    k_s1 = canonical_diagram([("X", 1), (1, "Y")], [], [1])
    k_fock = canonical_diagram([("X", 1), (1, 2), (2, "Y")], [(1, 2)], [])
    require(G1_d == {k_s1: -d1_s, k_fock: sp.Integer(1)}, f"Wick G1 mismatch: {G1_d}")

    # Order 2: (1/8) U^2 + (s1/2) U*1 + (s1^2/2) 1^2 + d2 * 1
    N2 = {}
    Z2 = {}
    for n_ph, n_one, cf in [
        (2, 0, sp.Rational(1, 8)),
        (1, 1, s1_s / 2),
        (0, 2, s1_s**2 / 2),
        (0, 1, d2_s),
    ]:
        N2 = diag_add(N2, wick_expand(n_ph, n_one, cf, True))
        Z2 = diag_add(Z2, wick_expand(n_ph, n_one, cf, False))
    G2_d = diag_add(N2, diag_mul(Z1, G1_d), sp.Integer(-1))
    G2_d = diag_add(G2_d, diag_mul(Z2, G0_d), sp.Integer(-1))

    # Expected G2 diagrams:
    k_1pr_ss = canonical_diagram([("X", 1), (1, 2), (2, "Y")], [], [1, 2])
    k_1pr_sf = canonical_diagram([("X", 3), (3, 1), (1, 2), (2, "Y")], [(1, 2)], [3])
    k_1pr_fs = canonical_diagram([("X", 1), (1, 2), (2, 3), (3, "Y")], [(1, 2)], [3])
    k_1pr_ff = canonical_diagram([("X", 1), (1, 2), (2, 3), (3, 4), (4, "Y")], [(1, 2), (3, 4)], [])
    k_tad_fock = canonical_diagram([("X", 1), (1, "Y"), (2, 3), (3, 4), (4, 2)], [(1, 2), (3, 4)], [])
    k_tad_s1 = canonical_diagram([("X", 1), (1, "Y"), (2, 3), (3, 2)], [(1, 2)], [3])
    k_fock_d1 = canonical_diagram([("X", 1), (1, 3), (3, 2), (2, "Y")], [(1, 2)], [3])
    k_rpa = canonical_diagram([("X", 1), (1, 4), (4, "Y"), (2, 3), (3, 2)], [(1, 2), (3, 4)], [])
    k_rain = canonical_diagram([("X", 1), (1, 3), (3, 4), (4, 2), (2, "Y")], [(1, 2), (3, 4)], [])
    k_cross = canonical_diagram([("X", 1), (1, 3), (3, 2), (2, 4), (4, "Y")], [(1, 2), (3, 4)], [])
    exp_G2 = {
        k_s1: -d2_s,
        k_1pr_ss: d1_s**2,
        k_1pr_sf: -d1_s,
        k_1pr_fs: -d1_s,
        k_1pr_ff: sp.Integer(1),
        k_tad_fock: sp.Integer(-2),
        k_tad_s1: 2 * d1_s,
        k_fock_d1: -d1_s,
        k_rpa: sp.Integer(-2),
        k_rain: sp.Integer(1),
        k_cross: sp.Integer(1),
    }
    require(G2_d == exp_G2, f"Wick G2 mismatch: {G2_d} vs {exp_G2}")
    # Verify tadpole-bridge coefficients match -2 * G1_d (i.e. -rho^{(1)}), canceling when rho^{(1)} = 0:
    require(G2_d[k_tad_fock] == -2 * G1_d[k_fock] and G2_d[k_tad_s1] == -2 * G1_d[k_s1], "m=2 tadpole = -rho1")
    print("OK 5: Matsubara cancellation, C(s,E) integrals, C_hat geom sum, Grassmann V4, and m=1,2 Wick")


def check_thmB_constants() -> None:
    theta = Fraction(3, 4)
    # 2^{-1/2} + 3/100 <= 3/4 <=> 1/2 <= (3/4 - 3/100)^2
    rhs_sq = (theta - Fraction(3, 100)) ** 2
    require(rhs_sq == Fraction(324, 625) and rhs_sq > Fraction(1, 2), "h'_j <= 3/4 h_j")
    require(2 * theta**4 == Fraction(81, 128) and 2 * theta**4 < Fraction(2, 3), "2 theta^4 < 2/3")

    # Geometric sum: sum_{l >= j_0} 2^{-2l} = (4/3) 2^{-2 j_0} <= (16/3) w^{-2} < 6 w^{-2}
    require(Fraction(4, 3) * 4 == Fraction(16, 3) and Fraction(16, 3) < 6, "geometric sum 16/3 < 6")
    # Also (1 - 1/8)^{-1} = 8/7 < 2
    require(Fraction(8, 7) < 2, "8/7 < 2")
    # Cauchy step (43): 4 / (3/4) = 16/3 < 6
    require(Fraction(4, 1) / Fraction(3, 4) == Fraction(16, 3) and Fraction(16, 3) < 6, "Cauchy factor 16/3 < 6")
    # Check log(8/7) > 0 and 1/100 <= 1
    require(bool((arb(8) / arb(7)).log() > 0), "log(8/7) > 0")

    # Verify non-circular RG closure across symbolic positive parameter tuples
    for G0, A0, CF, R0 in [(1, 1, 1, 1), (3, 7, 5, 2), (10, 100, 20, 4)]:
        G0, A0, CF, R0 = map(Fraction, (G0, A0, CF, R0))
        alpha = 100 * G0
        Om0 = A0 / (G0**2)
        K2 = CF + 2
        B1 = 2 * alpha**4 + 4 * R0 * alpha**2 + 1
        K4 = 36 * Om0 * B1 * (B1 + alpha**2 * K2)
        A1 = 12 * Om0 * (B1**2) / (alpha**2) + 2 * (theta**4) * K4 / (alpha**2)
        A2 = 12 * Om0 * B1 * K2 + 2 * (theta**4) * K4 / (alpha**2)
        A3 = 4 * Om0 * (alpha**2) * (K2**2)
        c0 = min(
            Fraction(1, 100),
            Fraction(1, 1) / (32 * Om0 * (B1 + alpha**2 * K2)),
            Fraction(1, 1) / (6 * K4),
            Fraction(1, 1) / (A1 + 4 * A2 + 6 * A3),
        )
        require(c0 > 0, "c0 > 0")
        require(6 * K4 * c0 <= 1, "6 K4 c0 <= 1")
        require(4 * Om0 * (B1 + alpha**2 * K2) * c0 <= Fraction(1, 8), "omega_j(rhoA+rhoB) <= 1/8")
        require((A1 + 4 * A2 + 6 * A3) * c0 <= 1, "C_nl c0 <= 1")
        require(1 + CF + 1 <= K2, "K2 closure")
        require(2 * theta**4 * K4 + 12 * Om0 * B1**2 <= K4, "K4 2^j closure")
        require(theta**4 * K4 + 6 * Om0 * B1 * alpha**2 * K2 <= K4, "K4 w*Lambda closure")

        # Verify Rouche inversion inequalities across sample rational (C_rho, N_minus, N_plus)
        for C_rho, N_minus, N_plus in [(1, 1, 1), (5, 1, 4), (10, 2, 7)]:
            C_rho, N_minus, N_plus = map(Fraction, (C_rho, N_minus, N_plus))
            C_R = 2 * C_rho * K2 + N_plus
            C3p = 4 * C_R / N_minus
            c1p = min(c0 / 2, c0 * N_minus / (8 * C_R), c0 / (2 * (C3p + 1)))
            require(c1p > 0, "c1' > 0")
            require(C3p * c1p <= c0 / 2, "R'(V) < R_mu")
            require(Fraction(3, 4) * N_minus * C3p == 3 * C_R and 3 * C_R > C_R, "Rouche strict margin")
            require((C3p + 1) * c1p <= c0 / 2, "delta < (c0'/2) w / Lambda_sl")
            require(N_plus + N_minus / 4 <= 2 * N_plus, "rho' upper <= 2 N_+")

    # Verify -log(1 - u) <= 2*u on [0, 1/8] (for |log Z_j(F)| <= 4 beta L^3 ||F||_{h'})
    u_s = sp.Symbol("u_s")
    g_u = 2 * u_s + sp.log(1 - u_s)
    require(g_u.subs({u_s: 0}, simultaneous=True) == 0, "g(0) = 0")
    require(sp.cancel(sp.diff(g_u, u_s) - (1 - 2 * u_s) / (1 - u_s)) == 0, "g'(u) = (1-2u)/(1-u)")
    require(bool(arb(1) / arb(4) + (arb(7) / arb(8)).log() > 0), "g(1/8) > 0")

    # Verify rho_{L,0}''(z) symbolic derivative and complex-phase bound |1 + e^{x - i*y}|^2 >= (1/sqrt(2))*(1 + e^x)^2
    z_s, E_s = sp.symbols("z_s E_s")
    bet_s = sp.Symbol("bet_s", positive=True)
    x_s, y_s = sp.symbols("x_s y_s", real=True)
    f_term = 1 / (1 + sp.exp(bet_s * (E_s - z_s)))
    w_s = bet_s * (E_s - z_s)
    f_d2_expected = bet_s**2 * sp.exp(w_s) * (sp.exp(w_s) - 1) / (1 + sp.exp(w_s)) ** 3
    require(sp.cancel(sp.diff(f_term, z_s, 2) - f_d2_expected) == 0, "rho_{L,0}'' derivative")
    mod_sq = sp.expand((1 + sp.exp(x_s) * sp.cos(y_s)) ** 2 + (sp.exp(x_s) * sp.sin(y_s)) ** 2)
    mod_sq_rhs = (1 + sp.exp(x_s)) ** 2 - 2 * sp.exp(x_s) * (1 - sp.cos(y_s))
    require(sp.trigsimp(mod_sq - mod_sq_rhs) == 0, "|1 + e^{x-iy}|^2 identity")
    require(bool(arb(2) ** 3 < arb(2) ** 4), "2^{3/4} < 2")

    # Verify strict monotonicity of r_1(w) and r_1(w)/r_0(w) on w > 0
    om = sp.Symbol("om", positive=True)
    L_om = sp.log(2 + 1 / om) / sp.log(2)
    d_ratio = sp.diff(1 / L_om, om)
    d_ratio_exp = sp.log(2) / (om * (2 * om + 1) * sp.log(2 + 1 / om) ** 2)
    require(sp.cancel(d_ratio - d_ratio_exp) == 0, "d/dw (r_1/r_0) > 0")
    d_r1 = sp.diff(om / L_om**2, om)
    d_r1_exp = sp.log(2) ** 2 * ((2 * om + 1) * sp.log(2 + 1 / om) + 2) / ((2 * om + 1) * sp.log(2 + 1 / om) ** 3)
    require(sp.cancel(d_r1 - d_r1_exp) == 0, "d/dw r_1(w) > 0")
    print("OK 6: Theorem B RG constants, rho_{L,0}'', Rouche closure, and r_1 monotonicity")


def check_thmC_skeletons_and_exponents() -> None:
    # 1. Inductive log-power inequalities for p_m = 3 m^2
    m = sp.Symbol("m", integer=True)
    # 3(m-1)^2 + (m-1) = 3m^2 - 5m + 2 <= 3m^2 - 1 <=> 5m >= 3 (m >= 2)
    require(sp.expand(3 * (m - 1) ** 2 + (m - 1) - (3 * m**2 - 5 * m + 2)) == 0, "Fock log poly")
    # 3(m-2)^2 + (m-2) = 3m^2 - 11m + 10 <= 3m^2 - 1 <=> 11m >= 11 (m >= 1)
    require(sp.expand(3 * (m - 2) ** 2 + (m - 2) - (3 * m**2 - 11 * m + 10)) == 0, "skel log poly")
    # 1 + 3((m-1)^2 + 1) = 3m^2 - 6m + 7 <= 3m^2 <=> 6m >= 7 (m >= 2)
    require(sp.expand(1 + 3 * ((m - 1) ** 2 + 1) - (3 * m**2 - 6 * m + 7)) == 0, "dmu log poly")
    # Verify max sum k_i^2 for integer partitions of m with r >= 2 parts is (m-1)^2 + 1 for m = 2..12
    def partitions(n, max_v=None):
        if max_v is None:
            max_v = n
        if n == 0:
            yield ()
            return
        for first in range(min(n, max_v), 0, -1):
            for rest in partitions(n - first, first):
                yield (first,) + rest

    for mv in range(2, 13):
        for part in partitions(mv):
            if len(part) >= 2:
                sq = sum(x * x for x in part)
                require(sq <= (mv - 1) ** 2 + 1, f"partition sq sum at m={mv}: {part}")
                require(1 + 3 * sq <= 3 * mv * mv, f"dmu log at m={mv}: {part}")
        for m0 in range(1, mv + 1):
            Ktot = mv - m0
            if m0 == 1 and mv >= 2:
                require(3 * Ktot * Ktot + Ktot <= 3 * mv * mv - 1, f"Fock log m={mv}")
            elif m0 >= 2:
                require(3 * Ktot * Ktot + mv - 2 <= 3 * mv * mv - 1, f"skel log m={mv}, m0={m0}")

    # 2. Scale-tree k_V coefficient: 3(m0 - 2) - (2m0 - 1) - c = (m0 - c - 2) - 3
    m0_s, c_s, s_s, p_s, cint_s = sp.symbols("m0 c s p cint")
    require(sp.expand(3 * (m0_s - 2) - (2 * m0_s - 1) - c_s - ((m0_s - c_s - 2) - 3)) == 0, "k_V coeff")
    require(sp.expand(3 * (s_s - 1) - (2 * s_s - p_s) - cint_s - (s_s + p_s - 3 - cint_s)) == 0, "e(S) Type I")
    require(sp.expand(3 * (s_s - 2) - (2 * s_s - p_s) - cint_s + 3 - (s_s + p_s - 3 - cint_s)) == 0, "e(S) Type II")

    # 3. Exhaustive enumeration of ALL labeled fermion-Wick diagrams on m0 phonon sites for m0 = 1, 2, 3.
    # Sites 0..m0-1; spacetime vertices u_i = 2i + 1, v_i = 2i + 2; external anchor 0.
    # Permutation pi of {0, 1, ..., 2*m0}: cycle containing 0 is open line 0 -> u_in -> ... -> v_out -> 0.
    # Remaining cycles are closed fermion loops.
    rpa_counts = {}
    skel_counts = {}
    non_rpa_counts = {}
    for m0 in (1, 2, 3):
        n_v = 2 * m0
        total_skel = 0
        total_rpa = 0
        total_non_rpa = 0
        for pi in itertools.permutations(range(n_v + 1)):
            # Decompose into cycles
            seen = [False] * (n_v + 1)
            open_line = None
            loops = []
            for start in range(n_v + 1):
                if seen[start]:
                    continue
                cyc = []
                cur = start
                while not seen[cur]:
                    seen[cur] = True
                    cyc.append(cur)
                    cur = pi[cur]
                if 0 in cyc:
                    idx0 = cyc.index(0)
                    open_line = cyc[idx0 + 1 :] + cyc[:idx0]
                else:
                    loops.append(cyc)
            if not open_line:
                continue  # disconnected (0 -> 0)
            u_in, v_out = open_line[0], open_line[-1]
            # Build undirected spacetime adjacency (fermion edges + phonon edges (2i+1, 2i+2))
            def site(u):
                return (u - 1) // 2

            # Component map of spacetime vertices -> 0 (open) or 1..c (loops)
            comp = {}
            for u in open_line:
                comp[u] = 0
            for li, cyc in enumerate(loops):
                for u in cyc:
                    comp[u] = li + 1
            c_loops = len(loops)
            # Check H_comp connectivity & bridge-freeness
            h_edges = [(comp[2 * i + 1], comp[2 * i + 2]) for i in range(m0)]

            def is_connected_h(edges_subset):
                adj = {k: [] for k in range(c_loops + 1)}
                for a, b in edges_subset:
                    adj[a].append(b)
                    adj[b].append(a)
                vis = {0}
                stk = [0]
                while stk:
                    cur = stk.pop()
                    for nb in adj[cur]:
                        if nb not in vis:
                            vis.add(nb)
                            stk.append(nb)
                return len(vis) == c_loops + 1

            if not is_connected_h(h_edges):
                continue
            has_bridge = any(not is_connected_h(h_edges[:i] + h_edges[i + 1 :]) for i in range(m0))
            if has_bridge:
                continue

            # Check fermion-1PI: no single internal fermion edge on open_line disconnects u_in from v_out
            # (equivalently on site multigraph G_F with external sites i_in, i_out, no cut of size 1 separating i_in and i_out,
            # AND since no phonon connects two distinct sites, fermion-1PI on spacetime graph <=> every S subset V with
            # i_in in S, i_out not in S has delta(S) >= 2).
            i_in, i_out = site(u_in), site(v_out)
            f_edges = []
            for a, b in zip(open_line[:-1], open_line[1:]):
                f_edges.append((site(a), site(b)))
            for cyc in loops:
                for k in range(len(cyc)):
                    f_edges.append((site(cyc[k]), site(cyc[(k + 1) % len(cyc)])))

            def cut_size(S):
                cnt = 0
                for a, b in f_edges:
                    if (a in S) != (b in S):
                        cnt += 1
                return cnt

            if m0 == 1:
                require(u_in != v_out, "m0=1 u_in != v_out")
                total_skel += 1
                total_rpa += 1
                continue

            is_1pi = True
            has_adm = False
            for mask in range(1, (1 << m0) - 1):
                S = {i for i in range(m0) if (mask >> i) & 1}
                in_s = i_in in S
                out_s = i_out in S
                cs = cut_size(S)
                if in_s != out_s and cs == 1:
                    is_1pi = False
                    break
                if (not in_s) and (not out_s) and cs == 2:
                    has_adm = True
                    break
                if in_s and out_s and cs == 2:
                    has_adm = True
                    break
            if (not is_1pi) or has_adm:
                continue

            total_skel += 1
            # Verify Lemma 6.1(b)-(c) and Lemma 6.3
            require(i_in != i_out, f"m0={m0}: i_in != i_out failed")
            require(all(a != b for a, b in f_edges), f"m0={m0}: self-loop found")
            require(len(f_edges) == 2 * m0 - 1, f"m0={m0}: |E_F| != 2m0-1")
            require(c_loops <= m0 - 1, f"m0={m0}: c > m0-1")
            for mask in range(1, (1 << m0) - 1):
                S = {i for i in range(m0) if (mask >> i) & 1}
                a_S = int(i_in in S) + int(i_out in S)
                cs = cut_size(S)
                if a_S in (0, 2):
                    require(cs >= 4 and cs % 2 == 0, "delta(S) >= 4 even")
                else:
                    require(cs >= 3 and cs % 2 == 1, "delta(S) >= 3 odd")
                p_S = (cs + a_S) // 2
                c_int = sum(1 for cyc in loops if all(site(u) in S for u in cyc))
                require(c_int <= len(S) - 1, "C_int(S) <= |S| - 1")
                e_S = len(S) + p_S - 3 - c_int
                if a_S in (0, 1):
                    require(e_S >= 0, f"e(S) < 0: {e_S}")
                else:
                    require(e_S >= 1, f"e(S) < 1 for a_S=2: {e_S}")

            if c_loops == m0 - 1:
                # Must be RPA chain: open_line length 2, every loop length 2
                require(len(open_line) == 2, "RPA open_line length != 2")
                require(all(len(cyc) == 2 for cyc in loops), "RPA loop length != 2")
                total_rpa += 1
            else:
                total_non_rpa += 1

        # Exact RPA labeled count = m0! * 2^{m0}
        expected_rpa = int(sp.factorial(m0)) * (2**m0)
        require(total_rpa == expected_rpa, f"m0={m0}: RPA count {total_rpa} != {expected_rpa}")
        skel_counts[m0] = total_skel
        rpa_counts[m0] = total_rpa
        non_rpa_counts[m0] = total_non_rpa

    # At m0 = 2, the only non-RPA skeleton is the crossed diagram (count 2! * 2^2 = 8)
    require(non_rpa_counts[2] == 8, f"m0=2 crossed count {non_rpa_counts[2]} != 8")
    print(f"OK 7: Theorem C exponents and exhaustive skeletons m0=1..3 (skel={skel_counts}, rpa={rpa_counts}, non_rpa={non_rpa_counts})")


def check_corollaryD_and_telescoping() -> None:
    # Verify M = ceil(2/eps) + 2 satisfies eps*(M - 1) >= 2 + eps for sample rational eps > 0
    for eps in [Fraction(1, 100), Fraction(1, 5), Fraction(1, 2), Fraction(1, 1), Fraction(7, 3), Fraction(10, 1)]:
        q = Fraction(2, 1) / eps
        ceil_q = -(-q.numerator // q.denominator)
        M = ceil_q + 2
        require(M >= 3 and eps * (M - 1) >= 2 + eps, f"Cor D M at eps={eps}")

    # Verify scale-tree telescoping identity (1) on all small non-trivial rooted trees (m0 = 3, 4)
    # Tree represented as dict node_tuple -> list of child tuples (leaves are singletons)
    trees = [
        # m0 = 3: V = (1,2,3), children (1,2), (3,)
        {(1, 2, 3): [(1, 2), (3,)], (1, 2): [(1,), (2,)]},
        # m0 = 3: V = (1,2,3), children (1,3), (2,)
        {(1, 2, 3): [(1, 3), (2,)], (1, 3): [(1,), (3,)]},
        # m0 = 4: V = (1,2,3,4), children (1,2,3), (4,); (1,2,3) -> (1,2), (3,)
        {(1, 2, 3, 4): [(1, 2, 3), (4,)], (1, 2, 3): [(1, 2), (3,)], (1, 2): [(1,), (2,)]},
        # m0 = 4: V = (1,2,3,4), children (1,3), (2,4)
        {(1, 2, 3, 4): [(1, 3), (2, 4)], (1, 3): [(1,), (3,)], (2, 4): [(2,), (4,)]},
    ]
    for ti, T in enumerate(trees):
        root = max(T.keys(), key=len)
        m0 = len(root)
        k_sym = {S: sp.Symbol(f"k_{ti}_{''.join(map(str, S))}") for S in T}
        parent = {}
        for S, ch in T.items():
            for c in ch:
                if len(c) >= 2:
                    parent[c] = S
        S_star = min((S for S in T if 1 in S and 2 in S), key=len)
        lhs = 3 * sum((len(T[S]) - 1) * k_sym[S] for S in T) - 3 * k_sym[S_star]
        rhs = 3 * (m0 - 2) * k_sym[root] - sum(
            3 * (len(S) - 1 - (1 if (1 in S and 2 in S) else 0)) * (k_sym[parent[S]] - k_sym[S])
            for S in T
            if S != root
        )
        require(sp.expand(lhs - rhs) == 0, f"telescoping tree {ti}")
    print("OK 8: Corollary D exponent check and scale-tree telescoping identities")


def main() -> int:
    if len(sys.argv) != 1:
        sys.stderr.write("usage: verify.py\n")
        return 2
    ctx.prec = 160
    check_strict_convexity()
    check_phonon_ibp_and_coherent_trace()
    check_rumin_and_thmA_algebra()
    check_one_site_holstein_exact()
    check_grassmann_and_matsubara_cancellation()
    check_thmB_constants()
    check_thmC_skeletons_and_exponents()
    check_corollaryD_and_telescoping()
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
