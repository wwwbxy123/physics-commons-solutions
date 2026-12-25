"""Certified verification program for PC-90833.

Reproduces every symbolic identity, finite-Fock-space operator identity,
operator-inequality certificate, and certified interval-arithmetic constant
used in PROOF.md. Uses exact rational/SymPy arithmetic and python-flint
arb/acb ball arithmetic with zero floating-point literals.
"""

import argparse
from functools import cmp_to_key
import sys

import sympy as sp
from flint import acb, acb_mat, arb, ctx


def fail(msg):
    sys.stderr.write(f"FAIL: {msg}\n")
    sys.exit(1)


def check_true(cond, msg, counter):
    if not cond:
        fail(msg)
    counter[0] += 1


def arb_frac(p, q=1):
    return arb(p) / arb(q)


def acb_frac(p, q=1):
    return acb(arb(p) / arb(q))


def acb_mat_zero(nr, nc):
    return acb_mat(nr, nc)


def acb_mat_eye(n):
    M = acb_mat(n, n)
    for i in range(n):
        M[i, i] = acb(1)
    return M


def acb_mat_dag(M):
    return M.transpose().conjugate()


def acb_mat_contains_zero(M):
    return M.contains(acb_mat_zero(M.nrows(), M.ncols()))


def certify_hermitian_pd(H, msg, counter):
    """Certify Hermitian positive definiteness via interval Cholesky (Sylvester's criterion)."""
    n = H.nrows()
    check_true(n == H.ncols(), f"{msg}: square", counter)
    check_true(acb_mat_contains_zero(H - acb_mat_dag(H)), f"{msg}: Hermitian", counter)
    L = acb_mat_zero(n, n)
    for j in range(n):
        acc = H[j, j].real
        for k in range(j):
            v = L[j, k]
            acc -= v.real * v.real + v.imag * v.imag
        check_true(acc > arb(0), f"{msg}: Cholesky pivot {j} > 0", counter)
        diag = acc.sqrt()
        L[j, j] = acb(diag)
        inv_diag = acb(1 / diag)
        for i in range(j + 1, n):
            s = H[i, j]
            for k in range(j):
                s -= L[i, k] * L[j, k].conjugate()
            L[i, j] = s * inv_diag
    check_true(acb_mat_contains_zero(L * acb_mat_dag(L) - H), f"{msg}: L L* = H", counter)


def acb_mat_frobenius_upper(M):
    s = arb(0)
    for i in range(M.nrows()):
        for j in range(M.ncols()):
            u = abs(M[i, j]).upper()
            s += u * u
    return s.sqrt().upper()


def verify_symbolic_and_calculus(counter):
    """Part 1: Exact symbolic verification of dispersion, inequalities, and integrals."""
    x, y, t, m, A, B, cK, a3, D = sp.symbols(
        "x y t m A B cK a3 D", real=True, positive=True
    )
    s_sym = sp.Symbol("s", real=True)
    v = sp.Symbol("v", positive=True)
    u = sp.Symbol("u", positive=True)
    h_sym = sp.Symbol("h", positive=True)
    T1 = sp.Symbol("T1", positive=True)
    tau = sp.Symbol("tau", positive=True)

    # 1a. Square-root split identity: 1/(x*(2-x)) = (1/2)*(1/x + 1/(2-x))
    lhs_sq = sp.Rational(1, 1) / (x * (2 - x))
    rhs_sq = sp.Rational(1, 2) * (sp.Rational(1, 1) / x + sp.Rational(1, 1) / (2 - x))
    check_true(sp.simplify(lhs_sq - rhs_sq) == 0, "1/(x(2-x)) identity", counter)

    # 1b. Band range and derivative bounds on [-pi, pi]^2 for s in [-1, 1]
    min_neg = -4 + sp.Rational(1, 2) * (-s_sym) ** 2 + s_sym * (-s_sym)
    check_true(sp.simplify(min_neg - (-4 - s_sym ** 2 / 2)) == 0, "min_neg formula", counter)
    bw_neg = (2 + 2 * s_sym) - min_neg
    check_true(sp.simplify(bw_neg - (6 + s_sym * (4 + s_sym) / 2)) == 0, "bw_neg formula", counter)
    check_true(sp.simplify(sp.diff(y ** 2 / 2 + s_sym * y, y) - (y + s_sym)) == 0, "dg_s/dy", counter)

    # 1c. Exact Beta integral in Lemma 1: 4 * int_0^1 (t^{-2}-1)^{1/4} dt = Gamma(1/4)^2 / sqrt(pi)
    int_v = sp.integrate(2 * v ** (-sp.Rational(3, 4)) * (1 - v) ** sp.Rational(1, 4), (v, 0, 1))
    gamma_val = sp.gamma(sp.Rational(1, 4)) ** 2 / sp.sqrt(sp.pi)
    check_true(
        sp.simplify(
            sp.gammasimp(sp.gamma(sp.Rational(1, 4)) * sp.gamma(sp.Rational(3, 4))) - sp.pi * sp.sqrt(2)
        )
        == 0,
        "Euler reflection at 1/4",
        counter,
    )
    check_true(
        sp.simplify(
            sp.gammasimp(int_v * sp.gamma(sp.Rational(3, 4)))
            - sp.sqrt(2 * sp.pi) * sp.gamma(sp.Rational(1, 4))
        )
        == 0,
        "Beta integral exact evaluation",
        counter,
    )
    check_true(
        sp.simplify(
            sp.gammasimp(gamma_val * sp.gamma(sp.Rational(3, 4)))
            - sp.sqrt(2 * sp.pi) * sp.gamma(sp.Rational(1, 4))
        )
        == 0,
        "Gamma(1/4)^2 / sqrt(pi) match",
        counter,
    )

    # 1d. Kinetic convexity integral: int_0^{m/2} (2t)^{4/3} dt = (3/14) * m^{7/3}
    conv_int = sp.integrate((2 * t) ** sp.Rational(4, 3), (t, 0, m / 2))
    check_true(
        sp.simplify(conv_int - sp.Rational(3, 14) * m ** sp.Rational(7, 3)) == 0,
        "Convexity integral",
        counter,
    )

    # 1e. Exponential peak identities used in Lemmas 1b, 5, 6
    f1 = u ** sp.Rational(3, 4) * sp.exp(-u)
    check_true(sp.simplify(sp.diff(f1, u).subs(u, sp.Rational(3, 4))) == 0, "Peak u^{3/4} e^{-u}", counter)
    check_true(sp.simplify(sp.diff(f1, u, 2).subs(u, sp.Rational(3, 4))) < 0, "Max u^{3/4} e^{-u}", counter)
    f2 = sp.sqrt(u) * sp.exp(-u / 2)
    check_true(sp.simplify(sp.diff(f2, u).subs(u, 1)) == 0, "Peak sqrt(u) e^{-u/2}", counter)
    check_true(sp.simplify(f2.subs(u, 1) - sp.exp(-sp.Rational(1, 2))) == 0, "Peak val f2", counter)
    f3 = u * sp.exp(-u / 2)
    check_true(sp.simplify(sp.diff(f3, u).subs(u, 2)) == 0, "Peak u e^{-u/2}", counter)
    check_true(sp.simplify(f3.subs(u, 2) - 2 * sp.exp(-1)) == 0, "Peak val f3", counter)

    # 1f. Weighted tau-integrals in Lemma 7b (K_+ bound): both equal 9 * T1
    int_kp1 = T1 + sp.integrate((tau / T1) ** (-sp.Rational(9, 8)), (tau, T1, sp.oo))
    int_kp2 = T1 + sp.integrate(
        (T1 ** sp.Rational(9, 4) * tau ** (-sp.Rational(9, 4))) / ((tau / T1) ** (-sp.Rational(9, 8))),
        (tau, T1, sp.oo),
    )
    check_true(sp.simplify(int_kp1 - 9 * T1) == 0, "K_+ weight integral 1 = 9*T1", counter)
    check_true(sp.simplify(int_kp2 - 9 * T1) == 0, "K_+ weight integral 2 = 9*T1", counter)

    # 1g. Young / Legendre optimization identities in Theorems A and C
    for p_val in (1, 2):
        expr = A * x ** p_val - B * x ** sp.Rational(7, 3)
        x_opt = (sp.Rational(3 * p_val, 7) * A / B) ** sp.Rational(3, 7 - 3 * p_val)
        check_true(sp.simplify(sp.diff(expr, x).subs(x, x_opt)) == 0, f"Young peak p={p_val}", counter)
        val_opt = sp.simplify(expr.subs(x, x_opt))
        expected = sp.Rational(7 - 3 * p_val, 7) * A * x_opt ** p_val
        check_true(sp.simplify(val_opt - expected) == 0, f"Young value p={p_val}", counter)

    K3 = sp.Rational(4, 7) * (sp.Rational(3, 7) / (a3 * cK)) ** sp.Rational(3, 4)
    h_opt = sp.Rational(7, 3) * a3 * cK * (D / (a3 * cK)) ** sp.Rational(4, 7)
    obj = K3 * h_sym ** sp.Rational(3, 4) + D / h_sym
    check_true(sp.simplify(sp.diff(obj, h_sym).subs(h_sym, h_opt)) == 0, "Optimal h derivative", counter)
    val_h = sp.simplify(obj.subs(h_sym, h_opt))
    check_true(
        sp.simplify(val_h - (D / (a3 * cK)) ** sp.Rational(3, 7)) == 0,
        "Optimal h exact value",
        counter,
    )

    # 1h. Exact 4+3+2+1 contraction polynomial identity for [a_4 a_3 a_2 a_1, a*_1' a*_2' a*_3' a*_4']
    d1, d2, d3, d4, y1, y2, y3, y4 = sp.symbols("d1 d2 d3 d4 y1 y2 y3 y4")
    comm_poly = (d1 - y1) * (d2 - y2) * (d3 - y3) * (d4 - y4) - y1 * y2 * y3 * y4
    p4 = d1 * d2 * d3 * d4
    p3 = -(d2 * d3 * d4 * y1 + d1 * d3 * d4 * y2 + d1 * d2 * d4 * y3 + d1 * d2 * d3 * y4)
    p2 = (
        d1 * d2 * y3 * y4
        + d3 * d4 * y1 * y2
        + d1 * d3 * y2 * y4
        + d2 * d4 * y1 * y3
        + d1 * d4 * y2 * y3
        + d2 * d3 * y1 * y4
    )
    p1 = -(d1 * y2 * y3 * y4 + d2 * y1 * y3 * y4 + d3 * y1 * y2 * y4 + d4 * y1 * y2 * y3)
    check_true(sp.expand(comm_poly - (p4 + p3 + p2 + p1)) == 0, "4+3+2+1 polynomial identity", counter)

    # 1i. Operator budget sum in Proof of Theorem B: 1/8 + 1/16 + 1/8 + 1/16 + 1/8 + 1/16 + 3/8 + 1/16 = 1
    budget = (
        sp.Rational(1, 8)
        + sp.Rational(1, 16)
        + sp.Rational(1, 8)
        + sp.Rational(1, 16)
        + sp.Rational(1, 8)
        + sp.Rational(1, 16)
        + sp.Rational(3, 8)
        + sp.Rational(1, 16)
    )
    check_true(budget == 1, "Theorem B operator budget sums to 1", counter)


def verify_fock_identities_certified(counter):
    """Part 2: Certified acb_mat verification of exact Fock-space operator identities and bounds."""
    old_dps = ctx.dps
    ctx.dps = 35
    try:
        Lx, Ly = 2, 2
        N = Lx * Ly
        n_modes = 2 * N
        dim_full = 1 << n_modes

        def apply_c(j, state):
            bit = 1 << j
            if not (state & bit):
                return None
            sign = -1 if (bin(state & (bit - 1)).count("1") % 2) else 1
            return (state ^ bit, sign)

        def apply_cdag(j, state):
            bit = 1 << j
            if state & bit:
                return None
            sign = -1 if (bin(state & (bit - 1)).count("1") % 2) else 1
            return (state ^ bit, sign)

        pi = arb.pi()
        ks = [(2 * pi * ix / Lx, 2 * pi * iy / Ly) for ix in range(Lx) for iy in range(Ly)]
        rs = [(rx, ry) for rx in range(Lx) for ry in range(Ly)]
        s_val = arb_frac(13, 100)
        U_val = arb_frac(37, 100)
        eps = [
            -2 * (1 - kx.cos()) + arb_frac(1, 2) * ((1 - ky.cos()) ** 2) + s_val * (1 - ky.cos())
            for kx, ky in ks
        ]
        order = [2, 3, 0, 1]
        for idx in range(3):
            check_true(eps[order[idx]] < eps[order[idx + 1]], "2x2 energy ordering", counter)

        def k_sub(i, j):
            return ((i // Ly - j // Ly) % Lx) * Ly + ((i % Ly - j % Ly) % Ly)

        def k_add(i, j):
            return ((i // Ly + j // Ly) % Lx) * Ly + ((i % Ly + j % Ly) % Ly)

        def build_c_block(mode_idx, basis_out, basis_in, dag=False):
            out_map = {st: idx for idx, st in enumerate(basis_out)}
            M = acb_mat_zero(len(basis_out), len(basis_in))
            fn = apply_cdag if dag else apply_c
            for col, st in enumerate(basis_in):
                res = fn(mode_idx, st)
                if res is not None:
                    nst, sgn = res
                    row = out_map.get(nst)
                    if row is not None:
                        M[row, col] = acb(sgn)
            return M

        def sector_states(nu, nd):
            mask_u = (1 << N) - 1
            return [
                st
                for st in range(dim_full)
                if bin(st & mask_u).count("1") == nu and bin(st >> N).count("1") == nd
            ]

        def bil_on_sec(mode_offset, p, q, target_sec):
            d_t = len(target_sec)
            idx_map = {st: idx for idx, st in enumerate(target_sec)}
            M = acb_mat_zero(d_t, d_t)
            for col, st in enumerate(target_sec):
                r1 = apply_c(mode_offset + q, st)
                if r1 is None:
                    continue
                r2 = apply_cdag(mode_offset + p, r1[0])
                if r2 is None:
                    continue
                row = idx_map.get(r2[0])
                if row is not None:
                    M[row, col] = acb(r1[1] * r2[1])
            return M

        for N_up_val, N_dn_val in ((2, 1), (2, 2)):
            sec = sector_states(N_up_val, N_dn_val)
            d_sec = len(sec)
            I_sec = acb_mat_eye(d_sec)
            rho_up = arb_frac(N_up_val, N)
            rho_dn = arb_frac(N_dn_val, N)

            F_up = set(order[:N_up_val])
            F_dn = set(order[:N_dn_val])
            mu_up = arb_frac(1, 2) * (eps[order[N_up_val - 1]] + eps[order[N_up_val]])
            mu_dn = arb_frac(1, 2) * (eps[order[N_dn_val - 1]] + eps[order[N_dn_val]])
            e_up = [abs(eps[i] - mu_up) for i in range(N)]
            e_dn = [abs(eps[i] - mu_dn) for i in range(N)]

            sec_um = sector_states(N_up_val - 1, N_dn_val)
            sec_up = sector_states(N_up_val + 1, N_dn_val)
            sec_dm = sector_states(N_up_val, N_dn_val - 1)
            sec_dp = sector_states(N_up_val, N_dn_val + 1)

            c_up_down = [build_c_block(k, sec_um, sec, dag=False) for k in range(N)]
            cd_up_up = [build_c_block(k, sec_up, sec, dag=True) for k in range(N)]
            c_dn_down = [build_c_block(N + k, sec_dm, sec, dag=False) for k in range(N)]
            cd_dn_up = [build_c_block(N + k, sec_dp, sec, dag=True) for k in range(N)]

            def bil_up(p, q):
                return acb_mat_dag(c_up_down[p]) * c_up_down[q]

            def bil_dn(p, q):
                return acb_mat_dag(c_dn_down[p]) * c_dn_down[q]

            invN = acb_frac(1, N)
            n_r_up = []
            n_r_dn = []
            for r in rs:
                mu = acb_mat_zero(d_sec, d_sec)
                md = acb_mat_zero(d_sec, d_sec)
                for p in range(N):
                    for q in range(N):
                        ang = (ks[q][0] - ks[p][0]) * r[0] + (ks[q][1] - ks[p][1]) * r[1]
                        ph = acb(ang.cos(), ang.sin()) * invN
                        mu += ph * bil_up(p, q)
                        md += ph * bil_dn(p, q)
                n_r_up.append(mu)
                n_r_dn.append(md)

            def make_ph_bilinears(F_set, bil_fn, e_arr, tau_val=arb(0)):
                n_p_list, n_m_list, b_list = [], [], []
                for r in rs:
                    np_op = acb_mat_zero(d_sec, d_sec)
                    nm_op = acb_mat_zero(d_sec, d_sec)
                    b_op = acb_mat_zero(d_sec, d_sec)
                    for p in range(N):
                        for q in range(N):
                            w = (-(tau_val) * (e_arr[p] + e_arr[q])).exp()
                            if (p not in F_set) and (q not in F_set):
                                ang = (ks[q][0] - ks[p][0]) * r[0] + (ks[q][1] - ks[p][1]) * r[1]
                                np_op += acb(ang.cos(), ang.sin()) * acb(w) * invN * bil_fn(p, q)
                            elif (p in F_set) and (q in F_set):
                                ang = (ks[p][0] - ks[q][0]) * r[0] + (ks[p][1] - ks[q][1]) * r[1]
                                ph = acb(ang.cos(), ang.sin()) * acb(w) * invN
                                if p == q:
                                    nm_op += ph * (I_sec - bil_fn(q, p))
                                else:
                                    nm_op += (-ph) * bil_fn(q, p)
                            elif (p in F_set) and (q not in F_set):
                                ang = (ks[q][0] - ks[p][0]) * r[0] + (ks[q][1] - ks[p][1]) * r[1]
                                b_op += acb(ang.cos(), ang.sin()) * acb(w) * invN * bil_fn(p, q)
                    n_p_list.append(np_op)
                    n_m_list.append(nm_op)
                    b_list.append(b_op)
                return n_p_list, n_m_list, b_list

            up_np, up_nm, up_b = make_ph_bilinears(F_up, bil_up, e_up)
            dn_np, dn_nm, dn_b = make_ph_bilinears(F_dn, bil_dn, e_dn)

            # Identity 1: n_{r,sigma} - rho_sigma = d_{r,sigma} + b* + b and b* b = n_+ n_-
            for r_idx in range(N):
                du = up_np[r_idx] - up_nm[r_idx]
                diff_u = (n_r_up[r_idx] - acb(rho_up) * I_sec) - (du + acb_mat_dag(up_b[r_idx]) + up_b[r_idx])
                check_true(acb_mat_contains_zero(diff_u), f"n_r_up split r={r_idx}", counter)
                diff_bb = acb_mat_dag(up_b[r_idx]) * up_b[r_idx] - up_np[r_idx] * up_nm[r_idx]
                check_true(acb_mat_contains_zero(diff_bb), f"b*b = n_+ n_- up r={r_idx}", counter)

                dd = dn_np[r_idx] - dn_nm[r_idx]
                diff_d = (n_r_dn[r_idx] - acb(rho_dn) * I_sec) - (dd + acb_mat_dag(dn_b[r_idx]) + dn_b[r_idx])
                check_true(acb_mat_contains_zero(diff_d), f"n_r_dn split r={r_idx}", counter)
                diff_bbd = acb_mat_dag(dn_b[r_idx]) * dn_b[r_idx] - dn_np[r_idx] * dn_nm[r_idx]
                check_true(acb_mat_contains_zero(diff_bbd), f"b*b = n_+ n_- dn r={r_idx}", counter)

            # Identity 2: H_can = E0_free + (U/N) N_up N_dn + T + V_even + V_cross + V_pair
            H0 = acb_mat_zero(d_sec, d_sec)
            for k in range(N):
                H0 += acb(eps[k]) * (bil_up(k, k) + bil_dn(k, k))
            V_op = acb_mat_zero(d_sec, d_sec)
            for r_idx in range(N):
                V_op += acb(U_val) * (n_r_up[r_idx] * n_r_dn[r_idx])
            H_can = H0 + V_op

            E0_free = sum((eps[k] for k in F_up), arb(0)) + sum((eps[k] for k in F_dn), arb(0))
            T_op = acb_mat_zero(d_sec, d_sec)
            for k in range(N):
                n_u_k = (I_sec - bil_up(k, k)) if k in F_up else bil_up(k, k)
                n_d_k = (I_sec - bil_dn(k, k)) if k in F_dn else bil_dn(k, k)
                T_op += acb(e_up[k]) * n_u_k + acb(e_dn[k]) * n_d_k

            V_even = acb_mat_zero(d_sec, d_sec)
            V_cross = acb_mat_zero(d_sec, d_sec)
            V_pair = acb_mat_zero(d_sec, d_sec)
            for r_idx in range(N):
                du = up_np[r_idx] - up_nm[r_idx]
                dd = dn_np[r_idx] - dn_nm[r_idx]
                bu, bus = up_b[r_idx], acb_mat_dag(up_b[r_idx])
                bd, bds = dn_b[r_idx], acb_mat_dag(dn_b[r_idx])
                V_even += acb(U_val) * (du * dd + bus * bd + bu * bds)
                V_cross += acb(U_val) * (du * (bds + bd) + (bus + bu) * dd)
                V_pair += acb(U_val) * (bus * bds + bu * bd)

            H_decomp = (
                acb(E0_free + U_val * N_up_val * N_dn_val / N) * I_sec
                + T_op
                + V_even
                + V_cross
                + V_pair
            )
            check_true(acb_mat_contains_zero(H_can - H_decomp), f"H_can decomp ({N_up_val},{N_dn_val})", counter)

            if (N_up_val, N_dn_val) == (2, 1):
                def make_Vpair_plus(tau_v):
                    _, _, bu_t = make_ph_bilinears(F_up, bil_up, e_up, tau_v)
                    _, _, bd_t = make_ph_bilinears(F_dn, bil_dn, e_dn, tau_v)
                    op = acb_mat_zero(d_sec, d_sec)
                    for r_idx in range(N):
                        op += acb(U_val) * (acb_mat_dag(bu_t[r_idx]) * acb_mat_dag(bd_t[r_idx]))
                    return op

                tau_v = arb_frac(1, 5)
                sig_v = arb_frac(7, 20)
                Vp_tau = make_Vpair_plus(tau_v)
                Vm_tau = acb_mat_dag(Vp_tau)
                Vp_sig = make_Vpair_plus(sig_v)
                comm_exact = Vm_tau * Vp_sig - Vp_sig * Vm_tau

                # Exact 4+3+2+1 contraction decomposition of [V_pair^-(tau), V_pair^+(sig)] (Lemma 7)
                c4 = acb(0)
                c3 = acb_mat_zero(d_sec, d_sec)
                invN2 = acb(U_val ** 2 / (N ** 2))
                for p1 in range(N):
                    if p1 in F_up:
                        continue
                    for h1 in F_up:
                        for p2 in range(N):
                            if p2 in F_dn:
                                continue
                            for h2 in F_dn:
                                if k_sub(p1, h1) == k_sub(h2, p2):
                                    E_I = e_up[p1] + e_up[h1] + e_dn[p2] + e_dn[h2]
                                    w = invN2 * acb((-(tau_v + sig_v) * E_I).exp())
                                    c4 += w
                                    c3 -= w * (
                                        bil_up(p1, p1)
                                        + (I_sec - bil_up(h1, h1))
                                        + bil_dn(p2, p2)
                                        + (I_sec - bil_dn(h2, h2))
                                    )

                sec_um_dm = sector_states(N_up_val - 1, N_dn_val - 1)
                sec_up_dp = sector_states(N_up_val + 1, N_dn_val + 1)
                sec_um_dp = sector_states(N_up_val - 1, N_dn_val + 1)
                sec_up_dm = sector_states(N_up_val + 1, N_dn_val - 1)

                cd_dn_up2 = [build_c_block(N + k, sec_up_dp, sec_up, dag=True) for k in range(N)]
                c_dn_um2 = [build_c_block(N + k, sec_um_dm, sec_um, dag=False) for k in range(N)]
                c_dn_up2 = [build_c_block(N + k, sec_up_dm, sec_up, dag=False) for k in range(N)]
                cd_dn_um2 = [build_c_block(N + k, sec_um_dp, sec_um, dag=True) for k in range(N)]

                c2 = acb_mat_zero(d_sec, d_sec)
                for q in range(N):
                    pi12 = sum(
                        ((-(tau_v + sig_v) * (e_up[p1] + e_up[h1])).exp()
                         for p1 in range(N) if p1 not in F_up for h1 in F_up if k_sub(h1, p1) == q),
                        arb(0),
                    )
                    B_dn_t = acb_mat_zero(d_sec, d_sec)
                    B_dn_s = acb_mat_zero(d_sec, d_sec)
                    for p2 in range(N):
                        if p2 in F_dn:
                            continue
                        for h2 in F_dn:
                            if k_sub(p2, h2) == q:
                                op_a = bil_dn(h2, p2)
                                B_dn_t += acb((-tau_v * (e_dn[p2] + e_dn[h2])).exp()) * op_a
                                B_dn_s += acb((-sig_v * (e_dn[p2] + e_dn[h2])).exp()) * acb_mat_dag(op_a)
                    c2 += invN2 * acb(pi12) * (B_dn_s * B_dn_t)

                    pi34 = sum(
                        ((-(tau_v + sig_v) * (e_dn[p2] + e_dn[h2])).exp()
                         for p2 in range(N) if p2 not in F_dn for h2 in F_dn if k_sub(p2, h2) == q),
                        arb(0),
                    )
                    B_up_t = acb_mat_zero(d_sec, d_sec)
                    B_up_s = acb_mat_zero(d_sec, d_sec)
                    for p1 in range(N):
                        if p1 in F_up:
                            continue
                        for h1 in F_up:
                            if k_sub(h1, p1) == q:
                                op_a = bil_up(h1, p1)
                                B_up_t += acb((-tau_v * (e_up[p1] + e_up[h1])).exp()) * op_a
                                B_up_s += acb((-sig_v * (e_up[p1] + e_up[h1])).exp()) * acb_mat_dag(op_a)
                    c2 += invN2 * acb(pi34) * (B_up_s * B_up_t)

                    pi13 = sum(
                        ((-(tau_v + sig_v) * (e_up[p1] + e_dn[p2])).exp()
                         for p1 in range(N) if p1 not in F_up for p2 in range(N) if p2 not in F_dn and k_add(p1, p2) == q),
                        arb(0),
                    )
                    A_hh_t = acb_mat_zero(len(sec_up_dp), d_sec)
                    A_hh_s = acb_mat_zero(len(sec_up_dp), d_sec)
                    for h1 in F_up:
                        for h2 in F_dn:
                            if k_add(h1, h2) == q:
                                op_a = cd_dn_up2[h2] * cd_up_up[h1]
                                A_hh_t += acb((-tau_v * (e_up[h1] + e_dn[h2])).exp()) * op_a
                                A_hh_s += acb((-sig_v * (e_up[h1] + e_dn[h2])).exp()) * op_a
                    c2 += invN2 * acb(pi13) * (acb_mat_dag(A_hh_s) * A_hh_t)

                    pi24 = sum(
                        ((-(tau_v + sig_v) * (e_up[h1] + e_dn[h2])).exp()
                         for h1 in F_up for h2 in F_dn if k_add(h1, h2) == q),
                        arb(0),
                    )
                    A_pp_t = acb_mat_zero(len(sec_um_dm), d_sec)
                    A_pp_s = acb_mat_zero(len(sec_um_dm), d_sec)
                    for p1 in range(N):
                        if p1 in F_up:
                            continue
                        for p2 in range(N):
                            if p2 in F_dn:
                                continue
                            if k_add(p1, p2) == q:
                                op_a = c_dn_um2[p2] * c_up_down[p1]
                                A_pp_t += acb((-tau_v * (e_up[p1] + e_dn[p2])).exp()) * op_a
                                A_pp_s += acb((-sig_v * (e_up[p1] + e_dn[p2])).exp()) * op_a
                    c2 += invN2 * acb(pi24) * (acb_mat_dag(A_pp_s) * A_pp_t)

                    pi14 = sum(
                        ((-(tau_v + sig_v) * (e_up[p1] + e_dn[h2])).exp()
                         for p1 in range(N) if p1 not in F_up for h2 in F_dn if k_sub(p1, h2) == q),
                        arb(0),
                    )
                    A_hp_t = acb_mat_zero(len(sec_up_dm), d_sec)
                    A_hp_s = acb_mat_zero(len(sec_up_dm), d_sec)
                    for h1 in F_up:
                        for p2 in range(N):
                            if p2 in F_dn:
                                continue
                            if k_sub(h1, p2) == q:
                                op_a = c_dn_up2[p2] * cd_up_up[h1]
                                A_hp_t += acb((-tau_v * (e_up[h1] + e_dn[p2])).exp()) * op_a
                                A_hp_s += acb((-sig_v * (e_up[h1] + e_dn[p2])).exp()) * op_a
                    c2 += invN2 * acb(pi14) * (acb_mat_dag(A_hp_s) * A_hp_t)

                    pi23 = sum(
                        ((-(tau_v + sig_v) * (e_up[h1] + e_dn[p2])).exp()
                         for h1 in F_up for p2 in range(N) if p2 not in F_dn and k_sub(h1, p2) == q),
                        arb(0),
                    )
                    A_ph_t = acb_mat_zero(len(sec_um_dp), d_sec)
                    A_ph_s = acb_mat_zero(len(sec_um_dp), d_sec)
                    for p1 in range(N):
                        if p1 in F_up:
                            continue
                        for h2 in F_dn:
                            if k_sub(p1, h2) == q:
                                op_a = cd_dn_um2[h2] * c_up_down[p1]
                                A_ph_t += acb((-tau_v * (e_up[p1] + e_dn[h2])).exp()) * op_a
                                A_ph_s += acb((-sig_v * (e_up[p1] + e_dn[h2])).exp()) * op_a
                    c2 += invN2 * acb(pi23) * (acb_mat_dag(A_ph_s) * A_ph_t)

                bdn_on_up = {(h2, p2): bil_on_sec(N, h2, p2, sec_up) for h2 in F_dn for p2 in range(N) if p2 not in F_dn}
                bdn_on_um = {(h2, p2): bil_on_sec(N, h2, p2, sec_um) for h2 in F_dn for p2 in range(N) if p2 not in F_dn}
                bup_on_dp = {(h1, p1): bil_on_sec(0, h1, p1, sec_dp) for h1 in F_up for p1 in range(N) if p1 not in F_up}
                bup_on_dm = {(h1, p1): bil_on_sec(0, h1, p1, sec_dm) for h1 in F_up for p1 in range(N) if p1 not in F_up}

                c1 = acb_mat_zero(d_sec, d_sec)
                invN_U = acb(U_val / N)
                for p1 in range(N):
                    if p1 in F_up:
                        continue
                    Rt = acb_mat_zero(len(sec_up), d_sec)
                    Rs = acb_mat_zero(len(sec_up), d_sec)
                    for h1 in F_up:
                        for p2 in range(N):
                            if p2 in F_dn:
                                continue
                            for h2 in F_dn:
                                if k_sub(p1, h1) == k_sub(h2, p2):
                                    op_3 = bdn_on_up[(h2, p2)] * cd_up_up[h1]
                                    E3 = e_up[h1] + e_dn[p2] + e_dn[h2]
                                    Rt += invN_U * acb((-tau_v * E3).exp()) * op_3
                                    Rs += invN_U * acb((-sig_v * E3).exp()) * op_3
                    c1 -= acb((-(tau_v + sig_v) * e_up[p1]).exp()) * (acb_mat_dag(Rs) * Rt)

                for h1 in F_up:
                    Rt = acb_mat_zero(len(sec_um), d_sec)
                    Rs = acb_mat_zero(len(sec_um), d_sec)
                    for p1 in range(N):
                        if p1 in F_up:
                            continue
                        for p2 in range(N):
                            if p2 in F_dn:
                                continue
                            for h2 in F_dn:
                                if k_sub(p1, h1) == k_sub(h2, p2):
                                    op_3 = bdn_on_um[(h2, p2)] * c_up_down[p1]
                                    E3 = e_up[p1] + e_dn[p2] + e_dn[h2]
                                    Rt += invN_U * acb((-tau_v * E3).exp()) * op_3
                                    Rs += invN_U * acb((-sig_v * E3).exp()) * op_3
                    c1 -= acb((-(tau_v + sig_v) * e_up[h1]).exp()) * (acb_mat_dag(Rs) * Rt)

                for p2 in range(N):
                    if p2 in F_dn:
                        continue
                    Rt = acb_mat_zero(len(sec_dp), d_sec)
                    Rs = acb_mat_zero(len(sec_dp), d_sec)
                    for p1 in range(N):
                        if p1 in F_up:
                            continue
                        for h1 in F_up:
                            for h2 in F_dn:
                                if k_sub(p1, h1) == k_sub(h2, p2):
                                    op_3 = bup_on_dp[(h1, p1)] * cd_dn_up[h2]
                                    E3 = e_up[p1] + e_up[h1] + e_dn[h2]
                                    Rt += invN_U * acb((-tau_v * E3).exp()) * op_3
                                    Rs += invN_U * acb((-sig_v * E3).exp()) * op_3
                    c1 -= acb((-(tau_v + sig_v) * e_dn[p2]).exp()) * (acb_mat_dag(Rs) * Rt)

                for h2 in F_dn:
                    Rt = acb_mat_zero(len(sec_dm), d_sec)
                    Rs = acb_mat_zero(len(sec_dm), d_sec)
                    for p1 in range(N):
                        if p1 in F_up:
                            continue
                        for h1 in F_up:
                            for p2 in range(N):
                                if p2 in F_dn:
                                    continue
                                if k_sub(p1, h1) == k_sub(h2, p2):
                                    op_3 = bup_on_dm[(h1, p1)] * c_dn_down[p2]
                                    E3 = e_up[p1] + e_up[h1] + e_dn[p2]
                                    Rt += invN_U * acb((-tau_v * E3).exp()) * op_3
                                    Rs += invN_U * acb((-sig_v * E3).exp()) * op_3
                    c1 -= acb((-(tau_v + sig_v) * e_dn[h2]).exp()) * (acb_mat_dag(Rs) * Rt)

                check_true(
                    acb_mat_contains_zero(comm_exact - (c4 * I_sec + c3 + c2 + c1)),
                    "4+3+2+1 commutator exact acb_mat identity",
                    counter,
                )

                # Certified Duhamel identities for both (T + W_kappa) and V_cross
                kappa_v = arb_frac(1, 2)
                B_star = acb_mat_zero(d_sec, d_sec)
                W_plus = acb_mat_zero(d_sec, d_sec)
                for p1 in range(N):
                    if p1 in F_up:
                        continue
                    for h1 in F_up:
                        for p2 in range(N):
                            if p2 in F_dn:
                                continue
                            for h2 in F_dn:
                                if k_sub(p1, h1) == k_sub(h2, p2):
                                    E_I = e_up[p1] + e_up[h1] + e_dn[p2] + e_dn[h2]
                                    phi = (1 - (-E_I / kappa_v).exp()) / E_I
                                    aI_s = acb_mat_dag(bil_up(h1, p1)) * acb_mat_dag(bil_dn(h2, p2))
                                    B_star += invN_U * acb(phi) * aI_s
                                    W_plus += invN_U * acb(1 - (-E_I / kappa_v).exp()) * aI_s
                S_op = B_star - acb_mat_dag(B_star)
                W_op = W_plus + acb_mat_dag(W_plus)
                check_true(acb_mat_contains_zero((S_op * T_op - T_op * S_op) + W_op), "[S, T] = -W_kappa", counter)
                check_true(acb_mat_contains_zero(B_star * W_plus - W_plus * B_star), "[B*, W+] = 0", counter)

                comm_SW = S_op * W_op - W_op * S_op
                lhs_duh = S_op.exp() * (T_op + W_op) * (-S_op).exp()
                ad1 = S_op * comm_SW - comm_SW * S_op
                ad2 = S_op * ad1 - ad1 * S_op
                ad3 = S_op * ad2 - ad2 * S_op
                ad4 = S_op * ad3 - ad3 * S_op
                M4 = acb_mat_frobenius_upper(ad4) + 4 * acb_mat_frobenius_upper(ad3)
                n_sub = 16
                simp_err = M4 / (arb(180) * (arb(n_sub) ** 4))
                rhs_simp = T_op
                for j in range(n_sub + 1):
                    tj = arb_frac(j, n_sub)
                    if j == 0 or j == n_sub:
                        wj = arb_frac(1, 3 * n_sub)
                    elif j % 2 == 1:
                        wj = arb_frac(4, 3 * n_sub)
                    else:
                        wj = arb_frac(2, 3 * n_sub)
                    if j > 0:
                        e_pos = (acb(tj) * S_op).exp()
                        e_neg = (acb(-tj) * S_op).exp()
                        rhs_simp = rhs_simp + acb(wj * tj) * (e_pos * comm_SW * e_neg)
                diff_duh = acb_mat_frobenius_upper(lhs_duh - rhs_simp)
                check_true(diff_duh < simp_err + arb("1e-20"), "Certified Duhamel (T+W) Frobenius bound", counter)
                check_true(diff_duh < arb("1e-12"), "Certified Duhamel (T+W) precision < 1e-12", counter)

                # Duhamel identity for V_cross: e^S V_cross e^{-S} = V_cross + int_0^1 e^{tS} [S, V_cross] e^{-tS} dt
                comm_SV = S_op * V_cross - V_cross * S_op
                lhs_duh_v = S_op.exp() * V_cross * (-S_op).exp()
                vad1 = S_op * comm_SV - comm_SV * S_op
                vad2 = S_op * vad1 - vad1 * S_op
                vad3 = S_op * vad2 - vad2 * S_op
                vad4 = S_op * vad3 - vad3 * S_op
                simp_err_v = acb_mat_frobenius_upper(vad4) / (arb(180) * (arb(n_sub) ** 4))
                rhs_simp_v = V_cross
                for j in range(n_sub + 1):
                    tj = arb_frac(j, n_sub)
                    if j == 0 or j == n_sub:
                        wj = arb_frac(1, 3 * n_sub)
                    elif j % 2 == 1:
                        wj = arb_frac(4, 3 * n_sub)
                    else:
                        wj = arb_frac(2, 3 * n_sub)
                    e_pos = (acb(tj) * S_op).exp()
                    e_neg = (acb(-tj) * S_op).exp()
                    rhs_simp_v = rhs_simp_v + acb(wj) * (e_pos * comm_SV * e_neg)
                diff_duh_v = acb_mat_frobenius_upper(lhs_duh_v - rhs_simp_v)
                check_true(diff_duh_v < simp_err_v + arb("1e-20"), "Certified Duhamel (V_cross) Frobenius bound", counter)
                check_true(diff_duh_v < arb("1e-12"), "Certified Duhamel (V_cross) precision < 1e-12", counter)

                # Lemma 2 weighted {R, R*} bound certified via interval Cholesky
                p1_t = order[2]
                A_set = list(F_up)
                B_set = [k for k in range(N) if k not in F_dn]
                C_set = list(F_dn)
                wA = {k: (-arb_frac(1, 5) * e_up[k]).exp() for k in A_set}
                wB = {k: (-arb_frac(3, 10) * e_dn[k]).exp() for k in B_set}
                wC = {k: (-arb_frac(2, 5) * e_dn[k]).exp() for k in C_set}

                R_to_up = acb_mat_zero(len(sec_up), d_sec)
                Rstar_to_um = acb_mat_zero(len(sec_um), d_sec)
                for h1 in A_set:
                    for p2 in B_set:
                        for h2 in C_set:
                            if k_sub(p1_t, h1) == k_sub(h2, p2):
                                w = acb(U_val * wA[h1] * wB[p2] * wC[h2] / N)
                                R_to_up += w * (bdn_on_up[(h2, p2)] * cd_up_up[h1])
                                Rstar_to_um += w * (acb_mat_dag(bdn_on_um[(h2, p2)]) * c_up_down[h1])
                anticomm_R = acb_mat_dag(Rstar_to_um) * Rstar_to_um + acb_mat_dag(R_to_up) * R_to_up
                rhoA = sum((val ** 2 for val in wA.values()), arb(0)) / N
                rhoB = sum((val ** 2 for val in wB.values()), arb(0)) / N
                rhoC = sum((val ** 2 for val in wC.values()), arb(0)) / N
                min_BC = rhoB if rhoB < rhoC else rhoC
                rhs_R = U_val ** 2 * (rhoA * min_BC + rhoB * rhoC + rhoA * rhoC + rhoA * rhoB)
                gap_R = acb(rhs_R) * I_sec - anticomm_R
                certify_hermitian_pd(gap_R, "Lemma 2 {R, R*} gap", counter)

                # Lemma 4(2) unconjugated V_cross operator inequality certified via interval Cholesky (particle AND hole!)
                gamma_cr = arb_frac(73, 100)
                for mode_kind, n_up_list, N_up_op in (
                    ("particle", up_np, sum((bil_up(k, k) for k in range(N) if k not in F_up), acb_mat_zero(d_sec, d_sec))),
                    ("hole", up_nm, sum((I_sec - bil_up(k, k) for k in F_up), acb_mat_zero(d_sec, d_sec))),
                ):
                    vc_term = acb_mat_zero(d_sec, d_sec)
                    tr_term = acb_mat_zero(d_sec, d_sec)
                    for r_idx in range(N):
                        vc_term += acb(U_val) * (n_up_list[r_idx] * (acb_mat_dag(dn_b[r_idx]) + dn_b[r_idx]))
                        tr_term += n_up_list[r_idx] * dn_np[r_idx] * dn_nm[r_idx]
                    rhs_vc = acb(gamma_cr) * N_up_op + acb(U_val ** 2 / gamma_cr) * tr_term
                    certify_hermitian_pd(
                        rhs_vc - vc_term + acb(arb("1e-25")) * I_sec,
                        f"Lemma 4(2) V_cross upper ({mode_kind})",
                        counter,
                    )
                    certify_hermitian_pd(
                        rhs_vc + vc_term + acb(arb("1e-25")) * I_sec,
                        f"Lemma 4(2) V_cross lower ({mode_kind})",
                        counter,
                    )

                # Lemma 7b exact K_-(tau) = [V_pair^-(tau), X^+] = K_{-,2} + K_{-,1} and Parseval identities
                X_plus = acb_mat_zero(d_sec, d_sec)
                for r_idx in range(N):
                    X_plus += acb(U_val) * (up_np[r_idx] * acb_mat_dag(dn_b[r_idx]))
                K_minus_exact = Vm_tau * X_plus - X_plus * Vm_tau

                K_m2 = acb_mat_zero(d_sec, d_sec)
                sum_Dp = acb_mat_zero(d_sec, d_sec)
                sum_A2 = acb_mat_zero(d_sec, d_sec)
                sum_B2 = acb_mat_zero(d_sec, d_sec)
                for q in range(N):
                    pi34_t = sum(
                        ((-tau_v * (e_dn[p2] + e_dn[h2])).exp()
                         for p2 in range(N) if p2 not in F_dn for h2 in F_dn if k_sub(p2, h2) == q),
                        arb(0),
                    )
                    D_plus_q = acb_mat_zero(d_sec, d_sec)
                    for p1p in range(N):
                        if p1p in F_up:
                            continue
                        for q1 in range(N):
                            if q1 in F_up:
                                continue
                            if k_sub(q1, p1p) == q:
                                D_plus_q += bil_up(p1p, q1)
                    B_up_t = acb_mat_zero(d_sec, d_sec)
                    for p1 in range(N):
                        if p1 in F_up:
                            continue
                        for h1 in F_up:
                            if k_sub(h1, p1) == q:
                                B_up_t += acb((-tau_v * (e_up[p1] + e_up[h1])).exp()) * bil_up(h1, p1)
                    K_m2 += invN2 * acb(pi34_t) * (D_plus_q * B_up_t)
                    sum_Dp += D_plus_q * acb_mat_dag(D_plus_q)

                    pi13_t = sum(
                        ((-tau_v * (e_up[p1] + e_dn[p2])).exp()
                         for p1 in range(N) if p1 not in F_up for p2 in range(N) if p2 not in F_dn and k_add(p1, p2) == q),
                        arb(0),
                    )
                    A1 = acb_mat_zero(len(sec_up_dp), d_sec)
                    for h1 in F_up:
                        for h2 in F_dn:
                            if k_add(h1, h2) == q:
                                A1 += acb((-tau_v * (e_up[h1] + e_dn[h2])).exp()) * (cd_dn_up2[h2] * cd_up_up[h1])
                    A2 = acb_mat_zero(len(sec_up_dp), d_sec)
                    for q1 in range(N):
                        if q1 in F_up:
                            continue
                        for h2p in F_dn:
                            if k_add(q1, h2p) == q:
                                A2 -= cd_dn_up2[h2p] * cd_up_up[q1]
                    K_m2 -= invN2 * acb(pi13_t) * (acb_mat_dag(A2) * A1)
                    sum_A2 += acb_mat_dag(A2) * A2

                    pi14_t = sum(
                        ((-tau_v * (e_up[p1] + e_dn[h2])).exp()
                         for p1 in range(N) if p1 not in F_up for h2 in F_dn if k_sub(p1, h2) == q),
                        arb(0),
                    )
                    B1 = acb_mat_zero(len(sec_up_dm), d_sec)
                    for h1 in F_up:
                        for p2 in range(N):
                            if p2 in F_dn:
                                continue
                            if k_sub(h1, p2) == q:
                                B1 += acb((-tau_v * (e_up[h1] + e_dn[p2])).exp()) * (c_dn_up2[p2] * cd_up_up[h1])
                    B2 = acb_mat_zero(len(sec_up_dm), d_sec)
                    for q1 in range(N):
                        if q1 in F_up:
                            continue
                        for p2p in range(N):
                            if p2p in F_dn:
                                continue
                            if k_sub(q1, p2p) == q:
                                B2 -= c_dn_up2[p2p] * cd_up_up[q1]
                    K_m2 -= invN2 * acb(pi14_t) * (acb_mat_dag(B2) * B1)
                    sum_B2 += acb_mat_dag(B2) * B2

                bup_pp_on_dp = {
                    (q1, p1p): bil_on_sec(0, q1, p1p, sec_dp)
                    for q1 in range(N) if q1 not in F_up for p1p in range(N) if p1p not in F_up
                }
                bup_pp_on_dm = {
                    (q1, p1p): bil_on_sec(0, q1, p1p, sec_dm)
                    for q1 in range(N) if q1 not in F_up for p1p in range(N) if p1p not in F_up
                }

                K_m1 = acb_mat_zero(d_sec, d_sec)
                sum_K1 = acb_mat_zero(d_sec, d_sec)
                sum_K2 = acb_mat_zero(d_sec, d_sec)
                sum_K3 = acb_mat_zero(d_sec, d_sec)
                for p1 in range(N):
                    K1 = acb_mat_zero(len(sec_up), d_sec)
                    for q1 in range(N):
                        if q1 in F_up:
                            continue
                        for p2p in range(N):
                            if p2p in F_dn:
                                continue
                            for h2p in F_dn:
                                if k_sub(p1, q1) == k_sub(h2p, p2p):
                                    K1 += invN_U * (bdn_on_up[(h2p, p2p)] * cd_up_up[q1])
                    sum_K1 += acb_mat_dag(K1) * K1
                    if p1 not in F_up:
                        R_p1 = acb_mat_zero(len(sec_up), d_sec)
                        for h1 in F_up:
                            for p2 in range(N):
                                if p2 in F_dn:
                                    continue
                                for h2 in F_dn:
                                    if k_sub(p1, h1) == k_sub(h2, p2):
                                        E3 = e_up[h1] + e_dn[p2] + e_dn[h2]
                                        R_p1 += invN_U * acb((-tau_v * E3).exp()) * (bdn_on_up[(h2, p2)] * cd_up_up[h1])
                        K_m1 -= acb((-tau_v * e_up[p1]).exp()) * (acb_mat_dag(K1) * R_p1)

                for p2 in range(N):
                    K2 = acb_mat_zero(len(sec_dp), d_sec)
                    for p1p in range(N):
                        if p1p in F_up:
                            continue
                        for q1 in range(N):
                            if q1 in F_up:
                                continue
                            for h2p in F_dn:
                                if k_sub(p1p, q1) == k_sub(h2p, p2):
                                    K2 += invN_U * (bup_pp_on_dp[(q1, p1p)] * cd_dn_up[h2p])
                    sum_K2 += acb_mat_dag(K2) * K2
                    if p2 not in F_dn:
                        R_p2 = acb_mat_zero(len(sec_dp), d_sec)
                        for p1 in range(N):
                            if p1 in F_up:
                                continue
                            for h1 in F_up:
                                for h2 in F_dn:
                                    if k_sub(p1, h1) == k_sub(h2, p2):
                                        E3 = e_up[p1] + e_up[h1] + e_dn[h2]
                                        R_p2 += invN_U * acb((-tau_v * E3).exp()) * (bup_on_dp[(h1, p1)] * cd_dn_up[h2])
                        K_m1 -= acb((-tau_v * e_dn[p2]).exp()) * (acb_mat_dag(K2) * R_p2)

                for h2 in range(N):
                    K3 = acb_mat_zero(len(sec_dm), d_sec)
                    for p1p in range(N):
                        if p1p in F_up:
                            continue
                        for q1 in range(N):
                            if q1 in F_up:
                                continue
                            for p2p in range(N):
                                if p2p in F_dn:
                                    continue
                                if k_sub(p1p, q1) == k_sub(h2, p2p):
                                    K3 += invN_U * (bup_pp_on_dm[(q1, p1p)] * c_dn_down[p2p])
                    sum_K3 += acb_mat_dag(K3) * K3
                    if h2 in F_dn:
                        R_h2 = acb_mat_zero(len(sec_dm), d_sec)
                        for p1 in range(N):
                            if p1 in F_up:
                                continue
                            for h1 in F_up:
                                for p2 in range(N):
                                    if p2 in F_dn:
                                        continue
                                    if k_sub(p1, h1) == k_sub(h2, p2):
                                        E3 = e_up[p1] + e_up[h1] + e_dn[p2]
                                        R_h2 += invN_U * acb((-tau_v * E3).exp()) * (bup_on_dm[(h1, p1)] * c_dn_down[p2])
                        K_m1 -= acb((-tau_v * e_dn[h2]).exp()) * (acb_mat_dag(K3) * R_h2)

                check_true(
                    acb_mat_contains_zero(K_minus_exact - (K_m2 + K_m1)),
                    "Lemma 7b exact K_-(tau) = K_{-,2} + K_{-,1}",
                    counter,
                )

                rho_up_p = arb_frac(N - N_up_val, N)
                exp_Dp = acb_mat_zero(d_sec, d_sec)
                exp_A2 = acb_mat_zero(d_sec, d_sec)
                exp_B2 = acb_mat_zero(d_sec, d_sec)
                exp_K1 = acb_mat_zero(d_sec, d_sec)
                exp_K2 = acb_mat_zero(d_sec, d_sec)
                exp_K3 = acb_mat_zero(d_sec, d_sec)
                for r_idx in range(N):
                    exp_Dp += acb(N) * (up_np[r_idx] * up_np[r_idx])
                    exp_A2 += acb(N) * ((acb(rho_up_p) * I_sec - up_np[r_idx]) * dn_nm[r_idx])
                    exp_B2 += acb(N) * ((acb(rho_up_p) * I_sec - up_np[r_idx]) * dn_np[r_idx])
                    exp_K1 += acb(U_val ** 2) * ((acb(rho_up_p) * I_sec - up_np[r_idx]) * dn_np[r_idx] * dn_nm[r_idx])
                    exp_K2 += acb(U_val ** 2) * (up_np[r_idx] * up_np[r_idx] * dn_nm[r_idx])
                    exp_K3 += acb(U_val ** 2) * (up_np[r_idx] * up_np[r_idx] * dn_np[r_idx])
                check_true(acb_mat_contains_zero(sum_Dp - exp_Dp), "Lemma 7b Parseval D_+ D_+*", counter)
                check_true(acb_mat_contains_zero(sum_A2 - exp_A2), "Lemma 7b Parseval A2* A2", counter)
                check_true(acb_mat_contains_zero(sum_B2 - exp_B2), "Lemma 7b Parseval B2* B2", counter)
                check_true(acb_mat_contains_zero(sum_K1 - exp_K1), "Lemma 7b Parseval K1* K1", counter)
                check_true(acb_mat_contains_zero(sum_K2 - exp_K2), "Lemma 7b Parseval K2* K2", counter)
                check_true(acb_mat_contains_zero(sum_K3 - exp_K3), "Lemma 7b Parseval K3* K3", counter)

        # Nonzero K_+(tau) = [V_pair^+(tau), X^+] = -sum_{q1} e^{-tau e(q1)} Rtilde_{q1}^* R_{q1}^*(tau)
        # and its Cauchy-Schwarz inequality on a 4-site 1D ring (N_up=2, N_dn=2, dim=36) where K_+ != 0.
        sec22 = sector_states(2, 2)
        d22 = len(sec22)
        I22 = acb_mat_eye(d22)
        sec12 = sector_states(1, 2)
        sec21 = sector_states(2, 1)
        c_um22 = [build_c_block(k, sec12, sec22, dag=False) for k in range(N)]
        c_dm22 = [build_c_block(N + k, sec21, sec22, dag=False) for k in range(N)]

        def bil_u22(p, q):
            return acb_mat_dag(c_um22[p]) * c_um22[q]

        def bil_d22(p, q):
            return acb_mat_dag(c_dm22[p]) * c_dm22[q]

        F_u1 = {0, 1}
        F_d1 = {0, 2}
        eu1 = [arb_frac(3, 10), arb_frac(7, 10), arb_frac(11, 10), arb_frac(19, 10)]
        ed1 = [arb_frac(1, 5), arb_frac(3, 5), arb_frac(9, 10), arb_frac(17, 10)]
        bdn_on_12 = {(h2, p2): bil_on_sec(N, h2, p2, sec12) for h2 in F_d1 for p2 in range(N) if p2 not in F_d1}

        tau_k = arb_frac(1, 5)
        invN1 = acb_frac(1, N)
        invN1_U = acb(U_val / N)
        Vp1 = acb_mat_zero(d22, d22)
        Xp1 = acb_mat_zero(d22, d22)
        triple1 = acb_mat_zero(d22, d22)
        for r_pos in range(N):
            up_np1 = acb_mat_zero(d22, d22)
            dn_np1 = acb_mat_zero(d22, d22)
            dn_nm1 = acb_mat_zero(d22, d22)
            ub1 = acb_mat_zero(d22, d22)
            db1 = acb_mat_zero(d22, d22)
            db01 = acb_mat_zero(d22, d22)
            for p in range(N):
                for q in range(N):
                    ang = 2 * pi * (q - p) * r_pos / N
                    ph = acb(ang.cos(), ang.sin()) * invN1
                    if p not in F_u1 and q not in F_u1:
                        up_np1 += ph * bil_u22(p, q)
                    if p not in F_d1 and q not in F_d1:
                        dn_np1 += ph * bil_d22(p, q)
                    if p in F_d1 and q in F_d1:
                        ang_h = 2 * pi * (p - q) * r_pos / N
                        ph_h = acb(ang_h.cos(), ang_h.sin()) * invN1
                        dn_nm1 += ph_h * (I22 - bil_d22(q, p)) if p == q else (-ph_h) * bil_d22(q, p)
                    if p in F_u1 and q not in F_u1:
                        ub1 += ph * acb((-tau_k * (eu1[p] + eu1[q])).exp()) * bil_u22(p, q)
                    if p in F_d1 and q not in F_d1:
                        db1 += ph * acb((-tau_k * (ed1[p] + ed1[q])).exp()) * bil_d22(p, q)
                        db01 += ph * bil_d22(p, q)
            Vp1 += acb(U_val) * (acb_mat_dag(ub1) * acb_mat_dag(db1))
            Xp1 += acb(U_val) * (up_np1 * acb_mat_dag(db01))
            triple1 += acb(U_val ** 2) * (up_np1 * dn_np1 * dn_nm1)

        Kp_exact1 = Vp1 * Xp1 - Xp1 * Vp1
        check_true(not acb_mat_contains_zero(Kp_exact1), "4-site K_+(tau) is nonzero", counter)

        Kp_form1 = acb_mat_zero(d22, d22)
        cs_rhs1 = acb_mat_zero(d22, d22)
        sum_Rts_Rt1 = acb_mat_zero(d22, d22)
        gamma_kp = arb_frac(13, 10)
        for q1 in range(N):
            Rt_um = acb_mat_zero(len(sec12), d22)
            for p1p in range(N):
                if p1p in F_u1:
                    continue
                for p2p in range(N):
                    if p2p in F_d1:
                        continue
                    for h2p in F_d1:
                        if (p1p - q1) % N == (h2p - p2p) % N:
                            Rt_um += invN1_U * (bdn_on_12[(h2p, p2p)] * c_um22[p1p])
            sum_Rts_Rt1 += acb_mat_dag(Rt_um) * Rt_um
            if q1 not in F_u1:
                R_star_um = acb_mat_zero(len(sec12), d22)
                for h1 in F_u1:
                    for p2 in range(N):
                        if p2 in F_d1:
                            continue
                        for h2 in F_d1:
                            if (q1 - h1) % N == (h2 - p2) % N:
                                E3 = eu1[h1] + ed1[p2] + ed1[h2]
                                R_star_um += (
                                    invN1_U
                                    * acb((-tau_k * E3).exp())
                                    * (acb_mat_dag(bdn_on_12[(h2, p2)]) * c_um22[h1])
                                )
                Kp_form1 -= acb((-tau_k * eu1[q1]).exp()) * (acb_mat_dag(Rt_um) * R_star_um)
                cs_rhs1 += (
                    acb(gamma_kp) * (acb_mat_dag(Rt_um) * Rt_um)
                    + acb((-2 * tau_k * eu1[q1]).exp() / gamma_kp) * (acb_mat_dag(R_star_um) * R_star_um)
                )

        check_true(acb_mat_contains_zero(Kp_exact1 - Kp_form1), "Lemma 7b exact nonzero K_+(tau) identity", counter)
        check_true(acb_mat_contains_zero(sum_Rts_Rt1 - triple1), "Lemma 7b Parseval sum Rtilde* Rtilde", counter)
        H_kp1 = Kp_exact1 + acb_mat_dag(Kp_exact1)
        certify_hermitian_pd(cs_rhs1 - H_kp1 + acb(arb("1e-25")) * I22, "Lemma 7b K_+ upper CS", counter)
        certify_hermitian_pd(cs_rhs1 + H_kp1 + acb(arb("1e-25")) * I22, "Lemma 7b K_+ lower CS", counter)
    finally:
        ctx.dps = old_dps


def verify_constants_and_telescoping(counter):
    """Part 3: Certified arb constants for Lemmas 1-7b and Theorems A, B, C, plus 6x6 telescoping check."""
    ctx.dps = 50
    pi = arb.pi()
    e_const = arb(1).exp()
    g14 = arb_frac(1, 4).gamma()
    g74 = arb_frac(7, 4).gamma()
    M0 = arb(8)
    r = arb(8)
    beta = arb_frac(1, 8)
    c_plus = arb_frac(3, 100000)
    beta_1 = arb(2)
    c_cr = arb_frac(1, 16)

    # Lemma 1: Uniform strip-measure, IDOS, and kinetic convexity constants
    C_strip = 4 * arb(2).sqrt() * (g14 ** 2) / (pi ** arb_frac(5, 2))
    C_strip_tilde = (arb(2) ** arb_frac(3, 4)) * C_strip
    C_N = (arb(2) ** arb_frac(-3, 4)) * C_strip
    c_K = arb_frac(3, 14) * (C_N ** arb_frac(-4, 3))

    # Cross-check against exact singular-point DOS coefficients D_-, D_+
    D_minus = (arb(8) ** arb_frac(1, 4)) * (g14 ** 2) / (8 * (pi ** arb_frac(5, 2)))
    D_plus = D_minus / arb(2).sqrt()
    check_true(D_minus > arb("0.157") and D_minus < arb("0.159"), "D_- around 0.158", counter)
    check_true(C_strip > arb_frac(4, 3) * (D_plus + D_minus), "C_strip > s=0 VHS coefficient", counter)

    # Lemma 1b: Exponential damping and Lipschitz/3-contraction constants
    c_tail_2 = ((arb(3) / (4 * e_const)) ** arb_frac(3, 4)) * (arb(16) ** arb_frac(-3, 4))
    C_damp = c_tail_2 + C_strip * ((arb(2) ** arb_frac(-3, 4)) * g74 + 1)
    c_tail_1 = ((arb(3) / (4 * e_const)) ** arb_frac(3, 4)) * (arb(8) ** arb_frac(-3, 4))
    C_damp_1 = c_tail_1 + C_strip * (g74 + 1)
    C_2 = 3 * (C_damp_1 ** arb_frac(4, 3))

    # Lemma 3: Double-product and V_even geometric-shell bounds (r=8, beta=1/8, theta=1/2)
    C_w = 1 / (1 - r ** (-beta))
    C_dbl_1 = (
        C_strip_tilde
        * (C_w ** 2)
        * (M0 ** arb_frac(1, 4))
        * r.sqrt()
        / (1 - r ** arb_frac(-5, 8))
    )
    C_dbl_2 = (C_w ** 2) * (M0 ** arb_frac(1, 4)) * (C_strip_tilde ** 2)
    C_even_1 = 3 * C_dbl_1
    C_even_2 = 6 * C_dbl_2

    # Lemma 4: Triple-product bound (r=8, alpha_3=1/12) and unconjugated V_cross bound
    C_w3 = 1 / (1 - r ** arb_frac(-1, 12))
    C_tr = (C_w3 ** 3) * (C_strip_tilde ** 2) * M0.sqrt() * r / ((1 - r ** arb_frac(-2, 3)) ** 2)
    C_tr_0 = (r ** 2) * (C_w3 ** 3) * (M0 ** arb_frac(1, 4)) * (C_strip_tilde ** 3)
    C_cr = 6 * (arb(3) ** arb_frac(3, 4)) * C_strip_tilde * (C_tr ** arb_frac(7, 4))

    # Lemma 5: V_pair, W_kappa, and R_kappa bounds
    C_pair_half = 128 * (C_strip ** 2)
    C_W = 256 * (C_strip ** 2)
    C_R = 64 * (C_strip ** 2) * (e_const ** arb_frac(-1, 2) + 1) * C_damp

    # Lemma 6: Gronwall bounds on T, T^{(1/2)}_>, T_kappa, N
    C_Tkappa = 512 * arb(2).sqrt() * (e_const ** (-1)) * (C_damp ** 3)
    C_Thalf = 128 * (C_strip_tilde ** 2)
    I_mhalf = (arb(8) ** arb_frac(-1, 2)) + 2 * C_strip_tilde * (arb(8) ** arb_frac(1, 4))
    C_N_gron = 128 * (C_strip_tilde ** 2) * I_mhalf

    # Lemma 7: [S, W_kappa] bounds (half-weighted by int_0^1 t dt = 1/2)
    C_2c_1 = 24 * C_damp_1 * C_dbl_1
    C_2c_2 = 48 * C_damp_1 * C_dbl_2
    C_1c = 6 * C_tr

    # Lemma 7b: [S, V_cross] bounds (weighted by int_0^1 dt = 1)
    T1 = C_damp ** arb_frac(4, 3)
    C_kp_T = 27 * T1 * C_tr * c_plus
    C_kp_3 = 144 * T1 / c_plus
    C_km2_N = 12 * C_damp_1
    C_km2_1 = 24 * C_damp_1 * C_dbl_1
    C_km2_2 = 48 * C_damp_1 * C_dbl_2
    C_km1_T = 9 * C_tr / beta_1
    C_km1_1 = 6 * beta_1 * C_dbl_1
    C_km1_2 = 12 * beta_1 * C_dbl_2

    # Domain thresholds for Theorems B & C (U_0 = 10^{-7}) and Theorem A (U_0_HF = 10^{-5})
    U_0_a = (M0 / r).sqrt() / (8 * e_const * C_even_1)
    U_0_b = (C_even_1 / (2 * (C_2c_1 + C_km2_1))) ** arb_frac(9, 7)
    U_0_c = (C_even_1 / C_km1_1) ** 9
    U_0_d = (arb(3) / (8 * e_const * (C_1c + C_km1_T))) ** arb_frac(9, 10)
    U_0_e = 1 / (16 * e_const * C_kp_T)
    U_0 = arb_frac(1, 10 ** 7)
    check_true(U_0 < U_0_a, "U_0 < U_0_a", counter)
    check_true(U_0 < U_0_b, "U_0 < U_0_b", counter)
    check_true(U_0 < U_0_c, "U_0 < U_0_c", counter)
    check_true(U_0 < U_0_d, "U_0 < U_0_d", counter)
    check_true(U_0 < U_0_e, "U_0 < U_0_e", counter)

    U_0_HF = arb_frac(1, 10 ** 5)
    U_0_HF_max = (M0 / r).sqrt() / (4 * C_even_1)
    check_true(U_0_HF < U_0_HF_max, "U_0_HF < U_0_HF_max", counter)

    # Theorem B error coefficients by power of U
    lam_factor = (r ** arb_frac(5, 4)) * ((8 * e_const * C_even_1) ** arb_frac(5, 2))
    B_3 = C_even_1 * (e_const - 1) * C_Thalf + C_kp_T * (e_const - 1) * C_W + C_kp_3
    B_28_9 = (
        (e_const - 1) / (16 * e_const) * C_Tkappa
        + 16 * e_const * C_R
        + (C_1c + C_km1_T) * (e_const - 1) * C_W
        + C_km1_1 * (e_const - 1) * C_Thalf
        + 2 * C_strip_tilde * (arb(16) ** arb_frac(3, 4)) * ((e_const * C_km2_N) ** arb_frac(7, 4))
    )
    B_7_2 = C_even_2 * lam_factor + C_cr / (c_cr ** arb_frac(5, 2))
    B_65_18 = C_km1_2 * lam_factor
    B_34_9 = (C_2c_1 + C_km2_1) * (e_const - 1) * C_Thalf + C_km2_N * (e_const - 1) * C_N_gron
    B_4 = C_2 * (e_const - 1) * C_N_gron
    B_77_18 = (C_2c_2 + C_km2_2) * lam_factor

    C_low = (
        B_3
        + B_28_9 * (U_0 ** arb_frac(1, 9))
        + B_7_2 * (U_0 ** arb_frac(1, 2))
        + B_65_18 * (U_0 ** arb_frac(11, 18))
        + B_34_9 * (U_0 ** arb_frac(7, 9))
        + B_77_18 * (U_0 ** arb_frac(23, 18))
    )
    C_up = C_low + B_4 * U_0
    C_tot = C_low + C_up

    # Theorem C constants: non-asymptotic (U <= 10^{-7}) and asymptotic limsup (U -> 0+)
    a_1, a_2, a_3 = arb_frac(1, 100), arb_frac(1, 100), arb_frac(98, 100)
    K_1 = arb_frac(1, 7) * ((arb(6) / (7 * a_1 * c_K)) ** 6) * (arb_frac(1, 4) ** 7)
    K_2 = arb_frac(4, 7) * ((arb(3) / (7 * a_2 * c_K)) ** arb_frac(3, 4)) * ((2 * C_2) ** arb_frac(7, 4))
    C_tot_tilde = C_tot + K_2 * (U_0 ** arb_frac(1, 2)) + K_1 * (U_0 ** 4)
    C_star = (C_tot_tilde / (a_3 * c_K)) ** arb_frac(3, 7)
    C_star_asymp = (2 * B_3 / c_K) ** arb_frac(3, 7)

    # Theorem A constants: non-asymptotic (U <= 10^{-5}) and asymptotic limsup (U -> 0+)
    C_HF = C_pair_half + (
        C_even_2 * (r ** arb_frac(5, 4)) * ((4 * C_even_1) ** arb_frac(5, 2))
        + C_cr / (arb_frac(1, 8) ** arb_frac(5, 2))
    ) * (U_0_HF ** arb_frac(3, 2))
    K_1_HF = arb_frac(1, 7) * ((arb(6) / (7 * arb_frac(1, 100) * c_K)) ** 6) * (arb_frac(1, 4) ** 7)
    C_HF_star = ((C_HF + K_1_HF * (U_0_HF ** 5)) / (arb_frac(99, 100) * c_K)) ** arb_frac(3, 7)
    C_HF_star_asymp = (C_pair_half / c_K) ** arb_frac(3, 7)

    # Certified clean bounds cited in PROOF.md and README.md
    check_true(C_strip < arb_frac(42508, 10000), "C_strip < 4.2508", counter)
    check_true(C_strip_tilde < arb_frac(71489, 10000), "C_strip_tilde < 7.1489", counter)
    check_true(C_N < arb_frac(25275, 10000), "C_N < 2.5275", counter)
    check_true(c_K > arb_frac(6224, 100000), "c_K > 0.06224", counter)
    check_true(C_2 < arb_frac(4991, 100), "C_2 < 49.91", counter)
    check_true(C_pair_half < arb(2313), "C_pair_half < 2313", counter)
    check_true(C_HF < arb(55145700), "C_HF < 5.51457e7", counter)
    check_true(C_HF_star < arb(6863), "C_HF_star < 6863", counter)
    check_true(C_HF_star_asymp < arb(91), "C_HF_star_asymp < 91", counter)
    check_true(B_3 < arb(130627000), "B_3 < 1.30627e8", counter)
    check_true(C_low < arb("5.75e13"), "C_low < 5.75e13", counter)
    check_true(C_up < arb("5.75e13"), "C_up < 5.75e13", counter)
    check_true(C_star < arb(3518408), "C_star < 3518408", counter)
    check_true(C_star_asymp < arb(13309), "C_star_asymp < 13309", counter)

    # Certified 6x6 nested-Fermi-sea telescoping check in exact arb arithmetic
    L_t = 6
    N_t = L_t * L_t
    ks6 = [(2 * pi * ix / L_t, 2 * pi * iy / L_t) for ix in range(L_t) for iy in range(L_t)]
    for s_num in (-25, 0, 35):
        s_t = arb_frac(s_num, 100)
        eps6 = [
            -2 * (1 - kx.cos()) + arb_frac(1, 2) * ((1 - ky.cos()) ** 2) + s_t * (1 - ky.cos())
            for kx, ky in ks6
        ]

        def _cmp_eps(i, j):
            if eps6[i] < eps6[j]:
                return -1
            if eps6[i] > eps6[j]:
                return 1
            return -1 if i < j else (1 if i > j else 0)

        ord6 = sorted(range(N_t), key=cmp_to_key(_cmp_eps))
        for pos in range(N_t - 1):
            check_true(not (eps6[ord6[pos]] > eps6[ord6[pos + 1]]), "6x6 non-decreasing sort", counter)

        N_up6, N_dn6 = 23, 14
        N_mid6 = (N_up6 + N_dn6) // 2
        F_up6 = set(ord6[:N_up6])
        F_mid6 = set(ord6[:N_mid6])
        F_dn6 = set(ord6[:N_dn6])
        kappa6 = arb_frac(1, 2)

        def E2_tilde_6(Fu, Fd):
            tot = arb(0)
            for p1 in range(N_t):
                if p1 in Fu:
                    continue
                for h1 in Fu:
                    dp_x = (p1 // L_t - h1 // L_t) % L_t
                    dp_y = (p1 % L_t - h1 % L_t) % L_t
                    for p2 in range(N_t):
                        if p2 in Fd:
                            continue
                        h2_x = (p2 // L_t + dp_x) % L_t
                        h2_y = (p2 % L_t + dp_y) % L_t
                        h2 = h2_x * L_t + h2_y
                        if h2 not in Fd:
                            continue
                        E_I = eps6[p1] - eps6[h1] + eps6[p2] - eps6[h2]
                        if E_I > arb("1e-30"):
                            tot += ((1 - (-E_I / kappa6).exp()) ** 2) / E_I
            return -tot / (N_t ** 2)

        diff_E2 = abs(E2_tilde_6(F_mid6, F_mid6) - E2_tilde_6(F_up6, F_dn6))
        m6 = arb_frac(N_up6 - N_dn6, N_t)
        check_true(diff_E2 < 2 * C_2 * m6, f"6x6 telescoping check s={s_num}/100", counter)

    return {
        "C_strip": C_strip,
        "C_strip_tilde": C_strip_tilde,
        "C_N": C_N,
        "c_K": c_K,
        "C_damp": C_damp,
        "C_damp_1": C_damp_1,
        "C_2": C_2,
        "C_w": C_w,
        "C_dbl_1": C_dbl_1,
        "C_dbl_2": C_dbl_2,
        "C_even_1": C_even_1,
        "C_even_2": C_even_2,
        "C_w3": C_w3,
        "C_tr": C_tr,
        "C_tr_0": C_tr_0,
        "C_cr": C_cr,
        "C_pair_half": C_pair_half,
        "C_W": C_W,
        "C_R": C_R,
        "C_Tkappa": C_Tkappa,
        "C_Thalf": C_Thalf,
        "C_N_gron": C_N_gron,
        "C_2c_1": C_2c_1,
        "C_2c_2": C_2c_2,
        "C_1c": C_1c,
        "C_kp_T": C_kp_T,
        "C_kp_3": C_kp_3,
        "C_km2_N": C_km2_N,
        "C_km2_1": C_km2_1,
        "C_km2_2": C_km2_2,
        "C_km1_T": C_km1_T,
        "C_km1_1": C_km1_1,
        "C_km1_2": C_km1_2,
        "U_0_HF": U_0_HF,
        "U_0_HF_max": U_0_HF_max,
        "C_HF": C_HF,
        "C_HF_star": C_HF_star,
        "C_HF_star_asymp": C_HF_star_asymp,
        "U_0_a": U_0_a,
        "U_0_b": U_0_b,
        "U_0_c": U_0_c,
        "U_0_d": U_0_d,
        "U_0_e": U_0_e,
        "U_0": U_0,
        "B_3": B_3,
        "B_28_9": B_28_9,
        "B_7_2": B_7_2,
        "B_65_18": B_65_18,
        "B_34_9": B_34_9,
        "B_4": B_4,
        "B_77_18": B_77_18,
        "C_low": C_low,
        "C_up": C_up,
        "C_tot": C_tot,
        "C_star": C_star,
        "C_star_asymp": C_star_asymp,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Certified verification of PC-90833 constants and operator identities."
    )
    parser.parse_args()

    counter = [0]
    verify_symbolic_and_calculus(counter)
    verify_fock_identities_certified(counter)
    consts = verify_constants_and_telescoping(counter)

    print("PC-90833 Certified Verification Summary")
    print("---------------------------------------")
    for name in (
        "C_strip",
        "C_strip_tilde",
        "C_N",
        "c_K",
        "C_damp",
        "C_damp_1",
        "C_2",
        "C_w",
        "C_dbl_1",
        "C_dbl_2",
        "C_even_1",
        "C_even_2",
        "C_w3",
        "C_tr",
        "C_tr_0",
        "C_cr",
        "C_pair_half",
        "C_W",
        "C_R",
        "C_Tkappa",
        "C_Thalf",
        "C_N_gron",
        "C_2c_1",
        "C_2c_2",
        "C_1c",
        "C_kp_T",
        "C_kp_3",
        "C_km2_N",
        "C_km2_1",
        "C_km2_2",
        "C_km1_T",
        "C_km1_1",
        "C_km1_2",
        "U_0_HF",
        "U_0_HF_max",
        "C_HF",
        "C_HF_star",
        "C_HF_star_asymp",
        "U_0_a",
        "U_0_b",
        "U_0_c",
        "U_0_d",
        "U_0_e",
        "U_0",
        "B_3",
        "B_28_9",
        "B_7_2",
        "B_65_18",
        "B_34_9",
        "B_4",
        "B_77_18",
        "C_low",
        "C_up",
        "C_tot",
        "C_star",
        "C_star_asymp",
    ):
        val = consts[name]
        print(f"  {name:16s} = {val.str(12)}")
    print(f"Checks passed: {counter[0]}")
    print("VERIFIED")


if __name__ == "__main__":
    main()
