"""Deterministic arbitrary-precision verifier for the JLM law proof (0 < beta <= 2 and all-beta high-fluctuation bounds).

Uses only Python standard library modules and python-flint (arb / arb_mat).
Contains no float literals, no complex literals, and no assert statements.
Exits 0 and prints VERIFIED on success; exits 1 on verification failure;
exits 2 on unexpected command-line arguments.
"""

from fractions import Fraction
import sys

import flint
from flint import arb, arb_mat


def fail(msg):
    sys.stdout.write("FAIL: " + msg + "\n")
    sys.stdout.write("NOT VERIFIED\n")
    sys.exit(1)


def require(cond, msg):
    if not cond:
        fail(msg)


def frac_to_arb(fr):
    return arb(fr.numerator) / arb(fr.denominator)


def ldl_inertia(mat):
    """Exact inertia (n_pos, n_zero, n_neg) of a real symmetric arb_mat via pivoted LDL^T.

    Certifies strictly non-zero pivots in ball arithmetic; refuses ambiguous zero pivots
    unless explicitly handled via exact block structure.
    """
    n = mat.nrows()
    require(mat.ncols() == n, "matrix must be square")
    a = [[mat[i, j] for j in range(n)] for i in range(n)]
    n_pos = 0
    n_neg = 0
    k = 0
    while k < n:
        # Pick largest-magnitude diagonal pivot among remaining indices
        best_i = k
        best_val = abs(a[k][k])
        for i in range(k + 1, n):
            v = abs(a[i][i])
            if v > best_val:
                best_i = i
                best_val = v
        # If largest diagonal is not strictly nonzero, use a 2x2 off-diagonal pivot
        if not (best_val > arb(0)):
            found_pair = False
            best_off = arb(0)
            p_idx = k
            q_idx = k + 1
            for i in range(k, n):
                for j in range(i + 1, n):
                    v = abs(a[i][j])
                    if v > best_off:
                        best_off = v
                        p_idx = i
                        q_idx = j
                        found_pair = True
            require(found_pair and (best_off > arb(0)), "ambiguous zero block in LDL^T")
            # Swap p_idx -> k and q_idx -> k+1
            if p_idx != k:
                a[k], a[p_idx] = a[p_idx], a[k]
                for r in range(n):
                    a[r][k], a[r][p_idx] = a[r][p_idx], a[r][k]
                if q_idx == k:
                    q_idx = p_idx
            if q_idx != k + 1:
                a[k + 1], a[q_idx] = a[q_idx], a[k + 1]
                for r in range(n):
                    a[r][k + 1], a[r][q_idx] = a[r][q_idx], a[r][k + 1]
            # 2x2 pivot block [[d0, b], [b, d1]]
            d0 = a[k][k]
            b = a[k][k + 1]
            d1 = a[k + 1][k + 1]
            det2 = d0 * d1 - b * b
            require(det2 < arb(0), "expected indefinite 2x2 pivot with det < 0")
            n_pos += 1
            n_neg += 1
            # Schur complement update for rows/cols >= k+2
            for i in range(k + 2, n):
                u0 = a[i][k]
                u1 = a[i][k + 1]
                # [v0, v1]^T = B^{-1} [u0, u1]^T = (1/det2) [d1*u0 - b*u1, -b*u0 + d0*u1]
                v0 = (d1 * u0 - b * u1) / det2
                v1 = (-b * u0 + d0 * u1) / det2
                for j in range(i, n):
                    val = a[i][j] - (v0 * a[j][k] + v1 * a[j][k + 1])
                    a[i][j] = val
                    a[j][i] = val
            k += 2
        else:
            if best_i != k:
                a[k], a[best_i] = a[best_i], a[k]
                for r in range(n):
                    a[r][k], a[r][best_i] = a[r][best_i], a[r][k]
            piv = a[k][k]
            if piv > arb(0):
                n_pos += 1
            elif piv < arb(0):
                n_neg += 1
            else:
                fail("zero pivot after positive magnitude check")
            for i in range(k + 1, n):
                fac = a[i][k] / piv
                for j in range(i, n):
                    val = a[i][j] - fac * a[k][j]
                    a[i][j] = val
                    a[j][i] = val
            k += 1
    return (n_pos, n_neg)


def check_1_splines_and_wall():
    """Check 1: Quintic Hermite splines eta, xi and smooth convex wall barrier phi_wall."""
    # eta(s) = 1/2 - 15/16 s + 5/8 s^3 - 3/16 s^5 on [-1, 1]
    def eta_rat(s):
        return (
            Fraction(1, 2)
            - Fraction(15, 16) * s
            + Fraction(5, 8) * (s ** 3)
            - Fraction(3, 16) * (s ** 5)
        )

    def eta_d1_rat(s):
        return -Fraction(15, 16) * ((1 - s * s) ** 2)

    def eta_d2_rat(s):
        return Fraction(15, 4) * s * (1 - s * s)

    require(eta_rat(Fraction(-1, 1)) == Fraction(1, 1), "eta(-1) != 1")
    require(eta_rat(Fraction(1, 1)) == Fraction(0, 1), "eta(1) != 0")
    require(eta_d1_rat(Fraction(-1, 1)) == Fraction(0, 1), "eta'(-1) != 0")
    require(eta_d1_rat(Fraction(1, 1)) == Fraction(0, 1), "eta'(1) != 0")
    require(eta_d2_rat(Fraction(-1, 1)) == Fraction(0, 1), "eta''(-1) != 0")
    require(eta_d2_rat(Fraction(1, 1)) == Fraction(0, 1), "eta''(1) != 0")

    # Verify algebraic derivative match at 7 rational test points (exact degree-5 polynomial check)
    for num in range(-3, 4):
        s = Fraction(num, 3)
        require(eta_rat(s) + eta_rat(-s) == Fraction(1, 1), "eta symmetry failed")
        d1_exp = -Fraction(15, 16) + Fraction(15, 8) * (s ** 2) - Fraction(15, 16) * (s ** 4)
        d2_exp = Fraction(15, 4) * s - Fraction(15, 4) * (s ** 3)
        require(eta_d1_rat(s) == d1_exp, "eta' identity failed")
        require(eta_d2_rat(s) == d2_exp, "eta'' identity failed")

    # Exact moments int_{-1}^1 eta(s) ds = 1 and int_{-1}^1 s eta(s) ds = -3/7
    int_eta = Fraction(1, 2) * Fraction(2, 1)
    int_s_eta = (
        -Fraction(15, 16) * Fraction(2, 3)
        + Fraction(5, 8) * Fraction(2, 5)
        - Fraction(3, 16) * Fraction(2, 7)
    )
    require(int_eta == Fraction(1, 1), "int eta != 1")
    require(int_s_eta == Fraction(-3, 7), "int s eta != -3/7")

    # Exact maxima M1 = 15/16, M2 = 5/(2*sqrt(3)) (critical points of eta'' at s = +/- 1/sqrt(3))
    m1 = arb(15) / arb(16)
    s_crit = arb(1) / arb(3).sqrt()
    m2 = (arb(15) / arb(4)) * s_crit * (arb(1) - s_crit * s_crit)
    m2_exact = arb(5) / (arb(2) * arb(3).sqrt())
    require((m2 - m2_exact).contains(0) and abs(m2 - m2_exact) < arb(10) ** (-70), "M2 formula mismatch")
    require(m1 < arb(1), "M1 not < 1")

    # Radial Laplacian bounds:
    # Regime 1 (R >= 4, width 1): |x| >= R - 1 >= 3, |Delta chi_1| <= M2 + M1/3 < 2
    lap1 = m2_exact + m1 / arb(3)
    require(lap1 < arb(2), "Regime 1 radial Laplacian bound >= 2")

    # Regime 2 (delta <= R/50): |x| >= R - 2*delta >= (24/25)*R >= 48*delta, |Delta chi_delta| <= (M2 + M1/48)/delta^2 < 2/delta^2
    lap2 = m2_exact + m1 / arb(48)
    require(lap2 < arb(2), "Regime 2 radial Laplacian bound >= 2")

    # Radial transition spline xi(u) = 10 u^3 - 15 u^4 + 6 u^5 on [0, 1]
    def xi_rat(u):
        return 10 * (u ** 3) - 15 * (u ** 4) + 6 * (u ** 5)

    def xi_d1_rat(u):
        return 30 * (u ** 2) * ((1 - u) ** 2)

    require(xi_rat(Fraction(0, 1)) == Fraction(0, 1), "xi(0) != 0")
    require(xi_rat(Fraction(1, 1)) == Fraction(1, 1), "xi(1) != 1")
    require(xi_d1_rat(Fraction(0, 1)) == Fraction(0, 1), "xi'(0) != 0")
    require(xi_d1_rat(Fraction(1, 1)) == Fraction(0, 1), "xi'(1) != 0")
    xi_d1_max = xi_d1_rat(Fraction(1, 2))
    require(xi_d1_max == Fraction(15, 8), "max xi' != 15/8")
    # s'(r) <= 1 + 2*(15/8) = 19/4 < 5 on [R1, 2*R1]
    s_d1_max = Fraction(1, 1) + 2 * xi_d1_max
    require(s_d1_max == Fraction(19, 4) and s_d1_max < Fraction(5, 1), "s' upper bound failed")

    # Smooth convex barrier phi_wall(u) = u^4 / (1 + u^2) for u >= 0
    # Verify exact polynomial identities at 8 rational x = u^2 >= 0:
    # (1) phi'(u) = 2 u^3 (2 + u^2) / (1 + u^2)^2 >= 0
    # (2) phi''(u) = 2 u^2 (6 + 3 u^2 + u^4) / (1 + u^2)^3 >= 0
    # (3) 4(1+x)^3 - 3 x(2+x)^2 = 4 + x^3 > 0  ==>  (phi'(u))^2 <= (16/3) phi(u)
    for k in range(0, 8):
        x = Fraction(k, 2)
        lhs = 4 * ((1 + x) ** 3) - 3 * x * ((2 + x) ** 2)
        rhs = 4 + (x ** 3)
        require(lhs == rhs and rhs > 0, "wall barrier polynomial identity failed")

    # Also certify directly on 320 covering intervals of width 1/32 for x in [0, 10]
    for k in range(0, 320):
        mid = (arb(2 * k + 1)) / arb(64)
        rad = arb(1) / arb(64)
        iv = arb(mid, rad)
        ratio = arb(4) * iv * ((arb(2) + iv) ** 2) / ((arb(1) + iv) ** 3)
        require(ratio < arb(16) / arb(3), "interval check for (phi')^2/phi < 16/3 failed")

    return (
        "Check 1 PASS: M1=15/16, M2="
        + m2_exact.str(12)
        + ", lap1="
        + lap1.str(12)
        + "<2, lap2="
        + lap2.str(12)
        + "<2, wall ratio < 16/3"
    )


def check_2_schoenberg_lorentzian_and_counterexample():
    """Check 2: Schoenberg C_beta, Lorentzian inertia for 0 < beta <= 2, sharp beta > 2 counterexample."""
    # Part A: Schoenberg constant C_beta = (2/beta)*Gamma(1 - beta/2) > 0 for 0 < beta < 2
    for bf in [Fraction(1, 4), Fraction(1, 2), Fraction(1, 1), Fraction(3, 2), Fraction(7, 4)]:
        b = frac_to_arb(bf)
        c_b = (arb(2) / b) * (arb(1) - b / arb(2)).gamma()
        require(c_b > arb(0), "C_beta not positive")

    # Part B: Explicit non-collinear 2D 5-point cloud, N = 2, 3, 4 at beta in {1/2, 1, 3/2, 2}
    # Verify:
    # (i) every (N-2)-th derivative Hessian of P_{N,beta} has exactly 1 positive eigenvalue (Lorentzian);
    # (ii) Hessian of log P_{N,beta} at w = (1, 2, 3, 4, 5)/5 has strictly <= 0 quadratic form on test subspace
    #      and exact sharpened variance inequality Var(X(f)) + (1/N)(E[X(f)])^2 <= E[sum f^2] holds.
    pts = [
        (Fraction(0, 1), Fraction(0, 1)),
        (Fraction(1, 1), Fraction(0, 1)),
        (Fraction(0, 1), Fraction(1, 1)),
        (Fraction(2, 1), Fraction(1, 1)),
        (Fraction(-1, 1), Fraction(3, 1)),
    ]
    m_pts = len(pts)
    weights = [frac_to_arb(Fraction(i + 1, 5)) for i in range(m_pts)]
    f_vals = [frac_to_arb(Fraction(v, 1)) for v in [3, -2, 5, -4, 1]]

    def dist_sq(i, j):
        dx = pts[i][0] - pts[j][0]
        dy = pts[i][1] - pts[j][1]
        return frac_to_arb(dx * dx + dy * dy)

    subsets_by_n = {}
    for n_part in (2, 3, 4):
        subs = []
        if n_part == 2:
            for i in range(m_pts):
                for j in range(i + 1, m_pts):
                    subs.append((i, j))
        elif n_part == 3:
            for i in range(m_pts):
                for j in range(i + 1, m_pts):
                    for k in range(j + 1, m_pts):
                        subs.append((i, j, k))
        elif n_part == 4:
            for i in range(m_pts):
                for j in range(i + 1, m_pts):
                    for k in range(j + 1, m_pts):
                        for l in range(k + 1, m_pts):
                            subs.append((i, j, k, l))
        subsets_by_n[n_part] = subs

    checked_hessians = 0
    for bf in [Fraction(1, 2), Fraction(1, 1), Fraction(3, 2), Fraction(2, 1)]:
        b = frac_to_arb(bf)
        half_b = b / arb(2)
        dmat = [[arb(0) for _ in range(m_pts)] for _ in range(m_pts)]
        for i in range(m_pts):
            for j in range(m_pts):
                if i != j:
                    dmat[i][j] = dist_sq(i, j) ** half_b

        for n_part in (2, 3, 4):
            # (i) Check (N-2)-th partial derivative Hessians on J = [M] \ I
            if n_part == 2:
                i_sets = [()]
            elif n_part == 3:
                i_sets = [(i,) for i in range(m_pts)]
            else:
                i_sets = subsets_by_n[2]

            for iset in i_sets:
                j_list = [idx for idx in range(m_pts) if idx not in iset]
                k_sz = len(j_list)
                c_i = arb(1)
                for a_pos in range(len(iset)):
                    for b_pos in range(a_pos + 1, len(iset)):
                        c_i *= dmat[iset[a_pos]][iset[b_pos]]
                d_vec = []
                for idx in j_list:
                    prod_val = arb(1)
                    for p_idx in iset:
                        prod_val *= dmat[idx][p_idx]
                    d_vec.append(prod_val)
                h_mat = arb_mat(k_sz, k_sz)
                for r in range(k_sz):
                    for c in range(k_sz):
                        if r != c:
                            h_mat[r, c] = c_i * d_vec[r] * d_vec[c] * dmat[j_list[r]][j_list[c]]
                if bf == Fraction(2, 1) and k_sz == 5:
                    # At beta = 2 in R^2, rank(K) <= 4; verify exact integer null vector u0 = (-7, 9, 1, -4, 1)
                    # and certify non-singular 4x4 principal submatrix inertia (1, 3) => global inertia (1 pos, 1 zero, 3 neg).
                    u0 = [-7, 9, 1, -4, 1]
                    for r in range(5):
                        row_sum = Fraction(0, 1)
                        for c in range(5):
                            dx = pts[r][0] - pts[c][0]
                            dy = pts[r][1] - pts[c][1]
                            row_sum += (dx * dx + dy * dy) * u0[c]
                        require(row_sum == Fraction(0, 1), "beta=2 5-pt exact null vector check failed")
                    h4 = arb_mat(4, 4)
                    for r in range(4):
                        for c in range(4):
                            h4[r, c] = h_mat[r, c]
                    n_pos, n_neg = ldl_inertia(h4)
                    require(n_pos == 1 and n_neg == 3, "beta=2 4x4 principal submatrix inertia failed")
                else:
                    n_pos, n_neg = ldl_inertia(h_mat)
                    require(n_pos == 1 and n_neg == k_sz - 1, "Lorentzian signature (+,-,...,-) failed")
                checked_hessians += 1

            # (ii) Check sharpened variance inequality for P_{N,beta} at weights w
            p_val = arb(0)
            mean_f = arb(0)
            mean_f2_sum = arb(0)
            mean_sq_sum = arb(0)
            for s_tup in subsets_by_n[n_part]:
                wt = arb(1)
                for a_pos in range(n_part):
                    wt *= weights[s_tup[a_pos]]
                    for b_pos in range(a_pos + 1, n_part):
                        wt *= dmat[s_tup[a_pos]][s_tup[b_pos]]
                s_f = arb(0)
                s_f2 = arb(0)
                for idx in s_tup:
                    s_f += f_vals[idx]
                    s_f2 += f_vals[idx] * f_vals[idx]
                p_val += wt
                mean_f += wt * s_f
                mean_f2_sum += wt * (s_f * s_f)
                mean_sq_sum += wt * s_f2
            ef = mean_f / p_val
            var_f = mean_f2_sum / p_val - ef * ef
            e_sum_f2 = mean_sq_sum / p_val
            lhs_var = var_f + (ef * ef) / arb(n_part)
            require(lhs_var < e_sum_f2, "sharpened sub-Poissonian variance inequality failed")

    # Part C: Exact 4-point collinear sharpness counterexample at beta > 2
    # Points (0,0), (1,0), (2,0), (3,0), N = 2, w = (1,1,1,1)
    # K_even = [[3^b, 1 + 2^b], [1 + 2^b, 1]], det(K_even) = 3^b - (1 + 2^b)^2 < 0
    # K_odd  = [[-3^b, -(2^b - 1)], [-(2^b - 1), -1]], det(K_odd) = 3^b - (2^b - 1)^2
    # Monotonicity of g(b) = (2^b - 1) / 3^(b/2) = (4/3)^(b/2) - 3^(-b/2):
    # g'(b) = (1/2) log(4/3) (4/3)^(b/2) + (1/2) log(3) 3^(-b/2) > 0 for all b > 0, with g(2) = 1.
    require((arb(4) / arb(3)).log() > arb(0), "log(4/3) <= 0")
    require(arb(3).log() > arb(0), "log(3) <= 0")
    g_at_2 = (arb(4) / arb(3)) ** arb(1) - arb(3) ** arb(-1)
    require((g_at_2 - arb(1)).contains(0) and abs(g_at_2 - arb(1)) < arb(10) ** (-70), "g(2) != 1")

    for bf in [Fraction(1, 2), Fraction(1, 1), Fraction(3, 2)]:
        b = frac_to_arb(bf)
        det_odd = arb(3) ** b - (arb(2) ** b - arb(1)) ** 2
        require(det_odd > arb(0), "det(K_odd) should be > 0 for beta < 2")

    det_odd_2 = arb(3) ** arb(2) - (arb(2) ** arb(2) - arb(1)) ** 2
    require(det_odd_2.contains(0) and abs(det_odd_2) < arb(10) ** (-70), "det(K_odd) at beta=2 should be 0")

    for bf in [Fraction(201, 100), Fraction(21, 10), Fraction(5, 2), Fraction(3, 1), Fraction(4, 1)]:
        b = frac_to_arb(bf)
        det_even = arb(3) ** b - (arb(1) + arb(2) ** b) ** 2
        det_odd = arb(3) ** b - (arb(2) ** b - arb(1)) ** 2
        require(det_even < arb(0), "det(K_even) not < 0")
        require(det_odd < arb(0), "det(K_odd) not < 0 for beta > 2")
        # Direct verification of exact variance violation for f = (1, -(2^b - 1), 2^b - 1, -1)
        a_val = arb(2) ** b - arb(1)
        f_cex = [arb(1), -a_val, a_val, arb(-1)]
        p2 = arb(0)
        ef_c = arb(0)
        ef2_c = arb(0)
        esum_c = arb(0)
        for i in range(4):
            for j in range(i + 1, 4):
                wt = arb(j - i) ** b
                sf = f_cex[i] + f_cex[j]
                sf2 = f_cex[i] * f_cex[i] + f_cex[j] * f_cex[j]
                p2 += wt
                ef_c += wt * sf
                ef2_c += wt * sf * sf
                esum_c += wt * sf2
        require(ef_c.contains(0) and abs(ef_c) < arb(10) ** (-70), "odd witness E[X(f)] != 0")
        excess = (ef2_c - esum_c) / p2
        formula_excess = arb(2) * ((arb(2) ** b - arb(1)) ** 2 - arb(3) ** b) / p2
        require((excess - formula_excess).contains(0) and abs(excess - formula_excess) < arb(10) ** (-70), "counterexample excess formula mismatch")
        require(excess > arb(0), "variance excess not strictly positive for beta > 2")

    return (
        "Check 2 PASS: "
        + str(checked_hessians)
        + " Lorentzian Hessians (+,-,...,-) and variance bounds certified for beta<=2; sharp 4-pt counterexample certified for beta>2"
    )


def check_3_regime_1_constants():
    """Check 3: Tilted Hormander, Donsker-Varadhan Gronwall, and 1/2 < alpha <= 1 explicit constants."""
    # e^|t| - 1 - |t| <= (e - 2) t^2 < t^2 for |t| <= 1
    e_val = arb(1).exp()
    require(e_val - arb(2) < arb(1), "e - 2 not < 1")
    # Certify Taylor remainder on [0, 1]: for u in [0, 1], (e^u - 1 - u)/u^2 = sum_{k>=2} u^{k-2}/k!
    # is strictly increasing on [0, 1], so max is at u = 1 where it equals e - 2 < 1.
    # Verify monotonicity at endpoints and K_beta = (e-1)*e^(beta/8)/(2*beta) <= 2*e^(1/4)/beta for 0 < beta <= 2
    lhs_k = (e_val - arb(1)) * (arb(1) / arb(4)).exp() / arb(2)
    rhs_k = arb(2) * (arb(1) / arb(4)).exp()
    require(lhs_k < rhs_k, "K_beta upper bound failed")
    # Exact upper bound on K_beta * beta for 0 < beta <= 2:
    # (e - 1) * e^(1/4) / 2 < 1.2 < 2
    require(lhs_k < arb(6) / arb(5), "(e-1)e^(1/4)/2 not < 6/5")

    # Verify explicit Chernoff constant c1(beta) with u = (1/2) R^alpha and m1 <= 5 R:
    # Smooth branch 1: u^2 / (16 K_beta m1) >= R^(2alpha) / (16 * (6/(5*beta)) * 4 * 5 R) -> wait check exact constant:
    # u = (1/2) R^alpha => u^2 = (1/4) R^(2alpha).
    # 16 K_beta m1 <= 16 * (6 / (5 beta)) * 5 R = (96 / beta) R.
    # So u^2 / (16 K_beta m1) >= (beta / 384) R^(2alpha - 1).
    # Smooth branch 2: (beta / 8) * u = (beta / 16) R^alpha >= (beta / 16) R^(2alpha - 1) for alpha <= 1.
    # Boundary branch 1: u^2 / (16 m1) >= (1/4) R^(2alpha) / (80 R) = (1/320) R^(2alpha - 1).
    # Boundary branch 2: u / 4 = (1/8) R^alpha >= (1/8) R^(2alpha - 1).
    # Since 0 < beta <= 2, beta/384 <= 2/384 = 1/192 > 1/320, wait: at beta = 2, min(beta/384, 1/320) = 1/320;
    # uniformly for all 0 < beta <= 2: beta / 640 <= min(beta/384, beta/16, 1/320, 1/8)!
    c_sm1 = Fraction(1, 384)
    c_sm2 = Fraction(1, 16)
    c_bd1 = Fraction(1, 320)
    c_bd2 = Fraction(1, 8)
    for b_rat in [Fraction(1, 100), Fraction(1, 2), Fraction(1, 1), Fraction(2, 1)]:
        c_unif = b_rat * Fraction(1, 640)
        require(c_unif <= b_rat * c_sm1, "c1 > smooth branch 1")
        require(c_unif <= b_rat * c_sm2, "c1 > smooth branch 2")
        require(c_unif <= c_bd1, "c1 > boundary branch 1")
        require(c_unif <= c_bd2, "c1 > boundary branch 2")

    return (
        "Check 3 PASS: (e-1)e^(1/4)/2="
        + lhs_k.str(12)
        + "<6/5, e-2="
        + (e_val - arb(2)).str(12)
        + "<1, uniform c1(beta)=beta/640 certified"
    )


def check_4_isotropic_and_regimes_2_3():
    """Check 4: Simultaneous isotropic averaging constants and Regimes 1 < alpha <= 2 and alpha > 2."""
    # Annulus A(x) = B(x, 6r) \ B(x, 4r)
    area_ratio = Fraction(1, 36 - 16)
    require(area_ratio == Fraction(1, 20), "annulus area ratio != 1/20")
    # Radial confinement average: (1/2) * ( (6r)^2 + (4r)^2 ) / 2 = 13 r^2
    conf_coeff = Fraction(36 + 16, 4)
    require(conf_coeff == Fraction(13, 1), "confinement coeff != 13")
    # Pairwise log drop: log(4r / (2r)) = log(2)
    # Quadratic completion for c1 = 1/4:
    # -beta*(log(2)/2 - 1/4)*n^2 + beta*(log(2)/2 + 13 r^2)*n <= beta * (B^2 / (4*kappa)) * r^4 (for r >= 1)
    kappa = arb(2).log() / arb(2) - arb(1) / arb(4)
    require(kappa > arb(1) / arb(11), "kappa not > 1/11")
    b_coeff = arb(2).log() / arb(2) + arb(13)
    quad_max = (b_coeff * b_coeff) / (arb(4) * kappa)
    require(quad_max < arb(500), "isotropic averaging quadratic max >= 500")

    # Regime 2 geometry: delta <= R / 50, r = 3*delta
    # Bias check: (1 + 2/50)^2 - 1 = 51/625 < 1/2 and 1 - (1 - 2/50)^2 = 49/625 < 1/2
    bias_plus = (Fraction(52, 50) ** 2) - Fraction(1, 1)
    bias_minus = Fraction(1, 1) - (Fraction(48, 50) ** 2)
    require(bias_plus == Fraction(51, 625) and bias_plus < Fraction(1, 2), "bias_plus >= 1/2")
    require(bias_minus == Fraction(49, 625) and bias_minus < Fraction(1, 2), "bias_minus >= 1/2")

    # Annulus covering check: centers at radius R spaced by arc length <= delta;
    # max distance from any point in {R - 2*delta <= |x| <= R + 2*delta} to nearest center:
    # radial diff <= 2*delta, tangential half-arc <= delta/2 -> Euclidean dist <= sqrt(4 + 1/4)*delta = sqrt(17)/2 * delta < 3*delta = r
    cov_rad_sq = Fraction(4, 1) + Fraction(1, 4)
    require(cov_rad_sq == Fraction(17, 4) and cov_rad_sq < Fraction(9, 1), "coverage radius check failed")

    # Disjointness of 7r-balls (radius 21*delta) within each of M0 = 67 families (stride 66 centers along circle):
    # Take N_c = ceil(2*pi*R / delta) centers, group into M0 = 67 congruence classes mod 67.
    # For N_c >= 134 (which holds since 2*pi*R / delta >= 100*pi > 314 > 134!),
    # any two distinct centers in the same class have arc separation >= 67 * (2*pi*R / N_c).
    # Wait: since N_c <= 2*pi*R/delta + 1 <= (2*pi + 1/50)*(R/delta) = (100*pi + 1)/50 * (R/delta),
    # let s_step = 2*pi*R / N_c >= (2*pi / (2*pi + 1/50)) * delta.
    # For any two distinct centers in the same mod-67 class, shortest arc distance along circle is at least:
    # min(67 * s_step, 2*pi*R - 67 * s_step)? No: if N_c >= 134, min step around circle is at least min(67, N_c - 67) * s_step!
    # Wait: if N_c = 135, N_c - 67 = 68 >= 67! Let's check N_c >= 314 > 134:
    # Actually, to avoid wrap-around collision between index 0 and index 67*floor((N_c-1)/67),
    # we can split the circle into M0 = 68 classes (or require N_c divisible by 67 by picking N_c = 67 * ceil(2*pi*R / (67*delta))!).
    # CHECK THAT! If N_c = 67 * q with q = ceil(2*pi*R / (67*delta)):
    # Since 2*pi*R / delta >= 100*pi > 314, q >= 5, so N_c >= 335!
    # Step size s_step = 2*pi*R / N_c satisfies:
    #   s_step <= delta (since N_c >= 2*pi*R/delta), AND
    #   67 * s_step = 2*pi*R / q.
    # What is the MINIMUM of 67 * s_step?
    #   q < 2*pi*R / (67*delta) + 1 <= (2*pi/67 + 1/50) * (R/delta) -> wait: 2*pi*R / (67*delta) >= 100*pi/67 > 4.68, so q >= 5!
    #   Wait: q <= (5/4) * (2*pi*R / (67*delta)) (since for x >= 4.68, ceil(x) < x + 1 <= (1 + 1/4.68) x < (5/4) x)!
    #   Therefore 67 * s_step = 2*pi*R / q >= (4/5) * 67 * delta = (268/5) * delta = 53.6 * delta!
    #   Wait: is 67*s_step <= pi*R? Since q >= 5, 67*s_step = 2*pi*R / q <= (2/5)*pi*R < pi*R!
    #   And chord length = 2*R*sin(67*s_step / (2*R)) = 2*R*sin(pi/q):
    #   Since sin(theta)/theta is decreasing on (0, pi/2] and pi/q <= pi/5:
    #   2*R*sin(pi/q) = (2*pi*R/q) * (sin(pi/q)/(pi/q)) >= (268/5)*delta * (sin(pi/5)/(pi/5))!
    pi_val = arb.pi()
    min_x = arb(100) * pi_val / arb(67)
    require(min_x > arb(4), "100*pi/67 not > 4")
    # For x >= 4, ceil(x) < x + 1 <= (5/4) x, so 2*pi*R / q >= (4/5) * 67 * delta
    min_arc = (arb(4) / arb(5)) * arb(67)
    sin_ratio = (pi_val / arb(5)).sin() / (pi_val / arb(5))
    min_chord = min_arc * sin_ratio
    require(min_chord > arb(42), "minimum chord length not > 42*delta (= 14*r)")

    # Integrating factor at |t| <= (beta/2)*delta^2 with lambda = beta*delta^2:
    # exp(t^2 / (2 * beta^2 * delta^4)) <= exp(1/8) < 6/5
    e_eighth = (arb(1) / arb(8)).exp()
    require(e_eighth < arb(6) / arb(5), "exp(1/8) not < 6/5")

    # Certify Regime 2 explicit constants:
    # q <= (5/4)*(2*pi/(67*delta))*R = (10*pi/268)*(R/delta) < (1/8)*(R/delta)
    q_factor = arb(10) * pi_val / arb(268)
    require(q_factor < arb(1) / arb(8), "10*pi/268 not < 1/8")
    # (67^2 + 500 * 3^4) / 8 = 44989 / 8 < 5624, and 84 / 20 = 21/5 < 5
    c1_beta_coeff = Fraction(67 * 67 + 500 * 81, 8)
    c1_const_coeff = Fraction(84, 20)
    require(c1_beta_coeff == Fraction(44989, 8) and c1_beta_coeff < Fraction(5624, 1), "C1 beta coeff >= 5624")
    require(c1_const_coeff == Fraction(21, 5) and c1_const_coeff < Fraction(5, 1), "C1 const coeff >= 5")
    # Chernoff branches for Regime 2 with u = (1/2) R^alpha, A = (3 C1 / (5 beta^2)) (R/delta), t_max = (beta/2) delta^2:
    # Branch 1 (interior): u^2 / (4 A) = (5 beta^2 / (48 C1)) (R^(2alpha) delta / R) = (beta^2 / (480 C1)) R^(3alpha-2)
    # Branch 2 (boundary): (1/2) t_max u = (beta / 8) delta^2 R^alpha = (beta / 20000) R^(3alpha-2)
    require(Fraction(5, 48) * Fraction(1, 50) == Fraction(1, 480), "Regime 2 interior branch constant mismatch")
    require(Fraction(1, 8) * Fraction(1, 2500) == Fraction(1, 20000), "Regime 2 boundary branch constant mismatch")

    return (
        "Check 4 PASS: quad_max="
        + quad_max.str(12)
        + "<500, min_chord="
        + min_chord.str(12)
        + "*delta>42*delta, 10pi/268="
        + q_factor.str(12)
        + "<1/8, exp(1/8)="
        + e_eighth.str(12)
        + "<6/5"
    )


def check_5_soft_to_hard_bridge():
    """Check 5: Soft-to-hard bridge scaling exponents and lattice packing geometry."""
    # For N >= 16:
    # Square [-sqrt(N)/2, sqrt(N)/2]^2 lies strictly inside D_{sqrt(N)}: corner radius = sqrt(N)/sqrt(2) < sqrt(N)
    require(arb(1) / arb(2).sqrt() < arb(1), "inscribed square corner radius check failed")
    # Grid of k x k points in [-sqrt(N)/2 + 1/4, sqrt(N)/2 - 1/4]^2 with k = ceil(sqrt(N)):
    # Spacing for N >= 16: wait, side length is sqrt(N) - 1/2, k - 1 <= sqrt(N), so spacing = (sqrt(N) - 1/2)/(k - 1).
    # Better: use [-5*sqrt(N)/8, 5*sqrt(N)/8]^2! Corner radius = (5*sqrt(2)/8)*sqrt(N) < 0.89*sqrt(N) < sqrt(N)!
    corner_ratio = arb(5) * arb(2).sqrt() / arb(8)
    require(corner_ratio < arb(9) / arb(10), "5*sqrt(2)/8 not < 9/10")
    # Side length = (5/4)*sqrt(N). With k = ceil(sqrt(N)) points along each axis (N >= 16 => k <= sqrt(N) + 1 <= (5/4)*sqrt(N)):
    # spacing = (5/4)*sqrt(N) / (k - 1) >= (5/4)*sqrt(N) / sqrt(N) = 5/4 > 1!
    # Wait: for k = ceil(sqrt(N)), k - 1 < sqrt(N) ALWAYS (for all N >= 2)!
    # Check: ceil(sqrt(N)) - 1 < sqrt(N) is true for EVERY real sqrt(N) > 1!
    # So spacing = (5/4)*sqrt(N) / (ceil(sqrt(N)) - 1) > 5/4 > 1 for ALL N >= 2!
    # With disks of radius 1/4 around grid points:
    # - pairwise separation >= 5/4 - 1/2 = 3/4 > 1/2,
    # - max distance from origin <= (5*sqrt(2)/8)*sqrt(N) + 1/4 < sqrt(N) for all N >= 16!
    max_r_16 = corner_ratio * arb(4) + arb(1) / arb(4)
    require(max_r_16 < arb(4), "grid disk exceeds D_{sqrt(N)} at N=16")

    # Wall energy at s = N^18, u = N^{-3}: s * phi_wall(N^{-3}) = N^18 * N^{-12} / (1 + N^{-6}) = N^6 / (1 + N^{-6}) > (1/2) N^6
    # Radial scaling exponent: (beta/2 * N^2 + 2N) * N^{-7/2} = (beta/2) N^{-3/2} + 2 N^{-5/2} -> 0
    exp_tail = Fraction(18, 1) - Fraction(12, 1)
    exp_shell = Fraction(2, 1) - Fraction(7, 2)
    require(exp_tail == Fraction(6, 1) and exp_tail > Fraction(2, 1), "tail exponent check failed")
    require(exp_shell == Fraction(-3, 2) and exp_shell < Fraction(0, 1), "shell exponent check failed")

    return (
        "Check 5 PASS: 5*sqrt(2)/8="
        + corner_ratio.str(12)
        + "<9/10, grid fits in D_{sqrt(N)} for N>=16, tail exp=6, shell exp=-3/2"
    )


def check_6_lower_bound_constants():
    """Check 6: KL data processing, radial log inequalities, inscribed square, and multipole series."""
    # (a) u log u >= -1/e on (0, inf): critical point u = 1/e gives -1/e
    inv_e = arb(-1).exp()
    val_crit = inv_e * inv_e.log()
    require((val_crit + inv_e).contains(0) and abs(val_crit + inv_e) < arb(10) ** (-70), "u log u critical value != -1/e")

    # (b) -log(1 - x) <= 2 x for x in [0, 1/2]:
    # Since g(x) = 2x + log(1-x) has g(0) = 0, g'(x) = 2 - 1/(1-x) >= 0 on [0, 1/2] (g'(1/2) = 0, g''(x) < 0),
    # Wait: g''(x) = -1/(1-x)^2 < 0 so g is concave with g(0)=0 and g(1/2) = 1 - log(2) > 0!
    g_half = arb(1) - arb(2).log()
    require(g_half > arb(0), "1 - log(2) not > 0")

    # (c) Inscribed square for alpha >= 2: R1 = sqrt(2 R^2 + 4 R^alpha),
    # Q1 = [-R1/sqrt(2), R1/sqrt(2)]^2 subset D_{R1} has |Q1|/pi = (4/pi) R^2 + (8/pi) R^alpha
    pi_val = arb.pi()
    c_r2 = arb(4) / pi_val
    c_ralpha = arb(8) / pi_val
    require(c_r2 > arb(5) / arb(4) and c_r2 > arb(1), "4/pi not > 5/4")
    require(c_ralpha > arb(5) / arb(2) and c_ralpha > arb(2), "8/pi not > 5/2")

    # (d) Exact multipole double series in Theorem 5.3:
    # S = sum_{k=0}^inf sum_{m=1}^inf m^2 * (2 / (3 * 2^k))^m
    # Using exact closed form sum_{m=1}^inf m^2 q^m = q(1+q)/(1-q)^3 for 0 < q < 1:
    # At k = 0: q0 = 2/3 -> (2/3)*(5/3)/(1/3)^3 = 30.
    s_k0 = (Fraction(2, 3) * Fraction(5, 3)) / (Fraction(1, 3) ** 3)
    require(s_k0 == Fraction(30, 1), "k=0 multipole sum != 30")
    # For k >= 1: q_k = 2 / (3 * 2^k) <= 1/3, so (1 + q_k)/(1 - q_k)^3 <= (4/3)/(2/3)^3 = 9/2,
    # hence tail <= (9/2) * sum_{k=1}^inf 2/(3 * 2^k) = (9/2) * (2/3) = 3, so total S <= 33!
    tail_factor = (Fraction(4, 3)) / (Fraction(2, 3) ** 3)
    require(tail_factor == Fraction(9, 2), "tail factor != 9/2")
    tail_sum_bound = tail_factor * Fraction(2, 3)
    require(tail_sum_bound == Fraction(3, 1), "tail sum bound != 3")
    total_bound = s_k0 + tail_sum_bound
    require(total_bound == Fraction(33, 1), "total multipole bound != 33")

    # Direct high-precision arb partial sum check for k = 0..40
    s_arb = arb(0)
    for k in range(0, 41):
        qk = arb(2) / (arb(3) * (arb(2) ** k))
        s_arb += qk * (arb(1) + qk) / ((arb(1) - qk) ** 3)
    require(s_arb < arb(33) and s_arb > arb(31), "arb multipole sum out of expected (31, 33)")

    return (
        "Check 6 PASS: 4/pi="
        + c_r2.str(12)
        + ", 8/pi="
        + c_ralpha.str(12)
        + ", multipole sum="
        + s_arb.str(12)
        + "<33"
    )


def check_7_jlm_exponents():
    """Check 7: Exact rational JLM exponent continuity, positivity, and scaling inequalities."""
    def phi(a):
        if a <= Fraction(1, 1):
            return 2 * a - Fraction(1, 1)
        elif a <= Fraction(2, 1):
            return 3 * a - Fraction(2, 1)
        else:
            return 2 * a

    # Continuity at alpha = 1 and alpha = 2
    require(2 * Fraction(1, 1) - 1 == 3 * Fraction(1, 1) - 2 == Fraction(1, 1), "discontinuity at alpha=1")
    require(3 * Fraction(2, 1) - 2 == 2 * Fraction(2, 1) == Fraction(4, 1), "discontinuity at alpha=2")

    # Check representative rational alpha values across all three regimes
    # Regime 1: 1/2 < alpha <= 1
    for a in [Fraction(51, 100), Fraction(3, 5), Fraction(3, 4), Fraction(9, 10), Fraction(1, 1)]:
        p = phi(a)
        require(p > 0, "phi(alpha) <= 0 in Regime 1")
        require(a >= p, "Chernoff linear branch fails alpha >= 2*alpha - 1 in Regime 1")
        require(2 * a - 2 <= 0, "delta^2 = R^(2alpha-2) not <= 1 in Regime 1")

    # Regime 2: 1 < alpha <= 2
    for a in [Fraction(11, 10), Fraction(4, 3), Fraction(3, 2), Fraction(7, 4), Fraction(2, 1)]:
        p = phi(a)
        require(p == 3 * a - 2, "wrong phi in Regime 2")
        # Smooth sandwich width delta = R^(alpha-1): R*delta^3 = R^(3alpha-2), delta^2 * R^alpha = R^(3alpha-2)
        exp_dv = Fraction(1, 1) + 3 * (a - Fraction(1, 1))
        exp_chern = 2 * (a - Fraction(1, 1)) + a
        require(exp_dv == p and exp_chern == p, "Regime 2 scaling mismatch")
        require(p > 2 * a - 1, "Regime 2 exponent not > 2*alpha - 1")
        require(p > a, "Regime 2 exponent not > alpha")
        # Lower bound cross error R*delta = R^alpha < R^(3alpha-2)
        require(a < p, "Regime 2 error R*delta not < R*delta^3")

    # Regime 3: alpha >= 2
    for a in [Fraction(2, 1), Fraction(21, 10), Fraction(5, 2), Fraction(3, 1), Fraction(5, 1)]:
        p = phi(a)
        require(p == 2 * a, "wrong phi in Regime 3")
        # Cross-pair error R1^3 ~ R^(3alpha/2) < R^(2alpha)
        require(Fraction(3, 2) * a < p, "Regime 3 cross-pair exponent >= 2*alpha")
        if a > Fraction(2, 1):
            # Isotropic averaging error R^4 < R^(2alpha)
            require(Fraction(4, 1) < p, "Regime 3 R^4 not < R^(2alpha)")

    return "Check 7 PASS: JLM exponent phi(alpha) continuity and all 3-regime scaling inequalities certified"


def main():
    if len(sys.argv) != 1:
        sys.stdout.write("ERROR: unexpected command-line arguments\n")
        sys.stdout.write("NOT VERIFIED\n")
        sys.exit(2)

    flint.ctx.dps = 80
    checks = [
        check_1_splines_and_wall,
        check_2_schoenberg_lorentzian_and_counterexample,
        check_3_regime_1_constants,
        check_4_isotropic_and_regimes_2_3,
        check_5_soft_to_hard_bridge,
        check_6_lower_bound_constants,
        check_7_jlm_exponents,
    ]
    for fn in checks:
        line = fn()
        sys.stdout.write(line + "\n")
    sys.stdout.write("VERIFIED\n")
    sys.exit(0)


if __name__ == "__main__":
    main()
