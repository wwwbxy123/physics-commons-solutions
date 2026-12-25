#!/usr/bin/env python3
"""Standalone exact symbolic and rational verifier for PC-5008.

Uses only Python's standard-library fractions module and SymPy (exact
arithmetic over QQ, QQ(s), and algebraic extensions). No floating-point
arithmetic, no randomness, and no network or external-file access.
"""

from fractions import Fraction
import sympy as sp
from sympy.polys.matrices import DomainMatrix


CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean guard raising RuntimeError when a check does not hold."""
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError(msg)
    CHECK_COUNT += 1


def is_zero_expr(expr):
    """Return True iff rational expression expr has zero numerator and nonzero denominator."""
    num, den = sp.fraction(sp.together(expr))
    if sp.expand(num) != 0:
        return False
    for fac in sp.Mul.make_args(den):
        if isinstance(fac, sp.Pow) and fac.exp.is_integer is True and int(fac.exp) > 0:
            base = fac.base
        else:
            base = fac
        if sp.expand(base) == 0:
            return False
    return True


def is_zero_mat(mat):
    """Return True iff every entry of mat is identically zero."""
    for i in range(mat.rows):
        for j in range(mat.cols):
            if not is_zero_expr(mat[i, j]):
                return False
    return True


def exact_signature(mat):
    """Return exact (n_pos, n_zero, n_neg) of a symmetric rational matrix."""
    require(mat.rows == mat.cols, "signature requires square matrix")
    require(mat == mat.T, "signature requires symmetric matrix")
    lam = sp.Symbol("lam_sig")
    dm = DomainMatrix.from_Matrix(mat).convert_to(sp.QQ)
    coeffs = dm.charpoly()
    deg = len(coeffs) - 1
    poly_expr = sp.Integer(0)
    for idx, cf in enumerate(coeffs):
        exp = deg - idx
        require(exp >= 0, "negative exponent in charpoly")
        poly_expr += sp.Rational(int(cf.numerator), int(cf.denominator)) * lam**exp
    cp = sp.Poly(poly_expr, lam, domain=sp.QQ)
    n_pos = 0
    n_zero = 0
    n_neg = 0
    for fac, mult in cp.factor_list()[1]:
        if fac.degree() == 1 and fac.nth(0) == 0:
            n_zero += int(mult)
        else:
            n_pos += int(mult) * int(sp.count_roots(fac, 0, sp.oo))
            n_neg += int(mult) * int(sp.count_roots(fac, -sp.oo, 0))
    require(n_pos + n_zero + n_neg == mat.rows, "signature count mismatch")
    return (n_pos, n_zero, n_neg)


def leading_term_qq(expr, s):
    """Return (coeff: Fraction, exp: int) of leading term as s -> 0+, or (0, None)."""
    num, den = sp.fraction(sp.cancel(expr))
    require(den != 0, "leading_term_qq zero denominator")
    if num == 0:
        return (Fraction(0, 1), None)
    pn = sp.Poly(num, s, domain=sp.QQ)
    pd = sp.Poly(den, s, domain=sp.QQ)
    nt = min(pn.terms(), key=lambda item: item[0][0])
    dt = min(pd.terms(), key=lambda item: item[0][0])
    cn = Fraction(int(nt[1].p), int(nt[1].q))
    cd = Fraction(int(dt[1].p), int(dt[1].q))
    return (cn / cd, int(nt[0][0]) - int(dt[0][0]))


def leading_term_sym(expr, s):
    """Return (coeff: Expr, exp: int) of leading term in s as s -> 0+."""
    num, den = sp.fraction(sp.together(expr))
    num_e = sp.expand(num)
    den_e = sp.expand(den)
    require(den_e != 0, "leading_term_sym zero denominator")
    if num_e == 0:
        return (sp.Integer(0), None)
    pn = sp.Poly(num_e, s)
    pd = sp.Poly(den_e, s)
    nt = min(pn.terms(), key=lambda item: item[0][0])
    dt = min(pd.terms(), key=lambda item: item[0][0])
    return (nt[1] / dt[1], int(nt[0][0]) - int(dt[0][0]))


def leading_den_free_of(expr, s, sym):
    """Return True iff the lowest-degree s-coefficient of the denominator is nonzero and free of sym."""
    _num, den = sp.fraction(sp.together(expr))
    den_e = sp.expand(den)
    if den_e == 0:
        return False
    pd = sp.Poly(den_e, s)
    dt = min(pd.terms(), key=lambda item: item[0][0])
    return dt[1] != 0 and sym not in dt[1].free_symbols


def inv_over_qq_s(mat, s):
    """Exact matrix inverse over QQ(s) using DomainMatrix."""
    dom = sp.QQ.frac_field(s)
    dm = DomainMatrix.from_Matrix(mat).convert_to(dom)
    return dm.inv().to_Matrix()


def inv_over_frac(mat, syms):
    """Exact matrix inverse over QQ(*syms) using DomainMatrix."""
    dom = sp.QQ.frac_field(*syms)
    dm = DomainMatrix.from_Matrix(mat).convert_to(dom)
    return dm.inv().to_Matrix()


def make_cubic(n, terms):
    """Build (kappa_fn, A_fn, tau_fn, V_fn) from 1-indexed sorted triple dict."""
    def kap(i, j, k):
        key = tuple(sorted((i + 1, j + 1, k + 1)))
        return sp.Integer(terms.get(key, 0))

    def a_mat(t):
        return sp.Matrix(
            n, n,
            lambda i, j: sum(
                (kap(i, j, k) * t[k] for k in range(n)), sp.Integer(0)
            ),
        )

    def tau_vec(t):
        tv = sp.Matrix(t)
        return sp.Rational(1, 2) * (a_mat(t) * tv)

    def vol(t):
        tv = sp.Matrix(t)
        return sp.Rational(1, 6) * (tv.T * a_mat(t) * tv)[0, 0]

    return kap, a_mat, tau_vec, vol


def path_data_qq_s(a_fn, t_list, s):
    """Compute (t, A, tau, V, G, Ginv) along a rational path t(s) over QQ(s)."""
    tv = sp.Matrix(t_list)
    am = a_fn(t_list)
    tau = sp.Rational(1, 2) * (am * tv)
    vol = sp.cancel(sp.Rational(1, 6) * (tv.T * am * tv)[0, 0])
    gm = (tau * tau.T) / vol - am
    ainv = inv_over_qq_s(am, s)
    ginv = (tv * tv.T) / (2 * vol) - ainv
    return tv, am, tau, vol, gm, ginv


def pair_stats(pdata, q_list, w_list, s):
    """Return leading terms of (zq2, zw2, zw2/zq2, cos2, 1-cos2) over QQ(s)."""
    tv, _am, tau, vol, gm, ginv = pdata
    qv = sp.Matrix(q_list)
    wv = sp.Matrix(w_list)
    qtau = (qv.T * tau)[0, 0]
    wt = (wv.T * tv)[0, 0]
    qgq = (qv.T * gm * qv)[0, 0]
    wgw = (wv.T * ginv * wv)[0, 0]
    qw = (qv.T * wv)[0, 0]
    zq2 = sp.cancel(2 * vol * qgq / (qtau * qtau))
    zw2 = sp.cancel(2 * vol * wgw / (wt * wt))
    ratio2 = sp.cancel(zw2 / zq2)
    cos2 = sp.cancel((qw * qw) / (qgq * wgw))
    sin2 = sp.cancel(1 - cos2)
    return {
        "zq2": leading_term_qq(zq2, s),
        "zw2": leading_term_qq(zw2, s),
        "ratio2": leading_term_qq(ratio2, s),
        "cos2": leading_term_qq(cos2, s),
        "sin2": leading_term_qq(sin2, s),
        "cos2_expr": cos2,
        "sin2_expr": sin2,
    }


def check_lt(actual, num, den, exp, label):
    """Verify leading term equals (Fraction(num, den), exp)."""
    expected = (Fraction(num, den), exp)
    require(actual == expected, f"{label}: got {actual}, expected {expected}")


def check_scaled_g_limit(gm, basis_cols, mu_exps, s, expected_diag, label):
    """Verify D(s) B^T G(s) B D(s) -> diag(expected_diag) as s -> 0+."""
    n = len(basis_cols)
    bm = sp.Matrix.hstack(*[sp.Matrix(col) for col in basis_cols])
    require(bm.det() != 0, f"{label}: basis is singular")
    # Substitute s = u^2 so all mu_alpha^{-1/2} = u^{-mu_exp} are integer powers.
    u = sp.Symbol("u_sc")
    gb = bm.T * gm * bm
    for i in range(n):
        for j in range(n):
            entry = gb[i, j].subs({s: u * u}, simultaneous=True) * u ** (
                -(mu_exps[i] + mu_exps[j])
            )
            cf, ex = leading_term_qq(entry, u)
            if i == j:
                require(
                    ex == 0 and cf == expected_diag[i],
                    f"{label} ({i},{j}): got {(cf, ex)}, expected {expected_diag[i]}",
                )
            else:
                require(
                    ex is None or ex > 0,
                    f"{label} ({i},{j}): off-diagonal not o(1), got {(cf, ex)}",
                )


def verify_universal_and_bbhl():
    """Verify Theorem 1 and Proposition 3 (BBHL) exact algebraic identities."""
    # First check H = d^2(-2 ln V)/d tau^2 and H_xi for a general n=2 cubic.
    k0, k1, k2, k3, t1, t2, xi = sp.symbols("k0 k1 k2 k3 t1 t2 xi")
    vol2 = sp.Rational(1, 6) * (
        k0 * t1**3 + 3 * k1 * t1**2 * t2 + 3 * k2 * t1 * t2**2 + k3 * t2**3
    )
    tv2 = sp.Matrix([t1, t2])
    tau2 = sp.Matrix([sp.diff(vol2, t1), sp.diff(vol2, t2)])
    a2 = sp.hessian(vol2, (t1, t2))
    require(is_zero_mat(a2 * tv2 - 2 * tau2), "n=2 Euler A t = 2 tau")
    require(is_zero_expr((tv2.T * tau2)[0, 0] - 3 * vol2), "n=2 Euler t.tau = 3 V")
    a2_inv = inv_over_frac(a2, (k0, k1, k2, k3, t1, t2))
    # dk_xi / d tau = A^{-1} (dk_xi / dt)
    k_xi = -2 * sp.log(vol2 + sp.Rational(1, 2) * xi)
    dk_dt = sp.Matrix([sp.diff(k_xi, t1), sp.diff(k_xi, t2)])
    dk_dtau = a2_inv * dk_dt
    require(
        is_zero_mat(dk_dtau + tv2 / (vol2 + sp.Rational(1, 2) * xi)),
        "n=2 dk_xi/dtau",
    )
    # d^2 k_xi / d tau_i d tau_j = sum_l (d(dk_dtau_i)/dt_l) (A^{-1})_{l j}
    dk_dtau_simp = -tv2 / (vol2 + sp.Rational(1, 2) * xi)
    jac = sp.Matrix(2, 2, lambda i, l: sp.diff(dk_dtau_simp[i], tv2[l]))
    h_xi_direct = jac * a2_inv
    eta2 = xi / (2 * vol2)
    h_xi_formula = (tv2 * tv2.T) / (2 * vol2**2 * (1 + eta2) ** 2) - a2_inv / (
        vol2 * (1 + eta2)
    )
    require(is_zero_mat(h_xi_direct - h_xi_formula), "n=2 BBHL Hessian")

    # Also check n=3 Euler identities for a general 10-parameter cubic.
    ts = sp.symbols("x0 x1 x2")
    ks = {}
    vol3 = sp.Integer(0)
    for i in range(3):
        for j in range(3):
            for k in range(3):
                key = tuple(sorted((i, j, k)))
                if key not in ks:
                    ks[key] = sp.Symbol(f"c_{key[0]}{key[1]}{key[2]}")
                vol3 += sp.Rational(1, 6) * ks[key] * ts[i] * ts[j] * ts[k]
    tv3 = sp.Matrix(ts)
    tau3 = sp.Matrix([sp.diff(vol3, x) for x in ts])
    a3 = sp.hessian(vol3, ts)
    require(is_zero_mat(a3 * tv3 - 2 * tau3), "n=3 Euler A t = 2 tau")
    require(is_zero_expr((tv3.T * tau3)[0, 0] - 3 * vol3), "n=3 Euler t.tau = 3 V")

    # General symmetric A for n = 2 (full 3-param A, general t), and for n = 3, 4
    # in the general Sylvester-diagonalized Lefschetz frame A = diag(6V, -d_1, ...)
    # with t = (1, 0, ...) (plus full 6-param symmetric A and general t for n = 3
    # matrix-inverse and BBHL-inverse identities below, avoiding 15-var GCD blowup).
    gs, ls, eta, scale = sp.symbols("gs ls eta L_sc")

    # Full 6-param symmetric A and general t = (t0, t1, t2) for n = 3 matrix inverses.
    a3_e = {}
    a3_s = []
    for i in range(3):
        for j in range(i, 3):
            sym = sp.Symbol(f"m_{i}{j}")
            a3_s.append(sym)
            a3_e[(i, j)] = sym
            a3_e[(j, i)] = sym
    am_full = sp.Matrix(3, 3, lambda i, j: a3_e[(i, j)])
    tv_full = sp.Matrix(sp.symbols("u0 u1 u2"))
    ainv_full = inv_over_frac(am_full, tuple(a3_s))
    tau_full = sp.Rational(1, 2) * (am_full * tv_full)
    vol_full = sp.Rational(1, 6) * (tv_full.T * am_full * tv_full)[0, 0]
    hm_full = (tv_full * tv_full.T) / (2 * vol_full**2) - ainv_full / vol_full
    hinv_full = tau_full * tau_full.T - vol_full * am_full
    hxi_full = (tv_full * tv_full.T) / (2 * vol_full**2 * (1 + eta) ** 2) - ainv_full / (
        vol_full * (1 + eta)
    )
    hxi_inv_full = (1 + eta) * (2 / (2 - eta) * (tau_full * tau_full.T) - vol_full * am_full)
    for mat_chk, lbl in [
        (hm_full * hinv_full - sp.eye(3), "n=3 full H H^-1 = I"),
        (hxi_full * hxi_inv_full - sp.eye(3), "n=3 full BBHL H_xi H_xi^-1 = I"),
        (hm_full * tau_full - tv_full / vol_full, "n=3 full H tau = t/V"),
    ]:
        for i in range(mat_chk.rows):
            for j in range(mat_chk.cols):
                require(is_zero_expr(mat_chk[i, j]), f"{lbl} ({i},{j})")

    # Also verify Theorem 1(b)-(c) and Proposition 3 for arbitrary n directly in
    # the general 6 scalar invariants (V, qtau, wt, qaq, waiw, qw) implied by
    # A t = 2 tau, t.tau = 3 V, A^-1 tau = t/2.
    vs_i, qt_i, wt_i, qaq_i, waiw_i, qw_i = sp.symbols("Vi qti wti qaqi waiwi qwi")
    qgq_i = qt_i**2 / vs_i - qaq_i
    wgw_i = wt_i**2 / (2 * vs_i) - waiw_i
    zq2_i = 2 * vs_i * qgq_i / qt_i**2
    zw2_i = 2 * vs_i * wgw_i / wt_i**2
    cos2_i = qw_i**2 / (qgq_i * wgw_i)
    require(
        is_zero_expr(
            (zw2_i / zq2_i) * cos2_i
            - (1 - 2 / zq2_i) ** 2 * (qw_i * qt_i / (qaq_i * wt_i)) ** 2
        ),
        "any-n V-free identity",
    )
    a_i = -qaq_i
    eps_i = qt_i**2 / (vs_i * a_i)
    lam_i = qw_i / qaq_i
    # r = w - lam * A q: r.t = wt - 2 lam qt, r^T A^-1 r = waiw - 2 lam qw + lam^2 qaq.
    rt_i = wt_i - 2 * lam_i * qt_i
    rair_i = waiw_i - 2 * lam_i * qw_i + lam_i**2 * qaq_i
    rgr_i = rt_i**2 / (2 * vs_i) - rair_i
    delta_i = a_i * rgr_i / qw_i**2
    cross_i = 2 * qt_i * rt_i / (lam_i * vs_i * a_i)
    require(
        is_zero_expr(1 / cos2_i - (1 + eps_i) * (1 + 2 * eps_i + cross_i + delta_i)),
        "any-n residual identity",
    )
    # w_* = A q => wt = 2 qt, qw = qaq, waiw = qaq.
    sub_ws = {wt_i: 2 * qt_i, qw_i: qaq_i, waiw_i: qaq_i}
    require(
        is_zero_expr(
            (1 / cos2_i).subs(sub_ws, simultaneous=True) - (1 + eps_i) * (1 + 2 * eps_i)
        ),
        "any-n w_* cos^-2",
    )
    require(
        is_zero_expr(
            (zw2_i / zq2_i).subs(sub_ws, simultaneous=True)
            - sp.Rational(1, 4) * (1 + 2 / zq2_i)
        ),
        "any-n w_* ratio^2",
    )
    # w_G = (qt/V) tau - A q => wt = qt, qw = qgq, waiw = 3 qt^2/(2V) - 2 qt^2/V + qaq.
    sub_wg = {
        wt_i: qt_i,
        qw_i: qgq_i,
        waiw_i: -qt_i**2 / (2 * vs_i) + qaq_i,
    }
    require(
        is_zero_expr(cos2_i.subs(sub_wg, simultaneous=True) - 1),
        "any-n w_G cos^2 = 1",
    )
    require(
        is_zero_expr(zw2_i.subs(sub_wg, simultaneous=True) - zq2_i),
        "any-n w_G z_w = z_q",
    )
    require(
        is_zero_expr(
            delta_i.subs(sub_wg, simultaneous=True)
            - eps_i * (3 + 2 * eps_i) / (1 + eps_i)
        ),
        "any-n w_G exact delta",
    )

    for n, mode in ((2, "full"), (2, "sylv"), (3, "sylv"), (4, "sylv")):
        tag = f"n={n} ({mode})"
        if mode == "full":
            a_syms = list(sp.symbols("a2_00 a2_01 a2_11"))
            am = sp.Matrix([[a_syms[0], a_syms[1]], [a_syms[1], a_syms[2]]])
            t_syms = list(sp.symbols("t2_0 t2_1"))
            tv = sp.Matrix(t_syms)
            ainv = inv_over_frac(am, tuple(a_syms))
        else:
            a_syms = [sp.Symbol(f"d{n}_{i}") for i in range(n)]
            am = sp.diag(*([a_syms[0]] + [-a_syms[i] for i in range(1, n)]))
            t_syms = [sp.Symbol(f"t{n}_0")]
            tv = sp.Matrix([t_syms[0]] + [sp.Integer(0)] * (n - 1))
            ainv = sp.diag(*([1 / a_syms[0]] + [-1 / a_syms[i] for i in range(1, n)]))
        q_syms = [sp.Symbol(f"q{n}_{i}") for i in range(n)]
        w_syms = [sp.Symbol(f"w{n}_{i}") for i in range(n)]
        qv = sp.Matrix(q_syms)
        wv = sp.Matrix(w_syms)
        tau = sp.Rational(1, 2) * (am * tv)
        vol = sp.Rational(1, 6) * (tv.T * am * tv)[0, 0]
        hm = (tv * tv.T) / (2 * vol**2) - ainv / vol
        hinv = tau * tau.T - vol * am
        gm = (tau * tau.T) / vol - am
        ginv = (tv * tv.T) / (2 * vol) - ainv
        eye = sp.eye(n)

        require(is_zero_mat(hm * hinv - eye), f"n={n} H H^-1 = I")
        require(is_zero_mat(gm * ginv - eye), f"n={n} G G^-1 = I")
        require(is_zero_mat(gm * tv - tau), f"n={n} G t = tau")
        require(is_zero_expr((tv.T * gm * tv)[0, 0] - 3 * vol), f"n={n} t^T G t = 3V")
        require(is_zero_mat(hm * tau - tv / vol), f"n={n} H tau = t/V")

        # Physical normalization (Reece Eqs. (97), (100), (103)-(105)).
        mpl2 = 4 * sp.pi * vol / (gs**2 * ls**2)
        km = gs**2 * mpl2 / (8 * sp.pi**2) * hm
        kinv = 8 * sp.pi**2 / (gs**2 * mpl2) * hinv
        s_vec = 2 * sp.pi / gs * tau
        tw_dbi = 2 * sp.pi / (gs * ls**2) * (wv.T * tv)[0, 0]
        tw_ks = (2 * sp.pi * wv.T * km * s_vec)[0, 0]
        require(is_zero_expr(tw_dbi - tw_ks), f"n={n} T_w = 2 pi w^T K S")

        qtau = (qv.T * tau)[0, 0]
        wt = (wv.T * tv)[0, 0]
        qaq = (qv.T * am * qv)[0, 0]
        waiw = (wv.T * ainv * wv)[0, 0]
        qw = (qv.T * wv)[0, 0]
        sq = (qv.T * s_vec)[0, 0]
        zq2_phys = mpl2 * (qv.T * kinv * qv)[0, 0] / sq**2
        zw2_phys = mpl2 * 4 * sp.pi**2 * (wv.T * km * wv)[0, 0] / tw_dbi**2
        zq2_form = 2 - 2 * vol * qaq / qtau**2
        zw2_form = 1 - 2 * vol * waiw / wt**2
        require(is_zero_expr(zq2_phys - zq2_form), f"n={n} z_q^2 formula")
        require(is_zero_expr(zw2_phys - zw2_form), f"n={n} z_w^2 formula")

        # Lefschetz orthogonal decomposition.
        qp = qv - (qtau / (3 * vol)) * tv
        wp = wv - (wt / (3 * vol)) * tau
        require(is_zero_expr((qp.T * tau)[0, 0]), f"n={n} q_perp . tau = 0")
        require(is_zero_expr((wp.T * tv)[0, 0]), f"n={n} w_perp . t = 0")
        require(is_zero_expr((tau.T * ainv * wp)[0, 0]), f"n={n} A^-1 w_perp in tau^perp")
        require(is_zero_expr((tv.T * gm * qp)[0, 0]), f"n={n} t^T G q_perp = 0")
        require(is_zero_expr((tau.T * ginv * wp)[0, 0]), f"n={n} tau^T G^-1 w_perp = 0")
        qp_norm2 = -(qp.T * am * qp)[0, 0]
        wp_norm2 = -(wp.T * ainv * wp)[0, 0]
        require(
            is_zero_expr(zq2_form - (sp.Rational(2, 3) + 2 * vol * qp_norm2 / qtau**2)),
            f"n={n} z_q^2 Lefschetz",
        )
        require(
            is_zero_expr(zw2_form - (sp.Rational(2, 3) + 2 * vol * wp_norm2 / wt**2)),
            f"n={n} z_w^2 Lefschetz",
        )
        require(
            is_zero_expr(qw - (qtau * wt / (3 * vol) + (qp.T * wp)[0, 0])),
            f"n={n} q.w Lefschetz",
        )
        if n == 2:
            # dim(tau^perp) = 1 implies rho_perp^2 == 1 identically.
            require(
                is_zero_expr((qp.T * wp)[0, 0] ** 2 - qp_norm2 * wp_norm2),
                "n=2 rho_perp^2 = 1",
            )

        # V-free co-scaling identity, exact residual identity, and special vectors.
        qgq = (qv.T * gm * qv)[0, 0]
        wgw = (wv.T * ginv * wv)[0, 0]
        cos2 = qw**2 / (qgq * wgw)
        lam = qw / qaq
        rv = wv - lam * (am * qv)
        require(is_zero_expr((qv.T * rv)[0, 0]), f"{tag} q.r = 0")
        rt = (rv.T * tv)[0, 0]
        w_star = am * qv
        w_g = gm * qv
        if mode == "full":
            # Verify the exact 6-invariant bridge on the full 3-parameter n=2 matrix.
            require(is_zero_expr(qgq - (qtau**2 / vol - qaq)), f"{tag} qgq bridge")
            require(is_zero_expr(wgw - (wt**2 / (2 * vol) - waiw)), f"{tag} wgw bridge")
            require(is_zero_expr(rt - (wt - 2 * lam * qtau)), f"{tag} r.t bridge")
            require(
                is_zero_expr(
                    (rv.T * ainv * rv)[0, 0] - (waiw - 2 * lam * qw + lam**2 * qaq)
                ),
                f"{tag} r^T A^-1 r bridge",
            )
            require(is_zero_expr((w_star.T * tv)[0, 0] - 2 * qtau), f"{tag} w_*.t bridge")
            require(is_zero_expr((qv.T * w_star)[0, 0] - qaq), f"{tag} q.w_* bridge")
            require(
                is_zero_expr((w_star.T * ainv * w_star)[0, 0] - qaq),
                f"{tag} w_*^T A^-1 w_* bridge",
            )
            require(is_zero_expr((w_g.T * tv)[0, 0] - qtau), f"{tag} w_G.t bridge")
            require(is_zero_expr((qv.T * w_g)[0, 0] - qgq), f"{tag} q.w_G bridge")
            require(
                is_zero_expr(
                    (w_g.T * ainv * w_g)[0, 0] - (-qtau**2 / (2 * vol) + qaq)
                ),
                f"{tag} w_G^T A^-1 w_G bridge",
            )
        else:
            rhs_cosc = (1 - 2 / zq2_form) ** 2 * (qw * qtau / (qaq * wt)) ** 2
            require(
                is_zero_expr((zw2_form / zq2_form) * cos2 - rhs_cosc),
                f"{tag} V-free id",
            )
            a_pos = -qaq
            eps_q = qtau**2 / (vol * a_pos)
            require(
                is_zero_expr(eps_q - 1 / (sp.Rational(1, 2) * zq2_form - 1)),
                f"{tag} eps_q",
            )
            rgr = (rv.T * ginv * rv)[0, 0]
            delta = a_pos * rgr / qw**2
            cross_term = 2 * qtau * rt / (lam * vol * a_pos)
            inv_cos2_rhs = (1 + eps_q) * (1 + 2 * eps_q + cross_term + delta)
            require(is_zero_expr(1 / cos2 - inv_cos2_rhs), f"{tag} residual identity")
            rp = rv - (rt / (3 * vol)) * tau
            require(
                is_zero_expr(rgr - rt**2 / (3 * vol) + (rp.T * ainv * rp)[0, 0]),
                f"{tag} r Cauchy-Schwarz split",
            )
            ws_gw = (w_star.T * ginv * w_star)[0, 0]
            ws_t = (w_star.T * tv)[0, 0]
            ws_q = (qv.T * w_star)[0, 0]
            require(
                is_zero_expr(qgq * ws_gw / ws_q**2 - (1 + eps_q) * (1 + 2 * eps_q)),
                f"{tag} w_* = A q cos^-2",
            )
            require(
                is_zero_expr(
                    (2 * vol * ws_gw / ws_t**2) / zq2_form
                    - sp.Rational(1, 4) * (1 + 2 / zq2_form)
                ),
                f"{tag} w_* = A q ratio^2",
            )
            wg_gw = (w_g.T * ginv * w_g)[0, 0]
            wg_t = (w_g.T * tv)[0, 0]
            wg_q = (qv.T * w_g)[0, 0]
            require(is_zero_expr(wg_q**2 / (qgq * wg_gw) - 1), f"{tag} w_G cos^2 = 1")
            require(
                is_zero_expr(2 * vol * wg_gw / wg_t**2 - zq2_form),
                f"{tag} w_G z_w = z_q",
            )
            r_g = w_g - (wg_q / qaq) * (am * qv)
            delta_g = a_pos * (r_g.T * ginv * r_g)[0, 0] / wg_q**2
            require(
                is_zero_expr(delta_g - eps_q * (3 + 2 * eps_q) / (1 + eps_q)),
                f"{tag} w_G exact delta",
            )

        # BBHL (alpha')^3 identities.
        h_xi = (tv * tv.T) / (2 * vol**2 * (1 + eta) ** 2) - ainv / (vol * (1 + eta))
        h_xi_inv = (1 + eta) * (2 / (2 - eta) * (tau * tau.T) - vol * am)
        gamma = (2 - eta) / (2 * (1 + eta))
        require(is_zero_mat(h_xi * h_xi_inv - eye), f"n={n} BBHL H_xi H_xi^-1 = I")
        require(
            is_zero_mat(h_xi * tau - gamma / (1 + eta) * tv / vol),
            f"n={n} BBHL H_xi tau",
        )
        require(
            is_zero_expr(
                vol**2 * (wv.T * h_xi * wv)[0, 0]
                - (gamma * wt**2 / 3 + vol * wp_norm2) / (1 + eta)
            ),
            f"n={n} BBHL w^T H_xi w Lefschetz",
        )
        require(
            is_zero_expr(
                (qv.T * h_xi_inv * qv)[0, 0]
                - (1 + eta) * (qtau**2 / (3 * gamma) + vol * qp_norm2)
            ),
            f"n={n} BBHL q^T H_xi^-1 q Lefschetz",
        )
        # Scale invariance under t -> L t, A -> L A.
        sub_sc = {sym: scale * sym for sym in a_syms + t_syms}
        require(
            is_zero_expr(zq2_form.subs(sub_sc, simultaneous=True) - zq2_form),
            f"n={n} z_q^2 scale inv",
        )
        require(
            is_zero_expr(zw2_form.subs(sub_sc, simultaneous=True) - zw2_form),
            f"n={n} z_w^2 scale inv",
        )
        if mode == "full":
            require(
                is_zero_expr(qgq.subs(sub_sc, simultaneous=True) - scale * qgq),
                f"{tag} qgq homog 1",
            )
            require(
                is_zero_expr(scale * wgw.subs(sub_sc, simultaneous=True) - wgw),
                f"{tag} wgw homog -1",
            )
        else:
            require(
                is_zero_expr(cos2.subs(sub_sc, simultaneous=True) - cos2),
                f"{tag} cos^2 scale inv",
            )

    # Also verify exact n=4 rational instance (including all identities above).
    _, a4_fn, _, _ = make_cubic(
        4,
        {
            (1, 1, 1): 6, (1, 1, 2): 2, (1, 1, 3): 1, (1, 1, 4): 1,
            (1, 2, 2): -1, (1, 3, 3): -2, (1, 4, 4): -3, (2, 3, 4): 1,
        },
    )
    t4 = sp.Matrix([5, 1, 1, 1])
    a4 = a4_fn(t4)
    require(exact_signature(a4) == (1, 0, 3), "n=4 test signature (1,0,3)")
    tau4 = sp.Rational(1, 2) * (a4 * t4)
    v4 = sp.Rational(1, 6) * (t4.T * a4 * t4)[0, 0]
    a4_inv = DomainMatrix.from_Matrix(a4).convert_to(sp.QQ).inv().to_Matrix()
    h4 = (t4 * t4.T) / (2 * v4**2) - a4_inv / v4
    h4_inv = tau4 * tau4.T - v4 * a4
    require(h4 * h4_inv == sp.eye(4), "n=4 H H^-1 = I")
    require(exact_signature(h4) == (4, 0, 0), "n=4 H positive definite")
    print("[PASS] Section 1: Universal (Theorem 1) and BBHL (Proposition 3) identities")


def verify_general_h11_2():
    """Verify general symbolic h^{1,1}=2 asymptotics (Theorem 4)."""
    c0, c1, c2, c3, s, q0, q1, w0, w1 = sp.symbols("c0 c1 c2 c3 s q0 q1 w0 w1")

    def build_2d(cc0, cc1, cc2, cc3):
        am = sp.Matrix([[cc0 + cc1 * s, cc1 + cc2 * s], [cc1 + cc2 * s, cc2 + cc3 * s]])
        tv = sp.Matrix([1, s])
        tau = sp.Rational(1, 2) * (am * tv)
        vol = sp.Rational(1, 6) * (tv.T * am * tv)[0, 0]
        det_a = am[0, 0] * am[1, 1] - am[0, 1] ** 2
        ainv = sp.Matrix([[am[1, 1], -am[0, 1]], [-am[1, 0], am[0, 0]]]) / det_a
        gm = (tau * tau.T) / vol - am
        ginv = (tv * tv.T) / (2 * vol) - ainv
        return tv, tau, vol, gm, ginv

    # nu = 1: c0 = c1 = 0, c2 > 0.
    tv, tau, vol, gm, ginv = build_2d(0, 0, c2, c3)
    for qv, exp_cf in [(sp.Matrix([1, 0]), 2), (sp.Matrix([q0, q1]), 1)]:
        zq2 = 2 * vol * (qv.T * gm * qv)[0, 0] / (qv.T * tau)[0, 0] ** 2
        cf, ex = leading_term_sym(zq2, s)
        require(ex == 0 and is_zero_expr(cf - exp_cf), f"h11=2 nu=1 zq2 {qv}")

    # nu = 2: c0 = 0, c1 > 0.
    tv, tau, vol, gm, ginv = build_2d(0, c1, c2, c3)
    for qv, exp_cf in [(sp.Matrix([1, 0]), 1), (sp.Matrix([q0, q1]), 2)]:
        zq2 = 2 * vol * (qv.T * gm * qv)[0, 0] / (qv.T * tau)[0, 0] ** 2
        cf, ex = leading_term_sym(zq2, s)
        require(ex == 0 and is_zero_expr(cf - exp_cf), f"h11=2 nu=2 zq2 {qv}")

    # nu = 3, det A_0 = c0*c2 - c1^2 < 0, q = (-c1, c0) in E_perp \ E_ker.
    tv, tau, vol, gm, ginv = build_2d(c0, c1, c2, c3)
    qv = sp.Matrix([-c1, c0])
    qgq = (qv.T * gm * qv)[0, 0]
    zq2 = 2 * vol * qgq / (qv.T * tau)[0, 0] ** 2
    cf, ex = leading_term_sym(zq2, s)
    require(
        ex == -2 and is_zero_expr(cf - c0**2 / (3 * (c1**2 - c0 * c2))),
        "h11=2 3a zq2",
    )
    wv_l = sp.Matrix([0, 1])
    wgw_l = (wv_l.T * ginv * wv_l)[0, 0]
    zw2_l = 2 * vol * wgw_l / (wv_l.T * tv)[0, 0] ** 2
    cf_r, ex_r = leading_term_sym(zw2_l / zq2, s)
    require(ex_r == 0 and is_zero_expr(cf_r - 1), "h11=2 3a ratio^2 -> 1")
    sin2_l = 1 - (qv.T * wv_l)[0, 0] ** 2 / (qgq * wgw_l)
    cf_s, ex_s = leading_term_sym(sin2_l, s)
    require(
        ex_s == 2 and is_zero_expr(cf_s - 8 * (c1**2 - c0 * c2) / c0**2),
        "h11=2 3a sin^2",
    )
    wv_h = sp.Matrix([w0, w1])
    wgw_h = (wv_h.T * ginv * wv_h)[0, 0]
    zw2_h = 2 * vol * wgw_h / (wv_h.T * tv)[0, 0] ** 2
    _, ex_h = leading_term_sym(zw2_h, s)
    require(ex_h == 0, "h11=2 3a heavy w zw2 = Theta(1)")

    # nu = 3, det A_0 = 0 (c2 = c1^2 / c0), q = (-c1, c0) in E_ker.
    tv, tau, vol, gm, ginv = build_2d(c0, c1, c1**2 / c0, c3)
    qgq = (qv.T * gm * qv)[0, 0]
    zq2 = 2 * vol * qgq / (qv.T * tau)[0, 0] ** 2
    cf, ex = leading_term_sym(zq2, s)
    require(
        ex == -3 and is_zero_expr(cf - 4 * c0**3 / (3 * (c1**3 - c0**2 * c3))),
        "h11=2 3b zq2",
    )
    wgw_l = (wv_l.T * ginv * wv_l)[0, 0]
    zw2_l = 2 * vol * wgw_l / (wv_l.T * tv)[0, 0] ** 2
    cf_r, ex_r = leading_term_sym(zw2_l / zq2, s)
    require(ex_r == 0 and is_zero_expr(cf_r - sp.Rational(1, 4)), "h11=2 3b ratio^2 -> 1/4")
    sin2_l = 1 - (qv.T * wv_l)[0, 0] ** 2 / (qgq * wgw_l)
    cf_s, ex_s = leading_term_sym(sin2_l, s)
    require(
        ex_s == 3 and is_zero_expr(cf_s - 9 * (c1**3 - c0**2 * c3) / (2 * c0**3)),
        "h11=2 3b sin^2 = 6/zq2",
    )
    # Heavy w with w0 != 0 and q.w = c0*w1 - c1*w0 != 0.
    wgw_h = (wv_h.T * ginv * wv_h)[0, 0]
    zw2_h = 2 * vol * wgw_h / (wv_h.T * tv)[0, 0] ** 2
    _, ex_h = leading_term_sym(zw2_h, s)
    require(ex_h == -1, "h11=2 3b heavy w zw2 = Theta(s^-1)")
    sin2_h = 1 - (qv.T * wv_h)[0, 0] ** 2 / (qgq * wgw_h)
    _, ex_sh = leading_term_sym(sin2_h, s)
    require(ex_sh == 1, "h11=2 3b heavy w sin^2 = Theta(s)")
    # Orthogonal w = (c0, c1).
    wv_o = sp.Matrix([c0, c1])
    zw2_o = 2 * vol * (wv_o.T * ginv * wv_o)[0, 0] / (wv_o.T * tv)[0, 0] ** 2
    cf_o, ex_o = leading_term_sym(zw2_o, s)
    require(ex_o == 0 and is_zero_expr(cf_o - sp.Rational(2, 3)), "h11=2 3b orth w")

    # Uniqueness of diverging boundary ray: if e1^2 = c * e0^2, e0^2.e1 = lam * e0^3.
    cc, lm = sp.symbols("cc lm")
    # c1 = lm * c0, c2 = cc * c0, c3 = cc * lm * c0, d = (-lm, 1).
    d2_e0 = lm**2 * c0 - 2 * lm * (lm * c0) + cc * c0
    d2_e1 = lm**2 * (lm * c0) - 2 * lm * (cc * c0) + cc * lm * c0
    require(is_zero_expr(d2_e0 - (cc - lm**2) * c0), "unique ray d^2.e0")
    require(is_zero_expr(d2_e1 - lm * (lm**2 - cc) * c0), "unique ray d^2.e1")
    print("[PASS] Section 2: General h^{1,1}=2 symbolic classification (Theorem 4)")


def verify_h11_2_examples():
    """Verify the four explicit h^{1,1}=2 Calabi-Yau threefold examples."""
    s = sp.Symbol("s")

    # Example 1: P^4_{[1,1,1,6,9]}[18], basis (D1, D2) = (L, E = H - 3L).
    # CFKM: H^3=9, H^2 L=3, H L^2=1, L^3=0.
    _, a_hl, _, v_hl = make_cubic(2, {(1, 1, 1): 9, (1, 1, 2): 3, (1, 2, 2): 1})
    t1, t2 = sp.symbols("t1 t2")
    # J = t1 L + t2 (H - 3L) = t2 H + (t1 - 3 t2) L.
    v_reece = sp.Rational(1, 18) * (t1**3 - (t1 - 3 * t2) ** 3)
    require(is_zero_expr(v_hl([t2, t1 - 3 * t2]) - v_reece), "P11169 CFKM = Reece V")
    # Triple intersections in (L, E): L^3=0, L^2 E=1, L E^2=-3, E^3=9.
    _, a_p, _, v_p = make_cubic(2, {(1, 1, 2): 1, (1, 2, 2): -3, (2, 2, 2): 9})
    require(is_zero_expr(v_p([t1, t2]) - v_reece), "P11169 kappa")
    require(exact_signature(a_p([4, 1])) == (1, 0, 1), "P11169 sig")
    pd = path_data_qq_s(a_p, [3 + s, 1], s)
    q = [0, 1]
    st = pair_stats(pd, q, [1, -3], s)
    check_lt(st["zq2"], 36, 1, -3, "P11169 zq2")
    check_lt(st["zw2"], 9, 1, -3, "P11169 (1,-3) zw2")
    check_lt(st["ratio2"], 1, 4, 0, "P11169 (1,-3) ratio2")
    check_lt(st["sin2"], 1, 6, 3, "P11169 (1,-3) sin2")
    st01 = pair_stats(pd, q, [0, 1], s)
    check_lt(st01["zw2"], 1, 1, -1, "P11169 (0,1) zw2")
    check_lt(st01["ratio2"], 1, 36, 2, "P11169 (0,1) ratio2")
    check_lt(st01["sin2"], 2, 3, 1, "P11169 (0,1) sin2")
    st10 = pair_stats(pd, q, [1, 0], s)
    check_lt(st10["zw2"], 2, 3, 0, "P11169 (1,0) zw2")
    require(st10["cos2"] == (Fraction(0, 1), None), "P11169 (1,0) cos2=0")
    # Check T^{(0,1)} / (2 pi f_1) -> sqrt(1/6) M_Pl vs 1/z_{(0,1)} ~ sqrt(s) M_Pl.
    tv, am, tau, vol, gm, ginv = pd
    h_mat = ginv / vol
    t01_over_2pif1_sq = (1 / (2 * vol)) ** 2 / (sp.Rational(1, 2) * h_mat[0, 0])
    t01_over_2pif2_sq = (1 / (2 * vol)) ** 2 / (sp.Rational(1, 2) * h_mat[1, 1])
    check_lt(leading_term_qq(t01_over_2pif1_sq, s), 1, 6, 0, "P11169 T01/(2pi f1)^2")
    check_lt(leading_term_qq(t01_over_2pif2_sq, s), 1, 1, 1, "P11169 T01/(2pi f2)^2")
    # Check A q = s (1, -3) in M, while G q is NOT in +M or -M at small s.
    aq = am * sp.Matrix(q)
    require(is_zero_mat(aq - sp.Matrix([s, -3 * s])), "P11169 A q = s(1,-3)")
    gq = gm * sp.Matrix(q)
    check_lt(leading_term_qq(gq[0], s), -1, 1, 1, "P11169 (Gq)_1 < 0")
    check_lt(leading_term_qq(gq[1] + 3 * gq[0], s), 3, 2, 2, "P11169 (Gq)_2+3(Gq)_1 > 0")
    # Check BBHL at fixed eta = 1/2 preserves rapid alignment of (1,-3).
    eta_val = sp.Rational(1, 2)
    ainv_p = inv_over_qq_s(am, s)
    hxi = (tv * tv.T) / (2 * vol**2 * (1 + eta_val) ** 2) - ainv_p / (vol * (1 + eta_val))
    hxi_inv = (1 + eta_val) * (2 / (2 - eta_val) * (tau * tau.T) - vol * am)
    qv = sp.Matrix([0, 1])
    wv = sp.Matrix([1, -3])
    sin2_xi = 1 - (qv.T * wv)[0, 0] ** 2 / (
        (qv.T * hxi_inv * qv)[0, 0] * (wv.T * hxi * wv)[0, 0]
    )
    check_lt(leading_term_qq(sin2_xi, s), 4, 27, 3, "P11169 BBHL eta=1/2 sin2")
    # nu = 2 ray t = (1, s).
    pd_nu2 = path_data_qq_s(a_p, [1, s], s)
    check_lt(pair_stats(pd_nu2, [0, 1], [0, 1], s)["zq2"], 2, 1, 0, "P11169 nu=2 q=(0,1)")
    check_lt(pair_stats(pd_nu2, [1, 0], [0, 1], s)["zq2"], 1, 1, 0, "P11169 nu=2 q=(1,0)")

    # Example 2: GHMMR App. C.2 (2212.10573 Eqs. (C.4)-(C.10)).
    rays_c2 = sp.Matrix([
        [-1, 0, 0, 0, 1, 2],
        [-1, 0, 0, 1, 0, 0],
        [0, 0, 1, 0, 0, -1],
        [0, 1, 0, 0, 0, -1],
    ])
    glsm_c2 = sp.Matrix([
        [0, 1, 1, 0, -2, 1],
        [1, 0, 0, 1, 1, 0],
    ])
    require((rays_c2 * glsm_c2.T).is_zero_matrix is True, "GHMMR C.2 rays*glsm^T=0")
    _, a_c2, tau_c2, _ = make_cubic(2, {(1, 1, 2): 3, (1, 2, 2): 7, (2, 2, 2): 14})
    require(exact_signature(a_c2([1, 1])) == (1, 0, 1), "GHMMR C.2 sig")
    require(a_c2([0, 1]).det() == -7, "GHMMR C.2 det A_0 = -7")
    # D5 = (-2, 1) shrinks at t1=0; D6 = (1, 0) has volume 7/2 at (0, 1).
    require((sp.Matrix([-2, 1]).T * tau_c2([0, 1]))[0, 0] == 0, "GHMMR C.2 D5 shrinks")
    require(
        (sp.Matrix([1, 0]).T * tau_c2([0, 1]))[0, 0] == sp.Rational(7, 2),
        "GHMMR C.2 D6 vol 7/2",
    )
    require(a_c2([0, 1]) * sp.Matrix([-2, 1]) == sp.Matrix([1, 0]), "GHMMR C.2 D5.J0")
    pd_c2 = path_data_qq_s(a_c2, [s, 1], s)
    st = pair_stats(pd_c2, [-2, 1], [1, 0], s)
    check_lt(st["zq2"], 28, 3, -2, "GHMMR C.2 zq2")
    check_lt(st["zw2"], 28, 3, -2, "GHMMR C.2 (1,0) zw2")
    check_lt(st["ratio2"], 1, 1, 0, "GHMMR C.2 (1,0) ratio2")
    check_lt(st["sin2"], 2, 7, 2, "GHMMR C.2 (1,0) sin2")
    for wh in ([0, 1], [1, 1]):
        sth = pair_stats(pd_c2, [-2, 1], wh, s)
        check_lt(sth["zw2"], 3, 1, 0, f"GHMMR C.2 {wh} zw2")
        check_lt(sth["cos2"], 7, 9, 0, f"GHMMR C.2 {wh} cos2")
    pd_c2_2 = path_data_qq_s(a_c2, [1, s], s)
    check_lt(pair_stats(pd_c2_2, [1, 0], [1, 0], s)["zq2"], 1, 1, 0, "GHMMR C.2 nu=2 D6")
    check_lt(pair_stats(pd_c2_2, [-2, 1], [1, 0], s)["zq2"], 2, 1, 0, "GHMMR C.2 nu=2 D5")

    # Example 3: P^4_{[1,1,2,2,6]}[12], basis (J_T, J_S), J_T^3=4, J_T^2 J_S=2.
    _, a_12, _, _ = make_cubic(2, {(1, 1, 1): 4, (1, 1, 2): 2})
    require(exact_signature(a_12([1, 1])) == (1, 0, 1), "P11226 sig")
    require(a_12([1, 0]).det() == -4, "P11226 det A_0 = -4")
    require(a_12([1, 0]) * sp.Matrix([1, -2]) == sp.Matrix([0, 2]), "P11226 E.J_T")
    pd_12 = path_data_qq_s(a_12, [1, s], s)
    st = pair_stats(pd_12, [1, -2], [0, 1], s)
    check_lt(st["zq2"], 4, 3, -2, "P11226 zq2")
    check_lt(st["ratio2"], 1, 1, 0, "P11226 (0,1) ratio2")
    check_lt(st["sin2"], 2, 1, 2, "P11226 (0,1) sin2")
    st10 = pair_stats(pd_12, [1, -2], [1, 0], s)
    check_lt(st10["zw2"], 1, 1, 0, "P11226 (1,0) zw2")
    check_lt(st10["cos2"], 1, 3, 0, "P11226 (1,0) cos2")
    pd_12_1 = path_data_qq_s(a_12, [s, 1], s)
    check_lt(pair_stats(pd_12_1, [0, 1], [1, 0], s)["zq2"], 2, 1, 0, "P11226 nu=1 J_S")
    check_lt(pair_stats(pd_12_1, [1, -2], [1, 0], s)["zq2"], 1, 1, 0, "P11226 nu=1 E")

    # Example 4: GMSV (2108.08309 Eqs. (7.13)-(7.15), 2505.22713 Sec. 3.6).
    _, a_g1, tau_g1, v_g1 = make_cubic(2, {(1, 1, 1): 5, (1, 1, 2): 4})
    _, a_g2, tau_g2, v_g2 = make_cubic(
        2, {(1, 1, 1): 5, (1, 1, 2): 16, (1, 2, 2): 48, (2, 2, 2): 144}
    )
    x, y = sp.symbols("x y")
    require(
        is_zero_expr(v_g2([x + 4 * y, -y]) - (v_g1([x, y]) - sp.Rational(16, 6) * y**3)),
        "GMSV flop transition",
    )
    require(exact_signature(a_g1([1, 1])) == (1, 0, 1), "GMSV I sig")
    require(exact_signature(a_g2([1, 1])) == (1, 0, 1), "GMSV II sig")
    # Phase II SCFT limit (s, 1), q = (-3, 1).
    require(a_g2([0, 1]).det() == 0, "GMSV II det A_0 = 0")
    pd_g2 = path_data_qq_s(a_g2, [s, 1], s)
    st = pair_stats(pd_g2, [-3, 1], [1, 0], s)
    check_lt(st["zq2"], 576, 1, -3, "GMSV II zq2")
    check_lt(st["zw2"], 144, 1, -3, "GMSV II (1,0) zw2")
    check_lt(st["ratio2"], 1, 4, 0, "GMSV II (1,0) ratio2")
    check_lt(st["sin2"], 1, 96, 3, "GMSV II (1,0) sin2")
    # 1 - cos(phi) = sin^2 / (1 + cos) ~ (1/96)/2 s^3 = s^3/192; (4*sqrt(6))^2 = 96.
    require(4 * 4 * 6 == 96, "GMSV 4*sqrt(6)")
    # Phase II flop wall (1, s): tau(1,0) = (5/2, 8), E_perp = span(16, -5).
    require((sp.Matrix([16, -5]).T * tau_g2([1, 0]))[0, 0] == 0, "GMSV II flop E_perp")
    # In E = cone((-3,1), (4,-1)): (16,-5) = a(-3,1) + b(4,-1) => a=-4, b=1 (mixed signs).
    e_g2 = sp.Matrix([[-3, 4], [1, -1]])
    require(e_g2.inv() * sp.Matrix([16, -5]) == sp.Matrix([-4, 1]), "GMSV II flop not eff")
    # Both generators of E have bounded z_q while flopping curve (0,1) has z_w^2 ~ s^-2.
    pd_g2f = path_data_qq_s(a_g2, [1, s], s)
    st_f = pair_stats(pd_g2f, [-3, 1], [0, 1], s)
    check_lt(st_f["zq2"], 22, 1, 0, "GMSV II flop (-3,1) zq2")
    check_lt(st_f["zw2"], 25, 48, -2, "GMSV II flop (0,1) zw2")
    check_lt(
        pair_stats(pd_g2f, [4, -1], [0, 1], s)["zq2"],
        2, 1, 0, "GMSV II flop (4,-1) zq2",
    )
    # Phase I flop wall (1, s): tau(1,0) = (5/2, 2), E_perp = span(4, -5), E = cone((1,-1),(0,1)).
    e_g1 = sp.Matrix([[1, 0], [-1, 1]])
    require((sp.Matrix([4, -5]).T * tau_g1([1, 0]))[0, 0] == 0, "GMSV I flop E_perp")
    require(e_g1.inv() * sp.Matrix([4, -5]) == sp.Matrix([4, -1]), "GMSV I flop not eff")
    # Phase I nu=1 limit (s, 1).
    pd_g1 = path_data_qq_s(a_g1, [s, 1], s)
    check_lt(pair_stats(pd_g1, [0, 1], [1, 0], s)["zq2"], 2, 1, 0, "GMSV I nu=1 (0,1)")
    check_lt(pair_stats(pd_g1, [1, -1], [1, 0], s)["zq2"], 1, 1, 0, "GMSV I nu=1 (1,-1)")
    print("[PASS] Section 3: Four explicit h^{1,1}=2 CY3 examples")


def verify_kmv():
    """Verify Example 5: KMV (h^{1,1}=3, Phases I and II)."""
    s, x, y, z = sp.symbols("s x y z")
    # Phase I: F = 4/3 X^3 + 3/2 X^2 Y + 1/2 X Y^2 + X^2 Z + X Y Z.
    _, a_k1, _, v_k1 = make_cubic(
        3, {(1, 1, 1): 8, (1, 1, 2): 3, (1, 2, 2): 1, (1, 1, 3): 2, (1, 2, 3): 1}
    )
    # Phase II: F = 4/3 X^3 + 3/2 X^2 Y + 1/2 X Y^2 + 9/2 X^2 Z + 9/2 X Z^2
    #             + 1/2 Y^2 Z + 3/2 Y Z^2 + 3/2 Z^3 + 3 X Y Z.
    _, a_k2, _, v_k2 = make_cubic(
        3,
        {
            (1, 1, 1): 8, (1, 1, 2): 3, (1, 2, 2): 1, (1, 1, 3): 9, (1, 3, 3): 9,
            (2, 2, 3): 1, (2, 3, 3): 3, (3, 3, 3): 9, (1, 2, 3): 3,
        },
    )
    require(
        is_zero_expr(
            v_k2([x + z, y + z, -z]) - (v_k1([x, y, z]) - sp.Rational(1, 6) * z**3)
        ),
        "KMV flop F^(II) = F^(I) - Z^3/6",
    )
    require(exact_signature(a_k1([1, 1, 1])) == (1, 0, 2), "KMV I sig")
    require(exact_signature(a_k2([1, 1, 1])) == (1, 0, 2), "KMV II sig")
    # Divisor map (X,Y,Z) -> (X+Z, Y+Z, -Z): x4=(0,1,-1) -> (-1,0,1), x7=(1,-2,-1) -> (0,-3,1).
    # Phase II (1, s, s), q = (0, -3, 1), Stratum 3b.
    pd = path_data_qq_s(a_k2, [1, s, s], s)
    q = [0, -3, 1]
    require(a_k2([1, 0, 0]) * sp.Matrix(q) == sp.zeros(3, 1), "KMV II q in E_ker")
    require(a_k2([0, 1, 1]) * sp.Matrix(q) == sp.Matrix([0, 1, 0]), "KMV II q.J1")
    for w, zw_e, r_e, s_e in [
        ([0, 1, 0], (8, 1, -3), (1, 4, 0), (3, 16, 3)),
        ([0, 1, 1], (8, 9, -3), (1, 36, 0), (2, 3, 1)),
        ([0, 0, 1], (8, 9, -3), (1, 36, 0), (8, 3, 1)),
    ]:
        st = pair_stats(pd, q, w, s)
        check_lt(st["zq2"], 32, 1, -3, "KMV II (1,s,s) zq2")
        check_lt(st["zw2"], *zw_e, f"KMV II {w} zw2")
        check_lt(st["ratio2"], *r_e, f"KMV II {w} ratio2")
        check_lt(st["sin2"], *s_e, f"KMV II {w} sin2")
    st_ex = pair_stats(pd, q, [0, 1, 3], s)
    check_lt(st_ex["zw2"], 4, 3, -2, "KMV II (0,1,3) zw2")
    require(st_ex["cos2"] == (Fraction(0, 1), None), "KMV II (0,1,3) cos2=0")

    # Phase II (1, s, s^2): (0, 0, 1) aligns and super-scales.
    pd_ms = path_data_qq_s(a_k2, [1, s, s**2], s)
    st_sup = pair_stats(pd_ms, q, [0, 0, 1], s)
    check_lt(st_sup["zq2"], 32, 1, -3, "KMV II (1,s,s^2) zq2")
    check_lt(st_sup["zw2"], 8, 9, -5, "KMV II (1,s,s^2) (0,0,1) zw2")
    check_lt(st_sup["sin2"], 8, 3, 1, "KMV II (1,s,s^2) (0,0,1) sin2")

    # Phase II (s n1, s n2, 1): rank-2 E_ker = span(d4=(-1,0,1), d7=(0,-3,1)).
    d4 = sp.Matrix([-1, 0, 1])
    d7 = sp.Matrix([0, -3, 1])
    require(len(a_k2([0, 0, 1]).nullspace()) == 2, "KMV II rank-2 E_ker")
    require(a_k2([0, 0, 1]) * d4 == sp.zeros(3, 1), "KMV II d4 in E_ker")
    require(a_k2([0, 0, 1]) * d7 == sp.zeros(3, 1), "KMV II d7 in E_ker")
    n1, n2, aa, bb = sp.symbols("n1 n2 aa bb")
    q_ab = aa * d4 + bb * d7
    an = a_k2([n1, n2, 0])
    require(is_zero_expr((d4.T * an * q_ab)[0, 0] + aa * n1), "KMV II d4.q.n = -a n1")
    require(is_zero_expr((d7.T * an * q_ab)[0, 0] + 3 * bb * n2), "KMV II d7.q.n = -3 b n2")

    # Phase I (1, s^2, s), x7 = (1, -2, -1) (dP1, x7^3 = 8): Regime 1, m=1, ell=2.
    pd_i = path_data_qq_s(a_k1, [1, s**2, s], s)
    q_dp1 = [1, -2, -1]
    require(a_k1([1, 0, 0]) * sp.Matrix(q_dp1) == sp.zeros(3, 1), "KMV I dP1.J0=0")
    require(a_k1([0, 0, 1]) * sp.Matrix(q_dp1) == sp.Matrix([0, 1, 0]), "KMV I dP1.J1")
    require(a_k1([0, 1, 0]) * sp.Matrix(q_dp1) == sp.Matrix([0, 1, 1]), "KMV I dP1.J2")
    st_a = pair_stats(pd_i, q_dp1, [0, 1, 0], s)
    check_lt(st_a["zq2"], 16, 3, -5, "KMV I (1,s^2,s) zq2")
    check_lt(st_a["ratio2"], 1, 1, 0, "KMV I (1,s^2,s) (0,1,0) ratio2")
    check_lt(st_a["sin2"], 1, 1, 3, "KMV I (1,s^2,s) (0,1,0) sin2")
    st_b = pair_stats(pd_i, q_dp1, [0, 0, 1], s)
    check_lt(st_b["zw2"], 4, 3, -3, "KMV I (1,s^2,s) (0,0,1) zw2")
    check_lt(st_b["sin2"], 4, 1, 1, "KMV I (1,s^2,s) (0,0,1) sin2")
    # Phase I (1, s n2, s n3): D_q . n = (0, n2 + n3, n2), dim E_ker = 1.
    require(len(a_k1([1, 0, 0]).nullspace()) == 1, "KMV I dim E_ker = 1")
    n3 = sp.Symbol("n3")
    require(
        is_zero_mat(a_k1([0, n2, n3]) * sp.Matrix(q_dp1) - sp.Matrix([0, n2 + n3, n2])),
        "KMV I dP1.n",
    )

    # Phase I (s, 1, s), q = (0, 1, -1) (x4, x4^3 = 0), Stratum 2b.
    pd_2b = path_data_qq_s(a_k1, [s, 1, s], s)
    q_2b = [0, 1, -1]
    require(a_k1([0, 1, 0]) * sp.Matrix([0, 1, 0]) == sp.Matrix([1, 0, 0]), "KMV I J0^2")
    require(a_k1([0, 1, 0]) * sp.Matrix(q_2b) == sp.zeros(3, 1), "KMV I x4 in E_ker")
    require(a_k1([1, 0, 1]) * sp.Matrix(q_2b) == sp.Matrix([2, 0, 1]), "KMV I x4.n")
    for w, r_e, s_e in [
        ([0, 0, 1], (9, 4, 0), (19, 2, 2)),
        ([1, 0, 1], (9, 16, 0), (19, 2, 2)),
        ([2, 0, 1], (1, 4, 0), (27, 2, 2)),
    ]:
        st = pair_stats(pd_2b, q_2b, w, s)
        check_lt(st["zq2"], 4, 9, -2, "KMV I 2b zq2")
        check_lt(st["ratio2"], *r_e, f"KMV I 2b {w} ratio2")
        check_lt(st["sin2"], *s_e, f"KMV I 2b {w} sin2")
    st_h = pair_stats(pd_2b, q_2b, [0, 1, 0], s)
    check_lt(st_h["zw2"], 2, 1, 0, "KMV I 2b (0,1,0) zw2")
    check_lt(st_h["cos2"], 1, 2, 0, "KMV I 2b (0,1,0) cos2")
    print("[PASS] Section 4: Example 5 (KMV, h^{1,1}=3)")


def verify_ghmmr_c3_c4():
    """Verify Example 6 (GHMMR C.4) and Example 7 (GHMMR C.3, non-simplicial)."""
    s = sp.Symbol("s")

    # GHMMR C.4 (2212.10573 Eqs. (C.34)-(C.43)).
    rays_c4 = sp.Matrix([
        [-9, 0, 0, 1, 1, -4, -2],
        [-5, 0, 1, 0, 1, -2, -1],
        [-3, 1, 0, 0, 1, -1, 0],
        [-2, 0, 0, 0, 2, 0, 0],
    ])
    glsm_c4 = sp.Matrix([
        [1, 0, 0, 0, 1, -2, 0],
        [0, 1, 0, 0, 0, 1, -2],
        [0, 0, 1, 2, 0, 0, 1],
    ])
    require((rays_c4 * glsm_c4.T).is_zero_matrix is True, "GHMMR C.4 rays*glsm^T=0")
    _, a_c4, _, _ = make_cubic(
        3, {(1, 2, 3): 1, (2, 2, 3): 2, (1, 3, 3): 2, (2, 3, 3): 4, (3, 3, 3): 8}
    )
    require(exact_signature(a_c4([1, 1, 1])) == (1, 0, 2), "GHMMR C.4 sig")
    d6 = [-2, 1, 0]
    d7 = [0, -2, 1]
    require(a_c4([0, 0, 1]) * sp.Matrix(d7) == sp.zeros(3, 1), "C.4 D7 in E_ker")
    require(a_c4([0, 0, 1]) * sp.Matrix(d6) == sp.Matrix([1, 0, 0]), "C.4 D6.J0")
    require(
        (sp.Matrix(d7).T * a_c4([1, 1, 0]) * sp.Matrix(d6))[0, 0] == 1,
        "C.4 D6.D7.J1 = 1",
    )
    # (s, s, 1), q = D6: Stratum 3a, slow alignment only (no fixed rapid w).
    pd = path_data_qq_s(a_c4, [s, s, 1], s)
    st = pair_stats(pd, d6, [1, 0, 0], s)
    check_lt(st["zq2"], 16, 3, -2, "C.4 (s,s,1) D6 zq2")
    check_lt(st["ratio2"], 1, 1, 0, "C.4 (s,s,1) (1,0,0) ratio2")
    check_lt(st["sin2"], 1, 12, 1, "C.4 (s,s,1) (1,0,0) sin2")

    # (s^3, s, 1), q = D6 + D7 = (-2, -1, 1): Regime 1 reducible scale gap.
    pd_gap = path_data_qq_s(a_c4, [s**3, s, 1], s)
    q_sum = [-2, -1, 1]
    check_scaled_g_limit(
        pd_gap[4],
        [[0, 0, 1], d6, d7],
        [0, 0, 1],
        s,
        [Fraction(4, 1), Fraction(2, 1), Fraction(4, 1)],
        "C.4 (s^3,s,1) scaled G",
    )
    st_100 = pair_stats(pd_gap, q_sum, [1, 0, 0], s)
    check_lt(st_100["zq2"], 16, 3, -4, "C.4 gap zq2")
    check_lt(st_100["zw2"], 16, 3, -6, "C.4 gap (1,0,0) zw2")
    check_lt(st_100["sin2"], 2, 1, 1, "C.4 gap (1,0,0) sin2")
    # Exhaustive check of all possible (j(w), mu_min(w)) for w in R_{>=0}^3 \ {0}:
    # j(w)=0 (w3>0): mu_min = s if w3 != 2*w2 (zw2 ~ s^-1), else 1 (zw2 ~ 1).
    # j(w)=1 (w3=0, w2>0): w.D7 = -2*w2 != 0, so mu_min = s (zw2 ~ s^-3).
    # j(w)=2 (w3=w2=0, w1>0): w.D7 = 0, so mu_min = 1 (zw2 ~ s^-6).
    for w_rep, exp_zw in [
        ([0, 1, 2], 0), ([0, 0, 1], -1), ([0, 1, 0], -3), ([1, 0, 0], -6),
    ]:
        require(
            pair_stats(pd_gap, q_sum, w_rep, s)["zw2"][1] == exp_zw,
            f"C.4 gap {w_rep} exp",
        )
    # Also verify exact symbolic w^T G^-1 w leading term has s^-1 coeff (w3 - 2*w2)^2 / 4.
    w1, w2, w3 = sp.symbols("w1 w2 w3")
    wv = sp.Matrix([w1, w2, w3])
    cf_g, ex_g = leading_term_sym((wv.T * pd_gap[5] * wv)[0, 0], s)
    require(
        ex_g == -1 and is_zero_expr(cf_g - (w3 - 2 * w2) ** 2 / 4),
        "C.4 gap w^T G^-1 w s^-1 coeff",
    )
    # Moduli-dependent rescue: w(s) = (floor(s^-1), 2, 0) = (s^-1 - th, 2, 0), th in [0, 1).
    th = sp.Symbol("th")
    w_res = sp.Matrix([1 / s - th, 2, 0])
    tv, _, tau, vol, gm, ginv = pd_gap
    qv = sp.Matrix(q_sum)
    qgq = (qv.T * gm * qv)[0, 0]
    wgw = (w_res.T * ginv * w_res)[0, 0]
    zq2 = 2 * vol * qgq / (qv.T * tau)[0, 0] ** 2
    zw2 = 2 * vol * wgw / (w_res.T * tv)[0, 0] ** 2
    sin2_res = 1 - (qv.T * w_res)[0, 0] ** 2 / (qgq * wgw)
    cf_r, ex_r = leading_term_sym(zw2 / zq2, s)
    cf_s, ex_s = leading_term_sym(sin2_res, s)
    require(ex_r == 0 and is_zero_expr(cf_r - sp.Rational(1, 4)), "C.4 rescue ratio^2")
    require(
        ex_s == 3 and is_zero_expr(cf_s - 2 * (th + 1) ** 2),
        "C.4 rescue sin^2",
    )
    require(leading_den_free_of(zw2 / zq2, s, th), "C.4 rescue ratio^2 den free of th")
    require(leading_den_free_of(sin2_res, s, th), "C.4 rescue sin^2 den free of th")
    aq_c4 = sp.expand(pd_gap[1] * qv)
    require(
        is_zero_mat(aq_c4 - sp.Matrix([1 + s, 2 * s + s**3, s**3])),
        f"C.4 A(t)q got {list(aq_c4)}",
    )

    # GHMMR C.3 (2212.10573 Eqs. (C.13)-(C.17)), non-simplicial 4-ray cone.
    rays_c3 = sp.Matrix([
        [1, -3, 0, -1, 0, -2, 0],
        [0, 1, 0, -1, 0, -1, 1],
        [0, -2, 0, 1, 1, 0, 0],
        [0, -1, 1, 0, 0, 0, 0],
    ])
    glsm_c3 = sp.Matrix([
        [1, 0, 0, 1, -1, 0, 1],
        [1, 0, 0, -1, 1, 1, 0],
        [3, 1, 1, 0, 2, 0, -1],
    ])
    require((rays_c3 * glsm_c3.T).is_zero_matrix is True, "GHMMR C.3 rays*glsm^T=0")
    _, a_c3, _, _ = make_cubic(
        3,
        {
            (1, 1, 1): 1, (1, 1, 2): 1, (1, 1, 3): 1, (1, 2, 3): 1,
            (1, 3, 3): 1, (2, 2, 2): 1, (2, 3, 3): 1, (1, 2, 2): -1, (2, 2, 3): -1,
        },
    )
    require(exact_signature(a_c3([1, 1, 1])) == (1, 0, 2), "GHMMR C.3 sig")
    mori_c3 = sp.Matrix([[1, 0, 0, 1], [0, 1, 0, -1], [0, 0, 1, 1]])
    krays_c3 = sp.Matrix([[1, 0, 1, 0], [0, 0, 1, 1], [0, 1, 0, 1]])
    pair_c3 = krays_c3.T * mori_c3
    for i in range(4):
        zeros = 0
        for j in range(4):
            require(int(pair_c3[i, j]) >= 0, "C.3 K-M pairing >= 0")
            if int(pair_c3[i, j]) == 0:
                zeros += 1
        require(zeros == 2, "C.3 each K-ray lies on 2 facets")
    # Stratum 2a at J0 = (0, 0, 1), t = (s, s, 1), D4 = (1, -1, 0), D5 = (-1, 1, 2).
    require(
        a_c3([0, 0, 1]) * sp.Matrix([0, 0, 1]) == sp.Matrix([1, 1, 0]),
        "C.3 J0^2 = (1,1,0)",
    )
    require(len(a_c3([0, 0, 1]).nullspace()) == 0, "C.3 E_ker = {0}")
    require(
        sp.Matrix([1, -1, 0]) + sp.Matrix([-1, 1, 2]) == sp.Matrix([0, 0, 2]),
        "C.3 D4 + D5 = 2 J0",
    )
    require(
        a_c3([0, 0, 1]) * sp.Matrix([1, -1, 0]) == sp.Matrix([0, 2, 0]),
        "C.3 D4.J0 = (0,2,0)",
    )
    pd_c3 = path_data_qq_s(a_c3, [s, s, 1], s)
    st_c3_a = pair_stats(pd_c3, [1, -1, 0], [0, 1, 0], s)
    check_lt(st_c3_a["zq2"], 1, 1, -1, "C.3 2a D4 zq2")
    check_lt(st_c3_a["ratio2"], 1, 1, 0, "C.3 2a (0,1,0) ratio2")
    check_lt(st_c3_a["sin2"], 3, 1, 1, "C.3 2a (0,1,0) sin2")
    st_c3_b = pair_stats(pd_c3, [1, -1, 0], [1, 0, 0], s)
    check_lt(st_c3_b["ratio2"], 1, 1, 0, "C.3 2a (1,0,0) ratio2")
    check_lt(st_c3_b["sin2"], 3, 1, 1, "C.3 2a (1,0,0) sin2")
    st_c3_f = pair_stats(pd_c3, [1, -1, 0], [1, 1, 0], s)
    check_lt(st_c3_f["zw2"], 2, 1, 0, "C.3 2a (1,1,0) zw2")
    require(st_c3_f["cos2"] == (Fraction(0, 1), None), "C.3 2a (1,1,0) cos2=0")
    print("[PASS] Section 5: Examples 6 and 7 (GHMMR C.4 and C.3, h^{1,1}=3)")


def cms_monomials(deg, zero_set):
    """Enumerate all Cox monomials of degree deg in CMS vanishing on none of zero_set."""
    d0, d1, d2 = deg
    res = []
    e7_vals = [0] if 7 in zero_set else range(d0 // 3 + 1)
    for e7 in e7_vals:
        e3_vals = [0] if 3 in zero_set else range(d0 - 3 * e7 + 1)
        for e3 in e3_vals:
            e4_vals = [0] if 4 in zero_set else range(d0 - 3 * e7 - e3 + 1)
            for e4 in e4_vals:
                e5 = d0 - 3 * e7 - e3 - e4
                if 5 in zero_set and e5 != 0:
                    continue
                r1 = d1 - 4 * e7 - e3 - e4
                r2 = d2 - 4 * e7 - e3 - e5
                if r1 < 0 or r2 < 0:
                    continue
                for e6 in ([0] if 6 in zero_set else range(min(r1, r2) + 1)):
                    e2 = r1 - e6
                    e1 = r2 - e6
                    if (1 in zero_set and e1 != 0) or (2 in zero_set and e2 != 0):
                        continue
                    res.append((e1, e2, e3, e4, e5, e6, e7))
    return res


def verify_cms():
    """Verify Example 8: CMS (1611.04612 Sec. 3.1, h^{1,1}=3)."""
    s = sp.Symbol("s")
    q_cols = [
        (0, 0, 1), (0, 1, 0), (1, 1, 1), (1, 1, 0),
        (1, 0, 1), (0, 1, 1), (3, 4, 4),
    ]
    require(sp.Matrix([q_cols[5], q_cols[2], q_cols[0]]).det() == -1, "CMS det(D6,D3,D1)")
    require(sp.Matrix([q_cols[0], q_cols[5], q_cols[6]]).det() == -3, "CMS det(D1,D6,D7)")
    require(sp.Matrix([q_cols[0], q_cols[2], q_cols[5]]).det() == 1, "CMS det(1,3,6)")
    require(sp.Matrix([q_cols[3], q_cols[4], q_cols[5]]).det() == -2, "CMS det(4,5,6)")

    # Volume in integral basis (D6, D3, D1):
    # V = u1 u2^2 + (1/6) u2^3 + (1/2) u2^2 u3 - (1/2) u2 u3^2 + (1/6) u3^3.
    _, a_cms, _, v_cms = make_cubic(
        3, {(1, 2, 2): 2, (2, 2, 2): 1, (2, 2, 3): 1, (2, 3, 3): -1, (3, 3, 3): 1}
    )
    # Match Eq. (3.5): J = t1 D1 + t6 D6 + t7 D7 with D7 = 3 D3 + D6.
    t1, t6, t7, ts, tb, tf = sp.symbols("t1 t6 t7 ts tb tf")
    v_35 = (
        sp.Rational(27, 2) * t7**3 + 9 * t7**2 * t6
        + sp.Rational(9, 2) * t7**2 * t1 - sp.Rational(3, 2) * t7 * t1**2
        + sp.Rational(1, 6) * t1**3
    )
    require(is_zero_expr(v_cms([t6 + t7, 3 * t7, t1]) - v_35), "CMS Eq. (3.5)")
    # Match Eq. (3.9): Dx = D7 - 2 D6 + 3 D1 = -D6 + 3 D3 + 3 D1.
    require(
        is_zero_expr(v_cms([tb - tf, 3 * tf, ts + 3 * tf]) - (9 * tb * tf**2 + sp.Rational(1, 6) * ts**3)),
        "CMS Eq. (3.9)",
    )
    # Coordinate divisors in basis (D6, D3, D1), checking GLSM charges and Table 1.
    divs = {
        1: sp.Matrix([0, 0, 1]),
        2: sp.Matrix([1, 0, -1]),
        3: sp.Matrix([0, 1, 0]),
        4: sp.Matrix([0, 1, -1]),
        5: sp.Matrix([-1, 1, 1]),
        6: sp.Matrix([1, 0, 0]),
        7: sp.Matrix([1, 3, 0]),
    }
    b_mat = sp.Matrix([q_cols[5], q_cols[2], q_cols[0]]).T
    for idx, qcol in enumerate(q_cols, start=1):
        require(b_mat * divs[idx] == sp.Matrix(qcol), f"CMS D{idx} charge")
    tab1 = {
        1: [1, -1, -1, -2, 0, 0, -3],
        2: [1, -1, -1, -2, 0, 0, -3],
        4: [4, -2, -2, -6, 0, 2, -4],
        5: [0, 2, -2, -2, -4, 2, -4],
        6: [0, 0, 0, 0, 0, 0, 0],
    }
    for r_idx, row in tab1.items():
        dr = divs[r_idx]
        got = [int((dr.T * a_cms(divs[c_idx]) * dr)[0, 0]) for c_idx in range(1, 8)]
        require(got == row, f"CMS Table 1 D{r_idx}^2: {got}")
    require(
        int((divs[1].T * a_cms(divs[2]) * divs[3])[0, 0]) == 1,
        "CMS D1.D2.D3 = 1",
    )
    require(exact_signature(a_cms([1, 2, 1])) == (1, 0, 2), "CMS sig")

    # Exhaustive Cox-monomial base-locus proof over all 2^7 = 128 vanishing sets.
    sr = [frozenset(x) for x in ({1, 5}, {1, 6, 7}, {2, 3, 4}, {2, 6, 7}, {3, 4, 5})]
    require(cms_monomials((6, 8, 8), {1, 6}) == [(0, 0, 0, 0, 0, 0, 2)], "CMS P|{1,6}")
    require(cms_monomials((6, 8, 8), {2, 6}) == [(0, 0, 0, 0, 0, 0, 2)], "CMS P|{2,6}")
    require(
        set(cms_monomials((6, 8, 8), {1, 2, 3}))
        == {(0, 0, 0, 3, 3, 5, 0), (0, 0, 0, 0, 0, 0, 2)},
        "CMS P|{1,2,3}",
    )
    empty_on_x = sr + [frozenset({1, 6}), frozenset({2, 6})]

    def surviving_base_sets(deg):
        mons = cms_monomials(deg, set())
        surv = []
        for mask in range(128):
            zset = frozenset(i + 1 for i in range(7) if (mask >> i) & 1)
            if any(g.issubset(zset) for g in empty_on_x):
                continue
            if all(any(m[i] > 0 and (i + 1) in zset for i in range(7)) for m in mons):
                surv.append(zset)
        return surv

    require(surviving_base_sets((0, 1, 1)) == [], "CMS |D6| BPF on X")
    require(surviving_base_sets((1, 1, 2)) == [], "CMS |D3+D1| BPF on X")
    require(
        set(surviving_base_sets((1, 1, 1)))
        == {frozenset({1, 2, 3}), frozenset({1, 2, 3, 7})},
        "CMS |D3| base locus subset {1,2,3}",
    )
    # Check all SR-allowed 4-cones of the ambient toric fourfold: only (1,2,3,6) and (1,2,3,7)
    # are non-smooth (isolated Z_5 and Z_2 points, both missed by generic X).
    cones_4 = []
    sing_4 = {}
    for mask in range(128):
        if mask.bit_count() != 4:
            continue
        cset = frozenset(i + 1 for i in range(7) if (mask >> i) & 1)
        if any(g.issubset(cset) for g in sr):
            continue
        cones_4.append(tuple(sorted(cset)))
        comp = [q_cols[i] for i in range(7) if not ((mask >> i) & 1)]
        det_c = int(sp.Matrix(comp).det())
        if abs(det_c) != 1:
            sing_4[tuple(sorted(cset))] = det_c
    require(len(cones_4) == 13, "CMS 13 maximal 4-cones")
    require(sing_4 == {(1, 2, 3, 6): -5, (1, 2, 3, 7): -2}, "CMS singular 4-cones")
    require(
        cms_monomials((6, 8, 8), {1, 2, 3, 6}) == [(0, 0, 0, 0, 0, 0, 2)],
        "CMS P|{1,2,3,6} = a x7^2",
    )
    require(
        cms_monomials((6, 8, 8), {1, 2, 3, 7}) == [(0, 0, 0, 3, 3, 5, 0)],
        "CMS P|{1,2,3,7} = b x4^3 x5^3 x6^5",
    )
    # Chart {x1=x3=x6=1} avoids all SR sets, and P|{x2=0} contains x7^2, x3^6 x6^2, x1^6 x4^6 x6^2.
    require(
        all(not g.issubset(frozenset({2, 4, 5, 7})) for g in sr),
        "CMS chart {1,3,6} smooth C^4",
    )
    p_d2 = set(cms_monomials((6, 8, 8), {2}))
    for mon in [(0, 0, 0, 0, 0, 0, 2), (0, 0, 6, 0, 0, 2, 0), (6, 0, 0, 6, 0, 2, 0)]:
        require(mon in p_d2, f"CMS P|D2 contains {mon}")
    require(max(m[6] for m in p_d2) == 2, "CMS P|D2 deg_x7 = 2")
    require([m for m in p_d2 if m[6] == 2] == [(0, 0, 0, 0, 0, 0, 2)], "CMS P|D2 x7^2 unique")
    require(max(m[3] for m in p_d2 if m[4] == 0 and m[6] == 0) == 6, "CMS P|D2 deg_x4 = 6")
    require(
        max((m[3] for m in p_d2 if m[4] == 0 and m[6] == 1), default=0) <= 3,
        "CMS P|D2 B deg_x4 <= 3",
    )
    for pair_z in ({1, 2}, {2, 3}, {2, 4}, {3, 5}):
        require(
            all(not g.issubset(frozenset(pair_z)) for g in sr),
            f"CMS {sorted(pair_z)} not in SR",
        )
        require(
            (0, 0, 0, 0, 0, 0, 2) in cms_monomials((6, 8, 8), pair_z),
            f"CMS x7^2 in P|{sorted(pair_z)}",
        )
    x4 = sp.Symbol("x4")
    require(sp.discriminant(sp.Poly(-4 * (x4**6 + 1), x4)) != 0, "CMS D2 disc != 0")

    # Three effective intersection curves dual to (D6, D3+D1, D3).
    c_35 = a_cms(divs[3]) * divs[5]
    c_24 = a_cms(divs[2]) * divs[4]
    c_12 = a_cms(divs[1]) * divs[2]
    require(c_35 == sp.Matrix([2, 0, 0]), "CMS D3.D5 = (2,0,0)")
    require(c_24 == sp.Matrix([0, 0, 2]), "CMS D2.D4 = (0,0,2)")
    require(c_12 == sp.Matrix([0, 1, -1]), "CMS D1.D2 = (0,1,-1)")
    k_cms = sp.Matrix.hstack(divs[6], divs[3] + divs[1], divs[3])
    c_cms = sp.Matrix.hstack(c_35, c_24, c_12)
    require(k_cms.T * c_cms == sp.diag(2, 2, 1), "CMS K-M diagonal pairing")

    # Stratum (1): J = D6 + s(D3+D1) + s D3 = (1, 2s, s), q = D1 = (0, 0, 1).
    pd1 = path_data_qq_s(a_cms, [1, 2 * s, s], s)
    for w in ([0, 1, -1], [0, 0, 2]):
        st = pair_stats(pd1, [0, 0, 1], w, s)
        check_lt(st["zq2"], 32, 1, -1, "CMS S1 D1 zq2")
        check_lt(st["ratio2"], 1, 4, 0, f"CMS S1 {w} ratio2")
        check_lt(st["sin2"], 3, 16, 1, f"CMS S1 {w} sin2")
    st_020 = pair_stats(pd1, [0, 0, 1], [0, 2, 0], s)
    check_lt(st_020["zw2"], 1, 1, 0, "CMS S1 (0,2,0) zw2")
    require(st_020["cos2"] == (Fraction(0, 1), None), "CMS S1 (0,2,0) cos2=0")
    st_202 = pair_stats(pd1, [0, 0, 1], [2, 0, 2], s)
    check_lt(st_202["cos2"], 4, 1, 1, "CMS S1 (2,0,2) cos2")

    # Regime 3A prime-divisor scale gap: J = D6 + s^2(D3+D1) + s^3 D3, q = D2 = (1,0,-1).
    pd_gap = path_data_qq_s(a_cms, [1, s**2 + s**3, s**2], s)
    check_scaled_g_limit(
        pd_gap[4],
        [[0, 1, 1], [1, 0, 0], [0, 0, 1]],
        [0, 4, 3],
        s,
        [Fraction(2, 1), Fraction(1, 1), Fraction(1, 1)],
        "CMS 3A gap scaled G",
    )
    st_d2 = pair_stats(pd_gap, [1, 0, -1], [0, 1, -1], s)
    check_lt(st_d2["zq2"], 2, 1, -1, "CMS 3A D2 zq2")
    check_lt(st_d2["zw2"], 2, 1, -5, "CMS 3A (0,1,-1) zw2")
    check_lt(st_d2["sin2"], 1, 1, 1, "CMS 3A (0,1,-1) sin2")
    # Exhaustive representatives of w = a(1,0,0) + b(0,0,1) + c(0,1,-1) in NE_bar \ {0}:
    # a > 0 (j=0, w.D6=a>0): mu_min = s^4, zw2 ~ s^4/(1*s^4) = 1.
    # a = 0, b > 0, b != c (j=1, w.D1=b-c!=0): mu_min = s^3, zw2 ~ s^4/(s^4*s^3) = s^-3.
    # a = 0, b = c > 0 (j=1, w.D1=0): mu_min = 1, zw2 ~ s^4/(s^4*1) = 1.
    # a = b = 0, c > 0 (j=2, w.D1=-c!=0): mu_min = s^3, zw2 ~ s^4/(s^6*s^3) = s^-5.
    for w_rep, exp_zw in [
        ([1, 0, 0], 0), ([1, 0, 1], 0), ([0, 0, 1], -3), ([0, 1, 0], 0), ([0, 1, -1], -5),
    ]:
        require(
            pair_stats(pd_gap, [1, 0, -1], w_rep, s)["zw2"][1] == exp_zw,
            f"CMS 3A gap {w_rep} exp",
        )
    # Moduli-dependent rescue for D2: w(s) = m*(0,2,0) + (0,0,2) with m = floor(s^-1).
    # Note (0,2,0) = D2.D4 + 2*(D1.D2) in NE_Z(X) and (0,0,2) = D2.D4 in NE_Z(X).
    th = sp.Symbol("th")
    w_res = (1 / s - th) * sp.Matrix([0, 2, 0]) + sp.Matrix([0, 0, 2])
    tv, _, tau, vol, gm, ginv = pd_gap
    qv = sp.Matrix([1, 0, -1])
    qgq = (qv.T * gm * qv)[0, 0]
    wgw = (w_res.T * ginv * w_res)[0, 0]
    zq2 = 2 * vol * qgq / (qv.T * tau)[0, 0] ** 2
    zw2 = 2 * vol * wgw / (w_res.T * tv)[0, 0] ** 2
    require(c_24 + 2 * c_12 == sp.Matrix([0, 2, 0]), "CMS (0,2,0) in NE_Z")
    require(
        is_zero_mat(pd_gap[1] * qv - sp.Matrix([0, 2 * s**2 + s**3, s**3])),
        "CMS A(t) D2",
    )
    sin2_res = 1 - (qv.T * w_res)[0, 0] ** 2 / (qgq * wgw)
    cf_r, ex_r = leading_term_sym(zw2 / zq2, s)
    cf_s, ex_s = leading_term_sym(sin2_res, s)
    require(ex_r == 0 and is_zero_expr(cf_r - sp.Rational(1, 1)), "CMS D2 rescue ratio^2")
    require(ex_s == 1 and is_zero_expr(cf_s - sp.Rational(3, 2)), "CMS D2 rescue sin^2")
    require(leading_den_free_of(zw2 / zq2, s, th), "CMS D2 rescue ratio^2 den free of th")
    require(leading_den_free_of(sin2_res, s, th), "CMS D2 rescue sin^2 den free of th")

    # Regime 3A E_0-crossing: J = D6 + s^2(D3+D1) + s^a D3, q = D1, w = (2, 0, 2).
    for a_exp, cos_e, sin_e, zw_e in [
        (3, (1, 1, 1), (1, 1, 0), (2, 1, 0)),
        (4, (1, 2, 0), (1, 2, 0), (4, 1, 0)),
        (5, (1, 1, 0), (1, 1, 1), (2, 1, -1)),
    ]:
        pda = path_data_qq_s(a_cms, [1, s**2 + s**a_exp, s**2], s)
        sta = pair_stats(pda, [0, 0, 1], [2, 0, 2], s)
        check_lt(sta["cos2"], *cos_e, f"CMS cross a={a_exp} cos2")
        check_lt(sta["sin2"], *sin_e, f"CMS cross a={a_exp} sin2")
        check_lt(sta["zw2"], *zw_e, f"CMS cross a={a_exp} zw2")
        if a_exp == 5:
            check_lt(sta["zq2"], 8, 1, -11, "CMS cross a=5 zq2")
    print("[PASS] Section 6: Example 8 (CMS, h^{1,1}=3, incl. K-cone and D2 primality)")


def verify_bmm():
    """Verify Example 9: BMM (2505.05558 Sec. 6.2, h^{1,1}=5)."""
    s = sp.Symbol("s")
    rays = sp.Matrix([
        [-1, 1, 0, 0], [0, -1, 0, 0], [1, 0, 0, 0],
        [-1, 0, 0, 0], [0, 1, 0, 0], [-1, 1, 1, 0],
        [0, 0, -1, -1], [-2, 0, 0, 1], [0, 0, 0, -1],
    ])
    glsm = sp.Matrix([
        [1, -1, -1, 0, 1], [0, 0, 0, 0, 1], [1, 0, 0, 0, 0],
        [0, 0, 1, -2, -1], [-1, 0, 1, 0, 0], [0, 1, 0, 0, 0],
        [0, 1, 0, 0, 0], [0, 0, 0, 1, 0], [0, -1, 0, 1, 0],
    ])
    require((rays.T * glsm).is_zero_matrix is True, "BMM rays^T * glsm = 0")
    require(rays.extract([2, 4, 5, 8], [0, 1, 2, 3]).det() == -1, "BMM rays unimodular")
    require(
        glsm.extract([2, 5, 4, 7, 1], [0, 1, 2, 3, 4]).det() == 1,
        "BMM glsm unimodular",
    )
    require(
        glsm.T * sp.ones(9, 1) == sp.Matrix([1, 0, 1, 0, 1]),
        "BMM -K_V = (1,0,1,0,1)",
    )
    # Fan-level disjointness: v3 + v4 = 0 (opposite rays) and v4 + v5 = v1 (ray in rel. int.).
    require(rays.row(2) + rays.row(3) == sp.zeros(1, 4), "BMM v3 + v4 = 0")
    require(rays.row(3) + rays.row(4) == rays.row(0), "BMM v4 + v5 = v1")
    terms = {
        (1, 1, 1): 16, (1, 1, 2): 4, (1, 1, 3): 30, (1, 1, 4): 6, (1, 1, 5): 18,
        (1, 2, 3): 8, (1, 2, 4): 2, (1, 2, 5): 4, (1, 3, 3): 40, (1, 3, 4): 11,
        (1, 3, 5): 18, (1, 4, 4): 2, (1, 4, 5): 7, (1, 5, 5): 4, (2, 3, 3): 10,
        (2, 3, 4): 3, (2, 3, 5): 4, (2, 4, 5): 2, (3, 3, 3): 44, (3, 3, 4): 13,
        (3, 3, 5): 18, (3, 4, 4): 3, (3, 4, 5): 7, (3, 5, 5): 4, (4, 4, 5): 2,
        (4, 5, 5): 2,
    }
    _, a_bmm, _, _ = make_cubic(5, terms)
    require(exact_signature(a_bmm([1, 1, 1, 1, 1])) == (1, 0, 4), "BMM sig (1,0,4)")
    for i in range(9):
        di = glsm.row(i).T
        for a_idx in range(5):
            ea = [1 if k == a_idx else 0 for k in range(5)]
            prod = a_bmm(ea) * di
            require(all(int(prod[k]) >= 0 for k in range(5)), f"BMM D{i+1}.J{a_idx+1}>=0")

    # Exact enumeration of P|_{x4=0}: <m, v4> = -1 => m0 = 1;
    # v2, v5 => -1 <= m1 <= 1; v8, v9 => m3 = 1; v1 => m1 >= 0; v6, v7 => -m1 <= m2 <= 0.
    p_x4 = []
    for m1 in (0, 1):
        for m2 in range(-m1, 1):
            mv = (1, m1, m2, 1)
            exps = tuple(sum(mv[k] * int(rays[i, k]) for k in range(4)) + 1 for i in range(9))
            require(all(e >= 0 for e in exps) and exps[3] == 0, "BMM P|x4 valid")
            p_x4.append(exps)
    require(
        set(p_x4) == {
            (0, 1, 2, 0, 1, 0, 0, 0, 0),
            (1, 0, 2, 0, 2, 0, 1, 0, 0),
            (1, 0, 2, 0, 2, 1, 0, 0, 0),
        },
        "BMM P|x4 = x3^2 x5 s0",
    )
    # Check each quotient by x3^2 x5 has GLSM class J5 = (0,0,0,0,1).
    for exps in p_x4:
        q_exps = list(exps)
        q_exps[2] -= 2
        q_exps[4] -= 1
        require(glsm.T * sp.Matrix(q_exps) == sp.Matrix([0, 0, 0, 0, 1]), "BMM s0 in |J5|")
    d1 = [1, -1, -1, 0, 1]
    d2 = [0, 0, 0, 0, 1]
    d4 = [0, 0, 1, -2, -1]
    d5 = [-1, 0, 1, 0, 0]
    require(a_bmm(d4) * sp.Matrix([1, 0, 0, 0, 0]) == sp.zeros(5, 1), "BMM D4.D3 = 0")
    require(a_bmm(d4) * sp.Matrix(d5) == sp.zeros(5, 1), "BMM D4.D5 = 0")
    require(
        all(int(x) >= 0 for x in glsm * sp.Matrix([1, 0, 1, 0, 0])),
        "BMM (1,0,1,0,0) >= 0 on all toric D_i",
    )
    require(
        int(((sp.Matrix(d2) - sp.Matrix(d4)).T * sp.Matrix([1, 0, 1, 0, 0]))[0, 0]) == -1,
        "BMM (J5-D4).(1,0,1,0,0) = -1",
    )

    # Linear limit t = (s, s, s, s, 1): J0 = J5, nu = 2.
    pd5 = path_data_qq_s(a_bmm, [s, s, s, s, 1], s)
    k5 = a_bmm([0, 0, 0, 0, 1])
    require(k5 * sp.Matrix(d2) == sp.Matrix([4, 0, 4, 2, 0]), "BMM J5^2")
    require(k5 * sp.Matrix(d5) == sp.zeros(5, 1), "BMM D5 in ker K5")
    require(k5 * sp.Matrix(d1) == sp.zeros(5, 1), "BMM D1 in ker K5")
    require(len(k5.nullspace()) == 2, "BMM dim ker K5 = 2")
    # Stratum 2a: D4.
    for w, r_e, s_e in [
        ([0, 0, 0, 1, 0], (1, 1, 0), (3, 20, 1)),
        ([1, 0, 1, 0, 0], (1, 16, 0), (33, 20, 1)),
        ([1, 0, 1, 1, 0], (1, 36, 0), (73, 20, 1)),
    ]:
        st = pair_stats(pd5, d4, w, s)
        check_lt(st["zq2"], 20, 1, -1, "BMM 2a D4 zq2")
        check_lt(st["ratio2"], *r_e, f"BMM 2a {w} ratio2")
        check_lt(st["sin2"], *s_e, f"BMM 2a {w} sin2")
    st_f = pair_stats(pd5, d4, [2, 0, 2, 1, 0], s)
    check_lt(st_f["zw2"], 2, 1, 0, "BMM 2a fiber zw2")
    require(st_f["cos2"] == (Fraction(0, 1), None), "BMM 2a fiber cos2=0")

    # Stratum 2b: D5 (rank-2 E_ker).
    require(
        a_bmm([1, 1, 1, 1, 0]) * sp.Matrix(d5) == sp.Matrix([33, 7, 18, 9, 0]),
        "BMM D5.n",
    )
    for w, r_e, s_e in [
        ([33, 7, 18, 9, 0], (1, 4, 0), (4489, 100, 2)),
        ([15, 7, 0, 0, 0], (4489, 1936, 0), (3169, 100, 2)),
        ([15, 7, 0, 1, 0], (4489, 2116, 0), (2, 15, 1)),
    ]:
        st = pair_stats(pd5, d5, w, s)
        check_lt(st["zq2"], 600, 4489, -2, "BMM 2b D5 zq2")
        check_lt(st["ratio2"], *r_e, f"BMM 2b {w} ratio2")
        check_lt(st["sin2"], *s_e, f"BMM 2b {w} sin2")
    st_na = pair_stats(pd5, d5, [1, 0, 0, 0, 0], s)
    check_lt(st_na["zw2"], 100, 101, -2, "BMM 2b (1,0,0,0,0) zw2")
    check_lt(st_na["cos2"], 101, 150, 0, "BMM 2b (1,0,0,0,0) cos2")
    # Irrational n = (sqrt(2), 1, 1, 1, 0): ratio (D5^2.n) / (D5.D1.n) = -(11 + 4*sqrt(2))/8.
    n1, n2, n3, n4 = sp.symbols("n1 n2 n3 n4")
    an = a_bmm([n1, n2, n3, n4, 0])
    d5_d5_n = (sp.Matrix(d5).T * an * sp.Matrix(d5))[0, 0]
    d5_d1_n = (sp.Matrix(d5).T * an * sp.Matrix(d1))[0, 0]
    require(is_zero_expr(d5_d5_n - (-4 * n1 - 2 * n2 - 6 * n3 - 3 * n4)), "BMM D5^2.n")
    require(is_zero_expr(d5_d1_n - (2 * n2 + 4 * n3 + 2 * n4)), "BMM D5.D1.n")
    sub_irr = {n1: sp.sqrt(2), n2: 1, n3: 1, n4: 1}
    rat_irr = sp.expand(
        d5_d5_n.subs(sub_irr, simultaneous=True)
        / d5_d1_n.subs(sub_irr, simultaneous=True)
    )
    require(
        rat_irr == -sp.Rational(11, 8) - sp.Rational(1, 2) * sp.sqrt(2),
        "BMM 2b irrational ratio",
    )

    # Stratum 3a irrational J0 = J1 + a J2 + b J5, q = D1 + D4.
    aa, bb = sp.symbols("aa bb")
    j0_3a = [1, aa, 0, 0, bb]
    a0_3a = a_bmm(j0_3a)
    q_14 = sp.Matrix(d1) + sp.Matrix(d4)
    require(
        is_zero_mat(a0_3a * q_14 - sp.Matrix([0, 0, 2 * aa, 2 * aa + bb, 0])),
        "BMM 3a (D1+D4).J0",
    )
    require(is_zero_expr((q_14.T * a0_3a * sp.Matrix(j0_3a))[0, 0]), "BMM 3a in E_perp")
    require(is_zero_expr((q_14.T * a0_3a * q_14)[0, 0] + 4 * aa + 2 * bb), "BMM 3a q^2.J0")
    require(
        is_zero_expr(
            (sp.Matrix(j0_3a).T * a0_3a * sp.Matrix(j0_3a))[0, 0]
            - (16 + 12 * aa + 54 * bb + 24 * aa * bb + 12 * bb**2)
        ),
        "BMM 3a J0^3",
    )
    det_b = (
        DomainMatrix.from_Matrix(a_bmm([1, 1, 0, 0, bb]))
        .convert_to(sp.QQ[bb])
        .det()
        .as_expr()
    )
    require(
        is_zero_expr(det_b - (64 * bb**3 + 480 * bb**2 + 736 * bb + 320)),
        "BMM 3a det A0(1,1,0,0,b)",
    )
    det_irr = sp.expand(det_b.subs({bb: sp.sqrt(2)}, simultaneous=True))
    require(det_irr == 1280 + 864 * sp.sqrt(2), "BMM 3a det A0 at b=sqrt(2)")

    # Regime 2 (p=2): t = (s^3, s, s^3, s^3, 1), tiers (J5, J2, J1+J3+J4).
    require(
        a_bmm([0, 1, 0, 0, 0]) * sp.Matrix(d5) == sp.Matrix([4, 0, 2, 1, 0]),
        "BMM D5.J2 = (4,0,2,1,0)",
    )
    require(
        a_bmm([0, 1, 0, 0, 0]) * sp.Matrix(d4) == sp.Matrix([0, 0, 0, 1, 0]),
        "BMM D4.J2 = (0,0,0,1,0)",
    )
    pd_r2 = path_data_qq_s(a_bmm, [s**3, s, s**3, s**3, 1], s)
    d15 = [0, -1, 0, 0, 1]
    d52 = [-1, 0, 1, 0, 1]
    check_scaled_g_limit(
        pd_r2[4],
        [d2, d15, d4, d5, [0, 0, 0, 1, 0]],
        [3, 3, 0, 1, -3],
        s,
        [Fraction(10, 1), Fraction(10, 1), Fraction(2, 1), Fraction(2, 1), Fraction(1, 5)],
        "BMM Reg 2 p=2 scaled G",
    )
    st_r2_d5 = pair_stats(pd_r2, d5, [4, 0, 2, 1, 0], s)
    check_lt(st_r2_d5["zq2"], 20, 49, -4, "BMM Reg 2 D5 zq2")
    check_lt(st_r2_d5["ratio2"], 1, 1, 0, "BMM Reg 2 D5 ratio2")
    check_lt(st_r2_d5["sin2"], 49, 20, 2, "BMM Reg 2 D5 sin2")
    st_r2_d15 = pair_stats(pd_r2, d15, [0, 1, 0, 0, 0], s)
    check_lt(st_r2_d15["zq2"], 1, 1, -2, "BMM Reg 2 D1+D5 zq2")
    check_lt(st_r2_d15["ratio2"], 1, 1, 0, "BMM Reg 2 D1+D5 ratio2")
    check_lt(st_r2_d15["sin2"], 129, 20, 2, "BMM Reg 2 D1+D5 sin2")
    # D5 + D2: disjoint alignment and co-scaling (sigma_q/eps_1 = s^2 not in {1, s, s^3}).
    st_r2_al = pair_stats(pd_r2, d52, [1, 0, 0, 0, 0], s)
    check_lt(st_r2_al["zq2"], 1, 5, -2, "BMM Reg 2 D5+D2 zq2")
    check_lt(st_r2_al["zw2"], 5, 1, -4, "BMM Reg 2 (1,0,0,0,0) zw2")
    check_lt(st_r2_al["sin2"], 149, 20, 2, "BMM Reg 2 (1,0,0,0,0) sin2")
    st_r2_co = pair_stats(pd_r2, d52, [0, 1, 0, 0, 0], s)
    check_lt(st_r2_co["zw2"], 1, 1, -2, "BMM Reg 2 (0,1,0,0,0) zw2")
    require(st_r2_co["cos2"] == (Fraction(0, 1), None), "BMM Reg 2 (0,1,0,0,0) cos2=0")

    # Regime 3A (m=0): t = (s, 1, s, s^2, s), q = D4.
    pd_3a = path_data_qq_s(a_bmm, [s, 1, s, s**2, s], s)
    st_3a = pair_stats(pd_3a, d4, [0, 0, 0, 1, 0], s)
    check_lt(st_3a["zq2"], 92, 1, -2, "BMM Reg 3A m=0 D4 zq2")
    check_lt(st_3a["zw2"], 92, 1, -2, "BMM Reg 3A m=0 (0,0,0,1,0) zw2")
    check_lt(st_3a["sin2"], 1, 23, 2, "BMM Reg 3A m=0 sin2")

    # Regime 3B (p=2): t = (s^3, 1, s^3, s^3, s), tiers (J2, J5, J1+J3+J4).
    require(
        a_bmm([0, 1, 0, 0, 0]) * sp.Matrix([0, 1, 0, 0, 0]) == sp.zeros(5, 1),
        "BMM J2^2 = 0",
    )
    require(
        a_bmm([0, 1, 0, 0, 0]) * sp.Matrix(d2) == sp.Matrix([4, 0, 4, 2, 0]),
        "BMM J2.J5 = J5^2",
    )
    pd_3b = path_data_qq_s(a_bmm, [s**3, 1, s**3, s**3, s], s)
    check_scaled_g_limit(
        pd_3b[4],
        [[0, 1, 0, 0, 0], d2, [0, 0, 0, 1, 0], d4, d5],
        [4, 2, -2, 0, 0],
        s,
        [Fraction(10, 1), Fraction(10, 1), Fraction(2, 5), Fraction(2, 1), Fraction(2, 1)],
        "BMM Reg 3B p=2 scaled G",
    )
    st_3b = pair_stats(pd_3b, d4, [0, 0, 0, 1, 0], s)
    check_lt(st_3b["zq2"], 40, 1, -2, "BMM Reg 3B D4 zq2")
    check_lt(st_3b["ratio2"], 1, 1, 0, "BMM Reg 3B D4 ratio2")
    check_lt(st_3b["sin2"], 1, 10, 2, "BMM Reg 3B D4 sin2")
    st_3b_2 = pair_stats(pd_3b, d4, [1, 0, 1, 0, 0], s)
    check_lt(st_3b_2["zw2"], 5, 2, -2, "BMM Reg 3B D4 (1,0,1,0,0) zw2")
    check_lt(st_3b_2["ratio2"], 1, 16, 0, "BMM Reg 3B D4 (1,0,1,0,0) ratio2")
    check_lt(st_3b_2["sin2"], 17, 20, 2, "BMM Reg 3B D4 (1,0,1,0,0) sin2")

    # 2505.05558 Eq. (A.17) I_{0E} cancellation on Eqs. (6.16) and (6.21).
    pd4 = path_data_qq_s(a_bmm, [s, s, s, 1, s], s)
    de_16 = sp.Matrix([0, 0, 2, -1, -2])
    d0_16 = sp.Matrix([0, 0, 0, 1, 0])
    check_lt(leading_term_qq((d0_16.T * pd4[4] * de_16)[0, 0], s), 90, 7, 1, "BMM (6.16) G_0E")
    de_21 = sp.Matrix([0, -2, 0, 2, 1])
    d0_21 = sp.Matrix([0, 0, 0, 0, 1])
    require(leading_term_qq(pd4[3], s)[1] == 1, "BMM (6.16) V ~ s")
    require(leading_term_qq(pd5[3], s)[1] == 1, "BMM (6.21) V ~ s")
    check_lt(leading_term_qq((d0_21.T * pd5[4] * de_21)[0, 0], s), 8, 5, 1, "BMM (6.21) G_0E")
    print("[PASS] Section 7: Example 9 (BMM, h^{1,1}=5, incl. non-toric J5-D4 and I_0E)")


def verify_synthetic_regime_3b_p3():
    """Synthetic algebraic test (NOT a CY3) for Regime 3B with p=3 and J1-crossing."""
    s = sp.Symbol("s")
    # Coordinates (t0, t1, t2, t3, t4, x1, x2), n = 7.
    # V = (t0*t1 + t0*t2 + (1/2)*t1^2 + 2*t1*t2 + (1/2)*t2^2)*t3
    #     - (1/2)*t1*x1^2 - (1/2)*t2*x2^2 - (1/6)*t4^3
    _, a_syn, _, _ = make_cubic(
        7,
        {
            (1, 2, 4): 1, (1, 3, 4): 1, (2, 2, 4): 1, (2, 3, 4): 2, (3, 3, 4): 1,
            (2, 6, 6): -1, (3, 7, 7): -1, (5, 5, 5): -1,
        },
    )
    require(exact_signature(a_syn([1, 1, 1, 1, 1, 0, 0])) == (1, 0, 6), "synth sig (1,0,6)")
    # J0=e0, J1=e1, J2=e2, J3=e3 (p=3), J4=e4 (m=4>p).
    # u3 in K_1: e2 - e1 - e0 has u3.J0 = 0, u3.J1 = 2 - 1 - 1 = 0, u3.J2 = -2 f0, u3^2.J3 = -2.
    # Test with eps = (1, s^2, s^3, s^5, s^8): note eps_2 = s^3 >> eps_1^2 = s^4.
    # Include face-stable varying J1(s) = (1 + s) e1 and J2(s) = (1 - s/2) e2.
    # Scales: v_E=e3: s^(2-5)=s^-3, J1=e1: s^(5-2)=s^3, J0=e0: s^(2+5)=s^7,
    # U1=x1: s^2, U2=x2: s^3, U3=u3: s^5, U4=e4: s^8.
    pd_s = path_data_qq_s(
        a_syn, [1, s**2 * (1 + s), s**3 * (1 - sp.Rational(1, 2) * s), s**5, s**8, 0, 0], s
    )
    check_scaled_g_limit(
        pd_s[4],
        [
            [0, 0, 0, 1, 0, 0, 0],   # v_E (f0.v_E = 1, c = 1)
            [0, 1, 0, 0, 0, 0, 0],   # J1
            [1, 0, 0, 0, 0, 0, 0],   # J0
            [0, 0, 0, 0, 0, 1, 0],   # U1 (x1)
            [0, 0, 0, 0, 0, 0, 1],   # U2 (x2)
            [-1, -1, 1, 0, 0, 0, 0], # U3 (u3)
            [0, 0, 0, 0, 1, 0, 0],   # U4 (e4)
        ],
        [-3, 3, 7, 2, 3, 5, 8],
        s,
        [
            Fraction(1, 1), Fraction(1, 1), Fraction(1, 1),
            Fraction(1, 1), Fraction(1, 1), Fraction(2, 1), Fraction(1, 1),
        ],
        "synth Reg 3B p=3 scaled G",
    )
    # Test J1-crossing for q = x2 (m=2, mu = eps_2 = s^3) and w = e1* + e2* + x2*
    # (w.J1 = 1, w.x2 = 1, w.J0 = 0, w.u3 = 0, w.e4 = 0):
    # eps_1 = s^2, eps_2 = s^3, eps_3 = s^p_exp => mu(J1) = s^(p_exp - 2).
    # p_exp = 4: mu(J1) = s^2 >> s^3 (cos^2 -> 1);
    # p_exp = 5: mu(J1) = s^3 == s^3 (cos^2 -> 1/2);
    # p_exp = 6: mu(J1) = s^4 << s^3 (cos^2 -> 0).
    for p_exp, cos_e in [(4, (1, 1, 0)), (5, (1, 2, 0)), (6, (1, 1, 1))]:
        pdp = path_data_qq_s(a_syn, [1, s**2, s**3, s**p_exp, s**9, 0, 0], s)
        qv = sp.Matrix([0, 0, 0, 0, 0, 0, 1])
        wv = sp.Matrix([0, 1, 1, 0, 0, 0, 1])
        cos2 = sp.cancel(
            (qv.T * wv)[0, 0] ** 2
            / ((qv.T * pdp[4] * qv)[0, 0] * (wv.T * pdp[5] * wv)[0, 0])
        )
        check_lt(leading_term_qq(cos2, s), *cos_e, f"synth J1-cross p_exp={p_exp}")
    print("[PASS] Section 8: Synthetic algebraic Regime 3B p=3 and J1-crossing test")


def main():
    verify_universal_and_bbhl()
    verify_general_h11_2()
    verify_h11_2_examples()
    verify_kmv()
    verify_ghmmr_c3_c4()
    verify_cms()
    verify_bmm()
    verify_synthetic_regime_3b_p3()
    print(f"ALL CHECKS PASSED: {CHECK_COUNT} exact checks.")


if __name__ == "__main__":
    main()
