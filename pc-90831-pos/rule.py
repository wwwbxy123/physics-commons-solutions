r"""Conformal-map resummation rule for PC-90831 (8-site Hubbard interaction series).

Interface:
    train(instances) -> rule
    rule(coeff, channel, U) -> float

Method:
    Both channels use canonical endpoints of the slit-plane conformal family
    U = c w / [(1 - w)(1 - s w)] (s in {-1, +1}), calibrated on a single
    cluster's exact U = 4 and U = 6 values by minimizing the worst-case
    combined log-bias and exact first-order multiplicative 1%-noise sensitivity
    (sigma = 0.01):

    1. Channel 'd' (s = +1, Koebe slit-plane map U = c w / (1 - w)^2, order N_d = 10):
       - Power-transform g(U) = (d(U) / c_0)^gamma for gamma < 0, or log(d(U) / c_0)
         at gamma = 0 (enforcing gamma <= 0 from susceptibility positivity and the
         generalized inverse-susceptibility form).
       - Compute the instance-adaptive L2 Parseval radius R = R_6(g) (K = 6), the
         unique positive root of sum_{k=1}^6 g_k^2 R^{2k} = 1.
       - Map U = c w / (1 - w)^2 with c = f_scale * R (f_scale <= 4 so the branch
         point -c/4 lies within |U| <= R), re-expand via the exact binomial matrix
         M[k, j] = C(k + j - 1, 2 j - 1), sum through w^{10}, and invert the power.

    2. Channel 'q' (s = -1, imaginary-cut map U = 2 a w / (1 - w^2), order N_q = 2):
       - Factor out algebraic strong-coupling decay U^{-alpha} (alpha >= 0) using
         the asymptotic prefactor (1 - w)^alpha (since 1 - w(U) = a / U + O(U^{-2})
         as U -> +infinity):
             q_hat(U) = c_0 * (1 - w)^alpha * sum_{k=0}^2 h_k w^k,
         where h(w) = (1 - w)^{-alpha} q(U(w)) / c_0 and w(U) = U / (a + sqrt(a^2 + U^2)).
       - Fit (alpha, a) on the single training cluster using the identical minimax
         bias-plus-noise objective (sigma = 0.01, exact analytic sensitivity).
"""
import math
import numpy as np
from scipy.optimize import minimize

# Integer orders (each <= 10)
SCALE_ORDER_D = 6
ORDER_D = 10
ORDER_Q = 2

# Constants derived without U > 0 response values:
# - SIGMA_NOISE = 0.01: stated 1% relative coefficient noise level in problem specification.
# - F_MAX_D = 4.0: Koebe branch point -c/4 lies within |U| <= R iff c = f_scale * R <= 4 R.
SIGMA_NOISE = 0.01
F_MAX_D = 4.0
_EXP_LIMIT = 500.0  # float64 exp overflow guard (< log(DBL_MAX) ~ 709.78)


def _koebe_matrix(n):
    """Exact (n x n) lower-triangular Koebe matrix M[k, j] = C(k+j-1, 2j-1)."""
    mat = np.zeros((n, n), dtype=float)
    mat[0, 0] = 1.0
    for k in range(1, n):
        for j in range(1, k + 1):
            mat[k, j] = float(math.comb(k + j - 1, 2 * j - 1))
    return mat


def _imag_matrix(n):
    """Exact (n x n) matrix for U(w) = 2 w / (1 - w^2) = 2 (w + w^3 + ...)."""
    u = np.zeros(n, dtype=float)
    for k in range(1, n, 2):
        u[k] = 2.0
    mat = np.zeros((n, n), dtype=float)
    pw = np.zeros(n, dtype=float)
    pw[0] = 1.0
    for j in range(n):
        mat[:, j] = pw
        pw = np.convolve(pw, u)[:n]
    return mat


_KOEBE_11 = _koebe_matrix(11)
_IMAG_11 = _imag_matrix(11)


def _pow_norm_series(c_2d, gamma, n):
    """Vectorized series for g(U) = (f(U)/c_0)^gamma (or log(f(U)/c_0) at gamma=0)."""
    a = c_2d[:, :n] / c_2d[:, 0:1]
    m_cnt = c_2d.shape[0]
    g = np.zeros((m_cnt, n), dtype=float)
    if abs(gamma) < 1e-9:
        for m in range(1, n):
            acc = a[:, m].copy()
            for k in range(1, m):
                acc -= (k / m) * g[:, k] * a[:, m - k]
            g[:, m] = acc
        return g
    g[:, 0] = 1.0
    for k in range(1, n):
        acc = np.zeros(m_cnt, dtype=float)
        for j in range(1, k + 1):
            acc += (j * gamma - (k - j)) * a[:, j] * g[:, k - j]
        g[:, k] = acc / k
    return g


def _parseval_radius_l2(g_2d, k_ord):
    """Unique positive root R of sum_{k=1}^{k_ord} g_k^2 R^{2k} = 1 (vectorized)."""
    m_cnt = g_2d.shape[0]
    g2 = g_2d[:, 1 : k_ord + 1] ** 2
    hi = np.full(m_cnt, np.inf, dtype=float)
    for k in range(1, k_ord + 1):
        gk2 = g2[:, k - 1]
        mask = gk2 > 0.0
        hi[mask] = np.minimum(hi[mask], gk2[mask] ** (-0.5 / k))
    nonconst = np.isfinite(hi)
    hi = np.where(nonconst, hi, 1.0)
    lo = np.where(nonconst, hi / math.sqrt(k_ord), 1.0)
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        r2 = mid * mid
        rp = r2.copy()
        val = np.zeros(m_cnt, dtype=float)
        for k in range(k_ord):
            val += g2[:, k] * rp
            rp *= r2
        gt1 = val > 1.0
        hi = np.where(gt1, mid, hi)
        lo = np.where(gt1, lo, mid)
    return np.where(nonconst, 0.5 * (lo + hi), 1.0)


def _eval_d_and_kappa(c_2d, g_2d, r_vec, gamma, f_scale, k_ord, order, u_val):
    """Evaluate Koebe power-transform prediction and exact analytic sensitivity kappa."""
    m_cnt = c_2d.shape[0]
    n_ord = order + 1
    n_act = max(n_ord, k_ord + 1)
    m_sub = _KOEBE_11[:n_ord, :n_ord]
    id_o = np.arange(n_ord, dtype=float)

    c0 = c_2d[:, 0]
    a = c_2d[:, :n_act] / c0[:, None]
    cc = f_scale * r_vec
    cp = cc[:, None] ** id_o[None, :]
    gw = (g_2d[:, :n_ord] * cp) @ m_sub.T

    rt = np.sqrt(1.0 + 4.0 * u_val / cc)
    w = (rt - 1.0) / (rt + 1.0)
    wp = w[:, None] ** id_o[None, :]
    val = (gw * wp).sum(axis=1)

    is_log = abs(gamma) < 1e-9
    pred = np.full(m_cnt, np.nan, dtype=float)
    if is_log:
        ok = np.isfinite(val) & (np.abs(val) < _EXP_LIMIT)
        pred[ok] = c0[ok] * np.exp(val[ok])
    else:
        pos = np.isfinite(val) & (val > 0.0)
        log_r = np.zeros(m_cnt, dtype=float)
        log_r[pos] = np.log(val[pos]) / gamma
        ok = pos & np.isfinite(log_r) & (np.abs(log_r) < _EXP_LIMIT)
        pred[ok] = c0[ok] * np.exp(log_r[ok])

    # Exact adjoint derivative d(val)/d(g_j)
    s_j = wp @ m_sub
    dw_dc = -4.0 * u_val / (cc * cc * rt * ((rt + 1.0) ** 2))
    wpm1 = np.zeros_like(wp)
    wpm1[:, 1:] = id_o[None, 1:] * (w[:, None] ** (id_o[None, 1:] - 1.0))
    ds_dw = wpm1 @ m_sub
    cpm1 = np.zeros_like(cp)
    cpm1[:, 1:] = id_o[None, 1:] * (cc[:, None] ** (id_o[None, 1:] - 1.0))
    dval_dc = (g_2d[:, :n_ord] * (cpm1 * s_j + cp * ds_dw * dw_dc[:, None])).sum(axis=1)

    dval_dg = np.zeros((m_cnt, n_act), dtype=float)
    dval_dg[:, :n_ord] = cp * s_j

    # Implicit derivative of Parseval radius R with respect to g_k
    denom_r = np.zeros(m_cnt, dtype=float)
    for k in range(1, k_ord + 1):
        denom_r += k * (g_2d[:, k] ** 2) * (r_vec ** (2 * k - 1))
    safe_den = np.where(denom_r > 1e-30, denom_r, 1.0)
    for k in range(1, k_ord + 1):
        dr_dgk = np.where(denom_r > 1e-30, -g_2d[:, k] * (r_vec ** (2 * k)) / safe_den, 0.0)
        dval_dg[:, k] += dval_dc * f_scale * dr_dgk

    # Toeplitz Jacobian d(g_k)/d(a_m) = h_{k-m}, where h = (gamma * g if gamma!=0 else 1) / a
    inv_a = np.zeros((m_cnt, n_act), dtype=float)
    inv_a[:, 0] = 1.0
    for k in range(1, n_act):
        acc = np.zeros(m_cnt, dtype=float)
        for j in range(1, k + 1):
            acc -= a[:, j] * inv_a[:, k - j]
        inv_a[:, k] = acc

    if is_log:
        h = inv_a
    else:
        h = np.zeros((m_cnt, n_act), dtype=float)
        for k in range(n_act):
            acc = np.zeros(m_cnt, dtype=float)
            for j in range(k + 1):
                acc += g_2d[:, j] * inv_a[:, k - j]
            h[:, k] = gamma * acc

    dval_da = np.zeros((m_cnt, n_act), dtype=float)
    for m in range(1, n_act):
        acc = np.zeros(m_cnt, dtype=float)
        for k in range(m, n_act):
            acc += dval_dg[:, k] * h[:, k - m]
        dval_da[:, m] = acc

    scale_log = (
        np.ones(m_cnt, dtype=float)
        if is_log
        else np.where(ok, 1.0 / (gamma * np.where(ok, val, 1.0)), 0.0)
    )
    rel_dm = a[:, 1:] * scale_log[:, None] * dval_da[:, 1:]
    rel_d0 = 1.0 - rel_dm.sum(axis=1)
    kappa = np.where(ok, np.sqrt(rel_d0 ** 2 + np.sum(rel_dm ** 2, axis=1)), 500.0)
    return pred, kappa


def _train_d(instances, k_ord, order):
    """Fit (gamma, f_scale) in [-10, 0] x [0.05, 4.0] deterministically for channel d."""
    cs = np.array([x["coeff"]["d"] for x in instances], dtype=float)
    ex6 = np.array([x["exact"]["6"]["d"] for x in instances], dtype=float)
    ex4 = np.array([x["exact"]["4"]["d"] for x in instances], dtype=float)
    n_act = max(order + 1, k_ord + 1)

    g_lo, g_hi = -10.0, 0.0
    lf_lo, lf_hi = math.log(0.05), math.log(F_MAX_D)

    def eval_loss_gr(g_2d, r_vec, gam, f_sc):
        p6, k6 = _eval_d_and_kappa(cs, g_2d, r_vec, gam, f_sc, k_ord, order, 6.0)
        p4, k4 = _eval_d_and_kappa(cs, g_2d, r_vec, gam, f_sc, k_ord, order, 4.0)
        ok6 = np.isfinite(p6) & (p6 > 0.0)
        ok4 = np.isfinite(p4) & (p4 > 0.0)
        b6 = np.where(ok6, np.abs(np.log(np.where(ok6, p6 / ex6, 1.0))), 5.0)
        b4 = np.where(ok4, np.abs(np.log(np.where(ok4, p4 / ex4, 1.0))), 5.0)
        e6 = np.where(ok6, np.hypot(b6, SIGMA_NOISE * k6), 5.0)
        e4 = np.where(ok4, np.hypot(b4, SIGMA_NOISE * k4), 5.0)
        return float(e6.max() + e4.max())

    def obj_box(gam, lf):
        g_2d = _pow_norm_series(cs, gam, n_act)
        r_vec = _parseval_radius_l2(g_2d, k_ord)
        return eval_loss_gr(g_2d, r_vec, gam, math.exp(lf))

    lf_grid = np.linspace(lf_lo, lf_hi, 32)
    best = (1e18, 0.0, 0.0)
    for gv in np.linspace(g_lo, g_hi, 41):
        gv_f = float(gv)
        g_2d = _pow_norm_series(cs, gv_f, n_act)
        r_vec = _parseval_radius_l2(g_2d, k_ord)
        for lf in lf_grid:
            val_l = eval_loss_gr(g_2d, r_vec, gv_f, math.exp(float(lf)))
            if val_l < best[0]:
                best = (val_l, gv_f, float(lf))

    def obj_nm(u):
        g_c = max(g_lo, min(g_hi, float(u[0])))
        lf_c = max(lf_lo, min(lf_hi, float(u[1])))
        pen = 100.0 * ((float(u[0]) - g_c) ** 2 + (float(u[1]) - lf_c) ** 2)
        return obj_box(g_c, lf_c) + pen

    g0, lf0 = best[1], best[2]
    dg = -0.25 if g0 > g_hi - 0.3 else 0.25
    dlf = -0.1 if lf0 > lf_hi - 0.15 else 0.1
    init_s = np.array([[g0, lf0], [g0 + dg, lf0], [g0, lf0 + dlf]])
    res = minimize(
        obj_nm,
        [g0, lf0],
        method="Nelder-Mead",
        options={"initial_simplex": init_s, "xatol": 1e-4, "fatol": 1e-5, "maxiter": 160},
    )
    g_opt = max(g_lo, min(g_hi, float(res.x[0])))
    lf_opt = max(lf_lo, min(lf_hi, float(res.x[1])))
    l_opt = obj_box(g_opt, lf_opt)

    g0_mat = _pow_norm_series(cs, 0.0, n_act)
    r0_vec = _parseval_radius_l2(g0_mat, k_ord)
    best_b = (1e18, lf_lo)
    for lf in lf_grid:
        lb = eval_loss_gr(g0_mat, r0_vec, 0.0, math.exp(float(lf)))
        if lb < best_b[0]:
            best_b = (lb, float(lf))

    def obj_b(z):
        lf_c = max(lf_lo, min(lf_hi, float(z[0])))
        pen = 100.0 * ((float(z[0]) - lf_c) ** 2)
        return eval_loss_gr(g0_mat, r0_vec, 0.0, math.exp(lf_c)) + pen

    res_b = minimize(
        obj_b,
        [best_b[1]],
        method="Nelder-Mead",
        options={"xatol": 1e-4, "fatol": 1e-5, "maxiter": 80},
    )
    lf_b = max(lf_lo, min(lf_hi, float(res_b.x[0])))
    if eval_loss_gr(g0_mat, r0_vec, 0.0, math.exp(lf_b)) < l_opt:
        return 0.0, math.exp(lf_b)
    return g_opt, math.exp(lf_opt)


def _omw_pow_vec(nu, n):
    """Taylor coefficients of (1 - w)^nu through w^{n-1}."""
    p = np.ones(n, dtype=float)
    for k in range(1, n):
        p[k] = p[k - 1] * (k - 1.0 - nu) / k
    return p


def _prefactor_imag_weights(alpha, a_scale, order, u_val):
    """Exact linear weight vector W_0..W_order for q_hat(U) = sum_{j=0}^{order} W_j c_j."""
    n_ord = order + 1
    w = float(u_val) / (a_scale + math.hypot(a_scale, float(u_val)))
    pna = _omw_pow_vec(-alpha, n_ord)
    wp = np.array([w ** k for k in range(n_ord)], dtype=float)
    q_w = np.zeros(n_ord, dtype=float)
    for k in range(n_ord):
        q_w[k] = float(np.dot(pna[: n_ord - k], wp[k:]))
    pref = (1.0 - w) ** alpha
    ap = np.array([a_scale ** j for j in range(n_ord)], dtype=float)
    return pref * ap * (q_w @ _IMAG_11[:n_ord, :n_ord])


def _eval_q_and_kappa(c_2d, alpha, a_scale, order, u_val):
    """Evaluate imaginary-cut prefactor prediction and exact analytic sensitivity kappa."""
    n_ord = order + 1
    w_vec = _prefactor_imag_weights(alpha, a_scale, order, u_val)
    c_sub = c_2d[:, :n_ord]
    pred = c_sub @ w_vec
    ok = np.isfinite(pred) & (pred > 0.0)
    safe_p = np.where(ok, pred, 1.0)
    rel_dj = (c_sub * w_vec[None, :]) / safe_p[:, None]
    kappa = np.where(ok, np.sqrt(np.sum(rel_dj ** 2, axis=1)), 500.0)
    return pred, kappa


def _train_q(instances, order):
    """Fit (alpha, a_scale) in [0, 10] x [0.05, 100] deterministically for channel q."""
    cs = np.array([x["coeff"]["q"] for x in instances], dtype=float)
    ex6 = np.array([x["exact"]["6"]["q"] for x in instances], dtype=float)
    ex4 = np.array([x["exact"]["4"]["q"] for x in instances], dtype=float)

    al_lo, al_hi = 0.0, 10.0
    la_lo, la_hi = math.log(0.05), math.log(100.0)

    def obj_box(al, la):
        a_sc = math.exp(la)
        p6, k6 = _eval_q_and_kappa(cs, al, a_sc, order, 6.0)
        p4, k4 = _eval_q_and_kappa(cs, al, a_sc, order, 4.0)
        ok6 = np.isfinite(p6) & (p6 > 0.0)
        ok4 = np.isfinite(p4) & (p4 > 0.0)
        b6 = np.where(ok6, np.abs(np.log(np.where(ok6, p6 / ex6, 1.0))), 5.0)
        b4 = np.where(ok4, np.abs(np.log(np.where(ok4, p4 / ex4, 1.0))), 5.0)
        e6 = np.where(ok6, np.hypot(b6, SIGMA_NOISE * k6), 5.0)
        e4 = np.where(ok4, np.hypot(b4, SIGMA_NOISE * k4), 5.0)
        return float(e6.max() + e4.max())

    best = (1e18, 0.0, 0.0)
    for al in np.linspace(al_lo, al_hi, 41):
        for la in np.linspace(la_lo, la_hi, 41):
            val_l = obj_box(float(al), float(la))
            if val_l < best[0]:
                best = (val_l, float(al), float(la))

    def obj_nm(u):
        al_c = max(al_lo, min(al_hi, float(u[0])))
        la_c = max(la_lo, min(la_hi, float(u[1])))
        pen = 100.0 * ((float(u[0]) - al_c) ** 2 + (float(u[1]) - la_c) ** 2)
        return obj_box(al_c, la_c) + pen

    a0, la0 = best[1], best[2]
    da = -0.15 if a0 > al_hi - 0.2 else 0.15
    dla = -0.1 if la0 > la_hi - 0.15 else 0.1
    init_s = np.array([[a0, la0], [a0 + da, la0], [a0, la0 + dla]])
    res = minimize(
        obj_nm,
        [a0, la0],
        method="Nelder-Mead",
        options={"initial_simplex": init_s, "xatol": 1e-4, "fatol": 1e-5, "maxiter": 160},
    )
    al_opt = max(al_lo, min(al_hi, float(res.x[0])))
    la_opt = max(la_lo, min(la_hi, float(res.x[1])))
    return al_opt, math.exp(la_opt)


def _eval_d_single(coeff_arr, gamma, f_scale, k_ord, order, u_val):
    """Evaluate channel d at U >= 0."""
    c_arr = np.asarray(coeff_arr, dtype=float)
    c0 = float(c_arr[0])
    if c0 <= 0.0 or not math.isfinite(c0):
        return float("nan")
    n_ord = order + 1
    n_act = max(n_ord, k_ord + 1)
    g = _pow_norm_series(c_arr[None, :], gamma, n_act)[0]
    r_val = float(_parseval_radius_l2(g[None, :], k_ord)[0])
    cc = f_scale * r_val
    cp = np.array([cc ** j for j in range(n_ord)], dtype=float)
    gw = _KOEBE_11[:n_ord, :n_ord] @ (g[:n_ord] * cp)
    rt = math.sqrt(1.0 + 4.0 * float(u_val) / cc)
    w = (rt - 1.0) / (rt + 1.0)
    val = 0.0
    for k in range(order, -1, -1):
        val = val * w + float(gw[k])
    if abs(gamma) < 1e-9:
        if not math.isfinite(val) or abs(val) >= _EXP_LIMIT:
            return float("nan")
        return c0 * math.exp(val)
    if val <= 0.0 or not math.isfinite(val):
        return float("nan")
    log_r = math.log(val) / gamma
    if not math.isfinite(log_r) or abs(log_r) >= _EXP_LIMIT:
        return float("nan")
    return c0 * math.exp(log_r)


def _eval_q_single(coeff_arr, alpha, a_scale, order, u_val):
    """Evaluate channel q at U >= 0."""
    c_arr = np.asarray(coeff_arr, dtype=float)
    w_vec = _prefactor_imag_weights(alpha, a_scale, order, u_val)
    val = float(np.dot(c_arr[: order + 1], w_vec))
    return val if math.isfinite(val) else float("nan")


def train(instances):
    """Fit per-channel conformal resummation parameters from a single cluster's instances."""
    gam_d, f_d = _train_d(instances, SCALE_ORDER_D, ORDER_D)
    al_q, a_q = _train_q(instances, ORDER_Q)

    def rule(coeff, channel, U):
        if channel == "d":
            return _eval_d_single(coeff["d"], gam_d, f_d, SCALE_ORDER_D, ORDER_D, U)
        if channel == "q":
            return _eval_q_single(coeff["q"], al_q, a_q, ORDER_Q, U)
        raise ValueError(f"Unsupported channel: {channel}")

    rule.fitted = {"d": (gam_d, f_d), "q": (al_q, a_q)}
    return rule
