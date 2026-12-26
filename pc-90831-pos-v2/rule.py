r"""Unified hyperbolic conformal-map resummation rule for PC-90831.

Interface:
    train(instances) -> rule
    rule(coeff, channel, U) -> float

Method:
    Both channels map the open unit disk D = {|w| < 1} biholomorphically onto
    the hyperbolic domain Omega_c = {U in C : (Im U)^2 - (Re U)^2 < c^2 / 2}
    via the single conformal map
        U = c w / sqrt(1 - w^2),      w(U) = U / sqrt(U^2 + c^2),
    which contains the entire real axis and has boundary distance
    dist(0, dOmega_c) = c / sqrt(2) (attained at U = +-i c / sqrt(2)).
    Setting c = f * R_10 with f <= sqrt(2) places the imaginary-axis vertices
    on or inside the L2 Parseval disk |U| <= R_10.

    Both channels are strictly univariate (reading only coeff[channel]),
    strictly homogeneous of degree 1 in amplitude, and strictly equivariant
    under coupling-scale rescaling U -> lambda U. Each channel has two
    dimensionless parameters in [0, 10] x [0.05, sqrt(2)], fitted solely on
    the single training cluster's exact U = 4 and U = 6 values by minimizing
    the unweighted sum of root-mean-square log errors at U = 6 and U = 4:

    1. Channel 'd' (POWER_D = 2, LOW_SCALE_ORDER_D = 2, ASYMP_DEG_D = 3,
       ORDER_D = 9, SCALE_ORDER = 10):
       - Form the normalized Box-Cox inverse-square series
             u(U) = ((c_0 / d(U))^2 - 1) / 2   (u_0 = 0).
       - Compute its L2 Parseval radius R_10(u) and its inverse order-2
         Parseval radius rho_2(u) = 1 / R_2(u) = sqrt((u_1^2 + sqrt(u_1^4 +
         4 u_2^2)) / 2), which vanishes continuously when u_1 = u_2 = 0.
       - Set the dimensionless compression parameter p = p_0 * U * rho_2(u)
         and form g(U) = (exp(p u(U)) - 1) / p via the division-free
         recurrence g_0 = 0, k g_k = k u_k + p sum_{j=1}^{k-1} j u_j g_{k-j}.
       - With c = f_d * R_10(u), factor out the integer-degree-3 asymptotic
         prefactor (sqrt(1 + (U/c)^2))^3 = (1 - w^2)^{-3/2}, re-expand via
         T[r, j] = (-1)^m binom((3 - j)/2, m) for r = j + 2 m, sum through
         w^9 to obtain V, and invert u_hat = log(1 + p V) / p,
         d_hat = c_0 / sqrt(1 + 2 u_hat).

    2. Channel 'q' (POWER_Q = 1, ORDER_Q = 10, SCALE_ORDER = 10):
       - Form a(U) = q(U) / c_0 and the inverse susceptibility b(U) = 1 / a(U).
       - Compute R_10(a) and set c = f_q * R_10(a).
       - Factor out the one-sided algebraic decay prefactor (1 - w)^alpha
         (alpha >= 0; 1 - w = c^2 / (2 U^2) + O(U^{-4}) as U -> +infinity):
             h(w) = (1 - w)^alpha * b(U(w))  mod w^{11},
             q_hat(U) = c_0 * (1 - w)^alpha / sum_{r=0}^{10} h_r w^r.
"""
import math
import numpy as np
from scipy.optimize import minimize

# Integer orders and degrees (each <= 10).
POWER_D = 2
LOW_SCALE_ORDER_D = 2
ASYMP_DEG_D = 3
ORDER_D = 9
POWER_Q = 1
ORDER_Q = 10
SCALE_ORDER = 10
_N_COEFF = SCALE_ORDER + 1

# Constants derived without U > 0 response values.
# - F_MAX = sqrt(2): dist(0, dOmega_c) = c / sqrt(2) <= R_10 iff f <= sqrt(2).
# - F_MIN = 0.05: lower endpoint of the [0.05, 100] scale range in PC-90831.
# - PARAM_MIN = 0.0, PARAM_MAX = 10.0: non-negative parameter bracket (10 = series order).
F_MIN = 0.05
F_MAX = math.sqrt(2.0)
PARAM_MIN = 0.0
PARAM_MAX = 10.0

# Floating-point precision and optimizer controls (all non-binding at optima).
_BISECT_STEPS = 53        # IEEE-754 binary64 significand width (53 bits).
_TAYLOR_TOL = 1e-4        # |z|^4 / 5 < 2e-17 < eps_mach for log1p(z) / z.
_EXP_LIMIT = 500.0        # float64 exp overflow guard (< log(DBL_MAX) ~ 709.78).
_PENALTY = 100.0          # Infeasible-prediction barrier and box-clamp weight.
_GRID_P_MIN = 1e-3        # Smallest positive node of logarithmic coarse grid.
_GRID_N = 64              # Coarse-grid nodes per axis (2^6).
_NM_XATOL = 1e-8          # Nelder-Mead parameter tolerance.
_NM_FATOL = 1e-10         # Nelder-Mead objective tolerance.
_NM_MAXITER = 500         # Nelder-Mead iteration cap.
_NM_STEP_P = 0.1          # Relative initial simplex step for p_0 / alpha.
_NM_STEP_P_MIN = 1e-3     # Minimum initial simplex step when starting near 0.
_NM_STEP_LF = 0.05        # Initial simplex step in log(f).


def _hyperbolic_matrix(k_deg, n):
    """Exact (n x n) matrix T[r, j] = [w^r] w^j (1 - w^2)^((k_deg - j) / 2)."""
    mat = np.zeros((n, n), dtype=float)
    for j in range(n):
        nu = 0.5 * (k_deg - j)
        coeff = 1.0
        for m in range((n - j + 1) // 2):
            if m > 0:
                coeff = coeff * (m - 1.0 - nu) / m
            mat[j + 2 * m, j] = coeff
    return mat


def _omw_toeplitz(alpha, n):
    """Lower-triangular Toeplitz matrix for multiplication by (1 - w)^alpha."""
    p = np.ones(n, dtype=float)
    for k in range(1, n):
        p[k] = p[k - 1] * (k - 1.0 - alpha) / k
    mat = np.zeros((n, n), dtype=float)
    for r in range(n):
        for j in range(r + 1):
            mat[r, j] = p[r - j]
    return mat


_T_D = _hyperbolic_matrix(ASYMP_DEG_D, ORDER_D + 1)
_M_Q = _hyperbolic_matrix(0, ORDER_Q + 1)
_IDX_D = np.arange(ORDER_D + 1, dtype=float)
_IDX_Q = np.arange(ORDER_Q + 1, dtype=float)


def _pow_norm_series(a_2d, gamma, n):
    """Series for a(U)^gamma through U^{n-1}, given a[:, 0] == 1."""
    m_cnt = a_2d.shape[0]
    out = np.zeros((m_cnt, n), dtype=float)
    out[:, 0] = 1.0
    with np.errstate(over="ignore", invalid="ignore"):
        for k in range(1, n):
            acc = np.zeros(m_cnt, dtype=float)
            for j in range(1, k + 1):
                acc += (j * gamma - (k - j)) * a_2d[:, j] * out[:, k - j]
            out[:, k] = acc / k
    return out


def _expm1_over_p_series(u_2d, p_vec):
    """Division-free series for (exp(p * u(U)) - 1) / p with u[:, 0] == 0."""
    m_cnt, n = u_2d.shape
    out = np.zeros((m_cnt, n), dtype=float)
    with np.errstate(over="ignore", invalid="ignore"):
        for k in range(1, n):
            acc = np.zeros(m_cnt, dtype=float)
            for j in range(1, k):
                acc += j * u_2d[:, j] * out[:, k - j]
            out[:, k] = u_2d[:, k] + (p_vec * acc) / k
    return out


def _log1p_over_p(val, p_vec):
    """Evaluate log(1 + p * val) / p continuously for all real p (1 + p * val > 0)."""
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        z = p_vec * val
        ok = np.isfinite(val) & np.isfinite(p_vec) & np.isfinite(z) & (z > -1.0)
        zs = np.where(ok, z, 0.0)
        small = np.abs(zs) < _TAYLOR_TOL
        taylor = 1.0 - zs * (0.5 - zs * (1.0 / 3.0 - 0.25 * zs))
        direct = np.log1p(zs) / np.where(small, 1.0, zs)
        ratio = np.where(small, taylor, direct)
        res = val * ratio
        ok = ok & np.isfinite(res)
        return np.where(ok, res, np.nan), ok


def _parseval_radius_l2(g_2d, k_ord):
    """Overflow-safe unique positive root R of sum_{k=1}^{k_ord} g_k^2 R^{2k} = 1."""
    m_cnt = g_2d.shape[0]
    ga = np.abs(g_2d[:, 1 : k_ord + 1])
    log_h = np.full(m_cnt, np.inf, dtype=float)
    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        for k in range(1, k_ord + 1):
            gk = ga[:, k - 1]
            mask = gk > 0.0
            if np.any(mask):
                log_h[mask] = np.minimum(log_h[mask], -np.log(gk[mask]) / k)
        nonconst = np.isfinite(log_h)
        lh = np.where(nonconst, log_h, 0.0)
        s2 = np.zeros((m_cnt, k_ord), dtype=float)
        for k in range(1, k_ord + 1):
            gk = ga[:, k - 1]
            mask = nonconst & (gk > 0.0)
            if np.any(mask):
                sk = np.exp(np.log(gk[mask]) + k * lh[mask])
                s2[mask, k - 1] = sk * sk
        lo = np.full(m_cnt, 1.0 / math.sqrt(k_ord), dtype=float)
        hi = np.ones(m_cnt, dtype=float)
        for _ in range(_BISECT_STEPS):
            mid = 0.5 * (lo + hi)
            t2 = mid * mid
            tp = t2.copy()
            val = np.zeros(m_cnt, dtype=float)
            for k in range(k_ord):
                val += s2[:, k] * tp
                tp *= t2
            gt1 = val > 1.0
            hi = np.where(gt1, mid, hi)
            lo = np.where(gt1, lo, mid)
        t_root = 0.5 * (lo + hi)
        r_val = t_root * np.exp(lh)
        return np.where(nonconst, r_val, 1.0)


def _inv_parseval_r2(g_2d):
    """Overflow-safe exact rho_2 = 1 / R_2 solving g_1^2 R_2^2 + g_2^2 R_2^4 = 1."""
    g1a = np.abs(g_2d[:, 1])
    g2a = np.abs(g_2d[:, LOW_SCALE_ORDER_D])
    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        scale = np.maximum(g1a, np.sqrt(g2a))
        pos = scale > 0.0
        safe_s = np.where(pos, scale, 1.0)
        x1 = (g1a / safe_s) ** 2
        x2 = (np.sqrt(g2a) / safe_s) ** 2
        rho = scale * np.sqrt(0.5 * (x1 + np.hypot(x1, 2.0 * x2)))
        return np.where(pos, rho, 0.0)


def _normalize_single(coeff_arr, u_val):
    """Validate and scale c_0..c_10 into |a_k| <= 1 using coupling-scale equivariance.

    Returns (status, c0, a_scaled, u_scaled) where status is 'nan', 'const', or 'ok'.
    """
    try:
        u_f = float(u_val)
        c_arr = np.asarray(coeff_arr, dtype=float)
    except (TypeError, ValueError, OverflowError):
        return "nan", 0.0, None, 0.0
    if not math.isfinite(u_f) or c_arr.ndim != 1 or c_arr.size < _N_COEFF:
        return "nan", 0.0, None, 0.0
    c_sub = c_arr[:_N_COEFF]
    if not bool(np.all(np.isfinite(c_sub))):
        return "nan", 0.0, None, 0.0
    c0 = float(c_sub[0])
    if c0 <= 0.0:
        return "nan", 0.0, None, 0.0
    if u_f == 0.0 or not bool(np.any(c_sub[1:])):
        return "const", c0, None, 0.0

    log_c0 = math.log(c0)
    log_h = math.inf
    for k in range(1, _N_COEFF):
        ck = abs(float(c_sub[k]))
        if ck > 0.0:
            cand = -(math.log(ck) - log_c0) / k
            if cand < log_h:
                log_h = cand
    log_u_sc = math.log(abs(u_f)) - log_h
    if log_u_sc >= _EXP_LIMIT:
        return "nan", 0.0, None, 0.0
    u_sc = math.copysign(math.exp(log_u_sc), u_f) if log_u_sc > -_EXP_LIMIT else 0.0
    if u_sc == 0.0:
        return "const", c0, None, 0.0

    a_sc = np.zeros((1, _N_COEFF), dtype=float)
    a_sc[0, 0] = 1.0
    for k in range(1, _N_COEFF):
        ck = float(c_sub[k])
        if ck != 0.0:
            ex = math.log(abs(ck)) - log_c0 + k * log_h
            a_sc[0, k] = math.copysign(math.exp(ex), ck)
    return "ok", c0, a_sc, u_sc


def _exact_rms(err_1d):
    """Order-independent root-mean-square using exact-rounded math.fsum."""
    return math.sqrt(math.fsum(float(v) * float(v) for v in err_1d) / len(err_1d))


def _exact_rms_grid(err_3d):
    """Order-independent RMS along the last axis of a (P, F, M) array."""
    n_p, n_f, m_cnt = err_3d.shape
    out = np.empty((n_p, n_f), dtype=float)
    sq = err_3d * err_3d
    for i in range(n_p):
        for j in range(n_f):
            out[i, j] = math.sqrt(math.fsum(sq[i, j]) / m_cnt)
    return out


def _weights_d(r10, f_scale, u_val):
    """Row-wise weights W (M, ORDER_D + 1) such that V = sum_j g_j W_j."""
    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        cc = f_scale * r10
        x = u_val / cc
        rt = np.hypot(1.0, x)
        w = x / rt
        wp = w[:, None] ** _IDX_D[None, :]
        sj = wp @ _T_D
        pref = rt ** ASYMP_DEG_D
        return pref[:, None] * (cc[:, None] ** _IDX_D[None, :]) * sj


def _log_ratio_d_from_val(val, p_vec):
    """Invert V -> log(d_hat / c_0) for channel 'd'."""
    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        u_hat, ok = _log1p_over_p(val, p_vec)
        inv_sq = 1.0 + POWER_D * u_hat
        ok = ok & np.isfinite(inv_sq) & (inv_sq > 0.0)
        lr = -np.log(np.where(ok, inv_sq, 1.0)) / POWER_D
        ok = ok & np.isfinite(lr) & (np.abs(lr) < _EXP_LIMIT)
        return np.where(ok, lr, np.nan)


def _eval_d_batch_lr(u_2d, rho2, r10, p0, f_scale, u_val):
    """Vectorized log(d_hat / c_0) for channel 'd' from precomputed (u, rho2, r10)."""
    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        p_vec = p0 * u_val * rho2
        g_mat = _expm1_over_p_series(u_2d[:, : ORDER_D + 1], p_vec)
        w_mat = _weights_d(r10, f_scale, u_val)
        val = np.sum(g_mat * w_mat, axis=1)
        return _log_ratio_d_from_val(val, p_vec)


def _eval_q_batch_lr(b_2d, r10, alpha, f_scale, u_val, t_mat=None):
    """Vectorized log(q_hat / c_0) for channel 'q' from precomputed (b, r10)."""
    if t_mat is None:
        t_mat = _omw_toeplitz(alpha, ORDER_Q + 1) @ _M_Q
    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        cc = f_scale * r10
        x = u_val / cc
        rt = np.hypot(1.0, x)
        w = x / rt
        omw = np.where(x >= 0.0, 1.0 / (rt * (rt + x)), 1.0 - w)
        wp = w[:, None] ** _IDX_Q[None, :]
        sj = wp @ t_mat
        bc = b_2d[:, : ORDER_Q + 1] * (cc[:, None] ** _IDX_Q[None, :])
        denom = np.sum(bc * sj, axis=1)
        ok = np.isfinite(denom) & (denom > 0.0) & np.isfinite(omw) & (omw > 0.0)
        lr = alpha * np.log(np.where(ok, omw, 1.0)) - np.log(np.where(ok, denom, 1.0))
        ok = ok & np.isfinite(lr) & (np.abs(lr) < _EXP_LIMIT)
        return np.where(ok, lr, np.nan)


def _polish_2d(loss_fn, p_init, lf_init, p_lo, p_hi, lf_lo, lf_hi):
    """Deterministic Nelder-Mead refinement inside [p_lo, p_hi] x [lf_lo, lf_hi]."""
    def obj(z):
        z0, z1 = float(z[0]), float(z[1])
        pc = max(p_lo, min(p_hi, z0))
        lfc = max(lf_lo, min(lf_hi, z1))
        pen = _PENALTY * ((z0 - pc) ** 2 + (z1 - lfc) ** 2)
        return loss_fn(pc, math.exp(lfc)) + pen

    dp = max(_NM_STEP_P_MIN, _NM_STEP_P * abs(p_init))
    if p_init + dp > p_hi:
        dp = -dp
    dlf = -_NM_STEP_LF if lf_init + _NM_STEP_LF > lf_hi else _NM_STEP_LF
    simplex = np.array(
        [[p_init, lf_init], [p_init + dp, lf_init], [p_init, lf_init + dlf]],
        dtype=float,
    )
    res = minimize(
        obj,
        [p_init, lf_init],
        method="Nelder-Mead",
        options={
            "initial_simplex": simplex,
            "xatol": _NM_XATOL,
            "fatol": _NM_FATOL,
            "maxiter": _NM_MAXITER,
        },
    )
    p_opt = max(p_lo, min(p_hi, float(res.x[0])))
    lf_opt = max(lf_lo, min(lf_hi, float(res.x[1])))
    return p_opt, math.exp(lf_opt)


def _canonical_sort_rows(cs, ex4, ex6):
    """Sort training rows deterministically for exact permutation invariance."""
    order = sorted(
        range(len(cs)),
        key=lambda i: (tuple(float(v) for v in cs[i]), float(ex4[i]), float(ex6[i])),
    )
    return cs[order], ex4[order], ex6[order]


def _train_d(instances):
    """Fit (p_0, f_d) in [0, 10] x [0.05, sqrt(2)] for channel 'd'."""
    cs = np.array([x["coeff"]["d"][:_N_COEFF] for x in instances], dtype=float)
    ex4 = np.array([x["exact"]["4"]["d"] for x in instances], dtype=float)
    ex6 = np.array([x["exact"]["6"]["d"] for x in instances], dtype=float)
    cs, ex4, ex6 = _canonical_sort_rows(cs, ex4, ex6)

    c0 = cs[:, 0]
    a_2d = cs / c0[:, None]
    u_2d = _pow_norm_series(a_2d, -POWER_D, _N_COEFF)
    u_2d[:, 0] = 0.0
    u_2d /= POWER_D
    r10 = _parseval_radius_l2(u_2d, SCALE_ORDER)
    rho2 = _inv_parseval_r2(u_2d)
    le6 = np.log(ex6 / c0)
    le4 = np.log(ex4 / c0)

    p_grid = np.r_[PARAM_MIN, np.geomspace(_GRID_P_MIN, PARAM_MAX, _GRID_N - 1)]
    lf_lo, lf_hi = math.log(F_MIN), math.log(F_MAX)
    lf_grid = np.linspace(lf_lo, lf_hi, _GRID_N)
    f_grid = np.exp(lf_grid)

    def grid_err(u_val, le):
        w_all = np.stack([_weights_d(r10, float(f), u_val) for f in f_grid], axis=0)
        g_all = np.stack(
            [_expm1_over_p_series(u_2d[:, : ORDER_D + 1], float(p) * u_val * rho2) for p in p_grid],
            axis=0,
        )
        p_arr = (p_grid[:, None] * (u_val * rho2[None, :]))[:, None, :]
        with np.errstate(over="ignore", under="ignore", invalid="ignore"):
            val = np.einsum("pnk,fnk->pfn", g_all, w_all)
            lr = _log_ratio_d_from_val(val, p_arr)
            return np.where(np.isfinite(lr), np.abs(lr - le[None, None, :]), _PENALTY)

    loss_grid = _exact_rms_grid(grid_err(6.0, le6)) + _exact_rms_grid(grid_err(4.0, le4))
    i_best, j_best = np.unravel_index(int(np.argmin(loss_grid)), loss_grid.shape)

    def loss_fn(p0, f_scale):
        lr6 = _eval_d_batch_lr(u_2d, rho2, r10, p0, f_scale, 6.0)
        lr4 = _eval_d_batch_lr(u_2d, rho2, r10, p0, f_scale, 4.0)
        e6 = np.where(np.isfinite(lr6), np.abs(lr6 - le6), _PENALTY)
        e4 = np.where(np.isfinite(lr4), np.abs(lr4 - le4), _PENALTY)
        return _exact_rms(e6) + _exact_rms(e4)

    return _polish_2d(
        loss_fn, float(p_grid[i_best]), float(lf_grid[j_best]),
        PARAM_MIN, PARAM_MAX, lf_lo, lf_hi,
    )


def _train_q(instances):
    """Fit (alpha_q, f_q) in [0, 10] x [0.05, sqrt(2)] for channel 'q'."""
    cs = np.array([x["coeff"]["q"][:_N_COEFF] for x in instances], dtype=float)
    ex4 = np.array([x["exact"]["4"]["q"] for x in instances], dtype=float)
    ex6 = np.array([x["exact"]["6"]["q"] for x in instances], dtype=float)
    cs, ex4, ex6 = _canonical_sort_rows(cs, ex4, ex6)

    c0 = cs[:, 0]
    a_2d = cs / c0[:, None]
    b_2d = _pow_norm_series(a_2d, -POWER_Q, _N_COEFF)
    r10 = _parseval_radius_l2(a_2d, SCALE_ORDER)
    le6 = np.log(ex6 / c0)
    le4 = np.log(ex4 / c0)

    al_grid = np.r_[PARAM_MIN, np.geomspace(_GRID_P_MIN, PARAM_MAX, _GRID_N - 1)]
    lf_lo, lf_hi = math.log(F_MIN), math.log(F_MAX)
    lf_grid = np.linspace(lf_lo, lf_hi, _GRID_N)
    f_grid = np.exp(lf_grid)
    t_all = np.stack([_omw_toeplitz(float(al), ORDER_Q + 1) @ _M_Q for al in al_grid], axis=0)

    def grid_err(u_val, le):
        err = np.empty((_GRID_N, _GRID_N, len(c0)), dtype=float)
        with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
            for j, f_val in enumerate(f_grid):
                cc = float(f_val) * r10
                x = u_val / cc
                rt = np.hypot(1.0, x)
                w = x / rt
                omw = 1.0 / (rt * (rt + x))
                wp = w[:, None] ** _IDX_Q[None, :]
                bc = b_2d * (cc[:, None] ** _IDX_Q[None, :])
                denom = np.einsum("nr,arj,nj->an", wp, t_all, bc)
                ok = np.isfinite(denom) & (denom > 0.0)
                lr = al_grid[:, None] * np.log(omw)[None, :] - np.log(np.where(ok, denom, 1.0))
                ok = ok & np.isfinite(lr) & (np.abs(lr) < _EXP_LIMIT)
                err[:, j, :] = np.where(ok, np.abs(lr - le[None, :]), _PENALTY)
        return err

    loss_grid = _exact_rms_grid(grid_err(6.0, le6)) + _exact_rms_grid(grid_err(4.0, le4))
    i_best, j_best = np.unravel_index(int(np.argmin(loss_grid)), loss_grid.shape)

    def loss_fn(alpha, f_scale):
        t_mat = _omw_toeplitz(alpha, ORDER_Q + 1) @ _M_Q
        lr6 = _eval_q_batch_lr(b_2d, r10, alpha, f_scale, 6.0, t_mat)
        lr4 = _eval_q_batch_lr(b_2d, r10, alpha, f_scale, 4.0, t_mat)
        e6 = np.where(np.isfinite(lr6), np.abs(lr6 - le6), _PENALTY)
        e4 = np.where(np.isfinite(lr4), np.abs(lr4 - le4), _PENALTY)
        return _exact_rms(e6) + _exact_rms(e4)

    return _polish_2d(
        loss_fn, float(al_grid[i_best]), float(lf_grid[j_best]),
        PARAM_MIN, PARAM_MAX, lf_lo, lf_hi,
    )


def _eval_d_single(coeff_arr, p0, f_scale, u_val):
    """Evaluate channel 'd' on a single coefficient array."""
    status, c0, a_sc, u_sc = _normalize_single(coeff_arr, u_val)
    if status == "nan":
        return float("nan")
    if status == "const":
        return c0
    u_2d = _pow_norm_series(a_sc, -POWER_D, _N_COEFF)
    u_2d[0, 0] = 0.0
    u_2d /= POWER_D
    if not bool(np.all(np.isfinite(u_2d))):
        return float("nan")
    r10 = _parseval_radius_l2(u_2d, SCALE_ORDER)
    rho2 = _inv_parseval_r2(u_2d)
    if not (math.isfinite(float(r10[0])) and float(r10[0]) > 0.0 and math.isfinite(float(rho2[0]))):
        return float("nan")
    lr = float(_eval_d_batch_lr(u_2d, rho2, r10, p0, f_scale, u_sc)[0])
    if not math.isfinite(lr):
        return float("nan")
    out = c0 * math.exp(lr)
    return out if math.isfinite(out) else float("nan")


def _eval_q_single(coeff_arr, alpha, f_scale, u_val, t_mat=None):
    """Evaluate channel 'q' on a single coefficient array."""
    status, c0, a_sc, u_sc = _normalize_single(coeff_arr, u_val)
    if status == "nan":
        return float("nan")
    if status == "const":
        return c0
    b_2d = _pow_norm_series(a_sc, -POWER_Q, _N_COEFF)
    if not bool(np.all(np.isfinite(b_2d))):
        return float("nan")
    r10 = _parseval_radius_l2(a_sc, SCALE_ORDER)
    if not (math.isfinite(float(r10[0])) and float(r10[0]) > 0.0):
        return float("nan")
    lr = float(_eval_q_batch_lr(b_2d, r10, alpha, f_scale, u_sc, t_mat)[0])
    if not math.isfinite(lr):
        return float("nan")
    out = c0 * math.exp(lr)
    return out if math.isfinite(out) else float("nan")


def train(instances):
    """Fit per-channel hyperbolic conformal-map parameters from one cluster."""
    p0_d, f_d = _train_d(instances)
    al_q, f_q = _train_q(instances)
    t_q = _omw_toeplitz(al_q, ORDER_Q + 1) @ _M_Q

    def rule(coeff, channel, U):
        if channel == "d":
            return _eval_d_single(coeff["d"], p0_d, f_d, U)
        if channel == "q":
            return _eval_q_single(coeff["q"], al_q, f_q, U, t_q)
        raise ValueError(f"Unsupported channel: {channel}")

    rule.fitted = {"d": (p0_d, f_d), "q": (al_q, f_q)}
    return rule
