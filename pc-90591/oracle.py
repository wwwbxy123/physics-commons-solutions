"""Untrusted floating-point witness generator for KS at L = 22.

Computes approximate Chebyshev-in-time trajectories u_bar(t) and linearized
tangent trajectories psi_bar(t) for the Kuramoto-Sivashinsky equation

    u_t + u u_x + u_xx + u_xxxx = 0,   u(t, x + 22) = u(t, x),

in Fourier modes a_k (k >= 1, a_{-k} = conj(a_k), a_0 = 0):

    da_k/dt = (q_k^2 - q_k^4) a_k - (i q_k / 2) (a * a)_k,   q_k = pi k / 11.

Nothing computed here is trusted by verify.py; every returned array is treated
purely as a candidate polynomial witness and converted to exact
dyadic arb values before all defects, jumps, inverses, and bounds are verified.
"""
import numpy as np

L = 22.0


def _cheb_lobatto_ops(p):
    """Chebyshev-Lobatto nodes s_0=-1 < ... < s_p=+1, diff matrix, and val->coeff."""
    j = np.arange(p + 1)
    # Ascending order: s[0] = -1, s[p] = +1
    s = -np.cos(np.pi * j / p)
    # Vandermonde V[m, l] = T_l(s[m])
    V = np.cos(np.outer(np.pi * (p - j) / p, j))
    # Exact Chebyshev differentiation in coefficient space: C_d (p+1, p+1)
    Cd = np.zeros((p + 1, p + 1))
    for l in range(1, p + 1):
        b = np.zeros(p + 2)
        for r in range(l - 1, 0, -1):
            b[r] = b[r + 2] + (2 * (r + 1) if r + 1 == l else 0.0)
        b[0] = 0.5 * b[2] + (1.0 if l == 1 else 0.0)
        Cd[:p, l] = b[:p]
    # Exact inverse of V (DCT-I)
    Vinv = np.linalg.inv(V)
    D = V @ Cd @ Vinv
    return s, V, Vinv, D


_OPS_CACHE = {}


def get_ops(p):
    if p not in _OPS_CACHE:
        _OPS_CACHE[p] = _cheb_lobatto_ops(p)
    return _OPS_CACHE[p]


def _full_from_pos(a):
    """a: (..., M) for k=1..M -> (..., 2M+1) for k=-M..M with a_0=0."""
    M = a.shape[-1]
    out = np.zeros(a.shape[:-1] + (2 * M + 1,), dtype=np.complex128)
    out[..., M + 1:] = a
    out[..., :M] = np.conj(a[..., ::-1])
    return out


def _self_conv_pos(a):
    """Direct (a * a)_k for k=1..M, a shape (n, M). Avoids FFT noise on tiny tails."""
    n, M = a.shape
    af = _full_from_pos(a)  # index idx = k + M
    out = np.zeros((n, M), dtype=np.complex128)
    for k in range(1, M + 1):
        # m from k-M to M, so k-m from M down to k-M
        out[:, k - 1] = np.sum(af[:, k:2 * M + 1] * af[:, k:2 * M + 1][:, ::-1], axis=1)
    return out


def _build_conv_mat(a_row, M_psi):
    """Build real (2*M_psi, 2*M_psi) matrix B such that B @ psi = i q_k (a * psi)_k."""
    M = len(a_row)
    af = np.zeros(2 * M + 1, dtype=np.complex128)
    af[M + 1:] = a_row
    af[:M] = np.conj(a_row[::-1])
    ks = np.arange(1, M_psi + 1)[:, None]
    ms = np.arange(1, M_psi + 1)[None, :]
    q = (np.pi / 11.0) * ks
    idx_m = ks - ms + M
    idx_p = ks + ms + M
    alpha = np.where((idx_m >= 0) & (idx_m <= 2 * M), af[np.clip(idx_m, 0, 2 * M)], 0.0)
    beta = np.where((idx_p >= 0) & (idx_p <= 2 * M), af[np.clip(idx_p, 0, 2 * M)], 0.0)
    B = np.empty((2 * M_psi, 2 * M_psi), dtype=np.float64)
    B[:M_psi, :M_psi] = -q * (alpha.imag + beta.imag)
    B[:M_psi, M_psi:] = -q * (alpha.real - beta.real)
    B[M_psi:, :M_psi] = q * (alpha.real + beta.real)
    B[M_psi:, M_psi:] = q * (-alpha.imag + beta.imag)
    return B


def _mode_solvers(h, p, M):
    """Precompute inverse of ((2/h) D - lam_k I) with row 0 = e_0^T for k=1..M."""
    _, _, _, D = get_ops(p)
    Dt = (2.0 / h) * D
    ks = np.arange(1, M + 1, dtype=np.float64)
    q = (np.pi / 11.0) * ks
    lam = q**2 - q**4
    invs = np.empty((M, p + 1, p + 1), dtype=np.float64)
    for k in range(M):
        A = Dt.copy()
        A[np.diag_indices(p + 1)] -= lam[k]
        A[0, :] = 0.0
        A[0, 0] = 1.0
        invs[k] = np.linalg.inv(A)
    return invs, q, lam


def solve_u_substep(a0, h, p_u, M, max_iter=40, tol=1e-15):
    """Solve KS on [0, h] by implicit Chebyshev-Picard collocation.

    a0: complex (M,) initial modes k=1..M.
    Returns (c_u, a_end) where c_u has shape (p_u+1, M) complex Chebyshev coeffs.
    """
    _, _, Vinv, _ = get_ops(p_u)
    invs, q, lam = _mode_solvers(h, p_u, M)
    # Solve for increment dU = U - a0 to avoid cancellation when h is tiny
    dU = np.zeros((p_u + 1, M), dtype=np.complex128)
    fac = -0.5j * q[None, :]
    lam_a0 = lam * a0
    for it in range(max_iter):
        U = a0[None, :] + dU
        F = lam_a0[None, :] + fac * _self_conv_pos(U)
        F[0, :] = 0.0
        dU_new = np.einsum('kmj,jk->mk', invs, F)
        diff = np.max(np.abs(dU_new - dU))
        dU = dU_new
        if diff < tol * max(min(h, 1.0), 1e-12):
            break
    c_u = Vinv @ dU
    c_u[0, :] += a0
    # Enforce exact endpoint a_end = sum c_u
    a_end = np.sum(c_u, axis=0)
    return c_u, a_end


def eval_cheb(c, s):
    """Evaluate Chebyshev series c (p+1, ...) at nodes s (n,)."""
    p = c.shape[0] - 1
    T = np.empty((len(s), p + 1), dtype=np.float64)
    T[:, 0] = 1.0
    if p >= 1:
        T[:, 1] = s
    for j in range(2, p + 1):
        T[:, j] = 2.0 * s * T[:, j - 1] - T[:, j - 2]
    return np.tensordot(T, c, axes=(1, 0))


def solve_psi_substep(c_u, psi0, h, p_psi, M_psi, max_iter=40, tol=1e-15):
    """Solve d(psi)/dt = L psi - B(u_bar(t)) psi on [0, h] for d columns.

    c_u: complex (p_u+1, M) Chebyshev coeffs of u_bar on [0, h].
    psi0: real (2*M_psi, d) initial tangent columns.
    Returns (c_psi, psi_end) where c_psi has shape (p_psi+1, 2*M_psi, d).
    """
    s, _, Vinv, _ = get_ops(p_psi)
    invs, _, lam = _mode_solvers(h, p_psi, M_psi)
    U_nodes = eval_cheb(c_u, s)  # (p_psi+1, M)
    Bs = np.stack([_build_conv_mat(U_nodes[m], M_psi) for m in range(p_psi + 1)], axis=0)
    d = psi0.shape[1]
    invs2 = np.concatenate([invs, invs], axis=0)  # (2*M_psi, p+1, p+1)
    if h < 1e-3:
        # Solve for increment dPsi = Psi - psi0 to avoid (2/h) cancellation on tiny h
        lam2 = np.concatenate([lam, lam])
        lam_p0 = lam2[:, None] * psi0
        dPsi = np.zeros((p_psi + 1, 2 * M_psi, d), dtype=np.float64)
        for it in range(max_iter):
            Psi = psi0[None, :, :] + dPsi
            F = lam_p0[None, :, :] - np.einsum('mij,mjr->mir', Bs, Psi)
            F[0, :, :] = 0.0
            dPsi_new = np.einsum('imj,jir->mir', invs2, F)
            diff = np.max(np.abs(dPsi_new - dPsi))
            dPsi = dPsi_new
            if diff < tol * max(h, 1e-12):
                break
        c_psi = np.tensordot(Vinv, dPsi, axes=(1, 0))
        c_psi[0, :, :] += psi0
    else:
        Psi = np.zeros((p_psi + 1, 2 * M_psi, d), dtype=np.float64)
        for it in range(max_iter):
            F = -np.einsum('mij,mjr->mir', Bs, Psi)
            F[0, :, :] = psi0
            Psi_new = np.einsum('imj,jir->mir', invs2, F)
            diff = np.max(np.abs(Psi_new - Psi))
            Psi = Psi_new
            if diff < tol:
                break
        c_psi = np.tensordot(Vinv, Psi, axes=(1, 0))
    psi_end = np.sum(c_psi, axis=0)
    return c_psi, psi_end


def make_substep_witness(a0_re, a0_im, psi0_list, h_num, h_den, p_u, p_psi, M, M_psi):
    """Interface callable from verify.py without verify.py importing numpy."""
    h = float(h_num) / float(h_den)
    a0 = np.asarray(a0_re, dtype=np.float64) + 1j * np.asarray(a0_im, dtype=np.float64)
    psi0 = np.asarray(psi0_list, dtype=np.float64)
    c_u, _ = solve_u_substep(a0, h, p_u, M)
    c_psi, _ = solve_psi_substep(c_u, psi0, h, p_psi, M_psi)
    return c_u.real.tolist(), c_u.imag.tolist(), c_psi.tolist()
