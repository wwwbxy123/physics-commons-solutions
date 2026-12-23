"""Standalone rigorous ball-arithmetic verifier for PC-90621.

Certifies a rigorous two-sided enclosure k_lo < k_c <= k_hi and the endpoint
limit lim_{k -> k_c^-} lambda(k) = -nu_0 for the unique maximal real shear-mode
eigenvalue branch of the linearized three-dimensional hard-sphere Boltzmann
operator B_k = L - i k xi_z on the shear sector S (nu_0 = 4 sqrt(2 pi)).

Every proof inequality is verified in exact rational arithmetic
(fractions.Fraction), exact integer arithmetic (python-flint fmpz_mat and
overflow-checked numpy.int64), or rigorous ball arithmetic (python-flint arb,
acb, arb_poly, arb_series, arb_mat), with explicit require() checks raising
RuntimeError (active under python -O). Floating-point arithmetic (numpy.float64
and Python float) is used solely for uncertified guidance and candidates:
preconditioners (Cholesky factors, orthogonal matrices, coupling matrix X,
diagonal D^{-1}, PSD factors L_E, and sub-box trial vectors (z_j, y_{0,j})), weighted Cauchy-Schwarz weights,
candidate step/box sizes, tau parameters, sub-box splitting and fast-screen
eigvalsh checks, backward-recurrence padding lengths, integer rounding targets,
and initial guesses in choose_dyadic_exp and directed-rounding formatters
(plus non-certified decimal display of exact rational coordinates and
diagnostic messages);
every candidate, weight, and rounding error is converted to exact values and
verified strictly in ball arithmetic.
"""
from __future__ import annotations
import argparse
import math
import sys
import time
from fractions import Fraction
from math import comb
import numpy as np
import flint
from flint import arb, acb, arb_mat, arb_poly, arb_series, fmpz_mat, ctx


# ===========================================================================
# 1. Fast ball-arithmetic and matrix-certification helpers
# ===========================================================================

def require(cond: bool, msg: str = "verification check failed") -> None:
    if not cond:
        raise RuntimeError(msg)

def arb_from_frac(q: Fraction) -> arb:
    return arb(q.numerator) / arb(q.denominator)

def arb_abs_ub(x: arb) -> arb:
    if not x.is_finite():
        raise RuntimeError(f"Non-finite arb: {x}")
    return abs(x).upper()

def fmt_lb(x: arb, dec: int, sign: bool = False) -> str:
    """Format a guaranteed decimal lower bound on x with `dec` fractional digits."""
    require(x.is_finite(), f"Non-finite arb in fmt_lb: {x}")
    xl = x.lower()
    scale = 10 ** dec
    n = math.floor(float(xl) * scale)
    while not (arb(n) <= xl * scale):
        n -= 1
    while arb(n + 1) <= xl * scale:
        n += 1
    neg = n < 0
    an = -n if neg else n
    prefix = "-" if neg else ("+" if sign else "")
    return f"{prefix}{an // scale}.{an % scale:0{dec}d}"

def fmt_ub(x: arb, dec: int) -> str:
    """Format a guaranteed decimal upper bound on x with `dec` fractional digits."""
    require(x.is_finite(), f"Non-finite arb in fmt_ub: {x}")
    xu = x.upper()
    scale = 10 ** dec
    n = math.ceil(float(xu) * scale)
    while not (xu * scale <= arb(n)):
        n += 1
    while xu * scale <= arb(n - 1):
        n -= 1
    neg = n < 0
    an = -n if neg else n
    prefix = "-" if neg else ""
    return f"{prefix}{an // scale}.{an % scale:0{dec}d}"

def fmt_sci_ub(x: arb, dec: int = 2) -> str:
    """Format a guaranteed scientific-notation upper bound on nonnegative x."""
    require(x.is_finite() and x.lower() >= 0, f"Invalid arb in fmt_sci_ub: {x}")
    xu = x.upper()
    if xu.is_zero():
        return f"0.{'0' * dec}e+00"
    exp = math.floor(math.log10(float(xu))) if float(xu) > 0 else -300
    def p10(e: int) -> arb:
        return arb(10 ** e) if e >= 0 else arb(1) / arb(10 ** (-e))
    while xu < p10(exp):
        exp -= 1
    while not (xu < p10(exp + 1)):
        exp += 1
    scale = 10 ** dec
    q = xu * p10(dec - exp)
    n = math.ceil(float(q.upper()))
    while not (q <= arb(n)):
        n += 1
    while q <= arb(n - 1):
        n -= 1
    if n >= 10 * scale:
        n = scale
        exp += 1
    return f"{n // scale}.{n % scale:0{dec}d}e{exp:+03d}"

def arb_mat_to_np(M: arb_mat) -> np.ndarray:
    nr, nc = M.nrows(), M.ncols()
    return np.fromiter((float(x.mid()) for x in M.entries()), dtype=np.float64, count=nr * nc).reshape(nr, nc)

def np_to_arb_mat(A: np.ndarray) -> arb_mat:
    require(bool(np.all(np.isfinite(A))), "Non-finite numpy candidate matrix")
    return arb_mat(A.tolist())

def arb_mat_eye(n: int, scale: arb | None = None) -> arb_mat:
    M = arb_mat(n, n)
    v = arb(1) if scale is None else scale
    for i in range(n):
        M[i, i] = v
    return M

def _ball_col(n: int) -> arb_mat:
    """n x 1 column vector with every entry equal to [-1, 1] = arb(0, 1)."""
    return arb_mat(n, 1, [arb(0, 1)] * n)

def arb_mat_gershgorin(M: arb_mat) -> tuple[arb, arb]:
    """Rigorous (lam_min_lb, lam_max_ub) for every real symmetric matrix in M.
    Uses M_off * [-1, 1]^n in C (FLINT): since sum_{j!=i} s_j a_{ij} is enclosed
    for all s_j in [-1, 1], abs((M_off * b)[i, 0]).upper() >= sum_{j!=i} |a_{ij}|!
    """
    n = M.nrows()
    require(n == M.ncols(), 'n == M.ncols()')
    # Copy M with zeroed diagonal (without mutating M)
    diag = [M[i, i] for i in range(n)]
    M_off = arb_mat(M)
    z = arb(0)
    for i in range(n):
        M_off[i, i] = z
    rb = M_off * _ball_col(n)
    lo = None
    hi = None
    for i in range(n):
        d = diag[i]
        if not d.is_finite():
            raise RuntimeError(f"Non-finite diagonal in Gershgorin row {i}")
        r = arb_abs_ub(rb[i, 0])
        li = (d - r).lower()
        hi_i = (d + r).upper()
        lo = li if lo is None else min(lo, li)
        hi = hi_i if hi is None else max(hi, hi_i)
    return lo, hi

def arb_mat_op_ub(M: arb_mat) -> arb:
    """Rigorous upper bound on ||M||_2 via sqrt(||M||_1 * ||M||_inf), using C-level [-1,1] multiply."""
    nr, nc = M.nrows(), M.ncols()
    rb = M * _ball_col(nc)
    rmax = max((arb_abs_ub(rb[i, 0]) for i in range(nr)), default=arb(0))
    cb = arb_mat(1, nr, [arb(0, 1)] * nr) * M
    cmax = max((arb_abs_ub(cb[0, j]) for j in range(nc)), default=arb(0))
    return (rmax * cmax).sqrt().upper()

def certify_spd_chol(M: arb_mat, label: str = "") -> tuple[arb_mat, arb, arb]:
    Mf = arb_mat_to_np(M)
    Mf = 0.5 * (Mf + Mf.T)
    diag = np.diag(Mf)
    if np.any(diag <= 0):
        raise RuntimeError(f"certify_spd_chol({label}): nonpositive diag min={diag.min():.3e}")
    d = 1.0 / np.sqrt(diag)
    Ms = (d[:, None] * Mf) * d[None, :]
    try:
        L = np.linalg.cholesky(Ms)
    except np.linalg.LinAlgError as exc:
        ev = np.linalg.eigvalsh(Ms)
        raise RuntimeError(f"certify_spd_chol({label}): float chol failed, min eig={ev[0]:.3e}") from exc
    Rf = np.linalg.solve(L, np.diag(d))
    R = np_to_arb_mat(Rf)
    B = R * M * R.transpose()
    lo, hi = arb_mat_gershgorin(B)
    require(lo > 0 and hi > 0, f"certify_spd_chol({label}): Gershgorin [{float(lo):.3e}, {float(hi):.3e}]")
    return R, lo, hi

def certify_sym_eigs(M: arb_mat) -> tuple[arb, arb]:
    """Rigorous (lam_min_lb, lam_max_ub) for every real symmetric A in M.
    For n > 80, quantizes M to an exact symmetric dyadic fmpz_mat (bounding
    ||A - M_q||_2 in arb and applying Weyl's inequality) and Q to an exact
    dyadic fmpz_mat so congruence runs in exact integer arithmetic without
    mixed-exponent arb_mat slowdown."""
    n = M.nrows()
    require(n == M.ncols(), 'n == M.ncols()')
    if n <= 80:
        Mf = arb_mat_to_np(M)
        Mf = 0.5 * (Mf + Mf.T)
        _, Qf = np.linalg.eigh(Mf)
        Q = np_to_arb_mat(Qf)
        QT = Q.transpose()
        lo, hi = arb_mat_gershgorin(QT * M * Q)
        glo, ghi = arb_mat_gershgorin(QT * Q)
        require(glo > 0, 'glo > 0')
        lmin = (lo / ghi).lower() if lo >= 0 else (lo / glo).lower()
        lmax = (hi / glo).upper() if hi >= 0 else (hi / ghi).upper()
        return lmin, lmax
    Mz, eM, dM, Mf = quantize_fmpz_sym(M, bits=49)
    if Mz is None:
        return arb(0), arb(0)
    _, Qf = np.linalg.eigh(Mf)
    require(bool(np.all(np.isfinite(Qf))), "Non-finite eigenvectors")
    Qi = np.clip(np.rint(Qf * float(1 << 49)), -float(_I50), float(_I50 - 1)).astype(np.int64)
    Qz = fmpz_mat(Qi.tolist())
    QTz = Qz.transpose()
    B = arb_mat(QTz * (Mz * Qz)) * pow2_arb(-(eM + 98))
    GQ = arb_mat(QTz * Qz) * pow2_arb(-98)
    lo, hi = arb_mat_gershgorin(B)
    glo, ghi = arb_mat_gershgorin(GQ)
    require(glo > 0, 'glo > 0')
    lmin = (lo / ghi) if lo >= 0 else (lo / glo)
    lmax = (hi / glo) if hi >= 0 else (hi / ghi)
    return (lmin - dM).lower(), (lmax + dM).upper()

def arb_mat_block_diag(blocks: list[arb_mat]) -> arb_mat:
    n = sum(b.nrows() for b in blocks)
    out = arb_mat(n, n)
    off = 0
    for b in blocks:
        m = b.nrows()
        for i in range(m):
            for j in range(m):
                out[off + i, off + j] = b[i, j]
        off += m
    return out

def arb_mat_put_block(dst: arb_mat, r0: int, c0: int, src: arb_mat) -> None:
    nr, nc = src.nrows(), src.ncols()
    for i in range(nr):
        for j in range(nc):
            dst[r0 + i, c0 + j] = src[i, j]

def arb_mat_round(M: arb_mat) -> arb_mat:
    return M * arb(1)

def vec_l2_ub(v: list[arb]) -> arb:
    s = arb(0)
    for x in v:
        s += x * x
    return s.sqrt().upper()

_I50 = 1 << 50
_I60 = 1 << 60
_I61 = 1 << 61

def pow2_arb(k: int) -> arb:
    """Exact arb equal to 2^k."""
    if k >= 0:
        return arb(1 << k)
    return arb(1) / arb(1 << (-k))

def choose_dyadic_exp(peak: arb, bits: int = 50) -> int:
    """Return integer E such that peak * 2^E < 2^bits (for exact/finite peak > 0)."""
    require(peak.is_finite() and peak > 0, "choose_dyadic_exp requires peak > 0")
    lim = pow2_arb(bits)
    lg = float((peak.log() / arb(2).log()).upper())
    E = (bits - 1) - math.floor(lg)
    while not (peak * pow2_arb(E) < lim):
        E -= 1
    while peak * pow2_arb(E + 1) < lim:
        E += 1
    return E

def quantize_fmpz(M: arb_mat, bits: int = 50) -> tuple[fmpz_mat | None, int, arb]:
    """Quantize M to exact 2^{-e} Mz (fmpz_mat) with certified ||A - 2^{-e} Mz||_2 <= dM."""
    nr, nc = M.nrows(), M.ncols()
    rb = M * _ball_col(nc)
    r_inf = max((arb_abs_ub(rb[i, 0]) for i in range(nr)), default=arb(0))
    if r_inf.is_zero():
        return None, 0, arb(0)
    e = choose_dyadic_exp(r_inf, bits)
    Ms = M * pow2_arb(e)
    lim = 1 << bits
    Mf = arb_mat_to_np(Ms)
    Qi = np.clip(np.rint(Mf), -float(lim), float(lim - 1)).astype(np.int64)
    Mz = fmpz_mat(Qi.tolist())
    dM = (arb_mat_op_ub(Ms - arb_mat(Mz)) * pow2_arb(-e)).upper()
    return Mz, e, dM

def quantize_fmpz_sym(M: arb_mat, bits: int = 49) -> tuple[fmpz_mat | None, int, arb, np.ndarray | None]:
    """Quantize M (enclosing a symmetric A) to strictly symmetric 2^{-e} Mz
    with certified ||A - 2^{-e} Mz||_2 <= dM. Also returns float64 Mf = 0.5*(Ms+Ms.T)."""
    n = M.nrows()
    require(n == M.ncols(), "quantize_fmpz_sym expects square matrix")
    rb = M * _ball_col(n)
    r_inf = max((arb_abs_ub(rb[i, 0]) for i in range(n)), default=arb(0))
    if r_inf.is_zero():
        return None, 0, arb(0), None
    e0 = choose_dyadic_exp(r_inf, bits)
    Ms = M * pow2_arb(e0)
    lim = 1 << bits
    Mf = arb_mat_to_np(Ms)
    Qi = np.clip(np.rint(Mf), -float(lim), float(lim - 1)).astype(np.int64)
    Qs = Qi + Qi.T  # strictly symmetric, entries in [-2^{bits+1}, 2^{bits+1}-2]
    Mz = fmpz_mat(Qs.tolist())
    e = e0 + 1
    dM = (arb_mat_op_ub(Ms * 2 - arb_mat(Mz)) * pow2_arb(-e)).upper()
    return Mz, e, dM, 0.5 * (Mf + Mf.T)

def np_to_dyadic_fmpz(A: np.ndarray, bits: int = 49) -> tuple[fmpz_mat, int, arb_mat]:
    """Convert finite float64 candidate A to an exact dyadic matrix X = 2^{-e} Xz."""
    require(bool(np.all(np.isfinite(A))), "Non-finite candidate matrix")
    pk = float(np.max(np.abs(A))) if A.size else 0.0
    if pk == 0.0:
        Xz = fmpz_mat(A.shape[0], A.shape[1])
        return Xz, 0, arb_mat(A.shape[0], A.shape[1])
    e = choose_dyadic_exp(arb(pk), bits)
    lim = 1 << bits
    Qi = np.clip(np.rint(np.ldexp(A, e)), -float(lim), float(lim - 1)).astype(np.int64)
    Xz = fmpz_mat(Qi.tolist())
    return Xz, e, arb_mat(Xz) * pow2_arb(-e)

def fast_cong(Xz: fmpz_mat, XTz: fmpz_mat, eX: int, X_norm: arb, M: arb_mat) -> tuple[arb_mat, arb]:
    """Compute (C, err) with C symmetric enclosing X^T M_q X and ||X^T A X - C||_2 <= err
    for exact X = 2^{-eX} Xz (||X||_2 <= X_norm) and any symmetric A in M."""
    nc = Xz.ncols()
    Mz, eM, dM, _ = quantize_fmpz_sym(M, bits=49)
    if Mz is None:
        return arb_mat(nc, nc), arb(0)
    C = arb_mat(XTz * (Mz * Xz)) * pow2_arb(-(eM + 2 * eX))
    return C, (dM * X_norm * X_norm).upper()

def fast_mul_right(M: arb_mat, Xz: fmpz_mat, eX: int, X_norm: arb) -> tuple[arb_mat, arb]:
    """Compute (C, err) with ||A X - C||_2 <= err for exact X = 2^{-eX} Xz."""
    Mz, eM, dM = quantize_fmpz(M, bits=50)
    if Mz is None:
        return arb_mat(M.nrows(), Xz.ncols()), arb(0)
    C = arb_mat(Mz * Xz) * pow2_arb(-(eM + eX))
    return C, (dM * X_norm).upper()

def fast_gram(P: arb_mat) -> tuple[arb_mat, arb]:
    """Compute (C, err) with C symmetric enclosing P_q^T P_q and ||P^T P - P_q^T P_q||_2 <= err."""
    nc = P.ncols()
    Pz, eP, dP = quantize_fmpz(P, bits=50)
    if Pz is None:
        return arb_mat(nc, nc), arb(0)
    nP = arb_mat_op_ub(P)
    C = arb_mat(Pz.transpose() * Pz) * pow2_arb(-2 * eP)
    return C, (2 * nP * dP + dP * dP).upper()

def split_i64_25(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Exact split X = hi * 2^25 + lo with |hi| <= 2^25 and 0 <= lo < 2^25."""
    require(X.dtype == np.int64, "split_i64_25 expects int64")
    mn = int(X.min()); mx = int(X.max())
    require(mn >= -_I50 and mx < _I50, f"split_i64_25 out of range: [{mn}, {mx}]")
    hi = X >> 25
    lo = X - (hi << 25)
    require(int(lo.min()) >= 0 and int(lo.max()) < (1 << 25), "split_i64_25 lo out of range")
    return hi, lo

def exact_i64_dot(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Exact integer A * B^T (m x n) with strict Python-int overflow guard < 2^61."""
    require(A.dtype == np.int64 and B.dtype == np.int64, "exact_i64_dot expects int64")
    require(A.ndim == 2 and B.ndim == 2 and A.shape[1] == B.shape[1], "exact_i64_dot shape mismatch")
    K = int(A.shape[1])
    ma = max(-int(A.min()), int(A.max()))
    mb = max(-int(B.min()), int(B.max()))
    require(ma * mb * K < _I61, f"exact_i64_dot overflow guard: {ma}*{mb}*{K}")
    out = np.einsum("ik,jk->ij", A, B)
    require(out.dtype == np.int64, "exact_i64_dot dtype mismatch")
    return out

def exact_i64_bdot(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Exact batched integer A[s] * B[s]^T with strict Python-int overflow guard < 2^60."""
    require(A.dtype == np.int64 and B.dtype == np.int64, "exact_i64_bdot expects int64")
    require(A.ndim == 3 and B.ndim == 3 and A.shape[0] == B.shape[0] and A.shape[2] == B.shape[2],
            "exact_i64_bdot shape mismatch")
    K = int(A.shape[2])
    ma = max(-int(A.min()), int(A.max()))
    mb = max(-int(B.min()), int(B.max()))
    require(ma * mb * K < _I60, f"exact_i64_bdot overflow guard: {ma}*{mb}*{K}")
    out = np.einsum("sik,sjk->sij", A, B)
    require(out.dtype == np.int64, "exact_i64_bdot dtype mismatch")
    return out


# ===========================================================================
# 2. Collision frequency nu(r), D(r) = nu(r) - nu0, J(r), and global bounds
# ===========================================================================

def nu0_arb() -> arb:
    return 4 * (2 * arb.pi()).sqrt()

def nu_arb(r: arb) -> arb:
    pi = arb.pi()
    sq2 = arb(2).sqrt()
    return 2 * pi * ((2 / pi).sqrt() * (-r * r / 2).exp() + (r + 1 / r) * (r / sq2).erf())

def D_arb(r: arb) -> arb:
    if not (r.is_finite() and r.lower() >= 0):
        raise RuntimeError(f"D_arb requires finite r >= 0, got {r}")
    if r.upper() < arb(1):
        r2 = r * r
        s = arb(0)
        term = arb(1)
        N = 45
        for n in range(1, N + 1):
            term = term * r2 / (2 * n)
            c = term / ((2 * n - 1) * (2 * n + 1))
            s = s + c if (n % 2 == 1) else s - c
        rem_u = arb_abs_ub(term * r2 / (2 * (N + 1)) * 2)
        return nu0_arb() * (s + arb(0, rem_u))
    return nu_arb(r) - nu0_arb()

def D_series(r_ser: arb_series) -> arb_series:
    pi = arb.pi()
    sq2 = arb(2).sqrt()
    return 2 * pi * ((2 / pi).sqrt() * (-r_ser * r_ser / 2).exp()
                     + (r_ser + r_ser.inv()) * (r_ser / sq2).erf()) - nu0_arb()

def D_acb_diff_bound(c: arb, rad: arb) -> arb:
    """Rigorous upper bound on sup_{|w - c| <= rad} |D(w) - D(c)|.
    When r_*^2 = (c - rad)^2 - rad^2 > 0, Re(w^2) >= r_*^2 on |w - c| <= rad,
    so the entire identity D'(w) = 2 sqrt(2 pi) w int_0^1 (1 - t^2) e^{-w^2 t^2/2} dt
    (Lemma 1(2)) gives |D'(w)| <= min((4/3) sqrt(2 pi) rmax, (rmax / r_*) nu'(r_*))."""
    require(c.is_finite() and rad.is_finite() and rad >= 0, "bad D_acb_diff_bound args")
    ru = rad.upper()
    rmax = (c + ru).upper()
    cl = (c - ru).lower()
    if cl > 0:
        r2 = (cl * cl - ru * ru).lower()
        if r2 > 0:
            pi = arb.pi()
            sq2 = arb(2).sqrt()
            rs = r2.sqrt()
            b1 = (arb(4) / 3 * (2 * pi).sqrt() * rmax).upper()
            nup_rs = 2 * pi * ((1 - 1 / r2) * (rs / sq2).erf()
                               + (2 / pi).sqrt() * (-r2 / 2).exp() / rs)
            b2 = (rmax * nup_rs / rs).upper()
            require(b1.is_finite() and b2.is_finite(), "Non-finite D_acb_diff_bound")
            return (ru * min(b1, b2)).upper()
    if rmax <= arb(2):
        x = rmax * rmax / 2
        s = arb(0)
        t = arb(1)
        for n in range(1, 25):
            if n > 1:
                t = t * x / (n - 1)
            s += t / ((2 * n - 1) * (2 * n + 1))
        s += t * x / 24 * x.exp()
        return (rad * nu0_arb() * rmax * s).upper()
    ru = rad.upper()
    require((c - ru).lower() > 0, "D_acb_diff_bound disk touches 0")
    w = acb(c + arb(0, ru), arb(0, ru))
    pi = arb.pi()
    sq2 = arb(2).sqrt()
    dp = 2 * pi * ((1 - 1 / (w * w)) * (w / sq2).erf() + (2 / pi).sqrt() * (-w * w / 2).exp() / w)
    return arb_abs_ub(ru * abs(dp))

def J_arb(r: arb) -> arb:
    pi = arb.pi()
    return 8 * pi * ((2 / pi).sqrt() * (-r * r / 2).exp() + r * (r / arb(2).sqrt()).erf())

def certify_bound_A(kap2_frac: Fraction = Fraction(3, 10), N: int = 1400) -> tuple[arb, arb]:
    kap2 = arb_from_frac(kap2_frac)
    two_k2 = 2 * kap2
    x0 = arb(2) / 5
    best = (2 * (x0 * x0 + two_k2)).upper()
    x1 = arb(6)
    sqpi_half = arb.pi().sqrt() / 2
    for i in range(N):
        a = x0 + (x1 - x0) * i / N
        b = x0 + (x1 - x0) * (i + 1) / N
        Fa = sqpi_half * (-a * a).exp() * acb(0, a).erf().imag
        val = (2 * (b + two_k2 / a) * (Fa + (b - a))).upper()
        require(val.is_finite(), "Non-finite Bound A bin")
        if val > best:
            best = val
    require(arb(1).exp() - 1 < 2, 'arb(1).exp() - 1 < 2')
    b3 = ((1 + two_k2 / (x1 * x1)) * (1 + 1 / (x1 * x1) + 2 * x1 * x1 * (-(2 * x1 - 1)).exp())).upper()
    require(best.is_finite() and b3.is_finite(), "Non-finite Bound A tail")
    best = max(best, b3)
    return kap2, (8 * (2 * arb.pi()).sqrt() * best).upper()

def certify_I_K1() -> arb:
    nu0 = nu0_arb()
    r0 = arb(1) / 2
    c0 = nu0 * (arb(1) / 6 - r0 * r0 / 120)
    tot = (r0 * r0 / 2) / c0
    R = arb(10)
    N = 190
    for i in range(N):
        a = r0 + (R - r0) * i / N
        b = r0 + (R - r0) * (i + 1) / N
        tot += (b - a) * (b**3 * (-a * a / 2).exp() / D_arb(a))
    tot += (R * R + 2) * (-R * R / 2).exp() / D_arb(R)
    return tot.upper()

def c1_K1_arb(ell: int, I_K1: arb) -> arb:
    return (8 * (2 * arb.pi()).sqrt() * I_K1 / ((2 * ell - 1) * (2 * ell + 1) * (2 * ell + 3))).upper()

def c1_K1_tail_arb(ell: int, rm: arb) -> arb:
    I_tail = (rm * rm + 2) * (-rm * rm / 2).exp() / D_arb(rm)
    return (8 * (2 * arb.pi()).sqrt() * I_tail / ((2 * ell - 1) * (2 * ell + 1) * (2 * ell + 3))).upper()

def c1_K1_small_arb(ell: int, r_hi: arb) -> arb:
    return (8 * (2 * arb.pi()).sqrt() * (r_hi * r_hi / 2) / ((2 * ell - 1) * (2 * ell + 1) * (2 * ell + 3))).upper()

def m_ell_ub(r: arb, ell: int, kap2: arb, C1: arb, I_K1: arb) -> arb:
    lh2 = (arb(2 * ell + 1) / 2) ** 2
    return (C1 * r * r / (lh2 + kap2 * r * r) + c1_K1_arb(ell, I_K1) * D_arb(r)).upper()

def certify_m_over_D_sup_from(ell: int, r_start: arb, kap2: arb, C1: arb, I_K1: arb) -> arb:
    require(r_start.is_finite() and r_start > 0, "r_start must be positive")
    rs = r_start.lower()
    require(rs > 0, "r_start.lower() must be positive")
    lh2 = (arb(2 * ell + 1) / 2) ** 2
    R = arb(100) if rs < arb(100) else rs
    best = arb(0)
    if rs < R:
        N = 200
        for i in range(N):
            a = rs * ((R / rs) ** (arb(i) / N))
            b = rs * ((R / rs) ** (arb(i + 1) / N))
            val = (C1 * b * b / (lh2 + kap2 * b * b) / D_arb(a)).upper()
            require(val.is_finite(), "Non-finite m/D bin")
            if val > best:
                best = val
    b3 = ((C1 / kap2) / D_arb(R)).upper()
    require(b3.is_finite(), "Non-finite m/D tail")
    return (max(best, b3) + c1_K1_arb(ell, I_K1)).upper()

def poincare_const_sq(d: int) -> arb:
    if d == 0:
        return (arb(1) / (arb.pi() ** 2)).upper()
    if d == 1:
        return (arb(1) / (4 * arb.pi() ** 2)).upper()
    def w_edge(j):
        return Fraction(1, (2*j - 1)*(2*j + 1)) + Fraction(2, (2*j + 1)*(2*j + 3))
    def w_bulk(j):
        return Fraction(4, (2*j - 1)*(2*j + 3))
    return arb_from_frac(max(w_edge(d + 1), w_edge(d + 2), w_bulk(d + 3)) / 4).upper()


# ===========================================================================
# 3. Exact semiseparable coefficients and C-backed Taylor models (arb_poly)
# ===========================================================================

def semi_coeffs_Q(ell: int) -> list[list[Fraction]]:
    def poly_mul(p, q):
        out = {}
        for (b1, a1, v1), c1 in p.items():
            for (b2, a2, v2), c2 in q.items():
                k = (b1 + b2, a1 + a2, v1 + v2)
                out[k] = out.get(k, Fraction(0)) + c1 * c2
        return {k: c for k, c in out.items() if c}
    def poly_pow(p, n):
        res = {(0, 0, 0): Fraction(1)}
        for _ in range(n):
            res = poly_mul(res, p)
        return res
    X = {(0, 1, 0): Fraction(1), (0, 0, 1): Fraction(-1)}
    S2 = {(1, 0, 0): Fraction(1), (0, 1, 0): Fraction(-1), (0, 0, 1): Fraction(1)}
    Xp = [poly_pow(X, n) for n in range(ell + 1)]
    Sp = [poly_pow(S2, n) for n in range(ell // 2 + 1)]
    total = {}
    for k in range(ell // 2 + 1):
        m = ell - 2 * k
        clk = Fraction((-1) ** k * comb(ell, k) * comb(2 * ell - 2 * k, ell), 2 ** ell)
        for j in range(m // 2 + 1):
            t1 = poly_mul(Xp[m - 2 * j], Sp[j])
            f1 = 2 * clk * comb(m, 2 * j)
            for (jb, ja, jv), c in t1.items():
                key = (jb + k, ja + k, jv + j)
                total[key] = total.get(key, Fraction(0)) + f1 * c
            if 2 * j + 1 <= m:
                t2 = poly_mul(Xp[m - 2 * j - 1], Sp[j])
                f2 = -2 * clk * comb(m, 2 * j + 1)
                for (jb, ja, jv), c in t2.items():
                    key = (jb + k, ja + k, jv + j + 1)
                    total[key] = total.get(key, Fraction(0)) + f2 * c
    rmax = ell // 2
    Q = [[Fraction(0)] * (ell - j + 1) for j in range(rmax + 1)]
    for (jb, ja, jv), c in total.items():
        if c == 0:
            continue
        require(jb + ja + jv == ell and 0 <= jb <= rmax, 'jb + ja + jv == ell and 0 <= jb <= rmax')
        Q[jb][jv] += c
    for j in range(rmax + 1):
        for n in range(j):
            require(sum(Q[j][m] * Fraction(1, 2 * m + 2 * n + 1) for m in range(len(Q[j]))) == 0, 'sum(Q[j][m] * Fraction(1, 2 * m + 2 * n + 1) for m in range(len(Q[j]))) == 0')
    return Q

def legendre_coeffs_frac(n: int) -> list[Fraction]:
    out = [Fraction(0)] * (n + 1)
    for k in range(n // 2 + 1):
        out[n - 2 * k] = Fraction((-1) ** k * comb(n, k) * comb(2 * n - 2 * k, n), 2 ** n)
    return out

def cauchy_rem(M: arb, rho: arb, K: int) -> arb:
    return (M / (rho ** K * (1 - 1 / rho))).upper()

def cauchy_rem_deriv(M: arb, rho: arb, K: int) -> arb:
    q = 1 / rho
    return (M * (q ** K) * (K * (1 - q) + q) / ((1 - q) ** 2)).upper()

_UNIT_BALL = arb(0, 1)

class TM:
    """Rigorous Taylor model f(t) = p(t) + r(t) on [-1, 1], deg(p) < K, |r(t)| <= err."""
    __slots__ = ("p", "K", "err", "_pub")
    def __init__(self, p: arb_poly, K: int, err: arb):
        self.p = p
        self.K = K
        self.err = err if err.is_exact() else err.upper()
        self._pub = None

    def abs_poly_ub(self) -> arb:
        if self._pub is None:
            # p(arb(0, 1)) strictly encloses {p(t) : t in [-1, 1]} in C!
            self._pub = abs(self.p(_UNIT_BALL)).upper()
        return self._pub

    def abs_ub(self) -> arb:
        return (self.abs_poly_ub() + self.err).upper()

    def trunc(self, K_new: int) -> TM:
        if self.p.length() <= K_new:
            return TM(self.p, K_new, self.err)
        tail_p = self.p.right_shift(K_new)
        te = abs(tail_p(_UNIT_BALL)).upper()
        return TM(self.p.truncate(K_new), K_new, (self.err + te).upper())

    def scale(self, a: arb) -> TM:
        return TM(self.p * a, self.K, (abs(a) * self.err).upper())

    def add(self, other: TM) -> TM:
        return TM(self.p + other.p, self.K, (self.err + other.err).upper())

    def sub(self, other: TM) -> TM:
        return TM(self.p - other.p, self.K, (self.err + other.err).upper())

    def mul(self, other: TM) -> TM:
        K = self.K
        prod = self.p * other.p
        if prod.length() > K:
            te = abs(prod.right_shift(K)(_UNIT_BALL))
            prod = prod.truncate(K)
        else:
            te = arb(0)
        err = te + self.abs_poly_ub() * other.err + other.abs_poly_ub() * self.err + self.err * other.err
        return TM(prod, K, err.upper())

    def mul_poly(self, q: arb_poly, q_ub: arb) -> TM:
        K = self.K
        prod = self.p * q
        if prod.length() > K:
            te = abs(prod.right_shift(K)(_UNIT_BALL))
            prod = prod.truncate(K)
        else:
            te = arb(0)
        return TM(prod, K, (te + self.err * q_ub).upper())

    def int_full(self) -> arb:
        ip = self.p.integral()
        val = ip(arb(1)) - ip(arb(-1))
        return val + arb(0, (2 * self.err).upper())

    def int_from_m1(self) -> TM:
        ip = self.p.integral()
        ip = ip - ip(arb(-1))
        return TM(ip, self.K + 1, (2 * self.err).upper()).trunc(self.K)

    def int_to_p1(self) -> TM:
        ip = self.p.integral()
        ip = ip(arb(1)) - ip
        return TM(ip, self.K + 1, (2 * self.err).upper()).trunc(self.K)

def precompute_Q_moms(Q: list[list[Fraction]], N_ps: int = 70) -> list[list[arb]]:
    out = []
    for j, Qj in enumerate(Q):
        Qj_a = [arb_from_frac(q) for q in Qj]
        row = [arb(0)] * (N_ps + 1)
        fn = arb(math.factorial(j))
        for n in range(j, N_ps + 1):
            if n > j:
                fn *= n
            s = arb(0)
            for m, qm in enumerate(Qj_a):
                if not qm.is_zero():
                    s += qm / (2 * m + 2 * n + 1)
            row[n] = s / fn
        out.append(row)
    return out

def build_semi_tms(ell: int, Q: list[list[Fraction]], Q_moms: list[list[arb]],
                   c: arb, delta: arb, K_hi: int, K_keep: int, K_d: int, rho: arb):
    old_cap = ctx.cap
    ctx.cap = K_hi
    rad = rho * delta
    r_min = (c - rad).lower()
    r_max = (c + rad).upper()
    require(r_min > 0, 'r_min > 0')

    r_ser = arb_series([c, delta])
    r2_ser = r_ser * r_ser
    r_inv = r_ser.inv()
    exp_ub = ((2 * c * rad + rad * rad) / 4).exp().upper()
    re_z2_min = (r_min * r_min - rad * rad).lower()

    ep_ser = ((r2_ser - c * c) / 4).exp()
    em_ser = (-(r2_ser - c * c) / 4).exp()
    pref2 = 4 * (2 * arb.pi()).sqrt()

    use_ps = (r_max <= arb(3))
    N_ps = len(Q_moms[0]) - 1
    if not use_ps:
        sq_pi2 = (arb.pi() / 2).sqrt()
        sq2 = arb(2).sqrt()
        emh = (-r2_ser / 2).exp()
        I_ser = [sq_pi2 * (r_ser / sq2).erf()]
        r_pow = r_ser
        for m in range(1, ell + 1):
            I_ser.append((2 * m - 1) * I_ser[-1] - r_pow * emh)
            r_pow = r_pow * r2_ser
    else:
        x_ser = -r2_ser / 2
        x_pows = [arb_series([arb(1)])]
        for _ in range(N_ps):
            x_pows.append(x_pows[-1] * x_ser)
        xm = r_max * r_max / 2
        xm_pows = [arb(1)]
        for _ in range(N_ps + 1):
            xm_pows.append(xm_pows[-1] * xm)
        r_lp1 = r_ser ** (ell + 1)

    def make_pair(ser: arb_series, M_ub: arb, extra_u: arb = arb(0)) -> tuple[TM, TM]:
        p = arb_poly(ser.coeffs())
        err = cauchy_rem(M_ub, rho, K_hi) + extra_u
        dp = p.derivative() * (arb(1) / delta)
        derr = cauchy_rem_deriv(M_ub, rho, K_hi) / delta
        if not extra_u.is_zero():
            derr += extra_u * rho / (delta * (rho - 1) ** 2)
        return TM(p, K_hi, err.upper()).trunc(K_keep), TM(dp, K_hi, derr.upper()).trunc(K_d)

    u_tms, v_tms, du_tms, dv_tms = [], [], [], []
    for j in range(ell // 2 + 1):
        Qj = Q[j]
        Q_l1 = sum((abs(arb_from_frac(q)) for q in Qj), arb(0))
        if use_ps:
            moms = Q_moms[j]
            g_ser = arb_series([arb(0)])
            g_ub = arb(0)
            for n in range(j, N_ps + 1):
                mn = moms[n]
                g_ser = g_ser + x_pows[n - j] * mn
                g_ub += abs(mn) * xm_pows[n - j]
            sign_fac = (arb(-1) / 2) ** j
            u_ser = (ep_ser * r_lp1 * g_ser) * (pref2 * sign_fac)
            base = pref2 * abs(sign_fac) * exp_ub * (r_max ** (ell + 1))
            M_u = (base * g_ub).upper()
            ps_tail = (base * Q_l1 * xm_pows[N_ps + 1 - j] / arb(math.factorial(N_ps + 1)) * xm.exp()).upper()
            ut, dut = make_pair(u_ser, M_u, ps_tail)
        else:
            acc = arb_series([arb(0)])
            for m, q in enumerate(Qj):
                if q == 0:
                    continue
                pe = ell - 2 * j - 2 * m
                rp = (r_ser ** pe) if pe >= 0 else (r_inv ** (-pe))
                acc = acc + rp * I_ser[m] * arb_from_frac(q)
            u_ser = ep_ser * acc * pref2
            require(re_z2_min > 0, 're_z2_min > 0')
            sq_r = re_z2_min.sqrt()
            int_ub = arb(0)
            df = arb(1)
            for m, q in enumerate(Qj):
                if m > 0:
                    df *= (2 * m - 1)
                if q != 0:
                    bm = min((arb(1) / (2 * m + 1)).upper(), (df * sq_pi2 / (sq_r ** (2 * m + 1))).upper())
                    int_ub += abs(arb_from_frac(q)) * bm
            M_u = (pref2 * exp_ub * (r_max ** (ell + 1 - 2 * j)) * int_ub).upper()
            ut, dut = make_pair(u_ser, M_u)

        vp = -ell + 2 * j
        v_ser = em_ser * (r_inv ** (-vp)) if vp < 0 else em_ser
        M_v = (exp_ub * (r_min ** vp)).upper()
        vt, dvt = make_pair(v_ser, M_v)
        u_tms.append(ut); v_tms.append(vt); du_tms.append(dut); dv_tms.append(dvt)

    pref1 = 2 * (2 * arb.pi()).sqrt() / (2 * ell + 1)
    ek1_ser = (-(r2_ser + c * c) / 4).exp()
    ek1_ub = (-(re_z2_min + c * c) / 4).exp().upper()
    for (coef, pa, pb) in [(pref1 / (2 * ell - 1), ell + 1, 2 - ell),
                           (-pref1 / (2 * ell + 3), ell + 3, -ell)]:
        u_ser = ek1_ser * (r_ser ** pa) * coef
        M_u = (abs(coef) * ek1_ub * (r_max ** pa)).upper()
        ut, dut = make_pair(u_ser, M_u)
        v_ser = em_ser * ((r_ser ** pb) if pb >= 0 else (r_inv ** (-pb)))
        M_v = (exp_ub * ((r_max ** pb) if pb >= 0 else (r_min ** pb))).upper()
        vt, dvt = make_pair(v_ser, M_v)
        u_tms.append(ut); v_tms.append(vt); du_tms.append(dut); dv_tms.append(dvt)

    ctx.cap = old_cap
    return u_tms, v_tms, du_tms, dv_tms


# ===========================================================================
# 4. Grid and Nystrom-Galerkin kernel builder
# ===========================================================================

def make_grid():
    F = Fraction
    edges_str = [
        "0.01", "0.014", "0.02", "0.028", "0.04", "0.056", "0.08", "0.11", "0.15", "0.21",  # 9
        "0.29", "0.40", "0.55",                                                             # 3 -> 12
        "0.85", "1.25", "1.75", "2.35", "3.0", "3.7", "4.4", "5.2",                         # 8 -> 20
        "6.0", "6.8", "7.6", "8.4", "9.2", "10.0",                                          # 6 -> 26
    ]
    gal_edges = [F(s) for s in edges_str]
    r_cut = F(13)

    def split_interval(a: Fraction, b: Fraction) -> list[tuple[Fraction, Fraction]]:
        require(a > 0 and b > a, "Invalid interval in split_interval")
        n = 1
        while True:
            d = (b - a) / (2 * n)
            c_lo = a + d
            c_hi = b - d
            if 20 * d <= c_lo and c_hi * d <= F(13, 20):
                break
            n += 1
        return [(a + (b - a) * i / n, a + (b - a) * (i + 1) / n) for i in range(n)]

    sub_panels = []
    gal_to_subs = []
    for i in range(len(gal_edges) - 1):
        segs = split_interval(gal_edges[i], gal_edges[i + 1])
        gal_to_subs.append(list(range(len(sub_panels), len(sub_panels) + len(segs))))
        sub_panels.extend(segs)
    n_sub_gal = len(sub_panels)
    sub_panels.extend(split_interval(gal_edges[-1], r_cut))
    return gal_edges, sub_panels, gal_to_subs, n_sub_gal, r_cut

def ell_spec(ell: int):
    """Return (start_gal_idx, end_gal_idx, degs_list, use_bound_A, alpha0, alpha_mid, alpha_inf).
    For ell >= 8 (and ell == 7 if m_7(b_i) < D(a_i)), Q_l K_l Q_l <= Q_l m_l(r) Q_l directly
    by Bound A (no 3-way split, no H_12 needed, and r_end can be 6.8!).
    """
    F = Fraction
    if ell <= 6:
        degs = [1]*9 + [2]*3 + [2]*8 + [1]*6
        return 0, 26, degs, False, F(5), F(5, 2), F(5, 2)
    elif ell == 7:
        degs = [2]*3 + [2]*8 + [2]*6
        return 9, 26, degs, False, F(2), F(4), F(4)
    elif ell <= 10:
        degs = [1]*3 + [2]*8 + [1]*2
        return 9, 22, degs, True, F(1), F(1), F(1)
    else:
        degs = [2]*8 + [1]*2
        return 12, 22, degs, True, F(1), F(1), F(1)

def legendre_on_subpanel(d: int, a_g: arb, b_g: arb, c_s: arb, d_s: arb) -> list[list[arb]]:
    h_g = b_g - a_g
    mid_g = (a_g + b_g) / 2
    p0 = 2 * (c_s - mid_g) / h_g
    p1 = 2 * d_s / h_g
    out = []
    for k in range(d + 1):
        norm = (arb(2 * k + 1) / h_g).sqrt()
        if k == 0:
            out.append([norm])
        elif k == 1:
            out.append([norm * p0, norm * p1])
        elif k == 2:
            out.append([norm * (3 * p0 * p0 - 1) / 2, norm * 3 * p0 * p1, norm * 3 * p1 * p1 / 2])
        else:
            raise ValueError("Only d <= 2 implemented")
    return out

def build_kernel_sector(ell: int, gal_edges, sub_panels, gal_to_subs, n_sub_gal, r_cut,
                        kap2: arb, C1: arb, I_K1: arb,
                        K_hi: int = 48, K_tm: int = 16, K_u: int = 12, K_d: int = 12,
                        rho_val: int = 4, work_prec: int = 128):
    old_prec = ctx.prec
    ctx.prec = 384
    rho = arb(rho_val)
    Q = semi_coeffs_Q(ell)
    N_ps = 70
    Q_moms = precompute_Q_moms(Q, N_ps)
    n_q = ell // 2 + 1 + 2
    n_sub = len(sub_panels)

    cs = [arb_from_frac((a + b) / 2) for a, b in sub_panels]
    ds = [arb_from_frac((b - a) / 2) for a, b in sub_panels]
    los = [arb_from_frac(a) for a, b in sub_panels]
    his = [arb_from_frac(b) for a, b in sub_panels]
    # Precompute exp(+c_s^2/4) and exp(-c_s^2/4) once! (At r=13, e^{42.25} ~ 2e18, trivial in arb!)
    ep_c = [(c * c / 4).exp() for c in cs]
    em_c = [(-c * c / 4).exp() for c in cs]

    u_all, v_all, du_all, dv_all = [], [], [], []
    for s in range(n_sub):
        ut, vt, dut, dvt = build_semi_tms(ell, Q, Q_moms, cs[s], ds[s], K_hi, K_tm, K_d, rho)
        u_all.append(ut); v_all.append(vt); du_all.append(dut); dv_all.append(dvt)

    # 1. Certify active-panel remainder rho_gal[i] (either pure Bound A or Peano + H_12 Schur)
    start_i, end_i, degs, use_bA, a0_f, am_f, ai_f = ell_spec(ell)
    require(len(degs) == end_i - start_i, 'len(degs) == end_i - start_i')
    a0, am, ai = arb_from_frac(a0_f), arb_from_frac(am_f), arb_from_frac(ai_f)
    s_start = gal_to_subs[start_i][0]
    s_end = gal_to_subs[end_i - 1][-1] + 1
    # Consistency check of the diagonal jump J_ell(c) = J(c) at an active sub-panel midpoint
    s_chk = (s_start + s_end) // 2
    j_chk = arb(0)
    for q in range(n_q):
        uq = u_all[s_chk][q]; vq = v_all[s_chk][q]
        duq = du_all[s_chk][q]; dvq = dv_all[s_chk][q]
        u0 = uq.p[0] + arb(0, uq.err); v0 = vq.p[0] + arb(0, vq.err)
        du0 = duq.p[0] + arb(0, duq.err); dv0 = dvq.p[0] + arb(0, dvq.err)
        j_chk += du0 * v0 - u0 * dv0
    require(j_chk.overlaps(J_arb(cs[s_chk])), f"Diagonal jump mismatch at l={ell}")

    rho_gal = {}
    max_ratio = arb(0)
    if use_bA:
        # Q_l K_l Q_l <= Q_l m_l(r) Q_l directly (no 3-way split, no H_12 needed)
        max_S_val = arb(0)
        for idx, i in enumerate(range(start_i, end_i)):
            a_g = arb_from_frac(gal_edges[i]); b_g = arb_from_frac(gal_edges[i + 1])
            rho_i = m_ell_ub(b_g, ell, kap2, C1, I_K1)
            ratio = (rho_i / D_arb(a_g).lower()).upper()
            require(ratio < 1, f"l={ell} (Bound A), panel {i} [{float(a_g)},{float(b_g)}]: m/D={float(ratio):.4f} >= 1")
            max_ratio = max(max_ratio, ratio)
            rho_gal[i] = rho_i
    else:
        require(Fraction(1, a0_f) + Fraction(1, am_f) + Fraction(1, ai_f) == 1, 'Fraction(1, a0_f) + Fraction(1, am_f) + Fraction(1, ai_f) == 1')
        require(s_end == n_sub_gal, 's_end == n_sub_gal')
        n_act_s = s_end - s_start
        m_sub = 8 if ell >= 8 else (6 if ell >= 6 else 4)
        ctx.prec = 256
        T_pow = arb_mat(m_sub, K_d)
        for u in range(m_sub):
            tb = (arb(-1) + arb(2 * u) / m_sub).union(arb(-1) + arb(2 * (u + 1)) / m_sub)
            tp = arb(1)
            for k in range(K_d):
                T_pow[u, k] = tp
                tp = tp * tb
        T_pow_T = T_pow.transpose()
        T_one = arb_mat(1, K_d, [arb(1)] + [arb(0, 1)] * (K_d - 1))
        T_one_T = T_one.transpose()

        du_mats, dv_mats = [], []
        du_ub, du_er, dv_ub, dv_er = [], [], [], []
        for s in range(s_start, s_end):
            dm = arb_mat(K_d, n_q); vm = arb_mat(n_q, K_d)
            for q in range(n_q):
                dp = du_all[s][q].p; vp = dv_all[s][q].p
                for k in range(K_d):
                    dm[k, q] = dp[k]
                    vm[q, k] = vp[k]
            du_mats.append(dm); dv_mats.append(vm)
            du_ub.append([du_all[s][q].abs_poly_ub() for q in range(n_q)])
            du_er.append([du_all[s][q].err for q in range(n_q)])
            dv_ub.append([dv_all[s][q].abs_poly_ub() for q in range(n_q)])
            dv_er.append([dv_all[s][q].err for q in range(n_q)])

        p_lo = [(1 + 1 / his[s]).sqrt().lower() for s in range(s_start, s_end)]
        p_hi = [(1 + 1 / los[s]).sqrt().upper() for s in range(s_start, s_end)]
        hs_act = [(2 * ds[s]).upper() for s in range(s_start, s_end)]
        S_fine = [[arb(0)] * m_sub for _ in range(n_act_s)]
        thresh = arb(1) / 1000
        for ia in range(n_act_s):
            epa = ep_c[s_start + ia]
            ha_f = hs_act[ia] / m_sub
            dua_u = du_ub[ia]; dua_e = du_er[ia]
            for ib in range(ia, n_act_s):
                efac = (epa * em_c[s_start + ib]).upper()
                dvb_u = dv_ub[ib]; dvb_e = dv_er[ib]
                if ib - ia > 6:
                    crude = arb(0)
                    for q in range(n_q):
                        crude += (dua_u[q] + dua_e[q]) * (dvb_u[q] + dvb_e[q])
                    h_crude = (efac * crude).upper()
                    ca = h_crude * hs_act[ib] * p_hi[ib] / p_lo[ia]
                    cb = h_crude * hs_act[ia] * p_hi[ia] / p_lo[ib]
                    if ca < thresh and cb < thresh:
                        for u in range(m_sub):
                            S_fine[ia][u] += ca
                            S_fine[ib][u] += cb
                        continue
                P = du_mats[ia] * dv_mats[ib]
                err = arb(0)
                for q in range(n_q):
                    err += dua_u[q] * dvb_e[q] + dua_e[q] * dvb_u[q] + dua_e[q] * dvb_e[q]
                if ib - ia <= 4:
                    F = T_pow * P * T_pow_T
                    hb_f = hs_act[ib] / m_sub
                    w_ab = hb_f * p_hi[ib] / p_lo[ia]
                    w_ba = ha_f * p_hi[ia] / p_lo[ib]
                    for u in range(m_sub):
                        v0 = u if ia == ib else 0
                        for v in range(v0, m_sub):
                            hub = (efac * (abs(F[u, v]) + err)).upper()
                            S_fine[ia][u] += hub * w_ab
                            if not (ia == ib and u == v):
                                S_fine[ib][v] += hub * w_ba
                else:
                    pv = (T_one * P * T_one_T)[0, 0]
                    hub = (efac * (abs(pv) + err)).upper()
                    ca = hub * hs_act[ib] * p_hi[ib] / p_lo[ia]
                    cb = hub * hs_act[ia] * p_hi[ia] / p_lo[ib]
                    for u in range(m_sub):
                        S_fine[ia][u] += ca
                        S_fine[ib][u] += cb
        S_sub = [max(arb_abs_ub(x) for x in row) for row in S_fine]
        max_S_val = max(S_sub)
        for idx, i in enumerate(range(start_i, end_i)):
            d = degs[idx]
            a_g = arb_from_frac(gal_edges[i]); b_g = arb_from_frac(gal_edges[i + 1])
            h_g = b_g - a_g
            js_max = max(arb_abs_ub(J_arb(his[s]) + S_sub[s - s_start]) for s in gal_to_subs[i])
            rho_i = (am * js_max * poincare_const_sq(d) * h_g * h_g).upper()
            ratio = (rho_i / D_arb(a_g).lower()).upper()
            require(ratio < 1, f"l={ell}, panel {i} [{float(a_g)},{float(b_g)}]: rho/D={float(ratio):.4f} >= 1 (js={float(js_max):.1f})")
            max_ratio = max(max_ratio, ratio)
            rho_gal[i] = rho_i

    # 2. Build E_ell, U_ell = K_ell E_ell, and G_ell (at prec=384, order K_tm)
    ctx.prec = 384
    basis_info = []
    for idx, i in enumerate(range(start_i, end_i)):
        for k in range(degs[idx] + 1):
            basis_info.append((i, k))
    N_l = len(basis_info)

    e_polys = {}
    for idx, i in enumerate(range(start_i, end_i)):
        a_g = arb_from_frac(gal_edges[i]); b_g = arb_from_frac(gal_edges[i + 1])
        for s in gal_to_subs[i]:
            e_polys[(i, s)] = legendre_on_subpanel(degs[idx], a_g, b_g, cs[s], ds[s])

    # Unscaled moments (at prec=384, e^{r^2/4} <= e^{25} ~ 2^{36}, zero overflow/loss!):
    #   mu_u_un[j, sp, q] = ep_c[sp] * int_{J_sp} u_q_scaled e_j dr
    #   mu_v_un[j, sp, q] = em_c[sp] * int_{J_sp} v_q_scaled e_j dr
    # Also total per-basis-function moments MU_tot[j, q], MV_tot[j, q]!
    mu_u_un, mu_v_un, diag_tm = {}, {}, {}
    MU_tot = arb_mat(N_l, n_q)
    MV_tot = arb_mat(N_l, n_q)
    for j, (i_j, k_j) in enumerate(basis_info):
        for sp in gal_to_subs[i_j]:
            ep_list = e_polys[(i_j, sp)][k_j]
            ep_p = arb_poly(ep_list)
            ep_ub = abs(ep_p(_UNIT_BALL)).upper()
            dsp = ds[sp]
            mul_u, mul_v = [], []
            dtm = TM(arb_poly(), K_tm, arb(0))
            for q in range(n_q):
                ue = u_all[sp][q].mul_poly(ep_p, ep_ub)
                ve = v_all[sp][q].mul_poly(ep_p, ep_ub)
                iu = ue.int_full() * dsp * ep_c[sp]
                iv = ve.int_full() * dsp * em_c[sp]
                mul_u.append(iu); mul_v.append(iv)
                MU_tot[j, q] += iu; MV_tot[j, q] += iv
                dtm = dtm.add(v_all[sp][q].mul(ue.int_from_m1()).scale(dsp))
                dtm = dtm.add(u_all[sp][q].mul(ve.int_to_p1()).scale(dsp))
            mu_u_un[(j, sp)] = mul_u
            mu_v_un[(j, sp)] = mul_v
            diag_tm[(j, sp)] = dtm

    # Maintain running prefix Av_run (sum over sp < s) and suffix Au_run (sum over sp > s)!
    # Map sub-panel sp -> list of j supported on sp
    sub_to_js = [[] for _ in range(n_sub)]
    for j, (i_j, _) in enumerate(basis_info):
        for sp in gal_to_subs[i_j]:
            sub_to_js[sp].append(j)

    Av_run = arb_mat(N_l, n_q)
    Au_run = arb_mat(MV_tot)
    C_raw = []
    eu_raw = []
    for s in range(n_sub):
        # Remove sp == s from Au_run (avoid subtraction cancellation: recompute suffix for active j!)
        for j in sub_to_js[s]:
            i_j = basis_info[j][0]
            for q in range(n_q):
                acc = arb(0)
                for sp in gal_to_subs[i_j]:
                    if sp > s:
                        acc += mu_v_un[(j, sp)][q]
                Au_run[j, q] = acc
        # Scale Vm by em_c[s] and Um by ep_c[s]
        ems = em_c[s]; eps_c = ep_c[s]
        Vm = arb_mat(n_q, K_tm); Um = arb_mat(n_q, K_tm)
        ver_col = arb_mat(n_q, 1); uer_col = arb_mat(n_q, 1)
        for q in range(n_q):
            vp = v_all[s][q].p; up = u_all[s][q].p
            for k in range(K_tm):
                Vm[q, k] = vp[k] * ems
                Um[q, k] = up[k] * eps_c
            ver_col[q, 0] = arb(0, (v_all[s][q].err * ems).upper())
            uer_col[q, 0] = arb(0, (u_all[s][q].err * eps_c).upper())
        Cs = Av_run * Vm + Au_run * Um
        # Error vector via single C-level multiply!
        eb = Av_run * ver_col + Au_run * uer_col
        eu_s = [abs(eb[j, 0]).upper() for j in range(N_l)]
        for j in sub_to_js[s]:
            dtm = diag_tm[(j, s)]
            dp = dtm.p
            for k in range(K_tm):
                Cs[j, k] += dp[k]
            eu_s[j] = (eu_s[j] + dtm.err).upper()
        C_raw.append(Cs)
        eu_raw.append(eu_s)
        # Add sp == s into Av_run
        for j in sub_to_js[s]:
            for q in range(n_q):
                Av_run[j, q] += mu_u_un[(j, s)][q]

    # Compute G_ell via matrix multiply
    G = arb_mat(N_l, N_l)
    for j1, (i1, k1) in enumerate(basis_info):
        for s in gal_to_subs[i1]:
            ep = e_polys[(i1, s)][k1]
            ds_s = ds[s]
            ep_l1 = sum((abs(x) for x in ep), arb(0))
            wk = arb_mat(K_tm, 1)
            for k in range(K_tm):
                val = arb(0)
                for m, em in enumerate(ep):
                    if (k + m) % 2 == 0:
                        val += em * 2 / (k + m + 1)
                wk[k, 0] = val * ds_s
            col = C_raw[s] * wk
            ef = (2 * ds_s * ep_l1).upper()
            eu_s = eu_raw[s]
            for j2 in range(N_l):
                G[j1, j2] += col[j2, 0] + arb(0, (ef * eu_s[j2]).upper())
    G = (G + G.transpose()) * (arb(1) / 2)

    # Outer-tail PSD matrices Q0_l and Qinf_l (weighted Cauchy-Schwarz!)
    # (sum_q C_q |z_q|)^2 <= (sum_q C_q) * sum_q C_q |z_q|^2
    r1_a = arb_from_frac(gal_edges[0])
    rc_a = arb_from_frac(r_cut)
    pref2 = 4 * (2 * arb.pi()).sqrt()
    pref1 = 2 * (2 * arb.pi()).sqrt() / (2 * ell + 1)
    xm1 = r1_a * r1_a / 2
    ep1 = (r1_a * r1_a / 4).exp()
    Cq = []
    for j in range(ell // 2 + 1):
        Qj = Q[j]
        Q_l1 = sum((abs(arb_from_frac(q)) for q in Qj), arb(0))
        g_ub = arb(0); xp = arb(1)
        for n in range(j, N_ps + 1):
            if n > j:
                xp *= xm1
            g_ub += abs(Q_moms[j][n]) * xp
        g_ub += Q_l1 * (xm1 ** (N_ps + 1 - j)) / arb(math.factorial(N_ps + 1)) * xm1.exp()
        Cq.append((pref2 * (arb(1) / (2 ** j)) * ep1 * g_ub).upper())
    Cq.append((pref1 / (2 * ell - 1)).upper())
    Cq.append((pref1 / (2 * ell + 3) * r1_a * r1_a).upper())
    C_sum = sum(Cq, arb(0))
    int_r0 = (r1_a ** (2 * ell + 2) / (2 * ell + 2)).upper()
    A0_s = arb_mat(N_l, n_q)
    for q in range(n_q):
        sqc = Cq[q].sqrt()
        for j in range(N_l):
            A0_s[j, q] = MV_tot[j, q] * sqc
    Q0_raw = (A0_s * A0_s.transpose()) * (C_sum * int_r0)

    require(rc_a > 2, 'rc_a > 2')
    int_rinf = (arb(1) / (rc_a - 2 / rc_a)).upper()
    em_rc = (-(rc_a * rc_a) / 4).exp()
    pqs = [-ell + 2 * j for j in range(ell // 2 + 1)] + [2 - ell, -ell]
    Bi_s = arb_mat(N_l, n_q)
    for q in range(n_q):
        require(pqs[q] <= 1, 'pqs[q] <= 1')
        dq = (rc_a ** pqs[q] * em_rc).upper()
        for j in range(N_l):
            Bi_s[j, q] = MU_tot[j, q] * dq
    Qinf_raw = (Bi_s * Bi_s.transpose()) * (arb(n_q) * int_rinf)

    # 3. Transform to G-orthonormalized basis
    ctx.prec = 192
    R_G, glo, ghi = certify_spd_chol(G, f"G_l={ell}")
    G_tilde = R_G * G * R_G.transpose()
    Q0_tilde = R_G * Q0_raw * R_G.transpose()
    Qinf_tilde = R_G * Qinf_raw * R_G.transpose()

    CT_list = []
    un_l2 = []
    eu_l2 = []
    Q_3d = np.zeros((n_sub, N_l, K_u), dtype=np.int64)
    q_exp = []
    q_frob = []
    q_frob_sq_tot = 0
    for s in range(n_sub):
        ctx.prec = 192
        Ct_full = R_G * C_raw[s]
        eb_in = arb_mat(N_l, 1, [arb(0, x) for x in eu_raw[s]])
        eb_out = R_G * eb_in
        ctx.prec = work_prec
        m_s = arb(0)
        for j in range(N_l):
            for k in range(K_u):
                av = arb_abs_ub(Ct_full[j, k])
                if av > m_s:
                    m_s = av
        e_s = 0 if m_s.is_zero() else choose_dyadic_exp(m_s, 50)
        sc_up = pow2_arb(e_s)
        sc_dn = pow2_arb(-e_s)
        Ct = arb_mat(N_l, K_u)
        un_s = []
        eu_s = []
        ss_int = 0
        for j in range(N_l):
            e = abs(eb_out[j, 0])
            for k in range(K_u, K_tm):
                e += abs(Ct_full[j, k])
            acc = arb(0)
            for k in range(K_u):
                val = Ct_full[j, k]
                if m_s.is_zero():
                    qv = 0
                else:
                    qv = int(round(float((val * sc_up).mid())))
                    if qv < -_I50:
                        qv = -_I50
                    elif qv >= _I50:
                        qv = _I50 - 1
                Q_3d[s, j, k] = qv
                ss_int += qv * qv
                val_q = arb(qv) * sc_dn
                Ct[j, k] = val_q
                e += abs(val - val_q)
                acc += abs(val_q)
            eu = e.upper()
            eu_s.append(eu)
            un_s.append((acc + eu).upper())
        CT_list.append(Ct.transpose())
        un_l2.append(vec_l2_ub(un_s))
        eu_l2.append(vec_l2_ub(eu_s))
        q_exp.append(e_s)
        q_frob.append(arb(ss_int).sqrt().upper())
        q_frob_sq_tot += ss_int
    Q_3d_hi, Q_3d_lo = split_i64_25(Q_3d)
    Q_2d = np.ascontiguousarray(Q_3d.transpose(1, 0, 2).reshape(N_l, n_sub * K_u))
    Q_2d_hi, Q_2d_lo = split_i64_25(Q_2d)
    q_frob_tot = arb(q_frob_sq_tot).sqrt().upper()

    ctx.prec = work_prec
    G_tilde = arb_mat_round(G_tilde)
    Q0_tilde = arb_mat_round(Q0_tilde)
    Qinf_tilde = arb_mat_round(Qinf_tilde)
    ctx.prec = old_prec
    return {
        "ell": ell, "N": N_l, "start_i": start_i, "end_i": end_i, "use_bA": use_bA, "degs": degs,
        "a0": a0, "am": am, "ai": ai, "rho_gal": rho_gal, "max_rho_ratio": max_ratio,
        "G": G_tilde, "glo": glo, "ghi": ghi, "R_G": R_G,
        "CT_list": CT_list,
        "Q_3d_hi": Q_3d_hi, "Q_3d_lo": Q_3d_lo,
        "Q_2d_hi": Q_2d_hi, "Q_2d_lo": Q_2d_lo,
        "q_exp": q_exp, "q_frob": q_frob, "q_frob_tot": q_frob_tot,
        "un_l2": un_l2, "eu_l2": eu_l2,
        "Q0": Q0_tilde, "Qinf": Qinf_tilde,
        "c1_inf": c1_K1_tail_arb(ell, arb_from_frac(gal_edges[-1])),
        "c1_small": c1_K1_small_arb(ell, arb_from_frac(gal_edges[start_i])),
        "max_S": max_S_val,
        "max_eu_l2": max(eu_l2),
    }


# ===========================================================================
# 5. Exact angular polynomial tables & moment recurrences
# ===========================================================================

def y_l_poly_frac(ell: int) -> tuple[Fraction, list[Fraction]]:
    pc = legendre_coeffs_frac(ell)
    dp = [pc[k] * k for k in range(1, ell + 1)]
    return Fraction(2 * ell + 1, 2 * ell * (ell + 1)), dp

def y_l_over_mu_sup_sq(ell: int, n_sub: int = 400) -> arb:
    r"""Certified upper bound on sup_{mu in [-1, 1] \ {0}} (y_ell(mu) / mu)^2 for even ell >= 2.
    Writes P_ell'(mu) / mu = q(mu^2). For ell <= 10, encloses ns * (1 - u) * q(u)^2 on [0, 1].
    For ell >= 12, uses y_ell(mu)^2 <= (2*ell + 1)/4 on u in [1/16, 1] (giving <= 4*(2*ell + 1))
    and encloses ns * (1 - u) * q(u)^2 on [0, 1/16] using 2*n_sub uniform subintervals."""
    require(ell >= 2 and ell % 2 == 0, f"Expected even ell >= 2, got {ell}")
    old_prec = ctx.prec
    ctx.prec = 256
    ns_f, dp = y_l_poly_frac(ell)
    for k in range(ell // 2):
        require(dp[2 * k] == 0, "Even-degree term in P_ell' for even ell")
    qp = arb_poly([arb_from_frac(dp[2 * k + 1]) for k in range(ell // 2)])
    ns = arb_from_frac(ns_f)
    if ell <= 10:
        u_cut = arb(1)
        m = n_sub
        best = arb(0)
    else:
        u_cut = arb(1) / 16
        m = 2 * n_sub
        best = arb(4 * (2 * ell + 1))
    for i in range(m):
        ub = (u_cut * i / m).union(u_cut * (i + 1) / m)
        qv = qp(ub)
        val = arb_abs_ub(ns * (1 - ub) * qv * qv)
        if val > best:
            best = val
    ctx.prec = old_prec
    return best

def build_angular_poly_tables(L: int, L2: int):
    le = list(range(1, L + 1, 2))
    lo = list(range(2, L + 1, 2))
    all_le = list(range(1, L2 + 1, 2))
    all_lo = list(range(2, L2 + 1, 2))
    nmax = (L + L2) // 2 + 1
    yp = {l: y_l_poly_frac(l) for l in range(1, L2 + 1)}

    def prod_coeffs(l1: int, l2: int) -> list[arb]:
        n1, p1 = yp[l1]; n2, p2 = yp[l2]
        d = len(p1) + len(p2) - 2
        q = [Fraction(0)] * (d + 3)
        for i, a in enumerate(p1):
            if not a:
                continue
            for j, b in enumerate(p2):
                if not b:
                    continue
                ab = a * b
                q[i + j] += ab
                q[i + j + 2] -= ab
        pref = arb_from_frac(n1 * n2).sqrt()
        parity = (l1 + l2) % 2
        out = [arb(0)] * (nmax + 1)
        for deg, val in enumerate(q):
            if val:
                require(deg % 2 == parity, 'deg % 2 == parity')
                out[deg // 2] = pref * arb_from_frac(val)
        return out

    def make_table(ls1, ls2):
        rows = []
        for l1 in ls1:
            for l2 in ls2:
                rows.extend(prod_coeffs(l1, l2))
        return arb_mat(len(ls1) * len(ls2), nmax + 1, rows)

    return {
        "le": le, "lo": lo, "all_le": all_le, "all_lo": all_lo, "nmax": nmax,
        "T_e_alle": make_table(le, all_le),
        "T_o_alle": make_table(lo, all_le),
        "T_o_allo": make_table(lo, all_lo),
        "T_ee": make_table(le, le),
        "T_eo": make_table(le, lo),
        "T_oo": make_table(lo, lo),
    }

def angular_moments_series(a_ser: arb_series, b_ser: arb_series, n_need: int, K_hi: int):
    require(ctx.cap == K_hi, "ctx.cap mismatch in angular_moments_series")
    a0 = a_ser[0]; b0 = b_ser[0]
    require(a0 > 0, "a_ser[0] must be strictly positive")
    if b0 > 0 and a0.mid() <= b0.mid() * 2:
        b_inv = b_ser.inv()
        c = a_ser * b_inv
        c2 = c * c
        c_inv = c.inv()
        at = c_inv.atan()
        J = [2 * c_inv * at]
        K = [c_inv * c_inv * ((1 + c2).inv() + c_inv * at)]
        for n in range(1, n_need + 2):
            J.append(arb(2) / (2 * n - 1) - c2 * J[-1])
            K.append(J[n - 1] - c2 * K[-1])
        cb = c * b_inv; b2_inv = b_inv * b_inv; c2b2 = c2 * b2_inv; cb2 = c * b2_inv
        MW = [cb * J[n] for n in range(n_need + 1)]
        MZ = [b_inv * J[n + 1] for n in range(n_need + 1)]
        MW2 = [c2b2 * K[n] for n in range(n_need + 1)]
        MWZ = [cb2 * K[n + 1] for n in range(n_need + 1)]
        MZ2 = [b2_inv * K[n + 1] for n in range(n_need + 1)]
    else:
        a_inv = a_ser.inv()
        s = b_ser * a_inv
        s2 = s * s
        s2_max = sum((abs(s2[k]) for k in range(K_hi)), arb(0)).upper()
        require(s2_max < arb(1) / 2, f"s2_max={s2_max}")
        s2_f = float(s2_max)
        n_pad = 8 if s2_f <= 0.0 else max(8, min(220, math.ceil(-200.0 / math.log2(min(s2_f, 0.5)))))
        N_top = n_need + 1 + n_pad
        jb = (2 / (1 - s2_max)).upper()
        kb = (2 / ((1 - s2_max) ** 2)).upper()
        j_cur = arb_series([arb(0, jb)] * K_hi)
        k_cur = arb_series([arb(0, kb)] * K_hi)
        Jt = [None] * (n_need + 2)
        Kt = [None] * (n_need + 2)
        for n in range(N_top - 1, -1, -1):
            j_cur = arb(2) / (2 * n + 1) - s2 * j_cur
            k_cur = j_cur - s2 * k_cur
            if n <= n_need + 1:
                Jt[n] = j_cur
                Kt[n] = k_cur
        a2_inv = a_inv * a_inv
        sa = s * a_inv; sa2 = s * a2_inv; s2a2 = s2 * a2_inv
        MW = [a_inv * Jt[n] for n in range(n_need + 1)]
        MZ = [sa * Jt[n + 1] for n in range(n_need + 1)]
        MW2 = [a2_inv * Kt[n] for n in range(n_need + 1)]
        MWZ = [sa2 * Kt[n + 1] for n in range(n_need + 1)]
        MZ2 = [s2a2 * Kt[n + 1] for n in range(n_need + 1)]
    return MW, MZ, MW2, MWZ, MZ2

def ser_list_to_mat(slist: list[arb_series], K_hi: int) -> arb_mat:
    flat = []
    z = arb(0)
    for s in slist:
        cs = s.coeffs()
        if len(cs) < K_hi:
            flat.extend(cs)
            flat.extend([z] * (K_hi - len(cs)))
        else:
            flat.extend(cs[:K_hi])
    return arb_mat(len(slist), K_hi, flat)


# ===========================================================================
# 6. Full Verifier with first-order affine lambda-continuation
# ===========================================================================

class Verifier:
    def __init__(self, L: int = 12, L2: int = 24, K_u: int = 12, K_f: int = 12,
                 K_w_hi: int = 36, work_prec: int = 128, show_timings: bool = False):
        require(L >= 2 and L % 2 == 0 and L2 > L and L2 % 2 == 0, "Require even 2 <= L < L2")
        require(K_w_hi > K_f > 0 and 0 < K_u <= 15, "Invalid Taylor-model orders")
        _sh_arr = np.array([-1, -17, -(1 << 61) - 1], dtype=np.int64)
        require(int(np.int64(-1) >> 4) == -1 and int(np.int64(-17) >> 4) == -2
                and int(np.int64(-1) >> 25) == -1
                and (_sh_arr >> 4).tolist() == [-1, -2, (-(1 << 61) - 1) // 16]
                and (_sh_arr >> 25).tolist() == [-1, -1, (-(1 << 61) - 1) // (1 << 25)],
                "int64 right shift must be arithmetic (floor)")
        self.L = L; self.L2 = L2
        self.K_u = K_u; self.K_f = K_f; self.K_w_hi = K_w_hi
        self.work_prec = work_prec
        self.show_timings = show_timings

        t0 = time.time()
        tc0 = time.process_time()
        ctx.prec = 384
        self.nu0 = nu0_arb()
        self.kap2, self.C1 = certify_bound_A(Fraction(3, 10))
        self.I_K1 = certify_I_K1()
        self.gal_edges, self.sub_panels, self.gal_to_subs, self.n_sub_gal, self.r_cut = make_grid()
        self.n_gal = len(self.gal_edges) - 1
        self.n_sub = len(self.sub_panels)
        require(self.sub_panels[0][0] == self.gal_edges[0] and self.sub_panels[-1][1] == self.r_cut,
                "Sub-panel endpoints mismatch")
        for s in range(self.n_sub - 1):
            require(self.sub_panels[s][0] < self.sub_panels[s][1] == self.sub_panels[s + 1][0],
                    f"Sub-panel gap at {s}")
        require(self.sub_panels[-1][0] < self.sub_panels[-1][1], "Empty last sub-panel")
        self.r1 = arb_from_frac(self.gal_edges[0])
        self.rm = arb_from_frac(self.gal_edges[-1])
        self.rc = arb_from_frac(self.r_cut)

        self.cs = [arb_from_frac((a + b) / 2) for a, b in self.sub_panels]
        self.ds = [arb_from_frac((b - a) / 2) for a, b in self.sub_panels]
        self.los = [arb_from_frac(a) for a, b in self.sub_panels]
        self.his = [arb_from_frac(b) for a, b in self.sub_panels]
        self.D_lo = [D_arb(x).lower() for x in self.los]
        self.D_gal_lo = [D_arb(arb_from_frac(x)).lower() for x in self.gal_edges]

        self.rho_w = arb(6)
        old_cap = ctx.cap
        ctx.cap = K_w_hi
        self.D_sers, self.r_sers, self.D_diff, self.D_c = [], [], [], []
        for s in range(self.n_sub):
            rs = arb_series([self.cs[s], self.ds[s]])
            self.r_sers.append(rs)
            self.D_sers.append(D_series(rs))
            self.D_c.append(D_arb(self.cs[s]).lower())
            self.D_diff.append(D_acb_diff_bound(self.cs[s], self.rho_w * self.ds[s]))
        ctx.cap = old_cap

        self.m_hi = {
            l: [m_ell_ub(self.his[s], l, self.kap2, self.C1, self.I_K1) for s in range(self.n_sub)]
            for l in range(L + 1, L2 + 3)
        }
        self.m_over_D_inf_e = certify_m_over_D_sup_from(L + 1, self.rc, self.kap2, self.C1, self.I_K1)
        self.m_over_D_inf_o = certify_m_over_D_sup_from(L + 2, self.rc, self.kap2, self.C1, self.I_K1)
        require(self.m_over_D_inf_e < 1 and self.m_over_D_inf_o < 1, 'self.m_over_D_inf_e < 1 and self.m_over_D_inf_o < 1')

        self.ang = build_angular_poly_tables(L, L2)
        self.le = self.ang["le"]; self.lo = self.ang["lo"]
        self.ne = len(self.le); self.no = len(self.lo)

        print(f"[env] python={sys.version.split()[0]}, python-flint={flint.__version__}, numpy={np.__version__}")
        print(f"[init] L={L}, L2={L2}, K_u={K_u}, K_f={K_f}, K_w_hi={K_w_hi}, work_prec={work_prec}, "
              f"r1={self.gal_edges[0]}, rm={self.gal_edges[-1]}, rcut={self.r_cut}, "
              f"{self.n_gal} gal, {self.n_sub_gal}/{self.n_sub} subs")
        print(f"[const] nu0 in [{fmt_lb(self.nu0, 10)}, {fmt_ub(self.nu0, 10)}], "
              f"kappa^2=3/10, C1<={fmt_ub(self.C1, 6)}, I_K1<={fmt_ub(self.I_K1, 6)}")
        if self.show_timings:
            print(f"[time] pre-init wall={time.time()-t0:.2f}s cpu={time.process_time()-tc0:.2f}s", file=sys.stderr)

        self.secs = {}
        for l in range(1, L + 1):
            ts = time.time(); tcs = time.process_time()
            sec = build_kernel_sector(
                l, self.gal_edges, self.sub_panels, self.gal_to_subs, self.n_sub_gal, self.r_cut,
                self.kap2, self.C1, self.I_K1,
                K_hi=(56 if l > 12 else 48), K_tm=(18 if l > 12 else 16), K_u=K_u, K_d=12, rho_val=4, work_prec=work_prec,
            )
            self.secs[l] = sec
            mode = "BoundA" if sec["use_bA"] else "Peano"
            s_str = "-" if sec["use_bA"] else fmt_ub(sec["max_S"], 2)
            print(f"  [K_{l:2d}] mode={mode:6s}, N={sec['N']:2d}, max_rho/D<={fmt_ub(sec['max_rho_ratio'], 4)}, "
                  f"max_S<={s_str:>6s}, max_eu_l2<={fmt_sci_ub(sec['max_eu_l2'], 2)}, "
                  f"G in [{fmt_lb(sec['glo'], 6)}, {fmt_ub(sec['ghi'], 6)}]")
            if self.show_timings:
                print(f"[time] K_{l:2d} wall={time.time()-ts:.2f}s cpu={time.process_time()-tcs:.2f}s", file=sys.stderr)

        ctx.prec = work_prec
        self.off_e = {}; off = 0
        for l in self.le:
            self.off_e[l] = off; off += self.secs[l]["N"]
        self.Ne = off
        self.off_o = {}; off = 0
        for l in self.lo:
            self.off_o[l] = off; off += self.secs[l]["N"]
        self.No = off
        self.Ge = arb_mat_block_diag([self.secs[l]["G"] for l in self.le])
        self.Go = arb_mat_block_diag([self.secs[l]["G"] for l in self.lo])

        self.P0_e = arb_mat_block_diag([
            self.secs[l]["Q0"] * (arb(self.ne) * arb(2 * l + 1) / 4) for l in self.le
        ])
        self.P0_o = arb_mat_block_diag([
            self.secs[l]["Q0"] * (arb(self.no) * arb(2 * l + 1) / 4) for l in self.lo
        ])
        self.M_prime = {l: y_l_over_mu_sup_sq(l) for l in self.lo}
        self.P0_o_div = arb_mat_block_diag([
            self.secs[l]["Q0"] * (arb(self.no) * self.M_prime[l]) for l in self.lo
        ])
        self.Pinf_e = arb_mat_block_diag([self.secs[l]["Qinf"] for l in self.le])
        self.Pinf_o = arb_mat_block_diag([self.secs[l]["Qinf"] for l in self.lo])

        # Precompute orthonormal Legendre basis polynomials on each sub-panel (for Q_{N,i} = I - P_{N,i})
        self.E_sub = {}
        self.E_ub = {}
        for i in range(self.n_gal):
            a_g = arb_from_frac(self.gal_edges[i]); b_g = arb_from_frac(self.gal_edges[i + 1])
            for s in self.gal_to_subs[i]:
                eps = legendre_on_subpanel(2, a_g, b_g, self.cs[s], self.ds[s])
                self.E_sub[(i, s)] = eps
                self.E_ub[(i, s)] = [sum((abs(x) for x in ep), arb(0)).upper() for ep in eps]

        # Precompute Hankel-moment matrix: HM[p, m] = 2/(p+m+1) if p+m even else 0
        require(self.n_sub * K_u < 2048, "n_sub * K_u must be < 2048 for int64 guard")
        self.inv_odd = [arb(2) / (n + 1) if n % 2 == 0 else arb(0) for n in range(2 * K_u + K_f + 5)]
        n_hp = 2 * K_u - 1
        self.HM_T = arb_mat(K_f, n_hp, [self.inv_odd[p + m] for m in range(K_f) for p in range(n_hp)])
        self._ball_hp = _ball_col(n_hp)
        self._hankel_idx = np.arange(K_u)[:, None] + np.arange(K_u)[None, :]
        self.sub_to_gal = [-1] * self.n_sub
        for i, subs in enumerate(self.gal_to_subs):
            for s in subs:
                self.sub_to_gal[s] = i

        self.rho_inact = {}
        for l in range(1, L + 1):
            sec = self.secs[l]
            s_st = self.gal_to_subs[sec["start_i"]][0]
            s_en = self.gal_to_subs[sec["end_i"] - 1][-1] + 1
            if sec["use_bA"]:
                for s in list(range(s_st)) + list(range(s_en, self.n_sub)):
                    val = m_ell_ub(self.his[s], l, self.kap2, self.C1, self.I_K1)
                    require(val < self.D_lo[s], f"inact bA l={l} s={s}: {float(val/self.D_lo[s]):.3f} >= 1")
                    self.rho_inact[(l, s)] = val
            else:
                lh2 = (arb(2 * l + 1) / 2) ** 2
                for s in range(s_st):
                    rh = self.his[s]
                    ml = self.C1 * rh * rh / (lh2 + self.kap2 * rh * rh) + sec["c1_small"] * rh * rh
                    val = (sec["a0"] * ml).upper()
                    require(val < self.D_lo[s], f"inact small l={l} s={s}: {float(val/self.D_lo[s]):.3f} >= 1")
                    self.rho_inact[(l, s)] = val
                for s in range(s_en, self.n_sub):
                    rl = self.los[s]; rh = self.his[s]
                    val = (sec["ai"] * (32 * arb.pi() / rl + sec["c1_inf"] * D_arb(rh))).upper()
                    require(val < self.D_lo[s], f"inact tail l={l} s={s}: {float(val/self.D_lo[s]):.3f} >= 1")
                    self.rho_inact[(l, s)] = val

        self.eps_inf_e = self.m_over_D_inf_e
        self.eps_inf_o = self.m_over_D_inf_o
        D_rc = D_arb(self.rc).lower()
        for l in range(1, L + 1):
            sec = self.secs[l]
            if sec["use_bA"]:
                val = certify_m_over_D_sup_from(l, self.rc, self.kap2, self.C1, self.I_K1)
            else:
                val = (sec["ai"] * (32 * arb.pi() / (self.rc * D_rc) + sec["c1_inf"])).upper()
            require(val < 1, 'val < 1')
            if l % 2 == 1:
                self.eps_inf_e = max(self.eps_inf_e, val)
            else:
                self.eps_inf_o = max(self.eps_inf_o, val)

        # Precompute block-integration speed helper: for each s, M_s[a, b] = C1_s * H * C2_s^T
        # Even faster: precompute HM (2*Ku-1) x Kf and ds_w at work_prec
        self.ds_w = [x + arb(0) for x in self.ds]
        mp_str = ", ".join(f"{l}:{fmt_ub(self.M_prime[l], 4)}" for l in self.lo)
        print(f"[init] M_l'<=({mp_str})")
        print(f"[init] Ne={self.Ne}, No={self.No}, "
              f"||P0_e||<={fmt_sci_ub(arb_mat_op_ub(self.P0_e), 2)}, "
              f"||P0_o||<={fmt_sci_ub(arb_mat_op_ub(self.P0_o), 2)}, "
              f"||P0_o_div||<={fmt_sci_ub(arb_mat_op_ub(self.P0_o_div), 2)}, "
              f"||Pinf_e||<={fmt_sci_ub(arb_mat_op_ub(self.Pinf_e), 2)}, "
              f"||Pinf_o||<={fmt_sci_ub(arb_mat_op_ub(self.Pinf_o), 2)}, "
              f"eps_inf<=({fmt_ub(self.eps_inf_e, 4)}, {fmt_ub(self.eps_inf_o, 4)})")
        if self.show_timings:
            print(f"[time] init total wall={time.time()-t0:.2f}s cpu={time.process_time()-tc0:.2f}s", file=sys.stderr)

    def _integrate_block_multi(self, l1: int, l2: int, f_tms: list[TM],
                               scale_lists: list[list[arb] | None]) -> list[tuple[arb_mat, arb]]:
        """Compute [sum_s sc_r[s] * int_{J_s} u_{l1} f_s u_{l2}^T dr] for nonnegative
        scale_lists using exact two-limb int64 fixed-point accumulation with all
        Taylor-model, quantization, and shift-truncation errors bounded in arb."""
        s1 = self.secs[l1]; s2 = self.secs[l2]
        N1 = s1["N"]; N2 = s2["N"]
        ns = self.n_sub; Ku = self.K_u; Kf = self.K_f
        n_hp = 2 * Ku - 1
        un1 = s1["un_l2"]; eu1 = s1["eu_l2"]
        un2 = s2["un_l2"]; eu2 = s2["eu_l2"]
        dsw = self.ds_w
        z = arb(0)

        f_flat = []
        es_list = []
        for s in range(ns):
            ft = f_tms[s]
            ds_s = dsw[s]
            fc = (ft.p * ds_s).coeffs()
            nf = len(fc)
            require(nf <= Kf, "Taylor model degree exceeds K_f")
            f_flat.extend(fc)
            if nf < Kf:
                f_flat.extend([z] * (Kf - nf))
            f_ub = ft.abs_ub()
            es_list.append(2 * ds_s * (ft.err * un1[s] * un2[s] + f_ub * (eu1[s] * un2[s] + un1[s] * eu2[s])))

        HP = arb_mat(ns, Kf, f_flat) * self.HM_T
        hp_rb = HP * self._ball_hp
        hp_ub = [arb_abs_ub(hp_rb[s, 0]) for s in range(ns)]
        hp_ents = HP.entries()

        e1 = s1["q_exp"]; e2 = s2["q_exp"]
        qf1 = s1["q_frob"]; qf2 = s2["q_frob"]
        qf_prod = [(qf1[s] * qf2[s]).upper() for s in range(ns)]
        base_alpha = [pow2_arb(-(e1[s] + e2[s])) for s in range(ns)]
        Q1h = s1["Q_2d_hi"]; Q1l = s1["Q_2d_lo"]
        Q2h = s2["Q_3d_hi"]; Q2l = s2["Q_3d_lo"]
        z_err_fac = (s1["q_frob_tot"] * arb(N2 * ns * Ku).sqrt() * arb(Ku + 17)).upper()
        hidx = self._hankel_idx
        K_tot = ns * Ku

        out = []
        for sc in scale_lists:
            es_sum = arb(0)
            alphas = []
            peak = arb(0)
            for s in range(ns):
                if sc is None:
                    al = base_alpha[s]
                    es_sum += es_list[s]
                else:
                    w = sc[s]
                    require(w.is_finite() and w >= 0, "invalid scale weight")
                    al = base_alpha[s] * w
                    es_sum += es_list[s] * w
                alphas.append(al)
                pv = (al * hp_ub[s]).upper()
                require(pv.is_finite(), "non-finite block peak")
                if pv > peak:
                    peak = pv
            if peak.is_zero():
                out.append((arb_mat(N1, N2), es_sum.upper()))
                continue

            E = choose_dyadic_exp(peak, 50)
            p2E = pow2_arb(E)
            hs_flat = []
            for s in range(ns):
                fac = alphas[s] * p2E
                b0 = s * n_hp
                hs_flat.extend(hp_ents[b0 + p] * fac for p in range(n_hp))
            HS = arb_mat(ns, n_hp, hs_flat)
            hs_f = np.fromiter((float(x.mid()) for x in hs_flat), dtype=np.float64, count=ns * n_hp)
            g_np = np.clip(np.rint(hs_f), -float(_I50), float(_I50 - 1)).astype(np.int64).reshape(ns, n_hp)
            G_arb = arb_mat(g_np.tolist())
            diff_rb = (HS - G_arb) * self._ball_hp
            err_H_int = arb(0)
            for s in range(ns):
                err_H_int += arb_abs_ub(diff_rb[s, 0]) * qf_prod[s]
            err_H = err_H_int * pow2_arb(-E)

            # Exact 2-limb Y_s = Q2_s * H_q[s] (H_q[s] is symmetric), shifted to Z_s ~ Y_s / 2^54.
            # 0 <= Y_s - Z_s * 2^54 < (Ku + 17) * 2^50 entrywise.
            H_q = g_np[:, hidx]
            Hh, Hl = split_i64_25(H_q)
            top = exact_i64_bdot(Q2h, Hh)
            mid = exact_i64_bdot(Q2h, Hl) + exact_i64_bdot(Q2l, Hh)
            Z = np.ascontiguousarray(((top + (mid >> 25)) >> 4).transpose(1, 0, 2).reshape(N2, K_tot))
            Zh, Zl = split_i64_25(Z)

            # Exact 2-limb Q1 * Z^T = Phh * 2^50 + (Phl + Plh) * 2^25 + Pll
            Phh = exact_i64_dot(Q1h, Zh)
            Phl = exact_i64_dot(Q1h, Zl)
            Plh = exact_i64_dot(Q1l, Zh)
            Pll = exact_i64_dot(Q1l, Zl)
            Pmid = Phl + Plh  # |Phl|, |Plh| < 2^61 => |Pmid| < 2^62
            M = (arb_mat(Phh.tolist()) * pow2_arb(104 - E)
                 + arb_mat(Pmid.tolist()) * pow2_arb(79 - E)
                 + arb_mat(Pll.tolist()) * pow2_arb(54 - E))
            if l1 == l2:
                M = (M + M.transpose()) * (arb(1) / 2)
            err_Z = z_err_fac * pow2_arb(50 - E)
            out.append((M, (es_sum + err_H + err_Z).upper()))
        return out

    def _assemble_sym_multi(self, ls, off, N, tms_grid, scale_lists) -> list[tuple[arb_mat, arb]]:
        n = len(ls)
        nr = len(scale_lists)
        Ms = [arb_mat(N, N) for _ in range(nr)]
        esq = [arb(0)] * nr
        for i, l1 in enumerate(ls):
            for j in range(i, n):
                l2 = ls[j]
                res = self._integrate_block_multi(l1, l2, tms_grid[i * n + j], scale_lists)
                for r, (blk, e) in enumerate(res):
                    arb_mat_put_block(Ms[r], off[l1], off[l2], blk)
                    esq[r] += e * e
                    if j != i:
                        arb_mat_put_block(Ms[r], off[l2], off[l1], blk.transpose())
                        esq[r] += e * e
        return [(Ms[r], esq[r].sqrt().upper()) for r in range(nr)]

    def _assemble_full(self, ls1, ls2, off1, off2, N1, N2, tms_grid,
                       sym: bool = False, scales: list[arb] | None = None) -> tuple[arb_mat, arb]:
        n2 = len(ls2)
        M = arb_mat(N1, N2)
        err_sq = arb(0)
        for i, l1 in enumerate(ls1):
            j0 = i if sym else 0
            for j in range(j0, n2):
                l2 = ls2[j]
                blk, e = self._integrate_block_multi(l1, l2, tms_grid[i * n2 + j], [scales])[0]
                arb_mat_put_block(M, off1[l1], off2[l2], blk)
                err_sq += e * e
                if sym and j != i:
                    arb_mat_put_block(M, off1[l2], off2[l1], blk.transpose())
                    err_sq += e * e
        return M, err_sq.sqrt().upper()

    def _compute_angular_at_point(self, k_a: arb, s1_a: arb):
        L, L2 = self.L, self.L2
        ne, no = self.ne, self.no
        n_alle = len(self.ang["all_le"]); n_allo = len(self.ang["all_lo"])
        nmax = self.ang["nmax"]
        K_hi = self.K_w_hi; Kf = self.K_f; rho = self.rho_w

        ns = self.n_sub
        W_ee = [[None] * ns for _ in range(ne * ne)]
        W_oo = [[None] * ns for _ in range(no * no)]
        Z_eo = [[None] * ns for _ in range(ne * no)]
        DW_ee = [[None] * ns for _ in range(ne * ne)]
        DW_oo = [[None] * ns for _ in range(no * no)]
        DZ_eo = [[None] * ns for _ in range(ne * no)]
        WTeW = [[None] * ns for _ in range(ne * ne)]
        WTeZ = [[None] * ns for _ in range(ne * no)]
        ZTeZ = [[None] * ns for _ in range(no * no)]
        WToW = [[None] * ns for _ in range(no * no)]

        ctx.prec = self.work_prec
        q_gal = {}
        for l in range(1, L + 1):
            for i, rho_i in self.secs[l]["rho_gal"].items():
                ai_lo = (self.D_gal_lo[i] + s1_a).lower()
                require(rho_i < ai_lo, 'rho_i < ai_lo')
                q_gal[(l, i)] = (rho_i * ai_lo / (ai_lo - rho_i)).upper()

        a1_lo, qe_max_sub, qo_max_sub = [], [], []
        l_tail_e = L2 + 1; l_tail_o = L2 + 2
        pi = arb.pi()
        y_sup_L = arb(2 * L + 1) / 4
        y_sup_LL2 = (arb(2 * L + 1) * arb(2 * L2 + 1)).sqrt() / 4

        def mat_to_tms(M: arb_mat, crem: arb) -> list[TM]:
            # Round to work_prec and convert each row to TM(order Kf)
            ents = (M * arb(1)).entries()
            nr = M.nrows()
            out = []
            for r in range(nr):
                base = r * K_hi
                p = arb_poly(ents[base:base + Kf])
                tp = arb_poly(ents[base + Kf:base + K_hi])
                out.append(TM(p, Kf, (crem + abs(tp(_UNIT_BALL))).upper()))
            return out

        old_cap = ctx.cap
        for s in range(ns):
            ctx.prec = 256
            ctx.cap = K_hi
            a_ser = self.D_sers[s] + s1_a
            b_ser = self.r_sers[s] * k_a
            MW, MZ, MW2, MWZ, MZ2 = angular_moments_series(a_ser, b_ser, nmax, K_hi)
            mW = ser_list_to_mat(MW, K_hi)
            mZ = ser_list_to_mat(MZ, K_hi)
            mW2 = ser_list_to_mat(MW2, K_hi)
            mWZ = ser_list_to_mat(MWZ, K_hi)
            mZ2 = ser_list_to_mat(MZ2, K_hi)

            We_all_m = self.ang["T_e_alle"] * mW
            Zo_all_m = self.ang["T_o_alle"] * mZ
            Wo_all_m = self.ang["T_o_allo"] * mW
            W2_ee_m = self.ang["T_ee"] * mW2
            Z2_ee_m = self.ang["T_ee"] * mZ2
            WZ_eo_m = self.ang["T_eo"] * mWZ
            Z2_oo_m = self.ang["T_oo"] * mZ2
            W2_oo_m = self.ang["T_oo"] * mW2

            ctx.prec = self.work_prec
            ac = (self.D_c[s] + s1_a).lower()
            bc = (k_a * self.cs[s]).lower()
            require(ac > 0 and bc >= 0, f"Invalid ac/bc at s={s}")
            eta_a = (self.D_diff[s] / ac).upper()
            eta_b = (rho * self.ds[s] / self.cs[s]).upper()
            eta = (eta_a * eta_a + eta_b * eta_b).sqrt().upper()
            require(eta < 1, f"Cauchy disk failed at s={s}: eta={float(eta):.3f}")
            inv_c = (arb(1) / (1 - eta)).upper()
            b1 = (arb(1) / ac).upper()
            b2 = (arb(1) / (ac * ac)).upper()
            if bc > 0:
                b1 = min(b1, (y_sup_LL2 * (2 / bc) * (bc / ac).asinh()).upper())
                b2 = min(b2, (y_sup_L * pi / (ac * bc)).upper())
            crem1 = cauchy_rem(inv_c * b1, rho, K_hi)
            crem2 = cauchy_rem(inv_c * inv_c * b2, rho, K_hi)

            We_f = mat_to_tms(We_all_m, crem1)
            Zo_f = mat_to_tms(Zo_all_m, crem1)
            Wo_f = mat_to_tms(Wo_all_m, crem1)
            W2e_f = mat_to_tms(W2_ee_m, crem2)
            Z2e_f = mat_to_tms(Z2_ee_m, crem2)
            WZ_f = mat_to_tms(WZ_eo_m, crem2)
            Z2o_f = mat_to_tms(Z2_oo_m, crem2)
            W2o_f = mat_to_tms(W2_oo_m, crem2)

            for i in range(ne):
                for j in range(ne):
                    W_ee[i * ne + j][s] = We_f[i * n_alle + j]
                    if j >= i:
                        dw = W2e_f[i * ne + j].sub(Z2e_f[i * ne + j])
                        DW_ee[i * ne + j][s] = dw
                        DW_ee[j * ne + i][s] = dw
                for j in range(no):
                    Z_eo[i * no + j][s] = Zo_f[j * n_alle + i]
                    DZ_eo[i * no + j][s] = WZ_f[i * no + j].scale(arb(2))
            for i in range(no):
                for j in range(no):
                    W_oo[i * no + j][s] = Wo_f[i * n_allo + j]
                    if j >= i:
                        dw = W2o_f[i * no + j].sub(Z2o_f[i * no + j])
                        DW_oo[i * no + j][s] = dw
                        DW_oo[j * no + i][s] = dw

            al = (self.D_lo[s] + s1_a).lower()
            a1_lo.append(al)
            def q_from_m(mv: arb) -> arb:
                require(mv < al, f"mv >= al at s={s}: {float(mv/al):.3f}")
                return (mv * al / (al - mv)).upper()

            qe_t = q_from_m(self.m_hi[l_tail_e][s])
            qo_t = q_from_m(self.m_hi[l_tail_o][s])
            gi = self.sub_to_gal[s]
            we = [arb(0)] * n_alle; qem = qe_t
            for idx, l in enumerate(self.ang["all_le"]):
                if l <= L:
                    ql = q_from_m(self.rho_inact[(l, s)]) if (l, s) in self.rho_inact else q_gal[(l, gi)]
                else:
                    ql = q_from_m(self.m_hi[l][s])
                we[idx] = ql - qe_t; qem = max(qem, ql)
            wo = [arb(0)] * n_allo; qom = qo_t
            for idx, l in enumerate(self.ang["all_lo"]):
                if l <= L:
                    ql = q_from_m(self.rho_inact[(l, s)]) if (l, s) in self.rho_inact else q_gal[(l, gi)]
                else:
                    ql = q_from_m(self.m_hi[l][s])
                wo[idx] = ql - qo_t; qom = max(qom, ql)
            qe_max_sub.append(qem); qo_max_sub.append(qom)

            # Accumulate full-degree polynomial first, truncate ONCE (faster & tighter!)
            def wsum(base_tm: TM, qt: arb, A_f, iA, B_f, iB, n_all, ws) -> TM:
                p = base_tm.p * qt
                e = base_tm.err * qt
                a0 = iA * n_all; b0 = iB * n_all
                for idx in range(n_all):
                    w = ws[idx]
                    ta = A_f[a0 + idx]; tb = B_f[b0 + idx]
                    p = p + (ta.p * tb.p) * w
                    e += abs(w) * (ta.abs_poly_ub() * tb.err + tb.abs_poly_ub() * ta.err + ta.err * tb.err)
                return TM(p, 2 * Kf, e.upper()).trunc(Kf)

            for i in range(ne):
                for j in range(i, ne):
                    tm = wsum(W2e_f[i * ne + j], qe_t, We_f, i, We_f, j, n_alle, we)
                    WTeW[i * ne + j][s] = tm; WTeW[j * ne + i][s] = tm
                for j in range(no):
                    WTeZ[i * no + j][s] = wsum(WZ_f[i * no + j], qe_t, We_f, i, Zo_f, j, n_alle, we)
            for i in range(no):
                for j in range(i, no):
                    tm = wsum(Z2o_f[i * no + j], qe_t, Zo_f, i, Zo_f, j, n_alle, we)
                    ZTeZ[i * no + j][s] = tm; ZTeZ[j * no + i][s] = tm
                    tmo = wsum(W2o_f[i * no + j], qo_t, Wo_f, i, Wo_f, j, n_allo, wo)
                    WToW[i * no + j][s] = tmo; WToW[j * no + i][s] = tmo
        ctx.cap = old_cap
        ctx.prec = self.work_prec
        return {
            "W_ee": W_ee, "W_oo": W_oo, "Z_eo": Z_eo,
            "DW_ee": DW_ee, "DW_oo": DW_oo, "DZ_eo": DZ_eo,
            "WTeW": WTeW, "WTeZ": WTeZ, "ZTeZ": ZTeZ, "WToW": WToW,
            "a1_lo": a1_lo, "q_gal": q_gal, "qe_max": qe_max_sub, "qo_max": qo_max_sub,
        }

    def _get_ehm(self, i: int, s: int, d: int) -> arb_mat:
        """Cached (d1 * Ku, Kf) arb_mat mapping f_s coeffs to ds_s * int e_{i,k} f_s t^a dt."""
        if not hasattr(self, "_ehm_cache"):
            self._ehm_cache = {}
        key = (i, s, d)
        if key in self._ehm_cache:
            return self._ehm_cache[key]
        Ku = self.K_u; Kf = self.K_f; io = self.inv_odd
        ds_s = self.ds_w[s]; eps = self.E_sub[(i, s)]
        d1 = d + 1
        rows = []
        z = arb(0)
        for k in range(d1):
            ep = eps[k]
            for a in range(Ku):
                for mf in range(Kf):
                    v = z
                    for me, em in enumerate(ep):
                        deg = a + me + mf
                        if (deg & 1) == 0:
                            v += em * io[deg]
                    rows.append(v * ds_s)
        M = arb_mat(d1 * Ku, Kf, rows)
        self._ehm_cache[key] = M
        return M

    def _compute_P_proj(self, target_ls, N_tgt, src_ls, src_off, N_src, get_tm, q_gal) -> tuple[arb_mat, arb]:
        """Compute P (N_tgt x N_src) with row (l, i, k) = sqrt(q_{l, i}) * <e_{i, k}, P_l F U_src>,
        so that Q_{N, i} = I_{I_i} - P_{N, i} gives U_src^* F^* T_mid F U_src = full - P^T P.
        Returns (P_poly, op_err_ub) with ||P_exact - P_poly||_2 <= op_err_ub.
        """
        Ku = self.K_u; Kf = self.K_f
        P = arb_mat(N_tgt, N_src)
        err_sq = arb(0)
        z = arb(0)
        row = 0
        # Pre-pack f_s coefficient columns once per (il, j, s)
        for il, l in enumerate(target_ls):
            sec = self.secs[l]
            st, en = sec["start_i"], sec["end_i"]
            for idx_i, i in enumerate(range(st, en)):
                d = sec["degs"][idx_i]
                d1 = d + 1
                sqq = q_gal[(l, i)].sqrt()
                subs = self.gal_to_subs[i]
                ehms = [self._get_ehm(i, s, d) for s in subs]
                for j, lp in enumerate(src_ls):
                    sp = self.secs[lp]
                    acc = arb_mat(d1, sp["N"])
                    e_row = [z] * d1
                    for s, ehm in zip(subs, ehms):
                        ds_s = self.ds_w[s]
                        ft = get_tm(il, j, s)
                        fc = ft.p.coeffs()
                        nf = len(fc)
                        require(nf <= Kf, "TM length exceeds Kf")
                        if nf < Kf:
                            fc = fc + [z] * (Kf - nf)
                        wf = (ehm * arb_mat(Kf, 1, fc)).entries()
                        W = arb_mat(d1, Ku, wf)
                        acc += W * sp["CT_list"][s]
                        eub = self.E_ub[(i, s)]
                        ebase = 2 * ds_s * sqq * (ft.err * sp["un_l2"][s] + ft.abs_ub() * sp["eu_l2"][s])
                        for k in range(d1):
                            e_row[k] += ebase * eub[k]
                    arb_mat_put_block(P, row, src_off[lp], acc * sqq)
                    for k in range(d1):
                        err_sq += e_row[k] * e_row[k]
                row += d1
        require(row == N_tgt, 'row == N_tgt')
        return P, err_sq.sqrt().upper()

    def _small_r_gamma(self, ls, l_tail: int, k_a: arb, s1_a: arb) -> tuple[arb, arb, arb]:
        """Certify ||W^{1/2} B_0 W^{1/2}|| <= gamma < 1 on (0, r_1) for k > 0, s1 >= 0.
        Returns (gamma, gam_gt, sum_cr_2lp1)."""
        require(k_a > 0 and s1_a >= 0, "Require k > 0 and s1 >= 0")
        pi = arb.pi()
        r1 = self.r1
        cD = (arb(19) / 120) * self.nu0
        require(r1 <= 1, "Require r1 <= 1")
        gam_le = arb(0)
        sum_cr_2lp1 = arb(0)
        for l in ls:
            sec = self.secs[l]
            lh2 = (arb(2 * l + 1) / 2) ** 2
            if sec["use_bA"]:
                cr = (self.C1 / lh2 + c1_K1_arb(l, self.I_K1) * self.nu0 / 6).upper()
            else:
                cr = (sec["a0"] * (self.C1 / lh2 + sec["c1_small"])).upper()
            sum_cr_2lp1 += cr * (2 * l + 1)
            b = (cr * r1 * pi * (2 * l + 1) / (4 * k_a)).upper()
            if s1_a > 0:
                b = min(b, (cr * r1 * r1 / s1_a).upper())
            gam_le += b
        lht2 = (arb(2 * l_tail + 1) / 2) ** 2
        gam_gt = (self.C1 / (lht2 * cD) + c1_K1_arb(l_tail, self.I_K1)).upper()
        gam = (gam_le + gam_gt).upper()
        require(gam < 1, f"small-r gamma={float(gam):.4f} >= 1")
        return gam, gam_gt, sum_cr_2lp1.upper()

    def prepare_point(self, k_a: arb, s1_a: arb):
        ctx.prec = self.work_prec
        t0 = time.process_time()
        ang = self._compute_angular_at_point(k_a, s1_a)
        t_ang = time.process_time() - t0
        ne, no = self.ne, self.no
        asm = self._assemble_full

        a1_lo = ang["a1_lo"]; qe_m = ang["qe_max"]; qo_m = ang["qo_max"]
        f1 = [(arb(1) / a).upper() for a in a1_lo]
        fr2 = [(arb(1) / (a * a)).upper() for a in a1_lo]
        ff2e = [(q / (a ** 3)).upper() for q, a in zip(qe_m, a1_lo)]
        ff2o = [(q / (a ** 3)).upper() for q, a in zip(qo_m, a1_lo)]

        (Wee, e_Wee), (E1_ee, e1), (R2_ee, e2), (F2e_ee, e3) = self._assemble_sym_multi(
            self.le, self.off_e, self.Ne, ang["W_ee"], [None, f1, fr2, ff2e])
        E1_ee += arb_mat_eye(self.Ne, e1)
        R2_ee += arb_mat_eye(self.Ne, e2)
        F2e_ee += arb_mat_eye(self.Ne, e3)

        (Woo, e_Woo), (E1_oo, o1), (R2_oo, o2), (F2e_oo, o3), (F2o_oo, o4) = self._assemble_sym_multi(
            self.lo, self.off_o, self.No, ang["W_oo"], [None, f1, fr2, ff2e, ff2o])
        E1_oo += arb_mat_eye(self.No, o1)
        R2_oo += arb_mat_eye(self.No, o2)
        F2e_oo += arb_mat_eye(self.No, o3)
        F2o_oo += arb_mat_eye(self.No, o4)

        Zeo, e_Zeo = asm(self.le, self.lo, self.off_e, self.off_o, self.Ne, self.No, ang["Z_eo"], False)
        DWee, e_DWee = asm(self.le, self.le, self.off_e, self.off_e, self.Ne, self.Ne, ang["DW_ee"], True)
        DWoo, e_DWoo = asm(self.lo, self.lo, self.off_o, self.off_o, self.No, self.No, ang["DW_oo"], True)
        DZeo, e_DZeo = asm(self.le, self.lo, self.off_e, self.off_o, self.Ne, self.No, ang["DZ_eo"], False)

        WTeW_f, e_WTeW = asm(self.le, self.le, self.off_e, self.off_e, self.Ne, self.Ne, ang["WTeW"], True)
        WTeZ_f, e_WTeZ = asm(self.le, self.lo, self.off_e, self.off_o, self.Ne, self.No, ang["WTeZ"], False)
        ZTeZ_f, e_ZTeZ = asm(self.lo, self.lo, self.off_o, self.off_o, self.No, self.No, ang["ZTeZ"], True)
        WToW_f, e_WToW = asm(self.lo, self.lo, self.off_o, self.off_o, self.No, self.No, ang["WToW"], True)
        t_asm = time.process_time() - t0 - t_ang

        P_We, e_PWe = self._compute_P_proj(
            self.le, self.Ne, self.le, self.off_e, self.Ne, lambda il, j, s: ang["W_ee"][il * ne + j][s], ang["q_gal"])
        P_Zo, e_PZo = self._compute_P_proj(
            self.le, self.Ne, self.lo, self.off_o, self.No, lambda il, j, s: ang["Z_eo"][il * no + j][s], ang["q_gal"])
        P_Wo, e_PWo = self._compute_P_proj(
            self.lo, self.No, self.lo, self.off_o, self.No, lambda il, j, s: ang["W_oo"][il * no + j][s], ang["q_gal"])

        n_PZo = arb_mat_op_ub(P_Zo)
        ZTeZ = ZTeZ_f - P_Zo.transpose() * P_Zo
        e_ZTeZ_sub = (e_ZTeZ + 2 * n_PZo * e_PZo + e_PZo * e_PZo).upper()

        n_PWo = arb_mat_op_ub(P_Wo)
        WToW = WToW_f - P_Wo.transpose() * P_Wo
        e_WToW_sub = (e_WToW + 2 * n_PWo * e_PWo + e_PWo * e_PWo).upper()

        gam_e, ggt_e, scr_e = self._small_r_gamma(self.le, self.L + 1, k_a, s1_a)
        gam_o, _, _ = self._small_r_gamma(self.lo, self.L + 2, k_a, s1_a)
        pi = arb.pi()
        a_rc = (D_arb(self.rc) + s1_a).lower()
        w0_k = (pi / k_a).upper()
        z0_k = (2 / k_a).upper()
        if s1_a > 0:
            w0_s = (2 * self.r1 / s1_a).upper()
            w0_fac = min(w0_k, w0_s)
            use_k_z0 = bool(z0_k < w0_s)
        else:
            w0_s = None
            w0_fac = w0_k
            use_k_z0 = True
        E0_ee = self.P0_e * w0_fac + self.Pinf_e * (arb(1) / a_rc).upper()
        if use_k_z0:
            require(z0_k <= w0_fac, "Expected 2/k <= w0_fac")
            E0_oo = self.P0_o * w0_fac + self.P0_o_div * z0_k + self.Pinf_o * (arb(1) / a_rc).upper()
        else:
            require(w0_s is not None and w0_s <= w0_fac, "Expected 2*r1/s1 <= w0_fac")
            E0_oo = self.P0_o * w0_fac + self.Pinf_o * (arb(1) / a_rc).upper()
        qi_e = (self.eps_inf_e / ((1 - self.eps_inf_e) * a_rc)).upper()
        qi_o = (self.eps_inf_o / ((1 - self.eps_inf_o) * a_rc)).upper()
        # On (0, r_1), with T_{sigma,0} = (1 - gam_sigma)^{-1} B_{sigma,0}:
        #   W T_{sigma,0} W <= (gam_sigma / (1 - gam_sigma)) W
        F0e_ee = self.P0_e * (w0_fac * gam_e / (1 - gam_e)).upper() + self.Pinf_e * qi_e
        F0o_oo = self.P0_o * (w0_fac * gam_o / (1 - gam_o)).upper() + self.Pinf_o * qi_o
        # For Z_0 T_{e,0} Z_0 on S_o (valid for all k > 0 and all s1 >= 0):
        z0_div = (self.r1 * scr_e / (k_a * k_a * (1 - gam_e))).upper()
        z0_gt = (ggt_e * w0_fac / (1 - gam_e)).upper()
        F0e_oo = self.P0_o_div * z0_div + self.P0_o * z0_gt + self.Pinf_o * qi_e

        Ho1 = self.Go - Woo
        Ho1_f = arb_mat_to_np(Ho1); Ho1_f = 0.5 * (Ho1_f + Ho1_f.T)
        Z_f = arb_mat_to_np(Zeo)
        X = np_to_arb_mat(np.linalg.solve(Ho1_f, Z_f.T))
        XT = X.transpose()
        X_norm = arb_mat_op_ub(X)
        r_X = (arb_mat_op_ub(Zeo.transpose() - Ho1 * X) + e_Zeo + e_Woo * X_norm).upper()

        e_A0 = (e_Wee + 2 * e_Zeo * X_norm + e_Woo * X_norm * X_norm).upper()
        A0 = (Wee - Zeo * X - XT * Zeo.transpose() + XT * Ho1 * X
              + arb_mat_eye(self.Ne, e_A0))
        A1 = -DWee + DZeo * X + XT * DZeo.transpose() + XT * DWoo * X
        e_A1 = (e_DWee + 2 * e_DZeo * X_norm + e_DWoo * X_norm * X_norm).upper()

        P_v = P_We - P_Zo * X
        e_Pv = (e_PWe + e_PZo * X_norm).upper()
        n_Pv = arb_mat_op_ub(P_v)
        e_Tv1 = (e_WTeW + 2 * e_WTeZ * X_norm + e_ZTeZ * X_norm * X_norm
                 + 2 * n_Pv * e_Pv + e_Pv * e_Pv).upper()
        T_v1 = (WTeW_f - WTeZ_f * X - XT * WTeZ_f.transpose() + XT * ZTeZ_f * X
                - P_v.transpose() * P_v + arb_mat_eye(self.Ne, e_Tv1))
        t_p = time.process_time() - t0 - t_ang - t_asm

        pt = {
            "k": k_a, "s1": s1_a, "gam_e": gam_e, "gam_o": gam_o,
            "Ho1": Ho1, "e_Woo": e_Woo, "WToW": WToW, "e_WToW": e_WToW_sub,
            "ZTeZ": ZTeZ, "e_ZTeZ": e_ZTeZ_sub,
            "A0": A0, "A1": A1, "e_A1": e_A1, "T_v1": T_v1,
            "X_norm": X_norm, "r_X": r_X,
            "E0_ee": E0_ee, "E0_oo": E0_oo, "XE0X": XT * E0_oo * X,
            "E1_ee": E1_ee, "E1_oo": E1_oo, "XE1X": XT * E1_oo * X,
            "R2_ee": R2_ee, "XR2X": XT * R2_oo * X,
            "F0e_ee": F0e_ee, "F0e_oo": F0e_oo, "XF0eX": XT * F0e_oo * X,
            "F2e_ee": F2e_ee, "F2e_oo": F2e_oo, "XF2eX": XT * F2e_oo * X,
            "F0o_oo": F0o_oo, "F2o_oo": F2o_oo,
            "e_A0": e_A0, "e_Tv1": e_Tv1,
            "Tv1_norm": arb_mat_op_ub(T_v1),
            "F0e_norm": arb_mat_op_ub(F0e_ee),
            "times": (t_ang, t_asm, t_p),
        }
        def sym_np(M):
            a = arb_mat_to_np(M)
            return 0.5 * (a + a.T)
        pt["_np"] = {
            k: sym_np(pt[k]) for k in (
                "Ho1", "WToW", "ZTeZ", "A0", "A1", "T_v1",
                "E0_ee", "E0_oo", "XE0X", "E1_ee", "E1_oo", "XE1X",
                "R2_ee", "XR2X", "F0e_ee", "F0e_oo", "XF0eX",
                "F2e_ee", "F2e_oo", "XF2eX", "F0o_oo", "F2o_oo",
            )
        }
        pt["_np"]["Ge"] = sym_np(self.Ge)
        return pt

    def check_upper_interval(self, pt: dict, delta: arb, tau: arb = arb(1) / 4,
                             fast_float_only: bool = False):
        """Certify for ALL lam in (-nu0, 0] cap [-nu0 + s1, -nu0 + s1 + delta]:
          ||T_oo(k, lam)|| < 1 and S(k, lam) > 0.
        Uses affine expansion R(lam) = R_1 - t R_1^2 + t^2 R_1^2 R(lam) for t in [0, delta].
        Returns (ok, oo_lo, s0_lo, sd_lo).
        """
        if fast_float_only:
            fn = pt["_np"]
            df = float(delta); df2 = df * df; tf = float(tau)
            Eoo = fn["E0_oo"] + df * fn["E1_oo"]
            Hc = (fn["Ho1"] - Eoo - 2 * fn["WToW"] - 2 * df2 * fn["F2o_oo"] - fn["F0o_oo"]
                  - (float(pt["e_Woo"]) + 2 * float(pt["e_WToW"])) * np.eye(self.No))
            h_ev = float(np.linalg.eigvalsh(Hc)[0])
            if h_ev <= 0:
                return False, h_ev, -1.0, -1.0
            R2m = (2 * (fn["E0_ee"] + df2 * fn["R2_ee"]) + 2 * (fn["XE0X"] + df2 * fn["XR2X"])
                   + df * float(pt["e_A1"]) * np.eye(self.Ne))
            Sm = 2 * (fn["ZTeZ"] + float(pt["e_ZTeZ"]) * np.eye(self.No)) + 2 * df2 * fn["F2e_oo"]
            eu = max(0.0, float(np.linalg.eigvalsh(Eoo)[-1]))
            su = max(0.0, float(np.linalg.eigvalsh(Sm)[-1]))
            so = max(0.0, float(np.linalg.eigvalsh(fn["F0e_oo"])[-1]))
            f1 = 1.0 + tf; f2 = 3.0 * (1.0 + 1.0 / tf)
            sc = (f2 * su + 3.0 * so) * 3.0 / (h_ev * h_ev)
            dv3 = (sc * eu) * (fn["E0_ee"] + df * fn["E1_ee"] + fn["XE0X"] + df * fn["XE1X"]) + sc * float(pt["r_X"])**2 * np.eye(self.Ne)
            Tup = f1 * fn["T_v1"] + (f2 * df2) * (fn["F2e_ee"] + fn["XF2eX"]) + 3.0 * (fn["F0e_ee"] + fn["XF0eX"]) + dv3
            S0f = fn["Ge"] - fn["A0"] - R2m - Tup
            e0 = float(np.linalg.eigvalsh(S0f)[0])
            ed = float(np.linalg.eigvalsh(S0f - df * fn["A1"])[0])
            return (e0 > 0 and ed > 0), h_ev, e0, ed

        ctx.prec = self.work_prec
        require(delta.is_finite() and delta >= 0 and tau.is_finite() and tau > 0, "Invalid delta/tau")
        d = delta; d2 = d * d
        E_oo = pt["E0_oo"] + pt["E1_oo"] * d

        # 1. Certify ||W^{1/2} K_o W^{1/2}|| < 1 and get h_o_lo <= lam_min(H_o(lam)).
        # On [r_1, r_cut]: W T_o W <= 2 W_1 T_o W_1 + 2 d^2 F2o_oo; on outer (disjoint): + F0o_oo.
        Ho_check = (pt["Ho1"] - E_oo - pt["WToW"] * 2 - pt["F2o_oo"] * (2 * d2) - pt["F0o_oo"]
                    - arb_mat_eye(self.No, (pt["e_Woo"] + 2 * pt["e_WToW"]).upper()))
        Hf = arb_mat_to_np(Ho_check); Hf = 0.5 * (Hf + Hf.T)
        h_ev = float(np.linalg.eigvalsh(Hf)[0])
        if h_ev <= 0:
            return False, arb(h_ev), arb(-1), arb(-1)
        oo_lo, _ = certify_sym_eigs(Ho_check)
        if not (oo_lo > 0):
            return False, oo_lo, arb(-1), arb(-1)
        # Note H_o(lam) = G_o - U_o^* W U_o >= Ho_check >= oo_lo * I (since W T_o W >= 0)!
        ho_lo = oo_lo

        # 2. First-order affine Q_o^+ bound:
        #   U_e^* Q_o^+(lam) U_e <= A0 + t A1 + d * e_A1 I + 2*(E0_ee + d^2 R2_ee) + 2*(XE0X + d^2 XR2X)
        # (Check: on [r_1, r_cut], |W - W_1 + t DW| <= d^2 W_1/a1^2, |Z - Z_1 + t DZ| <= d^2 W_1/a1^2;
        #  on outer, |W| <= E0, |Z| <= E0. So:
        #    W_ee: +1, -Z X - X^T Z^T: +1 on ee and +1 on X^T oo X, -X^T W_oo X: +1 on X^T oo X => 2 and 2!)
        R2_mat = ((pt["E0_ee"] + pt["R2_ee"] * d2) * 2
                  + (pt["XE0X"] + pt["XR2X"] * d2) * 2
                  + arb_mat_eye(self.Ne, (d * pt["e_A1"]).upper()))

        # 3. Tail term U_e^* Q_o^+ T_e Q_o^+ U_e, split into DISJOINT mid [r_1, r_cut] and outer:
        #   Q_o^+ U_e = v_1 + dv_1 + dv_2 + dv_3, where v_1 is supported on mid,
        #     dv_1 = (W - W_1) U_e, dv_2 = -(Z - Z_1) U_o X,
        #     dv_3 = -Z U_o y, y = H_o(lam)^{-1} [ (Z - Z_1)^T + (W_oo - W_1) X + (Z_1^T - H_{o,1} X) ].
        #   On mid:   <= (1 + tau) T_v1 + 3*(1 + 1/tau) * (d^2 F2e_ee + d^2 XF2eX + y^* S_mid y)
        #   On outer: <= 3 * (F0e_ee + XF0eX + y^* F0e_oo y)   (no (1+1/tau) since v_1 = 0 on outer!)
        #   where S_mid = 2*(ZTeZ + e_ZTeZ I) + 2*d^2 F2e_oo >= U_o^* Z_mid T_e Z_mid U_o.
        S_mid = (pt["ZTeZ"] + arb_mat_eye(self.No, pt["e_ZTeZ"])) * 2 + pt["F2e_oo"] * (2 * d2)
        _, eoo_ub = certify_sym_eigs(E_oo)
        _, smid_ub = certify_sym_eigs(S_mid)
        _, sout_ub = certify_sym_eigs(pt["F0e_oo"])
        eoo_ub = max(eoo_ub, arb(0)); smid_ub = max(smid_ub, arb(0)); sout_ub = max(sout_ub, arb(0))

        # ||y c_e||^2 <= (3 / ho_lo^2) * [ eoo_ub * c_e^*(E_ee + X^T E_oo X) c_e + r_X^2 ||c_e||^2 ]
        fac1 = 1 + tau
        fac2 = 3 * (1 + 1 / tau)
        s_comb = (fac2 * smid_ub + 3 * sout_ub) * 3 / (ho_lo * ho_lo)
        E_ee = pt["E0_ee"] + pt["E1_ee"] * d
        XEX = pt["XE0X"] + pt["XE1X"] * d
        dv3_mat = (E_ee + XEX) * (s_comb * eoo_ub).upper() + arb_mat_eye(self.Ne, (s_comb * pt["r_X"] ** 2).upper())

        T_up = (pt["T_v1"] * fac1
                + (pt["F2e_ee"] + pt["XF2eX"]) * (fac2 * d2)
                + (pt["F0e_ee"] + pt["XF0eX"]) * 3
                + dv3_mat)

        S0 = self.Ge - pt["A0"] - R2_mat - T_up
        Sd = S0 - pt["A1"] * d
        S0f = arb_mat_to_np(S0); S0f = 0.5 * (S0f + S0f.T)
        Sdf = arb_mat_to_np(Sd); Sdf = 0.5 * (Sdf + Sdf.T)
        e0 = float(np.linalg.eigvalsh(S0f)[0])
        ed = float(np.linalg.eigvalsh(Sdf)[0])
        if e0 <= 0 or ed <= 0:
            return False, oo_lo, arb(e0), arb(ed)
        s0_lo, _ = certify_sym_eigs(S0)
        sd_lo, _ = certify_sym_eigs(Sd) if not d.is_zero() else (s0_lo, s0_lo)
        return bool(s0_lo > 0 and sd_lo > 0), oo_lo, s0_lo, sd_lo

    def cover_upper_bound(self, k_frac: Fraction) -> bool:
        """Adaptively cover ALL of lam in (-nu0, 0] (i.e. s = lam + nu0 in [0, nu0])
        and rigorously certify B_k has NO real eigenvalue in (-nu0, 0] in S."""
        require(k_frac > 0, "k_frac must be strictly positive")
        t_start = time.time()
        ctx.prec = 384
        k_a = arb_from_frac(k_frac)
        s_end = self.nu0.upper()  # covering [0, s_end] strictly covers (-nu0, 0]
        s_cur = arb(0)
        step = 0
        min_oo = None; min_s0 = None; min_sd = None
        max_ge = arb(0); max_go = arb(0)
        print(f"\n=== Certifying no real eigenvalue of B_k in (-nu0, 0] at k = {k_frac} ({float(k_frac):.4f}) ===")
        while s_cur < s_end:
            tp = time.time()
            ctx.prec = 384
            pt = self.prepare_point(k_a, s_cur)
            dt_p = time.time() - tp
            # Choose largest delta that passes using float pre-check (then certify strictly in arb!)
            rem = (s_end - s_cur).upper()
            # Initial guess based on s_cur
            sf = float(s_cur)
            d_try = min(float(rem), max(2e-5, 0.5 * sf + 2e-5, 0.05 if sf > 0.05 else 0.0))
            # Pick tau = 1/4 (or 1/2 when margin is larger)
            tau = arb(1) / 4 if sf < 0.5 else arb(1) / 2
            # Double while passing, then halve/bisect
            ok, _, _, _ = self.check_upper_interval(pt, arb(d_try), tau, fast_float_only=True)
            if ok:
                while d_try < float(rem):
                    d_nxt = min(float(rem) * 1.0001, d_try * 2.0)
                    ok2, _, _, _ = self.check_upper_interval(pt, arb(d_nxt), tau, fast_float_only=True)
                    if ok2:
                        d_try = d_nxt
                    else:
                        break
                d_lo, d_hi = d_try, min(float(rem) * 1.0001, d_try * 2.0)
                if d_lo < float(rem):
                    for _ in range(4):
                        dm = 0.5 * (d_lo + d_hi)
                        if self.check_upper_interval(pt, arb(dm), tau, fast_float_only=True)[0]:
                            d_lo = dm
                        else:
                            d_hi = dm
                d_use = (rem + arb(1) / (10 ** 9)).upper() if d_lo >= float(rem) else arb(d_lo * 0.92).lower()
            else:
                while not ok and d_try > 1e-12:
                    d_try *= 0.5
                    ok, _, _, _ = self.check_upper_interval(pt, arb(d_try), tau, fast_float_only=True)
                if not ok:
                    ok0, oo0, s0, _ = self.check_upper_interval(pt, arb(0), tau, fast_float_only=False)
                    raise RuntimeError(
                        f"Failed at d=0, s={sf}: ok={ok0} oo={float(oo0):.4f} s0={float(s0):+.5f} "
                        f"F0e={float(pt['F0e_norm']):.3e} Tv1={float(pt['Tv1_norm']):.3e} "
                        f"e_A0={float(pt['e_A0']):.3e} e_Tv1={float(pt['e_Tv1']):.3e}"
                    )
                d_use = arb(d_try * 0.92).lower()

            # Rigorous arb certification
            require(d_use.is_exact() and d_use > 0, "Invalid d_use")
            ok, oo_lo, s0_lo, sd_lo = self.check_upper_interval(pt, d_use, tau, fast_float_only=False)
            while not ok:
                d_use = (d_use * arb(3) / 4).lower()
                require(d_use > arb(1) / (10 ** 12), f"Step size collapsed at s={sf}")
                ok, oo_lo, s0_lo, sd_lo = self.check_upper_interval(pt, d_use, tau, fast_float_only=False)
            require(ok and oo_lo > 0 and s0_lo > 0 and sd_lo > 0, "Certification postcondition failed")
            s_nxt = (s_cur + d_use).lower()  # exact lower bound => zero gap between intervals
            require(s_nxt.is_exact() and s_nxt > s_cur and s_nxt <= s_cur + d_use, "Interval continuity failed")
            min_oo = oo_lo if min_oo is None else min(min_oo, oo_lo)
            min_s0 = s0_lo if min_s0 is None else min(min_s0, s0_lo)
            min_sd = sd_lo if min_sd is None else min(min_sd, sd_lo)
            max_ge = max(max_ge, pt["gam_e"])
            max_go = max(max_go, pt["gam_o"])
            e_step = max(pt["e_A0"], pt["e_Tv1"], (d_use * pt["e_A1"]).upper())
            tau_str = "1/4" if tau == arb(1) / 4 else "1/2"
            step += 1
            print(f"  step {step:2d}: s in [{float(s_cur):.8e}, {float(s_nxt):.8e}] "
                  f"(d={float(d_use):.4e}, tau={tau_str}) | "
                  f"gam<=({fmt_ub(pt['gam_e'], 4)},{fmt_ub(pt['gam_o'], 4)}) | "
                  f"oo>={fmt_lb(oo_lo, 4)}, S0>={fmt_lb(s0_lo, 6, True)}, Sd>={fmt_lb(sd_lo, 6, True)} | "
                  f"e_Tv1<={fmt_sci_ub(pt['e_Tv1'], 1)} e_step<={fmt_sci_ub(e_step, 1)}")
            if self.show_timings:
                print(f"[time] step {step:2d} wall={time.time()-tp:.1f}s "
                      f"prep_cpu={pt['times'][0]:.1f}/{pt['times'][1]:.1f}/{pt['times'][2]:.1f}s "
                      f"total_cpu={time.process_time():.1f}s", file=sys.stderr)
            s_cur = s_nxt
        require(s_cur >= self.nu0, "Did not cover full interval [0, nu0]")
        print(f"[summary] covered [0, {fmt_lb(s_cur, 10)}] >= [0, nu0] (nu0 <= {fmt_ub(self.nu0, 10)}) "
              f"in {step} contiguous intervals")
        print(f"[summary] max_gam<=({fmt_ub(max_ge, 4)}, {fmt_ub(max_go, 4)}), "
              f"min_oo>={fmt_lb(min_oo, 4)}, min_S0>={fmt_lb(min_s0, 6, True)}, min_Sd>={fmt_lb(min_sd, 6, True)}")
        print(f"CERTIFIED: k_c <= {k_frac} ({float(k_frac):.4f}) in {step} intervals.")
        if self.show_timings:
            print(f"[time] cover wall={time.time()-t_start:.1f}s total_cpu={time.process_time():.1f}s", file=sys.stderr)
        return True



# ===========================================================================
# Phase 2: k=0 gaps, 2D resolvent expansion, and S_inv contraction
# ===========================================================================
import argparse
import math
import sys
import time
from fractions import Fraction
from math import comb
import numpy as np
import flint
from flint import arb, acb, arb_mat, arb_poly, arb_series, ctx

def ell_spec_v2(ell: int):
    """Tighter v2 sector spec keeping rho_max <= ~0.54 across all ell >= 1,
    small rho_{1,3}/D on [0.01, 0.21], and active l >= 10 down to r = 0.08."""
    F = Fraction
    if ell in (1, 3):
        return 0, 26, [2] * 26, False, F(5), F(5, 2), F(5, 2)  # N = 78
    elif ell <= 9:
        return 0, 26, [1] * 9 + [2] * 17, False, F(5), F(5, 2), F(5, 2)  # N = 69
    elif ell <= 12:
        return 6, 22, [1] * 6 + [2] * 8 + [1] * 2, True, F(1), F(1), F(1)  # N = 40
    else:
        return 6, 21, [1] * 6 + [2] * 7 + [1] * 2, True, F(1), F(1), F(1)  # N = 37


def certify_C_D() -> arb:
    """Certify C_D >= sup_{x > 0} 2 x F(x) using certify_bound_A(0, N=6000)."""
    old = ctx.prec
    ctx.prec = 256
    _, C0 = certify_bound_A(Fraction(0), N=6000)
    cd = (C0 / (8 * (2 * arb.pi()).sqrt())).upper()
    ctx.prec = old
    return cd


def certify_sonin_y_half() -> arb:
    """Certify sup_{|mu| <= 1/2} y_ell(mu)^2 <= 3/4 for ALL ell >= 1.
    Checks ell = 1 exactly (y_1^2 = (3/4)(1 - mu^2)), ell = 2..5 directly on
    mu in [0, 1/2] (200 uniform subintervals [i/400, (i+1)/400]),
    and checks the Sonin bound at ell = 6 and ell = 7 (< 3/4); monotonicity
    for even ell >= 6 and odd ell >= 7 is proved algebraically in proof.md."""
    old = ctx.prec
    ctx.prec = 256
    lim = arb(3) / 4
    for ell in range(1, 6):
        ns_f, dp = y_l_poly_frac(ell)
        if ell == 1:
            require(ns_f == Fraction(3, 4) and dp == [Fraction(1)], "unexpected y_1")
            continue
        ns = arb_from_frac(ns_f)
        pp = arb_poly([arb_from_frac(c) for c in dp])
        best = arb(0)
        for i in range(200):
            mb = (arb(i) / 400).union(arb(i + 1) / 400)
            pv = pp(mb)
            val = arb_abs_ub(ns * (1 - mb ** 2) * (pv ** 2))
            if val > best:
                best = val
        require(best <= lim, f"Sonin direct check failed at l={ell}: {best}")
    sq3_2 = arb(3).sqrt() / 2
    for ell in (6, 7):
        ns = arb(2 * ell + 1) / arb(2 * ell * (ell + 1))
        qp = (arb(2 * ell + 1) / 2) ** 2 - arb(3) / 4
        qh = (arb(2 * ell + 1) / 2) ** 2 - arb(1)
        m = ell // 2
        c = arb(comb(2 * m, m)) / pow2_arb(2 * m)
        if ell % 2 == 1:
            rhs = qp * ns * (arb(ell) * c) ** 2
        else:
            rhs = ns * (arb(ell * (ell + 1)) * c) ** 2
        bnd = ((rhs / qh) / sq3_2).upper()
        require(bnd < lim, f"Sonin bound failed at l={ell}: {bnd}")
    ctx.prec = old
    return lim


def certify_m_over_D_sup_all(ell: int, kap2: arb, C1: arb, I_K1: arb, nu0: arb) -> arb:
    """Certify sup_{r > 0} tilde_m_ell(r) / D(r)."""
    r0 = arb(1) / 10
    cD = (arb(19) / 120) * nu0
    lh2 = (arb(2 * ell + 1) / 2) ** 2
    b_sm = (C1 / (lh2 * cD) + c1_K1_arb(ell, I_K1)).upper()
    b_hi = certify_m_over_D_sup_from(ell, r0, kap2, C1, I_K1)
    require(b_sm.is_finite() and b_hi.is_finite(), "non-finite m/D sup")
    return max(b_sm, b_hi)


def build_angular_tables_v2(L: int, L2: int, prec: int = 384):
    old = ctx.prec
    ctx.prec = prec
    le = list(range(1, L + 1, 2))
    lo = list(range(2, L + 1, 2))
    all_le = list(range(1, L2 + 1, 2))
    all_lo = list(range(2, L2 + 1, 2))
    nmax = (L + L2) // 2 + 1
    yp = {l: y_l_poly_frac(l) for l in range(1, L2 + 1)}

    def prod_coeffs(l1: int, l2: int) -> list[arb]:
        n1, p1 = yp[l1]; n2, p2 = yp[l2]
        d = len(p1) + len(p2) - 2
        q = [Fraction(0)] * (d + 3)
        for i, a in enumerate(p1):
            if not a:
                continue
            for j, b in enumerate(p2):
                if not b:
                    continue
                ab = a * b
                q[i + j] += ab
                q[i + j + 2] -= ab
        pref = arb_from_frac(n1 * n2).sqrt()
        parity = (l1 + l2) % 2
        out = [arb(0)] * (nmax + 1)
        for deg, val in enumerate(q):
            if val:
                require(deg % 2 == parity, "parity mismatch")
                out[deg // 2] = pref * arb_from_frac(val)
        return out

    def make_table(ls1, ls2):
        rows = []
        for l1 in ls1:
            for l2 in ls2:
                rows.extend(prod_coeffs(l1, l2))
        return arb_mat(len(ls1) * len(ls2), nmax + 1, rows)

    res = {
        "L": L, "L2": L2,
        "le": le, "lo": lo, "all_le": all_le, "all_lo": all_lo, "nmax": nmax,
        "T_e_alle": make_table(le, all_le),
        "T_o_alle": make_table(lo, all_le),
        "T_e_allo": make_table(le, all_lo),
        "T_o_allo": make_table(lo, all_lo),
        "T_ee": make_table(le, le),
        "T_eo": make_table(le, lo),
        "T_oo": make_table(lo, lo),
    }
    ctx.prec = old
    return res


def angular_moments_v2(a_ser: arb_series, b_ser: arb_series, r_ser: arb_series,
                       n_need: int, K_hi: int, need_az: bool = True):
    """Return MW, MZ, MW2, MWZ, MZ2, MKW, MKZ, MAZ (each length n_need + 1;
    MKW/MKZ/MAZ are None when need_az=False)."""
    require(ctx.cap == K_hi, "ctx.cap mismatch")
    require(a_ser.prec >= K_hi and b_ser.prec >= K_hi and r_ser.prec >= K_hi,
            "series prec < K_hi")
    a0 = a_ser[0]; b0 = b_ser[0]
    require(a0 > 0, "a0 must be > 0")
    if b0 > 0 and a0.mid() <= b0.mid() * 2:
        b_inv = b_ser.inv()
        c = a_ser * b_inv
        c2 = c * c
        c_inv = c.inv()
        at = c_inv.atan()
        J = [2 * c_inv * at]
        K = [c_inv * c_inv * ((1 + c2).inv() + c_inv * at)]
        Lm = [(1 + c_inv * c_inv).log()] if need_az else None
        for n in range(1, n_need + 3):
            J.append(arb(2) / (2 * n - 1) - c2 * J[-1])
            K.append(J[n - 1] - c2 * K[-1])
            if need_az and n <= n_need:
                Lm.append(arb(1) / n - c2 * Lm[-1])
        cb = c * b_inv; b2_inv = b_inv * b_inv; c2b2 = c2 * b2_inv; cb2 = c * b2_inv
        MW = [cb * J[n] for n in range(n_need + 1)]
        MZ = [b_inv * J[n + 1] for n in range(n_need + 1)]
        MW2 = [c2b2 * K[n] for n in range(n_need + 2)]
        MWZ = [cb2 * K[n + 1] for n in range(n_need + 1)]
        MZ2 = [b2_inv * K[n + 1] for n in range(n_need + 2)]
        MAZ = [b_inv * Lm[n] for n in range(n_need + 1)] if need_az else None
    else:
        a_inv = a_ser.inv()
        s = b_ser * a_inv
        s2 = s * s
        s2_max = sum((abs(s2[k]) for k in range(K_hi)), arb(0)).upper()
        require(s2_max < arb(1) / 2, f"s2_max={s2_max}")
        s2_f = float(s2_max)
        n_pad = 8 if s2_f <= 0.0 else max(8, min(260, math.ceil(-240.0 / math.log2(min(s2_f, 0.5)))))
        N_top = n_need + 2 + n_pad
        jb = (2 / (1 - s2_max)).upper()
        kb = (2 / ((1 - s2_max) ** 2)).upper()
        j_cur = arb_series([arb(0, jb)] * K_hi)
        k_cur = arb_series([arb(0, kb)] * K_hi)
        if need_az:
            lb = (1 / (1 - s2_max)).upper()
            l_cur = arb_series([arb(0, lb)] * K_hi)
            Lt = [None] * (n_need + 1)
        Jt = [None] * (n_need + 3)
        Kt = [None] * (n_need + 3)
        for n in range(N_top - 1, -1, -1):
            j_cur = arb(2) / (2 * n + 1) - s2 * j_cur
            k_cur = j_cur - s2 * k_cur
            if need_az:
                l_cur = arb(1) / (n + 1) - s2 * l_cur
            if n <= n_need + 2:
                Jt[n] = j_cur
                Kt[n] = k_cur
            if need_az and n <= n_need:
                Lt[n] = l_cur
        a2_inv = a_inv * a_inv
        sa = s * a_inv; sa2 = s * a_inv * a_inv; s2a2 = s2 * a2_inv
        MW = [a_inv * Jt[n] for n in range(n_need + 1)]
        MZ = [sa * Jt[n + 1] for n in range(n_need + 1)]
        MW2 = [a2_inv * Kt[n] for n in range(n_need + 2)]
        MWZ = [sa2 * Kt[n + 1] for n in range(n_need + 1)]
        MZ2 = [s2a2 * Kt[n + 1] for n in range(n_need + 2)]
        MAZ = [sa * Lt[n] for n in range(n_need + 1)] if need_az else None
    if need_az:
        two_r = r_ser * 2
        MKW = [two_r * MWZ[n] for n in range(n_need + 1)]
        MKZ = [r_ser * (MW2[n + 1] - MZ2[n + 1]) for n in range(n_need + 1)]
    else:
        MKW = None; MKZ = None
    return MW, MZ, MW2[:n_need + 1], MWZ, MZ2[:n_need + 1], MKW, MKZ, MAZ


def certify_sym_min_and_second(M: arb_mat) -> tuple[arb, arb]:
    Mf = arb_mat_to_np(M); Mf = 0.5 * (Mf + Mf.T)
    _, Qf = np.linalg.eigh(Mf)
    Q = np_to_arb_mat(Qf); QT = Q.transpose()
    B = QT * M * Q
    lo, _ = arb_mat_gershgorin(B)
    glo, ghi = arb_mat_gershgorin(QT * Q)
    require(glo > 0, "Q not invertible")
    l1 = (lo / ghi).lower() if lo >= 0 else (lo / glo).lower()
    n = M.nrows()
    diag = [B[i, i] for i in range(n)]
    B_off = arb_mat(B); z = arb(0)
    for i in range(n):
        B_off[i, i] = z; B_off[i, 0] = z; B_off[0, i] = z
    rb = B_off * _ball_col(n)
    lo2 = min((diag[i] - arb_abs_ub(rb[i, 0])).lower() for i in range(1, n))
    l2 = (lo2 / ghi).lower() if lo2 >= 0 else (lo2 / glo).lower()
    return l1, l2


def col_norm_ub(v: arb_mat) -> arb:
    """Rigorous upper bound on ||v||_2 for an n x 1 arb_mat."""
    s = arb(0)
    for i in range(v.nrows()):
        x = v[i, 0]
        s += x * x
    return arb_abs_ub(s).sqrt().upper()


def quad_form(v: arb_mat, M: arb_mat) -> arb:
    return (v.transpose() * (M * v))[0, 0]


def quad_form_ub(v: arb_mat, M: arb_mat) -> arb:
    q = quad_form(v, M)
    require(q.is_finite(), "Non-finite quad_form")
    return max(q.upper(), arb(0))


def certify_subspace_min(M: arb_mat, Qp: arb_mat, QpT: arb_mat, glo: arb, ghi: arb,
                         qp_z=None) -> arb:
    """Rigorous lower bound on inf_{u in ran(Qp), ||u||=1} u^T M u,
    given glo I <= Qp^T Qp <= ghi I (glo > 0)."""
    if qp_z is not None:
        Qpz, QpTz, eQ = qp_z
        B, eB = fast_cong(Qpz, QpTz, eQ, ghi.sqrt().upper(), M)
        lo, _ = certify_sym_eigs(B)
        lo = (lo - eB).lower()
    else:
        B = QpT * M * Qp
        lo, _ = certify_sym_eigs(B)
    return (lo / ghi).lower() if lo >= 0 else (lo / glo).lower()


def certify_k0_gaps(ver: Verifier, g_o_f: Fraction = Fraction(9),
                    g_e_f: Fraction = Fraction(13, 2)) -> None:
    """Part A: certify -L_o >= g_o on S_o and -L_e >= g_e on S_e ominus C psi_0."""
    ctx.prec = ver.work_prec
    print(f"\n=== Part A: Certifying k=0 spectral gaps (g_o >= {g_o_f}, g_e >= {g_e_f}) ===")
    # First certify sup_{r > 0} tilde_m_ell(r) / D(r) < 1 for ell = 8 (hence all ell >= 8)
    m8_sup = certify_m_over_D_sup_all(8, ver.kap2, ver.C1, ver.I_K1, ver.nu0)
    require(m8_sup < 1, f"m_8/D = {m8_sup} >= 1")
    print(f"  [k=0] all ell >= 8: sup tilde_m_ell/D <= {fmt_ub(m8_sup, 4)} < 1 (so -L_ell >= nu0)")

    def check_sector(ell: int, g_f: Fraction, need_second: bool):
        g_a = arb_from_frac(g_f)
        s1 = (ver.nu0 - g_a).lower()
        require(s1 > 0, "g >= nu0")
        sec = ver.secs[ell]
        N = sec["N"]
        K_hi = ver.K_w_hi; Kf = ver.K_f; rho = ver.rho_w
        ns = ver.n_sub
        # Small-r (0, r_1): W <= 1/s1
        lh2 = (arb(2 * ell + 1) / 2) ** 2
        if sec["use_bA"]:
            cr = (ver.C1 / lh2 + c1_K1_arb(ell, ver.I_K1) * ver.nu0 / 6).upper()
        else:
            cr = (sec["a0"] * (ver.C1 / lh2 + sec["c1_small"])).upper()
        gam0 = (cr * ver.r1 * ver.r1 / s1).upper()
        require(gam0 < 1, f"k=0 gam0 >= 1 at l={ell}")
        # Large-r (r_cut, inf)
        a_rc = (D_arb(ver.rc) + s1).lower()
        if sec["use_bA"]:
            eps_i = certify_m_over_D_sup_from(ell, ver.rc, ver.kap2, ver.C1, ver.I_K1)
        else:
            eps_i = (sec["ai"] * (32 * arb.pi() / (ver.rc * a_rc) + sec["c1_inf"])).upper()
        require(eps_i < 1, f"k=0 eps_i >= 1 at l={ell}")
        # Active q_gal
        q_gal = {}
        for i, rho_i in sec["rho_gal"].items():
            ai_lo = (ver.D_gal_lo[i] + s1).lower()
            require(rho_i < ai_lo, "k=0 rho_i >= ai_lo")
            q_gal[(ell, i)] = (rho_i * ai_lo / (ai_lo - rho_i)).upper()
        # W_1 = 1 / (D + s1) >= 1 / (nu - g) (since s1 <= nu0 - g, W_1 >= W!)
        W_tms = []; WTW_tms = []
        old_cap = ctx.cap
        for s in range(ns):
            ctx.prec = 256; ctx.cap = K_hi
            a_ser = ver.D_sers[s] + s1
            w_ser = a_ser.inv()
            w2_ser = w_ser * w_ser
            ctx.prec = ver.work_prec
            ac = (ver.D_c[s] + s1).lower()
            eta = (ver.D_diff[s] / ac).upper()
            require(eta < 1, "k=0 Cauchy disk failed")
            amin = (ac * (1 - eta)).lower()
            c1 = cauchy_rem(arb(1) / amin, rho, K_hi)
            c2 = cauchy_rem(arb(1) / (amin * amin), rho, K_hi)
            wt = TM(arb_poly(w_ser.coeffs()), K_hi, c1).trunc(Kf)
            w2t = TM(arb_poly(w2_ser.coeffs()), K_hi, c2).trunc(Kf)
            al = (ver.D_lo[s] + s1).lower()
            if (ell, s) in ver.rho_inact:
                mv = ver.rho_inact[(ell, s)]
                require(mv < al, "k=0 inact >= al")
                ql = (mv * al / (al - mv)).upper()
            else:
                ql = q_gal[(ell, ver.sub_to_gal[s])]
            W_tms.append(wt)
            WTW_tms.append(w2t.scale(ql))
        ctx.cap = old_cap
        ctx.prec = ver.work_prec
        Wm, eW = ver._integrate_block_multi(ell, ell, W_tms, [None])[0]
        WTWm, eWTW = ver._integrate_block_multi(ell, ell, WTW_tms, [None])[0]
        P, eP = ver._compute_P_proj([ell], N, [ell], {ell: 0}, N, lambda il, j, s: W_tms[s], q_gal)
        nP = arb_mat_op_ub(P)
        # Outer: on (0, r_1), int |f|^2 dr <= r1 * Q0, W + W T_0 W <= (1 / (1 - gam0)) / s1
        out_m = (sec["Q0"] * (ver.r1 / (s1 * (1 - gam0))).upper()
                 + sec["Qinf"] * (arb(1) / (a_rc * (1 - eps_i))).upper())
        etot = (eW + eWTW + 2 * nP * eP + eP * eP).upper()
        M = sec["G"] - Wm - (WTWm - P.transpose() * P) - out_m - arb_mat_eye(N, etot)
        if need_second:
            l1, l2 = certify_sym_min_and_second(M)
            require(l2 > 0, f"k=0 l={ell} lam_2={l2} <= 0")
            print(f"  [k=0] ell={ell}, g={g_f}: lam_1>={fmt_lb(l1, 5, True)}, lam_2>={fmt_lb(l2, 5, True)} > 0")
        else:
            l1, _ = certify_sym_eigs(M)
            require(l1 > 0, f"k=0 l={ell} lam_1={l1} <= 0")
            print(f"  [k=0] ell={ell}, g={g_f}: lam_1>={fmt_lb(l1, 5, True)} > 0")

    for ell in (2, 4, 6):
        check_sector(ell, g_o_f, False)
    check_sector(1, g_e_f, True)
    for ell in (3, 5, 7):
        check_sector(ell, g_e_f, False)
    print(f"  [k=0] CERTIFIED: -L_o >= {g_o_f}, -L_e|_{{psi_0^perp}} >= {g_e_f}.")


class VerifierV2:
    def __init__(self, L_max: int = 18, K_u: int = 14, K_f: int = 12,
                 K_w_hi: int = 36, work_prec: int = 128, use_v2_spec: bool = True,
                 show_timings: bool = False):
        if use_v2_spec:
            global ell_spec
            ell_spec = ell_spec_v2
        self.ver = Verifier(L=L_max, L2=L_max + 2, K_u=K_u, K_f=K_f,
                               K_w_hi=K_w_hi, work_prec=work_prec, show_timings=show_timings)
        self.L_max = L_max
        self.show_timings = show_timings
        self.C_D = certify_C_D()
        self.y_half_sq = certify_sonin_y_half()
        print(f"[v2] C_D<={fmt_ub(self.C_D, 6)}, sup_{{|mu|<=1/2}} y_l^2 <= 3/4 certified (all l>=1)")
        self._ang_cache = {}
        self._m_hi_cache = {}
        self._view_cache = {}
        self._m_sup_cache = {}

    def _get_m_hi(self, l: int) -> list[arb]:
        if l not in self._m_hi_cache:
            v = self.ver
            old = ctx.prec; ctx.prec = 256
            self._m_hi_cache[l] = [m_ell_ub(v.his[s], l, v.kap2, v.C1, v.I_K1) for s in range(v.n_sub)]
            ctx.prec = old
        return self._m_hi_cache[l]

    def _get_m_sup_inf(self, l: int) -> arb:
        if l not in self._m_sup_cache:
            v = self.ver
            old = ctx.prec; ctx.prec = 256
            self._m_sup_cache[l] = certify_m_over_D_sup_from(l, v.rc, v.kap2, v.C1, v.I_K1)
            ctx.prec = old
        return self._m_sup_cache[l]

    def _get_view(self, L: int, L2: int) -> dict:
        key = (L, L2)
        if key in self._view_cache:
            return self._view_cache[key]
        require(2 <= L <= self.L_max and L % 2 == 0 and L2 > L and L2 % 2 == 0, "bad L/L2")
        v = self.ver
        ang_prec = 384 if (L + L2) > 64 else 256
        ang = build_angular_tables_v2(L, L2, prec=384)
        le = ang["le"]; lo = ang["lo"]
        ne = len(le); no = len(lo)
        ctx.prec = v.work_prec
        off_e = {}; off = 0
        for l in le:
            off_e[l] = off; off += v.secs[l]["N"]
        Ne = off
        off_o = {}; off = 0
        for l in lo:
            off_o[l] = off; off += v.secs[l]["N"]
        No = off
        Ge = arb_mat_block_diag([v.secs[l]["G"] for l in le])
        Go = arb_mat_block_diag([v.secs[l]["G"] for l in lo])
        # Weighted Cauchy-Schwarz: for any exact a_j > 0 with S = sum_j a_j,
        # |sum_j f_j y_j|^2 <= S * sum_j (1/a_j) |f_j|^2 y_j^2.
        def make_wcs_p0(ls, y_facs):
            blks = [v.secs[l]["Q0"] * yf for l, yf in zip(ls, y_facs)]
            a_list = []
            for b in blks:
                nf = max(float(arb_mat_op_ub(b)), 1e-12)
                aa = arb(nf)
                require(aa.is_finite() and aa.is_exact() and aa > 0, "bad wcs weight")
                a_list.append(aa)
            S = sum(a_list, arb(0)).upper()
            return arb_mat_block_diag([b * (S / aa).upper() for b, aa in zip(blks, a_list)])
        P0_e = make_wcs_p0(le, [(arb(2 * l + 1) / 4).upper() for l in le])
        P0_o = make_wcs_p0(lo, [(arb(2 * l + 1) / 4).upper() for l in lo])
        P0_o_div = make_wcs_p0(lo, [v.M_prime[l] for l in lo])
        # P0_r3 bounds int_0^{r_1} sup_mu |f|^2 r^{-3} dr (since int r^{2l-1} = r1^{2l}/(2l) = ((l+1)/(l r1^2)) * int r^{2l+1})
        r1_sq = v.r1 * v.r1
        P0_r3_e = make_wcs_p0(le, [(arb(2 * l + 1) / 4 * arb(l + 1) / (arb(l) * r1_sq)).upper() for l in le])
        P0_r3_o = make_wcs_p0(lo, [(arb(2 * l + 1) / 4 * arb(l + 1) / (arb(l) * r1_sq)).upper() for l in lo])
        Pinf_e = arb_mat_block_diag([v.secs[l]["Qinf"] for l in le])
        Pinf_o = arb_mat_block_diag([v.secs[l]["Qinf"] for l in lo])
        eps_inf_e = self._get_m_sup_inf(L + 1)
        eps_inf_o = self._get_m_sup_inf(L + 2)
        D_rc = D_arb(v.rc).lower()
        for l in range(1, L + 1):
            sec = v.secs[l]
            if sec["use_bA"]:
                val = self._get_m_sup_inf(l)
            else:
                val = (sec["ai"] * (32 * arb.pi() / (v.rc * D_rc) + sec["c1_inf"])).upper()
            require(val < 1, f"eps_inf >= 1 at l={l}")
            if l % 2 == 1:
                eps_inf_e = max(eps_inf_e, val)
            else:
                eps_inf_o = max(eps_inf_o, val)
        for l in range(L + 1, L2 + 3):
            self._get_m_hi(l)
        vw = {
            "L": L, "L2": L2, "ang_prec": ang_prec, "ang": ang,
            "le": le, "lo": lo, "ne": ne, "no": no,
            "off_e": off_e, "off_o": off_o, "Ne": Ne, "No": No,
            "Ge": Ge, "Go": Go,
            "P0_e": P0_e, "P0_o": P0_o, "P0_o_div": P0_o_div,
            "P0_r3_e": P0_r3_e, "P0_r3_o": P0_r3_o,
            "Pinf_e": Pinf_e, "Pinf_o": Pinf_o,
            "eps_inf_e": eps_inf_e, "eps_inf_o": eps_inf_o,
        }
        self._view_cache[key] = vw
        return vw

    def _small_r_gamma_v2(self, ls, l_tail: int, k_a: arb, s1_a: arb, is_odd_parity: bool):
        """Sonin-sharpened ||W^{1/2} B_0 W^{1/2}|| <= gamma < 1 on (0, r_1).
        Uses y_l(mu)^2 <= 3/4 on |mu| <= 1/2, and W = a / (a^2 + k^2 r^2 mu^2)
        <= 1 / (2 k r |mu|) <= 1 / (k r) on |mu| > 1/2, giving
        int_{-1}^1 y_l^2 W dmu <= (3 pi / 4 + 1) / (k r) for all l >= 1.
        Returns (gam, gam_gt, sum_cr_2lp1, sum_cr_Mp)."""
        v = self.ver
        require(k_a > 0 and s1_a >= 0, "Require k > 0, s1 >= 0")
        pi = arb.pi(); r1 = v.r1
        cD = (arb(19) / 120) * v.nu0
        c_sonin = (arb(3) * pi / 4 + 1).upper()
        gam_le = arb(0); scr_2 = arb(0); scr_mp = arb(0)
        for l in ls:
            sec = v.secs[l]
            lh2 = (arb(2 * l + 1) / 2) ** 2
            if sec["use_bA"]:
                cr = (v.C1 / lh2 + c1_K1_arb(l, v.I_K1) * v.nu0 / 6).upper()
            else:
                cr = (sec["a0"] * (v.C1 / lh2 + sec["c1_small"])).upper()
            scr_2 += cr * (2 * l + 1)
            if is_odd_parity:
                scr_mp += cr * v.M_prime[l]
            c_ang = min(c_sonin, (pi * (2 * l + 1) / 4).upper())
            b = (cr * r1 * c_ang / k_a).upper()
            if s1_a > 0:
                b = min(b, (cr * r1 * r1 / s1_a).upper())
            gam_le += b
        lht2 = (arb(2 * l_tail + 1) / 2) ** 2
        gam_gt = (v.C1 / (lht2 * cD) + c1_K1_arb(l_tail, v.I_K1)).upper()
        gam = (gam_le + gam_gt).upper()
        require(gam < 1, f"small-r gamma={float(gam):.4f} >= 1")
        return gam, gam_gt, scr_2.upper(), scr_mp.upper()

    def prepare_point_2d(self, k_a: arb, s1_a: arb, L: int, L2: int,
                         need_2d: bool = True, keep_ang: bool = False) -> dict:
        v = self.ver
        vw = self._get_view(L, L2)
        ang = vw["ang"]; le = vw["le"]; lo = vw["lo"]
        ne = vw["ne"]; no = vw["no"]; Ne = vw["Ne"]; No = vw["No"]
        off_e = vw["off_e"]; off_o = vw["off_o"]
        n_alle = len(ang["all_le"]); n_allo = len(ang["all_lo"])
        nmax = ang["nmax"]; ang_prec = vw["ang_prec"]
        K_hi = v.K_w_hi; Kf = v.K_f; rho = v.rho_w; ns = v.n_sub
        t0 = time.process_time()

        def mk(m): return [[None] * ns for _ in range(m)]
        W_ee = mk(ne*ne); W_oo = mk(no*no); Z_eo = mk(ne*no)
        DW_ee = mk(ne*ne); DW_oo = mk(no*no); DZ_eo = mk(ne*no)
        WTeW = mk(ne*ne); WTeZ = mk(ne*no); ZTeZ = mk(no*no); WToW = mk(no*no)
        if need_2d:
            KW_ee = mk(ne*ne); KW_oo = mk(no*no); KZ_eo = mk(ne*no)
            AZ_ee = mk(ne*ne); AZ_oo = mk(no*no)
            ZToZ = mk(ne*ne); ZToW = mk(ne*no)
        if keep_ang:
            W2_ee_k = mk(ne*ne); WZ_eo_k = mk(ne*no); Z2_oo_k = mk(no*no)
            We_all_k = [None] * ns; Zo_all_k = [None] * ns
            Ze_all_k = [None] * ns; Wo_all_k = [None] * ns

        ctx.prec = v.work_prec
        q_gal = {}; rho_mid_max = arb(0)
        for l in range(1, L + 1):
            for i, rho_i in v.secs[l]["rho_gal"].items():
                ai_lo = (v.D_gal_lo[i] + s1_a).lower()
                require(rho_i < ai_lo, f"rho_i >= ai_lo at l={l}, i={i}")
                rho_mid_max = max(rho_mid_max, (rho_i / ai_lo).upper())
                q_gal[(l, i)] = (rho_i * ai_lo / (ai_lo - rho_i)).upper()

        a1_lo, qe_max_sub, qo_max_sub = [], [], []
        l_tail_e = L2 + 1; l_tail_o = L2 + 2
        pi = arb.pi()
        y_sup_L = arb(2 * L + 1) / 4
        y_sup_LL2 = (arb(2 * L + 1) * arb(2 * L2 + 1)).sqrt() / 4

        def mat_to_tms(M: arb_mat, crem: arb) -> list[TM]:
            ents = (M * arb(1)).entries()
            nr = M.nrows(); out = []
            for r in range(nr):
                base = r * K_hi
                p = arb_poly(ents[base:base + Kf])
                tp = arb_poly(ents[base + Kf:base + K_hi])
                out.append(TM(p, Kf, (crem + abs(tp(_UNIT_BALL))).upper()))
            return out

        def wsum(base_tm: TM, qt: arb, A_f, iA, B_f, iB, n_all, ws) -> TM:
            p = base_tm.p * qt
            e = base_tm.err * qt
            a0 = iA * n_all; b0 = iB * n_all
            for idx in range(n_all):
                w = ws[idx]
                ta = A_f[a0 + idx]; tb = B_f[b0 + idx]
                p = p + (ta.p * tb.p) * w
                e += abs(w) * (ta.abs_poly_ub() * tb.err + tb.abs_poly_ub() * ta.err + ta.err * tb.err)
            return TM(p, 2 * Kf, e.upper()).trunc(Kf)

        old_cap = ctx.cap
        for s in range(ns):
            ctx.prec = ang_prec; ctx.cap = K_hi
            a_ser = v.D_sers[s] + s1_a
            b_ser = v.r_sers[s] * k_a
            MW, MZ, MW2, MWZ, MZ2, MKW, MKZ, MAZ = angular_moments_v2(a_ser, b_ser, v.r_sers[s], nmax, K_hi)
            mW = ser_list_to_mat(MW, K_hi); mZ = ser_list_to_mat(MZ, K_hi)
            mW2 = ser_list_to_mat(MW2, K_hi); mWZ = ser_list_to_mat(MWZ, K_hi)
            mZ2 = ser_list_to_mat(MZ2, K_hi)

            We_all_m = ang["T_e_alle"] * mW
            Zo_all_m = ang["T_o_alle"] * mZ
            Wo_all_m = ang["T_o_allo"] * mW
            W2_ee_m = ang["T_ee"] * mW2; Z2_ee_m = ang["T_ee"] * mZ2
            WZ_eo_m = ang["T_eo"] * mWZ
            Z2_oo_m = ang["T_oo"] * mZ2; W2_oo_m = ang["T_oo"] * mW2
            if need_2d:
                Ze_all_m = ang["T_e_allo"] * mZ
                mKW = ser_list_to_mat(MKW, K_hi); mKZ = ser_list_to_mat(MKZ, K_hi)
                mAZ = ser_list_to_mat(MAZ, K_hi)
                KW_ee_m = ang["T_ee"] * mKW; KW_oo_m = ang["T_oo"] * mKW
                KZ_eo_m = ang["T_eo"] * mKZ
                AZ_ee_m = ang["T_ee"] * mAZ; AZ_oo_m = ang["T_oo"] * mAZ

            ctx.prec = v.work_prec
            ac = (v.D_c[s] + s1_a).lower()
            bc = (k_a * v.cs[s]).lower()
            require(ac > 0 and bc > 0, f"Invalid ac/bc at s={s}")
            eta_a = (v.D_diff[s] / ac).upper()
            eta_b = (rho * v.ds[s] / v.cs[s]).upper()
            eta = (eta_a * eta_a + eta_b * eta_b).sqrt().upper()
            require(eta < 1, f"Cauchy disk failed at s={s}")
            inv_c = (arb(1) / (1 - eta)).upper()
            b1 = min((arb(1) / ac).upper(), (y_sup_LL2 * (2 / bc) * (bc / ac).asinh()).upper())
            b2 = min((arb(1) / (ac * ac)).upper(), (y_sup_L * pi / (ac * bc)).upper())
            crem1 = cauchy_rem(inv_c * b1, rho, K_hi)
            crem2 = cauchy_rem(inv_c * inv_c * b2, rho, K_hi)
            rmax_s = (v.cs[s] + rho * v.ds[s]).upper()
            crem_kw = (2 * rmax_s * crem2).upper()
            crem_kz = (2 * rmax_s * crem2).upper()  # |W^2 - Z^2| <= |W|^2 + |Z|^2 <= 2 inv_c^2 / (ac^2 + bc^2 mu^2)

            We_f = mat_to_tms(We_all_m, crem1)
            Zo_f = mat_to_tms(Zo_all_m, crem1)
            Wo_f = mat_to_tms(Wo_all_m, crem1)
            W2e_f = mat_to_tms(W2_ee_m, crem2); Z2e_f = mat_to_tms(Z2_ee_m, crem2)
            WZ_f = mat_to_tms(WZ_eo_m, crem2)
            Z2o_f = mat_to_tms(Z2_oo_m, crem2); W2o_f = mat_to_tms(W2_oo_m, crem2)
            if need_2d:
                Ze_f = mat_to_tms(Ze_all_m, crem1)
                KWe_f = mat_to_tms(KW_ee_m, crem_kw); KWo_f = mat_to_tms(KW_oo_m, crem_kw)
                KZe_f = mat_to_tms(KZ_eo_m, crem_kz)
                AZe_f = mat_to_tms(AZ_ee_m, crem1); AZo_f = mat_to_tms(AZ_oo_m, crem1)

            if keep_ang:
                We_all_k[s] = We_f; Zo_all_k[s] = Zo_f; Wo_all_k[s] = Wo_f
                if need_2d: Ze_all_k[s] = Ze_f

            for i in range(ne):
                for j in range(ne):
                    W_ee[i*ne+j][s] = We_f[i*n_alle+j]
                    if j >= i:
                        dw = W2e_f[i*ne+j].sub(Z2e_f[i*ne+j])
                        DW_ee[i*ne+j][s] = dw; DW_ee[j*ne+i][s] = dw
                        if need_2d:
                            KW_ee[i*ne+j][s] = KWe_f[i*ne+j]; KW_ee[j*ne+i][s] = KWe_f[i*ne+j]
                            AZ_ee[i*ne+j][s] = AZe_f[i*ne+j]; AZ_ee[j*ne+i][s] = AZe_f[i*ne+j]
                        if keep_ang:
                            W2_ee_k[i*ne+j][s] = W2e_f[i*ne+j]; W2_ee_k[j*ne+i][s] = W2e_f[i*ne+j]
                for j in range(no):
                    Z_eo[i*no+j][s] = Zo_f[j*n_alle+i]
                    DZ_eo[i*no+j][s] = WZ_f[i*no+j].scale(arb(2))
                    if need_2d: KZ_eo[i*no+j][s] = KZe_f[i*no+j]
                    if keep_ang: WZ_eo_k[i*no+j][s] = WZ_f[i*no+j]
            for i in range(no):
                for j in range(no):
                    W_oo[i*no+j][s] = Wo_f[i*n_allo+j]
                    if j >= i:
                        dw = W2o_f[i*no+j].sub(Z2o_f[i*no+j])
                        DW_oo[i*no+j][s] = dw; DW_oo[j*no+i][s] = dw
                        if need_2d:
                            KW_oo[i*no+j][s] = KWo_f[i*no+j]; KW_oo[j*no+i][s] = KWo_f[i*no+j]
                            AZ_oo[i*no+j][s] = AZo_f[i*no+j]; AZ_oo[j*no+i][s] = AZo_f[i*no+j]
                        if keep_ang:
                            Z2_oo_k[i*no+j][s] = Z2o_f[i*no+j]; Z2_oo_k[j*no+i][s] = Z2o_f[i*no+j]

            al = (v.D_lo[s] + s1_a).lower()
            a1_lo.append(al)
            def q_from_m(mv: arb) -> arb:
                nonlocal rho_mid_max
                require(mv < al, f"mv >= al at s={s}")
                rho_mid_max = max(rho_mid_max, (mv / al).upper())
                return (mv * al / (al - mv)).upper()

            qe_t = q_from_m(self._m_hi_cache[l_tail_e][s])
            qo_t = q_from_m(self._m_hi_cache[l_tail_o][s])
            gi = v.sub_to_gal[s]
            we = [arb(0)] * n_alle; qem = qe_t
            for idx, l in enumerate(ang["all_le"]):
                if l <= L:
                    ql = q_from_m(v.rho_inact[(l, s)]) if (l, s) in v.rho_inact else q_gal[(l, gi)]
                else:
                    ql = q_from_m(self._m_hi_cache[l][s])
                we[idx] = ql - qe_t; qem = max(qem, ql)
            wo = [arb(0)] * n_allo; qom = qo_t
            for idx, l in enumerate(ang["all_lo"]):
                if l <= L:
                    ql = q_from_m(v.rho_inact[(l, s)]) if (l, s) in v.rho_inact else q_gal[(l, gi)]
                else:
                    ql = q_from_m(self._m_hi_cache[l][s])
                wo[idx] = ql - qo_t; qom = max(qom, ql)
            qe_max_sub.append(qem); qo_max_sub.append(qom)

            for i in range(ne):
                for j in range(i, ne):
                    tm = wsum(W2e_f[i*ne+j], qe_t, We_f, i, We_f, j, n_alle, we)
                    WTeW[i*ne+j][s] = tm; WTeW[j*ne+i][s] = tm
                    if need_2d:
                        tmo = wsum(Z2e_f[i*ne+j], qo_t, Ze_f, i, Ze_f, j, n_allo, wo)
                        ZToZ[i*ne+j][s] = tmo; ZToZ[j*ne+i][s] = tmo
                for j in range(no):
                    WTeZ[i*no+j][s] = wsum(WZ_f[i*no+j], qe_t, We_f, i, Zo_f, j, n_alle, we)
                    if need_2d:
                        ZToW[i*no+j][s] = wsum(WZ_f[i*no+j], qo_t, Ze_f, i, Wo_f, j, n_allo, wo)
            for i in range(no):
                for j in range(i, no):
                    tm = wsum(Z2o_f[i*no+j], qe_t, Zo_f, i, Zo_f, j, n_alle, we)
                    ZTeZ[i*no+j][s] = tm; ZTeZ[j*no+i][s] = tm
                    tmo = wsum(W2o_f[i*no+j], qo_t, Wo_f, i, Wo_f, j, n_allo, wo)
                    WToW[i*no+j][s] = tmo; WToW[j*no+i][s] = tmo
        ctx.cap = old_cap
        ctx.prec = v.work_prec
        t_ang = time.process_time() - t0

        asm = v._assemble_full
        f1 = [(arb(1) / a).upper() for a in a1_lo]
        fr2 = [(arb(1) / (a * a)).upper() for a in a1_lo]
        q_max_sub = [max(qe, qo) for qe, qo in zip(qe_max_sub, qo_max_sub)]
        ff2m = [(q / (a ** 3)).upper() for q, a in zip(q_max_sub, a1_lo)]
        fk2m = [(q / a).upper() for q, a in zip(q_max_sub, a1_lo)]

        def add_e(pair, N): return pair[0] + arb_mat_eye(N, pair[1])
        if need_2d:
            re = v._assemble_sym_multi(le, off_e, Ne, W_ee, [None, f1, fr2, ff2m, fk2m])
            Wee, e_Wee = re[0]
            E1_ee = add_e(re[1], Ne); R2_ee = add_e(re[2], Ne)
            F2m_ee = add_e(re[3], Ne); F2km_ee = add_e(re[4], Ne)
            ro = v._assemble_sym_multi(lo, off_o, No, W_oo, [None, f1, fr2, ff2m, fk2m])
            Woo, e_Woo = ro[0]
            E1_oo = add_e(ro[1], No); R2_oo = add_e(ro[2], No)
            F2m_oo = add_e(ro[3], No); F2km_oo = add_e(ro[4], No)
        else:
            re = v._assemble_sym_multi(le, off_e, Ne, W_ee, [None, f1, fr2, ff2m])
            Wee, e_Wee = re[0]
            E1_ee = add_e(re[1], Ne); R2_ee = add_e(re[2], Ne); F2m_ee = add_e(re[3], Ne)
            ro = v._assemble_sym_multi(lo, off_o, No, W_oo, [None, f1, fr2, ff2m])
            Woo, e_Woo = ro[0]
            E1_oo = add_e(ro[1], No); R2_oo = add_e(ro[2], No); F2m_oo = add_e(ro[3], No)

        Zeo, e_Zeo = asm(le, lo, off_e, off_o, Ne, No, Z_eo, False)
        DWee, e_DWee = asm(le, le, off_e, off_e, Ne, Ne, DW_ee, True)
        DWoo, e_DWoo = asm(lo, lo, off_o, off_o, No, No, DW_oo, True)
        DZeo, e_DZeo = asm(le, lo, off_e, off_o, Ne, No, DZ_eo, False)
        WTeW_f, e_WTeW = asm(le, le, off_e, off_e, Ne, Ne, WTeW, True)
        WTeZ_f, e_WTeZ = asm(le, lo, off_e, off_o, Ne, No, WTeZ, False)
        ZTeZ_f, e_ZTeZ = asm(lo, lo, off_o, off_o, No, No, ZTeZ, True)
        WToW_f, e_WToW = asm(lo, lo, off_o, off_o, No, No, WToW, True)
        if need_2d:
            KWee, e_KWee = asm(le, le, off_e, off_e, Ne, Ne, KW_ee, True)
            KWoo, e_KWoo = asm(lo, lo, off_o, off_o, No, No, KW_oo, True)
            KZeo, e_KZeo = asm(le, lo, off_e, off_o, Ne, No, KZ_eo, False)
            AZ_ee = add_e(asm(le, le, off_e, off_e, Ne, Ne, AZ_ee, True), Ne)
            AZ_oo = add_e(asm(lo, lo, off_o, off_o, No, No, AZ_oo, True), No)
            ZToZ_f, e_ZToZ = asm(le, le, off_e, off_e, Ne, Ne, ZToZ, True)
            ZToW_f, e_ZToW = asm(le, lo, off_e, off_o, Ne, No, ZToW, False)
        t_asm = time.process_time() - t0 - t_ang

        P_We, e_PWe = v._compute_P_proj(le, Ne, le, off_e, Ne, lambda il, j, s: W_ee[il*ne+j][s], q_gal)
        P_Zo, e_PZo = v._compute_P_proj(le, Ne, lo, off_o, No, lambda il, j, s: Z_eo[il*no+j][s], q_gal)
        P_Wo, e_PWo = v._compute_P_proj(lo, No, lo, off_o, No, lambda il, j, s: W_oo[il*no+j][s], q_gal)
        n_PZo = arb_mat_op_ub(P_Zo); n_PWo = arb_mat_op_ub(P_Wo)
        G_PZo, eg_PZo = fast_gram(P_Zo)
        G_PWo, eg_PWo = fast_gram(P_Wo)
        ZTeZ_m = ZTeZ_f - G_PZo + arb_mat_eye(No, (e_ZTeZ + eg_PZo + 2*n_PZo*e_PZo + e_PZo*e_PZo).upper())
        WToW_m = WToW_f - G_PWo + arb_mat_eye(No, (e_WToW + eg_PWo + 2*n_PWo*e_PWo + e_PWo*e_PWo).upper())

        gam_e, ggt_e, scr_e, _ = self._small_r_gamma_v2(le, L + 1, k_a, s1_a, False)
        gam_o, ggt_o, _, scr_mp_o = self._small_r_gamma_v2(lo, L + 2, k_a, s1_a, True)
        rho_max = max(rho_mid_max, gam_e, gam_o, vw["eps_inf_e"], vw["eps_inf_o"])
        require(rho_max < 1, f"rho_max={float(rho_max)} >= 1")

        a_rc = (D_arb(v.rc) + s1_a).lower()
        w0_k = (pi / k_a).upper(); z0_k = (2 / k_a).upper()
        if s1_a > 0:
            w0_s = (2 * v.r1 / s1_a).upper()
            w0_fac = min(w0_k, w0_s)
            use_k_z0 = bool(z0_k < w0_s)
        else:
            w0_s = None; w0_fac = w0_k; use_k_z0 = True
        E0_ee = vw["P0_e"] * w0_fac + vw["Pinf_e"] * (arb(1) / a_rc).upper()
        if use_k_z0:
            require(z0_k <= w0_fac, "z0_k > w0_fac")
            E0_oo = vw["P0_o"] * w0_fac + vw["P0_o_div"] * z0_k + vw["Pinf_o"] * (arb(1) / a_rc).upper()
        else:
            require(w0_s is not None and w0_s <= w0_fac, "w0_s > w0_fac")
            E0_oo = vw["P0_o"] * w0_fac + vw["Pinf_o"] * (arb(1) / a_rc).upper()
        qi_e = (vw["eps_inf_e"] / ((1 - vw["eps_inf_e"]) * a_rc)).upper()
        qi_o = (vw["eps_inf_o"] / ((1 - vw["eps_inf_o"]) * a_rc)).upper()
        F0e_ee = vw["P0_e"] * (w0_fac * gam_e / (1 - gam_e)).upper() + vw["Pinf_e"] * qi_e
        F0o_oo = vw["P0_o"] * (w0_fac * gam_o / (1 - gam_o)).upper() + vw["Pinf_o"] * qi_o
        F0e_oo = (vw["P0_o_div"] * (v.r1 * scr_e / (k_a * k_a * (1 - gam_e))).upper()
                  + vw["P0_o"] * (ggt_e * w0_fac / (1 - gam_e)).upper() + vw["Pinf_o"] * qi_e)
        # Outer |R|^2 bound: on (0, r_1), min(pi/(c_D k_1) * P0_r3, w0_fac/s1 * P0)
        cD = (arb(19) / 120) * v.nu0
        r2_0_k = (pi / (cD * k_a)).upper()
        if s1_a > 0 and (w0_fac / s1_a) < (r2_0_k / (v.r1 * v.r1)):
            R2out_ee = vw["P0_e"] * (w0_fac / s1_a).upper() + vw["Pinf_e"] * (arb(1) / (a_rc * a_rc)).upper()
            R2out_oo = vw["P0_o"] * (w0_fac / s1_a).upper() + vw["Pinf_o"] * (arb(1) / (a_rc * a_rc)).upper()
        else:
            R2out_ee = vw["P0_r3_e"] * r2_0_k + vw["Pinf_e"] * (arb(1) / (a_rc * a_rc)).upper()
            R2out_oo = vw["P0_r3_o"] * r2_0_k + vw["Pinf_o"] * (arb(1) / (a_rc * a_rc)).upper()

        Ho1 = vw["Go"] - Woo
        Ho1_f = arb_mat_to_np(Ho1); Ho1_f = 0.5 * (Ho1_f + Ho1_f.T)
        Z_f = arb_mat_to_np(Zeo)
        Xz, eX, X = np_to_dyadic_fmpz(np.linalg.solve(Ho1_f, Z_f.T), bits=49)
        XTz = Xz.transpose(); XT = X.transpose()
        XTX = arb_mat(XTz * Xz) * pow2_arb(-2 * eX)
        _, x2_ub = certify_sym_eigs(XTX)
        X_norm = max(x2_ub, arb(0)).sqrt().upper()
        def xcong(M): return fast_cong(Xz, XTz, eX, X_norm, M)
        def xcong_up(M):
            C, eC = fast_cong(Xz, XTz, eX, X_norm, M)
            return C + arb_mat_eye(Ne, eC)
        def xmul(M): return fast_mul_right(M, Xz, eX, X_norm)

        Ho1X, e_Ho1X = xmul(Ho1)
        r_X = (arb_mat_op_ub(Zeo.transpose() - Ho1X) + e_Ho1X + e_Zeo + e_Woo * X_norm).upper()

        ZX, e_ZX = xmul(Zeo); XHX, e_XHX = xcong(Ho1)
        A0_raw = Wee - ZX - ZX.transpose() + XHX
        e_A0 = (e_Wee + 2 * (e_Zeo * X_norm + e_ZX) + e_Woo * X_norm * X_norm + e_XHX).upper()
        DZX, e_DZX = xmul(DZeo); XDWX, e_XDWX = xcong(DWoo)
        A1 = -DWee + DZX + DZX.transpose() + XDWX
        e_A1 = (e_DWee + 2 * (e_DZeo * X_norm + e_DZX) + e_DWoo * X_norm * X_norm + e_XDWX).upper()

        PZoX, e_PZoX = xmul(P_Zo)
        P_v = P_We - PZoX
        e_Pv = (e_PWe + e_PZo * X_norm + e_PZoX).upper()
        n_Pv = arb_mat_op_ub(P_v)
        G_Pv, eg_Pv = fast_gram(P_v)
        WTZX, e_WTZX = xmul(WTeZ_f); XZTZX, e_XZTZX = xcong(ZTeZ_f)
        e_Tv1 = (e_WTeW + 2*(e_WTeZ*X_norm + e_WTZX) + e_ZTeZ*X_norm*X_norm + e_XZTZX
                 + eg_Pv + 2*n_Pv*e_Pv + e_Pv*e_Pv).upper()
        T_v1 = WTeW_f - WTZX - WTZX.transpose() + XZTZX - G_Pv + arb_mat_eye(Ne, e_Tv1)

        pt = {
            "vw": vw, "k": k_a, "s1": s1_a, "gam_e": gam_e, "gam_o": gam_o, "rho_max": rho_max,
            "Wee": Wee, "e_Wee": e_Wee, "Woo": Woo, "e_Woo": e_Woo,
            "Ho1": Ho1, "WToW": WToW_m, "ZTeZ": ZTeZ_m,
            "DWee": DWee, "e_DWee": e_DWee, "DWoo": DWoo, "e_DWoo": e_DWoo, "DZeo": DZeo, "e_DZeo": e_DZeo,
            "A0": A0_raw, "e_A0": e_A0, "A1": A1, "e_A1": e_A1, "T_v1": T_v1, "e_Tv1": e_Tv1,
            "X": X, "XT": XT, "Xz": Xz, "XTz": XTz, "eX": eX, "X_norm": X_norm, "r_X": r_X,
            "E0_ee": E0_ee, "E0_oo": E0_oo, "XE0X": xcong_up(E0_oo),
            "E1_ee": E1_ee, "E1_oo": E1_oo, "XE1X": xcong_up(E1_oo),
            "R2_ee": R2_ee, "R2_oo": R2_oo, "XR2X": xcong_up(R2_oo),
            "F0e_ee": F0e_ee, "F0e_oo": F0e_oo, "XF0eX": xcong_up(F0e_oo),
            "F2m_ee": F2m_ee, "F2m_oo": F2m_oo, "XF2mX": xcong_up(F2m_oo),
            "F0o_oo": F0o_oo,
            "R2out_ee": R2out_ee, "R2out_oo": R2out_oo,
            "q_gal": q_gal, "a1_lo": a1_lo, "q_max_sub": q_max_sub,
        }
        if need_2d:
            P_Ze, e_PZe = v._compute_P_proj(lo, No, le, off_e, Ne, lambda il, j, s: Z_eo[j*no+il][s], q_gal)
            PWoX, e_PWoX = xmul(P_Wo)
            P_w = P_Ze + PWoX
            e_Pw = (e_PZe + e_PWo * X_norm + e_PWoX).upper()
            n_Pw = arb_mat_op_ub(P_w)
            G_Pw, eg_Pw = fast_gram(P_w)
            ZTWX, e_ZTWX = xmul(ZToW_f); XWTWX, e_XWTWX = xcong(WToW_f)
            e_Tw1 = (e_ZToZ + 2*(e_ZToW*X_norm + e_ZTWX) + e_WToW*X_norm*X_norm + e_XWTWX
                     + eg_Pw + 2*n_Pw*e_Pw + e_Pw*e_Pw).upper()
            T_w1 = ZToZ_f + ZTWX + ZTWX.transpose() + XWTWX - G_Pw + arb_mat_eye(Ne, e_Tw1)
            KZX, e_KZX = xmul(KZeo); XKWX, e_XKWX = xcong(KWoo)
            Ak = -KWee - KZX - KZX.transpose() + XKWX
            e_Ak = (e_KWee + 2*(e_KZeo*X_norm + e_KZX) + e_KWoo*X_norm*X_norm + e_XKWX).upper()
            F0o_ee = (vw["P0_e"] * ((4 * v.r1 * scr_mp_o / (k_a * k_a) + ggt_o * w0_fac) / (1 - gam_o)).upper()
                      + vw["Pinf_e"] * qi_o)
            # Eigendecomposition of G_e - A0_raw for c_0, Q_perp, and exact preconditioner S_inv
            S_base = vw["Ge"] - A0_raw
            Sf = arb_mat_to_np(S_base); Sf = 0.5 * (Sf + Sf.T)
            evf, Qf = np.linalg.eigh(Sf)
            Qfz, eQf, Qfull = np_to_dyadic_fmpz(Qf, bits=49)
            qf_glo, qf_ghi = arb_mat_gershgorin(arb_mat(Qfz.transpose() * Qfz) * pow2_arb(-2 * eQf))
            require(qf_glo > 0, "Qfull not invertible")
            c0 = arb_mat(Ne, 1, [Qfull[i, 0] for i in range(Ne)])
            Qp_ents = []
            for i in range(Ne):
                for j in range(1, Ne):
                    Qp_ents.append(Qfz[i, j])
            Qpz = fmpz_mat(Ne, Ne - 1, Qp_ents)
            QpTz = Qpz.transpose()
            Qp = arb_mat(Qpz) * pow2_arb(-eQf)
            QpT = Qp.transpose()
            qp_glo, qp_ghi = qf_glo, qf_ghi  # principal submatrix of Qfull^T Qfull
            # Exact diagonal D_inv (positive) and S_inv = Qp D_inv Qp^T
            di_f = np.array([1.0 / max(float(ev), 1e-3) for ev in evf[1:]], dtype=np.float64)
            di_a = [arb(float(x)) for x in di_f]
            D_mat = arb_mat(Ne - 1, Ne - 1)
            for j, x in enumerate(di_a):
                require(x.is_finite() and x.is_exact() and x > 0, "bad D_inv")
                D_mat[j, j] = arb(1) / x
            M1, e_M1 = fast_cong(Qpz, QpTz, eQf, qp_ghi.sqrt().upper(), S_base)
            r_D = (arb_mat_op_ub(D_mat - M1) + e_M1).upper()
            # Build exact S_inv = Qp * diag(di_a) * Qp^T via fmpz_mat:
            # S_inv_approx = 2^{-eS} Sz with ||S_inv - S_inv_approx||_2 <= e_Sinv
            Di_mat = arb_mat(Ne - 1, Ne - 1)
            for j, x in enumerate(di_a):
                Di_mat[j, j] = x
            Sinv_a, e_Sinv0 = fast_cong(QpTz, Qpz, eQf, qp_ghi.sqrt().upper(), Di_mat)
            Sinv_z, e_Sz, d_Sz, _ = quantize_fmpz_sym(Sinv_a, bits=49)
            require(Sinv_z is not None, "Sinv_z is zero")
            e_Sinv = (e_Sinv0 + d_Sz).upper()
            Sinv_norm = (max(di_a) * qp_ghi).upper()
            y0 = X * c0
            pt.update({
                "Ak": Ak, "e_Ak": e_Ak, "T_w1": T_w1, "e_Tw1": e_Tw1,
                "AZ_ee": AZ_ee, "AZ_oo": AZ_oo, "XAZX": xcong_up(AZ_oo),
                "F2km_ee": F2km_ee, "F2km_oo": F2km_oo, "XF2kmX": xcong_up(F2km_oo),
                "F0o_ee": F0o_ee, "XF0oX": xcong_up(F0o_oo),
                "c0": c0, "y0": y0, "Qp": Qp, "QpT": QpT, "qp_z": (Qpz, QpTz, eQf),
                "qp_glo": qp_glo, "qp_ghi": qp_ghi,
                "r_D": r_D, "Sinv_z": Sinv_z, "e_Sz": e_Sz, "e_Sinv": e_Sinv, "Sinv_norm": Sinv_norm,
                "s1_float": float(evf[0]), "s2_float": float(evf[1]),
                "P_v": P_v, "e_Pv": e_Pv, "P_w": P_w, "e_Pw": e_Pw,
                "Zeo": Zeo, "KWoo": KWoo, "KZeo": KZeo,
            })
        if keep_ang:
            pt["ang_k"] = {
                "W2_ee": W2_ee_k, "WZ_eo": WZ_eo_k, "Z2_oo": Z2_oo_k,
                "We_all": We_all_k, "Zo_all": Zo_all_k,
                "Ze_all": Ze_all_k, "Wo_all": Wo_all_k,
                "W_ee": W_ee, "W_oo": W_oo, "Z_eo": Z_eo,
            }
        pt["cpu"] = (t_ang, t_asm, time.process_time() - t0 - t_ang - t_asm)
        return pt

    def _box_common(self, pt: dict, ds: arb, dk: arb, tau: arb, tau_o: arb,
                    sharp_ds: bool = True):
        """Compute common rigorous 2D-box bounds on [k1, k1+dk] x [s1, s1+ds].
        When sharp_ds=True and pt has 'ang_k' and ds > 0, uses the sharper
        |z| >= a_1 + t bounds: |R - R_1|^2 <= max(ds/(a_1+ds), r_k)^2 W_1/a_1
        and t^2 / (|z_1|^2 |z|) <= ds^2 / (a_1 (a_1 + ds)) W_1."""
        ctx.prec = self.ver.work_prec
        vw = pt["vw"]; Ne = vw["Ne"]; No = vw["No"]
        require(ds.is_finite() and dk.is_finite() and ds >= 0 and dk >= 0, "bad ds/dk")
        k1 = pt["k"]
        rk = (dk / k1).upper() if not dk.is_zero() else arb(0)
        require(rk.is_finite(), "non-finite rk")
        ds2 = (ds * ds).upper(); rk2 = (rk * rk).upper()

        E_ee = pt["E0_ee"] + pt["E1_ee"] * ds + pt["AZ_ee"] * rk
        E_oo = pt["E0_oo"] + pt["E1_oo"] * ds + pt["AZ_oo"] * rk
        XEX = pt["XE0X"] + pt["XE1X"] * ds + pt["XAZX"] * rk

        if sharp_ds and (not ds.is_zero()) and ("ang_k" in pt):
            sc_cache = pt.setdefault("_sharp_cache", {})
            skey = (str(ds), str(dk))
            if skey in sc_cache and sc_cache[skey][0] == ds and sc_cache[skey][1] == dk:
                _, _, R2s_ee, R2s_oo, XR2sX, F2m_ee, F2m_oo, XF2mX = sc_cache[skey]
            else:
                v = self.ver; ak = pt["ang_k"]
                a1_lo = pt["a1_lo"]; q_max_sub = pt["q_max_sub"]
                sc_r2 = []; sc_f2 = []
                for a, q in zip(a1_lo, q_max_sub):
                    ap = (a + ds).lower()
                    require(ap > 0, "nonpositive a + ds")
                    es = (ds / ap).upper()
                    require(es.is_finite(), "non-finite sharp es")
                    et = max(es, rk)
                    sc_r2.append((ds2 / (a * ap)).upper())
                    sc_f2.append((q * et * et / a).upper())
                re = v._assemble_sym_multi(vw["le"], vw["off_e"], Ne, ak["W_ee"], [sc_r2, sc_f2])
                ro = v._assemble_sym_multi(vw["lo"], vw["off_o"], No, ak["W_oo"], [sc_r2, sc_f2])
                R2s_ee = re[0][0] + arb_mat_eye(Ne, re[0][1])
                F2m_ee = re[1][0] + arb_mat_eye(Ne, re[1][1])
                R2s_oo = ro[0][0] + arb_mat_eye(No, ro[0][1])
                F2m_oo = ro[1][0] + arb_mat_eye(No, ro[1][1])
                Cr, eCr = fast_cong(pt["Xz"], pt["XTz"], pt["eX"], pt["X_norm"], R2s_oo)
                Cf, eCf = fast_cong(pt["Xz"], pt["XTz"], pt["eX"], pt["X_norm"], F2m_oo)
                XR2sX = Cr + arb_mat_eye(Ne, eCr)
                XF2mX = Cf + arb_mat_eye(Ne, eCf)
                if ds.is_exact() and dk.is_exact():
                    sc_cache[skey] = (ds, dk, R2s_ee, R2s_oo, XR2sX, F2m_ee, F2m_oo, XF2mX)
            D2_ee = pt["E0_ee"] + R2s_ee + pt["AZ_ee"] * rk2
            D2_oo = pt["E0_oo"] + R2s_oo + pt["AZ_oo"] * rk2
            XD2X = pt["XE0X"] + XR2sX + pt["XAZX"] * rk2
        else:
            D2_ee = pt["E0_ee"] + pt["R2_ee"] * ds2 + pt["AZ_ee"] * rk2
            D2_oo = pt["E0_oo"] + pt["R2_oo"] * ds2 + pt["AZ_oo"] * rk2
            XD2X = pt["XE0X"] + pt["XR2X"] * ds2 + pt["XAZX"] * rk2

            F2m_ee = pt["F2m_ee"] * ds2 + pt["F2km_ee"] * rk2
            F2m_oo = pt["F2m_oo"] * ds2 + pt["F2km_oo"] * rk2
            XF2mX = pt["XF2mX"] * ds2 + pt["XF2kmX"] * rk2

        WToW_up = pt["WToW"] * 2 + F2m_oo * 2 + pt["F0o_oo"]
        Ho_check = pt["Ho1"] - E_oo - WToW_up - arb_mat_eye(No, pt["e_Woo"])
        ho_lo, _ = certify_sym_eigs(Ho_check)
        if not (ho_lo > 0):
            return None, f"ho_lo={float(ho_lo):.4f}"

        e_aff = (pt["e_A0"] + ds * pt["e_A1"] + dk * pt["e_Ak"]).upper()
        R2_mat = D2_ee * 2 + XD2X * 2 + arb_mat_eye(Ne, e_aff)

        S_mid = pt["ZTeZ"] * 2 + F2m_oo * 2
        ZTeZ_up = S_mid + pt["F0e_oo"]

        def lmax(M):
            _, u = certify_sym_eigs(M)
            return max(u, arb(0))

        eoo_ub = lmax(E_oo); eee_ub = lmax(E_ee)
        ev_ub = lmax(E_ee + XEX)
        smid_ub = lmax(S_mid); sout_ub = lmax(pt["F0e_oo"])
        wtow_ub = lmax(WToW_up); ztez_ub = lmax(ZTeZ_up)

        # 3-weight Cauchy-Schwarz: 1/a1 + 1/a2 + 1/a3 = 1 with dv_{12} = (R - R_1)_e (U_e - i U_o X)
        require(tau > 0, "tau must be > 0")
        fac1 = (1 + tau).upper()
        fac2 = (arb(4) / 3 * (1 + 1 / tau)).upper()
        fac3 = (arb(4) * (1 + 1 / tau)).upper()
        s_comb = (fac3 * smid_ub + 3 * sout_ub) * 3 / (ho_lo * ho_lo)
        dv3_mat = (E_ee + XEX) * (s_comb * eoo_ub).upper() + arb_mat_eye(Ne, (s_comb * pt["r_X"] ** 2).upper())
        T_up = (pt["T_v1"] * fac1 + (F2m_ee + XF2mX) * fac2
                + (pt["F0e_ee"] + pt["XF0eX"]) * 3 + dv3_mat)
        S0_lo = vw["Ge"] - pt["A0"] - R2_mat - T_up

        # Cache exact d=0 operator norms and S_inv T_0 S_inv for preconditioned u bound
        if "_t1_cache" not in pt:
            T1 = pt["T_v1"] + pt["T_w1"]
            F0v = pt["F0e_ee"] + pt["XF0eX"] + pt["F0o_ee"] + pt["XF0oX"]
            T0 = T1 + F0v * 2
            t0_lo, t0_hi = certify_sym_eigs(T0)
            t0_ub = max((-t0_lo).upper(), t0_hi.upper())
            t1_ub = lmax(T1)
            Sz = pt["Sinv_z"]; eSz = pt["e_Sz"]; eS = pt["e_Sinv"]; Sn = pt["Sinv_norm"]
            STS, e_sts0 = fast_cong(Sz, Sz, eSz, (Sn + eS).upper(), T0)
            STS_up = STS + arb_mat_eye(Ne, (e_sts0 + (2 * Sn * eS + eS * eS) * t0_ub).upper())
            sig_u = lmax(STS_up).sqrt().upper()
            c0_ = pt["c0"]
            def c0_pair(Me, XMoX):
                return (quad_form_ub(c0_, Me).sqrt() + quad_form_ub(c0_, XMoX).sqrt()).upper()
            pt["_t1_cache"] = {
                "tvw1": t1_ub, "t0": t0_ub,
                "tv1": lmax(pt["T_v1"]),
                "tw1": lmax(pt["T_w1"]),
                "wzo1": lmax(pt["WToW"] + pt["ZTeZ"]),
                "f0v": lmax(F0v),
                "f0o": lmax(pt["F0o_oo"] + pt["F0e_oo"]),
                "e0e_s": lmax(pt["E0_ee"]).sqrt().upper(),
                "e0o_s": lmax(pt["E0_oo"]).sqrt().upper(),
                "e1e_s": lmax(pt["E1_ee"]).sqrt().upper(),
                "e1o_s": lmax(pt["E1_oo"]).sqrt().upper(),
                "aze_s": lmax(pt["AZ_ee"]).sqrt().upper(),
                "azo_s": lmax(pt["AZ_oo"]).sqrt().upper(),
                "r2e_s": lmax(pt["R2_ee"]).sqrt().upper(),
                "r2o_s": lmax(pt["R2_oo"]).sqrt().upper(),
                "c0_e0": c0_pair(pt["E0_ee"], pt["XE0X"]),
                "c0_e1": c0_pair(pt["E1_ee"], pt["XE1X"]),
                "c0_az": c0_pair(pt["AZ_ee"], pt["XAZX"]),
                "c0_r2": c0_pair(pt["R2_ee"], pt["XR2X"]),
                "STS_up": STS_up,
                "sig_u": sig_u,
                "c0_tv1": quad_form_ub(c0_, pt["T_v1"]),
                "c0_tw1": quad_form_ub(c0_, pt["T_w1"]),
                "c0_f0e": c0_pair(pt["F0e_ee"], pt["XF0eX"]),
                "c0_f0o": c0_pair(pt["F0o_ee"], pt["XF0oX"]),
            }
        tc = pt["_t1_cache"]
        # Triangle-inequality ||T^{1/2} R (U_e u - i U_o X u)|| <= tvw_s * ||u||
        # On mid: q_e |df_e|^2 + q_o |df_o|^2 <= q_max (|df_e|^2 + |df_o|^2) = q_max |R - R_1|^2 (|g_e|^2 + |g_o|^2).
        has_d = (not ds.is_zero()) or (not dk.is_zero())
        f2v_ub = lmax(F2m_ee + XF2mX) if has_d else arb(0)
        f2o_ub = lmax(F2m_oo) if has_d else arb(0)
        tvw_mid_s = (tc["tvw1"].sqrt() + f2v_ub.sqrt()).upper()
        tvw_s = (tvw_mid_s * tvw_mid_s + 2 * tc["f0v"]).sqrt().upper()
        ro_mid_s = (tc["wzo1"].sqrt() + f2o_ub.sqrt()).upper()
        ro_s = (ro_mid_s * ro_mid_s + tc["f0o"]).sqrt().upper()

        c0 = pt["c0"]; y0 = pt["y0"]
        c0_n = col_norm_ub(c0)
        # Split (E0, ds*E1, rk*AZ) separately so outer E0_oo does not multiply mid c0_E1/c0_AZ
        res_y0 = (tc["e0o_s"] * tc["c0_e0"]
                  + ds * tc["e1o_s"] * tc["c0_e1"]
                  + rk * tc["azo_s"] * tc["c0_az"]
                  + pt["r_X"] * c0_n).upper()
        c0_f2m_s = (quad_form_ub(c0, F2m_ee) + quad_form_ub(c0, XF2mX)).sqrt()
        c0_tv_mid = (tc["c0_tv1"].sqrt() + c0_f2m_s).upper()
        c0_tw_mid = (tc["c0_tw1"].sqrt() + c0_f2m_s).upper()
        c0_Tv = (c0_tv_mid * c0_tv_mid + tc["c0_f0e"] * tc["c0_f0e"]).upper()
        c0_Tw = (c0_tw_mid * c0_tw_mid + tc["c0_f0o"] * tc["c0_f0o"]).upper()
        # S_hi scalar upper bound on c_0^T S(k1+kap, s1+t) c_0:
        #   s_hi_0 - t * (c0^T A1 c0) - kap * (c0^T Ak c0)
        dy_num = (res_y0 + (wtow_ub * c0_Tw).sqrt()).upper()
        s_hi_0 = (quad_form(c0, vw["Ge"] - pt["A0"] + R2_mat) + c0_Tw + dy_num * dy_num / ho_lo).upper()
        c0_A1 = quad_form(c0, pt["A1"])
        c0_Ak = quad_form(c0, pt["Ak"])

        return {
            "ds": ds, "dk": dk, "rk": rk, "ho_lo": ho_lo,
            "E_ee": E_ee, "E_oo": E_oo, "XEX": XEX,
            "D2_ee": D2_ee, "D2_oo": D2_oo, "XD2X": XD2X, "e_aff": e_aff,
            "S0_lo": S0_lo, "s_hi_0": s_hi_0, "c0_A1": c0_A1, "c0_Ak": c0_Ak,
            "eoo_ub": eoo_ub, "eee_ub": eee_ub, "ev_ub": ev_ub,
            "wtow_ub": wtow_ub, "ztez_ub": ztez_ub,
            "tvw_s": tvw_s, "ro_s": ro_s, "f2v_ub": f2v_ub,
            "tv1_ub": tc["tv1"], "tw1_ub": tc["tw1"],
            "f0v_ub": tc["f0v"], "f0o_ub": tc["f0o"],
            "c0_Tv": c0_Tv, "c0_Tw": c0_Tw, "res_y0": res_y0, "c0_n": c0_n,
        }, "ok"

    def _bound_eig_err(self, pt: dict, bx: dict, gam2: arb, corners: list[tuple[arb, arb]],
                       f0_T_override: arb | None = None,
                       sv_res: tuple[arb, arb, arb] | None = None):
        """Solve the exact 2x2 contraction for (||u||, ||w_o||, ||h_perp||) at any zero
        (k1+kap, s1+t) in conv(corners) subset [0, dk] x [0, ds], normalized as c_e = c_0' + u, u in V_1,
        c_o = -y_0' - X u + w_o. When sv_res = (res_y0_j, sn_c0_j, f0_T_j) is supplied,
        uses those bounds directly for the sub-box pair (c_0', y_0') (without mixing with
        the macro-box (c_0, y_0) bounds). Also returns u = u_main + u_rem (u_main = S_inv r_0)."""
        require(gam2.is_finite() and gam2 > 0, "gam2 must be > 0")
        c0 = pt["c0"]; QpT = pt["QpT"]; tc = pt["_t1_cache"]
        ho_lo = bx["ho_lo"]; Xn = pt["X_norm"]
        tvw_s = bx["tvw_s"]; ro_h = bx["ro_s"]
        ds = bx["ds"]; rk = bx["rk"]
        ds2 = (ds * ds).upper(); rk2 = (rk * rk).upper()

        # ||Z^T - H_o X||_2 and ||y||_2 (split across E0, ds*E1, rk*AZ)
        res_X = (tc["e0o_s"] * tc["e0e_s"]
                 + ds * tc["e1o_s"] * tc["e1e_s"]
                 + rk * tc["azo_s"] * tc["aze_s"]
                 + bx["eoo_ub"] * Xn + pt["r_X"]).upper()
        y_norm = (res_X / ho_lo).upper()

        if sv_res is not None:
            res_y0_j, sn_c0, f0_T = sv_res
            require(res_y0_j.is_finite() and sn_c0.is_finite() and f0_T.is_finite(), "non-finite sv_res")
            yc0_norm = (res_y0_j / ho_lo).upper()
        else:
            yc0_norm = (bx["res_y0"] / ho_lo).upper()
            # ||Q_p^T S_N c_0|| / sqrt(qp_glo)
            v0 = QpT * ((pt["vw"]["Ge"] - pt["A0"]) * c0)
            v1 = QpT * (pt["A1"] * c0)
            vk = QpT * (pt["Ak"] * c0)
            aff_ub = max(col_norm_ub(v0 - v1 * t - vk * kap) for (t, kap) in corners)
            aff_ub = (aff_ub / pt["qp_glo"].sqrt()).upper()
            # ||(A - A_aff) c_0||_2 (split across E0, ds^2*R2, rk^2*AZ)
            rem_A = ((tc["e0e_s"] + Xn * tc["e0o_s"]) * tc["c0_e0"]
                     + ds2 * (tc["r2e_s"] + Xn * tc["r2o_s"]) * tc["c0_r2"]
                     + rk2 * (tc["aze_s"] + Xn * tc["azo_s"]) * tc["c0_az"]
                     + bx["e_aff"] * bx["c0_n"]).upper()
            # ||(Z^T - H_o X)^T H_o^{-1} (Z^T c_0 - H_o y_0)||_2
            rem_schur = (y_norm * bx["res_y0"]).upper()
            sn_c0 = (aff_ub + rem_A + rem_schur).upper()
            f0_T = (bx["c0_Tv"] + bx["c0_Tw"]).sqrt().upper()
            if f0_T_override is not None:
                f0_T = min(f0_T, f0_T_override)

        # Direct and S_inv-preconditioned bounds on u = u_main + u_rem (u_main = S_inv r_0)
        re_h = (tvw_s + y_norm * ro_h).upper()
        ah_dir = (re_h / gam2).upper()
        sig_u = tc["sig_u"]
        delta_S = (2 * bx["ev_ub"] + pt["e_A0"] + res_X * res_X / ho_lo).upper()
        ah_rem = ((bx["f2v_ub"].sqrt() + y_norm * ro_h + (pt["r_D"] / pt["qp_glo"] + delta_S) * sig_u) / gam2).upper()
        ah = min(ah_dir, (sig_u + ah_rem).upper())

        a0 = (sn_c0 / gam2).upper()
        b0 = yc0_norm
        bu = y_norm
        bh = (ro_h / ho_lo).upper()

        inv_r = (arb(1) / (1 - pt["rho_max"])).sqrt().upper()
        cu = (inv_r * tvw_s).upper()
        cw = (inv_r * ro_h).upper()
        ch0 = (inv_r * f0_T).upper()

        rhs = (ch0 + cu * a0 + cw * (b0 + bu * a0)).upper()
        kap_h = (cu * ah + cw * (bu * ah + bh)).upper()
        if not (kap_h < 1):
            return None, f"kap_h={float(kap_h):.4f} >= 1 (tvw_s={float(tvw_s):.4f}, ro_h={float(ro_h):.4f}, f0v={float(bx['f0v_ub']):.4e})"
        hp = (rhs / (1 - kap_h)).upper()
        u_ub = (a0 + ah * hp).upper()
        u_rem = (a0 + ah_rem * hp).upper()
        wo_ub = (b0 + bu * u_ub + bh * hp).upper()
        return {
            "hp": hp, "u": u_ub, "u_rem": u_rem, "sig_u": sig_u, "delta_S": delta_S,
            "wo": wo_ub, "kap_h": kap_h,
            "tv_ub": bx["tv1_ub"], "tw_ub": bx["tw1_ub"], "tvw_s": tvw_s,
            "f0v_ub": bx["f0v_ub"], "f0_T": f0_T, "sn_c0": sn_c0,
            "y_norm": y_norm, "yc0": yc0_norm, "ro_h": ro_h,
        }, "ok"

    def _check_dlam_simple(self, pt: dict, bx: dict, ee: dict) -> tuple[arb, dict]:
        """Rigorous lower bound on ||f_e||^2 - ||f_o||^2 at any zero in the box (for s1 > 0)."""
        s1 = pt["s1"]
        require(s1 > 0, "simple dlam requires s1 > 0")
        c0 = pt["c0"]; y0 = pt["y0"]; ds = bx["ds"]; rk = bx["rk"]
        # 1. ||f_{0,e}||^2 - ||f_{0,o}||^2
        d0_mid = (-bx["c0_A1"]).lower() - (pt["e_A1"] * bx["c0_n"] ** 2).upper()
        c0_R2 = quad_form_ub(c0, pt["R2_ee"]) + quad_form_ub(c0, pt["XR2X"])
        c0_E1 = quad_form_ub(c0, pt["E1_ee"]) + quad_form_ub(c0, pt["XE1X"])
        c0_out = quad_form_ub(c0, pt["R2out_ee"]) + quad_form_ub(y0, pt["R2out_oo"])
        d0_err = (2 * ds * c0_R2 + 2 * rk * c0_E1 + c0_out).upper()
        d0_lb = (d0_mid - d0_err).lower()

        # 2. ||f_0|| and ||df|| (using |R|^2 <= |R_1|^2 = W_1/a_1 on mid, R2out on out)
        f0_n = (c0_E1 + c0_out).sqrt().upper()
        _, e1v = certify_sym_eigs(pt["E1_ee"] + pt["XE1X"] + pt["R2out_ee"] + pt["XT"] * pt["R2out_oo"] * pt["X"])
        _, e1o = certify_sym_eigs(pt["E1_oo"] + pt["R2out_oo"])
        e1v_s = max(e1v, arb(0)).sqrt().upper()
        e1o_s = max(e1o, arb(0)).sqrt().upper()
        df_lo = (e1v_s * ee["u"] + e1o_s * ee["wo"]).upper()
        df_p = ((pt["rho_max"] / s1).sqrt() * ee["hp"]).upper()
        df_n = (df_lo + df_p).upper()

        # Sharp cross term for u and w_o via R_1^2 g_0 + (R^2 - R_1^2) g_0:
        #   2 Re int R^2 g_0 (U_e u - i U_o X u + i U_o w_o)
        #   At R_1: 2 <(-A1) c0, u> - 2 <U_o^* (DW g_{0,o} - DZ g_{0,e}), w_o>
        a1_c0_n = (col_norm_ub(pt["A1"] * c0) + pt["e_A1"] * bx["c0_n"]).upper()
        wo_vec = pt["DWoo"] * (-y0) - pt["DZeo"].transpose() * c0
        wo_c0_n = (col_norm_ub(wo_vec) + pt["e_DWoo"] * col_norm_ub(y0) + pt["e_DZeo"] * bx["c0_n"]).upper()
        # By CS: |R^2 - R_1^2| <= 2 (ds/a1 + rk) |R_1|^2, so
        # By CS: |int (R^2 - R_1^2) g_0 dg_lo| <= 2 * sqrt(int (ds/a1 + rk)^2 |R_1 g_0|^2) * ||R_1 dg_lo||
        #   <= 2 * (ds/s1 + rk) * f0_n * df_lo (and also compare with 2 * f0_n * df_lo!)
        cross_lo_sharp = (2 * (a1_c0_n * ee["u"] + wo_c0_n * ee["wo"])
                          + 4 * (ds / s1 + rk) * f0_n * df_lo
                          + 2 * c0_out.sqrt() * df_lo).upper()
        cross_lo = min(cross_lo_sharp, (2 * f0_n * df_lo).upper())
        cross_p = (2 * f0_n * df_p).upper()
        dlam_lb = (d0_lb - cross_lo - cross_p - df_n * df_n).lower()
        return dlam_lb, {
            "d0_mid": float(d0_mid), "d0_err": float(d0_err), "f0": float(f0_n),
            "df_lo": float(df_lo), "df_p": float(df_p),
            "cross_lo": float(cross_lo), "cross_p": float(cross_p),
        }

    def check_parallelogram(self, pt: dict, dk: arb, t_lo0: arb, t_lo1: arb,
                            t_hi0: arb, t_hi1: arb, tau: arb = arb(1) / 2,
                            tau_o: arb = arb(1) / 2, check_bottom: bool = True):
        """Certify parallelogram {(k1 + kap, s1 + t) : kap in [0, dk],
        t in [t_lo(kap), t_hi(kap)]} where t_lo, t_hi are affine between 0 and dk."""
        require(dk >= 0 and t_lo0 >= 0 and t_lo1 >= 0 and t_hi0 > t_lo0 and t_hi1 > t_lo1, "bad parallelogram")
        ds = max(t_hi0.upper(), t_hi1.upper())
        bx, msg = self._box_common(pt, ds, dk, tau, tau_o)
        if bx is None:
            return False, {"reason": msg}
        S0 = bx["S0_lo"]; A1 = pt["A1"]; Ak = pt["Ak"]
        # 1. Top edge: S_lo > 0 at (t_hi0, 0) and (t_hi1, dk)
        top0, _ = certify_sym_eigs(S0 - A1 * t_hi0)
        top1, _ = certify_sym_eigs(S0 - A1 * t_hi1 - Ak * dk)
        top_lb = min(top0, top1)
        if not (top_lb > 0):
            return False, {"reason": f"top_lb={float(top_lb):+.5f}", "ho": float(bx["ho_lo"])}
        # 2. Bottom edge: c_0^T S_hi c_0 < 0 at (t_lo0, 0) and (t_lo1, dk)
        bot_ub = arb(0)
        if check_bottom:
            b0 = (bx["s_hi_0"] - t_lo0 * bx["c0_A1"]).upper()
            b1 = (bx["s_hi_0"] - t_lo1 * bx["c0_A1"] - dk * bx["c0_Ak"]).upper()
            bot_ub = max(b0, b1)
            if not (bot_ub < 0):
                return False, {"reason": f"bot_ub={float(bot_ub):+.5f}", "top": float(top_lb)}
        # 3. Subspace gap S_lo|_{V_1} >= gam2 > 0 on all 4 corners
        corners = [(t_lo0, arb(0)), (t_lo1, dk), (t_hi0, arb(0)), (t_hi1, dk)]
        Qp = pt["Qp"]; QpT = pt["QpT"]; glo = pt["qp_glo"]; ghi = pt["qp_ghi"]
        gam2 = min(certify_subspace_min(S0 - A1 * t - Ak * kap, Qp, QpT, glo, ghi) for (t, kap) in corners)
        if not (gam2 > 0):
            return False, {"reason": f"gam2={float(gam2):+.5f}"}
        # 4. Eigenvector error + d_lam mu_1 > 0
        ee, msg = self._bound_eig_err(pt, bx, gam2, corners)
        if ee is None:
            return False, {"reason": msg, "gam2": float(gam2)}
        dlam_lb, dinfo = self._check_dlam_simple(pt, bx, ee)
        ok = bool(dlam_lb > 0)
        return ok, {
            "ho": bx["ho_lo"], "top": top_lb, "bot": bot_ub, "gam2": gam2,
            "dlam": dlam_lb, "u": ee["u"], "hp": ee["hp"], "dinfo": dinfo,
        }



# ===========================================================================
# Phase 2: Unified macro-box / sub-box derivative certification
# ===========================================================================
import time
from fractions import Fraction
import numpy as np
from flint import arb, arb_mat, arb_poly, arb_series, ctx

def alpha_ell_ub(ell: int, C_D: arb, r_c: arb | None = None) -> arb:
    """Upper bound alpha_ell with int_0^inf tilde_K_ell(r, s)^2 ds <= alpha_ell * r^3
    for all r in (0, r_c] (or all r > 0 if r_c is None or ell >= 2)."""
    pi = arb.pi()
    dl = arb((2 * ell - 1) * (2 * ell + 1) * (2 * ell + 3))
    k2_s = C_D * (256 * pi / dl).sqrt()
    if ell == 1 and r_c is not None:
        k1_s = ((8 * pi / 9) * (pi / 2).sqrt() * r_c).sqrt()
    else:
        k1_s = (256 * pi).sqrt() / dl
    return ((k2_s + k1_s) ** 2).upper()


def _sum_inv_dl_parity(l0: int) -> arb:
    """Upper bound on sum_{k >= 0} 1 / d_{l0 + 2k} (single parity).
    Since 1/d_l is decreasing, 2 * sum_{k>=0} 1/d_{l0+2k} <= 1/d_{l0} + sum_{l>=l0} 1/d_l."""
    dl0 = arb((2 * l0 - 1) * (2 * l0 + 1) * (2 * l0 + 3))
    s_all = arb(1) / arb(4 * (2 * l0 - 1) * (2 * l0 + 1))
    return ((arb(1) / dl0 + s_all) / 2).upper()


def alpha_h1_ub(ell: int, C_D: arb, r_c: arb | None = None) -> arb:
    """Upper bound on (ell*(ell+1) - 1) * alpha_ell."""
    return (arb(ell * (ell + 1) - 1) * alpha_ell_ub(ell, C_D, r_c)).upper()


def alpha_h1_tail_ub(l0: int, C_D: arb, r_c: arb | None = None) -> arb:
    """Upper bound on sup_{ell >= l0} (ell*(ell+1) - 1) * alpha_ell.
    Uses strict decrease of (l(l+1)-1)/d_l for l >= 1 (difference
    2(l^2+2l-2)/((2l-1)(2l+1)(2l+3)(2l+5)) > 0) and of (C_D + d_l^{-1/2})^2 for l >= 2."""
    require(l0 >= 1, "l0 must be >= 1")
    if l0 == 1:
        return max(alpha_h1_ub(1, C_D, r_c), alpha_h1_ub(2, C_D, None))
    return alpha_h1_ub(l0, C_D, None)


def c_sm_group(ls: list[int] | None, l_tail: int | None, r_lo_f: Fraction, r_hi_f: Fraction,
               k1: arb, s1: arb, nu0: arb, C_D: arb, M_prime: dict | None = None,
               single_parity: bool = False) -> arb:
    """Upper bound C with ||1_{[r_lo, r_hi)} R K_J phi||^2 <= C * ||phi_J||^2
    for all k >= k1, lam >= -nu0 + s1 (0 <= r_lo_f <= r_hi_f <= 1, exact Fractions).
    When l_tail is given and single_parity=True, J = {l_tail, l_tail+2, ...}.
    Because |R|^2 is even in mu, for mixed-parity J = {l >= l_tail} we may take
    max(C(l_tail, single), C(l_tail+1, single)) = C(l_tail, single)!"""
    require(0 <= r_lo_f <= r_hi_f <= 1 and k1 > 0 and s1 >= 0, "bad c_sm args")
    if r_hi_f == r_lo_f:
        return arb(0)
    r_lo = arb_from_frac(r_lo_f)
    r_hi = arb_from_frac(r_hi_f)
    pi = arb.pi()
    cD = (arb(19) / 120) * nu0
    if ls is not None:
        if not ls:
            return arb(0)
        als = [alpha_ell_ub(l, C_D, r_hi) for l in ls]
        require(all(x.is_finite() for x in als), "non-finite alpha_ell")
        sum_al = sum(als, arb(0)).upper()
        max_al = max(als)
    else:
        require(l_tail is not None and l_tail >= 1, "need l_tail")
        dl0 = arb((2 * l_tail - 1) * (2 * l_tail + 1) * (2 * l_tail + 3))
        fac = (256 * pi * (C_D + arb(1) / dl0.sqrt()) ** 2).upper()
        # Even for mixed parity, |R|^2 is even in mu so odd and even parts are orthogonal,
        # and the single-parity bound at l_tail dominates l_tail + 1!
        s_dl = _sum_inv_dl_parity(l_tail)
        sum_al = (fac * s_dl).upper()
        max_al = (fac / dl0).upper()

    if s1 > 0:
        q = (cD / s1).sqrt()
        i_r = ((r_hi - r_lo) / cD - (s1.sqrt() / (cD * cD.sqrt())) * ((r_hi * q).atan() - (r_lo * q).atan())).upper()
        i_r = min(i_r, ((r_hi - r_lo) / cD).upper())
        i_r = max(i_r, arb(0))
    else:
        i_r = ((r_hi - r_lo) / cD).upper()
    i_r2 = ((r_hi * r_hi - r_lo * r_lo) / 2).upper()
    b_sonin = ((arb(3) * pi / (4 * k1)) * sum_al * i_r + (4 / (k1 * k1)) * max_al * i_r2).upper()
    if s1 > 0:
        b_s1 = (max_al * (r_hi ** 4 - r_lo ** 4) / (4 * s1 * s1)).upper()
        b_sonin = min(b_sonin, b_s1)
    if ls is not None and M_prime is not None and all(l % 2 == 0 and l in M_prime for l in ls):
        sum_mp = sum((M_prime[l] * alpha_ell_ub(l, C_D, r_hi) for l in ls), arb(0))
        b_even = ((2 / (k1 * k1)) * sum_mp * i_r2).upper()
        b_sonin = min(b_sonin, b_even)
    require(b_sonin.is_finite(), "non-finite c_sm")
    return b_sonin


def _tm_from_vec(sec: dict, c_col: arb_mat, c_norm: arb, s: int, Ku: int) -> TM:
    p_col = sec["CT_list"][s] * c_col
    p = arb_poly([p_col[k, 0] for k in range(Ku)])
    return TM(p, Ku, (sec["eu_l2"][s] * c_norm).upper())


def _tm_int_prod(a: TM, b: TM, ds_s: arb) -> arb:
    ip = (a.p * b.p).integral()
    val = ip(arb(1)) - ip(arb(-1))
    err = a.abs_poly_ub() * b.err + b.abs_poly_ub() * a.err + a.err * b.err
    res = (val + arb(0, (2 * err).upper())) * ds_s
    require(res.is_finite(), "non-finite _tm_int_prod")
    return res


def _tm_int_sq(a: TM, ds_s: arb) -> arb:
    ip = (a.p * a.p).integral()
    val = ip(arb(1)) - ip(arb(-1))
    err = 2 * a.abs_poly_ub() * a.err + a.err * a.err
    res = (val + arb(0, (2 * err).upper())) * ds_s
    require(res.is_finite(), "non-finite _tm_int_sq")
    return res


def _tm_sum_prod(pairs: list[tuple[TM, TM]], K_keep: int) -> TM:
    p = arb_poly(); e = arb(0)
    for a, b in pairs:
        p = p + a.p * b.p
        e += a.abs_poly_ub() * b.err + b.abs_poly_ub() * a.err + a.err * b.err
    return TM(p, max(K_keep, p.length()), e.upper()).trunc(K_keep)


def _psd_sinv_norm(E: arb_mat, e_ub: arb, STS_sub: arb_mat, sig_u: arb) -> arb:
    """Certify upper bound on ||E^{1/2} P_sub S_inv T^{1/2}||_2 given
    E >= 0 (||E||_2 <= e_ub), STS_sub >= P_sub S_inv T S_inv P_sub^T, ||S_inv T^{1/2}|| <= sig_u."""
    if e_ub.is_zero():
        return arb(0)
    Ef = arb_mat_to_np(E); Ef = 0.5 * (Ef + Ef.T)
    ev, V = np.linalg.eigh(Ef)
    Lf = V * np.sqrt(np.maximum(ev, 0.0))[None, :]
    Lz, eL, _ = np_to_dyadic_fmpz(Lf, bits=49)
    LTz = Lz.transpose()
    LLT = arb_mat(Lz * LTz) * pow2_arb(-2 * eL)
    eps_E = arb_mat_op_ub(E - LLT)
    L_norm = (e_ub + eps_E).sqrt().upper()
    M, eM = fast_cong(Lz, LTz, eL, L_norm, STS_sub)
    _, mu = certify_sym_eigs(M)
    return (max((mu + eM).upper(), arb(0)) + eps_E * sig_u * sig_u).sqrt().upper()


def _submat_blocks(M: arb_mat, idxs: list[int]) -> arb_mat:
    n = len(idxs)
    out = arb_mat(n, n)
    for i, ri in enumerate(idxs):
        for j, rj in enumerate(idxs):
            out[i, j] = M[ri, rj]
    return out


def _build_factored_ang_r2(L: int, L_r2: int, prec: int) -> dict:
    """Build exact-enclosed factored angular tables for single-vector eval_g0_at:
      y_{2i+1}(mu) = sqrt(1-mu^2) sum_{p=0}^{ne-1} AeT[p, i] mu^{2p},
      y_{2j+2}(mu) = sqrt(1-mu^2) sum_{p=0}^{no-1} AoT[p, j] mu^{2p+1},
      sqrt(1-mu^2) y_{2r+1}(mu) = sum_{q=0}^{n_ale} Be[r, q] mu^{2q},
      sqrt(1-mu^2) y_{2r+2}(mu) = sum_{q=0}^{n_alo} Bo[r, q] mu^{2q+1},
    plus diagonal tables T_diag_e, T_diag_o for y_l(mu)^2 (l <= L)."""
    old = ctx.prec
    ctx.prec = prec
    le = list(range(1, L + 1, 2))
    lo = list(range(2, L + 1, 2))
    all_le = list(range(1, L_r2 + 1, 2))
    all_lo = list(range(2, L_r2 + 1, 2))
    ne = len(le); no = len(lo)
    n_ale = len(all_le); n_alo = len(all_lo)
    nmax = (L + L_r2) // 2 + 1
    yp = {l: y_l_poly_frac(l) for l in range(1, L_r2 + 1)}

    def make_AT(ls: list[int], par: int) -> arb_mat:
        n = len(ls)
        M = arb_mat(n, n)
        for col, l in enumerate(ls):
            ns_f, dp = yp[l]
            sf = arb_from_frac(ns_f).sqrt()
            for deg, val in enumerate(dp):
                if val:
                    require(deg % 2 == par and deg // 2 < n, "AeT/AoT parity mismatch")
                    M[deg // 2, col] = sf * arb_from_frac(val)
        return M

    def make_B(ls: list[int], par: int) -> arb_mat:
        n = len(ls)
        M = arb_mat(n, n + 1)
        for row, l in enumerate(ls):
            ns_f, dp = yp[l]
            sf = arb_from_frac(ns_f).sqrt()
            q = [Fraction(0)] * (len(dp) + 2)
            for deg, val in enumerate(dp):
                if val:
                    q[deg] += val
                    q[deg + 2] -= val
            for deg, val in enumerate(q):
                if val:
                    require(deg % 2 == par and deg // 2 <= n, "Be/Bo parity mismatch")
                    M[row, deg // 2] = sf * arb_from_frac(val)
        return M

    def make_diag(ls: list[int]) -> arb_mat:
        rows = []
        for l in ls:
            ns_f, dp = yp[l]
            q = [Fraction(0)] * (2 * len(dp) + 1)
            for i, a in enumerate(dp):
                if not a:
                    continue
                for j, b in enumerate(dp):
                    if not b:
                        continue
                    ab = a * b
                    q[i + j] += ab
                    q[i + j + 2] -= ab
            pref = arb_from_frac(ns_f)
            out = [arb(0)] * (nmax + 1)
            for deg, val in enumerate(q):
                if val:
                    require(deg % 2 == 0 and deg // 2 <= nmax, "diag parity mismatch")
                    out[deg // 2] = pref * arb_from_frac(val)
            rows.extend(out)
        return arb_mat(len(ls), nmax + 1, rows)

    res = {
        "L": L, "L_r2": L_r2,
        "le": le, "lo": lo, "all_le": all_le, "all_lo": all_lo, "nmax": nmax,
        "AeT": make_AT(le, 0), "AoT": make_AT(lo, 1),
        "Be": make_B(all_le, 0), "Bo": make_B(all_lo, 1),
        "T_diag_e": make_diag(le), "T_diag_o": make_diag(lo),
    }
    ctx.prec = old
    return res


def _get_ang_r2(v2, L: int, L_r2: int):
    key = ("r2f", L, L_r2)
    if key not in v2._ang_cache:
        tot = L + L_r2
        prec = 256 if tot <= 64 else (320 if tot <= 96 else 512)
        v2._ang_cache[key] = (prec, _build_factored_ang_r2(L, L_r2, prec=prec))
    return v2._ang_cache[key]


def _get_aff_float(pt: dict) -> dict:
    """Uncertified float64 matrices for choosing sub-box candidate (z_j, y_{0,j})."""
    if "_aff_f" in pt:
        return pt["_aff_f"]
    def sym(M):
        A = arb_mat_to_np(M)
        return 0.5 * (A + A.T)
    vw = pt["vw"]
    c0f = arb_mat_to_np(pt["c0"]).ravel()
    Qpf = arb_mat_to_np(pt["Qp"])
    af = {
        "Sbase": sym(vw["Ge"] - pt["A0"]),
        "A1": sym(pt["A1"]), "Ak": sym(pt["Ak"]),
        "Ho1": sym(pt["Ho1"]), "DWoo": sym(pt["DWoo"]), "KWoo": sym(pt["KWoo"]),
        "ZeoT": arb_mat_to_np(pt["Zeo"]).T,
        "DZeoT": arb_mat_to_np(pt["DZeo"]).T,
        "KZeoT": arb_mat_to_np(pt["KZeo"]).T,
        "c0": c0f, "Qp": Qpf,
        "Qfull": np.column_stack([c0f, Qpf]),
    }
    pt["_aff_f"] = af
    return af


def _build_g0_pair(v2, pt: dict, c0j: arb_mat, y0j: arb_mat):
    v = v2.ver; vw = pt["vw"]
    L = vw["L"]; le = vw["le"]; lo = vw["lo"]
    off_e = vw["off_e"]; off_o = vw["off_o"]
    ns = v.n_sub; Ku = v.K_u
    ctx.prec = v.work_prec
    c0_blk = {}; c0_bn = {}
    for l in le:
        o = off_e[l]; N = v.secs[l]["N"]
        col = arb_mat(N, 1, [c0j[o + j, 0] for j in range(N)])
        c0_blk[l] = col; c0_bn[l] = col_norm_ub(col)
    for l in lo:
        o = off_o[l]; N = v.secs[l]["N"]
        col = arb_mat(N, 1, [-y0j[o + j, 0] for j in range(N)])
        c0_blk[l] = col; c0_bn[l] = col_norm_ub(col)
    g0 = {l: [_tm_from_vec(v.secs[l], c0_blk[l], c0_bn[l], s, Ku) for s in range(ns)]
          for l in range(1, L + 1)}
    g0_half_sq = [arb(0)] * ns
    g0_l2_sq = [arb(0)] * ns
    for s in range(ns):
        se = sum((g0[l][s].abs_ub() for l in le), arb(0))
        so = sum((g0[l][s].abs_ub() for l in lo), arb(0))
        g0_half_sq[s] = (arb(3) / 4 * (se * se + so * so)).upper()
        g0_l2_sq[s] = sum((g0[l][s].abs_ub() ** 2 for l in range(1, L + 1)), arb(0)).upper()
    return c0_blk, c0_bn, g0, g0_half_sq, g0_l2_sq


def _choose_subbox_vec(pt: dict, kap_j: arb, t_j: arb) -> tuple[arb_mat, arb_mat]:
    """Return (c0j, y0j) where c0j encloses c_0 + Q_perp z_j for an exact z_j
    (so c0j not in V_1 = ran(Q_perp)) and y0j is an exact real vector (or X c_0 at (0,0))."""
    if kap_j.is_zero() and t_j.is_zero():
        return pt["c0"], pt["y0"]
    af = _get_aff_float(pt)
    tj = float(t_j.mid()); kj = float(kap_j.mid())
    Sf = af["Sbase"] - tj * af["A1"] - kj * af["Ak"]
    Sf = 0.5 * (Sf + Sf.T)
    _, Vf = np.linalg.eigh(Sf)
    coef = np.linalg.solve(af["Qfull"], Vf[:, 0])
    if np.all(np.isfinite(coef)) and abs(float(coef[0])) > 1e-2:
        zf = coef[1:] / coef[0]
    else:
        zf = np.zeros(af["Qp"].shape[1], dtype=np.float64)
    c0f = af["c0"] + af["Qp"].dot(zf)
    Hof = af["Ho1"] + tj * af["DWoo"] + kj * af["KWoo"]
    Hof = 0.5 * (Hof + Hof.T)
    Ztf = af["ZeoT"] - tj * af["DZeoT"] + kj * af["KZeoT"]
    yf = np.linalg.solve(Hof, Ztf.dot(c0f))
    require(bool(np.all(np.isfinite(zf)) and np.all(np.isfinite(yf))), "non-finite (z_j, y_j)")
    zj = np_to_arb_mat(zf.reshape(-1, 1))
    y0j = np_to_arb_mat(yf.reshape(-1, 1))
    c0j = pt["c0"] + pt["Qp"] * zj
    return c0j, y0j


def prepare_endpoint_macro(v2, pt: dict, L_r2: int = 60,
                           i_c1: int = 0, i_c2: int = 5, i_c3: int = 11) -> dict:
    """Compute macro-box endpoint constants at (k_1, s_1).
    Requires pt prepared with need_2d=True, keep_ang=True and _box_common called once
    (so pt['_t1_cache'] exists)."""
    t0 = time.process_time()
    v = v2.ver; vw = pt["vw"]; tc = pt["_t1_cache"]
    L = vw["L"]; L2 = vw["L2"]; le = vw["le"]; lo = vw["lo"]
    ne = vw["ne"]; no = vw["no"]
    off_e = vw["off_e"]; off_o = vw["off_o"]
    ns = v.n_sub; k1 = pt["k"]; s1 = pt["s1"]
    ak = pt["ang_k"]
    require(0 <= i_c1 <= i_c2 <= i_c3 < v.n_gal, "bad cutoff indices")
    require(L_r2 >= L2 + 2 and L_r2 % 2 == 0, "need even L_r2 >= L2 + 2")
    r_c1_f = v.gal_edges[i_c1]
    r_c2_f = v.gal_edges[i_c2]
    r_c3_f = v.gal_edges[i_c3]
    require(r_c3_f <= 1, "need r_c3 <= 1 for c_sm")
    r_c1 = arb_from_frac(r_c1_f)
    r_c2 = arb_from_frac(r_c2_f)
    r_c3 = arb_from_frac(r_c3_f)
    s_c1 = v.gal_to_subs[i_c1][0]
    s_c2 = v.gal_to_subs[i_c2][0]
    s_c3 = v.gal_to_subs[i_c3][0]
    s_rm = v.gal_to_subs[v.n_gal - 1][-1] + 1
    r_m = arb_from_frac(v.gal_edges[-1])

    ctx.prec = v.work_prec
    pi = arb.pi()
    cD = (arb(19) / 120) * v.nu0
    a_rc = (D_arb(v.rc) + s1).lower()
    a_rm = (D_arb(r_m) + s1).lower()
    a1_lo = pt["a1_lo"]
    for l in range(L + 1, L_r2 + 3):
        v2._get_m_hi(l)

    # 1. Shell E1 norms and S_inv-preconditioned shell norms for u_main
    W_ee = ak["W_ee"]; W_oo = ak["W_oo"]
    STS_up = tc["STS_up"]
    sig_u = tc["sig_u"]

    def e1_shell(ls_sub, s_lo, s_hi, include_inf: bool, with_sinv: bool):
        if not ls_sub or (s_lo >= s_hi and not include_inf):
            return arb(0), arb(0)
        is_e = (ls_sub[0] % 2 == 1)
        all_ls = le if is_e else lo
        n_all = len(all_ls)
        W_grid = W_ee if is_e else W_oo
        idxs = [all_ls.index(l) for l in ls_sub]
        sub_grid = [W_grid[i * n_all + j] for i in idxs for j in idxs]
        off_s = {}; off = 0
        for l in ls_sub:
            off_s[l] = off; off += v.secs[l]["N"]
        if s_lo == 0 and s_hi == ns and ls_sub == all_ls:
            M = arb_mat(pt["E1_ee"] if is_e else pt["E1_oo"])
        else:
            sc = [(arb(1) / a1_lo[s]).upper() if (s_lo <= s < s_hi) else arb(0) for s in range(ns)]
            M, eM = v._assemble_full(ls_sub, ls_sub, off_s, off_s, off, off, sub_grid, True, sc)
            M += arb_mat_eye(off, eM)
        if include_inf:
            M += arb_mat_block_diag([v.secs[l]["Qinf"] for l in ls_sub]) * (arb(1) / (a_rc * a_rc)).upper()
        _, u = certify_sym_eigs(M)
        e_ub = max(u, arb(0))
        e_s = e_ub.sqrt().upper()
        if not with_sinv:
            return e_s, arb(0)
        if ls_sub == le:
            st0 = STS_up
        else:
            rows = []
            for l in ls_sub:
                o = off_e[l]
                rows.extend(range(o, o + v.secs[l]["N"]))
            st0 = _submat_blocks(STS_up, rows)
        return e_s, _psd_sinv_norm(M, e_ub, st0, sig_u)

    e1_1_s12, se_1_s12 = e1_shell([1], s_c1, s_c2, False, True)
    e1_e_s23, se_e_s23 = e1_shell(le, s_c2, s_c3, False, True)
    e1_o_s23, _ = e1_shell(lo, s_c2, s_c3, False, False)
    e1_e_s3i, se_e_s3i = e1_shell(le, s_c3, ns, True, True)
    e1_o_s3i, _ = e1_shell(lo, s_c3, ns, True, False)

    # 2. rho_ls and parity-split beta_shell (plus per-l beta)
    def rho_ls(l: int, s: int) -> arb:
        if (l, s) in v.rho_inact:
            return v.rho_inact[(l, s)]
        return v.secs[l]["rho_gal"][v.sub_to_gal[s]]

    def beta_shell(ls_sub: list[int] | None, l_tail: int | None, s_lo: int, s_hi: int, include_inf: bool) -> arb:
        best = arb(0)
        for s in range(s_lo, s_hi):
            al = a1_lo[s]; bl = (k1 * v.los[s]).lower(); rh = v.his[s]
            if ls_sub is not None:
                rs = [rho_ls(l, s) for l in ls_sub]
                rmx = max(rs); rsm = sum(rs, arb(0))
            else:
                # Single-parity bound (|R|^2 is even in mu, so odd/even are orthogonal;
                # l_tail dominates l_tail + 1).
                # sum_{k>=0} 1/(l0+2k+1/2)^2 < sum 1/((l0+2k-1/2)(l0+2k+3/2)) = 1/(2*l0 - 1).
                rmx = v2._get_m_hi(l_tail)[s]
                s_inv2 = arb(1) / arb(2 * l_tail - 1)
                s_dl = _sum_inv_dl_parity(l_tail)
                rsm = (v.C1 * rh * rh * s_inv2 + 8 * (2 * pi).sqrt() * v.I_K1 * s_dl * D_arb(rh)).upper()
            b_a2 = (rmx / (al * al)).upper()
            b_son = ((arb(3) * pi / (4 * al * bl)) * rsm + (4 / (bl * bl)) * rmx).upper()
            bv = min(b_a2, b_son)
            if ls_sub is not None and all(l % 2 == 0 for l in ls_sub):
                rmp = sum((rho_ls(l, s) * v.M_prime[l] for l in ls_sub), arb(0))
                bv = min(bv, (2 * rmp / (bl * bl)).upper())
            require(bv.is_finite(), "non-finite beta_shell")
            best = max(best, bv)
        if include_inf:
            eps_i = max(vw["eps_inf_e"], vw["eps_inf_o"]) if ls_sub is not None else v2._get_m_sup_inf(l_tail)
            bi = (eps_i / a_rc).upper()
            require(bi.is_finite(), "non-finite beta_shell inf")
            best = max(best, bi)
        return best

    beta_1_s12 = beta_shell([1], None, s_c1, s_c2, False)
    beta_1L_s23 = max(beta_shell(le, None, s_c2, s_c3, False),
                      beta_shell(lo, None, s_c2, s_c3, False)) if s_c3 > s_c2 else arb(0)
    beta_1L_s3i = max(beta_shell(le, None, s_c3, ns, True),
                      beta_shell(lo, None, s_c3, ns, True))
    beta_gtL_s3i = beta_shell(None, L + 1, s_c3, ns, True)
    beta_l_s23 = {l: beta_shell([l], None, s_c2, s_c3, False) for l in range(1, L + 1)}
    beta_l_s3i = {l: beta_shell([l], None, s_c3, ns, True) for l in range(1, L + 1)}

    # 3. Per-sector h_l^perp coupling constants for l = 1..L
    rho_max_s = [max(max(rho_ls(l, s) for l in range(1, L + 1)), v2._m_hi_cache[L + 1][s])
                 for s in range(ns)]
    eps_inf_all = max(vw["eps_inf_e"], vw["eps_inf_o"])
    c1_1_rm = c1_K1_tail_arb(1, r_m)
    eps_B_rm = (32 * pi / (r_m * a_rm) + c1_1_rm).upper()
    eps_B_rc = (32 * pi / (v.rc * a_rc) + c1_1_rm).upper()
    c_l_mid = {}; c_l_rm_only = {}; c_l_0 = {}; eps_inf_l = {}
    for l in range(1, L + 1):
        sec = v.secs[l]
        lh2 = (arb(2 * l + 1) / 2) ** 2
        if sec["use_bA"]:
            cr = (v.C1 / lh2 + c1_K1_arb(l, v.I_K1) * v.nu0 / 6).upper()
            ei_rc = v2._get_m_sup_inf(l)
            ei_rm = max(ei_rc, max((rho_ls(l, s) / a1_lo[s]).upper() for s in range(s_rm, ns)))
        else:
            cr = (sec["a0"] * (v.C1 / lh2 + sec["c1_small"])).upper()
            ei_rc = (sec["ai"] * (32 * pi / (v.rc * a_rc) + sec["c1_inf"])).upper()
            ei_rm = (sec["ai"] * (32 * pi / (r_m * a_rm) + sec["c1_inf"])).upper()
        c_l_0[l] = (cr.sqrt() * v.r1).upper()
        eps_inf_l[l] = ei_rc
        cm_rm = arb(0); cm_all = arb(0)
        for s in range(ns):
            al = a1_lo[s]; bl = (k1 * v.los[s]).lower()
            ang_s = min((arb(1) / (al * al)).upper(),
                        ((arb(3) * pi / (4 * al * bl)) + 4 / (bl * bl)).upper())
            if l % 2 == 0:
                ang_s = min(ang_s, (2 * v.M_prime[l] / (bl * bl)).upper())
            val = (rho_ls(l, s) * rho_max_s[s] * ang_s).upper()
            require(val.is_finite(), "non-finite c_l_mid")
            if s < s_rm:
                cm_rm = max(cm_rm, val)
            cm_all = max(cm_all, val)
        c_l_rm_only[l] = cm_rm.sqrt().upper()
        b_sq = min((cm_rm + ei_rm * eps_B_rm).upper(),
                   (cm_all + ei_rc * eps_B_rc).upper(),
                   max(cm_all, (ei_rc * eps_inf_all).upper()))
        c_l_mid[l] = b_sq.sqrt().upper()

    rho_gt_r2 = v2._get_m_sup_inf(L_r2 + 1)
    require(rho_gt_r2.is_finite(), "non-finite rho_gt_r2")
    for s in range(ns):
        rv = (v2._m_hi_cache[L_r2 + 1][s] / a1_lo[s]).upper()
        require(rv.is_finite(), "non-finite rho_gt_r2 sub")
        rho_gt_r2 = max(rho_gt_r2, rv)
    rv0 = (v.C1 / ((arb(2*L_r2 + 3)/2)**2 * cD) + c1_K1_arb(L_r2 + 1, v.I_K1)).upper()
    require(rv0.is_finite(), "non-finite rho_gt_r2 small")
    rho_gt_r2 = max(rho_gt_r2, rv0)

    # 4. Macro T weights for single-vector ||T_mid^{1/2} f_{0,j}||^2
    ctx.prec = v.work_prec
    q_inact = {}
    for l in range(1, L + 1):
        for s in range(ns):
            if (l, s) in v.rho_inact:
                mv = v.rho_inact[(l, s)]; al = a1_lo[s]
                require(mv < al, f"q_inact mv >= al at l={l}, s={s}")
                q_inact[(l, s)] = (mv * al / (al - mv)).upper()
    q_tail_l = {}
    for l in range(L + 1, L_r2 + 2):
        q_tail_l[l] = []
        for s in range(ns):
            mv = v2._m_hi_cache[l][s]; al = a1_lo[s]
            require(mv < al, f"q_tail mv >= al at l={l}, s={s}")
            q_tail_l[l].append((mv * al / (al - mv)).upper())
    # Explicitly verify T'_e <= T_e and T'_o <= T_o (and T'_mid <= q_max_sub)
    for s in range(ns):
        q_e2 = q_tail_l[L2 + 1][s]; q_o2 = q_tail_l[L2 + 2][s]
        for l in range(L2 + 3, L_r2 + 1):
            require(q_tail_l[l][s] <= (q_e2 if l % 2 == 1 else q_o2), f"T' > T at l={l}, s={s}")
        require(q_tail_l[L_r2 + 1][s] <= q_e2 and q_tail_l[L_r2 + 1][s] <= q_o2,
                f"T' tail > T at s={s}")
        require(q_e2 <= pt["q_max_sub"][s] and q_o2 <= pt["q_max_sub"][s],
                f"T' > q_max_sub at s={s}")

    # 5. Parity-split c_sm constants (on 4 shells, exact Fraction endpoints)
    C_D = v2.C_D; Mp = v.M_prime; zf = Fraction(0)
    def csm(ls, lt, r0_f, r1_f): return c_sm_group(ls, lt, r0_f, r1_f, k1, s1, v.nu0, C_D, Mp)
    ls_2L_e = [l for l in range(3, L + 1, 2)]
    ls_2L_o = [l for l in range(2, L + 1, 2)]
    csm_0_1 = csm([1], None, zf, r_c1_f)
    csm_0_2Le = csm(ls_2L_e, None, zf, r_c1_f)
    csm_0_2Lo = csm(ls_2L_o, None, zf, r_c1_f)
    csm_0_gtL = csm(None, L + 1, zf, r_c1_f)
    csm_0_all = max((csm_0_1 + csm_0_2Le + csm_0_gtL).upper(),
                    (csm_0_2Lo + csm_0_gtL).upper())
    csm_12_2Le = csm(ls_2L_e, None, r_c1_f, r_c2_f)
    csm_12_2Lo = csm(ls_2L_o, None, r_c1_f, r_c2_f)
    csm_12_gtL = csm(None, L + 1, r_c1_f, r_c2_f)
    csm_12_2p = max((csm_12_2Le + csm_12_gtL).upper(),
                    (csm_12_2Lo + csm_12_gtL).upper())
    csm_23_gtL = csm(None, L + 1, r_c2_f, r_c3_f)

    # Per-l c_sm for l = 1..L_r2 and tail > L_r2 on needed intervals
    def per_l_csm(r0_f, r1_f):
        d = {l: csm([l], None, r0_f, r1_f).sqrt().upper() for l in range(1, L_r2 + 1)}
        d["gt"] = csm(None, L_r2 + 1, r0_f, r1_f).sqrt().upper()
        return d
    pc_0 = per_l_csm(zf, r_c1_f)
    pc_12 = per_l_csm(r_c1_f, r_c2_f)
    pc_23 = per_l_csm(r_c2_f, r_c3_f)

    # 5b. Angular-IBP constants (R^2 = (i/b) R' with weight 1 - mu^2)
    # Global Bound A at kappa^2 = 0 + Bound C with w(r) = r^2:
    #   0 <= K_l <= M_l r^2, M_l = C_0 / (l+1/2)^2 + 8 sqrt(2 pi) / d_l.
    s2p8 = 8 * (2 * pi).sqrt()
    C0 = (s2p8 * C_D).upper()
    def M_ell_ub(l: int) -> arb:
        dl = arb((2 * l - 1) * (2 * l + 1) * (2 * l + 3))
        return (C0 / (arb(2 * l + 1) / 2) ** 2 + s2p8 / dl).upper()
    M1_ub = M_ell_ub(1)
    l_cut_m = 25
    dl_cm = arb((2 * l_cut_m - 1) * (2 * l_cut_m + 1) * (2 * l_cut_m + 3))
    Mh1_tail = (C0 + s2p8 * arb(l_cut_m * (l_cut_m + 1) - 1) / dl_cm).upper()
    mh1_vals = [((l * (l + 1) - 1) * M_ell_ub(l)).upper() for l in range(1, l_cut_m)] + [Mh1_tail]
    require(all(x.is_finite() for x in mh1_vals) and M1_ub.is_finite(), "non-finite M_ell")
    Mh1_ub = max(mh1_vals)
    c_ibp_rem = (arb(2) / arb(3).sqrt()).upper()

    def ir2_frac(r0_f: Fraction, r1_f: Fraction) -> arb:
        require(0 <= r0_f <= r1_f <= 1, "bad ir2_frac")
        if r0_f == r1_f:
            return arb(0)
        return (arb_from_frac(r1_f * r1_f - r0_f * r0_f) / (2 * k1 * k1)).upper()

    ir2_0 = ir2_frac(zf, r_c1_f)
    ir2_1 = ir2_frac(r_c1_f, r_c2_f)
    ah1_ge2 = {l: alpha_h1_ub(l, C_D, None) for l in range(2, L_r2 + 2)}
    ah1_1_0 = alpha_h1_ub(1, C_D, r_c1)
    ah1_1_1 = alpha_h1_ub(1, C_D, r_c2)
    ah1_sup_0 = max(ah1_1_0, ah1_ge2[2])
    ah1_sup_1 = max(ah1_1_1, ah1_ge2[2])

    # Candidate cross-term cutoffs i_x in [i_c2, i_c3] for L < l <= L_r2 and l > L_r2
    x_cuts = {}
    for ix in range(i_c2, i_c3 + 1):
        rx_f = v.gal_edges[ix]
        sx = v.gal_to_subs[ix][0]
        x_cuts[ix] = {
            "s": sx,
            "ir2": ir2_frac(r_c2_f, rx_f),
            "csm_gtL_s": csm(None, L + 1, r_c2_f, rx_f).sqrt().upper(),
            "csm_gtr2_s": csm(None, L_r2 + 1, r_c2_f, rx_f).sqrt().upper(),
            "pc_mid": {l: csm([l], None, r_c2_f, rx_f).sqrt().upper() for l in range(L + 1, L_r2 + 1)},
        }

    # 6. ||W_1^{1/2} U|| bounds for d_k mu_1 and single-vector residual drift
    XWX, e_XWX = fast_cong(pt["Xz"], pt["XTz"], pt["eX"], pt["X_norm"],
                           pt["Woo"] + arb_mat_eye(vw["No"], pt["e_Woo"]))
    _, wee_ub = certify_sym_eigs(pt["Wee"] + XWX + arb_mat_eye(vw["Ne"], (pt["e_Wee"] + e_XWX).upper()))
    _, wee_only_ub = certify_sym_eigs(pt["Wee"] + arb_mat_eye(vw["Ne"], pt["e_Wee"]))
    _, woo_ub = certify_sym_eigs(pt["Woo"] + arb_mat_eye(vw["No"], pt["e_Woo"]))
    glo_e = min(v.secs[l]["glo"] for l in le)
    ghi_e = max(v.secs[l]["ghi"] for l in le)
    ghi_o = max(v.secs[l]["ghi"] for l in lo)

    return {
        "L_r2": L_r2, "i_c": (i_c1, i_c2, i_c3), "r_c": (r_c1, r_c2, r_c3), "s_c": (s_c1, s_c2, s_c3),
        "a_rc": a_rc,
        "e1": (e1_1_s12, e1_e_s23, e1_o_s23, e1_e_s3i, e1_o_s3i),
        "se": (se_1_s12, se_e_s23, se_e_s3i),
        "beta_1_s12": beta_1_s12, "beta_1L_s23": beta_1L_s23,
        "beta_1L_s3i": beta_1L_s3i, "beta_gtL_s3i": beta_gtL_s3i,
        "beta_l_s23": beta_l_s23, "beta_l_s3i": beta_l_s3i,
        "c_l_mid": c_l_mid, "c_l_rm_only": c_l_rm_only, "c_l_0": c_l_0, "eps_inf_l": eps_inf_l,
        "rho_gt_r2": rho_gt_r2, "q_inact": q_inact, "q_tail_l": q_tail_l,
        "csm_0_all": csm_0_all, "csm_12_2p": csm_12_2p, "csm_23_gtL": csm_23_gtL,
        "pc_0": pc_0, "pc_12": pc_12, "pc_23": pc_23,
        "M1_ub": M1_ub, "Mh1_ub": Mh1_ub, "c_ibp_rem": c_ibp_rem,
        "ir2_0": ir2_0, "ir2_1": ir2_1,
        "ah1_ge2": ah1_ge2, "ah1_1_0": ah1_1_0, "ah1_1_1": ah1_1_1,
        "ah1_sup_0": ah1_sup_0, "ah1_sup_1": ah1_sup_1,
        "x_cuts": x_cuts,
        "wee_ub": max(wee_ub, arb(0)), "wee_only_ub": max(wee_only_ub, arb(0)),
        "woo_ub": max(woo_ub, arb(0)),
        "glo_e": glo_e, "ghi_e": ghi_e, "ghi_o": ghi_o,
        "cpu": time.process_time() - t0,
    }


def _u_star_tm(sec: dict, tms: list[TM], ds_w: list[arb], s_lo: int, s_hi: int, Ku: int) -> tuple[arb_mat, arb]:
    """Compute (acc, err) enclosing U_l^* (1_{[s_lo, s_hi)} phi) with ||exact - acc||_2 <= err."""
    N = sec["N"]
    acc_v = arb_mat(N, 1); ev = arb(0)
    for s in range(s_lo, s_hi):
        tm = tms[s]; ds_s = ds_w[s]
        fc = tm.p.coeffs(); nf = len(fc)
        mk = arb_mat(Ku, 1)
        for a in range(Ku):
            val = arb(0)
            for m in range(a & 1, nf, 2):
                val += fc[m] * 2 / (a + m + 1)
            mk[a, 0] = val * ds_s
        acc_v += sec["CT_list"][s].transpose() * mk
        ev += 2 * ds_s * (tm.err * sec["un_l2"][s] + tm.abs_ub() * sec["eu_l2"][s])
    return acc_v, ev.upper()


def eval_g0_at(v2, pt: dict, mac: dict, kap_j: arb, t_j: arb,
               need_r2: bool = True) -> dict:
    """Single-vector rigorous evaluation of f_{0,j} = R_j g_{0,j} (and, when
    need_r2=True, w_{0,j} = R_j^2 g_{0,j}) at (k_j, s_j) = (k_1 + kap_j, s_1 + t_j)
    with kap_j >= 0, t_j >= 0, for the updated sub-box vector
    g_{0,j} = U_e c_{0,j} - i U_o y_{0,j} (c_{0,j} = c_0 + Q_perp z_j, exact z_j, y_{0,j})."""
    t0 = time.process_time()
    require(kap_j.is_finite() and t_j.is_finite() and kap_j >= 0 and t_j >= 0,
            "sub-box offset must be >= 0")
    old_p = ctx.prec; ctx.prec = 384
    k_j = pt["k"] + kap_j
    s_j = pt["s1"] + t_j
    ctx.prec = old_p
    v = v2.ver; vw = pt["vw"]
    L = vw["L"]; L_r2 = mac["L_r2"]
    le = vw["le"]; lo = vw["lo"]; ne = vw["ne"]; no = vw["no"]
    off_e = vw["off_e"]; off_o = vw["off_o"]
    ns = v.n_sub; Ku = v.K_u; Kf = v.K_f; rho = v.rho_w
    K_hi = 20 if (s_j >= arb(1) / 16 and v.K_w_hi >= 20) else v.K_w_hi
    require(Kf < K_hi <= v.K_w_hi, "bad K_hi in eval_g0_at")
    K_keep = 16
    K_prod = K_hi + Ku - 1
    require(K_keep < K_prod, "bad K_prod in eval_g0_at")
    i_c1, i_c2, i_c3 = mac["i_c"]
    s_c1, s_c2, s_c3 = mac["s_c"]
    k1 = pt["k"]

    ctx.prec = v.work_prec
    c0j, y0j = _choose_subbox_vec(pt, kap_j, t_j)
    c0_blk, _, g0, g0_half_sq, g0_l2_sq = _build_g0_pair(v2, pt, c0j, y0j)
    r2_prec, ang_r2 = _get_ang_r2(v2, L, L_r2)
    nmax = ang_r2["nmax"]
    all_le = ang_r2["all_le"]; all_lo = ang_r2["all_lo"]
    n_ale = len(all_le); n_alo = len(all_lo)

    ctx.prec = v.work_prec
    pi = arb.pi()
    cD = (arb(19) / 120) * v.nu0
    y_sup_L = arb(2 * L + 1) / 4
    y_sup_r2 = (arb(2 * L + 1) * arb(2 * L_r2 + 1)).sqrt() / 4
    aj_lo = [(D_arb(v.los[s]) + s_j).lower() for s in range(ns)]
    aj_hi = [(D_arb(v.his[s]) + s_j).upper() for s in range(ns)]

    f0_sq_sub = [arb(0)] * ns
    f0_e_sq_acc = arb(0); f0_o_sq_acc = arb(0); afe0_sq_acc = arb(0)
    f0_le_tms = {l: [None] * ns for l in range(1, L + 1)}
    w0_le_tms = {l: [None] * ns for l in range(1, L + 1)} if need_r2 else None
    f0_l_sq = {l: arb(0) for l in range(1, L_r2 + 1)}
    f0_gt_r2_sq_sub = [arb(0)] * ns
    br2_mid_sub = [arb(0)] * ns; br2_tail_sub = [arb(0)] * ns
    f0_T_mid_sq = arb(0); f0_T_e_mid_sq = arb(0); f0_T_o_mid_sq = arb(0)
    q_tail_l = mac["q_tail_l"]
    W_diag_sm = {l: [None] * (s_c1 if l == 1 else s_c2) for l in range(1, L + 1)} if need_r2 else None
    a_tms = [None] * ns if need_r2 else None
    tail_col_k = arb_mat(K_hi, 1, [arb(0)] * Kf + [_UNIT_BALL] * (K_hi - Kf))
    tail_col_p = arb_mat(K_prod, 1, [arb(0)] * K_keep + [_UNIT_BALL] * (K_prod - K_keep))
    AeT = ang_r2["AeT"]; AoT = ang_r2["AoT"]
    Be = ang_r2["Be"]; Bo = ang_r2["Bo"]
    T_diag_e = ang_r2["T_diag_e"]; T_diag_o = ang_r2["T_diag_o"]
    z0 = arb(0)

    def to_tms_mat(M: arb_mat, ncols: int, k_out: int, tcol: arb_mat, err0: arb) -> list[TM]:
        Mr = M * arb(1)
        tc_m = Mr * tcol
        ents = Mr.entries()
        out = []
        for r in range(M.nrows()):
            b0 = r * ncols
            out.append(TM(arb_poly(ents[b0:b0 + k_out]), k_out, (err0 + abs(tc_m[r, 0])).upper()))
        return out

    def split_exact_rows(tms: list[TM]) -> tuple[arb_mat, arb, arb]:
        rows = []; sp = arb(0); se = arb(0)
        for tm in tms:
            cs = tm.p.coeffs()
            require(len(cs) <= Ku, "g0 deg >= Ku")
            mids = [c.mid() for c in cs]
            rs = sum((c.rad() for c in cs), arb(0))
            pub = abs(arb_poly(mids)(_UNIT_BALL)).upper()
            er = (tm.err + rs).upper()
            require(pub.is_finite() and er.is_finite(), "non-finite g0 split")
            sp += pub; se += er
            rows.extend(mids)
            if len(mids) < Ku:
                rows.extend([z0] * (Ku - len(mids)))
        return arb_mat(len(tms), Ku, rows), sp.upper(), se.upper()

    def polys_to_mat(ps: list[arb_poly], ncols: int) -> arb_mat:
        rows = []
        for p in ps:
            cs = p.coeffs()
            require(len(cs) <= ncols, "poly exceeds ncols")
            rows.extend(cs)
            if len(cs) < ncols:
                rows.extend([z0] * (ncols - len(cs)))
        return arb_mat(len(ps), ncols, rows)

    def mul_1m_u(rs: list[arb_poly]) -> list[arb_poly]:
        m = len(rs)
        out = [rs[0]]
        for n in range(1, m):
            out.append(rs[n] - rs[n - 1])
        out.append(-rs[m - 1])
        return out

    old_cap = ctx.cap
    for s in range(ns):
        ctx.prec = v.work_prec
        Ge_m, S_ep, S_ee = split_exact_rows([g0[l][s] for l in le])
        Go_m, S_op, S_oe = split_exact_rows([g0[l][s] for l in lo])

        ctx.prec = r2_prec; ctx.cap = K_hi
        if K_hi < v.K_w_hi:
            require(v.D_sers[s].prec >= K_hi and v.r_sers[s].prec >= K_hi,
                    "cached series prec < K_hi")
            a_ser = arb_series(v.D_sers[s].coeffs()[:K_hi]) + s_j
            r_ser = arb_series(v.r_sers[s].coeffs()[:K_hi])
        else:
            a_ser = v.D_sers[s] + s_j
            r_ser = v.r_sers[s]
        b_ser = r_ser * k_j
        ai_ser = a_ser.inv()
        MW, MZ, MW2, MWZ, MZ2, _, _, _ = angular_moments_v2(
            a_ser, b_ser, r_ser, nmax, K_hi, need_az=False)
        pW = [arb_poly(x.coeffs()) for x in MW]
        pZ = [arb_poly(x.coeffs()) for x in MZ]
        pW2 = [arb_poly(x.coeffs()) for x in MW2]
        pWZ = [arb_poly(x.coeffs()) for x in MWZ]
        pZ2 = [arb_poly(x.coeffs()) for x in MZ2]

        # Exact polynomial factorization of g_0 in mu at r2_prec (cancels 2^{L+L_r2}
        # before rounding/truncating, with zero amplification of Cauchy remainders).
        Ce_m = AeT * Ge_m; Co_m = AoT * Go_m
        ce_e = Ce_m.entries(); co_e = Co_m.entries()
        ce = [arb_poly(ce_e[p * Ku:(p + 1) * Ku]) for p in range(ne)]
        co = [arb_poly(co_e[p * Ku:(p + 1) * Ku]) for p in range(no)]

        He = []
        for q in range(n_ale + 1):
            acc = arb_poly()
            for p in range(ne): acc = acc + ce[p] * pW[q + p]
            for p in range(no): acc = acc + co[p] * pZ[q + p]
            He.append(acc)
        Ho = []
        for q in range(n_alo + 1):
            acc = arb_poly()
            for p in range(no): acc = acc + co[p] * pW[q + p + 1]
            for p in range(ne): acc = acc - ce[p] * pZ[q + p]
            Ho.append(acc)
        Fe_m = Be * polys_to_mat(He, K_prod)
        Fo_m = Bo * polys_to_mat(Ho, K_prod)

        # hW = int W_j (g_e^2 + g_o^2) dmu, hfe = int (W_j g_e + Z_j g_o)^2 dmu
        re_p = [arb_poly() for _ in range(2 * ne - 1)]
        for i in range(ne):
            re_p[2 * i] = re_p[2 * i] + ce[i] * ce[i]
            for j in range(i + 1, ne):
                re_p[i + j] = re_p[i + j] + (ce[i] * ce[j]) * 2
        ro_p = [arb_poly() for _ in range(2 * no - 1)]
        for i in range(no):
            ro_p[2 * i] = ro_p[2 * i] + co[i] * co[i]
            for j in range(i + 1, no):
                ro_p[i + j] = ro_p[i + j] + (co[i] * co[j]) * 2
        reo_p = [arb_poly() for _ in range(ne + no - 1)]
        for i in range(ne):
            for j in range(no):
                reo_p[i + j] = reo_p[i + j] + ce[i] * co[j]
        qe_p = mul_1m_u(re_p)    # coeff of mu^{2n}, n = 0..2*ne-1
        qo_p = mul_1m_u(ro_p)    # coeff of mu^{2(n+1)}, n = 0..2*no-1
        qeo_p = mul_1m_u(reo_p)  # coeff of mu^{2n+1}, n = 0..ne+no-1
        hW_hi = arb_poly(); hfe_hi = arb_poly()
        for n, qp in enumerate(qe_p):
            hW_hi = hW_hi + qp * pW[n]
            hfe_hi = hfe_hi + qp * pW2[n]
        for n, qp in enumerate(qo_p):
            hW_hi = hW_hi + qp * pW[n + 1]
            hfe_hi = hfe_hi + qp * pZ2[n + 1]
        for n, qp in enumerate(qeo_p):
            hfe_hi = hfe_hi + (qp * pWZ[n]) * 2

        if need_r2 and s < s_c2:
            mW_d = ser_list_to_mat(MW, K_hi)
            Wde_m = T_diag_e * mW_d; Wdo_m = T_diag_o * mW_d
        if need_r2 and s >= s_c2:
            pDW = [pW2[n] - pZ2[n] for n in range(nmax + 1)]
            pDZ = [pWZ[n] * 2 for n in range(nmax + 1)]
            Hwe = []
            for q in range(n_ale + 1):
                acc = arb_poly()
                for p in range(ne): acc = acc + ce[p] * pDW[q + p]
                for p in range(no): acc = acc + co[p] * pDZ[q + p]
                Hwe.append(acc)
            Hwo = []
            for q in range(n_alo + 1):
                acc = arb_poly()
                for p in range(no): acc = acc + co[p] * pDW[q + p + 1]
                for p in range(ne): acc = acc - ce[p] * pDZ[q + p]
                Hwo.append(acc)
            Wfe_m = Be * polys_to_mat(Hwe, K_prod)
            Wfo_m = Bo * polys_to_mat(Hwo, K_prod)

        ctx.prec = v.work_prec
        ds_s = v.ds_w[s]
        ac = (v.D_c[s] + s_j).lower(); bc = (k_j * v.cs[s]).lower()
        require(ac > 0 and bc > 0, f"subbox invalid ac/bc at s={s}")
        eta_a = (v.D_diff[s] / ac).upper()
        eta_b = (rho * v.ds[s] / v.cs[s]).upper()
        eta = (eta_a * eta_a + eta_b * eta_b).sqrt().upper()
        require(eta < 1, f"subbox Cauchy failed at s={s}")
        inv_c = (arb(1) / (1 - eta)).upper()
        b1 = min((arb(1) / ac).upper(), (y_sup_r2 * (2 / bc) * (bc / ac).asinh()).upper())
        b2_L = min((arb(1) / (ac * ac)).upper(), (y_sup_L * pi / (ac * bc)).upper())
        crem1 = cauchy_rem(inv_c * b1, rho, K_hi)
        crem2_L = cauchy_rem(inv_c * inv_c * b2_L, rho, K_hi)
        # Real-interval bounds on t in [-1, 1] (a_j >= al_s, b_j >= bl_s) for g_0-error terms
        al_s = aj_lo[s]; bl_s = (k_j * v.los[s]).lower()
        require(al_s > 0 and bl_s > 0, f"subbox invalid al/bl at s={s}")
        M1_s = min((arb(1) / al_s).upper(), (y_sup_r2 * (2 / bl_s) * (bl_s / al_s).asinh()).upper())
        M2_L = min((arb(1) / (al_s * al_s)).upper(), (y_sup_L * pi / (al_s * bl_s)).upper())

        a_tm = TM(arb_poly(a_ser.coeffs()), K_hi,
                  cauchy_rem((D_arb(v.cs[s]) + s_j + v.D_diff[s]).upper(), rho, K_hi)).trunc(Kf)
        ai_tm = TM(arb_poly(ai_ser.coeffs()), K_hi,
                   cauchy_rem(arb(1) / (ac * (1 - eta_a)), rho, K_hi)).trunc(Kf)
        if need_r2 and s >= s_c2:
            a_tms[s] = a_tm

        if need_r2 and s < s_c2:
            Wde = to_tms_mat(Wde_m, K_hi, Kf, tail_col_k, crem1)
            Wdo = to_tms_mat(Wdo_m, K_hi, Kf, tail_col_k, crem1)
            for i, l in enumerate(le):
                if s < (s_c1 if l == 1 else s_c2):
                    W_diag_sm[l][s] = Wde[i]
            for i, l in enumerate(lo):
                W_diag_sm[l][s] = Wdo[i]

        S_p = (S_ep + S_op).upper(); S_e = (S_ee + S_oe).upper()
        hW_e = (crem1 * (S_ep * S_ep + S_op * S_op)
                + M1_s * (2 * S_ep * S_ee + S_ee * S_ee + 2 * S_op * S_oe + S_oe * S_oe)).upper()
        hfe_e = (crem2_L * S_p * S_p + M2_L * (2 * S_p * S_e + S_e * S_e)).upper()
        hW_p = hW_hi * arb(1); hfe_p = hfe_hi * arb(1)
        hW = TM(hW_p, max(K_keep, hW_p.length()), hW_e).trunc(K_keep)
        hfe = TM(hfe_p, max(K_keep, hfe_p.length()), hfe_e).trunc(K_keep)
        ftot_s = _tm_int_prod(hW, ai_tm, ds_s)
        fe_s = hfe.int_full() * ds_s
        f0_sq_sub[s] = max(ftot_s.upper(), arb(0))
        f0_e_sq_acc += fe_s
        f0_o_sq_acc += ftot_s - fe_s
        afe0_sq_acc += _tm_int_prod(hfe, a_tm, ds_s)

        # f_{0,j,l} for l = 1..L_r2
        f_err = (crem1 * S_p + M1_s * S_e).upper()
        fe_tms = to_tms_mat(Fe_m, K_prod, K_keep, tail_col_p, f_err)
        fo_tms = to_tms_mat(Fo_m, K_prod, K_keep, tail_col_p, f_err)
        sum_lb = arb(0)
        for idx, l in enumerate(all_le):
            ft = fe_tms[idx]
            fs = _tm_int_sq(ft, ds_s)
            sum_lb += max(fs.lower(), arb(0))
            fsu = max(fs.upper(), arb(0))
            f0_l_sq[l] += fsu
            if l <= L:
                f0_le_tms[l][s] = ft
            else:
                qt = q_tail_l[l][s] * fsu
                f0_T_mid_sq += qt; f0_T_e_mid_sq += qt
        for idx, l in enumerate(all_lo):
            ft = fo_tms[idx]
            fs = _tm_int_sq(ft, ds_s)
            sum_lb += max(fs.lower(), arb(0))
            fsu = max(fs.upper(), arb(0))
            f0_l_sq[l] += fsu
            if l <= L:
                f0_le_tms[l][s] = ft
            else:
                qt = q_tail_l[l][s] * fsu
                f0_T_mid_sq += qt; f0_T_o_mid_sq += qt
        rem_s = max((f0_sq_sub[s] - sum_lb).upper(), arb(0))
        f0_gt_r2_sq_sub[s] = rem_s
        # L_r2 >= L2 + 2 ensures q_{L_r2+1, s} <= min(q_{L2+1, s}, q_{L2+2, s}), so T'_sigma <= T_sigma.
        qt_rem = q_tail_l[L_r2 + 1][s] * rem_s
        f0_T_mid_sq += qt_rem; f0_T_e_mid_sq += qt_rem; f0_T_o_mid_sq += qt_rem

        # w_{0,j} = R_j^2 g_0 on s >= s_c2 (all l = 1..L_r2)
        if need_r2 and s >= s_c2:
            b2_r2 = min((arb(1) / (ac * ac)).upper(), (y_sup_r2 * pi / (ac * bc)).upper())
            crem_d = cauchy_rem(2 * inv_c * inv_c * b2_r2, rho, K_hi)
            # On real J_s, |D_W|, |D_Z| <= |R_j|^2 <= (al_s^2 + bl_s^2 mu^2)^{-1}.
            Md_s = min((arb(1) / (al_s * al_s)).upper(), (y_sup_r2 * pi / (al_s * bl_s)).upper())
            w_err = (crem_d * S_p + Md_s * S_e).upper()
            we_tms = to_tms_mat(Wfe_m, K_prod, K_keep, tail_col_p, w_err)
            wo_tms = to_tms_mat(Wfo_m, K_prod, K_keep, tail_col_p, w_err)
            bm_s = arb(0); sum_w_lb = arb(0)
            for idx, l in enumerate(all_le):
                wt = we_tms[idx]
                ws = _tm_int_sq(wt, ds_s)
                sum_w_lb += max(ws.lower(), arb(0))
                if l <= L:
                    w0_le_tms[l][s] = wt
                else:
                    bm_s += v2._m_hi_cache[l][s] * max(ws.upper(), arb(0))
            for idx, l in enumerate(all_lo):
                wt = wo_tms[idx]
                ws = _tm_int_sq(wt, ds_s)
                sum_w_lb += max(ws.lower(), arb(0))
                if l <= L:
                    w0_le_tms[l][s] = wt
                else:
                    bm_s += v2._m_hi_cache[l][s] * max(ws.upper(), arb(0))
            br2_mid_sub[s] = bm_s.upper()
            al = aj_lo[s]; bl = (k_j * v.los[s]).lower()
            t1 = (f0_sq_sub[s] / (al * al)).upper()
            t2 = (2 * ds_s * (g0_half_sq[s] * pi / (2 * al**3 * bl)
                              + g0_l2_sq[s] * 16 / (bl ** 4))).upper()
            w_rem = max((min(t1, t2) - sum_w_lb).upper(), arb(0))
            br2_tail_sub[s] = (v2._m_hi_cache[L_r2 + 1][s] * w_rem).upper()
    ctx.cap = old_cap

    # Per-l Q_l f_{0,j,l}, T'_l^{1/2} f_{0,j,l}, U^* f_{0,j}, and (if need_r2) Ud, br2_le, U^* w_{0,j}
    q_gal = pt["q_gal"]; q_inact = mac["q_inact"]
    Qf0_n = {}; b_l_f0 = {}; Ud_sm = {}; Ud_x1_0 = {}; Ud_x1_1 = {}; br2_l = {}
    Uf_e = arb_mat(vw["Ne"], 1); Uf_o = arb_mat(vw["No"], 1)
    e_Uf_e_sq = arb(0); e_Uf_o_sq = arb(0)
    Uw_e = arb_mat(vw["Ne"], 1); Uw_o = arb_mat(vw["No"], 1)
    e_Uw_e_sq = arb(0); e_Uw_o_sq = arb(0)
    Uv_e = arb_mat(vw["Ne"], 1); Uv_o = arb_mat(vw["No"], 1)
    e_Uv_e_sq = arb(0); e_Uv_o_sq = arb(0)
    for l in range(1, L + 1):
        sec = v.secs[l]; N = sec["N"]
        is_e = (l % 2 == 1)
        s_cl = s_c1 if l == 1 else s_c2
        wl = arb(l * (l + 1) - 1)
        alpha = arb_mat(N, 1); row = 0
        qf_sq = arb(0); bf_sq = arb(0); br_sq = arb(0)
        for idx_i, i in enumerate(range(sec["start_i"], sec["end_i"])):
            d = sec["degs"][idx_i]
            subs = v.gal_to_subs[i]
            fi_sq = sum((_tm_int_sq(f0_le_tms[l][s], v.ds_w[s]) for s in subs), arb(0))
            pi_sq = arb(0)
            for k in range(d + 1):
                acc = arb(0)
                for s in subs:
                    ep = TM(arb_poly(v.E_sub[(i, s)][k]), d + 1, arb(0))
                    acc += _tm_int_prod(ep, f0_le_tms[l][s], v.ds_w[s])
                alpha[row, 0] = acc; row += 1
                pi_sq += acc * acc
            qi = max((fi_sq - pi_sq).upper(), arb(0))
            qf_sq += qi
            bf_sq += sec["rho_gal"][i] * qi
            qti = q_gal[(l, i)] * qi
            f0_T_mid_sq += qti
            if is_e: f0_T_e_mid_sq += qti
            else: f0_T_o_mid_sq += qti
            if need_r2 and i >= i_c2:
                wi_sq = sum((_tm_int_sq(w0_le_tms[l][s], v.ds_w[s]) for s in subs), arb(0))
                pw_sq = arb(0)
                for k in range(d + 1):
                    acc = arb(0)
                    for s in subs:
                        ep = TM(arb_poly(v.E_sub[(i, s)][k]), d + 1, arb(0))
                        acc += _tm_int_prod(ep, w0_le_tms[l][s], v.ds_w[s])
                    pw_sq += acc * acc
                br_sq += sec["rho_gal"][i] * max((wi_sq - pw_sq).upper(), arb(0))
        require(row == N, "alpha row mismatch")
        for s in range(ns):
            if (l, s) in v.rho_inact:
                fs = max(_tm_int_sq(f0_le_tms[l][s], v.ds_w[s]).upper(), arb(0))
                qf_sq += fs
                bf_sq += v.rho_inact[(l, s)] * fs
                qts = q_inact[(l, s)] * fs
                f0_T_mid_sq += qts
                if is_e: f0_T_e_mid_sq += qts
                else: f0_T_o_mid_sq += qts
                if need_r2 and s >= s_c2:
                    br_sq += v.rho_inact[(l, s)] * max(_tm_int_sq(w0_le_tms[l][s], v.ds_w[s]).upper(), arb(0))
        Qf0_n[l] = qf_sq.sqrt().upper()
        b_l_f0[l] = bf_sq.sqrt().upper()

        # U_l^* f_{0,j,l} on all of mid
        af_v, ef_v = _u_star_tm(sec, f0_le_tms[l], v.ds_w, 0, ns, Ku)
        if is_e:
            o = off_e[l]
            for j in range(N): Uf_e[o + j, 0] = af_v[j, 0]
            e_Uf_e_sq += ef_v * ef_v
        else:
            o = off_o[l]
            for j in range(N): Uf_o[o + j, 0] = af_v[j, 0]
            e_Uf_o_sq += ef_v * ef_v

        if need_r2:
            br2_l[l] = br_sq.sqrt().upper()
            # d_l = R_G^{-T} alpha - c_{0, j, l}
            ctx.prec = 192
            dl = sec["R_G"].transpose().solve(alpha) - c0_blk[l]
            ctx.prec = v.work_prec
            dl_n = col_norm_ub(dl)
            q0_d = quad_form_ub(dl, sec["Q0"])
            r0_k = (pi / (cD * k_j) * (arb(2 * l + 1) / 4) * arb(l + 1) / (arb(l) * v.r1 * v.r1)).upper()
            if s_j > 0:
                r0_k = min(r0_k, (v.r1 / (s_j * s_j)).upper())
            ud_sq = q0_d * r0_k
            ux0_sq = (q0_d * wl * arb(2 * l + 2) / (arb(2 * l + 1) * v.r1 * k1 * k1)).upper()
            ux1_sq = arb(0)
            for s in range(s_c2):
                ud_tm = _tm_from_vec(sec, dl, dl_n, s, Ku)
                if s < s_cl:
                    ud2 = _tm_sum_prod([(ud_tm, ud_tm)], 16)
                    ud_sq += max(_tm_int_prod(ud2, W_diag_sm[l][s], v.ds_w[s]).upper(), arb(0)) / aj_lo[s]
                ux_s = (wl * max(_tm_int_sq(ud_tm, v.ds_w[s]).upper(), arb(0)) / (k1 * v.los[s]) ** 2).upper()
                if s < s_c1:
                    ux0_sq += ux_s
                else:
                    ux1_sq += ux_s
            Ud_sm[l] = ud_sq.sqrt().upper()
            Ud_x1_0[l] = ux0_sq.sqrt().upper()
            Ud_x1_1[l] = ux1_sq.sqrt().upper()

            # U_l^* (1_{[r_c2, r_cut]} w_{0,j,l}) and U_l^* (1_{[r_c2, r_cut]} (f_{0,j,l} - a_j w_{0,j,l}))
            # (using i k_j xi_z R_j^2 = R_j - a_j R_j^2 for 2nd-order k-drift).
            aw_v, ew_v = _u_star_tm(sec, w0_le_tms[l], v.ds_w, s_c2, ns, Ku)
            v_tms = [None] * s_c2 + [
                f0_le_tms[l][s].sub(_tm_sum_prod([(a_tms[s], w0_le_tms[l][s])], K_keep))
                for s in range(s_c2, ns)
            ]
            av_v, ev_v = _u_star_tm(sec, v_tms, v.ds_w, s_c2, ns, Ku)
            if is_e:
                o = off_e[l]
                for j in range(N):
                    Uw_e[o + j, 0] = aw_v[j, 0]
                    Uv_e[o + j, 0] = av_v[j, 0]
                e_Uw_e_sq += ew_v * ew_v
                e_Uv_e_sq += ev_v * ev_v
            else:
                o = off_o[l]
                for j in range(N):
                    Uw_o[o + j, 0] = aw_v[j, 0]
                    Uv_o[o + j, 0] = av_v[j, 0]
                e_Uw_o_sq += ew_v * ew_v
                e_Uv_o_sq += ev_v * ev_v

    # Single-vector residuals and scalar s_{0,j}, d_{0,j}, d_{k,0,j}
    e_Uf_e = e_Uf_e_sq.sqrt().upper(); e_Uf_o = e_Uf_o_sq.sqrt().upper()
    c0j_n = col_norm_ub(c0j); y0j_n = col_norm_ub(y0j)
    rho_e_j = vw["Ge"] * c0j - Uf_e
    rho_o_j = -(vw["Go"] * y0j + Uf_o)
    s0_j = ((c0j.transpose() * rho_e_j)[0, 0] + (y0j.transpose() * rho_o_j)[0, 0]
            + arb(0, (c0j_n * e_Uf_e + y0j_n * e_Uf_o).upper()))
    d0_j = f0_e_sq_acc - f0_o_sq_acc
    dk0_j = (arb(2) / k_j) * ((c0j.transpose() * Uf_e)[0, 0]
                              + arb(0, (c0j_n * e_Uf_e).upper()) - afe0_sq_acc)
    require(s0_j.is_finite() and d0_j.is_finite() and dk0_j.is_finite(), "non-finite s0/d0/dk0")
    rho_o_j_n = (col_norm_ub(rho_o_j) + e_Uf_o).upper()
    qp_glo_s = pt["qp_glo"].sqrt()
    qp_rho_j_n = (col_norm_ub(pt["QpT"] * (rho_e_j + pt["XT"] * rho_o_j)) / qp_glo_s
                  + e_Uf_e + pt["X_norm"] * e_Uf_o).upper()

    # Outer & drift quadratic forms for (c0j, y0j)
    def pj_sum(Me, Mo):
        return (quad_form_ub(c0j, Me).sqrt() + quad_form_ub(y0j, Mo).sqrt()).upper()
    a_rc = mac["a_rc"]
    pj_e0 = pj_sum(pt["E0_ee"], pt["E0_oo"])
    pj_e1 = pj_sum(pt["E1_ee"], pt["E1_oo"])
    pj_az_sq = (quad_form_ub(c0j, pt["AZ_ee"]) + quad_form_ub(y0j, pt["AZ_oo"])).upper()
    pj_f0e = pj_sum(pt["F0e_ee"], pt["F0e_oo"])
    pj_f0o = pj_sum(pt["F0o_ee"], pt["F0o_oo"])
    c0_out_r2 = (quad_form_ub(c0j, pt["R2out_ee"]) + quad_form_ub(y0j, pt["R2out_oo"])).upper()
    pinf_c0 = quad_form_ub(c0j, vw["Pinf_e"]) + quad_form_ub(y0j, vw["Pinf_o"])
    c0_inf_r2 = (pinf_c0 / (a_rc * a_rc)).upper()
    c0_inf_W = (pinf_c0 / a_rc).upper()
    c0_out_W = (quad_form_ub(c0j, pt["E0_ee"]) + quad_form_ub(y0j, pt["E0_oo"])).upper()
    c0_sq_lb = quad_form(c0j, arb_mat_eye(vw["Ne"])).lower()
    c0_qp = (col_norm_ub(pt["QpT"] * c0j) / qp_glo_s).upper()

    out = {
        "has_r2": need_r2,
        "k_j": k_j, "s_j": s_j, "kap_j": kap_j, "t_j": t_j, "aj_lo": aj_lo, "aj_hi": aj_hi,
        "f0_sq_sub": f0_sq_sub,
        "s0_j": s0_j, "d0_j": d0_j, "dk0_j": dk0_j, "d0_mid": d0_j.lower(),
        "rho_o_j_n": rho_o_j_n, "qp_rho_j_n": qp_rho_j_n,
        "pj_e0": pj_e0, "pj_e1": pj_e1, "pj_az_sq": pj_az_sq, "pj_az": pj_az_sq.sqrt().upper(),
        "pj_f0e": pj_f0e, "pj_f0o": pj_f0o,
        "c0_out_r2": c0_out_r2, "c0_inf_r2": c0_inf_r2, "c0_inf_W": c0_inf_W, "c0_out_W": c0_out_W,
        "c0_sq_lb": c0_sq_lb, "c0_qp": c0_qp,
        "f0_e_sq": max(f0_e_sq_acc.upper(), arb(0)),
        "afe0_sq": max(afe0_sq_acc.upper(), arb(0)),
        "f0_T_mid": max(f0_T_mid_sq.upper(), arb(0)).sqrt().upper(),
        "f0_T_e_mid": max(f0_T_e_mid_sq.upper(), arb(0)).sqrt().upper(),
        "f0_T_o_mid": max(f0_T_o_mid_sq.upper(), arb(0)).sqrt().upper(),
    }
    if need_r2:
        g0_x0_r1_sq = arb(0); g0_x1_r1_sq = arb(0)
        for l in range(1, L + 1):
            q0_c = quad_form_ub(c0_blk[l], v.secs[l]["Q0"])
            fac_r2 = (arb(2 * l + 2) / (arb(2 * l + 1) * v.r1 * k1 * k1)).upper()
            g0_x0_r1_sq += q0_c * fac_r2
            g0_x1_r1_sq += arb(l * (l + 1) - 1) * q0_c * fac_r2
        g0_x0_sub = [arb(0)] * ns; g0_x1_sub = [arb(0)] * ns
        for s in range(ns):
            inv_b2 = (arb(1) / (k1 * v.los[s]) ** 2).upper()
            ds_s = v.ds_w[s]
            a0 = arb(0); a1 = arb(0)
            for l in range(1, L + 1):
                gs = max(_tm_int_sq(g0[l][s], ds_s).upper(), arb(0))
                a0 += gs
                a1 += arb(l * (l + 1) - 1) * gs
            g0_x0_sub[s] = (a0 * inv_b2).upper()
            g0_x1_sub[s] = (a1 * inv_b2).upper()

        e_Uw_e = e_Uw_e_sq.sqrt().upper(); e_Uw_o = e_Uw_o_sq.sqrt().upper()
        Uw_u_vec = Uw_e + pt["XT"] * Uw_o
        e_Uw_u = (e_Uw_e + pt["X_norm"] * e_Uw_o).upper()
        Uw_u_vnorm = col_norm_ub(Uw_u_vec)
        Uw_u_norm = (Uw_u_vnorm + e_Uw_u).upper()
        qp_Uw_u_norm = (col_norm_ub(pt["QpT"] * Uw_u_vec) / qp_glo_s + e_Uw_u).upper()
        Uw_u_sinv = quad_form_ub(Uw_u_vec, pt["_t1_cache"]["STS_up"]).sqrt().upper()
        Uw_wo_norm = (col_norm_ub(Uw_o) + e_Uw_o).upper()
        e_Uv_e = e_Uv_e_sq.sqrt().upper(); e_Uv_o = e_Uv_o_sq.sqrt().upper()
        Uv_u_vec = Uv_e + pt["XT"] * Uv_o
        e_Uv_u = (e_Uv_e + pt["X_norm"] * e_Uv_o).upper()
        qp_Uv_u_norm = (col_norm_ub(pt["QpT"] * Uv_u_vec) / qp_glo_s + e_Uv_u).upper()
        Uv_wo_norm = (col_norm_ub(Uv_o) + e_Uv_o).upper()
        b_gtr2_f0 = sum((v2._m_hi_cache[L_r2 + 1][s] * f0_gt_r2_sq_sub[s] for s in range(ns)), arb(0)).sqrt().upper()
        f0_gt_r2_n = sum(f0_gt_r2_sq_sub, arb(0)).sqrt().upper()
        f0_l_n = {l: f0_l_sq[l].sqrt().upper() for l in range(1, L_r2 + 1)}
        br2_le = sum((br2_l[l] ** 2 for l in range(1, L + 1)), arb(0)).sqrt().upper()
        out.update({
            "g0_x0_r1_sq": g0_x0_r1_sq.upper(), "g0_x1_r1_sq": g0_x1_r1_sq.upper(),
            "g0_x0_sub": g0_x0_sub, "g0_x1_sub": g0_x1_sub,
            "Qf0_n": Qf0_n, "b_l_f0": b_l_f0, "Ud_sm": Ud_sm,
            "Ud_x1_0": Ud_x1_0, "Ud_x1_1": Ud_x1_1,
            "f0_l_n": f0_l_n, "f0_gt_r2_n": f0_gt_r2_n, "b_gtr2_f0": b_gtr2_f0,
            "br2_l": br2_l, "br2_le": br2_le,
            "br2_mid_sub": br2_mid_sub, "br2_tail_sub": br2_tail_sub,
            "Uw_u_norm": Uw_u_norm, "Uw_u_vnorm": Uw_u_vnorm, "qp_Uw_u_norm": qp_Uw_u_norm,
            "e_Uw_u": e_Uw_u, "Uw_u_sinv": Uw_u_sinv, "Uw_wo_norm": Uw_wo_norm,
            "qp_Uv_u_norm": qp_Uv_u_norm, "Uv_wo_norm": Uv_wo_norm,
        })
    out["cpu"] = time.process_time() - t0
    return out


def _parity_sum(vals_e: arb, vals_o: arb) -> arb:
    return (vals_e * vals_e + vals_o * vals_o).sqrt().upper()


def sv_subbox_bounds(v2, pt: dict, mac: dict, sv: dict, bx: dict, gam2: arb,
                     ds_j: arb, dk_j: arb,
                     loc_corners: list[tuple[arb, arb]] | None = None) -> dict:
    """Rigorous single-vector sub-box drift, residuals, and Schur-complement sign
    bounds for mu_1 on conv(loc_corners) subset [0, ds_j] x [0, dk_j] (local offsets
    (t', kap') from (s_j, k_j)), assuming S_F|_{V_1} >= gam2 > 0 on the target set.
    If mu_pos_lb > 0 then S_F' > 0 (hence mu_1 > 0); if mu_neg_ub < 0 then mu_1 < 0."""
    ctx.prec = v2.ver.work_prec
    tc = pt["_t1_cache"]; ns = v2.ver.n_sub
    k1 = pt["k"]; k_j = sv["k_j"]
    require(gam2.is_finite() and gam2 > 0, "gam2 must be > 0")
    require(ds_j.is_finite() and dk_j.is_finite() and ds_j >= 0 and dk_j >= 0, "negative subbox width")
    require(sv["kap_j"] + dk_j <= bx["dk"] and sv["t_j"] + ds_j <= bx["ds"],
            "subbox exceeds macro box")
    if loc_corners is None:
        loc_corners = [(arb(0), arb(0)), (ds_j, arb(0)), (arb(0), dk_j), (ds_j, dk_j)]
    require(len(loc_corners) >= 1, "empty loc_corners")
    for tp, kp in loc_corners:
        require(tp >= 0 and tp <= ds_j and kp >= 0 and kp <= dk_j, "loc_corner outside subbox")

    rk_j = (dk_j / k_j).upper() if not dk_j.is_zero() else arb(0)
    rk_1 = (dk_j / k1).upper() if not dk_j.is_zero() else arb(0)
    require(rk_j.is_finite() and rk_1.is_finite(), "non-finite rk_j")
    ds_j2 = (ds_j * ds_j).upper()
    _, s_c2, _ = mac["s_c"]
    aj_lo = sv["aj_lo"]; aj_hi = sv["aj_hi"]; a1_lo = pt["a1_lo"]
    f0_sub = sv["f0_sq_sub"]; q_max_sub = pt["q_max_sub"]
    has_r2 = sv["has_r2"]

    df0_mid_sq = arb(0); adf0_mid_sq = arb(0); dr2_g0_sq = arb(0)
    d0_err_mid = arb(0); df0_T_mid_sq = arb(0)
    f0_ts_lo_sq = arb(0); f0_ts_sq = arb(0); f0_t2_hi_sq = arb(0); f0_k_rem_sq = arb(0)
    his = v2.ver.his
    ds_drift_f = 0.0; dk_drift_f = 0.0
    rk_jf = float(rk_j)
    for s in range(ns):
        al = aj_lo[s]
        ap = (al + ds_j).lower()
        require(ap > 0, "nonpositive a_j + ds_j")
        es = (ds_j / ap).upper() if not ds_j.is_zero() else arb(0)
        require(es.is_finite(), "non-finite eta_s")
        eta_s = max(es, rk_j)
        fac = eta_s * eta_s
        fs = f0_sub[s]
        df0_mid_sq += fac * fs
        adf0_mid_sq += (aj_hi[s] + ds_j) * fac * fs
        df0_T_mid_sq += q_max_sub[s] * fac * fs
        ts_term = (ds_j2 / ap) * fs
        f0_ts_sq += ts_term
        if s < s_c2:
            f0_ts_lo_sq += ts_term
            if has_r2:
                f0_k_rem_sq += (k1 * his[s]) * fs
        else:
            dr2_g0_sq += fac * fs
            if has_r2:
                f0_t2_hi_sq += (ds_j2 * fac / a1_lo[s]) * fs
                f0_k_rem_sq += fac * (k1 * his[s]) * fs
        if has_r2:
            d0_dir = (2 * eta_s * fs).upper()
            d0_ibp = (2 * (eta_s + rk_j) * fs.sqrt() * sv["g0_x1_sub"][s].sqrt()
                      + (4 * eta_s + 2 * rk_j) * sv["g0_x0_sub"][s]).upper()
            require(d0_dir.is_finite() and d0_ibp.is_finite(), "non-finite d0_err")
            d0_err_mid += min(d0_dir, d0_ibp)
        fsf = float(fs); esf = float(es)
        ds_drift_f += esf * fsf
        dk_drift_f += rk_jf * fsf

    df0_T_mid = df0_T_mid_sq.sqrt().upper()
    dr2_g0_n = dr2_g0_sq.sqrt().upper()
    f0_ts = f0_ts_sq.sqrt().upper()
    f0_T_j = ((sv["f0_T_mid"] + df0_T_mid) ** 2 + sv["pj_f0e"] ** 2 + sv["pj_f0o"] ** 2).sqrt().upper()
    f0_T_e = ((sv["f0_T_e_mid"] + df0_T_mid) ** 2 + sv["pj_f0e"] ** 2).sqrt().upper()
    f0_T_o = ((sv["f0_T_o_mid"] + df0_T_mid) ** 2 + sv["pj_f0o"] ** 2).sqrt().upper()

    Xn = pt["X_norm"]; ho_lo = bx["ho_lo"]
    w_e_s = (mac["wee_only_ub"] + bx["eee_ub"]).sqrt().upper()
    w_o_s = (mac["woo_ub"] + bx["eoo_ub"]).sqrt().upper()
    dr_s_e1 = min((ds_j * tc["e1e_s"] * sv["pj_e1"]).upper(), (w_e_s * f0_ts).upper())
    dr_s_o1 = min((ds_j * tc["e1o_s"] * sv["pj_e1"]).upper(), (w_o_s * f0_ts).upper())
    dr_s_u = (dr_s_e1 + Xn * dr_s_o1).upper()
    dr_s_o = dr_s_o1
    if has_r2 and not ds_j.is_zero():
        f0_ts_lo = f0_ts_lo_sq.sqrt().upper()
        f0_t2_hi = f0_t2_hi_sq.sqrt().upper()
        rem_t_e = (w_e_s * f0_ts_lo + min((ds_j * tc["e1e_s"] * dr2_g0_n).upper(),
                                          (mac["wee_only_ub"].sqrt() * f0_t2_hi).upper())).upper()
        rem_t_o = (w_o_s * f0_ts_lo + min((ds_j * tc["e1o_s"] * dr2_g0_n).upper(),
                                          (mac["woo_ub"].sqrt() * f0_t2_hi).upper())).upper()
        dr_s_o = min(dr_s_o, (ds_j * sv["Uw_wo_norm"] + rem_t_o).upper())
        dr_s_u = min(dr_s_u, (ds_j * sv["qp_Uw_u_norm"] + rem_t_e + Xn * rem_t_o).upper())

    dr_k_o = (rk_1 * tc["azo_s"] * sv["pj_az"]).upper()
    dr_k_u = (rk_1 * (tc["aze_s"] + Xn * tc["azo_s"]) * sv["pj_az"]).upper()
    if has_r2 and not dk_j.is_zero():
        f0_kr = f0_k_rem_sq.sqrt().upper()
        dr_k_o2 = (rk_j * sv["Uv_wo_norm"] + rk_1 * tc["azo_s"] * f0_kr).upper()
        dr_k_u2 = (rk_j * sv["qp_Uv_u_norm"] + rk_1 * (tc["aze_s"] + Xn * tc["azo_s"]) * f0_kr).upper()
        require(dr_k_o2.is_finite() and dr_k_u2.is_finite(), "non-finite dr_k2")
        dr_k_o = min(dr_k_o, dr_k_o2)
        dr_k_u = min(dr_k_u, dr_k_u2)
    require(dr_s_o.is_finite() and dr_s_u.is_finite()
            and dr_k_o.is_finite() and dr_k_u.is_finite(), "non-finite drift")
    dr_o = (tc["e0o_s"] * sv["pj_e0"] + dr_s_o + dr_k_o).upper()
    dr_u = ((tc["e0e_s"] + Xn * tc["e0o_s"]) * sv["pj_e0"] + dr_s_u + dr_k_u).upper()

    res_X = (tc["e0o_s"] * tc["e0e_s"]
             + bx["ds"] * tc["e1o_s"] * tc["e1e_s"]
             + bx["rk"] * tc["azo_s"] * tc["aze_s"]
             + bx["eoo_ub"] * Xn + pt["r_X"]).upper()
    y_norm = (res_X / ho_lo).upper()
    res_y0_j = (sv["rho_o_j_n"] + dr_o).upper()
    sn_c0_j = (sv["qp_rho_j_n"] + dr_u + y_norm * res_y0_j).upper()

    rem_s0 = (f0_ts_sq + rk_1 * rk_1 * sv["pj_az_sq"] + sv["pj_e0"] ** 2).upper()
    s0_j = sv["s0_j"]; d0_j = sv["d0_j"]; dk0_j = sv["dk0_j"]
    s0_los = [(s0_j + tp * d0_j + kp * dk0_j - rem_s0).lower() for tp, kp in loc_corners]
    s0_his = [(s0_j + tp * d0_j + kp * dk0_j + rem_s0).upper() for tp, kp in loc_corners]
    require(all(x.is_finite() for x in s0_los) and all(x.is_finite() for x in s0_his), "non-finite s0")
    s0_lo = min(s0_los); s0_hi = max(s0_his)

    b0_j = (res_y0_j / ho_lo).upper()
    t0_e = (f0_T_e + bx["ztez_ub"].sqrt() * b0_j).upper()
    beta_F = (sn_c0_j + (bx["tvw_s"] + y_norm * bx["ro_s"]) * t0_e).upper()
    mu_pos_lb = (s0_lo - t0_e * t0_e - beta_F * beta_F / gam2).lower()
    dy_num = (res_y0_j + bx["wtow_ub"].sqrt() * f0_T_o).upper()
    mu_neg_ub = (s0_hi + f0_T_o * f0_T_o + dy_num * dy_num / ho_lo).upper()
    require(mu_pos_lb.is_finite() and mu_neg_ub.is_finite(), "non-finite mu sign bounds")

    return {
        "mu_pos_lb": mu_pos_lb, "mu_neg_ub": mu_neg_ub,
        "res_y0_j": res_y0_j, "sn_c0_j": sn_c0_j, "f0_T_j": f0_T_j,
        "df0_mid_sq": df0_mid_sq, "adf0_mid_sq": adf0_mid_sq,
        "dr2_g0_n": dr2_g0_n, "df0_T_mid": df0_T_mid, "d0_err_mid": d0_err_mid,
        "w_o_s": w_o_s,
        "drift_s": ds_drift_f + float(dr_s_u) + float(dr_s_o),
        "drift_k": dk_drift_f + float(dr_k_u) + float(dr_k_o),
    }


def check_endpoint_subbox(v2, pt: dict, mac: dict, sv: dict, bx: dict, gam2: arb,
                          corners: list[tuple[arb, arb]], ds_j: arb, dk_j: arb,
                          sb: dict | None = None,
                          lo_gap: arb | None = None) -> tuple[bool, dict]:
    """Certify d_lam mu_1 > 0 and d_k mu_1 > 0 at every zero in
    [k_j, k_j + dk_j] x [s_j, s_j + ds_j] (where S_F|_{V_1} >= gam2 > 0).
    When lo_gap is provided (a previously certified lower bound -L_o >= lo_gap
    on S_o), s_j > nu_0 - lo_gap certifies d_k mu_1 > 0 directly via
    <f_o, (-L_o + lambda) f_o> >= (lo_gap + lambda) ||f_o||^2 > 0 (f_o != 0)."""
    require(sv["has_r2"], "check_endpoint_subbox requires sv with need_r2=True")
    ctx.prec = v2.ver.work_prec
    v = v2.ver
    L = pt["vw"]["L"]; L_r2 = mac["L_r2"]
    s_c1, s_c2, s_c3 = mac["s_c"]
    f0_sub = sv["f0_sq_sub"]

    # 1. Sub-box resolvent drift and single-vector residuals
    if sb is None:
        sb = sv_subbox_bounds(v2, pt, mac, sv, bx, gam2, ds_j, dk_j)
    df0_n = (sb["df0_mid_sq"] + sv["c0_out_r2"]).sqrt().upper()
    adf0_mid_sq = sb["adf0_mid_sq"]
    dr2_g0_n = sb["dr2_g0_n"]
    df0_T_mid = sb["df0_T_mid"]
    d0_err_mid = sb["d0_err_mid"]
    f0_T_j = sb["f0_T_j"]

    # 2. Solve eigenvector contraction with sub-box (c_{0,j}, y_{0,j}) residuals
    ee, emsg = v2._bound_eig_err(
        pt, bx, gam2, corners,
        sv_res=(sb["res_y0_j"], sb["sn_c0_j"], f0_T_j),
    )
    if ee is None:
        return False, {"reason": emsg, "f0_T_j": float(f0_T_j),
                       "drift_s": sb["drift_s"], "drift_k": sb["drift_k"]}
    u = ee["u"]; u_rem = ee["u_rem"]; wo = ee["wo"]; hp = ee["hp"]
    Xn = pt["X_norm"]
    v_ub = (Xn * u + wo).upper()

    # 3. d_k mu_1: ||h_e||^2 - ||a^{1/2} f_e||^2 > 0
    afe0 = ((sv["afe0_sq"] + ds_j * sv["f0_e_sq"]).sqrt()
            + (adf0_mid_sq + sv["c0_out_W"]).sqrt()).upper()
    w_u = (mac["wee_ub"] + bx["eee_ub"] + Xn * Xn * bx["eoo_ub"]).sqrt().upper()
    w_o = sb["w_o_s"]
    af_p = (pt["rho_max"].sqrt() * hp).upper()
    afe_ub = (afe0 + w_u * u + w_o * wo + af_p).upper()
    he_sq_lb = (mac["glo_e"] * (sv["c0_sq_lb"] - 2 * sv["c0_qp"] * u)).lower()
    dk_gap = (he_sq_lb - afe_ub * afe_ub).lower()
    dk_analytic = False
    if lo_gap is not None:
        require(lo_gap.is_finite() and lo_gap > 0, "bad lo_gap")
        if sv["k_j"] > 0 and sv["s_j"] > v.nu0 - lo_gap:
            dk_analytic = True

    # 4. Per-l small-r residual helpers (using parity orthogonality under |R|^2)
    Qf = sv["Qf0_n"]; fl = sv["f0_l_n"]; fgt = sv["f0_gt_r2_n"]; Ud = sv["Ud_sm"]
    def res_q(pc, ls):
        se = sum((pc[l] * Qf[l] for l in ls if l % 2 == 1), arb(0))
        so = sum((pc[l] * Qf[l] for l in ls if l % 2 == 0), arb(0))
        return _parity_sum(se, so)
    def res_gtL(pc):
        se = sum((pc[l] * fl[l] for l in range(L + 1, L_r2 + 1) if l % 2 == 1), arb(0))
        so = sum((pc[l] * fl[l] for l in range(L + 1, L_r2 + 1) if l % 2 == 0), arb(0))
        return (_parity_sum(se, so) + pc["gt"] * fgt).upper()

    ls_1L = list(range(1, L + 1)); ls_2L = list(range(2, L + 1))
    ud1 = Ud[1]
    ud2L = _parity_sum(sum((Ud[l] for l in ls_2L if l % 2 == 1), arb(0)),
                       sum((Ud[l] for l in ls_2L if l % 2 == 0), arb(0)))

    # Shell 0: (0, r_c1)
    A0 = mac["csm_0_all"].sqrt().upper()
    B0 = (ud1 + ud2L + res_q(mac["pc_0"], ls_1L) + res_gtL(mac["pc_0"]) + A0 * df0_n).upper()

    # Per-sector h_l^perp <= h0_l + ha_l * ||df|| (using ||1_{(0, r_1)} f|| <= sqrt(c0_out_r2) + B0 + A0 * ||df||)
    b_dglo = (bx["tvw_s"] * u + bx["ro_s"] * wo).upper()
    f0_r1 = sv["c0_out_r2"].sqrt().upper()
    h0_l = {}; ha_l = {}
    for l in range(1, L + 1):
        b_inf = (mac["eps_inf_l"][l] * sv["c0_inf_W"]).sqrt()
        c0l = mac["c_l_0"][l]
        h0 = (sv["b_l_f0"][l] + df0_T_mid + b_inf + b_dglo + mac["c_l_mid"][l] * hp + c0l * (f0_r1 + B0)).upper()
        ha = (c0l * A0).upper()
        if h0 >= hp:
            h0_l[l] = hp; ha_l[l] = arb(0)
        else:
            h0_l[l] = h0; ha_l[l] = ha

    def perp_1L_bound(beta_grp, beta_l_dict, ls):
        """Return (a_coef, b_coef) bounding ||1_{shell} R g_J^perp|| <= a * ||df|| + b."""
        b_grp = (beta_grp.sqrt() * hp).upper()
        be = sum((beta_l_dict[l].sqrt() * h0_l[l] for l in ls if l % 2 == 1), arb(0))
        bo = sum((beta_l_dict[l].sqrt() * h0_l[l] for l in ls if l % 2 == 0), arb(0))
        ae = sum((beta_l_dict[l].sqrt() * ha_l[l] for l in ls if l % 2 == 1), arb(0))
        ao = sum((beta_l_dict[l].sqrt() * ha_l[l] for l in ls if l % 2 == 0), arb(0))
        # sqrt((be + ae x)^2 + (bo + ao x)^2) <= sqrt(be^2 + bo^2) + sqrt(ae^2 + ao^2) x (Minkowski!)
        b_per = _parity_sum(be, bo)
        a_per = _parity_sum(ae, ao)
        if b_per + a_per * arb(1) / 10 < b_grp:
            return a_per, b_per
        return arb(0), b_grp

    # S_inv-preconditioned ||1_{shell} R U_e u||
    e1_1_s12, e1_e_s23, e1_o_s23, e1_e_s3i, e1_o_s3i = mac["e1"]
    se_1_s12, se_e_s23, se_e_s3i = mac["se"]
    u1_s12 = min((e1_1_s12 * u).upper(), (se_1_s12 * hp + e1_1_s12 * u_rem).upper())
    ue_s23 = min((e1_e_s23 * u).upper(), (se_e_s23 * hp + e1_e_s23 * u_rem).upper())
    ue_s3i = min((e1_e_s3i * u).upper(), (se_e_s3i * hp + e1_e_s3i * u_rem).upper())

    # Shell 1: [r_c1, r_c2)
    a1_k = mac["csm_12_2p"].sqrt().upper()
    a1_p, b1_p = perp_1L_bound(mac["beta_1_s12"], {1: mac["beta_1_s12"]}, [1])
    A1 = (a1_k + a1_p).upper()
    B1 = (u1_s12 + b1_p + ud2L + res_q(mac["pc_12"], ls_2L) + res_gtL(mac["pc_12"]) + a1_k * df0_n).upper()

    # Shell 2: [r_c2, r_c3)
    a2_k = mac["csm_23_gtL"].sqrt().upper()
    a2_p, b2_p = perp_1L_bound(mac["beta_1L_s23"], mac["beta_l_s23"], ls_1L)
    b2_lo = _parity_sum(ue_s23, (e1_o_s23 * v_ub).upper())
    A2 = (a2_k + a2_p).upper()
    B2 = (b2_lo + b2_p + res_gtL(mac["pc_23"]) + a2_k * df0_n).upper()

    # Shell 3: [r_c3, inf)
    a3_p, b3_p1 = perp_1L_bound(mac["beta_1L_s3i"], mac["beta_l_s3i"], ls_1L)
    b3_lo = _parity_sum(ue_s3i, (e1_o_s3i * v_ub).upper())
    b3_gt = (mac["beta_gtL_s3i"].sqrt() * hp).upper()
    # Compare combined CS sqrt(beta_1L + beta_gtL)*hp vs (b3_p1 + b3_gt)
    b3_comb = ((mac["beta_1L_s3i"] + mac["beta_gtL_s3i"]).sqrt() * hp).upper()
    if b3_p1 + b3_gt + a3_p * arb(1) / 10 < b3_comb:
        A3 = a3_p; b3_p = (b3_p1 + b3_gt).upper()
    else:
        A3 = arb(0); b3_p = b3_comb
    B3 = (b3_lo + b3_p).upper()

    SA = (A0*A0 + A1*A1 + A2*A2 + A3*A3).upper()
    if not (SA < 1):
        return False, {"reason": f"SA={float(SA):.4f} >= 1", "dk_gap": float(dk_gap),
                       "A": (float(A0), float(A1), float(A2), float(A3)),
                       "drift_s": sb["drift_s"], "drift_k": sb["drift_k"]}
    SAB = (A0*B0 + A1*B1 + A2*B2 + A3*B3).upper()
    SB = (B0*B0 + B1*B1 + B2*B2 + B3*B3).upper()
    om = (arb(1) - SA).lower()
    if not (om > 0):
        return False, {"reason": f"1-SA lower={float(om):.4e} <= 0", "dk_gap": float(dk_gap),
                       "A": (float(A0), float(A1), float(A2), float(A3)),
                       "drift_s": sb["drift_s"], "drift_k": sb["drift_k"]}
    df_n = ((SAB + (SAB * SAB + om * SB).sqrt()) / om).upper()

    # 5. d_lam mu_1 = ||f_e||^2 - ||f_o||^2 with angular-IBP bounds
    d0_mid = sv["d0_mid"]
    d0_err = (d0_err_mid + sv["c0_out_r2"]).upper()
    d0_lb = (d0_mid - d0_err).lower()

    k1 = pt["k"]
    c_r = mac["c_ibp_rem"]
    df0 = (B0 + A0 * df_n).upper()
    df1 = (B1 + A1 * df_n).upper() if s_c2 > s_c1 else arb(0)
    df2 = (B2 + A2 * df_n).upper() if s_c3 > s_c2 else arb(0)
    df3 = (B3 + A3 * df_n).upper()

    # Global X_0, X_1 norms of dg = K^{1/2} dh (orthogonal Nystrom split + Bound A(kappa=0) + Bound C)
    dh_n = (mac["ghi_e"] * u * u + mac["ghi_o"] * v_ub * v_ub + hp * hp).sqrt().upper()
    x1_glob = (mac["Mh1_ub"].sqrt() * dh_n / k1).upper()
    x0_glob = (mac["M1_ub"].sqrt() * dh_n / k1).upper()

    # Small-r X_1 norms of dg on Sigma_0 = (0, r_c1) and Sigma_1 = [r_c1, r_c2)
    ah1_ge2 = mac["ah1_ge2"]
    def x1_shell_all(ir2: arb, ah1_1: arb, ah1_sup: arb, ud_x1: dict) -> arb:
        if ir2.is_zero():
            return arb(0)
        rsq = (ud_x1[1] + (ah1_1 * ir2).sqrt() * Qf[1]) ** 2
        for l in range(2, L + 1):
            rsq += (ud_x1[l] + (ah1_ge2[l] * ir2).sqrt() * Qf[l]) ** 2
        for l in range(L + 1, L_r2 + 1):
            rsq += ah1_ge2[l] * ir2 * fl[l] * fl[l]
        rsq += ah1_ge2[L_r2 + 1] * ir2 * fgt * fgt
        val = ((ah1_sup * ir2).sqrt() * (df_n + df0_n) + rsq.sqrt()).upper()
        return min(x1_glob, val)

    x1_0 = x1_shell_all(mac["ir2_0"], mac["ah1_1_0"], mac["ah1_sup_0"], sv["Ud_x1_0"])
    x0_0 = min(x1_0, x0_glob)
    x1_1 = x1_shell_all(mac["ir2_1"], mac["ah1_1_1"], mac["ah1_sup_1"], sv["Ud_x1_1"])
    x0_1 = min(x1_1, x0_glob)

    def ibp_cross(rg: arb, rh: arb, gx1: arb, gx0: arb, hx1: arb, hx0: arb) -> arb:
        return min((2 * rg * rh).upper(),
                   (2 * (rg * hx1 + rh * gx1 + c_r * gx0 * hx0)).upper())

    # Cross term on Sigma_0 and Sigma_1 (all l >= 1)
    f0_0 = (sum(f0_sub[:s_c1], arb(0)) + sv["c0_out_r2"]).sqrt().upper()
    g0_x1_0 = (sv["g0_x1_r1_sq"] + sum(sv["g0_x1_sub"][:s_c1], arb(0))).sqrt().upper()
    g0_x0_0 = (sv["g0_x0_r1_sq"] + sum(sv["g0_x0_sub"][:s_c1], arb(0))).sqrt().upper()
    cs_0 = ibp_cross(f0_0, df0, g0_x1_0, g0_x0_0, x1_0, x0_0)

    if s_c2 > s_c1:
        f0_1 = sum(f0_sub[s_c1:s_c2], arb(0)).sqrt().upper()
        g0_x1_1 = sum(sv["g0_x1_sub"][s_c1:s_c2], arb(0)).sqrt().upper()
        g0_x0_1 = sum(sv["g0_x0_sub"][s_c1:s_c2], arb(0)).sqrt().upper()
        cs_1 = ibp_cross(f0_1, df1, g0_x1_1, g0_x0_1, x1_1, x0_1)
    else:
        f0_1 = arb(0); cs_1 = arb(0)

    # Cross term on [r_c2, r_cut]: l <= L via R_j^2 g_0 (with S_inv-preconditioned u);
    # L < l <= L_r2 split at r_{x3}, l > L_r2 split at r_{x4} (best valid pair in [i_c2, i_c3]).
    u_cross = min((sv["Uw_u_norm"] * u).upper(),
                  (sv["Uw_u_sinv"] * hp + sv["Uw_u_vnorm"] * u_rem + sv["e_Uw_u"] * u).upper())
    cross_lo = (2 * (u_cross + sv["Uw_wo_norm"] * wo)).upper()

    af_diff = ((adf0_mid_sq + sv["c0_out_W"]).sqrt() + w_u * u + w_o * wo + af_p).upper()
    hp_gtr2 = min(hp, (sv["b_gtr2_f0"] + mac["rho_gt_r2"].sqrt() * af_diff).upper())
    br2_le = sv["br2_le"]
    x_cuts = mac["x_cuts"]
    _, i_c2, i_c3 = mac["i_c"]
    fl_mid_ah1_sq = sum((ah1_ge2[l] * fl[l] * fl[l] for l in range(L + 1, L_r2 + 1)), arb(0)).upper()
    mid_opts = {}; gt_opts = {}
    for ix in range(i_c2, i_c3 + 1):
        xc = x_cuts[ix]; sx = xc["s"]; ir2 = xc["ir2"]
        if ix == i_c2:
            cs_m = arb(0); cs_g = arb(0)
        else:
            f0_x = sum(f0_sub[s_c2:sx], arb(0)).sqrt().upper()
            gx1 = sum(sv["g0_x1_sub"][s_c2:sx], arb(0)).sqrt().upper()
            gx0 = sum(sv["g0_x0_sub"][s_c2:sx], arb(0)).sqrt().upper()
            pcm = xc["pc_mid"]
            se_m = sum((pcm[l] * fl[l] for l in range(L + 1, L_r2 + 1) if l % 2 == 1), arb(0))
            so_m = sum((pcm[l] * fl[l] for l in range(L + 1, L_r2 + 1) if l % 2 == 0), arb(0))
            sm_m = (xc["csm_gtL_s"] * (df_n + df0_n) + _parity_sum(se_m, so_m)).upper()
            x1_m = min(x1_glob, ((ah1_ge2[L + 1] * ir2).sqrt() * (df_n + df0_n)
                                 + (fl_mid_ah1_sq * ir2).sqrt()).upper())
            cs_m = ibp_cross(f0_x, sm_m, gx1, gx0, x1_m, min(x1_m, x0_glob))
            sm_g = (xc["csm_gtr2_s"] * (df_n + df0_n + fgt)).upper()
            x1_g = min(x1_glob, ((ah1_ge2[L_r2 + 1] * ir2).sqrt() * (df_n + df0_n + fgt)).upper())
            cs_g = ibp_cross(f0_x, sm_g, gx1, gx0, x1_g, min(x1_g, x0_glob))
        bm = sum(sv["br2_mid_sub"][sx:], arb(0)).sqrt().upper()
        bt = sum(sv["br2_tail_sub"][sx:], arb(0)).sqrt().upper()
        mid_opts[ix] = (cs_m, bm)
        gt_opts[ix] = (cs_g, bt)

    best_tot = None; best_tup = None
    for ix3 in range(i_c2, i_c3 + 1):
        cs_m, bm = mid_opts[ix3]
        br2_12 = (br2_le * br2_le + bm * bm).sqrt().upper()
        for ix4 in range(i_c2, i_c3 + 1):
            cs_g, bt = gt_opts[ix4]
            cp = min((2 * (br2_le * br2_le + bm * bm + bt * bt).sqrt() * hp).upper(),
                     (2 * (br2_12 * hp + bt * hp_gtr2)).upper())
            tot = (cs_m + cs_g + cp).upper()
            if best_tot is None or tot < best_tot:
                best_tot = tot
                best_tup = (ix3, ix4, cs_m, cs_g, cp, bm, bt)
    ix3, ix4, cs_m, cs_g, cross_p, br2_mid, br2_tail = best_tup
    cross_sm = (cs_0 + cs_1 + cs_m + cs_g).upper()

    # Sub-box (R^2 - R_j^2) drift on [r_c2, r_cut] (plus (r_cut, inf) tail)
    if s_c3 > s_c2:
        hi2_1L = b2_lo + b2_p + a2_p * df_n
        sm_gtL_23 = a2_k * (df_n + df0_n) + res_gtL(mac["pc_23"])
        sm_gtr2_23 = (x_cuts[i_c3]["csm_gtr2_s"] * (df_n + df0_n + fgt)
                      if ix4 < i_c3 else arb(0))
        hi2_tot = (hi2_1L + (sm_gtL_23 if ix3 < i_c3 else arb(0)) + sm_gtr2_23).upper()
    else:
        hi2_tot = arb(0)
    hi_n = (hi2_tot * hi2_tot + df3 * df3).sqrt().upper()
    cross_dr2 = (4 * dr2_g0_n * hi_n + 2 * sv["c0_inf_r2"].sqrt() * df_n).upper()

    # Quadratic term Re int R^2 dg^2 bounded via angular IBP on Sigma_0, Sigma_1, [r_c2, inf)
    q0 = min((df0 * df0).upper(), (2 * df0 * x1_0 + c_r * x0_0 * x0_0).upper())
    q1 = min((df1 * df1).upper(), (2 * df1 * x1_1 + c_r * x0_1 * x0_1).upper())
    df23_sq = (df2 * df2 + df3 * df3).upper()
    df23 = df23_sq.sqrt().upper()
    rem_g = (c_r * x0_glob * x0_glob).upper()
    q23 = min(df23_sq,
              (2 * df23 * x1_glob + rem_g).upper(),
              (2 * df2 * x1_glob + rem_g + df3 * df3).upper())
    quad = min((df_n * df_n).upper(),
               (2 * df_n * x1_glob + rem_g).upper(),
               (q0 + q1 + q23).upper())

    dlam_lb = (d0_lb - cross_sm - cross_lo - cross_p - cross_dr2 - quad).lower()
    require(df_n.is_finite() and dlam_lb.is_finite() and dk_gap.is_finite(), "non-finite subbox bound")
    ok = bool(dlam_lb > 0 and (dk_analytic or dk_gap > 0))
    return ok, {
        "dlam_lb": dlam_lb, "dk_gap": dk_gap, "dk_analytic": dk_analytic, "ee": ee,
        "mu_pos_lb": sb["mu_pos_lb"], "mu_neg_ub": sb["mu_neg_ub"],
        "d0_mid": float(d0_mid), "d0_err": float(d0_err),
        "SA": float(SA), "df_n": float(df_n), "quad": float(quad),
        "q_parts": (float(q0), float(q1), float(q23)),
        "x1": (float(x1_0), float(x1_1), float(x1_glob)),
        "cross_sm": float(cross_sm),
        "cs_parts": (float(cs_0), float(cs_1), float(cs_m), float(cs_g)),
        "ix": (ix3, ix4),
        "cross_lo": float(cross_lo), "cross_p": float(cross_p), "cross_dr2": float(cross_dr2),
        "br2": (float(br2_le), float(br2_mid), float(br2_tail)),
        "hp_gtr2": float(hp_gtr2),
        "df_sh": (float(df0), float(df1), float(df2), float(df3)),
        "f0_T_j": float(f0_T_j), "f0_gt_r2": float(fgt),
        "drift_s": sb["drift_s"], "drift_k": sb["drift_k"],
    }

# ===========================================================================
# Phase 2: Driver (Parts A, B, C/D)
# ===========================================================================
import argparse
import math
import sys
import time
from fractions import Fraction
import numpy as np
from flint import arb, ctx

# Uncertified float guidance table for s(k) = lambda(k) + nu_0 (used ONLY to pick
# candidate box centers/widths; every box is certified independently in arb).
_SK_TABLE = [
    (4.375, 8.397), (4.40, 8.379), (5.00, 7.927), (5.50, 7.516), (6.00, 7.074),
    (6.50, 6.605), (7.00, 6.109), (7.50, 5.588), (8.00, 5.043), (8.50, 4.477),
    (9.00, 3.888), (9.50, 3.280), (10.00, 2.653), (10.50, 2.008), (11.00, 1.346),
    (11.20, 1.076), (11.40, 0.804), (11.50, 0.667), (11.60, 0.529), (11.70, 0.391),
    (11.80, 0.252), (11.85, 0.183), (11.90, 0.113), (11.95, 0.044), (11.981, 0.0),
]


def _s_est(k: float) -> float:
    ks = [p[0] for p in _SK_TABLE]
    ss = [p[1] for p in _SK_TABLE]
    return float(np.interp(k, ks, ss))


def dyadic_frac(x: float, bits: int = 32, mode: str = "near") -> Fraction:
    """Return an exact dyadic Fraction p / 2^bits (exact in arb at prec >= 64)."""
    den = 1 << bits
    if mode == "floor":
        p = math.floor(x * den)
    elif mode == "ceil":
        p = math.ceil(x * den)
    else:
        p = round(x * den)
    return Fraction(p, den)


def dyadic_arb(q: Fraction) -> arb:
    """Convert an exact dyadic Fraction to an exact zero-radius arb."""
    d = q.denominator
    require(d > 0 and (d & (d - 1)) == 0, f"Not a dyadic fraction: {q}")
    old = ctx.prec
    ctx.prec = max(old, 128, q.numerator.bit_length() + 16)
    a = arb(q.numerator) / arb(d)
    ctx.prec = old
    require(a.is_exact(), f"Failed exact dyadic arb for {q}")
    return a


def _is_dyadic(q: Fraction) -> bool:
    return q.denominator > 0 and (q.denominator & (q.denominator - 1)) == 0


def _get_float_cache(pt: dict) -> dict:
    """Uncertified float64 copies of pt matrices for fast screening/guidance only."""
    if "_fc" in pt:
        return pt["_fc"]
    def sym(M):
        A = arb_mat_to_np(M)
        return 0.5 * (A + A.T)
    vw = pt["vw"]
    c0 = arb_mat_to_np(pt["c0"]).ravel()
    A1 = sym(pt["A1"]); Ak = sym(pt["Ak"]); Sbase = sym(vw["Ge"] - pt["A0"])
    fc = {
        "k": float(pt["k"]), "s1": float(pt["s1"]),
        "Ne": vw["Ne"], "No": vw["No"],
        "Sbase": Sbase, "A1": A1, "Ak": Ak,
        "c0": c0,
        "c0_A1": float(c0.dot(A1.dot(c0))),
        "c0_Ak": float(c0.dot(Ak.dot(c0))),
        "c0_Sb": float(c0.dot(Sbase.dot(c0))),
    }
    pt["_fc"] = fc
    return fc


def _get_sv(v2: VerifierV2, pt: dict, mac: dict, sv_cache: dict,
            ka: Fraction, ta: Fraction, need_r2: bool) -> tuple[dict, int]:
    """Fetch or compute sv at exact dyadic (ka, ta); returns (sv, n_new_evals)."""
    key = (ka, ta)
    sv = sv_cache.get(key)
    if sv is not None and (sv["has_r2"] or not need_r2):
        return sv, 0
    sv = eval_g0_at(v2, pt, mac, dyadic_arb(ka), dyadic_arb(ta), need_r2=need_r2)
    sv_cache[key] = sv
    return sv, 1


def _try_cached_sign(v2: VerifierV2, pt: dict, mac: dict, bx: dict, gam2: arb,
                     sv_cache: dict, pts_q: list[tuple[Fraction, Fraction]],
                     dk_f: Fraction, ds_f: Fraction,
                     want: str = "any") -> tuple[str | None, arb | None]:
    """Try up to 4 nearest cached svs at (ks, ts) <= all pts_q = [(kap, t), ...]
    to strictly certify mu_1 > 0 ('pos') or mu_1 < 0 ('neg') on conv(pts_q)."""
    if not sv_cache:
        return None, None
    k_min = min(k for k, _ in pts_q); k_max = max(k for k, _ in pts_q)
    t_min = min(t for _, t in pts_q); t_max = max(t for _, t in pts_q)
    require(0 <= k_min <= k_max <= dk_f and 0 <= t_min <= t_max <= ds_f, "pts outside macro box")
    cands = []
    for (ks, ts) in sv_cache:
        if ks <= k_min and ts <= t_min:
            dist = (k_max - ks) + (t_max - ts)
            cands.append((dist, ks, ts))
    if not cands:
        return None, None
    cands.sort()
    for _, ks, ts in cands[:4]:
        sv = sv_cache[(ks, ts)]
        dk_j = dyadic_arb(k_max - ks)
        ds_j = dyadic_arb(t_max - ts)
        loc = [(dyadic_arb(t - ts), dyadic_arb(k - ks)) for (k, t) in pts_q]
        sb = sv_subbox_bounds(v2, pt, mac, sv, bx, gam2, ds_j, dk_j, loc)
        if want in ("any", "neg") and sb["mu_neg_ub"] < 0:
            return "neg", sb["mu_neg_ub"]
        if want in ("any", "pos") and sb["mu_pos_lb"] > 0:
            return "pos", sb["mu_pos_lb"]
    return None, None


def _cover_segment_sign(v2: VerifierV2, pt: dict, mac: dict, bx: dict, gam2: arb,
                        dk_f: Fraction, ds_f: Fraction,
                        p0: tuple[Fraction, Fraction], p1: tuple[Fraction, Fraction],
                        want_pos: bool, sv_cache: dict,
                        S0f: np.ndarray, max_depth: int = 8,
                        prefer_r2: bool = False) -> tuple[bool, arb | None, int]:
    """Rigorously certify mu_1 > 0 (want_pos=True) or mu_1 < 0 (want_pos=False)
    on the entire closed segment [p0, p1] (exact dyadic (kap, t) in [0, dk_f] x [0, ds_f]).
    Returns (ok, worst_margin, n_new_sv)."""
    for (kq, tq) in (p0, p1):
        require(_is_dyadic(kq) and _is_dyadic(tq), "non-dyadic segment endpoint")
        require(0 <= kq <= dk_f and 0 <= tq <= ds_f, "segment outside macro box")
    S0 = bx["S0_lo"]; A1 = pt["A1"]; Ak = pt["Ak"]
    fc = _get_float_cache(pt); A1f = fc["A1"]; Akf = fc["Ak"]
    s_hi_0 = bx["s_hi_0"]; c0_A1 = bx["c0_A1"]; c0_Ak = bx["c0_Ak"]
    want = "pos" if want_pos else "neg"
    worst = None
    n_sv = 0

    def upd(val: arb):
        nonlocal worst
        require(val.is_finite() and val.is_exact(), "bad segment margin")
        if want_pos:
            require(val > 0, "segment pos postcondition")
            worst = val if worst is None else min(worst, val)
        else:
            require(val < 0, "segment neg postcondition")
            worst = val if worst is None else max(worst, val)

    stack = [(p0, p1, 0)]
    while stack:
        (ka, ta), (kb, tb), depth = stack.pop()
        pts_q = [(ka, ta), (kb, tb)]
        ka_a = dyadic_arb(ka); ta_a = dyadic_arb(ta)
        kb_a = dyadic_arb(kb); tb_a = dyadic_arb(tb)

        # 1. Macro-box fast check (affine on segment)
        if want_pos:
            if (float(np.linalg.eigvalsh(S0f - float(ta) * A1f - float(ka) * Akf)[0]) > 1e-6
                    and float(np.linalg.eigvalsh(S0f - float(tb) * A1f - float(kb) * Akf)[0]) > 1e-6):
                v0, _ = certify_sym_eigs(S0 - A1 * ta_a - Ak * ka_a)
                v1, _ = certify_sym_eigs(S0 - A1 * tb_a - Ak * kb_a)
                if v0 > 0 and v1 > 0:
                    upd(min(v0, v1))
                    continue
        else:
            v0 = (s_hi_0 - ta_a * c0_A1 - ka_a * c0_Ak).upper()
            v1 = (s_hi_0 - tb_a * c0_A1 - kb_a * c0_Ak).upper()
            if v0 < 0 and v1 < 0:
                upd(max(v0, v1))
                continue

        # 2. Cached single-vector check
        sgn, val = _try_cached_sign(v2, pt, mac, bx, gam2, sv_cache, pts_q, dk_f, ds_f, want=want)
        if sgn == want:
            upd(val)
            continue

        # 3. Evaluate single-vector at lower-left corner (k_lo, t_lo)
        k_lo = min(ka, kb); k_hi = max(ka, kb)
        t_lo = min(ta, tb); t_hi = max(ta, tb)
        sv, dn = _get_sv(v2, pt, mac, sv_cache, k_lo, t_lo, need_r2=(prefer_r2 and depth == 0))
        n_sv += dn
        dk_j = dyadic_arb(k_hi - k_lo); ds_j = dyadic_arb(t_hi - t_lo)
        loc = [(dyadic_arb(ta - t_lo), dyadic_arb(ka - k_lo)),
               (dyadic_arb(tb - t_lo), dyadic_arb(kb - k_lo))]
        sb = sv_subbox_bounds(v2, pt, mac, sv, bx, gam2, ds_j, dk_j, loc)
        if want_pos and sb["mu_pos_lb"] > 0:
            upd(sb["mu_pos_lb"]); continue
        if (not want_pos) and sb["mu_neg_ub"] < 0:
            upd(sb["mu_neg_ub"]); continue

        # Early abort if (k_lo, t_lo) lies on the segment and fails at (0, 0)
        if (k_lo, t_lo) in pts_q:
            sb0 = sv_subbox_bounds(v2, pt, mac, sv, bx, gam2, arb(0), arb(0), [(arb(0), arb(0))])
            if want_pos and not (sb0["mu_pos_lb"] > 0):
                return False, None, n_sv
            if (not want_pos) and not (sb0["mu_neg_ub"] < 0):
                return False, None, n_sv

        if depth >= max_depth or (ka == kb and ta == tb):
            return False, None, n_sv
        km = (ka + kb) / 2; tm = (ta + tb) / 2
        require(_is_dyadic(km) and _is_dyadic(tm), "bad segment midpoint")
        stack.append(((km, tm), (kb, tb), depth + 1))
        stack.append(((ka, ta), (km, tm), depth + 1))

    require(worst is not None, "empty segment cover")
    return True, worst, n_sv


def _cover_rect_subboxes(v2: VerifierV2, pt: dict, mac: dict, bx: dict, gam2: arb,
                         dk_f: Fraction, ds_f: Fraction,
                         k0_q: Fraction, k1_q: Fraction,
                         t0_q: Fraction, t1_q: Fraction,
                         S0f: np.ndarray,
                         max_depth: int = 10,
                         sv_cache: dict | None = None,
                         s_zero_fn=None,
                         lo_gap: arb | None = None) -> dict:
    """Rigorously cover the exact dyadic rectangle [k0_q, k1_q] x [t0_q, t1_q]
    subset [0, dk_f] x [0, ds_f] (where S_F|_{V_1} >= gam2 > 0), certifying every
    leaf is either zero-free (mu_1 < 0 or mu_1 > 0) or has d_lam mu_1 > 0 and
    d_k mu_1 > 0 at every zero (with lambda > -nu_0)."""
    require(all(_is_dyadic(q) for q in (dk_f, ds_f, k0_q, k1_q, t0_q, t1_q)),
            "Expected exact dyadic rectangle bounds")
    require(0 <= k0_q < k1_q <= dk_f and 0 <= t0_q < t1_q <= ds_f, "Rectangle outside macro box")

    S0 = bx["S0_lo"]; A1 = pt["A1"]; Ak = pt["Ak"]
    fc = _get_float_cache(pt); A1f = fc["A1"]; Akf = fc["Ak"]
    s_hi_0 = bx["s_hi_0"]; c0_A1 = bx["c0_A1"]; c0_Ak = bx["c0_Ak"]
    shi0_f = float(s_hi_0); cA1_f = float(c0_A1.mid()); cAk_f = float(c0_Ak.mid())
    s0_f = pt["s1_float"]; dlam_f = -fc["c0_A1"]; dkap_f = -fc["c0_Ak"]
    if sv_cache is None:
        sv_cache = {}

    def _macro_looks_zf(ka: Fraction, kb: Fraction, ta: Fraction, tb: Fraction) -> bool:
        pts = [(float(ta), float(ka)), (float(tb), float(ka)),
               (float(ta), float(kb)), (float(tb), float(kb))]
        if all(shi0_f - tf * cA1_f - kf * cAk_f < -2e-5 for (tf, kf) in pts):
            return True
        if all(float(np.linalg.eigvalsh(S0f - tf * A1f - kf * Akf)[0]) > 2e-5 for (tf, kf) in pts):
            return True
        return False

    def _approx_mu(kq: Fraction, tq: Fraction) -> float:
        if s_zero_fn is not None:
            return dlam_f * (float(tq) - s_zero_fn(float(kq)))
        return s0_f + float(tq) * dlam_f + float(kq) * dkap_f

    stats = {"n_deriv": 0, "n_dk_lo": 0, "n_dk_num": 0, "n_pos": 0, "n_neg": 0, "n_sv": 0,
             "min_dlam": None, "min_dk": None, "max_hp": arb(0), "max_u": arb(0)}
    stack = [(k0_q, k1_q, t0_q, t1_q, 0)]

    while stack:
        ka, kb, ta, tb, depth = stack.pop()
        ka_a = dyadic_arb(ka); kb_a = dyadic_arb(kb)
        ta_a = dyadic_arb(ta); tb_a = dyadic_arb(tb)
        dk_j = dyadic_arb(kb - ka); ds_j = dyadic_arb(tb - ta)
        corners = [(ta_a, ka_a), (tb_a, ka_a), (ta_a, kb_a), (tb_a, kb_a)]
        pts_q = [(ka, ta), (ka, tb), (kb, ta), (kb, tb)]

        # 1. Macro zero-free: mu_1 < 0 on all 4 corners
        if all((s_hi_0 - t * c0_A1 - kap * c0_Ak).upper() < 0 for (t, kap) in corners):
            stats["n_neg"] += 1
            continue

        # 2. Macro zero-free: mu_1 > 0 on all 4 corners (float screen, then strict arb)
        cf = [(float(ta), float(ka)), (float(tb), float(ka)),
              (float(ta), float(kb)), (float(tb), float(kb))]
        if all(float(np.linalg.eigvalsh(S0f - tf * A1f - kf * Akf)[0]) > 1e-6 for (tf, kf) in cf):
            if all(certify_sym_eigs(S0 - A1 * t - Ak * kap)[0] > 0 for (t, kap) in corners):
                stats["n_pos"] += 1
                continue

        # 3. Cached single-vector zero-free check
        sgn, _ = _try_cached_sign(v2, pt, mac, bx, gam2, sv_cache, pts_q, dk_f, ds_f, want="any")
        if sgn == "neg":
            stats["n_neg"] += 1; continue
        if sgn == "pos":
            stats["n_pos"] += 1; continue

        # 4. Heuristic pre-split in k if either half looks macro-zero-free
        #    (purely heuristic; every leaf is still strictly certified).
        key = (ka, ta)
        if depth < max_depth and kb > ka:
            km = (ka + kb) / 2
            if _macro_looks_zf(ka, km, ta, tb) or _macro_looks_zf(km, kb, ta, tb):
                require(ka < km < kb and _is_dyadic(km), "bad km")
                stack.append((km, kb, ta, tb, depth + 1))
                stack.append((ka, km, ta, tb, depth + 1))
                continue

        # 5. Heuristic: if box looks clearly away from the zero curve, try need_r2=False first
        mu_ll = _approx_mu(ka, ta); mu_ur = _approx_mu(kb, tb)
        looks_far = (depth < max_depth - 3) and ((mu_ll > 1e-3) or (mu_ur < -1e-3))
        need_r2 = not looks_far
        if key in sv_cache and sv_cache[key]["has_r2"]:
            need_r2 = True
        sv, dn = _get_sv(v2, pt, mac, sv_cache, ka, ta, need_r2=need_r2)
        stats["n_sv"] += dn
        sb = sv_subbox_bounds(v2, pt, mac, sv, bx, gam2, ds_j, dk_j)
        if sb["mu_neg_ub"] < 0:
            stats["n_neg"] += 1; continue
        if sb["mu_pos_lb"] > 0:
            stats["n_pos"] += 1; continue

        drift_s = sb["drift_s"]; drift_k = sb["drift_k"]
        info = {}
        if not sv["has_r2"]:
            # Upgrade to need_r2=True if (ka, ta) is close to zero or recursion is deep
            sb0 = sv_subbox_bounds(v2, pt, mac, sv, bx, gam2, arb(0), arb(0), [(arb(0), arb(0))])
            if (depth >= max_depth - 3
                    or not (sb0["mu_neg_ub"] < 0 or sb0["mu_pos_lb"] > 0)
                    or (float(sb0["mu_pos_lb"]) < 2e-4 and float(sb0["mu_neg_ub"]) > -2e-4)):
                sv, dn = _get_sv(v2, pt, mac, sv_cache, ka, ta, need_r2=True)
                stats["n_sv"] += dn
                sb = sv_subbox_bounds(v2, pt, mac, sv, bx, gam2, ds_j, dk_j)
                if sb["mu_neg_ub"] < 0:
                    stats["n_neg"] += 1; continue
                if sb["mu_pos_lb"] > 0:
                    stats["n_pos"] += 1; continue
                drift_s = sb["drift_s"]; drift_k = sb["drift_k"]

        if sv["has_r2"]:
            ok, info = check_endpoint_subbox(
                v2, pt, mac, sv, bx, gam2, corners, ds_j, dk_j, sb=sb, lo_gap=lo_gap)
            if ok:
                dl = info["dlam_lb"]; dkg = info["dk_gap"]; ee = info["ee"]
                require(dl > 0, "subbox dlam postcondition failed")
                if info["dk_analytic"]:
                    require(lo_gap is not None and sv["k_j"] > 0 and sv["s_j"] > v2.ver.nu0 - lo_gap,
                            "subbox dk_analytic postcondition failed")
                    stats["n_dk_lo"] += 1
                else:
                    require(dkg > 0, "subbox dk postcondition failed")
                    stats["n_dk_num"] += 1
                    stats["min_dk"] = dkg if stats["min_dk"] is None else min(stats["min_dk"], dkg)
                stats["n_deriv"] += 1
                stats["min_dlam"] = dl if stats["min_dlam"] is None else min(stats["min_dlam"], dl)
                stats["max_hp"] = max(stats["max_hp"], ee["hp"])
                stats["max_u"] = max(stats["max_u"], ee["u"])
                continue
            drift_s = info.get("drift_s", drift_s)
            drift_k = info.get("drift_k", drift_k)

            # Early abort if even (0, 0) fails at a non-zero-free (ka, ta)
            sb0 = sv_subbox_bounds(v2, pt, mac, sv, bx, gam2, arb(0), arb(0), [(arb(0), arb(0))])
            if not (sb0["mu_neg_ub"] < 0 or sb0["mu_pos_lb"] > 0):
                ok0, info0 = check_endpoint_subbox(
                    v2, pt, mac, sv, bx, gam2, [(ta_a, ka_a)], arb(0), arb(0),
                    sb=sb0, lo_gap=lo_gap)
                if not ok0:
                    return {"ok": False,
                            "reason": (f"point fail at ({float(ka):.5g},{float(ta):.5g}): "
                                       f"dlam={float(info0.get('dlam_lb', -999)):+.5f} "
                                       f"dk={float(info0.get('dk_gap', -999)):+.4f} "
                                       f"{info0.get('reason', '')}"),
                            "stats": stats}

        if depth >= max_depth:
            return {"ok": False,
                    "reason": (f"max_depth at k=[{float(ka):.5g},{float(kb):.5g}] "
                               f"t=[{float(ta):.5g},{float(tb):.5g}] "
                               f"dlam={float(info.get('dlam_lb', -999)):+.5f} "
                               f"dk={float(info.get('dk_gap', -999)):+.4f} "
                               f"mu=[{float(sb['mu_pos_lb']):+.5f},{float(sb['mu_neg_ub']):+.5f}] "
                               f"{info.get('reason', '')}"),
                    "stats": stats}

        # Split along whichever coordinate actually dominates the sub-box drift
        if kb > ka and (tb == ta or drift_k >= drift_s):
            km = (ka + kb) / 2
            require(ka < km < kb and _is_dyadic(km), "bad km")
            stack.append((km, kb, ta, tb, depth + 1))
            stack.append((ka, km, ta, tb, depth + 1))
        elif tb > ta:
            tm = (ta + tb) / 2
            require(ta < tm < tb and _is_dyadic(tm), "bad tm")
            stack.append((ka, kb, tm, tb, depth + 1))
            stack.append((ka, kb, ta, tm, depth + 1))
        else:
            return {"ok": False, "reason": "cannot split degenerate box", "stats": stats}

    stats["ok"] = True
    return stats


def _choose_tier(s_val: float, L_ep: int, ep_cut: tuple[int, int, int]) -> tuple[int, int, int, tuple[int, int, int]]:
    """Return (L, L2, L_r2, (i_c1, i_c2, i_c3)) for a given s = lambda + nu_0."""
    if s_val >= 2.5:
        return 8, 16, 18, (0, 0, 0)
    elif s_val >= 0.45:
        return 12, 24, 28, (0, 0, 0)
    elif s_val >= 0.08:
        Lu = min(16, L_ep)
        return Lu, Lu + 12, Lu + 24, (ep_cut if s_val < 0.25 else (0, 0, 0))
    else:
        return L_ep, L_ep + 12, 60, ep_cut


def _certify_macro_gam2(pt: dict, bx: dict, ds_a: arb, dk_a: arb) -> arb:
    S0 = bx["S0_lo"]; A1 = pt["A1"]; Ak = pt["Ak"]
    corners = [(arb(0), arb(0)), (ds_a, arb(0)), (arb(0), dk_a), (ds_a, dk_a)]
    return min(certify_subspace_min(S0 - A1 * t - Ak * kap,
                                    pt["Qp"], pt["QpT"], pt["qp_glo"], pt["qp_ghi"], pt["qp_z"])
               for (t, kap) in corners)


def run_corridor(v2: VerifierV2, k0_f: Fraction, k_minus_f: Fraction,
                 L_ep: int, ep_cut: tuple[int, int, int],
                 check_part_a: bool = True,
                 lo_gap_f: Fraction | None = None) -> tuple[Fraction, Fraction]:
    """Part B: certify corridor from k0_f to k_minus_f (both exact dyadic Fractions)
    using wide macro-boxes subdivided into overlapping horizontal-edged rectangles.
    Returns exact dyadic (s_lo_end, s_hi_end) at k = k_minus_f."""
    require(_is_dyadic(k0_f) and _is_dyadic(k_minus_f) and k0_f < k_minus_f, "bad k0/k_minus")
    print(f"\n=== Part B: Corridor continuation from k = {k0_f} ({float(k0_f):.6f}) "
          f"to k_- = {k_minus_f} ({float(k_minus_f):.6f}) ===")
    k_cur = k0_f
    prev_lo = None; prev_hi = None
    n_macro = 0; n_rect = 0
    s_off = 0.0
    min_ho = None; min_g2 = None; min_top = None; max_bot = None
    min_dlam = None; min_dk = None; max_hp = arb(0); max_u = arb(0)
    max_rho = arb(0); max_e = arb(0)
    tot_d = 0; tot_dk_lo = 0; tot_dk_num = 0; tot_p = 0; tot_n = 0; tot_sv = 0
    lo_gap_a = arb_from_frac(lo_gap_f) if lo_gap_f is not None else None

    while k_cur < k_minus_f:
        kf = float(k_cur)
        s_cur = _s_est(kf) + s_off
        rem_k = k_minus_f - k_cur
        slope = max(0.5, (_s_est(kf) - _s_est(min(kf + 0.05, 11.981)))
                    / max(min(kf + 0.05, 11.981) - kf, 1e-6))
        if s_cur >= 2.5:
            dk_guess = min(float(rem_k), 1.0, 0.16 * kf)
            hw_base = 0.08; f2v_cap = 0.015; drop_tgt = 0.35
        elif s_cur >= 0.45:
            dk_guess = min(float(rem_k), 0.30 * s_cur / slope)
            hw_base = 0.04; f2v_cap = 0.010; drop_tgt = max(0.04, 0.09 * s_cur)
        elif s_cur >= 0.12:
            dk_guess = min(float(rem_k), 0.24 * s_cur / slope)
            hw_base = 0.025; f2v_cap = 0.0065; drop_tgt = max(0.018, 0.08 * s_cur)
        else:
            dk_guess = min(float(rem_k), 0.28 * s_cur / slope)
            hw_base = 0.016; f2v_cap = 0.006; drop_tgt = 0.015

        progressed = False
        for attempt in range(8):
            dk_c = rem_k if dk_guess >= float(rem_k) * 0.999999 else min(rem_k, dyadic_frac(dk_guess, 20, "floor"))
            if dk_c <= 0:
                dk_c = min(rem_k, Fraction(1, 1 << 20))
            s_nxt = _s_est(kf + float(dk_c)) + s_off
            hw = hw_base
            if s_nxt < 0.08:
                hw = min(hw, 0.014)
            buf = max(0.008, 0.4 * hw)
            s1_float = max(0.35 * s_nxt, s_nxt - hw - buf)
            s2_float = min(float(v2.ver.nu0.lower()) - 1e-4, s_cur + hw + buf)
            s1_f = dyadic_frac(s1_float, 24, "floor")
            ds_c = dyadic_frac(s2_float - float(s1_f), 24, "ceil")
            require(s1_f > 0 and ds_c > 0, f"bad corridor macro bounds at k={kf}")
            Lu, L2u, Lr2, cut = _choose_tier(float(s1_f), L_ep, ep_cut)

            tp = time.time()
            k_a = dyadic_arb(k_cur); s1_a = dyadic_arb(s1_f)
            dk_a = dyadic_arb(dk_c); ds_a = dyadic_arb(ds_c)
            pt = v2.prepare_point_2d(k_a, s1_a, Lu, L2u, need_2d=True, keep_ang=True)
            tau_f = Fraction(4) if float(s1_f) >= 0.45 else Fraction(2)
            bx, msg = v2._box_common(pt, ds_a, dk_a, arb_from_frac(tau_f), arb_from_frac(tau_f), sharp_ds=True)
            if bx is None or float(bx["f2v_ub"]) > f2v_cap:
                if v2.show_timings:
                    fv = float(bx["f2v_ub"]) if bx is not None else -1.0
                    print(f"[retry-M] k={kf:.5f} dk={float(dk_c):.4f} ds={float(ds_c):.4f} "
                          f"f2v={fv:.4f} {msg}", file=sys.stderr)
                dk_guess *= 0.6
                continue
            gam2 = _certify_macro_gam2(pt, bx, ds_a, dk_a)
            if not (gam2 > 0) or float(gam2) < 0.15:
                if v2.show_timings:
                    print(f"[retry-M] k={kf:.5f} dk={float(dk_c):.4f} g2={float(gam2):+.4f}", file=sys.stderr)
                dk_guess *= 0.6
                continue
            ee0, emsg0 = v2._bound_eig_err(
                pt, bx, gam2, [(arb(0), arb(0))], sv_res=(arb(0), arb(0), arb(0)))
            if ee0 is None or float(ee0["kap_h"]) > 0.85:
                if v2.show_timings:
                    kh = float(ee0["kap_h"]) if ee0 is not None else -1.0
                    print(f"[retry-M] k={kf:.5f} dk={float(dk_c):.4f} kap_h={kh:.4f} {emsg0}", file=sys.stderr)
                dk_guess *= 0.65
                continue

            mac = prepare_endpoint_macro(v2, pt, L_r2=Lr2, i_c1=cut[0], i_c2=cut[1], i_c3=cut[2])
            S0f = arb_mat_to_np(bx["S0_lo"]); S0f = 0.5 * (S0f + S0f.T)
            sv_cache = {}

            # Choose power-of-2 number of horizontal-edged rectangles inside [0, dk_c]
            tot_drop = max(1e-4, s_cur - s_nxt)
            n_r = 1
            while n_r < 16 and tot_drop / n_r > drop_tgt:
                n_r *= 2
            dk_r = dk_c / n_r
            require(_is_dyadic(dk_r) and dk_r > 0, "bad dk_r")

            # Refine local s_off using first-order affine zero at (0, 0) when close
            fc = _get_float_cache(pt)
            dlam0 = -fc["c0_A1"]
            if dlam0 > 0:
                s_est_0 = float(s1_f) - pt["s1_float"] / dlam0
                if abs(s_est_0 - float(s1_f)) < 0.25 and abs(s_est_0 - _s_est(kf)) < 0.05:
                    s_off = s_est_0 - _s_est(kf)

            m_rects = 0; m_sv = 0
            m_d = 0; m_dk_lo = 0; m_dk_num = 0; m_p = 0; m_n = 0
            m_top = None; m_bot = None; m_dl = None; m_dk = None
            k_m_start = k_cur; s_m_lo0 = None; s_m_hi0 = None
            for r in range(n_r):
                ka = r * dk_r; kb = (r + 1) * dk_r
                sa_est = _s_est(kf + float(ka)) + s_off
                sb_est = _s_est(kf + float(kb)) + s_off
                rect_ok = False
                for hw_mul in (1.0, 1.5, 2.2):
                    hwr = hw * hw_mul
                    t_lo = max(Fraction(0), dyadic_frac(sb_est - hwr - float(s1_f), 24, "floor"))
                    t_hi = min(ds_c, dyadic_frac(sa_est + hwr - float(s1_f), 24, "ceil"))
                    if t_hi <= t_lo:
                        continue
                    s_lo = s1_f + t_lo; s_hi = s1_f + t_hi
                    if prev_lo is not None and not (max(prev_lo, s_lo) <= min(prev_hi, s_hi)):
                        continue
                    if not (dyadic_arb(s_hi) <= v2.ver.nu0):
                        continue
                    # Bottom edge (horizontal, ds_j = 0; evaluate with r2 to reuse in interior)
                    ok_b, bot_ub, dnb = _cover_segment_sign(
                        v2, pt, mac, bx, gam2, dk_c, ds_c,
                        (ka, t_lo), (kb, t_lo), False, sv_cache, S0f,
                        max_depth=6, prefer_r2=True)
                    m_sv += dnb
                    if not ok_b:
                        continue
                    # Update s_off from exact s0_j if available at (ka, t_lo)
                    if (ka, t_lo) in sv_cache:
                        svb = sv_cache[(ka, t_lo)]
                        dlb = float(svb["d0_j"].mid())
                        if dlb > 0.01:
                            s_z = float(s_lo) - float(svb["s0_j"].mid()) / dlb
                            if abs(s_z - float(s_lo)) < 0.25 and abs(s_z - _s_est(kf + float(ka))) < 0.05:
                                s_off = s_z - _s_est(kf + float(ka))
                    # Interior rectangle
                    def _sz(kap_f, _kf=kf, _s1=float(s1_f), _off=s_off):
                        return _s_est(_kf + kap_f) + _off - _s1
                    cov = _cover_rect_subboxes(
                        v2, pt, mac, bx, gam2, dk_c, ds_c,
                        ka, kb, t_lo, t_hi, S0f,
                        max_depth=9, sv_cache=sv_cache, s_zero_fn=_sz, lo_gap=lo_gap_a)
                    m_sv += cov.get("n_sv", cov.get("stats", {}).get("n_sv", 0))
                    if not cov["ok"]:
                        if v2.show_timings:
                            print(f"[retry-R] k={kf+float(ka):.5f} r={r}/{n_r}: {cov['reason']}", file=sys.stderr)
                        break
                    # Top edge (horizontal, ds_j = 0; tries cached svs first)
                    ok_t, top_lb, dnt = _cover_segment_sign(
                        v2, pt, mac, bx, gam2, dk_c, ds_c,
                        (ka, t_hi), (kb, t_hi), True, sv_cache, S0f,
                        max_depth=6, prefer_r2=False)
                    m_sv += dnt
                    if not ok_t:
                        continue
                    rect_ok = True
                    break
                if not rect_ok:
                    break

                # Exact gluing and (-nu0, 0] containment checks
                require(s_lo > 0 and s_hi > s_lo, "bad rectangle s bounds")
                require(dyadic_arb(s_hi) <= v2.ver.nu0, "Corridor exceeded lambda = 0")
                if prev_lo is None:
                    if check_part_a:
                        require(dyadic_arb(s_lo) >= v2.ver.nu0 - arb(9) / 2 and dyadic_arb(s_hi) <= v2.ver.nu0,
                                "Part A -> Part B gluing failed")
                else:
                    require(max(prev_lo, s_lo) <= min(prev_hi, s_hi),
                            "Part B rectangle gluing overlap failed")
                require(top_lb > 0 and bot_ub < 0, "Part B edge sign failed")
                require(cov["n_deriv"] >= 1 and cov["min_dlam"] > 0,
                        "Expected at least one derivative-certified subbox")
                require(cov["n_dk_lo"] + cov["n_dk_num"] == cov["n_deriv"],
                        "Part B dk leaf count mismatch")
                if cov["n_dk_num"] > 0:
                    require(cov["min_dk"] is not None and cov["min_dk"] > 0,
                            "Part B dk_gap postcondition failed")

                if s_m_lo0 is None:
                    s_m_lo0, s_m_hi0 = s_lo, s_hi
                prev_lo, prev_hi = s_lo, s_hi
                k_cur = k_m_start + kb
                m_rects += 1; n_rect += 1
                m_d += cov["n_deriv"]; m_dk_lo += cov["n_dk_lo"]; m_dk_num += cov["n_dk_num"]
                m_p += cov["n_pos"]; m_n += cov["n_neg"]
                m_top = top_lb if m_top is None else min(m_top, top_lb)
                m_bot = bot_ub if m_bot is None else max(m_bot, bot_ub)
                m_dl = cov["min_dlam"] if m_dl is None else min(m_dl, cov["min_dlam"])
                if cov["min_dk"] is not None:
                    m_dk = cov["min_dk"] if m_dk is None else min(m_dk, cov["min_dk"])
                max_hp = max(max_hp, cov["max_hp"])
                max_u = max(max_u, cov["max_u"])

            if m_rects == 0:
                dk_guess *= 0.55
                if v2.show_timings:
                    print(f"[retry-M] k={kf:.5f} 0 rects accepted; dk_guess->{dk_guess:.5f}", file=sys.stderr)
                continue

            n_macro += 1
            tot_d += m_d; tot_dk_lo += m_dk_lo; tot_dk_num += m_dk_num
            tot_p += m_p; tot_n += m_n; tot_sv += m_sv
            min_ho = bx["ho_lo"] if min_ho is None else min(min_ho, bx["ho_lo"])
            min_g2 = gam2 if min_g2 is None else min(min_g2, gam2)
            min_top = m_top if min_top is None else min(min_top, m_top)
            max_bot = m_bot if max_bot is None else max(max_bot, m_bot)
            min_dlam = m_dl if min_dlam is None else min(min_dlam, m_dl)
            if m_dk is not None:
                min_dk = m_dk if min_dk is None else min(min_dk, m_dk)
            max_rho = max(max_rho, pt["rho_max"])
            max_e = max(max_e, bx["e_aff"], pt["e_Tv1"], pt["e_Tw1"], pt["r_D"], pt["r_X"])
            dk_str = f"dk>={fmt_lb(m_dk,4,True)}" if m_dk is not None else "dk>0(Lo)"
            if m_dk is not None and m_dk_lo > 0:
                dk_str += f"({m_dk_lo}Lo)"
            print(f"  B{n_macro:02d}: k=[{float(k_m_start):.6f},{float(k_cur):.6f}] L={Lu}/{L2u} r={m_rects} "
                  f"s_L=[{float(s_m_lo0):.5f},{float(s_m_hi0):.5f}] s_R=[{float(prev_lo):.5f},{float(prev_hi):.5f}] "
                  f"ho>={fmt_lb(bx['ho_lo'],4)} g2>={fmt_lb(gam2,4)} "
                  f"top>={fmt_lb(m_top,5,True)} bot<={fmt_ub(m_bot,5)} "
                  f"dlam>={fmt_lb(m_dl,5,True)} {dk_str} "
                  f"sub={m_d}d/{m_p}+/{m_n}-")
            if v2.show_timings:
                print(f"[time] B{n_macro:02d} wall={time.time()-tp:.1f}s sv={m_sv} "
                      f"f2v={float(bx['f2v_ub']):.4f} total_cpu={time.process_time():.1f}s", file=sys.stderr)
            progressed = True
            break
        require(progressed, f"Part B stalled at k = {k_cur}")

    require(k_cur == k_minus_f, "Part B did not reach k_minus")
    require(tot_dk_lo + tot_dk_num == tot_d, "Part B total dk leaf count mismatch")
    dk_sum = f"min_dk>={fmt_lb(min_dk,4,True)}" if min_dk is not None else "dk>0(all Lo)"
    print(f"[Part B summary] {n_macro} macro-boxes, {n_rect} rectangles, sub={tot_d}d/{tot_p}+/{tot_n}- "
          f"(dk: {tot_dk_lo} Lo, {tot_dk_num} num), "
          f"max_rho<={fmt_ub(max_rho,4)}, min_ho>={fmt_lb(min_ho,4)}, min_g2>={fmt_lb(min_g2,4)}, "
          f"min_top>={fmt_lb(min_top,5,True)}, max_bot<={fmt_ub(max_bot,5)}, "
          f"min_dlam>={fmt_lb(min_dlam,5,True)}, {dk_sum}, "
          f"max_hp<={fmt_ub(max_hp,4)}, max_u<={fmt_ub(max_u,4)}, max_err<={fmt_sci_ub(max_e,2)}")
    print(f"[Part B] CERTIFIED unique real-analytic strictly decreasing branch on "
          f"[{k0_f}, {k_minus_f}] in {n_rect} rectangles; "
          f"s(k_-) in ({fmt_lb(dyadic_arb(prev_lo),6)}, {fmt_ub(dyadic_arb(prev_hi),6)}).")
    return prev_lo, prev_hi


def run_endpoint(v2: VerifierV2, k_minus_f: Fraction, k_plus_f: Fraction,
                 prev_lo: Fraction, L_ep: int, L_r2: int,
                 ep_cut: tuple[int, int, int],
                 k_lo_target: Fraction | None = None,
                 k_hi_target: Fraction | None = None) -> tuple[Fraction, Fraction, Fraction]:
    """Part C/D: certify endpoint rectangle [k_-, k_+] x (0, s_top] starting at exact s = 0,
    until s_top > prev_lo and mu_1 > 0 on the entire top edge [k_-, k_+] x {s_top}.
    Optionally also certifies a sharper lower bound k_lo in (k_-, k_+) by checking
    mu_1(k_lo, -nu_0 + s_0) < 0 at s_0 = min(ds_1, prev_lo / 2, 2^-20), and a sharper
    upper bound k_hi in (k_-, k_+) by checking mu_1(k_hi, -nu_0 + s) > 0 for all
    s in (0, s_0] on the first strip."""
    require(_is_dyadic(k_minus_f) and _is_dyadic(k_plus_f) and k_minus_f < k_plus_f, "bad k_-/k_+")
    require(_is_dyadic(prev_lo) and prev_lo > 0, "bad prev_lo")
    dk_f = k_plus_f - k_minus_f
    dk_a = dyadic_arb(dk_f)
    k_a = dyadic_arb(k_minus_f)
    L2 = L_ep + 12
    print(f"\n=== Part C/D: Endpoint rectangle [{k_minus_f}, {k_plus_f}] "
          f"([{float(k_minus_f):.7f}, {float(k_plus_f):.7f}]) x (0, s_top], "
          f"L={L_ep}/{L2}, L_r2={L_r2}, cut={ep_cut} ===")
    s_cur = Fraction(0)
    step = 0
    min_ho = None; min_g2 = None; min_r = None
    min_dlam = None; min_dk = None; max_hp = arb(0); max_u = arb(0)
    max_rho = arb(0); max_e = arb(0)
    tot_d = 0; tot_p = 0; tot_n = 0
    k_lo_cert = k_minus_f; k_lo_info = None
    k_hi_cert = k_plus_f; k_hi_info = None
    m1_ub = None; mh1_ub = None
    s_top_est = max(float(prev_lo) + 0.025, _s_est(float(k_minus_f)) + 0.015)

    while True:
        tp = time.time()
        s1_a = dyadic_arb(s_cur)
        pt = v2.prepare_point_2d(k_a, s1_a, L_ep, L2, need_2d=True, keep_ang=True)
        fc = _get_float_cache(pt)
        sf = float(s_cur)
        dlam0 = -fc["c0_A1"]
        if dlam0 > 0.01:
            s_top_est = max(float(prev_lo) + 0.005, sf - pt["s1_float"] / dlam0 + 0.015)
        f2v_cap = 0.0036 if sf < 0.01 else 0.005
        d_guess = max(1.0 / 1024.0, 2.0 * sf)
        if sf < s_top_est:
            d_guess = min(d_guess, max(0.002, s_top_est - sf + 0.003))
        else:
            d_guess = min(d_guess, 0.02)
        ds_f = dyadic_frac(d_guess, 28, "floor")
        require(ds_f > 0, f"Endpoint ds collapsed at s={sf}")
        tau_f = Fraction(1, 2) if sf < 0.005 else Fraction(1)

        mac = None; sv_cache = {}; step_sv = 0
        while True:
            ds_a = dyadic_arb(ds_f)
            bx, msg = v2._box_common(pt, ds_a, dk_a, arb_from_frac(tau_f), arb_from_frac(tau_f), sharp_ds=True)
            if bx is not None and float(bx["f2v_ub"]) <= f2v_cap:
                gam2 = _certify_macro_gam2(pt, bx, ds_a, dk_a)
                if gam2 > 0 and float(gam2) >= 0.15:
                    if mac is None:
                        mac = prepare_endpoint_macro(v2, pt, L_r2=L_r2,
                                                        i_c1=ep_cut[0], i_c2=ep_cut[1], i_c3=ep_cut[2])
                        m1_ub = mac["M1_ub"]; mh1_ub = mac["Mh1_ub"]
                    S0f = arb_mat_to_np(bx["S0_lo"]); S0f = 0.5 * (S0f + S0f.T)
                    ok_r, r_lb, dnr = _cover_segment_sign(
                        v2, pt, mac, bx, gam2, dk_f, ds_f,
                        (dk_f, Fraction(0)), (dk_f, ds_f), True, sv_cache, S0f, max_depth=8)
                    step_sv += dnr
                    if ok_r:
                        cov = _cover_rect_subboxes(
                            v2, pt, mac, bx, gam2, dk_f, ds_f,
                            Fraction(0), dk_f, Fraction(0), ds_f, S0f,
                            max_depth=10, sv_cache=sv_cache)
                        step_sv += cov.get("n_sv", cov.get("stats", {}).get("n_sv", 0))
                        if cov["ok"]:
                            break
                        if v2.show_timings:
                            print(f"[ep-shrink] s={sf:.3e} ds={float(ds_f):.3e}: {cov['reason']}", file=sys.stderr)
                    elif v2.show_timings:
                        print(f"[ep-shrink] s={sf:.3e} ds={float(ds_f):.3e}: right edge failed", file=sys.stderr)
                elif v2.show_timings:
                    print(f"[ep-shrink] s={sf:.3e} ds={float(ds_f):.3e}: g2={float(gam2):+.4f}", file=sys.stderr)
            elif v2.show_timings:
                fv = float(bx["f2v_ub"]) if bx is not None else -1.0
                print(f"[ep-shrink] s={sf:.3e} ds={float(ds_f):.3e}: f2v={fv:.4f} {msg}", file=sys.stderr)
            ds_f = ds_f / 2
            require(ds_f > Fraction(1, 1 << 40), f"Endpoint strip collapsed at s={sf}")

        if step == 0 and k_lo_target is not None:
            require(k_minus_f < k_lo_target < k_plus_f, "k_lo_target outside (k_-, k_+)")
            s0_f = min(ds_f, prev_lo / 2, Fraction(1, 1 << 20))
            require(0 < s0_f <= ds_f and s0_f < prev_lo and _is_dyadic(s0_f), "bad s0_f")
            s0_a = dyadic_arb(s0_f)
            old_p = ctx.prec; ctx.prec = 384
            kap_lo = arb_from_frac(k_lo_target - k_minus_f)
            ctx.prec = old_p
            require(kap_lo >= 0 and kap_lo <= dk_a, "kap_lo out of range")
            val_lo = (bx["s_hi_0"] - s0_a * bx["c0_A1"] - kap_lo * bx["c0_Ak"]).upper()
            if not (val_lo < 0):
                sv_lo = eval_g0_at(v2, pt, mac, kap_lo, s0_a, need_r2=False)
                step_sv += 1
                sb_lo = sv_subbox_bounds(v2, pt, mac, sv_lo, bx, gam2,
                                            arb(0), arb(0), [(arb(0), arb(0))])
                val_lo = sb_lo["mu_neg_ub"]
            if val_lo < 0:
                k_lo_cert = k_lo_target
                k_lo_info = (s0_f, val_lo)

        if step == 0 and k_hi_target is not None:
            require(k_lo_cert < k_hi_target < k_plus_f, "k_hi_target outside (k_lo, k_+)")
            s0_hi_f = min(ds_f, prev_lo / 2, Fraction(1, 1 << 20))
            require(0 < s0_hi_f <= ds_f and s0_hi_f < prev_lo and _is_dyadic(s0_hi_f), "bad s0_hi_f")
            s0_hi_a = dyadic_arb(s0_hi_f)
            old_p = ctx.prec; ctx.prec = 384
            kap_hi = arb_from_frac(k_hi_target - k_minus_f)
            ctx.prec = old_p
            require(kap_hi >= 0 and kap_hi <= dk_a, "kap_hi out of range")
            sv_hi = eval_g0_at(v2, pt, mac, kap_hi, arb(0), need_r2=False)
            step_sv += 1
            sb_hi = sv_subbox_bounds(
                v2, pt, mac, sv_hi, bx, gam2, s0_hi_a, arb(0),
                [(arb(0), arb(0)), (s0_hi_a, arb(0))])
            val_hi = sb_hi["mu_pos_lb"]
            if val_hi > 0:
                k_hi_cert = k_hi_target
                k_hi_info = (s0_hi_f, val_hi)

        s_nxt = s_cur + ds_f
        require(s_nxt > s_cur, "non-advancing endpoint strip")
        step += 1
        min_ho = bx["ho_lo"] if min_ho is None else min(min_ho, bx["ho_lo"])
        min_g2 = gam2 if min_g2 is None else min(min_g2, gam2)
        min_r = r_lb if min_r is None else min(min_r, r_lb)
        if cov["min_dlam"] is not None:
            require(cov["n_dk_lo"] == 0 and cov["min_dk"] is not None, "endpoint dk missing")
            min_dlam = cov["min_dlam"] if min_dlam is None else min(min_dlam, cov["min_dlam"])
            min_dk = cov["min_dk"] if min_dk is None else min(min_dk, cov["min_dk"])
        max_hp = max(max_hp, cov["max_hp"])
        max_u = max(max_u, cov["max_u"])
        max_rho = max(max_rho, pt["rho_max"])
        max_e = max(max_e, bx["e_aff"], pt["e_Tv1"], pt["e_Tw1"], pt["r_D"], pt["r_X"])
        tot_d += cov["n_deriv"]; tot_p += cov["n_pos"]; tot_n += cov["n_neg"]

        top_done = False; top_lb = None
        if s_nxt > prev_lo and (pt["s1_float"] + float(ds_f) * dlam0 > 2.5e-4):
            ok_top, top_lb, dnt = _cover_segment_sign(
                v2, pt, mac, bx, gam2, dk_f, ds_f,
                (Fraction(0), ds_f), (dk_f, ds_f), True, sv_cache, S0f, max_depth=6)
            step_sv += dnt
            top_done = ok_top

        dl_str = fmt_lb(cov["min_dlam"], 5, True) if cov["min_dlam"] is not None else "n/a"
        dk_str = fmt_lb(cov["min_dk"], 4, True) if cov["min_dk"] is not None else "n/a"
        top_str = f"top>={fmt_lb(top_lb, 5, True)}" if top_done else "top=-"
        print(f"  E{step:02d}: s=[{float(s_cur):.6e},{float(s_nxt):.6e}] (ds={float(ds_f):.3e}, tau={tau_f}) "
              f"ho>={fmt_lb(bx['ho_lo'],4)} g2>={fmt_lb(gam2,4)} "
              f"right>={fmt_lb(r_lb,5,True)} {top_str} "
              f"dlam>={dl_str} dk>={dk_str} "
              f"sub={cov['n_deriv']}d/{cov['n_pos']}+/{cov['n_neg']}-")
        if v2.show_timings:
            print(f"[time] E{step:02d} wall={time.time()-tp:.1f}s sv={step_sv} "
                  f"f2v={float(bx['f2v_ub']):.4f} total_cpu={time.process_time():.1f}s", file=sys.stderr)
        s_cur = s_nxt
        if top_done:
            require(dyadic_arb(s_cur) <= v2.ver.nu0, "s_top > nu0")
            require(top_lb is not None and top_lb > 0, "top edge not positive")
            require(min_dlam is not None and min_dlam > 0 and min_dk > 0, "missing endpoint dlam")
            print(f"[Part C/D summary] {step} strips, sub={tot_d}d/{tot_p}+/{tot_n}-, "
                  f"M1<={fmt_ub(m1_ub,4)}, M_h1<={fmt_ub(mh1_ub,4)}, "
                  f"max_rho<={fmt_ub(max_rho,4)}, min_ho>={fmt_lb(min_ho,4)}, min_g2>={fmt_lb(min_g2,4)}, "
                  f"min_right>={fmt_lb(min_r,5,True)}, top>={fmt_lb(top_lb,5,True)}, "
                  f"min_dlam>={fmt_lb(min_dlam,5,True)}, min_dk>={fmt_lb(min_dk,4,True)}, "
                  f"max_hp<={fmt_ub(max_hp,4)}, max_u<={fmt_ub(max_u,4)}, max_err<={fmt_sci_ub(max_e,2)}")
            print(f"[Part C/D] CERTIFIED endpoint rectangle [{k_minus_f}, {k_plus_f}] x (0, {fmt_lb(dyadic_arb(s_cur),6)}+] "
                  f"(exact s_top={s_cur}) in {step} contiguous strips (s_top > s_lo(k_-) = {prev_lo}).")
            if k_lo_info is not None:
                s0_f, val_lo = k_lo_info
                print(f"[Part C/D refine] at k_lo={k_lo_cert} ({float(k_lo_cert):.6f}), "
                      f"s_0={s0_f} in (0, s_lo(k_-)): s_hi <= {fmt_ub(val_lo,6)} < 0 => k_c > {k_lo_cert}.")
            if k_hi_info is not None:
                s0_hi_f, val_hi = k_hi_info
                print(f"[Part C/D refine] at k_hi={k_hi_cert} ({float(k_hi_cert):.6f}), "
                      f"s in (0, {s0_hi_f}] subset (0, s_top]: s_lo >= {fmt_lb(val_hi,6,True)} > 0 => k_c <= {k_hi_cert}.")
            require(k_lo_cert < k_hi_cert, "k_lo >= k_hi")
            return s_cur, k_lo_cert, k_hi_cert
        require(step < 100, "Too many endpoint strips")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Full rigorous verifier for PC-90621 (two-sided + endpoint).")
    parser.add_argument("--k-minus", default="191/16", help="Exact dyadic k_- (default 191/16 = 11.9375).")
    parser.add_argument("--k-plus", default="12", help="Exact dyadic k_+ (default 12).")
    parser.add_argument("--k-lo", default="479/40", help="Optional sharper rational k_lo in (k_-, k_+), or empty.")
    parser.add_argument("--k-hi", default="1199/100", help="Optional sharper rational k_hi in (k_lo, k_+), or empty.")
    parser.add_argument("--l-ep", type=int, default=20, help="Endpoint L (18 or 20).")
    parser.add_argument("--l-r2", type=int, default=60, help="Endpoint L_r2.")
    parser.add_argument("--ep-cut", default="2,5,11", help="Endpoint cutoff indices i_c1,i_c2,i_c3.")
    parser.add_argument("--timings", action="store_true", help="Print timings to stderr.")
    args = parser.parse_args()

    k0_f = Fraction(35, 8)
    require(k0_f * k0_f < Fraction(9, 2) ** 2 and Fraction(9, 2) < Fraction(13, 2), "Part A arithmetic")
    km_f = Fraction(args.k_minus)
    kp_f = Fraction(args.k_plus)
    k_lo_f = Fraction(args.k_lo) if args.k_lo else None
    k_hi_f = Fraction(args.k_hi) if args.k_hi else None
    ep_cut = tuple(int(x) for x in args.ep_cut.split(","))
    require(len(ep_cut) == 3, "bad --ep-cut")

    t0 = time.time()
    v2 = VerifierV2(L_max=args.l_ep, K_u=14, K_f=12, K_w_hi=24,
                    use_v2_spec=True, show_timings=args.timings)
    g_o_f = Fraction(19, 2)
    g_e_f = Fraction(13, 2)
    require(g_o_f >= Fraction(9), "g_o < 9")
    certify_k0_gaps(v2.ver, g_o_f, g_e_f)
    s_lo_end, s_hi_end = run_corridor(
        v2, k0_f, km_f, args.l_ep, ep_cut, check_part_a=True, lo_gap_f=g_o_f)
    s_top, k_lo_cert, k_hi_cert = run_endpoint(
        v2, km_f, kp_f, s_lo_end, args.l_ep, args.l_r2, ep_cut, k_lo_f, k_hi_f)
    print(f"\nCERTIFIED: {k_lo_cert} ({float(k_lo_cert):.6f}) < k_c <= {k_hi_cert} ({float(k_hi_cert):.6f}), "
          f"width <= {k_hi_cert - k_lo_cert} ({float(k_hi_cert - k_lo_cert):.6f}), "
          f"and lim_{{k -> k_c^-}} lambda(k) = -nu_0.")
    if args.timings:
        print(f"[time] ALL wall={time.time()-t0:.1f}s total_cpu={time.process_time():.1f}s", file=sys.stderr)
