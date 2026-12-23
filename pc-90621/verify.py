"""Rigorous ball-arithmetic verifier for PC-90621 (upper bound on k_c).

Certifies that at a given rational wavenumber k > 0 (default 61/5 = 12.2), the
linearized three-dimensional hard-sphere Boltzmann operator B_k = L - i k xi_z
has no real eigenvalue in (-nu_0, 0] in the shear sector S, and hence k_c <= k.

Every mathematical inequality relied on by the proof is checked in exact
rational arithmetic (fractions.Fraction), exact overflow-checked 64-bit signed
integer arithmetic (numpy.int64, used solely for two-limb fixed-point radial
block accumulation with every quantization and truncation error bounded in
arb), or rigorous ball arithmetic (python-flint arb, acb, arb_poly, arb_series,
arb_mat), using explicit require() calls (raising RuntimeError) so checks
remain active under python -O. Floating-point arithmetic (numpy.float64) is
used solely to propose uncertified candidate matrices (approximate Cholesky
factors, orthogonal matrices, and an approximate coupling matrix X), step
sizes delta, backward-recurrence padding lengths, and integer rounding targets;
every candidate and rounding error is verified strictly in ball arithmetic.

Usage:
  python verify.py [k] [--timings]
  (default k = 61/5; --timings writes wall/CPU timings to stderr only, leaving
  stdout deterministic.)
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
from flint import arb, acb, arb_mat, arb_poly, arb_series, ctx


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
    """Rigorous (lam_min_lb, lam_max_ub) for every real symmetric A in M."""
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

def split_i64_25(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Exact split X = hi * 2^25 + lo with |hi| <= 2^25 and 0 <= lo < 2^25."""
    require(X.dtype == np.int64, "split_i64_25 expects int64")
    mn = int(X.min()); mx = int(X.max())
    require(mn >= -_I50 and mx < _I50, f"split_i64_25 out of range: [{mn}, {mx}]")
    hi = X >> 25
    lo = X - (hi << 25)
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
    rmax = (c + rad).upper()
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

def certify_bound_A(kap2_frac: Fraction = Fraction(3, 10)) -> tuple[arb, arb]:
    kap2 = arb_from_frac(kap2_frac)
    two_k2 = 2 * kap2
    x0 = arb(2) / 5
    best = (2 * (x0 * x0 + two_k2)).upper()
    x1 = arb(6)
    N = 1400
    sqpi_half = arb.pi().sqrt() / 2
    for i in range(N):
        a = x0 + (x1 - x0) * i / N
        b = x0 + (x1 - x0) * (i + 1) / N
        Fa = sqpi_half * (-a * a).exp() * acb(0, a).erf().imag
        val = (2 * (b + two_k2 / a) * (Fa + (b - a))).upper()
        if val > best:
            best = val
    require(arb(1).exp() - 1 < 2, 'arb(1).exp() - 1 < 2')
    b3 = ((1 + two_k2 / (x1 * x1)) * (1 + 1 / (x1 * x1) + 2 * x1 * x1 * (-(2 * x1 - 1)).exp())).upper()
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
    lh2 = (arb(2 * ell + 1) / 2) ** 2
    R = arb(100) if r_start.upper() < arb(100) else r_start.upper()
    best = arb(0)
    if r_start < R:
        N = 200
        for i in range(N):
            a = r_start * ((R / r_start) ** (arb(i) / N))
            b = r_start * ((R / r_start) ** (arb(i + 1) / N))
            val = (C1 * b * b / (lh2 + kap2 * b * b) / D_arb(a)).upper()
            if val > best:
                best = val
    b3 = ((C1 / kap2) / D_arb(R)).upper()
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
        m_sub = 6 if ell >= 6 else 4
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
        S_sub = [max(x.upper() for x in row) for row in S_fine]
        max_S_val = max(S_sub)
        for idx, i in enumerate(range(start_i, end_i)):
            d = degs[idx]
            a_g = arb_from_frac(gal_edges[i]); b_g = arb_from_frac(gal_edges[i + 1])
            h_g = b_g - a_g
            js_max = max((J_arb(his[s]) + S_sub[s - s_start]).upper() for s in gal_to_subs[i])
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
        "G": G_tilde, "glo": glo, "ghi": ghi,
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
    Writes P_ell'(mu) / mu = q(mu^2) and encloses ns * (1 - u) * q(u)^2 over [0, 1]."""
    require(ell >= 2 and ell % 2 == 0, f"Expected even ell >= 2, got {ell}")
    old_prec = ctx.prec
    ctx.prec = 256
    ns_f, dp = y_l_poly_frac(ell)
    for k in range(ell // 2):
        require(dp[2 * k] == 0, "Even-degree term in P_ell' for even ell")
    qp = arb_poly([arb_from_frac(dp[2 * k + 1]) for k in range(ell // 2)])
    ns = arb_from_frac(ns_f)
    best = arb(0)
    for i in range(n_sub):
        ub = (arb(i) / n_sub).union(arb(i + 1) / n_sub)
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
        require(int(np.int64(-1) >> 4) == -1 and int(np.int64(-17) >> 4) == -2
                and int(np.int64(-1) >> 25) == -1, "int64 right shift must be arithmetic (floor)")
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

        self.rho_w = arb(3)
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
                K_hi=48, K_tm=16, K_u=K_u, K_d=12, rho_val=4, work_prec=work_prec,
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
                    al = base_alpha[s] * w
                    es_sum += es_list[s] * w
                alphas.append(al)
                pv = (al * hp_ub[s]).upper()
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

    def _compute_P_proj(self, target_ls, N_tgt, src_ls, src_off, N_src, get_tm, q_gal) -> tuple[arb_mat, arb]:
        """Compute P (N_tgt x N_src) with row (l, i, k) = sqrt(q_{l, i}) * <e_{i, k}, P_l F U_src>,
        so that Q_{N, i} = I_{I_i} - P_{N, i} gives U_src^* F^* T_mid F U_src = full - P^T P.
        Returns (P_poly, op_err_ub) with ||P_exact - P_poly||_2 <= op_err_ub.
        """
        Ku = self.K_u
        io = self.inv_odd
        P = arb_mat(N_tgt, N_src)
        err_sq = arb(0)
        row = 0
        for il, l in enumerate(target_ls):
            sec = self.secs[l]
            st, en = sec["start_i"], sec["end_i"]
            for idx_i, i in enumerate(range(st, en)):
                d = sec["degs"][idx_i]
                d1 = d + 1
                sqq = q_gal[(l, i)].sqrt()
                subs = self.gal_to_subs[i]
                for j, lp in enumerate(src_ls):
                    sp = self.secs[lp]
                    acc = arb_mat(d1, sp["N"])
                    e_row = [arb(0)] * d1
                    for s in subs:
                        ds_s = self.ds_w[s]
                        ft = get_tm(il, j, s)
                        fc = ft.p.coeffs()
                        nf = len(fc)
                        hp = []
                        for p_idx in range(Ku + d):
                            v = arb(0)
                            for m in range(p_idx & 1, nf, 2):
                                v += fc[m] * io[p_idx + m]
                            hp.append(v * ds_s)
                        eps = self.E_sub[(i, s)]
                        eub = self.E_ub[(i, s)]
                        W = arb_mat(d1, Ku)
                        for k in range(d1):
                            ep = eps[k]
                            for a in range(Ku):
                                v = arb(0)
                                for m, em in enumerate(ep):
                                    v += em * hp[a + m]
                                W[k, a] = v * sqq
                        acc += W * sp["CT_list"][s]
                        ebase = 2 * ds_s * sqq * (ft.err * sp["un_l2"][s] + ft.abs_ub() * sp["eu_l2"][s])
                        for k in range(d1):
                            e_row[k] += ebase * eub[k]
                    arb_mat_put_block(P, row, src_off[lp], acc)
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
        sd_lo, _ = certify_sym_eigs(Sd) if d > 0 else (s0_lo, s0_lo)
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Rigorous upper-bound verifier for PC-90621.")
    parser.add_argument("k", nargs="?", default="61/5", help="Rational wavenumber k > 0 (e.g. 61/5 or 12.2).")
    parser.add_argument("--timings", action="store_true", help="Print wall/CPU timings to stderr.")
    args = parser.parse_args()
    k_arg = Fraction(args.k)
    ver = Verifier(L=12, L2=24, K_u=12, K_f=12, K_w_hi=36, work_prec=128, show_timings=args.timings)
    ver.cover_upper_bound(k_arg)
