#!/usr/bin/env python3
"""Rigorous computer-assisted proof verifier for PC-90617 (upper bound on K*).

Certifies that for an explicit rational parameter U (default 1943271/2000000 =
0.9716355), the Chirikov standard map
    T_K(x, y) = (x + y', y'),   y' = y - (K / (2*pi)) * sin(2*pi*x)
on (R/Z) x R admits NO rotational invariant circle for ANY real K >= U.

Combined with the analytic one-step exclusion for K >= 2 (a_1 = 1 - K/2 <= 0),
this program certifies the entire continuum [U, 2] x [1/2, 1] on the symmetry
line x = 0:
  1. Macroscopic region [U, 2] x [1/2, 1] outside [U, K_top] x [z_0(K) +- b_0 Z_out],
     via cover.cpp (IEEE-754 FE_UPWARD directed rounding, D=2 Taylor model,
     concave Riccati upper bound).
  2. Golden strip [U, K_top] x [z_0(K) +- b_0 Z_out], via K-dependent 3D
     Chebyshev-Bernstein R^3 renormalization (pure python-flint arb/acb/fmpz_mat)
     from n_0 = 6 to N = 6 + 3*S, excluding the supercritical core [-Z_out, Z_out]
     on each peeled K-slice and the annulus [-Z_out, -Z_in] U [Z_in, Z_out] on
     each surviving K-slice via cover.cpp (concave Mobius Riccati upper bound).

Dependencies: Python 3 standard library, python-flint (arb, acb, fmpz_mat), and
g++ (C++20, compiling the companion file cover.cpp).
No IEEE-754 float/complex arithmetic, no numpy, and no assert statements are
used in this Python file. All numbers passed to cover.cpp are exact dyadic
integer pairs (man, exp) with |man| < 2^53 and -960 <= exp <= 960.
"""

import argparse
from fractions import Fraction
import multiprocessing as mp
import os
import subprocess
import sys
import tempfile
import time

import flint
from flint import acb, arb, arb_mat, fmpz_mat


class VerificationError(RuntimeError):
    """Raised whenever any certified check fails."""


def require(cond, msg):
    if not cond:
        raise VerificationError(msg)


FULL_AREA_HEX = "0x00000010000000000000000000000000"  # 2^100
ME_LIM = 1 << 53
ME_EXP_MIN = -960
ME_EXP_MAX = 960

CXX_FLAGS = [
    "-O2",
    "-std=c++20",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-frounding-math",
    "-ffp-contract=off",
    "-fno-fast-math",
    "-fno-associative-math",
    "-fsigned-zeros",
    "-mfpmath=sse",
    "-fno-tree-vectorize",
]


# ---------------------------------------------------------------------------
# Exact / ball-arithmetic utilities (zero float)
# ---------------------------------------------------------------------------

def frac_to_arb(f):
    return arb(f.numerator) / arb(f.denominator)


def frac_to_dyadic(f, bits=48):
    num = f.numerator << bits
    den = f.denominator
    if num >= 0:
        c = (num + den // 2) // den
    else:
        c = -(((-num) + den // 2) // den)
    return Fraction(c, 1 << bits)


def frac_round_fixed(f, B):
    num = f.numerator << B
    den = f.denominator
    if num >= 0:
        return (num + den // 2) // den
    return -(((-num) + den // 2) // den)


def arb_nearest_int(x):
    require(x.is_finite(), "arb_nearest_int: non-finite input")
    man, exp = x.mid().man_exp()
    man = int(man)
    exp = int(exp)
    if man == 0:
        return 0
    if exp >= 0:
        return man << exp
    k = -exp
    if man >= 0:
        return (man + (1 << (k - 1))) >> k
    return -(((-man) + (1 << (k - 1))) >> k)


def arb_to_dyadic_frac(x, bits=48):
    require(x.is_finite(), "arb_to_dyadic_frac: non-finite input")
    man, exp = x.mid().man_exp()
    man = int(man)
    exp = int(exp)
    sh = exp + bits
    if sh >= 0:
        c = man << sh
    else:
        k = -sh
        c = (man + (1 << (k - 1))) >> k if man >= 0 else -(((-man) + (1 << (k - 1))) >> k)
    return Fraction(c, 1 << bits)


def arb_to_fixed(x, B, invS):
    require(x.is_finite(), "arb_to_fixed: non-finite input")
    man, exp = x.mid().man_exp()
    man = int(man)
    exp = int(exp)
    sh = exp + B
    if sh >= 0:
        c = man << sh
    else:
        k = -sh
        c = (man + (1 << (k - 1))) >> k if man >= 0 else -(((-man) + (1 << (k - 1))) >> k)
    err = abs(x - arb(c) * invS).abs_upper()
    return c, err


def _arb_to_me_raw(x):
    require(x.is_finite(), "_arb_to_me_raw: non-finite")
    u = x.abs_upper()
    m, e = u.man_exp()
    return (int(m), int(e))


def _me_raw_to_arb(me):
    m, e = me
    return arb(m) * (arb(2) ** e)


# Exact IEEE-754-safe dyadic (man, exp) serialization (|man| < 2^53, -960 <= exp <= 960)

def me_to_frac(me):
    m, e = me
    if m == 0:
        return Fraction(0)
    if e >= 0:
        return Fraction(m << e, 1)
    return Fraction(m, 1 << (-e))


def _check_me(m, e):
    require(-ME_LIM < m < ME_LIM, f"me mantissa overflow: {m}")
    require(ME_EXP_MIN <= e <= ME_EXP_MAX, f"me exponent out of range: {e}")
    return (m, e)


def frac_to_me_exact(f):
    if f == 0:
        return (0, 0)
    num = f.numerator
    den = f.denominator
    require(den > 0 and (den & (den - 1)) == 0, f"frac_to_me_exact: not dyadic: {f}")
    e = -(den.bit_length() - 1)
    while (num & 1) == 0 and e < ME_EXP_MAX:
        num >>= 1
        e += 1
    me = _check_me(num, e)
    require(me_to_frac(me) == f, "frac_to_me_exact: mismatch")
    return me


def frac_to_me_floor(f):
    if f == 0:
        return (0, 0)
    an = abs(f.numerator)
    ad = f.denominator
    # Pick e so |f| * 2^{-e} fits in 52 bits
    bl = an.bit_length() - ad.bit_length()
    e = bl - 51
    if e < ME_EXP_MIN:
        e = ME_EXP_MIN
    if e >= 0:
        m = f.numerator // (ad << e)
    else:
        m = (f.numerator << (-e)) // ad
    while abs(m) >= ME_LIM:
        m >>= 1  # Python >> is exact floor division for negative ints too
        e += 1
    me = _check_me(m, e)
    require(me_to_frac(me) <= f, "frac_to_me_floor: failed")
    return me


def frac_to_me_ceil(f):
    m, e = frac_to_me_floor(-f)
    me = _check_me(-m, e)
    require(me_to_frac(me) >= f, "frac_to_me_ceil: failed")
    return me


def arb_ub_to_me_ceil(x):
    require(x.is_finite() and x >= arb(0), "arb_ub_to_me_ceil: bad input")
    u = x.abs_upper()
    man, exp = u.man_exp()
    man = int(man)
    exp = int(exp)
    if man == 0:
        return (0, 0)
    require(man > 0, "arb_ub_to_me_ceil: negative")
    bl = man.bit_length()
    if bl > 53:
        sh = bl - 53
        man = (man + (1 << sh) - 1) >> sh
        exp += sh
        if man >= ME_LIM:
            man = (man + 1) >> 1
            exp += 1
    if exp < ME_EXP_MIN:
        sh = ME_EXP_MIN - exp
        man = (man + (1 << sh) - 1) >> sh
        exp = ME_EXP_MIN
    me = _check_me(man, exp)
    with flint.ctx.workprec(max(128, bl + 32)):
        require(arb(me[0]) * (arb(2) ** me[1]) >= u, "arb_ub_to_me_ceil: check failed")
    return me


def int_fixed_to_me_near(c, B):
    """Round exact c * 2^{-B} to (m, e) with |m| < 2^53, -960 <= e <= 960.
    Returns (m, e, err_int_scaled_B) where |c * 2^{-B} - m * 2^e| = err_int * 2^{-B}
    (since e >= -B always when B <= 960).
    """
    require(0 <= B <= 960, "int_fixed_to_me_near: bad B")
    if c == 0:
        return 0, 0, 0
    ac = abs(c)
    bl = ac.bit_length()
    if bl <= 53:
        return c, -B, 0
    sh = bl - 53
    am = (ac + (1 << (sh - 1))) >> sh
    if am >= ME_LIM:
        am >>= 1
        sh += 1
    m = am if c > 0 else -am
    e = sh - B
    _check_me(m, e)
    err_int = abs(c - (m << sh))
    return m, e, err_int


def fmt_me(me):
    return f"{me[0]} {me[1]}"


def ieee754_bits_to_frac(hex_str):
    """Parse exact 64-bit IEEE-754 binary64 hex string into a finite Fraction (zero float)."""
    require(hex_str.startswith("0x") and len(hex_str) == 18, f"bad hex bits: {hex_str}")
    b = int(hex_str, 16)
    sign = (b >> 63) & 1
    exp = (b >> 52) & 0x7FF
    frac = b & ((1 << 52) - 1)
    require(exp != 0x7FF, f"non-finite IEEE-754 bits: {hex_str}")
    if exp == 0:
        if frac == 0:
            return Fraction(0)
        val = Fraction(frac, 1 << 1074)
    else:
        man = (1 << 52) | frac
        e = exp - 1023 - 52
        val = Fraction(man << e, 1) if e >= 0 else Fraction(man, 1 << (-e))
    return -val if sign else val


def _fmt_pos_frac(num, den, sig, round_up):
    if num == 0:
        return "0." + "0" * (sig - 1) + "e+00"
    bl = num.bit_length() - den.bit_length()
    e10 = (bl * 30103) // 100000
    def cmp_pow10(e):
        if e >= 0:
            p = 10 ** e
            return -1 if num < den * p else (0 if num == den * p else 1)
        p = 10 ** (-e)
        return -1 if num * p < den else (0 if num * p == den else 1)
    while cmp_pow10(e10) < 0:
        e10 -= 1
    while cmp_pow10(e10 + 1) >= 0:
        e10 += 1
    sh = sig - 1 - e10
    if sh >= 0:
        a, b = num * (10 ** sh), den
    else:
        a, b = num, den * (10 ** (-sh))
    d = (a + b - 1) // b if round_up else (a // b)
    if d >= 10 ** sig:
        d = (d + 9) // 10 if round_up else (d // 10)
        e10 += 1
    s = str(d)
    return f"{s[0]}.{s[1:]}e{e10:+03d}"


def fmt_ub(x, sig=3):
    """Outward-rounded (ceiling) scientific notation for nonnegative arb x."""
    if not x.is_finite():
        return "inf"
    u = x.abs_upper()
    man, exp = u.man_exp()
    man, exp = int(man), int(exp)
    if man == 0:
        return "0." + "0" * (sig - 1) + "e+00"
    require(abs(exp) <= 200000, "fmt_ub: exponent out of range")
    if exp >= 0:
        return _fmt_pos_frac(man << exp, 1, sig, True)
    return _fmt_pos_frac(man, 1 << (-exp), sig, True)


def fmt_ub_frac(f, sig=3):
    """Outward-rounded (ceiling) scientific notation for nonnegative Fraction f."""
    require(f >= 0, "fmt_ub_frac: negative")
    return _fmt_pos_frac(f.numerator, f.denominator, sig, True)


def fmt_lb_frac(f, sig=3):
    """Inward-rounded (floor) scientific notation for nonnegative Fraction f."""
    require(f >= 0, "fmt_lb_frac: negative")
    return _fmt_pos_frac(f.numerator, f.denominator, sig, False)


def fmt_frac_approx(f, sig=3):
    if f == 0:
        return "+0." + "0" * (sig - 1) + "e+00"
    sgn = "+" if f > 0 else "-"
    af = abs(f)
    return sgn + _fmt_pos_frac(af.numerator, af.denominator, sig, True)


def fmt_dt(ns0, ns1):
    v = (ns1 - ns0 + 50_000_000) // 100_000_000
    return f"{v // 10}.{v % 10}"


def ceil_log_ratio(num_digits_f, R_f):
    require(R_f > 1, "ceil_log_ratio: R <= 1")
    with flint.ctx.workprec(96):
        val = frac_to_arb(num_digits_f) * arb(10).log() / frac_to_arb(R_f).log()
        m = arb_nearest_int(val.abs_upper()) + 1
        return max(1, m)


def choose_M3(R_f, RK_f, d_f, pad=Fraction(7, 2)):
    return (
        ceil_log_ratio(d_f + pad, R_f[0]),
        ceil_log_ratio(d_f + pad, R_f[1]),
        ceil_log_ratio(d_f + pad, RK_f),
    )


def fibonacci_list(n):
    fib = [0, 1]
    while len(fib) <= n:
        fib.append(fib[-1] + fib[-2])
    return fib


def make_dct_mat(M):
    nodes = [arb(2 * j + 1) / (2 * M) for j in range(M)]
    u = [t.cos_pi() for t in nodes]
    invM = arb(1) / M
    two_invM = arb(2) / M
    rows = []
    for m in range(M):
        sc = invM if m == 0 else two_invM
        rows.append([sc * (m * t).cos_pi() for t in nodes])
    return arb_mat(rows), u


def cheb_trunc_err_3d(H, Rx_f, Rz_f, RK_f, Mx, Mz, MK):
    """Rigorous upper bound on sup_{[-1,1]^3} |h - I_{Mx, Mz, MK}(h)| when
    sup_{E_{Rx} x E_{Rz} x E_{RK}} |h| <= H (3D Chebyshev-Gauss aliasing)."""
    require(Mx >= 1 and Mz >= 1 and MK >= 1, "cheb_trunc_err_3d: M < 1")
    require(Rx_f > 1 and Rz_f > 1 and RK_f > 1, "cheb_trunc_err_3d: R <= 1")
    require(H.is_finite() and H >= arb(0), "cheb_trunc_err_3d: invalid H")
    with flint.ctx.workprec(128):
        Rx = frac_to_arb(Rx_f)
        Rz = frac_to_arb(Rz_f)
        RK = frac_to_arb(RK_f)
        sx = (Rx + 1) / (Rx - 1)
        sz = (Rz + 1) / (Rz - 1)
        sk = (RK + 1) / (RK - 1)
        tx = (Rx ** (1 - Mx)) / (Rx - 1)
        tz = (Rz ** (1 - Mz)) / (Rz - 1)
        tk = (RK ** (1 - MK)) / (RK - 1)
        return (4 * H * (tx * sz * sk + sx * tz * sk + sx * sz * tk)).abs_upper()


def cheb_deriv1_err_1d(eps, H, R_f, M):
    """Rigorous upper bound on sup_{[-1,1]} |g' - q'| when g is holomorphic on
    E_R with |g| <= H, deg(q) < M, and sup_{[-1,1]} |g - q| <= eps.
    Uses subtraction-free sum_{m>=M} m^2 q^m, q = 1/R.
    """
    require(M >= 1 and R_f > 1, "cheb_deriv1_err_1d: bad M/R")
    require(eps.is_finite() and eps >= arb(0) and H.is_finite() and H >= arb(0),
            "cheb_deriv1_err_1d: bad eps/H")
    with flint.ctx.workprec(128):
        # 2 * sum_{m=1}^{M-1} m^2 = (M - 1) * M * (2*M - 1) // 3
        s_in = ((M - 1) * M * (2 * M - 1)) // 3
        q = arb(1) / frac_to_arb(R_f)
        omq = 1 - q
        require(omq > arb(0), "cheb_deriv1_err_1d: q >= 1")
        Ma = arb(M)
        tail = (q ** M) * (Ma * Ma / omq + 2 * Ma * q / (omq * omq)
                           + q * (1 + q) / (omq * omq * omq))
        return (arb(s_in) * eps + 2 * H * tail).abs_upper()


def cheb_deriv_max_on_ellipse(M, r):
    """Subtraction-free rigorous upper bounds on max_{cl(E_r)} |T_m^{(d)}| = T_m^{(d)}(a_r)
    for d = 0, 1, 2 and 0 <= m < M, r >= 1."""
    require(M >= 0 and r.is_finite() and r >= arb(1), "cheb_deriv_max_on_ellipse: bad input")
    if M == 0:
        return [], [], []
    inv_r = 1 / r
    rp = arb(1)
    rm = arb(1)
    t0 = []
    for _ in range(M):
        t0.append((rp + rm) / 2)
        rp = rp * r
        rm = rm * inv_r
    u = [arb(1)]
    if M >= 2:
        u.append(2 * t0[1])
    for k in range(2, M):
        u.append(u[k - 2] + 2 * t0[k])
    t1 = [arb(0)] + [m * u[m - 1] for m in range(1, M)]
    up = [arb(0)]
    if M >= 2:
        up.append(arb(2))
    for k in range(2, M):
        up.append(up[k - 2] + 2 * t1[k])
    t2 = [arb(0)] + [m * up[m - 1] for m in range(1, M)]
    return ([x.abs_upper() for x in t0],
            [x.abs_upper() for x in t1],
            [x.abs_upper() for x in t2])


def outer_RK_for_disk(I_f, Kref_f, rho_f):
    """Return exact Fraction R_K > 1 such that K(cl(E_{R_K})) subset cl(B(Kref, rho)),
    where K(t) = Km + Kh * t for I_f = (Ka, Kb). Verified in exact Fraction."""
    Ka, Kb = I_f
    require(Kb > Ka and rho_f > 0, "outer_RK_for_disk: bad interval")
    Km = (Ka + Kb) / 2
    Kh = (Kb - Ka) / 2
    rem = rho_f - abs(Km - Kref_f)
    require(rem > Kh, "outer_RK_for_disk: interval not strictly inside disk")
    a_max = rem / Kh  # need (R + 1/R)/2 <= a_max, i.e. R <= a_max + sqrt(a_max^2 - 1)
    with flint.ctx.workprec(128):
        aa = frac_to_arb(a_max)
        r_lo = (aa + (aa * aa - 1).sqrt()).abs_lower()
        q = arb_nearest_int(r_lo * 1000) - 2
    RK = Fraction(q, 1000)
    while RK > 1 and (RK + 1 / RK) > 2 * a_max:
        RK -= Fraction(1, 1000)
    require(RK > 1, "outer_RK_for_disk: RK <= 1")
    require(abs(Km - Kref_f) + Kh * (RK + 1 / RK) / 2 <= rho_f,
            "outer_RK_for_disk: inclusion failed")
    return RK


def inner_rK_for_disk(I_f, Kref_f, rho_f, RK_f):
    """Return exact Fraction r_K in (1, RK_f) such that cl(B(Kref, rho)) subset K(cl(E_{r_K})).
    Uses |t| <= b_r = (r - 1/r)/2 => |t-1| + |t+1| <= 2*sqrt(1+|t|^2) <= r + 1/r.
    Verified in exact Fraction."""
    Ka, Kb = I_f
    Km = (Ka + Kb) / 2
    Kh = (Kb - Ka) / 2
    b_need = (abs(Km - Kref_f) + rho_f) / Kh
    with flint.ctx.workprec(128):
        bb = frac_to_arb(b_need)
        r_hi = (bb + (bb * bb + 1).sqrt()).abs_upper()
        q = arb_nearest_int(r_hi * 1000) + 2
    rK = Fraction(q, 1000)
    while (rK - 1 / rK) < 2 * b_need:
        rK += Fraction(1, 1000)
    require(1 < rK < RK_f, f"inner_rK_for_disk: need 1 < {rK} < {RK_f}")
    require(abs(Km - Kref_f) + rho_f <= Kh * (rK - 1 / rK) / 2,
            "inner_rK_for_disk: inclusion failed")
    return rK


def arc_disk_K(e_f, f_f, Kref, rho):
    """Enclose the circular arc {Kref + rho * exp(i*pi*t) : t in [e_f, f_f]} in
    a disk {K_c + K_1 * e_K : |e_K| <= 1} with exact-midpoint K_c in cl(B(Kref, rho)).
    Uses the chord-midpoint lemma: for 0 <= a <= pi/2 and |d| <= a,
    |exp(i*d) - cos(a)| <= sin(a).
    """
    h_f = (f_f - e_f) / 2
    if h_f >= Fraction(1, 2):
        Kc = acb(Kref.mid(), arb(0))
        K1 = (rho + abs(Kref - Kc.real)).abs_upper()
        require(abs(Kc - Kref) <= rho, "arc_disk_K: center outside disk")
        return Kc, K1
    t0 = frac_to_arb((e_f + f_f) / 2)
    ha = frac_to_arb(h_f)
    sa, ca = ha.sin_cos_pi()
    s0, c0 = t0.sin_cos_pi()
    Kc_ball = acb(Kref) + rho * ca * acb(c0, s0)
    Kc = acb(Kc_ball.real.mid(), Kc_ball.imag.mid())
    K1 = (rho * sa + abs(Kc_ball - Kc)).abs_upper()
    require(abs(Kc - Kref) <= rho, "arc_disk_K: chord center outside disk")
    require(K1.is_finite() and K1 >= arb(0), "arc_disk_K: bad K1")
    return Kc, K1


# ---------------------------------------------------------------------------
# Stage 1: Base pair (F_6, G_6) on 3D (X, Z, K)
# ---------------------------------------------------------------------------

def iter_G0_arb(x, z, p, q, ck2, ck4):
    y = z + ck4 * (2 * x).sin_pi()
    xi = 0
    xf = x
    for _ in range(q):
        y = y - ck2 * (2 * xf).sin_pi()
        xf = xf + y
        k = arb_nearest_int(xf)
        if k:
            xf = xf - k
            xi += k
    zp = y - ck4 * (2 * xf).sin_pi()
    xp = xf + (xi - p)
    return xp, zp


def certify_base_torus_3d(p, q, Kref_f, rho_f, lam0, dom, Rx_f, Rz_f,
                          nx0=32, nz0=32, H_cap_x=20, H_cap_z=160,
                          max_depth=16, prec=64):
    """Rigorous upper bound on |Lambda_0(K)^{-1} F_0^p G_0(K)^q Lambda_0(K)| over
    cl(E_{Rx}) x cl(E_{Rz}) x cl(B(Kref, rho)), by covering the half 3-torus
    (tx, tz, tK) in [0, 1] x [0, 2] x [0, 2] (volume 4) using 1st-order complex
    affine arithmetic with noise symbols (e_0=tx, e_1=tz, e_2=K, ...).
    """
    require(Rx_f > 1 and Rz_f > 1 and rho_f > 0, "certify_base_torus_3d: bad R/rho")
    z0_f, s0_f, c2_f, c4_f, ax_f, bz_f = lam0
    require(ax_f != 0 and bz_f != 0, "certify_base_torus_3d: degenerate Lambda_0")
    with flint.ctx.workprec(prec):
        Kref = frac_to_arb(Kref_f)
        rho = frac_to_arb(rho_f)
        K_max = (abs(Kref) + rho).abs_upper()
        pi = arb.pi()
        pi2 = pi * pi
        inv_2pi = 1 / (2 * pi)
        inv_4pi = 1 / (4 * pi)
        piK = (pi * K_max).abs_upper()
        z0, s0, c2, c4, ax, bz = map(frac_to_arb, lam0)
        xa, xb, za, zb = map(frac_to_arb, dom)
        xm, xh = (xa + xb) / 2, (xb - xa) / 2
        zm, zh = (za + zb) / 2, (zb - za) / 2
        Rx = frac_to_arb(Rx_f)
        Rz = frac_to_arb(Rz_f)
        ax_e, bx_e = (Rx + 1 / Rx) / 2, (Rx - 1 / Rx) / 2
        az_e, bz_e = (Rz + 1 / Rz) / 2, (Rz - 1 / Rz) / 2
        u_d2 = (pi2 * ax_e / 2).abs_upper()
        v_d2 = (pi2 * az_e / 2).abs_upper()
        cap_x = arb(H_cap_x)
        cap_z = arb(H_cap_z)
        one = arb(1)
        two = arb(2)
        thirty = arb(30)
        czero = acb(0)
        abs_ax, abs_bz = abs(ax), abs(bz)
        abs_xh, abs_zh = abs(xh), abs(zh)
        abs_2c2, abs_12c4 = abs(2 * c2), abs(12 * c4)
        arc_cache = {}

        def get_arc(ef, ff):
            key = (ef, ff)
            val = arc_cache.get(key)
            if val is None:
                Kc, K1 = arc_disk_K(ef, ff, Kref, rho)
                val = (Kc, K1, Kc * inv_2pi, Kc * inv_4pi, Kc / 2,
                       z0 + s0 * (Kc - Kref), s0 * K1, K1 * inv_2pi, K1 * inv_4pi)
                arc_cache[key] = val
            return val

        def eval_box(af, bf, cf, df, ef, ff):
            Kc, K1, ck2, ck4, half_K, z0c, s0K1, K1_2pi, K1_4pi = get_arc(ef, ff)
            tx0 = frac_to_arb((af + bf) / 2)
            hx = frac_to_arb((bf - af) / 2)
            tz0 = frac_to_arb((cf + df) / 2)
            hz = frac_to_arb((df - cf) / 2)
            sx, cx = tx0.sin_cos_pi()
            sz, cz = tz0.sin_cos_pi()
            u0 = acb(ax_e * cx, bx_e * sx)
            u1 = acb(-pi * ax_e * sx, pi * bx_e * cx) * hx
            ru0 = (u_d2 * hx * hx).abs_upper()
            v0 = acb(az_e * cz, bz_e * sz)
            v1 = acb(-pi * az_e * sz, pi * bz_e * cz) * hz
            rv0 = (v_d2 * hz * hz).abs_upper()

            x0 = ax * (xm + xh * u0)
            a_list = [ax * xh * u1, czero, czero, acb((abs_ax * abs_xh * ru0).abs_upper())]
            xc = acb(x0.real.mid(), x0.imag.mid())
            rx = (abs(x0 - xc) + abs(a_list[0]) + abs(a_list[3])).abs_upper()
            if not (rx < one):
                return None, 0
            im_m = (2 * pi * (abs(xc.imag) + rx)).abs_upper()
            if not (im_m < thirty):
                return None, 0
            ch = im_m.cosh()
            sc, cc = (2 * xc).sin_cos_pi()
            xc2 = xc * xc
            gc = z0c + c2 * xc2 + c4 * xc2 * xc2 + ck4 * sc
            gp = (2 * c2 + 4 * c4 * xc2) * xc + half_K * cc
            gK1 = s0K1 + K1_4pi * sc
            xm_ub = (abs(xc) + rx).abs_upper()
            gpp = (abs_2c2 + abs_12c4 * xm_ub * xm_ub + piK * ch).abs_upper()
            rem_y0 = (gpp * rx * rx / 2 + ch * rx * K1 / 2 + abs_bz * abs_zh * rv0).abs_upper()
            y0 = gc + gp * (x0 - xc) + bz * (zm + zh * v0)
            b_list = [gp * a_list[0], bz * zh * v1, gK1, gp * a_list[3], acb(rem_y0)]
            a_list.append(czero)

            def best_dir():
                s0v = abs(a_list[0]).abs_upper()
                s1v = abs(a_list[1]).abs_upper()
                s2v = abs(a_list[2]).abs_upper()
                if s2v >= s0v and s2v >= s1v:
                    return 2
                return 0 if s0v >= s1v else 1

            xi = 0
            for _ in range(q):
                if not x0.is_finite():
                    return None, best_dir()
                k = arb_nearest_int(x0.real)
                if k:
                    x0 = x0 - k
                    xi += k
                xc = acb(x0.real.mid(), x0.imag.mid())
                rad_x = abs(x0 - xc)
                for av in a_list:
                    rad_x += abs(av)
                r_tot = rad_x.abs_upper()
                if not (r_tot < one):
                    return None, best_dir()
                im_m = (2 * pi * (abs(xc.imag) + r_tot)).abs_upper()
                if not (im_m < thirty):
                    return None, best_dir()
                ch = im_m.cosh()
                sc, cc = (2 * xc).sin_cos_pi()
                kc = -Kc * cc
                rem = (ch * r_tot * (piK * r_tot + K1)).abs_upper()
                if not rem.is_finite():
                    return None, best_dir()
                y0 = y0 - ck2 * sc + kc * (x0 - xc)
                x0 = x0 + y0
                dK_term = -K1_2pi * sc
                for i in range(len(a_list)):
                    bi = b_list[i] + kc * a_list[i]
                    if i == 2:
                        bi = bi + dK_term
                    b_list[i] = bi
                    a_list[i] = a_list[i] + bi
                rc = acb(rem)
                b_list.append(rc)
                a_list.append(rc)

            xp0 = x0 + (xi - p)
            if not (xp0.is_finite() and y0.is_finite()):
                return None, best_dir()
            xc = acb(xp0.real.mid(), xp0.imag.mid())
            rad_xp = arb(0)
            for av in a_list:
                rad_xp += abs(av)
            rx = (abs(xp0 - xc) + rad_xp).abs_upper()
            if not (rx < two):
                return None, best_dir()
            im_m = (2 * pi * (abs(xc.imag) + rx)).abs_upper()
            if not (im_m < thirty):
                return None, best_dir()
            ch = im_m.cosh()
            sc, cc = (2 * xc).sin_cos_pi()
            xc2 = xc * xc
            gc = z0c + c2 * xc2 + c4 * xc2 * xc2 + ck4 * sc
            gp = (2 * c2 + 4 * c4 * xc2) * xc + half_K * cc
            gK1 = s0K1 + K1_4pi * sc
            xm_ub = (abs(xc) + rx).abs_upper()
            gpp = (abs_2c2 + abs_12c4 * xm_ub * xm_ub + piK * ch).abs_upper()
            rem_g = (gpp * rx * rx / 2 + ch * rx * K1 / 2).abs_upper()
            num0 = y0 - gc - gp * (xp0 - xc)
            s_num = abs(num0) + rem_g
            for i, (av, bv) in enumerate(zip(a_list, b_list)):
                tv = bv - gp * av
                if i == 2:
                    tv = tv - gK1
                s_num += abs(tv)
            hx_ub = ((abs(xp0) + rad_xp) / abs_ax).abs_upper()
            hz_ub = (s_num / abs_bz).abs_upper()
            if not (hx_ub.is_finite() and hz_ub.is_finite()):
                return None, best_dir()
            s0v = (abs(b_list[0] - gp * a_list[0]) / abs_bz + abs(a_list[0]) / abs_ax).abs_upper()
            s1v = (abs(b_list[1] - gp * a_list[1]) / abs_bz + abs(a_list[1]) / abs_ax).abs_upper()
            s2v = (abs(b_list[2] - gp * a_list[2] - gK1) / abs_bz + abs(a_list[2]) / abs_ax).abs_upper()
            if s2v >= s0v and s2v >= s1v:
                sd = 2
            else:
                sd = 0 if s0v >= s1v else 1
            return (hx_ub, hz_ub), sd

        stack = [
            (Fraction(i, nx0), Fraction(i + 1, nx0),
             Fraction(2 * j, nz0), Fraction(2 * (j + 1), nz0),
             Fraction(0), Fraction(2), 0)
            for i in range(nx0) for j in range(nz0)
        ]
        mhx = arb(0)
        mhz = arb(0)
        n_leaf = 0
        max_d = 0
        covered = Fraction(0)
        while stack:
            a, b, c, d, e, f, dep = stack.pop()
            res, sd = eval_box(a, b, c, d, e, f)
            if res is not None and (res[0] < cap_x) and (res[1] < cap_z):
                mhx = mhx.max(res[0])
                mhz = mhz.max(res[1])
                n_leaf += 1
                covered += (b - a) * (d - c) * (f - e)
                if dep > max_d:
                    max_d = dep
            else:
                require(dep < max_depth,
                        f"certify_base_torus_3d (p={p},q={q}) exceeded max_depth={max_depth}")
                # Prefer splitting K once if still full circle and already deep
                if (f - e) == 2 and dep >= 1:
                    sd = 2
                if sd == 2:
                    if e == 0 and f == 2:
                        for qk in range(4):
                            stack.append((a, b, c, d, Fraction(qk, 2), Fraction(qk + 1, 2), dep + 1))
                    else:
                        m = (e + f) / 2
                        stack.append((a, b, c, d, e, m, dep + 1))
                        stack.append((a, b, c, d, m, f, dep + 1))
                elif sd == 0:
                    m = (a + b) / 2
                    stack.append((a, m, c, d, e, f, dep + 1))
                    stack.append((m, b, c, d, e, f, dep + 1))
                else:
                    m = (c + d) / 2
                    stack.append((a, b, c, m, e, f, dep + 1))
                    stack.append((a, b, m, d, e, f, dep + 1))
        require(covered == Fraction(4), f"certify_base_torus_3d: covered {covered} != 4")
        require(mhx.is_finite() and mhz.is_finite(), "certify_base_torus_3d: non-finite H")
        return mhx.abs_upper(), mhz.abs_upper(), n_leaf, max_d


# ---------------------------------------------------------------------------
# Exact dyadic 2D and 3D Chebyshev maps
# ---------------------------------------------------------------------------

def _eval_mat_fixed(C_mat, m_len, Mx, Mz, B, us, vs):
    """Exact fixed-point evaluation of a 2D Chebyshev map P(u_0, v_0) using a
    single fmpz_mat multiply (2*Mz x m_len) * (m_len x N) + Clenshaw in v."""
    N = len(us)
    if N == 0:
        return [], []
    if m_len == 0:
        return [0] * N, [0] * N
    S = 1 << B
    Bm1 = B - 1
    u_rows = [[S] * N]
    if m_len >= 2:
        u_rows.append(us)
    for m in range(2, m_len):
        r1 = u_rows[m - 1]
        r2 = u_rows[m - 2]
        u_rows.append([((u * a) >> Bm1) - b for u, a, b in zip(us, r1, r2)])
    W = C_mat * fmpz_mat(u_rows)
    we = W.entries()
    wx_rows = [[int(val) >> B for val in we[n * N:(n + 1) * N]] for n in range(Mz)]
    wz_rows = [[int(val) >> B for val in we[(Mz + n) * N:(Mz + n + 1) * N]] for n in range(Mz)]
    bx1 = [0] * N
    bx2 = [0] * N
    bz1 = [0] * N
    bz2 = [0] * N
    for n in range(Mz - 1, 0, -1):
        rx = wx_rows[n]
        rz = wz_rows[n]
        bx1, bx2 = [((v * a) >> Bm1) - b + c for v, a, b, c in zip(vs, bx1, bx2, rx)], bx1
        bz1, bz2 = [((v * a) >> Bm1) - b + c for v, a, b, c in zip(vs, bz1, bz2, rz)], bz1
    rx0 = wx_rows[0]
    rz0 = wz_rows[0]
    ox = [((v * a) >> B) - b + c for v, a, b, c in zip(vs, bx1, bx2, rx0)]
    oz = [((v * a) >> B) - b + c for v, a, b, c in zip(vs, bz1, bz2, rz0)]
    return ox, oz


class ChebMap2D:
    """Exact dyadic 2D Chebyshev polynomial map P = (Px, Pz) on dom."""
    def __init__(self, cx, cz, dom, B):
        self.cx = cx
        self.cz = cz
        self.Mx = len(cx)
        self.Mz = len(cx[0])
        self.dom = dom
        self.B = B
        require(self.Mx >= 1 and self.Mz >= 1 and B >= 1, "ChebMap2D: empty/bad B")
        xa, xb, za, zb = dom
        require(xb > xa and zb > za, "ChebMap2D: degenerate dom")
        self.xm_f = (xa + xb) / 2
        self.ixh_f = 2 / (xb - xa)
        self.zm_f = (za + zb) / 2
        self.izh_f = 2 / (zb - za)
        self.xm_i = frac_round_fixed(self.xm_f, B)
        self.ixh_i = frac_round_fixed(self.ixh_f, B)
        self.zm_i = frac_round_fixed(self.zm_f, B)
        self.izh_i = frac_round_fixed(self.izh_f, B)

        m_len = 0
        lux = lvx = luz = lvz = 0
        rx_sum = rz_sum = 0
        for m in range(self.Mx):
            m2 = m * m
            mm = (m * (m - 1)) // 2
            row_x = cx[m]
            row_z = cz[m]
            for n in range(self.Mz):
                ax = abs(row_x[n])
                az = abs(row_z[n])
                if ax:
                    lux += m2 * ax
                    lvx += (n * n) * ax
                    rx_sum += mm * ax
                    if m + 1 > m_len:
                        m_len = m + 1
                if az:
                    luz += m2 * az
                    lvz += (n * n) * az
                    rz_sum += mm * az
                    if m + 1 > m_len:
                        m_len = m + 1
        self.m_len = m_len
        if m_len > 0:
            rows = [[cx[m][n] for m in range(m_len)] for n in range(self.Mz)]
            rows.extend([[cz[m][n] for m in range(m_len)] for n in range(self.Mz)])
            self.C_mat = fmpz_mat(rows)
        else:
            self.C_mat = None

        with flint.ctx.workprec(max(96, B + 32)):
            invS = arb(2) ** (-B)
            self.Lu_x = (arb(lux) * invS).abs_upper()
            self.Lv_x = (arb(lvx) * invS).abs_upper()
            self.Lu_z = (arb(luz) * invS).abs_upper()
            self.Lv_z = (arb(lvz) * invS).abs_upper()
            self.eval_err_x = ((2 * self.Mz + arb(rx_sum) * invS) * invS).abs_upper()
            self.eval_err_z = ((2 * self.Mz + arb(rz_sum) * invS) * invS).abs_upper()
            self.e_xm = abs(frac_to_arb(self.xm_f) - arb(self.xm_i) * invS).abs_upper()
            self.e_ixh = abs(frac_to_arb(self.ixh_f) - arb(self.ixh_i) * invS).abs_upper()
            self.e_zm = abs(frac_to_arb(self.zm_f) - arb(self.zm_i) * invS).abs_upper()
            self.e_izh = abs(frac_to_arb(self.izh_f) - arb(self.izh_i) * invS).abs_upper()
            self.abs_ixh = abs(frac_to_arb(self.ixh_f)).abs_upper()
            self.abs_izh = abs(frac_to_arb(self.izh_f)).abs_upper()

    def propagate_fixed_err(self, dx_err, dz_err, max_u, max_v, max_dxm, max_dzm, se_x, se_z):
        B = self.B
        with flint.ctx.workprec(max(96, B + 32)):
            invS = arb(2) ** (-B)
            du = ((dx_err + self.e_xm) * self.abs_ixh
                  + (arb(max_dxm) * invS) * self.e_ixh + invS).abs_upper()
            dv = ((dz_err + self.e_zm) * self.abs_izh
                  + (arb(max_dzm) * invS) * self.e_izh + invS).abs_upper()
            require(arb(max_u) * invS + du <= arb(1),
                    f"Fixed-point node u left [-1,1]: max_u={fmt_ub(arb(max_u)*invS)} du={fmt_ub(du)}")
            require(arb(max_v) * invS + dv <= arb(1),
                    f"Fixed-point node v left [-1,1]: max_v={fmt_ub(arb(max_v)*invS)} dv={fmt_ub(dv)}")
            dox = (self.eval_err_x + self.Lu_x * du + self.Lv_x * dv + se_x).abs_upper()
            doz = (self.eval_err_z + self.Lu_z * du + self.Lv_z * dv + se_z).abs_upper()
            return dox, doz


class ChebMap3D:
    """Exact dyadic 3D Chebyshev polynomial map P = (Px, Pz) on dom x I_K.
    cx, cz have shape [MK][Mx][Mz] of exact Python ints, representing c * 2^{-B}.
    """
    def __init__(self, cx, cz, dom, I_K, B):
        self.cx = cx
        self.cz = cz
        self.MK = len(cx)
        self.Mx = len(cx[0])
        self.Mz = len(cx[0][0])
        self.dom = dom
        self.I_K = I_K
        self.B = B
        require(self.MK >= 1 and self.Mx >= 1 and self.Mz >= 1, "ChebMap3D: empty")
        require(I_K[1] > I_K[0], "ChebMap3D: degenerate I_K")

    def slice_at_t(self, t_arb, B_out, mx_cap=None, mz_cap=None):
        """Evaluate P(u, v, t_arb) for t_arb in [-1, 1], optionally truncating to
        (mx_cap, mz_cap), and round to a B_out-bit ChebMap2D.
        Returns (cmap2d, se_x, se_z) with sup_{[-1,1]^2} |P(.,.,t) - cmap2d| <= se.
        """
        require(t_arb.is_finite() and abs(t_arb) <= arb(1), "slice_at_t: t not in [-1, 1]")
        MK, Mx, Mz = self.MK, self.Mx, self.Mz
        mx_o = Mx if mx_cap is None else min(Mx, mx_cap)
        mz_o = Mz if mz_cap is None else min(Mz, mz_cap)
        require(mx_o >= 1 and mz_o >= 1, "slice_at_t: bad cap")
        prec = max(self.B, B_out) + MK + 96
        with flint.ctx.workprec(prec):
            # 3-term recurrence for T_l(t_arb) at high precision (MK <= 40)
            Tl = [arb(1)]
            if MK >= 2:
                Tl.append(t_arb)
            tt = 2 * t_arb
            for l in range(2, MK):
                Tl.append(tt * Tl[l - 1] - Tl[l - 2])
            invS_in = arb(2) ** (-self.B)
            # Round T_l to exact B_s-bit ints for fast exact integer slicing.
            Bs = max(self.B, B_out) + 32
            invSs = arb(2) ** (-Bs)
            tl_i = []
            tl_e = []
            for l in range(MK):
                ci, ei = arb_to_fixed(Tl[l], Bs, invSs)
                tl_i.append(ci)
                tl_e.append(ei)
            # sum_l c_{l,m,n} * 2^{-B} * tl_i[l] * 2^{-Bs} -> shift right by sh = B + Bs - B_out
            sh = self.B + Bs - B_out
            require(sh >= 1, "slice_at_t: bad shift")
            half = 1 << (sh - 1)
            ox = [[0] * mz_o for _ in range(mx_o)]
            oz = [[0] * mz_o for _ in range(mx_o)]
            rem_x_int = 0  # in units of 2^{-(B + Bs)}
            rem_z_int = 0
            drop_x_int = 0  # in units of 2^{-B} (using |T_l(t)| <= 1)
            drop_z_int = 0
            l1_x = [0] * MK
            l1_z = [0] * MK
            cx, cz = self.cx, self.cz
            for m in range(Mx):
                for n in range(Mz):
                    if m < mx_o and n < mz_o:
                        sx = 0
                        sz = 0
                        for l in range(MK):
                            vx = cx[l][m][n]
                            if vx:
                                sx += vx * tl_i[l]
                                l1_x[l] += abs(vx)
                            vz = cz[l][m][n]
                            if vz:
                                sz += vz * tl_i[l]
                                l1_z[l] += abs(vz)
                        if sx:
                            qx = (sx + half) >> sh if sx > 0 else -(((-sx) + half) >> sh)
                            ox[m][n] = qx
                            rem_x_int += abs(sx - (qx << sh))
                        if sz:
                            qz = (sz + half) >> sh if sz > 0 else -(((-sz) + half) >> sh)
                            oz[m][n] = qz
                            rem_z_int += abs(sz - (qz << sh))
                    else:
                        for l in range(MK):
                            vx = cx[l][m][n]
                            if vx:
                                drop_x_int += abs(vx)
                            vz = cz[l][m][n]
                            if vz:
                                drop_z_int += abs(vz)
            se_x = arb(rem_x_int) * invS_in * invSs + arb(drop_x_int) * invS_in
            se_z = arb(rem_z_int) * invS_in * invSs + arb(drop_z_int) * invS_in
            for l in range(MK):
                if l1_x[l]:
                    se_x += arb(l1_x[l]) * invS_in * tl_e[l]
                if l1_z[l]:
                    se_z += arb(l1_z[l]) * invS_in * tl_e[l]
            return ChebMap2D(ox, oz, self.dom, B_out), se_x.abs_upper(), se_z.abs_upper()


def _round_2d_dct_to_fixed(Cx, Cz, B):
    """Round 2D arb_mat DCT-II (Cx, Cz) to exact B-bit ints, returning
    (cx, cz, err_x_me, err_z_me) where err = sum_{m,n} |C[m,n] - c[m,n]*2^{-B}|_ub."""
    Mx, Mz = Cx.nrows(), Cx.ncols()
    invS = arb(2) ** (-B)
    cxe = Cx.entries()
    cze = Cz.entries()
    cx = []
    cz = []
    ex = arb(0)
    ez = arb(0)
    for m in range(Mx):
        rx = []
        rz = []
        off = m * Mz
        for n in range(Mz):
            cix, eix = arb_to_fixed(cxe[off + n], B, invS)
            ciz, eiz = arb_to_fixed(cze[off + n], B, invS)
            rx.append(cix)
            rz.append(ciz)
            ex += eix
            ez += eiz
        cx.append(rx)
        cz.append(rz)
    return cx, cz, _arb_to_me_raw(ex), _arb_to_me_raw(ez)


def assemble_3d_from_k_slices(slices, dom, I_K, R_f, RK_f, B, log10_lim_f):
    """Given MK tuples (cx_j, cz_j, ex_j_me, ez_j_me) representing the 2D DCT-II
    of f(., ., K_j) at the MK Chebyshev-Gauss nodes K_j (with
    sum_{m,n} |C_j[m,n] - cx_j[m][n]*2^{-B}| <= ex_j), apply the 1D DCT-II in K,
    round and prune to B-bit dyadic ChebMap3D, and return (cmap3d, t3x, t3z).
    Note: for each l, |T_K[l, j]| <= kappa_l / MK, so
    sum_{l=0}^{MK-1} |T_K[l, j]| <= (2*MK - 1) / MK < 2!
    Hence sum_{l,m,n} |sum_j T_K[l,j] (C_j[m,n] - c_j[m,n])| <= ((2*MK-1)/MK) * sum_j ex_j.
    """
    MK = len(slices)
    Mx = len(slices[0][0])
    Mz = len(slices[0][0][0])
    with flint.ctx.workprec(96):
        lrx = frac_to_arb(R_f[0]).log()
        lrz = frac_to_arb(R_f[1]).log()
        lrk = frac_to_arb(RK_f).log()
        lim = frac_to_arb(log10_lim_f) * arb(10).log()
        keep_n = []
        for l in range(MK):
            kl = []
            for m in range(Mx):
                nm = 0
                base = l * lrk + m * lrx
                while nm < Mz and (base + nm * lrz <= lim):
                    nm += 1
                kl.append(nm)
            keep_n.append(kl)

    prec = B + 64
    with flint.ctx.workprec(prec):
        Tk, _ = make_dct_mat(MK)
        Bs = B + 32
        invS = arb(2) ** (-B)
        invSs = arb(2) ** (-Bs)
        tk_i = [[0] * MK for _ in range(MK)]
        tk_e_col = [arb(0)] * MK
        for l in range(MK):
            for j in range(MK):
                ci, ei = arb_to_fixed(Tk[l, j], Bs, invSs)
                tk_i[l][j] = ci
                tk_e_col[j] += ei
        # Exact fmpz_mat multiply: Tk_i (MK x MK) * [flat_cx | flat_cz] (MK x 2*Mx*Mz)
        sz = Mx * Mz
        rows = []
        l1_x = [0] * MK
        l1_z = [0] * MK
        sum_ex = arb(0)
        sum_ez = arb(0)
        for j, (cxj, czj, ex_me, ez_me) in enumerate(slices):
            sum_ex += _me_raw_to_arb(ex_me)
            sum_ez += _me_raw_to_arb(ez_me)
            fx = []
            fz = []
            sx = 0
            sz_l = 0
            for m in range(Mx):
                rx = cxj[m]
                rz = czj[m]
                fx.extend(rx)
                fz.extend(rz)
                for v in rx:
                    if v:
                        sx += abs(v)
                for v in rz:
                    if v:
                        sz_l += abs(v)
            l1_x[j] = sx
            l1_z[j] = sz_l
            rows.append(fx + fz)
        W = fmpz_mat(tk_i) * fmpz_mat(rows)
        we = W.entries()
        half = 1 << (Bs - 1)
        out_x = []
        out_z = []
        rem_x = 0  # units of 2^{-(B + Bs)}
        rem_z = 0
        stride = 2 * sz
        for l in range(MK):
            kn = keep_n[l]
            base_x = l * stride
            base_z = base_x + sz
            lx = []
            lz = []
            for m in range(Mx):
                nm = kn[m]
                ox = base_x + m * Mz
                oz = base_z + m * Mz
                rx = [0] * Mz
                rz = [0] * Mz
                for n in range(Mz):
                    vx = int(we[ox + n])
                    vz = int(we[oz + n])
                    if n < nm:
                        if vx:
                            qx = (vx + half) >> Bs if vx > 0 else -(((-vx) + half) >> Bs)
                            rx[n] = qx
                            rem_x += abs(vx - (qx << Bs))
                        if vz:
                            qz = (vz + half) >> Bs if vz > 0 else -(((-vz) + half) >> Bs)
                            rz[n] = qz
                            rem_z += abs(vz - (qz << Bs))
                    else:
                        if vx:
                            rem_x += abs(vx)
                        if vz:
                            rem_z += abs(vz)
                lx.append(rx)
                lz.append(rz)
            out_x.append(lx)
            out_z.append(lz)
        fac = arb(2 * MK - 1) / MK
        t3x = fac * sum_ex + arb(rem_x) * invS * invSs
        t3z = fac * sum_ez + arb(rem_z) * invS * invSs
        for j in range(MK):
            t3x += arb(l1_x[j]) * invS * tk_e_col[j]
            t3z += arb(l1_z[j]) * invS * tk_e_col[j]
        return ChebMap3D(out_x, out_z, dom, I_K, B), t3x.abs_upper(), t3z.abs_upper()


def _worker_base_slice(args):
    flint.ctx.threads = 1
    j, MK, p, q, Kref_f, I_K, lam0, dom, Mx, Mz, B = args
    prec = B + 64
    with flint.ctx.workprec(prec):
        tj = (arb(2 * j + 1) / (2 * MK)).cos_pi()
        Km = frac_to_arb((I_K[0] + I_K[1]) / 2)
        Kh = frac_to_arb((I_K[1] - I_K[0]) / 2)
        K = Km + Kh * tj
        Kref = frac_to_arb(Kref_f)
        pi = arb.pi()
        ck2 = K / (2 * pi)
        ck4 = K / (4 * pi)
        z0, s0, c2, c4, ax, bz = map(frac_to_arb, lam0)
        z0K = z0 + s0 * (K - Kref)
        xa, xb, za, zb = map(frac_to_arb, dom)
        xm, xh = (xa + xb) / 2, (xb - xa) / 2
        zm, zh = (za + zb) / 2, (zb - za) / 2
        Tx, ux = make_dct_mat(Mx)
        Tz, uz = make_dct_mat(Mz)
        vx = []
        vz = []
        for i in range(Mx):
            X = xm + xh * ux[i]
            x = ax * X
            x2 = x * x
            zb0 = z0K + c2 * x2 + c4 * x2 * x2
            for k in range(Mz):
                Z = zm + zh * uz[k]
                xp, zp = iter_G0_arb(x, zb0 + bz * Z, p, q, ck2, ck4)
                xp2 = xp * xp
                vx.append(xp / ax)
                vz.append((zp - z0K - c2 * xp2 - c4 * xp2 * xp2) / bz)
        Cx = Tx * arb_mat(Mx, Mz, vx) * Tz.transpose()
        Cz = Tx * arb_mat(Mx, Mz, vz) * Tz.transpose()
        return _round_2d_dct_to_fixed(Cx, Cz, B)


def build_base_map3d(p, q, Kref_f, I_K, lam0, dom, R_f, RK_f, M3, B, log10_lim_f, pool=None):
    Mx, Mz, MK = M3
    tasks = [(j, MK, p, q, Kref_f, I_K, lam0, dom, Mx, Mz, B) for j in range(MK)]
    slices = pool.map(_worker_base_slice, tasks) if pool is not None else [_worker_base_slice(t) for t in tasks]
    return assemble_3d_from_k_slices(slices, dom, I_K, R_f, RK_f, B, log10_lim_f)


def _eval_r3_word_2d(word, Fm, Gm, seF, seG, dom_new, Mx, Mz, lam, mu, sK, q, B):
    """Evaluate B_k(K_j)^{-1} o word o B_k(K_j) at (Mx, Mz) Chebyshev-Gauss nodes
    and return (cx, cz, ex_me, ez_me) enclosing the exact 2D DCT-II."""
    ilam = 1 / lam
    imu = 1 / mu
    invS = arb(2) ** (-B)
    xa, xb, za, zb = map(frac_to_arb, dom_new)
    xm, xh = (xa + xb) / 2, (xb - xa) / 2
    zm, zh = (za + zb) / 2, (zb - za) / 2
    Tx, ux = make_dct_mat(Mx)
    Tz, uz = make_dct_mat(Mz)
    xs = []
    zs = []
    dx0 = arb(0)
    dz0 = arb(0)
    for i in range(Mx):
        X = xm + xh * ux[i]
        lx = lam * X
        lxi, exi = arb_to_fixed(lx, B, invS)
        dx0 = dx0.max(exi)
        zb0 = sK + q * lx * lx
        for k in range(Mz):
            Z = zm + zh * uz[k]
            zi, ezi = arb_to_fixed(zb0 + mu * Z, B, invS)
            dz0 = dz0.max(ezi)
            xs.append(lxi)
            zs.append(zi)
    dx, dz = dx0, dz0
    for ch in reversed(word):
        mp_obj, (sex, sez) = (Fm, seF) if ch == 'F' else (Gm, seG)
        us = [((x - mp_obj.xm_i) * mp_obj.ixh_i) >> B for x in xs]
        vs = [((z - mp_obj.zm_i) * mp_obj.izh_i) >> B for z in zs]
        mu_i = max(abs(u) for u in us)
        mv_i = max(abs(v) for v in vs)
        mdx_i = max(abs(x - mp_obj.xm_i) for x in xs)
        mdz_i = max(abs(z - mp_obj.zm_i) for z in zs)
        dx, dz = mp_obj.propagate_fixed_err(dx, dz, mu_i, mv_i, mdx_i, mdz_i, sex, sez)
        xs, zs = _eval_mat_fixed(mp_obj.C_mat, mp_obj.m_len, mp_obj.Mx, mp_obj.Mz, B, us, vs)
    bx = arb(0, dx)
    bz_e = arb(0, dz)
    ox = []
    oz = []
    for xi, zi in zip(xs, zs):
        xa_v = arb(xi) * invS + bx
        za_v = arb(zi) * invS + bz_e
        ox.append(xa_v * ilam)
        oz.append((za_v - sK - q * xa_v * xa_v) * imu)
    Cx = Tx * arb_mat(Mx, Mz, ox) * Tz.transpose()
    Cz = Tx * arb_mat(Mx, Mz, oz) * Tz.transpose()
    return _round_2d_dct_to_fixed(Cx, Cz, B)


# Shared read-only state across forked workers for a single step_r3_3d call (avoids pickling 3D maps MK times).
_FORK_STATE = {}


def _worker_r3_k_node(j):
    flint.ctx.threads = 1
    st = _FORK_STATE
    Fm3, Gm3 = st["Fm3"], st["Gm3"]
    I_new, Kref_f, Wk_f, Bk = st["I_new"], st["Kref_f"], st["Wk_f"], st["Bk"]
    dF, dG, MF, MG, MK = st["dF"], st["dG"], st["MF"], st["MG"], st["MK"]
    B_out, capF, capG = st["B_out"], st["capF"], st["capG"]
    prec = max(Fm3.B, Gm3.B, B_out) + 128
    with flint.ctx.workprec(prec):
        tj = (arb(2 * j + 1) / (2 * MK)).cos_pi()
        Km_n = frac_to_arb((I_new[0] + I_new[1]) / 2)
        Kh_n = frac_to_arb((I_new[1] - I_new[0]) / 2)
        Kj = Km_n + Kh_n * tj
        Km_o = frac_to_arb((Fm3.I_K[0] + Fm3.I_K[1]) / 2)
        Kh_o = frac_to_arb((Fm3.I_K[1] - Fm3.I_K[0]) / 2)
        t_old = (Kj - Km_o) / Kh_o
        require(abs(t_old) <= arb(1), "step_r3_3d: t_old outside [-1, 1]")
        Fj, seFx, seFz = Fm3.slice_at_t(t_old, B_out, capF[0], capF[1])
        Gj, seGx, seGz = Gm3.slice_at_t(t_old, B_out, capG[0], capG[1])
        lam, mu, s0, s1, s2, q = map(frac_to_arb, Bk)
        tau = (Kj - frac_to_arb(Kref_f)) / frac_to_arb(Wk_f)
        sK = s0 + s1 * tau + s2 * tau * tau
    with flint.ctx.workprec(B_out + 64):
        rF = _eval_r3_word_2d("GFG", Fj, Gj, (seFx, seFz), (seGx, seGz),
                              dF, MF[0], MF[1], lam, mu, sK, q, B_out)
        rG = _eval_r3_word_2d("GFGFG", Fj, Gj, (seFx, seFz), (seGx, seGz),
                              dG, MG[0], MG[1], lam, mu, sK, q, B_out)
    return rF, rG


def step_r3_3d(Fm3, Gm3, I_new, Kref_f, Wk_f, Bk, dF, dG, RF_new, RG_new, RK_new,
               MF, MG, MK, B_out, log10_lim_f, capF=(None, None), capG=(None, None),
               jobs=1):
    """Evaluate R^3 of (P_F, P_G) on I_new subset Fm3.I_K at MK Chebyshev-Gauss
    nodes in K (bit-identical for jobs=1 and jobs=2)."""
    require(Fm3.I_K == Gm3.I_K, "step_r3_3d: I_K mismatch")
    require(Fm3.I_K[0] <= I_new[0] < I_new[1] <= Fm3.I_K[1], "step_r3_3d: I_new not in I_K")
    _FORK_STATE.clear()
    _FORK_STATE.update({
        "Fm3": Fm3, "Gm3": Gm3, "I_new": I_new, "Kref_f": Kref_f, "Wk_f": Wk_f,
        "Bk": Bk, "dF": dF, "dG": dG, "MF": MF, "MG": MG, "MK": MK,
        "B_out": B_out, "capF": capF, "capG": capG,
    })
    try:
        if jobs > 1 and MK > 1:
            ctx = mp.get_context("fork")
            with ctx.Pool(processes=jobs) as pool:
                res = pool.map(_worker_r3_k_node, list(range(MK)), chunksize=1)
        else:
            res = [_worker_r3_k_node(j) for j in range(MK)]
    finally:
        _FORK_STATE.clear()
    sF = [r[0] for r in res]
    sG = [r[1] for r in res]
    outF = assemble_3d_from_k_slices(sF, dF, I_new, RF_new, RK_new, B_out, log10_lim_f)
    outG = assemble_3d_from_k_slices(sG, dG, I_new, RG_new, RK_new, B_out, log10_lim_f)
    return outF, outG


# ---------------------------------------------------------------------------
# Stage 2a: Rigorous 3D outer-torus H_max check
# ---------------------------------------------------------------------------

def make_inner_radii(R_f, n_pts=7, max_frac=Fraction(86, 100)):
    r_hi = R_f * max_frac
    if r_hi <= Fraction(11, 10):
        r_hi = (Fraction(1) + R_f) / 2
    r_lo = min(Fraction(23, 20), (Fraction(1) + r_hi) / 2)
    out = []
    with flint.ctx.workprec(64):
        lo = frac_to_arb(r_lo).log()
        hi = frac_to_arb(r_hi).log()
        for k in range(n_pts):
            t = arb(k) / (n_pts - 1) if n_pts > 1 else arb(1)
            val = (lo + t * (hi - lo)).exp()
            q = Fraction(arb_nearest_int(val * 1000), 1000)
            if q <= 1:
                q = Fraction(1001, 1000)
            if q >= R_f:
                q = (Fraction(1) + R_f) / 2
            if not out or q > out[-1]:
                out.append(q)
    return out


class OuterChebModel3D:
    """Truncation P_0 of ChebMap3D plus rigorous table of
    (eta, M_uu, M_uv, M_vv, M_ut, M_vt, M_tt) on cl(E_{rx}) x cl(E_{rz}) x cl(E_{rK}),
    certifying BOTH |h - P_0| <= eta and |P - P_0| <= eta.
    Caches 2D slices (P_0(.,.,tc), d_t P_0(.,.,tc)) per tK-arc.
    """
    def __init__(self, cmap3, eps_x, eps_z, H_x, H_z, Rx_f, Rz_f, RK_f,
                 rx_list_f, rz_list_f, rK_f, mx0, mz0, mk0, prec=96):
        require(eps_x.is_finite() and eps_x >= arb(0) and
                eps_z.is_finite() and eps_z >= arb(0), "OuterChebModel3D: bad eps")
        require(H_x.is_finite() and H_x >= arb(0) and
                H_z.is_finite() and H_z >= arb(0), "OuterChebModel3D: bad H")
        require(Rx_f > 1 and Rz_f > 1 and RK_f > 1, "OuterChebModel3D: R <= 1")
        require(1 <= rK_f < RK_f, "OuterChebModel3D: bad rK")
        self.cmap3 = cmap3
        self.dom = cmap3.dom
        self.prec = prec
        MK, Mx, Mz = cmap3.MK, cmap3.Mx, cmap3.Mz
        mm = min(Mx, mx0)
        nn = min(Mz, mz0)
        ll = min(MK, mk0)
        require(mm >= 1 and nn >= 1 and ll >= 1, "OuterChebModel3D: empty truncation")
        self.mx0, self.mz0, self.mk0 = mm, nn, ll
        self.rK_f = rK_f
        self.slice_cache = {}

        with flint.ctx.workprec(max(prec, 128)):
            invS = arb(2) ** (-cmap3.B)
            Rx = frac_to_arb(Rx_f)
            Rz = frac_to_arb(Rz_f)
            RK = frac_to_arb(RK_f)
            rK = frac_to_arb(rK_f)
            self.rK_s = rK + 1 / rK
            qK = rK / RK
            require(qK < arb(1), "OuterChebModel3D: qK >= 1")
            sk_all = (1 + qK) / (1 - qK)
            qK_p = [arb(1)]
            for _ in range(ll + 1):
                qK_p.append(qK_p[-1] * qK)
            Rx_p = [arb(1)]
            for _ in range(mm + 1):
                Rx_p.append(Rx_p[-1] * Rx)
            Rz_p = [arb(1)]
            for _ in range(nn + 1):
                Rz_p.append(Rz_p[-1] * Rz)
            RK_p = [arb(1)]
            for _ in range(ll + 1):
                RK_p.append(RK_p[-1] * RK)
            tk0, tk1, tk2 = cheb_deriv_max_on_ellipse(MK, rK)

            self.rx_s = []
            tx_tab = []
            rx_arb = []
            for rf in rx_list_f:
                require(1 <= rf < Rx_f, f"Invalid inner rx={rf} vs Rx={Rx_f}")
                r = frac_to_arb(rf)
                rx_arb.append(r)
                self.rx_s.append(r + 1 / r)
                tx_tab.append(cheb_deriv_max_on_ellipse(Mx, r))
            self.rz_s = []
            tz_tab = []
            rz_arb = []
            for rf in rz_list_f:
                require(1 <= rf < Rz_f, f"Invalid inner rz={rf} vs Rz={Rz_f}")
                r = frac_to_arb(rf)
                rz_arb.append(r)
                self.rz_s.append(r + 1 / r)
                tz_tab.append(cheb_deriv_max_on_ellipse(Mz, r))

            def build_comp(c3, eps, H):
                lmax = [[0] * nn for _ in range(mm)]
                in0 = [[arb(0)] * nn for _ in range(mm)]
                in1 = [[arb(0)] * nn for _ in range(mm)]
                in2 = [[arb(0)] * nn for _ in range(mm)]
                hk_in = [[arb(0)] * nn for _ in range(mm)]
                hk_tail = [[arb(0)] * nn for _ in range(mm)]
                out0 = [[None] * Mz for _ in range(Mx)]
                for m in range(Mx):
                    for n in range(Mz):
                        lm = 0
                        if m < mm and n < nn:
                            base = eps * Rx_p[m] * Rz_p[n]
                            while lm < ll and (base * RK_p[lm] <= H):
                                lm += 1
                            lmax[m][n] = lm
                            s0 = arb(0); s1 = arb(0); s2 = arb(0); hi = arb(0)
                            for l in range(lm):
                                kl = 1 if l == 0 else 2
                                hi += kl * tk0[l]
                                v = c3[l][m][n]
                                if v:
                                    av = (arb(abs(v)) * invS).abs_upper()
                                    s0 += av * tk0[l]
                                    s1 += av * tk1[l]
                                    s2 += av * tk2[l]
                            in0[m][n] = s0; in1[m][n] = s1; in2[m][n] = s2
                            hk_in[m][n] = hi
                            hk_tail[m][n] = sk_all if lm == 0 else 2 * qK_p[lm] / (1 - qK)
                        so = arb(0)
                        any_o = False
                        for l in range(lm, MK):
                            v = c3[l][m][n]
                            if v:
                                so += (arb(abs(v)) * invS).abs_upper() * tk0[l]
                                any_o = True
                        if any_o:
                            out0[m][n] = so

                nx, nz = len(rx_arb), len(rz_arb)
                tab = [[None] * nz for _ in range(nx)]
                for iz, rz in enumerate(rz_arb):
                    tz0, tz1, tz2 = tz_tab[iz]
                    qz = rz / Rz
                    require(qz < arb(1), "OuterChebModel3D: qz >= 1")
                    sz_all = (1 + qz) / (1 - qz)
                    qz_p = [arb(1)]
                    for _ in range(nn + 1):
                        qz_p.append(qz_p[-1] * qz)
                    z_tail_const = (2 * qz_p[nn] / (1 - qz)) * sk_all
                    a00 = [arb(0)] * mm; a01 = [arb(0)] * mm; a02 = [arb(0)] * mm
                    a10 = [arb(0)] * mm; a11 = [arb(0)] * mm; a20 = [arb(0)] * mm
                    b01 = [arb(0)] * mm; b02 = [arb(0)] * mm; b11 = [arb(0)] * mm
                    hz_in = [arb(0)] * mm; hz_tl = [arb(0)] * mm
                    p_out = [arb(0)] * Mx
                    for m in range(Mx):
                        if m < mm:
                            s00 = arb(0); s01 = arb(0); s02 = arb(0)
                            s10 = arb(0); s11 = arb(0); s20 = arb(0)
                            t01 = arb(0); t02 = arb(0); t11 = arb(0)
                            hi = arb(0); ht = z_tail_const
                            for n in range(nn):
                                kn = 1 if n == 0 else 2
                                v0 = in0[m][n]; v1 = in1[m][n]; v2 = in2[m][n]
                                z0n = tz0[n]
                                s00 += v0 * z0n; s01 += v0 * tz1[n]; s02 += v0 * tz2[n]
                                s10 += v1 * z0n; s11 += v1 * tz1[n]
                                s20 += v2 * z0n
                                if n:
                                    t01 += v0 * (n * z0n)
                                    t02 += v0 * (n * n * z0n)
                                    t11 += v1 * (n * z0n)
                                hi += kn * z0n * hk_in[m][n]
                                ht += kn * qz_p[n] * hk_tail[m][n]
                            a00[m] = s00; a01[m] = s01; a02[m] = s02
                            a10[m] = s10; a11[m] = s11; a20[m] = s20
                            b01[m] = t01; b02[m] = t02; b11[m] = t11
                            hz_in[m] = hi; hz_tl[m] = ht
                        so = arb(0)
                        row_o = out0[m]
                        for n in range(Mz):
                            vo = row_o[n]
                            if vo is not None:
                                so += vo * tz0[n]
                        p_out[m] = so
                    for ix, rx in enumerate(rx_arb):
                        tx0, tx1, tx2 = tx_tab[ix]
                        qx = rx / Rx
                        require(qx < arb(1), "OuterChebModel3D: qx >= 1")
                        qx_p = arb(1)
                        h_err = arb(0)
                        muu = arb(0); muv = arb(0); mvv = arb(0)
                        mut = arb(0); mvt = arb(0); mtt = arb(0)
                        su1 = arb(0); su2 = arb(0); suv1 = arb(0); sut1 = arb(0)
                        sv1 = arb(0); sv2 = arb(0); svt1 = arb(0); suv11 = arb(0)
                        for m in range(mm):
                            km = 1 if m == 0 else 2
                            x0m = tx0[m]
                            h_err += km * eps * x0m * hz_in[m] + km * H * qx_p * hz_tl[m]
                            muu += a00[m] * tx2[m]
                            muv += a01[m] * tx1[m]
                            mvv += a02[m] * x0m
                            mut += a10[m] * tx1[m]
                            mvt += a11[m] * x0m
                            mtt += a20[m] * x0m
                            sv1 += b01[m] * x0m
                            sv2 += b02[m] * x0m
                            svt1 += b11[m] * x0m
                            if m:
                                mx0m = m * x0m
                                su1 += a00[m] * mx0m
                                su2 += a00[m] * (m * mx0m)
                                suv1 += a01[m] * mx0m
                                sut1 += a10[m] * mx0m
                                suv11 += b01[m] * mx0m
                            qx_p *= qx
                        h_err += H * (2 * qx_p / (1 - qx)) * sz_all * sk_all
                        p_err = arb(0)
                        for m in range(Mx):
                            p_err += p_out[m] * tx0[m]
                        eta = h_err.max(p_err).abs_upper()
                        tab[ix][iz] = tuple(v.abs_upper() for v in (
                            eta, muu, muv, mvv, mut, mvt, mtt,
                            su1, su2, suv1, sut1, sv1, sv2, svt1, suv11,
                        ))
                return lmax, tab

            self.lmax_x, self.tab_x = build_comp(cmap3.cx, eps_x, H_x)
            self.lmax_z, self.tab_z = build_comp(cmap3.cz, eps_z, H_z)

        with flint.ctx.workprec(prec):
            xa, xb, za, zb = map(frac_to_arb, self.dom)
            self.xm = (xa + xb) / 2
            self.ixh = 2 / (xb - xa)
            self.zm = (za + zb) / 2
            self.izh = 2 / (zb - za)
            # Precompute flat (ll x 2*nn*mm) real arb_mat of P_0 for instant t_c slicing!
            invS = arb(2) ** (-cmap3.B)
            p0_rows = []
            for l in range(ll):
                row = []
                cxl = cmap3.cx[l]
                czl = cmap3.cz[l]
                for n in range(nn):
                    for m in range(mm):
                        v = cxl[m][n] if l < self.lmax_x[m][n] else 0
                        row.append(arb(v) * invS if v else arb(0))
                for n in range(nn):
                    for m in range(mm):
                        v = czl[m][n] if l < self.lmax_z[m][n] else 0
                        row.append(arb(v) * invS if v else arb(0))
                p0_rows.append(row)
            self.P0_flat = arb_mat(p0_rows)

    def get_slice(self, key, tc_mid):
        """Return cached (is_real, C0, C1) at exact complex point tc_mid in cl(E_{rK})."""
        require(tc_mid.real.is_exact() and tc_mid.imag.is_exact(),
                "OuterChebModel3D: tc_mid must be exact")
        cached = self.slice_cache.get(key)
        if cached is not None:
            sl, prev_tc = cached
            require(prev_tc.real == tc_mid.real and prev_tc.imag == tc_mid.imag,
                    "OuterChebModel3D: slice_cache key mismatch")
            return sl
        mm, nn, ll = self.mx0, self.mz0, self.mk0
        with flint.ctx.workprec(self.prec + 64):
            one = acb(1)
            require((abs(tc_mid - one) + abs(tc_mid + one)) <= self.rK_s,
                    "OuterChebModel3D: tc_mid outside E_{rK}")
            Tl = [acb(1)]
            Tlp = [acb(0)]
            if ll >= 2:
                Tl.append(tc_mid)
                Tlp.append(acb(1))
            tt = 2 * tc_mid
            for l in range(2, ll):
                Tl.append(tt * Tl[l - 1] - Tl[l - 2])
                Tlp.append(2 * Tl[l - 1] + tt * Tlp[l - 1] - Tlp[l - 2])
            is_real = (tc_mid.imag == arb(0))
            if is_real:
                Tmat = arb_mat([[z.real for z in Tl], [z.real for z in Tlp]])
            else:
                Tmat = arb_mat([
                    [z.real for z in Tl], [z.imag for z in Tl],
                    [z.real for z in Tlp], [z.imag for z in Tlp],
                ])
        with flint.ctx.workprec(self.prec):
            S = Tmat * self.P0_flat
            se = S.entries()
            sz = 2 * nn * mm
            if is_real:
                C0 = arb_mat(2 * nn, mm, se[:sz])
                C1 = arb_mat(2 * nn, mm, se[sz:2 * sz])
            else:
                C0 = arb_mat(4 * nn, mm, se[:2 * sz])
                C1 = arb_mat(4 * nn, mm, se[2 * sz:4 * sz])
        sl = (is_real, C0, C1)
        self.slice_cache[key] = (sl, tc_mid)
        return sl

    def eval_affine_noise_batch(self, sl, dt0, t1, rt, x0s, a_lists, z0s, b_lists):
        """Evaluate BOTH h and P on a batch of affine forms at a fixed tK-arc
        (t = tc_mid + dt0 + t1 * e_2, |t - tc_mid| <= rt, e_2 = noise symbol 2)."""
        is_real, C0, C1 = sl
        mm, nn = self.mx0, self.mz0
        with flint.ctx.workprec(self.prec):
            N = len(x0s)
            xm, ixh, zm, izh = self.xm, self.ixh, self.zm, self.izh
            one = acb(1)
            czero = acb(0)
            nx_r = len(self.rx_s)
            nz_r = len(self.rz_s)
            ok_mask = [False] * N
            fail_dir = [0] * N
            ucs = []; vcs = []; du0s = []; dv0s = []
            u_ls = []; v_ls = []; rus = []; rvs = []
            idx_x = []; idx_z = []
            for k in range(N):
                u0 = (x0s[k] - xm) * ixh
                v0 = (z0s[k] - zm) * izh
                if not (u0.is_finite() and v0.is_finite()):
                    continue
                ul = [av * ixh for av in a_lists[k]]
                vl = [bv * izh for bv in b_lists[k]]
                uc = acb(u0.real.mid(), u0.imag.mid())
                vc = acb(v0.real.mid(), v0.imag.mid())
                du0 = u0 - uc
                dv0 = v0 - vc
                ru = abs(du0)
                for uv in ul:
                    ru += abs(uv)
                rv = abs(dv0)
                for vv in vl:
                    rv += abs(vv)
                ru = ru.abs_upper()
                rv = rv.abs_upper()
                if not (ru.is_finite() and rv.is_finite()):
                    continue
                su = (abs(uc - one) + abs(uc + one) + 2 * ru).abs_upper()
                sv = (abs(vc - one) + abs(vc + one) + 2 * rv).abs_upper()
                ix = 0
                while ix < nx_r and not (su <= self.rx_s[ix]):
                    ix += 1
                iz = 0
                while iz < nz_r and not (sv <= self.rz_s[iz]):
                    iz += 1
                if ix == nx_r or iz == nz_r:
                    s0 = (abs(ul[0]) + abs(vl[0])).abs_upper()
                    s1 = (abs(ul[1]) + abs(vl[1])).abs_upper()
                    s2 = (abs(ul[2]) + abs(vl[2])).abs_upper()
                    if s2 >= s0 and s2 >= s1:
                        fail_dir[k] = 2
                    else:
                        fail_dir[k] = 0 if s0 >= s1 else 1
                    continue
                ok_mask[k] = True
                ucs.append(uc); vcs.append(vc)
                du0s.append(du0); dv0s.append(dv0)
                u_ls.append(ul); v_ls.append(vl)
                rus.append(ru); rvs.append(rv)
                idx_x.append(ix); idx_z.append(iz)

            M = len(ucs)
            if M == 0:
                return ok_mask, [], [], [], [], fail_dir

            two_u = [2 * u for u in ucs]
            u_rows = [[one] * M]
            up_rows = [[czero] * M]
            if mm >= 2:
                u_rows.append(ucs)
                up_rows.append([one] * M)
            for m in range(2, mm):
                r1, r2 = u_rows[m - 1], u_rows[m - 2]
                p1, p2 = up_rows[m - 1], up_rows[m - 2]
                u_rows.append([tu * a - b for tu, a, b in zip(two_u, r1, r2)])
                up_rows.append([2 * a + tu * pa - pb for tu, a, pa, pb in zip(two_u, r1, p1, p2)])
            u_re_im = [[z.real for z in u_rows[m]] + [z.imag for z in u_rows[m]] for m in range(mm)]
            u_all = [u_re_im[m] + [z.real for z in up_rows[m]] + [z.imag for z in up_rows[m]] for m in range(mm)]
            W0 = C0 * arb_mat(u_all)
            W1 = C1 * arb_mat(u_re_im)
            w0e = W0.entries()
            w1e = W1.entries()

            two_v = [2 * v for v in vcs]
            v_rows = [[one] * M]
            vp_rows = [[czero] * M]
            if nn >= 2:
                v_rows.append(vcs)
                vp_rows.append([one] * M)
            for n in range(2, nn):
                r1, r2 = v_rows[n - 1], v_rows[n - 2]
                p1, p2 = vp_rows[n - 1], vp_rows[n - 2]
                v_rows.append([tv * a - b for tv, a, b in zip(two_v, r1, r2)])
                vp_rows.append([2 * a + tv * pa - pb for tv, a, pa, pb in zip(two_v, r1, p1, p2)])

            px = [czero] * M; px_u = [czero] * M; px_v = [czero] * M; px_t = [czero] * M
            pz = [czero] * M; pz_u = [czero] * M; pz_v = [czero] * M; pz_t = [czero] * M
            st0 = 4 * M
            st1 = 2 * M
            for n in range(nn):
                vn = v_rows[n]
                vpn = vp_rows[n]
                if is_real:
                    ox = n * st0; oz = (nn + n) * st0
                    wx = [acb(a, b) for a, b in zip(w0e[ox:ox + M], w0e[ox + M:ox + 2 * M])]
                    wxp = [acb(a, b) for a, b in zip(w0e[ox + 2 * M:ox + 3 * M], w0e[ox + 3 * M:ox + st0])]
                    wz = [acb(a, b) for a, b in zip(w0e[oz:oz + M], w0e[oz + M:oz + 2 * M])]
                    wzp = [acb(a, b) for a, b in zip(w0e[oz + 2 * M:oz + 3 * M], w0e[oz + 3 * M:oz + st0])]
                    ox1 = n * st1; oz1 = (nn + n) * st1
                    wxt = [acb(a, b) for a, b in zip(w1e[ox1:ox1 + M], w1e[ox1 + M:ox1 + st1])]
                    wzt = [acb(a, b) for a, b in zip(w1e[oz1:oz1 + M], w1e[oz1 + M:oz1 + st1])]
                else:
                    # (Cr + i Ci)(Ur + i Ui) = (Cr Ur - Ci Ui) + i (Cr Ui + Ci Ur)
                    oxr = n * st0; oxi = (2 * nn + n) * st0
                    ozr = (nn + n) * st0; ozi = (3 * nn + n) * st0
                    wx = [acb(rr - ii, ri + ir) for rr, ri, ir, ii in zip(
                        w0e[oxr:oxr + M], w0e[oxr + M:oxr + 2 * M],
                        w0e[oxi:oxi + M], w0e[oxi + M:oxi + 2 * M])]
                    wxp = [acb(rr - ii, ri + ir) for rr, ri, ir, ii in zip(
                        w0e[oxr + 2 * M:oxr + 3 * M], w0e[oxr + 3 * M:oxr + st0],
                        w0e[oxi + 2 * M:oxi + 3 * M], w0e[oxi + 3 * M:oxi + st0])]
                    wz = [acb(rr - ii, ri + ir) for rr, ri, ir, ii in zip(
                        w0e[ozr:ozr + M], w0e[ozr + M:ozr + 2 * M],
                        w0e[ozi:ozi + M], w0e[ozi + M:ozi + 2 * M])]
                    wzp = [acb(rr - ii, ri + ir) for rr, ri, ir, ii in zip(
                        w0e[ozr + 2 * M:ozr + 3 * M], w0e[ozr + 3 * M:ozr + st0],
                        w0e[ozi + 2 * M:ozi + 3 * M], w0e[ozi + 3 * M:ozi + st0])]
                    ox1r = n * st1; ox1i = (2 * nn + n) * st1
                    oz1r = (nn + n) * st1; oz1i = (3 * nn + n) * st1
                    wxt = [acb(rr - ii, ri + ir) for rr, ri, ir, ii in zip(
                        w1e[ox1r:ox1r + M], w1e[ox1r + M:ox1r + st1],
                        w1e[ox1i:ox1i + M], w1e[ox1i + M:ox1i + st1])]
                    wzt = [acb(rr - ii, ri + ir) for rr, ri, ir, ii in zip(
                        w1e[oz1r:oz1r + M], w1e[oz1r + M:oz1r + st1],
                        w1e[oz1i:oz1i + M], w1e[oz1i + M:oz1i + st1])]
                px = [a + w * v for a, w, v in zip(px, wx, vn)]
                px_u = [a + w * v for a, w, v in zip(px_u, wxp, vn)]
                px_v = [a + w * v for a, w, v in zip(px_v, wx, vpn)]
                px_t = [a + w * v for a, w, v in zip(px_t, wxt, vn)]
                pz = [a + w * v for a, w, v in zip(pz, wz, vn)]
                pz_u = [a + w * v for a, w, v in zip(pz_u, wzp, vn)]
                pz_v = [a + w * v for a, w, v in zip(pz_v, wz, vpn)]
                pz_t = [a + w * v for a, w, v in zip(pz_t, wzt, vn)]

            rzero = arb(0)
            def comp_rem(tb, ru, rv, has_u, Du, sDu, Wu, has_v, Dv, sDv, Wv):
                (et, muu, muv, mvv, mut, mvt, mtt,
                 su1, su2, suv1, sut1, sv1, sv2, svt1, suv11) = tb
                if has_u:
                    c = ((su2 + Wu * su1 / sDu) / Du).abs_upper()
                    if c < muu: muu = c
                    c = (suv1 / sDu).abs_upper()
                    if c < muv: muv = c
                    c = (sut1 / sDu).abs_upper()
                    if c < mut: mut = c
                if has_v:
                    c = ((sv2 + Wv * sv1 / sDv) / Dv).abs_upper()
                    if c < mvv: mvv = c
                    c = (svt1 / sDv).abs_upper()
                    if c < mvt: mvt = c
                    if has_u:
                        c = (suv11 / (sDu * sDv)).abs_upper()
                        if c < muv: muv = c
                return (et + (muu * ru * ru + 2 * muv * ru * rv + mvv * rv * rv
                              + 2 * mut * ru * rt + 2 * mvt * rv * rt + mtt * rt * rt) / 2).abs_upper()

            nx0 = []; na_lists = []; nz0 = []; nb_lists = []
            for j in range(M):
                ix, iz = idx_x[j], idx_z[j]
                ru, rv = rus[j], rvs[j]
                uc, vc = ucs[j], vcs[j]
                dmu = abs(uc - one) - ru; dpu = abs(uc + one) - ru
                has_u = False; Du = sDu = Wu = rzero
                if dmu > rzero and dpu > rzero:
                    Du = (dmu * dpu).abs_lower()
                    if Du > rzero:
                        sDu = Du.sqrt().abs_lower()
                        if sDu > rzero:
                            Wu = (abs(uc) + ru).abs_upper()
                            has_u = True
                dmv = abs(vc - one) - rv; dpv = abs(vc + one) - rv
                has_v = False; Dv = sDv = Wv = rzero
                if dmv > rzero and dpv > rzero:
                    Dv = (dmv * dpv).abs_lower()
                    if Dv > rzero:
                        sDv = Dv.sqrt().abs_lower()
                        if sDv > rzero:
                            Wv = (abs(vc) + rv).abs_upper()
                            has_v = True
                rem_x = comp_rem(self.tab_x[ix][iz], ru, rv, has_u, Du, sDu, Wu, has_v, Dv, sDv, Wv)
                rem_z = comp_rem(self.tab_z[ix][iz], ru, rv, has_u, Du, sDu, Wu, has_v, Dv, sDv, Wv)
                pxu, pxv, pxt = px_u[j], px_v[j], px_t[j]
                pzu, pzv, pzt = pz_u[j], pz_v[j], pz_t[j]
                nx0.append(px[j] + pxu * du0s[j] + pxv * dv0s[j] + pxt * dt0)
                nz0.append(pz[j] + pzu * du0s[j] + pzv * dv0s[j] + pzt * dt0)
                ul, vl = u_ls[j], v_ls[j]
                nal = [pxu * uv + pxv * vv for uv, vv in zip(ul, vl)]
                nbl = [pzu * uv + pzv * vv for uv, vv in zip(ul, vl)]
                nal[2] = nal[2] + pxt * t1
                nbl[2] = nbl[2] + pzt * t1
                nal.append(acb(rem_x)); nbl.append(czero)
                nal.append(czero); nbl.append(acb(rem_z))
                na_lists.append(nal)
                nb_lists.append(nbl)
            return ok_mask, nx0, na_lists, nz0, nb_lists, fail_dir


def certify_r3_torus_3d(word, modF, modG, dom_new, Rx_f, Rz_f,
                        I_old, Kref_f, rho_new_f, Wk_f, Bk,
                        nx0=32, nz0=32, H_cap_x=40, H_cap_z=220,
                        max_depth=14, max_evals=60000, batch_cap=512, prec=96,
                        i_range=None):
    """Certify sup |B_k(K)^{-1} o word o B_k(K)| on cl(E_{Rx}) x cl(E_{Rz}) x cl(B(Kref, rho_new))
    for BOTH exact (F_k, G_k) and polynomial (P_F, P_G) simultaneously."""
    require(Rx_f > 1 and Rz_f > 1 and rho_new_f > 0, "certify_r3_torus_3d: bad R/rho")
    require(modF.cmap3.I_K == I_old and modG.cmap3.I_K == I_old,
            "certify_r3_torus_3d: I_K mismatch")
    Km_o_f = (I_old[0] + I_old[1]) / 2
    Kh_o_f = (I_old[1] - I_old[0]) / 2
    require(Kh_o_f > 0 and Wk_f > 0, "certify_r3_torus_3d: bad Kh/Wk")
    for mod in (modF, modG):
        require(abs(Km_o_f - Kref_f) + rho_new_f <= Kh_o_f * (mod.rK_f - 1 / mod.rK_f) / 2,
                "certify_r3_torus_3d: disk not inside E_{rK}")
    i_lo, i_hi = (0, nx0) if i_range is None else i_range
    require(0 <= i_lo < i_hi <= nx0, "certify_r3_torus_3d: bad i_range")
    with flint.ctx.workprec(prec):
        pi = arb.pi()
        pi2 = pi * pi
        lam, mu, s0, s1, s2, q = map(frac_to_arb, Bk)
        xa, xb, za, zb = map(frac_to_arb, dom_new)
        xm, xh = (xa + xb) / 2, (xb - xa) / 2
        zm, zh = (za + zb) / 2, (zb - za) / 2
        Rx = frac_to_arb(Rx_f)
        Rz = frac_to_arb(Rz_f)
        ax_e, bx_e = (Rx + 1 / Rx) / 2, (Rx - 1 / Rx) / 2
        az_e, bz_e = (Rz + 1 / Rz) / 2, (Rz - 1 / Rz) / 2
        u_d2_h = (pi2 * ax_e / 2).abs_upper()
        v_d2_h = (pi2 * az_e / 2).abs_upper()
        cap_x = arb(H_cap_x)
        cap_z = arb(H_cap_z)
        abs_lam, abs_mu, abs_q = abs(lam), abs(mu), abs(q)
        abs_xh, abs_zh = abs(xh), abs(zh)
        czero = acb(0)

        arc_info = {}
        def get_arc_info(key):
            info = arc_info.get(key)
            if info is not None:
                return info
            ef, ff = key
            with flint.ctx.workprec(prec + 64):
                Kc, K1 = arc_disk_K(ef, ff, frac_to_arb(Kref_f), frac_to_arb(rho_new_f))
                tc = (Kc - frac_to_arb((I_old[0] + I_old[1]) / 2)) / frac_to_arb((I_old[1] - I_old[0]) / 2)
                tc_mid = acb(tc.real.mid(), tc.imag.mid())
                dt0 = tc - tc_mid
                t1 = acb(K1 / frac_to_arb((I_old[1] - I_old[0]) / 2))
                rt = (abs(dt0) + abs(t1)).abs_upper()
                tau_c = (Kc - frac_to_arb(Kref_f)) / frac_to_arb(Wk_f)
                tau_1 = K1 / frac_to_arb(Wk_f)
                sc = s0 + s1 * tau_c + s2 * tau_c * tau_c
                s_lin = (s1 + 2 * s2 * tau_c) * tau_1
                s_rem = (abs(s2) * tau_1 * tau_1).abs_upper()
            slF = modF.get_slice(key, tc_mid)
            slG = modG.get_slice(key, tc_mid)
            info = (slF, slG, dt0, t1, rt, sc, s_lin, s_rem)
            arc_info[key] = info
            return info

        # Group pending boxes by tK-arc (e, f) for batched evaluation; deterministic order!
        buckets = {
            (Fraction(0), Fraction(2)): [
                (Fraction(i, nx0), Fraction(i + 1, nx0),
                 Fraction(2 * j, nz0), Fraction(2 * (j + 1), nz0), 0)
                for i in range(i_lo, i_hi) for j in range(nz0)
            ]
        }
        max_hx = arb(0)
        max_hz = arb(0)
        n_leaf = 0
        n_eval = 0
        max_d = 0
        covered = Fraction(0)

        def push(key, item):
            lst = buckets.get(key)
            if lst is None:
                buckets[key] = [item]
            else:
                lst.append(item)

        def split_box(key, box, sd):
            a, b, c, d, dep = box
            e, f = key
            require(dep < max_depth,
                    f"certify_r3_torus_3d {word} hit max_depth={max_depth} at "
                    f"[{a},{b}]x[{c},{d}]x[{e},{f}]")
            # Anisotropy guard (avoid splitting K 4-way before x/z are refined unless K dominates)
            if sd != 2 and (f - e) > 128 * (b - a) and (f - e) > 128 * (d - c):
                sd = 2
            elif sd == 0 and (b - a) * 8 < (d - c):
                sd = 1
            elif sd == 1 and (d - c) * 8 < (b - a):
                sd = 0
            if sd == 2:
                if e == 0 and f == 2:
                    for qk in range(4):
                        push((Fraction(qk, 2), Fraction(qk + 1, 2)), (a, b, c, d, dep + 1))
                else:
                    m = (e + f) / 2
                    push((e, m), (a, b, c, d, dep + 1))
                    push((m, f), (a, b, c, d, dep + 1))
            elif sd == 0:
                m = (a + b) / 2
                push(key, (a, m, c, d, dep + 1))
                push(key, (m, b, c, d, dep + 1))
            else:
                m = (c + d) / 2
                push(key, (a, b, c, m, dep + 1))
                push(key, (a, b, m, d, dep + 1))

        while buckets:
            # Pick widest tK-arc first (so all splits into a finer arc accumulate before evaluating it!)
            key = min(buckets.keys(), key=lambda kv: (-(kv[1] - kv[0]), kv[0]))
            lst = buckets[key]
            batch = lst[:batch_cap]
            if len(lst) <= batch_cap:
                del buckets[key]
            else:
                buckets[key] = lst[batch_cap:]
            n_eval += len(batch)
            require(n_eval <= max_evals,
                    f"certify_r3_torus_3d {word} exceeded max_evals={max_evals}")
            slF, slG, dt0, t1, rt, sc, s_lin, s_rem = get_arc_info(key)
            dk_len = key[1] - key[0]

            x0s = []; a_lists = []; z0s = []; b_lists = []
            for a_f, b_f, c_f, d_f, _ in batch:
                tx0 = frac_to_arb((a_f + b_f) / 2)
                hx = frac_to_arb((b_f - a_f) / 2)
                tz0 = frac_to_arb((c_f + d_f) / 2)
                hz = frac_to_arb((d_f - c_f) / 2)
                sx, cx = tx0.sin_cos_pi()
                sz, cz = tz0.sin_cos_pi()
                u0 = acb(ax_e * cx, bx_e * sx)
                u1 = acb(-pi * ax_e * sx, pi * bx_e * cx) * hx
                ru0 = (u_d2_h * hx * hx).abs_upper()
                v0 = acb(az_e * cz, bz_e * sz)
                v1 = acb(-pi * az_e * sz, pi * bz_e * cz) * hz
                rv0 = (v_d2_h * hz * hz).abs_upper()
                x0 = lam * (xm + xh * u0)
                a0 = lam * xh * u1
                a3 = acb((abs_lam * abs_xh * ru0).abs_upper())
                rd = (abs(a0) + abs(a3)).abs_upper()
                rem_z0 = (abs_q * rd * rd + abs_mu * abs_zh * rv0 + s_rem).abs_upper()
                z0 = sc + q * x0 * x0 + mu * (zm + zh * v0)
                tqx = 2 * q * x0
                x0s.append(x0)
                z0s.append(z0)
                a_lists.append([a0, czero, czero, a3, czero])
                b_lists.append([tqx * a0, mu * zh * v1, s_lin, tqx * a3, acb(rem_z0)])

            active = batch
            for ch in reversed(word):
                if not active:
                    break
                mod, sl = (modF, slF) if ch == 'F' else (modG, slG)
                ok_mask, x0s, a_lists, z0s, b_lists, fdir = mod.eval_affine_noise_batch(
                    sl, dt0, t1, rt, x0s, a_lists, z0s, b_lists
                )
                nxt = []
                for k, box in enumerate(active):
                    if ok_mask[k]:
                        nxt.append(box)
                    else:
                        split_box(key, box, fdir[k])
                active = nxt

            for k, box in enumerate(active):
                x0 = x0s[k]; z0 = z0s[k]
                al = a_lists[k]; bl_v = b_lists[k]
                ra = arb(0)
                for av in al:
                    ra += abs(av)
                ra = ra.abs_upper()
                rem_q = (abs_q * ra * ra).abs_upper()
                tqx = 2 * q * x0
                s_num = abs(z0 - sc - q * x0 * x0) + rem_q + s_rem
                for i, (av, bv) in enumerate(zip(al, bl_v)):
                    tv = bv - tqx * av
                    if i == 2:
                        tv = tv - s_lin
                    s_num += abs(tv)
                hx_ub = ((abs(x0) + ra) / abs_lam).abs_upper()
                hz_ub = (s_num / abs_mu).abs_upper()
                if hx_ub.is_finite() and hz_ub.is_finite() and (hx_ub < cap_x) and (hz_ub < cap_z):
                    max_hx = max_hx.max(hx_ub)
                    max_hz = max_hz.max(hz_ub)
                    n_leaf += 1
                    covered += (box[1] - box[0]) * (box[3] - box[2]) * dk_len
                    if box[4] > max_d:
                        max_d = box[4]
                else:
                    s0v = (abs(bl_v[0] - tqx * al[0]) / abs_mu + abs(al[0]) / abs_lam).abs_upper()
                    s1v = (abs(bl_v[1] - tqx * al[1]) / abs_mu + abs(al[1]) / abs_lam).abs_upper()
                    s2v = (abs(bl_v[2] - tqx * al[2] - s_lin) / abs_mu + abs(al[2]) / abs_lam).abs_upper()
                    if s2v >= s0v and s2v >= s1v:
                        sd = 2
                    else:
                        sd = 0 if s0v >= s1v else 1
                    split_box(key, box, sd)

        expected = Fraction(4 * (i_hi - i_lo), nx0)
        require(covered == expected, f"certify_r3_torus_3d {word}: covered {covered} != {expected}")
        require(max_hx.is_finite() and max_hz.is_finite(), "certify_r3_torus_3d: non-finite H")
        return max_hx.abs_upper(), max_hz.abs_upper(), n_leaf, max_d, covered


def _worker_torus_3d(args):
    flint.ctx.threads = 1
    word, dom_new, Rx_f, Rz_f, nx0, nz0, i_lo, i_hi, cap_x, cap_z = args
    st = _FORK_STATE
    hx, hz, nl, md, cov = certify_r3_torus_3d(
        word, st["modF"], st["modG"], dom_new, Rx_f, Rz_f,
        st["I_old"], st["Kref_f"], st["rho_new_f"], st["Wk_f"], st["Bk"],
        nx0=nx0, nz0=nz0, H_cap_x=cap_x, H_cap_z=cap_z,
        max_depth=14, max_evals=60000, batch_cap=512, prec=st["prec"],
        i_range=(i_lo, i_hi),
    )
    return _arb_to_me_raw(hx), _arb_to_me_raw(hz), nl, md, cov


# ---------------------------------------------------------------------------
# Stage 2b: Rigorous real-box Term 1 suffix-Jacobian propagation over D x S_k
# ---------------------------------------------------------------------------

class RealChebModel3D:
    """Encloses P(X, Z, K) and D_{X,Z} P(X, Z, K) uniformly over K in I_sub
    subset cmap3.I_K by slicing at t_c = (t_a + t_b)/2 (or taking the l=0 slice
    when I_sub is None) and bounding |T_l(t) - T_l(t_c)| <= min(2, l^2 * h_t).
    """
    def __init__(self, cmap3, mx0=28, mz0=14, prec=96, I_sub=None):
        self.dom = cmap3.dom
        self.prec = prec
        Ka, Kb = cmap3.I_K
        if I_sub is None:
            self.I_sub = (Ka, Kb)
            use_slice = False
        else:
            require(Ka <= I_sub[0] < I_sub[1] <= Kb, "RealChebModel3D: I_sub not in I_K")
            self.I_sub = I_sub
            use_slice = True
        MK, Mx, Mz = cmap3.MK, cmap3.Mx, cmap3.Mz
        mm = min(Mx, mx0)
        nn = min(Mz, mz0)
        require(mm >= 1 and nn >= 1, "RealChebModel3D: empty truncation")
        self.mx0, self.mz0 = mm, nn
        if use_slice:
            Km = (Ka + Kb) / 2
            Kh = (Kb - Ka) / 2
            ta = (I_sub[0] - Km) / Kh
            tb = (I_sub[1] - Km) / Kh
            require(Fraction(-1) <= ta < tb <= Fraction(1), "RealChebModel3D: bad [ta, tb]")
            tc_f = (ta + tb) / 2
            ht_f = (tb - ta) / 2
            with flint.ctx.workprec(prec + MK + 64):
                tc = frac_to_arb(tc_f)
                Tl = [arb(1)]
                if MK >= 2:
                    Tl.append(tc)
                tt = 2 * tc
                for l in range(2, MK):
                    Tl.append(tt * Tl[l - 1] - Tl[l - 2])
                wl = [arb(0)] + [
                    frac_to_arb(min(Fraction(2), Fraction(l * l) * ht_f)).abs_upper()
                    for l in range(1, MK)
                ]
        with flint.ctx.workprec(prec):
            invS = arb(2) ** (-cmap3.B)
            xa, xb, za, zb = map(frac_to_arb, self.dom)
            self.xa, self.xb, self.za, self.zb = xa, xb, za, zb
            self.xm = (xa + xb) / 2
            self.ixh = 2 / (xb - xa)
            self.zm = (za + zb) / 2
            self.izh = 2 / (zb - za)

            def stats_and_rows(c3):
                if not use_slice:
                    t0 = tu = tv = muu = muv = mvv = 0
                    for l in range(MK):
                        cl = c3[l]
                        for m in range(Mx):
                            m2 = m * m
                            m4 = m2 * (m2 - 1) // 3
                            row = cl[m]
                            for n in range(Mz):
                                a = abs(row[n])
                                if not a:
                                    continue
                                n2 = n * n
                                if l == 0 and m < mm and n < nn:
                                    n4 = n2 * (n2 - 1) // 3
                                    muu += a * m4
                                    muv += a * m2 * n2
                                    mvv += a * n4
                                else:
                                    t0 += a
                                    tu += a * m2
                                    tv += a * n2
                    st = tuple((arb(v) * invS).abs_upper() for v in (t0, tu, tv, muu, muv, mvv))
                    rws = [[arb(c3[0][m][n]) * invS for m in range(mm)] for n in range(nn)]
                    return st, rws
                t0_out = tu_out = tv_out = 0
                t0_l = [0] * MK; tu_l = [0] * MK; tv_l = [0] * MK
                rws = [[arb(0)] * mm for _ in range(nn)]
                for l in range(MK):
                    cl = c3[l]
                    tll = Tl[l]
                    for m in range(Mx):
                        m2 = m * m
                        row = cl[m]
                        for n in range(Mz):
                            v = row[n]
                            if not v:
                                continue
                            a = abs(v)
                            n2 = n * n
                            if m < mm and n < nn:
                                rws[n][m] = rws[n][m] + (arb(v) * invS) * tll
                                if l >= 1:
                                    t0_l[l] += a
                                    tu_l[l] += a * m2
                                    tv_l[l] += a * n2
                            else:
                                t0_out += a
                                tu_out += a * m2
                                tv_out += a * n2
                muu = arb(0); muv = arb(0); mvv = arb(0)
                for n in range(nn):
                    n2 = n * n
                    n4 = n2 * (n2 - 1) // 3
                    rn = rws[n]
                    for m in range(mm):
                        av = rn[m].abs_upper()
                        m2 = m * m
                        m4 = m2 * (m2 - 1) // 3
                        muu += av * m4
                        muv += av * (m2 * n2)
                        mvv += av * n4
                t0 = arb(t0_out) * invS
                tu = arb(tu_out) * invS
                tv = arb(tv_out) * invS
                for l in range(1, MK):
                    if t0_l[l]:
                        t0 += (arb(t0_l[l]) * invS) * wl[l]
                        tu += (arb(tu_l[l]) * invS) * wl[l]
                        tv += (arb(tv_l[l]) * invS) * wl[l]
                st = tuple(v.abs_upper() for v in (t0, tu, tv, muu, muv, mvv))
                return st, rws

            self.sx, rx_rows = stats_and_rows(cmap3.cx)
            self.sz, rz_rows = stats_and_rows(cmap3.cz)
            self.C0 = arb_mat(rx_rows + rz_rows)

    def eval_box_and_jac_batch(self, xs, zs):
        with flint.ctx.workprec(self.prec):
            N = len(xs)
            ok_mask = [False] * N
            ucs = []; vcs = []; rus = []; rvs = []
            one = arb(1); zero = arb(0)
            for k in range(N):
                x, z = xs[k], zs[k]
                if not (x >= self.xa and x <= self.xb and z >= self.za and z <= self.zb):
                    continue
                u = (x - self.xm) * self.ixh
                v = (z - self.zm) * self.izh
                if not (abs(u) <= one and abs(v) <= one):
                    continue
                uc = u.mid(); vc = v.mid()
                ok_mask[k] = True
                ucs.append(uc); vcs.append(vc)
                rus.append((u - uc).abs_upper()); rvs.append((v - vc).abs_upper())
            M = len(ucs)
            if M == 0:
                return ok_mask, [], [], [], [], [], []
            mm, nn = self.mx0, self.mz0
            two_u = [2 * u for u in ucs]
            u_rows = [[one] * M]; up_rows = [[zero] * M]
            if mm >= 2:
                u_rows.append(ucs); up_rows.append([one] * M)
            for m in range(2, mm):
                r1, r2 = u_rows[m - 1], u_rows[m - 2]
                p1, p2 = up_rows[m - 1], up_rows[m - 2]
                u_rows.append([tu * a - b for tu, a, b in zip(two_u, r1, r2)])
                up_rows.append([2 * a + tu * pa - pb for tu, a, pa, pb in zip(two_u, r1, p1, p2)])
            W = self.C0 * arb_mat([u_rows[m] + up_rows[m] for m in range(mm)])
            we = W.entries()
            two_v = [2 * v for v in vcs]
            v_rows = [[one] * M]; vp_rows = [[zero] * M]
            if nn >= 2:
                v_rows.append(vcs); vp_rows.append([one] * M)
            for n in range(2, nn):
                r1, r2 = v_rows[n - 1], v_rows[n - 2]
                p1, p2 = vp_rows[n - 1], vp_rows[n - 2]
                v_rows.append([tv * a - b for tv, a, b in zip(two_v, r1, r2)])
                vp_rows.append([2 * a + tv * pa - pb for tv, a, pa, pb in zip(two_v, r1, p1, p2)])
            px = [zero] * M; px_u = [zero] * M; px_v = [zero] * M
            pz = [zero] * M; pz_u = [zero] * M; pz_v = [zero] * M
            stride = 2 * M
            for n in range(nn):
                vn = v_rows[n]; vpn = vp_rows[n]
                ox = n * stride; oz = (nn + n) * stride
                wx = we[ox:ox + M]; wxp = we[ox + M:ox + stride]
                wz = we[oz:oz + M]; wzp = we[oz + M:oz + stride]
                px = [a + w * v for a, w, v in zip(px, wx, vn)]
                px_u = [a + w * v for a, w, v in zip(px_u, wxp, vn)]
                px_v = [a + w * v for a, w, v in zip(px_v, wx, vpn)]
                pz = [a + w * v for a, w, v in zip(pz, wz, vn)]
                pz_u = [a + w * v for a, w, v in zip(pz_u, wzp, vn)]
                pz_v = [a + w * v for a, w, v in zip(pz_v, wz, vpn)]
            t0x, tux, tvx, x_uu, x_uv, x_vv = self.sx
            t0z, tuz, tvz, z_uu, z_uv, z_vv = self.sz
            yx = []; yz = []; j00 = []; j01 = []; j10 = []; j11 = []
            for k in range(M):
                ru, rv = rus[k], rvs[k]
                du_x = px_u[k] + arb(0, (x_uu * ru + x_uv * rv + tux).abs_upper())
                dv_x = px_v[k] + arb(0, (x_uv * ru + x_vv * rv + tvx).abs_upper())
                du_z = pz_u[k] + arb(0, (z_uu * ru + z_uv * rv + tuz).abs_upper())
                dv_z = pz_v[k] + arb(0, (z_uv * ru + z_vv * rv + tvz).abs_upper())
                rx_v = (t0x + du_x.abs_upper() * ru + dv_x.abs_upper() * rv).abs_upper()
                rz_v = (t0z + du_z.abs_upper() * ru + dv_z.abs_upper() * rv).abs_upper()
                yx.append(px[k] + arb(0, rx_v))
                yz.append(pz[k] + arb(0, rz_v))
                j00.append(du_x * self.ixh); j01.append(dv_x * self.izh)
                j10.append(du_z * self.ixh); j11.append(dv_z * self.izh)
            return ok_mask, yx, yz, j00, j01, j10, j11


def certify_real_term1_3d(word, rmodF, rmodG, epsF, epsG, dom_new, I_K, Kref_f, Wk_f, Bk,
                          nx0=64, nz0=16, max_depth=10, prec=96):
    """Rigorous Term 1 bound uniformly over dom_new x I_K."""
    require(rmodF.I_sub[0] <= I_K[0] < I_K[1] <= rmodF.I_sub[1] and
            rmodG.I_sub[0] <= I_K[0] < I_K[1] <= rmodG.I_sub[1],
            "certify_real_term1_3d: I_K not in rmod.I_sub")
    require(all(v.is_finite() and v >= arb(0) for v in epsF + epsG),
            "certify_real_term1_3d: bad eps")
    with flint.ctx.workprec(prec):
        lam, mu, s0, s1, s2, q = map(frac_to_arb, Bk)
        tau_iv = frac_to_arb((I_K[0] - Kref_f) / Wk_f).union(
            frac_to_arb((I_K[1] - Kref_f) / Wk_f))
        s_iv = s0 + s1 * tau_iv + s2 * tau_iv * tau_iv
        ilam = 1 / lam
        imu = 1 / mu
        xa, xb, za, zb = dom_new
        dx_f = (xb - xa) / nx0
        dz_f = (zb - za) / nz0
        pending = [
            (xa + i * dx_f, xa + (i + 1) * dx_f,
             za + j * dz_f, za + (j + 1) * dz_f, 0)
            for i in range(nx0) for j in range(nz0)
        ]
        max_ex = arb(0); max_ez = arb(0)
        n_leaf = 0
        covered = Fraction(0)
        seq = list(reversed(word))
        L = len(seq)
        while pending:
            batch = pending[:2048]
            pending = pending[2048:]
            xs = []; zs = []
            for a, b, c, d, _ in batch:
                X = frac_to_arb(a).union(frac_to_arb(b))
                Z = frac_to_arb(c).union(frac_to_arb(d))
                lx = lam * X
                xs.append(lx)
                zs.append(s_iv + q * lx * lx + mu * Z)
            active = batch
            jacs = [[] for _ in range(len(active))]
            for ch in seq:
                if not active:
                    break
                rmod = rmodF if ch == 'F' else rmodG
                ex_c, ez_c = epsF if ch == 'F' else epsG
                ok, yx, yz, j00, j01, j10, j11 = rmod.eval_box_and_jac_batch(xs, zs)
                nxt_act = []; nxt_jacs = []
                bx = arb(0, ex_c); bz = arb(0, ez_c)
                p = 0
                for k, box in enumerate(active):
                    if ok[k]:
                        nxt_act.append(box)
                        jl = jacs[k]
                        jl.append((j00[p], j01[p], j10[p], j11[p]))
                        nxt_jacs.append(jl)
                        p += 1
                    else:
                        a, b, c, d, dep = box
                        require(dep < max_depth,
                                f"certify_real_term1_3d {word} left domain at [{a},{b}]x[{c},{d}]")
                        if (b - a) >= 4 * (d - c):
                            m = (a + b) / 2
                            pending.append((a, m, c, d, dep + 1))
                            pending.append((m, b, c, d, dep + 1))
                        else:
                            m = (c + d) / 2
                            pending.append((a, b, c, m, dep + 1))
                            pending.append((a, b, m, d, dep + 1))
                xs = [v + bx for v in yx]
                zs = [v + bz for v in yz]
                active = nxt_act
                jacs = nxt_jacs
            for k in range(len(active)):
                n_leaf += 1
                bx_a, bx_b, bx_c, bx_d, _ = active[k]
                covered += (bx_b - bx_a) * (bx_d - bx_c)
                s00 = ilam; s01 = arb(0)
                s10 = -2 * q * xs[k] * imu; s11 = imu
                ex_tot = arb(0); ez_tot = arb(0)
                jl = jacs[k]
                for j in range(L - 1, -1, -1):
                    ex_c, ez_c = epsF if seq[j] == 'F' else epsG
                    ex_tot += s00.abs_upper() * ex_c + s01.abs_upper() * ez_c
                    ez_tot += s10.abs_upper() * ex_c + s11.abs_upper() * ez_c
                    if j > 0:
                        a00, a01, a10, a11 = jl[j]
                        s00, s01, s10, s11 = (
                            s00 * a00 + s01 * a10,
                            s00 * a01 + s01 * a11,
                            s10 * a00 + s11 * a10,
                            s10 * a01 + s11 * a11,
                        )
                max_ex = max_ex.max(ex_tot.abs_upper())
                max_ez = max_ez.max(ez_tot.abs_upper())
        require(covered == (xb - xa) * (zb - za),
                f"certify_real_term1_3d {word}: covered area mismatch")
        require(max_ex.is_finite() and max_ez.is_finite(), "certify_real_term1_3d: non-finite")
        return max_ex.abs_upper(), max_ez.abs_upper(), n_leaf


def _worker_term1_sub(args):
    flint.ctx.threads = 1
    Is, nx0, nz0 = args
    st = _FORK_STATE
    rmF = RealChebModel3D(st["Fm3"], 28, 14, prec=96, I_sub=Is)
    rmG = RealChebModel3D(st["Gm3"], 36, 14, prec=96, I_sub=Is)
    fx, fz, nf = certify_real_term1_3d(
        "GFG", rmF, rmG, st["epsF"], st["epsG"], st["dF"], Is,
        st["Kref_f"], st["Wk_f"], st["Bk"], nx0=nx0, nz0=nz0, prec=96)
    gx, gz, ng = certify_real_term1_3d(
        "GFGFG", rmF, rmG, st["epsF"], st["epsG"], st["dG"], Is,
        st["Kref_f"], st["Wk_f"], st["Bk"], nx0=nx0, nz0=nz0, prec=96)
    return (_arb_to_me_raw(fx), _arb_to_me_raw(fz), nf,
            _arb_to_me_raw(gx), _arb_to_me_raw(gz), ng, Is[1] - Is[0])


def certify_real_term1_split(Fm3, Gm3, epsF, epsG, dF, dG, I_target,
                             Kref_f, Wk_f, Bk, nt=4, nx0=96, nz0=24, jobs=1):
    """Partition I_target into nt contiguous equal subintervals and certify
    Term 1 for both GFG and GFGFG uniformly over D x I_target."""
    require(nt >= 1 and I_target[0] < I_target[1], "certify_real_term1_split: bad args")
    require(Fm3.I_K[0] <= I_target[0] and I_target[1] <= Fm3.I_K[1],
            "certify_real_term1_split: I_target not in I_K")
    a, b = I_target
    step = (b - a) / nt
    subs = [(a + j * step, a + (j + 1) * step) for j in range(nt)]
    require(subs[0][0] == a and subs[-1][1] == b, "term1_split: endpoint mismatch")
    for j in range(nt - 1):
        require(subs[j][1] == subs[j + 1][0], "term1_split: gap")
    _FORK_STATE.clear()
    _FORK_STATE.update({
        "Fm3": Fm3, "Gm3": Gm3, "epsF": epsF, "epsG": epsG,
        "dF": dF, "dG": dG, "Kref_f": Kref_f, "Wk_f": Wk_f, "Bk": Bk,
    })
    tasks = [(Is, nx0, nz0) for Is in subs]
    try:
        if jobs > 1 and nt > 1:
            ctx = mp.get_context("fork")
            with ctx.Pool(processes=min(jobs, nt)) as pool:
                res = pool.map(_worker_term1_sub, tasks)
        else:
            res = [_worker_term1_sub(t) for t in tasks]
    finally:
        _FORK_STATE.clear()
    cov = Fraction(0)
    nf_tot = ng_tot = 0
    with flint.ctx.workprec(128):
        fx = fz = gx = gz = arb(0)
        for r in res:
            fx = fx.max(_me_raw_to_arb(r[0]))
            fz = fz.max(_me_raw_to_arb(r[1]))
            nf_tot += r[2]
            gx = gx.max(_me_raw_to_arb(r[3]))
            gz = gz.max(_me_raw_to_arb(r[4]))
            ng_tot += r[5]
            cov += r[6]
        require(cov == b - a, "term1_split: covered K-length mismatch")
        return fx.abs_upper(), fz.abs_upper(), gx.abs_upper(), gz.abs_upper(), nf_tot, ng_tot


# ---------------------------------------------------------------------------
# UNTRUSTED HEURISTICS (deterministic, pure int/arb; outputs converted to
# exact dyadic Fractions and rigorously certified by the stages above/below)
# ---------------------------------------------------------------------------

def choose_lambda0_heuristic(Kref_f):
    with flint.ctx.workprec(128):
        K = frac_to_arb(Kref_f)
        z0 = arb("0.594920907601")
        s0 = arb("-0.019194")
        c2 = arb("0.1303089305")
        c4 = arb("0.730683")
        pi = arb.pi()
        ck2 = K / (2 * pi)
        ck4 = K / (4 * pi)
        fx, _ = iter_G0_arb(arb(0), z0, 5, 8, ck2, ck4)
        ax = (-fx).mid()
        eps = arb("1e-10")
        gxp, _ = iter_G0_arb(arb(0), z0 + eps, 8, 13, ck2, ck4)
        gxm, _ = iter_G0_arb(arb(0), z0 - eps, 8, 13, ck2, ck4)
        bz = (ax / ((gxp - gxm) / (2 * eps))).mid()
        return tuple(arb_to_dyadic_frac(v, 48) for v in (z0, s0, c2, c4, ax, bz))


def choose_Bk_2d_heuristic(Fm, Gm):
    Bh = 80
    Sh = 1 << Bh
    Bhm1 = Bh - 1

    def make_eval(cm, mx=32, mz=16):
        mx = min(mx, cm.Mx)
        mz = min(mz, cm.Mz)
        sh = cm.B - Bh
        def sc(v):
            if sh > 0:
                return (v + (1 << (sh - 1))) >> sh
            return v << (-sh) if sh < 0 else v
        cx = [[sc(cm.cx[m][n]) for n in range(mz)] for m in range(mx)]
        cz = [[sc(cm.cz[m][n]) for n in range(mz)] for m in range(mx)]
        xm = frac_round_fixed(cm.xm_f, Bh)
        ixh = frac_round_fixed(cm.ixh_f, Bh)
        zm = frac_round_fixed(cm.zm_f, Bh)
        izh = frac_round_fixed(cm.izh_f, Bh)
        def ev(x, z):
            u = ((x - xm) * ixh) >> Bh
            v = ((z - zm) * izh) >> Bh
            if u > 2 * Sh: u = 2 * Sh
            elif u < -2 * Sh: u = -2 * Sh
            if v > 2 * Sh: v = 2 * Sh
            elif v < -2 * Sh: v = -2 * Sh
            tv = [Sh, v]
            for n in range(2, mz):
                tv.append(((v * tv[n - 1]) >> Bhm1) - tv[n - 2])
            bx1 = bx2 = bz1 = bz2 = 0
            for m in range(mx - 1, 0, -1):
                rx = cx[m]; rz = cz[m]
                wx = 0; wz = 0
                for n in range(mz):
                    t = tv[n]
                    wx += rx[n] * t
                    wz += rz[n] * t
                bx1, bx2 = ((u * bx1) >> Bhm1) - bx2 + (wx >> Bh), bx1
                bz1, bz2 = ((u * bz1) >> Bhm1) - bz2 + (wz >> Bh), bz1
            rx0 = cx[0]; rz0 = cz[0]
            wx0 = sum(rx0[n] * tv[n] for n in range(mz)) >> Bh
            wz0 = sum(rz0[n] * tv[n] for n in range(mz)) >> Bh
            return ((u * bx1) >> Bh) - bx2 + wx0, ((u * bz1) >> Bh) - bz2 + wz0
        return ev, xm, ixh

    eF, fxm, fixh = make_eval(Fm)
    eG, gxm, gixh = make_eval(Gm)

    def eWord(nf, ng, x, z):
        rf, rg = nf, ng
        while rf > 0 or rg > 0:
            if rf == 0:
                x, z = eG(x, z); rg -= 1
            elif rg == 0:
                x, z = eF(x, z); rf -= 1
            elif abs((x - fxm) * fixh) < abs((x - gxm) * gixh):
                x, z = eF(x, z); rf -= 1
            else:
                x, z = eG(x, z); rg -= 1
        return x, z

    def eSeq(word, x, z):
        for ch in reversed(word):
            x, z = eF(x, z) if ch == 'F' else eG(x, z)
        return x, z

    fib = fibonacci_list(12)
    z_lim = (75 * Sh) // 1000
    zs = []
    for m in range(4, 11):
        nf, ng = fib[m - 1], fib[m]
        if len(zs) >= 2:
            d = zs[-1] - zs[-2]
            g = zs[-1] - (33 * d) // 100
            w = max((9 * abs(d)) // 10, Sh // (10 ** 12))
            a = max(g - w, -z_lim)
            b = min(g + w, z_lim)
        else:
            a = -(6 * Sh) // 100
            b = (6 * Sh) // 100
        fa = eWord(nf, ng, 0, a)[0]
        fb = eWord(nf, ng, 0, b)[0]
        if (fa > 0 and fb > 0) or (fa < 0 and fb < 0):
            ok = False
            prev_z = -z_lim
            prev_f = eWord(nf, ng, 0, prev_z)[0]
            for i in range(1, 61):
                cz = -z_lim + (2 * z_lim * i) // 60
                cf = eWord(nf, ng, 0, cz)[0]
                if (prev_f <= 0 <= cf) or (cf <= 0 <= prev_f):
                    a, b, fa, fb = prev_z, cz, prev_f, cf
                    ok = True
                    break
                prev_z, prev_f = cz, cf
            if not ok:
                break
        for it in range(40):
            if b - a <= (Sh >> 60):
                break
            if it % 2 == 0 and fb != fa:
                cand = a - (fa * (b - a)) // (fb - fa)
                if not (a + (b - a) // 16 < cand < b - (b - a) // 16):
                    cand = (a + b) >> 1
            else:
                cand = (a + b) >> 1
            fc = eWord(nf, ng, 0, cand)[0]
            if (fa <= 0 <= fc) or (fc <= 0 <= fa):
                b, fb = cand, fc
            else:
                a, fa = cand, fc
        zs.append((a + b) >> 1)

    require(len(zs) >= 1, "choose_Bk_2d_heuristic: no m=4 periodic orbit found")
    with flint.ctx.workprec(96):
        invSh = arb(2) ** (-Bh)
        if len(zs) >= 3:
            z0, z1, z2 = (arb(v) * invSh for v in zs[-3:])
            den = z2 - 2 * z1 + z0
            s_a = (z2 - (z2 - z1) ** 2 / den).mid() if abs(den) > arb("1e-20") else z2
            mu1 = ((z2 - z1) / (z1 - z0)).mid() if abs(z1 - z0) > arb("1e-20") else arb("-0.33")
        else:
            s_a = arb(zs[-1]) * invSh
            mu1 = arb("-0.33")
        s_i = arb_nearest_int(s_a * Sh)
        dx5_i, dz5_i = eWord(fib[4], fib[5], 0, s_i)
        dx6_i, dz6_i = eWord(fib[5], fib[6], 0, s_i)
        dx5 = arb(dx5_i) * invSh; dz5 = arb(dz5_i - s_i) * invSh
        dx6 = arb(dx6_i) * invSh; dz6 = arb(dz6_i - s_i) * invSh
        q_den = dx6 * dx6 - mu1 * dx5 * dx5
        q_a = ((dz6 - mu1 * dz5) / q_den).mid() if abs(q_den) > arb("1e-20") else arb(0)
        fx_i, _ = eSeq("GFG", 0, s_i)
        lam_a = (-arb(fx_i) * invSh).mid()
        eps_i = Sh >> 24
        gxp_i, _ = eSeq("GFGFG", 0, s_i + eps_i)
        gxm_i, _ = eSeq("GFGFG", 0, s_i - eps_i)
        dxdz = (arb(gxp_i - gxm_i) / arb(2 * eps_i)).mid()
        require(abs(dxdz) > arb("1e-10"), "choose_Bk_2d_heuristic: zero twist")
        mu_a = (lam_a / dxdz).mid()
        z4_i = zs[0]
        xp_i, _ = eSeq("GFGFG", eps_i, z4_i)
        xm_i, _ = eSeq("GFGFG", -eps_i, z4_i)
        _, zp_i = eSeq("GFGFG", 0, z4_i + eps_i)
        _, zm_i = eSeq("GFGFG", 0, z4_i - eps_i)
        tr = (arb(xp_i - xm_i + zp_i - zm_i) / arb(2 * eps_i)).mid()
        res4_f = arb_to_dyadic_frac((2 - tr) / 4, 48)
        return tuple(arb_to_dyadic_frac(v, 48) for v in (lam_a, mu_a, s_a, q_a)), res4_f


def choose_Bk_3d_heuristic(Fm3, Gm3, Kref_f, Wk_f):
    """Fit s_k(tau) = s0 + s1*tau + s2*tau^2 at tau = 0, 1/4, 1/2 (where
    tau = (K - Kref) / W_k), taking (lam, mu, q) at tau = 0."""
    Ka, Kb = Fm3.I_K
    Km = (Ka + Kb) / 2
    Kh = (Kb - Ka) / 2
    taus = [Fraction(0), Fraction(1, 4), Fraction(1, 2)]
    pts = []
    for tau in taus:
        K = Kref_f + tau * Wk_f
        tf = (K - Km) / Kh
        if tf < -1:
            tf = Fraction(-1)
        elif tf > 1:
            tf = Fraction(1)
        with flint.ctx.workprec(128):
            ta = frac_to_arb(tf)
        Fj, _, _ = Fm3.slice_at_t(ta, 96, 32, 16)
        Gj, _, _ = Gm3.slice_at_t(ta, 96, 32, 16)
        bk, res4 = choose_Bk_2d_heuristic(Fj, Gj)
        pts.append((bk, res4))
    lam, mu, y0, q = pts[0][0]
    y1 = pts[1][0][2]
    y2 = pts[2][0][2]
    # Exact quadratic through (0, y0), (1/4, y1), (1/2, y2):
    # s0 = y0, s1 = -6*y0 + 8*y1 - 2*y2, s2 = 8*(y0 - 2*y1 + y2)
    s0 = y0
    s1 = -6 * y0 + 8 * y1 - 2 * y2
    s2 = 8 * (y0 - 2 * y1 + y2)
    # Also check res4 at tau = 1 (right endpoint of S_k) for logging
    with flint.ctx.workprec(128):
        F1, _, _ = Fm3.slice_at_t(arb(1), 96, 32, 16)
        G1, _, _ = Gm3.slice_at_t(arb(1), 96, 32, 16)
    _, res4_hi = choose_Bk_2d_heuristic(F1, G1)
    # Clamp s2 only if wildly noisy (untrusted heuristic; certified later)
    if abs(s2) > Fraction(1, 10000):
        s2 = Fraction(0)
        s1 = 4 * (y1 - y0)
    return (lam, mu, frac_to_dyadic(s0, 48), frac_to_dyadic(s1, 48),
            frac_to_dyadic(s2, 48), q), pts[0][1], res4_hi


# ---------------------------------------------------------------------------
# Stage 3: Exact serialization to cover.cpp and result verification
# ---------------------------------------------------------------------------

def serialize_map3d_for_cover(cmap3, eps, H, R_f, mx_cap=56, mz_cap=24, mk_cap=20,
                              prune_bits=46):
    """Truncate and round ChebMap3D to exact IEEE-754-safe dyadic (man, exp)
    coefficients P_0, computing rigorous upper bounds (eps_x, eps_z, eps_xu,
    eps_xv, eps_zv) on |h - P_0| and |d_{u,v} h - d_{u,v} P_0| over [-1, 1]^3.
    """
    MK, Mx, Mz = cmap3.MK, cmap3.Mx, cmap3.Mz
    B = cmap3.B
    mx0 = min(Mx, mx_cap)
    mz0 = min(Mz, mz_cap)
    mk0 = min(MK, mk_cap)
    thresh = (1 << (B - prune_bits)) if B > prune_bits else 0

    def convert(c3):
        out = [[[(0, 0)] * mz0 for _ in range(mx0)] for _ in range(mk0)]
        e0 = eu = ev = 0  # exact ints in units of 2^{-B}
        max_k = 1; max_m = 1; max_n = 1
        for l in range(MK):
            cl = c3[l]
            for m in range(Mx):
                m2 = m * m
                row = cl[m]
                for n in range(Mz):
                    v = row[n]
                    if not v:
                        continue
                    n2 = n * n
                    av = abs(v)
                    wt = max(1, m2, n2)
                    if l < mk0 and m < mx0 and n < mz0 and av * wt >= thresh:
                        mi, ei, er = int_fixed_to_me_near(v, B)
                        out[l][m][n] = (mi, ei)
                        if mi != 0:
                            if l + 1 > max_k: max_k = l + 1
                            if m + 1 > max_m: max_m = m + 1
                            if n + 1 > max_n: max_n = n + 1
                        if er:
                            e0 += er; eu += er * m2; ev += er * n2
                    else:
                        e0 += av; eu += av * m2; ev += av * n2
        return out, e0, eu, ev, max_k, max_m, max_n

    ox, ex0, exu, exv, kx, mx_u, nx_u = convert(cmap3.cx)
    oz, ez0, _ezu, ezv, kz, mz_u, nz_u = convert(cmap3.cz)
    mk_f = max(kx, kz)
    mx_f = max(mx_u, mz_u)
    mz_f = max(nx_u, nz_u)
    require(mk_f <= 24 and mx_f <= 64 and mz_f <= 32, "serialize_map3d: exceeds cover.cpp caps")

    with flint.ctx.workprec(max(128, B + 32)):
        invS = arb(2) ** (-B)
        dx_u_hp = cheb_deriv1_err_1d(eps[0], H[0], R_f[0], Mx)
        dx_v_hp = cheb_deriv1_err_1d(eps[0], H[0], R_f[1], Mz)
        dz_v_hp = cheb_deriv1_err_1d(eps[1], H[1], R_f[1], Mz)
        ex_tot = (eps[0] + arb(ex0) * invS).abs_upper()
        ez_tot = (eps[1] + arb(ez0) * invS).abs_upper()
        exu_tot = (dx_u_hp + arb(exu) * invS).abs_upper()
        exv_tot = (dx_v_hp + arb(exv) * invS).abs_upper()
        ezv_tot = (dz_v_hp + arb(ezv) * invS).abs_upper()

    ex_me = arb_ub_to_me_ceil(ex_tot)
    ez_me = arb_ub_to_me_ceil(ez_tot)
    exu_me = arb_ub_to_me_ceil(exu_tot)
    exv_me = arb_ub_to_me_ceil(exv_tot)
    ezv_me = arb_ub_to_me_ceil(ezv_tot)

    dom_me = [frac_to_me_exact(v) for v in cmap3.dom]
    lines = [
        " ".join(fmt_me(v) for v in dom_me) + f" {mk_f} {mx_f} {mz_f}",
        " ".join(fmt_me(v) for v in (ex_me, ez_me, exu_me, exv_me, ezv_me)),
    ]
    for arr in (ox, oz):
        toks = []
        for l in range(mk_f):
            for m in range(mx_f):
                row = arr[l][m]
                for n in range(mz_f):
                    mi, ei = row[n]
                    toks.append(f"{mi} {ei}")
        lines.append(" ".join(toks))
    max_e0 = max(me_to_frac(ex_me), me_to_frac(ez_me))
    max_e1 = max(me_to_frac(exu_me), me_to_frac(exv_me), me_to_frac(ezv_me))
    return "\n".join(lines), (mk_f, mx_f, mz_f), max_e0, max_e1


def _run_cover_proc(args):
    cover_bin, mode, payload, n_tasks, q_key = args
    proc = subprocess.run(
        [cover_bin, mode],
        input=payload,
        text=True,
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0:
        err = proc.stderr.strip().splitlines()
        msg = err[-1] if err else f"rc={proc.returncode}"
        raise VerificationError(f"cover {mode} failed: {msg}")
    lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
    require(lines and lines[-1] == "COVER_OK", f"cover {mode}: missing COVER_OK")
    results = {}
    tight = {i: [] for i in range(n_tasks)}
    for ln in lines[:-1]:
        parts = ln.split()
        if parts[0] == "TASK":
            require(len(parts) == 9 and parts[2] == "OK", f"bad TASK line: {ln}")
            idx = int(parts[1])
            require(0 <= idx < n_tasks and idx not in results, f"duplicate/bad task idx: {ln}")
            kv = {}
            for tok in parts[3:]:
                k, v = tok.split("=", 1)
                kv[k] = v
            require(kv.get("area") == FULL_AREA_HEX, f"cover {mode} area mismatch: {ln}")
            leaves = int(kv["leaves"])
            steps = int(kv["steps"])
            mq = int(kv[q_key])
            md = int(kv["max_d"])
            mm_f = ieee754_bits_to_frac(kv["min_margin_bits"])
            require(leaves >= 1 and steps >= 1 and mq >= 1 and md >= 0 and mm_f >= 0,
                    f"cover {mode} invalid stats: {ln}")
            results[idx] = (leaves, steps, mq, md, mm_f)
        elif parts[0] == "TIGHT":
            require(len(parts) == 8, f"bad TIGHT line: {ln}")
            idx = int(parts[1])
            require(0 <= idx < n_tasks, f"bad TIGHT idx: {ln}")
            tight[idx].append((int(parts[2]), int(parts[3]), int(parts[4]),
                               int(parts[5]), int(parts[6]), parts[7]))
        else:
            raise VerificationError(f"unexpected cover output: {ln}")
    require(len(results) == n_tasks, f"cover {mode}: expected {n_tasks} tasks, got {len(results)}")
    return [results[i] for i in range(n_tasks)], [tight[i] for i in range(n_tasks)]


def run_cover_jobs(job_list, jobs):
    """Run a list of _run_cover_proc tuples (at most `jobs` concurrently, deterministic)."""
    if jobs == 1 or len(job_list) <= 1:
        return [_run_cover_proc(j) for j in job_list]
    ctx = mp.get_context("fork")
    with ctx.Pool(processes=min(jobs, len(job_list))) as pool:
        return pool.map(_run_cover_proc, job_list)


def make_renorm_payload(x_cut_f, serF, serG, tasks, keep_tight=0):
    lines = [fmt_me(frac_to_me_exact(x_cut_f)), serF, serG, f"{len(tasks)} {keep_tight}"]
    for ta_me, tb_me, za_me, zb_me, Lmax, max_d, max_leaves in tasks:
        lines.append(
            f"{fmt_me(ta_me)} {fmt_me(tb_me)} {fmt_me(za_me)} {fmt_me(zb_me)} "
            f"{Lmax} {max_d} {max_leaves}"
        )
    lines.append("END\n")
    return "\n".join(lines)


def two_pi_bracket_me():
    with flint.ctx.workprec(128):
        tp = 2 * arb.pi()
        sc = arb(1 << 50)
        lo_i = arb_nearest_int((tp * sc).abs_lower()) - 1
        while arb(lo_i + 1) / sc < tp:
            lo_i += 1
        hi_i = lo_i + 1
        require(arb(lo_i) / sc < tp and tp < arb(hi_i) / sc, "two_pi_bracket failed")
        return _check_me(lo_i, -50), _check_me(hi_i, -50)


# ---------------------------------------------------------------------------
# Main verification pipeline
# ---------------------------------------------------------------------------

def compile_cover(tmpdir):
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cover.cpp")
    require(os.path.isfile(src), "cover.cpp not found beside verify.py")
    out = os.path.join(tmpdir, "cover")
    ver = subprocess.run(["g++", "--version"], text=True, capture_output=True, check=False)
    require(ver.returncode == 0, "g++ not available")
    gpp_ver = ver.stdout.splitlines()[0].strip() if ver.stdout else "unknown"
    proc = subprocess.run(["g++"] + CXX_FLAGS + [src, "-o", out],
                          text=True, capture_output=True, check=False)
    if proc.returncode != 0:
        raise VerificationError(f"g++ failed to compile cover.cpp (rc={proc.returncode})")
    st = subprocess.run([out, "selftest"], text=True, capture_output=True, check=False)
    require(st.returncode == 0 and st.stdout.strip() == "SELFTEST_OK",
            f"cover selftest failed: {st.stderr.strip()}")
    return out, gpp_ver


def run_verification(U_f, target_f, max_steps, d0, jobs=2, dump_tight=False,
                     max_leaves_renorm=500000):
    flint.ctx.threads = 1
    t_start = time.monotonic_ns()
    require(U_f >= 0, "U must be nonnegative")
    require(U_f <= target_f, f"U = {U_f} exceeds target {target_f}")
    require(1 <= max_steps <= 12, "max_steps must be in [1, 12]")
    require(24 <= d0 <= 60, "d0 must be in [24, 60]")
    require(jobs in (1, 2), "jobs must be 1 or 2")

    # Exact dyadic constants and domains
    Kref_f = frac_to_dyadic(Fraction(97163540605, 10 ** 11), 48)
    K_top = Fraction(1997, 2048)   # 0.97509765625
    K_98 = Fraction(251, 256)      # 0.98046875
    K_two = Fraction(2, 1)
    Z_out = Fraction(7, 128)       # 0.0546875
    Z_in = Fraction(7, 4096)       # 0.001708984375
    dF = (Fraction(7, 32), Fraction(15, 16), Fraction(-3, 16), Fraction(3, 16))
    dG = (Fraction(-15, 16), Fraction(3, 8), Fraction(-3, 16), Fraction(3, 16))
    x_cut = Fraction(19, 64)       # 0.296875
    gamma = Fraction(43, 10)
    W0 = Fraction(136, 100000)     # 0.00136
    rho0 = Fraction(1, 100)        # 0.010
    d_core = Fraction(16)

    # Compute exact K-schedule stopping step S
    if U_f >= K_top:
        S = 0
    else:
        S = 0
        while S < max_steps and (Kref_f + W0 / (gamma ** S)) > U_f:
            S += 1
        # If U_f <= Kref_f (e.g. subcritical negative test), S == max_steps and the
        # final core check attempts [U_f, K_{S-1}] and must fail unless excluded.
    require(U_f < K_two, "U >= 2 is already excluded analytically")

    with tempfile.TemporaryDirectory(prefix="pc90617_cover_") as tmpdir:
        tc0 = time.monotonic_ns()
        cover_bin, gpp_ver = compile_cover(tmpdir)
        tc1 = time.monotonic_ns()
        # Extract short g++ version token (e.g. 15.2.0) to avoid printing distro/host noise
        gpp_tok = gpp_ver.split()[-1] if gpp_ver.split() else "unknown"
        print(
            f"PC-90617 upper-bound verifier: U = {U_f.numerator}/{U_f.denominator} "
            f"(<= target {target_f.numerator}/{target_f.denominator}), "
            f"n0 = 6, S = {S} (N = {6 + 3 * S}), d0 = {d0}, jobs = {jobs}, "
            f"python = {sys.version_info[0]}.{sys.version_info[1]}.{sys.version_info[2]}, "
            f"python-flint = {flint.__version__}, g++ = {gpp_tok}",
            flush=True,
        )
        print(f"[cover] compiled and SELFTEST_OK ({fmt_dt(tc0, tc1)}s)", flush=True)

        lam0 = choose_lambda0_heuristic(Kref_f)
        z0_f, s0_f, c2_f, c4_f, a0_f, b0_f = lam0
        require(a0_f > 0 and b0_f > 0, "Lambda_0: require a0 > 0, b0 > 0")
        print(
            f"Kref={Kref_f} K_top={K_top} K_98={K_98} Z_out={Z_out} Z_in={Z_in} "
            f"W0={W0} rho0={rho0} gamma={gamma}",
            flush=True,
        )
        print(
            f"Lambda_0 (exact dyadic): z0={z0_f} s0={s0_f} c2={c2_f} c4={c4_f} a0={a0_f} b0={b0_f}",
            flush=True,
        )

        tp_lo_me, tp_hi_me = two_pi_bracket_me()
        keep_t = 4 if dump_tight else 0

        # -------------------------------------------------------------------
        # Stage 0: Macroscopic cover of [U, 2] x [1/2, 1] \ golden strip
        # -------------------------------------------------------------------
        tm0 = time.monotonic_ns()
        U_me = frac_to_me_floor(U_f)
        U_me_f = me_to_frac(U_me)
        require(U_me_f <= U_f, "U_me > U")
        Kref_me = frac_to_me_exact(Kref_f)
        s0_me = frac_to_me_exact(s0_f)
        K_top_me = frac_to_me_exact(K_top)
        K_98_me = frac_to_me_exact(K_98)
        one_me = (1, 0)
        two_me = (2, 0)
        half_me = (1, -1)
        zero_me = (0, 0)
        w_bot_f = Fraction(511, 1024)   # 0.4990234375
        w_top_f = Fraction(1025, 1024)  # 1.0009765625
        w_bot_me = frac_to_me_exact(w_bot_f)
        w_top_me = frac_to_me_exact(w_top_f)
        w_lo_cut_me = frac_to_me_ceil(z0_f - b0_f * Z_out)
        w_hi_cut_me = frac_to_me_floor(z0_f + b0_f * Z_out)
        w_lo_cut_f = me_to_frac(w_lo_cut_me)
        w_hi_cut_f = me_to_frac(w_hi_cut_me)
        require(w_lo_cut_f >= z0_f - b0_f * Z_out, "macro lo cut gap")
        require(w_hi_cut_f <= z0_f + b0_f * Z_out, "macro hi cut gap")
        require(w_bot_f < w_lo_cut_f < w_hi_cut_f < w_top_f, "macro w ordering")

        # Verify in exact Fraction that sheared [w_bot, w_top] covers z in [1/2, 1]
        # across every sheared K-interval endpoint.
        for Kf in (min(U_me_f, K_top), K_top, K_98, Fraction(1)):
            require(w_bot_f + s0_f * (Kf - Kref_f) <= Fraction(1, 2),
                    f"macro w_bot fails to cover 1/2 at K={Kf}")
            require(w_top_f + s0_f * (Kf - Kref_f) >= Fraction(1, 1),
                    f"macro w_top fails to cover 1 at K={Kf}")

        macro_specs = [
            ("M0 [1,2]", one_me, two_me, half_me, one_me, zero_me, one_me, 2000, 60, 1000000),
            ("M1 [K_98,1]", K_98_me, one_me, w_bot_me, w_top_me, s0_me, Kref_me, 2000, 60, 1000000),
            ("M2 [K_top,K_98]", K_top_me, K_98_me, w_bot_me, w_top_me, s0_me, Kref_me, 5000, 60, 1000000),
        ]
        if U_f < K_top:
            macro_specs.append(
                ("M3 [U,K_top]-lo", U_me, K_top_me, w_bot_me, w_lo_cut_me, s0_me, Kref_me, 5000, 60, 1000000)
            )
            macro_specs.append(
                ("M4 [U,K_top]-hi", U_me, K_top_me, w_hi_cut_me, w_top_me, s0_me, Kref_me, 5000, 60, 1000000)
            )
        # Verify exact K-coverage of [U, 2]
        require(K_top < K_98 < Fraction(1) < K_two, "macro K ordering")
        if U_f < K_top:
            require(U_me_f <= U_f < K_top, "macro U coverage")

        def mk_macro_job(sp):
            _, ka, kb, wa, wb, sl, kr, qm, md, ml = sp
            pl = "\n".join([
                f"{fmt_me(tp_lo_me)} {fmt_me(tp_hi_me)}",
                f"1 {keep_t}",
                f"{fmt_me(ka)} {fmt_me(kb)} {fmt_me(wa)} {fmt_me(wb)} {fmt_me(sl)} {fmt_me(kr)} {qm} {md} {ml}",
                "END\n",
            ])
            return (cover_bin, "macro", pl, 1, "max_q")

        print("--- Part I: macroscopic exclusion of [U, 2] x [1/2, 1] \\ S_gold ---", flush=True)
        # Run each macro task as its own deterministic job (bit-identical for jobs=1,2).
        m_outs = run_cover_jobs([mk_macro_job(sp) for sp in macro_specs], jobs)
        tm1 = time.monotonic_ns()
        tot_m_leaves = 0
        tot_m_steps = 0
        for sp, (res_l, t_l) in zip(macro_specs, m_outs):
            lv, stp, mq, md, mm_f = res_l[0]
            tot_m_leaves += lv
            tot_m_steps += stp
            print(f"[macro] {sp[0]:16s} leaves={lv} steps={stp} max_q={mq} max_d={md} "
                  f"min_margin>={fmt_lb_frac(mm_f, 3)}", flush=True)
            if dump_tight:
                for tr in t_l[0]:
                    print(f"  TIGHT {sp[0]} {tr}", flush=True)
        print(f"[macro] total: leaves={tot_m_leaves} steps={tot_m_steps} ({fmt_dt(tm0, tm1)}s)", flush=True)

        if U_f >= K_top:
            print(
                f"[summary] macro_leaves={tot_m_leaves} macro_steps={tot_m_steps} "
                f"renorm_leaves=0 renorm_steps=0 "
                f"K_covered=[{U_f.numerator}/{U_f.denominator}, 2] (plus [2, inf) analytic)",
                flush=True,
            )
            print(f"Total elapsed: {fmt_dt(t_start, time.monotonic_ns())}s", flush=True)
            return

        print("--- Part II: renormalized exclusion of S_gold ---", flush=True)

        # -------------------------------------------------------------------
        # Stage 1: Base 3D pair (F_6, G_6) on B(Kref, rho_0), C_0, and S_0
        # -------------------------------------------------------------------
        RF = (Fraction(17, 5), Fraction(7, 1))
        RG = (Fraction(9, 4), Fraction(7, 1))
        rho_k = rho0
        W_k = W0
        K_k = Kref_f + W_k
        require(K_k < K_top, "K_0 >= K_top")

        tb0 = time.monotonic_ns()
        hfx, hfz, nlF, mdF = certify_base_torus_3d(
            5, 8, Kref_f, rho_k, lam0, dF, RF[0], RF[1],
            nx0=32, nz0=32, H_cap_x=25, H_cap_z=120)
        hgx, hgz, nlG, mdG = certify_base_torus_3d(
            8, 13, Kref_f, rho_k, lam0, dG, RG[0], RG[1],
            nx0=32, nz0=32, H_cap_x=30, H_cap_z=200)
        HF = (hfx, hfz)
        HG = (hgx, hgz)
        tb1 = time.monotonic_ns()

        Z_out_me = frac_to_me_exact(Z_out)
        nZ_out_me = frac_to_me_exact(-Z_out)
        Z_in_me = frac_to_me_exact(Z_in)
        nZ_in_me = frac_to_me_exact(-Z_in)
        m1_me = (-1, 0)
        p1_me = (1, 0)

        # Track exact covered subintervals of [U_f, K_top] whose entire core is excluded!
        K_uncovered_hi = K_top

        # Core slice C_0 = [max(U, K_0), K_top] at n = 6
        C0_a = max(U_f, K_k)
        C0 = (C0_a, K_top)
        RK_c0 = outer_RK_for_disk(C0, Kref_f, rho_k)
        MF_c0 = choose_M3(RF, RK_c0, d_core)
        MG_c0 = choose_M3(RG, RK_c0, d_core)
        B_core = 128
        ctx = mp.get_context("fork")
        if jobs > 1:
            with ctx.Pool(processes=jobs) as pool:
                Fc0, t3fx, t3fz = build_base_map3d(5, 8, Kref_f, C0, lam0, dF, RF, RK_c0, MF_c0, B_core, d_core + 4, pool)
                Gc0, t3gx, t3gz = build_base_map3d(8, 13, Kref_f, C0, lam0, dG, RG, RK_c0, MG_c0, B_core, d_core + 4, pool)
        else:
            Fc0, t3fx, t3fz = build_base_map3d(5, 8, Kref_f, C0, lam0, dF, RF, RK_c0, MF_c0, B_core, d_core + 4)
            Gc0, t3gx, t3gz = build_base_map3d(8, 13, Kref_f, C0, lam0, dG, RG, RK_c0, MG_c0, B_core, d_core + 4)
        with flint.ctx.workprec(128):
            eFc0 = ((cheb_trunc_err_3d(HF[0], RF[0], RF[1], RK_c0, *MF_c0) + t3fx).abs_upper(),
                    (cheb_trunc_err_3d(HF[1], RF[0], RF[1], RK_c0, *MF_c0) + t3fz).abs_upper())
            eGc0 = ((cheb_trunc_err_3d(HG[0], RG[0], RG[1], RK_c0, *MG_c0) + t3gx).abs_upper(),
                    (cheb_trunc_err_3d(HG[1], RG[0], RG[1], RK_c0, *MG_c0) + t3gz).abs_upper())
        serFc0, _, e0Fc0, e1Fc0 = serialize_map3d_for_cover(Fc0, eFc0, HF, RF)
        serGc0, _, e0Gc0, e1Gc0 = serialize_map3d_for_cover(Gc0, eGc0, HG, RG)
        # Split core into Z in [-Z_out, 0] and [0, Z_out] for 2-core parallelism (exact partition!)
        c0_jobs = [
            (cover_bin, "renorm", make_renorm_payload(x_cut, serFc0, serGc0,
             [(m1_me, p1_me, nZ_out_me, zero_me, 400, 60, max_leaves_renorm)], keep_t), 1, "max_L"),
            (cover_bin, "renorm", make_renorm_payload(x_cut, serFc0, serGc0,
             [(m1_me, p1_me, zero_me, Z_out_me, 400, 60, max_leaves_renorm)], keep_t), 1, "max_L"),
        ]
        c0_outs = run_cover_jobs(c0_jobs, jobs)
        c0_lv = c0_outs[0][0][0][0] + c0_outs[1][0][0][0]
        c0_st = c0_outs[0][0][0][1] + c0_outs[1][0][0][1]
        c0_mL = max(c0_outs[0][0][0][2], c0_outs[1][0][0][2])
        c0_md = max(c0_outs[0][0][0][3], c0_outs[1][0][0][3])
        c0_mm = min(c0_outs[0][0][0][4], c0_outs[1][0][0][4])
        require(C0[1] == K_uncovered_hi, "C_0 right endpoint mismatch")
        K_uncovered_hi = C0[0]
        tb2 = time.monotonic_ns()
        print(
            f"[n= 6] base torus ({fmt_dt(tb0, tb1)}s): "
            f"HF=({fmt_ub(HF[0])},{fmt_ub(HF[1])})[{nlF},d{mdF}] "
            f"HG=({fmt_ub(HG[0])},{fmt_ub(HG[1])})[{nlG},d{mdG}]",
            flush=True,
        )
        print(
            f"[n= 6] C_0 core ({fmt_dt(tb1, tb2)}s): RK={RK_c0} MK={MF_c0[2]} "
            f"e0<={fmt_ub_frac(max(e0Fc0, e0Gc0))} e1<={fmt_ub_frac(max(e1Fc0, e1Gc0))} "
            f"leaves={c0_lv} steps={c0_st} max_L={c0_mL} max_d={c0_md} "
            f"min_margin>={fmt_lb_frac(c0_mm)}",
            flush=True,
        )
        if dump_tight:
            for side, (_, tl) in zip(("lo", "hi"), c0_outs):
                for tr in tl[0]:
                    print(f"  TIGHT C_0-{side} {tr}", flush=True)

        tot_r_leaves = c0_lv
        tot_r_steps = c0_st

        if K_uncovered_hi == U_f:
            print(
                f"[summary] macro_leaves={tot_m_leaves} macro_steps={tot_m_steps} "
                f"renorm_leaves={tot_r_leaves} renorm_steps={tot_r_steps} "
                f"K_covered=[{U_f.numerator}/{U_f.denominator}, 2] (plus [2, inf) analytic)",
                flush=True,
            )
            print(f"Total elapsed: {fmt_dt(t_start, time.monotonic_ns())}s", flush=True)
            return

        def choose_B(d_f):
            # Keep >= 48 extra bits (~14 decimal digits) beyond 10^{-d_f}
            if d_f <= 24:
                return 128
            if d_f <= 34:
                return 160
            if d_f <= 44:
                return 192
            if d_f <= 52:
                return 224
            return 256

        def cover_annulus(n_val, k_val, Fm3, Gm3, epsF, epsG, HF_c, HG_c, RF_c, RG_c, S_k, Bk, Wk_c):
            # Verify exact gluing: [-Z_in, Z_in] subset B_k(0, [-Z_out, Z_out]; K) for all K in [U, K_k]
            lam_f, mu_f, s0_b, s1_b, s2_b, _ = Bk
            require(lam_f != 0 and mu_f != 0 and lam_f * mu_f > 0, f"B_{k_val}: bad lam/mu")
            tau_a = (U_f - Kref_f) / Wk_c
            tau_b = (S_k[1] - Kref_f) / Wk_c
            tau_max = max(abs(tau_a), abs(tau_b))
            s_max = abs(s0_b) + abs(s1_b) * tau_max + abs(s2_b) * tau_max * tau_max
            require(Z_in + s_max <= abs(mu_f) * Z_out,
                    f"B_{k_val} gluing failed: Z_in+s_max={fmt_frac_approx(Z_in+s_max,5)} > |mu|*Z_out={fmt_frac_approx(abs(mu_f)*Z_out,5)}")
            # Exact t_lo covering [U_f, S_k[1]] inside S_k
            Km = (S_k[0] + S_k[1]) / 2
            Kh = (S_k[1] - S_k[0]) / 2
            require(S_k[0] <= U_f < S_k[1], f"S_{k_val}: U not in S_k")
            t_u = (U_f - Km) / Kh
            t_lo_me = frac_to_me_floor(t_u)
            if me_to_frac(t_lo_me) < -1:
                t_lo_me = m1_me
            require(Fraction(-1) <= me_to_frac(t_lo_me) <= t_u, "annulus t_lo gap")
            require(Km + Kh * me_to_frac(t_lo_me) <= U_f, "annulus K(t_lo) > U")

            ta0 = time.monotonic_ns()
            serF, shF, e0F, e1F = serialize_map3d_for_cover(Fm3, epsF, HF_c, RF_c)
            serG, shG, e0G, e1G = serialize_map3d_for_cover(Gm3, epsG, HG_c, RG_c)
            ajobs = [
                (cover_bin, "renorm", make_renorm_payload(x_cut, serF, serG,
                 [(t_lo_me, p1_me, nZ_out_me, nZ_in_me, 400, 60, max_leaves_renorm)], keep_t), 1, "max_L"),
                (cover_bin, "renorm", make_renorm_payload(x_cut, serF, serG,
                 [(t_lo_me, p1_me, Z_in_me, Z_out_me, 400, 60, max_leaves_renorm)], keep_t), 1, "max_L"),
            ]
            outs = run_cover_jobs(ajobs, jobs)
            ta1 = time.monotonic_ns()
            lv = outs[0][0][0][0] + outs[1][0][0][0]
            stp = outs[0][0][0][1] + outs[1][0][0][1]
            mL = max(outs[0][0][0][2], outs[1][0][0][2])
            md = max(outs[0][0][0][3], outs[1][0][0][3])
            mm = min(outs[0][0][0][4], outs[1][0][0][4])
            print(
                f"[n={n_val:2d}] A_{k_val} ann  ({fmt_dt(ta0, ta1)}s): "
                f"s_max<={fmt_ub_frac(s_max, 3)} sh=({shF},{shG}) "
                f"e0<={fmt_ub_frac(max(e0F, e0G))} e1<={fmt_ub_frac(max(e1F, e1G))} "
                f"leaves={lv} steps={stp} max_L={mL} max_d={md} "
                f"min_margin>={fmt_lb_frac(mm)}",
                flush=True,
            )
            if dump_tight:
                for side, (_, tl) in zip(("lo", "hi"), outs):
                    for tr in tl[0]:
                        print(f"  TIGHT A_{k_val}-{side} {tr}", flush=True)
            return lv, stp

        # Build surviving slice S_0
        d_k = Fraction(d0)
        B_k = choose_B(d_k)
        S_k = (min(U_f, Kref_f), K_k)
        RK_k = outer_RK_for_disk(S_k, Kref_f, rho_k)
        MF3 = choose_M3(RF, RK_k, d_k)
        MG3 = choose_M3(RG, RK_k, d_k)
        ts0 = time.monotonic_ns()
        if jobs > 1:
            with ctx.Pool(processes=jobs) as pool:
                Fm3, t3fx, t3fz = build_base_map3d(5, 8, Kref_f, S_k, lam0, dF, RF, RK_k, MF3, B_k, d_k + 4, pool)
                Gm3, t3gx, t3gz = build_base_map3d(8, 13, Kref_f, S_k, lam0, dG, RG, RK_k, MG3, B_k, d_k + 4, pool)
        else:
            Fm3, t3fx, t3fz = build_base_map3d(5, 8, Kref_f, S_k, lam0, dF, RF, RK_k, MF3, B_k, d_k + 4)
            Gm3, t3gx, t3gz = build_base_map3d(8, 13, Kref_f, S_k, lam0, dG, RG, RK_k, MG3, B_k, d_k + 4)
        with flint.ctx.workprec(128):
            epsF = ((cheb_trunc_err_3d(HF[0], RF[0], RF[1], RK_k, *MF3) + t3fx).abs_upper(),
                    (cheb_trunc_err_3d(HF[1], RF[0], RF[1], RK_k, *MF3) + t3fz).abs_upper())
            epsG = ((cheb_trunc_err_3d(HG[0], RG[0], RG[1], RK_k, *MG3) + t3gx).abs_upper(),
                    (cheb_trunc_err_3d(HG[1], RG[0], RG[1], RK_k, *MG3) + t3gz).abs_upper())
        ts1 = time.monotonic_ns()
        print(
            f"[n= 6] S_0 ({fmt_dt(ts0, ts1)}s): B={B_k} RK={RK_k} MF={MF3} MG={MG3} "
            f"epsF=({fmt_ub(epsF[0])},{fmt_ub(epsF[1])}) epsG=({fmt_ub(epsG[0])},{fmt_ub(epsG[1])})",
            flush=True,
        )

        # -------------------------------------------------------------------
        # Stage 2: Iterated 3D K-dependent R^3 steps k = 0, ..., S - 1
        # -------------------------------------------------------------------
        n = 6
        for k in range(S):
            Bk, res4_lo, res4_hi = choose_Bk_3d_heuristic(Fm3, Gm3, Kref_f, W_k)
            print(
                f"       B_{k}: res4~[{fmt_frac_approx(res4_lo,4)},{fmt_frac_approx(res4_hi,4)}] "
                f"lam={Bk[0]} mu={Bk[1]} s0={Bk[2]} s1={Bk[3]} s2={Bk[4]} q={Bk[5]}",
                flush=True,
            )
            # Exclude annulus on [U, K_k] at level n_k (and verify B_k gluing)
            alv, ast = cover_annulus(n, k, Fm3, Gm3, epsF, epsG, HF, HG, RF, RG, S_k, Bk, W_k)
            tot_r_leaves += alv
            tot_r_steps += ast

            is_last = (k == S - 1)
            W_new = W_k / gamma
            rho_new = rho_k / gamma
            K_new = Kref_f + W_new
            K_split = U_f if is_last else K_new
            require(U_f <= K_split < K_k, f"step {k}: bad K_split")
            if is_last:
                RF_new, RG_new = (Fraction(5, 2), Fraction(4, 1)), (Fraction(7, 4), Fraction(4, 1))
            elif k == S - 2:
                RF_new, RG_new = (Fraction(29, 10), Fraction(5, 1)), (Fraction(39, 20), Fraction(5, 1))
            elif k == S - 3:
                RF_new, RG_new = (Fraction(16, 5), Fraction(6, 1)), (Fraction(17, 8), Fraction(6, 1))
            else:
                RF_new, RG_new = (Fraction(17, 5), Fraction(7, 1)), (Fraction(9, 4), Fraction(7, 1))

            # 2a. 3D outer-torus check on B(Kref, rho_new)
            to0 = time.monotonic_ns()
            rK = inner_rK_for_disk(S_k, Kref_f, rho_new, RK_k)
            rxF = make_inner_radii(RF[0], 10, Fraction(82, 100))
            rzF = make_inner_radii(RF[1], 10, Fraction(72, 100))
            rxG = make_inner_radii(RG[0], 14, Fraction(88, 100))
            rzG = make_inner_radii(RG[1], 10, Fraction(74, 100))
            mxF0 = min(Fm3.Mx, 56); mzF0 = min(Fm3.Mz, 28); mkF0 = min(Fm3.MK, 18)
            mxG0 = min(Gm3.Mx, 80); mzG0 = min(Gm3.Mz, 34); mkG0 = min(Gm3.MK, 18)
            oprec = 112
            modF = OuterChebModel3D(Fm3, epsF[0], epsF[1], HF[0], HF[1],
                                    RF[0], RF[1], RK_k, rxF, rzF, rK, mxF0, mzF0, mkF0, prec=oprec)
            modG = OuterChebModel3D(Gm3, epsG[0], epsG[1], HG[0], HG[1],
                                    RG[0], RG[1], RK_k, rxG, rzG, rK, mxG0, mzG0, mkG0, prec=oprec)
            _FORK_STATE.clear()
            _FORK_STATE.update({
                "modF": modF, "modG": modG, "I_old": S_k, "Kref_f": Kref_f,
                "rho_new_f": rho_new, "Wk_f": W_k, "Bk": Bk, "prec": oprec,
            })
            # Put the two heaviest GFGFG strips first for 2-core load balance.
            # Disjoint exact partitions of [0, 32): GFG = [0,16) U [16,32);
            # GFGFG = [16,20) U [20,24) U [24,32) U [0,16).
            torus_tasks = [
                ("GFGFG", dG, RG_new[0], RG_new[1], 32, 32, 16, 20, 40, 300),
                ("GFGFG", dG, RG_new[0], RG_new[1], 32, 32, 20, 24, 40, 300),
                ("GFGFG", dG, RG_new[0], RG_new[1], 32, 32, 24, 32, 40, 300),
                ("GFGFG", dG, RG_new[0], RG_new[1], 32, 32, 0, 16, 40, 300),
                ("GFG", dF, RF_new[0], RF_new[1], 32, 32, 0, 16, 40, 250),
                ("GFG", dF, RF_new[0], RF_new[1], 32, 32, 16, 32, 40, 250),
            ]
            require(sorted((t[6], t[7]) for t in torus_tasks[:4]) == [(0, 16), (16, 20), (20, 24), (24, 32)],
                    "GFGFG torus strip partition mismatch")
            require(sorted((t[6], t[7]) for t in torus_tasks[4:]) == [(0, 16), (16, 32)],
                    "GFG torus strip partition mismatch")
            try:
                if jobs > 1:
                    with ctx.Pool(processes=jobs) as pool:
                        tres = pool.map(_worker_torus_3d, torus_tasks, chunksize=1)
                else:
                    tres = [_worker_torus_3d(t) for t in torus_tasks]
            finally:
                _FORK_STATE.clear()
            g_res = tres[:4]
            f_res = tres[4:]
            require(sum((r[4] for r in f_res), Fraction(0)) == Fraction(4),
                    "GFG 3D torus volume != 4")
            require(sum((r[4] for r in g_res), Fraction(0)) == Fraction(4),
                    "GFGFG 3D torus volume != 4")
            with flint.ctx.workprec(128):
                def _agg_h(rs):
                    hx = hz = arb(0)
                    for r in rs:
                        hx = hx.max(_me_raw_to_arb(r[0]))
                        hz = hz.max(_me_raw_to_arb(r[1]))
                    return hx.abs_upper(), hz.abs_upper()
                HF_new = _agg_h(f_res)
                HG_new = _agg_h(g_res)
            nlF = sum(r[2] for r in f_res); mdF = max(r[3] for r in f_res)
            nlG = sum(r[2] for r in g_res); mdG = max(r[3] for r in g_res)
            to1 = time.monotonic_ns()

            # 2b. Real-box Term 1 uniformly over D x S_k
            rmF = RealChebModel3D(Fm3, 28, 14, prec=96)
            rmG = RealChebModel3D(Gm3, 36, 14, prec=96)
            t1fx, t1fz, rnlF = certify_real_term1_3d(
                "GFG", rmF, rmG, epsF, epsG, dF, S_k, Kref_f, W_k, Bk, nx0=64, nz0=16, prec=96)
            t1gx, t1gz, rnlG = certify_real_term1_3d(
                "GFGFG", rmF, rmG, epsF, epsG, dG, S_k, Kref_f, W_k, Bk, nx0=64, nz0=16, prec=96)
            tr1 = time.monotonic_ns()

            n_new = n + 3
            print(
                f"[n={n_new:2d}] torus ({fmt_dt(to0, to1)}s) + t1 ({fmt_dt(to1, tr1)}s): "
                f"RF=({RF_new[0]},{RF_new[1]}) RG=({RG_new[0]},{RG_new[1]}) rK={rK} "
                f"HF=({fmt_ub(HF_new[0])},{fmt_ub(HF_new[1])})[{nlF},d{mdF}] "
                f"HG=({fmt_ub(HG_new[0])},{fmt_ub(HG_new[1])})[{nlG},d{mdG}] "
                f"rl=({rnlF},{rnlG}) t1G=({fmt_ub(t1gx)},{fmt_ub(t1gz)})",
                flush=True,
            )

            # 2c. Core slice C_{k+1} = [K_split, K_k] at low degree d_core, exclude full core!
            tcr0 = time.monotonic_ns()
            C_new = (K_split, K_k)
            require(S_k[0] <= C_new[0] < C_new[1] <= S_k[1], "C_new not in S_k")
            RK_c = outer_RK_for_disk(C_new, Kref_f, rho_new)
            MF_c = choose_M3(RF_new, RK_c, d_core)
            MG_c = choose_M3(RG_new, RK_c, d_core)
            MK_c = max(MF_c[2], MG_c[2])
            # Truncate input slice to d_core + 7 digits (dropped tail added to slice_err).
            capF_c = (ceil_log_ratio(d_core + 7, RF[0]), ceil_log_ratio(d_core + 7, RF[1]))
            capG_c = (ceil_log_ratio(d_core + 7, RG[0]), ceil_log_ratio(d_core + 7, RG[1]))
            (Fc, t3fx, t3fz), (Gc, t3gx, t3gz) = step_r3_3d(
                Fm3, Gm3, C_new, Kref_f, W_k, Bk, dF, dG, RF_new, RG_new, RK_c,
                (MF_c[0], MF_c[1]), (MG_c[0], MG_c[1]), MK_c, B_core, d_core + 4,
                capF=capF_c, capG=capG_c, jobs=jobs,
            )
            with flint.ctx.workprec(128):
                eFc = ((t1fx + cheb_trunc_err_3d(HF_new[0], RF_new[0], RF_new[1], RK_c, MF_c[0], MF_c[1], MK_c) + t3fx).abs_upper(),
                       (t1fz + cheb_trunc_err_3d(HF_new[1], RF_new[0], RF_new[1], RK_c, MF_c[0], MF_c[1], MK_c) + t3fz).abs_upper())
                eGc = ((t1gx + cheb_trunc_err_3d(HG_new[0], RG_new[0], RG_new[1], RK_c, MG_c[0], MG_c[1], MK_c) + t3gx).abs_upper(),
                       (t1gz + cheb_trunc_err_3d(HG_new[1], RG_new[0], RG_new[1], RK_c, MG_c[0], MG_c[1], MK_c) + t3gz).abs_upper())
            serFc, _, e0Fc, e1Fc = serialize_map3d_for_cover(Fc, eFc, HF_new, RF_new)
            serGc, _, e0Gc, e1Gc = serialize_map3d_for_cover(Gc, eGc, HG_new, RG_new)
            cjobs = [
                (cover_bin, "renorm", make_renorm_payload(x_cut, serFc, serGc,
                 [(m1_me, p1_me, nZ_out_me, zero_me, 400, 60, max_leaves_renorm)], keep_t), 1, "max_L"),
                (cover_bin, "renorm", make_renorm_payload(x_cut, serFc, serGc,
                 [(m1_me, p1_me, zero_me, Z_out_me, 400, 60, max_leaves_renorm)], keep_t), 1, "max_L"),
            ]
            couts = run_cover_jobs(cjobs, jobs)
            clv = couts[0][0][0][0] + couts[1][0][0][0]
            cst = couts[0][0][0][1] + couts[1][0][0][1]
            cmL = max(couts[0][0][0][2], couts[1][0][0][2])
            cmd = max(couts[0][0][0][3], couts[1][0][0][3])
            cmm = min(couts[0][0][0][4], couts[1][0][0][4])
            require(C_new[1] == K_uncovered_hi, f"C_{k+1} right endpoint mismatch")
            K_uncovered_hi = C_new[0]
            tot_r_leaves += clv
            tot_r_steps += cst
            tcr1 = time.monotonic_ns()
            print(
                f"[n={n_new:2d}] C_{k+1} core ({fmt_dt(tcr0, tcr1)}s): RK={RK_c} MK={MK_c} "
                f"e0<={fmt_ub_frac(max(e0Fc, e0Gc))} e1<={fmt_ub_frac(max(e1Fc, e1Gc))} "
                f"leaves={clv} steps={cst} max_L={cmL} max_d={cmd} "
                f"min_margin>={fmt_lb_frac(cmm)}",
                flush=True,
            )
            if dump_tight:
                for side, (_, tl) in zip(("lo", "hi"), couts):
                    for tr in tl[0]:
                        print(f"  TIGHT C_{k+1}-{side} {tr}", flush=True)

            if is_last:
                n = n_new
                break

            # 2d. Surviving slice S_{k+1} = [min(U, Kref), K_new]
            tsv0 = time.monotonic_ns()
            S_new = (min(U_f, Kref_f), K_new)
            require(S_k[0] <= S_new[0] < S_new[1] <= S_k[1], "S_new not in S_k")
            st1fx, st1fz, st1gx, st1gz, _, _ = certify_real_term1_split(
                Fm3, Gm3, epsF, epsG, dF, dG, S_new, Kref_f, W_k, Bk,
                nt=4, nx0=96, nz0=24, jobs=jobs,
            )
            RK_new = outer_RK_for_disk(S_new, Kref_f, rho_new)
            d_new = max(Fraction(22), Fraction(d0) - Fraction(23, 10) * (k + 1))
            B_new = choose_B(d_new)
            MF_n = choose_M3(RF_new, RK_new, d_new)
            MG_n = choose_M3(RG_new, RK_new, d_new)
            MK_n = max(MF_n[2], MG_n[2])
            (Fm_n, t3fx, t3fz), (Gm_n, t3gx, t3gz) = step_r3_3d(
                Fm3, Gm3, S_new, Kref_f, W_k, Bk, dF, dG, RF_new, RG_new, RK_new,
                (MF_n[0], MF_n[1]), (MG_n[0], MG_n[1]), MK_n, B_new, d_new + 4,
                jobs=jobs,
            )
            with flint.ctx.workprec(128):
                epsF_n = ((st1fx + cheb_trunc_err_3d(HF_new[0], RF_new[0], RF_new[1], RK_new, MF_n[0], MF_n[1], MK_n) + t3fx).abs_upper(),
                          (st1fz + cheb_trunc_err_3d(HF_new[1], RF_new[0], RF_new[1], RK_new, MF_n[0], MF_n[1], MK_n) + t3fz).abs_upper())
                epsG_n = ((st1gx + cheb_trunc_err_3d(HG_new[0], RG_new[0], RG_new[1], RK_new, MG_n[0], MG_n[1], MK_n) + t3gx).abs_upper(),
                          (st1gz + cheb_trunc_err_3d(HG_new[1], RG_new[0], RG_new[1], RK_new, MG_n[0], MG_n[1], MK_n) + t3gz).abs_upper())
            require(all(v.is_finite() for v in epsF_n + epsG_n), "non-finite eps")
            tsv1 = time.monotonic_ns()
            print(
                f"[n={n_new:2d}] S_{k+1} ({fmt_dt(tsv0, tsv1)}s): B={B_new} RK={RK_new} "
                f"MF=({MF_n[0]},{MF_n[1]},{MK_n}) MG=({MG_n[0]},{MG_n[1]},{MK_n}) "
                f"epsF=({fmt_ub(epsF_n[0])},{fmt_ub(epsF_n[1])}) "
                f"epsG=({fmt_ub(epsG_n[0])},{fmt_ub(epsG_n[1])})",
                flush=True,
            )
            Fm3, Gm3 = Fm_n, Gm_n
            epsF, epsG = epsF_n, epsG_n
            HF, HG = HF_new, HG_new
            RF, RG = RF_new, RG_new
            S_k, RK_k = S_new, RK_new
            W_k, rho_k, K_k = W_new, rho_new, K_new
            n = n_new

        require(K_uncovered_hi == U_f,
                f"Incomplete K coverage: K_uncovered_hi={K_uncovered_hi} != U={U_f}")
        print(
            f"[summary] macro_leaves={tot_m_leaves} macro_steps={tot_m_steps} "
            f"renorm_leaves={tot_r_leaves} renorm_steps={tot_r_steps} "
            f"K_covered=[{U_f.numerator}/{U_f.denominator}, 2] (plus [2, inf) analytic)",
            flush=True,
        )
        print(f"Total elapsed: {fmt_dt(t_start, time.monotonic_ns())}s", flush=True)


def main():
    ap = argparse.ArgumentParser(description="Rigorous verifier for PC-90617 upper bound on K*.")
    ap.add_argument("--U", default="1943271/2000000",
                    help="Exact rational U (default 1943271/2000000 = 0.9716355)")
    ap.add_argument("--target", default="971636/1000000",
                    help="Exact rational upper target to check U <= target (default 971636/1000000)")
    ap.add_argument("--max-steps", type=int, default=10,
                    help="Maximum number of R^3 steps from n0=6 (default 10)")
    ap.add_argument("--d0", type=int, default=40,
                    help="Initial target Chebyshev precision in decimal digits (default 40)")
    ap.add_argument("--jobs", type=int, default=2, choices=(1, 2),
                    help="Worker processes (1 or 2)")
    ap.add_argument("--max-leaves", type=int, default=500000,
                    help="Per-task leaf cap for renormalized cover (default 500000)")
    ap.add_argument("--dump-tight", action="store_true",
                    help="Print 4 tightest leaf boxes per cover task for external audit")
    args = ap.parse_args()
    try:
        U_f = Fraction(args.U)
        target_f = Fraction(args.target)
        require(args.max_leaves >= 1, "max_leaves must be >= 1")
        run_verification(U_f, target_f, args.max_steps, args.d0,
                         jobs=args.jobs, dump_tight=args.dump_tight,
                         max_leaves_renorm=args.max_leaves)
    except Exception as exc:
        print(f"FAILED: {type(exc).__name__}: {exc}", flush=True)
        print("NOT VERIFIED", flush=True)
        sys.exit(1)
    print("VERIFIED", flush=True)


if __name__ == "__main__":
    main()
