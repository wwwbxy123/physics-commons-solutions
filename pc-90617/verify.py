#!/usr/bin/env python3
"""Rigorous computer-assisted proof verifier for PC-090617 (lower bound on K_gold).

Certifies that for an explicit rational parameter L (default 4858177/5000000 = 0.9716354), the Chirikov standard map
    T_L(x, y) = (x + y', y'),   y' = y - (L / (2*pi)) * sin(2*pi*x)
on (R/Z) x R admits a real-analytic rotational invariant circle of golden
rotation number omega = (sqrt(5) - 1) / 2.

Dependencies: Python 3 standard library and python-flint (arb, acb, fmpz_mat).
All certified inequalities use exact integer/rational arithmetic or python-flint
rigorous ball arithmetic (arb/acb). No IEEE-754 float arithmetic, no numpy, and
no assert statements are used anywhere in this file.
"""

import argparse
from fractions import Fraction
import multiprocessing as mp
import sys
import time

import flint
from flint import acb, acb_mat, arb, arb_mat, fmpz_mat


class VerificationError(RuntimeError):
    """Raised whenever any certified check fails."""


def require(cond, msg):
    if not cond:
        raise VerificationError(msg)


# ---------------------------------------------------------------------------
# Exact / ball-arithmetic utilities (zero float)
# ---------------------------------------------------------------------------

def frac_to_arb(f):
    return arb(f.numerator) / arb(f.denominator)


def arb_nearest_int(x):
    """Return an exact Python int nearest to the midpoint of a finite arb x."""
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
    """Round midpoint of finite arb x to an exact dyadic Fraction k / 2^bits."""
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
    """Return (c_int, err_arb) with |t - c_int * 2^{-B}| <= err_arb for all t in x.
    Caller must pass invS = arb(2) ** (-B) (exact in arb) at sufficient workprec.
    """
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


def frac_round_fixed(f, B):
    num = f.numerator << B
    den = f.denominator
    if num >= 0:
        return (num + den // 2) // den
    return -(((-num) + den // 2) // den)


def fmt_ub(x, sig=4):
    """Format a nonnegative finite arb upper bound in outward-rounded (ceiling)
    scientific notation with `sig` significant digits, so the printed decimal is
    guaranteed >= x.abs_upper(). Uses exact integer arithmetic only.
    """
    if not x.is_finite():
        return "inf"
    u = x.abs_upper()
    man, exp = u.man_exp()
    man = int(man)
    exp = int(exp)
    if man == 0:
        return "0." + "0" * (sig - 1) + "e+00"
    if abs(exp) > 200000:
        raise VerificationError(f"fmt_ub: exponent out of display range ({exp})")
    # u = man * 2^exp > 0; find integer e10 with 10^e10 <= u < 10^{e10+1}
    # Use exact rational num / den = man * 2^exp.
    if exp >= 0:
        num, den = man << exp, 1
    else:
        num, den = man, 1 << (-exp)
    # Initial estimate of floor(log10(num/den)) using bit_length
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
    # Compute ceil(u * 10^{sig - 1 - e10})
    sh = sig - 1 - e10
    if sh >= 0:
        a = num * (10 ** sh)
        b = den
    else:
        a = num
        b = den * (10 ** (-sh))
    d = (a + b - 1) // b
    if d >= 10 ** sig:
        d = (d + 9) // 10
        e10 += 1
    s = str(d)
    return f"{s[0]}.{s[1:]}e{e10:+03d}"


def fmt_frac_approx(f, sig=5):
    """Signed display string for a Fraction (for logs only; exact via int)."""
    if f == 0:
        return "+0." + "0" * (sig - 1) + "e+00"
    sign = "+" if f > 0 else "-"
    with flint.ctx.workprec(64):
        return sign + fmt_ub(frac_to_arb(abs(f)), sig=sig)


def ceil_log_ratio(num_digits_f, R_f):
    """Return smallest int M >= 1 with R_f^M >= 10^{num_digits_f} (exact/arb)."""
    with flint.ctx.workprec(96):
        val = frac_to_arb(num_digits_f) * arb(10).log() / frac_to_arb(R_f).log()
        m = arb_nearest_int(val.abs_upper()) + 1
        return max(1, m)


def fibonacci_list(n):
    fib = [0, 1]
    while len(fib) <= n:
        fib.append(fib[-1] + fib[-2])
    return fib


def make_dct_mat(M):
    """Return (T, u) where T is M x M arb_mat with
    T[m, j] = (kappa_m / M) * cos(pi * m * (j + 1/2) / M)
    and u[j] = cos(pi * (j + 1/2) / M) (Chebyshev-Gauss nodes).
    """
    nodes = [arb(2 * j + 1) / (2 * M) for j in range(M)]
    u = [t.cos_pi() for t in nodes]
    invM = arb(1) / M
    two_invM = arb(2) / M
    rows = []
    for m in range(M):
        sc = invM if m == 0 else two_invM
        rows.append([sc * (m * t).cos_pi() for t in nodes])
    return arb_mat(rows), u


def cheb_trunc_err_2d(H, Rx_f, Rz_f, Mx, Mz):
    """Rigorous upper bound on sup_{[-1,1]^2} |h - I_{Mx, Mz}(h)| when
    sup_{E_{Rx} x E_{Rz}} |h| <= H (Lemma on 2D Chebyshev-Gauss aliasing)."""
    require(Mx >= 1 and Mz >= 1, "cheb_trunc_err_2d: M < 1")
    require(Rx_f > 1 and Rz_f > 1, "cheb_trunc_err_2d: R <= 1")
    require(H.is_finite() and H >= arb(0), "cheb_trunc_err_2d: invalid H")
    with flint.ctx.workprec(128):
        Rx = frac_to_arb(Rx_f)
        Rz = frac_to_arb(Rz_f)
        sx = (Rx + 1) / (Rx - 1)
        sz = (Rz + 1) / (Rz - 1)
        tx = (Rx ** (1 - Mx)) / (Rx - 1)
        tz = (Rz ** (1 - Mz)) / (Rz - 1)
        return (4 * H * (tx * sz + sx * tz)).abs_upper()


def cheb_deriv_max_on_ellipse(M, r):
    """Return (t0, t1, t2) of length M: rigorous arb upper bounds on
    max_{u in cl(E_r)} |T_m^{(d)}(u)| = T_m^{(d)}(a_r), a_r = (r + 1/r)/2, r >= 1.
    Uses subtraction-free recurrences (Lemma 3.2): T_m(a_r) = (r^m + r^{-m})/2,
    U_k = U_{k-2} + 2 T_k, T_m' = m U_{m-1}, U_k' = U_{k-2}' + 2 T_k', T_m'' = m U_{m-1}'.
    """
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


# ---------------------------------------------------------------------------
# Stage 1: Base pair (F_{n0}, G_{n0}) at n0 = 6
# ---------------------------------------------------------------------------

def iter_G0_arb(x, z, p, q, ck2, ck4):
    """Compute F_0^p G_0^q (x, z) in arb, where F_0(x, z) = (x - 1, z) and
    G_0 = Psi^{-1} o T_K o Psi, Psi(x, z) = (x, z + (K/(4*pi)) sin(2*pi*x)).
    """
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


def certify_base_torus(p, q, K_f, lam0, dom, Rx_f, Rz_f,
                       nx0=32, nz0=32, H_cap_x=20, H_cap_z=80,
                       max_depth=14, prec=64):
    """Rigorous upper bound on |Lambda_0^{-1} F_0^p G_0^q Lambda_0| over
    cl(E_{Rx}) x cl(E_{Rz}) (mapped to dom), by covering the half-torus
    (tx, tz) in [0, 1] x [0, 2] (theta = pi * t) using 1st-order complex affine
    arithmetic with one fresh unit-disk noise symbol per nonlinear remainder.
    """
    require(Rx_f > 1 and Rz_f > 1, "certify_base_torus: R <= 1")
    z0_f, c2_f, c4_f, ax_f, bz_f = lam0
    require(ax_f != 0 and bz_f != 0, "certify_base_torus: degenerate Lambda_0")
    with flint.ctx.workprec(prec):
        K = frac_to_arb(K_f)
        pi = arb.pi()
        pi2 = pi * pi
        ck2 = K / (2 * pi)
        ck4 = K / (4 * pi)
        piK = pi * abs(K)
        half_K = K / 2
        z0, c2, c4, ax, bz = map(frac_to_arb, lam0)
        xa, xb, za, zb = map(frac_to_arb, dom)
        xm, xh = (xa + xb) / 2, (xb - xa) / 2
        zm, zh = (za + zb) / 2, (zb - za) / 2
        Rx = frac_to_arb(Rx_f)
        Rz = frac_to_arb(Rz_f)
        ax_e = (Rx + 1 / Rx) / 2
        bx_e = (Rx - 1 / Rx) / 2
        az_e = (Rz + 1 / Rz) / 2
        bz_e = (Rz - 1 / Rz) / 2
        u_d2 = (pi2 * ax_e / 2).abs_upper()
        v_d2 = (pi2 * az_e / 2).abs_upper()
        cap_x = arb(H_cap_x)
        cap_z = arb(H_cap_z)
        one = arb(1)
        two = arb(2)
        thirty = arb(30)
        czero = acb(0)
        abs_ax = abs(ax)
        abs_bz = abs(bz)
        abs_xh = abs(xh)
        abs_zh = abs(zh)
        abs_2c2 = abs(2 * c2)
        abs_12c4 = abs(12 * c4)

        def eval_box(af, bf, cf, df):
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

            # Invariant: x = x0 + sum a_i e_i, y = y0 + sum b_i e_i, |e_i| <= 1 in C.
            x0 = ax * (xm + xh * u0)
            a_list = [ax * xh * u1, czero, acb((abs_ax * abs_xh * ru0).abs_upper())]
            xc = acb(x0.real.mid(), x0.imag.mid())
            rx = (abs(x0 - xc) + abs(a_list[0]) + abs(a_list[2])).abs_upper()
            if not (rx < one):
                return None
            im_m = (2 * pi * (abs(xc.imag) + rx)).abs_upper()
            if not (im_m < thirty):
                return None
            sc, cc = (2 * xc).sin_cos_pi()
            xc2 = xc * xc
            gc = z0 + c2 * xc2 + c4 * xc2 * xc2 + ck4 * sc
            gp = (2 * c2 + 4 * c4 * xc2) * xc + half_K * cc
            xm_ub = (abs(xc) + rx).abs_upper()
            gpp = (abs_2c2 + abs_12c4 * xm_ub * xm_ub + piK * im_m.cosh()).abs_upper()
            rem_y0 = (gpp * rx * rx / 2 + abs_bz * abs_zh * rv0).abs_upper()
            y0 = gc + gp * (x0 - xc) + bz * (zm + zh * v0)
            b_list = [gp * a_list[0], bz * zh * v1, gp * a_list[2], acb(rem_y0)]
            a_list.append(czero)

            xi = 0
            for _ in range(q):
                if not x0.is_finite():
                    return None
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
                    return None
                im_m = (2 * pi * (abs(xc.imag) + r_tot)).abs_upper()
                if not (im_m < thirty):
                    return None
                sc, cc = (2 * xc).sin_cos_pi()
                kc = -K * cc
                rem = (piK * im_m.cosh() * r_tot * r_tot).abs_upper()
                if not rem.is_finite():
                    return None
                y0 = y0 - ck2 * sc + kc * (x0 - xc)
                x0 = x0 + y0
                for i in range(len(a_list)):
                    bi = b_list[i] + kc * a_list[i]
                    b_list[i] = bi
                    a_list[i] = a_list[i] + bi
                rc = acb(rem)
                b_list.append(rc)
                a_list.append(rc)

            xp0 = x0 + (xi - p)
            if not (xp0.is_finite() and y0.is_finite()):
                return None
            xc = acb(xp0.real.mid(), xp0.imag.mid())
            rad_xp = arb(0)
            for av in a_list:
                rad_xp += abs(av)
            rx = (abs(xp0 - xc) + rad_xp).abs_upper()
            if not (rx < two):
                return None
            im_m = (2 * pi * (abs(xc.imag) + rx)).abs_upper()
            if not (im_m < thirty):
                return None
            sc, cc = (2 * xc).sin_cos_pi()
            xc2 = xc * xc
            gc = z0 + c2 * xc2 + c4 * xc2 * xc2 + ck4 * sc
            gp = (2 * c2 + 4 * c4 * xc2) * xc + half_K * cc
            xm_ub = (abs(xc) + rx).abs_upper()
            gpp = (abs_2c2 + abs_12c4 * xm_ub * xm_ub + piK * im_m.cosh()).abs_upper()
            rem_g = (gpp * rx * rx / 2).abs_upper()
            num0 = y0 - gc - gp * (xp0 - xc)
            s_num = abs(num0) + rem_g
            for av, bv in zip(a_list, b_list):
                s_num += abs(bv - gp * av)
            hx_ub = ((abs(xp0) + rad_xp) / abs_ax).abs_upper()
            hz_ub = (s_num / abs_bz).abs_upper()
            if not (hx_ub.is_finite() and hz_ub.is_finite()):
                return None
            s1 = (abs(b_list[0] - gp * a_list[0]) / abs_bz + abs(a_list[0]) / abs_ax).abs_upper()
            s2 = (abs(b_list[1] - gp * a_list[1]) / abs_bz + abs(a_list[1]) / abs_ax).abs_upper()
            return hx_ub, hz_ub, bool(s1 >= s2)

        require(nx0 >= 1 and nz0 >= 1, "certify_base_torus: bad grid")
        stack = [
            (Fraction(i, nx0), Fraction(i + 1, nx0),
             Fraction(2 * j, nz0), Fraction(2 * (j + 1), nz0), 0)
            for i in range(nx0) for j in range(nz0)
        ]
        mhx = arb(0)
        mhz = arb(0)
        n_leaf = 0
        max_d = 0
        covered = Fraction(0)
        while stack:
            a, b, c, d, dep = stack.pop()
            res = eval_box(a, b, c, d)
            if res is not None and (res[0] < cap_x) and (res[1] < cap_z):
                mhx = mhx.max(res[0])
                mhz = mhz.max(res[1])
                n_leaf += 1
                covered += (b - a) * (d - c)
                if dep > max_d:
                    max_d = dep
            else:
                require(dep < max_depth,
                        f"certify_base_torus (p={p},q={q}) exceeded max_depth={max_depth}")
                split_x = res[2] if res is not None else ((b - a) >= (d - c))
                if split_x:
                    m = (a + b) / 2
                    stack.append((a, m, c, d, dep + 1))
                    stack.append((m, b, c, d, dep + 1))
                else:
                    m = (c + d) / 2
                    stack.append((a, b, c, m, dep + 1))
                    stack.append((a, b, m, d, dep + 1))
        require(covered == Fraction(2), f"certify_base_torus: covered area {covered} != 2")
        require(mhx.is_finite() and mhz.is_finite(), "certify_base_torus: non-finite H")
        return mhx.abs_upper(), mhz.abs_upper(), n_leaf, max_d


# ---------------------------------------------------------------------------
# Exact dyadic 2D Chebyshev map with block-triangular fmpz_mat evaluation
# ---------------------------------------------------------------------------

def _eval_blocks_fixed(blocks, Mx, Mz, B, us, vs):
    """Exact fixed-point evaluation of P(u_0, v_0) for integer lists us, vs
    (with |u|, |v| <= 2^B already verified by caller).
    `blocks` is a list of (n0, n1, m_len, C_blk_rows) or (n0, n1, m_len, fmpz_mat)
    where C_blk has shape (2*(n1-n0)) x m_len and all columns m >= m_len are
    identically zero for n in [n0, n1).
    """
    N = len(us)
    if N == 0:
        return [], []
    S = 1 << B
    Bm1 = B - 1
    u_rows = [[S] * N]
    if Mx >= 2:
        u_rows.append(us)
    for m in range(2, Mx):
        r1 = u_rows[m - 1]
        r2 = u_rows[m - 2]
        u_rows.append([((u * a) >> Bm1) - b for u, a, b in zip(us, r1, r2)])

    wx_rows = [None] * Mz
    wz_rows = [None] * Mz
    for n0, n1, m_len, C_blk in blocks:
        cnt = n1 - n0
        if m_len == 0:
            zrow = [0] * N
            for n in range(n0, n1):
                wx_rows[n] = zrow
                wz_rows[n] = zrow
            continue
        if not isinstance(C_blk, fmpz_mat):
            C_blk = fmpz_mat(C_blk)
        U_blk = fmpz_mat(u_rows[:m_len])
        W = C_blk * U_blk
        we = W.entries()
        for k in range(cnt):
            ox = k * N
            oz = (cnt + k) * N
            wx_rows[n0 + k] = [int(val) >> B for val in we[ox:ox + N]]
            wz_rows[n0 + k] = [int(val) >> B for val in we[oz:oz + N]]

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


def _worker_eval_word(args):
    """Worker for multiprocessing: evaluate a word of ChebMaps on a chunk of
    integer points (xs, zs) with no shared state; returns (xs, zs, stats)."""
    flint.ctx.threads = 1
    word, specF, specG, xs, zs, B = args
    S = 1 << B
    # Convert coefficient blocks to fmpz_mat once per worker call.
    def prep(spec):
        blocks_raw, Mx, Mz, xm_i, ixh_i, zm_i, izh_i = spec
        bm = [(n0, n1, ml, fmpz_mat(rows) if ml > 0 else None)
              for n0, n1, ml, rows in blocks_raw]
        return bm, Mx, Mz, xm_i, ixh_i, zm_i, izh_i
    pF = prep(specF)
    pG = prep(specG)
    stats = []
    for ch in reversed(word):
        blocks_mat, Mx, Mz, xm_i, ixh_i, zm_i, izh_i = pF if ch == 'F' else pG
        us = [((x - xm_i) * ixh_i) >> B for x in xs]
        vs = [((z - zm_i) * izh_i) >> B for z in zs]
        max_u = max(abs(u) for u in us)
        max_v = max(abs(v) for v in vs)
        max_dxm = max(abs(x - xm_i) for x in xs)
        max_dzm = max(abs(z - zm_i) for z in zs)
        stats.append((ch, max_u, max_v, max_dxm, max_dzm))
        if max_u > S or max_v > S:
            return None, None, stats
        xs, zs = _eval_blocks_fixed(blocks_mat, Mx, Mz, B, us, vs)
    return xs, zs, stats


class ChebMap:
    """Exact dyadic 2D Chebyshev polynomial map P = (Px, Pz) on dom.
    p_{m,n} = c_{m,n} * 2^{-B}, c_{m,n} in Z.
    """
    def __init__(self, cx, cz, dom, B, n_blocks=1):
        self.cx = cx
        self.cz = cz
        self.Mx = len(cx)
        self.Mz = len(cx[0])
        self.dom = dom
        self.B = B
        require(self.Mx >= 1 and self.Mz >= 1, "ChebMap: empty")
        xa, xb, za, zb = dom
        require(xb > xa and zb > za, "ChebMap: degenerate dom")
        self.xm_f = (xa + xb) / 2
        self.ixh_f = 2 / (xb - xa)
        self.zm_f = (za + zb) / 2
        self.izh_f = 2 / (zb - za)
        self.xm_i = frac_round_fixed(self.xm_f, B)
        self.ixh_i = frac_round_fixed(self.ixh_f, B)
        self.zm_i = frac_round_fixed(self.zm_f, B)
        self.izh_i = frac_round_fixed(self.izh_f, B)

        # Build horizontal blocks skipping trailing exact-zero columns in m.
        nb = min(n_blocks, self.Mz)
        self.blocks_raw = []
        self.blocks_mat = []
        for b in range(nb):
            n0 = (b * self.Mz) // nb
            n1 = ((b + 1) * self.Mz) // nb
            if n0 == n1:
                continue
            m_len = 0
            for n in range(n0, n1):
                for m in range(self.Mx - 1, m_len - 1, -1):
                    if cx[m][n] != 0 or cz[m][n] != 0:
                        m_len = m + 1
                        break
            rows = []
            if m_len > 0:
                for n in range(n0, n1):
                    rows.append([cx[m][n] for m in range(m_len)])
                for n in range(n0, n1):
                    rows.append([cz[m][n] for m in range(m_len)])
            self.blocks_raw.append((n0, n1, m_len, rows))
            self.blocks_mat.append((n0, n1, m_len, fmpz_mat(rows) if m_len > 0 else None))

        # Exact integer sums for Lipschitz and fixed-point rounding error bounds.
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
                if az:
                    luz += m2 * az
                    lvz += (n * n) * az
                    rz_sum += mm * az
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

    def worker_spec(self):
        return (self.blocks_raw, self.Mx, self.Mz,
                self.xm_i, self.ixh_i, self.zm_i, self.izh_i)

    def propagate_fixed_err(self, dx_err, dz_err, max_u, max_v, max_dxm, max_dzm):
        """Verify all (u_0, v_0) and (u_true, v_true) lie in [-1, 1]^2 and return
        rigorous (dox, doz) upper bounds on |P(x_true, z_true) - out * 2^{-B}|."""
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
            dox = (self.eval_err_x + self.Lu_x * du + self.Lv_x * dv).abs_upper()
            doz = (self.eval_err_z + self.Lu_z * du + self.Lv_z * dv).abs_upper()
            return dox, doz


def arb_mat_to_pruned_fixed(Cx, Cz, B, Rx_f, Rz_f, log10_lim_f):
    """Round arb_mat DCT-II coefficients (Cx, Cz) to exact B-bit dyadic ints,
    zeroing entries with Rx^m * Rz^n > 10^{log10_lim_f}, and return
    (cx, cz, err_x, err_z) where err = sum_{m,n} |C[m,n] - c[m,n]*2^{-B}|_ub.
    """
    Mx, Mz = Cx.nrows(), Cx.ncols()
    # Compute pruning mask (arbitrary mask is sound since dropped |C[m,n]| is added to err.)
    with flint.ctx.workprec(96):
        lrx = frac_to_arb(Rx_f).log()
        lrz = frac_to_arb(Rz_f).log()
        lim = frac_to_arb(log10_lim_f) * arb(10).log()
        keep_n = []
        for m in range(Mx):
            nm = 0
            while nm < Mz and (m * lrx + nm * lrz <= lim):
                nm += 1
            keep_n.append(nm)
    invS = arb(2) ** (-B)
    cx_e = Cx.entries()
    cz_e = Cz.entries()
    cx = []
    cz = []
    ex = arb(0)
    ez = arb(0)
    for m in range(Mx):
        rx = []
        rz = []
        off = m * Mz
        nm = keep_n[m]
        for n in range(Mz):
            vx = cx_e[off + n]
            vz = cz_e[off + n]
            if n < nm:
                cix, eix = arb_to_fixed(vx, B, invS)
                ciz, eiz = arb_to_fixed(vz, B, invS)
            else:
                require(vx.is_finite() and vz.is_finite(), "non-finite DCT coeff")
                cix = 0
                ciz = 0
                eix = abs(vx).abs_upper()
                eiz = abs(vz).abs_upper()
            rx.append(cix)
            rz.append(ciz)
            ex += eix
            ez += eiz
        cx.append(rx)
        cz.append(rz)
    return cx, cz, ex.abs_upper(), ez.abs_upper()


def build_base_pair(n0, K_f, lam0, dF, dG, RF, RG, MF, MG, B, log10_lim_f):
    prec = B + 64
    fib = fibonacci_list(n0 + 2)
    with flint.ctx.workprec(prec):
        K = frac_to_arb(K_f)
        pi = arb.pi()
        ck2 = K / (2 * pi)
        ck4 = K / (4 * pi)
        z0, c2, c4, ax, bz = map(frac_to_arb, lam0)
        out = []
        for (p, q), dom, (Rx_f, Rz_f), (Mx, Mz) in (
            ((fib[n0 - 1], fib[n0]), dF, RF, MF),
            ((fib[n0], fib[n0 + 1]), dG, RG, MG),
        ):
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
                zb0 = z0 + c2 * x2 + c4 * x2 * x2
                for j in range(Mz):
                    Z = zm + zh * uz[j]
                    xp, zp = iter_G0_arb(x, zb0 + bz * Z, p, q, ck2, ck4)
                    xp2 = xp * xp
                    vx.append(xp / ax)
                    vz.append((zp - z0 - c2 * xp2 - c4 * xp2 * xp2) / bz)
            Cx = Tx * arb_mat(Mx, Mz, vx) * Tz.transpose()
            Cz = Tx * arb_mat(Mx, Mz, vz) * Tz.transpose()
            cx, cz, ex, ez = arb_mat_to_pruned_fixed(Cx, Cz, B, Rx_f, Rz_f, log10_lim_f)
            out.append((ChebMap(cx, cz, dom, B), ex, ez))
    return out[0], out[1]


def step_r3_fixed(Fm, Gm, dF_new, dG_new, RF_new, RG_new, MF_new, MG_new,
                  Bk, B, log10_lim_f, pool=None, jobs=1):
    """Evaluate f = B_k^{-1} P_G P_F P_G B_k and g = B_k^{-1} P_G P_F P_G P_F P_G B_k
    at 2D Chebyshev-Gauss nodes, apply 2D DCT-II, round & prune to B-bit dyadic
    ChebMaps, and return ((Fm_new, t3Fx, t3Fz), (Gm_new, t3Gx, t3Gz)).
    Bit-identical for jobs=1 and jobs=2.
    """
    prec = B + 64
    specF = Fm.worker_spec() if (pool is not None and jobs > 1) else None
    specG = Gm.worker_spec() if (pool is not None and jobs > 1) else None
    with flint.ctx.workprec(prec):
        lam, mu, s, q = map(frac_to_arb, Bk)
        ilam = 1 / lam
        imu = 1 / mu
        invS = arb(2) ** (-B)

        def apply_word(word, dom_new, R_new, M_new):
            Mx, Mz = M_new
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
                zb0 = s + q * lx * lx
                for j in range(Mz):
                    Z = zm + zh * uz[j]
                    zi, ezi = arb_to_fixed(zb0 + mu * Z, B, invS)
                    dz0 = dz0.max(ezi)
                    xs.append(lxi)
                    zs.append(zi)

            N = len(xs)
            if pool is not None and jobs > 1 and N >= 256:
                chunks = []
                for c in range(jobs):
                    i0 = (c * N) // jobs
                    i1 = ((c + 1) * N) // jobs
                    chunks.append((word, specF, specG, xs[i0:i1], zs[i0:i1], B))
                results = pool.map(_worker_eval_word, chunks)
                xs = []
                zs = []
                for rx, rz, _ in results:
                    require(rx is not None and rz is not None,
                            f"Fixed-point node left [-1,1]^2 during {word}")
                    xs.extend(rx)
                    zs.extend(rz)
                dx, dz = dx0, dz0
                for step_i in range(len(word)):
                    ch = results[0][2][step_i][0]
                    mu_i = max(r[2][step_i][1] for r in results)
                    mv_i = max(r[2][step_i][2] for r in results)
                    mdx_i = max(r[2][step_i][3] for r in results)
                    mdz_i = max(r[2][step_i][4] for r in results)
                    mp_obj = Fm if ch == 'F' else Gm
                    dx, dz = mp_obj.propagate_fixed_err(dx, dz, mu_i, mv_i, mdx_i, mdz_i)
            else:
                dx, dz = dx0, dz0
                for ch in reversed(word):
                    mp_obj = Fm if ch == 'F' else Gm
                    us = [((x - mp_obj.xm_i) * mp_obj.ixh_i) >> B for x in xs]
                    vs = [((z - mp_obj.zm_i) * mp_obj.izh_i) >> B for z in zs]
                    mu_i = max(abs(u) for u in us)
                    mv_i = max(abs(v) for v in vs)
                    mdx_i = max(abs(x - mp_obj.xm_i) for x in xs)
                    mdz_i = max(abs(z - mp_obj.zm_i) for z in zs)
                    dx, dz = mp_obj.propagate_fixed_err(dx, dz, mu_i, mv_i, mdx_i, mdz_i)
                    xs, zs = _eval_blocks_fixed(mp_obj.blocks_mat, mp_obj.Mx, mp_obj.Mz, B, us, vs)

            bx = arb(0, dx)
            bz_e = arb(0, dz)
            ox = []
            oz = []
            for xi, zi in zip(xs, zs):
                xa_v = arb(xi) * invS + bx
                za_v = arb(zi) * invS + bz_e
                ox.append(xa_v * ilam)
                oz.append((za_v - s - q * xa_v * xa_v) * imu)
            Cx = Tx * arb_mat(Mx, Mz, ox) * Tz.transpose()
            Cz = Tx * arb_mat(Mx, Mz, oz) * Tz.transpose()
            cx, cz, ex, ez = arb_mat_to_pruned_fixed(Cx, Cz, B, R_new[0], R_new[1], log10_lim_f)
            return ChebMap(cx, cz, dom_new, B), ex, ez

        rF = apply_word("GFG", dF_new, RF_new, MF_new)
        rG = apply_word("GFGFG", dG_new, RG_new, MG_new)
    return rF, rG


# ---------------------------------------------------------------------------
# Stage 2a: Rigorous outer-torus H_max check (with affine noise symbols)
# ---------------------------------------------------------------------------

def make_inner_radii(R_f, n_pts=7, max_frac=Fraction(86, 100)):
    """Return sorted list of exact Fraction inner radii in [1, max_frac * R_f]."""
    r_hi = R_f * max_frac
    if r_hi <= Fraction(11, 10):
        r_hi = (Fraction(1) + R_f) / 2
    r_lo = min(Fraction(23, 20), (Fraction(1) + r_hi) / 2)
    # Geometric-like spacing using exact rational rounding to 1/1000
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


class OuterChebModel:
    """Truncation P_0 of an exact dyadic ChebMap plus rigorous table of
    (eta, M_uu, M_uv, M_vv) on inner ellipses cl(E_{rx}) x cl(E_{rz}) inside
    E_{Rx} x E_{Rz}, certifying BOTH |h - P_0| <= eta and |P - P_0| <= eta.
    Uses real arb_mat C0 (2*mz0 x mx0) for fast complex batch evaluation.
    """
    def __init__(self, cmap, eps_x, eps_z, H_x, H_z, Rx_f, Rz_f,
                 rx_list_f, rz_list_f, mx0, mz0, prec=96):
        self.dom = cmap.dom
        self.prec = prec
        Mx, Mz = cmap.Mx, cmap.Mz
        mm = min(Mx, mx0)
        nn = min(Mz, mz0)
        require(mm >= 1 and nn >= 1, "OuterChebModel: empty truncation")
        self.mx0 = mm
        self.mz0 = nn
        with flint.ctx.workprec(max(prec, 128)):
            invS = arb(2) ** (-cmap.B)
            Rx = frac_to_arb(Rx_f)
            Rz = frac_to_arb(Rz_f)
            require(Rx > arb(1) and Rz > arb(1), "OuterChebModel: R <= 1")
            Rx_p = [arb(1)]
            for _ in range(Mx):
                Rx_p.append(Rx_p[-1] * Rx)
            Rz_p = [arb(1)]
            for _ in range(Mz):
                Rz_p.append(Rz_p[-1] * Rz)

            def build_s0(eps, H):
                nmax = []
                for m in range(mm):
                    nm = 0
                    while nm < nn and (eps * Rx_p[m] * Rz_p[nm] <= H):
                        nm += 1
                    nmax.append(nm)
                return nmax

            nmax_x = build_s0(eps_x, H_x)
            nmax_z = build_s0(eps_z, H_z)
            abs_cx = [[(arb(abs(cmap.cx[m][n])) * invS).abs_upper() if cmap.cx[m][n] else None
                       for n in range(Mz)] for m in range(Mx)]
            abs_cz = [[(arb(abs(cmap.cz[m][n])) * invS).abs_upper() if cmap.cz[m][n] else None
                       for n in range(Mz)] for m in range(Mx)]

            self.rx_s = []
            tx_tab = []
            rx_arb = []
            for rf in rx_list_f:
                require(rf >= 1 and rf < Rx_f, f"Invalid inner rx={rf} vs Rx={Rx_f}")
                r = frac_to_arb(rf)
                rx_arb.append(r)
                self.rx_s.append(r + 1 / r)
                tx_tab.append(cheb_deriv_max_on_ellipse(Mx, r))
            self.rz_s = []
            tz_tab = []
            rz_arb = []
            for rf in rz_list_f:
                require(rf >= 1 and rf < Rz_f, f"Invalid inner rz={rf} vs Rz={Rz_f}")
                r = frac_to_arb(rf)
                rz_arb.append(r)
                self.rz_s.append(r + 1 / r)
                tz_tab.append(cheb_deriv_max_on_ellipse(Mz, r))

            def comp_table(abs_c, nmax, eps, H):
                nx, nz = len(rx_arb), len(rz_arb)
                tab = [[None] * nz for _ in range(nx)]
                for iz, rz in enumerate(rz_arb):
                    tz0, tz1, tz2 = tz_tab[iz]
                    qz = rz / Rz
                    require(qz < arb(1), "OuterChebModel: qz >= 1")
                    sz_all = (1 + qz) / (1 - qz)
                    qz_p = [arb(1)]
                    for _ in range(nn + 1):
                        qz_p.append(qz_p[-1] * qz)
                    p0_0 = [arb(0)] * mm
                    p0_1 = [arb(0)] * mm
                    p0_2 = [arb(0)] * mm
                    p_out = [arb(0)] * Mx
                    h_in_z = [arb(0)] * mm
                    h_tail_z = [arb(0)] * mm
                    for m in range(Mx):
                        row = abs_c[m]
                        nm = nmax[m] if m < mm else 0
                        if m < mm:
                            s0 = arb(0); s1 = arb(0); s2 = arb(0); hi = arb(0)
                            for n in range(nm):
                                kn = 1 if n == 0 else 2
                                hi += kn * tz0[n]
                                v = row[n]
                                if v is not None:
                                    s0 += v * tz0[n]
                                    s1 += v * tz1[n]
                                    s2 += v * tz2[n]
                            p0_0[m] = s0; p0_1[m] = s1; p0_2[m] = s2
                            h_in_z[m] = hi
                            h_tail_z[m] = sz_all if nm == 0 else 2 * qz_p[nm] / (1 - qz)
                        so = arb(0)
                        for n in range(nm, Mz):
                            v = row[n]
                            if v is not None:
                                so += v * tz0[n]
                        p_out[m] = so
                    for ix, rx in enumerate(rx_arb):
                        tx0, tx1, tx2 = tx_tab[ix]
                        qx = rx / Rx
                        require(qx < arb(1), "OuterChebModel: qx >= 1")
                        qx_p = arb(1)
                        h_err = arb(0)
                        muu = arb(0); muv = arb(0); mvv = arb(0)
                        for m in range(mm):
                            km = 1 if m == 0 else 2
                            h_err += km * eps * tx0[m] * h_in_z[m] + km * H * qx_p * h_tail_z[m]
                            muu += p0_0[m] * tx2[m]
                            muv += p0_1[m] * tx1[m]
                            mvv += p0_2[m] * tx0[m]
                            qx_p *= qx
                        tail_x = (1 + qx) / (1 - qx) if mm == 0 else 2 * qx_p / (1 - qx)
                        h_err += H * tail_x * sz_all
                        p_err = arb(0)
                        for m in range(Mx):
                            p_err += p_out[m] * tx0[m]
                        eta = h_err.max(p_err).abs_upper()
                        tab[ix][iz] = (eta, muu.abs_upper(), muv.abs_upper(), mvv.abs_upper())
                return tab

            self.tab_x = comp_table(abs_cx, nmax_x, eps_x, H_x)
            self.tab_z = comp_table(abs_cz, nmax_z, eps_z, H_z)
            self.nmax_x = nmax_x
            self.nmax_z = nmax_z

        with flint.ctx.workprec(prec):
            invS = arb(2) ** (-cmap.B)
            rows = []
            for n in range(nn):
                rows.append([arb(cmap.cx[m][n]) * invS if (n < nmax_x[m] and cmap.cx[m][n]) else arb(0)
                             for m in range(mm)])
            for n in range(nn):
                rows.append([arb(cmap.cz[m][n]) * invS if (n < nmax_z[m] and cmap.cz[m][n]) else arb(0)
                             for m in range(mm)])
            self.C0 = arb_mat(rows)
            xa, xb, za, zb = map(frac_to_arb, self.dom)
            self.xm = (xa + xb) / 2
            self.ixh = 2 / (xb - xa)
            self.zm = (za + zb) / 2
            self.izh = 2 / (zb - za)

    def eval_pts_and_grad(self, ucs, vcs):
        """Evaluate P_0, d_u P_0, d_v P_0 at complex points (ucs, vcs) in acb
        using a single real arb_mat multiply C0 * [Re U | Im U | Re Up | Im Up]."""
        M = len(ucs)
        mm, nn = self.mx0, self.mz0
        c_one = acb(1)
        c_zero = acb(0)
        two_u = [2 * u for u in ucs]
        u_rows = [[c_one] * M]
        up_rows = [[c_zero] * M]
        if mm >= 2:
            u_rows.append(ucs)
            up_rows.append([c_one] * M)
        for m in range(2, mm):
            r1, r2 = u_rows[m - 1], u_rows[m - 2]
            p1, p2 = up_rows[m - 1], up_rows[m - 2]
            u_rows.append([tu * a - b for tu, a, b in zip(two_u, r1, r2)])
            up_rows.append([2 * a + tu * pa - pb for tu, a, pa, pb in zip(two_u, r1, p1, p2)])
        mat_rows = []
        for m in range(mm):
            ur = u_rows[m]
            upr = up_rows[m]
            mat_rows.append([z.real for z in ur] + [z.imag for z in ur]
                            + [z.real for z in upr] + [z.imag for z in upr])
        W = self.C0 * arb_mat(mat_rows)
        we = W.entries()

        two_v = [2 * v for v in vcs]
        v_rows = [[c_one] * M]
        vp_rows = [[c_zero] * M]
        if nn >= 2:
            v_rows.append(vcs)
            vp_rows.append([c_one] * M)
        for n in range(2, nn):
            r1, r2 = v_rows[n - 1], v_rows[n - 2]
            p1, p2 = vp_rows[n - 1], vp_rows[n - 2]
            v_rows.append([tv * a - b for tv, a, b in zip(two_v, r1, r2)])
            vp_rows.append([2 * a + tv * pa - pb for tv, a, pa, pb in zip(two_v, r1, p1, p2)])

        px = [c_zero] * M; px_u = [c_zero] * M; px_v = [c_zero] * M
        pz = [c_zero] * M; pz_u = [c_zero] * M; pz_v = [c_zero] * M
        stride = 4 * M
        for n in range(nn):
            vn = v_rows[n]
            vpn = vp_rows[n]
            ox = n * stride
            wx = [acb(a, b) for a, b in zip(we[ox:ox + M], we[ox + M:ox + 2 * M])]
            wxp = [acb(a, b) for a, b in zip(we[ox + 2 * M:ox + 3 * M], we[ox + 3 * M:ox + stride])]
            oz = (nn + n) * stride
            wz = [acb(a, b) for a, b in zip(we[oz:oz + M], we[oz + M:oz + 2 * M])]
            wzp = [acb(a, b) for a, b in zip(we[oz + 2 * M:oz + 3 * M], we[oz + 3 * M:oz + stride])]
            px = [a + w * v for a, w, v in zip(px, wx, vn)]
            px_u = [a + w * v for a, w, v in zip(px_u, wxp, vn)]
            px_v = [a + w * v for a, w, v in zip(px_v, wx, vpn)]
            pz = [a + w * v for a, w, v in zip(pz, wz, vn)]
            pz_u = [a + w * v for a, w, v in zip(pz_u, wzp, vn)]
            pz_v = [a + w * v for a, w, v in zip(pz_v, wz, vpn)]
        return px, px_u, px_v, pz, pz_u, pz_v

    def eval_affine_noise_batch(self, x0s, a_lists, z0s, b_lists):
        """Evaluate BOTH h and P on a batch of affine forms with noise symbols:
        x = x0 + sum_i a_i e_i, z = z0 + sum_i b_i e_i, |e_i| <= 1 in C.
        Appends 2 fresh noise symbols (rem_x, 0) and (0, rem_z) per step.
        """
        with flint.ctx.workprec(self.prec):
            N = len(x0s)
            xm, ixh, zm, izh = self.xm, self.ixh, self.zm, self.izh
            one = acb(1)
            czero = acb(0)
            nx_r = len(self.rx_s)
            nz_r = len(self.rz_s)
            ok_mask = [False] * N
            fail_dir = [True] * N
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
                    s1 = (abs(ul[0]) + abs(vl[0])).abs_upper()
                    s2 = (abs(ul[1]) + abs(vl[1])).abs_upper()
                    fail_dir[k] = bool(s1 >= s2)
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
            px, px_u, px_v, pz, pz_u, pz_v = self.eval_pts_and_grad(ucs, vcs)
            nx0 = []; na_lists = []; nz0 = []; nb_lists = []
            for j in range(M):
                ix, iz = idx_x[j], idx_z[j]
                ru, rv = rus[j], rvs[j]
                ex, mx_uu, mx_uv, mx_vv = self.tab_x[ix][iz]
                ez, mz_uu, mz_uv, mz_vv = self.tab_z[ix][iz]
                rem_x = (ex + (mx_uu * ru * ru + 2 * mx_uv * ru * rv + mx_vv * rv * rv) / 2).abs_upper()
                rem_z = (ez + (mz_uu * ru * ru + 2 * mz_uv * ru * rv + mz_vv * rv * rv) / 2).abs_upper()
                pxu, pxv = px_u[j], px_v[j]
                pzu, pzv = pz_u[j], pz_v[j]
                nx0.append(px[j] + pxu * du0s[j] + pxv * dv0s[j])
                nz0.append(pz[j] + pzu * du0s[j] + pzv * dv0s[j])
                ul, vl = u_ls[j], v_ls[j]
                nal = [pxu * uv + pxv * vv for uv, vv in zip(ul, vl)]
                nbl = [pzu * uv + pzv * vv for uv, vv in zip(ul, vl)]
                nal.append(acb(rem_x)); nbl.append(czero)
                nal.append(czero); nbl.append(acb(rem_z))
                na_lists.append(nal)
                nb_lists.append(nbl)
            return ok_mask, nx0, na_lists, nz0, nb_lists, fail_dir


def _arb_to_me(x):
    u = x.abs_upper()
    m, e = u.man_exp()
    return (int(m), int(e))


def _me_to_arb(me):
    m, e = me
    return arb(m) * (arb(2) ** e)


def _worker_r3_torus(args):
    flint.ctx.threads = 1
    (word, f_pack, g_pack, dom_new, Rx_f, Rz_f, Bk,
     nx0, nz0, i_lo, i_hi, H_cap_x, H_cap_z, max_depth, max_evals, prec) = args
    def unpack(pk):
        cx, cz, dom, B, ex_me, ez_me, hx_me, hz_me, rx_f, rz_f, rxl, rzl, mx0, mz0 = pk
        cm = ChebMap(cx, cz, dom, B, n_blocks=1)
        with flint.ctx.workprec(128):
            return OuterChebModel(cm, _me_to_arb(ex_me), _me_to_arb(ez_me),
                                  _me_to_arb(hx_me), _me_to_arb(hz_me),
                                  rx_f, rz_f, rxl, rzl, mx0, mz0, prec=prec)
    modF = unpack(f_pack)
    modG = unpack(g_pack)
    hx, hz, nl, md, cov = certify_r3_torus(
        word, modF, modG, dom_new, Rx_f, Rz_f, Bk,
        nx0=nx0, nz0=nz0, H_cap_x=H_cap_x, H_cap_z=H_cap_z,
        max_depth=max_depth, max_evals=max_evals, prec=prec,
        i_range=(i_lo, i_hi), return_covered=True)
    return _arb_to_me(hx), _arb_to_me(hz), nl, md, cov


def certify_r3_torus(word, modF, modG, dom_new, Rx_f, Rz_f, Bk,
                     nx0=32, nz0=32, H_cap_x=30, H_cap_z=160,
                     max_depth=10, max_evals=16000, batch_cap=1024, prec=96,
                     i_range=None, return_covered=False):
    """Certify sup |B_k^{-1} o word o B_k| on cl(E_{Rx}) x cl(E_{Rz}) for BOTH
    exact (F_k, G_k) and polynomial (P_F, P_G) simultaneously."""
    require(Rx_f > 1 and Rz_f > 1, "certify_r3_torus: R <= 1")
    require(nx0 >= 1 and nz0 >= 1, "certify_r3_torus: bad grid")
    i_lo, i_hi = (0, nx0) if i_range is None else i_range
    require(0 <= i_lo < i_hi <= nx0, "certify_r3_torus: bad i_range")
    with flint.ctx.workprec(prec):
        pi = arb.pi()
        pi2 = pi * pi
        lam, mu, s, q = map(frac_to_arb, Bk)
        xa, xb, za, zb = map(frac_to_arb, dom_new)
        xm, xh = (xa + xb) / 2, (xb - xa) / 2
        zm, zh = (za + zb) / 2, (zb - za) / 2
        Rx = frac_to_arb(Rx_f)
        Rz = frac_to_arb(Rz_f)
        ax_e = (Rx + 1 / Rx) / 2
        bx_e = (Rx - 1 / Rx) / 2
        az_e = (Rz + 1 / Rz) / 2
        bz_e = (Rz - 1 / Rz) / 2
        u_d2_h = (pi2 * ax_e / 2).abs_upper()
        v_d2_h = (pi2 * az_e / 2).abs_upper()
        cap_x = arb(H_cap_x)
        cap_z = arb(H_cap_z)
        abs_lam = abs(lam)
        abs_mu = abs(mu)
        abs_q = abs(q)
        abs_xh = abs(xh)
        abs_zh = abs(zh)
        czero = acb(0)

        pending = [
            (Fraction(i, nx0), Fraction(i + 1, nx0),
             Fraction(2 * j, nz0), Fraction(2 * (j + 1), nz0), 0)
            for i in range(i_lo, i_hi) for j in range(nz0)
        ]
        max_hx = arb(0)
        max_hz = arb(0)
        n_leaf = 0
        n_eval = 0
        max_d = 0
        covered = Fraction(0)

        def split_box(box, split_x):
            a, b, c, d, dep = box
            require(dep < max_depth,
                    f"certify_r3_torus {word} hit max_depth={max_depth} at "
                    f"[{a},{b}]x[{c},{d}]")
            if split_x:
                m = (a + b) / 2
                return (a, m, c, d, dep + 1), (m, b, c, d, dep + 1)
            m = (c + d) / 2
            return (a, b, c, m, dep + 1), (a, b, m, d, dep + 1)

        while pending:
            batch = pending[:batch_cap]
            pending = pending[batch_cap:]
            n_eval += len(batch)
            require(n_eval <= max_evals,
                    f"certify_r3_torus {word} exceeded max_evals={max_evals}")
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
                a2 = acb((abs_lam * abs_xh * ru0).abs_upper())
                # x = x0 + d, d = a0*e0 + a2*e2; q*(x0+d)^2 = q*x0^2 + 2*q*x0*d + q*d^2
                rd = (abs(a0) + abs(a2)).abs_upper()
                rem_z0 = (abs_q * rd * rd + abs_mu * abs_zh * rv0).abs_upper()
                z0 = s + q * x0 * x0 + mu * (zm + zh * v0)
                tqx = 2 * q * x0
                x0s.append(x0)
                z0s.append(z0)
                a_lists.append([a0, czero, a2, czero])
                b_lists.append([tqx * a0, mu * zh * v1, tqx * a2, acb(rem_z0)])

            active = batch
            for ch in reversed(word):
                if not active:
                    break
                mod = modF if ch == 'F' else modG
                ok_mask, x0s, a_lists, z0s, b_lists, fdir = mod.eval_affine_noise_batch(
                    x0s, a_lists, z0s, b_lists
                )
                nxt = []
                for k, box in enumerate(active):
                    if ok_mask[k]:
                        nxt.append(box)
                    else:
                        # Alternate if box is already very anisotropic
                        a, b, c, d, _ = box
                        sx_flag = fdir[k]
                        if (b - a) * 8 < (d - c):
                            sx_flag = False
                        elif (d - c) * 8 < (b - a):
                            sx_flag = True
                        bl, br = split_box(box, sx_flag)
                        pending.append(bl)
                        pending.append(br)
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
                s_num = abs(z0 - s - q * x0 * x0) + rem_q
                for av, bv in zip(al, bl_v):
                    s_num += abs(bv - tqx * av)
                hx_ub = ((abs(x0) + ra) / abs_lam).abs_upper()
                hz_ub = (s_num / abs_mu).abs_upper()
                if hx_ub.is_finite() and hz_ub.is_finite() and (hx_ub < cap_x) and (hz_ub < cap_z):
                    max_hx = max_hx.max(hx_ub)
                    max_hz = max_hz.max(hz_ub)
                    n_leaf += 1
                    covered += (box[1] - box[0]) * (box[3] - box[2])
                    if box[4] > max_d:
                        max_d = box[4]
                else:
                    s1 = (abs(bl_v[0] - tqx * al[0]) / abs_mu + abs(al[0]) / abs_lam).abs_upper()
                    s2 = (abs(bl_v[1] - tqx * al[1]) / abs_mu + abs(al[1]) / abs_lam).abs_upper()
                    a, b, c, d, _ = box
                    sx_flag = bool(s1 >= s2)
                    if (b - a) * 8 < (d - c):
                        sx_flag = False
                    elif (d - c) * 8 < (b - a):
                        sx_flag = True
                    b1, b2 = split_box(box, sx_flag)
                    pending.append(b1)
                    pending.append(b2)
        expected_cov = Fraction(2 * (i_hi - i_lo), nx0)
        require(covered == expected_cov,
                f"certify_r3_torus {word}: covered {covered} != {expected_cov}")
        require(max_hx.is_finite() and max_hz.is_finite(), "certify_r3_torus: non-finite H")
        if return_covered:
            return max_hx.abs_upper(), max_hz.abs_upper(), n_leaf, max_d, covered
        return max_hx.abs_upper(), max_hz.abs_upper(), n_leaf, max_d


# ---------------------------------------------------------------------------
# Stage 2b: Rigorous real-box Term 1 suffix-Jacobian propagation
# ---------------------------------------------------------------------------

class RealChebModel:
    """Low-degree truncation of ChebMap for rigorous real-box enclosure of
    P(B) and DP(B) on B subset dom."""
    def __init__(self, cmap, mx0=28, mz0=12, prec=96):
        self.dom = cmap.dom
        self.prec = prec
        Mx, Mz = cmap.Mx, cmap.Mz
        mm = min(Mx, mx0)
        nn = min(Mz, mz0)
        require(mm >= 1 and nn >= 1, "RealChebModel: empty truncation")
        self.mx0 = mm
        self.mz0 = nn
        with flint.ctx.workprec(prec):
            invS = arb(2) ** (-cmap.B)
            xa, xb, za, zb = map(frac_to_arb, self.dom)
            self.xa, self.xb, self.za, self.zb = xa, xb, za, zb
            self.xm = (xa + xb) / 2
            self.ixh = 2 / (xb - xa)
            self.zm = (za + zb) / 2
            self.izh = 2 / (zb - za)

            def stats(c):
                t0 = tu = tv = muu = muv = mvv = 0
                for m in range(Mx):
                    m2 = m * m
                    m4 = m2 * (m2 - 1) // 3
                    row = c[m]
                    for n in range(Mz):
                        a = abs(row[n])
                        if not a:
                            continue
                        n2 = n * n
                        if m < mm and n < nn:
                            n4 = n2 * (n2 - 1) // 3
                            muu += a * m4
                            muv += a * m2 * n2
                            mvv += a * n4
                        else:
                            t0 += a
                            tu += a * m2
                            tv += a * n2
                return tuple((arb(v) * invS).abs_upper() for v in (t0, tu, tv, muu, muv, mvv))

            self.sx = stats(cmap.cx)
            self.sz = stats(cmap.cz)
            rows = []
            for n in range(nn):
                rows.append([arb(cmap.cx[m][n]) * invS for m in range(mm)])
            for n in range(nn):
                rows.append([arb(cmap.cz[m][n]) * invS for m in range(mm)])
            self.C0 = arb_mat(rows)

    def eval_box_and_jac_batch(self, xs, zs):
        with flint.ctx.workprec(self.prec):
            N = len(xs)
            ok_mask = [False] * N
            ucs = []; vcs = []; rus = []; rvs = []
            one = arb(1)
            zero = arb(0)
            for k in range(N):
                x, z = xs[k], zs[k]
                if not (x >= self.xa and x <= self.xb and z >= self.za and z <= self.zb):
                    continue
                u = (x - self.xm) * self.ixh
                v = (z - self.zm) * self.izh
                if not (abs(u) <= one and abs(v) <= one):
                    continue
                uc = u.mid()
                vc = v.mid()
                ok_mask[k] = True
                ucs.append(uc)
                vcs.append(vc)
                rus.append((u - uc).abs_upper())
                rvs.append((v - vc).abs_upper())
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


def certify_real_term1(word, rmodF, rmodG, epsF, epsG, dom_new, Bk,
                       nx0=64, nz0=16, max_depth=10, prec=96):
    """Rigorous Term 1 bound:
    sup_{D_new} |B_k^{-1} o Q_word o B_k - B_k^{-1} o P_word o B_k|."""
    with flint.ctx.workprec(prec):
        lam, mu, s, q = map(frac_to_arb, Bk)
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
        max_ex = arb(0)
        max_ez = arb(0)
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
                zs.append(s + q * lx * lx + mu * Z)
            active = batch
            jacs = [[] for _ in range(len(active))]
            for ch in seq:
                if not active:
                    break
                rmod = rmodF if ch == 'F' else rmodG
                ex_c, ez_c = epsF if ch == 'F' else epsG
                ok, yx, yz, j00, j01, j10, j11 = rmod.eval_box_and_jac_batch(xs, zs)
                nxt_act = []; nxt_jacs = []
                bx = arb(0, ex_c)
                bz = arb(0, ez_c)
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
                                f"certify_real_term1 {word} left domain at [{a},{b}]x[{c},{d}]")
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
                f"certify_real_term1 {word}: covered area mismatch")
        require(max_ex.is_finite() and max_ez.is_finite(), "certify_real_term1: non-finite")
        return max_ex.abs_upper(), max_ez.abs_upper(), n_leaf


# ---------------------------------------------------------------------------
# UNTRUSTED HEURISTICS (deterministic, pure int/arb; outputs converted to
# exact dyadic Fractions and rigorously certified by the stages above/below)
# ---------------------------------------------------------------------------

def choose_lambda0_heuristic(n0, K_f):
    """Untrusted heuristic selecting exact dyadic (z0, c2, c4, ax, bz) for
    the initial coordinate change Lambda_0 at n0 = 6."""
    fib = fibonacci_list(16)
    with flint.ctx.workprec(96):
        K = frac_to_arb(K_f)
        pi = arb.pi()
        ck2 = K / (2 * pi)
        ck4 = K / (4 * pi)

        def f_x(m, z):
            xp, _ = iter_G0_arb(arb(0), z, fib[m - 1], fib[m], ck2, ck4)
            return xp.mid()

        # Locate Fibonacci periodic orbits on x = 0 for m = 6..16
        zs = []
        for m in range(6, 17):
            if len(zs) >= 2:
                d = zs[-1] - zs[-2]
                g = zs[-1] - arb("0.326") * d
                w = abs(d) * arb("0.4")
                a, b = (g - w).mid(), (g + w).mid()
            else:
                a, b = arb("0.58"), arb("0.61")
            fa = f_x(m, a)
            fb = f_x(m, b)
            if not (fa * fb <= 0):
                # Narrow local scan around previous orbit (avoid jumping to a distant root)
                if len(zs) >= 2:
                    lo = (zs[-1] - 2 * abs(zs[-1] - zs[-2])).mid()
                    hi = (zs[-1] + 2 * abs(zs[-1] - zs[-2])).mid()
                else:
                    lo, hi = arb("0.56"), arb("0.64")
                ok = False
                pz = lo; pf = f_x(m, pz)
                for i in range(1, 41):
                    cz = (lo + (hi - lo) * i / 40).mid()
                    cf = f_x(m, cz)
                    if pf * cf <= 0:
                        a, b, fa, fb = pz, cz, pf, cf
                        ok = True
                        break
                    pz, pf = cz, cf
                if not ok:
                    break
            for _ in range(52):
                mid = ((a + b) / 2).mid()
                fm = f_x(m, mid)
                if fa * fm <= 0:
                    b, fb = mid, fm
                else:
                    a, fa = mid, fm
            zs.append(((a + b) / 2).mid())
        require(len(zs) >= 3, "choose_lambda0_heuristic: failed to find periodic orbits")
        z0a, z1a, z2a = zs[-3], zs[-2], zs[-1]
        den = z2a - 2 * z1a + z0a
        z0 = (z2a - (z2a - z1a) ** 2 / den).mid() if abs(den) > arb("1e-20") else z2a
        c2 = arb("0.1303089305")
        c4 = arb("0.730683")
        # Twist normalization: F_{n0}(0, 0)_x = -1, d_Z G_{n0, x}(0, 0) = +1
        fx, _ = iter_G0_arb(arb(0), z0, fib[n0 - 1], fib[n0], ck2, ck4)
        ax = (-fx).mid()
        eps = arb("1e-10")
        gxp, _ = iter_G0_arb(arb(0), z0 + eps, fib[n0], fib[n0 + 1], ck2, ck4)
        gxm, _ = iter_G0_arb(arb(0), z0 - eps, fib[n0], fib[n0 + 1], ck2, ck4)
        dxdz = ((gxp - gxm) / (2 * eps)).mid()
        bz = (ax / dxdz).mid()
        return tuple(arb_to_dyadic_frac(v, 48) for v in (z0, c2, c4, ax, bz))


def choose_Bk_heuristic(Fm, Gm):
    """Untrusted deterministic heuristic using 80-bit fixed-point Python ints
    to pick exact dyadic B_k = (lam, mu, s, q) and estimate res4 (used only
    to pick the next step's domain/ellipse schedule)."""
    Bh = 80
    Sh = 1 << Bh
    Bhm1 = Bh - 1

    def make_eval(cm, mx=30, mz=12):
        mx = min(mx, cm.Mx)
        mz = min(mz, cm.Mz)
        sh = cm.B - Bh
        def sc(v):
            if sh >= 0:
                return (v + (1 << (sh - 1))) >> sh if sh > 0 else v
            return v << (-sh)
        cx = [[sc(cm.cx[m][n]) for n in range(mz)] for m in range(mx)]
        cz = [[sc(cm.cz[m][n]) for n in range(mz)] for m in range(mx)]
        xm = frac_round_fixed(cm.xm_f, Bh)
        ixh = frac_round_fixed(cm.ixh_f, Bh)
        zm = frac_round_fixed(cm.zm_f, Bh)
        izh = frac_round_fixed(cm.izh_f, Bh)
        def ev(x, z):
            u = ((x - xm) * ixh) >> Bh
            v = ((z - zm) * izh) >> Bh
            # Clamp to [-2, 2] to avoid runaway in untrusted scan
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
            else:
                if abs((x - fxm) * fixh) < abs((x - gxm) * gixh):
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
            g = zs[-1] - (36 * d) // 100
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
        # Safeguarded secant/bisection (24 steps suffices for 1e-18)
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

    require(len(zs) >= 1, "choose_Bk_heuristic: no m=4 periodic orbit found")
    with flint.ctx.workprec(96):
        invSh = arb(2) ** (-Bh)
        if len(zs) >= 3:
            z0, z1, z2 = (arb(v) * invSh for v in zs[-3:])
            den = z2 - 2 * z1 + z0
            s_a = (z2 - (z2 - z1) ** 2 / den).mid() if abs(den) > arb("1e-20") else z2
            mu1 = ((z2 - z1) / (z1 - z0)).mid() if abs(z1 - z0) > arb("1e-20") else arb("-0.35")
        else:
            s_a = arb(zs[-1]) * invSh
            mu1 = arb("-0.35")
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
        require(abs(dxdz) > arb("1e-10"), "choose_Bk_heuristic: zero twist")
        mu_a = (lam_a / dxdz).mid()
        z4_i = zs[0]
        xp_i, _ = eSeq("GFGFG", eps_i, z4_i)
        xm_i, _ = eSeq("GFGFG", -eps_i, z4_i)
        _, zp_i = eSeq("GFGFG", 0, z4_i + eps_i)
        _, zm_i = eSeq("GFGFG", 0, z4_i - eps_i)
        tr = (arb(xp_i - xm_i + zp_i - zm_i) / arb(2 * eps_i)).mid()
        res4_f = arb_to_dyadic_frac((2 - tr) / 4, 48)
        Bk = tuple(arb_to_dyadic_frac(v, 48) for v in (lam_a, mu_a, s_a, q_a))
    return Bk, res4_f


# ---------------------------------------------------------------------------
# Stage 3: Endgame (exact-symplectic straightening, gluing, 2D KAM)
# ---------------------------------------------------------------------------

def eval_cheb1d_jet(coeffs, t_list, order=1):
    """Evaluate 1D Chebyshev polynomial sum_{k=0}^{D-1} coeffs[k] T_k(t) and
    its derivatives up to `order` (0, 1, or 2) at a list of arb or acb points."""
    D = len(coeffs)
    N = len(t_list)
    is_c = (N > 0 and isinstance(t_list[0], acb))
    zero = acb(0) if is_c else arb(0)
    one = acb(1) if is_c else arb(1)
    v0 = [zero] * N
    v1 = [zero] * N if order >= 1 else None
    v2 = [zero] * N if order >= 2 else None
    if D == 0 or N == 0:
        return (v0,) if order == 0 else ((v0, v1) if order == 1 else (v0, v1, v2))
    c0 = coeffs[0]
    v0 = [c0 * one] * N
    if D == 1:
        return (v0,) if order == 0 else ((v0, v1) if order == 1 else (v0, v1, v2))
    t_prev2 = [one] * N
    t_prev1 = list(t_list)
    c1 = coeffs[1]
    v0 = [a + c1 * t for a, t in zip(v0, t_prev1)]
    if order >= 1:
        p_prev2 = [zero] * N
        p_prev1 = [one] * N
        v1 = [c1 * one] * N
    if order >= 2:
        q_prev2 = [zero] * N
        q_prev1 = [zero] * N
    two_t = [2 * t for t in t_list]
    for k in range(2, D):
        tk = [tt * a - b for tt, a, b in zip(two_t, t_prev1, t_prev2)]
        ck = coeffs[k]
        if ck != 0:
            v0 = [a + ck * t for a, t in zip(v0, tk)]
        if order >= 1:
            pk = [2 * a + tt * pa - pb for tt, a, pa, pb in zip(two_t, t_prev1, p_prev1, p_prev2)]
            if ck != 0:
                v1 = [a + ck * p for a, p in zip(v1, pk)]
        if order >= 2:
            qk = [4 * pa + tt * qa - qb for tt, pa, qa, qb in zip(two_t, p_prev1, q_prev1, q_prev2)]
            if ck != 0:
                v2 = [a + ck * q for a, q in zip(v2, qk)]
            q_prev2, q_prev1 = q_prev1, qk
        if order >= 1:
            p_prev2, p_prev1 = p_prev1, pk
        t_prev2, t_prev1 = t_prev1, tk
    return (v0,) if order == 0 else ((v0, v1) if order == 1 else (v0, v1, v2))


def eval_cheb2d_real_pts_grad(cmap, Xs, Zs, prec):
    """Evaluate exact ChebMap and its (X, Z)-Jacobian at real arb points (for
    the untrusted endgame Gauss-Newton fit)."""
    with flint.ctx.workprec(prec):
        invS = arb(2) ** (-cmap.B)
        xm = frac_to_arb(cmap.xm_f); ixh = frac_to_arb(cmap.ixh_f)
        zm = frac_to_arb(cmap.zm_f); izh = frac_to_arb(cmap.izh_f)
        us = [(x - xm) * ixh for x in Xs]
        vs = [(z - zm) * izh for z in Zs]
        M = len(us)
        Mx, Mz = cmap.Mx, cmap.Mz
        one = arb(1); zero = arb(0)
        two_u = [2 * u for u in us]
        ur = [[one] * M]; upr = [[zero] * M]
        if Mx >= 2:
            ur.append(us); upr.append([one] * M)
        for m in range(2, Mx):
            ur.append([tu * a - b for tu, a, b in zip(two_u, ur[m - 1], ur[m - 2])])
            upr.append([2 * a + tu * pa - pb for tu, a, pa, pb in zip(two_u, ur[m - 1], upr[m - 1], upr[m - 2])])
        rows = [[arb(cmap.cx[m][n]) * invS for m in range(Mx)] for n in range(Mz)]
        rows += [[arb(cmap.cz[m][n]) * invS for m in range(Mx)] for n in range(Mz)]
        W = arb_mat(rows) * arb_mat([ur[m] + upr[m] for m in range(Mx)])
        we = W.entries()
        two_v = [2 * v for v in vs]
        vr = [[one] * M]; vpr = [[zero] * M]
        if Mz >= 2:
            vr.append(vs); vpr.append([one] * M)
        for n in range(2, Mz):
            vr.append([tv * a - b for tv, a, b in zip(two_v, vr[n - 1], vr[n - 2])])
            vpr.append([2 * a + tv * pa - pb for tv, a, pa, pb in zip(two_v, vr[n - 1], vpr[n - 1], vpr[n - 2])])
        px = [zero] * M; pxu = [zero] * M; pxv = [zero] * M
        pz = [zero] * M; pzu = [zero] * M; pzv = [zero] * M
        st = 2 * M
        for n in range(Mz):
            vn, vpn = vr[n], vpr[n]
            ox = n * st; oz = (Mz + n) * st
            wx, wxp = we[ox:ox + M], we[ox + M:ox + st]
            wz, wzp = we[oz:oz + M], we[oz + M:oz + st]
            px = [a + w * v for a, w, v in zip(px, wx, vn)]
            pxu = [a + w * v for a, w, v in zip(pxu, wxp, vn)]
            pxv = [a + w * v for a, w, v in zip(pxv, wx, vpn)]
            pz = [a + w * v for a, w, v in zip(pz, wz, vn)]
            pzu = [a + w * v for a, w, v in zip(pzu, wzp, vn)]
            pzv = [a + w * v for a, w, v in zip(pzv, wz, vpn)]
        return (px, pz,
                [a * ixh for a in pxu], [a * izh for a in pxv],
                [a * ixh for a in pzu], [a * izh for a in pzv])


def fit_endgame_polys_heuristic(Fm, Gm, d_half=14, d_c=16, bits=160):
    """UNTRUSTED heuristic: fit exact dyadic Chebyshev polynomials in t = u + 1/4:
      xi_tilde(u) = sum_{j=0}^{d_half-1} a_j T_{2j+1}(t)   (xi(u) = t + xi_tilde(u))
      eta(u)      = sum_{j=0}^{d_half-1} b_j T_{2j}(t)
      c(u)        = sum_{k=1}^{d_c}      c_k T_k(t)
    solving F_N(xi(u), eta(u)) ~ (xi(u-1), eta(u-1)),
            G_N(xi(u), eta(u)) ~ (xi(u+omega), eta(u+omega)),
            c(u) - c(u-1) ~ -d_Z F_{N,x}(xi(u), eta(u)) / (xi'(u) xi'(u-1)).
    Returns exact Fraction coefficient lists (xi_t_f, eta_f, c_f) in T_k(t).
    """
    prec = 288
    with flint.ctx.workprec(prec):
        om = (arb(5).sqrt() - 1) / 2
        n_col = 44
        # Collocation points in t = u + 1/4:
        # F: t in [0.16, 0.94] (so t - 1 in [-0.84, -0.06])
        # G: t in [-0.82, 0.32] (so t + om in [-0.202, 0.938])
        def cheb_pts(a_s, b_s, n):
            a = arb(a_s); b = arb(b_s)
            m = (a + b) / 2; h = (b - a) / 2
            return [(m + h * (arb(2 * j + 1) / (2 * n)).cos_pi()).mid() for j in range(n)]

        tF = cheb_pts("0.16", "0.94", n_col)
        tF_m = [(t - 1).mid() for t in tF]
        tG = cheb_pts("-0.82", "0.32", n_col)
        tG_p = [(t + om).mid() for t in tG]

        D = 2 * d_half
        def basis(ts, deg):
            # returns list of deg lists of length len(ts)
            N = len(ts)
            out = [[arb(1)] * N, list(ts)]
            tt = [2 * t for t in ts]
            for k in range(2, deg):
                out.append([a * b - c for a, b, c in zip(tt, out[k - 1], out[k - 2])])
            return out

        BF = basis(tF, D); BFm = basis(tF_m, D)
        BG = basis(tG, D); BGp = basis(tG_p, D)

        a_coef = [arb(0)] * d_half
        b_coef = [arb(0)] * d_half
        n_unk = 2 * d_half
        # Tiny Tikhonov damping avoids singular normal equations if high modes hit noise
        reg = arb(10) ** (-70)
        for _ in range(5):
            xi_c = [arb(0)] * D
            et_c = [arb(0)] * D
            for j in range(d_half):
                xi_c[2 * j + 1] = a_coef[j]
                et_c[2 * j] = b_coef[j]
            (xF_t,) = eval_cheb1d_jet(xi_c, tF, 0)
            (eF_t,) = eval_cheb1d_jet(et_c, tF, 0)
            (xFm_t,) = eval_cheb1d_jet(xi_c, tF_m, 0)
            (eFm_t,) = eval_cheb1d_jet(et_c, tF_m, 0)
            xF = [(t + v).mid() for t, v in zip(tF, xF_t)]
            eF = [v.mid() for v in eF_t]
            fx, fz, fxx, fxz, fzx, fzz = eval_cheb2d_real_pts_grad(Fm, xF, eF, prec)

            (xG_t,) = eval_cheb1d_jet(xi_c, tG, 0)
            (eG_t,) = eval_cheb1d_jet(et_c, tG, 0)
            (xGp_t,) = eval_cheb1d_jet(xi_c, tG_p, 0)
            (eGp_t,) = eval_cheb1d_jet(et_c, tG_p, 0)
            xG = [(t + v).mid() for t, v in zip(tG, xG_t)]
            eG = [v.mid() for v in eG_t]
            gx, gz, gxx, gxz, gzx, gzz = eval_cheb2d_real_pts_grad(Gm, xG, eG, prec)

            J_rows = []
            r_vec = []
            for i in range(n_col):
                # fx - (tF_m + xFm_t) = 0
                r_vec.append([-(fx[i] - (tF_m[i] + xFm_t[i])).mid()])
                row = [arb(0)] * n_unk
                for j in range(d_half):
                    row[j] = (fxx[i] * BF[2 * j + 1][i] - BFm[2 * j + 1][i]).mid()
                    row[d_half + j] = (fxz[i] * BF[2 * j][i]).mid()
                J_rows.append(row)
                # fz - eFm_t = 0
                r_vec.append([-(fz[i] - eFm_t[i]).mid()])
                row = [arb(0)] * n_unk
                for j in range(d_half):
                    row[j] = (fzx[i] * BF[2 * j + 1][i]).mid()
                    row[d_half + j] = (fzz[i] * BF[2 * j][i] - BFm[2 * j][i]).mid()
                J_rows.append(row)
            for i in range(n_col):
                r_vec.append([-(gx[i] - (tG_p[i] + xGp_t[i])).mid()])
                row = [arb(0)] * n_unk
                for j in range(d_half):
                    row[j] = (gxx[i] * BG[2 * j + 1][i] - BGp[2 * j + 1][i]).mid()
                    row[d_half + j] = (gxz[i] * BG[2 * j][i]).mid()
                J_rows.append(row)
                r_vec.append([-(gz[i] - eGp_t[i]).mid()])
                row = [arb(0)] * n_unk
                for j in range(d_half):
                    row[j] = (gzx[i] * BG[2 * j + 1][i]).mid()
                    row[d_half + j] = (gzz[i] * BG[2 * j][i] - BGp[2 * j][i]).mid()
                J_rows.append(row)

            J = arb_mat(J_rows)
            Jt = J.transpose()
            A = Jt * J
            for j in range(n_unk):
                A[j, j] = A[j, j] + reg
            rhs = Jt * arb_mat(r_vec)
            # Strip radii for untrusted solve
            Am = arb_mat([[A[i, j].mid() for j in range(n_unk)] for i in range(n_unk)])
            rm = arb_mat([[rhs[i, 0].mid()] for i in range(n_unk)])
            step = Am.solve(rm)
            for j in range(d_half):
                a_coef[j] = (a_coef[j] + step[j, 0]).mid()
                b_coef[j] = (b_coef[j] + step[d_half + j, 0]).mid()

        # Fit c(u) = sum_{k=1}^{d_c} c_k T_k(t) solving c(t) - c(t - 1) = -a(t)
        xi_c = [arb(0)] * D
        et_c = [arb(0)] * D
        for j in range(d_half):
            xi_c[2 * j + 1] = a_coef[j]
            et_c[2 * j] = b_coef[j]
        xF_t, xFp_t = eval_cheb1d_jet(xi_c, tF, 1)
        (eF_t,) = eval_cheb1d_jet(et_c, tF, 0)
        _, xFmp_t = eval_cheb1d_jet(xi_c, tF_m, 1)
        xF = [(t + v).mid() for t, v in zip(tF, xF_t)]
        eF = [v.mid() for v in eF_t]
        _, _, _, fxz, _, _ = eval_cheb2d_real_pts_grad(Fm, xF, eF, prec)
        BC = basis(tF, d_c + 1)
        BCm = basis(tF_m, d_c + 1)
        C_rows = []
        cr_vec = []
        for i in range(n_col):
            ai = fxz[i] / ((1 + xFp_t[i]) * (1 + xFmp_t[i]))
            cr_vec.append([(-ai).mid()])
            C_rows.append([(BC[k][i] - BCm[k][i]).mid() for k in range(1, d_c + 1)])
        Cm = arb_mat(C_rows)
        Cmt = Cm.transpose()
        Ac = Cmt * Cm
        for j in range(d_c):
            Ac[j, j] = Ac[j, j] + reg
        rc = Cmt * arb_mat(cr_vec)
        Acm = arb_mat([[Ac[i, j].mid() for j in range(d_c)] for i in range(d_c)])
        rcm = arb_mat([[rc[i, 0].mid()] for i in range(d_c)])
        cs = Acm.solve(rcm)
        c_c = [arb(0)] + [cs[k, 0].mid() for k in range(d_c)]

        xi_t_f = [arb_to_dyadic_frac(v, bits) for v in xi_c]
        eta_f = [arb_to_dyadic_frac(v, bits) for v in et_c]
        c_f = [arb_to_dyadic_frac(v, bits) for v in c_c]
    return xi_t_f, eta_f, c_f


def rect_to_bernstein_r(xa_f, xb_f, y_f, dom_a_f, dom_b_f, margin_f=Fraction(1, 100)):
    """Return an exact Fraction r > 1 such that the closed rectangle
    [xa_f, xb_f] + i[-y_f, y_f], mapped affinely from [dom_a_f, dom_b_f] to [-1, 1],
    lies in cl(E_r) (verified rigorously in arb.)."""
    with flint.ctx.workprec(128):
        xm = frac_to_arb((dom_a_f + dom_b_f) / 2)
        ixh = frac_to_arb(2 / (dom_b_f - dom_a_f))
        ya = frac_to_arb(y_f)
        s_max = arb(2)
        # |u - 1| + |u + 1| is convex, so its max on a rectangle is attained at the 4 corners.
        for xf in (xa_f, xb_f):
            u = (acb(frac_to_arb(xf), ya) - xm) * ixh
            s = (abs(u - 1) + abs(u + 1)).abs_upper()
            s_max = s_max.max(s)
        # Solve r + 1/r >= s_max: r = (s + sqrt(s^2 - 4)) / 2
        disc = (s_max * s_max - 4).max(arb(0))
        r_est = (s_max + disc.sqrt()) / 2 + frac_to_arb(margin_f)
        r_f = Fraction(arb_nearest_int(r_est * 10000) + 2, 10000)
        if r_f <= 1:
            r_f = Fraction(10001, 10000)
        ra = frac_to_arb(r_f)
        require(s_max <= ra + 1 / ra, "rect_to_bernstein_r: failed check")
        return r_f


def disk_to_bernstein_r(rad_arb, dom_a_f, dom_b_f, margin_f=Fraction(1, 200)):
    """Return exact Fraction r > 1 such that {z in C : |z| <= rad_arb} mapped
    from [dom_a_f, dom_b_f] to [-1, 1] lies in cl(E_r) (verified in arb)."""
    with flint.ctx.workprec(128):
        xm = frac_to_arb((dom_a_f + dom_b_f) / 2)
        ixh = frac_to_arb(2 / (dom_b_f - dom_a_f))
        u0 = -xm * ixh
        ru = (rad_arb * abs(ixh)).abs_upper()
        s_max = (abs(u0 - 1) + abs(u0 + 1) + 2 * ru).abs_upper()
        disc = (s_max * s_max - 4).max(arb(0))
        r_est = (s_max + disc.sqrt()) / 2 + frac_to_arb(margin_f)
        r_f = Fraction(arb_nearest_int(r_est * 10000) + 2, 10000)
        if r_f <= 1:
            r_f = Fraction(10001, 10000)
        ra = frac_to_arb(r_f)
        require(s_max <= ra + 1 / ra, "disk_to_bernstein_r: failed check")
        return r_f


def bound_cheb1d_on_rect(coeffs_f, ta_f, tb_f, ty_f):
    """Rigorous scalar bounds (M0, M1, M2) on |p|, |p'|, |p''| over
    [ta_f, tb_f] + i[-ty_f, ty_f] for p(t) = sum coeffs_f[k] T_k(t)."""
    r_f = rect_to_bernstein_r(ta_f, tb_f, ty_f, Fraction(-1), Fraction(1), Fraction(1, 1000))
    with flint.ctx.workprec(128):
        t0, t1, t2 = cheb_deriv_max_on_ellipse(len(coeffs_f), frac_to_arb(r_f))
        m0 = arb(0); m1 = arb(0); m2 = arb(0)
        for k, cf in enumerate(coeffs_f):
            if cf == 0:
                continue
            ac = abs(frac_to_arb(cf))
            m0 += ac * t0[k]
            m1 += ac * t1[k]
            m2 += ac * t2[k]
        return m0.abs_upper(), m1.abs_upper(), m2.abs_upper()


def bound_p0_and_eta(cmap, eps_x, eps_z, H_x, H_z, Rx_f, Rz_f, rx_f, rz_f, prec=192):
    """Build full-degree S0 truncation P_0 and return
    (eta_x, eta_z, M0x, M0z, M1x_u, M1x_v, M1z_u, M1z_v, nmax_x, nmax_z)
    on cl(E_{rx}) x cl(E_{rz}), where |h - P_0| <= eta and |P_0|, |dP_0| <= M."""
    require(rx_f >= 1 and rx_f < Rx_f, f"bound_p0_and_eta: rx={rx_f} >= Rx={Rx_f}")
    require(rz_f >= 1 and rz_f < Rz_f, f"bound_p0_and_eta: rz={rz_f} >= Rz={Rz_f}")
    Mx, Mz = cmap.Mx, cmap.Mz
    with flint.ctx.workprec(prec):
        invS = arb(2) ** (-cmap.B)
        Rx = frac_to_arb(Rx_f); Rz = frac_to_arb(Rz_f)
        rx = frac_to_arb(rx_f); rz = frac_to_arb(rz_f)
        qx = rx / Rx; qz = rz / Rz
        require(qx < arb(1) and qz < arb(1), "bound_p0_and_eta: q >= 1")
        tx0, tx1, _ = cheb_deriv_max_on_ellipse(Mx, rx)
        tz0, tz1, _ = cheb_deriv_max_on_ellipse(Mz, rz)
        Rx_p = [arb(1)]
        for _ in range(Mx): Rx_p.append(Rx_p[-1] * Rx)
        Rz_p = [arb(1)]
        for _ in range(Mz): Rz_p.append(Rz_p[-1] * Rz)
        sz_all = (1 + qz) / (1 - qz)

        def one_comp(c, eps, H):
            nmax = []
            h_err = arb(0); m0 = arb(0); mu = arb(0); mv = arb(0)
            qx_p = arb(1)
            for m in range(Mx):
                km = 1 if m == 0 else 2
                nm = 0
                while nm < Mz and (eps * Rx_p[m] * Rz_p[nm] <= H):
                    kn = 1 if nm == 0 else 2
                    h_err += (km * kn) * eps * tx0[m] * tz0[nm]
                    v = abs(c[m][nm])
                    if v:
                        av = arb(v) * invS
                        m0 += av * tx0[m] * tz0[nm]
                        mu += av * tx1[m] * tz0[nm]
                        mv += av * tx0[m] * tz1[nm]
                    nm += 1
                nmax.append(nm)
                tz_tail = sz_all if nm == 0 else 2 * (qz ** nm) / (1 - qz)
                h_err += km * H * qx_p * tz_tail
                qx_p *= qx
            h_err += H * (2 * qx_p / (1 - qx)) * sz_all
            return h_err.abs_upper(), m0.abs_upper(), mu.abs_upper(), mv.abs_upper(), nmax

        ex, m0x, mux, mvx, nmx = one_comp(cmap.cx, eps_x, H_x)
        ez, m0z, muz, mvz, nmz = one_comp(cmap.cz, eps_z, H_z)
        return ex, ez, m0x, m0z, mux, mvx, muz, mvz, nmx, nmz


def make_p0_evaluator(cmap, nmx, nmz, prec):
    """Return a function eval_p0(Xs, Zs, need_grad=False) evaluating P_0 at
    complex acb points (Xs, Zs) using real arb_mat at precision `prec`."""
    Mx, Mz = cmap.Mx, cmap.Mz
    with flint.ctx.workprec(prec):
        invS = arb(2) ** (-cmap.B)
        rows = []
        for n in range(Mz):
            rows.append([arb(cmap.cx[m][n]) * invS if (n < nmx[m] and cmap.cx[m][n]) else arb(0)
                         for m in range(Mx)])
        for n in range(Mz):
            rows.append([arb(cmap.cz[m][n]) * invS if (n < nmz[m] and cmap.cz[m][n]) else arb(0)
                         for m in range(Mx)])
        C0 = arb_mat(rows)
        xm = frac_to_arb(cmap.xm_f); ixh = frac_to_arb(cmap.ixh_f)
        zm = frac_to_arb(cmap.zm_f); izh = frac_to_arb(cmap.izh_f)

    def eval_p0(Xs, Zs, need_grad=False):
        with flint.ctx.workprec(prec):
            M = len(Xs)
            us = [(x - xm) * ixh for x in Xs]
            vs = [(z - zm) * izh for z in Zs]
            c1 = acb(1); c0 = acb(0)
            two_u = [2 * u for u in us]
            ur = [[c1] * M]
            if Mx >= 2: ur.append(us)
            for m in range(2, Mx):
                ur.append([tu * a - b for tu, a, b in zip(two_u, ur[m - 1], ur[m - 2])])
            two_v = [2 * v for v in vs]
            vr = [[c1] * M]
            if Mz >= 2: vr.append(vs)
            for n in range(2, Mz):
                vr.append([tv * a - b for tv, a, b in zip(two_v, vr[n - 1], vr[n - 2])])
            if not need_grad:
                mrows = [[z.real for z in ur[m]] + [z.imag for z in ur[m]] for m in range(Mx)]
                we = (C0 * arb_mat(mrows)).entries()
                px = [c0] * M; pz = [c0] * M
                st = 2 * M
                for n in range(Mz):
                    vn = vr[n]
                    ox = n * st; oz = (Mz + n) * st
                    wx = [acb(a, b) for a, b in zip(we[ox:ox + M], we[ox + M:ox + st])]
                    wz = [acb(a, b) for a, b in zip(we[oz:oz + M], we[oz + M:oz + st])]
                    px = [a + w * v for a, w, v in zip(px, wx, vn)]
                    pz = [a + w * v for a, w, v in zip(pz, wz, vn)]
                return px, pz
            upr = [[c0] * M]
            if Mx >= 2: upr.append([c1] * M)
            for m in range(2, Mx):
                upr.append([2 * a + tu * pa - pb for tu, a, pa, pb in zip(two_u, ur[m - 1], upr[m - 1], upr[m - 2])])
            vpr = [[c0] * M]
            if Mz >= 2: vpr.append([c1] * M)
            for n in range(2, Mz):
                vpr.append([2 * a + tv * pa - pb for tv, a, pa, pb in zip(two_v, vr[n - 1], vpr[n - 1], vpr[n - 2])])
            mrows = [[z.real for z in ur[m]] + [z.imag for z in ur[m]]
                     + [z.real for z in upr[m]] + [z.imag for z in upr[m]] for m in range(Mx)]
            we = (C0 * arb_mat(mrows)).entries()
            px = [c0] * M; pxu = [c0] * M; pxv = [c0] * M
            pz = [c0] * M; pzu = [c0] * M; pzv = [c0] * M
            st = 4 * M
            for n in range(Mz):
                vn, vpn = vr[n], vpr[n]
                ox = n * st; oz = (Mz + n) * st
                wx = [acb(a, b) for a, b in zip(we[ox:ox + M], we[ox + M:ox + 2 * M])]
                wxp = [acb(a, b) for a, b in zip(we[ox + 2 * M:ox + 3 * M], we[ox + 3 * M:ox + st])]
                wz = [acb(a, b) for a, b in zip(we[oz:oz + M], we[oz + M:oz + 2 * M])]
                wzp = [acb(a, b) for a, b in zip(we[oz + 2 * M:oz + 3 * M], we[oz + 3 * M:oz + st])]
                px = [a + w * v for a, w, v in zip(px, wx, vn)]
                pxu = [a + w * v for a, w, v in zip(pxu, wxp, vn)]
                pxv = [a + w * v for a, w, v in zip(pxv, wx, vpn)]
                pz = [a + w * v for a, w, v in zip(pz, wz, vn)]
                pzu = [a + w * v for a, w, v in zip(pzu, wzp, vn)]
                pzv = [a + w * v for a, w, v in zip(pzv, wz, vpn)]
            return (px, pz,
                    [a * ixh for a in pxu], [a * izh for a in pxv],
                    [a * ixh for a in pzu], [a * izh for a in pzv])

    return eval_p0


def rect_boundary_subsegments(ua_f, ub_f, rho_f, pad_f, q_f, half_sym=True):
    """Partition the boundary of [ua_f, ub_f] + i[-rho_f, rho_f] (or the upper
    half Im >= 0 when half_sym=True, valid for real-analytic functions) into
    axis-aligned subsegments (z0_re, z0_im, z1_re, z1_im) whose Bernstein ellipse
    E_q lies strictly inside [ua_f - pad_f, ub_f + pad_f] + i[-(rho_f+pad_f), rho_f+pad_f].
    """
    require(q_f > 1 and pad_f > 0, "rect_boundary_subsegments: bad q/pad")
    aq = (q_f + 1 / q_f) / 2
    bq = (q_f - 1 / q_f) / 2
    # Need h * (aq - 1) < pad_f and h * bq < pad_f
    h_max = min(pad_f / (aq - 1), pad_f / bq) * Fraction(9, 10)
    edges = [
        (ua_f, Fraction(0) if half_sym else -rho_f, ua_f, rho_f),
        (ub_f, Fraction(0) if half_sym else -rho_f, ub_f, rho_f),
        (ua_f, rho_f, ub_f, rho_f),
    ]
    if not half_sym:
        edges.append((ua_f, -rho_f, ub_f, -rho_f))
    segs = []
    for x0, y0, x1, y1 in edges:
        length = abs(x1 - x0) + abs(y1 - y0)
        k = int((length / (2 * h_max)).__ceil__())
        if k < 1:
            k = 1
        for i in range(k):
            ax = x0 + (x1 - x0) * i / k
            ay = y0 + (y1 - y0) * i / k
            bx = x0 + (x1 - x0) * (i + 1) / k
            by = y0 + (y1 - y0) * (i + 1) / k
            h = (abs(bx - ax) + abs(by - ay)) / 2
            # Exact rational verification that cl(E_q) lies strictly inside R_pad.
            mx = (ax + bx) / 2; my = (ay + by) / 2
            if ay == by:
                require(mx - h * aq > ua_f - pad_f and mx + h * aq < ub_f + pad_f, "seg x out")
                require(abs(my) + h * bq < rho_f + pad_f, "seg y out")
            else:
                require(mx - h * bq > ua_f - pad_f and mx + h * bq < ub_f + pad_f, "seg x out")
                require(max(abs(my - h * aq), abs(my + h * aq)) < rho_f + pad_f, "seg y out")
            segs.append((ax, ay, bx, by))
    return segs


def bound_rect_1d_cheb(eval_fn, ua_f, ub_f, rho_f, pad_f, q_f, M, M_pad_x, M_pad_z, prec):
    """Rigorous upper bound on sup_{R} |f_x|, sup_{R} |f_z| for a real-analytic
    holomorphic map f = (f_x, f_z) bounded by (M_pad_x, M_pad_z) on R + pad_f."""
    segs = rect_boundary_subsegments(ua_f, ub_f, rho_f, pad_f, q_f, half_sym=True)
    with flint.ctx.workprec(prec):
        T, s_nodes = make_dct_mat(M)
        pts = []
        for ax, ay, bx, by in segs:
            zm = acb(frac_to_arb((ax + bx) / 2), frac_to_arb((ay + by) / 2))
            zh = acb(frac_to_arb((bx - ax) / 2), frac_to_arb((by - ay) / 2))
            for sn in s_nodes:
                pts.append(zm + zh * sn)
        fx, fz = eval_fn(pts)
        q = frac_to_arb(q_f)
        tail_fac = 4 * (q ** (1 - M)) / (q - 1)
        tail_x = (M_pad_x * tail_fac).abs_upper()
        tail_z = (M_pad_z * tail_fac).abs_upper()
        K = len(segs)
        # Apply real DCT matrix T (M x M) to [Re fx | Im fx | Re fz | Im fz] per segment
        max_x = arb(0); max_z = arb(0)
        for s_i in range(K):
            off = s_i * M
            sx = fx[off:off + M]
            sz = fz[off:off + M]
            V = arb_mat([[sx[j].real, sx[j].imag, sz[j].real, sz[j].imag] for j in range(M)])
            C = T * V
            sum_x = arb(0); sum_z = arb(0)
            for m in range(M):
                sum_x += abs(acb(C[m, 0], C[m, 1]))
                sum_z += abs(acb(C[m, 2], C[m, 3]))
            max_x = max_x.max((sum_x + tail_x).abs_upper())
            max_z = max_z.max((sum_z + tail_z).abs_upper())
        require(max_x.is_finite() and max_z.is_finite(), "bound_rect_1d_cheb: non-finite")
        return max_x.abs_upper(), max_z.abs_upper()


def bound_rect_disk_cheb_dft(eval_fn, ua_f, ub_f, rho_f, pad_f, q_f, Mu,
                             r_f, Rv_f, Mv, M_pad_x, M_pad_z, prec):
    """Rigorous upper bound on sup_{R x cl(B(0, r))} |g| for a holomorphic map
    g(u, v) = (g_x, g_z) bounded by (M_pad_x, M_pad_z) on (R + pad) x cl(B(0, Rv)).
    Uses 1D DFT in v (order Mv) and 1D Chebyshev-Gauss in u (order Mu) on all 4
    boundary edges of R (no symmetry shortcut needed)."""
    require(r_f > 0 and r_f < Rv_f, "bound_rect_disk_cheb_dft: bad r/Rv")
    segs = rect_boundary_subsegments(ua_f, ub_f, rho_f, pad_f, q_f, half_sym=False)
    with flint.ctx.workprec(prec):
        Tu, s_nodes = make_dct_mat(Mu)
        Tu_c = acb_mat([[acb(Tu[i, j]) for j in range(Mu)] for i in range(Mu)])
        r_a = frac_to_arb(r_f)
        Rv_a = frac_to_arb(Rv_f)
        v_nodes = []
        for l in range(Mv):
            ang = arb(2 * l) / Mv
            sn, cs = ang.sin_cos_pi()
            v_nodes.append(acb(r_a * cs, r_a * sn))
        # DFT matrix Fv (Mv x Mv): Fv[l, k] = (1/Mv) * exp(-2*pi*i*k*l/Mv)
        invMv = arb(1) / Mv
        Fv_rows = []
        for l in range(Mv):
            row = []
            for k in range(Mv):
                ang = -arb(2 * ((k * l) % Mv)) / Mv
                sn, cs = ang.sin_cos_pi()
                row.append(acb(invMv * cs, invMv * sn))
            Fv_rows.append(row)
        Fv = acb_mat(Fv_rows)

        u_pts = []; v_pts = []
        for ax, ay, bx, by in segs:
            zm = acb(frac_to_arb((ax + bx) / 2), frac_to_arb((ay + by) / 2))
            zh = acb(frac_to_arb((bx - ax) / 2), frac_to_arb((by - ay) / 2))
            for sn in s_nodes:
                up = zm + zh * sn
                for vp in v_nodes:
                    u_pts.append(up)
                    v_pts.append(vp)
        gx, gz = eval_fn(u_pts, v_pts)
        q = frac_to_arb(q_f)
        qv = r_a / Rv_a
        tail_fac = Mv * 4 * (q ** (1 - Mu)) / (q - 1) + 2 * (qv ** Mv) / (1 - qv)
        tail_x = (M_pad_x * tail_fac).abs_upper()
        tail_z = (M_pad_z * tail_fac).abs_upper()
        max_x = arb(0); max_z = arb(0)
        blk = Mu * Mv
        for s_i in range(len(segs)):
            off = s_i * blk
            Hx = acb_mat(Mu, Mv, gx[off:off + blk])
            Hz = acb_mat(Mu, Mv, gz[off:off + blk])
            Cx = Tu_c * Hx * Fv
            Cz = Tu_c * Hz * Fv
            sum_x = arb(0); sum_z = arb(0)
            for val in Cx.entries():
                sum_x += abs(val)
            for val in Cz.entries():
                sum_z += abs(val)
            max_x = max_x.max((sum_x + tail_x).abs_upper())
            max_z = max_z.max((sum_z + tail_z).abs_upper())
        require(max_x.is_finite() and max_z.is_finite(), "bound_rect_disk_cheb_dft: non-finite")
        return max_x.abs_upper(), max_z.abs_upper()


def certify_endgame(Fm, Gm, epsF, epsG, HF, HG, RF, RG):
    """Stage 3: fit exact dyadic (xi, eta, c), rigorously certify chi, U_hat,
    T_hat, Cauchy-cotangent + Moser gluing (Lemma 5.2), glued cylinder map F,
    and the self-contained 2D analytic KAM theorem."""
    t0 = time.monotonic_ns()
    # 1. Untrusted fit of exact dyadic polynomials in t = u + 1/4
    xi_t_f, eta_f, c_f = fit_endgame_polys_heuristic(Fm, Gm, d_half=14, d_c=16, bits=160)
    t_fit = time.monotonic_ns() - t0

    # Exact rational domain parameters
    u_sh = Fraction(1, 4)
    delta_0 = Fraction(2, 25)      # 0.08 <= 1/8
    rho_0 = Fraction(8, 25)        # 0.32 <= 1/2
    h_0 = min(delta_0, rho_0) / 8  # 0.01
    r_0 = Fraction(1, 2000)        # 0.0005
    s_0 = r_0 / 8                  # 0.0000625
    r_big_U = Fraction(1, 40)      # 0.025
    r_big_T = Fraction(3, 200)     # 0.015
    Rv_U = Fraction(3, 40)         # 0.075 (3 * r_big_U)
    Rv_T = Fraction(9, 200)        # 0.045 (3 * r_big_T)
    r_chi = Fraction(17, 200)      # 0.085 > Rv_U
    r_w = Fraction(3, 25)          # 0.12 >= (4/3) * r_chi = 0.1133...
    pad = Fraction(1, 10)          # 0.10
    q_seg = Fraction(4, 1)

    # Rectangles in u:
    # R_1: domain of xi, eta, c (must contain all shifted u + c*w for |v| <= Rv_U)
    R1_a, R1_b, R1_y = Fraction(-7, 5), Fraction(21, 20), Fraction(13, 20)  # [-1.40, 1.05] x [-0.65, 0.65]
    # Q_U: domain of U_hat (contains Q(delta_0, rho_0) and T_hat(A_2))
    QU_a, QU_b, QU_y = -delta_0, Fraction(17, 25), rho_0                 # [-0.08, 0.68] x [-0.32, 0.32]
    # Q_T: domain of T_hat
    QT_a, QT_b, QT_y = Fraction(-26, 25), Fraction(1, 25), Fraction(3, 10)  # [-1.04, 0.04] x [-0.30, 0.30]

    require(delta_0 <= Fraction(1, 8) and rho_0 <= Fraction(1, 2), "Lemma 5.1 bounds on delta_0, rho_0")
    require(r_0 > 0 and r_0 <= min(delta_0, rho_0), "Lemma 5.2 bound on r_0")
    require(r_0 < r_big_T and r_big_T < r_big_U and r_big_U < Rv_U and Rv_U < r_chi, "r ordering U")
    require(r_big_T < Rv_T and Rv_T <= Rv_U, "r ordering T")
    require(Fraction(4, 3) * r_chi <= r_w, "r_w >= (4/3) r_chi")

    # 2. Scalar bounds on xi_tilde, eta, c on R_1 (t = u + 1/4)
    mu_xi, th_xi, M_xi2 = bound_cheb1d_on_rect(xi_t_f, R1_a + u_sh, R1_b + u_sh, R1_y)
    mu_et, th_et, _ = bound_cheb1d_on_rect(eta_f, R1_a + u_sh, R1_b + u_sh, R1_y)
    M_c, M_cp, M_cpp = bound_cheb1d_on_rect(c_f, R1_a + u_sh, R1_b + u_sh, R1_y)

    prec = 192
    with flint.ctx.workprec(prec):
        om = (arb(5).sqrt() - 1) / 2
        tau_0 = 1 + om * om
        require(th_xi <= arb(1) / 4, f"th_xi too large: {fmt_ub(th_xi)}")
        require(th_et <= arb(1) / 4, f"th_et too large: {fmt_ub(th_et)}")
        r_chi_a = frac_to_arb(r_chi)
        r_w_a = frac_to_arb(r_w)
        RvU_a = frac_to_arb(Rv_U)
        RvT_a = frac_to_arb(Rv_T)
        require(2 * M_cp * r_chi_a <= arb(1) / 2, f"2*M_cp*r_chi > 1/2: {fmt_ub(2*M_cp*r_chi_a)}")
        require(M_cp * r_w_a <= arb(1) / 4, f"M_cp*r_w > 1/4: {fmt_ub(M_cp*r_w_a)}")
        require(2 * om * RvT_a <= arb(1) / 2, "2*om*Rv_T > 1/2")
        # For |v| <= r <= r_chi: |w(u, v)| <= (4/3) r, |c(u) w| <= (4/3) M_c r.
        # For T_*(u, v) = (u + (om + w0)/(1 - om*w0), v), w0 = 2v / (1 + sqrt(1 - 2*om*v)):
        # |w0| <= (4/3)|v|, and (om + w0)/(1 - om*w0) - om = (1 + om^2) w0 / (1 - om*w0).
        def tstar_shift_ub(r_f):
            ra = frac_to_arb(r_f)
            w_ub = arb(4) * ra / 3
            require(om * w_ub < arb(1) / 2, "om*w_ub >= 1/2")
            return (tau_0 * w_ub / (1 - om * w_ub)).abs_upper()

        def check_in_R1(ua_f, ub_f, uy_f, extra_arb, label):
            require(frac_to_arb(ua_f) - extra_arb > frac_to_arb(R1_a), f"{label} left not in R1")
            require(frac_to_arb(ub_f) + extra_arb < frac_to_arb(R1_b), f"{label} right not in R1")
            require(frac_to_arb(uy_f) + extra_arb < frac_to_arb(R1_y), f"{label} top not in R1")

        # Verify chi(u, v) is well-defined on padded domains
        cw_RvU = (M_c * arb(4) * RvU_a / 3).abs_upper()
        cw_RvT = (M_c * arb(4) * RvT_a / 3).abs_upper()
        check_in_R1(QU_a - pad, QU_b + pad, QU_y + pad, cw_RvU, "QU_pad")
        check_in_R1(QU_a - 1 - pad, QU_b - 1 + pad, QU_y + pad, cw_RvU, "QU_m1_pad")
        check_in_R1(QT_a - pad, QT_b + pad, QT_y + pad, cw_RvT, "QT_pad")
        ts_RvT = tstar_shift_ub(Rv_T)
        # T_*(QT_pad, B(0, Rv_T))
        require(frac_to_arb(QT_a - pad) + om - ts_RvT - cw_RvT > frac_to_arb(R1_a), "T*(QT_pad) L")
        require(frac_to_arb(QT_b + pad) + om + ts_RvT + cw_RvT < frac_to_arb(R1_b), "T*(QT_pad) R")
        require(frac_to_arb(QT_y + pad) + ts_RvT + cw_RvT < frac_to_arb(R1_y), "T*(QT_pad) Y")

        # Helper: enclose chi(R, B(0, r)) in a Bernstein ellipse of dom
        def chi_ellipse(ua_f, ub_f, uy_f, r_f, dom):
            ra = frac_to_arb(r_f)
            w_ub = arb(4) * ra / 3
            cw = M_c * w_ub
            dx = (cw + mu_xi).abs_upper()
            # Convert dx to slightly larger Fraction
            dx_f = Fraction(arb_nearest_int(dx * 10000) + 2, 10000)
            require(dx <= frac_to_arb(dx_f), "dx_f")
            rx_f = rect_to_bernstein_r(ua_f + u_sh - dx_f, ub_f + u_sh + dx_f,
                                       uy_f + dx_f, dom[0], dom[1])
            z_ub = (mu_et + w_ub / (1 - th_xi)).abs_upper()
            rz_f = disk_to_bernstein_r(z_ub, dom[2], dom[3])
            return rx_f, rz_f

        # Build P_{F,0}, P_{G,0} and certify eta on (v=0), (|v|<=r_0), (|v|<=r_big), (pad, Rv)
        rxF_0, rzF_0 = chi_ellipse(QU_a, QU_b, QU_y, Fraction(0), Fm.dom)
        rxF_r0, rzF_r0 = chi_ellipse(-delta_0, delta_0, rho_0, r_0, Fm.dom)
        rxF_b, rzF_b = chi_ellipse(QU_a, QU_b, QU_y, r_big_U, Fm.dom)
        rxF_p, rzF_p = chi_ellipse(QU_a - pad, QU_b + pad, QU_y + pad, Rv_U, Fm.dom)

        rxG_0, rzG_0 = chi_ellipse(QT_a, QT_b, QT_y, Fraction(0), Gm.dom)
        rxG_b, rzG_b = chi_ellipse(QT_a, QT_b, QT_y, r_big_T, Gm.dom)
        rxG_p, rzG_p = chi_ellipse(QT_a - pad, QT_b + pad, QT_y + pad, Rv_T, Gm.dom)

        # Verify S0 is identical across all (rx, rz) calls (same P_{F,0}, P_{G,0}).
        eFx_0, eFz_0, _, _, _, _, _, _, nmFx, nmFz = bound_p0_and_eta(
            Fm, epsF[0], epsF[1], HF[0], HF[1], RF[0], RF[1], rxF_0, rzF_0, prec)
        eFx_r0, eFz_r0, _, _, _, _, _, _, n1x, n1z = bound_p0_and_eta(
            Fm, epsF[0], epsF[1], HF[0], HF[1], RF[0], RF[1], rxF_r0, rzF_r0, prec)
        eFx_b, eFz_b, _, _, _, _, _, _, n2x, n2z = bound_p0_and_eta(
            Fm, epsF[0], epsF[1], HF[0], HF[1], RF[0], RF[1], rxF_b, rzF_b, prec)
        _, _, M0Fx, M0Fz, M1Fxu, M1Fxv, M1Fzu, M1Fzv, n3x, n3z = bound_p0_and_eta(
            Fm, epsF[0], epsF[1], HF[0], HF[1], RF[0], RF[1], rxF_p, rzF_p, prec)
        require(n1x == nmFx and n2x == nmFx and n3x == nmFx
                and n1z == nmFz and n2z == nmFz and n3z == nmFz, "P_{F,0} S0 mismatch")

        eGx_0, eGz_0, _, _, _, _, _, _, nmGx, nmGz = bound_p0_and_eta(
            Gm, epsG[0], epsG[1], HG[0], HG[1], RG[0], RG[1], rxG_0, rzG_0, prec)
        eGx_b, eGz_b, _, _, _, _, _, _, g1x, g1z = bound_p0_and_eta(
            Gm, epsG[0], epsG[1], HG[0], HG[1], RG[0], RG[1], rxG_b, rzG_b, prec)
        _, _, M0Gx, M0Gz, _, _, _, _, g2x, g2z = bound_p0_and_eta(
            Gm, epsG[0], epsG[1], HG[0], HG[1], RG[0], RG[1], rxG_p, rzG_p, prec)
        require(g1x == nmGx and g2x == nmGx and g1z == nmGz and g2z == nmGz, "P_{G,0} S0 mismatch")

        eval_PF = make_p0_evaluator(Fm, nmFx, nmFz, prec)
        eval_PG = make_p0_evaluator(Gm, nmGx, nmGz, prec)
        xi_c = [frac_to_arb(v) for v in xi_t_f]
        et_c = [frac_to_arb(v) for v in eta_f]
        c_c = [frac_to_arb(v) for v in c_f]
        u_sh_a = frac_to_arb(u_sh)

        def eval_chi(us, vs):
            ts = [u + u_sh_a for u in us]
            cv, cpv = eval_cheb1d_jet(c_c, ts, 1)
            ws = [2 * v / (1 + (1 + 2 * cp * v).sqrt()) for v, cp in zip(vs, cpv)]
            ups = [u + c * w for u, c, w in zip(us, cv, ws)]
            tps = [up + u_sh_a for up in ups]
            xt, xtp = eval_cheb1d_jet(xi_c, tps, 1)
            (et,) = eval_cheb1d_jet(et_c, tps, 0)
            Xs = [tp + a for tp, a in zip(tps, xt)]
            Zs = [e + w / (1 + xp) for e, w, xp in zip(et, ws, xtp)]
            return Xs, Zs

        # Coarse M_pad bounds on chi(R_1, B(0, Rv))
        t_max = (abs(frac_to_arb(R1_a + u_sh)).max(abs(frac_to_arb(R1_b + u_sh)))
                 + frac_to_arb(R1_y)).abs_upper()
        chi_X_ub = (t_max + mu_xi).abs_upper()
        chi_Z_ub = (mu_et + (arb(4) * RvU_a / 3) / (1 - th_xi)).abs_upper()
        Mpad_Fx = (M0Fx + chi_X_ub).abs_upper()
        Mpad_Fz = (M0Fz + chi_Z_ub).abs_upper()
        Mpad_Gx = (M0Gx + chi_X_ub).abs_upper()
        Mpad_Gz = (M0Gz + chi_Z_ub).abs_upper()

        # 3a. Bound |P_{F,0}(chi(u, 0)) - chi(u - 1, 0)| on Q_U
        def res_F0(us):
            ts = [u + u_sh_a for u in us]
            tms = [t - 1 for t in ts]
            (xt,) = eval_cheb1d_jet(xi_c, ts, 0)
            (et,) = eval_cheb1d_jet(et_c, ts, 0)
            (xtm,) = eval_cheb1d_jet(xi_c, tms, 0)
            (etm,) = eval_cheb1d_jet(et_c, tms, 0)
            fx, fz = eval_PF([t + a for t, a in zip(ts, xt)], et, False)
            return ([a - (tm + b) for a, tm, b in zip(fx, tms, xtm)],
                    [a - b for a, b in zip(fz, etm)])

        rF0_x, rF0_z = bound_rect_1d_cheb(
            res_F0, QU_a, QU_b, QU_y, pad, q_seg, 64, Mpad_Fx, Mpad_Fz, prec)
        # Add |F_N - P_{F,0}| on chi(Q_U, 0)
        dF0_x = (rF0_x + eFx_0).abs_upper()
        dF0_z = (rF0_z + eFz_0).abs_upper()

        # 3b. Bound |d_v [P_{F,0}(chi(u, v)) - chi(u - 1, v)]|_{v=0}| on Q(delta_0, rho_0)
        f_ixh = abs(frac_to_arb(Fm.ixh_f))
        f_izh = abs(frac_to_arb(Fm.izh_f))
        chiv_X_ub = ((1 + th_xi) * M_c).abs_upper()
        chiv_Z_ub = (th_et * M_c + 1 / (1 - th_xi)).abs_upper()
        Mpad_Fvx = (M1Fxu * f_ixh * chiv_X_ub + M1Fxv * f_izh * chiv_Z_ub + chiv_X_ub).abs_upper()
        Mpad_Fvz = (M1Fzu * f_ixh * chiv_X_ub + M1Fzv * f_izh * chiv_Z_ub + chiv_Z_ub).abs_upper()

        def res_Fv0(us):
            ts = [u + u_sh_a for u in us]
            tms = [t - 1 for t in ts]
            xt, xtp = eval_cheb1d_jet(xi_c, ts, 1)
            et, etp = eval_cheb1d_jet(et_c, ts, 1)
            (cv,) = eval_cheb1d_jet(c_c, ts, 0)
            _, xtmp = eval_cheb1d_jet(xi_c, tms, 1)
            _, etmp = eval_cheb1d_jet(et_c, tms, 1)
            (cvm,) = eval_cheb1d_jet(c_c, tms, 0)
            _, _, fxx, fxz, fzx, fzz = eval_PF([t + a for t, a in zip(ts, xt)], et, True)
            ox = []; oz = []
            for i in range(len(us)):
                xp = 1 + xtp[i]; xpm = 1 + xtmp[i]
                vx = xp * cv[i]; vz = etp[i] * cv[i] + 1 / xp
                vxm = xpm * cvm[i]; vzm = etmp[i] * cvm[i] + 1 / xpm
                ox.append(fxx[i] * vx + fxz[i] * vz - vxm)
                oz.append(fzx[i] * vx + fzz[i] * vz - vzm)
            return ox, oz

        rFv_x, rFv_z = bound_rect_1d_cheb(
            res_Fv0, -delta_0, delta_0, rho_0, pad, q_seg, 40, Mpad_Fvx, Mpad_Fvz, prec)

        # 3c. Bound |P_{F,0}(chi(u, v)) - chi(u - 1, v)| on Q_U x B(0, r_big_U)
        def res_Fb(us, vs):
            Xs, Zs = eval_chi(us, vs)
            Xms, Zms = eval_chi([u - 1 for u in us], vs)
            fx, fz = eval_PF(Xs, Zs, False)
            return [a - b for a, b in zip(fx, Xms)], [a - b for a, b in zip(fz, Zms)]

        rFb_x, rFb_z = bound_rect_disk_cheb_dft(
            res_Fb, QU_a, QU_b, QU_y, pad, q_seg, 22, r_big_U, Rv_U, 24, Mpad_Fx, Mpad_Fz, 128)
        dFb_x = (rFb_x + eFx_b).abs_upper()
        dFb_z = (rFb_z + eFz_b).abs_upper()

        # Combine 3a, 3b, 3c via 1D Cauchy in v for |F_N(chi(u, v)) - chi(u-1, v)| on Q(delta_0, rho_0) x B(0, r_0).
        r0_a = frac_to_arb(r_0)
        rbU_a = frac_to_arb(r_big_U)
        q_r0 = r0_a / rbU_a
        c_fac = (q_r0 * q_r0) / (1 - q_r0)
        dFr0_x = (rF0_x + r0_a * rFv_x + rFb_x * c_fac + eFx_r0).abs_upper()
        dFr0_z = (rF0_z + r0_a * rFv_z + rFb_z * c_fac + eFz_r0).abs_upper()

        # 3d. Bound |P_{G,0}(chi(u, 0)) - chi(u + om, 0)| on Q_T
        def res_G0(us):
            ts = [u + u_sh_a for u in us]
            tps = [t + om for t in ts]
            (xt,) = eval_cheb1d_jet(xi_c, ts, 0)
            (et,) = eval_cheb1d_jet(et_c, ts, 0)
            (xtp,) = eval_cheb1d_jet(xi_c, tps, 0)
            (etp,) = eval_cheb1d_jet(et_c, tps, 0)
            gx, gz = eval_PG([t + a for t, a in zip(ts, xt)], et, False)
            return ([a - (tp + b) for a, tp, b in zip(gx, tps, xtp)],
                    [a - b for a, b in zip(gz, etp)])

        rG0_x, rG0_z = bound_rect_1d_cheb(
            res_G0, QT_a, QT_b, QT_y, pad, q_seg, 64, Mpad_Gx, Mpad_Gz, prec)
        dG0_x = (rG0_x + eGx_0).abs_upper()
        dG0_z = (rG0_z + eGz_0).abs_upper()

        # 3e. Bound |P_{G,0}(chi(u, v)) - chi(T_*(u, v))| on Q_T x B(0, r_big_T)
        def res_Gb(us, vs):
            Xs, Zs = eval_chi(us, vs)
            w0s = [2 * v / (1 + (1 - 2 * om * v).sqrt()) for v in vs]
            uts = [u + (om + w0) / (1 - om * w0) for u, w0 in zip(us, w0s)]
            Xts, Zts = eval_chi(uts, vs)
            gx, gz = eval_PG(Xs, Zs, False)
            return [a - b for a, b in zip(gx, Xts)], [a - b for a, b in zip(gz, Zts)]

        rGb_x, rGb_z = bound_rect_disk_cheb_dft(
            res_Gb, QT_a, QT_b, QT_y, pad, q_seg, 22, r_big_T, Rv_T, 24, Mpad_Gx, Mpad_Gz, 128)
        dGb_x = (rGb_x + eGx_b).abs_upper()
        dGb_z = (rGb_z + eGz_b).abs_upper()

        # 4. Pull residuals back through chi^{-1} = chi_2^{-1} o chi_1^{-1}
        # Also verify p lies in im(chi) on the exact target rectangle.
        def chi_inv_err(ua_a, ub_a, uy_a, r_v_a, dX, dZ, label):
            w_star = (arb(4) * r_v_a / 3).abs_upper()
            cw_star = (M_c * w_star).abs_upper()
            # Step 1: chi_1^{-1} exists on (R_1 + 1/4)_{-mu_xi}
            # |X' - (u_*' + 1/4)| <= mu_xi + dX, so need u_*' at distance > 2*mu_xi + dX from dR_1
            m1 = (cw_star + 2 * mu_xi + dX).abs_upper()
            require(ua_a - m1 > frac_to_arb(R1_a) and ub_a + m1 < frac_to_arb(R1_b)
                    and uy_a + m1 < frac_to_arb(R1_y), f"chi1_inv domain fail: {label}")
            du_p = (dX / (1 - th_xi)).abs_upper()
            dw_p = ((1 + th_xi) * (dZ + th_et * du_p)
                    + M_xi2 * du_p * w_star / (1 - th_xi)).abs_upper()
            # Step 2: chi_2^{-1} exists on (R_1)_{-M_c * r_w} x B(0, r_w)
            require(w_star + dw_p < r_w_a, f"chi2_inv w fail: {label}")
            m2 = (cw_star + du_p + M_c * r_w_a).abs_upper()
            require(ua_a - m2 > frac_to_arb(R1_a) and ub_a + m2 < frac_to_arb(R1_b)
                    and uy_a + m2 < frac_to_arb(R1_y), f"chi2_inv u fail: {label}")
            du = ((du_p + M_c * dw_p) / (1 - M_cp * r_w_a)).abs_upper()
            dv = ((1 + M_cp * r_w_a) * dw_p + M_cpp * r_w_a * r_w_a * du / 2).abs_upper()
            require(r_v_a + dv < r_chi_a, f"chi2_inv v < r_chi fail: {label}")
            return du.max(dv).abs_upper()

        # Check also chi(z) stays in chi(R_chi) for U_hat and T_hat:
        eps_U0 = chi_inv_err(frac_to_arb(QU_a - 1), frac_to_arb(QU_b - 1),
                             frac_to_arb(QU_y), arb(0), dF0_x, dF0_z, "U0")
        eps_Ur0 = chi_inv_err(frac_to_arb(-delta_0 - 1), frac_to_arb(delta_0 - 1),
                              frac_to_arb(rho_0), r0_a, dFr0_x, dFr0_z, "Ur0")
        sig_U = chi_inv_err(frac_to_arb(QU_a - 1), frac_to_arb(QU_b - 1),
                            frac_to_arb(QU_y), rbU_a, dFb_x, dFb_z, "Ub")
        eps_T0 = chi_inv_err(frac_to_arb(QT_a) + om, frac_to_arb(QT_b) + om,
                             frac_to_arb(QT_y), arb(0), dG0_x, dG0_z, "T0")
        rbT_a = frac_to_arb(r_big_T)
        ts_bT = tstar_shift_ub(r_big_T)
        sig_T = chi_inv_err(frac_to_arb(QT_a) + om - ts_bT, frac_to_arb(QT_b) + om + ts_bT,
                            frac_to_arb(QT_y) + ts_bT, rbT_a, dGb_x, dGb_z, "Tb")

        # 5. Lemma 5.2 (gluing + Moser area correction)
        h0_a = frac_to_arb(h_0)
        s0_a = frac_to_arb(s_0)
        q0_glue = (4 * eps_Ur0 / (h0_a * s0_a)).abs_upper()
        require(q0_glue <= arb(1) / 32, f"Lemma 5.2 q0 > 1/32: {fmt_ub(q0_glue)}")
        M_Phi = (20 * eps_Ur0 / h0_a).abs_upper()
        M_Phi0 = (2 * eps_U0 / h0_a).abs_upper()
        # Note: Phi on S_2 = S(delta_0 - 5 h_0, rho_0 - 5 h_0) x B(0, 2 s_0),
        # injective on S_3 = S(delta_0 - 6 h_0, rho_0 - 6 h_0) x B(0, s_0),
        # Phi^{-1} on S_4 = S(delta_0 - 7 h_0, rho_0 - 7 h_0) x B(0, 3 s_0 / 4).
        d2 = delta_0 - 5 * h_0   # 0.03
        r2_y = rho_0 - 5 * h_0   # 0.27
        d3 = delta_0 - 6 * h_0   # 0.02
        r3_y = rho_0 - 6 * h_0   # 0.26
        d4 = delta_0 - 7 * h_0   # 0.01
        r4_y = rho_0 - 7 * h_0   # 0.25
        # Verify Phi(S_2) subset Q_T x B(0, r_big_T) subset R_chi (for Theta on S_2)
        require(-1 - frac_to_arb(d2) - M_Phi > frac_to_arb(QT_a), "Phi(S2) L")
        require(frac_to_arb(d2) + M_Phi < frac_to_arb(QT_b), "Phi(S2) R")
        require(frac_to_arb(r2_y) + M_Phi < frac_to_arb(QT_y), "Phi(S2) Y")
        require(2 * s0_a + M_Phi < rbT_a, "Phi(S2) v")

        # 6. Bounds on T_*, T_hat, and T_2 = U_hat o T_hat + e_1
        # Exact derivatives of phi(v) = (om + w0)/(1 - om*w0) for |v| <= r_big_T:
        # w0 + (-om/2) w0^2 = v => (1 - om*w0) w0' = 1 => w0' = 1 / (1 - om*w0).
        # phi(v) = -1/om + (1 + om^2)/(om*(1 - om*w0))
        # => phi'(v) = (1 + om^2) * w0' / (1 - om*w0)^2 = (1 + om^2) / (1 - om*w0)^3.
        # => phi''(v) = 3 * om * (1 + om^2) / (1 - om*w0)^5.
        # Also (1 - om*w0) = sqrt(1 - 2*om*v), so |1 - om*w0| >= sqrt(1 - 2*om*|v|).
        s_min = (1 - 2 * om * rbT_a).sqrt()
        phi1_ub = (tau_0 / (s_min ** 3)).abs_upper()
        phi2_ub = (3 * om * tau_0 / (s_min ** 5)).abs_upper()

        # T_2 = U_hat o T_hat + e_1 is defined on QT2 x B(0, r_big_T) where
        # QT2 = [-om - 0.02, 0.02] x [-0.27, 0.27] subset Q_T:
        m_cau_u = arb(1) / 100  # 0.01 margin in u
        m_cau_v = rbT_a / 2     # 0.0075 margin in v
        # Check T_hat(QT2 x B(0, r_big_T)) subset Q_U x B(0, r_big_U):
        qt2_a = -om - arb(2) / 100
        qt2_b = arb(2) / 100
        qt2_y = arb(27) / 100
        require(qt2_a > frac_to_arb(QT_a) and qt2_b < frac_to_arb(QT_b)
                and qt2_y < frac_to_arb(QT_y), "QT2 not in QT")
        require(qt2_a + om - ts_bT - sig_T > frac_to_arb(QU_a), "T_hat(QT2) L")
        require(qt2_b + om + ts_bT + sig_T < frac_to_arb(QU_b), "T_hat(QT2) R")
        require(qt2_y + ts_bT + sig_T < frac_to_arb(QU_y), "T_hat(QT2) Y")
        require(rbT_a + sig_T < rbU_a, "T_hat(QT2) v")
        sig_T2 = (sig_T + sig_U).abs_upper()

        # Cauchy bounds on T_hat - T_* on (QT - m_cau_u) x B(0, rbT/2)
        # and on T_2 - T_* on (QT2 - m_cau_u) x B(0, rbT/2):
        # Note |d_u g| <= sig / m_u, |d_v g| <= sig / m_v,
        # |d_{uu} g| <= 2 sig / m_u^2, |d_{uv} g| <= sig / (m_u m_v), |d_{vv} g| <= 2 sig / m_v^2.
        m_min = m_cau_u.min(m_cau_v)
        d1_rem = (sig_T2 / m_min).abs_upper()
        d2_rem = (2 * sig_T2 / (m_min * m_min)).abs_upper()
        # Note sig_T <= sig_T2, so both T_hat and T_2 satisfy:
        # |d_j T_i| <= max(1, phi1_ub) + d1_rem, |d_{jk} T_i| <= phi2_ub + d2_rem,
        # l_inf Lipschitz constant L_T <= (1 + phi1_ub) + 2 * d1_rem.
        L_T = (1 + phi1_ub + 2 * d1_rem).abs_upper()
        # Also at v = 0, |d_v T_1(u, 0) - tau_0| <= sig_T2 / rbT_a (full radius rbT_a.)
        dtau_T = (sig_T2 / rbT_a).abs_upper()

        # 7. Glued cylinder map F on {|Im u| < rho_F} x B(0, r_F)
        dF_g = h_0 / 2          # 0.005
        rho_F = rho_0 - 8 * h_0 # 0.24
        r_F = s_0 / 4           # 0.000015625
        dF_a = frac_to_arb(dF_g)
        rhoF_a = frac_to_arb(rho_F)
        rF_a = frac_to_arb(r_F)
        d3_a = frac_to_arb(d3); r3y_a = frac_to_arb(r3_y)
        d4_a = frac_to_arb(d4); r4y_a = frac_to_arb(r4_y)
        r4_v = 3 * s0_a / 4

        # Check Phi(A_1), A_1 in (QT - m_cau_u) x B(0, rbT/2)
        # and Phi(A_2), A_2 in (QT2 - m_cau_u) x B(0, rbT/2)
        require(rF_a + M_Phi < rbT_a / 2, "Phi(A) v not in rbT/2")
        require(-1 - dF_a - M_Phi > frac_to_arb(QT_a) + m_cau_u, "Phi(A1) L")
        require(-om + dF_a + M_Phi < frac_to_arb(QT_b) - m_cau_u, "Phi(A1) R")
        require(rhoF_a + M_Phi < frac_to_arb(QT_y) - m_cau_u, "Phi(A1) Y")
        require(-om - dF_a - M_Phi > qt2_a + m_cau_u, "Phi(A2) L")
        require(dF_a + M_Phi < qt2_b - m_cau_u, "Phi(A2) R")
        require(rhoF_a + M_Phi < qt2_y - m_cau_u, "Phi(A2) Y")
        # Check A_1, A_2 in S_3 (and Q(dF_g) in Q(d3))
        require(dF_a < d3_a and rhoF_a < r3y_a and rF_a < s0_a, "A not in S_3")

        # Tight bound on |T_hat(z') - (z'_1 + om, z'_2)| for |z'_2| <= rF_a + M_Phi:
        # Note T_hat(u, v) = T_hat(u, 0) + int_0^1 d_v T_hat(u, t v) v dt.
        rv_p = (rF_a + M_Phi).abs_upper()
        dv_T_1 = (phi1_ub + d1_rem).abs_upper()
        dv_T_2 = (1 + d1_rem).abs_upper()
        # On A_1: T_hat(Phi(z)) in S_4
        sh1_u = (M_Phi + eps_T0 + dv_T_1 * rv_p).abs_upper()
        sh1_v = (eps_T0 + dv_T_2 * rv_p).abs_upper()
        require(-1 - dF_a + om - sh1_u > -1 - d4_a, "T_hat(Phi(A1)) L")
        require(dF_a + sh1_u < d4_a, "T_hat(Phi(A1)) R")
        require(rhoF_a + sh1_u < r4y_a, "T_hat(Phi(A1)) Y")
        require(sh1_v < r4_v, "T_hat(Phi(A1)) v")

        # On A_2: T_2(u, 0) - (u + om, 0) = U_hat(T_hat(u, 0)) + e_1 - (u + om, 0)
        # Need |U_hat(T_hat(u, 0)) - U_hat(u + om, 0)|: bound L_U on (QU - 0.01) x B(0, rbU/2)
        L_U = (1 + 2 * sig_U / m_cau_u.min(rbU_a / 2)).abs_upper()
        # Check T_hat(u, 0) and (u + om, 0) in (QU - 0.01) x B(0, rbU/2) for u in A_2 (even Phi(A_2)_1):
        require(-dF_a - M_Phi - eps_T0 > frac_to_arb(QU_a) + m_cau_u, "T_hat(A2,0) L")
        require(om + dF_a + M_Phi + eps_T0 < frac_to_arb(QU_b) - m_cau_u, "T_hat(A2,0) R")
        require(rhoF_a + M_Phi + eps_T0 < frac_to_arb(QU_y) - m_cau_u, "T_hat(A2,0) Y")
        require(eps_T0 < rbU_a / 2, "eps_T0 < rbU/2")
        eps_T2_0 = (eps_U0 + L_U * eps_T0).abs_upper()
        # U_hat(T_hat(Phi(z))) = T_2(Phi(z)) - e_1 in S_4
        sh2_u = (M_Phi + eps_T2_0 + dv_T_1 * rv_p).abs_upper()
        sh2_v = (eps_T2_0 + dv_T_2 * rv_p).abs_upper()
        require(-1 - dF_a - sh2_u > -1 - d4_a, "UT(Phi(A2)) L")
        require(om - 1 + dF_a + sh2_u < d4_a, "UT(Phi(A2)) R")
        require(rhoF_a + sh2_u < r4y_a, "UT(Phi(A2)) Y")
        require(sh2_v < r4_v, "UT(Phi(A2)) v")

        # Overlap A_1 cap A_2: w = Phi^{-1}(T_hat(Phi(z))) has w in Q(d3, r3_y) x B(0, s_0)
        # so w - e_1 in S_3.
        require(dF_a + sh1_u + M_Phi < d3_a, "overlap w in Q(d3)")
        require(rhoF_a + sh1_u + M_Phi < r3y_a, "overlap w y")
        require(sh1_v + M_Phi < s0_a, "overlap w v")

        # Periodicity Q(dF_g, rho_F) x B(0, r_F): Phi(z) in Q(delta_0, rho_0) x B(0, r_0)
        # and U_hat(Phi(z)) = Phi(z - e_1) in Q_T x B(0, r_big_T) (already checked since z - e_1 in A_1.)
        # and T_hat(Phi(z)) in Q_U x B(0, r_big_U) (already checked since z in A_2.).
        require(dF_a + M_Phi < frac_to_arb(delta_0), "periodicity Phi(z) in Q0")
        require(rF_a + M_Phi < r0_a, "periodicity Phi(z) v in r0")
        # Also for v = 0 error: check Phi(u + om, 0) in S_4 on A_1, Phi(u + om - 1, 0) in S_4 on A_2
        require(dF_a + M_Phi0 < d4_a and rhoF_a + M_Phi0 < r4y_a and M_Phi0 < r4_v, "Phi(u+om,0) in S4")

        # Initial KAM error E_0(u) = F(u, 0) - (u + om, 0) on {|Im u| < rho_F}:
        # On A_1: |F(u,0) - (u+om,0)| <= 2 * |T_hat(Phi(u,0)) - Phi(u+om,0)|
        #   <= 2 * (L_T * M_Phi0 + eps_T0 + M_Phi0) = 2 * ((1 + L_T) * M_Phi0 + eps_T0).
        # On A_2: same with eps_T2_0 (note eps_T0 <= eps_T2_0 since L_U >= 1).
        E0_ub = (2 * ((1 + L_T) * M_Phi0 + eps_T0.max(eps_T2_0))).abs_upper()

        # Bounds on F - T_hat (on A_1) and F - T_2 (on A_2): <= (1 + L_T) * M_Phi
        diff_F = ((1 + L_T) * M_Phi).abs_upper()
        # Shrink to {|Im u| < rho_*} x B(0, r_*) with u-margin dF_g/2, W-margin r_F/2:
        mu_F = dF_a / 2
        mv_F = rF_a / 2
        rho_star = rhoF_a - mu_F
        r_star = rF_a - mv_F
        mf_min = mu_F.min(mv_F)
        d1_F_diff = (diff_F / mf_min).abs_upper()
        d2_F_diff = (2 * diff_F / (mf_min * mf_min)).abs_upper()
        # Note: for d_W F_1(u, 0) we can use full radius r_F (still mv_F is plenty.)
        dtau_F = (dtau_T + diff_F / rF_a).abs_upper()
        D1 = (arb(1).max(phi1_ub) + d1_rem + d1_F_diff).abs_upper()
        D2 = (phi2_ub + d2_rem + d2_F_diff).abs_upper()

        # 8. Self-contained 2D analytic KAM theorem checks.
        require(D1 >= arb(1), "KAM: D1 < 1")
        require(dtau_F <= arb(1) / 4, f"KAM: |d_W F_1(u,0) - tau_0| = {fmt_ub(dtau_F)} > 1/4")
        rho_kam = rho_star - arb(1) / 100
        require(rho_kam > arb(0), "KAM: rho_kam <= 0")
        delta_kam = rho_kam / 8
        require(delta_kam <= arb(1) / 4, "KAM: delta_kam > 1/4")
        C_kam = (D1 ** 4 * (1 + 18 * D2)).abs_upper()
        q0_kam = (256 * C_kam * E0_ub / (delta_kam ** 8)).abs_upper()
        require(q0_kam <= arb(1) / 2, f"KAM: q0_kam = {fmt_ub(q0_kam)} > 1/2")
        K_disp = (6 * D1 * D1 * E0_ub / (delta_kam ** 4)).abs_upper()
        require(K_disp < r_star, f"KAM: K_disp={fmt_ub(K_disp)} >= r_star={fmt_ub(r_star)}")
        require(D2 * K_disp <= arb(1) / 4, f"KAM: D2*K_disp={fmt_ub(D2*K_disp)} > 1/4")
        require(rho_kam + K_disp <= rho_star, f"KAM: rho_kam + K_disp > rho_star")

        dt = time.monotonic_ns() - t0
        info = {
            "t_fit": t_fit,
            "t_tot": dt,
            "mu_xi": fmt_ub(mu_xi), "th_xi": fmt_ub(th_xi), "M_xi2": fmt_ub(M_xi2),
            "mu_et": fmt_ub(mu_et), "th_et": fmt_ub(th_et),
            "M_c": fmt_ub(M_c), "M_cp": fmt_ub(M_cp), "M_cpp": fmt_ub(M_cpp),
            "eF0": (fmt_ub(eFx_0), fmt_ub(eFz_0)),
            "eFr0": (fmt_ub(eFx_r0), fmt_ub(eFz_r0)),
            "eFb": (fmt_ub(eFx_b), fmt_ub(eFz_b)),
            "eG0": (fmt_ub(eGx_0), fmt_ub(eGz_0)),
            "eGb": (fmt_ub(eGx_b), fmt_ub(eGz_b)),
            "L_T": fmt_ub(L_T), "L_U": fmt_ub(L_U), "eps_T2_0": fmt_ub(eps_T2_0),
            "D2_Kdisp": fmt_ub(D2 * K_disp),
            "r_star_f": r_F / 2,
            "rho_star_f": rho_F - dF_g / 2,
            "rho_kam_f": rho_F - dF_g / 2 - Fraction(1, 100),
            "delta_kam_f": (rho_F - dF_g / 2 - Fraction(1, 100)) / 8,
            "rxF_p": rxF_p, "rzF_p": rzF_p, "rxG_p": rxG_p, "rzG_p": rzG_p,
            "rF0": (fmt_ub(rF0_x), fmt_ub(rF0_z)),
            "rFv": (fmt_ub(rFv_x), fmt_ub(rFv_z)),
            "rFb": (fmt_ub(rFb_x), fmt_ub(rFb_z)),
            "rG0": (fmt_ub(rG0_x), fmt_ub(rG0_z)),
            "rGb": (fmt_ub(rGb_x), fmt_ub(rGb_z)),
            "eps_U0": fmt_ub(eps_U0), "eps_Ur0": fmt_ub(eps_Ur0), "sig_U": fmt_ub(sig_U),
            "eps_T0": fmt_ub(eps_T0), "sig_T": fmt_ub(sig_T),
            "q0_glue": fmt_ub(q0_glue), "M_Phi": fmt_ub(M_Phi), "M_Phi0": fmt_ub(M_Phi0),
            "E0": fmt_ub(E0_ub), "D1": fmt_ub(D1), "D2": fmt_ub(D2), "dtau_F": fmt_ub(dtau_F),
            "C_kam": fmt_ub(C_kam), "q0_kam": fmt_ub(q0_kam),
            "K_disp": fmt_ub(K_disp), "r_star": fmt_ub(r_star),
            "rxF_0": rxF_0, "rzF_0": rzF_0, "rxG_0": rxG_0, "rzG_0": rzG_0,
        }
    return info


# ---------------------------------------------------------------------------
# Main driver
# ---------------------------------------------------------------------------

def choose_M(R_f, digits_f):
    mx = max(24, ceil_log_ratio(digits_f + 3, R_f[0]) + 1)
    mz = max(14, ceil_log_ratio(digits_f + 3, R_f[1]) + 1)
    return mx, mz


def next_schedule(res4_f, dF, dG, RF, RG):
    """Choose next step's exact rational (dF_new, dG_new, RF_new, RG_new)
    along a conservative ladder (advancing at most one rung per step)."""
    dF_wide = (Fraction(1, 10), Fraction(1, 1), Fraction(-2, 25), Fraction(2, 25))
    dG_wide = (Fraction(-19, 20), Fraction(2, 5), Fraction(-2, 25), Fraction(2, 25))
    ar = abs(res4_f)
    if ar >= Fraction(235, 1000):
        return dF, dG, RF, RG
    if ar >= Fraction(5, 100) or dF != dF_wide:
        return dF_wide, dG_wide, (Fraction(3, 1), Fraction(16, 1)), (Fraction(11, 5), Fraction(16, 1))
    if ar >= Fraction(5, 1000) or RG[0] < Fraction(14, 5):
        return dF_wide, dG_wide, (Fraction(4, 1), Fraction(18, 1)), (Fraction(14, 5), Fraction(18, 1))
    ladder = [
        ((Fraction(5, 1), Fraction(20, 1)), (Fraction(7, 2), Fraction(20, 1))),
        ((Fraction(8, 1), Fraction(24, 1)), (Fraction(11, 2), Fraction(24, 1))),
        ((Fraction(15, 1), Fraction(32, 1)), (Fraction(10, 1), Fraction(32, 1))),
        ((Fraction(30, 1), Fraction(40, 1)), (Fraction(20, 1), Fraction(40, 1))),
    ]
    for rfn, rgn in ladder:
        if RG[0] < rgn[0]:
            return dF_wide, dG_wide, rfn, rgn
    return dF_wide, dG_wide, ladder[-1][0], ladder[-1][1]


def run_verification(K_f, n_steps, B, d0, jobs=1):
    flint.ctx.threads = 1
    t_start = time.monotonic_ns()
    require(K_f >= 0, "K must be nonnegative")
    require(n_steps >= 1 and B >= 128 and d0 >= 20, "invalid parameters")
    require(jobs in (1, 2), "jobs must be 1 or 2")

    n0 = 6
    fib = fibonacci_list(n0 + 3 * n_steps + 2)
    print(f"PC-090617 verifier: K = {K_f.numerator}/{K_f.denominator}, "
          f"n0 = {n0}, steps = {n_steps} (N = {n0 + 3 * n_steps}), "
          f"B = {B}, d0 = {d0}, jobs = {jobs}, python = {sys.version_info[0]}.{sys.version_info[1]}.{sys.version_info[2]}, python-flint = {flint.__version__}",
          flush=True)

    # Stage 1: Base pair at n0 = 6
    lam0 = choose_lambda0_heuristic(n0, K_f)
    require(lam0[3] != 0 and lam0[4] != 0, "Lambda_0 degenerate")
    print(f"Lambda_0 (exact dyadic): z0={lam0[0]} c2={lam0[1]} c4={lam0[2]} "
          f"a0={lam0[3]} b0={lam0[4]}", flush=True)

    dF = (Fraction(1, 4), Fraction(9, 10), Fraction(-2, 25), Fraction(2, 25))
    dG = (Fraction(-9, 10), Fraction(7, 20), Fraction(-2, 25), Fraction(2, 25))
    RF = (Fraction(19, 5), Fraction(16, 1))
    RG = (Fraction(12, 5), Fraction(16, 1))
    d0_f = Fraction(d0)
    MF = choose_M(RF, d0_f)
    MG = choose_M(RG, d0_f)

    t1 = time.monotonic_ns()
    hfx, hfz, nlF, mdF = certify_base_torus(
        fib[n0 - 1], fib[n0], K_f, lam0, dF, RF[0], RF[1],
        nx0=32, nz0=32, H_cap_x=20, H_cap_z=60)
    hgx, hgz, nlG, mdG = certify_base_torus(
        fib[n0], fib[n0 + 1], K_f, lam0, dG, RG[0], RG[1],
        nx0=32, nz0=32, H_cap_x=20, H_cap_z=80)
    HF = (hfx, hfz)
    HG = (hgx, hgz)
    (Fm, t3fx, t3fz), (Gm, t3gx, t3gz) = build_base_pair(
        n0, K_f, lam0, dF, dG, RF, RG, MF, MG, B, d0_f + 4)
    with flint.ctx.workprec(128):
        t2fx = cheb_trunc_err_2d(HF[0], RF[0], RF[1], MF[0], MF[1])
        t2fz = cheb_trunc_err_2d(HF[1], RF[0], RF[1], MF[0], MF[1])
        t2gx = cheb_trunc_err_2d(HG[0], RG[0], RG[1], MG[0], MG[1])
        t2gz = cheb_trunc_err_2d(HG[1], RG[0], RG[1], MG[0], MG[1])
        epsF = ((t2fx + t3fx).abs_upper(), (t2fz + t3fz).abs_upper())
        epsG = ((t2gx + t3gx).abs_upper(), (t2gz + t3gz).abs_upper())
    dt_base = (time.monotonic_ns() - t1 + 50_000_000) // 100_000_000
    print(f"[n={n0:2d}] {dt_base//10}.{dt_base%10}s MF={MF} MG={MG} "
          f"HF=({fmt_ub(HF[0],3)},{fmt_ub(HF[1],3)})[{nlF},d{mdF}] "
          f"HG=({fmt_ub(HG[0],3)},{fmt_ub(HG[1],3)})[{nlG},d{mdG}] "
          f"epsF=({fmt_ub(epsF[0],3)},{fmt_ub(epsF[1],3)}) "
          f"epsG=({fmt_ub(epsG[0],3)},{fmt_ub(epsG[1],3)})", flush=True)

    # Stage 2: R^3 renormalization steps
    ctx = mp.get_context("fork")
    pool = ctx.Pool(processes=jobs) if jobs > 1 else None
    try:
        n = n0
        for step in range(1, n_steps + 1):
            ts = time.monotonic_ns()
            Bk, res4_f = choose_Bk_heuristic(Fm, Gm)
            require(Bk[0] != 0 and Bk[1] != 0, f"step {step}: degenerate B_k")
            dF_new, dG_new, RF_new, RG_new = next_schedule(res4_f, dF, dG, RF, RG)
            td_f = max(Fraction(32), d0_f - Fraction(21, 10) * step)
            MF_new = choose_M(RF_new, td_f)
            MG_new = choose_M(RG_new, td_f)

            # 2a. Outer-torus check (certifies both exact and polynomial maps)
            to0 = time.monotonic_ns()
            rxF = make_inner_radii(RF[0], 7, Fraction(85, 100))
            rzF = make_inner_radii(RF[1], 7, Fraction(80, 100))
            rxG = make_inner_radii(RG[0], 8, Fraction(87, 100))
            rzG = make_inner_radii(RG[1], 7, Fraction(80, 100))
            mxF0 = min(Fm.Mx, 52); mzF0 = min(Fm.Mz, 20)
            mxG0 = min(Gm.Mx, 76); mzG0 = min(Gm.Mz, 26)
            cap_x = 40 if RF_new[0] <= 10 else 100
            cap_z = 180
            # Always split i in [0, 16) and [16, 32) so jobs=1 and jobs=2 are bit-identical.
            f_pack = (Fm.cx, Fm.cz, Fm.dom, Fm.B,
                      _arb_to_me(epsF[0]), _arb_to_me(epsF[1]),
                      _arb_to_me(HF[0]), _arb_to_me(HF[1]),
                      RF[0], RF[1], rxF, rzF, mxF0, mzF0)
            g_pack = (Gm.cx, Gm.cz, Gm.dom, Gm.B,
                      _arb_to_me(epsG[0]), _arb_to_me(epsG[1]),
                      _arb_to_me(HG[0]), _arb_to_me(HG[1]),
                      RG[0], RG[1], rxG, rzG, mxG0, mzG0)
            def run_torus(word, dom_n, R_n):
                tasks = [
                    (word, f_pack, g_pack, dom_n, R_n[0], R_n[1], Bk,
                     32, 32, 0, 16, cap_x, cap_z, 10, 12000, 96),
                    (word, f_pack, g_pack, dom_n, R_n[0], R_n[1], Bk,
                     32, 32, 16, 32, cap_x, cap_z, 10, 12000, 96),
                ]
                if pool is not None and jobs > 1:
                    r0, r1 = pool.map(_worker_r3_torus, tasks)
                else:
                    r0, r1 = _worker_r3_torus(tasks[0]), _worker_r3_torus(tasks[1])
                require(r0[4] + r1[4] == Fraction(2), f"torus {word} area mismatch")
                with flint.ctx.workprec(128):
                    hx = _me_to_arb(r0[0]).max(_me_to_arb(r1[0])).abs_upper()
                    hz = _me_to_arb(r0[1]).max(_me_to_arb(r1[1])).abs_upper()
                return hx, hz, r0[2] + r1[2], max(r0[3], r1[3])
            hfx, hfz, nlF, mdF = run_torus("GFG", dF_new, RF_new)
            hgx, hgz, nlG, mdG = run_torus("GFGFG", dG_new, RG_new)
            HF_new = (hfx, hfz)
            HG_new = (hgx, hgz)
            to1 = time.monotonic_ns()

            # 2b. Real-box Term 1
            rmF = RealChebModel(Fm, 28, 12, prec=96)
            rmG = RealChebModel(Gm, 28, 12, prec=96)
            t1fx, t1fz, rnlF = certify_real_term1(
                "GFG", rmF, rmG, epsF, epsG, dF_new, Bk, nx0=64, nz0=16, prec=96)
            t1gx, t1gz, rnlG = certify_real_term1(
                "GFGFG", rmF, rmG, epsF, epsG, dG_new, Bk, nx0=64, nz0=16, prec=96)
            tr1 = time.monotonic_ns()

            # 2c. Fixed-point evaluation + DCT-II + rounding/pruning (Term 3)
            (Fm_new, t3fx, t3fz), (Gm_new, t3gx, t3gz) = step_r3_fixed(
                Fm, Gm, dF_new, dG_new, RF_new, RG_new, MF_new, MG_new,
                Bk, B, td_f + 4, pool=pool, jobs=jobs)
            tc1 = time.monotonic_ns()

            # 2d. Combine Term 1 + Term 2 + Term 3
            with flint.ctx.workprec(128):
                t2fx = cheb_trunc_err_2d(HF_new[0], RF_new[0], RF_new[1], MF_new[0], MF_new[1])
                t2fz = cheb_trunc_err_2d(HF_new[1], RF_new[0], RF_new[1], MF_new[0], MF_new[1])
                t2gx = cheb_trunc_err_2d(HG_new[0], RG_new[0], RG_new[1], MG_new[0], MG_new[1])
                t2gz = cheb_trunc_err_2d(HG_new[1], RG_new[0], RG_new[1], MG_new[0], MG_new[1])
                epsF_new = ((t1fx + t2fx + t3fx).abs_upper(), (t1fz + t2fz + t3fz).abs_upper())
                epsG_new = ((t1gx + t2gx + t3gx).abs_upper(), (t1gz + t2gz + t3gz).abs_upper())
            require(all(v.is_finite() for v in epsF_new + epsG_new), "non-finite eps")

            n += 3
            def d10(a, b):
                v = (b - a + 50_000_000) // 100_000_000
                return f"{v//10}.{v%10}"
            print(f"[n={n:2d}] {d10(ts,tc1)}s (out {d10(to0,to1)}/r {d10(to1,tr1)}/ev {d10(tr1,tc1)}) "
                  f"dom={'W' if dF_new[0] == Fraction(1, 10) else 'C'} res4~{fmt_frac_approx(res4_f,3)} "
                  f"RF=({RF_new[0]},{RF_new[1]}) RG=({RG_new[0]},{RG_new[1]}) "
                  f"MF={MF_new} MG={MG_new} "
                  f"HF=({fmt_ub(HF_new[0],3)},{fmt_ub(HF_new[1],3)})[{nlF},d{mdF}] "
                  f"HG=({fmt_ub(HG_new[0],3)},{fmt_ub(HG_new[1],3)})[{nlG},d{mdG}] "
                  f"rl=({rnlF},{rnlG}) "
                  f"epsF=({fmt_ub(epsF_new[0],3)},{fmt_ub(epsF_new[1],3)}) "
                  f"epsG=({fmt_ub(epsG_new[0],3)},{fmt_ub(epsG_new[1],3)})",
                  flush=True)
            print(f"       B_{step-1}: lam={Bk[0]} mu={Bk[1]} s={Bk[2]} q={Bk[3]}", flush=True)
            Fm, Gm = Fm_new, Gm_new
            dF, dG = dF_new, dG_new
            RF, RG = RF_new, RG_new
            HF, HG = HF_new, HG_new
            epsF, epsG = epsF_new, epsG_new
    finally:
        if pool is not None:
            pool.close()
            pool.join()

    # Stage 3: Endgame
    print(f"[Stage 3] Endgame at N = {n} (F_N ~ F_0^{fib[n-1]} G_0^{fib[n]}, "
          f"G_N ~ F_0^{fib[n]} G_0^{fib[n+1]})...", flush=True)
    info = certify_endgame(Fm, Gm, epsF, epsG, HF, HG, RF, RG)
    dt_e = (info["t_tot"] + 50_000_000) // 100_000_000
    print(f"  endgame time: {dt_e//10}.{dt_e%10}s", flush=True)
    print(f"  chi bounds on R_1: mu_xi<={info['mu_xi']} th_xi<={info['th_xi']} "
          f"M_xi''<={info['M_xi2']} mu_eta<={info['mu_et']} th_eta<={info['th_et']} "
          f"M_c<={info['M_c']} M_c'<={info['M_cp']} M_c''<={info['M_cpp']}", flush=True)
    print(f"  inner ellipses: rF0=({info['rxF_0']},{info['rzF_0']}) "
          f"rG0=({info['rxG_0']},{info['rzG_0']}) "
          f"rFp=({info['rxF_p']},{info['rzF_p']}) rGp=({info['rxG_p']},{info['rzG_p']})", flush=True)
    print(f"  eta_F(0)<={info['eF0']} eta_F(r0)<={info['eFr0']} eta_F(b)<={info['eFb']} "
          f"eta_G(0)<={info['eG0']} eta_G(b)<={info['eGb']}", flush=True)
    print(f"  poly res: rF0<={info['rF0']} rFv<={info['rFv']} rFb<={info['rFb']} "
          f"rG0<={info['rG0']} rGb<={info['rGb']}", flush=True)
    print(f"  straightened: eps_U0<={info['eps_U0']} eps_Ur0<={info['eps_Ur0']} "
          f"sig_U<={info['sig_U']} eps_T0<={info['eps_T0']} sig_T<={info['sig_T']} "
          f"L_T<={info['L_T']} L_U<={info['L_U']} eps_T2_0<={info['eps_T2_0']}", flush=True)
    print(f"  gluing (Lemma 5.2): q0_glue<={info['q0_glue']} (<= 1/32) "
          f"M_Phi<={info['M_Phi']} M_Phi0<={info['M_Phi0']}", flush=True)
    print(f"  glued F (Prop 5.3): rho_star={info['rho_star_f']} r_star={info['r_star_f']} "
          f"E0<={info['E0']} D1<={info['D1']} D2<={info['D2']} "
          f"|d_W F_1(u,0)-tau_0|<={info['dtau_F']} (<= 1/4)", flush=True)
    print(f"  KAM (Thm 6.2): rho_kam={info['rho_kam_f']} delta_kam={info['delta_kam_f']} "
          f"C_kam<={info['C_kam']} q0_kam<={info['q0_kam']} (<= 1/2) "
          f"kappa<={info['K_disp']} (< r_star={info['r_star_f']}) "
          f"D2*kappa<={info['D2_Kdisp']} (<= 1/4)", flush=True)
    dt_all = (time.monotonic_ns() - t_start + 50_000_000) // 100_000_000
    print(f"Total elapsed: {dt_all//10}.{dt_all%10}s", flush=True)


def main():
    ap = argparse.ArgumentParser(description="Rigorous verifier for PC-090617 lower bound.")
    ap.add_argument("--K", default="4858177/5000000", help="Exact rational K (default 4858177/5000000 = 0.9716354)")
    ap.add_argument("--steps", type=int, default=16, help="Number of R^3 steps from n0=6")
    ap.add_argument("--bits", type=int, default=320, help="Fixed-point fractional bits B")
    ap.add_argument("--d0", type=int, default=68, help="Initial target Chebyshev precision in decimal digits")
    ap.add_argument("--jobs", type=int, default=2, choices=(1, 2), help="Worker processes (1 or 2)")
    args = ap.parse_args()
    try:
        K_f = Fraction(args.K)
        run_verification(K_f, args.steps, args.bits, args.d0, jobs=args.jobs)
    except Exception as exc:
        print(f"FAILED: {type(exc).__name__}: {exc}", flush=True)
        print("NOT VERIFIED", flush=True)
        sys.exit(1)
    print("VERIFIED", flush=True)


if __name__ == "__main__":
    main()
