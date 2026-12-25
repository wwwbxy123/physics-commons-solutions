"""Standalone interval-arithmetic verifier for PC-90831, partial item 3.

Verifies a binary-space-partition (BSP) box cover of [-1, 1] x [1/20, 100]
for every Pade type [p/q] with p >= 0, q >= 0, p + q <= 10 (66 types),
proving that for the conformal-map family U = c w / ((1 - w)(1 - s w))
evaluated at U = 6 (unique branch w_* in (0, 1)), at least 3 of the 27
'tilt' instances in dev.json fail the 20% relative-error test on channel 'd'
(hence at most 24 of 27 count, strictly fewer than 25 of 27).

Dependencies: Python 3 standard library and python-flint (arb, arb_mat).
Usage: python3 -I -B -W error verify.py
"""
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import sys

from flint import arb, arb_mat, ctx

EXPECTED_DEV_SHA256 = (
    "575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620"
)
EXPECTED_DEV_BYTES = 73758
PREC = 192
MAX_ORDER = 10
NUM_TILT = 27
NUM_RECT = 27
MIN_WITNESSES = 3

S_MIN = Fraction(-1, 1)
S_MAX = Fraction(1, 1)
C_MIN = Fraction(1, 20)
C_MAX = Fraction(100, 1)
EXPECTED_AREA = (S_MAX - S_MIN) * (C_MAX - C_MIN)  # 1999/10

VALID_MODES = frozenset({"WA", "TA", "ZA", "ZLA", "ZI", "ZLI", "YA", "YS"})

ctx.prec = PREC

ZERO = arb(0)
ONE = arb(1)
HALF = arb(1) / 2
SIX = arb(6)
TWELVE = arb(12)
U_M11 = arb(-1).union(arb(1))
U_01 = arb(0).union(arb(1))
A_ZERO = (ZERO, ZERO, ZERO)
A_ONE = (ONE, ZERO, ZERO)

COMB = [[math.comb(n, k) for k in range(25)] for n in range(25)]


class VerificationError(RuntimeError):
    """Raised whenever any certificate or soundness check fails."""


def require(cond, msg):
    if not cond:
        raise VerificationError(msg)


def _one_plus_y_pow(exp, max_deg=MAX_ORDER):
    out = [0] * (max_deg + 1)
    if exp >= 0:
        for j in range(min(exp, max_deg) + 1):
            out[j] = math.comb(exp, j)
    else:
        dd = -exp
        for j in range(max_deg + 1):
            out[j] = (-1 if (j & 1) else 1) * math.comb(dd + j - 1, j)
    return out


OPY = {e: _one_plus_y_pow(e, MAX_ORDER) for e in range(-MAX_ORDER, MAX_ORDER + 1)}


def fr_to_arb(fr):
    return arb(fr.numerator) / arb(fr.denominator)


def arb_ipow(x, k):
    """Integer power of an arb ball via repeated multiplication.

    Avoids arb.__pow__, which returns nan on zero-centered balls such as
    arb(0, 1) ** 2 in python-flint 0.9.0.
    """
    if k == 0:
        return ONE
    if k < 0:
        return ONE / arb_ipow(x, -k)
    res = ONE
    base = x
    n = k
    while n > 0:
        if n & 1:
            res = res * base
        n >>= 1
        if n:
            base = base * base
    return res


def sq_nonneg(x):
    """Rigorous enclosure of {t^2 : t in x} for a finite arb ball x."""
    if not x.is_finite():
        raise VerificationError("non-finite ball in sq_nonneg")
    if x >= 0 or x <= 0:
        return x * x
    bound = abs(x.mid()) + x.rad()
    return ZERO.union(bound * bound)


def iv_pow(x0, x1, k):
    """Rigorous enclosure of {t^k : t in [a, b]} given a in x0, b in x1, a <= b."""
    if not (x0.is_finite() and x1.is_finite()):
        raise VerificationError("non-finite endpoint in iv_pow")
    if k == 0:
        return ONE
    if k > 0:
        u = arb_ipow(x0, k).union(arb_ipow(x1, k))
        if (k & 1) == 0 and not (x0 >= 0) and not (x1 <= 0):
            u = u.union(ZERO)
        return u
    if not ((x0 > 0 and x1 > 0) or (x0 < 0 and x1 < 0)):
        raise VerificationError("negative exponent in iv_pow on interval meeting 0")
    kk = -k
    return (ONE / arb_ipow(x0, kk)).union(ONE / arb_ipow(x1, kk))


# Two-variable affine-ball arithmetic: (x0, x1, x2) represents
# {u0 + u1*e1 + u2*e2 : u_i in x_i} for fixed (e1, e2) in [-1, 1]^2.
def a_is_zero(x):
    return x[0].is_zero() and x[1].is_zero() and x[2].is_zero()


def a_add(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def a_sub(x, y):
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2])


def a_smul(x, k):
    return (x[0] * k, x[1] * k, x[2] * k)


def a_mul(x, y):
    x0, x1, x2 = x
    y0, y1, y2 = y
    z0 = x0 * y0
    if not (x1.is_zero() or y1.is_zero()):
        z0 = z0 + (x1 * y1) * U_01
    if not (x2.is_zero() or y2.is_zero()):
        z0 = z0 + (x2 * y2) * U_01
    c12 = x1 * y2 + x2 * y1
    if not c12.is_zero():
        z0 = z0 + c12 * U_M11
    return (z0, x0 * y1 + x1 * y0, x0 * y2 + x2 * y0)


def a_sq(x):
    x0, x1, x2 = x
    z0 = sq_nonneg(x0)
    if not x1.is_zero():
        z0 = z0 + sq_nonneg(x1) * U_01
    if not x2.is_zero():
        z0 = z0 + sq_nonneg(x2) * U_01
    if not (x1.is_zero() or x2.is_zero()):
        z0 = z0 + (2 * x1 * x2) * U_M11
    tx0 = 2 * x0
    return (z0, tx0 * x1, tx0 * x2)


def a_inv(x):
    """Exact identity: 1/(m+t) = 1/m - t/m^2 + t^2 / (m^2 (m+t))."""
    x0, x1, x2 = x
    m = x0.mid()
    if not (m.is_finite() and m.is_exact()) or m.is_zero():
        raise VerificationError("a_inv invalid midpoint")
    d0 = x0 - m
    t_iv = d0 + x1 * U_M11 + x2 * U_M11
    x_iv = m + t_iv
    if not x_iv.is_finite() or x_iv.contains(0):
        raise VerificationError("a_inv enclosure contains 0")
    im = ONE / m
    im2 = im * im
    rem = sq_nonneg(t_iv) * im2 / x_iv
    return (im - d0 * im2 + rem, -x1 * im2, -x2 * im2)


def a_sqrt(x):
    """Exact identity: sqrt(m+t) = sqrt(m) + t/(2 sqrt(m)) - t^2/(2 sqrt(m) (sqrt(m+t)+sqrt(m))^2)."""
    x0, x1, x2 = x
    m = x0.mid()
    if not (m.is_finite() and m.is_exact() and m > 0):
        raise VerificationError("a_sqrt non-positive midpoint")
    d0 = x0 - m
    t_iv = d0 + x1 * U_M11 + x2 * U_M11
    x_iv = m + t_iv
    if not (x_iv.is_finite() and x_iv > 0):
        raise VerificationError("a_sqrt enclosure not strictly positive")
    sm = m.sqrt()
    s_iv = x_iv.sqrt()
    i2s = ONE / (2 * sm)
    ss = s_iv + sm
    rem = -sq_nonneg(t_iv) / (2 * sm * (ss * ss))
    return (sm + d0 * i2s + rem, x1 * i2s, x2 * i2s)


def a_pow(x, k):
    if k == 0:
        return A_ONE
    if k < 0:
        return a_pow(a_inv(x), -k)
    if k == 1:
        return x
    res = A_ONE
    base = x
    n = k
    while n > 0:
        if n & 1:
            res = a_mul(res, base)
        n >>= 1
        if n:
            base = a_sq(base)
    return res


def z_star_pt(s, c):
    """Unique positive root z_* = w_*/(1 - w_*) of c z^2 - (6(1-s)-c) z - 6 = 0."""
    d = 6 * (ONE - s) - c
    disc = (d * d + 24 * c).sqrt()
    if d >= 0:
        return (d + disc) / (2 * c)
    return TWELVE / (disc - d)


def xi_star_pt(s, c):
    """Unique positive root xi_* = c z_* of xi^2 - (6(1-s)-c) xi - 6 c = 0."""
    d = 6 * (ONE - s) - c
    disc = (d * d + 24 * c).sqrt()
    if d >= 0:
        return (d + disc) * HALF
    return (12 * c) / (disc - d)


def xi_z_aff(sa, ca):
    eta = a_sub(A_ONE, sa)
    d = a_sub(a_smul(eta, 6), ca)
    d2 = a_add(a_sq(d), a_smul(ca, 24))
    disc = a_sqrt(d2)
    # Both branches are algebraically identical since disc^2 - d^2 = 24 c > 0.
    if d[0].mid() >= 0:
        xi = a_smul(a_add(d, disc), HALF)
        z = a_mul(xi, a_inv(ca))
    else:
        inv_dm = a_inv(a_sub(disc, d))
        z = a_smul(inv_dm, 12)
        xi = a_mul(ca, z)
    return eta, xi, z


def pack_weights(nw, dr, hw, q, n_ord):
    n = q + 1
    m = n_ord + 1
    f0, f1, f2 = [], [], []
    for j in range(n):
        row = nw[j]
        for k in range(m):
            t = row[k]
            f0.append(t[0])
            f1.append(t[1])
            f2.append(t[2])
    for ri in range(q):
        hr = hw[ri]
        for j in range(n):
            row = hr[j]
            for k in range(m):
                t = row[k]
                f0.append(t[0])
                f1.append(t[1])
                f2.append(t[2])
    return (
        arb_mat(n * n, m, f0),
        arb_mat(n * n, m, f1),
        arb_mat(n * n, m, f2),
        [x[0] for x in dr],
        [x[1] for x in dr],
        [x[2] for x in dr],
    )


def build_wa(p, q, s0, s1, c0, c1):
    """Mode WA: w = w_* t, affine in (s, c)."""
    s0a, s1a, c0a, c1a = fr_to_arb(s0), fr_to_arb(s1), fr_to_arb(c0), fr_to_arb(c1)
    sa = ((s0a + s1a) * HALF, (s1a - s0a) * HALF, ZERO)
    ca = ((c0a + c1a) * HALF, ZERO, (c1a - c0a) * HALF)
    one_p_s = a_add(A_ONE, sa)
    one_m_s = a_sub(A_ONE, sa)
    b = a_add(a_smul(one_p_s, 6), ca)
    d2 = a_add(
        a_add(a_smul(a_sq(one_m_s), 36), a_smul(a_mul(ca, one_p_s), 12)),
        a_sq(ca),
    )
    disc = a_sqrt(d2)
    wa = a_smul(a_inv(a_add(b, disc)), 12)
    alpha = a_mul(ca, wa)
    n_ord = p + q
    u = [A_ZERO] * (n_ord + 1)
    h = A_ZERO
    wp = A_ONE
    for m in range(1, n_ord + 1):
        h = a_add(A_ONE, a_mul(sa, h))
        u[m] = a_mul(a_mul(alpha, h), wp)
        if m < n_ord:
            wp = a_mul(wp, wa)
    pows = [[A_ZERO] * (n_ord + 1) for _ in range(n_ord + 1)]
    pows[0][0] = A_ONE
    for k in range(1, n_ord + 1):
        for m in range(k, n_ord + 1):
            acc = A_ZERO
            for j in range(1, m - k + 2):
                acc = a_add(acc, a_mul(pows[k - 1][m - j], u[j]))
            pows[k][m] = acc
    dr = [A_ONE] * (q + 1)
    nw = []
    for j in range(q + 1):
        wn = []
        for k in range(n_ord + 1):
            acc = A_ZERO
            for i in range(k, p - j + 1):
                acc = a_add(acc, pows[k][i])
            wn.append(acc)
        nw.append(wn)
    hw = [
        [[pows[k][p + 1 + ri - j] for k in range(n_ord + 1)] for j in range(q + 1)]
        for ri in range(q)
    ]
    return pack_weights(nw, dr, hw, q, n_ord)


def build_ta(p, q, s0, s1, c0, c1):
    """Mode TA: w = z_* tau / (1 + z_* tau), affine in (s, c)."""
    s0a, s1a, c0a, c1a = fr_to_arb(s0), fr_to_arb(s1), fr_to_arb(c0), fr_to_arb(c1)
    sa = ((s0a + s1a) * HALF, (s1a - s0a) * HALF, ZERO)
    ca = ((c0a + c1a) * HALF, ZERO, (c1a - c0a) * HALF)
    eta, xi, z = xi_z_aff(sa, ca)
    y = a_mul(eta, z)
    a2 = a_sub(a_smul(a_add(A_ONE, y), 6), xi)
    sa2 = a_mul(sa, a2)
    n_ord = p + q
    u = [A_ZERO] * (n_ord + 1)
    if n_ord >= 1:
        u[1] = xi
    if n_ord >= 2:
        yp = A_ONE
        ny = a_smul(y, -1)
        for m in range(2, n_ord + 1):
            u[m] = a_mul(sa2, yp)
            if m < n_ord:
                yp = a_mul(yp, ny)
    pows = [[A_ZERO] * (n_ord + 1) for _ in range(n_ord + 1)]
    pows[0][0] = A_ONE
    for k in range(1, n_ord + 1):
        for m in range(k, n_ord + 1):
            acc = A_ZERO
            for j in range(1, m - k + 2):
                acc = a_add(acc, a_mul(pows[k - 1][m - j], u[j]))
            pows[k][m] = acc
    d = p - q
    if d > 0:
        omw = a_inv(a_add(A_ONE, z))
        wa = a_sub(A_ONE, omw)
        for k in range(n_ord + 1):
            row = pows[k]
            for _ in range(d):
                nr = [A_ZERO] * (n_ord + 1)
                nr[0] = a_mul(omw, row[0])
                for m in range(1, n_ord + 1):
                    nr[m] = a_add(a_mul(omw, row[m]), a_mul(wa, row[m - 1]))
                row = nr
            pows[k] = row
    dr = [A_ONE] * (q + 1)
    nw = []
    for j in range(q + 1):
        wn = []
        for k in range(n_ord + 1):
            acc = A_ZERO
            for i in range(k, p - j + 1):
                acc = a_add(acc, pows[k][i])
            wn.append(acc)
        nw.append(wn)
    hw = [
        [[pows[k][p + 1 + ri - j] for k in range(n_ord + 1)] for j in range(q + 1)]
        for ri in range(q)
    ]
    return pack_weights(nw, dr, hw, q, n_ord)


def build_z(p, q, s0, s1, c0, c1, large_c, use_aff):
    """Modes ZA, ZLA, ZI, ZLI: w = z / (1 + z), U = c z + s c z^2 / (1 + eta z)."""
    s0a, s1a, c0a, c1a = fr_to_arb(s0), fr_to_arb(s1), fr_to_arb(c0), fr_to_arb(c1)
    d = p - q
    n_ord = p + q
    if use_aff and large_c:
        sa = ((s0a + s1a) * HALF, (s1a - s0a) * HALF, ZERO)
        ic0, ic1 = ONE / c1a, ONE / c0a
        ica = ((ic0 + ic1) * HALF, ZERO, (ic1 - ic0) * HALF)
        eta = a_sub(A_ONE, sa)
        g = a_sub(A_ONE, a_smul(a_mul(eta, ica), 6))
        disc = a_sqrt(a_add(a_sq(g), a_smul(ica, 24)))
        xi = a_smul(a_inv(a_add(g, disc)), 12)
        z = a_mul(xi, ica)
        cp_cache = {}

        def cpow(k):
            v = cp_cache.get(k)
            if v is None:
                v = cp_cache[k] = a_pow(ica, -k)
            return v

        fac_d = a_pow(a_add(A_ONE, z), d)
    elif use_aff:
        sa = ((s0a + s1a) * HALF, (s1a - s0a) * HALF, ZERO)
        ca = ((c0a + c1a) * HALF, ZERO, (c1a - c0a) * HALF)
        eta, xi, _ = xi_z_aff(sa, ca)
        cp_cache = {}

        def cpow(k):
            v = cp_cache.get(k)
            if v is None:
                v = cp_cache[k] = a_pow(ca, k)
            return v

        fac_d = a_pow(a_add(ca, xi), d)
    else:
        # Pure interval enclosure using proved corner monotonicity (Lemma 2).
        xis = [xi_star_pt(x, y) for x in (s0a, s1a) for y in (c0a, c1a)]
        xi = (xis[0].union(xis[1]).union(xis[2]).union(xis[3]), ZERO, ZERO)
        cp_cache = {}

        def cpow(k):
            v = cp_cache.get(k)
            if v is None:
                v = cp_cache[k] = (iv_pow(c0a, c1a, k), ZERO, ZERO)
            return v

        if large_c:
            z_lo, z_hi = z_star_pt(s1a, c1a), z_star_pt(s0a, c0a)
            fac_d = (iv_pow(ONE + z_lo, ONE + z_hi, d), ZERO, ZERO)
        else:
            cxi0 = c0a + xi_star_pt(s1a, c0a)
            cxi1 = c1a + xi_star_pt(s0a, c1a)
            fac_d = (iv_pow(cxi0, cxi1, d), ZERO, ZERO)

    if use_aff:
        sp = [a_pow(sa, ell) for ell in range(n_ord // 2 + 1)]
        etap = [a_pow(eta, j) for j in range(n_ord + 1)]
    else:
        sp = [(iv_pow(s0a, s1a, ell), ZERO, ZERO) for ell in range(n_ord // 2 + 1)]
        etap = [(iv_pow(ONE - s1a, ONE - s0a, j), ZERO, ZERO) for j in range(n_ord + 1)]

    bp = {}
    for ell in range(n_ord // 2 + 1):
        op = OPY[-ell]
        out = []
        for i in range(n_ord + 1):
            acc = A_ZERO
            for j in range(min(i, d) + 1):
                if op[i - j]:
                    acc = a_add(acc, a_smul(etap[i - j], COMB[d][j] * op[i - j]))
            out.append(acc)
        bp[ell] = out

    w_cache = {}

    def weights_f(deg, ce):
        key = (deg, ce)
        res = w_cache.get(key)
        if res is not None:
            return res
        w = [A_ZERO] * (n_ord + 1)
        if deg >= 0:
            for k in range(deg + 1):
                acc = A_ZERO
                for ell in range(min(k, deg - k) + 1):
                    bc = bp[ell][deg - k - ell]
                    if a_is_zero(bc):
                        continue
                    acc = a_add(acc, a_smul(a_mul(bc, sp[ell]), COMB[k][ell]))
                if not a_is_zero(acc):
                    w[k] = a_mul(acc, cpow(k + ce))
        w_cache[key] = w
        return w

    r0_ce = 0 if large_c else d
    xip = [A_ONE]
    for _ in range(p):
        xip.append(a_mul(xip[-1], xi))
    dr = [a_mul(xip[j], fac_d) for j in range(q + 1)]
    nw = []
    for j in range(q + 1):
        wn = [A_ZERO] * (n_ord + 1)
        for i in range(j, p + 1):
            wi = weights_f(i - j, j + r0_ce - i)
            ti = xip[i]
            for k in range(i - j + 1):
                if not a_is_zero(wi[k]):
                    wn[k] = a_add(wn[k], a_mul(ti, wi[k]))
        nw.append(wn)
    hw = []
    for ri in range(q):
        deg = p + 1 + ri
        cr = -deg if large_c else -max(0, deg - d)
        hw.append([weights_f(deg - j, j + cr) for j in range(q + 1)])
    return pack_weights(nw, dr, hw, q, n_ord)


def build_y(p, q, r, s0, s1, c0, c1, s_aff):
    """Modes YA, YS: w = y / (eta + y), U = mu y (1 - s / (1 + y)), (1+y)^r basis."""
    require(s1 < 1, "Y-mode requires s1 < 1")
    require(0 <= r <= q, "Y-mode requires 0 <= r <= q")
    if r > 0:
        require(s0 > 0 or s1 < 0, "Y-mode with r > 0 requires 0 not in [s0, s1]")
    s0a, s1a, c0a, c1a = fr_to_arb(s0), fr_to_arb(s1), fr_to_arb(c0), fr_to_arb(c1)
    ca = ((c0a + c1a) * HALF, ZERO, (c1a - c0a) * HALF)
    d = p - q
    n_ord = p + q
    if s_aff:
        sa = ((s0a + s1a) * HALF, (s1a - s0a) * HALF, ZERO)
        eta = a_sub(A_ONE, sa)
        inv_eta = a_inv(eta)
        mu = a_mul(ca, a_sq(inv_eta))
        c_over_eta = a_mul(ca, inv_eta)
        _, _, z = xi_z_aff(sa, ca)
        y = a_mul(eta, z)
        txi = a_add((SIX, ZERO, ZERO), a_smul(a_mul(sa, a_inv(a_add(eta, y))), 6))
        sp_cache = {}

        def spow(k):
            v = sp_cache.get(k)
            if v is None:
                v = sp_cache[k] = a_pow(sa, k)
            return v

        ep_d = [a_smul(a_pow(eta, d - j), COMB[d][j]) for j in range(d + 1)]
    else:
        sa = (s0a.union(s1a), ZERO, ZERO)
        eta0, eta1 = ONE - s1a, ONE - s0a
        eta = (eta0.union(eta1), ZERO, ZERO)
        mu = a_smul(ca, iv_pow(eta0, eta1, -2))
        c_over_eta = a_smul(ca, iv_pow(eta0, eta1, -1))
        _, _, z = xi_z_aff(sa, ca)
        y = a_mul(eta, z)
        txi = a_add((SIX, ZERO, ZERO), a_smul(a_mul(sa, a_inv(a_add(eta, y))), 6))
        sp_cache = {}

        def spow(k):
            v = sp_cache.get(k)
            if v is None:
                v = sp_cache[k] = (iv_pow(s0a, s1a, k), ZERO, ZERO)
            return v

        ep_d = [(COMB[d][j] * iv_pow(eta0, eta1, d - j), ZERO, ZERO) for j in range(d + 1)]

    mu_1py = a_add(mu, txi)
    mu_epy = a_add(c_over_eta, txi)
    s_row = [0] * q
    m_row = [0] * q
    s_col = [0] * (q + 1)
    m_col = [0] * (q + 1)
    for m in range(q - r):
        deg = p + 1 + r + m
        m_row[m] = -max(0, deg - d - 2 * r)
    for m in range(r):
        a = r - 1 - m
        s_row[q - r + m] = -(a + r)
        m_row[q - r + m] = -(a + r)
    for b in range(r):
        s_col[q - r + 1 + b] = r - 1 - b
        m_col[q - r + 1 + b] = r - 1 - b
    if r == 1:
        m_row[q - 1] = -2

    mp_cache = {}

    def mpow(k):
        v = mp_cache.get(k)
        if v is None:
            v = mp_cache[k] = a_pow(mu, k)
        return v

    bp = {}
    for e in range(-n_ord, 2 * r + 1):
        op = OPY[e]
        if d == 0:
            bp[e] = op
        else:
            out = []
            for i in range(n_ord + 1):
                acc = A_ZERO
                for j in range(min(i, d) + 1):
                    if op[i - j]:
                        acc = a_add(acc, a_smul(ep_d[j], op[i - j]))
                out.append(acc)
            bp[e] = out

    w_cache = {}

    def weights_hk_f(k_pow, deg, se, me):
        key = (k_pow, deg, se, me)
        res = w_cache.get(key)
        if res is not None:
            return res
        w = [A_ZERO] * (n_ord + 1)
        if deg >= 0:
            for k in range(deg + 1):
                acc = A_ZERO
                rem_k = deg - k
                for ell in range(k + 1):
                    bc = bp[k_pow - ell][rem_k]
                    if d == 0:
                        if bc == 0:
                            continue
                        coef = COMB[k][ell] * bc * (-1 if (ell & 1) else 1)
                        acc = a_add(acc, a_smul(spow(ell + se), coef))
                    else:
                        if a_is_zero(bc):
                            continue
                        coef = COMB[k][ell] * (-1 if (ell & 1) else 1)
                        acc = a_add(acc, a_smul(a_mul(bc, spow(ell + se)), coef))
                if not a_is_zero(acc):
                    w[k] = a_mul(acc, mpow(k + me))
        w_cache[key] = w
        return w

    cols = [(j, j, r) for j in range(q - r + 1)] + [(0, 0, b) for b in range(r)]
    rows = [(p + 1 + r + m, r) for m in range(q - r)] + [(p + q, r - 1 - m) for m in range(r)]
    txip = [A_ONE]
    for _ in range(p):
        txip.append(a_mul(txip[-1], txi))
    mu_epy_d = a_pow(mu_epy, d)
    mu_1py_p = [a_pow(mu_1py, hp) for hp in range(r + 1)]
    dr, nw = [], []
    for cj, (zs, ms, hp) in enumerate(cols):
        se, me = s_col[cj], m_col[cj]
        vd = a_mul(a_mul(txip[zs], mu_1py_p[hp]), mu_epy_d)
        vd = a_mul(vd, a_mul(spow(se), mpow(r - hp + me)))
        dr.append(vd)
        wn = [A_ZERO] * (n_ord + 1)
        for i in range(zs, p + 1):
            wi = weights_hk_f(hp, i - zs, se, ms + r + d - i + me)
            ti = txip[i]
            for k in range(i - zs + 1):
                if not a_is_zero(wi[k]):
                    wn[k] = a_add(wn[k], a_mul(ti, wi[k]))
        nw.append(wn)
    hw = [
        [
            weights_hk_f(hr + hp, deg - zs, s_row[ri] + s_col[cj], ms + m_row[ri] + m_col[cj])
            for cj, (zs, ms, hp) in enumerate(cols)
        ]
        for ri, (deg, hr) in enumerate(rows)
    ]
    return pack_weights(nw, dr, hw, q, n_ord)


def build_mode(mode, r, pp, qq, s0, s1, c0, c1):
    require(mode in VALID_MODES, f"invalid mode: {mode}")
    if mode in ("YA", "YS"):
        return build_y(pp, qq, r, s0, s1, c0, c1, mode == "YA")
    require(r == 0, f"mode {mode} requires r == 0, got {r}")
    if mode == "WA":
        return build_wa(pp, qq, s0, s1, c0, c1)
    if mode == "TA":
        return build_ta(pp, qq, s0, s1, c0, c1)
    if mode == "ZA":
        return build_z(pp, qq, s0, s1, c0, c1, False, True)
    if mode == "ZLA":
        return build_z(pp, qq, s0, s1, c0, c1, True, True)
    if mode == "ZI":
        return build_z(pp, qq, s0, s1, c0, c1, False, False)
    return build_z(pp, qq, s0, s1, c0, c1, True, False)


def _safe_float(x):
    try:
        return float(x)
    except OverflowError:
        return math.inf


def certified_det_sign(a0, a1, a2):
    """Return +1 if det(A) > 0 for all A in a0 + a1*e1 + a2*e2, -1 if < 0, else 0."""
    n = a0.nrows()
    if n == 1:
        vr = a0[0, 0] + a1[0, 0] * U_M11 + a2[0, 0] * U_M11
        if not vr.is_finite():
            return 0
        if vr > 0:
            return 1
        if vr < 0:
            return -1
        return 0

    am_entries = []
    for i in range(n):
        for j in range(n):
            mv = a0[i, j].mid()
            if not (mv.is_finite() and mv.is_exact()):
                return 0
            am_entries.append(mv)
    am = arb_mat(n, n, am_entries)
    try:
        r0_approx = am.inv()
    except ZeroDivisionError:
        return 0

    r0_entries = []
    for i in range(n):
        for j in range(n):
            rv = r0_approx[i, j].mid()
            if not (rv.is_finite() and rv.is_exact()):
                return 0
            r0_entries.append(rv)
    r0 = arb_mat(n, n, r0_entries)

    p0 = r0 * a0
    p1 = r0 * a1
    p2 = r0 * a2

    e_arb = []
    ok = True
    for i in range(n):
        row = []
        rs = ZERO
        for j in range(n):
            e0 = abs(p0[i, j] - (ONE if i == j else ZERO))
            et = e0 + abs(p1[i, j]) + abs(p2[i, j])
            if not et.is_finite():
                return 0
            row.append(et)
            rs = rs + et
        if not (rs < ONE):
            ok = False
        e_arb.append(row)

    if not ok:
        # Heuristic floating-point power iteration to propose a positive weight
        # vector v; soundness rests solely on the strict arb check below.
        ef = []
        for i in range(n):
            rf = []
            for j in range(n):
                et = e_arb[i][j]
                val = _safe_float(et.mid()) + _safe_float(et.rad())
                if not math.isfinite(val) or val > 1e100:
                    return 0
                rf.append(val)
            ef.append(rf)
        v = [1.0] * n
        for step in range(1, 61):
            vs = 1e-30 * sum(v)
            w = [sum(ef[i][j] * v[j] for j in range(n)) + vs for i in range(n)]
            mx = max(w)
            if mx <= 0.0 or not math.isfinite(mx):
                return 0
            inv_mx = 1.0 / mx
            v = [x * inv_mx for x in w]
            if step in (15, 25, 40, 60):
                va = [arb(x if x > 1e-30 else 1e-30) for x in v]
                if all(x.is_finite() and x.is_exact() and x > 0 for x in va):
                    passed = True
                    for i in range(n):
                        acc = ZERO
                        row_a = e_arb[i]
                        for j in range(n):
                            acc = acc + row_a[j] * va[j]
                        if not (acc < va[i]):
                            passed = False
                            break
                    if passed:
                        ok = True
                        break
    if not ok:
        return 0

    det_r0 = r0.det()
    if not det_r0.is_finite():
        return 0
    if det_r0 > 0:
        return 1
    if det_r0 < 0:
        return -1
    return 0


def verify_leaf(pp, qq, s0, s1, c0, c1, mode, r, wits, coeffs, lrs):
    w0, w1, w2, d0, d1, d2 = build_mode(mode, r, pp, qq, s0, s1, c0, c1)
    n_ord = pp + qq
    nw = len(wits)
    c_sub = arb_mat(
        n_ord + 1,
        nw,
        [coeffs[idx][k] for k in range(n_ord + 1) for idx in wits],
    )
    m0 = w0 * c_sub
    m1 = w1 * c_sub
    m2 = w2 * c_sub
    n = qq + 1
    nn = n * n
    for col, idx in enumerate(wits):
        lo, hi = lrs[idx]
        al0 = arb_mat(n, n, [m0[j, col] - lo * d0[j] for j in range(n)] + [m0[k, col] for k in range(n, nn)])
        al1 = arb_mat(n, n, [m1[j, col] - lo * d1[j] for j in range(n)] + [m1[k, col] for k in range(n, nn)])
        al2 = arb_mat(n, n, [m2[j, col] - lo * d2[j] for j in range(n)] + [m2[k, col] for k in range(n, nn)])
        s_lo = certified_det_sign(al0, al1, al2)
        if s_lo == 0:
            raise VerificationError(
                f"uncertified det(A(L)) on [{s0},{s1}]x[{c0},{c1}] mode={mode} r={r} witness={idx}"
            )
        ar0 = arb_mat(n, n, [m0[j, col] - hi * d0[j] for j in range(n)] + [m0[k, col] for k in range(n, nn)])
        ar1 = arb_mat(n, n, [m1[j, col] - hi * d1[j] for j in range(n)] + [m1[k, col] for k in range(n, nn)])
        ar2 = arb_mat(n, n, [m2[j, col] - hi * d2[j] for j in range(n)] + [m2[k, col] for k in range(n, nn)])
        s_hi = certified_det_sign(ar0, ar1, ar2)
        if s_hi != s_lo:
            raise VerificationError(
                f"sign mismatch ({s_lo} vs {s_hi}) on [{s0},{s1}]x[{c0},{c1}] mode={mode} r={r} witness={idx}"
            )


def inv_series_exact(c_fr):
    n = len(c_fr)
    r = [Fraction(0)] * n
    r[0] = Fraction(1, 1) / c_fr[0]
    for k in range(1, n):
        acc = Fraction(0)
        for j in range(1, k + 1):
            acc += c_fr[j] * r[k - j]
        r[k] = -acc / c_fr[0]
    # Exact check that (c * r) mod U^n == 1.
    for k in range(n):
        prod = sum(c_fr[j] * r[k - j] for j in range(k + 1))
        expected = Fraction(1) if k == 0 else Fraction(0)
        require(prod == expected, f"exact reciprocal series check failed at order {k}")
    return r


def _reject_json_constant(token):
    raise VerificationError(f"unexpected JSON constant: {token}")


def load_dev_json(path):
    raw_bytes = path.read_bytes()
    digest = hashlib.sha256(raw_bytes).hexdigest()
    require(
        len(raw_bytes) == EXPECTED_DEV_BYTES,
        f"dev.json size mismatch: {len(raw_bytes)} != {EXPECTED_DEV_BYTES}",
    )
    require(
        digest == EXPECTED_DEV_SHA256,
        f"dev.json sha256 mismatch: {digest} != {EXPECTED_DEV_SHA256}",
    )
    data = json.loads(
        raw_bytes.decode("utf-8"),
        parse_float=str,
        parse_int=str,
        parse_constant=_reject_json_constant,
    )
    require(isinstance(data, list) and len(data) == NUM_RECT + NUM_TILT, "dev.json must contain 54 entries")
    rect = [x for x in data if x.get("geom") == "rect"]
    tilt = [x for x in data if x.get("geom") == "tilt"]
    require(len(rect) == NUM_RECT and len(tilt) == NUM_TILT, "expected 27 rect and 27 tilt entries")

    tc, tci, lrs, lrsi = [], [], [], []
    max_raw_c1 = Fraction(0)
    max_raw_c1_str = "0"
    for idx, x in enumerate(tilt):
        require(Fraction(Decimal(x["ty"])) == 1, f"tilt[{idx}] has ty != 1")
        raw_d = x["coeff"]["d"]
        require(len(raw_d) == MAX_ORDER + 1, f"tilt[{idx}] coeff.d length != 11")
        cf = [Fraction(Decimal(v)) for v in raw_d]
        if abs(cf[1]) > max_raw_c1:
            max_raw_c1 = abs(cf[1])
            max_raw_c1_str = raw_d[1].lstrip("-")
        # Problem specification: c_1 of 'd' on 'tilt' is taken as exact 0.
        cf[1] = Fraction(0)
        require(cf[0] > 0, f"tilt[{idx}] c_0 <= 0")
        yf = Fraction(Decimal(x["exact"]["6"]["d"]))
        require(yf > 0, f"tilt[{idx}] exact[6].d <= 0")
        cif = inv_series_exact(cf)
        require(cif[1] == 0, f"tilt[{idx}] reciprocal c_1 != 0")

        ca = [fr_to_arb(v) for v in cf]
        cia = [fr_to_arb(v) for v in cif]
        require(ca[1].is_zero() and cia[1].is_zero(), f"tilt[{idx}] arb c_1 not exact zero")
        tc.append(ca)
        tci.append(cia)
        lrs.append((fr_to_arb(yf * Fraction(4, 5)), fr_to_arb(yf * Fraction(6, 5))))
        lrsi.append((fr_to_arb(Fraction(5, 6) / yf), fr_to_arb(Fraction(5, 4) / yf)))
    return digest, len(raw_bytes), max_raw_c1_str, tc, tci, lrs, lrsi


def _naive_w_ratio(cc, p, q, s, c):
    sa, ca = fr_to_arb(s), fr_to_arb(c)
    b = 6 * (ONE + sa) + ca
    disc = (b * b - 144 * sa).sqrt()
    w = TWELVE / (b + disc)
    u = [ZERO] * (MAX_ORDER + 1)
    geom = ZERO
    sp = ONE
    wp = ONE
    for m in range(1, MAX_ORDER + 1):
        geom = geom + sp
        sp = sp * sa
        u[m] = ca * w * geom * wp
        wp = wp * w
    pows = [[ZERO] * (MAX_ORDER + 1) for _ in range(MAX_ORDER + 1)]
    pows[0][0] = ONE
    for k in range(1, MAX_ORDER + 1):
        for m in range(k, MAX_ORDER + 1):
            pows[k][m] = sum((pows[k - 1][m - j] * u[j] for j in range(1, m - k + 2)), ZERO)
    a = [sum((cc[k] * pows[k][m] for k in range(m + 1)), ZERO) for m in range(MAX_ORDER + 1)]
    sums = [sum(a[: k + 1], ZERO) for k in range(p + 1)]
    h = [[a[p + 1 + ri - j] if p + 1 + ri >= j else ZERO for j in range(q + 1)] for ri in range(q)]
    an = arb_mat([[sums[p - j] if p >= j else ZERO for j in range(q + 1)]] + h)
    ad = arb_mat([[ONE] * (q + 1)] + h)
    return an.det() / ad.det()


def run_self_checks(tc, tci):
    require(HALF.is_exact() and (HALF + HALF - ONE).is_zero(), "HALF not exact 1/2")
    require(U_M11.is_finite() and U_M11.contains(arb(-1)) and U_M11.contains(arb(1)), "U_M11 invalid")
    require(U_01.is_finite() and U_01.contains(ZERO) and U_01.contains(ONE), "U_01 invalid")

    # Cross-check every mode and duality against direct w-variable Frobenius determinants
    # for tilt[0] (c_1 = 0) across all 66 types and for a synthetic series with c_1 != 0.
    pts = [
        (Fraction(-1, 1), Fraction(1, 5)),
        (Fraction(-3, 7), Fraction(1, 10)),
        (Fraction(0, 1), Fraction(1, 2)),
        (Fraction(2, 5), Fraction(7, 3)),
        (Fraction(1, 1), Fraction(1, 5)),
    ]
    syn_fr = [Fraction((-1) ** k, (k + 1) * (3 ** k)) for k in range(MAX_ORDER + 1)]
    syn_inv_fr = inv_series_exact(syn_fr)
    syn = [fr_to_arb(v) for v in syn_fr]
    syn_inv = [fr_to_arb(v) for v in syn_inv_fr]
    all_pairs = [(p, q) for p in range(MAX_ORDER + 1) for q in range(MAX_ORDER + 1 - p)]
    syn_pairs = [(0, 0), (1, 1), (0, 10), (10, 0), (2, 3), (3, 2), (4, 6), (6, 4), (5, 5)]
    checks = 0
    for c_src, ci_src, pairs in ((tc[0], tci[0], all_pairs), (syn, syn_inv, syn_pairs)):
        for s, c in pts:
            for p, q in pairs:
                ref = _naive_w_ratio(c_src, p, q, s, c)
                if p >= q:
                    pp, qq, cc, want = p, q, c_src, ref
                else:
                    pp, qq, cc, want = q, p, ci_src, ONE / ref
                tags = [("WA", 0), ("TA", 0), ("ZA", 0), ("ZLA", 0), ("ZI", 0), ("ZLI", 0)]
                if s < 1:
                    for r in range(qq + 1):
                        if r == 0 or s != 0:
                            tags.append(("YA", r))
                            tags.append(("YS", r))
                n = qq + 1
                n_ord = pp + qq
                cvec = arb_mat(n_ord + 1, 1, cc[: n_ord + 1])
                for mode, r in tags:
                    w0, _, _, d0, _, _ = build_mode(mode, r, pp, qq, s, s, c, c)
                    mv = w0 * cvec
                    nr = [mv[j, 0] for j in range(n)]
                    hr = [[mv[(1 + ri) * n + j, 0] for j in range(n)] for ri in range(qq)]
                    got = arb_mat([nr] + hr).det() / arb_mat([d0] + hr).det()
                    require(
                        got.is_finite()
                        and want.is_finite()
                        and (got - want).contains(0)
                        and got.rel_accuracy_bits() >= 80
                        and want.rel_accuracy_bits() >= 80,
                        f"self-check mismatch [{p}/{q}] mode={mode} r={r} s={s} c={c}",
                    )
                    checks += 1
    return checks


def parse_fraction(tok):
    if "/" in tok:
        parts = tok.split("/")
        require(len(parts) == 2, f"malformed rational: {tok}")
        num, den = int(parts[0]), int(parts[1])
        require(den > 0, f"non-positive denominator: {tok}")
        return Fraction(num, den)
    return Fraction(int(tok), 1)


def verify_certificate(cert_path, tc, tci, lrs, lrsi):
    raw_bytes = cert_path.read_bytes()
    cert_sha = hashlib.sha256(raw_bytes).hexdigest()
    require(b"\r" not in raw_bytes, "certificate.txt must use LF line endings only")
    lines = raw_bytes.decode("ascii").splitlines()
    pos = 0
    total_lines = len(lines)
    seen = {}
    total_leaves = 0
    global_max_depth = 0
    mode_totals = {}
    per_type = []

    while pos < total_lines:
        header = lines[pos].split()
        pos += 1
        require(len(header) == 3 and header[0] == "T", f"expected 'T p q' at line {pos}")
        p, q = int(header[1]), int(header[2])
        require(0 <= p and 0 <= q and p + q <= MAX_ORDER, f"out-of-range type [{p}/{q}]")
        require((p, q) not in seen, f"duplicate type [{p}/{q}]")
        if p >= q:
            pp, qq, coeffs, bounds = p, q, tc, lrs
        else:
            pp, qq, coeffs, bounds = q, p, tci, lrsi

        # Explicit-stack preorder traversal of the BSP tree.
        stack = [(S_MIN, S_MAX, C_MIN, C_MAX, 0)]
        leaves = 0
        max_depth = 0
        area = Fraction(0)
        while stack:
            require(pos < total_lines, f"unexpected EOF inside [{p}/{q}] tree")
            s0, s1, c0, c1, depth = stack.pop()
            if depth > max_depth:
                max_depth = depth
            toks = lines[pos].split()
            line_no = pos + 1
            pos += 1
            require(len(toks) >= 2, f"malformed line {line_no}")
            op = toks[0]
            if op == "s":
                require(len(toks) == 2, f"malformed s-split at line {line_no}")
                mid = parse_fraction(toks[1])
                require(s0 < mid < s1, f"s-split {mid} not strictly in ({s0}, {s1}) at line {line_no}")
                # Push right first so left is consumed first (preorder).
                stack.append((mid, s1, c0, c1, depth + 1))
                stack.append((s0, mid, c0, c1, depth + 1))
            elif op == "c":
                require(len(toks) == 2, f"malformed c-split at line {line_no}")
                mid = parse_fraction(toks[1])
                require(c0 < mid < c1, f"c-split {mid} not strictly in ({c0}, {c1}) at line {line_no}")
                stack.append((s0, s1, mid, c1, depth + 1))
                stack.append((s0, s1, c0, mid, depth + 1))
            elif op == "L":
                require(len(toks) == 3 + MIN_WITNESSES, f"malformed leaf at line {line_no}")
                mode = toks[1]
                r = int(toks[2])
                wits = [int(t) for t in toks[3:]]
                require(len(set(wits)) == MIN_WITNESSES, f"duplicate witness at line {line_no}")
                require(all(0 <= idx < NUM_TILT for idx in wits), f"witness out of range at line {line_no}")
                verify_leaf(pp, qq, s0, s1, c0, c1, mode, r, wits, coeffs, bounds)
                leaves += 1
                area += (s1 - s0) * (c1 - c0)
                mk = f"{mode}{r}" if mode in ("YA", "YS") else mode
                mode_totals[mk] = mode_totals.get(mk, 0) + 1
            else:
                raise VerificationError(f"unknown opcode {op!r} at line {line_no}")

        require(area == EXPECTED_AREA, f"[{p}/{q}] leaf area {area} != {EXPECTED_AREA}")
        seen[(p, q)] = leaves
        total_leaves += leaves
        if max_depth > global_max_depth:
            global_max_depth = max_depth
        per_type.append((p, q, leaves, max_depth))

    expected_types = {(p, q) for p in range(MAX_ORDER + 1) for q in range(MAX_ORDER + 1 - p)}
    require(set(seen.keys()) == expected_types, f"covered {len(seen)} of {len(expected_types)} types")
    return cert_sha, len(raw_bytes), total_lines, total_leaves, global_max_depth, mode_totals, per_type


def main(argv):
    if len(argv) != 1:
        sys.stderr.write("usage: verify.py (takes no arguments)\n")
        return 2
    base = Path(__file__).resolve().parent
    dev_path = base / "dev.json"
    cert_path = base / "certificate.txt"
    try:
        dev_sha, dev_bytes, max_raw_c1, tc, tci, lrs, lrsi = load_dev_json(dev_path)
        n_self = run_self_checks(tc, tci)
        cert_sha, cert_bytes, cert_lines, total_leaves, max_depth, mode_totals, per_type = (
            verify_certificate(cert_path, tc, tci, lrs, lrsi)
        )
    except (VerificationError, OSError, ValueError, ZeroDivisionError) as exc:
        print(f"ERROR: {exc}")
        print("NOT VERIFIED")
        return 1

    print("PC-90831 partial item 3 certificate verification")
    print(f"arb_precision_bits: {PREC}")
    print(f"dev_json_bytes: {dev_bytes}")
    print(f"dev_json_sha256: {dev_sha}")
    print(f"tilt_instances: {NUM_TILT} (rect_instances: {NUM_RECT})")
    print(f"tilt_d_max_raw_abs_c1_replaced_by_zero: {max_raw_c1}")
    print(f"domain: s in [{S_MIN}, {S_MAX}], c in [{C_MIN}, {C_MAX}], exact_area = {EXPECTED_AREA}")
    print(f"algebraic_self_checks_passed: {n_self}")
    print(f"certificate_bytes: {cert_bytes}")
    print(f"certificate_lines: {cert_lines}")
    print(f"certificate_sha256: {cert_sha}")
    print(f"pade_types_verified: {len(per_type)} (all p >= 0, q >= 0, p + q <= {MAX_ORDER})")
    print(f"total_leaf_boxes: {total_leaves}")
    print(f"max_bsp_depth: {max_depth}")
    mode_str = ", ".join(f"{k}={mode_totals[k]}" for k in sorted(mode_totals))
    print(f"leaf_modes: {mode_str}")
    print("per_type (p/q: leaves, max_depth):")
    for p, q, leaves, md in sorted(per_type):
        print(f"  [{p}/{q}]: {leaves} leaves, max_depth {md}")
    print("conclusion: for every [p/q] (p+q<=10) and every (s,c) in [-1,1]x[1/20,100], "
          "at least 3 of 27 tilt instances fail channel d within 20% at U=6 (count <= 24/27 < 25/27).")
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
