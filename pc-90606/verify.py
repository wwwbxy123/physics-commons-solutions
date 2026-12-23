#!/usr/bin/env python3
"""Certified verification script for PC-90606.

Uses exact symbolic algebra (SymPy) and rigorous arbitrary-precision ball
arithmetic (python-flint arb) only. Contains no floating-point literals,
no assertions, and no file I/O.

Usage:
    python -I -B -O verify.py [--prec N]
where N is an integer in [128, 2048] (default 200).
"""

from fractions import Fraction
from itertools import combinations_with_replacement
import re
import sys
import time

from flint import arb, ctx
import sympy as sp


# ---------------------------------------------------------------------------
# Rigorous arb helpers
# ---------------------------------------------------------------------------

def is_pos(x):
    return x.is_finite() and (x > 0)


def is_lt(a, b):
    return a.is_finite() and b.is_finite() and (a < b)


def is_le(a, b):
    return a.is_finite() and b.is_finite() and (a <= b)


def af(val):
    """Convert int or Fraction to a rigorous arb ball."""
    if isinstance(val, int):
        return arb(val)
    return arb(val.numerator) / arb(val.denominator)


def aiv(a, b):
    """Rigorous arb ball containing the closed interval [a, b] (Fraction/int)."""
    return af(a).union(af(b))


def lo_ball(x):
    """Exact/narrow lower-endpoint ball of x (contains a value <= all of x)."""
    if not x.is_finite():
        return arb.nan()
    return x.lower()


def arb_min_list(xs):
    cur = xs[0]
    for v in xs[1:]:
        cur = cur.min(v)
    return cur


class Checker:
    def __init__(self):
        self.counts = {}
        self.failed = 0
        self.failures = []

    def check(self, sec, name, cond):
        self.counts[sec] = self.counts.get(sec, 0) + 1
        if not bool(cond):
            self.failed += 1
            if len(self.failures) < 30:
                self.failures.append(f"[{sec}] {name}")

    def check_zero(self, sec, name, expr):
        s = sp.simplify(expr)
        self.check(sec, name, s == 0)

    def check_pos(self, sec, name, x):
        self.check(sec, name, is_pos(x))


# ---------------------------------------------------------------------------
# Exact/rigorous elementary functions in arb (for p in (0, 1))
# ---------------------------------------------------------------------------

def M_m(m, p):
    """M_m(p) = m * p / (1 - (1 - p)^m), accurate for small p."""
    if m == 1:
        return arb(1)
    # 1 - (1 - p)^m = -expm1(m * log1p(-p))
    return (arb(m) * p) / (-(arb(m) * (-p).log1p()).expm1())


def phi_fn(x):
    """phi(x) = x / (1 - exp(-x)) for x >= 0."""
    if is_le(arb(0), x) and is_lt(x, af(Fraction(1, 100))):
        # For x in [0, 1/100], 1 - e^{-x} = x * (1 - x/2 + x^2/6 - x^3/24 + R),
        # 0 <= R <= x^4 / 120 (alternating series for x >= 0).
        x2 = x * x
        x3 = x2 * x
        x4 = x2 * x2
        rem = arb(0).union(x4 / arb(120))
        denom = arb(1) - x / arb(2) + x2 / arb(6) - x3 / arb(24) + rem
        return arb(1) / denom
    return x / (-(-x).expm1())


def phi_prime(x):
    """phi'(x) = (1 - (1 + x) e^{-x}) / (1 - e^{-x})^2 for x >= 0."""
    if is_le(arb(0), x) and is_lt(x, af(Fraction(1, 20))):
        # 1 - (1+x)e^{-x} = x^2 * sum_{n>=0} (-1)^n (n+1)/(n+2)! x^n
        #   = x^2 * (1/2 - x/3 + x^2/8 - x^3/30 + R), 0 <= R <= x^4 / 144.
        # (1 - e^{-x})/x = 1 - x/2 + x^2/6 - x^3/24 + R2, 0 <= R2 <= x^4 / 120.
        x2 = x * x
        x3 = x2 * x
        x4 = x2 * x2
        num = (arb(1) / arb(2) - x / arb(3) + x2 / arb(8) - x3 / arb(30)
               + arb(0).union(x4 / arb(144)))
        den = (arb(1) - x / arb(2) + x2 / arb(6) - x3 / arb(24)
               + arb(0).union(x4 / arb(120)))
        return num / (den * den)
    emx = (-x).exp()
    om = -(-x).expm1()
    return (arb(1) - (arb(1) + x) * emx) / (om * om)


def M_m_mono(m, p_a, p_b):
    """Tight enclosure of M_m(p) on [p_a, p_b] using monotonicity in p (increasing)."""
    return M_m(m, af(p_a)).union(M_m(m, af(p_b)))


def M_diff_over_p_mono(m, p_a, p_b):
    """Tight enclosure of (M_m(p) - M_{m-1}(p)) / p on [p_a, p_b] (increasing in p)."""
    pa = af(p_a)
    pb = af(p_b)
    return ((M_m(m, pa) - M_m(m - 1, pa)) / pa).union(
        (M_m(m, pb) - M_m(m - 1, pb)) / pb)


def M_m1_over_p_mono(m, p_a, p_b):
    """Tight enclosure of (M_m(p) - 1) / p on [p_a, p_b] (increasing in p)."""
    pa = af(p_a)
    pb = af(p_b)
    return ((M_m(m, pa) - arb(1)) / pa).union((M_m(m, pb) - arb(1)) / pb)


def qm_Mm_mono(m, p_a, p_b):
    """Tight enclosure of q^m * M_m(p) on [p_a, p_b] (strictly decreasing in p)."""
    pa = af(p_a)
    pb = af(p_b)
    va = (arb(m) * (-pa).log1p()).exp() * M_m(m, pa)
    vb = (arb(m) * (-pb).log1p()).exp() * M_m(m, pb)
    return vb.union(va)


def Mhat_d(d, p):
    q = arb(1) - p
    if d == 3:
        return arb(3) / (arb(3) - arb(2) * p)
    if d == 4:
        t = arb(2) - p
        return arb(4) / (t * t)
    v1 = M_m(d - 1, p)
    v2 = (arb(d) * p) / (-(arb(d - 1) * (-p).log1p()).expm1() + p * q)
    return v1.max(v2)


def I0_n(n, p):
    """I_{0, n}(p) = int_0^1 (1 - y p^2)^n dy = (1 - (1 - p^2)^{n+1}) / ((n+1) p^2)."""
    if n == 0:
        return arb(1)
    p2 = p * p
    return (-(arb(n + 1) * (-p2).log1p()).expm1()) / (arb(n + 1) * p2)


def I0_n_mono(n, p_a, p_b):
    """Tight enclosure of I_{0, n}(p) on [p_a, p_b] (strictly decreasing in p)."""
    if n == 0:
        return arb(1)
    return I0_n(n, af(p_b)).union(I0_n(n, af(p_a)))


def J1_n(n, p):
    """int_0^1 y (1 - y p^2)^n dy = (I0_n(n, p) - I0_n(n+1, p)) / p^2."""
    if n == 0:
        return arb(1) / arb(2)
    p2 = p * p
    return (I0_n(n, p) - I0_n(n + 1, p)) / p2


def J1_n_mono(n, p_a, p_b):
    """Tight enclosure of int_0^1 y (1 - y p^2)^n dy on [p_a, p_b] (decreasing in p)."""
    if n == 0:
        return arb(1) / arb(2)
    return J1_n(n, af(p_b)).union(J1_n(n, af(p_a)))


def F_k_poly(k, p):
    """F_k(p) = sum_{j=0}^{k-1} p^j, smooth even at p = 1."""
    if is_lt(p, af(Fraction(9, 10))):
        return (arb(1) - p ** k) / (arb(1) - p)
    # Horner: 1 + p + ... + p^{k-1}
    acc = arb(1)
    for _ in range(k - 1):
        acc = acc * p + arb(1)
    return acc


def F_k_mono(k, p_a, p_b):
    """F_k is strictly increasing on [0, 1]."""
    return F_k_poly(k, af(p_a)).union(F_k_poly(k, af(p_b)))


def a_w_b_poly(k, p):
    """Exact (alpha_k, omega_k, b_k) in arb, valid for all p in [0, 1]."""
    if k <= 12:
        a = arb(0)
        w = arb(k)
        b = arb(0)
        ps = arb(1)
        km1 = arb(k - 1)
        for s in range(1, k):
            ps = ps * p
            a = a + arb(s) * ps
            w = w + arb(k - s) * ps
            b = b + (arb(s * (k - s)) / km1) * ps
        return a, w, b
    q = arb(1) - p
    if is_lt(p, af(Fraction(9, 10))):
        pkm1 = p ** (k - 1)
        pk = pkm1 * p
        F = (arb(1) - pk) / q
        a = p * (arb(1) - arb(k) * pkm1 + arb(k - 1) * pk) / (q * q)
        w = arb(k) * F - a
        n = k - 1
        s2 = (p * (arb(1) + p) - pk * (
            arb((n + 1) * (n + 1)) - arb(2 * n * n + 2 * n - 1) * p + arb(n * n) * p * p
        )) / (q * q * q)
        b = (arb(k) * a - s2) / arb(n)
        return a, w, b
    a = arb(0)
    w = arb(k)
    b = arb(0)
    ps = arb(1)
    km1 = arb(k - 1)
    for s in range(1, k):
        ps = ps * p
        a = a + arb(s) * ps
        w = w + arb(k - s) * ps
        b = b + (arb(s * (k - s)) / km1) * ps
    return a, w, b


def J_k(k, p):
    """J_k(p) = -log(1 - p^k) for p in (0, 1)."""
    if is_lt(p, af(Fraction(3, 4))):
        return -(-(p ** k)).log1p()
    q = arb(1) - p
    Q = q * F_k_poly(k, p)
    return -Q.log()


def T_s_val(k, d, s, p):
    """T_s(p) = q^s * (1 - p^2)^{k*(d-s)/(k-1)}."""
    m = d - s
    lp = (-p).log1p()
    lp2 = (-(p * p)).log1p()
    return (arb(s) * lp + (arb(k * m) / arb(k - 1)) * lp2).exp()


def T_s_mono(k, d, s, p_a, p_b):
    """T_s(p) is strictly decreasing in p on [0, 1)."""
    return T_s_val(k, d, s, af(p_b)).union(T_s_val(k, d, s, af(p_a)))


def lam_sharp_min(k, d, p_a, p_b):
    """Rigorous lower bound on Pr(S subset I) on [p_a, p_b] subset (0, 1), Lemma 4.1(2)."""
    pa = af(p_a)
    pb = af(p_b)
    qa = arb(1) - pa
    qb = arb(1) - pb
    r2_b = qb * (arb(1) + pb)
    vals = []
    for s in range(1, d):
        m = d - s
        x_ub = qa / (pa * (r2_b ** m))
        inv_ub = arb(1) + ((arb(1) + x_ub) ** k - arb(1)) / (qb ** s)
        vals.append(arb(1) / inv_ub)
    return arb_min_list(vals)


def cap_frac(k, d, s):
    return Fraction(k * (d - s), (k - 1) * s)


def compute_a_star(k, d):
    s0 = 3 if k == 2 else 2
    c0 = cap_frac(k, d, s0)
    for s in range(s0, d):
        if s - 1 >= c0 and 2 * s > d + 1 and 2 * cap_frac(k, d, s) <= d - s:
            return s
    raise RuntimeError(f"no a_star for (k={k}, d={d})")


def om_I0_over_p2_mono(n, p_a, p_b):
    """Tight enclosure of (1 - I_{0, n}(p)) / p^2 on [p_a, p_b] (decreasing in p)."""
    if n == 0:
        return arb(0)
    pa = af(p_a)
    pb = af(p_b)
    return ((arb(1) - I0_n(n, pb)) / (pb * pb)).union(
        (arb(1) - I0_n(n, pa)) / (pa * pa))


def z_req_over_p_iv(k, d, p_a, p_b, ap, w, Md, Md_m1_p, psi0_p_k2=None):
    """Rigorous enclosure of z_req(p) / p on [p_a, p_b] subset (0, 1/2]."""
    pa = af(p_a)
    pb = af(p_b)
    qd = (arb(d) * (-pb).log1p()).exp().union((arb(d) * (-pa).log1p()).exp())

    def b_at_k(pv):
        pkv = pv ** k
        Qdv = (arb(d) * (-pkv).log1p()).exp()
        om = -(arb(d) * (-pkv).log1p()).expm1()
        return Qdv + om * (arb(d) * (-pv).log1p()).exp()

    b_iv = b_at_k(pb).union(b_at_k(pa))
    if k == 2 and psi0_p_k2 is not None:
        return (qd / b_iv) * psi0_p_k2

    def Ik_at(m, pv):
        if m == 1:
            return arb(1)
        pkv = pv ** k
        return (-(arb(m) * (-pkv).log1p()).expm1()) / (arb(m) * pkv)

    # (1 - Ik(d, p)) / p^k = (1/d) * sum_{j=0}^{d-1} (1 - Q^j)/p^k in [0, (d-1)/2], decreasing in p.
    if is_lt(arb(d) * (pb ** k), af(Fraction(1, 1000000))):
        om_Ikd_pk = arb(0).union(arb(d - 1) / arb(2))
    else:
        om_Ikd_pk = ((arb(1) - Ik_at(d, pb)) / (pb ** k)).union(
            (arb(1) - Ik_at(d, pa)) / (pa ** k))
    Ikd1 = Ik_at(d - 1, pb).union(Ik_at(d - 1, pa))
    pkm1 = (pa ** (k - 1)).union(pb ** (k - 1))
    psi_k0_p = (w * Md_m1_p - w * Md * om_Ikd_pk * pkm1
                + arb(d - 1) * (ap + (w - arb(k * k)) * pkm1) * Ikd1)
    return (qd / b_iv) * psi_k0_p


def z_min_and_req_lb(k, d, p_a, p_b):
    """Rigorous lower bounds on (r_n - c_0') / p^{k+1} and (r_c - c_0') / p^{k+1} for d >= 5.

    Returns (rn_diff_p, rc_diff_p, D_iv, Dc_iv, a, w, bk, Md, Md1, td1).
    Uses T_s (Lemma 4.4) with p factored out to avoid cancellation at small p.
    """
    r = k + 1
    pa = af(p_a)
    pb = af(p_b)
    p = pa.union(pb)
    q = arb(1) - p
    q2 = q * q
    # Monotone enclosures of a, w, bk, a/p, bk/p (all nondecreasing in p)
    aa, wa, ba = a_w_b_poly(k, pa)
    ab, wb, bb = a_w_b_poly(k, pb)
    a = aa.union(ab)
    w = wa.union(wb)
    bk = ba.union(bb)
    ap = (aa / pa).union(ab / pb)
    bkp = (ba / pa).union(bb / pb)
    pk = (pa ** k).union(pb ** k)

    Md = M_m_mono(d, p_a, p_b)
    Md1 = M_m_mono(d - 1, p_a, p_b)
    dM_p = M_diff_over_p_mono(d, p_a, p_b)
    Md_m1_p = M_m1_over_p_mono(d, p_a, p_b)
    smin_p = w * dM_p / Md1
    pd2_p = q * smin_p + bkp * q2 / Md1

    I0d2 = I0_n_mono(d - 2, p_a, p_b)
    om_I0d1_p2 = om_I0_over_p2_mono(d - 1, p_a, p_b)
    psi0_p = w * Md_m1_p - w * Md * om_I0d1_p2 * p + arb(d - 1) * bkp * q2 * I0d2
    # (psi(0) - psi(1)) / p = w*Md*q*J1(d-2) + (bk/p)*q^2*(I0(d-2) + (d-2)*p*q*J1(d-3))
    J1d2 = J1_n_mono(d - 2, p_a, p_b)
    J1d3 = J1_n_mono(d - 3, p_a, p_b)
    dp01_p = w * Md * q * J1d2 + bkp * q2 * (I0d2 + arb(d - 2) * p * q * J1d3)

    D = q * (arb(d) * a + w * Md + arb(k * d) * pk)
    Dc = q * (arb(d) * a + w * Md1 + arb(k * d) * pk)
    gap_p = q * w * dM_p

    zr_p = z_req_over_p_iv(k, d, p_a, p_b, ap, w, Md, Md_m1_p, psi0_p if k == 2 else None)
    rc_diff_p = (arb(k * r) * gap_p - zr_p * Dc) / (D * Dc)

    t1 = T_s_mono(k, d, 1, p_a, p_b)
    t2 = T_s_mono(k, d, 2, p_a, p_b)
    rho = q * (-(arb(k) / arb(k - 1)) * (-(p * p)).log1p()).exp()
    dt12 = t1 * (arb(1) - rho)
    td1 = T_s_mono(k, d, d - 1, p_a, p_b)

    s0 = 3 if k == 2 else 2
    sh = (d + 1) // 2
    a_star = compute_a_star(k, d)
    s1 = a_star - 1

    # Light cases (Lemma 4.4, endpoints only via quasiconcavity)
    def g0(s):
        return T_s_mono(k, d, s, p_a, p_b) * af(Fraction(d - 1) - cap_frac(k, d, s))

    g_s0 = g0(s0)
    g_sh = g0(sh)
    g_s1 = g0(s1) if s1 != sh else g_sh
    tb = t2 if k == 2 else t1
    zm0 = (arb(3 * (d - 3)) * t2) if k == 2 else (arb(r * (d - 1)) * t1)
    if k == 2:
        zm1 = (g_s0 + arb(2 * (d - 1 - s0)) * t2).min(g_s1 + arb(2 * (d - 1 - s1)) * t2)
    else:
        zm1 = (g_s0 + arb(k * (d - s0)) * t1).min(g_s1 + arb(k * (d - s1)) * t1)
    zmr = g_s0.min(g_s1) + arb(k) * g_s0.min(g_sh)
    cv = tb.min(g_s0 / arb(s0 - 1)).min(g_sh / arb(sh - 1))
    zmm = (g_s0 + cv * arb(d - s0)).min(g_s1 + cv * arb(d - s1))
    L_light = arb_min_list([zm0, zm1, zmr, zmm])

    # Cancellation-free lower bound on (z_light - z_req) / p:
    # z_req / pd2 <= (d - 1) * (q^{d-1} * M_{d-1} / b) * max(1, a / (b_k * q)) (1 for k = 2).
    qd1_Md1 = qm_Mm_mono(d - 1, p_a, p_b)
    def b_at_pt(pv):
        pkv = pv ** k
        Qdv = (arb(d) * (-pkv).log1p()).exp()
        om = -(arb(d) * (-pkv).log1p()).expm1()
        return Qdv + om * (arb(d) * (-pv).log1p()).exp()
    b_lb = b_at_pt(pb)
    if k == 2:
        ratio_ub = arb(1)
    else:
        qb = arb(1) - pb
        # a / b_k is nondecreasing in p (1 + (a - b_k)/b_k; use (ab/pb)/(ba/pa) or 1 + ((ab-bb)/pb)/(ba/pa))
        amb_p_ub = (ab - bb) / pb
        ratio_ub = (arb(1) + amb_p_ub / (ba / pa)) / qb
    zr_over_pd2_ub = arb(d - 1) * (qd1_Md1 / b_lb) * ratio_ub
    zl_diff_p = ((L_light - zr_over_pd2_ub) * pd2_p).max(L_light * pd2_p - zr_p)

    # Heavy case: compute (z_heavy(s) - z_req) / p directly to cancel T_s*psi0 vs (q^d/b)*psi0.
    qd_iv = (arb(d) * (-pb).log1p()).exp().union((arb(d) * (-pa).log1p()).exp())

    def invb_m1_k(pv):
        pkv = pv ** k
        omQ = -(arb(d) * (-pkv).log1p()).expm1()
        omq = -(arb(d) * (-pv).log1p()).expm1()
        Qdv = (arb(d) * (-pkv).log1p()).exp()
        qdv = (arb(d) * (-pv).log1p()).exp()
        return (omQ * omq) / (Qdv + omQ * qdv)

    ibm1 = invb_m1_k(pa).union(invb_m1_k(pb))
    if k == 2:
        rinv_m1 = p * (arb(1) - p - p * p)
        wt_d1 = td1 * dp01_p + t1 * pd2_p + dt12 * pd2_p
        w2_d1 = wt_d1.min(arb(2) * td1 * smin_p)
        pen_d1 = (arb(2) * wt_d1 - w2_d1) * af(cap_frac(2, d, d - 1))
        zh_d1 = qd_iv * (rinv_m1 - ibm1) * psi0_p + arb(2) * t1 * pd2_p - pen_d1
    else:
        rinv_m1 = ((arb(k) / arb(k - 1)) * (-(p * p)).log1p() - (-p).log1p()).expm1()
        om_I0d2_p2 = om_I0_over_p2_mono(d - 2, p_a, p_b)
        # (a - bk*q^2) / p = (a - bk)/p + (bk/p) * p * (2 - p)
        amb_p = ((aa - ba) / pa).union((ab - bb) / pb)
        ambq2_p = amb_p + bkp * p * (arb(2) - p)
        dpsi_p_ub = (w * Md * om_I0d1_p2 * p + arb(d - 1) * ambq2_p
                     + arb(d - 1) * bkp * q2 * om_I0d2_p2 * p * p)
        psi_k0_p_ub = psi0_p + dpsi_p_ub
        wt_d1 = td1 * dp01_p + arb(k - 1) * t1 * pd2_p + dt12 * pd2_p
        w2_d1 = wt_d1.min(arb(2) * td1 * smin_p)
        pen_d1 = (arb(2) * wt_d1 - w2_d1) * af(cap_frac(k, d, d - 1))
        zh_d1 = (qd_iv * (rinv_m1 * psi0_p - dpsi_p_ub - ibm1 * psi_k0_p_ub)
                 + arb(k) * t1 * pd2_p - pen_d1)

    zh_lb = zh_d1
    if a_star <= d - 2:
        gam_max = af(Fraction(2 * k, (k - 1) * a_star))
        ms_max = af(Fraction(d - a_star, a_star))
        gmp_half = af(Fraction(k, k - 1)) * ms_max * p
        coef_psi = rinv_m1 * (arb(1) - gmp_half) - gam_max * p / arb(2)
        brack = (arb(k) * t1 * (arb(1) - af(Fraction(2, a_star))
                                - af(Fraction(2, k - 1)) * ms_max * p)
                 - gam_max)
        fast_ok = False
        if (is_pos(rinv_m1) and is_pos(arb(1) - gmp_half)
                and is_pos(coef_psi) and is_pos(brack)
                and is_pos(psi0_p) and is_pos(pd2_p)):
            if k == 2:
                fast_lb = qd_iv * (arb(2) * coef_psi - ibm1) * psi0_p + arb(2) * brack * pd2_p
            else:
                fast_lb = (qd_iv * (arb(2) * coef_psi * psi0_p - dpsi_p_ub - ibm1 * psi_k0_p_ub)
                           + arb(2) * brack * pd2_p)
            if is_le(zh_d1.lower(), fast_lb.lower()):
                zh_lb = zh_d1.min(fast_lb)
                fast_ok = True
        if not fast_ok:
            for s in range(a_star, d - 1):
                m = d - s
                ts = T_s_mono(k, d, s, p_a, p_b)
                wt = ts * dp01_p + arb(k - 1) * t1 * pd2_p + dt12 * arb(m) * pd2_p
                w2 = wt.min(arb(2) * ts * smin_p)
                pen = (arb(2) * wt - w2) * af(cap_frac(k, d, s))
                rm = ((arb(1) + rinv_m1) ** m) - arb(1)
                if k == 2:
                    val = qd_iv * (rm - ibm1) * psi0_p + arb(2 * m) * t1 * pd2_p - pen
                else:
                    val = (qd_iv * (rm * psi0_p - dpsi_p_ub - ibm1 * psi_k0_p_ub)
                           + arb(k * m) * t1 * pd2_p - pen)
                zh_lb = zh_lb.min(val)

    z_diff_p = zh_lb.min(zl_diff_p)
    rn_diff_p = z_diff_p / D
    return rn_diff_p, rc_diff_p, D, Dc, a, w, bk, Md, Md1, td1


def rc_diff_only(k, d, p_a, p_b):
    """Rigorous enclosure of (r_c(p) - c_0'(p)) / p^{k+1} on [p_a, p_b] for d >= 2, p_b <= 1/2."""
    r = k + 1
    pa = af(p_a)
    pb = af(p_b)
    p = pa.union(pb)
    q = arb(1) - p
    aa, wa, ba = a_w_b_poly(k, pa)
    ab, wb, bb = a_w_b_poly(k, pb)
    a = aa.union(ab)
    w = wa.union(wb)
    ap = (aa / pa).union(ab / pb)
    bkp = (ba / pa).union(bb / pb)
    pk = (pa ** k).union(pb ** k)
    Md = M_m_mono(d, p_a, p_b)
    Md_m1_p = M_m1_over_p_mono(d, p_a, p_b)
    Kmax = arb(d) * a + w * Md
    if d == 2:
        bk = ba.union(bb)
        Kd = arb(2) * a + (w - bk * q * q) / (arb(1) - p * p / arb(2))
        gap_p = q * (w * arb(2) * q / ((arb(2) - p) * (arb(2) - p * p))
                     + bkp * q * q / (arb(1) - p * p / arb(2)))
    elif d in (3, 4):
        Mh = Mhat_d(d, pa).union(Mhat_d(d, pb))
        Kd = arb(d) * a + w * Mh
        if d == 3:
            dM_p = arb(3) * q / ((arb(3) - arb(3) * p + p * p) * (arb(3) - arb(2) * p))
        else:
            dM_p = arb(4) * q / ((arb(4) - arb(6) * p + arb(4) * p * p - p * p * p) * (arb(2) - p))
        gap_p = q * w * dM_p
    else:
        Md1 = M_m_mono(d - 1, p_a, p_b)
        Kd = arb(d) * a + w * Md1
        gap_p = q * w * M_diff_over_p_mono(d, p_a, p_b)
    D = q * (Kmax + arb(k * d) * pk)
    Dc = q * (Kd + arb(k * d) * pk)
    zr_p = z_req_over_p_iv(k, d, p_a, p_b, ap, w, Md, Md_m1_p)
    return (arb(k * r) * gap_p - zr_p * Dc) / (D * Dc), Dc, a, w, pk


# ---------------------------------------------------------------------------
# Rigorous reconstruction checks (Lemma 3.4)
# ---------------------------------------------------------------------------

def recon_lin_simple(k, d, p_a, p_b, E_lo):
    """Check R0-lin on [p_a, p_b] subset (0, 1] given c_*(p) - c_0(p) >= E_lo.

    Uses Lemma 3.4: pick eps = min(E_lo / r, 1 / (2 * d^2 * r), log(F_k(p_a)) / (2 * r * d)).
    Actually uses exact upper bounds on D_l / l and beta_l, valid smoothly up to p_b = 1.
    """
    if not is_pos(E_lo):
        return False
    r = k + 1
    pa = af(p_a)
    pb = af(p_b)
    Fa = F_k_poly(k, pa)
    logFa = Fa.log()
    # F_k(p) >= Fa on [p_a, p_b], so F_k(p)^{-d} <= Fa^{-d}
    Fmd_ub = Fa ** (-d)
    # Upper bound on D_l / l and beta_l on [p_a, p_b]:
    if p_b < 1:
        Jb = J_k(k, pb)
        omv_ub = -(arb(d) * (-pb).log1p()).expm1()
        Dl_over_l = (arb(d - 1) * Jb * Jb * omv_ub * Fmd_ub / arb(2)).min(Fmd_ub / arb(d))
        beta_ub = (arb(d - 1) * Jb).min(arb(1)) * Fmd_ub
    else:
        Dl_over_l = Fmd_ub / arb(d)
        beta_ub = Fmd_ub
    if d == 2:
        # Exact 1-line bound: D_1 <= p^{2k} / (2 * F_k^2)
        Dl_over_l = Dl_over_l.min((pb ** (2 * k)) * Fmd_ub / arb(2))
        # beta_1 = (F_k^{-2} - q * F_k^{-1}) * e^{-F(2J)/2} <= p^k * F_k^{-2}
        beta_ub = beta_ub.min((pb ** k) * Fmd_ub)
    # Choose eps = min(E_lo / r, 1 / (2 * d * d * r), logFa / (2 * r * d))
    # Note: e_l = eps * l, u_l = d * l * eps, w_l = k * u_l.
    # For l = 1..d-1: w_l <= w_max = d * (d - 1) * k * eps, u_l <= u_max = d * (d - 1) * eps.
    # Since (e^w - 1)/w is increasing and (1 - e^{-u})/u is decreasing:
    #   D_l + beta_l * (e^{w_l} - 1) < 1 - e^{-u_l}
    # follows from:
    #   Dl_over_l / (d * eps) + beta_ub * k * (e^{w_max} - 1)/w_max < (1 - e^{-u_max})/u_max.
    # Also try a smaller eps = 2 * Dl_over_l / d if w_max is large.
    eps_cap = (E_lo / arb(r)).min(logFa / arb(2 * r * d))
    if not is_pos(eps_cap):
        return False
    for eps_cand in (eps_cap.min(arb(1) / arb(2 * d * d * r)),
                     eps_cap.min(arb(2) * Dl_over_l / arb(d)),
                     eps_cap):
        eps = lo_ball(eps_cand)
        if not is_pos(eps) or not is_le(eps, E_lo / arb(r)):
            continue
        if not is_lt(arb(r * (d - 1)) * eps, logFa):
            continue
        u_max = arb(d * (d - 1)) * eps
        w_max = arb(k) * u_max
        if not is_lt(w_max, arb(10)):
            continue
        # (e^w - 1)/w <= e^{w_max} (even tighter: w_max.expm1() / w_max)
        ew_fac = w_max.expm1() / w_max
        eu_fac = (-(-u_max).expm1()) / u_max
        if is_lt(Dl_over_l / (arb(d) * eps) + beta_ub * arb(k) * ew_fac, eu_fac):
            return True
    return False


def recon_quad_buckets(k, d, p_a, p_b, E_lo, buckets, D_bucket_lo):
    """Check R0-quad (eps -> 0^+ continuity, Lemma 3.4) on [p_a, p_b] subset (0, 1/2].

    buckets is a list of (l_lo, l_hi) partitioning {1, ..., d - 1}.
    D_bucket_lo[i] is a lower bound on Delta_{d, l}(p) / (l * (d - l)) for all l in [l_lo, l_hi].
    """
    if not is_pos(E_lo):
        return False
    r = k + 1
    pa = af(p_a)
    pb = af(p_b)
    Fa = F_k_poly(k, pa)
    logFa = Fa.log()
    Fmd_ub = Fa ** (-d)
    Jb = J_k(k, pb)
    omv_ub = -(arb(d) * (-pb).log1p()).expm1()
    # D_l / (l * (d - l)) <= K0 := (1/2) * Jb^2 * omv_ub * Fmd_ub
    K0 = Jb * Jb * omv_ub * Fmd_ub / arb(2)
    # Available d * kappa: for each bucket, d * (E_lo / (r * (d - l_lo)) + D_bucket_lo[i])
    dk_avail = []
    for (l_lo, _l_hi), dlo in zip(buckets, D_bucket_lo):
        dk_avail.append(arb(d) * (E_lo / arb(r * (d - l_lo)) + dlo))
    dk_max = arb_min_list(dk_avail)
    if not is_pos(dk_max):
        return False
    # Choose dk = min(dk_max * 99/100, C * K0) for a few C values
    # u_l = dk * l * (d - l) <= dk * d^2 / 4, w_l = dk * k * l * (d - 1) <= dk * k * (d - 1)^2
    # beta_l <= (d - l) * Jb * Fmd_ub, so beta_l * w_l / u_l <= k * (d - 1) * Jb * Fmd_ub
    bw = arb(k * (d - 1)) * Jb * Fmd_ub
    for cf in (Fraction(102, 100), Fraction(11, 10), Fraction(5, 4), Fraction(3, 2), Fraction(2, 1)):
        dk = (af(cf) * K0).min(dk_max * af(Fraction(99, 100)))
        if not is_pos(dk):
            continue
        if not is_lt(dk, dk_max):
            continue
        # r * (d - 1)^2 * kappa = r * (d - 1)^2 * dk / d < logFa
        if not is_lt(arb(r * (d - 1) * (d - 1)) * dk / arb(d), logFa):
            continue
        u_max = dk * arb(d * d) / arb(4)
        w_max = dk * arb(k * (d - 1) * (d - 1))
        if not is_lt(w_max, arb(10)):
            continue
        ew_fac = w_max.expm1() / w_max
        eu_fac = (-(-u_max).expm1()) / u_max
        if is_lt(K0 / dk + bw * ew_fac, eu_fac):
            return True
    return False


def recon_exact_small(k, d, p_a, p_b, E_lo, D_lo_list):
    """Exact Lemma 3.4 reconstruction check on [p_a, p_b] subset (0, 1] for small d.

    D_lo_list[l - 1] is a rigorous lower bound on Delta_{d, l}(p) for l = 1..d-1.
    Smooth up to p_b = 1 (uses F(dJ) = log1p(F_k^{-d} - q^d) and
    F(lJ) = log1p(q^{d-l} F_k^{-l} - q^d)).
    """
    if not is_pos(E_lo):
        return False
    r = k + 1
    pa = af(p_a)
    pb = af(p_b)
    Fa = F_k_poly(k, pa)
    logFa = Fa.log()
    F_iv = F_k_mono(k, p_a, p_b)
    q_iv = (arb(1) - pb).union(arb(1) - pa)
    # Compute exact F(dJ), F(lJ), D_l, beta_l on [p_a, p_b].
    # Note F_k^{-d} - q^d = F_k^{-d} * (1 - Q^d); at p_b = 1, Q = 0.
    # 1 - Q^m = 1 - exp(-m * J_k(p)) is increasing in p.
    Ja = J_k(k, pa)
    Jb = None if p_b == 1 else J_k(k, pb)

    def omQm(m):
        hi = arb(1) if p_b == 1 else -(arb(-m) * Jb).expm1()
        lo = -(arb(-m) * Ja).expm1()
        return lo.union(hi)

    Fmd = F_iv ** (-d)
    FdJ = (Fmd * omQm(d)).log1p()
    Fa_md = Fa ** (-d)
    if p_b < 1:
        omv_ub = -(arb(d) * (-pb).log1p()).expm1()
        # Peano kernel: D_l = J^2 * int_0^d G_l(t) F''(t*J) dt, F''(z) = F'(z)*(1 - F'(z)).
        # On [j*J, (j+1)*J], F'(z) lies in [x_j(p_b), x_{j+1}(p_a)] since x_j(p) decreases in p.
        qa = arb(1) - pa
        qb = arb(1) - pb
        Fb = F_k_poly(k, pb)
        omv_a = -(arb(d) * (-pa).log1p()).expm1()
        omv_b = omv_ub
        half = af(Fraction(1, 2))
        x_lo_list = []
        x_hi_list = []
        for j in range(d + 1):
            tb_j = (qb ** (d - j)) * (Fb ** (-j))
            ta_j = (qa ** (d - j)) * (Fa ** (-j))
            x_lo_list.append(tb_j / (omv_b + tb_j))
            x_hi_list.append(ta_j / (omv_a + ta_j))
        M_seg = []
        for j in range(d):
            xl = x_lo_list[j]
            xh = x_hi_list[j + 1]
            if is_le(xh, half):
                mj = xh * (arb(1) - xh)
            elif is_le(half, xl):
                mj = xl * (arb(1) - xl)
            else:
                mj = af(Fraction(1, 4))
            M_seg.append(mj.min(omv_ub * Fa_md))
    else:
        M_seg = None
    Dl_list = []
    beta_list = []
    for l in range(1, d):
        sl = d - l
        # v * (e^{lJ} - 1) = q^{d-l} * F_k^{-l} * (1 - Q^l)
        FlJ = ((q_iv ** sl) * (F_iv ** (-l)) * omQm(l)).log1p()
        a_l = af(Fraction(l, d))
        Dl = a_l * FdJ - FlJ
        # beta_l = v * (e^{dJ} - e^{lJ}) * e^{-a_l * FdJ} = F_k^{-d} * (1 - Q^{d-l}) * e^{-a_l * FdJ}
        beta = Fmd * omQm(sl) * (-a_l * FdJ).exp()
        if p_b < 1:
            pk_sum = arb(0)
            for j in range(d):
                if j < l:
                    wt_j = af(Fraction(sl * (2 * j + 1), 2 * d))
                else:
                    wt_j = af(Fraction(l * (2 * (d - j) - 1), 2 * d))
                pk_sum = pk_sum + wt_j * M_seg[j]
            Dl = Dl.min(Jb * Jb * pk_sum)
            beta = beta.min(arb(sl) * Jb * Fa_md)
        Dl_list.append(Dl)
        beta_list.append(beta)
    # Also note for d=2, D_1 = (1/2) * log1p(v*(1-v)*(e^J-1)^2 / (1-v+v*e^J)^2)
    # which is tighter when F_iv is wide; keep exact Dl above (or min with it).
    if d == 2:
        Dl_list[0] = Dl_list[0].min((pb ** (2 * k)) * (Fa ** (-2)) / arb(2))
        beta_list[0] = beta_list[0].min((pb ** k) * (Fa ** (-2)))

    def test_e(e_vals):
        # e_vals = [e_1, ..., e_d], all must be strictly positive (and <= avail)
        if not is_pos(e_vals[d - 1]):
            return False
        if not is_le(e_vals[d - 1], arb(d) * E_lo / arb(r)):
            return False
        for l in range(1, d):
            if not is_pos(e_vals[l - 1]):
                return False
            if not is_le(e_vals[l - 1], arb(l) * E_lo / arb(r) + D_lo_list[l - 1]):
                return False
        diffs = [e_vals[0]] + [e_vals[i] - e_vals[i - 1] for i in range(1, d)]
        be = diffs[0]
        for df in diffs[1:]:
            be = be.max(df)
        for l in range(1, d):
            el = e_vals[l - 1]
            # rho_l < log(1/q_0): sufficient is el + k*l*be < logFa + FdJ/d
            if not is_lt(el + arb(k * l) * be, logFa + FdJ / arb(d)):
                return False
            u = arb(d) * el
            w = arb(d * k * l) * be
            if not is_lt(w, arb(10)):
                return False
            lhs = -(-Dl_list[l - 1]).expm1() + beta_list[l - 1] * w.expm1()
            rhs = -(-u).expm1()
            if not is_lt(lhs, rhs):
                return False
        return True

    E_r = lo_ball(E_lo / arb(r))
    # First try the minimal fixed-point candidate (verified rigorously by test_e).
    be_fp = arb(0)
    slack = af(Fraction(1001, 1000))
    for _ in range(12):
        er = []
        ok_fp = True
        for l in range(1, d):
            w_fp = arb(d * k * l) * be_fp
            if not is_lt(w_fp, arb(10)):
                ok_fp = False
                break
            need = (-(-Dl_list[l - 1]).expm1() + beta_list[l - 1] * w_fp.expm1()).upper()
            if not (is_pos(need) and is_lt(need, af(Fraction(99, 100)))):
                ok_fp = False
                break
            el_fp = ((-(-need).log1p()) * slack / arb(d)).upper()
            er.append(el_fp)
        if not ok_fp:
            break
        ed_fp = lo_ball((arb(d) * E_r * af(Fraction(99, 100))).min(er[d - 2]))
        if test_e(er + [ed_fp]):
            return True
        be_new = er[0]
        for j in range(1, d - 1):
            be_new = be_new.max(er[j] - er[j - 1])
        be_fp = be_new.upper()

    # Try quadratic e_l = eps * l + kap * l * (d - l)
    for fc in (Fraction(1, 1000), Fraction(1, 100), Fraction(1, 20), Fraction(1, 10),
               Fraction(1, 5), Fraction(2, 5), Fraction(3, 5), Fraction(4, 5), Fraction(99, 100)):
        eps = E_r * af(fc)
        k_caps = []
        for l in range(1, d):
            k_caps.append((E_r - eps + D_lo_list[l - 1] / arb(l)) / arb(d - l))
        kmax = lo_ball(arb_min_list(k_caps))
        if not is_pos(kmax):
            kmax = arb(0)
        for fk_num in (99, 95, 90, 80, 65, 50, 35, 20, 10, 0):
            kap = kmax * af(Fraction(fk_num, 100))
            e_vals = [eps * arb(l) + kap * arb(l * (d - l)) for l in range(1, d + 1)]
            if test_e(e_vals):
                return True
    # For d == 3, also try free (e_1, e_2, e_3) grid (with e_3 = min(e3m, e1 + e2))
    if d == 3:
        e1m = lo_ball(E_r + D_lo_list[0])
        e2m = lo_ball(arb(2) * E_r + D_lo_list[1])
        e3m = lo_ball(arb(3) * E_r)
        for i1 in range(1, 20):
            e1 = e1m * af(Fraction(i1, 20))
            for i2 in range(1, 20):
                e2 = e2m * af(Fraction(i2, 20))
                e3 = (e3m * af(Fraction(99, 100))).min(e1 + e2)
                if test_e([e1, e2, e3]):
                    return True
    return False


# ---------------------------------------------------------------------------
# Section [a]: Symbolic identities and exact rational/constant checks
# ---------------------------------------------------------------------------

def run_section_a(chk):
    sec = "a"
    p, pk, k, d, Qd, qd, x = sp.symbols("p pk k d Qd qd x")
    q = 1 - p
    Q = 1 - pk
    r = k + 1
    F = Q / q
    a = (p - k * pk + (k - 1) * p * pk) / q ** 2
    w = k * F - a
    Md = d * p / (1 - qd)
    D = q * (d * a + w * Md + k * d * pk)
    bval = Qd + (1 - Qd) * qd

    chk.check_zero(sec, "L2.2 a+k*pk = p*(r*F-w)", a + k * pk - p * (r * F - w))
    chk.check_zero(sec, "L2.2 q*w = k - p*F", q * w - (k - p * F))
    chk.check_zero(sec, "L4.2 D = r*d*p*Q + q*w*Md*qd", D - (r * d * p * Q + q * w * Md * qd))

    cp = (k * (Qd / Q) * (1 - qd) / (d * p) + (qd / q) * (1 - Qd) / (d * pk)) / bval
    z_req = D * cp - k * r
    psi_k0 = w * Md * (1 - Qd) / (d * pk) + (a + w * pk - k ** 2 * pk) * (1 - Qd / Q) / pk - w
    chk.check_zero(sec, "L4.2 z_req = (q^d/b)*psi_k(0)", z_req - (qd / bval) * psi_k0)
    chk.check_zero(sec, "L4.2 k=2 a+w*p^2-4p^2 = p*q^2", p + (2 + p) * p ** 2 - 4 * p ** 2 - p * q ** 2)

    # Score identities and closed forms for k = 2..8
    for kv in range(2, 9):
        ak = sum(s * p ** s for s in range(1, kv))
        wk = kv + sum((kv - s) * p ** s for s in range(1, kv))
        bk = sum(sp.Rational(s * (kv - s), kv - 1) * p ** s for s in range(1, kv))
        def sc(mv):
            return sum(sp.Rational(kv, sp.binomial(kv, j)) * p ** (kv - j) * sp.binomial(mv, j)
                       for j in range(1, kv + 1))
        chk.check_zero(sec, f"L2.2 sc(k) k={kv}", sc(kv) - (ak + wk))
        chk.check_zero(sec, f"L2.2 sc(k-1) k={kv}", sc(kv - 1) - ak)
        chk.check_zero(sec, f"L2.2 sc(k-2) k={kv}", sc(kv - 2) - (ak - bk))
        chk.check_zero(sec, f"L2.2 a_k closed k={kv}", ak - a.subs({k: kv, pk: p ** kv}))
        chk.check_zero(sec, f"L2.2 w_k closed k={kv}", wk - w.subs({k: kv, pk: p ** kv}))
        nv = kv - 1
        s2_cl = (p * (1 + p) - p ** kv * ((nv + 1) ** 2 - (2 * nv * nv + 2 * nv - 1) * p + nv * nv * p ** 2)) / q ** 3
        chk.check_zero(sec, f"L2.2 b_k closed k={kv}", bk - (kv * ak - s2_cl) / nv)

    # phi'(x) and phi''(x)
    phi = x / (1 - sp.exp(-x))
    phip = sp.diff(phi, x)
    phipp = sp.diff(phip, x)
    chk.check_zero(sec, "L2.2 phi'-1/2",
                   (phip - sp.Rational(1, 2) - (sp.sinh(x) - x) / (2 * (sp.cosh(x) - 1))).rewrite(sp.exp))
    chk.check_zero(sec, "L2.2 1-phi'", 1 - phip - sp.exp(-x) * (sp.exp(-x) - 1 + x) / (1 - sp.exp(-x)) ** 2)
    chk.check_zero(sec, "L2.2 phi''", phipp - sp.exp(x) * (x * (sp.exp(x) + 1) - 2 * (sp.exp(x) - 1)) / (sp.exp(x) - 1) ** 3)

    # Mhat identities and Lemma 2.3
    chk.check_zero(sec, "L2.3 Mhat_3", 3 * p / (1 - q ** 2 + p * q) - 3 / (3 - 2 * p))
    chk.check_zero(sec, "L2.3 Mhat_4", 4 * p / (1 - q ** 3 + p * q) - 4 / (2 - p) ** 2)
    chk.check_zero(sec, "L2.3 Mhat_3 - M_2", 3 / (3 - 2 * p) - 2 * p / (1 - q ** 2) - p / ((3 - 2 * p) * (2 - p)))
    chk.check_zero(sec, "L2.3 1 - q*M_3", 1 - q * 3 * p / (1 - q ** 3) - (1 - q) ** 2 / (1 + q + q ** 2))
    chk.check_zero(sec, "L2.3 q*M_4 - 1", 4 * q - (1 + q + q ** 2 + q ** 3) - (1 - q) * (q ** 2 + 2 * q - 1))
    chk.check_zero(sec, "L4.1 (1-p^2)^2 - q", (1 - p ** 2) ** 2 - q - p * (1 - 2 * p + p ** 3))
    chk.check_zero(sec, "L4.1 (1-p^2)^2/q - 1", (1 - p ** 2) ** 2 / q - 1 - p * (1 - p - p ** 2))
    chk.check_zero(sec, "L5.1 M_3 - Mhat_3", 3 * p / (1 - q ** 3) - 3 / (3 - 2 * p) - 3 * p * q / ((3 - 3 * p + p ** 2) * (3 - 2 * p)))
    chk.check_zero(sec, "L5.1 M_4 - Mhat_4", 4 * p / (1 - q ** 4) - 4 / (2 - p) ** 2 - 4 * p * q / ((4 - 6 * p + 4 * p ** 2 - p ** 3) * (2 - p)))
    chk.check_zero(sec, "L7.2 M_2 - 2/(2-p^2)", 2 / (2 - p) - 2 / (2 - p ** 2) - 2 * p * q / ((2 - p) * (2 - p ** 2)))

    # Lemma 3.4 reconstruction identity
    v, eJ, edJ, elJ, eaF, u, ww = sp.symbols("v eJ edJ elJ eaF u ww")
    eFd = 1 - v + v * edJ
    eFl = 1 - v + v * elJ
    A_s = eaF / eFd
    B_s = v * (edJ - elJ) / eFd
    beta_s = v * (edJ - elJ) / eaF
    emD = eFl / eaF
    chk.check_zero(sec, "L3.4 recon identity",
                   A_s * sp.exp(-u) + B_s * sp.exp(ww) - 1
                   - A_s * ((1 - emD) + beta_s * (sp.exp(ww) - 1) - (1 - sp.exp(-u))))
    chk.check_zero(sec, "L3.4 d=2 D_1 identity",
                   (1 - v + v * eJ ** 2) - (1 - v + v * eJ) ** 2 - v * (1 - v) * (eJ - 1) ** 2)

    # Lemma 7.1 (r=3, d=2) weighted edge-cover identities (s = 1 + 1/lam, w_e = s^{m_e} - 1)
    s, lam = sp.symbols("s lam")
    T3 = (s - 1) ** 2 * s ** 4 + (2 * (s - 1) + 1) * (s ** 2 - 1) ** 2
    ZH32 = (1 + lam) ** 4 + ((1 + lam) ** 2 - 1) * ((1 + lam) ** 2 - lam ** 2) ** 2
    chk.check_zero(sec, "L7.1 T_3(1+1/lam)*lam^6 = Z_{H_{3,2}}",
                   lam ** 6 * T3.subs(s, 1 + 1 / lam) - ZH32)
    for mv in (1, 2):
        pm = s ** mv - 1
        hm = s ** (3 - mv) - 1
        FB = pm ** 2 + 2 * hm * pm ** 2 + hm ** 2 * (1 + pm) ** 2
        chk.check_zero(sec, f"L7.1 F_B = T_3 (m={mv})", FB - T3)
    ZK4 = 1 + 6 * lam + 15 * lam ** 2 + 16 * lam ** 3 + 3 * lam ** 4
    chk.check_zero(sec, "L7.1 Z_{H_{3,2}} - Z_{K_4^*} = 2*lam^4", ZH32 - ZK4 - 2 * lam ** 4)

    # Lemma 7.2 s_2(p)
    qs = sp.Symbol("qs")
    ps = 1 - qs
    chk.check_zero(sec, "L7.2 s_2(1-q)",
                   1 - 1 / (2 * ps * (1 - ps ** 2 / 2))
                   - qs * (1 - 3 * qs + qs ** 2) / (1 + qs - 3 * qs ** 2 + qs ** 3))

    # Lemma 6.1 / 7.2: d * c_0'(p) / J'(p) - 1 (with J'(p) = k * pk / (p * Q))
    wk_der = k * pk / (p * Q)
    C0_s = 1 + F ** (-d) * (1 - Qd)
    c0_ex_gen = (F ** (-d) / C0_s) * (p * F * (1 - Qd) / (k * pk) - 1)
    chk.check_zero(sec, "L6.1 d*c0'/J' - 1",
                   (d * pk * cp / wk_der - 1).subs(qd, Qd * F ** (-d)) - c0_ex_gen)

    # Lemma 5.1 exact polynomial checks via Sturm (count_roots)
    # (i) 5 <= d <= k: f(lam) < 1 on (0, 1]
    pl = lam / (1 + lam)
    f5 = (1 / (1 + sp.Rational(5, 2) * lam) + lam / (1 + lam) ** 4) * (1 + 12 * lam / (7 * (5 - lam))) * (1 - pl ** 5) ** (-5)
    num5, den5 = sp.fraction(sp.cancel((1 - f5) / lam))
    chk.check(sec, "L5.1 k=5 f(lam)<1 on (0,1]",
              num5.subs(lam, 0) * den5.subs(lam, 0) > 0
              and sp.count_roots(sp.Poly(num5, lam), 0, 1) == 0
              and sp.count_roots(sp.Poly(den5, lam), 0, 1) == 0)
    nf6, df6 = sp.fraction(sp.cancel(sp.Rational(13, 20) - f5))
    chk.check(sec, "L5.1 k=5 f(lam)<13/20 on [3/5,1]",
              nf6.subs(lam, sp.Rational(3, 5)) * df6.subs(lam, sp.Rational(3, 5)) > 0
              and sp.count_roots(sp.Poly(nf6, lam), sp.Rational(3, 5), 1) == 0
              and sp.count_roots(sp.Poly(df6, lam), sp.Rational(3, 5), 1) == 0)
    # (ii) d = 3, 4, k >= 4: ratio <= 9/10 on (0, 1/2]
    for dv in (3, 4):
        Mds = sp.cancel(dv * p / (1 - q ** dv))
        Mhs = 3 / (3 - 2 * p) if dv == 3 else 4 / (2 - p) ** 2
        dMs = sp.cancel(Mds - Mhs)
        rat = (q ** (dv - 1) / (1 - p ** 4) ** dv) * ((Mds - 1) / dMs + (dv - 1) * p / (dMs * (4 * q - p))) * (Mhs + dv * (p / q) / 4) / 5
        # At p = 0, rat = 9/10, so divide by p.
        nd2, dd2 = sp.fraction(sp.cancel((sp.Rational(9, 10) - rat) / p))
        chk.check(sec, f"L5.1 d={dv} k>=4 rat<9/10 on (0,1/2]",
                  nd2.subs(p, 0) * dd2.subs(p, 0) > 0
                  and sp.count_roots(sp.Poly(nd2, p), 0, sp.Rational(1, 2)) == 0
                  and sp.count_roots(sp.Poly(dd2, p), 0, sp.Rational(1, 2)) == 0)
    # (iii) d = 2, k >= 3 on (0, 1/64] (rat < 1/2) and k >= 80 on (0, 1/2] (rat < 1/10)
    M2s = 2 / (2 - p)
    Mh2s = 2 / (2 - p ** 2)
    dM2 = sp.cancel(M2s - Mh2s)
    rat2 = (q / (1 - p ** 3) ** 2) * ((M2s - 1) / dM2 + p / (dM2 * (3 * q - p))) * (Mh2s + 2 * (p / q) / 3) / 4
    n2, d2 = sp.fraction(sp.cancel(sp.Rational(1, 2) - rat2))
    chk.check(sec, "L7.2 d=2 k>=3 rat<1/2 on (0,1/64]",
              n2.subs(p, 0) * d2.subs(p, 0) > 0
              and sp.count_roots(sp.Poly(n2, p), 0, sp.Rational(1, 64)) == 0
              and sp.count_roots(sp.Poly(d2, p), 0, sp.Rational(1, 64)) == 0)
    rat2_80 = (q / (1 - p ** 3) ** 2) * ((M2s - 1) / dM2 + p / (dM2 * (80 * q - p))) * (Mh2s + 2 * (p / q) / 80) / 81
    n2b, d2b = sp.fraction(sp.cancel(sp.Rational(1, 10) - rat2_80))
    chk.check(sec, "L7.2 d=2 k>=80 rat<1/10 on (0,1/2]",
              n2b.subs(p, 0) * d2b.subs(p, 0) > 0
              and sp.count_roots(sp.Poly(n2b, p), 0, sp.Rational(1, 2)) == 0
              and sp.count_roots(sp.Poly(d2b, p), 0, sp.Rational(1, 2)) == 0)
    # (iv) d = 2, k >= 80, q in [1/4, 1/2]: 81/100 * q + s_2(1-q)/q > 1/10
    s2q = (1 - 3 * qs + qs ** 2) / (1 + qs - 3 * qs ** 2 + qs ** 3)
    ns2, ds2 = sp.fraction(sp.cancel(sp.Rational(81, 100) * qs + s2q - sp.Rational(1, 10)))
    chk.check(sec, "L7.2 0.81*q + s2/q > 1/10 on [1/4,1/2]",
              ns2.subs(qs, sp.Rational(1, 4)) * ds2.subs(qs, sp.Rational(1, 4)) > 0
              and sp.count_roots(sp.Poly(ns2, qs), sp.Rational(1, 4), sp.Rational(1, 2)) == 0
              and sp.count_roots(sp.Poly(ds2, qs), sp.Rational(1, 4), sp.Rational(1, 2)) == 0)


# ---------------------------------------------------------------------------
# Section [b]: 1D arb enclosures and analytic-lemma constants
# ---------------------------------------------------------------------------

def run_section_b(chk):
    sec = "b"
    # B1. Lemma 5.2(a): d = 300, k >= 2, p_* = 1/(2*sqrt(300))
    d300 = arb(300)
    p_s = arb(1) / (arb(2) * d300.sqrt())
    x_s = arb(299) * p_s
    chk.check_pos(sec, "L5.2a 300*e^{-x_s} < 1", arb(1) - d300 * (-x_s).exp())
    chk.check_pos(sec, "L5.2a phi'(x_s) > 9/10", phi_prime(x_s) - af(Fraction(9, 10)))
    # d*(d-1)*p / (2*(1+p)^{d-1}) < 3/10 at d = 300 (and check (1/4)*d^{3/2}*exp(-sqrt(d)/2 + 1/6) < 3/10)
    z_300 = (d300 * d300.sqrt() / arb(4)) * (-d300.sqrt() / arb(2) + af(Fraction(1, 6))).exp()
    chk.check_pos(sec, "L5.2a z_300 < 3/10", af(Fraction(3, 10)) - z_300)
    # (1 + 0.45/d)/(1 + 0.30/d) - 1 = 0.15 / (d + 0.30) > 1/(8*d)
    chk.check_pos(sec, "L5.2a margin > 1/8", af(Fraction(15, 100)) / (arb(1) + af(Fraction(3, 3000))) - af(Fraction(1, 8)))

    # B2. Lemma 5.2(b): k >= 12, k < d < 300, p in [1/(2*sqrt(d)), 1/2]
    # Check Q^{-d} <= (1 - 2^{-12})^{-299} < 1.08
    chk.check_pos(sec, "L5.2b Q^{-299} < 27/25",
                  af(Fraction(27, 25)) - (arb(1) - arb(1) / arb(4096)) ** (-299))
    # Check for all d in [13, 299] at k = 12 (worst k since decreasing in k):
    #   rat(d) = ((d-1)/13) * (27/25) * (15/11) * (x/(e^x - 1) + (d/12) * p * (1-p)^{d-2}) < 3/4
    #   and (1 - rat) * gap_d / (1 + z_ub) > 1/12.
    ok_52b = True
    for dv in range(13, 300):
        da = arb(dv)
        ps = arb(1) / (arb(2) * da.sqrt())
        xs = arb(dv - 1) * ps
        us = da * ps
        rat = (af(Fraction(dv - 1, 13)) * af(Fraction(27, 25)) * af(Fraction(15, 11))
               * (xs / xs.expm1() + af(Fraction(dv, 12)) * ps * (arb(1) - ps) ** (dv - 2)))
        # gap / Dc >= (1/d) * u * phi'(x) / (13*u/11 + 1/(1 + x/2)) (increasing in p)
        gap_d = us * phi_prime(xs) / (af(Fraction(13, 11)) * us + arb(1) / (arb(1) + xs / arb(2)))
        # Note (1 + gap/Dc)/(1 + z/(kr)) - 1 = (gap/Dc - z/(kr))/(1 + z/(kr)) >= (1 - rat)*(gap/Dc)/(1 + rat*gap/Dc)
        # Since gap/Dc < 1/(d-1) <= 1/12 and rat < 3/4, rat*gap/Dc < 1/16 < 1/13.
        marg = (arb(1) - rat) * gap_d * af(Fraction(13, 14))
        if not (is_lt(rat, af(Fraction(3, 4))) and is_pos(marg - af(Fraction(1, 12)))):
            ok_52b = False
            break
    chk.check(sec, "L5.2b all d in [13, 299] rat<3/4 and marg>1/12", ok_52b)

    # B3. Lemma 5.3(i): k = 2, d >= 300, heavy case on u in [0, 5] and u >= 5
    # On [0, 5]: 0.93 * T1_lb(u) - 0.011 - 0.5 * max(0, exp(u^2/299)*u^2 - 0.9*u) * (x/(e^x - 1)) > 3/10
    # where x = 299/300 * u, T1_lb = (1 - u/300) * exp(-2*u^2/299).
    ok_53i = True
    N = 200
    for i in range(N):
        ua = Fraction(5 * i, N)
        ub = Fraction(5 * (i + 1), N)
        u = aiv(ua, ub)
        t1_lb = (arb(1) - af(ub) / arb(300)) * (-arb(2) * af(ub) * af(ub) / arb(299)).exp()
        xa = af(ua * Fraction(299, 300))
        # x / (e^x - 1) is strictly decreasing in x, so <= value at xa
        xex = arb(1) if ua == 0 else xa / xa.expm1()
        # (1 - q^d) <= 1 - exp(-u * 60/59) <= 1 - exp(-ub * 60/59)
        omq_ub = -(-af(ub * Fraction(60, 59))).expm1()
        # (exp(u^2/299) * u^2 * omq_ub - 0.9 * u)
        inner = (u * u / arb(299)).exp() * u * u * omq_ub - af(Fraction(9, 10)) * u
        loss = arb(0).max(inner) * xex / arb(2)
        val = af(Fraction(93, 100)) * t1_lb - af(Fraction(11, 1000)) - loss
        if not is_pos(val - af(Fraction(3, 10))):
            ok_53i = False
            break
    chk.check(sec, "L5.3(i) k=2 d>=300 heavy u in [0, 5] > 3/10", ok_53i)
    # At u >= 5: u^2 * (x/(e^x - 1)) is decreasing for u >= 3 (since (u^3/(e^u-1))' < 0 for u >= 3).
    # Check at u = 5 with 0.9*u subtracted: (1.29*u^2 - 0.9*u) * x/(e^x-1) <= 1.29*u^2*x/(e^x-1) - 0.9*u*x/(e^x-1)
    # Simpler: split [5, 6] and [6, inf).
    ok_53i_hi = True
    for i in range(20):
        ua = Fraction(5) + Fraction(i, 20)
        ub = Fraction(5) + Fraction(i + 1, 20)
        u = aiv(ua, ub)
        t1_lb = (arb(1) - af(ub) / arb(300)) * (-arb(2) * af(ub) * af(ub) / arb(299)).exp()
        xa = af(ua * Fraction(299, 300))
        loss = (u * u / arb(299)).exp() * u * u * (xa / xa.expm1()) / arb(2)
        if not is_pos(af(Fraction(93, 100)) * t1_lb - af(Fraction(11, 1000)) - loss - af(Fraction(1, 5))):
            ok_53i_hi = False
            break
    # u >= 6: t1_lb >= 0.97 * exp(-0.501), loss <= 0.5 * 1.29 * 36 * (5.98 / (e^{5.98} - 1))
    x6 = af(Fraction(6 * 299, 300))
    t1_6 = af(Fraction(97, 100)) * (-af(Fraction(501, 1000))).exp()
    loss_6 = af(Fraction(129, 200)) * arb(36) * (x6 / x6.expm1())
    ok_53i_hi = ok_53i_hi and is_pos(af(Fraction(93, 100)) * t1_6 - af(Fraction(11, 1000)) - loss_6 - af(Fraction(1, 10)))
    chk.check(sec, "L5.3(i) k=2 d>=300 heavy u >= 5 > 1/10", ok_53i_hi)

    # B4. Lemma 5.3(2)-(3): k >= 3, d >= 300, heavy case on u in [0, 5] and u >= 5.
    # Uses (A1 + A2)/(B1 + B2) <= max(A1/B1, A2/B2) and M_{d-1}*psi(d-2) > q*p*(k/2 + q).
    ok_53ii = True
    q_min = af(Fraction(97, 100))
    N_ii = 800
    for i in range(N_ii):
        ua = Fraction(5 * i, N_ii)
        ub = Fraction(5 * (i + 1), N_ii)
        xa = af(ua * Fraction(299, 300))
        xex = arb(1) if ua == 0 else xa / xa.expm1()
        ub_a = af(ub)
        term_ab = (ub_a * phi_fn(ub_a) / (arb(2) * phi_prime(xa))).max(ub_a * ub_a / arb(2))
        # 3*u / ((k/2 + q) * q^3) = 6*u / ((k + 2*q) * q^3) at k = 3
        term_c = arb(6) * ub_a / ((arb(3) + arb(2) * q_min) * (q_min ** 3))
        term_q = af(Fraction(3, 100)) * ub_a * ub_a / (q_min ** 3)
        loss = (term_ab + term_c + term_q) * xex / arb(3)
        t1_lb = (arb(1) - ub_a / arb(300)) * (-af(Fraction(3, 2)) * ub_a * ub_a / arb(299)).exp()
        if not is_pos(af(Fraction(95, 100)) * t1_lb - af(Fraction(7, 1000)) - loss - af(Fraction(1, 5))):
            ok_53ii = False
            break
    # u >= 5: phi(u) <= 1 + u, phi'(x) >= 1/2, so term_ab <= u*(1+u);
    # both u^2/(e^x-1) and u^3/(e^x-1) decrease for u >= 3.
    x5 = af(Fraction(5 * 299, 300))
    loss_5 = (arb(30) + arb(10) / (q_min ** 3) + af(Fraction(75, 100)) / (q_min ** 3)) * (x5 / x5.expm1()) / arb(3)
    t1_5 = q_min * (-af(Fraction(3, 2)) * af(Fraction(251, 1000))).exp()
    ok_53ii = ok_53ii and is_pos(af(Fraction(95, 100)) * t1_5 - af(Fraction(7, 1000)) - loss_5 - af(Fraction(1, 10)))
    chk.check(sec, "L5.3(ii) k>=3 d>=300 heavy > 1/5 on [0,5], > 1/10 on [5,inf)", ok_53ii)

    # B5. Lemma 5.3(iii): k >= 12, k < d < 300, heavy case (u <= sqrt(300)/2 < 9, q >= 0.86, x >= 12/13 * u)
    # Using (A1+A2)/(B1+B2) <= u*(1+u), term_c = 6*u/(12*q^3) = u/(2*q^3),
    # Q^{-d} - 1 <= 0.01 * d * p^2 (since p < 0.14, p^{10} < 10^{-8}).
    # Note max_{x>=0} x^2/(e^x-1) < 0.65 and max_{x>=0} x^3/(e^x-1) < 1.43.
    ok_53iii = True
    q12 = af(Fraction(86, 100))
    t1_12 = q12 * (-af(Fraction(12, 11)) * af(Fraction(25, 98))).exp()
    br_12 = af(Fraction(72, 100)) * t1_12 - af(Fraction(23, 1000))
    for i in range(180):
        ua = Fraction(9 * i, 180)
        ub = Fraction(9 * (i + 1), 180)
        xa = af(ua * Fraction(12, 13))
        xex = arb(1) if ua == 0 else xa / xa.expm1()
        ub_a = af(ub)
        loss = (ub_a * (arb(1) + ub_a) + ub_a / (arb(2) * q12 ** 3)
                + af(Fraction(1, 100)) * ub_a * ub_a / (q12 ** 3)) * xex / arb(12)
        if not is_pos(br_12 - loss - af(Fraction(1, 5))):
            ok_53iii = False
            break
    chk.check(sec, "L5.3(iii) k>=12 k<d<300 heavy > 1/5", ok_53iii)

    # B6. Lemma 5.3 light-case 1D bounds for d >= 300 (k = 2 and k >= 3) on u in [0, 6] and u >= 6.
    # Here p <= min(u/300, 29/1000), d*p^2 <= min(u^2/300, 1/4), x = (d-1)*p >= (299/300)*u.
    ok_l_k2 = True
    ok_l_k3 = True
    for i in range(240):
        ua = Fraction(6 * i, 240)
        ub = Fraction(6 * (i + 1), 240)
        ua_a = af(ua)
        ub_a = af(ub)
        pb_l = af(min(ub / 300, Fraction(29, 1000)))
        qb_l = arb(1) - pb_l
        dp2_b = af(min(ub * ub / 300, Fraction(1, 4)))
        xa = ua_a * af(Fraction(299, 300))
        fx = arb(1) + xa * xa / arb(24)
        c999 = af(Fraction(999, 1000))
        # k = 2 (e = 0): note 0.48*u - 3*dp2/0.999 >= 0 for all u >= 0 since 3*p/0.999 < 0.09 < 0.48.
        t0_2 = (af(Fraction(39, 100)) * ua_a).exp() * fx
        th_2 = qb_l * (-arb(2) * dp2_b / c999).exp() * fx
        ts1_2 = (-ub_a / af(Fraction(6 * 97, 100)) - arb(2) * dp2_b / c999).exp() * fx
        cv_2 = t0_2.min(af(Fraction(197, 100)) * th_2)
        mm_2 = (t0_2 / arb(3) + cv_2 * af(Fraction(297, 299))).min(
            af(Fraction(99, 100)) * ts1_2 + cv_2 / arb(3))
        mr_alt_2 = af(Fraction(99, 100)) * ts1_2 + arb(2) * (t0_2 / arb(3)).min(af(Fraction(99, 100)) * th_2)
        if not (is_pos(th_2 - af(Fraction(99, 100)))
                and is_pos(mm_2 - af(Fraction(6, 5)))
                and is_pos(mr_alt_2 - af(Fraction(6, 5)))):
            ok_l_k2 = False
        # k >= 3 (e = 3): 0.48*u - 1.55*dp2/0.999 >= 0.43*u since 1.55*p/0.999 < 0.05.
        t0_3 = (af(Fraction(43, 100)) * ua_a).exp() * fx
        th_3 = (qb_l ** 4) * (-af(Fraction(4, 5)) * dp2_b / c999).exp() * fx
        ts1_3 = (qb_l ** 3) * (-ub_a / af(Fraction(4 * 97, 100)) - af(Fraction(4, 5)) * dp2_b / c999).exp() * fx
        cv_3 = t0_3.min(af(Fraction(197, 100)) * th_3)
        mm_3 = (t0_3 / arb(4) + cv_3 * af(Fraction(298, 299))).min(
            af(Fraction(99, 100)) * ts1_3 + cv_3 / arb(4))
        mr_alt_3 = af(Fraction(99, 100)) * ts1_3 + arb(3) * (t0_3 / arb(4)).min(af(Fraction(99, 100)) * th_3)
        if not (is_pos(th_3 - af(Fraction(99, 100)))
                and is_pos(mm_3 - af(Fraction(23, 20)))
                and is_pos(mr_alt_3 - af(Fraction(23, 20)))):
            ok_l_k3 = False
    # For u >= 6: dp2 <= 1/4, q >= 97/100, fx >= 1 + (6*299/300)^2 / 24, and t0, th, cv are increasing bounds.
    fx6 = arb(1) + (af(Fraction(6 * 299, 300)) ** 2) / arb(24)
    c999 = af(Fraction(999, 1000))
    t0_2_6 = (af(Fraction(39 * 6, 100))).exp() * fx6
    th_2_6 = af(Fraction(97, 100)) * (-af(Fraction(1, 2)) / c999).exp() * fx6
    cv_2_6 = t0_2_6.min(af(Fraction(197, 100)) * th_2_6)
    # Split [6, inf) into [6, 10] (retaining ts1) and [10, inf) (dropping ts1 >= 0).
    for i in range(40):
        ua = Fraction(6) + Fraction(i, 10)
        ub = Fraction(6) + Fraction(i + 1, 10)
        fx_i = arb(1) + (af(ua * Fraction(299, 300)) ** 2) / arb(24)
        t0_2i = (af(Fraction(39, 100)) * af(ua)).exp() * fx_i
        th_2i = af(Fraction(97, 100)) * (-af(Fraction(1, 2)) / c999).exp() * fx_i
        ts1_2i = (-af(ub) / af(Fraction(6 * 97, 100)) - af(Fraction(1, 2)) / c999).exp() * fx_i
        cv_2i = t0_2i.min(af(Fraction(197, 100)) * th_2i)
        if not (is_pos(af(Fraction(99, 100)) * ts1_2i + cv_2i / arb(3) - af(Fraction(6, 5)))
                and is_pos(arb(2) * (t0_2i / arb(3)).min(af(Fraction(99, 100)) * th_2i) - af(Fraction(6, 5)))):
            ok_l_k2 = False
        t0_3i = (af(Fraction(43, 100)) * af(ua)).exp() * fx_i
        th_3i = (af(Fraction(97, 100)) ** 4) * (-af(Fraction(1, 5)) / c999).exp() * fx_i
        ts1_3i = (af(Fraction(97, 100)) ** 3) * (-af(ub) / af(Fraction(4 * 97, 100)) - af(Fraction(1, 5)) / c999).exp() * fx_i
        cv_3i = t0_3i.min(af(Fraction(197, 100)) * th_3i)
        if not (is_pos(af(Fraction(99, 100)) * ts1_3i + cv_3i / arb(4) - af(Fraction(23, 20)))
                and is_pos(arb(3) * (t0_3i / arb(4)).min(af(Fraction(99, 100)) * th_3i) - af(Fraction(23, 20)))):
            ok_l_k3 = False
    fx10 = arb(1) + (af(Fraction(10 * 299, 300)) ** 2) / arb(24)
    th_2_10 = af(Fraction(97, 100)) * (-af(Fraction(1, 2)) / c999).exp() * fx10
    t0_2_10 = af(Fraction(39, 10)).exp() * fx10
    th_3_10 = (af(Fraction(97, 100)) ** 4) * (-af(Fraction(1, 5)) / c999).exp() * fx10
    t0_3_10 = af(Fraction(43, 10)).exp() * fx10
    ok_l_k2 = (ok_l_k2 and is_pos(th_2_6 - af(Fraction(99, 100)))
               and is_pos(cv_2_6 - arb(2))
               and is_pos(t0_2_10.min(af(Fraction(197, 100)) * th_2_10) / arb(3) - af(Fraction(6, 5))))
    ok_l_k3 = (ok_l_k3 and is_pos(t0_3_10.min(af(Fraction(197, 100)) * th_3_10) / arb(4) - af(Fraction(23, 20))))
    chk.check(sec, "L5.3 light k=2 d>=300 > 6/5", ok_l_k2)
    chk.check(sec, "L5.3 light k>=3 d>=300 > 23/20", ok_l_k3)
    # Also check R_def(u=5) lower bound: 299 * exp(-5*60/(2*59)) / (1 + 25/24) > 11
    R5_lb = (-af(Fraction(150, 59))).exp() / (arb(1) + af(Fraction(25, 24)))
    chk.check_pos(sec, "L5.3 299*R_lb(5) > 11", arb(299) * R5_lb - arb(11))

    # B7. Lemma 5.3(3) light case for k >= 12, d in [13, 299] (16 subintervals of [0, p_hi]).
    ok_l12 = True
    for dv in range(13, 300):
        sh = (dv + 1) // 2
        # Upper bound on s1 = a_star - 1 for ALL k >= 12:
        # cap_k(2) <= cap_{12}(2) = 6*(d-2)/11, so a_star(k, d) <= a_star(12, d).
        s1_max = compute_a_star(12, dv) - 1
        # Upper bound on 1/(2*sqrt(d)) as Fraction: ceil(10000 / (2*sqrt(d))) / 10000
        # Find smallest int M with M^2 * 4 * d >= 10000^2
        lo_m, hi_m = 1, 2000
        while lo_m < hi_m:
            mid = (lo_m + hi_m) // 2
            if mid * mid * 4 * dv >= 100000000:
                hi_m = mid
            else:
                lo_m = mid + 1
        p_hi = Fraction(lo_m, 10000)
        # Note: for k >= 12, H_k(s) >= H_{12}(s) and T_{s, k} >= T_{s, 12} and Q_k >= Q_{12}.
        # So dividing by R_{12} (with e = 2), k = 12 is strictly the worst case for ALL k >= 12.
        # Also s1 in [sh, s1_max], and g_0(s) + cv*(d-s) is quasiconcave, so min on [2, s1_max] is at 2 or s1_max.
        ns = 16
        for i in range(ns):
            pa = p_hi * Fraction(i, ns)
            pb = p_hi * Fraction(i + 1, ns)
            p_a = af(pa)
            p_b = af(pb)
            # Lower bound on T_{s, 12} / R_{12} = q^{s + 2 - (d-1)/2} * Q_{12}^d * (1-p^2)^{12(d-s)/11} * (1 + x^2/24)
            xa = arb(dv - 1) * p_a
            fac_x = arb(1) + xa * xa / arb(24)
            Q_lb = (arb(1) - p_b ** 12) ** dv
            def tr_lb(sv):
                exp_q = Fraction(2 * (sv + 2) - (dv - 1), 2)
                if exp_q >= 0:
                    qf = (af(exp_q) * (-p_b).log1p()).exp()
                else:
                    qf = (af(exp_q) * (-p_a).log1p()).exp()
                r2f = (af(Fraction(12 * (dv - sv), 11)) * (-(p_b * p_b)).log1p()).exp()
                return qf * r2f * Q_lb * fac_x
            H2 = af(Fraction(dv - 1) - cap_frac(12, dv, 2))
            Hsh = af(Fraction(dv - 1) - cap_frac(12, dv, sh))
            Hs1 = af(Fraction(dv - 1) - cap_frac(12, dv, s1_max))
            tr1 = tr_lb(1)
            tr2 = tr_lb(2)
            trsh = tr_lb(sh)
            trs1 = tr_lb(s1_max)
            g2 = tr2 * H2
            gsh = trsh * Hsh
            gs1 = trs1 * Hs1
            cv = tr1.min(g2).min(gsh / arb(sh - 1))
            mm = (g2 + cv * arb(dv - 2)).min(gs1 + cv * arb(dv - s1_max))
            mr = g2.min(gs1) + arb(12) * g2.min(gsh)
            m0 = arb(13 * (dv - 1)) * tr1
            mn = arb_min_list([m0, mr, mm]) / arb(dv - 1)
            if not is_pos(mn - af(Fraction(21, 20))):
                ok_l12 = False
                break
        if not ok_l12:
            break
    chk.check(sec, "L5.3 light k>=12 d in [13, 299] z_light/z_req > 21/20", ok_l12)

    # B7b. Lemma 5.3(iv): k in [2, 11], d in [max(5, k+1), 299], u <= 1/128 light-case exact check.
    ok_53iv = True
    for kv in range(2, 12):
        s0 = 3 if kv == 2 else 2
        ev = 0 if kv == 2 else 3
        for dv in range(max(5, kv + 1), 300):
            sh = (dv + 1) // 2
            s1 = compute_a_star(kv, dv) - 1
            Hs0 = Fraction(dv - 1) - cap_frac(kv, dv, s0)
            Hsh = Fraction(dv - 1) - cap_frac(kv, dv, sh)
            Hs1 = Fraction(dv - 1) - cap_frac(kv, dv, s1)
            zm0 = Fraction(3 * (dv - 3)) if kv == 2 else Fraction((kv + 1) * (dv - 1))
            if kv == 2:
                zm1 = min(Hs0 + 2 * (dv - 1 - s0), Hs1 + 2 * (dv - 1 - s1))
            else:
                zm1 = min(Hs0 + kv * (dv - s0), Hs1 + kv * (dv - s1))
            zmr = min(Hs0, Hs1) + kv * min(Hs0, Hsh)
            cv = min(Fraction(1), Hs0 / (s0 - 1), Hsh / (sh - 1))
            zmm = min(Hs0 + cv * (dv - s0), Hs1 + cv * (dv - s1))
            zl0 = min(zm0, zm1, zmr, zmm)
            # For p <= 1/(128*d): q^{-e} <= (1 - 1/(128*d))^{-e}, Q^{-d} <= 1/(1 - d*p^2) <= 1/(1 - 1/(16384*d)).
            p_max = Fraction(1, 128 * dv)
            R_ub = ((Fraction(1) - p_max) ** (-ev)) / (Fraction(1) - Fraction(1, 16384 * dv))
            if zl0 * Fraction(127, 128) - (dv - 1) * R_ub <= Fraction(kv, 5):
                ok_53iv = False
                break
        if not ok_53iv:
            break
    chk.check(sec, "L5.3(iv) light k in [2,11] d in [max(5,k+1),299] > k/5", ok_53iv)

    # B8. Lemma 5.4: k = 2, d >= 300, 1D 3-way split on u_0 in [1/10, 5] (c = 3/10)
    splits = [(Fraction(0), Fraction(1, 3)),
              (Fraction(1, 3), Fraction(2, 3)),
              (Fraction(2, 3), Fraction(1))]
    for a_prev, a_hi in splits:
        # Integrate from 0 to 5 in 1600 steps (step 1/320; 1/10 = 32/320).
        # Note: on [0, 1/10] we accumulate; on [1/10, 5] we check lhs(u_a) > 1.02 * rhs_ub([u_a, u_b]).
        M = 1600
        f_lo = arb(0)
        g_lo = arb(0)
        ok_sp = True
        for i in range(M):
            ua = Fraction(5 * i, M)
            ub = Fraction(5 * (i + 1), M)
            ua_a = af(ua)
            ub_a = af(ub)
            # Check on [ua, ub] once ua >= 1/10
            if ua >= Fraction(1, 10):
                # rhs(u) = 0.5 * 1.001 * u^4 * (1 - exp(-60*u/59)) * exp(-u + u^2/600)
                rhs_ub = (af(Fraction(1001, 2000)) * (ub_a ** 4)
                          * (-(-ub_a * af(Fraction(60, 59))).expm1())
                          * (-ua_a + ub_a * ub_a / arb(600)).exp())
                lhs_lo = f_lo + g_lo / (arb(3) * af(Fraction(1) - a_prev))
                if not is_pos(lhs_lo - af(Fraction(102, 100)) * rhs_ub):
                    ok_sp = False
                    break
            # Accumulate using exact int_{ua}^{ub} u^4 du and int_{ua}^{ub} u^3 du.
            D_ub = ub_a + arb(2) * phi_fn(ub_a) + arb(2) * ub_a * ub_a / arb(300)
            zb = af(a_hi * Fraction(60, 59)) * ub_a
            # iy(z) = int_0^1 y e^{-y z} dy = phi'(z) / phi(z)^2 is decreasing in z.
            iy_lb = phi_prime(zb) / (phi_fn(zb) ** 2)
            T_lb = (-ub_a * af(Fraction(60, 59))).exp()
            t1 = (arb(2) * (arb(1) - ub_a / arb(300)) * phi_fn(ua_a)
                  * (arb(1) - ub_a * ub_a / arb(300)) * iy_lb)
            t2 = (arb(4) - ub_a / arb(300)) / phi_fn(af(a_hi) * ub_a)
            du5 = (ub_a ** 5 - ua_a ** 5) / arb(5)
            f_lo = lo_ball(f_lo + du5 * T_lb * (t1 + t2) / D_ub)
            # pd2_d / u = (2*(59/60)*phi'(299*u/300) + (59/60)^2) / phi(u)
            pd2_over_u = (arb(2) * af(Fraction(59, 60)) * phi_prime(ua_a * af(Fraction(299, 300)))
                          + af(Fraction(59 * 59, 3600))) / phi_fn(ub_a)
            du4 = (ub_a ** 4 - ua_a ** 4) / arb(4)
            g_lo = lo_ball(g_lo + du4 * af(Fraction(3, 5)) * pd2_over_u / D_ub)
        # Also verify at u_0 = 5 with 1 - v replaced by 1 (for freezing on [5/d, 1/2]).
        rhs_5_full = af(Fraction(1001, 2000)) * arb(625) * (arb(-5) + af(Fraction(25, 600))).exp()
        lhs_5 = f_lo + g_lo / (arb(3) * af(Fraction(1) - a_prev))
        ok_sp = ok_sp and is_pos(lhs_5 - af(Fraction(102, 100)) * rhs_5_full)
        chk.check(sec, f"L5.4 k=2 d>=300 1D [{a_prev}, {a_hi}] > 102/100", ok_sp)

    # B9. Lemma 7.2: d = 2, k >= 80, 1D integral on c in [0, 3]:
    #   int_c^4 x / (e^x - 1) dx > (3/2) * (c / (e^c - 1))^2
    # (Gives 2 * (1209/3200) * (80/81) * (3/2) = 403/360 > 11/10.)
    # Accumulate backwards from c = 4 to c = 0 in 200 steps.
    M = 200
    ig_lo = arb(0)
    ok_72 = True
    for i in range(M - 1, -1, -1):
        ca = Fraction(4 * i, M)
        cb = Fraction(4 * (i + 1), M)
        ca_a = af(ca)
        cb_a = af(cb)
        # On [ca, cb], int_c^4 >= ig_lo (value at cb), and g(c) <= g(ca) (since x/(e^x-1) decreases)
        if cb <= Fraction(3):
            gca = arb(1) if ca == 0 else ca_a / ca_a.expm1()
            if not is_pos(ig_lo - af(Fraction(3, 2)) * gca * gca):
                ok_72 = False
                break
        # x / (e^x - 1) >= value at cb on [ca, cb]
        ig_lo = lo_ball(ig_lo + (cb_a - ca_a) * (cb_a / cb_a.expm1()))
    chk.check(sec, "L7.2 int_c^4 x/(e^x-1) > (3/2)*g(c) on [0, 3]", ok_72)
    # Also check s_2(1-q)/q >= 81/100 on [0, 1/20]
    q_iv = aiv(0, Fraction(1, 20))
    # (1 - 3q + q^2) / (1 + q - 3q^2 + q^3)
    s2_lb = (arb(1) - arb(3) * af(Fraction(1, 20))) / (arb(1) + af(Fraction(1, 20)))
    # 0.85 / 1.05 = 17/21 = 0.8095 > 4/5.
    chk.check_pos(sec, "L7.2 s_2/q > 4/5 on (0, 1/20]", s2_lb - af(Fraction(4, 5)))
    # Also check Lemma 6.2 finite d in [5, 24] at k = 20, d = 4 at k = 35, d = 3 at k = 200, d = 25
    chk.check_pos(sec, "L6.2 d=25 Case 1a", af(Fraction(1, 20)) - af(Fraction(11, 10)) * arb(625) * af(Fraction(2, 3)) ** 24)
    chk.check_pos(sec, "L6.2 d=25 Case 1b", af(Fraction(1, 20)) - af(Fraction(174, 100)) * arb(25) * af(Fraction(2, 3)) ** 23)
    ok_62 = True
    e_val = arb(1).exp()
    c63 = af(Fraction(63, 100))
    for kv, dv in [(200, 3), (35, 4)] + [(20, dd) for dd in range(5, 25)]:
        # Case 1: max over x >= 1 of 1.35 * k * d * max(d, k/x) * e^{-x} * (x / (0.63*k))^d
        #   <= max(1.35 * d^2 * k * (d / (0.63*e*k))^d, 1.35 * d * k^2 * ((d-1)/(e))^{d-1} / (0.63*k)^d)
        #   Since x in [1, k/2], x^a e^{-x} peaks at min(a, k/2).
        xm1 = af(min(Fraction(dv), Fraction(kv, 2)))
        xm2 = af(min(Fraction(dv - 1), Fraction(kv, 2)))
        b1 = af(Fraction(27, 20)) * arb(dv * dv * kv) * (xm1 / (c63 * arb(kv))) ** dv * (-xm1).exp()
        b2 = af(Fraction(27, 20)) * arb(dv * kv * kv) * (xm2 ** (dv - 1)) * (-xm2).exp() / ((c63 * arb(kv)) ** dv)
        # Case 2: 0.05 * 0.43 * d * (0.63*k)^d / ((k+1) * max(d, k)) > 2
        c2 = af(Fraction(43, 2000)) * arb(dv) * (c63 * arb(kv)) ** dv / arb((kv + 1) * max(dv, kv))
        if not (is_lt(b1, af(Fraction(1, 20))) and is_lt(b2, af(Fraction(1, 20))) and is_pos(c2 - arb(2))):
            ok_62 = False
            break
    chk.check(sec, "L6.2 Case 1 & 2 constants (d=3..24)", ok_62)
    # Auxiliary Lemma 6.2 constants.
    chk.check_pos(sec, "L6.2 1 - 1/e > 63/100", arb(1) - arb(1) / e_val - c63)
    om_e = arb(1) - arb(1) / e_val
    J_e = -om_e.log()
    chk.check_pos(sec, "L6.2 1.5*J_e/(1-1/e) < 11/10", af(Fraction(11, 10)) - af(Fraction(3, 2)) * J_e / om_e)
    chk.check_pos(sec, "L6.2 1.5*J_e/(1-1/e)^2 < 174/100", af(Fraction(174, 100)) - af(Fraction(3, 2)) * J_e / (om_e * om_e))
    chk.check_pos(sec, "L6.2 1.05*e*J_e < 27/20", af(Fraction(27, 20)) - af(Fraction(21, 20)) * e_val * J_e)
    chk.check_pos(sec, "L6.2 J(1-1/20) > 43/100", -(-(af(Fraction(19, 20)) ** 20)).log1p() - af(Fraction(43, 100)))
    chk.check_pos(sec, "L6.2 log(4/3) > 7/25", af(Fraction(4, 3)).log() - af(Fraction(7, 25)))
    chk.check_pos(sec, "L6.2 Case 2 d=25 k=2", af(Fraction(7, 500)) * (af(Fraction(3, 2)) ** 25) / arb(3) - arb(2))
    chk.check_pos(sec, "L6.2 Case 2 d=25 k=3", af(Fraction(7, 500)) * ((c63 * arb(3)) ** 25) / arb(4) - arb(2))
    # Lemma 5.1 k >= 20 R0-lin constant: (19 / (400 * 21 * 22)) * 2^18 * (3/2)^d / (1+d)^2 > 51/50 for d in [3, 20]
    ok_51_20 = True
    for dv in range(3, 21):
        val = (af(Fraction(19, 400 * 21 * 22)) * (arb(2) ** 18)
               * (af(Fraction(3, 2)) ** dv) / arb((1 + dv) * (1 + dv)))
        if not is_pos(val - af(Fraction(51, 50))):
            ok_51_20 = False
    chk.check(sec, "L5.1 k>=20 R0-lin d in [3, 20]", ok_51_20)
    # Lemma 5.4 k in [3, 11], d >= 300: u in (0, 5] and [5/d, 3^{1/k}*p_*].
    ok_54_k3 = True
    for kv in range(3, 12):
        # On (0, 5]: (1+u)^2 * u^{k-2} * exp(-0.9*u) < 300^{k-2} / (12*(k+1))
        # (using 20 * 0.6 = 12; for u in [0, 5], check 100 subintervals)
        cap_v = (arb(300) ** (kv - 2)) / arb(12 * (kv + 1))
        for i in range(100):
            ua = Fraction(5 * i, 100)
            ub = Fraction(5 * (i + 1), 100)
            ub_a = af(ub)
            lhs = ((arb(1) + ub_a) ** 2) * (ub_a ** (kv - 2)) * (-af(Fraction(9, 10)) * af(ua)).exp()
            if not is_lt(lhs, cap_v):
                ok_54_k3 = False
                break
        # On [5/d, 3^{1/k}*p_*]: max u^{2k} e^{-0.9 u} = (2k / (0.9 e))^{2k}.
        um = af(Fraction(20 * kv, 9))
        E5_lhs = (af(Fraction(5, 300)) ** (kv + 2)) / arb(720)
        rhs_max = af(Fraction(3 * (kv + 1), 5)) * ((um / arb(300)) ** (2 * kv)) * (-arb(2 * kv)).exp()
        if not is_lt(rhs_max, E5_lhs):
            ok_54_k3 = False
    chk.check(sec, "L5.4 k in [3, 11] d>=300 R0-lin", ok_54_k3)
    # Lemma 5.4 k >= 12, d > k (and k in [3, 11], d >= 300) on [3^{1/k}*p_*, 1/2]:
    # (1 + p)^d / (36 * d^2 * (k+1) * p^k) > 1; min of (1+p)^d / p^k on (0, 1/2] is at p = min(1/2, k/(d-k)).
    chk.check_pos(sec, "L5.4 (1+p)^d/p^k k=12 d=13",
                  (af(Fraction(3, 2)) ** 13) * (arb(2) ** 12) - arb(36 * 169 * 13))
    ok_54_pm = True
    for kv in range(3, 12):
        dv = 300
        lhs_pm = (af(Fraction(dv, dv - kv)) ** dv) * (af(Fraction(dv - kv, kv)) ** kv)
        if not is_pos(lhs_pm - arb(36 * dv * dv * (kv + 1))):
            ok_54_pm = False
    chk.check(sec, "L5.4 (1+p)^d/p^k k in [3,11] d=300", ok_54_pm)
    chk.check_pos(sec, "L5.4 (1+p_*)^13 > 5",
                  (arb(1) + arb(1) / (arb(2) * arb(13).sqrt())) ** 13 - arb(5))
    chk.check_pos(sec, "L5.4 400*e^{-1.9} < 60",
                  arb(60) - arb(400) * (-af(Fraction(19, 10))).exp())
    chk.check_pos(sec, "L5.4 k>=12 3^{1/k} ratio > 1",
                  arb(7) ** 10 - arb(9 * 200 * 60 * 13) * af(Fraction(101, 100)))
    # Lemma 6.1 c_ub <= (1/10) * s_d constants for d in [5, 19] (k >= 12) and d = 20 (k >= 2)
    ok_61 = True
    for dv in range(5, 20):
        F_lb = max(Fraction(12, dv), Fraction(31, 16))
        q_ub = min(Fraction(1, 2), Fraction(dv, 12))
        cub_q = Fraction(dv - 1, 12) / (F_lb ** (dv - 2))
        s1_lb = (Fraction(1) - dv * (q_ub ** (dv - 1))) / dv
        if not (cub_q <= Fraction(3, 100) and cub_q * q_ub * 10 <= s1_lb):
            ok_61 = False
    cub20_q = Fraction(19, 2) / (Fraction(3, 2) ** 18)
    ok_61 = ok_61 and (cub20_q <= Fraction(3, 100)) and (cub20_q * Fraction(1, 2) * 10 <= Fraction(9, 200))
    chk.check(sec, "L6.1 c_ub <= s_d/10 (d=5..20)", ok_61)
    # Lemma 7.2 c in [3, 5] and c >= 5 constants
    chk.check_pos(sec, "L7.2 c>=5 ratio > 2",
                  (arb(1) - (-arb(5)).exp()) ** 2 - arb(2) * arb(10) * af(Fraction(81, 80)) * arb(5) * (-arb(5)).exp())
    chk.check_pos(sec, "L7.2 c in [3,5] ratio > 2",
                  af(Fraction(27, 50)) * (arb(1) - (-arb(3)).exp()) ** 2
                  - arb(2) * af(Fraction(81, 80)) * arb(3) * (-arb(3)).exp())
    chk.check_pos(sec, "L7.2 q_iv 1-3q+q^2 > 0", arb(1) - arb(3) * q_iv + q_iv * q_iv)
    # Auxiliary transcendental constants quoted in Lemmas 5.3, 5.4, 6.2, and 7.2
    chk.check_pos(sec, "L5.3 exp(300/1199) < 129/100", af(Fraction(129, 100)) - af(Fraction(300, 1199)).exp())
    chk.check_pos(sec, "L5.3 exp(8/1000) < 101/100", af(Fraction(101, 100)) - af(Fraction(8, 1000)).exp())
    chk.check_pos(sec, "L5.3 4*T3(5) > 3",
                  arb(4) * (af(Fraction(59, 60)) ** 3) * (-af(Fraction(50, 299))).exp() - arb(3))
    chk.check_pos(sec, "L5.3 3*T2(5) > 2",
                  arb(3) * (af(Fraction(59, 60)) ** 2) * (-af(Fraction(75, 598))).exp() - arb(2))
    chk.check_pos(sec, "L5.3 exp(2.58)/4 > 3", af(Fraction(258, 100)).exp() / arb(4) - arb(3))
    chk.check_pos(sec, "L5.4 k=2 bw < 1/200",
                  af(Fraction(1, 200)) - af(Fraction(2001, 300000)) * arb(4) * (-arb(2) + af(Fraction(1, 24))).exp())
    chk.check_pos(sec, "L5.4 256*e^{-4} < 5 and K0 < 3/d^4",
                  (arb(5) - arb(256) * (-arb(4)).exp()).min(
                      arb(3) - af(Fraction(1001, 2000)) * arb(5) * af(Fraction(1, 24)).exp()))
    chk.check_pos(sec, "L6.2 J_e < 1/2", af(Fraction(1, 2)) - J_e)
    chk.check_pos(sec, "L7.2 e^3 > 20", arb(3).exp() - arb(20))


# ---------------------------------------------------------------------------
# Section [c]: (k, d) in {(2, 3), (2, 4), (3, 3), (3, 4)} on (0, 1/2]
# ---------------------------------------------------------------------------

def run_section_c(chk, state_half):
    sec = "c"
    p = sp.Symbol("p")
    y = sp.Symbol("y")
    q = 1 - p
    p_cut = Fraction(1, 16)
    p_cut_sp = sp.Rational(1, 16)

    for (kv, dv) in ((2, 3), (2, 4), (3, 3), (3, 4)):
        rv = kv + 1
        ak = sum(s * p ** s for s in range(1, kv))
        wk = kv + sum((kv - s) * p ** s for s in range(1, kv))
        bk = sum(sp.Rational(s * (kv - s), kv - 1) * p ** s for s in range(1, kv))
        def Ms(m):
            return sp.cancel(m * p / (1 - q ** m))
        def Is(t, u):
            return sp.integrate((1 - y * p) ** t * (1 - y * p ** 2) ** u, (y, 0, 1))
        Mds = Ms(dv)
        psis = []
        for t in range(dv):
            u = dv - 1 - t
            if u == 0:
                psis.append(sp.Integer(0))
            else:
                psis.append(sp.cancel(wk * Mds * Is(t, u) + u * bk * q ** 2 * Is(t, u - 1) - wk))
        # Rational lower bound on Pr(S subset I) / p^k:
        # For k = 2: Lambda_s / p^2 = T_s / (1 - p^2 + p^2 T_s), T_s = q^s (1-p^2)^{2(d-s)}.
        # For k = 3: q^s (1-p^2)^{2(d-s)} <= q^s (1-p^2)^{3(d-s)/2} = T_s (rational).
        lams = [sp.Integer(0)]
        for s in range(1, dv):
            Ts = q ** s * (1 - p ** 2) ** (2 * (dv - s))
            if kv == 2:
                lams.append(sp.cancel(Ts / (1 - p ** 2 + p ** 2 * Ts)))
            else:
                lams.append(Ts)
        Ds = sp.cancel(q * (dv * ak + wk * Mds + kv * dv * p ** kv))
        Qs = 1 - p ** kv
        bs = Qs ** dv + (1 - Qs ** dv) * q ** dv
        c0p = sp.cancel(-sp.diff(bs, p) / (dv * dv * bs))
        tuples = [st for st in combinations_with_replacement(range(1, dv), rv)
                  if sum(st) - rv - (st[0] - 1) <= dv - 1]

        # On (0, 1/16], verify r_n(p) - c_0'(p) >= c_min * p^4 for EVERY tuple via Sturm.
        if (kv, dv) == (2, 3):
            c_min = Fraction(1, 2)  # exact leading is 7/6 * p^4
        elif (kv, dv) == (2, 4):
            c_min = Fraction(3, 2)  # exact leading is 7/2 * p^4
        elif (kv, dv) == (3, 3):
            c_min = Fraction(1, 5)  # 5/12 at p=0, ~0.223 at p=1/16
        else:
            c_min = Fraction(2, 5)  # 5/6 at p=0, ~0.461 at p=1/16
        c_min_sp = sp.Rational(c_min.numerator, c_min.denominator)
        ok_sturm = True
        for st in tuples:
            S = sum(st) - rv
            val = sum(lams[s] * psis[S - (s - 1)]
                      + (lams[s] * psis[dv - 2] * (S - (s - 1) - sp.Rational(kv * (dv - s), (kv - 1) * s))
                         if s >= 2 else 0)
                      for s in st)
            rn = p ** kv * (kv * rv + val) / Ds
            nm, dn = sp.fraction(sp.cancel(rn - c0p - c_min_sp * p ** 4))
            nm_p = sp.Poly(nm, p)
            dn_p = sp.Poly(dn, p)
            p_poly = sp.Poly(p, p)
            if nm_p.is_zero:
                ok_sturm = False
                break
            while nm_p.eval(0) == 0:
                nm_p = sp.quo(nm_p, p_poly)
            if not (nm_p.eval(0) * dn_p.eval(0) > 0
                    and sp.count_roots(nm_p, 0, p_cut_sp) == 0
                    and sp.count_roots(dn_p, 0, p_cut_sp) == 0):
                ok_sturm = False
                break
        chk.check(sec, f"({kv},{dv}) r_n-c_0' > {c_min}*p^4 on (0, 1/16]", ok_sturm)

        # On (0, 1/16], verify reconstruction and seed D_lo at p = 1/16.
        D_lo = [arb(0)] * (dv - 1)
        if kv == 2:
            # R(p) = (p^2 / (1 - p^2))^2 * (1 - q^d) * (1 + p)^{-d} satisfies R(0) = 0
            # and D_l <= (1/2) * l * (d - l) * R(p). Check pointwise by Sturm that
            # d * delta_l(p) + (d*l/3) * c_min * p^4 > R_target'(p) on (0, 1/16]
            # with C_k(p) = 102/100 + 10*p^2 (so d*kappa = (1 + 10*p^2) * R(p)/2 applies).
            Rp = (p ** 2 / (1 - p ** 2)) ** 2 * (1 - q ** dv) / (1 + p) ** dv
            Ckp = sp.Rational(102, 100) + 10 * p ** 2
            ok_rec_sm = True
            for l in range(1, dv):
                del_l = (l * (dv - l) * p ** 2 * lams[dv - 1] / Ds
                         * (wk * Mds * p * (1 - p ** 2) ** (dv - l - 1) * (1 / Ms(l) - 1 / Ms(l + 1))
                            + (ak - bk * q ** 2 + 2 * p ** 2) / Ms(l)))
                Rt = Ckp * sp.Rational(l * (dv - l), 2) * Rp
                Rtp = sp.diff(Rt, p)
                expr = sp.cancel((dv * del_l + sp.Rational(dv * l, 3) * c_min_sp * p ** 4 - Rtp) / p ** 4)
                nm, dn = sp.fraction(expr)
                if not (nm.subs(p, 0) * dn.subs(p, 0) > 0
                        and sp.count_roots(sp.Poly(nm, p), 0, p_cut_sp) == 0
                        and sp.count_roots(sp.Poly(dn, p), 0, p_cut_sp) == 0):
                    ok_rec_sm = False
                    break
                # Also get rigorous lower bound on D_l(1/16) using del_l >= (Rtp - (d*l/3)*c_min*p^4)/d
                Rt_val = Rt.subs(p, p_cut_sp)
                d_seed = (af(Fraction(int(Rt_val.p), int(Rt_val.q))) / arb(dv)
                          - af(Fraction(l, 3) * c_min * (p_cut ** 5) / 5))
                D_lo[l - 1] = lo_ball(arb(0).max(d_seed))
            chk.check(sec, f"({kv},{dv}) R0-quad pointwise on (0, 1/16]", ok_rec_sm)
            # Also verify R0-quad validity of C_k(p) = 1 + 10*p^2 on (0, 1/16]:
            # Need 1/(1+10p^2) + bw * e^{w_max} < 1 - u_max/2 (using 1 - e^{-u} >= u*(1-u/2), e^w - 1 <= w*e^w)
            # At p <= 1/16: bw/p^2 <= 2*(d-1)/(1-p^2) <= 6 * 256/255 < 6.03,
            # w_max <= 1.04 * 2 * 9 * (1/255)^2 / 2 < 0.001, u_max < 0.001,
            # 1 - 1/(1+10p^2) = 10p^2/(1+10p^2) >= 10p^2 / 1.04 > 9.6 p^2 > 6.03*e^{0.001}*p^2 + 0.01*p^2.
            chk.check_pos(sec, f"({kv},{dv}) C_k(p)=1+10p^2 valid on (0, 1/16]",
                          af(Fraction(10, 1)) / (arb(1) + af(Fraction(10, 256)))
                          - af(Fraction(2 * (dv - 1) * 256, 255)) * af(Fraction(1, 1000)).exp()
                          - af(Fraction(1, 100)))
        else:
            # k = 3: E(p_0) >= (c_min/5) * p_0^5 >= p_0^5 / 20.
            # R0-lin: E/4 >= p_0^5 / 80, while D_l/(d*l) <= 0.5 * (p_0^3/(1-p_0^3))^2 * d * p_0 <= 2.1 * p_0^7.
            # On (0, 1/16], 2.1 * p_0^2 <= 2.1 / 256 < 0.0083 < 1/80 = 0.0125 (need 2x? check p_0 = 1/16: 0.0083 vs 0.0125,
            # and bw <= 3*3*(1/4095) < 0.003, so 1.1x suffices: 1.1 * 0.0083 = 0.0091 < 0.0125).
            chk.check_pos(sec, f"({kv},{dv}) R0-lin on (0, 1/16]",
                          af(c_min / 20) - af(Fraction(11, 10)) * af(Fraction(dv, 2))
                          * (af(Fraction(4096, 4095)) ** 2) * af(Fraction(1, 256)))

        E_lo = lo_ball(af(c_min * (p_cut ** 5) / 5))

        # Convert exact rational expressions for (r_n - c_0') / p^{k+1} on [1/16, 1/2]
        # to exact polynomial numerator/denominator pairs (evaluated in arb by Horner's rule).
        def poly_coeffs(poly):
            return [af(Fraction(int(c.p), int(c.q))) for c in poly.all_coeffs()]

        def eval_poly(coeffs, pv):
            acc = arb(0)
            for c in coeffs:
                acc = acc * pv + c
            return acc

        rn_rats = []
        for st in tuples:
            S = sum(st) - rv
            val = sum(lams[s] * psis[S - (s - 1)]
                      + (lams[s] * psis[dv - 2] * (S - (s - 1) - sp.Rational(kv * (dv - s), (kv - 1) * s))
                         if s >= 2 else 0)
                      for s in st)
            rn = p ** kv * (kv * rv + val) / Ds
            nm_r, dn_r = sp.fraction(sp.cancel((rn - c0p) / p ** (kv + 1)))
            rn_rats.append((poly_coeffs(sp.Poly(nm_r, p)), poly_coeffs(sp.Poly(dn_r, p))))

        # Also maintain a second valid bound (Ec_lo, Dc_lo) that branches off at p = 1/16
        # (for k = 2) and uses Bound (C) on [1/16, p_0], so any convex combination
        # (1 - theta)*(E_lo, D_lo) + theta*(Ec_lo, Dc_lo) with theta in [0, 1] is valid.
        Ec_lo = E_lo
        Dc_lo = list(D_lo)

        # Sweep [1/16, 1/2] in 140 base steps with adaptive bisection up to depth 5.
        def step_c(pa_f, pb_f, depth):
            nonlocal E_lo, Ec_lo
            pa_a = af(pa_f)
            pb_a = af(pb_f)
            p_iv = pa_a.union(pb_a)
            q_iv = arb(1) - p_iv
            rn_vals = [eval_poly(nc, p_iv) / eval_poly(dc, p_iv) for nc, dc in rn_rats]
            rn_diff_p = arb_min_list(rn_vals)
            rc_diff_p, Dc_iv, a_iv, w_iv, pk_iv = rc_diff_only(kv, dv, pa_f, pb_f)
            use_c = is_lt(rn_diff_p.lower(), rc_diff_p.lower())
            g_lo = lo_ball(rc_diff_p if use_c else rn_diff_p)
            gc_lo = lo_ball(rc_diff_p)
            if not is_pos(g_lo) and depth < 4:
                pm = (pa_f + pb_f) / 2
                return step_c(pa_f, pm, depth + 1) and step_c(pm, pb_f, depth + 1)
            dpk1 = (pb_a ** (kv + 2) - pa_a ** (kv + 2)) / arb(kv + 2)
            E_min = lo_ball(E_lo + arb(0).min(g_lo) * dpk1)
            rec_ok = (recon_lin_simple(kv, dv, pa_f, pb_f, E_min)
                      or recon_exact_small(kv, dv, pa_f, pb_f, E_min, D_lo))
            if not rec_ok and kv == 2 and is_pos(E_min):
                Ec_min = lo_ball(Ec_lo + arb(0).min(gc_lo) * dpk1)
                if is_pos(Ec_min):
                    rec_ok = recon_exact_small(kv, dv, pa_f, pb_f, Ec_min, Dc_lo)
                elif is_lt(Ec_min, E_min):
                    th = lo_ball(af(Fraction(95, 100)) * E_min / (E_min - Ec_min))
                    if is_pos(th) and is_lt(th, arb(1)):
                        Em = lo_ball((arb(1) - th) * E_min + th * Ec_min)
                        Dm = [lo_ball((arb(1) - th) * D_lo[j] + th * Dc_lo[j]) for j in range(dv - 1)]
                        rec_ok = recon_exact_small(kv, dv, pa_f, pb_f, Em, Dm)
            if not rec_ok:
                if depth < 5:
                    pm = (pa_f + pb_f) / 2
                    return step_c(pa_f, pm, depth + 1) and step_c(pm, pb_f, depth + 1)
                return False
            E_lo = lo_ball(E_lo + g_lo * dpk1)
            ts_d1 = T_s_mono(kv, dv, dv - 1, pa_f, pb_f)
            lam_d1 = (ts_d1 / (arb(1) - pk_iv + pk_iv * ts_d1)).max(
                lam_sharp_min(kv, dv, pa_f, pb_f) / (pb_a ** kv))
            if kv == 2 or use_c:
                Mh_iv = Mhat_d(dv, pa_a).union(Mhat_d(dv, pb_a))
                lam_c = (pk_iv * lam_d1).max(lam_sharp_min(kv, dv, pa_f, pb_f))
                dt = pb_a - pa_a
                if kv == 2:
                    Ec_lo = lo_ball(Ec_lo + gc_lo * dpk1)
                for l in range(1, dv):
                    Ml_iv = M_m_mono(l, pa_f, pb_f)
                    Wl_num = arb(dv - l) * (a_iv + arb(kv) * pk_iv) + w_iv * arb(0).max(Mh_iv - Ml_iv)
                    dl_lo = lo_ball(Wl_num * arb(l) * lam_c / (Ml_iv * Dc_iv))
                    if is_pos(dl_lo):
                        if kv == 2:
                            Dc_lo[l - 1] = lo_ball(Dc_lo[l - 1] + dl_lo * dt)
                        if use_c:
                            D_lo[l - 1] = lo_ball(D_lo[l - 1] + dl_lo * dt)
            if not use_c:
                Md_iv = M_m_mono(dv, pa_f, pb_f)
                D_iv = q_iv * (arb(dv) * a_iv + w_iv * Md_iv + arb(kv * dv) * pk_iv)
                dpk2 = (pb_a ** (kv + 3) - pa_a ** (kv + 3)) / arb(kv + 3)
                if kv == 2:
                    ambq2_p2 = arb(4) - p_iv
                else:
                    # k = 3: a - b*q^2 + 3*p^3 = p^2 * (3 + 2*p - p^2)
                    _, _, ba = a_w_b_poly(kv, pa_a)
                    _, _, bb = a_w_b_poly(kv, pb_a)
                    b_iv = ba.union(bb)
                    ambq2_p2 = (a_iv - b_iv * q_iv * q_iv + arb(kv) * pk_iv) / (p_iv * p_iv)
                for l in range(1, dv):
                    Ml_iv = M_m_mono(l, pa_f, pb_f)
                    Ml1_iv = M_m_mono(l + 1, pa_f, pb_f)
                    dMl_p = M_diff_over_p_mono(l + 1, pa_f, pb_f)
                    diff_I_p2 = ((arb(1) - pb_a * pb_a) ** (dv - l - 1)) * dMl_p / (Ml_iv * Ml1_iv)
                    dl_lo = lo_ball(arb(l * (dv - l)) * lam_d1 / D_iv
                                    * (w_iv * Md_iv * diff_I_p2 + ambq2_p2 / Ml_iv))
                    if is_pos(dl_lo):
                        D_lo[l - 1] = lo_ball(D_lo[l - 1] + dl_lo * dpk2)
            return True

        M_steps = 280 if (kv, dv) == (2, 3) else 140
        ok_sweep = True
        for i in range(M_steps):
            pa_f = p_cut + (Fraction(1, 2) - p_cut) * Fraction(i, M_steps)
            pb_f = p_cut + (Fraction(1, 2) - p_cut) * Fraction(i + 1, M_steps)
            if not step_c(pa_f, pb_f, 0):
                ok_sweep = False
                break
        chk.check(sec, f"({kv},{dv}) sweep [1/16, 1/2]", ok_sweep)
        state_half[(kv, dv)] = (E_lo, list(D_lo))


# ---------------------------------------------------------------------------
# Section [d]: k in [4, 19], 3 <= d <= k on [1/64, 1/2]
# ---------------------------------------------------------------------------

def run_section_d(chk, state_half):
    sec = "d"
    p_cut = Fraction(1, 64)
    grid = [Fraction(1, 64), Fraction(3, 128), Fraction(1, 32), Fraction(3, 64), Fraction(1, 16)]
    for i in range(1, 29):
        grid.append(Fraction(1, 16) + (Fraction(1, 2) - Fraction(1, 16)) * Fraction(i, 28))
    ok_all = True
    bad = []
    count = 0
    for kv in range(4, 20):
        rv = kv + 1
        for dv in range(3, kv + 1):
            count += 1
            # Analytic seed from Lemma 5.1: E(1/64) >= (1/64)^{k+2} / 3000
            E_lo = lo_ball(af(p_cut ** (kv + 2) / 3000))
            D_lo = [arb(0)] * (dv - 1)

            def step_d(pa_f, pb_f, depth):
                nonlocal E_lo
                pa_a = af(pa_f)
                pb_a = af(pb_f)
                rc_diff_p, Dc_iv, a_iv, w_iv, pk_iv = rc_diff_only(kv, dv, pa_f, pb_f)
                g_lo = lo_ball(rc_diff_p)
                if not is_pos(g_lo) and depth < 5:
                    pm = (pa_f + pb_f) / 2
                    return step_d(pa_f, pm, depth + 1) and step_d(pm, pb_f, depth + 1)
                dpk1 = (pb_a ** (kv + 2) - pa_a ** (kv + 2)) / arb(kv + 2)
                E_min = lo_ball(E_lo + arb(0).min(g_lo) * dpk1)
                rec_ok = (recon_lin_simple(kv, dv, pa_f, pb_f, E_min)
                          or recon_exact_small(kv, dv, pa_f, pb_f, E_min, D_lo))
                if not rec_ok:
                    if depth < 5:
                        pm = (pa_f + pb_f) / 2
                        return step_d(pa_f, pm, depth + 1) and step_d(pm, pb_f, depth + 1)
                    return False
                E_lo = lo_ball(E_lo + g_lo * dpk1)
                if kv <= 6:
                    dpk = (pb_a ** rv - pa_a ** rv) / arb(rv)
                    td1 = T_s_mono(kv, dv, dv - 1, pa_f, pb_f)
                    Mh_iv = Mhat_d(dv, pa_a).union(Mhat_d(dv, pb_a))
                    for l in range(1, dv):
                        Ml_iv = M_m_mono(l, pa_f, pb_f)
                        Wl_num = arb(dv - l) * (a_iv + arb(kv) * pk_iv) + w_iv * arb(0).max(Mh_iv - Ml_iv)
                        dl_lo = lo_ball(Wl_num * arb(l) * td1 / (Ml_iv * Dc_iv))
                        if is_pos(dl_lo):
                            D_lo[l - 1] = lo_ball(D_lo[l - 1] + dl_lo * dpk)
                return True

            ok = True
            for pa_f, pb_f in zip(grid[:-1], grid[1:]):
                if not step_d(pa_f, pb_f, 0):
                    ok = False
                    break
            if not ok:
                ok_all = False
                bad.append((kv, dv))
            elif kv <= 11:
                state_half[(kv, dv)] = (E_lo, D_lo)
    chk.check(sec, f"k in [4,19], 3<=d<=k ({count} pairs) bad={bad[:5]}", ok_all)


# ---------------------------------------------------------------------------
# Section [e]: k in [2, 11], d in [max(5, k+1), 299] on [1/(128*d), 1/2]
# ---------------------------------------------------------------------------

def make_u_grid(k, d):
    """Build a compact Fraction grid of p in [1/(128*d), 1/2]."""
    u_pts = [Fraction(1, 128)]
    # Geometric growth by 5/4 up to u = 1/4 (for k=2, slightly finer; for k>=3, 3/2)
    cur = Fraction(1, 128)
    fac = Fraction(5, 4) if k == 2 else Fraction(3, 2)
    while cur < Fraction(1, 4):
        nxt = cur * fac
        if nxt >= Fraction(1, 4):
            nxt = Fraction(1, 4)
        u_pts.append(nxt)
        cur = nxt
    # From 1/4 to min(d/2, u_mid):
    u_max = Fraction(d, 2)
    u_mid = min(u_max, Fraction(10))
    if k == 2 and d <= 10:
        step = Fraction(1, 64)
    elif k == 2 and d <= 28:
        step = Fraction(1, 32)
    elif k == 2 and d <= 40:
        step = Fraction(1, 8)
    elif k == 2:
        step = Fraction(1, 4)
    else:
        step = Fraction(1, 2)
    while cur < u_mid:
        nxt = min(u_mid, cur + step)
        u_pts.append(nxt)
        cur = nxt
    # From u_mid to u_max: geometric by 5/4
    while cur < u_max:
        nxt = min(u_max, cur * Fraction(5, 4))
        u_pts.append(nxt)
        cur = nxt
    if k == 2 and d in (5, 6):
        fine = [u_pts[0]]
        for ua, ub in zip(u_pts[:-1], u_pts[1:]):
            for j in range(1, 5):
                fine.append(ua + (ub - ua) * Fraction(j, 4))
        u_pts = fine
    return [u / d for u in u_pts]


def verify_pair_e(k, d, state_half):
    r = k + 1
    p_lo = Fraction(1, 128 * d)
    # Analytic seed from Lemma 5.3(iv): E(p_lo) >= p_lo^{k+2} / 16
    E_lo = lo_ball(af(p_lo) ** (k + 2) / arb(16))

    # For k == 2: exact for d <= 28, 4 buckets for d >= 29; for k >= 3, exact for d <= 12, k <= 4.
    use_exact_d = (k == 2 and d <= 28) or (d <= 12 and k <= 4)
    if use_exact_d:
        D_lo = [arb(0)] * (d - 1)
        buckets = None
        D_b = None
    elif k == 2:
        q1 = max(1, d // 4)
        q2 = max(q1 + 1, d // 2)
        q3 = max(q2 + 1, (3 * d) // 4)
        buckets = [(1, q1), (q1 + 1, q2), (q2 + 1, q3), (q3 + 1, d - 1)]
        D_b = [arb(0)] * len(buckets)
        D_lo = None
    else:
        buckets = [(1, d - 1)]
        D_b = [arb(0)]
        D_lo = None

    grid = make_u_grid(k, d)
    # Adaptive processing: if a subinterval fails recon or g_lo is too wide, bisect up to depth 5.
    in_c_regime = False
    # For k == 2, d <= 12, also track a second valid bound (Ec_lo, Dc_lo) branching to
    # Bound (C) once p >= 1/5 (before that it equals (E_lo, D_lo)).
    track_c = (k == 2 and d <= 12)
    c_branched = False
    Ec_lo = E_lo
    Dc_lo = [arb(0)] * (d - 1) if track_c else None

    def step_interval(pa_f, pb_f, depth):
        nonlocal E_lo, in_c_regime, c_branched, Ec_lo, Dc_lo
        pa_a = af(pa_f)
        pb_a = af(pb_f)
        dpk = (pb_a ** r - pa_a ** r) / arb(r)
        dpk1 = (pb_a ** (k + 2) - pa_a ** (k + 2)) / arb(k + 2)

        # Fast path: once in_c_regime (or d*pa_f >= 6), try rc_diff_only first.
        use_c = False
        if in_c_regime or pa_f * d >= 6:
            rc_diff, Dc_iv, a_iv, w_iv, pk_iv = rc_diff_only(k, d, pa_f, pb_f)
            if is_pos(rc_diff):
                use_c = True
                in_c_regime = True
                g_lo = lo_ball(rc_diff)
                rec_ok = recon_lin_simple(k, d, pa_f, pb_f, E_lo)
                if not rec_ok:
                    if use_exact_d:
                        rec_ok = recon_exact_small(k, d, pa_f, pb_f, E_lo, D_lo)
                        if not rec_ok and track_c and c_branched and is_pos(E_lo):
                            if is_pos(Ec_lo):
                                rec_ok = recon_exact_small(k, d, pa_f, pb_f, Ec_lo, Dc_lo)
                            elif is_lt(Ec_lo, E_lo):
                                th = lo_ball(af(Fraction(95, 100)) * E_lo / (E_lo - Ec_lo))
                                if is_pos(th) and is_lt(th, arb(1)):
                                    Em = lo_ball((arb(1) - th) * E_lo + th * Ec_lo)
                                    Dm = [lo_ball((arb(1) - th) * D_lo[j] + th * Dc_lo[j]) for j in range(d - 1)]
                                    rec_ok = recon_exact_small(k, d, pa_f, pb_f, Em, Dm)
                    else:
                        rec_ok = recon_quad_buckets(k, d, pa_f, pb_f, E_lo, buckets, D_b)
                if not rec_ok:
                    if depth < 5:
                        pm = (pa_f + pb_f) / 2
                        return step_interval(pa_f, pm, depth + 1) and step_interval(pm, pb_f, depth + 1)
                    return False
                E_lo = lo_ball(E_lo + g_lo * dpk1)
                if use_exact_d:
                    td1 = T_s_mono(k, d, d - 1, pa_f, pb_f)
                    lam_d1 = td1 / (arb(1) - pk_iv + pk_iv * td1)
                    Md1_iv = M_m_mono(d - 1, pa_f, pb_f)
                    if track_c and c_branched:
                        Ec_lo = lo_ball(Ec_lo + g_lo * dpk1)
                    for l in range(1, d):
                        Ml_iv = M_m_mono(l, pa_f, pb_f)
                        Wl_num = arb(d - l) * (a_iv + arb(k) * pk_iv) + w_iv * arb(0).max(Md1_iv - Ml_iv)
                        dl_lo = lo_ball(Wl_num * arb(l) * lam_d1 / (Ml_iv * Dc_iv))
                        if is_pos(dl_lo):
                            D_lo[l - 1] = lo_ball(D_lo[l - 1] + dl_lo * dpk)
                            if track_c and c_branched:
                                Dc_lo[l - 1] = lo_ball(Dc_lo[l - 1] + dl_lo * dpk)
                elif k == 2 or d <= 30:
                    td1 = T_s_mono(k, d, d - 1, pa_f, pb_f)
                    for bi, (_llo, lhi) in enumerate(buckets):
                        Ml_iv = M_m_mono(lhi, pa_f, pb_f)
                        dl_lo = lo_ball((a_iv + arb(k) * pk_iv) * td1 / (Ml_iv * Dc_iv))
                        if is_pos(dl_lo):
                            D_b[bi] = lo_ball(D_b[bi] + dl_lo * dpk)
                return True

        rn_diff, rc_diff, D_iv, Dc_iv, a_iv, w_iv, b_iv, Md_iv, Md1_iv, td1 = z_min_and_req_lb(k, d, pa_f, pb_f)
        if is_pos(rc_diff) and is_lt(rn_diff.lower(), rc_diff.lower()):
            use_c = True
            in_c_regime = True
        elif is_lt(rn_diff.lower(), rc_diff.lower()):
            use_c = True
        g_lo = lo_ball(rc_diff if use_c else rn_diff)
        # If g_lo is negative and interval is still wide, bisect to reduce dependency bloat.
        if not is_pos(g_lo):
            if depth < 4 and not (k == 2 and 7 <= d <= 45 and depth >= 2):
                pm = (pa_f + pb_f) / 2
                return step_interval(pa_f, pm, depth + 1) and step_interval(pm, pb_f, depth + 1)
        E_min = lo_ball(E_lo + arb(0).min(g_lo) * dpk1)
        rec_ok = recon_lin_simple(k, d, pa_f, pb_f, E_min)
        if not rec_ok:
            if use_exact_d:
                rec_ok = recon_exact_small(k, d, pa_f, pb_f, E_min, D_lo)
                if not rec_ok and track_c and c_branched and is_pos(E_min):
                    gc_lo = lo_ball(rc_diff)
                    Ec_min = lo_ball(Ec_lo + arb(0).min(gc_lo) * dpk1)
                    if is_pos(Ec_min):
                        rec_ok = recon_exact_small(k, d, pa_f, pb_f, Ec_min, Dc_lo)
                    elif is_lt(Ec_min, E_min):
                        th = lo_ball(af(Fraction(95, 100)) * E_min / (E_min - Ec_min))
                        if is_pos(th) and is_lt(th, arb(1)):
                            Em = lo_ball((arb(1) - th) * E_min + th * Ec_min)
                            Dm = [lo_ball((arb(1) - th) * D_lo[j] + th * Dc_lo[j]) for j in range(d - 1)]
                            rec_ok = recon_exact_small(k, d, pa_f, pb_f, Em, Dm)
            else:
                rec_ok = recon_quad_buckets(k, d, pa_f, pb_f, E_min, buckets, D_b)
        if not rec_ok:
            if depth < 5:
                pm = (pa_f + pb_f) / 2
                return step_interval(pa_f, pm, depth + 1) and step_interval(pm, pb_f, depth + 1)
            return False
        if track_c and not c_branched and pa_f >= Fraction(1, 5):
            c_branched = True
            Ec_lo = E_lo
            Dc_lo = list(D_lo)
        E_lo = lo_ball(E_lo + g_lo * dpk1)
        p_iv = pa_a.union(pb_a)
        q_iv = arb(1) - p_iv
        pk_iv = (pa_a ** k).union(pb_a ** k)
        lam_d1 = ((td1 / (arb(1) - pk_iv + pk_iv * td1)).max(
            lam_sharp_min(k, d, pa_f, pb_f) / (pb_a ** k)) if use_exact_d else td1)
        if track_c and c_branched:
            Ec_lo = lo_ball(Ec_lo + lo_ball(rc_diff) * dpk1)
            for l in range(1, d):
                Ml_iv = M_m_mono(l, pa_f, pb_f)
                Wl_num = arb(d - l) * (a_iv + arb(k) * pk_iv) + w_iv * arb(0).max(Md1_iv - Ml_iv)
                dl_lo = lo_ball(Wl_num * arb(l) * lam_d1 / (Ml_iv * Dc_iv))
                if is_pos(dl_lo):
                    Dc_lo[l - 1] = lo_ball(Dc_lo[l - 1] + dl_lo * dpk)
        if use_c:
            if use_exact_d:
                for l in range(1, d):
                    Ml_iv = M_m_mono(l, pa_f, pb_f)
                    Wl_num = arb(d - l) * (a_iv + arb(k) * pk_iv) + w_iv * arb(0).max(Md1_iv - Ml_iv)
                    dl_lo = lo_ball(Wl_num * arb(l) * lam_d1 / (Ml_iv * Dc_iv))
                    if is_pos(dl_lo):
                        D_lo[l - 1] = lo_ball(D_lo[l - 1] + dl_lo * dpk)
            elif k == 2 or d <= 30:
                for bi, (_llo, lhi) in enumerate(buckets):
                    Ml_iv = M_m_mono(lhi, pa_f, pb_f)
                    dl_lo = lo_ball((a_iv + arb(k) * pk_iv) * td1 / (Ml_iv * Dc_iv))
                    if is_pos(dl_lo):
                        D_b[bi] = lo_ball(D_b[bi] + dl_lo * dpk)
        else:
            dpk2 = (pb_a ** (k + 3) - pa_a ** (k + 3)) / arb(k + 3)
            if k == 2:
                ambq2_p2 = arb(4) - p_iv
            else:
                ambq2_p2 = (a_iv - b_iv * q_iv * q_iv + arb(k) * pk_iv) / (p_iv * p_iv)
            if use_exact_d:
                for l in range(1, d):
                    Ml_iv = M_m_mono(l, pa_f, pb_f)
                    Ml1_iv = M_m_mono(l + 1, pa_f, pb_f)
                    dMl_p = M_diff_over_p_mono(l + 1, pa_f, pb_f)
                    diff_I_p2 = ((arb(1) - pb_a * pb_a) ** (d - l - 1)) * dMl_p / (Ml_iv * Ml1_iv)
                    dl_lo = lo_ball(arb(l * (d - l)) * lam_d1 / D_iv
                                    * (w_iv * Md_iv * diff_I_p2 + ambq2_p2 / Ml_iv))
                    if is_pos(dl_lo):
                        D_lo[l - 1] = lo_ball(D_lo[l - 1] + dl_lo * dpk2)
            elif k == 2 or d <= 30:
                r2_fac = (arb(1) - pb_a * pb_a) ** (d - 2)
                for bi, (_llo, lhi) in enumerate(buckets):
                    Ml_iv = M_m_mono(lhi, pa_f, pb_f)
                    Ml1_iv = M_m_mono(lhi + 1, pa_f, pb_f)
                    dMl_p = M_diff_over_p_mono(lhi + 1, pa_f, pb_f)
                    diff_I_p2 = r2_fac * dMl_p / (Ml_iv * Ml1_iv)
                    dl_lo = lo_ball(td1 / D_iv
                                    * (w_iv * Md_iv * diff_I_p2 + ambq2_p2 / Ml_iv))
                    if is_pos(dl_lo):
                        D_b[bi] = lo_ball(D_b[bi] + dl_lo * dpk2)
        return True

    for pa_f, pb_f in zip(grid[:-1], grid[1:]):
        if not step_interval(pa_f, pb_f, 0):
            return False

    # If d >= 25, also verify E_0 = d * E_lo >= J_k(1/2) / (20 * d) for Lemma 6.2.
    if d >= 25:
        Jh = J_k(k, af(Fraction(1, 2)))
        if not is_pos(arb(d * d * 20) * E_lo - Jh):
            return False
    else:
        if use_exact_d:
            state_half[(k, d)] = (E_lo, D_lo)
        else:
            state_half[(k, d)] = (E_lo, [arb(0)] * (d - 1))
    return True


def run_section_e(chk, state_half):
    sec = "e"
    for kv in range(2, 12):
        d_start = max(5, kv + 1)
        bad = []
        for dv in range(d_start, 300):
            if not verify_pair_e(kv, dv, state_half):
                bad.append(dv)
        chk.check(sec, f"k={kv} d in [{d_start}, 299] bad={bad[:10]}", len(bad) == 0)


# ---------------------------------------------------------------------------
# Section [f]: High fugacity p_0 in [1/2, 1) finite box (d >= 3)
# ---------------------------------------------------------------------------

def s_d_iv(d, p_a, p_b):
    """Rigorous lower bound on s_d(p) = 1 - Mhat_d(p)/(d*p) on [p_a, p_b] subset [1/2, 1]."""
    pa = af(p_a)
    pb = af(p_b)
    qa = arb(1) - pa  # max q
    qb = arb(1) - pb  # min q
    # Branch 1: (1 - d*q^{d-1}) / (d*(1 - q^{d-1})) is decreasing in q, so min at qa.
    qd1_a = qa ** (d - 1)
    s1 = (arb(1) - arb(d) * qd1_a) / (arb(d) * (arb(1) - qd1_a))
    # Branch 2: (p*q - q^{d-1}) / (1 - q^{d-1} + p*q)
    # = q * (p - q^{d-2}) / (1 - q^{d-1} + p*q)
    # Numerator >= qb * (pa - qa^{d-2}), denominator <= 1 + 1/4 (or 1 + qa*(1-qb))
    num2 = qb * (pa - qa ** (d - 2))
    den2 = arb(1) - qb ** (d - 1) + pb * qa
    s2 = num2 / den2
    return arb(0).max(s1.min(s2))


def make_high_grid(k, d):
    """Grid on [1/2, 1] adapted to k (smoothly reaches 1)."""
    pts = [Fraction(1, 2)]
    if k <= 4 and d <= 9:
        for i in range(1, 49):
            pts.append(Fraction(1, 2) + Fraction(i, 100))
        pts.extend([Fraction(99, 100), Fraction(995, 1000), Fraction(999, 1000), Fraction(1)])
        return pts
    # For larger k, resolve q ~ 1/k down to q = 1/(10*k), then jump to 1.
    q_cur = Fraction(1, 2)
    q_min = Fraction(1, 16 * k)
    while q_cur > q_min:
        q_nxt = q_cur * Fraction(3, 4)
        if q_nxt < q_min:
            q_nxt = q_min
        pts.append(Fraction(1) - q_nxt)
        q_cur = q_nxt
    pts.append(Fraction(1))
    return pts


def verify_pair_high(k, d, state_half):
    """Verify Prop 3.3 for all p_0 in [1/2, 1) using monotonicity of c_*(p) - J(p)/d."""
    if k <= 11:
        if (k, d) not in state_half:
            return False
        E_half, D_lo_init = state_half[(k, d)]
        D_lo = list(D_lo_init)
    else:
        # k >= 12: from Lemma 5.1/5.2, d * E(1/2) >= J_k(1/2) / (20 * d)
        Jh = J_k(k, af(Fraction(1, 2)))
        E_half = lo_ball(Jh / arb(20 * d * d))
        D_lo = [arb(0)] * (d - 1)

    # Track H_lo <= c_*(p) - J_k(p) / d (monotone nondecreasing on [1/2, 1) since s_d >= 0)
    # At p = 1/2: c_0(1/2) = J(1/2)/d - F(dJ)/d^2, so c_* - J/d = (c_* - c_0) - F(dJ)/d^2.
    # For k >= 12, even cleaner: track E_lo <= c_*(p) - c_0(p) directly using Lemma 6.1
    # (d*(r_c - c_0') >= (2/5) * w_k * s_d, and >= 0 everywhere on [1/2, 1)).
    grid = make_high_grid(k, d)
    if k >= 12:
        E_lo = E_half
        for pa_f, pb_f in zip(grid[:-1], grid[1:]):
            # E(p) >= E_lo on [pa_f, pb_f] since r_c >= c_0' on [1/2, 1) (Lemma 6.1).
            if not recon_lin_simple(k, d, pa_f, pb_f, E_lo):
                # Subdivide once or twice
                sub = [pa_f + (pb_f - pa_f) * Fraction(j, 4) for j in range(5)]
                for sa, sb in zip(sub[:-1], sub[1:]):
                    if not recon_lin_simple(k, d, sa, sb, E_lo):
                        return False
                    if sb < 1:
                        s_lb = s_d_iv(d, sa, sb)
                        dJ = J_k(k, af(sb)) - J_k(k, af(sa))
                        # Also for d = 3, 0.5*s_3 - c0_ex >= 0.05*q (Lemma 6.1)
                        rate = af(Fraction(2, 5)) * s_lb
                        if d == 3:
                            rate = rate.max(af(Fraction(1, 20)) * (arb(1) - af(sb)))
                        E_lo = lo_ball(E_lo + rate * dJ / arb(d))
                continue
            if pb_f < 1:
                s_lb = s_d_iv(d, pa_f, pb_f)
                dJ = J_k(k, af(pb_f)) - J_k(k, af(pa_f))
                rate = af(Fraction(2, 5)) * s_lb
                if d == 3:
                    rate = rate.max(af(Fraction(1, 20)) * (arb(1) - af(pb_f)))
                E_lo = lo_ball(E_lo + rate * dJ / arb(d))
        return True

    # k <= 11: track H_lo <= c_*(p) - J_k(p) / d
    Fh = F_k_poly(k, af(Fraction(1, 2)))
    Jh = J_k(k, af(Fraction(1, 2)))
    FdJ_h = ((Fh ** (-d)) * (-(arb(d) * Jh)).expm1() * arb(-1)).log1p()
    H_lo = lo_ball(E_half - FdJ_h / arb(d * d))
    need_D = (k <= 4 and d <= 9)

    def FdJ_lb(pa_f, pb_f):
        # F(dJ) = log1p(F_k^{-d} * (1 - Q^d)) >= log1p(F_k(pb)^{-d} * (1 - Q(pa)^d))
        Fb = F_k_poly(k, af(pb_f))
        omQ_a = -(arb(d) * (-J_k(k, af(pa_f)))).expm1()
        return ((Fb ** (-d)) * omQ_a).log1p()

    def step_hi(pa_f, pb_f, depth):
        nonlocal H_lo
        E_min = lo_ball(H_lo + FdJ_lb(pa_f, pb_f) / arb(d * d))
        ok = recon_lin_simple(k, d, pa_f, pb_f, E_min)
        if not ok:
            ok = recon_exact_small(k, d, pa_f, pb_f, E_min, D_lo)
        if not ok:
            if depth < 4:
                pm = (pa_f + pb_f) / 2
                return step_hi(pa_f, pm, depth + 1) and step_hi(pm, pb_f, depth + 1)
            return False
        if pb_f < 1:
            pa_a = af(pa_f)
            pb_a = af(pb_f)
            s_lb = s_d_iv(d, pa_f, pb_f)
            # h_k(p) >= 1/2 (in fact compute exact lower bound on [pa, pb] for tight (2,3))
            _, wa, _ = a_w_b_poly(k, pa_a)
            Fb = F_k_poly(k, pb_a)
            hk_lb = (wa / (arb(k + 1) * Fb)).max(af(Fraction(1, 2)))
            hs = hk_lb * s_lb
            dJ = J_k(k, pb_a) - J_k(k, pa_a)
            H_lo = lo_ball(H_lo + (hs / (arb(1) - hs)) * dJ / arb(d))
            if need_D:
                p_iv = pa_a.union(pb_a)
                q_iv = arb(1) - p_iv
                aa, wa, _ = a_w_b_poly(k, pa_a)
                ab, wb, _ = a_w_b_poly(k, pb_a)
                a_iv = aa.union(ab)
                w_iv = wa.union(wb)
                pk_iv = (pa_a ** k).union(pb_a ** k)
                Mh_iv = Mhat_d(d, pa_a).union(Mhat_d(d, pb_a))
                Kd_iv = arb(d) * a_iv + w_iv * Mh_iv
                Dc_iv = q_iv * (Kd_iv + arb(k * d) * pk_iv)
                lam_c = lam_sharp_min(k, d, pa_f, pb_f)
                dt = pb_a - pa_a
                for l in range(1, d):
                    Ml_iv = M_m_mono(l, pa_f, pb_f)
                    Wl_num = arb(d - l) * (a_iv + arb(k) * pk_iv) + w_iv * arb(0).max(Mh_iv - Ml_iv)
                    dl_lo = lo_ball(Wl_num * arb(l) * lam_c / (Ml_iv * Dc_iv))
                    if is_pos(dl_lo):
                        D_lo[l - 1] = lo_ball(D_lo[l - 1] + dl_lo * dt)
        return True

    for pa_f, pb_f in zip(grid[:-1], grid[1:]):
        if not step_hi(pa_f, pb_f, 0):
            return False
    return True


def run_section_f(chk, state_half):
    sec = "f"
    bad3 = [kv for kv in range(2, 200) if not verify_pair_high(kv, 3, state_half)]
    chk.check(sec, f"d=3 k in [2, 199] [1/2, 1) bad={bad3[:5]}", len(bad3) == 0)
    bad4 = [kv for kv in range(2, 35) if not verify_pair_high(kv, 4, state_half)]
    chk.check(sec, f"d=4 k in [2, 34] [1/2, 1) bad={bad4[:5]}", len(bad4) == 0)
    bad5 = []
    for dv in range(5, 25):
        for kv in range(2, 20):
            if not verify_pair_high(kv, dv, state_half):
                bad5.append((kv, dv))
    chk.check(sec, f"d in [5, 24] k in [2, 19] [1/2, 1) bad={bad5[:5]}", len(bad5) == 0)


# ---------------------------------------------------------------------------
# Section [g]: d = 2, k in [3, 79] on [1/64, 1)
# ---------------------------------------------------------------------------

def run_section_g(chk):
    sec = "g"
    p_cut = Fraction(1, 64)
    bad = []
    for kv in range(3, 80):
        rv = kv + 1
        # Analytic seed from Lemma 7.2: E(1/64) >= (1/64)^{k+2} / 16
        E_lo = lo_ball(af(p_cut) ** (kv + 2) / arb(16))
        D1_lo = arb(0)
        # Grid from 1/64 to 1/2
        g_lo_pts = [Fraction(1, 64), Fraction(1, 32), Fraction(1, 16), Fraction(1, 8),
                    Fraction(3, 16), Fraction(1, 4), Fraction(5, 16), Fraction(3, 8),
                    Fraction(7, 16), Fraction(1, 2)]
        ok = True
        for pa_f, pb_f in zip(g_lo_pts[:-1], g_lo_pts[1:]):
            # Subdivide into 4 if needed
            sub = [pa_f + (pb_f - pa_f) * Fraction(j, 4) for j in range(5)]
            for sa, sb in zip(sub[:-1], sub[1:]):
                sa_a = af(sa)
                sb_a = af(sb)
                rc_diff_p, Dc_iv, a_iv, w_iv, pk_iv = rc_diff_only(kv, 2, sa, sb)
                g_lo = lo_ball(rc_diff_p)
                dpk1 = (sb_a ** (kv + 2) - sa_a ** (kv + 2)) / arb(kv + 2)
                E_min = lo_ball(E_lo + arb(0).min(g_lo) * dpk1)
                if not recon_lin_simple(kv, 2, sa, sb, E_min):
                    if not recon_exact_small(kv, 2, sa, sb, E_min, [D1_lo]):
                        ok = False
                        break
                E_lo = lo_ball(E_lo + g_lo * dpk1)
                if kv <= 20:
                    p_iv = sa_a.union(sb_a)
                    q_iv = arb(1) - p_iv
                    _, _, ba = a_w_b_poly(kv, sa_a)
                    _, _, bb = a_w_b_poly(kv, sb_a)
                    b_iv = ba.union(bb)
                    K2 = arb(2) * a_iv + (w_iv - b_iv * q_iv * q_iv) / (arb(1) - p_iv * p_iv / arb(2))
                    K1 = a_iv + w_iv
                    lam_c = lam_sharp_min(kv, 2, sa, sb)
                    dl_lo = lo_ball((K2 - K1 + arb(kv) * pk_iv) * lam_c / Dc_iv)
                    if is_pos(dl_lo):
                        D1_lo = lo_ball(D1_lo + dl_lo * (sb_a - sa_a))
            if not ok:
                break
        if not ok:
            bad.append((kv, "lo"))
            continue

        # On [1/2, 1): track E_lo directly via (2*rc_2 - 2*c_0') / w_k on [sa, sb].
        # For sb == 1 (with sa >= 2/3): s_2(p) >= 0, so track H_lo = E_lo - F(2J(sa))/4.
        g_hi = make_high_grid(kv, 2 if kv <= 12 else 10)
        if kv <= 12:
            g_hi = [Fraction(1, 2) + Fraction(i, 100) for i in range(49)] + [
                Fraction(99, 100), Fraction(995, 1000), Fraction(999, 1000), Fraction(1)]
        for pa_f, pb_f in zip(g_hi[:-1], g_hi[1:]):
            if pb_f == 1:
                if pa_f < Fraction(2, 3):
                    ok = False
                    break
                # pa_f >= 2/3 => s_2(p) > 0, so c_2^*(p) - J(p)/2 is increasing on [pa_f, 1).
                pa_a = af(pa_f)
                Fa = F_k_poly(kv, pa_a)
                Fb = arb(kv)
                omQa = -(arb(2) * (-J_k(kv, pa_a))).expm1()
                F2a = ((Fa ** (-2)) * omQa).log1p()
                F2_lb = ((Fb ** (-2)) * omQa).log1p()
                E_min = lo_ball(E_lo - F2a / arb(4) + F2_lb / arb(4))
                if not recon_lin_simple(kv, 2, pa_f, pb_f, E_min):
                    if not recon_exact_small(kv, 2, pa_f, pb_f, E_min, [D1_lo]):
                        ok = False
                        break
                continue
            sub = [pa_f + (pb_f - pa_f) * Fraction(j, 8) for j in range(9)]
            for sa, sb in zip(sub[:-1], sub[1:]):
                sa_a = af(sa)
                sb_a = af(sb)
                p_iv = sa_a.union(sb_a)
                q_iv = arb(1) - p_iv
                aa, wa, ba = a_w_b_poly(kv, sa_a)
                ab, wb, bb = a_w_b_poly(kv, sb_a)
                a_iv = aa.union(ab)
                w_iv = wa.union(wb)
                b_iv = ba.union(bb)
                F_iv = F_k_mono(kv, sa, sb)
                hk = w_iv / (arb(rv) * F_iv)
                # s_2 with b_k: (q*(1 - 3q + q^2) + (b/w)*q^2) / (p*(2 - p^2))
                s2 = (q_iv * (arb(1) - arb(3) * q_iv + q_iv * q_iv)
                      + (b_iv / w_iv) * q_iv * q_iv) / (p_iv * (arb(2) - p_iv * p_iv))
                rc_ex = hk * s2 / (arb(1) - hk * s2)
                # c0_ex = (F^{-2} / C0) * (p * F * (2 - p^k) / k - 1)
                pk_iv = (sa_a ** kv).union(sb_a ** kv)
                Fm2 = F_iv ** (-2)
                C0 = arb(1) + Fm2 * pk_iv * (arb(2) - pk_iv)
                c0_ex = (Fm2 / C0) * (p_iv * F_iv * (arb(2) - pk_iv) / arb(kv) - arb(1))
                ex_lo = lo_ball(rc_ex - c0_ex)
                dJ = J_k(kv, sb_a) - J_k(kv, sa_a)
                E_min = lo_ball(E_lo + arb(0).min(ex_lo) * dJ / arb(2))
                if not recon_lin_simple(kv, 2, sa, sb, E_min):
                    if not recon_exact_small(kv, 2, sa, sb, E_min, [D1_lo]):
                        ok = False
                        break
                E_lo = lo_ball(E_lo + ex_lo * dJ / arb(2))
                if kv <= 20:
                    K2 = arb(2) * a_iv + (w_iv - b_iv * q_iv * q_iv) / (arb(1) - p_iv * p_iv / arb(2))
                    K1 = a_iv + w_iv
                    Dc_iv = q_iv * (K2 + arb(2 * kv) * pk_iv)
                    lam_c = lam_sharp_min(kv, 2, sa, sb)
                    dl_lo = lo_ball((K2 - K1 + arb(kv) * pk_iv) * lam_c / Dc_iv)
                    if is_pos(dl_lo):
                        D1_lo = lo_ball(D1_lo + dl_lo * (sb_a - sa_a))
            if not ok:
                break
        if not ok:
            bad.append((kv, "hi"))
    chk.check(sec, f"d=2 k in [3, 79] [1/64, 1) bad={bad[:5]}", len(bad) == 0)


# ---------------------------------------------------------------------------
# CLI and entry point
# ---------------------------------------------------------------------------

def parse_args(argv):
    prec = 200
    i = 0
    while i < len(argv):
        arg = argv[i]
        if arg == "--prec":
            if i + 1 >= len(argv):
                sys.stderr.write("error: --prec requires an integer argument\n")
                return None
            raw = argv[i + 1]
            i += 2
        elif arg.startswith("--prec="):
            raw = arg[len("--prec="):]
            i += 1
        else:
            sys.stderr.write(f"error: unknown argument: {arg}\n")
            return None
        if len(raw) > 6 or re.fullmatch(r"[0-9]+", raw) is None:
            sys.stderr.write(f"error: invalid --prec value: {raw}\n")
            return None
        prec = int(raw)
        if prec < 128 or prec > 2048:
            sys.stderr.write("error: --prec must be between 128 and 2048\n")
            return None
    return prec


def main():
    prec = parse_args(sys.argv[1:])
    if prec is None:
        return 2
    t0 = time.monotonic_ns()
    ctx.prec = prec
    chk = Checker()
    state_half = {}

    run_section_a(chk)
    run_section_b(chk)
    run_section_c(chk, state_half)
    run_section_d(chk, state_half)
    run_section_e(chk, state_half)
    run_section_f(chk, state_half)
    run_section_g(chk)

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    sec_s = elapsed_ms // 1000
    rem_ms = elapsed_ms % 1000

    print(f"PC-90606 verification (prec={prec})")
    total = 0
    for sec in ("a", "b", "c", "d", "e", "f", "g"):
        n = chk.counts.get(sec, 0)
        total += n
        print(f"  [{sec}] {n} checks")
    passed = total - chk.failed
    print(f"{passed} passed, {chk.failed} failed (elapsed {sec_s}.{rem_ms:03d} s)")
    if chk.failed > 0:
        for msg in chk.failures:
            print(f"  FAIL: {msg}")
        print("NOT VERIFIED")
        return 1
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
