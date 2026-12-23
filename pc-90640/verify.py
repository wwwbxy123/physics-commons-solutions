#!/usr/bin/env python3
r"""Certified interval-arithmetic verifier for PC-90640 (epsilon = 0.05 = 1/20).

Uses only the Python standard library and python-flint (arb ball arithmetic
and fmpz_mat exact integer matrix multiplication).
Reads exact rational parameters from certificate.json (no floating-point values
enter any certified inequality; zero `assert` statements; all failures print
NOT VERIFIED and exit with code 1).

Usage:
  python3 -I -B -O verify.py [--cert certificate.json] [--jobs 1|2] [--prec 100] [--selftest]
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
import math
import os
import sys
import time

from flint import arb, ctx, fmpz_mat

# ============================================================================
# Constants of Theorem 1.1
# ============================================================================

EPS = Fraction(1, 20)                  # 0.05
P_LO = Fraction(1, 5)                  # 0.20
P_HI = Fraction(3473, 10000)           # > 2 sin(pi/18)
P_SPLIT = P_LO * (1 + EPS)             # 21/100 = 0.21
P_MAX = P_HI * (1 + EPS)               # 72933/200000 = 0.364665
RAMP_L = 1000                          # linear collar ramp thickness
CERT_SCALE = 1 << 24                   # dyadic denominator for certificate integers
FP_BITS = 40                           # exact outward-rounded dyadic scale in verify_ramp_bin
FP_SCALE = 1 << FP_BITS
FP_MASK = FP_SCALE - 1

# Ramp bins covering lambda in (0, 1]: (lam_lo, lam_hi) as exact Fractions.
RAMP_BINS = (
    (Fraction(0, 1), Fraction(1, 2)),
    (Fraction(1, 2), Fraction(9, 10)),
    (Fraction(9, 10), Fraction(99, 100)),
    (Fraction(99, 100), Fraction(1, 1)),
)

# 18 kappa slots for k >= 2:
#   (k - 2) * 3 + k1 for k in 2..6, k1 in {0, 1, 2}  (0..14)
#   15: k >= 7
#   16: k = 2, k1 = 0, one-sided (S_T subset N_u or S_T subset N_v)
#   17: k = 2, k1 = 1, one-sided
NS = 18


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def frac_to_arb(q):
    if q.denominator == 1:
        return arb(q.numerator)
    return arb(q.numerator) / arb(q.denominator)


def iv(a, b):
    return a.union(b)


def arb_min(a, b):
    return a.min(b)


def arb_max(a, b):
    return a.max(b)


def arb_lo(x):
    """Exact (zero-radius) arb <= every element of x."""
    return x.lower()


def arb_hi(x):
    """Exact (zero-radius) arb >= every element of x."""
    return x.upper()


def arb_floor_int(x):
    """Return an exact Python int n <= every element of x (with n = floor(x.lower()))."""
    require(x.is_finite(), "arb_floor_int: non-finite input")
    fl = x.lower().floor()
    n = fl.unique_fmpz()
    if n is None:
        # Fallback: extract via midpoint/lower string-free binary search around floor
        fl = fl.lower().floor()
        n = fl.unique_fmpz()
    require(n is not None, "arb_floor_int: could not extract exact integer")
    ni = int(n)
    require(arb(ni) <= x, "arb_floor_int: soundness check failed")
    return ni


def arb_ceil_int(x):
    """Return an exact Python int n >= every element of x."""
    ni = -arb_floor_int(-x)
    require(arb(ni) >= x, "arb_ceil_int: soundness check failed")
    return ni


def fp_lo_nn(x, fp_s):
    """Exact int n >= 0 with n / 2^FP_BITS <= max(0, x) (for nonnegative quantities)."""
    n = arb_floor_int(x * fp_s)
    return n if n > 0 else 0


def fp_hi(x, fp_s):
    """Exact int n with n / 2^FP_BITS >= every element of x."""
    return arb_ceil_int(x * fp_s)


def fmt_ppm(ppm):
    """Format an exact integer number of 10^{-6} units as d.dddddd without floats."""
    sign = "-" if ppm < 0 else ""
    ap = abs(ppm)
    return f"{sign}{ap // 1000000}.{ap % 1000000:06d}"


def _reject_json_float(s):
    raise RuntimeError(f"float in JSON: {s}")


def _reject_json_const(s):
    raise RuntimeError(f"non-finite constant in JSON: {s}")


def _no_dup_pairs(pairs):
    d = {}
    for k, v in pairs:
        require(k not in d, f"duplicate JSON key: {k}")
        d[k] = v
    return d


def parse_frac(val, name):
    require(isinstance(val, list) and len(val) == 2, f"{name}: expected [num, den]")
    require(type(val[0]) is int and type(val[1]) is int and val[1] > 0, f"{name}: bad int pair")
    return Fraction(val[0], val[1])


def slot_of(ku0, ku1, kv0, kv1):
    k = ku0 + ku1 + kv0 + kv1
    k1 = ku1 + kv1
    if k >= 7:
        return 15
    if k == 2 and k1 == 0 and (ku0 == 0 or kv0 == 0):
        return 16
    if k == 2 and k1 == 1 and (ku0 + ku1 == 0 or kv0 + kv1 == 0):
        return 17
    return (k - 2) * 3 + k1


# ============================================================================
# Static enumeration of the 70 one-side states, 2485 pairs, and pair01 combos
# ============================================================================

def build_static_states():
    states = []
    st_idx = {}
    cfgs4 = []
    for ac in range(6):
        for bc in range(6 - ac):
            for cc in range(6 - ac - bc):
                du = 5 - ac - bc - cc
                if ac == 0 and du == 0:
                    continue
                cfgs4.append((ac, bc, cc, du))
                for good in (0, 1):
                    if good == 1 and ac == 0:
                        continue
                    if good == 0 and du == 0:
                        continue
                    mx = (bc + du) if good == 1 else (bc + du - 1)
                    st_idx[(good, ac, bc, cc, du)] = len(states)
                    states.append((good, ac, bc, cc, du, mx))
    require(len(states) == 70, "expected 70 one-side states")
    pairs = [(i, j) for i in range(70) for j in range(i, 70)]
    pair_map = {}
    for idx, (i, j) in enumerate(pairs):
        pair_map[(i, j)] = idx
        pair_map[(j, i)] = idx
    # Precompute pair01 groups: (cu, cv, kind, pair_indices)
    groups = []
    for a in range(len(cfgs4)):
        cu = cfgs4[a]
        hu = (cu[0] >= 1 and cu[3] >= 1)
        for b in range(a, len(cfgs4)):
            cv = cfgs4[b]
            hv = (cv[0] >= 1 and cv[3] >= 1)
            if not hu and not hv:
                gu = 1 if cu[0] >= 1 else 0
                gv = 1 if cv[0] >= 1 else 0
                groups.append((0, cu, cv, (pair_map[(st_idx[(gu,) + cu], st_idx[(gv,) + cv])],)))
            elif hu and not hv:
                gv = 1 if cv[0] >= 1 else 0
                groups.append((1, cu, cv, (
                    pair_map[(st_idx[(1,) + cu], st_idx[(gv,) + cv])],
                    pair_map[(st_idx[(0,) + cu], st_idx[(gv,) + cv])],
                )))
            elif not hu and hv:
                gu = 1 if cu[0] >= 1 else 0
                groups.append((2, cu, cv, (
                    pair_map[(st_idx[(gu,) + cu], st_idx[(1,) + cv])],
                    pair_map[(st_idx[(gu,) + cu], st_idx[(0,) + cv])],
                )))
            else:
                groups.append((3, cu, cv, (
                    pair_map[(st_idx[(1,) + cu], st_idx[(1,) + cv])],
                    pair_map[(st_idx[(0,) + cu], st_idx[(1,) + cv])],
                    pair_map[(st_idx[(1,) + cu], st_idx[(0,) + cv])],
                    pair_map[(st_idx[(0,) + cu], st_idx[(0,) + cv])],
                )))
    # Precompute exact binomial coefficients comb(n, k) for n, k <= 6
    comb = [[math.comb(n, k) for k in range(7)] for n in range(7)]
    return states, pairs, groups, comb


STATES, PAIRS, GROUPS, COMB = build_static_states()


# ============================================================================
# Single-edge Z, H, and analytic box bounds (gamma = 1/2)
# ============================================================================

def Z0_fn(beta, w, g):
    bw = beta * w
    return bw.exp() - (1 - g) * bw * bw / 2


def H0_fn(beta, w, g):
    bw = beta * w
    return beta * (bw.exp() - (1 - g) * bw)


def compute_box_constants(b_lo, b_hi, g_lo, g_hi, s0_hi, n_w=128):
    """Certified bounds over beta in [b_lo, b_hi], g in [g_lo, g_hi], s in [0, s0_hi], w in [0, 1].

    Uses algebraic cancellation of e^{2 beta w} in Z'' Z - (Z')^2 and H'' H - (H')^2,
    and certifies:
      - 0 < b_lo <= b_hi <= 1/2 (so Z_0 is always log-concave on [0, 1], giving
        lz_hi = b_hi and psi_z(d) = 1 / Z_0(d; b_hi, g_hi) for all s in [0, s0_hi]),
      - 0 <= s0_hi < b_lo (so q_1(t) > 0 and sigma = s0_hi / b_lo < 1),
      - b_hi^3 * exp(b_hi) <= min(1, b_lo - s0_hi, b_hi - s_eff) and
        b_hi^2 * exp(b_hi) <= 1 - sigma_hi (g-monotonicity of Z_0, H_s, q_open),
      - 2 (Z')^2 - Z Z'' > 0 on [0, 1] (convexity of w -> Z_s(0)/Z_s(w)).
    """
    require(b_lo > 0 and b_hi >= b_lo and b_hi <= arb(1) / 2, "invalid beta bounds")
    require(g_lo >= 0 and g_hi <= 1 and g_hi >= g_lo, "invalid g bounds")
    require(s0_hi >= 0 and s0_hi < b_lo, "invalid s0_hi vs b_lo")
    b3e = (b_hi ** 3) * b_hi.exp()
    require(b3e <= 1 and b3e <= b_lo - s0_hi, "g-monotonicity condition failed")

    b_iv = iv(b_lo, b_hi)
    g_iv = iv(g_lo, g_hi)
    omg = 1 - g_iv
    s_iv = iv(arb(0), s0_hi)
    sigma_hi = arb_hi(s0_hi / b_lo)
    require(sigma_hi < 1, "sigma_hi >= 1")
    require((b_hi ** 2) * b_hi.exp() <= 1 - sigma_hi, "q_open g-monotonicity condition failed")

    lz_min = arb(10)
    lh_max = arb(0)
    kz_max = arb(-10)
    kh_min = arb(10)
    cR_max = arb(0)

    for k in range(n_w):
        w_lo = arb(k) / n_w
        w_hi = arb(k + 1) / n_w
        w = iv(w_lo, w_hi)
        bw = b_iv * w
        ebw = bw.exp()
        b2 = b_iv * b_iv
        c = omg * b2
        zv0 = ebw - c * w * w / 2
        zv = zv0 + s_iv * (1 - w)
        zvc = zv0 + s0_hi * (1 - w)
        hv0 = b_iv * ebw - c * w
        hvc = hv0 - s0_hi
        # Z''(w) = b^2 * (g + expm1(b*w)) is nondecreasing in (b, g, w).
        hpv_lo = b_lo * b_lo * (g_lo + (b_lo * w_lo).expm1())
        hpv_hi = b_hi * b_hi * (g_hi + (b_hi * w_hi).expm1())
        hpv = iv(hpv_lo, hpv_hi)
        require(zv > 0 and hvc > 0 and hpv_lo >= 0, "Z/H positivity failed")

        # Z'' Z - (Z')^2 with e^{2bw} canceled:
        #   = -c * e^{bw} * (1 - 2*bw + bw^2/2) - c^2 * w^2 / 2
        #     + s * (Z'' * (1 - w) + 2 * H_0) - s^2.
        # Since Z'' >= 0, 1 - w >= 0, H_0 > 0, and -s^2 <= 0, upper-bounded at s = s0_hi.
        num_kz_hi = (-c * ebw * (1 - 2 * bw + bw * bw / 2)
                     - c * c * w * w / 2
                     + s0_hi * (hpv * (1 - w) + 2 * hv0))
        kz_max = arb_max(kz_max, num_kz_hi / (zv * zv))

        # 2 (Z')^2 - Z Z'' = (Z')^2 - (Z'' Z - (Z')^2) >= hvc^2 - num_kz_hi > 0
        require(hvc * hvc - num_kz_hi > 0, "1/Z convexity failed")

        # H'' H - (H')^2 with e^{2bw} canceled:
        #   = b^4 * (1 - g) * (e^{bw} * (2 - bw) - (1 - g)) - s * b^3 * e^{bw}.
        # Minimized in s at s = s0_hi.
        num_kh_lo = (b2 * b2 * omg * (ebw * (2 - bw) - omg)
                     - s0_hi * (b_iv ** 3) * ebw)
        hv = hv0 - s_iv
        kh_min = arb_min(kh_min, num_kh_lo / (hv * hv))

        # H_s / Z_s is decreasing in s (min at s = s0_hi; max <= b_hi proved below)
        lz_min = arb_min(lz_min, hvc / zvc)
        # H' / H_s and b * e^{bw} / H_s are increasing in s (max at s = s0_hi)
        lh_max = arb_max(lh_max, hpv / hvc)
        cR_max = arb_max(cR_max, b_iv * ebw / hvc)

    use_z0 = bool(kz_max <= 0)
    use_h1 = bool(kh_min >= 0)
    kz_pos = arb(0) if use_z0 else arb_hi(kz_max)
    # Since b_hi <= 1/2, 1 - 2*bw + (bw)^2/2 >= 0 on [0, 1], so Z_0'' Z_0 - H_0^2 <= 0 always;
    # hence H_s(w)/Z_s(w) <= H_0(w)/Z_0(w) <= H_0(0)/Z_0(0) = beta <= b_hi.
    lz_hi = b_hi
    lz_lo = arb_lo(lz_min)
    require(lz_lo > 0, "lz_lo <= 0")
    # Note: for H_s(1-d)/H_s(1) when use_h1, effective s at b_hi is s_eff = sigma_hi * b_hi.
    s_eff = arb_hi(sigma_hi * b_hi)
    require(s_eff < b_hi and b3e <= b_hi - s_eff, "s_eff bound failed")
    if use_h1:
        # H_s'/H_s is nondecreasing on [0, 1], so max is at w = 1.
        # H_s'(1)/H_s(1) = lim_{w->1^-} (1 - H_s(w)/H_s(1))/(1 - w) is nondecreasing in
        # (s/b, b, g) by Lemma 3.1(3), so maximized at (b_hi, g_hi, s_eff).
        hp1 = b_hi * b_hi * (g_hi + b_hi.expm1())
        hc1 = H0_fn(b_hi, arb(1), g_hi) - s_eff
        lh_hi = arb_hi(hp1 / hc1)
    else:
        lh_hi = arb_hi(lh_max)
    cR_hi = arb_hi(cR_max)
    return {
        "b_lo": b_lo, "b_hi": b_hi, "g_lo": g_lo, "g_hi": g_hi,
        "s0_hi": s0_hi, "sigma_hi": sigma_hi, "s_eff": s_eff,
        "use_z0": use_z0, "use_h1": use_h1, "kz_pos": kz_pos,
        "lz_hi": lz_hi, "lz_lo": lz_lo, "lh_hi": lh_hi, "cR_hi": cR_hi,
    }


def psi_z_lo_fn(bc_const, d):
    """Certified lower bound on psi_z(d) for d in [0, 1] (valid for all s since b_hi <= 1/2)."""
    return 1 / Z0_fn(bc_const["b_hi"], d, bc_const["g_hi"])


def psi_h_lo_fn(bc_const, d):
    """Certified lower bound on psi_h(d) for d in [0, 1]."""
    if bc_const["use_h1"]:
        bh = bc_const["b_hi"]
        gh = bc_const["g_hi"]
        se = bc_const["s_eff"]
        return (H0_fn(bh, 1 - d, gh) - se) / (H0_fn(bh, arb(1), gh) - se)
    return (-bc_const["lh_hi"] * d).exp()


def psi2_lo_fn(bc_const, y_hi):
    """Certified lower bounds (pf2_eff, pfo2) on truncated {0, G_1, G_2} avoidance of arc len <= y_hi."""
    bh = bc_const["b_hi"]
    gh = bc_const["g_hi"]
    sig = bc_const["sigma_hi"]
    # H_2(w) = (b - s) + g*b^2*w is log-concave, so H_2(w)/H_2(w+y) >= H_2(0)/H_2(y)
    # = 1 / (1 + g*b*y / (1 - s/b)) >= 1 / (1 + g_hi*b_hi*y_hi / (1 - sigma_hi)).
    pfo2 = arb_lo(1 / (1 + gh * bh * y_hi / (1 - sig)))
    # Z_2(w) = (1 + s) + (b - s)*w + 0.5*g*b^2*w^2.
    # Z_2'(w)/Z_2(w) <= ((b - s) + g*b^2*w) / (1 + s + (b - s)*w + 0.5*g*b^2*w^2),
    # decreasing in s (since s >= 0, 1 - w >= 0), so Z_2(w)/Z_2(w+y) minimized at s = 0!
    # At s = 0, Z_2'' Z_2 - (Z_2')^2 = b^2 * (g - 1 - g*b*w - 0.5*g^2*b^2*w^2) <= 0 ALWAYS
    # (since g <= 1)! Hence Z_2(w; s=0)/Z_2(w+y; s=0) >= 1 / Z_2(y; s=0)
    # >= 1 / (1 + b_hi*y_hi + 0.5*g_hi*(b_hi*y_hi)^2)!
    by = bh * y_hi
    pf2 = arb_lo(1 / (1 + by + gh * by * by / 2))
    return arb_min(pf2, pfo2), pfo2


def clean_B_bounds(bc_const, y_lo, y_hi):
    """Certified (P_b*, Q_b*, E_b*) for a clean B edge (any s in [0, s0_hi], y in [y_lo, y_hi]).

    Uses s = 0 dominance (P_b(s) <= P_b(0), Q_b(s) <= Q_b(0), R_b(s) = R_b(0)),
    monotonicity of Z_0(w)/Z_0(1) (decreasing in b and g), and exact R_b series bound.
    """
    bl = bc_const["b_lo"]
    bh = bc_const["b_hi"]
    gl = bc_const["g_lo"]
    gh = bc_const["g_hi"]
    z1_hi = Z0_fn(bh, arb(1), gh)
    z1_lo = Z0_fn(bl, arb(1), gl)
    Pb = arb_hi(1 - Z0_fn(bh, y_lo, gh) / z1_hi)
    Qb = arb_hi(1 - Z0_fn(bh, 1 - y_hi, gh) / z1_hi)
    ych = 1 - y_lo
    # (e^{b y} - 1)(e^{b(1-y)} - 1) - (1-g) b^2 y(1-y)
    #   = g b^2 y(1-y) + sum_{j,k>=1, j+k>=3} b^{j+k} y^j (1-y)^k / (j! k!),
    # nondecreasing in b, g, y (first factor), and 1-y (second factor).
    rb_num = (bh * y_hi).expm1() * (bh * ych).expm1() - (1 - gh) * bh * bh * y_hi * ych
    Rb = arb_min(arb_min(Pb, Qb), arb_hi(rb_num / z1_lo))
    Rb = arb_max(Rb, arb(0))
    Eb1 = arb_max(arb(0), 1 - Pb - Qb + Rb)
    require(Pb >= 0 and Pb <= 1 and Qb >= 0 and Qb <= 1, "bad Pb/Qb")
    require(Eb1 >= 0 and Eb1 <= 1 - Pb and Eb1 <= 1 - Qb, "bad Eb1")
    return 1 - Pb, 1 - Qb, Eb1


# ============================================================================
# Certified 4-variable c_fK(bc, du) via arb B&B with monotonicity + centered form
# ============================================================================

def _make_cfk_evaluators(bc_const, y_lo, y_hi, bc, du, target_arb, u1b, v1b, e1b):
    """Build (ych, yh, m, eval_g_only, eval_g_and_dg) for c_fK(bc, du) on [y_lo, y_hi]."""
    require(y_lo >= 0 and y_hi <= 1 and y_lo <= y_hi, "bad c_fK y interval")
    bh = bc_const["b_hi"]
    gh = bc_const["g_hi"]
    omg_lo = 1 - gh
    se = bc_const["s_eff"]
    use_h1 = bc_const["use_h1"]
    lz_hi = bc_const["lz_hi"]
    lh_hi = bc_const["lh_hi"]
    cR_hi = bc_const["cR_hi"]
    kzp = bc_const["kz_pos"]
    h1_den = H0_fn(bh, arb(1), gh) - se if use_h1 else arb(1)
    bh2 = bh * bh

    ych = arb_min(arb(1), arb_hi(1 - y_lo))
    yh = arb_min(arb(1), arb_hi(y_hi))
    require(ych.is_exact() and yh.is_exact() and ych >= 0 and yh >= 0, "bad c_fK endpoints")
    Ub = u1b ** bc
    Vb = v1b ** bc
    Eb = e1b ** bc
    m = du - 1
    cz_pen = arb(0) if (m == 0 or kzp == 0) else arb_hi((m * kzp * ych * yh).expm1())
    half = arb(1) / 2
    inv24 = arb(1) / 24

    def z_hi(d):
        bd = bh * d
        return bd.exp() - omg_lo * bd * bd * half

    def zp_hi(d):
        bd = bh * d
        return bh * (bd.exp() - omg_lo * bd)

    def ph_and_dp(d):
        """Returns (psi_h(d), -d/dd psi_h(d) = d(1 - psi_h(d))/dd >= 0)."""
        if use_h1:
            w = 1 - d
            bw = bh * w
            ebw = bw.exp()
            val = (bh * (ebw - omg_lo * bw) - se) / h1_den
            # d/dd (1 - H(1-d)/H(1)) = H'(1-d)/H(1)
            dval = bh2 * (gh + bw.expm1()) / h1_den
            return val, dval
        e = (-lh_hi * d).exp()
        return e, lh_hi * e

    def ph_only(d):
        if use_h1:
            w = 1 - d
            bw = bh * w
            return (bh * (bw.exp() - omg_lo * bw) - se) / h1_den
        return (-lh_hi * d).exp()

    def eval_g_only(a10, a20, a1b, a2b):
        b10 = ych - a10
        b20 = yh - a20
        P0 = 1 - ph_only(b10)
        Q0 = 1 - ph_only(b20)
        r10 = -(-bh * b10).expm1()
        r20 = -(-bh * b20).expm1()
        R0 = cR_hi * r10 * r20
        if m == 0:
            A1, A2, A0 = Vb, Ub, Eb
        else:
            Ud = z_hi(ych - a1b) ** (-m)
            Vd = z_hi(yh - a2b) ** (-m)
            A1 = Vb * Vd
            A2 = Ub * Ud
            A0 = Eb * Ud * Vd
        nb = (A1 + A2 - A0) - (A1 - A0) * Q0 - (A2 - A0) * P0 - A0 * R0 - cz_pen
        L1 = lh_hi * a10 + (m * lz_hi * a1b if m else 0)
        eh = (L1 * half).exp()
        w1 = 1 / (1 + eh)
        w2 = eh * w1
        eu = half + L1 * inv24
        eh2 = (lh_hi * a20 * half).exp()
        e12 = (lh_hi * a20).exp()
        if m == 0:
            rh, r1 = eh2, e12
        else:
            rh = eh2 * (z_hi(a2b * half) ** m)
            r1 = e12 * (z_hi(a2b) ** m)
        er = w1 * (1 + (rh - 1) * eu) + w2 * (rh + (r1 - rh) * eu)
        return nb - target_arb * er

    def eval_g_and_dg(a10, a20, a1b, a2b):
        b10 = ych - a10
        b20 = yh - a20
        ph1, dP1 = ph_and_dp(b10)   # dP0/da10 = -dP1
        ph2, dQ2 = ph_and_dp(b20)   # dQ0/da20 = -dQ2
        P0 = 1 - ph1
        Q0 = 1 - ph2
        r10 = -(-bh * b10).expm1()
        r20 = -(-bh * b20).expm1()
        R0 = cR_hi * r10 * r20
        # -dR0/da10 = cR_hi * bh * (1 - r10) * r20
        m_dR0_1 = cR_hi * bh * (1 - r10) * r20
        m_dR0_2 = cR_hi * bh * r10 * (1 - r20)
        if m == 0:
            Ud = arb(1); Vd = arb(1); dU = arb(0); dV = arb(0)
            A1, A2, A0 = Vb, Ub, Eb
        else:
            b1b = ych - a1b
            b2b = yh - a2b
            z1b = z_hi(b1b)
            z2b = z_hi(b2b)
            Ud = z1b ** (-m)
            Vd = z2b ** (-m)
            dU = m * zp_hi(b1b) * Ud / z1b
            dV = m * zp_hi(b2b) * Vd / z2b
            A1 = Vb * Vd
            A2 = Ub * Ud
            A0 = Eb * Ud * Vd
        E0 = 1 - P0 - Q0 + R0
        nb = (A1 + A2 - A0) - (A1 - A0) * Q0 - (A2 - A0) * P0 - A0 * R0 - cz_pen
        dnb0 = (A2 - A0) * dP1 + A0 * m_dR0_1
        dnb1 = (A1 - A0) * dQ2 + A0 * m_dR0_2
        dnb2 = (Ub * ph1 - Eb * Vd * E0) * dU if m else arb(0)
        dnb3 = (Vb * ph2 - Eb * Ud * E0) * dV if m else arb(0)

        L1 = lh_hi * a10 + (m * lz_hi * a1b if m else 0)
        eh = (L1 * half).exp()
        w1 = 1 / (1 + eh)
        w2 = eh * w1
        dw2 = w1 * w2 * half
        eu = half + L1 * inv24
        eh2 = (lh_hi * a20 * half).exp()
        e12 = (lh_hi * a20).exp()
        if m == 0:
            rh, r1 = eh2, e12
            drh3 = arb(0); dr13 = arb(0)
        else:
            zh = z_hi(a2b * half)
            zf = z_hi(a2b)
            rh = eh2 * (zh ** m)
            r1 = e12 * (zf ** m)
            drh3 = rh * (m * zp_hi(a2b * half) * half / zh)
            dr13 = r1 * (m * zp_hi(a2b) / zf)
        drh1 = rh * lh_hi * half
        dr11 = r1 * lh_hi
        h1 = 1 + (rh - 1) * eu
        h2 = rh + (r1 - rh) * eu
        er = w1 * h1 + w2 * h2
        der_L1 = dw2 * (h2 - h1) + (w1 * (rh - 1) + w2 * (r1 - rh)) * inv24
        c_rh = w1 * eu + w2 * (1 - eu)
        c_r1 = w2 * eu
        der0 = der_L1 * lh_hi
        der1 = c_rh * drh1 + c_r1 * dr11
        der2 = der_L1 * (m * lz_hi) if m else arb(0)
        der3 = (c_rh * drh3 + c_r1 * dr13) if m else arb(0)
        return (
            nb - target_arb * er,
            (
                dnb0 - target_arb * der0,
                dnb1 - target_arb * der1,
                dnb2 - target_arb * der2,
                dnb3 - target_arb * der3,
            ),
        )

    # Verify er > 0 and eu <= 1 trivially (L1 >= 0, rh >= 1, r1 >= rh, and L1 <= 12).
    require(lh_hi * ych + m * lz_hi * ych <= 12, "L1 > 12")
    return ych, yh, m, eval_g_only, eval_g_and_dg


def certify_cfk_single(bc_const, y_lo, y_hi, bc, du, target_arb, u1b, v1b, e1b, max_nodes=20000):
    """Certifies c_fK(bc, du) >= target_arb for all (b, g, s, y) in the box."""
    ych, yh, m, eval_g_only, eval_g_and_dg = _make_cfk_evaluators(
        bc_const, y_lo, y_hi, bc, du, target_arb, u1b, v1b, e1b
    )
    half = arb(1) / 2
    zero = arb(0)
    stack = [([zero, zero, zero, zero],
              [ych, yh, zero if m == 0 else ych, zero if m == 0 else yh])]
    nodes = 0
    while stack:
        lo, hi = stack.pop()
        nodes += 1
        require(nodes <= max_nodes, f"c_fK B&B exceeded {max_nodes} nodes for (bc={bc}, du={du})")
        done = False
        dg = None
        for _ in range(4):
            xs = [lo[k].union(hi[k]) for k in range(4)]
            gv, dg = eval_g_and_dg(xs[0], xs[1], xs[2], xs[3])
            if gv >= 0:
                done = True
                break
            changed = False
            for k in range(4):
                if hi[k] > lo[k]:
                    if dg[k] >= 0:
                        hi[k] = lo[k]
                        changed = True
                    elif dg[k] <= 0:
                        lo[k] = hi[k]
                        changed = True
            if not changed:
                break
        if done:
            continue
        # Centered form at midpoint (using dg valid on a superset of the current box)
        md = [((lo[k] + hi[k]) * half).mid() if hi[k] > lo[k] else lo[k] for k in range(4)]
        for k in range(4):
            require(lo[k] <= md[k] and md[k] <= hi[k], "c_fK midpoint outside box")
        gm = eval_g_only(md[0], md[1], md[2], md[3])
        for k in range(4):
            if hi[k] > lo[k]:
                gm = gm + dg[k] * (lo[k].union(hi[k]) - md[k])
        if gm >= 0:
            continue
        # Choose coordinate to split (largest |dg| * width, using exact arb comparison)
        best_d = -1
        best_w = zero
        for k in range(4):
            if hi[k] > lo[k] and md[k] > lo[k] and md[k] < hi[k]:
                wk = arb_hi(abs(dg[k]) * (hi[k] - lo[k]))
                if best_d < 0 or wk > best_w:
                    best_d = k
                    best_w = wk
        require(best_d >= 0, f"c_fK target failed for (bc={bc}, du={du})")
        lo1 = list(lo); hi1 = list(hi); hi1[best_d] = md[best_d]
        lo2 = list(lo); hi2 = list(hi); lo2[best_d] = md[best_d]
        stack.append((lo1, hi1))
        stack.append((lo2, hi2))
    return nodes


def verify_cfk_box(box_entry):
    """Verify one coarse c_fK table entry in certificate.json.

    Entry has: p_a, p_b, t_a, t_b, s0_max, n_y, optional n_y1 (for du == 1),
    n_yc, vals (15 rows of n_y1 or n_y ints), valsc (15 x n_yc ints),
    scaled by CERT_SCALE. Returns total_nodes.
    """
    require(isinstance(box_entry, dict), "cfk box must be dict")
    req_keys = {"p_a", "p_b", "t_a", "t_b", "s0_max", "n_y", "n_yc", "vals", "valsc"}
    require(req_keys <= set(box_entry.keys()) <= (req_keys | {"n_y1"}), "bad cfk box keys")
    p_a = parse_frac(box_entry["p_a"], "cfk.p_a")
    p_b = parse_frac(box_entry["p_b"], "cfk.p_b")
    t_a = parse_frac(box_entry["t_a"], "cfk.t_a")
    t_b = parse_frac(box_entry["t_b"], "cfk.t_b")
    s0_max = parse_frac(box_entry["s0_max"], "cfk.s0_max")
    require(0 < p_a <= p_b < 1 and 0 <= t_a <= t_b <= 1 and s0_max >= 0, "bad cfk box")
    b_lo = arb_lo(-(1 - frac_to_arb(p_a)).log())
    b_hi = arb_hi(-(1 - frac_to_arb(p_b)).log())
    g_lo = arb_lo(1 - frac_to_arb(t_b))
    g_hi = arb_hi(1 - frac_to_arb(t_a))
    s0_hi = arb_hi(frac_to_arb(s0_max))
    bc_const = compute_box_constants(b_lo, b_hi, g_lo, g_hi, s0_hi, n_w=128)

    n_y = box_entry["n_y"]
    n_y1 = box_entry.get("n_y1", n_y)
    n_yc = box_entry["n_yc"]
    require(type(n_y) is int and n_y >= 1 and type(n_y1) is int and n_y1 >= 1
            and type(n_yc) is int and n_yc >= 1, "bad cfk n_y")
    # Order of 15 (bc, du): du in 1..5, bc in 0..5-du
    bd_list = [(bc, du) for du in range(1, 6) for bc in range(6 - du)]
    vals = box_entry["vals"]
    valsc = box_entry["valsc"]
    require(isinstance(vals, list) and len(vals) == 15, "bad cfk vals len")
    require(isinstance(valsc, list) and len(valsc) == 15, "bad cfk valsc len")
    for idx, (_, du) in enumerate(bd_list):
        exp_ny = n_y1 if du == 1 else n_y
        require(isinstance(vals[idx], list) and len(vals[idx]) == exp_ny, "bad cfk vals row len")
        require(isinstance(valsc[idx], list) and len(valsc[idx]) == n_yc, "bad cfk valsc row len")
    scale = arb(CERT_SCALE)
    tot_nodes = 0
    # y in [0, 1/2] split into n_y1 equal bins (du == 1) or n_y equal bins (du >= 2)
    for nb, du_sel in ((n_y1, True), (n_y, False)):
        idxs = [idx for idx, (_, du) in enumerate(bd_list) if (du == 1) == du_sel]
        for ky in range(nb):
            yl = arb_max(arb(0), arb_lo(arb(ky) / (2 * nb)))
            yh = arb_min(arb(1), arb_hi(arb(ky + 1) / (2 * nb)))
            u1b, v1b, e1b = clean_B_bounds(bc_const, yl, yh)
            pf_lo = arb_lo(psi_z_lo_fn(bc_const, yh))
            pfo_lo = arb_lo(psi_h_lo_fn(bc_const, yh))
            for idx in idxs:
                bc, du = bd_list[idx]
                v_int = vals[idx][ky]
                require(type(v_int) is int and 0 <= v_int <= CERT_SCALE, "bad cfk int")
                tgt = arb(v_int) / scale
                if pfo_lo * (pf_lo ** (bc + du - 1)) >= tgt:
                    continue
                tot_nodes += certify_cfk_single(bc_const, yl, yh, bc, du, tgt, u1b, v1b, e1b)
    # 1 - y in [1/2, 1] split into n_yc equal bins (index ky: y in [ky/(2*n_yc), (ky+1)/(2*n_yc)])
    for ky in range(n_yc):
        yl = arb_max(arb(0), arb_lo(1 - arb(ky + 1) / (2 * n_yc)))
        yh = arb_min(arb(1), arb_hi(1 - arb(ky) / (2 * n_yc)))
        u1b, v1b, e1b = clean_B_bounds(bc_const, yl, yh)
        pf_lo = arb_lo(psi_z_lo_fn(bc_const, yh))
        pfo_lo = arb_lo(psi_h_lo_fn(bc_const, yh))
        for idx, (bc, du) in enumerate(bd_list):
            v_int = valsc[idx][ky]
            require(type(v_int) is int and 0 <= v_int <= CERT_SCALE, "bad cfkc int")
            tgt = arb(v_int) / scale
            if pfo_lo * (pf_lo ** (bc + du - 1)) >= tgt:
                continue
            tot_nodes += certify_cfk_single(bc_const, yl, yh, bc, du, tgt, u1b, v1b, e1b)
    # Also enforce nonincreasing in bc (for each du, bc+1 <= bc).
    bd_pos = {bd: i for i, bd in enumerate(bd_list)}
    for du in range(1, 5):
        nb = n_y1 if du == 1 else n_y
        for bc in range(5 - du):
            i0 = bd_pos[(bc, du)]
            i1 = bd_pos[(bc + 1, du)]
            for ky in range(nb):
                require(vals[i0][ky] >= vals[i1][ky], "cfk not nonincreasing in bc")
            for ky in range(n_yc):
                require(valsc[i0][ky] >= valsc[i1][ky], "cfkc not nonincreasing in bc")
    return tot_nodes


# ============================================================================
# Endpoint G-charge profiles (L1 + kt_t1 + kt_t2 + d2_empty)
# ============================================================================

def avg_s_fn(r0, z):
    """Exact sum_{m=0}^z comb(z, m) r0^m / (m + 1) (no division by r0, valid at r0 = 0)."""
    acc = arb(1)
    rp = arb(1)
    for m in range(1, z + 1):
        rp = rp * r0
        acc = acc + COMB[z][m] * rp / (m + 1) if z <= 6 else acc + math.comb(z, m) * rp / (m + 1)
    return acc


def compute_G_multipliers(r0, r1, chain_mult, delta, mu_d, mu_b, mu_bb,
                          y_los, y_his, lam_k1, lam_k2):
    """Returns certified lower bounds (le, lr, l2e, ls) on each y-bin, and verifies
    0 <= lr <= le, 0 <= lr <= l2e, 0 <= ls, G_r(t>=1) >= lam_k1, G_r(t>=2) >= lam_k2.
    """
    one_r0 = 1 + r0
    hr1 = r1 / 2
    half = arb(1) / 2
    ep_e = []
    ep_r0 = []
    ep_r1 = []
    ep_s = []
    for z in range(6):
        for o in range(6 - z):
            tt = 5 - z - o
            if tt > 1:
                continue
            if tt == 0 and o >= 1:
                gb1 = 5 * (o * (one_r0 ** z - 1) + max(0, o - 1) * hr1 * (one_r0 ** z))
                gde = 4 * chain_mult * (z * ((1 + hr1) * (one_r0 ** (z - 1)) - 1) if z >= 1 else arb(0))
                bc_ = (1 + hr1) * (one_r0 ** (z + 4)) - 1 if z >= 1 else arb(0)
                mu_ch = r0 * (mu_d * (gb1 + gde) + (mu_b + half * mu_bb) * gb1)
                ep_e.append((z, o, tt, arb(z), z * bc_, arb(0), mu_ch))
            if tt == 0:
                gb1 = 5 * (o + max(0, o - 1) * hr1) * (one_r0 ** z)
                r1f = hr1 if o >= 1 else arb(0)
                gde = 4 * chain_mult * (z * (1 + r1f) * (one_r0 ** (z - 1)) if z >= 1 else arb(0))
                bc_ = (1 + r1f) * (one_r0 ** (z + 4)) - 1 if z >= 1 else arb(0)
                ba_ = half * (one_r0 ** (z + 3)) if z >= 1 else arb(0)
                mu_ch = r0 * (mu_d * (gb1 + gde) + (mu_b + half * mu_bb) * gb1)
                ep_r0.append((z, o, tt, arb(z), z * bc_, z * ba_, mu_ch))
            else:
                gb1 = 5 * half * o * (one_r0 ** z)
                gde = 4 * chain_mult * (z * half * (one_r0 ** (z - 1)) if z >= 1 else arb(0))
                ba_ = half * (one_r0 ** (z + 4)) if z >= 1 else arb(0)
                mu_ch = r0 * (mu_d * (gb1 + gde) + (mu_b + half * mu_bb) * gb1)
                ep_r1.append((z, o, tt, arb(0), arb(0), z * ba_, mu_ch))
            gb1 = 5 * o * avg_s_fn(r0, z)
            gde = 4 * chain_mult * (z * avg_s_fn(r0, z - 1) if z >= 1 else arb(0))
            mu_ch = r0 * (mu_d * (gb1 + gde) + (mu_b + half * mu_bb) * gb1)
            if tt == 0:
                bc_ = avg_s_fn(r0, z + 4) - 1 if z >= 1 else arb(0)
                ba_ = avg_s_fn(r0, z + 3) if z >= 1 else arb(0)
                ep_s.append((z, o, tt, arb(z), z * bc_, z * ba_, mu_ch))
            else:
                ba_ = avg_s_fn(r0, z + 4) if z >= 1 else arb(0)
                ep_s.append((z, o, tt, arb(0), arb(0), z * ba_, mu_ch))

    dr0 = delta * r0

    def ch(ep, kb):
        return dr0 * arb_max(ep[3] * kb + ep[4], ep[5]) + ep[6]

    # Check keep_T: kb_r <= 1 for all y in (0, 1/2)
    max_r0_1 = arb(0)
    for ep in ep_r0:
        max_r0_1 = arb_max(max_r0_1, ch(ep, arb(1)))
    max_r1_1 = arb(0)
    for ep in ep_r1:
        max_r1_1 = arb_max(max_r1_1, ch(ep, arb(1)))
    # t_a + t_c >= 1: max(r0 + r1, 2*r1) (since t >= 2 has charge 0 <= max_r1_1)
    require(1 - arb_max(max_r0_1 + max_r1_1, 2 * max_r1_1) >= lam_k1, "G_r(t>=1) < lam_k1")
    # t_a + t_c >= 2: max(r0 + 0, 2*r1)
    require(1 - arb_max(max_r0_1, 2 * max_r1_1) >= lam_k2, "G_r(t>=2) < lam_k2")

    ep_r0_pos = [ep for ep in ep_r0 if ep[1] >= 1]
    le_list = []; lr_list = []; l2e_list = []; ls_list = []
    for yl, yh in zip(y_los, y_his):
        kbe = yh
        kbr = 1 - yl
        me = arb(0)
        m2e = arb(0)
        for ep in ep_e:
            me = arb_max(me, ch(ep, kbe))
            m2e = arb_max(m2e, ch(ep, kbr))
        mr = arb(0)
        for ep in ep_r0_pos:
            mr = arb_max(mr, ch(ep, kbr))
        # G_s: max over (a, c) not both (z=5, o=0, t=0)
        ms_all = arb(0)
        ms_nz = arb(0)
        for ep in ep_s:
            v = ch(ep, kbr)
            ms_all = arb_max(ms_all, v)
            if ep[0] < 5:
                ms_nz = arb_max(ms_nz, v)
        le = arb_lo(1 - 2 * me)
        l2e = arb_lo(1 - 2 * m2e)
        lr = arb_lo(1 - 2 * mr)
        ls = arb_lo(1 - (ms_all + ms_nz))
        require(lr >= 0 and ls >= 0 and le >= lr and l2e >= lr, "G multiplier inequality failed")
        le_list.append(le)
        lr_list.append(lr)
        l2e_list.append(l2e)
        ls_list.append(ls)
    return le_list, lr_list, l2e_list, ls_list


# ============================================================================
# Certified keep_T kappa bounds (plain B_{G3} truncation, no Gain B / b0)
# ============================================================================

def compute_kappas(bc_const, y_los, y_his, pf, pfo, pf2, pfo2, cfk5,
                   q1c_lo, qt1_allc_lo, p_g3_free, p_g3_clean_f, p_g3_dirty_f,
                   delta, lam_k1, lam_k2, n_L=48):
    """Returns (k1_a0[16][3], k1_a1[16], K_gg[4][18]) as exact upper-bound arbs.
    k1_a0 columns: (c0/b, cr, du).
    """
    Ny = len(y_los)
    zero = arb(0)
    one = arb(1)
    if delta == 0:
        return ([[one, one, one] for _ in range(16)],
                [one] * 16,
                [[one] * NS for _ in range(4)])

    # Exact bin endpoints y_a = ky/(2*Ny), y_b = (ky+1)/(2*Ny), width dy = 1/(2*Ny),
    # and midpoints y_m = (2*ky+1)/(4*Ny) for exact subinterval integration.
    y_as = [arb(ky) / (2 * Ny) for ky in range(Ny)]
    y_bs = [arb(ky + 1) / (2 * Ny) for ky in range(Ny)]
    y_ms = [arb(2 * ky + 1) / (4 * Ny) for ky in range(Ny)]
    dy_bin = one / (2 * Ny)

    # Prefix-sum evaluator for (1/Ny) sum_{ky=0}^{Ny-1} avg_pos(L, c, ky) * w[ky] in O(1) per L.
    def make_lin_pref(w, quad=False):
        P0 = [zero] * (Ny + 1)
        P1 = [zero] * (Ny + 1)
        P2 = [zero] * (Ny + 1) if quad else None
        for ky in range(Ny):
            wk = w[ky]; ym = y_ms[ky]
            P0[ky + 1] = P0[ky] + wk
            P1[ky + 1] = P1[ky] + wk * ym
            if quad:
                P2[ky + 1] = P2[ky] + wk * ym * ym
        return (w, P0, P1, P2)

    def eval_lin(pref, L, c):
        if not (L > 0):
            return zero
        w, P0, P1, _ = pref
        # Full bins have c * (ky + 1) / (2*Ny) <= L, i.e. ky < k_full.
        kf = max(0, min(Ny, arb_floor_int(L * (2 * Ny) / c)))
        while kf > 0 and not (L >= c * y_bs[kf - 1]):
            kf -= 1
        acc = L * P0[kf] - c * P1[kf]
        ky = kf
        while ky < Ny and not (L <= c * y_as[ky]):
            u = arb_max(zero, L - c * y_as[ky])
            v = arb_max(zero, L - c * y_bs[ky])
            acc = acc + w[ky] * (u * u - v * v) / (2 * c * dy_bin)
            ky += 1
        return acc / Ny

    def eval_quad(pref, L):
        """Exact (1/Ny) sum_ky ((L - y_m)_+^2 / L) * w[ky] in O(1) per L."""
        if not (L > 0):
            return zero
        w, P0, P1, P2 = pref
        kf = max(0, min(Ny, arb_floor_int(L * (2 * Ny))))
        while kf > 0 and not (L >= y_ms[kf - 1]):
            kf -= 1
        acc = L * P0[kf] - 2 * P1[kf] + P2[kf] / L
        ky = kf
        while ky < Ny and not (L <= y_ms[ky]):
            d = arb_max(zero, L - y_ms[ky])
            acc = acc + w[ky] * (d * d) / L
            ky += 1
        return acc / Ny

    def make_arc_eval(v_mode, both_u=False, n_u=4):
        if v_mode == 0:
            p0 = make_lin_pref([(pf2[ky] ** n_u) * cfk5[ky] for ky in range(Ny)])
            p1 = make_lin_pref([pfo2[ky] * (pf2[ky] ** (n_u - 1)) * cfk5[ky] for ky in range(Ny)])
            return lambda L: arb_lo(arb_min(eval_lin(p0, L, 2), eval_lin(p1, L, 3)))
        fv = qt1_allc_lo if v_mode == 2 else [q1c_lo[ky] * (pf[ky] ** 4) for ky in range(Ny)]
        p0 = make_lin_pref([(pf2[ky] ** n_u) * fv[ky] for ky in range(Ny)])
        p1 = make_lin_pref([pfo2[ky] * (pf2[ky] ** (n_u - 1)) * fv[ky] for ky in range(Ny)], quad=both_u)
        if both_u:
            return lambda L: arb_lo(arb_min(eval_lin(p0, L, 1), eval_quad(p1, L)))
        return lambda L: arb_lo(arb_min(eval_lin(p0, L, 1), eval_lin(p1, L, 2)))

    # k = 1: evaluate g_arc at L = y_lo (short arc) and L = 1 - y_hi (long arc)
    curves = {}
    for key in ((0, False), (1, False), (2, False), (1, True), (2, True)):
        vm, bu = key
        fn = make_arc_eval(vm, bu, 4)
        gs = [fn(y_los[ky]) for ky in range(Ny)]
        gl = [fn(1 - y_his[ky]) for ky in range(Ny)]
        curves[key] = (gs, gl)
    # Certify g_arc(vm >= 1) >= g_arc(0, False) >= 0 on every bin (used in Lemma 5.2).
    gs0, gl0 = curves[(0, False)]
    for ky in range(Ny):
        require(gs0[ky] >= 0 and gl0[ky] >= 0, f"negative g_arc at bin {ky}")
    for key in ((1, False), (2, False), (1, True), (2, True)):
        gsk, glk = curves[key]
        for ky in range(Ny):
            require(gsk[ky] >= gs0[ky] and glk[ky] >= gl0[ky], f"g_arc ordering failed for {key} bin {ky}")

    r_k1 = lam_k1 / delta

    def k1_bin_sum(key, pg, ky):
        gs, gl = curves[key]
        ps = arb_min(y_los[ky], r_k1 * gs[ky])
        pl = arb_min(1 - y_his[ky], r_k1 * gl[ky])
        return one - (one - pg) * (ps + pl)

    def k1_bin_max(key, pg, ky):
        gs, gl = curves[key]
        es_hi = arb_max(zero, y_his[ky] - r_k1 * gs[ky])
        el_hi = arb_max(zero, (1 - y_los[ky]) - r_k1 * gl[ky])
        mx = arb_max(es_hi, el_hi)
        return mx + pg * arb_max(zero, (1 - y_los[ky]) - mx)

    def k1_eval(key, pg, mode):
        acc = zero
        if mode == 0:
            for ky in range(Ny):
                acc = acc + k1_bin_sum(key, pg, ky)
        else:
            for ky in range(Ny):
                acc = acc + k1_bin_max(key, pg, ky)
        return arb_hi(acc / Ny)

    def k1_eval_du(key_c2, key_3b, pg):
        """Pointwise-in-y_f max of Case 2 (sum) and Subcase 3b (max), since 1_{3b} depends on r."""
        acc = zero
        for ky in range(Ny):
            acc = acc + arb_max(k1_bin_sum(key_c2, pg, ky), k1_bin_max(key_3b, pg, ky))
        return arb_hi(acc / Ny)

    pg_a1 = arb_min(one, 4 * p_g3_free)
    pg_g = arb_min(one, p_g3_clean_f + 3 * p_g3_free)
    pg_b = arb_min(one, p_g3_dirty_f + 3 * p_g3_free)

    k1_a0 = [None] * 16
    k1_a1 = [None] * 16
    for gs_f in (0, 1):
        for ds_f in (0, 1):
            for go_f in (0, 1):
                for do_f in (0, 1):
                    tid = gs_f * 8 + ds_f * 4 + go_f * 2 + do_f
                    if go_f == 1:
                        vm = 2 if do_f == 0 else 1
                        bu = (gs_f == 1 and ds_f == 0)
                        key = (vm, bu)
                    else:
                        key = (0, False)
                    pg = pg_g if gs_f == 1 else pg_b
                    kc0 = k1_eval(key, pg, 0)
                    if go_f == 1 and do_f == 0:
                        kcr = k1_eval(key, pg, 1)
                        kdu = kc0
                    elif go_f == 0:
                        kcr = k1_eval((0, False), pg, 1)
                        kdu = kc0
                    else:
                        kcr = k1_eval((0, False), pg, 1)
                        kdu = k1_eval_du(key, (0, False), pg)
                    require(kc0 >= 0 and kcr >= 0 and kdu >= 0, "negative k1_a0")
                    k1_a0[tid] = (kc0, kcr, kdu)
                    if gs_f == 0 and go_f == 1 and do_f == 1:
                        ka1 = k1_eval_du(key, (0, False), pg_a1)
                    else:
                        ka1 = k1_eval(key, pg_a1, 0)
                    require(ka1 >= 0, "negative k1_a1")
                    k1_a1[tid] = ka1

    # k >= 2: exact 1 - E[sum psi(L_m)] on n_L equal subintervals of [0, 1]
    require(n_L % 2 == 0 and n_L >= 4, "n_L must be even >= 4")
    r_k2 = lam_k2 / delta
    L_pts = [arb(j) / n_L for j in range(n_L + 1)]
    raw_k = [one] * NS

    for k in range(2, 7):
        nr = 10 - k
        p0 = make_lin_pref([pf2[ky] ** nr for ky in range(Ny)])
        p1 = make_lin_pref([pfo2[ky] * (pf2[ky] ** (nr - 1)) for ky in range(Ny)])
        p2 = make_lin_pref([(pfo2[ky] ** 2) * (pf2[ky] ** (nr - 2)) for ky in range(Ny)])
        psi = [
            arb_max(zero, arb_lo(arb_min(L_pts[j], r_k2 * arb_min(
                eval_lin(p0, L_pts[j], 1),
                arb_min(eval_lin(p1, L_pts[j], 2), eval_lin(p2, L_pts[j], 3)),
            ))))
            for j in range(n_L + 1)
        ]
        # k1 <= 1: Beta(1, 2k - 1)
        sav = zero
        exp1 = 2 * k - 1
        for j in range(1, n_L + 1):
            wt = 2 * k * ((1 - L_pts[j - 1]) ** exp1 - (1 - L_pts[j]) ** exp1)
            sav = sav + psi[j - 1] * wt
        vk = arb_hi(one - sav)
        raw_k[(k - 2) * 3] = vk
        raw_k[(k - 2) * 3 + 1] = vk
        # k1 == 2: e_n(d) + e_n(1 - d) for n = 2k - 2, d in [0, 1/2]
        n = 2 * k - 2
        # Precompute prefix sums for exact kernel integral on [L_{j-1}, L_j]:
        #   (n + 1) * [(1-u)^n - (1-v)^n] - n * (1 - a) * [(1-u)^{n-1} - (1-v)^{n-1}]
        S1 = [zero] * (n_L + 1)
        S2 = [zero] * (n_L + 1)
        for j in range(1, n_L + 1):
            u1 = 1 - L_pts[j - 1]
            v1 = 1 - L_pts[j]
            S1[j] = S1[j - 1] + psi[j - 1] * (n + 1) * (u1 ** n - v1 ** n)
            S2[j] = S2[j - 1] + psi[j - 1] * n * (u1 ** (n - 1) - v1 ** (n - 1))
        en_lo = [((1 - L_pts[m]) ** n) * psi[m] + S1[m] - (1 - L_pts[m]) * S2[m]
                 for m in range(n_L + 1)]
        min_sav = one
        for m in range(1, n_L // 2 + 1):
            min_sav = arb_min(min_sav, en_lo[m - 1] + en_lo[n_L - m])
        raw_k[(k - 2) * 3 + 2] = arb_hi(one - arb_max(zero, min_sav))

    # One-sided k = 2 (uncut v gets cfk5, n_u = 3)
    fn2s = make_arc_eval(0, False, 3)
    sav2s = zero
    for j in range(1, n_L + 1):
        ps = arb_max(zero, arb_lo(arb_min(L_pts[j - 1], r_k2 * fn2s(L_pts[j - 1]))))
        wt = 4 * ((1 - L_pts[j - 1]) ** 3 - (1 - L_pts[j]) ** 3)
        sav2s = sav2s + ps * wt
    v2s = arb_hi(one - sav2s)
    raw_k[16] = v2s
    raw_k[17] = v2s

    K_gg = [[one] * NS for _ in range(4)]
    for gg in range(4):
        pfu = p_g3_clean_f if (gg >> 1) else p_g3_dirty_f
        pfv = p_g3_clean_f if (gg & 1) else p_g3_dirty_f
        for k in range(2, 7):
            for k1 in (0, 1, 2):
                if k1 == 0:
                    pg = pfu + pfv + (8 - k) * p_g3_free
                elif k1 == 1:
                    pg = arb_max(pfu, pfv) + (9 - k) * p_g3_free
                else:
                    pg = (10 - k) * p_g3_free
                pg = arb_min(one, pg)
                sl = (k - 2) * 3 + k1
                K_gg[gg][sl] = arb_hi(raw_k[sl] + pg * arb_max(zero, one - raw_k[sl]))
        pg0 = arb_min(one, arb_max(pfu, pfv) + 2 * p_g3_free)
        pg1 = arb_min(one, 3 * p_g3_free)
        K_gg[gg][16] = arb_hi(v2s + pg0 * arb_max(zero, one - v2s))
        K_gg[gg][17] = arb_hi(v2s + pg1 * arb_max(zero, one - v2s))
        for sl in range(NS):
            require(K_gg[gg][sl] >= 0, "negative K_gg")
    for sl in range(NS):
        require(K_gg[1][sl] == K_gg[2][sl], "K_gg asymmetry")
    return k1_a0, k1_a1, K_gg


# ============================================================================
# Sum-of-binomials moments (exact upper bounds for monotone p_em_hi, pd_hi)
# ============================================================================

def sum_bin_moments_hi(be, jr, p_b, nd, p_d, mx):
    """Exact (m1, m2) upper bounds for comb(X, a), X = jr + Bin(be, p_b) + Bin(nd, p_d),
    where p_b, p_d are exact (zero-radius) upper bounds in [0, 1].
    """
    qb = 1 - p_b
    qd = 1 - p_d
    db = [COMB[be][k] * (p_b ** k) * (qb ** (be - k)) for k in range(be + 1)]
    dd = [COMB[nd][k] * (p_d ** k) * (qd ** (nd - k)) for k in range(nd + 1)]
    dist = [arb(0)] * (jr + be + nd + 1)
    for kb in range(be + 1):
        wb = db[kb]
        for kd in range(nd + 1):
            dist[jr + kb + kd] = dist[jr + kb + kd] + wb * dd[kd]
    m1 = [arb(0)] * (mx + 1)
    m2 = [arb(0)] * (mx + 1)
    for a in range(mx + 1):
        s1 = arb(0); s2 = arb(0)
        for x in range(a, len(dist)):
            c = COMB[x][a]
            s1 = s1 + dist[x] * c
            s2 = s2 + dist[x] * (c * c)
        m1[a] = arb_hi(s1)
        m2[a] = arb_hi(s2)
    return m1, m2


# ============================================================================
# Verify one (p, t) step across all 4 ramp bins (adaptive (a_bar, b_bar))
# ============================================================================

def verify_ramp_bin(bc_const, y_los, y_his, pf, pfo, pfc, pfoc, cfk, cfkc,
                    cb_1, cb_2, le, lr, l2e, ls,
                    r0, r1, q_nc, q_op_r1, q_cut, q_chain,
                    vc_I, vc_g0, v1f_I, v1f_Ic,
                    delta_eff, mu_d, mu_b, mu_bb, k1_a0, k1_a1, K_gg,
                    s_lo, s_hi, max_ab_depth=5, ab_psi_cache=None):
    """Verify all pair01 inequalities for all heterogeneous s_f in [s_lo, s_hi]
    at effective cost multiplier delta_eff = lam_hi * delta.
    """
    Ny = len(y_los)
    zero = arb(0)
    one = arb(1)
    half = arb(1) / 2
    bl = bc_const["b_lo"]; bh = bc_const["b_hi"]
    gl = bc_const["g_lo"]; gh = bc_const["g_hi"]

    # Clean-edge Z quantities with exact monotonicity (no s-cancellation).
    # z1 = Z_0(1) is independent of s.
    z0_lo = arb_lo(1 + s_lo)
    z0_hi = arb_hi(1 + s_hi)
    # p_em = (1 + s) / Z_0(1): max at (s_hi, b_lo, g_lo), min at (s_lo, b_hi, g_hi)
    z1_lo = arb_lo(Z0_fn(bl, one, gl))
    z1_hi = arb_hi(Z0_fn(bh, one, gh))
    p_em_hi = arb_hi(z0_hi / z1_lo)
    p_em_lo = arb_lo(z0_lo / z1_hi)
    require(p_em_lo > 0 and p_em_hi < 1, "bad p_em")

    # d1 = Z_s(1) - Z_s(0) = e^b - 1 - 0.5*(1-g)*b^2 - s (increasing in b, g; decreasing in s)
    d1_lo = arb_lo(Z0_fn(bl, one, gl) - 1 - s_hi)
    require(d1_lo > 0, "d1_lo <= 0")
    # p_g1 = (b - s) / (Z_s(1) - Z_s(0)) = 1 / (1 + (Z_0(1) - 1 - b) / (b - s))
    # (Z_0(1) - 1 - b) = 0.5*g*b^2 + Z_{>=3}(1) increasing in b, g; (b - s) decreasing in s.
    # Upper bound: min (Z_0(1) - 1 - b)/b at (b_lo, g_lo), min s/b at s_lo/b_hi!
    z2p_over_b_lo = arb_lo(gl * bl / 2 + (bl.expm1() - bl - bl * bl / 2) / bl)
    require(z2p_over_b_lo >= 0, "z2p_over_b_lo < 0")
    pg1_hi = arb_hi(1 / (1 + z2p_over_b_lo / (1 - s_lo / bh)))
    # Also interval bound for p_g1 (take min):
    pg1_hi = arb_min(one, pg1_hi)

    # Per-y-bin clean-edge bounds (for y in [yl, yh], s in [s_lo, s_hi]):
    # dy = Z_s(y) - Z_s(0) = (e^{by} - 1 - 0.5*(1-g)*(by)^2) - s*y (increasing in y, b, g; dec in s)
    # d1y = Z_s(1-y) - Z_s(0) (decreasing in y; inc in b, g; dec in s)
    # zy/z1 = (Z_0(y) + s*(1-y)) / Z_0(1): for fixed s/z1, Z_0(y)/Z_0(1) dec in b, g, inc in y;
    #   s*(1-y)/Z_0(1) >= s_lo*(1-yh)/z1_hi!
    #   (Even tighter: Z_s(y)/Z_0(1) = Z_0(y)/Z_0(1) + s*(1-y)/Z_0(1) >= Z_0(yl; bh, gh)/z1_hi + s_lo*(1-yh)/z1_hi!)
    #   And for dy/d1 = (Z_s(y) - Z_s(0)) / (Z_s(1) - Z_s(0)):
    #   write Z_s(w) - Z_s(0) = b * [(1 - s/b)*w + 0.5*g*b*w^2 + sum_{k>=3} b^{k-1} w^k / k!].
    #   Decreasing in s/b (so use sig_bin = s_hi / b_lo), decreasing in b (MLR!), decreasing in g
    #   (since w^2 * A_1(1) <= A_1(w): (1-sig)*w*(1-w) >= w^2 Z_{>=3}/b - Z_{>=3}(w)/b,
    #    checked via b_hi^3 e^{b_hi} <= b_lo - s_hi!).
    sig_bin = arb_hi(s_hi / bl)
    se_bin = arb_hi(sig_bin * bh)
    require(se_bin < bh and (bh ** 2) * bh.exp() <= 1 - sig_bin
            and (bh ** 3) * bh.exp() <= bh - se_bin, "bad sig_bin/se_bin")
    d1_bh = Z0_fn(bh, one, gh) - 1 - se_bin

    def q_open_lo(w_lo):
        return arb_lo((Z0_fn(bh, w_lo, gh) - 1 - se_bin * w_lo) / d1_bh)

    qy_lo = [q_open_lo(y_los[ky]) for ky in range(Ny)]
    q1y_lo = [q_open_lo(1 - y_his[ky]) for ky in range(Ny)]
    zy_r_lo = [arb_lo((Z0_fn(bh, y_los[ky], gh) + s_lo * (1 - y_his[ky])) / z1_hi) for ky in range(Ny)]
    z1y_r_lo = [arb_lo((Z0_fn(bh, 1 - y_his[ky], gh) + s_lo * y_los[ky]) / z1_hi) for ky in range(Ny)]
    # dy / z1 >= (1 - p_em_hi) * qy_lo (exact, zero cancellation!)
    p_op_lo = arb_lo(1 - p_em_hi)
    p_op_hi = arb_hi(1 - p_em_lo)
    dy_r_lo = [arb_lo(p_op_lo * qy_lo[ky]) for ky in range(Ny)]
    d1y_r_lo = [arb_lo(p_op_lo * q1y_lo[ky]) for ky in range(Ny)]
    # e1_I = (Z_{s(e1)}(y) - Z_{s(e1)}(0)) / Z_{s(e)}(0) >= (Z_0(yl; bl, gl) - 1 - s_hi*yl) / z0_hi
    e1_I = [arb_lo((Z0_fn(bl, y_los[ky], gl) - 1 - s_hi * y_los[ky]) / z0_hi) for ky in range(Ny)]
    e1_Ic = [arb_lo((Z0_fn(bl, 1 - y_his[ky], gl) - 1 - s_hi * (1 - y_his[ky])) / z0_hi) for ky in range(Ny)]
    for ky in range(Ny):
        require(qy_lo[ky] >= 0 and q1y_lo[ky] >= 0, "negative qy_lo/q1y_lo")
        require(e1_I[ky] >= 0 and e1_Ic[ky] >= 0, "negative e1_I/e1_Ic")

    # Exact subinterval averages of (1 - y), y, (1 - 2y) on [ky/(2*Ny), (ky+1)/(2*Ny)]
    ym = [arb(2 * ky + 1) / (4 * Ny) for ky in range(Ny)]
    avg_1my = [1 - ym[ky] for ky in range(Ny)]
    avg_y = ym
    avg_1m2y = [1 - 2 * ym[ky] for ky in range(Ny)]

    # Precompute pa1[ac][ky], pa2[ac][ky] (lower bounds for heterogeneous p_op_j in [1-p_em_hi, 1-p_em_lo]).
    # For fixed O_a of size k >= 1, P(X_{O_a} subset I^c | O_a) >= q1y_lo^k (decreasing in k).
    # Since |O_a| given |O_a| >= 1 is stochastically increasing in each p_op_j,
    # E[q^|O_a| | |O_a| >= 1] is minimized at p_op_j = 1 - p_em_lo (exact enclosure, no 1-ulp bias).
    pa1 = [[zero] * Ny for _ in range(6)]
    pa2 = [[zero] * Ny for _ in range(6)]
    q_em_lo = 1 - p_em_lo
    q_em_hi = 1 - p_em_hi
    for ac in range(1, 6):
        den = 1 - p_em_lo ** ac
        for ky in range(Ny):
            pa1[ac][ky] = zero.max(arb_lo(((p_em_lo + q_em_lo * q1y_lo[ky]) ** ac - p_em_lo ** ac) / den))
            pa2[ac][ky] = zero.max(arb_lo(((p_em_lo + q_em_lo * qy_lo[ky]) ** ac - p_em_lo ** ac) / den))

    # Precompute pb_I_lo[be][ky] = P(X_B subset I, X_B != empty) >= sum_{k=1}^be C(be,k) dy_r_lo^k p_em_lo^{be-k}
    # (actually for each f in B, P(X_f subset I, X_f != 0) >= dy_r_lo and P(X_f = 0) >= p_em_lo!)
    pbI_lo = [[zero] * Ny for _ in range(5)]
    pbIc_lo = [[zero] * Ny for _ in range(5)]
    for be in range(1, 5):
        for ky in range(Ny):
            pbI_lo[be][ky] = zero.max(arb_lo((p_em_lo + dy_r_lo[ky]) ** be - p_em_lo ** be))
            pbIc_lo[be][ky] = zero.max(arb_lo((p_em_lo + d1y_r_lo[ky]) ** be - p_em_lo ** be))

    # Precompute w_b_I, w_b_Ic for good=0 side: 0.5 * p_em^m + sum_{k=1}^m C(m,k) dy^k p_em^{m-k}
    #   = (p_em + dy)^m - 0.5 * p_em^m (nondecreasing in p_em and dy, so plug in p_em_lo, dy_r_lo!)
    wbI_lo = [[zero] * Ny for _ in range(5)]
    wbIc_lo = [[zero] * Ny for _ in range(5)]
    for m in range(5):
        for ky in range(Ny):
            wbI_lo[m][ky] = zero.max(arb_lo((p_em_lo + dy_r_lo[ky]) ** m - half * (p_em_lo ** m)))
            wbIc_lo[m][ky] = zero.max(arb_lo((p_em_lo + d1y_r_lo[ky]) ** m - half * (p_em_lo ** m)))

    # Precompute q_z1_hi(du, a_lo): upper bound on prod_{f=1}^du Z_f(b_f)/Z_f(a_f + b_f)
    # When use_z0: Z_f(b)/Z_f(a+b) <= Z_f(1-a)/Z_f(1) <= Z_{s_hi}(1-a)/Z_0(1)
    #   <= (Z_0(1 - a; b_lo, g_lo) + s_hi * a) / Z_0(1; b_lo, g_lo) (since Z_0(w)/Z_0(1) dec in b, g
    #   and s_hi*a/Z_0(1) dec in b, g!), and by Jensen (log Z_s concave) <= (Z_{s_hi}(1 - a_lo; bl, gl)/z1_lo)^du!
    # Wait: verify log Z_{s_hi}(.; bl, gl) is concave — YES, (bl, gl, s_hi) is inside the box where kz <= 0!
    def q_z1_hi(du, a_lo):
        if du == 0 or a_lo <= 0:
            return one
        if bc_const["use_z0"]:
            return arb_hi(((Z0_fn(bl, 1 - a_lo, gl) + s_hi * a_lo) / z1_lo) ** du)
        return arb_hi((-du * bc_const["lz_lo"] * a_lo).exp())

    # Precompute weighted gain scalars for each y-bin (without 1/(2*Ny), applied via exact // later):
    # (le - lr) * d1e + lr * d1t + (l2e - lr) * d2e + lr * d2t, and w_s = ls / Ny.
    fp_s = arb(FP_SCALE)
    B = FP_BITS
    M = FP_MASK
    g_div = 2 * Ny * FP_SCALE
    w_1e = [zero.max(arb_lo(le[ky] - lr[ky])) for ky in range(Ny)]
    w_1t = [zero.max(arb_lo(lr[ky])) for ky in range(Ny)]
    w_2e = [zero.max(arb_lo(l2e[ky] - lr[ky])) for ky in range(Ny)]
    w_2t = [zero.max(arb_lo(lr[ky])) for ky in range(Ny)]
    w_s = [zero.max(arb_lo(ls[ky] / Ny)) for ky in range(Ny)]

    # Exact 2^FP_BITS floored nonnegative integer tables for q_plain, q_base, and q_ab.
    # Step-level tables (independent of s_lo, s_hi) are cached in ab_psi_cache.
    if ab_psi_cache is None:
        ab_psi_cache = {}
    pa1_i = [[fp_lo_nn(x, fp_s) for x in row] for row in pa1]
    pa2_i = [[fp_lo_nn(x, fp_s) for x in row] for row in pa2]
    pbI_i = [[fp_lo_nn(x, fp_s) for x in row] for row in pbI_lo]
    pbIc_i = [[fp_lo_nn(x, fp_s) for x in row] for row in pbIc_lo]
    z1y_pow_i = [[fp_lo_nn(z1y_r_lo[ky] ** be, fp_s) for ky in range(Ny)] for be in range(5)]
    zy_pow_i = [[fp_lo_nn(zy_r_lo[ky] ** be, fp_s) for ky in range(Ny)] for be in range(5)]
    pem_d_i = [fp_lo_nn(p_em_lo ** d, fp_s) for d in range(6)]
    step_fp = ab_psi_cache.get("step_fp")
    if step_fp is None:
        pf_pow_i = [[fp_lo_nn(pf[ky] ** d, fp_s) for ky in range(Ny)] for d in range(6)]
        pfc_pow_i = [[fp_lo_nn(pfc[ky] ** d, fp_s) for ky in range(Ny)] for d in range(6)]
        pfo_i = [fp_lo_nn(x, fp_s) for x in pfo]
        pfoc_i = [fp_lo_nn(x, fp_s) for x in pfoc]
        cfk_i = {bd: [fp_lo_nn(x, fp_s) for x in row] for bd, row in cfk.items()}
        cfkc_i = {bd: [fp_lo_nn(x, fp_s) for x in row] for bd, row in cfkc.items()}
        wf_tab = {
            (1, 1): (
                [fp_lo_nn(x, fp_s) for x in w_1e],
                [fp_lo_nn(x, fp_s) for x in w_1t],
                [fp_lo_nn(x, fp_s) for x in w_2e],
                [fp_lo_nn(x, fp_s) for x in w_2t],
            ),
            (0, 0): (
                [fp_lo_nn(w_1e[ky] * avg_1m2y[ky], fp_s) for ky in range(Ny)],
                [fp_lo_nn(w_1t[ky] * avg_1m2y[ky], fp_s) for ky in range(Ny)],
                [0] * Ny,
                [0] * Ny,
            ),
        }
        wf_mix = (
            [fp_lo_nn(w_1e[ky] * avg_1my[ky], fp_s) for ky in range(Ny)],
            [fp_lo_nn(w_1t[ky] * avg_1my[ky], fp_s) for ky in range(Ny)],
            [fp_lo_nn(w_2e[ky] * avg_y[ky], fp_s) for ky in range(Ny)],
            [fp_lo_nn(w_2t[ky] * avg_y[ky], fp_s) for ky in range(Ny)],
        )
        wf_tab[(0, 1)] = wf_mix
        wf_tab[(1, 0)] = wf_mix
        step_fp = (pf_pow_i, pfc_pow_i, pfo_i, pfoc_i, cfk_i, cfkc_i, wf_tab)
        ab_psi_cache["step_fp"] = step_fp
    else:
        pf_pow_i, pfc_pow_i, pfo_i, pfoc_i, cfk_i, cfkc_i, wf_tab = step_fp

    # Precompute per-state: q_base (4 x Ny), Pt_hi (5 x 2), side_j (scalar!), Qd_j, Qb_j, e_ka_hi, ref_m2
    # Also for good=1, A_clean open-set probability bounds:
    #   For each (im, kr) with ka = 1 + kr:
    #     wa_lo = C(ra, kr) * p_op_lo^ka * p_em_lo^{ac - ka} / (1 - p_em_lo^ac)
    #     wa_hi = C(ra, kr) * p_op_hi^ka * p_em_hi^{ac - ka} / (1 - p_em_hi^ac)
    #   (And for e_ka_hi: ac * p_op_hi / (1 - p_em_lo^ac) since |O_a| | >= 1 is stoch. inc. in p_op!
    #    For e_ka_lo: ac * p_op_lo / (1 - p_em_hi^ac)!
    #    For e_im_hi: P(i_min >= m | |O_a| >= 1) = P_1(1-P_2)/(1-P_1 P_2), inc in P_1, dec in P_2.
    #    For Pt_hi[k0, 0]: (ac - |O_a|) is stoch. dec. in p_op, so max at p_em_hi!
    #    For Pt_hi[k0, 1]: P(ka = 1 | ka >= 1) is dec. in p_op, so max at p_em_hi!)
    #   Check: all 4 are exact 1-line monotonicities of |O_a| and i_min given |O_a| >= 1!
    qp1_cache = {}
    def q_plain_g1(ac, be, du):
        key = (ac, be, du)
        res = qp1_cache.get(key)
        if res is not None:
            return res
        p1 = pa1_i[ac]; p2 = pa2_i[ac]
        z1 = z1y_pow_i[be]; z2 = zy_pow_i[be]
        pd1 = pf_pow_i[du]; pd2 = pfc_pow_i[du]
        qe1 = [(((p1[ky] * z1[ky]) >> B) * pd1[ky]) >> B for ky in range(Ny)]
        qe2 = [(((p2[ky] * z2[ky]) >> B) * pd2[ky]) >> B for ky in range(Ny)]
        if be > 0:
            pmd = pem_d_i[du]; b1 = pbI_i[be]; b2 = pbIc_i[be]
            qt1 = [qe1[ky] + ((((p1[ky] * b1[ky]) >> B) * pmd) >> B) for ky in range(Ny)]
            qt2 = [qe2[ky] + ((((p2[ky] * b2[ky]) >> B) * pmd) >> B) for ky in range(Ny)]
        else:
            qt1 = qe1; qt2 = qe2
        res = (qe1, qt1, qe2, qt2)
        qp1_cache[key] = res
        return res

    qp0_cache = {}
    def q_plain_g0(be, du):
        key = (be, du)
        res = qp0_cache.get(key)
        if res is not None:
            return res
        z1 = z1y_pow_i[be]; z2 = zy_pow_i[be]
        pd1 = pf_pow_i[du - 1]; pd2 = pfc_pow_i[du - 1]
        qe1 = [(((pfo_i[ky] * z1[ky]) >> B) * pd1[ky]) >> B for ky in range(Ny)]
        qe2 = [(((pfoc_i[ky] * z2[ky]) >> B) * pd2[ky]) >> B for ky in range(Ny)]
        cf = cfk_i[(be, du)]; cfc = cfkc_i[(be, du)]
        qt1 = [a if a >= b else b for a, b in zip(qe1, cf)]
        qt2 = [a if a >= b else b for a, b in zip(qe2, cfc)]
        res = (qe1, qt1, qe2, qt2)
        qp0_cache[key] = res
        return res

    # Precompute pf^5, pfc^5, etc.
    pf5 = [arb_lo(pf[ky] ** 5) for ky in range(Ny)]
    pfc5 = [arb_lo(pfc[ky] ** 5) for ky in range(Ny)]
    pf4 = [arb_lo(pf[ky] ** 4) for ky in range(Ny)]
    # Verify side-gain dominance inequalities required by the proof:
    for ky in range(Ny):
        require(pf5[ky] >= vc_I[ky], "pf^5 < vc_I")
        require(v1f_I[ky] >= vc_I[ky], "v1f_I < vc_I")
        require(avg_1m2y[ky] * pfo[ky] * pf4[ky] >= vc_g0[ky], "v1f_g0 < vc_g0")

    # Precompute the 4 scalar side-gain sums per (kuc, du) for good=1 (15 pairs total).
    s_g1_tab = {}
    for kuc in range(1, 6):
        for du in range(6 - kuc):
            s_im = zero; s_nc = zero; s_jr = zero; s_cc = zero
            for ky in range(Ny):
                ws = w_s[ky]
                aI = ws * (qy_lo[ky] ** kuc) * (pfc[ky] ** du) * e1_Ic[ky]
                aIc = ws * (q1y_lo[ky] ** kuc) * (pf[ky] ** du) * e1_I[ky]
                s_im = s_im + aI * vc_I[ky]
                s_nc = s_nc + aI * pf5[ky] + aIc * pfc5[ky]
                s_jr = s_jr + aI * v1f_Ic[ky] + aIc * v1f_I[ky]
                s_cc = s_cc + aIc * vc_I[ky]
            s_g1_tab[(kuc, du)] = (s_im, s_nc, s_jr, s_cc)

    # Precompute the 3 scalar side-gain sums per (be, du) for good=0 (15 pairs total).
    s_g0_tab = {}
    for du in range(1, 6):
        for be in range(6 - du):
            s_be = zero; s_jr = zero; s_cc = zero
            for ky in range(Ny):
                ws = w_s[ky]
                pfdm = pf[ky] ** (du - 1)
                if be > 0:
                    s_be = s_be + ws * (
                        e1_Ic[ky] * avg_y[ky] * pfoc[ky] * (pfc[ky] ** (du - 1)) * wbI_lo[be - 1][ky] * pf5[ky]
                        + e1_I[ky] * avg_1my[ky] * pfo[ky] * pfdm * wbIc_lo[be - 1][ky] * pfc5[ky]
                    )
                base_I = ws * e1_I[ky] * pfo[ky] * pfdm * wbIc_lo[be][ky]
                s_jr = s_jr + base_I * avg_1m2y[ky] * pfo[ky] * pf4[ky]
                s_cc = s_cc + base_I * vc_g0[ky]
            s_g0_tab[(be, du)] = (s_be, s_jr, s_cc)

    qb_cache = {}
    def get_qb_min(key, qp_j):
        res = qb_cache.get(key)
        if res is not None:
            return res
        res = [list(qp_j[0][c]) for c in range(4)]
        for jr in range(1, len(qp_j)):
            for c in range(4):
                res[c] = [a if a <= b else b for a, b in zip(res[c], qp_j[jr][c])]
        res = tuple(res)
        qb_cache[key] = res
        return res

    st_data = [None] * 70
    r0_pow = [r0 ** k for k in range(6)]
    hr1 = r1 * half
    p_em_ref = p_em_hi  # for AM-GM scaling constant c_ab (any positive exact number is valid!)

    for i, (good, ac, bc, cc, du, mx) in enumerate(STATES):
        if good == 1:
            # A_clean exact monotone bounds:
            den_hi = 1 - p_em_hi ** ac   # smallest denom (at p_em_hi, p_op_lo)
            den_lo = 1 - p_em_lo ** ac   # largest denom (at p_em_lo, p_op_hi)
            e_ka_lo = arb_lo(ac * q_em_hi / den_hi)
            e_ka_hi = arb_hi(ac * q_em_lo / den_lo)
            # For heterogeneous p_j in [p_em_lo, p_em_hi],
            # P(i_min >= m | |O_a| >= 1) = P_1 (1 - P_2) / (1 - P_1 P_2),
            # where P_1 = prod_{j<m} p_j (increasing) and P_2 = prod_{j>=m} p_j (decreasing).
            e_im_hi = zero
            for m in range(1, ac):
                p1_m = p_em_hi ** m
                p2_m = p_em_lo ** (ac - m)
                e_im_hi = e_im_hi + p1_m * (1 - p2_m) / (1 - p1_m * p2_m)
            e_im_hi = arb_hi(e_im_hi)
            # Pt_hi at p_em_hi (since comb(ac - |O_a| + cc, k0) and 1_{|O_a|=1} are dec in |O_a|).
            Pt = [[zero, zero] for _ in range(5)]
            for ka in range(1, ac + 1):
                wa = COMB[ac][ka] * (q_em_hi ** ka) * (p_em_hi ** (ac - ka)) / den_hi
                z0t = (ac - ka) + cc
                for k0 in range(z0t + 1):
                    ck = COMB[z0t][k0] * r0_pow[k0]
                    Pt[k0][0] = Pt[k0][0] + wa * ck
                    if ka == 1:
                        Pt[k0][1] = Pt[k0][1] + wa * pg1_hi * ck * hr1
            for k0 in range(5):
                Pt[k0][0] = arb_hi(Pt[k0][0])
                Pt[k0][1] = arb_hi(Pt[k0][1])

            # Side gain per jr (already dotted with w_s!)
            side_j = []
            Qd_j = []
            Qb_j = []
            for jr in range(bc + 1):
                be = bc - jr
                # Compute lower bound on sum_ky w_s[ky] * side(ky)
                # Using wa_lo = C(ra, kr) * p_op_lo^ka * p_em_lo^{ac-ka} / den_lo
                # and wb_lo = C(be, kb) * p_op_lo^kb * p_em_lo^{be-kb}
                s_acc = zero
                for im in range(ac):
                    ra = ac - 1 - im
                    for kr in range(ra + 1):
                        ka = 1 + kr
                        ca = COMB[ra][kr]
                        for kb in range(be + 1):
                            kuc = ka + kb
                            wt = half if kuc == 1 else one
                            nbe = be - kb
                            nnc = ra - kr + nbe
                            # Exact lower bound on P(O_a, O_b | |O_a| >= 1) * wt:
                            prob_lo = arb_lo(wt * ca * COMB[be][kb]
                                             * (p_op_lo ** kuc)
                                             * (p_em_lo ** (ac + be - kuc)) / den_lo)
                            s_im, s_nc, s_jr, s_cc = s_g1_tab[(kuc, du)]
                            term = im * s_im + nnc * s_nc + jr * s_jr + cc * s_cc
                            s_acc = s_acc + prob_lo * term
                side_j.append(arb_lo(s_acc))
                # Q_d = (ac + bc) * q_nc + e_im * (q_cut - q_nc) + cc * q_cut
                #       + (ac - e_ka + cc + be * p_em + jr) * q_chain + q_op_r1
                # (Since e_ra_em + e_ka + e_im = ac, and q_cut >= q_nc!)
                em_b_hi = be * p_em_hi + jr
                Qd_j.append(arb_hi((ac + bc) * q_nc + e_im_hi * (q_cut - q_nc) + cc * q_cut
                                   + (ac - e_ka_lo + cc + em_b_hi) * q_chain + q_op_r1))
                Qb_j.append(arb_hi(q_op_r1 + (e_ka_hi + be * p_op_hi) * q_nc))
            # Reference m2 for AM-GM (at jr=0, abar=0, bbar=1 -> pd = p_em_ref, qz1 = 1)
            _, rm0 = sum_bin_moments_hi(bc, 0, p_em_ref, du, p_em_ref, mx)
            ref_m2 = [rm0, rm0]
            qp_j = [q_plain_g1(ac, bc - jr, du) for jr in range(bc + 1)]
            qb_min = get_qb_min((1, ac, bc, du), qp_j)
            st_data[i] = {
                "q_base": qb_min,
                "q_plain_j": qp_j,
                "Pt": Pt, "side_j": side_j, "Qd_j": Qd_j, "Qb_j": Qb_j,
                "e_ka_lo": e_ka_lo, "e_ka_hi": e_ka_hi, "ref_m2": ref_m2,
            }
        else:
            Pt = [[zero, zero] for _ in range(5)]
            z0t = ac + cc
            for k0 in range(z0t + 1):
                ck = COMB[z0t][k0] * r0_pow[k0]
                Pt[k0][0] = arb_hi(ck)
                Pt[k0][1] = arb_hi(ck * r1)
            side_j = []
            Qd_j = []
            bm_j = []
            for jr in range(bc + 1):
                be = bc - jr
                s_be, s_jr, s_cc = s_g0_tab[(be, du)]
                s_acc = be * p_em_lo * s_be + jr * s_jr + cc * s_cc
                side_j.append(arb_lo(s_acc))
                Qd_j.append(arb_hi(bc * q_nc + (ac + cc) * q_cut
                                   + (ac + cc + be * p_em_hi + jr) * q_chain))
                bm_j.append(sum_bin_moments_hi(be, jr, p_em_hi, du - 1, one, mx))
            ref_m2 = [bm_j[0][1], bm_j[0][1]]
            qp_j = [q_plain_g0(bc - jr, du) for jr in range(bc + 1)]
            qb_min = get_qb_min((0, bc, du), qp_j)
            st_data[i] = {
                "q_base": qb_min,
                "q_plain_j": qp_j,
                "Pt": Pt, "side_j": side_j, "Qd_j": Qd_j, "Qb_j": [zero] * (bc + 1),
                "bm_j": bm_j, "ref_m2": ref_m2,
            }

    # Deduplicate q_base columns (q_base depends only on (1, ac, bc, du) or (0, bc, du): 50 total).
    qb_key_of = []
    qb_keys = []
    qb_col = {}
    qb_rep = []
    for j, (gv, ac, bc, _, du, _) in enumerate(STATES):
        qk = (1, ac, bc, du) if gv == 1 else (0, bc, du)
        if qk not in qb_col:
            qb_col[qk] = len(qb_keys)
            qb_keys.append(qk)
            qb_rep.append(j)
        qb_key_of.append(qb_col[qk])
    n_qc = len(qb_keys)

    V_vec = [[None] * n_qc, [None] * n_qc]
    z2Ny = [0] * (2 * Ny)
    for gu in (0, 1):
        for ci, j in enumerate(qb_rep):
            gv = STATES[j][0]
            qb0, qb1, qb2, qb3 = st_data[j]["q_base"]
            wf0, wf1, wf2, wf3 = wf_tab[(gu, gv)]
            if gu == 0 and gv == 0:
                V_vec[gu][ci] = (
                    [(a * b) >> B for a, b in zip(wf0, qb0)]
                    + [(a * b) >> B for a, b in zip(wf1, qb1)]
                    + z2Ny
                )
            else:
                V_vec[gu][ci] = (
                    [(a * b) >> B for a, b in zip(wf0, qb0)]
                    + [(a * b) >> B for a, b in zip(wf1, qb1)]
                    + [(a * b) >> B for a, b in zip(wf2, qb2)]
                    + [(a * b) >> B for a, b in zip(wf3, qb3)]
                )

    V_mat = [None, None]
    for gu in (0, 1):
        vg = V_vec[gu]
        flat = [vg[ci][r] for r in range(4 * Ny) for ci in range(n_qc)]
        V_mat[gu] = fmpz_mat(4 * Ny, n_qc, flat)

    # Deduplicate q_plain rows (15 for good=0, 35 for good=1) and multiply exactly via fmpz_mat.
    qp_rows = [[], []]
    qp_rpos = [{}, {}]
    ij_pos = {}
    for i, (good, ac, bc, cc, du, mx) in enumerate(STATES):
        for jr in range(bc + 1):
            be = bc - jr
            rk = (ac, be, du) if good == 1 else (be, du)
            if rk not in qp_rpos[good]:
                qp_rpos[good][rk] = len(qp_rows[good])
                qp = st_data[i]["q_plain_j"][jr]
                qp_rows[good].append(qp[0] + qp[1] + qp[2] + qp[3])
            ij_pos[(i, jr)] = qp_rpos[good][rk]
    G_plain = [None, None]
    for gu in (0, 1):
        nr = len(qp_rows[gu])
        flat = [x for row in qp_rows[gu] for x in row]
        gm = fmpz_mat(nr, 4 * Ny, flat) * V_mat[gu]
        G_plain[gu] = [[int(gm[r, c]) // g_div for c in range(n_qc)] for r in range(nr)]

    # Exact positive AM-GM reference scalars sref_i[a] = sr_i[a] / 2^FP_BITS >= 2^{-20},
    # and exact ceiling upper bounds inv_sr_i[a] / 2^FP_BITS >= 1 / (2 * sref_i[a]).
    sr_min = 1 << (B - 20)
    half_s2 = 1 << (2 * B - 1)
    sqrt_ref = []
    hinv_ref = []
    for i in range(70):
        rm = st_data[i]["ref_m2"][0]
        sri = [max(sr_min, arb_floor_int(x.sqrt() * fp_s)) for x in rm]
        sqrt_ref.append(sri)
        hinv_ref.append([(half_s2 + s - 1) // s for s in sri])

    # Factored pair-weight computation in exact 2^FP_BITS ceiling integer arithmetic,
    # using c_{a,b} = sref[j][b] / sref[i][a] (so c_{a,b}^{-1} = sref[i][a] / sref[j][b]).
    r0_pow_i = [fp_hi(x, fp_s) for x in r0_pow]
    Pt_i = [[[fp_hi(st_data[i]["Pt"][k0][k1], fp_s) for k1 in (0, 1)] for k0 in range(5)]
            for i in range(70)]
    K_gg_i = [[fp_hi(x, fp_s) for x in row] for row in K_gg]
    T_ker = [[[[[0] * 5 for _ in range(5)] for _ in range(2)] for _ in range(2)] for _ in range(4)]
    for gg in range(4):
        Kg = K_gg_i[gg]
        for u1 in (0, 1):
            for v1 in (0, 1):
                for ku0 in range(5):
                    for kv0 in range(5):
                        if ku0 + u1 + kv0 + v1 >= 2:
                            T_ker[gg][u1][v1][ku0][kv0] = Kg[slot_of(ku0, u1, kv0, v1)]

    is_det = []
    V_det = [[0] * 10 for _ in range(70)]
    V_rnd = [[0] * 10 for _ in range(70)]
    for j, (gv, _, _, _, duv, mxv) in enumerate(STATES):
        rv_z = (gv == 1 and duv > 0)
        Pt = Pt_i[j]
        sr = sqrt_ref[j]
        dm = [[(b == 0 and (v1 == 0 or not rv_z)) for b in range(mxv + 1)] for v1 in (0, 1)]
        is_det.append(dm)
        for v1 in (0, 1):
            for b in range(mxv + 1):
                rb = r0_pow_i[b]
                for v0 in range(5 - b):
                    pv = Pt[v0][v1]
                    if pv == 0:
                        continue
                    kv = 5 * v1 + (v0 + b)
                    pr = (pv * rb + M) >> B
                    if dm[v1][b]:
                        V_det[j][kv] += pr
                    else:
                        V_rnd[j][kv] += (sr[b] * pr + M) >> B

    # H_pt[i][gv][u1][a][kv] >= sum_{u0} Pt[u0][u1] * r0^a * T_ker[gg][u1][v1][u0+a][kv0] (scaled 2^B)
    H_pt = [None] * 70
    U_det = [[None, None] for _ in range(70)]
    for i, (gu, _, _, _, _, mxu) in enumerate(STATES):
        Pt = Pt_i[i]
        dm = is_det[i]
        arr = [None, None]
        for gv in (0, 1):
            Tk = T_ker[gu * 2 + gv]
            a_gv = [[None] * (mxu + 1), [None] * (mxu + 1)]
            ud = [0] * 10
            for u1 in (0, 1):
                for a in range(mxu + 1):
                    ra = r0_pow_i[a]
                    vv = [0] * 10
                    for v1 in (0, 1):
                        Tuv = Tk[u1][v1]
                        for kv0 in range(5):
                            acc = 0
                            for u0 in range(5 - a):
                                pu = Pt[u0][u1]
                                if pu and u0 + a + u1 + kv0 + v1 >= 2:
                                    acc += pu * Tuv[u0 + a][kv0]
                            if acc:
                                vv[5 * v1 + kv0] = (((acc + M) >> B) * ra + M) >> B
                    a_gv[u1][a] = vv
                    if dm[u1][a]:
                        for kv in range(10):
                            ud[kv] += vv[kv]
            arr[gv] = a_gv
            U_det[i][gv] = ud
        H_pt[i] = arr

    # Build V_det_mat (10 x 70) and V_both_mat (20 x 70) for exact fmpz_mat evaluation.
    V_det_mat = fmpz_mat(10, 70, [V_det[j][kv] for kv in range(10) for j in range(70)])
    V_both_mat = fmpz_mat(20, 70,
                          [V_det[j][kv] for kv in range(10) for j in range(70)]
                          + [V_rnd[j][kv] for kv in range(10) for j in range(70)])
    MB_mat = []
    for gv in (0, 1):
        mm = fmpz_mat(70, 10, [U_det[i][gv][kv] for i in range(70) for kv in range(10)]) * V_det_mat
        MB_mat.append([[(int(mm[i, j]) + M) >> B for j in range(70)] for i in range(70)])

    # Coarse moments and (i, jr) -> j mk matrix via 2 exact fmpz_mat multiplies (one per gv).
    c_ij_idx = {}
    c_rows = [[], []]
    for i, (gu, ac, bc, cc, du, mx) in enumerate(STATES):
        dm = is_det[i]
        hi_s = hinv_ref[i]
        for jr in range(bc + 1):
            c_ij_idx[(i, jr)] = len(c_rows[0])
            if gu == 1:
                m1a, m2a = sum_bin_moments_hi(bc - jr, jr, p_em_hi, du, one, mx)
            else:
                m1a, m2a = st_data[i]["bm_j"][jr]
            m1 = [fp_hi(x, fp_s) for x in m1a]
            m2 = [fp_hi(x, fp_s) for x in m2a]
            for gv in (0, 1):
                Hi = H_pt[i][gv]
                row = [0] * 20
                for u1 in (0, 1):
                    for a in range(mx + 1):
                        if dm[u1][a]:
                            continue
                        vv = Hi[u1][a]
                        c1 = m1[a]
                        c2 = (m2[a] * hi_s[a] + M) >> B
                        for kv in range(10):
                            row[kv] += (c1 * vv[kv] + M) >> B
                            row[10 + kv] += (c2 * vv[kv] + M) >> B
                c_rows[gv].append(row)
    n_cij = len(c_rows[0])
    MK_mat = []
    for gv in (0, 1):
        mm = fmpz_mat(n_cij, 20, [x for row in c_rows[gv] for x in row]) * V_both_mat
        MK_mat.append([[(int(mm[r, j]) + M) >> B for j in range(70)] for r in range(n_cij)])

    # Precompute coarse half-value upper bound H_coarse[i][j] (exact int, scaled 2^B).
    de_i = fp_hi(delta_eff, fp_s)
    require(de_i >= 0, "negative de_i")
    H_coarse = [[0] * 70 for _ in range(70)]
    for i, (gu, ac, bc, cc, du, mx) in enumerate(STATES):
        du0 = 0 if du == 0 else 1
        sd = st_data[i]
        pt01 = sd["Pt"][0][1]
        Gp = G_plain[gu]
        jr_const = []
        for jr in range(bc + 1):
            be = bc - jr
            c_base = mu_d * (sd["Qd_j"][jr] - du) + mu_b * (sd["Qb_j"][jr] - (1 - gu)) - sd["side_j"][jr]
            c_mbb = half * mu_bb * sd["Qb_j"][jr] if gu == 1 else zero
            c4 = []
            for gv in (0, 1):
                for dv0 in (0, 1):
                    tid = gu * 8 + du0 * 4 + gv * 2 + dv0
                    kc0, kcr, kdu = k1_a0[tid]
                    ka1 = k1_a1[tid]
                    if gu == 1:
                        a0v = r0 * ((ac - sd["e_ka_lo"] + be * p_em_hi) * kc0 + (cc + jr) * kcr + du * kdu)
                    else:
                        a0v = r0 * ((ac + be * p_em_hi) * kc0 + (cc + jr) * kcr + (du - 1) * kdu)
                    c4.append(fp_hi(c_base + (c_mbb if gv == 0 else zero) + delta_eff * (a0v + pt01 * ka1), fp_s))
            jr_const.append((c_ij_idx[(i, jr)], Gp[ij_pos[(i, jr)]], c4))
        for j in range(70):
            gv = STATES[j][0]
            dv0 = 0 if STATES[j][4] == 0 else 1
            k4 = gv * 2 + dv0
            qc = qb_key_of[j]
            MKg = MK_mat[gv]
            best = None
            for r_mk, gp_row, c4 in jr_const:
                vh = c4[k4] + ((de_i * MKg[r_mk][j] + M) >> B) - gp_row[qc]
                if best is None or vh > best:
                    best = vh
            H_coarse[i][j] = best

    def half_weights(i, j):
        """Lazy exact ceiling-int (W1, W2) (scaled 2^B) for ordered pair (i, j)."""
        mx = STATES[i][5]
        gv = STATES[j][0]
        Hi = H_pt[i][gv]
        dm = is_det[i]
        hi_s = hinv_ref[i]
        vd = V_det[j]; vr = V_rnd[j]
        W1 = [[0] * (mx + 1), [0] * (mx + 1)]
        W2 = [[0] * (mx + 1), [0] * (mx + 1)]
        for u1 in (0, 1):
            for a in range(mx + 1):
                if dm[u1][a]:
                    continue
                vv = Hi[u1][a]
                s1 = 0; s2 = 0
                for kv in range(10):
                    s1 += vv[kv] * vd[kv]
                    s2 += vv[kv] * vr[kv]
                W1[u1][a] = (s1 + M) >> B
                W2[u1][a] = (((s2 + M) >> B) * hi_s[a] + M) >> B
        return W1, W2

    # 1D-factored caches for refined (a_bar, b_bar) sub-boxes (exact 2^B ints).
    # Coordinates on [0, 1] are exact dyadic integers x_k in 0..G representing x_k / G, G = 2^max_ab_depth.
    # ab_psi_cache holds only step-level (ramp-bin-independent) 1D vectors.
    G_ab = 1 << max_ab_depth
    ab_f_cache = {}
    ab_g_cache = {}
    ab_m_cache = {}
    V1_gv = [None, None]
    qc_gv_cols = [[], []]
    qc_gv_pos = [0] * n_qc
    for ci, j in enumerate(qb_rep):
        gv_ = STATES[j][0]
        qc_gv_pos[ci] = len(qc_gv_cols[gv_])
        qc_gv_cols[gv_].append(ci)
    kzp = bc_const["kz_pos"]

    def get_V1_gv(gv):
        mat = V1_gv[gv]
        if mat is None:
            cols = qc_gv_cols[gv]
            v1 = V_vec[1]
            mat = fmpz_mat(4 * Ny, len(cols), [v1[ci][r] for r in range(4 * Ny) for ci in cols])
            V1_gv[gv] = mat
        return mat

    def get_psi_1d(du, gv, x_k):
        key = ("pd", du, gv, x_k, G_ab)
        res = ab_psi_cache.get(key)
        if res is not None:
            return res
        if du == 1:
            xh = arb(x_k) / G_ab
            p1 = [0] * Ny; p2 = [0] * Ny
            for ky in range(Ny):
                yl = y_los[ky]; yh = y_his[ky]
                ycl = 1 - yh; ych = 1 - yl
                if gv == 1:
                    s1 = yh * xh; s2 = ych * xh
                else:
                    s1 = arb_min(arb_min(yh, xh), yh * xh / ycl)
                    s2 = arb_min(ych, xh)
                    if yl > 0:
                        s2 = arb_min(s2, ych * xh / yl)
                p1[ky] = fp_lo_nn(psi_z_lo_fn(bc_const, s1), fp_s)
                p2[ky] = fp_lo_nn(psi_z_lo_fn(bc_const, s2), fp_s)
            res = (p1, p2)
        else:
            b1, b2 = get_psi_1d(1, gv, x_k)
            r1_, r2_ = get_psi_1d(du - 1, gv, x_k)
            res = ([(a * b) >> B for a, b in zip(r1_, b1)],
                   [(a * b) >> B for a, b in zip(r2_, b2)])
        ab_psi_cache[key] = res
        return res

    def get_b_1d(du, b_k):
        key = ("b", du, b_k, G_ab)
        res = ab_psi_cache.get(key)
        if res is not None:
            return res
        bh_ = arb(b_k) / G_ab
        Us1 = [0] * Ny; Us2 = [0] * Ny; cz = [0] * Ny
        for ky in range(Ny):
            yh = y_his[ky]; ych = 1 - y_los[ky]
            b1_m = arb_min(ych, bh_); b2_m = arb_min(yh, bh_)
            Us1[ky] = fp_lo_nn(psi_z_lo_fn(bc_const, b1_m) ** du, fp_s)
            Us2[ky] = fp_lo_nn(psi_z_lo_fn(bc_const, b2_m) ** du, fp_s)
            if not (kzp == 0):
                cz[ky] = fp_hi((du * kzp * arb_min(b1_m * yh, ych * b2_m)).expm1(), fp_s)
        res = (Us1, Us2, cz)
        ab_psi_cache[key] = res
        return res

    def get_pzw(du, w_k):
        key = ("w", du, w_k, G_ab)
        res = ab_psi_cache.get(key)
        if res is None:
            wh = arb(w_k) / G_ab
            res = fp_lo_nn(psi_z_lo_fn(bc_const, wh) ** du, fp_s)
            ab_psi_cache[key] = res
        return res

    def get_b_term(be, du, gv, b_k):
        key = ("bt", be, du, gv, b_k, G_ab)
        res = ab_psi_cache.get(key)
        if res is not None:
            return res
        ck = ("cb", be)
        cp = ab_psi_cache.get(ck)
        if cp is None:
            cp = (
                [(fp_lo_nn(cb_1[ky][0] ** be, fp_s), fp_lo_nn(cb_1[ky][1] ** be, fp_s),
                  fp_hi(cb_1[ky][2] ** be, fp_s)) for ky in range(Ny)],
                [(fp_lo_nn(cb_2[ky][0] ** be, fp_s), fp_lo_nn(cb_2[ky][1] ** be, fp_s),
                  fp_hi(cb_2[ky][2] ** be, fp_s)) for ky in range(Ny)],
            )
            ab_psi_cache[ck] = cp
        c1, c2 = cp
        Us1, Us2, cz = get_b_1d(du, b_k)
        pb1, pb2 = get_psi_1d(du, gv, b_k)
        bt1 = [0] * Ny; bt2 = [0] * Ny
        for ky in range(Ny):
            Ub, Vb, Eb = c1[ky]; u = Us1[ky]
            df = Vb - ((Eb * u + M) >> B)
            bt1[ky] = ((Ub * u) >> B) + (((df * pb1[ky]) >> B) if df > 0 else 0)
            Ub2, Vb2, Eb2 = c2[ky]; u2 = Us2[ky]
            df2 = Vb2 - ((Eb2 * u2 + M) >> B)
            bt2[ky] = ((Ub2 * u2) >> B) + (((df2 * pb2[ky]) >> B) if df2 > 0 else 0)
        res = (bt1, bt2, cz)
        ab_psi_cache[key] = res
        return res

    def get_ab_f(be, du, gv, a_k, b_k):
        """ac-independent lower-bound factors (fe1, ft1, fe2, ft2) of q^ab (scaled 2^B)."""
        key = (be, du, gv, a_k, b_k)
        res = ab_f_cache.get(key)
        if res is not None:
            return res
        w_k = a_k + b_k
        if w_k > G_ab:
            w_k = G_ab
        pzw_d = get_pzw(du, w_k)
        pmd = pem_d_i[du]
        if pmd > pzw_d:
            pzw_d = pmd
        pj1, pj2 = get_psi_1d(du, gv, w_k)
        pa1s, pa2s = get_psi_1d(du, gv, a_k)
        bt1, bt2, cz = get_b_term(be, du, gv, b_k)
        z1p = z1y_pow_i[be]; zp = zy_pow_i[be]
        pf1 = pf_pow_i[du]; pf2_ = pfc_pow_i[du]
        pbI = pbI_i[be]; pbIc = pbIc_i[be]
        fe1 = [0] * Ny; ft1 = [0] * Ny; fe2 = [0] * Ny; ft2 = [0] * Ny
        for ky in range(Ny):
            czk = cz[ky]
            j1 = pj1[ky] if pj1[ky] >= pf1[ky] else pf1[ky]
            j2 = pj2[ky] if pj2[ky] >= pf2_[ky] else pf2_[ky]
            e1 = (z1p[ky] * j1) >> B
            e2 = (zp[ky] * j2) >> B
            if be > 0:
                t1 = e1 + ((pbI[ky] * pzw_d) >> B)
                t2 = e2 + ((pbIc[ky] * pzw_d) >> B)
            else:
                t1 = e1; t2 = e2
            d1 = ((pa1s[ky] * bt1[ky]) >> B) - czk
            if d1 > t1:
                t1 = d1
            d2 = ((pa2s[ky] * bt2[ky]) >> B) - czk
            if d2 > t2:
                t2 = d2
            fe1[ky] = e1; fe2[ky] = e2; ft1[ky] = t1; ft2[ky] = t2
        res = (fe1, ft1, fe2, ft2)
        ab_f_cache[key] = res
        return res

    def get_ab_g_row(ac, be, du, gv, a_k, b_k):
        key = (ac, be, du, gv, a_k, b_k)
        res = ab_g_cache.get(key)
        if res is not None:
            return res
        fe1, ft1, fe2, ft2 = get_ab_f(be, du, gv, a_k, b_k)
        p1 = pa1_i[ac]; p2 = pa2_i[ac]
        qv = (
            [(a * b) >> B for a, b in zip(p1, fe1)]
            + [(a * b) >> B for a, b in zip(p1, ft1)]
            + [(a * b) >> B for a, b in zip(p2, fe2)]
            + [(a * b) >> B for a, b in zip(p2, ft2)]
        )
        nc = len(qc_gv_cols[gv])
        gm = fmpz_mat(1, 4 * Ny, qv) * get_V1_gv(gv)
        res = [int(gm[0, c]) // g_div for c in range(nc)]
        ab_g_cache[key] = res
        return res

    def get_ab_m(be, jr, du, mx, a_k, b_k):
        key = (be, jr, du, a_k, b_k)
        res = ab_m_cache.get(key)
        if res is not None:
            return res
        al = arb(a_k) / G_ab
        bl_ = arb(b_k) / G_ab
        wl = al + bl_
        pd_w = arb_min(one, arb_hi(1 - wl * (1 - p_em_hi)))
        pd_b = arb_min(one, arb_hi(1 - bl_ * (1 - p_em_hi)))
        require(pd_w >= 0 and pd_b >= 0, "negative pd_w/pd_b")
        qz1 = q_z1_hi(du, al)
        m0_1, m0_2 = sum_bin_moments_hi(be, jr, p_em_hi, du, pd_w, mx)
        m1_1, m1_2 = sum_bin_moments_hi(be, jr, p_em_hi, du, pd_b, mx)
        m0_1i = [fp_hi(x, fp_s) for x in m0_1]
        m0_2i = [fp_hi(x, fp_s) for x in m0_2]
        m1_1i = [fp_hi(arb_min(arb_hi(qz1 * m1_1[a]), m0_1[a]), fp_s) for a in range(mx + 1)]
        m1_2i = [fp_hi(arb_min(arb_hi(qz1 * m1_2[a]), m0_2[a]), fp_s) for a in range(mx + 1)]
        res = (fp_hi(pd_w, fp_s), fp_hi(qz1, fp_s), (m0_1i, m1_1i), (m0_2i, m1_2i))
        ab_m_cache[key] = res
        return res

    def eval_half_refined(i, j, W1, W2, depth):
        """Adaptive upper bound (exact int, scaled 2^B) on max_{jr, (a,b) in T_2} F_{i,j}."""
        gu, ac, bc, cc, du, mx = STATES[i]
        if gu == 0 or du == 0 or depth == 0:
            return H_coarse[i][j]
        gv, _, _, _, duv, _ = STATES[j]
        dv0 = 0 if duv == 0 else 1
        tid = 8 + 4 + gv * 2 + dv0
        kc0, kcr, kdu = k1_a0[tid]
        ka1 = k1_a1[tid]
        sd = st_data[i]
        pt01 = sd["Pt"][0][1]
        c_pdw_i = fp_hi(r0 * du * kdu, fp_s)
        c_qz1_i = fp_hi(pt01 * ka1, fp_s)
        qc = qb_key_of[j]
        qcp = qc_gv_pos[qc]
        best = None
        for jr in range(bc + 1):
            be = bc - jr
            const_i = fp_hi(
                mu_d * (sd["Qd_j"][jr] - du)
                + mu_b * sd["Qb_j"][jr]
                + (half * mu_bb * sd["Qb_j"][jr] if gv == 0 else zero)
                - sd["side_j"][jr]
                + delta_eff * r0 * ((ac - sd["e_ka_lo"] + be * p_em_hi) * kc0 + (cc + jr) * kcr),
                fp_s,
            )

            def box_ub(al_k, ah_k, bl_k, bh_k):
                ah_t = G_ab - bl_k if ah_k > G_ab - bl_k else ah_k
                bh_t = G_ab - al_k if bh_k > G_ab - al_k else bh_k
                pd_wi, qz1i, m1, m2 = get_ab_m(be, jr, du, mx, al_k, bl_k)
                gain = get_ab_g_row(ac, be, du, gv, ah_t, bh_t)[qcp]
                acc = c_pdw_i * pd_wi + c_qz1_i * qz1i
                for u1 in (0, 1):
                    w1 = W1[u1]; w2 = W2[u1]
                    mm1 = m1[u1]; mm2 = m2[u1]
                    for a in range(mx + 1):
                        acc += w1[a] * mm1[a] + w2[a] * mm2[a]
                mk = (acc + M) >> B
                return const_i + ((de_i * mk + M) >> B) - gain

            stack = [(0, G_ab, 0, G_ab, 0)]
            while stack:
                al_k, ah_k, bl_k, bh_k, d = stack.pop()
                if al_k + bl_k >= G_ab:
                    # Strictly empty if > G_ab; if == G_ab, (al_k, bl_k)/G_ab is already
                    # contained in an adjacent closed dyadic box with al' + bl' < G_ab.
                    continue
                if d >= depth or best is not None:
                    ub = box_ub(al_k, ah_k, bl_k, bh_k)
                    if best is not None and ub <= best:
                        continue
                    if d >= depth:
                        best = ub
                        continue
                am = (al_k + ah_k) >> 1
                bm = (bl_k + bh_k) >> 1
                stack.append((al_k, am, bl_k, bm, d + 1))
                stack.append((am, ah_k, bm, bh_k, d + 1))
                stack.append((al_k, am, bm, bh_k, d + 1))
                stack.append((am, ah_k, bl_k, bm, d + 1))
        return best

    # Compute coarse val_p for all 2485 pairs (exact int, scaled 2^B).
    val_p = [0] * len(PAIRS)
    base_p = [0] * len(PAIRS)
    can_ref = [False] * len(PAIRS)
    pw_cache = {}
    depth_p = [0] * len(PAIRS)
    neg_mbb_i = fp_hi(-mu_bb, fp_s)
    for idx, (i, j) in enumerate(PAIRS):
        gu = STATES[i][0]; gv = STATES[j][0]
        bh_p = (de_i * (FP_SCALE + MB_mat[gv][i][j]) + M) >> B
        if gu == 1 and gv == 1:
            bh_p += fp_hi(mu_bb * r0 * arb_min(arb(4), arb_min(st_data[i]["e_ka_hi"], st_data[j]["e_ka_hi"])), fp_s)
        elif gu == 0 and gv == 0:
            bh_p += neg_mbb_i
        base_p[idx] = bh_p
        val_p[idx] = bh_p + H_coarse[i][j] + H_coarse[j][i]
        if (gu == 1 and STATES[i][4] > 0) or (gv == 1 and STATES[j][4] > 0):
            can_ref[idx] = True

    # pair01 ratio upper bounds r_hi(ac, du) = r_hi_tab / 2^B (exact, used identically in all 5 vertices)
    r_hi_tab = {}
    for ac in range(1, 5):
        for du in range(1, 6 - ac):
            r_hi_tab[(ac, du)] = fp_hi((p_em_hi ** ac) * (1 - p_em_lo ** du) / (1 - p_em_hi ** ac), fp_s)

    def group_ok(kind, cu, cv, pids):
        if kind == 0:
            return val_p[pids[0]] <= 0
        if kind == 1:
            ru = r_hi_tab[(cu[0], cu[3])]
            v1 = val_p[pids[0]]; v0 = val_p[pids[1]]
            return v1 <= 0 and (v1 << B) + ru * v0 <= 0
        if kind == 2:
            rv = r_hi_tab[(cv[0], cv[3])]
            v1 = val_p[pids[0]]; v0 = val_p[pids[1]]
            return v1 <= 0 and (v1 << B) + rv * v0 <= 0
        ru = r_hi_tab[(cu[0], cu[3])]
        rv = r_hi_tab[(cv[0], cv[3])]
        v11 = val_p[pids[0]]; v01 = val_p[pids[1]]
        v10 = val_p[pids[2]]; v00 = val_p[pids[3]]
        s1 = v11 << B
        s01 = s1 + ru * v01
        s10 = s1 + rv * v10
        s11 = s01 + rv * v10
        return (v11 <= 0 and s01 <= 0 and s10 <= 0 and s11 <= 0
                and (s11 << B) + ru * rv * v00 <= 0)

    def refine_pair(pi, d):
        if depth_p[pi] >= d or not can_ref[pi]:
            return
        i, j = PAIRS[pi]
        pw = pw_cache.get(pi)
        if pw is None:
            Wu1, Wu2 = half_weights(i, j) if (STATES[i][0] == 1 and STATES[i][4] > 0) else (None, None)
            Wv1, Wv2 = half_weights(j, i) if (STATES[j][0] == 1 and STATES[j][4] > 0) else (None, None)
            pw = (Wu1, Wu2, Wv1, Wv2)
            pw_cache[pi] = pw
        Wu1, Wu2, Wv1, Wv2 = pw
        uh = eval_half_refined(i, j, Wu1, Wu2, d)
        vh = uh if i == j else eval_half_refined(j, i, Wv1, Wv2, d)
        nv_ = base_p[pi] + uh + vh
        if nv_ < val_p[pi]:
            val_p[pi] = nv_
        depth_p[pi] = d

    n_refined = 0
    for kind, cu, cv, pids in GROUPS:
        if group_ok(kind, cu, cv, pids):
            continue
        ok = False
        for d in (1, 2, 3, 4, max_ab_depth):
            for pi in pids:
                if can_ref[pi] and depth_p[pi] < d:
                    refine_pair(pi, d)
                    n_refined += 1
                    if group_ok(kind, cu, cv, pids):
                        ok = True
                        break
            if ok:
                break
        require(ok, f"pair01 group failed: kind={kind} cu={cu} cv={cv} "
                    f"vals={[str(val_p[pi]) for pi in pids]}")
    return n_refined


def verify_leaf(args):
    """Verify one p-leaf [p_a, p_b] from certificate.json."""
    leaf, cfk_boxes, prec = args
    ctx.threads = 1
    ctx.prec = prec
    require(isinstance(leaf, dict), "leaf must be dict")
    leaf_req = {"p_a", "p_b", "n_y", "steps"}
    require(leaf_req <= set(leaf.keys()) <= (leaf_req | {"n_L"}), "bad leaf keys")
    p_a = parse_frac(leaf["p_a"], "leaf.p_a")
    p_b = parse_frac(leaf["p_b"], "leaf.p_b")
    require(0 < p_a < p_b < 1, "bad leaf interval")
    steps = leaf["steps"]
    require(isinstance(steps, list) and len(steps) >= 1, "empty steps")
    N = len(steps)
    Ny = leaf["n_y"]
    n_L = leaf.get("n_L", 48)
    require(type(Ny) is int and Ny >= 4 and type(n_L) is int and n_L >= 4 and n_L % 2 == 0, "bad Ny/n_L")

    # Parse all exact dyadic deltas first (to get exact rem(t) on each [t_{i-1}, t_i])
    deltas_q = []
    step_keys = {"d", "md", "mb", "mbb", "lk1", "lk2", "cfk"}
    for st in steps:
        require(isinstance(st, dict) and set(st.keys()) == step_keys, "bad step dict/keys")
        for key in step_keys:
            require(type(st[key]) is int, f"bad {key} type")
        di = st["d"]
        require(0 <= di <= CERT_SCALE, "bad delta int")
        deltas_q.append(Fraction(di, CERT_SCALE))

    b_lo = arb_lo(-(1 - frac_to_arb(p_a)).log())
    b_hi = arb_hi(-(1 - frac_to_arb(p_b)).log())
    b_iv = iv(b_lo, b_hi)
    # alpha / q_0 = beta^2 / 2
    aq0_lo = arb_lo(b_lo * b_lo / 2)
    aq0_hi = arb_hi(b_hi * b_hi / 2)
    # Check q_1(0) > 0: rem(0)/q_0 = (sum delta / N) * beta^2 / 2 < beta
    d_bar = sum(deltas_q) / N
    require(arb_hi(frac_to_arb(d_bar)) * aq0_hi < b_lo, "q_1(0) <= 0")

    y_as = [arb(ky) / (2 * Ny) for ky in range(Ny)]
    y_bs = [arb(ky + 1) / (2 * Ny) for ky in range(Ny)]
    y_ms = [arb(2 * ky + 1) / (4 * Ny) for ky in range(Ny)]
    dy_bin = arb(1) / (2 * Ny)
    y_los = [arb_max(arb(0), arb_lo(y_as[ky])) for ky in range(Ny)]
    y_his = [arb_min(arb(1) / 2, arb_hi(y_bs[ky])) for ky in range(Ny)]
    bd_list = [(bc, du) for du in range(1, 6) for bc in range(6 - du)]
    scale = arb(CERT_SCALE)
    zero = arb(0)
    one = arb(1)
    half = arb(1) / 2
    inv_L = Fraction(1, RAMP_L)

    # Precompute suffix sums of deltas_q: rem_q[i] = (1/N) * sum_{j=i}^{N-1} deltas_q[j]
    rem_q = [Fraction(0)] * (N + 1)
    for i in range(N - 1, -1, -1):
        rem_q[i] = rem_q[i + 1] + deltas_q[i] / N

    tot_ref = 0
    for i, st in enumerate(steps):
        if deltas_q[i] == 0:
            # delta_i = 0 => f'(t) = -alpha * G(t) <= 0 trivially!
            continue
        t_a = Fraction(i, N)
        t_b = Fraction(i + 1, N)
        # s_0(t) = rem(t) / q_0 = (beta^2 / 2) * int_t^1 delta(u) du
        s0_lo = arb_lo(frac_to_arb(rem_q[i + 1]) * aq0_lo)
        s0_hi = arb_hi(frac_to_arb(rem_q[i]) * aq0_hi)
        g_lo = arb_lo(1 - frac_to_arb(t_b))
        g_hi = arb_hi(1 - frac_to_arb(t_a))
        bc_const = compute_box_constants(b_lo, b_hi, g_lo, g_hi, s0_hi, n_w=128)

        # Look up covering c_fK box and verify containment in exact Fraction / arb!
        ci = st["cfk"]
        require(type(ci) is int and 0 <= ci < len(cfk_boxes), "bad cfk index")
        cb = cfk_boxes[ci]
        require(parse_frac(cb["p_a"], "pa") <= p_a and p_b <= parse_frac(cb["p_b"], "pb"), "cfk p mismatch")
        require(parse_frac(cb["t_a"], "ta") <= t_a and t_b <= parse_frac(cb["t_b"], "tb"), "cfk t mismatch")
        require(s0_hi <= frac_to_arb(parse_frac(cb["s0_max"], "s0")), "cfk s0 mismatch")
        c_ny = cb["n_y"]; c_ny1 = cb.get("n_y1", c_ny); c_nyc = cb["n_yc"]
        require(Ny % c_ny == 0 and Ny % c_ny1 == 0 and Ny % c_nyc == 0,
                "Ny must be divisible by cfk n_y, n_y1, and n_yc")
        ryc = Ny // c_nyc
        cfk = {}
        cfkc = {}
        for bi, bd in enumerate(bd_list):
            row = cb["vals"][bi]
            rowc = cb["valsc"][bi]
            ry = Ny // (c_ny1 if bd[1] == 1 else c_ny)
            cfk[bd] = [arb_lo(arb(row[ky // ry]) / scale) for ky in range(Ny)]
            cfkc[bd] = [arb_lo(arb(rowc[ky // ryc]) / scale) for ky in range(Ny)]

        # Step-level conservative rho_0, rho_1 (at t = t_b, beta = b_hi, s0 = s0_hi)
        tb_a = arb_hi(frac_to_arb(t_b))
        r0 = arb_hi(tb_a * aq0_hi)
        # r1 = 2 * t * alpha / (q_1 - rem) = t * beta^2 / (beta - s0) = t * beta / (1 - s0/beta)
        r1 = arb_hi(tb_a * b_hi / (1 - bc_const["sigma_hi"]))
        require(r1 >= r0, "r1 < r0")
        theta = arb_hi(arb(5) * half * r0 * ((1 + r0) ** 4))
        require(theta < 1, "chain theta >= 1")
        q_nc = arb_hi((1 + r0) ** 5 - 1)
        q_op_r1 = arb_hi(r1 * ((1 + r0) ** 4))
        q_cut = arb_hi(((1 + r1) ** 2) * ((1 + r0) ** 3) - 1)
        require(q_cut >= q_nc, "q_cut < q_nc")
        chain_mult = arb_hi(1 / (1 - theta))
        q_chain = arb_hi(theta * chain_mult * q_cut)

        # Single-edge avoidance (uniform over s in [0, s0_hi])
        pf = [arb_lo(psi_z_lo_fn(bc_const, y_his[ky])) for ky in range(Ny)]
        pfo = [arb_lo(psi_h_lo_fn(bc_const, y_his[ky])) for ky in range(Ny)]
        pfc = [arb_lo(psi_z_lo_fn(bc_const, 1 - y_los[ky])) for ky in range(Ny)]
        pfoc = [arb_lo(psi_h_lo_fn(bc_const, 1 - y_los[ky])) for ky in range(Ny)]
        pf2 = []; pfo2 = []
        for ky in range(Ny):
            a_, b_ = psi2_lo_fn(bc_const, y_his[ky])
            pf2.append(a_); pfo2.append(b_)
        cb_1 = [clean_B_bounds(bc_const, y_los[ky], y_his[ky]) for ky in range(Ny)]
        cb_2 = [clean_B_bounds(bc_const, arb_max(zero, arb_lo(1 - y_his[ky])),
                               arb_min(one, arb_hi(1 - y_los[ky]))) for ky in range(Ny)]

        # Also sharpen cfk5 with empty-arc bound
        cfk5 = [arb_max(cfk[(0, 5)][ky], arb_lo(pfo[ky] * (pf[ky] ** 4))) for ky in range(Ny)]

        # Side-edge factors vc_I, vc_g0, v1f_I, v1f_Ic (using exact avg of (1 - c*y)_+ on [y_a, y_b]).
        def avg_1mcy(c, ky):
            ya = y_as[ky]; yb = y_bs[ky]
            if one <= c * ya:
                return zero
            if one >= c * yb:
                return one - c * y_ms[ky]
            u = arb_max(zero, one - c * ya)
            v = arb_max(zero, one - c * yb)
            return (u * u - v * v) / (2 * c * dy_bin)

        vc_I = []; vc_g0 = []; v1f_I = []; v1f_Ic = []
        for ky in range(Ny):
            yh = y_his[ky]
            pf_m2 = g_lo / (g_lo + (b_hi * yh).expm1())
            eby = (-b_hi * yh).exp()
            a2 = avg_1mcy(2, ky)
            a3 = avg_1mcy(3, ky)
            a4 = avg_1mcy(4, ky)
            pf3 = pf[ky] ** 3; pf4 = pf3 * pf[ky]
            vc_I.append(zero.max(arb_lo(arb_min(a2 * (pfo[ky] ** 2) * pf3,
                                                arb_max(a2 * pf_m2, a3 * eby) * pf4))))
            vc_g0.append(zero.max(arb_lo(arb_min(a3 * (pfo[ky] ** 2) * pf3,
                                                 arb_max(a3 * pf_m2, a4 * eby) * pf4))))
            v1f_I.append(zero.max(arb_lo((one - y_ms[ky]) * pfo[ky] * pf4)))
            v1f_Ic.append(zero.max(arb_lo(y_ms[ky] * pfoc[ky] * (pfc[ky] ** 4))))

        # Global (s in [0, s0_hi]) q1c_lo and qt1_allc_lo for keep_T
        se = bc_const["s_eff"]
        d1_bh = Z0_fn(b_hi, one, g_hi) - 1 - se
        q1c_lo = [arb_lo((Z0_fn(b_hi, 1 - y_his[ky], g_hi) - 1 - se * (1 - y_his[ky])) / d1_bh)
                  for ky in range(Ny)]
        for ky in range(Ny):
            require(q1c_lo[ky] >= 0, "negative q1c_lo")
        pem_g_lo = arb_lo(1 / Z0_fn(b_hi, one, g_hi))
        require(pem_g_lo > 0 and pem_g_lo < 1, "bad pem_g_lo")
        qem_g_lo = one - pem_g_lo
        qt1_allc_lo = [one] * Ny
        for ac_ in range(1, 6):
            den_ = 1 - pem_g_lo ** ac_
            for bc_ in range(6 - ac_):
                for ky in range(Ny):
                    pa_ = ((pem_g_lo + qem_g_lo * q1c_lo[ky]) ** ac_ - pem_g_lo ** ac_) / den_
                    if bc_ == 0:
                        pb_ = one
                    else:
                        u1, v1, eb1 = cb_1[ky]
                        pb_ = (u1 ** bc_) + (v1 ** bc_) - (eb1 ** bc_)
                    qt1_allc_lo[ky] = arb_min(qt1_allc_lo[ky], zero.max(arb_lo(pa_ * pb_)))

        # B_{G3} probabilities (all increasing in b, decreasing in g, increasing in s0!)
        z3_hi = b_hi.expm1() - b_hi - b_hi * b_hi * half
        h3_hi = b_hi * (b_hi.expm1() - b_hi)
        p_g3_free = arb_hi(z3_hi / Z0_fn(b_lo, one, g_lo))
        p_g3_clean_f = arb_hi(z3_hi / (Z0_fn(b_lo, one, g_lo) - 1 - s0_hi))
        p_g3_dirty_f = arb_hi(h3_hi / (H0_fn(b_lo, one, g_lo) - s0_hi))
        require(p_g3_free <= p_g3_clean_f and p_g3_clean_f <= p_g3_dirty_f, "p_g3 ordering failed")

        # Parse dual multipliers
        for key in ("md", "mb", "mbb", "lk1", "lk2"):
            require(type(st[key]) is int and 0 <= st[key] <= CERT_SCALE, f"bad {key}")
        delta = frac_to_arb(deltas_q[i])
        mu_d = arb(st["md"]) / scale
        mu_b = arb(st["mb"]) / scale
        mu_bb = arb(st["mbb"]) / scale
        lam_k1 = arb(st["lk1"]) / scale
        lam_k2 = arb(st["lk2"]) / scale

        le, lr, l2e, ls = compute_G_multipliers(
            r0, r1, chain_mult, delta, mu_d, mu_b, mu_bb, y_los, y_his, lam_k1, lam_k2
        )
        k1_a0, k1_a1, K_gg = compute_kappas(
            bc_const, y_los, y_his, pf, pfo, pf2, pfo2, cfk5,
            q1c_lo, qt1_allc_lo, p_g3_free, p_g3_clean_f, p_g3_dirty_f,
            delta, lam_k1, lam_k2, n_L=n_L,
        )

        # Verify all ramp bins covering lambda in (0, 1] (check tightest [0.99, 1] first).
        # ab_psi_cache depends only on bc_const and y_los/y_his, so it is shared across bins.
        step_ab_psi = {}
        for lam_lo, lam_hi in reversed(RAMP_BINS):
            f_lo = max(Fraction(0), lam_lo - inv_L)
            f_hi = min(Fraction(1), lam_hi + inv_L)
            s_lo_b = arb_max(zero, arb_lo(frac_to_arb(f_lo) * s0_lo))
            s_hi_b = arb_min(s0_hi, arb_hi(frac_to_arb(f_hi) * s0_hi))
            delta_eff = arb_hi(frac_to_arb(lam_hi) * delta)
            tot_ref += verify_ramp_bin(
                bc_const, y_los, y_his, pf, pfo, pfc, pfoc, cfk, cfkc,
                cb_1, cb_2, le, lr, l2e, ls,
                r0, r1, q_nc, q_op_r1, q_cut, q_chain,
                vc_I, vc_g0, v1f_I, v1f_Ic,
                delta_eff, mu_d, mu_b, mu_bb, k1_a0, k1_a1, K_gg,
                s_lo_b, s_hi_b, ab_psi_cache=step_ab_psi,
            )

    # Final endpoint check on [p_a, p_b]:
    # p_0(p) = p - alpha(p) * d_bar, alpha(p) = 0.5 * beta^2 * (1 - p),
    # alpha(p) / p = 0.5 * beta^2 / (e^beta - 1) (increasing in beta on (0, 1]!).
    d_bar_a = frac_to_arb(d_bar)
    p_iv = iv(frac_to_arb(p_a), frac_to_arb(p_b))
    alpha_iv = b_iv * b_iv * (1 - p_iv) * half
    p0_iv = p_iv - alpha_iv * d_bar_a
    require(p0_iv > 0, f"p0 <= 0 on [{p_a}, {p_b}]")
    # Also note alpha/p = 0.5 * b^2 / expm1(b) is strictly increasing on (0, 1]
    # (check via d/db: b*(2*(e^b-1) - b*e^b) > 0 since 2*expm1(b) > b*e^b for b in (0, 1]!).
    require(2 * b_iv.expm1() > b_iv * b_iv.exp(), "alpha/p monotonicity failed")
    frac_red_lo = arb_lo(b_lo * b_lo * d_bar_a / (2 * b_lo.expm1()))
    require(frac_red_lo >= 0 and frac_red_lo < 1, "bad frac_red_lo")
    eff_eps_lo = arb_lo(frac_red_lo / (1 - frac_red_lo))
    eff_ppm = arb_floor_int(eff_eps_lo * 1000000)
    if p_b <= P_SPLIT:
        # Either p_0 < P_LO (using p_0(p) <= p_b * (1 - frac_red_lo)) or eff_eps > EPS
        p0_hi = frac_to_arb(p_b) * (1 - frac_red_lo)
        require(p0_hi < frac_to_arb(P_LO) or frac_red_lo > frac_to_arb(EPS / (1 + EPS)),
                f"leaf [{p_a}, {p_b}] failed below P_SPLIT")
    else:
        require(frac_red_lo > frac_to_arb(EPS / (1 + EPS)),
                f"leaf [{p_a}, {p_b}] failed: eff_eps_lo={fmt_ppm(eff_ppm)} <= {EPS}")
    return (str(p_a), str(p_b), N, tot_ref, p_b > P_SPLIT, eff_ppm)


def _verify_cfk_worker(args):
    box_entry, prec = args
    ctx.threads = 1
    ctx.prec = prec
    return verify_cfk_box(box_entry)


def verify_exact_preliminaries():
    # 1. Exact cubic for p_c(T) = 2 sin(pi/18) < 3473/10000: 3p - p^3 - 1 > 0
    cubic = 3 * P_HI - P_HI ** 3 - 1
    require(cubic == Fraction(9615183, 10 ** 12) and cubic > 0, "cubic check failed")
    # 2. Exact P_MAX and P_SPLIT
    require(P_SPLIT == Fraction(21, 100), "P_SPLIT mismatch")
    require(P_MAX == Fraction(72933, 200000), "P_MAX mismatch")
    # 3. Exact RAMP_BINS contiguity covering [0, 1]
    require(RAMP_BINS[0][0] == 0 and RAMP_BINS[-1][1] == 1, "RAMP_BINS endpoints")
    for k in range(len(RAMP_BINS) - 1):
        require(RAMP_BINS[k][0] < RAMP_BINS[k][1] == RAMP_BINS[k + 1][0], "RAMP_BINS gap")
    require(RAMP_BINS[-1][0] < RAMP_BINS[-1][1], "RAMP_BINS last")
    # 4. Exact |partial B_{1002}| = 4 * 1002^2 + 2 = 4016018
    k_b = RAMP_L + 2
    require(4 * k_b * k_b + 2 == 4016018, "sphere count mismatch")
    # 5. Exact check that all 2485 pairs appear in GROUPS
    seen = set()
    for _, _, _, pids in GROUPS:
        seen.update(pids)
    require(len(seen) == len(PAIRS) == 2485, "GROUPS does not cover all 2485 pairs")


def run_selftest(prec):
    ctx.prec = prec
    # Negative control 1: 3472/10000 must fail the cubic
    p_bad = Fraction(3472, 10000)
    require(3 * p_bad - p_bad ** 3 - 1 < 0, "selftest cubic failed")
    # Negative control 2: c_fK B&B must reject an impossible target (1.0 at y = 0.25)
    bc = compute_box_constants(arb("0.4"), arb("0.41"), arb("0.5"), arb("0.55"), arb("0.01"))
    u1, v1, e1 = clean_B_bounds(bc, arb("0.24"), arb("0.25"))
    rejected = False
    try:
        certify_cfk_single(bc, arb("0.24"), arb("0.25"), 0, 5, arb("0.99"), u1, v1, e1, max_nodes=200)
    except RuntimeError:
        rejected = True
    require(rejected, "selftest c_fK did not reject 0.99")
    # Negative control 3: compute_G_multipliers must reject lam_k1 = 1 at r0 > 0, delta > 0
    rejected = False
    try:
        compute_G_multipliers(arb("0.05"), arb("0.2"), arb("1.2"), arb("0.3"),
                              arb(0), arb(0), arb(0), [arb(0)], [arb("0.5")], arb(1), arb(1))
    except RuntimeError:
        rejected = True
    require(rejected, "selftest G_multipliers did not reject lam_k1=1")
    # Positive control 4: check Z''Z - (Z')^2 and H''H - (H')^2 identities at a point
    b = arb("0.45"); g = arb("0.6"); s = arb("0.02"); w = arb("0.37")
    bw = b * w; ebw = bw.exp(); c = (1 - g) * b * b
    z = ebw - c * w * w / 2 + s * (1 - w)
    zp = b * ebw - c * w - s
    zpp = b * b * ebw - c
    lhs = zpp * z - zp * zp
    rhs = -c * ebw * (1 - 2 * bw + bw * bw / 2) - c * c * w * w / 2 + s * (zpp * (1 - w) + 2 * (b * ebw - c * w)) - s * s
    tol_id = arb(1) / (1 << (prec - 16))
    require(abs(lhs - rhs) < tol_id, "selftest Z identity failed")
    h = zp; hp = zpp; hpp = b ** 3 * ebw
    hlhs = hpp * h - hp * hp
    hrhs = (b ** 4) * (1 - g) * (ebw * (2 - bw) - (1 - g)) - s * (b ** 3) * ebw
    require(abs(hlhs - hrhs) < tol_id, "selftest H identity failed")
    # Positive control 5: check _make_cfk_evaluators derivatives vs central differences
    # for both (use_z0, use_h1) = (True, True) and (False, False), m = 0 (du=1) and m = 3 (du=4), bc = 1.
    bc_tt = compute_box_constants(arb("0.4"), arb("0.405"), arb("0.1"), arb("0.12"), arb("0.002"))
    bc_ff = compute_box_constants(arb("0.4"), arb("0.405"), arb("0.98"), arb("1.0"), arb("0.03"))
    require(bc_tt["use_z0"] and bc_tt["use_h1"], "selftest expected (True, True)")
    require((not bc_ff["use_z0"]) and (not bc_ff["use_h1"]), "selftest expected (False, False)")
    eps_d = arb(1) / (1 << 25)
    tol_d = arb(1) / (1 << 35)
    for bcc in (bc_tt, bc_ff):
        uu, vv, ee = clean_B_bounds(bcc, arb("0.24"), arb("0.25"))
        for du_ in (1, 4):
            _, _, m_, fg, fdg = _make_cfk_evaluators(
                bcc, arb("0.24"), arb("0.25"), 1, du_, arb("0.65"), uu, vv, ee
            )
            pt = [arb("0.31"), arb("0.11"), arb(0) if m_ == 0 else arb("0.27"),
                  arb(0) if m_ == 0 else arb("0.09")]
            gv, dg = fdg(*pt)
            require(abs(gv - fg(*pt)) < tol_id, "selftest c_fK g mismatch")
            for k in range(2 if m_ == 0 else 4):
                pp = list(pt); pm = list(pt)
                pp[k] = pp[k] + eps_d; pm[k] = pm[k] - eps_d
                cd = (fg(*pp) - fg(*pm)) / (2 * eps_d)
                require(abs(cd - dg[k]) < tol_d, f"selftest c_fK dg[{k}] mismatch")
    # Positive control 6: check arb_floor_int / arb_ceil_int on positive, negative, and exact values
    require(arb_floor_int(arb("3.9")) == 3 and arb_ceil_int(arb("3.1")) == 4, "selftest fp pos")
    require(arb_floor_int(arb("-3.1")) == -4 and arb_ceil_int(arb("-3.9")) == -3, "selftest fp neg")
    require(arb_floor_int(arb(5)) == 5 and arb_ceil_int(arb(-5)) == -5, "selftest fp exact")


def main():
    parser = argparse.ArgumentParser(description="Certified verifier for PC-90640 (eps = 0.05).")
    parser.add_argument("--cert", default=None, help="Path to certificate.json (default: alongside verify.py)")
    parser.add_argument("--jobs", type=int, default=1, help="Worker processes (1 or 2)")
    parser.add_argument("--prec", type=int, default=100, help="arb working precision in bits (>= 80)")
    parser.add_argument("--selftest", action="store_true", help="Run internal positive/negative controls")
    try:
        args = parser.parse_args()
    except SystemExit as exc:
        if exc.code == 0:
            return 0
        print("NOT VERIFIED")
        return 1

    t0 = time.time()
    try:
        require(args.jobs in (1, 2), "--jobs must be 1 or 2")
        require(args.prec >= 80, "--prec must be >= 80")
        ctx.threads = 1
        ctx.prec = args.prec
        cert_path = args.cert
        if cert_path is None:
            cert_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificate.json")
        verify_exact_preliminaries()
        if args.selftest:
            run_selftest(args.prec)
            print("selftest: PASS (6/6)")

        with open(cert_path, "r", encoding="utf-8") as fh:
            cert = json.load(
                fh,
                parse_float=_reject_json_float,
                parse_constant=_reject_json_const,
                object_pairs_hook=_no_dup_pairs,
            )
        require(isinstance(cert, dict), "certificate root must be dict")
        require(set(cert.keys()) == {"scale", "ramp_L", "cfk_boxes", "leaves"},
                "unexpected or missing certificate root keys")
        require(type(cert.get("scale")) is int and cert["scale"] == CERT_SCALE,
                "certificate scale mismatch")
        require(type(cert.get("ramp_L")) is int and cert["ramp_L"] == RAMP_L,
                "certificate ramp_L mismatch")
        cfk_boxes = cert["cfk_boxes"]
        leaves = cert["leaves"]
        require(isinstance(cfk_boxes, list) and len(cfk_boxes) >= 1, "empty cfk_boxes")
        require(isinstance(leaves, list) and len(leaves) >= 1, "empty leaves")

        # Exact rational partition contiguity & endpoint coverage of [P_LO, P_MAX]
        cur = P_LO
        for idx, lf in enumerate(leaves):
            require(isinstance(lf, dict), f"leaves[{idx}] must be dict")
            pa = parse_frac(lf["p_a"], f"leaves[{idx}].p_a")
            pb = parse_frac(lf["p_b"], f"leaves[{idx}].p_b")
            require(pa == cur and pb > pa, f"partition gap/overlap at leaf {idx}: [{pa}, {pb}] vs {cur}")
            cur = pb
        require(cur == P_MAX, f"partition end mismatch: {cur} != {P_MAX}")

        # 1. Verify all c_fK boxes
        t1 = time.time()
        cfk_tasks = [(bx, args.prec) for bx in cfk_boxes]
        if args.jobs == 1:
            cfk_nodes = [_verify_cfk_worker(tk) for tk in cfk_tasks]
        else:
            with ProcessPoolExecutor(max_workers=args.jobs) as ex:
                cfk_nodes = list(ex.map(_verify_cfk_worker, cfk_tasks))
        print(f"c_fK boxes: {len(cfk_boxes)} verified, total B&B nodes = {sum(cfk_nodes)} "
              f"({time.time() - t1:.2f}s)", flush=True)

        # 2. Verify all p-leaves (schedule largest step counts first when --jobs 2)
        t2 = time.time()
        if args.jobs == 1:
            results = [verify_leaf((lf, cfk_boxes, args.prec)) for lf in leaves]
        else:
            order = sorted(
                range(len(leaves)),
                key=lambda k: (-(len(leaves[k]["steps"]) if isinstance(leaves[k].get("steps"), list) else 0), -k),
            )
            leaf_tasks = [(leaves[k], cfk_boxes, args.prec) for k in order]
            with ProcessPoolExecutor(max_workers=args.jobs) as ex:
                results = list(ex.map(verify_leaf, leaf_tasks))
        tot_steps = sum(r[2] for r in results)
        tot_ref = sum(r[3] for r in results)
        above = [r[5] for r in results if r[4]]
        require(len(above) >= 1, "no leaves above P_SPLIT")
        min_eff_ppm = min(above)
        print(f"p-partition: [{P_LO}, {P_MAX}] covered by {len(leaves)} contiguous leaves "
              f"({tot_steps} time steps, {tot_ref} adaptive (a,b) refinements, {time.time() - t2:.2f}s)")
        print(f"Theorem 1.1: eps = {EPS} (0.05), prec = {args.prec}, "
              f"min certified eff_eps above {P_SPLIT} >= {fmt_ppm(min_eff_ppm)}")
        print(f"total time: {time.time() - t0:.2f}s")
        print("VERIFIED")
        return 0
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        print("NOT VERIFIED")
        return 1


if __name__ == "__main__":
    sys.exit(main())
