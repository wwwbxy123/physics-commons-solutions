#!/usr/bin/env python3
"""Self-contained rigorous verifier for 3D Ising mixed-correlator OPE bounds.

Verifies exact integer/rational crossing-equation functionals stored in
certificates.json for PC-10886 (3D Ising block N6: Certified OPE coefficients) using:
  1. Exact multivariate rational polynomial algebra (flint.fmpq_mpoly_ctx) for
     the Dolan-Osborn quadratic/quartic Casimir reduction, the Hogervorst-
     Osborn-Rychkov (HOR) 4th-order diagonal ODE, the Volterra recurrence
     operator identity, the conjugated transverse Casimir recursion in (t, b),
     the uniform polynomial tail-bound induction polynomials, the quadratic
     Bernstein (blossom) and affine-shift identities, the 2D Schur-complement
     identity, and the OPE-bound affine identities.
  2. Exact rational (fractions.Fraction) tile-coverage and precondition checks.
  3. Arbitrary-precision ball arithmetic (flint.arb, flint.arb_mat,
     flint.arb_poly) with rigorous 1D and 2D Taylor models (explicit remainder balls), exact
     geometric-ratio bounds on untruncated radial tails, and rigorous
     Taylor/mean-value branch-and-bound bisection over all continuous
     parameters (Delta, Delta_sigma, Delta_eps) and the full all-spin
     asymptotic tail (omega, u) in [0, 1]^2 for E >= X0.

Zero floating-point literals, zero float() calls, zero assert statements,
zero network/subprocess/randomness usage. Fails closed via RuntimeError.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re
import sys
import time

import flint
from flint import arb, arb_mat, arb_poly, ctx, fmpq, fmpq_mpoly_ctx, fmpz


# Interval constants enclosing [-1, 1] and [0, 1] (verified in main()).
UNIT = arb(0, 1)              # Ball enclosing [-1, 1].
ZERO_ONE = arb(1, 1) / 2      # Ball enclosing [0, 1].
HALF_Q = Fraction(1, 2)
ONE_Q = Fraction(1, 1)
ZERO_Q = Fraction(0, 1)
RAT_RE = re.compile(r"\A[+-]?[0-9]+(?:/[0-9]+)?\Z")
INT_RE = re.compile(r"\A[+-]?[0-9]+\Z")
DEC12_RE = re.compile(r"\A[0-9]+\.[0-9]{12}\Z")


def require(cond: bool, msg: str) -> None:
    """Fail-closed check (never stripped by python -O or -OO)."""
    if cond is not True:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def is_pos(x: arb) -> bool:
    """True iff x is a finite Arb ball contained strictly in (0, +inf)."""
    if x.is_finite() is True and (x > 0) is True:
        return True
    return False


def is_nonneg(x: arb) -> bool:
    """True iff x is a finite Arb ball contained in [0, +inf)."""
    if x.is_finite() is True and (x >= 0) is True:
        return True
    return False


def parse_rat(s: object, label: str) -> Fraction:
    require(isinstance(s, str), f"{label} must be an exact rational string")
    require(RAT_RE.fullmatch(s) is not None, f"{label} invalid rational: {s!r}")
    if "/" in s:
        ns, ds = s.split("/", 1)
        d = int(ds)
        require(d > 0, f"{label} denominator must be positive: {s!r}")
        return Fraction(int(ns), d)
    return Fraction(int(s), 1)


def parse_int_str(s: object, label: str) -> int:
    if isinstance(s, int) and isinstance(s, bool) is False:
        return s
    require(isinstance(s, str), f"{label} must be an integer string")
    require(INT_RE.fullmatch(s) is not None, f"{label} invalid integer: {s!r}")
    return int(s)


def _reject_json_float(tok: str) -> None:
    raise RuntimeError(f"VERIFICATION FAILED: floating-point token in JSON: {tok!r}")


def _reject_dup_keys(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for k, v in pairs:
        require(k not in out, f"duplicate JSON key: {k!r}")
        out[k] = v
    return out


def q_to_arb(q: Fraction) -> arb:
    """Rigorous Arb ball enclosing exact rational q at current ctx.prec."""
    return arb(fmpq(q.numerator, q.denominator))


def interval_arb(lo: Fraction, hi: Fraction) -> arb:
    """Rigorous Arb ball enclosing the closed interval [lo, hi]."""
    require(lo <= hi, f"empty interval [{lo}, {hi}]")
    if lo == hi:
        return q_to_arb(lo)
    mc = (lo + hi) * HALF_Q
    rc = (hi - lo) * HALF_Q
    return q_to_arb(mc) + q_to_arb(rc) * UNIT


def fmt_ns(ns: int) -> str:
    ms = ns // 1000000
    return f"{ms // 1000}.{ms % 1000:03d}s"


def fmt_arb_short(x: arb) -> str:
    return x.str(6)


def abs_upper_gt(a: arb, b: arb) -> bool:
    """Heuristic (non-soundness) comparison of two nonnegative balls for axis choice."""
    if (a > b) is True:
        return True
    return False


def ball_mag(x: arb) -> arb:
    """Rigorous nonnegative ball enclosing max |z| for z in x (via abs_upper)."""
    return x.abs_upper()


# ============================================================================
# Stage 1: Exact symbolic identity verification (fmpq_mpoly_ctx)
# ============================================================================

def verify_symbolic_identities() -> None:
    """Verify all exact algebraic/differential identities used by the proof."""
    # 1a. Transverse Casimir in (t, b) from Dolan-Osborn (d = 3, 2*eps = 1).
    # z = (1 + t + w)/2, zb = (1 + t - w)/2, b = w^2.
    # d_z = d_t + d_w, d_zb = d_t - d_w.
    # For a symmetric function g(t, b) = sum_k g_k(t) w^{2k}, verify the exact
    # operator coefficients of D^{(0,0)} in (t, w) and the action on g_k(t) w^{2k}.
    R1 = fmpq_mpoly_ctx.get(["t", "w", "k", "d"], "degrevlex")
    t, w, k, d = R1.gens()
    one = R1.constant(1)
    half = R1.constant(fmpq(1, 2))
    qtr = R1.constant(fmpq(1, 4))
    z = (one + t + w) * half
    zb = (one + t - w) * half
    # D_z^{(0,0)} = z^2(1-z)(d_t + d_w)^2 - z^2(d_t + d_w)
    # D_zb^{(0,0)} = zb^2(1-zb)(d_t - d_w)^2 - zb^2(d_t - d_w)
    # Cross = (z*zb / w) * ((1-z)(d_t + d_w) - (1-zb)(d_t - d_w))
    #       = (z*zb / w) * (-w d_t + (2 - z - zb) d_w)
    #       = -z*zb d_t + z*zb*(1 - t) * (1/w) d_w.
    az = z * z * (one - z)
    azb = zb * zb * (one - zb)
    # Check cross-term numerator identity:
    require(
        (one - z) - (one - zb) == -w and (one - z) + (one - zb) == one - t,
        "Casimir cross-term simplification failed",
    )
    require(z - zb == w, "z - zb != w")
    c_tt = az + azb
    c_tw = 2 * (az - azb)
    c_ww = az + azb
    c_t = -(z * z + zb * zb) - z * zb
    # Coefficient of (1/w) d_w:
    c_winv_w = -w * (z * z - zb * zb) + z * zb * (one - t)

    b = w * w
    P0 = qtr * (one + t - t * t - t * t * t)
    P2 = R1.constant(fmpq(-1, 4)) + R1.constant(fmpq(-3, 4)) * t
    Q1 = half - t + R1.constant(fmpq(-3, 2)) * t * t
    Q3 = R1.constant(fmpq(-1, 2))
    R0 = R1.constant(fmpq(-3, 4)) * (one + 2 * t + t * t)
    R2 = R1.constant(fmpq(-1, 4))
    S2 = R1.constant(fmpq(-5, 4)) + R1.constant(fmpq(-3, 4)) * t

    require(c_tt == P0 + P2 * b, "Casimir c_tt mismatch")
    require(c_ww == P0 + P2 * b, "Casimir c_ww mismatch")
    require(c_tw == w * (Q1 + Q3 * b), "Casimir c_tw mismatch")
    require(c_t == R0 + R2 * b, "Casimir c_t mismatch")
    require(c_winv_w == P0 + S2 * b, "Casimir c_winv_w mismatch")
    # Action on g_j(t) w^{2j}:
    #   d_w^2(w^{2j}) = 2j(2j-1) w^{2j-2}, (1/w) d_w(w^{2j}) = 2j w^{2j-2},
    #   sum = 4 j^2 w^{2j-2}; for j = k+1 this gives 4(k+1)^2 P0 g_{k+1}.
    require(2 * (k + 1) * (2 * (k + 1) - 1) + 2 * (k + 1) == 4 * (k + 1) * (k + 1),
            "Casimir 4(k+1)^2 identity failed")
    #   For j = k-1, coeff of g_{k-1}' at w^{2k} is 2(k-1)*Q3 + R2 = -(k-1) - 1/4.
    require(2 * (k - 1) * Q3 + R2 == -(k - 1) - qtr,
            "Casimir g_{k-1}' coeff mismatch")

    # 1b. Conjugated potentials for D^{(d,d)} and v^{d/2} D^{(-d,d)} v^{-d/2}.
    # For (D12, D34) = (d, d): a = -d/2, b_p = d/2, a+b_p = 0, -a*b_p = d^2/4.
    require(qtr * d * d * (z + zb) == qtr * d * d * (one + t),
            "D^{(d,d)} potential mismatch")
    # For (D12, D34) = (-d, d): a = b_p = d/2. On (1-z)^{-d/2} h(z):
    #   (1-z)^{d/2} [z^2(1-z) d_z^2 - (d+1) z^2 d_z - (d^2/4) z] (1-z)^{-d/2} h
    #   = z^2(1-z) h'' - z^2 h' - (d^2/4) (z/(1-z)) h.
    # Verify exact polynomial identity for (1-z) * [coeff of h', coeff of h]:
    h1_diff = z * z * d - d * z * z
    h0_num = (
        z * z * (d * half) * (d * half + one)
        - (d + one) * z * z * (d * half)
        - qtr * d * d * z * (one - z)
    )
    require(h1_diff == 0, "D_tilde first-derivative cancellation failed")
    require(h0_num == -qtr * d * d * z, "D_tilde 1D potential failed")
    # Cross term (z*zb/(z-zb))[(1-z) d_z - (1-zb) d_zb] commutes with v^{-d/2}:
    # (1-z)^{d/2} (1-z) d_z [(1-z)^{-d/2} h] = (1-z) h_z + (d/2) h, and the
    # +(d/2) h shifts from z and zb cancel identically: (d/2) - (d/2) = 0.
    require(d * half - d * half == 0, "D_tilde cross-term cancellation failed")
    # Sum over z and zb: -(d^2/4) * (z/(1-z) + zb/(1-zb))
    #                  = -(d^2/2) * (1 - t^2 + b) / ((1-t)^2 - b).
    lhs_pot = (z * (one - zb) + zb * (one - z)) * ((one - t) * (one - t) - b)
    rhs_pot = 2 * (one - t * t + b) * (one - z) * (one - zb)
    require(lhs_pot == rhs_pot, "D_tilde (t, b) potential mismatch")
    require(4 * (one - z) * (one - zb) == (one - t) * (one - t) - b,
            "4v = (1-t)^2 - b mismatch")

    # 1c. Derive HOR (2.13a),(2.16) at eps = 1/2, S = 0, P = -s/2 directly from
    # Dolan-Osborn Delta_2 (2.5) and Delta_4 (2.6) on F(t, w) = f(t) + w^2 g(t) + O(w^4),
    # with z = t + w, zb = t - w, d_z = (d_t + d_w)/2, d_zb = (d_t - d_w)/2.
    # Represent a differential expression in f as a 5-tuple of polynomials in
    # (t, P, c2, c4) over a denominator t^a (1-t)^b, i.e. sum_{j=0}^4 c_j f^{(j)}.
    R2c = fmpq_mpoly_ctx.get(["t", "P", "c2", "c4"], "degrevlex")
    tt, PP, c2v, c4v = R2c.gens()
    o2 = R2c.constant(1)
    h2 = R2c.constant(fmpq(1, 2))
    z2 = R2c.constant(0)
    omt = o2 - tt

    def jet_add(A, B):
        ca, aa, ba = A
        cb, ab, bb = B
        am = max(aa, ab)
        bm = max(ba, bb)
        fa = (tt ** (am - aa)) * (omt ** (bm - ba))
        fb = (tt ** (am - ab)) * (omt ** (bm - bb))
        return ([ca[i] * fa + cb[i] * fb for i in range(5)], am, bm)

    def jet_mul(A, poly, da=0, db=0):
        ca, aa, ba = A
        return ([c * poly for c in ca], aa + da, ba + db)

    def jet_diff(A):
        ca, aa, ba = A
        require(ca[4] == 0, "jet_diff overflow past f^{(4)}")
        out = [z2] * 5
        for i in range(4):
            ci = ca[i]
            if ci == 0:
                continue
            # d/dt [ci * f^{(i)} / (t^aa (1-t)^ba)]
            dc = ci.derivative(0) * tt * omt - aa * ci * omt + ba * ci * tt
            out[i] = out[i] + dc
            out[i + 1] = out[i + 1] + ci * tt * omt
        return (out, aa + 1, ba + 1)

    # Compute D_z - D_zb on u(t) + w^2 v(t) + w^4 h(t) to order w^1:
    # Let phi(z) = z^2(1-z), psi(z) = -z^2, chi(z) = -(P/2) z.
    # For z = t + w, zb = t - w:
    #   phi(t+w) = phi0 + phi1 w + O(w^2), with phi0 = t^2(1-t), phi1 = 2t - 3t^2.
    #   psi(t+w) = psi0 + psi1 w + O(w^2), with psi0 = -t^2, psi1 = -2t.
    #   chi(t+w) = chi0 + chi1 w,          with chi0 = -(P/2)t, chi1 = -P/2.
    #   (d_t +/- d_w)^2 / 4 = (d_t^2 + d_w^2)/4 +/- (d_t d_w)/2.
    #   For F = u + w^2 v + O(w^4):
    #     (d_t^2 + d_w^2) F = (u'' + 2v) + O(w^2)
    #     (d_t d_w) F       = 2 w v' + O(w^3)
    #     d_t F             = u' + O(w^2),  d_w F = 2 w v + O(w^3).
    #   Hence [w^1] (D_z - D_zb) F =
    #     2 * [ phi1 * (u'' + 2v)/4 + phi0 * v' + psi1 * u'/2 + psi0 * v + chi1 * u ]
    #     = (phi1/2) u'' + psi1 u' + 2 chi1 u + 2 phi0 v' + (phi1 + 2 psi0) v.
    # Define the (t, w) Taylor coefficients of phi, psi, chi at w = 0:
    phi0 = tt * tt * omt
    phi1 = 2 * tt - 3 * tt * tt
    psi0 = -tt * tt
    psi1 = -2 * tt
    chi1 = -h2 * PP

    # From Delta_2 F|_{w=0} = c2 f (HOR eq. 2.10, eps=1/2, S=0, 2ab=P):
    #   [w^0](D_z + D_zb) F = 2 * [phi0*(f'' + 2g)/4 + psi0*f'/2 + chi0*f]
    #   [w^0] Cross F = (t^2/(2w)) * [ (1-t-w)(f'+2wg)/2 - (1-t+w)(f'-2wg)/2 ]
    #                 = (t^2/4) * [ -2 f' + 4(1-t) g ] = -(t^2/2) f' + t^2(1-t) g.
    #   Total = (1/2) t^2(1-t) f'' - (3/2) t^2 f' - P t f + 2 t^2(1-t) g = c2 f.
    #   So g = [c2 f + P t f + (3/2) t^2 f' - (1/2) t^2(1-t) f''] / (2 t^2 (1-t)).
    f_jet = ([o2, z2, z2, z2, z2], 0, 0)
    fp_jet = ([z2, o2, z2, z2, z2], 0, 0)
    fpp_jet = ([z2, z2, o2, z2, z2], 0, 0)
    g_jet = (
        [h2 * (c2v + PP * tt), R2c.constant(fmpq(3, 4)) * tt * tt,
         R2c.constant(fmpq(-1, 4)) * phi0, z2, z2],
        2, 1,
    )
    gp_jet = jet_diff(g_jet)

    def dm_w1(u, up, upp, v, vp):
        res = jet_mul(upp, h2 * phi1)
        res = jet_add(res, jet_mul(up, psi1))
        res = jet_add(res, jet_mul(u, 2 * chi1))
        res = jet_add(res, jet_mul(vp, 2 * phi0))
        res = jet_add(res, jet_mul(v, phi1 + 2 * psi0))
        return res

    # A1 = [w^1] (D_z - D_zb) F; then (2w / (t^2 - w^2)) * (w A1 + O(w^3)) = w^2 * (2 A1 / t^2) + O(w^4).
    A1 = dm_w1(f_jet, fp_jet, fpp_jet, g_jet, gp_jet)
    B2 = jet_mul(A1, R2c.constant(2), da=2, db=0)
    B2p = jet_diff(B2)
    zero_jet = ([z2] * 5, 0, 0)
    # Apply (D_z - D_zb) to 0 + w^2 B2 + O(w^4), take [w^1], multiply by t^2 / 2:
    C1 = dm_w1(zero_jet, zero_jet, zero_jet, B2, B2p)
    d4_minus_c4 = jet_add(jet_mul(C1, h2 * tt * tt), jet_mul(f_jet, -c4v))

    # HOR (2.13a),(2.16) at S = 0, eps = 1/2:
    p3 = 6 * tt
    p2 = (2 * PP + R2c.constant(fmpq(27, 4))) * tt * tt + 2 * (c2v - PP) * tt - 2 * c2v
    p1 = (
        (2 * PP + R2c.constant(fmpq(3, 4))) * tt ** 3
        + (-2 * PP + 4 * c2v) * tt
        - 4 * c2v
    )
    p0 = (
        -h2 * PP * tt ** 3
        + (h2 * c2v - PP) * tt * tt
        + (c4v - 4 * c2v + 2 * PP) * tt
        - c4v + 4 * c2v
    )
    zm1 = tt - o2
    hor_coeffs = [
        p0,
        p1 * tt,
        zm1 * p2 * tt * tt,
        zm1 * zm1 * p3 * tt ** 3,
        zm1 ** 3 * tt ** 4,
    ]
    # Check exact identity: (1 - t) * d4_minus_c4 == D_t^{(4,3)}.
    # At f^{(4)}: g has -1/4 f'', A1 has 2 phi0 g' ~ -1/2 t^2(1-t) f''',
    # B2 ~ -(1-t) f''', C1 has 2 phi0 B2' ~ -2 t^2(1-t)^2 f'''',
    # (t^2/2) C1 ~ -t^4(1-t)^2 f'''' = t^4(t-1)^3 / (1-t) f''''.
    dc_num, da, db = d4_minus_c4
    for i in range(5):
        lhs = dc_num[i] * omt
        rhs = hor_coeffs[i] * (tt ** da) * (omt ** db)
        require(lhs == rhs, f"HOR (2.16) mismatch vs Delta_2/Delta_4 at f^({i})")

    # 1d. HOR (2.13a) -> Volterra operator identity in r (z = 4r / (1 + r)^2).
    # Represent r^x * num / ((1 - r)^a (1 + r)^b).
    R3 = fmpq_mpoly_ctx.get(["r", "x", "D", "l", "s"], "degrevlex")
    r, x, D, l, s = R3.gens()
    o3 = R3.constant(1)
    h3 = R3.constant(fmpq(1, 2))
    omr = o3 - r
    opr = o3 + r
    c2_3 = (D * (D - 3) + l * (l + 1)) * h3
    c4_3 = l * (l + 1) * (D - 1) * (D - 2)
    P3 = -h3 * s

    def rf_add(A, B):
        na, aa, ba = A
        nb, ab, bb = B
        am = max(aa, ab)
        bm = max(ba, bb)
        return (
            na * (omr ** (am - aa)) * (opr ** (bm - ba))
            + nb * (omr ** (am - ab)) * (opr ** (bm - bb)),
            am,
            bm,
        )

    def rf_mul(A, B):
        return (A[0] * B[0], A[1] + B[1], A[2] + B[2])

    def rf_theta_z(A):
        # z d_z = ((1 + r)/(1 - r)) * r d_r acting on r^x * num / ((1-r)^a (1+r)^b).
        num, aa, ba = A
        dnum = (
            (x * num + r * num.derivative(0)) * omr * opr
            + aa * r * num * opr
            - ba * r * num * omr
        )
        return (dnum, aa + 2, ba)

    def rf_sub_const(A, c_int):
        return rf_add(rf_theta_z(A), (-c_int * A[0], A[1], A[2]))

    # f0 = r^x / (1 - r^2)
    f0 = (o3, 1, 1)
    th1 = rf_theta_z(f0)             # z f'
    th2 = rf_sub_const(th1, 1)       # z^2 f'' = theta(theta - 1) f
    th3 = rf_sub_const(th2, 2)       # z^3 f'''
    th4 = rf_sub_const(th3, 3)       # z^4 f''''

    zr = (4 * r, 0, 2)
    zm1r = (-omr * omr, 0, 2)

    def eval_poly_z(coeffs):
        acc = (R3.constant(0), 0, 0)
        zp = (o3, 0, 0)
        for c in coeffs:
            if c != 0:
                acc = rf_add(acc, (c * zp[0], zp[1], zp[2]))
            zp = rf_mul(zp, zr)
        return acc

    p3r = eval_poly_z([R3.constant(0), R3.constant(6)])
    p2r = eval_poly_z([-2 * c2_3, 2 * (c2_3 - P3), 2 * P3 + R3.constant(fmpq(27, 4))])
    p1r = eval_poly_z([-4 * c2_3, -2 * P3 + 4 * c2_3, R3.constant(0),
                       2 * P3 + R3.constant(fmpq(3, 4))])
    p0r = eval_poly_z([-c4_3 + 4 * c2_3, c4_3 - 4 * c2_3 + 2 * P3,
                       h3 * c2_3 - P3, -h3 * P3])

    zm1_2 = rf_mul(zm1r, zm1r)
    zm1_3 = rf_mul(zm1_2, zm1r)
    Df = rf_mul(zm1_3, th4)
    Df = rf_add(Df, rf_mul(rf_mul(zm1_2, p3r), th3))
    Df = rf_add(Df, rf_mul(rf_mul(zm1r, p2r), th2))
    Df = rf_add(Df, rf_mul(p1r, th1))
    Df = rf_add(Df, rf_mul(p0r, f0))

    # Volterra generating factor for u_n = (-1)^n v_n:
    # V(r) = A(x) - A(x+1) r^2 + 4 s (x-1)^2 r - 8 s (x-1) r^2 (x(1+r) - r) / (1+r)^2.
    def A_poly(xx):
        return (xx - D) * (xx + D - 3) * (xx - l - 2) * (xx + l - 1)

    V_num = (
        (A_poly(x) - A_poly(x + 1) * r * r + 4 * s * (x - 1) * (x - 1) * r) * opr * opr
        - 8 * s * (x - 1) * r * r * (x * opr - r)
    )
    # Claim: D_z^{(4,3)}(r^x / (1 - r^2)) = -r^x * V(r) / (1 + r)^4
    #      = -r^x * V_num / (1 + r)^6  (all powers of (1 - r) cancel).
    dn, da3, db3 = Df
    lhs_v = dn * (opr ** 6)
    rhs_v = (-V_num) * (omr ** da3) * (opr ** db3)
    require(lhs_v == rhs_v, "HOR-to-Volterra operator identity failed")

    # 1e. Cleared l = 0, n = 2 base-case identity:
    # A(D+1) + 4 s D [D (2s/D) + 2(D-1)] == 2 D (D + 2s - 1)^2,
    # and A(D+2) == 2 (2D - 1) D (D + 1) at l = 0.
    A1_l0 = 1 * (2 * D - 2) * (D - 1) * D
    A2_l0 = 2 * (2 * D - 1) * D * (D + 1)
    rhs_n2 = A1_l0 + 4 * s * D * (2 * s + 2 * (D - 1))
    require(rhs_n2 == 2 * D * (D + 2 * s - 1) ** 2, "l=0 n=2 cleared identity failed")
    require(A2_l0 == 2 * D * (2 * D - 1) * (D + 1), "l=0 A(D+2) identity failed")

    # 1f. Uniform Volterra polynomial tail-bound induction polynomials.
    Rm = fmpq_mpoly_ctx.get(["m"], "degrevlex")
    (mm,) = Rm.gens()
    # p = 3, s <= 5/4 (4s <= 5), n = m + 2 >= 2:
    # sum_{k=0}^{n-2} (k+1)^3 = (n(n-1)/2)^2.
    n3 = mm + 2
    sum_c3 = (n3 * (n3 - 1)) ** 2 * Rm.constant(fmpq(1, 4))
    poly_p3 = (
        n3 * (n3 - 1) * (n3 + 1) ** 3
        - (n3 - 1) ** 5
        - 5 * (n3 ** 3 + 2 * sum_c3)
    )
    exp_p3 = (
        Rm.constant(fmpq(9, 2)) * mm ** 4
        + 26 * mm ** 3
        + Rm.constant(fmpq(107, 2)) * mm ** 2
        + 40 * mm
        + 3
    )
    require(poly_p3 == exp_p3, "p=3 induction polynomial mismatch")
    for c in poly_p3.coeffs():
        require(c > 0, "p=3 induction polynomial has nonpositive coefficient")

    # p = 4, l = 0, D in [1/2, 1], s <= 3/2 (4s <= 6), n = m + 3 >= 3:
    # sum_{k=0}^{n-2} (k+1)^4 = sum_{j=1}^{n-1} j^4 = (n-1) n (2n-1) (3(n-1)^2 + 3(n-1) - 1) / 30.
    n4 = mm + 3
    K4 = n4 - 1
    sum_c4 = K4 * (K4 + 1) * (2 * K4 + 1) * (3 * K4 * K4 + 3 * K4 - 1) * Rm.constant(fmpq(1, 30))
    # Verify Faulhaber telescoping identity for sum_c4:
    K4p = K4 + 1
    sum_c4_p = K4p * (K4p + 1) * (2 * K4p + 1) * (3 * K4p * K4p + 3 * K4p - 1) * Rm.constant(fmpq(1, 30))
    require(sum_c4_p - sum_c4 == K4p ** 4, "Faulhaber j^4 telescoping failed")
    poly_p4 = (
        n4 * (n4 - 2) * (n4 + 1) ** 4
        - (n4 - 2) * (n4 - 1) ** 5
        - 6 * (n4 ** 4 + 2 * sum_c4)
    )
    exp_p4 = (
        Rm.constant(fmpq(33, 5)) * mm ** 5
        + 77 * mm ** 4
        + 348 * mm ** 3
        + 724 * mm ** 2
        + Rm.constant(fmpq(3002, 5)) * mm
        + 46
    )
    require(poly_p4 == exp_p4, "p=4 induction polynomial mismatch")
    for c in poly_p4.coeffs():
        require(c > 0, "p=4 induction polynomial has nonpositive coefficient")

    # 1g. Quadratic Bernstein (blossom) identity on [r0, r1] and 2D Schur-complement identity.
    Rb = fmpq_mpoly_ctx.get(["A", "B", "C", "r0", "r1", "y"], "degrevlex")
    Av, Bv, Cv, r0v, r1v, yv = Rb.gens()
    ob = Rb.constant(1)
    rv_b = (ob - yv) * r0v + yv * r1v
    b0v = Av + 2 * Bv * r0v + Cv * r0v * r0v
    b1v = Av + Bv * (r0v + r1v) + Cv * r0v * r1v
    b2v = Av + 2 * Bv * r1v + Cv * r1v * r1v
    require(
        Av + 2 * Bv * rv_b + Cv * rv_b * rv_b
        == (ob - yv) ** 2 * b0v + 2 * yv * (ob - yv) * b1v + yv ** 2 * b2v,
        "quadratic blossom identity failed",
    )
    require(
        b0v * b2v - b1v * b1v == (r1v - r0v) ** 2 * (Av * Cv - Bv * Bv),
        "quadratic blossom determinant identity failed",
    )
    # Exact affine-shift Taylor identities (shift parameter yv) for b0, b1, b2 derivatives.
    t0v = r0v + yv
    t1v = r1v + yv
    require(
        (Av + 2 * Bv * t0v + Cv * t0v * t0v) - b0v
        == 2 * (Bv + r0v * Cv) * yv + Cv * yv * yv,
        "quadratic blossom b0 shift identity failed",
    )
    require(
        (Av + Bv * (t0v + t1v) + Cv * t0v * t1v) - b1v
        == (2 * Bv + (r0v + r1v) * Cv) * yv + Cv * yv * yv,
        "quadratic blossom b1 shift identity failed",
    )
    require(
        (Av + 2 * Bv * t1v + Cv * t1v * t1v) - b2v
        == 2 * (Bv + r1v * Cv) * yv + Cv * yv * yv,
        "quadratic blossom b2 shift identity failed",
    )
    Rs = fmpq_mpoly_ctx.get(["fo", "fu", "a", "b", "c", "do", "du"], "degrevlex")
    fov, fuv, av, bv, cv, dov, duv = Rs.gens()
    lhs_sc = 2 * cv * (fov * dov + fuv * duv) + cv * (av * dov * dov + 2 * bv * dov * duv + cv * duv * duv)
    rhs_sc = (
        (cv * duv + fuv + bv * dov) ** 2
        - fuv * fuv
        + 2 * (cv * fov - bv * fuv) * dov
        + (av * cv - bv * bv) * dov * dov
    )
    require(lhs_sc == rhs_sc, "2D Schur-complement identity failed")

    # 1h. OPE-bound affine identities (for sc_sse_lo and sc_sse_hi).
    Ro = fmpq_mpoly_ctx.get(["Id", "E", "p", "P"], "degrevlex")
    Idv, Ev, po, Po = Ro.gens()
    require(
        Po * (Idv + po * Ev) == (Po - po) * Idv + po * (Idv + Po * Ev),
        "OPE lower-bound convex-combination identity failed",
    )
    require(
        Idv + po * Ev == (Idv + Po * Ev) + (po - Po) * Ev,
        "OPE upper-bound affine identity failed",
    )


# ============================================================================
# Stage 2: Exact rational coverage & precondition verification
# ============================================================================

SC_MODES = ("sc_eeee", "sc_ssss", "sc_sse_lo", "sc_sse_hi")
SC_OPE_MODES = ("sc_sse_lo", "sc_sse_hi")
MIXED_MODES = ("mixed_perm", "mixed_noperm", "mixed_r", "mixed_inv_r")
ALL_MODES = SC_MODES + MIXED_MODES


def _parse_tile(td: object, idx: int, gep: Fraction) -> dict:
    """Validate and parse a single tile dictionary with all soundness preconditions."""
    require(isinstance(td, dict), f"tile {idx} not a dict")
    tid = td.get("id")
    require(isinstance(tid, str) and len(tid) > 0, f"tile {idx} missing id")
    mode = td.get("mode")
    require(mode in ALL_MODES, f"tile {tid} unknown mode {mode!r}")
    if mode in ("mixed_r", "mixed_inv_r"):
        exp_keys = {"id", "mode", "L", "X0", "box", "r_box", "y"}
    elif mode in SC_OPE_MODES:
        exp_keys = {"id", "mode", "L", "X0", "box", "bound", "y"}
    else:
        exp_keys = {"id", "mode", "L", "X0", "box", "y"}
    tkeys = set(td.keys())
    if mode == "mixed_r":
        require(tkeys == exp_keys or tkeys == (exp_keys | {"r_slope"}),
                f"tile {tid} unexpected keys: {sorted(td.keys())}")
    else:
        require(tkeys == exp_keys,
                f"tile {tid} unexpected keys: {sorted(td.keys())}")
    L = parse_int_str(td.get("L"), f"{tid}.L")
    X0 = parse_int_str(td.get("X0"), f"{tid}.X0")
    require(L >= 3 and L % 2 == 1, f"{tid}: L must be odd >= 3, got {L}")
    require(X0 >= 6, f"{tid}: X0 must be >= 6, got {X0}")
    nmax = (L + 1) // 2
    n_odd = nmax * (nmax + 1) // 2
    n_even = nmax * (nmax + 1) // 2
    y_raw = td.get("y")
    require(isinstance(y_raw, list), f"{tid}.y must be a list")
    exp_len = n_odd if mode in SC_MODES else (4 * n_odd + n_even)
    require(len(y_raw) == exp_len, f"{tid}.y length {len(y_raw)} != {exp_len}")
    y_ints = [parse_int_str(v, f"{tid}.y[{j}]") for j, v in enumerate(y_raw)]
    require(any(v != 0 for v in y_ints), f"{tid}.y is identically zero")

    bx = td.get("box")
    require(isinstance(bx, list), f"{tid}.box must be a list")
    if mode == "sc_eeee":
        require(len(bx) == 2, f"{tid}.box must have length 2")
        e1 = parse_rat(bx[0], f"{tid}.box[0]")
        e2 = parse_rat(bx[1], f"{tid}.box[1]")
        require(HALF_Q <= e1 <= e2 < gep, f"{tid}: invalid sc_eeee interval [{e1}, {e2}]")
        box_q: tuple[Fraction, ...] = (e1, e2)
    elif mode == "sc_ssss":
        require(len(bx) == 4, f"{tid}.box must have length 4")
        s1, s2, e1, e2 = (parse_rat(bx[j], f"{tid}.box[{j}]") for j in range(4))
        require(HALF_Q <= s1 <= s2, f"{tid}: invalid Ds [{s1}, {s2}]")
        require(HALF_Q <= e1 <= e2 <= gep, f"{tid}: invalid De [{e1}, {e2}]")
        if e2 == gep:
            require(e1 > HALF_Q, f"{tid}: gap tile requires e1 > 1/2")
        box_q = (s1, s2, e1, e2)
    elif mode in SC_OPE_MODES:
        require(len(bx) == 4, f"{tid}.box must have length 4")
        s1, s2, e1, e2 = (parse_rat(bx[j], f"{tid}.box[{j}]") for j in range(4))
        require(HALF_Q <= s1 <= s2, f"{tid}: invalid Ds [{s1}, {s2}]")
        require(ONE_Q <= e1 <= e2 < gep,
                f"{tid}: sc OPE tile requires 1 <= e1 <= e2 < 3, got [{e1}, {e2}]")
        box_q = (s1, s2, e1, e2)
    else:
        require(len(bx) == 4, f"{tid}.box must have length 4")
        s1, s2, e1, e2 = (parse_rat(bx[j], f"{tid}.box[{j}]") for j in range(4))
        require(HALF_Q < s1 <= s2 <= ONE_Q,
                f"{tid}: mixed tile requires 1/2 < s1 <= s2 <= 1, got [{s1}, {s2}]")
        require(ONE_Q <= e1 <= e2 < gep,
                f"{tid}: mixed tile requires 1 <= e1 <= e2 < 3, got [{e1}, {e2}]")
        require(s2 < e1, f"{tid}: mixed tile requires delta != 0 (s2 < e1)")
        d2_max = (e2 - s1) * (e2 - s1)
        require(d2_max <= Fraction(5, 4),
                f"{tid}: mixed tile requires delta^2 <= 5/4, got {d2_max}")
        box_q = (s1, s2, e1, e2)
    r_box_q: tuple[Fraction, Fraction] | None = None
    r_slope_q: tuple[Fraction, Fraction] | None = None
    if mode in ("mixed_r", "mixed_inv_r"):
        rb = td.get("r_box")
        require(isinstance(rb, list) and len(rb) == 2, f"{tid}.r_box must have length 2")
        r0 = parse_rat(rb[0], f"{tid}.r_box[0]")
        r1 = parse_rat(rb[1], f"{tid}.r_box[1]")
        require(r0 <= r1, f"{tid}: invalid r_box [{r0}, {r1}]")
        r_box_q = (r0, r1)
        if mode == "mixed_r":
            if "r_slope" in td:
                rs = td["r_slope"]
                require(isinstance(rs, list) and len(rs) == 2, f"{tid}.r_slope must have length 2")
                cs = parse_rat(rs[0], f"{tid}.r_slope[0]")
                ce = parse_rat(rs[1], f"{tid}.r_slope[1]")
                r_slope_q = (cs, ce)
            else:
                r_slope_q = (ZERO_Q, ZERO_Q)
    bound_q: Fraction | None = None
    if mode in SC_OPE_MODES:
        bound_q = parse_rat(td.get("bound"), f"{tid}.bound")
        require(bound_q > ZERO_Q, f"{tid}: bound must be > 0, got {bound_q}")
    return {
        "id": tid, "mode": mode, "L": L, "X0": X0,
        "box": box_q, "r_box": r_box_q, "r_slope": r_slope_q,
        "bound": bound_q, "y": y_ints,
    }


def _intervals_cover(ivs: list[tuple[Fraction, Fraction]], lo: Fraction, hi: Fraction) -> bool:
    """Return True iff the union of closed intervals ivs covers [lo, hi]."""
    if lo > hi:
        return True
    cur = lo
    started = False
    for a, b in sorted(ivs):
        if b < lo:
            continue
        if a > cur:
            return False
        started = True
        if b > cur:
            cur = b
        if cur >= hi:
            return True
    return started and cur >= hi


AffFn = tuple[Fraction, Fraction, Fraction]


def _aff_le(f: AffFn, g: AffFn, x0: Fraction, x1: Fraction, y0: Fraction, y1: Fraction) -> bool:
    """Return True iff f(x, y) <= g(x, y) for all (x, y) in [x0, x1] x [y0, y1].

    Each affine function (c0, cs, ce) represents c0 + cs * x + ce * y; by
    convexity/bilinearity on a closed rectangle, g - f >= 0 holds iff it holds
    at all four corners.
    """
    require(x0 <= x1 and y0 <= y1, f"invalid cell [{x0}, {x1}] x [{y0}, {y1}]")
    d0 = g[0] - f[0]
    ds = g[1] - f[1]
    de = g[2] - f[2]
    return (
        d0 + ds * x0 + de * y0 >= ZERO_Q
        and d0 + ds * x0 + de * y1 >= ZERO_Q
        and d0 + ds * x1 + de * y0 >= ZERO_Q
        and d0 + ds * x1 + de * y1 >= ZERO_Q
    )


def _aff_corners(
    f: AffFn, x0: Fraction, x1: Fraction, y0: Fraction, y1: Fraction,
) -> tuple[Fraction, Fraction, Fraction, Fraction]:
    """Return the four corner values of c0 + cs * x + ce * y on [x0, x1] x [y0, y1]."""
    require(x0 <= x1 and y0 <= y1, f"invalid cell [{x0}, {x1}] x [{y0}, {y1}]")
    c0, cs, ce = f
    return (
        c0 + cs * x0 + ce * y0,
        c0 + cs * x0 + ce * y1,
        c0 + cs * x1 + ce * y0,
        c0 + cs * x1 + ce * y1,
    )


def _projective_r_enclosure(
    r_ivs: list[tuple[Fraction, Fraction]],
    u_ivs: list[tuple[Fraction, Fraction]],
    aff_ivs: list[tuple[AffFn, AffFn]] | tuple[()] = (),
    cell: tuple[Fraction, Fraction, Fraction, Fraction] | None = None,
) -> list[tuple[Fraction, Fraction]] | None:
    """Return a sound open-interval enclosure of R \\ U(x, y) on cell, or None if unbounded.

    Here U(x, y) is the union of closed intervals [r0, r1] in r_ivs, the
    reciprocal sets {r in R \\ {0} : 1/r in [u0, u1]} for [u0, u1] in u_ivs
    (u = 0 corresponds to r = infinity, not in R), and [L(x, y), U(x, y)] in
    aff_ivs. When aff_ivs is empty, returns the exact complement R \\ U as
    sorted disjoint nonempty open intervals. When aff_ivs is nonempty, uses
    exact 4-corner-checked reachability from neg_ray and from pos_ray on
    cell = [x0, x1] x [y0, y1] to return [] (all of R excluded at every point
    of cell) or [(r_lo, r_hi)] with R \\ U(x, y) subset (r_lo, r_hi) strictly
    for every (x, y) in cell.
    """
    neg_ray: Fraction | None = None
    pos_ray: Fraction | None = None
    fin = list(r_ivs)
    for a, b in r_ivs:
        require(a <= b, f"invalid r interval [{a}, {b}]")
    for u0, u1 in u_ivs:
        require(u0 <= u1, f"invalid inv_r interval [{u0}, {u1}]")
        if u0 < ZERO_Q and u1 >= ZERO_Q:
            end = ONE_Q / u0
            if neg_ray is None or end > neg_ray:
                neg_ray = end
        if u0 <= ZERO_Q and u1 > ZERO_Q:
            start = ONE_Q / u1
            if pos_ray is None or start < pos_ray:
                pos_ray = start
        if u1 < ZERO_Q or u0 > ZERO_Q:
            fin.append((ONE_Q / u1, ONE_Q / u0))
    if len(aff_ivs) > 0:
        require(cell is not None, "affine r intervals require a cell")
        x0, x1, y0, y1 = cell
        require(x0 <= x1 and y0 <= y1, f"invalid cell [{x0}, {x1}] x [{y0}, {y1}]")
        for lf, uf in aff_ivs:
            require(_aff_le(lf, uf, x0, x1, y0, y1), f"invalid affine r interval [{lf}, {uf}]")
    if neg_ray is None or pos_ray is None:
        return None
    require(neg_ray < ZERO_Q and pos_ray > ZERO_Q, "invalid projective ray endpoints")
    if len(aff_ivs) == 0:
        gaps: list[tuple[Fraction, Fraction]] = []
        cur_q = neg_ray
        for a, b in sorted(fin):
            if b <= cur_q:
                continue
            if a >= pos_ray:
                break
            if a > cur_q:
                gaps.append((cur_q, a))
            if b > cur_q:
                cur_q = b
            if cur_q >= pos_ray:
                return gaps
        if cur_q < pos_ray:
            gaps.append((cur_q, pos_ray))
        return gaps
    items: list[tuple[AffFn, AffFn]] = [
        ((a, ZERO_Q, ZERO_Q), (b, ZERO_Q, ZERO_Q)) for a, b in fin
    ]
    for lf, uf in aff_ivs:
        items.append((lf, uf))
    start_l: AffFn = (neg_ray, ZERO_Q, ZERO_Q)
    goal: AffFn = (pos_ray, ZERO_Q, ZERO_Q)
    left_fns: list[AffFn] = [start_l]
    frontier: list[AffFn] = [start_l]
    visited = [False] * len(items)
    while frontier:
        cur = frontier.pop()
        if _aff_le(goal, cur, x0, x1, y0, y1):
            return []
        for idx, (lf, uf) in enumerate(items):
            if visited[idx] is False and _aff_le(lf, cur, x0, x1, y0, y1):
                visited[idx] = True
                left_fns.append(uf)
                frontier.append(uf)
    right_fns: list[AffFn] = [goal]
    frontier_r: list[AffFn] = [goal]
    visited_r = [False] * len(items)
    while frontier_r:
        cur = frontier_r.pop()
        if _aff_le(cur, start_l, x0, x1, y0, y1):
            return []
        for idx, (lf, uf) in enumerate(items):
            if visited_r[idx] is False and _aff_le(cur, uf, x0, x1, y0, y1):
                visited_r[idx] = True
                right_fns.append(lf)
                frontier_r.append(lf)
    r_lo = max(min(_aff_corners(uf, x0, x1, y0, y1)) for uf in left_fns)
    r_hi = min(max(_aff_corners(lf, x0, x1, y0, y1)) for lf in right_fns)
    if r_lo >= r_hi:
        return []
    return [(r_lo, r_hi)]


def _projective_r_covers_all(
    r_ivs: list[tuple[Fraction, Fraction]],
    u_ivs: list[tuple[Fraction, Fraction]],
    aff_ivs: list[tuple[AffFn, AffFn]] | tuple[()] = (),
    cell: tuple[Fraction, Fraction, Fraction, Fraction] | None = None,
) -> bool:
    """Return True only when the excluded r-sets cover all of R on cell."""
    enc = _projective_r_enclosure(r_ivs, u_ivs, aff_ivs, cell)
    return enc is not None and len(enc) == 0


def _verify_ope_box(
    name: str,
    box: tuple[Fraction, Fraction, Fraction, Fraction],
    tgt: tuple[Fraction, Fraction, Fraction, Fraction, Fraction, Fraction],
    gap_intervals: list[tuple[Fraction, Fraction]],
    rects: list[tuple[Fraction, Fraction, Fraction, Fraction]],
    r_rects: list[tuple[Fraction, Fraction, Fraction, Fraction, bool, Fraction, Fraction, Fraction, Fraction]],
    ope_rects: list[tuple[Fraction, Fraction, Fraction, Fraction, str, Fraction]],
) -> dict:
    """Verify exact rational OPE coverage over every point of closed box [bs1, bs2] x [be1, be2].

    tgt = (r_lo, r_hi, p_lo, p_hi, q_lo, q_hi) with 0 < r_lo < r_hi, 0 < p_lo < p_hi, 0 < q_lo < q_hi.
    Proves that every (Ds, De) in box (with lambda_sse != 0 forced by gap_intervals covering [bs1, bs2])
    is either excluded or satisfies r in (r_lo, r_hi), lambda_sse^2 in (p_lo, p_hi),
    and lambda_eee^2 in (q_lo, q_hi) strictly.
    """
    bs1, bs2, be1, be2 = box
    r_lo_t, r_hi_t, p_lo_t, p_hi_t, q_lo_t, q_hi_t = tgt
    require(HALF_Q < bs1 < bs2 and ONE_Q <= be1 < be2 < Fraction(3, 1), f"{name}: invalid OPE box")
    require(ZERO_Q < r_lo_t < r_hi_t, f"{name}: invalid target r bounds")
    require(ZERO_Q < p_lo_t < p_hi_t, f"{name}: invalid target p_sse bounds")
    require(ZERO_Q < q_lo_t < q_hi_t, f"{name}: invalid target p_eee bounds")
    require(_intervals_cover(gap_intervals, bs1, bs2),
            f"{name}: gap tiles do not cover [{bs1}, {bs2}]")

    xs_set = {bs1, bs2}
    ys_set = {be1, be2}
    for a, b, c, d in rects:
        if b > bs1 and a < bs2 and d > be1 and c < be2:
            if bs1 < a < bs2:
                xs_set.add(a)
            if bs1 < b < bs2:
                xs_set.add(b)
            if be1 < c < be2:
                ys_set.add(c)
            if be1 < d < be2:
                ys_set.add(d)
    for a, b, c, d, _, _, _, _, _ in r_rects:
        if b > bs1 and a < bs2 and d > be1 and c < be2:
            if bs1 < a < bs2:
                xs_set.add(a)
            if bs1 < b < bs2:
                xs_set.add(b)
            if be1 < c < be2:
                ys_set.add(c)
            if be1 < d < be2:
                ys_set.add(d)
    for a, b, c, d, _, _ in ope_rects:
        if b > bs1 and a < bs2 and d > be1 and c < be2:
            if bs1 < a < bs2:
                xs_set.add(a)
            if bs1 < b < bs2:
                xs_set.add(b)
            if be1 < c < be2:
                ys_set.add(c)
            if be1 < d < be2:
                ys_set.add(d)
    xs = sorted(xs_set)
    ys = sorted(ys_set)

    n_tot = n_excl = n_r_excl = n_ope_excl = n_surv = 0
    for i in range(len(xs) - 1):
        x0, x1 = xs[i], xs[i + 1]
        for j in range(len(ys) - 1):
            y0, y1 = ys[j], ys[j + 1]
            n_tot += 1
            excl = False
            for a, b, c, d in rects:
                if a <= x0 and x1 <= b and c <= y0 and y1 <= d:
                    excl = True
                    break
            if excl:
                n_excl += 1
                continue
            r_ivs: list[tuple[Fraction, Fraction]] = []
            u_ivs: list[tuple[Fraction, Fraction]] = []
            aff_ivs: list[tuple[AffFn, AffFn]] = []
            for a, b, c, d, is_inv, r0, r1, cs, ce in r_rects:
                if a <= x0 and x1 <= b and c <= y0 and y1 <= d:
                    if is_inv:
                        u_ivs.append((r0, r1))
                    elif cs == ZERO_Q and ce == ZERO_Q:
                        r_ivs.append((r0, r1))
                    else:
                        off = cs * ((a + b) * HALF_Q) + ce * ((c + d) * HALF_Q)
                        aff_ivs.append(((r0 - off, cs, ce), (r1 - off, cs, ce)))
            enc = _projective_r_enclosure(r_ivs, u_ivs, aff_ivs, (x0, x1, y0, y1))
            require(enc is not None,
                    f"{name}: unbounded surviving r on cell [{x0}, {x1}] x [{y0}, {y1}]")
            if len(enc) == 0:
                n_r_excl += 1
                continue
            r_min = enc[0][0]
            r_max = enc[-1][1]
            require(r_min >= r_lo_t and r_max <= r_hi_t,
                    f"{name}: r gap on [{x0}, {x1}] x [{y0}, {y1}]: surviving {enc} outside ({r_lo_t}, {r_hi_t})")
            for ga, gb in enc:
                require(ZERO_Q < r_min <= ga < gb <= r_max,
                        f"{name}: invalid surviving r interval ({ga}, {gb})")
            p_lo: Fraction | None = None
            p_hi: Fraction | None = None
            for a, b, c, d, md, bd in ope_rects:
                if a <= x0 and x1 <= b and c <= y0 and y1 <= d:
                    if md == "sc_sse_lo":
                        if p_lo is None or bd > p_lo:
                            p_lo = bd
                    elif md == "sc_sse_hi":
                        if p_hi is None or bd < p_hi:
                            p_hi = bd
                    else:
                        raise RuntimeError(f"VERIFICATION FAILED: {name}: unexpected OPE mode {md!r}")
            if p_lo is not None and p_hi is not None and p_lo >= p_hi:
                n_ope_excl += 1
                continue
            require(p_lo is not None and p_lo >= p_lo_t,
                    f"{name}: p_sse_lo {p_lo} < {p_lo_t} on [{x0},{x1}]x[{y0},{y1}]")
            require(p_hi is not None and p_hi <= p_hi_t,
                    f"{name}: p_sse_hi {p_hi} > {p_hi_t} on [{x0},{x1}]x[{y0},{y1}]")
            q_lo = p_lo * r_min * r_min
            q_hi = p_hi * r_max * r_max
            require(q_lo >= q_lo_t,
                    f"{name}: p_eee_lo {q_lo} < {q_lo_t} on [{x0},{x1}]x[{y0},{y1}] r=({r_min},{r_max})")
            require(q_hi <= q_hi_t,
                    f"{name}: p_eee_hi {q_hi} > {q_hi_t} on [{x0},{x1}]x[{y0},{y1}] r=({r_min},{r_max})")
            n_surv += 1
    return {
        "name": name, "cells": n_tot, "excl": n_excl,
        "r_excl": n_r_excl, "ope_excl": n_ope_excl, "surv": n_surv,
    }


def _parse_dec12(s: str, label: str) -> Fraction:
    """Parse a nonnegative 12-decimal-place string into an exact Fraction."""
    require(isinstance(s, str) and DEC12_RE.fullmatch(s) is not None,
            f"{label} invalid 12-decimal string: {s!r}")
    ip, fp = s.split(".", 1)
    scale = 10 ** 12
    return Fraction(int(ip) * scale + int(fp), scale)


# Exact Theorem 1 localization open rectangle R_inner (Delta_sigma width 9/100000 < 1/10000)
# and target OPE boxes. Each entry of TARGET_OPE_BOXES is:
#   (name, (s1, s2, e1, e2), (r_lo, r_hi, p_lo, p_hi, q_lo, q_hi),
#    (r_lo_dec12, r_hi_dec12, lam_sse_lo_dec12, lam_sse_hi_dec12,
#     lam_eee_lo_dec12, lam_eee_hi_dec12)).
TARGET_INNER = (
    Fraction(51811, 100000), Fraction(2591, 5000),
    Fraction(28241, 20000), Fraction(28263, 20000),
)
TARGET_OPE_BOXES: tuple[
    tuple[
        str,
        tuple[Fraction, Fraction, Fraction, Fraction],
        tuple[Fraction, Fraction, Fraction, Fraction, Fraction, Fraction],
        tuple[str, str, str, str, str, str],
    ],
    ...,
] = (
    (
        "R_inner",
        TARGET_INNER,
        (Fraction(21833, 15000), Fraction(2186977, 1500000),
         Fraction(55301, 50000), Fraction(110677, 100000),
         Fraction(117218774318945643, 50000000000000000),
         Fraction(338593846673404777, 144000000000000000)),
        ("1.455533333333", "1.457984666667",
         "1.051674854696", "1.052031368354",
         "1.531135358607", "1.533409976965"),
    ),
)


def verify_coverage(cert: dict) -> dict:
    require(
        set(cert.keys()) == {
            "schema", "problem", "window_ds", "gap_eps_prime",
            "gap_sig_prime", "inner_box", "ope_bounds", "tiles",
        },
        f"unexpected certificate root keys: {sorted(cert.keys())}",
    )
    require(cert.get("schema") == "ising3d_mixed_ope_v2", "unexpected schema")
    require(cert.get("problem") == "PC-10886", "unexpected problem id")
    w_raw = cert.get("window_ds")
    require(isinstance(w_raw, list) and len(w_raw) == 2, "window_ds must have length 2")
    W1 = parse_rat(w_raw[0], "window_ds[0]")
    W2 = parse_rat(w_raw[1], "window_ds[1]")
    gep = parse_rat(cert.get("gap_eps_prime"), "gap_eps_prime")
    gsp = parse_rat(cert.get("gap_sig_prime"), "gap_sig_prime")
    require(gep == Fraction(3, 1), f"expected gap_eps_prime == 3, got {gep}")
    require(gsp == Fraction(3, 1), f"expected gap_sig_prime == 3, got {gsp}")
    ib_raw = cert.get("inner_box")
    require(isinstance(ib_raw, list) and len(ib_raw) == 4, "inner_box must have length 4")
    Is1 = parse_rat(ib_raw[0], "inner_box[0]")
    Is2 = parse_rat(ib_raw[1], "inner_box[1]")
    Ie1 = parse_rat(ib_raw[2], "inner_box[2]")
    Ie2 = parse_rat(ib_raw[3], "inner_box[3]")
    require(HALF_Q <= W1 < Is1 < Is2 < W2, "invalid window_ds / inner_box Ds ordering")
    require(HALF_Q < Ie1 < Ie2 < gep, "invalid inner_box De ordering")

    tiles = cert.get("tiles")
    require(isinstance(tiles, list) and len(tiles) > 0, "tiles must be nonempty list")

    gap_intervals: list[tuple[Fraction, Fraction]] = []
    eeee_intervals: list[tuple[Fraction, Fraction]] = []
    rects: list[tuple[Fraction, Fraction, Fraction, Fraction]] = []
    r_rects: list[tuple[Fraction, Fraction, Fraction, Fraction, bool, Fraction, Fraction, Fraction, Fraction]] = []
    ope_rects: list[tuple[Fraction, Fraction, Fraction, Fraction, str, Fraction]] = []
    seen_ids: set[str] = set()
    parsed_tiles = []

    for idx, td in enumerate(tiles):
        pt = _parse_tile(td, idx, gep)
        tid = pt["id"]
        require(tid not in seen_ids, f"duplicate tile id {tid}")
        seen_ids.add(tid)
        mode = pt["mode"]
        bq = pt["box"]
        if mode == "sc_eeee":
            eeee_intervals.append((bq[0], bq[1]))
            rects.append((W1, W2, bq[0], bq[1]))
        elif mode == "sc_ssss":
            if bq[3] == gep:
                gap_intervals.append((bq[0], bq[1]))
            rects.append((bq[0], bq[1], bq[2], bq[3]))
        elif mode in ("mixed_r", "mixed_inv_r"):
            rbq = pt["r_box"]
            require(rbq is not None, f"{tid}: missing r_box")
            if mode == "mixed_r":
                rsq = pt["r_slope"]
                require(rsq is not None, f"{tid}: missing r_slope")
                cs_q, ce_q = rsq
            else:
                require(pt["r_slope"] is None, f"{tid}: unexpected r_slope")
                cs_q, ce_q = ZERO_Q, ZERO_Q
            require(pt["bound"] is None, f"{tid}: unexpected bound")
            r_rects.append((bq[0], bq[1], bq[2], bq[3], mode == "mixed_inv_r", rbq[0], rbq[1], cs_q, ce_q))
        elif mode in SC_OPE_MODES:
            bdq = pt["bound"]
            require(
                bdq is not None and pt["r_box"] is None and pt["r_slope"] is None,
                f"{tid}: invalid sc OPE fields",
            )
            ope_rects.append((bq[0], bq[1], bq[2], bq[3], mode, bdq))
        else:
            require(mode in ("mixed_perm", "mixed_noperm"), f"{tid}: unexpected mode {mode!r}")
            require(pt["bound"] is None and pt["r_slope"] is None, f"{tid}: unexpected extra fields")
            rects.append((bq[0], bq[1], bq[2], bq[3]))
        parsed_tiles.append(pt)

    # 2a. Gap tiles must cover [W1, W2] (forcing a relevant Z_2-even scalar eps
    # with lambda_{sse} != 0 for every Ds in [W1, W2]).
    require(len(gap_intervals) > 0, "no sc_ssss gap tiles")
    gap_sorted = sorted(gap_intervals)
    cur = W1
    covered_start = False
    for a, b in gap_sorted:
        if b < W1:
            continue
        if a > cur:
            raise RuntimeError(f"VERIFICATION FAILED: gap-tile hole in [{cur}, {a}]")
        covered_start = True
        if b > cur:
            cur = b
    require(covered_start and cur >= W2, f"gap tiles stop at {cur} < {W2}")

    # 2b. Coordinate-compressed exact coverage of ([W1, W2] x [1/2, 3]) \ (Is1, Is2) x (Ie1, Ie2).
    # Note: the line De = 1/2 is excluded analytically (Lemma on partial^2 eps = 0);
    # every tile touching e1 = 1/2 certifies (1/2, e2], and every other tile is closed.
    xs_set = {W1, W2, Is1, Is2}
    ys_set = {HALF_Q, gep, Ie1, Ie2}
    for a, b, c, d in rects:
        if W1 <= a <= W2:
            xs_set.add(a)
        if W1 <= b <= W2:
            xs_set.add(b)
        if HALF_Q <= c <= gep:
            ys_set.add(c)
        if HALF_Q <= d <= gep:
            ys_set.add(d)
    for a, b, c, d, _, _, _, _, _ in r_rects:
        if W1 <= a <= W2:
            xs_set.add(a)
        if W1 <= b <= W2:
            xs_set.add(b)
        if HALF_Q <= c <= gep:
            ys_set.add(c)
        if HALF_Q <= d <= gep:
            ys_set.add(d)
    xs = sorted(xs_set)
    ys = sorted(ys_set)

    def _box_excluded(x0: Fraction, x1: Fraction, y0: Fraction, y1: Fraction,
                      strict_half: bool = False) -> tuple[bool, bool]:
        for a, b, c, d in rects:
            if a <= x0 and x1 <= b and c <= y0 and y1 <= d:
                if strict_half is False or c < y0 or c > HALF_Q:
                    return True, False
        r_ivs: list[tuple[Fraction, Fraction]] = []
        u_ivs: list[tuple[Fraction, Fraction]] = []
        aff_ivs: list[tuple[AffFn, AffFn]] = []
        for a, b, c, d, is_inv, r0, r1, cs, ce in r_rects:
            if a <= x0 and x1 <= b and c <= y0 and y1 <= d:
                if strict_half is False or c < y0 or c > HALF_Q:
                    if is_inv:
                        u_ivs.append((r0, r1))
                    elif cs == ZERO_Q and ce == ZERO_Q:
                        r_ivs.append((r0, r1))
                    else:
                        off = cs * ((a + b) * HALF_Q) + ce * ((c + d) * HALF_Q)
                        aff_ivs.append(((r0 - off, cs, ce), (r1 - off, cs, ce)))
        if _projective_r_covers_all(r_ivs, u_ivs, aff_ivs, (x0, x1, y0, y1)):
            return True, True
        return False, False

    n_cells = 0
    n_r_cells = 0
    for i in range(len(xs) - 1):
        x0, x1 = xs[i], xs[i + 1]
        for j in range(len(ys) - 1):
            y0, y1 = ys[j], ys[j + 1]
            if Is1 <= x0 and x1 <= Is2 and Ie1 <= y0 and y1 <= Ie2:
                continue
            n_cells += 1
            ok, via_r = _box_excluded(x0, x1, y0, y1, False)
            require(ok, f"uncovered cell [{x0}, {x1}] x [{y0}, {y1}]")
            if via_r:
                n_r_cells += 1

    # 2c. Explicitly verify all 4 closed boundary edges of inner_box are covered
    # by closed exclusion tiles (so the surviving region is strictly open).
    for i in range(len(xs) - 1):
        x0, x1 = xs[i], xs[i + 1]
        if Is1 <= x0 and x1 <= Is2:
            for yb in (Ie1, Ie2):
                ok, _ = _box_excluded(x0, x1, yb, yb, True)
                require(ok, f"uncovered inner boundary segment [{x0}, {x1}] x {{{yb}}}")
    for j in range(len(ys) - 1):
        y0, y1 = ys[j], ys[j + 1]
        if Ie1 <= y0 and y1 <= Ie2:
            for xb in (Is1, Is2):
                ok, _ = _box_excluded(xb, xb, y0, y1, True)
                require(ok and y0 > HALF_Q, f"uncovered inner boundary segment {{{xb}}} x [{y0}, {y1}]")

    # 2d. Verify contiguous sc_eeee coverage of [1/2, 101/100] (standalone Proposition 2:
    # De = 1/2 excluded via lambda_{eee} = 0 + the tile covering 1/2; (1/2, eeee_hi] directly).
    eeee_cur = HALF_Q
    eeee_started = False
    for a, b in sorted(eeee_intervals):
        if a > eeee_cur:
            break
        eeee_started = True
        if b > eeee_cur:
            eeee_cur = b
    require(eeee_started and eeee_cur >= Fraction(101, 100),
            f"sc_eeee tiles cover only up to {eeee_cur} < 101/100")

    # 2e. Confirm exact Theorem 1 target window and inner rectangle (prevents
    # silently accepting a certificate with a narrowed window or widened box).
    require(W1 == HALF_Q and W2 == Fraction(1081, 2000),
            f"window_ds [{W1}, {W2}] != [1/2, 1081/2000]")
    require(
        (Is1, Is2, Ie1, Ie2) == TARGET_INNER,
        f"inner_box ({Is1}, {Is2}) x ({Ie1}, {Ie2}) != {TARGET_INNER}",
    )
    require(
        Is2 - Is1 == Fraction(9, 100000) and Is2 - Is1 < Fraction(1, 10000),
        f"Delta_sigma width check failed: {Is2 - Is1}",
    )
    require(
        Fraction(259, 500) < Is1 and Is2 < Fraction(5183, 10000)
        and Fraction(353, 250) < Ie1 and Ie2 < Fraction(14133, 10000),
        "inner_box closure is not strictly inside [0.5180, 0.5183] x [1.4120, 1.4133]",
    )

    # 2f. Verify exact target OPE bounds, 12-decimal outward-rounded endpoints,
    # and stratified (Ds, De) OPE coverage on every target box (starting with
    # the exact closure of R_inner so Theorem 1 follows from 2a-2c + 2f).
    require(len(TARGET_OPE_BOXES) > 0, "TARGET_OPE_BOXES must be nonempty")
    require(
        TARGET_OPE_BOXES[0][0] == "R_inner" and TARGET_OPE_BOXES[0][1] == (Is1, Is2, Ie1, Ie2),
        "first TARGET_OPE_BOXES entry must match R_inner",
    )
    ob_raw = cert.get("ope_bounds")
    require(isinstance(ob_raw, dict), "ope_bounds must be a JSON object")
    exp_names = [entry[0] for entry in TARGET_OPE_BOXES]
    require(len(set(exp_names)) == len(exp_names), "duplicate TARGET_OPE_BOXES name")
    require(set(ob_raw.keys()) == set(exp_names),
            f"unexpected ope_bounds keys: {sorted(ob_raw.keys())}")
    ulp12 = Fraction(1, 10 ** 12)
    ope_summaries: list[dict] = []
    for name, exp_box, exp_tgt, exp_dec in TARGET_OPE_BOXES:
        ent = ob_raw[name]
        require(isinstance(ent, dict), f"ope_bounds.{name} must be a JSON object")
        require(set(ent.keys()) == {"box", "r", "p_sse", "p_eee"},
                f"ope_bounds.{name} unexpected keys: {sorted(ent.keys())}")
        eb = ent["box"]
        er = ent["r"]
        ep = ent["p_sse"]
        eq = ent["p_eee"]
        require(isinstance(eb, list) and len(eb) == 4, f"ope_bounds.{name}.box must have length 4")
        require(isinstance(er, list) and len(er) == 2, f"ope_bounds.{name}.r must have length 2")
        require(isinstance(ep, list) and len(ep) == 2, f"ope_bounds.{name}.p_sse must have length 2")
        require(isinstance(eq, list) and len(eq) == 2, f"ope_bounds.{name}.p_eee must have length 2")
        got_box = (
            parse_rat(eb[0], f"ope_bounds.{name}.box[0]"),
            parse_rat(eb[1], f"ope_bounds.{name}.box[1]"),
            parse_rat(eb[2], f"ope_bounds.{name}.box[2]"),
            parse_rat(eb[3], f"ope_bounds.{name}.box[3]"),
        )
        got_tgt = (
            parse_rat(er[0], f"ope_bounds.{name}.r[0]"),
            parse_rat(er[1], f"ope_bounds.{name}.r[1]"),
            parse_rat(ep[0], f"ope_bounds.{name}.p_sse[0]"),
            parse_rat(ep[1], f"ope_bounds.{name}.p_sse[1]"),
            parse_rat(eq[0], f"ope_bounds.{name}.p_eee[0]"),
            parse_rat(eq[1], f"ope_bounds.{name}.p_eee[1]"),
        )
        require(got_box == exp_box, f"ope_bounds.{name}.box {got_box} != {exp_box}")
        require(got_tgt == exp_tgt, f"ope_bounds.{name} bounds {got_tgt} != {exp_tgt}")
        require(W1 <= got_box[0] and got_box[1] <= W2,
                f"ope_bounds.{name}.box outside window [{W1}, {W2}]")
        r_lo, r_hi, p_lo, p_hi, q_lo, q_hi = got_tgt
        r_lo_d = _parse_dec12(exp_dec[0], f"{name}.r_lo_dec12")
        r_hi_d = _parse_dec12(exp_dec[1], f"{name}.r_hi_dec12")
        ls_lo_q = _parse_dec12(exp_dec[2], f"{name}.lam_sse_lo")
        ls_hi_q = _parse_dec12(exp_dec[3], f"{name}.lam_sse_hi")
        le_lo_q = _parse_dec12(exp_dec[4], f"{name}.lam_eee_lo")
        le_hi_q = _parse_dec12(exp_dec[5], f"{name}.lam_eee_hi")
        require(
            r_lo_d <= r_lo and r_lo < r_lo_d + ulp12
            and r_hi <= r_hi_d and r_hi_d - ulp12 < r_hi
            and r_lo_d > ZERO_Q and r_lo_d < r_hi_d,
            f"{name}: r outward 12-decimal rounding check failed",
        )
        require(
            ls_lo_q * ls_lo_q <= p_lo and (ls_lo_q + ulp12) * (ls_lo_q + ulp12) > p_lo
            and p_hi <= ls_hi_q * ls_hi_q and (ls_hi_q - ulp12) * (ls_hi_q - ulp12) < p_hi
            and ls_lo_q > ZERO_Q and ls_lo_q < ls_hi_q,
            f"{name}: lam_sse outward 12-decimal squaring check failed",
        )
        require(
            le_lo_q * le_lo_q <= q_lo and (le_lo_q + ulp12) * (le_lo_q + ulp12) > q_lo
            and q_hi <= le_hi_q * le_hi_q and (le_hi_q - ulp12) * (le_hi_q - ulp12) < q_hi
            and le_lo_q > ZERO_Q and le_lo_q < le_hi_q,
            f"{name}: lam_eee outward 12-decimal squaring check failed",
        )
        sm = _verify_ope_box(name, got_box, got_tgt, gap_intervals, rects, r_rects, ope_rects)
        sm["box"] = got_box
        sm["tgt"] = got_tgt
        sm["dec"] = exp_dec
        ope_summaries.append(sm)

    return {
        "W1": W1, "W2": W2, "gep": gep, "gsp": gsp,
        "inner": (Is1, Is2, Ie1, Ie2),
        "tiles": parsed_tiles,
        "n_gap": len(gap_intervals),
        "n_r": len(r_rects),
        "n_ope": len(ope_rects),
        "n_cells": n_cells,
        "n_r_cells": n_r_cells,
        "eeee_hi": eeee_cur,
        "ope": ope_summaries,
    }


# ============================================================================
# Rigorous 1D & 2D Taylor models on [-1, 1] and [-1, 1]^2
# ============================================================================
# A TM1 is a pair (p, r) where p is an arb_poly and r is a symmetric arb ball
# enclosing 0 (always formed via * UNIT). Semantics: for every v in [-1, 1],
# f(v) lies in p(v) + r (i.e. exists c_i in p[i], rho in r with f(v) = sum c_i v^i + rho).

def poly_norm1(p: arb_poly) -> arb:
    """Rigorous nonnegative Arb upper bound on sup_{v in [-1,1]} |p(v)|.

    Horner evaluation p(UNIT) on UNIT = [-1, 1] encloses {p(v) : v in [-1, 1]}
    by Arb inclusion isotonicity; abs_upper() returns a rigorous upper bound.
    """
    if p.length() == 0:
        return arb(0)
    return p(UNIT).abs_upper()


def poly_trunc(p: arb_poly, deg: int) -> tuple[arb_poly, arb]:
    """Truncate p to degree <= deg; return (p_lo, tail_ball) with tail in tail_ball."""
    if p.length() <= deg + 1:
        return p, arb(0)
    return p.truncate(deg + 1), p.right_shift(deg + 1)(UNIT) * UNIT


def tm1_const(c: arb) -> tuple[arb_poly, arb]:
    return (arb_poly([c]), arb(0))


def tm1_zero() -> tuple[arb_poly, arb]:
    return (arb_poly(), arb(0))


def tm1_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def tm1_sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def tm1_scale(a, s: arb):
    return (a[0] * s, a[1] * s)


def tm1_bound(a) -> arb:
    """Rigorous exact nonnegative upper bound on sup_{v in [-1,1]} |f(v)|."""
    if a[1].is_zero():
        return poly_norm1(a[0])
    return (poly_norm1(a[0]) + a[1].abs_upper()).abs_upper()


def tm1_mul(a, b, deg: int):
    """Multiply two TM1s and truncate to degree <= deg."""
    pa, ra = a
    pb, rb = b
    p_lo, r_tail = poly_trunc(pa * pb, deg)
    r = r_tail
    if rb.is_zero() is False:
        r = r + (poly_norm1(pa) * abs(rb)) * UNIT
    if ra.is_zero() is False:
        r = r + (poly_norm1(pb) * abs(ra)) * UNIT
    if ra.is_zero() is False and rb.is_zero() is False:
        r = r + (abs(ra) * abs(rb)) * UNIT
    return (p_lo, r)


def tm1_mul_exact_poly(a, q: arb_poly, q_bound: arb | None = None):
    """Multiply TM1 a by an exact-degree arb_poly q (no v-truncation)."""
    pa, ra = a
    qb = poly_norm1(q) if q_bound is None else q_bound
    r = (qb * abs(ra)) * UNIT if ra.is_zero() is False else arb(0)
    return (pa * q, r)


def tm1_mul_bounded(a, b, b_sup: arb, deg: int):
    """Multiply TM1 a by TM1 b where |b(v)| <= sup(b_sup) is proved on [-1, 1].

    Uses b(v) * (P_a(v) + rho_a(v)) = P_b(v) P_a(v) + rho_b(v) P_a(v) + b(v) rho_a(v).
    Avoids wrapping blowup when b(v) = A(D+n-1)/A(D+n) < 1.
    """
    pa, ra = a
    pb, rb = b
    p_lo, r_tail = poly_trunc(pa * pb, deg)
    r = r_tail
    if rb.is_zero() is False:
        r = r + (poly_norm1(pa) * abs(rb)) * UNIT
    if ra.is_zero() is False:
        r = r + (b_sup * abs(ra)) * UNIT
    return (p_lo, r)


def tm1_mul_lin(a, c0: arb, c1: arb, deg: int):
    """Multiply TM1 a by (c0 + c1 * v), truncating to degree <= deg."""
    pa, ra = a
    q = arb_poly([c0, c1])
    p_lo, r_tail = poly_trunc(pa * q, deg)
    r = r_tail
    if ra.is_zero() is False:
        r = r + ((abs(c0) + abs(c1)) * abs(ra)) * UNIT
    return (p_lo, r)


def tm1_inv_lin(a: arb, b: arb, deg: int):
    """Rigorous TM1 for 1 / (a + b * v) on v in [-1, 1], requiring a > |b|."""
    denom_min = a - abs(b)
    require(is_pos(denom_min), f"tm1_inv_lin denominator not strictly positive: {denom_min}")
    inv_a = arb(1) / a
    q = -b * inv_a
    cs = [inv_a]
    cur = inv_a
    for _ in range(deg):
        cur = cur * q
        cs.append(cur)
    # Remainder: (-b * cur) * v^{deg+1} / (a + b * v).
    rem = (abs(b * cur) / denom_min) * UNIT
    return (arb_poly(cs), rem)


def tm1_one_minus_c_inv_lin(c: int, a: arb, b: arb, deg: int):
    """Rigorous TM1 for 1 - c / (a + b * v) on v in [-1, 1], requiring a > |b|."""
    ip, ir = tm1_inv_lin(a, b, deg)
    if c == 1:
        return (arb_poly([arb(1)]) - ip, -ir)
    ca = arb(c)
    return (arb_poly([arb(1)]) - ip * ca, -ir * ca)


def tm1_eval(a, v_ball: arb) -> arb:
    return a[0](v_ball) + a[1]


# A TM2 is a list of (ds + 1) TM1s [f_0, ..., f_{ds}] representing
# sum_{j=0}^{ds} f_j(v) u^j for (v, u) in [-1, 1]^2.

def tm2_zero(ds: int):
    z = tm1_zero()
    return [z] * (ds + 1)


def tm2_add(A, B):
    na, nb = len(A), len(B)
    if na == nb:
        return [(A[j][0] + B[j][0], A[j][1] + B[j][1]) for j in range(na)]
    if na < nb:
        return [(A[j][0] + B[j][0], A[j][1] + B[j][1]) for j in range(na)] + list(B[na:])
    return [(A[j][0] + B[j][0], A[j][1] + B[j][1]) for j in range(nb)] + list(A[nb:])


def tm2_scale(A, s: arb):
    return [(f[0] * s, f[1] * s) for f in A]


def tm2_mul_s(A, s0: arb, w: arb, ds_cap: int | None = None):
    """Multiply TM2 A by (s0 + w * u), capping u-degree at ds_cap (default len(A)-1).

    When len(A) - 1 < ds_cap, the u-degree grows by 1 without truncation;
    otherwise w * A[ds] * u^{ds+1} is rigorously folded into out[0].r.
    """
    ds = len(A) - 1
    cap = ds if ds_cap is None else ds_cap
    if w.is_zero():
        return tm2_scale(A, s0)
    if ds < cap:
        out = [None] * (ds + 2)
        out[0] = (A[0][0] * s0, A[0][1] * s0)
        for j in range(1, ds + 1):
            out[j] = (A[j][0] * s0 + A[j - 1][0] * w, A[j][1] * s0 + A[j - 1][1] * w)
        out[ds + 1] = (A[ds][0] * w, A[ds][1] * w)
        return out
    out = [None] * (ds + 1)
    out[0] = (A[0][0] * s0, A[0][1] * s0)
    for j in range(1, ds + 1):
        out[j] = (A[j][0] * s0 + A[j - 1][0] * w, A[j][1] * s0 + A[j - 1][1] * w)
    fold = (w.abs_upper() * tm1_bound(A[ds])) * UNIT
    out[0] = (out[0][0], out[0][1] + fold)
    return out


def tm2_shrink(A, deg_v: int, ds_new: int):
    """Rigorously reduce a TM2 to v-degree <= deg_v and u-degree <= ds_new on [-1, 1]^2."""
    fold = arb(0)
    if len(A) > ds_new + 1:
        for j in range(ds_new + 1, len(A)):
            fold = fold + tm1_bound(A[j])
        A = A[:ds_new + 1]
    out = []
    for p, r in A:
        p_lo, r_tail = poly_trunc(p, deg_v)
        out.append((p_lo, r + r_tail))
    if fold.is_zero() is False:
        out[0] = (out[0][0], out[0][1] + fold * UNIT)
    return out


def tm2_bound(A) -> arb:
    """Rigorous nonnegative upper bound on sup_{(v,u) in [-1,1]^2} |A(v, u)|."""
    s = arb(0)
    for f in A:
        s = s + tm1_bound(f)
    return s.abs_upper()


def tm2_mul_tm1_bounded(A, b, b_sup: arb, deg_v: int):
    return [tm1_mul_bounded(f, b, b_sup, deg_v) for f in A]


def tm2_mul_lin_v(A, c0: arb, c1: arb, deg_v: int):
    return [tm1_mul_lin(f, c0, c1, deg_v) for f in A]


# ============================================================================
# Coordinate basis in (t, b) and radial tail bounds
# ============================================================================

def p1_mul(a: list[arb], b: list[arb], deg: int) -> list[arb]:
    out = [arb(0)] * (deg + 1)
    na = min(len(a) - 1, deg)
    nb = min(len(b) - 1, deg)
    for i in range(na + 1):
        ai = a[i]
        if ai.is_zero():
            continue
        jm = min(nb, deg - i)
        for j in range(jm + 1):
            out[i + j] += ai * b[j]
    return out


def p1_inv(a: list[arb], deg: int) -> list[arb]:
    out = [arb(0)] * (deg + 1)
    out[0] = arb(1) / a[0]
    for i in range(1, deg + 1):
        s = arb(0)
        jm = min(i, len(a) - 1)
        for j in range(1, jm + 1):
            s += a[j] * out[i - j]
        out[i] = -s * out[0]
    return out


class Basis:
    """Exact-enclosure (t, b) series basis up to weighted degree m + 2k <= L."""

    def __init__(self, L: int, n_max_rad: int = 120) -> None:
        self.L = L
        self.K = L // 2
        self.all_mk: list[tuple[int, int]] = []
        self.odd_mk: list[tuple[int, int]] = []
        self.even_mk: list[tuple[int, int]] = []
        self.mk_idx: dict[tuple[int, int], int] = {}
        for k in range(self.K + 1):
            for m in range(L - 2 * k + 1):
                self.mk_idx[(m, k)] = len(self.all_mk)
                self.all_mk.append((m, k))
                if m % 2 == 1:
                    self.odd_mk.append((m, k))
                else:
                    self.even_mk.append((m, k))
        self.n_all = len(self.all_mk)
        self.n_odd = len(self.odd_mk)
        self.n_even = len(self.even_mk)
        self.eq_list: list[tuple[int, int]] = [
            (e, q) for q in range(self.K + 1) for e in range(L - 2 * q + 1)
        ]

        sq2 = arb(2).sqrt()
        self.rstar = arb(3) - 2 * sq2
        self.four_rstar = 4 * self.rstar
        self.log_4rstar = self.four_rstar.log()

        # ell'(s) = 2*sqrt(2) / ((1 + 2s) sqrt(1 - 2s)), ell_t(t) = ell(t/2).
        a1 = [arb(1)]
        a2 = [arb(1)]
        for i in range(1, L + 1):
            a1.append(a1[-1] * (-2))
            a2.append(a2[-1] * (2 * i - 1) / i)
        c0 = 2 * sq2
        ell_t = [arb(0)] * (L + 1)
        inv2p = arb(1)
        for p in range(1, L + 1):
            s = arb(0)
            for j in range(p):
                s += a1[j] * a2[p - 1 - j]
            inv2p = inv2p / 2
            ell_t[p] = (c0 * s / p) * inv2p
        self.ell_t = ell_t

        # etp[e] = ell_t^e / e!
        etp = [[arb(0)] * (L + 1) for _ in range(L + 1)]
        etp[0][0] = arb(1)
        for e in range(1, L + 1):
            pr = p1_mul(etp[e - 1], ell_t, L)
            etp[e] = [v / e for v in pr]
        self.etp = etp

        # r(t) = r_* * exp(ell_t(t)), 1 / (1 - r(t)^2).
        rt = [sum((etp[e][i] for e in range(L + 1)), arb(0)) * self.rstar for i in range(L + 1)]
        rt2 = p1_mul(rt, rt, L)
        omr2 = [-v for v in rt2]
        omr2[0] += 1
        inv_omr2 = p1_inv(omr2, L)
        self.etp_pref = [p1_mul(etp[e], inv_omr2, L) for e in range(L + 1)]

        # Transverse Casimir polynomials in t (verified in Stage 1a).
        qtr = arb(1) / 4
        self.P0 = [qtr, qtr, -qtr, -qtr]
        self.P0_inv = p1_inv(self.P0, L)
        self.P2 = [-qtr, -3 * qtr]
        self.Q1 = [arb(1) / 2, arb(-1), -arb(3) / 2]
        self.R0 = [-3 * qtr, -arb(3) / 2, -3 * qtr]
        self.S2 = [-5 * qtr, -3 * qtr]
        self.inv_1mt2 = p1_inv([arb(1), arb(-2), arb(1)], L)
        self.om_t2 = [arb(1), arb(0), arb(-1)]

        # Precompute r_*^n and r_*^n * n^e.
        self.rpow = [arb(1)]
        for _ in range(n_max_rad):
            self.rpow.append(self.rpow[-1] * self.rstar)
        self.rpow_ne: list[list[arb]] = []
        for n in range(n_max_rad + 1):
            row = [self.rpow[n]]
            cur = self.rpow[n]
            for _ in range(1, L + 1):
                cur = cur * n
                row.append(cur)
            self.rpow_ne.append(row)

        # Binomial coefficients (exact ints).
        binom = [[0] * (L + 1) for _ in range(L + 1)]
        for n in range(L + 1):
            binom[n][0] = 1
            binom[n][n] = 1
            for j in range(1, n):
                binom[n][j] = binom[n - 1][j - 1] + binom[n - 1][j]

        # Tail basis: base_tb[(e, q)] = (L_+^e / e!) * H^q in flat all_mk indexing.
        Lp = [arb(0)] * self.n_all
        Lmw = [arb(0)] * self.n_all
        for p in range(1, L + 1):
            ep = ell_t[p]
            for k in range(p // 2 + 1):
                Lp[self.mk_idx[(p - 2 * k, k)]] += ep * binom[p][2 * k]
            for k in range((p - 1) // 2 + 1):
                Lmw[self.mk_idx[(p - 2 * k - 1, k)]] += ep * binom[p][2 * k + 1]
        Lmw2 = self.tb_mul(Lmw, Lmw)
        Lm2 = [arb(0)] * self.n_all
        for m, k in self.all_mk:
            if m + 2 * (k + 1) <= L:
                Lm2[self.mk_idx[(m, k + 1)]] = Lmw2[self.mk_idx[(m, k)]]
        H = [arb(0)] * self.n_all
        Lm2r = self.tb_one()
        f2r = 1
        for rr in range(1, self.K + 1):
            Lm2r = self.tb_mul(Lm2r, Lm2)
            f2r *= (2 * rr - 1) * (2 * rr)
            for i in range(self.n_all):
                H[i] += Lm2r[i] / f2r
        Lpp = [self.tb_one()]
        for e in range(1, L + 1):
            Lpp.append(self.tb_mul(Lpp[-1], Lp))
        Hp = [self.tb_one()]
        for q in range(1, self.K + 1):
            Hp.append(self.tb_mul(Hp[-1], H))
        fact = [1]
        for i in range(1, L + 1):
            fact.append(fact[-1] * i)
        self.base_tb: list[list[arb]] = []
        for e, q in self.eq_list:
            pr = self.tb_mul(Lpp[e], Hp[q])
            fe = fact[e]
            self.base_tb.append([v / fe for v in pr])

        # log(4v)^p / p! where 4v = 1 - 2t + t^2 - b.
        u_tb = [arb(0)] * self.n_all
        u_tb[self.mk_idx[(1, 0)]] = arb(-2)
        u_tb[self.mk_idx[(2, 0)]] = arb(1)
        u_tb[self.mk_idx[(0, 1)]] = arb(-1)
        log4v = [arb(0)] * self.n_all
        up = self.tb_one()
        for rr in range(1, L + 1):
            up = self.tb_mul(up, u_tb)
            sgn = 1 if (rr % 2 == 1) else -1
            for i in range(self.n_all):
                log4v[i] += up[i] * sgn / rr
        self.log4v_pow = [self.tb_one()]
        for p in range(1, L + 1):
            pr = self.tb_mul(self.log4v_pow[-1], log4v)
            self.log4v_pow.append([v / p for v in pr])

        # Precompute Pi_q(u; invE2) coefficients:
        # E^{-2q} Pi_q(u E^2) = prod_{r=0}^{q-1} (u - r(r+1) invE2) / (2^q (q!)^2)
        # = sum_{j=0}^q pi_c[q][j] * u^j * invE^{2(q-j)}.
        self.pi_c: list[list[arb]] = [[arb(1)]]
        for q in range(1, self.K + 1):
            prev = self.pi_c[-1]
            rr = (q - 1) * q
            den = 2 * q * q
            cur = [arb(0)] * (q + 1)
            for j in range(q):
                cur[j + 1] += prev[j] / den
                if rr != 0:
                    cur[j] -= prev[j] * rr / den
            self.pi_c.append(cur)

    def tb_one(self) -> list[arb]:
        out = [arb(0)] * self.n_all
        out[self.mk_idx[(0, 0)]] = arb(1)
        return out

    def tb_mul(self, A: list[arb], B: list[arb]) -> list[arb]:
        out = [arb(0)] * self.n_all
        L = self.L
        idx = self.mk_idx
        for i1, (m1, k1) in enumerate(self.all_mk):
            a = A[i1]
            if a.is_zero():
                continue
            rem = L - m1 - 2 * k1
            for k2 in range(rem // 2 + 1):
                for m2 in range(rem - 2 * k2 + 1):
                    b = B[idx[(m2, k2)]]
                    if b.is_zero() is False:
                        out[idx[(m1 + m2, k1 + k2)]] += a * b
        return out

    def leg_tb(self, alpha: arb) -> list[arb]:
        out = [arb(0)] * self.n_all
        ap = arb(1)
        for p in range(self.L + 1):
            lp = self.log4v_pow[p]
            for i in range(self.n_all):
                out[i] += lp[i] * ap
            ap = ap * alpha
        return out

    def dual_tb_poly(self, y_comp: list[arb], is_odd: bool, alpha0: arb, h_a: arb) -> list[list[arb]]:
        """Return W[p] (p = 0..L) such that for alpha = alpha0 + h_a * x,
        sum_p <W[p], g> x^p == y_comp . conv(leg(alpha), g) identically.
        """
        leg0 = self.leg_tb(alpha0)
        mks = self.odd_mk if is_odd else self.even_mk
        idx = self.mk_idx
        # First compute leg_p = leg0 * (h_a^p * log4v^p / p!).
        p_max = 0 if h_a.is_zero() else self.L
        W_list: list[list[arb]] = []
        hp = arb(1)
        for p in range(p_max + 1):
            legp = leg0 if p == 0 else self.tb_mul(leg0, self.log4v_pow[p])
            W = [arb(0)] * self.n_all
            for ci, (m, k) in enumerate(mks):
                yi = y_comp[ci] * hp
                if yi.is_zero():
                    continue
                for k1 in range(k + 1):
                    for m1 in range(m + 1):
                        W[idx[(m - m1, k - k1)]] += yi * legp[idx[(m1, k1)]]
            W_list.append(W)
            hp = hp * h_a
        return W_list

    def tail_err(self, N: int, p_exp: int, e: int) -> arb:
        """Rigorous upper bound on sum_{n > N} (n + 1)^p_exp * n^e * r_*^n."""
        require(N >= 1 and p_exp >= 0 and e >= 0, "invalid tail_err params")
        n1 = N + 1
        q = (
            (arb(N + 3) / (N + 2)) ** p_exp
            * (arb(N + 2) / n1) ** e
            * self.rstar
        )
        require(is_pos(arb(1) - q), f"tail ratio q >= 1 at N={N}, p={p_exp}, e={e}")
        a1 = (arb(N + 2) ** p_exp) * (arb(n1) ** e) * (self.rstar ** n1)
        return (a1 / (arb(1) - q)).abs_upper()

    def exp_D_ell_t(self, D0: arb, h: arb) -> list[arb_poly]:
        """Exact [t^m] exp((D0 + h * v) * ell_t(t)) as arb_poly in v (deg <= m)."""
        L = self.L
        # exp(D0 * ell_t)
        e0 = [arb(0)] * (L + 1)
        dp = arb(1)
        for e in range(L + 1):
            for i in range(L + 1):
                e0[i] += dp * self.etp[e][i]
            dp = dp * D0
        # exp(h * v * ell_t) = sum_{j=0}^L (h^j * etp[j]) v^j
        # Multiply by e0 in t:
        coeffs_mv = [[arb(0)] * (m + 1) for m in range(L + 1)]
        hp = arb(1)
        for j in range(L + 1):
            pr = p1_mul(e0, self.etp[j], L)
            for m in range(j, L + 1):
                coeffs_mv[m][j] = pr[m] * hp
            hp = hp * h
        return [arb_poly(cs) for cs in coeffs_mv]


# ============================================================================
# Rigorous Volterra + Transverse Casimir block builders (TM1 & TM2)
# ============================================================================

def _ratio_R_tm1(d_lo: Fraction, d_hi: Fraction, D0: arb, h: arb, l: int, n: int, deg_v: int):
    """TM1 and exact pointwise sup bound for A(D+n-1)/A(D+n) on D = D0 + h*v.

    Checks exact rational denominator bounds >= 1 on [d_lo, d_hi] so each ratio
    1 - 1/(a + b*v) lies in [0, 1).
    """
    facs = [
        (2 * d_lo + (n - 3), 2 * d_hi + (n - 3), 2 * D0 + (n - 3), 2 * h),
        (d_lo - l + (n - 2), d_hi - l + (n - 2), D0 - l + (n - 2), h),
        (d_lo + l + (n - 1), d_hi + l + (n - 1), D0 + l + (n - 1), h),
    ]
    c_n = arb(n - 1) / n
    cur = tm1_const(c_n)
    sup_b = c_n
    for lo_q, hi_q, a, b in facs:
        require(lo_q >= ONE_Q, f"R_n factor < 1 at l={l}, n={n}: {lo_q}")
        f = tm1_one_minus_c_inv_lin(1, a, b, deg_v)
        f_sup = (arb(1) - arb(1) / q_to_arb(hi_q)).abs_upper()
        cur = tm1_mul_bounded(cur, f, f_sup, deg_v)
        sup_b = (sup_b * f_sup).abs_upper()
    return cur, sup_b


def _factor_Q_tm1(d_lo: Fraction, d_hi: Fraction, D0: arb, h: arb, l: int, n: int, deg_v: int):
    """TM1 and pointwise sup bound for 4*(D + n - 2) / A(D + n) on D = D0 + h*v."""
    lo1, lo2, lo3 = 2 * d_lo + (n - 3), d_lo - l + (n - 2), d_lo + l + (n - 1)
    hi3 = d_hi + l + (n - 1)
    a1, b1 = 2 * D0 + (n - 3), 2 * h
    a2, b2 = D0 - l + (n - 2), h
    a3, b3 = D0 + l + (n - 1), h
    require(lo1 > 0 and lo2 > 0 and lo3 > 0, f"Q_n denom <= 0 at l={l}, n={n}")
    if l == 0:
        # (D + n - 2) cancels (tau + n - 2) identically.
        f1 = tm1_inv_lin(a1, b1, deg_v)
        s1 = (arb(1) / q_to_arb(lo1)).abs_upper()
        f3 = tm1_inv_lin(a3, b3, deg_v)
        s3 = (arb(1) / q_to_arb(lo3)).abs_upper()
        cn = arb(4) / n
        cur = tm1_scale(tm1_mul_bounded(f1, f3, s3, deg_v), cn)
        return cur, (cn * s1 * s3).abs_upper()
    # (D + n - 2) / (D + l + n - 1) = 1 - (l + 1) / (D + l + n - 1) in [0, 1).
    require(lo3 >= Fraction(l + 1), f"Q_n numerator negative at l={l}, n={n}")
    f3 = tm1_one_minus_c_inv_lin(l + 1, a3, b3, deg_v)
    s3 = (arb(1) - arb(l + 1) / q_to_arb(hi3)).abs_upper()
    f1 = tm1_inv_lin(a1, b1, deg_v)
    s1 = (arb(1) / q_to_arb(lo1)).abs_upper()
    f2 = tm1_inv_lin(a2, b2, deg_v)
    s2 = (arb(1) / q_to_arb(lo2)).abs_upper()
    cn = arb(4) / n
    cur = tm1_mul_bounded(f1, f2, s2, deg_v)
    cur = tm1_mul_bounded(cur, f3, s3, deg_v)
    return tm1_scale(cur, cn), (cn * s1 * s2 * s3).abs_upper()


def _evolve_casimir_tm1(bas: Basis, g0: list, D0: arb, h: arb, l: int) -> list:
    """Transverse Casimir for d^2 = 0 (mode 0) on a list of TM1s g0[0..L]."""
    L, K = bas.L, bas.K
    # c2(v) = ((D0 + h v)(D0 - 3 + h v) + l(l+1)) / 2
    c2_p = arb_poly([
        (D0 * (D0 - 3) + l * (l + 1)) / 2,
        h * (2 * D0 - 3) / 2,
        h * h / 2,
    ])
    c2_b = poly_norm1(c2_p)

    def conv_s(poly_t: list[arb], vec: list, deg: int) -> list:
        out = [tm1_zero() for _ in range(deg + 1)]
        np_ = min(len(poly_t) - 1, deg)
        nv = min(len(vec) - 1, deg)
        for i in range(np_ + 1):
            ci = poly_t[i]
            if ci.is_zero():
                continue
            for j in range(min(nv, deg - i) + 1):
                vj = vec[j]
                oi = out[i + j]
                out[i + j] = (oi[0] + vj[0] * ci, oi[1] + vj[1] * ci)
        return out

    g = [g0]
    for k in range(K):
        deg = L - 2 * (k + 1)
        gk = g[k]
        gk_p = [tm1_scale(gk[i + 1], arb(i + 1)) for i in range(deg + 1)]
        gk_pp = [tm1_scale(gk[i + 2], arb((i + 1) * (i + 2))) for i in range(deg + 1)]
        rhs = conv_s(bas.P0, gk_pp, deg)
        cp = [bas.R0[i] + bas.Q1[i] * (2 * k) for i in range(3)]
        t1 = conv_s(cp, gk_p, deg)
        f1 = 2 * k * (2 * k - 1)
        f2 = 2 * k
        c0_t = [bas.P2[0] * f1 + bas.S2[0] * f2, bas.P2[1] * f1 + bas.S2[1] * f2]
        t2 = conv_s(c0_t, gk, deg)
        for i in range(deg + 1):
            mc = tm1_mul_exact_poly(gk[i], c2_p, c2_b)
            rhs[i] = tm1_sub(tm1_add(tm1_add(rhs[i], t1[i]), t2[i]), mc)
        if k >= 1:
            gm = g[k - 1]
            gm_p = [tm1_scale(gm[i + 1], arb(i + 1)) for i in range(deg + 1)]
            gm_pp = [tm1_scale(gm[i + 2], arb((i + 1) * (i + 2))) for i in range(deg + 1)]
            tm = conv_s(bas.P2, gm_pp, deg)
            cq = -arb(k - 1) - arb(1) / 4
            for i in range(deg + 1):
                rhs[i] = tm1_add(tm1_add(rhs[i], tm[i]), tm1_scale(gm_p[i], cq))
        gk1 = conv_s(bas.P0_inv, rhs, deg)
        inv_f = arb(-1) / (4 * (k + 1) * (k + 1))
        g.append([tm1_scale(v, inv_f) for v in gk1])

    out = [None] * bas.n_all
    for k in range(K + 1):
        for m in range(L - 2 * k + 1):
            out[bas.mk_idx[(m, k)]] = g[k][m]
    return out


def build_block_d0_tm1(bas: Basis, d_lo: Fraction, d_hi: Fraction, l: int,
                       N_rad: int, deg_v: int, clear_pole: bool) -> list:
    """Rigorous TM1 TB for (4 r_*)^{-D} g_{D, l}^{0,0}(t, b) on D in [d_lo, d_hi].

    If clear_pole (only l == 0, 1/2 <= d_lo <= d_hi <= 1), multiplies by (2D - 1).
    Uses the exact bound 0 <= v_{2s} <= 1 (or 0 <= (2D-1) v_{2s} <= 1), i.e. p = 0.
    """
    require(l >= 0 and l % 2 == 0 and d_lo <= d_hi, "d=0 builder expects even l >= 0 and d_lo <= d_hi")
    require(1 <= N_rad < len(bas.rpow_ne), f"N_rad={N_rad} out of basis range")
    if clear_pole:
        require(l == 0 and HALF_Q <= d_lo <= d_hi <= ONE_Q, "invalid d=0 clear_pole range")
    else:
        require(d_lo >= Fraction(max(1, l + 1), 1), f"d=0 requires tau >= 1, got l={l}, d_lo={d_lo}")
    L = bas.L
    D0 = q_to_arb((d_lo + d_hi) * HALF_Q)
    h = q_to_arb((d_hi - d_lo) * HALF_Q)

    S = [tm1_zero() for _ in range(L + 1)]
    if clear_pole:
        v_cur = (arb_poly([2 * D0 - 1, 2 * h]), arb(0))
    else:
        v_cur = tm1_const(arb(1))
    S[0] = v_cur  # n = 0: 0^0 = 1, 0^e = 0 for e >= 1.

    for n in range(2, N_rad + 1, 2):
        if n == 2 and clear_pole:
            # (2D - 1) v_2 = (D - 1)^2 / (D + 1)
            dm1 = arb_poly([D0 - 1, h])
            num = (dm1 * dm1, arb(0))
            inv_dp1 = tm1_inv_lin(D0 + 1, h, deg_v)
            v_cur = tm1_mul(num, inv_dp1, deg_v)
        else:
            Rn, Rsup = _ratio_R_tm1(d_lo, d_hi, D0, h, l, n, deg_v)
            v_cur = tm1_mul_bounded(v_cur, Rn, Rsup, deg_v)
        rne = bas.rpow_ne[n]
        vp, vr = v_cur
        for e in range(L + 1):
            w = rne[e]
            sp, sr = S[e]
            S[e] = (sp + vp * w, sr + vr * w)

    # Add rigorous untruncated tail error (p = 0: |v_n| <= 1 for all n > N_rad).
    for e in range(L + 1):
        err = bas.tail_err(N_rad, 0, e) * UNIT
        S[e] = (S[e][0], S[e][1] + err)

    # h0(t) = (1 / (1 - r(t)^2)) * sum_e (ell_t^e / e!) S_e
    h0 = [tm1_zero() for _ in range(L + 1)]
    for e in range(L + 1):
        ep = bas.etp_pref[e]
        sp, sr = S[e]
        for m in range(e, L + 1):
            c = ep[m]
            hp, hr = h0[m]
            h0[m] = (hp + sp * c, hr + sr * c)

    # g0(t) = exp((D0 + h v) ell_t(t)) * h0(t) (exact in v-degree: <= deg_v + L).
    eD = bas.exp_D_ell_t(D0, h)
    eD_b = [poly_norm1(p) for p in eD]
    g0 = [tm1_zero() for _ in range(L + 1)]
    for m in range(L + 1):
        acc = tm1_zero()
        for j in range(m + 1):
            acc = tm1_add(acc, tm1_mul_exact_poly(h0[m - j], eD[j], eD_b[j]))
        g0[m] = acc

    return _evolve_casimir_tm1(bas, g0, D0, h, l)


def _evolve_casimir_tm2(bas: Basis, g0: list, D0: arb, h: arb, l: int,
                        s0: arb, w: arb, mode: int, ds: int) -> list:
    """Transverse Casimir for mode 1 (g_tilde) or mode 2 (g^{d,d}) on TM2s."""
    L, K = bas.L, bas.K
    c2_p = arb_poly([
        (D0 * (D0 - 3) + l * (l + 1)) / 2,
        h * (2 * D0 - 3) / 2,
        h * h / 2,
    ])
    c2_b = poly_norm1(c2_p)

    def conv_s(poly_t: list[arb], vec: list, deg: int) -> list:
        out = [tm2_zero(ds) for _ in range(deg + 1)]
        np_ = min(len(poly_t) - 1, deg)
        nv = min(len(vec) - 1, deg)
        for i in range(np_ + 1):
            ci = poly_t[i]
            if ci.is_zero():
                continue
            for j in range(min(nv, deg - i) + 1):
                vj = vec[j]
                oi = out[i + j]
                out[i + j] = [(oi[u][0] + vj[u][0] * ci, oi[u][1] + vj[u][1] * ci)
                              for u in range(ds + 1)]
        return out

    g = [g0]
    U: list[list] = []
    qtr = arb(1) / 4
    mhalf = -arb(1) / 2
    for k in range(K):
        deg = L - 2 * (k + 1)
        gk = g[k]
        gk_p = [tm2_scale(gk[i + 1], arb(i + 1)) for i in range(deg + 1)]
        gk_pp = [tm2_scale(gk[i + 2], arb((i + 1) * (i + 2))) for i in range(deg + 1)]
        rhs = conv_s(bas.P0, gk_pp, deg)
        cp = [bas.R0[i] + bas.Q1[i] * (2 * k) for i in range(3)]
        t1 = conv_s(cp, gk_p, deg)
        f1 = 2 * k * (2 * k - 1)
        f2 = 2 * k
        c0_t = [bas.P2[0] * f1 + bas.S2[0] * f2, bas.P2[1] * f1 + bas.S2[1] * f2]
        t2 = conv_s(c0_t, gk, deg)
        for i in range(deg + 1):
            gki = gk[i]
            mc = [tm1_mul_exact_poly(gki[u], c2_p, c2_b) for u in range(ds + 1)]
            ri = rhs[i]
            t1i = t1[i]
            t2i = t2[i]
            rhs[i] = [
                (ri[u][0] + t1i[u][0] + t2i[u][0] - mc[u][0],
                 ri[u][1] + t1i[u][1] + t2i[u][1] - mc[u][1])
                for u in range(ds + 1)
            ]
        if mode == 2:
            # +(d^2 / 4) * (1 + t) * g_k
            for i in range(deg + 1):
                base = gk[i] if i == 0 else tm2_add(gk[i], gk[i - 1])
                term = tm2_mul_s(tm2_scale(base, qtr), s0, w)
                rhs[i] = tm2_add(rhs[i], term)
        elif mode == 1:
            # -(d^2 / 2) * (1 - t^2 + b) / ((1 - t)^2 - b) * g
            # U = g / ((1-t)^2 - b) => (1-t)^2 U_k = g_k + U_{k-1}.
            num = [gk[i] if k == 0 else tm2_add(gk[i], U[k - 1][i]) for i in range(deg + 1)]
            Uk = conv_s(bas.inv_1mt2, num, deg)
            U.append(Uk)
            tu = conv_s(bas.om_t2, Uk, deg)
            for i in range(deg + 1):
                base = tu[i] if k == 0 else tm2_add(tu[i], U[k - 1][i])
                term = tm2_mul_s(tm2_scale(base, mhalf), s0, w)
                rhs[i] = tm2_add(rhs[i], term)
        if k >= 1:
            gm = g[k - 1]
            gm_p = [tm2_scale(gm[i + 1], arb(i + 1)) for i in range(deg + 1)]
            gm_pp = [tm2_scale(gm[i + 2], arb((i + 1) * (i + 2))) for i in range(deg + 1)]
            tm = conv_s(bas.P2, gm_pp, deg)
            cq = -arb(k - 1) - qtr
            for i in range(deg + 1):
                rhs[i] = tm2_add(tm2_add(rhs[i], tm[i]), tm2_scale(gm_p[i], cq))
        gk1 = conv_s(bas.P0_inv, rhs, deg)
        inv_f = arb(-1) / (4 * (k + 1) * (k + 1))
        g.append([tm2_scale(v, inv_f) for v in gk1])

    out = [None] * bas.n_all
    for k in range(K + 1):
        for m in range(L - 2 * k + 1):
            out[bas.mk_idx[(m, k)]] = g[k][m]
    return out


def build_block_mixed_tm2(bas: Basis, d_lo: Fraction, d_hi: Fraction, l: int,
                          s_lo: Fraction, s_hi: Fraction,
                          N_rad: int, deg_v: int, deg_s: int,
                          clear_pole: bool) -> tuple[list, list]:
    """Rigorous TM2 TBs (gt, gs) for (4 r_*)^{-D} g_tilde^{(d)} and
    (4 r_*)^{-D} (-1)^l g^{d,d} on D in [d_lo, d_hi], s = d^2 in [s_lo, s_hi].

    If clear_pole:
      - l == 0: requires 1/2 <= d_lo <= d_hi <= 1 and s_hi <= 3/2; multiplies by (2D - 1);
        |w_n| <= (n + 1)^4 (p = 4, tail_scale = 1).
      - l >= 1: requires l+1 <= d_lo <= d_hi and s_hi <= 5/4; multiplies by (tau - 1);
        0 <= (tau - 1) v_n <= max(1, tau - 1) * (n + 1)^3 (p = 3, tail_scale = max(1, d_hi - l - 1)).
    Else:
      - l == 0: requires d_lo >= 1 and s_hi <= 5/4; p = 3, tail_scale = 1.
      - l >= 1: requires d_lo >= l + 2 and s_hi <= 5/4; p = 3, tail_scale = 1.
    """
    require(l >= 0 and ZERO_Q <= s_lo <= s_hi and d_lo <= d_hi, "invalid l, D, or s range")
    require(1 <= N_rad < len(bas.rpow_ne), f"N_rad={N_rad} out of basis range")
    tail_scale = arb(1)
    if clear_pole:
        if l == 0:
            require(HALF_Q <= d_lo <= d_hi <= ONE_Q and s_hi <= Fraction(3, 2),
                    "invalid l=0 cleared mixed range")
            p_exp = 4
        else:
            require(Fraction(l + 1) <= d_lo and s_hi <= Fraction(5, 4),
                    "invalid l>=1 cleared mixed range")
            p_exp = 3
            ts_q = d_hi - Fraction(l + 1)
            if ts_q > ONE_Q:
                tail_scale = q_to_arb(ts_q).abs_upper()
    else:
        require(s_hi <= Fraction(5, 4), "mixed tail bound requires s_hi <= 5/4")
        if l == 0:
            require(d_lo >= ONE_Q, "l=0 uncleared mixed requires d_lo >= 1")
        else:
            require(d_lo >= Fraction(l + 2), "l>=1 uncleared mixed requires tau >= 2")
        p_exp = 3

    L = bas.L
    D0 = q_to_arb((d_lo + d_hi) * HALF_Q)
    h = q_to_arb((d_hi - d_lo) * HALF_Q)
    s0 = q_to_arb((s_lo + s_hi) * HALF_Q)
    w = q_to_arb((s_hi - s_lo) * HALF_Q)
    ds = 0 if s_lo == s_hi else deg_s
    taper_shift = 0 if L <= 11 else (14 if L <= 15 else (22 if L <= 19 else (30 if L <= 23 else 40)))

    def taper_degs(n: int) -> tuple[int, int]:
        if n <= 18 + taper_shift:
            return deg_v, ds
        if n <= 28 + taper_shift:
            return max(0, deg_v - 6), max(0, ds - 4)
        if n <= 38 + taper_shift:
            return max(0, deg_v - 13), max(0, ds - 8)
        if n <= 48 + taper_shift:
            return max(0, deg_v - 20), max(0, ds - 12)
        return max(0, deg_v - 26), 0

    Sp = [tm2_zero(ds) for _ in range(L + 1)]
    Sm = [tm2_zero(ds) for _ in range(L + 1)]

    def accum(n: int, vn: list) -> None:
        rne = bas.rpow_ne[n]
        odd = (n % 2 == 1)
        nv = len(vn)
        for e in range(L + 1):
            wt = rne[e]
            if wt.is_zero():
                continue
            spe = Sp[e]
            sme = Sm[e]
            if odd:
                for u in range(nv):
                    vp, vr = vn[u]
                    vpw = vp * wt
                    vrw = vr * wt
                    spe[u] = (spe[u][0] + vpw, spe[u][1] + vrw)
                    sme[u] = (sme[u][0] - vpw, sme[u][1] - vrw)
            else:
                for u in range(nv):
                    vp, vr = vn[u]
                    vpw = vp * wt
                    vrw = vr * wt
                    spe[u] = (spe[u][0] + vpw, spe[u][1] + vrw)
                    sme[u] = (sme[u][0] + vpw, sme[u][1] + vrw)

    if clear_pole:
        if l >= 1:
            v0_1 = (arb_poly([D0 - l - 1, h]), arb(0))
        else:
            v0_1 = (arb_poly([2 * D0 - 1, 2 * h]), arb(0))
    else:
        v0_1 = tm1_const(arb(1))
    dv_cur, ds_cur = deg_v, ds
    v_prev2 = [tm1_zero()]
    v_prev1 = [v0_1]
    Tacc = [tm1_zero()]
    accum(0, v_prev1)

    for n in range(1, N_rad + 1):
        dv_n, ds_n = taper_degs(n)
        if dv_n < dv_cur or ds_n < ds_cur:
            dv_cur, ds_cur = dv_n, ds_n
            v_prev2 = tm2_shrink(v_prev2, dv_cur, ds_cur)
            v_prev1 = tm2_shrink(v_prev1, dv_cur, ds_cur)
            Tacc = tm2_shrink(Tacc, dv_cur, ds_cur)
        if n == 1:
            if l == 0:
                # v_1 = (2 s / D) * v_0
                invD = tm1_inv_lin(D0, h, dv_cur)
                base = tm1_scale(tm1_mul(v0_1, invD, dv_cur), arb(2))
                vn = tm2_mul_s([base], s0, w, ds_cur)
            elif clear_pole:
                # (tau - 1) v_1 = 2 s (D - 1) / (D + l) = 2 s (1 - (l+1)/(D+l))
                f = tm1_scale(tm1_one_minus_c_inv_lin(l + 1, D0 + l, h, dv_cur), arb(2))
                vn = tm2_mul_s([f], s0, w, ds_cur)
            else:
                # v_1 = 2 s (D - 1) / ((tau - 1)(D + l))
                f1 = tm1_one_minus_c_inv_lin(l + 1, D0 + l, h, dv_cur)
                f2 = tm1_inv_lin(D0 - l - 1, h, dv_cur)
                f = tm1_scale(tm1_mul(f1, f2, dv_cur), arb(2))
                vn = tm2_mul_s([f], s0, w, ds_cur)
        elif n == 2 and l == 0 and clear_pole:
            # (2D - 1) v_2 = (D - 1 + 2 s)^2 / (D + 1)
            inv_dp1 = tm1_inv_lin(D0 + 1, h, dv_cur)
            dm1 = (arb_poly([D0 - 1, h]), arb(0))
            # (D - 1 + 2s)^2 = (D-1)^2 + 4 s (D-1) + 4 s^2
            c_0 = tm1_mul(tm1_mul(dm1, dm1, dv_cur), inv_dp1, dv_cur)
            c_1 = tm1_scale(tm1_mul(dm1, inv_dp1, dv_cur), arb(4))
            c_2 = tm1_scale(inv_dp1, arb(4))
            vn = [c_0]
            vn = tm2_add(vn, tm2_mul_s([c_1], s0, w, ds_cur))
            vn = tm2_add(vn, tm2_mul_s(tm2_mul_s([c_2], s0, w, ds_cur), s0, w, ds_cur))
            Tacc = tm2_add(Tacc, tm2_mul_lin_v(v_prev2, D0 - 1, h, dv_cur))
        else:
            Tacc = tm2_add(Tacc, tm2_mul_lin_v(v_prev2, D0 + (n - 3), h, dv_cur))
            Rn, Rsup = _ratio_R_tm1(d_lo, d_hi, D0, h, l, n, dv_cur)
            Qn, Qsup = _factor_Q_tm1(d_lo, d_hi, D0, h, l, n, dv_cur)
            part1 = tm2_mul_tm1_bounded(v_prev2, Rn, Rsup, dv_cur)
            br = tm2_add(
                tm2_mul_lin_v(v_prev1, D0 + (n - 2), h, dv_cur),
                tm2_scale(Tacc, arb(2)),
            )
            part2 = tm2_mul_s(tm2_mul_tm1_bounded(br, Qn, Qsup, dv_cur), s0, w, ds_cur)
            vn = tm2_add(part1, part2)
        accum(n, vn)
        v_prev2 = v_prev1
        v_prev1 = vn

    for e in range(L + 1):
        err = (tail_scale * bas.tail_err(N_rad, p_exp, e)) * UNIT
        Sp[e][0] = (Sp[e][0][0], Sp[e][0][1] + err)
        Sm[e][0] = (Sm[e][0][0], Sm[e][0][1] + err)

    eD = bas.exp_D_ell_t(D0, h)
    eD_b = [poly_norm1(p) for p in eD]

    def finish_g0(S_arr):
        h0 = [tm2_zero(ds) for _ in range(L + 1)]
        for e in range(L + 1):
            ep = bas.etp_pref[e]
            se = S_arr[e]
            for m in range(e, L + 1):
                c = ep[m]
                hm = h0[m]
                h0[m] = [(hm[u][0] + se[u][0] * c, hm[u][1] + se[u][1] * c)
                         for u in range(ds + 1)]
        g0 = []
        for m in range(L + 1):
            acc = tm2_zero(ds)
            for j in range(m + 1):
                hmj = h0[m - j]
                ej = eD[j]
                ejb = eD_b[j]
                for u in range(ds + 1):
                    pr = tm1_mul_exact_poly(hmj[u], ej, ejb)
                    acc[u] = (acc[u][0] + pr[0], acc[u][1] + pr[1])
            g0.append(acc)
        return g0

    gt = _evolve_casimir_tm2(bas, finish_g0(Sp), D0, h, l, s0, w, 1, ds)
    gs = _evolve_casimir_tm2(bas, finish_g0(Sm), D0, h, l, s0, w, 2, ds)
    if l % 2 == 1:
        gs = [[(-f[0], -f[1]) for f in cell] for cell in gs]
    return gt, gs


# ============================================================================
# Shared Delta-box partitions and caching
# ============================================================================

def make_d_boxes(d_lo: Fraction, d_hi: Fraction, pole: Fraction,
                 ratio_num: int = 7, ratio_den: int = 5) -> list[tuple[Fraction, Fraction]]:
    """Partition [d_lo, d_hi] geometrically with h / (D0 - pole) <= (r-1)/(r+1).

    For r = 7/5: (r-1)/(r+1) = 1/6.
    """
    require(d_lo <= d_hi and d_lo > pole, "invalid make_d_boxes input")
    if d_lo == d_hi:
        return [(d_lo, d_hi)]
    r = Fraction(ratio_num, ratio_den)
    out = []
    cur = d_lo
    while cur < d_hi:
        nxt = pole + (cur - pole) * r
        # Keep denominators tidy by rounding down slightly to a multiple of 1/64 if possible.
        if nxt >= d_hi:
            nxt = d_hi
        else:
            q64 = Fraction(int(nxt * 64), 64)
            if q64 > cur + (cur - pole) * Fraction(1, 5):
                nxt = q64
        out.append((cur, nxt))
        cur = nxt
    return out


# ============================================================================
# Rigorous polynomial / Taylor-model positivity certifiers (branch-and-bound)
# ============================================================================

def _eval_poly_list_x(polys: list[arb_poly], v: arb, x: arb) -> arb:
    """Evaluate sum_p polys[p](v) * x^p by Horner in x."""
    acc = arb(0)
    for p in range(len(polys) - 1, -1, -1):
        acc = acc * x + polys[p](v)
    return acc


def _eval_poly_list_x_dx(polys: list[arb_poly], v: arb, x: arb) -> tuple[arb, arb]:
    """Evaluate (F, dF/dx) for F = sum_p polys[p](v) * x^p."""
    val = arb(0)
    dval = arb(0)
    for p in range(len(polys) - 1, -1, -1):
        dval = dval * x + val
        val = val * x + polys[p](v)
    return val, dval


def _quad1_lb(f1: arb, f2: arb, rv: arb) -> tuple[arb, arb]:
    """Rigorous lower-bound ball for f1*dv + (1/2)*f2*dv^2 on |dv| <= rv,
    plus a nonnegative split-axis error heuristic.

    Uses completing the square when f2 > 0 (clamped to |dv| = rv when |f1| > m*rv),
    and the exact lower endpoint m = f2.lower() when f2 is finite with m <= 0.
    """
    if f1.is_finite() is False or f2.is_finite() is False or rv.is_finite() is False:
        return f1 * (rv * UNIT) + (f2 * (rv * rv) / 2) * ZERO_ONE, arb(0)
    g = f1.abs_upper()
    ru = rv.abs_upper()
    m = f2.lower()
    if is_pos(m):
        if (g > m * ru) is True:
            dlb = -g * ru + (m * ru * ru) / 2
        else:
            dlb = -(g * g) / (2 * m)
        return dlb, dlb.abs_upper()
    if is_nonneg(f2):
        dlb = -g * ru
        return dlb, dlb.abs_upper()
    if m.is_finite() is True and (m <= 0) is True:
        dlb = -g * ru + (m * ru * ru) / 2
        return dlb, dlb.abs_upper()
    return f1 * (rv * UNIT) + (f2 * (rv * rv) / 2) * ZERO_ONE, g * ru + f2.abs_upper() * ru * ru / 2


def _trim_bits() -> int:
    """Precision-scaled exponent for harmless trailing-term folding."""
    return max(80, ctx.prec - 38)


def _prep_vx(tm_list: list[tuple[arb_poly, arb]]):
    """Prepare (polys, dpolys, ddpolys, rem_total) for sum_p tm_list[p](v) * x^p, x in [-1,1]."""
    polys = [tm[0] for tm in tm_list]
    dpolys = [p.derivative() for p in polys]
    ddpolys = [dp.derivative() for dp in dpolys]
    rem = arb(0)
    for _, r in tm_list:
        if r.is_zero() is False:
            rem = rem + r.abs_upper()
    return (polys, dpolys, ddpolys, rem * UNIT)


def certify_scalar_vx(tm_list: list[tuple[arb_poly, arb]],
                      v_lo: Fraction, v_hi: Fraction,
                      x_lo: Fraction, x_hi: Fraction,
                      label: str, max_boxes: int = 20000) -> int:
    """Certify F(v, x) = sum_p tm_list[p](v) x^p > 0 on [v_lo, v_hi] x [x_lo, x_hi]."""
    prep = _prep_vx(tm_list)
    polys, dpolys, ddpolys, rem = prep
    has_x = (len(polys) > 1 and x_lo < x_hi)
    stack = [(v_lo, v_hi, x_lo, x_hi)]
    boxes = 0
    while stack:
        vl, vh, xl, xh = stack.pop()
        boxes += 1
        require(boxes <= max_boxes,
                f"{label}: exceeded max_boxes={max_boxes} at v={fmt_arb_short(q_to_arb(vl))} x={fmt_arb_short(q_to_arb(xl))}")
        vc_q = (vl + vh) * HALF_Q
        rv_q = (vh - vl) * HALF_Q
        xc_q = (xl + xh) * HALF_Q
        rx_q = (xh - xl) * HALF_Q
        vc = q_to_arb(vc_q)
        rv = q_to_arb(rv_q)
        V = vc + rv * UNIT if rv_q > 0 else vc
        xc = q_to_arb(xc_q)
        # Evaluate at x = xc with 2nd-order Taylor in v.
        f0 = _eval_poly_list_x(polys, vc, xc) + rem
        if is_pos(f0) is False:
            raise RuntimeError(
                f"VERIFICATION FAILED: {label} not >0 at v={fmt_arb_short(vc)}, x={fmt_arb_short(xc)}: "
                f"f0={fmt_arb_short(f0)} rem={fmt_arb_short(rem)}"
            )
        # lb encloses a rigorous lower bound on F(v, x) via _quad1_lb.
        if rv_q > 0:
            f1 = _eval_poly_list_x(dpolys, vc, xc)
            f2 = _eval_poly_list_x(ddpolys, V, xc)
            dlb, ev = _quad1_lb(f1, f2, rv)
            lb = f0 + dlb
        else:
            lb = f0
            ev = arb(0)
        if has_x and rx_q > 0:
            rx = q_to_arb(rx_q)
            X = xc + rx * UNIT
            _, dfx = _eval_poly_list_x_dx(polys, V, X)
            lb = lb + dfx * (rx * UNIT)
            ex = ball_mag(dfx) * rx
        else:
            ex = arb(0)
        if is_pos(lb):
            continue
        # Bisect along the axis with larger error contribution.
        if rv_q == 0 and rx_q == 0:
            raise RuntimeError(f"VERIFICATION FAILED: {label} undecided at point v={fmt_arb_short(vc)}, x={fmt_arb_short(xc)}: {fmt_arb_short(lb)}")
        if rx_q > 0 and (rv_q == 0 or abs_upper_gt(ex, ev)):
            stack.append((vl, vh, xl, xc_q))
            stack.append((vl, vh, xc_q, xh))
        else:
            stack.append((vl, vc_q, xl, xh))
            stack.append((vc_q, vh, xl, xh))
    return boxes


def certify_scalar_diag_xx(tm_list: list[tuple[arb_poly, arb]],
                           label: str, max_boxes: int = 10000) -> int:
    """Certify F(x, x) = sum_p tm_list[p](x) x^p > 0 for x in [-1, 1] (sc_eeee eps)."""
    P = arb_poly()
    rem = arb(0)
    xp = arb_poly([arb(1)])
    xmon = arb_poly([arb(0), arb(1)])
    for p, r in tm_list:
        P = P + p * xp
        if r.is_zero() is False:
            rem = rem + r.abs_upper()
        xp = xp * xmon
    return certify_scalar_vx([(P, rem * UNIT)], -ONE_Q, ONE_Q, ZERO_Q, ZERO_Q, label, max_boxes)


def certify_psd2_vse(tm11: list, tm12: list, tm22: list,
                     hs_q: Fraction, he_q: Fraction,
                     v_lo: Fraction, v_hi: Fraction,
                     label: str, max_boxes: int = 40000) -> int:
    """Certify [[M11(v, xs), M12(v, xb)], [M12(v, xb), M22(v, xe)]] > 0 on
    [v_lo, v_hi] x [-1, 1] x [-1, 1], where xb = (hs*xs + he*xe) / (hs + he).
    """
    p11, dp11, ddp11, r11 = _prep_vx(tm11)
    p12, dp12, ddp12, r12 = _prep_vx(tm12)
    p22, dp22, ddp22, r22 = _prep_vx(tm22)
    hsum = hs_q + he_q
    ws = q_to_arb(hs_q / hsum) if hsum > 0 else arb(0)
    we = q_to_arb(he_q / hsum) if hsum > 0 else arb(0)
    sl0, sh0 = (-ONE_Q, ONE_Q) if hs_q > 0 else (ZERO_Q, ZERO_Q)
    el0, eh0 = (-ONE_Q, ONE_Q) if he_q > 0 else (ZERO_Q, ZERO_Q)

    stack = [(v_lo, v_hi, sl0, sh0, el0, eh0)]
    boxes = 0
    while stack:
        vl, vh, sl, sh, el, eh = stack.pop()
        boxes += 1
        require(boxes <= max_boxes,
                f"{label}: exceeded max_boxes={max_boxes} at v={fmt_arb_short(q_to_arb(vl))} s={fmt_arb_short(q_to_arb(sl))} e={fmt_arb_short(q_to_arb(el))}")
        vc_q, rv_q = (vl + vh) * HALF_Q, (vh - vl) * HALF_Q
        sc_q, rs_q = (sl + sh) * HALF_Q, (sh - sl) * HALF_Q
        ec_q, re_q = (el + eh) * HALF_Q, (eh - el) * HALF_Q
        vc, rv = q_to_arb(vc_q), q_to_arb(rv_q)
        sc, rs = q_to_arb(sc_q), q_to_arb(rs_q)
        ec, re_ = q_to_arb(ec_q), q_to_arb(re_q)
        V = vc + rv * UNIT if rv_q > 0 else vc
        bc = ws * sc + we * ec

        # Center values (including constant-in-z TM remainder balls).
        a0 = _eval_poly_list_x(p11, vc, sc) + r11
        b0 = _eval_poly_list_x(p12, vc, bc) + r12
        c0 = _eval_poly_list_x(p22, vc, ec) + r22
        det0 = a0 * c0 - b0 * b0
        if is_pos(a0) is False or is_pos(c0) is False or is_pos(det0) is False:
            raise RuntimeError(
                f"VERIFICATION FAILED: {label} not PD at v={fmt_arb_short(vc)}, s={fmt_arb_short(sc)}, e={fmt_arb_short(ec)}: "
                f"a={fmt_arb_short(a0)} c={fmt_arb_short(c0)} det={fmt_arb_short(det0)}"
            )

        # 2nd-order Taylor in v at (sc, ec) for a, c, and det = a*c - b^2.
        if rv_q > 0:
            a1 = _eval_poly_list_x(dp11, vc, sc)
            b1 = _eval_poly_list_x(dp12, vc, bc)
            c1 = _eval_poly_list_x(dp22, vc, ec)
            aV = _eval_poly_list_x(p11, V, sc) + r11
            bV = _eval_poly_list_x(p12, V, bc) + r12
            cV = _eval_poly_list_x(p22, V, ec) + r22
            a1V = _eval_poly_list_x(dp11, V, sc)
            b1V = _eval_poly_list_x(dp12, V, bc)
            c1V = _eval_poly_list_x(dp22, V, ec)
            a2V = _eval_poly_list_x(ddp11, V, sc)
            b2V = _eval_poly_list_x(ddp12, V, bc)
            c2V = _eval_poly_list_x(ddp22, V, ec)
            da_lb, ea_v = _quad1_lb(a1, a2V, rv)
            a_lb = a0 + da_lb
            det1 = a1 * c0 + a0 * c1 - 2 * b0 * b1
            det2V = a2V * cV + 2 * a1V * c1V + aV * c2V - 2 * b1V * b1V - 2 * bV * b2V
            dd_lb, ev = _quad1_lb(det1, det2V, rv)
            det_lb = det0 + dd_lb
        else:
            a_lb = a0
            det_lb = det0
            ev = arb(0)
            ea_v = arb(0)

        # 1st-order MVT in (xs, xe) at fixed v in V.
        es = arb(0)
        ee = arb(0)
        ea_s = arb(0)
        if rs_q > 0 or re_q > 0:
            S = sc + rs * UNIT if rs_q > 0 else sc
            E = ec + re_ * UNIT if re_q > 0 else ec
            B = ws * S + we * E
            aB, da_s = _eval_poly_list_x_dx(p11, V, S)
            aB = aB + r11
            bB, db_b = _eval_poly_list_x_dx(p12, V, B)
            bB = bB + r12
            cB, dc_e = _eval_poly_list_x_dx(p22, V, E)
            cB = cB + r22
            if rs_q > 0:
                a_lb = a_lb + da_s * (rs * UNIT)
                ea_s = ball_mag(da_s) * rs
                ddet_s = da_s * cB - 2 * bB * (db_b * ws)
                det_lb = det_lb + ddet_s * (rs * UNIT)
                es = ball_mag(ddet_s) * rs
            if re_q > 0:
                ddet_e = aB * dc_e - 2 * bB * (db_b * we)
                det_lb = det_lb + ddet_e * (re_ * UNIT)
                ee = ball_mag(ddet_e) * re_

        if is_pos(a_lb) and is_pos(det_lb):
            continue

        if rv_q == 0 and rs_q == 0 and re_q == 0:
            raise RuntimeError(
                f"VERIFICATION FAILED: {label} undecided at point v={fmt_arb_short(vc)}, s={fmt_arb_short(sc)}, e={fmt_arb_short(ec)}: "
                f"a={fmt_arb_short(a_lb)} det={fmt_arb_short(det_lb)}"
            )
        # If a_lb failed while det_lb passed, split the larger of v and s for a.
        if is_pos(det_lb) and (is_pos(a_lb) is False):
            if rs_q > 0 and (rv_q == 0 or abs_upper_gt(ea_s, ea_v)):
                stack.append((vl, vh, sl, sc_q, el, eh))
                stack.append((vl, vh, sc_q, sh, el, eh))
            elif rv_q > 0:
                stack.append((vl, vc_q, sl, sh, el, eh))
                stack.append((vc_q, vh, sl, sh, el, eh))
            else:
                stack.append((vl, vh, sl, sh, el, ec_q))
                stack.append((vl, vh, sl, sh, ec_q, eh))
            continue
        # Otherwise split largest of (ev, es, ee).
        if rv_q > 0 and (rs_q == 0 or abs_upper_gt(ev, es)) and (re_q == 0 or abs_upper_gt(ev, ee)):
            stack.append((vl, vc_q, sl, sh, el, eh))
            stack.append((vc_q, vh, sl, sh, el, eh))
        elif re_q > 0 and (rs_q == 0 or abs_upper_gt(ee, es)):
            stack.append((vl, vh, sl, sh, el, ec_q))
            stack.append((vl, vh, sl, sh, ec_q, eh))
        elif rs_q > 0:
            stack.append((vl, vh, sl, sc_q, el, eh))
            stack.append((vl, vh, sc_q, sh, el, eh))
        else:
            stack.append((vl, vc_q, sl, sh, el, eh))
            stack.append((vc_q, vh, sl, sh, el, eh))
    return boxes


def _shift_u_tm2_poly(polys_u: list[arb_poly], uc: arb, ru: arb) -> list[arb_poly]:
    """Given [P_0(v), ..., P_d(v)] representing sum P_j(v) u^j, substitute
    u = uc + ru * ut and return [Q_0(v), ..., Q_d(v)] in ut.
    """
    d = len(polys_u) - 1
    if d == 0:
        return [polys_u[0]]
    if uc.is_zero() and (ru - 1).is_zero():
        return list(polys_u)
    # Synthetic Taylor shift by uc:
    cs = list(polys_u)
    for i in range(d):
        for j in range(d - 1, i - 1, -1):
            cs[j] = cs[j] + cs[j + 1] * uc
    rp = arb(1)
    for j in range(1, d + 1):
        rp = rp * ru
        cs[j] = cs[j] * rp
    return cs


def certify_om_vse(grid_pu: list[list[arb_poly]], rem: arb,
                   sc_tile: Fraction, hs_q: Fraction,
                   ec_tile: Fraction, he_q: Fraction,
                   st0_q: Fraction, wt_q: Fraction,
                   v_lo: Fraction, v_hi: Fraction,
                   label: str, max_boxes: int = 40000) -> int:
    """Certify V_-(v, xs, xe) = sum_{p, j} grid_pu[p][j](v) * ut^j * xb^p + rem > 0
    on [v_lo, v_hi] x [-1, 1]^2, where:
      Ds = sc_tile + hs_q * xs, De = ec_tile + he_q * xe,
      xb = (hs_q * xs + he_q * xe) / (hs_q + he_q),
      ut = ((De - Ds)^2 - st0_q) / wt_q in [-1, 1].
    """
    np_ = len(grid_pu)
    dgrid = [[p.derivative() for p in row] for row in grid_pu]
    ddgrid = [[dp.derivative() for dp in row] for row in dgrid]

    hsum = hs_q + he_q
    ws = q_to_arb(hs_q / hsum) if hsum > 0 else arb(0)
    we = q_to_arb(he_q / hsum) if hsum > 0 else arb(0)
    d0 = q_to_arb(ec_tile - sc_tile)
    hs = q_to_arb(hs_q)
    he = q_to_arb(he_q)
    st0 = q_to_arb(st0_q)
    inv_wt = arb(1) / q_to_arb(wt_q) if wt_q > 0 else arb(0)

    def eval_g(G, v: arb, ut: arb, xb: arb) -> arb:
        acc = arb(0)
        for p in range(np_ - 1, -1, -1):
            row = G[p]
            uacc = arb(0)
            for j in range(len(row) - 1, -1, -1):
                uacc = uacc * ut + row[j](v)
            acc = acc * xb + uacc
        return acc

    def eval_g_du_db(v: arb, ut: arb, xb: arb) -> tuple[arb, arb]:
        val = arb(0)
        db = arb(0)
        du = arb(0)
        for p in range(np_ - 1, -1, -1):
            row = grid_pu[p]
            uv = arb(0)
            ud = arb(0)
            for j in range(len(row) - 1, -1, -1):
                ud = ud * ut + uv
                uv = uv * ut + row[j](v)
            db = db * xb + val
            val = val * xb + uv
            du = du * xb + ud
        return du, db

    sl0, sh0 = (-ONE_Q, ONE_Q) if hs_q > 0 else (ZERO_Q, ZERO_Q)
    el0, eh0 = (-ONE_Q, ONE_Q) if he_q > 0 else (ZERO_Q, ZERO_Q)
    stack = [(v_lo, v_hi, sl0, sh0, el0, eh0)]
    boxes = 0
    while stack:
        vl, vh, sl, sh, el, eh = stack.pop()
        boxes += 1
        require(boxes <= max_boxes,
                f"{label}: exceeded max_boxes={max_boxes} at v={fmt_arb_short(q_to_arb(vl))} s={fmt_arb_short(q_to_arb(sl))} e={fmt_arb_short(q_to_arb(el))}")
        vc_q, rv_q = (vl + vh) * HALF_Q, (vh - vl) * HALF_Q
        sc_q, rs_q = (sl + sh) * HALF_Q, (sh - sl) * HALF_Q
        ec_q, re_q = (el + eh) * HALF_Q, (eh - el) * HALF_Q
        vc, rv = q_to_arb(vc_q), q_to_arb(rv_q)
        sc, rs = q_to_arb(sc_q), q_to_arb(rs_q)
        ec, re_ = q_to_arb(ec_q), q_to_arb(re_q)
        V = vc + rv * UNIT if rv_q > 0 else vc
        bc = ws * sc + we * ec
        dc = d0 + he * ec - hs * sc
        utc = (dc * dc - st0) * inv_wt if wt_q > 0 else arb(0)

        f0 = eval_g(grid_pu, vc, utc, bc) + rem
        if is_pos(f0) is False:
            raise RuntimeError(
                f"VERIFICATION FAILED: {label} not >0 at v={fmt_arb_short(vc)}, s={fmt_arb_short(sc)}, e={fmt_arb_short(ec)}: "
                f"f0={fmt_arb_short(f0)} rem={fmt_arb_short(rem)}"
            )
        if rv_q > 0:
            f1 = eval_g(dgrid, vc, utc, bc)
            f2 = eval_g(ddgrid, V, utc, bc)
            dlb, ev = _quad1_lb(f1, f2, rv)
            lb = f0 + dlb
        else:
            lb = f0
            ev = arb(0)

        es = arb(0)
        ee = arb(0)
        if rs_q > 0 or re_q > 0:
            S = sc + rs * UNIT if rs_q > 0 else sc
            E = ec + re_ * UNIT if re_q > 0 else ec
            B = ws * S + we * E
            Ddiff = d0 + he * E - hs * S
            UT = (Ddiff * Ddiff - st0) * inv_wt if wt_q > 0 else arb(0)
            du, db = eval_g_du_db(V, UT, B)
            if rs_q > 0:
                dfs = db * ws - du * (2 * Ddiff * hs * inv_wt)
                lb = lb + dfs * (rs * UNIT)
                es = ball_mag(dfs) * rs
            if re_q > 0:
                dfe = db * we + du * (2 * Ddiff * he * inv_wt)
                lb = lb + dfe * (re_ * UNIT)
                ee = ball_mag(dfe) * re_

        if is_pos(lb):
            continue
        if rv_q == 0 and rs_q == 0 and re_q == 0:
            raise RuntimeError(f"VERIFICATION FAILED: {label} undecided at point: {fmt_arb_short(lb)}")
        # Periodically probe the steepest-descent box corner to fail fast on boundary dips.
        if boxes % 16 == 0:
            vk_q = (vl if (rv_q > 0 and is_pos(f1)) else vh)
            sk_q = (sl if (rs_q > 0 and is_pos(dfs)) else sh)
            ek_q = (el if (re_q > 0 and is_pos(dfe)) else eh)
            vk, sk, ek = q_to_arb(vk_q), q_to_arb(sk_q), q_to_arb(ek_q)
            bk = ws * sk + we * ek
            dk = d0 + he * ek - hs * sk
            utk = (dk * dk - st0) * inv_wt if wt_q > 0 else arb(0)
            fk = eval_g(grid_pu, vk, utk, bk) + rem
            if is_pos(fk) is False:
                raise RuntimeError(
                    f"VERIFICATION FAILED: {label} not >0 at corner v={fmt_arb_short(vk)}, s={fmt_arb_short(sk)}, e={fmt_arb_short(ek)}: "
                    f"fk={fmt_arb_short(fk)} rem={fmt_arb_short(rem)}"
                )
        if rv_q > 0 and (rs_q == 0 or abs_upper_gt(ev, es)) and (re_q == 0 or abs_upper_gt(ev, ee)):
            stack.append((vl, vc_q, sl, sh, el, eh))
            stack.append((vc_q, vh, sl, sh, el, eh))
        elif re_q > 0 and (rs_q == 0 or abs_upper_gt(ee, es)):
            stack.append((vl, vh, sl, sh, el, ec_q))
            stack.append((vl, vh, sl, sh, ec_q, eh))
        elif rs_q > 0:
            stack.append((vl, vh, sl, sc_q, el, eh))
            stack.append((vl, vh, sc_q, sh, el, eh))
        else:
            stack.append((vl, vc_q, sl, sh, el, eh))
            stack.append((vc_q, vh, sl, sh, el, eh))
    return boxes


# ============================================================================
# Tail polynomial certification: (omega, u) in [0, 1]^2, E >= X0
# ============================================================================

def build_tail_poly_oux(bas: Basis, W_list: list[list[arb]], X0: int) -> tuple[list[list[arb_poly]], arb]:
    """Return (T, rem) such that for (omega, u, x) in [0, 1]^2 x [-1, 1],
    E^{-L} <W(x), tail_tb(omega, u)> in sum_p sum_{j=0}^K T[p][j](omega) * u^j * x^p + rem.

    Trailing x^p terms with total sup-norm <= 2^{-_trim_bits()} of the p=0 bound
    (2^{-90} at 128-bit precision) are rigorously folded into rem (since [0, 1]
    is contained in UNIT = [-1, 1]).
    """
    L, K = bas.L, bas.K
    invX = arb(1) / X0
    invXp = [arb(1)]
    for _ in range(L):
        invXp.append(invXp[-1] * invX)
    out = []
    for W in W_list:
        grid = [[arb(0)] * (L + 1) for _ in range(K + 1)]
        for ei, (e, q) in enumerate(bas.eq_list):
            bt = bas.base_tb[ei]
            dot = arb(0)
            for i in range(bas.n_all):
                if W[i].is_zero() is False and bt[i].is_zero() is False:
                    dot += W[i] * bt[i]
            if dot.is_zero():
                continue
            pc = bas.pi_c[q]
            for j in range(q + 1):
                deg_om = L - e - 2 * j
                grid[j][deg_om] += dot * pc[j] * invXp[deg_om]
        out.append([arb_poly(grid[j]) for j in range(K + 1)])
    rem = arb(0)
    if len(out) > 1:
        s0 = sum((poly_norm1(q) for q in out[0]), arb(0)).abs_upper()
        tol = s0 / (arb(2) ** _trim_bits())
        while len(out) > 1:
            bp = sum((poly_norm1(q) for q in out[-1]), arb(0)).abs_upper()
            if (bp <= tol) is True:
                rem = rem + bp
                out.pop()
            else:
                break
    return out, rem * UNIT


def _quad2_lin_lb(fo: arb, fu: arb, foo: arb, fou: arb, fuu: arb,
                  ro: arb, ru: arb) -> tuple[arb, arb, arb]:
    """Rigorous lower-bound ball for
      Q(do, du) = fo*do + fu*du + (1/2)*(foo*do^2 + 2*fou*do*du + fuu*du^2)
    on |do| <= ro, |du| <= ru, plus (eo, eu) split-axis heuristics.

    Combines (a) 2x2 PSD Hessian drop, (b) separable _quad1_lb minus |fou|*ro*ru,
    and (c) exact Schur-complement completion of the square in u (when fuu > 0)
    and in o (when foo > 0), taking whichever valid lower bound is largest.
    """
    if (fo.is_finite() is False or fu.is_finite() is False or foo.is_finite() is False
            or fou.is_finite() is False or fuu.is_finite() is False
            or ro.is_finite() is False or ru.is_finite() is False):
        bad = (fo * (ro * UNIT) + fu * (ru * UNIT) + fou * (ro * ru * UNIT)
               + (foo * (ro * ro) / 2) * ZERO_ONE + (fuu * (ru * ru) / 2) * ZERO_ONE)
        return bad, arb(0), arb(0)
    rou = ro.abs_upper()
    ruu = ru.abs_upper()
    if is_nonneg(foo) and is_nonneg(fuu) and is_nonneg(foo * fuu - fou * fou):
        eo = fo.abs_upper() * rou
        eu = fu.abs_upper() * ruu
        best = -(eo + eu)
    else:
        d1, eo1 = _quad1_lb(fo, foo, ro)
        d2, eu1 = _quad1_lb(fu, fuu, ru)
        em = fou.abs_upper() * rou * ruu
        best = d1 + d2 - em
        eo = eo1 + em / 2
        eu = eu1 + em / 2
    if is_pos(fuu):
        fuu_lo = fuu.lower()
        if is_pos(fuu_lo):
            fu_u = fu.abs_upper()
            fou_u = fou.abs_upper()
            go = fo - (fou * fu) / fuu
            so = foo.lower() - (fou_u * fou_u) / fuu_lo
            do_lb, _ = _quad1_lb(go, so, ro)
            lb_u = -(fu_u * fu_u) / (2 * fuu_lo) + do_lb
            if lb_u.is_finite() is True and (best.is_finite() is False or (lb_u.lower() > best.lower()) is True):
                best = lb_u
    if is_pos(foo):
        foo_lo = foo.lower()
        if is_pos(foo_lo):
            fo_u = fo.abs_upper()
            fou_u = fou.abs_upper()
            gu = fu - (fou * fo) / foo
            su = fuu.lower() - (fou_u * fou_u) / foo_lo
            du_lb, _ = _quad1_lb(gu, su, ru)
            lb_o = -(fo_u * fo_u) / (2 * foo_lo) + du_lb
            if lb_o.is_finite() is True and (best.is_finite() is False or (lb_o.lower() > best.lower()) is True):
                best = lb_o
    return best, eo, eu


def _eval_oux_d1(T, dT, om: arb, u: arb, x: arb) -> tuple[arb, arb, arb]:
    """Return (F, dF/dom, dF/du) at (om, u, x)."""
    f = arb(0)
    fo = arb(0)
    fu = arb(0)
    for p in range(len(T) - 1, -1, -1):
        row = T[p]
        drow = dT[p]
        uv = arb(0)
        ud = arb(0)
        uo = arb(0)
        for j in range(len(row) - 1, -1, -1):
            ud = ud * u + uv
            uv = uv * u + row[j](om)
            uo = uo * u + drow[j](om)
        f = f * x + uv
        fo = fo * x + uo
        fu = fu * x + ud
    return f, fo, fu


def _eval_oux_d2(T, dT, ddT, om: arb, u: arb, x: arb) -> tuple[arb, arb, arb, arb, arb, arb]:
    """Return (F, Fo, Fu, Foo, Fou, Fuu) at (om, u, x)."""
    f = fo = fu = foo = fou = fuu = arb(0)
    for p in range(len(T) - 1, -1, -1):
        row = T[p]
        drow = dT[p]
        ddrow = ddT[p]
        uv = ud = udd = uo = uod = uoo = arb(0)
        for j in range(len(row) - 1, -1, -1):
            udd = udd * u + 2 * ud
            ud = ud * u + uv
            uv = uv * u + row[j](om)
            uod = uod * u + uo
            uo = uo * u + drow[j](om)
            uoo = uoo * u + ddrow[j](om)
        f = f * x + uv
        fo = fo * x + uo
        fu = fu * x + ud
        foo = foo * x + uoo
        fou = fou * x + uod
        fuu = fuu * x + udd
    return f, fo, fu, foo, fou, fuu


def _eval_oux_val_dx(T, om: arb, u: arb, x: arb) -> tuple[arb, arb]:
    """Return (F, dF/dx) at (om, u, x)."""
    f = arb(0)
    fx = arb(0)
    for p in range(len(T) - 1, -1, -1):
        row = T[p]
        uv = arb(0)
        for j in range(len(row) - 1, -1, -1):
            uv = uv * u + row[j](om)
        fx = fx * x + f
        f = f * x + uv
    return f, fx


QUARTER_Q = Fraction(1, 4)


def _binom_shift_mat(n: int, c: arb, r: arb, transpose: bool) -> arb_mat:
    """Return n x n matrix with (i, a) = C(i, a) c^{i-a} r^a for 0 <= a <= i
    (or transposed entry (a, i) when transpose is True).
    """
    cp = [arb(1)]
    rp = [arb(1)]
    for _ in range(n - 1):
        cp.append(cp[-1] * c)
        rp.append(rp[-1] * r)
    z = arb(0)
    flat = [z] * (n * n)
    for i in range(n):
        bc = 1
        for a in range(i + 1):
            val = (cp[i - a] * rp[a]) * bc
            if transpose:
                flat[a * n + i] = val
            else:
                flat[i * n + a] = val
            bc = bc * (i - a) // (a + 1)
    return arb_mat(n, n, flat)


def _oux_dims(T: list[list[arb_poly]]) -> tuple[int, int]:
    require(len(T) >= 1, "empty tail polynomial")
    nu = max((len(row) for row in T), default=1)
    no = max((p.length() for row in T for p in row), default=1)
    return max(1, nu), max(1, no)


def _pack_oux_mats(T: list[list[arb_poly]], nu: int, no: int) -> list[arb_mat]:
    """Pack T[p][j](omega) = sum_i C[p]_{j,i} omega^i into nu x no arb_mat list."""
    z = arb(0)
    mats: list[arb_mat] = []
    for row in T:
        require(len(row) <= nu, "tail polynomial u-degree exceeds nu")
        flat: list[arb] = []
        for j in range(nu):
            cs = row[j].coeffs() if j < len(row) else []
            require(len(cs) <= no, "tail polynomial omega-degree exceeds no")
            flat.extend(cs)
            if len(cs) < no:
                flat.extend([z] * (no - len(cs)))
        mats.append(arb_mat(nu, no, flat))
    return mats


def _shift_oux_mats(mats: list[arb_mat], Mu: arb_mat, Mo: arb_mat,
                    nu: int, no: int) -> list[list[arb_poly]]:
    """Return T_loc enclosing T(oc + ro * s, uc + ru * t, x) via Mu * C * Mo."""
    out: list[list[arb_poly]] = []
    for C in mats:
        R = (Mu * C) * Mo
        require(R.nrows() == nu and R.ncols() == no, "shifted tail matrix shape mismatch")
        out.append([arb_poly(r) for r in R.tolist()])
    return out


def _prep_oux(T: list[list[arb_poly]]) -> tuple:
    dT = [[p.derivative() for p in row] for row in T]
    ddT = [[p.derivative() for p in row] for row in dT]
    return (T, dT, ddT)


def certify_tail_scalar(T: list[list[arb_poly]], rem: arb, has_x: bool,
                        label: str, max_boxes: int = 40000) -> int:
    """Certify T(omega, u, x) + rem > 0 on [0, 1] x [0, 1] x ([-1, 1] if has_x else {0}).

    Whenever a subbox fails to close and either local half-width in (s, t) is
    <= 1/4, T is rigorously re-centered from the original coefficients onto the
    global subbox [gol, goh] x [gul, guh] via the exact binomial-theorem affine
    map (omega, u) = (goc + gro * s, guc + gru * t), (s, t) in [-1, 1]^2.
    """
    nu, no = _oux_dims(T)
    mats = _pack_oux_mats(T, nu, no)
    root = _prep_oux(T)
    xl0, xh0 = (-ONE_Q, ONE_Q) if (has_x and len(T) > 1) else (ZERO_Q, ZERO_Q)
    stack = [(root, ZERO_Q, ONE_Q, ZERO_Q, ONE_Q, xl0, xh0,
              ZERO_Q, ONE_Q, ZERO_Q, ONE_Q)]
    boxes = 0
    while stack:
        cur, ol, oh, ul, uh, xl, xh, gol, goh, gul, guh = stack.pop()
        boxes += 1
        require(boxes <= max_boxes,
                f"{label}: exceeded max_boxes={max_boxes} at o={fmt_arb_short(q_to_arb(gol))} u={fmt_arb_short(q_to_arb(gul))} x={fmt_arb_short(q_to_arb(xl))}")
        Tc, dT, ddT = cur
        oc_q, ro_q = (ol + oh) * HALF_Q, (oh - ol) * HALF_Q
        uc_q, ru_q = (ul + uh) * HALF_Q, (uh - ul) * HALF_Q
        xc_q, rx_q = (xl + xh) * HALF_Q, (xh - xl) * HALF_Q
        oc, ro = q_to_arb(oc_q), q_to_arb(ro_q)
        uc, ru = q_to_arb(uc_q), q_to_arb(ru_q)
        xc, rx = q_to_arb(xc_q), q_to_arb(rx_q)
        O = oc + ro * UNIT
        U = uc + ru * UNIT
        f0, fo, fu = _eval_oux_d1(Tc, dT, oc, uc, xc)
        f0 = f0 + rem
        if is_pos(f0) is False:
            goc_s = fmt_arb_short(q_to_arb((gol + goh) * HALF_Q))
            guc_s = fmt_arb_short(q_to_arb((gul + guh) * HALF_Q))
            raise RuntimeError(
                f"VERIFICATION FAILED: {label} not >0 at o={goc_s}, u={guc_s}, x={fmt_arb_short(xc)}: {fmt_arb_short(f0)}"
            )
        _, _, _, foo, fou, fuu = _eval_oux_d2(Tc, dT, ddT, O, U, xc)
        qlb, eo, eu = _quad2_lin_lb(fo, fu, foo, fou, fuu, ro, ru)
        lb = f0 + qlb
        ex = arb(0)
        if is_pos(lb):
            if rx_q > 0:
                X = xc + rx * UNIT
                _, fx = _eval_oux_val_dx(Tc, O, U, X)
                lb = lb + fx * (rx * UNIT)
                ex = ball_mag(fx) * rx
            if is_pos(lb):
                continue
        if ro_q <= QUARTER_Q or ru_q <= QUARTER_Q:
            require(goh > gol and guh > gul, f"{label}: degenerate tail subbox")
            goc = q_to_arb((gol + goh) * HALF_Q)
            gro = q_to_arb((goh - gol) * HALF_Q)
            guc = q_to_arb((gul + guh) * HALF_Q)
            gru = q_to_arb((guh - gul) * HALF_Q)
            Mu = _binom_shift_mat(nu, guc, gru, True)
            Mo = _binom_shift_mat(no, goc, gro, False)
            cur_new = _prep_oux(_shift_oux_mats(mats, Mu, Mo, nu, no))
            stack.append((cur_new, -ONE_Q, ONE_Q, -ONE_Q, ONE_Q, xl, xh,
                          gol, goh, gul, guh))
            continue
        if rx_q > 0 and abs_upper_gt(ex, eo) and abs_upper_gt(ex, eu):
            X = xc + rx * UNIT
            _, fx0 = _eval_oux_val_dx(Tc, oc, uc, X)
            if abs_upper_gt(ball_mag(fx0) * rx * 4, ex):
                stack.append((cur, ol, oh, ul, uh, xl, xc_q, gol, goh, gul, guh))
                stack.append((cur, ol, oh, ul, uh, xc_q, xh, gol, goh, gul, guh))
                continue
        if abs_upper_gt(eo, eu):
            gom = (gol + goh) * HALF_Q
            stack.append((cur, ol, oc_q, ul, uh, xl, xh, gol, gom, gul, guh))
            stack.append((cur, oc_q, oh, ul, uh, xl, xh, gom, goh, gul, guh))
        else:
            gum = (gul + guh) * HALF_Q
            stack.append((cur, ol, oh, ul, uc_q, xl, xh, gol, goh, gul, gum))
            stack.append((cur, ol, oh, uc_q, uh, xl, xh, gol, goh, gum, guh))
    return boxes


def certify_tail_psd2(T11, r11: arb, T12, r12: arb, T22, r22: arb,
                      hs_q: Fraction, he_q: Fraction,
                      label: str, max_boxes: int = 60000) -> int:
    """Certify [[T11(o,u,xs)+r11, T12(o,u,xb)+r12], [T12(o,u,xb)+r12, T22(o,u,xe)+r22]] > 0
    on [0, 1]^2 x [-1, 1]^2, using the same exact binomial-theorem affine
    re-centering in (omega, u) as certify_tail_scalar.
    """
    nu1, no1 = _oux_dims(T11)
    nu2, no2 = _oux_dims(T12)
    nu3, no3 = _oux_dims(T22)
    nu = max(nu1, nu2, nu3)
    no = max(no1, no2, no3)
    m11 = _pack_oux_mats(T11, nu, no)
    m12 = _pack_oux_mats(T12, nu, no)
    m22 = _pack_oux_mats(T22, nu, no)
    root = (_prep_oux(T11), _prep_oux(T12), _prep_oux(T22))
    hsum = hs_q + he_q
    ws = q_to_arb(hs_q / hsum) if hsum > 0 else arb(0)
    we = q_to_arb(he_q / hsum) if hsum > 0 else arb(0)
    sl0, sh0 = (-ONE_Q, ONE_Q) if hs_q > 0 else (ZERO_Q, ZERO_Q)
    el0, eh0 = (-ONE_Q, ONE_Q) if he_q > 0 else (ZERO_Q, ZERO_Q)
    stack = [(root, ZERO_Q, ONE_Q, ZERO_Q, ONE_Q, sl0, sh0, el0, eh0,
              ZERO_Q, ONE_Q, ZERO_Q, ONE_Q)]
    boxes = 0
    while stack:
        cur, ol, oh, ul, uh, sl, sh, el, eh, gol, goh, gul, guh = stack.pop()
        boxes += 1
        require(boxes <= max_boxes,
                f"{label}: exceeded max_boxes={max_boxes} at o={fmt_arb_short(q_to_arb(gol))} u={fmt_arb_short(q_to_arb(gul))}")
        (c11, d11, dd11), (c12, d12, dd12), (c22, d22, dd22) = cur
        oc_q, ro_q = (ol + oh) * HALF_Q, (oh - ol) * HALF_Q
        uc_q, ru_q = (ul + uh) * HALF_Q, (uh - ul) * HALF_Q
        sc_q, rs_q = (sl + sh) * HALF_Q, (sh - sl) * HALF_Q
        ec_q, re_q = (el + eh) * HALF_Q, (eh - el) * HALF_Q
        oc, ro = q_to_arb(oc_q), q_to_arb(ro_q)
        uc, ru = q_to_arb(uc_q), q_to_arb(ru_q)
        sc, rs = q_to_arb(sc_q), q_to_arb(rs_q)
        ec, re_ = q_to_arb(ec_q), q_to_arb(re_q)
        bc = ws * sc + we * ec
        O = oc + ro * UNIT
        U = uc + ru * UNIT

        a0, ao, au = _eval_oux_d1(c11, d11, oc, uc, sc)
        b0, bo, bu = _eval_oux_d1(c12, d12, oc, uc, bc)
        c0, co, cu = _eval_oux_d1(c22, d22, oc, uc, ec)
        a0, b0, c0 = a0 + r11, b0 + r12, c0 + r22
        det0 = a0 * c0 - b0 * b0
        if is_pos(a0) is False or is_pos(c0) is False or is_pos(det0) is False:
            goc_s = fmt_arb_short(q_to_arb((gol + goh) * HALF_Q))
            guc_s = fmt_arb_short(q_to_arb((gul + guh) * HALF_Q))
            raise RuntimeError(
                f"VERIFICATION FAILED: {label} not PD at o={goc_s}, u={guc_s}, s={fmt_arb_short(sc)}, e={fmt_arb_short(ec)}: "
                f"a={fmt_arb_short(a0)} c={fmt_arb_short(c0)} det={fmt_arb_short(det0)}"
            )
        aB, aoB, auB, aoo, aou, auu = _eval_oux_d2(c11, d11, dd11, O, U, sc)
        bB, boB, buB, boo, bou, buu = _eval_oux_d2(c12, d12, dd12, O, U, bc)
        cB, coB, cuB, coo, cou, cuu = _eval_oux_d2(c22, d22, dd22, O, U, ec)
        aB, bB, cB = aB + r11, bB + r12, cB + r22

        aq, ea_o, ea_u = _quad2_lin_lb(ao, au, aoo, aou, auu, ro, ru)
        a_lb = a0 + aq
        det_o = ao * c0 + a0 * co - 2 * b0 * bo
        det_u = au * c0 + a0 * cu - 2 * b0 * bu
        det_oo = aoo * cB + 2 * aoB * coB + aB * coo - 2 * boB * boB - 2 * bB * boo
        det_uu = auu * cB + 2 * auB * cuB + aB * cuu - 2 * buB * buB - 2 * bB * buu
        det_ou = aou * cB + aoB * cuB + auB * coB + aB * cou - 2 * boB * buB - 2 * bB * bou
        dq, eo, eu = _quad2_lin_lb(det_o, det_u, det_oo, det_ou, det_uu, ro, ru)
        det_lb = det0 + dq
        es = arb(0)
        ee = arb(0)
        ea_s = arb(0)
        checked_se = False
        if is_pos(a_lb) and is_pos(det_lb):
            if rs_q > 0 or re_q > 0:
                checked_se = True
                S = sc + rs * UNIT if rs_q > 0 else sc
                E = ec + re_ * UNIT if re_q > 0 else ec
                B = ws * S + we * E
                aX, da_s = _eval_oux_val_dx(c11, O, U, S)
                bX, db_b = _eval_oux_val_dx(c12, O, U, B)
                cX, dc_e = _eval_oux_val_dx(c22, O, U, E)
                aX, bX, cX = aX + r11, bX + r12, cX + r22
                if rs_q > 0:
                    a_lb = a_lb + da_s * (rs * UNIT)
                    ea_s = ball_mag(da_s) * rs
                    ds_ = da_s * cX - 2 * bX * (db_b * ws)
                    det_lb = det_lb + ds_ * (rs * UNIT)
                    es = ball_mag(ds_) * rs
                if re_q > 0:
                    de_ = aX * dc_e - 2 * bX * (db_b * we)
                    det_lb = det_lb + de_ * (re_ * UNIT)
                    ee = ball_mag(de_) * re_
            if is_pos(a_lb) and is_pos(det_lb):
                continue
        if ro_q <= QUARTER_Q or ru_q <= QUARTER_Q:
            require(goh > gol and guh > gul, f"{label}: degenerate tail subbox")
            goc = q_to_arb((gol + goh) * HALF_Q)
            gro = q_to_arb((goh - gol) * HALF_Q)
            guc = q_to_arb((gul + guh) * HALF_Q)
            gru = q_to_arb((guh - gul) * HALF_Q)
            Mu = _binom_shift_mat(nu, guc, gru, True)
            Mo = _binom_shift_mat(no, goc, gro, False)
            cur_new = (
                _prep_oux(_shift_oux_mats(m11, Mu, Mo, nu, no)),
                _prep_oux(_shift_oux_mats(m12, Mu, Mo, nu, no)),
                _prep_oux(_shift_oux_mats(m22, Mu, Mo, nu, no)),
            )
            stack.append((cur_new, -ONE_Q, ONE_Q, -ONE_Q, ONE_Q, sl, sh, el, eh,
                          gol, goh, gul, guh))
            continue
        a_only = is_pos(det_lb) and (is_pos(a_lb) is False)
        if a_only:
            eo, eu, es, ee = ea_o, ea_u, ea_s, arb(0)
        # Pick largest axis error, suppressing (s, e) splits driven solely by (O, U) width.
        if checked_se and ((rs_q > 0 and abs_upper_gt(es, eo) and abs_upper_gt(es, eu))
                           or (re_q > 0 and abs_upper_gt(ee, eo) and abs_upper_gt(ee, eu))):
            S = sc + rs * UNIT if rs_q > 0 else sc
            E = ec + re_ * UNIT if re_q > 0 else ec
            B = ws * S + we * E
            aP, da_sP = _eval_oux_val_dx(c11, oc, uc, S)
            if a_only:
                if abs_upper_gt(ball_mag(da_sP) * rs * 4, es) is False:
                    es = arb(0)
            else:
                bP, db_bP = _eval_oux_val_dx(c12, oc, uc, B)
                cP, dc_eP = _eval_oux_val_dx(c22, oc, uc, E)
                aP, bP, cP = aP + r11, bP + r12, cP + r22
                if rs_q > 0:
                    dsP = da_sP * cP - 2 * bP * (db_bP * ws)
                    if abs_upper_gt(ball_mag(dsP) * rs * 4, es) is False:
                        es = arb(0)
                if re_q > 0:
                    deP = aP * dc_eP - 2 * bP * (db_bP * we)
                    if abs_upper_gt(ball_mag(deP) * re_ * 4, ee) is False:
                        ee = arb(0)
        best = 0
        bv = eo
        if abs_upper_gt(eu, bv):
            best, bv = 1, eu
        if rs_q > 0 and abs_upper_gt(es, bv):
            best, bv = 2, es
        if re_q > 0 and abs_upper_gt(ee, bv):
            best, bv = 3, ee
        if best == 0:
            gom = (gol + goh) * HALF_Q
            stack.append((cur, ol, oc_q, ul, uh, sl, sh, el, eh, gol, gom, gul, guh))
            stack.append((cur, oc_q, oh, ul, uh, sl, sh, el, eh, gom, goh, gul, guh))
        elif best == 1:
            gum = (gul + guh) * HALF_Q
            stack.append((cur, ol, oh, ul, uc_q, sl, sh, el, eh, gol, goh, gul, gum))
            stack.append((cur, ol, oh, uc_q, uh, sl, sh, el, eh, gol, goh, gum, guh))
        elif best == 2:
            stack.append((cur, ol, oh, ul, uh, sl, sc_q, el, eh, gol, goh, gul, guh))
            stack.append((cur, ol, oh, ul, uh, sc_q, sh, el, eh, gol, goh, gul, guh))
        else:
            stack.append((cur, ol, oh, ul, uh, sl, sh, el, ec_q, gol, goh, gul, guh))
            stack.append((cur, ol, oh, ul, uh, sl, sh, ec_q, eh, gol, goh, gul, guh))
    return boxes


# ============================================================================
# Contraction helpers & isolated (eps, sigma) certification
# ============================================================================

def contract_tm1(W_list: list[list[arb]], g_tb: list,
                 g_bounds: list[arb] | None = None) -> list[tuple[arb_poly, arb]]:
    """Return [<W[p], g_tb>]_{p=0..p_keep} as TM1s, rigorously folding negligible
    trailing x^p terms (for x in [-1, 1]) into out[0]'s remainder ball.
    """
    n_all = len(g_tb)
    p_end = len(W_list)
    rem_fold = arb(0)
    if g_bounds is not None and p_end > 1:
        w0 = W_list[0]
        s0 = sum((w0[i].abs_upper() * g_bounds[i] for i in range(n_all) if w0[i].is_zero() is False), arb(0)).abs_upper()
        tol = s0 / (arb(2) ** _trim_bits())
        while p_end > 1:
            wp = W_list[p_end - 1]
            bp = sum((wp[i].abs_upper() * g_bounds[i] for i in range(n_all) if wp[i].is_zero() is False), arb(0)).abs_upper()
            if (bp <= tol) is True:
                rem_fold = rem_fold + bp
                p_end -= 1
            else:
                break
    out = []
    for p in range(p_end):
        W = W_list[p]
        p_acc = arb_poly()
        r_acc = rem_fold if p == 0 else arb(0)
        for i in range(n_all):
            wi = W[i]
            if wi.is_zero():
                continue
            gp, gr = g_tb[i]
            p_acc = p_acc + gp * wi
            if gr.is_zero() is False:
                r_acc = r_acc + wi.abs_upper() * gr.abs_upper()
        out.append((p_acc, r_acc * UNIT))
    return out


def contract_tm2_pair(W45m: list[list[arb]], W3: list[list[arb]],
                      gt: list, gs: list,
                      uc: arb, ru: arb,
                      meta: tuple[list[arb], list[arb], list[arb], list[arb]] | None = None
                      ) -> tuple[list[list[arb_poly]], arb]:
    """Contract <W45m[p], gt> + <W3[p], gs>, shift u = uc + ru * ut, return (grid_pu, rem).

    Rigorously folds trailing xb^p terms (<= 2^{-85} of p=0 bound) and trailing
    post-shift ut^j terms (<= 2^{-80} of ||grid[0][0]||) into rem for (v, ut, xb) in [-1, 1]^3.
    """
    p_end = len(W45m)
    nu = len(gt[0])
    n_all = len(gt)
    rem = arb(0)
    gt_r = gs_r = None
    if meta is not None:
        gt_b, gs_b, gt_r, gs_r = meta
        if p_end > 1:
            wm0, w30 = W45m[0], W3[0]
            s0 = arb(0)
            for i in range(n_all):
                if wm0[i].is_zero() is False:
                    s0 = s0 + wm0[i].abs_upper() * gt_b[i]
                if w30[i].is_zero() is False:
                    s0 = s0 + w30[i].abs_upper() * gs_b[i]
            tol = s0.abs_upper() / (arb(2) ** max(85, ctx.prec - 43))
            while p_end > 1:
                wmp, w3p = W45m[p_end - 1], W3[p_end - 1]
                bp = arb(0)
                for i in range(n_all):
                    if wmp[i].is_zero() is False:
                        bp = bp + wmp[i].abs_upper() * gt_b[i]
                    if w3p[i].is_zero() is False:
                        bp = bp + w3p[i].abs_upper() * gs_b[i]
                bp = bp.abs_upper()
                if (bp <= tol) is True:
                    rem = rem + bp
                    p_end -= 1
                else:
                    break
    grid = []
    u_tol = arb(0)
    for p in range(p_end):
        wm = W45m[p]
        w3 = W3[p]
        row = [arb_poly() for _ in range(nu)]
        for i in range(n_all):
            wmi = wm[i]
            w3i = w3[i]
            if wmi.is_zero() is False:
                gti = gt[i]
                aw = wmi.abs_upper()
                if gt_r is not None:
                    if gt_r[i].is_zero() is False:
                        rem = rem + aw * gt_r[i]
                    for u in range(nu):
                        row[u] = row[u] + gti[u][0] * wmi
                else:
                    for u in range(nu):
                        gp, gr = gti[u]
                        row[u] = row[u] + gp * wmi
                        if gr.is_zero() is False:
                            rem = rem + aw * gr.abs_upper()
            if w3i.is_zero() is False:
                gsi = gs[i]
                aw = w3i.abs_upper()
                if gs_r is not None:
                    if gs_r[i].is_zero() is False:
                        rem = rem + aw * gs_r[i]
                    for u in range(nu):
                        row[u] = row[u] + gsi[u][0] * w3i
                else:
                    for u in range(nu):
                        gp, gr = gsi[u]
                        row[u] = row[u] + gp * w3i
                        if gr.is_zero() is False:
                            rem = rem + aw * gr.abs_upper()
        srow = _shift_u_tm2_poly(row, uc, ru)
        if p == 0:
            u_tol = poly_norm1(srow[0]) / (arb(2) ** max(80, ctx.prec - 48))
        while len(srow) > 1:
            nj = poly_norm1(srow[-1])
            if (nj <= u_tol) is True:
                rem = rem + nj
                srow.pop()
            else:
                break
        grid.append(srow)
    return grid, rem * UNIT


def _certify_sc_ope_2d(id_poly: arb_poly, tm_e: list,
                       ec_q: Fraction, he_q: Fraction, P_q: Fraction, bas: Basis,
                       xl0: Fraction, xh0: Fraction, label: str,
                       max_boxes: int = 30000) -> int:
    """Certify I(x) + P * (4 r_*)^{ec + he * v} * E_hat(v, x) > 0 on [vl0, vh0] x [xl0, xh0].

    Uses fixed-representative first-order MVT in (v, x), retaining the constant
    remainder ball r_e in the undifferentiated factor E_hat(v, x) of dF/dv.
    """
    require(P_q > ZERO_Q and he_q >= ZERO_Q and -ONE_Q <= xl0 <= xh0 <= ONE_Q,
            f"{label}: invalid OPE parameters")
    pe_p, dpe_p, _, r_e = _prep_vx(tm_e)
    did_poly = id_poly.derivative()
    ec = q_to_arb(ec_q)
    he = q_to_arb(he_q)
    Pa = q_to_arb(P_q)
    l4r = bas.log_4rstar
    vl0, vh0 = (-ONE_Q, ONE_Q) if he_q > 0 else (ZERO_Q, ZERO_Q)
    stack = [(vl0, vh0, xl0, xh0)]
    boxes = 0
    while stack:
        vl, vh, xl, xh = stack.pop()
        boxes += 1
        require(boxes <= max_boxes,
                f"{label}: exceeded max_boxes={max_boxes} at v={fmt_arb_short(q_to_arb(vl))} x={fmt_arb_short(q_to_arb(xl))}")
        vm_q, rv_q = (vl + vh) * HALF_Q, (vh - vl) * HALF_Q
        xm_q, rx_q = (xl + xh) * HALF_Q, (xh - xl) * HALF_Q
        vm, xm = q_to_arb(vm_q), q_to_arb(xm_q)
        pf0 = Pa * ((ec + he * vm) * l4r).exp()
        e0 = _eval_poly_list_x(pe_p, vm, xm) + r_e
        f0 = id_poly(xm) + pf0 * e0
        if is_pos(f0) is False:
            raise RuntimeError(
                f"VERIFICATION FAILED: {label} not >0 at v={fmt_arb_short(vm)}, x={fmt_arb_short(xm)}: {fmt_arb_short(f0)}"
            )
        if rv_q == 0 and rx_q == 0:
            continue
        rv, rx = q_to_arb(rv_q), q_to_arb(rx_q)
        V = vm + rv * UNIT if rv_q > 0 else vm
        X = xm + rx * UNIT if rx_q > 0 else xm
        pf = Pa * ((ec + he * V) * l4r).exp()
        ev, ex = _eval_poly_list_x_dx(pe_p, V, X)
        ev = ev + r_e
        df_v = pf * (l4r * he * ev + _eval_poly_list_x(dpe_p, V, X)) if rv_q > 0 else arb(0)
        df_x = did_poly(X) + pf * ex if rx_q > 0 else arb(0)
        f_enc = f0
        if rv_q > 0:
            f_enc = f_enc + df_v * (rv * UNIT)
        if rx_q > 0:
            f_enc = f_enc + df_x * (rx * UNIT)
        if is_pos(f_enc):
            continue
        ev_m = ball_mag(df_v) * rv if rv_q > 0 else arb(0)
        ex_m = ball_mag(df_x) * rx if rx_q > 0 else arb(0)
        if rv_q > 0 and (rx_q == 0 or abs_upper_gt(ev_m, ex_m)):
            stack.append((vl, vm_q, xl, xh))
            stack.append((vm_q, vh, xl, xh))
        else:
            stack.append((vl, vh, xl, xm_q))
            stack.append((vl, vh, xm_q, xh))
    return boxes


def certify_iso_mixed(bas: Basis, W1, W2, W3, W45p, W45m,
                      s1: Fraction, s2: Fraction, e1: Fraction, e2: Fraction,
                      use_perm: bool, N_rad: int, label: str,
                      r_spec: tuple[bool, Fraction, Fraction, Fraction, Fraction] | None = None) -> int:
    """Certify the isolated (eps, sigma) positivity on [s1, s2] x [e1, e2]."""
    sc_q, hs_q = (s1 + s2) * HALF_Q, (s2 - s1) * HALF_Q
    ec_q, he_q = (e1 + e2) * HALF_Q, (e2 - e1) * HALF_Q
    # Require h_e / e_c <= 1/4 so a single TM1 in xe suffices (since e1 >= 1, e2 < 3).
    # Build g_{De, 0}^{0,0} as TM1 in xe in [-1, 1] (deg_v = 24).
    require(he_q <= ec_q * Fraction(1, 4), f"{label}: tile De too wide for single iso TM1")
    ge = build_block_d0_tm1(bas, e1, e2, 0, N_rad, 24 if he_q > 0 else 0, False)
    m11_e = contract_tm1(W1, ge)    # (xe, xs)
    m12_e = contract_tm1(W45p, ge)  # (xe, xb)
    m22_e = contract_tm1(W2, ge)    # (xe, xe)

    # Build (2 Ds - 1) * (gt, gs) at D = Ds, l = 0, s = d^2 in [(e1-s2)^2, (e2-s1)^2].
    sl_q = (e1 - s2) * (e1 - s2)
    sh_q = (e2 - s1) * (e2 - s1)
    st0_q, wt_q = (sl_q + sh_q) * HALF_Q, (sh_q - sl_q) * HALF_Q
    if wt_q == 0:
        deg_s = 0
    elif wt_q <= Fraction(1, 1000):
        deg_s = 8 if bas.L <= 19 else 10
    elif wt_q <= Fraction(1, 100):
        deg_s = 8 if bas.L <= 15 else 12
    elif wt_q <= Fraction(1, 10):
        deg_s = 10 if bas.L <= 15 else 14
    else:
        deg_s = 16
    deg_vs = 0 if hs_q == 0 else (14 if (hs_q <= Fraction(1, 200) and bas.L <= 15) else (16 if hs_q <= Fraction(1, 1000) else 24))
    gts, gss = build_block_mixed_tm2(
        bas, s1, s2, 0, sl_q, sh_q, N_rad,
        deg_vs, deg_s, True,
    )
    sig_grid, sig_rem = contract_tm2_pair(W45m, W3, gts, gss, arb(0), arb(1))

    if use_perm is False:
        require(r_spec is None, f"{label}: r_spec requires use_perm")
        # Certify M_+(De, 0) > 0 and (2 Ds - 1) V_-(Ds, 0) > 0 separately on [-1, 1]^2.
        b1 = _certify_iso_2d(
            m11_e, m12_e, m22_e, None, arb(0),
            sc_q, hs_q, ec_q, he_q, st0_q, wt_q, bas, f"{label}:iso_eps",
        )
        b2 = _certify_sig_2d(
            sig_grid, sig_rem, sc_q, hs_q, ec_q, he_q, st0_q, wt_q, f"{label}:iso_sig",
        )
        return b1 + b2

    return _certify_iso_2d(
        m11_e, m12_e, m22_e, sig_grid, sig_rem,
        sc_q, hs_q, ec_q, he_q, st0_q, wt_q, bas,
        f"{label}:iso_perm" if r_spec is None else f"{label}:iso_r",
        r_spec=r_spec,
    )


def _eval_sig(grid, xs: arb, ut: arb, xb: arb) -> arb:
    acc = arb(0)
    for p in range(len(grid) - 1, -1, -1):
        row = grid[p]
        ua = arb(0)
        for j in range(len(row) - 1, -1, -1):
            ua = ua * ut + row[j](xs)
        acc = acc * xb + ua
    return acc


def _certify_sig_2d(sig_grid, sig_rem: arb,
                    sc_q: Fraction, hs_q: Fraction, ec_q: Fraction, he_q: Fraction,
                    st0_q: Fraction, wt_q: Fraction, label: str, max_boxes: int = 20000) -> int:
    hsum = hs_q + he_q
    ws = q_to_arb(hs_q / hsum) if hsum > 0 else arb(0)
    we = q_to_arb(he_q / hsum) if hsum > 0 else arb(0)
    d0 = q_to_arb(ec_q - sc_q)
    hs, he = q_to_arb(hs_q), q_to_arb(he_q)
    st0 = q_to_arb(st0_q)
    inv_wt = arb(1) / q_to_arb(wt_q) if wt_q > 0 else arb(0)
    sl0, sh0 = (-ONE_Q, ONE_Q) if hs_q > 0 else (ZERO_Q, ZERO_Q)
    el0, eh0 = (-ONE_Q, ONE_Q) if he_q > 0 else (ZERO_Q, ZERO_Q)
    stack = [(sl0, sh0, el0, eh0)]
    boxes = 0
    while stack:
        sl, sh, el, eh = stack.pop()
        boxes += 1
        require(boxes <= max_boxes,
                f"{label}: exceeded max_boxes={max_boxes} at s={fmt_arb_short(q_to_arb(sl))} e={fmt_arb_short(q_to_arb(el))}")
        sm_q, em_q = (sl + sh) * HALF_Q, (el + eh) * HALF_Q
        sm, em = q_to_arb(sm_q), q_to_arb(em_q)
        bm = ws * sm + we * em
        dm = d0 + he * em - hs * sm
        utm = (dm * dm - st0) * inv_wt if wt_q > 0 else arb(0)
        val0 = _eval_sig(sig_grid, sm, utm, bm) + sig_rem
        if is_pos(val0) is False:
            raise RuntimeError(
                f"VERIFICATION FAILED: {label} not >0 at s={fmt_arb_short(sm)}, e={fmt_arb_short(em)}: {fmt_arb_short(val0)}"
            )
        S = interval_arb(sl, sh)
        E = interval_arb(el, eh)
        B = ws * S + we * E
        Ddiff = d0 + he * E - hs * S
        UT = (Ddiff * Ddiff - st0) * inv_wt if wt_q > 0 else arb(0)
        val = _eval_sig(sig_grid, S, UT, B) + sig_rem
        if is_pos(val):
            continue
        rs_q = sh - sl
        re_q = eh - el
        require(rs_q > 0 or re_q > 0, f"{label}: undecided at point: {fmt_arb_short(val)}")
        if re_q >= rs_q:
            stack.append((sl, sh, el, em_q))
            stack.append((sl, sh, em_q, eh))
        else:
            stack.append((sl, sm_q, el, eh))
            stack.append((sm_q, sh, el, eh))
    return boxes


def _certify_iso_2d(m11_e, m12_e, m22_e, sig_grid, sig_rem: arb,
                    sc_q: Fraction, hs_q: Fraction, ec_q: Fraction, he_q: Fraction,
                    st0_q: Fraction, wt_q: Fraction, bas: Basis,
                    label: str, max_boxes: int = 30000,
                    r_spec: tuple[bool, Fraction, Fraction, Fraction, Fraction] | None = None) -> int:
    """Certify M_iso := (2 Ds - 1) (4r_*)^{De} M_+(De, 0) + [[(4r_*)^{Ds} W_-(Ds, 0), 0], [0, 0]]
    is strictly PD (if r_spec is None), or satisfies q(t) > 0 for all
    t in [r0 + sh(Ds, De), r1 + sh(Ds, De)] via the exact quadratic Bernstein
    (blossom) criterion, where sh(Ds, De) = cs * (Ds - sc) + ce * (De - ec) and:
      - r_spec = (False, r0, r1, cs, ce): q(r) = A + 2 B r + C r^2,
      - r_spec = (True,  u0, u1, 0,  0):  q(u) = C + 2 B u + A u^2.
    """
    p11, dp11, _, r11 = _prep_vx(m11_e)
    p12, dp12, _, r12 = _prep_vx(m12_e)
    p22, dp22, _, r22 = _prep_vx(m22_e)
    hsum = hs_q + he_q
    ws = q_to_arb(hs_q / hsum) if hsum > 0 else arb(0)
    we = q_to_arb(he_q / hsum) if hsum > 0 else arb(0)
    sc0, ec0 = q_to_arb(sc_q), q_to_arb(ec_q)
    hs, he = q_to_arb(hs_q), q_to_arb(he_q)
    d0 = q_to_arb(ec_q - sc_q)
    st0 = q_to_arb(st0_q)
    inv_wt = arb(1) / q_to_arb(wt_q) if wt_q > 0 else arb(0)
    l4r = bas.log_4rstar

    # Derivatives of sig_grid in xs for centered-form determinant enclosure.
    dsig = [[p.derivative() for p in row] for row in sig_grid] if sig_grid is not None else None

    def eval_sig_all(xs: arb, ut: arb, xb: arb) -> tuple[arb, arb, arb, arb]:
        val = ds_v = du_v = db_v = arb(0)
        for p in range(len(sig_grid) - 1, -1, -1):
            row = sig_grid[p]
            drow = dsig[p]
            uv = ud = us = arb(0)
            for j in range(len(row) - 1, -1, -1):
                ud = ud * ut + uv
                uv = uv * ut + row[j](xs)
                us = us * ut + drow[j](xs)
            db_v = db_v * xb + val
            val = val * xb + uv
            du_v = du_v * xb + ud
            ds_v = ds_v * xb + us
        return val + sig_rem, ds_v, du_v, db_v

    def eval_abc(xs: arb, xe: arb):
        xb = ws * xs + we * xe
        a = _eval_poly_list_x(p11, xe, xs) + r11
        b = _eval_poly_list_x(p12, xe, xb) + r12
        c = _eval_poly_list_x(p22, xe, xe) + r22
        if sig_grid is None:
            return a, b, c
        Ds = sc0 + hs * xs
        De = ec0 + he * xe
        pe = (De * l4r).exp() * (2 * Ds - 1)
        ps = (Ds * l4r).exp()
        dd = d0 + he * xe - hs * xs
        ut = (dd * dd - st0) * inv_wt if wt_q > 0 else arb(0)
        sv = _eval_sig(sig_grid, xs, ut, xb) + sig_rem
        return pe * a + ps * sv, pe * b, pe * c

    def eval_abc_grad(xs: arb, xe: arb):
        xb = ws * xs + we * xe
        a, a_x = _eval_poly_list_x_dx(p11, xe, xs)
        a = a + r11
        a_v = _eval_poly_list_x(dp11, xe, xs)
        b, b_x = _eval_poly_list_x_dx(p12, xe, xb)
        b = b + r12
        b_v = _eval_poly_list_x(dp12, xe, xb)
        c, c_x = _eval_poly_list_x_dx(p22, xe, xe)
        c = c + r22
        c_v = _eval_poly_list_x(dp22, xe, xe)
        # Derivatives wrt (xs, xe):
        da_s, da_e = a_x, a_v
        db_s, db_e = b_x * ws, b_v + b_x * we
        dc_s, dc_e = arb(0), c_v + c_x
        if sig_grid is None:
            return a, b, c, da_s, da_e, db_s, db_e, dc_s, dc_e
        Ds = sc0 + hs * xs
        De = ec0 + he * xe
        eDe = (De * l4r).exp()
        fac = 2 * Ds - 1
        pe = eDe * fac
        dpe_s = eDe * (2 * hs)
        dpe_e = pe * (l4r * he)
        ps = (Ds * l4r).exp()
        dps_s = ps * (l4r * hs)
        dd = d0 + he * xe - hs * xs
        ut = (dd * dd - st0) * inv_wt if wt_q > 0 else arb(0)
        sv, sv_s, sv_u, sv_b = eval_sig_all(xs, ut, xb)
        dsv_s = sv_s - sv_u * (2 * dd * hs * inv_wt) + sv_b * ws
        dsv_e = sv_u * (2 * dd * he * inv_wt) + sv_b * we
        A = pe * a + ps * sv
        dA_s = dpe_s * a + pe * da_s + dps_s * sv + ps * dsv_s
        dA_e = dpe_e * a + pe * da_e + ps * dsv_e
        B = pe * b
        dB_s = dpe_s * b + pe * db_s
        dB_e = dpe_e * b + pe * db_e
        C = pe * c
        dC_s = dpe_s * c
        dC_e = dpe_e * c + pe * dc_e
        return A, B, C, dA_s, dA_e, dB_s, dB_e, dC_s, dC_e

    inv_r = False
    r0_a = r1_a = ks = ke = arb(0)
    if r_spec is not None:
        inv_r, r0_q, r1_q, cs_q, ce_q = r_spec
        require(r0_q <= r1_q, f"{label}: invalid r_spec [{r0_q}, {r1_q}]")
        require(inv_r is False or (cs_q == ZERO_Q and ce_q == ZERO_Q),
                f"{label}: inv_r requires zero r_slope")
        r0_a = q_to_arb(r0_q)
        r1_a = q_to_arb(r1_q)
        ks = q_to_arb(cs_q * hs_q)
        ke = q_to_arb(ce_q * he_q)

    sl0, sh0 = (-ONE_Q, ONE_Q) if hs_q > 0 else (ZERO_Q, ZERO_Q)
    el0, eh0 = (-ONE_Q, ONE_Q) if he_q > 0 else (ZERO_Q, ZERO_Q)
    stack = [(sl0, sh0, el0, eh0)]
    boxes = 0
    while stack:
        sl, sh, el, eh = stack.pop()
        boxes += 1
        require(boxes <= max_boxes,
                f"{label}: exceeded max_boxes={max_boxes} at s={fmt_arb_short(q_to_arb(sl))} e={fmt_arb_short(q_to_arb(el))}")
        sc_m, rs_q = (sl + sh) * HALF_Q, (sh - sl) * HALF_Q
        ec_m, re_q = (el + eh) * HALF_Q, (eh - el) * HALF_Q
        sm, em = q_to_arb(sc_m), q_to_arb(ec_m)
        a0, b0, c0 = eval_abc(sm, em)
        if r_spec is not None:
            if inv_r:
                a0, c0 = c0, a0
            sh0 = ks * sm + ke * em
            t0 = r0_a + sh0
            t1 = r1_a + sh0
            bl0 = a0 + (2 * t0) * b0 + (t0 * t0) * c0
            bl1 = a0 + (t0 + t1) * b0 + (t0 * t1) * c0
            bl2 = a0 + (2 * t1) * b0 + (t1 * t1) * c0
            det0 = a0 * c0 - b0 * b0
            if (is_pos(bl0) is False or is_pos(bl2) is False
                    or (is_nonneg(bl1) is False and is_pos(det0) is False)):
                raise RuntimeError(
                    f"VERIFICATION FAILED: {label} blossom not >0 at s={fmt_arb_short(sm)}, e={fmt_arb_short(em)}: "
                    f"b0={fmt_arb_short(bl0)} b1={fmt_arb_short(bl1)} b2={fmt_arb_short(bl2)} det={fmt_arb_short(det0)}"
                )
            if rs_q == 0 and re_q == 0:
                continue
            rs, re_ = q_to_arb(rs_q), q_to_arb(re_q)
            S = sm + rs * UNIT if rs_q > 0 else sm
            E = em + re_ * UNIT if re_q > 0 else em
            A, B, C, dAs, dAe, dBs, dBe, dCs, dCe = eval_abc_grad(S, E)
            if inv_r:
                A, C = C, A
                dAs, dCs = dCs, dAs
                dAe, dCe = dCe, dAe
            shb = ks * S + ke * E
            T0 = r0_a + shb
            T1 = r1_a + shb
            two_T0 = 2 * T0
            two_T1 = 2 * T1
            Tsum = T0 + T1
            T00 = T0 * T0
            T01 = T0 * T1
            T11 = T1 * T1
            g0 = 2 * (B + T0 * C)
            g1 = 2 * B + Tsum * C
            g2 = 2 * (B + T1 * C)
            db0_s = dAs + two_T0 * dBs + T00 * dCs + g0 * ks
            db0_e = dAe + two_T0 * dBe + T00 * dCe + g0 * ke
            db1_s = dAs + Tsum * dBs + T01 * dCs + g1 * ks
            db1_e = dAe + Tsum * dBe + T01 * dCe + g1 * ke
            db2_s = dAs + two_T1 * dBs + T11 * dCs + g2 * ks
            db2_e = dAe + two_T1 * dBe + T11 * dCe + g2 * ke
            bl0_e = bl0 + db0_s * (rs * UNIT) + db0_e * (re_ * UNIT)
            bl1_e = bl1 + db1_s * (rs * UNIT) + db1_e * (re_ * UNIT)
            bl2_e = bl2 + db2_s * (rs * UNIT) + db2_e * (re_ * UNIT)
            ok0 = is_pos(bl0_e)
            ok2 = is_pos(bl2_e)
            ok1 = is_nonneg(bl1_e)
            if ok1 is False:
                dd_s = dAs * C + A * dCs - 2 * B * dBs
                dd_e = dAe * C + A * dCe - 2 * B * dBe
                det_e = det0 + dd_s * (rs * UNIT) + dd_e * (re_ * UNIT)
                ok1 = is_pos(det_e)
            if ok0 and ok2 and ok1:
                continue
            if ok0 is False:
                es = ball_mag(db0_s) * rs if rs_q > 0 else arb(0)
                ee = ball_mag(db0_e) * re_ if re_q > 0 else arb(0)
            elif ok2 is False:
                es = ball_mag(db2_s) * rs if rs_q > 0 else arb(0)
                ee = ball_mag(db2_e) * re_ if re_q > 0 else arb(0)
            else:
                es = ball_mag(db1_s) * rs if rs_q > 0 else arb(0)
                ee = ball_mag(db1_e) * re_ if re_q > 0 else arb(0)
            if re_q > 0 and (rs_q == 0 or abs_upper_gt(ee, es)):
                stack.append((sl, sh, el, ec_m))
                stack.append((sl, sh, ec_m, eh))
            else:
                stack.append((sl, sc_m, el, eh))
                stack.append((sc_m, sh, el, eh))
            continue
        det0 = a0 * c0 - b0 * b0
        if is_pos(a0) is False or is_pos(c0) is False or is_pos(det0) is False:
            raise RuntimeError(
                f"VERIFICATION FAILED: {label} not PD at s={fmt_arb_short(sm)}, e={fmt_arb_short(em)}: "
                f"a={fmt_arb_short(a0)} c={fmt_arb_short(c0)} det={fmt_arb_short(det0)}"
            )
        if rs_q == 0 and re_q == 0:
            require(is_pos(a0) and is_pos(det0), f"{label}: undecided at point")
            continue
        rs, re_ = q_to_arb(rs_q), q_to_arb(re_q)
        S = sm + rs * UNIT if rs_q > 0 else sm
        E = em + re_ * UNIT if re_q > 0 else em
        A, B, C, dAs, dAe, dBs, dBe, dCs, dCe = eval_abc_grad(S, E)
        a_enc = a0 + dAs * (rs * UNIT) + dAe * (re_ * UNIT)
        dd_s = dAs * C + A * dCs - 2 * B * dBs
        dd_e = dAe * C + A * dCe - 2 * B * dBe
        det_enc = det0 + dd_s * (rs * UNIT) + dd_e * (re_ * UNIT)
        if is_pos(a_enc) and is_pos(det_enc):
            continue
        if is_pos(det_enc) and (is_pos(a_enc) is False):
            es = ball_mag(dAs) * rs if rs_q > 0 else arb(0)
            ee = ball_mag(dAe) * re_ if re_q > 0 else arb(0)
        else:
            es = ball_mag(dd_s) * rs if rs_q > 0 else arb(0)
            ee = ball_mag(dd_e) * re_ if re_q > 0 else arb(0)
        if re_q > 0 and (rs_q == 0 or abs_upper_gt(ee, es)):
            stack.append((sl, sh, el, ec_m))
            stack.append((sl, sh, ec_m, eh))
        else:
            stack.append((sl, sc_m, el, eh))
            stack.append((sc_m, sh, el, eh))
    return boxes


# ============================================================================
# Main verifier driver with shared block-model caches
# ============================================================================

def _pack_om_mat(gt: list, gs: list) -> tuple[arb_mat, int, int]:
    """Pack TM2 polynomial parts of (gt, gs) into a (2*n_all, nu*nv) arb_mat.

    Row i stores gt[i][u][0][k] at col u*nv + k; row n_all + i stores gs[i][u][0][k].
    """
    n_all = len(gt)
    require(len(gs) == n_all and n_all > 0, "invalid gt/gs lengths")
    nu = len(gt[0])
    nv = 1
    for cell in gt:
        require(len(cell) == nu, "non-uniform gt u-length")
        for p, _ in cell:
            if p.length() > nv:
                nv = p.length()
    for cell in gs:
        require(len(cell) == nu, "non-uniform gs u-length")
        for p, _ in cell:
            if p.length() > nv:
                nv = p.length()
    ncols = nu * nv
    z = arb(0)
    flat: list[arb] = []
    for arr in (gt, gs):
        for cell in arr:
            for p, _ in cell:
                cs = p.coeffs()
                flat.extend(cs)
                pad = nv - len(cs)
                if pad > 0:
                    flat.extend([z] * pad)
    return arb_mat(2 * n_all, ncols, flat), nu, nv


def contract_tm2_batch(entries: list[dict], gt: list, gs: list,
                       meta: tuple[list[arb], list[arb], list[arb], list[arb]]
                       ) -> list[tuple[list[list[arb_poly]], arb]]:
    """Batched rigorous contraction of <W45m[p], gt> + <W3[p], gs> via arb_mat.

    For each entry in entries, rigorously folds trailing xb^p terms (bounded by
    max(s0 / 2^max(85, prec-43), rem0 / 2^8)) and trailing post-shift ut^j terms
    (bounded by max(||srow[0]|| / 2^max(80, prec-48), rem_t / 2^8)) into the
    entry's remainder ball for all (v, ut, xb) in [-1, 1]^3.
    """
    gt_b, gs_b, gt_r, gs_r = meta
    n_all = len(gt)
    G, nu, nv = _pack_om_mat(gt, gs)
    inv_2_85 = arb(1) / (arb(2) ** max(85, ctx.prec - 43))
    inv_2_80 = arb(1) / (arb(2) ** max(80, ctx.prec - 48))
    inv_256 = arb(1) / 256

    w_flat: list[arb] = []
    spans: list[tuple[int, int, arb]] = []
    row_cur = 0
    for ent in entries:
        W45m = ent["W45m"]
        W3 = ent["W3"]
        W45m_a = ent["W45m_a"]
        W3_a = ent["W3_a"]
        p_end = len(W45m)
        wm0a, w30a = W45m_a[0], W3_a[0]
        s0 = arb(0)
        rem0 = arb(0)
        for i in range(n_all):
            a1 = wm0a[i]
            if a1.is_zero() is False:
                s0 = s0 + a1 * gt_b[i]
                if gt_r[i].is_zero() is False:
                    rem0 = rem0 + a1 * gt_r[i]
            a2 = w30a[i]
            if a2.is_zero() is False:
                s0 = s0 + a2 * gs_b[i]
                if gs_r[i].is_zero() is False:
                    rem0 = rem0 + a2 * gs_r[i]
        tol = s0.abs_upper() * inv_2_85
        rtol = rem0.abs_upper() * inv_256
        if (rtol > tol) is True:
            tol = rtol
        rem = arb(0)
        while p_end > 1:
            wmpa, w3pa = W45m_a[p_end - 1], W3_a[p_end - 1]
            bp = arb(0)
            for i in range(n_all):
                a1 = wmpa[i]
                if a1.is_zero() is False:
                    bp = bp + a1 * gt_b[i]
                a2 = w3pa[i]
                if a2.is_zero() is False:
                    bp = bp + a2 * gs_b[i]
            bp = bp.abs_upper()
            if (bp <= tol) is True:
                rem = rem + bp
                p_end -= 1
            else:
                break
        rem = rem + rem0
        for p in range(p_end):
            w_flat.extend(W45m[p])
            w_flat.extend(W3[p])
            if p >= 1:
                wmpa, w3pa = W45m_a[p], W3_a[p]
                for i in range(n_all):
                    a1 = wmpa[i]
                    if a1.is_zero() is False and gt_r[i].is_zero() is False:
                        rem = rem + a1 * gt_r[i]
                    a2 = w3pa[i]
                    if a2.is_zero() is False and gs_r[i].is_zero() is False:
                        rem = rem + a2 * gs_r[i]
        spans.append((row_cur, p_end, rem))
        row_cur += p_end

    W_mat = arb_mat(row_cur, 2 * n_all, w_flat)
    R = W_mat * G
    require(R.nrows() == row_cur and R.ncols() == nu * nv, "arb_mat product shape mismatch")
    r_rows = R.tolist()

    results: list[tuple[list[list[arb_poly]], arb]] = []
    for ent, (r0, p_end, rem) in zip(entries, spans):
        uc = ent["uc"]
        ru = ent["ru"]
        grid: list[list[arb_poly]] = []
        u_tol = arb(0)
        rem_u_floor = rem.abs_upper() * inv_256
        for p in range(p_end):
            rr = r_rows[r0 + p]
            row = [arb_poly(rr[u * nv:(u + 1) * nv]) for u in range(nu)]
            srow = _shift_u_tm2_poly(row, uc, ru)
            if p == 0:
                u_tol = poly_norm1(srow[0]) * inv_2_80
                if (rem_u_floor > u_tol) is True:
                    u_tol = rem_u_floor
            while len(srow) > 1:
                nj = poly_norm1(srow[-1])
                if (nj <= u_tol) is True:
                    rem = rem + nj
                    srow.pop()
                else:
                    break
            grid.append(srow)
        results.append((grid, rem.abs_upper() * UNIT))
    return results


def _om_deg_s(l: int, deg_s: int) -> int:
    """Spin-dependent Taylor-model degree in s = delta^2 (sound for any >= 0)."""
    if l <= 2:
        return deg_s
    if l <= 6:
        return max(0, deg_s - 2)
    if l <= 12:
        return max(0, deg_s - 4)
    return max(0, deg_s - 6)


class BlockCache:
    def __init__(self, N_rad: int = 64, deg_v: int = 28, deg_s: int = 16) -> None:
        self.N_rad = N_rad
        self.deg_v = deg_v
        self.deg_s = deg_s
        self.bases: dict[int, Basis] = {}
        self.d0_cache: dict[tuple, tuple[list, list[arb]]] = {}
        self.om_built = 0
        # Single shared s = d^2 strip covering [11/50, 1] (subset of [0, 5/4]),
        # with exact-tile fallback if any tile lies outside it.
        self.s_strips: list[tuple[Fraction, Fraction]] = [
            (Fraction(11, 50), ONE_Q),
        ]

    def basis(self, L: int) -> Basis:
        if L not in self.bases:
            need = max(200, self.N_rad + 40, self._n_rad_for(L, False) + 40)
            self.bases[L] = Basis(L, need)
        return self.bases[L]

    def _n_rad_for(self, L: int, is_d0: bool) -> int:
        if L <= 11:
            return self.N_rad
        if L <= 13:
            return max(self.N_rad, 85)
        if L <= 15:
            return max(self.N_rad, 95 if is_d0 is False else 90)
        if L <= 17:
            return max(self.N_rad, 110)
        if L <= 19:
            return max(self.N_rad, 125)
        if L <= 21:
            return max(self.N_rad, 140)
        if L <= 23:
            return max(self.N_rad, 150)
        if L <= 27:
            return max(self.N_rad, 175)
        if L <= 31:
            return max(self.N_rad, 200)
        return max(self.N_rad, 240)

    def _deg_v_for(self, L: int) -> int:
        if L <= 11:
            return self.deg_v
        if L <= 15:
            return max(self.deg_v, 32)
        if L <= 19:
            return max(self.deg_v, 44)
        if L <= 21:
            return max(self.deg_v, 48)
        if L <= 23:
            return max(self.deg_v, 50)
        if L <= 27:
            return max(self.deg_v, 52)
        if L <= 31:
            return max(self.deg_v, 56)
        return max(self.deg_v, 64)

    def get_d0(self, L: int, l: int, d_lo: Fraction, d_hi: Fraction,
               clear_pole: bool) -> tuple[list, list[arb]]:
        key = (L, l, d_lo, d_hi, clear_pole)
        if key not in self.d0_cache:
            n_rad = self._n_rad_for(L, True)
            dv = self._deg_v_for(L)
            g = build_block_d0_tm1(
                self.basis(L), d_lo, d_hi, l, n_rad, dv, clear_pole,
            )
            gb = [tm1_bound(gi) for gi in g]
            self.d0_cache[key] = (g, gb)
        return self.d0_cache[key]

    def pick_s_strip(self, L: int, sl: Fraction, sh: Fraction) -> tuple[Fraction, Fraction]:
        if L >= 13:
            # Narrow shared strips for inner tiles in [0.517, 0.522] x [1.395, 1.435]:
            # ridge [0.517, 0.520] x [1.398, 1.425] has delta^2 in [0.77, 0.83];
            # full inner box has delta^2 in [0.762129, 0.842724] subset [19/25, 17/20].
            if L >= 21 and Fraction(794, 1000) <= sl and sh <= Fraction(804, 1000):
                return (Fraction(794, 1000), Fraction(804, 1000))
            if L >= 17 and Fraction(792, 1000) <= sl and sh <= Fraction(806, 1000):
                return (Fraction(792, 1000), Fraction(806, 1000))
            if L >= 17 and Fraction(79, 100) <= sl and sh <= Fraction(81, 100):
                return (Fraction(79, 100), Fraction(81, 100))
            if Fraction(77, 100) <= sl and sh <= Fraction(83, 100):
                return (Fraction(77, 100), Fraction(83, 100))
            if Fraction(19, 25) <= sl and sh <= Fraction(17, 20):
                return (Fraction(19, 25), Fraction(17, 20))
        for a, b in self.s_strips:
            if a <= sl and sh <= b:
                return (a, b)
        return (sl, sh)

    def build_om(self, L: int, l: int, d_lo: Fraction, d_hi: Fraction,
                 s_lo: Fraction, s_hi: Fraction, clear_pole: bool) -> tuple[list, list, tuple]:
        n_rad = self._n_rad_for(L, False)
        dv = self._deg_v_for(L)
        if s_hi - s_lo <= Fraction(3, 50):
            base_ds = 10
        elif s_hi - s_lo <= Fraction(1, 10):
            base_ds = 12
        else:
            base_ds = self.deg_s
        ds_l = _om_deg_s(l, base_ds) if base_ds >= 14 else base_ds
        gt, gs = build_block_mixed_tm2(
            self.basis(L), d_lo, d_hi, l, s_lo, s_hi, n_rad, dv, ds_l, clear_pole,
        )
        gt_b = [tm2_bound(c) for c in gt]
        gs_b = [tm2_bound(c) for c in gs]
        gt_r = [sum((f[1].abs_upper() for f in c if f[1].is_zero() is False), arb(0)).abs_upper() for c in gt]
        gs_r = [sum((f[1].abs_upper() for f in c if f[1].is_zero() is False), arb(0)).abs_upper() for c in gs]
        self.om_built += 1
        return gt, gs, (gt_b, gs_b, gt_r, gs_r)


def _d0_spin_boxes(l: int, dmin: Fraction, X0: int) -> list[tuple[Fraction, Fraction, bool]]:
    """Standard shared D-boxes covering [dmin, X0] for d = 0."""
    xf = Fraction(X0)
    if dmin >= xf:
        return []
    out = []
    if l == 0:
        if dmin < ONE_Q:
            hi = min(ONE_Q, xf)
            for a, b in make_d_boxes(dmin, hi, ZERO_Q):
                out.append((a, b, True))
            if xf > ONE_Q:
                for a, b in make_d_boxes(ONE_Q, min(Fraction(3), xf), HALF_Q):
                    out.append((a, b, False))
                if xf > Fraction(3):
                    for a, b in make_d_boxes(Fraction(3), xf, HALF_Q):
                        out.append((a, b, False))
        elif dmin < Fraction(3):
            for a, b in make_d_boxes(dmin, min(Fraction(3), xf), HALF_Q):
                out.append((a, b, False))
            if xf > Fraction(3):
                for a, b in make_d_boxes(Fraction(3), xf, HALF_Q):
                    out.append((a, b, False))
        else:
            for a, b in make_d_boxes(dmin, xf, HALF_Q):
                out.append((a, b, False))
    else:
        # For d = 0, l >= 2, n >= 2: nearest pole is tau = 0 (D = l).
        for a, b in make_d_boxes(dmin, xf, Fraction(l)):
            out.append((a, b, False))
    return out


def _om_spin_boxes(l: int, X0: int) -> list[tuple[Fraction, Fraction, bool]]:
    """Standard shared D-boxes covering [dmin, X0] for O_- (l=0: [3, X0]; l>=1: [l+1, X0]).

    Uses geometric ratio r = 3/2 (h / (D0 - pole) <= 1/5). For l >= 1, (tau - 1)
    is cleared on the entire interval [l + 1, X0], so the nearest pole is tau = 0
    (D = l); (tau - 1) > 0 on (l + 1, X0] and tau = 1 decouples when delta != 0.
    """
    xf = Fraction(X0)
    if l == 0:
        return [(a, b, False) for a, b in make_d_boxes(Fraction(3), xf, HALF_Q, 3, 2)]
    return [(a, b, True) for a, b in make_d_boxes(Fraction(l + 1), xf, Fraction(l), 3, 2)]


def _scale_y(y_ints: list[int]) -> list[arb]:
    """Scale integer vector y by an exact positive power of 2 so max|y| in [1/2, 1)."""
    mx = max(abs(v) for v in y_ints)
    require(mx > 0, "zero functional")
    shift = mx.bit_length()
    return [arb(fmpz(v)) / (arb(2) ** shift) for v in y_ints]


def verify_tile_pre(tile: dict, cache: BlockCache) -> tuple[int, dict | None]:
    """Verify an sc_* tile in full, or a mixed_* tile through step 4 (returning its O_- job)."""
    tid = tile["id"]
    mode = tile["mode"]
    L = tile["L"]
    X0 = tile["X0"]
    bas = cache.basis(L)
    y = _scale_y(tile["y"])
    total_boxes = 0
    id_idx = bas.mk_idx[(0, 0)]

    if mode in SC_MODES:
        if mode == "sc_eeee":
            a1, a2 = tile["box"]
            e1, e2 = a1, a2
            is_gap = False
        else:
            a1, a2, e1, e2 = tile["box"]
            is_gap = (mode == "sc_ssss" and e2 == Fraction(3))
        ac_q, ha_q = (a1 + a2) * HALF_Q, (a2 - a1) * HALF_Q
        W1 = bas.dual_tb_poly(y, True, q_to_arb(ac_q), q_to_arb(ha_q))

        # 1. Identity: W1(x)[(0, 0)] > 0 (required except for sc_sse_hi, which checks E > 0 and I + P*E > 0).
        id_poly = arb_poly([W[id_idx] for W in W1])
        xl0, xh0 = (-ONE_Q, ONE_Q) if ha_q > 0 else (ZERO_Q, ZERO_Q)
        if mode != "sc_sse_hi":
            total_boxes += certify_scalar_vx([(id_poly, arb(0))], xl0, xh0, ZERO_Q, ZERO_Q, f"{tid}:id")

        # 2. Tail E >= X0.
        T1, rT1 = build_tail_poly_oux(bas, W1, X0)
        total_boxes += certify_tail_scalar(T1, rT1, ha_q > 0, f"{tid}:tail")

        # 3. Isolated eps (if not a gap tile).
        if mode == "sc_eeee":
            # Split at De = 1 if straddling 1, and ensure h / D0 <= 1/6.
            segs = []
            if a1 < ONE_Q:
                for u, v in make_d_boxes(a1, min(a2, ONE_Q), ZERO_Q):
                    segs.append((u, v, True))
            if a2 > ONE_Q or a1 == ONE_Q:
                lo_ = max(a1, ONE_Q)
                for u, v in make_d_boxes(lo_, a2, HALF_Q):
                    segs.append((u, v, False))
            for u, v, cp in segs:
                uc_q, hu_q = (u + v) * HALF_Q, (v - u) * HALF_Q
                Wu = bas.dual_tb_poly(y, True, q_to_arb(uc_q), q_to_arb(hu_q))
                n_rad = cache._n_rad_for(L, True)
                ge = build_block_d0_tm1(bas, u, v, 0, n_rad, 24 if hu_q > 0 else 0, cp)
                tm_e = contract_tm1(Wu, ge)
                total_boxes += certify_scalar_diag_xx(tm_e, f"{tid}:eps[{u},{v}]")
        elif is_gap is False:
            dv_iso = 28 if L >= 27 else 24
            for u, v, cp in _d0_spin_boxes(0, e1, 3):
                if u > e2 or (u == e2 and e1 < e2):
                    continue
                vv = min(v, e2)
                # Restrict or build directly on [u, vv].
                n_rad = cache._n_rad_for(L, True)
                ge = build_block_d0_tm1(bas, u, vv, 0, n_rad, dv_iso if vv > u else 0, cp)
                tm_e = contract_tm1(W1, ge)
                vl0, vh0 = (-ONE_Q, ONE_Q) if vv > u else (ZERO_Q, ZERO_Q)
                if mode in ("sc_ssss", "sc_sse_hi"):
                    total_boxes += certify_scalar_vx(tm_e, vl0, vh0, xl0, xh0, f"{tid}:eps[{u},{vv}]")
                if mode in SC_OPE_MODES:
                    require(cp is False, f"{tid}: sc OPE requires uncleared eps block (e1 >= 1)")
                    bq_p = tile["bound"]
                    require(bq_p is not None and bq_p > ZERO_Q, f"{tid}: missing OPE bound")
                    total_boxes += _certify_sc_ope_2d(
                        id_poly, tm_e, (u + vv) * HALF_Q, (vv - u) * HALF_Q,
                        bq_p, bas, xl0, xh0, f"{tid}:ope[{u},{vv}]",
                    )

        # 4. Continuum: even l = 0, 2, ..., X0 - 2 (since l >= X0 - 1 => D >= l+1 >= X0).
        for l in range(0, X0 - 1, 2):
            dmin = (e1 if is_gap else Fraction(3)) if l == 0 else Fraction(l + 1)
            for u, v, cp in _d0_spin_boxes(l, dmin, X0):
                g, gb = cache.get_d0(L, l, u, v, cp)
                tm = contract_tm1(W1, g, gb)
                total_boxes += certify_scalar_vx(tm, -ONE_Q, ONE_Q, xl0, xh0, f"{tid}:l{l}[{u},{v}]")
        return total_boxes, None

    # Mixed mode (mixed_perm, mixed_noperm, mixed_r, or mixed_inv_r).
    require(mode in MIXED_MODES, f"{tid}: unexpected mode {mode!r}")
    s1, s2, e1, e2 = tile["box"]
    use_perm = (mode != "mixed_noperm")
    r_spec: tuple[bool, Fraction, Fraction, Fraction, Fraction] | None = None
    if mode == "mixed_r":
        rbq = tile["r_box"]
        rsq = tile["r_slope"]
        require(rbq is not None and rsq is not None, f"{tid}: missing r_box/r_slope")
        r_spec = (False, rbq[0], rbq[1], rsq[0], rsq[1])
    elif mode == "mixed_inv_r":
        rbq = tile["r_box"]
        require(rbq is not None and tile["r_slope"] is None, f"{tid}: invalid r_box/r_slope")
        r_spec = (True, rbq[0], rbq[1], ZERO_Q, ZERO_Q)
    no = bas.n_odd
    sc_q, hs_q = (s1 + s2) * HALF_Q, (s2 - s1) * HALF_Q
    ec_q, he_q = (e1 + e2) * HALF_Q, (e2 - e1) * HALF_Q
    bc_q, hb_q = (sc_q + ec_q) * HALF_Q, (hs_q + he_q) * HALF_Q

    W1 = bas.dual_tb_poly(y[0:no], True, q_to_arb(sc_q), q_to_arb(hs_q))
    W2 = bas.dual_tb_poly(y[no:2 * no], True, q_to_arb(ec_q), q_to_arb(he_q))
    W3 = bas.dual_tb_poly(y[2 * no:3 * no], True, q_to_arb(bc_q), q_to_arb(hb_q))
    W4 = bas.dual_tb_poly(y[3 * no:4 * no], True, q_to_arb(bc_q), q_to_arb(hb_q))
    W5 = bas.dual_tb_poly(y[4 * no:], False, q_to_arb(bc_q), q_to_arb(hb_q))
    W45p = [[(W4[p][i] + W5[p][i]) / 2 for i in range(bas.n_all)] for p in range(len(W4))]
    W45m = [[W4[p][i] - W5[p][i] for i in range(bas.n_all)] for p in range(len(W4))]

    # 1. Identity: Q_1(Ds;0,0) + Q_2(De;0,0) + Q_4(Dbar;0,0) + Q_5(Dbar;0,0) > 0.
    id1 = arb_poly([W[id_idx] for W in W1])
    id2 = arb_poly([W[id_idx] for W in W2])
    id45 = arb_poly([2 * W[id_idx] for W in W45p])
    did1 = id1.derivative()
    did2 = id2.derivative()
    did45 = id45.derivative()
    # Check directly on (xs, xe) in [-1, 1]^2 (direct ball + MVT + bisection).
    hsum = hs_q + he_q
    ws = q_to_arb(hs_q / hsum) if hsum > 0 else arb(0)
    we = q_to_arb(he_q / hsum) if hsum > 0 else arb(0)
    id_stack = [(-ONE_Q if hs_q > 0 else ZERO_Q, ONE_Q if hs_q > 0 else ZERO_Q,
                 -ONE_Q if he_q > 0 else ZERO_Q, ONE_Q if he_q > 0 else ZERO_Q)]
    id_boxes = 0
    while id_stack:
        sl, sh, el, eh = id_stack.pop()
        id_boxes += 1
        total_boxes += 1
        require(id_boxes <= 10000, f"{tid}:id exceeded max_boxes=10000")
        sm_q, em_q = (sl + sh) * HALF_Q, (el + eh) * HALF_Q
        sm, em = q_to_arb(sm_q), q_to_arb(em_q)
        val0 = id1(sm) + id2(em) + id45(ws * sm + we * em)
        require(is_pos(val0), f"{tid}:id not >0 at center: {fmt_arb_short(val0)}")
        S = interval_arb(sl, sh)
        E = interval_arb(el, eh)
        B = ws * S + we * E
        val = id1(S) + id2(E) + id45(B)
        if is_pos(val):
            continue
        d45 = did45(B)
        ds_b = did1(S) + ws * d45
        de_b = did2(E) + we * d45
        if ds_b.is_finite() is True and de_b.is_finite() is True:
            rs = q_to_arb((sh - sl) * HALF_Q)
            re_h = q_to_arb((eh - el) * HALF_Q)
            mvt_lb = val0 - ds_b.abs_upper() * rs - de_b.abs_upper() * re_h
            if is_pos(mvt_lb):
                continue
        require(sh > sl or eh > el, f"{tid}:id undecided at point")
        if eh - el >= sh - sl:
            id_stack.append((sl, sh, el, em_q))
            id_stack.append((sl, sh, em_q, eh))
        else:
            id_stack.append((sl, sm_q, el, eh))
            id_stack.append((sm_q, sh, el, eh))

    # 2. Isolated (eps, sigma).
    n_rad_iso = cache._n_rad_for(L, False)
    total_boxes += certify_iso_mixed(
        bas, W1, W2, W3, W45p, W45m, s1, s2, e1, e2, use_perm, n_rad_iso, tid,
        r_spec=r_spec,
    )

    # 3. Tail E >= X0: P_+ > 0 (2x2), Q_4 - Q_5 + Q_3 > 0, Q_4 - Q_5 - Q_3 > 0.
    T11, r11 = build_tail_poly_oux(bas, W1, X0)
    T12, r12 = build_tail_poly_oux(bas, W45p, X0)
    T22, r22 = build_tail_poly_oux(bas, W2, X0)
    total_boxes += certify_tail_psd2(T11, r11, T12, r12, T22, r22, hs_q, he_q, f"{tid}:T+")
    Wme = [[W45m[p][i] + W3[p][i] for i in range(bas.n_all)] for p in range(len(W45m))]
    Wmo = [[W45m[p][i] - W3[p][i] for i in range(bas.n_all)] for p in range(len(W45m))]
    Tme, rme = build_tail_poly_oux(bas, Wme, X0)
    Tmo, rmo = build_tail_poly_oux(bas, Wmo, X0)
    total_boxes += certify_tail_scalar(Tme, rme, hb_q > 0, f"{tid}:T-e")
    total_boxes += certify_tail_scalar(Tmo, rmo, hb_q > 0, f"{tid}:T-o")

    # 4. O_+ continuum: even l = 0, 2, ..., X0 - 2.
    for l in range(0, X0 - 1, 2):
        dmin = Fraction(3) if l == 0 else Fraction(l + 1)
        for u, v, cp in _d0_spin_boxes(l, dmin, X0):
            g, gb = cache.get_d0(L, l, u, v, cp)
            tm11 = contract_tm1(W1, g, gb)
            tm12 = contract_tm1(W45p, g, gb)
            tm22 = contract_tm1(W2, g, gb)
            total_boxes += certify_psd2_vse(
                tm11, tm12, tm22, hs_q, he_q, -ONE_Q, ONE_Q, f"{tid}:O+l{l}[{u},{v}]",
            )

    # 5. Prepare O_- continuum descriptor (verified in streaming box-outer batches).
    sl_q = (e1 - s2) * (e1 - s2)
    sh_q = (e2 - s1) * (e2 - s1)
    st0_q, wt_q = (sl_q + sh_q) * HALF_Q, (sh_q - sl_q) * HALF_Q
    sa, sb = cache.pick_s_strip(L, sl_q, sh_q)
    require(sa <= sl_q and sh_q <= sb, f"{tid}: s-strip enclosure error")
    s0_q, w_q = (sa + sb) * HALF_Q, (sb - sa) * HALF_Q
    uc = q_to_arb((st0_q - s0_q) / w_q) if w_q > 0 else arb(0)
    ru = q_to_arb(wt_q / w_q) if w_q > 0 else arb(0)
    om_entry = {
        "tid": tid, "group": (L, X0, sa, sb),
        "W45m": W45m, "W3": W3,
        "W45m_a": [[v.abs_upper() for v in row] for row in W45m],
        "W3_a": [[v.abs_upper() for v in row] for row in W3],
        "sc_q": sc_q, "hs_q": hs_q, "ec_q": ec_q, "he_q": he_q,
        "st0_q": st0_q, "wt_q": wt_q, "uc": uc, "ru": ru,
    }
    return total_boxes, om_entry


def verify_om_group(group: tuple[int, int, Fraction, Fraction],
                    entries: list[dict], cache: BlockCache,
                    box_counts: dict[str, int]) -> None:
    """Stream each shared O_- (l, D)-box once across all mixed tiles in group."""
    L, X0, sa, sb = group
    for l in range(0, X0 - 1):
        for u, v, cp in _om_spin_boxes(l, X0):
            gt, gs, meta = cache.build_om(L, l, u, v, sa, sb, cp)
            grids = contract_tm2_batch(entries, gt, gs, meta)
            for ent, (grid_pu, rem) in zip(entries, grids):
                tid = ent["tid"]
                nb = certify_om_vse(
                    grid_pu, rem,
                    ent["sc_q"], ent["hs_q"], ent["ec_q"], ent["he_q"],
                    ent["st0_q"], ent["wt_q"],
                    -ONE_Q, ONE_Q, f"{tid}:O-l{l}[{u},{v}]",
                )
                box_counts[tid] += nb


def verify_tile(tile: dict, cache: BlockCache) -> int:
    """Verify a single tile completely (including O_- for mixed tiles)."""
    nb, om_ent = verify_tile_pre(tile, cache)
    if om_ent is None:
        return nb
    counts = {tile["id"]: nb}
    verify_om_group(om_ent["group"], [om_ent], cache, counts)
    return counts[tile["id"]]


def _tile_prec(tile: dict, base_prec: int) -> int:
    """Working Arb precision for a tile (keeps FLINT 128-bit inline fast path where sufficient)."""
    L = tile["L"]
    mode = tile["mode"]
    if mode in SC_MODES:
        if L <= 23:
            return base_prec
        return max(base_prec, 192)
    if L <= 23:
        return base_prec
    return max(base_prec, 192)


def main() -> int:
    ap = argparse.ArgumentParser(description="Rigorous verifier for PC-10886 block N6.")
    ap.add_argument("--cert", type=Path, default=None, help="Path to certificates.json")
    ap.add_argument("--prec", type=int, default=128, help="Minimum Arb working precision in bits (default 128; auto-raised to >=192 for L > 23)")
    ap.add_argument("--n-rad", type=int, default=64, help="Volterra truncation order for L<=11 (default 64; higher L uses >=85..240)")
    ap.add_argument("--deg-v", type=int, default=28, help="Taylor-model degree in Delta for L<=11 (default 28; higher L uses >=32..64)")
    ap.add_argument("--deg-s", type=int, default=16, help="Base Taylor-model degree in delta^2 for wide strip (default 16)")
    ap.add_argument("--only-tile", type=str, default=None, help="Verify a single tile or comma-separated list (partial run)")
    ap.add_argument("--symbolic-only", action="store_true", help="Run only Stage 1 symbolic checks")
    ap.add_argument("--timing", action="store_true", help="Print wall-clock timings (off by default for deterministic output)")
    args = ap.parse_args()

    require(args.prec >= 128, "precision must be >= 128 bits")
    require(args.n_rad >= 10 and args.deg_v >= 0 and args.deg_s >= 0, "invalid truncation/degree args")
    ctx.threads = 1
    require(ctx.threads == 1, f"failed to set flint.ctx.threads = 1 (got {ctx.threads})")
    ctx.prec = args.prec
    require(
        UNIT.contains(-1) and UNIT.contains(0) and UNIT.contains(1)
        and ZERO_ONE.contains(0) and ZERO_ONE.contains(1),
        "interval constant enclosure check failed",
    )
    t_start = time.monotonic_ns()
    show_t = args.timing is True

    def tsuf(dt_ns: int) -> str:
        return f" ({fmt_ns(dt_ns)})" if show_t else ""

    print(f"python-flint {flint.__version__} | threads={ctx.threads} | base arb prec={ctx.prec} bits | "
          f"N_rad={args.n_rad} deg_v={args.deg_v} deg_s={args.deg_s}")

    t0 = time.monotonic_ns()
    verify_symbolic_identities()
    print(f"[Stage 1] Exact symbolic identities (Casimir, HOR, Volterra, p=3/4, blossom, Schur, OPE): PASS{tsuf(time.monotonic_ns() - t0)}")
    if args.symbolic_only:
        print("PARTIAL RUN (symbolic only)")
        return 0

    cert_path = args.cert if args.cert is not None else (Path(__file__).resolve().parent / "certificates.json")
    raw_bytes = cert_path.read_bytes()
    sha = hashlib.sha256(raw_bytes).hexdigest()
    cert = json.loads(
        raw_bytes.decode("utf-8"),
        parse_float=_reject_json_float,
        parse_constant=_reject_json_float,
        object_pairs_hook=_reject_dup_keys,
    )
    require(isinstance(cert, dict), "certificate root must be a JSON object")
    print(f"Certificate: {cert_path.name} ({len(raw_bytes)} bytes, sha256={sha})")

    t1 = time.monotonic_ns()
    if args.only_tile is None:
        info = verify_coverage(cert)
        W1, W2 = info["W1"], info["W2"]
        Is1, Is2, Ie1, Ie2 = info["inner"]
        print(
            f"[Stage 2] Exact rational coverage: PASS{tsuf(time.monotonic_ns() - t1)} | "
            f"window=[{W1}, {W2}] | eeee=[1/2, {info['eeee_hi']}] | "
            f"inner=({Is1}, {Is2}) x ({Ie1}, {Ie2}) | "
            f"tiles={len(info['tiles'])} (gap={info['n_gap']}, r={info['n_r']}, ope={info['n_ope']}) | "
            f"cells={info['n_cells']} (r_scan={info['n_r_cells']})"
        )
        for sm in info["ope"]:
            r0, r1, p0, p1, q0, q1 = sm["tgt"]
            rd0, rd1, ls0, ls1, le0, le1 = sm["dec"]
            print(
                f"[Stage 2:OPE] {sm['name']}: PASS | "
                f"r=({r0}, {r1}) | r_dec=({rd0}, {rd1}) | "
                f"p_sse=({p0}, {p1}) | lam_sse=({ls0}, {ls1}) | "
                f"p_eee=({q0}, {q1}) | lam_eee=({le0}, {le1}) | "
                f"cells={sm['cells']} (excl={sm['excl']}, r_excl={sm['r_excl']}, "
                f"ope_excl={sm['ope_excl']}, surv={sm['surv']})"
            )
        tiles = info["tiles"]
    else:
        gep = parse_rat(cert.get("gap_eps_prime"), "gap_eps_prime")
        gsp = parse_rat(cert.get("gap_sig_prime"), "gap_sig_prime")
        require(gep == Fraction(3, 1) and gsp == Fraction(3, 1), "expected gaps == 3")
        raw_list = cert.get("tiles")
        require(isinstance(raw_list, list), "tiles must be a list")
        wanted = [w.strip() for w in args.only_tile.split(",") if w.strip()]
        require(len(wanted) > 0 and len(set(wanted)) == len(wanted), "invalid --only-tile list")
        tiles = []
        for wid in wanted:
            matches = [td for td in raw_list if isinstance(td, dict) and td.get("id") == wid]
            require(len(matches) == 1, f"tile {wid!r} expected 1 match, found {len(matches)}")
            tiles.append(_parse_tile(matches[0], 0, gep))

    # Group tiles by working Arb precision so each precision tier has an isolated BlockCache.
    prec_tiers: dict[int, list[dict]] = {}
    for tile in tiles:
        prec_tiers.setdefault(_tile_prec(tile, args.prec), []).append(tile)

    box_counts: dict[str, int] = {}
    pre_times: dict[str, int] = {}
    om_done: set[str] = set()
    total_cached_d0 = 0
    total_built_om = 0
    dt_om = 0
    for tp in sorted(prec_tiers.keys()):
        ctx.prec = tp
        require(ctx.prec == tp and ctx.threads == 1, "Arb context mismatch")
        require(
            UNIT.contains(-1) and UNIT.contains(0) and UNIT.contains(1)
            and ZERO_ONE.contains(0) and ZERO_ONE.contains(1),
            "interval constant enclosure check failed",
        )
        cache = BlockCache(N_rad=args.n_rad, deg_v=args.deg_v, deg_s=args.deg_s)
        om_groups: dict[tuple[int, int, Fraction, Fraction], list[dict]] = {}
        for tile in prec_tiers[tp]:
            tt = time.monotonic_ns()
            nb, om_ent = verify_tile_pre(tile, cache)
            box_counts[tile["id"]] = nb
            pre_times[tile["id"]] = time.monotonic_ns() - tt
            if om_ent is not None:
                om_groups.setdefault(om_ent["group"], []).append(om_ent)
            else:
                om_done.add(tile["id"])
        t_om = time.monotonic_ns()
        for grp, ents in om_groups.items():
            verify_om_group(grp, ents, cache, box_counts)
            for ent in ents:
                om_done.add(ent["tid"])
        dt_om += time.monotonic_ns() - t_om
        total_cached_d0 += len(cache.d0_cache)
        total_built_om += cache.om_built
        del cache

    grand_boxes = 0
    for idx, tile in enumerate(tiles, 1):
        tid = tile["id"]
        require(tid in om_done, f"{tid}: O_- verification did not complete")
        nb = box_counts[tid]
        grand_boxes += nb
        bx_s = ", ".join(str(q) for q in tile["box"])
        rb_s = ""
        if tile["r_box"] is not None:
            rtag = "u" if tile["mode"] == "mixed_inv_r" else "r"
            rb_s = f" {rtag}=[{tile['r_box'][0]}, {tile['r_box'][1]}]"
            rsq = tile["r_slope"]
            if rsq is not None and (rsq[0] != ZERO_Q or rsq[1] != ZERO_Q):
                rb_s += f" slope=[{rsq[0]}, {rsq[1]}]"
        if tile["bound"] is not None:
            rb_s = f"{rb_s} B={tile['bound']}"
        dt_s = f", pre {fmt_ns(pre_times[tid])}" if show_t else ""
        print(
            f"  [{idx:3d}/{len(tiles):3d}] {tid:12s} {tile['mode']:12s} "
            f"L={tile['L']:2d} X0={tile['X0']:2d} [{bx_s}]{rb_s} -> PASS ({nb} boxes{dt_s})",
            flush=True,
        )

    dt_all_ns = time.monotonic_ns() - t_start
    if args.only_tile is not None:
        dt_s = f", {fmt_ns(dt_all_ns)}" if show_t else ""
        print(f"PARTIAL RUN ({len(tiles)} tile(s)): PASS ({grand_boxes} boxes{dt_s})")
        return 0
    el_s = f" | om_batch={fmt_ns(dt_om)} | elapsed={fmt_ns(dt_all_ns)}" if show_t else ""
    print(
        f"[Stage 3] All {len(tiles)} tiles certified | total_boxes={grand_boxes} | "
        f"cached_d0={total_cached_d0} built_om={total_built_om}{el_s}"
    )
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
