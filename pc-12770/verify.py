#!/usr/bin/env python3
"""Standalone offline verification script for PC-12770 (partial result).

Uses only the Python standard library (sys), SymPy (exact symbolic and rational
algebra), and python-flint (arb/acb rigorous ball arithmetic). All user-level
inputs are exact integers, rationals, or decimal strings passed to
arb/fmpq/Rational; no user-level IEEE-754 floats or uncertified quadrature are
used in any check. (SymPy may perform internal heuristic steps inside
simplify/series, so algebraic identities are checked by exact canonical
cancellation or paired with rigorous arb ball arithmetic where applicable.)
"""

from __future__ import annotations

import sys

import flint
from flint import acb, arb, ctx, fmpq
import sympy as sp
from sympy import (
    Integer,
    Matrix,
    Poly,
    Rational,
    apart,
    cancel,
    diff,
    expand,
    eye,
    factor,
    factorial,
    gamma,
    log,
    pi,
    series,
    simplify,
    sqrt,
    symbols,
)

CHECKS_PASSED = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean guard (never relies on assert or truthiness)."""
    global CHECKS_PASSED
    if type(cond) is not bool or cond is False:
        raise RuntimeError(f"Verification check did not hold: {msg}")
    CHECKS_PASSED += 1


def req_zero(expr: sp.Expr, msg: str) -> None:
    """Require an exact SymPy expression to vanish identically."""
    require(bool(expr == 0) and expr == Integer(0), f"{msg}: got {expr}")


def req_fin(x: arb, msg: str) -> None:
    """Require an arb ball to be finite."""
    require(x.is_finite(), f"{msg}: non-finite arb {x}")


def req_lt(a: arb, b: arb, msg: str) -> None:
    """Require strict certified inequality a < b on finite arb balls."""
    req_fin(a, msg + " (lhs)")
    req_fin(b, msg + " (rhs)")
    require(a < b, f"{msg}: {a.str(12)} vs {b.str(12)}")


def req_in(x: arb, lo: str, hi: str, msg: str) -> None:
    """Require certified enclosure arb(lo) < x < arb(hi)."""
    req_lt(arb(lo), x, f"{msg} lower bound {lo}")
    req_lt(x, arb(hi), f"{msg} upper bound {hi}")


def aq(p: int, q: int = 1) -> arb:
    """Exact rational converted to an arb ball without float intermediates."""
    return arb(fmpq(p, q))


def rq(p: int, q: int = 1) -> sp.Rational:
    """Exact SymPy rational."""
    return Rational(p, q)


def tadd(a: list[arb], b: list[arb]) -> list[arb]:
    return [x + y for x, y in zip(a, b)]


def tsub(a: list[arb], b: list[arb]) -> list[arb]:
    return [x - y for x, y in zip(a, b)]


def tscale(c: arb, a: list[arb]) -> list[arb]:
    return [c * x for x in a]


def tmul(a: list[arb], b: list[arb]) -> list[arb]:
    n = len(a)
    return [sum((a[i] * b[k - i] for i in range(k + 1)), arb(0)) for k in range(n)]


def tdiv(a: list[arb], b: list[arb]) -> list[arb]:
    n = len(a)
    out: list[arb] = []
    for k in range(n):
        s = a[k] - sum((b[i] * out[k - i] for i in range(1, k + 1)), arb(0))
        out.append(s / b[0])
    return out


def tsqrt(a: list[arb]) -> list[arb]:
    n = len(a)
    out = [a[0].sqrt()]
    two_r0 = 2 * out[0]
    for k in range(1, n):
        s = a[k] - sum((out[i] * out[k - i] for i in range(1, k)), arb(0))
        out.append(s / two_r0)
    return out


def texp(a: list[arb]) -> list[arb]:
    n = len(a)
    out = [a[0].exp()]
    for k in range(1, n):
        s = sum((i * a[i] * out[k - i] for i in range(1, k + 1)), arb(0))
        out.append(s / k)
    return out


def tsincos(a: list[arb]) -> tuple[list[arb], list[arb]]:
    n = len(a)
    sn = [a[0].sin()]
    cs = [a[0].cos()]
    for k in range(1, n):
        ds = sum((i * a[i] * cs[k - i] for i in range(1, k + 1)), arb(0))
        dc = -sum((i * a[i] * sn[k - i] for i in range(1, k + 1)), arb(0))
        sn.append(ds / k)
        cs.append(dc / k)
    return sn, cs


def tpow_rat(a: list[arb], p: int, q: int) -> list[arb]:
    """Taylor series of a(s)^(p/q) for a[0] > 0."""
    n = len(a)
    alpha = aq(p, q)
    out = [(alpha * a[0].log()).exp()]
    for k in range(1, n):
        s = sum(
            (((alpha + 1) * i - k) * a[i] * out[k - i] for i in range(1, k + 1)),
            arb(0),
        )
        out.append(s / (k * a[0]))
    return out


def taylor_integrate(fn, a: arb, b: arb, n_sub: int, order: int = 5) -> arb:
    """Certified 1D integral of C^(order-1) fn on [a, b] (order odd, >= 3).

    fn(x, n) returns [f(x), f'(x)/1!, ..., f^(n-1)(x)/(n-1)!].
    Uses even-order Taylor expansion at each midpoint m with Lagrange remainder
    (2 r^order / order) * c_{order-1}([a_i, b_i]), since s^(order-1) >= 0.
    """
    require(order >= 3 and order % 2 == 1, "order must be odd >= 3")
    h = (b - a) / n_sub
    r = h / 2
    acc = arb(0)
    for i in range(n_sub):
        lo = a + i * h
        hi = lo + h
        xm = (lo + hi) / 2
        xb = lo.union(hi)
        cm = fn(xm, order - 1)
        cb = fn(xb, order)
        term = arb(0)
        for k in range(0, order - 1, 2):
            term += 2 * (r ** (k + 1)) * cm[k] / (k + 1)
        term += 2 * (r ** order) * cb[order - 1] / order
        acc += term
    return acc


def verify_prop1() -> None:
    """Section 1 / Proposition 1: Fermi Hamiltonian and exact P(X) matching."""
    print("=== Section 1: Proposition 1 (Fermi Hamiltonian & EFT matching) ===")
    y, m, c2, c3, g3, dX, y1, y2 = symbols("y m c2 c3 g3 dX y1 y2", real=True)
    up, piu, gu2, yp, gy2, eta = symbols("up piu gu2 yp gy2 eta", real=True)
    F = sp.Function("F")(y)
    U = sp.Function("U")(y)

    # Exact Legendre transform of L/(a^3 dot_sigma_0^2) with pi_u = F^2(1+u') - 1.
    L_norm = (
        rq(1, 2) * F**2 * ((1 + up) ** 2 - gu2)
        + (yp**2 - gy2) / (2 * eta**2)
        - (rq(1, 2) - 1 / (2 * F**2) + U / eta**2)
    )
    up_sol = (1 + piu) / F**2 - 1
    H_norm = simplify(
        ((1 + piu) * (1 + up_sol) + yp**2 / eta**2 - L_norm.subs(up, up_sol))
    )
    H_expected = (
        rq(1, 2)
        + piu
        + piu**2 / (2 * F**2)
        + piu * (1 / F**2 - 1)
        + rq(1, 2) * F**2 * gu2
        + (yp**2 + gy2 + 2 * U) / (2 * eta**2)
    )
    req_zero(simplify(H_norm - H_expected), "Prop 1 exact Hamiltonian")

    # Exact P(X) matching in Fermi coordinates (H = dot_sigma_0 = eta_perp = 1).
    F2 = 1 + 2 * y + c2 * y**2 + c3 * y**3 / 3
    V = series(rq(1, 2) - 1 / (2 * F2) + m * y**2 / 2 + g3 * y**3 / 6, y, 0, 4).removeO()
    ys = y1 * dX + y2 * dX**2
    eq = expand(
        series(
            diff(V, y).subs(y, ys) - diff(F2, y).subs(y, ys) * (rq(1, 2) + dX),
            dX,
            0,
            3,
        ).removeO()
    )
    s1 = sp.solve(eq.coeff(dX, 1), y1)[0]
    s2 = sp.solve(eq.coeff(dX, 2).subs(y1, s1), y2)[0]
    P = expand(
        series(
            (F2.subs(y, ys) * (rq(1, 2) + dX) - V.subs(y, ys)).subs({y1: s1, y2: s2}),
            dX,
            0,
            4,
        ).removeO()
    )
    PX, PXX, PXXX = P.coeff(dX, 1), 2 * P.coeff(dX, 2), 6 * P.coeff(dX, 3)
    X0 = rq(1, 2)
    cs2 = cancel(PX / (PX + 2 * X0 * PXX))
    req_zero(cancel(cs2 - (m - 4) / m), "Prop 1 c_s^2 = (m-4)/m")
    req_zero(cancel((1 - 1 / cs2) - 4 / (4 - m)), "Prop 1 gamma = 4/(4-m)")

    dz, gz2 = symbols("dz gz2", real=True)
    dXz = -dz + dz**2 / 2 - gz2 / 2
    Pz = expand(PX * dXz + PXX * dXz**2 / 2 + PXXX * dXz**3 / 6)
    req_zero(
        cancel(Pz.coeff(gz2).coeff(dz, 1) - rq(1, 2) * (1 / cs2 - 1)),
        "Prop 1 dot_zeta (grad zeta)^2 coeff",
    )
    A_px = cancel(Pz.subs(gz2, 0).coeff(dz, 3) / (rq(1, 2) * (1 / cs2 - 1) / cs2))
    A_formula = -1 + 2 * (2 - c2) / (m - 4) + 2 * g3 / (3 * m * (m - 4))
    req_zero(cancel(A_px - A_formula), "Prop 1 A formula")
    req_zero(cancel(A_formula.subs({c2: 2, g3: 0}) + 1), "Prop 1 A=-1 on H^2, g3=0")
    req_zero(
        cancel(A_formula.subs(g3, 3 * m * (c2 - 2)) + 1),
        "Prop 1 A=-1 locus g3=3m(c2-2)",
    )
    req_zero(
        cancel(A_formula.subs({m: 2, c2: 2, g3: -4}) + rq(1, 3)),
        "Prop 1 hyperinflation A=-1/3",
    )

    # Check against 1907.10403v2 Eq. (4.15).
    b = series(log(F2) / 2, y, 0, 4).removeO()
    Rfs_y = -2 * (diff(b, y) ** 2 + diff(b, y, 2))
    Rfs = Rfs_y.subs(y, 0)
    Rfs_s = -diff(Rfs_y, y).subs(y, 0)
    Vppp = diff(V, y, 3).subs(y, 0)
    ms2 = m - 4
    A_415 = (
        -rq(1, 2) * (1 + cs2)
        + rq(2, 3) * (1 + 2 * cs2) * (rq(1, 2) * Rfs) / ms2
        - rq(1, 6) * (1 - cs2) * ((-Vppp) / ms2 + (rq(1, 2) * Rfs_s) / ms2)
    )
    req_zero(cancel(A_415 - A_formula), "Prop 1 matches 1907.10403v2 Eq. (4.15)")

    # Check 1907.10403v2 Eq. (4.35) for general (b0, b', b'', b''', V', V'', V''').
    b0, bp, bpp, bppp, Vp, Vpp, Vppp_g = symbols("b0 bp bpp bppp Vp Vpp Vppp_g")
    bg = b0 + bp * y + bpp * y**2 / 2 + bppp * y**3 / 6
    F2g = series(sp.exp(2 * bg), y, 0, 4).removeO()
    Vg = Vp * y + Vpp * y**2 / 2 + Vppp_g * y**3 / 6
    X0g = Vp / (2 * bp * sp.exp(2 * b0))
    eqg = expand(
        series(
            diff(Vg, y).subs(y, ys) - diff(F2g, y).subs(y, ys) * (X0g + dX),
            dX,
            0,
            3,
        ).removeO()
    )
    sg1 = sp.solve(eqg.coeff(dX, 1), y1)[0]
    sg2 = sp.solve(eqg.coeff(dX, 2).subs(y1, sg1), y2)[0]
    Pg = expand(
        series(
            (F2g.subs(y, ys) * (X0g + dX) - Vg.subs(y, ys)).subs({y1: sg1, y2: sg2}),
            dX,
            0,
            4,
        ).removeO()
    )
    PXg, PXXg, PXXXg = Pg.coeff(dX, 1), 2 * Pg.coeff(dX, 2), 6 * Pg.coeff(dX, 3)
    Sig = X0g * PXg + 2 * X0g**2 * PXXg
    lam_g = X0g**2 * PXXg + rq(2, 3) * X0g**3 * PXXXg
    rhs_435 = (
        -2
        * bp**2
        * Vp
        * (
            3 * bpp**2 * Vp**2
            + 4 * bp**4 * Vp**2
            + bp**2 * (2 * Vppp_g * Vp - 3 * Vpp**2)
            - 2 * bppp * bp * Vp**2
        )
        / (
            3
            * (2 * bp**2 * Vp + bpp * Vp - bp * Vpp) ** 2
            * (2 * bp**2 * Vp - bpp * Vp + bp * Vpp)
        )
    )
    req_zero(cancel(rhs_435 - lam_g / Sig), "1907.10403v2 Eq. (4.35) RHS = lam/Sigma")
    Sig0 = X0 * PX + 2 * X0**2 * PXX
    lam0 = X0**2 * PXX + rq(2, 3) * X0**3 * PXXX
    req_zero(
        cancel(2 * lam0 / Sig0 + (1 / cs2 - 1) * A_px),
        "2 lam/Sigma = -(1/c_s^2 - 1) A",
    )
    req_zero(
        expand(series(sp.exp(2 * y + y**2), y, 0, 4).removeO() - (1 + 2 * y + 3 * y**2 + rq(10, 3) * y**3)),
        "Prop 1 exp(y+y^2/2) c2=3, c3=10",
    )
    req_zero(
        expand(series((1 - y) ** (-2), y, 0, 4).removeO() - (1 + 2 * y + 3 * y**2 + 4 * y**3)),
        "Prop 1 (1-y)^-1 c2=3, c3=12",
    )
    print("  PASS: Hamiltonian, A_formula, Eq. (4.15), and Eq. (4.35) factor-of-2.")


def _wth_taylor(y: list[arb]) -> list[arb]:
    """Taylor series of W_TH(y) = 3 (sin y - y cos y) / y^3 for y[0] >= 0.

    For y[0] < 1 (with y = [y0, c, 0, ...], |c| <= 1), uses the exact power
    series 3 sum_{j>=0} (-1)^j y^(2j) / ((2j+1)!(2j+3)) to avoid cancellation.
    """
    n = len(y)
    if y[0] < arb(1):
        y2 = tmul(y, y)
        yp = [arb(1)] + [arb(0)] * (n - 1)
        acc = [arb(0)] * n
        fac = arb(1)  # (2j + 1)!
        j_max = 12
        for j in range(j_max):
            cf = arb(3) / (fac * (2 * j + 3))
            if j % 2 == 1:
                cf = -cf
            acc = tadd(acc, tscale(cf, yp))
            yp = tmul(yp, y2)
            fac = fac * (2 * j + 2) * (2 * j + 3)
        # For |y0| <= 1 and |c| <= 1, |d^k/ds^k (y^(2j)) / k!| <= C(2j, k) <= 4^j.
        # Tail sum_{j>=12} 3 * 4^j / ((2j+1)!(2j+3)) <= 6 * 4^12 / 25!.
        rem = arb(6) * (arb(4) ** j_max) / fac
        rb = (-rem).union(rem)
        return [acc[k] + rb for k in range(n)]
    sn, cs = tsincos(y)
    num = tscale(arb(3), tsub(sn, tmul(y, cs)))
    y3 = tmul(y, tmul(y, y))
    return tdiv(num, y3)


def verify_thm1() -> dict[str, arb]:
    """Section 2 / Theorem 1: Universal one-loop-to-tail bounds."""
    print("\n=== Section 2: Theorem 1 (One-loop-to-tail bounds) ===")
    # 1. Exact Laurent-Massart Legendre transform and inversion.
    v, c, nu, L, lam = symbols("v c nu L lam", positive=True)
    psi = lam * nu - v * lam**2 / (2 * (1 - c * lam))
    w_opt = 1 / sqrt(1 + 2 * c * nu / v)
    lam_opt = (1 - w_opt) / c
    I_star = v / (2 * c**2) * (sqrt(1 + 2 * c * nu / v) - 1) ** 2
    req_zero(simplify(diff(psi, lam).subs(lam, lam_opt)), "Thm 1a stationarity")
    req_zero(simplify(psi.subs(lam, lam_opt) - I_star), "Thm 1a I_*(nu)")
    nu_L = sqrt(2 * v * L) + c * L
    req_zero(
        simplify(1 + 2 * c * nu_L / v - (1 + c * sqrt(2 * L / v)) ** 2),
        "Thm 1a inversion nu(L)",
    )
    # Also check Bihari-LaSalle Riccati ODE y' = a y^2, y(0) = nu0.
    al, nu0 = symbols("al nu0", positive=True)
    y_vol = nu0 / (1 - al * nu0)
    req_zero(cancel(diff(y_vol, al) - y_vol**2), "Thm 1c Riccati ODE")
    # Banach fixed-point y = nu0 + al y^2.
    y_ban = (1 - sqrt(1 - 4 * al * nu0)) / (2 * al)
    req_zero(simplify(y_ban - (nu0 + al * y_ban**2)), "Thm 1c Banach fixed point")

    # 2. Window-independent Minkowski constant 5 / (4 sqrt(2 ln 2 - 1)).
    C5_0 = 3 * (2 * log(2) - 1) / 800
    c_mink_sq = cancel(rq(3, 16) ** 2 / (6 * C5_0))
    req_zero(
        cancel(c_mink_sq - rq(25, 16) / (2 * log(2) - 1)),
        "Thm 1b Minkowski constant squared",
    )
    ln2 = arb(2).log()
    c_mink = arb(5) / (4 * (2 * ln2 - 1).sqrt())
    x_cross = aq(25, 8) / (2 * ln2 - 1)
    req_in(c_mink, "2.011179", "2.011180", "c_mink")
    req_in(x_cross, "8.0896", "8.0897", "x_cross")
    print(f"  c_mink = {c_mink.str(10)}, x_cross = {x_cross.str(10)}")

    # 3. Certified sigma_0^2 for flat P_zeta = 1 (2310.19857v1 Eqs. 3.29-3.31).
    inv_s3 = arb(1) / arb(3).sqrt()
    pref = aq(16, 81)

    def th_t_fn(k0: arb, n: int) -> list[arb]:
        k = [k0, arb(1)] + [arb(0)] * (n - 2)
        w1 = _wth_taylor(k)
        w2 = _wth_taylor(tscale(inv_s3, k))
        k3 = tmul(k, tmul(k, k))
        return tmul(k3, tmul(tmul(w1, w1), tmul(w2, w2)))

    def g_t_fn(k0: arb, n: int) -> list[arb]:
        k = [k0, arb(1)] + [arb(0)] * (n - 2)
        w2 = _wth_taylor(tscale(inv_s3, k))
        k2 = tmul(k, k)
        k3 = tmul(k, k2)
        ek = texp(tscale(arb(-1), k2))
        return tmul(k3, tmul(ek, tmul(w2, w2)))

    # TH+T: [0, 1/100] + [1/100, 1] + [1, 10] + [10, 60] + [60, inf).
    k_lo = aq(1, 100)
    k_hi = arb(60)
    tail_lo = arb(0).union(pref * k_lo**4 / 4)
    # Use log-spaced t = ln k on [1/100, 1] via small k-steps with high order.
    i_th_1 = taylor_integrate(th_t_fn, k_lo, aq(1, 10), 40, order=5)
    i_th_2 = taylor_integrate(th_t_fn, aq(1, 10), arb(1), 60, order=5)
    i_th_3 = taylor_integrate(th_t_fn, arb(1), arb(10), 200, order=7)
    i_th_4 = taylor_integrate(th_t_fn, arb(10), k_hi, 300, order=7)
    # |W_TH(y)| <= 3(1 + 1/y)/y^2 => tail <= 36 (1+1/K)^2 (1+sqrt(3)/K)^2 / K^4.
    tail_hi_ub = (
        arb(36)
        * (1 + 1 / k_hi) ** 2
        * (1 + arb(3).sqrt() / k_hi) ** 2
        / k_hi**4
    )
    sig2_th = tail_lo + pref * (i_th_1 + i_th_2 + i_th_3 + i_th_4) + arb(0).union(tail_hi_ub)
    req_in(sig2_th, "1.06069", "1.06072", "sigma_0^2 (TH+T)")

    # Gauss+T: [0, 1/100] + [1/100, 1] + [1, 6] + [6, inf).
    i_g_1 = taylor_integrate(g_t_fn, k_lo, aq(1, 10), 30, order=5)
    i_g_2 = taylor_integrate(g_t_fn, aq(1, 10), arb(1), 40, order=5)
    i_g_3 = taylor_integrate(g_t_fn, arb(1), arb(6), 140, order=7)
    tail_g_hi = arb(0).union(pref * aq(37, 2) * arb(-36).exp())
    sig2_gt = tail_lo + pref * (i_g_1 + i_g_2 + i_g_3) + tail_g_hi
    req_in(sig2_gt, "0.08665", "0.08666", "sigma_0^2 (Gauss+T)")
    sig2_g = aq(8, 81)
    print(f"  sigma_0^2: TH+T={sig2_th.str(8)}, Gauss+T={sig2_gt.str(8)}, Gauss_noT=8/81={sig2_g.str(8)}")

    # 4. Compaction-function thresholds C_{1,c} = (4/3)(1 - sqrt(1 - 3 C_c / 2)).
    c1c_map: dict[str, arb] = {}
    for lbl, cc in [("0.45", aq(45, 100)), ("0.50", aq(1, 2)), ("0.55", aq(55, 100)), ("0.59", aq(59, 100))]:
        c1c = aq(4, 3) * (1 - (1 - aq(3, 2) * cc).sqrt())
        c1c_map[lbl] = c1c
        print(f"  C_c={lbl} -> C_{{1,c}}={c1c.str(8)}")
    req_in(c1c_map["0.45"], "0.5732", "0.5733", "C1c(0.45)")
    req_in(c1c_map["0.55"], "0.7755", "0.7756", "C1c(0.55)")
    req_in(c1c_map["0.59"], "0.8811", "0.8812", "C1c(0.59)")

    # 5. Certified P_min table for beta = 10^-16 and 10^-10 (universal q_op = sqrt(eps/2)).
    eps_list = [
        ("0", arb(0)),
        ("1e-4", aq(1, 10000)),
        ("1e-3", aq(1, 1000)),
        ("1e-2", aq(1, 100)),
        ("0.05", aq(1, 20)),
        ("0.1", aq(1, 10)),
    ]
    out: dict[str, arb] = {"sig2_th": sig2_th, "sig2_gt": sig2_gt}
    t1_bounds: dict[tuple[int, str], tuple[tuple[str, str], tuple[str, str], tuple[str, str]]] = {
        (16, "0"): (("0.0042041", "0.0042042"), ("0.0076960", "0.0076962"), ("0.0317150", "0.0317152")),
        (16, "1e-4"): (("0.0037363", "0.0037365"), ("0.0068398", "0.0068400"), ("0.0281865", "0.0281867")),
        (16, "1e-3"): (("0.0029566", "0.0029567"), ("0.0054124", "0.0054126"), ("0.0223044", "0.0223046")),
        (16, "1e-2"): (("0.0016179", "0.0016180"), ("0.0029618", "0.0029619"), ("0.0122055", "0.0122057")),
        (16, "0.05"): (("0.00074100", "0.00074102"), ("0.0013564", "0.0013565"), ("0.0055899", "0.0055900")),
        (16, "0.1"): (("0.00047718", "0.00047719"), ("0.00087352", "0.00087354"), ("0.0035997", "0.0035998")),
        (10, "0"): (("0.0067265", "0.0067267"), ("0.0123137", "0.0123139"), ("0.0507440", "0.0507442")),
        (10, "1e-4"): (("0.0061241", "0.0061242"), ("0.0112108", "0.0112110"), ("0.0461991", "0.0461993")),
        (10, "1e-3"): (("0.0050665", "0.0050666"), ("0.0092747", "0.0092749"), ("0.0382205", "0.0382207")),
        (10, "1e-2"): (("0.0030509", "0.0030510"), ("0.0055850", "0.0055852"), ("0.0230157", "0.0230159")),
        (10, "0.05"): (("0.0015286", "0.0015287"), ("0.0027984", "0.0027985"), ("0.0115320", "0.0115322")),
        (10, "0.1"): (("0.0010214", "0.0010215"), ("0.0018698", "0.0018699"), ("0.0077053", "0.0077054")),
    }
    for exp_b in [16, 10]:
        Lv = exp_b * arb(10).log()
        print(f"  beta=1e-{exp_b} (L={Lv.str(8)}):")
        for elbl, ev in eps_list:
            q_u = (ev / 2).sqrt()
            nu_u = (2 * (1 + ev) * Lv).sqrt() + 2 * q_u * Lv
            p_th45 = c1c_map["0.45"] ** 2 / (sig2_th * nu_u**2)
            p_th55 = c1c_map["0.55"] ** 2 / (sig2_th * nu_u**2)
            p_gt45 = aq(45, 100) ** 2 / (sig2_gt * nu_u**2)
            b45, b55, bg = t1_bounds[(exp_b, elbl)]
            req_in(p_th45, b45[0], b45[1], f"p_th45 1e-{exp_b} {elbl}")
            req_in(p_th55, b55[0], b55[1], f"p_th55 1e-{exp_b} {elbl}")
            req_in(p_gt45, bg[0], bg[1], f"p_gt45 1e-{exp_b} {elbl}")
            print(
                f"    eps22={elbl:>4s}: nu_max={nu_u.str(7)}, "
                f"P_min(TH+T,0.45)={p_th45.str(6)}, "
                f"P_min(TH+T,0.55)={p_th55.str(6)}, "
                f"P_min(G+T,0.45)={p_gt45.str(6)}"
            )
            if exp_b == 16 and elbl == "0.1":
                out["p_min_th45_01"] = p_th45
                out["p_min_th55_01"] = p_th55
    # Also exact Gaussian tail P(G >= nu) = (1/2) erfc(nu / sqrt(2)) = 10^-16.
    lo_g, hi_g = arb(8), arb(9)
    tgt_b = aq(1, 10**16)
    for _ in range(45):
        mg = (lo_g + hi_g) / 2
        if (mg / arb(2).sqrt()).erfc() / 2 > tgt_b:
            lo_g = mg
        else:
            hi_g = mg
    nu_gauss = lo_g.union(hi_g)
    req_lt(tgt_b, (lo_g / arb(2).sqrt()).erfc() / 2, "nu_gauss lo")
    req_lt((hi_g / arb(2).sqrt()).erfc() / 2, tgt_b, "nu_gauss hi")
    req_in(nu_gauss, "8.222082", "8.222083", "nu_gauss")
    print(
        f"  Gaussian nu(1e-16)={nu_gauss.str(8)}: "
        f"P(TH+T,0.55)={(c1c_map['0.55']**2/(sig2_th*nu_gauss**2)).str(6)}, "
        f"P(TH+T,0.59)={(c1c_map['0.59']**2/(sig2_th*nu_gauss**2)).str(6)}, "
        f"P(G+T,0.45)={(aq(45,100)**2/(sig2_gt*nu_gauss**2)).str(6)}"
    )
    return out


def _j02_series(u: arb, n_terms: int = 45) -> tuple[arb, arb]:
    """Exact certified J_0(u), J_2(u) via positive power series.

    J_k(u) = int_0^1 s^k [sinh(u sqrt(1-s^2)) / sqrt(1-s^2)]^2 ds
           = sum_{n>=1} (2u)^(2n) / (2 (2n)!) * int_0^1 s^k (1-s^2)^(n-1) ds.
    """
    two_u = 2 * u
    u2_4 = two_u * two_u
    # n = 1: (2u)^2 / (2 * 2!) = u^2, I0_1 = 1, I2_1 = 1/3.
    term = u * u
    b0 = arb(1)
    j0 = arb(0)
    j2 = arb(0)
    for n in range(1, n_terms + 1):
        b2 = b0 / (2 * n + 1)
        j0 += term * b0
        j2 += term * b2
        term = term * u2_4 / ((2 * n + 1) * (2 * n + 2))
        b0 = b0 * (2 * n) / (2 * n + 1)
    # Tail: sum_{n > N} (2u)^(2n)/(2 (2n)!) <= term * cosh(2u), since
    # (2N+2)! (2k)! <= (2N+2+2k)! and b0, b2 <= 1.
    rem = term * two_u.cosh()
    return j0 + arb(0).union(rem), j2 + arb(0).union(rem)


def _sharp_r_mat(k: arb, G: arb, Th: arb) -> list[list[arb]]:
    """Exact R = int_0^Th exp((A(k) - G I) tau) d tau at m = 0 in (U, pi, y, ys).

    At m = 0, Q_+ = (pi/k + y)/sqrt(2), P_+ = (-k U + ys)/sqrt(2) obeys
    Q_+' = P_+, P_+' = g^2 Q_+ (g^2 = 2k - k^2, for 0 < k < 2);
    Q_- = (pi/k - y)/sqrt(2), P_- = (-k U - ys)/sqrt(2) obeys
    Q_-' = P_-, P_-' = -w^2 Q_- (w^2 = 2k + k^2).
    """
    g = (2 * k - k * k).sqrt()
    w = (2 * k + k * k).sqrt()
    # For M_+ = [[0, 1], [g^2, 0]], int_0^Th exp((M_+ - G I) tau) d tau:
    # exp(M_+ tau) = [[cosh(g tau), sinh(g tau)/g], [g sinh(g tau), cosh(g tau)]].
    # Use (1 - exp(-a Th)) / a = -expm1(-a Th) / a for a = G - g, G + g (G > g on core).
    def phi(a: arb) -> arb:
        return -(-a * Th).expm1() / a

    ip = phi(G - g)
    im = phi(G + g)
    ic_p = (ip + im) / 2
    is_p = (ip - im) / (2 * g)
    # For M_- = [[0, 1], [-w^2, 0]], int_0^Th e^{-G tau} cos/sin(w tau) d tau:
    den = G * G + w * w
    eG = (-G * Th).exp()
    cw, sw = (w * Th).cos(), (w * Th).sin()
    ic_m = (G + eG * (w * sw - G * cw)) / den
    is_m = (1 - eG * (cw + G * sw / w)) / den  # int e^{-G t} sin(wt)/w dt

    # Only need rows 0 (U) and 1 (pi) acting on S = [Su, Spi, 0, Sys]:
    # sQ_+ = (Spi/k)/sqrt(2), sP_+ = (-k Su + Sys)/sqrt(2)
    # sQ_- = (Spi/k)/sqrt(2), sP_- = (-k Su - Sys)/sqrt(2)
    # Q_+ = ic_p sQ_+ + is_p sP_+, P_+ = g^2 is_p sQ_+ + ic_p sP_+
    # Q_- = ic_m sQ_- + is_m sP_-, P_- = -w^2 is_m sQ_- + ic_m sP_-
    # pi = k (Q_+ + Q_-) / sqrt(2), U = -(P_+ + P_-) / (k sqrt(2)).
    half = aq(1, 2)
    r_u_su = half * (ic_p + ic_m)
    r_u_spi = -half * (g * g * is_p - w * w * is_m) / (k * k)
    r_u_sys = -half * (ic_p - ic_m) / k
    r_p_su = -half * k * k * (is_p + is_m)
    r_p_spi = half * (ic_p + ic_m)
    r_p_sys = half * k * (is_p - is_m)
    return [[r_u_su, r_u_spi, r_u_sys], [r_p_su, r_p_spi, r_p_sys]]


def _sharp_p22_core_centered(
    Th: arb,
    n_grid: int,
    ct: tuple[arb, arb],
    cs: tuple[arb, arb],
) -> tuple[tuple[arb, arb, arb], tuple[arb, arb, arb]]:
    """Certified 2D iterated-midpoint enclosure of growing-mode
    P_{22,avg}(1) / (P_avg(1) eta_perp^4 P_max) at m = 0 on
    D_core = {(p1, p2) in [1/5, 9/5]^2 : |p1 - p2| <= 1, p1 + p2 >= 1}.

    Requires n_grid = 8 * m (m >= 1), so h = 1/(5m) and (u, v) = (p1 - 1, p2 - 1)
    lies in [-4/5, 4/5]^2 (g_i >= 3/5, G = g1 + g2 >= 6/5 > 1 = g(1)). Every
    interior square uses the exact iterated 1D midpoint rule
      int_{[-r,r]^2} f = 4 r^2 f(um, vm) + (4 r^4 / 3) [f_uu(ub, vb)/2 + f_vv(um, vb)/2],
    and every boundary square is cut along a single diagonal into a right triangle
    of exact area h^2 / 2. Shifts to the decorrelated basis
    c2 = c2_0 + dc, g3 = g3_0 + 9 dc + dw for the 2x2 Schur complement.
    Returns ((min_t, flat_t, h2_t), (min_s, flat_s, h2_s)).
    """
    require(n_grid >= 8 and n_grid % 8 == 0, "n_grid must be a positive multiple of 8")
    m = n_grid // 8
    h = aq(1, 5 * m)
    r = h / 2
    area = h * h
    rem_c = 4 * r**4 / 3
    w = arb(3).sqrt()
    cw, sw = (w * Th).cos(), (w * Th).sin()
    half = aq(1, 2)

    def tc(x: arb, n: int) -> list[arb]:
        return [x] + [arb(0)] * (n - 1)

    def jet_q(ut: list[arb], vt: list[arb]) -> list[arb]:
        n = len(ut)
        one = tc(arb(1), n)
        p1 = tadd(one, ut)
        p2 = tadd(one, vt)
        g1 = tsqrt(tsub(one, tmul(ut, ut)))
        g2 = tsqrt(tsub(one, tmul(vt, vt)))
        y1 = tscale(arb(-1), tdiv(p1, g1))
        y2 = tscale(arb(-1), tdiv(p2, g2))
        yy = tmul(y1, y2)
        ps = tadd(p1, p2)
        yp = tmul(yy, ps)
        p1s, p2s = tmul(p1, p1), tmul(p2, p2)
        pi1pi2 = tmul(yy, tmul(p1, p2))
        d12 = tscale(half, tsub(tsub(one, p1s), p2s))
        dk1 = tscale(half, tsub(tadd(one, p1s), p2s))
        dk2 = tscale(half, tsub(tadd(one, p2s), p1s))
        G = tadd(g1, g2)
        ap = tsub(G, one)
        am = tadd(G, one)
        ip = tdiv(tsub(one, texp(tscale(-Th, ap))), ap)
        im = tdiv(tsub(one, texp(tscale(-Th, am))), am)
        ic_p = tscale(half, tadd(ip, im))
        is_p = tscale(half, tsub(ip, im))
        den = tadd(tmul(G, G), tc(arb(3), n))
        eG = texp(tscale(-Th, G))
        ic_m = tdiv(tadd(G, tmul(eG, tsub(tc(w * sw, n), tscale(cw, G)))), den)
        is_m = tdiv(tsub(one, tmul(eG, tadd(tc(cw, n), tscale(sw / w, G)))), den)
        spi = tscale(arb(-1), tadd(tmul(dk1, y2), tmul(dk2, y1)))
        spi_u = tmul(tsub(is_p, tscale(arb(3), is_m)), spi)
        spi_p = tmul(tadd(ic_p, ic_m), spi)
        # Decorrelated basis: dc = (1, 9), dw = (0, 1).
        ku1 = tscale(
            -half,
            tmul(yy, tsub(tmul(ic_p, tsub(ps, tc(aq(7, 2), n))), tmul(ic_m, tsub(ps, tc(aq(11, 2), n))))),
        )
        kp1 = tscale(
            half,
            tmul(yy, tsub(tmul(is_p, tsub(ps, tc(aq(7, 2), n))), tmul(is_m, tsub(ps, tc(aq(11, 2), n))))),
        )
        ku2 = tscale(aq(1, 4), tmul(yy, tsub(ic_p, ic_m)))
        kp2 = tscale(-aq(1, 4), tmul(yy, tsub(is_p, is_m)))

        def k_at(c0: arb, g0: arb, is_sig: bool) -> tuple[list[arb], list[arb]]:
            su0 = tmul(tsub(tc(4 - c0, n), ps), yy)
            sys0 = tadd(tadd(tmul(tsub(tscale(c0 - 4, ps), tc(g0 * half, n)), yy), pi1pi2), d12)
            sm, sp_ = tsub(sys0, su0), tadd(sys0, su0)
            ku = tscale(-half, tadd(tsub(tmul(ic_p, sm), tmul(ic_m, sp_)), spi_u))
            kp = tscale(half, tadd(tsub(tmul(is_p, sm), tmul(is_m, sp_)), spi_p))
            if is_sig:
                ku = tadd(ku, tadd(y1, y2))
                kp = tsub(kp, yp)
            return ku, kp

        wt = tdiv(texp(tscale(2 * Th, tsub(G, tc(arb(2), n)))), tscale(arb(4), tmul(p1, p2)))

        def iprod(u1: list[arb], p1_: list[arb], u2: list[arb], p2_: list[arb]) -> arb:
            return tmul(wt, tadd(tmul(u1, u2), tmul(p1_, p2_)))[n - 1]

        kut, kpt = k_at(ct[0], ct[1], False)
        kus, kps = k_at(cs[0], cs[1], True)
        kuf_t, kpf_t = k_at(arb(1), arb(0), False)
        kuh_t, kph_t = k_at(arb(2), arb(0), False)
        kuf_s, kpf_s = k_at(arb(1), arb(0), True)
        kuh_s, kph_s = k_at(arb(2), arb(0), True)
        return [
            iprod(ku1, kp1, ku1, kp1), iprod(ku1, kp1, ku2, kp2), iprod(ku2, kp2, ku2, kp2),
            iprod(kut, kpt, kut, kpt), iprod(kut, kpt, ku1, kp1), iprod(kut, kpt, ku2, kp2),
            iprod(kus, kps, kus, kps), iprod(kus, kps, ku1, kp1), iprod(kus, kps, ku2, kp2),
            iprod(kuf_t, kpf_t, kuf_t, kpf_t), iprod(kuh_t, kph_t, kuh_t, kph_t),
            iprod(kuf_s, kpf_s, kuf_s, kpf_s), iprod(kuh_s, kph_s, kuh_s, kph_s),
        ]

    # Cross-check jet_q against _sharp_r_mat at a generic point (u, v) = (1/5, -3/10).
    ut0, vt0 = aq(1, 5), aq(-3, 10)
    jp = jet_q([ut0], [vt0])
    p1t, p2t = 1 + ut0, 1 + vt0
    g1t, g2t = (1 - ut0 * ut0).sqrt(), (1 - vt0 * vt0).sqrt()
    y1t, y2t = -p1t / g1t, -p2t / g2t
    pi1t, pi2t = -p1t * p1t / g1t, -p2t * p2t / g2t
    yyt, ypt = y1t * y2t, y1t * pi2t + y2t * pi1t
    Rt = _sharp_r_mat(arb(1), g1t + g2t, Th)
    wtt = (2 * (g1t + g2t - 2) * Th).exp() / (4 * p1t * p2t)
    spit = -((1 + p1t * p1t - p2t * p2t) * y2t + (1 + p2t * p2t - p1t * p1t) * y1t) / 2
    d12t = (1 - p1t * p1t - p2t * p2t) / 2
    su_h, sys_h = 2 * yyt - ypt, -2 * ypt + pi1t * pi2t + d12t
    ku_h = Rt[0][0] * su_h + Rt[0][1] * spit + Rt[0][2] * sys_h
    kp_h = Rt[1][0] * su_h + Rt[1][1] * spit + Rt[1][2] * sys_h
    req_lt(abs(jp[10] - wtt * (ku_h * ku_h + kp_h * kp_h)), aq(1, 10**30), "jet_q H2 time")
    ku_hs, kp_hs = ku_h + y1t + y2t, kp_h - ypt
    req_lt(abs(jp[12] - wtt * (ku_hs * ku_hs + kp_hs * kp_hs)), aq(1, 10**30), "jet_q H2 sigma")
    # Also verify quadratic reconstruction of H2 = (2, 0) from (ct, dc, dw) at (ut0, vt0).
    dc_h = arb(2) - ct[0]
    dw_h = -ct[1] - 9 * dc_h
    q_rec = (
        jp[3] + 2 * dc_h * jp[4] + 2 * dw_h * jp[5]
        + dc_h * dc_h * jp[0] + 2 * dc_h * dw_h * jp[1] + dw_h * dw_h * jp[2]
    )
    req_lt(abs(q_rec - jp[10]), aq(1, 10**30), "jet_q basis reconstruction")

    acc = [arb(0)] * 13
    for i in range(n_grid):
        u_lo, u_hi = aq(i - 4 * m, 5 * m), aq(i + 1 - 4 * m, 5 * m)
        um = (u_lo + u_hi) / 2
        ub = u_lo.union(u_hi)
        for j in range(i, n_grid):
            # In units of 1/(5m), u + v >= -1 <=> x + y >= 3m; v - u <= 1 <=> y - x <= 5m.
            if i + j + 2 <= 3 * m or j - (i + 1) >= 5 * m:
                continue
            v_lo, v_hi = aq(j - 4 * m, 5 * m), aq(j + 1 - 4 * m, 5 * m)
            vm = (v_lo + v_hi) / 2
            vb = v_lo.union(v_hi)
            mult = arb(1) if i == j else arb(2)
            on_sum = (i + j + 1 == 3 * m)
            on_dif = (j - i == 5 * m)
            if on_sum or on_dif:
                require((on_sum and on_dif) is False, "disjoint boundary diagonals")
                fb = jet_q([ub], [vb])
                for k_i in range(13):
                    acc[k_i] += mult * (area / 2) * fb[k_i]
            else:
                fm = jet_q([um], [vm])
                fuu = jet_q([ub, arb(1), arb(0)], [vb, arb(0), arb(0)])
                fvv = jet_q([um, arb(0), arb(0)], [vb, arb(1), arb(0)])
                for k_i in range(13):
                    acc[k_i] += mult * (area * fm[k_i] + rem_c * (fuu[k_i] + fvv[k_i]))
    h11, h12, h22 = acc[0], acc[1], acc[2]
    det_h = h11 * h22 - h12 * h12
    req_lt(arb(0), h11, "Q_c H11 > 0")
    req_lt(arb(0), det_h, "Q_c det(H) > 0")

    def schur(q00: arb, b1: arb, b2: arb) -> arb:
        return q00 - (h22 * b1 * b1 - 2 * h12 * b1 * b2 + h11 * b2 * b2) / det_h

    return (
        (schur(acc[3], acc[4], acc[5]), acc[9], acc[10]),
        (schur(acc[6], acc[7], acc[8]), acc[11], acc[12]),
    )


def verify_thm2(thm1: dict[str, arb]) -> None:
    """Section 3 / Theorem 2: Sharp-turn backreaction, exit jump, and peak 1-loop."""
    print("\n=== Section 3: Theorem 2 (Sharp-turn two-field model) ===")
    # 1. Exact 2-oscillator diagonalization and s-substitution (all m in [0, 4)).
    gs, sv, kv, mv = symbols("gs sv kv mv", positive=True)
    U_s, pi_s, y_s, ys_s = symbols("U_s pi_s y_s ys_s", real=True)
    Q1, P1, Q2, P2 = pi_s / kv, -kv * U_s, y_s, ys_s
    H2_orig = rq(1, 2) * (pi_s**2 + kv**2 * U_s**2 + ys_s**2 + (kv**2 + mv) * y_s**2) - 2 * pi_s * y_s
    H2_qp = rq(1, 2) * (P1**2 + P2**2 + kv**2 * Q1**2 - 4 * kv * Q1 * Q2 + (kv**2 + mv) * Q2**2)
    req_zero(cancel(H2_orig - H2_qp), "Thm 2 2-oscillator Hamiltonian")

    Ds = 2 + 2 * gs * sv
    ms = 4 * (1 - gs)
    k2s = cancel((Ds**2 - ms**2 / 4) / 4)
    g2s = cancel(Ds - ms / 2 - k2s)
    req_zero(cancel(k2s - gs * (1 + sv) * (2 - gs * (1 - sv))), "Thm 2 k^2(s)")
    req_zero(cancel(g2s - gs**2 * (1 - sv**2)), "Thm 2 g^2(s)")
    k3dk = cancel(rq(1, 2) * k2s * diff(k2s, sv))
    em_cf = cancel((Ds - ms / 2) ** 2 / (2 * k2s * g2s))
    req_zero(
        cancel(k3dk * em_cf - 2 * gs * (1 + sv) * (1 + gs * sv) / (1 - sv)),
        "Thm 2 k^3 dk (E_- - 1) coeff",
    )
    even_num = expand(((1 + gs * sv) * (1 + sv) ** 2 + (1 - gs * sv) * (1 - sv) ** 2) / 2)
    req_zero(expand(even_num - (1 + (1 + 2 * gs) * sv**2)), "Thm 2 even part")
    pz_cf = cancel((Ds - ms / 2) / (Ds * g2s))
    req_zero(
        cancel(pz_cf - (1 + sv) / (gs * (1 + gs * sv) * (1 - sv**2))),
        "Thm 2 P_avg_z(s) coeff",
    )
    # Check 1D oscillator formula and cos^2(theta) (E_- - 1) = (D - m/2)/(D g^2) sinh^2.
    D_sym = symbols("D_sym", positive=True)
    cos2 = (D_sym + mv / 2) / (2 * D_sym)
    req_zero(
        cancel((cos2 * (D_sym - mv / 2) ** 2 / (2 * kv**2)).subs(kv**2, (D_sym**2 - mv**2 / 4) / 4) - (D_sym - mv / 2) / D_sym),
        "Thm 2 cos^2(theta) identity",
    )
    # Check _sharp_r_mat against (2I - A(1))^{-1} as Th -> inf (Th = 80) and arb_mat.exp at Th = 3.
    from flint import arb_mat
    A_m = arb_mat([[0, 1, -2, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 2, -1, 0]])
    Gv, Thv = aq(7, 4), arb(3)
    B8 = arb_mat(8, 8)
    for r_i in range(4):
        for c_i in range(4):
            B8[r_i, c_i] = (A_m[r_i, c_i] - (Gv if r_i == c_i else arb(0))) * Thv
        B8[r_i, 4 + r_i] = Thv
    E8 = B8.exp()
    R_chk = _sharp_r_mat(arb(1), Gv, Thv)
    for r_i in range(2):
        for idx, c_i in enumerate([0, 1, 3]):
            req_lt(abs(R_chk[r_i][idx] - E8[r_i, 4 + c_i]), aq(1, 10**25), f"R_mat[{r_i},{c_i}]")
    # Also check exact 2-oscillator P_avg_z against arb_mat.exp at m = 3/2, k = 7/10, Th = 11/3.
    mt, kt, Tht = aq(3, 2), aq(7, 10), aq(11, 3)
    At = arb_mat([[0, 1, -2, 0], [-kt * kt, 0, 0, 0], [0, 0, 0, 1], [0, 2, -(kt * kt + mt), 0]])
    Mt = (At * Tht).exp()
    C0 = arb_mat(4, 4)
    C0[0, 0] = 1 / (2 * kt)
    C0[1, 1] = kt / 2
    C0[2, 2] = 1 / (2 * kt)
    C0[3, 3] = kt / 2
    Ct = Mt * C0 * Mt.transpose()
    Dt = (4 * kt * kt + mt * mt / 4).sqrt()
    gt = (Dt - kt * kt - mt / 2).sqrt()
    wt = (Dt + kt * kt + mt / 2).sqrt()
    avgz_ex = 1 + (Dt - mt / 2) / Dt * ((gt * Tht).sinh() / gt) ** 2 + (Dt + mt / 2) / Dt * ((wt * Tht).sin() / wt) ** 2
    req_lt(abs(kt * Ct[0, 0] + Ct[1, 1] / kt - avgz_ex), aq(1, 10**25), "2-osc vs arb_mat.exp")

    # 2. Exact 2nd- and 3rd-order sigma = Theta exit jump + 3D energy conservation.
    c2, c3, g3, h4, m_s, m_out = symbols("c2 c3 g3 h4 m_s m_out", real=True)
    U1, U2, U3, pi1, pi2, pi3 = symbols("U1 U2 U3 pi1 pi2 pi3")
    Y1, Y2, Y3, Ys1, Ys2, Yss1 = symbols("Y1 Y2 Y3 Ys1 Ys2 Yss1")
    gU1sq, lapU1, lapU2, lapUs1, lapY1, gU1gY1 = symbols("gU1sq lapU1 lapU2 lapUs1 lapY1 gU1gY1")
    a2, a3 = 4 - c2, 4 * c2 - c3 / 3 - 8

    def pmul(a, b):
        return [expand(sum(a[i] * b[k - i] for i in range(k + 1))) for k in range(4)]

    def pinv(a):
        r = [Integer(1)]
        for k in range(1, 4):
            r.append(expand(-sum(a[i] * r[k - i] for i in range(1, k + 1))))
        return r

    def psqrt(a):
        r = [Integer(1)]
        for k in range(1, 4):
            r.append(expand((a[k] - sum(r[i] * r[k - i] for i in range(1, k))) / 2))
        return r

    Us1 = pi1 - 2 * Y1
    Us2 = pi2 - 2 * Y2 + a2 * Y1**2 - 2 * Y1 * pi1
    Us3 = pi3 - 2 * Y3 + 2 * a2 * Y1 * Y2 - 2 * Y1 * pi2 - 2 * Y2 * pi1 + a3 * Y1**3 + a2 * Y1**2 * pi1
    Uss1 = lapU1 - 2 * Ys1
    Usss1 = lapUs1 - 2 * Yss1
    Uss2 = lapU2 + 2 * gU1gY1 - 2 * Ys2 + 2 * a2 * Y1 * Ys1 - 2 * Ys1 * pi1
    d1 = -U1
    d2 = expand(-U2 - d1 * Us1)
    d3 = expand(-U3 - d1 * Us2 - d2 * Us1 - d1**2 * Uss1 / 2)
    ys = [Integer(0), Y1, expand(Y2 + d1 * Ys1), expand(Y3 + d1 * Ys2 + d2 * Ys1 + d1**2 * Yss1 / 2)]
    ys2 = pmul(ys, ys)
    ys3 = pmul(ys2, ys)
    Ss = [Integer(1), Us1, expand(Us2 + d1 * Uss1), expand(Us3 + d1 * Uss2 + d2 * Uss1 + d1**2 * Usss1 / 2)]
    Ss2 = pmul(Ss, Ss)
    twoX = [Ss2[0], Ss2[1], expand(Ss2[2] - gU1sq), Ss2[3]]
    F2 = [expand((1 if k == 0 else 0) + 2 * ys[k] + c2 * ys2[k] + c3 * ys3[k] / 3) for k in range(4)]
    twoV = [
        expand(2 * ys[k] + (m_s - m_out - a2) * ys2[k] + (-a3 + g3 / 3) * ys3[k])
        for k in range(4)
    ]
    v_over_x = pmul(twoV, pinv(twoX))
    Sso = psqrt(pmul(Ss2, [expand(F2[k] + v_over_x[k]) for k in range(4)]))
    Uso1 = expand(Sso[1])
    Uo2 = expand(-d2 - d1 * Uso1)
    Uso2 = expand(Sso[2] - d1 * lapU1)
    req_zero(expand(Uso1 - pi1), "Thm 2b Uso1 = pi1")
    req_zero(expand(Uo2 - U2 - 2 * U1 * Y1), "Thm 2b dU2 = 2 U1 Y1")
    req_zero(
        expand(Uso2 - pi2 - (-2 * pi1 * Y1 + (m_s - m_out) * Y1**2 / 2)),
        "Thm 2b dP2 (general m, m_out)",
    )
    # 3rd order at m = m_out = 0:
    Uo3 = expand((-d3 - d1 * Uso2 - d2 * Uso1 - d1**2 * lapU1 / 2).subs({m_s: 0, m_out: 0}))
    lapU2o = lapU2 + 2 * (Y1 * lapU1 + 2 * gU1gY1 + U1 * lapY1)
    lapUs1o = lapUs1 + 2 * lapY1
    Uso3 = expand((Sso[3] - d1 * lapU2o - d2 * lapU1 - d1**2 * lapUs1o / 2).subs({m_s: 0, m_out: 0}))
    dU3 = expand(Uo3 - U3)
    dP3 = expand(Uso3 - pi3)
    dU3_exp = -U1**2 * Ys1 + c2 * U1 * Y1**2 - 2 * U1 * Y1 * pi1 + 2 * U1 * Y2 + 2 * U2 * Y1
    dP3_exp = (
        U1**2 * lapY1 + 2 * U1 * Y1 * lapU1 + 2 * U1 * Ys1 * pi1 + 2 * U1 * gU1gY1
        + g3 * Y1**3 / 6 + (4 - c2) * Y1**2 * pi1 + Y1 * gU1sq + Y1 * pi1**2
        - 2 * Y1 * pi2 - 2 * Y2 * pi1
    )
    req_zero(expand(dU3 - dU3_exp), "Thm 2b dU3")
    req_zero(expand(dP3 - dP3_exp), "Thm 2b dP3")
    # 3D energy conservation at O(3): E_out - E_in = lap(U1^2 Y1).
    # grad U1 . grad(2 U1 Y1) = 2 Y1 gU1sq + 2 U1 gU1gY1; dys2 = -2 U1 pi1.
    dE3 = expand(
        dP3 + pi1 * (-2 * pi1 * Y1) + (2 * Y1 * gU1sq + 2 * U1 * gU1gY1) + Ys1 * (-2 * U1 * pi1)
        - (-2 * (pi1 * Y2 + pi2 * Y1) - pi1**2 * Y1 + (4 - c2) * pi1 * Y1**2 + Y1 * gU1sq + g3 * Y1**3 / 6)
    )
    lap_U1sq_Y1 = U1**2 * lapY1 + 4 * U1 * gU1gY1 + 2 * U1 * Y1 * lapU1 + 2 * Y1 * gU1sq
    req_zero(expand(dE3 - lap_U1sq_Y1), "Thm 2b 3D energy dE3 = lap(U1^2 Y1)")

    # 3. General-m Laplace P_22 Cauchy-Schwarz lower bounds and m=0 P_{13+4}.
    Gs = (4 - m_s) / 2
    ks2 = (4 - m_s) * (4 + m_s) / 16
    pref_u = (4 - m_s) ** 3 * pi / (64 * (4 + m_s))
    lb_bulk = ks2 / (Gs**2 + ks2)
    lb_sig = (ks2 + 2 * Gs) ** 2 / (ks2 * (ks2 + Gs**2))
    req_zero(
        cancel(pref_u * lb_bulk - pi * (4 - m_s) ** 3 / (64 * (20 - 3 * m_s))),
        "Thm 2b general-m bulk Laplace LB",
    )
    req_zero(
        cancel(
            pref_u * lb_sig
            - pi * (4 - m_s) ** 3 * (20 + m_s) ** 2 / (64 * (4 + m_s) ** 2 * (20 - 3 * m_s))
        ),
        "Thm 2b general-m sigma Laplace LB",
    )
    req_zero(cancel((pref_u * lb_bulk).subs(m_s, 0) - pi / 20), "Thm 2b m=0 bulk pi/20")
    req_zero(cancel((pref_u * lb_sig).subs(m_s, 0) - 5 * pi / 4), "Thm 2b m=0 sigma 5pi/4")

    # Exact m = 0, p1 = p2 = 1 kernel q2(x = k^2) and P_{13+4} at k = 1.
    xx = symbols("xx", real=True)
    S2 = Matrix([2 - c2, xx, 0, -8 + 2 * c2 + xx / 2 - g3 / 2])
    A_p2 = Matrix([[0, 1, -2, 0], [-xx, 0, 0, 0], [0, 0, 0, 1], [0, 2, -xx, 0]])
    q2 = (2 * eye(4) - A_p2).LUsolve(S2)
    req_zero(cancel(2 * q2[1] + xx * q2[0] - xx), "Thm 2b row-2 bulk identity")
    req_zero(
        cancel(2 * (q2[1] - 2) + xx * (q2[0] - 2) + xx + 4),
        "Thm 2b row-2 sigma identity",
    )
    req_zero(cancel(q2[0].subs(xx, 1) - ((17 - 6 * c2) / 7 + 2 * g3 / 21)), "Thm 2c K_U(m=0,k=1)")
    req_zero(cancel(q2[1].subs(xx, 1) - ((3 * c2 - 5) / 7 - g3 / 21)), "Thm 2c K_pi(m=0,k=1)")
    G_sym = symbols("G_sym", positive=True)
    A_gen = Matrix([[0, 1, -2, 0], [-kv**2, 0, 0, 0], [0, 0, 0, 1], [0, 2, -(kv**2 + m_s), 0]])
    M_gen = G_sym * eye(4) - A_gen
    dg3_sol = M_gen.LUsolve(Matrix([0, 0, 0, -rq(1, 2)]))
    req_zero(cancel(dg3_sol[0] - G_sym / M_gen.det()), "Thm 2c dK_U/dg_3 = G/det")
    D_poly = xx**2 + 4 * xx + 16
    I0 = pi / (12 * sqrt(3))
    I1 = log(3) / 2 - 2 * I0
    # Verify I0, I1 antiderivatives by differentiation and endpoint check.
    F0 = sp.atan((xx + 2) / (2 * sqrt(3))) / (2 * sqrt(3))
    F1 = log(D_poly) / 2 - 2 * F0
    req_zero(simplify(diff(F0, xx) - 1 / D_poly), "I0 antiderivative")
    req_zero(simplify(diff(F1, xx) - xx / D_poly), "I1 antiderivative")
    req_zero(simplify(F0.subs(xx, 4) - F0.subs(xx, 0) - I0), "I0 value")
    req_zero(simplify(F1.subs(xx, 4) - F1.subs(xx, 0) - I1), "I1 value")

    def avg_04(expr: sp.Expr) -> sp.Expr:
        P = Poly(expand(cancel(expr * D_poly)), xx)
        qp, rp = sp.div(P, Poly(D_poly, xx), xx)
        q_int = sum(
            (cf * Integer(4) ** (d + 1) / (d + 1) for (d,), cf in qp.terms()),
            Integer(0),
        )
        return expand((q_int + rp.coeff_monomial(1) * I0 + rp.coeff_monomial(xx) * I1) / 4)

    def B_sym_x(va, vb, x_val: sp.Expr) -> Matrix:
        Ua, pia, ya, _ = va
        Ub, pib, yb, _ = vb
        return Matrix([
            (4 - c2) * ya * yb - (ya * pib + yb * pia),
            -((1 - x_val / 2) * yb * Ua + (x_val / 2) * ya * Ub),
            Integer(0),
            -(4 - c2) * (ya * pib + yb * pia) + pia * pib - (x_val / 2) * Ua * Ub - (g3 / 2) * ya * yb,
        ])

    v1 = Matrix([Integer(1), Integer(-1), Integer(-1), Integer(-1)])
    S3_c_avg = Matrix([avg_04((4 * B_sym_x(v1, q2, xx))[i]) for i in range(4)])
    S3_t = 2 * B_sym_x(v1, q2.subs(xx, Integer(0)), Integer(0))
    S3_q = Matrix([-3 * a3 - 3 * a2, -c2, Integer(0), 9 * a3 + 3 * a2 + c2 + h4 / 2])
    A1 = Matrix([[0, 1, -2, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 2, -1, 0]])
    q3_b = (3 * eye(4) - A1).LUsolve(S3_c_avg + S3_t + S3_q)
    q3_b_nt = (3 * eye(4) - A1).LUsolve(S3_c_avg + S3_q)

    U2_avg, pi2_avg, y2_avg = avg_04(q2[0]), avg_04(q2[1]), avg_04(q2[2])
    U2_0 = q2[0].subs(xx, Integer(0))
    pi2_0 = q2[1].subs(xx, Integer(0))
    y2_0 = q2[2].subs(xx, Integer(0))

    def contract3(expr: sp.Expr, with_tad: bool) -> sp.Expr:
        res = Integer(0)
        for term in sp.Add.make_args(expand(expr)):
            if term.has(U2) or term.has(pi2) or term.has(Y2):
                res += term.subs({
                    U1: Integer(1), pi1: Integer(-1), Y1: Integer(-1), Ys1: Integer(-1),
                    U2: 2 * U2_avg + (U2_0 if with_tad else Integer(0)),
                    pi2: 2 * pi2_avg + (pi2_0 if with_tad else Integer(0)),
                    Y2: 2 * y2_avg + (y2_0 if with_tad else Integer(0)),
                })
            elif term.has(gU1sq) or term.has(gU1gY1):
                res += term.subs({
                    U1: Integer(1), pi1: Integer(-1), Y1: Integer(-1), Ys1: Integer(-1),
                    gU1sq: Integer(1), gU1gY1: Integer(-1),
                })
            else:
                res += 3 * term.subs({
                    U1: Integer(1), pi1: Integer(-1), Y1: Integer(-1), Ys1: Integer(-1),
                    lapU1: Integer(-1), lapY1: Integer(1),
                })
        return expand(res)

    def sym_lin_to_arb(e: sp.Expr) -> arb:
        """Convert exact Q-linear combination of 1, sqrt(3)*pi, log(3) to arb."""
        ex = expand(e)
        c_l3 = ex.coeff(log(3))
        c_sp = ex.coeff(pi) / sqrt(3)
        c_0 = simplify(ex - c_l3 * log(3) - c_sp * sqrt(3) * pi)
        c_l3_r, c_sp_r, c_0_r = Rational(c_l3), Rational(simplify(c_sp)), Rational(c_0)
        req_zero(
            simplify(ex - (c_0_r + c_sp_r * sqrt(3) * pi + c_l3_r * log(3))),
            "sym_lin_to_arb exact decomposition",
        )
        return (
            aq(int(c_0_r.p), int(c_0_r.q))
            + aq(int(c_sp_r.p), int(c_sp_r.q)) * arb(3).sqrt() * arb.pi()
            + aq(int(c_l3_r.p), int(c_l3_r.q)) * arb(3).log()
        )

    dU3_t, dP3_t = contract3(dU3, True), contract3(dP3, True)
    dU3_nt, dP3_nt = contract3(dU3, False), contract3(dP3, False)
    k_tt = q3_b[0] - q3_b[1]
    k_tnt = q3_b_nt[0] - q3_b_nt[1]
    k_st = q3_b[0] + dU3_t - q3_b[1] - dP3_t
    k_snt = q3_b_nt[0] + dU3_nt - q3_b_nt[1] - dP3_nt
    for k_lbl, k_expr in [
        ("time_tad", k_tt),
        ("time_notad", k_tnt),
        ("sigma_tad", k_st),
        ("sigma_notad", k_snt),
    ]:
        req_zero(cancel(diff(k_expr, h4) + rq(1, 24)), f"Thm 2c h4 coeff ({k_lbl})")
        req_zero(cancel(diff(k_expr, c3) - rq(2, 3)), f"Thm 2c c3 coeff ({k_lbl})")
    sp3 = sqrt(3) * pi
    l3 = log(3)
    k13_expected = {
        "flat (1,0)": (
            rq(26, 3) + rq(2, 9) * sp3 - rq(2, 3) * l3,
            rq(37, 6) + rq(2, 9) * sp3 - rq(2, 3) * l3,
            -rq(22, 3) - rq(4, 9) * sp3 + rq(28, 3) * l3,
            -rq(35, 6) - rq(4, 9) * sp3 + rq(28, 3) * l3,
        ),
        "H^2  (2,4)": (
            rq(29, 6) - rq(5, 18) * sp3 - rq(3, 2) * l3,
            rq(25, 6) - rq(5, 18) * sp3 - rq(3, 2) * l3,
            -rq(79, 6) + rq(1, 18) * sp3 + rq(15, 2) * l3,
            -rq(71, 6) + rq(1, 18) * sp3 + rq(15, 2) * l3,
        ),
        "c2=3 (3,12)": (
            rq(16, 3) - rq(8, 9) * sp3,
            rq(11, 2) - rq(8, 9) * sp3,
            -rq(44, 3) + rq(4, 9) * sp3 + 8 * l3,
            -rq(29, 2) + rq(4, 9) * sp3 + 8 * l3,
        ),
    }
    for nm, subs in [
        ("flat (1,0)", {c2: 1, c3: 0, g3: 0, h4: 0}),
        ("H^2  (2,4)", {c2: 2, c3: 4, g3: 0, h4: 0}),
        ("c2=3 (3,12)", {c2: 3, c3: 12, g3: 0, h4: 0}),
    ]:
        et = expand(k_tt.subs(subs))
        et_nt = expand(k_tnt.subs(subs))
        es = expand(k_st.subs(subs))
        es_nt = expand(k_snt.subs(subs))
        ex_tt, ex_tnt, ex_st, ex_snt = k13_expected[nm]
        req_zero(expand(et - ex_tt), f"K13+4 {nm} time_tad")
        req_zero(expand(et_nt - ex_tnt), f"K13+4 {nm} time_notad")
        req_zero(expand(es - ex_st), f"K13+4 {nm} sigma_tad")
        req_zero(expand(es_nt - ex_snt), f"K13+4 {nm} sigma_notad")
        print(
            f"  K13+4 {nm}: time_tad={et} ({sym_lin_to_arb(et).str(7)}), "
            f"time_notad={et_nt} ({sym_lin_to_arb(et_nt).str(7)}), "
            f"sigma_tad={es} ({sym_lin_to_arb(es).str(7)}), "
            f"sigma_notad={es_nt} ({sym_lin_to_arb(es_nt).str(7)})"
        )

    # 4. Certified uniform P_cap over ALL m in [0, 4) and ALL kappa > 0.
    P0 = aq(21, 10**10)

    def arb_max(a: arb, b: arb) -> arb:
        return a if a > b else (b if b > a else a.union(b))

    def arb_min(a: arb, b: arb) -> arb:
        return a if a < b else (b if b < a else a.union(b))

    def uniform_pcap(delta: arb, eps_rho: arb) -> tuple[arb, arb]:
        C = eps_rho * delta**4 * (2 * delta).exp() / P0
        # Small g_* in (0, g0 = 1/100]: (16/3) (u^2/g_*)^3 <= C => u^2/g_* <= q0.
        g0 = aq(1, 100)
        q0 = (aq(3, 16) * C).log()
        q0 = (q0 / 3).exp()
        u0 = (g0 * q0).sqrt()
        th_max = arb_max(arb(8), ((24 * C).log() / 4).exp())
        ep0 = arb(2) / (4 * (1 - g0))
        t0 = 2 * (u0.sinh() / u0) ** 2 * q0
        o0 = 2 * q0 + th_max
        p_best = P0 * 2 * (1 + arb_max(t0, o0) + ep0)
        # Partition [1/100, 1] into 99 equal intervals [k/100, (k+1)/100].
        for kk in range(1, 100):
            ga, gb = aq(kk, 100), aq(kk + 1, 100)
            lo_u, hi_u = arb(0), arb(10)
            for _ in range(32):
                mu = (lo_u + hi_u) / 2
                j0, j2 = _j02_series(mu, 35)
                lhs = 4 * mu**4 / gb**3 * (j0 + (1 + 2 * ga) * j2)
                if lhs > C:
                    hi_u = mu
                else:
                    lo_u = mu
            j0, j2 = _j02_series(hi_u, 35)
            req_lt(C, 4 * hi_u**4 / gb**3 * (j0 + (1 + 2 * ga) * j2), "P_cap u_hi")
            ep_ub = 2 * hi_u**2 / ga**2
            if kk + 1 < 100:
                ep_ub = arb_min(ep_ub, arb(2) / (4 * (1 - gb)))
            t_ub = 2 / (ga * (1 + ga)) * hi_u.sinh() ** 2
            o_ub = 2 * hi_u**2 / ga + hi_u / ga
            p_sub = P0 * 2 * (1 + arb_max(t_ub, o_ub) + ep_ub)
            p_best = arb_max(p_best, p_sub)
        # Also exact m = 0 (g_* = 1) u_c and P_env(1) = 2 P0 (1 + sinh^2(u_c) + sin^2(sqrt(3) u_c)/3) approx.
        lo_u, hi_u = arb(0), arb(10)
        for _ in range(40):
            mu = (lo_u + hi_u) / 2
            j0, j2 = _j02_series(mu, 35)
            val_u = 4 * mu**4 * (j0 + 3 * j2)
            if val_u > C:
                hi_u = mu
            elif val_u < C:
                lo_u = mu
            else:
                break
        j0l, j2l = _j02_series(lo_u, 35)
        j0h, j2h = _j02_series(hi_u, 35)
        req_lt(4 * lo_u**4 * (j0l + 3 * j2l), C, "u_c(m=0) lo")
        req_lt(C, 4 * hi_u**4 * (j0h + 3 * j2h), "u_c(m=0) hi")
        uc = lo_u.union(hi_u)
        return p_best, uc

    print("  Uniform P_cap (P_0 = 2.1e-9, all m in [0, 4), all kappa > 0):")
    for er_lbl, er in [("0.1", aq(1, 10)), ("0.2", aq(1, 5))]:
        for d_lbl, dv in [("0.1", aq(1, 10)), ("0.2", aq(1, 5)), ("0.25", aq(1, 4)), ("0.5", aq(1, 2))]:
            pcap, uc = uniform_pcap(dv, er)
            req_lt(pcap, thm1["p_min_th45_01"], f"exclusion delta={d_lbl}, er={er_lbl}")
            ratio = thm1["p_min_th55_01"] / pcap
            print(
                f"    eps_rho={er_lbl}, delta={d_lbl:>4s}: u_c(m=0)={uc.str(6)}, "
                f"P_cap={pcap.str(6)}, P_min(TH+T,0.55,eps22=0.1)/P_cap={ratio.str(5)}"
            )

    # 5. Certified 2307.08358v1 Fig. 5 benchmarks (m = 0, xi = -3) and core P_22.
    for lbl, eta_b, del_b, p0_b, c_t, c_s, rho_bd in [
        ("right (30, 0.2)", arb(30), aq(1, 5), aq(1, 10**9), (aq(132, 100), aq(-1149, 100)), (aq(725, 100), aq(4703, 100)), ("42.89", "42.90")),
        ("left (56, 0.125)", arb(56), aq(1, 8), aq(22, 10**10), (aq(136, 100), aq(-1105, 100)), (aq(710, 100), aq(4617, 100)), ("8733.4", "8733.5")),
    ]:
        Th_b = eta_b * del_b
        j0, j2 = _j02_series(Th_b, 50)
        # Exact tachyonic-band E_- contribution to rho_pert / dot_sigma_0^2:
        rho_lb = eta_b**4 * (-2 * del_b).exp() * p0_b * 4 * (j0 + 3 * j2)
        req_lt(arb(1), rho_lb, f"rho_pert/ds0^2 > 1 ({lbl})")
        req_in(rho_lb, rho_bd[0], rho_bd[1], f"rho_lb ({lbl})")
        p_max_g = p0_b * (2 * Th_b).exp() / 2
        ep4_p = eta_b**4 * p_max_g
        i_rho = 4 * (j0 + 3 * j2) / ((2 * Th_b).exp() / 2)
        print(
            f"  2307.08358 {lbl}: Th={Th_b.str(4)}, P_max={p_max_g.str(6)}, "
            f"eta^4 P_max={ep4_p.str(6)}, I_rho={i_rho.str(7)}, rho_pert/ds0^2>={rho_lb.str(6)}"
        )
        (qt_min, qt_f, qt_h), (qs_min, qs_f, qs_h) = _sharp_p22_core_centered(Th_b, 96, c_t, c_s)
        print(f"    core P22 time : min={qt_min.str(5)}, flat={qt_f.str(5)}, H2={qt_h.str(5)}, min*eta^4P={(qt_min*ep4_p).str(5)}")
        print(f"    core P22 sigma: min={qs_min.str(5)}, flat={qs_f.str(5)}, H2={qs_h.str(5)}, min*eta^4P={(qs_min*ep4_p).str(5)}")
        req_lt(arb(1), qt_min * ep4_p, f"time P22/P_avg > 1 ({lbl})")
        req_lt(arb(1), qs_min * ep4_p, f"sigma P22/P_avg > 1 ({lbl})")


def _eft_vertex(k0, q1, q2, g0, g0p, g1, g1p, g2, g2p, u, cA, cB):
    d12 = (k0**2 - q1**2 - q2**2) / 2
    dk1 = (k0**2 + q1**2 - q2**2) / 2
    dk2 = (k0**2 + q2**2 - q1**2) / 2
    return -1 / u * (
        3 * cA * g0p * g1p * g2p
        + cB * (-d12 * g0p * g1 * g2 + dk2 * g0 * g1p * g2 + dk1 * g0 * g1 * g2p)
    )


def _int_s_even(expr: sp.Expr, s: sp.Symbol, t: sp.Symbol, s_hi: sp.Expr) -> sp.Expr:
    """Exact integral over s in [0, s_hi] of rational function with poles at +-(1+t)."""
    r = 1 + t
    ap = apart(expr, s)
    res = Integer(0)
    for term in sp.Add.make_args(ap):
        num, den = sp.fraction(term)
        if den.has(s) is False:
            P = Poly(expand(num), s)
            for (d,), cf in P.terms():
                res += cf * s_hi ** (d + 1) / (d + 1) / den
        else:
            P_d = Poly(expand(den), s)
            deg = P_d.degree()
            lc = P_d.LC()
            require(num.has(s) is False, f"unexpected s in numerator: {term}")
            if expand(den.subs(s, r)) == 0:
                if deg == 1:
                    res += (num / lc) * log((r - s_hi) / r)
                elif deg == 2:
                    res += (num / lc) * (-1 / (s_hi - r) + 1 / (-r))
                else:
                    raise RuntimeError(f"unexpected pole degree: {term}")
            else:
                req_zero(expand(den.subs(s, -r)), f"pole check at -r: {term}")
                if deg == 1:
                    res += (num / lc) * log((r + s_hi) / r)
                elif deg == 2:
                    res += (num / lc) * (-1 / (s_hi + r) + 1 / r)
                else:
                    raise RuntimeError(f"unexpected pole degree: {term}")
    return sp.expand_log(res, force=True)


def _phi_k_arb(k: int, t: arb, x: arb) -> arb:
    """Exact int_0^x u^k e^{-t u} du for k in {0, 1, 2}, t > 0, x > 0."""
    y = t * x
    if y < aq(1, 2):
        # Alternating Taylor series x^(k+1) sum_{n>=0} (-y)^n / (n! (n+k+1)).
        # For 0 < y < 1/2, 24 terms give error < (1/2)^24 / 24! < 10^-30.
        acc = arb(0)
        yp = arb(1)
        fac = arb(1)
        for n in range(24):
            term = yp / (fac * (n + k + 1))
            acc += term if n % 2 == 0 else -term
            yp = yp * y
            fac = fac * (n + 1)
        rem = yp / (fac * (24 + k + 1))
        return x ** (k + 1) * (acc + (-rem).union(rem))
    ey = (-y).exp()
    if k == 0:
        return (1 - ey) / t
    if k == 1:
        return (1 - (1 + y) * ey) / (t * t)
    return (2 - (2 + 2 * y + y * y) * ey) / (t**3)


def verify_thm3() -> None:
    """Section 4 / Theorem 3: Complete imaginary-c_s EFT one-loop spectrum."""
    print("\n=== Section 4: Theorem 3 (Imaginary-c_s EFT one-loop) ===")
    z, x, A, s = symbols("z x A s", real=True)
    t, u1, u2, v = symbols("t u1 u2 v", positive=True)

    # 1. Bispectrum checks vs 1805.12563v2 Eqs. (3.13) and (3.14).
    def k2_asymp(k0: sp.Expr, q1: sp.Expr, q2: sp.Expr, umax: sp.Expr) -> sp.Expr:
        vp = expand(_eft_vertex(
            k0, q1, q2, (1 - k0 * z) / (4 * k0**3), -(k0**2) * z / (4 * k0**3),
            1 + q1 * z, -(q1**2) * z, 1 + q2 * z, -(q2**2) * z, z, A, Integer(-1),
        ))
        vm = expand(-_eft_vertex(
            k0, q1, q2, (1 + k0 * z) / (4 * k0**3), -(k0**2) * z / (4 * k0**3),
            1 + q1 * z, -(q1**2) * z, 1 + q2 * z, -(q2**2) * z, z, A, Integer(-1),
        ))
        out = Integer(0)
        for poly_e, rate in [(vp, q1 + q2 - k0), (vm, q1 + q2 + k0)]:
            for (d,), cf in Poly(poly_e, z).terms():
                if rate == 0:
                    out += cf * umax ** (d + 1) / (d + 1)
                else:
                    out += cf * factorial(d) / rate ** (d + 1)
        return out

    one, half = Integer(1), rq(1, 2)
    S_eq = cancel(6 * k2_asymp(one, one, one, x) / 4)
    req_zero(cancel(S_eq - (rq(13, 6) * A - rq(5, 24))), "1805.12563v2 Eq. (3.13)")
    S_fold = expand(
        rq(1, 64) * (128 * k2_asymp(one, half, half, x) + 32 * k2_asymp(half, one, half, x))
    )
    req_zero(
        expand(128 * S_fold - (39 * (A - 1) + 12 * x**2 + 4 * (A + 1) * x**3)),
        "1805.12563v2 Eq. (3.14)",
    )

    # 2. Exact P_22 coefficients C_5, C_4, C_3, and C_{2,log} = 0 (full & Region A).
    q1, q2 = (1 + t + s) / 2, (1 + t - s) / 2
    vp = expand(_eft_vertex(
        one, q1, q2, (1 - z) / 4, -z / 4,
        1 + q1 * z, -(q1**2) * z, 1 + q2 * z, -(q2**2) * z, z, A, Integer(-1),
    ))
    vm = expand(-_eft_vertex(
        one, q1, q2, (1 + z) / 4, -z / 4,
        1 + q1 * z, -(q1**2) * z, 1 + q2 * z, -(q2**2) * z, z, A, Integer(-1),
    ))
    Pvp = Poly(vp, z)
    cs = [Pvp.coeff_monomial(1), Pvp.coeff_monomial(z), Pvp.coeff_monomial(z**2)]
    req_zero(
        expand(cs[2] - ((1 + t) ** 2 - s**2) / 64 * (3 * A * ((1 + t) ** 2 - s**2) + 3 * (1 - s**2) - 2 * s**2 * t - t**2)),
        "Thm 3 v_+ c_2",
    )
    req_zero(
        expand(cs[1] + rq(1, 32) * (s**4 * (t + 1) + s**2 * (-(t**3) + t**2 + 6 * t + 2) + 3 * t**3 + 7 * t**2 + t - 3)),
        "Thm 3 v_+ c_1",
    )
    req_zero(expand(cs[0] + rq(1, 8) * t * (t + 2) * (1 - s**2)), "Thm 3 v_+ c_0")

    def J_abm(a: int, b: int, m: int) -> sp.Expr:
        pw = a + b + 1 - m
        # Substitute w = 1 + v in [1, 2] for exact rational integration.
        w = symbols("w", positive=True)
        P = Poly(expand((w - 1) ** b + (w - 1) ** a), w)
        val = Integer(0)
        for (d,), cf in P.terms():
            e = d - (m + 1)
            if e == -1:
                val += cf * log(2)
            else:
                val += cf * (Integer(2) ** (e + 1) - 1) / (e + 1)
        return expand(factorial(m) * val / pw)

    req_zero(expand(J_abm(1, 1, 1) - (log(2) - rq(1, 2))), "J(1,1,1)")
    req_zero(expand(J_abm(2, 1, 2) - (log(2) - rq(1, 2))), "J(2,1,2)")
    req_zero(expand(J_abm(2, 1, 0) - rq(1, 8)), "J(2,1,0)")
    req_zero(expand(J_abm(2, 1, 1) - (1 - log(2)) / 3), "J(2,1,1)")
    req_zero(expand(J_abm(1, 1, 0) - 2 * (1 - log(2)) / 3), "J(1,1,0)")
    # Verify P_22 UV asymptotic: |K_2|^2 / (q1^2 q2^2) ~ (81/16)(A - 1)^2 t^{-4}.
    Pvm = Poly(vm, z)
    k2_inf = sum(
        (
            Pvp.coeff_monomial(z**d) * factorial(d) / t ** (d + 1)
            + Pvm.coeff_monomial(z**d) * factorial(d) / (2 + t) ** (d + 1)
            for d in range(3)
        ),
        Integer(0),
    )
    eps_uv = symbols("eps_uv", positive=True)
    p22_uv_lead = cancel((k2_inf**2 / (q1**2 * q2**2) * t**4).subs(t, 1 / eps_uv)).subs(eps_uv, 0)
    req_zero(expand(p22_uv_lead - rq(81, 16) * (A - 1) ** 2), "Thm 3 P_22 UV t^-4")
    LT = symbols("LT")
    C_f = {5: Integer(0), 4: Integer(0), 3: Integer(0)}
    C_a = {5: Integer(0), 4: Integer(0), 3: Integer(0)}
    clog_f, clog_a = Integer(0), Integer(0)
    I_regA_map: dict[tuple[int, int], sp.Expr] = {}
    for a in [2, 1, 0]:
        for b in range(a, -1, -1):
            mult = 1 if a == b else 2
            f_ab = cs[a] * cs[b] / (q1**2 * q2**2)
            If = _int_s_even(f_ab, s, t, one)
            Ia = _int_s_even(f_ab, s, t, 1 - t)
            I_regA_map[(a, b)] = Ia
            # Verify antiderivative of _int_s_even via differentiation at generic s_hi.
            sh = symbols("sh", positive=True)
            req_zero(cancel(diff(_int_s_even(f_ab, s, t, sh), sh) - f_ab.subs(s, sh)), f"I_{a}{b} deriv")
            mmax = a + b - 1
            if mmax < 0:
                continue
            sf = expand(series(If, t, 0, mmax + 1).removeO()).subs(log(t), LT)
            sa = expand(series(Ia, t, 0, mmax + 1).removeO()).subs(log(t), LT)
            Pf = Poly(expand(sf), t)
            Pa = Poly(expand(sa), t)
            for m in range(mmax + 1):
                pw = a + b + 1 - m
                cff = Pf.coeff_monomial(t**m)
                cfa = Pa.coeff_monomial(t**m)
                if pw >= 3:
                    require(cff.has(LT) is False and cfa.has(LT) is False, f"no log at x^{pw}")
                    C_f[pw] += mult * cff * J_abm(a, b, m)
                    C_a[pw] += mult * cfa * J_abm(a, b, m)
                elif pw == 2:
                    clog_f += -mult * expand(cff).coeff(LT, 1) * J_abm(a, b, m)
                    clog_a += -mult * expand(cfa).coeff(LT, 1) * J_abm(a, b, m)

    C5_exp = rq(3, 800) * (2 * log(2) - 1) * (A + 1) ** 2
    C4_exp = (A + 1) * (15 * (3 - 4 * log(2)) * A + 5 + 4 * log(2)) / 640
    C3_exp = (
        A**2 * (8 * log(2) - 5) / 32
        + A * (log(2) - 1) / 20
        + (16 * log(2) - 19) / 480
    )
    req_zero(expand(C_f[5] - C5_exp), "Thm 3 C_5(A)")
    req_zero(expand(C_f[4] - C4_exp), "Thm 3 C_4(A)")
    req_zero(expand(C_f[3] - C3_exp), "Thm 3 C_3(A)")
    for pw in [5, 4, 3]:
        req_zero(expand(C_f[pw] - C_a[pw]), f"Thm 3 C_{pw} full == regA")
    req_zero(expand(clog_f), "Thm 3 P_22 C_{2,log} full = 0")
    req_zero(expand(clog_a), "Thm 3 P_22 C_{2,log} regA = 0")
    req_zero(expand(C5_exp.subs(A, -1)), "Thm 3 C_5(-1) = 0")
    req_zero(expand(C4_exp.subs(A, -1)), "Thm 3 C_4(-1) = 0")
    req_zero(expand(C3_exp.subs(A, -1) - rq(7, 240) * (8 * log(2) - 5)), "Thm 3 C_3(-1)")
    # Verify displayed I_{ab}^A(t) small-t expansions.
    s22 = expand(series(I_regA_map[(2, 2)], t, 0, 3).removeO())
    req_zero(
        expand(s22 - (rq(3, 160) * (A + 1) ** 2 + (rq(3, 32) * A**2 + rq(7, 80) * A - rq(1, 160)) * t + (rq(3, 16) * A**2 - rq(1, 80)) * t**2)),
        "Thm 3 I_22^A(t)",
    )
    s21 = expand(series(I_regA_map[(2, 1)], t, 0, 3).removeO()).subs(log(t), LT)
    req_zero(expand(s21.coeff(t, 0) - (A + 1) / 20), "Thm 3 I_21^A t^0")
    req_zero(expand(s21.coeff(t, 1) + (rq(3, 40) * A + rq(1, 4))), "Thm 3 I_21^A t^1")
    req_zero(expand(expand(s21.coeff(t, 2)).coeff(LT, 1) + rq(1, 2)), "Thm 3 I_21^A t^2 ln t")
    s11 = expand(series(I_regA_map[(1, 1)], t, 0, 2).removeO()).subs(log(t), LT)
    req_zero(expand(s11.coeff(t, 0) - rq(7, 40)), "Thm 3 I_11^A t^0")
    req_zero(expand(expand(s11.coeff(t, 1)).coeff(LT, 1) - 1), "Thm 3 I_11^A t ln t")
    req_zero(expand(series(I_regA_map[(2, 0)], t, 0, 1).removeO()), "Thm 3 I_20^A = O(t)")
    req_zero(expand(series(I_regA_map[(1, 0)], t, 0, 1).removeO()), "Thm 3 I_10^A = O(t)")
    req_zero(expand(series(I_regA_map[(0, 0)], t, 0, 2).removeO()), "Thm 3 I_00^A = O(t^2)")
    # Check 2503.18516v2 Eq. (3.2) and (3.8) prefactors (missing (2 pi)^-3).
    req_zero(cancel(144 * (2 * pi) / (2 * pi**2 * (2 * pi) ** 3) - 18 / pi**4), "Eq. (3.2) 18/pi^4")
    req_zero(cancel(rq(18, 1) * 4 / 64 - rq(9, 8)), "Eq. (3.2) -> 9/8")
    req_zero(cancel(96 / (2 * pi) ** 3 - 12 / pi**3), "Eq. (3.8) 12/pi^4")
    # Check Eq. (3.8) -> Eq. (3.10): 12/pi^4 * (2 pi^2)^2 * (1/8) * (3/8) = 9/4.
    req_zero(cancel(rq(12, 1) * 4 * rq(1, 8) * rq(3, 8) - rq(9, 4)), "Eq. (3.8) -> 9/4")

    # 3. Exact P_13: (9/32)(A^2 - 1) x^2 ln x and vanishing x^2 at A = -1.
    a_s, b_s, eps, al, be, v1, v2, r_s, y1, y2, tt, uu = symbols(
        "a_s b_s eps al be v1 v2 r_s y1 y2 tt uu", positive=True
    )
    pp1, pp2 = (a_s + b_s) / 2, 1 + (a_s - b_s) / 2
    V1_pA = expand(_eft_vertex(
        one, pp1, pp2, (1 - u1) / 4, -u1 / 4,
        1 + pp1 * u1, -(pp1**2) * u1, 1 + pp2 * u1, -(pp2**2) * u1, u1, A, Integer(-1),
    ))
    V1_mA = expand(-_eft_vertex(
        one, pp1, pp2, (1 + u1) / 4, -u1 / 4,
        1 + pp1 * u1, -(pp1**2) * u1, 1 + pp2 * u1, -(pp2**2) * u1, u1, A, Integer(-1),
    ))
    V2_A = expand(_eft_vertex(
        pp2, one, pp1, (1 - pp2 * u2) / 4, -(pp2**2) * u2 / 4,
        1 + u2, -u2, 1 + pp1 * u2, -(pp1**2) * u2, u2, A, Integer(-1),
    ))
    I1_p = sum(
        (cf * factorial(d) / a_s ** (d + 1) for (d,), cf in Poly(V1_pA.subs(b_s, 0), u1).terms()),
        Integer(0),
    )
    I1_m = sum(
        (cf * factorial(d) / (2 + a_s) ** (d + 1) for (d,), cf in Poly(V1_mA.subs(b_s, 0), u1).terms()),
        Integer(0),
    )
    v2_u2 = Poly(V2_A, u2).coeff_monomial(u2**2)
    pref_b0 = 2 / ((a_s / 2) ** 2 * (1 + a_s / 2) ** 2)
    req_zero(
        cancel(pref_b0 * I1_p * v2_u2.subs(b_s, 0) - rq(9, 64) * (A**2 - 1) * (a_s + 2) ** 2 / a_s),
        "Thm 3 P_13 I_u1_p[u2^2]",
    )
    req_zero(
        cancel(pref_b0 * I1_m * v2_u2.subs(b_s, 0) + rq(9, 64) * (A**2 - 1) * a_s**2 / (a_s + 2)),
        "Thm 3 P_13 I_u1_m[u2^2]",
    )
    # Check P_13 x^2 ln x = (1/2) * (9/16)(A^2 - 1) = (9/32)(A^2 - 1).
    req_zero(
        cancel(rq(1, 2) * cancel(a_s * pref_b0 * I1_p * v2_u2.subs(b_s, 0)).subs(a_s, 0) - rq(9, 32) * (A**2 - 1)),
        "Thm 3 P_13 x^2 ln x coeff",
    )
    # Check exact V2_A[u2^2](A=-1) (divisible by b_s).
    req_zero(
        expand(v2_u2.subs(A, -1) + rq(1, 32) * b_s * (a_s + b_s) * (a_s - b_s + 2) * (a_s**2 + 2 * a_s - 2 * b_s + 4)),
        "Thm 3 V2_A[u2^2](A=-1) exact",
    )
    # Check P_13 Part A UV (a = 1/eps, u_i = w_i * eps) leading g_0 and g_1.
    # Note 2 / (pp1^2 pp2^2) = 32 eps^4 / [(1 + b eps)^2 (1 + (2 - b) eps)^2],
    # and [(1 + b eps)(1 + (2 - b) eps)]^{-2} = 1 - 4 eps + O(eps^2).
    w1, w2 = symbols("w1 w2", positive=True)
    uv_num = expand(
        32 * eps**4
        * (V1_pA + V1_mA * (1 - 2 * eps * w1 + 2 * eps**2 * w1**2 - rq(4, 3) * eps**3 * w1**3 + rq(2, 3) * eps**4 * w1**4))
        * V2_A
    ).subs({a_s: 1 / eps, u1: w1 * eps, u2: w2 * eps})
    uv_num_p = Poly(expand(uv_num), eps)
    uv_0 = expand(uv_num_p.coeff_monomial(1))
    uv_1 = expand(uv_num_p.coeff_monomial(eps) - 4 * uv_0)
    g0_exp = -rq(1, 32) * w1 * (b_s - 1) * ((3 * A - 1) * w1**2 - 4 * w1 - 4)
    g1_exp = rq(1, 64) * w1 * (3 * (A + 1) - 2 * b_s) * ((3 * A - 1) * w1**2 - 4 * w1 - 4)
    req_zero(expand(uv_0 - g0_exp * w2), "Thm 3 P_13 UV eps^0 = g_0 * w2")
    req_zero(expand(uv_1.coeff(w2, 2) - g1_exp), "Thm 3 P_13 UV g_1")
    req_zero(expand(g1_exp.subs(A, -1) - rq(1, 8) * b_s * w1 * (w1**2 + w1 + 1)), "Thm 3 P_13 UV g_1(A=-1)")
    # Check general-A scaled r -> 0 leading kernel (3/32) y1 (A+1) ((3A-1) y1 - 4) v2 / r.
    k13_gen = cancel(
        (2 / (pp1**2 * pp2**2) * V1_pA * V2_A).subs(
            {a_s: al * eps, b_s: be * eps, u1: v1 / eps, u2: v2 / eps}
        )
    )
    cx2_gen = cancel(k13_gen * eps**2).subs(eps, 0)
    expr_gen = cancel(cx2_gen.subs({al: y1 / (r_s * v2), be: y2 / v2, v1: r_s * v2}) / (r_s * v2))
    r_res = cancel(r_s * expr_gen).subs(r_s, 0)
    req_zero(
        expand(r_res - v2 * rq(3, 32) * y1 * (A + 1) * ((3 * A - 1) * y1 - 4)),
        "Thm 3 P_13 r^-1 residue",
    )
    # Check scaled (a,b ~ 1/x, u1,u2 ~ x) x^2 coeff at A = -1 integrates to 0.
    expr_m1 = cancel(expr_gen.subs(A, -1))
    expr_m1_exp = (
        v2 * (r_s * y2**2 + r_s * y2 + y1 * y2 - y1) * (r_s * y1 * y2 - r_s * y2 + y1**2 + y1)
        / (2 * (y1 + r_s * y2) ** 2)
    )
    req_zero(cancel(expr_m1 - expr_m1_exp), "Thm 3 expr_m1 exact")
    req_zero(cancel(expr_m1 - v2 * expr_m1.subs(v2, 1)), "Thm 3 expr_m1 linear in v2")
    e_tu = cancel((expr_m1.subs(v2, 1) / 2).subs({y1: tt * uu, y2: tt * (1 - uu)}) * tt)
    e_ru = sum((cf * factorial(d) for (d,), cf in Poly(expand(e_tu), tt).terms()), Integer(0))
    # Integrate e_ru over r_s in [0, 1] by substituting w = uu + r_s*(1 - uu) in [uu, 1].
    w_s = symbols("w_s", positive=True)
    e_wu = cancel(e_ru.subs(r_s, (w_s - uu) / (1 - uu)) / (1 - uu))
    P_w = Poly(expand(cancel(e_wu * w_s**2)), w_s)
    Ir = Integer(0)
    for (d,), cf in P_w.terms():
        pw = d - 2
        if pw == -1:
            Ir += cf * (-log(uu))
        else:
            Ir += cf * (1 - uu ** (pw + 1)) / (pw + 1)
    Ir_exp = -rq(3, 2) * uu**2 - 2 * uu * log(uu) + rq(3, 2) * uu - rq(3, 4)
    req_zero(cancel(expand(Ir - Ir_exp)), "Thm 3 P_13(A=-1) I_r(u)")
    # int_0^1 Ir_exp du = -1/2 - 2*(-1/4) + 3/4 - 3/4 = 0.
    req_zero(rq(-1, 2) - 2 * rq(-1, 4) + rq(3, 4) - rq(3, 4), "Thm 3 P_13(A=-1) x^2 = 0")

    # 4. Quartic H_4^{LT} and 5 exact quantum boundary-layer exponent identities.
    d1, d2, d3 = -rq(9, 4) * A**2, rq(3, 2) * A, -rq(1, 4)
    p4_lt = -rq(9, 4) * d1 - rq(3, 4) * d2 + rq(15, 4) * d3
    req_zero(expand(p4_lt - rq(3, 16) * (3 * A + 1) * (9 * A - 5)), "Thm 3 P_4^{LT}")
    req_zero(p4_lt.subs(A, -rq(1, 3)), "Thm 3 P_4^{LT}(A=-1/3)=0")
    req_zero(p4_lt.subs(A, -1) - rq(21, 4), "Thm 3 P_4^{LT}(A=-1)=21/4")
    p1, p2, x_s = symbols("p1 p2 x_s", positive=True)
    t_s = p1 + p2 - 1
    req_zero(expand(2 * (x_s - p1 * u2) + t_s * u2 - (2 * (x_s - u2) + (1 - p1) * u2 + p2 * u2)), "Q-id 1")
    req_zero(expand(2 * (x_s - p1 * u2) + t_s * u2 - (2 * (x_s - p1 * u2) + (p1 - 1) * u2 + p2 * u2)), "Q-id 2")
    req_zero(expand((1 + p1 - p2) * u2 + 2 * (x_s - p1 * u2) - ((x_s - p1 * u2) + (x_s - p2 * u2) + u2)), "Q-id 3")
    req_zero(expand((1 + p1 - p2) * u2 + 2 * (x_s - u2) - ((x_s - u2) + (x_s - p2 * u2) + p1 * u2)), "Q-id 4")
    req_zero(
        expand(2 * (x_s - p1 * u2) + 2 * (x_s - p2 * u2) + t_s * u2 - (x_s + (x_s - p1 * u2) + (x_s - p2 * u2) + (x_s - u2))),
        "Q-id 5",
    )
    req_zero(expand((p1 + p2 - 1) * u1 + (1 + p1 - p2) * u1 + 2 * (x_s - p1 * u1) - 2 * x_s), "Q-id 6")
    req_zero(
        expand(2 * p1 * u1 + (1 + p1 + p2) * (u2 - u1) + 2 * (x_s - p1 * u2) - (2 * x_s + (1 + p2 - p1) * (u2 - u1))),
        "Q-id 7 (Part B)",
    )

    # 5. Certified arb values of C_5, C_4, C_3 and 1D Region-A P_22 (fm*fm) for A^2 at x = 1000
    #    and full (A = -1, -1/3, 0, 1) at x = 15/2, 10, 50.
    ln2 = arb(2).log()
    c5_0 = aq(3, 800) * (2 * ln2 - 1)
    c3_a2 = (8 * ln2 - 5) / 32
    c3_m1 = aq(7, 240) * (8 * ln2 - 5)
    print(f"  C_5/(A+1)^2={c5_0.str(10)}, C_3[A^2]={c3_a2.str(10)}, C_3(-1)={c3_m1.str(10)}")
    req_in(c5_0, "0.00144860", "0.00144861", "C5_0")
    req_in(c3_a2, "0.0170367", "0.0170369", "C3[A^2]")
    req_in(c3_m1, "0.0159010", "0.0159011", "C3(-1)")

    # Exact closed-form I_22^{A^2}(t) in Region A: (9/256) int_0^{1-t} ((1+t)^2 - s^2)^2 ds.
    # Verify exact polynomial and certify P_22^{A^2, regA}(x=1000) via log-t Taylor/box!
    i22_a2 = expand(I_regA_map[(2, 2)]).coeff(A, 2)
    req_zero(
        expand(i22_a2 - rq(9, 256) * sp.integrate(((1 + t) ** 2 - s**2) ** 2, (s, 0, 1 - t))),
        "Thm 3 I_22^{A^2}(t) exact",
    )
    P_i22 = Poly(i22_a2, t)
    i22_coeffs = [aq(int(Rational(P_i22.coeff_monomial(t**d)).p), int(Rational(P_i22.coeff_monomial(t**d)).q)) for d in range(P_i22.degree() + 1)]

    def p22_a2_regA(xv: arb) -> arb:
        # Integrate int_0^1 I_22^{A^2}(t) * phi_2(t, x)^2 dt using exact
        # int_0^1 t^m phi_2(t, x)^2 dt = x^(5-m) J(2,2,m) - int_1^inf t^m phi_2(t, x)^2 dt
        # for m = 0, 1, 2, 3! (Since phi_2(t, x) <= 2/t^3, int_1^inf t^m * 4/t^6 = 4/(5-m)!)
        # For m = 4, 5: t^m phi_2^2 <= 4 t^(m-6) on [1/x, 1] and t^m x^6/9 on [0, 1/x].
        j_vals = [
            (2 * ln2 - 1) / 5,               # J(2,2,0)
            (3 - 4 * ln2) / 4,               # J(2,2,1)
            (8 * ln2 - 5) / 6,               # J(2,2,2)
            aq(1, 4),                        # J(2,2,3)
        ]
        # Verify j_vals against J_abm!
        acc = arb(0)
        for m in range(4):
            tail = arb(0).union(aq(4, 5 - m))
            acc += i22_coeffs[m] * (xv ** (5 - m) * j_vals[m] - tail)
        for m in range(4, len(i22_coeffs)):
            # On [0, 1/x]: <= x^(5-m) / (9(m+1)); on [1/x, 1]: <= 4 int t^(m-6) dt.
            ub = xv ** (5 - m) / (9 * (m + 1))
            if m == 4:
                ub += 4 * (xv - 1)
            elif m == 5:
                ub += 4 * xv.log()
            else:
                ub += aq(4, m - 5)
            acc += i22_coeffs[m] * arb(0).union(ub)
        return acc

    # Verify J(2,2,0..3) symbolically before calling p22_a2_regA!
    req_zero(expand(J_abm(2, 2, 0) - (2 * log(2) - 1) / 5), "J(2,2,0)")
    req_zero(expand(J_abm(2, 2, 1) - (3 - 4 * log(2)) / 4), "J(2,2,1)")
    req_zero(expand(J_abm(2, 2, 2) - (8 * log(2) - 5) / 6), "J(2,2,2)")
    req_zero(expand(J_abm(2, 2, 3) - rq(1, 4)), "J(2,2,3)")
    x1k = arb(1000)
    p1k = p22_a2_regA(x1k)
    c4_a2 = aq(9, 128) - aq(3, 32) * ln2
    c3_eff = (p1k - c5_0 * x1k**5 - c4_a2 * x1k**4) / x1k**3
    print(f"  P_22^{{A^2,regA}}(x=1000) extracted x^3 coeff = {c3_eff.str(9)} (vs {c3_a2.str(9)}; 1/3 is {(c3_a2/3).str(7)})")
    req_in(c3_eff, "0.01698", "0.01700", "x=1000 series c3_eff")
    req_lt(c3_a2 / 3 + aq(1, 100), c3_eff, "x=1000 rules out (8 ln 2 - 5)/96")
    # Direct certified quadrature of P_22^{A^2, regA}(x=1000) in w = t * x (no J(2,2,m) used):
    # int_0^1 I_22(t) phi_2(t, x)^2 dt = x^5 int_0^x I_22(w/x) psi(w)^2 dw,
    # where psi(w) = int_0^1 u^2 e^{-w u} du = (2 - e^{-w}(w^2 + 2w + 2)) / w^3.
    def _psi_tay(wt: list[arb]) -> list[arb]:
        n = len(wt)
        if wt[0] < arb(1):
            # psi(w) = sum_{k>=0} (-w)^k / (k! (k + 3)); for 0 <= w < 1, truncate at k = 28.
            # On [0, 1), |d^j/dw^j R_28(w)| / j! <= sum_{k>=28} C(k,j) / (k! (k+3)) <= e / (28 - j)!.
            acc_p = [arb(0)] * n
            pw = [arb(1)] + [arb(0)] * (n - 1)
            fac = arb(1)
            nw = tscale(arb(-1), wt)
            for kk in range(28):
                if kk > 0:
                    fac *= kk
                    pw = tmul(pw, nw)
                acc_p = tadd(acc_p, tscale(arb(1) / (fac * (kk + 3)), pw))
            # Only called with wt = [w0, 1, 0, ...] (linear in s).
            require(all(wt[j] == 0 for j in range(2, n)) and wt[1] == 1, "psi_tay linear")
            eb = arb(3)
            for j in range(n):
                fj = arb(1)
                for mm_i in range(1, 28 - j + 1):
                    fj *= mm_i
                rb = eb / fj
                acc_p[j] += (-rb).union(rb)
            return acc_p
        one_t = [arb(1)] + [arb(0)] * (n - 1)
        w2t = tmul(wt, wt)
        w3t = tmul(wt, w2t)
        emw = texp(tscale(arb(-1), wt))
        poly_t = tadd(tadd(w2t, tscale(arb(2), wt)), tscale(arb(2), one_t))
        return tdiv(tsub(tscale(arb(2), one_t), tmul(emw, poly_t)), w3t)

    def _i22_tay(wt: list[arb], xv: arb) -> list[arb]:
        n = len(wt)
        tt_t = tscale(arb(1) / xv, wt)
        res = [i22_coeffs[-1]] + [arb(0)] * (n - 1)
        for d in range(len(i22_coeffs) - 2, -1, -1):
            res = tmul(res, tt_t)
            res[0] += i22_coeffs[d]
        return res

    def _p1k_lin(w0: arb, n: int) -> list[arb]:
        wt = [w0, arb(1)] + [arb(0)] * (n - 2)
        ps = _psi_tay(wt)
        return tmul(_i22_tay(wt, x1k), tmul(ps, ps))

    def _p1k_log(u0: arb, n: int) -> list[arb]:
        # w = e^u, dw = w du.
        ut = [u0, arb(1)] + [arb(0)] * (n - 2)
        wt = texp(ut)
        ps = _psi_tay(wt)
        return tmul(wt, tmul(_i22_tay(wt, x1k), tmul(ps, ps)))

    p1k_quad = x1k**5 * (
        taylor_integrate(_p1k_lin, arb(0), aq(1, 2), 40, order=7)
        + taylor_integrate(_p1k_lin, aq(1, 2), arb(1), 40, order=7)
        + taylor_integrate(_p1k_log, arb(0), arb(30).log(), 120, order=7)
        + taylor_integrate(_p1k_log, arb(30).log(), x1k.log(), 80, order=7)
    )
    require(p1k_quad.overlaps(p1k), "P_22^{A^2,regA}(1000) quad overlaps series")
    c3_quad = (p1k_quad - c5_0 * x1k**5 - c4_a2 * x1k**4) / x1k**3
    print(f"  P_22^{{A^2,regA}}(x=1000) direct-quad x^3 coeff = {c3_quad.str(7)}")
    req_in(c3_quad, "0.0169", "0.0171", "x=1000 direct quad c3_eff")
    req_lt(c3_a2 / 3 + aq(1, 100), c3_quad, "x=1000 direct quad rules out (8 ln 2 - 5)/96")
    x10 = arb(10)
    n_t = 200
    ht = arb(1) / n_t
    p10_box = arb(0)
    for i in range(n_t):
        t_lo = i * ht
        t_hi = t_lo + ht
        tb = t_lo.union(t_hi)
        # phi_2(t, x) is strictly decreasing in t >= 0.
        ph_lo = _phi_k_arb(2, t_hi, x10)
        ph_hi = x10**3 / 3 if i == 0 else _phi_k_arb(2, t_lo, x10)
        ph_b = ph_lo.union(ph_hi)
        iv_b = sum((i22_coeffs[d] * tb**d for d in range(len(i22_coeffs))), arb(0))
        p10_box += ht * iv_b * ph_b * ph_b
    p10_ser = p22_a2_regA(x10)
    require(p10_box.overlaps(p10_ser), "P_22^{A^2,regA}(10) box overlaps series")
    print(f"  P_22^{{A^2,regA}}(x=10): series={p10_ser.str(7)}, direct_box={p10_box.str(5)}")
    for xl, xv in [("7.5", aq(15, 2)), ("10", arb(10)), ("50", arb(50))]:
        vals = []
        for al_s, av in [("-1", arb(-1)), ("-1/3", aq(-1, 3)), ("0", arb(0)), ("1", arb(1))]:
            c5 = c5_0 * (av + 1) ** 2
            c4 = (av + 1) * (15 * (3 - 4 * ln2) * av + 5 + 4 * ln2) / 640
            c3 = av**2 * c3_a2 + av * (ln2 - 1) / 20 + (16 * ln2 - 19) / 480
            poly_v = c5 * xv**5 + c4 * xv**4 + c3 * xv**3
            vals.append(f"A={al_s}:{poly_v.str(7)}")
        print(f"  P_22_asymp(x={xl}): " + ", ".join(vals))


def verify_thm4() -> None:
    """Section 5 / Theorem 4: WKB dispersion concavity and UV self-regulation."""
    print("\n=== Section 5: Theorem 4 (WKB concavity & UV self-regulation) ===")
    q, m, v, k1, k2, k3, eta, lam = symbols("q m v k1 k2 k3 eta lam", positive=True)
    # 1. Exact rationalization of S(q)^2 / q^2 and strict concavity of Phi(q).
    D = sqrt(4 * q**2 + m**2 / 4)
    S2_q2 = (D - (q**2 + m / 2)) / q**2
    rat_form = 4 / (D + m / 2) - 1
    req_zero(simplify(S2_q2 - rat_form), "Thm 4 S^2/q^2 rationalization")
    # Check h(q)^2 = (4-m)/m - (16/m^3) q^2 + O(q^4) => h(q) = |c_s| (1 - 8 q^2 / (m^2 (4-m)) + ...).
    h2_ser = expand(series(rat_form, q, 0, 5).removeO())
    req_zero(cancel(h2_ser.coeff(q, 0) - (4 - m) / m), "Thm 4 h(0)^2 = (4-m)/m")
    req_zero(cancel(h2_ser.coeff(q, 2) + 16 / m**3), "Thm 4 h^2 q^2 coeff = -16/m^3")
    # Check alpha_m = 8 / (m (4 - m)^2) and 2604.01035v2 Eqs. (23)-(24) at m = 2.
    alpha_m = 8 / (m * (4 - m) ** 2)
    req_zero(cancel(alpha_m.subs(m, 2) - 1), "Thm 4 alpha_2 = 1")
    ratio_fold = (eta**2 / (3 * alpha_m.subs(m, 2) * k1 * k2 * k3)) / (lam**3 / (3 * k1**3))
    ratio_fold = ratio_fold.subs({eta: lam / sqrt(2), k1: k2 + k3})
    f_24 = rq(1, 2) * ((k2 + k3) / k2 + (k2 + k3) / k3) / lam
    req_zero(cancel(ratio_fold - f_24), "Thm 4 matches 2604.01035v2 Eqs. (23)-(24)")
    # Check exact Phi(sqrt(4-m)) = pi (1 - sqrt(m)/2) via substitution w = D + m/2 in [m, 4]:
    # 4 q^2 = w(w - m) => q = sqrt(w(w-m))/2, dq = (2w - m) / (4 sqrt(w(w-m))) dw,
    # h = sqrt((4 - w)/w), so h dq = (2w - m) sqrt(4 - w) / (4 w sqrt(w - m)) dw.
    # Let w = m + (4 - m) sin^2(th), or verify antiderivative in t = sqrt((4 - w)/(w - m)) in (0, inf)!
    tt = symbols("tt", positive=True)
    w_t = (4 + m * tt**2) / (1 + tt**2)
    dw_t = -diff(w_t, tt)
    integrand_t = simplify(
        (2 * w_t - m) * tt / (4 * w_t) * dw_t
    )
    # Exact antiderivative: 2 atan(t) - sqrt(m) atan(sqrt(m) t / 2) - (4 - m) t / (2 (1 + t^2)).
    F_t = 2 * sp.atan(tt) - sqrt(m) * sp.atan(sqrt(m) * tt / 2) - (4 - m) * tt / (2 * (1 + tt**2))
    req_zero(cancel(diff(F_t, tt) - integrand_t), "Thm 4 Phi_max antiderivative")
    req_zero(simplify(F_t.subs(tt, 0)), "Thm 4 Phi_max F(0)=0")
    req_zero(simplify(sp.limit(F_t, tt, sp.oo) - pi * (1 - sqrt(m) / 2)), "Thm 4 Phi_max = pi(1-sqrt(m)/2)")

    # 2. Exact A = -1 WKB integral: int_0^1 v^2 / ((1+v)^3 (1+v^3)) dv.
    iv_expr = v**2 / ((1 + v) ** 3 * (1 + v**3))
    F_iv = sp.integrate(iv_expr, v)
    req_zero(cancel(diff(F_iv, v) - iv_expr), "Thm 4 A=-1 antiderivative")
    iv_val = simplify(F_iv.subs(v, 1) - F_iv.subs(v, 0))
    c_wkb_m1_sym = rq(2, 3) * iv_val
    req_zero(
        simplify(c_wkb_m1_sym - (4 * sqrt(3) * pi / 243 - rq(1, 18))),
        "Thm 4 A=-1 WKB coeff",
    )
    c_wkb_m1 = arb(4) * arb(3).sqrt() * arb.pi() / 243 - aq(1, 18)
    req_in(c_wkb_m1, "0.0340147", "0.0340148", "c_wkb_m1")

    # 3. Certified C_WKB via Taylor integration of v^2 / ((1+v)(1+v^3)^(5/3)) on [0, 1].
    def iv_fn(v0: arb, n: int) -> list[arb]:
        vt = [v0, arb(1)] + [arb(0)] * (n - 2)
        one = [arb(1)] + [arb(0)] * (n - 1)
        v2 = tmul(vt, vt)
        v3 = tmul(vt, v2)
        den = tmul(tadd(one, vt), tpow_rat(tadd(one, v3), 5, 3))
        return tdiv(v2, den)

    Iv = taylor_integrate(iv_fn, arb(0), arb(1), 60, order=7)
    beta_val = aq(1, 2).gamma() * aq(4, 3).gamma() / aq(11, 6).gamma()
    four_m13 = (-arb(4).log() / 3).exp()
    c_wkb = aq(9, 16) * four_m13 * aq(1, 2) * beta_val * aq(1, 3) * aq(5, 3).gamma() * 2 * Iv
    req_in(Iv, "0.11166806", "0.11166807", "I_v")
    req_in(c_wkb, "0.02003523", "0.02003524", "C_WKB")
    print(f"  I_v={Iv.str(12)}, C_WKB={c_wkb.str(12)}, C_WKB(-1)={c_wkb_m1.str(10)}")

    # 4. Benchmark table (Table 4) at P_target = 5e-3, P_0 = 2.1e-9, conditional on
    #    Eq. (34) of the unrefereed preprint arXiv:2606.18248v3 (taken without proof;
    #    no theorem in proof.md depends on it).
    p_tgt = aq(5, 1000)
    p0 = aq(21, 10**10)
    tgt = p_tgt / p0

    def p_ratio_34(ev: arb, mv: arb) -> arb:
        lv = 2 * ev
        rho = (mv * ev * ev - aq(9, 4)).sqrt()
        c34 = aq(3, 4)
        num = abs(acb(c34, rho / 2).gamma()) ** 4
        den = abs(acb(c34, (lv + rho) / 2).gamma()) ** 2 * abs(acb(c34, (lv - rho) / 2).gamma()) ** 2
        return num / den

    t4_bounds = {
        "0": (("16.6471", "16.6473"), ("3.6818", "3.6820"), ("0.79528", "0.79529")),
        "-1": (("7.81289", "7.81291"), ("0.37919", "0.37921"), ("0.085368", "0.085370")),
        "-2": (("4.62285", "4.62287"), ("0.035666", "0.035668"), ("0.011129", "0.011130")),
        "-2.5": (("3.53759", "3.53761"), ("0.0056554", "0.0056556"), ("0.0026891", "0.0026892")),
    }
    for xi_l, mv, lo_i, hi_i in [
        ("0", arb(3), 16, 18),
        ("-1", arb(2), 7, 9),
        ("-2", arb(1), 4, 5),
        ("-2.5", aq(1, 2), 3, 4),
    ]:
        a, b = arb(lo_i), arb(hi_i)
        for _ in range(45):
            mm = (a + b) / 2
            pm = p_ratio_34(mm, mv)
            if pm < tgt:
                a = mm
            elif pm > tgt:
                b = mm
            else:
                break
        req_lt(p_ratio_34(a, mv), tgt, f"Eq. (34) lo xi={xi_l}")
        req_lt(tgt, p_ratio_34(b, mv), f"Eq. (34) hi xi={xi_l}")
        et = a.union(b)
        gam_v = arb(4) / (4 - mv)
        al_v = arb(8) / (mv * (4 - mv) ** 2)
        p22_rel = p_tgt * c_wkb * gam_v**2 * (aq(5, 3) * (et * et / al_v).log()).exp()
        p22_m1 = p_tgt * c_wkb_m1 * gam_v**2 * (et * et / al_v) * et.log()
        naive = et**6 * p_tgt
        b_et, b_rel, b_m1 = t4_bounds[xi_l]
        req_in(et, b_et[0], b_et[1], f"Table 4 eta_p xi={xi_l}")
        req_in(p22_rel, b_rel[0], b_rel[1], f"Table 4 p22_rel xi={xi_l}")
        req_in(p22_m1, b_m1[0], b_m1[1], f"Table 4 p22_m1 xi={xi_l}")
        print(
            f"  xi={xi_l:>4s} (m={mv.str(3)}): eta_p={et.str(7)}, gamma={gam_v.str(5)}, "
            f"alpha_m={al_v.str(6)}, P22_WKB/(P(A+1)^2)={p22_rel.str(6)}, "
            f"P22_WKB(A=-1)/P={p22_m1.str(6)}, eta^6*P={naive.str(6)}"
        )


def _certify_i_sq() -> arb:
    """Certified I_sq = int_0^inf Q K_1(Q) (int_0^Q q^3 K_1(q) dq) dQ.

    Uses f(q) = q K_1(q) and g(q) = K_0(q), obeying f' = -q g, g' = -f / q,
    with exact monotonicity (both f and g strictly decreasing on (0, inf))
    and 0 < f(q) <= 1, plus e^Q K_1(Q) strictly decreasing for Q >= 20.
    """
    def fg_taylor(q0: arb, f0: arb, g0: arb, n: int) -> list[arb]:
        # q(s) = q0 + s; f' = -q g, q g' = -f => (k+1) q0 g_{k+1} = -f_k - k g_k.
        f = [f0]
        g = [g0]
        for k in range(n - 1):
            qg_k = q0 * g[k] + (g[k - 1] if k >= 1 else arb(0))
            f.append(-qg_k / (k + 1))
            g.append((-f[k] - k * g[k]) / ((k + 1) * q0))
        return f

    def fg_pt(qv: arb) -> tuple[arb, arb]:
        qc = acb(qv)
        return qv * qc.bessel_k(1).real, qc.bessel_k(0).real

    # Split [0, 1/100] + [1/100, 1/10] (120) + [1/10, 1] (160) + [1, 8] (280) + [8, 20] (240) + [20, inf).
    q_lo = aq(1, 100)
    # On [0, q_lo]: 0 < f <= 1 => F(q_lo) in [0, q_lo^3/3], I_sq in [0, q_lo^4/12].
    F_acc = arb(0).union(q_lo**3 / 3)
    I_acc = arb(0).union(q_lo**4 / 12)
    segs = [(q_lo, aq(1, 10), 120), (aq(1, 10), arb(1), 160), (arb(1), arb(8), 280), (arb(8), arb(20), 240)]
    ord_m = 6
    for sa, sb, ns in segs:
        h = (sb - sa) / ns
        fa, ga = fg_pt(sa)
        for i in range(ns):
            a = sa + i * h
            b = a + h
            fb, gb = fg_pt(b)
            # On [a, b], expand around a (s in [0, h]) to order ord_m (f, F, f*F).
            qb = a.union(b)
            f_box, g_box = fb.union(fa), gb.union(ga)
            # Taylor of q^2 f(q) around a and on box:
            qt_a = [a, arb(1)] + [arb(0)] * (ord_m - 1)
            qt_b = [qb, arb(1)] + [arb(0)] * (ord_m - 1)
            ft_a = fg_taylor(a, fa, ga, ord_m + 1)
            ft_b = fg_taylor(qb, f_box, g_box, ord_m + 1)
            q2f_a = tmul(tmul(qt_a, qt_a), ft_a)
            q2f_b = tmul(tmul(qt_b, qt_b), ft_b)
            dF = sum((q2f_a[k] * h ** (k + 1) / (k + 1) for k in range(ord_m)), arb(0))
            dF += q2f_b[ord_m] * h ** (ord_m + 1) / (ord_m + 1)
            F_box = F_acc.union(F_acc + dF)
            Ft_a = [F_acc] + [q2f_a[k] / (k + 1) for k in range(ord_m)]
            Ft_b = [F_box] + [q2f_b[k] / (k + 1) for k in range(ord_m)]
            prod_a = tmul(ft_a, Ft_a)
            prod_b = tmul(ft_b, Ft_b)
            dI = sum((prod_a[k] * h ** (k + 1) / (k + 1) for k in range(ord_m)), arb(0))
            dI += prod_b[ord_m] * h ** (ord_m + 1) / (ord_m + 1)
            I_acc += dI
            F_acc += dF
            fa, ga = fb, gb
    # Tail [20, inf): F(Q) <= 3 pi / 2, K_1(Q) <= K_1(20) e^{-(Q-20)},
    # int_20^inf Q e^{-(Q-20)} dQ = 21.
    k1_20 = acb(arb(20)).bessel_k(1).real
    tail_ub = aq(3, 2) * arb.pi() * k1_20 * 21
    # Sanity: F_acc + tail encloses 3 pi / 2 (int_20^inf q^3 e^{-(q-20)} dq = 8000+1200+120+6 = 9326).
    F_tot = F_acc + arb(0).union(k1_20 * 9326)
    require(F_tot.contains(aq(3, 2) * arb.pi()), "F(inf) encloses 3 pi / 2")
    req_lt(abs(F_tot - aq(3, 2) * arb.pi()), aq(1, 10**4), "F(inf) = 3 pi / 2 check")
    return I_acc + arb(0).union(tail_ub)


def verify_thm5() -> None:
    """Section 6 / Theorem 5: Hamiltonian-canceled m_{s,eff}^2 = 2 H^2 family."""
    print("\n=== Section 6: Theorem 5 (Coulomb/Whittaker broad-turn family) ===")
    # 1. Exact Bessel-limit ODEs, variances, tadpole, backreaction, and adjoint.
    w, eta, c2, g3u = symbols("w eta c2 g3u", positive=True)
    K1, K2 = sp.besselk(1, w), sp.besselk(2, w)
    I1, I2 = sp.besseli(1, w), sp.besseli(2, w)
    J1, J2 = sp.besselj(1, w), sp.besselj(2, w)

    def dN(f: sp.Expr) -> sp.Expr:
        return -w / 2 * diff(f, w)

    u_b = w**2 / 2 * K2
    y_b = -(w**3) / 8 * K1
    pi_b = -(w**5) / (64 * eta**2) * K1
    z_w = w**2 / (8 * eta)
    req_zero(simplify(dN(u_b) + 2 * y_b), "Thm 5b u' + 2y = 0")
    req_zero(simplify(dN(pi_b) + 3 * pi_b + z_w**2 * u_b), "Thm 5b pi ODE")
    req_zero(simplify(dN(dN(y_b)) + 3 * dN(y_b) + 2 * y_b - 2 * eta**2 * pi_b), "Thm 5b y ODE")

    def i_knu_sq(s_i: int, nu_i: int) -> sp.Rational:
        s_r = Integer(s_i)
        return simplify(
            Integer(2) ** (s_r - 3)
            / gamma(s_r)
            * gamma(s_r / 2) ** 2
            * gamma(s_r / 2 + nu_i)
            * gamma(s_r / 2 - nu_i)
        )

    up2 = 2 * rq(1, 16) * i_knu_sq(6, 1)
    y2 = 2 * rq(1, 64) * i_knu_sq(6, 1)
    gu2 = 2 * rq(1, 256) * i_knu_sq(8, 2)
    ypi = 2 * rq(1, 512) * i_knu_sq(8, 1)
    pi2 = 2 * rq(1, 4096) * i_knu_sq(10, 1)
    i_k0k1_7 = 3 * i_knu_sq(6, 0)
    yp2 = 2 * rq(1, 256) * (4 * i_knu_sq(6, 1) - 4 * i_k0k1_7 + i_knu_sq(8, 0))
    req_zero(i_knu_sq(4, 0) - rq(1, 3), "M_0(4)")
    req_zero(i_knu_sq(6, 0) - rq(16, 15), "M_0(6)")
    req_zero(i_knu_sq(8, 0) - rq(288, 35), "M_0(8)")
    req_zero(i_knu_sq(10, 0) - rq(4096, 35), "M_0(10)")
    req_zero(i_knu_sq(6, 1) - rq(8, 5), "M_1(6)")
    req_zero(i_knu_sq(8, 1) - rq(384, 35), "M_1(8)")
    req_zero(i_knu_sq(10, 1) - rq(1024, 7), "M_1(10)")
    req_zero(i_knu_sq(8, 2) - rq(192, 7), "M_2(8)")
    req_zero(up2 - rq(1, 5), "Thm 5b <u'^2>/P = 1/5")
    req_zero(y2 - rq(1, 20), "Thm 5b <y^2>/P = 1/20")
    req_zero(gu2 - rq(3, 14), "Thm 5b eta^2 <(gu)^2>/P = 3/14")
    req_zero(ypi - rq(3, 70), "Thm 5b eta^2 <y pi>/P = 3/70")
    req_zero(pi2 - rq(1, 14), "Thm 5b eta^4 <pi^2>/P = 1/14")
    req_zero(yp2 - rq(1, 70), "Thm 5b <y'^2>/P = 1/70")
    req_zero(-2 * ypi + rq(1, 2) * gu2 + rq(1, 2) * (yp2 + 2 * y2) - rq(11, 140), "Thm 5b <H_2>")
    req_zero(-2 * ypi + rq(1, 3) * gu2 + yp2, "Thm 5b continuity -2<y pi>+<gu^2>/3+<y'^2>=0")

    y_tad = expand(rq(1, 2) * (-2 * (4 - c2) * ypi - gu2 + g3u * y2))
    deps = expand(-2 * y_tad + (4 - c2) * y2)
    req_zero(expand(y_tad - (rq(3, 70) * c2 + rq(1, 40) * g3u - rq(39, 140))), "Thm 5b <y>_tad")
    req_zero(expand(deps - (-rq(19, 140) * c2 - rq(1, 20) * g3u + rq(53, 70))), "Thm 5b Delta eps/eps")
    req_zero(deps.subs({c2: 3, g3u: 0}) - rq(7, 20), "Thm 5b deps(c2=3)=7/20")
    req_zero(deps.subs({c2: 2, g3u: 0}) - rq(17, 35), "Thm 5b deps(c2=2)=17/35")
    req_zero(deps.subs({c2: 1, g3u: 0}) - rq(87, 140), "Thm 5b deps(c2=1)=87/140")

    # Exact adjoint and squeezed K_2.
    Au = (I1 + J1) / w
    Api = -32 * eta**2 * (I2 - J2) / w**4
    Ay = -8 * (I1 - J1) / w**3
    req_zero(simplify(-dN(Au) + z_w**2 * Api), "Thm 5c adjoint Au")
    req_zero(simplify(-dN(Api) + 3 * Api - 2 * eta**2 * Ay), "Thm 5c adjoint Api")
    req_zero(simplify(dN(dN(Ay)) - 3 * dN(Ay) + 2 * Ay + 2 * Au), "Thm 5c adjoint Ay")
    req_zero(simplify(series(Au, w, 0, 2).removeO() - 1), "Thm 5c Au(0) = 1")
    req_zero(simplify(series(Api, w, 0, 2).removeO() + rq(2, 3) * eta**2), "Thm 5c Api(0) = -2/3 eta^2")
    req_zero(simplify(series(Ay, w, 0, 2).removeO() + 1), "Thm 5c Ay(0) = -1")
    # Derive squeezed-limit integrand symbolically from A_u S_u + A_pi S_pi + A_y S_y.
    sig, qs, K1q, K2q = symbols("sig qs K1q K2q", positive=True)
    mu_s = symbols("mu_s", real=True)
    sp1_sq = 1 - mu_s * sig**2 / 2
    ws = qs / sig
    w1s = ws * sp1_sq
    z2s = ws**4 / (64 * eta**2)
    # Large-argument I_a(w) K_b(w1) = exp(w - w1) / (2 sqrt(w w1)) * (1 + (b^2 - a^2)/(2w) + O(w^-2)).
    def ik_asy(a_i: int, b_i: int) -> sp.Expr:
        return (1 + mu_s * qs * sig / 2) / (2 * ws * (1 - mu_s * sig**2 / 4)) * (1 + (b_i**2 - a_i**2) / (2 * ws))
    y2_s = -(qs**3) / 8 * K1q
    u2_s = qs**2 / 2 * K2q
    pi2_s = -(qs**5) / (64 * eta**2) * K1q
    kp1 = 1 - mu_s * sig**2
    kp2 = mu_s * sig**2
    p1p2 = mu_s * sig**2 - sig**4
    # Replace I_a(w) * K_b(w1) directly in each term of A_u S_u + A_pi S_pi + A_y S_y:
    t_u = (1 / ws) * (4 - c2) * (-(w1s**3) / 8) * y2_s * ik_asy(1, 1)
    t_pi = (-32 * eta**2 / ws**4) * (-z2s) * (
        kp1 * y2_s * (w1s**2 / 2) * ik_asy(2, 2)
        + kp2 * (-(w1s**3) / 8) * u2_s * ik_asy(2, 1)
    )
    t_y = (-8 / ws**3) * (
        eta**2 * (
            -(4 - c2) * (-(w1s**3) / 8 * pi2_s * ik_asy(1, 1) + y2_s * (-(w1s**5) / (64 * eta**2)) * ik_asy(1, 1))
            + z2s * p1p2 * (w1s**2 / 2) * u2_s * ik_asy(1, 2)
        )
        + g3u * (-(w1s**3) / 8) * y2_s * ik_asy(1, 1)
    )
    sq_ser = expand(series(-2 / qs * (t_u + t_pi + t_y), sig, 0, 1).removeO())
    sq_exp = -(3 - c2) / (32 * sig) * qs**3 * K1q + mu_s / 64 * ((c2 - 3) * qs**4 * K1q + 4 * qs**3 * K2q)
    req_zero(expand(sq_ser - sq_exp), "Thm 5c squeezed integrand")
    # Squeezed-limit Mellin integrals: int q^3 K_1 = 3 pi/2, int q^4 K_1 = 16, int q^3 K_2 = 8.
    def ik(n_i: int, nu_i: int) -> sp.Expr:
        return simplify(Integer(2) ** (n_i - 2) * gamma(rq(n_i + nu_i, 2)) * gamma(rq(n_i - nu_i, 2)))
    req_zero(ik(4, 1) - 3 * pi / 2, "int q^3 K_1 = 3 pi/2")
    req_zero(ik(5, 1) - 16, "int q^4 K_1 = 16")
    req_zero(ik(4, 2) - 8, "int q^3 K_2 = 8")
    # K_2^(zeta) = -K_2^(u): s^-1 = -(3-c2)/32 * (3 pi/2) = -(3 pi/64)(3-c2),
    # s^0 = mu/64 * ((c2-3)*16 + 4*8) = mu*(c2-1)/4.
    req_zero(expand(mu_s / 64 * ((c2 - 3) * ik(5, 1) + 4 * ik(4, 2)) - mu_s * (c2 - 1) / 4), "Thm 5c s^0")
    i_sq = _certify_i_sq()
    req_in(i_sq, "1.0343", "1.0346", "I_sq")
    print(f"  I_sq = {i_sq.str(9)}, I_sq/128 = {(i_sq/128).str(9)}, I_sq/8 = {(i_sq/8).str(9)}")

    # 2. Certified finite-eta_perp Coulomb variances on [0, 2 eta_perp] (with [0, 1e-4] tail).
    def texp_z(z0: arb, p: int, n: int) -> list[arb]:
        res = [z0**p]
        for k in range(1, n):
            res.append(res[-1] * p / k)
        return res

    def z_taylor(Z0: arb, W0: arb, z0: arb, e: arb, n: int) -> tuple[list[arb], list[arb]]:
        qz = tsub(tscale(2 * e, texp_z(z0, 1, n)), texp_z(z0, 2, n))
        Z, W = [Z0], [W0]
        for k in range(n - 1):
            Z.append(W[k] / (k + 1))
            qzk = sum((qz[i] * Z[k - i] for i in range(k + 1)), arb(0))
            W.append((W[k] + qzk) / (k + 1))
        return Z, W

    def coulomb_pt(zv: arb, ev: arb) -> tuple[tuple[arb, arb], tuple[arb, arb]]:
        zc, ec = acb(zv), acb(ev)
        s1 = (1 + ev * ev).sqrt()
        F0, G0, _, _ = zc.coulomb(0, ec)
        F1, G1, _, _ = zc.coulomb(1, ec)
        F, G = F0.real, G0.real
        WF = (1 + ev * zv) * F - zv * s1 * F1.real
        WG = (1 + ev * zv) * G - zv * s1 * G1.real
        return (F, WF), (G, WG)

    def gbox(Z0: arb, W0: arb, qmax: arb, r: arb) -> tuple[arb, arb]:
        M = (1 + qmax).sqrt()
        E0 = M * abs(Z0) + abs(W0)
        d = ((M + 1) * r).expm1() * E0
        return (Z0 - d / M).union(Z0 + d / M), (W0 - d).union(W0 + d)

    def int_tay(z0: arb, e: arb, pF, pG, mF, mG, n: int) -> list[list[arb]]:
        e2 = e * e
        def pair(p1, p2, es):
            ZF, WF = z_taylor(p1[0], p1[1], z0, es, n)
            ZG, WG = z_taylor(p2[0], p2[1], z0, es, n)
            S = tadd(tmul(ZF, ZF), tmul(ZG, ZG))
            uF, uG = tsub(WF, ZF), tsub(WG, ZG)
            vF, vG = tadd(WF, ZF), tadd(WG, ZG)
            return S, tadd(tmul(uF, uF), tmul(uG, uG)), tadd(tmul(vF, vF), tmul(vG, vG))
        Sp, Up, Vp = pair(pF, pG, e)
        Sm, Um, Vm = pair(mF, mG, -e)
        one = [arb(1)] + [arb(0)] * (n - 1)
        z2, z3, z4 = texp_z(z0, 2, n), texp_z(z0, 3, n), texp_z(z0, 4, n)
        half = aq(1, 2)
        Savg = tsub(tscale(half, tadd(Sp, Sm)), one)
        Sdif = tscale(half, tsub(Sp, Sm))
        vac = tadd(one, z2)
        return [
            tscale(e2, tmul(z2, Savg)),
            tscale(e, tmul(z3, Sdif)),
            tmul(z4, Savg),
            tmul(z2, tsub(tscale(half, tadd(Up, Um)), vac)),
            tscale(e2, tmul(z2, tsub(tscale(half, tadd(Vp, Vm)), vac))),
        ]

    t5_var_bounds = {
        200: [
            ("0.05783", "0.05784"), ("0.19414", "0.19415"), ("0.01159", "0.01160"),
            ("0.06476", "0.06477"), ("0.24186", "0.24187"), ("0.16616", "0.16617"),
            ("0.08161", "0.08163"),
        ],
        220: [
            ("0.05485", "0.05486"), ("0.19654", "0.19656"), ("0.01353", "0.01355"),
            ("0.05484", "0.05485"), ("0.23281", "0.23283"), ("0.12305", "0.12306"),
            ("0.08201", "0.08202"),
        ],
        320: [
            ("0.05151", "0.05152"), ("0.19883", "0.19884"), ("0.01424", "0.01426"),
            ("0.04603", "0.04604"), ("0.22031", "0.22032"), ("0.08230", "0.08231"),
            ("0.08000", "0.08002"),
        ],
    }
    t5_br_bounds = {
        (200, 3): (("-0.17241", "-0.17239"), ("0.38161", "0.38163")),
        (200, 2): (("-0.23718", "-0.23716"), ("0.56898", "0.56899")),
        (200, 1): (("-0.30194", "-0.30192"), ("0.75634", "0.75636")),
        (220, 3): (("-0.16442", "-0.16441"), ("0.37146", "0.37147")),
        (220, 2): (("-0.21927", "-0.21925"), ("0.53599", "0.53601")),
        (220, 1): (("-0.27411", "-0.27410"), ("0.70053", "0.70055")),
        (320, 3): (("-0.15456", "-0.15454"), ("0.35693", "0.35695")),
        (320, 2): (("-0.20060", "-0.20058"), ("0.50052", "0.50054")),
        (320, 1): (("-0.24664", "-0.24662"), ("0.64411", "0.64413")),
    }
    z_lo = aq(1, 10**4)
    for ev, n_sub in [(aq(5, 2), 200), (arb(3), 220), (arb(5), 320)]:
        # Verify [0, z_lo] convexity/concavity + Sturm-separation tail bound.
        pF0, pG0 = coulomb_pt(z_lo, ev)
        mF0, mG0 = coulomb_pt(z_lo, -ev)
        req_lt(abs(pF0[1] * pG0[0] - pF0[0] * pG0[1] - z_lo), aq(1, 10**30), "Coulomb Wronskian +eta")
        req_lt(abs(mF0[1] * mG0[0] - mF0[0] * mG0[1] - z_lo), aq(1, 10**30), "Coulomb Wronskian -eta")
        req_lt(arb(0), pG0[0], "G_0(+eta, z_lo) > 0")
        req_lt(pG0[1], arb(0), "G_0'(+eta, z_lo) < 0")
        req_lt(2 * ev * z_lo + z_lo * z_lo / 2, arb(1), "F_0(-eta) monotone on [0, z_lo]")
        req_lt(arb(0), mG0[0], "G_0(-eta, z_lo) > 0")
        req_lt(arb(0), mG0[1], "G_0'(-eta, z_lo) > 0")
        c0p_inv = ((2 * arb.pi() * ev).expm1() / (2 * arb.pi() * ev)).sqrt()
        c0m = (2 * arb.pi() * ev / (-(-2 * arb.pi() * ev).expm1())).sqrt()
        # Bounds on |Z| and |W| on (0, z_lo]:
        Sp_ub = pF0[0] ** 2 + c0p_inv**2
        Sm_ub = (c0m * z_lo) ** 2 + mG0[0] ** 2
        UVp_ub = (pF0[0] + pF0[1]) ** 2 + (2 * c0p_inv) ** 2
        UVm_ub = (2 * c0m * z_lo) ** 2 + (2 * mG0[0]) ** 2
        S_bd = (Sp_ub + Sm_ub) / 2 + 1
        UV_bd = (UVp_ub + UVm_ub) / 2 + 1 + z_lo**2
        e2 = ev * ev
        t_bds = [
            e2 * z_lo**2 / 2 * S_bd,
            ev * z_lo**3 / 3 * S_bd,
            z_lo**4 / 4 * S_bd,
            z_lo**2 / 2 * UV_bd,
            e2 * z_lo**2 / 2 * UV_bd,
        ]
        acc = [(-tb).union(tb) for tb in t_bds]
        t_lo, t_hi = z_lo.log(), (2 * ev).log()
        h = (t_hi - t_lo) / n_sub
        r = h / 2
        for i in range(n_sub):
            a = t_lo + i * h
            b = a + h
            mm = (a + b) / 2
            zm = mm.exp()
            zhi = b.exp()
            zb = a.exp().union(zhi)
            pF, pG = coulomb_pt(zm, ev)
            mF, mG = coulomb_pt(zm, -ev)
            qm = 2 * ev * zhi + zhi * zhi
            tm = int_tay(zm, ev, pF, pG, mF, mG, 6)
            tb = int_tay(zb, ev, gbox(*pF, qm, r), gbox(*pG, qm, r), gbox(*mF, qm, r), gbox(*mG, qm, r), 7)
            for k in range(5):
                acc[k] += 2 * r * tm[k][0] + (2 * r**3 / 3) * tm[k][2] + (2 * r**5 / 5) * tm[k][4] + (2 * r**7 / 7) * tb[k][6]
        Pr = (2 * arb.pi() * ev).sinh() / (2 * arb.pi() * ev)
        vy2, vypi, vpi2, vgu2, vyp2 = [val / Pr for val in acc]
        vgy2 = e2 * vpi2
        vup2 = vpi2 - 4 * vypi + 4 * vy2
        vH2 = vpi2 / 2 - 2 * vypi + vgu2 / 2 + (vyp2 + vgy2 + 2 * vy2) / (2 * e2)
        for v_lbl, val, (v_lo, v_hi) in zip(
            ("y2", "up2", "yp2", "e2*ypi", "e2*gu2", "e4*pi2", "e2*H2"),
            (vy2, vup2, vyp2, e2 * vypi, e2 * vgu2, e2 * e2 * vpi2, e2 * vH2),
            t5_var_bounds[n_sub],
        ):
            req_in(val, v_lo, v_hi, f"Table 5 {v_lbl} eta={ev.str(4)}")
        print(
            f"  eta={ev.str(4)}: P/P0={Pr.str(9)}, y2={vy2.str(7)}, up2={vup2.str(7)}, "
            f"yp2={vyp2.str(6)}, e2*ypi={(e2*vypi).str(7)}, e2*gu2={(e2*vgu2).str(7)}, "
            f"e4*pi2={(e2*e2*vpi2).str(6)}, e2*H2={(e2*vH2).str(6)}"
        )
        for c2v in [3, 2, 1]:
            yt = e2 * (-2 * (4 - c2v) * vypi + vpi2 - vgu2) / 2
            de = -2 * yt + (4 - c2v) * vy2 - 4 * vypi + vpi2 + vgu2 / 3 + (vyp2 + vgy2 / 3) / e2
            b_yt, b_de = t5_br_bounds[(n_sub, c2v)]
            req_in(yt, b_yt[0], b_yt[1], f"Table 5 y_tad eta={ev.str(4)} c2={c2v}")
            req_in(de, b_de[0], b_de[1], f"Table 5 deps eta={ev.str(4)} c2={c2v}")
            print(f"    c2={c2v}: <y>_tad/P={yt.str(6)}, Delta_eps/(eps P)={de.str(6)}")
    # Also eta_p for P_zeta = 5e-3 at P_0 = 2.1e-9.
    tgt = aq(5, 1000) / aq(21, 10**10)
    a, b = arb(2), arb(3)
    for _ in range(45):
        mm = (a + b) / 2
        pm = (2 * arb.pi() * mm).sinh() / (2 * arb.pi() * mm)
        if pm < tgt:
            a = mm
        elif pm > tgt:
            b = mm
        else:
            break
    req_lt((2 * arb.pi() * a).sinh() / (2 * arb.pi() * a), tgt, "Whit eta_5e-3 lo")
    req_lt(tgt, (2 * arb.pi() * b).sinh() / (2 * arb.pi() * b), "Whit eta_5e-3 hi")
    eta_5 = a.union(b)
    p_eta3 = aq(21, 10**10) * (6 * arb.pi()).sinh() / (6 * arb.pi())
    req_in(eta_5, "2.90968", "2.90969", "Whit eta_5e-3")
    req_in(p_eta3, "0.0085535", "0.0085536", "Whit P(eta=3)")
    req_lt(p_eta3, aq(1, 100), "Whit P(eta=3) < 1e-2")
    print(f"  eta_p(P=5e-3, P0=2.1e-9) = {eta_5.str(8)}, P(eta=3) = {p_eta3.str(7)}")


def main() -> int:
    ctx.dps = 45
    print(f"PC-12770 verification | Python {sys.version.split()[0]} | sympy {sp.__version__} | python-flint {flint.__version__}")
    verify_prop1()
    thm1 = verify_thm1()
    verify_thm2(thm1)
    verify_thm3()
    verify_thm4()
    verify_thm5()
    print(f"\nALL CHECKS PASSED: {CHECKS_PASSED} checks verified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
