#!/usr/bin/env python3
"""Standalone offline verification script for PC-3370.

Uses only the Python standard library (__future__, fractions, sys), exact
symbolic polynomial/rational operations in SymPy (no user-level evalf or N
calls; SymPy may invoke internal evalf or non-finite Float constructors), and
rigorous arbitrary-precision ball arithmetic in python-flint (arb, acb, fmpq,
fmpz). No user-level floating-point literals, float() calls, or int/int
divisions are used, and all checks go through require() rather than assert.
"""

from __future__ import annotations

from fractions import Fraction
import sys

import flint
from flint import acb, arb, ctx, fmpq, fmpz
import sympy as sp

CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Verify that cond is literally Python bool True, else raise RuntimeError."""
    global CHECK_COUNT
    if type(cond) is not bool or cond is False:
        raise RuntimeError(f"Verification check failed: {msg}")
    CHECK_COUNT += 1


def aq(p: int, q: int = 1) -> arb:
    """Exact rational p/q converted to an arb ball."""
    return arb(fmpq(p, q))


def af(val: Fraction) -> arb:
    """Exact Fraction converted to an arb ball."""
    return arb(fmpq(val.numerator, val.denominator))


def cq(pr: int, qr: int = 1, pi: int = 0, qi: int = 1) -> acb:
    """Exact Gaussian rational (pr/qr) + i*(pi/qi) converted to an acb ball."""
    return acb(aq(pr, qr), aq(pi, qi))


def req_pos(x: arb, msg: str) -> None:
    require(x.is_finite() and (x > arb(0)), msg)


def req_neg(x: arb, msg: str) -> None:
    require(x.is_finite() and (x < arb(0)), msg)


def req_lt(x: arb, y: arb, msg: str) -> None:
    require(x.is_finite() and y.is_finite() and (x < y), msg)


def req_le(x: arb, y: arb, msg: str) -> None:
    require(x.is_finite() and y.is_finite() and (x <= y), msg)


def req_zero_sym(expr: sp.Expr, msg: str) -> None:
    """Verify an exact rational SymPy expression cancels identically to 0."""
    require(sp.cancel(expr) == sp.Integer(0), msg)


def req_close_arb(x: arb, y: arb, tol_exp: int, msg: str) -> None:
    """Verify |x - y| < 10**(-tol_exp) rigorously with finite arb balls."""
    diff = abs(x - y)
    tol = arb(fmpq(1, 10**tol_exp))
    require(x.is_finite() and y.is_finite() and (diff < tol), msg)


def req_close_acb(x: acb, y: acb, tol_exp: int, msg: str) -> None:
    """Verify |x - y| < 10**(-tol_exp) rigorously with finite acb balls."""
    diff = abs(x - y)
    tol = arb(fmpq(1, 10**tol_exp))
    require(x.is_finite() and y.is_finite() and (diff < tol), msg)


def req_in_dec(x: arb, lo_str: str, hi_str: str, msg: str) -> None:
    """Verify lo_str < x < hi_str for exact decimal strings."""
    lo = af(Fraction(lo_str))
    hi = af(Fraction(hi_str))
    require(x.is_finite() and (lo < x) and (x < hi), msg)


def fmt_bracket(lo: Fraction, hi: Fraction, digits: int = 20) -> str:
    """Return a rigorously outward-rounded decimal bracket [lo_d, hi_d]."""
    scale = 10**digits
    lo_scaled = lo * scale
    hi_scaled = hi * scale
    lo_int = lo_scaled.numerator // lo_scaled.denominator
    hi_int = -((-hi_scaled.numerator) // hi_scaled.denominator)

    def _fmt(n: int) -> str:
        sign = "-" if n < 0 else ""
        an = -n if n < 0 else n
        whole, frac = divmod(an, scale)
        return f"{sign}{whole}.{frac:0{digits}d}"

    return f"[{_fmt(lo_int)}, {_fmt(hi_int)}]"


def arb_to_bracket(x: arb, digits: int = 20) -> tuple[Fraction, Fraction]:
    """Extract a certified outward-rounded decimal Fraction bracket for x."""
    require(x.is_finite(), "arb_to_bracket requires finite ball")
    scale = 10**digits
    xs = x * arb(fmpz(scale))
    lo_z = xs.lower().floor().unique_fmpz()
    hi_z = xs.upper().ceil().unique_fmpz()
    require(lo_z is not None and hi_z is not None, "unique_fmpz failed in bracket")
    lo = Fraction(int(lo_z), scale)
    hi = Fraction(int(hi_z), scale)
    require((af(lo) <= x) and (x <= af(hi)), "bracket containment check")
    return lo, hi


def bisect_root(
    fn,
    lo: Fraction,
    hi: Fraction,
    decreasing: bool,
    steps: int = 90,
    max_width: Fraction = Fraction(1, 10**24),
) -> tuple[Fraction, Fraction]:
    """Certify a root bracket [lo, hi] via exact-Fraction bisection."""
    flo = fn(af(lo))
    fhi = fn(af(hi))
    if decreasing:
        req_pos(flo, "bisect decreasing f(lo) > 0")
        req_neg(fhi, "bisect decreasing f(hi) < 0")
    else:
        req_neg(flo, "bisect increasing f(lo) < 0")
        req_pos(fhi, "bisect increasing f(hi) > 0")
    for _ in range(steps):
        m = (lo + hi) / 2
        fm = fn(af(m))
        require(fm.is_finite(), "bisect midpoint finite")
        if fm > arb(0):
            if decreasing:
                lo = m
            else:
                hi = m
        elif fm < arb(0):
            if decreasing:
                hi = m
            else:
                lo = m
        else:
            break
    require(hi - lo < max_width, "bisect_root final width exceeds max_width")
    return lo, hi


def reduce_radicals(expr: sp.Expr, rels: list[tuple[sp.Symbol, sp.Expr]]) -> sp.Expr:
    """Reduce numerator (and check denominator) modulo sym**2 - val = 0."""
    def _red(poly_expr: sp.Expr) -> sp.Expr:
        cur = sp.expand(poly_expr)
        for sym, val in rels:
            if sym in cur.free_symbols:
                _, rem = sp.div(sp.Poly(cur, sym), sp.Poly(sym**2 - val, sym), sym)
                cur = sp.expand(rem.as_expr())
        return sp.cancel(cur)

    num, den = sp.fraction(sp.together(expr))
    require(_red(den) != sp.Integer(0), "nonzero denominator mod rels in reduce_radicals")
    return _red(num)


def check_theorem_1() -> None:
    """Verify exact K_2 kernel identities, Euler transform, and C_1, C_2 bounds."""
    s, u, su, sv, sup, svp = sp.symbols("s u su sv sup svp")
    t = 4 - s - u
    A = (4 + u) / (4 - u)
    B = (2 * s + u - 4) / (4 - u)
    req_zero_sym((4 - s) / (4 - u) + (4 - t) / (4 - u) - A, "T1: A = sqrt(u)+sqrt(v)")
    req_zero_sym((4 - t) / (4 - u) - (4 - s) / (4 - u) - B, "T1: B = sqrt(v)-sqrt(u)")
    req_zero_sym(A**2 - B**2 - 4 * (4 - s) * (s + u) / (4 - u) ** 2, "T1: A^2 - B^2")

    # Magic variable x and symmetrized K_{2;B}, K_{2;C} in (A, B, A', B')
    As, Bs, Ap, Bp = sp.symbols("As Bs Ap Bp")
    subs_ab = {
        su: (As - Bs) / 2,
        sv: (As + Bs) / 2,
        sup: (Ap - Bp) / 2,
        svp: (Ap + Bp) / 2,
    }
    x_cmrsd = (
        16 * su * sv * sup * svp
        / (((su + sv) ** 2 - (sup + svp) ** 2) * ((su - sv) ** 2 - (sup - svp) ** 2))
    )
    x_ab = (As**2 - Bs**2) * (Ap**2 - Bp**2) / ((Ap**2 - As**2) * (Bp**2 - Bs**2))
    req_zero_sym(x_cmrsd.subs(subs_ab) - x_ab, "T1: x(B^2) identity")

    # K_{2;B} numerator symmetrization and K_{2;C} symmetrization on B' = A
    num_b = (sv**2 + svp**2 - su**2 - sup**2) + (su**2 + svp**2 - sv**2 - sup**2)
    req_zero_sym(num_b.subs(subs_ab) - 2 * Ap * Bp, "T1: K_{2;B} sym numerator")
    kc_sym = su * sv * (1 / (su + sup) + 1 / (sv + sup))
    req_zero_sym(
        kc_sym.subs(subs_ab).subs(Bp, As) - Ap * (As**2 - Bs**2) / (Ap**2 - Bs**2),
        "T1: K_{2;C} sym factor",
    )

    # Difference identities for w = B^2, q = B'^2 or A'^2, a = A^2
    a, q, w, w1 = sp.symbols("a q w w1")
    req_zero_sym(
        (a - w) / (q - w) - a / q + w * (q - a) / (q * (q - w)),
        "T1: (a-w)/(q-w) - a/q",
    )
    req_zero_sym(
        ((a - w) / (q - w) - a / q) / (a / q - (a - w1) / (q - w1))
        + (w / w1) * (q - w1) / (q - w),
        "T1: subtracted ratio",
    )

    # Line s = 2 - u/2 + i*tau gives Re(z) = Re(zbar) = 1/2
    beta0 = sp.Symbol("beta0")
    re_uc = (As**2 - beta0**2) / 4
    im_uc = -As * beta0 / 2
    req_zero_sym(
        4 * im_uc**2 + 4 * re_uc - 1 - (As**2 - 1) * (1 + beta0**2),
        "T1: Re(z)=Re(zbar)=1/2 discriminant",
    )

    # Segment cosine identity: u^2 + v^2 + 2uv(2c^2-1) - (u+v)^2 c^2 = (u-v)^2 (1-c^2)
    uu, vv, cc = sp.symbols("uu vv cc")
    req_zero_sym(
        uu**2 + vv**2 + 2 * uu * vv * (2 * cc**2 - 1)
        - (uu + vv) ** 2 * cc**2
        - (uu - vv) ** 2 * (1 - cc**2),
        "T1: segment modulus identity",
    )

    # Certified acb checks of F(x) Euler transform and C_1, C_2 bounds
    def f_orig(z: acb) -> acb:
        return (z ** cq(5, 2)) * (acb(1) - z).hypgeom_2f1(
            cq(3, 2), cq(5, 2), cq(2)
        )

    def f_euler(z: acb) -> acb:
        return z.sqrt() * (acb(1) - z).hypgeom_2f1(
            cq(-1, 2), cq(1, 2), cq(2)
        )

    for z in [cq(1, 10), cq(1, 2), cq(1), cq(3, 2, 4, 5), cq(-1, 2, 3, 10)]:
        req_close_acb(f_orig(z), f_euler(z), 40, f"T1: F Euler transform at {z}")

    # Check F(x)/sqrt(x) at x -> 0 is 2F1(-1/2, 1/2; 2; 1) = 8/(3*pi)
    f0 = aq(1).hypgeom_2f1(aq(-1, 2), aq(1, 2), aq(2))
    req_close_arb(f0, aq(8, 3) / arb.pi(), 40, "T1: F(x)/sqrt(x) -> 8/(3*pi)")
    req_close_acb(f_euler(acb(1)), acb(1), 40, "T1: F(1) = 1")

    def m_wa(wv: acb, av: arb) -> arb:
        wr = wv.real
        wi = wv.imag
        wabs2 = wr * wr + wi * wi
        if wr <= arb(0):
            return arb(1)
        require(wr > arb(0), "T1: m_wa requires decided sign of Re(w)")
        if wr * av <= wabs2:
            return wabs2.sqrt() / abs(wi)
        if wr * av > wabs2:
            return av / abs(acb(av) - wv)
        return (wabs2.sqrt() / abs(wi)).union(av / abs(acb(av) - wv))

    # Near-cut algebra in Theorem 1(4): A^2*(al^2 - be^2) <= (al^2 + be^2)^2
    al_s, be_s, a_s = sp.symbols("al_s be_s a_s")
    req_zero_sym(
        (a_s**2 * (al_s**2 - be_s**2) - (al_s**2 + be_s**2) ** 2)
        - (al_s**2 * (a_s**2 - al_s**2) - be_s**2 * (a_s**2 + 2 * al_s**2 + be_s**2)),
        "T1: near-cut |w| > A^2/2 identity",
    )

    pi_a = arb.pi()
    sample_ws = [
        cq(-10),
        cq(-1, 2),
        cq(1, 2),
        cq(3, 2, 1, 10),
        cq(3, 2, -1, 10),
        cq(10, 1, 1, 1),
        cq(10, 1, -1, 1),
        cq(0, 1, 50, 1),
        cq(0, 1, -50, 1),
        cq(9, 10, 1, 100),
        cq(9, 10, -1, 100),
    ]
    n_tuples = 0
    for av in [aq(1), aq(3, 2), aq(4)]:
        w1v = av * aq(3, 10)
        for q_off in [aq(1, 100), aq(1, 2), aq(50)]:
            qv = av + q_off
            for lam in [aq(1, 100), aq(1, 2), aq(99, 100)]:
                x0 = lam * av / qv
                x1 = lam * (av - w1v) / (qv - w1v)
                fx0_c = f_euler(acb(x0))
                fx1_c = f_euler(acb(x1))
                require(fx0_c.imag.is_finite() and fx0_c.imag.contains(arb(0)), "T1: F(x0) real")
                require(fx1_c.imag.is_finite() and fx1_c.imag.contains(arb(0)), "T1: F(x1) real")
                fx0 = fx0_c.real
                fx1 = fx1_c.real
                req_lt(fx1, fx0, "T1: F(x1) < F(x0)")
                for wv in sample_ws:
                    n_tuples += 1
                    xw = acb(lam) * (acb(av) - wv) / (acb(qv) - wv)
                    mv = m_wa(wv, av)
                    r0 = abs(acb(av) - wv) / av * mv
                    sr0 = r0.sqrt()
                    mx_r0 = r0.max(sr0)
                    theta = abs((acb(av) - wv).arg())
                    c_half = (theta / arb(2)).cos()
                    req_pos(c_half, "T1: cos(theta/2) > 0")
                    c1 = (aq(3, 8) * pi_a) * mx_r0
                    c2 = (aq(3, 2) * pi_a / c_half) * (abs(wv) / w1v) * mv
                    fxw = f_euler(xw)
                    req_le(abs(fxw), c1 * fx0, "T1: C_1 bound")
                    req_le(abs(fxw - acb(fx0)), c2 * (fx0 - fx1), "T1: C_2 bound")
                    # Also verify |arg(x)| <= |arg(a - w)|
                    req_le(abs(xw.arg()), theta, "T1: |arg(x)| <= |arg(a-w)|")
    print(f"PASS Theorem 1: K_2 identities, Euler transform, C_1/C_2 bounds ({n_tuples} sample tuples)")


def check_theorems_2_and_3() -> None:
    """Verify dispersion algebra, KL/D_mu bounds, partial-wave norm, and Casimir bounds."""
    s1, s2, u, mu = sp.symbols("s1 s2 u mu")
    # PRL Eq. (15) -> Eq. (17) exact subtraction identity
    def t_ker(s: sp.Expr) -> sp.Expr:
        return (
            (4 - s)
            * (s + u)
            * (2 * mu**2 + u - 4)
            / ((mu**2 - 4) * (mu**2 + u) * (s - mu**2) * (mu**2 + s + u - 4))
        )

    lhs_17 = (t_ker(s1) - t_ker(s2)) / ((s1 - s2) * (s1 + s2 + u - 4))
    rhs_17 = (2 * mu**2 + u - 4) / (
        (s1 - mu**2)
        * (s2 - mu**2)
        * (4 - u - s1 - mu**2)
        * (4 - u - s2 - mu**2)
    )
    req_zero_sym(lhs_17 - rhs_17, "T2: PRL (15) -> (17) subtraction identity")

    # x, y variables: (s - mu^2)(4 - u - s - mu^2) = y - x
    s0 = 2 - u / 2
    x1 = (s1 - s0) ** 2
    x2 = (s2 - s0) ** 2
    y = (mu**2 - s0) ** 2
    req_zero_sym((s1 - mu**2) * (4 - u - s1 - mu**2) - (y - x1), "T2: y - x1")
    req_zero_sym((s1 - s2) * (s1 + s2 + u - 4) - (x1 - x2), "T2: x1 - x2")

    # Single-band 3-point partial fraction identity: Q(y) = y - y_*
    xa, xb, xc, ya, ys = sp.symbols("xa xb xc ya ys")
    xs = [xa, xb, xc]
    pf_sum = sp.Integer(0)
    for j in range(3):
        denom = sp.Integer(1)
        for k in range(3):
            if k != j:
                denom *= xs[j] - xs[k]
        # At u = 0, (4-s)s = 4 - x and (4-x)/((4-y)(y-x)) = 1/(4-y) + 1/(y-x)
        pf_sum += (xs[j] - ys) / denom * ((4 - xs[j]) / ((4 - ya) * (ya - xs[j])))
    req_zero_sym(
        pf_sum - (ya - ys) / ((ya - xa) * (ya - xb) * (ya - xc)),
        "T2: 3-point positive-functional partial fraction",
    )

    # Check phi^3 example (S = {1} U [4, inf), u = 0, y_* = 2, x_j = 0, 1/4, 1/2)
    for mu2 in [Fraction(1), Fraction(4), Fraction(9), Fraction(100)]:
        yv = (mu2 - 2) ** 2
        ker = (2 * mu2 - 4) * (yv - 2) / (
            yv * (yv - Fraction(1, 4)) * (yv - Fraction(1, 2))
        )
        require(ker > 0, f"T2: phi^3 kernel positive at mu^2={mu2}")

    # Involution identities: (st, tt, ut) = (16, -4u, -4t)/s, r(st) = -r(s)
    s, t, sqs = sp.symbols("s t sqs")
    uu = 4 - s - t
    st, tt, ut = 16 / s, -4 * uu / s, -4 * t / s
    req_zero_sym(st + tt + ut - 4, "T2: involution sum = 4")
    req_zero_sym((4 - st) / (s - 4) - st / 4, "T2: (4-st)/(s-4) = st/4")
    req_zero_sym((4 - tt) / (4 - t) - 4 / s, "T2: (4-tt)/(4-t) = 4/s")
    req_zero_sym((4 - ut) / (4 - uu) - 4 / s, "T2: (4-ut)/(4-u) = 4/s")
    eta_s = -1 + 2 * t / (4 - s)
    eta_t = -1 + 2 * tt / (4 - st)
    req_zero_sym(eta_t + eta_s, "T2: eta(tilde) = -eta")
    r_s = (2 - sqs) / (2 + sqs)
    r_st = (2 - 4 / sqs) / (2 + 4 / sqs)
    req_zero_sym(r_st + r_s, "T2: r(tilde s) = -r(s)")

    # Cross ratios from (r, eta)
    r, eta = sp.symbols("r eta")
    # z zbar = 16 r^2 / (1 + 2 r eta + r^2)^2, (1-z)(1-zbar) = (1 - 2 r eta + r^2)^2 / (1 + 2 r eta + r^2)^2
    s_r = 4 * (1 - r) ** 2 / (1 + r) ** 2
    t_r = (4 - s_r) * (1 + eta) / 2
    u_r = 4 - s_r - t_r
    req_zero_sym(
        (4 - s_r) / (4 - u_r) - 4 * r / (1 + 2 * r * eta + r**2),
        "T2: sqrt(u_cr) = (4-s)/(4-u)",
    )
    req_zero_sym(
        (4 - t_r) / (4 - u_r) - (1 - 2 * r * eta + r**2) / (1 + 2 * r * eta + r**2),
        "T2: sqrt(v_cr) = (4-t)/(4-u)",
    )

    # Check Phi(mu; 16/s) + 2 log(4/s) = Phi(mu; s) and max at s = 4 is 2 log(mu^2/4)
    # Also check Phi(mu; 4-st) + 2 log(st/4) <= 2 log((4-mu^2)/4) via exact derivative & samples
    for muv in [aq(1, 5), aq(1, 2), aq(1), aq(6, 5), aq(7, 5), aq(9, 5)]:
        def phi(sv: arb) -> arb:
            qs = sv.sqrt()
            return (arb(2) + muv) * ((arb(2) + muv) / (arb(2) + qs)).log() + (
                arb(2) - muv
            ) * ((arb(2) - muv) / abs(arb(2) - qs)).log()

        # Check (i) for st in (0, mu^2] (i.e. s >= 16/mu^2 > 4)
        for frac in [aq(1, 10), aq(1, 2), aq(1)]:
            stv = frac * muv * muv
            sv = arb(16) / stv
            req_close_arb(
                phi(stv) + arb(2) * (stv / arb(4)).log(),
                phi(sv),
                40,
                "T2: Phi(tilde s) + 2 log(tilde s/4) = Phi(s)",
            )
            req_lt(
                phi(sv),
                arb(2) * (muv * muv / arb(4)).log() + aq(1, 10**40),
                "T2: Phi(s) <= 2 log(mu^2/4)",
            )
        # Exact equality at st = mu^2 (s = 16/mu^2)
        req_close_arb(
            phi(arb(16) / (muv * muv)),
            arb(2) * (muv * muv / arb(4)).log(),
            40,
            "T2: Phi(16/mu^2) = 2 log(mu^2/4)",
        )
        # Check (ii) for st in (0, 4 - mu^2)
        for frac in [aq(1, 10), aq(1, 2), aq(9, 10)]:
            stv = frac * (arb(4) - muv * muv)
            req_lt(
                phi(arb(4) - stv) + arb(2) * (stv / arb(4)).log(),
                arb(2) * ((arb(4) - muv * muv) / arb(4)).log(),
                "T2: Phi(4-st) + 2 log(st/4) < 2 log((4-mu^2)/4)",
            )

    # Exact derivative of Phi(mu; 4-st) + 2 log(st/4) w.r.t. q = sqrt(4 - st) in (mu, 2):
    # d/dq [ -(2+mu)log(2+q) - (2-mu)log(2-q) + 2 log(4-q^2) ] = -4 mu / (4 - q^2) < 0
    qv = sp.Symbol("qv")
    d_ii = -(2 + mu) / (2 + qv) + (2 - mu) / (2 - qv) - 4 * qv / (4 - qv**2)
    req_zero_sym(d_ii + 4 * mu / (4 - qv**2), "T2: d/dq of KL (ii)")
    # Exact derivative of Phi(mu; q^2) for q = sqrt(s) > 2:
    d_i = -(2 + mu) / (q_s := qv + 2) - (2 - mu) / (qv - 2)
    req_zero_sym(d_i + 2 * (2 * qv - 2 * mu) / (qv**2 - 4), "T2: d/dq of Phi(q^2)")
    # Exact derivative of Phi(mu; q^2) for q in (0, 2): 2(2q - 2mu)/(4 - q^2)
    d_0 = -(2 + mu) / q_s + (2 - mu) / (2 - qv)
    req_zero_sym(d_0 - 4 * (qv - mu) / (4 - qv**2), "T2: d/dq of Phi on (0,2)")

    # Partial-wave normalization check (d = 2..8):
    # With N_tilde_d = (16 pi)^{-h} / Gamma(h), h = (d-1)/2, each disconnected term gives 1/2
    # (and with PRL's N_d = N_tilde_d / 2, each gives 1/4).
    for d in range(2, 9):
        hd = aq(d - 1, 2)
        n_tilde = (arb(16) * arb.pi()) ** (-hd) / hd.gamma()
        wc_c = (arb(2) ** aq(-(d + 7), 2)) * (arb.pi() ** (-hd))
        lap = (arb(2) ** aq(d - 3, 2)) * hd.gamma() * (arb(4) ** hd)
        coeff = (n_tilde / arb(2)) * lap / (arb(8) * wc_c)
        req_close_arb(coeff, aq(1, 2), 40, f"T2: disconnected partial-wave coeff d={d}")
        # Check w_c exponent from contact Witten diagram Gaussian integral
        exp_2 = (
            Fraction(-4)
            + Fraction(-2)
            + Fraction(d + 1, 2)
            - Fraction(d - 2)
        )
        require(exp_2 == Fraction(-(d + 7), 2), f"T2: w_c power of 2 d={d}")

    # Theorem 3: Casimir difference C_{D+n, j} - C_{D, l} >= n(2*tau + n - 2)
    D, l, n, j, d_s, tau, kk = sp.symbols("D l n j d_s tau kk")
    c_diff = (D + n) * (D + n - d_s) + j * (j + d_s - 2) - D * (D - d_s) - l * (l + d_s - 2)
    c_diff_tau = c_diff.subs(D, l + tau + d_s - 2)
    # Case l >= n: j = l - n + kk (kk >= 0)
    req_zero_sym(
        c_diff_tau.subs(j, l - n + kk)
        - (n * (2 * tau + n - 2) + n**2 + kk**2 + kk * (2 * (l - n) + d_s - 2)),
        "T3: Casimir diff l >= n",
    )
    # Case l < n: j >= 0
    req_zero_sym(
        c_diff_tau
        - (n * (2 * tau + n - 2) + (n - l) * (d_s - 2) + l * (2 * n - l) + j * (j + d_s - 2)),
        "T3: Casimir diff l < n",
    )

    # Lemma 4.1: [HR13, Eqs. (3.9)-(3.10)] b_j^-, b_j^0, b_j^+ identity and bounds
    # for all j = 2 + tj (tj >= 0) and nu >= 0: |b_j^-| <= j, |b_j^0| <= 2*nu, |b_j^+| <= 2*j.
    tj, nu_s, eta_s = sp.symbols("tj nu_s eta_s")
    js = 2 + tj
    bm_s = js * (js - 1) * (js + 2 * nu_s) / (2 * (js + nu_s) * (js + nu_s - 1))
    b0_s = js * (js + 2 * nu_s) * nu_s / ((js + nu_s + 1) * (js + nu_s - 1))
    bp_s = -(js + 2 * nu_s + 1) * (js + 2 * nu_s) * js / (2 * (js + nu_s + 1) * (js + nu_s))
    req_zero_sym(bm_s + b0_s + bp_s, "T3: HR13 b_j^- + b_j^0 + b_j^+ = 0")
    for diff_expr, lbl in [
        (js - bm_s, "b_j^- <= j"),
        (2 * nu_s - b0_s, "b_j^0 <= 2*nu"),
        (2 * js + bp_s, "|b_j^+| <= 2*j"),
    ]:
        num_p, den_p = sp.fraction(sp.together(diff_expr))
        num_poly = sp.Poly(sp.expand(num_p), tj, nu_s, domain="ZZ")
        den_poly = sp.Poly(sp.expand(den_p), tj, nu_s, domain="ZZ")
        require(all(int(c) >= 0 for c in num_poly.coeffs()), f"T3: HR13 num >= 0 ({lbl})")
        require(all(int(c) > 0 for c in den_poly.coeffs()), f"T3: HR13 den > 0 ({lbl})")

    def p_gegen(jv: int, dv: int) -> sp.Expr:
        if jv < 0:
            return sp.Integer(0)
        c_par = sp.Rational(dv - 1, 2)
        arg = (1 - eta_s) / 2
        acc = sp.Integer(0)
        term = sp.Integer(1)
        for mm in range(jv + 1):
            acc += term
            term = term * (-jv + mm) * (jv + dv - 2 + mm) * arg / ((c_par + mm) * (mm + 1))
        return sp.expand(acc)

    for dv in [2, 3, 4, 5, 6]:
        nu_v = sp.Rational(dv - 2, 2)
        req_zero_sym(2 * eta_s * (1 - eta_s**2) * sp.diff(p_gegen(0, dv), eta_s), f"T3: HR13 j=0 d={dv}")
        for jv in [2, 4, 6]:
            lhs_g = 2 * eta_s * (1 - eta_s**2) * sp.diff(p_gegen(jv, dv), eta_s)
            rhs_g = (
                bm_s.subs({tj: jv - 2, nu_s: nu_v}) * p_gegen(jv - 2, dv)
                + b0_s.subs({tj: jv - 2, nu_s: nu_v}) * p_gegen(jv, dv)
                + bp_s.subs({tj: jv - 2, nu_s: nu_v}) * p_gegen(jv + 2, dv)
            )
            req_zero_sym(lhs_g - rhs_g, f"T3: HR13 (3.9) j={jv} d={dv}")

    # Check d = 2, 4 block remainder |b_m(h)| <= m / (2h) for h in {2, 5, 20}, m = 1..25
    for hv in [Fraction(2), Fraction(5), Fraction(20)]:
        a_c = [Fraction(1)]
        for m in range(1, 26):
            a_c.append(a_c[-1] * (Fraction(1, 2) - m + 1) / m)
        d_c = [Fraction(0)]
        rf_half, rf_h, rf_hp = Fraction(1), Fraction(1), Fraction(1)
        for m in range(1, 26):
            rf_half *= (m - Fraction(1, 2)) / m
            rf_h *= hv + m - 1
            rf_hp *= hv + m - Fraction(1, 2)
            dm = rf_half * (1 - rf_h / rf_hp)
            require(0 < dm <= Fraction(m, 4) / hv, "T3: 0 < d_m <= m/(4h)")
            d_c.append(dm)
        for m in range(1, 26):
            bm = -sum(a_c[i] * d_c[m - i] for i in range(m))
            require(abs(bm) <= Fraction(m, 2) / hv, "T3: |b_m| <= m/(2h)")

    # Check GFF trimming exponent derivative: g(r) = (Lam-2) log r + 4 log(1-r)
    lam = sp.Symbol("lam")
    req_zero_sym(
        (lam - 2) / r - 4 / (1 - r) - ((lam - 2) - (lam + 2) * r) / (r * (1 - r)),
        "T3: GFF trimming derivative",
    )
    print("PASS Theorems 2 & 3: dispersion, involution, KL bounds, N_tilde_d, Casimir, d=2/4 blocks")


def a_box_2_arb(x: arb) -> arb:
    """Exact 4-term formula for a_box(2, x), x in (1/2, 1/sqrt(2))."""
    return arb(2) * (
        (arb(1) + x) * (arb(1) + x).log()
        + (arb(1) - x) * (arb(1) - x).log()
        + (arb(2) * x - arb(1)) * (arb(2) * x - arb(1)).log()
        - (arb(2) * x + arb(1)) * (arb(2) * x + arb(1)).log()
        + arb(2) * arb(2).log()
    )


def a_box_arb(mu: arb, x: arb) -> arb:
    """Exact Lambert-quadrilateral Legendre dual a_box(mu, x), mu > 2x."""
    q = arb(1) / (arb(2) * x * x) - arb(1)
    s_rad = (arb(4) * x * x - arb(1)).sqrt()
    t1 = (arb(1) - (arb(4) * x * x - arb(1)) / (x * x * mu * mu)).sqrt()
    t2 = q / t1
    r1 = (arb(1) - t1 * t1).sqrt()
    r2 = (arb(1) - t2 * t2).sqrt()
    px = (t2 + arb(1) / (arb(2) * x)) / r2
    py = (t1 + arb(1) / (arb(2) * x)) / r1
    p0 = (s_rad / (arb(2) * x * x)) * (arb(1) + x * (t1 + t2)) / (r1 * r2)
    r_val = (p0 - px) / (p0 + px)
    f_cap = arb(4) * py.log() - arb(4) * x * (t1.atanh() + t2.atanh())
    return f_cap - mu * (arb(4) * r_val).log()


def a_box_half_arb(mu: arb) -> arb:
    """Exact x -> 1/2+ limit of a_box(mu, x) = (1/2) a_ref(2*mu) for mu > 1."""
    return aq(1, 2) * a_ref_arb(arb(2) * mu)


def a_ref_arb(mu: arb) -> arb:
    """Normal-scaling reference exponent a_ref(mu) (a_exch for mu<2, a_gff for mu>2)."""
    return (
        (arb(2) + mu) * (arb(2) + mu).log()
        + (arb(2) - mu) * abs(arb(2) - mu).log()
        - (arb(2) * mu + arb(4)) * arb(2).log()
    )


def a_box_2x_arb(x: arb) -> arb:
    """Exact closed-form a_box(2x, x) = lim_{mu -> 2x+} a_box(mu, x)."""
    return (
        (arb(4) - arb(4) * x) * (arb(1) - x).log()
        + (arb(2) + arb(4) * x) * (arb(2) * x + arb(1)).log()
        + (arb(4) * x - arb(2)) * (arb(2) * x - arb(1)).log()
        - arb(4) * x * x.log()
        - arb(8) * x * arb(2).log()
    )


def check_theorem_4() -> dict[str, tuple[Fraction, Fraction]]:
    """Verify MEB/KSW, closed-form triangle & box saddles, D=4 box, and enclosures."""
    x, s, t, u, t1 = sp.symbols("x s t u t1")
    # 1. Minimum enclosing ball (MEB) & KSW identities
    ksw = (4 * x**2 - s) * (4 * x**2 - t) - 4 * (1 - 2 * x**2) ** 2
    req_zero_sym(
        ksw.subs(t, 4 - s - u) - (4 * x**2 * u + s * (4 - s - u) - 4),
        "T4: KSW = 4x^2 u + st - 4",
    )
    req_zero_sym(
        s / 4 + (4 - 2 * s) ** 2 / (16 * u) - (4 - s * (4 - s - u)) / (4 * u),
        "T4: box MEB radius^2 = (4-st)/(4u)",
    )
    req_zero_sym(
        (4 - s * t) - 2 * (4 - s - t) + (2 - s) * (2 - t),
        "T4: (4-st)/(4u) <= 1/2 for s,t <= 2",
    )
    req_zero_sym(
        (4 - s * t) * (4 - s) - 4 * (4 - s - t) - t * (2 - s) ** 2,
        "T4: box MEB >= triangle MEB",
    )
    req_zero_sym(
        4 * x**2 * u + (4 - u) ** 2 / 4 - 4 - u * (u + 16 * x**2 - 8) / 4,
        "T4: KSW upper bound at fixed u",
    )
    req_zero_sym(
        (8 * x**2 - 2) - (8 * x - 4) - 2 * (2 * x - 1) ** 2,
        "T4: s_box - (8x-4)",
    )

    # Theorem 4(a)(2) coercivity weight eps in (0, (x - 1/2)/(x + 3)) for all x > 1/2
    eps_max = (x - sp.Rational(1, 2)) / (x + 3)
    req_zero_sym(1 - eps_max - sp.Rational(7, 2) / (x + 3), "T4: coercivity eps_max < 1")
    req_zero_sym(
        (1 - eps_max) * (x - sp.Rational(1, 2)) - 3 * eps_max
        - (x - sp.Rational(1, 2)) / (2 * (x + 3)),
        "T4: coercivity sum d_e coeff > 0",
    )

    # 2. Closed-form 4-point triangle Landau saddle (exact polynomial reduction)
    S, R1, Rq = sp.symbols("S R1 Rq")
    q = (1 - 2 * x**2) / (2 * x**2)
    rels_tri = [(S, 4 * x**2 - 1), (R1, 1 - t1**2), (Rq, q**2 - t1**2)]
    cv, sv = 1 / R1, t1 / R1
    chL = q * R1 / Rq
    shL = S * t1 / (2 * x**2 * Rq)
    chh, shh = q / Rq, t1 / Rq
    sh2v = 2 * sv * cv
    tp0 = (2 * x + t1) / (2 * x * R1)
    tpx = S / (2 * x)
    tpy = (2 * x * t1 + 1) / (2 * x * R1)
    k_tri = 1 + x * ((1 + t1**2) / (2 * t1) + q / t1)
    for expr, label in [
        (chL**2 - shL**2 - 1, "tri chL^2-shL^2=1"),
        (chh**2 - shh**2 - 1, "tri chh^2-shh^2=1"),
        (cv * chL - chh, "tri -X1.Z = cosh h"),
        (tp0**2 - tpx**2 - tpy**2, "tri P_tilde null"),
        (tp0 * cv - tpy * sv - 1, "tri -P_tilde.X1 = 1"),
        (tp0 + x * cv / sh2v + x * chL / shh - k_tri * cv, "tri stat X1_0"),
        (-tpx + x * shL / shh, "tri stat X1_x"),
        (tpy - x * sv / sh2v - k_tri * sv, "tri stat X1_y"),
        (2 * x * cv * shL / shh - S / (x * R1), "tri mu_Z"),
    ]:
        require(reduce_radicals(expr, rels_tri) == sp.Integer(0), f"T4: {label}")

    # Triangle dF/d(log r) = mu_Z and strict monotonicity of -log r(t1)
    dmlr_sr1 = (
        q / (2 * x**2 * (q**2 - t1**2))
        - 1 / (2 * x * t1 + 1)
        + 2 * x * t1 / (1 - 4 * x**2 * t1**2)
    )
    # Directly differentiate Eq. (5.9) using d(R1)/dt1 = -t1/R1 and d(artanh g)/dt1 = g'/(1-g^2)
    dmlr_direct = sp.Integer(0)
    for g_arg in [S * t1 / (2 * x**2 * q * R1), tpx / tp0, S / (2 * x * R1)]:
        dg_arg = sp.diff(g_arg, t1) + sp.diff(g_arg, R1) * (-t1 / R1)
        dmlr_direct += dg_arg / (1 - g_arg**2)
    require(
        reduce_radicals(dmlr_direct - (S / R1) * dmlr_sr1, rels_tri) == sp.Integer(0),
        "T4: tri d(-log r)/dt1 matches Eq. (5.9)",
    )
    f_tri = (
        sp.log((2 * x * t1 + 1) ** 2 / (4 * x**2 * (1 - t1**2)))
        + sp.log((1 - 4 * x**2 * t1**2) / (4 * x**2 * (1 - t1**2)))
        - x * (sp.log((1 + t1) / (1 - t1)) + sp.log((q + t1) / (q - t1)))
    )
    req_zero_sym(
        sp.diff(f_tri, t1) + (4 * x**2 - 1) / (x * (1 - t1**2)) * dmlr_sr1,
        "T4: tri dF/d(log r) = mu_Z",
    )
    req_zero_sym(
        1 - 2 * x * q - (2 * x - 1) * (x + 1) / x,
        "T4: 1 - 2xq > 0",
    )
    req_zero_sym(
        (-1 / (2 * x * t1 + 1) + 2 * x * t1 / (1 - 4 * x**2 * t1**2))
        + 1
        - 4 * x * t1 * (1 - x * t1) / (1 - 4 * x**2 * t1**2),
        "T4: tri d(-log r)/dt1 > S/R1",
    )

    # 3. Closed-form u = 0 4-point box Landau saddle (Lambert quadrilateral)
    R2 = sp.Symbol("R2")
    t2 = q / t1
    rels_box = [(S, 4 * x**2 - 1), (R1, 1 - t1**2), (R2, 1 - t2**2)]
    sinalp = S / (2 * x**2)
    X0, Xx, Xy = sinalp / (R1 * R2), t2 / R2, t1 / R1
    px = (t2 + 1 / (2 * x)) / R2
    py = (t1 + 1 / (2 * x)) / R1
    p0 = sinalp * (1 + x * (t1 + t2)) / (R1 * R2)
    k_box = 1 + x * ((1 + t1**2) / (2 * t1) + (1 + t2**2) / (2 * t2))
    sh2w = 2 * t2 / R2**2
    for expr, label in [
        (X0**2 - Xx**2 - Xy**2 - 1, "box X1 on H^2"),
        (p0**2 - px**2 - py**2, "box P_tilde null"),
        (p0 * X0 - px * Xx - py * Xy - 1, "box -P_tilde.X1 = 1"),
        (p0 + x * X0 / (2 * t1 / R1**2) + x * X0 / sh2w - k_box * X0, "box stat_0"),
        (px + x * Xx / (2 * t1 / R1**2) - x * Xx / sh2w - k_box * Xx, "box stat_x"),
        (py - x * Xy / (2 * t1 / R1**2) + x * Xy / sh2w - k_box * Xy, "box stat_y"),
    ]:
        require(reduce_radicals(expr, rels_box) == sp.Integer(0), f"T4: {label}")

    # Box dF/d(log r) = mu and 1 - mu*px/(2*p0) > 0
    u2 = (t2 + 1 / (2 * x)) ** 2 * (1 - t1**2) / ((t1 + 1 / (2 * x)) ** 2 * (1 - t2**2))
    mu_dlr = (
        -sp.diff(u2, t1)
        * 2
        * x
        * (1 - t2**2)
        * (t1 + 1 / (2 * x)) ** 2
        / ((1 - t1**2) * (t2 + 1 / (2 * x)) * (1 + x * (t1 + t2)))
    )
    # Directly differentiate log r = log((p0 - px)/(p0 + px)) from Eq. (5.11)
    dr1_dt1 = -t1 / R1
    dr2_dt1 = q**2 / (t1**3 * R2)
    dp0 = sp.diff(p0, t1) + sp.diff(p0, R1) * dr1_dt1 + sp.diff(p0, R2) * dr2_dt1
    dpx = sp.diff(px, t1) + sp.diff(px, R1) * dr1_dt1 + sp.diff(px, R2) * dr2_dt1
    dlogr_direct = (dp0 - dpx) / (p0 - px) - (dp0 + dpx) / (p0 + px)
    require(
        reduce_radicals((S / (x * R1)) * dlogr_direct - mu_dlr, rels_box) == sp.Integer(0),
        "T4: box mu*d(log r)/dt1 matches Eq. (5.11)",
    )
    f_box = (
        2 * sp.log((t1 + 1 / (2 * x)) ** 2 / (1 - t1**2))
        - 2 * x * (sp.log((1 + t1) / (1 - t1)) + sp.log((1 + t2) / (1 - t2)))
    )
    req_zero_sym(sp.diff(f_box, t1) - mu_dlr, "T4: box dF/d(log r) = mu")
    req_zero_sym(
        1
        - (t2 + 1 / (2 * x)) * x / (1 + x * (t1 + t2))
        - t1 * x * (2 * t1 * x + 1) / (2 * t1**2 * x**2 + 2 * t1 * x + 1 - 2 * x**2),
        "T4: 1 - mu*px/(2*p0) > 0",
    )

    # Exact mu = 2 reduction and a_box'(2, x) < 0 sign polynomial
    t1_2 = 1 / (2 * x)
    t2_2 = q / t1_2
    req_zero_sym(1 - t2_2 - (1 + x) * (2 * x - 1) / x, "T4: 1 - t2 at mu=2")
    req_zero_sym(1 + t2_2 - (1 - x) * (2 * x + 1) / x, "T4: 1 + t2 at mu=2")
    req_zero_sym(
        (t2_2 + 1 / (2 * x)) ** 2 / (1 - t2_2**2)
        - (3 - 4 * x**2) ** 2 / (4 * (1 - x**2) * (4 * x**2 - 1)),
        "T4: px^2 at mu=2",
    )
    req_zero_sym(
        (4 * x**2 - 1)
        / (4 * x**4)
        * (1 + x * (t1_2 + t2_2)) ** 2
        / ((1 - t1_2**2) * (1 - t2_2**2))
        - (5 - 4 * x**2) ** 2 / (4 * (1 - x**2) * (4 * x**2 - 1)),
        "T4: p0^2 at mu=2",
    )
    req_zero_sym(
        (5 - 4 * x**2 - (3 - 4 * x**2)) / (5 - 4 * x**2 + (3 - 4 * x**2))
        - 1 / (4 * (1 - x**2)),
        "T4: r_box(2, x) = 1/(4(1-x^2))",
    )
    req_zero_sym(
        (1 - x) * (2 * x + 1) ** 2
        - (1 + x) * (2 * x - 1) ** 2
        - 2 * x * (3 - 4 * x**2),
        "T4: a_box'(2, x) < 0 polynomial",
    )
    for xv in [aq(51, 100), aq(13, 25), aq(3, 5), aq(2, 3), aq(7, 10)]:
        req_close_arb(a_box_arb(arb(2), xv), a_box_2_arb(xv), 50, "T4: a_box(2,x) match")
    # Check x -> 1/2+ limit of a_box(2, x) = log(27/16) = a_box_half(2)
    req_close_arb(a_box_half_arb(arb(2)), aq(27, 16).log(), 50, "T4: a_box(2, 1/2+)")
    # Check x -> 1/2+ limit of a_box(mu, x) at mu = 2, 5/2 for x = 1/2 + 10^{-20}
    req_close_arb(
        a_box_arb(aq(5, 2), aq(1, 2) + aq(1, 10**20)),
        a_box_half_arb(aq(5, 2)),
        17,
        "T4: a_box(5/2, 1/2+) limit",
    )

    # 4. D = 4 (d = 3) complex box identities
    xr, ur, yr, vr, wr, p = sp.symbols("xr ur yr vr wr p", real=True)
    y0sq = ur * (2 * (1 - 2 * xr**2) - ur / 4)
    umin = 2 * (1 - 2 * xr**2) / xr**2
    sc = 2 - ur / 2 + sp.I * yr
    tc = 2 - ur / 2 - sp.I * yr
    d_poly = (
        xr**2
        - p**2 * (1 - vr**2) * sc / 4
        - (1 - p) ** 2 * (1 - wr**2) * tc / 4
        - p * (1 - p)
    )
    Ap, Bp, Cp = sp.Poly(sp.expand(d_poly), p).all_coeffs()
    disc = Bp**2 - 4 * Ap * Cp
    claim_re = (
        (yr**2 - y0sq) * (1 - vr**2) * (1 - wr**2)
        + 2 * xr**2 * (ur - umin) * (vr**2 + wr**2)
        + ((2 - ur / 2) ** 2 + y0sq) * vr**2 * wr**2
    )
    req_zero_sym(sp.re(sp.expand(-4 * disc)) - claim_re, "T4: D=4 Re(-4 disc)")
    req_zero_sym(
        sp.re(sp.expand(Ap)) - (ur / 4 + (2 - ur / 2) * (vr**2 + wr**2) / 4),
        "T4: D=4 Re(A) > 0",
    )
    req_zero_sym((2 - ur / 2) ** 2 + y0sq - 4 * (1 - xr**2 * ur), "T4: |s_+|^2")
    req_zero_sym(
        1 - xr**2 * 8 * (1 - 2 * xr**2) - (4 * xr**2 - 1) ** 2,
        "T4: 1 - x^2 u_max = (4x^2-1)^2",
    )
    # Check p-antiderivative and -(B + 2C) = 1 - 2x^2 at v = w = 0
    As, Bs, Cs = sp.symbols("As Bs Cs")
    Ds = As * p**2 + Bs * p + Cs
    c0 = -Cs * (2 * As + Bs) / (As * (4 * As * Cs - Bs**2))
    c1 = -(As * Bs - 2 * As * Cs + Bs**2) / (As * (4 * As * Cs - Bs**2))
    c2 = -(Bs + 2 * Cs) / (4 * As * Cs - Bs**2)
    req_zero_sym(
        sp.diff((c1 * p + c0) / Ds, p) + c2 / Ds - p * (1 - p) / Ds**2,
        "T4: D=4 box p-antiderivative",
    )
    req_zero_sym(
        -(Bp + 2 * Cp) - (1 - 2 * xr**2),
        "T4: -(B+2C) = 1 - 2x^2 identically in (v, w)",
    )
    req_zero_sym(
        sp.im(sp.expand(-4 * disc)) - 4 * xr**2 * yr * (vr**2 - wr**2),
        "T4: D=4 Im(-4 disc)",
    )
    # Check crossed-box KSW > 0 at s = t = 2 - u/2 for u in [u_max, 8x^2 - 2] (concave in u)
    ksw_su = (2 - ur / 2) * (4 * xr**2 + ur) - 4
    req_zero_sym(
        ksw_su.subs(ur, 8 * (1 - 2 * xr**2)) - 4 * (12 * xr**2 - 5) * (1 - 2 * xr**2),
        "T4: crossed box at u = u_max",
    )
    req_zero_sym(
        ksw_su.subs(ur, 8 * xr**2 - 2) - 2 * (12 * xr**2 - 5) * (1 - 2 * xr**2),
        "T4: crossed box at u = 8x^2 - 2",
    )
    # Check |c_v|^2 = 16 (1 - 2x^2)^2 (1 - x^2 u) at y^2 = y0^2
    cv_box = sp.expand(sp.diff(-4 * disc, vr, 2).subs({vr: 0, wr: 0}) / 2)
    cw_box = sp.expand(sp.diff(-4 * disc, wr, 2).subs({vr: 0, wr: 0}) / 2)
    req_zero_sym(
        sp.expand(cv_box * cw_box).subs(yr**2, y0sq)
        - 16 * (1 - 2 * xr**2) ** 2 * (1 - xr**2 * ur),
        "T4: D=4 |c_v|^2",
    )
    # Check Re D(p) at v=w=0 for u' > u_max
    req_zero_sym(
        sp.re(sp.expand(d_poly.subs({vr: 0, wr: 0})))
        - ((ur - 8 * (1 - 2 * xr**2)) / 16 + ur * (p - sp.Rational(1, 2)) ** 2 / 4),
        "T4: D=4 Re D(p) at v=w=0",
    )

    # 5. Certified arb enclosures (20 decimal digits, outward-rounded)
    res: dict[str, tuple[Fraction, Fraction]] = {}
    res["m_chi_star"] = bisect_root(
        a_box_2_arb, Fraction(53, 100), Fraction(54, 100), decreasing=True, steps=95
    )
    # Check a_box(2, x) is positive on (1/2, 0.53] and negative on [0.54, 1/sqrt(2))
    req_pos(a_box_2_arb(aq(53, 100)), "T4: a_box(2, 0.53) > 0")
    req_neg(a_box_2_arb(aq(54, 100)), "T4: a_box(2, 0.54) < 0")

    # mu_crit(1/2+), mu_crit(0.52), mu_crit(2/3)
    res["mu_crit_half"] = bisect_root(
        lambda m: a_box_half_arb(m) - a_ref_arb(m),
        Fraction(21, 10),
        Fraction(22, 10),
        decreasing=True,
        steps=95,
    )
    lo_h, hi_h = res["mu_crit_half"]
    res["mu_crit_half_sq"] = (lo_h * lo_h, hi_h * hi_h)

    x52 = aq(13, 25)
    res["mu_crit_052"] = bisect_root(
        lambda m: a_box_arb(m, x52) - a_ref_arb(m),
        Fraction(201, 100),
        Fraction(21, 10),
        decreasing=True,
        steps=95,
    )
    lo_52, hi_52 = res["mu_crit_052"]
    res["mu_crit_052_sq"] = (lo_52 * lo_52, hi_52 * hi_52)

    x23 = aq(2, 3)
    # Also certify strict decrease of a_box - a_ref on [3/2, 2) at x = 2/3 by checking s_box(3/2) < 9/4
    q23 = arb(1) / (arb(2) * x23 * x23) - arb(1)
    t1_15 = (arb(1) - (arb(4) * x23 * x23 - arb(1)) / (x23 * x23 * aq(9, 4))).sqrt()
    t2_15 = q23 / t1_15
    px_15 = (t2_15 + arb(1) / (arb(2) * x23)) / (arb(1) - t2_15 * t2_15).sqrt()
    py_15 = (t1_15 + arb(1) / (arb(2) * x23)) / (arb(1) - t1_15 * t1_15).sqrt()
    s_box_15 = arb(4) * px_15 * px_15 / (px_15 * px_15 + py_15 * py_15)
    req_lt(s_box_15, aq(9, 4), "T4: s_box(3/2, 2/3) < 9/4 (past mu_peak)")
    res["mu_crit_23"] = bisect_root(
        lambda m: a_box_arb(m, x23) - a_ref_arb(m),
        Fraction(3, 2),
        Fraction(17, 10),
        decreasing=True,
        steps=95,
    )
    lo_23, hi_23 = res["mu_crit_23"]
    res["mu_crit_23_sq"] = (lo_23 * lo_23, hi_23 * hi_23)

    # s_fail(x) = 4 * (2 * exp(a_box(2, x)/4) - 1)^2
    s_fail_half = arb(4) * (arb(3) ** aq(3, 4) - arb(1)) ** 2
    req_close_arb(
        s_fail_half,
        arb(4) * (arb(2) * (aq(27, 16).log() / arb(4)).exp() - arb(1)) ** 2,
        50,
        "T4: s_fail(1/2+) = 4(3^(3/4)-1)^2",
    )
    res["s_fail_half"] = arb_to_bracket(s_fail_half, 20)
    ab2_52 = a_box_2_arb(x52)
    res["a_box_2_052"] = arb_to_bracket(ab2_52, 20)
    s_fail_52 = arb(4) * (arb(2) * (ab2_52 / arb(4)).exp() - arb(1)) ** 2
    res["s_fail_052"] = arb_to_bracket(s_fail_52, 20)
    log_27_16_a = aq(27, 16).log()
    res["log_27_16"] = arb_to_bracket(log_27_16_a, 20)

    # Threshold ordering chain
    t_vals = [
        aq(1, 2),
        af(res["m_chi_star"][0]).union(af(res["m_chi_star"][1])),
        arb(1) / arb(3).sqrt(),
        aq(3, 8).sqrt(),
        ((arb(1) + arb(5).sqrt()) / arb(8)).sqrt(),
        aq(5, 12).sqrt(),
        arb(1) / arb(2).sqrt(),
    ]
    for i in range(len(t_vals) - 1):
        req_lt(t_vals[i], t_vals[i + 1], f"T4: threshold order {i} < {i+1}")

    # Check u_max = s_a root is (1 + sqrt(5))/8: 8(1 - 2z) = 4 - 1/z <=> 16 z^2 - 4 z - 1 = 0
    z = sp.Symbol("z")
    req_zero_sym(z * (8 * (1 - 2 * z) - (4 - 1 / z)) + (16 * z**2 - 4 * z - 1), "T4: u_max=s_a")
    req_lt(s_fail_half, arb(8), "T4: s_fail(1/2+) < 8")

    # Check G_BB(r) quadratic/hypergeometric identity for d = 2..6
    for d in range(2, 7):
        dv = aq(29, 4)
        rv = aq(2, 5)
        cd = dv.gamma() / (
            arb(2) * (arb.pi() ** aq(d, 2)) * (dv - aq(d, 2) + arb(1)).gamma()
        )
        g1 = cd * (-dv * rv).exp() * ((-arb(2) * rv).exp()).hypgeom_2f1(
            aq(d, 2), dv, dv - aq(d, 2) + arb(1)
        )
        uv = rv.cosh() - arb(1)
        g2 = cd * ((arb(2) * uv) ** (-dv)) * acb(-arb(2) / uv).hypgeom_2f1(
            acb(dv),
            acb(dv - aq(d, 2) + aq(1, 2)),
            acb(arb(2) * dv - arb(d) + arb(1)),
            ab=(d % 2 == 1),
        ).real
        req_close_arb(g1, g2, 40, f"T4: G_BB identity d={d}")
        req_lt(cd * (-dv * rv).exp(), g1, f"T4: G_BB lower bound d={d}")

    expected_t4 = {
        "m_chi_star": ("0.53426010549632629236", "0.53426010549632629237"),
        "log_27_16": ("0.52324814376454783651", "0.52324814376454783652"),
        "a_box_2_052": ("0.17451245008922512623", "0.17451245008922512624"),
        "mu_crit_half": ("2.16574588001458609565", "2.16574588001458609566"),
        "mu_crit_half_sq": ("4.69045521680015395313", "4.69045521680015395314"),
        "mu_crit_052": ("2.03789249648232436333", "2.03789249648232436334"),
        "mu_crit_052_sq": ("4.15300582721896041757", "4.15300582721896041758"),
        "mu_crit_23": ("1.57188131922371086179", "1.57188131922371086180"),
        "mu_crit_23_sq": ("2.47081088172447361008", "2.47081088172447361009"),
        "s_fail_half": ("6.54855323518830638638", "6.54855323518830638639"),
        "s_fail_052": ("4.74531870869064615327", "4.74531870869064615328"),
    }
    raw_t4 = {
        "log_27_16": log_27_16_a,
        "a_box_2_052": ab2_52,
        "s_fail_half": s_fail_half,
        "s_fail_052": s_fail_52,
    }
    print("PASS Theorem 4: MEB/KSW, triangle & box saddles, D=4 box, G_BB, threshold chain")
    for key, (lo_s, hi_s) in expected_t4.items():
        lo, hi = res[key]
        ball = raw_t4[key] if key in raw_t4 else af(lo).union(af(hi))
        req_in_dec(ball, lo_s, hi_s, f"T4: pinned bracket {key}")
        b_str = fmt_bracket(lo, hi, 20)
        require(b_str == f"[{lo_s}, {hi_s}]", f"T4: exact printed bracket {key}")
        print(f"  {key} in {b_str}")
    return res


def check_theorem_5() -> None:
    """Verify DFMMR PDE, s* saddle, d=2 OPE factorization, r_n/L/I1/I2, and GFF."""
    # 1. DFMMR PDE recurrence in all d
    p, m, d, b, k, j = sp.symbols("p m d b k j")
    a_exp = p + 2 * m
    c_tm = a_exp * (a_exp - 1) - (d - 1) * a_exp
    c_tm1 = -2 * m * (2 * a_exp + 1) - 2 * m * d + 4 * m * (m + 1) + 2 * m * (d - 1)
    # Directly verify Box(z0^(p+2m) (z0^2 + rho^2)^(-m)) in Poincare coordinates
    z0, rho_p = sp.symbols("z0 rho_p", positive=True)
    r2_p = z0**2 + rho_p**2
    f_p = z0**a_exp * r2_p ** (-m)
    box_f = (
        z0**2 * (sp.diff(f_p, z0, 2) + sp.diff(f_p, rho_p, 2) + (d - 1) / rho_p * sp.diff(f_p, rho_p))
        - (d - 1) * z0 * sp.diff(f_p, z0)
    )
    req_zero_sym(
        sp.expand(box_f / f_p - (c_tm + c_tm1 * z0**2 / r2_p)),
        "T5: direct Poincare Laplacian on z0^p t^m",
    )
    # Lemma 6.2 (d = 2, b_ex = b + 2*eps) PDE, recurrence, Stirling, and angle/scaling checks
    eps_s, c_s = sp.symbols("eps_s c_s")
    b_ex_s = b + 2 * eps_s
    req_zero_sym(
        (b_ex_s * (b_ex_s - 2) - c_tm).subs({d: 2, p: b - 2 * k})
        - 4 * (k + eps_s - m) * (b - k + eps_s - 1 + m),
        "T5: Lemma 6.2 PDE t^m coeff",
    )
    req_zero_sym(
        (-c_tm1).subs({d: 2, p: b - 2 * k}) - 4 * m * (b - 2 * k + m),
        "T5: Lemma 6.2 PDE t^{m+1} coeff",
    )
    req_zero_sym(
        (b + c_s - sp.Rational(3, 2))
        + (b + c_s - sp.Rational(1, 2))
        + (k + eps_s - c_s - sp.Rational(1, 2))
        - (c_s + b - k + eps_s - sp.Rational(1, 2))
        - (b + 2 * k - 2),
        "T5: Lemma 6.2 Phi(c+iy) Stirling power",
    )
    req_zero_sym(4 * k + (m - 2 * k) - (2 * k + m), "T5: Lemma 6.2 sigma power cancels")
    req_zero_sym(
        4 * k + 2 * b + (m - 2 * k) - (2 * k + m) - (2 * b - 2 * k + m) - (2 * k - m),
        "T5: Lemma 6.2 power of 2 = 2k - m",
    )
    req_lt(aq(1, 8), (arb(1) - arb(1) / arb(2).sqrt()) / arb(2), "T5: Lemma 6.2 |s+2|^2 >= (tau+2)^2/8")
    req_lt(arb(8) ** aq(1, 4), arb(2), "T5: Lemma 6.2 8^(1/4) < 2")
    require(
        Fraction(1) + Fraction(3, 4) + Fraction(1, 16) == Fraction(29, 16)
        and Fraction(9, 16) + Fraction(1, 2) + Fraction(5, 16) == Fraction(22, 16)
        and Fraction(1, 16) + Fraction(3, 4) + Fraction(5, 16) == Fraction(18, 16)
        and Fraction(2) - Fraction(29, 16) == Fraction(3, 16),
        "T5: Lemma 6.2 y-exponent fractions",
    )
    # Certified complex-m check of 4(m-1)(b-2k+m-1)phi(m-1) + psi_0(m) = 0 (k=3, b=10/3, eps=17/5)
    mc = cq(11, 2, 7, 10)
    bc_l, ec_l = cq(10, 3), cq(17, 5)
    pi_c = acb(arb.pi())
    def _phi_l(mv: acb) -> acb:
        return (
            mv.gamma()
            * (bc_l - acb(6) + mv).gamma()
            * (acb(3) + ec_l - mv).gamma()
            / ((mv + bc_l - acb(3) + ec_l).gamma() * (pi_c * (mv - acb(6))).sin())
        )
    psi0_mc = acb(4) * (acb(3) + ec_l - mc) * (bc_l - acb(4) + ec_l + mc) * _phi_l(mc)
    rec_mc = acb(4) * (mc - acb(1)) * (bc_l - acb(7) + mc) * _phi_l(mc - acb(1))
    req_close_acb(rec_mc + psi0_mc, acb(0), 50, "T5: Lemma 6.2 phi(m) recurrence")
    l_m = (b * (b - d) - c_tm).subs(p, b - 2 * k)
    l_m1 = (-c_tm1).subs(p, b - 2 * k)
    req_zero_sym(
        l_m.subs(m, k + j) + 2 * j * (2 * b - d + 2 * j),
        "T5: DFMMR L_m(k+j)",
    )
    req_zero_sym(
        l_m1.subs(m, k + j) - 4 * (k + j) * (b - k + j),
        "T5: DFMMR L_{m+1}(k+j)",
    )
    req_zero_sym(
        -l_m.subs(m, k + j) / l_m1.subs(m, k + j - 1)
        - j * (2 * b - d + 2 * j) / (2 * (k + j - 1) * (b - k + j - 1)),
        "T5: DFMMR alpha_{j-1}/alpha_j",
    )

    # 2. Exact linear saddle s* for [chi chi]_{0,0} in all d >= 2
    x, s = sp.symbols("x s")
    half = sp.Rational(1, 2)
    lhs = (s + x + half) * (s + x - half) ** 2
    rhs = s * (s + x) * (s + 2 * x - half)
    den = 1 + 2 * x - 4 * x**2
    s_star = (2 * x - 1) ** 2 * (2 * x + 1) / (2 * den)
    req_zero_sym(lhs - rhs + (den / 4) * (s - s_star), "T5: DFMMR linear saddle eq")
    req_zero_sym(half - s_star - 2 * x * (1 - 2 * x**2) / den, "T5: 1/2 - s*")
    req_zero_sym(s_star + x + half - (1 - x) * (2 * x + 1) / den, "T5: s*+x+1/2")
    req_zero_sym(s_star + x - half - x * (2 * x - 1) / den, "T5: s*+x-1/2")
    req_zero_sym(s_star + x - 1 / (2 * den), "T5: s*+x")
    req_zero_sym(s_star + 2 * x - half - 4 * x**2 * (1 - x) / den, "T5: s*+2x-1/2")

    # Verify 2*lj(s*) == a_box(2x, x) and 2*lj(1/2) == a_exch(2x) == log_Xi(2x)
    # via exact formal-logarithm cancellation (including affine terms) + arb values
    def h_sym(z: sp.Expr) -> sp.Expr:
        return z * sp.log(z) - z

    lj = (
        h_sym(half)
        + h_sym(x + half)
        + h_sym(1 - x)
        - 2 * h_sym(sp.Integer(1))
        + h_sym(s + x + half)
        + 2 * h_sym(s + x - half)
        - h_sym(s)
        - h_sym(s + x)
        - h_sym(s + 2 * x - half)
    )
    a_ex = (
        (2 + 2 * x) * sp.log(2 + 2 * x)
        + (2 - 2 * x) * sp.log(2 - 2 * x)
        - (4 * x + 4) * sp.log(2)
    )
    log_xi = (
        2 * h_sym(1 + x)
        + 4 * h_sym(x)
        + 2 * h_sym(1 - x)
        - 4 * h_sym(sp.Integer(1))
        - 2 * h_sym(2 * x)
    )
    # Exact formal-logarithm cancellation (all base factors strictly positive on (1/2, 1/sqrt(2)))
    l2, lx, l1mx, l1px, l2xm1, l2xp1, ld = sp.symbols("l2 lx l1mx l1px l2xm1 l2xp1 ld")
    log_bases: list[tuple[sp.Expr, sp.Symbol]] = [
        (sp.Integer(2), l2),
        (x, lx),
        (1 - x, l1mx),
        (1 + x, l1px),
        (2 * x - 1, l2xm1),
        (2 * x + 1, l2xp1),
        (den, ld),
    ]
    # Each tuple gives (arg, exponents of [2, x, 1-x, 1+x, 2x-1, 2x+1, D_x])
    log_specs: list[tuple[sp.Expr, tuple[int, int, int, int, int, int, int]]] = [
        (sp.Integer(2), (1, 0, 0, 0, 0, 0, 0)),
        (half, (-1, 0, 0, 0, 0, 0, 0)),
        (x, (0, 1, 0, 0, 0, 0, 0)),
        (2 * x, (1, 1, 0, 0, 0, 0, 0)),
        (1 - x, (0, 0, 1, 0, 0, 0, 0)),
        (2 - 2 * x, (1, 0, 1, 0, 0, 0, 0)),
        (1 + x, (0, 0, 0, 1, 0, 0, 0)),
        (2 + 2 * x, (1, 0, 0, 1, 0, 0, 0)),
        (x - half, (-1, 0, 0, 0, 1, 0, 0)),
        (2 * x - 1, (0, 0, 0, 0, 1, 0, 0)),
        (x + half, (-1, 0, 0, 0, 0, 1, 0)),
        (2 * x + 1, (0, 0, 0, 0, 0, 1, 0)),
        (s_star, (-1, 0, 0, 0, 2, 1, -1)),
        (s_star + x + half, (0, 0, 1, 0, 0, 1, -1)),
        (s_star + x - half, (0, 1, 0, 0, 1, 0, -1)),
        (s_star + x, (-1, 0, 0, 0, 0, 0, -1)),
        (s_star + 2 * x - half, (2, 2, 1, 0, 0, 0, -1)),
    ]
    log_subs: dict[sp.Expr, sp.Expr] = {}
    for arg_e, exps in log_specs:
        fac_e = sp.Integer(1)
        lin_e = sp.Integer(0)
        for (base_e, lsym), ep in zip(log_bases, exps):
            if ep != 0:
                fac_e = fac_e * (base_e ** ep)
                lin_e = lin_e + ep * lsym
        req_zero_sym(arg_e - fac_e, f"T5: formal-log factorization {arg_e}")
        log_subs[sp.log(arg_e)] = lin_e

    def req_zero_formal_log(expr: sp.Expr, msg: str) -> None:
        mapped = expr.xreplace(log_subs)
        require(not mapped.has(sp.log), f"{msg} (unmapped log)")
        req_zero_sym(mapped, msg)

    ab_2x_s = (
        (4 - 4 * x) * sp.log(1 - x)
        + (2 + 4 * x) * sp.log(2 * x + 1)
        + (4 * x - 2) * sp.log(2 * x - 1)
        - 4 * x * sp.log(x)
        - 8 * x * sp.log(2)
    )
    req_zero_formal_log(2 * lj.subs(s, half) - a_ex, "T5: exact 2*lj(1/2) == a_ex")
    req_zero_formal_log(2 * lj.subs(s, s_star) - ab_2x_s, "T5: exact 2*lj(s*) == a_box(2x)")
    req_zero_formal_log(log_xi - a_ex, "T5: exact log_Xi == a_ex")

    def h_arb(z: arb) -> arb:
        return z * z.log() - z

    def lj_arb(xv: arb, sv: arb) -> arb:
        hf = aq(1, 2)
        return (
            h_arb(hf)
            + h_arb(xv + hf)
            + h_arb(arb(1) - xv)
            + arb(2)
            + h_arb(sv + xv + hf)
            + arb(2) * h_arb(sv + xv - hf)
            - h_arb(sv)
            - h_arb(sv + xv)
            - h_arb(sv + arb(2) * xv - hf)
        )

    expected_gb = {
        "13/25": ("0.59225624065883405249", "0.59225624065883405250"),
        "3/5": ("0.15082128523797966905", "0.15082128523797966906"),
        "2/3": ("0.01933602449141919159", "0.01933602449141919160"),
    }
    for x_lbl, xv in [("13/25", aq(13, 25)), ("3/5", aq(3, 5)), ("2/3", aq(2, 3))]:
        dv = arb(1) + arb(2) * xv - arb(4) * xv * xv
        sv = (arb(2) * xv - arb(1)) ** 2 * (arb(2) * xv + arb(1)) / (arb(2) * dv)
        ab2x_v = a_box_2x_arb(xv)
        aex_v = a_ref_arb(arb(2) * xv)
        req_close_arb(arb(2) * lj_arb(xv, sv), ab2x_v, 50, "T5: 2*lj(s*) = a_box(2x)")
        req_close_arb(arb(2) * lj_arb(xv, aq(1, 2)), aex_v, 50, "T5: 2*lj(1/2) = a_ex")
        lxi_v = (
            arb(2) * h_arb(arb(1) + xv)
            + arb(4) * h_arb(xv)
            + arb(2) * h_arb(arb(1) - xv)
            + arb(4)
            - arb(2) * h_arb(arb(2) * xv)
        )
        req_close_arb(lxi_v, aex_v, 50, "T5: log_Xi = a_ex")
        req_lt(aex_v, ab2x_v, "T5: a_box(2x) > a_exch(2x)")
        # Also verify lim_{mu -> 2x+} a_box(mu, x) approaches a_box_2x(x)
        req_close_arb(
            a_box_arb(arb(2) * xv + aq(1, 10**20), xv),
            ab2x_v,
            17,
            "T5: a_box(2x+, x) limit",
        )
        gb_v = ab2x_v - aex_v
        lo_s, hi_s = expected_gb[x_lbl]
        req_in_dec(gb_v, lo_s, hi_s, f"T5: pinned gamma_box(2x) at x={x_lbl}")
        lo_gb, hi_gb = arb_to_bracket(gb_v, 20)
        b_str = fmt_bracket(lo_gb, hi_gb, 20)
        require(b_str == f"[{lo_s}, {hi_s}]", f"T5: exact printed gamma_box(2x) at x={x_lbl}")
        print(f"  gamma_box(2x) at x={x_lbl} in {b_str}")

    # 3. Exact d = 2 Stirling exponent identities at mu = 2:
    #    2*(log_At + 2*log_L) - 2*log_c1d == a_box(2, x)
    #    log_cI1 - log_L == -a_box(2, x) / 2
    log_at = (
        2 * h_sym(x + half)
        + 4 * h_sym(half)
        + 2 * h_sym(x - half)
        - 4 * h_sym(x)
        - 2 * h_sym(sp.Integer(1))
    )
    log_l = (
        4 * h_sym(sp.Integer(1))
        - h_sym(sp.Integer(2))
        - 4 * h_sym(half)
        + h_sym(x)
        + h_sym(x + 1)
        - 2 * h_sym(x + half)
    )
    log_c1d = (
        2 * h_sym(sp.Integer(1))
        + h_sym(1 + x)
        - 2 * h_sym(x)
        - h_sym(1 - x)
        - h_sym(sp.Integer(2))
    )
    log_ci1 = h_sym(x) - 2 * h_sym(x - half) - h_sym(1 - x)
    ab2_s = 2 * (
        (1 + x) * sp.log(1 + x)
        + (1 - x) * sp.log(1 - x)
        + (2 * x - 1) * sp.log(2 * x - 1)
        - (2 * x + 1) * sp.log(2 * x + 1)
        + 2 * sp.log(2)
    )
    req_zero_formal_log(
        2 * (log_at + 2 * log_l) - 2 * log_c1d - ab2_s,
        "T5: exact log_lam2 == a_box(2,x)",
    )
    req_zero_formal_log(
        log_ci1 - log_l + ab2_s / 2,
        "T5: exact log_cI1 - log_L == -a_box(2,x)/2",
    )
    # Also check I_2 exponent: log(cI2 * 4^h / L) + 2x log 2 < -4/5 on [1/2, 11/20].
    # Note log(cI2 * 4^h / L) + 2x log 2 = (1-x)log(1-x) - (1+x)log(1+x) + (2x+1)log(2x+1) - 2 log 2.
    log_ci2_4h = (
        4 * h_sym(sp.Integer(1))
        - 2 * h_sym(sp.Integer(2))
        + 2 * sp.log(2)
        + h_sym(x)
        + h_sym(1 - x)
        - 2 * h_sym(half)
    )
    i2_exp_s = (
        (1 - x) * sp.log(1 - x)
        - (1 + x) * sp.log(1 + x)
        + (2 * x + 1) * sp.log(2 * x + 1)
        - 2 * sp.log(2)
    )
    req_zero_formal_log(
        log_ci2_4h - log_l + 2 * x * sp.log(2) - i2_exp_s,
        "T5: exact I_2 exponent",
    )
    req_zero_formal_log(
        sp.diff(i2_exp_s, x) - (2 * sp.log(2 * x + 1) - sp.log(1 - x) - sp.log(1 + x)),
        "T5: exact d/dx I_2 exponent",
    )
    # Certify i2_exp_s < -4/5 on [1/2, 11/20] via monotonicity:
    # d/dx i2_exp_s = log((2x+1)^2 / (1-x^2)) > 0 since (2x+1)^2 - (1-x^2) = x(5x+4) > 0
    req_zero_sym((2 * x + 1) ** 2 - (1 - x**2) - x * (5 * x + 4), "T5: I_2 exp increasing")
    x55 = aq(11, 20)
    i2_55 = (
        (arb(1) - x55) * (arb(1) - x55).log()
        - (arb(1) + x55) * (arb(1) + x55).log()
        + (arb(2) * x55 + arb(1)) * (arb(2) * x55 + arb(1)).log()
        - arb(2) * arb(2).log()
    )
    req_lt(i2_55, aq(-4, 5), "T5: I_2 exponent < -4/5 on [1/2, 11/20]")
    for xv in [aq(13, 25), aq(3, 5)]:
        hf = aq(1, 2)
        lat = (
            arb(2) * h_arb(xv + hf)
            + arb(4) * h_arb(hf)
            + arb(2) * h_arb(xv - hf)
            - arb(4) * h_arb(xv)
            + arb(2)
        )
        ll = (
            -arb(4)
            - h_arb(arb(2))
            - arb(4) * h_arb(hf)
            + h_arb(xv)
            + h_arb(xv + arb(1))
            - arb(2) * h_arb(xv + hf)
        )
        lc1d = (
            -arb(2)
            + h_arb(arb(1) + xv)
            - arb(2) * h_arb(xv)
            - h_arb(arb(1) - xv)
            - h_arb(arb(2))
        )
        lci1 = h_arb(xv) - arb(2) * h_arb(xv - hf) - h_arb(arb(1) - xv)
        lci2 = (
            -arb(4)
            - arb(2) * h_arb(arb(2))
            + arb(2) * arb(2).log()
            + h_arb(xv)
            + h_arb(arb(1) - xv)
            - arb(2) * h_arb(hf)
        )
        i2v = (
            (arb(1) - xv) * (arb(1) - xv).log()
            - (arb(1) + xv) * (arb(1) + xv).log()
            + (arb(2) * xv + arb(1)) * (arb(2) * xv + arb(1)).log()
            - arb(2) * arb(2).log()
        )
        req_close_arb(
            arb(2) * (lat + arb(2) * ll) - arb(2) * lc1d,
            a_box_2_arb(xv),
            50,
            "T5: log_lam2 = a_box(2, x)",
        )
        req_close_arb(
            lci1 - ll, -a_box_2_arb(xv) / arb(2), 50, "T5: log(cI1/L) = -a_box(2,x)/2"
        )
        req_close_arb(
            lci2 - ll + arb(2) * xv * arb(2).log(), i2v, 50, "T5: I_2 exponent match"
        )

    # 4. Exact I_1 coefficient monotonicity identity
    delta = sp.Symbol("delta")
    req_zero_sym(
        (k + m - 1) * (m - delta) - (k - delta + m) * m + delta * (k - 1) + m,
        "T5: I_1 |c_m| strictly decreasing for m > delta",
    )

    # 5. Certified arb check of L(k,b,2k-1) Chu-Vandermonde, DFMMR a_{1122}(n, l) = A_t r_n L,
    #    and explicit super-threshold OPE ratio at k = 50, 100 (x = 0.52)
    def fac_a(nv: int) -> arb:
        return arb(fmpz(nv + 1)).gamma()

    def l_arb(kv: int, bv: arb, hv: arb) -> arb:
        pv = hv - arb(2 * kv - 1)
        c1 = [pv.rising(i) / fac_a(i) for i in range(kv)]
        c2 = [((arb(1) - hv).rising(i) / fac_a(i)) ** 2 for i in range(kv)]
        c3 = [
            (arb(kv).rising(i) ** 2) / (bv.rising(i) * fac_a(i))
            for i in range(kv)
        ]
        c12 = [
            sum((c1[i] * c2[mm - i] for i in range(mm + 1)), arb(0))
            for mm in range(kv)
        ]
        coeff = sum((c12[i] * c3[kv - 1 - i] for i in range(kv)), arb(0))
        return (hv.gamma() ** 2 / (arb(2) * hv - arb(1)).gamma()) * coeff

    def l_cv_arb(kv: int, bv: arb) -> arb:
        return (
            arb(2 * kv - 1).gamma() ** 4
            / (arb(4 * kv - 3).gamma() * arb(kv).gamma() ** 4)
            * bv.gamma()
            * (bv + arb(2 * kv - 2)).gamma()
            / (bv + arb(kv - 1)).gamma() ** 2
        )

    def r_n_arb(kv: int, bv: arb, nv: int) -> arb:
        hv = bv + arb(nv)
        cb = bv.gamma() * (arb(2 * kv) - bv).gamma() / arb(kv).gamma() ** 2
        tot = arb(0)
        for jj in range(nv + 1):
            mm = nv - jj
            sgn = arb(1) if (nv % 2 == 0) else arb(-1)
            t1v = (
                (bv - arb(kv)).rising(jj)
                * arb(1 - kv).rising(jj)
                / ((arb(1 - 2 * kv) + bv).rising(jj) * fac_a(jj))
            )
            t2v = (
                (arb(1) - hv).rising(mm) ** 2
                / ((arb(2) - arb(2) * hv).rising(mm) * fac_a(mm))
            )
            tot += sgn * t1v * t2v
        return cb * tot

    def at_d2(kv: int, bv: arb) -> arb:
        return (
            arb.pi()
            / arb(8)
            * (bv + arb(kv - 1)).gamma() ** 2
            * arb(kv).gamma() ** 4
            * (bv - arb(kv)).gamma() ** 2
            / (bv.gamma() ** 4 * arb(2 * kv).gamma() ** 2)
        )

    for kv, bv in [(2, aq(7, 3)), (3, aq(10, 3)), (4, aq(13, 3)), (6, aq(19, 3))]:
        req_close_arb(
            l_arb(kv, bv, arb(2 * kv - 1)),
            l_cv_arb(kv, bv),
            45,
            f"T5: Chu-Vandermonde k={kv}",
        )

    # DFMMR vs A_t * r_n * L for k = 3, b = 10/3, n = 0..3, l = 0..2
    kv, bv = 3, aq(10, 3)
    al = [arb(0)] * kv
    al[kv - 1] = arb(1) / (arb(4) * (bv - arb(1)) * arb(2 * kv - 1))
    for jj in range(kv - 1, 0, -1):
        al[jj - 1] = (
            al[jj]
            * arb(jj)
            * (arb(2) * bv - arb(2) + arb(2 * jj))
            / (arb(2) * arb(kv + jj - 1) * (bv - arb(kv) + arb(jj - 1)))
        )
    def alpha_closed(kv_: int, bv_: arb, dv_: int, jv_: int) -> arb:
        hd_ = aq(dv_, 2)
        return (
            arb(kv_).gamma()
            * (bv_ + arb(kv_) - hd_).gamma()
            * arb(kv_ + jv_).gamma()
            * (bv_ - arb(kv_) + arb(jv_)).gamma()
            / (
                arb(4)
                * arb(jv_ + 1).gamma()
                * (bv_ - hd_ + arb(1 + jv_)).gamma()
                * arb(2 * kv_).gamma()
                * bv_.gamma()
            )
        )

    for jj in range(kv):
        req_close_arb(al[jj], alpha_closed(kv, bv, 2, jj), 50, f"T5: alpha_{jj} matches Eq. (6.2)")
    # Also verify closed-form Eq. (6.2) against recursion in d = 3, 4, 5 (k = 4, b = 13/3)
    for dv_ in [3, 4, 5]:
        k4, b4 = 4, aq(13, 3)
        req_close_arb(
            alpha_closed(k4, b4, dv_, k4 - 1),
            arb(1) / (arb(4) * arb(2 * k4 - 1) * (b4 - arb(1))),
            50,
            f"T5: Eq. (6.2) j=k-1 d={dv_}",
        )
        for jj in range(1, k4):
            ratio_exp = (
                arb(jj)
                * (arb(2) * b4 - arb(dv_) + arb(2 * jj))
                / (arb(2) * arb(k4 + jj - 1) * (b4 - arb(k4) + arb(jj - 1)))
            )
            req_close_arb(
                alpha_closed(k4, b4, dv_, jj - 1) / alpha_closed(k4, b4, dv_, jj),
                ratio_exp,
                50,
                f"T5: Eq. (6.2) ratio j={jj} d={dv_}",
            )
    nmax = 5
    mat = [[arb(0)] * (nmax + 1) for _ in range(nmax + 1)]
    for mm in range(nmax + 1):
        for rr in range(2 * nmax + 1):
            cmr = arb(0)
            sgn_m = arb(1) if mm % 2 == 0 else arb(-1)
            res_s = sgn_m / fac_a(mm) * (arb(2 * kv) - bv - arb(mm)).gamma()
            for jj in range(kv):
                d1, d2, d3, d4 = arb(kv + jj), arb(2 * kv), bv, bv - arb(kv - jj)
                sig = arb(kv + jj) + bv
                pref = (
                    arb.pi()
                    * (sig - arb(1)).gamma()
                    / (arb(2) * d1.gamma() * d2.gamma() * d3.gamma() * d4.gamma())
                )
                barnes = (
                    (bv + arb(mm + rr)).gamma() ** 2
                    * (bv + arb(mm + jj - kv)).gamma() ** 2
                    / ((arb(2) * bv + arb(2 * mm + jj - kv + rr)).gamma() * fac_a(rr))
                )
                cmr += al[jj] * pref * res_s * barnes
            for ii in range(rr + 1):
                for ss in range(rr - ii + 1):
                    jj = rr - ii - ss
                    pp, qq = mm + ii + ss, mm + jj + ss
                    if pp <= nmax and qq <= nmax:
                        sgn_s = arb(1) if ss % 2 == 0 else arb(-1)
                        mat[pp][qq] += (
                            cmr
                            * sgn_s
                            * fac_a(rr)
                            / (fac_a(ii) * fac_a(jj) * fac_a(ss))
                        )

    def proj(nv: int, pv: int) -> arb:
        hv = bv + arb(nv)
        dd = nv - pv
        return (arb(1) - hv).rising(dd) ** 2 / ((arb(2) - arb(2) * hv).rising(dd) * fac_a(dd))

    atv = at_d2(kv, bv)
    for nv in range(4):
        for lv in range(3):
            np_ = nv + lv
            val = sum(
                (
                    proj(nv, pp) * proj(np_, qq) * mat[pp][qq]
                    for pp in range(nv + 1)
                    for qq in range(np_ + 1)
                ),
                arb(0),
            )
            pred = atv * r_n_arb(kv, bv, nv) * l_arb(kv, bv, bv + arb(np_))
            req_close_arb(val / pred, arb(1), 40, f"T5: DFMMR n={nv} l={lv}")

    # Certified check of Eq. (6.12): r_n = L + I_1 + I_2 at k = 3, b = 10/3, n = 3
    # (h = 19/3 = 2k + 1/3, super-threshold, with subtraction cutoff eps = 1/2).
    old_prec = ctx.prec
    ctx.prec = 160
    hv_a = aq(19, 3)
    bv_a = aq(10, 3)
    hv_c = acb(hv_a)
    bv_c = acb(bv_a)
    ch_c = (
        hv_c.gamma() ** 2
        * (acb(1) - acb(2) * hv_c).gamma()
        / ((acb(2) * hv_c - acb(1)).gamma() * (acb(1) - hv_c).gamma() ** 2)
    )
    # Check 2F1(1/3, -2; -5/3; u) = 1 + (2/5) u + (2/5) u^2
    require(
        Fraction(1, 3) * (-2) / Fraction(-5, 3) == Fraction(2, 5),
        "T5: 2F1 poly u^1 coeff",
    )
    require(
        Fraction(1, 3) * Fraction(4, 3) * (-2) * (-1)
        / (Fraction(-5, 3) * Fraction(-2, 3) * 2)
        == Fraction(2, 5),
        "T5: 2F1 poly u^2 coeff",
    )

    def i1_left(sv: acb, analytic: bool) -> acb:
        # u = exp(-s), s in [log 2, 60]; u^{-4/3} du = e^{s/3} ds
        if analytic and ((sv.real > aq(1, 10)) and (abs(sv.imag) < arb(2))) is False:
            return acb("nan")
        uv = (-sv).exp()
        fa = uv.hypgeom_2f1(acb(3), acb(4) - bv_c, acb(7) - bv_c)
        f0 = uv.hypgeom_2f1(acb(1) - hv_c, acb(1) - hv_c, acb(2) - acb(2) * hv_c)
        f1 = uv.hypgeom_2f1(hv_c, hv_c, acb(2) * hv_c)
        return (
            (f0 * fa - acb(1)) * (sv * cq(1, 3)).exp()
            + ch_c * (-sv * cq(34, 3)).exp() * f1 * fa
        )

    def i1_right(sv: acb, analytic: bool) -> acb:
        # u = 1 - exp(-s), s in [log 2, 50]; |Im(s)| < 2 < pi keeps u off [1, inf) and (-inf, 0]
        if analytic and ((sv.real > aq(1, 10)) and (abs(sv.imag) < arb(2))) is False:
            return acb("nan")
        em = (-sv).exp()
        uv = acb(1) - em
        gh = (
            hv_c.gamma() ** 2
            / (acb(2) * hv_c - acb(1)).gamma()
            * (uv ** hv_c)
            * em.hypgeom_2f1(hv_c, hv_c, acb(1))
        )
        fa = uv.hypgeom_2f1(acb(3), acb(4) - bv_c, acb(7) - bv_c, abc=True)
        return gh * (uv ** 4) * fa * em

    def i2_left(tv: acb, analytic: bool) -> acb:
        # u = t^3 on [0, 2^{-1/3}]; u^{23/3} * 3 t^2 dt = 3 t^{25} dt
        uv = tv * tv * tv
        if analytic and (abs(uv) < aq(9, 10)) is False:
            return acb("nan")
        poly = acb(1) + cq(2, 5) * uv + cq(2, 5) * uv * uv
        return acb(3) * (tv ** 25) * uv.hypgeom_2f1(hv_c, hv_c, acb(2) * hv_c) * poly

    # I_2 on [1/2, 1] via the exact logarithmic connection series in w = 1 - u in [0, 1/2]:
    # 2F1(h, h; 2h; 1-w) = (G(2h)/G(h)^2) sum_{m>=0} ((h)_m/m!)^2 [2(psi(m+1)-psi(h+m)) - log w] w^m
    m_cut, r_cut = 180, 120
    psi_diff = arb(1).digamma() - hv_a.digamma()
    am_s = [arb(1)]
    bm_s = [arb(2) * psi_diff]
    rf_s = arb(1)
    for mm in range(1, m_cut):
        rf_s = rf_s * (hv_a + arb(mm - 1)) / arb(mm)
        psi_diff = psi_diff + arb(1) / arb(mm) - arb(1) / (hv_a + arb(mm - 1))
        am_s.append(rf_s * rf_s)
        bm_s.append(arb(2) * psi_diff)
    pref_h = (arb(2) * hv_a).gamma() / (hv_a.gamma() ** 2)
    alpha_w = aq(23, 3)
    bc_s = [arb(1)]
    for rr in range(1, r_cut):
        bc_s.append(bc_s[-1] * (-(alpha_w - arb(rr - 1))) / arb(rr))
    # 1 + (2/5)(1-w) + (2/5)(1-w)^2 = 9/5 - (6/5) w + (2/5) w^2
    gr_s = [arb(0)] * (r_cut + 2)
    for rr in range(r_cut):
        gr_s[rr] += aq(9, 5) * bc_s[rr]
        gr_s[rr + 1] -= aq(6, 5) * bc_s[rr]
        gr_s[rr + 2] += aq(2, 5) * bc_s[rr]
    ln2_a = arb(2).log()
    j0_s: list[arb] = []
    j1_s: list[arb] = []
    pw_s = aq(1, 2)
    for kk in range(m_cut + r_cut + 2):
        kp1 = arb(kk + 1)
        j0_s.append(pw_s / kp1)
        j1_s.append(pw_s * (ln2_a / kp1 + arb(1) / (kp1 * kp1)))
        pw_s = pw_s / arb(2)
    i2_r_val = arb(0)
    i2_m_abs = arb(0)
    for mm in range(m_cut):
        av_m, bv_m = am_s[mm], bm_s[mm]
        i2_m_abs += av_m * (abs(bv_m) * j0_s[mm] + j1_s[mm])
        acc = arb(0)
        for rr in range(r_cut + 2):
            acc += gr_s[rr] * (bv_m * j0_s[mm + rr] + j1_s[mm + rr])
        i2_r_val += av_m * acc
    i2_r_val *= pref_h
    # Certified truncation tails for I_2 on [1/2, 1]
    req_lt(abs(bm_s[0]), arb(10), "T5: |b_0| < 10")
    i2_m_tail = arb(2) * pref_h * arb(11) * am_s[-1] * (aq(1, 2) ** (m_cut - 1)) * aq(3, 2)
    i2_r_tail = arb(4) * abs(bc_s[-1]) * (aq(1, 2) ** r_cut) * pref_h * i2_m_abs
    req_lt(i2_m_tail + i2_r_tail, aq(1, 10**25), "T5: I_2 series tail < 10^-25")

    t_half = acb(aq(1, 2) ** aq(1, 3))
    ln2 = acb(ln2_a)
    ci1_v = -bv_a.gamma() / (aq(1, 3).gamma() ** 2 * aq(11, 3).gamma())
    ci2_v = -(
        (arb.pi() * hv_a).sin() ** 2
        / arb.pi() ** 2
        * hv_a.gamma() ** 4
        / (aq(35, 3).gamma() * aq(38, 3).gamma())
        * bv_a.gamma()
        * aq(8, 3).gamma()
        / arb(3).gamma() ** 2
    )
    tol_int = arb(1) / arb(fmpz(2) ** 55)
    eps_term = (aq(1, 2) ** aq(-1, 3)) / aq(-1, 3)
    i1_l_c = acb.integral(i1_left, ln2, acb(60), rel_tol=tol_int, abs_tol=tol_int)
    i1_r_c = acb.integral(i1_right, ln2, acb(50), rel_tol=tol_int, abs_tol=tol_int)
    i2_l_c = acb.integral(i2_left, acb(0), t_half, rel_tol=tol_int, abs_tol=tol_int)
    for z_int, lbl in [(i1_l_c, "i1_left"), (i1_r_c, "i1_right"), (i2_l_c, "i2_left")]:
        require(z_int.imag.is_finite() and z_int.imag.contains(arb(0)), f"T5: {lbl}.imag contains 0")
        req_close_arb(z_int.imag, arb(0), 13, f"T5: {lbl}.imag small")
    i1_num = ci1_v * (eps_term + i1_l_c.real + i1_r_c.real)
    i2_num = ci2_v * (i2_l_c.real + i2_r_val)
    # Certified endpoint tails for I_1 on [0, e^{-60}] and [1 - e^{-50}, 1] (k=3, h=19/3, b=10/3):
    # - On (0, e^{-60}]: |f_0 - 1| <= 24*k^2*u = 216*u, 0 < c_m <= 3/m (since c_m/c_{m-1} < (m+2)/(m+3))
    #   gives |f_A - 1| <= 6*u, |f_0*f_A - 1| <= 300*u, and |c_h|*k_{2h}(u)*u^4*f_A(u) <= 10*u^{-1/3};
    #   int_0^{e^{-60}} 310*u^{-1/3} du = 310*(3/2)*e^{-40} = 465*e^{-40}.
    # - On [1 - e^{-50}, 1) (u = 1 - e^{-s}, s >= 50): g_h(u)*u^4 <= (2h-1)*u^{-4/3} <= (35/3)*2
    #   by (6.13), 0 < f_A(u) <= 1 + 3*s, and int_{50}^inf (1 + 3*s)*e^{-s} ds = (1 + 150 + 3)*e^{-50} = 154*e^{-50}.
    req_lt(abs(ch_c) * (arb(4) ** hv_a) * arb(2), arb(10), "T5: |c_h|*4^h*2 < 10")
    i1_tail_0 = abs(ci1_v) * arb(465) * (-arb(40)).exp()
    i1_tail_1 = abs(ci1_v) * aq(35, 3) * arb(2) * arb(154) * (-arb(50)).exp()
    tot_tail = i1_tail_0 + i1_tail_1 + abs(ci2_v) * (i2_m_tail + i2_r_tail)
    req_lt(tot_tail, aq(1, 10**14), "T5: total contour tail < 10^-14")
    rn_3 = r_n_arb(3, bv_a, 3)
    l_3 = l_arb(3, bv_a, hv_a)
    rhs_3 = l_3 + i1_num + i2_num + (-tot_tail).union(tot_tail)
    require((rn_3 - rhs_3).is_finite() and (rn_3 - rhs_3).contains(arb(0)), "T5: r_n in L+I_1+I_2 ball")
    req_close_arb(rn_3, rhs_3, 13, "T5: r_n = L + I_1 + I_2 (k=3, n=3)")

    # Explicit large-k check at k = 100, M = 4 (b = 104 + 1/3, x ~ 0.5217), n = 96 (h = 200 + 1/3)
    # Here tau = 2h = 400 + 2/3 > 2*Delta_1 = 400.
    ctx.prec = 700
    k100, m100 = 100, 4
    b100 = arb(k100 + m100) + aq(1, 3)
    n100 = k100 - m100
    h100 = b100 + arb(n100)
    rn100 = r_n_arb(k100, b100, n100)
    l100 = l_arb(k100, b100, h100)
    # Verify r_n / L is very close to 1 (and strictly > 1/2)
    req_lt(abs(rn100 / l100 - arb(1)), aq(1, 10000), "T5: k=100 |r_n/L - 1| < 1e-4")
    # Compute normalized (lambda_{11[22]} / g^2)^2 at R = Delta_1 = 200 (m = 1) for l = 0 and l = 2
    def c1d_arb(bv_: arb, nv_: int) -> arb:
        return (
            bv_.rising(nv_) ** 2
            / (fac_a(nv_) * (arb(2) * bv_ + arb(nv_ - 1)).rising(nv_))
        )

    c_norm = arb(1) / (arb(2) * arb.pi())
    r_ads = arb(2 * k100)
    at100 = at_d2(k100, b100)
    expected_k100 = {
        0: ("0.1312353059", "0.1312353060"),
        2: ("0.1313584142", "0.1313584143"),
    }
    for lv in [0, 2]:
        a1122 = (
            arb(2)
            * (r_ads ** 3)
            * (c_norm ** 2)
            * at100
            * rn100
            * l_arb(k100, b100, h100 + arb(lv))
        )
        agff = arb(2) * c1d_arb(b100, n100) * c1d_arb(b100, n100 + lv)
        norm_fac = arb(1) if lv == 0 else arb(2)
        lam2 = norm_fac * (a1122 ** 2) / agff
        rate = lam2.log() / arb(2 * k100)
        req_pos(rate, f"T5: k=100 l={lv} log(lam^2)/Delta_1 > 0")
        lo_s, hi_s = expected_k100[lv]
        req_in_dec(rate, lo_s, hi_s, f"T5: pinned k=100 l={lv} rate")
        lo_r, hi_r = arb_to_bracket(rate, 10)
        b_str = fmt_bracket(lo_r, hi_r, 10)
        require(b_str == f"[{lo_s}, {hi_s}]", f"T5: exact printed k=100 l={lv} rate")
        print(f"  k=100 (Delta_1=200, b=313/3, tau=1202/3, l={lv}): log(lam^2/g^4)/Delta_1 in {b_str}")
    ctx.prec = old_prec

    # 6. GFF composite :chi^2: identities (4 - 27 r (1-r)^2 = (4-3r)(3r-1)^2)
    r = sp.Symbol("r")
    req_zero_sym(
        4 - 27 * r * (1 - r) ** 2 - (4 - 3 * r) * (3 * r - 1) ** 2,
        "T5: 4 - 27 r (1-r)^2",
    )
    # Check d = 2 exact GFF [chi chi]_{k+1, 0} at Delta_phi = 201 (b = 201/2, n = 101)
    b_gff = aq(201, 2)
    c_gff = c1d_arb(b_gff, 101)
    rate_gff = (arb(8) * c_gff * c_gff).log() / arb(201)
    req_pos(rate_gff, "T5: GFF :chi^2: rate > 0")
    req_in_dec(rate_gff, "0.4974265652", "0.4974265653", "T5: pinned GFF :chi^2: rate")
    lo_g, hi_g = arb_to_bracket(rate_gff, 10)
    b_gff_str = fmt_bracket(lo_g, hi_g, 10)
    require(b_gff_str == "[0.4974265652, 0.4974265653]", "T5: exact printed GFF :chi^2: rate")
    print(f"  GFF :chi^2: d=2 (Delta_phi=201, n=101, N=1): log(a^2)/Delta_phi in {b_gff_str}")
    print("PASS Theorem 5: DFMMR, s* saddle, d=2 OPE factorization (12 pairs), contour, k=100, GFF")


def main() -> None:
    ctx.prec = 256
    print(
        f"PC-3370 verification | Python {sys.version.split()[0]} "
        f"| python-flint {flint.__version__} | sympy {sp.__version__}"
    )
    check_theorem_1()
    check_theorems_2_and_3()
    check_theorem_4()
    check_theorem_5()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} require() checks)")


if __name__ == "__main__":
    main()
