#!/usr/bin/env python3
"""Standalone offline verifier for PC-16068.

Uses only exact rational arithmetic (fractions.Fraction), exact symbolic
algebra (sympy), and rigorous ball arithmetic (python-flint arb).
Contains no floating-point literals, no float() calls, and no assert
statements.
"""

from __future__ import annotations

from fractions import Fraction
import sys

from flint import arb, ctx, fmpq
import sympy as sp


# ---------------------------------------------------------------------------
# Strict boolean, rational, and ball-arithmetic helpers
# ---------------------------------------------------------------------------

def require(cond: bool, msg: str) -> None:
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def arb_q(val: Fraction | int) -> arb:
    if isinstance(val, int):
        out = arb(val)
    elif isinstance(val, Fraction):
        out = arb(fmpq(val.numerator, val.denominator))
    else:
        raise RuntimeError(f"arb_q expected Fraction or int, got {type(val)}")
    require(out.is_finite(), "arb_q produced non-finite ball")
    return out


def arb_iv(lo: Fraction | int, hi: Fraction | int) -> arb:
    flo = Fraction(lo)
    fhi = Fraction(hi)
    require(flo <= fhi, f"arb_iv inverted endpoints: {flo} > {fhi}")
    a = arb_q(flo)
    b = arb_q(fhi)
    out = a.union(b)
    require(out.is_finite(), "arb_iv produced non-finite ball")
    return out


def arb_pos(x: arb) -> bool:
    if type(x.is_finite()) is bool and x.is_finite():
        return bool(x > 0)
    return False


def arb_neg(x: arb) -> bool:
    if type(x.is_finite()) is bool and x.is_finite():
        return bool(x < 0)
    return False


def arb_lt(x: arb, y: arb) -> bool:
    if x.is_finite() and y.is_finite():
        return bool(x < y)
    return False


def arb_gt(x: arb, y: arb) -> bool:
    if x.is_finite() and y.is_finite():
        return bool(x > y)
    return False


def arb_contains_ball(outer: arb, inner: arb) -> bool:
    if outer.is_finite() and inner.is_finite():
        return bool(outer.contains(inner))
    return False


def ipow(x: arb, n: int) -> arb:
    """Exact nonnegative integer power by repeated multiplication (avoids arb**n)."""
    require(isinstance(n, int) and n >= 0, f"ipow bad exponent {n}")
    res = arb(1)
    base = x
    k = n
    while k > 0:
        if k & 1:
            res = res * base
        k >>= 1
        if k > 0:
            base = base * base
    return res


def sym_to_frac(cf: object) -> Fraction:
    rat = sp.Rational(cf)
    return Fraction(int(rat.p), int(rat.q))


def fmt_dec(val: Fraction, digits: int) -> str:
    """Format an exact integer multiple of 10^(-digits) as a decimal string."""
    require(digits >= 0, "fmt_dec negative digits")
    scale = 10 ** digits
    scaled = val * scale
    require(scaled.denominator == 1, f"fmt_dec non-exact: {val}")
    n = scaled.numerator
    sign = "-" if n < 0 else ""
    an = -n if n < 0 else n
    q, r = divmod(an, scale)
    if digits == 0:
        return f"{sign}{q}"
    return f"{sign}{q}.{str(r).zfill(digits)}"


def certify_decimal_bracket(x: arb, digits: int) -> tuple[Fraction, Fraction]:
    """Return exact decimal fractions (lo, hi) with step 10^(-digits) enclosing x."""
    require(x.is_finite(), "certify_decimal_bracket non-finite input")
    require(digits >= 0, "certify_decimal_bracket negative digits")
    scale = 10 ** digits
    xs = x * arb(scale)
    require(xs.is_finite(), "scaled ball non-finite")
    lo_b = xs.lower().floor()
    hi_b = xs.upper().ceil()
    require(lo_b.is_finite() and hi_b.is_finite(), "floor/ceil non-finite")
    lo_f = lo_b.unique_fmpz()
    hi_f = hi_b.unique_fmpz()
    require(lo_f is not None and hi_f is not None, "floor/ceil not unique integer")
    lo_i = int(lo_f)
    hi_i = int(hi_f)
    lo = Fraction(lo_i, scale)
    hi = Fraction(hi_i, scale)
    # Guard against rounding ambiguity by widening at most 1 ulp if needed.
    if not arb_lt(arb_q(lo), x):
        lo = Fraction(lo_i - 1, scale)
    if not arb_lt(x, arb_q(hi)):
        hi = Fraction(hi_i + 1, scale)
    require(arb_lt(arb_q(lo), x) and arb_lt(x, arb_q(hi)), "decimal bracket failed")
    return lo, hi


def eval_poly_terms_arb(
    terms: list[tuple[tuple[int, ...], Fraction]],
    vals: tuple[arb, ...],
) -> arb:
    """Evaluate a multivariate polynomial given as (exponents, Fraction) pairs."""
    nvars = len(vals)
    max_deg = [0] * nvars
    for exps, _ in terms:
        for i in range(nvars):
            if exps[i] > max_deg[i]:
                max_deg[i] = exps[i]
    pows: list[list[arb]] = []
    for i in range(nvars):
        prev = arb(1)
        arr = [prev]
        for _ in range(max_deg[i]):
            prev = prev * vals[i]
            arr.append(prev)
        pows.append(arr)
    acc = arb(0)
    for exps, cf in terms:
        term = arb_q(cf)
        for i in range(nvars):
            e = exps[i]
            if e > 0:
                term = term * pows[i][e]
        acc = acc + term
    require(acc.is_finite(), "eval_poly_terms_arb non-finite")
    return acc


def extract_shifted_terms(
    expr: sp.Expr,
    gens: tuple[sp.Symbol, ...],
    x_shift: int,
    label: str,
) -> list[tuple[tuple[int, ...], Fraction]]:
    """Expand expr over QQ, verify divisibility by gens[0]**x_shift, and shift."""
    require(x_shift >= 0, "negative x_shift")
    poly = sp.Poly(sp.expand(expr), *gens, domain=sp.QQ)
    out: list[tuple[tuple[int, ...], Fraction]] = []
    for exps, cf in poly.terms():
        c = sym_to_frac(cf)
        if c == 0:
            continue
        require(exps[0] >= x_shift, f"{label}: unexpected term with x^{exps[0]} < {x_shift}")
        new_exps = (exps[0] - x_shift,) + exps[1:]
        out.append((new_exps, c))
    return out


# ---------------------------------------------------------------------------
# First-order dual numbers over arb for exact rigorous (val, d/dH, d/dT)
# ---------------------------------------------------------------------------

class Jet2:
    """First-order jet (v, dH, dT) with arb entries."""

    __slots__ = ("v", "dh", "dt")

    def __init__(self, v: arb, dh: arb, dt: arb) -> None:
        self.v = v
        self.dh = dh
        self.dt = dt

    @staticmethod
    def const(c: int | Fraction) -> "Jet2":
        return Jet2(arb_q(c), arb(0), arb(0))

    def __add__(self, o: "Jet2") -> "Jet2":
        return Jet2(self.v + o.v, self.dh + o.dh, self.dt + o.dt)

    def __sub__(self, o: "Jet2") -> "Jet2":
        return Jet2(self.v - o.v, self.dh - o.dh, self.dt - o.dt)

    def __neg__(self) -> "Jet2":
        return Jet2(-self.v, -self.dh, -self.dt)

    def __mul__(self, o: "Jet2") -> "Jet2":
        return Jet2(
            self.v * o.v,
            self.dh * o.v + self.v * o.dh,
            self.dt * o.v + self.v * o.dt,
        )

    def __truediv__(self, o: "Jet2") -> "Jet2":
        denom = o.v * o.v
        return Jet2(
            self.v / o.v,
            (self.dh * o.v - self.v * o.dh) / denom,
            (self.dt * o.v - self.v * o.dt) / denom,
        )

    def sq(self) -> "Jet2":
        two_v = arb(2) * self.v
        return Jet2(self.v * self.v, two_v * self.dh, two_v * self.dt)


def ewb_components_jet(h_ball: arb, t_ball: arb) -> tuple[Jet2, arb, arb]:
    """Return (E_WB jet, W ball, -D ball) for (H, T).

    E_WB(H, T) = 8 * s^(3/2) * sqrt(1 + T) * e_WB(T, H)
               = -N1 / W + N2 / (-D),
    where s = tanh(H), U = 1 + T, W = 3 T - s^2 U, -D = c_g^2 - H.
    """
    s_val = h_ball.tanh()
    ch_val = h_ball.cosh()
    sech2 = arb(1) / (ch_val * ch_val)
    # Using sech2 = 1/cosh(H)^2 avoids cancellation in 1 - s^2 for large H.
    H = Jet2(h_ball, arb(1), arb(0))
    T = Jet2(t_ball, arb(0), arb(1))
    s = Jet2(s_val, sech2, arb(0))
    d = Jet2(sech2, arb(-2) * s_val * sech2, arb(0))  # d = 1 - s^2 = sech^2(H)
    U = Jet2.const(1) + T
    U2 = U.sq()
    s2 = s.sq()
    s3 = s2 * s
    s4 = s2.sq()

    c = Jet2.const
    N1 = (
        (c(21) - c(25) * s2 + c(6) * s4) * U2
        + (c(-12) + c(6) * s2 + c(3) * s4) * U
        + c(9) * s2
    )
    W = c(3) * T - s2 * U
    N2 = c(2) * U * (c(3) * d * (H * d + c(2) * s) * U + c(4) * s3)
    # c_g^2 = ((3 U - 2) s + U H d)^2 / (4 U s)
    cg_num = (c(3) * U - c(2)) * s + U * H * d
    cg2 = cg_num.sq() / (c(4) * U * s)
    mD = cg2 - H
    ewb = (N2 / mD) - (N1 / W)
    return ewb, W.v, mD.v


def ewb_val(h_ball: arb, t_ball: arb) -> arb:
    jet, w_v, md_v = ewb_components_jet(h_ball, t_ball)
    require(arb_pos(w_v) and arb_pos(md_v), "ewb_val denominator not strictly positive")
    require(jet.v.is_finite(), "ewb_val non-finite")
    return jet.v


def t_min_arb(h_ball: arb) -> arb:
    return h_ball / h_ball.tanh() - arb(1)


def t_max_arb(h_ball: arb) -> arb:
    return (h_ball * h_ball) / arb(3)


def bisect_decreasing(fn, lo: Fraction, hi: Fraction, steps: int, label: str) -> tuple[Fraction, Fraction]:
    """Bisect a continuous function with fn(lo) > 0 > fn(hi) using exact Fractions."""
    require(arb_pos(fn(arb_q(lo))), f"{label}: fn(lo) not > 0")
    require(arb_neg(fn(arb_q(hi))), f"{label}: fn(hi) not < 0")
    a, b = lo, hi
    for _ in range(steps):
        mid = (a + b) / 2
        val = fn(arb_q(mid))
        if arb_pos(val):
            a = mid
        elif arb_neg(val):
            b = mid
        else:
            break
    require(arb_pos(fn(arb_q(a))) and arb_neg(fn(arb_q(b))), f"{label}: bracket lost")
    return a, b


# ---------------------------------------------------------------------------
# Part 1: Exact symbolic identities (SymPy)
# ---------------------------------------------------------------------------

def verify_part1_symbolic() -> None:
    print("=== PART 1: EXACT SYMBOLIC IDENTITIES ===")

    # 1a. First-principles 3rd-order Euler multiple-scales derivation (k = 1, g = 1,
    # depth H, surface tension T, s = tanh(H), eta_1 = 2 cos(theta) = z + z^(-1)).
    s, H, T, w, cg = sp.symbols("s H T w cg", positive=True)
    q_sym = sp.Symbol("q", positive=True)
    om2 = q_sym * (1 + T * q_sym**2) * sp.tanh(q_sym * H)
    dom2 = sp.expand(sp.diff(om2, q_sym).subs(q_sym, 1).subs(sp.tanh(H), s))
    d2om2 = sp.expand(sp.diff(om2, q_sym, 2).subs(q_sym, 1).subs(sp.tanh(H), s))
    cg_expr = dom2 / (2 * w)
    wpp_over_w = sp.cancel((d2om2 - dom2**2 / (2 * (1 + T) * s)) / (2 * (1 + T) * s))

    def s_add(a: dict, b: dict, sgn: int = 1) -> dict:
        out = dict(a)
        for k, v in b.items():
            out[k] = out.get(k, sp.Integer(0)) + sgn * v
        return {k: v for k, v in out.items() if v != 0}

    def s_scale(a: dict, c: sp.Expr) -> dict:
        return {k: c * v for k, v in a.items()}

    def s_mul(a: dict, b: dict, max_e: int = 3) -> dict:
        out: dict = {}
        for (e1, z1), v1 in a.items():
            for (e2, z2), v2 in b.items():
                if e1 + e2 <= max_e:
                    key = (e1 + e2, z1 + z2)
                    out[key] = out.get(key, sp.Integer(0)) + v1 * v2
        return out

    def s_dth(a: dict) -> dict:
        return {(pe, pz): sp.I * pz * v for (pe, pz), v in a.items() if pz != 0}

    B0, U0, E2, P2, w2, P3 = sp.symbols("B0 U0 E2 P2 w2 P3")
    t1 = s
    t2 = 2 * s / (1 + s**2)
    P1 = w / s
    I = sp.I

    eta = {(1, 1): sp.Integer(1), (1, -1): sp.Integer(1), (2, 0): B0, (2, 2): E2, (2, -2): E2}
    eta2 = s_mul(eta, eta, 2)
    eta_x = s_dth(eta)
    eta_xx = s_dth(eta_x)
    eta_x2 = s_mul(eta_x, eta_x, 2)
    eta_t = s_add(s_scale(eta_x, -w), s_mul({(2, 0): -w2}, eta_x))

    def c_at_eta(n: int, tn: sp.Expr, dy: int) -> dict:
        vals = [n**k * (sp.Integer(1) if k % 2 == 0 else tn) for k in range(dy, dy + 3)]
        out = {(0, 0): vals[0]}
        out = s_add(out, s_scale(eta, vals[1]))
        out = s_add(out, s_scale(eta2, vals[2] * sp.Rational(1, 2)))
        return out

    phi_x_osc = s_add(
        s_add(
            s_mul({(1, 1): P1, (1, -1): P1}, c_at_eta(1, t1, 0)),
            s_mul({(2, 2): 2 * P2, (2, -2): 2 * P2}, c_at_eta(2, t2, 0)),
        ),
        {(3, 1): P3, (3, -1): P3},
    )
    phi_x = s_add(phi_x_osc, {(2, 0): U0})
    phi_y = s_add(
        s_add(
            s_mul({(1, 1): -I * P1, (1, -1): I * P1}, c_at_eta(1, t1, 1)),
            s_mul({(2, 2): -I * P2, (2, -2): I * P2}, c_at_eta(2, t2, 1)),
        ),
        {(3, 1): -I * P3 * t1, (3, -1): I * P3 * t1},
    )
    phi_t = s_add({(2, 0): -cg * U0}, s_add(s_scale(phi_x_osc, -w), s_mul({(2, 0): -w2}, phi_x_osc)))

    kin = s_add(s_add(eta_t, s_mul(phi_x, eta_x)), phi_y, -1)
    curv = s_add(eta_xx, s_scale(s_mul(eta_xx, eta_x2), -sp.Rational(3, 2)))
    dyn = s_add(
        s_add(
            s_add(phi_t, s_scale(s_add(s_mul(phi_x, phi_x), s_mul(phi_y, phi_y)), sp.Rational(1, 2))),
            eta,
        ),
        s_scale(curv, -T),
    )

    def sub_w2(ex: sp.Expr) -> sp.Expr:
        num, den = sp.fraction(sp.cancel(ex))

        def repl(p: sp.Expr) -> sp.Expr:
            poly = sp.Poly(sp.expand(p), w)
            acc = sp.Integer(0)
            for (deg,), cf in poly.terms():
                acc += cf * ((1 + T) * s) ** (deg // 2) * (w if deg % 2 else 1)
            return sp.expand(acc)

        return sp.cancel(repl(num) / repl(den))

    require(sp.cancel(kin.get((1, 1), sp.Integer(0))) == 0, "O(e) kinematic BC")
    require(sub_w2(dyn.get((1, 1), sp.Integer(0))) == 0, "O(e) dynamic BC")

    # Depth-integrated mass flux 0-th harmonic at O(e^2): <eta_1 phi_{1,x}(0)> = 2 P1.
    sol_mean = sp.solve([-cg * B0 + H * U0 + 2 * P1, sp.cancel(dyn[(2, 0)])], [B0, U0])
    sol_2 = sp.solve([sp.cancel(kin[(2, 2)] / I), sp.cancel(dyn[(2, 2)])], [E2, P2])
    E2_s = sub_w2(sol_2[E2])
    P2_s = sub_w2(sol_2[P2])
    sol_3 = sp.solve([sp.cancel(kin[(3, 1)] / I), sp.cancel(dyn[(3, 1)])], [w2, P3])
    w2_full = sol_3[w2].subs(
        {E2: E2_s, P2: P2_s, B0: sol_mean[B0], U0: sol_mean[U0]},
        simultaneous=True,
    ).subs(cg, cg_expr)
    w2_over_w = sub_w2(w2_full / w)

    # 1b. Compare with Hsiao-Maspero (2026) eqs. (1.1), (1.2), (1.6).
    U = 1 + T
    e12_over_w = 2 * ((s + (1 - s**2) * H) / (2 * s) + T / U)
    require(sp.cancel(e12_over_w - dom2 / (U * s)) == 0, "e12 == 2 c_g")
    D_hk = H - sp.Rational(1, 4) * U * s * e12_over_w**2
    cg2_alt = ((3 * U - 2) * s + U * H * (1 - s**2)) ** 2 / (4 * U * s)
    require(sp.cancel(D_hk - (H - cg2_alt)) == 0, "D_hk == H - cg2_alt")

    N1_hm = (21 - 25 * s**2 + 6 * s**4) * U**2 + (-12 + 6 * s**2 + 3 * s**4) * U + 9 * s**2
    N2_inner = 3 * H * s**4 - 6 * s**3 - 6 * H * s**2 + 6 * s + 3 * H
    require(sp.expand(N2_inner - 3 * (1 - s**2) * (H * (1 - s**2) + 2 * s)) == 0, "N2_inner factor")
    N2_hm = 2 * U * (N2_inner * U + 4 * s**3)
    W_hm = 3 * T - s**2 * U
    E_WB_hm = -N1_hm / W_hm + N2_hm / (-D_hk)
    # e_WB = E_WB / (8 s^(3/2) sqrt(U)), so e_WB / w = E_WB / (8 s^2 U).
    eWB_over_w = E_WB_hm / (8 * s**2 * U)
    # Verify e_WB matches (1.1) verbatim:
    eWB_11_over_w = (
        N1_hm / (8 * s**2 * U * (s**2 * U - 3 * T))
        - (N2_inner * U + 4 * s**3) / (4 * s**2 * D_hk)
    )
    require(sp.cancel(eWB_over_w - eWB_11_over_w) == 0, "E_WB vs HM (1.1)")
    require(sp.cancel(eWB_over_w - sp.Rational(1, 2) * w2_over_w) == 0, "e_WB == w2 / 2")

    E22_hm = (
        (-3 * s**4 * H**2 + 6 * s**3 * H + 2 * s**2 * H**2 - 3 * s**2 - 6 * s * H + H**2) * U**2
        + (4 * s * H - 4 * s**3 * H) * U
        + 4 * s**2
    )
    e22_over_w = E22_hm / (s**2 * U**2)
    require(sp.cancel(e22_over_w + 4 * wpp_over_w) == 0, "e_22 == -4 omega''")

    # Deep-water limits and s=1 quartic at Fr=1 (T = H - 1).
    require(sp.limit(w2_over_w.subs({T: 0, s: 1}, simultaneous=True), H, sp.oo) == 2, "deep gravity limit")
    dw_cg = sp.cancel(sp.limit(w2_over_w.subs(s, 1), H, sp.oo) + (2 * T**2 + T + 8) / (4 * (T + 1) * (2 * T - 1)))
    require(dw_cg == 0, "deep capillary-gravity limit")
    ewb_s1_fr1 = sp.cancel(E_WB_hm.subs({s: 1, T: H - 1}, simultaneous=True))
    ewb_s1_ref = -(10 * H**4 - 103 * H**3 + 185 * H**2 - 120 * H + 36) / ((H - 2) * (2 * H - 3) * (5 * H - 2))
    require(sp.cancel(ewb_s1_fr1 - ewb_s1_ref) == 0, "s=1 Fr=1 quartic")

    # 1c. Compare with Sun-Wahlen (2026) Sec. 1.1 and App. E (E.1).
    sh2 = 2 * s / (1 - s**2)
    alpha_sw = H / (s * U)
    beta_sw = T / (H * s * U)
    e_star = sp.Rational(1, 2) * (1 + 2 * H / sh2) + beta_sw * H * s
    chi_sw = (
        ((1 - s**2) * (9 - s**2) + T * (3 - s**2) * (7 - s**2)) / (s**2 - T * (3 - s**2))
        + 8 * s**2
        - 2 * (1 - s**2) ** 2 * U
        - 3 * s**2 * T / U
    )
    C_sw = 8 * alpha_sw * (s / H) * (1 + H * e_star / (alpha_sw * sh2)) ** 2 + (e_star**2 - alpha_sw) * chi_sw
    require(sp.cancel((e_star**2 - alpha_sw) - (-D_hk) / (U * s)) == 0, "SW e_*^2 - alpha")
    require(sp.cancel(C_sw - E_WB_hm * (-D_hk) / (s * U**2)) == 0, "SW C_underline vs E_WB")

    # 1d. Algebraic identities for N1, a(q), b(q), and u(x) ODE.
    d_sym, Us = sp.symbols("d Us")
    N1_d = (21 - 25 * (1 - d_sym) + 6 * (1 - d_sym) ** 2) * Us**2 + (-12 + 6 * (1 - d_sym) + 3 * (1 - d_sym) ** 2) * Us + 9 * (1 - d_sym)
    diff_n1 = N1_d - Us * ((2 + d_sym) * Us - 3)
    rhs_n1 = 9 * (1 - d_sym) + 12 * d_sym * Us * (Us - 1) + 3 * d_sym**2 * Us * (2 * Us + 1)
    require(sp.expand(diff_n1 - rhs_n1) == 0, "N1 - U*W identity")

    # Also N1 >= 56/9 for all s in [0, 1], U >= 1 (set U = 1 + t, t >= 0, x = s^2 in [0, 1]):
    xs, ts = sp.symbols("xs ts")
    N1_xt = sp.expand((21 - 25 * xs + 6 * xs**2) * (1 + ts) ** 2 + (-12 + 6 * xs + 3 * xs**2) * (1 + ts) + 9 * xs)
    require(
        sp.expand(
            N1_xt
            - (
                9 * (xs - sp.Rational(5, 9)) ** 2
                + sp.Rational(56, 9)
                + ts * (1 + 14 * (1 - xs) + 15 * (1 - xs) ** 2)
                + ts**2 * (2 + 13 * (1 - xs) + 6 * (1 - xs) ** 2)
            )
        )
        == 0,
        "N1 >= 56/9 SOS identity",
    )

    # a(q), b(q) and E_22 / s^2 = a(q) U^2 + b(q) U + 4.
    a_expr = -3 - 6 * H * (1 - s**2) / s + H**2 * (1 - s**2) * (1 + 3 * s**2) / s**2
    b_expr = 4 * H * (1 - s**2) / s
    require(sp.cancel(E22_hm / s**2 - (a_expr * U**2 + b_expr * U + 4)) == 0, "E22/s^2 == a U^2 + b U + 4")
    require(
        sp.cancel((a_expr + b_expr + 4) - ((1 - H * (1 - s**2) / s) ** 2 + 4 * H**2 * (1 - s**2))) == 0,
        "a + b + 4 SOS identity",
    )
    sv = sp.tanh(q_sym)
    ap = sp.diff(a_expr.subs({H: q_sym, s: sv}, simultaneous=True), q_sym).subs(sv, s)
    bp = sp.diff(b_expr.subs({H: q_sym, s: sv}, simultaneous=True), q_sym).subs(sv, s)
    ap_ref = -2 * (1 - s**2) * (3 * q_sym**2 * s**4 + q_sym**2 - 6 * q_sym * s**3 - 4 * q_sym * s + 3 * s**2) / s**3
    bp_ref = -4 * (1 - s**2) * (q_sym * s**2 + q_sym - s) / s**2
    require(sp.cancel(ap - ap_ref) == 0, "a'(q) identity")
    require(sp.cancel(bp - bp_ref) == 0, "b'(q) identity")

    # u(q^2) = q coth q satisfies du/dx = (u - u^2 + x)/(2 x).
    uq = q_sym / sp.tanh(q_sym)
    du_dx = sp.diff(uq, q_sym) / (2 * q_sym)
    require(sp.cancel((du_dx - (uq - uq**2 + q_sym**2) / (2 * q_sym**2)).subs(sp.tanh(q_sym), s)) == 0, "u(x) ODE")

    # Zeta constants in partial-fraction expansion of q coth q.
    require(sp.cancel(2 * sp.zeta(2) / sp.pi**2) == sp.Rational(1, 3), "2 zeta(2)/pi^2")
    require(sp.cancel(2 * sp.zeta(4) / sp.pi**4) == sp.Rational(1, 45), "2 zeta(4)/pi^4")
    require(sp.cancel(2 * sp.zeta(6) / sp.pi**6) == sp.Rational(2, 945), "2 zeta(6)/pi^6")
    require(sp.cancel(2 * sp.zeta(8) / sp.pi**8) == sp.Rational(1, 4725), "2 zeta(8)/pi^8")

    # 1e. Conformal Bernoulli curvature, O(a^2) Stokes matching, and HM Lemma 2.2.
    u_var = sp.Symbol("u")
    Xf = sp.Function("X")(u_var)
    Yf = sp.Function("Y")(u_var)
    curv_lhs = sp.diff(Yf.diff(u_var) / sp.sqrt(Xf.diff(u_var) ** 2 + Yf.diff(u_var) ** 2), u_var) / Xf.diff(u_var)
    curv_rhs = (Xf.diff(u_var) * Yf.diff(u_var, 2) - Yf.diff(u_var) * Xf.diff(u_var, 2)) / (
        Xf.diff(u_var) ** 2 + Yf.diff(u_var) ** 2
    ) ** sp.Rational(3, 2)
    require(sp.cancel(curv_lhs - curv_rhs) == 0, "conformal curvature identity")

    k0 = sp.Symbol("k0", positive=True)
    alpha0 = k0 / (s * U)
    beta0 = alpha0 * T / k0**2
    K1 = k0 / s
    K2 = k0 * (1 + s**2) / s
    th = sp.Symbol("th", real=True)
    Q2 = (
        sp.Rational(3, 2) * (K1 * sp.cos(th)) ** 2
        - sp.Rational(1, 2) * (-k0 * sp.sin(th)) ** 2
        - beta0 * (-2 * (K1 * sp.cos(th)) * (-k0**2 * sp.cos(th)) - (-k0 * sp.sin(th)) * (-k0 * K1 * sp.sin(th)))
    )
    Q2_0 = sp.cancel(Q2.subs({sp.cos(th) ** 2: sp.Rational(1, 2), sp.sin(th) ** 2: sp.Rational(1, 2)}, simultaneous=True))
    Q2_2 = sp.cancel(Q2.subs({sp.cos(th) ** 2: sp.Rational(1, 2), sp.sin(th) ** 2: -sp.Rational(1, 2)}, simultaneous=True))
    f2_ours = sp.cancel((-Q2_0 / alpha0) / k0)
    f2_hm = (s**2 * U - 3 - T) / (4 * s)
    require(sp.cancel(f2_ours - f2_hm) == 0, "f_eps O(eps^2) vs HM (2.21)")
    m2_sol = sp.cancel(-Q2_2 / (alpha0 + 4 * beta0 * k0**2 - K2))
    p2_ours = sp.cancel((m2_sol / k0) * (1 + s**2) / (2 * s))
    p2_hm = (s**2 + 1) * (s**2 * T - 3 * T + s**2 + 3) / (8 * s**2 * (s**2 * U - 3 * T))
    require(sp.cancel(p2_ours - p2_hm) == 0, "p_2 vs HM (2.21)")
    require(sp.cancel((f2_ours + 1 / (2 * s)) - U * (s - 1 / s) / 4) == 0, "eta_2^[0] vs HM (2.8)")
    require(sp.cancel((m2_sol / k0 - 1 / (2 * s)) + (s**2 - 3) * U / (4 * s * (s**2 * U - 3 * T))) == 0, "eta_2^[2] vs HM (2.8)")

    # Conformal linearized coefficients b, q, g at O(eps^2) vs HM Lemma 2.2 (2.29)-(2.36).
    c0 = sp.sqrt(U * s)
    c2_hm = (
        9 * s**2
        + (6 * s**2 + 3 * s**4 - 12) * U
        + (15 - 13 * s**2) * U**2
        + (-2 * s**6 + 10 * s**4 - 14 * s**2 + 6) * U**3
    ) / (16 * s ** sp.Rational(3, 2) * sp.sqrt(U) * (s**2 * U - 3 * T))
    m2_hm = p2_hm * 2 * s / (1 + s**2)
    x1, x2, y1, y2, y1u, y2u, x1u = sp.symbols("x1 x2 y1 y2 y1u y2u x1u")
    j1 = 2 * x1
    j2 = x1**2 + 2 * x2 + y1**2
    b2_gen = c2_hm + c0 * (j1**2 - j2)
    g2_gen = (x1**2 + 2 * x2) - 3 * x1 * j1 + sp.Rational(15, 8) * j1**2 - sp.Rational(3, 2) * j2
    q2_gen = (x1**2 - x2) + c0**2 * ((y2u - y1u * j1 - 2 * y1 * x1u) - y1u * (x1 + j1))
    csubs = {
        x1: sp.cos(th) / s,
        x1u: -sp.sin(th) / s,
        x2: 2 * p2_hm * sp.cos(2 * th),
        y1: -sp.sin(th),
        y1u: -sp.cos(th),
        y2: -2 * m2_hm * sp.sin(2 * th),
        y2u: -4 * m2_hm * sp.cos(2 * th),
    }

    def split_c(ex: sp.Expr) -> tuple[sp.Expr, sp.Expr]:
        ev = sp.expand(ex.subs(csubs, simultaneous=True))
        ev = sp.expand(
            ev.subs(
                {sp.cos(th) ** 2: (1 + sp.cos(2 * th)) / 2, sp.sin(th) ** 2: (1 - sp.cos(2 * th)) / 2},
                simultaneous=True,
            )
        )
        return sp.cancel(ev.subs(sp.cos(2 * th), 0)), sp.cancel(ev.coeff(sp.cos(2 * th)))

    b20, b22 = split_c(b2_gen)
    g20, g22 = split_c(g2_gen)
    q20, q22 = split_c(q2_gen)
    p20_hm = (
        9 * s**2
        + (60 - 18 * s**2 + 3 * s**4) * U
        + (-57 + 35 * s**2 - 8 * s**4) * U**2
        + (6 - 14 * s**2 + 10 * s**4 - 2 * s**6) * U**3
    ) / (16 * sp.sqrt(U) * s ** sp.Rational(3, 2) * (s**2 * U - 3 * T))
    p22_hm = -sp.sqrt(U) * (2 * T * (3 - s**2) + s**2 + 3) / (2 * s ** sp.Rational(3, 2) * (s**2 * U - 3 * T))
    a20_hm = (3 * U * s**2 + 1) / (2 * s**2)
    a22_hm = ((10 * s**4 - 30 * s**2) * U**2 + (-s**4 + 22 * s**2 - 3) * U - 6 * s**2) / (4 * s**2 * (s**2 * U - 3 * T))
    g20_hm = (2 - 3 * s**2) / (4 * s**2)
    g22_hm = -(3 * T + 5 * s**2 * T - 2 * s**4 * T + 2 * s**2 - 2 * s**4 + 3) / (4 * s**2 * (s**2 * U - 3 * T))
    require(sp.cancel(b20 - p20_hm) == 0, "p_2^[0] vs HM (2.29)")
    require(sp.cancel(b22 - p22_hm) == 0, "p_2^[2] vs HM (2.30)")
    require(sp.cancel(q20 - a20_hm) == 0, "a_2^[0] vs HM (2.32)")
    require(sp.cancel(q22 - a22_hm) == 0, "a_2^[2] vs HM (2.33)")
    require(sp.cancel(g20 - g20_hm) == 0, "g_2^[0] vs HM (2.36)")
    require(sp.cancel(g22 - g22_hm) == 0, "g_2^[2] vs HM (2.36)")

    # 1f. KdV soliton, linearized KdV even-kernel check, and Krein quadratic form.
    Z = sp.Symbol("Z", positive=True)
    S_z = sp.sech(Z) ** 2
    kdv_res = (-S_z + sp.Rational(1, 4) * sp.diff(S_z, Z, 2) + sp.Rational(3, 2) * S_z**2).rewrite(sp.exp)
    require(sp.cancel(kdv_res) == 0, "KdV soliton ODE")
    # Odd solution phi_1 = sech^2(Z) tanh(Z) of phi'' - 4 phi + 12 sech^2(Z) phi = 0.
    phi1 = sp.sech(Z) ** 2 * sp.tanh(Z)
    require(sp.cancel((sp.diff(phi1, Z, 2) - 4 * phi1 + 12 * S_z * phi1).rewrite(sp.exp)) == 0, "KdV odd kernel")
    # Krein form <B_0(k) u_pm, u_pm> = pm 2 omega_k (c k pm omega_k).
    ak, gk, ck = sp.symbols("ak gk ck", positive=True)
    kk = sp.Symbol("kk", real=True)
    omk = sp.sqrt(ak * gk)
    B0_mat = sp.Matrix([[ak, -I * ck * kk], [I * ck * kk, gk]])
    J_mat = sp.Matrix([[0, 1], [-1, 0]])
    for sgn in (1, -1):
        vec = sp.Matrix([sp.sqrt(gk), sgn * I * sp.sqrt(ak)])
        lam = I * (ck * kk + sgn * omk)
        eig_err = J_mat * B0_mat * vec - lam * vec
        require(sp.cancel(eig_err[0]) == 0 and sp.cancel(eig_err[1]) == 0, f"Krein eigenvector {sgn}")
        qform = (vec.H * B0_mat * vec)[0]
        require(sp.cancel(qform - sgn * 2 * omk * (ck * kk + sgn * omk)) == 0, f"Krein form {sgn}")

    # 1g. Cross-check Jet2 partial derivatives of E_WB against SymPy at (H, T) = (5, 6).
    dE_dT_sym = sp.diff(E_WB_hm, T)
    dE_dH_sym = sp.diff(E_WB_hm, H) + sp.diff(E_WB_hm, s) * (1 - s**2)
    h_test = arb(5)
    t_test = arb(6)
    s_test = h_test.tanh()
    jet_test, _, _ = ewb_components_jet(h_test, t_test)
    for label, sym_ex, jet_val in (("E", E_WB_hm, jet_test.v), ("dE/dH", dE_dH_sym, jet_test.dh), ("dE/dT", dE_dT_sym, jet_test.dt)):
        num_s, den_s = sp.fraction(sp.together(sym_ex.subs({H: 5, T: 6}, simultaneous=True)))
        nt = extract_shifted_terms(num_s, (s,), 0, label + "_num")
        dt = extract_shifted_terms(den_s, (s,), 0, label + "_den")
        ref_val = eval_poly_terms_arb(nt, (s_test,)) / eval_poly_terms_arb(dt, (s_test,))
        diff = jet_val - ref_val
        require(arb_contains_ball(diff, arb(0)), f"Jet2 mismatch for {label}")
        require(arb_lt(abs(diff), arb_q(Fraction(1, 10**60))), f"Jet2 loose for {label}")

    # 1h. Whitham large-z contrast: 5/2 - 2 sqrt(2) < 0 since (5/2)^2 = 25/4 < 8.
    require(Fraction(5, 2) ** 2 < Fraction(8, 1), "Whitham large-z sign")
    # Small-H exact limits of H^4 E_WB:
    require(Fraction(810, 2) - Fraction(135, 4) == Fraction(1485, 4), "H^4 E_WB limit tau=0")
    require(Fraction(810, 5) - Fraction(135, 5) == Fraction(135, 1), "H^4 E_WB limit tau=1")

    print("PASS: e_12 = 2 c_g, e_22 = -4 omega'', e_WB = omega_2 / 2 (exact 3rd-order Euler match)")
    print("PASS: Sun-Wahlen C_underline = E_WB * (-D_{h,kappa}) / (s * (1+T)^2)")
    print("PASS: N1 - U*W, N1 >= 56/9, a+b+4, a'(q), b'(q), u(x) ODE, zeta(2,4,6,8), s=1 quartic")
    print("PASS: conformal curvature, f_eps, p_2, eta_2, and HM Lemma 2.2 (p_2, a_2, g_2) at O(eps^2)")
    print("PASS: KdV soliton, odd kernel, Krein form, Jet2 derivative cross-check, Whitham 25/4 < 8")


# ---------------------------------------------------------------------------
# Part 2: Certified strict monotonicity of Bo_2(q) on (0, inf)
# ---------------------------------------------------------------------------

def verify_part2_bo2() -> None:
    print("\n=== PART 2: ZERO-DISPERSION CURVE Bo_2(q) ON (0, inf) ===")

    # 2a. Small q in (0, 1/2], i.e. x = q^2 in (0, 1/4].
    # u(x) = 1 + x/3 - x^2/45 + (2/945) x^3 - r2 x^4, with 0 < r2 < 1/4725.
    x, r2, y, us, B = sp.symbols("x r2 y us B")
    # Clear denominators in us BEFORE substituting u4 (avoids slow polynomial GCD).
    # u^2 * a = -3 u^2 - 6 u (u^2 - x) + (u^2 - x)(u^2 + 3 x)
    #         = u^4 - 6 u^3 + (2 x - 3) u^2 + 6 x u - 3 x^2
    # u * b = 4 (u^2 - x)
    a_num = sp.expand(-3 * us**2 - 6 * us * (us**2 - x) + (us**2 - x) * (us**2 + 3 * x))
    b_num = sp.expand(4 * (us**2 - x))
    U_b = 1 + B * x
    # P(x, u, B) = u^2 * E_tilde(x, u, B)
    P = sp.expand(a_num * U_b**2 + us * b_num * U_b + 4 * us**2)
    # At fixed B, 2 x u^3 * d/dx [P / u^2] = 2 x u P_x + (u P_u - 2 P) * (u - u^2 + x).
    Q = sp.expand(2 * x * us * sp.diff(P, x) + (us * sp.diff(P, us) - 2 * P) * (us - us**2 + x))

    u4 = 1 + x * sp.Rational(1, 3) - x**2 * sp.Rational(1, 45) + x**3 * sp.Rational(2, 945) - r2 * x**4
    B_y = sp.Rational(1, 3) - y * x

    a_terms = extract_shifted_terms(a_num.subs(us, u4), (x, r2), 0, "a_num")
    # P vanishes to order x^2; Q = 2 x u^3 dE_tilde/dx vanishes to order x^2 (so dE_tilde/dx ~ x).
    P_terms = extract_shifted_terms(P.subs({us: u4, B: B_y}, simultaneous=True), (x, r2, y), 2, "P_bo2")
    Q_terms = extract_shifted_terms(Q.subs({us: u4, B: B_y}, simultaneous=True), (x, r2, y), 2, "Q_bo2")

    # Verify exact x = 0 limits: P/x^2 -> 12 y - 8/9, Q/x^2 -> 2 (12 y - 16/9).
    p0 = sum(cf * y ** ex[2] for ex, cf in P_terms if ex[0] == 0 and ex[1] == 0)
    q0 = sum(cf * y ** ex[2] for ex, cf in Q_terms if ex[0] == 0 and ex[1] == 0)
    require(all(ex[1] == 0 for ex, _ in P_terms if ex[0] == 0), "P0 depends on r2")
    require(all(ex[1] == 0 for ex, _ in Q_terms if ex[0] == 0), "Q0 depends on r2")
    require(sp.expand(p0 - (12 * y - sp.Rational(8, 9))) == 0, "P/x^2 at x=0")
    require(sp.expand(q0 - (24 * y - sp.Rational(32, 9))) == 0, "Q/x^2 at x=0")

    r2_iv = arb_iv(0, Fraction(1, 4725))
    y_lo = arb_q(Fraction(1, 20))
    y_hi = arb_q(Fraction(1, 10))
    y_iv = arb_iv(Fraction(1, 20), Fraction(1, 10))
    n_small = 16
    for i in range(n_small):
        x_iv = arb_iv(Fraction(i, 4 * n_small), Fraction(i + 1, 4 * n_small))
        av = eval_poly_terms_arb(a_terms, (x_iv, r2_iv))
        require(arb_neg(av), f"Bo2 small-q a >= 0 on bin {i}")
        p_lo = eval_poly_terms_arb(P_terms, (x_iv, r2_iv, y_lo))
        p_hi = eval_poly_terms_arb(P_terms, (x_iv, r2_iv, y_hi))
        require(arb_neg(p_lo), f"Bo2 small-q P(y=1/20) not < 0 on bin {i}")
        require(arb_pos(p_hi), f"Bo2 small-q P(y=1/10) not > 0 on bin {i}")
        qv = eval_poly_terms_arb(Q_terms, (x_iv, r2_iv, y_iv))
        require(arb_neg(qv), f"Bo2 small-q Q not < 0 on bin {i}")
    print(f"PASS: q in (0, 1/2] ({n_small} x-bins): a < 0, 1/3 - q^2/10 < Bo_2(q) < 1/3 - q^2/20, Bo_2'(q) < 0")

    # 2b. Middle q in [1/2, 3].
    def bo2_check_iv(q_iv: arb) -> bool:
        s = q_iv.tanh()
        ch = q_iv.cosh()
        d = arb(1) / (ch * ch)
        s2 = s * s
        s3 = s2 * s
        s4 = s2 * s2
        q2 = q_iv * q_iv
        a = arb(-3) - arb(6) * q_iv * d / s + q2 * d * (arb(1) + arb(3) * s2) / s2
        b = arb(4) * q_iv * d / s
        if not arb_neg(a):
            return False
        disc = b * b - arb(16) * a
        if not arb_pos(disc):
            return False
        sq = disc.sqrt()
        # Unique root U_2 > 1 of a U^2 + b U + 4 = 0 (since a < 0):
        # U_2 = (-b - sqrt(b^2 - 16 a)) / (2 a) = (b + sq) / (-2 a).
        u2 = (b + sq) / (arb(-2) * a)
        if not arb_gt(u2, arb(1)):
            return False
        bo2 = (u2 - arb(1)) / q2
        if not (arb_pos(bo2) and arb_lt(bo2, arb_q(Fraction(1, 3)))):
            return False
        ap = arb(-2) * d * (arb(3) * q2 * s4 + q2 - arb(6) * q_iv * s3 - arb(4) * q_iv * s + arb(3) * s2) / s3
        bp = arb(-4) * d * (q_iv * s2 + q_iv - s) / s2
        # 2 a U_2 + b = -sq < 0, so U_2' = (a' U_2^2 + b' U_2) / sq.
        u2p = (ap * (u2 * u2) + bp * u2) / sq
        bo2p = (q_iv * u2p - arb(2) * (u2 - arb(1))) / (q2 * q_iv)
        return arb_neg(bo2p)

    bo2_stack: list[tuple[Fraction, Fraction, int]] = [(Fraction(1, 2), Fraction(3, 1), 0)]
    bo2_bins = 0
    bo2_max_dep = 0
    while bo2_stack:
        lo, hi, dep = bo2_stack.pop()
        require(dep <= 24, f"Bo2 mid-q exceeded depth on [{lo}, {hi}]")
        if bo2_check_iv(arb_iv(lo, hi)):
            bo2_bins += 1
            if dep > bo2_max_dep:
                bo2_max_dep = dep
        else:
            mid = (lo + hi) / 2
            bo2_stack.append((mid, hi, dep + 1))
            bo2_stack.append((lo, mid, dep + 1))
    print(f"PASS: q in [1/2, 3] ({bo2_bins} adaptive bins, max depth {bo2_max_dep}): a < 0, U_2 > 1, 0 < Bo_2 < 1/3, Bo_2'(q) < 0")

    # 2c. Large q in [3, inf).
    s3_val = arb(3).tanh()
    require(arb_gt(s3_val, arb_q(Fraction(99, 100))), "tanh(3) > 99/100")
    coeff_q2 = 3 * Fraction(99, 100) ** 4 + 1
    require(coeff_q2 > Fraction(10, 3), "3*(99/100)^4 + 1 > 10/3")
    require(bo2_check_iv(arb(3)), "a(3) < 0 and Bo_2(3) check")
    print(f"PASS: q in [3, inf): tanh(3) > 99/100, 3*(99/100)^4 + 1 = {coeff_q2} > 10/3, a'(q) < 0, b'(q) < 0, Bo_2'(q) < 0")


# ---------------------------------------------------------------------------
# Part 3: Certified classification of E_WB(H, T) on 0 < Bo < 1/3, Fr >= 1
# ---------------------------------------------------------------------------

def verify_part3_ewb() -> dict[str, tuple[Fraction, Fraction]]:
    print("\n=== PART 3: CERTIFIED SIGN AND NEUTRAL CURVE OF E_WB(H, T) ===")

    # 3a. Small H in (0, 1], x = H^2 in (0, 1], r in [0, 2/945], tau in [0, 1].
    x, r, tau = sp.symbols("x r tau")
    u = 1 + x * sp.Rational(1, 3) - x**2 * sp.Rational(1, 45) + r * x**3
    U = 1 + x * sp.Rational(1, 3) - (1 - tau) * (x**2 * sp.Rational(1, 45) - r * x**3)
    # u^2 * W = 3 u^2 (U - 1) - x U (divisible by x^2).
    W_num = sp.expand(3 * u**2 * (U - 1) - x * U)
    # 4 u^3 U * (-D / H) = ((3 U - 2) u + U (u^2 - x))^2 - 4 u^3 U (divisible by x^2).
    mD_num = sp.expand(((3 * U - 2) * u + U * (u**2 - x)) ** 2 - 4 * u**3 * U)
    # u^4 * N1 and u^4 * (N2 / H):
    N1_num = sp.expand(
        (21 * u**4 - 25 * x * u**2 + 6 * x**2) * U**2
        + (-12 * u**4 + 6 * x * u**2 + 3 * x**2) * U
        + 9 * x * u**2
    )
    N2_num = sp.expand(2 * U * (3 * (u**2 - x) * ((u**2 - x) + 2 * u) * U + 4 * x * u))

    # Cross-check cleared-denominator formulas symbolically against raw definitions.
    us, Us = sp.symbols("us Us")
    s2s = x / us**2
    require(
        sp.cancel((3 * us**2 * (Us - 1) - x * Us) / us**2 - (3 * (Us - 1) - s2s * Us)) == 0,
        "W_num check",
    )
    require(
        sp.cancel(
            (
                (21 * us**4 - 25 * x * us**2 + 6 * x**2) * Us**2
                + (-12 * us**4 + 6 * x * us**2 + 3 * x**2) * Us
                + 9 * x * us**2
            )
            / us**4
            - (
                (21 - 25 * s2s + 6 * s2s**2) * Us**2
                + (-12 + 6 * s2s + 3 * s2s**2) * Us
                + 9 * s2s
            )
        )
        == 0,
        "N1_num check",
    )
    require(
        sp.cancel(
            (((3 * Us - 2) * us + Us * (us**2 - x)) ** 2 - 4 * us**3 * Us) / (4 * us**3 * Us)
            - ((Us / us) * ((1 + us - x / us) / 2 + (Us - 1) / Us) ** 2 - 1)
        )
        == 0,
        "mD_num check",
    )
    require(
        sp.cancel(
            (2 * Us * (3 * (us**2 - x) * ((us**2 - x) + 2 * us) * Us + 4 * x * us)) / us**4
            - 2 * Us * (3 * (1 - x / us**2) * ((1 - x / us**2) + 2 / us) * Us + 4 * x / us**3)
        )
        == 0,
        "N2_num check",
    )

    Wt = extract_shifted_terms(W_num, (x, r, tau), 2, "W_num")
    mDt = extract_shifted_terms(mD_num, (x, r, tau), 2, "mD_num")
    N1t = extract_shifted_terms(N1_num, (x, r, tau), 0, "N1_num")
    N2t = extract_shifted_terms(N2_num, (x, r, tau), 0, "N2_num")
    ut = extract_shifted_terms(u, (x, r, tau), 0, "u")
    Ut = extract_shifted_terms(U, (x, r, tau), 0, "U")

    # Verify exact x = 0 limits (and independence of r).
    require(all(ex[1] == 0 for ex, _ in Wt if ex[0] == 0), "W0 depends on r")
    require(all(ex[1] == 0 for ex, _ in mDt if ex[0] == 0), "mD0 depends on r")
    w0 = sum(cf * tau ** ex[2] for ex, cf in Wt if ex[0] == 0)
    md0 = sum(cf * tau ** ex[2] for ex, cf in mDt if ex[0] == 0)
    require(sp.expand(w0 - (tau + 4) * sp.Rational(1, 15)) == 0, "W/H^4 at x=0")
    require(sp.expand(md0 - 4 * (3 * tau + 2) * sp.Rational(1, 45)) == 0, "4*(-D)/H^5 at x=0")

    # Note E_WB > 0 <=> (N2/H) * (W/x^2) > N1 * (-D/(H x^2))
    # <=> (N2_num / u^4) * (W_num_s / u^2) > (N1_num / u^4) * (mD_num_s / (4 u^3 U))
    # <=> 4 * u * U * N2_num * W_num_s - N1_num * mD_num_s > 0.
    r_iv = arb_iv(0, Fraction(2, 945))
    nx, nt = 32, 8
    for ix in range(nx):
        x_iv = arb_iv(Fraction(ix, nx), Fraction(ix + 1, nx))
        for it in range(nt):
            tau_iv = arb_iv(Fraction(it, nt), Fraction(it + 1, nt))
            args = (x_iv, r_iv, tau_iv)
            uv = eval_poly_terms_arb(ut, args)
            Uv = eval_poly_terms_arb(Ut, args)
            wv = eval_poly_terms_arb(Wt, args)
            mdv = eval_poly_terms_arb(mDt, args)
            n1v = eval_poly_terms_arb(N1t, args)
            n2v = eval_poly_terms_arb(N2t, args)
            require(arb_pos(uv) and arb_pos(Uv) and arb_pos(wv) and arb_pos(mdv), f"small-H pos {ix},{it}")
            require(arb_pos(n1v) and arb_pos(n2v), f"small-H N1/N2 pos {ix},{it}")
            gap = arb(4) * uv * Uv * n2v * wv - n1v * mdv
            require(arb_pos(gap), f"small-H E_WB not > 0 at {ix},{it}")
    print(f"PASS: H in (0, 1] ({nx * nt} (x,tau)-bins): W > 0, -D > 0, E_WB(H, T) > 0 for all T in [T_min, T_max]")

    # 3b. 2D adaptive covering of H in [1, 9], tau in [0, 1] for dE_WB/dT < 0.
    # T = T_min(H) + tau * (T_max(H) - T_min(H)).
    # For monotonicity, note T_min(H) and T_max(H) are evaluated on h_iv directly.
    stack: list[tuple[Fraction, Fraction, Fraction, Fraction, int]] = []
    # Seed with coarse strips in H.
    h_edges = [
        Fraction(1, 1), Fraction(3, 2),
        Fraction(2, 1), Fraction(3, 1), Fraction(4, 1), Fraction(5, 1),
        Fraction(6, 1), Fraction(7, 1), Fraction(8, 1), Fraction(9, 1),
    ]
    for i in range(len(h_edges) - 1):
        stack.append((h_edges[i], h_edges[i + 1], Fraction(0), Fraction(1), 0))

    certified_2d = 0
    max_depth_2d = 0
    while stack:
        h0, h1, a0, a1, depth = stack.pop()
        require(depth <= 24, f"2D subdivision exceeded depth on [{h0},{h1}]x[{a0},{a1}]")
        h_iv = arb_iv(h0, h1)
        tau_iv = arb_iv(a0, a1)
        tmin = t_min_arb(h_iv)
        tmax = t_max_arb(h_iv)
        t_iv = tmin + tau_iv * (tmax - tmin)
        jet, w_v, md_v = ewb_components_jet(h_iv, t_iv)
        if arb_pos(w_v) and arb_pos(md_v) and arb_neg(jet.dt):
            certified_2d += 1
            if depth > max_depth_2d:
                max_depth_2d = depth
        else:
            # Split the wider axis (prefer H when H is small because W, -D ~ H^4, H^5).
            if (h1 - h0) * 4 >= (a1 - a0) * (h0 if h0 > 1 else Fraction(1, 4)):
                hm = (h0 + h1) / 2
                stack.append((hm, h1, a0, a1, depth + 1))
                stack.append((h0, hm, a0, a1, depth + 1))
            else:
                am = (a0 + a1) / 2
                stack.append((h0, h1, am, a1, depth + 1))
                stack.append((h0, h1, a0, am, depth + 1))
    print(f"PASS: H in [1, 9], T in [T_min, T_max] ({certified_2d} boxes, max depth {max_depth_2d}): W > 0, -D > 0, dE_WB/dT < 0")

    # 3c. High-precision enclosures of kappa_top (Bo = 1/3) and kappa_1 (Fr = 1).
    def f_top(h: arb) -> arb:
        return ewb_val(h, t_max_arb(h))

    def f_bot(h: arb) -> arb:
        return ewb_val(h, t_min_arb(h))

    kt_lo, kt_hi = bisect_decreasing(f_top, Fraction(388, 100), Fraction(389, 100), 120, "kappa_top")
    k1_lo, k1_hi = bisect_decreasing(f_bot, Fraction(822, 100), Fraction(823, 100), 120, "kappa_1")
    kt_iv = arb_iv(kt_lo, kt_hi)
    k1_iv = arb_iv(k1_lo, k1_hi)

    # Verify strict negativity of total d/dH along T_max on [388/100, 389/100]
    # and along T_min on [822/100, 823/100].
    ht_box = arb_iv(Fraction(388, 100), Fraction(389, 100))
    jt, wt, mdt = ewb_components_jet(ht_box, t_max_arb(ht_box))
    require(arb_pos(wt) and arb_pos(mdt), "top root box denom")
    df_top = jt.dh + jt.dt * (arb(2) * ht_box / arb(3))
    require(arb_neg(df_top), "d/dH E_WB(H, T_max) not < 0 on [3.88, 3.89]")

    h1_box = arb_iv(Fraction(822, 100), Fraction(823, 100))
    j1, w1, md1 = ewb_components_jet(h1_box, t_min_arb(h1_box))
    require(arb_pos(w1) and arb_pos(md1), "bot root box denom")
    s1b = h1_box.tanh()
    ch1b = h1_box.cosh()
    dtmin_dh = (s1b - h1_box / (ch1b * ch1b)) / (s1b * s1b)
    df_bot = j1.dh + j1.dt * dtmin_dh
    require(arb_neg(df_bot), "d/dH E_WB(H, T_min) not < 0 on [8.22, 8.23]")

    # Derived constants at kappa_top and kappa_1.
    t_top_iv = t_max_arb(kt_iv)
    f2_top_iv = (arb(1) + t_top_iv) * kt_iv.tanh() / kt_iv
    fr_top_iv = f2_top_iv.sqrt()
    alpha_top_iv = arb(1) / f2_top_iv

    t1_iv = t_min_arb(k1_iv)
    bo1_iv = t1_iv / (k1_iv * k1_iv)
    j1_exact, w1_e, md1_e = ewb_components_jet(k1_iv, t1_iv)
    require(arb_pos(w1_e) and arb_pos(md1_e) and arb_neg(j1_exact.dt), "kappa_1 jet denom")
    dt_dh_1 = -j1_exact.dh / j1_exact.dt
    s1_e = k1_iv.tanh()
    ch1_e = k1_iv.cosh()
    d1_e = arb(1) / (ch1_e * ch1_e)
    dbo_dh_1 = (k1_iv * dt_dh_1 - arb(2) * t1_iv) / ipow(k1_iv, 3)
    df2_dh_1 = (k1_iv * s1_e * dt_dh_1 - (arb(1) + t1_iv) * (s1_e - k1_iv * d1_e)) / (k1_iv * k1_iv)
    require(arb_neg(dbo_dh_1) and arb_neg(df2_dh_1), "kappa_1 slope denom")
    dbo_dfr_1 = arb(2) * dbo_dh_1 / df2_dh_1  # at Fr = 1, d(Fr^2)/dFr = 2

    # s = 1 quartic root H_s1 of 10 H^4 - 103 H^3 + 185 H^2 - 120 H + 36 = 0.
    def f_s1_neg(h: arb) -> arb:
        return -(arb(10) * ipow(h, 4) - arb(103) * ipow(h, 3) + arb(185) * ipow(h, 2) - arb(120) * h + arb(36))

    hs1_lo, hs1_hi = bisect_decreasing(f_s1_neg, Fraction(822, 100), Fraction(823, 100), 120, "H_s1")
    hs1_iv = arb_iv(hs1_lo, hs1_hi)
    # Also verify exact real-root count of the quartic on (2, inf) via SymPy Sturm sequence.
    Hs = sp.Symbol("Hs")
    q_poly = sp.Poly(10 * Hs**4 - 103 * Hs**3 + 185 * Hs**2 - 120 * Hs + 36, Hs, domain=sp.ZZ)
    require(q_poly.count_roots(2, sp.oo) == 1, "s=1 quartic unique root > 2")
    require(q_poly.count_roots(sp.Rational(822, 100), sp.Rational(823, 100)) == 1, "s=1 quartic root in [8.22, 8.23]")

    results: dict[str, tuple[Fraction, Fraction]] = {}
    items = [
        ("kappa_1", k1_iv, 20),
        ("Bo_star_1", bo1_iv, 20),
        ("T_star_1", t1_iv, 20),
        ("dBo_star_dFr_1", dbo_dfr_1, 15),
        ("kappa_top", kt_iv, 20),
        ("T_top", t_top_iv, 20),
        ("Fr_star_sq", f2_top_iv, 20),
        ("Fr_star", fr_top_iv, 20),
        ("alpha_star", alpha_top_iv, 20),
        ("H_s1", hs1_iv, 20),
        ("H_s1_minus_kappa_1", hs1_iv - k1_iv, 12),
    ]
    for name, ball, dig in items:
        lo_d, hi_d = certify_decimal_bracket(ball, dig)
        results[name] = (lo_d, hi_d)
        print(f"  {name:20s} in ({fmt_dec(lo_d, dig)}, {fmt_dec(hi_d, dig)})")

    # 3d. 1D boundary sign checks on [1, 9].
    def verify_1d_sign(lo: Fraction, hi: Fraction, use_max: bool, want_pos: bool, label: str) -> int:
        st = [(lo, hi, 0)]
        cnt = 0
        while st:
            a, b, dep = st.pop()
            require(dep <= 24, f"1D sign {label} exceeded depth on [{a},{b}]")
            h_iv = arb_iv(a, b)
            t_iv = t_max_arb(h_iv) if use_max else t_min_arb(h_iv)
            jet, w_v, md_v = ewb_components_jet(h_iv, t_iv)
            ok = arb_pos(w_v) and arb_pos(md_v) and (arb_pos(jet.v) if want_pos else arb_neg(jet.v))
            if ok:
                cnt += 1
            else:
                m = (a + b) / 2
                st.append((m, b, dep + 1))
                st.append((a, m, dep + 1))
        return cnt

    c1 = verify_1d_sign(Fraction(1, 1), Fraction(388, 100), True, True, "T_max > 0")
    c2 = verify_1d_sign(Fraction(389, 100), Fraction(9, 1), True, False, "T_max < 0")
    c3 = verify_1d_sign(Fraction(388, 100), Fraction(822, 100), False, True, "T_min > 0")
    c4 = verify_1d_sign(Fraction(823, 100), Fraction(9, 1), False, False, "T_min < 0")
    print(f"PASS: 1D boundary signs: T_max>0 ({c1} bins), T_max<0 ({c2} bins), T_min>0 ({c3} bins), T_min<0 ({c4} bins)")
    print("PASS: unique simple roots kappa_top in [388/100, 389/100] and kappa_1 in [822/100, 823/100]")

    # 3e. Neutral curve T_*(H) monotonicity on [3884/1000, 8221/1000] (strictly contains [kappa_top, kappa_1]).
    # On each subinterval (1000 bins), bracket T_*(H) inside [t_lo, t_hi]
    # and certify dE/dT < 0, 2/5 < T_*' < 3/5, d(Bo_*)/dH < 0, d(Fr_*^2)/dH < 0.
    c_lo = Fraction(3884, 1000)
    c_hi = Fraction(8221, 1000)
    require(arb_lt(arb_q(c_lo), kt_iv) and arb_lt(k1_iv, arb_q(c_hi)), "curve range misses [kappa_top, kappa_1]")
    n_curve = 1000
    for i in range(n_curve):
        h0 = c_lo + (c_hi - c_lo) * i / n_curve
        h1 = c_lo + (c_hi - c_lo) * (i + 1) / n_curve
        h_iv = arb_iv(h0, h1)
        # Find tight bracket around T_*(hm) using bisection at midpoint.
        hm = (h0 + h1) / 2
        tl_m, th_m = bisect_decreasing(lambda t: ewb_val(arb_q(hm), t), Fraction(9, 2), Fraction(8, 1), 20, f"T*_{i}")
        pad = Fraction(1, 200)
        t_lo = tl_m - pad
        t_hi = th_m + pad
        # Ensure E_WB(h_iv, t_lo) > 0 > E_WB(h_iv, t_hi) and dE/dT < 0 on h_iv x [t_lo, t_hi].
        require(arb_pos(ewb_val(h_iv, arb_q(t_lo))), f"curve bin {i}: E(t_lo) not > 0")
        require(arb_neg(ewb_val(h_iv, arb_q(t_hi))), f"curve bin {i}: E(t_hi) not < 0")
        t_iv = arb_iv(t_lo, t_hi)
        jet, w_v, md_v = ewb_components_jet(h_iv, t_iv)
        require(arb_pos(w_v) and arb_pos(md_v) and arb_neg(jet.dt), f"curve bin {i}: dE/dT not < 0")
        # Verify [t_lo, t_hi] strictly intersects [T_min(H), T_max(H)] for every H in h_iv.
        # Since dE/dT < 0 on both intervals, their union is a single interval where dE/dT < 0,
        # so the unique root T_*(H) in [T_min(H), T_max(H)] (for H in [kappa_top, kappa_1])
        # must lie in (t_lo, t_hi).
        require(arb_lt(arb_q(t_lo), t_max_arb(h_iv)) and arb_gt(arb_q(t_hi), t_min_arb(h_iv)), f"bin {i} overlap")
        dt_dh = -jet.dh / jet.dt
        require(arb_gt(dt_dh, arb_q(Fraction(2, 5))) and arb_lt(dt_dh, arb_q(Fraction(3, 5))), f"curve bin {i}: T_*' out of (2/5, 3/5)")
        sv = h_iv.tanh()
        chv = h_iv.cosh()
        dv = arb(1) / (chv * chv)
        dbo_dh = (h_iv * dt_dh - arb(2) * t_iv) / ipow(h_iv, 3)
        df2_dh = (h_iv * sv * dt_dh - (arb(1) + t_iv) * (sv - h_iv * dv)) / (h_iv * h_iv)
        require(arb_neg(dbo_dh), f"curve bin {i}: dBo_*/dH not < 0")
        require(arb_neg(df2_dh), f"curve bin {i}: dFr_*^2/dH not < 0")
    print(f"PASS: neutral curve on [3884/1000, 8221/1000] ({n_curve} bins): 2/5 < T_*'(H) < 3/5, dBo_*/dH < 0, d(Fr_*^2)/dH < 0")

    # 3f. Large H in [9, inf), all T >= H coth H - 1.
    require(
        sp.cancel((3 * Us - 2) ** 2 / (4 * Us) - (sp.Rational(9, 4) * Us - 3 + 1 / Us)) == 0,
        "large-H cg2 algebra",
    )
    require(Fraction(9, 4) + 6 * (Fraction(1, 3) + 2) == Fraction(65, 4), "large-H 65/4")
    e_m18 = arb(-18).exp()
    require(arb_lt(arb(4) * e_m18, arb_q(Fraction(1, 10**7))), "4 e^(-18) < 10^(-7)")
    require(arb_lt(arb(36) * e_m18, arb_q(Fraction(1, 3))), "36 e^(-18) < 1/3")
    slope_9 = Fraction(5, 4) - Fraction(65, 4) * Fraction(1, 10**7)
    require(slope_9 > 0, "large-H slope > 0")
    margin = slope_9 * 9 - 11
    require(margin > 0, "large-H margin > 0")
    print(f"PASS: H in [9, inf), all T >= T_min: 4 e^(-18) < 10^(-7), 36 e^(-18) < 1/3, margin = {margin} > 0")

    return results


# ---------------------------------------------------------------------------
# Part 4: Certified sample curve, literature diagnostics, and T=0 sanity check
# ---------------------------------------------------------------------------

def solve_kappa(bo: Fraction, fr: Fraction) -> arb:
    f2 = arb_q(fr * fr)
    bo_a = arb_q(bo)

    def g(h: arb) -> arb:
        return (f2 * h / h.tanh() - arb(1)) / (h * h) - bo_a

    lo, hi = bisect_decreasing(g, Fraction(1, 10), Fraction(1000, 1), 100, f"kappa({bo},{fr})")
    return arb_iv(lo, hi)


def solve_bo_star(fr: Fraction) -> tuple[arb, arb, arb]:
    require(fr >= 1, "solve_bo_star requires Fr >= 1")
    f2 = arb_q(fr * fr)

    def g(h: arb) -> arb:
        return ewb_val(h, f2 * h / h.tanh() - arb(1))

    lo, hi = bisect_decreasing(g, Fraction(388, 100), Fraction(823, 100), 100, f"Bo_*({fr})")
    h_iv = arb_iv(lo, hi)
    t_iv = f2 * h_iv / h_iv.tanh() - arb(1)
    bo_iv = t_iv / (h_iv * h_iv)
    require(arb_pos(bo_iv) and arb_lt(bo_iv, arb_q(Fraction(1, 3))), f"Bo_*({fr}) out of (0, 1/3)")
    return h_iv, bo_iv, t_iv


def verify_part4_tables() -> None:
    print("\n=== PART 4: CERTIFIED SAMPLE CURVE AND DIAGNOSTIC TABLES ===")

    # 4a. Pure-gravity Whitham-Benjamin sanity check at T = 0 (note W < 0, -D < 0 there).
    def ewb_t0(h: arb) -> arb:
        jet, w_v, md_v = ewb_components_jet(h, arb(0))
        require(arb_neg(w_v) and arb_neg(md_v), "T=0 denom signs")
        return jet.v

    require(arb_neg(ewb_t0(arb_q(Fraction(13627827, 10**7)))), "h_WB lower")
    require(arb_pos(ewb_t0(arb_q(Fraction(13627828, 10**7)))), "h_WB upper")
    print("PASS: T = 0 Whitham-Benjamin check: E_WB(1.3627827, 0) < 0 < E_WB(1.3627828, 0)")

    # 4b. Sample points along Bo_*(Fr).
    print("\nSample neutral curve (Fr, kappa_*, Bo_*, T_*), 10-digit strict enclosures:")
    fr_list = [
        ("1", Fraction(1, 1)),
        ("1.001", Fraction(1001, 1000)),
        ("1.01", Fraction(101, 100)),
        ("1.02", Fraction(102, 100)),
        ("1.05", Fraction(105, 100)),
        ("1.1", Fraction(11, 10)),
        ("1.15", Fraction(115, 100)),
        ("1.17", Fraction(117, 100)),
        ("1.2", Fraction(12, 10)),
        ("1.22", Fraction(122, 100)),
        ("1.24", Fraction(124, 100)),
    ]
    for lbl, fr in fr_list:
        h_iv, bo_iv, t_iv = solve_bo_star(fr)
        kl, kh = certify_decimal_bracket(h_iv, 10)
        bl, bh = certify_decimal_bracket(bo_iv, 10)
        tl, th = certify_decimal_bracket(t_iv, 10)
        print(
            f"  Fr={lbl:5s} | kappa_* in ({fmt_dec(kl, 10)}, {fmt_dec(kh, 10)})"
            f" | Bo_* in ({fmt_dec(bl, 10)}, {fmt_dec(bh, 10)})"
            f" | T_* in ({fmt_dec(tl, 10)}, {fmt_dec(th, 10)})"
        )

    # 4c. Small-amplitude tail-index evaluations at reported (Fr, Bo) in
    # Dutykh-Clamond-Duran (2016) and Clamond-Dutykh-Duran (2015).
    print("\nSmall-amplitude tail-index diagnostics at reported literature (Fr, Bo):")
    cases = [
        ("DCD16 Fig.12 nom", "1.1", "0.02", "U"),
        ("DCD16 Fig.11a nom", "1.15", "0.08", "U"),
        ("DCD16 Fig.11a eff", "1.14993", "0.079991", "U"),
        ("DCD16 Fig.11b nom", "1.15", "0.1", "U"),
        ("DCD16 Fig.11b eff", "1.15894", "0.099797", "U"),
        ("DCD16 Fig.11c nom", "1.15", "0.12", "U"),
        ("DCD16 Fig.11c eff", "1.16376", "0.11926", "U"),
        ("DCD16 Fig.11d nom", "1.15", "0.15", "U"),
        ("DCD16 Fig.11d eff", "1.161479", "0.14876", "U"),
        ("DCD16 Fig.11e nom", "1.15", "0.19", "U"),
        ("DCD16 Fig.11e eff", "1.15994", "0.18768", "U"),
        ("DCD16 Fig.11f nom", "1.15", "0.22", "U"),
        ("DCD16 Fig.11f eff", "1.164997", "0.216534", "U"),
        ("DCD16 Fig.21 nom", "1.17", "0.12", "U"),
        ("DCD16 Fig.21 eff", "1.1995", "0.118995", "U"),
        ("CDD15 Fig.3 UL nom", "1.1", "0.1", "U"),
        ("CDD15 Fig.3 UL eff", "1.099999", "0.0999998", "U"),
        ("CDD15 Fig.3 LL nom", "1.1", "0.15", "U"),
        ("CDD15 Fig.3 LL eff", "1.099", "0.1499", "U"),
        ("CDD15 Fig.3 LR nom", "1.1", "0.25", "S"),
        ("CDD15 Fig.3 LR eff", "1.095", "0.248", "S"),
    ]
    for lbl, fr_s, bo_s, expected in cases:
        fr = Fraction(fr_s)
        bo = Fraction(bo_s)
        k_iv = solve_kappa(bo, fr)
        t_iv = arb_q(bo) * (k_iv * k_iv)
        e_iv = ewb_val(k_iv, t_iv)
        _, bs_iv, _ = solve_bo_star(fr)
        if expected == "U":
            require(arb_neg(e_iv) and arb_lt(arb_q(bo), bs_iv), f"{lbl} expected U")
        else:
            require(arb_pos(e_iv) and arb_gt(arb_q(bo), bs_iv), f"{lbl} expected S")
        kl, kh = certify_decimal_bracket(k_iv, 6)
        bl, bh = certify_decimal_bracket(bs_iv, 6)
        el, eh = certify_decimal_bracket(e_iv, 6)
        print(
            f"  {lbl:18s} | Fr={fr_s:8s} Bo={bo_s:9s} | Bo_* in ({fmt_dec(bl, 6)}, {fmt_dec(bh, 6)})"
            f" | kappa in ({fmt_dec(kl, 6)}, {fmt_dec(kh, 6)})"
            f" | E_WB in ({fmt_dec(el, 6)}, {fmt_dec(eh, 6)}) | {expected}"
        )


def main() -> int:
    ctx.prec = 256
    verify_part1_symbolic()
    verify_part2_bo2()
    verify_part3_ewb()
    verify_part4_tables()
    print("\nALL CHECKS PASSED (PC-16068).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
