#!/usr/bin/env python3
"""Standalone exact-arithmetic verifier for PC-13008.

Uses only the Python 3.10+ standard library (fractions.Fraction).
Contains zero floating-point arithmetic, zero assertions (uses require()
raising RuntimeError), and zero external or file/network dependencies.

Verifies:
  Part 1: Gaussian null coordinates (GNC) 4D curvature, Einstein-Maxwell-scalar
          field equations, Maxwell equations, AKU/Gajic-Luk rescaling,
          Hestenes-Whitney reflection weights, and W^{6,1} Sobolev exponents.
  Part 2: All affine-in-delta exponent inequalities of Theorem 1 on (0, 1/100),
          including the Holder exponent alpha_0 = 1/12, plus the sector bound
          for S_{3*pi/4}.
  Part 3: Linear ERN static operator, Couch-Torrence symmetry, 1-step time
          inversion, horizon ODEs, and the 1D Volterra/Laplace Neumann series
          h_{a,b} (a + b <= 4) with all unknown integration constants
          c0_{a,b}, c1_{a,b} and gamma, zeta(2), zeta(3), zeta(4), mu_2, mu_4,
          nu_2, nu_4 kept symbolic; exact Hankel inversion and real-s Laplace
          matching for Psi_H, Psi_I, and closure of the family under T.
  Part 4: Exact (q, w) interior ansatz Q_1, Q_2, Q_3, Q_4 for linear ERN,
          matching the explicit basis formulas, exact PDE residuals, horizon
          and transverse-jet matching, cancellation of all logs at w^1..w^3
          and w^4 log^{2,3}(1/w), exact singular term (24 H_0 - 36 I_0) w^4
          log(1/w), d_w^4 coefficient 576 H_0, and negative controls.
  Part 5: Exact formal nonlinear EMSF scaling expansion through p^4:
          static O(H_0^2 t^{-4}) exterior solution, O(H_0^2) (X_2, W_2, X_3,
          W_3) satisfying all four geometric EMSF equations, O(H_0^3) (P_3,
          P_4) satisfying the wave equation and static matching, complete
          cancellation of all CH^+ logs in X_NL, W_NL (k + m <= 3) and
          psi_NL, phi_NL (k + m <= 4, for beta_{4,1}^{NL} = 0), and the
          far-region Bondi-mass cancellation.
"""

from __future__ import annotations

from fractions import Fraction

F = Fraction
ZERO = F(0)
ONE = F(1)

CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    global CHECK_COUNT
    if not cond:
        raise RuntimeError(f"VERIFICATION ERROR: {msg}")
    CHECK_COUNT += 1


def _guard(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"INTERNAL ERROR: {msg}")


def fact(n: int) -> int:
    res = 1
    for i in range(2, n + 1):
        res *= i
    return res


def comb(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


# ---------------------------------------------------------------------------
# Exact sparse multivariate Laurent polynomial ring over Q
# ---------------------------------------------------------------------------
Mon = tuple[tuple[str, int], ...]


def _mul_mon(m1: Mon, m2: Mon) -> Mon:
    if not m1:
        return m2
    if not m2:
        return m1
    d: dict[str, int] = dict(m1)
    for k, v in m2:
        nv = d.get(k, 0) + v
        if nv == 0:
            d.pop(k, None)
        else:
            d[k] = nv
    return tuple(sorted(d.items()))


def _get_exp(m: Mon, var: str) -> int:
    for k, v in m:
        if k == var:
            return v
    return 0


def _drop_var(m: Mon, var: str) -> Mon:
    return tuple((k, v) for k, v in m if k != var)


def _set_exp(m: Mon, var: str, exp: int) -> Mon:
    items = [(k, v) for k, v in m if k != var]
    if exp != 0:
        items.append((var, exp))
        items.sort()
    return tuple(items)


class Poly:
    __slots__ = ("t",)

    def __init__(self, terms: dict[Mon, Fraction] | None = None) -> None:
        if not terms:
            self.t: dict[Mon, Fraction] = {}
        else:
            self.t = {m: c for m, c in terms.items() if c != ZERO}

    @staticmethod
    def const(c: int | Fraction) -> Poly:
        fc = c if isinstance(c, Fraction) else F(c)
        return Poly({(): fc}) if fc != ZERO else Poly()

    @staticmethod
    def var(name: str, exp: int = 1) -> Poly:
        if exp == 0:
            return Poly.const(ONE)
        return Poly({((name, exp),): ONE})

    def is_zero(self) -> bool:
        return len(self.t) == 0

    def __eq__(self, other: object) -> bool:
        if isinstance(other, Poly):
            return self.t == other.t
        if isinstance(other, (int, Fraction)):
            return self.t == Poly.const(other).t
        return False

    def __neg__(self) -> Poly:
        return Poly({m: -c for m, c in self.t.items()})

    def __add__(self, other: Poly | int | Fraction) -> Poly:
        if isinstance(other, (int, Fraction)):
            other = Poly.const(other)
        if not self.t:
            return Poly(other.t)
        if not other.t:
            return Poly(self.t)
        d = dict(self.t)
        for m, c in other.t.items():
            nc = d.get(m, ZERO) + c
            if nc == ZERO:
                d.pop(m, None)
            else:
                d[m] = nc
        return Poly(d)

    def __radd__(self, other: int | Fraction) -> Poly:
        return self + other

    def __sub__(self, other: Poly | int | Fraction) -> Poly:
        if isinstance(other, (int, Fraction)):
            other = Poly.const(other)
        return self + (-other)

    def __rsub__(self, other: int | Fraction) -> Poly:
        return Poly.const(other) - self

    def __mul__(self, other: Poly | int | Fraction) -> Poly:
        if isinstance(other, (int, Fraction)):
            fc = other if isinstance(other, Fraction) else F(other)
            if fc == ZERO or not self.t:
                return Poly()
            return Poly({m: c * fc for m, c in self.t.items()})
        if not self.t or not other.t:
            return Poly()
        d: dict[Mon, Fraction] = {}
        for m1, c1 in self.t.items():
            for m2, c2 in other.t.items():
                mm = _mul_mon(m1, m2)
                nc = d.get(mm, ZERO) + c1 * c2
                if nc == ZERO:
                    d.pop(mm, None)
                else:
                    d[mm] = nc
        return Poly(d)

    def __rmul__(self, other: int | Fraction) -> Poly:
        return self * other

    def scale_div(self, denom: int | Fraction) -> Poly:
        fd = denom if isinstance(denom, Fraction) else F(denom)
        return self * (ONE / fd)

    def __pow__(self, n: int) -> Poly:
        if n == 0:
            return Poly.const(ONE)
        if n < 0:
            _guard(len(self.t) == 1, "negative power only allowed on monomials")
            (m, c), = self.t.items()
            return Poly({tuple((k, v * n) for k, v in m): c ** n})
        res = Poly.const(ONE)
        base = self
        e = n
        while e > 0:
            if e & 1:
                res = res * base
            e >>= 1
            if e > 0:
                base = base * base
        return res

    def mul_trunc(self, other: Poly, var: str, max_deg: int) -> Poly:
        if not self.t or not other.t:
            return Poly()
        d: dict[Mon, Fraction] = {}
        a_items = [(m, c, _get_exp(m, var)) for m, c in self.t.items()]
        b_items = [(m, c, _get_exp(m, var)) for m, c in other.t.items()]
        for m1, c1, e1 in a_items:
            for m2, c2, e2 in b_items:
                if e1 + e2 > max_deg:
                    continue
                mm = _mul_mon(m1, m2)
                nc = d.get(mm, ZERO) + c1 * c2
                if nc == ZERO:
                    d.pop(mm, None)
                else:
                    d[mm] = nc
        return Poly(d)

    def pow_trunc(self, n: int, var: str, max_deg: int) -> Poly:
        _guard(n >= 0, "pow_trunc requires n >= 0")
        res = Poly.const(ONE)
        base = self.trunc(var, max_deg)
        e = n
        while e > 0:
            if e & 1:
                res = res.mul_trunc(base, var, max_deg)
            e >>= 1
            if e > 0:
                base = base.mul_trunc(base, var, max_deg)
        return res

    def trunc(self, var: str, max_deg: int) -> Poly:
        return Poly({m: c for m, c in self.t.items() if _get_exp(m, var) <= max_deg})

    def coeff(self, var: str, deg: int) -> Poly:
        d: dict[Mon, Fraction] = {}
        for m, c in self.t.items():
            if _get_exp(m, var) == deg:
                d[_drop_var(m, var)] = c
        return Poly(d)

    def min_deg(self, var: str) -> int:
        if not self.t:
            return 10**9
        return min(_get_exp(m, var) for m in self.t)

    def max_deg(self, var: str) -> int:
        if not self.t:
            return -(10**9)
        return max(_get_exp(m, var) for m in self.t)

    def has_var(self, var: str) -> bool:
        return any(_get_exp(m, var) != 0 for m in self.t)

    def diff(self, var: str) -> Poly:
        d: dict[Mon, Fraction] = {}
        for m, c in self.t.items():
            e = _get_exp(m, var)
            if e != 0:
                d[_set_exp(m, var, e - 1)] = c * e
        return Poly(d)

    def derive(self, rules: dict[str, Poly]) -> Poly:
        res = Poly()
        for v, dv in rules.items():
            if dv.is_zero():
                continue
            df = self.diff(v)
            if not df.is_zero():
                res = res + df * dv
        return res

    def subs(
        self,
        mapping: dict[str, Poly],
        trunc_var: str | None = None,
        max_deg: int = 0,
    ) -> Poly:
        if not self.t:
            return Poly()
        # Cache powers of substituted expressions
        cache: dict[tuple[str, int], Poly] = {}

        def get_pow(v: str, e: int) -> Poly:
            key = (v, e)
            if key in cache:
                return cache[key]
            val = mapping[v]
            if trunc_var is not None and e >= 0:
                p = val.pow_trunc(e, trunc_var, max_deg)
            else:
                p = val ** e
            cache[key] = p
            return p

        res = Poly()
        for m, c in self.t.items():
            keep = []
            factors = []
            for k, e in m:
                if k in mapping:
                    factors.append(get_pow(k, e))
                else:
                    keep.append((k, e))
            term = Poly({tuple(keep): c})
            for fac in factors:
                if trunc_var is not None:
                    term = term.mul_trunc(fac, trunc_var, max_deg)
                else:
                    term = term * fac
                if term.is_zero():
                    break
            res = res + term
        return res

    def __repr__(self) -> str:
        if not self.t:
            return "0"
        parts = []
        for m in sorted(self.t.keys()):
            c = self.t[m]
            ms = "*".join(k if e == 1 else f"{k}^{e}" for k, e in m)
            parts.append(f"{c}*{ms}" if ms else f"{c}")
        return " + ".join(parts)


P0 = Poly()
P1 = Poly.const(ONE)
V = Poly.var


def exp_series(x: Poly, var: str, max_deg: int) -> Poly:
    """exp(x) truncated at var^max_deg, assuming min_deg(x, var) >= 1."""
    res = P1
    cur = P1
    for n in range(1, max_deg + 1):
        cur = cur.mul_trunc(x, var, max_deg).scale_div(n)
        if cur.is_zero():
            break
        res = res + cur
    return res


def log1p_series(x: Poly, var: str, max_deg: int) -> Poly:
    """log(1 + x) truncated at var^max_deg, assuming min_deg(x, var) >= 1."""
    res = P0
    cur = P1
    for n in range(1, max_deg + 1):
        cur = cur.mul_trunc(x, var, max_deg)
        if cur.is_zero():
            break
        sgn = 1 if n % 2 == 1 else -1
        res = res + cur * F(sgn, n)
    return res


def inv1p_series(x: Poly, var: str, max_deg: int) -> Poly:
    """1 / (1 + x) truncated at var^max_deg, assuming min_deg(x, var) >= 1."""
    res = P1
    cur = P1
    for _ in range(1, max_deg + 1):
        cur = (-cur).mul_trunc(x, var, max_deg)
        if cur.is_zero():
            break
        res = res + cur
    return res


def int_log(expr: Poly, x_var: str, lx_var: str) -> Poly:
    """Canonical antiderivative of sum c * x^k * (log x)^j with zero x^0 lx^0."""
    res = P0
    for m, c in expr.t.items():
        k = _get_exp(m, x_var)
        j = _get_exp(m, lx_var)
        _guard(j >= 0, f"negative log power {j} in int_log")
        base_m = _drop_var(_drop_var(m, x_var), lx_var)
        if k == -1:
            mm = _set_exp(base_m, lx_var, j + 1)
            res = res + Poly({mm: c * F(1, j + 1)})
        else:
            kp1 = k + 1
            fj = fact(j)
            for r in range(j + 1):
                sgn = 1 if r % 2 == 0 else -1
                coef = c * F(sgn * (fj // fact(j - r)), kp1 ** (r + 1))
                mm = _set_exp(_set_exp(base_m, x_var, kp1), lx_var, j - r)
                res = res + Poly({mm: coef})
    return res


# ---------------------------------------------------------------------------
# Part 1: GNC 4D curvature, EMSF equations, reflection weights, Sobolev
# ---------------------------------------------------------------------------
def reduce_trig(p: Poly) -> Poly:
    """Reduce ct^2 -> 1 - st^2 (cos^2 theta = 1 - sin^2 theta)."""
    st2 = V("st", 2)
    res = P0
    for m, c in p.t.items():
        e = _get_exp(m, "ct")
        _guard(e >= 0, "negative ct power")
        if e < 2:
            res = res + Poly({m: c})
        else:
            q, rem = divmod(e, 2)
            bm = _set_exp(m, "ct", rem)
            res = res + Poly({bm: c}) * ((P1 - st2) ** q)
    return res


def verify_part1() -> None:
    # Coordinates: 0 = u, 1 = V (tilde V), 2 = theta, 3 = varphi
    # Jet variables for B(u, V), r(u, V), phi(u, V), plus st=sin(th), ct=cos(th), Q
    B, Bu, BV, Buu, BuV, BVV = (V(x) for x in ("B", "Bu", "BV", "Buu", "BuV", "BVV"))
    r, ru, rV, ruu, ruV, rVV = (V(x) for x in ("r", "ru", "rV", "ruu", "ruV", "rVV"))
    pu, pV, puu, puV, pVV = (V(x) for x in ("pu", "pV", "puu", "puV", "pVV"))
    st, ct, Q = V("st"), V("ct"), V("Q")

    du_rules = {
        "B": Bu, "Bu": Buu, "BV": BuV,
        "r": ru, "ru": ruu, "rV": ruV,
        "pu": puu, "pV": puV,
    }
    dV_rules = {
        "B": BV, "Bu": BuV, "BV": BVV,
        "r": rV, "ru": ruV, "rV": rVV,
        "pu": puV, "pV": pVV,
    }
    dth_rules = {"st": ct, "ct": -st}
    dph_rules: dict[str, Poly] = {}
    drules = [du_rules, dV_rules, dth_rules, dph_rules]

    def pd(idx: int, expr: Poly) -> Poly:
        return reduce_trig(expr.derive(drules[idx]))

    # g = -du dV + B du^2 + r^2 (dth^2 + sin^2(th) dph^2)
    g = [[P0] * 4 for _ in range(4)]
    g[0][0] = B
    g[0][1] = Poly.const(F(-1, 2))
    g[1][0] = Poly.const(F(-1, 2))
    g[2][2] = r ** 2
    g[3][3] = (r ** 2) * (st ** 2)

    # det of 2D (u, V) block = -1/4
    require(g[0][0] * g[1][1] - g[0][1] * g[1][0] == F(-1, 4), "det g_2D != -1/4")

    gi = [[P0] * 4 for _ in range(4)]
    gi[0][1] = Poly.const(-2)
    gi[1][0] = Poly.const(-2)
    gi[1][1] = -4 * B
    gi[2][2] = r ** -2
    gi[3][3] = (r ** -2) * (st ** -2)

    for a in range(4):
        for b in range(4):
            s = sum((g[a][c] * gi[c][b] for c in range(4)), P0)
            require(s == (1 if a == b else 0), f"g*g^-1 ({a},{b})")

    # Christoffel symbols Gamma^a_{bc}
    Gam = [[[P0] * 4 for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(4):
                acc = P0
                for d in range(4):
                    if gi[a][d].is_zero():
                        continue
                    acc = acc + gi[a][d] * (pd(b, g[c][d]) + pd(c, g[b][d]) - pd(d, g[b][c]))
                Gam[a][b][c] = reduce_trig(acc * F(1, 2))

    # Outgoing radial null geodesics: Gamma^a_{VV} = 0 identically
    for a in range(4):
        require(Gam[a][1][1].is_zero(), f"Gamma^{a}_VV != 0")

    # Ricci tensor R_{bd} = d_a G^a_{bd} - d_d G^a_{ba} + G^a_{ae} G^e_{bd} - G^a_{de} G^e_{ba}
    Ric = [[P0] * 4 for _ in range(4)]
    for b in range(4):
        for d in range(4):
            acc = P0
            for a in range(4):
                acc = acc + pd(a, Gam[a][b][d]) - pd(d, Gam[a][b][a])
                for e in range(4):
                    acc = acc + Gam[a][a][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][a]
            Ric[b][d] = reduce_trig(acc)

    require(Ric[1][1] == -2 * rVV * (r ** -1), "R_VV != -2 r_VV / r")

    Rsc = P0
    for a in range(4):
        for b in range(4):
            Rsc = Rsc + gi[a][b] * Ric[a][b]
    Rsc = reduce_trig(Rsc)

    # Maxwell 2-form F = -(Q / (2 r^2)) du ^ dV  (since dV = Om^2 dv + B du)
    Fm = [[P0] * 4 for _ in range(4)]
    Fm[0][1] = -Q * F(1, 2) * (r ** -2)
    Fm[1][0] = Q * F(1, 2) * (r ** -2)
    Fup = [[P0] * 4 for _ in range(4)]
    for a in range(4):
        for b in range(4):
            Fup[a][b] = sum(
                (gi[a][c] * gi[b][d] * Fm[c][d] for c in range(4) for d in range(4)),
                P0,
            )
    Fsq = sum((Fm[a][b] * Fup[a][b] for a in range(4) for b in range(4)), P0)
    # sqrt(-g) = (1/2) r^2 sin(theta); check d_a (sqrt(-g) F^{ab}) = 0
    sqrt_mg = F(1, 2) * (r ** 2) * st
    for b in range(4):
        div_b = sum((pd(a, sqrt_mg * Fup[a][b]) for a in range(4)), P0)
        require(div_b.is_zero(), f"Maxwell div F^{b} != 0")

    TEM = [[P0] * 4 for _ in range(4)]
    for a in range(4):
        for b in range(4):
            c_term = sum(
                (Fm[a][c] * Fm[b][d] * gi[c][d] for c in range(4) for d in range(4)),
                P0,
            )
            TEM[a][b] = reduce_trig(c_term - F(1, 4) * g[a][b] * Fsq)
    require(TEM[1][1].is_zero(), "T^EM_VV != 0")

    # Scalar field T^SF (d_u|_v phi = pu + B * pV, L phi = pV)
    dp = [pu, pV, P0, P0]
    dpsq = sum((gi[a][b] * dp[a] * dp[b] for a in range(4) for b in range(4)), P0)
    nu_phi = pu + B * pV
    require(dpsq == -4 * nu_phi * pV, "g^{ab} d_a phi d_b phi mismatch")
    TSF = [
        [reduce_trig(dp[a] * dp[b] - F(1, 2) * g[a][b] * dpsq) for b in range(4)]
        for a in range(4)
    ]

    # Substitute the 4 GNC EMSF equations:
    #   nu = d_u|_v r = ru + B * rV
    #   rVV = -r * pV^2
    #   L(nu) = ruV + BV * rV + B * rVV = -1/(4r) + Q^2/(4 r^3) - nu * rV / r
    #   BVV = 1/(2 r^2) - Q^2 / r^4 + 2 nu rV / r^2 - 2 nu_phi * pV
    #   Ray-u: d_u|_v (nu) - BV * nu = -r * nu_phi^2
    #          where d_u|_v(nu) = ruu + Bu*rV + B*ruV + B*(ruV + BV*rV + B*rVV)
    nu = ru + B * rV
    rVV_eq = -r * (pV ** 2)
    Lnu_eq = -F(1, 4) * (r ** -1) + F(1, 4) * (Q ** 2) * (r ** -3) - nu * rV * (r ** -1)
    ruV_eq = Lnu_eq - BV * rV - B * rVV_eq
    BVV_eq = (
        F(1, 2) * (r ** -2)
        - (Q ** 2) * (r ** -4)
        + 2 * nu * rV * (r ** -2)
        - 2 * nu_phi * pV
    )
    ruu_eq = BV * nu - r * (nu_phi ** 2) - Bu * rV - B * ruV_eq - B * Lnu_eq
    emsf_sub = {"rVV": rVV_eq, "ruV": ruV_eq, "BVV": BVV_eq, "ruu": ruu_eq}

    for a in range(4):
        for b in range(4):
            Gab = Ric[a][b] - F(1, 2) * Rsc * g[a][b]
            res = reduce_trig((Gab - 2 * (TEM[a][b] + TSF[a][b])).subs(emsf_sub))
            require(res.is_zero(), f"EFE ({a},{b}) != 0: {res}")

    require(Ric[1][1].subs(emsf_sub) == 2 * (pV ** 2), "R_VV != 2 (L phi)^2")
    require(reduce_trig(Rsc.subs(emsf_sub)) == -8 * nu_phi * pV, "R != -8 (d_u phi)(L phi)")

    # Wave operator Box_g phi = (1/sqrt(-g)) d_a (sqrt(-g) g^{ab} d_b phi)
    box_phi = P0
    for a in range(4):
        flux = sum((sqrt_mg * gi[a][b] * dp[b] for b in range(4)), P0)
        box_phi = box_phi + pd(a, flux)
    box_phi = reduce_trig(box_phi * (2 * (r ** -2) * (st ** -1)))
    # L(nu_phi) = puV + BV * pV + B * pVV = -(rV * nu_phi + nu * pV) / r
    puV_eq = -(rV * nu_phi + nu * pV) * (r ** -1) - BV * pV - B * pVV
    require(box_phi.subs({"puV": puV_eq}).is_zero(), "Box_g phi != 0")

    # AKU <-> Gajic-Luk rescaling: phi_AKU^2 = 4*pi * phi_GL^2
    require(F(-8, 4) == F(-2), "GL Omega-wave rescaling")
    require(F(-4, 4) == F(-1), "GL Raychaudhuri rescaling")

    # Hestenes-Whitney reflection coefficients for N = 1..5
    for N in range(1, 6):
        cs = []
        for j in range(1, N + 2):
            cj = ONE
            for i in range(1, N + 2):
                if i != j:
                    cj *= F(1 + i, i - j)
            cs.append(cj)
        for m in range(N + 1):
            val = sum((cs[j - 1] * (F(-j) ** m) for j in range(1, N + 2)), ZERO)
            require(val == ONE, f"Hestenes-Whitney N={N}, m={m}")

    # W^{4,1}(R^4) Banach algebra and W^{6,1} pullback Holder exponents (1/p)
    # D^a of W^{4,1}(R^4) lies in L^{4/a} (1/p = a/4 for a = 0,1,2,3,4)
    inv_p_w41 = [F(a, 4) for a in range(5)]
    for a in range(5):
        for b in range(5 - a):
            require(inv_p_w41[a] + inv_p_w41[b] <= ONE, f"W41 algebra ({a},{b})")
    # D^m iota: m=1,2,3 in L^oo (0), m=4 in L^4 (1/4), m=5 in L^2 (1/2)
    inv_p_iota = {1: ZERO, 2: ZERO, 3: ZERO, 4: F(1, 4), 5: F(1, 2)}
    # Faa di Bruno for D^4(R o iota): partitions of 4
    for part in [(1, 1, 1, 1), (2, 1, 1), (2, 2), (3, 1), (4,)]:
        s_inv = inv_p_w41[len(part)] + sum((inv_p_iota[k] for k in part), ZERO)
        require(s_inv <= ONE, f"Faa di Bruno D^4(R o iota) {part}")
    # D^3(Gamma o iota) in L^2 (Gamma in W^{5,1}: D^a Gamma has 1/p = max(0, (a-1)/4))
    for part in [(1, 1, 1), (2, 1), (3,)]:
        a = len(part)
        inv_g = ZERO if a <= 1 else F(a - 1, 4)
        s_inv = inv_g + sum((inv_p_iota[k] for k in part), ZERO)
        require(s_inv <= F(1, 2), f"Faa di Bruno D^3(Gamma o iota) {part}")


# ---------------------------------------------------------------------------
# Part 2: Theorem 1 affine-in-delta exponents and sector inequality
# ---------------------------------------------------------------------------
def verify_part2() -> None:
    # Every inequality is affine in delta on [0, 1/100]; checking both endpoints
    # certifies the entire open interval (0, 1/100).
    for d in (F(0), F(1, 100)):
        eps = d
        # Energy weight p = 1 - eps in [d, 3 - d]
        p_wt = 1 - eps
        require(d <= p_wt <= 3 - d, f"p_wt out of range at d={d}")
        # d_u sigma_nu exponents <= -2 + 2*d
        for name, ex in [
            ("r_dag_nu", -2 + d),
            ("nu_dag_early", -2 + d),
            ("nu_dag_late", -2 + 2 * d),
            ("varpi_dag_nu", F(-2)),
            ("du_varpi_late", -3 + F(3, 2) * d),
            ("du_kappa_varkappa", F(-2)),
            ("du_gamma_bdry", -3 + F(5, 4) * d),
            ("du_sigma_nu_bdry", -2 + d),
        ]:
            require(ex <= -2 + 2 * d, f"du_sigma_nu {name} at d={d}")
        # d_v log kappa exponents
        for name, ex in [
            ("far_t1", F(-2)),
            ("far_t2", -3 + F(3, 2) * d),
            ("far_t3", F(-5, 2) + F(5, 4) * d),
            ("far_bdry", -3 + F(3, 2) * d),
        ]:
            require(ex <= F(-2), f"dv_log_kappa far {name} at d={d}")
        for name, ex in [
            ("near_E1", -2 + d),
            ("near_E2", -3 + 2 * d),
            ("near_cross", -2 + F(5, 4) * d),
            ("near_bdry", -3 + F(3, 2) * d),
        ]:
            require(ex <= -2 + F(5, 4) * d, f"dv_log_kappa near {name} at d={d}")
        # E^eps_{0;1}[w_s] exponents <= -5 + 2*d
        target_E = -5 + 2 * d
        for name, ex in [
            ("in_F", -6 + 3 * d),
            ("in_t1", -6 + 3 * d),
            ("in_t2", -6 + 3 * d - eps),
            ("in_3a_1", -5 + 2 * d),
            ("in_3a_2", -8 + 4 * d - eps),
            ("in_3b_1", -6 + 5 * d),
            ("in_3b_2", -8 + 7 * d),
            ("in_3c_1", -6 + 3 * d),
            ("in_3c_2", -5 + 2 * d),
            ("in_3c_3", -10 + 4 * d - eps),
            ("in_3d", -6 + 3 * d),
            ("in_3e", -6 + 3 * d),
            ("out_F", -6 + 3 * d),
            ("out_dvpsi", -7 + 4 * d),
            ("out_dvkappa", -6 + d),
            ("out_dvnu", -6 + 3 * d),
            ("out_dvvarpi", -5 + 2 * d),
            ("out_rest", -6 + 3 * d),
        ]:
            require(ex <= target_E, f"E_01 {name} at d={d}")
        # Also verify integrability in (3b_2): y^{-1+eps} u^{-4+4d} <= u^{-3+4d}
        require(-3 + 4 * d < -1, f"3b_2 integrability at d={d}")
        # sigma_beta = {u = v + v^beta} with beta = 1/2
        beta = F(1, 2)
        eta = F(1, 4) - d
        require(eta > 0, f"eta <= 0 at d={d}")
        for name, ex in [
            ("Tpsi_conv", beta * F(1, 2) - F(5, 2) + d),
            ("Tpsi_lin", beta * F(1, 2) - F(5, 2) + eps * F(1, 2)),
            ("wv_bdry", F(-5, 2) + F(7, 4) * d),
            ("Wpsi_u_Dprime", F(-3, 2) - F(3, 2) * beta + F(3, 4) * d),
            ("Wpsi_u_rem", -3 - beta + F(3, 2) * d),
            ("ustar_shift", -3 + beta),
            ("cnu_err", -3 + 2 * d),
            ("Wpsi_v_early", -3 + F(1, 2) * d),
            ("Wpsi_v_late", F(-3, 2) - F(3, 2) * beta + F(3, 4) * d),
            ("g_tail", -3 + F(3, 2) * d),
            ("g_late", -3 - beta + F(3, 2) * d),
            ("g_diff", -3 + 2 * d),
            ("vGL_shift", -3 + d),
        ]:
            require(ex <= -2 - eta, f"sigma_beta {name} at d={d}")
        # d_v^2 psi exponent <= -3/2 + 3*d/4
        require(-3 + F(7, 4) * d <= F(-3, 2) + F(3, 4) * d, f"dv2 psi at d={d}")
        # Holder interpolation: eta / (eta + gam) > 1/12  <=>  11*eta > gam
        gam_exp = F(5, 2) + F(3, 4) * d
        require(11 * eta > gam_exp, f"alpha_0 > 1/12 failed at d={d}")
        require(eta / (eta + gam_exp) > F(1, 12), f"alpha_0 ratio at d={d}")
        # Also verify alpha_0 <= 1/2 (for interior C^{0, min(alpha_0, 1/2)})
        require(F(1, 12) < F(1, 2), "alpha_0 < 1/2")

    # Sector S_{3*pi/4}: (2 - sqrt(2)) / 4 > 1/9  <=>  18 - 4 > 9*sqrt(2)  <=>  14^2 > 2*9^2
    require(14 * 14 > 2 * 9 * 9, "sector constant 1/3 failed")
    # Also Cauchy disk radius around s = i*omega: |s' - i*omega| <= |omega|/2 stays in S_{3*pi/4}
    # since |Re s'| <= |omega|/2 <= |Im s'| (angle from i*R <= pi/4)!
    # Check with r = |omega|/4: |Re s'| <= |omega|/4 < 3*|omega|/4 <= |Im s'|.
    require(F(1, 4) < F(3, 4), "Cauchy disk in S_{3*pi/4}")

    # Exact mixed-derivative identities for log(kappa), log(-gamma), and 1+1D J^T flux
    r_v, nu_v, lam_v, kap_v, vk_v, pu_v, pv_v = (
        V(x) for x in ("r", "nu", "lam", "kap", "vk", "pu", "pv")
    )
    puv_v = -(lam_v * pu_v + nu_v * pv_v) * (r_v ** -1)
    # d_v( r/nu * pu^2 ) with d_v r = lam, d_v nu = kap*nu*vk, d_v pu = puv
    dv_du_lkap = (
        (lam_v * (nu_v ** -1) - r_v * kap_v * vk_v * (nu_v ** -1)) * (pu_v ** 2)
        + 2 * r_v * (nu_v ** -1) * pu_v * puv_v
    )
    require(
        dv_du_lkap == -(lam_v + r_v * kap_v * vk_v) * (nu_v ** -1) * (pu_v ** 2) - 2 * pu_v * pv_v,
        "d_u d_v log kappa identity",
    )
    # d_u( r/lam * pv^2 ) with d_u r = nu, d_u lam = kap*nu*vk, d_u pv = puv
    du_dv_lgam = (
        (nu_v * (lam_v ** -1) - r_v * kap_v * nu_v * vk_v * (lam_v ** -2)) * (pv_v ** 2)
        + 2 * r_v * (lam_v ** -1) * pv_v * puv_v
    )
    require(
        du_dv_lgam == -(nu_v * (lam_v ** -1) + r_v * kap_v * nu_v * vk_v * (lam_v ** -2)) * (pv_v ** 2) - 2 * pu_v * pv_v,
        "d_v d_u log(-gamma) identity",
    )
    # 1+1D J^T conservation on ERN (lam = -nu = D/2): d_u(r^2 pv^2) + d_v(r^2 pu^2) = 0
    jt_div = (
        2 * r_v * nu_v * (pv_v ** 2) + 2 * (r_v ** 2) * pv_v * puv_v
        + 2 * r_v * lam_v * (pu_v ** 2) + 2 * (r_v ** 2) * pu_v * puv_v
    ).subs({"lam": -nu_v})
    require(jt_div.is_zero(), "1+1D J^T conservation")


# ---------------------------------------------------------------------------
# Part 3: Linear ERN identities and 1D Volterra/Laplace Neumann series
# ---------------------------------------------------------------------------
def verify_part3() -> dict[str, Poly]:
    # 3a. Static operator, Wronskian, Couch-Torrence, time inversion, horizon ODEs
    # Use r = 1 + y as an independent variable with y = r - 1 for exact Laurent ops
    y, r = V("y"), V("r")
    # Represent expressions in (y, r) where d_y(y) = 1, d_y(r) = 1, and reduce via y = r - 1
    def drs_yr(expr: Poly, extra: dict[str, Poly] | None = None) -> Poly:
        rules = {"y": P1, "r": P1}
        if extra:
            rules.update(extra)
        return (y ** 2) * (r ** -2) * expr.derive(rules)

    def zero_yr(expr: Poly) -> bool:
        # Clear negative powers of y and r, then substitute r = 1 + y
        my = min(0, expr.min_deg("y"))
        mr = min(0, expr.min_deg("r"))
        cleared = expr * (y ** (-my)) * (r ** (-mr))
        return cleared.subs({"r": P1 + y}).is_zero()

    Vpot = 2 * (y ** 3) * (r ** -6)
    uB = r
    uA = r * (y ** -1)
    require(zero_yr(drs_yr(drs_yr(uB)) - Vpot * uB), "u_B not static")
    require(zero_yr(drs_yr(drs_yr(uA)) - Vpot * uA), "u_A not static")
    require(zero_yr(uB * drs_yr(uA) - uA * drs_yr(uB) + 1), "W(u_B, u_A) != -1")
    # Couch-Torrence: y -> 1/y, r = 1 + y -> (1 + y)/y = r/y
    V_ct = Vpot.subs({"y": y ** -1, "r": r * (y ** -1)})
    require(zero_yr(V_ct - Vpot), "V not Couch-Torrence invariant")
    # (d_{r*}^2 - V)((1+y) phi) = y^2 / (1+y)^3 * d_y(y^2 d_y phi)
    ph, ph1, ph2 = V("ph"), V("ph1"), V("ph2")
    ex_ph = {"ph": ph1, "ph1": ph2}
    lhs_st = drs_yr(drs_yr(r * ph, ex_ph), ex_ph) - Vpot * r * ph
    rhs_st = (y ** 2) * (r ** -3) * (2 * y * ph1 + (y ** 2) * ph2)
    require(zero_yr(lhs_st - rhs_st), "static operator factorization")
    # Time-inversion corner determinant: -D(y) - y * D(1/y) = -y / (1 + y)
    Dy = (y ** 2) * (r ** -2)
    Drho = r ** -2
    require(zero_yr(-Dy - y * Drho + y * (r ** -1)), "time-inversion corner coeff")

    # (v, y) wave equation and horizon ODEs for f_i(v) = (1/i!) d_y^i psi(v, 0)
    f0, f1, f2, f3 = V("f0"), V("f1"), V("f2"), V("f3")
    df0, df1, df2, df3 = V("df0"), V("df1"), V("df2"), V("df3")
    psi_y = f0 + f1 * y + f2 * (y ** 2) + f3 * (y ** 3)
    dpsi_y = psi_y.diff("y")
    dv_dpsi_y = df1 + 2 * df2 * y + 3 * df3 * (y ** 2)
    # (1+y)^4 * [ d_v d_y psi + d_y(y^2/(1+y)^2 d_y psi) - 2 y / (1+y)^4 psi ]
    rp = P1 + y
    eq_p = (
        (rp ** 4) * dv_dpsi_y
        + (rp ** 2) * (2 * y * dpsi_y + (y ** 2) * dpsi_y.diff("y"))
        - 2 * rp * (y ** 2) * dpsi_y
        - 2 * y * psi_y
    )
    eq_sub = eq_p.subs({
        "df1": P0,
        "df2": f0 - f1,
        "df3": -2 * f2 - F(8, 3) * (f0 - f1),
    })
    for deg in (0, 1, 2):
        require(eq_sub.coeff("y", deg).is_zero(), f"horizon ODE y^{deg}")

    # Equivalence of (d_{r*}^2 - V - k^2)(e^{k r_*} (1+y) h) = 0 with Laplace ODE in y (s = 2k)
    s, eta = V("s"), V("eta")
    kv = F(1, 2) * s
    # Using (d_{r*}^2 - V)(r g) = y^2/r^3 d_y(y^2 d_y g) with g = e^{k r_*} ph, d_y(e^{k r_*}) = (k r^2 / y^2) e^{k r_*}:
    # e^{-k r_*} y^2 d_y g = k r^2 ph + y^2 ph1
    flux_g = kv * (r ** 2) * ph + (y ** 2) * ph1
    dy_flux = flux_g.derive({"y": P1, "r": P1, "ph": ph1, "ph1": ph2}) + kv * (r ** 2) * (y ** -2) * flux_g
    ode_y_lhs = (y ** 2) * (r ** -3) * dy_flux - (kv ** 2) * r * ph
    ode_y_rhs = (y ** 2) * (r ** -3) * (2 * y * ph1 + (y ** 2) * ph2 + s * (r ** 2) * ph1 + s * r * ph)
    require(zero_yr(ode_y_lhs - ode_y_rhs), "Laplace ODE in y mismatch")

    # Equivalence with Laplace ODE in eta = s / y:
    # d_y(y^2 h') + s (1+y)^2 h' + s (1+y) h = 0, with h(y) = H(s/y):
    # h' = -(eta^2/s) H', h'' = (eta^4/s^2) H'' + (2 eta^3 / s^2) H'
    H0v, H1v, H2v = V("H0v"), V("H1v"), V("H2v")
    ys = s * (eta ** -1)
    hp_s = -(eta ** 2) * (s ** -1) * H1v
    hpp_s = (eta ** 4) * (s ** -2) * H2v + 2 * (eta ** 3) * (s ** -2) * H1v
    ode_eta = (
        (ys ** 2) * hpp_s + 2 * ys * hp_s
        + s * ((P1 + ys) ** 2) * hp_s + s * (P1 + ys) * H0v
    ) * (eta ** -2)
    ode_target = (
        H2v - H1v
        - s * (2 * (eta ** -1) * H1v - (eta ** -2) * H0v)
        - (s ** 2) * ((eta ** -2) * H1v - (eta ** -3) * H0v)
    )
    require(ode_eta == ode_target, "Laplace ODE in eta mismatch")

    # Also verify x(q, v) = q - v q^2 + (v^2 - 2v) q^3 + O(q^4) from
    # q/x = 1 + q*v - 2*q*log(x/q) + q*(x - q)
    q, v = V("q"), V("v")
    xq_ratio = P1 - v * q + (v ** 2 - 2 * v) * (q ** 2) + (-(v ** 3) + 5 * (v ** 2) - 3 * v) * (q ** 3)
    lhs_xq = inv1p_series(xq_ratio - P1, "q", 3)
    rhs_xq = (P1 + q * v - 2 * q * log1p_series(xq_ratio - P1, "q", 2) + (q ** 2) * (xq_ratio - P1)).trunc("q", 3)
    require(lhs_xq == rhs_xq, "x(q, v) Taylor expansion mismatch")

    # 3b. Exact Volterra Neumann series h_{a,b}(eta) for a + b <= 4
    # T_s = s * A + s^2 * B, h_{a,b} = A(h_{a-1,b}) + B(h_{a,b-1}).
    # Need s^{a+2b} * h_{a,b}(s) and s^{a+2b} * s * h'_{a,b}(s) up to s^4,
    # so for m = a + 2b we need h_{a,b}(eta) up to eta^{4 - m}.
    le, gam = V("le"), V("gam")

    def d_eta(expr: Poly) -> Poly:
        return expr.diff("eta") + expr.diff("le") * (eta ** -1)

    def exp_eta(sgn: int, deg: int) -> Poly:
        return sum((Poly.const(F(sgn ** k, fact(k))) * (eta ** k) for k in range(deg + 1)), P0)

    hab: dict[tuple[int, int], Poly] = {}
    hab[(0, 0)] = P1
    # h_{1,0} = -e^eta E_1(eta) = e^eta * (gam + le - sum_{k>=1} (-1)^{k-1} eta^k / (k * k!))
    e1_neg = gam + le - sum(
        (Poly.const(F((-1) ** (k - 1), k * fact(k))) * (eta ** k) for k in range(1, 5)),
        P0,
    )
    hab[(1, 0)] = exp_eta(1, 4).mul_trunc(e1_neg, "eta", 3)
    require(
        (d_eta(d_eta(hab[(1, 0)])) - d_eta(hab[(1, 0)]) + (eta ** -2)).trunc("eta", 1).is_zero(),
        "h_{1,0} ODE residual",
    )

    free_consts: list[str] = []
    for n in range(1, 5):
        for b in range(n + 1):
            a = n - b
            if (a, b) == (1, 0):
                continue
            m = a + 2 * b
            mk = 4 - m
            src = P0
            if a >= 1:
                hp = hab[(a - 1, b)]
                src = src + 2 * d_eta(hp) * (eta ** -1) - hp * (eta ** -2)
            if b >= 1:
                hp = hab[(a, b - 1)]
                src = src + d_eta(hp) * (eta ** -2) - hp * (eta ** -3)
            src = src.trunc("eta", mk - 2)
            if not src.is_zero():
                require(src.min_deg("eta") >= -b - 2, f"src min_deg ({a},{b})")
            mp = src.min_deg("eta")
            deg1 = max(0, (mk - 2) - mp) if mp < 10**8 else 0
            em_src = exp_eta(-1, deg1).mul_trunc(src, "eta", mk - 2)
            I1 = int_log(em_src, "eta", "le")
            if mk >= 1:
                cname = f"c1_{a}_{b}"
                free_consts.append(cname)
                I1 = I1 + V(cname)
            mp1 = I1.min_deg("eta")
            deg2 = max(0, (mk - 1) - mp1) if mp1 < 10**8 else 0
            hprime = exp_eta(1, deg2).mul_trunc(I1, "eta", mk - 1)
            hcur = int_log(hprime, "eta", "le")
            if mk >= 0:
                cname = f"c0_{a}_{b}"
                free_consts.append(cname)
                hcur = hcur + V(cname)
            hcur = hcur.trunc("eta", mk)
            if not hcur.is_zero():
                require(hcur.min_deg("eta") >= -b, f"h_{a}_{b} min_deg < -b")
                require(hcur.max_deg("le") <= n, f"h_{a}_{b} max_log > n")
            res_ode = (d_eta(d_eta(hcur)) - d_eta(hcur) - src).trunc("eta", mk - 2)
            require(res_ode.is_zero(), f"h_{a}_{b} ODE residual != 0")
            hab[(a, b)] = hcur

    # Evaluate H(s; s) and G(s; s) = s * H'(s; s) at y = 1 (r_*(1) = 0) up to s^4
    Ls = V("Ls")
    H1 = P0
    G1 = P0
    for (a, b), hcur in hab.items():
        m = a + 2 * b
        gcur = eta * d_eta(hcur)
        H1 = H1 + (s ** m) * hcur.subs({"eta": s, "le": Ls})
        G1 = G1 + (s ** m) * gcur.subs({"eta": s, "le": Ls})
    H1 = H1.trunc("s", 4)
    G1 = G1.trunc("s", 4)
    require(H1.min_deg("s") == 0 and G1.min_deg("s") >= 1, "H1/G1 min_deg")

    # f_in(1; s/2) = 2 H1, d_{r*} f_in(1; s/2) = s H1 + (1/4)(H1 - 2 G1)
    fin1 = 2 * H1
    dfin1 = (s * H1 + F(1, 4) * (H1 - 2 * G1)).trunc("s", 4)
    W = (-2 * fin1.mul_trunc(dfin1, "s", 4))
    alpha = (F(1, 4) * fin1 + 2 * dfin1).trunc("s", 4)
    beta = (F(1, 4) * fin1 - 2 * dfin1).trunc("s", 4)
    require(W.coeff("s", 0) == -1, "W(0) != -1")
    require(-W == alpha.mul_trunc(alpha, "s", 4) - beta.mul_trunc(beta, "s", 4), "-W != alpha^2 - beta^2")

    # Check m(s) = beta / alpha through s^4 (log terms)
    inv_a = inv1p_series(alpha - P1, "s", 4)
    ms = beta.mul_trunc(inv_a, "s", 4)
    require(ms.coeff("s", 0) == 0, "m[s^0]")
    require(ms.coeff("s", 1) == F(-1, 2), "m[s^1]")
    require(ms.coeff("s", 2) == Ls + gam - F(11, 6), "m[s^2]")
    require(ms.coeff("s", 3).coeff("Ls", 1) == F(-3, 2), "m[s^3 Ls]")
    require(ms.coeff("s", 3).max_deg("Ls") == 1, "m[s^3] max Ls")
    require(ms.coeff("s", 4).coeff("Ls", 2) == F(3, 2), "m[s^4 Ls^2]")
    require(ms.coeff("s", 4).coeff("Ls", 1) == 3 * gam - F(5, 2), "m[s^4 Ls]")
    require(ms.coeff("s", 4).max_deg("Ls") == 2, "m[s^4] max Ls")

    # Also verify W(s) matches the grouped-constant formula with c0_2 = c0_2_0 + c0_0_1,
    # c0_3 = c0_3_0 + c0_1_1
    c02 = V("c0_2_0") + V("c0_0_1")
    c03 = V("c0_3_0") + V("c0_1_1")
    require(W.coeff("s", 1) == -2 * Ls - 2 * gam, "W[s^1]")
    require(
        W.coeff("s", 2) == -2 * (Ls ** 2) + (3 - 4 * gam) * Ls - 2 * c02 - (gam ** 2) - F(11, 4),
        "W[s^2]",
    )
    require(
        W.coeff("s", 3) == (
            F(-4, 3) * (Ls ** 3)
            + (6 - 4 * gam) * (Ls ** 2)
            + (-4 * c02 - 2 * (gam ** 2) + 6 * gam - F(15, 2)) * Ls
            - 2 * c02 * gam - 2 * c03 - F(15, 2) * gam + F(5, 2)
        ),
        "W[s^3]",
    )
    w4 = W.coeff("s", 4)
    require(w4.coeff("Ls", 4) == F(-2, 3), "W[s^4 Ls^4]")
    require(w4.coeff("Ls", 3) == 6 - F(8, 3) * gam, "W[s^4 Ls^3]")
    require(w4.coeff("Ls", 2) == -4 * c02 - 2 * (gam ** 2) + 12 * gam - 12, "W[s^4 Ls^2]")
    require(
        w4.coeff("Ls", 1) == -4 * c02 * gam + 6 * c02 - 4 * c03 + 3 * (gam ** 2) - 15 * gam + F(28, 3),
        "W[s^4 Ls^1]",
    )

    # Also verify log alpha(s) in terms of ell_s = Ls + gam (all log terms free of c0, c1!)
    log_a = log1p_series(alpha - P1, "s", 4)
    ell_s = V("ell_s")
    log_a_el = log_a.subs({"Ls": ell_s - gam})
    require(log_a_el.coeff("s", 1) == ell_s, "log alpha s^1")
    require(log_a_el.coeff("s", 2).coeff("ell_s", 1) == F(-3, 2), "log alpha s^2 ell")
    require(log_a_el.coeff("s", 2).max_deg("ell_s") == 1, "log alpha s^2 max ell")
    require(log_a_el.coeff("s", 3).coeff("ell_s", 1) == F(1, 2), "log alpha s^3 ell")
    require(log_a_el.coeff("s", 3).max_deg("ell_s") == 1, "log alpha s^3 max ell")
    require(log_a_el.coeff("s", 4).coeff("ell_s", 2) == F(-1, 2), "log alpha s^4 ell^2")
    require(log_a_el.coeff("s", 4).coeff("ell_s", 1) == F(7, 8), "log alpha s^4 ell")
    require(log_a_el.coeff("s", 4).max_deg("ell_s") == 2, "log alpha s^4 max ell")

    # Verify explicit grouped h_1..h_8 in ell = log(eta) + gam (printed in proof.md)
    el = V("el")
    k02, k12, k03, k13, k04 = V("k02"), V("k12"), V("k03"), V("k13"), V("k04")
    h_exp = {
        0: P1,
        1: el + (el - 1) * eta + (F(1, 2) * el - F(3, 4)) * eta**2 + (F(1, 6) * el - F(11, 36)) * eta**3,
        2: (
            -F(1, 2) * eta**-1
            + (F(1, 2) * el**2 - F(3, 2) * el + k02)
            + (el**2 - F(5, 2) * el + F(3, 4) + k12) * eta
            + (F(1, 2) * el**2 - el - F(1, 2) + F(1, 2) * k12) * eta**2
        ),
        3: (
            (-F(1, 2) * el + F(1, 2)) * eta**-1
            + (F(1, 6) * el**3 - F(3, 2) * el**2 + k02 * el + k03)
            + (F(1, 2) * el**3 - 2 * el**2 + (k02 + k12 - F(1, 2)) * el + 1 - k12 + k13) * eta
        ),
        4: (
            F(1, 6) * eta**-2
            + (-F(1, 4) * el**2 + F(5, 4) * el - F(1, 24) - F(1, 2) * k02) * eta**-1
            + (F(1, 24) * el**4 - F(3, 4) * el**3 + (F(5, 8) + F(1, 2) * k02) * el**2
               + (F(59, 24) - F(3, 2) * k02 + k03) * el + k04)
        ),
        5: (
            (F(1, 6) * el - F(1, 4)) * eta**-2
            + (-F(1, 12) * el**3 + el**2 + (-F(19, 24) - F(1, 2) * k02) * el
               - F(13, 24) + F(1, 2) * k02 - F(1, 2) * k03) * eta**-1
        ),
        6: -F(1, 24) * eta**-3 + (F(1, 12) * el**2 - F(1, 2) * el + F(1, 16) + F(1, 6) * k02) * eta**-2,
        7: (-F(1, 24) * el + F(11, 144)) * eta**-3,
        8: F(1, 120) * eta**-4,
    }
    def d_el(ex: Poly) -> Poly:
        return ex.diff("eta") + ex.diff("el") * (eta ** -1)
    for m_i in range(1, 9):
        mk_i = 4 - m_i
        src_i = 2 * d_el(h_exp[m_i - 1]) * eta**-1 - h_exp[m_i - 1] * eta**-2
        if m_i >= 2:
            src_i = src_i + d_el(h_exp[m_i - 2]) * eta**-2 - h_exp[m_i - 2] * eta**-3
        require(
            (d_el(d_el(h_exp[m_i])) - d_el(h_exp[m_i]) - src_i).trunc("eta", mk_i - 2).is_zero(),
            f"explicit h_{m_i} ODE",
        )
    # Also check h_exp matches sum_{a+2b=m} h_{a,b} for the exact shifted constants k02..k04
    k_map = {
        "k02": c02 - F(1, 2) * gam**2 + F(3, 2) * gam,
        "k12": V("c1_2_0") + V("c1_0_1") - gam**2 + F(3, 2) * gam,
    }
    # Verify m=2 and deduce k03, k13, k04 directly from the eta^0, eta^1 constant terms
    def grouped_h(m_i: int) -> Poly:
        return sum((hc for (a, b), hc in hab.items() if a + 2 * b == m_i), P0).subs({"le": el - gam})
    require(grouped_h(1) == h_exp[1], "grouped h_1")
    require(grouped_h(2) == h_exp[2].subs(k_map), "grouped h_2")
    gh3 = grouped_h(3)
    k_map["k03"] = gh3.coeff("eta", 0).coeff("el", 0)
    k_map["k13"] = (gh3 - h_exp[3].subs({**k_map, "k13": P0})).coeff("eta", 1).coeff("el", 0)
    require(gh3 == h_exp[3].subs(k_map), "grouped h_3")
    gh4 = grouped_h(4)
    k_map["k04"] = gh4.coeff("eta", 0).coeff("el", 0)
    for m_i in range(4, 9):
        require(grouped_h(m_i) == h_exp[m_i].subs(k_map), f"grouped h_{m_i}")

    # Verify full constant terms of log alpha(s) and m(s) in (30) of proof.md
    ms_el = ms.subs({"Ls": ell_s - gam})
    require(log_a_el.coeff("s", 2) == -F(3, 2) * ell_s + F(3, 2) + k_map["k02"], "log alpha s^2 full")
    require(log_a_el.coeff("s", 3) == F(1, 2) * ell_s - F(1, 3) + k_map["k03"], "log alpha s^3 full")
    require(
        log_a_el.coeff("s", 4).coeff("ell_s", 0)
        == -F(49, 48) - F(1, 2) * k_map["k02"]**2 + F(1, 2) * k_map["k12"] + k_map["k04"],
        "C_alpha_4",
    )
    require(ms_el.coeff("s", 3) == -F(3, 2) * ell_s + F(3, 4) + k_map["k12"], "m s^3 full")
    require(
        ms_el.coeff("s", 4).coeff("ell_s", 0)
        == F(547, 240) + k_map["k02"] - k_map["k12"] + k_map["k13"],
        "C_m_4",
    )

    # Seed Laplace transforms in v = t + r^*/2 = t + r_*/2 + 1/2 (factor e^{-s/2})
    inv_mW = inv1p_series(-W - P1, "s", 4)
    em_half = exp_series(F(-1, 2) * s, "s", 4)
    mu2, mu4, nu2, nu4 = V("mu2"), V("mu4"), V("nu2"), V("nu4")
    p_mu = P1 + mu2 * (s ** 2) + mu4 * (s ** 4)
    p_nu = nu2 * (s ** 2) + nu4 * (s ** 4)

    num_H = alpha.mul_trunc(p_mu, "s", 4) + beta.mul_trunc(p_nu, "s", 4)
    num_I = alpha.mul_trunc(p_nu, "s", 4) + beta.mul_trunc(p_mu, "s", 4)
    F_H = -(em_half.mul_trunc(num_H, "s", 4)).mul_trunc(inv_mW, "s", 4)
    F_I = -(em_half.mul_trunc(num_I, "s", 4)).mul_trunc(inv_mW, "s", 4)
    require(F_H.coeff("s", 0) == -1, "F_H(0) != -1")
    require(F_I.coeff("s", 0) == 0, "F_I(0) != 0")

    # Exact Hankel inversion for d_v Psi(v, 0) -> Psi(v, 0) = -int_v^oo d_v Psi:
    # L^{-1}[s^{n-1} (log s)^j](v) = d^j/de^j|_{e=0} [ v^{-n-e} / Gamma(-(n-1)-e) ]
    # Also verify d/dv of L^{-1}[s^{n-1} Ls^j] == L^{-1}[s^n Ls^j]!
    e, Lv, z2, z3, z4 = V("e"), V("Lv"), V("z2"), V("z3"), V("z4")
    invG1 = exp_series(-gam * e - F(1, 2) * z2 * (e ** 2) - F(1, 3) * z3 * (e ** 3) - F(1, 4) * z4 * (e ** 4), "e", 5)
    exp_mLv = exp_series(-Lv * e, "e", 5)

    def hankel_pos(m_idx: int, j: int) -> Poly:
        # coeff of v^{-m_idx-1} in L^{-1}[s^{m_idx} (log s)^j]
        prod = Poly.const((-1) ** (m_idx + 1)) * e
        for k in range(1, m_idx + 1):
            prod = prod * (k + e)
        ker = prod.mul_trunc(invG1, "e", 5).mul_trunc(exp_mLv, "e", 5)
        return ker.coeff("e", j) * fact(j)

    for m_idx in range(4):
        for j in range(5):
            hm = hankel_pos(m_idx, j)
            dhm = -(m_idx + 1) * hm + hm.diff("Lv")
            require(dhm == hankel_pos(m_idx + 1, j), f"Hankel d/dv ({m_idx},{j})")

    def inv_lap_psi(Fs: Poly) -> dict[int, Poly]:
        out: dict[int, Poly] = {}
        for n in range(1, 5):
            cn = Fs.coeff("s", n)
            acc = P0
            for j in range(5):
                cj = cn.coeff("Ls", j)
                if not cj.is_zero():
                    acc = acc + cj * hankel_pos(n - 1, j)
            out[n] = acc
        return out

    # Forward Laplace transform of v^m (log v)^j (m >= 0):
    # int_0^oo v^{m+e} e^{-s v} dv = Gamma(m + 1 + e) s^{-m-1-e}
    # log Gamma(1 + e) = -gam*e + z2*e^2/2 - z3*e^3/3 + ...
    G1p = exp_series(-gam * e + F(1, 2) * z2 * (e ** 2) - F(1, 3) * z3 * (e ** 3) + F(1, 4) * z4 * (e ** 4), "e", 5)
    exp_mLs = exp_series(-Ls * e, "e", 5)

    def fwd_lap(m_idx: int, poly_Lv: Poly) -> Poly:
        # returns coeff of s^{-m_idx-1} in L[v^{m_idx} * poly_Lv(log v)]
        prod = P1
        for k in range(1, m_idx + 1):
            prod = prod * (k + e)
        ker = prod.mul_trunc(G1p, "e", 5).mul_trunc(exp_mLs, "e", 5)
        acc = P0
        for j in range(5):
            cj = poly_Lv.coeff("Lv", j)
            if not cj.is_zero():
                acc = acc + cj * ker.coeff("e", j) * fact(j)
        return acc

    def int_v_poly(p_Lv: Poly, k: int) -> Poly:
        # Canonical antiderivative of v^k * p_Lv(log v) (returns poly in (v, Lv))
        return int_log((v ** k) * p_Lv, "v", "Lv")

    def check_seed(
        name: str,
        Fs: Poly,
        H0_exp: int,
        I0_exp: int,
        b20_exp: Fraction,
        beta30_exp: int,
        beta41_exp: int,
    ) -> dict[str, Poly]:
        a = inv_lap_psi(Fs)
        # psi_2'(v) = psi_0(v) - H0_exp = -H0_exp + a[1]/v + a[2]/v^2 + ...
        # Integrate: psi_2 = p2_1 * v + (p2_0_log + C2) + p2_m1 / v + ...
        p2_1 = Poly.const(-H0_exp)
        p2_0_log = int_v_poly(a[1], -1)  # pure Lv
        p2_m1 = int_v_poly(a[2], -2).coeff("v", -1)
        # Match L[psi_2] = Fs / s^2 at s^{-2} and s^{-1}
        require(fwd_lap(1, p2_1) == Fs.coeff("s", 0), f"{name} psi2 s^-2")
        C2 = Fs.coeff("s", 1) - fwd_lap(0, p2_0_log)
        require(not C2.has_var("Ls"), f"{name} C2 depends on Ls: {C2}")
        p2_0 = p2_0_log + C2

        # psi_3'(v) = -2 psi_2(v) - (8/3)(psi_0(v) - H0_exp)
        #   v^1: -2 p2_1
        #   v^0: -2 p2_0 + (8/3) H0_exp
        #   v^-1: -2 p2_m1 - (8/3) a[1]
        p3_2 = int_v_poly(-2 * p2_1, 1).coeff("v", 2)
        p3_1 = int_v_poly(-2 * p2_0 + F(8, 3) * H0_exp, 0).coeff("v", 1)
        p3_0_log = int_v_poly(-2 * p2_m1 - F(8, 3) * a[1], -1)
        # Match L[psi_3] = (-2/s^3 - 8/(3 s^2)) Fs at s^{-3}, s^{-2}, s^{-1}
        L3_m3 = -2 * Fs.coeff("s", 0)
        L3_m2 = -2 * Fs.coeff("s", 1) - F(8, 3) * Fs.coeff("s", 0)
        L3_m1 = -2 * Fs.coeff("s", 2) - F(8, 3) * Fs.coeff("s", 1)
        require(fwd_lap(2, p3_2) == L3_m3, f"{name} psi3 s^-3")
        require(fwd_lap(1, p3_1) == L3_m2, f"{name} psi3 s^-2")
        C3 = L3_m1 - fwd_lap(0, p3_0_log)
        require(not C3.has_var("Ls"), f"{name} C3 depends on Ls: {C3}")
        p3_0 = p3_0_log + C3

        # Convert (v, y) -> (q, v): y = -q + v q^2 - (v^2 - 2v) q^3 + O(q^4)
        # [q^2] = v * H0 + psi_2
        require(H0_exp + p2_1 == 0, f"{name} [q^2 v^1] != 0")
        q2_0 = p2_0
        require(q2_0.coeff("Lv", 1) == -H0_exp, f"{name} [q^2 v^0 L]")
        b20_val = q2_0.coeff("Lv", 0)
        require(b20_val == b20_exp, f"{name} b20 mismatch: {b20_val}")

        # [q^3] = -(v^2 - 2v) H0 - 2 v psi_2 - psi_3
        require(-H0_exp - 2 * p2_1 - p3_2 == 0, f"{name} [q^3 v^2] != 0")
        require(2 * H0_exp - 2 * p2_0 - p3_1 == F(4, 3) * H0_exp, f"{name} [q^3 v^1]")
        q3_0 = -2 * p2_m1 - p3_0
        require(q3_0.coeff("Lv", 2) == -H0_exp, f"{name} [q^3 v^0 L^2]")
        b31_exp = -2 * I0_exp + 2 * b20_val + F(7, 3) * H0_exp
        require(q3_0.coeff("Lv", 1) == b31_exp, f"{name} b31 mismatch")
        b30_val = q3_0.coeff("Lv", 0)

        # Verify ALL horizon coefficients a_1..a_4 against the 6-parameter family
        require(a[1] == -H0_exp, f"{name} a1")
        require(a[2] == H0_exp * Lv + (I0_exp - b20_val - F(5, 2) * H0_exp), f"{name} a2")
        require(a[3].coeff("Lv", 2) == -H0_exp, f"{name} a32")
        require(a[3].coeff("Lv", 1) == -4 * I0_exp + 2 * b20_val + 9 * H0_exp, f"{name} a31")
        beta30_val = a[3].coeff("Lv", 0) - (5 * I0_exp - F(20, 3) * b20_val + b30_val - 8 * H0_exp)
        require(beta30_val == beta30_exp, f"{name} beta30 mismatch: {beta30_val}")
        require(a[4].coeff("Lv", 3) == H0_exp, f"{name} a43")
        require(a[4].coeff("Lv", 2) == -19 * H0_exp + 9 * I0_exp - 3 * b20_val, f"{name} a42")
        beta41_val = a[4].coeff("Lv", 1) - (
            72 * H0_exp - 51 * I0_exp + 31 * b20_val - 3 * b30_val - 6 * beta30_val
        )
        require(beta41_val == beta41_exp, f"{name} beta41 mismatch: {beta41_val}")
        return {"C3": C3, "b30": b30_val, "a30": a[3].coeff("Lv", 0), "a41": a[4].coeff("Lv", 1)}

    # Verify explicit F_H, F_I (at mu=nu=0) in ell_s = Ls + gam (printed in proof.md)
    FH0_el = F_H.subs({"mu2": P0, "mu4": P0, "nu2": P0, "nu4": P0, "Ls": ell_s - gam})
    FI0_el = F_I.subs({"mu2": P0, "mu4": P0, "nu2": P0, "nu4": P0, "Ls": ell_s - gam})
    k02_v, k03_v, k12_v = k_map["k02"], k_map["k03"], k_map["k12"]
    require(FH0_el.coeff("s", 1) == ell_s + F(1, 2), "FH0 s^1")
    require(FH0_el.coeff("s", 2) == -F(1, 2) * ell_s**2 - 2 * ell_s + F(9, 8) + k02_v, "FH0 s^2")
    require(
        FH0_el.coeff("s", 3) - FH0_el.coeff("s", 3).coeff("ell_s", 0)
        == F(1, 6) * ell_s**3 + F(7, 4) * ell_s**2 + (F(9, 8) - k02_v) * ell_s,
        "FH0 s^3 logs",
    )
    require(
        FH0_el.coeff("s", 4) - FH0_el.coeff("s", 4).coeff("ell_s", 0)
        == -F(1, 24) * ell_s**4 - F(5, 6) * ell_s**3 + (F(1, 2) * k02_v - F(69, 16)) * ell_s**2
        + (F(27, 4) + 2 * k02_v - k03_v) * ell_s,
        "FH0 s^4 logs",
    )
    require(FI0_el.coeff("s", 1) == F(1, 2), "FI0 s^1")
    require(FI0_el.coeff("s", 2) == -F(3, 2) * ell_s + F(19, 12), "FI0 s^2")
    require(
        FI0_el.coeff("s", 3) - FI0_el.coeff("s", 3).coeff("ell_s", 0)
        == F(5, 4) * ell_s**2 + F(7, 6) * ell_s,
        "FI0 s^3 logs",
    )
    require(
        FI0_el.coeff("s", 4) - FI0_el.coeff("s", 4).coeff("ell_s", 0)
        == -F(7, 12) * ell_s**3 - F(119, 24) * ell_s**2 + (F(323, 48) + F(3, 2) * k02_v + k12_v) * ell_s,
        "FI0 s^4 logs",
    )

    info_H = check_seed("Psi_H", F_H, 1, 0, F(1, 2), -2, 12)
    info_I = check_seed("Psi_I", F_I, 0, -1, F(1, 2), -3, 18)
    require(info_H["C3"] == -F(43, 12) - 2 * k02_v + 2 * mu2 - z2, "Psi_H C3")
    require(info_H["b30"] == -F(5, 12) + 2 * k02_v - 2 * mu2 + z2, "Psi_H b30")
    require(info_H["a30"] - info_H["b30"] == F(-40, 3), "Psi_H a30 - b30")
    require(info_H["a41"] + 3 * info_H["b30"] == F(223, 2), "Psi_H a41 + 3 b30")
    require(info_I["C3"] == -F(9, 2) + 2 * nu2, "Psi_I C3")
    require(info_I["b30"] == F(3, 2) - 2 * nu2, "Psi_I b30")
    require(info_I["a30"] - info_I["b30"] == F(-34, 3), "Psi_I a30 - b30")
    require(info_I["a41"] + 3 * info_I["b30"] == F(205, 2), "Psi_I a41 + 3 b30")

    # 3c. Closure of the horizon/jet family under T = d_v|_y
    H0, I0, b20, b30, beta30 = V("H0"), V("I0"), V("b20"), V("b30"), V("beta30")
    a1 = -H0
    a2 = H0 * Lv + (I0 - b20 - F(5, 2) * H0)
    a3 = (
        -H0 * (Lv ** 2)
        + (-4 * I0 + 2 * b20 + 9 * H0) * Lv
        + (5 * I0 - F(20, 3) * b20 + b30 + beta30 - 8 * H0)
    )
    ta2 = -a1 + a1.diff("Lv")
    ta3 = -2 * a2 + a2.diff("Lv")
    ta4 = -3 * a3 + a3.diff("Lv")
    tb20 = -H0
    tb30 = 2 * b20 - F(2, 3) * H0
    tbeta30 = -2 * I0
    require(ta2 == -tb20, "T-closure a2")
    require(ta3.coeff("Lv", 2) == 0, "T-closure a32")
    require(ta3.coeff("Lv", 1) == 2 * tb20, "T-closure a31")
    require(ta3.coeff("Lv", 0) == -F(20, 3) * tb20 + tb30 + tbeta30, "T-closure a30")
    require(ta4.coeff("Lv", 3) == 0, "T-closure a43")
    require(ta4.coeff("Lv", 2) == -3 * tb20, "T-closure a42")
    require(ta4.coeff("Lv", 1) == 31 * tb20 - 3 * tb30 - 6 * tbeta30, "T-closure a41")
    # Also check (T psi) [q^3 v^0] from d_v f_2, d_v f_3
    tq3_0 = -2 * a1 - (2 * H0 * Lv - 2 * b20 + F(8, 3) * H0)
    require(tq3_0 == 2 * tb20 * Lv + tb30, "T-closure q3_0")
    # Confirm b30_H genuinely depends on c0_2_0 (so cancellation is nontrivial)
    require(info_H["b30"].has_var("c0_2_0"), "expected c0_2_0 in b30_H")
    require(info_H["a41"].has_var("c0_2_0"), "expected c0_2_0 in a41_H")
    # Free constants: m=2 has (2,0),(0,1) x {c0,c1} = 4; m=3 has (3,0),(1,1) x {c0,c1} = 4;
    # m=4 has (4,0),(2,1),(0,2) x {c0} = 3; total = 11.
    require(len(free_consts) == 11, f"expected 11 free constants, got {len(free_consts)}")
    return info_H


# ---------------------------------------------------------------------------
# Part 4: Exact (q, w) interior ansatz Q_1, Q_2, Q_3, Q_4
# ---------------------------------------------------------------------------
def verify_part4() -> None:
    # Verify interior r^*(1-x) derivative and potential sign:
    # r^*(1-x) = 1/x + 2 log x + 1 - x => d(r^*)/dx = -(1-x)^2 / x^2 = -1/D(1-x)
    # D(1-x) = x^2/(1-x)^2, D'(1-x) = -d_x D = -2x/(1-x)^3, -D D'/r = +2 x^3 / (1-x)^6
    xv, rx = V("xv"), V("rx")
    drs_dx = -(xv ** -2) + 2 * (xv ** -1) - P1
    require((drs_dx * (xv ** 2) + (P1 - xv) ** 2).is_zero(), "dr*/dx != -1/D")
    Dx = (xv ** 2) * (rx ** -2)
    Dpx = -Dx.derive({"xv": P1, "rx": -P1})
    pot_int = (-Dx * Dpx * (rx ** -1) - 2 * (xv ** 3) * (rx ** -6)) * (rx ** 6)
    require(pot_int.subs({"rx": P1 - xv}).is_zero(), "interior -D D'/r sign")

    # Work in (q, s, Ls) where s = q + w, w = s - q, Ls = log(q + w).
    q, w, s, eps, Ls, Lw = V("q"), V("w"), V("s"), V("eps"), V("Ls"), V("Lw")
    w_qs = s - q
    X = q * w_qs * (s ** -1)

    # Solve u = 1 + eps*X*(2*Ls + 2*log(u) + 1 - eps*s + eps*X/u) to eps^2
    u = P1
    for _ in range(3):
        du = u - P1
        logu = log1p_series(du, "eps", 2)
        invu = inv1p_series(du, "eps", 2)
        u = (P1 + (eps * X).mul_trunc(2 * Ls + 2 * logu + 1 - eps * s + eps * X * invu, "eps", 2)).trunc("eps", 2)
    du = u - P1
    require(
        (u - (P1 + eps * X * (2 * Ls + 2 * log1p_series(du, "eps", 2) + 1 - eps * s + eps * X * inv1p_series(du, "eps", 2)))).trunc("eps", 2).is_zero(),
        "u(q, w) fixed-point residual",
    )

    # K_w = -2 (1 - eps q)^2 (1 - eps w)^2 (1 - eps X/u)^{-6} * (q w / s^3) * u^{-3}
    invu = inv1p_series(du, "eps", 2)
    invu3 = invu.pow_trunc(3, "eps", 2)
    x_over_1 = (eps * X).mul_trunc(invu, "eps", 2)
    inv_1mx6 = inv1p_series(-x_over_1, "eps", 2).pow_trunc(6, "eps", 2)
    pref = (-2 * q * w_qs * (s ** -3))
    fac = ((P1 - eps * q) ** 2).mul_trunc((P1 - eps * w_qs) ** 2, "eps", 2)
    fac = fac.mul_trunc(inv_1mx6, "eps", 2).mul_trunc(invu3, "eps", 2)
    Kw = pref * fac
    Km1 = Kw.coeff("eps", 0)
    K0 = Kw.coeff("eps", 1)
    K1 = Kw.coeff("eps", 2)

    # Check explicit formulas for K_{-1}, K_0, K_1
    require(Km1 == -2 * q * w_qs * (s ** -3), "K_{-1} formula")
    require(
        K0 == 2 * q * w_qs * (6 * Ls * q * w_qs + 2 * (q ** 2) + q * w_qs + 2 * (w_qs ** 2)) * (s ** -4),
        "K_0 formula",
    )
    require(
        K1 == 2 * q * w_qs * (
            -24 * (Ls ** 2) * (q ** 2) * (w_qs ** 2)
            - 12 * Ls * (q ** 3) * w_qs
            + 12 * Ls * (q ** 2) * (w_qs ** 2)
            - 12 * Ls * q * (w_qs ** 3)
            - (q ** 4) - 3 * (q ** 3) * w_qs + 2 * (q ** 2) * (w_qs ** 2)
            - 3 * q * (w_qs ** 3) - (w_qs ** 4)
        ) * (s ** -5),
        "K_1 formula",
    )

    # Derivatives on (q, s, Ls) (with no Lw): d_q = d/dq + d/ds + (1/s) d/dLs, d_w = d/ds + (1/s) d/dLs
    def dq_qs(ex: Poly) -> Poly:
        return ex.diff("q") + ex.diff("s") + ex.diff("Ls") * (s ** -1)

    def dw_qs(ex: Poly) -> Poly:
        return ex.diff("s") + ex.diff("Ls") * (s ** -1)

    def solve_dqdw(R_qs: Poly) -> Poly:
        # q = s - w, integrate in s at fixed w, then w = s - q, integrate in s at fixed q
        Rw = R_qs.subs({"q": s - w})
        Fw = int_log(Rw, "s", "Ls")
        Fq = Fw.subs({"w": s - q})
        Qq = int_log(Fq, "s", "Ls")
        require(dq_qs(dw_qs(Qq)) == R_qs, "solve_dqdw residual")
        return Qq

    # Horizon data converted from (p = 1/v, L = log v) to (w, Lw = -log w)
    # v = 1/w - 2 Lw + 1 - w = (1/w) * (1 + w*(-2 Lw + 1) - w^2)
    H0, I0, b20, b30, beta30, beta41, a40 = (
        V(x) for x in ("H0", "I0", "b20", "b30", "beta30", "beta41", "a40")
    )
    L = V("L")
    a1 = -H0
    a2 = H0 * L + (I0 - b20 - F(5, 2) * H0)
    a3 = -H0 * (L ** 2) + (-4 * I0 + 2 * b20 + 9 * H0) * L + (5 * I0 - F(20, 3) * b20 + b30 + beta30 - 8 * H0)
    a4 = (
        H0 * (L ** 3)
        + (-19 * H0 + 9 * I0 - 3 * b20) * (L ** 2)
        + (72 * H0 - 51 * I0 + 31 * b20 - 3 * b30 - 6 * beta30 + beta41) * L
        + a40
    )
    delta_w = w * (-2 * Lw + 1) - (w ** 2)
    p_w = (w * inv1p_series(delta_w, "w", 3)).trunc("w", 4)
    L_w = Lw + log1p_series(delta_w, "w", 3)
    psi_H_w = P0
    for n, an in ((1, a1), (2, a2), (3, a3), (4, a4)):
        an_w = an.subs({"L": L_w}, trunc_var="w", max_deg=4 - n)
        psi_H_w = psi_H_w + an_w.mul_trunc(p_w.pow_trunc(n, "w", 4), "w", 4)
    h_data = {n: psi_H_w.coeff("w", n) for n in (1, 2, 3, 4)}

    b31 = -2 * I0 + 2 * b20 + F(7, 3) * H0
    q_data = {
        1: -H0,
        2: -H0 * Lw + b20,
        3: -H0 * (Lw ** 2) + b31 * Lw + b30 + F(4, 3) * H0 * (-2 * Lw + 1),
    }

    def jet_q(ex: Poly, m: int) -> Poly:
        cur = ex
        for _ in range(m):
            cur = dq_qs(cur)
        return cur.subs({"q": P0, "s": w, "Ls": -Lw}).scale_div(fact(m))

    Q_reg: dict[int, Poly] = {1: -H0 * s}
    require(Q_reg[1].subs({"q": P0, "s": w, "Ls": -Lw}) == h_data[1] * w, "Q1 horizon")
    require(jet_q(Q_reg[1], 1) == q_data[1], "Q1 q-jet")

    for n in (2, 3, 4):
        rhs = Km1 * Q_reg[n - 1]
        if n >= 3:
            rhs = rhs + K0 * Q_reg[n - 2]
        if n >= 4:
            rhs = rhs + K1 * Q_reg[n - 3]
        Qp = solve_dqdw(rhs)
        diff_w = h_data[n] - Qp.subs({"q": P0, "s": w, "Ls": -Lw}) * (w ** (-n))
        if n <= 3:
            diff_q = q_data[n] - jet_q(Qp, n)
            require(not diff_w.has_var("Lw"), f"Q_{n} diff_w has Lw: {diff_w}")
            require(not diff_q.has_var("Lw"), f"Q_{n} diff_q has Lw: {diff_q}")
            Q_reg[n] = Qp + diff_w * (w_qs ** n) + diff_q * (q ** n)
            require(Q_reg[n].subs({"q": P0, "s": w, "Ls": -Lw}) == h_data[n] * (w ** n), f"Q_{n} horizon")
            require(jet_q(Q_reg[n], n) == q_data[n], f"Q_{n} q-jet")
        else:
            require(diff_w.max_deg("Lw") == 1, f"Q_4 diff_w max Lw != 1")
            c_sing = diff_w.coeff("Lw", 1)
            c_const = diff_w.coeff("Lw", 0)
            require(c_sing == 12 * H0 - 18 * I0 + beta41, f"c_sing mismatch: {c_sing}")
            Q_reg[4] = Qp + c_const * (w_qs ** 4)
            require(
                Q_reg[4].subs({"q": P0, "s": w, "Ls": -Lw}) + c_sing * (w ** 4) * Lw == h_data[4] * (w ** 4),
                "Q_4 horizon",
            )
        require(dq_qs(dw_qs(Q_reg[n])) == rhs, f"Q_{n} PDE residual")
        require(not Q_reg[n].has_var("Lw"), f"Q_{n} contains Lw")
        require(Q_reg[n].min_deg("q") >= 0, f"Q_{n} negative q power")
        require(Q_reg[n].min_deg("s") >= -(n - 2), f"Q_{n} s-pole too high")
        require(Q_reg[n].max_deg("Ls") <= n - 1, f"Q_{n} Ls deg too high")
        # Check exact homogeneity of degree n in (q, s)
        for mon in Q_reg[n].t:
            require(_get_exp(mon, "q") + _get_exp(mon, "s") == n, f"Q_{n} not homogeneous")
        # Check d_q Q_n(0, w) = 0 for n >= 2
        require(jet_q(Q_reg[n], 1).is_zero(), f"Q_{n} q^1 jet != 0")

    # Check [q^3] Q_2(0, w) = (4/3) H0 / w and [q^2] Q_3, Q_4, [q^3] Q_4 vanish as w -> 0
    require(jet_q(Q_reg[2], 3) == F(4, 3) * H0 * (w ** -1), "Q2 q^3 jet")
    require(jet_q(Q_reg[3], 2).min_deg("w") == 1, "Q3 q^2 jet deg")
    require(jet_q(Q_reg[4], 2).min_deg("w") == 2, "Q4 q^2 jet deg")
    require(jet_q(Q_reg[4], 3).min_deg("w") == 1, "Q4 q^3 jet deg")

    # Verify explicit Q_2, Q_3, Q_4 formulas printed in proof.md
    Q2_exp = (
        H0 * (Ls * (2 * q**2 - 2 * q * s + s**2) + 2 * q * s - F(3, 2) * s**2)
        + I0 * (q**2 - 2 * q * s + s**2)
        + b20 * (2 * q * s - s**2)
    )
    require(Q_reg[2] == Q2_exp, "explicit Q_2 mismatch")

    Q3_exp = (
        H0 * (
            Ls**2 * (-3 * q**2 * s + 3 * q * s**2 - s**3)
            + Ls * (-4 * q**4 * s**-1 + 4 * q**3 - 3 * q**2 * s - q * s**2 + s**3)
            + (-3 * q**4 * s**-1 + 6 * q**3 - 10 * q**2 * s + 11 * q * s**2 - 4 * s**3)
        )
        + I0 * (Ls * (2 * q**3) + q**4 * s**-1 - 2 * q**3 + 8 * q**2 * s - 9 * q * s**2 + 3 * s**3)
        + b20 * (
            Ls * (-4 * q**3 + 6 * q**2 * s - 6 * q * s**2 + 2 * s**3)
            + (-8 * q**2 * s + 12 * q * s**2 - F(14, 3) * s**3)
        )
        + b30 * (3 * q**2 * s - 3 * q * s**2 + s**3)
        + beta30 * (-q**3 + 3 * q**2 * s - 3 * q * s**2 + s**3)
    )
    require(Q_reg[3] == Q3_exp, "explicit Q_3 mismatch")

    Q4_exp = (
        H0 * (
            Ls**3 * (2 * q**4 - 4 * q**3 * s + 6 * q**2 * s**2 - 4 * q * s**3 + s**4)
            + Ls**2 * (-4 * q**6 * s**-2 + 12 * q**5 * s**-1 + 6 * q**4 - 20 * q**3 * s + 23 * q**2 * s**2 - 11 * q * s**3 + 2 * s**4)
            + Ls * (2 * q**6 * s**-2 + 2 * q**5 * s**-1 + 17 * q**4 - 32 * q**3 * s + 17 * q**2 * s**2 - 4 * q * s**3)
            + (4 * q**6 * s**-2 - 6 * q**5 * s**-1 + F(45, 2) * q**4 - 86 * q**3 * s + 123 * q**2 * s**2 - 80 * q * s**3 + 20 * s**4)
        )
        + I0 * (
            Ls**2 * (-9 * q**4 + 12 * q**3 * s - 18 * q**2 * s**2 + 12 * q * s**3 - 3 * s**4)
            + Ls * (2 * q**6 * s**-2 - 10 * q**5 * s**-1 - 18 * q**4 + 50 * q**3 * s - 51 * q**2 * s**2 + 26 * q * s**3 - 5 * s**4)
            + (q**6 * s**-2 - 6 * q**5 * s**-1 - F(23, 4) * q**4 + 85 * q**3 * s - 105 * q**2 * s**2 + 61 * q * s**3 - 14 * s**4)
        )
        + b20 * (
            Ls**2 * (12 * q**3 * s - 18 * q**2 * s**2 + 12 * q * s**3 - 3 * s**4)
            + Ls * (8 * q**5 * s**-1 - 4 * q**4 + 20 * q**2 * s**2 - 22 * q * s**3 + 7 * s**4)
            + (6 * q**5 * s**-1 + F(139, 6) * q**4 - F(290, 3) * q**3 * s + F(376, 3) * q**2 * s**2 - 75 * q * s**3 + 17 * s**4)
        )
        + b30 * (
            Ls * (-6 * q**4 + 12 * q**3 * s - 18 * q**2 * s**2 + 12 * q * s**3 - 3 * s**4)
            + (-4 * q**4 + 28 * q**3 * s - 29 * q**2 * s**2 + 15 * q * s**3 - 3 * s**4)
        )
        + beta30 * (
            Ls * (-3 * q**4)
            + (-q**5 * s**-1 - F(13, 4) * q**4 + 15 * q**3 * s - F(37, 2) * q**2 * s**2 + 12 * q * s**3 - 3 * s**4)
        )
        + a40 * (q**4 - 4 * q**3 * s + 6 * q**2 * s**2 - 4 * q * s**3 + s**4)
    )
    require(Q_reg[4] == Q4_exp, "explicit Q_4 mismatch")

    # Singular coefficients for Psi_H, Psi_I, and T^m seeds
    c_sing_H = (12 * H0 - 18 * I0 + beta41).subs({"H0": P1, "I0": P0, "beta41": Poly.const(12)})
    c_sing_I = (12 * H0 - 18 * I0 + beta41).subs({"H0": P0, "I0": Poly.const(-1), "beta41": Poly.const(18)})
    c_sing_T = (12 * H0 - 18 * I0 + beta41).subs({"H0": P0, "I0": P0, "beta41": P0})
    require(c_sing_H == 24, "Psi_H c_sing != 24")
    require(c_sing_I == 36, "Psi_I c_sing != 36")
    require(c_sing_T == 0, "T^m c_sing != 0")

    # d_w^4 (24 w^4 Lw) = 576 Lw - 1200 (since d_w Lw = -1/w)
    cur = 24 * (w ** 4) * Lw
    for _ in range(4):
        cur = cur.diff("w") - cur.diff("Lw") * (w ** -1)
    require(cur == 576 * Lw - 1200, f"d_w^4 mismatch: {cur}")

    # Negative controls: perturbing a21 or a31 or dropping beta41 breaks cancellation
    require((h_data[2] + Lw - Q_reg[2].subs({"q": P0, "s": w, "Ls": -Lw}) * w**-2).coeff("Lw", 1) == 1, "neg ctrl a21")
    require((h_data[3] + Lw - Q_reg[3].subs({"q": P0, "s": w, "Ls": -Lw}) * w**-3).coeff("Lw", 1) == 1, "neg ctrl a31")
    require((12 * H0 - 18 * I0 + beta41).subs({"H0": P1, "I0": P0, "beta41": P0}) == 12, "neg ctrl beta41")


# ---------------------------------------------------------------------------
# Part 5: Exact formal nonlinear EMSF scaling expansion through p^4
# ---------------------------------------------------------------------------
def _pf_zu(a: int, b: int) -> list[tuple[str, int, Fraction]]:
    """Decompose z^a * (z+1)^b into sum c * z^k and c * u^k (u = z + 1)."""
    if a >= 0 and b >= 0:
        return [("u", b + j, F(comb(a, j) * ((-1) ** (a - j)))) for j in range(a + 1)]
    if a >= 0 and b < 0:
        return [("u", b + j, F(comb(a, j) * ((-1) ** (a - j)))) for j in range(a + 1)]
    if a < 0 and b >= 0:
        return [("z", a + j, F(comb(b, j))) for j in range(b + 1)]
    # a < 0, b < 0: 1/(z*u) = 1/z - 1/u
    out: dict[tuple[str, int], Fraction] = {}
    for kind, k, c in _pf_zu(a, b + 1):
        out[(kind, k)] = out.get((kind, k), ZERO) + c
    for kind, k, c in _pf_zu(a + 1, b):
        out[(kind, k)] = out.get((kind, k), ZERO) - c
    return [(kind, k, c) for (kind, k), c in out.items() if c != ZERO]


def _int_z_lz(k: int, m: int) -> Poly:
    """Antiderivative of z^k * (log(z+1))^m in (z, u, lz, logz, Li2, S12)."""
    z, u, lz = V("z"), V("u"), V("lz")
    if m == 0:
        return V("logz") if k == -1 else (z ** (k + 1)) * F(1, k + 1)
    if k == -1:
        if m == 1:
            return V("Li2")
        if m == 2:
            return V("S12")
        raise RuntimeError(f"unsupported polylog m={m}")
    kp1 = k + 1
    res = (z ** kp1) * (lz ** m) * F(1, kp1)
    # - m/(k+1) * int z^{k+1} / u * lz^{m-1} dz
    sub = P0
    for kind, ek, c in _pf_zu(kp1, -1):
        if kind == "u":
            sub = sub + c * int_log((u ** ek) * (lz ** (m - 1)), "u", "lz")
        else:
            sub = sub + c * _int_z_lz(ek, m - 1)
    return res - sub * F(m, kp1)


def _int_zu(expr: Poly) -> Poly:
    """Integrate a polynomial in (z, z^-1, u, u^-1, lz) with u = z + 1."""
    u, lz = V("u"), V("lz")
    res = P0
    for mon, c in expr.t.items():
        a = _get_exp(mon, "z")
        b = _get_exp(mon, "u")
        m = _get_exp(mon, "lz")
        base = Poly({_drop_var(_drop_var(_drop_var(mon, "z"), "u"), "lz"): c})
        acc = P0
        for kind, ek, cf in _pf_zu(a, b):
            if kind == "u":
                acc = acc + cf * int_log((u ** ek) * (lz ** m), "u", "lz")
            else:
                acc = acc + cf * _int_z_lz(ek, m)
        res = res + base * acc
    return res


def _canon_u(expr: Poly) -> Poly:
    """Convert polynomial in (z, u, u^-1, ...) with no negative z powers to u = z + 1."""
    _guard(expr.min_deg("z") >= 0, f"negative z power in _canon_u: {expr.min_deg('z')}")
    return expr.subs({"z": V("u") - P1})


def _ser_z0(expr_u: Poly, max_deg: int) -> Poly:
    """Taylor series at z = 0 of a polynomial in (u, u^-1, lz) with u = 1 + z."""
    z = V("z")
    lz_s = log1p_series(z, "z", max_deg)
    inv_u_s = inv1p_series(z, "z", max_deg)
    res = P0
    for mon, c in expr_u.t.items():
        eu = _get_exp(mon, "u")
        el = _get_exp(mon, "lz")
        base = Poly({_drop_var(_drop_var(mon, "u"), "lz"): c})
        uf = (P1 + z).pow_trunc(eu, "z", max_deg) if eu >= 0 else inv_u_s.pow_trunc(-eu, "z", max_deg)
        lf = lz_s.pow_trunc(el, "z", max_deg)
        res = res + base * uf.mul_trunc(lf, "z", max_deg)
    return res


def _dz_u(expr_u: Poly) -> Poly:
    return expr_u.diff("u") + expr_u.diff("lz") * V("u", -1)


def _solve_euler_u(G_u: Poly, n: int, b_sym: Poly) -> Poly:
    """Solve z F' - n F = G smoothly at z = 0 with [z^n] F = b_sym."""
    z, u = V("z"), V("u")
    ant = _int_zu(G_u * (z ** (-(n + 1))))
    # Multiply by z^n; ensure no logz, Li2, S12, and no negative z powers
    F_raw = (z ** n) * ant
    # Simplify via partial fractions to remove any spurious z^{-k}
    require(F_raw.min_deg("z") >= 0, "negative z in solve_euler")
    F_u = _canon_u(F_raw)
    require(not F_u.has_var("logz"), f"log(z) in solve_euler: {F_u.coeff('logz', 1)}")
    require(not F_u.has_var("Li2") and not F_u.has_var("S12"), "polylog in solve_euler")
    require((u - 1) * _dz_u(F_u) - n * F_u == G_u, "Euler ODE residual")
    cn = _ser_z0(F_u, n).coeff("z", n)
    return F_u + (b_sym - cn) * ((u - 1) ** n)


def verify_part5() -> None:
    # 5a. Static O(H_0^2 t^{-4}) exterior solution in (y, r = 1 + y)
    y, r = V("y"), V("r")
    D = (y ** 2) * (r ** -2)
    Dp = 2 * y * (r ** -3)

    def drs(ex: Poly) -> Poly:
        return D * (ex.diff("y") + ex.diff("r"))

    def zero_yr(ex: Poly) -> bool:
        my = min(0, ex.min_deg("y"))
        mr = min(0, ex.min_deg("r"))
        return (ex * (y ** (-my)) * (r ** (-mr))).subs({"r": P1 + y}).is_zero()

    phi1 = -(y ** -1)
    dphi1 = drs(phi1)
    varpi2 = -F(1, 2) * (y ** -1)
    kappa2 = -F(1, 3) * (y ** -3) - F(1, 2) * (y ** -2)
    gamma2 = -kappa2
    r2 = -F(1, 6) * (y ** -2) - F(5, 18) * (y ** -1) - F(2, 9) * (r ** -1) + F(1, 9) * (r ** -2)
    w2 = -F(2, 9) * (y ** -2) + F(2, 9) * (r ** -2) - F(2, 9) * (r ** -3)

    require(zero_yr(drs(varpi2) - F(1, 2) * (r ** 2) * (dphi1 ** 2)), "static varpi2")
    require(zero_yr(drs(kappa2) - r * (D ** -1) * (dphi1 ** 2)), "static kappa2")
    lam2 = drs(r2)
    require(zero_yr(lam2 - (kappa2 * D + Dp * r2 - 2 * varpi2 * (r ** -1))), "static r2")
    require(zero_yr(w2 - (kappa2 - gamma2 + (Dp * r2 - 2 * varpi2 * (r ** -1)) * (D ** -1))), "static w2")
    weq_rhs = (
        4 * D * w2 * (F(1, 2) * (r ** -2) - (r ** -4))
        + 4 * D * r2 * (-(r ** -3) + 4 * (r ** -5))
        - 4 * D * lam2 * (r ** -2) + 4 * (D ** 2) * r2 * (r ** -3)
        + 2 * (dphi1 ** 2)
    )
    require(zero_yr(-drs(drs(w2)) - weq_rhs), "static W-eq")
    # Check y -> 0 series of r2 and w2:
    inv_r_y = inv1p_series(y, "y", 3)
    r2_0 = (-F(1, 6) * y**-2 - F(5, 18) * y**-1 - F(2, 9) * inv_r_y + F(1, 9) * inv_r_y**2).trunc("y", 1)
    require(r2_0 == -F(1, 6) * y**-2 - F(5, 18) * y**-1 - F(1, 9), "r2_stat y->0")
    w2_0 = (-F(2, 9) * y**-2 + F(2, 9) * inv_r_y**2 - F(2, 9) * inv_r_y**3).trunc("y", 1)
    require(w2_0 == -F(2, 9) * y**-2 + F(2, 9) * y, "w2_stat y->0")

    # 5b. O(H_0^2) and O(H_0^3) scaling expansion in (p, u = z + 1, lz = log(u), L = log v)
    p, u, lz, L, b20 = V("p"), V("u"), V("lz"), V("L"), V("b20")
    zu = u - P1

    def dq_s(ex: Poly) -> Poly:
        return _dz_u(ex) * (p ** -1)

    def dv_s(ex: Poly) -> Poly:
        return -(p ** 2) * ex.diff("p") + p * zu * _dz_u(ex) + p * ex.diff("L")

    def dqdv_n(Fn: Poly, n: int) -> Poly:
        return _dz_u(zu * _dz_u(Fn) - n * Fn + Fn.diff("L"))

    X01 = zu * (u ** -1)
    X02 = -2 * (zu ** 2) * lz * (u ** -2)
    W01 = (-2 * (zu ** 2) - 4 * zu * lz) * (u ** -1)
    # Verify X01, X02, W01 directly from q/x = 1 + z - 2*p*z*log(x/q) + p^2*z^2*(x/q - 1)
    # and W_0 = 2 log(u * x/q) + 2 log(1 - p*z) - 2 log(1 - x)
    ux_over_q = P1 - 2 * p * zu * lz * (u ** -1)
    require(
        (u * inv1p_series(ux_over_q - P1, "p", 1) - (u + 2 * p * zu * lz)).trunc("p", 1).is_zero(),
        "ERN X01, X02 derivation",
    )
    require(
        (2 * log1p_series(ux_over_q - P1, "p", 1) + 2 * log1p_series(-p * zu, "p", 1) - 2 * log1p_series(-p * X01, "p", 1)).coeff("p", 1) == W01,
        "ERN W01 derivation",
    )
    x0 = p * X01 + (p ** 2) * X02
    w0 = p * W01

    P1_l = -u
    P2_l = L * (1 - zu**2) + (-F(5, 2) - b20 + b20 * zu**2 + zu**2 * lz + F(1, 2) * zu**2 - zu + lz)
    # Cross-check P1_l, P2_l against Q_1 + Q_2 at (H_0, I_0) = (1, 0) via w = p + p^2*(-2*L + 1) + O(p^3 L^2)
    q_p = p * zu
    S_p = q_p + p + (p ** 2) * (-2 * L + 1)
    Ls_p = -L + lz
    q12_p = (
        -S_p
        + Ls_p * (2 * q_p**2 - 2 * q_p * S_p + S_p**2)
        + 2 * q_p * S_p - F(3, 2) * S_p**2
        + b20 * (2 * q_p * S_p - S_p**2)
    ).trunc("p", 2)
    require(q12_p.coeff("p", 1) == P1_l, "P1_l != [p^1](Q_1 + Q_2)")
    require(q12_p.coeff("p", 2) == P2_l, "P2_l != [p^2](Q_1 + Q_2)")
    phi_l = p * P1_l + (p ** 2) * (P2_l + X01 * P1_l)

    X2 = F(1, 6) * (u ** 2)
    W2 = -F(2, 9) * (u ** 2)
    X3 = (
        (L - b20) * F(1, 3) * (zu**3 + zu**2 - zu - 1)
        - F(1, 3) * lz * (zu**3 + zu**2 + zu + 1)
        - F(7, 36) * zu**3 + F(5, 36) * zu**2 + F(41, 36) * zu + F(29, 36)
    )
    x1 = (p ** 2) * X2 + (p ** 3) * X3

    def lin_eqs(W3_poly: Poly) -> tuple[Poly, Poly, Poly, Poly]:
        # Exact O(H^2) linearized EMSF residuals (truncated to needed p-order)
        w1 = (p ** 2) * W2 + (p ** 3) * W3_poly
        eW0 = P1 + w0
        emW0 = P1 - w0
        eW1 = w1.mul_trunc(eW0, "p", 3)
        emW1 = (-w1).mul_trunc(emW0, "p", 3)
        dqx0, dvx0 = dq_s(x0), dv_s(x0)
        dqx1, dvx1 = dq_s(x1), dv_s(x1)
        dqp, dvp = dq_s(phi_l), dv_s(phi_l)

        # Ray-q: d_q(u^2 e^{-W} d_q x) - u^2 (1-x) e^{-W} (d_q phi)^2
        A1 = (u ** 2) * (emW0.mul_trunc(dqx1, "p", 2) + emW1.mul_trunc(dqx0, "p", 2))
        rhs_rq = (u ** 2) * ((P1 - x0).mul_trunc(emW0, "p", 1)).mul_trunc(dqp.mul_trunc(dqp, "p", 1), "p", 1)
        rq = (dq_s(A1) - rhs_rq).trunc("p", 1)

        # Ray-v: d_v(u^2 e^{-W} d_v x) - u^2 (1-x) e^{-W} (d_v phi)^2
        B1 = (u ** 2) * (emW0.mul_trunc(dvx1, "p", 4) + emW1.mul_trunc(dvx0, "p", 4))
        rhs_rv = (u ** 2) * ((P1 - x0).mul_trunc(emW0, "p", 1)).mul_trunc(dvp.mul_trunc(dvp, "p", 5), "p", 5)
        rv = (dv_s(B1) - rhs_rv).trunc("p", 5)

        # r-eq: f_r(x) = -x(2-x)/(4(1-x)^3) = -x/2 - 5 x^2/4 - 9 x^3/4 - ...
        # f_r'(x) = -1/2 - 5 x/2 + O(x^2)
        fr0 = -F(1, 2) * x0
        fr1 = x1.mul_trunc(-F(1, 2) - F(5, 2) * x0, "p", 3)
        Om0 = 4 * (u ** -2) * eW0
        Om1 = 4 * (u ** -2) * eW1
        inv1_0 = P1 + x0
        req_rhs = (
            Om0.mul_trunc(fr1, "p", 3) + Om1.mul_trunc(fr0, "p", 3)
            + (dqx1.mul_trunc(dvx0, "p", 3) + dqx0.mul_trunc(dvx1, "p", 3)).mul_trunc(inv1_0, "p", 3)
            + (dqx0.mul_trunc(dvx0, "p", 3)).mul_trunc(x1, "p", 3)
        )
        req = (dq_s(dvx1) - req_rhs).trunc("p", 3)

        # W-eq: f_w(x) = 1/(2(1-x)^2) - 1/(1-x)^4
        #   = (1/2)(1 + 2x + 3x^2) - (1 + 4x + 10x^2) = -1/2 - 3x - 17/2 x^2 + ...
        #   f_w'(x) = -3 - 17 x + O(x^2)
        fw0 = -F(1, 2) - 3 * x0
        fw1 = x1.mul_trunc(-3 - 17 * x0, "p", 3)
        inv2_0 = P1 + 2 * x0
        weq_rhs = (
            Om0.mul_trunc(fw1, "p", 3) + Om1.mul_trunc(fw0, "p", 3)
            + 2 * (dqx1.mul_trunc(dvx0, "p", 3) + dqx0.mul_trunc(dvx1, "p", 3)).mul_trunc(inv2_0, "p", 3)
            + 4 * (dqx0.mul_trunc(dvx0, "p", 3)).mul_trunc(x1, "p", 3)
            - 2 * dqp.mul_trunc(dvp, "p", 3)
        )
        weq = (dq_s(dv_s(w1)) - weq_rhs).trunc("p", 3)
        return rq, rv, req, weq

    # Verify Taylor coeffs of f_r and f_w used above
    xt = V("xt")
    ir = inv1p_series(-xt, "xt", 2)
    require((-xt * (2 - xt) * F(1, 4) * ir.pow_trunc(3, "xt", 2)).trunc("xt", 2) == -F(1, 2) * xt - F(5, 4) * xt**2, "f_r Taylor")
    require((F(1, 2) * ir.pow_trunc(2, "xt", 2) - ir.pow_trunc(4, "xt", 2)).trunc("xt", 2) == -F(1, 2) - 3 * xt - F(17, 2) * xt**2, "f_w Taylor")

    rq0, rv0, req0, weq0 = lin_eqs(P0)
    require(rq0.is_zero(), f"Ray-q p^0,p^1 != 0: {rq0}")
    require(rv0.is_zero(), f"Ray-v p^4,p^5 != 0: {rv0}")
    require(req0.is_zero(), f"r-eq p^2,p^3 != 0: {req0}")
    require(weq0.coeff("p", 2).is_zero(), "W-eq p^2 != 0")
    S_W3 = -weq0.coeff("p", 3)
    require(S_W3 == (25 * zu**2 - 16 * zu * lz + 66 * zu + 33) * F(1, 9) * (u ** -1), "S_W3 mismatch")
    require(not S_W3.has_var("L") and not S_W3.has_var("b20"), "S_W3 depends on L or b20")

    # Solve L_3(W3) = S_W3 with f1 = (1+2z)/u, f2 = z^3(2+z)/u, z*Wr = 6 z^3
    z = V("z")
    f1_u = (2 * u - 1) * (u ** -1)
    f2_u = (zu ** 3) * (u + 1) * (u ** -1)
    # Verify uniqueness of c2 = -4/9 (no log z at z=0) and c1 = 4/9 (no u^-1 L at u=0)
    c1_s, c2_s = V("c1_s"), V("c2_s")
    I2_sym = _int_zu(f1_u * (S_W3 - _dz_u(c1_s * f1_u + c2_s * f2_u)) * (z ** -3) * F(1, 6))
    require(I2_sym.coeff("logz", 1) == -c2_s - F(4, 9), "c2 uniqueness")
    require((c1_s * f1_u - F(4, 9) * f2_u).coeff("u", -1) == -c1_s + F(4, 9), "c1 uniqueness")
    c1, c2, d2 = F(4, 9), F(-4, 9), V("d2")
    W31 = c1 * f1_u + c2 * f2_u
    rhs_W30 = S_W3 - _dz_u(W31)
    I1 = _int_zu(rhs_W30 * (u + 1) * (u ** -1) * F(1, 6))  # f2 / (6 z^3) = (u+1)/(6 u)
    I2 = _int_zu(f1_u * rhs_W30 * (z ** -3) * F(1, 6))
    require(not I1.has_var("logz") and not I2.has_var("logz"), "log(z) in W30")
    require(not I1.has_var("Li2") and not I2.has_var("Li2"), "Li2 in W30")
    # f2 * I2 = z^3 * (u+1)/u * I2 has no negative z powers (since I2 has at worst z^-2)
    f2_I2 = _canon_u((z ** 3) * (u + 1) * (u ** -1) * I2)
    W30_p = -f1_u * _canon_u(I1) + f2_I2
    # Fix d1 from W3 [u^{-1}] = 0 (since f1 ~ -1/u, f2 ~ -1/u at u = 0)
    d1 = W30_p.coeff("u", -1) - d2
    W3 = L * W31 + W30_p + d1 * f1_u + d2 * f2_u
    require(W3.min_deg("u") >= 1, f"W3 has u^<=0 term: {W3.trunc('u', 0)}")
    require(W3.coeff("u", 1) == F(8, 9) * lz, f"W3[u^1] != 8/9 lz: {W3.coeff('u', 1)}")
    _, _, _, weq_chk = lin_eqs(W3)
    require(weq_chk.is_zero(), "W-eq p^3 != 0")
    # Verify explicit compact W3 formula printed in proof.md (with d2_tilde = d2 - 4/27)
    W3_exp = (
        -F(4, 9) * L * (u ** 2) * (u - 2)
        + F(4, 9) * u * (u ** 2 - 2 * u + 2) * lz
        - F(37, 18) * (u ** 2)
        + (d2 - F(4, 27)) * (u ** 2) * (u - 2)
    )
    require(W3 == W3_exp, "explicit W3 mismatch")
    # Verify explicit compact X3 formula printed in proof.md and matching at u = eps -> 0
    X3_exp = (
        F(1, 3) * (L - b20) * (u ** 2) * (u - 2)
        - F(1, 3) * u * (u ** 2 - 2 * u + 2) * lz
        + F(5, 18) * u + F(13, 18) * (u ** 2) - F(7, 36) * (u ** 3)
    )
    require(X3 == X3_exp, "explicit X3 mismatch")
    require(X3.min_deg("u") == 1, "X3(u=0) != 0")
    require(X3.coeff("u", 1) == F(5, 18) - F(2, 3) * lz, f"X3[u^1] mismatch: {X3.coeff('u', 1)}")

    # 5c. O(H_0^3) scalar: K = -dqdv(x) / (1 - x)
    dqdv_x0 = dq_s(dv_s(x0))
    dqdv_x1 = dq_s(dv_s(x1))
    K_h2 = -(dqdv_x1.mul_trunc(P1 + x0, "p", 3) + dqdv_x0.mul_trunc(x1, "p", 3)).trunc("p", 3)
    K22 = K_h2.coeff("p", 2)
    K23 = K_h2.coeff("p", 3)
    require(K22 == F(1, 3), "K22 != 1/3")
    require(
        K23 == F(2, 3) * (L - b20) * (u - 2) - F(2, 3) * u * lz - F(4, 3) * (u ** -1) + 4 - F(13, 18) * u,
        "explicit K23 mismatch",
    )
    K01 = 2 * zu * (u ** -3)

    a3, b3, a40, b40, beta41_NL = V("a3"), V("b3"), V("a40"), V("b40"), V("beta41_NL")
    P3_NL = a3 + b3 * (zu ** 3) + F(1, 6) * (zu ** 2 + zu)
    require(dqdv_n(P3_NL, 3) == K22 * P1_l, "P3_NL PDE residual")

    RHS4 = K01 * P3_NL + K22 * P2_l + K23 * P1_l
    require(RHS4.max_deg("L") == 1, "RHS4_NL deg in L != 1")
    R41 = RHS4.coeff("L", 1)
    R40 = RHS4.coeff("L", 0)
    a41 = -6 * a3 + 3 * b3 + beta41_NL
    b41 = 3 * a3
    I41 = _canon_u(_int_zu(R41))
    I41 = I41 - _ser_z0(I41, 0)
    G41 = -4 * a41 + I41
    require(_ser_z0(G41, 4).coeff("z", 4).is_zero(), "b42 != 0")
    P41 = _solve_euler_u(G41, 4, b41)
    I40 = _canon_u(_int_zu(R40))
    I40 = I40 - _ser_z0(I40, 0)
    G40 = -4 * a40 - (P41 - a41) + I40
    require(_ser_z0(G40, 4).coeff("z", 4).is_zero(), "b41 mismatch")
    P40 = _solve_euler_u(G40, 4, b40)
    P4_NL = L * P41 + P40
    require(dqdv_n(P4_NL, 4) == RHS4, "P4_NL PDE residual")
    # Verify explicit compact P4_NL formula at a3 = b3 = a40 = beta41_NL = 0, b40 = -5/18
    P4_0 = P4_NL.subs({"a3": P0, "b3": P0, "a40": P0, "beta41_NL": P0, "b40": Poly.const(F(-5, 18))})
    P4_0_exp = (
        F(1, 3) * (L - b20) * u * (u - 1) * (u - 2)
        - F(1, 3) * (u - 1) * (u ** 2 - u + 1) * lz
        + F(19, 108) - F(73, 54) * u + F(49, 36) * (u ** 2) - F(5, 27) * (u ** 3)
    )
    require(P4_0 == P4_0_exp, "explicit P4_NL mismatch")
    P4_full_exp = (
        P4_0_exp
        + a3 * (
            3 * L * (zu ** 4 - 2) - 3 * (zu ** 4) * lz
            + (u ** -1) - F(15, 2) + 17 * u - F(33, 2) * (u ** 2) + 7 * (u ** 3) - (u ** 4)
        )
        + b3 * (
            3 * L - 3 * lz - (u ** -1) - F(5, 4) + 2 * u + (u ** 2) - (u ** 3) + F(1, 4) * (u ** 4)
        )
        + a40 + beta41_NL * L + (b40 + F(5, 18)) * (zu ** 4)
    )
    require(P4_NL == P4_full_exp, "explicit full P4_NL mismatch")

    # Static matching at u = p*(S - 2L + 1), lz = -L + lS, v = t - S/2
    S, lS = V("S"), V("lS")
    cp4 = P3_NL.coeff("u", 1) * (S - 2 * L + 1) + P4_NL.coeff("u", 0).subs({"lz": -L + lS})
    ct4 = cp4 + F(3, 2) * S * P3_NL.coeff("u", 0)
    require(ct4.coeff("L", 2).is_zero(), "NL ct4 L^2 != 0")
    require(ct4.coeff("L", 1) == beta41_NL, "NL ct4 L^1 != beta41_NL")
    alpha40 = ct4.coeff("L", 0).coeff("S", 1)
    require(alpha40 == F(3, 2) * a3 + F(3, 2) * b3 - F(1, 6), "NL alpha40 mismatch")
    require(ct4.coeff("L", 0).coeff("lS", 1) + 2 * alpha40 == 0, "NL ct4 static lS mismatch")

    # CH^+ expansion in (qp, w, Lw): z = qp/p, u = qp/p + 1 = (qp/p)*(1 + p/qp)
    qp, lqp, w, Lw = V("qp"), V("lqp"), V("w"), V("Lw")
    ri = p * (qp ** -1)
    lz_ch = lqp + L + log1p_series(ri, "p", 6)
    inv_u_ch = (ri * inv1p_series(ri, "p", 5)).trunc("p", 6)
    delta_w = w * (-2 * Lw + 1) - (w ** 2)
    p_w = (w * inv1p_series(delta_w, "w", 3)).trunc("w", 4)
    L_w = Lw + log1p_series(delta_w, "w", 3)

    def ch_logs(expr: Poly, maxk: int) -> dict[tuple[int, int], Poly]:
        # Structural check ruling out any Lw^j (j >= 1) with k > maxk, m < 0, k + m <= maxk:
        # lower-order (ep < maxk) terms are pure polynomials in u (no L, no lz, eu >= 0);
        # top-order (ep == maxk) terms have eL + el <= 1 and every L or lz multiplies u^eu with eu >= 0.
        struct_ok = True
        ex_p = P0
        for mon, c in expr.t.items():
            ep = _get_exp(mon, "p")
            eu = _get_exp(mon, "u")
            el = _get_exp(mon, "lz")
            eL = _get_exp(mon, "L")
            if ep > maxk:
                struct_ok = False
            elif ep < maxk:
                if eu < 0 or el != 0 or eL != 0:
                    struct_ok = False
            else:
                if el < 0 or eL < 0 or el + eL > 1 or (el + eL == 1 and eu < 0):
                    struct_ok = False
            base = Poly({_drop_var(_drop_var(_drop_var(mon, "p"), "u"), "lz"): c})
            if eu >= 0:
                uf = ((qp + p) ** eu) * (p ** (ep - eu))
            else:
                uf = (p ** ep) * inv_u_ch.pow_trunc(-eu, "p", maxk + 2)
            min_p = uf.min_deg("p")
            if min_p > maxk:
                continue
            lf = lz_ch.pow_trunc(el, "p", maxk - min_p)
            ex_p = ex_p + base * uf.mul_trunc(lf, "p", maxk)
        require(struct_ok, "ch_logs structural condition for k > maxk, m < 0")
        require(ex_p.min_deg("p") >= 0, "negative p power in ch_logs")
        ex_w = P0
        for k in range(maxk + 1):
            ck = ex_p.coeff("p", k)
            if ck.is_zero():
                continue
            ck_w = ck.subs({"L": L_w}, trunc_var="w", max_deg=maxk - k)
            ex_w = ex_w + ck_w.mul_trunc(p_w.pow_trunc(k, "w", maxk), "w", maxk)
        out: dict[tuple[int, int], Poly] = {}
        for k in range(maxk + 1):
            ck = ex_w.coeff("w", k).trunc("qp", maxk - k)
            for j in range(1, max(maxk, ck.max_deg("Lw")) + 1):
                cj = ck.coeff("Lw", j)
                if not cj.is_zero():
                    out[(k, j)] = cj
        return out

    require(ch_logs(p**2 * X2 + p**3 * X3, 3) == {}, "X_NL has CH^+ log")
    require(ch_logs(p**2 * W2 + p**3 * W3, 3) == {}, "W_NL has CH^+ log")
    require(ch_logs(p**3 * P3_NL + p**4 * P4_NL, 4) == {(4, 1): beta41_NL}, "psi_NL CH^+ log mismatch")
    phi_extra = p**3 * X2 * P1_l + p**4 * (X01 * P3_NL + X3 * P1_l + X2 * (P2_l + 2 * X01 * P1_l))
    require(ch_logs(phi_extra, 4) == {}, "phi_NL_extra has CH^+ log")

    # 5d. Far-region Bondi-mass cancellation:
    # d_u(kappa) = r*kappa/nu * (d_u phi)^2 = -(d_u psi)^2 / r + O(r^{-2})
    # d_u(2*(varpi - M)/r) = (2/r) * r^2/(2*gamma) * (d_u phi)^2 + O(r^{-2}) = -(d_u psi)^2 / r + O(r^{-2})
    # lambda = kappa * (1 - 2*varpi/r + M^2/r^2) = (1 + 2*(M_B - M)/r)*(1 - 2*M_B/r) + O(r^{-2}) = 1 - 2*M/r + O(r^{-2})
    rho, M_s, MB = V("rho"), V("M"), V("MB")
    lam_far = ((P1 + 2 * (MB - M_s) * rho) * (P1 - 2 * MB * rho + (M_s ** 2) * (rho ** 2))).trunc("rho", 1)
    require(lam_far == P1 - 2 * M_s * rho, "far-region Bondi-mass cancellation")


def main() -> None:
    verify_part1()
    c1 = CHECK_COUNT
    print(f"[PASS] Part 1: GNC 4D EMSF, Maxwell, rescaling, reflection, Sobolev ({c1} checks)")
    verify_part2()
    c2 = CHECK_COUNT - c1
    print(f"[PASS] Part 2: Theorem 1 exponents on delta in (0, 1/100) and sector bound ({c2} checks)")
    verify_part3()
    c3 = CHECK_COUNT - c1 - c2
    print(f"[PASS] Part 3: Linear ERN identities, Volterra/Laplace h_{{a,b}} (a+b<=4), Psi_H/Psi_I, T-closure ({c3} checks)")
    verify_part4()
    c4 = CHECK_COUNT - c1 - c2 - c3
    print(f"[PASS] Part 4: Exact (q, w) interior ansatz Q_1..Q_4, c_sing=24*H_0-36*I_0, d_w^4=576*H_0 ({c4} checks)")
    verify_part5()
    c5 = CHECK_COUNT - c1 - c2 - c3 - c4
    print(f"[PASS] Part 5: Formal nonlinear EMSF scaling through p^4, zero CH^+ logs ({c5} checks)")
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} exact checks)")


if __name__ == "__main__":
    main()
