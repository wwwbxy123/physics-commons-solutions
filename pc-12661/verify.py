#!/usr/bin/env python3
"""Standalone offline verifier for PC-12661.

Uses only exact arithmetic (fractions.Fraction, SymPy, python-flint fmpz_mpoly)
and certified ball arithmetic (python-flint arb at 256-bit precision).
Contains no floating-point literals, no float-conversion calls, no assertion
statements, and no external file or network access.
"""

from __future__ import annotations

from fractions import Fraction
import sys

import flint
from flint import arb, ctx, fmpz_mpoly_ctx
import sympy as sp

ctx.prec = 256

CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean assertion raising RuntimeError on any non-True input."""
    global CHECK_COUNT
    if type(cond) is not bool or cond is False:
        raise RuntimeError(f"Verification check rejected: {msg}")
    CHECK_COUNT += 1


def aq(p: int | Fraction, q: int = 1) -> arb:
    """Exact rational converted rigorously to an arb ball."""
    if isinstance(p, Fraction):
        return arb(p.numerator) / arb(p.denominator * q)
    return arb(p) / arb(q)


def arb_zero(x: arb, tol_exp: int, msg: str) -> None:
    """Verify an arb ball contains 0 and has radius below 10^(-tol_exp)."""
    tol = arb(1) / (arb(10) ** tol_exp)
    require(x.is_finite(), f"{msg}: not finite")
    require(x.contains(0), f"{msg}: does not contain 0 ({x.str(12)})")
    require(x.abs_upper() < tol, f"{msg}: |x| too wide ({x.str(12)})")


def arb_lt(a: arb, b: arb, msg: str) -> None:
    """Verify two finite arb balls satisfy a < b strictly."""
    require(a.is_finite() and b.is_finite() and a < b, msg)


def arb_gt(a: arb, b: arb, msg: str) -> None:
    """Verify two finite arb balls satisfy a > b strictly."""
    require(a.is_finite() and b.is_finite() and a > b, msg)


def arb_center(x: arb) -> arb:
    """Return an exact arb point inside a finite arb ball."""
    require(x.is_finite(), "arb_center: non-finite")
    lo = x.lower()
    hi = x.upper()
    c = ((lo + hi) / arb(2)).lower()
    require(c.is_finite() and c.is_exact(), "arb_center not exact")
    require(x.contains(c), "arb_center outside ball")
    return c


def cert_bounds_str(x: arb, digits: int) -> tuple[str, str]:
    """Return verified decimal [lo, hi] strings with `digits` fractional digits."""
    require(x.is_finite(), "cert_bounds_str: non-finite")
    scale = 10 ** digits
    s_arb = arb(scale)
    lo_f = (x.lower() * s_arb).floor().lower().floor().unique_fmpz()
    hi_f = (x.upper() * s_arb).ceil().upper().ceil().unique_fmpz()
    require(lo_f is not None and hi_f is not None, "cert_bounds_str: fmpz lookup")
    lo_i = int(lo_f)
    hi_i = int(hi_f)
    require(arb(lo_i) / s_arb <= x, "cert_bounds_str: lower bound check")
    require(x <= arb(hi_i) / s_arb, "cert_bounds_str: upper bound check")

    def _fmt(n: int) -> str:
        sign = "-" if n < 0 else ""
        an = -n if n < 0 else n
        ip, fp = divmod(an, scale)
        return f"{sign}{ip}.{fp:0{digits}d}"

    return _fmt(lo_i), _fmt(hi_i)


def cert_trunc(x: arb, digits: int) -> str:
    """Verify x >= 0 lies strictly in (lo, lo + 10^-digits) and return lo."""
    require(x.is_finite() and x >= arb(0), "cert_trunc: x must be finite and nonnegative")
    lo_s, hi_s = cert_bounds_str(x, digits)
    scale = 10 ** digits
    s_arb = arb(scale)
    lo_i = int((x.lower() * s_arb).floor().lower().floor().unique_fmpz())
    hi_i = int((x.upper() * s_arb).ceil().upper().ceil().unique_fmpz())
    require(lo_i >= 0, f"cert_trunc: negative lower bound {lo_s}")
    require(hi_i - lo_i == 1, f"cert_trunc: digits not pinned [{lo_s}, {hi_s}]")
    arb_lt(arb(lo_i) / s_arb, x, f"cert_trunc: lower endpoint not strict [{lo_s}, {hi_s}]")
    arb_lt(x, arb(hi_i) / s_arb, f"cert_trunc: upper endpoint not strict [{lo_s}, {hi_s}]")
    return lo_s


class LCG:
    """Deterministic integer generator for reproducible rational test jets."""

    def __init__(self, seed: int) -> None:
        self.state = seed

    def next_int(self, lo: int, hi: int) -> int:
        self.state = (6364136223846793005 * self.state + 1442695040888963407) % (1 << 64)
        return lo + (self.state >> 33) % (hi - lo + 1)

    def next_frac(self, lo: int = -5, hi: int = 5, den: int = 7) -> Fraction:
        return Fraction(self.next_int(lo, hi), den)


class Jet2:
    """Truncated bivariate Taylor polynomial in (dx, dy) over arb up to degree `deg`.

    Coefficients are stored as c[(i, j)] representing the monomial coefficient
    of dx^i dy^j (so d/dx shifts (i, j) -> (i-1, j) multiplied by i).
    """

    __slots__ = ("c", "deg")

    def __init__(self, c: dict[tuple[int, int], arb], deg: int) -> None:
        self.deg = deg
        self.c = {k: v for k, v in c.items() if k[0] + k[1] <= deg}

    @staticmethod
    def const(v: arb | int, deg: int) -> Jet2:
        return Jet2({(0, 0): v if isinstance(v, arb) else arb(v)}, deg)

    def val(self) -> arb:
        return self.c.get((0, 0), arb(0))

    def trunc(self, deg: int) -> Jet2:
        return Jet2(self.c, deg if deg < self.deg else self.deg)

    def _as_jet(self, other: Jet2 | arb | int) -> Jet2:
        if isinstance(other, Jet2):
            return other
        return Jet2.const(other, self.deg)

    def __neg__(self) -> Jet2:
        return Jet2({k: -v for k, v in self.c.items()}, self.deg)

    def __add__(self, other: Jet2 | arb | int) -> Jet2:
        o = self._as_jet(other)
        d = self.deg if self.deg < o.deg else o.deg
        out: dict[tuple[int, int], arb] = {}
        for k, v in self.c.items():
            if k[0] + k[1] <= d:
                out[k] = v
        for k, v in o.c.items():
            if k[0] + k[1] <= d:
                out[k] = out[k] + v if k in out else v
        return Jet2(out, d)

    def __radd__(self, other: arb | int) -> Jet2:
        return self.__add__(other)

    def __sub__(self, other: Jet2 | arb | int) -> Jet2:
        return self.__add__(-self._as_jet(other))

    def __rsub__(self, other: arb | int) -> Jet2:
        return (-self).__add__(other)

    def __mul__(self, other: Jet2 | arb | int) -> Jet2:
        if isinstance(other, (int, arb)):
            s = other if isinstance(other, arb) else arb(other)
            return Jet2({k: v * s for k, v in self.c.items()}, self.deg)
        d = self.deg if self.deg < other.deg else other.deg
        out: dict[tuple[int, int], arb] = {}
        for (i1, j1), v1 in self.c.items():
            if i1 + j1 > d:
                continue
            for (i2, j2), v2 in other.c.items():
                i3, j3 = i1 + i2, j1 + j2
                if i3 + j3 <= d:
                    key = (i3, j3)
                    prod = v1 * v2
                    out[key] = out[key] + prod if key in out else prod
        return Jet2(out, d)

    def __rmul__(self, other: arb | int) -> Jet2:
        return self.__mul__(other)

    def inv(self) -> Jet2:
        a0 = self.val()
        inv0 = arb(1) / a0
        eps = (self - a0) * inv0
        res = Jet2.const(1, self.deg)
        term = Jet2.const(1, self.deg)
        for _ in range(1, self.deg + 1):
            term = -(term * eps)
            res = res + term
        return res * inv0

    def __truediv__(self, other: Jet2 | arb | int) -> Jet2:
        if isinstance(other, (int, arb)):
            s = other if isinstance(other, arb) else arb(other)
            return self * (arb(1) / s)
        return self * other.inv()

    def __rtruediv__(self, other: arb | int) -> Jet2:
        return self.inv() * other

    def exp(self) -> Jet2:
        a0 = self.val()
        e0 = a0.exp()
        eps = self - a0
        res = Jet2.const(1, self.deg)
        term = Jet2.const(1, self.deg)
        for k in range(1, self.deg + 1):
            term = (term * eps) / arb(k)
            res = res + term
        return res * e0

    def sqrt(self) -> Jet2:
        a0 = self.val()
        arb_gt(a0, arb(0), "Jet2.sqrt on non-positive ball")
        s0 = a0.sqrt()
        eps = (self - a0) / a0
        res = Jet2.const(1, self.deg)
        term = Jet2.const(1, self.deg)
        coeff = Fraction(1, 1)
        for k in range(1, self.deg + 1):
            coeff = coeff * (Fraction(1, 2) - (k - 1)) / k
            term = term * eps
            res = res + term * aq(coeff)
        return res * s0

    def d(self, axis: int) -> Jet2:
        """Partial derivative: axis 0 -> x, axis 1 -> y, axis >= 2 -> 0."""
        nd = self.deg - 1
        if axis == 0:
            return Jet2({(i - 1, j): v * arb(i) for (i, j), v in self.c.items() if i >= 1}, nd)
        if axis == 1:
            return Jet2({(i, j - 1): v * arb(j) for (i, j), v in self.c.items() if j >= 1}, nd)
        return Jet2({}, nd)


def make_rjet(rng: LCG, deg: int, pos: bool = False) -> Jet2:
    c: dict[tuple[int, int], arb] = {}
    for i in range(deg + 1):
        for j in range(deg + 1 - i):
            if i == 0 and j == 0 and pos:
                c[(0, 0)] = aq(rng.next_int(3, 12), 5)
            else:
                c[(i, j)] = aq(rng.next_frac(-4, 4, 7))
    return Jet2(c, deg)


def jet_sin(t0: arb, deg: int, axis: int) -> Jet2:
    s, c = t0.sin(), t0.cos()
    vals = [s, c, -s, -c]
    out: dict[tuple[int, int], arb] = {}
    fact = 1
    for k in range(deg + 1):
        if k > 0:
            fact *= k
        key = (k, 0) if axis == 0 else (0, k)
        out[key] = vals[k % 4] / arb(fact)
    return Jet2(out, deg)


def jet_cos(t0: arb, deg: int, axis: int) -> Jet2:
    s, c = t0.sin(), t0.cos()
    vals = [c, -s, -c, s]
    out: dict[tuple[int, int], arb] = {}
    fact = 1
    for k in range(deg + 1):
        if k > 0:
            fact *= k
        key = (k, 0) if axis == 0 else (0, k)
        out[key] = vals[k % 4] / arb(fact)
    return Jet2(out, deg)


def christoffel_n(g: list[list[Jet2]], gi: list[list[Jet2]], deriv_map: list[int]) -> list[list[list[Jet2]]]:
    n = len(g)
    d = g[0][0].deg - 1
    dg = [[[g[i][j].d(deriv_map[k]) for k in range(n)] for j in range(n)] for i in range(n)]
    gam = [[[Jet2.const(0, d) for _ in range(n)] for _ in range(n)] for _ in range(n)]
    half = aq(1, 2)
    for k in range(n):
        for i in range(n):
            for j in range(i, n):
                acc = Jet2.const(0, d)
                for l in range(n):
                    acc = acc + gi[k][l] * (dg[l][j][i] + dg[l][i][j] - dg[i][j][l])
                gam[k][i][j] = acc * half
                gam[k][j][i] = gam[k][i][j]
    return gam


def ricci_tensor_val(gam: list[list[list[Jet2]]], deriv_map: list[int]) -> list[list[arb]]:
    n = len(gam)
    ric = [[arb(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            acc = arb(0)
            for k in range(n):
                acc = acc + gam[k][i][j].d(deriv_map[k]).val() - gam[k][i][k].d(deriv_map[j]).val()
                for l in range(n):
                    acc = acc + gam[k][k][l].val() * gam[l][i][j].val() - gam[k][j][l].val() * gam[l][i][k].val()
            ric[i][j] = acc
            ric[j][i] = acc
    return ric


def ricci_scalar_val(gi: list[list[Jet2]], gam: list[list[list[Jet2]]], deriv_map: list[int]) -> arb:
    ric = ricci_tensor_val(gam, deriv_map)
    n = len(gi)
    acc = arb(0)
    for i in range(n):
        for j in range(n):
            acc = acc + gi[i][j].val() * ric[i][j]
    return acc


def mat_inv_jet(mat: list[list[Jet2]]) -> list[list[Jet2]]:
    """Gauss-Jordan inversion of a small matrix of Jet2 with exact pivoting."""
    n = len(mat)
    d = mat[0][0].deg
    for i in range(n):
        for j in range(n):
            require(mat[i][j].val().is_finite(), f"mat_inv_jet non-finite input at ({i}, {j})")
    aug = [[mat[i][j] for j in range(n)] + [Jet2.const(1 if i == j else 0, d) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = col
        piv_val = aug[col][col].val()
        require(piv_val.is_finite(), f"mat_inv_jet non-finite entry at ({col}, {col})")
        best = piv_val.abs_lower()
        require(best.is_finite(), f"mat_inv_jet non-finite pivot bound at ({col}, {col})")
        for row in range(col + 1, n):
            row_val = aug[row][col].val()
            require(row_val.is_finite(), f"mat_inv_jet non-finite entry at ({row}, {col})")
            cand = row_val.abs_lower()
            require(cand.is_finite(), f"mat_inv_jet non-finite pivot bound at ({row}, {col})")
            if cand > best:
                best = cand
                piv = row
        arb_gt(best, arb(0), f"mat_inv_jet singular pivot at col {col}")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = aug[col][col].inv()
        for j in range(2 * n):
            aug[col][j] = aug[col][j] * inv_p
        for row in range(n):
            if row != col:
                fac = aug[row][col]
                for j in range(2 * n):
                    aug[row][j] = aug[row][j] - fac * aug[col][j]
    return [row[n:] for row in aug]


# ---------------------------------------------------------------------------
# Section 1: Brill geometry, ADM mass, inversion, doubling, and CN bound
# ---------------------------------------------------------------------------
def verify_section_1() -> None:
    print("[Sec 1] Brill metric, H_S, ADM mass, inversion, doubling, CN bound")
    r, th, r0 = sp.symbols("r th r0", positive=True)
    U = sp.Function("U")(r, th)
    al = sp.Function("al")(r, th)
    Ar = sp.Function("Ar")(r, th)
    Ath = sp.Function("Ath")(r, th)
    P = sp.exp(-2 * U + 2 * al)
    X = r**2 * sp.sin(th)**2 * sp.exp(-2 * U)
    # Metric in (r, th, phi): P(dr^2 + r^2 dth^2) + X(dphi + Ar dr + Ath dth)^2
    g = sp.Matrix([
        [P + X * Ar**2, X * Ar * Ath, X * Ar],
        [X * Ar * Ath, r**2 * P + X * Ath**2, X * Ath],
        [X * Ar, X * Ath, X],
    ])
    det_g = sp.expand(g.det())
    require(sp.simplify(det_g - r**2 * P**2 * X) == 0, "Brill det(g)")
    # Unit normal to S_r pointing to increasing r: nu = e^{U-al} (d_r - Ar d_phi)
    nu = sp.Matrix([sp.exp(U - al), 0, -Ar * sp.exp(U - al)])
    require(sp.simplify((nu.T * g * nu)[0, 0] - 1) == 0, "nu unit norm")
    require(sp.simplify((g * nu)[1]) == 0, "nu perp d_th")
    require(sp.simplify((g * nu)[2]) == 0, "nu perp d_phi")
    sqg = r**2 * sp.sin(th) * sp.exp(-3 * U + 2 * al)
    H_Sr = sp.simplify(sp.diff(sqg * nu[0], r) / sqg)
    H_exp = sp.exp(U - al) * (sp.Rational(2, 1) / r + sp.diff(al, r) - 2 * sp.diff(U, r))
    require(sp.simplify(H_Sr - H_exp) == 0, "exact H_{S_r} independent of Ar")
    # Confirm BKS (2.3) denominator differs when Ar != 0 and equals g_rr^{1/2}
    require(sp.simplify(g[0, 0] - (P + X * Ar**2)) == 0, "g_rr has Ar^2")
    require(sp.simplify((P + X * Ar**2) - P) != 0, "BKS (2.3) differs for Ar != 0")

    # Linearized ADM mass integrand on S_R in Cartesian coordinates (x, y, z)
    x, y, z = sp.symbols("x y z", real=True)
    rho = sp.sqrt(x**2 + y**2)
    rs = sp.sqrt(x**2 + y**2 + z**2)
    Uc = sp.Function("Uc")(rho, z)
    ac = sp.Function("ac")(rho, z)
    Bc = sp.Function("Bc")(rho, z)
    Ac = sp.Function("Ac")(rho, z)
    # Linearized h_{ij} of e^{-2U+2a}(drho^2+dz^2) + rho^2 e^{-2U}(dphi + rho B drho + A dz)^2
    # Note rho^2 dphi = -y dx + x dy, rho drho = x dx + y dy
    # drho^2 = (x^2 dx^2 + 2xy dx dy + y^2 dy^2)/rho^2
    # 2 rho^2 dphi (rho B drho + A dz) = 2 (-y dx + x dy)(B(x dx + y dy) + A dz)
    h = sp.Matrix([
        [-2 * Uc + 2 * ac * x**2 / rho**2 - 2 * x * y * Bc,
         2 * ac * x * y / rho**2 + (x**2 - y**2) * Bc,
         -y * Ac],
        [2 * ac * x * y / rho**2 + (x**2 - y**2) * Bc,
         -2 * Uc + 2 * ac * y**2 / rho**2 + 2 * x * y * Bc,
         x * Ac],
        [-y * Ac, x * Ac, -2 * Uc + 2 * ac],
    ])
    coords = [x, y, z]
    adm_int = sum(
        (sp.diff(h[i, j], coords[i]) - sp.diff(h[i, i], coords[j])) * coords[j] / rs
        for i in range(3) for j in range(3)
    )
    dr_U = (x * sp.diff(Uc, x) + y * sp.diff(Uc, y) + z * sp.diff(Uc, z)) / rs
    dr_a = (x * sp.diff(ac, x) + y * sp.diff(ac, y) + z * sp.diff(ac, z)) / rs
    adm_exp = 4 * (dr_U - sp.Rational(1, 2) * dr_a + ac / (2 * rs))
    require(sp.cancel(adm_int - adm_exp) == 0, "linearized ADM mass integrand on S_R (incl. B, A = 0)")

    # Spherical inversion pullback of A_rho drho + A_z dz (correcting BKS (2.16))
    rt, zt, Arho, Az = sp.symbols("rt zt Arho Az", real=True)
    r2t = rt**2 + zt**2
    rho_inv = r0**2 * rt / r2t
    z_inv = r0**2 * zt / r2t
    At_rho = sp.cancel(Arho * sp.diff(rho_inv, rt) + Az * sp.diff(z_inv, rt))
    At_z = sp.cancel(Arho * sp.diff(rho_inv, zt) + Az * sp.diff(z_inv, zt))
    At_rho_exp = r0**2 * ((zt**2 - rt**2) * Arho - 2 * rt * zt * Az) / r2t**2
    At_z_exp = r0**2 * ((rt**2 - zt**2) * Az - 2 * rt * zt * Arho) / r2t**2
    require(sp.cancel(At_rho - At_rho_exp) == 0, "inversion At_rho")
    require(sp.cancel(At_z - At_z_exp) == 0, "inversion At_z")
    # Radial component flips sign across r_tilde = r0:
    At_rad = sp.cancel((rt * At_rho + zt * At_z) / r2t)
    A_rad = (rt * Arho + zt * Az) / r2t
    require(sp.cancel(At_rad + (r0**2 / r2t) * A_rad) == 0, "inversion flips A_r")

    # Phi = 1 + r0^2 / r^2: R^4-harmonicity, Robin BC, doubling U-identity, CN bound
    Phi = 1 + r0**2 / r**2
    lap4_Phi = sp.diff(Phi, r, 2) + 3 * sp.diff(Phi, r) / r
    require(sp.cancel(lap4_Phi) == 0, "Phi is R^4-harmonic")
    require(sp.cancel((sp.diff(Phi, r) + Phi / r0).subs(r, r0)) == 0, "Phi Robin BC at r0")
    require(Phi.subs(r, r0) == 2, "Phi(r0) = 2")
    # Psi = Phi * r * sin(th): 2D harmonic and Neumann BC at r0
    Psi_s = (r + r0**2 / r) * sp.sin(th)
    lap2_Psi = sp.diff(Psi_s, r, 2) + sp.diff(Psi_s, r) / r + sp.diff(Psi_s, th, 2) / r**2
    require(sp.cancel(lap2_Psi) == 0, "Psi is 2D harmonic")
    require(sp.cancel(sp.diff(Psi_s, r).subs(r, r0)) == 0, "Psi Neumann BC at r0")
    # Doubling identity: (1/8pi) * 4pi * int_{r0}^inf (4 r0^2 / r^4) r^2 dr == 2 r0
    Ur, Ut = sp.symbols("Ur Ut", real=True)
    dbl_u = (Ur**2 + Ut**2) + (r0**2 / r**2) * ((-Ur + 2 / r)**2 + Ut**2)
    cn_u = Phi * (Ur**2 + Ut**2) + 2 * sp.diff(Phi, r) * Ur + 4 * r0**2 / r**4
    require(sp.cancel(dbl_u - cn_u) == 0, "doubling |DU|^2 pointwise identity")
    require(sp.Rational(1, 2) * sp.integrate(4 * r0**2 / r**2, (r, r0, sp.oo)) == 2 * r0, "doubling 2 r0 term")
    # Chrusciel-Nguyen completed square
    cn_sq = Phi * (Ur - 2 * r0**2 / (r * (r**2 + r0**2)))**2 + Phi * Ut**2 + 4 * r0**2 / (r**2 * (r**2 + r0**2))
    require(sp.cancel(dbl_u - cn_sq) == 0, "CN completed square")
    require(sp.Rational(1, 2) * sp.integrate(4 * r0**2 / (r**2 + r0**2), (r, r0, sp.oo)) == sp.pi * r0 / 2, "CN pi*r0/2")
    print("  OK: Brill det, H_{S_r}, ADM integrand, inversion, Phi doubling, CN pi*r0/2")


# ---------------------------------------------------------------------------
# Section 2: Potentials, conserved J, DKWY sign, duality, EM tail, extreme KN
# ---------------------------------------------------------------------------
def verify_section_2() -> None:
    print("[Sec 2] Potentials, conserved J, duality, cutoff, and 4-var extreme KN")
    x, y, z = sp.symbols("x y z", real=True)
    rho2 = x**2 + y**2
    eta = [-y, x, 0]

    def curl(v: list[sp.Expr]) -> list[sp.Expr]:
        return [
            sp.diff(v[2], y) - sp.diff(v[1], z),
            sp.diff(v[0], z) - sp.diff(v[2], x),
            sp.diff(v[1], x) - sp.diff(v[0], y),
        ]

    def div(v: list[sp.Expr]) -> sp.Expr:
        return sp.diff(v[0], x) + sp.diff(v[1], y) + sp.diff(v[2], z)

    def cross(u: list[sp.Expr], v: list[sp.Expr]) -> list[sp.Expr]:
        return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]

    def dot(u: list[sp.Expr], v: list[sp.Expr]) -> sp.Expr:
        return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

    # General axisymmetric A and E (not assuming div E = 0)
    a1, a2, a3 = sp.Function("a1")(rho2, z), sp.Function("a2")(rho2, z), sp.Function("a3")(rho2, z)
    e1, e2, e3 = sp.Function("e1")(rho2, z), sp.Function("e2")(rho2, z), sp.Function("e3")(rho2, z)
    Av = [a1 * x - a2 * y, a1 * y + a2 * x, a3]
    Ev = [e1 * x - e2 * y, e1 * y + e2 * x, e3]
    Bv = curl(Av)
    Aeta = dot(Av, eta)
    # Exact identity: (E x B).eta = -div((A.eta) E) + (A.eta) div(E)
    id_dkwy = sp.expand(dot(cross(Ev, Bv), eta) + div([Aeta * Ev[i] for i in range(3)]) - Aeta * div(Ev))
    require(id_dkwy == 0, "general axisymmetric (E x B).eta identity")
    # Also check d(-A.eta) == B x eta == iota_eta (*B)
    bxe = cross(Bv, eta)
    for i, var in enumerate((x, y, z)):
        require(sp.expand(sp.diff(-Aeta, var) - bxe[i]) == 0, f"d(-A.eta) == B x eta [{i}]")
    # Confirm nonzero divergence check distinguishing coeff 1 from 4 and - from +
    Av_c = [-y * (z + rho2), x * (z + rho2), z * rho2]
    Ev_c = [x * (2 * z + 1), y * (2 * z + 1), rho2 - 3 * z**2]
    Bv_c = curl(Av_c)
    Ae_c = dot(Av_c, eta)
    require(sp.expand(dot(cross(Ev_c, Bv_c), eta) - (div([Ae_c * Ev_c[i] for i in range(3)]) + 4 * Ae_c * div(Ev_c))) != 0,
            "DKWY (2.17) printed sign/factor differs")

    # Orthonormal-frame div(K(eta) + psi E - chi B) = 0 and d(omega) = 2 dchi ^ dpsi
    E1, E2, B1, B2, etan = sp.symbols("E1 E2 B1 B2 etan", real=True)
    dchi = (etan * E2, -etan * E1)
    dpsi = (etan * B2, -etan * B1)
    div_J = -2 * etan * (E1 * B2 - E2 * B1) + (dpsi[0] * E1 + dpsi[1] * E2) - (dchi[0] * B1 + dchi[1] * B2)
    require(sp.expand(div_J) == 0, "div(K(eta) + psi E - chi B) = 0")
    wedge_cp = dchi[0] * dpsi[1] - dchi[1] * dpsi[0]
    require(sp.expand(2 * wedge_cp - 2 * etan**2 * (E1 * B2 - E2 * B1)) == 0, "d(omega) = 2 dchi ^ dpsi")

    # SO(2) duality invariance
    chi, psi, dc1, dc2, dp1, dp2, ct, st, QE, QB = sp.symbols("chi psi dc1 dc2 dp1 dp2 ct st QE QB", real=True)
    chip = ct * chi - st * psi
    psip = st * chi + ct * psi
    dcp1, dpp1 = ct * dc1 - st * dp1, st * dc1 + ct * dp1
    require(sp.expand((chip * dpp1 - psip * dcp1) - (ct**2 + st**2) * (chi * dp1 - psi * dc1)) == 0, "duality omega")
    require(sp.expand((dcp1**2 + dpp1**2) - (ct**2 + st**2) * (dc1**2 + dp1**2)) == 0, "duality norm")
    require(sp.expand(chip.subs({chi: QE, psi: QB, ct: QB, st: QE}, simultaneous=True)) == 0, "duality chi'=0 on axis")
    require(sp.expand(psip.subs({chi: QE, psi: QB, ct: QB, st: QE}, simultaneous=True) - (QE**2 + QB**2)) == 0,
            "duality psi'=Q on axis")

    # Potential cutoff identity on Sigma_j x [T_k + 2, T_k + 3]
    v, vc, pc, dv, dc, dp, zet, dzet = sp.symbols("v vc pc dv dc dp zet dzet", real=True)
    om = dv + chi * dp - psi * dc
    chi_z = zet * chi
    psi_z = pc + zet * (psi - pc)
    dv_z = zet * dv + (v - vc) * dzet
    dc_z = zet * dc + chi * dzet
    dp_z = zet * dp + (psi - pc) * dzet
    om_z = dv_z + chi_z * dp_z - psi_z * dc_z
    om_z_exp = zet * om + zet * (zet - 1) * (chi * dp - (psi - pc) * dc) + (v - vc - pc * chi) * dzet
    require(sp.expand(om_z - om_z_exp) == 0, "cutoff omega_zeta identity")
    require(sp.expand((dv - pc * dc) - (om - chi * dp + (psi - pc) * dc)) == 0, "d(v - vc - pc chi) identity")

    # O(r^{-2}) flat-background Maxwell tail flux discrepancy
    c, t = sp.symbols("c t", real=True)
    Er_r2 = c * sp.cos(t)
    Br_r2 = c * (3 * sp.cos(t)**2 - 1)
    chi_t = -c * sp.sin(t)**2 / 2
    psi_t = -c * sp.cos(t) * sp.sin(t)**2
    require(sp.trigsimp(sp.diff(chi_t, t) + sp.sin(t) * Er_r2) == 0, "EM tail dchi")
    require(sp.trigsimp(sp.diff(psi_t, t) + sp.sin(t) * Br_r2) == 0, "EM tail dpsi")
    require(chi_t.subs(t, 0) == 0 and chi_t.subs(t, sp.pi) == 0, "EM tail Q_E = 0")
    require(psi_t.subs(t, 0) == 0 and psi_t.subs(t, sp.pi) == 0, "EM tail Q_B = 0")
    J_em = sp.integrate((psi_t * Er_r2 - chi_t * Br_r2) * sp.sin(t), (t, 0, sp.pi)) / 4
    J_em_alt = sp.integrate(psi_t * Er_r2 * sp.sin(t), (t, 0, sp.pi)) / 2
    require(J_em == -sp.Rational(2, 15) * c**2, "EM tail J_em = -2 c^2 / 15")
    require(J_em_alt == -sp.Rational(2, 15) * c**2, "EM tail J_em_alt = -2 c^2 / 15")

    # Full 4-variable (r, u=cos(th), m, a) exact integer-polynomial verification
    # of extreme Kerr-Newman (q^2 = m^2 - a^2): U_0 bounds, Brill identity (I(Psi_0)=8*pi*m),
    # and all four Euler-Lagrange equations.
    Rctx = fmpz_mpoly_ctx.get(("r", "u", "m", "a"), "lex")
    r, u, m, a = Rctx.gens()
    rt = r + m
    s2 = 1 - u * u
    Sig = rt * rt + a * a * u * u
    A = (rt * rt + a * a) * (rt * rt + a * a) - a * a * r * r * s2
    q2 = m * m - a * a
    require(A == (rt * rt + a * a) * Sig + a * a * s2 * (2 * m * rt - q2), "KN A/Sig identity")
    require(2 * m * rt - q2 == 2 * m * r + m * m + a * a, "KN 2m rt - q^2 > 0")
    require(A - rt * rt * Sig == a * a * Sig + a * a * s2 * (2 * m * r + m * m + a * a), "KN U_0 lower bound")
    require((m * r + m * m + a * a) * rt - m * (rt * rt + a * a) == r * a * a, "KN U_0 upper bound")
    up_poly = (m * r + m * m + a * a) * (m * r + m * m + a * a) * Sig - m * m * A
    require(all(int(cf) > 0 for cf in up_poly.coeffs()), "KN upper bound poly all positive coeffs")
    # Strict theta-dependence of U_0 for a != 0:
    du_num = A.derivative(1) * Sig - A * Sig.derivative(1)
    require(du_num == -2 * u * a * a * (rt * rt + a * a) * (2 * m * r + m * m + a * a), "KN d_u(A/Sig)")

    Sr, Su = Sig.derivative(0), Sig.derivative(1)
    Ar, Au = A.derivative(0), A.derivative(1)
    lapS = (r * r * Sr).derivative(0) * Sig - r * r * Sr * Sr + (s2 * Su).derivative(1) * Sig - s2 * Su * Su
    lapA = (r * r * Ar).derivative(0) * A - r * r * Ar * Ar + (s2 * Au).derivative(1) * A - s2 * Au * Au
    # W = U_0 - alpha_0 / 2 = ln r - (1/4) ln A, alpha_0 = ln Sig - (1/2) ln A
    t_2DW = 4 * A * A - lapA
    t_al = 2 * A * (r * Sr - u * Su) - Sig * (r * Ar - u * Au)
    Sig2 = Sig * Sig
    Sig3 = Sig2 * Sig
    Sig4 = Sig2 * Sig2
    A2 = A * A
    LHS_num = 2 * Sig4 * t_2DW + 2 * Sig3 * A * t_al
    U0r_n = 2 * Sig * A + r * Sr * A - r * Sig * Ar
    U0u_n = Su * A - Sig * Au
    t_U = Sig2 * (U0r_n * U0r_n + s2 * U0u_n * U0u_n)
    Vn = m * a * u * (3 - u * u) * Sig - a * (q2 * rt - m * a * a * s2) * u * s2
    Cn = -a * rt * s2
    Pn = (rt * rt + a * a) * u
    omr_n = Vn.derivative(0) * Sig - Vn * Sr + q2 * (Cn * Pn.derivative(0) - Pn * Cn.derivative(0))
    omu_n = Vn.derivative(1) * Sig - Vn * Su + q2 * (Cn * Pn.derivative(1) - Pn * Cn.derivative(1))
    t_om = 4 * Sig2 * (r * r * omr_n * omr_n + s2 * omu_n * omu_n)
    cr_n, cu_n = Cn.derivative(0) * Sig - Cn * Sr, Cn.derivative(1) * Sig - Cn * Su
    pr_n, pu_n = Pn.derivative(0) * Sig - Pn * Sr, Pn.derivative(1) * Sig - Pn * Su
    t_em = 4 * Sig * A * s2 * q2 * (r * r * (cr_n * cr_n + pr_n * pr_n) + s2 * (cu_n * cu_n + pu_n * pu_n))
    require(s2 * s2 * LHS_num == s2 * s2 * t_U + t_om + t_em, "4-var KN Brill divergence identity")
    # Also check alpha_0 = 0 on u = +-1 (Sig^2 - A divisible by s2) and 2 r^2 W_r -> 2 m
    _, rem_al = divmod(Sig2 - A, s2)
    require(rem_al == 0, "KN alpha_0 vanishes on axis")
    # 2 r^2 W_r = r (4 A - r Ar) / (2 A); check leading coeff in r of r(4A - r Ar) - 4 m A has deg <= 3
    wr_rem = r * (4 * A - r * Ar) - 4 * m * A
    require(wr_rem.degrees()[0] <= 3, "KN 2 r^2 W_r = 2 m + O(r^{-1})")
    require(A.degrees()[0] == 4 and (Sig2 - A).degrees()[0] <= 2, "KN alpha_0 = O(r^{-2})")
    # All four EL equations of I(Psi_0)
    DU0_n = 2 * Sig2 * (2 * Sig2 * A2 + A2 * lapS - Sig2 * lapA)
    require(s2 * s2 * DU0_n == 2 * t_om + t_em, "4-var KN EL_U")
    q_omr, rem_omr = divmod(omr_n, s2 * s2)
    q_omu, rem_omu = divmod(omu_n, s2)
    require(rem_omr == 0 and rem_omu == 0, "KN omega axis divisibility")
    el_v = ((r * r * q_omr).derivative(0) * A - 2 * r * r * q_omr * Ar
            + q_omu.derivative(1) * A - 2 * q_omu * Au)
    require(el_v == 0, "4-var KN EL_v")
    q_cr, rem_cr = divmod(cr_n, s2)
    q_pr, rem_pr = divmod(pr_n, s2)
    require(rem_cr == 0 and rem_pr == 0, "KN dchi, dpsi axis divisibility")
    AS = A * Sig
    div_c = (r * r * q_cr).derivative(0) * AS - r * r * q_cr * AS.derivative(0) + cu_n.derivative(1) * AS - cu_n * AS.derivative(1)
    div_p = (r * r * q_pr).derivative(0) * AS - r * r * q_pr * AS.derivative(0) + pu_n.derivative(1) * AS - pu_n * AS.derivative(1)
    om_dp = r * r * q_omr * pr_n + q_omu * pu_n
    om_dc = r * r * q_omr * cr_n + q_omu * cu_n
    require(div_c == 2 * om_dp, "4-var KN EL_chi")
    require(div_p == -2 * om_dc, "4-var KN EL_psi")
    # Confirm KW (B.7) swapped-gradient form is nonzero
    require(div_c != 2 * om_dc and div_p != -2 * om_dp, "KW (B.7) swap differs")
    print("  OK: DKWY sign, duality, cutoff, J_em = -2*c^2/15, 4-var KN Brill & 4 EL eqs")


# ---------------------------------------------------------------------------
# Section 3: Shift-free graph identities (symbolic + 256-bit arb 2D jets)
# ---------------------------------------------------------------------------
def verify_section_3() -> None:
    print("[Sec 3] Shift-free twist/Maxwell, Jang, Cha-Khuri (H_0 != 0), tilt-gradient")
    # Symbolic algebraic identities in g-orthonormal frame (e_1, e_2, e_3)
    p1, p2, tau, K13, K23 = sp.symbols("p1 p2 tau K13 K23", real=True)
    E1, E2, E3, B1, B2, B3 = sp.symbols("E1 E2 E3 B1 B2 B3", real=True)
    W2 = 1 + p1**2 + p2**2
    W = sp.sqrt(W2)
    w1, w2 = p1 / W, p2 / W
    h13, h23 = -tau * w2, tau * w1
    T13, T23 = h13 - K13, h23 - K23
    # 2|T_{perp 3}|_{bar g}^2 + 2 q(e_3)^2 == 2|T_{perp 3}|_g^2
    Tbg_p3 = (T13**2 + T23**2) - (w1 * T13 + w2 * T23)**2
    qe3 = w1 * T13 + w2 * T23
    require(sp.expand(2 * Tbg_p3 + 2 * qe3**2 - 2 * (T13**2 + T23**2)) == 0, "T_{perp 3} + q(e_3)")
    # Twist cancellation
    om_bg2 = (K23**2 + K13**2) - (w1 * K23 - w2 * K13)**2
    twist_lhs = 2 * (T13**2 + T23**2) + 2 * tau**2 / W2
    twist_rhs = 2 * om_bg2 + 2 * (tau - (w1 * K23 - w2 * K13))**2
    require(sp.cancel(twist_lhs - twist_rhs) == 0, "symbolic shift-free twist cancellation")
    # Maxwell cancellation (with 16pi(mu - J(w)) = 2(|E|^2+|B|^2) + 4(E x B).w)
    ExB1 = E2 * B3 - E3 * B2
    ExB2 = E3 * B1 - E1 * B3
    dchi_bg2 = (E2**2 + E1**2) - (w1 * E2 - w2 * E1)**2
    dpsi_bg2 = (B2**2 + B1**2) - (w1 * B2 - w2 * B1)**2
    max_lhs = 2 * (E1**2 + E2**2 + E3**2 + B1**2 + B2**2 + B3**2) + 4 * (w1 * ExB1 + w2 * ExB2)
    max_rhs = 2 * (dchi_bg2 + dpsi_bg2) + 2 * (B3 + w1 * E2 - w2 * E1)**2 + 2 * (E3 - (w1 * B2 - w2 * B1))**2
    require(sp.cancel(max_lhs - max_rhs) == 0, "symbolic Maxwell cancellation")

    # Pointwise square-completion for standard Jang (H_J = 0, u = 1)
    s, a, b, c, u1, u2 = sp.symbols("s a b c u1 u2", real=True)
    d = -a - c
    Trem2 = a**2 + c**2 + d**2 + 2 * b**2
    qp2 = (s * a)**2 + (s * b)**2
    sq_lhs = 4 * (u1**2 + u2**2) + 4 * qp2 + 4 * (s * a * u1 + s * b * u2) + 2 * Trem2
    sq_sos = (
        (3 + sp.Rational(3, 1) / (4 * s**2 + 3)) * (u1**2 + u2**2)
        + s**2 / ((s**2 + 1) * (4 * s**2 + 3)) * u2**2
        + (4 * s**2 + 3) * (a + 2 * s * u1 / (4 * s**2 + 3))**2
        + 4 * (s**2 + 1) * (b + s * u2 / (2 * (s**2 + 1)))**2
        + 4 * (c + a / 2)**2
    )
    require(sp.cancel(sq_lhs - sq_sos) == 0, "Jang square-completion exact SOS")

    # Pointwise |T_rem|_g^2 - H_0^2 >= -(2/3) H_0^2
    t11, t22, t33, t12 = sp.symbols("t11 t22 t33 t12", real=True)
    H0s = t11 + t22 + t33
    rem_sos = (t11**2 + t22**2 + t33**2 + 2 * t12**2 - H0s**2) + sp.Rational(2, 3) * H0s**2
    rem_exp = sp.Rational(1, 3) * ((t11 - t22)**2 + (t22 - t33)**2 + (t33 - t11)**2) + 2 * t12**2
    require(sp.expand(rem_sos - rem_exp) == 0, "|T_rem|^2 - H_0^2 >= -(2/3) H_0^2")

    # Pointwise tilt-gradient bound: 4 |grad sqrt(uW)|^2 <= uW (h11^2 + 2 h12^2 + 2 |bar_grad ln u|^2)
    h11, h12, lu1, lu2 = sp.symbols("h11 h12 lu1 lu2", real=True)
    Ws = sp.sqrt(1 + s**2)
    e1_ln = (s / Ws) * h11 + lu1 / (1 + s**2)
    e2_ln = (s / Ws) * h12 + lu2
    tilt_diff = (h11**2 + 2 * h12**2 + 2 * (lu1**2 / (1 + s**2) + lu2**2)) - (e1_ln**2 + e2_ln**2)
    tilt_sos = (
        (h11 / Ws - s * lu1 / (1 + s**2))**2
        + lu1**2 / (1 + s**2)
        + ((s / Ws) * h12 - lu2)**2
        + 2 * h12**2 / (1 + s**2)
    )
    require(sp.cancel(tilt_diff - tilt_sos) == 0, "tilt-gradient exact SOS")

    # 256-bit arb 2D Taylor-jet checks on 6 generic axisymmetric Brill metrics
    # (3 with f|_S constant and s > 0, s < 0, s = 0; 3 with completely generic f)
    rng = LCG(126612026)
    dmap = [0, 1, 2]
    tilt_hits = 0
    for trial in range(6):
        rho = Jet2({(0, 0): aq(rng.next_int(3, 9), 2), (1, 0): arb(1)}, 2)
        Uj = make_rjet(rng, 2)
        alj = make_rjet(rng, 2)
        arj = make_rjet(rng, 2)
        azj = make_rjet(rng, 2)
        Pj = (Uj * (-2) + alj * 2).exp()
        Xj = rho * rho * (Uj * (-2)).exp()
        uj = make_rjet(rng, 2, pos=True)
        fj = make_rjet(rng, 3)
        on_bdy = trial < 3
        if on_bdy:
            for k in list(fj.c.keys()):
                if k[0] == 0 and k[1] >= 1:
                    fj.c[k] = arb(0)
            fj.c[(1, 0)] = [aq(-7, 4), aq(5, 3), arb(0)][trial]
        Kj: list[list[Jet2]] = [[Jet2.const(0, 1) for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(i, 3):
                Kj[i][j] = make_rjet(rng, 1)
                Kj[j][i] = Kj[i][j]
        gj = [
            [Pj + Xj * arj * arj, Xj * arj * azj, Xj * arj],
            [Xj * arj * azj, Pj + Xj * azj * azj, Xj * azj],
            [Xj * arj, Xj * azj, Xj],
        ]
        invP = Pj.inv()
        gij = [
            [invP, Jet2.const(0, 2), -arj * invP],
            [Jet2.const(0, 2), invP, -azj * invP],
            [-arj * invP, -azj * invP, Xj.inv() + (arj * arj + azj * azj) * invP],
        ]
        Gj = christoffel_n(gj, gij, dmap)
        Rg = ricci_scalar_val(gij, Gj, dmap)
        sg = Pj * Xj.sqrt()

        # Check Brill scalar curvature formula (1102.1175 Eq. (3.3))
        lapU = Uj.d(0).d(0).val() + Uj.d(1).d(1).val() + Uj.d(0).val() / rho.val()
        lap2a = alj.d(0).d(0).val() + alj.d(1).d(1).val()
        dU2 = Uj.d(0).val() * Uj.d(0).val() + Uj.d(1).val() * Uj.d(1).val()
        curlA = azj.d(0).val() - arj.d(1).val()
        Rg_brill = (4 * lapU - 2 * lap2a - 2 * dU2
                    - aq(1, 2) * rho.val() * rho.val() * (-2 * alj.val()).exp() * curlA * curlA) / Pj.val()
        arb_zero(Rg - Rg_brill, 60, f"T{trial} Brill R_g")

        # Enforce tr_g K = 0 as degree-1 jet
        trK = Jet2.const(0, 1)
        for i in range(3):
            for j in range(3):
                trK = trK + gij[i][j] * Kj[i][j]
        Kj[2][2] = Kj[2][2] - trK / gij[2][2]

        df = [fj.d(i) for i in range(3)]
        du = [uj.d(i) for i in range(3)]
        fu = [sum((gij[i][j] * df[j] for j in range(3)), Jet2.const(0, 2)) for i in range(3)]
        W2j = Jet2.const(1, 2) + uj * uj * sum((df[i] * fu[i] for i in range(3)), Jet2.const(0, 2))
        Wj = W2j.sqrt()
        gb = [[gj[i][j] + uj * uj * df[i] * df[j] for j in range(3)] for i in range(3)]
        gbi = [[gij[i][j] - uj * uj * fu[i] * fu[j] / W2j for j in range(3)] for i in range(3)]
        Gb = christoffel_n(gb, gbi, dmap)
        Rgb = ricci_scalar_val(gbi, Gb, dmap)
        sgb = sg * Wj

        hj = [[Jet2.const(0, 1) for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                hess = df[i].d(j) - sum((Gj[k][i][j] * df[k] for k in range(3)), Jet2.const(0, 1))
                hj[i][j] = (uj * hess + du[i] * df[j] + du[j] * df[i]) / Wj
        wj = [uj * fu[i] / Wj for i in range(3)]
        Tj = [[hj[i][j] - Kj[i][j] for j in range(3)] for i in range(3)]

        # Check H_0 == (1/(u W)) div_g(u^2 grad_g f)
        H0 = sum((gij[i][j] * hj[i][j] for i in range(3) for j in range(3)), Jet2.const(0, 1))
        H0_div = sum(((sg * uj * uj * fu[i]).d(i) for i in range(3)), Jet2.const(0, 1)) / (sg * uj * Wj)
        for key in ((0, 0), (1, 0), (0, 1)):
            arb_zero((H0 - H0_div).c.get(key, arb(0)), 60, f"T{trial} H0 jet {key}")

        # Check Cha-Khuri Y=0 bulk identity with H_0 != 0
        Qt = [sum((gij[i][j] * Tj[j][k] * wj[k] for j in range(3) for k in range(3)), Jet2.const(0, 1)) - H0 * wj[i]
              for i in range(3)]
        div_uQt = sum(((sgb * uj * Qt[i]).d(i).val() for i in range(3)), arb(0)) / sgb.val()
        K2 = arb(0)
        T2g = arb(0)
        T2bg = arb(0)
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    for l in range(3):
                        K2 = K2 + gij[i][k].val() * gij[j][l].val() * Kj[i][j].val() * Kj[k][l].val()
                        T2g = T2g + gij[i][k].val() * gij[j][l].val() * Tj[i][j].val() * Tj[k][l].val()
                        T2bg = T2bg + gbi[i][k].val() * gbi[j][l].val() * Tj[i][j].val() * Tj[k][l].val()
        mu16 = Rg - K2
        J8 = []
        for i in range(3):
            acc = arb(0)
            for j in range(3):
                for k in range(3):
                    dk = Kj[k][i].d(j).val()
                    for mm in range(3):
                        dk = dk - Gj[mm][j][k].val() * Kj[mm][i].val() - Gj[mm][j][i].val() * Kj[k][mm].val()
                    acc = acc + gij[j][k].val() * dk
            J8.append(acc)
        Jw16 = 2 * sum((J8[i] * wj[i].val() for i in range(3)), arb(0))
        rhs_ck = mu16 - Jw16 + T2g - H0.val() * H0.val() - 2 * div_uQt / uj.val()
        arb_zero(Rgb - rhs_ck, 58, f"T{trial} Cha-Khuri H0!=0 bulk")

        # Also check generalized Jang identity with H_J != 0 (tr_g K = 0)
        qj = [sum((wj[k] * Tj[i][k] for k in range(3)), Jet2.const(0, 1)) for i in range(3)]
        qup = [sum((gbi[i][j] * qj[j] for j in range(3)), Jet2.const(0, 1)) for i in range(3)]
        div_uq = sum(((sgb * uj * qup[i]).d(i).val() for i in range(3)), arb(0)) / sgb.val()
        q2bg = sum((qj[i].val() * qup[i].val() for i in range(3)), arb(0))
        HJ = sum((gbi[i][j] * Tj[i][j] for i in range(3) for j in range(3)), Jet2.const(0, 1))
        wHJ = sum((wj[i].val() * HJ.d(i).val() for i in range(3)), arb(0))
        rhs_jang = mu16 - Jw16 + T2bg + 2 * q2bg - 2 * div_uq / uj.val() + HJ.val() * HJ.val() + 2 * wHJ
        arb_zero(Rgb - rhs_jang, 58, f"T{trial} generalized Jang bulk")

        # Check h_{13} = -tau w_2, h_{23} = tau w_1 in orthonormal frame (e_1, e_2, e_3)
        # Here e_1 = P^{-1/2}(d_rho - ar d_phi), e_2 = P^{-1/2}(d_z - az d_phi), e_3 = X^{-1/2} d_phi
        # dA = (d_rho az - d_z ar) drho ^ dz = (curlA / P) th^1 ^ th^2
        isqP = arb(1) / Pj.val().sqrt()
        isqX = arb(1) / Xj.val().sqrt()
        e1v = [isqP, arb(0), -arj.val() * isqP]
        e2v = [arb(0), isqP, -azj.val() * isqP]
        e3v = [arb(0), arb(0), isqX]

        def bil(M: list[list[Jet2]], va: list[arb], vb: list[arb]) -> arb:
            return sum((M[i][j].val() * va[i] * vb[j] for i in range(3) for j in range(3)), arb(0))

        tau_v = aq(1, 2) * Xj.val().sqrt() * curlA / Pj.val()
        w1_v = uj.val() * isqP * df[0].val() / Wj.val()
        w2_v = uj.val() * isqP * df[1].val() / Wj.val()
        arb_zero(bil(hj, e1v, e3v) - (-tau_v * w2_v), 60, f"T{trial} h_13 = -tau w_2")
        arb_zero(bil(hj, e2v, e3v) - (tau_v * w1_v), 60, f"T{trial} h_23 = tau w_1")
        # Check div_{bar g}(u q(e_3) e_3) = 0 (only phi-component, independent of phi)
        qe3_j = qj[2] / Xj.sqrt()
        div_qe3 = (sgb * uj * qe3_j / Xj.sqrt()).d(2).val() / sgb.val()
        arb_zero(div_qe3, 60, f"T{trial} div(u q(e_3) e_3) = 0")

        # Check e_1(ln(uW)) and e_2(ln(uW)) in frame aligned with grad f (when |grad f| > 0)
        gf1 = isqP * df[0].val()
        gf2 = isqP * df[1].val()
        gf_sq = gf1 * gf1 + gf2 * gf2
        require(gf_sq.is_finite(), f"T{trial} gf_sq finite")
        if gf_sq > aq(1, 1000):
            tilt_hits += 1
            gfn = gf_sq.sqrt()
            c_a, s_a = gf1 / gfn, gf2 / gfn
            f1v = [c_a * e1v[i] + s_a * e2v[i] for i in range(3)]
            f2v = [-s_a * e1v[i] + c_a * e2v[i] for i in range(3)]
            sv = uj.val() * gfn
            Wv = Wj.val()
            uW = uj * Wj
            d1_lnuW = (f1v[0] * uW.d(0).val() + f1v[1] * uW.d(1).val()) / uW.val()
            d2_lnuW = (f2v[0] * uW.d(0).val() + f2v[1] * uW.d(1).val()) / uW.val()
            d1_lnu = (f1v[0] * du[0].val() + f1v[1] * du[1].val()) / uj.val()
            d2_lnu = (f2v[0] * du[0].val() + f2v[1] * du[1].val()) / uj.val()
            arb_zero(d1_lnuW - ((sv / Wv) * bil(hj, f1v, f1v) + d1_lnu / (Wv * Wv)), 58, f"T{trial} e1(ln uW)")
            arb_zero(d2_lnuW - ((sv / Wv) * bil(hj, f1v, f2v) + d2_lnu), 58, f"T{trial} e2(ln uW)")
        else:
            arb_zero(gf_sq, 60, f"T{trial} gf_sq == 0")

        # Check boundary identity on S = {rho = rho_0} when f|_S is constant
        if on_bdy:
            s00 = gbi[0][0].sqrt()
            nub = [gbi[0][i] / s00 for i in range(3)]
            Hb = sum(((sgb * nub[i]).d(i).val() for i in range(3)), arb(0)) / sgb.val()
            Qtnub = sum((gb[i][j].val() * Qt[i].val() * nub[j].val() for i in range(3) for j in range(3)), arb(0))
            nuj = [Pj.sqrt().inv(), Jet2.const(0, 2), -arj * Pj.sqrt().inv()]
            HS = sum(((sg * nuj[i]).d(i).val() for i in range(3)), arb(0)) / sg.val()
            Knn = sum((Kj[i][j].val() * nuj[i].val() * nuj[j].val() for i in range(3) for j in range(3)), arb(0))
            trSK = -Knn
            sv = -uj.val() * df[0].val() / Pj.val().sqrt()
            Wv = Wj.val()
            arb_zero((Qtnub - Hb) - (-Wv * HS - sv * trSK), 58, f"T{trial} bdy -W H - s trK")
            arb_zero((Qtnub - Hb) - (-sv * (HS + trSK) - HS / (Wv + sv)), 58, f"T{trial} bdy -s theta_+ - H/(W+s)")
            arb_zero(Hb - HS / Wv, 58, f"T{trial} bar_H = H/W")
    require(tilt_hits == 5, f"expected 5/6 nonzero-gradient tilt trials, got {tilt_hits}")
    print("  OK: symbolic SOS + 6 generic 256-bit arb 2D Taylor-jet trials")


# ---------------------------------------------------------------------------
# Section 4: Barriers, split-scaling Phi_{3/4}(Q, J), and certified thresholds
# ---------------------------------------------------------------------------
def _g_box(a: arb, b: arb, u_max: arb) -> arb:
    """Rigorous enclosure of sqrt((3/4 - u^4)(1 - u^2)) for u in [a, b] cap [0, (3/4)^(1/4)]."""
    require(a.is_finite() and b.is_finite() and u_max.is_finite(), "_g_box finite")
    require(a >= 0 and a <= b and a <= u_max.lower() and b.upper() <= u_max.upper(), "_g_box domain")
    # Both 3/4 - u^4 and 1 - u^2 are strictly decreasing on [0, u_max].
    t_hi = aq(3, 4) - (a * a) * (a * a)
    t_lo_raw = aq(3, 4) - (b * b) * (b * b)
    t_lo = t_lo_raw if (t_lo_raw.is_finite() and t_lo_raw > 0) else arb(0)
    s_hi = arb(1) - a * a
    s_lo = arb(1) - b * b
    require(t_hi.is_finite() and s_hi.is_finite() and s_lo.is_finite() and t_hi >= 0 and s_lo > 0, "_g_box nonneg")
    res = (t_lo * s_lo).sqrt().union((t_hi * s_hi).sqrt())
    require(res.is_finite(), "_g_box result finite")
    return res


def _cert_global_max(eval_box, eval_pt, u_max: arb, tol: arb) -> tuple[arb, arb]:
    """Rigorous branch-and-bound global maximum of f on [0, u_max].

    Returns (max_enclosure, argmax_enclosure).
    """
    require(u_max.is_finite() and tol.is_finite(), "branch-and-bound u_max/tol finite")
    arb_gt(u_max, arb(0), "branch-and-bound u_max > 0")
    arb_gt(tol, arb(0), "branch-and-bound tol > 0")
    # Use exact lower/upper endpoints; last box ends at u_max itself.
    # Start with 16 uniform boxes.
    n0 = 16
    u_hi_exact = u_max.lower()
    pts = [u_hi_exact * arb(k) / arb(n0) for k in range(n0)]
    pts = [p.lower() for p in pts]
    pts[0] = arb(0)
    boxes: list[tuple[arb, arb]] = [(pts[k], pts[k + 1]) for k in range(n0 - 1)]
    boxes.append((pts[-1], u_max))

    best_lb = eval_pt(arb(0)).lower()
    require(best_lb.is_finite(), "branch-and-bound init finite")
    for p in pts[1:]:
        v = eval_pt(p).lower()
        require(v.is_finite(), "branch-and-bound sample finite")
        if v > best_lb:
            best_lb = v
    # Also evaluate right endpoint via u_max.lower()
    v_end = eval_pt(u_hi_exact).lower()
    if v_end.is_finite() and v_end > best_lb:
        best_lb = v_end

    for _ in range(120):
        kept: list[tuple[arb, arb, arb]] = []
        best_ub = None
        for a, b in boxes:
            require(a.is_finite() and b.is_finite(), "branch-and-bound endpoints finite")
            fb = eval_box(a, b)
            require(fb.is_finite(), "branch-and-bound box finite")
            ub = fb.upper()
            if ub < best_lb:
                continue
            kept.append((a, b, ub))
            if best_ub is None or ub > best_ub:
                best_ub = ub
        require(len(kept) > 0 and best_ub is not None, "branch-and-bound empty")
        u_lo = kept[0][0].lower()
        u_hi = kept[0][1].upper()
        for a, b, _ in kept[1:]:
            if a.lower() < u_lo:
                u_lo = a.lower()
            if b.upper() > u_hi:
                u_hi = b.upper()
        if best_ub - best_lb < tol and u_hi - u_lo < tol * arb(10**4):
            return best_lb.union(best_ub), u_lo.union(u_hi)
        new_boxes: list[tuple[arb, arb]] = []
        for a, b, _ in kept:
            if b.upper() - a.lower() < arb(1) / (arb(10) ** 60):
                new_boxes.append((a, b))
                continue
            m = ((a.lower() + b.lower()) / arb(2)).lower()
            require(m.is_finite(), "branch-and-bound midpoint coord finite")
            if m > a and m < b:
                vm = eval_pt(m).lower()
                require(vm.is_finite(), "branch-and-bound midpoint finite")
                if vm > best_lb:
                    best_lb = vm
                new_boxes.append((a, m))
                new_boxes.append((m, b))
            else:
                new_boxes.append((a, b))
        boxes = new_boxes
        require(len(boxes) < 20000, "branch-and-bound box explosion")
    raise RuntimeError("branch-and-bound did not converge")


def verify_section_4() -> None:
    print("[Sec 4] AF & 2D harmonic barriers, split-scaling Phi_{3/4}, thresholds")
    # AF barrier Euclidean mean curvature for beta = 5/2
    r, Lam = sp.symbols("r Lam", positive=True)
    Vr = -(Lam / r) ** sp.Rational(3, 2)
    H_eucl = sp.simplify(sp.diff(r**2 * Vr, r) / r**2)
    require(sp.simplify(H_eucl + sp.Rational(1, 2) * Lam**sp.Rational(3, 2) * r**sp.Rational(-5, 2)) == 0,
            "AF barrier H_delta")
    # Check b' / sqrt(1 + b'^2) == -(Lam/r)^{3/2} for b' = -1/sqrt((r/Lam)^3 - 1)
    y = sp.symbols("y", positive=True)  # y = (r/Lam)^3 - 1 > 0
    require(sp.cancel(1 / (1 + 1 / y) - y / (y + 1)) == 0, "AF barrier W^2")
    require(sp.cancel((1 / y) / (1 + 1 / y) - 1 / (y + 1)) == 0, "AF barrier (b'/W)^2")

    # 2D contraction barrier w(s, l) on [t, t + 2a] x [0, L]
    s, l, t, a, L = sp.symbols("s l t a L", positive=True)
    c = sp.pi / (6 * L)
    w = (2 / sp.sqrt(3)) * sp.sin(sp.pi / 3 + sp.pi * l / (3 * L)) * sp.cosh(c * (s - t - a)) / sp.cosh(c * a)
    lap_w = sp.diff(w, s, 2) + sp.diff(w, l, 2)
    require(sp.simplify(lap_w + sp.pi**2 / (12 * L**2) * w) == 0, "2D contraction barrier Laplacian")
    require(sp.simplify(w.subs({s: t, l: 0}, simultaneous=True) - 1) == 0, "w(t, 0) = 1")
    require(sp.simplify(w.subs({s: t, l: L}, simultaneous=True) - 1) == 0, "w(t, L) = 1")
    require(sp.simplify(w.subs({s: t + 2 * a, l: 0}, simultaneous=True) - 1) == 0, "w(t+2a, 0) = 1")
    arb_lt(arb(1) / arb(3).sqrt(), aq(3, 5), "1/sqrt(3) < 3/5")
    # Theorem 2 Step 8 strictness constant: (15/16)*(10/11)*(9/10) = 135/176 > e^{-1/2}
    step8_q = Fraction(15, 16) * Fraction(10, 11) * Fraction(9, 10)
    require(step8_q == Fraction(135, 176), "Step 8 135/176")
    require(step8_q * step8_q == Fraction(18225, 30976), "Step 8 (135/176)^2")
    arb_gt(aq(18225, 30976), aq(1, 2), "Step 8 18225/30976 > 1/2")
    arb_gt(aq(1, 2), (-arb(1)).exp(), "Step 8 1/2 > e^{-1}")
    # Pole barrier p_+(s, l) = K (l/L)(2 - l/L) + (s - T)^2, K = 2 L^2 + 1
    T = sp.symbols("T", real=True)
    K = 2 * L**2 + 1
    pp = K * (l / L) * (2 - l / L) + (s - T)**2
    require(sp.simplify(sp.diff(pp, s, 2) + sp.diff(pp, l, 2) - (-2 - 2 / L**2)) == 0, "pole barrier Laplacian")
    require(sp.simplify(pp.subs({l: L, s: T}, simultaneous=True) - K) == 0, "pole barrier at l=L")
    require(sp.simplify(pp.subs({l: 0, s: T + 1}, simultaneous=True) - 1) == 0, "pole barrier at s=T+1")

    # Split-scaling algebraic identity:
    k1, Qs, Js = sp.symbols("k1 Qs Js", positive=True)
    mkn_1 = sp.sqrt(((k1**sp.Rational(-1, 4) * Qs)**2 + sp.sqrt((k1**sp.Rational(-1, 4) * Qs)**4 + 4 * (k1**sp.Rational(-1, 2) * Js)**2)) / 2)
    mkn_0 = sp.sqrt((Qs**2 + sp.sqrt(Qs**4 + 4 * Js**2)) / 2)
    require(sp.simplify(k1 * mkn_1 - k1**sp.Rational(3, 4) * mkn_0) == 0, "split-scaling m_KN homogeneity")

    # Certified headline constants
    c_m = (aq(27, 64)).sqrt().sqrt()  # (3/4)^(3/4) = (27/64)^(1/4)
    c_m2 = arb(3) * arb(3).sqrt() / arb(8)  # 3*sqrt(3)/8 = (3/4)^(3/2)
    arb_zero(c_m * c_m - c_m2, 70, "(3/4)^(3/4)^2 == 3*sqrt(3)/8")
    arb_zero((c_m * c_m) * (c_m * c_m) - aq(27, 64), 70, "(3/4)^3 == 27/64")
    c_inv2 = arb(8) / (arb(3) * arb(3).sqrt())
    arb_zero(c_m2 * c_inv2 - arb(1), 70, "c_m2 * c_inv2 == 1")
    sq34 = aq(3, 4).sqrt()
    u_max = sq34.sqrt()  # (3/4)^(1/4)
    arb_zero((u_max * u_max) * (u_max * u_max) - aq(3, 4), 70, "u_max^4 == 3/4")

    # Global max of h(u) = u^3 / (1 - sqrt((3/4 - u^4)(1 - u^2))) on [0, u_max]
    def h_pt(u: arb) -> arb:
        g = ((aq(3, 4) - (u * u) * (u * u)) * (arb(1) - u * u)).sqrt()
        return (u * u * u) / (arb(1) - g)

    def h_box(a_b: arb, b_b: arb) -> arb:
        # Use centered/derivative-free first, then mean-value refinement when away from u_max
        g = _g_box(a_b, b_b, u_max)
        u = a_b.union(b_b)
        raw = (u * u * u) / (arb(1) - g)
        if b_b < u_max - aq(1, 1000) and b_b.upper() - a_b.lower() < aq(1, 20):
            # Derivative h'(u) = (3 u^2 (1 - g) + u^3 g') / (1 - g)^2
            # g^2 = (3/4 - u^4)(1 - u^2) = 3/4 - 3/4 u^2 - u^4 + u^6
            # 2 g g' = -3/2 u - 4 u^3 + 6 u^5 => g' = u (-3/4 - 2 u^2 + 3 u^4) / g
            u2 = u * u
            u4 = u2 * u2
            gp = u * (-aq(3, 4) - 2 * u2 + 3 * u4) / g
            om_g = arb(1) - g
            hp = (3 * u2 * om_g + u * u2 * gp) / (om_g * om_g)
            require(raw.is_finite() and hp.is_finite(), "h_box raw/hp finite")
            if hp > 0:
                return h_pt(a_b).union(h_pt(b_b))
            if hp < 0:
                return h_pt(b_b).union(h_pt(a_b))
            mc = arb_center(u)
            mv = h_pt(mc) + hp * (u - mc)
            require(mv.is_finite(), "h_box mv finite")
            return raw.intersection(mv)
        return raw

    # Verify g'(u), g''(u), and h''(u) formulas symbolically
    us = sp.symbols("us", real=True)
    g2_poly = (sp.Rational(3, 4) - us**4) * (1 - us**2)
    require(sp.expand(sp.diff(g2_poly, us) / 2 - us * (-sp.Rational(3, 4) - 2 * us**2 + 3 * us**4)) == 0,
            "g*g' polynomial")
    require(sp.expand(sp.diff(g2_poly, us, 2) / 2 - (-sp.Rational(3, 4) - 6 * us**2 + 15 * us**4)) == 0,
            "g*g'' + (g')^2 polynomial")
    gs = sp.Function("gs")(us)
    gsp, gspp = sp.diff(gs, us), sp.diff(gs, us, 2)
    hpp_formula = ((6 * us * (1 - gs) + 6 * us**2 * gsp + us**3 * gspp) * (1 - gs)
                   + 2 * us**3 * gsp**2) / (1 - gs)**3
    require(sp.cancel(sp.diff(us**3 / (1 - gs), us, 2) - hpp_formula) == 0, "h''(u) formula")

    tol = arb(1) / (arb(10) ** 24)
    x_star, u_star = _cert_global_max(h_box, h_pt, u_max, tol)
    k1_star = (u_star * u_star) * (u_star * u_star)
    # Also certify strict concavity and a unique critical point inside u_star:
    # h'(u_star.lower()) > 0, h'(u_star.upper()) < 0, and h''(u_star) < 0.
    def h_prime(u: arb) -> arb:
        u2 = u * u
        u4 = u2 * u2
        g = ((aq(3, 4) - u4) * (arb(1) - u2)).sqrt()
        gp = u * (-aq(3, 4) - 2 * u2 + 3 * u4) / g
        om_g = arb(1) - g
        return (3 * u2 * om_g + u * u2 * gp) / (om_g * om_g)

    def h_dprime(u: arb) -> arb:
        u2 = u * u
        u3 = u * u2
        u4 = u2 * u2
        g = ((aq(3, 4) - u4) * (arb(1) - u2)).sqrt()
        gp = u * (-aq(3, 4) - 2 * u2 + 3 * u4) / g
        gpp = (-aq(3, 4) - 6 * u2 + 15 * u4 - gp * gp) / g
        om_g = arb(1) - g
        num = (6 * u * om_g + 6 * u2 * gp + u3 * gpp) * om_g + 2 * u3 * (gp * gp)
        return num / (om_g * om_g * om_g)

    arb_gt(h_prime(u_star.lower()), arb(0), "h'(u_star.lower) > 0")
    arb_lt(h_prime(u_star.upper()), arb(0), "h'(u_star.upper) < 0")
    arb_lt(h_dprime(u_star), arb(0), "h''(u_star) < 0")
    # Threshold |J|/Q^2 = sqrt(1 - x^2) / x^2
    jq_star = (arb(1) - x_star * x_star).sqrt() / (x_star * x_star)
    jq_c = (arb(1) - c_m2).sqrt() / c_m2
    arb_gt(x_star, c_m, "x_* > c_m")
    arb_lt(x_star, sq34, "x_* < sqrt(3/4)")
    arb_lt(jq_star, jq_c, "jq_star < jq_c")

    print(f"  (3/4)^(3/4)       = {cert_trunc(c_m, 12)}...  (in [{cert_bounds_str(c_m, 12)[0]}, {cert_bounds_str(c_m, 12)[1]}])")
    print(f"  3*sqrt(3)/8       = {cert_trunc(c_m2, 12)}...  (in [{cert_bounds_str(c_m2, 12)[0]}, {cert_bounds_str(c_m2, 12)[1]}])")
    print(f"  sqrt(3/4)         = {cert_trunc(sq34, 12)}...  (in [{cert_bounds_str(sq34, 12)[0]}, {cert_bounds_str(sq34, 12)[1]}])")
    print(f"  x_*               = {cert_trunc(x_star, 12)}...  (in [{cert_bounds_str(x_star, 12)[0]}, {cert_bounds_str(x_star, 12)[1]}])")
    print(f"  u_*               = {cert_trunc(u_star, 12)}...  (in [{cert_bounds_str(u_star, 12)[0]}, {cert_bounds_str(u_star, 12)[1]}])")
    print(f"  kappa_1,*         = {cert_trunc(k1_star, 12)}...  (in [{cert_bounds_str(k1_star, 12)[0]}, {cert_bounds_str(k1_star, 12)[1]}])")
    print(f"  |J|/Q^2 at x_*    = {cert_trunc(jq_star, 12)}...  (in [{cert_bounds_str(jq_star, 12)[0]}, {cert_bounds_str(jq_star, 12)[1]}])")
    print(f"  |J|/Q^2 at c_m    = {cert_trunc(jq_c, 12)}...  (in [{cert_bounds_str(jq_c, 12)[0]}, {cert_bounds_str(jq_c, 12)[1]}])")

    # Certified table of phi_{3/4}(x) = max_{u in [0, u_max]} [u^3 + x g(u)]
    print("  Table of phi_{3/4}(x) for x = Q / m_KN:")
    for xf in [Fraction(1, 5), Fraction(2, 5), Fraction(3, 5), Fraction(4, 5), Fraction(9, 10)]:
        xa = aq(xf)

        def f_pt(u: arb, xv: arb = xa) -> arb:
            g = ((aq(3, 4) - (u * u) * (u * u)) * (arb(1) - u * u)).sqrt()
            return u * u * u + xv * g

        def f_box(a_b: arb, b_b: arb, xv: arb = xa) -> arb:
            g = _g_box(a_b, b_b, u_max)
            u = a_b.union(b_b)
            raw = u * u * u + xv * g
            if b_b < u_max - aq(1, 1000000) and b_b.upper() - a_b.lower() < aq(1, 20):
                u2 = u * u
                u4 = u2 * u2
                gp = u * (-aq(3, 4) - 2 * u2 + 3 * u4) / g
                fp = 3 * u2 + xv * gp
                require(raw.is_finite() and fp.is_finite(), "f_box raw/fp finite")
                if fp > 0:
                    return f_pt(a_b, xv).union(f_pt(b_b, xv))
                if fp < 0:
                    return f_pt(b_b, xv).union(f_pt(a_b, xv))
                mc = arb_center(u)
                mv = f_pt(mc, xv) + fp * (u - mc)
                require(mv.is_finite(), "f_box mv finite")
                return raw.intersection(mv)
            return raw

        fmax, uopt = _cert_global_max(f_box, f_pt, u_max, arb(1) / (arb(10) ** 20))
        kopt = (uopt * uopt) * (uopt * uopt)
        jq = (arb(1) - xa * xa).sqrt() / (xa * xa)
        arb_gt(fmax, c_m, f"phi({xf}) > c_m")
        if xf < Fraction(84, 100):
            arb_gt(fmax, xa, f"phi({xf}) > x")
        else:
            arb_lt(fmax, xa, f"phi({xf}) < x")
        if xf == Fraction(4, 5):
            arb_zero(jq - aq(15, 16), 70, "x=4/5 |J|/Q^2 == 15/16")
            jq_str = "15/16 (0.9375)"
        elif xf == Fraction(3, 5):
            arb_zero(jq - aq(20, 9), 70, "x=3/5 |J|/Q^2 == 20/9")
            jq_str = "20/9 (2.2222222222...)"
        else:
            jq_str = f"{cert_trunc(jq, 10)}..."
        print(f"    x={str(xf):4s} |J|/Q^2={jq_str} "
              f"kappa_1={cert_trunc(kopt, 10)}... phi={cert_trunc(fmax, 10)}...")
    # At x = 1, exact Cauchy-Schwarz identity:
    # u^3 + sqrt((3/4 - u^4)(1 - u^2)) = u^2 * u + sqrt(3/4 - u^4) * sqrt(1 - u^2) <= sqrt(3/4),
    # with equality precisely at u = 0 (kappa_1 = 0) and u = sqrt(3)/2 (kappa_1 = 9/16).
    cs_id = (
        sp.Rational(3, 4)
        - (us**6 + (sp.Rational(3, 4) - us**4) * (1 - us**2))
    )
    # (sqrt(3/4))^2 - (u^3 + g)^2 = (u^2 sqrt(1 - u^2) - u sqrt(3/4 - u^4))^2:
    # verify u^4(1 - u^2) + u^2(3/4 - u^4) == 3/4 - (u^6 + (3/4 - u^4)(1 - u^2))
    require(sp.expand(cs_id - (us**4 * (1 - us**2) + us**2 * (sp.Rational(3, 4) - us**4))) == 0,
            "x=1 Cauchy-Schwarz identity")
    require(sp.expand(us**4 * (1 - us**2) - us**2 * (sp.Rational(3, 4) - us**4)
                      - us**2 * (us**2 - sp.Rational(3, 4))) == 0,
            "x=1 equality iff u=0 or u^2=3/4")
    u_eq = arb(3).sqrt() / arb(2)
    g_eq = ((aq(3, 4) - (u_eq * u_eq) * (u_eq * u_eq)) * (arb(1) - u_eq * u_eq)).sqrt()
    arb_zero(u_eq * u_eq * u_eq + g_eq - sq34, 70, "x=1 value at kappa_1 = 9/16")
    print(f"    x=1    |J|/Q^2=0 kappa_1=0 or 9/16 phi={cert_trunc(sq34, 10)}... (exact sqrt(3)/2)")


# ---------------------------------------------------------------------------
# Section 5: Hardy gap, Prop 3.2 C_V, Prop 6.1, Cor 4.1, (tau_hat, G), Bochner
# ---------------------------------------------------------------------------
def verify_section_5() -> None:
    print("[Sec 5] Hardy gap, C_V, a priori bounds, Cor 4.1, (tau_hat, G), Bochner")
    a, b, t, r0, Ra, m, s = sp.symbols("a b t r0 Ra m s", positive=True)
    # Pairing identity a^2 + t^{-2} (a - b)^2 >= b^2 / (t^2 + 1)
    w = t**(-2)
    pair_diff = a**2 + w * (a - b)**2 - ((1 + w) * (a - w * b / (1 + w))**2 + b**2 / (t**2 + 1))
    require(sp.cancel(pair_diff) == 0, "Hardy pairing identity")
    # 3D Hardy divergence: div(x / r^2) = 1 / r^2
    x, y, z = sp.symbols("x y z", real=True)
    r2 = x**2 + y**2 + z**2
    require(sp.cancel(sp.diff(x / r2, x) + sp.diff(y / r2, y) + sp.diff(z / r2, z) - 1 / r2) == 0, "div(x/r^2)")
    # b >= ln(t (r0 t + m) / (r0 + Ra t)) > ln(t / (1 + Ra/r0)) for t > 1
    b_arg = t**2 * (1 + m / (r0 * t)) / (1 + Ra * t / r0)
    require(sp.cancel(b_arg - t * (r0 * t + m) / (r0 + Ra * t)) == 0, "Hardy b_arg")
    T_s = 1 + Ra / r0
    require(sp.cancel((r0 + Ra) * t - (r0 + Ra * t) - r0 * (t - 1)) == 0, "r0 + Ra t < (r0 + Ra) t")
    I_ln = sp.integrate(sp.log(s)**2 / s**2, (s, 1, sp.oo))
    require(I_ln == 2, "int_1^inf (ln s)^2 / s^2 ds = 2")
    require(sp.cancel((r0 / 16) * (I_ln / T_s) - r0**2 / (8 * (r0 + Ra))) == 0, "Hardy gap r0^2/(8(r0+Ra))")
    # Prop 3.2 quadratic and flat-space benchmark C_V
    B, CV = sp.symbols("B CV", positive=True)
    require(sp.cancel(B**2 / (16 * sp.pi * CV) - B / (4 * sp.pi)
                      - ((B - 2 * CV)**2 / (16 * sp.pi * CV) - CV / (4 * sp.pi))) == 0, "Prop 3.2 square")
    CV_flat = 4 * sp.pi * sp.integrate((6 * r0**4 / t**6) / (1 + r0**2 / t**2) * t**2, (t, r0, sp.oo))
    require(sp.simplify(CV_flat - 6 * sp.pi * (4 - sp.pi) * r0) == 0, "CV_flat = 6*pi*(4-pi)*r0")
    cv_ratio = aq(3, 2) * (arb(4) - arb.pi())
    cn_ratio = arb.pi() / arb(2)
    arb_lt(cv_ratio, cn_ratio, "CV_flat/(4*pi) < pi/2 * r0")
    print(f"  C_V/(4*pi*r0)     = {cert_trunc(cv_ratio, 10)}... < pi/2 = {cert_trunc(cn_ratio, 10)}...")

    # Prop 6.1(i) and (iii) integrals
    th = sp.symbols("th", real=True)
    require(sp.integrate(sp.sin(th), (th, sp.pi / 4, 3 * sp.pi / 4)) == sp.sqrt(2), "bar_r0 sin integral")
    require(sp.integrate(t / (t**2 + r0**2)**2, (t, r0, sp.oo)) == 1 / (4 * r0**2), "2(L-fbar) integral")

    # Cor 4.1: 2U - alpha = 2 U_0(r)
    ss = sp.symbols("ss", real=True)
    U0 = sp.Function("U0")(ss)
    al = sp.Function("al")(ss, th)
    P0 = sp.Function("P0")(ss)
    kap, Wsym = sp.symbols("kap Wsym", positive=True)
    rs = r0 * sp.exp(ss)
    R0 = rs * sp.exp(-U0)
    U = U0 + al / 2
    Om = R0 * sp.exp(al / 2)
    require(sp.simplify(rs**2 * sp.exp(-2 * U + 2 * al) - Om**2) == 0, "Cor 4.1 Om^2")
    eta0 = rs * sp.sin(th) * sp.exp(-U)
    u = P0 * sp.sin(th) / eta0
    fp = -kap * R0 / P0**2
    ps = sp.simplify(-u * fp / Om)
    require(sp.simplify(ps - kap / (P0 * R0)) == 0, "Cor 4.1 p_s = kap/(P0 R0)")
    sqg = Om**2 * eta0
    H0_c = sp.diff(eta0 * u**2 * fp, ss) / (sqg * u * Wsym)
    require(sp.simplify(H0_c - (-ps / (2 * Wsym) * sp.diff(al, ss) / Om)) == 0, "Cor 4.1 H_0")
    require(sp.simplify(u * ps - kap * sp.exp(al / 2) / R0**2) == 0, "Cor 4.1 u*p_s")
    require(sp.simplify(u / (2 * ps) - P0**2 * sp.exp(al / 2) / (2 * kap)) == 0, "Cor 4.1 u/(2 p_s)")
    deficit_dens = sp.Rational(1, 16) * sp.Rational(2, 3) * u * Wsym * H0_c**2 * sqg
    deficit_exp = sp.Rational(1, 96) * kap**2 / (R0**2 * P0 * Wsym) * sp.diff(al, ss)**2 * sp.sin(th)
    require(sp.simplify(deficit_dens - deficit_exp) == 0, "Cor 4.1 1/(96*pi) deficit density")

    # (tau, G) desingularization: tau = 1/(1+f), G = (1+f) Psi
    f_s, df_s, Psi_s, et_s = sp.symbols("f_s df_s Psi_s et_s", positive=True)
    tau_s = 1 / (1 + f_s)
    dtau_s = -df_s / (1 + f_s)**2
    G_s = (1 + f_s) * Psi_s
    require(sp.cancel((G_s / et_s)**2 * dtau_s + (Psi_s / et_s)**2 * df_s) == 0, "(tau, G) flux")
    require(sp.cancel((G_s / et_s)**2 * (dtau_s / tau_s)**2 - (Psi_s / et_s)**2 * df_s**2) == 0, "(tau, G) metric")

    # Flat-2D Bochner identity for Q = u^2 (2 + s^2) at a point with u = 1, f_x = s > 0, f_y = 0, grad Q = 0
    # Here v = ln u (v = 0 at point), (E1): div(u^2 grad f) = 0, (E2): Delta_{bar gamma} u = 0
    # with bar_gamma = dx^2 + dy^2 + u^2 df^2.
    vx, vy, vxx, vxy, vyy = sp.symbols("vx vy vxx vxy vyy", real=True)
    fxx, fxy, fyy, fxxx, fxxy, fxyy, fyyy = sp.symbols("fxx fxy fyy fxxx fxxy fxyy fyyy", real=True)
    ss_p = sp.symbols("ss_p", positive=True)
    # Build (E1) and its x-derivative, and (E2) at (0,0) using Taylor polynomials in (x, y)
    v_p = vx * x + vy * y + (vxx * x**2 + 2 * vxy * x * y + vyy * y**2) / 2
    f_p = (ss_p * x + (fxx * x**2 + 2 * fxy * x * y + fyy * y**2) / 2
           + (fxxx * x**3 + 3 * fxxy * x**2 * y + 3 * fxyy * x * y**2 + fyyy * y**3) / 6)
    u_p = sp.exp(v_p)
    fx_p, fy_p = sp.diff(f_p, x), sp.diff(f_p, y)
    e1_p = sp.diff(f_p, x, 2) + sp.diff(f_p, y, 2) + 2 * (sp.diff(v_p, x) * fx_p + sp.diff(v_p, y) * fy_p)
    W2_p = 1 + u_p**2 * (fx_p**2 + fy_p**2)
    W_p = sp.sqrt(W2_p)
    # sqrt(det bar_g) * bar_g^{ab} = (1/W) * [[1 + u^2 fy^2, -u^2 fx fy], [-u^2 fx fy, 1 + u^2 fx^2]]
    ux_p, uy_p = sp.diff(u_p, x), sp.diff(u_p, y)
    e2_p = (sp.diff(((1 + u_p**2 * fy_p**2) * ux_p - u_p**2 * fx_p * fy_p * uy_p) / W_p, x)
            + sp.diff((-u_p**2 * fx_p * fy_p * ux_p + (1 + u_p**2 * fx_p**2) * uy_p) / W_p, y))
    Q_p = u_p**2 * (2 + u_p**2 * (fx_p**2 + fy_p**2))
    z0 = {x: 0, y: 0}
    e1_0 = sp.expand(e1_p.subs(z0, simultaneous=True))
    e1_x = sp.expand(sp.diff(e1_p, x).subs(z0, simultaneous=True))
    e2_0 = sp.expand((e2_p * W_p**3).subs(z0, simultaneous=True))
    Qx_0 = sp.expand(sp.diff(Q_p, x).subs(z0, simultaneous=True))
    Qy_0 = sp.expand(sp.diff(Q_p, y).subs(z0, simultaneous=True))
    dQ_0 = sp.expand((sp.diff(Q_p, x, 2) + sp.diff(Q_p, y, 2)).subs(z0, simultaneous=True))
    fxyy_sol = sp.solve(e1_x, fxyy)[0]
    fyy_sol = sp.solve(e1_0, fyy)[0]
    vxx_sol = sp.solve(e2_0, vxx)[0]
    fxx_sol = sp.solve(Qx_0, fxx)[0]
    fxy_sol = sp.solve(Qy_0, fxy)[0]
    dQ_red = dQ_0.subs(fxyy, fxyy_sol).subs(vxx, vxx_sol).subs(fyy, fyy_sol).subs(fxx, fxx_sol).subs(fxy, fxy_sol)
    dQ_red = sp.cancel(dQ_red)
    dQ_exp = 4 * (3 * ss_p**2 + 4) / (ss_p**2 * (ss_p**2 + 1)) * (vx**2 + (ss_p**2 + 1) * vy**2)
    require(sp.cancel(dQ_red - dQ_exp) == 0, "flat-2D Bochner identity for Q = u^2(2+s^2)")
    print("  OK: Hardy gap, C_V, Prop 6.1, Cor 4.1, (tau_hat, G), flat-2D Bochner")


# ---------------------------------------------------------------------------
# Section 6: Prop 6.2 closed-form witnesses (Q > 0 and Q = 0)
# ---------------------------------------------------------------------------
def _verify_witness_constraints_symbolic() -> None:
    R, th, m, Q, J, C, p, s2 = sp.symbols("R th m Q J C p s2", positive=True)
    # 1) Q > 0 family: chi = Q cos(th) - p cos(th) sin^2(th) / R^2
    chi = Q * sp.cos(th) - p * sp.cos(th) * sp.sin(th)**2 / R**2
    E1 = sp.cancel(-sp.diff(chi, th) / (R**2 * sp.sin(th)))
    E1_s = sp.expand(E1).subs(sp.cos(th)**2, 1 - s2).subs(sp.sin(th)**2, s2)
    require(sp.expand(E1_s - (Q / R**2 + p * (2 - 3 * s2) / R**4)) == 0, "witness Q>0 E1")
    E2_over_sqF = sp.cancel(sp.diff(chi, R) / (R * sp.sin(th)))
    require(sp.expand(E2_over_sqF - 2 * p * sp.cos(th) * sp.sin(th) / R**4) == 0,
            "witness Q>0 signed E2/sqrt(F)")
    E2_sq_over_F = sp.cancel(E2_over_sqF**2)
    E2_s = sp.expand(E2_sq_over_F).subs(sp.cos(th)**2, 1 - s2).subs(sp.sin(th)**2, s2)
    require(sp.expand(E2_s - 4 * p**2 * s2 * (1 - s2) / R**8) == 0, "witness Q>0 E2^2/F")
    F = 1 - 2 * m / R + Q**2 / R**2 + (C**2 + sp.Rational(4, 3) * Q * p) / R**4 + sp.Rational(4, 5) * p**2 / R**6
    Rg = sp.expand(-2 * sp.diff(R * (F - 1), R) / R**2)
    h_exp = (6 * Q * p - 9 * J**2) / R**6 + p**2 * (12 - 9 * s2 - 4 * F * (1 - s2)) / R**8
    rem = sp.expand(Rg - (6 * C**2 / R**6 + 18 * J**2 * s2 / R**6 + 2 * E1_s**2 + 2 * F * E2_s + 2 * s2 * h_exp))
    require(rem == 0, "witness Q>0 Hamiltonian constraint")
    # 2) Q = 0 family: chi = p cos(th) sin^2(th) / R
    chi0 = p * sp.cos(th) * sp.sin(th)**2 / R
    E10 = sp.expand(sp.cancel(-sp.diff(chi0, th) / (R**2 * sp.sin(th)))).subs(sp.cos(th)**2, 1 - s2).subs(sp.sin(th)**2, s2)
    require(sp.expand(E10 - (-p * (2 - 3 * s2) / R**3)) == 0, "witness Q=0 E1")
    E20_over_sqF = sp.cancel(sp.diff(chi0, R) / (R * sp.sin(th)))
    require(sp.expand(E20_over_sqF - (-p * sp.cos(th) * sp.sin(th) / R**3)) == 0,
            "witness Q=0 signed E2/sqrt(F)")
    E20 = sp.expand(sp.cancel(E20_over_sqF**2)).subs(sp.cos(th)**2, 1 - s2).subs(sp.sin(th)**2, s2)
    require(sp.expand(E20 - p**2 * s2 * (1 - s2) / R**6) == 0, "witness Q=0 E2^2/F")
    F0 = 1 - 2 * m / R + (C**2 + sp.Rational(4, 3) * p**2) / R**4
    Rg0 = sp.expand(-2 * sp.diff(R * (F0 - 1), R) / R**2)
    h0_exp = (p**2 * (12 - 9 * s2 - F0 * (1 - s2)) - 9 * J**2) / R**6
    rem0 = sp.expand(Rg0 - (6 * C**2 / R**6 + 18 * J**2 * s2 / R**6 + 2 * E10**2 + 2 * F0 * E20 + 2 * s2 * h0_exp))
    require(rem0 == 0, "witness Q=0 Hamiltonian constraint")

    # 3) Check spherical R_g, div_g(K_C + K_J) = 0, tr_g K = 0, div_g E = 0, J = J for arbitrary F(R)
    Ff = sp.Function("Ff")(R)
    sqF = sp.sqrt(Ff)
    g = sp.diag(1 / Ff, R**2, R**2 * sp.sin(th)**2)
    gi = sp.diag(Ff, 1 / R**2, 1 / (R**2 * sp.sin(th)**2))
    coords = [R, th, sp.symbols("phi", real=True)]
    gam = [[[sp.Rational(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for k in range(3):
        for i in range(3):
            for j in range(3):
                gam[k][i][j] = sp.Rational(1, 2) * gi[k, k] * (
                    sp.diff(g[k, j], coords[i]) + sp.diff(g[k, i], coords[j]) - sp.diff(g[i, j], coords[k])
                )
    Rg_s = sp.Rational(0)
    for i in range(3):
        ric_ii = sp.Rational(0)
        for k in range(3):
            ric_ii += sp.diff(gam[k][i][i], coords[k]) - sp.diff(gam[k][i][k], coords[i])
            for l in range(3):
                ric_ii += gam[k][k][l] * gam[l][i][i] - gam[k][i][l] * gam[l][i][k]
        Rg_s += gi[i, i] * ric_ii
    require(sp.simplify(Rg_s - (-2 * sp.diff(R * (Ff - 1), R) / R**2)) == 0, "spherical R_g formula")
    # K_{ij} in (R, th, phi): K_11 = 2C/R^3, K_22 = K_33 = -C/R^3, K_13 = 3 J sin(th) / R^3
    # th^1 = dR/sqrt(F), th^2 = R dth, th^3 = R sin(th) dphi
    Kmat = sp.Matrix([
        [2 * C / (R**3 * Ff), 0, 3 * J * sp.sin(th)**2 / (R**2 * sqF)],
        [0, -C / R, 0],
        [3 * J * sp.sin(th)**2 / (R**2 * sqF), 0, -C * sp.sin(th)**2 / R],
    ])
    trK = sum(gi[i, i] * Kmat[i, i] for i in range(3))
    require(sp.simplify(trK) == 0, "witness tr_g K = 0")
    for i in range(3):
        div_i = sp.Rational(0)
        for j in range(3):
            dk = sp.diff(Kmat[j, i], coords[j])
            for l in range(3):
                dk -= gam[l][j][j] * Kmat[l, i] + gam[l][j][i] * Kmat[j, l]
            div_i += gi[j, j] * dk
        require(sp.simplify(div_i) == 0, f"witness div_g K [{i}] = 0")
    # div_g E = 0 for any chi(R, th) and E_3(R, th):
    chif = sp.Function("chif")(R, th)
    E3f = sp.Function("E3f")(R, th)
    sqg = R**2 * sp.sin(th) / sqF
    ER = sqF * (-sp.diff(chif, th) / (R**2 * sp.sin(th)))
    Eth = (1 / R) * (sqF * sp.diff(chif, R) / (R * sp.sin(th)))
    Ephi = E3f / (R * sp.sin(th))
    divE = (sp.diff(sqg * ER, R) + sp.diff(sqg * Eth, th) + sp.diff(sqg * Ephi, coords[2])) / sqg
    require(sp.simplify(divE) == 0, "witness div_g E = 0")
    # Angular momentum flux and spherical averages of sin^2, sin^4
    require(sp.integrate(3 * J * sp.sin(th)**3, (th, 0, sp.pi)) / 4 == J, "witness J flux")
    require(sp.integrate(sp.sin(th)**3, (th, 0, sp.pi)) / 2 == sp.Rational(2, 3), "<sin^2> = 2/3")
    require(sp.integrate(sp.sin(th)**5, (th, 0, sp.pi)) / 2 == sp.Rational(8, 15), "<sin^4> = 8/15")


def _cert_witness_integrals(
    label: str, R0: Fraction, Qv: Fraction, Jv: Fraction, pv: Fraction, Cv: Fraction,
    is_q0: bool, n_steps: int = 2500,
) -> None:
    u_sym = sp.symbols("u_sym", real=True)
    if not is_q0:
        mv = (R0 / 2) * (1 + Qv**2 / R0**2 + Fraction(4, 3) * Qv * pv / R0**4 + Fraction(4, 5) * pv**2 / R0**6)
        c2 = Qv**2
        c4 = Cv**2 + Fraction(4, 3) * Qv * pv
        c6 = Fraction(4, 5) * pv**2
    else:
        mv = (R0 / 2) * (1 + Fraction(4, 3) * pv**2 / R0**4)
        c2 = Fraction(0)
        c4 = Cv**2 + Fraction(4, 3) * pv**2
        c6 = Fraction(0)

    def sr(f: Fraction) -> sp.Rational:
        return sp.Rational(f.numerator, f.denominator)

    # Exact polynomial check of 0 < F(R0/u) <= 1 for all u in [0, 1] (i.e. R >= R0)
    iv_s = u_sym / sr(R0)
    F_poly = sp.Poly(1 - 2 * sr(mv) * iv_s + sr(c2) * iv_s**2 + sr(c4) * iv_s**4 + sr(c6) * iv_s**6, u_sym, domain="QQ")
    require(F_poly.as_expr().subs(u_sym, 1) == sr(Cv**2 / R0**4), f"{label} F(R0) = C^2/R0^4")
    require(F_poly.as_expr().subs(u_sym, 0) == 1, f"{label} F(inf) = 1")
    require(sp.count_roots(F_poly, 0, 1) == 0, f"{label} F > 0 on [R0, inf)")
    # Check 1 - F >= 0 on [0, 1]: since F(0) = 1 and F(1) = 1 here, factor out u*(1-u)
    omF = sp.Poly(1 - F_poly.as_expr(), u_sym, domain="QQ")
    q_omF, r_omF = sp.div(omF, sp.Poly(u_sym * (1 - u_sym), u_sym, domain="QQ"))
    require(bool(r_omF.is_zero), f"{label} 1-F divisible by u(1-u)")
    require(bool(q_omF.as_expr().subs(u_sym, 0) > 0), f"{label} (1-F)/(u(1-u)) > 0 at 0")
    require(sp.count_roots(q_omF, 0, 1) == 0, f"{label} F <= 1 on [R0, inf)")
    # Also check strict lower bound F >= 1/5 (Q>0) or F >= 1/10 (Q=0)
    f_lb = Fraction(1, 5) if not is_q0 else Fraction(1, 10)
    require(sp.count_roots(F_poly - sr(f_lb), 0, 1) == 0, f"{label} F > {f_lb}")

    # Rigorous 1D arb interval Riemann sum for I(u) = int_0^u (1-F)/(w sqrt(F)(1+sqrt(F))) dw
    # and bulk R_0, bdy = 2 C r_0 / R_0^2, G_lb(R_a) = r_0^2 / (8(r_0 + R_a)).
    invR0 = aq(1 / R0)
    m2a, c2a, c4a, c6a = aq(2 * mv), aq(c2), aq(c4), aq(c6)
    R0a, Qa, Ja, pa, Ca = aq(R0), aq(Qv), aq(Jv), aq(pv), aq(Cv)
    h = aq(1, n_steps)

    def f_and_g(u: arb) -> tuple[arb, arb]:
        iv = u * invR0
        iv2 = iv * iv
        iv3 = iv2 * iv
        iv4 = iv2 * iv2
        iv5 = iv4 * iv
        omf_u = invR0 * (m2a - c2a * iv - c4a * iv3 - c6a * iv5)
        fv = arb(1) - u * omf_u
        sqf = fv.sqrt()
        gv = omf_u / (sqf * (arb(1) + sqf))
        return fv, gv

    I_cum = [arb(0)]
    I_seg: list[arb] = []
    F_seg: list[arb] = []
    u_seg: list[arb] = []
    for k in range(n_steps):
        uk = aq(k, n_steps).union(aq(k + 1, n_steps))
        fk, gk = f_and_g(uk)
        arb_gt(fk, arb(0), f"{label} F > 0 seg {k}")
        nxt = I_cum[-1] + h * gk
        I_seg.append(I_cum[-1].union(nxt))
        F_seg.append(fk)
        u_seg.append(uk)
        I_cum.append(nxt)
    I1 = I_cum[-1]
    r0a = R0a * (-I1).exp()
    bdy = 2 * Ca * r0a / (R0a * R0a)
    bulk = arb(0)
    R0_3 = R0a * R0a * R0a
    for k in range(n_steps):
        uk, fk, Ik = u_seg[k], F_seg[k], I_seg[k]
        emI = (-Ik).exp()
        ratio = uk * (Ik - I1).exp()
        Phi = arb(1) + ratio * ratio
        if not is_q0:
            avg6 = 6 * Ca * Ca + 2 * (
                (6 * Qa * pa - 9 * Ja * Ja) * aq(2, 3)
                + pa * pa * (uk * uk / (R0a * R0a)) * (aq(16, 5) - 4 * fk * aq(2, 15))
            )
        else:
            avg6 = 6 * Ca * Ca + 2 * (
                pa * pa * (aq(16, 5) - fk * aq(2, 15)) - 9 * Ja * Ja * aq(2, 3)
            )
        bulk = bulk + h * (Phi * emI * avg6 * (uk * uk) / (4 * R0_3 * fk.sqrt()))

    mkn = ((Qa * Qa + (Qa * Qa * Qa * Qa + 4 * Ja * Ja).sqrt()) / arb(2)).sqrt()
    Ra = (mkn * mkn + Ja * Ja / (mkn * mkn)) / mkn
    Glb_Ra = (r0a * r0a) / (8 * (r0a + Ra))
    Glb_2m = (r0a * r0a) / (8 * (r0a + 2 * mkn))
    arb_gt(aq(mv), mkn, f"{label} m > m_KN")
    arb_gt(bdy, bulk + Glb_Ra, f"{label} bdy > bulk + G_lb(R_a)")
    if is_q0:
        arb_zero(Ra - 2 * mkn, 70, f"{label} R_a == 2 m_KN")
    else:
        arb_lt(Ra, 2 * mkn, f"{label} R_a < 2 m_KN")
        arb_gt(Glb_Ra, Glb_2m, f"{label} G_lb(R_a) > G_lb(2 m_KN)")
    diff = bdy - (bulk + Glb_Ra)
    thm1_lb = mkn + Glb_Ra + bulk - bdy
    arb_lt(thm1_lb, mkn, f"{label} Thm 1 bound < m_KN")
    if not is_q0:
        arb_lt(thm1_lb, Qa, f"{label} Thm 1 bound < Q")
    else:
        arb_lt(thm1_lb, (aq(27, 64)).sqrt().sqrt() * mkn, f"{label} Thm 1 bound < (3/4)^(3/4) m_KN")
    r0_b = cert_bounds_str(r0a, 4)
    bd_b = cert_bounds_str(bdy, 4)
    bk_b = cert_bounds_str(bulk, 4)
    gl_b = cert_bounds_str(Glb_Ra, 5)
    df_b = cert_bounds_str(diff, 4)
    t1_b = cert_bounds_str(thm1_lb, 4)
    mkn_str = "1" if (is_q0 and Jv == 1) else f"{cert_trunc(mkn, 10)}..."
    if is_q0 and Jv == 1:
        arb_zero(mkn - arb(1), 70, f"{label} m_KN == 1")
    print(f"  {label}: m={mv}, m_KN={mkn_str}, F in ({f_lb}, 1]")
    print(f"    r_0 in [{r0_b[0]}, {r0_b[1]}], bdy in [{bd_b[0]}, {bd_b[1]}], "
          f"R_0_bulk in [{bk_b[0]}, {bk_b[1]}]")
    print(f"    G_lb(R_a) in [{gl_b[0]}, {gl_b[1]}], bdy-(R_0+G_lb) in [{df_b[0]}, {df_b[1]}], "
          f"Thm1_lb in [{t1_b[0]}, {t1_b[1]}]")


def verify_section_6() -> None:
    print("[Sec 6] Closed-form witnesses (Prop 6.2)")
    _verify_witness_constraints_symbolic()
    # Check 8 - 24/5 = 16/5
    require(Fraction(8, 1) - Fraction(24, 5) == Fraction(16, 5), "12*(2/3) - 9*(8/15) = 16/5")
    require(Fraction(2, 3) - Fraction(8, 15) == Fraction(2, 15), "<sin^2(1-sin^2)> = 2/15")
    _cert_witness_integrals("W1 (Q=1, J=1/5)", Fraction(1), Fraction(1), Fraction(1, 5), Fraction(1, 10), Fraction(1), False, 2500)
    _cert_witness_integrals("W2 (Q=0, J=1)", Fraction(2), Fraction(0), Fraction(1), Fraction(2), Fraction(4), True, 2500)
    # Also check Q_E = 3/5, Q_B = 4/5 gives Q^2 = 1 and h > 0 bounds
    require(Fraction(3, 5)**2 + Fraction(4, 5)**2 == 1, "3/5, 4/5 Pythagorean")
    require(6 * Fraction(1) * Fraction(1, 10) - 9 * Fraction(1, 5)**2 == Fraction(6, 25), "W1 6Qp - 9J^2 = 6/25")
    require(4 * 3 - 9 == 3, "W2 min R^6 h = 3")


# ---------------------------------------------------------------------------
# Section 7: Prop 7.1 extreme RN & ingoing extreme KN maximal slices
# ---------------------------------------------------------------------------
def verify_section_7() -> None:
    print("[Sec 7] Extreme RN & ingoing extreme KN (Prop 7.1)")
    R, M, C, a, th = sp.symbols("R M C a th", positive=True)
    # (a) Extreme RN
    F = (1 - M / R)**2 + C**2 / R**4
    Rg = sp.expand(-2 * sp.diff(R * (F - 1), R) / R**2)
    require(sp.expand(Rg - (6 * C**2 / R**6 + 2 * M**2 / R**4)) == 0, "ext RN Hamiltonian")
    H_S = sp.simplify((2 * sp.sqrt(F) / R).subs(R, M))
    require(sp.simplify(H_S - 2 * C / M**3) == 0, "ext RN H_S = 2C/M^3")
    # 1D ODE: y = R - M, dR/ds = R sqrt(F) => (y'(s))^2 = R^2 F = y^2 + C^2 / R^2
    require(sp.expand(R**2 * F - ((R - M)**2 + C**2 / R**2)) == 0, "ext RN 1D ODE y = R - M")
    # Ingoing EF V_0'(R) = R^4 / (S_c (C + S_c)), S_c = sqrt(C^2 + R^2 (R-M)^2)
    Del = (R - M)**2
    Sc = sp.sqrt(C**2 + R**2 * Del)
    V0p_rn = R**4 / (Sc * (C + Sc))
    require(sp.simplify(V0p_rn.subs(R, M) - M**4 / (2 * C**2)) == 0, "ext RN V0'(M)")
    # Induced g_RR = -(1 - M/R)^2 (V0')^2 + 2 V0' == 1 / F
    gRR = -(Del / R**2) * V0p_rn**2 + 2 * V0p_rn
    require(sp.simplify(gRR - 1 / F) == 0, "ext RN induced g_RR = 1/F")
    # Radial barrier w_1(R) = int_R^inf 2 / (s^{3/2} F(s)^{3/2}) ds satisfies L w_1 = -R^{-5/2}
    w1p = -2 / (R**sp.Rational(3, 2) * F**sp.Rational(3, 2))
    Lw1 = sp.simplify(sp.diff(R**2 * F**sp.Rational(3, 2) * w1p, R) / R**2)
    require(sp.simplify(Lw1 + R**sp.Rational(-5, 2)) == 0, "Prop 7.1(b) barrier L w_1 = -R^{-5/2}")

    # (b) Ingoing extreme KN in (v, R, th, phi): V_0'(R; a), q_r, D_0, and linearization
    V0p = R**2 * (R**2 + a**2) / (Sc * (C + Sc))
    qr = (R**2 + a**2) - Del * V0p
    require(sp.simplify(qr - C * (R**2 + a**2) / Sc) == 0, "ext KN q_r")
    D0r = 2 * (R**2 + a**2) * V0p - Del * V0p**2
    require(sp.simplify(D0r - R**2 * (R**2 + a**2)**2 / Sc**2) == 0, "ext KN D0_r")
    # Linearization numerator: d/dVp [ (Del Vp - R^2) / sqrt(2 R^2 Vp - Del Vp^2) ] = R^4 / D^{3/2}
    Vp = sp.symbols("Vp", real=True)
    D_vp = 2 * R**2 * Vp - Del * Vp**2
    num_lin = sp.expand(Del * D_vp - (Del * Vp - R**2) * (R**2 - Del * Vp))
    require(num_lin == R**4, "ext KN linearization R^4 / D^{3/2}")
    # Kerr-Schild coordinate map X -> (x, y, z): x = X1 - (a/R) X2, y = X2 + (a/R) X1, z = X3
    X1, X2, X3 = sp.symbols("X1 X2 X3", real=True)
    xk, yk = X1 - a * X2 / R, X2 + a * X1 / R
    require(sp.cancel(xk**2 + yk**2 - (1 + a**2 / R**2) * (X1**2 + X2**2)) == 0, "KS oblate radius")
    require(sp.cancel((R * xk + a * yk) / (R**2 + a**2) - X1 / R) == 0, "KS l_x")
    require(sp.cancel((R * yk - a * xk) / (R**2 + a**2) - X2 / R) == 0, "KS l_y")
    # Check Jacobian of (X1, X2, X3) -> (x, y, z) equals Sigma / R^2 = 1 + a^2 X3^2 / R^4 > 0.
    Rs = sp.sqrt(X1**2 + X2**2 + X3**2)
    Jks = sp.Matrix([X1 - a * X2 / Rs, X2 + a * X1 / Rs, X3]).jacobian([X1, X2, X3])
    det_Jks = sp.cancel(Jks.det())
    require(sp.cancel(det_Jks - (1 + a**2 * X3**2 / Rs**4)) == 0, "KS Jacobian = Sigma / R^2 > 0")
    # Explicit symbolic pullback of ell and eta = -dT^2 + dx^2 + dy^2 + dz^2
    # from Kerr-Schild (T, x, y, z) to (v, R, th, phi) via (7.2).
    vs, ths, phs = sp.symbols("vs ths phs", real=True)
    X1s = R * sp.sin(ths) * sp.cos(phs)
    X2s = R * sp.sin(ths) * sp.sin(phs)
    X3s = R * sp.cos(ths)
    Ts = vs - R
    xs = X1s - a * X2s / R
    ys = X2s + a * X1s / R
    zs = X3s
    coords_ef = [vs, R, ths, phs]
    J4 = sp.Matrix([Ts, xs, ys, zs]).jacobian(coords_ef)
    ell_ks = sp.Matrix([
        1,
        sp.cancel((R * xs + a * ys) / (R**2 + a**2)),
        sp.cancel((R * ys - a * xs) / (R**2 + a**2)),
        zs / R,
    ])
    ell_pb = J4.T * ell_ks
    ell_exp = sp.Matrix([1, 0, 0, -a * sp.sin(ths)**2])
    eta_pb = J4.T * sp.diag(-1, 1, 1, 1) * J4
    Sig_s = R**2 + a**2 * sp.cos(ths)**2
    eta_exp = sp.Matrix([
        [-1, 1, 0, 0],
        [1, 0, 0, -a * sp.sin(ths)**2],
        [0, 0, Sig_s, 0],
        [0, -a * sp.sin(ths)**2, 0, (R**2 + a**2) * sp.sin(ths)**2],
    ])

    def _trig_red(expr):
        e = sp.expand(sp.cancel(expr))
        e = sp.expand(e.subs(sp.cos(phs)**2, 1 - sp.sin(phs)**2))
        return sp.expand(e.subs(sp.cos(ths)**2, 1 - sp.sin(ths)**2))

    for i in range(4):
        require(_trig_red(ell_pb[i] - ell_exp[i]) == 0, f"KS pullback ell[{i}]")
        for j in range(4):
            require(_trig_red(eta_pb[i, j] - eta_exp[i, j]) == 0, f"KS pullback eta[{i},{j}]")

    # Check 4D Einstein-Maxwell equations, H(phi; a) == tr_g K, induced 3D constraints,
    # and horizon theta_+ == 0 at R = M on 256-bit arb 2D Taylor jets in (R, th).
    # Coords: (v, R, th, phi) -> deriv_map = [2, 0, 1, 2] (only R=0, th=1 vary)
    dmap4 = [2, 0, 1, 2]
    dmap3 = [0, 1, 2]
    # Test (M, a, Q, C, R0, th0) both AT horizon R0 = M and OUTSIDE horizon R0 = 7/5 * M
    for idx, (Mv, av, Qv, Cv, R0v, th0v) in enumerate([
        (Fraction(5, 1), Fraction(3, 5), None, Fraction(10, 1), Fraction(5, 1), Fraction(7, 10)),
        (Fraction(5, 1), Fraction(3, 5), None, Fraction(10, 1), Fraction(7, 1), Fraction(11, 10)),
    ]):
        Ma, aa, Ca = aq(Mv), aq(av), aq(Cv)
        Qa = (Ma * Ma - aa * aa).sqrt()
        Rj = Jet2({(0, 0): aq(R0v), (1, 0): arb(1)}, 3)
        sn = jet_sin(aq(th0v), 3, 1)
        cs = jet_cos(aq(th0v), 3, 1)
        sn2 = sn * sn
        cs2 = cs * cs
        Sig = Rj * Rj + aa * aa * cs2
        twoH = (2 * Ma * Rj - Qa * Qa) / Sig
        # l_mu = (1, 0, 0, -a sin^2 th)
        lm = [Jet2.const(1, 3), Jet2.const(0, 3), Jet2.const(0, 3), sn2 * (-aa)]
        # eta in (v, R, th, phi): -dv^2 + 2 dv dR - 2 a sin^2 dR dphi + Sig dth^2 + (R^2+a^2) sin^2 dphi^2
        z3 = Jet2.const(0, 3)
        g_lor = [
            [Jet2.const(-1, 3), Jet2.const(1, 3), z3, z3],
            [Jet2.const(1, 3), z3, z3, sn2 * (-aa)],
            [z3, z3, Sig, z3],
            [z3, sn2 * (-aa), z3, (Rj * Rj + aa * aa) * sn2],
        ]
        for i in range(4):
            for j in range(4):
                g_lor[i][j] = (g_lor[i][j] + twoH * lm[i] * lm[j]).trunc(2)
        gi_lor = mat_inv_jet(g_lor)
        gam4 = christoffel_n(g_lor, gi_lor, dmap4)
        ric4 = ricci_tensor_val(gam4, dmap4)

        # Maxwell 1-form A_mu = -(Q R / Sig) l_mu
        A_pot = [((Rj * (-Qa) / Sig) * lm[i]).trunc(2) for i in range(4)]
        F4 = [[A_pot[j].d(dmap4[i]) - A_pot[i].d(dmap4[j]) for j in range(4)] for i in range(4)]
        F4_up = [[Jet2.const(0, 1) for _ in range(4)] for _ in range(4)]
        for i in range(4):
            for j in range(4):
                acc = Jet2.const(0, 1)
                for p_i in range(4):
                    for q_i in range(4):
                        acc = acc + gi_lor[i][p_i] * gi_lor[j][q_i] * F4[p_i][q_i]
                F4_up[i][j] = acc
        sq_mg = (Sig * sn).trunc(2)
        # Check div F = 0
        for j in range(4):
            dfj = sum(((sq_mg * F4_up[i][j]).d(dmap4[i]).val() for i in range(4)), arb(0))
            arb_zero(dfj, 55, f"KN{idx} Maxwell div F [{j}]")
        # Check Ric_{mu nu} = 2 (F_{mu a} F_{nu}^a - (1/4) g_{mu nu} F^2)
        F2 = sum((F4[i][j].val() * F4_up[i][j].val() for i in range(4) for j in range(4)), arb(0))
        for i in range(4):
            for j in range(i, 4):
                ff = sum((F4[i][p_i].val() * F4[j][q_i].val() * gi_lor[p_i][q_i].val()
                          for p_i in range(4) for q_i in range(4)), arb(0))
                t8 = 2 * (ff - aq(1, 4) * g_lor[i][j].val() * F2)
                arb_zero(ric4[i][j] - t8, 55, f"KN{idx} Einstein-Maxwell [{i},{j}]")

        # Slice v = V_0(R; a) + phi(R, th), with phi = 0 on R = M (nonzero d_R phi, d_R d_th phi, etc.)
        Delj = (Rj - Ma) * (Rj - Ma)
        Scj = (Jet2.const(Ca * Ca, 3) + Rj * Rj * Delj).sqrt()
        V0pj = (Rj * Rj * (Rj * Rj + aa * aa)) / (Scj * (Scj + Ca))
        # Perturbation phi(dR, dth) vanishing at dR = 0 when idx == 0 (on S = {R = M})
        phij = Jet2({
            (1, 0): aq(1, 11), (1, 1): aq(-2, 13), (2, 0): aq(1, 17),
            (1, 2): aq(1, 19), (2, 1): aq(-1, 23), (3, 0): aq(1, 29),
            (0, 1): arb(0) if idx == 0 else aq(1, 9),
            (0, 2): arb(0) if idx == 0 else aq(-1, 15),
        }, 3)
        Vr = V0pj.trunc(2) + phij.d(0)
        Vth = phij.d(1)
        dS = [Jet2.const(1, 2), -Vr, -Vth, Jet2.const(0, 2)]
        g_dS = [sum((gi_lor[i][j] * dS[j] for j in range(4)), Jet2.const(0, 2)) for i in range(4)]
        norm2 = -sum((dS[i] * g_dS[i] for i in range(4)), Jet2.const(0, 2))
        arb_gt(norm2.val(), arb(0), f"KN{idx} slice spacelike")
        Dj = (2 * (Rj * Rj + aa * aa) * Vr - Delj * Vr * Vr - aa * aa * sn2 - Vth * Vth).trunc(2)
        arb_zero(norm2.val() - (Dj / Sig.trunc(2)).val(), 55, f"KN{idx} D formula")
        n_up = [(-g_dS[i]) / norm2.sqrt() for i in range(4)]
        # Tangent vectors to slice: E_0 = Vr d_v + d_R, E_1 = Vth d_v + d_th, E_2 = d_phi
        z2 = Jet2.const(0, 2)
        o2 = Jet2.const(1, 2)
        E_tan = [[Vr, o2, z2, z2], [Vth, z2, o2, z2], [z2, z2, z2, o2]]
        g3 = [[Jet2.const(0, 2) for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                g3[i][j] = sum((g_lor[p_i][q_i] * E_tan[i][p_i] * E_tan[j][q_i]
                                for p_i in range(4) for q_i in range(4)), z2)
        gi3 = mat_inv_jet(g3)
        gam3 = christoffel_n(g3, gi3, dmap3)
        R3 = ricci_scalar_val(gi3, gam3, dmap3)
        # K_{ij} = g_lor(nabla_{E_i} n, E_j)
        K3 = [[Jet2.const(0, 1) for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                acc = Jet2.const(0, 1)
                for p_i in range(4):
                    for q_i in range(4):
                        dn_q = n_up[q_i].d(dmap4[p_i]) + sum(
                            (gam4[q_i][p_i][s_i] * n_up[s_i] for s_i in range(4)), Jet2.const(0, 1)
                        )
                        for r_i in range(4):
                            acc = acc + E_tan[i][p_i] * dn_q * g_lor[q_i][r_i] * E_tan[j][r_i]
                K3[i][j] = acc
        trK3 = sum((gi3[i][j] * K3[i][j] for i in range(3) for j in range(3)), Jet2.const(0, 1))
        # Compare trK3 with explicit divergence formula H(phi; a)
        sqS = Sig.trunc(2).sqrt()
        sqD = Dj.sqrt()
        flux_r = sn.trunc(2) * sqS * (Delj.trunc(2) * Vr - (Rj * Rj + aa * aa).trunc(2)) / sqD
        flux_th = sn.trunc(2) * sqS * Vth / sqD
        H_form = (flux_r.d(0).val() + flux_th.d(1).val()) / sq_mg.val()
        arb_zero(trK3.val() - H_form, 55, f"KN{idx} tr_g K == H(phi; a)")

        # Check induced E_i = F(E_i, n), B^i = (1/2) eps^{ijk} F(E_j, E_k) (with eps_{012} = +sqrt(det g3))
        det_g3 = (
            g3[0][0] * (g3[1][1] * g3[2][2] - g3[1][2] * g3[2][1])
            - g3[0][1] * (g3[1][0] * g3[2][2] - g3[1][2] * g3[2][0])
            + g3[0][2] * (g3[1][0] * g3[2][1] - g3[1][1] * g3[2][0])
        )
        sqg3 = det_g3.sqrt()
        E_dn = [sum((F4[p_i][q_i] * E_tan[i][p_i] * n_up[q_i]
                     for p_i in range(4) for q_i in range(4)), Jet2.const(0, 1)) for i in range(3)]
        E_up = [sum((gi3[i][j] * E_dn[j] for j in range(3)), Jet2.const(0, 1)) for i in range(3)]
        F3 = [[sum((F4[p_i][q_i] * E_tan[i][p_i] * E_tan[j][q_i]
                    for p_i in range(4) for q_i in range(4)), Jet2.const(0, 1))
               for j in range(3)] for i in range(3)]
        # B^i = (1/2) eps^{ijk} F3_{jk}; verify div(K - trK g) + 2 E x B = 0.
        B_up = [F3[1][2] / sqg3, F3[2][0] / sqg3, F3[0][1] / sqg3]
        B_dn = [sum((g3[i][j] * B_up[j] for j in range(3)), Jet2.const(0, 1)) for i in range(3)]
        E2v = sum((E_dn[i].val() * E_up[i].val() for i in range(3)), arb(0))
        B2v = sum((B_dn[i].val() * B_up[i].val() for i in range(3)), arb(0))
        K2v = sum((gi3[i][k].val() * gi3[j][l].val() * K3[i][j].val() * K3[k][l].val()
                   for i in range(3) for j in range(3) for k in range(3) for l in range(3)), arb(0))
        arb_zero(R3 + trK3.val() * trK3.val() - K2v - 2 * (E2v + B2v), 52, f"KN{idx} 3D Ham")
        arb_zero(sum(((sqg3 * E_up[i]).d(i).val() for i in range(3)), arb(0)), 52, f"KN{idx} div E = 0")
        arb_zero(sum(((sqg3 * B_up[i]).d(i).val() for i in range(3)), arb(0)), 52, f"KN{idx} div B = 0")
        # (E x B)_i = sqg3 * [E^j B^k - E^k B^j]
        ExB = [
            sqg3.val() * (E_up[1].val() * B_up[2].val() - E_up[2].val() * B_up[1].val()),
            sqg3.val() * (E_up[2].val() * B_up[0].val() - E_up[0].val() * B_up[2].val()),
            sqg3.val() * (E_up[0].val() * B_up[1].val() - E_up[1].val() * B_up[0].val()),
        ]
        # Codazzi: div(K - trK g)_i = G(n, E_i) = -2 (E x B)_i (with E_i = F(E_i, n), B^i = +(1/2) eps^{ijk} F_{jk})
        for i in range(3):
            div_pi = -trK3.d(i).val()
            for j in range(3):
                for k in range(3):
                    dk = K3[k][i].d(j).val()
                    for mm in range(3):
                        dk = dk - gam3[mm][j][k].val() * K3[mm][i].val() - gam3[mm][j][i].val() * K3[k][mm].val()
                    div_pi = div_pi + gi3[j][k].val() * dk
            arb_zero(div_pi + 2 * ExB[i], 52, f"KN{idx} 3D Mom [{i}]")
        # Check E_1 > 0 (so Q_E = +Q)
        arb_gt(E_up[0].val(), arb(0), f"KN{idx} E^R > 0")

        # At horizon R = M (idx == 0), check theta_+ == 0 and H_S > 0
        if idx == 0:
            s00 = gi3[0][0].sqrt()
            nu3 = [gi3[0][i] / s00 for i in range(3)]
            HS_v = sum(((sqg3 * nu3[i]).d(i).val() for i in range(3)), arb(0)) / sqg3.val()
            Knn_v = sum((K3[i][j].val() * nu3[i].val() * nu3[j].val()
                         for i in range(3) for j in range(3)), arb(0))
            trSK_v = trK3.val() - Knn_v
            arb_zero(HS_v + trSK_v, 52, "KN0 horizon theta_+ == 0")
            arb_gt(HS_v, arb(0), "KN0 horizon H_S > 0")
            # Check xi = d_v + (a/(M^2+a^2)) d_phi equals (n + nu) / sqrt(norm2)
            nu4 = [sum((nu3[i].val() * E_tan[i][p_i].val() for i in range(3)), arb(0)) for p_i in range(4)]
            xi4 = [arb(1), arb(0), arb(0), aa / (Ma * Ma + aa * aa)]
            inv_n = arb(1) / norm2.val().sqrt()
            for p_i in range(4):
                arb_zero(xi4[p_i] - inv_n * (n_up[p_i].val() + nu4[p_i]), 52, f"KN0 xi == (n+nu)/|dS| [{p_i}]")
    # Verify ingoing-EF to Boyer-Lindquist transformation (exact 8-var fmpz_mpoly,
    # clearing the positive denominator Del^2 * Sig * A, with s2 = sin^2(th))
    # and asymptotic J = -M*a, Q_E = Q.
    ctx8 = fmpz_mpoly_ctx.get(["R", "M", "a", "s2", "dt", "dR", "dth", "dp"])
    Rf, Mf, af, s2f, dtf, dRf, dthf, dpf = ctx8.gens()
    Delf = (Rf - Mf) ** 2
    Sigf = Rf ** 2 + af ** 2 * (1 - s2f)
    Af = (Rf ** 2 + af ** 2) ** 2 - af ** 2 * Delf * s2f
    dvD = Delf * dtf + (Rf ** 2 + af ** 2) * dRf
    dpkD = Delf * dpf + af * dRf
    lD = Delf * dtf - af * s2f * Delf * dpf + Sigf * dRf
    require(dvD - af * s2f * dpkD == lD, "KN l in BL")
    twoM = 2 * Mf * Rf - (Mf ** 2 - af ** 2)
    ef_num = Af * (
        Sigf * (
            -(dvD ** 2) + 2 * dvD * Delf * dRf - 2 * af * s2f * Delf * dRf * dpkD
            + Sigf * (Delf ** 2) * (dthf ** 2) + (Rf ** 2 + af ** 2) * s2f * (dpkD ** 2)
        )
        + twoM * (lD ** 2)
    )
    bl_num = (
        -(Delf ** 3) * (Sigf ** 2) * (dtf ** 2)
        + Delf * (Sigf ** 2) * Af * (dRf ** 2)
        + (Delf ** 2) * (Sigf ** 2) * Af * (dthf ** 2)
        + (Delf ** 2) * s2f * ((Af * dpf - af * twoM * dtf) ** 2)
    )
    require(ef_num == bl_num, "KN ingoing EF == BL ADM form")
    # Leading K(nu, eta) = -(1/2) g_{phi phi} d_R(beta_phi) = -3 M a sin^2(th) / R^2 + O(R^{-3})
    s2_s = sp.symbols("s2_s", positive=True)
    Sig_s = R**2 + a**2 * (1 - s2_s)
    A_bl = (R**2 + a**2)**2 - a**2 * Del * s2_s
    beta_phi = -a * (2 * M * R - (M**2 - a**2)) / A_bl
    gpp_bl = A_bl * s2_s / Sig_s
    pn, pd = sp.fraction(sp.together(R**2 * (-sp.Rational(1, 2) * gpp_bl * sp.diff(beta_phi, R))))
    Pn, Pd = sp.Poly(sp.expand(pn), R), sp.Poly(sp.expand(pd), R)
    require(Pn.degree() == Pd.degree(), "KN K(nu, eta) R^{-2} degree")
    K_rphi_lc = sp.cancel(Pn.LC() / Pd.LC())
    require(sp.expand(K_rphi_lc - (-3 * M * a * s2_s)) == 0, "KN leading K(nu, eta)")
    K_rphi_lead = K_rphi_lc.subs(s2_s, sp.sin(th)**2)
    require(sp.integrate(K_rphi_lead * sp.sin(th), (th, 0, sp.pi)) / 4 == -M * a, "KN J = -M*a")
    # Also check dt_0 / dR = V_0' - (R^2 + a^2)/Del = -C (R^2 + a^2) / (Del * S_c)
    require(sp.simplify(V0p - (R**2 + a**2) / Del + C * (R**2 + a**2) / (Del * Sc)) == 0, "KN dt_0/dR")
    print("  OK: ext RN + 4D ext KN Einstein-Maxwell, H(phi;a), 3D constraints, theta_+=0, xi, BL J=-M*a")


def main() -> int:
    print("PC-12661 Standalone Verification")
    print(f"Python {sys.version.split()[0]}, SymPy {sp.__version__}, python-flint {flint.__version__}, arb prec={ctx.prec} bits")
    verify_section_1()
    verify_section_2()
    verify_section_3()
    verify_section_4()
    verify_section_5()
    verify_section_6()
    verify_section_7()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} checks)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
