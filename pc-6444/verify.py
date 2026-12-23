#!/usr/bin/env python3
"""Standalone offline exact and interval-certified verifier for PC-6444.

Verifies every algebraic, symbolic, and certified-interval claim in proof.md:
  1. Gaussian null coordinate (GNC) null constraint equations (Raychaudhuri,
     Damour-Navier-Stokes, cross-focusing), general cut expansion and twist
     transformation (D=4 diagonal symbolic, D=4 non-diagonal, D=5 with nonzero
     twist), and the Engelhardt-Wall stationary-sheet cut formula.
  2. Symbolic-n equivalence of the exact marginal-cut PDE with the corrected
     BNR constant-affine-parameter gauge, exact symbolic-n lightcone-cut
     invariance, and the exact discrepancy of the printed D=4 BNR formula
     (arXiv:1812.06987, Eqs. (37)-(39)), including the r = 2 + z^2/4 test cut.
  3. Kruskal-Szekeres metric, vacuum Einstein equation (D=4, D=5, symbolic n),
     and Christoffel symbols for the extremal-surface maximum principle.
  4. Symbolic-n O(eps^2) BNR area derivation for t=0 deformed spheres in
     Schwarzschild-Tangherlini-(A)dS (every intermediate step in proof.md,
     plus direct 2-jet cross-check) and general-n lightcone-cut branch
     asymmetry (N_{-k} gives 0, N_{+l} gives 4 * A_{2,l}).
  5. Symbolic-(n, r) binomial sum-of-squares positivity of Q, full polynomial
     expansion for n = 2..20, compact D=4 formula, and exact rational table.
  6. Independent explicit hyperspherical-coordinate 2-jet solver (first
     variation of area, warped-product scalar curvature, full S_2(z) with no
     integration-by-parts shortcut) across D=4..7, multi-mode profiles, and a
     non-axisymmetric D=4 (l=2, m=2) mode.
  7. D=4 Schwarzschild-(A)dS exact O(eps) shear-restoration check (eikonal
     equation, shear tensor, and A_2^{BNR} + Delta A_2 = 0 identically).
  8. Printed (uncorrected) D=4 BNR formula: leading lambda^3 sum-of-squares,
     exact rational-in-log(x) expressions (both difference formula and direct
     coordinate evaluation of Eqs. (38)-(39)), discriminants, S -> 1 limits,
     and certified arb enclosures.
  9. Off-center totally umbilic sphere in D=4 isotropic Schwarzschild
     (R_0 = r_h, r_0 = 25/16 r_h): isometry, exact umbilicity, exact S_0..S_4
     in Legendre basis, F[S] = O(a^5), A_4 = -6438933*pi/8028160, and
     independent origin-centered Schwarzschild-coordinate (r, w) 4-jet check.
 10. Certified finite-epsilon (eps = 1/1000) nonlinear sub/supersolution
     barriers on [-1, 1] in flint.arb for D=4, r_0 = 2, Y = P_2, kappa = 0, 1.

Dependencies: Python >= 3.10 standard library, sympy, python-flint.
Uses zero floating-point literals and zero uncertified floating-point checks.
"""

from __future__ import annotations

from fractions import Fraction
import sys

from flint import arb, ctx, fmpq, fmpq_poly
import sympy as sp

CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    """Raise RuntimeError unless cond is strictly True."""
    global CHECK_COUNT
    if cond is not True:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def require_eq(lhs: object, rhs: object, msg: str) -> None:
    """Raise RuntimeError unless lhs == rhs."""
    require(bool(lhs == rhs), f"{msg}: got {lhs!r}, expected {rhs!r}")


def require_lt(lhs: arb, rhs: arb, msg: str) -> None:
    """Raise RuntimeError unless finite arb balls satisfy lhs < rhs strictly."""
    ok = bool(lhs.is_finite()) and bool(rhs.is_finite()) and bool(lhs < rhs)
    require(ok, f"{msg}: could not certify {lhs} < {rhs}")


def require_gt(lhs: arb, rhs: arb, msg: str) -> None:
    """Raise RuntimeError unless finite arb balls satisfy lhs > rhs strictly."""
    require_lt(rhs, lhs, msg)


def arb_q(p: int, q: int = 1) -> arb:
    """Exact arb ball enclosing the rational p/q."""
    return arb(fmpq(p, q))


def arb_interval(lo: fmpq, hi: fmpq) -> arb:
    """Exact arb ball covering [lo, hi], verified to contain both endpoints."""
    center = (lo + hi) / fmpq(2, 1)
    half = (hi - lo) / fmpq(2, 1)
    box = arb(center, half)
    require(bool(box.contains(lo)) and bool(box.contains(hi)), "interval cover")
    return box


# ---------------------------------------------------------------------------
# Fast exact polynomial-jet helpers over QQ using flint.fmpq_poly
# ---------------------------------------------------------------------------


def poly_const(c: fmpq) -> fmpq_poly:
    return fmpq_poly([c])


def poly_x() -> fmpq_poly:
    return fmpq_poly([fmpq(0, 1), fmpq(1, 1)])


def poly_div_exact(num: fmpq_poly, den: fmpq_poly, msg: str) -> fmpq_poly:
    quo, rem = divmod(num, den)
    require(bool(rem == fmpq_poly()), f"non-exact poly division ({msg})")
    return quo


def poly_int_sn(p: fmpq_poly, n: int) -> fmpq:
    """Normalized integral int_{-1}^1 p(z) (1-z^2)^{(n-2)/2} dz / int (1-z^2)^{(n-2)/2} dz."""
    coeffs = p.coeffs()
    total = fmpq(0, 1)
    moment = fmpq(1, 1)
    for deg in range(0, len(coeffs), 2):
        if deg > 0:
            i = (deg // 2) - 1
            moment = moment * fmpq(2 * i + 1, n + 1 + 2 * i)
        total = total + coeffs[deg] * moment
    return total


def gegenbauer_poly(deg: int, n: int) -> fmpq_poly:
    """Zonal harmonic C_deg^{(n-1)/2}(z) on S^n (n >= 2)."""
    al = fmpq(n - 1, 2)
    z = poly_x()
    if deg == 0:
        return poly_const(fmpq(1, 1))
    if deg == 1:
        return z * (fmpq(2, 1) * al)
    c_prev = poly_const(fmpq(1, 1))
    c_curr = z * (fmpq(2, 1) * al)
    for m in range(2, deg + 1):
        c_next = (
            z * c_curr * (fmpq(2, 1) * (fmpq(m - 1, 1) + al))
            - c_prev * (fmpq(m - 2, 1) + fmpq(2, 1) * al)
        ) * fmpq(1, m)
        c_prev, c_curr = c_curr, c_next
    return c_curr


class PolyJet:
    """Truncated power series sum_{m=0}^{ord} c_m(z) eps^m over QQ[z]."""

    __slots__ = ("c",)

    def __init__(self, coeffs: list[fmpq_poly]) -> None:
        self.c = coeffs

    @staticmethod
    def const(val: fmpq, order: int) -> PolyJet:
        return PolyJet([poly_const(val)] + [fmpq_poly()] * order)

    def __add__(self, other: PolyJet) -> PolyJet:
        return PolyJet([a + b for a, b in zip(self.c, other.c)])

    def __sub__(self, other: PolyJet) -> PolyJet:
        return PolyJet([a - b for a, b in zip(self.c, other.c)])

    def __neg__(self) -> PolyJet:
        return PolyJet([-a for a in self.c])

    def __mul__(self, other: PolyJet) -> PolyJet:
        order = len(self.c) - 1
        out: list[fmpq_poly] = []
        for i in range(order + 1):
            acc = fmpq_poly()
            for j in range(i + 1):
                acc = acc + self.c[j] * other.c[i - j]
            out.append(acc)
        return PolyJet(out)

    def scale(self, s: fmpq) -> PolyJet:
        return PolyJet([a * s for a in self.c])

    def mul_poly(self, p: fmpq_poly) -> PolyJet:
        return PolyJet([a * p for a in self.c])

    def div_poly_exact(self, p: fmpq_poly, msg: str) -> PolyJet:
        return PolyJet([poly_div_exact(a, p, msg) for a in self.c])

    def deriv(self) -> PolyJet:
        return PolyJet([a.derivative() for a in self.c])

    def rpow(self, exp: fmpq, a0_pow: fmpq) -> PolyJet:
        """Compute self^exp when self.c[0] is a nonzero rational constant."""
        order = len(self.c) - 1
        require(self.c[0].degree() == 0, "rpow requires constant leading term")
        a0 = self.c[0][0]
        inv_a0 = fmpq(1, 1) / a0
        u = PolyJet([fmpq_poly()] + [a * inv_a0 for a in self.c[1:]])
        res = PolyJet.const(fmpq(1, 1), order)
        uk = PolyJet.const(fmpq(1, 1), order)
        binom = fmpq(1, 1)
        for m in range(1, order + 1):
            binom = binom * (exp - fmpq(m - 1, 1)) * fmpq(1, m)
            uk = uk * u
            res = res + uk.scale(binom)
        return res.scale(a0_pow)

    def inv(self) -> PolyJet:
        require(self.c[0].degree() == 0, "inv requires constant leading term")
        a0 = self.c[0][0]
        return self.rpow(fmpq(-1, 1), fmpq(1, 1) / a0)

    def log_shifted(self) -> PolyJet:
        """Compute log(self / self.c[0]) when self.c[0] is a nonzero constant."""
        order = len(self.c) - 1
        require(self.c[0].degree() == 0, "log_shifted requires constant c[0]")
        inv_a0 = fmpq(1, 1) / self.c[0][0]
        u = PolyJet([fmpq_poly()] + [a * inv_a0 for a in self.c[1:]])
        res = PolyJet.const(fmpq(0, 1), order)
        uk = PolyJet.const(fmpq(1, 1), order)
        for m in range(1, order + 1):
            uk = uk * u
            sgn = 1 if (m % 2 == 1) else -1
            res = res + uk.scale(fmpq(sgn, m))
        return res


def a2_exact_fmpq(n: int, x: fmpq, k: fmpq, lam: int) -> fmpq:
    """Closed-form A_{2,l}(n, x, kappa) from Theorem 1 (with r_h = 1)."""
    nf = fmpq(n, 1)
    lf = fmpq(lam, 1)
    one = fmpq(1, 1)
    q = x ** (n - 1)
    al = nf * (fmpq(n - 1, 1) + fmpq(n + 1, 1) * k) * fmpq(1, 2)
    b = al + lf
    fx = one - (one + k) / q + k * x * x
    q_poly = (
        b * b * (fmpq(2, 1) * q * x * x - fmpq(n + 1, 1) * x * x + fmpq(n - 1, 1))
        - fmpq(n + 1, 1) * b * lf * (x - one)
        * (q * x + q - nf * x + fmpq(n - 2, 1))
        + fmpq((n - 1) * (n + 1), 1) * lf * (lf - nf) * (q - one) * (x - one) ** 2
    )
    num = -lf * (lf - nf) * (fmpq(2, 1) * (lf - nf) * q + fmpq(n * (n + 1), 1) * (one + k)) * q_poly
    den = fmpq(4 * n * (n + 1), 1) * al * fx * fx * b * b
    return num / den


# ---------------------------------------------------------------------------
# Check 1: GNC null constraints, cut transformation, and EW stationary cut
# ---------------------------------------------------------------------------


def _fast_zero(expr: sp.Expr) -> sp.Expr:
    val = sp.expand(expr)
    if val == 0:
        return val
    val = sp.cancel(val)
    if val == 0:
        return val
    return sp.simplify(val)


def _gnc_christoffel_and_ricci(
    g: sp.Matrix,
    coords: list[sp.Symbol],
    u: sp.Symbol,
    do_expand: bool = True,
) -> tuple[sp.Matrix, sp.Matrix, list, list]:
    dim = len(coords)
    g0 = g.subs(u, 0)
    g1 = sp.diff(g, u).subs(u, 0)
    # In GNC, g0 is block-diagonal: [[0, 1], [1, 0]] plus transverse q = g0[2:, 2:].
    q0 = g0[2:, 2:]
    if q0.is_diagonal():
        q0i = sp.diag(*[sp.Integer(1) / q0[i, i] for i in range(dim - 2)])
    else:
        q0i = q0.inv(method="ADJ")
    g0i = sp.zeros(dim, dim)
    g0i[0, 1] = g0i[1, 0] = sp.Integer(1)
    g0i[2:, 2:] = q0i
    prod = g0 * g0i - sp.eye(dim)
    for i in range(dim):
        for j in range(dim):
            require_eq(sp.cancel(prod[i, j]), 0, f"g0*g0i[{i},{j}]")
    g1i = -g0i * g1 * g0i
    half = sp.Rational(1, 2)
    gam0 = [[[sp.Integer(0)] * dim for _ in range(dim)] for _ in range(dim)]
    gam1 = [[[sp.Integer(0)] * dim for _ in range(dim)] for _ in range(dim)]
    for b in range(dim):
        for c in range(b, dim):
            t0 = [
                half
                * (
                    sp.diff(g[c, d], coords[b])
                    + sp.diff(g[b, d], coords[c])
                    - sp.diff(g[b, c], coords[d])
                ).subs(u, 0)
                for d in range(dim)
            ]
            t1 = [
                half
                * sp.diff(
                    sp.diff(g[c, d], coords[b])
                    + sp.diff(g[b, d], coords[c])
                    - sp.diff(g[b, c], coords[d]),
                    u,
                ).subs(u, 0)
                for d in range(dim)
            ]
            for a in range(dim):
                s0 = sum(g0i[a, d] * t0[d] for d in range(dim) if g0i[a, d] != 0)
                s1 = sum(
                    g0i[a, d] * t1[d] + g1i[a, d] * t0[d]
                    for d in range(dim)
                    if (g0i[a, d] != 0 or g1i[a, d] != 0)
                )
                gam0[a][b][c] = gam0[a][c][b] = sp.expand(s0) if do_expand else s0
                gam1[a][b][c] = gam1[a][c][b] = sp.expand(s1) if do_expand else s1
    return g0, g0i, gam0, gam1


def _ric0(b: int, c: int, coords: list[sp.Symbol], gam0: list, gam1: list) -> sp.Expr:
    dim = len(coords)
    val = sp.Integer(0)
    for a in range(dim):
        val += gam1[a][b][c] if a == 0 else sp.diff(gam0[a][b][c], coords[a])
        val -= gam1[a][b][a] if c == 0 else sp.diff(gam0[a][b][a], coords[c])
        for d in range(dim):
            val += gam0[a][a][d] * gam0[d][b][c] - gam0[a][c][d] * gam0[d][b][a]
    return val


def _intrinsic_ricci_scalar(q: sp.Matrix, xcoords: list[sp.Symbol]) -> sp.Expr:
    n = len(xcoords)
    qi = (
        sp.diag(*[sp.Integer(1) / q[i, i] for i in range(n)])
        if q.is_diagonal()
        else q.inv(method="ADJ")
    )
    half = sp.Rational(1, 2)
    gam = [[[sp.Integer(0)] * n for _ in range(n)] for _ in range(n)]
    for b in range(n):
        for c in range(b, n):
            for a in range(n):
                val = sum(
                    half
                    * qi[a, d]
                    * (
                        sp.diff(q[c, d], xcoords[b])
                        + sp.diff(q[b, d], xcoords[c])
                        - sp.diff(q[b, c], xcoords[d])
                    )
                    for d in range(n)
                    if qi[a, d] != 0
                )
                gam[a][b][c] = gam[a][c][b] = val
    r_scal = sp.Integer(0)
    for b in range(n):
        for c in range(n):
            if qi[b, c] == 0:
                continue
            rbc = sp.Integer(0)
            for a in range(n):
                rbc += sp.diff(gam[a][b][c], xcoords[a]) - sp.diff(gam[a][b][a], xcoords[c])
                for d in range(n):
                    rbc += gam[a][a][d] * gam[d][b][c] - gam[a][c][d] * gam[d][b][a]
            r_scal += qi[b, c] * rbc
    return r_scal


def _verify_gnc_cut_and_constraints(
    g: sp.Matrix,
    coords: list[sp.Symbol],
    gamma: sp.Matrix,
    w_expr: sp.Expr,
    s_cut: sp.Expr,
    label: str,
    point: dict[sp.Symbol, sp.Expr] | None = None,
    check_cut_at_w_eq_s: bool = False,
) -> None:
    u, s = coords[0], coords[1]
    xcoords = coords[2:]
    dim = len(coords)
    n = dim - 2
    half = sp.Rational(1, 2)
    g0, g0i, gam0, gam1 = _gnc_christoffel_and_ricci(g, coords, u, do_expand=(point is None))

    def zero_check(expr: sp.Expr, tag: str) -> None:
        if point is not None:
            val = _fast_zero(expr.subs(point))
        else:
            val = _fast_zero(expr)
        require_eq(val, 0, f"{label} {tag}")

    # k = d_s is affinely parameterized null geodesic at u = 0
    for a in range(dim):
        zero_check(gam0[a][1][1], f"geodesic[{a}]")

    # l_hat = -d_u, l_b = (0, -1, 0, ...), omega_i = -l_b nabla_i k^b = Gam^s_{i s}
    om = [gam0[1][2 + i][1] for i in range(n)]
    th_k = sum(gam0[2 + i][2 + i][1] for i in range(n))
    th_l = -sum(gam0[2 + i][2 + i][0] for i in range(n))

    # Raychaudhuri (shear-free, g_{ij}|_{u=0} = W^2 gamma_{ij})
    zero_check(
        _ric0(1, 1, coords, gam0, gam1) + sp.diff(th_k, s) + th_k**2 * sp.Rational(1, n),
        "Raychaudhuri",
    )
    # DNS
    for i in range(n):
        zero_check(
            sp.diff(om[i], s)
            + th_k * om[i]
            - sp.Rational(n - 1, n) * sp.diff(th_k, xcoords[i])
            - _ric0(2 + i, 1, coords, gam0, gam1),
            f"DNS[{i}]",
        )
    # Cross-focusing: G_{kl} = 1/2 q^{ij} R_{ij}
    q = w_expr**2 * gamma
    qi = (
        sp.diag(*[sp.Integer(1) / q[i, i] for i in range(n)])
        if q.is_diagonal()
        else q.inv(method="ADJ")
    )
    g_kl = half * sum(
        qi[i, j] * _ric0(2 + i, 2 + j, coords, gam0, gam1)
        for i in range(n)
        for j in range(n)
        if qi[i, j] != 0
    )
    r_q = _intrinsic_ricci_scalar(q, xcoords)
    om2 = sum(qi[i, j] * om[i] * om[j] for i in range(n) for j in range(n))
    # div_q om = q^{ij} d_i om_j - q^{ij} Gam_q^m_{ij} om_m (avoid sqrt(det q)!)
    det_q = q.det()
    div_om = sum(
        sp.diff(sum(qi[i, j] * om[j] for j in range(n)), xcoords[i])
        + half * (sp.diff(det_q, xcoords[i]) / det_q) * sum(qi[i, j] * om[j] for j in range(n))
        for i in range(n)
    )
    zero_check(
        sp.diff(th_l, s) - (-half * r_q - th_k * th_l + om2 + div_om + g_kl),
        "cross-focusing",
    )

    if check_cut_at_w_eq_s:
        ds = [sp.diff(s_cut, xcoords[i]) for i in range(n)]
        v_up = [sum(qi[i, j] * ds[j] for j in range(n)) for i in range(n)]
        v2 = sum(v_up[i] * ds[i] for i in range(n))
        lt = [sp.Integer(-1), half * v2] + v_up
        e_vecs = []
        for i in range(n):
            vec = [sp.Integer(0), ds[i]] + [sp.Integer(1 if j == i else 0) for j in range(n)]
            e_vecs.append(vec)
        th_lt = sp.Integer(0)
        for i in range(n):
            for j in range(n):
                if qi[i, j] == 0:
                    continue
                dot = sp.Integer(0)
                for a in range(dim):
                    na = sp.Integer(0)
                    for b in range(dim):
                        if e_vecs[i][b] == 0:
                            continue
                        na += e_vecs[i][b] * sp.diff(lt[a], coords[b])
                        for c in range(dim):
                            if lt[c] != 0 and gam0[a][b][c] != 0:
                                na += e_vecs[i][b] * lt[c] * gam0[a][b][c]
                    for d in range(dim):
                        if e_vecs[j][d] != 0 and g0[a, d] != 0:
                            dot += g0[a, d] * na * e_vecs[j][d]
                th_lt += qi[i, j] * dot
        gi = (
            sp.diag(*[sp.Integer(1) / gamma[i, i] for i in range(n)])
            if gamma.is_diagonal()
            else gamma.inv(method="ADJ")
        )
        det_g = gamma.det()
        lap_g_s = sum(
            sp.diff(sum(gi[i, j] * ds[j] for j in range(n)), xcoords[i])
            + half * (sp.diff(det_g, xcoords[i]) / det_g) * sum(gi[i, j] * ds[j] for j in range(n))
            for i in range(n)
        )
        ds2_g = sum(gi[i, j] * ds[i] * ds[j] for i in range(n) for j in range(n))
        om_dot_s = sum(gi[i, j] * om[i] * ds[j] for i in range(n) for j in range(n)) / s**2
        formula = (
            th_l
            + lap_g_s / s**2
            + 2 * om_dot_s
            + sp.Rational(n - 4, 2) * ds2_g / s**3
        )
        zero_check(th_lt - formula, "cut_theta_lt")
        lt_down = [sum(g0[b, c] * lt[c] for c in range(dim)) for b in range(dim)]
        for i in range(n):
            tom = -sum(
                lt_down[b] * sum(e_vecs[i][c] * gam0[b][c][1] for c in range(dim))
                for b in range(dim)
                if lt_down[b] != 0
            )
            zero_check(tom - (om[i] - ds[i] / s), f"cut_omega[{i}]")
        # Also verify lt is null and orthogonal to e_i with g(lt, k) = -1
        zero_check(sum(lt_down[a] * lt[a] for a in range(dim)), "lt_null")
        zero_check(lt_down[1] + 1, "lt_dot_k")
        for i in range(n):
            zero_check(sum(lt_down[a] * e_vecs[i][a] for a in range(dim)), f"lt_orth[{i}]")


def check_1_gnc() -> None:
    u, s, x, y, z = sp.symbols("u s x y z", real=True)
    # 1a. D=4 fully symbolic diagonal gamma, general W(s, x, y), nonzero twist, u^2 terms
    e1, g1f, w1 = sp.Function("e1")(x, y), sp.Function("g1f")(x, y), sp.Function("w1")(s, x, y)
    bx, by = sp.Function("bx")(s, x, y), sp.Function("by")(s, x, y)
    bx2, af = sp.Function("bx2")(s, x, y), sp.Function("af")(s, x, y)
    q1xx, q1xy, q1yy = (
        sp.Function("q1xx")(s, x, y),
        sp.Function("q1xy")(s, x, y),
        sp.Function("q1yy")(s, x, y),
    )
    q2xx, q2yy = sp.Function("q2xx")(s, x, y), sp.Function("q2yy")(s, x, y)
    gam4 = sp.Matrix([[sp.exp(e1), 0], [0, sp.exp(g1f)]])
    w4 = sp.exp(w1)
    met4 = sp.Matrix([
        [0, 1, 0, 0],
        [1, u**2 * af, u * bx + u**2 * bx2, u * by],
        [0, u * bx + u**2 * bx2, w4**2 * gam4[0, 0] + u * q1xx + u**2 * q2xx, u * q1xy],
        [0, u * by, u * q1xy, w4**2 * gam4[1, 1] + u * q1yy + u**2 * q2yy],
    ])
    _verify_gnc_cut_and_constraints(met4, [u, s, x, y], gam4, w4, sp.Integer(0), "D4-sym")
    # Also verify W = s cut formula symbolically in D=4
    s_fn = sp.Function("S")(x, y)
    met4_s = met4.subs(w1, sp.log(s))
    _verify_gnc_cut_and_constraints(
        met4_s, [u, s, x, y], gam4, s, s_fn, "D4-sym-cut", check_cut_at_w_eq_s=True
    )

    # 1b. D=4 non-diagonal polynomial gamma (testing off-diagonal metric terms)
    gam_nd = sp.Matrix([
        [2 + x + y**2, sp.Rational(1, 2) + x * y - x**2],
        [sp.Rational(1, 2) + x * y - x**2, 3 - y + 2 * x**2],
    ])
    bx_p = 1 + 2 * s * x - y**2
    by_p = -3 + s**2 * y + x * y
    met4_nd = sp.Matrix([
        [0, 1, 0, 0],
        [1, u**2 * (s + x), u * bx_p + u**2 * y, u * by_p],
        [0, u * bx_p + u**2 * y, s**2 * gam_nd[0, 0] + u * (s + x * y) + u**2 * x, s**2 * gam_nd[0, 1] + u * (2 * s - y)],
        [0, u * by_p, s**2 * gam_nd[1, 0] + u * (2 * s - y), s**2 * gam_nd[1, 1] + u * (s**2 + x) + u**2 * y],
    ])
    s_nd = sp.Rational(1, 2) + sp.Rational(1, 3) * x - sp.Rational(1, 5) * y + x * y + x**2 - 2 * y**2
    pt4 = {s: sp.Rational(3, 5), x: sp.Rational(1, 4), y: sp.Rational(-1, 3)}
    _verify_gnc_cut_and_constraints(
        met4_nd, [u, s, x, y], gam_nd, s, s_nd, "D4-nondiag", point=pt4, check_cut_at_w_eq_s=True
    )

    # 1c. D=5 (n=3) GNC: both general W(s,x,y,z) (conformal div & R) and W = s cut ((n-4)/2 = -1/2)
    gam5 = sp.diag(2 + x + y * z, 3 + y**2 - x, 4 + z + x * y)
    w5 = 1 + s * (2 + x - y**2 + x * z)
    b5 = [1 + s * x - y * z, 2 - s**2 * y + x, -1 + s * z + x * y]
    g5 = sp.Matrix([
        [0, 1, 0, 0, 0],
        [1, u**2 * (s + z), u * b5[0], u * b5[1], u * b5[2]],
        [0, u * b5[0], w5**2 * gam5[0, 0] + u * (s + x), u * (s * y), u * z],
        [0, u * b5[1], u * (s * y), w5**2 * gam5[1, 1] + u * (s**2 - z), u * x],
        [0, u * b5[2], u * z, u * x, w5**2 * gam5[2, 2] + u * (2 * s + y)],
    ])
    pt5 = {s: sp.Rational(2, 3), x: sp.Rational(1, 5), y: sp.Rational(-1, 4), z: sp.Rational(1, 3)}
    _verify_gnc_cut_and_constraints(g5, [u, s, x, y, z], gam5, w5, sp.Integer(0), "D5-conf", point=pt5)
    g5_s = sp.Matrix([
        [0, 1, 0, 0, 0],
        [1, u**2 * (s + z), u * b5[0], u * b5[1], u * b5[2]],
        [0, u * b5[0], s**2 * gam5[0, 0] + u * (s + x), u * (s * y), u * z],
        [0, u * b5[1], u * (s * y), s**2 * gam5[1, 1] + u * (s**2 - z), u * x],
        [0, u * b5[2], u * z, u * x, s**2 * gam5[2, 2] + u * (2 * s + y)],
    ])
    s5 = sp.Rational(1, 2) + x - 2 * y + z + x * y - y * z + 3 * x**2 - z**2
    _verify_gnc_cut_and_constraints(
        g5_s, [u, s, x, y, z], gam5, s, s5, "D5-cut", point=pt5, check_cut_at_w_eq_s=True
    )

    # 1d. EW stationary-sheet cut formula on N_{+l}(Y_MA): l = d_v, k = -d_u, W = 1
    v = sp.Symbol("v", real=True)
    bxv, byv = sp.Function("bxv")(x, y), sp.Function("byv")(x, y)
    q1a, q1b = sp.Function("q1a")(v, x, y), sp.Function("q1b")(v, x, y)
    ee, gg = sp.exp(e1), sp.exp(g1f)
    gm = sp.Matrix([
        [0, 1, 0, 0],
        [1, 0, u * bxv, u * byv],
        [0, u * bxv, ee + u * q1a, 0],
        [0, u * byv, 0, gg + u * q1b],
    ])
    g0, _, gam0, _ = _gnc_christoffel_and_ricci(gm, [u, v, x, y], u)
    # BNR twist omega_i = -l_b nabla_i k^b = +k_b nabla_i l^b = -Gam^v_{i v}
    omx, omy = -gam0[1][2][1], -gam0[1][3][1]
    require_eq(sp.simplify(omx - bxv * sp.Rational(1, 2)), 0, "EW omx")
    th_k = -(gam0[2][2][0] + gam0[3][3][0])
    vf = sp.Function("V")(x, y)
    vx, vy = sp.diff(vf, x), sp.diff(vf, y)
    kt = [sp.Integer(-1), sp.Rational(1, 2) * (vx**2 / ee + vy**2 / gg), vx / ee, vy / gg]
    cs = [u, v, x, y]
    ev = {2: [0, vx, 1, 0], 3: [0, vy, 0, 1]}
    th_kt = sp.Integer(0)
    for idx, qii in ((2, ee), (3, gg)):
        dot = sp.Integer(0)
        for a in range(4):
            na = sum(
                ev[idx][b]
                * (sp.diff(kt[a], cs[b]) + sum(kt[c] * gam0[a][b][c] for c in range(4)))
                for b in range(4)
                if ev[idx][b] != 0
            )
            dot += sum(g0[a, d] * na * ev[idx][d] for d in range(4) if ev[idx][d] != 0)
        th_kt += dot / qii
    sq = sp.exp((e1 + g1f) * sp.Rational(1, 2))
    lap_v = (sp.diff(sq * vx / ee, x) + sp.diff(sq * vy / gg, y)) / sq
    ew_expected = th_k + lap_v - 2 * (omx * vx / ee + omy * vy / gg)
    require_eq(sp.simplify(th_kt - ew_expected), 0, "EW cut theta_kt")
    print("[PASS] Check 1: GNC null constraints, cut PDE (D=4 sym/nondiag, D=5), and EW cut")


# ---------------------------------------------------------------------------
# Check 2: Symbolic-n gauge equivalence, lightcone invariance, BNR discrepancy
# ---------------------------------------------------------------------------


def check_2_gauge_and_lightcone() -> None:
    # 2a. Symbolic-n equivalence of cut PDE and corrected BNR constant-nu gauge
    n, t, a, wn, da2, lapa, r0, p, psi2, divpsi, psida, lam_c = sp.symbols(
        "n t a wn da2 lapa R0 P psi2 divpsi psida Lam"
    )
    w = 1 - t * a  # wn represents w^n, with d_t(wn) = -n*a*wn/w, d_a(wn) = -n*t*wn/w
    half = sp.Rational(1, 2)

    def dt(expr: sp.Expr) -> sp.Expr:
        return sp.diff(expr, t) + sp.diff(expr, wn) * (-n * a * wn / w)

    # DNS check in BNR gauge (k = -d_t, th_k = n*a/w, d_i th_k = n*da_i/w^2)
    c_psi = 1 / wn
    c_da = 1 / (a * w)
    require_eq(sp.cancel(-dt(c_psi) + (n * a / w) * c_psi), 0, "BNR DNS psi")
    require_eq(sp.cancel(-dt(c_da) + (n * a / w) * c_da - (n - 1) / w**2), 0, "BNR DNS da")

    # Conformal scalar curvature and divergence of q = w^2 gamma on n-manifold
    lap_lw = -t * lapa / w - t**2 * da2 / w**2
    dlw2 = t**2 * da2 / w**2
    r_q = (r0 - 2 * (n - 1) * lap_lw - (n - 1) * (n - 2) * dlw2) / w**2
    om2 = (c_psi**2 * psi2 + 2 * c_psi * c_da * psida + c_da**2 * da2) / w**2
    # div_q om = w^{-n} div_gamma(w^{n-2} om)
    f_da = wn / (a * w**3)
    df_da = sp.diff(f_da, a) + sp.diff(f_da, wn) * (-n * t * wn / w)
    div_om = (divpsi / w**2 + 2 * t * psida / w**3 + f_da * lapa + df_da * da2) / wn
    rhs = -half * r_q + om2 + div_om + lam_c

    cut_t = (
        p / n
        + (1 - wn / w) / (2 * (n - 1)) * r0
        + (1 - 1 / (wn * w)) / (n + 1) * psi2
        + (1 - 1 / w) * divpsi
        - (1 - wn * w) / (n + 1) * lam_c
        + (wn / w**2) * (-t * lapa)
        + 2 / w**2 * (-t * psida)
        + (n - 4) * half * (wn / w**3) * (t**2 * da2)
    )
    require_eq(sp.cancel(cut_t.subs({t: 0, wn: 1}) - p / n), 0, "cut_t(0) = P/n")
    require_eq(sp.cancel(dt(cut_t) + a * wn * rhs), 0, "symbolic-n gauge equivalence")

    # 2b. Symbolic-n exact lightcone-cut identity F_lc[1/r] = 0
    r, rq, k, dr2, lapr = sp.symbols("r rq k dr2 lapr")  # rq = r^{n-1}
    fr = 1 - (1 + k) / rq + k * r**2
    lam_ads = -n * (n + 1) * k * half
    p_lc_over_n = -n * fr / (2 * r**2) + lapr / r**3 + (n - 4) * dr2 / (2 * r**4)
    r_g = (n * (n - 1) - 2 * (n - 1) * lapr / r + (n - 1) * (4 - n) * dr2 / r**2) / r**2
    lap_g_s = -lapr / r**4 - (n - 4) * dr2 / r**5
    ds_g2 = dr2 / r**6
    f_lc = (
        p_lc_over_n
        + (1 - 1 / rq) / (2 * (n - 1)) * r_g
        - (1 - 1 / (r**2 * rq)) / (n + 1) * lam_ads
        + (r / rq) * lap_g_s
        + (n - 4) * half * (r**2 / rq) * ds_g2
    )
    require_eq(sp.cancel(f_lc), 0, "symbolic-n F_lc[1/r] = 0")

    # 2c. Printed D=4 BNR Eqs. (37)-(39) vs exact F[S]
    s = sp.Symbol("S", positive=True)
    laps, ds2, psids = sp.symbols("lapS dS2 psidS", real=True)
    xi = 1 / s
    # Gauge nu_0 = -1: th_k[sigma] = 2*(1 - S), L = log(th_k[sigma])
    dl2 = ds2 / (1 - s) ** 2
    lap_l = -laps / (1 - s) - ds2 / (1 - s) ** 2
    psidl = -psids / (1 - s)
    omdl = psidl + dl2
    p_lam = sp.Rational(2, 3) * lam_c
    p_rho = -r0
    p_phi1 = -2 * (lap_l - dl2)
    p_e23 = -2 * (4 * dl2 + divpsi - 2 * omdl)
    p_e4 = -4 * psidl
    p_e5 = -sp.Rational(2, 3) * psi2
    pq = (
        (p - p_lam - p_rho - p_e23 - p_e4 - p_e5) * xi**3
        + p_lam
        + p_rho * xi**2
        + p_phi1 * xi**3 * sp.log(xi)
        + p_e23 * xi**4
        + p_e4 * xi**5
        + p_e5 * xi**6
    )
    # Verify Eq. (38) solves -1/2 xi^4 d_xi(q/xi^3) = f(xi) of Eq. (37)
    x_v = sp.Symbol("xv", positive=True)
    l2_v, ll_v, o2_v, dom_v, odl_v = sp.symbols("l2v llv o2v domv odlv", real=True)
    psi2_v = o2_v - 2 * odl_v + l2_v
    divpsi_v = dom_v - ll_v
    psidl_v = odl_v - l2_v
    pf37 = (
        -half * x_v**2 * r0
        + lam_c
        + (x_v**6 - 4 * x_v**5 + 4 * x_v**4 - x_v**3) * l2_v
        - 2 * (x_v**6 - 2 * x_v**5 + x_v**4) * odl_v
        + (x_v**3 - x_v**4) * ll_v
        + x_v**4 * dom_v
        + x_v**6 * o2_v
    )
    e23_v = -2 * (4 * l2_v + divpsi_v - 2 * odl_v)
    e4_v = -4 * psidl_v
    e5_v = -sp.Rational(2, 3) * psi2_v
    phi1_v = -2 * (ll_v - l2_v)
    pq38 = (
        (p - p_lam - p_rho - e23_v - e4_v - e5_v) * x_v**3
        + p_lam
        + p_rho * x_v**2
        + phi1_v * x_v**3 * sp.log(x_v)
        + e23_v * x_v**4
        + e4_v * x_v**5
        + e5_v * x_v**6
    )
    require_eq(sp.simplify(-half * x_v**4 * sp.diff(pq38 / x_v**3, x_v) - pf37), 0, "BNR Eq 37-38")

    f_pr = pq / (2 * xi**3)
    f_ex = (
        p * half
        + (1 - s) * half * r0
        + (1 - s**(-3)) * sp.Rational(1, 3) * psi2
        + (1 - 1 / s) * divpsi
        - (1 - s**3) * sp.Rational(1, 3) * lam_c
        + laps
        + 2 * s**(-2) * psids
        - ds2 / s
    )
    expected_diff = (-sp.log(s) / (1 - s) - 1) * laps + (
        (s**2 - 2 * s * sp.log(s) - 1) / (s * (1 - s) ** 2)
    ) * ds2
    require_eq(sp.simplify((f_pr - f_ex) - expected_diff), 0, "F_pr - F_ex")

    # Verify expected_diff equals int_0^1 a * Delta_gamma log(1 - t*a) dt (a = 1 - S)
    # via differentiating the antiderivative at S_t = 1 - t*a with respect to t
    ap, tp = sp.symbols("ap tp", positive=True)
    st = 1 - tp * ap
    anti = (-sp.log(st) / (1 - st) - 1) * (-tp * lapa) + (
        (st**2 - 2 * st * sp.log(st) - 1) / (st * (1 - st) ** 2)
    ) * (tp**2 * da2)
    omitted_integrand = ap * (-tp * lapa / st - tp**2 * da2 / st**2)
    require_eq(sp.simplify(sp.diff(anti, tp) - omitted_integrand), 0, "omitted conformal R int")
    require_eq(sp.limit(-sp.log(s) / (1 - s) - 1, s, 1), 0, "F_pr coeff1 limit S->1")
    require_eq(
        sp.limit((s**2 - 2 * s * sp.log(s) - 1) / (s * (1 - s) ** 2), s, 1),
        0,
        "F_pr coeff2 limit S->1",
    )

    # 2d. Concrete D=4 lightcone cut r(z) = 2 + z^2/4 on u = u_0 (kappa = 0)
    zv = sp.Symbol("z", real=True)
    rz = 2 + zv**2 * sp.Rational(1, 4)
    lap0_r = sp.diff((1 - zv**2) * sp.diff(rz, zv), zv)
    dr0_2 = (1 - zv**2) * sp.diff(rz, zv) ** 2
    mrtl = sp.cancel(1 - 1 / rz - lap0_r / rz + dr0_2 / rz**2)
    require_eq(
        sp.cancel(mrtl - (3 * zv**4 + 62 * zv**2 + 16) / (zv**2 + 8) ** 2),
        0,
        "lightcone test -r*theta_l",
    )
    sz = 1 / rz
    laps_0 = (sp.diff((1 - zv**2) * sp.diff(sz, zv), zv) / rz**2).subs(zv, 0)
    ds2_0 = ((1 - zv**2) * sp.diff(sz, zv) ** 2 / rz**2).subs(zv, 0)
    fpr_0 = sp.simplify(expected_diff.subs({s: half, laps: laps_0, ds2: ds2_0}))
    require_eq(sp.simplify(fpr_0 - (1 - 2 * sp.log(2)) * sp.Rational(1, 32)), 0, "F_pr(0)")
    p_0 = (2 / rz * (-mrtl / rz)).subs(zv, 0)
    require_eq(p_0, sp.Rational(-1, 8), "P(0)")
    q_0 = sp.simplify(2 * sp.Integer(2) ** 3 * fpr_0 / p_0)
    require_eq(sp.simplify(q_0 - (8 * sp.log(2) - 4)), 0, "q(2) at z=0")
    print("[PASS] Check 2: Symbolic-n gauge equivalence, lightcone invariance, and BNR Eq. (38)-(39) discrepancy")


# ---------------------------------------------------------------------------
# Check 3: Kruskal-Szekeres metric, Einstein equation, and Christoffel symbols
# ---------------------------------------------------------------------------


def check_3_kruskal() -> None:
    # 3a. Symbolic-n vacuum Einstein equation for Schwarzschild-Tangherlini-(A)dS
    # For ds^2 = -f dt^2 + dr^2/f + r^2 g_{S^n}:
    #   R_t^t = R_r^r = -f''/2 - n f'/(2r),  R_i^j = [(n-1)(1-f)/r^2 - f'/r] delta_i^j.
    n, r, rq, mu, k = sp.symbols("n r rq mu k")
    f = 1 - mu / rq + k * r**2
    fp = (n - 1) * mu / (r * rq) + 2 * k * r
    fpp = -n * (n - 1) * mu / (r**2 * rq) + 2 * k
    lam_c = -n * (n + 1) * k * sp.Rational(1, 2)
    target = 2 * lam_c / n  # 2*Lambda/(D-2) = -(n+1)*k
    require_eq(sp.cancel(-fpp * sp.Rational(1, 2) - n * fp / (2 * r) - target), 0, "R_t^t")
    require_eq(sp.cancel((n - 1) * (1 - f) / r**2 - fp / r - target), 0, "R_i^i")

    # 3b. Kruskal Christoffel symbols in D=4 and D=5
    u_c, v_c, t1, t2, t3, kh, phip = sp.symbols("U V t1 t2 t3 kh phip", real=True)
    rf = sp.Function("r")(u_c, v_c)
    ff = sp.Function("F")(rf)
    half = sp.Rational(1, 2)
    for dim, ang_coords, ang_diag in (
        (4, [t1, t2], [sp.Integer(1), sp.sin(t1) ** 2]),
        (5, [t1, t2, t3], [sp.Integer(1), sp.sin(t1) ** 2, sp.sin(t1) ** 2 * sp.sin(t2) ** 2]),
    ):
        coords = [u_c, v_c] + ang_coords
        g = sp.zeros(dim, dim)
        g[0, 1] = g[1, 0] = -ff * half
        for i, d_i in enumerate(ang_diag):
            g[2 + i, 2 + i] = rf**2 * d_i
        gi = g.inv()
        for b in range(dim):
            for c in range(b, dim):
                gu = sp.simplify(
                    sum(
                        half
                        * gi[0, d]
                        * (
                            sp.diff(g[c, d], coords[b])
                            + sp.diff(g[b, d], coords[c])
                            - sp.diff(g[b, c], coords[d])
                        )
                        for d in range(dim)
                    )
                )
                if b == 0 and c == 0:
                    exp = sp.diff(ff, u_c) / ff
                elif b == c and b >= 2:
                    exp = 2 * rf * sp.diff(rf, v_c) / ff * ang_diag[b - 2]
                else:
                    exp = sp.Integer(0)
                require_eq(sp.simplify(gu - exp), 0, f"Kruskal D={dim} Gam^U_{b}{c}")
        # Check -q^{ij} Gam^U_{ij} = n * kh * U / r when d_V r = U/Phi', F = -2/(kh*Phi')
        nn = dim - 2
        tr = -nn * (2 * rf * (u_c / phip) / (-2 / (kh * phip))) / rf**2
        require_eq(sp.simplify(tr - nn * kh * u_c / rf), 0, f"Kruskal D={dim} trace")

    # 3c. Verify -F dU dV = -f dt^2 + dr^2/f for U = -e^{-kh(t-r_*)}, V = e^{kh(t+r_*)}
    tt, rs, dt, dr, fs = sp.symbols("t rs dt dr fs", real=True)
    phi = -sp.exp(2 * kh * rs)
    phi_p = 2 * kh * phi / fs
    f_kr = -2 / (kh * phi_p)
    du = kh * sp.exp(-kh * (tt - rs)) * (dt - dr / fs)
    dv = kh * sp.exp(kh * (tt + rs)) * (dt + dr / fs)
    require_eq(sp.simplify(-f_kr * du * dv - (-fs * dt**2 + dr**2 / fs)), 0, "Kruskal metric")
    print("[PASS] Check 3: Schwarzschild-Tangherlini-(A)dS Einstein eq. and Kruskal identities")


# ---------------------------------------------------------------------------
# Check 4: Symbolic-n O(eps^2) derivation and lightcone-cut branch asymmetry
# ---------------------------------------------------------------------------


def check_4_symbolic_a2() -> None:
    kf, n, x, q, k, lam = sp.field("n, x, q, k, lam", sp.QQ)
    z, o = kf.zero, kf.one
    half = o / 2

    def add(a: tuple, b: tuple) -> tuple:
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])

    def sub(a: tuple, b: tuple) -> tuple:
        return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3])

    def sc(c: object, a: tuple) -> tuple:
        return (c * a[0], c * a[1], c * a[2], c * a[3])

    def mul(a: tuple, b: tuple) -> tuple:
        return (
            a[0] * b[0],
            a[0] * b[1] + a[1] * b[0],
            a[0] * b[2] + a[1] * b[1] + a[2] * b[0],
            a[0] * b[3] + a[3] * b[0],
        )

    def pw(a: tuple, p: object, a0p: object) -> tuple:
        a0, a1, a2, a3 = a
        r1 = a1 / a0
        return (
            a0p,
            p * a0p * r1,
            a0p * (p * a2 / a0 + p * (p - o) * half * r1 * r1),
            a0p * p * a3 / a0,
        )

    def avg(a: tuple) -> object:
        return a[2] + a[3] * lam

    mu = o + k
    lam_c = -n * (n + o) * k / 2
    f0 = o - mu / q + k * x**2
    f1 = (n - o) * mu / (x * q) + 2 * k * x
    f2 = -n * (n - o) * mu / (x**2 * q) + 2 * k
    al = n * ((n - o) + (n + o) * k) / 2
    b = al + lam

    # Direct 2-jet of t = 0 graph r = x * (1 + eps * Y)
    r = (x, x, z, z)
    u = (o, f1 * x / f0, f2 * x**2 / (2 * f0), z)
    t1_dy2 = -half * ((n - 2) / (x * f0) - f1 / f0**2)
    t1 = mul(pw(u, half, o), add(sc(n, pw(r, -o, o / x)), (z, z, z, t1_dy2)))
    t2 = mul((z, x * lam / f0, z, z), mul(pw(r, -2 * o, o / x**2), pw(u, -half, o)))
    ht = add(t1, t2)
    p_j = sc(-f0 / 2, mul(ht, ht))
    j_j = mul(pw(r, n, x * q), (o, z, z, o / (2 * f0)))
    inner_r = (
        n * (n - o),
        2 * (n - o) * lam,
        -2 * (n - o) * lam,
        -(n - o) / f0 + 2 * (n - o) - (n - o) * (n - 2),
    )
    rg = mul(pw(r, -2 * o, o / x**2), inner_r)

    h1 = ht[1] / ht[0]
    h1_form = (2 * (lam - n) * q + n * (n + o) * mu) / (2 * n * q * f0)
    require_eq(h1 - h1_form, z, "h1 formula")

    # Background F_0 = 0 and O(eps) solution
    s0 = o / x
    f_bg = p_j[0] / n + (o - o / q) / (2 * (n - o)) * rg[0] - (o - o / (x**2 * q)) / (n + o) * lam_c
    require_eq(f_bg, z, "F_0 = 0")

    f1_0 = p_j[1] / n + (o - o / q) / (2 * (n - o)) * rg[1] + (o - x) * h1 * lam / x**2
    f1_c = -half * (x / q) * rg[0] + (o / (x * q)) * lam_c - (x / q) * lam / x**2
    require_eq(f1_c + b / (x * q), z, "linearized eigenvalue")
    c1 = -f1_0 / f1_c
    w1 = -lam * q * (x - o) * h1 / b
    require_eq(c1 - (w1 - o) / x, z, "c1 = (w1 - 1)/x")

    # Direct 2-jet A_2
    s_j = (s0, c1, z, z)
    one = (o, z, z, z)
    body = add(
        sc(o / n, p_j),
        sub(
            mul(sc(o / (2 * (n - o)), sub(one, pw(s_j, n - o, o / q))), rg),
            sc(lam_c / (n + o), sub(one, pw(s_j, n + o, o / (x**2 * q)))),
        ),
    )
    t_j = mul(body, j_j)
    grad2 = j_j[0] * (
        (o - x**2 * q) / (n + o) * h1**2 + x**2 * (-h1 * c1) - (n / 2) * (x**2 / q) * c1**2
    ) / x**2
    coeff_s2 = j_j[0] * (-half * (x / q) * rg[0] + (o / (x * q)) * lam_c)
    require_eq(coeff_s2 + al, z, "coeff_S2 = -alpha")
    i_s2 = -(avg(t_j) + grad2 * lam) / coeff_s2
    a_no2 = mul(pw(s_j, n, o / (x * q)), j_j)
    a2_direct = n * (o / q) * j_j[0] * i_s2 + avg(a_no2)

    # Step-by-step comparison with proof.md intermediate formulas
    fj = (f0, f1 * x, f2 * x**2 / 2, z)
    g_lc = sub(
        sub(sc(n / 2, fj), mul((z, -x * lam, z, z), pw(r, -o, o / x))),
        (z, z, z, (n - 4) / 2),
    )
    p_lc = sc(-n, mul(g_lc, pw(r, -2 * o, o / x**2)))
    dp_n = sc(o / n, sub(p_j, p_lc))
    require_eq(dp_n[0], z, "(P - P_lc)_0")
    require_eq(dp_n[1], z, "(P - P_lc)_1")
    require_eq(dp_n[2] + lam**2 / (2 * n * x**2 * f0), z, "(P - P_lc)_2 Y^2")
    require_eq(dp_n[3] - (o / x**2 - f1 / (2 * x * f0)), z, "(P - P_lc)_2 |dY|^2")

    i_ref = x * q * avg(dp_n) - (q - o) * lam / (2 * x * f0)
    require_eq(i_ref - (-lam * q * h1 / (2 * x) - al * lam / (2 * n * x * f0)), z, "I_ref")
    a2_ref = n * x * i_ref / al + lam / (2 * f0)
    require_eq(a2_ref + n * lam * q * h1 / (2 * al), z, "A2_ref")

    a2_4line = (n / al) * (
        -half * lam * q * h1
        - lam * q * (x**2 * q - o) / (n + o) * h1**2
        - lam * x * q * h1 * (w1 - o)
        + b * w1
        + half * (n * (n - o) - al - n * lam) * w1**2
    )
    require_eq(a2_4line - a2_direct, z, "A2_4line == A2_direct")

    m_k = (
        2 * b**2 * (q * x**2 - o)
        - (n + o) * b * lam * q * (x**2 - o)
        + (n - o) * (n + o) * lam * (lam - n) * q * (x - o) ** 2
    )
    k_coef = m_k / (2 * (n + o) * b**2)
    require_eq(
        a2_4line - (n / al) * lam * q * h1 * (half - k_coef * h1),
        z,
        "A2 K_coef form",
    )
    require_eq(2 * n * q * f0 * h1 - (2 * (lam - n) * (q - o) + 2 * b), z, "2nqf0 h1")
    require_eq(
        n * (n + o) * q * f0
        - (2 * b * (q * x**2 - o) - 2 * (lam - n) * (q * x**2 - o) - n * (n + o) * q * (x**2 - o)),
        z,
        "n(n+1)qf0 identity",
    )
    q_poly = (
        b**2 * (2 * q * x**2 - (n + o) * x**2 + (n - o))
        - (n + o) * b * lam * (x - o) * (q * x + q - n * x + n - 2)
        + (n - o) * (n + o) * lam * (lam - n) * (q - o) * (x - o) ** 2
    )
    require_eq(
        m_k * (2 * (lam - n) * (q - o) + 2 * b)
        - 2 * b**2 * n * (n + o) * q * f0
        - 2 * q * (lam - n) * q_poly,
        z,
        "Q factorization",
    )
    a2_q = -lam * (lam - n) * (2 * (lam - n) * q + n * (n + o) * mu) * q_poly / (
        4 * n * (n + o) * al * f0**2 * b**2
    )
    require_eq(a2_direct - a2_q, z, "A2_direct == A2_Q")

    # Vanishing at l = 0 (lam = 0) and l = 1 (lam = n)
    a2_expr = a2_q.as_expr()
    ns, lams = sp.Symbol("n"), sp.Symbol("lam")
    require_eq(sp.cancel(a2_expr.subs(lams, 0)), 0, "A_{2,0} = 0")
    require_eq(sp.cancel(a2_expr.subs(lams, ns)), 0, "A_{2,1} = 0")

    # General-n lightcone cut u = u_0: N_{-k} (psi = 0) and N_{+l} (h1_lc = 2*h1)
    j_lc = pw(r, n, x * q)
    rg_lc = mul(
        pw(r, -2 * o, o / x**2),
        (n * (n - o), 2 * (n - o) * lam, -2 * (n - o) * lam, 2 * (n - o) - (n - o) * (n - 2)),
    )
    h1_lc = g_lc[1] / g_lc[0] - 2 * o
    require_eq(h1_lc - 2 * h1, z, "h1_lc == 2*h1")
    for label, hh, expected in (("N_{-k}", z, z), ("N_{+l}", h1_lc, 4 * a2_q)):
        f10 = p_lc[1] / n + (o - o / q) / (2 * (n - o)) * rg_lc[1] + (o - x) * hh * lam / x**2
        cc = -f10 / f1_c
        sj = (s0, cc, z, z)
        bd = add(
            sc(o / n, p_lc),
            sub(
                mul(sc(o / (2 * (n - o)), sub(one, pw(sj, n - o, o / q))), rg_lc),
                sc(lam_c / (n + o), sub(one, pw(sj, n + o, o / (x**2 * q)))),
            ),
        )
        tj = mul(bd, j_lc)
        gg = j_lc[0] * (
            (o - x**2 * q) / (n + o) * hh**2 + x**2 * (-hh * cc) - (n / 2) * (x**2 / q) * cc**2
        ) / x**2
        a2_br = n * x * (avg(tj) + gg * lam) / al + avg(mul(pw(sj, n, o / (x * q)), j_lc))
        require_eq(a2_br - expected, z, f"lightcone {label}")
    print("[PASS] Check 4: Symbolic-n O(eps^2) derivation and lightcone-cut branch asymmetry")


# ---------------------------------------------------------------------------
# Check 5: Binomial sum-of-squares positivity of Q and exact rational table
# ---------------------------------------------------------------------------


def check_5_sos_and_table() -> None:
    n, r, al, lam, x, k = sp.symbols("n r al lam x k")
    half = sp.Rational(1, 2)
    b = al + lam
    # Ratios of [d^r] (A_v, M_v, C_v) to (n+1) * binom(n-1, r) for 1 <= r <= n-1
    a_r = 2 * n / ((r + 1) * (r + 2))
    m_r = (2 * n - 1 - r) / (r + 1)
    c_r = n - 1
    p_r_from_q = sp.cancel((r + 1) * (r + 2) * (b**2 * a_r - b * lam * m_r + lam * (lam - n) * c_r))
    p_r_sos = (
        half * n * (2 * al - r * lam) ** 2
        + (r + 1) * (r + 2) * (al - half * n * (n - 1)) * lam
        + half * n * (r + 2) * lam * (r * lam - (r + 1) * (n - 1))
    )
    require_eq(sp.expand(p_r_from_q - p_r_sos), 0, "P_r SOS identity")
    require_eq(
        sp.expand(
            (r * lam - (r + 1) * (n - 1))
            - (r * (lam - 2 * (n + 1)) + (r - 1) * (n - 1) + 4 * r)
        ),
        0,
        "r*lam - (r+1)(n-1) identity",
    )

    # Full polynomial expansion of Q for n = 2..20
    for nv in range(2, 21):
        qv = x ** (nv - 1)
        q_lhs = (
            b**2 * (2 * qv * x**2 - (nv + 1) * x**2 + (nv - 1))
            - (nv + 1) * b * lam * (x - 1) * (qv * x + qv - nv * x + nv - 2)
            + (nv - 1) * (nv + 1) * lam * (lam - nv) * (qv - 1) * (x - 1) ** 2
        )
        q_rhs = (nv**2 - 1) * al * (al + lam)
        for rv in range(1, nv):
            q_rhs += (
                (nv + 1)
                * sp.binomial(nv - 1, rv)
                * sp.Rational(1, (rv + 1) * (rv + 2))
                * p_r_sos.subs({n: nv, r: rv})
                * (x - 1) ** rv
            )
        require_eq(sp.expand(q_lhs - (x - 1) ** 2 * q_rhs), 0, f"Q SOS n={nv}")

    # Compact D=4 formula
    al4 = 1 + 3 * k
    b4 = al4 + lam
    f4 = 1 - (1 + k) / x + k * x**2
    q4 = (
        b4**2 * (2 * x**3 - 3 * x**2 + 1)
        - 3 * b4 * lam * (x - 1) * (x**2 - x)
        + 3 * lam * (lam - 2) * (x - 1) ** 3
    )
    a2_gen4 = -lam * (lam - 2) * (2 * (lam - 2) * x + 6 * (1 + k)) * q4 / (24 * al4 * f4**2 * b4**2)
    a2_compact4 = (
        -lam
        * (lam - 2)
        * x**2
        * ((lam - 2) * x + 3 * (1 + k))
        * (lam * (2 * lam - 5) * (x - 1) + 3 * lam + 3 * k * lam * (x + 2) + (1 + 3 * k) ** 2 * (2 * x + 1))
        / (12 * (1 + 3 * k) * (lam + 1 + 3 * k) ** 2 * (1 + k * (1 + x + x**2)) ** 2)
    )
    require_eq(sp.cancel(a2_gen4 - a2_compact4), 0, "D=4 compact A2")

    # Exact rational values at x = 2 quoted in proof.md
    table = [
        (2, 1, 0, fmpq(0, 1)),
        (2, 1, 1, fmpq(0, 1)),
        (2, 2, 0, fmpq(-5720, 49)),
        (2, 2, 1, fmpq(-371, 400)),
        (2, 3, 0, fmpq(-247480, 169)),
        (2, 3, 1, fmpq(-3965, 512)),
        (3, 2, 0, fmpq(-1401920, 9801)),
        (3, 2, 1, fmpq(-1506560, 632043)),
        (3, 3, 0, fmpq(-1920, 1)),
        (3, 3, 1, fmpq(-1600, 81)),
        (4, 2, 0, fmpq(-28507, 98)),
        (4, 2, 1, fmpq(-374136, 61009)),
        (4, 3, 0, fmpq(-148962, 35)),
        (4, 3, 1, fmpq(-26727624, 521645)),
        (5, 2, 0, fmpq(-55530496, 75625)),
        (5, 2, 1, fmpq(-486789632, 28920125)),
        (5, 3, 0, fmpq(-6971732992, 600625)),
        (5, 3, 1, fmpq(-9422336, 66125)),
    ]
    for nv, lv, kv, exp in table:
        got = a2_exact_fmpq(nv, fmpq(2, 1), fmpq(kv, 1), lv * (lv + nv - 1))
        require_eq(got, exp, f"table D={nv+2} l={lv} k={kv}")
    print("[PASS] Check 5: Binomial SOS positivity (symbolic and n=2..20) and exact rational table")


# ---------------------------------------------------------------------------
# Check 6: Independent explicit hyperspherical solver + multi-mode + non-axisym
# ---------------------------------------------------------------------------


def solve_schwarzschild_graph_jet(
    n: int, k: fmpq, r_jet: PolyJet
) -> tuple[PolyJet, list[fmpq]]:
    """Solve F[S] = 0 to given order for t=0 graph R = r(z) on S^n (no IBP).

    Returns (S_jet, [A_m / Omega_n for m = 0..order]).
    """
    order = len(r_jet.c) - 1
    one = fmpq(1, 1)
    half = fmpq(1, 2)
    z = poly_x()
    omz2 = poly_const(one) - z * z
    r0 = r_jet.c[0][0]
    mu = one + k
    lam_c = -fmpq(n * (n + 1), 2) * k
    f0 = one - mu / (r0 ** (n - 1)) + k * r0 * r0

    rx = r_jet.deriv()
    r_inv = r_jet.inv()
    r2 = r_jet * r_jet
    r_nm1 = r_jet.rpow(fmpq(n - 1, 1), r0 ** (n - 1))
    r_n = r_nm1 * r_jet
    fr = PolyJet.const(one, order) - r_nm1.inv().scale(mu) + r2.scale(k)
    fr_p = r_n.inv().scale(fmpq(n - 1, 1) * mu) + r_jet.scale(fmpq(2, 1) * k)
    u_j = fr.scale(one / f0)
    fr_inv = fr.inv()
    r2_inv = r2.inv()

    q2 = PolyJet.const(one, order) + (rx * rx * r2_inv * fr_inv).mul_poly(omz2)
    q_j = q2.rpow(half, one)
    q_inv = q_j.inv()
    j_j = r_n * q_j

    # H / sqrt(f0) from first variation of Area = int r^n Q (1-z^2)^{(n-2)/2} dz
    dl_dr = (r_nm1 * q_j).scale(fmpq(n, 1)) + (
        (r_n * q_inv * rx * rx).mul_poly(omz2).scale(half)
        * ((r2_inv * r_inv * fr_inv).scale(fmpq(-2, 1)) - fr_p * r2_inv * fr_inv * fr_inv)
    )
    # Write dL/drx = (1 - z^2) * g_flux so (n-2)*z/(1-z^2) * dL/drx is polynomial
    r_nm2 = r_jet.rpow(fmpq(n - 2, 1), r0 ** (n - 2))
    g_flux = r_nm2 * rx * fr_inv * q_inv
    el = dl_dr - g_flux.mul_poly(omz2).deriv() + g_flux.mul_poly(z * fmpq(n - 2, 1))
    ht = u_j.rpow(half, one) * q_j * j_j.inv() * el
    p_j = (ht * ht).scale(-f0 * half)

    # Exact warped-product scalar curvature of dt^2 + B^2 g_{S^{n-1}}, B = r sqrt(1-z^2)
    m = n - 1
    c_j = (rx.mul_poly(omz2) - r_jet.mul_poly(z)) * r_inv * q_inv
    one_minus_c2 = PolyJet.const(one, order) - c_j * c_j
    rg_1 = one_minus_c2.div_poly_exact(omz2, "1-C^2") * r2_inv
    rg = rg_1.scale(fmpq(m * (m - 1), 1)) - (c_j.deriv() * r2_inv * q_inv).scale(fmpq(2 * m, 1))

    # gamma^{zz} = (1 - z^2) * gzz_hat, gzz_hat = 1 / (r^2 Q^2)
    gzz_hat = r2_inv * q2.inv()
    j_inv = j_j.inv()

    def div_g(vz: PolyJet) -> PolyJet:
        fh = j_j * gzz_hat * vz
        return j_inv * (fh.mul_poly(omz2).deriv() - fh.mul_poly(z * fmpq(n - 2, 1)))

    def dot_g(a: PolyJet, b: PolyJet) -> PolyJet:
        return (gzz_hat * a * b).mul_poly(omz2)

    psiz = -(ht.deriv() * ht.inv())
    psi2 = dot_g(psiz, psiz)
    divpsi = div_g(psiz)
    one_j = PolyJet.const(one, order)

    def apply_f(s_j: PolyJet) -> PolyJet:
        s0v = s_j.c[0][0]
        sz = s_j.deriv()
        s_inv = s_j.inv()
        s_nm1 = s_j.rpow(fmpq(n - 1, 1), s0v ** (n - 1))
        s_nm2 = s_j.rpow(fmpq(n - 2, 1), s0v ** (n - 2))
        s_nm3 = s_nm2 * s_inv
        s_np1 = s_nm1 * s_j * s_j
        return (
            p_j.scale(fmpq(1, n))
            + (one_j - s_nm1) * rg.scale(fmpq(1, 2 * (n - 1)))
            + (one_j - s_np1.inv()) * psi2.scale(fmpq(1, n + 1))
            + (one_j - s_inv) * divpsi
            - (one_j - s_np1).scale(lam_c * fmpq(1, n + 1))
            + s_nm2 * div_g(sz)
            + (s_inv * s_inv * dot_g(psiz, sz)).scale(fmpq(2, 1))
            + (s_nm3 * dot_g(sz, sz)).scale(fmpq(n - 4, 2))
        )

    s0 = one / r0
    s_coeffs = [poly_const(s0)] + [fmpq_poly()] * order
    require_eq(apply_f(PolyJet(s_coeffs)).c[0], fmpq_poly(), f"F_0 n={n}")
    al = fmpq(n * (n - 1), 2) + fmpq(n * (n + 1), 2) * k
    s0_n = s0**n
    for deg_e in range(1, order + 1):
        res_m = apply_f(PolyJet(s_coeffs)).c[deg_e]
        sm = fmpq_poly()
        for j in range(res_m.degree() + 1):
            cj = gegenbauer_poly(j, n)
            proj = poly_int_sn(res_m * cj, n) / poly_int_sn(cj * cj, n)
            if proj != fmpq(0, 1):
                eig = -s0_n * (fmpq(j * (j + n - 1), 1) + al)
                sm = sm + cj * (-proj / eig)
        s_coeffs[deg_e] = sm
    s_jet = PolyJet(s_coeffs)
    f_final = apply_f(s_jet)
    for deg_e in range(order + 1):
        require_eq(f_final.c[deg_e], fmpq_poly(), f"F_{deg_e} n={n}")
    a_jet = s_jet.rpow(fmpq(n, 1), s0_n) * j_j
    return s_jet, [poly_int_sn(a_jet.c[i], n) for i in range(order + 1)]


def check_6_explicit_coords() -> None:
    # 6a. Single-mode grid across D = 4, 5, 6, 7, l = 0..3, x in {3/2, 2, 3}, k in {0, 1/2, 1}
    cases = 0
    for n in (2, 3, 4, 5):
        for l in (0, 1, 2, 3):
            y = gegenbauer_poly(l, n)
            y_norm = poly_int_sn(y * y, n)
            for xv in (fmpq(3, 2), fmpq(2, 1), fmpq(3, 1)):
                for kv in (fmpq(0, 1), fmpq(1, 2), fmpq(1, 1)):
                    r_jet = PolyJet([poly_const(xv), y * xv, fmpq_poly()])
                    _, a_vals = solve_schwarzschild_graph_jet(n, kv, r_jet)
                    require_eq(a_vals[0], fmpq(1, 1), f"A0 n={n} l={l}")
                    require_eq(a_vals[1], fmpq(0, 1), f"A1 n={n} l={l}")
                    exp = a2_exact_fmpq(n, xv, kv, l * (l + n - 1))
                    require_eq(a_vals[2] / y_norm, exp, f"A2 n={n} l={l} x={xv} k={kv}")
                    if l >= 2:
                        require(bool(exp < fmpq(0, 1)), f"A2 < 0 n={n} l={l}")
                    cases += 1

    # 6b. Multi-mode profile Y = 2 C_0 + 3 C_1 + C_2 - C_3 (no cross-terms)
    weights = [(0, fmpq(2, 1)), (1, fmpq(3, 1)), (2, fmpq(1, 1)), (3, fmpq(-1, 1))]
    for n in (2, 3, 4):
        for kv in (fmpq(0, 1), fmpq(1, 1)):
            xv = fmpq(2, 1)
            y = fmpq_poly()
            exp_a2 = fmpq(0, 1)
            for l, w in weights:
                cl = gegenbauer_poly(l, n)
                y = y + cl * w
                exp_a2 = exp_a2 + w * w * poly_int_sn(cl * cl, n) * a2_exact_fmpq(
                    n, xv, kv, l * (l + n - 1)
                )
            _, a_vals = solve_schwarzschild_graph_jet(
                n, kv, PolyJet([poly_const(xv), y * xv, fmpq_poly()])
            )
            require_eq(a_vals[0], fmpq(1, 1), f"multi A0 n={n}")
            require_eq(a_vals[1], fmpq(0, 1), f"multi A1 n={n}")
            require_eq(a_vals[2], exp_a2, f"multi A2 n={n} k={kv}")

    # 6c. Non-axisymmetric D=4 mode Y = (1 - z^2) cos(2 phi) (l=2, m=2) at x=2, k=0
    z, ph = sp.symbols("z ph", real=True)
    y_na = (1 - z**2) * sp.cos(2 * ph)
    lap0_y = sp.diff((1 - z**2) * sp.diff(y_na, z), z) + sp.diff(y_na, ph, 2) / (1 - z**2)
    require_eq(sp.simplify(lap0_y + 6 * y_na), 0, "Y_{2,2} eigenvalue")
    # Compute 2-jet of induced metric (with nonzero g_{z,phi}!), H, R_gamma, and int F dA
    r0 = sp.Integer(2)
    f0 = sp.Rational(1, 2)
    f1 = sp.Rational(1, 4)
    f2 = sp.Rational(-1, 4)
    yz, yp = sp.diff(y_na, z), sp.diff(y_na, ph)
    dy2 = (1 - z**2) * yz**2 + yp**2 / (1 - z**2)
    # Direct 2D metric gamma = r^2 g_0 + (dr)^2 / f(r) to O(eps^2)
    eps = sp.Symbol("eps", real=True)
    rr = r0 * (1 + eps * y_na)
    gam = sp.Matrix([
        [rr**2 / (1 - z**2) + eps**2 * r0**2 * yz**2 / f0, eps**2 * r0**2 * yz * yp / f0],
        [eps**2 * r0**2 * yz * yp / f0, rr**2 * (1 - z**2) + eps**2 * r0**2 * yp**2 / f0],
    ])
    # Verify det(gamma) = r^4 (1 + eps^2 dy2 / f0) + O(eps^3)
    det_diff = sp.series(gam.det() - rr**4 * (1 + eps**2 * dy2 / f0), eps, 0, 3).removeO()
    require_eq(sp.simplify(det_diff), 0, "Y_{2,2} det(gamma)")
    # Verify 2D Gauss-Bonnet and int (1-S) R_gamma dA + P/2 dA + grad terms via explicit (z, phi)
    r_na_0 = sp.Rational(1, 2)
    h1_na = sp.Rational(11, 2)  # ((6-2)*2 + 3)/(2*2*(1/2))
    c1_na = sp.Rational(-73, 14)  # -1/2 - 6*1*(11/2)/7
    s_na = r_na_0 + eps * c1_na * y_na
    # Direct 2-jet of H / sqrt(f0) from 3D div(grad Phi / |grad Phi|)
    r_amb = sp.Symbol("R", positive=True)
    fr_amb = 1 - 1 / r_amb
    n_amb = 1 + eps**2 * r0**2 * dy2 / (2 * r_amb**2 * fr_amb)
    ht_na = (
        sp.sqrt(fr_amb / f0)
        / r_amb**2
        * (
            sp.diff(r_amb**2 / n_amb, r_amb)
            - eps * r0 * (sp.diff((1 - z**2) * yz, z) + sp.diff(yp, ph) / (1 - z**2)) / fr_amb
        )
    ).subs(r_amb, rr)
    ht_s = sp.series(ht_na, eps, 0, 3).removeO()
    j_s = sp.series(rr**2 * (1 + eps**2 * dy2 / (2 * f0)), eps, 0, 3).removeO()
    p_s = sp.series(-f0 * sp.Rational(1, 2) * ht_s**2, eps, 0, 3).removeO()
    # Explicit R_gamma of non-diagonal 2D metric to O(eps^2) via exact 2-jet in eps
    half_s = sp.Rational(1, 2)
    gm0 = gam.subs(eps, 0)
    gm1 = sp.diff(gam, eps).subs(eps, 0)
    gm2 = half_s * sp.diff(gam, eps, 2).subs(eps, 0)
    gi0 = sp.diag(sp.Integer(1) / gm0[0, 0], sp.Integer(1) / gm0[1, 1])
    gi1 = -gi0 * gm1 * gi0
    gi2 = -gi0 * gm2 * gi0 + gi0 * gm1 * gi0 * gm1 * gi0
    gm_j = (gm0, gm1, gm2)
    gi_j = (gi0, gi1, gi2)
    for m_ord in range(3):
        chk = sum((gm_j[a] * gi_j[m_ord - a] for a in range(m_ord + 1)), sp.zeros(2, 2))
        if m_ord == 0:
            chk = chk - sp.eye(2)
        for i in range(2):
            for j in range(2):
                require_eq(sp.cancel(chk[i, j]), 0, f"Y_{{2,2}} gi[{m_ord},{i},{j}]")
    xcs = [z, ph]
    ch = [[[[sp.Integer(0)] * 3 for _ in range(2)] for _ in range(2)] for _ in range(2)]
    for b in range(2):
        for c in range(2):
            for a in range(2):
                for m_ord in range(3):
                    acc = sp.Integer(0)
                    for p_ord in range(m_ord + 1):
                        q_ord = m_ord - p_ord
                        for d in range(2):
                            acc += (
                                half_s
                                * gi_j[p_ord][a, d]
                                * (
                                    sp.diff(gm_j[q_ord][c, d], xcs[b])
                                    + sp.diff(gm_j[q_ord][b, d], xcs[c])
                                    - sp.diff(gm_j[q_ord][b, c], xcs[d])
                                )
                            )
                    ch[a][b][c][m_ord] = sp.cancel(acc)
    rg_c = [sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    for b in range(2):
        for c in range(2):
            rbc = [sp.Integer(0), sp.Integer(0), sp.Integer(0)]
            for m_ord in range(3):
                acc = sp.Integer(0)
                for a in range(2):
                    acc += sp.diff(ch[a][b][c][m_ord], xcs[a]) - sp.diff(ch[a][b][a][m_ord], xcs[c])
                    for p_ord in range(m_ord + 1):
                        q_ord = m_ord - p_ord
                        for d in range(2):
                            acc += (
                                ch[a][a][d][p_ord] * ch[d][b][c][q_ord]
                                - ch[a][c][d][p_ord] * ch[d][b][a][q_ord]
                            )
                rbc[m_ord] = sp.cancel(acc)
            for m_ord in range(3):
                for p_ord in range(m_ord + 1):
                    rg_c[m_ord] += gi_j[p_ord][b, c] * rbc[m_ord - p_ord]
    rg_s = sp.cancel(rg_c[0]) + eps * sp.cancel(rg_c[1]) + eps**2 * sp.cancel(rg_c[2])
    # Check Gauss-Bonnet on the non-diagonal metric
    gb_2 = sp.cancel(sp.Rational(1, 2) * sp.diff(j_s * rg_s, eps, 2).subs(eps, 0))
    gb_int = sp.integrate(sp.integrate(sp.expand(gb_2), (ph, 0, 2 * sp.pi)), (z, -1, 1))
    require_eq(gb_int, 0, "Y_{2,2} Gauss-Bonnet")
    # Integrated F[S] at O(eps^2) (with f2 unused sanity check)
    require_eq(sp.diff(fr_amb, r_amb).subs(r_amb, r0), f1, "f1(2)")
    require_eq(sp.diff(fr_amb, r_amb, 2).subs(r_amb, r0), f2, "f2(2)")
    body_2 = sp.Rational(1, 2) * sp.diff(
        (p_s * sp.Rational(1, 2) + (1 - s_na) * sp.Rational(1, 2) * rg_s) * j_s, eps, 2
    ).subs(eps, 0)
    grad_2 = (
        (1 - r0**3) * sp.Rational(1, 3) * h1_na**2
        + r0**2 * (-h1_na * c1_na)
        - r0 * c1_na**2
    ) * dy2
    i_s2 = sp.integrate(sp.integrate(sp.expand(body_2 + grad_2), (ph, 0, 2 * sp.pi)), (z, -1, 1))
    a_no2_2 = sp.Rational(1, 2) * sp.diff(s_na**2 * j_s, eps, 2).subs(eps, 0)
    a2_na = 2 * r0 * i_s2 + sp.integrate(
        sp.integrate(sp.expand(a_no2_2), (ph, 0, 2 * sp.pi)), (z, -1, 1)
    )
    norm_na = sp.integrate(sp.integrate(y_na**2, (ph, 0, 2 * sp.pi)), (z, -1, 1))
    require_eq(sp.simplify(a2_na / norm_na), sp.Rational(-5720, 49), "Y_{2,2} A2")
    print(f"[PASS] Check 6: Explicit-coordinate 2-jet solver ({cases} single-mode, 6 multi-mode, 1 non-axisymmetric)")


# ---------------------------------------------------------------------------
# Check 7: D=4 Schwarzschild-(A)dS exact O(eps) shear-restoration check
# ---------------------------------------------------------------------------


def check_7_shear_restoration() -> None:
    # 7a. Eikonal equation and O(eps) shear in outgoing EF coordinates (u, r, th, ph)
    u, r, th, ph, r0s, f0s, eps = sp.symbols("u r th ph r0 f0 eps", real=True)
    y = sp.Function("Y")(th, ph)
    ff = sp.Function("f")(r)
    g_ef = sp.Matrix([
        [-ff, -1, 0, 0],
        [-1, 0, 0, 0],
        [0, 0, r**2, 0],
        [0, 0, 0, r**2 * sp.sin(th) ** 2],
    ])
    gi_ef = g_ef.inv()
    phi = u + eps * (r0s / f0s) * y
    cs = [u, r, th, ph]
    dphi = [sp.diff(phi, c) for c in cs]
    eik = sum(gi_ef[a, b] * dphi[a] * dphi[b] for a in range(4) for b in range(4))
    require_eq(sp.simplify(eik.subs(eps, 0)), 0, "eikonal O(1)")
    require_eq(sp.simplify(sp.diff(eik, eps).subs(eps, 0)), 0, "eikonal O(eps)")
    # k_a = -d_a phi; check (B_k)_{ij} = nabla_i k_j = r g_{0,ij} - eps*(r0/f0)*D_i D_j Y
    kd = [-v for v in dphi]
    half = sp.Rational(1, 2)
    b_th_th = sp.diff(kd[2], th) - sum(
        half
        * gi_ef[a, d]
        * (2 * sp.diff(g_ef[2, d], th) - sp.diff(g_ef[2, 2], cs[d]))
        * kd[a]
        for a in range(4)
        for d in range(4)
    )
    b_th_ph = sp.diff(kd[3], th) - sum(
        half
        * gi_ef[a, d]
        * (sp.diff(g_ef[3, d], th) + sp.diff(g_ef[2, d], ph) - sp.diff(g_ef[2, 3], cs[d]))
        * kd[a]
        for a in range(4)
        for d in range(4)
    )
    require_eq(sp.simplify(b_th_th - (r - eps * (r0s / f0s) * sp.diff(y, th, 2))), 0, "B_{th,th}")
    d2_tp = sp.diff(y, th, ph) - sp.cot(th) * sp.diff(y, ph)
    require_eq(sp.simplify(b_th_ph + eps * (r0s / f0s) * d2_tp), 0, "B_{th,ph}")
    b_ph_ph = sp.diff(kd[3], ph) - sum(
        half
        * gi_ef[a, d]
        * (2 * sp.diff(g_ef[3, d], ph) - sp.diff(g_ef[3, 3], cs[d]))
        * kd[a]
        for a in range(4)
        for d in range(4)
    )
    d2_pp = sp.diff(y, ph, 2) + sp.sin(th) * sp.cos(th) * sp.diff(y, th)
    require_eq(
        sp.simplify(b_ph_ph - (r * sp.sin(th) ** 2 - eps * (r0s / f0s) * d2_pp)),
        0,
        "B_{ph,ph}",
    )

    # 7b. Exact O(eps^2) cancellation A_2^{BNR} + Delta A_2 = 0 in QQ(x, k, lam)
    kf, x, k, lam = sp.field("x, k, lam", sp.QQ)
    z, o = kf.zero, kf.one
    hf = o / 2
    lam_c = -3 * k
    f0 = o - (o + k) / x + k * x**2
    s0 = o / x
    h1 = (lam * x - 2 * x + 3 * (o + k)) / (2 * x * f0)
    f1_c = -(o + 3 * k + lam) / x**2
    c1_bnr = -s0 - lam * (x - o) * h1 / (o + 3 * k + lam)

    c_w = (lam - 2) / (2 * f0)
    dthl1_s2 = (s0 + x - 2) * lam * c_w / x**2
    c1_true = c1_bnr - dthl1_s2 / f1_c
    require_eq(c1_true + s0 + lam / (2 * (o + k * (o + x + x**2))), z, "c1_true")

    def int_pow(p: int) -> object:
        return (s0 ** (p + 1) - o) / (p + 1)

    int_w = lam * (
        2 * h1 * c_w * (int_pow(-3) - int_pow(-4))
        + c_w**2 * (int_pow(-2) - 2 * int_pow(-3) + int_pow(-4))
    )
    t2 = lam * (lam - 2) / 2
    int_lam = lam_c * x**2 * t2 * (-(int_pow(0) - 2 * int_pow(1) + int_pow(2)) / (2 * f0**2))
    m_s0 = -(o + 3 * k)
    m_ss0 = -6 * k * x
    m_s1_bnr = -lam + h1 * lam * x**2 - 6 * k
    dm_s1_sig = (o - x**2) * lam * c_w

    def shift_term(cv: object, wv: object, ms1: object) -> object:
        return cv * ms1 + hf * cv**2 * m_ss0 + (2 * wv * x**2 * cv - cv**2 * x) * lam

    w_s0 = -h1 - c_w * (s0 - o)
    d_rhs = (
        int_w
        + int_lam
        + shift_term(c1_true, w_s0, m_s1_bnr + dm_s1_sig)
        - shift_term(c1_bnr, -h1, m_s1_bnr)
    )
    d_is2 = -d_rhs / m_s0
    dj2_s0 = -(o - s0) ** 2 / (2 * s0**2 * f0**2)
    da2 = (
        2 * x * d_is2
        + (c1_true**2 - c1_bnr**2) * x**2
        + 4 * x * (c1_true - c1_bnr)
        + dj2_s0 * t2
    )
    a2_bnr = (
        -lam
        * (lam - 2)
        * x**2
        * ((lam - 2) * x + 3 * (o + k))
        * (lam * (2 * lam - 5) * (x - o) + 3 * lam + 3 * k * lam * (x + 2) + (o + 3 * k) ** 2 * (2 * x + o))
        / (12 * (o + 3 * k) * (lam + o + 3 * k) ** 2 * (o + k * (o + x + x**2)) ** 2)
    )
    require_eq(a2_bnr + da2, z, "A2_BNR + Delta A2 = 0")
    print("[PASS] Check 7: D=4 Schwarzschild-(A)dS exact O(eps) shear restores A_2 = 0")


# ---------------------------------------------------------------------------
# Check 8: Printed (uncorrected) D=4 BNR formula (Eqs. (38)-(39))
# ---------------------------------------------------------------------------


def _printed_d4_direct(l: int, x_val: int, k_val: int, lr: sp.Symbol) -> sp.Expr:
    """Direct explicit-coordinate 2-jet of BNR Eqs. (38)-(39) with no IBP."""
    z = sp.Symbol("z")
    z0, o0 = sp.Integer(0), sp.Integer(1)
    r0, k = sp.Integer(x_val), sp.Integer(k_val)
    mu, lam_c = o0 + k, -3 * k
    y = sp.expand(sp.legendre(l, z))
    half = sp.Rational(1, 2)

    def jc(a: tuple) -> tuple:
        return (sp.cancel(a[0]), sp.cancel(a[1]), sp.cancel(a[2]))

    def ja(a: tuple, b: tuple) -> tuple:
        return jc((a[0] + b[0], a[1] + b[1], a[2] + b[2]))

    def js(a: tuple, b: tuple) -> tuple:
        return jc((a[0] - b[0], a[1] - b[1], a[2] - b[2]))

    def jm(a: tuple, b: tuple) -> tuple:
        return jc((a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[1] * b[1] + a[2] * b[0]))

    def jp(a: tuple, p: sp.Expr, a0p: sp.Expr | None = None) -> tuple:
        a0, a1, a2 = a
        base = a0**p if a0p is None else a0p
        r1 = a1 / a0
        return jc((base, p * base * r1, base * (p * a2 / a0 + p * (p - 1) * half * r1 * r1)))

    def jd(a: tuple, b: tuple) -> tuple:
        return jm(a, jp(b, sp.Integer(-1)))

    def jdz(a: tuple) -> tuple:
        return jc((sp.diff(a[0], z), sp.diff(a[1], z), sp.diff(a[2], z)))

    r = (r0, r0 * y, z0)
    rz = jdz(r)
    f0 = o0 - mu / r0 + k * r0**2
    fr = ja(js((o0, z0, z0), jd((mu, z0, z0), r)), jm((k, z0, z0), jp(r, sp.Integer(2))))
    frp = ja(jd((mu, z0, z0), jp(r, sp.Integer(2))), jm((2 * k, z0, z0), r))
    uf = jd(fr, (f0, z0, z0))
    q2 = ja((o0, z0, z0), jd(jm((1 - z**2, z0, z0), jm(rz, rz)), jm(jp(r, sp.Integer(2)), fr)))
    qj = jp(q2, half, o0)
    jj = jm(jp(r, sp.Integer(2)), qj)
    dl_dr = ja(
        jm((sp.Integer(2), z0, z0), jm(r, qj)),
        jm(
            jd(jm(jp(r, sp.Integer(2)), jm((1 - z**2, z0, z0), jm(rz, rz))), jm((sp.Integer(2), z0, z0), qj)),
            js(jd((sp.Integer(-2), z0, z0), jm(jp(r, sp.Integer(3)), fr)), jd(frp, jm(jp(r, sp.Integer(2)), jp(fr, sp.Integer(2))))),
        ),
    )
    dl_drz = jd(jm((1 - z**2, z0, z0), rz), jm(fr, qj))
    ht = jm(jd(jm(jp(uf, half, o0), qj), jj), js(dl_dr, jdz(dl_drz)))
    pj = jm((-f0 * half, z0, z0), jm(ht, ht))
    cj = jd(js(jm((1 - z**2, z0, z0), rz), jm((z, z0, z0), r)), jm(r, qj))
    rg = jm((sp.Integer(-2), z0, z0), jd(jdz(cj), jm(jp(r, sp.Integer(2)), qj)))
    gzz = jd((1 - z**2, z0, z0), jm(jp(r, sp.Integer(2)), q2))

    def div_g(vz: tuple) -> tuple:
        return jd(jdz(jm(jj, jm(gzz, vz))), jj)

    psiz = jm((-o0, z0, z0), jd(jdz(ht), ht))
    psi2 = jm(gzz, jm(psiz, psiz))
    divpsi = div_g(psiz)

    def apply_pq(sj: tuple) -> tuple:
        xi = jp(sj, sp.Integer(-1))
        logxi = jc((lr, xi[1] / xi[0], xi[2] / xi[0] - xi[1] ** 2 / (2 * xi[0] ** 2)))
        aj = js((o0, z0, z0), sj)
        lz = jd(jdz(aj), aj)
        l2 = jm(gzz, jm(lz, lz))
        lapl = div_g(lz)
        omz = ja(psiz, lz)
        omdl = jm(gzz, jm(omz, lz))
        psidl = jm(gzz, jm(psiz, lz))
        plam = (sp.Rational(2, 3) * lam_c, z0, z0)
        prho = jm((-o0, z0, z0), rg)
        pphi1 = jm((sp.Integer(-2), z0, z0), js(lapl, l2))
        pe23 = jm((sp.Integer(-2), z0, z0), js(ja(jm((sp.Integer(4), z0, z0), l2), divpsi), jm((sp.Integer(2), z0, z0), omdl)))
        pe4 = jm((sp.Integer(-4), z0, z0), psidl)
        pe5 = jm((sp.Rational(-2, 3), z0, z0), psi2)
        c3 = js(pj, ja(plam, ja(prho, ja(pe23, ja(pe4, pe5)))))
        return ja(
            ja(ja(jm(c3, jp(xi, sp.Integer(3))), plam), jm(prho, jp(xi, sp.Integer(2)))),
            ja(
                ja(jm(pphi1, jm(jp(xi, sp.Integer(3)), logxi)), jm(pe23, jp(xi, sp.Integer(4)))),
                ja(jm(pe4, jp(xi, sp.Integer(5))), jm(pe5, jp(xi, sp.Integer(6)))),
            ),
        )

    s0 = o0 / r0
    r_0 = apply_pq((s0, z0, z0))
    require_eq(r_0[0], 0, f"printed Pq_0 l={l}")
    lam = l * (l + 1)
    eig_l = -2 * r0 * (1 + 3 * k + lr * r0 / (r0 - 1) * lam)
    eig_0 = -2 * r0 * (1 + 3 * k)
    c1 = sp.cancel(-r_0[1] / (y * eig_l))
    require(z not in c1.free_symbols, f"printed c1 const l={l}")
    r_1 = apply_pq((s0, sp.expand(c1 * y), z0))
    require_eq(r_1[1], 0, f"printed Pq_1 l={l}")
    c2_0 = sp.cancel(-sp.integrate(sp.expand(r_1[2]), (z, -1, 1)) * half / eig_0)
    a_j = jm(jp((s0, sp.expand(c1 * y), c2_0), sp.Integer(2)), jj)
    return sp.cancel(sp.integrate(a_j[2], (z, -1, 1)) / sp.integrate(y**2, (z, -1, 1)))


def check_8_printed_bnr() -> None:
    xs, ks, ls, lrs = sp.symbols("x k lam L")
    # SOS identity for leading lambda^3 coefficient
    quad_l = (xs**2 + xs + 1) * lrs**2 - 3 * (xs**2 - 1) * lrs + 3 * (xs - 1) ** 2
    sos_l = sp.Rational(1, 4) * (xs - 1) ** 2 * lrs**2 + 3 * (
        (xs + 1) * sp.Rational(1, 2) * lrs - (xs - 1)
    ) ** 2
    require_eq(sp.expand(quad_l - sos_l), 0, "printed BNR SOS")

    # Difference formula A_2^{pr} = A_2^{ex} + Delta A_2^{pr}
    kf, x, k, lam, lr = sp.field("x, k, lam, L", sp.QQ)
    o = kf.one
    f0 = o - (o + k) / x + k * x**2
    h1 = (lam * x - 2 * x + 3 * (o + k)) / (2 * x * f0)
    f10 = -2 * f0 * h1 / x**2 + (o - o / x) * (lam - 2) / x**2 + (o - x) * h1 * lam / x**2
    c1_ex = -f10 / (-(o + 3 * k + lam) / x**2)
    c1_pr = -f10 / (-(o + 3 * k + x * lr / (x - o) * lam) / x**2)
    m_s0 = -(o + 3 * k)
    m_ss0 = -6 * k * x
    m_s1 = -lam + h1 * lam * x**2 - 6 * k
    ds_pr = x**2 * (lr - (x - o)) / (x - o) ** 2

    def rhs_v(cv: object, dsc: object) -> object:
        return cv * m_s1 + cv**2 * m_ss0 / 2 + (-2 * h1 * x**2 * cv + dsc * cv**2) * lam

    da2 = (
        2 * x * (-(rhs_v(c1_pr, ds_pr) - rhs_v(c1_ex, -x)) / m_s0)
        + (c1_pr**2 - c1_ex**2) * x**2
        + 4 * x * (c1_pr - c1_ex)
    )
    a2_ex = (
        -lam
        * (lam - 2)
        * x**2
        * ((lam - 2) * x + 3 * (o + k))
        * (lam * (2 * lam - 5) * (x - o) + 3 * lam + 3 * k * lam * (x + 2) + (o + 3 * k) ** 2 * (2 * x + o))
        / (12 * (o + 3 * k) * (lam + o + 3 * k) ** 2 * (o + k * (o + x + x**2)) ** 2)
    )
    a2_pr_e = (a2_ex + da2).as_expr()
    nu, du = sp.fraction(a2_pr_e)
    pn, pd = sp.Poly(nu, ls), sp.Poly(du, ls)
    require_eq(pn.degree() - pd.degree(), 3, "printed A2 degree in lam")
    lead_exp = -xs**3 * quad_l / (
        6 * lrs**2 * (1 + 3 * ks) * (xs - 1) * (1 + ks * (1 + xs + xs**2)) ** 2
    )
    require_eq(sp.cancel(pn.LC() / pd.LC() - lead_exp), 0, "printed A2 leading coeff")

    # Verify IBP identity for F_pr in D=4:
    # d/dS(log(S)/(1-S)) + (-2 log(S)/(1-S)^2 - 2/(S(1-S))) = -log(S)/(1-S)^2 - 1/(S(1-S))
    ss = sp.Symbol("S", positive=True)
    ibp_lhs = sp.diff(sp.log(ss) / (1 - ss), ss) - 2 * sp.log(ss) / (1 - ss) ** 2 - 2 / (ss * (1 - ss))
    ibp_rhs = -sp.log(ss) / (1 - ss) ** 2 - 1 / (ss * (1 - ss))
    require_eq(sp.simplify(ibp_lhs - ibp_rhs), 0, "printed IBP coeff")
    xp = sp.Symbol("xp", positive=True)
    require_eq(
        sp.simplify(ibp_rhs.subs(ss, 1 / xp) - xp**2 * (sp.log(xp) - (xp - 1)) / (xp - 1) ** 2),
        0,
        "printed IBP at S=1/x",
    )

    # Concrete cases, discriminants, and certified arb enclosures
    ctx.prec = 200
    specs = [
        (1, 2, 0, (-720, 1152, -396), (16, 8, 1), None, (397538573585, 397538573586, 10**11)),
        (2, 2, 0, (-253008, 324000, -104468), (144, 24, 1), -748958976, (-166638663194, -166638663193, 10**10)),
        (4, 3, 1, (-3451275, 7129710, -3693090), (11025, 2940, 196), -150712074900, (-154284799444, -154284799443, 10**11)),
        (6, 2, 1, (-166107060, 224974260, -77022505), (56448, 5376, 128), -562509774993600, (-286963494922, -286963494921, 10**10)),
    ]
    for lv, xv, kv, (na, nb, nc), (da, db, dc), disc_exp, (lo_p, hi_p, scale) in specs:
        exp_rat = (na * lrs**2 + nb * lrs + nc) / (da * lrs**2 + db * lrs + dc)
        got_diff = sp.cancel(a2_pr_e.subs({ls: lv * (lv + 1), xs: xv, ks: kv}))
        require_eq(sp.cancel(got_diff - exp_rat), 0, f"printed diff l={lv} x={xv} k={kv}")
        got_dir = _printed_d4_direct(lv, xv, kv, lrs)
        require_eq(sp.cancel(got_dir - exp_rat), 0, f"printed direct l={lv} x={xv} k={kv}")
        if disc_exp is not None:
            require_eq(nb * nb - 4 * na * nc, disc_exp, f"disc l={lv}")
            require(disc_exp < 0 and na < 0, f"disc neg l={lv}")
        la = arb(xv).log()
        val = (arb(na) * la * la + arb(nb) * la + arb(nc)) / (
            arb(da) * la * la + arb(db) * la + arb(dc)
        )
        require_gt(val, arb_q(lo_p, scale), f"printed arb lo l={lv}")
        require_lt(val, arb_q(hi_p, scale), f"printed arb hi l={lv}")
    # Also certify q(2) = 8 log 2 - 4 > 0
    require_gt(arb(8) * arb(2).log() - arb(4), arb_q(154517744447, 10**11), "q(2) lo")
    require_lt(arb(8) * arb(2).log() - arb(4), arb_q(154517744448, 10**11), "q(2) hi")
    print("[PASS] Check 8: Printed D=4 BNR formula (SOS, 4 direct cases, discriminants, arb enclosures)")


# ---------------------------------------------------------------------------
# Check 9: Off-center totally umbilic sphere in D=4 isotropic Schwarzschild
# ---------------------------------------------------------------------------


def check_9_umbilic_sphere() -> None:
    # 9a. Isometry, exact umbilicity, and mean curvature
    rho, r_s, a_s = sp.symbols("rho R a", real=True, positive=True)
    z_s = sp.Symbol("z", real=True)
    r_of_rho = rho * (1 + 1 / (4 * rho)) ** 2
    require_eq(
        sp.simplify(sp.diff(r_of_rho, rho) ** 2 / (1 - 1 / r_of_rho) - (1 + 1 / (4 * rho)) ** 4),
        0,
        "isotropic isometry",
    )
    rh = sp.sqrt(r_s**2 + 2 * a_s * r_s * z_s + a_s**2)
    ph = 1 + 1 / (4 * rh)
    h_form = ph**(-2) * (2 / r_s - (r_s + a_s * z_s) / (rh**3 * ph))
    # A_{ij} = 1/2 L_nu h_{ij} = 1/2 ph^{-2} d_R(ph^4 R^2) g_{0,ij} = (H/2) gamma_{ij}
    a_over_gam = sp.Rational(1, 2) * ph**(-2) * sp.diff(ph**4 * r_s**2, r_s) / (ph**4 * r_s**2)
    require_eq(sp.simplify(a_over_gam - h_form * sp.Rational(1, 2)), 0, "umbilic A = (H/2) gamma")
    h_div = sp.diff(ph**4 * r_s**2, r_s) / (ph**6 * r_s**2)
    require_eq(sp.simplify(h_div - h_form), 0, "umbilic H = div nu")

    # 9b. 4-jet in shifted isotropic coordinates (R_0 = 1, r_h = 1, r_0 = 25/16)
    order = 4
    one = fmpq(1, 1)
    z = poly_x()
    omz2 = poly_const(one) - z * z
    rho2 = PolyJet([poly_const(one), z * fmpq(2, 1), poly_const(one), fmpq_poly(), fmpq_poly()])
    phi_j = PolyJet.const(one, order) + rho2.rpow(fmpq(-1, 2), one).scale(fmpq(1, 4))
    w_j = phi_j * phi_j
    w2 = w_j * w_j
    w2_inv = w2.inv()
    r_plus_az = PolyJet([poly_const(one), z, fmpq_poly(), fmpq_poly(), fmpq_poly()])
    h_j = w_j.inv() * (
        PolyJet.const(fmpq(2, 1), order)
        - r_plus_az * rho2.rpow(fmpq(-3, 2), one) * phi_j.inv()
    )
    p_j = (h_j * h_j).scale(fmpq(-1, 2))
    log_h = h_j.log_shifted()

    def lap0(u: PolyJet) -> PolyJet:
        return u.deriv().mul_poly(omz2).deriv()

    def dot0(u: PolyJet, v: PolyJet) -> PolyJet:
        return (u.deriv() * v.deriv()).mul_poly(omz2)

    psi2 = w2_inv * dot0(log_h, log_h)
    divpsi = -(w2_inv * lap0(log_h))
    rg = w2_inv * (PolyJet.const(fmpq(2, 1), order) - lap0(w_j.log_shifted()).scale(fmpq(2, 1)))

    # Exact Legendre expansions quoted in proof.md
    leg = [gegenbauer_poly(j, 2) for j in range(5)]
    s_quoted = PolyJet([
        leg[0] * fmpq(16, 25),
        leg[1] * fmpq(-123, 125),
        leg[0] * fmpq(-10803, 20000) + leg[2] * fmpq(43293, 140000),
        leg[1] * fmpq(-27539, 2000000) + leg[3] * fmpq(-114672657, 364000000),
        leg[0] * fmpq(-433963969, 1176000000)
        + leg[2] * fmpq(-1898940870649, 2397158400000)
        + leg[4] * fmpq(150267716581, 3995264000000),
    ])
    one_j = PolyJet.const(one, order)
    s_inv = s_quoted.inv()
    f_iso = (
        p_j.scale(fmpq(1, 2))
        + (one_j - s_quoted) * rg.scale(fmpq(1, 2))
        + (one_j - s_inv * s_inv * s_inv) * psi2.scale(fmpq(1, 3))
        + (one_j - s_inv) * divpsi
        + w2_inv * lap0(s_quoted)
        - (s_inv * s_inv * w2_inv * dot0(log_h, s_quoted)).scale(fmpq(2, 1))
        - s_inv * w2_inv * dot0(s_quoted, s_quoted)
    )
    for m in range(order + 1):
        require_eq(f_iso.c[m], fmpq_poly(), f"umbilic iso F_{m}")
    a_iso = s_quoted * s_quoted * w2
    # A_m / pi = 4 * (A_m / (4*pi))
    a_over_pi = [fmpq(4, 1) * poly_int_sn(a_iso.c[m], 2) for m in range(order + 1)]
    exp_a = [fmpq(4, 1), fmpq(0, 1), fmpq(0, 1), fmpq(0, 1), fmpq(-6438933, 8028160)]
    require_eq(a_over_pi, exp_a, "umbilic iso A_0..A_4 / pi")

    # 9c. Independent 4-jet in origin-centered Schwarzschild coordinates (r, w)
    # rho(w) = a*w + sqrt(1 - a^2*(1 - w^2)), r(w) = rho*(1 + 1/(4*rho))^2
    sq_part = PolyJet([poly_const(one), fmpq_poly(), -omz2, fmpq_poly(), fmpq_poly()]).rpow(
        fmpq(1, 2), one
    )
    rho_w = PolyJet([fmpq_poly(), z, fmpq_poly(), fmpq_poly(), fmpq_poly()]) + sq_part
    phi_w = PolyJet.const(one, order) + rho_w.inv().scale(fmpq(1, 4))
    r_w = rho_w * phi_w * phi_w
    _, a_schw = solve_schwarzschild_graph_jet(2, fmpq(0, 1), r_w)
    require_eq([fmpq(4, 1) * v for v in a_schw], exp_a, "umbilic Schwarzschild A_0..A_4 / pi")

    # Certified arb enclosure of A_4
    ctx.prec = 200
    a4_arb = arb_q(-6438933, 8028160) * arb.pi()
    require_gt(a4_arb, arb_q(-251969375421, 10**11), "A4 arb lo")
    require_lt(a4_arb, arb_q(-251969375420, 10**11), "A4 arb hi")
    print("[PASS] Check 9: Off-center totally umbilic sphere (A_4 = -6438933*pi/8028160, both charts)")


# ---------------------------------------------------------------------------
# Check 10: Certified finite-epsilon nonlinear barrier in flint.arb (D=4)
# ---------------------------------------------------------------------------


def _arb_jet_add(a: list[arb], b: list[arb]) -> list[arb]:
    return [x + y for x, y in zip(a, b)]


def _arb_jet_sub(a: list[arb], b: list[arb]) -> list[arb]:
    return [x - y for x, y in zip(a, b)]


def _arb_jet_mul(a: list[arb], b: list[arb]) -> list[arb]:
    m = len(a)
    return [sum((a[j] * b[i - j] for j in range(i + 1)), arb(0)) for i in range(m)]


def _arb_jet_inv(a: list[arb]) -> list[arb]:
    m = len(a)
    out = [arb(1) / a[0]]
    for i in range(1, m):
        acc = sum((a[j] * out[i - j] for j in range(1, i + 1)), arb(0))
        out.append(-acc * out[0])
    return out


def _arb_jet_sqrt(a: list[arb]) -> list[arb]:
    require_gt(a[0], arb(0), "arb_jet_sqrt positive")
    m = len(a)
    out = [a[0].sqrt()]
    two_s0 = arb(2) * out[0]
    for i in range(1, m):
        acc = sum((out[j] * out[i - j] for j in range(1, i)), arb(0))
        out.append((a[i] - acc) / two_s0)
    return out


def _arb_jet_deriv(a: list[arb]) -> list[arb]:
    """Differentiate Taylor jet sum a_i (dz)^i -> sum (i+1) a_{i+1} (dz)^i."""
    return [a[i + 1] * arb(i + 1) for i in range(len(a) - 1)]


def _arb_jet_poly(coeffs: list[fmpq], zb: arb, length: int) -> list[arb]:
    """Exact Taylor jet of polynomial sum coeffs[k] z^k at interval zb."""
    out = [arb(0)] * length
    # Build via repeated differentiation of fmpq_poly
    p = fmpq_poly(coeffs)
    fact = 1
    for i in range(length):
        if i > 0:
            p = p.derivative()
            fact *= i
        val = arb(0)
        pc = p.coeffs()
        for c in reversed(pc):
            val = val * zb + arb(c)
        out[i] = val / arb(fact)
    return out


def _arb_jet_const(c: arb, length: int) -> list[arb]:
    return [c] + [arb(0)] * (length - 1)


def _arb_jet_scale(a: list[arb], c: arb) -> list[arb]:
    return [c * v for v in a]


def _eval_d4_nonlinear(
    zb: arb, kv: int, eps_q: fmpq, s_coeffs: list[fmpq], k_ord: int = 4
) -> tuple[arb, arb, list[arb], arb, list[arb]]:
    """Evaluate (H, S, F[S] jet, d_s G on [S, 1], S^2*J jet) of length k_ord on zb."""
    # r(z) = 2 * (1 + eps * (3 z^2 - 1)/2) = (2 - eps) + 3*eps*z^2
    # div(psi) uses 4 derivatives of r, so F[S] of length k_ord needs r of length k_ord + 4.
    m = k_ord
    r_c = [fmpq(2, 1) - eps_q, fmpq(0, 1), fmpq(3, 1) * eps_q]
    r_top = _arb_jet_poly(r_c, zb, m + 4)
    rx = _arb_jet_deriv(r_top)  # len m + 3
    r = r_top[: m + 3]
    omz = _arb_jet_poly([fmpq(1, 1), fmpq(0, 1), fmpq(-1, 1)], zb, m + 3)
    zj = _arb_jet_poly([fmpq(0, 1), fmpq(1, 1)], zb, m + 1)
    mu = arb(1 + kv)
    ka = arb(kv)
    lam_c = arb(-3 * kv)

    require_gt(r[0], arb(0), "r > 0")
    r_inv = _arb_jet_inv(r)
    r2 = _arb_jet_mul(r, r)
    r2_inv = _arb_jet_mul(r_inv, r_inv)
    fj = _arb_jet_add(
        _arb_jet_sub(_arb_jet_const(arb(1), m + 3), _arb_jet_scale(r_inv, mu)),
        _arb_jet_scale(r2, ka),
    )
    fp = _arb_jet_add(_arb_jet_scale(r2_inv, mu), _arb_jet_scale(r, arb(2) * ka))
    f_inv = _arb_jet_inv(fj)
    sqf = _arb_jet_sqrt(fj)
    rx2 = _arb_jet_mul(rx, rx)
    q2 = _arb_jet_add(
        _arb_jet_const(arb(1), m + 3),
        _arb_jet_mul(_arb_jet_mul(omz, rx2), _arb_jet_mul(r2_inv, f_inv)),
    )
    qj = _arb_jet_sqrt(q2)
    q_inv = _arb_jet_inv(qj)

    # H of length m + 2 (since div(psi) uses H, H', H'')
    dl_drx = _arb_jet_mul(_arb_jet_mul(omz, rx), _arb_jet_mul(f_inv, q_inv))
    d_dl_drx = _arb_jet_deriv(dl_drx)  # len m + 2
    bracket = _arb_jet_sub(
        _arb_jet_scale(_arb_jet_mul(_arb_jet_mul(r2_inv, r_inv), f_inv), arb(-2)),
        _arb_jet_mul(_arb_jet_mul(fp, r2_inv), _arb_jet_mul(f_inv, f_inv)),
    )
    dl_dr = _arb_jet_add(
        _arb_jet_scale(_arb_jet_mul(r, qj), arb(2)),
        _arb_jet_scale(
            _arb_jet_mul(
                _arb_jet_mul(_arb_jet_mul(r2, q_inv), _arb_jet_mul(omz, rx2)),
                bracket,
            ),
            arb_q(1, 2),
        ),
    )
    el = _arb_jet_sub(dl_dr[: m + 2], d_dl_drx)
    hj = _arb_jet_mul(_arb_jet_mul(sqf[: m + 2], r2_inv[: m + 2]), el)
    require_gt(hj[0], arb(0), "H > 0")
    h_inv = _arb_jet_inv(hj[: m + 1])
    psiz = _arb_jet_scale(_arb_jet_mul(_arb_jet_deriv(hj), h_inv), arb(-1))  # len m + 1

    # J = r^2 Q, g^{zz} = (1 - z^2) / (r^2 Q^2), J * g^{zz} = (1 - z^2) / Q
    jg = _arb_jet_mul(omz[: m + 1], q_inv[: m + 1])
    jj = _arb_jet_mul(r2[:m], qj[:m])
    j_inv = _arb_jet_inv(jj)
    gzz = _arb_jet_mul(
        _arb_jet_mul(omz[:m], r2_inv[:m]),
        _arb_jet_mul(q_inv[:m], q_inv[:m]),
    )
    divpsi = _arb_jet_mul(_arb_jet_deriv(_arb_jet_mul(jg, psiz)), j_inv)
    psi2 = _arb_jet_mul(gzz, _arb_jet_mul(psiz[:m], psiz[:m]))
    pj = _arb_jet_scale(_arb_jet_mul(hj[:m], hj[:m]), arb_q(-1, 2))

    # R_gamma = -2 / (r^2 Q) * dC/dz, C = ((1-z^2) r' - z r) / (r Q)
    cj = _arb_jet_mul(
        _arb_jet_sub(_arb_jet_mul(omz[: m + 1], rx[: m + 1]), _arb_jet_mul(zj, r[: m + 1])),
        _arb_jet_mul(r_inv[: m + 1], q_inv[: m + 1]),
    )
    rg = _arb_jet_scale(_arb_jet_mul(_arb_jet_deriv(cj), j_inv), arb(-2))

    s_top = _arb_jet_poly(s_coeffs, zb, m + 2)
    sz = _arb_jet_deriv(s_top)  # len m + 1
    sj = s_top[:m]
    require_gt(sj[0], arb(0), "S > 0")
    s_inv = _arb_jet_inv(sj)
    s_inv2 = _arb_jet_mul(s_inv, s_inv)
    s_inv3 = _arb_jet_mul(s_inv2, s_inv)
    s2 = _arb_jet_mul(sj, sj)
    s3 = _arb_jet_mul(s2, sj)
    one_m = _arb_jet_const(arb(1), m)

    laps = _arb_jet_mul(_arb_jet_deriv(_arb_jet_mul(jg, sz)), j_inv)
    ds2 = _arb_jet_mul(gzz, _arb_jet_mul(sz[:m], sz[:m]))
    psids = _arb_jet_mul(gzz, _arb_jet_mul(psiz[:m], sz[:m]))

    f_jet = _arb_jet_scale(pj, arb_q(1, 2))
    f_jet = _arb_jet_add(f_jet, _arb_jet_scale(_arb_jet_mul(_arb_jet_sub(one_m, sj), rg), arb_q(1, 2)))
    f_jet = _arb_jet_add(f_jet, _arb_jet_scale(_arb_jet_mul(_arb_jet_sub(one_m, s_inv3), psi2), arb_q(1, 3)))
    f_jet = _arb_jet_add(f_jet, _arb_jet_mul(_arb_jet_sub(one_m, s_inv), divpsi))
    f_jet = _arb_jet_sub(f_jet, _arb_jet_scale(_arb_jet_sub(one_m, s3), lam_c * arb_q(1, 3)))
    f_jet = _arb_jet_add(f_jet, laps)
    f_jet = _arb_jet_add(f_jet, _arb_jet_scale(_arb_jet_mul(s_inv2, psids), arb(2)))
    f_jet = _arb_jet_sub(f_jet, _arb_jet_mul(s_inv, ds2))

    # d_s G(z, s, dS) for all s in [S(z), 1] (maximum principle for S <= S_+)
    s_box = sj[0].union(arb(1))
    require_gt(s_box, arb(0), "s_box > 0")
    ds_g = (
        -arb_q(1, 2) * rg[0]
        + s_box**(-4) * psi2[0]
        + s_box**(-2) * divpsi[0]
        + s_box**2 * lam_c
        - arb(4) * s_box**(-3) * psids[0]
        + s_box**(-2) * ds2[0]
    )
    return hj[0], sj[0], f_jet, ds_g, _arb_jet_mul(s2, jj)


def check_10_finite_eps_barrier() -> None:
    ctx.prec = 128
    eps_q = fmpq(1, 1000)
    y = gegenbauer_poly(2, 2)
    xv = fmpq(2, 1)
    # Elementary strict outer-minimizing bound for Phi = r - eps*(3z^2 - 1) on r >= 3/2:
    # f(3/2) >= 1/3 for kappa in {0, 1}, Q*(r^2/sqrt(f))*div_h V >= 3 - 36*eps - 216*eps^3 > 0
    for kv in (0, 1):
        f_32 = fmpq(1, 1) - fmpq(1 + kv, 1) * fmpq(2, 3) + fmpq(kv, 1) * fmpq(9, 4)
        require(bool(f_32 >= fmpq(1, 3)), f"f(3/2) >= 1/3 k={kv}")
    div_lb = fmpq(3, 1) - fmpq(36, 1) * eps_q - fmpq(216, 1) * eps_q**3
    require(bool(div_lb > fmpq(2, 1)), "div_h V lower bound")

    n_boxes = 128
    k_ord = 4  # Taylor order 3: F(z) = F(m) + F'(m) dz + (F''(m)/2) dz^2 + (F'''(xi)/6) dz^3
    configs = [
        (0, fmpq(1, 50000), fmpq(1, 500000), Fraction(4, 1) - Fraction(6, 100000)),
        (1, fmpq(1, 50000000), fmpq(1, 100000000), Fraction(4, 1) - Fraction(5, 10000000)),
    ]
    for kv, delta_m, delta_p, area_over_pi_ub in configs:
        s_jet, _ = solve_schwarzschild_graph_jet(
            2, fmpq(kv, 1), PolyJet([poly_const(xv), y * xv, fmpq_poly()])
        )
        s_app = s_jet.c[0] + s_jet.c[1] * eps_q + s_jet.c[2] * (eps_q * eps_q)
        s_plus = (s_app + poly_const(delta_p)).coeffs()
        s_minus = (s_app - poly_const(delta_m)).coeffs()
        # Cover full [-1, 1] directly with n_boxes exact dyadic subintervals
        area_plus_over_pi = arb(0)
        area_minus_over_pi = arb(0)
        width = fmpq(2, n_boxes)
        half_w = width * fmpq(1, 2)
        wa = arb(width)
        dz_box = arb_interval(-half_w, half_w)
        dz2_box = arb_interval(fmpq(0, 1), half_w * half_w)
        dz3_box = arb_interval(-(half_w**3), half_w**3)
        for i in range(n_boxes):
            lo = fmpq(-1, 1) + width * fmpq(i, 1)
            hi = lo + width
            center_q = lo + half_w
            zb = arb_interval(lo, hi)
            cm = arb(center_q)
            h_p, sp_v, fpb, dsg_p, gpb = _eval_d4_nonlinear(zb, kv, eps_q, s_plus, k_ord)
            _, _, fpm, _, gpm = _eval_d4_nonlinear(cm, kv, eps_q, s_plus, k_ord)
            _, sm_v, fmb, _, gmb = _eval_d4_nonlinear(zb, kv, eps_q, s_minus, k_ord)
            _, _, fmm, _, gmm = _eval_d4_nonlinear(cm, kv, eps_q, s_minus, k_ord)
            fp_enc = fpm[0] + fpm[1] * dz_box + fpm[2] * dz2_box + fpb[3] * dz3_box
            fm_enc = fmm[0] + fmm[1] * dz_box + fmm[2] * dz2_box + fmb[3] * dz3_box
            require_gt(h_p, arb(0), f"H > 0 k={kv} i={i}")
            require_gt(sm_v, arb_q(1, 4), f"S_- > 1/4 k={kv} i={i}")
            require_lt(sp_v, arb(1), f"S_+ < 1 k={kv} i={i}")
            require_lt(fp_enc, arb(0), f"F[S_+] < 0 k={kv} i={i}")
            require_gt(fm_enc, arb(0), f"F[S_-] > 0 k={kv} i={i}")
            require_lt(dsg_p, arb(0), f"d_s G < 0 k={kv} i={i}")
            # Midpoint-rule integral with exact Lagrange 2nd-derivative remainder:
            # int_{lo}^{hi} 2 g(z) dz = 2 * (w * g(m) + (w^3 / 24) * g''(xi)), g[2] = g''/2
            area_plus_over_pi = area_plus_over_pi + arb(2) * (
                wa * gpm[0] + (wa**3) * arb_q(1, 12) * gpb[2]
            )
            area_minus_over_pi = area_minus_over_pi + arb(2) * (
                wa * gmm[0] + (wa**3) * arb_q(1, 12) * gmb[2]
            )
        ub = arb_q(area_over_pi_ub.numerator, area_over_pi_ub.denominator)
        require_lt(area_minus_over_pi, area_plus_over_pi, f"A(S_-) < A(S_+) k={kv}")
        require_lt(area_plus_over_pi, ub, f"A(S_+)/pi < ub k={kv}")
        require_lt(ub, arb(4), f"ub < 4 k={kv}")
        # Also verify S_1, S_2 match the exact formulas in proof.md
        if kv == 0:
            require_eq(s_jet.c[1], fmpq_poly([fmpq(73, 28), fmpq(0, 1), fmpq(-219, 28)]), "S1 k=0")
            require_eq(
                s_jet.c[2],
                fmpq_poly([fmpq(-191441, 19208), fmpq(0, 1), fmpq(69819, 2401), fmpq(0, 1), fmpq(-127117, 2744)]),
                "S2 k=0",
            )
        else:
            require_eq(s_jet.c[1], fmpq_poly([fmpq(41, 80), fmpq(0, 1), fmpq(-123, 80)]), "S1 k=1")
            require_eq(
                s_jet.c[2],
                fmpq_poly([fmpq(39163, 128000), fmpq(0, 1), fmpq(-226107, 64000), fmpq(0, 1), fmpq(120023, 25600)]),
                "S2 k=1",
            )
        print(
            f"[PASS] Check 10 (kappa={kv}): eps=1/1000, delta_-={delta_m}, delta_+={delta_p}, "
            f"F[S_+] < 0 < F[S_-] on [-1,1], A(S_+)/pi < {area_over_pi_ub} < 4"
        )


def main() -> int:
    check_1_gnc()
    check_2_gauge_and_lightcone()
    check_3_kruskal()
    check_4_symbolic_a2()
    check_5_sos_and_table()
    check_6_explicit_coords()
    check_7_shear_restoration()
    check_8_printed_bnr()
    check_9_umbilic_sphere()
    check_10_finite_eps_barrier()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} checks)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
