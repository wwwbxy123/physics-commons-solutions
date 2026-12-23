#!/usr/bin/env python3
"""Standalone exact verification of algebraic, combinatorial, and inequality steps for PC-4691.

Scope:
  PC-4691 has no official checking program (expert verification). This script
  does NOT formalize the full analytic and topological proof in proof.md; it
  independently verifies, in exact integer, rational (fractions.Fraction), and
  multivariate polynomial arithmetic over Q (with zero floating-point values,
  zero external packages, and zero randomness), every explicit algebraic
  identity, numerical constant, combinatorial lemma, and matrix/norm bound
  used in proof.md:
    1. Basic bounds: averaging-index shift, disconnected-manifold metric,
       Fatou truncation inequality (Lemma 3.2), local bump and Franks' lemma
       constants (Lemma 4.1), and return-time threshold N_0 (Theorem 1.2).
    2. Explicit Whitney tiling of (-1, 1)^d (Lemma 4.2): symbolic gap and
       count identities for all m >= 0 and d >= 1, plus exhaustive exact
       checks in d = 1 (shells 0..6), d = 2 (shells 0..4), and d = 3
       (shells 0..2), including grid-cube neighbor witnesses and a sharpness
       check at eps = 1/2.
    3. Static clustering (Lemma 4.3), negative-weight simple-cycle extraction
       (Lemma 4.4), and end-to-end two-stage weighted closing combinatorics
       (Theorem 1.2): cascading merges (including R_1 >= R_2 with
       d_{alpha_1} < d_{alpha_2}), edge cases (N = 1, ell = 1, q = 1,
       u == w, Q_0 != T_0, boundary-point exclusion, c < 0 / 0 / > 0, M_0 = 0),
       an explicit 1D adversarial ramp where single-pair s-ordered selection
       has no valid pair (for closed balls of radius lam * |x_j - x_i| with
       lam in {1, 2}, hence any lam >= 1, around either endpoint, or for
       3-dilated intervals in (-1, 1)) while the two-stage algorithm succeeds,
       64 deterministic LCG-generated instances in d = 1 and d = 2, and
       negative-control rejections.
    4. Two-dimensional periodic-orbit sink-creation lemma (Proposition 5.1)
       and 2D cone-field persistence (Lemma 5.3): exact symbolic polynomial
       identities and exact rational matrix-product tests (with Pythagorean
       angles, n = 1, n = L, n > L, all sign combinations, both subcases).
    5. Two-dimensional curvature/distortion identities (Lemma 3.4), Lipschitz
       graph-transform constants for normally contracting circles in both
       orientable (sigma = +1) and twisted (sigma = -1) cases (Lemma 6.1),
       and homoclinic-shadowing period and Jacobian bounds (Section 7).

Usage:
  python3 -W error -I -B verify.py
  python3 -W error -I -B -O verify.py
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import sys

CHECK_COUNT = 0
ZERO = Fraction(0)
ONE = Fraction(1)


def require(cond: bool, msg: str) -> None:
    """Record and enforce an exact boolean condition without using assert."""
    global CHECK_COUNT
    if cond is not True:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def F(num: int, den: int = 1) -> Fraction:
    """Construct an exact Fraction from integers."""
    return Fraction(num, den)


# ---------------------------------------------------------------------------
# Exact sparse multivariate polynomial ring over Q
# ---------------------------------------------------------------------------

Monomial = tuple[tuple[str, int], ...]


class Poly:
    """Exact multivariate polynomial with Fraction coefficients."""

    __slots__ = ("terms",)

    def __init__(self, terms: dict[Monomial, Fraction] | None = None) -> None:
        cleaned: dict[Monomial, Fraction] = {}
        if terms:
            for mono, coeff in terms.items():
                if coeff != ZERO:
                    cleaned[mono] = coeff
        self.terms = cleaned

    @staticmethod
    def const(c: int | Fraction) -> Poly:
        fc = c if isinstance(c, Fraction) else Fraction(c)
        return Poly({(): fc}) if fc != ZERO else Poly()

    @staticmethod
    def var(name: str) -> Poly:
        return Poly({((name, 1),): ONE})

    @staticmethod
    def _coerce(other: Poly | int | Fraction) -> Poly:
        if isinstance(other, Poly):
            return other
        return Poly.const(other)

    def __add__(self, other: Poly | int | Fraction) -> Poly:
        o = Poly._coerce(other)
        out = dict(self.terms)
        for m, c in o.terms.items():
            nc = out.get(m, ZERO) + c
            if nc == ZERO:
                out.pop(m, None)
            else:
                out[m] = nc
        return Poly(out)

    def __radd__(self, other: int | Fraction) -> Poly:
        return self + other

    def __neg__(self) -> Poly:
        return Poly({m: -c for m, c in self.terms.items()})

    def __sub__(self, other: Poly | int | Fraction) -> Poly:
        return self + (-Poly._coerce(other))

    def __rsub__(self, other: int | Fraction) -> Poly:
        return Poly._coerce(other) - self

    def __mul__(self, other: Poly | int | Fraction) -> Poly:
        o = Poly._coerce(other)
        if not self.terms or not o.terms:
            return Poly()
        out: dict[Monomial, Fraction] = {}
        for m1, c1 in self.terms.items():
            for m2, c2 in o.terms.items():
                d: dict[str, int] = dict(m1)
                for v, e in m2:
                    d[v] = d.get(v, 0) + e
                nm: Monomial = tuple(sorted(d.items()))
                nc = out.get(nm, ZERO) + c1 * c2
                if nc == ZERO:
                    out.pop(nm, None)
                else:
                    out[nm] = nc
        return Poly(out)

    def __rmul__(self, other: int | Fraction) -> Poly:
        return self * other

    def __pow__(self, exp: int) -> Poly:
        if exp < 0:
            raise ValueError("Negative exponent in Poly")
        res = Poly.const(1)
        base = self
        e = exp
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    def subs(self, mapping: dict[str, Poly | int | Fraction]) -> Poly:
        res = Poly()
        for mono, coeff in self.terms.items():
            term = Poly.const(coeff)
            for v, e in mono:
                val = Poly._coerce(mapping[v]) if v in mapping else Poly.var(v)
                term = term * (val ** e)
            res = res + term
        return res

    def __eq__(self, other: object) -> bool:
        if isinstance(other, (Poly, int, Fraction)):
            return self.terms == Poly._coerce(other).terms
        return False


def pmat_mul(a: list[list[Poly]], b: list[list[Poly]]) -> list[list[Poly]]:
    return [
        [a[i][0] * b[0][j] + a[i][1] * b[1][j] for j in range(2)]
        for i in range(2)
    ]


def pmat_add(a: list[list[Poly]], b: list[list[Poly]]) -> list[list[Poly]]:
    return [[a[i][j] + b[i][j] for j in range(2)] for i in range(2)]


def pmat_sub(a: list[list[Poly]], b: list[list[Poly]]) -> list[list[Poly]]:
    return [[a[i][j] - b[i][j] for j in range(2)] for i in range(2)]


def pmat_det(a: list[list[Poly]]) -> Poly:
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def pmat_tr(a: list[list[Poly]]) -> Poly:
    return a[0][0] + a[1][1]


def pmat_frob_sq(a: list[list[Poly]]) -> Poly:
    return a[0][0] ** 2 + a[0][1] ** 2 + a[1][0] ** 2 + a[1][1] ** 2


Mat2 = tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]]


def mat_mul(a: Mat2, b: Mat2) -> Mat2:
    return (
        (a[0][0] * b[0][0] + a[0][1] * b[1][0], a[0][0] * b[0][1] + a[0][1] * b[1][1]),
        (a[1][0] * b[0][0] + a[1][1] * b[1][0], a[1][0] * b[0][1] + a[1][1] * b[1][1]),
    )


def mat_sub(a: Mat2, b: Mat2) -> Mat2:
    return (
        (a[0][0] - b[0][0], a[0][1] - b[0][1]),
        (a[1][0] - b[1][0], a[1][1] - b[1][1]),
    )


def mat_det(a: Mat2) -> Fraction:
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def mat_tr(a: Mat2) -> Fraction:
    return a[0][0] + a[1][1]


def mat_frob_sq(a: Mat2) -> Fraction:
    return a[0][0] ** 2 + a[0][1] ** 2 + a[1][0] ** 2 + a[1][1] ** 2


def mat_op_norm_sq_le(a: Mat2, bound_sq: Fraction) -> bool:
    """Exact test for ||A||_op^2 <= bound_sq on a 2x2 rational matrix.

    Since G = A^T A is symmetric PSD with eigenvalues 0 <= l1 <= l2,
    l2 <= b iff b >= 0, tr(G) <= 2b, and det(b I - G) = b^2 - b tr(G) + det(G) >= 0.
    """
    if bound_sq < ZERO:
        return False
    tr_g = mat_frob_sq(a)
    det_g = mat_det(a) ** 2
    return (tr_g <= 2 * bound_sq) and (bound_sq * bound_sq - bound_sq * tr_g + det_g >= ZERO)


def mat_spectral_radius_lt_one(a: Mat2) -> bool:
    """Exact Jury criterion for both roots of z^2 - t z + d = 0 to satisfy |z| < 1."""
    t = mat_tr(a)
    d = mat_det(a)
    return (abs(d) < ONE) and (abs(t) < ONE + d)


def floor_frac(x: Fraction) -> int:
    """Exact floor of a Fraction."""
    return x.numerator // x.denominator


# ---------------------------------------------------------------------------
# 1. Basic bounds, Fatou truncation, Lemma 4.1, and N_0
# ---------------------------------------------------------------------------


def check_basic_and_perturbation_bounds() -> None:
    start = CHECK_COUNT

    # Poly self-check
    x, y, z = Poly.var("x"), Poly.var("y"), Poly.var("z")
    require((x + y) * (x - y) == x ** 2 - y ** 2, "Poly diff of squares")
    require(x * (y + z) == x * y + x * z, "Poly distributivity")
    require((x + 1) ** 3 == x ** 3 + 3 * x ** 2 + 3 * x + 1, "Poly cube")

    # Averaging-index shift: k=0..N-1 vs k=1..N
    for n in (1, 2, 5, 17, 100):
        for a0, an in itertools.product((0, 1), repeat=2):
            require(abs(F(a0 - an, n)) <= F(1, n), "indicator shift bound")
        for p0, pn in itertools.product((-3, -1, 0, 2, 3), repeat=2):
            m_sup = max(abs(p0), abs(pn))
            require(abs(F(p0 - pn, n)) <= F(2 * m_sup, n), "continuous shift bound")

    # Disconnected-manifold metric triangle inequality
    # 3 components with diameters 2, 5/2, 1; D_0 = 1 + 5/2 = 7/2
    d0 = ONE + F(5, 2)
    pts = [
        (0, ZERO), (0, F(3, 4)), (0, F(2)),
        (1, ZERO), (1, F(1)), (1, F(5, 2)),
        (2, ZERO), (2, F(1)),
    ]

    def dist_disc(p: tuple[int, Fraction], q: tuple[int, Fraction]) -> Fraction:
        return abs(p[1] - q[1]) if p[0] == q[0] else d0

    for p, q, r in itertools.product(pts, repeat=3):
        require(dist_disc(p, q) <= dist_disc(p, r) + dist_disc(r, q), "disconnected triangle ineq")
        require((dist_disc(p, q) == ZERO) == (p == q), "disconnected metric definiteness")

    # Fatou truncation inequality in Lemma 3.2:
    # if a - b <= K and K >= 0, then max(a, -M) - max(b, -M) <= K.
    vals = [F(-10), F(-5), F(-3, 2), ZERO, F(1, 2), F(3), F(7)]
    for m_cut in (F(1), F(3), F(6)):
        for k_bound in (ZERO, F(1, 2), F(2), F(5)):
            for a in vals:
                for b in vals:
                    if a - b <= k_bound:
                        diff = max(a, -m_cut) - max(b, -m_cut)
                        require(diff <= k_bound, "Fatou truncation upper bound")
                        require(k_bound - diff >= ZERO, "Fatou integrand nonnegative")
    # Sharpness / negative control when a - b > K
    require(max(F(11, 10), F(-1)) - max(ZERO, F(-1)) > ONE, "Fatou truncation sharpness")

    # Symbolic chain-rule identity in Lemma 4.1:
    # A * H - B = A * (H - I) + (A - B)
    eye = [[Poly.const(1), Poly.const(0)], [Poly.const(0), Poly.const(1)]]
    pa = [[Poly.var(f"a{i}{j}") for j in range(2)] for i in range(2)]
    pb = [[Poly.var(f"b{i}{j}") for j in range(2)] for i in range(2)]
    ph = [[Poly.var(f"h{i}{j}") for j in range(2)] for i in range(2)]
    lhs = pmat_sub(pmat_mul(pa, ph), pb)
    rhs = pmat_add(pmat_mul(pa, pmat_sub(ph, eye)), pmat_sub(pa, pb))
    for i, j in itertools.product(range(2), repeat=2):
        require(lhs[i][j] == rhs[i][j], "Lemma 4.1 chain-rule identity")

    # Lemma 4.1(a) and (b) explicit constant bounds across rational parameter grid
    for rho in (F(1, 100), F(1, 2), F(5)):
        for c_m in (ONE, F(3, 2), F(10)):
            for c_beta in (F(2), F(7, 2), F(12)):
                for r1 in (F(1, 10), F(3, 4)):
                    sigma_star = F(1, 2) * min(F(1, 2), rho / (c_m * c_m))
                    lam = max(F(2), 2 * c_beta / sigma_star)
                    delta0 = min(sigma_star / 2, r1 / lam)
                    require(sigma_star > ZERO, "sigma_star > 0")
                    require(lam > ONE, "lambda > 1")
                    require(delta0 > ZERO, "delta0 > 0")
                    # (a) Elementary perturbation for 0 < d_uv < delta0
                    for frac in (F(1, 100), F(1, 2), F(99, 100)):
                        d_uv = frac * delta0
                        rad = lam * d_uv
                        s0 = d_uv
                        s1 = c_beta * d_uv / rad
                        require(rad < r1, "R < r1")
                        require(s0 + s1 <= sigma_star, "s0 + s1 <= sigma_star")
                        require(s1 < F(1, 2), "s1 < 1/2")
                        require(c_m * s0 < rho, "C0 bound < rho")
                        require(c_m * c_m * (s0 + s1) < rho, "C1 bound < rho")
                    # (b) Franks' lemma
                    for k_inv in (F(1, 2), ONE, F(7)):
                        eta_f = sigma_star / ((2 + c_beta) * k_inv)
                        q_norm = k_inv * eta_f
                        s0 = q_norm
                        s1 = (1 + c_beta) * q_norm
                        require(eta_f > ZERO, "eta_F > 0")
                        require(s0 + s1 == sigma_star, "Franks s0 + s1 == sigma_star")
                        require(s1 < F(1, 2), "Franks s1 < 1/2")
                        require(c_m * s0 < rho, "Franks C0 < rho")
                        require(c_m * c_m * (s0 + s1) < rho, "Franks C1 < rho")

    # Return-time threshold N_0 = max(N, floor(4 N M_0 / delta) + 1)
    for n_step in (1, 2, 5, 13):
        for m0 in (ZERO, F(1, 4), ONE, F(7, 3)):
            for delta in (F(1, 10), F(1, 2), ONE, F(4)):
                n0 = max(n_step, floor_frac(4 * n_step * m0 / delta) + 1)
                require(n0 >= n_step, "N_0 >= N")
                require(F(n0) > 4 * n_step * m0 / delta, "N_0 > 4 N M_0 / delta")
                require(delta / 2 + 2 * n_step * m0 / n0 < delta, "Jacobian slack < delta")

    print(f"[PASS] 1. Basic, truncation, and Lemma 4.1 bounds: {CHECK_COUNT - start} checks")


# ---------------------------------------------------------------------------
# 2. Explicit Whitney tiling of (-1, 1)^d (Lemma 4.2)
# ---------------------------------------------------------------------------

# Integer-scaled tile: (shell m, lo tuple, hi tuple) where coordinates are
# multiplied by SCALE = 8 * 3 * 2^max_m so 1/8 of s_m is always an exact int.
IntTile = tuple[int, tuple[int, ...], tuple[int, ...]]


def build_whitney_tiles(dim: int, max_m: int) -> tuple[int, list[IntTile]]:
    """Build Whitney tiles of shells 0..max_m in exact integer units.

    Unit 1 in R^d corresponds to scale = 8 * 3 * 2^max_m.
    Then s_m = (2/3) * 2^{-m} corresponds to 16 * 2^{max_m - m},
    so s_m / 8 = 2 * 2^{max_m - m} is an exact integer, and
    s_{m+1} = 8 * 2^{max_m - m} is also an exact integer.
    """
    scale = 24 * (1 << max_m)
    tiles: list[IntTile] = []
    # Shell 0: T_0 = [-1/3, 1/3]^d
    r0 = scale // 3
    tiles.append((0, (-r0,) * dim, (r0,) * dim))
    for m in range(1, max_m + 1):
        sm = 16 * (1 << (max_m - m))
        qm = 3 * (1 << (m - 1)) - 1
        for ks in itertools.product(range(-qm, qm), repeat=dim):
            if any(k == -qm or k == qm - 1 for k in ks):
                lo = tuple(k * sm for k in ks)
                hi = tuple((k + 1) * sm for k in ks)
                tiles.append((m, lo, hi))
    return scale, tiles


def boxes_intersect(
    lo1: tuple[int, ...], hi1: tuple[int, ...],
    lo2: tuple[int, ...], hi2: tuple[int, ...],
    pad1: int = 0, pad2: int = 0,
) -> bool:
    for a1, b1, a2, b2 in zip(lo1, hi1, lo2, hi2):
        if b1 + pad1 < a2 - pad2 or b2 + pad2 < a1 - pad1:
            return False
    return True


def boxes_int_intersect(
    lo1: tuple[int, ...], hi1: tuple[int, ...],
    lo2: tuple[int, ...], hi2: tuple[int, ...],
) -> bool:
    for a1, b1, a2, b2 in zip(lo1, hi1, lo2, hi2):
        if b1 <= a2 or b2 <= a1:
            return False
    return True


def check_whitney_tiling() -> None:
    start = CHECK_COUNT

    # Symbolic identities in s = s_m > 0 (so r_m = 1 - s, s_{m+1} = s/2, s_{m+2} = s/4)
    s = Poly.var("s")
    r_m = 1 - s
    r_mp1 = 1 - F(1, 2) * s
    s_mp2 = F(1, 4) * s
    require(r_m + s == 1, "3Q outer bound r_m + s_m = 1")
    require(r_m + F(1, 8) * s == 1 - F(7, 8) * s, "(5/4)Q outer bound")
    require(r_mp1 - F(1, 8) * s_mp2 == r_m + F(15, 32) * s, "shell m+2 inner bound")
    require((r_mp1 - F(1, 8) * s_mp2) - (r_m + F(1, 8) * s) == F(11, 32) * s, "shell gap 11/32")
    # Adjacent-shell disjoint gap in sp = s_{m'} (with s_m <= 2 sp)
    sp = Poly.var("sp")
    require(sp - F(1, 8) * (2 * sp + sp) == F(5, 8) * sp, "adjacent-shell gap 5/8")
    require(sp - F(1, 8) * (sp + sp) == F(3, 4) * sp, "same-shell gap 3/4")

    # Exact rational formulas for r_m, s_m, q_m, and shell counts/volumes
    for m in range(0, 15):
        sm = F(2, 3 * (1 << m))
        rm = ONE - sm
        if m == 0:
            require(rm == F(1, 3) and sm == F(2, 3), "m=0 values")
            require(rm == F(2, 3 * 2), "r_0 == s_1")
        else:
            qm = 3 * (1 << (m - 1)) - 1
            rm_prev = ONE - F(2, 3 * (1 << (m - 1)))
            require(qm >= 2, "q_m >= 2")
            require(rm == qm * sm, "r_m = q_m s_m")
            require(rm_prev == (qm - 1) * sm, "r_{m-1} = (q_m - 1) s_m")

    for d in range(1, 21):
        sharp = (4 ** d) - (2 ** d) + 1
        require(1 <= sharp <= 4 ** d, "4^d - 2^d + 1 <= 4^d")
        if d <= 5:
            vol = F(2, 3) ** d
            for m in range(1, 7):
                sm = F(2, 3 * (1 << m))
                rm = ONE - sm
                qm = 3 * (1 << (m - 1)) - 1
                cnt = (2 * qm) ** d - (2 * (qm - 1)) ** d
                vol += cnt * (sm ** d)
                require(vol == (2 * rm) ** d, f"telescoping volume d={d} m={m}")

    # Exhaustive exact checks for (d, max_m) in {(1, 6), (2, 4), (3, 2)}
    for dim, max_m in ((1, 6), (2, 4), (3, 2)):
        scale, tiles = build_whitney_tiles(dim, max_m)
        r_max = scale - 16
        total_vol = 0
        pads = [16 * (1 << (max_m - m)) // 8 for m, _, _ in tiles]
        sides = [16 * (1 << (max_m - m)) for m, _, _ in tiles]
        for idx, (m, lo, hi) in enumerate(tiles):
            sm = sides[idx]
            pad = pads[idx]
            grid = 16 * (1 << (max_m - max(m, 1)))
            for a, b in zip(lo, hi):
                require(b - a == sm, "tile side length")
                require(a % grid == 0 and b % grid == 0, "tile vertex on s_{max(m,1)} grid")
                # 3Q subset [-1, 1]^d (outward expansion by s_m)
                require(-scale <= a - sm and b + sm <= scale, "3Q subset [-1,1]^d")
                # (5/4)Q subset (-1, 1)^d (outward expansion by s_m / 8)
                require(-scale < a - pad and b + pad < scale, "(5/4)Q subset (-1,1)^d")
            # Shell annulus containment
            rm = scale - sm
            require(all(-rm <= a and b <= rm for a, b in zip(lo, hi)), "Q subset [-r_m, r_m]^d")
            if m >= 1:
                rm_prev = scale - 2 * sm
                require(any(a >= rm_prev or b <= -rm_prev for a, b in zip(lo, hi)),
                        "Q outside (-r_{m-1}, r_{m-1})^d")
            total_vol += sm ** dim
        require(total_vol == (2 * r_max) ** dim, f"exact total volume d={dim}")

        n_tiles = len(tiles)
        deg = [0] * n_tiles
        pair_ok = True
        pair_count = 0
        for i in range(n_tiles):
            mi, loi, hii = tiles[i]
            pi = pads[i]
            deg[i] += 1
            for j in range(i + 1, n_tiles):
                mj, loj, hij = tiles[j]
                pj = pads[j]
                pair_count += 1
                if boxes_int_intersect(loi, hii, loj, hij):
                    pair_ok = False
                    break
                adj = boxes_intersect(loi, hii, loj, hij)
                dil = boxes_intersect(loi, hii, loj, hij, pi, pj)
                if adj != dil:
                    pair_ok = False
                    break
                if adj:
                    if abs(mi - mj) > 1:
                        pair_ok = False
                        break
                    deg[i] += 1
                    deg[j] += 1
            if not pair_ok:
                break
        require(pair_ok, f"all {pair_count} tile pairs valid for d={dim}, max_m={max_m}")
        sharp = (4 ** dim) - (2 ** dim) + 1
        require(deg[0] == sharp, f"T_0 attains exact neighbor count {sharp} in d={dim}")
        require(max(deg) == sharp and max(deg) <= 4 ** dim, f"max neighbor count in d={dim}")

        # Verify explicit s_{m+1}-grid-cube witness R(Q') subset 2Q \ int(Q) for d <= 2
        if dim <= 2:
            for i, (mi, loi, hii) in enumerate(tiles):
                g = sides[i] // 2  # s_{m+1}
                q2_lo = tuple(a - g for a in loi)
                q2_hi = tuple(b + g for b in hii)
                witnesses: set[tuple[int, ...]] = set()
                for j, (mj, loj, hij) in enumerate(tiles):
                    if i == j or not boxes_intersect(loi, hii, loj, hij):
                        continue
                    # Pick a common point (lowest corner of intersection)
                    pt = tuple(max(a1, a2) for a1, a2 in zip(loi, loj))
                    # Pick an s_{m+1}-grid cube inside Q' containing pt
                    r_lo = tuple(
                        (p - g if p == b2 else (p // g) * g)
                        for p, b2 in zip(pt, hij)
                    )
                    r_hi = tuple(a + g for a in r_lo)
                    require(all(a % g == 0 for a in r_lo), "witness on s_{m+1} grid")
                    require(all(a2 <= ra and rb <= b2 for a2, b2, ra, rb in zip(loj, hij, r_lo, r_hi)),
                            "witness inside Q'")
                    require(all(qa <= ra and rb <= qb for qa, qb, ra, rb in zip(q2_lo, q2_hi, r_lo, r_hi)),
                            "witness inside 2Q")
                    require(not boxes_int_intersect(r_lo, r_hi, loi, hii),
                            "witness disjoint from int(Q)")
                    require(r_lo not in witnesses, "witnesses pairwise distinct")
                    witnesses.add(r_lo)
                require(len(witnesses) <= (4 ** dim) - (2 ** dim), "witness count bound")

    # Check d = 2, max_m = 3: every s_3-grid cube midpoint in [-r_3, r_3]^2 lies in
    # a unique tile, and every point of int(T_0) meets only T_0.
    scale2, tiles2 = build_whitney_tiles(2, 3)
    s3 = 16
    r3 = scale2 - s3
    r0_2 = scale2 // 3
    covered_ok = True
    for gx in range(-r3, r3, s3):
        for gy in range(-r3, r3, s3):
            mx, my = gx + s3 // 2, gy + s3 // 2
            hits = [
                idx for idx, (_, lo, hi) in enumerate(tiles2)
                if lo[0] <= mx <= hi[0] and lo[1] <= my <= hi[1]
            ]
            if len(hits) != 1:
                covered_ok = False
                break
            if -r0_2 < mx < r0_2 and -r0_2 < my < r0_2 and hits[0] != 0:
                covered_ok = False
                break
    require(covered_ok, "d=2 exact midpoint coverage and unique T_0 interior")

    # Sharpness / non-vacuity: for eps = 1/2 (dilation 2, pad = s_m / 2),
    # two disjoint tiles in shell 1 of d = 2 intersect after dilation.
    _, t2_1 = build_whitney_tiles(2, 1)
    found_overlap = False
    for i in range(len(t2_1)):
        mi, loi, hii = t2_1[i]
        pi = (hii[0] - loi[0]) // 2
        for j in range(i + 1, len(t2_1)):
            mj, loj, hij = t2_1[j]
            pj = (hij[0] - loj[0]) // 2
            if not boxes_intersect(loi, hii, loj, hij) and boxes_intersect(loi, hii, loj, hij, pi, pj):
                found_overlap = True
                break
        if found_overlap:
            break
    require(found_overlap, "eps=1/2 causes disjoint tiles to overlap after dilation")

    print(f"[PASS] 2. Whitney tiling (Lemma 4.2): {CHECK_COUNT - start} checks")


# ---------------------------------------------------------------------------
# 3. Static clustering, negative-weight simple cycle, and weighted closing
# ---------------------------------------------------------------------------

Point = tuple[Fraction, ...]
TileKey = tuple[int, tuple[int, ...]]


def linf_dist(p: Point, q: Point) -> Fraction:
    return max(abs(a - b) for a, b in zip(p, q))


def assign_whitney_tile(pt: Point) -> tuple[TileKey, Point, Point, Fraction]:
    """Assign a point in (-1, 1)^d to a unique Whitney tile (smallest shell m, T_0 first; floor tie-break on shared interior grid faces)."""
    dim = len(pt)
    norm = max(abs(c) for c in pt)
    if norm >= ONE:
        raise ValueError("Point outside (-1, 1)^d")
    if norm <= F(1, 3):
        return (0, (0,) * dim), (F(-1, 3),) * dim, (F(1, 3),) * dim, F(2, 3)
    m = 1
    while ONE - F(2, 3 * (1 << m)) < norm:
        m += 1
    sm = F(2, 3 * (1 << m))
    qm = 3 * (1 << (m - 1)) - 1
    rm_prev = (qm - 1) * sm
    ks: list[int] = []
    for c in pt:
        if c > rm_prev:
            k = qm - 1
        elif c < -rm_prev:
            k = -qm
        else:
            k = floor_frac(c / sm)
            if k >= qm:
                k = qm - 1
            if k < -qm:
                k = -qm
        ks.append(k)
    key = (m, tuple(ks))
    lo = tuple(k * sm for k in ks)
    hi = tuple((k + 1) * sm for k in ks)
    return key, lo, hi, sm


def static_cluster(
    u_pts: list[Point],
    v_pts: list[Point],
    d_vals: list[Fraction],
    box_lo: list[Point],
    box_hi: list[Point],
    lam: Fraction,
    eta: Fraction,
    k_d: int,
) -> tuple[list[tuple[list[int], int, Point, Fraction]], int]:
    """Run Lemma 4.3 static clustering in (R^d, l_inf), checking invariants at every step.

    Here box_lo[n], box_hi[n] represent (1 + 2*eps) Q_n (inside (-1, 1)^d), and
    d_vals[n] is the l_inf distance from (1 + eps) Q_n to the complement of (1 + 2*eps) Q_n.
    """
    ell = len(u_pts)
    clusters: list[tuple[list[int], int, Point, Fraction]] = []
    for n in range(ell):
        r = lam * eta * d_vals[n]
        require(d_vals[n] > ZERO, "d_{n,t} > 0")
        require(linf_dist(u_pts[n], v_pts[n]) <= (eta / 2) * d_vals[n], "step <= (eta/2) d_{n,t}")
        clusters.append(([n], n, u_pts[n], r))

    def verify_inv(cl: tuple[list[int], int, Point, Fraction]) -> None:
        members, alpha, center, rad = cl
        require(alpha in members and center == u_pts[alpha], "inv (i) anchor")
        require(1 <= len(members) <= k_d, f"inv (i) |E|={len(members)} <= {k_d}")
        cap = ((9 * lam) ** (len(members) - 1)) * lam * eta * d_vals[alpha]
        require(ZERO < rad <= cap, "inv (ii) radius bound")
        require(rad <= d_vals[alpha] / 18 and rad < d_vals[alpha], "inv (iii) rad <= d/18")
        for ci, a, b in zip(center, box_lo[alpha], box_hi[alpha]):
            require(a <= ci - rad and ci + rad <= b, "inv (iii) ball in (1+2eps)Q_alpha")
            require(F(-1) < ci - rad and ci + rad < ONE, "inv (iii) ball in (-1,1)^d")
        for n1 in members:
            for n2 in members:
                u = u_pts[n1]
                v = v_pts[n2]
                du = linf_dist(center, u)
                dv = linf_dist(center, v)
                duv = linf_dist(u, v)
                require(du < rad and dv < rad, "inv (iv) points in B(c, R)")
                require(du + lam * duv < rad, "inv (iv) closed jump ball in B(c, R)")

    for cl in clusters:
        verify_inv(cl)

    merges = 0
    while True:
        found: tuple[int, int] | None = None
        for i in range(len(clusters)):
            for j in range(i + 1, len(clusters)):
                _, _, c1, r1 = clusters[i]
                _, _, c2, r2 = clusters[j]
                if linf_dist(c1, c2) <= r1 + r2:
                    found = (i, j)
                    break
            if found is not None:
                break
        if found is None:
            break
        i, j = found
        cl1, cl2 = clusters[i], clusters[j]
        if cl1[3] < cl2[3]:
            cl1, cl2 = cl2, cl1
        e1, a1, c1, r1 = cl1
        e2, _, _, r2 = cl2
        require(r1 >= r2, "merge order R1 >= R2")
        r_new = 9 * lam * r1
        merged = (e1 + e2, a1, c1, r_new)
        verify_inv(merged)
        clusters = [cl for idx, cl in enumerate(clusters) if idx != i and idx != j]
        clusters.append(merged)
        merges += 1

    # Check partition and pairwise disjoint closed balls
    seen = sorted(n for cl in clusters for n in cl[0])
    require(seen == list(range(ell)), "clusters partition {0,..,ell-1}")
    for i in range(len(clusters)):
        for j in range(i + 1, len(clusters)):
            _, _, c1, r1 = clusters[i]
            _, _, c2, r2 = clusters[j]
            require(linf_dist(c1, c2) > r1 + r2, "final closed balls disjoint")
    return clusters, merges


def extract_negative_simple_cycle(
    edges: list[tuple[object, object, Fraction, object]],
) -> list[tuple[object, object, Fraction, object]]:
    """Given a closed walk of edges (u, v, weight, label) with total weight < 0,
    return a vertex-simple closed walk of total weight < 0 (Lemma 4.4)."""
    if not edges:
        raise ValueError("Empty walk")
    for i in range(len(edges)):
        if edges[i][1] != edges[(i + 1) % len(edges)][0]:
            raise ValueError("Walk is not closed/contiguous")
    if sum((e[2] for e in edges), ZERO) >= ZERO:
        raise ValueError("Walk does not have strictly negative weight")

    cur = list(edges)
    while True:
        first_pos: dict[object, int] = {}
        split: tuple[int, int] | None = None
        for idx, e in enumerate(cur):
            u = e[0]
            if u in first_pos:
                split = (first_pos[u], idx)
                break
            first_pos[u] = idx
        if split is None:
            return cur
        i, j = split
        sub = cur[i:j]
        rem = cur[:i] + cur[j:]
        w_sub = sum((e[2] for e in sub), ZERO)
        w_rem = sum((e[2] for e in rem), ZERO)
        require(w_sub + w_rem == sum((e[2] for e in cur), ZERO), "cycle split weight sum")
        if w_sub < ZERO:
            cur = sub
        else:
            require(w_rem < ZERO, "remaining subwalk strictly negative")
            cur = rem


def run_weighted_closing_instance(
    dim: int,
    n_levels: int,
    lam: Fraction,
    c_val: Fraction,
    delta: Fraction,
    m0: Fraction,
    visit_pts: list[Point],
    gaps: list[int],
    excursion_log_j: list[list[Fraction]],
    perturbed_log_j_val: Fraction,
    force_shared_chain: bool = False,
) -> tuple[int, int, int, Fraction, int]:
    """Execute both selections, clustering, orbit trace, and exact Jacobian check.

    Note: for testing with small N, intermediate chains (a^n_t)_{t=0..N} are
    placed in (1+eps)Q_n with step <= (eta/2) d_{n,t} (modelling the output of
    Bonatti-Crovisier Proposition A.3 at each level t).
    """
    k_d = 4 ** dim
    eta = F(1, 2) / ((9 * lam) ** (k_d + 1))
    n0 = max(n_levels, floor_frac(4 * n_levels * m0 / delta) + 1)
    m_visits = len(gaps)
    require(len(visit_pts) == m_visits + 1 and m_visits >= 1, "visit count")
    require(abs(perturbed_log_j_val) <= m0, "|log J_g| <= M_0")

    # Build visit times and weights
    times = [0]
    for g in gaps:
        require(g > n0, "return gap > N_0")
        times.append(times[-1] + g)

    tile_info = [assign_whitney_tile(p) for p in visit_pts]
    require(tile_info[0][0] == (0, (0,) * dim), "first visit in T_0")
    require(tile_info[-1][0] == (0, (0,) * dim), "last visit in T_0")
    require(max(abs(x) for x in visit_pts[0]) < F(1, 3), "first visit in int(T_0)")
    require(max(abs(x) for x in visit_pts[-1]) < F(1, 3), "last visit in int(T_0)")

    weights: list[Fraction] = []
    for j in range(m_visits):
        lj = excursion_log_j[j]
        require(len(lj) == gaps[j], "log J length matches gap")
        for val in lj:
            require(abs(val) <= m0, "|log J_f| <= M_0")
        wj = sum(lj, ZERO) - (c_val + delta / 2) * gaps[j]
        weights.append(wj)
    require(sum(weights, ZERO) < ZERO, "s(b) < s(a)")

    # First selection on G_1
    g1_walk = [
        (tile_info[j][0], tile_info[j + 1][0], weights[j], j)
        for j in range(m_visits)
    ]
    g1_cyc = extract_negative_simple_cycle(g1_walk)
    ell = len(g1_cyc)
    v_idx = [int(e[3]) for e in g1_cyc]
    q_keys = [e[0] for e in g1_cyc]
    require(len(set(q_keys)) == ell, "G_1 cycle tiles distinct")
    require(sum((weights[v] for v in v_idx), ZERO) < ZERO, "G_1 cycle weight < 0")

    q_lo: list[Point] = []
    q_hi: list[Point] = []
    q_sm: list[Fraction] = []
    for n in range(ell):
        key_y, lo, hi, sm = tile_info[v_idx[n]]
        key_x, _, _, _ = tile_info[v_idx[(n - 1) % ell] + 1]
        require(key_x == key_y == q_keys[n], "x_n and y_n share tile Q_n")
        q_lo.append(lo)
        q_hi.append(hi)
        q_sm.append(sm)

    # For each tile Q_n, (1+eps)Q_n has pad sm/16, (1+2eps)Q_n has pad sm/8,
    # so l_inf distance between them is sm/16.
    d_vals = [sm / 16 for sm in q_sm]
    box_lo = [tuple(a - sm / 8 for a in lo) for lo, sm in zip(q_lo, q_sm)]
    box_hi = [tuple(b + sm / 8 for b in hi) for hi, sm in zip(q_hi, q_sm)]

    # Build level-t points (u_{n,t}, v_{n,t}) in (1+eps)Q_n with step <= (eta/2) d_n.
    # When force_shared_chain is True, clamp toward (1/3, ..., 1/3) so adjacent
    # tiles sharing that boundary/corner collide and force real cluster merges.
    partitions: list[list[tuple[list[int], int, Point, Fraction]]] = []
    cluster_of: list[dict[int, int]] = []
    u_all: list[list[Point]] = []
    v_all: list[list[Point]] = []
    total_merges = 0
    for t in range(n_levels):
        u_t: list[Point] = []
        v_t: list[Point] = []
        for n in range(ell):
            lo, hi, sm = q_lo[n], q_hi[n], q_sm[n]
            if force_shared_chain and (t % 2 == 0):
                target = F(1, 3)
                u = tuple(min(max(target, a), b) for a, b in zip(lo, hi))
            elif force_shared_chain:
                target = F(2, 3)
                u = tuple(min(max(target, a), b) for a, b in zip(lo, hi))
            else:
                u = tuple((a + b) / 2 for a, b in zip(lo, hi))
            step = (eta / 4) * d_vals[n] if (n + t) % 3 != 0 else ZERO
            v = tuple(c + step for c in u)
            # Confirm u, v in (1+eps)Q_n
            for ci, vi, a, b in zip(u, v, lo, hi):
                require(a - sm / 16 <= ci <= b + sm / 16, "u in (1+eps)Q_n")
                require(a - sm / 16 <= vi <= b + sm / 16, "v in (1+eps)Q_n")
            u_t.append(u)
            v_t.append(v)
        cls, m_cnt = static_cluster(u_t, v_t, d_vals, box_lo, box_hi, lam, eta, k_d)
        total_merges += m_cnt
        cmap: dict[int, int] = {}
        for cid, cl in enumerate(cls):
            for n in cl[0]:
                cmap[n] = cid
        partitions.append(cls)
        cluster_of.append(cmap)
        u_all.append(u_t)
        v_all.append(v_t)

    # Second selection on N-partite G_2
    g2_walk: list[tuple[object, object, Fraction, object]] = []
    for n in range(ell):
        for t in range(n_levels - 1):
            g2_walk.append(((t, cluster_of[t][n]), (t + 1, cluster_of[t + 1][n]), ZERO, (n, t)))
        g2_walk.append((
            (n_levels - 1, cluster_of[n_levels - 1][n]),
            (0, cluster_of[0][(n + 1) % ell]),
            weights[v_idx[n]],
            (n, n_levels - 1),
        ))
    g2_cyc = extract_negative_simple_cycle(g2_walk)
    require(len(g2_cyc) % n_levels == 0 and len(g2_cyc) >= n_levels, "G_2 length multiple of N")
    # Rotate to start at level t = 0
    rot = next(i for i, e in enumerate(g2_cyc) if e[0][0] == 0)  # type: ignore[index]
    g2_cyc = g2_cyc[rot:] + g2_cyc[:rot]
    s_len = len(g2_cyc) // n_levels
    require(len({e[0] for e in g2_cyc}) == s_len * n_levels, "G_2 cycle vertex-simple")

    m_rt: list[list[int]] = []
    for r in range(s_len):
        row: list[int] = []
        for t in range(n_levels):
            n_lbl, t_lbl = g2_cyc[r * n_levels + t][3]  # type: ignore[misc]
            require(t_lbl == t, "G_2 level ordering")
            row.append(int(n_lbl))
        m_rt.append(row)

    # Verify pairwise disjoint support balls at each level and trace symbolic g-orbit
    j_r = [v_idx[m_rt[r][n_levels - 1]] for r in range(s_len)]
    require(len(set(j_r)) == s_len, "selected excursions pairwise distinct")
    require(sum((weights[j] for j in j_r), ZERO) < ZERO, "G_2 cycle weight < 0")

    for t in range(n_levels):
        balls: list[tuple[Point, Fraction]] = []
        for r in range(s_len):
            n_out = m_rt[r][t]
            n_in = m_rt[r][t - 1] if t >= 1 else (m_rt[(r - 1) % s_len][n_levels - 1] + 1) % ell
            cid = cluster_of[t][n_out]
            require(cluster_of[t][n_in] == cid, "n_in and n_out in same cluster")
            u = u_all[t][n_in]
            w = v_all[t][n_out]
            rad = lam * linf_dist(u, w)
            _, _, ce, re_ = partitions[t][cid]
            require(linf_dist(ce, u) + rad < re_, "support ball strictly inside B_E")
            balls.append((u, rad))
        for i in range(len(balls)):
            for j in range(i + 1, len(balls)):
                require(linf_dist(balls[i][0], balls[j][0]) > balls[i][1] + balls[j][1],
                        "perturbation support balls pairwise disjoint")

    # Trace symbolic orbit states from z_0 through T steps
    # State labels: ("a", t, n) represents f^t(a^n_t); ("y", tau) represents f^tau(y).
    visit_set = set(times)
    state: tuple[object, ...] = ("y", times[j_r[-1] + 1])
    start_state = state
    total_t = 0
    total_log_j = ZERO
    for r in range(s_len):
        n_in0 = (m_rt[(r - 1) % s_len][n_levels - 1] + 1) % ell
        # Identify x_{n_in0} = f^{t_{j_{r-1}+1}}(y) = a^{n_in0}_0
        require(state == ("y", times[v_idx[(n_in0 - 1) % ell] + 1]), "entry state matches x_{n_in0}")
        state = ("a", 0, n_in0)
        for t in range(n_levels):
            n_out = m_rt[r][t]
            n_in = m_rt[r][t - 1] if t >= 1 else n_in0
            require(state == ("a", t, n_in), "in-box state match")
            state = ("a", t + 1, n_out)
            total_log_j += perturbed_log_j_val
            total_t += 1
        # Identify f^N(a^{m_{r, N-1}}_N) = f^N(y_{m_{r, N-1}}) = f^{t_{j_r} + N}(y)
        jr = j_r[r]
        require(state == ("a", n_levels, m_rt[r][n_levels - 1]), "exit state matches a_N")
        state = ("y", times[jr] + n_levels)
        for k in range(n_levels, gaps[jr]):
            tau = times[jr] + k
            require(state == ("y", tau), "free-flight state match")
            for t in range(n_levels):
                require(times[jr] < tau - t < times[jr + 1], "tau - t strictly between visits")
                require((tau - t) not in visit_set, "free-flight avoids box iterates")
            state = ("y", tau + 1)
            total_log_j += excursion_log_j[jr][k]
            total_t += 1
    require(state == start_state, "g^T(z_0) == z_0")
    require(total_t > s_len * n0, "T > s * N_0")
    avg = total_log_j / total_t
    require(avg < c_val + delta, "average log Jacobian < c + delta")
    return ell, s_len, total_t, avg, total_merges


def check_clustering_and_weighted_closing() -> None:
    start = CHECK_COUNT

    # Symbolic clustering inequalities: lam = 1 + u (u > 0)
    u = Poly.var("u")
    lam_p = 1 + u
    require(9 * lam_p - (3 + 6 * lam_p) == 3 * u, "3 + 6 lam < 9 lam for lam > 1")
    for lam in (F(3, 2), F(2), F(5), F(17, 3)):
        for k_d in (1, 4, 16, 64):
            eta = F(1, 2) / ((9 * lam) ** (k_d + 1))
            require(ZERO < eta < ONE, "0 < eta < 1")
            require(((9 * lam) ** k_d) * lam * eta == F(1, 18), "worst-case merge ratio == 1/18")
            require(lam * (eta / 2) == F(1, 2) * (lam * eta), "singleton half-radius")

    # Asymmetric cascading merge test: R_1 >= R_2 even though d_{alpha_1} < d_{alpha_2}.
    # In d = 2, four tiles meet at corner (1/3, 1/3): T_0 (d = 1/24) and three
    # shell-1 tiles (d = 1/48). Merging two shell-1 tiles first increases R to
    # 9 * lam * lam * eta * (1/48) > lam * eta * (1/24), so the subsequent merge
    # with T_0 keeps the shell-1 anchor with d = 1/48 < d_{T_0} = 1/24.
    lam = F(2)
    k_d2 = 16
    eta2 = F(1, 2) / ((9 * lam) ** (k_d2 + 1))
    d_big = F(1, 24)
    d_small = F(1, 48)
    r_small = lam * eta2 * d_small
    r_big = lam * eta2 * d_big
    require(9 * lam * r_small > r_big and d_small < d_big, "asymmetric R_1 > R_2, d_1 < d_2")
    # Put 0, 1 (shell-1) at (1/3, 1/3); put 2 (T_0) at (1/3 - 5*r_small, 1/3) so
    # 0 and 1 merge first (distance 0), while 2 is outside r_small + r_big = 3*r_small
    # yet inside 18*r_small. Put 3 (shell-1) at (1/3 + 100*r_small, 1/3) to merge third.
    u_asym = [
        (F(1, 3), F(1, 3)),
        (F(1, 3), F(1, 3)),
        (F(1, 3) - 5 * r_small, F(1, 3)),
        (F(1, 3) + 100 * r_small, F(1, 3)),
    ]
    v_asym = [
        (p[0] + (eta2 / 2) * dv, p[1])
        for p, dv in zip(u_asym, [d_small, d_small, d_big, d_small])
    ]
    blo_asym = [
        (F(1, 3) - F(1, 24), F(1, 3) - F(1, 24)),
        (F(1, 3) - F(1, 24), ZERO - F(1, 24)),
        (F(-1, 3) - F(1, 12), F(-1, 3) - F(1, 12)),
        (ZERO - F(1, 24), F(1, 3) - F(1, 24)),
    ]
    bhi_asym = [
        (F(2, 3) + F(1, 24), F(2, 3) + F(1, 24)),
        (F(2, 3) + F(1, 24), F(1, 3) + F(1, 24)),
        (F(1, 3) + F(1, 12), F(1, 3) + F(1, 12)),
        (F(1, 3) + F(1, 24), F(2, 3) + F(1, 24)),
    ]
    cls_a, m_a = static_cluster(
        u_asym, v_asym, [d_small, d_small, d_big, d_small],
        blo_asym, bhi_asym, lam, eta2, k_d2,
    )
    require(len(cls_a) == 1 and m_a == 3 and cls_a[0][1] == 0,
            "asymmetric 4-tile cascade kept smaller-d anchor 0")

    # Negative control: too-large eta violates static_cluster invariant
    bad_raised = False
    try:
        static_cluster(
            u_asym[:2],
            [(F(1, 3), F(1, 3)), (F(1, 3), F(1, 3))],
            [d_small, d_small], blo_asym[:2], bhi_asym[:2],
            lam, F(1, 4), k_d2,
        )
    except RuntimeError:
        bad_raised = True
    require(bad_raised, "too-large eta rejected as expected")

    # Negative control: zero-weight and positive-weight closed walks rejected
    for bad_w in (ZERO, F(1, 100)):
        rejected = False
        try:
            extract_negative_simple_cycle([("A", "B", F(-1), 0), ("B", "A", ONE + bad_w, 1)])
        except ValueError:
            rejected = True
        require(rejected, f"nonnegative-weight walk ({bad_w}) rejected as expected")

    # Boundary-point exclusion: points on partial (-1, 1)^d are outside the open
    # box (rejected by assign_whitney_tile) and strictly outside every closed
    # cluster ball (since inv (iii) checks -1 < c_i - R and c_i + R < 1).
    for bpt in ((ONE,), (F(-1),), (ONE, ZERO), (F(1, 2), F(-1))):
        b_rej = False
        try:
            assign_whitney_tile(bpt)
        except ValueError:
            b_rej = True
        require(b_rej, f"boundary point {bpt} excluded from (-1, 1)^d")

    # Explicit 1D adversarial ramp where single-pair s-ordered selection has no valid pair.
    # Take x_left  = [0, 1/16, 1/8, 1/4, 1/2, 7/8] with s = [0, 1, 2, 3, 4, 5],
    # and  x_right = [-7/8, -1/2, -1/4, -1/8]      with s = [-10, -9, -8, -7].
    # Both endpoints x_0 = 0 and x_9 = -1/8 lie in int(T_0) = (-1/3, 1/3), with s_9 < s_0.
    # Every pair i < j with s[j] < s[i] has i in 0..5 and j in 6..9, so
    # d_ij = x_i + |x_j| >= 1/8. If i < 5, then x_{i+1} - x_i <= max(1/16, x_i) <= d_ij,
    # so x_{i+1} hits the closed ball B(x_i, 2*d_ij), B(x_j, 2*d_ij), and the 3-dilated
    # interval [x_j - d_ij, x_i + d_ij]. If i == 5, then x_5 + d_ij >= 15/8 > 1, so all
    # three sets exit (-1, 1).
    ramp_x = [
        ZERO, F(1, 16), F(1, 8), F(1, 4), F(1, 2), F(7, 8),
        F(-7, 8), F(-1, 2), F(-1, 4), F(-1, 8),
    ]
    ramp_s = [F(0), F(1), F(2), F(3), F(4), F(5), F(-10), F(-9), F(-8), F(-7)]
    # Verify NO single pair (i, j) with i < j and s[j] < s[i] has a closed ball
    # of radius lam * |x_j - x_i| (for lam = 1 or lam = 2, hence any lam >= 1)
    # around x_i or x_j, or a 3-dilated interval 3 * [min(x_i, x_j), max(x_i, x_j)],
    # contained in (-1, 1) and avoiding all intermediate x_k (i < k < j).
    valid_single_pairs = 0
    for i in range(len(ramp_x)):
        for j in range(i + 1, len(ramp_x)):
            if ramp_s[j] < ramp_s[i]:
                d_ij = abs(ramp_x[j] - ramp_x[i])
                # Perturbation ball of radius lam_r * d_ij around x_j (mapping x_j -> x_i)
                # or around x_i (mapping x_i -> x_j): check both for lam_r in {1, 2}.
                for center in (ramp_x[i], ramp_x[j]):
                    for lam_r in (1, 2):
                        rad = lam_r * d_ij
                        in_box = (F(-1) < center - rad) and (center + rad < ONE)
                        clean = all(abs(ramp_x[k] - center) > rad for k in range(i + 1, j))
                        if in_box and clean:
                            valid_single_pairs += 1
                # Also check the 3-dilated interval 3 * [min(x_i, x_j), max(x_i, x_j)].
                lo_c = min(ramp_x[i], ramp_x[j]) - d_ij
                hi_c = max(ramp_x[i], ramp_x[j]) + d_ij
                if F(-1) < lo_c and hi_c < ONE:
                    if all(ramp_x[k] < lo_c or ramp_x[k] > hi_c for k in range(i + 1, j)):
                        valid_single_pairs += 1
    require(valid_single_pairs == 0, "ramp defeats single-pair s-ordered selection")

    # Run our two-stage algorithm on the exact same ramp_x (with N = 1 and N = 3).
    # Use c = 0, delta = 1/2, M_0 = 1, so c + delta/2 = 1/4.
    # For N = 3, N_0 = max(3, floor(4*3*1/(1/2)) + 1) = 25; choose gap = 28 (and 40 on drop).
    for n_lev in (1, 3):
        delta = F(1, 2)
        m0 = ONE
        c_val = ZERO
        gaps_r = [28] * (len(ramp_x) - 1)
        gaps_r[5] = 40
        lj_r: list[list[Fraction]] = []
        for j in range(len(gaps_r)):
            ds = ramp_s[j + 1] - ramp_s[j]
            # Need sum(lj) = ds + (1/4) * gap, each entry in [-1, 1]
            per = (ds + F(1, 4) * gaps_r[j]) / gaps_r[j]
            require(abs(per) <= m0, "ramp per-step log J in [-M_0, M_0]")
            lj_r.append([per] * gaps_r[j])
        ell, s_len, tot_t, avg, _ = run_weighted_closing_instance(
            1, n_lev, F(2), c_val, delta, m0,
            [(xv,) for xv in ramp_x], gaps_r, lj_r, m0,
            force_shared_chain=True,
        )
        require(ell >= 1 and s_len >= 1 and tot_t > 0 and avg < delta, "ramp closed")

    # Edge case A: N = 1, ell = 1, s = 1, M_0 = 0, c = 0, delta = 1
    ell, s_len, _, avg, _ = run_weighted_closing_instance(
        1, 1, F(2), ZERO, ONE, ZERO,
        [(ZERO,), (F(1, 10),)], [2], [[ZERO, ZERO]], ZERO,
    )
    require(ell == 1 and s_len == 1 and avg == ZERO, "edge case N=1, ell=1, M_0=0")

    # Edge case B: Q_0 != T_0 (negative subcycle lives strictly inside shell 1).
    # T_0 -> Q_1 (+2), Q_1 -> Q_1 (-10), Q_1 -> T_0 (+2); total -6 < 0.
    # c = -1/4, delta = 1, M_0 = 1 -> c + delta/2 = 1/4, N = 2 -> N_0 = 9, gap = 20.
    pts_b = [(ZERO,), (F(1, 2),), (F(5, 9),), (F(-1, 6),)]
    gaps_b = [20, 20, 20]
    ds_b = [F(2), F(-10), F(2)]
    lj_b = [[(ds + F(1, 4) * 20) / 20] * 20 for ds in ds_b]
    ell, s_len, _, avg, _ = run_weighted_closing_instance(
        1, 2, F(2), F(-1, 4), ONE, ONE, pts_b, gaps_b, lj_b, ONE,
    )
    require(ell == 1 and s_len == 1 and avg < F(3, 4), "edge case Q_0 != T_0, c < 0")

    # Edge case C: N = 4, d = 1, 3 adjacent tiles T_0, Q_1=[1/3,2/3], Q_2=[2/3,5/6]
    # forcing cross-tile cluster merges at alternating levels (t=0,2 at 1/3; t=1,3 at 2/3),
    # with c = 1/2 > 0, delta = 1, M_0 = 1 -> c + delta/2 = 1, N_0 = 17, gap = 20.
    pts_c = [(F(1, 6),), (F(1, 2),), (F(3, 4),), (F(-1, 6),)]
    gaps_c = [20, 20, 20]
    lj_c = [[F(1)] * 20, [F(-1, 2)] * 20, [F(1)] * 20]  # weights: 0, -30, 0
    ell, s_len, _, avg, merges_c = run_weighted_closing_instance(
        1, 4, F(2), F(1, 2), ONE, ONE, pts_c, gaps_c, lj_c, ONE,
        force_shared_chain=True,
    )
    require(ell == 3 and merges_c >= 4 and s_len < ell and avg < F(3, 2),
            "edge case C forced cross-tile G_2 shortcut")

    # Edge case D: G_2 extracts a negative subcycle while the outer shortcut is positive.
    # T_0 -> Q_1 (+5), Q_1 -> Q_2 (-20), Q_2 -> T_0 (+5), c = 0, delta = 1, M_0 = 1, N = 2.
    # c + delta/2 = 1/2, N_0 = 9, gap = 20.
    lj_d = [[F(3, 4)] * 20, [F(-1, 2)] * 20, [F(3, 4)] * 20]  # weights: +5, -20, +5
    ell, s_len, _, avg, merges_d = run_weighted_closing_instance(
        1, 2, F(2), ZERO, ONE, ONE, pts_c, gaps_c, lj_d, ONE,
        force_shared_chain=True,
    )
    require(ell == 3 and merges_d >= 2 and s_len == 1 and avg < ONE,
            "edge case D extracted negative subcycle")

    # 64 deterministic LCG-generated instances across d in {1, 2}, N in {1, 2, 3, 4}
    seed = 46912026

    def lcg(mod: int) -> int:
        nonlocal seed
        seed = (1103515245 * seed + 12345) & 0x7FFFFFFF
        return seed % mod

    sample_coords = [
        F(-11, 12), F(-3, 4), F(-1, 2), F(-1, 3), F(-1, 6),
        ZERO, F(1, 6), F(1, 3), F(1, 2), F(2, 3), F(3, 4), F(11, 12),
    ]
    total_batch_merges = 0
    for case in range(64):
        dim = 1 if case % 2 == 0 else 2
        n_lev = 1 + ((case // 2) % 4)
        c_val = (F(-1, 4), ZERO, F(1, 4))[case % 3]
        delta = ONE
        m0 = ONE
        n0 = max(n_lev, floor_frac(4 * n_lev * m0 / delta) + 1)
        m_vis = 2 + lcg(8)
        pts: list[Point] = [tuple(F(lcg(5) - 2, 10) for _ in range(dim))]
        for _ in range(m_vis - 1):
            pts.append(tuple(sample_coords[lcg(len(sample_coords))] for _ in range(dim)))
        pts.append(tuple(F(lcg(5) - 2, 10) for _ in range(dim)))
        gaps = [n0 + 1 + lcg(6) for _ in range(m_vis)]
        lj_list: list[list[Fraction]] = []
        for g in gaps:
            # Mix positive and negative excursions
            val = F(lcg(9) - 4, 4)  # in [-1, 1]
            lj_list.append([val] * g)
        # Ensure s(b) < s(a) by forcing a sufficiently long negative excursion if needed
        thresh = c_val + delta / 2  # in {1/4, 1/2, 3/4}
        tot_w = sum((sum(lj, ZERO) - thresh * g for lj, g in zip(lj_list, gaps)), ZERO)
        if tot_w >= ZERO:
            idx = lcg(m_vis)
            extra = floor_frac(tot_w / (ONE + thresh)) + 2
            gaps[idx] += extra
            lj_list[idx].extend([F(-1)] * extra)
        _, _, _, _, mc = run_weighted_closing_instance(
            dim, n_lev, F(2), c_val, delta, m0,
            pts, gaps, lj_list, m0,
            force_shared_chain=(case % 3 != 0),
        )
        total_batch_merges += mc
    require(total_batch_merges > 0, "batch exercised nontrivial cluster merges")

    print(
        f"[PASS] 3. Clustering, negative cycles, and weighted closing "
        f"(batch merges={total_batch_merges}): {CHECK_COUNT - start} checks"
    )


# ---------------------------------------------------------------------------
# 4. 2D linear algebra (Proposition 5.1) and cone-field persistence (Lemma 5.3)
# ---------------------------------------------------------------------------


def check_2d_linear_algebra_and_cones() -> None:
    start = CHECK_COUNT

    # --- Symbolic angle-bound identities ---
    lam, mu = Poly.var("lam"), Poly.var("mu")
    ca, sa = Poly.var("ca"), Poly.var("sa")
    ct, st = Poly.var("ct"), Poly.var("st")
    # Multiply P by sa to stay in the polynomial ring: sa * P
    sa_p = [[sa * lam, (mu - lam) * ca], [Poly.const(0), sa * mu]]
    # Check eigenvectors: (sa * P)(1, 0) = sa * (lam, 0), (sa * P)(ca, sa) = sa * (mu ca, mu sa)
    require(sa_p[0][0] == sa * lam and sa_p[1][0] == 0, "P e_1 = lam e_1")
    require(sa_p[0][0] * ca + sa_p[0][1] * sa == sa * mu * ca, "P u first coord")
    require(sa_p[1][0] * ca + sa_p[1][1] * sa == sa * mu * sa, "P u second coord")

    r_th = [[ct, -st], [st, ct]]
    sa_pr = pmat_mul(sa_p, r_th)
    require(pmat_det(sa_pr) == (sa ** 2) * lam * mu * (ct ** 2 + st ** 2), "det(P R_theta)")
    require(pmat_tr(sa_pr) == (lam + mu) * sa * ct + (mu - lam) * ca * st, "tr(P R_theta)")
    require(pmat_tr(sa_pr).subs({"ct": ca, "st": -sa}) == 2 * lam * ca * sa, "tr(P R_{-alpha})")

    # ||(R_theta - I) v||^2 = 2(1 - ct)(v1^2 + v2^2) when ct^2 + st^2 = 1
    v1, v2 = Poly.var("v1"), Poly.var("v2")
    dv1 = (ct - 1) * v1 - st * v2
    dv2 = st * v1 + (ct - 1) * v2
    require(
        dv1 ** 2 + dv2 ** 2 == ((ct ** 2 + st ** 2 - 1) + 2 * (1 - ct)) * (v1 ** 2 + v2 ** 2),
        "||R_theta - I|| identity",
    )

    # Discriminant and sign identities
    # For lam*mu > 0: 4 lam mu - (2 lam ca)^2 = 4 lam (mu - lam) + 4 lam^2 (1 - ca^2)
    require(
        4 * lam * mu - (2 * lam * ca) ** 2 == 4 * lam * (mu - lam) + 4 * (lam ** 2) * (1 - ca ** 2),
        "angle-bound discriminant identity",
    )
    # For lam*mu < 0: tr(P R_0) * tr(P R_{-alpha}) = 2 ca (lam^2 + lam mu)
    require((lam + mu) * (2 * lam * ca) == 2 * ca * (lam ** 2 + lam * mu),
            "angle-bound opposite-sign identity")

    # --- Symbolic basis-change Frobenius norms ---
    c, s = Poly.var("c"), Poly.var("s")
    cj = [[Poly.const(1), c], [Poly.const(0), s]]
    s_cj_inv = [[s, -c], [Poly.const(0), Poly.const(1)]]
    prod_c = pmat_mul(cj, s_cj_inv)
    require(prod_c[0][0] == s and prod_c[1][1] == s and prod_c[0][1] == 0 and prod_c[1][0] == 0,
            "C_j * C_j^{-1} = I")
    require(pmat_frob_sq(cj) == 1 + c ** 2 + s ** 2, "||C_j||_F^2 = 2")
    require(pmat_frob_sq(s_cj_inv) == 1 + c ** 2 + s ** 2, "||C_j^{-1}||_F^2 = 2/s^2")

    # --- Symbolic domination-bound shear identity ---
    ap, bp, app, bpp = Poly.var("ap"), Poly.var("bp"), Poly.var("app"), Poly.var("bpp")
    g, t = Poly.var("g"), Poly.var("t")
    # Clear denominator g * ap in S_2: (g * ap) * S_2 = [[g*ap, 0], [-bp, g*ap]]
    s1 = [[Poly.const(1), t * g], [Poly.const(0), Poly.const(1)]]
    m1 = [[ap, Poly.const(0)], [Poly.const(0), bp]]
    gap_s2 = [[g * ap, Poly.const(0)], [-bp, g * ap]]
    m2 = [[app, Poly.const(0)], [Poly.const(0), bpp]]
    gap_pnew = pmat_mul(m2, pmat_mul(gap_s2, pmat_mul(m1, s1)))
    lp = app * ap
    mp = bpp * bp
    require(pmat_det(gap_pnew) == (g * ap) ** 2 * lp * mp, "det(P_new) = lam' mu'")
    require(pmat_tr(gap_pnew) == (g * ap) * (lp + mp * (1 - t)), "tr(P_new) = lam' + mu'(1-t)")
    require(pmat_tr(gap_pnew).subs({"t": 1}) == (g * ap) * lp, "tr(P_new)|_{t=1} = lam'")
    # At t = 1 + lp / mp, clear denominator mp: mp * S_1 = [[mp, (mp + lp) * g], [0, mp]]
    mp_s1 = [[mp, (mp + lp) * g], [Poly.const(0), mp]]
    mp_gap_pnew = pmat_mul(m2, pmat_mul(gap_s2, pmat_mul(m1, mp_s1)))
    require(pmat_tr(mp_gap_pnew) == 0, "tr(P_new)|_{t=1+lam'/mu'} = 0")

    # --- Symbolic Frobenius bound for D_gamma S_1 - I and S_2 D_gamma - I ---
    # Multiply by (1 + g) to avoid division:
    # (1 + g) * (D_g S_1 - I) = [[g(1+g), t g (1+g)^2], [0, -g]]
    r_var = Poly.var("r")
    dg_s1_m1 = [[g * (1 + g), t * g * (1 + g) ** 2], [Poly.const(0), -g]]
    s2_dg_m1 = [[g * (1 + g), Poly.const(0)], [r_var * (1 + g) ** 2, -g]]
    # Verify (1+g) * (D_g * S_1 - I) matches directly
    opg_dg = [[(1 + g) ** 2, Poly.const(0)], [Poly.const(0), Poly.const(1)]]
    opg_i = [[1 + g, Poly.const(0)], [Poly.const(0), 1 + g]]
    s2_p = [[Poly.const(1), Poly.const(0)], [r_var, Poly.const(1)]]
    chk1 = pmat_sub(pmat_mul(opg_dg, s1), opg_i)
    chk2 = pmat_sub(pmat_mul(s2_p, opg_dg), opg_i)
    for i, j in itertools.product(range(2), repeat=2):
        require(chk1[i][j] == dg_s1_m1[i][j], "D_g S_1 - I entry")
        require(chk2[i][j] == s2_dg_m1[i][j], "S_2 D_g - I entry")
    # For 0 <= g <= 1/4, 0 <= t <= 1, |r| <= g:
    # 1 + (1 + g)^2 + 1 <= 57/16 < 4, since 57/16 - (2 + (1+g)^2) = (1/4 - g)(9/4 + g)
    require(
        F(57, 16) - (2 + (1 + g) ** 2) == (F(1, 4) - g) * (F(9, 4) + g),
        "57/16 bound factorization",
    )
    require(F(57, 16) < F(4), "57/16 < 4")
    # And (1+g)^2 * (57/16) * g^2 - ||(1+g)(D_g S_1 - I)||_F^2 is a sum of nonnegative terms:
    slack1 = (
        (1 + g) ** 2 * (g ** 2) * (F(1, 4) - g) * (F(9, 4) + g)
        + (g ** 2) * (1 + g) ** 4 * (1 - t ** 2)
        + (g ** 2) * (2 * g + g ** 2)
    )
    require((1 + g) ** 2 * F(57, 16) * (g ** 2) - pmat_frob_sq(dg_s1_m1) == slack1,
            "exact nonnegative slack for D_g S_1 - I")
    slack2 = (
        (1 + g) ** 2 * (g ** 2) * (F(1, 4) - g) * (F(9, 4) + g)
        + (1 + g) ** 4 * (g ** 2 - r_var ** 2)
        + (g ** 2) * (2 * g + g ** 2)
    )
    require((1 + g) ** 2 * F(57, 16) * (g ** 2) - pmat_frob_sq(s2_dg_m1) == slack2,
            "exact nonnegative slack for S_2 D_g - I")

    # --- Exact rational angle-bound tests (Pythagorean triples) ---
    pyth = [(F(12, 13), F(5, 13)), (F(24, 25), F(7, 25)), (F(40, 41), F(9, 41)), (F(84, 85), F(13, 85))]
    eig_pairs = [
        (F(1, 4), F(3)), (F(-1, 4), F(-3)),
        (F(1, 4), F(-3)), (F(-1, 4), F(3)),
        (F(2, 5), F(2)), (F(-2, 5), F(2)),
        (F(1, 10), F(9)), (F(-1, 10), F(-9)),
    ]
    for c_a, s_a in pyth:
        require(c_a * c_a + s_a * s_a == ONE, "Pythagorean triple")
        for lv, mv in eig_pairs:
            require(ZERO < abs(lv) < ONE < abs(mv) and abs(lv * mv) < ONE, "saddle hypothesis")
            p_mat: Mat2 = ((lv, (mv - lv) * c_a / s_a), (ZERO, mv))
            r_neg: Mat2 = ((c_a, s_a), (-s_a, c_a))
            pr = mat_mul(p_mat, r_neg)
            require(mat_det(pr) == lv * mv, "rational det(P R_{-alpha})")
            require(mat_tr(pr) == 2 * lv * c_a, "rational tr(P R_{-alpha})")
            # ||R_{-alpha} - I||_op^2 = 2(1 - c_a) <= 4 * s_a^2 (in fact < (2 s_a)^2)
            r_diff = mat_sub(r_neg, ((ONE, ZERO), (ZERO, ONE)))
            require(mat_op_norm_sq_le(r_diff, 2 * (ONE - c_a)), "||R_{-alpha} - I||_op^2")
            if lv * mv > ZERO:
                require(mat_tr(pr) ** 2 < 4 * mat_det(pr), "complex conjugate eigenvalues")
                require(mat_spectral_radius_lt_one(pr), "sink when lam*mu > 0")
            else:
                require(mat_tr(p_mat) * mat_tr(pr) < ZERO, "IVT sign change when lam*mu < 0")
                # Exact tan(theta_*) = -(lv + mv) * s_a / ((mv - lv) * c_a) in (-s_a/c_a, 0)
                tan_star = -(lv + mv) * s_a / ((mv - lv) * c_a)
                require(-s_a / c_a < tan_star < ZERO, "theta_* strictly in (-alpha, 0)")
                # Check (1/cos(theta_*)) * tr(P R_{theta_*}) == 0
                require((lv + mv) + (mv - lv) * (c_a / s_a) * tan_star == ZERO, "tr = 0 at theta_*")
                require(abs(lv * mv) < ONE, "sink radius sqrt(-lam*mu) < 1")

    # --- Exact rational domination-bound tests (full product L_{n-1} ... L_0) ---
    # Take gamma = 1/4: smallest L >= 2 with (5/4)^{2L} >= 2 / (1/4)^2 = 32 is L = 8.
    gam = F(1, 4)
    l_dom = 8
    require((ONE + gam) ** (2 * (l_dom - 1)) < 2 / (gam * gam), "L=7 insufficient for gamma=1/4")
    require((ONE + gam) ** (2 * l_dom) >= 2 / (gam * gam), "L=8 satisfies (1+g)^{2L} >= 2/g^2")

    # Use sin(alpha_0) = 3/5 (so kappa = 10/3) and angles with |sin(phi_j)| >= 3/5
    # (including obtuse angles phi_j in (pi/2, pi) via negative cos).
    sin_a0 = F(3, 5)
    kappa = 2 / sin_a0
    angle_pool = [
        (F(4, 5), F(3, 5)), (F(-4, 5), F(3, 5)),
        (F(3, 5), F(4, 5)), (F(-3, 5), F(-4, 5)),
        (F(5, 13), F(12, 13)), (ZERO, ONE),
    ]
    for n_per in (8, 9, 11, 15):
        for sgn_a, sgn_b in itertools.product((1, -1), repeat=2):
            for mode in ("subcase1", "subcase2_tight", "subcase2_wide"):
                # Choose a_j, b_j (0 <= j < n_per) with prod_{0..L-1} |a_j/b_j| >= 1/2,
                # 0 < |lam| < 1 < |mu|, |lam * mu| < 1.
                if n_per == 8 and mode != "subcase1":
                    # When n = L = 8, |lam/mu| >= 1/2 forces (1+g)^{2L} |lam/mu| >= 16 > 1,
                    # so n = L always lands in Subcase 1 (verified directly below).
                    continue
                if mode == "subcase1":
                    # On 0..7: |a_0| = 3/4, |b_0| = 5/4, others 1 -> |lam|=3/4, |mu|=5/4,
                    # |lam/mu| = 3/5 >= 1/2, |lam*mu| = 15/16 < 1.
                    a_seq = [F(3, 4)] + [ONE] * (n_per - 1)
                    b_seq = [F(5, 4)] + [ONE] * (n_per - 1)
                elif mode == "subcase2_tight":
                    # On 0..7: |a_0/b_0| = 1/2 (exact boundary), others 1.
                    # On j = 8: |a_8| = 1/20, |b_8| = 10 -> |lam|=1/40, |mu|=10,
                    # |lam*mu| = 1/4 < 1, |mu/lam| = 400 > (5/4)^16.
                    a_seq = [F(1, 2)] + [ONE] * 7 + [F(1, 20)] + [ONE] * (n_per - 9)
                    b_seq = [ONE] * 8 + [F(10)] + [ONE] * (n_per - 9)
                else:
                    # On 0..7: |a_0/b_0| = 3/2 > 1/2 (reversed).
                    # On j = 8: |a_8| = 1/100, |b_8| = 20 -> |lam|=3/200, |mu|=20,
                    # |lam*mu| = 3/10 < 1, |mu/lam| = 4000/3 > (5/4)^16.
                    a_seq = [F(3, 2)] + [ONE] * 7 + [F(1, 100)] + [ONE] * (n_per - 9)
                    b_seq = [ONE] * 8 + [F(20)] + [ONE] * (n_per - 9)
                # Alternate intermediate signs and enforce overall signs sgn_a, sgn_b
                a_seq[0] *= sgn_a
                a_seq[1] *= -1
                a_seq[2] *= -1
                b_seq[0] *= sgn_b
                b_seq[3] *= -1
                b_seq[7] *= -1

                c_mats: list[Mat2] = []
                ci_mats: list[Mat2] = []
                for j in range(n_per):
                    cp, sp = angle_pool[j % len(angle_pool)]
                    cm: Mat2 = ((ONE, cp), (ZERO, sp))
                    cim: Mat2 = ((ONE, -cp / sp), (ZERO, ONE / sp))
                    require(mat_mul(cm, cim) == ((ONE, ZERO), (ZERO, ONE)), "C_j inv")
                    require(mat_op_norm_sq_le(cm, F(2)), "||C_j|| <= sqrt(2)")
                    require(mat_op_norm_sq_le(cim, F(2) / (sin_a0 ** 2)), "||C_j^{-1}|| bound")
                    c_mats.append(cm)
                    ci_mats.append(cim)
                c_mats.append(c_mats[0])
                ci_mats.append(ci_mats[0])

                b_mats: list[Mat2] = [
                    mat_mul(c_mats[j + 1], mat_mul(((a_seq[j], ZERO), (ZERO, b_seq[j])), ci_mats[j]))
                    for j in range(n_per)
                ]
                lv = ONE
                mv = ONE
                for aj, bj in zip(a_seq, b_seq):
                    lv *= aj
                    mv *= bj
                require(ZERO < abs(lv) < ONE < abs(mv) and abs(lv * mv) < ONE, "dom saddle hyp")
                pa_l = ONE
                pb_l = ONE
                for j in range(l_dom):
                    pa_l *= a_seq[j]
                    pb_l *= b_seq[j]
                require(abs(pa_l) / abs(pb_l) >= F(1, 2), "non-domination hyp")

                lp_v = ((ONE + gam) ** l_dom) * lv
                mp_v = lv * mv / lp_v
                if mode == "subcase1":
                    require(abs(lp_v) >= abs(mp_v), "Subcase 1 triggered")
                    # Find a rational tau in (0, gam] making both |(1+tau)^L lv| < 1
                    # and |(1+tau)^{-L} mv| < 1 (here tau = 1/32 works).
                    tau = F(1, 32)
                    require(ZERO < tau <= gam, "tau in (0, gam]")
                    d_tau: Mat2 = ((ONE + tau, ZERO), (ZERO, ONE / (ONE + tau)))
                    l_mats = [
                        mat_mul(b_mats[j], mat_mul(c_mats[j], mat_mul(d_tau, ci_mats[j])))
                        if j < l_dom else b_mats[j]
                        for j in range(n_per)
                    ]
                else:
                    require(abs(lp_v) < abs(mp_v), "Subcase 2 triggered")
                    ap_v = ((ONE + gam) ** l_dom) * pa_l
                    bp_v = pb_l / ((ONE + gam) ** l_dom)
                    r_v = -bp_v / (gam * ap_v)
                    require(abs(r_v) <= gam, "|r| <= gamma")
                    t_v = ONE if lv * mv > ZERO else ONE + lp_v / mp_v
                    require(ZERO <= t_v <= ONE, "t in [0, 1]")
                    if lv * mv < ZERO:
                        require(ZERO < t_v < ONE, "t strictly in (0, 1)")
                    d_g: Mat2 = ((ONE + gam, ZERO), (ZERO, ONE / (ONE + gam)))
                    s1_m: Mat2 = ((ONE, t_v * gam), (ZERO, ONE))
                    s2_m: Mat2 = ((ONE, ZERO), (r_v, ONE))
                    h0 = mat_mul(d_g, s1_m)
                    hl = mat_mul(s2_m, d_g)
                    require(mat_frob_sq(mat_sub(h0, ((ONE, ZERO), (ZERO, ONE)))) <= F(57, 16) * gam * gam,
                            "||D_g S_1 - I||_F^2 <= 57/16 g^2")
                    require(mat_frob_sq(mat_sub(hl, ((ONE, ZERO), (ZERO, ONE)))) <= F(57, 16) * gam * gam,
                            "||S_2 D_g - I||_F^2 <= 57/16 g^2")
                    l_mats = []
                    for j in range(n_per):
                        if j == 0:
                            l_mats.append(mat_mul(b_mats[0], mat_mul(c_mats[0], mat_mul(h0, ci_mats[0]))))
                        elif j < l_dom - 1:
                            l_mats.append(mat_mul(b_mats[j], mat_mul(c_mats[j], mat_mul(d_g, ci_mats[j]))))
                        elif j == l_dom - 1:
                            l_mats.append(mat_mul(mat_mul(c_mats[l_dom], mat_mul(hl, ci_mats[l_dom])), b_mats[j]))
                        else:
                            l_mats.append(b_mats[j])

                # Check ||L_j - B_j||_op <= ||B_j||_op * kappa * (2 * gam) directly via
                # submultiplicativity: ||B_j^{-1}(L_j - B_j)||_op <= kappa * 2 * gam
                # (or ||(L_j - B_j) B_j^{-1}||_op for the left-perturbed step j = L - 1).
                rel_bound_sq = (kappa * 2 * gam) ** 2
                for j in range(n_per):
                    bj = b_mats[j]
                    db = mat_det(bj)
                    require(db != ZERO, "B_j invertible")
                    bj_inv: Mat2 = ((bj[1][1] / db, -bj[0][1] / db), (-bj[1][0] / db, bj[0][0] / db))
                    diff_j = mat_sub(l_mats[j], bj)
                    if mode != "subcase1" and j == l_dom - 1:
                        rel_j = mat_mul(diff_j, bj_inv)
                        require(mat_mul(rel_j, bj) == diff_j, "left perturbation factorization")
                    else:
                        rel_j = mat_mul(bj_inv, diff_j)
                        require(mat_mul(bj, rel_j) == diff_j, "right perturbation factorization")
                    require(mat_op_norm_sq_le(rel_j, rel_bound_sq),
                            "relative ||L_j - B_j||_op / ||B_j||_op <= kappa * 2 * gamma")
                # Also check the exact full product L_{n-1} ... L_0
                prod: Mat2 = ((ONE, ZERO), (ZERO, ONE))
                for j in range(n_per):
                    prod = mat_mul(l_mats[j], prod)
                require(mat_det(prod) == lv * mv, "det(L_{n-1}...L_0) == lam * mu")
                require(mat_spectral_radius_lt_one(prod), "perturbed orbit is a hyperbolic sink")
                if mode != "subcase1":
                    if lv * mv > ZERO:
                        require(mat_tr(prod) == lp_v, "exact tr == lam'")
                        require(mat_tr(prod) ** 2 < 4 * mat_det(prod), "complex conjugate sink")
                    else:
                        require(mat_tr(prod) == ZERO, "exact tr == 0")

    # Also verify directly that n = L implies Subcase 1 for all gamma in (0, 1/4]:
    # (1+g)^{2L} >= 2/g^2 >= 32 and |lam/mu| >= 1/2 => (1+g)^{2L} |lam/mu| >= 1/g^2 >= 16 > 1.
    require(F(1, 2) * (2 / (F(1, 4) ** 2)) == F(16) and F(16) > ONE, "n=L gives Subcase 1")

    # --- Lemma 5.3: 2D cone-field persistence inequalities ---
    theta0 = F(1, 20)
    a_max = F(1, 4)      # |a| / |d| <= 1/4
    eps_c = F(1, 400)    # |b| / |d|, |c| / |d| <= 1/400
    denom_min = ONE - eps_c * theta0
    slope_max = (a_max * theta0 + eps_c) / denom_min
    deriv_max = (a_max + eps_c * eps_c) / (denom_min ** 2)
    require(slope_max == F(120, 7999), "exact slope_max == 120/7999")
    require(slope_max < theta0 / 2, f"cone mapped into theta0/2: {slope_max}")
    require(deriv_max < F(1, 2), f"slope contraction < 1/2: {deriv_max}")
    # Check Riemannian-norm domination ratio:
    # For v = e + t f (|t| <= theta0), ||v|| >= 1 - theta0,
    # Dg^{L}(v) = (a + b t) e' + (c + d t) f'. Since v in E_g, Dg^L(v) is ALSO in C^E,
    # so |c + d t| <= theta0 |a + b t|. Hence ||Dg^L(v)|| <= (1 + theta0)(|a| + |b| theta0).
    # For w = s e + f (|s| <= theta0), ||w|| <= 1 + theta0,
    # Dg^L(w) = (a s + b) e' + (c s + d) f' in C^F, so |a s + b| <= theta0 |c s + d|,
    # hence ||Dg^L(w)|| >= (1 - theta0)(|d| - |c| theta0).
    e_factor = (ONE + theta0) * (a_max + eps_c * theta0) / (ONE - theta0)
    f_factor = (ONE - theta0) * (ONE - eps_c * theta0) / (ONE + theta0)
    require(e_factor / f_factor == F(441, 361) * F(2001, 7999), "exact domination ratio")
    require(e_factor / f_factor < F(1, 2), f"Riemannian domination ratio {e_factor / f_factor} < 1/2")
    # Hyperbolic specialization: |a| <= 1/3, |d| >= 3, |b|, |c| <= 1/400 (and <= |d|/400):
    # Note |a|/|d| <= 1/9 < 1/4.
    require(F(1, 3) / F(3) <= a_max, "hyperbolic |a|/|d| <= 1/4")
    e_hyp = (ONE + theta0) * (F(1, 3) + eps_c * theta0) / (ONE - theta0)
    f_hyp = (ONE - theta0) * (F(3) - eps_c * theta0) / (ONE + theta0)
    require(e_hyp < F(1, 2), f"hyperbolic E contraction {e_hyp} < 1/2")
    require(f_hyp > F(2), f"hyperbolic F expansion {f_hyp} > 2")
    # Also check E_g and F_g are disjoint (theta0 < 1):
    require(theta0 * theta0 < ONE, "cones C^E and C^F meet only at 0")

    # Symbolic check of inverse-matrix slope derivative and forward slope derivative
    a_p, b_p, c_p, d_p, s_p = (Poly.var(k) for k in ("a", "b", "c", "d", "s"))
    # d/ds ((a s + b)/(c s + d)) numerator = a(c s + d) - c(a s + b) = a d - b c
    require(a_p * (c_p * s_p + d_p) - c_p * (a_p * s_p + b_p) == a_p * d_p - b_p * c_p,
            "forward slope derivative numerator")
    # d/dt ((-c + a t)/(d - b t)) numerator = a(d - b t) - (-b)(-c + a t) = a d - b c
    require(a_p * (d_p - b_p * s_p) + b_p * (-c_p + a_p * s_p) == a_p * d_p - b_p * c_p,
            "backward slope derivative numerator")

    # Verify cone invariance on an explicit rational grid of (a, b, c, d, s)
    for av in (F(-1, 4), F(-1, 10), F(1, 10), F(1, 4)):
        for bv in (-eps_c, ZERO, eps_c):
            for cv in (-eps_c, ZERO, eps_c):
                for dv in (F(-1), ONE):
                    if av * dv - bv * cv == ZERO:
                        continue
                    for sv in (-theta0, -theta0 / 2, ZERO, theta0 / 2, theta0):
                        sp_v = (av * sv + bv) / (cv * sv + dv)
                        tp_v = (-cv + av * sv) / (dv - bv * sv)
                        require(abs(sp_v) < theta0 / 2, "grid |s'| < theta0/2")
                        require(abs(tp_v) < theta0 / 2, "grid |t'| < theta0/2")

    print(f"[PASS] 4. 2D linear algebra and cone persistence: {CHECK_COUNT - start} checks")


# ---------------------------------------------------------------------------
# 5. Curvature identity (Lemma 3.4), graph transform (Lemma 6.1), Section 7
# ---------------------------------------------------------------------------


def check_curvature_graph_transform_and_shadowing() -> None:
    start = CHECK_COUNT

    # Symbolic 2D parallelogram identity (Lagrange):
    # For A = [[a, b], [c, d]] and orthonormal t = (ct, st), n = (-st, ct):
    # ||A t||^2 * ||A n||^2 - <A t, A n>^2 = (det A)^2 * (ct^2 + st^2)^2.
    # Since ||(A n)^perp||^2 = ||A n||^2 - <A t, A n>^2 / ||A t||^2,
    # this gives ||A t|| * ||(A n)^perp|| = |det A|.
    a, b, c, d = Poly.var("a"), Poly.var("b"), Poly.var("c"), Poly.var("d")
    ct, st = Poly.var("ct"), Poly.var("st")
    at0, at1 = a * ct + b * st, c * ct + d * st
    an0, an1 = -a * st + b * ct, -c * st + d * ct
    norm_at_sq = at0 ** 2 + at1 ** 2
    norm_an_sq = an0 ** 2 + an1 ** 2
    dot = at0 * an0 + at1 * an1
    require(
        norm_at_sq * norm_an_sq - dot ** 2 == (a * d - b * c) ** 2 * (ct ** 2 + st ** 2) ** 2,
        "2D parallelogram / perpendicular-component identity",
    )
    # Curvature bound constants: ||DG|_{E^s}|| / sin(alpha_min) <= 1, sigma >= 4
    require(F(1, 4 ** 2) == F(1, 16) and F(1, 16) < F(1, 2), "J_G / sigma^3 <= 1/16 < 1/2")
    for k_g in (ZERO, F(1, 3), F(5)):
        for k_d in (ZERO, F(1), F(12)):
            k0 = max(2 * k_g, k_d) + ONE
            require(k_d <= k0, "initial curvature <= kappa_0")
            require(k0 / 2 + k_g < k0, "curvature invariance kappa_0/2 + K_G < kappa_0")

    # Geometric-series distortion sum: sum_{m=1}^n 2^{-m} = 1 - 2^{-n} < 1
    for n in (1, 2, 5, 20):
        s_geom = sum((F(1, 1 << m) for m in range(1, n + 1)), ZERO)
        require(s_geom == ONE - F(1, 1 << n) and s_geom < ONE, "distortion geometric sum")

    # Lemma 6.1: Lipschitz graph-transform exact constants
    require(F(1, 4) + F(2, 5) == F(13, 20) and F(13, 20) < ONE, "trapping 13/20 < 1")
    require(ONE - F(1, 5) == F(4, 5), "alpha expansion factor 4/5")
    require(F(1, 5) + F(2, 5) == F(3, 5), "B numerator factor 3/5")
    require(F(3, 5) / F(4, 5) == F(3, 4) and F(3, 4) <= ONE, "Lip(Gamma phi) <= 3/4 <= 1")
    require(F(2, 5) + F(1, 10) == F(1, 2) and F(1, 2) < ONE, "contraction factor 1/2 < 1")
    require(ONE / (ONE - F(2, 5)) == F(5, 3), "||phi_h||_inf <= (5/3) ||B_h(., 0)||_inf")
    require(F(5, 3) * F(1, 4) == F(5, 12) and F(5, 12) < F(13, 20), "5/12 < 13/20")
    for a_min in (F(1, 10), F(1, 2), ONE, F(4)):
        eps1 = min(F(1, 20), a_min / 20)
        two_e = 2 * eps1
        require(two_e <= F(1, 10) and two_e <= a_min / 10, "2 eps_1 bounds")
        for a_th in (a_min / 2, a_min, 3 * a_min):
            require(two_e <= a_th / 5, "2 eps_1 <= (1/5) d_theta A_h")
            require(a_th - two_e >= F(4, 5) * a_th, "d_theta A_h - 2 eps_1 >= 4/5 d_theta A_h")
            for b_y in (ZERO, F(1, 5) * min(ONE, a_th), F(2, 5) * min(ONE, a_th)):
                require((two_e + b_y) / (a_th - two_e) <= F(3, 4), "pointwise Lip <= 3/4")
                require(b_y + two_e <= F(1, 2), "pointwise contraction <= 1/2")

    # Exact deck-equivariance check for both sigma = +1 (annulus) and sigma = -1 (Mobius band)
    # on a piecewise-linear periodic model on R (period L = 1) with
    # A_h(theta, y) = theta + 1/4 + s(theta) * y, B_h(theta, y) = s(theta) + sn * (2/5) * y
    # where s(theta + 1) = sigma * s(theta), |s| <= 1/20, and Lip(s) <= 1/10.
    for sigma in (1, -1):
        for sgn_norm in (1, -1):
            def saw(th: Fraction, sig: int = sigma) -> Fraction:
                # For sig = +1: constant 1/20. For sig = -1: 2-periodic odd-shift triangle wave
                # of amplitude 1/20 and slope +-1/10, satisfying saw(th + 1) = -saw(th).
                if sig == 1:
                    return F(1, 20)
                k = floor_frac(th)
                r = th - k
                val = F(1, 10) * (r if r <= F(1, 2) else ONE - r)
                return val if k % 2 == 0 else -val

            def a_map(th: Fraction, yv: Fraction, sig: int = sigma) -> Fraction:
                return th + F(1, 4) + saw(th, sig) * yv

            def b_map(th: Fraction, yv: Fraction, sig: int = sigma, sn: int = sgn_norm) -> Fraction:
                return saw(th, sig) + sn * F(2, 5) * yv

            for num in range(-8, 9):
                th = F(num, 8)
                for yv in (F(-1), F(-1, 2), ZERO, F(1, 3), ONE):
                    require(a_map(th + ONE, sigma * yv) == a_map(th, yv) + ONE,
                            "A_h deck equivariance")
                    require(b_map(th + ONE, sigma * yv) == sigma * b_map(th, yv),
                            "B_h deck equivariance")
                    require(abs(b_map(th, yv)) <= F(13, 20), "B_h trapping")

    # Section 7 (Substep 7c): homoclinic periodic pseudo-orbit indexing and Jacobian bound
    for pi_per in (1, 2, 5):
        for a1 in range(pi_per):
            for a2 in range(pi_per):
                for k_hom in (1, 3):
                    r0 = pi_per + a2 - a1 + 2 * k_hom * pi_per
                    require(r0 >= 1 + 2 * k_hom * pi_per, "R_0 positive")
                    eps0 = F(1, 5)
                    q0 = F(1, 12)  # in (0, eps0 / 2)
                    require(ZERO < q0 < eps0 / 2, "q_0 in (0, eps_0/2)")
                    m_j = F(3)
                    # Choose M_1 so R_0 * m_j / (M_1 * pi + R_0) < eps0 / 4
                    m1 = max(1, floor_frac((4 * r0 * m_j / eps0 - r0) / pi_per) + 1)
                    seg1 = m1 * pi_per + a2
                    seg2 = 2 * k_hom * pi_per
                    seg3 = pi_per - a1
                    require(seg1 >= 1 and seg2 >= 2 and seg3 >= 1, "all 3 segments nonempty")
                    tot = seg1 + seg2 + seg3
                    require(tot == m1 * pi_per + r0, "T = M_1 * pi + R_0")
                    # Check index of r inside seg2 is strictly in [0, T)
                    idx_r = m1 * pi_per + a2 + k_hom * pi_per
                    require(seg1 <= idx_r < seg1 + seg2, "r visited inside segment 2")
                    # Check transitions mod pi_per:
                    require(seg1 % pi_per == a2, "seg1 ends one step before q_2")
                    require((a1 + seg3) % pi_per == 0, "seg3 ends one step before q")
                    # Check Jacobian average bound
                    upper = (m1 * pi_per * q0 + r0 * m_j) / tot + eps0 / 4
                    require(r0 * m_j / tot < eps0 / 4, "remainder < eps_0 / 4")
                    require(upper < eps0, "shadowed orbit avg log J < eps_0")

    print(f"[PASS] 5. Curvature, graph transform, and shadowing bounds: {CHECK_COUNT - start} checks")


def main() -> int:
    print("PC-4691 exact algebraic/combinatorial verification (stdlib only, zero floats)")
    check_basic_and_perturbation_bounds()
    check_whitney_tiling()
    check_clustering_and_weighted_closing()
    check_2d_linear_algebra_and_cones()
    check_curvature_graph_transform_and_shadowing()
    print(f"ALL {CHECK_COUNT} EXACT CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
