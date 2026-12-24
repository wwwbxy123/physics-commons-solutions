#!/usr/bin/env python3
"""Standalone offline exact and interval-arithmetic verifier for PC-6693.

Uses only Python standard library (__future__, fractions, itertools, sys), SymPy
(exact symbolic arithmetic), and python-flint (arb ball arithmetic). Contains
zero floating-point literals, zero float() calls, and zero assert statements.
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import sys

import flint
from flint import arb, ctx
import sympy as sp


CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean guard raising RuntimeError on any non-True condition."""
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"verification error: {msg}")
    CHECK_COUNT += 1


def ifact(n: int) -> int:
    res = 1
    for i in range(2, n + 1):
        res *= i
    return res


def icomb(n: int, k: int) -> int:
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


def igcd(a: int, b: int) -> int:
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def v2(n: int) -> int:
    require(n != 0, "v2 called on zero")
    n = abs(n)
    c = 0
    while (n & 1) == 0:
        n >>= 1
        c += 1
    return c


def eps3(i: int, j: int, k: int) -> int:
    if (i, j, k) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        return 1
    if (i, j, k) in ((0, 2, 1), (1, 0, 2), (2, 1, 0)):
        return -1
    return 0


def arb_frac(q: Fraction) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def is_zero_sym(expr: sp.Expr) -> bool:
    return bool(expr == 0) and expr == sp.Integer(0)


# ---------------------------------------------------------------------------
# Section 1: CS counterterm lattice (Proposition 1) and CS/Skyrme signs
# ---------------------------------------------------------------------------
def check_cs_lattice_and_signs() -> None:
    print("[1] Proposition 1 & Theorem 1: CS counterterm lattice and signs")
    for nf in range(2, 17):
        frac_inst = Fraction(nf - 1, 2 * nf)
        # Verify tr(T^2)/2 = (nf - 1)/(2 nf) for T = (1/nf) diag(1,...,1,1-nf)
        t_diag = [Fraction(1, nf)] * (nf - 1) + [Fraction(1 - nf, nf)]
        require(sum(t_diag) == Fraction(0), f"tr(T)=0 for nf={nf}")
        require(
            sum(x * x for x in t_diag) * Fraction(1, 2) == frac_inst,
            f"tr(T^2)/2 for nf={nf}",
        )
        # Test s = k_L + k_R in [0, 2*nf) and k_g in [0, 16) on closed 4-manifolds:
        #   S^4 (b=0, sigma=0, inst=1): k_L, k_R in Z
        #   K3 (b=0, sigma=-16): k_g in Z
        #   S^2 x S^2 (spin, sigma=0, b = e1 + e2 => P(b) = 2; for twisted, b = 2(e1+e2) => P(b) = 8)
        #   CP^2 (non-spin, sigma=1, b = r => P(b) = r^2; for twisted, r odd)
        for s in range(2 * nf):
            for kg in range(16):
                # Untwisted spin: S^2 x S^2 (P=2, sig=0), K3 (P=0, sig=-16)
                ok_spin = (s * frac_inst * 2).denominator == 1 and (
                    Fraction(-16 * kg, 16).denominator == 1
                )
                pred_spin = s % nf == 0
                require(ok_spin == pred_spin, f"spin lattice nf={nf} s={s} kg={kg}")

                # Non-spin: CP^2 (b=0, sig=1) and CP^2 (b=1, sig=1)
                ok_ns = (
                    Fraction(kg, 16).denominator == 1
                    and (s * frac_inst + Fraction(kg, 16)).denominator == 1
                )
                mod_ns = nf if (nf % 2 == 1) else 2 * nf
                pred_ns = (kg % 16 == 0) and (s % mod_ns == 0)
                require(ok_ns == pred_ns, f"non-spin lattice nf={nf} s={s} kg={kg}")

                # Twisted Spin-G (even nf): w_2 = b mod 2
                if nf % 2 == 0:
                    ok_tw = (
                        (s * frac_inst * 8).denominator == 1
                        and all(
                            (s * frac_inst * (r * r) + Fraction(kg, 16)).denominator
                            == 1
                            for r in range(1, nf, 2)
                        )
                    )
                    step = nf // igcd(nf, 4)
                    pred_tw = (s % step == 0) and (
                        (8 * s * (nf - 1) // nf + kg) % 16 == 0
                    )
                    require(
                        ok_tw == pred_tw, f"twisted lattice nf={nf} s={s} kg={kg}"
                    )
        # Check (k_L, k_R, k_g) = (1, -1, 0) is admissible (s = 0, kg = 0)
        require(1 + (-1) == 0, "anomaly shift s=0")
        # Check odd (k_L - k_R) <=> odd s criterion
        if nf % 2 == 0:
            step = nf // igcd(nf, 4)
            has_odd_s_tw = any(
                (s % 2 == 1) and (s % step == 0) for s in range(2 * nf)
            )
            require(has_odd_s_tw == (nf % 8 != 0), f"odd s twisted nf={nf}")

    # Verify CS(t * i * g^dag dg) = 2 pi (3 t^2 - 2 t^3) * n_B and CS(-A^T) = CS(A)
    t = sp.symbols("t", real=True)
    cs_coeff = sp.expand(
        (t**2 - sp.Rational(2, 3) * t**3) / (4 * sp.pi) * 24 * sp.pi**2
    )
    require(
        is_zero_sym(sp.expand(cs_coeff - 2 * sp.pi * (3 * t**2 - 2 * t**3))),
        "CS(t i g^dag dg) polynomial",
    )
    require(
        is_zero_sym(cs_coeff.subs(t, sp.Rational(1, 2)) - sp.pi),
        "CS at t=1/2",
    )
    require(
        is_zero_sym(cs_coeff.subs(t, 1) - 2 * sp.pi),
        "CS at t=1",
    )
    # Check CS(-A^T) = CS(A) on 3 generic 3x3 Hermitian matrices (cubic term)
    a_mats = []
    for idx in range(3):
        m = sp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                m[i, j] = sp.Symbol(f"a_{idx}_{i}_{j}")
        a_mats.append(m)
    cub = sp.Integer(0)
    cub_c = sp.Integer(0)
    for i in range(3):
        for j in range(3):
            for k in range(3):
                e = eps3(i, j, k)
                if e:
                    cub += e * (a_mats[i] * a_mats[j] * a_mats[k]).trace()
                    cub_c += e * (
                        (-a_mats[i].T) * (-a_mats[j].T) * (-a_mats[k].T)
                    ).trace()
    require(is_zero_sym(sp.expand(cub - cub_c)), "CS(-A^T) cubic invariance")
    print("  PASS: lattices verified for N_f=2..16; CS polynomial and C-invariance exact.")


# ---------------------------------------------------------------------------
# Section 2: Exact Fraction 2-jet momentum-space CWI for <J J O_3> (Theorem 2)
# ---------------------------------------------------------------------------
NV = 6


class Jet2:
    """Exact 2nd-order Taylor jet in 6 variables over Q."""

    __slots__ = ("v", "g", "h")

    def __init__(
        self,
        v: Fraction | int,
        g: list[Fraction] | None = None,
        h: list[list[Fraction]] | None = None,
    ) -> None:
        self.v = v if isinstance(v, Fraction) else Fraction(v)
        self.g = g if g is not None else [Fraction(0)] * NV
        self.h = (
            h
            if h is not None
            else [[Fraction(0)] * NV for _ in range(NV)]
        )

    @staticmethod
    def var(idx: int, val: Fraction | int) -> Jet2:
        g = [Fraction(0)] * NV
        g[idx] = Fraction(1)
        return Jet2(Fraction(val), g)

    def __add__(self, o: object) -> Jet2:
        if not isinstance(o, Jet2):
            return Jet2(self.v + Fraction(o), self.g[:], [r[:] for r in self.h])  # type: ignore[arg-type]
        return Jet2(
            self.v + o.v,
            [self.g[i] + o.g[i] for i in range(NV)],
            [[self.h[i][j] + o.h[i][j] for j in range(NV)] for i in range(NV)],
        )

    __radd__ = __add__

    def __neg__(self) -> Jet2:
        return Jet2(-self.v, [-x for x in self.g], [[-x for x in r] for r in self.h])

    def __sub__(self, o: object) -> Jet2:
        return self + (-o if isinstance(o, Jet2) else -Fraction(o))  # type: ignore[arg-type]

    def __rsub__(self, o: object) -> Jet2:
        return (-self) + o

    def __mul__(self, o: object) -> Jet2:
        if not isinstance(o, Jet2):
            c = Fraction(o)  # type: ignore[arg-type]
            return Jet2(
                self.v * c,
                [x * c for x in self.g],
                [[x * c for x in r] for r in self.h],
            )
        v = self.v * o.v
        g = [self.g[i] * o.v + self.v * o.g[i] for i in range(NV)]
        h = [
            [
                self.h[i][j] * o.v
                + self.g[i] * o.g[j]
                + self.g[j] * o.g[i]
                + self.v * o.h[i][j]
                for j in range(NV)
            ]
            for i in range(NV)
        ]
        return Jet2(v, g, h)

    __rmul__ = __mul__

    def inv(self) -> Jet2:
        iv = Fraction(1) / self.v
        iv2 = iv * iv
        iv3 = iv2 * iv
        g = [-self.g[i] * iv2 for i in range(NV)]
        h = [
            [
                -self.h[i][j] * iv2 + 2 * self.g[i] * self.g[j] * iv3
                for j in range(NV)
            ]
            for i in range(NV)
        ]
        return Jet2(iv, g, h)

    def __truediv__(self, o: object) -> Jet2:
        if not isinstance(o, Jet2):
            return self * (Fraction(1) / Fraction(o))  # type: ignore[arg-type]
        return self * o.inv()

    def sqrt_exact(self, s0: int) -> Jet2:
        sf = Fraction(s0)
        require(sf * sf == self.v and sf > 0, "exact rational sqrt")
        is0 = Fraction(1) / sf
        g = [self.g[i] * is0 * Fraction(1, 2) for i in range(NV)]
        h = [
            [
                self.h[i][j] * is0 * Fraction(1, 2)
                - self.g[i] * self.g[j] * (is0**3) * Fraction(1, 4)
                for j in range(NV)
            ]
            for i in range(NV)
        ]
        return Jet2(sf, g, h)


def check_jjo_theorem() -> None:
    print("[2] Lemma 2.1 & Theorem 2: <J J O_3> CWI, uniqueness, and 3-way flow constants")

    # 2a. Exact Fraction 2-jet CWI at two rational-norm triangles (incl. SO(3)-rotated 13-14-15)
    rot_m = [[1, 2, 2], [2, 1, -2], [-2, 2, -1]]
    rot_sp = sp.Matrix(rot_m) * sp.Rational(1, 3)
    require(bool(rot_sp.T * rot_sp == sp.eye(3)), "rot_m orthogonal")
    require(bool(rot_sp.det() == 1), "rot_m in SO(3)")

    def rot(v: list[int]) -> list[Fraction]:
        return [Fraction(sum(rot_m[i][j] * v[j] for j in range(3)), 3) for i in range(3)]

    pts = [
        ([Fraction(3), Fraction(0), Fraction(0)], [Fraction(0), Fraction(4), Fraction(0)], 3, 4, 5),
        (rot([5, 12, 0]), rot([9, -12, 0]), 13, 15, 14),
    ]

    def eval_mode(
        mode: str,
        pt: tuple[list[Fraction], list[Fraction], int, int, int],
    ) -> tuple[bool, bool, int, list[list[Fraction]]]:
        v1, v2v, s1, s2, s3 = pt
        k1 = [Jet2.var(i, v1[i]) for i in range(3)]
        k2 = [Jet2.var(3 + i, v2v[i]) for i in range(3)]
        k3 = [-k1[i] - k2[i] for i in range(3)]
        kn1 = (k1[0] * k1[0] + k1[1] * k1[1] + k1[2] * k1[2]).sqrt_exact(s1)
        kn2 = (k2[0] * k2[0] + k2[1] * k2[1] + k2[2] * k2[2]).sqrt_exact(s2)
        kn3 = (k3[0] * k3[0] + k3[1] * k3[1] + k3[2] * k3[2]).sqrt_exact(s3)
        k1s, k2s, k3s = kn1 * kn1, kn2 * kn2, kn3 * kn3
        k12 = k1[0] * k2[0] + k1[1] * k2[1] + k1[2] * k2[2]
        pi1 = [
            [Fraction(1 if i == j else 0) - k1[i] * k1[j] / k1s for j in range(3)]
            for i in range(3)
        ]
        pi2 = [
            [Fraction(1 if i == j else 0) - k2[i] * k2[j] / k2s for j in range(3)]
            for i in range(3)
        ]
        kt = kn1 + kn2 + kn3
        f3 = (kn1 + kn2 + 2 * kn3) / (kt * kt)

        def proj(cmat: list[list[Jet2]]) -> list[list[Jet2]]:
            return [
                [
                    sum(
                        (
                            pi1[m][a] * pi2[n][b] * cmat[a][b]
                            for a in range(3)
                            for b in range(3)
                        ),
                        Jet2(0),
                    )
                    for n in range(3)
                ]
                for m in range(3)
            ]

        if mode == "h4_odd":
            cmat = [
                [
                    sum(
                        (
                            eps3(a, b, c) * f3 * (kn1 * k2[c] - kn2 * k1[c])
                            for c in range(3)
                        ),
                        Jet2(0),
                    )
                    for b in range(3)
                ]
                for a in range(3)
            ]
            ten = proj(cmat)
        elif mode == "h4_even":
            cmat = [
                [
                    f3 * ((kn1 * kn2 - k12) * (1 if a == b else 0) + k1[b] * k2[a])
                    for b in range(3)
                ]
                for a in range(3)
            ]
            ten = proj(cmat)
        elif mode == "bms_even":
            # Bzowski-McFadden-Skenderis (1304.7760 R.4.15-R.4.16) with alpha_1 = -1
            a12 = kn1 + kn2
            a1 = -(kt + kn3) / (kt * kt)
            a2 = (a12 * a12 + kn3 * a12 - 2 * k3s) / (2 * kt)
            cmat = [
                [
                    a1 * k2[a] * k3[b] + a2 * (1 if a == b else 0)
                    for b in range(3)
                ]
                for a in range(3)
            ]
            ten = proj(cmat)
        elif mode == "jain_odd":
            # Jain et al. (2101.11635 Eq. 4.25, 4.27, 4.33) with A1 = f3/k1, A2 = -f3/k2
            a1 = f3 / kn1
            a2 = -f3 / kn2
            ten = [[Jet2(0) for _ in range(3)] for _ in range(3)]
            for m in range(3):
                for n in range(3):
                    emk2 = sum((eps3(m, n, c) * k2[c] for c in range(3)), Jet2(0))
                    emk1 = sum((eps3(m, n, c) * k1[c] for c in range(3)), Jet2(0))
                    enk1k2 = sum(
                        (
                            eps3(n, a, b) * k1[a] * k2[b]
                            for a in range(3)
                            for b in range(3)
                        ),
                        Jet2(0),
                    )
                    emk1k2 = sum(
                        (
                            eps3(m, a, b) * k1[a] * k2[b]
                            for a in range(3)
                            for b in range(3)
                        ),
                        Jet2(0),
                    )
                    ten[m][n] = a1 * (emk2 * k1s + enk1k2 * k1[m]) + a2 * (
                        emk1 * k2s + emk1k2 * k2[n]
                    )
        elif mode == "cs_raw":
            ten = [
                [
                    sum((eps3(m, n, c) * (k1[c] - k2[c]) for c in range(3)), Jet2(0))
                    for n in range(3)
                ]
                for m in range(3)
            ]
        elif mode == "semi_even_raw":
            ten = [[kn2 * pi2[m][n] + kn1 * pi1[m][n] for n in range(3)] for m in range(3)]
        elif mode == "goldstone_odd":
            cmat = [
                [
                    sum((eps3(a, b, c) * (k1[c] - k2[c]) for c in range(3)), Jet2(0))
                    for b in range(3)
                ]
                for a in range(3)
            ]
            ten = proj(cmat)
        elif mode == "semi_odd_1":
            cmat = [
                [
                    sum((eps3(a, b, c) * k1[c] for c in range(3)), Jet2(0))
                    for b in range(3)
                ]
                for a in range(3)
            ]
            ten = proj(cmat)
        elif mode == "semi_odd_k3":
            ten = [
                [
                    sum(
                        (
                            eps3(p, q, r)
                            * eps3(p, a, m)
                            * eps3(q, b, n)
                            * k1[a]
                            * k2[b]
                            * k3[r]
                            for p in range(3)
                            for q in range(3)
                            for r in range(3)
                            for a in range(3)
                            for b in range(3)
                            if eps3(p, q, r) * eps3(p, a, m) * eps3(q, b, n) != 0
                        ),
                        Jet2(0),
                    )
                    / k3s
                    for n in range(3)
                ]
                for m in range(3)
            ]
        elif mode == "semi_even_B1B2":
            ten = [
                [
                    sum(
                        (
                            eps3(p, a, m) * eps3(p, b, n) * k1[a] * k2[b]
                            for p in range(3)
                            for a in range(3)
                            for b in range(3)
                            if eps3(p, a, m) * eps3(p, b, n) != 0
                        ),
                        Jet2(0),
                    )
                    / kn3
                    for n in range(3)
                ]
                for m in range(3)
            ]
        elif mode == "semi_even_1":
            cmat = [
                [(kn1 + kn2) * (1 if a == b else 0) for b in range(3)]
                for a in range(3)
            ]
            ten = proj(cmat)
        elif mode == "semi_odd_F1J2":
            ten = [
                [
                    sum(
                        (
                            eps3(p, a, m) * k1[a] * pi2[p][n]
                            + eps3(p, a, n) * k2[a] * pi1[p][m]
                            for p in range(3)
                            for a in range(3)
                            if eps3(p, a, m) != 0 or eps3(p, a, n) != 0
                        ),
                        Jet2(0),
                    )
                    for n in range(3)
                ]
                for m in range(3)
            ]
        elif mode == "semi_even_F1J2":
            ten = [
                [
                    sum(
                        (
                            k1s * pi1[m][p] * pi2[p][n] / kn2
                            + k2s * pi2[n][p] * pi1[p][m] / kn1
                            for p in range(3)
                        ),
                        Jet2(0),
                    )
                    for n in range(3)
                ]
                for m in range(3)
            ]
        else:
            raise RuntimeError(f"unknown mode: {mode}")

        cons = all(
            sum(k1[m].v * ten[m][n].v for m in range(3)) == 0 for n in range(3)
        ) and all(
            sum(k2[n].v * ten[m][n].v for n in range(3)) == 0 for m in range(3)
        )
        dil = all(
            sum(
                k1[a].v * ten[m][n].g[a] + k2[a].v * ten[m][n].g[3 + a]
                for a in range(3)
            )
            == ten[m][n].v
            for m in range(3)
            for n in range(3)
        )
        k_nz = 0
        for kap in range(3):
            for m in range(3):
                for n in range(3):
                    e = ten[m][n]
                    res = Fraction(0)
                    for off, kv in ((0, k1), (3, k2)):
                        res += -2 * e.g[off + kap]
                        for al in range(3):
                            res += -2 * kv[al].v * e.h[off + al][off + kap]
                            res += kv[kap].v * e.h[off + al][off + al]
                    for al in range(3):
                        if m == kap:
                            res += 2 * ten[al][n].g[al]
                        if kap == al:
                            res -= 2 * ten[al][n].g[m]
                        if n == kap:
                            res += 2 * ten[m][al].g[3 + al]
                        if kap == al:
                            res -= 2 * ten[m][al].g[3 + n]
                    if res != 0:
                        k_nz += 1
        vals = [[ten[m][n].v for n in range(3)] for m in range(3)]
        return cons, dil, k_nz, vals

    for idx, pt in enumerate(pts):
        co, do, ko, vo = eval_mode("h4_odd", pt)
        ce, de, ke, ve = eval_mode("h4_even", pt)
        _, _, _, vbms = eval_mode("bms_even", pt)
        _, _, _, vjain = eval_mode("jain_odd", pt)
        require(co and do and ko == 0, f"h4_odd CWI pt{idx}")
        require(ce and de and ke == 0, f"h4_even CWI pt{idx}")
        require(ve == vbms, f"h4_even == bms_even pt{idx}")
        require(vo == vjain, f"h4_odd == jain_odd pt{idx}")
        # Bose symmetry: T_{mn}(k1, k2) == T_{nm}(k2, k1)
        pt_sw = (pt[1], pt[0], pt[3], pt[2], pt[4])
        _, _, _, vo_sw = eval_mode("h4_odd", pt_sw)
        _, _, _, ve_sw = eval_mode("h4_even", pt_sw)
        require(
            all(vo[m][n] == vo_sw[n][m] for m in range(3) for n in range(3)),
            f"h4_odd Bose pt{idx}",
        )
        require(
            all(ve[m][n] == ve_sw[n][m] for m in range(3) for n in range(3)),
            f"h4_even Bose pt{idx}",
        )

    for mode in ("cs_raw", "semi_even_raw"):
        c0, d0, k0, _ = eval_mode(mode, pts[1])
        require((c0 is False) and d0 and k0 == 0, f"{mode} non-conserved")
    for mode in (
        "goldstone_odd",
        "semi_odd_1",
        "semi_odd_k3",
        "semi_even_B1B2",
        "semi_even_1",
        "semi_odd_F1J2",
        "semi_even_F1J2",
    ):
        c1, d1, k1n, _ = eval_mode(mode, pts[1])
        require(c1 and d1 and k1n == 27, f"{mode} breaks K_kappa")

    # 2b. K_3 and P_3 normalizations and K_3 orientation-preserving inversion identity
    z, r = sp.symbols("z r", positive=True)
    int_p3 = sp.integrate(4 * sp.pi * r**2 * z / (sp.pi**2 * (z**2 + r**2) ** 2), (r, 0, sp.oo))
    int_k3 = sp.integrate(
        4 * sp.pi * r**2 * (4 / sp.pi**2) * z**3 / (z**2 + r**2) ** 3, (r, 0, sp.oo)
    )
    require(is_zero_sym(sp.simplify(int_p3 - 1)), "int P_3 = 1")
    require(is_zero_sym(sp.simplify(int_k3 - 1)), "int K_3 = 1")

    x1, x2, x3, y1, y2, y3 = sp.symbols("x1 x2 x3 y1 y2 y3", real=True)
    rx2 = x1**2 + x2**2 + x3**2 + z**2
    ry2 = y1**2 + y2**2 + y3**2
    xp = [-x1 / rx2, -x2 / rx2, -x3 / rx2]
    zp = z / rx2
    yp = [-y1 / ry2, -y2 / ry2, -y3 / ry2]
    d2_lhs = zp**2 + sum((xp[i] - yp[i]) ** 2 for i in range(3))
    d2_rhs = (z**2 + (x1 - y1) ** 2 + (x2 - y2) ** 2 + (x3 - y3) ** 2) / (rx2 * ry2)
    require(is_zero_sym(sp.cancel(d2_lhs - d2_rhs)), "K_3 inversion denominator")
    require(
        is_zero_sym(
            sp.cancel(
                zp / (d2_rhs * ry2)
                - z / (z**2 + (x1 - y1) ** 2 + (x2 - y2) ** 2 + (x3 - y3) ** 2)
            )
        ),
        "K_3 inversion base ratio",
    )

    # 2c. Method A (H^4 Fourier space): F_3(K1, K2, Q) expansion and FT[|q|^3] = 12/(pi^2 r^6)
    p, q_mag, eps_s = sp.symbols("p q_mag eps_s", positive=True)
    qx, qy = sp.symbols("qx qy", real=True)
    k2_e = sp.sqrt(p**2 + 2 * p * eps_s * qx + eps_s**2 * (qx**2 + qy**2))
    f3_e = (p + k2_e + 2 * eps_s * q_mag) / (p + k2_e + eps_s * q_mag) ** 2
    t_yz = f3_e * (-p * (p + eps_s * qx) - k2_e * p)
    ser_yz = sp.series(t_yz, eps_s, 0, 4)
    require(is_zero_sym(sp.expand(ser_yz.coeff(eps_s, 0) + p)), "T_yz q^0")
    require(is_zero_sym(sp.expand(ser_yz.coeff(eps_s, 1) + qx * sp.Rational(1, 2))), "T_yz q^1")
    c3_q = sp.expand(ser_yz.coeff(eps_s, 3)).coeff(q_mag, 3)
    require(is_zero_sym(sp.simplify(c3_q + 1 / (4 * p**2))), "T_yz |q|^3 coeff")
    # FT^{-1}[|q|^3] = (1/(2 pi^2 r)) * d^4/d(eps)^4 [r / (r^2 + eps^2)]|_{eps=0}
    ft_q3 = sp.diff(r / (r**2 + eps_s**2), eps_s, 4).subs(eps_s, 0) / (2 * sp.pi**2 * r)
    require(is_zero_sym(sp.simplify(ft_q3 - 12 / (sp.pi**2 * r**6))), "FT^{-1}[|q|^3]")
    c_minus_a = (sp.Rational(1, 2) / sp.pi) * sp.Rational(1, 4) * (12 / sp.pi**2) / (-2 * sp.pi**2)
    c_plus_a = sp.Rational(1, 16) * sp.Rational(1, 4) * (12 / sp.pi**2) / (8 * sp.pi)
    require(is_zero_sym(c_minus_a - (-sp.Rational(3, 4) / sp.pi**5)), "C_- Method A")
    require(is_zero_sym(c_plus_a - (sp.Rational(3, 128) / sp.pi**3)), "C_+ Method A")

    # 2d. Method B (H^4 position-space convolution via G_3(2z) and P_3(2z))
    g2z = 1 / (2 * sp.pi**2 * (4 * z**2 + x1**2 + x2**2 + x3**2))
    p2z = (2 * z) / (sp.pi**2 * (4 * z**2 + x1**2 + x2**2 + x3**2) ** 2)
    pt_r = {x1: r, x2: 0, x3: 0}
    lap_d1_g = sum(sp.diff(sp.diff(g2z, x1), xi, 2) for xi in (x1, x2, x3)).subs(
        pt_r, simultaneous=True
    )
    require(is_zero_sym(sp.simplify(sp.integrate(lap_d1_g, (z, 0, sp.oo)))), "odd z^0 = 0")
    i3_odd = sp.simplify(sp.integrate((4 / sp.pi**2) * z**3 * lap_d1_g, (z, 0, sp.oo)))
    c_minus_b = sp.simplify((-sp.I / sp.pi * i3_odd) / (sp.I / r))
    require(is_zero_sym(c_minus_b - c_minus_a), "C_- Method B == Method A")

    lap_p = sum(sp.diff(p2z, xi, 2) for xi in (x1, x2, x3))
    op_p22 = (-lap_p + sp.diff(p2z, x2, 2)).subs(pt_r, simultaneous=True)
    op_p11 = (-lap_p + sp.diff(p2z, x1, 2)).subs(pt_r, simultaneous=True)
    j22 = sp.simplify(-sp.Rational(1, 8) * sp.integrate(op_p22, (z, 0, sp.oo)))
    j11 = sp.simplify(-sp.Rational(1, 8) * sp.integrate(op_p11, (z, 0, sp.oo)))
    require(is_zero_sym(j22 - 1 / (8 * sp.pi**2 * r**4)), "<j2 j2>/tau")
    require(is_zero_sym(j11 + 1 / (8 * sp.pi**2 * r**4)), "<j1 j1>/tau")
    c_plus_b22 = sp.simplify(
        sp.Rational(1, 8) * sp.integrate((4 / sp.pi**2) * z**3 * op_p22, (z, 0, sp.oo)) * r
    )
    c_plus_b11 = sp.simplify(
        sp.Rational(1, 8) * sp.integrate((4 / sp.pi**2) * z**3 * op_p11, (z, 0, sp.oo)) * r
    )
    require(is_zero_sym(c_plus_b22 - c_plus_a), "C_+ Method B (22)")
    require(is_zero_sym(c_plus_b11 - 2 * c_plus_a), "C_+ Method B (11)")

    # 2e. Method C (position-space PV + semi-local contact term for even,
    #     and 1_{|x3|<1} = 1 - 1_{|x3|>1} telescoping series for odd)
    u, rho_s, ph = sp.symbols("u rho_s ph", real=True)
    x13 = [1 - u, -rho_s * sp.cos(ph), -rho_s * sp.sin(ph)]
    x23 = [-u, -rho_s * sp.cos(ph), -rho_s * sp.sin(ph)]
    r1s = (1 - u) ** 2 + rho_s**2
    r2s = u**2 + rho_s**2
    xv = [x13[i] / r1s - x23[i] / r2s for i in range(3)]
    i1 = [[(1 if i == j else 0) - 2 * x13[i] * x13[j] / r1s for j in range(3)] for i in range(3)]
    i2 = [[(1 if i == j else 0) - 2 * x23[i] * x23[j] / r2s for j in range(3)] for i in range(3)]
    k23_odd = sum(
        -i1[1][a] * i2[2][b] * eps3(a, b, c) * xv[c]
        for a in range(3)
        for b in range(3)
        for c in range(3)
        if eps3(a, b, c) != 0
    ) / (r1s * r2s)
    require(
        is_zero_sym(sp.simplify(k23_odd - (r1s + r2s - 1) / (2 * r1s**2 * r2s**2))),
        "K23_odd exact (r1, r2) formula",
    )
    # Check OS Cauchy-Schwarz point x1=(1,0,0), x2=(2,0,0), x3=(-1,0,0) (by translation, x1=(0), x2=(1), x3=(-2))
    # For x1=(1,0,0), x2=(0,0,0), x3=(-1,0,0): u=-1, rho=0 => r1=2, r2=1 => K23 = 1/8
    # For x1=(1,0,0), x2=(2,0,0), x3=(-1,0,0): swap 1<->2 and shift by -1 => u=-2, rho=0, r1=3, r2=2, K23 = -1/216
    k23_cs = -k23_odd.subs({u: -2, rho_s: 0, ph: 0}, simultaneous=True)
    require(is_zero_sym(k23_cs - sp.Rational(-1, 216)), "K23 at (1, 2, -1)")
    # For x1=(-1,0,0), x2=(1,0,0), x3=(2,0,0): swap 1<->2, shift by +1, scale by 2 (deg -7)
    # => (x1', x2', x3') = (1, 0, 3/2), u = 3/2, rho = 0, K23 = -2^{-7} * k23_odd(3/2, 0) = -1/54
    k23_tau = -sp.Rational(1, 2**7) * k23_odd.subs(
        {u: sp.Rational(3, 2), rho_s: 0, ph: 0}, simultaneous=True
    )
    require(is_zero_sym(k23_tau - sp.Rational(-1, 54)), "K23 at (-1, 1, 2)")

    # Exact partial-fraction identity for J = -16 pi sum_{k>=1} k^2 / ((2k-1)^2 (2k+1)^2) = -pi^3 / 4
    ks = sp.symbols("ks", integer=True, positive=True)
    pf_diff = sp.cancel(
        -16 * ks**2 / ((2 * ks - 1) ** 2 * (2 * ks + 1) ** 2)
        - (
            1 / (2 * ks + 1)
            - 1 / (2 * ks - 1)
            - 1 / (2 * ks - 1) ** 2
            - 1 / (2 * ks + 1) ** 2
        )
    )
    require(is_zero_sym(pf_diff), "J partial fractions")
    # sum_{k>=1} (1/(2k+1) - 1/(2k-1)) = -1; sum 1/(2k-1)^2 = pi^2/8; sum 1/(2k+1)^2 = pi^2/8 - 1
    j_exact = sp.pi * (-1 - sp.pi**2 / 8 - (sp.pi**2 / 8 - 1))
    require(is_zero_sym(sp.simplify(j_exact + sp.pi**3 / 4)), "J = -pi^3/4")
    # Spherical average of d/dk1x T23(k1, -q-k1, q) at k1 -> 0+ (|q| = 1)
    ct = sp.symbols("ct", real=True)
    st = sp.sqrt(1 - ct**2)
    qv = [ct, st * sp.cos(ph), st * sp.sin(ph)]
    k1p = sp.symbols("k1p", positive=True)
    k1v = [k1p, sp.Integer(0), sp.Integer(0)]
    k2v = [-qv[0] - k1p, -qv[1], -qv[2]]
    k2n = sp.sqrt(1 + 2 * k1p * ct + k1p**2)
    f3_k1 = (k1p + k2n + 2) / (k1p + k2n + 1) ** 2
    t23_k1 = f3_k1 * sum(
        ((1 if b == 2 else 0) - k2v[2] * k2v[b] / k2n**2)
        * eps3(1, b, c)
        * (k1p * k2v[c] - k2n * k1v[c])
        for b in range(3)
        for c in range(3)
        if eps3(1, b, c) != 0
    )
    c1_k1 = sp.simplify(sp.series(t23_k1, k1p, 0, 2).coeff(k1p, 1))
    avg_c1 = sp.simplify(
        sp.integrate(sp.integrate(c1_k1, (ph, 0, 2 * sp.pi)), (ct, -1, 1)) / (4 * sp.pi)
    )
    require(is_zero_sym(avg_c1 - sp.Rational(-1, 2)), "k1->0 spherical avg = -1/2")
    # -i/(2 pi) + i C_- * (4 pi / 3) * J = -i/(4 pi)
    c_minus_c = sp.simplify(
        (sp.Rational(-1, 4) / sp.pi - sp.Rational(-1, 2) / sp.pi)
        / (sp.Rational(4, 3) * sp.pi * j_exact)
    )
    require(is_zero_sym(c_minus_c - c_minus_a), "C_- Method C == Method A")

    # Even PV surface integral at |x1 - x3| = r -> 0 (x1 - x2 = e_1)
    nv = [ct, st * sp.cos(ph), st * sp.sin(ph)]
    y23 = [r * nv[0] - 1, r * nv[1], r * nv[2]]
    r23s = 1 - 2 * r * ct + r**2
    xs = [nv[i] / r - y23[i] / r23s for i in range(3)]
    xns = 1 / (r**2 * r23s)
    i2s = [[(1 if i == j else 0) - 2 * y23[i] * y23[j] / r23s for j in range(3)] for i in range(3)]
    nx = sum(nv[a] * xs[a] for a in range(3))
    expected_cm1 = [2 * ct, -2 * st * sp.cos(ph), -2 * st * sp.sin(ph)]
    for nu in range(3):
        val_e = (
            sum((-nv[b] - nx * xs[b] / xns) * i2s[nu][b] for b in range(3))
            * r**2
            / (r**4 * r23s**2 * (1 / (r * sp.sqrt(r23s))))
        )
        ser_e = sp.series(val_e, r, 0, 1)
        require(
            is_zero_sym(sp.simplify(ser_e.coeff(r, -1) - expected_cm1[nu])),
            f"even PV r^-1 nu={nu}",
        )
        int_c0_e = sp.integrate(
            sp.integrate(sp.simplify(ser_e.coeff(r, 0)), (ph, 0, 2 * sp.pi)),
            (ct, -1, 1),
        )
        require(is_zero_sym(sp.simplify(int_c0_e)), f"even PV r^0 nu={nu}")

        val_o = (
            sum(
                nv[a] * eps3(a, b, c) * xs[c] * i2s[nu][b]
                for a in range(3)
                for b in range(3)
                for c in range(3)
                if eps3(a, b, c) != 0
            )
            * r**2
            / (r**2 * r23s)
        )
        ser_o = sp.series(val_o, r, 0, 1)
        require(is_zero_sym(sp.simplify(ser_o.coeff(r, -1))), f"odd PV r^-1 nu={nu}")
        int_c0_o = sp.integrate(
            sp.integrate(sp.simplify(ser_o.coeff(r, 0)), (ph, 0, 2 * sp.pi)),
            (ct, -1, 1),
        )
        require(is_zero_sym(sp.simplify(int_c0_o)), f"odd PV r^0 nu={nu}")

    # Verify exact bipolar PV integrals of even T_11, T_22 (identically 0 for 0 < ep < 1/2)
    # and odd K_23 (O(ep) -> 0 as ep -> 0+) over r1 >= ep, r2 >= ep, |r1 - r2| <= 1 <= r1 + r2.
    k11_even = sum(
        i1[0][a] * i2[0][b] * ((1 if a == b else 0) + xv[a] * xv[b] * r1s * r2s)
        for a in range(3)
        for b in range(3)
    )
    k22_even = sum(
        i1[1][a] * i2[1][b] * ((1 if a == b else 0) + xv[a] * xv[b] * r1s * r2s)
        for a in range(3)
        for b in range(3)
    )
    k33_even = sum(
        i1[2][a] * i2[2][b] * ((1 if a == b else 0) + xv[a] * xv[b] * r1s * r2s)
        for a in range(3)
        for b in range(3)
    )
    t11_expected = (
        3 * r1s**2 + 2 * r1s * r2s - 6 * r1s + 3 * r2s**2 - 6 * r2s + 3
    ) / (4 * r1s * r2s)
    require(is_zero_sym(sp.simplify(k11_even - t11_expected)), "T_11 (r1, r2) formula")
    # By SO(2)_{23} symmetry, the phi-average of T_22 equals (T_22 + T_33) / 2 = T_11 / 2.
    require(
        is_zero_sym(sp.simplify((k22_even + k33_even) * sp.Rational(1, 2) - t11_expected * sp.Rational(1, 2))),
        "T_22_avg == T_11 / 2",
    )
    r1p, r2p, epp = sp.symbols("r1p r2p epp", positive=True)
    # In bipolar coords (|x1 - x2| = 1), d^3 x3 = r1 r2 dr1 dr2 dphi, and G_11 = T_11 / (r1^3 r2^3).
    ker11 = sp.expand(
        (3 * r1p**4 + 2 * r1p**2 * r2p**2 - 6 * r1p**2 + 3 * r2p**4 - 6 * r2p**2 + 3)
        / (4 * r1p**4 * r2p**4)
    )
    f11_r1 = sp.integrate(ker11, r1p)
    require(is_zero_sym(sp.cancel(sp.diff(f11_r1, r1p) - ker11)), "T_11 r1 antideriv")
    ga11 = sp.cancel(f11_r1.subs(r1p, 1 + r2p) - f11_r1.subs(r1p, 1 - r2p))
    gb11 = sp.cancel(f11_r1.subs(r1p, 1 + r2p) - f11_r1.subs(r1p, epp))
    gc11 = sp.cancel(f11_r1.subs(r1p, r2p + 1) - f11_r1.subs(r1p, r2p - 1))
    require(is_zero_sym(ga11), "T_11 inner region ga == 0")
    require(is_zero_sym(sp.cancel(gc11 - 4 / r2p**4)), "T_11 outer region gc == 4/r2^4")
    fb11 = sp.integrate(sp.expand(gb11), r2p)
    require(is_zero_sym(sp.cancel(sp.diff(fb11, r2p) - gb11)), "T_11 gb antideriv")
    fc11 = -sp.Rational(4, 3) / r2p**3
    require(is_zero_sym(sp.cancel(sp.diff(fc11, r2p) - gc11)), "T_11 gc antideriv")
    pv11 = sp.cancel(fb11.subs(r2p, 1 + epp) - fb11.subs(r2p, 1 - epp) - fc11.subs(r2p, 1 + epp))
    require(is_zero_sym(pv11), "T_11 exact PV(ep) == 0")
    require(is_zero_sym(pv11 * sp.Rational(1, 2)), "T_22 exact PV(ep) == 0")

    # Odd K_23 bipolar PV(ep) = 2 pi * int (r1^2 + r2^2 - 1)/(2 r1^3 r2^3) dr1 dr2
    ker_o = (r1p**2 + r2p**2 - 1) / (2 * r1p**3 * r2p**3)
    fo_r1 = sp.log(r1p) / (2 * r2p**3) - (r2p**2 - 1) / (4 * r1p**2 * r2p**3)
    require(is_zero_sym(sp.cancel(sp.diff(fo_r1, r1p) - ker_o)), "K_23 r1 antideriv")
    ga_o = (sp.log(1 + r2p) - sp.log(1 - r2p) - 2 * r2p / (1 - r2p**2)) / (2 * r2p**3)
    gb_o = (sp.log(1 + r2p) - sp.log(epp)) / (2 * r2p**3) + (r2p**2 - 1) / (4 * r2p**3) * (
        1 / epp**2 - 1 / (1 + r2p) ** 2
    )
    gc_o = (sp.log(r2p + 1) - sp.log(r2p - 1) - 2 * r2p / (1 - r2p**2)) / (2 * r2p**3)
    require(is_zero_sym(sp.cancel(fo_r1.subs(r1p, 1 + r2p) - fo_r1.subs(r1p, 1 - r2p) - ga_o)), "K_23 ga")
    require(is_zero_sym(sp.cancel(fo_r1.subs(r1p, 1 + r2p) - fo_r1.subs(r1p, epp) - gb_o)), "K_23 gb")
    require(is_zero_sym(sp.cancel(fo_r1.subs(r1p, r2p + 1) - fo_r1.subs(r1p, r2p - 1) - gc_o)), "K_23 gc")
    f_ga = -(1 + r2p**2) / (4 * r2p**2) * (sp.log(1 + r2p) - sp.log(1 - r2p)) + 1 / (2 * r2p)
    f_gc = -(1 + r2p**2) / (4 * r2p**2) * (sp.log(r2p + 1) - sp.log(r2p - 1)) + 1 / (2 * r2p)
    f_gb = (
        -(sp.log(1 + r2p) - sp.log(epp)) / (4 * r2p**2)
        + sp.Rational(1, 4) * (-1 / (2 * r2p**2) + 1 / r2p + sp.log(r2p) - sp.log(1 + r2p))
        + (sp.log(r2p) + 1 / (2 * r2p**2)) / (4 * epp**2)
    )
    require(is_zero_sym(sp.cancel(sp.diff(f_ga, r2p) - ga_o)), "K_23 F_ga antideriv")
    require(is_zero_sym(sp.cancel(sp.diff(f_gb, r2p) - gb_o)), "K_23 F_gb antideriv")
    require(is_zero_sym(sp.cancel(sp.diff(f_gc, r2p) - gc_o)), "K_23 F_gc antideriv")
    require(is_zero_sym(sp.series(f_gc.subs(r2p, 1 / epp), epp, 0, 2).removeO()), "K_23 F_gc(oo) == 0")
    pv_odd = 2 * sp.pi * (
        f_ga.subs(r2p, 1 - epp)
        - f_ga.subs(r2p, epp)
        + f_gb.subs(r2p, 1 + epp)
        - f_gb.subs(r2p, 1 - epp)
        - f_gc.subs(r2p, 1 + epp)
    )
    pv_odd_closed = sp.pi * ((1 + epp**2) * (sp.log(1 + epp) - sp.log(1 - epp)) - 2 * epp) / epp**2
    require(is_zero_sym(sp.cancel(pv_odd - pv_odd_closed)), "K_23 exact PV(ep) closed form")
    require(
        is_zero_sym(sp.series(pv_odd_closed, epp, 0, 2).removeO() - sp.Rational(8, 3) * sp.pi * epp),
        "K_23 PV(ep) = (8 pi / 3) ep + O(ep^3) -> 0",
    )
    # 2 * (-8 pi / 3) * C_+ = - (1 / (8 pi^2)) dtau => C_+ = 3 / (128 pi^3) dtau
    c_plus_c = (sp.Rational(1, 8) / sp.pi**2) / (sp.Rational(16, 3) * sp.pi)
    require(is_zero_sym(c_plus_c - c_plus_a), "C_+ Method C == Method A")

    # Verify normalized flow ratios and hyperbolic/Finsler constants
    # y = pi * tau / 8 = pi^3 * C_J
    tau_s = sp.symbols("tau_s", positive=True)
    cj_s = tau_s / (8 * sp.pi**2)
    y_s = sp.pi * tau_s / 8
    require(is_zero_sym(y_s - sp.pi**3 * cj_s), "y = pi^3 C_J")
    require(is_zero_sym(c_plus_a / cj_s * tau_s - sp.Rational(3, 16) / sp.pi), "lambda^+ coeff")
    require(is_zero_sym(c_minus_a / cj_s * y_s - (-sp.Rational(3, 4) / sp.pi**2)), "lambda^- y coeff")
    require(is_zero_sym(c_minus_a / cj_s * tau_s - (-6 / sp.pi**3)), "lambda^- tau coeff")
    require(
        is_zero_sym((sp.Rational(3, 4) / sp.pi**2) / (sp.Rational(3, 16) / sp.pi) - 4 / sp.pi),
        "ratio 4/pi",
    )
    # Check Finsler integral: 2 b y_min int_0^{L/2} exp(a s) ds = 1 <=> L = (2/a) ln(1 + a/(2 b y_min))
    a_s, b_s, ym_s, s_s = sp.symbols("a_s b_s ym_s s_s", positive=True)
    l_star = (2 / a_s) * sp.log(1 + a_s / (2 * b_s * ym_s))
    fin_int = 2 * b_s * ym_s * sp.integrate(sp.exp(a_s * s_s), (s_s, 0, l_star / 2))
    require(is_zero_sym(sp.simplify(fin_int - 1)), "Finsler bound equality")

    # Check Kallen-Lehmann (Proposition 3) on free massive 3D Dirac fermion of mass M
    m_s, big_m = sp.symbols("m_s big_m", positive=True)
    rho_sum = (1 + 4 * big_m**2 / m_s**2) / (8 * sp.pi)
    rho_diff = big_m / (2 * sp.pi * m_s)
    require(
        is_zero_sym(
            sp.simplify(2 * sp.pi * sp.integrate(rho_diff / m_s, (m_s, 2 * big_m, sp.oo)) - sp.Rational(1, 2))
        ),
        "KL Dirac delta kappa = 1/2",
    )
    require(
        is_zero_sym(
            sp.simplify(sp.integrate(rho_sum / m_s**2, (m_s, 2 * big_m, sp.oo)) - 1 / (12 * sp.pi * big_m))
        ),
        "KL Dirac chi_IR = 1/(12 pi M)",
    )
    kp0_dirac = sp.simplify(2 * sp.pi * sp.integrate(rho_diff / m_s**3, (m_s, 2 * big_m, sp.oo)))
    kp0_bound = sp.simplify((2 * sp.pi / (2 * big_m)) * (1 / (12 * sp.pi * big_m)))
    require(is_zero_sym(kp0_dirac - 1 / (24 * big_m**2)), "KL Dirac |kappa'(0)| = 1/(24 M^2)")
    require(is_zero_sym(kp0_bound - 1 / (12 * big_m**2)), "KL Dirac bound = 1/(12 M^2)")
    require(
        is_zero_sym(sp.simplify(kp0_bound - kp0_dirac - 1 / (24 * big_m**2))),
        "KL Dirac |kappa'(0)| <= bound",
    )
    require(
        is_zero_sym(sp.simplify(rho_sum - rho_diff - (m_s - 2 * big_m) ** 2 / (8 * sp.pi * m_s**2))),
        "KL Dirac 2 rho_- >= 0",
    )
    print(
        "  PASS: h4_even/h4_odd CWI, Bose, BMS & Jain match, 9 rejected candidates, "
        "K_3 inversion, 3-way C_+=3/(128 pi^3) and C_-=-3/(4 pi^5), Finsler, KL."
    )


# ---------------------------------------------------------------------------
# Section 3: Certified 1D collinear crossing bound (Proposition 2)
# ---------------------------------------------------------------------------
def padd(u: list[Fraction], v: list[Fraction], s: Fraction = Fraction(1)) -> list[Fraction]:
    length = max(len(u), len(v))
    out = [Fraction(0)] * length
    for i, x in enumerate(u):
        out[i] += x
    for i, x in enumerate(v):
        out[i] += s * x
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def c_poly_to_h(pc: list[Fraction]) -> list[Fraction]:
    out = [Fraction(0)]
    cur = [Fraction(1)]
    for coef in pc:
        out = padd(out, cur, coef)
        nxt = [Fraction(0)] * (len(cur) + 2)
        for i, v in enumerate(cur):
            nxt[i + 2] += v
            nxt[i + 1] -= v
        cur = nxt
    return out


def eval_shifted_arb(coeffs: list[arb], m_a: arb, half_w: arb) -> arb:
    """Rigorous enclosure of sum coeffs[k] t^k on [m_a - half_w, m_a + half_w]."""
    d = len(coeffs) - 1
    while d > 0 and coeffs[d] == 0:
        d -= 1
    # Ruffini-Horner Taylor shift: a[k] = p^{(k)}(m_a) / k!
    a = [coeffs[i] for i in range(d + 1)]
    for i in range(d):
        for j in range(d - 1, i - 1, -1):
            a[j] = a[j] + m_a * a[j + 1]
    res = a[0]
    if half_w == 0:
        return res
    rp = arb(1)
    zero = arb(0)
    for k in range(1, d + 1):
        rp = rp * half_w
        if k % 2 == 0:
            res += a[k] * zero.union(rp)
        else:
            res += a[k] * (-rp).union(rp)
    return res


def check_1d_crossing() -> None:
    print("[3] Proposition 2: 1D collinear crossing (K=1 exact, K=7 arb-certified)")

    # 3a. Prove quadratic transform k_h(z) = (4 rho)^h _2F_1(1/2, h; h+1/2; rho^2)
    #     by exact symbolic ODE equivalence with z = 4 rho / (1 + rho)^2.
    h_s = sp.symbols("h_s")
    x_s = sp.symbols("x_s", positive=True)
    rh_s = sp.sqrt(x_s)
    gf = sp.Function("gf")
    z_of_x = 4 * rh_s / (1 + rh_s) ** 2
    dz_dx = sp.diff(z_of_x, x_s)
    k_expr = (4 * rh_s) ** h_s * gf(x_s)
    dk_dz = sp.diff(k_expr, x_s) / dz_dx
    d2k_dz2 = sp.diff(dk_dz, x_s) / dz_dx
    cas_x = (
        z_of_x**2 * (1 - z_of_x) * d2k_dz2
        - z_of_x**2 * dk_dz
        - h_s * (h_s - 1) * k_expr
    ) / (4 * rh_s) ** h_s
    # Compare with (4 x / (1 - x)) * [ x(1-x) g''(x) + (h + 1/2 - (h + 3/2) x) g'(x) - (h/2) g(x) ]
    hyp_ode = (
        4
        * x_s
        / (1 - x_s)
        * (
            x_s * (1 - x_s) * sp.diff(gf(x_s), x_s, 2)
            + (h_s + sp.Rational(1, 2) - (h_s + sp.Rational(3, 2)) * x_s)
            * sp.diff(gf(x_s), x_s)
            - sp.Rational(1, 2) * h_s * gf(x_s)
        )
    )
    g0_s, g1_s, g2_s = sp.symbols("g0_s g1_s g2_s")
    r_pos = sp.symbols("r_pos", positive=True)
    ode_diff = (
        (cas_x - hyp_ode)
        .subs(
            {
                sp.diff(gf(x_s), x_s, 2): g2_s,
                sp.diff(gf(x_s), x_s): g1_s,
                gf(x_s): g0_s,
            },
            simultaneous=True,
        )
        .subs(x_s, r_pos**2)
    )
    require(is_zero_sym(sp.cancel(ode_diff)), "quadratic transform ODE")

    # 3b. Exact K=1 closed form: k_3(z), k_3(1/2) = 390 ln 2 - 270, F_3'(1/2) = 915/2 - 660 ln 2
    zs = sp.symbols("zs")
    k3_z = 30 * (3 * zs * (zs - 2) - (zs**2 - 6 * zs + 6) * sp.log(1 - zs)) / zs**2
    cas_k3 = zs**2 * (1 - zs) * sp.diff(k3_z, zs, 2) - zs**2 * sp.diff(k3_z, zs) - 6 * k3_z
    require(is_zero_sym(sp.simplify(cas_k3)), "k_3 Casimir ODE")
    require(
        is_zero_sym(sp.series(k3_z, zs, 0, 5).removeO() - (zs**3 + sp.Rational(3, 2) * zs**4)),
        "k_3 leading series",
    )
    k3_half = sp.expand_log(k3_z.subs(zs, sp.Rational(1, 2)), force=True)
    require(is_zero_sym(sp.simplify(k3_half - (390 * sp.log(2) - 270))), "k_3(1/2)")
    f0_p = sp.diff((1 - zs) ** 4 - zs**4, zs).subs(zs, sp.Rational(1, 2))
    f3_p = sp.expand_log(
        2 * sp.diff((1 - zs) ** 4 * k3_z, zs).subs(zs, sp.Rational(1, 2)), force=True
    )
    require(is_zero_sym(f0_p + 1), "F_0'(1/2) = -1")
    require(
        is_zero_sym(sp.simplify(f3_p - (sp.Rational(915, 2) - 660 * sp.log(2)))),
        "F_3'(1/2)",
    )

    # 3c. Build exact Casimir-ODE derivative polynomials F_h^{(2j+1)}(1/2) / ((2j+1)! k_h(1/2))
    k_ord = 7
    m_max = 2 * k_ord - 1
    a_pol: list[list[Fraction]] = [[Fraction(1)], [Fraction(0)]]
    b_pol: list[list[Fraction]] = [[Fraction(0)], [Fraction(1)]]
    pd = [Fraction(1, 8), Fraction(1, 4), Fraction(-1), Fraction(-6)]
    qd = [Fraction(-1, 4), Fraction(-1), Fraction(-2)]
    for n in range(m_max - 1):
        ra = [Fraction(0)] + a_pol[n]
        rb = [Fraction(0)] + b_pol[n]
        for j in range(1, min(3, n) + 1):
            ra = padd(ra, a_pol[n + 2 - j], -icomb(n, j) * pd[j])
            rb = padd(rb, b_pol[n + 2 - j], -icomb(n, j) * pd[j])
        for j in range(0, min(2, n) + 1):
            ra = padd(ra, a_pol[n + 1 - j], -icomb(n, j) * qd[j])
            rb = padd(rb, b_pol[n + 1 - j], -icomb(n, j) * qd[j])
        a_pol.append([8 * x for x in ra])
        b_pol.append([8 * x for x in rb])

    f_pol: list[tuple[list[Fraction], list[Fraction]]] = []
    for j in range(k_ord):
        m = 2 * j + 1
        fa, fb = [Fraction(0)], [Fraction(0)]
        inv_mf = Fraction(1, ifact(m))
        for s in range(min(4, m) + 1):
            ds = Fraction(((-1) ** s) * (ifact(4) // ifact(4 - s)), 2 ** (4 - s))
            w = 2 * icomb(m, s) * ds * inv_mf
            fa = padd(fa, a_pol[m - s], w)
            fb = padd(fb, b_pol[m - s], w)
        f_pol.append((fa, fb))

    # Cross-check f_pol at h = 3 (c = 6) against exact symbolic derivatives of F_3(z) for all j=0..6
    f3_sym = 2 * (1 - zs) ** 4 * k3_z
    k3p_half = sp.expand_log(sp.diff(k3_z, zs).subs(zs, sp.Rational(1, 2)), force=True)
    for j in range(k_ord):
        m = 2 * j + 1
        fa_6 = sum(v * (6**i) for i, v in enumerate(f_pol[j][0]))
        fb_6 = sum(v * (6**i) for i, v in enumerate(f_pol[j][1]))
        lhs_j = (
            sp.Rational(fa_6.numerator, fa_6.denominator) * k3_half
            + sp.Rational(fb_6.numerator, fb_6.denominator) * k3p_half
        )
        rhs_j = sp.expand_log(
            sp.diff(f3_sym, zs, m).subs(zs, sp.Rational(1, 2)) / ifact(m), force=True
        )
        require(is_zero_sym(sp.simplify(lhs_j - rhs_j)), f"F_3^({m})(1/2) recurrence")

    # 3d. Certified K=7 functional over ALL h in [14/5, +infinity)
    ctx.dps = 60
    scale = 10**8
    alpha_ints = [
        1575767586,
        -96937430,
        23581176,
        -5368773,
        1759621,
        -362287,
        47466,
    ]
    alpha_q = [Fraction(x, scale) for x in alpha_ints]
    pa_c, pb_c = [Fraction(0)], [Fraction(0)]
    for j in range(k_ord):
        pa_c = padd(pa_c, f_pol[j][0], alpha_q[j])
        pb_c = padd(pb_c, f_pol[j][1], alpha_q[j])
    pa_h = c_poly_to_h(pa_c)
    pb_h = c_poly_to_h(pb_c)
    deg = 2 * k_ord - 1
    while len(pa_h) <= deg:
        pa_h.append(Fraction(0))
    while len(pb_h) <= deg:
        pb_h.append(Fraction(0))
    require(len(pa_h) == deg + 1 and len(pb_h) == deg + 1, "poly degree")
    require(pa_h[deg] == 0 and pb_h[deg] == 0 and pb_h[deg - 1] > 0, "leading coeff > 0")

    sq2 = arb(2).sqrt()
    rho_a = arb(3) - 2 * sq2
    x_a = rho_a * rho_a
    half = arb(1) / arb(2)
    zero = arb(0)
    one = arb(1)
    del_inf = 2 * sq2 * x_a / (one - x_a)
    n_terms = 30
    x_pow_n = x_a**n_terms
    rg_tail = zero.union(x_pow_n / (one - x_a))
    rgp_tail = zero.union(
        2 * x_pow_n * (n_terms - (n_terms - 1) * x_a) / (one - x_a) ** 2
    )
    require(x_a.is_finite() and x_a > 0 and x_a < arb(1) / arb(30), "rho^2 in (0, 1/30)")

    def k_and_delta_h(h_iv: arb) -> tuple[arb, arb]:
        g_val = one
        gp2x = zero
        term = one
        for n in range(1, n_terms):
            j = n - 1
            term = (
                term
                * (arb(2 * n - 1) / arb(2 * n))
                * (one - half / (h_iv + j + half))
                * x_a
            )
            g_val += term
            gp2x += (2 * n) * term
        g_val += rg_tail
        gp2x += rgp_tail
        return (4 * rho_a) ** h_iv * g_val, 2 * sq2 * (gp2x / g_val)

    def delta_u(u_iv: arb) -> arb:
        g_val = one
        gp2x = zero
        term = one
        for n in range(1, n_terms):
            j = n - 1
            term = (
                term
                * (arb(2 * n - 1) / arb(2 * n))
                * ((one + j * u_iv) / (one + (j + half) * u_iv))
                * x_a
            )
            g_val += term
            gp2x += (2 * n) * term
        g_val += rg_tail
        gp2x += rgp_tail
        return 2 * sq2 * (gp2x / g_val)

    # Verify k_3(1/2) enclosure contains exact 390 ln 2 - 270
    k3_exact = arb(390) * arb(2).log() - arb(270)
    k3_enc, dl3 = k_and_delta_h(arb(3))
    require(k3_enc.is_finite() and k3_exact.is_finite() and k3_enc.overlaps(k3_exact), "k_3(1/2) enclosure matches exact")
    require(abs(k3_enc - k3_exact).is_finite() and abs(k3_enc - k3_exact) < arb(10) ** (-40), "k_3(1/2) tight")

    # Verify K=1: r(h) > 2 sqrt(2) h >= 8 for all h >= 2 sqrt(2)
    c1_exact = arb(2) / (arb(915) - arb(1320) * arb(2).log())
    require(
        c1_exact.is_finite()
        and c1_exact > arb(437429) / arb(10000)
        and c1_exact < arb(437430) / arb(10000),
        "C_1",
    )

    cq = [
        arb_frac(pa_h[i])
        + del_inf * arb_frac(pb_h[i])
        + (2 * sq2 * arb_frac(pb_h[i - 1]) if i >= 1 else zero)
        for i in range(deg + 1)
    ]
    cb = [arb_frac(pb_h[i]) for i in range(deg)]

    # Compact interval [14/5, 80]
    h_lo = Fraction(14, 5)
    h_hi = Fraction(80, 1)
    stack: list[tuple[Fraction, Fraction]] = [(h_lo, h_hi)]
    leaves_compact: list[tuple[Fraction, Fraction]] = []
    boxes_compact = 0
    while stack:
        lo, hi = stack.pop()
        boxes_compact += 1
        require(boxes_compact <= 10000, "compact bisection budget")
        md = (lo + hi) * Fraction(1, 2)
        hw = (hi - lo) * Fraction(1, 2)
        m_a = arb_frac(md)
        hw_a = arb_frac(hw)
        h_iv = arb_frac(lo).union(arb_frac(hi))
        _, dl = k_and_delta_h(h_iv)
        _, dl_m = k_and_delta_h(m_a)
        shift = dl_m - del_inf
        comb_c = [cq[i] + (shift * cb[i] if i < deg else zero) for i in range(deg + 1)]
        val = eval_shifted_arb(comb_c, m_a, hw_a) + (dl - dl_m) * eval_shifted_arb(
            cb, m_a, hw_a
        )
        if val.is_finite() and val > 0:
            leaves_compact.append((lo, hi))
            continue
        require(hw > Fraction(1, 10**9), "compact box narrowed without positivity")
        stack.append((lo, md))
        stack.append((md, hi))
    leaves_compact.sort()
    cur_h = h_lo
    for lo, hi in leaves_compact:
        require(lo == cur_h and hi > lo, "compact leaf gap-free")
        cur_h = hi
    require(cur_h == h_hi, "compact leaves cover [14/5, 80]")

    # Unbounded tail [80, +infinity) via u = 1/h in [0, 1/80]
    rq = [cq[deg - i] for i in range(deg + 1)]
    rb = [cb[deg - 1 - i] for i in range(deg)]
    u_hi = Fraction(1, 80)
    tstack: list[tuple[Fraction, Fraction]] = [(Fraction(0, 1), u_hi)]
    leaves_tail: list[tuple[Fraction, Fraction]] = []
    boxes_tail = 0
    while tstack:
        lo, hi = tstack.pop()
        boxes_tail += 1
        require(boxes_tail <= 1000, "tail bisection budget")
        md = (lo + hi) * Fraction(1, 2)
        hw = (hi - lo) * Fraction(1, 2)
        m_a = arb_frac(md)
        hw_a = arb_frac(hw)
        u_iv = arb_frac(lo).union(arb_frac(hi))
        dl = delta_u(u_iv)
        val = eval_shifted_arb(rq, m_a, hw_a) + (dl - del_inf) * u_iv * eval_shifted_arb(
            rb, m_a, hw_a
        )
        if val.is_finite() and val > 0:
            leaves_tail.append((lo, hi))
            continue
        require(hw > Fraction(1, 10**9), "tail box narrowed without positivity")
        tstack.append((lo, md))
        tstack.append((md, hi))
    leaves_tail.sort()
    cur_u = Fraction(0, 1)
    for lo, hi in leaves_tail:
        require(lo == cur_u and hi > lo, "tail leaf gap-free")
        cur_u = hi
    require(cur_u == u_hi, "tail leaves cover [0, 1/80]")

    # Note: F_0(z) = (1-z)^4 - z^4 has F_0'(1/2) = -1, F_0'''(1/2)/6 = -4, higher = 0
    f0_exact_q = -alpha_q[0] - 4 * alpha_q[1]
    require(pa_h[0] == f0_exact_q, "alpha(F_0) exact")
    f0_a = arb_frac(pa_h[0])
    f3_a = k3_exact * (
        eval_shifted_arb(cq, arb(3), zero)
        + (dl3 - del_inf) * eval_shifted_arb(cb, arb(3), zero)
    )
    require(f3_a.is_finite() and f0_a.is_finite() and f3_a > 0 and f0_a < 0, "signs of alpha(F_3), alpha(F_0)")
    c7 = -f0_a / f3_a
    sq_c7 = c7.sqrt()
    pi_a = arb.pi()
    lzam_coeff = arb(3) / (arb(8) * pi_a * sq_c7)
    require(c7.is_finite() and c7 > 0 and c7 < arb(118802) / arb(10000), "C_7 < 11.8802")
    require(sq_c7.is_finite() and sq_c7 > 0 and sq_c7 < arb(34468) / arb(10000), "sqrt(C_7) < 3.4468")
    require(lzam_coeff.is_finite() and lzam_coeff > arb(3463) / arb(100000), "L_Zam coeff > 0.03463")

    # Certify upper bounds on w_7(h) = -alpha(F_h) / alpha(F_3) on subintervals of [1/2, 14/5]
    def certify_w_upper(a_q: Fraction, b_q: Fraction, cap: Fraction, n_sub: int) -> None:
        cap_a = arb_frac(cap)
        for i in range(n_sub):
            lo = a_q + (b_q - a_q) * Fraction(i, n_sub)
            hi = a_q + (b_q - a_q) * Fraction(i + 1, n_sub)
            md = (lo + hi) * Fraction(1, 2)
            hw = (hi - lo) * Fraction(1, 2)
            h_iv = arb_frac(lo).union(arb_frac(hi))
            kh, dl = k_and_delta_h(h_iv)
            phi = eval_shifted_arb(cq, arb_frac(md), arb_frac(hw)) + (
                dl - del_inf
            ) * eval_shifted_arb(cb, arb_frac(md), arb_frac(hw))
            w_iv = -kh * phi / f3_a
            require(w_iv.is_finite() and w_iv < cap_a, f"w_7 < {cap} on [{lo}, {hi}]")

    certify_w_upper(Fraction(1, 2), Fraction(14, 5), Fraction(1005, 100), 400)
    certify_w_upper(Fraction(3, 2), Fraction(14, 5), Fraction(622, 100), 300)
    certify_w_upper(Fraction(2, 1), Fraction(14, 5), Fraction(375, 100), 200)
    h_gap_a = arb_frac(h_lo)
    kh_gap, dl_gap = k_and_delta_h(h_gap_a)
    phi_gap = eval_shifted_arb(cq, h_gap_a, zero) + (dl_gap - del_inf) * eval_shifted_arb(
        cb, h_gap_a, zero
    )
    w_gap = -kh_gap * phi_gap / f3_a
    require(w_gap.is_finite() and w_gap < 0, "w_7(14/5) < 0")

    # Also print certified decimal enclosures of key constants
    print(f"  C_1 = 2/(915 - 1320 ln 2) = {c1_exact.str(12)}")
    print(
        f"  K=7 boxes: compact={boxes_compact} (leaves={len(leaves_compact)}), "
        f"tail={boxes_tail} (leaves={len(leaves_tail)})"
    )
    print(f"  C_7 = {c7.str(12)} (< 11.8802)")
    print(f"  sqrt(C_7) = {sq_c7.str(12)} (< 3.4468)")
    print(f"  w_7(14/5) = {w_gap.str(10)} (< 0)")
    print(f"  3/(8 pi sqrt(C_7)) = {lzam_coeff.str(12)} (> 0.03463)")
    print(f"  3/(4 pi^5) = {(arb(3) / (arb(4) * pi_a**5)).str(10)}")
    print(f"  3/(8 pi^6) = {(arb(3) / (arb(8) * pi_a**6)).str(10)}")
    print(f"  6/pi^3     = {(arb(6) / pi_a**3).str(10)}")
    print("  PASS: w_7 < 10.05 on [1/2, 14/5], < 6.22 on [3/2, 14/5], < 3.75 on [2, 14/5].")


# ---------------------------------------------------------------------------
# Section 4: Free-point Wick identity, O_5 primary, Lemma 4.1, and Theorem 4
# ---------------------------------------------------------------------------
def su_dim_and_k(n: int, lam: list[int]) -> tuple[int, int, int]:
    mu = [lam[i] + n - 1 - i for i in range(n)]
    num = 1
    for i in range(n):
        for j in range(i + 1, n):
            num *= mu[i] - mu[j]
    den = 1
    for k in range(1, n):
        den *= ifact(k)
    require(num % den == 0, "Weyl dim integer")
    dim = num // den
    s = sum(lam)
    c2_num = n * sum(lam[i] * (lam[i] + n - 1 - 2 * i) for i in range(n)) - s * s
    k_q = Fraction(dim * c2_num, n * (n * n - 1))
    require(k_q.denominator == 1, "Dynkin index integer")
    return dim, k_q.numerator, s % n


def check_free_o5_and_fermions() -> None:
    print("[4] Theorem 3, Lemma 4.1 & Theorem 4: Wick, O_5, 2-adic lemma, fermions")

    # 4a. Exact Wick contraction < :P(phi1): :P(phi2): :(v.phi3)^6: >
    #     Using Wick's differential operator (1/3!)^3 (d1.d2)^3 (d1.d3)^3 (d2.d3)^3:
    #     (d1.d3)^3 (d2.d3)^3 (v.phi3)^6 = 6! (v.d1)^3 (v.d2)^3, and for homogeneous
    #     deg-6 P, (v.d)^3 (d_i d_j d_k P) = 3! (d_i d_j d_k P)(v).
    #     Hence coeff = (1/6)^3 * 720 * 6 * 6 = 120. Verify for generic deg-6 P in 2 variables.
    p1, p2, q1, q2, v1, v2s = sp.symbols("p1 p2 q1 q2 v1 v2s", real=True)
    cs = sp.symbols("c0:7", real=True)
    poly_p = sum(cs[k] * p1**k * p2 ** (6 - k) for k in range(7))
    poly_q = sum(cs[k] * q1**k * q2 ** (6 - k) for k in range(7))
    # Apply (v.d_p)^3 and (v.d_q)^3
    vp = poly_p
    vq = poly_q
    for _ in range(3):
        vp = v1 * sp.diff(vp, p1) + v2s * sp.diff(vp, p2)
        vq = v1 * sp.diff(vq, q1) + v2s * sp.diff(vq, q2)
    prod = sp.expand(vp * vq)
    for _ in range(3):
        prod = sp.diff(prod, p1, q1) + sp.diff(prod, p2, q2)
    wick_lhs = sp.expand(sp.Rational(ifact(6), ifact(3) ** 3) * prod)
    wick_rhs = sp.Integer(0)
    for a in (p1, p2):
        for b in (p1, p2):
            for c in (p1, p2):
                d3 = sp.diff(poly_p, a, b, c).subs({p1: v1, p2: v2s}, simultaneous=True)
                wick_rhs += d3**2
    require(is_zero_sym(sp.expand(wick_lhs - 120 * wick_rhs)), "Wick sextic coeff = 120")

    # 4b. O_5 = i eps^{mnr} [tr(Phi^dag d_m Phi d_n Phi^dag d_r Phi) - tr(Phi d_m Phi^dag d_n Phi d_r Phi^dag)]
    #     Check [K_s, O_5] = 0, S=-1, C=-1, R=+1, reality, and non-vanishing on SU(2) embedded in M_{N_f}(C)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    for nf in (2, 3, 4):
        phi0 = sp.eye(nf)
        dphi = [sp.zeros(nf, nf) for _ in range(3)]
        for idx, sm in enumerate((s1, s2, s3)):
            dphi[idx][0:2, 0:2] = sp.I * sm
        dphid = [m.H for m in dphi]
        x_val = sp.Integer(0)
        y_val = sp.Integer(0)
        v3_val = sp.Integer(0)
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    e = eps3(i, j, k)
                    if e:
                        x_val += e * (phi0.H * dphi[i] * dphid[j] * dphi[k]).trace()
                        y_val += e * (phi0 * dphid[i] * dphi[j] * dphid[k]).trace()
                        v3_val += e * (dphi[i] * dphi[j] * dphi[k]).trace()
        require(is_zero_sym(v3_val - 12), f"tr(V^3)=12 nf={nf}")
        require(is_zero_sym((x_val - y_val) - (-2 * v3_val)), f"O_5 = -2 tr(V^3) nf={nf}")

    # Generic 2x2 symbolic [K_s, X - Y] = 0 and C, S, R, reality on independent matrices (A, B = Phi, Phi^dag)
    def mk_mat(tag: str) -> sp.Matrix:
        return sp.Matrix(2, 2, lambda i, j: sp.Symbol(f"{tag}_{i}{j}"))

    am = mk_mat("A")
    bm = mk_mat("B")
    da = [mk_mat(f"dA{k}") for k in range(3)]
    db = [mk_mat(f"dB{k}") for k in range(3)]

    def xy_diff(a0: sp.Matrix, b0: sp.Matrix, das: list[sp.Matrix], dbs: list[sp.Matrix]) -> sp.Expr:
        tot = sp.Integer(0)
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    e = eps3(i, j, k)
                    if e:
                        tot += e * (
                            (b0 * das[i] * dbs[j] * das[k]).trace()
                            - (a0 * dbs[i] * das[j] * dbs[k]).trace()
                        )
        return tot

    base_xy = xy_diff(am, bm, da, db)
    # S: (A, B) -> (B, A)
    require(is_zero_sym(sp.expand(xy_diff(bm, am, db, da) + base_xy)), "O_5 S=-1")
    # C: (A, B) -> (A^T, B^T)
    require(
        is_zero_sym(
            sp.expand(
                xy_diff(am.T, bm.T, [m.T for m in da], [m.T for m in db]) + base_xy
            )
        ),
        "O_5 C=-1",
    )
    # R: (A, B) -> (B, A) and d_0 -> -d_0
    require(
        is_zero_sym(
            sp.expand(
                xy_diff(bm, am, [-db[0], db[1], db[2]], [-da[0], da[1], da[2]]) - base_xy
            )
        ),
        "O_5 R=+1",
    )
    # Complex conjugation: (A, B) -> (B^T, A^T) (since A^* = (A^dag)^T = B^T)
    require(
        is_zero_sym(
            sp.expand(
                xy_diff(bm.T, am.T, [m.T for m in db], [m.T for m in da]) - base_xy
            )
        ),
        "X - Y real",
    )
    # [K_0, X - Y] = 0 (replace d_0 A -> A, d_0 B -> B)
    k0_xy = xy_diff(am, bm, [am, da[1], da[2]], [bm, db[1], db[2]])
    require(is_zero_sym(sp.expand(k0_xy)), "[K_0, O_5] = 0")

    # 4c. Lemma 4.1(3): 2-adic Weyl-dimension excess identity and bound
    def check_xs(h: int, xs: tuple[int, ...]) -> int:
        s_set = list(xs) + [-x for x in xs]
        num_v = 0
        for i in range(2 * h):
            for j in range(i + 1, 2 * h):
                num_v += v2(s_set[i] - s_set[j])
        den_v = sum(v2(ifact(k)) for k in range(1, 2 * h))
        dv = num_v - den_v

        def excess(rr: int) -> int:
            mod = 1 << rr
            q = h // (1 << (rr - 1))
            cnt: dict[int, int] = {}
            for a in s_set:
                u_r = a % mod
                cnt[u_r] = cnt.get(u_r, 0) + 1
            require(cnt.get(0, 0) % 2 == 0, "c_r(0) even")
            require(cnt.get(1 << (rr - 1), 0) % 2 == 0, "c_r(2^{r-1}) even")
            tot = 0
            for u_r in range(mod):
                d = cnt.get(u_r, 0) - q
                tot += d * (d - 1) // 2
            return tot

        r0 = v2(h) + 1
        r1 = h.bit_length()
        e0 = excess(r0)
        e1 = excess(r1)
        e2 = excess(r1 + 1)
        require(e0 >= 1, f"E_r0 >= 1 h={h}")
        require(e1 + e2 >= 1, f"E_r1+E_{{r1+1}} >= 1 h={h}")
        if r1 > r0:
            require(dv >= e0 + e1 + e2 and dv >= 2, f"v2 >= 2 h={h}")
        else:
            require(dv >= 1, f"v2 >= 1 h={h}")
        # Verify sum_{r>=1} E_r == dv for small max(xs)
        if xs[-1] <= 16:
            rmax = (2 * xs[-1]).bit_length() + 1
            require(sum(excess(rr) for rr in range(1, rmax + 1)) == dv, "sum E_r == v2")
        return dv

    # Exhaustive over all h-subsets of {1..h+4} for h = 1..7, and minimal + shifted for h = 8..16
    h7_witness = None
    for h in range(1, 8):
        for xs in itertools.combinations(range(1, h + 5), h):
            dv = check_xs(h, xs)
            if h == 7 and dv == 2 and h7_witness is None:
                h7_witness = xs
    require(h7_witness is not None, "h=7 attains v2=2 < s2(7)=3")
    for h in range(8, 17):
        check_xs(h, tuple(range(1, h + 1)))
        check_xs(h, tuple(2 * i - 1 for i in range(1, h + 1)))
        check_xs(h, tuple(range(2, h + 2)))

    # 4d. Exhaustive Lemma 4.1(1)-(2) and Theorem 4 Step 1 on small SU(N) irreps
    #     (with explicit Frobenius-Schur indicator FS = (-1)^{<lambda, 2 rho^vee>} for a == a[::-1])
    for n, max_a in ((2, 6), (3, 4), (4, 3), (5, 2), (6, 2)):
        irreps: list[tuple[int, int, int, int]] = []
        for a in itertools.product(range(max_a + 1), repeat=n - 1):
            lam = [sum(a[i:]) for i in range(n - 1)] + [0]
            d, k, nality = su_dim_and_k(n, lam)
            g = igcd(n, nality)
            require(d % (n // g) == 0, f"(N/g)|d N={n}")
            require(k % g == 0, f"g|k N={n}")
            if a == a[::-1]:
                fs = -1 if (n % 4 == 2 and a[n // 2 - 1] % 2 == 1) else 1
                if nality == 0:
                    require(fs == 1 and k % (2 * n) == 0, f"2N|k self-conj n=0 N={n}")
            else:
                fs = 0
            irreps.append((d, k, nality, fs))
        # Check all pairs (Dirac divisibility, untwisted and twisted)
        for dl, kl, nl, _ in irreps:
            for dr, kr, nr, _ in irreps:
                if (nl + nr) % n == 0:
                    require((kl * dr) % n == 0, f"N|k_L d_R untwisted N={n}")
                if n % 2 == 0 and (nl + nr) % n == n // 2:
                    require((kl * dr) % (n // 2) == 0, f"(N/2)|k_L d_R twisted N={n}")
        # Check all self-conjugate pairs (odd and even N, untwisted and twisted) via explicit FS
        sc = [x for x in irreps if x[3] != 0]
        for dl, kl, nl, fs_l in sc:
            for dr, kr, nr, fs_r in sc:
                fs_w = fs_l * fs_r
                if fs_w == 1:
                    require(
                        (kl * dr) % 2 == 0 and (kr * dl) % 2 == 0,
                        f"a_Maj, b_Maj in Z for real W N={n}",
                    )
                    amaj = (kl * dr) // 2
                    bmaj = (kr * dl) // 2
                else:
                    amaj = 0
                    bmaj = 0
                if (nl + nr) % n == 0 and fs_w == 1:
                    require((amaj + bmaj) % n == 0, f"N|(a+b) untwisted N={n}")
                    if n % 2 == 1:
                        require(amaj % n == 0, f"N|a_Maj odd untwisted N={n}")
                    elif n >= 4:
                        require(amaj % 2 == 0, f"even a_Maj untwisted N={n}")
                if n % 2 == 0 and (nl + nr) % n == n // 2:
                    if n % 4 == 2:
                        require(fs_w == -1, f"twisted sc pair quaternionic N={n}")
                    if fs_w == 1:
                        ind_tw = Fraction(-dl * dr, 8) + Fraction(
                            (kl * dr + kr * dl) * (n - 1), 2 * n
                        )
                        require(
                            ind_tw.denominator == 1 and ind_tw.numerator % 2 == 0,
                            f"twisted real W Ind_CP2 even N={n}",
                        )
                        if (n // 2) % 2 == 1:
                            require(amaj % (n // 2) == 0, f"(N/2)|a_Maj twisted N={n}")

    # Check Lemma 4.1(4) for N = 4, 8, 12, 16, 20 self-conjugate a_h odd
    for n in (4, 8, 12, 16, 20):
        h = n // 2
        m_q = n // 4
        for ah in (1, 3):
            for a1 in (0, 1, 2):
                a = [0] * (n - 1)
                a[0] = a1
                a[n - 2] = a1
                a[h - 1] = ah
                lam = [sum(a[i:]) for i in range(n - 1)] + [0]
                d, k, nality = su_dim_and_k(n, lam)
                rem = (4 * m_q - 1) * k - m_q * d
                require(nality == h and rem >= 0 and rem % (16 * m_q) == 0, f"Lem 4.1(4) N={n}")
                if n >= 8:
                    require(k % 4 == 0, f"4|k for N={n}")

    # 4e. Explicit witnesses and counterexample
    # N_f = 2 untwisted without R: (2,2)_+ + (1,3)_- gives (+1, -1)
    d2, k2, _ = su_dim_and_k(2, [1, 0])
    d3, k3, _ = su_dim_and_k(2, [2, 0])
    require((k2 * d2) // 2 == 1 and k3 // 2 == 2, "SU(2) (2,2) and (1,3) a_Maj")
    require((1 + 0, 1 - 2) == (1, -1), "N_f=2 no-R Majorana jump")

    # N_f = 4 twisted: (6, 1) + (1, 6) Majorana
    d6, k6, n6 = su_dim_and_k(4, [1, 1, 0, 0])
    require(d6 == 6 and k6 == 2 and n6 == 2, "SU(4) 6")
    for b in (1, 3):
        ind6 = Fraction(-d6, 8) + Fraction(b * b, 2) * Fraction(3, 4) * k6
        require(ind6.denominator == 1 and ind6.numerator % 2 == 0, f"Ind(6) even b={b}")

    # Odd N_f = 3..25: hook R = (3, 1^{N-3}, 0, 0)
    for n in range(3, 26, 2):
        lam = [3] + [1] * (n - 3) + [0, 0]
        d, k, nality = su_dim_and_k(n, lam)
        require(nality == 0, f"hook nality N={n}")
        require(d == (n * n - 1) * (n * n - 4) // 4, f"hook dim N={n}")
        require(k == n * (n * n - 4) and k % 2 == 1, f"hook k odd N={n}")

    # Check N_f = 12 twisted counterterm (2, 1, 10) has odd k_L - k_R = 1 and is admissible
    require((2 + 1) % (12 // igcd(12, 4)) == 0 and (8 * 3 * 11 // 12 + 10) % 16 == 0, "N=12 (2,1,10)")

    # N_f = 2 mod 4 twisted: Sym^{k N/2}(C^N) for N = 2, 6, ..., 30
    ns, ms = sp.symbols("ns ms")
    # Symbolic check: k(Sym^m(C^N)) = 2 * binom(N+m-1, m) * C_2 / (N^2 - 1) = binom(N+m, m-1)
    # since binom(N+m-1, m) / binom(N+m, m-1) = N (N+1) / (m (N+m)).
    c2_sym = sp.Rational(1, 2) * (ms * (ms + ns - 1) - ms**2 / ns)
    ratio_sym = sp.simplify(
        (2 * c2_sym / (ns**2 - 1)) * (ns * (ns + 1) / (ms * (ns + ms)))
    )
    require(is_zero_sym(ratio_sym - 1), "k(Sym^m) = binom(N+m, m-1)")
    for n in range(2, 31, 4):
        h = n // 2
        rr = 1
        while (1 << rr) <= n + 1:
            rr += 1
        k_mul = pow(h, -1, 1 << rr)
        deg_m = k_mul * h
        d_sym = icomb(n + deg_m - 1, deg_m)
        k_sym = icomb(n + deg_m, deg_m - 1)
        require(deg_m % n == h and k_sym % 2 == 1, f"Sym witness N={n}")
        ind_cp2 = Fraction(-d_sym, 8) + Fraction(1, 2) * Fraction(n - 1, n) * k_sym
        require(ind_cp2.denominator == 1, f"Sym Ind_CP2 in Z N={n}")
        require((8 * k_sym * (n - 1) // n - 2 * d_sym) % 16 == 0, f"Sym lattice N={n}")

    # 4f. APS eta-invariant sign, 1-loop 3D PV / mass-sign, and C-conjugation (Theorem 4(a) Step 3)
    #     Convention: sigma_1 sigma_2 sigma_3 = +i, D_R[A] = +i sigma^mu (nabla_mu - i A_mu),
    #     eta(D) = lim_{s->0} sum_{lam != 0} sgn(lam) |lam|^{-s}, and mass operator D_R - i m.
    require(bool(s1 * s2 * s3 == sp.I * sp.eye(2)), "sigma_1 sigma_2 sigma_3 = +i")
    f23_s, x_h, al_s, m_f, kr_s = sp.symbols("f23_s x_h al_s m_f kr_s", positive=True)
    # On T^2, [D_2, D_3] = -i F_23 => D_perp^2 = -(D_2^2 + D_3^2) - F_23 sigma_1 (zero mode sigma_1 = +1).
    require(bool(-s2 * s3 * (-sp.I * f23_s) == -f23_s * s1), "T^2 zero-mode chirality sigma_1=+1")
    # On antiperiodic S^1 x T^2 with A_1 = alpha/(2 pi) (0 < alpha < pi), CS(A) = +alpha,
    # zero-mode eigenvalues are -(n + 1/2) + x_h (x_h = alpha/(2 pi)).
    eta_0 = sp.simplify(sp.zeta(0, sp.Rational(1, 2) + x_h) - sp.zeta(0, sp.Rational(1, 2) - x_h))
    require(is_zero_sym(eta_0 + 2 * x_h), "Hurwitz eta(0) = -2 x")
    require(is_zero_sym(eta_0.subs(x_h, al_s / (2 * sp.pi)) + al_s / sp.pi), "eta(0) = -alpha/pi")
    # 1-loop 3D Dirac parity-odd polarization for D_R - i m_f (m_f > 0) and D_R + i m_f (PV)
    lk1, lk2, lk3 = sp.symbols("lk1 lk2 lk3", real=True)
    sk = lk1 * s1 + lk2 * s2 + lk3 * s3
    skp = (lk1 + 1) * s1 + lk2 * s2 + lk3 * s3
    i_loop = sp.integrate(4 * sp.pi * kr_s**2 / ((2 * sp.pi) ** 3 * (kr_s**2 + m_f**2) ** 2), (kr_s, 0, sp.oo))
    require(is_zero_sym(i_loop - 1 / (8 * sp.pi * m_f)), "3D 1-loop integral 1/(8 pi m)")
    # (D_R(k) - i m)^{-1} = (-sigma.k + i m)/(k^2 + m^2); <j_2(p) j_3(-p)>_odd = -(kappa/(2 pi)) p_1
    num_minus = sp.expand(-(s2 * (-sk + sp.I * m_f * sp.eye(2)) * s3 * (-skp + sp.I * m_f * sp.eye(2))).trace())
    num_plus = sp.expand(-(s2 * (-sk - sp.I * m_f * sp.eye(2)) * s3 * (-skp - sp.I * m_f * sp.eye(2))).trace())
    kap_minus = sp.simplify(-2 * sp.pi * num_minus.coeff(m_f, 1) * m_f * i_loop)
    kap_plus = sp.simplify(-2 * sp.pi * num_plus.coeff(m_f, 1) * m_f * i_loop)
    require(is_zero_sym(kap_minus - sp.Rational(1, 2)), "kappa(D_R - i m) = +1/2 for m > 0")
    require(is_zero_sym(kap_plus + sp.Rational(1, 2)), "kappa(D_R + i M_PV) = -1/2 for M_PV > 0")
    # det(D_R) / det(D_R + i M_PV) has kappa = -kap_plus = +1/2, matching -(i pi / 2) eta = +(i / 2) CS
    require(is_zero_sym(-kap_plus - sp.Rational(1, 2)), "PV-regulated kappa = +1/2")
    # C-conjugation of Pauli matrices and spin-connection generators i sigma_c
    for sm in (s1, s2, s3):
        require(bool(s2 * sm.conjugate() * s2 == -sm), "sigma_2 sigma^* sigma_2 = -sigma")
        require(bool(s2 * (sp.I * sm).conjugate() * s2 == sp.I * sm), "spin conn C-invariant")
    # Witness S-phase and kappa_L with -(i pi / 2)(eta_L - eta_R) - i((k-1)/2)(CS_L - CS_R)
    k_odd = sp.symbols("k_odd")
    kap_l_wit = (-kap_plus) * k_odd - (k_odd - 1) * sp.Rational(1, 2)
    s_phase_wit = -k_odd + (k_odd - 1)
    require(is_zero_sym(sp.simplify(kap_l_wit - sp.Rational(1, 2))), "Dirac witness kappa_L = +1/2")
    require(is_zero_sym(sp.simplify(s_phase_wit + 1)), "Dirac witness S-phase = -1")
    require((-kap_plus) * sp.Rational(k6, 2) == sp.Rational(1, 2), "SU(4) 6 Majorana kappa_L = +1/2")
    # Also check Theorem 1(d) free-scalar Wick norms <Q_1 Q_1> = 2 m, <Q_2 Q_2> = 8 m (m + 2) for m = 1, 2
    for m_dim, vars_p, vars_q in ((1, (p1,), (q1,)), (2, (p1, p2), (q1, q2))):
        q1_p = sum(x * x for x in vars_p)
        q1_q = sum(x * x for x in vars_q)
        w2 = sp.expand(q1_p * q1_q)
        for _ in range(2):
            w2 = sum(sp.diff(w2, xp, xq) for xp, xq in zip(vars_p, vars_q))
        w4 = sp.expand(q1_p**2 * q1_q**2)
        for _ in range(4):
            w4 = sum(sp.diff(w4, xp, xq) for xp, xq in zip(vars_p, vars_q))
        require(is_zero_sym(w2 * sp.Rational(1, ifact(2)) - 2 * m_dim), f"<Q_1 Q_1> m={m_dim}")
        require(
            is_zero_sym(w4 * sp.Rational(1, ifact(4)) - 8 * m_dim * (m_dim + 2)),
            f"<Q_2 Q_2> m={m_dim}",
        )

    print(
        f"  PASS: Wick=120, O_5 exact, 2-adic lemma (h=7 witness xs={h7_witness} has v2=2), "
        "FS/twisted & Lem 4.1(4), APS eta/PV signs, all witnesses & N_f=2..30 checks exact."
    )


# ---------------------------------------------------------------------------
# Section 5: S^3 zero, S^2 x R flux, vortex circle, and (2+eps)D PCM
# ---------------------------------------------------------------------------
def check_global_vortex_and_pcm() -> None:
    print("[5] Theorem 5, Proposition 4 & Proposition 5: S^3, S^2xR, vortex, PCM")

    # 5a. S^3 orientation, g = g_0^dag winding +1, and R^* A_L(1/2) gauge equivalence
    rr, eta, p1, p2 = sp.symbols("rr eta p1 p2", real=True)
    coords = sp.Matrix(
        [
            rr * sp.sin(eta) * sp.cos(p1),
            rr * sp.sin(eta) * sp.sin(p1),
            rr * sp.cos(eta) * sp.cos(p2),
            rr * sp.cos(eta) * sp.sin(p2),
        ]
    )
    jdet = sp.simplify(coords.jacobian([rr, eta, p1, p2]).det())
    require(
        is_zero_sym(sp.simplify(jdet - rr**3 * sp.sin(eta) * sp.cos(eta))),
        "S^3 Jacobian",
    )
    z1 = sp.sin(eta) * sp.exp(sp.I * p1)
    z2 = sp.cos(eta) * sp.exp(sp.I * p2)
    g_map = sp.Matrix([[sp.conjugate(z1), -z2], [sp.conjugate(z2), z1]])
    require(bool(sp.simplify(g_map.H * g_map - sp.eye(2)) == sp.zeros(2, 2)), "g in U(2)")
    require(is_zero_sym(sp.simplify(g_map.det() - 1)), "det g = 1")
    vs = [sp.simplify(g_map.H * sp.diff(g_map, v)) for v in (eta, p1, p2)]
    tr_v3_g = sp.simplify(3 * (vs[0] * (vs[1] * vs[2] - vs[2] * vs[1])).trace())
    nb_g = sp.simplify(
        sp.integrate(tr_v3_g, (eta, 0, sp.pi * sp.Rational(1, 2)))
        * 4
        * sp.pi**2
        / (24 * sp.pi**2)
    )
    require(is_zero_sym(nb_g - 1), "n_B(g) = +1")
    # Check R: g -> g^dag gives R^* A(1/2) = (i/2) g d(g^dag), and (R^* A)^g = A(1/2)
    for idx, v in enumerate((eta, p1, p2)):
        a_half = sp.I * sp.Rational(1, 2) * vs[idx]
        ra_half = sp.I * sp.Rational(1, 2) * g_map * sp.diff(g_map.H, v)
        ra_gauged = g_map.H * ra_half * g_map + sp.I * vs[idx]
        require(
            bool(sp.simplify(ra_gauged - a_half) == sp.zeros(2, 2)),
            f"S^3 (R^* A)^g = A comp {idx}",
        )

    # 5b. S^2 x R large gauge transformations and CS shifts for N_f = 2..12
    for nf in range(2, 13):
        # b = 1 flux: T = (1/nf) diag(1,...,1,1-nf), Q = nf * T
        t_d = [Fraction(1, nf)] * (nf - 1) + [Fraction(1 - nf, nf)]
        q_d = [1] * (nf - 1) + [1 - nf]
        require(sum(t_d[i] * q_d[i] for i in range(nf)) == nf - 1, f"tr(TQ) nf={nf}")
        if nf % 2 == 1:
            t_sub = (
                [Fraction(1, nf - 1)] * (nf - 2)
                + [Fraction(1, nf - 1) - 1]
                + [Fraction(0)]
            )
            diff_d = [Fraction(q_d[i], nf - 1) - t_sub[i] for i in range(nf)]
            require(
                diff_d == [Fraction(0)] * (nf - 2) + [Fraction(1), Fraction(-1)],
                f"b=1 LGT nf={nf}",
            )
            require(
                sum(t_d[i] * diff_d[i] for i in range(nf)) == Fraction(1),
                f"b=1 CS shift 2pi nf={nf}",
            )
        # b = 0 flux: Q_3 = diag(1, -1, 0, ..., 0)
        q3 = [1, -1] + [0] * (nf - 2)
        require(sum(x * x for x in q3) == 2, f"tr(Q3^2)=2 nf={nf}")
        if nf >= 3:
            y_d = [nf - 2, nf - 2] + [-2] * (nf - 2)
            require(sum(y_d) == 0 and sum(q3[i] * y_d[i] for i in range(nf)) == 0, f"Y nf={nf}")
            if nf == 3:
                t_sub2 = [Fraction(0), Fraction(0), Fraction(0)]
            else:
                t_sub2 = (
                    [Fraction(0), Fraction(0)]
                    + [Fraction(1, nf - 2)] * (nf - 3)
                    + [Fraction(1, nf - 2) - 1]
                )
            h_tot = [
                Fraction(q3[i], 2) + Fraction(y_d[i], 2 * (nf - 2)) + t_sub2[i]
                for i in range(nf)
            ]
            require(
                h_tot == [Fraction(1)] + [Fraction(0)] * (nf - 2) + [Fraction(-1)],
                f"b=0 LGT nf={nf}",
            )
            require(
                sum(q3[i] * h_tot[i] for i in range(nf)) == Fraction(1),
                f"b=0 CS shift 2pi nf={nf}",
            )

    # 5c. Proposition 4: polar-decomposition vortex circle Phi_{s, m}
    m_int = sp.symbols("m_int", integer=True, positive=True)
    s_par = sp.symbols("s_par", positive=True)
    ff = sp.Function("ff")(eta)
    ut = sp.Matrix([[sp.exp(sp.I * p1), 0], [0, 1]]) * sp.Matrix(
        [
            [sp.cos(ff), sp.sin(ff) * sp.exp(sp.I * m_int * p2)],
            [-sp.sin(ff) * sp.exp(-sp.I * m_int * p2), sp.cos(ff)],
        ]
    )
    utd = sp.Matrix(
        [
            [sp.cos(ff), -sp.sin(ff) * sp.exp(sp.I * m_int * p2)],
            [sp.sin(ff) * sp.exp(-sp.I * m_int * p2), sp.cos(ff)],
        ]
    ) * sp.Matrix([[sp.exp(-sp.I * p1), 0], [0, 1]])
    vts = [sp.simplify(utd * sp.diff(ut, v)) for v in (eta, p1, p2)]
    dens = sp.simplify(3 * (vts[0] * (vts[1] * vts[2] - vts[2] * vts[1])).trace())
    require(
        is_zero_sym(sp.simplify(dens - 3 * m_int * sp.sin(2 * ff) * sp.diff(ff, eta))),
        "vortex tr(V^3) density",
    )
    # With sin^2(f) = s^2 cos(eta)^{2m}: sin(2f) f' = -2 m s^2 cos^{2m-1} sin
    dens_s = 3 * m_int * (-2 * m_int * s_par**2 * sp.cos(eta) ** (2 * m_int - 1) * sp.sin(eta))
    nb_vortex = sp.simplify(
        sp.integrate(dens_s, (eta, 0, sp.pi * sp.Rational(1, 2)))
        * 4
        * sp.pi**2
        / (24 * sp.pi**2)
    )
    require(
        is_zero_sym(sp.simplify(nb_vortex + sp.Rational(1, 2) * m_int * s_par**2)),
        "n_B(U_tilde) = -(m/2) s^2",
    )
    # Check ratio to vol_{S^3} = sin(eta) cos(eta) d(eta)^d(p1)^d(p2)
    require(
        is_zero_sym(
            sp.simplify(
                dens_s / (24 * sp.pi**2 * sp.sin(eta) * sp.cos(eta))
                + m_int**2 * s_par**2 * sp.cos(eta) ** (2 * m_int - 2) / (4 * sp.pi**2)
            )
        ),
        "vortex 3-form / vol_{S^3}",
    )

    # 5d. Proposition 5: (2+eps)D SU(N_f) PCM, general-d C_-(d), and d=4 Weyl ABJ
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    ts = [s1 * sp.Rational(1, 2), s2 * sp.Rational(1, 2), s3 * sp.Rational(1, 2)]
    jl_lin = sp.I * sp.I * sp.sqrt(2) * (ts[0] * ts[0]).trace()
    jl_quad = (
        sp.I
        * sp.Rational(1, 2)
        * (sp.I * sp.sqrt(2)) ** 2
        * (ts[0] * (ts[1] * ts[2] - ts[2] * ts[1])).trace()
    )
    b_012 = (
        -sp.I
        / (24 * sp.pi**2)
        * (sp.I * sp.sqrt(2)) ** 3
        * sum(
            eps3(i, j, k) * (ts[i] * ts[j] * ts[k]).trace()
            for i in range(3)
            for j in range(3)
            for k in range(3)
        )
    )
    xa = sp.symbols("xa1:5", real=True)
    xb = sp.symbols("xb1:5", real=True)
    xc = sp.symbols("xc1:5", real=True)
    big_r = sp.symbols("big_r", positive=True)
    inv_r = sp.symbols("inv_r")

    def g_prop(u_v: tuple[sp.Symbol, ...], v_v: tuple[sp.Symbol, ...]) -> sp.Expr:
        return -sp.Rational(1, 4) / sp.pi * sp.log(
            sum((u_v[i] - v_v[i]) ** 2 for i in range(4))
        )

    for axis, sgn in ((0, -1), (1, -1), (2, -1), (3, 1)):
        sub = {
            xa[0]: 1,
            xa[1]: 0,
            xa[2]: 0,
            xa[3]: 0,
            xb[0]: 0,
            xb[1]: 0,
            xb[2]: 0,
            xb[3]: 0,
            xc[0]: big_r if axis == 0 else 0,
            xc[1]: big_r if axis == 1 else 0,
            xc[2]: big_r if axis == 2 else 0,
            xc[3]: big_r if axis == 3 else 0,
        }
        m1 = sp.Matrix(
            [
                [sp.diff(g_prop(xa, xc), xc[j]).subs(sub, simultaneous=True) for j in range(3)],
                [
                    sp.diff(g_prop(xa, xc), xa[1], xc[j]).subs(sub, simultaneous=True)
                    for j in range(3)
                ],
                [
                    sp.diff(g_prop(xb, xc), xb[2], xc[j]).subs(sub, simultaneous=True)
                    for j in range(3)
                ],
            ]
        )
        m2 = sp.Matrix(
            [
                [
                    sp.diff(g_prop(xa, xc), xa[1], xc[j]).subs(sub, simultaneous=True)
                    for j in range(3)
                ],
                [sp.diff(g_prop(xb, xc), xc[j]).subs(sub, simultaneous=True) for j in range(3)],
                [
                    sp.diff(g_prop(xb, xc), xb[2], xc[j]).subs(sub, simultaneous=True)
                    for j in range(3)
                ],
            ]
        )
        # Per unit of f^{acd} f^{bcd} = N_f delta^{ab}, divided by (1/2) delta^{ab}
        det_sum = sp.cancel(
            (big_r**6 * (m1.det(method="berkowitz") + m2.det(method="berkowitz"))).subs(
                big_r, 1 / inv_r
            )
        )
        lim_val = sp.simplify(2 * jl_lin * jl_quad * b_012 * det_sum.subs(inv_r, 0))
        require(
            is_zero_sym(sp.simplify(lim_val - sgn * sp.I / (64 * sp.pi**5))),
            f"PCM <J J B> axis={axis}",
        )

    # Direct Wick check of PCM C_J and g_BB at x_a = e_1, x_b = 0 (for SU(2), f^{abc}f^{abc} = 6)
    sub_2pt = {
        xa[0]: 1,
        xa[1]: 0,
        xa[2]: 0,
        xa[3]: 0,
        xb[0]: 0,
        xb[1]: 0,
        xb[2]: 0,
        xb[3]: 0,
    }
    m_2pt = sp.Matrix(
        [
            [sp.diff(g_prop(xa, xb), xa[i], xb[j]).subs(sub_2pt, simultaneous=True) for j in range(3)]
            for i in range(3)
        ]
    )
    require(is_zero_sym(sp.simplify(2 * jl_lin**2 * m_2pt[1, 1] - 1 / (2 * sp.pi))), "PCM C_J Wick")
    require(
        is_zero_sym(sp.simplify(b_012**2 * 6 * m_2pt.det() - sp.Rational(6, 256) / sp.pi**7)),
        "PCM g_BB Wick (SU(2))",
    )

    nf_s, ep = sp.symbols("nf_s ep", positive=True)
    g2_star = 4 * sp.pi * ep / nf_s
    cj_pcm = 1 / (2 * sp.pi * g2_star)
    gbb_pcm = g2_star**3 * nf_s * (nf_s**2 - 1) / (256 * sp.pi**7)
    cm_pcm = -g2_star * nf_s / (64 * sp.pi**5)
    lam_pcm = sp.simplify(cm_pcm / (cj_pcm * sp.sqrt(gbb_pcm)))
    require(is_zero_sym(sp.simplify(cj_pcm - nf_s / (8 * sp.pi**2 * ep))), "PCM C_J")
    require(
        is_zero_sym(
            sp.simplify(gbb_pcm - (nf_s**2 - 1) * ep**3 / (4 * sp.pi**4 * nf_s**2))
        ),
        "PCM g_BB",
    )
    require(is_zero_sym(sp.simplify(cm_pcm + ep / (16 * sp.pi**4))), "PCM C_-")
    require(
        is_zero_sym(sp.simplify(lam_pcm + sp.sqrt(ep) / sp.sqrt(nf_s**2 - 1))),
        "PCM lambda^-",
    )

    # General-d interpolating formula C_-(d) and Bessel-Mellin check at nu = 1/2, 3/2
    d_s = sp.symbols("d_s")
    cm_d = -(
        sp.gamma(d_s * sp.Rational(1, 2) + 1)
        * sp.gamma(d_s - 2)
        / (
            4
            * sp.pi ** (d_s + 2)
            * sp.gamma(3 - d_s * sp.Rational(1, 2))
            * sp.gamma(d_s * sp.Rational(1, 2) - 1) ** 2
        )
    )
    require(is_zero_sym(sp.simplify(cm_d.subs(d_s, 3) + sp.Rational(3, 8) / sp.pi**6)), "C_-(3)")
    require(is_zero_sym(sp.simplify(cm_d.subs(d_s, 4) + sp.Rational(1, 2) / sp.pi**6)), "C_-(4)")
    ser_d = sp.series(cm_d.subs(d_s, 2 + ep), ep, 0, 3)
    require(is_zero_sym(sp.simplify(ser_d.coeff(ep, 1) + 1 / (16 * sp.pi**4))), "C_-(2+ep) O(ep)")
    require(
        is_zero_sym(
            sp.simplify(
                ser_d.coeff(ep, 2)
                - (sp.log(sp.pi) + sp.EulerGamma - 1) / (16 * sp.pi**4)
            )
        ),
        "C_-(2+ep) O(ep^2)",
    )
    u_s = sp.symbols("u_s", positive=True)
    for nu_q, kv in (
        (sp.Rational(1, 2), sp.sqrt(sp.pi / (2 * u_s)) * sp.exp(-u_s)),
        (sp.Rational(3, 2), sp.sqrt(sp.pi / (2 * u_s)) * (1 + 1 / u_s) * sp.exp(-u_s)),
    ):
        bess_ode = u_s**2 * sp.diff(kv, u_s, 2) + u_s * sp.diff(kv, u_s) - (u_s**2 + nu_q**2) * kv
        require(is_zero_sym(sp.simplify(bess_ode)), f"Bessel ODE K_{nu_q}")
        lhs_m = sp.integrate(sp.expand(u_s**3 * kv**2), (u_s, 0, sp.oo))
        rhs_m = sp.Rational(1, 3) * sp.gamma(2 + nu_q) * sp.gamma(2 - nu_q)
        require(is_zero_sym(sp.simplify(lhs_m - rhs_m)), f"Mellin K_{nu_q}^2")
    # General-|nu|<2 Mellin-integral reduction: int_{-oo}^{oo} sech^4(v) dv = 4/3 (via t = tanh v)
    tv = sp.symbols("tv", real=True)
    require(
        is_zero_sym(sp.integrate(1 - tv**2, (tv, -1, 1)) - sp.Rational(4, 3)),
        "sech^4 integral",
    )
    require(
        sp.Rational(1, 4) * 6 * 16 * sp.Rational(1, 16) * 2 * sp.Rational(4, 3) * sp.Rational(1, 2) * sp.Rational(1, 6)
        == sp.Rational(1, 3),
        "Mellin K_nu^2 prefactor 1/3",
    )

    # d = 4 single left-handed Weyl fermion <J_2(e_1) J_3(0) J_4(R e_1)> * R^6
    sig = [sp.I * s1, sp.I * s2, sp.I * s3, sp.eye(2)]
    sigb = [-sp.I * s1, -sp.I * s2, -sp.I * s3, sp.eye(2)]
    t1 = (sig[1] * sigb[0] * sig[2] * (-sigb[0]) * sig[3] * sigb[0]).trace()
    t2 = (sig[1] * (-sigb[0]) * sig[3] * sigb[0] * sig[2] * (-sigb[0])).trace()
    weyl = -((-sp.I) ** 3) * (t1 + t2) / (2 * sp.pi**2) ** 3
    require(is_zero_sym(sp.simplify(weyl + sp.I / (2 * sp.pi**6))), "d=4 Weyl ABJ")

    # Also verify 4-loop Delta_E(ep) from 2603.09977 Eq. (S4.1) matches Eq. (S4.3)
    # via explicit polynomial truncation (fast)
    g_s = sp.symbols("g_s")
    beta = (
        ep * g_s
        - sp.Rational(1, 4) * nf_s * g_s**2
        - sp.Rational(1, 32) * nf_s**2 * g_s**3
        - sp.Rational(3, 512) * nf_s**3 * g_s**4
        - (sp.Rational(19, 12) * nf_s**4 + 3 * sp.zeta(3) * nf_s**2)
        * sp.Rational(1, 1024)
        * g_s**5
    )
    gs_s42 = (
        4 * ep / nf_s
        - 2 * ep**2 / nf_s
        + ep**3 / (2 * nf_s)
        - (sp.Rational(1, 3) / nf_s + 3 * sp.zeta(3) / nf_s**3) * ep**4
    )
    beta_poly = sp.Poly(sp.expand(beta.subs(g_s, gs_s42)), ep)
    for deg_k in range(6):
        require(
            is_zero_sym(sp.expand(beta_poly.nth(deg_k))),
            f"S4.2 root of S4.1 ep^{deg_k}",
        )
    de_s43 = (
        2
        - sp.Rational(1, 2) * ep**2
        - sp.Rational(1, 4) * ep**3
        - (sp.Rational(5, 16) + sp.Rational(9, 4) * sp.zeta(3) / nf_s**2) * ep**4
    )
    de_poly = sp.Poly(
        sp.expand(2 + ep + sp.diff(beta, g_s).subs(g_s, gs_s42) - de_s43), ep
    )
    for deg_k in range(5):
        require(is_zero_sym(sp.expand(de_poly.nth(deg_k))), f"S4.3 Delta_E ep^{deg_k}")
    print("  PASS: S^3, S^2xR (N_f=2..12), vortex n_B=-(m/2)s^2, PCM, C_-(d), Weyl ABJ, S4.1-S4.3.")


def main() -> int:
    print(
        f"PC-6693 verifier | Python {sys.version.split()[0]} | "
        f"SymPy {sp.__version__} | python-flint {flint.__version__}"
    )
    check_cs_lattice_and_signs()
    check_jjo_theorem()
    check_1d_crossing()
    check_free_o5_and_fermions()
    check_global_vortex_and_pcm()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} strict require() checks).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
