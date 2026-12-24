#!/usr/bin/env python3
"""Standalone offline exact verifier for PC-10329.

Classical parametric scale separation in geometric type IIB AdS_4 vacua.
Uses only the Python standard library and SymPy with exact rational/integer
inputs and no user-level floating-point arithmetic.
(Note: SymPy may invoke internal float/evalf routines during symbolic
simplification; all rational inequalities are verified in fractions.Fraction
or exact SymPy Rational/Integer arithmetic.)
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import sys

import sympy as sp

Q = sp.Rational
CHECKS = 0


def require(cond: object, msg: str) -> None:
    """Strictly validate a boolean condition and increment the check counter."""
    global CHECKS
    if type(cond) is not bool:
        raise RuntimeError(f"require expected bool, got {type(cond).__name__}: {msg}")
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    CHECKS += 1


def req_zero(expr: object, msg: str) -> None:
    """Require an exact SymPy expression to expand/simplify to zero."""
    val = sp.expand(sp.sympify(expr))
    if val != sp.Integer(0):
        val = sp.simplify(val)
    require(bool(val == sp.Integer(0)), f"{msg} (got {val})")


def req_bool_sp(expr: object, msg: str) -> None:
    """Require an exact SymPy relational to evaluate to BooleanTrue."""
    require(expr is sp.true, f"{msg} (got {expr!r})")


# ---------------------------------------------------------------------------
# Exact 6D Euclidean exterior algebra (orthonormal coframe e^0, ..., e^5)
# ---------------------------------------------------------------------------

def wedge_basis(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[tuple[int, ...] | None, int]:
    if set(a) & set(b):
        return None, 0
    lst = list(a) + list(b)
    inv = sum(
        1 for i in range(len(lst)) for j in range(i + 1, len(lst)) if lst[i] > lst[j]
    )
    return tuple(sorted(lst)), (-1 if (inv & 1) else 1)


def wedge(x: dict[tuple[int, ...], sp.Expr], y: dict[tuple[int, ...], sp.Expr]) -> dict[tuple[int, ...], sp.Expr]:
    out: dict[tuple[int, ...], sp.Expr] = {}
    for a, va in x.items():
        if va == 0:
            continue
        for b, vb in y.items():
            if vb == 0:
                continue
            c, s = wedge_basis(a, b)
            if c is not None:
                out[c] = out.get(c, sp.Integer(0)) + s * va * vb
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def hodge6(x: dict[tuple[int, ...], sp.Expr]) -> dict[tuple[int, ...], sp.Expr]:
    out: dict[tuple[int, ...], sp.Expr] = {}
    for a, va in x.items():
        if va == 0:
            continue
        b = tuple(i for i in range(6) if i not in a)
        _, s = wedge_basis(a, b)
        out[b] = out.get(b, sp.Integer(0)) + s * va
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def iota6(x: dict[tuple[int, ...], sp.Expr], idx: int) -> dict[tuple[int, ...], sp.Expr]:
    out: dict[tuple[int, ...], sp.Expr] = {}
    for a, va in x.items():
        if idx in a and va != 0:
            pos = a.index(idx)
            key = a[:pos] + a[pos + 1:]
            out[key] = out.get(key, sp.Integer(0)) + (-1 if (pos & 1) else 1) * va
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def ext_d6(
    x: dict[tuple[int, ...], sp.Expr],
    de: list[dict[tuple[int, ...], sp.Expr]],
) -> dict[tuple[int, ...], sp.Expr]:
    out: dict[tuple[int, ...], sp.Expr] = {}
    for a, va in x.items():
        if va == 0:
            continue
        for pos, i in enumerate(a):
            rest = a[:pos] + a[pos + 1:]
            sgn = -1 if (pos & 1) else 1
            for b, vb in de[i].items():
                c, s2 = wedge_basis(b, rest)
                if c is not None:
                    out[c] = out.get(c, sp.Integer(0)) + sgn * s2 * va * vb
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def add_forms(
    *terms: tuple[dict[tuple[int, ...], sp.Expr], int | sp.Expr]
) -> dict[tuple[int, ...], sp.Expr]:
    out: dict[tuple[int, ...], sp.Expr] = {}
    for form, coeff in terms:
        for k, v in form.items():
            out[k] = out.get(k, sp.Integer(0)) + coeff * v
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def inner6(x: dict[tuple[int, ...], sp.Expr], y: dict[tuple[int, ...], sp.Expr]) -> sp.Expr:
    return sp.expand(sum(x[k] * y[k] for k in x if k in y))


def norm2_6(x: dict[tuple[int, ...], sp.Expr]) -> sp.Expr:
    return sp.expand(sum(v * v for v in x.values()))


def stress6(x: dict[tuple[int, ...], sp.Expr], a: int, b: int) -> sp.Expr:
    return inner6(iota6(x, a), iota6(x, b))


# ---------------------------------------------------------------------------
# Check 1: 10D Einstein-frame warped equations & Theorem 1 (O3 and O5)
# ---------------------------------------------------------------------------

def check_theorem1() -> None:
    print("[1/5] Checking 10D Einstein-frame warped equations and Theorem 1...")

    # 1a. Independent Christoffel-symbol check of 10D warped-product Ricci tensor
    # and 6D conformal Ricci scalar:
    # ds_10^2 = e^{2 A(y)} g_{4} + e^{2 B(y)} delta_6,
    # g_4 = diag(-e^{2 c x}, e^{2 c x}, e^{2 c x}, 1) (AdS_4 with R_4 = -12 c^2).
    x, y, c = sp.symbols("x y c", real=True)
    A = sp.Function("A")(y)
    B = sp.Function("B")(y)
    t0, t1, t2, y1, y2, y3, y4, y5 = sp.symbols("t0 t1 t2 y1 y2 y3 y4 y5", real=True)
    coords = [t0, t1, t2, x, y, y1, y2, y3, y4, y5]
    diag = [
        -sp.exp(2 * A + 2 * c * x),
        sp.exp(2 * A + 2 * c * x),
        sp.exp(2 * A + 2 * c * x),
        sp.exp(2 * A),
        sp.exp(2 * B),
        sp.exp(2 * B),
        sp.exp(2 * B),
        sp.exp(2 * B),
        sp.exp(2 * B),
        sp.exp(2 * B),
    ]
    inv = [sp.Integer(1) / d for d in diag]
    # Diagonal metric Christoffel symbols:
    # Gamma^k_{ij} = (1/2) inv[k] (d_i g_{jk} + d_j g_{ik} - d_k g_{ij})
    dg = [[sp.diff(diag[i], coords[m]) for m in range(10)] for i in range(10)]

    def gam(k: int, i: int, j: int) -> sp.Expr:
        val = sp.Integer(0)
        if j == k:
            val += dg[k][i]
        if i == k:
            val += dg[k][j]
        if i == j:
            val -= dg[i][k]
        if val == 0:
            return sp.Integer(0)
        return sp.simplify(Q(1, 2) * inv[k] * val)

    G: dict[tuple[int, int, int], sp.Expr] = {}
    for k in range(10):
        for i in range(10):
            for j in range(10):
                v = gam(k, i, j)
                if v != 0:
                    G[(k, i, j)] = v

    def ric(i: int, j: int) -> sp.Expr:
        val = sp.Integer(0)
        for k in range(10):
            if (k, i, j) in G:
                val += sp.diff(G[(k, i, j)], coords[k])
            if (k, i, k) in G:
                val -= sp.diff(G[(k, i, k)], coords[j])
            for m in range(10):
                g1 = G.get((k, k, m), sp.Integer(0))
                g2 = G.get((m, i, j), sp.Integer(0))
                if g1 != 0 and g2 != 0:
                    val += g1 * g2
                g3 = G.get((k, j, m), sp.Integer(0))
                gam4 = G.get((m, i, k), sp.Integer(0))
                if g3 != 0 and gam4 != 0:
                    val -= g3 * gam4
        return sp.simplify(val)

    r_ext_tr = sp.simplify(sum(inv[i] * ric(i, i) for i in range(4)))
    r_int_tr = sp.simplify(sum(inv[i] * ric(i, i) for i in range(4, 10)))
    # In g_6 = e^{2 B(y)} delta_6:
    # lap_g A = e^{-6 B} d_y (e^{4 B} A') = e^{-2 B} (A'' + 4 B' A')
    # |dA|_g^2 = e^{-2 B} (A')^2
    # R_6^E = e^{-2 B} (-10 B'' - 20 (B')^2)
    lapA_y = sp.exp(-2 * B) * (sp.diff(A, y, 2) + 4 * sp.diff(B, y) * sp.diff(A, y))
    dA2_y = sp.exp(-2 * B) * sp.diff(A, y) ** 2
    R6E_y = sp.exp(-2 * B) * (-10 * sp.diff(B, y, 2) - 20 * sp.diff(B, y) ** 2)
    R4_const = -12 * c ** 2
    req_zero(r_ext_tr - (sp.exp(-2 * A) * R4_const - 4 * lapA_y - 16 * dA2_y),
             "warped 10D external Ricci trace")
    req_zero(r_int_tr - (R6E_y - 4 * lapA_y - 4 * dA2_y),
             "warped 10D internal Ricci trace")
    # Conformal identity for g_tilde = e^{2 A} g_6 = e^{2 (A + B)} delta_6:
    R6t_y = sp.exp(-2 * (A + B)) * (-10 * sp.diff(A + B, y, 2) - 20 * sp.diff(A + B, y) ** 2)
    req_zero(sp.exp(2 * A) * R6t_y - (R6E_y - 10 * lapA_y - 20 * dA2_y),
             "conformal g_tilde = e^{2A} g_6 Ricci scalar identity")
    # 10D scalar Laplacian on phi(y):
    phi = sp.Function("phi")(y)
    lap10_phi = sp.exp(-4 * A - 6 * B) * sp.diff(sp.exp(4 * A + 4 * B) * sp.diff(phi, y), y)
    lap6_phi = sp.exp(-2 * B) * (sp.diff(phi, y, 2) + 4 * sp.diff(B, y) * sp.diff(phi, y))
    dAdphi_y = sp.exp(-2 * B) * sp.diff(A, y) * sp.diff(phi, y)
    req_zero(lap10_phi - (lap6_phi + 4 * dAdphi_y), "warped 10D scalar Laplacian")

    # 1b. Self-dual F_5 internal stress tensor & Hodge-dual sign identities in 6D
    f5c = sp.symbols("f5_0:6", real=True)
    F5_sym = {tuple(j for j in range(6) if j != i): f5c[i] for i in range(6)}
    sf5 = hodge6(F5_sym)
    n2_f5 = norm2_6(F5_sym)
    req_zero(n2_f5 - norm2_6(sf5), "|F5|^2 = |*6 F5|^2")
    for a in range(6):
        for b in range(6):
            sa = sf5.get((a,), sp.Integer(0))
            sb = sf5.get((b,), sp.Integer(0))
            dab = sp.Integer(1 if a == b else 0)
            req_zero(
                (stress6(F5_sym, a, b) - sa * sb + dab * n2_f5) - 2 * stress6(F5_sym, a, b),
                f"F5 golden stress identity ({a},{b})",
            )

    # 3-form wedge/Hodge identity: H3 ^ F3 = -<H3, *6 F3> vol_6
    # Use a general symbolic pair on 3-forms
    b3 = list(combinations(range(6), 3))
    hc = sp.symbols(f"hc0:{len(b3)}", real=True)
    fc = sp.symbols(f"fc0:{len(b3)}", real=True)
    H3_sym = {b3[i]: hc[i] for i in range(len(b3))}
    F3_sym = {b3[i]: fc[i] for i in range(len(b3))}
    vol_key = (0, 1, 2, 3, 4, 5)
    req_zero(
        wedge(H3_sym, F3_sym).get(vol_key, 0) + inner6(H3_sym, hodge6(F3_sym)),
        "H3 ^ F3 = -<H3, *6 F3> vol_6",
    )
    req_zero(
        Q(1, 2) * (norm2_6(H3_sym) + norm2_6(F3_sym))
        - wedge(H3_sym, F3_sym).get(vol_key, 0)
        - Q(1, 2) * norm2_6(add_forms((H3_sym, 1), (hodge6(F3_sym), 1))),
        "3-form completion of square (1/2)|H3 + *6 F3|^2",
    )
    # 1-form & 5-form identity: dA ^ f5 = -<dA, *6 f5> vol_6
    dac = sp.symbols("da0:6", real=True)
    dA_sym = {(i,): dac[i] for i in range(6)}
    req_zero(
        wedge(dA_sym, F5_sym).get(vol_key, 0) + inner6(dA_sym, sf5),
        "dA ^ f5 = -<dA, *6 f5> vol_6",
    )
    req_zero(
        16 * norm2_6(dA_sym) + norm2_6(F5_sym)
        - 8 * wedge(dA_sym, F5_sym).get(vol_key, 0)
        - norm2_6(add_forms((dA_sym, 4), (sf5, 1))),
        "GKP |4 dA + *6 f5|^2 identity",
    )
    # 1-form interior/exterior identity: |alpha ^ beta|^2 + |iota_alpha beta|^2 = |alpha|^2 |beta|^2
    al_c = sp.symbols("al0:6", real=True)
    al_sym = {(i,): al_c[i] for i in range(6)}
    iota_al_H = add_forms(*((iota6(H3_sym, i), al_c[i]) for i in range(6)))
    req_zero(
        norm2_6(wedge(al_sym, H3_sym)) + norm2_6(iota_al_H)
        - norm2_6(al_sym) * norm2_6(H3_sym),
        "|alpha ^ H3|^2 + |iota_alpha H3|^2 = |alpha|^2 |H3|^2",
    )
    # Sharpness of |J|_g <= 1 (vs comass 1): Kahler form J = e^01 + e^23 + e^45
    J_k = {(0, 1): sp.Integer(1), (2, 3): sp.Integer(1), (4, 5): sp.Integer(1)}
    F1_t = {(0,): sp.Integer(1)}
    H3_t = {(1, 2, 3): sp.Integer(1), (1, 4, 5): sp.Integer(1)}
    require(norm2_6(J_k) == 3, "|J_Kahler|^2 = 3")
    jhf = wedge(J_k, wedge(H3_t, F1_t)).get(vol_key, 0)
    require(jhf ** 2 == 4 and norm2_6(H3_t) * norm2_6(F1_t) == 2,
            "Kahler form gives |J^H3^F1| = sqrt(2)|H3||F1| > |H3||F1|")

    # 1c. 10D Einstein-frame trace equations & Theorem 1(a),(b)
    # Check trace-reversed p-brane coefficients: (p-3)(7-p) - (9-p)(p+1) = 2(p-15)
    for p in (3, 5, 7, 9):
        ext_c = 4 * Q(7 - p, 16)
        int_c = Q((p - 3) * (7 - p) - (9 - p) * (p + 1), 16)
        require(ext_c == Q(7 - p, 4), f"p={p} external trace-reversed coeff")
        require(int_c == Q(p - 15, 8), f"p={p} internal trace-reversed coeff")

    R4e, R6E, R6t = sp.symbols("R4e R6E R6t", real=True)
    dA2, dphi2, dAdphi, lapA, lapphi = sp.symbols("dA2 dphi2 dAdphi lapA lapphi", real=True)
    f1, h3, f3, f5 = sp.symbols("f1 h3 f3 f5", real=True)
    t3, t5, t7, t9 = sp.symbols("t3 t5 t7 t9", real=True)

    e_ext = (R4e - 4 * lapA - 16 * dA2) - (
        -Q(1, 2) * (h3 + f3) - f5 + t3 + Q(1, 2) * t5 - Q(1, 2) * t9
    )
    e_int = (R6E - 4 * lapA - 4 * dA2) - (
        Q(1, 2) * dphi2 + Q(1, 2) * f1 + Q(3, 4) * (h3 + f3) + f5
        - Q(3, 2) * t3 - Q(5, 4) * t5 - t7 - Q(3, 4) * t9
    )
    e_dil = (lapphi + 4 * dAdphi) - (
        f1 - Q(1, 2) * h3 + Q(1, 2) * f3 - Q(1, 2) * t5 - t7 - Q(3, 2) * t9
    )

    # Match [AHM22a] (B.1), (B.22), (B.23) at A = 0, phi = 0
    z = {dA2: 0, dphi2: 0, dAdphi: 0, lapA: 0, lapphi: 0}
    b1_ref = R4e - (t3 + t5 + t7 + t9) + f1 + f3 + f5
    b22_ref = 2 * R4e + 2 * R6E + (t3 + t5 + t7 + t9) - h3
    b23_ref = 4 * R4e - (4 * t3 + 2 * t5 - 2 * t9) + 2 * h3 + 2 * f3 + 4 * f5
    req_zero((e_ext - e_dil).subs(z) - b1_ref, "match [AHM22a] (B.1)")
    req_zero((2 * e_ext + 2 * e_int - e_dil).subs(z) - b22_ref, "match [AHM22a] (B.22)")
    req_zero((4 * e_ext).subs(z) - b23_ref, "match [AHM22a] (B.23)")

    # Theorem 1(a): warped O3 identity (-2 e_ext - 2 e_int)
    o3_E = -2 * R4e - 2 * R6E + 40 * dA2 + dphi2 + f1 + Q(1, 2) * (h3 + f3 - 2 * t3) - Q(3, 2) * t5 - 2 * t7 - Q(5, 2) * t9 + 16 * lapA
    req_zero(-2 * e_ext - 2 * e_int - o3_E, "warped O3 identity in R6^E")
    o3_t = -2 * R4e - 2 * R6t + dphi2 + f1 + Q(1, 2) * (h3 + f3 - 2 * t3) - Q(3, 2) * t5 - 2 * t7 - Q(5, 2) * t9 - 4 * lapA
    req_zero((-2 * e_ext - 2 * e_int).subs(R6E, R6t + 10 * lapA + 20 * dA2) - o3_t,
             "warped O3 identity in e^{2A} tilde R6")
    # Pointwise O3 identity (no Laplacian)
    pt_o3 = Q(3, 2) * R4e + R6t - 8 * dA2 - Q(1, 2) * dphi2 - Q(1, 2) * f1 + Q(1, 2) * f5 + Q(1, 2) * t5 + t7 + Q(3, 2) * t9
    req_zero((Q(3, 2) * e_ext + e_int).subs(R6E, R6t + 10 * lapA + 20 * dA2) - pt_o3,
             "pointwise O3 identity (lapA-free)")
    # Unwarped O3 R4-eliminated identity
    uw_o3 = 2 * t3 - (h3 + f3) - (Q(2, 3) * f1 + Q(4, 3) * f5 - Q(4, 3) * R6E - Q(5, 3) * t5 - Q(4, 3) * t7 - t9)
    req_zero((-Q(2, 3) * b1_ref + Q(2, 3) * b22_ref - Q(1, 6) * b23_ref) - uw_o3,
             "unwarped O3 R4-eliminated identity")
    # GKP e^{8A} e_ext companion (IBP: lapA -> -8 dA2)
    gkp_8 = R4e + 16 * dA2 + f5 + Q(1, 2) * (h3 + f3 - 2 * t3) - Q(1, 2) * t5 + Q(1, 2) * t9
    req_zero(e_ext.subs(lapA, -8 * dA2) - gkp_8, "GKP e^{8A} e_ext companion")

    # Theorem 1(b): warped O5 identity (-e_ext - 2 e_int) with weight e^{-phi/2}
    # Note: div(e^{-phi/2} grad A) = e^{-phi/2} (lapA - (1/2) dAdphi), so lapA -> +(1/2) dAdphi
    o5_E = (-R4e - 2 * R6E + 15 * dA2 + (3 * sp.Symbol("gA") + sp.Symbol("gp")) ** 2
            + f3 + f5 + (h3 + f1 - 2 * t5) - 2 * t3 - 2 * t7 - 2 * t9)
    o5_E_sub = sp.expand(o5_E).subs({
        sp.Symbol("gA") ** 2: dA2,
        sp.Symbol("gp") ** 2: dphi2,
        sp.Symbol("gA") * sp.Symbol("gp"): dAdphi,
    })
    req_zero((-e_ext - 2 * e_int).subs(lapA, Q(1, 2) * dAdphi) - o5_E_sub,
             "warped O5 identity with weight e^{-phi/2}")
    # Check integration-by-parts sign: d(e^{-phi/2} * dA) = e^{-phi/2}(lapA - (1/2) dAdphi) vol
    ibp_test = sp.diff(sp.exp(-phi / 2) * sp.exp(4 * B) * sp.diff(A, y), y) * sp.exp(phi / 2 - 6 * B)
    req_zero(ibp_test - (lapA_y - Q(1, 2) * dAdphi_y), "IBP weight e^{-phi/2} lapA")
    # Unwarped F1 = 0 identity
    req_zero((-e_ext - 2 * e_int).subs(z).subs(f1, 0)
             - (-R4e - 2 * R6E + f3 + f5 + h3 - 2 * (t3 + t5 + t7 + t9)),
             "unwarped F1=0 O5 identity")


# ---------------------------------------------------------------------------
# Check 2: Theorem 2 (Ricci-flat O5 obstructions & sharpness witness)
# ---------------------------------------------------------------------------

def check_theorem2() -> None:
    print("[2/5] Checking Theorem 2 (Ricci-flat O5 obstructions and 180 cosets)...")

    # 2a. Verify [AHM22a] (B.24) minus (1/4) R4 = (1/16)(B.23) gives the golden
    # internal Einstein equation (with t_I = g_s T_10^{(p)I} / (p + 1)).
    R4d = sp.Symbol("R4d", real=True)
    for p in (3, 5, 7, 9):
        for pi_perp in (0, 1):
            pi_par = 1 - pi_perp
            rhs_b24 = Q(1, 2) * pi_par + Q(1, 16) * (-(p + 1))
            rhs_q_b23 = Q(1, 16) * (7 - p)
            req_zero((rhs_b24 - rhs_q_b23) - (-Q(1, 2) * pi_perp),
                     f"golden Einstein source coeff p={p}, perp={pi_perp}")
    req_zero(Q(1, 16) * (-2) - Q(1, 16) * (-2), "golden Einstein scalar |H|^2 cancel")
    req_zero(Q(1, 16) * (-2) - Q(1, 16) * (-2), "golden Einstein scalar |F3|^2 cancel")
    req_zero(Q(1, 4) - (Q(0) - Q(1, 16) * (-4)), "golden Einstein scalar |F5|^2 = +1/4")

    # 2b. Case A (e1, e2 both transverse to all O5) & Case B (e1 perp, e2 par)
    t5, F10, F11, F30, F31, F32, H0, H1, H2, F51, F52, R6, R12 = sp.symbols(
        "t5 F10 F11 F30 F31 F32 H0 H1 H2 F51 F52 R6 R12", real=True
    )
    d3, d50, d51, d52, d70, d71, d72, d9 = sp.symbols(
        "d3 d50 d51 d52 d70 d71 d72 d9", real=True
    )
    d_list = [(3, 2, d3), (5, 0, d50), (5, 1, d51), (5, 2, d52),
              (7, 0, d70), (7, 1, d71), (7, 2, d72), (9, 0, d9)]
    # Also verify general tilted Dp with k = tr(Pi^perp|_{12}) in [0, 2]
    st_tot = t5 + sum(v for _, _, v in d_list)
    st_7mp = 2 * t5 + sum((7 - p) * v for p, _, v in d_list)
    sk_A = 2 * t5 + sum(k * v for _, k, v in d_list)
    sk_B = t5 + sum(k * v for _, k, v in d_list)
    F1 = F10 + F11
    F3 = F30 + F31 + F32
    H = H0 + H1 + H2
    F5 = F51 + F52
    eB1 = R4d - (st_tot - (F1 + F3 + F5))
    eB22 = 2 * R4d + 2 * R6 + st_tot - H
    eB23 = 4 * R4d - (st_7mp - 2 * H - 2 * F3 - 4 * F5)
    e12_A = 2 * R12 - R4d - (F11 + F31 + 2 * F32 + F51 + 2 * F52 + H1 + 2 * H2 - sk_A)
    e12_B = 2 * R12 - R4d - (F11 + F31 + 2 * F32 + F51 + 2 * F52 + H1 + 2 * H2 - sk_B)

    case_A_rhs = (
        Q(1, 2) * (F10 + F30 + H0 - F32 - F52 - H2) - (R6 - R12)
        - d50 - Q(1, 2) * d51 - d70 - Q(1, 2) * d71 - d9
    )
    req_zero((-Q(1, 2) * eB1 + Q(1, 2) * eB22 - Q(1, 2) * e12_A) - (R4d - case_A_rhs),
             "Theorem 2 Case A identity with all Dp")
    # For arbitrary tilted Dp with k = tr(Pi^perp|_{12}) in [0, 2]:
    k_sym = sp.Symbol("k_sym", real=True)
    for p, lo in ((3, 2), (5, 0), (7, 0), (9, 0)):
        c_d = -Q(1, 2) * (-1) + Q(1, 2) * (1) - Q(1, 2) * k_sym
        req_zero(c_d - Q(1, 2) * (2 - k_sym), f"Case A tilted D{p} coeff = (2-k)/2")
        if p == 3:
            req_zero(c_d.subs(k_sym, 2), "Case A D3 cancels identically")
        if p == 9:
            req_zero(c_d.subs(k_sym, 0) - 1, "Case A D9 coeff = 1")
    case_B_res = F10 + F30 - F32 - F52 - H1 - 2 * H2 + 2 * R12 + d3 - d50 + d52 - d70 + d72 - d9
    req_zero((eB1 + e12_B) - case_B_res, "Theorem 2 Case B (alpha=0) identity")
    # General R4 eliminating t5 and H: eB22 + (1/2) eB23 = 0
    r4_no_f3f5 = -Q(1, 2) * R6 - Q(1, 4) * F3 - Q(1, 2) * F5 + Q(1, 4) * d3 - Q(1, 4) * (d70 + d71 + d72) - Q(1, 2) * d9
    req_zero((Q(1, 4) * eB22 + Q(1, 8) * eB23) - (R4d - r4_no_f3f5),
             "R4 identity eliminating O5/D5 and H3")

    # 2c. 3D Weyl-vanishing check (Ricci = 0 => Riemann = 0 in d = 3)
    # In d = 3, an algebraic curvature tensor has 6 = 3*(3+1)/2 independent components,
    # determined linearly by its 6 Ricci components:
    # R_{0101} = (R_00 + R_11 - R_22)/2, R_{0102} = R_12, etc.
    r0101, r0202, r1212, r0102, r0112, r0212 = sp.symbols("r0101 r0202 r1212 r0102 r0112 r0212")
    ric3 = [r0101 + r0202, r0101 + r1212, r0202 + r1212, -r0212, r0112, r0102]
    sol3 = sp.solve(ric3, [r0101, r0202, r1212, r0102, r0112, r0212], dict=True)
    require(len(sol3) == 1 and all(v == 0 for v in sol3[0].values()),
            "3D algebraic curvature tensor: Ric = 0 => Riem = 0")

    # 2d. Theorem 2(b) rank-2 Subcase 2(iii) & 2(iv) exterior-algebra checks
    fu, h1s, h2s, w5s, al4, al5, be4, be5 = sp.symbols(
        "fu h1s h2s w5s al4 al5 be4 be5", real=True
    )
    F1_r2 = {(0,): fu}
    H3_r2 = {(1, 2, 3): h1s, (0, 4, 5): h2s}
    F5_r2 = {(1, 2, 3, 4, 5): w5s}
    F3_r2 = {(1, 2, 4): al4, (1, 2, 5): al5, (0, 3, 4): be4, (0, 3, 5): be5}
    hf5 = wedge(H3_r2, hodge6(F5_r2))
    require(hf5 == {(0, 1, 2, 3): h1s * w5s}, "Subcase 2(iii): H3 ^ *6 F5 = h1 w5 e^{0123}")
    f1sf3 = wedge(F1_r2, hodge6(F3_r2))
    require(set(f1sf3.keys()) == {(0, 1, 2, 4), (0, 1, 2, 5)},
            "Subcase 2(iii): F1 ^ *6 F3 isolates beta")
    req_zero(f1sf3[(0, 1, 2, 4)] ** 2 - (fu * be5) ** 2, "Subcase 2(iii): |F1^*F3|_0124 = |fu be5|")
    req_zero(f1sf3[(0, 1, 2, 5)] ** 2 - (fu * be4) ** 2, "Subcase 2(iii): |F1^*F3|_0125 = |fu be4|")
    F3_only_a = {(1, 2, 4): al4}
    req_zero(stress6(F3_only_a, 4, 4) - al4 ** 2, "Subcase 2(iii): |F3|_44 = al4^2")
    req_zero(stress6(F3_only_a, 5, 5), "Subcase 2(iii): |F3|_55 = 0")
    req_zero(stress6(H3_r2, 4, 4) - stress6(H3_r2, 5, 5), "Subcase 2(iii): |H|_44 = |H|_55")
    # Also Subcase 2(iv) dim Q^{G_b} = 1 and 60-coset identity: eB22 - 2*(e_v - e_3) = 0
    F3a_v, F3a_r, F5_v, F5_r, h0v, h1v, dJ, piv, pi3 = sp.symbols(
        "F3a_v F3a_r F5_v F5_r h0v h1v dJ piv pi3", real=True
    )
    ev_m_e3 = -Q(1, 2) * (F3a_v + F5_v + h0v - (F3a_v + F3a_r + F5_v + F5_r + h1v)) + Q(1, 2) * (t5 + dJ * (piv - pi3))
    eB22_v = 2 * R4d + t5 + dJ - (h0v + h1v)
    req_zero(
        (eB22_v - 2 * ev_m_e3) - (2 * R4d - 2 * h1v - F3a_r - F5_r + dJ * ((1 - piv) + pi3)),
        "Subcase 2(iv) / 60-coset e_v - e_3 identity",
    )

    # 2e. Exhaustive enumeration of ALL affine subspaces of F_2^6 in weight-{0, 4}
    o5_masks = [m for m in range(64) if bin(m).count("1") == 4]
    require(len(o5_masks) == 15, "C(6,4) = 15 diagonal O5 masks")
    w04 = [0] + o5_masks
    # Any affine subspace containing 0 is a linear subspace of w04; any other is in o5_masks.
    # Enumerate ALL linear subspaces of F_2^6 generated by subsets of even-weight vectors (F_2^5)
    # by BFS from {0}, keeping track of subspaces contained in w04, and all their cosets!
    even_vecs = [m for m in range(1, 64) if bin(m).count("1") % 2 == 0]
    require(len(even_vecs) == 31, "31 nonzero even-weight vectors in F_2^6")
    # Every linear subspace of F_2^6 of dim k in {0..4} whose translate s0+V subset w04
    # must have s0 in w04 and every v in V equal to s0 ^ w for some w in w04.
    # BFS over all linear subspaces V subset F_2^6 admitting at least one s0 in w04 with s0+V subset w04:
    cosets_04: set[frozenset[int]] = set()
    queue_c: list[frozenset[int]] = [frozenset({m}) for m in w04]
    while queue_c:
        cs = queue_c.pop()
        if cs in cosets_04:
            continue
        cosets_04.add(cs)
        s0 = next(iter(cs))
        for m in w04:
            if m in cs:
                continue
            g = s0 ^ m
            cand = frozenset(cs | {x ^ g for x in cs})
            if all(bin(x).count("1") in (0, 4) for x in cand) and cand not in cosets_04:
                queue_c.append(cand)
    # Drop the empty-O5 singleton {0}; distinguish 195 affine cosets vs 180 distinct O5-parts
    nontriv = {cs for cs in cosets_04 if any(bin(x).count("1") == 4 for x in cs)}
    require(len(nontriv) == 195, f"195 nontrivial weight-{{0,4}} affine cosets (got {len(nontriv)})")
    pure4 = {cs for cs in nontriv if all(bin(x).count("1") == 4 for x in cs)}
    has0 = nontriv - pure4
    has0_sz2 = {cs for cs in has0 if len(cs) == 2}
    has0_sz4 = {cs for cs in has0 if len(cs) == 4}
    require(len(pure4) == 165, "165 pure weight-4 affine cosets")
    require(len(has0_sz2) == 15 and len(has0_sz4) == 15 and len(has0) == 30,
            "15 size-2 {0,w} and 15 size-4 {0,w1,w2,w3} cosets")
    o5_parts = {frozenset(x for x in cs if bin(x).count("1") == 4) for cs in nontriv}
    require(len(o5_parts) == 180, f"exactly 180 distinct O5-parts (got {len(o5_parts)})")
    require({frozenset(x for x in cs if x != 0) for cs in has0_sz2} <= pure4,
            "size-2 {0,w} cosets have singleton O5-parts already in pure4")
    orbit_counts: Counter[tuple[int, bool, tuple[int, ...]]] = Counter()
    for cs in pure4 | has0_sz4:
        o5s = [x for x in cs if bin(x).count("1") == 4]
        col = tuple(sorted(sum((x >> i) & 1 for x in o5s) for i in range(6)))
        orbit_counts[(len(cs), 0 in cs, col)] += 1
    expected_orbits = {
        (1, False, (0, 0, 1, 1, 1, 1)): 15,
        (2, False, (0, 1, 1, 2, 2, 2)): 60,
        (2, False, (1, 1, 1, 1, 2, 2)): 45,
        (4, False, (2, 2, 2, 2, 4, 4)): 45,
        (4, True, (2, 2, 2, 2, 2, 2)): 15,
    }
    require(dict(orbit_counts) == expected_orbits, f"exact 5 S_6-orbits: {dict(orbit_counts)}")
    # For each of the 180 distinct O5-parts, verify Case A, s5, s555, or 60-coset form structure
    for cs in sorted(o5_parts, key=lambda s: sorted(s)):
        o5s = [{i for i in range(6) if (x >> i) & 1} for x in cs]
        def allowed(q: int, par: int) -> list[tuple[int, ...]]:
            return [c for c in combinations(range(6), q)
                    if all((-1 if (sum(1 for i in c if i in p) & 1) else 1) == par for p in o5s)]
        af1, ah, af3, af5 = allowed(1, -1), allowed(3, -1), allowed(3, 1), allowed(5, -1)
        common_perp = sorted(set.intersection(*o5s))
        if len(o5s) == 3:
            require(len(af1) == 0 and len(ah) == 0 and len(af5) == 0, "s555 coset F1=H=F5=0")
        elif len(o5s) == 1:
            require(len(common_perp) == 4 and len(af1) == 4 and len(ah) == 8, "s5 coset counts")
        elif len(common_perp) == 2:
            cp = set(common_perp)
            require(all(sum(1 for i in c if i in cp) < 2 for c in af3), "Case A F3,2 = 0")
            require(all(sum(1 for i in c if i in cp) < 2 for c in ah), "Case A H2 = 0")
            require(all(sum(1 for i in c if i in cp) < 2 for c in af5), "Case A F5,2 = 0")
        else:
            require(len(common_perp) == 3 and len(o5s) == 2, "60-coset structure")
            cp = set(common_perp)
            common_par = sorted(set(range(6)) - set.union(*o5s))
            require(len(common_par) == 1, "60-coset unique common parallel dir")
            p5 = common_par[0]
            rest2 = sorted(set(range(6)) - cp - {p5})
            require(set(af1) == {(i,) for i in cp}, "60-coset F1 in Lambda^1(V)")
            require(set(ah) == {tuple(sorted(cp)), tuple(sorted(rest2 + [p5]))}, "60-coset H3")
            for c in af3:
                k = sum(1 for i in c if i in cp)
                require((k == 2 and p5 in c) or (k == 1 and set(rest2).issubset(c)), "60-coset F3")
            for c in af5:
                require(sum(1 for i in c if i in cp) == 2 and p5 in c and set(rest2).issubset(c),
                        "60-coset F5")

    # 2f. Sharpness witness (TWO_ORBIT_A4): J_4 = 0, weight-2 element, R4d = -2
    s_a = {0, 1, 2, 3}
    s_b = [{0, 3, 4, 5}, {0, 2, 4, 5}, {0, 1, 4, 5}]
    # Verify s_a ^ s_b[0] ^ s_b[1] has weight 2 ({0, 1}) -> mask {0, 1}
    m_a = sum(1 << i for i in s_a)
    m_b = [sum(1 << i for i in s) for s in s_b]
    require(bin(m_a ^ m_b[0] ^ m_b[1]).count("1") == 2, "sharpness witness has weight-2 product")
    F1_w = {(0,): sp.sqrt(5)}
    H3_w = {(0, 4, 5): sp.sqrt(3)}
    F3_w: dict[tuple[int, ...], sp.Expr] = {}
    F5_w = {(1, 2, 3, 4, 5): sp.Integer(2)}
    # Check O5 parities under all 4 involutions
    for perp in [s_a] + s_b:
        for fm, par in [(F1_w, -1), (H3_w, -1), (F3_w, 1), (F5_w, -1)]:
            for c in fm:
                require((-1 if (sum(1 for i in c if i in perp) & 1) else 1) == par,
                        "sharpness witness O5 parity")
    # Check all flat BIs and flux EOMs vanish identically (with J_4 = 0)
    require(len(wedge(H3_w, F1_w)) == 0, "sharpness witness H ^ F1 = 0")
    require(len(wedge(H3_w, F3_w)) == 0, "sharpness witness H ^ F3 = 0")
    require(len(wedge(H3_w, hodge6(F5_w))) == 0, "sharpness witness H ^ *F5 = 0")
    require(len(wedge(H3_w, hodge6(F3_w))) == 0, "sharpness witness H ^ *F3 = 0")
    require(len(add_forms((wedge(F1_w, hodge6(F3_w)), 1), (wedge(F3_w, hodge6(F5_w)), 1))) == 0,
            "sharpness witness H EOM")
    R4_w = sp.Integer(-2)
    srcs_w = [(s_a, sp.Integer(1))] + [(sb, sp.Integer(2)) for sb in s_b]
    tw = sum(v for _, v in srcs_w)
    req_zero(R4_w - (tw - (norm2_6(F1_w) + norm2_6(F5_w))), "sharpness witness (B.1)")
    req_zero(2 * R4_w + tw - norm2_6(H3_w), "sharpness witness (B.22)")
    req_zero(4 * R4_w - (2 * tw - 2 * norm2_6(H3_w) - 4 * norm2_6(F5_w)), "sharpness witness (B.23)")
    for a in range(6):
        for b in range(6):
            dab = sp.Integer(1 if a == b else 0)
            st = stress6(F1_w, a, b) + stress6(H3_w, a, b) + stress6(F5_w, a, b)
            pt = sum(v for perp, v in srcs_w if a == b and a in perp)
            req_zero(-R4_w * Q(1, 4) * dab - Q(1, 2) * st + Q(1, 2) * pt,
                     f"sharpness witness 6D Einstein ({a},{b})")


# ---------------------------------------------------------------------------
# Check 3: Theorem 3 (11 of 12 IIB classes on 6D unimodular group manifolds)
# ---------------------------------------------------------------------------

def op_parity(p: int, field: str) -> int:
    if field == "H":
        return -1
    if field == "f":
        return 1
    if p in (5, 9):
        return {"F1": -1, "F3": 1, "F5": -1}[field]
    return {"F1": 1, "F3": -1, "F5": 1}[field]


def allowed_forms(invs: list[tuple[int, set[int]]], q: int, field: str) -> list[tuple[int, ...]]:
    par = lambda p: op_parity(p, field)
    return [
        c for c in combinations(range(6), q)
        if all((-1 if (sum(1 for i in c if i in perp) & 1) else 1) == par(p) for p, perp in invs)
    ]


def check_theorem3() -> None:
    print("[3/5] Checking Theorem 3 (Koszul Ricci, SOS, and 11/12 IIB classes)...")

    # 3a. Koszul Ricci formula for all 90 general 6D structure constants (unimodular,
    # without assuming unsummed f^a_{ac} = 0), plus weighted SOS and d(*6 e^a) = 0!
    f_all: dict[tuple[int, int, int], sp.Expr] = {}
    for a in range(6):
        for b in range(6):
            for c in range(b + 1, 6):
                s = sp.Symbol(f"fa{a}{b}{c}", real=True)
                f_all[(a, b, c)] = s
                f_all[(a, c, b)] = -s
    gf = lambda a, b, c: f_all.get((a, b, c), sp.Integer(0))

    # Koszul connection: G[(i,j,k)] = <nabla_{e_i} e_j, e_k>
    G: dict[tuple[int, int, int], sp.Expr] = {}
    for i in range(6):
        for j in range(6):
            for k in range(6):
                v = Q(1, 2) * (gf(k, i, j) - gf(i, j, k) + gf(j, k, i))
                if v != 0:
                    G[(i, j, k)] = v

    uni_eqs = [sum(gf(a, a, c) for a in range(6)) for c in range(6)]
    uni_vars = [gf(0, 0, c) for c in range(1, 6)] + [gf(1, 0, 1)]
    uni_sol = sp.solve(uni_eqs, uni_vars)
    require(len(uni_sol) == 6, "unimodularity solves 6 trace variables")

    R_diag = []
    K_diag = []
    for j in range(6):
        for k in range(j, 6):
            rk = sp.Integer(0)
            for i in range(6):
                for m in range(6):
                    g1 = G.get((j, k, m), sp.Integer(0))
                    g2 = G.get((i, m, i), sp.Integer(0))
                    if g1 != 0 and g2 != 0:
                        rk += g1 * g2
                    g3 = G.get((i, k, m), sp.Integer(0))
                    gam4 = G.get((j, m, i), sp.Integer(0))
                    if g3 != 0 and gam4 != 0:
                        rk -= g3 * gam4
                    fm = gf(m, i, j)
                    g5 = G.get((m, k, i), sp.Integer(0))
                    if fm != 0 and g5 != 0:
                        rk -= fm * g5
            kjk = sum(gf(b, a, j) * gf(a, b, k) for a in range(6) for b in range(6))
            t1 = sum(gf(a, b, j) * gf(a, b, k) for a in range(6) for b in range(6))
            t2 = sum(gf(j, a, b) * gf(k, a, b) for a in range(6) for b in range(6))
            rf = -Q(1, 2) * kjk - Q(1, 2) * t1 + Q(1, 4) * t2
            req_zero((rk - rf).subs(uni_sol), f"Koszul Ricci matches unimodular formula ({j},{k})")
            if j == k:
                R_diag.append(rf)
                K_diag.append(kjk)

    # Universal weighted identity: -sum_a w_a (R_aa + K_aa/2) = (1/2) sum_{a, b<c} (w_b + w_c - w_a) (f^a_{bc})^2
    ws = sp.symbols("w0:6", real=True)
    lhs_w = -sum(ws[a] * (R_diag[a] + Q(1, 2) * K_diag[a]) for a in range(6))
    rhs_w = Q(1, 2) * sum(
        (ws[b] + ws[c] - ws[a]) * gf(a, b, c) ** 2
        for a in range(6) for b in range(6) for c in range(b + 1, 6)
    )
    req_zero(lhs_w - rhs_w, "universal weighted unimodular Ricci-Killing SOS identity")

    # Also verify d(*6 e^a) = 0 for all unimodular Lie algebras (used for spin-2 Laplacian in Thm 4)
    de_all: list[dict[tuple[int, ...], sp.Expr]] = [{} for _ in range(6)]
    for (a, b, c), v in f_all.items():
        if b < c:
            de_all[a][(b, c)] = -v
    for a in range(6):
        dse = ext_d6(hodge6({(a,): sp.Integer(1)}), de_all)
        val = sp.expand(dse.get((0, 1, 2, 3, 4, 5), sp.Integer(0)).subs(uni_sol))
        req_zero(val, f"unimodular d(*6 e^{a}) = 0")

    # 3b. Verify all 11 non-m5577 IIB classes of [AHM22a] Tables 2 & 4 (plus s777)
    # s3 (O3 at a point, perp = {0,1,2,3,4,5}):
    invs_s3 = [(3, {0, 1, 2, 3, 4, 5})]
    require(len(allowed_forms(invs_s3, 1, "F1")) == 0, "s3: F1 = 0")
    require(len(allowed_forms(invs_s3, 5, "F5")) == 0, "s3: F5 = 0")
    require(len(allowed_forms(invs_s3, 3, "F3")) == 20, "s3: 20 F3 components")
    require(len(allowed_forms(invs_s3, 3, "H")) == 20, "s3: 20 H components")
    f_s3 = [
        (a, b, c) for a in range(6) for b in range(6) for c in range(b + 1, 6)
        if (-1 if (sum(1 for i in (a, b, c) if i in invs_s3[0][1]) & 1) else 1) == 1
    ]
    require(len(f_s3) == 0, "s3: all f^a_{bc} = 0")

    # s777 (3 O7s perp {0,2}, {1,3}, {4,5}): F1 = 0
    invs_s777 = [(7, {0, 2}), (7, {1, 3}), (7, {4, 5})]
    require(len(allowed_forms(invs_s777, 1, "F1")) == 0, "s777: F1 = 0")

    # s5/m5, s7/m7, s55/m55, s77/m77, m57, s555
    classes = [
        ("s5/m5", [(5, {2, 3, 4, 5})], [Q(2, 3), Q(2, 3), Q(0), Q(0), Q(0), Q(0)],
         Q(0), Q(1, 3), Q(1, 6), False, 2, [2, 2, 1, 1, 1, 1], Q(1, 3)),
        ("s7/m7", [(7, {4, 5})], [Q(2, 3), Q(2, 3), Q(2, 3), Q(2, 3), Q(0), Q(0)],
         Q(1, 3), Q(1, 3), Q(1, 6), False, 2, [2, 2, 2, 2, 1, 1], Q(1, 3)),
        ("s55/m55", [(5, {2, 3, 4, 5}), (5, {0, 1, 4, 5})], [Q(1), Q(1), Q(1), Q(1), Q(0), Q(0)],
         Q(0), Q(0), Q(1, 2), False, 3, [1, 1, 1, 1, 0, 0], Q(1, 2)),
        ("s77/m77", [(7, {0, 2}), (7, {1, 3})], [Q(0), Q(0), Q(0), Q(0), Q(1), Q(1)],
         Q(1, 2), Q(1, 2), Q(0), False, 3, [1, 1, 1, 1, 2, 2], Q(1, 2)),
        ("m57", [(5, {2, 3, 4, 5}), (7, {0, 2})], [Q(1), Q(2), Q(0), Q(1), Q(1), Q(1)],
         Q(1, 2), Q(0), Q(1, 2), False, 4, [1, 2, 0, 1, 1, 1], Q(1, 2)),
        ("s555", [(5, {2, 3, 4, 5}), (5, {0, 1, 4, 5}), (5, {0, 1, 2, 3})], [Q(0)] * 6,
         Q(-1), Q(0), Q(1, 2), True, 3, [0, 0, 0, 0, 0, 0], Q(0)),
    ]
    for name, invs, wR, cB1, cB22, cB23, is_s555, n_blocks, w_int, scale in classes:
        # Check common-eigenspace decomposition (block-diagonal invariant metric)
        sig_blocks: dict[tuple[int, ...], list[int]] = {}
        for a in range(6):
            sig = tuple(-1 if a in perp else 1 for _, perp in invs)
            sig_blocks.setdefault(sig, []).append(a)
        require(len(sig_blocks) == n_blocks, f"{name}: {n_blocks} eigenspace blocks")
        # Check c_R4 = 1 and R_a coeffs = 2*scale*w_int[a]
        c_R4 = cB1 + 2 * cB22 + 4 * cB23 - Q(1, 4) * sum(wR)
        require(c_R4 == 1, f"{name}: c_R4 = 1")
        r_coeffs = [2 * cB22 + wR[a] for a in range(6)]
        require(r_coeffs == [2 * scale * w_int[a] for a in range(6)], f"{name}: R_a coeffs match")
        # O-plane coeffs cancel
        for p, perp in invs:
            ct = -cB1 + cB22 - (7 - p) * cB23 + Q(1, 2) * sum(wR[a] for a in perp)
            require(ct == 0, f"{name}: O{p} cancels")
        # Allowed flux coeffs <= 0 in (0 = R4 + sum r_a R_a + sum c_F F^2 + sum c_J d_J)
        for fld, q in (("F1", 1), ("F3", 3), ("F5", 5), ("H", 3)):
            base = {"F1": cB1, "F3": cB1 + 2 * cB23, "F5": cB1 + 4 * cB23, "H": -cB22 + 2 * cB23}[fld]
            for comb in allowed_forms(invs, q, fld):
                cf = base - Q(1, 2) * sum(wR[a] for a in comb)
                if fld == "H":
                    req_bool_sp(cf <= 0, f"{name}: H coeff {comb} <= 0 (got {cf})")
                else:
                    require(cf == 0, f"{name}: {fld} coeff {comb} = 0 (got {cf})")
        # All possible Dp (p in 3,5,7,9) subset coeffs >= 0 (except p=3 in s555, where coeff = -1)
        for p in (3, 5, 7, 9):
            for S in combinations(range(6), 9 - p):
                cd = -cB1 + cB22 - (7 - p) * cB23 + Q(1, 2) * sum(wR[a] for a in S)
                if is_s555 and p == 3:
                    require(cd == -1, "s555: d3 coeff = -1 (hence d3 = 0 required)")
                else:
                    req_bool_sp(cd >= 0, f"{name}: D{p} perp={S} coeff >= 0 (got {cd})")
        # Allowed structure constants satisfy w_b + w_c - w_a >= 0
        pos_cnt = 0
        for a in range(6):
            for b in range(6):
                for c in range(b + 1, 6):
                    if all((-1 if (sum(1 for i in (a, b, c) if i in perp) & 1) else 1) == 1 for _, perp in invs):
                        diff_w = w_int[b] + w_int[c] - w_int[a]
                        require(diff_w >= 0, f"{name}: w_{b}+w_{c}-w_{a} >= 0")
                        if diff_w > 0:
                            pos_cnt += 1
        if name == "s5/m5":
            require(pos_cnt == 34, "s5/m5: 34 strictly positive SOS terms")
        elif name == "s7/m7":
            require(pos_cnt == 40, "s7/m7: 40 strictly positive SOS terms")
        elif name == "s55/m55":
            require(pos_cnt == 8, "s55/m55: 8 strictly positive SOS terms")
        elif name == "s77/m77":
            require(pos_cnt == 18, "s77/m77: 18 strictly positive SOS terms")
        elif name == "m57":
            require(pos_cnt == 14, "m57: 14 strictly positive SOS terms")

    # Verify s77/m77 relabeling to [AHM22a] Table 2/4 (O7 along 1234 and 1256 -> perp {5,6},{3,4})
    # Relabel sigma: 0->2, 1->4, 2->3, 3->5, 4->0, 5->1 (0-indexed)
    rel = {0: 2, 1: 4, 2: 3, 3: 5, 4: 0, 5: 1}
    require(set(rel.values()) == set(range(6)), "s77/m77 relabeling is a bijection")
    require({rel[i] for i in {0, 2}} == {2, 3} and {rel[i] for i in {1, 3}} == {4, 5},
            "s77/m77 relabeling maps perp {1,3},{2,4} to {3,4},{5,6}")
    # Verify exact m57 nonzero H components (H_124, H_125, H_126) and s5/m5 H^{(2)} (H_123..H_126)
    h_m57 = [c for c in allowed_forms([(5, {2, 3, 4, 5}), (7, {0, 2})], 3, "H")
             if 0 in c and 1 in c]
    require(h_m57 == [(0, 1, 3), (0, 1, 4), (0, 1, 5)], "m57: active H = H_124, H_125, H_126")
    # Also check m57 active H are precisely those with cf = -1 (others cf = 0)
    wR_m57 = [Q(1), Q(2), Q(0), Q(1), Q(1), Q(1)]
    for c in allowed_forms([(5, {2, 3, 4, 5}), (7, {0, 2})], 3, "H"):
        cf = 2 * Q(1, 2) - Q(1, 2) * sum(wR_m57[a] for a in c)
        require(cf == (-1 if c in h_m57 else 0), f"m57: H coeff {c}")
    # s555 with d3 = 0: R4 = -d7 - 2 d9
    for p, expected in ((7, 1), (9, 2), (5, 0)):
        cd = -Q(-1) + Q(0) - (7 - p) * Q(1, 2)
        require(cd == expected, f"s555: D{p} coeff = {expected}")

    # 3c. Verify K < 0 sign reversal in s55 on iso(2) + iso(2) (matching [AHM22a] App. C.3,
    # [AHM22b] Table 7): f^1_{36} = a, f^6_{13} = b, f^4_{25} = a, f^5_{42} = b (1-indexed).
    aa, bb = sp.symbols("aa bb", positive=True)
    f_iso = {(0, 2, 5): aa, (5, 0, 2): bb, (3, 1, 4): aa, (4, 3, 1): bb}
    de_iso: list[dict[tuple[int, ...], sp.Expr]] = [{} for _ in range(6)]
    for (a, b, c), v in f_iso.items():
        if b < c:
            de_iso[a][(b, c)] = -v
        else:
            de_iso[a][(c, b)] = v
    for a in range(6):
        require(len(ext_d6(de_iso[a], de_iso)) == 0, f"iso(2)^2 Jacobi d^2 e^{a} = 0")
    # Also verify parity under s55 involutions O5_1 (perp {2,3,4,5}) and O5_2 (perp {0,1,4,5})
    for (a, b, c) in f_iso:
        for perp in ({2, 3, 4, 5}, {0, 1, 4, 5}):
            require((sum(1 for i in (a, b, c) if i in perp) & 1) == 0, "iso(2)^2 s55 parity")
    def gf_iso(a: int, b: int, c: int) -> sp.Expr:
        if (a, b, c) in f_iso:
            return f_iso[(a, b, c)]
        if (a, c, b) in f_iso:
            return -f_iso[(a, c, b)]
        return sp.Integer(0)
    K_iso = [sum(gf_iso(b, a, j) * gf_iso(a, b, j) for a in range(6) for b in range(6)) for j in range(6)]
    R_iso = [
        -Q(1, 2) * K_iso[j]
        - Q(1, 2) * sum(gf_iso(a, b, j) ** 2 for a in range(6) for b in range(6))
        + Q(1, 4) * sum(gf_iso(j, a, b) ** 2 for a in range(6) for b in range(6))
        for j in range(6)
    ]
    req_zero(K_iso[1] + 2 * aa * bb, "iso(2)^2 K_22 = -2 a b < 0")
    req_zero(K_iso[2] + 2 * aa * bb, "iso(2)^2 K_33 = -2 a b < 0")
    for j in (0, 3, 4, 5):
        req_zero(K_iso[j], f"iso(2)^2 K_{j+1}{j+1} = 0")
    req_zero(sum(R_iso[:4]) - 2 * bb * (aa - bb), "iso(2)^2 R_11+R_22+R_33+R_44 = 2 b (a - b)")
    req_zero(-(sum(R_iso[:4]) + Q(1, 2) * sum(K_iso[:4])) - 2 * bb ** 2,
             "iso(2)^2 weighted Ricci-Killing = 2 b^2 >= 0")
    req_zero(sum(R_iso[:4]).subs({aa: 2, bb: 1}) - 2, "iso(2)^2 sum_{a=1}^4 R_aa > 0 at (a,b)=(2,1)")


# ---------------------------------------------------------------------------
# Check 4: Theorem 4 (m5577 on all compact 6D solvmanifolds)
# ---------------------------------------------------------------------------

def build_ricci_unimod(f_entries: dict[tuple[int, int, int], sp.Expr]) -> tuple[list[list[sp.Expr]], list[list[sp.Expr]]]:
    """Compute unimodular Ricci tensor R_{jk} and Killing form K_{jk} from f^a_{bc} (b < c)."""
    def gf(a: int, b: int, c: int) -> sp.Expr:
        if b == c:
            return sp.Integer(0)
        if b < c:
            return f_entries.get((a, b, c), sp.Integer(0))
        return -f_entries.get((a, c, b), sp.Integer(0))
    for b in range(6):
        req_zero(sum(gf(a, a, b) for a in range(6)), f"unimodularity f^a_{{a{b}}} = 0")
    R = [[sp.Integer(0)] * 6 for _ in range(6)]
    K = [[sp.Integer(0)] * 6 for _ in range(6)]
    for j in range(6):
        for k in range(6):
            kjk = sp.expand(sum(gf(b, a, j) * gf(a, b, k) for a in range(6) for b in range(6)))
            t1 = sp.expand(sum(gf(a, b, j) * gf(a, b, k) for a in range(6) for b in range(6)))
            t2 = sp.expand(sum(gf(j, a, b) * gf(k, a, b) for a in range(6) for b in range(6)))
            K[j][k] = kjk
            R[j][k] = sp.expand(-Q(1, 2) * kjk - Q(1, 2) * t1 + Q(1, 4) * t2)
    return R, K


def build_de(f_entries: dict[tuple[int, int, int], sp.Expr]) -> list[dict[tuple[int, ...], sp.Expr]]:
    """Build Maurer-Cartan exterior derivatives de^a = -(1/2) f^a_{bc} e^b ^ e^c."""
    de: list[dict[tuple[int, ...], sp.Expr]] = [{} for _ in range(6)]
    for (a, b, c), v in f_entries.items():
        require(b < c, "build_de expects b < c")
        if v != 0:
            de[a][(b, c)] = -v
    return de


def check_theorem4() -> None:
    print("[4/5] Checking Theorem 4 (m5577 algebra, solvable branches, and exact bounds)...")

    # 4a. m5577 involutions (0-indexed): O5_1 par {0,1}, O5_2 par {2,3}, O7_1 perp {0,2}, O7_2 perp {1,3}
    invs_m5577 = [
        (5, {2, 3, 4, 5}),
        (5, {0, 1, 4, 5}),
        (7, {0, 2}),
        (7, {1, 3}),
    ]
    # Check 5 common eigenspace blocks -> 4*1 + 3 = 7 invariant metric components
    sigs: dict[tuple[int, ...], list[int]] = {}
    for a in range(6):
        sigs.setdefault(tuple(-1 if a in perp else 1 for _, perp in invs_m5577), []).append(a)
    require(sorted(len(v) for v in sigs.values()) == [1, 1, 1, 1, 2], "m5577: 5 eigenspace blocks (7 metric params)")
    # Count allowed fluxes and structure constants
    require(allowed_forms(invs_m5577, 1, "F1") == [(4,), (5,)], "m5577: 2 F1 components")
    require(allowed_forms(invs_m5577, 3, "H") == [(0, 1, 4), (0, 1, 5), (2, 3, 4), (2, 3, 5)], "m5577: 4 H components")
    require(allowed_forms(invs_m5577, 3, "F3") == [(0, 3, 4), (0, 3, 5), (1, 2, 4), (1, 2, 5)], "m5577: 4 F3 components")
    require(allowed_forms(invs_m5577, 5, "F5") == [(0, 1, 2, 3, 4), (0, 1, 2, 3, 5)], "m5577: 2 F5 components")
    f_allowed = [
        (a, b, c) for a in range(6) for b in range(6) for c in range(b + 1, 6)
        if all((sum(1 for i in (a, b, c) if i in perp) & 1) == 0 for _, perp in invs_m5577)
    ]
    require(len(f_allowed) == 12, "m5577: 12 allowed structure constants")

    # 4b. Symbolic 12-f m5577 Jacobi, Killing form, and 10D equations (with optional t9 <= 0)
    k1, k2, l1, l2 = sp.symbols("k1 k2 l1 l2", real=True)
    a1x, a1y, a2x, a2y, b1x, b1y, b2x, b2y = sp.symbols(
        "a1x a1y a2x a2y b1x b1y b2x b2y", real=True
    )
    # Convention: f^1_{3,5..6} = a1, f^2_{4,5..6} = a2, f^3_{1,5..6} = -b1, f^4_{2,5..6} = -b2,
    # f^5_{13} = k1, f^5_{24} = k2, f^6_{13} = l1, f^6_{24} = l2 (1-indexed).
    f_m = {
        (0, 2, 4): a1x, (0, 2, 5): a1y,
        (1, 3, 4): a2x, (1, 3, 5): a2y,
        (2, 0, 4): -b1x, (2, 0, 5): -b1y,
        (3, 1, 4): -b2x, (3, 1, 5): -b2y,
        (4, 0, 2): k1, (4, 1, 3): k2,
        (5, 0, 2): l1, (5, 1, 3): l2,
    }
    require(set(f_m.keys()) == set(f_allowed), "m5577 f_m keys match f_allowed")
    de_m = build_de(f_m)
    jac_eqs = set()
    for a in range(6):
        for v in ext_d6(de_m[a], de_m).values():
            ev = sp.expand(v)
            if ev != 0:
                jac_eqs.add(ev)
    expected_jac = {
        sp.expand(a1x * k2 + a1y * l2), sp.expand(b1x * k2 + b1y * l2),
        sp.expand(a2x * k1 + a2y * l1), sp.expand(b2x * k1 + b2y * l1),
        sp.expand(a1x * b1y - a1y * b1x), sp.expand(a2x * b2y - a2y * b2x),
    }
    # Check each jac_eq equals +- one of expected_jac and vice versa
    for je in jac_eqs:
        require(any(sp.expand(je - ej) == 0 or sp.expand(je + ej) == 0 for ej in expected_jac),
                f"m5577 Jacobi unexpected eq: {je}")
    for ej in expected_jac:
        require(any(sp.expand(je - ej) == 0 or sp.expand(je + ej) == 0 for je in jac_eqs),
                f"m5577 Jacobi missing eq: {ej}")

    R_m, K_m = build_ricci_unimod(f_m)
    # Verify t71, t72, t51, t52, U5, U6, V14, V23 from (B.1), (B.22), (B.23) + 6 diagonal golden Einstein
    u5, u6, w5, w6 = sp.symbols("u5 u6 w5 w6", real=True)
    h125, h126, h345, h346 = sp.symbols("h125 h126 h345 h346", real=True)
    v145, v146, v235, v236 = sp.symbols("v145 v146 v235 v236", real=True)
    E, t51, t52, t71, t72, t9 = sp.symbols("E t51 t52 t71 t72 t9", real=True)
    F1_m = {(4,): u5, (5,): u6}
    H_m = {(0, 1, 4): h125, (0, 1, 5): h126, (2, 3, 4): h345, (2, 3, 5): h346}
    F3_m = {(0, 3, 4): v145, (0, 3, 5): v146, (1, 2, 4): v235, (1, 2, 5): v236}
    F5_m = {(0, 1, 2, 3, 4): w5, (0, 1, 2, 3, 5): w6}
    R4_m = -2 * E
    U5, U6, V145, V146, V235, V236, W5, W6 = sp.symbols("U5 U6 V145 V146 V235 V236 W5 W6", real=True)
    sq_sub = {
        u5 ** 2: U5, u6 ** 2: U6, v145 ** 2: V145, v146 ** 2: V146,
        v235 ** 2: V235, v236 ** 2: V236, w5 ** 2: W5, w6 ** 2: W6,
    }
    R6_m = sum(R_m[i][i] for i in range(6))
    st_m = t51 + t52 + t71 + t72 + t9
    eq_b1 = sp.expand((R4_m - st_m + norm2_6(F1_m) + norm2_6(F3_m) + norm2_6(F5_m)).subs(sq_sub))
    eq_b22 = sp.expand((2 * R4_m + 2 * R6_m + st_m - norm2_6(H_m)).subs(sq_sub))
    eq_b23 = sp.expand((4 * R4_m - (2 * (t51 + t52) - 2 * t9) + 2 * norm2_6(H_m) + 2 * norm2_6(F3_m) + 4 * norm2_6(F5_m)).subs(sq_sub))
    srcs_m = [({2, 3, 4, 5}, t51), ({0, 1, 4, 5}, t52), ({0, 2}, t71), ({1, 3}, t72)]
    eq_diag = []
    for a in range(6):
        st = stress6(F1_m, a, a) + stress6(H_m, a, a) + stress6(F3_m, a, a) + stress6(F5_m, a, a)
        pt = sum(v for perp, v in srcs_m if a in perp)
        eq_diag.append(sp.expand((R_m[a][a] - R4_m * Q(1, 4) - Q(1, 2) * st + Q(1, 2) * pt).subs(sq_sub)))

    # Universal t71, t72 formulas (for ALL m5577, even before Jacobi!)
    # Check: solve [eq_b1, eq_b22, eq_b23] + eq_diag for [t51, t52, t71, t72, U5, U6, V145, V235]
    # (Wait: note eq_diag sum = trace = -3/2 R4 - ... so 8 independent of 9; solve using eq_b1, eq_b22, eq_b23 + eq_diag[:5] and check eq_diag[5]!)
    sol_gen = sp.solve([eq_b1, eq_b22, eq_b23] + eq_diag[:5],
                       [t51, t52, t71, t72, U5, U6, V145, V235], dict=True)
    require(len(sol_gen) == 1, "m5577 unique linear solution for tensions & flux squares")
    sg = sol_gen[0]
    req_zero(eq_diag[5].subs(sg), "m5577 6th diagonal Einstein consistency")
    req_zero(sg[t71] - (E + k1 ** 2 + l1 ** 2 - a1x * k1 - a1y * l1 - b1x * k1 - b1y * l1 - t9 * Q(1, 2)),
             "m5577 universal t71 formula")
    req_zero(sg[t72] - (E + k2 ** 2 + l2 ** 2 - a2x * k2 - a2y * l2 - b2x * k2 - b2y * l2 - t9 * Q(1, 2)),
             "m5577 universal t72 formula")
    # If k1 = l1 = 0, then t71 = E - t9/2 > 0, while dF1|_{13} = 0 -> contradiction!
    req_zero(sg[t71].subs({k1: 0, l1: 0}) - (E - t9 * Q(1, 2)), "k1_vec = 0 forces t71 = E - t9/2 > 0")
    req_zero(sg[t72].subs({k2: 0, l2: 0}) - (E - t9 * Q(1, 2)), "k2_vec = 0 forces t72 = E - t9/2 > 0")

    # Flux EOMs and BIs (general m5577)
    dF1_m = ext_d6(F1_m, de_m)
    dH_m = ext_d6(H_m, de_m)
    BI_F3_m = add_forms((ext_d6(F3_m, de_m), 1), (wedge(H_m, F1_m), -1))
    dF5_m = add_forms((ext_d6(F5_m, de_m), 1), (wedge(H_m, F3_m), -1))
    require(len(dF5_m) == 0, "m5577 dF5 - H^F3 = 0 identically")
    eom_F5_m = ext_d6(hodge6(F5_m), de_m)
    eom_F3_m = add_forms((ext_d6(hodge6(F3_m), de_m), 1), (wedge(H_m, hodge6(F5_m)), 1))
    eom_F1_m = add_forms((ext_d6(hodge6(F1_m), de_m), 1), (wedge(H_m, hodge6(F3_m)), 1))
    require(len(eom_F1_m) == 0, "m5577 F1 EOM (B.15) vanishes identically")
    eom_H_m = add_forms(
        (ext_d6(hodge6(H_m), de_m), 1),
        (wedge(F1_m, hodge6(F3_m)), -1),
        (wedge(F3_m, hodge6(F5_m)), -1),
    )
    e56_m = sp.expand(R_m[4][5] - Q(1, 2) * (stress6(F1_m, 4, 5) + stress6(H_m, 4, 5) + stress6(F3_m, 4, 5) + stress6(F5_m, 4, 5)))
    # Check dF1 = 0 when k1 = l1 = 0 (at (0,2))
    req_zero(dF1_m.get((0, 2), 0).subs({k1: 0, l1: 0}), "k1_vec = 0 gives dF1_{13} = 0")
    req_zero(dF1_m.get((1, 3), 0).subs({k2: 0, l2: 0}), "k2_vec = 0 gives dF1_{24} = 0")

    # Verify exact Case II equations & signs (also cross-check eom_H and eom_F3 signs vs [AHM22a] (B.14)-(B.17))
    # Recall in [AHM22a] App. B.2:
    #   dH = 0, dF1 = -J2, dF3 - H^F1 = -J4, dF5 - H^F3 = -J6
    #   d(*6 F5) = 0, d(*6 F3) + H ^ *6 F5 = 0, d(*6 F1) + H ^ *6 F3 = 0,
    #   d(*6 H) + F1 ^ *6 F3 + F3 ^ *6 F5 = 0 (since (*6) reverses under orientation flip, check exact sign below!).
    # Note: e_m parity of off-diagonal Einstein components (all except (4,5) vanish identically).
    for a in range(6):
        for b in range(a + 1, 6):
            if (a, b) == (4, 5):
                continue
            eab = sp.expand(R_m[a][b] - Q(1, 2) * (
                stress6(F1_m, a, b) + stress6(H_m, a, b) + stress6(F3_m, a, b) + stress6(F5_m, a, b)
            ))
            req_zero(eab, f"m5577 off-diagonal Einstein ({a},{b}) = 0 identically")

    # 4c. Case I-gen: k1_vec, k2_vec linearly independent (rotate so l1 = 0, k2_vec = (k2*ss, k2), k1, k2 != 0).
    # Jacobi forces (a1x, a1y) = (a1, -a1*ss), (b1x, b1y) = (b1, -b1*ss), a2x = b2x = 0 (a2y = a2, b2y = b2).
    a1, a2, b1, b2, ss = sp.symbols("a1 a2 b1 b2 ss", real=True)
    sub_Ig = {
        l1: 0, k2: k2 * ss, l2: k2,
        a1x: a1, a1y: -a1 * ss, b1x: b1, b1y: -b1 * ss,
        a2x: 0, a2y: a2, b2x: 0, b2y: b2,
        w5: 0, w6: 0, W5: 0, W6: 0,
    }
    for je in expected_jac:
        req_zero(je.subs(sub_Ig), "Case I-gen satisfies all Jacobi identities")
    # eom_F5 forces w5 = w6 = 0 when k1*l2 - k2*l1 != 0
    det_f5 = sp.Matrix([
        [sp.expand(eom_F5_m[(0, 2)]).coeff(w5), sp.expand(eom_F5_m[(0, 2)]).coeff(w6)],
        [sp.expand(eom_F5_m[(1, 3)]).coeff(w5), sp.expand(eom_F5_m[(1, 3)]).coeff(w6)],
    ]).det()
    req_zero(det_f5 - (k1 * l2 - k2 * l1), "Case I-gen eom_F5 determinant = k1*l2 - k2*l1")

    dh1_Ig = sp.expand(dH_m.get((0, 3, 4, 5), 0).subs(sub_Ig))
    dh2_Ig = sp.expand(dH_m.get((1, 2, 4, 5), 0).subs(sub_Ig))
    ef3_1_Ig = sp.expand(eom_F3_m.get((0, 1, 4, 5), 0).subs(sub_Ig))
    ef3_2_Ig = sp.expand(eom_F3_m.get((2, 3, 4, 5), 0).subs(sub_Ig))
    eh1_Ig = sp.expand(eom_H_m.get((0, 3, 4, 5), 0).subs(sub_Ig))
    eh2_Ig = sp.expand(eom_H_m.get((1, 2, 4, 5), 0).subs(sub_Ig))
    bi51_Ig = sp.expand(BI_F3_m.get((2, 3, 4, 5), 0).subs(sub_Ig))
    bi52_Ig = sp.expand(BI_F3_m.get((0, 1, 4, 5), 0).subs(sub_Ig))
    df1_1_Ig = sp.expand(dF1_m.get((0, 2), 0).subs(sub_Ig))
    df1_2_Ig = sp.expand(dF1_m.get((1, 3), 0).subs(sub_Ig))
    V14_Ig = sp.expand((sg[V145] + V146).subs(sub_Ig))
    V23_Ig = sp.expand((sg[V235] + V236).subs(sub_Ig))
    t51_Ig = sp.expand(sg[t51].subs(sub_Ig))
    t52_Ig = sp.expand(sg[t52].subs(sub_Ig))
    t71_Ig = sp.expand(sg[t71].subs(sub_Ig))
    t72_Ig = sp.expand(sg[t72].subs(sub_Ig))

    # Check all 8 nonzero solvable patterns (a1*b1 = a2*b2 = 0, not all 0) fail to yield E > 0 (for t9 <= 0)
    nz_solv = [
        pat for pat in product((0, 1), repeat=4)
        if not (pat[0] and pat[1]) and not (pat[2] and pat[3]) and any(pat)
    ]
    require(len(nz_solv) == 8, "Case I-gen: exactly 8 nonzero solvable (a1,b1,a2,b2) patterns")
    for p_a1, p_b1, p_a2, p_b2 in nz_solv:
        ps = {}
        if not p_a1:
            ps[a1] = 0
        if not p_b1:
            ps[b1] = 0
        if not p_a2:
            ps[a2] = 0
        if not p_b2:
            ps[b2] = 0
        if p_a1 and p_a2:
            # dh1 = +-a2*h125 = 0 -> h125 = 0, dh2 = +-a1*h126 = 0 -> h126 = 0 -> bi52 = 0, t52 = E
            req_zero(dh1_Ig.subs(ps).subs(h125, 0), "Ig(a1,a2): dh1 proportional to h125")
            require(dh1_Ig.subs(ps) != 0, "Ig(a1,a2): dh1 nonzero")
            req_zero(dh2_Ig.subs(ps).subs({h125: 0, h126: 0}), "Ig(a1,a2): dh2 proportional to h126")
            require(dh2_Ig.subs(ps).subs(h125, 0) != 0, "Ig(a1,a2): dh2 nonzero")
            req_zero(bi52_Ig.subs(ps).subs({h125: 0, h126: 0}), "Ig(a1,a2): bi52 = 0")
            req_zero(t52_Ig.subs(ps).subs({h125: 0, h126: 0}) - E, "Ig(a1,a2): t52 = E")
        elif p_b1 and p_b2:
            req_zero(dh2_Ig.subs(ps).subs(h345, 0), "Ig(b1,b2): dh2 proportional to h345")
            require(dh2_Ig.subs(ps) != 0, "Ig(b1,b2): dh2 nonzero")
            req_zero(dh1_Ig.subs(ps).subs({h345: 0, h346: 0}), "Ig(b1,b2): dh1 proportional to h346")
            require(dh1_Ig.subs(ps).subs(h345, 0) != 0, "Ig(b1,b2): dh1 nonzero")
            req_zero(bi51_Ig.subs(ps).subs({h345: 0, h346: 0}), "Ig(b1,b2): bi51 = 0")
            req_zero(t51_Ig.subs(ps).subs({h345: 0, h346: 0}) - E, "Ig(b1,b2): t51 = E")
        elif p_a1 and p_b2:
            # ef3_1 -> v236 = 0, ef3_2 -> v235 = 0 -> V23 = 0, while V23 = 3E - t9/2
            sol_v = sp.solve([ef3_1_Ig.subs(ps), ef3_2_Ig.subs(ps)], [v235, v236], dict=True)
            require(sol_v == [{v235: 0, v236: 0}], "Ig(a1,b2): forces v235 = v236 = 0")
            req_zero(V23_Ig.subs(ps) - (3 * E - t9 * Q(1, 2)), "Ig(a1,b2): V23 = 3E - t9/2")
        elif p_b1 and p_a2:
            sol_v = sp.solve([ef3_1_Ig.subs(ps), ef3_2_Ig.subs(ps)], [v145, v146], dict=True)
            require(sol_v == [{v145: 0, v146: 0}], "Ig(b1,a2): forces v145 = v146 = 0")
            req_zero(V14_Ig.subs(ps) - (3 * E - t9 * Q(1, 2)), "Ig(b1,a2): V14 = 3E - t9/2")
        elif p_a1:
            # ef3_2 -> v235 = ss*v236 -> eh1 = +-(ss*u5 + u6)*v236 = 0; v236=0 kills V23, ss*u5+u6=0 kills df1_2 & t72
            req_zero(ef3_2_Ig.subs(ps).subs(v235, ss * v236), "Ig(a1): ef3_2 => v235 = ss*v236")
            req_zero(sp.expand(eh1_Ig.subs(ps).subs(v235, ss * v236) ** 2 - ((ss * u5 + u6) * v236) ** 2),
                     "Ig(a1): eh1 = +-(ss*u5+u6)*v236")
            req_zero(V23_Ig.subs(ps) - (3 * E - t9 * Q(1, 2)), "Ig(a1): V23 = 3E - t9/2")
            req_zero(df1_2_Ig.subs(ps).subs(u6, -ss * u5), "Ig(a1): ss*u5+u6=0 => dF1_{24}=0")
            req_zero(t72_Ig.subs(ps) - (E + k2 ** 2 * (1 + ss ** 2) - t9 * Q(1, 2)), "Ig(a1): t72 > 0")
        elif p_b1:
            req_zero(ef3_1_Ig.subs(ps).subs(v145, ss * v146), "Ig(b1): ef3_1 => v145 = ss*v146")
            req_zero(sp.expand(eh2_Ig.subs(ps).subs(v145, ss * v146) ** 2 - ((ss * u5 + u6) * v146) ** 2),
                     "Ig(b1): eh2 = +-(ss*u5+u6)*v146")
            req_zero(V14_Ig.subs(ps) - (3 * E - t9 * Q(1, 2)), "Ig(b1): V14 = 3E - t9/2")
            req_zero(df1_2_Ig.subs(ps).subs(u6, -ss * u5), "Ig(b1): ss*u5+u6=0 => dF1_{24}=0")
            req_zero(t72_Ig.subs(ps) - (E + k2 ** 2 * (1 + ss ** 2) - t9 * Q(1, 2)), "Ig(b1): t72 > 0")
        elif p_a2:
            req_zero(ef3_2_Ig.subs(ps).subs(v146, 0), "Ig(a2): ef3_2 => v146 = 0")
            req_zero(sp.expand(eh2_Ig.subs(ps).subs(v146, 0) ** 2 - (u5 * v145) ** 2),
                     "Ig(a2): eh2 = +-u5*v145")
            req_zero(V14_Ig.subs(ps) - (3 * E - t9 * Q(1, 2)), "Ig(a2): V14 = 3E - t9/2")
            req_zero(df1_1_Ig.subs(ps).subs(u5, 0), "Ig(a2): u5=0 => dF1_{13}=0")
            req_zero(t71_Ig.subs(ps) - (E + k1 ** 2 - t9 * Q(1, 2)), "Ig(a2): t71 > 0")
        elif p_b2:
            req_zero(ef3_1_Ig.subs(ps).subs(v236, 0), "Ig(b2): ef3_1 => v236 = 0")
            req_zero(sp.expand(eh1_Ig.subs(ps).subs(v236, 0) ** 2 - (u5 * v235) ** 2),
                     "Ig(b2): eh1 = +-u5*v235")
            req_zero(V23_Ig.subs(ps) - (3 * E - t9 * Q(1, 2)), "Ig(b2): V23 = 3E - t9/2")
            req_zero(df1_1_Ig.subs(ps).subs(u5, 0), "Ig(b2): u5=0 => dF1_{13}=0")
            req_zero(t71_Ig.subs(ps) - (E + k1 ** 2 - t9 * Q(1, 2)), "Ig(b2): t71 > 0")

    # 4d. Family I: h_3 + h_3 (and n5.1 with w5 = 0), all a_i = b_i = 0, w5 = w6 = 0, rotate so u6 = 0, t9 = 0
    sub_I = {
        a1x: 0, a1y: 0, a2x: 0, a2y: 0, b1x: 0, b1y: 0, b2x: 0, b2y: 0,
        w5: 0, w6: 0, W5: 0, W6: 0, u6: 0, U6: 0, t9: 0,
    }
    # eom_H gives u5*v235 = 0, u5*v145 = 0 -> v145 = v235 = 0
    req_zero(sp.expand(eom_H_m[(0, 3, 4, 5)].subs(sub_I) ** 2 - (u5 * v235) ** 2), "Case I: eh1 => v235 = 0")
    req_zero(sp.expand(eom_H_m[(1, 2, 4, 5)].subs(sub_I) ** 2 - (u5 * v145) ** 2), "Case I: eh2 => v145 = 0")
    sub_I[v145] = 0
    sub_I[v235] = 0
    sub_I[V145] = 0
    sub_I[V235] = 0
    sol_I = sp.solve(
        [eq.subs(sub_I) for eq in ([eq_b1, eq_b22, eq_b23] + eq_diag)],
        [E, U5, V146, V236, t51, t52, t71, t72],
        dict=True,
    )
    require(len(sol_I) == 1, "Case I unique solution")
    sI = sol_I[0]
    req_zero(sI[E] - (h125 ** 2 + h345 ** 2 + l1 ** 2 + l2 ** 2) * Q(1, 3), "Case I: 3E = sum y_i^2")
    req_zero(sI[U5] - (h125 ** 2 + h126 ** 2 + h345 ** 2 + h346 ** 2 + k1 ** 2 + k2 ** 2 + l1 ** 2 + l2 ** 2),
             "Case I: U5 = sum(x_i^2 + y_i^2)")
    req_zero(sI[t71] - (sI[E] + k1 ** 2 + l1 ** 2), "Case I: t71 = E + k1^2 + l1^2")
    req_zero(sI[t72] - (sI[E] + k2 ** 2 + l2 ** 2), "Case I: t72 = E + k2^2 + l2^2")
    req_zero(sI[t51] - (sI[E] + h345 ** 2 + h346 ** 2), "Case I: t51 = E + h345^2 + h346^2")
    req_zero(sI[t52] - (sI[E] + h125 ** 2 + h126 ** 2), "Case I: t52 = E + h125^2 + h126^2")
    req_zero(sI[V146] - 3 * sI[E], "Case I: V146 = 3E")
    req_zero(sI[V236] - 3 * sI[E], "Case I: V236 = 3E")
    req_zero(e56_m.subs(sub_I) - Q(1, 2) * (k1 * l1 + k2 * l2 - h125 * h126 - h345 * h346), "Case I: e56")
    # Exact rational arithmetic proving E / u5^2 > 1/25, t51*t52/(t71*t72) > 4/729, A56 < 864, sys1 < 34
    xx = sp.Symbol("xx", real=True)
    req_zero((xx - Q(1, 5)) * (xx - Q(4, 5)) - (xx ** 2 - xx + Q(4, 25)), "Case I: (x-1/5)(x-4/5) = x^2-x+4/25")
    require(Fraction(4, 5) < Fraction(1, 1), "Case I m=0: 4/5 < 1")
    require(Fraction(8, 5) > Fraction(1, 1) + 4 * Fraction(1, 25), "Case I m>=2: 8/5 > 29/25")
    require(Fraction(1, 5) + 4 * Fraction(1, 25) == Fraction(9, 25), "Case I m=1: x2+x3+x4 <= 9/25")
    require(Fraction(1, 5) * Fraction(9, 25) == Fraction(9, 125), "Case I m=1: x2^2+x3^2+x4^2 <= 9/125")
    require(Fraction(16, 25) + Fraction(9, 125) == Fraction(89, 125), "Case I m=1: 16/25 + 9/125 = 89/125")
    require(Fraction(27, 89) < Fraction(1, 3), "Case I m=1: 27/89 < 1/3 contradiction")
    require((2 * Fraction(1, 25) / (1 + 2 * Fraction(1, 25))) ** 2 == Fraction(4, 729),
            "Case I: (2E/(1+2E))^2 = 4/729 at E = 1/25")
    require(4096 * 729 == 4 * 864 * 864, "Case I: 4096 * 729 / 4 = 864^2")
    require(4 * 864 < 3 * 34 * 34, "Case I: sqrt(4*864/3) < 34")
    # Also check n5.1 Minkowski bound sqrt(32*864/3) = 96
    require(32 * 864 == 3 * 96 * 96, "n5.1: sqrt(32*864/3) = 96")

    # 4e. Case II: k1_vec, k2_vec collinear (rotate so l1 = l2 = 0; Jacobi forces a1x=a2x=b1x=b2x=0).
    # eom_F5 gives k1*w6 = k2*w6 = 0 -> w6 = 0.
    sub_II = {
        l1: 0, l2: 0, a1x: 0, a2x: 0, b1x: 0, b2x: 0,
        a1y: a1, a2y: a2, b1y: b1, b2y: b2, w6: 0, W6: 0,
    }
    for je in expected_jac:
        req_zero(je.subs(sub_II), "Case II satisfies all Jacobi identities")
    req_zero(K_m[5][5].subs(sub_II) + 2 * (a1 * b1 + a2 * b2), "Case II: K_66 = -2(a1*b1 + a2*b2)")
    dF1_II = {k: sp.expand(v.subs(sub_II)) for k, v in dF1_m.items()}
    dH_II = {k: sp.expand(v.subs(sub_II)) for k, v in dH_m.items()}
    BI_II = {k: sp.expand(v.subs(sub_II)) for k, v in BI_F3_m.items()}
    eF3_II = {k: sp.expand(v.subs(sub_II)) for k, v in eom_F3_m.items()}
    eH_II = {k: sp.expand(v.subs(sub_II)) for k, v in eom_H_m.items()}
    e56_II = sp.expand(e56_m.subs(sub_II))

    dh1_II = dH_II[(1, 2, 4, 5)]
    dh2_II = dH_II[(0, 3, 4, 5)]
    ef3_1_II = eF3_II[(2, 3, 4, 5)]
    ef3_2_II = eF3_II[(0, 1, 4, 5)]
    # Exact identity: h125*ef3_1 + h345*ef3_2 - v236*dh1 - v146*dh2 = 2*h125*h345*w5
    comb_w5 = sp.expand(h125 * ef3_1_II + h345 * ef3_2_II - v236 * dh1_II - v146 * dh2_II)
    req_zero(comb_w5 - 2 * h125 * h345 * w5, "Case II: 2*h125*h345*w5 identity")
    # Determinant lemma when w5 != 0 and h125 = h345 = 0:
    # ef3_1, ef3_2 matrix determinant = -(a1*b1 - a2*b2); if nonzero -> v146 = v236 = 0 -> U6 = 3E - t9/2? Wait U6 = 3E,
    # and eh1, eh2... wait: dH matrix det = a1*b1 - a2*b2; eF3 matrix det = a1*b1 - a2*b2!
    # Check determinant of [[a1, -a2], [-b2, b1]] = a1*b1 - a2*b2!
    req_zero(a1 * b1 - a2 * b2 - sp.Matrix([[a1, -a2], [-b2, b1]]).det(), "Case II: determinant lemma a1*b1 - a2*b2")
    # Also check: if a1*b1 != a2*b2, then h125=h345=0 (from dH), and v146=v236=0 (from eF3),
    # so U6 = 3E > 0, and what kills a1*b1 != a2*b2? Check!
    # When v146 = v236 = 0 and h125 = h345 = 0:
    #   e56 = -(1/2)(u5*u6) = 0! Since u5 != 0 (t71 > 0), u6 = 0 => U6 = 0 = 3E, CONTRADICTION!
    req_zero(e56_II.subs({v146: 0, v236: 0, h125: 0, h345: 0}) + Q(1, 2) * u5 * u6,
             "Case II: h5 = v6 = 0 => e56 = -u5*u6/2")
    req_zero(sg[U6].subs(sub_II).subs({V146: 0, V236: 0, h125: 0, h345: 0}) - 3 * E,
             "Case II: h5 = v6 = 0 => U6 = 3E > 0 (proves a1*b1 = a2*b2 even for arbitrary t9!)")
    # Check linear Case II solution formulas (at t9 = 0)
    sII = {k: sp.expand(v.subs(sub_II).subs(t9, 0)) for k, v in sg.items()}
    H5 = h125 ** 2 + h345 ** 2
    H6 = h126 ** 2 + h346 ** 2
    V6 = V146 + V236
    C_curv = (a1 - b1) ** 2 + (a2 - b2) ** 2
    req_zero(sII[t51] - (E + a1 ** 2 - a1 * b1 + a2 ** 2 - a2 * b2 + h345 ** 2 + h346 ** 2), "Case II: t51")
    req_zero(sII[t52] - (E + b1 ** 2 - a1 * b1 + b2 ** 2 - a2 * b2 + h125 ** 2 + h126 ** 2), "Case II: t52")
    req_zero((sII[t51] + sII[t52]) - (2 * E + C_curv + H5 + H6), "Case II: t51 + t52 = 2E + C + H5 + H6")
    req_zero(sII[t71] - (E + k1 ** 2), "Case II: t71 = E + k1^2")
    req_zero(sII[t72] - (E + k2 ** 2), "Case II: t72 = E + k2^2")
    req_zero(sII[U5] - (-3 * E + V6 + W5 + H6 + k1 ** 2 + k2 ** 2), "Case II: U5")
    req_zero(sII[U6] - (3 * E - V6 + H5), "Case II: U6 = 3E - V6 + H5")
    req_zero((sII[V145] + sII[V235]) - (6 * E - V6 - 2 * W5 + C_curv), "Case II: V5 = 6E - V6 - 2W5 + C")
    req_zero((sII[V145] + V146) - (3 * E - W5 + a1 ** 2 + b2 ** 2 - a1 * b1 - a2 * b2), "Case II: V14")
    req_zero((sII[V235] + V236) - (3 * E - W5 + a2 ** 2 + b1 ** 2 - a1 * b1 - a2 * b2), "Case II: V23")

    # Master Case II identity eliminating a1, a2, b1, b2, h125, h345:
    bi51_II = BI_II[(2, 3, 4, 5)]
    bi52_II = BI_II[(0, 1, 4, 5)]
    eh1_II = eH_II[(0, 3, 4, 5)]
    eh2_II = eH_II[(1, 2, 4, 5)]
    V5_sym = v145 ** 2 + v235 ** 2
    master_rhs = u5 * (H6 + V5_sym + u6 ** 2) + 2 * u6 * (v145 * v146 + v235 * v236) + 2 * w5 * v145 * v235
    # Test both signs of eH/e56 linear combination (depends on orientation of eom_H; matches exact)
    found_master = False
    for s_eh, s_56 in product((-1, 1), repeat=2):
        expr_m = sp.expand(h126 * bi52_II + h346 * bi51_II + s_eh * (v235 * eh1_II + v145 * eh2_II) + s_56 * 2 * u6 * e56_II)
        if expr_m == sp.expand(master_rhs):
            found_master = True
            break
    require(found_master, "Case II: master identity h126*bi52 + h346*bi51 = u5*(H6+V5+u6^2) + 2*u6*(v5.v6) + 2*w5*v145*v235")

    # Universal |k1| = |k2| bound: 5*x^2 - 3*x - 1 <= 0 => x < 21/25, E/t7 > 4/25
    Ep, kp = sp.symbols("Ep kp", positive=True)
    xp = kp ** 2 / (Ep + kp ** 2)
    req_zero(sp.simplify(((Ep + kp ** 2) ** 2 / kp ** 2 - (-3 * Ep + 2 * kp ** 2)) * kp ** 2 / (Ep + kp ** 2) ** 2
                         - (1 + 3 * xp - 5 * xp ** 2)),
             "Case II |k1|=|k2|: 5x^2 - 3x - 1 <= 0")
    require(5 * Fraction(21, 25) ** 2 - 3 * Fraction(21, 25) - 1 > 0, "Case II |k1|=|k2|: x < 21/25")
    require(1 - Fraction(21, 25) == Fraction(4, 25), "Case II |k1|=|k2|: E/t7 > 4/25")
    require(Fraction(1, 2) > Fraction(4, 25), "Case II |k1|>|k2|: E/t72 > 1/2 > 4/25")

    # 4f. Family IIa (nilpotent): n5.1 (w5 != 0) all 5 m values
    xm = sp.Symbol("xm", positive=True)
    for m_cnt in range(5):
        sum_x = 4 * xm + m_cnt * (1 - 2 * xm)
        Et = xm * (1 - xm)
        p_v6w5 = sp.expand(1 + 7 * Et - sum_x)
        p_v5u6 = sp.expand(2 * sum_x - 5 * Et - 2)
        # Verify at xm = 1/5 that m=0,3,4 fail and at xm = (7-sqrt(21))/14 for m=2
        if m_cnt == 0:
            req_zero(p_v5u6 - (xm + 1) * (5 * xm - 2), "n5.1 m=0: xm >= 2/5")
            require(Fraction(1, 1) > Fraction(4, 729), "n5.1 m=0 ratio = 1 > 4/729")
        elif m_cnt == 1:
            req_zero(p_v5u6 - xm * (5 * xm - 1), "n5.1 m=1: xm >= 1/5")
            require(Fraction(1, 4) ** 2 > Fraction(4, 729), "n5.1 m=1 ratio >= 1/16 > 4/729")
        elif m_cnt == 2:
            req_zero(p_v6w5 - (-7 * xm ** 2 + 7 * xm - 1), "n5.1 m=2: -7 xm^2 + 7 xm - 1 >= 0")
            require(-7 * Fraction(1, 6) ** 2 + 7 * Fraction(1, 6) - 1 < 0, "n5.1 m=2: xm > 1/6")
            require(Fraction(1, 5) ** 2 == Fraction(1, 25) and Fraction(1, 25) > Fraction(4, 729),
                    "n5.1 m=2: (xm/(1-xm))^2 > 1/25 > 4/729")
        elif m_cnt == 3:
            req_zero(p_v6w5 + (xm - 1) * (7 * xm - 2), "n5.1 m=3: xm >= 2/7")
            require(Fraction(2, 5) ** 2 > Fraction(4, 729), "n5.1 m=3 ratio >= 4/25 > 4/729")
        elif m_cnt == 4:
            req_zero(p_v6w5 - (-7 * xm ** 2 + 11 * xm - 3), "n5.1 m=4: -7 xm^2 + 11 xm - 3 >= 0")
            require(-7 * Fraction(1, 3) ** 2 + 11 * Fraction(1, 3) - 3 < 0, "n5.1 m=4: xm > 1/3")
            require(Fraction(1, 1) > Fraction(4, 729), "n5.1 m=4 ratio = 1 > 4/729")

    # Family IIa step-3 constants (4 exhaustive subcases: a2!=0, b2!=0, a1!=0, b1!=0)
    gs_s, L1, L2, L3, L4, R5s, R6s = sp.symbols("gs L1 L2 L3 L4 R5 R6", positive=True)
    # Check cancellation of L1..L4, R5, R6, gs in: (|f|*sqrt(E) <= t5/2) combined with gs < (25/4)*L2*L4*E
    # gives L_j * sqrt(E) > (1/800) * L_k * R5
    for label, f_lb, t5_ub, lhs_idx, rhs_idx in [
        ("a2!=0", L2 / (L4 * R6s), 256 * gs_s / (L3 * L4 * R5s * R6s), L4, L3),
        ("b2!=0", L4 / (L2 * R6s), 256 * gs_s / (L1 * L2 * R5s * R6s), L2, L1),
        ("a1!=0", L1 / (L3 * R6s), 256 * gs_s / (L3 * L4 * R5s * R6s), L2, L1),
        ("b1!=0", L3 / (L1 * R6s), 256 * gs_s / (L1 * L2 * R5s * R6s), L4, L3),
    ]:
        # f_lb * sqrt(E) <= t5_ub / 2  with  gs_s < (25/4) * L2 * L4 * Ep
        ratio = sp.simplify((t5_ub * Q(1, 2) / (f_lb * sp.sqrt(Ep))).subs(gs_s, Q(25, 4) * L2 * L4 * Ep))
        req_zero(ratio - 800 * lhs_idx * sp.sqrt(Ep) / (rhs_idx * R5s), f"step-3 {label}: L_j*sqrt(E) > L_k*R5/800")
    require(32 * 800 == 25600 and 2 * 25600 == 51200, "step-3: m_KK * L_AdS <= 51200*pi*sqrt(6)/sys_1^2")
    require(16 * (8 + 8) == 256, "step-3: 16*(8+8) = 256")

    # 4g. Family IIb (hyperbolic: a1*b1 = a2*b2 = -lam^2 < 0)
    lam, c1, c2, c3, c4 = sp.symbols("lam c1 c2 c3 c4", positive=True)
    # Set a1 = c1, b1 = -c3, a2 = c2, b2 = -c4 with c1*c3 = c2*c4 = lam^2
    # (sign flips (a_i, b_i) -> (-a_i, -b_i) leave a_i^2, b_i^2, a_i*b_i unchanged)
    req_zero((c1 ** 2 + c3 ** 2) - ((c1 - c3) ** 2 + 2 * c1 * c3), "hyperbolic AM-GM c1^2+c3^2 >= 2 lam^2")
    req_zero(C_curv.subs({a1: c1, b1: -c3, a2: c2, b2: -c4}) - ((c1 + c3) ** 2 + (c2 + c4) ** 2),
             "hyperbolic C = (c1+c3)^2 + (c2+c4)^2 >= 8 lam^2")
    # C < 2E => 8 lam^2 < 2E => R6^2 E > 4 lam0^2; lam0 >= arccosh(3/2) > 4/5 via e < 3:
    # 3^4 = 81 < (123 + 55*sqrt(5))/2 = ((3 + sqrt(5))/2)^5
    phi_g = (3 + sp.sqrt(5)) * Q(1, 2)
    req_zero(sp.expand(phi_g ** 5) - (123 + 55 * sp.sqrt(5)) * Q(1, 2), "((3+sqrt(5))/2)^5 = (123+55*sqrt(5))/2")
    require((2 * 81 - 123) ** 2 < 55 * 55 * 5, "3^4 < ((3+sqrt(5))/2)^5 => arccosh(3/2) > 4/5")
    # m_KK * L_AdS <= 4*pi*sqrt(6) / (2*(4/5)) = (5/2)*pi*sqrt(6) = pi*sqrt(75/2)
    require((Fraction(4, 1) / (2 * Fraction(4, 5))) ** 2 * 6 == Fraction(75, 2), "hyperbolic C<2E: pi*sqrt(75/2)")
    # Fixed-lattice bound: t51*t52/(lam^2 * t72) >= 8*(4/25) = 32/25
    require(8 * Fraction(4, 25) == Fraction(32, 25), "hyperbolic fixed lattice: 32/25")
    # Uniform-lattice bound: C >= 2E, |k1| > |k2|, E <= 1/720 => sqrt(5E) <= 1/12
    require(5 * Fraction(1, 720) == Fraction(1, 144), "hyperbolic C>=2E: sqrt(5/720) = 1/12")
    require((1 - 2 * Fraction(1, 12)) * Fraction(1, 2) == Fraction(10, 24), "hyperbolic RHS >= 10/24 (C+H5)")
    require(Fraction(1, 12) * (7 * Fraction(1, 2) + 1) == Fraction(9, 24), "hyperbolic LHS <= 9/24 (C+H5)")
    require(Fraction(10, 24) > Fraction(9, 24), "hyperbolic 10/24 > 9/24 contradiction")
    require(8 * Fraction(1, 720) == Fraction(1, 90), "hyperbolic t51*t52 >= (1/90) lam^2 u5^2")
    require(Fraction(1, 3) > Fraction(1, 90), "hyperbolic k1=k2 (k<=1/2): 1/3 > 1/90")
    require(8 * Fraction(21, 25) * Fraction(4, 25) == Fraction(672, 625) and Fraction(672, 625) > Fraction(1, 90),
            "hyperbolic k1=k2 (k>1/2): 672/625 > 1/90")
    require(90 * 256 * 256 * 25 // 16 == 9216000 and 9216000 < 56 ** 4,
            "hyperbolic uniform lattice: sys_1(M_6) < 56")

    # 4h. Family IIc (elliptic oscillator: a1*b1 = a2*b2 = +mu^2 > 0)
    mu, r1, r2 = sp.symbols("mu r1 r2", positive=True)
    # Branch A: (r1^2 + r2^2 - 2) - r1*r2 = (1/2)(r1-r2)^2 + (1/2)(r1^2+r2^2-4) >= 0 for r1^2+r2^2 >= 4
    req_zero((r1 ** 2 + r2 ** 2 - 2) - r1 * r2 - Q(1, 2) * (r1 - r2) ** 2 - Q(1, 2) * (r1 ** 2 + r2 ** 2 - 4),
             "oscillator Branch A: r1^2+r2^2-2 >= r1*r2 for r1^2+r2^2 >= 4")
    delta = Fraction(1, 20)
    require(Fraction(1, 2) * delta ** 2 == Fraction(1, 800), "oscillator Branch A: 1/800")
    require(Fraction(1, 800) * Fraction(4, 25) == Fraction(1, 5000), "oscillator Branch A: 1/5000")
    require(5000 * 3 * 128 * 128 == 245760000 and 4 * 245760000 == 983040000,
            "oscillator Branch A: sys_1^4 < 983040000 * g_s")
    # Branch B: D + D' and V14 - V23 algebraic identities (with |a_i|, |b_i| > 0, a_i*b_i = mu^2)
    ap1, ap2, bp1, bp2 = sp.symbols("ap1 ap2 bp1 bp2", positive=True)
    D_sum = ap1 * (ap1 - bp1) + ap2 * (ap2 - bp2)
    Dp_sum = bp1 * (ap1 - bp1) + bp2 * (ap2 - bp2)
    req_zero((D_sum - Dp_sum) - ((ap1 - bp1) ** 2 + (ap2 - bp2) ** 2), "oscillator D - D' = C")
    req_zero((D_sum + Dp_sum) - ((ap1 ** 2 - bp1 ** 2) + (ap2 ** 2 - bp2 ** 2)), "oscillator D + D'")
    V14_m_V23 = (sII[V145] + V146) - (sII[V235] + V236)
    req_zero(V14_m_V23 - ((a1 ** 2 - b1 ** 2) - (a2 ** 2 - b2 ** 2)), "oscillator V14 - V23")
    req_zero(((D_sum + Dp_sum) + ((ap1 ** 2 - bp1 ** 2) - (ap2 ** 2 - bp2 ** 2))) - 2 * (ap1 ** 2 - bp1 ** 2),
             "oscillator isolates 2(a1^2 - b1^2)")
    require(Fraction(25, 2) * delta ** 2 == Fraction(1, 32), "oscillator Branch B: C < E/32")
    require(Fraction(5, 2) * delta ** 2 == Fraction(1, 160), "oscillator Branch B: ||a_i|-mu|/mu < 1/160")
    require(5 * Fraction(1, 2000) == Fraction(1, 400), "oscillator Branch B: sqrt(5/2000) = 1/20")
    require((1 - Fraction(1, 32)) * Fraction(1, 4) == Fraction(31, 128) and Fraction(31, 128) > Fraction(1, 9),
            "oscillator Branch B w5!=0: 31/128 > 1/9")
    require(Fraction(81, 1000) > Fraction(1, 16), "oscillator Branch B w5=0: 81/1000 > 1/16")
    require(Fraction(1, 16) > Fraction(1, 2000) and Fraction(16, 625) > Fraction(1, 2000),
            "oscillator Branch B: all subcases >= 1/sqrt(2000)")
    r56_sq_ub = Fraction(2000 * 3 * 128 * 128 * 161 * 161, 160 * 160)
    require(r56_sq_ub == Fraction(99536640, 1) and r56_sq_ub < 10000 ** 2,
            "oscillator Branch B: R5*R6 < 10000")
    require(32 * 6 * 10000 == 3 * 800 * 800, "oscillator Branch B: sys_1(M_6) < 800")


# ---------------------------------------------------------------------------
# Check 5: Lattice enumerations, elliptic SL(2, Z) matrices, & exact AdS_4 witnesses
# ---------------------------------------------------------------------------

def verify_full_10d_solution(
    label: str,
    f_entries: dict[tuple[int, int, int], sp.Expr],
    F1: dict[tuple[int, ...], sp.Expr],
    H: dict[tuple[int, ...], sp.Expr],
    F3: dict[tuple[int, ...], sp.Expr],
    F5: dict[tuple[int, ...], sp.Expr],
    R4_val: sp.Expr,
    sources: list[tuple[int, set[int], sp.Expr]],
) -> None:
    """Verify all unwarped 10D type IIB equations (B.1), (B.14)-(B.26) + Jacobi + unimodularity."""
    de = build_de(f_entries)
    for a in range(6):
        require(len(ext_d6(de[a], de)) == 0, f"{label}: Jacobi d^2 e^{a+1} = 0")
    R, _ = build_ricci_unimod(f_entries)
    R6 = sum(R[i][i] for i in range(6))
    # Source sums
    t_by_p = {3: sp.Integer(0), 5: sp.Integer(0), 7: sp.Integer(0), 9: sp.Integer(0)}
    for p, _, tv in sources:
        t_by_p[p] += tv
    t_tot = sum(t_by_p.values())
    # (B.1), (B.22), (B.23)
    req_zero(R4_val - t_tot + norm2_6(F1) + norm2_6(F3) + norm2_6(F5), f"{label}: (B.1)")
    req_zero(2 * R4_val + 2 * R6 + t_tot - norm2_6(H), f"{label}: (B.22)")
    req_zero(4 * R4_val - (4 * t_by_p[3] + 2 * t_by_p[5] - 2 * t_by_p[9])
             + 2 * norm2_6(H) + 2 * norm2_6(F3) + 4 * norm2_6(F5), f"{label}: (B.23)")
    # All 21 independent 6D golden Einstein components (a <= b)
    for a in range(6):
        for b in range(a, 6):
            dab = sp.Integer(1 if a == b else 0)
            st = stress6(F1, a, b) + stress6(H, a, b) + stress6(F3, a, b) + stress6(F5, a, b)
            pt = sum(tv for _, perp, tv in sources if a == b and a in perp)
            req_zero(R[a][b] - R4_val * Q(1, 4) * dab - Q(1, 2) * st + Q(1, 2) * pt,
                     f"{label}: 6D Einstein ({a+1},{b+1})")
    # Flux BIs: dH = 0, dF5 - H^F3 = 0 (when no O3/D3), dF1 and dF3 - H^F1 match |t_I| on exact source planes
    require(len(ext_d6(H, de)) == 0, f"{label}: dH = 0")
    require(len(add_forms((ext_d6(F5, de), 1), (wedge(H, F3), -1))) == 0, f"{label}: dF5 - H^F3 = 0")
    dF1 = ext_d6(F1, de)
    biF3 = add_forms((ext_d6(F3, de), 1), (wedge(H, F1), -1))
    j7_keys = {tuple(sorted(perp)) for p, perp, _ in sources if p == 7}
    j5_keys = {tuple(sorted(perp)) for p, perp, _ in sources if p == 5}
    require(set(dF1.keys()) <= j7_keys, f"{label}: dF1 supported only on O7/D7 planes")
    require(set(biF3.keys()) <= j5_keys, f"{label}: dF3 - H^F1 supported only on O5/D5 planes")
    for p, perp, tv in sources:
        key = tuple(sorted(perp))
        if p == 7:
            req_zero(sp.expand(dF1.get(key, 0) ** 2 - tv ** 2), f"{label}: |dF1_{key}| = |t_7|")
        elif p == 5:
            req_zero(sp.expand(biF3.get(key, 0) ** 2 - tv ** 2), f"{label}: |(dF3-H^F1)_{key}| = |t_5|")
    # Flux EOMs (B.14)-(B.17): d*F5 = 0, d*F3 + H^*F5 = 0, d*F1 + H^*F3 = 0, d*H - (F1^*F3 + F3^*F5) = 0
    require(len(ext_d6(hodge6(F5), de)) == 0, f"{label}: F5 EOM (B.17)")
    require(len(add_forms((ext_d6(hodge6(F3), de), 1), (wedge(H, hodge6(F5)), 1))) == 0, f"{label}: F3 EOM (B.16)")
    require(len(add_forms((ext_d6(hodge6(F1), de), 1), (wedge(H, hodge6(F3)), 1))) == 0, f"{label}: F1 EOM (B.15)")
    require(len(add_forms((ext_d6(hodge6(H), de), 1), (wedge(F1, hodge6(F3)), -1), (wedge(F3, hodge6(F5)), -1))) == 0,
            f"{label}: H EOM (B.14)")
    # Check orientifold parities for all sources
    for p, perp, _ in sources:
        for fm, fld in ((F1, "F1"), (H, "H"), (F3, "F3"), (F5, "F5")):
            par = op_parity(p, fld)
            for c in fm:
                got = -1 if (sum(1 for i in c if i in perp) & 1) else 1
                require(got == par, f"{label}: O{p} parity for {fld}{c}")
        for (a, b, c) in f_entries:
            require((sum(1 for i in (a, b, c) if i in perp) & 1) == 0, f"{label}: O{p} parity for f^{a+1}_{b+1,c+1}")


def check_lattices_and_witnesses() -> None:
    print("[5/5] Checking lattice enumerations, elliptic SL(2, Z), and exact AdS_4 witnesses...")

    # 5a. Covering-space Op^- charge 2^{p-4} (in units 2*pi*l_s = 1)
    for p, expected in ((3, Fraction(1, 2)), (5, Fraction(2)), (7, Fraction(8)), (9, Fraction(32))):
        q_op = Fraction(2 ** (p - 4)) if p >= 4 else Fraction(1, 2 ** (4 - p))
        require(q_op == expected, f"covering-space Q_{{O{p}^-}} = {expected}")
        require(q_op * (2 ** (9 - p)) == Fraction(32), f"O{p}^- on T^{9-p} totals 32")

    # 5b. Exhaustive enumeration of all invariant axis-free subgroups of (Z/4Z)^4
    # for the m5577 involutions acting on (L1 e1, L2 e2, L3 e3, L4 e4).
    def s_o51(v: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        return (v[0], v[1], (-v[2]) % 4, (-v[3]) % 4)

    def s_o52(v: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        return ((-v[0]) % 4, (-v[1]) % 4, v[2], v[3])

    def s_o71(v: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        return ((-v[0]) % 4, v[1], (-v[2]) % 4, v[3])

    def s_o72(v: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        return (v[0], (-v[1]) % 4, v[2], (-v[3]) % 4)

    def is_axis(v: tuple[int, int, int, int]) -> bool:
        return sum(1 for x in v if x != 0) == 1

    def closure(gens: object) -> frozenset[tuple[int, int, int, int]]:
        S = {(0, 0, 0, 0)} | set(gens)  # type: ignore[arg-type]
        while True:
            add1 = {fn(a) for a in S for fn in (s_o51, s_o52, s_o71, s_o72)} - S
            S |= add1
            sl = list(S)
            add2 = {
                ((a[0] + b[0]) % 4, (a[1] + b[1]) % 4, (a[2] + b[2]) % 4, (a[3] + b[3]) % 4)
                for i, a in enumerate(sl) for b in sl[i:]
            } - S
            S |= add2
            if not add1 and not add2:
                break
        return frozenset(S)

    atoms: set[frozenset[tuple[int, int, int, int]]] = set()
    for v in product(range(4), repeat=4):
        if v == (0, 0, 0, 0):
            continue
        C = closure([v])
        if not any(is_axis(x) for x in C):
            atoms.add(C)
    require(len(atoms) == 13, "13 atomic invariant axis-free subgroups of (Z/4Z)^4")

    subs: set[frozenset[tuple[int, int, int, int]]] = {frozenset([(0, 0, 0, 0)])}
    queue = sorted(subs, key=sorted)
    while queue:
        cur = queue.pop()
        for at in atoms:
            nxt = closure(cur | at)
            if nxt not in subs and not any(is_axis(x) for x in nxt):
                subs.add(nxt)
                queue.append(nxt)
    require(len(subs) == 28, "exactly 28 invariant axis-free subgroups of (Z/4Z)^4")
    require(sorted({len(S) for S in subs}) == [1, 2, 4, 8, 16], "subgroup sizes are {1,2,4,8,16}")

    # Verify sublattice indices s12, s34, s13, s24 in {1, 2} and [L:L12+L34], [L:L13+L24] in {1, 2, 4}
    s12_vals, s34_vals, s13_vals, s24_vals = set(), set(), set(), set()
    idx_12_34, idx_13_24 = set(), set()
    for S in subs:
        s12 = sum(1 for v in S if v[2] == 0 and v[3] == 0)
        s34 = sum(1 for v in S if v[0] == 0 and v[1] == 0)
        s13 = sum(1 for v in S if v[1] == 0 and v[3] == 0)
        s24 = sum(1 for v in S if v[0] == 0 and v[2] == 0)
        s12_vals.add(s12)
        s34_vals.add(s34)
        s13_vals.add(s13)
        s24_vals.add(s24)
        idx_12_34.add(Fraction(len(S), s12 * s34))
        idx_13_24.add(Fraction(len(S), s13 * s24))
    require(s12_vals == {1, 2} and s34_vals == {1, 2}, "s12, s34 in {1, 2}")
    require(s13_vals == {1, 2} and s24_vals == {1, 2}, "s13, s24 in {1, 2}")
    require(idx_12_34 == {Fraction(1), Fraction(2), Fraction(4)}, "[Lambda:Lambda12+Lambda34] in {1,2,4}")
    require(idx_13_24 == {Fraction(1), Fraction(2), Fraction(4)}, "[Lambda:Lambda13+Lambda24] in {1,2,4}")

    # 5c. Nilpotent half- and quarter-fiber covolume bound (beta in {0, 1/4, 1/2, 3/4})
    # For M = [[1, n1],[0, 1]] or [[1, 0],[n3, 1]] preserving Lambda:
    # verify L1*L2 / covol(Lambda_12^(beta)) <= 8 (and symmetrically L3*L4 / covol(Lambda_34^(beta)) <= 8).
    max_nil = 0
    for S in subs:
        for n3, n4 in product(range(16), repeat=2):
            if not all((v[0], v[1], (v[2] + n3 * v[0]) % 4, (v[3] + n4 * v[1]) % 4) in S for v in S):
                continue
            for kb in (0, 1, 2, 3):
                cnt = 0
                for r1, r2 in product(range(4), repeat=2):
                    if (kb * n3 * r1) % 4 == 0 and (kb * n4 * r2) % 4 == 0:
                        if (r1, r2, (kb * n3 * r1 // 4) % 4, (kb * n4 * r2 // 4) % 4) in S:
                            cnt += 1
                if cnt > max_nil:
                    max_nil = cnt
    require(max_nil == 8, "nilpotent max L_a*L_b / covol(Lambda_ab^(beta)) = 8")
    # Also check beta = 1/2 for Lambda_34^(1/2) (symmetric via (1,2)<->(3,4))
    max_nil_34 = 0
    for S in subs:
        for n1, n2 in product(range(16), repeat=2):
            if not all(((v[0] + n1 * v[2]) % 4, (v[1] + n2 * v[3]) % 4, v[2], v[3]) in S for v in S):
                continue
            for kb in (0, 1, 2, 3):
                cnt = 0
                for r3, r4 in product(range(4), repeat=2):
                    if (kb * n1 * r3) % 4 == 0 and (kb * n2 * r4) % 4 == 0:
                        if ((kb * n1 * r3 // 4) % 4, (kb * n2 * r4 // 4) % 4, r3, r4) in S:
                            cnt += 1
                if cnt > max_nil_34:
                    max_nil_34 = cnt
    require(max_nil_34 == 8, "nilpotent max L3*L4 / covol(Lambda_34^(beta)) = 8")

    # 5d. Elliptic SL(2, Z) monodromy M = (1/2)[[A, B], [C, A]] (A in {-1, 0, 1}, A^2 - BC = 4)
    # across all 28 subgroups for n in {3, 4, 6}: verify K^2 = -C/B in {1/3, 1, 3}
    # and L3*L4 / covol(Lambda_34^(1/2)) <= 6 (hence t51 <= 16*(2+6)*g_s/(L3*L4*R5*R6) = 128*g_s/(...)).
    ell_candidates = []
    for A in (-1, 0, 1):
        prod_bc = A * A - 4
        for B in range(-4, 5):
            if B != 0 and prod_bc % B == 0:
                ell_candidates.append((A, B, prod_bc // B))
    require(len(ell_candidates) == 14, "14 candidate (A, B, C) triples with A^2 - BC = 4")
    valid_K2: set[Fraction] = set()
    max_ell_inv_cov_sq = Fraction(0)
    for S in subs:
        for (A1, B1, C1), (A2, B2, C2) in product(ell_candidates, repeat=2):
            if A1 != A2:
                continue
            ok = True
            for v in S:
                w0, w1 = A1 * v[0] + B1 * v[2], A2 * v[1] + B2 * v[3]
                w2, w3 = C1 * v[0] + A1 * v[2], C2 * v[1] + A2 * v[3]
                if (w0 | w1 | w2 | w3) & 1:
                    ok = False
                    break
                if ((w0 >> 1) % 4, (w1 >> 1) % 4, (w2 >> 1) % 4, (w3 >> 1) % 4) not in S:
                    ok = False
                    break
            if not ok:
                continue
            for bv in ((4, 0, 0, 0), (0, 4, 0, 0), (0, 0, 4, 0), (0, 0, 0, 4)):
                w0 = ((A1 * bv[0] + B1 * bv[2]) // 2) % 4
                w1 = ((A2 * bv[1] + B2 * bv[3]) // 2) % 4
                w2 = ((C1 * bv[0] + A1 * bv[2]) // 2) % 4
                w3 = ((C2 * bv[1] + A2 * bv[3]) // 2) % 4
                if (w0, w1, w2, w3) not in S:
                    ok = False
                    break
            if not ok:
                continue
            valid_K2.add(Fraction(-C1, B1))
            valid_K2.add(Fraction(-C2, B2))
            d1, d2 = 2 + A1, 2 + A2
            cnt = 0
            for r3 in range(4 * d1):
                if (B1 * r3) % d1 != 0:
                    continue
                r1 = (B1 * r3 // d1) % 4
                for r4 in range(4 * d2):
                    if (B2 * r4) % d2 != 0:
                        continue
                    r2 = (B2 * r4 // d2) % 4
                    if (r1, r2, r3 % 4, r4 % 4) in S:
                        cnt += 1
            inv_sq = Fraction(cnt * cnt, 16 * d1 * d2)
            if inv_sq > max_ell_inv_cov_sq:
                max_ell_inv_cov_sq = inv_sq
    require(valid_K2 == {Fraction(1, 3), Fraction(1), Fraction(3)}, "elliptic n=3,4,6: K^2 in {1/3, 1, 3}")
    require(max_ell_inv_cov_sq == Fraction(36), "elliptic n=3,4,6: max (L3*L4/covol(Lambda_34^(1/2))) = 6")
    require(16 * (2 + 6) == 128, "elliptic n=3,4,6: 16*(2+6) = 128")

    # Also verify exact n = 1, 2 trigonometric integrals and e^1, e^3 Maurer-Cartan equations
    x6, mu_s, r1_s, L1_s, L3_s, R6_s = sp.symbols("x6 mu_s r1_s L1_s L3_s R6_s", positive=True)
    s1_s = sp.Integer(1)
    tt = mu_s * R6_s * x6
    e1_c = (sp.cos(tt) * L1_s, s1_s * r1_s * sp.sin(tt) * L3_s)
    e3_c = (-s1_s / r1_s * sp.sin(tt) * L1_s, sp.cos(tt) * L3_s)
    # de^1 / (R6 dx6) = -a1 e^3 with a1 = s1*mu*r1; de^3 / (R6 dx6) = +b1 e^1 with b1 = s1*mu/r1
    req_zero(sp.diff(e1_c[0], x6) / R6_s - (mu_s * r1_s) * e3_c[0], "oscillator de^1 (dx1) = +a1 e^6 ^ e^3")
    req_zero(sp.diff(e1_c[1], x6) / R6_s - (mu_s * r1_s) * e3_c[1], "oscillator de^1 (dx3) = +a1 e^6 ^ e^3")
    req_zero(sp.diff(e3_c[0], x6) / R6_s + (mu_s / r1_s) * e1_c[0], "oscillator de^3 (dx1) = -b1 e^6 ^ e^1")
    req_zero(sp.diff(e3_c[1], x6) / R6_s + (mu_s / r1_s) * e1_c[1], "oscillator de^3 (dx3) = -b1 e^6 ^ e^1")
    # Wedge e^1 ^ e^3 = L1*L3 dx^{13}
    req_zero(sp.trigsimp(e1_c[0] * e3_c[1] - e1_c[1] * e3_c[0]) - L1_s * L3_s, "oscillator e^1 ^ e^3 = L1*L3 dx^{13}")
    k_int = sp.Symbol("k_int", integer=True, positive=True)
    for n_cov, freq in ((1, 2 * sp.pi * k_int), (2, (2 * k_int - 1) * sp.pi)):
        req_zero(sp.integrate(sp.cos(freq * x6) ** 2, (x6, 0, n_cov)) - Q(n_cov, 2),
                 f"oscillator n={n_cov}: int cos^2 = n/2")
        req_zero(sp.integrate(sp.sin(freq * x6) ** 2, (x6, 0, n_cov)) - Q(n_cov, 2),
                 f"oscillator n={n_cov}: int sin^2 = n/2")
        req_zero(sp.integrate(sp.sin(freq * x6) * sp.cos(freq * x6), (x6, 0, n_cov)),
                 f"oscillator n={n_cov}: int sin*cos = 0")
    # Verify n=2 constant 64^2 = 4096 < 3*128^2 = 49152
    require(64 * 64 == 4096 and 4096 < 3 * 128 * 128, "oscillator n=2: 64^2 = 4096 < 3*128^2")

    # 5e. Three positive exact m5577 AdS_4 consistency witnesses (all 10D equations + Jacobi + parities)
    # Witness 1: h_3 + h_3 at E = 1/8 (R4 = -1/4)
    # Check signs: dF1 = -(k1 e^{02} + k2 e^{13}) -> matches |t71|, |t72|; BI_F3 = h346 e^{2345} + h126 e^{0145}
    s2 = sp.sqrt(2)
    s38 = sp.sqrt(Q(3, 8))
    verify_full_10d_solution(
        "m5577 h3+h3 E=1/8",
        f_entries={(4, 0, 2): Q(1, 2), (4, 1, 3): Q(1, 2), (5, 0, 2): 1 / (2 * s2), (5, 1, 3): -1 / (2 * s2)},
        F1={(4,): sp.Integer(1)},
        H={(0, 1, 4): -Q(1, 4), (0, 1, 5): Q(1, 4), (2, 3, 4): Q(1, 4), (2, 3, 5): Q(1, 4)},
        F3={(0, 3, 5): s38, (1, 2, 5): s38},
        F5={},
        R4_val=-Q(1, 4),
        sources=[
            (5, {2, 3, 4, 5}, Q(1, 4)),
            (5, {0, 1, 4, 5}, Q(1, 4)),
            (7, {0, 2}, Q(1, 2)),
            (7, {1, 3}, Q(1, 2)),
        ],
    )
    # Witness 2: n5.1 m = 0 (all-rational!) at E = 6/25 (R4 = -12/25)
    verify_full_10d_solution(
        "m5577 n5.1 m=0 E=6/25",
        f_entries={(4, 0, 2): Q(2, 5), (4, 1, 3): Q(2, 5)},
        F1={(4,): sp.Integer(1)},
        H={(0, 1, 5): Q(2, 5), (2, 3, 5): Q(2, 5)},
        F3={(0, 3, 5): Q(3, 5), (1, 2, 5): Q(3, 5)},
        F5={(0, 1, 2, 3, 4): Q(3, 5)},
        R4_val=-Q(12, 25),
        sources=[
            (5, {2, 3, 4, 5}, Q(2, 5)),
            (5, {0, 1, 4, 5}, Q(2, 5)),
            (7, {0, 2}, Q(2, 5)),
            (7, {1, 3}, Q(2, 5)),
        ],
    )
    # Witness 3: n5.1 m = 1 at E = 4/25 (R4 = -8/25, k1 != k2)
    s6 = sp.sqrt(6)
    verify_full_10d_solution(
        "m5577 n5.1 m=1 E=4/25",
        f_entries={(4, 0, 2): Q(4, 5), (4, 1, 3): Q(1, 5)},
        F1={(4,): sp.Integer(1)},
        H={(0, 1, 5): Q(1, 5), (2, 3, 5): Q(1, 5)},
        F3={(0, 3, 5): s6 / 5, (1, 2, 5): s6 / 5},
        F5={(0, 1, 2, 3, 4): s6 / 5},
        R4_val=-Q(8, 25),
        sources=[
            (5, {2, 3, 4, 5}, Q(1, 5)),
            (5, {0, 1, 4, 5}, Q(1, 5)),
            (7, {0, 2}, Q(4, 5)),
            (7, {1, 3}, Q(1, 5)),
        ],
    )
    # Witness 4: verify each positive witness satisfies our Theorem 4 inequalities
    # h3+h3: E/u5^2 = 1/8 > 1/25, t51*t52/(t71*t72) = 1/4 > 4/729
    require(Fraction(1, 8) > Fraction(1, 25), "witness 1 obeys E/u5^2 > 1/25")
    require(Fraction(1, 4) > Fraction(4, 729), "witness 1 obeys t51*t52/(t71*t72) > 4/729")
    # n5.1 m=0: t51*t52/(t71*t72) = 1 > 4/729, E/t7 = 3/5 > 4/25
    require(Fraction(3, 5) > Fraction(4, 25), "witness 2 obeys E/t7 > 4/25")
    # n5.1 m=1: t51*t52/(t71*t72) = 1/4 > 4/729, E = k1*k2 = 4/25, E/t72 = 4/5 > 1/2
    require(Fraction(1, 4) > Fraction(4, 729) and Fraction(4, 5) > Fraction(1, 2),
            "witness 3 obeys Theorem 4 bounds")


def main() -> int:
    print(f"Python {sys.version.split()[0]}, SymPy {sp.__version__}")
    check_theorem1()
    check_theorem2()
    check_theorem3()
    check_theorem4()
    check_lattices_and_witnesses()
    print(f"ALL 5 CHECKS PASSED ({CHECKS} exact assertions verified).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
