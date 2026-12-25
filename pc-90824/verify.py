#!/usr/bin/env python3
"""Verification script for PC-90824 (PAL-BAOAB O(h^2) bias and alpha -> inf limit).

Section A: Exact rational, symbolic (SymPy), and certified interval-arithmetic
    (python-flint arb/acb) checks supporting the rigorous proofs in PROOF.md.
Section B: Deterministic floating-point numerical illustrations (PDE solvers and
    Monte Carlo Richardson extrapolation). Clearly separated; NOT used as proof.

Exit status:
    0 if all checks pass (final line: VERIFIED)
    1 if any check fails (final line: NOT VERIFIED)
    2 if unexpected command-line arguments are supplied
"""

from fractions import Fraction
import math
import sys

import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.sparse.linalg import spsolve
import sympy as sp
from flint import acb, arb, ctx


FAILURES = []


def check(cond, label, detail=""):
    if bool(cond):
        msg = f"[PASS] {label}"
        if detail:
            msg += f" -- {detail}"
        print(msg)
    else:
        msg = f"[FAIL] {label}"
        if detail:
            msg += f" -- {detail}"
        print(msg)
        FAILURES.append(label)


# ---------------------------------------------------------------------------
# Section A1: Free associative algebra Q<A, B, O> and Talay-Tubaro cancellation
# ---------------------------------------------------------------------------

def poly_add(p, q, scale=Fraction(1)):
    out = dict(p)
    for w, c in q.items():
        nv = out.get(w, Fraction(0)) + scale * c
        if nv == 0:
            out.pop(w, None)
        else:
            out[w] = nv
    return out


def poly_mul(p, q, max_deg):
    out = {}
    for w1, c1 in p.items():
        l1 = len(w1)
        for w2, c2 in q.items():
            if l1 + len(w2) <= max_deg:
                w = w1 + w2
                nv = out.get(w, Fraction(0)) + c1 * c2
                if nv == 0:
                    out.pop(w, None)
                else:
                    out[w] = nv
    return out


def poly_comm(p, q, max_deg):
    return poly_add(poly_mul(p, q, max_deg), poly_mul(q, p, max_deg), Fraction(-1))


def poly_exp(p, max_deg):
    out = {"": Fraction(1)}
    term = {"": Fraction(1)}
    for k in range(1, max_deg + 1):
        term = poly_mul(term, p, max_deg)
        if not term:
            break
        out = poly_add(out, term, Fraction(1, math.factorial(k)))
    return out


def poly_scale(p, s):
    if s == 0:
        return {}
    return {w: c * s for w, c in p.items()}


def poly_deg(p, d):
    return {w: c for w, c in p.items() if len(w) == d}


def run_a1():
    print("=== SECTION A1: Exact free-algebra BAOAB/OABAO and Talay-Tubaro ===")
    md = 4
    A = {"A": Fraction(1)}
    B = {"B": Fraction(1)}
    O = {"O": Fraction(1)}
    L = poly_add(poly_add(A, B), O)
    eB2 = poly_exp(poly_scale(B, Fraction(1, 2)), md)
    eA2 = poly_exp(poly_scale(A, Fraction(1, 2)), md)
    eO = poly_exp(O, md)

    Ph = poly_mul(poly_mul(poly_mul(poly_mul(eB2, eA2, md), eO, md), eA2, md), eB2, md)

    AB = poly_add(A, B)
    S2 = {}
    S2 = poly_add(S2, poly_comm(A, poly_comm(A, B, md), md), Fraction(1, 12))
    S2 = poly_add(S2, poly_comm(B, poly_comm(B, A, md), md), Fraction(-1, 24))
    S2 = poly_add(S2, poly_comm(O, poly_comm(O, AB, md), md), Fraction(1, 12))
    S2 = poly_add(S2, poly_comm(A, poly_comm(O, B, md), md), Fraction(1, 12))
    S2 = poly_add(S2, poly_comm(O, poly_comm(A, B, md), md), Fraction(1, 12))
    S2 = poly_add(S2, poly_comm(A, poly_comm(A, O, md), md), Fraction(-1, 24))
    S2 = poly_add(S2, poly_comm(B, poly_comm(B, O, md), md), Fraction(-1, 24))

    L2 = poly_mul(L, L, md)
    L3 = poly_mul(L2, L, md)
    L4 = poly_mul(L3, L, md)
    expected = {"": Fraction(1)}
    expected = poly_add(expected, L, Fraction(1))
    expected = poly_add(expected, L2, Fraction(1, 2))
    expected = poly_add(expected, L3, Fraction(1, 6))
    expected = poly_add(expected, S2, Fraction(1))
    expected = poly_add(expected, L4, Fraction(1, 24))
    expected = poly_add(expected, poly_mul(L, S2, md), Fraction(1, 2))
    expected = poly_add(expected, poly_mul(S2, L, md), Fraction(1, 2))

    diff = poly_add(Ph, expected, Fraction(-1))
    check(len(diff) == 0, "A1.1 BAOAB expansion in Q<A,B,O> to degree 4",
          f"nonzero_diff_terms={len(diff)}, deg3_terms={len(poly_deg(S2, 3))}")

    # Also verify OABAO degree-3 error of inner ABA: e^{A/2} e^B e^{A/2}
    eO2 = poly_exp(poly_scale(O, Fraction(1, 2)), 3)
    eB = poly_exp(B, 3)
    P_oabao = poly_mul(poly_mul(poly_mul(poly_mul(eO2, eA2, 3), eB, 3), eA2, 3), eO2, 3)
    S2_oabao = poly_add(poly_deg(P_oabao, 3), poly_scale(poly_deg(L3, 3), Fraction(-1, 6)))
    # Check every word in S2_oabao - (1/12 [B,[B,A]] - 1/24 [A,[A,B]]) has O either first or last or on L=A+B+O
    # Specifically evaluate S2_oabao^* 1 using O 1 = 0 and (A+B) 1 = 0 (since A^*+B^* = -(A+B)):
    # Rewrite rule on right: word ending in 'O' -> 0, word ending in 'B' -> -word ending in 'A'.
    def act_on_one_adjoint(p):
        # In Q<A*, B*, O>, O 1 = 0 and (A* + B*) 1 = 0 => B* 1 = -A* 1.
        # Keep only words not ending in O, replace trailing B with -A.
        out = {}
        for w, c in p.items():
            if not w:
                out[w] = out.get(w, Fraction(0)) + c
                continue
            if w[-1] == "O":
                continue
            if w[-1] == "B":
                w2, c2 = w[:-1] + "A", -c
            else:
                w2, c2 = w, c
            nv = out.get(w2, Fraction(0)) + c2
            if nv == 0:
                out.pop(w2, None)
            else:
                out[w2] = nv
        return out

    # Note: e^{A/2} e^B e^{A/2} acting on 1 at degree 3 (with B1=-A1, and O 1 = 0):
    # (P_oabao^* 1)_3 = (e^{O/2} (e^{A*/2} e^{B*} e^{A*/2} 1))_3.
    # Also verify (e^{A*/2} e^{B*} e^{A*/2} 1)_1 = 0 and _2 = 0!
    P_aba = poly_mul(poly_mul(eA2, eB, 3), eA2, 3)
    aba1 = act_on_one_adjoint(poly_deg(P_aba, 1))
    aba2 = act_on_one_adjoint(poly_deg(P_aba, 2))
    # (A*+B*)^2 1 = 0; check aba2 directly
    oabao3 = act_on_one_adjoint(poly_deg(P_oabao, 3))
    aba3 = act_on_one_adjoint(poly_deg(P_aba, 3))
    check(len(aba1) == 0 and len(aba2) == 0 and oabao3 == aba3,
          "A1.2 OABAO^* 1 has zero O-dependence through degree 3",
          f"aba1={len(aba1)}, aba2={len(aba2)}, oabao3_eq_aba3={oabao3 == aba3}")

    # Talay-Tubaro cancellation in exact Fraction module over Q<L, S>
    # Elements: dict[(op_tuple, base_sym)] -> Fraction, where op_tuple is tuple of 'L','S'
    # Rewrite rules: L u0 -> psi, L u2 -> (1/12) L^2 psi - S u0 + c, L c -> 0.
    def reduce_mod(expr):
        cur = dict(expr)
        changed = True
        while changed:
            changed = False
            nxt = {}
            for (ops, sym), coeff in cur.items():
                if coeff == 0:
                    continue
                if ops and ops[-1] == "L" and sym == "u0":
                    items = [((ops[:-1], "psi"), coeff)]
                    changed = True
                elif ops and ops[-1] == "L" and sym == "u2":
                    pre = ops[:-1]
                    items = [
                        ((pre + ("L", "L"), "psi"), coeff * Fraction(1, 12)),
                        ((pre + ("S",), "u0"), -coeff),
                        ((pre, "c"), coeff),
                    ]
                    changed = True
                elif ops and ops[-1] == "L" and sym == "c":
                    items = []
                    changed = True
                else:
                    items = [((ops, sym), coeff)]
                for k, v in items:
                    nv = nxt.get(k, Fraction(0)) + v
                    if nv == 0:
                        nxt.pop(k, None)
                    else:
                        nxt[k] = nv
            cur = nxt
        return cur

    # (P_h - I) = sum_{j=1}^4 h^j Q_j + O(h^5)
    Q = {
        1: [(("L",), Fraction(1))],
        2: [(("L", "L"), Fraction(1, 2))],
        3: [(("L", "L", "L"), Fraction(1, 6)), (("S",), Fraction(1))],
        4: [(("L", "L", "L", "L"), Fraction(1, 24)),
            (("L", "S"), Fraction(1, 2)),
            (("S", "L"), Fraction(1, 2))],
    }
    # Phi_h = u0 - (h/2) psi + h^2 u2
    Phi = {
        0: [("u0", Fraction(1))],
        1: [("psi", Fraction(-1, 2))],
        2: [("u2", Fraction(1))],
    }
    coeffs_h = {}
    for deg in range(1, 5):
        acc = {}
        for j, qlist in Q.items():
            i = deg - j
            if i in Phi:
                for ops, cq in qlist:
                    for sym, cp in Phi[i]:
                        k = (ops, sym)
                        acc[k] = acc.get(k, Fraction(0)) + cq * cp
        coeffs_h[deg] = reduce_mod(acc)
    ok_tt = (
        coeffs_h[1] == {((), "psi"): Fraction(1)}
        and coeffs_h[2] == {}
        and coeffs_h[3] == {((), "c"): Fraction(1)}
        and coeffs_h[4] == {}
    )
    check(ok_tt, "A1.3 Talay-Tubaro (P_h - I)(u0 - h/2 psi + h^2 u2) = h psi + h^3 c + O(h^5)",
          f"h1={coeffs_h[1]}, h2={coeffs_h[2]}, h3={coeffs_h[3]}, h4={coeffs_h[4]}")


# ---------------------------------------------------------------------------
# Section A2: Symbolic BCH, g_Gamma, shifted Wick-3 F, OABAO, quadratic U
# ---------------------------------------------------------------------------

def run_a2_dim(d, check_direct=False):
    beta = sp.Symbol("beta", positive=True)
    q = sp.symbols(f"q0:{d}", real=True)
    p = sp.symbols(f"p0:{d}", real=True)
    U = sp.Function("U")(*q)
    G = [[None] * d for _ in range(d)]
    G_funcs = set()
    for i in range(d):
        for j in range(i, d):
            fn = sp.Function(f"G{i}{j}")
            G_funcs.add(fn)
            G[i][j] = fn(*q)
            G[j][i] = fn(*q)

    dU = [sp.diff(U, q[i]) for i in range(d)]
    H = [[sp.diff(U, q[i], q[j]) for j in range(d)] for i in range(d)]
    g_fn = beta * sum(p[i] * dU[i] for i in range(d))

    def op_A(f):
        return sp.expand(sum(p[i] * sp.diff(f, q[i]) for i in range(d)))

    def op_B(f):
        return sp.expand(-sum(dU[i] * sp.diff(f, p[i]) for i in range(d)))

    def op_As(f):
        return sp.expand(-op_A(f) + g_fn * f)

    def op_Bs(f):
        return sp.expand(-op_B(f) - g_fn * f)

    def op_O(f):
        s = sp.Integer(0)
        for i in range(d):
            dfi = sp.diff(f, p[i])
            for j in range(d):
                s += -G[i][j] * p[j] * dfi + (G[i][j] / beta) * sp.diff(dfi, p[j])
        return sp.expand(s)

    def op_NI(f):
        return sp.expand(sum(p[i] * sp.diff(f, p[i]) - sp.diff(f, p[i], 2) / beta for i in range(d)))

    def comm(X, Y):
        return lambda f: sp.expand(X(Y(f)) - Y(X(f)))

    def has_dG(expr):
        for atom in expr.atoms(sp.Derivative):
            if atom.expr.func in G_funcs:
                return True
        return False

    one = sp.Integer(1)
    c_AAB = comm(op_As, comm(op_As, op_Bs))(one)
    c_BBA = comm(op_Bs, comm(op_Bs, op_As))(one)
    c_OO_AB = comm(op_O, comm(op_O, lambda f: sp.expand(op_As(f) + op_Bs(f))))(one)
    c_AOB = comm(op_As, comm(op_O, op_Bs))(one)
    c_OAB = comm(op_O, comm(op_As, op_Bs))(one)
    c_AAO = comm(op_As, comm(op_As, op_O))(one)
    c_BBO = comm(op_Bs, comm(op_Bs, op_O))(one)

    # Check exact cancellation of grad_q Gamma between c_AOB and -(1/2) c_AAO
    dG_term = sp.expand(
        beta * sum(p[i] * p[k] * sp.diff(G[i][j], q[k]) * dU[j]
                   for i in range(d) for j in range(d) for k in range(d))
    )
    # Extract dG-containing part of c_AOB and c_AAO
    def dG_part(expr):
        return sp.expand(sum(t for t in sp.Add.make_args(sp.expand(expr)) if has_dG(t)))

    c_AOB_dG = dG_part(c_AOB)
    c_AAO_dG = dG_part(c_AAO)
    combo = sp.expand(c_AOB - sp.Rational(1, 2) * c_AAO)
    check(
        c_OO_AB == 0 and c_BBO == 0
        and has_dG(c_AOB) and has_dG(c_AAO)
        and sp.expand(c_AOB_dG + dG_term) == 0
        and sp.expand(c_AAO_dG + 2 * dG_term) == 0
        and not has_dG(combo) and not has_dG(c_OAB),
        f"A2.{d}a 7-commutator grad(Gamma) cancellation (d={d})",
        "c_OO_AB=0, c_BBO=0, c_AOB_dG=-beta p^T((p.grad)G)gradU, c_AAO_dG=-2*same, sum=0",
    )

    S2s_1 = sp.expand(
        sp.Rational(1, 12) * c_AAB
        - sp.Rational(1, 24) * c_BBA
        + sp.Rational(1, 12) * c_OO_AB
        + sp.Rational(1, 12) * c_AOB
        + sp.Rational(1, 12) * c_OAB
        - sp.Rational(1, 24) * c_AAO
        - sp.Rational(1, 24) * c_BBO
    )
    g_Gamma = sp.expand(-S2s_1)

    pGHp = sum(p[i] * G[i][k] * H[k][j] * p[j] for i in range(d) for j in range(d) for k in range(d))
    trGH = sum(G[i][j] * H[j][i] for i in range(d) for j in range(d))
    pHdU = sum(p[i] * H[i][j] * dU[j] for i in range(d) for j in range(d))
    U3ppp = sum(sp.diff(U, q[i], q[j], q[k]) * p[i] * p[j] * p[k]
                for i in range(d) for j in range(d) for k in range(d))
    lapU = sum(H[i][i] for i in range(d))
    p_grad_lapU = sum(p[i] * sp.diff(lapU, q[i]) for i in range(d))

    g_exp = sp.expand(
        sp.Rational(1, 4) * (beta * pGHp - trGH)
        - sp.Rational(1, 4) * beta * pHdU
        + sp.Rational(1, 12) * beta * U3ppp
    )
    check(sp.expand(g_Gamma - g_exp) == 0, f"A2.{d}b Exact g_Gamma = -S_2^* 1 (d={d}, general beta)")

    # Shifted Wick-3 form: f_2 = v_2 + fhat, L_alpha fhat = -g_Gamma + L_Gamma^* v_2 = F
    pHp = sum(p[i] * H[i][j] * p[j] for i in range(d) for j in range(d))
    v2 = sp.expand(sp.Rational(1, 8) * (lapU - beta * pHp))
    Ls_v2 = sp.expand(-op_A(v2) - op_B(v2) + op_O(v2))
    F_comp = sp.expand(-g_Gamma + Ls_v2)
    F_exp = sp.expand(sp.Rational(1, 24) * beta * U3ppp - sp.Rational(1, 8) * p_grad_lapU)
    check(sp.expand(F_comp - F_exp) == 0 and sp.expand(op_NI(F_exp) - 3 * F_exp) == 0,
          f"A2.{d}c Shifted source F in W_3 (N_I F = 3 F, independent of Gamma) (d={d})")

    # Check exact OABAO relation (arXiv:1308.5814v3 eq. (2.27)) even for general Gamma(q)!
    ABg = sp.expand(op_A(g_fn) + op_B(g_fn))
    rhs_oabao = sp.expand(-sp.Rational(1, 12) * (op_A(op_B(g_fn) + sp.Rational(1, 2) * op_A(g_fn))
                                                 + op_B(op_B(g_fn) + sp.Rational(1, 2) * op_A(g_fn))))
    Ls_shift = sp.expand(-op_A(-sp.Rational(1, 8) * ABg) - op_B(-sp.Rational(1, 8) * ABg)
                         + op_O(-sp.Rational(1, 8) * ABg))
    check(sp.expand(rhs_oabao + Ls_shift - g_exp) == 0,
          f"A2.{d}d OABAO shift f_2^BAOAB = f_2^OABAO - (1/8)(A+B)g (d={d})")

    if check_direct:
        # Direct truncated Taylor application of P_h^* 1 to O(h^3)
        def apply_exp_clean(op, coef, series):
            out = list(series)
            for m0 in range(4):
                if series[m0] == 0:
                    continue
                t = series[m0]
                for k in range(1, 4 - m0):
                    t = sp.expand(op(t) * coef / k)
                    out[m0 + k] = sp.expand(out[m0 + k] + t)
            return out

        s = [one, sp.Integer(0), sp.Integer(0), sp.Integer(0)]
        for op, cf in [(op_Bs, sp.Rational(1, 2)), (op_As, sp.Rational(1, 2)),
                       (op_O, sp.Integer(1)), (op_As, sp.Rational(1, 2)),
                       (op_Bs, sp.Rational(1, 2))]:
            s = apply_exp_clean(op, cf, s)
        check(s[0] == 1 and s[1] == 0 and s[2] == 0 and sp.expand(-s[3] - g_exp) == 0,
              "A2.2e Direct P_h^* 1 Taylor series to O(h^3) matches g_Gamma (d=2)")

        # Check S_2(p_0) genuinely contains grad(Gamma) and grad^2(Gamma)
        S2_p0 = sp.expand(
            sp.Rational(1, 12) * comm(op_A, comm(op_A, op_B))(p[0])
            - sp.Rational(1, 24) * comm(op_B, comm(op_B, op_A))(p[0])
            + sp.Rational(1, 12) * comm(op_O, comm(op_O, lambda f: sp.expand(op_A(f) + op_B(f))))(p[0])
            + sp.Rational(1, 12) * comm(op_A, comm(op_O, op_B))(p[0])
            + sp.Rational(1, 12) * comm(op_O, comm(op_A, op_B))(p[0])
            - sp.Rational(1, 24) * comm(op_A, comm(op_A, op_O))(p[0])
            - sp.Rational(1, 24) * comm(op_B, comm(op_B, op_O))(p[0])
        )
        has_d2G = any(
            a.expr.func in G_funcs and a.derivative_count >= 2
            for a in S2_p0.atoms(sp.Derivative)
        )
        check(has_dG(S2_p0) and has_d2G,
              "A2.2f Operator S_2 itself contains grad(Gamma) and grad^2(Gamma) on f=p_0")


def run_a2():
    print("=== SECTION A2: Symbolic BCH, corrector source, and quadratic invariance ===")
    run_a2_dim(2, check_direct=True)
    run_a2_dim(3, check_direct=False)

    # Quadratic U(q) = 1/2 q^T H q exact invariance of N(0, beta^{-1} H^{-1}) x N(0, beta^{-1}(I - h^2/4 H))
    h, beta, h11, h12, h22 = sp.symbols("h beta h11 h12 h22", real=True)
    H = sp.Matrix([[h11, h12], [h12, h22]])
    I2 = sp.eye(2)
    Z2 = sp.zeros(2, 2)
    # Half-step B_{h/2} then A_{h/2}: p' = p - (h/2) H q, q_mid = q + (h/2) p'
    MB = sp.Matrix.vstack(sp.Matrix.hstack(I2, Z2), sp.Matrix.hstack(-h / 2 * H, I2))
    MA = sp.Matrix.vstack(sp.Matrix.hstack(I2, h / 2 * I2), sp.Matrix.hstack(Z2, I2))
    M = MA * MB
    # Covariance times beta:
    C0 = sp.Matrix.vstack(sp.Matrix.hstack(H.inv(), Z2),
                          sp.Matrix.hstack(Z2, I2 - h**2 / 4 * H))
    Cmid = sp.simplify(M * C0 * M.T)
    # Also check inverse map A_{h/2} B_{h/2} = MB * MA sends Cmid back to C0
    M2 = MB * MA
    Cend = sp.simplify(M2 * Cmid * M2.T)
    check(
        Cmid[:2, 2:] == Z2 and Cmid[2:, 2:] == I2 and sp.simplify(Cend - C0) == sp.zeros(4, 4),
        "A2.q Quadratic U exact finite-h PAL-BAOAB invariance (2x2 symmetric H)",
        "Cov(q_mid, p_mid)=0, Cov(p_mid)=beta^{-1} I, C_end=C_0",
    )


# ---------------------------------------------------------------------------
# Section A3: Coordinate-free T_Q, s_P, polar moving frame, 2D leaf formulas
# ---------------------------------------------------------------------------

def run_a3():
    print("=== SECTION A3: Symbolic T_Q, curvature-stress s_P, polar & leaf identities ===")
    beta = sp.Symbol("beta", positive=True)

    # A3.1: T_Q identity in d=2, r=1 and d=3, r=1 (rank-2 Q), general beta
    for d in (2, 3):
        q = sp.symbols(f"q0:{d}", real=True)
        if d == 2:
            th = sp.Function("th")(*q)
            u = sp.Matrix([sp.cos(th), sp.sin(th)])
            v_list = [sp.Matrix([-sp.sin(th), sp.cos(th)])]
        else:
            th = sp.Function("th")(*q)
            ph = sp.Function("ph")(*q)
            u = sp.Matrix([sp.cos(th) * sp.cos(ph), sp.cos(th) * sp.sin(ph), sp.sin(th)])
            v_list = [
                sp.Matrix([-sp.sin(th) * sp.cos(ph), -sp.sin(th) * sp.sin(ph), sp.cos(th)]),
                sp.Matrix([-sp.sin(ph), sp.cos(ph), sp.Integer(0)]),
            ]
        # Exact polynomial reduction modulo sin^2 + cos^2 - 1 (fast and canonical)
        ct_s, st_s, cp_s, sp_s = sp.symbols("_ct _st _cp _sp")
        trig_subs = {sp.cos(th): ct_s, sp.sin(th): st_s}
        trig_pairs = [(st_s, ct_s)]
        if d == 3:
            trig_subs.update({sp.cos(ph): cp_s, sp.sin(ph): sp_s})
            trig_pairs.append((sp_s, cp_s))

        def trig_red(expr):
            e = sp.expand(expr.subs(trig_subs))
            for s_v, c_v in trig_pairs:
                if e.has(s_v):
                    pl_s = sp.Poly(e, s_v)
                    acc_s = sp.Integer(0)
                    for (kk,), cf_s in pl_s.terms():
                        acc_s += cf_s * (1 - c_v**2)**(kk // 2) * (s_v if kk % 2 else 1)
                    e = sp.expand(acc_s)
            return e

        P = u * u.T
        Q = sp.eye(d) - P
        divP = sp.Matrix([sum(sp.diff(P[i, k], q[i]) for i in range(d)) for k in range(d)])
        lhs = sp.Matrix([
            sum(P[i, j] * sp.diff(Q[k, j], q[i]) for i in range(d) for j in range(d))
            for k in range(d)
        ])
        rhs = -(Q * divP)
        diff_vec = (lhs - rhs).applyfunc(trig_red)
        qdq_zero = True
        for i in range(d):
            dQi = Q.applyfunc(lambda e: sp.diff(e, q[i]))
            if (Q * dQi * Q).applyfunc(trig_red) != sp.zeros(d, d):
                qdq_zero = False
        qdp_ok = True
        for i in range(d):
            dPi = P.applyfunc(lambda e: sp.diff(e, q[i]))
            if (Q * dPi - Q * dPi * P).applyfunc(trig_red) != sp.zeros(d, d):
                qdp_ok = False
        # Direct check of Pi_P T (b(q) . Q(q) p) where p = xi u + sum_a eta_a v_a
        b = [sp.Function(f"b{i}")(*q) for i in range(d)]
        U = sp.Function("U")(*q)
        p_sym = sp.symbols(f"p0:{d}", real=True)
        f_kp = sum(b[k] * Q[k, j] * p_sym[j] for k in range(d) for j in range(d))
        Tf = sum(p_sym[i] * sp.diff(f_kp, q[i]) - sp.diff(U, q[i]) * sp.diff(f_kp, p_sym[i]) for i in range(d))
        xi = sp.Symbol("xi", real=True)
        etas = sp.symbols(f"eta0:{d-1}", real=True)
        p_perp = sum((etas[a] * v_list[a] for a in range(d - 1)), sp.zeros(d, 1))
        p_sub = {p_sym[i]: xi * u[i] + p_perp[i] for i in range(d)}
        Tf_sub = sp.expand(Tf.subs(p_sub))
        poly_xi = sp.Poly(Tf_sub, xi)
        PiP_Tf = poly_xi.nth(0) + poly_xi.nth(2) / beta
        p_perp_sub = {p_sym[i]: p_perp[i] for i in range(d)}
        drift = -Q * sp.Matrix([sp.diff(U, q[i]) for i in range(d)]) - (Q * divP) / beta
        form_Tf = sum(p_perp[i] * sp.diff(f_kp, q[i]).subs(p_perp_sub)
                      + drift[i] * sp.diff(f_kp, p_sym[i]).subs(p_perp_sub) for i in range(d))
        ok_tf = trig_red(PiP_Tf - form_Tf) == 0
        check(diff_vec == sp.zeros(d, 1) and qdq_zero and qdp_ok and ok_tf,
              f"A3.1 Coordinate-free T_Q and P_ij d_i Q_kj = -(Q div P)_k (d={d}, r=1, general beta)")

    # A3.2: Polar moving-frame -T Phi(R, phi, p_u, p_v) in R^2 (x, y)
    x, y, px, py = sp.symbols("x y px py", real=True)
    R = sp.Symbol("R", positive=True)
    phi, pu, pv = sp.symbols("phi pu pv", real=True)
    psi_f = sp.Function("psi")
    U_f = sp.Function("Up")
    Phi_f = sp.Function("Phi")
    R_xy = sp.sqrt(x**2 + y**2)
    phi_xy = sp.atan2(y, x)
    # u = cos(psi) e_R - sin(psi) e_phi = (cos(phi-psi), sin(phi-psi))
    # v = sin(psi) e_R + cos(psi) e_phi = (-sin(phi-psi), cos(phi-psi))
    ang = phi_xy - psi_f(R_xy)
    pu_xy = px * sp.cos(ang) + py * sp.sin(ang)
    pv_xy = -px * sp.sin(ang) + py * sp.cos(ang)
    Phi_xy = Phi_f(R_xy, phi_xy, pu_xy, pv_xy)
    U_xy = U_f(R_xy, phi_xy)
    T_Phi_xy = (px * sp.diff(Phi_xy, x) + py * sp.diff(Phi_xy, y)
                - sp.diff(U_xy, x) * sp.diff(Phi_xy, px) - sp.diff(U_xy, y) * sp.diff(Phi_xy, py))
    # Substitute polar coordinates and moving-frame momenta
    ps = psi_f(R)
    pR = pu * sp.cos(ps) + pv * sp.sin(ps)
    pphi = -pu * sp.sin(ps) + pv * sp.cos(ps)
    # Replace derivatives cleanly by introducing symbols for partials of Phi and U
    dPhi_R, dPhi_phi, dPhi_pu, dPhi_pv = sp.symbols("dPhi_R dPhi_phi dPhi_pu dPhi_pv")
    dU_R, dU_phi, psip = sp.symbols("dU_R dU_phi psip")
    # Build via chain rule directly from (R_xy, phi_xy, pu_xy, pv_xy)
    def T_coord(expr):
        return (px * sp.diff(expr, x) + py * sp.diff(expr, y)
                - (dU_R * sp.diff(R_xy, x) + dU_phi * sp.diff(phi_xy, x)) * sp.diff(expr, px)
                - (dU_R * sp.diff(R_xy, y) + dU_phi * sp.diff(phi_xy, y)) * sp.diff(expr, py))

    subs_pol = {
        x: R * sp.cos(phi),
        y: R * sp.sin(phi),
        px: pR * sp.cos(phi) - pphi * sp.sin(phi),
        py: pR * sp.sin(phi) + pphi * sp.cos(phi),
    }
    def to_pol(expr):
        e = expr.subs({R_xy: R, phi_xy: phi}).doit()
        e = e.subs(sp.diff(psi_f(R), R), psip)
        e = e.subs(subs_pol)
        e = e.subs(R**2 * sp.cos(phi)**2 + R**2 * sp.sin(phi)**2, R**2)
        return sp.trigsimp(sp.expand(e))

    TR = to_pol(T_coord(R_xy))
    Tphi = to_pol(T_coord(phi_xy))
    Tpu = to_pol(T_coord(pu_xy))
    Tpv = to_pol(T_coord(pv_xy))
    omega_rot = pphi / R - psip * pR
    dU_u = sp.cos(ps) * dU_R - sp.sin(ps) * dU_phi / R
    dU_v = sp.sin(ps) * dU_R + sp.cos(ps) * dU_phi / R
    ok_pol = (
        sp.trigsimp(TR - pR) == 0
        and sp.trigsimp(Tphi - pphi / R) == 0
        and sp.trigsimp(Tpu - (omega_rot * pv - dU_u)) == 0
        and sp.trigsimp(Tpv - (-omega_rot * pu - dU_v)) == 0
    )
    check(ok_pol, "A3.2 Polar moving-frame T(R), T(phi), T(p_u), T(p_v) exact identity",
          "omega_rot = p_phi/R - psi'(R) p_R")

    # A3.3: Verify 4-term dual test function Pi_0(L_alpha^* Phi_alpha) = phi(R) + Pi_0 E_alpha
    # Specifically check the exact identity for Pi_0(-T(a(R) p_u)) and Pi_0(-T(b(R) zeta(R, phi, p_v)))
    # for U(R, phi) = R^2/2 + W(R, phi), mu_R(R) = R exp(-beta R^2/2) Z_W(R).
    a_f = sp.Function("a")(R)
    b_f = sp.Function("b")(R)
    W_f = sp.Function("W")(R, phi)
    dUR_val = R + sp.diff(W_f, R)
    dUphi_val = sp.diff(W_f, phi)
    def negT_on(f):
        return -(pR * sp.diff(f, R) + (pphi / R) * sp.diff(f, phi)
                 + (omega_rot * pv - (sp.cos(ps) * dUR_val - sp.sin(ps) * dUphi_val / R)) * sp.diff(f, pu)
                 + (-omega_rot * pu - (sp.sin(ps) * dUR_val + sp.cos(ps) * dUphi_val / R)) * sp.diff(f, pv))

    def avg_kappa_poly(expr):
        # Average polynomial in (pu, pv) over iid N(0, 1/beta)
        e = sp.expand(expr)
        pl = sp.Poly(e, pu, pv)
        out = sp.Integer(0)
        for (i, j), c in pl.terms():
            if i % 2 == 0 and j % 2 == 0:
                mi = math.prod(range(1, i, 2)) if i > 0 else 1
                mj = math.prod(range(1, j, 2)) if j > 0 else 1
                out += c * mi * mj / beta**((i + j) // 2)
        return sp.expand(out)

    # Note: psip in omega_rot must equal diff(psi(R), R)
    nT_apu = negT_on(a_f * pu).subs(psip, sp.diff(ps, R))
    pi0_apu = sp.trigsimp(avg_kappa_poly(nT_apu))
    # Expected: -(1/beta) * (1/(R e^{-beta R^2/2})) d_R(R e^{-beta R^2/2} a cos psi)
    #           + a cos psi d_R W - (a sin psi / R) d_phi W
    exp_apu = (-(sp.diff(a_f * sp.cos(ps), R) + (1 / R - beta * R) * a_f * sp.cos(ps)) / beta
               + a_f * sp.cos(ps) * sp.diff(W_f, R) - a_f * sp.sin(ps) * sp.diff(W_f, phi) / R)
    check(sp.trigsimp(sp.expand(pi0_apu - exp_apu)) == 0,
          "A3.3a Exact Pi_0(-T(a(R) p_u)) in polar moving frame (general beta)")

    # Also check Pi_0(-T(b(R) z1(R, phi) p_v)) (since only k=1 Hermite component of zeta contributes to Pi_0!)
    z1 = sp.Function("z1")(R, phi)
    nT_bz1 = negT_on(b_f * z1 * pv).subs(psip, sp.diff(ps, R))
    pi0_bz1 = sp.trigsimp(avg_kappa_poly(nT_bz1))
    # Expected: -(1/beta) [ d_R(b sin psi z1) + (1/R - beta R - beta d_R W) b sin psi z1 ]
    #           + b cos psi * (-(1/(beta R)) d_phi z1 + (d_phi W / R) z1)
    # Wait: for W independent of R, (1/beta) z1 = J_zeta(R) = sigma(R) * (Z_W/(2pi)) e^{beta W}
    # Check general z1(R, phi):
    exp_bz1 = (-(sp.diff(b_f * sp.sin(ps) * z1, R)
                 + (1 / R - beta * R - beta * sp.diff(W_f, R)) * b_f * sp.sin(ps) * z1) / beta
               + b_f * sp.cos(ps) * (-sp.diff(z1, phi) / (beta * R) + sp.diff(W_f, phi) * z1 / R))
    check(sp.trigsimp(sp.expand(pi0_bz1 - exp_bz1)) == 0,
          "A3.3b Exact Pi_0(-T(b(R) z1(R,phi) p_v)) in polar moving frame (general beta)")

    # Check (1/beta) z1 = sigma(R) * (Z_W(R)/(2pi)) e^{beta W(R, phi)} identity when d_R W = 0:
    # Let mu_R = R e^{-beta R^2/2} Z_W(R). Then
    # -(1/beta)[d_R(b sin psi z1) + (1/R - beta R) b sin psi z1]
    #   = - (1/mu_R) d_R(mu_R b sin psi sigma) * (Z_W/(2pi)) e^{beta W}  (when d_R W = 0, d_R Z_W = 0)!
    # Even when d_R W != 0, writing z1 = beta * sigma(R) * (Z_W(R)/(2pi)) * e^{beta W(R, phi)}:
    sig = sp.Function("sig")(R)
    ZW = sp.Function("ZW")(R)
    z1_sub = beta * sig * ZW / (2 * sp.pi) * sp.exp(beta * W_f)
    lhs_r = -(sp.diff(b_f * sp.sin(ps) * z1_sub, R)
              + (1 / R - beta * R - beta * sp.diff(W_f, R)) * b_f * sp.sin(ps) * z1_sub) / beta
    muR = R * sp.exp(-beta * R**2 / 2) * ZW
    rhs_r = -(sp.diff(muR * b_f * sp.sin(ps) * sig, R) / muR) * (ZW / (2 * sp.pi)) * sp.exp(beta * W_f)
    check(sp.simplify(lhs_r - rhs_r) == 0,
          "A3.3c Exact radial flux cancellation even when d_R W != 0")

    # A3.4: 2D leaf-coordinate identities for x = X(x0, y), d_y X = -tan(th(X)), d_{x0} X = J, d_{x0} ln J = K
    x0, yy = sp.symbols("x0 y", real=True)
    th_s, thp_s, J_s, K_s, Ux_s, Uy_s = sp.symbols("th thp J K Ux Uy", real=True)
    # Using functions of (x0, y):
    Xf = sp.Function("X")(x0, yy)
    Jf = sp.Function("J")(x0, yy)
    thf = sp.Function("theta")
    # d_x = (1/J) d_{x0}, d_y|_x = d_y|_{x0} + (tan(th)/J) d_{x0}
    def dx_op(e):
        return sp.diff(e, x0) / Jf
    def dy_op(e):
        return sp.diff(e, yy) + sp.tan(thf(Xf)) * sp.diff(e, x0) / Jf
    g_expr = sp.diff(thf(Xf), Xf) / sp.cos(thf(Xf))**2
    leaf_subs = {
        sp.diff(Xf, yy): -sp.tan(thf(Xf)),
        sp.diff(Xf, x0): Jf,
        sp.diff(Jf, yy): -g_expr * Jf,
        sp.diff(Jf, x0): K_s * Jf,
    }
    gx0_x = dx_op(x0)
    gx0_y = dy_op(x0)
    lap_x0 = (dx_op(gx0_x) + dy_op(gx0_y)).subs(leaf_subs)
    lap_exp = -K_s / (Jf * sp.cos(thf(Xf)))**2 + g_expr * sp.tan(thf(Xf)) / Jf
    # Also verify d_{x0}( e^{-beta U} / (J cos^2 th) ) - d_y( ... ) = (lap_x0 - beta grad U . grad x0) e^{-beta U} J
    Uf = sp.Function("U2")(Xf, yy)
    integrand_A = sp.exp(-beta * Uf) / (Jf * sp.cos(thf(Xf))**2)
    dA_dx0 = sp.diff(integrand_A, x0).subs(leaf_subs)
    # By divergence theorem: d_y|_{x0}( e^{-beta U} tan(th) ) accounts for the difference!
    bdy_y = sp.diff(sp.exp(-beta * Uf) * sp.tan(thf(Xf)), yy).subs(leaf_subs)
    Ux_f = dx_op(Uf).subs(leaf_subs)
    Uy_f = dy_op(Uf).subs(leaf_subs)
    beta_Lx0 = lap_exp - beta * (Ux_f + Uy_f * sp.tan(thf(Xf))) / Jf
    diff_Ap = sp.simplify(sp.trigsimp(
        (dA_dx0 + bdy_y - beta_Lx0 * sp.exp(-beta * Uf) * Jf) * sp.exp(beta * Uf)
    ))
    check(sp.simplify(sp.trigsimp(lap_x0 - lap_exp)) == 0 and diff_Ap == 0,
          "A3.4 2D leaf-coordinate Delta x_0 and A'(x_0) = int (beta L_ovd x_0) e^{-beta U} J dy",
          "exact total y-derivative is d_y(e^{-beta U} tan(theta(X)))")


# ---------------------------------------------------------------------------
# Section A4: Counterexample symbolic checks & F_m exponent inequalities
# ---------------------------------------------------------------------------

def run_a4():
    print("=== SECTION A4: Counterexample ratchet, scaling integral, and F_m exponents ===")
    x, y = sp.symbols("x y", real=True)
    R = sp.Symbol("R", positive=True)
    phi = sp.Symbol("phi", real=True)
    W0 = sp.cos(phi) + sp.sin(2 * phi)
    # Polar nabla^3 U[e_phi, e_phi, e_phi] for U = 1/2 (x^2 + y^2) + W(atan2(y, x))
    Wf = sp.Function("W")
    ph_xy = sp.atan2(y, x)
    U_xy = sp.Rational(1, 2) * (x**2 + y**2) + Wf(ph_xy)
    coords = (x, y)
    ep = (-sp.sin(phi), sp.cos(phi))
    u3 = sp.Integer(0)
    for i in range(2):
        for j in range(2):
            for k in range(2):
                u3 += sp.diff(U_xy, coords[i], coords[j], coords[k]) * ep[i] * ep[j] * ep[k]
    w1, w2, w3 = sp.symbols("w1 w2 w3")
    u3_s = u3.subs(ph_xy, phi).doit().subs({
        sp.diff(Wf(phi), phi, 3): w3,
        sp.diff(Wf(phi), phi, 2): w2,
        sp.diff(Wf(phi), phi, 1): w1,
    }).subs({x: R * sp.cos(phi), y: R * sp.sin(phi)})
    u3_s = sp.simplify(sp.trigsimp(u3_s))
    check(sp.simplify(u3_s - (w3 - 2 * w1) / R**3) == 0,
          "A4.1 Polar nabla^3 U[e_phi, e_phi, e_phi] = (W''' - 2 W') / R^3")

    W0p = sp.diff(W0, phi)
    W0ppp = sp.diff(W0, phi, 3)
    I1 = sp.integrate(W0p**2 * W0ppp, (phi, 0, 2 * sp.pi)) / (2 * sp.pi)
    I2 = sp.integrate(W0p**2 * (W0ppp - 2 * W0p), (phi, 0, 2 * sp.pi)) / (2 * sp.pi)
    check(I1 == 3 and I2 == 6,
          "A4.2 Exact ratchet Fourier integrals for W_0 = cos(phi) + sin(2 phi)",
          f"I1={I1}, I2={I2}")

    # A4.3: 1D-circle asymptotic expansion of (-T_tilde + gam N) zeta = xi (dimensionless, beta=1)
    # Here T_tilde = xi d_phi - Wt'(phi) d_xi, N = xi d_xi - d_xi^2, He_k(xi) probabilists' Hermite.
    xi, gam, c0, c2 = sp.symbols("xi gam c0 c2", real=True)
    Wt = sp.Function("Wt")(phi)
    Wtp = sp.diff(Wt, phi)
    def Tt(f):
        return sp.expand(xi * sp.diff(f, phi) - Wtp * sp.diff(f, xi))
    def Nop(f):
        return sp.expand(xi * sp.diff(f, xi) - sp.diff(f, xi, 2))
    def Pi0(f):
        pl = sp.Poly(sp.expand(f), xi)
        out = sp.Integer(0)
        for (k,), cf in pl.terms():
            if k % 2 == 0:
                mk = math.prod(range(1, k, 2)) if k > 0 else 1
                out += cf * mk
        return sp.expand(out)

    # zeta_app = z0 + gam^{-1} z1 + gam^{-2} z2 + gam^{-3} z3
    # Match (-Tt + gam N) zeta_app = xi:
    #   gam^1: N z0 = 0 => z0 = z0(phi)
    #   gam^0: N z1 = xi + Tt z0 = (1 + z0') xi => z1 = (1 + z0') xi + 0 (choose z0 so Pi0(Tt z1) = 0!)
    #     Pi0(Tt z1) = (1 + z0')' - Wt'(1 + z0') = 0 => 1 + z0' = c0 e^{Wt}, where c0 = 1 / avg(e^{Wt}).
    #   gam^{-1}: N z2 = Tt z1 = (1 + z0')' (xi^2 - 1) = c0 Wt' e^{Wt} (xi^2 - 1)
    #     => z2 = (1/2) c0 Wt' e^{Wt} (xi^2 - 1) + h2(phi), where h2 solves Pi0(Tt z3) = 0!
    #   gam^{-2}: N z3 = Tt z2:
    #     Let q2 = (1/2) c0 Wt' e^{Wt}. Tt(q2 (xi^2 - 1)) = q2' (xi^3 - 3 xi) + 2(q2' - Wt' q2) xi.
    #     So z3 = (1/3) q2' (xi^3 - 3 xi) + (2(q2' - Wt' q2) + h2') xi.
    #     Pi0(Tt z3) = 0 <=> d_phi(e^{-Wt} (2(q2' - Wt' q2) + h2')) = 0
    #     <=> h2' = c2 e^{Wt} - 2(q2' - Wt' q2) (periodic since c2 chosen so avg(h2') = 0).
    z0_f = sp.Function("z0")(phi)
    h2_f = sp.Function("h2")(phi)
    q1 = c0 * sp.exp(Wt)
    q2 = sp.Rational(1, 2) * sp.diff(q1, phi)
    z0 = z0_f
    z1 = q1 * xi
    z2 = q2 * (xi**2 - 1) + h2_f
    z3 = sp.Rational(1, 3) * sp.diff(q2, phi) * (xi**3 - 3 * xi) + c2 * sp.exp(Wt) * xi
    z_app = z0 + z1 / gam + z2 / gam**2 + z3 / gam**3
    res = sp.expand(-Tt(z_app) + gam * Nop(z_app) - xi + Tt(z3) / gam**3)
    res = res.subs({
        sp.diff(z0_f, phi): q1 - 1,
        sp.diff(h2_f, phi): c2 * sp.exp(Wt) - 2 * (sp.diff(q2, phi) - Wtp * q2),
    })
    pi0_Ttz3 = sp.simplify(Pi0(Tt(z3)))
    # Also verify <z3, (xi^3 - 3 xi) * (Wt''' - 2 Wt')>_{e^{-Wt} dphi dkappa}
    # Since E[(xi^3 - 3 xi)^2] = 6, coefficient of (xi^3 - 3 xi) in z3 is (1/6) c0 (Wt'' + (Wt')^2) e^{Wt}.
    # Multiplying by e^{-Wt} cancels e^{Wt}! And int Wt'' (Wt''' - 2 Wt') dphi = 0 (total derivative!).
    z3_he3 = sp.simplify(sp.Rational(1, 3) * sp.diff(q2, phi) * sp.exp(-Wt))
    z3_he3_exp = sp.Rational(1, 6) * c0 * (sp.diff(Wt, phi, 2) + Wtp**2)
    check(sp.simplify(res) == 0 and pi0_Ttz3 == 0 and sp.simplify(z3_he3 - z3_he3_exp) == 0,
          "A4.3 1D-circle zeta asymptotic expansion to gamma_tilde^{-3}",
          "(-Tt + gam N) z_app - xi = -gam^{-3} Tt z3, Pi_0(Tt z3) = 0, exact He_3 coeff")

    # A4.4: Exact scaling integral int_{-inf}^{inf} y^{2k} / (1 + y^{4k}) dy = pi / (2k cos(pi/(4k)))
    yy = sp.Symbol("y", real=True)
    ok_int = True
    for k in range(1, 7):
        val = sp.integrate(yy**(2 * k) / (1 + yy**(4 * k)), (yy, -sp.oo, sp.oo))
        exp_val = sp.pi / (2 * k * sp.cos(sp.pi / (4 * k)))
        if sp.simplify(val - exp_val) != 0:
            ok_int = False
    # Check k >= 2 exponent gap: 3/(8k) < 1/2 - 1/(4k)  <=> 5 < 4k
    ok_gap = all(Fraction(3, 8 * k) < Fraction(1, 2) - Fraction(1, 4 * k) for k in range(2, 20))
    check(ok_int and ok_gap,
          "A4.4 Exact scaling integral for k=1..6 and exponent gap 3/(8k) < 1/2 - 1/(4k) for k>=2")

    # A4.5: Weighted smoothing functional F_m(t) exponent inequalities (Lemma 3.1, m <= 12).
    #   A_{j,k} = eps_0^{8j+4k}, B_j = eps_0^{8j-1}, tau^{3j+k} (diag) and tau^{3j-1} (cross),
    #   total-order weight omega_n(z) = <z>^{-2(s+n)} with n = j + k (and n = j for B_j).
    #   Note: omega_n <z> <= sqrt(omega_{n1} omega_{n2}) iff 2n >= n1 + n2 + 1.
    def ea(j, k):
        return 8 * j + 4 * k
    def eb(j):
        return 8 * j - 1
    def tw(j, k):
        return 3 * j + k
    def tb(j):
        return 3 * j - 1
    def w_ord(j, k):
        # exponent of <z>^{-2} (smaller = LARGER weight, so need 2*w_term >= w_diss1 + w_diss2 + 2*extra_z)
        return j + k

    ok_fm = True
    m_max = 12
    for j in range(m_max + 1):
        for k in range(m_max + 1 - j):
            # Time derivative of tau^{tw(j,k)}
            if k >= 1:
                ok_fm &= ea(j, k) > ea(j, k - 1)
                ok_fm &= tw(j, k) - 1 >= tw(j, k - 1)
                ok_fm &= w_ord(j, k) >= w_ord(j, k - 1)
            elif j >= 1:
                ok_fm &= ea(j, 0) > eb(j)
                ok_fm &= tw(j, 0) - 1 >= tb(j)
                ok_fm &= w_ord(j, 0) >= j
            # [d_p^k d_q^j, p.grad_q] -> d_p^{k-1} d_q^{j+1} (for k >= 1)
            if k == 1:
                ok_fm &= 2 * ea(j, 1) > ea(j, 0) + eb(j + 1)
                ok_fm &= 2 * tw(j, 1) >= tw(j, 0) + tb(j + 1)
                ok_fm &= 2 * w_ord(j, 1) >= w_ord(j, 0) + (j + 1)
            elif k >= 2:
                ok_fm &= 2 * ea(j, k) > ea(j, k - 1) + ea(j + 1, k - 2)
                ok_fm &= 2 * tw(j, k) >= tw(j, k - 1) + tw(j + 1, k - 2)
                ok_fm &= 2 * w_ord(j, k) >= w_ord(j, k - 1) + w_ord(j + 1, k - 2)
            # [d_q^j, Gamma:d_p^2] (r >= 1) after 1 IBP in p:
            #   main: |d_p^{k+1} d_q^j| |d_p^{k+1} d_q^{j-r}| (diss of (j,k) and (j-r,k))
            #   wt:   |d_p^k d_q^j| |d_p^{k+1} d_q^{j-r}| (F_m of (j,k) and diss of (j-r,k), or diss of both)
            for r in range(1, j + 1):
                ok_fm &= 2 * ea(j, k) > ea(j, k) + ea(j - r, k)
                ok_fm &= 2 * tw(j, k) >= tw(j, k) + tw(j - r, k)
                ok_fm &= 2 * w_ord(j, k) >= w_ord(j, k) + w_ord(j - r, k)
                # [d_q^j, Gamma rho_M . d_p] with 0 p-derivs on rho_M (extra <z>^1 => +1 in 2*w check):
                #   |d_p^k d_q^j| * <z> * |d_p^{k+1} d_q^{j-r}|
                #   pair F_m(j, k) with diss(j-r, k)! (Since F_m(j, k) has weight w_ord(j, k) and tau^{tw(j,k)}!)
                #   Wait: 2*w_ord(j,k) >= w_ord(j,k) + w_ord(j-r,k) + 1 <=> r >= 1!
                #   And tau: 2*tw(j,k) >= tw(j,k) + tw(j-r,k) <=> 3r >= 0!
                #   And eps: bounded by (1/4) diss(j-r,k) + C(eps) F_m(j,k) (Gronwall allows C(eps)!)
                ok_fm &= 2 * w_ord(j, k) >= w_ord(j, k) + w_ord(j - r, k) + 1
                # Also s >= 1 p-derivs on rho_M (bounded coeff, 0 extra <z>):
                for s_p in range(1, k + 1):
                    ok_fm &= 2 * tw(j, k) >= tw(j, k) + tw(j - r, k - s_p + 1)
                    ok_fm &= 2 * w_ord(j, k) >= w_ord(j, k) + w_ord(j - r, k - s_p + 1)
            # r = 0, s_p >= 1 p-derivs on rho_M:
            for s_p in range(1, k + 1):
                ok_fm &= 2 * tw(j, k) >= tw(j, k) + tw(j, k - s_p + 1)
                ok_fm &= 2 * w_ord(j, k) >= w_ord(j, k) + w_ord(j, k - s_p + 1)
        if j >= 1:
            # Cross term B_j (weight w = j, tau = tb(j) = 3j-1)
            # Coercivity vs F_m(j-1, 1) and F_m(j, 0)
            ok_fm &= 2 * eb(j) > ea(j - 1, 1) + ea(j, 0)
            ok_fm &= 2 * tb(j) == tw(j - 1, 1) + tw(j, 0)
            ok_fm &= 2 * j == w_ord(j - 1, 1) + w_ord(j, 0)
            # Time derivative of tau^{tb(j)}: pair diss(j-1, 0) and diss(B_j)
            ok_fm &= 2 * eb(j) > ea(j - 1, 0) + eb(j)
            ok_fm &= 2 * (tb(j) - 1) >= tw(j - 1, 0) + tb(j)
            ok_fm &= 2 * j >= w_ord(j - 1, 0) + j
            # Diffusion (1): -<d_q^{j-1}(G:d_p^2 v), d_p d_q^j v> (r = 0..j-1)
            for r in range(0, j):
                ok_fm &= 2 * eb(j) > ea(j - 1 - r, 1) + ea(j, 0)
                ok_fm &= 2 * tb(j) >= tw(j - 1 - r, 1) + tw(j, 0)
                ok_fm &= 2 * j >= w_ord(j - 1 - r, 1) + w_ord(j, 0)
                # weight term: |d_p^2 d_q^{j-1-r}| |d_q^j| -> diss(j-1-r, 1) and F_m(j, 0) (or diss B_j)
                ok_fm &= 2 * tb(j) >= tw(j - 1 - r, 1) + tw(j, 0)
                ok_fm &= 2 * j >= w_ord(j - 1 - r, 1) + w_ord(j, 0)
            # Diffusion (2): -<d_p^2 d_q^{j-1} v, d_q^{j-r} d_p v> (r = 0..j)
            for r in range(0, j + 1):
                ok_fm &= 2 * eb(j) > ea(j - 1, 1) + ea(j - r, 0)
                ok_fm &= 2 * tb(j) >= tw(j - 1, 1) + tw(j - r, 0)
                ok_fm &= 2 * j >= w_ord(j - 1, 1) + w_ord(j - r, 0)
                # weight term: |d_p d_q^{j-1}| |d_p d_q^{j-r}| -> F_m(j-1, 1) and diss(j-r, 0)
                ok_fm &= 2 * tb(j) >= tw(j - 1, 1) + tw(j - r, 0)
                ok_fm &= 2 * j >= w_ord(j - 1, 1) + w_ord(j - r, 0)
            # Drift [d_q^{j-1}, G rho_M . d_p] with r >= 1, 0 p-derivs on rho_M (extra <z>^1):
            #   <z> |d_p^2 d_q^{j-1-r}| |d_q^j| -> diss(j-1-r, 1) and F_m(j, 0)
            for r in range(1, j):
                ok_fm &= 2 * tb(j) >= tw(j - 1 - r, 1) + tw(j, 0)
                ok_fm &= 2 * j >= w_ord(j - 1 - r, 1) + w_ord(j, 0) + 1
            # Drift [d_q^j, G rho_M . d_p] with r >= 1 (extra <z>^1):
            #   <z> |d_p d_q^{j-1}| |d_p d_q^{j-r}| -> F_m(j-1, 1) and diss(j-r, 0)
            for r in range(1, j + 1):
                ok_fm &= 2 * tb(j) >= tw(j - 1, 1) + tw(j - r, 0)
                ok_fm &= 2 * j >= w_ord(j - 1, 1) + w_ord(j - r, 0) + 1
            # Drift 1 p-deriv on rho_M, r = 0..j-1: |d_p d_q^{j-1-r}| |d_q^j| -> F_m(j-1-r, 1) and F_m(j, 0)
            for r in range(0, j):
                ok_fm &= 2 * tb(j) >= tw(j - 1 - r, 1) + tw(j, 0)
                ok_fm &= 2 * j >= w_ord(j - 1 - r, 1) + w_ord(j, 0)
    check(ok_fm, "A4.5 All F_m(t) eps_0, tau, and total-order weight inequalities (m <= 12)",
          "A_{j,k}=eps^{8j+4k}, B_j=eps^{8j-1}, tau^{3j+k}/tau^{3j-1}, omega_{j+k}=<z>^{-2(s+j+k)}")

    # A4.6: Alternating-bump interval disjointness and inclusion in (0, 1/8)
    ok_bump = True
    for n in range(1, 30):
        sn = Fraction(1, 2**(n + 3))
        wn = Fraction(1, 2**(n + 6))
        sn1 = Fraction(1, 2**(n + 4))
        wn1 = Fraction(1, 2**(n + 7))
        ok_bump &= (sn + wn < Fraction(1, 8)) and (sn1 + wn1 < sn - wn) and (sn1 - wn1 > 0)
    check(ok_bump, "A4.6 Alternating-bump intervals [s_n-w_n, s_n+w_n] disjoint in (0, 1/8) (n=1..29)")


# ---------------------------------------------------------------------------
# Section A5: Certified interval-arithmetic integrals (python-flint arb/acb)
#   Note: avoid `**` on zero-containing arb balls (use x * x) and avoid `!= 0`.
# ---------------------------------------------------------------------------

def run_a5():
    print("=== SECTION A5: Certified interval-arithmetic integrals (flint arb/acb) ===")
    ctx.dps = 50
    pi_a = arb.pi()
    half = arb(1) / 2
    quarter_pi = pi_a / 4
    L = 12
    La = arb(L)

    # A5.1: I = int_0^inf sin(y) sinh((pi/4) y) exp(-y^2/2 - (1/2) cos(y)) dy
    # Entire integrand; use acb.integral on [0, 12] + analytic tail on [12, inf).
    def f_I(z, _analytic):
        return z.sin() * (z * acb(quarter_pi)).sinh() * (-z * z * acb(half) - acb(half) * z.cos()).exp()

    I_main = acb.integral(f_I, acb(0), acb(L), rel_tol=2**(-120), eval_limit=100000).real
    # Tail bound for y >= 12: |sin y| <= 1, 0 <= sinh((pi/4)y) <= (1/2) exp(y) (since pi/4 < 1),
    # exp(-(1/2) cos y) <= exp(1/2), and -y^2/2 + y + 1/2 = -(y-1)^2/2 + 1.
    # For y >= 12, y - 1 >= 11, so int_12^inf exp(-(y-1)^2/2) dy <= (1/11) exp(-121/2).
    tail_I = half * arb(1).exp() * (-arb(121) / 2).exp() / 11
    I_enc = I_main + arb(0, tail_I.upper())
    ok_pi4 = quarter_pi < arb(1)

    # Independent elementary certified Riemann-sum enclosure on [0, 10] (no acb.integral)
    N = 10000
    h_r = arb(10) / N
    I_riem = arb(0)
    for k in range(N):
        lo = k * h_r
        hi = (k + 1) * h_r
        yb = lo.union(hi)
        I_riem += h_r * yb.sin() * (quarter_pi * yb).sinh() * (-half * (yb * yb) - half * yb.cos()).exp()
    tail_I10 = half * arb(1).exp() * (-arb(81) / 2).exp() / 9
    I_riem_enc = I_riem + arb(0, tail_I10.upper())

    ok_I = (
        ok_pi4
        and I_enc.is_finite()
        and I_riem_enc.is_finite()
        and (I_enc > arb("0.696314993192646"))
        and (I_enc < arb("0.696314993192647"))
        and (I_riem_enc > arb("0.69"))
        and I_enc.overlaps(I_riem_enc)
    )
    check(ok_I, "A5.1 Certified 2D benchmark non-vanishing integral I > 0",
          f"I = {I_enc.str(25, radius=True)}; Riemann_check = {I_riem_enc.str(10, radius=True)}")

    # A5.2: Certified E_mu[x^2] and E_mu[y^2] for U = (x^2+y^2)/2 + 2 e^{-x^2} + (1/2) cos y, beta=1
    def fx0(z, _a):
        zz = z * z
        return (-acb(half) * zz - 2 * (-zz).exp()).exp()

    def fx2(z, _a):
        zz = z * z
        return zz * (-acb(half) * zz - 2 * (-zz).exp()).exp()

    def fy0(z, _a):
        return (-acb(half) * (z * z) - acb(half) * z.cos()).exp()

    def fy2(z, _a):
        zz = z * z
        return zz * (-acb(half) * zz - acb(half) * z.cos()).exp()

    Zx_main = acb.integral(fx0, acb(0), acb(L), rel_tol=2**(-120), eval_limit=100000).real
    Mx_main = acb.integral(fx2, acb(0), acb(L), rel_tol=2**(-120), eval_limit=100000).real
    # For x >= 12: 0 <= fx0(x) <= e^{-x^2/2}, int_12^inf e^{-x^2/2} dx <= (1/12) e^{-72}.
    # int_12^inf x^2 e^{-x^2/2} dx = 12 e^{-72} + int_12^inf e^{-x^2/2} dx <= (12 + 1/12) e^{-72}.
    e72 = (-arb(72)).exp()
    tx0 = e72 / 12
    tx2 = (La + arb(1) / 12) * e72
    Zx = Zx_main + arb(0).union(tx0)
    Mx = Mx_main + arb(0).union(tx2)
    Ex2 = Mx / Zx

    Zy_main = acb.integral(fy0, acb(0), acb(L), rel_tol=2**(-120), eval_limit=100000).real
    My_main = acb.integral(fy2, acb(0), acb(L), rel_tol=2**(-120), eval_limit=100000).real
    ehalf = half.exp()
    Zy = Zy_main + arb(0).union(ehalf * tx0)
    My = My_main + arb(0).union(ehalf * tx2)
    Ey2 = My / Zy

    ok_E = (
        Ex2.is_finite() and Ey2.is_finite()
        and (Ex2 > arb("1.86646917927404213576"))
        and (Ex2 < arb("1.86646917927404213577"))
        and (Ey2 > arb("1.36725171438655"))
        and (Ey2 < arb("1.36725171438657"))
    )
    check(ok_E, "A5.2 Certified E_mu[x^2] and E_mu[y^2] on 2D benchmark (beta=1)",
          f"E[x^2] = {Ex2.str(28, radius=True)}; E[y^2] = {Ey2.str(20, radius=True)}")

    # A5.3: Certified confinement constant & bump-function lower bound for alternating counterexample
    # rho(t) = exp(-1/(1-t^2)) for |t| <= 1/2: 1/(1-t^2) <= 4/3, so rho(t) >= exp(-4/3) > 1/4.
    rho_lb = (-arb(4) / 3).exp()
    # Also check 4*e^{-1} + 1/4 < 2 (for <q, grad U> >= (1/2)|q|^2 - 2 on 2D benchmark)
    conf_c2 = 4 * (-arb(1)).exp() + arb(1) / 4
    check((rho_lb > arb(1) / 4) and (conf_c2 < arb(2)),
          "A5.3 Certified constants: exp(-4/3) > 1/4 and 4/e + 1/4 < 2",
          f"exp(-4/3)={rho_lb.str(12, radius=True)}, 4/e+1/4={conf_c2.str(12, radius=True)}")
    return float(Ex2.mid()), float(Ey2.mid())


# ---------------------------------------------------------------------------
# Section B: Deterministic NON-RIGOROUS numerical illustrations (NOT proof)
# ---------------------------------------------------------------------------

def fourier_d1(M):
    # Odd M only (no Nyquist nullmode)
    k = np.fft.fftfreq(M) * M
    idx = np.arange(M)
    F = np.exp(-2j * np.pi * np.outer(idx, idx) / M)
    Finv = np.conj(F) / M
    D = np.real(Finv @ (1j * k[:, None] * F))
    return D


def run_b1_torus():
    print("=== SECTION B1 (non-rigorous illustration): Curved foliation on T^2 ===")
    # Xi(x, y) = x + a_c sin(y), U = 0.5 cos x + 0.7 cos(2y) + 0.4 sin(x - y)
    # Test both beta = 1.0 and beta = 1.7 at gamma0 = 8.0, total Hermite degree < 4 (10 modes).
    a_c = 0.4
    gamma0 = 8.0
    Mx, My = 19, 23
    K = 4
    x = 2 * np.pi * np.arange(Mx) / Mx
    y = 2 * np.pi * np.arange(My) / My
    Dx1 = fourier_d1(Mx)
    Dy1 = fourier_d1(My)
    X, Y = np.meshgrid(x, y, indexing="ij")
    xf, yf = X.ravel(), Y.ravel()
    Nq = Mx * My

    def U_fn(xx, yy):
        return 0.5 * np.cos(xx) + 0.7 * np.cos(2 * yy) + 0.4 * np.sin(xx - yy)
    def U_derivs(xx, yy):
        Ux = -0.5 * np.sin(xx) + 0.4 * np.cos(xx - yy)
        Uy = -1.4 * np.sin(2 * yy) - 0.4 * np.cos(xx - yy)
        Uxxx = 0.5 * np.sin(xx) - 0.4 * np.cos(xx - yy)
        Uxxy = 0.4 * np.cos(xx - yy)
        Uxyy = -0.4 * np.cos(xx - yy)
        Uyyy = 5.6 * np.sin(2 * yy) + 0.4 * np.cos(xx - yy)
        return Ux, Uy, Uxxx, Uxxy, Uxyy, Uyyy

    modes = [(m, n) for m in range(K) for n in range(K - m)]
    midx = {mn: i for i, mn in enumerate(modes)}
    Nm = len(modes)
    axd = np.zeros((Nm, Nm)); ayd = np.zeros((Nm, Nm))
    for i, (m, n) in enumerate(modes):
        if (m + 1, n) in midx:
            axd[midx[(m + 1, n)], i] = math.sqrt(m + 1)
        if (m, n + 1) in midx:
            ayd[midx[(m, n + 1)], i] = math.sqrt(n + 1)
    axd = sparse.csc_matrix(axd); ax = axd.T
    ayd = sparse.csc_matrix(ayd); ay = ayd.T
    Nxx = axd @ ax; Nyy = ayd @ ay; Nxy = axd @ ay + ayd @ ax

    # Reduced 2-stage solver on leaf grid (xi0, y): x = xi0 - a_c sin(y), J = 1
    def solve_reduced_t2(beta, drop_sp=False, drop_divv=False):
        Mxi, Myr = 31, 41
        xi0 = 2 * np.pi * np.arange(Mxi) / Mxi
        yr = 2 * np.pi * np.arange(Myr) / Myr
        Dxi = fourier_d1(Mxi)
        Dyr = fourier_d1(Myr)
        sb = math.sqrt(beta)
        # u = (1, a_c cos y) / s, v = (-a_c cos y, 1) / s, s = sqrt(1 + a_c^2 cos^2 y)
        cy = np.cos(yr); sy = np.sin(yr)
        s = np.sqrt(1.0 + (a_c * cy)**2)
        ux = 1.0 / s; uy = a_c * cy / s
        vx = -a_c * cy / s; vy = 1.0 / s
        # div v = d_y(1/s) = a_c^2 cos y sin y / s^3
        divv = (a_c**2 * cy * sy) / s**3
        # (v . grad) P = (1/s) d_y(u u^T); v^T (v.grad P) u = (1/s) v . u'
        # u' = d_y(1/s, a_c cy / s) => v . u' = -a_c sy / s^2, so s_P . u = Sigma_vv * (-a_c sy / s^3)
        # And grad Xi = s u, so s_P . grad Xi = Sigma_vv * (-a_c sy / s^2)
        curv_fac = 0.0 if drop_sp else (-a_c * sy / s**2)
        # Delta Xi = -a_c sin y, |grad Xi|^2 = s^2
        Z = np.zeros(Mxi); A = np.zeros(Mxi); M2 = np.zeros(Mxi); M1 = np.zeros(Mxi)
        Cc = np.zeros(Mxi); P1 = np.zeros(Mxi); S1 = np.zeros(Mxi)
        for i, x0 in enumerate(xi0):
            xx = x0 - a_c * sy
            U = U_fn(xx, yr)
            Ux, Uy, Uxxx, Uxxy, Uxyy, Uyyy = U_derivs(xx, yr)
            W = np.exp(-beta * U)
            sq = np.sqrt(W)
            # In dimensionless xi_v = sqrt(beta) p_v: T_Q = beta^{-1/2} (a_v^d D_v - a_v D_v^*)
            # D_v = (1/s) d_y|_{x0}; with drop_divv, replace -D_v^* by D_v - beta (v.grad U)
            Dv = np.diag(vy) @ Dyr
            if not drop_divv:
                Av = (sq[:, None] * Dv / sq[None, :]) / sb
                Av_adj = Av.T
            else:
                Av = (sq[:, None] * Dv / sq[None, :]) / sb
                Av_adj = Av.T + np.diag(divv) / sb
            # F_Q = (beta/24) U_vvv :p_v^3: = (beta^{-1/2} sqrt(6)/24) U_vvv h_3(xi_v)
            Uvvv = (vx**3 * Uxxx + 3 * vx**2 * vy * Uxxy + 3 * vx * vy**2 * Uxyy + vy**3 * Uyyy)
            f3 = sq * (math.sqrt(6.0) / (24.0 * sb)) * Uvvv
            # Solve 4-mode (k=0,1,2,3) system on leaf (T^1, so k=1 can be nonzero!)
            Mleaf = np.zeros((4 * Myr, 4 * Myr))
            for k in range(4):
                Mleaf[k * Myr:(k + 1) * Myr, k * Myr:(k + 1) * Myr] = gamma0 * k * np.eye(Myr)
                if k > 0:
                    Mleaf[k * Myr:(k + 1) * Myr, (k - 1) * Myr:k * Myr] = math.sqrt(k) * Av
                if k < 3:
                    Mleaf[k * Myr:(k + 1) * Myr, (k + 1) * Myr:(k + 2) * Myr] = -math.sqrt(k + 1) * Av_adj
            rl = np.zeros(4 * Myr); rl[3 * Myr:] = f3
            Mleaf[0, :] = 0.0; Mleaf[0, 0] = 1.0; rl[0] = 0.0
            sol = np.linalg.solve(Mleaf, rl)
            rw = sol[:Myr] / sq
            rw -= np.sum(rw * W) / np.sum(W)
            u2 = sol[2 * Myr:3 * Myr] / sq
            # Sigma_vv = beta E[ :p_v^2: u2 h_2(sqrt(beta) p_v) ] = sqrt(2) u2
            Sig_vv = math.sqrt(2.0) * u2
            bL_Xi = -a_c * sy - beta * (Ux + a_c * cy * Uy)
            phi_obs = np.cos(xx) + 0.5 * np.sin(xx + yr)
            Z[i] = np.mean(W)
            A[i] = np.mean(W * s**2)
            M2[i] = np.mean(W * rw * s**2)
            M1[i] = np.mean(W * rw * bL_Xi)
            Cc[i] = np.mean(W * Sig_vv * curv_fac)
            P1[i] = np.mean(W * phi_obs)
            S1[i] = np.mean(W * phi_obs * rw)
        Zt = np.mean(Z)
        pb = np.mean(P1) / Zt
        B = P1 - pb * Z
        # Stage 2 dual: -d_{x0}(A chi') = beta B (so int (-beta L_ovd chi) psi = beta int (phi-pb) psi)
        # Equivalently solve -d_{x0}(A f') = B, then int psi_0 (phi-pb) = int (f'' M2 + f' M1 + f' Cc) / Zt
        L2 = -(Dxi @ (np.diag(A) @ Dxi))
        L2[0, :] = 0.0; L2[0, 0] = 1.0
        Br = B.copy(); Br[0] = 0.0
        f = np.linalg.solve(L2, Br)
        fp = Dxi @ f; fpp = Dxi @ fp
        return (np.mean(S1) + np.mean(fpp * M2 + fp * M1) + np.mean(fp * Cc)) / Zt

    Dx = sparse.kron(sparse.csc_matrix(Dx1), sparse.eye(My), format="csc")
    Dy = sparse.kron(sparse.eye(Mx), sparse.csc_matrix(Dy1), format="csc")
    cy = np.cos(yf); s = np.sqrt(1.0 + (a_c * cy)**2)
    ux = 1.0 / s; uy = a_c * cy / s
    NP = (sparse.kron(Nxx, sparse.diags(ux**2))
          + sparse.kron(Nyy, sparse.diags(uy**2))
          + sparse.kron(Nxy, sparse.diags(ux * uy)))
    NI = sparse.kron(Nxx + Nyy, sparse.eye(Nq))
    phi_f = np.cos(xf) + 0.5 * np.sin(xf + yf)
    U = U_fn(xf, yf)
    Ux, Uy, Uxxx, Uxxy, Uxyy, Uyyy = U_derivs(xf, yf)

    for beta in (1.0, 1.7):
        sb = math.sqrt(beta)
        W = np.exp(-beta * U); sq = np.sqrt(W); Z = W.sum()
        pb = np.sum(W * phi_f) / Z
        Ax = (sparse.diags(sq) @ Dx @ sparse.diags(1.0 / sq)) / sb
        Ay = (sparse.diags(sq) @ Dy @ sparse.diags(1.0 / sq)) / sb
        T = (sparse.kron(axd, Ax) - sparse.kron(ax, Ax.T)
             + sparse.kron(ayd, Ay) - sparse.kron(ay, Ay.T))
        rhs = np.zeros(Nm * Nq)
        for mn, cf in [((3, 0), math.sqrt(6) / (24 * sb) * Uxxx),
                       ((2, 1), 3 * math.sqrt(2) / (24 * sb) * Uxxy),
                       ((1, 2), 3 * math.sqrt(2) / (24 * sb) * Uxyy),
                       ((0, 3), math.sqrt(6) / (24 * sb) * Uyyy)]:
            k = midx[mn]
            rhs[k * Nq:(k + 1) * Nq] = sq * cf
        c_red = solve_reduced_t2(beta)
        c_nosp = solve_reduced_t2(beta, drop_sp=True)
        c_nodiv = solve_reduced_t2(beta, drop_divv=True)
        print(f"  beta={beta}: c_red={c_red:+.10e}, no_sP={c_nosp:+.10e}, no_divv={c_nodiv:+.10e}")
        errs = []
        for alpha in (1e2, 1e3, 1e4, 1e5):
            Lm = (T + gamma0 * NI + alpha * NP).tolil()
            Lm[0, :] = 0.0; Lm[0, 0] = 1.0
            sol = spsolve(Lm.tocsc(), rhs)
            g0 = sol[:Nq]
            g0 -= (np.dot(g0, sq) / Z) * sq
            c_full = np.sum((phi_f - pb) * g0 * sq) / Z
            err = abs(c_full - c_red)
            errs.append((alpha, err))
            print(f"    alpha={alpha:7.0e}: c_full={c_full:+.10e}, |diff|={err:.3e}, alpha*|diff|={alpha*err:.4e}")
        check(errs[-1][1] < 1e-6 and errs[-1][1] < 0.02 * abs(c_red - c_nosp),
              f"B1 T^2 full vs reduced O(1/alpha) convergence (beta={beta}, illustrative)",
              f"|diff(1e5)|={errs[-1][1]:.3e}, |s_P effect|={abs(c_red-c_nosp):.3e}, |div v effect|={abs(c_red-c_nodiv):.3e}")


def run_b2_ratchet_and_divergence():
    print("=== SECTION B2 (non-rigorous illustration): 1D ratchet & divergence scaling ===")
    # B2.1: 1D BAOAB ratchet current c_2(p) on T^1, U = cos(s) + sin(2s), beta = 1
    Ms = 45
    s = 2 * np.pi * np.arange(Ms) / Ms
    Ds = fourier_d1(Ms)
    U = np.cos(s) + np.sin(2 * s)
    Usss = np.sin(s) - 8 * np.cos(2 * s)
    W = np.exp(-U); sq = np.sqrt(W); Z = W.sum()
    A = sq[:, None] * Ds / sq[None, :]
    # Analytic lim_{gamma->inf} gamma^3 c_2(p) = (1/24) * 3 / (avg(e^U) avg(e^{-U})) = 1 / (8 avg(e^U) avg(e^{-U}))
    j_inf = 3.0 / (24.0 * np.mean(np.exp(U)) * np.mean(np.exp(-U)))
    vals = []
    for gam, Kp in ((1.0, 24), (5.0, 14), (10.0, 10), (20.0, 8)):
        blocks = [[None] * Kp for _ in range(Kp)]
        As = sparse.csc_matrix(A); AsT = As.T.tocsc()
        for k in range(Kp):
            blocks[k][k] = gam * k * sparse.eye(Ms, format="csc")
            if k > 0:
                blocks[k][k - 1] = math.sqrt(k) * As
            if k + 1 < Kp:
                blocks[k][k + 1] = -math.sqrt(k + 1) * AsT
        Lm = sparse.bmat(blocks, format="lil")
        Lm[0, :] = 0.0; Lm[0, 0] = 1.0
        rhs = np.zeros(Kp * Ms)
        rhs[3 * Ms:4 * Ms] = sq * (math.sqrt(6.0) / 24.0) * Usss
        sol = spsolve(Lm.tocsc(), rhs)
        j_val = np.sum(sol[Ms:2 * Ms] * sq) / Z
        vals.append((gam, j_val))
        print(f"  1D ratchet gamma={gam:4.1f}: c2(p)={j_val:+.8e}, gamma^3*c2(p)={gam**3*j_val:+.8e} (limit {j_inf:+.8e})")
    check(abs(vals[-1][0]**3 * vals[-1][1] - j_inf) / j_inf < 0.03,
          "B2.1 1D ratchet gamma^3 c_2(p) matches analytic limit (illustrative)")

    # B2.2: Fixed-P strip (s, phi) in R x T^1, U = s^2/2 + 0.5(cos phi + sin 2phi),
    # psi(s) = 0.5 tanh(s^{2k}), k=1 (alpha^{1/4}) and k=2 (alpha^{3/8}), gamma0 = 10, beta = 1.
    # Use stretched s-grid adapted to boundary layer delta_s = alpha^{-1/(4k)} for clean resolution.
    gamma0 = 10.0
    eta = 0.5
    Mphi = 11
    ph = 2 * np.pi * np.arange(Mphi) / Mphi
    Dph = sparse.csc_matrix(fourier_d1(Mphi))
    Wp = eta * (np.cos(ph) + np.sin(2 * ph))
    Wppp = eta * (np.sin(ph) - 8 * np.cos(2 * ph))
    # Exact 1D circle sigma and J_ratchet at gamma0=10, K=4 (modes 0..3)
    w_ph = np.exp(-Wp); sq_ph = np.sqrt(w_ph); Z_ph = w_ph.sum()
    A_ph = sq_ph[:, None] * fourier_d1(Mphi) / sq_ph[None, :]
    M1d = np.zeros((4 * Mphi, 4 * Mphi))
    for k in range(4):
        M1d[k * Mphi:(k + 1) * Mphi, k * Mphi:(k + 1) * Mphi] = gamma0 * k * np.eye(Mphi)
        if k > 0:
            M1d[k * Mphi:(k + 1) * Mphi, (k - 1) * Mphi:k * Mphi] = -math.sqrt(k) * A_ph
        if k < 3:
            M1d[k * Mphi:(k + 1) * Mphi, (k + 1) * Mphi:(k + 2) * Mphi] = math.sqrt(k + 1) * A_ph.T
    M1d[0, :] = 0.0; M1d[0, 0] = 1.0
    r_z = np.zeros(4 * Mphi); r_z[Mphi:2 * Mphi] = sq_ph
    zeta_s = np.linalg.solve(M1d, r_z)
    sigma_0 = np.sum(zeta_s[Mphi:2 * Mphi] * sq_ph) / Z_ph
    J_0 = np.sum(zeta_s[3 * Mphi:4 * Mphi] * sq_ph * (math.sqrt(6.0) / 24.0) * Wppp) / Z_ph
    # For phi_obs(s) = tanh(s), -G(0) = int_0^inf tanh(s) e^{-s^2/2}/sqrt(2pi) ds
    sg = np.linspace(0.0, 10.0, 2001)
    neg_G0 = np.trapezoid(np.tanh(sg) * np.exp(-0.5 * sg**2) / math.sqrt(2 * math.pi), sg)
    mu_s0 = 1.0 / math.sqrt(2 * math.pi)

    modes = [(m, n) for m in range(4) for n in range(4 - m)]
    midx = {mn: i for i, mn in enumerate(modes)}; Nm = len(modes)
    asd = np.zeros((Nm, Nm)); apd = np.zeros((Nm, Nm))
    for i, (m, n) in enumerate(modes):
        if (m + 1, n) in midx: asd[midx[(m + 1, n)], i] = math.sqrt(m + 1)
        if (m, n + 1) in midx: apd[midx[(m, n + 1)], i] = math.sqrt(n + 1)
    asd = sparse.csc_matrix(asd); as_ = asd.T
    apd = sparse.csc_matrix(apd); ap_ = apd.T
    Nss = asd @ as_; Npp = apd @ ap_; Nsp = asd @ ap_ + apd @ as_

    for k_pow in (1, 2):
        # Analytic coefficient for psi(s) ~ 0.5 s^{2k}:
        # c2(tanh s) / alpha^{1/2 - 1/(4k)} -> (-G(0)) * 2^{1/(2k)} pi / (2k cos(pi/(4k))) * sigma_0^{-1/2 - 1/(4k)} * J_0
        # Wait: note h' = (-G/mu_s) / (eps + sigma psi^2), and <Phi, F> = int mu_s b J_0 ds = int (-G) psi J_0 / (eps + sigma psi^2) ds!
        # (mu_s cancels!)
        pred = (neg_G0 * (2.0**(1.0 / (2 * k_pow))) * math.pi
                / (2 * k_pow * math.cos(math.pi / (4 * k_pow)))
                * sigma_0**(-0.5 - 1.0 / (4 * k_pow)) * J_0)
        exp_a = 0.5 - 1.0 / (4 * k_pow)
        ratios = []
        for alpha in (1e4, 1e6, 1e8):
            Ms_g = 121; Ls = 6.0
            # Stretch so grid spacing near s=0 resolves alpha^{-1/(4k)}
            xi = np.linspace(-1.0, 1.0, Ms_g); dxi = xi[1] - xi[0]
            st = 5.5 if k_pow == 1 else 4.0
            sv = Ls * np.sinh(st * xi) / math.sinh(st)
            ds_dxi = Ls * st * np.cosh(st * xi) / math.sinh(st)
            Dxi = sparse.diags([-0.5, 0.5], [-1, 1], shape=(Ms_g, Ms_g)).tolil() / dxi
            Dxi[0, 0] = -1 / dxi; Dxi[0, 1] = 1 / dxi
            Dxi[-1, -2] = -1 / dxi; Dxi[-1, -1] = 1 / dxi
            Ds_1 = sparse.diags(1.0 / ds_dxi) @ Dxi.tocsc()
            S, PH = np.meshgrid(sv, ph, indexing="ij")
            sf = S.ravel(); Nq = Ms_g * Mphi
            lnw = (-0.5 * S**2 - Wp[None, :] + np.log(ds_dxi)[:, None]).ravel()
            lnw -= lnw.max(); sq = np.exp(0.5 * lnw); Z = np.sum(sq**2)
            def wrap(Dop):
                C = Dop.tocoo()
                return sparse.csc_matrix((C.data * np.exp(0.5 * (lnw[C.row] - lnw[C.col])), (C.row, C.col)), shape=Dop.shape)
            As = wrap(sparse.kron(Ds_1, sparse.eye(Mphi), format="csc"))
            Ap = wrap(sparse.kron(sparse.eye(Ms_g), Dph, format="csc"))
            psi = 0.5 * np.tanh(sf**(2 * k_pow))
            us = np.cos(psi); up = -np.sin(psi)
            T = (sparse.kron(asd, As) - sparse.kron(as_, As.T)
                 + sparse.kron(apd, Ap) - sparse.kron(ap_, Ap.T))
            NP = (sparse.kron(Nss, sparse.diags(us**2))
                  + sparse.kron(Npp, sparse.diags(up**2))
                  + sparse.kron(Nsp, sparse.diags(us * up)))
            NI = sparse.kron(Nss + Npp, sparse.eye(Nq))
            rhs = np.zeros(Nm * Nq)
            k03 = midx[(0, 3)]
            rhs[k03 * Nq:(k03 + 1) * Nq] = sq * (math.sqrt(6.0) / 24.0) * np.tile(Wppp, Ms_g)
            Lm = (T + gamma0 * NI + alpha * NP).tolil()
            ic = (Ms_g // 2) * Mphi
            Lm[ic, :] = 0.0; Lm[ic, ic] = 1.0
            sol = spsolve(Lm.tocsc(), rhs)
            g0 = sol[:Nq]; g0 -= (np.dot(g0, sq) / Z) * sq
            c2 = np.sum(np.tanh(sf) * g0 * sq) / Z
            sc = c2 / alpha**exp_a
            ratios.append(sc)
            print(f"  strip k={k_pow} (alpha^{exp_a:.3f}) alpha={alpha:7.0e}: c2={c2:+.6e}, c2/alpha^{exp_a:.3f}={sc:+.6e} (pred {pred:+.6e})")
        check(abs(ratios[-1] - pred) / abs(pred) < 0.08,
              f"B2.2 Strip divergence scaling k={k_pow} (alpha^{exp_a:.3f}, illustrative)",
              f"rel_diff={abs(ratios[-1]-pred)/abs(pred):.3f}")
    _ = mu_s0


def d1_fd(M, dz, order=2):
    if order == 2:
        D = sparse.diags([-0.5, 0.5], [-1, 1], shape=(M, M)).tolil() / dz
        D[0, 0] = -1.0 / dz; D[0, 1] = 1.0 / dz
        D[-1, -2] = -1.0 / dz; D[-1, -1] = 1.0 / dz
    else:
        D = sparse.diags([1 / 12, -2 / 3, 2 / 3, -1 / 12], [-2, -1, 1, 2], shape=(M, M)).tolil() / dz
        D[0, 0] = -1.0 / dz; D[0, 1] = 1.0 / dz; D[0, 2] = 0.0
        D[1, 0] = -0.5 / dz; D[1, 1] = 0.0; D[1, 2] = 0.5 / dz; D[1, 3] = 0.0
        D[-2, -4] = 0.0; D[-2, -3] = -0.5 / dz; D[-2, -2] = 0.0; D[-2, -1] = 0.5 / dz
        D[-1, -3] = 0.0; D[-1, -2] = -1.0 / dz; D[-1, -1] = 1.0 / dz
    return D.tocsc()


def bench_1d_alpha0(gamma0=1.0, Kp=26, M=601, L=9.5):
    x = np.linspace(-L, L, M); dx = x[1] - x[0]
    U = 0.5 * x**2 + 2.0 * np.exp(-x**2)
    Ux = x - 4.0 * x * np.exp(-x**2)
    Uxxx = 2.0 * (12.0 * x - 8.0 * x**3) * np.exp(-x**2)
    rho = np.exp(-U); rho /= rho.sum(); sq = np.sqrt(rho)
    Dx = sparse.diags([1 / 12, -2 / 3, 2 / 3, -1 / 12], [-2, -1, 1, 2], shape=(M, M), format="csc") / dx
    A = Dx + 0.5 * sparse.diags(Ux); AT = A.T.tocsc()
    nk = Kp - 2
    blocks = [[None] * nk for _ in range(nk)]
    for j in range(nk):
        k = j + 2; blocks[j][j] = gamma0 * k * sparse.eye(M, format="csc")
        if j > 0: blocks[j][j - 1] = math.sqrt(k) * A
        if j + 1 < nk: blocks[j][j + 1] = -math.sqrt(k + 1) * AT
    r = np.zeros(nk * M); r[M:2 * M] = sq * (math.sqrt(6.0) / 24.0) * Uxxx
    sol = spsolve(sparse.bmat(blocks, format="csc"), r)
    g2 = sol[:M]; g_last = sol[-M:]
    x2b = np.sum(rho * x**2)
    idx = np.where(rho > 1e-20)[0]; sl = slice(idx[0], idx[-1] + 1)
    dr = math.sqrt(2.0) * (AT @ g2)[sl] / sq[sl]
    rw = CubicSpline(x[sl], dr).antiderivative()(x[sl])
    rw -= np.sum(rw * rho[sl]) / np.sum(rho[sl])
    c2 = np.sum((x[sl]**2 - x2b) * rw * rho[sl])
    return c2, np.linalg.norm(g_last) / np.linalg.norm(sol)


def bench_reduced(gamma0=1.0, Kp=26, Nx_half=80, Ny=501, Lx=9.5, Ly=9.0, stretch=2.5):
    # Exploit even symmetry in x0: X(-x0, y) = -X(x0, y), J(-x0, y) = J(x0, y), K(-x0, y) = -K(x0, y)
    def th(x): return 0.25 * math.pi * np.tanh(x)
    def thp(x): return 0.25 * math.pi / np.cosh(x)**2
    def thpp(x): return -0.5 * math.pi * np.tanh(x) / np.cosh(x)**2
    def g_f(x): return thp(x) / np.cos(th(x))**2
    def gp_f(x):
        t = th(x); tp = thp(x)
        return thpp(x) / np.cos(t)**2 + 2.0 * np.sin(t) * tp**2 / np.cos(t)**3

    xi = np.linspace(0.0, 1.0, Nx_half); dxi = xi[1] - xi[0]
    x0s = Lx * np.sinh(stretch * xi) / math.sinh(stretch)
    dx0 = Lx * stretch * np.cosh(stretch * xi) / math.sinh(stretch)
    wx0 = 2.0 * dx0 * dxi; wx0[0] *= 0.5; wx0[-1] *= 0.5
    y = np.linspace(-Ly, Ly, Ny); dy = y[1] - y[0]; mid = Ny // 2; y[mid] = 0.0
    Dy = sparse.diags([1 / 12, -2 / 3, 2 / 3, -1 / 12], [-2, -1, 1, 2], shape=(Ny, Ny), format="csc") / dy

    Z = np.zeros(Nx_half); A = np.zeros(Nx_half); Ap = np.zeros(Nx_half); Px = np.zeros(Nx_half)
    M2 = np.zeros(Nx_half); M1 = np.zeros(Nx_half); Cc = np.zeros(Nx_half); S1 = np.zeros(Nx_half)
    Ap_fd = np.zeros(Nx_half)
    for i, x0 in enumerate(x0s):
        def rhs(_yy, st):
            return [-math.tan(th(st[0])), -g_f(st[0]), -gp_f(st[0]) * math.exp(st[1])]
        sp_ = solve_ivp(rhs, (0.0, Ly), [x0, 0.0, 0.0], t_eval=y[mid:], rtol=1e-12, atol=1e-14, method="DOP853")
        sm_ = solve_ivp(rhs, (0.0, -Ly), [x0, 0.0, 0.0], t_eval=y[mid::-1], rtol=1e-12, atol=1e-14, method="DOP853")
        x = np.concatenate([sm_.y[0][::-1][:-1], sp_.y[0]])
        J = np.exp(np.concatenate([sm_.y[1][::-1][:-1], sp_.y[1]]))
        K_ = np.concatenate([sm_.y[2][::-1][:-1], sp_.y[2]])
        t = th(x); ct = np.cos(t); st = np.sin(t); tt = np.tan(t); tp = thp(x); gx = g_f(x)
        U = 0.5 * (x**2 + y**2) + 2.0 * np.exp(-x**2) + 0.5 * np.cos(y)
        Ux = x - 4.0 * x * np.exp(-x**2); Uy = y - 0.5 * np.sin(y)
        Uxxx = 2.0 * (12.0 * x - 8.0 * x**3) * np.exp(-x**2); Uyyy = 0.5 * np.sin(y)
        lnr = -U + np.log(J); lrm = lnr.max(); rho = np.exp(lnr - lrm); sq = np.sqrt(rho)
        dlnr = -(-tt * Ux + Uy) - gx
        Aop = sparse.diags(ct) @ Dy - 0.5 * sparse.diags(ct * dlnr); AopT = Aop.T.tocsc()
        F3 = (math.sqrt(6.0) / 24.0) * ((-st)**3 * Uxxx + ct**3 * Uyyy)
        nk = Kp - 2
        blocks = [[None] * nk for _ in range(nk)]
        for j in range(nk):
            k = j + 2; blocks[j][j] = gamma0 * k * sparse.eye(Ny, format="csc")
            if j > 0: blocks[j][j - 1] = math.sqrt(k) * Aop
            if j + 1 < nk: blocks[j][j + 1] = -math.sqrt(k + 1) * AopT
        r = np.zeros(nk * Ny); r[Ny:2 * Ny] = sq * F3
        g2 = spsolve(sparse.bmat(blocks, format="csc"), r)[:Ny]
        idx = np.where(rho > 1e-18)[0]; sl = slice(idx[0], idx[-1] + 1)
        dr = math.sqrt(2.0) * (AopT @ g2)[sl] / (ct[sl] * sq[sl])
        rw = CubicSpline(y[sl], dr).antiderivative()(y[sl])
        rw -= np.sum(rw * rho[sl]) / np.sum(rho[sl])
        sc = math.exp(lrm); W = rho * sc; SR = math.sqrt(2.0) * g2 * sq * sc
        gx02 = 1.0 / (J * ct)**2
        Lx0 = -K_ * gx02 + (gx * tt - Ux - Uy * tt) / J
        Z[i] = np.sum(W) * dy
        A[i] = np.sum(W * gx02) * dy
        Ap[i] = np.sum(W * Lx0) * dy
        # Direct d_{x0}(e^{-U} / (J cos^2 th))
        dA_int = np.exp(-U) * (-Ux / ct**2 - K_ / (J * ct**2) + 2.0 * tt * gx)
        Ap_fd[i] = np.sum(dA_int) * dy
        Px[i] = np.sum(x**2 * W) * dy
        Cc[i] = np.sum(-SR * tt * tp / J) * dy
        M2[i] = np.sum(rw * gx02[sl] * W[sl]) * dy
        M1[i] = np.sum(rw * Lx0[sl] * W[sl]) * dy
        S1[i] = np.sum(x[sl]**2 * rw * W[sl]) * dy

    Zt = np.sum(Z * wx0); pb = np.sum(Px * wx0) / Zt; B = Px - pb * Z
    # Even B: int_0^{x0} B dt = -int_{x0}^inf B dt; use tail integral to avoid cancellation at large x0
    csi = CubicSpline(xi, B * dx0).antiderivative()
    cB = -(csi(1.0) - csi(xi))
    fp = -cB / A
    fpp = -(B + Ap * fp) / A
    m = x0s < Lx - 0.5
    s1 = np.sum(S1[m] * wx0[m]) / Zt
    s2r = np.sum((fpp[m] * M2[m] + fp[m] * M1[m]) * wx0[m]) / Zt
    s2c = np.sum(fp[m] * Cc[m] * wx0[m]) / Zt
    # Primal quadrature for psi_0(x0): psi_0 = -M2/A + int_0^{x0} (Cc + M1 - (Ap/A) M2)/A dt
    q_int = (Cc[m] + M1[m] - (Ap[m] / A[m]) * M2[m]) / A[m]
    psi0 = -M2[m] / A[m] + CubicSpline(xi[m], q_int * dx0[m]).antiderivative()(xi[m])
    psi0 -= np.sum(psi0 * Z[m] * wx0[m]) / np.sum(Z[m] * wx0[m])
    s2_primal = np.sum(psi0 * B[m] * wx0[m]) / Zt
    ap_err = np.max(np.abs(Ap - Ap_fd))
    return pb, ap_err, s1, s2r, s2c, s1 + s2r + s2c, s2_primal - (s2r + s2c)


def bench_leaf_full_vs_disc(gamma0=5.0, Nx=31, Ny=41, Lx=6.5, Ly=6.0, stretch=2.0):
    def th(x): return 0.25 * math.pi * np.tanh(x)
    def thp(x): return 0.25 * math.pi / np.cosh(x)**2
    def g_f(x): return thp(x) / np.cos(th(x))**2
    xi = np.linspace(-1.0, 1.0, Nx); dxi = xi[1] - xi[0]
    x0s = Lx * np.sinh(stretch * xi) / math.sinh(stretch)
    dx0_dxi = Lx * stretch * np.cosh(stretch * xi) / math.sinh(stretch)
    y = np.linspace(-Ly, Ly, Ny); mid = Ny // 2; y[mid] = 0.0; dy = y[1] - y[0]
    X = np.zeros((Nx, Ny)); lnJ = np.zeros((Nx, Ny))
    for i, x0 in enumerate(x0s):
        def rhs(_yy, st): return [-math.tan(th(st[0])), -g_f(st[0])]
        sp_ = solve_ivp(rhs, (0.0, Ly), [x0, 0.0], t_eval=y[mid:], rtol=1e-12, atol=1e-14, method="DOP853")
        sm_ = solve_ivp(rhs, (0.0, -Ly), [x0, 0.0], t_eval=y[mid::-1], rtol=1e-12, atol=1e-14, method="DOP853")
        X[i] = np.concatenate([sm_.y[0][::-1][:-1], sp_.y[0]])
        lnJ[i] = np.concatenate([sm_.y[1][::-1][:-1], sp_.y[1]])
    Y = np.broadcast_to(y[None, :], (Nx, Ny))
    U = 0.5 * (X**2 + Y**2) + 2.0 * np.exp(-X**2) + 0.5 * np.cos(Y)
    lnw = (-U + lnJ + np.log(dx0_dxi)[:, None]).ravel()
    lnw -= lnw.max(); sq = np.exp(0.5 * lnw); Z = np.sum(sq**2); wn = sq**2 / Z
    xf = X.ravel(); yf = Y.ravel(); Jf = np.exp(lnJ).ravel(); dx0f = np.repeat(dx0_dxi, Ny)
    t = th(xf); ct = np.cos(t); st = np.sin(t); tp = thp(xf); Nq = Nx * Ny
    def wrap(Dop):
        C = Dop.tocoo()
        return sparse.csc_matrix((C.data * np.exp(0.5 * (lnw[C.row] - lnw[C.col])), (C.row, C.col)), shape=Dop.shape)
    Dxi = sparse.kron(d1_fd(Nx, dxi, 2), sparse.eye(Ny), format="csc")
    Dy = sparse.kron(sparse.eye(Nx), d1_fd(Ny, dy, 2), format="csc")
    Av = wrap(sparse.diags(ct) @ Dy)
    Au = wrap(sparse.diags(1.0 / (Jf * ct * dx0f)) @ Dxi + sparse.diags(st) @ Dy)

    modes = [(m, n) for m in range(4) for n in range(4 - m)]
    midx = {mn: i for i, mn in enumerate(modes)}; Nm = len(modes)
    aud = np.zeros((Nm, Nm)); avd = np.zeros((Nm, Nm))
    Cu = np.zeros((Nm, Nm)); Cv = np.zeros((Nm, Nm))
    for i, (m, n) in enumerate(modes):
        if (m + 1, n) in midx: aud[midx[(m + 1, n)], i] = math.sqrt(m + 1)
        if (m, n + 1) in midx: avd[midx[(m, n + 1)], i] = math.sqrt(n + 1)
        for mn, val in [((m, n + 1), m * math.sqrt(n + 1)),
                        ((m + 2, n - 1), -math.sqrt((m + 1) * (m + 2) * n) if n >= 1 else 0.0),
                        ((m - 2, n + 1), math.sqrt(m * (m - 1) * (n + 1)) if m >= 2 else 0.0),
                        ((m, n - 1), -m * math.sqrt(n) if n >= 1 else 0.0)]:
            if val != 0.0 and mn in midx: Cu[midx[mn], i] += val
        for mn, val in [((m - 1, n + 2), math.sqrt(m * (n + 1) * (n + 2)) if m >= 1 else 0.0),
                        ((m + 1, n), -n * math.sqrt(m + 1)),
                        ((m - 1, n), n * math.sqrt(m) if m >= 1 else 0.0),
                        ((m + 1, n - 2), -math.sqrt((m + 1) * n * (n - 1)) if n >= 2 else 0.0)]:
            if val != 0.0 and mn in midx: Cv[midx[mn], i] += val
    aud = sparse.csc_matrix(aud); avd = sparse.csc_matrix(avd)
    T = (sparse.kron(aud, Au) - sparse.kron(aud.T, Au.T)
         + sparse.kron(avd, Av) - sparse.kron(avd.T, Av.T)
         + sparse.kron(sparse.csc_matrix(Cu), sparse.diags(tp * ct))
         - sparse.kron(sparse.csc_matrix(Cv), sparse.diags(tp * st)))
    NI = sparse.kron(sparse.diags([float(m + n) for m, n in modes]), sparse.eye(Nq))
    NP = sparse.kron(sparse.diags([float(m) for m, n in modes]), sparse.eye(Nq))
    Uxxx = 2.0 * (12.0 * xf - 8.0 * xf**3) * np.exp(-xf**2); Uyyy = 0.5 * np.sin(yf)
    F_vvv = -st**3 * Uxxx + ct**3 * Uyyy
    rhs = np.zeros(Nm * Nq)
    for mn, cf in [((3, 0), math.sqrt(6) / 24 * (ct**3 * Uxxx + st**3 * Uyyy)),
                   ((2, 1), 3 * math.sqrt(2) / 24 * (-ct**2 * st * Uxxx + st**2 * ct * Uyyy)),
                   ((1, 2), 3 * math.sqrt(2) / 24 * (ct * st**2 * Uxxx + st * ct**2 * Uyyy)),
                   ((0, 3), math.sqrt(6) / 24 * F_vvv)]:
        k = midx[mn]; rhs[k * Nq:(k + 1) * Nq] = sq * cf
    # Discrete two-stage limit on exact same (Au, Av)
    f3 = sq * (math.sqrt(6) / 24) * F_vvv
    g0_w = np.zeros(Nq); g2 = np.zeros(Nq)
    for i in range(Nx):
        sl = slice(i * Ny, (i + 1) * Ny); Avi = Av[sl, sl]; sqi = sq[sl]
        M23 = sparse.bmat([[2 * gamma0 * sparse.eye(Ny), -math.sqrt(3) * Avi.T],
                           [math.sqrt(3) * Avi, 3 * gamma0 * sparse.eye(Ny)]], format="csc")
        g2i = spsolve(M23, np.concatenate([np.zeros(Ny), f3[sl]]))[:Ny]
        g2[sl] = g2i
        Mi = (Avi.T @ Avi).tolil(); ri = math.sqrt(2) * (Avi.T @ (Avi.T @ g2i))
        ic = Ny // 2; Mi[ic, :] = 0.0; Mi[ic, ic] = 1.0; ri[ic] = 0.0
        gi = spsolve(Mi.tocsc(), ri)
        gi -= (np.dot(gi, sqi) / np.dot(sqi, sqi)) * sqi
        g0_w[sl] = gi
    E = sparse.lil_matrix((Nq, Nx))
    for i in range(Nx): E[i * Ny:(i + 1) * Ny, i] = sq[i * Ny:(i + 1) * Ny]
    E = E.tocsc(); AuE = Au @ E; Kmat = (AuE.T @ AuE).toarray()
    x2b = np.sum(wn * xf**2); phi = (xf**2 - x2b) * sq
    d = np.sqrt(np.diag(Kmat)); Ks = Kmat / np.outer(d, d); b = (E.T @ phi) / d
    Ks[Nx // 2, :] = 0.0; Ks[Nx // 2, Nx // 2] = 1.0; b[Nx // 2] = 0.0
    chi = np.linalg.solve(Ks, b) / d
    c_disc = (np.dot(phi, g0_w) - np.dot(chi, AuE.T @ (Au @ g0_w + math.sqrt(2) * tp * st * g2))) / Z
    ic = (Nx // 2 + 3) * Ny + Ny // 2
    out = []
    for alpha in (1e2, 1e3, 1e4, 1e5):
        Lm = (T + gamma0 * NI + alpha * NP).tolil()
        Lm[ic, :] = 0.0; Lm[ic, ic] = 1.0
        sol = spsolve(Lm.tocsc(), rhs)
        g0 = sol[:Nq]; g0 -= (np.dot(g0, sq) / Z) * sq
        cf = np.dot(phi, g0) / Z
        out.append((alpha, cf, abs(cf - c_disc)))
    return c_disc, out


def bench_disc_red_refine(gamma0=1.0, Nx=121, Ny=201, Lx=7.5, Ly=7.0, stretch=2.5):
    def th(x): return 0.25 * math.pi * np.tanh(x)
    def thp(x): return 0.25 * math.pi / np.cosh(x)**2
    def g_f(x): return thp(x) / np.cos(th(x))**2
    xi = np.linspace(-1.0, 1.0, Nx); dxi = xi[1] - xi[0]
    x0s = Lx * np.sinh(stretch * xi) / math.sinh(stretch)
    dx0_dxi = Lx * stretch * np.cosh(stretch * xi) / math.sinh(stretch)
    y = np.linspace(-Ly, Ly, Ny); mid = Ny // 2; y[mid] = 0.0; dy = y[1] - y[0]
    X = np.zeros((Nx, Ny)); lnJ = np.zeros((Nx, Ny))
    for i, x0 in enumerate(x0s):
        def rhs(_yy, st): return [-math.tan(th(st[0])), -g_f(st[0])]
        sp_ = solve_ivp(rhs, (0.0, Ly), [x0, 0.0], t_eval=y[mid:], rtol=1e-12, atol=1e-14, method="DOP853")
        sm_ = solve_ivp(rhs, (0.0, -Ly), [x0, 0.0], t_eval=y[mid::-1], rtol=1e-12, atol=1e-14, method="DOP853")
        X[i] = np.concatenate([sm_.y[0][::-1][:-1], sp_.y[0]])
        lnJ[i] = np.concatenate([sm_.y[1][::-1][:-1], sp_.y[1]])
    Y = np.broadcast_to(y[None, :], (Nx, Ny))
    U = 0.5 * (X**2 + Y**2) + 2.0 * np.exp(-X**2) + 0.5 * np.cos(Y)
    lnw = (-U + lnJ + np.log(dx0_dxi)[:, None]).ravel()
    lnw -= lnw.max(); sq = np.exp(0.5 * lnw); Z = np.sum(sq**2); wn = sq**2 / Z
    xf = X.ravel(); yf = Y.ravel(); Jf = np.exp(lnJ).ravel(); dx0f = np.repeat(dx0_dxi, Ny)
    t = th(xf); ct = np.cos(t); st = np.sin(t); tp = thp(xf); Nq = Nx * Ny
    def wrap(Dop):
        C = Dop.tocoo()
        return sparse.csc_matrix((C.data * np.exp(0.5 * (lnw[C.row] - lnw[C.col])), (C.row, C.col)), shape=Dop.shape)
    Dxi = sparse.kron(d1_fd(Nx, dxi, 4), sparse.eye(Ny), format="csc")
    Dy = sparse.kron(sparse.eye(Nx), d1_fd(Ny, dy, 4), format="csc")
    Av = wrap(sparse.diags(ct) @ Dy)
    Au = wrap(sparse.diags(1.0 / (Jf * ct * dx0f)) @ Dxi + sparse.diags(st) @ Dy)
    Uxxx = 2.0 * (12.0 * xf - 8.0 * xf**3) * np.exp(-xf**2); Uyyy = 0.5 * np.sin(yf)
    f3 = sq * (math.sqrt(6) / 24) * (-st**3 * Uxxx + ct**3 * Uyyy)
    g0_w = np.zeros(Nq); g2 = np.zeros(Nq)
    for i in range(Nx):
        sl = slice(i * Ny, (i + 1) * Ny); Avi = Av[sl, sl]; sqi = sq[sl]
        M23 = sparse.bmat([[2 * gamma0 * sparse.eye(Ny), -math.sqrt(3) * Avi.T],
                           [math.sqrt(3) * Avi, 3 * gamma0 * sparse.eye(Ny)]], format="csc")
        g2i = spsolve(M23, np.concatenate([np.zeros(Ny), f3[sl]]))[:Ny]
        g2[sl] = g2i
        Mi = (Avi.T @ Avi).tolil(); ri = math.sqrt(2) * (Avi.T @ (Avi.T @ g2i))
        ic = Ny // 2; Mi[ic, :] = 0.0; Mi[ic, ic] = 1.0; ri[ic] = 0.0
        gi = spsolve(Mi.tocsc(), ri)
        gi -= (np.dot(gi, sqi) / np.dot(sqi, sqi)) * sqi
        g0_w[sl] = gi
    E = sparse.lil_matrix((Nq, Nx))
    for i in range(Nx): E[i * Ny:(i + 1) * Ny, i] = sq[i * Ny:(i + 1) * Ny]
    E = E.tocsc(); AuE = Au @ E; Kmat = (AuE.T @ AuE).toarray()
    x2b = np.sum(wn * xf**2); phi = (xf**2 - x2b) * sq
    d = np.sqrt(np.diag(Kmat)); Ks = Kmat / np.outer(d, d); b = (E.T @ phi) / d
    Ks[Nx // 2, :] = 0.0; Ks[Nx // 2, Nx // 2] = 1.0; b[Nx // 2] = 0.0
    chi = np.linalg.solve(Ks, b) / d
    s1 = np.dot(phi, g0_w) / Z
    s2r = -np.dot(chi, AuE.T @ (Au @ g0_w)) / Z
    s2c = -np.dot(chi, AuE.T @ (math.sqrt(2) * tp * st * g2)) / Z
    return s1, s2r, s2c, s1 + s2r + s2c


def sample_exact_mu(rng, n):
    # Rejection sampling from N(0, 1) for x (weight e^{-2 e^{-x^2}} <= 1) and y (weight e^{-0.5(cos y + 1)} <= 1)
    xs = []
    need = n
    while need > 0:
        cand = rng.standard_normal(need * 4)
        acc = cand[rng.random(need * 4) < np.exp(-2.0 * np.exp(-cand * cand))]
        xs.append(acc[:need]); need -= min(need, len(acc))
    ys = []
    need = n
    while need > 0:
        cand = rng.standard_normal(need * 3)
        acc = cand[rng.random(need * 3) < np.exp(-0.5 * (np.cos(cand) + 1.0))]
        ys.append(acc[:need]); need -= min(need, len(acc))
    return np.concatenate(xs), np.concatenate(ys)


def run_b3_benchmark(ex2_exact):
    print("=== SECTION B3 (non-rigorous illustration): 2D benchmark (beta=1, gamma0=1) ===")
    c0_26, t26 = bench_1d_alpha0(1.0, 26, 601, 9.5)
    c0_32, t32 = bench_1d_alpha0(1.0, 32, 701, 9.5)
    print(f"  alpha=0 (1D PDE): Kp=26 -> {c0_26:+.8e} (tail {t26:.2e}), Kp=32 -> {c0_32:+.8e} (tail {t32:.2e})")
    check(abs(c0_26 - c0_32) < 5e-5, "B3.1 2D benchmark alpha=0 1D PDE convergence (illustrative)")

    r_coarse = bench_reduced(1.0, 20, 50, 301, 9.0, 8.5, 2.5)
    r_fine = bench_reduced(1.0, 26, 90, 501, 9.5, 9.0, 2.5)
    for tag, r in (("50x301 Kp=20", r_coarse), ("90x501 Kp=26", r_fine)):
        pb, ape, s1, s2r, s2c, tot, pd = r
        print(f"  alpha=inf ({tag}): E[x^2]={pb:.10f}, A'_err={ape:.2e}, "
              f"s1={s1:+.6e}, s2r={s2r:+.6e}, s2c={s2c:+.6e}, tot={tot:+.6e}, primal-dual={pd:+.2e}")
    check(abs(r_fine[0] - ex2_exact) < 1e-6 and r_fine[1] < 1e-12
          and abs(r_fine[6]) < 1e-7 and abs(r_fine[5] - r_coarse[5]) < 5e-5,
          "B3.2 2D benchmark alpha->inf reduced PDE consistency (illustrative)")

    # Full 2D leaf-aligned PDE (K=4, gamma0=1) vs exact discrete reduced limit on same grid
    c_disc, rows = bench_leaf_full_vs_disc(1.0, 31, 41, 6.5, 6.0, 2.0)
    print(f"  Full 2D leaf PDE (g0=1, K=4, 31x41 FD2): disc_red={c_disc:+.8e}")
    for al, cf, er in rows:
        print(f"    alpha={al:7.0e}: c_full={cf:+.8e}, |diff|={er:.3e}, alpha*|diff|={al*er:.4e}")
    # Also confirm refined discrete reduced PDE (g0=1, K=4) matches continuum bench_reduced(g0=1, K=4)
    dr1 = bench_disc_red_refine(1.0, 121, 201, 7.5, 7.0, 2.5)
    cr1 = bench_reduced(1.0, 4, 60, 301, 9.0, 9.0, 2.5)
    print(f"  g0=1 K=4 disc_red 121x201 FD4: s1={dr1[0]:+.6e}, s2r={dr1[1]:+.6e}, s2c={dr1[2]:+.6e}, tot={dr1[3]:+.6e}")
    print(f"  g0=1 K=4 cont_red  60x301 FD4: s1={cr1[2]:+.6e}, s2r={cr1[3]:+.6e}, s2c={cr1[4]:+.6e}, tot={cr1[5]:+.6e}")
    check(rows[-1][2] < 0.15 * rows[-2][2] and abs(dr1[3] - cr1[5]) / abs(cr1[5]) < 0.02,
          "B3.3 2D benchmark full leaf PDE -> disc_red -> cont_red (g0=1, K=4, illustrative)")

    # Deterministic vectorized PAL-BAOAB Monte Carlo + 2-point/WLS Richardson extrapolation
    # Initialized from exact pi = mu x N(0, I_2) to suppress burn-in bias; 2048 independent walkers.
    n_walk = 2048
    n_burn = 400
    n_step = 4000
    hs = (0.6, 0.4, 0.25)
    alphas = (0.0, 1.0, 2.0, 5.0, 10.0, 50.0, math.inf)
    print(f"  PAL-BAOAB MC (n_walk={n_walk}, burn={n_burn}, steps={n_step}, total={n_walk*n_step} samples/pt):")
    seed = 20261225
    mc_c2_a0 = None
    for al in alphas:
        biases = []; ses = []
        for h in hs:
            rng = np.random.default_rng(seed); seed += 1
            x, y = sample_exact_mu(rng, n_walk)
            px = rng.standard_normal(n_walk); py = rng.standard_normal(n_walk)
            hh = 0.5 * h
            c_perp = math.exp(-h)
            s_perp = math.sqrt(-math.expm1(-2.0 * h))
            if math.isinf(al):
                c_par, s_par = 0.0, 1.0
            else:
                g_par = 1.0 + al
                c_par = math.exp(-g_par * h)
                s_par = math.sqrt(-math.expm1(-2.0 * g_par * h))
            dc = c_par - c_perp
            ds = s_par - s_perp
            acc = np.zeros(n_walk)
            fx = -x + 4.0 * x * np.exp(-x * x)
            fy = -y + 0.5 * np.sin(y)
            for t_i in range(n_burn + n_step):
                # B(h/2), A(h/2)
                px += hh * fx; py += hh * fy
                x += hh * px; y += hh * py
                # O(h) at frozen (x, y)
                th = (0.25 * math.pi) * np.tanh(x)
                ux = np.cos(th); uy = np.sin(th)
                gx = rng.standard_normal(n_walk); gy = rng.standard_normal(n_walk)
                pu = ux * px + uy * py
                gu = ux * gx + uy * gy
                px = c_perp * px + dc * pu * ux + s_perp * gx + ds * gu * ux
                py = c_perp * py + dc * pu * uy + s_perp * gy + ds * gu * uy
                # A(h/2), B(h/2)
                x += hh * px; y += hh * py
                fx = -x + 4.0 * x * np.exp(-x * x)
                fy = -y + 0.5 * np.sin(y)
                px += hh * fx; py += hh * fy
                if t_i >= n_burn:
                    acc += x * x
            wm = acc / n_step
            mean = float(np.mean(wm))
            se = float(np.std(wm, ddof=1) / math.sqrt(n_walk))
            biases.append(mean - ex2_exact); ses.append(se)
        # WLS fit: bias(h) = c2 h^2 + c4 h^4
        Xmat = np.array([[h**2, h**4] for h in hs])
        Wmat = np.diag([1.0 / (s * s) for s in ses])
        cov = np.linalg.inv(Xmat.T @ Wmat @ Xmat)
        coef = cov @ (Xmat.T @ Wmat @ np.array(biases))
        se_c2 = math.sqrt(cov[0, 0]); se_c4 = math.sqrt(cov[1, 1])
        # Also 2-point Richardson from (h1=0.4, h2=0.6): (h2^4 b1 - h1^4 b2) / (h1^2 h2^2 (h2^2 - h1^2))
        h1, h2 = 0.4, 0.6
        den = h1**2 * h2**2 * (h2**2 - h1**2)
        c2_r = (h2**4 * biases[1] - h1**4 * biases[0]) / den
        se_r = math.sqrt((h2**4 * ses[1])**2 + (h1**4 * ses[0])**2) / den
        tag = "inf" if math.isinf(al) else f"{al:g}"
        bstr = ", ".join(f"h={h}:{b:+.4e}+/-{s:.2e}" for h, b, s in zip(hs, biases, ses))
        print(f"    alpha={tag:>3}: {bstr} | WLS c2={coef[0]:+.4f}+/-{se_c2:.4f}, c4={coef[1]:+.4f}+/-{se_c4:.4f} | Rich(0.4,0.6)={c2_r:+.4f}+/-{se_r:.4f}")
        if al == 0.0:
            mc_c2_a0 = (coef[0], se_c2)
    check(abs(mc_c2_a0[0] - c0_32) < 3.5 * mc_c2_a0[1],
          "B3.4 MC WLS c_2(alpha=0) consistent with 1D PDE within 3.5 SE (illustrative)")


def main(argv):
    if len(argv) != 1:
        print(f"Usage: {argv[0]}  (no arguments accepted; got {argv[1:]})", file=sys.stderr)
        return 2
    print("PC-90824 verification script")
    print(f"Python {sys.version.split()[0]}, numpy {np.__version__}, sympy {sp.__version__}")
    run_a1()
    run_a2()
    run_a3()
    run_a4()
    ex2_exact, _ey2_exact = run_a5()
    run_b1_torus()
    run_b2_ratchet_and_divergence()
    run_b3_benchmark(ex2_exact)
    print(f"Summary: failures={len(FAILURES)}")
    if FAILURES:
        print("Failed checks:", ", ".join(FAILURES))
        print("NOT VERIFIED")
        return 1
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
