#!/usr/bin/env python3
"""Standalone exact verification script for PC-7975.

Verifies all algebraic, symbolic, and certified ball-arithmetic claims in proof.md:
  1. Noncommutative KLT kernel and monodromy matrices (weights <= 3).
  2. First-order (k = 1) IBP reductions, all-KK canonical decompositions,
     literature cross-checks (2305.03593, 2306.12786, 2308.03683, 2403.13877,
     2404.16084, 2503.01964, 2508.14968, 2509.02719), S = 1 pole, and
     all-KK monodromy identities.
  3. Theorem 1: k = 1 KLT defect and integer-shift invariance (single and all
     three colour orderings, all KK modes).
  4. Theorem 2: KK-universality obstructions (symmetric arbitrary-function case
     and asymmetric case).
  5. Theorem 3 and Corollary 3.2: exact S_3-symmetric k = 1 bidifferential KLT
     identity (entire B_0 and compact B_1), all-KK action, and first-order
     KK-independence obstruction.
  6. Theorem 4 and Proposition 6.2: k = 2 exact reduction of 2306.12786v3
     Eq. (4.23) and 2404.16084v1 Eq. (3.13) at word lengths 6, 5 (and 4 for
     closed string), k = 2 monodromy, exact |v| = 6 and |v| = 5 KLT
     decomposition, the (3 - 2) = 1 Leibniz remainder, and real-line
     restriction ranks / D(z)^2 kernel.
  7. Theorem A: quasi-shuffle log-functionals, exact derivation (Leibniz) rule
     with full partial-fraction product, and all Lie-bracket pairings and
     determinants used for unconditional functional independence.
  8. Certified ball-arithmetic (python-flint arb) cross-check of the direct
     1D disk integrals J_w(s, t) at (s, t) = (1/3, 1/5), confirming the
     analytic monodromy relations for A_Ven^(1)(s, u) and A_Ven^(1)(t, u) and
     the exact k = 1 identity B_0^(1) + B_1 = A_VS^(1) with rigorous bounds.

Dependencies: Python 3 stdlib (fractions, sys), sympy, python-flint.
All proof-critical checks use exact rational/symbolic arithmetic or rigorous
arb ball arithmetic; no floating-point literals or assert statements are used.
"""

from __future__ import annotations

from fractions import Fraction
import sys

import flint
from flint import arb, ctx
import sympy as sp
from sympy import QQ
from sympy.polys.matrices import DomainMatrix


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def ifact(n: int) -> int:
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


# ---------------------------------------------------------------------------
# Basic word and noncommutative-series helpers
# ---------------------------------------------------------------------------

def all_words(n: int) -> list[str]:
    if n == 0:
        return [""]
    return [w + a for w in all_words(n - 1) for a in ("0", "1")]


def words_upto(n: int) -> list[str]:
    out: list[str] = []
    for k in range(n + 1):
        out.extend(all_words(k))
    return out


def flip_word(w: str) -> str:
    return "".join("1" if c == "0" else "0" for c in w)


def canon_word(w: str) -> str:
    rw = w[::-1]
    return w if w <= rw else rw


def conv_words(m: int) -> list[str]:
    if m == 0:
        return [""]
    if m == 1:
        return []
    return ["0" + w + "1" for w in all_words(m - 2)]


_SH_CACHE: dict[tuple[str, str], dict[str, int]] = {}


def sh_counts(w1: str, w2: str) -> dict[str, int]:
    key = (w1, w2)
    cached = _SH_CACHE.get(key)
    if cached is not None:
        return cached
    if not w1:
        res = {w2: 1}
    elif not w2:
        res = {w1: 1}
    else:
        res = {}
        for w, c in sh_counts(w1[1:], w2).items():
            nw = w1[0] + w
            res[nw] = res.get(nw, 0) + c
        for w, c in sh_counts(w1, w2[1:]).items():
            nw = w2[0] + w
            res[nw] = res.get(nw, 0) + c
    _SH_CACHE[key] = res
    return res


def sh_dict(a: dict, b: dict) -> dict:
    out: dict = {}
    for w1, c1 in a.items():
        if c1 == 0:
            continue
        for w2, c2 in b.items():
            if c2 == 0:
                continue
            prod = c1 * c2
            for w, m in sh_counts(w1, w2).items():
                out[w] = out.get(w, 0) + prod * m
    return {w: c for w, c in out.items() if c != 0}


def diag_top_dict(a: dict) -> dict:
    out: dict = {}
    for w, c in a.items():
        if c == 0:
            continue
        for i in range(len(w) + 1):
            for ww, m in sh_counts(w[:i], w[i:][::-1]).items():
                out[ww] = out.get(ww, 0) + c * m
    return {w: c for w, c in out.items() if c != 0}


def sym_top_dict(a: dict) -> dict:
    out: dict = {}
    for w, c in a.items():
        if c == 0:
            continue
        out[w] = out.get(w, 0) + c
        rw = w[::-1]
        out[rw] = out.get(rw, 0) + c
    return {w: c for w, c in out.items() if c != 0}


def sym_canon_dict(a: dict) -> dict:
    out: dict = {}
    for w, c in a.items():
        if c == 0:
            continue
        cw = canon_word(w)
        out[cw] = out.get(cw, 0) + c
    return {w: c for w, c in out.items() if c != 0}


def nc_add(a: dict, b: dict, scale=1, maxw: int = 3) -> dict:
    out = dict(a)
    for w, c in b.items():
        if len(w) <= maxw:
            val = out.get(w, 0) + scale * c
            if val != 0:
                out[w] = val
            elif w in out:
                del out[w]
    return out


def nc_mul(a: dict, b: dict, maxw: int = 3) -> dict:
    out: dict = {}
    for w1, c1 in a.items():
        if c1 == 0:
            continue
        for w2, c2 in b.items():
            if c2 == 0:
                continue
            if len(w1) + len(w2) <= maxw:
                w = w1 + w2
                out[w] = out.get(w, 0) + c1 * c2
    return {w: c for w, c in out.items() if c != 0}


def nc_comm(a: dict, b: dict, maxw: int = 3) -> dict:
    return nc_add(nc_mul(a, b, maxw), nc_mul(b, a, maxw), -1, maxw)


def nc_inv_sym(a: dict, maxw: int = 3) -> dict:
    a0 = a[""]
    x = {w: -c / a0 for w, c in a.items() if w != ""}
    res = {"": sp.Integer(1)}
    cur = {"": sp.Integer(1)}
    for _ in range(maxw):
        cur = {w: sp.cancel(v) for w, v in nc_mul(cur, x, maxw).items()}
        res = nc_add(res, cur, 1, maxw)
    return {w: sp.cancel(c / a0) for w, c in res.items()}


def nc_subst(a: dict, e0_img: dict, e1_img: dict, maxw: int = 3) -> dict:
    out: dict = {}
    for w, c in a.items():
        if c == 0:
            continue
        term = {"": c}
        for ch in w:
            term = nc_mul(term, e0_img if ch == "0" else e1_img, maxw)
        out = nc_add(out, term, 1, maxw)
    return out


def nc_exp_sym(x: dict, maxw: int = 3) -> dict:
    res = {"": sp.Integer(1)}
    cur = {"": sp.Integer(1)}
    for k in range(1, maxw + 1):
        cur = nc_mul(cur, x, maxw)
        res = nc_add(res, cur, sp.Rational(1, ifact(k)), maxw)
    return res


def build_conv_decomp(n: int):
    ws = all_words(n)
    idx = {w: i for i, w in enumerate(ws)}
    labels = []
    cols = []
    for m in range(n + 1):
        for v in conv_words(m):
            for p in range(n - m + 1):
                q = n - m - p
                labels.append((v, p, q))
                d = sh_dict(sh_dict({"0" * p: 1}, {"1" * q: 1}), {v: 1})
                col = [QQ(0)] * len(ws)
                for ww, c in d.items():
                    col[idx[ww]] = QQ(int(c))
                cols.append(col)
    require(len(labels) == len(ws), f"conv basis count mismatch at n={n}")
    mat = DomainMatrix(cols, (len(ws), len(ws)), QQ).transpose()
    return ws, labels, mat.inv().to_dok()


def decomp_sym(d: dict, dec) -> dict:
    ws, labels, dok = dec
    out: dict = {}
    for (r, c), val in dok.items():
        w = ws[c]
        cw = d.get(w, 0)
        if cw != 0:
            out[labels[r]] = out.get(labels[r], 0) + sp.Rational(
                int(val.numerator), int(val.denominator)
            ) * cw
    return {k: sp.cancel(v) for k, v in out.items() if sp.cancel(v) != 0}


def decomp_frac(d: dict, dec) -> dict:
    ws, labels, dok = dec
    out: dict = {}
    for (r, c), val in dok.items():
        w = ws[c]
        cw = d.get(w, 0)
        if cw != 0:
            out[labels[r]] = out.get(labels[r], 0) + Fraction(
                int(val.numerator), int(val.denominator)
            ) * cw
    return {k: v for k, v in out.items() if v != 0}


# ---------------------------------------------------------------------------
# Checks 1-5: k = 1 exact symbolic verification
# ---------------------------------------------------------------------------

def run_checks_1_to_5() -> None:
    s, t, pi, z3, cs, ct = sp.symbols("s t pi z3 cs ct")
    u = -s - t
    cu_e = -(cs * ct - 1) / (cs + ct)
    kap = 1 / (pi * (cs + ct))
    one = {"": sp.Integer(1)}
    e0 = {"0": sp.Integer(1)}
    e1 = {"1": sp.Integer(1)}
    me01 = {"0": sp.Integer(-1), "1": sp.Integer(-1)}
    w3_list = words_upto(3)

    def d_s(ex):
        return sp.diff(ex, s) - pi * (1 + cs**2) * sp.diff(ex, cs)

    def d_t(ex):
        return sp.diff(ex, t) - pi * (1 + ct**2) * sp.diff(ex, ct)

    def z_of(a, b):
        c = nc_comm(a, b)
        return nc_add(nc_add(one, c, -pi**2 / 6), nc_comm(c, nc_add(a, b)), z3)

    def w_of(a, b):
        c = nc_comm(a, b)
        return nc_add(one, nc_comm(c, nc_add(a, b)), 2 * z3)

    # --- Check 1: KLT kernel and monodromy matrices ---
    require(sp.cancel(cs * ct + ct * cu_e + cu_e * cs - 1) == 0, "cot identity")
    z01, z10 = z_of(e0, e1), z_of(e1, e0)
    require(sp.expand(z01["01"]) == -pi**2 / 6, "Z_01")
    require(sp.expand(z01["001"]) == -z3 and sp.expand(z01["011"]) == z3, "Z_001/011")
    zz = {w: sp.expand(v) for w, v in nc_mul(z01, z10).items() if sp.expand(v) != 0}
    require(zz == one, "Z(e0,e1) Z(e1,e0) = 1")
    ww = {w: sp.expand(v) for w, v in nc_mul(w_of(e0, e1), w_of(e1, e0)).items() if sp.expand(v) != 0}
    require(ww == one, "W(e0,e1) W(e1,e0) = 1")

    def trans_1mz(g):
        return nc_mul(nc_subst(g, e1, e0), w_of(e0, e1))

    def trans_zzm1(g):
        return nc_subst(g, e0, me01)

    def trans_invz(g):
        return nc_mul(nc_mul(nc_subst(g, me01, e1), w_of(e1, me01)), w_of(e0, e1))

    lsym = {w: sp.Symbol(f"L_{w or 'e'}") for w in w3_list}
    for nm, tr in [("1-z", trans_1mz), ("z/(z-1)", trans_zzm1), ("1/z", trans_invz)]:
        t1 = {w: sp.expand(v) for w, v in tr(lsym).items()}
        t2 = {w: sp.expand(v.subs({lsym[k]: t1[k] for k in w3_list}, simultaneous=True)) for w, v in t1.items()}
        require(all(t2[w] == lsym[w] for w in w3_list), f"{nm} involution")

    def cot_series(c, ch):
        return {
            "": c,
            ch: -pi * (1 + c**2),
            ch * 2: pi**2 * c * (1 + c**2),
            ch * 3: -pi**3 * (1 + c**2) * (1 + 3 * c**2) / 3,
        }

    k_inv = {
        w: sp.cancel(pi * v)
        for w, v in nc_add(cot_series(cs, "0"), nc_mul(nc_mul(z10, cot_series(ct, "1")), z01)).items()
    }
    k_ser = nc_inv_sym(k_inv)
    k_norm = {w: sp.cancel(v / kap) for w, v in k_ser.items()}
    require(sp.cancel(k_ser["0"] - d_s(kap)) == 0, "K_0 = d_s kappa")
    require(sp.cancel(k_ser["1"] - d_t(kap)) == 0, "K_1 = d_t kappa")
    require(sp.cancel(k_ser["01"] - d_s(d_t(kap)) / 2) == 0, "K_01 = (1/2) d_s d_t kappa")
    # Check K['001'] against 2504.19973 Eq. (3.22):
    # pi^2 (2 cos^2(pi(s+t)) - cos(2 pi s) - cos(2 pi t)) / (4 sin^4(pi(s+t)))
    # Using cos^2(s+t)/sin^2(s+t) = cu^2, 1/sin^2(s+t) = 1+cu^2,
    # cos(2s) = (cs^2-1)/(cs^2+1), cos(2t) = (ct^2-1)/(ct^2+1):
    k001_lit = pi**2 * (
        2 * cu_e**2 * (1 + cu_e**2)
        - (1 + cu_e**2)**2 * ((cs**2 - 1) / (cs**2 + 1) + (ct**2 - 1) / (ct**2 + 1))
    ) / 4
    require(sp.cancel(k_ser["001"] - k001_lit) == 0, "K_001 vs 2504.19973 Eq. (3.22)")

    # Exact noncommutative identity AB - A^{-1}B^{-1}
    na, nb, nai, nbi = sp.symbols("na nb nai nbi", commutative=False)
    nc_id = sp.expand(
        (na + nai) * (nb - nbi) + (na - nai) * (nb + nbi) - 2 * (na * nb - nai * nbi)
    )
    require(nc_id == 0, "noncommutative AB - A^{-1}B^{-1} identity")

    # Normalized monodromy matrices: M_X = r_X * MX_norm, M_Yt = r_Y * MYt_norm
    sin0_norm = {"": sp.Integer(1), "0": pi * cs, "00": -pi**2 / 2, "000": -pi**3 * cs / 6}
    sin1_norm = {
        w: sp.cancel(v)
        for w, v in nc_mul(
            nc_mul(z10, {"": sp.Integer(1), "1": pi * ct, "11": -pi**2 / 2, "111": -pi**3 * ct / 6}),
            z01,
        ).items()
    }
    mx_norm = {w: sp.cancel(v) for w, v in nc_mul(k_norm, nc_inv_sym(sin0_norm)).items()}
    myt_norm = {w: sp.cancel(v) for w, v in nc_mul(k_norm, nc_inv_sym(sin1_norm)).items()}

    # Verify 1 - M_X A^{+-1} - M_Yt B^{-+1} = 0 directly in (cs, ct):
    # r_X * e^{+- i pi s} = (cs +- i) / (cs + ct), r_Y * e^{-+ i pi t} = (ct -+ i) / (cs + ct).
    for sgn in (1, -1):
        ea = nc_exp_sym({"0": sgn * sp.I * pi})
        eb = nc_mul(nc_mul(z10, nc_exp_sym({"1": -sgn * sp.I * pi})), z01)
        term_x = nc_mul(mx_norm, ea)
        term_y = nc_mul(myt_norm, eb)
        fx = (cs + sgn * sp.I) / (cs + ct)
        fy = (ct - sgn * sp.I) / (cs + ct)
        for w in w3_list:
            lhs = (1 if w == "" else 0) - fx * term_x.get(w, 0) - fy * term_y.get(w, 0)
            require(sp.cancel(lhs) == 0, f"monodromy eq sgn={sgn} word={w}")

    require(sp.cancel(mx_norm["0"] - pi * cu_e) == 0, "MX_norm[0]")
    require(sp.cancel(mx_norm["1"] - pi * (ct + cu_e)) == 0, "MX_norm[1]")
    require(sp.cancel(myt_norm["0"] - pi * (cs + cu_e)) == 0, "MYt_norm[0]")
    require(sp.cancel(myt_norm["1"] - pi * cu_e) == 0, "MYt_norm[1]")
    m_mon = pi * sp.Matrix([[cu_e, ct + cu_e], [cs + cu_e, cu_e]])
    require(sp.cancel(m_mon.det() + pi**2) == 0, "det(M_mon) = -pi^2")
    print("[PASS] Check 1: KLT kernel, K_001, involutions, and monodromy matrices (wt <= 3).")

    # --- Check 2: k = 1 IBP reductions, all-KK canonical forms, cross-checks ---
    isym = {w: sp.Symbol(f"I_{w or 'e'}") for w in w3_list}
    i_canon = {isym["10"]: isym["01"], isym["100"]: isym["001"], isym["110"]: isym["011"]}
    indep_i = [isym[w] for w in w3_list if w not in ("10", "100", "110")]
    igen = {w: isym[w].subs(i_canon) for w in w3_list}

    inv_st = nc_inv_sym({"": s + t, "0": sp.Integer(1), "1": sp.Integer(1)})
    se0 = {"": s, "0": sp.Integer(1)}
    te1 = {"": t, "1": sp.Integer(1)}
    us_l, us_r = nc_mul(inv_st, se0), nc_mul(se0, inv_st)
    ut_l, ut_r = nc_mul(inv_st, te1), nc_mul(te1, inv_st)
    i_st = igen
    i_ut = trans_invz(nc_mul(nc_mul(us_l, igen), us_r))
    i_su = trans_zzm1(nc_mul(nc_mul(ut_l, igen), ut_r))

    def i_coeffs(expr) -> dict:
        ex = sp.expand(expr)
        out = {}
        rem = ex
        for sym in indep_i:
            c = sp.cancel(ex.coeff(sym))
            if c != 0:
                out[sym] = c
            rem = rem.subs(sym, 0)
        require(sp.cancel(rem) == 0, "unexpected non-I remainder")
        return out

    def b_ah_form(sa, ta, i_here, rs, ra):
        i_1m = trans_1mz(i_here)
        ls_ = lambda w: 2 * (i_here[w] + i_1m[w])
        la_ = lambda w: 2 * (i_here[w] - i_1m[w])
        return (
            rs[0] * ls_("000") + rs[1] * ls_("001") + rs[2] * ls_("010") + rs[3] * z3 * i_here[""]
            + ra[0] * la_("000") + ra[1] * la_("001") + ra[2] * la_("010")
        )

    cap_s, cap_t, cap_u = -s, -t, -u
    r = sp.Rational

    def b_ah1(sa, ta, ih):
        fac = (sa - ta) / (sa + ta)
        return b_ah_form(sa, ta, ih, [r(-1, 6), 0, r(-1, 4), 2], [fac * r(-1, 6), fac * r(1, 3), fac * r(1, 6)])

    a_vs1_ah = b_ah1(cap_s, cap_t, i_st) + b_ah1(cap_u, cap_t, i_ut) + b_ah1(cap_s, cap_u, i_su)

    # 2306.12786 Eqs. (4.16)-(4.17) ambiguities vanish
    def b_amb1(sa, ta, ih):
        return b_ah_form(sa, ta, ih, [0, 0, 0, (sa**2 + 4 * sa * ta + ta**2) / (sa + ta)**2], [0, 0, 0])

    def b_amb2(sa, ta, ih):
        d = (sa + ta)**2
        fac = (sa - ta) / (sa + ta)
        return b_ah_form(
            sa, ta, ih,
            [-(5 * sa**2 + 8 * sa * ta + 5 * ta**2) / (12 * d), (sa**2 + sa * ta + ta**2) / (3 * d),
             -(5 * sa**2 + 8 * sa * ta + 5 * ta**2) / (12 * d), (2 * sa**2 + 2 * ta**2) / d],
            [fac * r(-5, 12), fac * r(1, 3), fac * r(1, 4)],
        )

    require(i_coeffs(b_amb1(cap_s, cap_t, i_st) + b_amb1(cap_u, cap_t, i_ut) + b_amb1(cap_s, cap_u, i_su)) == {}, "amb1")
    require(i_coeffs(b_amb2(cap_s, cap_t, i_st) + b_amb2(cap_u, cap_t, i_ut) + b_amb2(cap_s, cap_u, i_su)) == {}, "amb2")

    # 2305.03593 Eq. (42) matches 2306.12786 Eq. (4.20)
    def b_ahs(sa, ta, ih):
        r0 = lambda x, y: -2 * x / (3 * (x + y))
        r1 = lambda x, y: -(x + 5 * y) / (6 * (x + y))
        r2 = lambda x, y: 2 * (x - y) / (3 * (x + y))
        return (
            r0(sa, ta) * ih["000"] + r0(ta, sa) * ih["111"]
            + r1(sa, ta) * ih["010"] + r1(ta, sa) * ih["101"]
            + r2(sa, ta) * ih["001"] + r2(ta, sa) * ih["110"]
        )

    a_vs1_ahs = b_ahs(cap_s, cap_t, i_st) + b_ahs(cap_u, cap_t, i_ut) + b_ahs(cap_s, cap_u, i_su)
    require(i_coeffs(a_vs1_ahs - a_vs1_ah) == {}, "2305.03593 vs 2306.12786")

    # 2503.01964 Eqs. (13)-(14) all-KK AdS VS
    sig, ds_k, dt_k = sp.symbols("sig ds_k dt_k")
    du_k = -ds_k - dt_k
    ns_e = ds_k + (sig - 4) / 3
    nt_e = dt_k + (sig - 4) / 3
    nu_e = du_k + (sig - 4) / 3

    def b_wwy(sa, ta, ua, nsa, nta, nua, ih):
        ls000 = ih["000"] + ih["111"]
        ls001 = ih["001"] + ih["011"] + ih["100"] + ih["110"] - 4 * z3 * ih[""]
        ls010 = ih["010"] + ih["101"] + 4 * z3 * ih[""]
        la000 = ih["000"] - ih["111"]
        la001 = ih["001"] - ih["011"] + ih["100"] - ih["110"] + 4 * z3 * ih[""]
        la010 = ih["010"] - ih["101"] - 4 * z3 * ih[""]
        rr1 = ((nsa - nta) * (sa - ta) + 2 * ua) / (12 * (sa + ta))
        rr2 = r(1, 2) / (sig - 2)
        rr3 = (nsa * sa + nta * ta + nua * ua) / (12 * (sa + ta))
        rr4 = (nsa - nta) / 12
        rr5 = (nsa * sa - nta * ta + (nua + 2) * (ta - sa)) / (12 * (sa + ta))
        return (sig - 2) * (
            ls000 * rr1 + (-ls010 + 4 * z3 * ih[""]) * rr2
            + (ls000 - ls001 - ls010) * rr3 + la000 * rr4
            + (la000 - la001 - la010) * rr5
        )

    a_vs1_kk = (
        b_wwy(cap_s, cap_t, cap_u, ns_e, nt_e, nu_e, i_st)
        + b_wwy(cap_u, cap_t, cap_s, nu_e, nt_e, ns_e, i_ut)
        + b_wwy(cap_s, cap_u, cap_t, ns_e, nu_e, nt_e, i_su)
    )
    require(i_coeffs(a_vs1_kk.subs({sig: 4, ds_k: 0, dt_k: 0}) - a_vs1_ah) == {}, "WWY(2222) vs AH")

    # 2308.03683 Eq. (3.19) <22pp> matches WWY(sig=p+2, ns=p-2, nt=nu=0)
    pk = sp.Symbol("pk")

    def b_fhs1(sa, ta, ih):
        fac = pk**2 * (sa - ta) / (24 * (sa + ta))
        return b_ah_form(
            sa, ta, ih,
            [-pk**2 / 24, 2 * (pk - 2) * pk / 24, (pk**2 - 2 * pk - 6) / 24, sp.Integer(2)],
            [-fac, 2 * fac, fac],
        )

    def b_fhs2(sa, ta, ih):
        fac = pk * (pk - 2) / (24 * (sa + ta))
        return b_ah_form(
            sa, ta, ih,
            [fac * 3 * sa, fac * (-2 * (2 * sa + ta)), fac * (-2 * sa - ta), 0],
            [fac * 3 * sa, fac * (-2 * (2 * sa - ta)), fac * (-2 * sa + ta)],
        )

    a_vs1_fhs = (
        b_fhs1(cap_s, cap_t, i_st) + b_fhs1(cap_s, cap_u, i_su) + b_fhs1(cap_u, cap_t, i_ut)
        + b_fhs2(cap_s, cap_t, i_st) + b_fhs2(cap_s, cap_u, i_su)
    )
    wwy_22pp = a_vs1_kk.subs({sig: pk + 2, ds_k: r(2, 3) * (pk - 2), dt_k: r(-1, 3) * (pk - 2)})
    require(i_coeffs(wwy_22pp - a_vs1_fhs) == {}, "WWY(22pp) vs FHS Eq. (3.19)")

    # Verify exact canonical G_cl_KK and differential-operator decomposition
    def g_cl_coeffs(sv, dsv, dtv):
        return {
            "": (-sv + 1 + (sv - 2) * (dsv + dtv)) / (s + t) + 2 * s**2 * z3,
            "0": -(3 * (sv - 2) * dsv * (s + t) - 4 * sv * t + 6 * s + 2 * t) / (6 * (s + t)),
            "1": -(3 * (sv - 2) * dtv * (s + t) - 4 * sv * s + 6 * t + 2 * s) / (6 * (s + t)),
            "00": s * (sv * (s + t) + s + 4 * t) / (3 * (s + t)),
            "01": -(2 * sv * (s + t)**2 - s**2 + 4 * s * t - t**2) / (3 * (s + t)),
            "11": t * (sv * (s + t) + 4 * s + t) / (3 * (s + t)),
            "000": s**2, "001": -s**2, "010": -s * (s + t),
            "011": -t**2, "101": -t * (s + t), "111": t**2,
        }

    g_cl_expr = sum(v * isym[w] for w, v in g_cl_coeffs(sig, ds_k, dt_k).items())
    require(i_coeffs(a_vs1_kk * (s + t)**2 - g_cl_expr) == {}, "canonical G_cl_KK")

    def d2_op(fn):
        return s * sp.diff(fn, s, 2) - 2 * (s + t) * sp.diff(fn, s, t) + t * sp.diff(fn, t, 2)

    ie_f = sp.Function("Ie")(s, t)
    a0_cl_f = ie_f / (s + t)**2
    l_cl_a0 = (
        (s * t * (a0_cl_f.diff(s, 2) + a0_cl_f.diff(t, 2))
         + (s**2 + t**2) * a0_cl_f.diff(s, t) - 2 * a0_cl_f) / (2 * (s + t))
        + (sig + 1) / 6 * d2_op(a0_cl_f)
        - (sig - 2) / 2 * (ds_k * a0_cl_f.diff(s) + dt_k * a0_cl_f.diff(t))
    )
    l_cl_in_i = sp.expand((s + t)**2 * l_cl_a0).xreplace({
        ie_f.diff(s, 2): 2 * isym["00"],
        ie_f.diff(t, 2): 2 * isym["11"],
        ie_f.diff(s, t): 2 * isym["01"],
        ie_f.diff(s): isym["0"],
        ie_f.diff(t): isym["1"],
        ie_f: isym[""],
    })
    w3_i = (
        s**2 * isym["000"] - s**2 * isym["001"] - s * (s + t) * isym["010"]
        - t**2 * isym["011"] - t * (s + t) * isym["101"] + t**2 * isym["111"]
        + 2 * s**2 * z3 * isym[""]
    )
    require(i_coeffs(g_cl_expr - (w3_i + l_cl_in_i)) == {}, "A_VS^(1) canonical diff-op form")

    # Exact S = 1 pole of A_VS^(1)(2222) from z -> 0 expansion of G_cl / (s+t)^2
    # At S = 1 + eps (s = -1 - eps), int_0^{r0} (2 rho d rho) rho^{2s-2} * |z|^2 * (log^p |z|^2)/p!
    #   = -1 / eps^{p+1} + reg (since int_0^{r0} 2 rho^{-2 eps - 1} log^p(rho^2)/p! d rho = -1/eps^{p+1}).
    # Expand |1-z|^{2t-2} * cL_w(z) to the z^1 zb^1 coefficient (in powers of L = log|z|^2):
    # (1-z)^{t-1} = 1 - (t-1) z + ..., L_1(z) = -z + ..., L_01(z) = -z + ..., L_001(z) = -z + ...,
    # L_10(z) = L_0 L_1 - L_01 = z(1 - log z) + ..., L_010 = L_0 L_01 - 2 L_001 = z(2 - log z) + ...,
    # L_100 = (1/2) L_0^2 L_1 - L_0 L_01 + L_001 = z(-1 + log z - (1/2) log^2 z) + ...
    # L_11, L_011, L_101, L_110, L_111 are O(z^2).
    z, zb, lz, lzb = sp.symbols("z zb lz lzb")
    l_z = {
        "": 1, "0": lz, "1": -z, "00": lz**2 / 2, "11": 0,
        "01": -z, "10": z * (1 - lz),
        "000": lz**3 / 6, "111": 0, "001": -z, "010": z * (2 - lz),
        "100": z * (-1 + lz - lz**2 / 2), "011": 0, "101": 0, "110": 0,
    }
    l_zb = {w: sp.sympify(v).subs({z: zb, lz: lzb}) for w, v in l_z.items()}
    kn_1 = (1 - (t - 1) * z) * (1 - (t - 1) * zb)
    eps = sp.Symbol("eps")
    ll = sp.Symbol("ll")
    gc2222 = g_cl_coeffs(4, 0, 0)
    pole_expr = sp.Integer(0)
    for w, cw in gc2222.items():
        cl_w = sum(l_z[w[:i]] * l_zb[w[i:][::-1]] for i in range(len(w) + 1))
        zzb = sp.expand(kn_1 * cl_w).coeff(z, 1).coeff(zb, 1)
        zzb_l = sp.expand(zzb.subs(lzb, ll - lz))
        require(not zzb_l.has(lz), f"single-valuedness at z=0 failed for {w}")
        poly_l = sp.Poly(zzb_l, ll)
        iw_pole = sum(poly_l.nth(p) * (-ifact(p)) / eps**(p + 1) for p in range(4))
        pole_expr += (cw / (s + t)**2).subs(s, -1 - eps) * iw_pole
    pole_ser = sp.series(pole_expr, eps, 0, 0).removeO()
    pole_exp = -1 / eps**4 + r(2, 3) / eps**3 + r(2, 3) / eps**2 - (2 * z3 - 1) / eps
    require(sp.cancel(pole_ser - pole_exp) == 0, f"S=1 pole mismatch: {pole_ser}")

    # Open string k = 1: 2508.14968 Eqs. (4.7)-(4.11), 2404.16084 Eq. (1.6),
    # 2403.13877 Eq. (1.9), and 2509.02719 Appendix C
    jsym = {w: sp.Symbol(f"J_{w or 'e'}") for w in w3_list}

    def j_coeffs(expr) -> dict:
        ex = sp.expand(expr)
        out = {}
        rem = ex
        for w in w3_list:
            sym = jsym[w]
            c = sp.cancel(ex.coeff(sym))
            if c != 0:
                out[w] = c
            rem = rem.subs(sym, 0)
        require(sp.cancel(rem) == 0, "unexpected non-J remainder")
        return out

    cl_diag = {
        w: sum(m * jsym[ww] for ww, m in diag_top_dict({w: 1}).items())
        for w in w3_list
    }
    i1m_gen = trans_1mz(igen)
    lp = lambda w: igen[w] + i1m_gen[w]
    lm = lambda w: igen[w] - i1m_gen[w]
    cap_ns, cap_nt = ds_k - r(1, 3), dt_k - r(1, 3)
    g_op_wang = (
        (cap_s**2 + cap_t**2) / 4 * lp("000") - (cap_s + cap_t)**2 / 4 * lp("010")
        - (cap_s**2 + cap_t**2) / 4 * lp("011") + 2 * (cap_s**2 + cap_s * cap_t + cap_t**2) * z3 * isym[""]
        + (cap_s**2 - cap_t**2) / 4 * lm("000") + (cap_t**2 - cap_s**2) / 4 * lm("010")
        + (cap_s**2 - cap_t**2) / 4 * lm("011")
        + (-(cap_s**2 + 8 * cap_s * cap_t + cap_t**2) / (12 * (cap_s + cap_t)) - sig * (cap_s + cap_t) / 6) * lp("00")
        + (sig * (cap_s + cap_t) / 3 - (cap_s**2 - 4 * cap_s * cap_t + cap_t**2) / (12 * (cap_s + cap_t))) * lp("01")
        - (2 * sig + 1) * (cap_s - cap_t) / 12 * lm("00")
        + (5 - 6 * (sig - 3) * (cap_ns + cap_nt)) / 12 * lp("0")
        + (-(sig - 3) * (cap_ns - cap_nt) / 2 - (4 * sig - 1) * (cap_s - cap_t) / (12 * (cap_s + cap_t))) * lm("0")
        + (r(5, 3) - 2 * (sig - 3) * (cap_ns + cap_nt)) / (cap_s + cap_t) * isym[""]
    )
    g_op_ah24 = (
        (cap_s**2 + cap_t**2) / 4 * (lp("000") - lp("001"))
        - (cap_s + cap_t)**2 / 4 * (lp("010") - 4 * z3 * isym[""])
        - (3 * cap_s**2 + 8 * cap_s * cap_t + 3 * cap_t**2) / (4 * (cap_s + cap_t)) * lp("00")
        + (5 * cap_s**2 + 12 * cap_s * cap_t + 5 * cap_t**2) / (4 * (cap_s + cap_t)) * lp("01")
        + r(3, 4) * lp("0") + 3 / (cap_s + cap_t) * isym[""]
        + (cap_s - cap_t) / 4 * (
            (cap_s + cap_t) * (lm("000") - lm("001") - lm("010"))
            - 3 * lm("00") - 5 * lm("0") / (cap_s + cap_t)
        )
    )
    require(i_coeffs(g_op_wang.subs({sig: 4, ds_k: 0, dt_k: 0}) - g_op_ah24) == {}, "Wang(2222) vs 2404.16084 Eq. (1.6)")

    # 2403.13877 Eq. (1.9) via L(e1, e0; 1-x) = L(e0, e1; x) Z(e1, e0):
    # Li_2(x) = -L_01(x), Li_3(x) = -L_001(x), Li_2(1-x) = -L_01(1-x), Li_3(1-x) = -L_001(1-x).
    j_1m = nc_mul(nc_subst(jsym, e1, e0), z01)  # L(e0,e1; 1-x) = L(e1,e0; x) Z(e0,e1)
    # log(1-x) * Li_2(1-x) = -L_0(1-x) L_01(1-x) = -(2 L_001(1-x) + L_010(1-x))
    z2 = pi**2 / 6
    g_op_li = (
        (3 * jsym[""] + (4 * cap_t - cap_s) * jsym["0"] + (4 * cap_s - cap_t) * jsym["1"]
         - cap_s * (3 * cap_s + 4 * cap_t) * 2 * jsym["00"]
         - cap_t * (3 * cap_t + 4 * cap_s) * 2 * jsym["11"]
         + (5 * cap_s**2 + 12 * cap_s * cap_t + 5 * cap_t**2) * (z2 * jsym[""] + jsym["01"] + j_1m["01"]))
        / (cap_s + cap_t)
        + z3 * (cap_s + cap_t)**2 * jsym[""]
        + cap_t * (2 * cap_s + cap_t) * (-(2 * j_1m["001"] + j_1m["010"]) + j_1m["001"])
        + cap_s**2 * (4 * jsym["000"] - 2 * (jsym["001"] + jsym["010"] + jsym["100"]))
        + cap_s * (2 * cap_t + cap_s) * (-(2 * jsym["001"] + jsym["010"]) + jsym["001"])
        + cap_t**2 * (4 * jsym["111"] - 2 * (jsym["011"] + jsym["101"] + jsym["110"]))
    )
    g_op_ah24_j = g_op_ah24.subs({isym[w]: cl_diag[w] for w in w3_list})
    require(j_coeffs(g_op_li - g_op_ah24_j) == {}, "2403.13877 Eq. (1.9) vs 2404.16084 Eq. (1.6)")

    def g_op_coeffs(a, b, sv, dsv, dtv):
        nsa, nta = dsv - r(1, 3), dtv - r(1, 3)
        return {
            "": (6 * nsa * (sv - 3) + 6 * nta * (sv - 3) - 5) / (3 * (a + b)) + a**2 * z3,
            "0": -(a * (6 * nsa * (sv - 3) + 2 * sv - 3) + 2 * b * (3 * nsa * (sv - 3) - sv - 1)) / (3 * (a + b)),
            "1": -(2 * a * (3 * nta * (sv - 3) - sv - 1) + b * (6 * nta * (sv - 3) + 2 * sv - 3)) / (3 * (a + b)),
            "01": -(a + b) * (4 * sv / sp.Integer(3) - (a**2 - 4 * a * b + b**2) / (3 * (a + b)**2)),
            "10": -(a + b) * (4 * sv / sp.Integer(3) - (a**2 - 4 * a * b + b**2) / (3 * (a + b)**2)),
            "00": 2 * a * (2 * sv * (a + b) + a + 4 * b) / (3 * (a + b)),
            "11": 2 * b * (2 * sv * (a + b) + 4 * a + b) / (3 * (a + b)),
            "001": -a * (3 * a + 2 * b), "010": -a * (3 * a + 2 * b),
            "100": -2 * a**2, "000": 4 * a**2,
            "101": -b * (2 * a + 3 * b), "110": -b * (2 * a + 3 * b),
            "011": -2 * b**2, "111": 4 * b**2,
        }

    def a_ven1_on(a, b, sv, dsv, dtv, jd):
        gc = g_op_coeffs(a, b, sv, dsv, dtv)
        return -sum(c * jd.get(w, 0) for w, c in gc.items()) / (a + b)

    g_op_wang_j = g_op_wang.subs({isym[w]: cl_diag[w] for w in w3_list})
    require(j_coeffs(-g_op_wang_j / (s + t) - a_ven1_on(s, t, sig, ds_k, dt_k, jsym)) == {},
            "Wang(2508.14968) vs 2509.02719 App. C")

    # Canonical diff-op decomposition of A_Ven^(1)(KK)
    je_f = sp.Function("Je")(s, t)
    a0_op_f = -je_f / (s + t)
    l_op_a0 = (
        (s * t * (a0_op_f.diff(s, 2) + a0_op_f.diff(t, 2))
         + (s**2 + t**2) * a0_op_f.diff(s, t)
         - t * a0_op_f.diff(s) - s * a0_op_f.diff(t)) / (s + t)
        + (2 * sig + 1) / 3 * d2_op(a0_op_f)
        - 2 * (sig - 3) * (ds_k * a0_op_f.diff(s) + dt_k * a0_op_f.diff(t))
    )
    l_op_in_j = sp.expand(-(s + t) * l_op_a0).xreplace({
        je_f.diff(s, 2): 2 * jsym["00"],
        je_f.diff(t, 2): 2 * jsym["11"],
        je_f.diff(s, t): jsym["01"] + jsym["10"],
        je_f.diff(s): jsym["0"],
        je_f.diff(t): jsym["1"],
        je_f: jsym[""],
    })
    w3_half_j = (w3_i / 2).subs({isym[w]: cl_diag[w] for w in w3_list})
    require(j_coeffs(g_op_wang_j - (w3_half_j + l_op_in_j)) == {}, "A_Ven^(1) canonical diff-op form")

    # S_3-invariance of D_2, D_1, and V = a_1 d_s - a_2 d_t (using D_s, D_t, D_u)
    a1, a2 = s * (s + 2 * t), t * (2 * s + t)
    require(sp.expand(a1.diff(s) - a2.diff(t)) == 0, "div V = 0")
    require(sp.expand(a1 * (s * t * u).diff(s) - a2 * (s * t * u).diff(t)) == 0, "V(stu) = 0")
    require(sp.expand(a1 - (-(s * t * u).diff(t))) == 0 and sp.expand(-a2 - (s * t * u).diff(s)) == 0,
            "V Hamiltonian of stu")
    # D_2 = -(s D_s^2 + t D_t^2 + u D_u^2) and explicit chain rule on (s, t) -> (s, -s-t)
    ff = sp.Function("ff")(s, t)
    ds_op = lambda g: g.diff(t)
    dt_op = lambda g: -g.diff(s)
    du_op = lambda g: g.diff(s) - g.diff(t)
    require(sp.expand(d2_op(ff) + s * ds_op(ds_op(ff)) + t * dt_op(dt_op(ff)) + u * du_op(du_op(ff))) == 0,
            "D_2 = -sum a D_a^2")
    g1, g2, g11, g12, g22 = sp.symbols("g1 g2 g11 g12 g22")
    # Under (s, t) -> (s, -s-t): h_s = g1 - g2, h_t = -g2, h_ss = g11 - 2 g12 + g22, h_st = -g12 + g22, h_tt = g22
    require(sp.expand(
        s * (g11 - 2 * g12 + g22) - 2 * (s + t) * (-g12 + g22) + t * g22
        - (s * g11 - 2 * (s + u) * g12 + u * g22)
    ) == 0, "D_2 (t <-> u) invariance")
    require(sp.expand(ds_k * (g1 - g2) + dt_k * (-g2) - (ds_k * g1 + du_k * g2)) == 0,
            "D_1 (t <-> u) invariance")

    # All-KK monodromy identities for A_Ven^(1)
    lhs_su = a_ven1_on(s, u, sig, ds_k, du_k, nc_subst(nc_mul(ut_l, jsym), e0, me01))
    lhs_tu = a_ven1_on(t, u, sig, dt_k, du_k, nc_subst(nc_mul(nc_mul(us_l, jsym), z10), me01, e0))
    rhs_st = -a_ven1_on(s, t, sig, ds_k, dt_k, jsym)
    require(j_coeffs(lhs_su - rhs_st) == {}, "all-KK monodromy SU")
    require(j_coeffs(lhs_tu - rhs_st) == {}, "all-KK monodromy TU")

    # Low-energy KK cross-checks: 2503.01964 Eq. (8), 2308.03683 Eq. (2.9), 2508.14968 Eq. (5.5)
    a0_cl_le = -1 / (s * t * u)
    dkk_cl = -(sig - 2) / 2 * (ds_k * a0_cl_le.diff(s) + dt_k * a0_cl_le.diff(t)) + (sig - 4) / 6 * d2_op(a0_cl_le)
    sga = (2 - sig) / (6 * cap_s**2 * cap_t**2 * cap_u**2) * (
        3 * (ns_e * cap_s**2 + nt_e * cap_t**2 + nu_e * cap_u**2)
        - (sig - 5) * (cap_s**2 + cap_t**2 + cap_u**2)
    )
    require(sp.cancel(dkk_cl - (sga - sga.subs({sig: 4, ds_k: 0, dt_k: 0}))) == 0, "SGA KK")
    fhs_sga = -pk / 6 * (pk * cap_s**2 + 2 * (pk - 3) * cap_t * cap_u) / (cap_s * cap_t * cap_u)**2
    require(sp.cancel(sga.subs({sig: pk + 2, ds_k: r(2, 3) * (pk - 2), dt_k: r(-1, 3) * (pk - 2)}) - fhs_sga) == 0,
            "FHS SUGRA^(1)")
    # A_Ven^(0) = -1/(st) + z2 - z3(s+t) + (z4/4)(4 s^2 + s t + 4 t^2) + O(eps^3)
    # Verify via log Gamma(1+x) = -gamma x + sum_{k>=2} (-1)^k zeta(k) x^k / k (with z4 = pi^4/90, z2^2 = 5 z4 / 2)
    z4 = pi**4 / 90
    lg_diff = (
        z2 / 2 * (s**2 + t**2 - (s + t)**2) * eps**2
        - z3 / 3 * (s**3 + t**3 - (s + t)**3) * eps**3
        + z4 / 4 * (s**4 + t**4 - (s + t)**4) * eps**4
    )
    a0_op_ser = sp.series(-sp.exp(lg_diff) / (eps**2 * s * t), eps, 0, 3).removeO()
    require(sp.cancel(a0_op_ser.coeff(eps, 0) - z2) == 0, "A_Ven0 eps^0")
    require(sp.cancel(a0_op_ser.coeff(eps, 1) + z3 * (s + t)) == 0, "A_Ven0 eps^1")
    require(sp.cancel(a0_op_ser.coeff(eps, 2) - z4 * (4 * s**2 + s * t + 4 * t**2) / 4) == 0, "A_Ven0 eps^2")
    a0_op_le = a0_op_ser.subs(eps, 1)
    dkk_op = -2 * (sig - 3) * (ds_k * a0_op_le.diff(s) + dt_k * a0_op_le.diff(t)) + r(2, 3) * (sig - 4) * d2_op(a0_op_le)
    wang_le = (
        2 * (sig - 3) * (3 * ns_e - sig + 4) / (3 * cap_s**2 * cap_t)
        + 2 * (sig - 3) * (3 * nt_e - sig + 4) / (3 * cap_s * cap_t**2)
        + r(2, 3) * (sig - 3) * (3 * ns_e + 3 * nt_e - 2 * sig + 8) * z3
        + (r(1, 2) * (8 * ns_e * (sig - 3) + nt_e * (sig - 3) + sig * (19 - 3 * sig) - 43) * cap_s
           + r(1, 2) * (ns_e * (sig - 3) + 8 * nt_e * (sig - 3) + sig * (19 - 3 * sig) - 43) * cap_t) * z4
    )
    require(sp.cancel(dkk_op - (wang_le - wang_le.subs({sig: 4, ds_k: 0, dt_k: 0}))) == 0,
            "Wang Eq. (5.5) KK low-energy")
    print("[PASS] Check 2: k=1 IBP reductions, all-KK canonical forms, S=1 pole, and cross-checks.")

    # --- Check 3: Theorem 1 (k = 1 KLT defect and integer-shift invariance) ---
    j01, ds_j01, dt_j01, j001, j011 = sp.symbols("j01 ds_j01 dt_j01 j001 j011")
    jmod = {
        "": 0, "0": 0, "1": 0, "00": 0, "11": 0,
        "01": j01, "10": -j01,
        "000": 0, "111": 0,
        "001": j001, "010": ds_j01 - 2 * j001, "100": -ds_j01 + j001,
        "011": j011, "101": dt_j01 - 2 * j011, "110": -dt_j01 + j011,
    }
    # Verify I_001, I_011 mod F_0 from KLT:
    kj, kjs, kjt = sp.symbols("kj kjs kjt")  # kap*Je, d_s(kap*Je), d_t(kap*Je)

    def i_mod(w):
        res = kj * (jmod[w] + jmod[w[::-1]])
        if len(w) == 3:
            res += (kjs if w[-1] == "0" else kjt) * jmod[w[:-1]]
            res += (kjs if w[0] == "0" else kjt) * jmod[w[1:][::-1]]
        return sp.expand(res)

    require(sp.expand(i_mod("001") - (2 * kj * j001 - kj * ds_j01 - kjs * j01)) == 0, "I_001 mod F_0")
    require(sp.expand(i_mod("011") - (2 * kj * j011 - kj * dt_j01 + kjt * j01)) == 0, "I_011 mod F_0")
    gcl_mod = sum(c * i_mod(w) for w, c in g_cl_coeffs(sig, ds_k, dt_k).items())
    gop_mod = sum(c * jmod[w] for w, c in g_op_coeffs(s, t, sig, ds_k, dt_k).items())
    require(sp.expand(gop_mod - (a1 * (j001 - ds_j01) + a2 * j011)) == 0, "G_op^(1) mod F_0")
    defect_exp = kj * (a1 * ds_j01 - a2 * dt_j01) - (a1 * kjs - a2 * kjt) * j01
    require(sp.expand(gcl_mod - 2 * kj * gop_mod - defect_exp) == 0, "k=1 KLT defect mod F_0")

    # Arbitrary left-shift L = l0 + l1 e0 + l2 e1 + O(2) and right-multiplier R = r0 + r1 e0 + r2 e1 + O(2)
    sa, sb, l0, l1, l2, r0, r1, r2 = sp.symbols("sa sb l0 l1 l2 r0 r1 r2")
    gc_ab = g_op_coeffs(sa, sb, sig, ds_k, dt_k)
    sh_lr = sp.Integer(0)
    for w, cw in gc_ab.items():
        if len(w) == 2:
            sh_lr += cw * l0 * r0 * jmod[w]
        elif len(w) == 3:
            sh_lr += cw * (
                l0 * r0 * jmod[w]
                + r0 * (l1 if w[0] == "0" else l2) * jmod[w[1:]]
                + l0 * (r1 if w[-1] == "0" else r2) * jmod[w[:-1]]
            )
    a1_ab, a2_ab = sa * (sa + 2 * sb), sb * (2 * sa + sb)
    sh_exp = l0 * r0 * (a1_ab * (j001 - ds_j01) + a2_ab * j011) - l0 * (r1 * a1_ab - r2 * a2_ab) * j01
    require(sp.expand(sh_lr - sh_exp) == 0, "k=1 shifted L*J*R mod F_0")
    # In particular for R = 1 (r1 = r2 = 0), J_01 vanishes identically!
    require(sp.expand(sh_lr.subs({r0: 1, r1: 0, r2: 0})).coeff(j01) == 0, "no J_01 in shifted A_u^(1)")
    # Check D_X^(1) = -<G_op | J (MX_norm - 1)> / (s+t) mod F_0 = +(V(r_X)/(r_X (s+t))) J_01
    dx_mod = -sh_lr.subs({sa: s, sb: t, l0: 1, l1: 0, l2: 0, r0: 0, r1: mx_norm["0"], r2: mx_norm["1"]}) / (s + t)
    vrx_over_rx = a1 * pi * cu_e - a2 * pi * (ct + cu_e)
    require(sp.cancel(dx_mod - vrx_over_rx * j01 / (s + t)) == 0, "D_X^(1) mod F_0")
    dy_mod = -sh_lr.subs({sa: s, sb: t, l0: 1, l1: 0, l2: 0, r0: 0, r1: myt_norm["0"], r2: myt_norm["1"]}) / (s + t)
    vry_over_ry = a1 * pi * (cs + cu_e) - a2 * pi * cu_e
    require(sp.cancel(dy_mod - vry_over_ry * j01 / (s + t)) == 0, "D_Y^(1) mod F_0")
    print("[PASS] Check 3: Theorem 1 KLT defect, monodromy defects, and integer-shift invariance.")

    # --- Check 4: Theorem 2 (KK-universality no-go) ---
    kk_rows = []
    for nsv, ntv in [(1, 0), (0, 1), (0, 0)]:
        dsv, dtv = nsv - r(1, 3), ntv - r(1, 3)
        kk_rows.append([-r(3, 2) * dsv, -r(3, 2) * dtv, r(1, 6)])
    require(sp.Matrix(kk_rows).det() == r(3, 8), "det(M_kk) = 3/8")

    x, y = sp.symbols("x y")
    zz_ = -x - y
    f0 = -1 / (x * y * zz_)
    f1 = sp.cancel(x * y * zz_ * f0.diff(x) / f0)
    f2 = sp.cancel(x * y * zz_ * f0.diff(y) / f0)
    f3 = sp.cancel(x * y * zz_ * (x * f0.diff(x, 2) - 2 * (x + y) * f0.diff(x, y) + y * f0.diff(y, 2)) / f0)
    m3 = sp.Matrix([
        [sp.expand(fn).coeff(x**2), sp.expand(fn).coeff(x * y), sp.expand(fn).coeff(y**2)]
        for fn in (f1, f2, f3)
    ])
    require(m3.det() == -6, "det(M_3) = -6")
    r02 = sp.Matrix([[1, 1, 1], [pi * cs, 0, -pi * cu_e], [0, pi * ct, -pi * cu_e]])
    require(sp.cancel(r02.det() - pi**2) == 0, "det(R_02) = pi^2")
    require(sp.cancel(d2_op(-1 / (s * t))) == 0, "D_2(-1/(st)) = 0")
    require(sp.cancel(d2_op(a0_op_le) - pi**4 * (s + t) / 60) == 0, "D_2(A_u^(0)) = pi^4(s+t)/60 + O(eps^2)")

    # Asymmetric case: psi'(s) and psi(s)^2 in L_3 vs R_{3,a}
    ps0, pt0, pu0, ps1, pt1, pu1 = sp.symbols("ps0 pt0 pu0 ps1 pt1 pu1")
    ls_, lt_ = ps0 - pu0, pt0 - pu0
    lss_, lst_, ltt_ = ps1 + pu1, pu1, pt1 + pu1
    d2_lp = sp.expand(s * lss_ - 2 * (s + t) * lst_ + t * ltt_)
    d2_bp = sp.expand(s * ls_**2 - 2 * (s + t) * ls_ * lt_ + t * lt_**2)
    require(d2_lp.coeff(ps1) == s and d2_bp.coeff(ps0**2) == s, "R_{3,a} 1:1 ratio")
    require((2 * d2_lp + 4 * d2_bp).coeff(ps1) == 2 * s and (2 * d2_lp + 4 * d2_bp).coeff(ps0**2) == 4 * s,
            "L_3 2:1 ratio")
    print("[PASS] Check 4: Theorem 2 KK-universality determinants and polygamma ratios.")

    # --- Check 5: Theorem 3 (exact k = 1 bidifferential KLT) and Corollary 3.2 ---
    def to_cot(ex):
        ex = sp.expand(ex).subs({
            sp.cos(sp.pi * s): cs * sp.sin(sp.pi * s),
            sp.cos(sp.pi * t): ct * sp.sin(sp.pi * t),
            sp.cos(sp.pi * s + sp.pi * t): -cu_e * sp.sin(sp.pi * s + sp.pi * t),
            sp.cos(sp.pi * (s + t)): -cu_e * sp.sin(sp.pi * (s + t)),
        })
        return ex.subs(sp.pi, pi)

    g_sym = sp.Symbol("g_sym")
    p0_f = sp.Function("P0")(s, t)
    phs = sp.Function("phs")(s, t)
    pht = sp.Function("pht")(s, t)
    phu = sp.Function("phu")(s, t)
    k0_e = -sp.sin(sp.pi * s) * sp.sin(sp.pi * t) * sp.sin(sp.pi * u) / sp.pi
    ang = {"s": s, "t": t, "u": u}
    phi_d = {"s": p0_f * (1 + g_sym * phs), "t": p0_f * (1 + g_sym * pht), "u": p0_f * (1 + g_sym * phu)}
    amp_d = {k: sp.sin(sp.pi * ang[k]) * phi_d[k] for k in ("s", "t", "u")}
    d_cyc = {"s": ds_op, "t": dt_op, "u": du_op}

    b0_ent = sp.Integer(0)
    for a, b, c in [("s", "t", "u"), ("t", "u", "s"), ("u", "s", "t")]:
        da = d_cyc[a]
        b0_ent += -sp.sin(sp.pi * ang[a]) / sp.pi * amp_d[b] * amp_d[c]
        b0_ent += sp.cos(sp.pi * ang[a]) / sp.pi**2 * (amp_d[c] * da(amp_d[b]) - amp_d[b] * da(amp_d[c]))

    require(sp.cancel(to_cot(b0_ent.subs(g_sym, 0) / (k0_e * p0_f**2)) - 1) == 0, "B_0 at O(g^0)")
    f_cand = sp.expand(
        (1 - ct * cu_e) * phs + (1 - cs * cu_e) * pht + (1 - cs * ct) * phu
        - (1 / pi) * (
            cs * ds_op(pht - phu) + ct * dt_op(phu - phs) + cu_e * du_op(phs - pht)
        )
    )
    q0_f = (ct + cu_e) * phs - cu_e * pht - ct * phu
    q1_f = -cu_e * phs + (cs + cu_e) * pht - cs * phu
    f_from_k = sp.expand(2 * phu - kap * (d_s((cs + ct) * q0_f) + d_t((cs + ct) * q1_f)))
    b0_g1 = sp.expand(to_cot(sp.diff(b0_ent, g_sym).subs(g_sym, 0) / (k0_e * p0_f**2)))
    for fn in [phs, pht, phu, phs.diff(s), phs.diff(t), pht.diff(s), pht.diff(t), phu.diff(s), phu.diff(t)]:
        require(sp.cancel(b0_g1.coeff(fn) - f_cand.coeff(fn)) == 0, f"B_0 O(g) coeff {fn}")
        require(sp.cancel(f_from_k.coeff(fn) - f_cand.coeff(fn)) == 0, f"F_from_K coeff {fn}")

    # Exact symbolic (G_cl - F_num) / kap -> (A_VS^(1) - F) / K_0 in Phi_0 derivatives
    dx_op = nc_add(mx_norm, one, -1)
    dy_op = nc_add(myt_norm, one, -1)
    k0_op = {w: sp.cancel((-cu_e * dx_op.get(w, 0) + (ct + cu_e) * dy_op.get(w, 0)) / pi) for w in w3_list}
    k1_op = {w: sp.cancel(((cs + cu_e) * dx_op.get(w, 0) - cu_e * dy_op.get(w, 0)) / pi) for w in w3_list}

    jlin = {
        "": {"e00": 1},
        "0": {"e10": 1}, "1": {"e01": 1},
        "00": {"e20": r(1, 2)}, "11": {"e02": r(1, 2)},
        "01": {"d00": 1}, "10": {"e11": 1, "d00": -1},
        "000": {"e30": r(1, 6)}, "111": {"e03": r(1, 6)},
        "001": {"t1": 1}, "010": {"d10": 1, "t1": -2},
        "100": {"e21": r(1, 2), "d10": -1, "t1": 1},
        "011": {"t2": 1}, "101": {"d01": 1, "t2": -2},
        "110": {"e12": r(1, 2), "d01": -1, "t2": 1},
    }

    def diff_nm(nm: str, var: str) -> str:
        pp, qq = int(nm[1]), int(nm[2])
        return f"{nm[0]}{pp + 1}{qq}" if var == "s" else f"{nm[0]}{pp}{qq + 1}"

    def lin_add(dst, src, sc=1):
        for k, v in src.items():
            dst[k] = dst.get(k, 0) + sc * v

    def lin_diff(src, var):
        df = d_s if var == "s" else d_t
        out = {}
        for k, v in src.items():
            dv = df(v)
            if dv != 0:
                out[k] = out.get(k, 0) + dv
            if v != 0:
                dk = diff_nm(k, var)
                out[dk] = out.get(dk, 0) + v
        return out

    def lin_simp(src):
        out = {}
        for k, v in src.items():
            vc = sp.cancel(v)
            if vc != 0:
                out[k] = vc
        return out

    def bil_add(qdict, aa, bb, sc=1):
        for k1, v1 in aa.items():
            for k2, v2 in bb.items():
                key = (k1, k2) if k1 <= k2 else (k2, k1)
                qdict[key] = qdict.get(key, 0) + sc * v1 * v2

    def eval_g_right(gc, rop):
        out = {}
        for w, cw in gc.items():
            for i in range(len(w) + 1):
                rv = rop.get(w[i:], 0)
                if rv != 0:
                    lin_add(out, jlin[w[:i]], cw * rv)
        return lin_simp(out)

    go2222 = g_op_coeffs(s, t, 4, 0, 0)
    gl1 = eval_g_right(go2222, one)
    gk0 = eval_g_right(go2222, k0_op)
    gk1 = eval_g_right(go2222, k1_op)
    dgk0 = lin_simp(lin_diff(gk0, "s"))
    dgk1 = lin_simp(lin_diff(gk1, "t"))
    ks_k, kt_k = sp.cancel(d_s(kap) / kap), sp.cancel(d_t(kap) / kap)

    qf: dict = {}
    bil_add(qf, {"e00": 1}, gl1, 2)
    bil_add(qf, {"e00": 1}, dgk0, -1)
    bil_add(qf, {"e00": 1}, dgk1, -1)
    bil_add(qf, {"e00": ks_k, "e10": 1}, gk0, 1)
    bil_add(qf, {"e00": kt_k, "e01": 1}, gk1, 1)

    qc: dict = {}
    for w, cw in gc2222.items():
        for i in range(len(w) + 1):
            for j in range(i, len(w) + 1):
                kv = k_norm.get(w[i:j], 0)
                if kv != 0:
                    bil_add(qc, jlin[w[:i]], jlin[w[j:][::-1]], cw * kv)

    # Convert J_e = (s+t) sin(pi(s+t)) Phi_0 to p_{ij} = d_s^i d_t^j Phi_0
    def diff_su(src, var):
        out = lin_diff(src, var)
        lin_add(out, src, -pi * cu_e)
        return lin_simp(out)

    ep = {(0, 0): {"p00": s + t}}
    for tot in range(1, 4):
        for pp in range(tot + 1):
            qq = tot - pp
            ep[(pp, qq)] = diff_su(ep[(pp - 1, qq)], "s") if pp > 0 else diff_su(ep[(pp, qq - 1)], "t")

    qp: dict = {}
    for key in set(qc) | set(qf):
        val = sp.cancel(qc.get(key, 0) - qf.get(key, 0))
        if val == 0:
            continue
        require(key[0][0] == "e" and key[1][0] == "e", f"non-J_e term survived: {key}")
        require(not val.has(z3), f"zeta(3) survived in {key}")
        bil_add(qp, ep[(int(key[0][1]), int(key[0][2]))], ep[(int(key[1][1]), int(key[1][2]))], val / (s + t)**2)

    # Compare directly against the compact S_3-symmetric B_1(Phi, Phi) / K_0
    psym = {(i, j): sp.Symbol(f"p{i}{j}") for i in range(4) for j in range(4 - i)}
    pvars = [psym[(i, j)] for i in range(4) for j in range(4 - i)]
    c1 = cs + ct + cu_e
    c3 = cs * ct * cu_e
    sig2 = s**2 + s * t + t**2
    require(sp.cancel((1 + cs**2) * (1 + ct**2) / (cs + ct) - (c1 - c3)) == 0, "C1 - C3 = 1/(pi K_0)")

    def e_op(g):
        return s * g.diff(s) + t * g.diff(t)

    def wr(op, g):
        return ff * op(g) - op(ff) * g

    def to_p(ex):
        for i in range(3, -1, -1):
            for j in range(3 - i, -1, -1):
                ex = ex.xreplace({ff.diff(s, i, t, j) if (i or j) else ff: psym[(i, j)]})
        return sp.expand(ex)

    d2_k0f2 = to_p(sp.cancel(to_cot(d2_op(k0_e * ff**2) / k0_e)))
    d2_k0_k0 = sp.cancel(to_cot(d2_op(k0_e) / k0_e))
    require(sp.cancel(d2_k0_k0 - 2 * pi**2 * (s * ct * cu_e + t * cs * cu_e + u * cs * ct)) == 0, "D_2(K_0)/K_0")

    b1_over_k0 = (
        -r(1, 6) * d2_k0f2
        + r(1, 2) * d2_k0_k0 * psym[(0, 0)]**2
        + 2 * pi**3 * sig2 * (c1 - c3) * psym[(0, 0)]**2
        + to_p(
            r(1, 2) * sum(
                a**2 * (wr(dc, db(db(ff))) - wr(db, dc(dc(ff))))
                for a, db, dc in [(s, dt_op, du_op), (t, du_op, ds_op), (u, ds_op, dt_op)]
            )
            + ff * d2_op(ff)
            - 5 * sum(a * wr(da, da(ff)) for a, da in [(s, ds_op), (t, dt_op), (u, du_op)])
            - pi * sig2 * sum(ca * wr(da, da(ff)) for ca, da in [(cs, ds_op), (ct, dt_op), (cu_e, du_op)])
            - pi * c1 * (wr(e_op, e_op(ff)) + 3 * ff * e_op(ff) + 8 * ff**2)
        )
    )
    b1_poly = sp.Poly(sp.expand(b1_over_k0), *pvars)
    b1_dict = {}
    for mon, coeff in b1_poly.terms():
        names = []
        for idx_v, m in enumerate(mon):
            names.extend([str(pvars[idx_v])] * m)
        require(len(names) == 2, "B_1 not strictly quadratic")
        b1_dict[tuple(sorted(names))] = coeff
    for key in set(qp) | set(b1_dict):
        require(sp.cancel(qp.get(key, 0) - b1_dict.get(key, 0)) == 0, f"B_1 mismatch at {key}")

    # Action of F on 1, d_s, d_t, D_2 and (q_0, q_1) for Corollary 3.2
    def f_and_q_on(d_fn):
        phis = [sp.cancel(to_cot(d_fn(sp.sin(sp.pi * a) * ff) / (sp.sin(sp.pi * a) * ff))) for a in (s, t, u)]
        pv_s, pv_t, pv_u = phis
        qv0 = sp.cancel(((ct + cu_e) * pv_s - cu_e * pv_t - ct * pv_u) / pi)
        qv1 = sp.cancel((-cu_e * pv_s + (cs + cu_e) * pv_t - cs * pv_u) / pi)
        fr = sp.cancel(
            (1 - ct * cu_e) * pv_s + (1 - cs * cu_e) * pv_t + (1 - cs * ct) * pv_u
            - (1 / pi) * (
                cs * (d_t(pv_t) - d_t(pv_u))
                + ct * (d_s(pv_s) - d_s(pv_u))
                + cu_e * ((d_s(pv_s) - d_t(pv_s)) - (d_s(pv_t) - d_t(pv_t)))
            )
        )
        return fr, qv0, qv1

    fr1, _, _ = f_and_q_on(lambda g: g)
    require(fr1 == 2, "F(1) = 2")
    frs, q0s, q1s = f_and_q_on(lambda g: g.diff(s))
    frt, q0t, q1t = f_and_q_on(lambda g: g.diff(t))
    require(sp.cancel(frs - to_cot((k0_e * ff**2).diff(s) / (k0_e * ff**2))) == 0, "F(d_s)")
    require(sp.cancel(frt - to_cot((k0_e * ff**2).diff(t) / (k0_e * ff**2))) == 0, "F(d_t)")
    require((q0s, q1s) == (1, 0) and (q0t, q1t) == (0, 1), "(q0, q1) on d_s, d_t")
    frd2, q0d2, q1d2 = f_and_q_on(d2_op)
    d2_log_p = to_p(-sum(a * wr(da, da(ff)) for a, da in [(s, ds_op), (t, dt_op), (u, du_op)]))
    frd2_p = to_p(sp.cancel(ff**2 * frd2))
    frd2_exp = r(1, 2) * d2_k0f2 - d2_log_p + 2 * pi * c1 * psym[(0, 0)]**2
    for mon, coeff in sp.Poly(sp.expand(frd2_p - frd2_exp), *pvars).terms():
        require(sp.cancel(coeff) == 0, f"F(D_2) mismatch at {mon}")
    # Verify F(D_2) contains no second derivatives of Phi_0 (hence no psi')
    for k2 in (psym[(2, 0)], psym[(1, 1)], psym[(0, 2)]):
        require(sp.cancel(sp.expand(frd2_p).coeff(k2)) == 0, f"F(D_2) has {k2}")
    # Verify a_2 q_0 + a_1 q_1 on D_2 has derivative part -2 sig2 E(Phi_0) / Phi_0
    w_d2 = sp.expand(sp.cancel(ff * (a2 * q0d2 + a1 * q1d2)))
    require(sp.cancel(w_d2.coeff(ff.diff(s)) + 2 * sig2 * s) == 0, "w_D2 d_s coeff")
    require(sp.cancel(w_d2.coeff(ff.diff(t)) + 2 * sig2 * t) == 0, "w_D2 d_t coeff")
    require(not w_d2.has(ff.diff(s, 2), ff.diff(s, t), ff.diff(t, 2)), "w_D2 no 2nd deriv")
    # Also check (q0, q1) on A_Ven^(1)(2222) mod F_0 is proportional to (-a1, a2) * J_01
    require(sp.cancel(gk0["d00"] + a1) == 0 and sp.cancel(gk1["d00"] - a2) == 0, "GK0/GK1 J_01")
    print("[PASS] Check 5: Theorem 3 (entire B_0, exact B_1, all-KK action) and Corollary 3.2.")


# ---------------------------------------------------------------------------
# Check 6: k = 2 exact verification and real-line restriction
# ---------------------------------------------------------------------------

def run_check_6() -> None:
    f = Fraction
    l2s_words = [
        "000000", "000001", "000010", "000011", "000100", "000101", "000110",
        "000111", "001001", "001010", "001011", "001100", "001101", "001110",
        "010001", "010010", "010101", "010110", "011001", "011110",
    ]
    l2a_words = [
        "000000", "000001", "000010", "000011", "000100", "000101", "000110",
        "001001", "001010", "001100", "001101", "001110", "010001", "010010",
        "010110", "011110",
    ]
    den = 2**4 * 3**5
    r2s_1 = [-216, 26739, 13111, -7271, -9286, -9139, -26100, 9219, -12672, -15917,
             3541, -9901, -823, 29697, -17307, 1674, 10530, 3780, 23760, -3483]
    r2s_2 = [216, 8163, 24433, -132845, -33460, -92347, -25725, 67200, -21045, 18571,
             27967, -7363, 52694, 9372, 1848, -7575, 21006, 26760, 26769, 55233]
    r2a_1 = [-216, 26739, 13111, -7271, -9286, -9139, -26100, -12672,
             -15917, -9901, 2417, 17061, -17307, 1674, -432, 3483]
    r2a_2 = [-216, 61641, 50655, -56985, -52032, 4521, -26307, -2387,
             -21173, 5559, -43268, -16916, -67642, -19393, 11432, 15345]

    def build_subst_adj(e0_m, e1_m, n):
        out = {w: [] for w in all_words(n)}
        for v in all_words(n):
            cur = {"": 1}
            for ch in v:
                em = e0_m if ch == "0" else e1_m
                nxt = {}
                for p, cp in cur.items():
                    for a, ca in em.items():
                        nxt[p + a] = nxt.get(p + a, 0) + cp * ca
                cur = nxt
            for w, c in cur.items():
                if c:
                    out[w].append((v, c))
        return out

    adj_invz = {n: build_subst_adj({"0": -1, "1": -1}, {"1": 1}, n) for n in (2, 5, 6)}
    adj_zzm1 = {n: build_subst_adj({"0": 1}, {"0": -1, "1": -1}, n) for n in (2, 5, 6)}
    adj_tu = {n: build_subst_adj({"0": -1, "1": -1}, {"0": 1}, n) for n in (5, 6)}

    def apply_adj(cd, adj):
        out = {}
        for w, cw in cd.items():
            if not cw:
                continue
            for v, m in adj[w]:
                out[v] = out.get(v, 0) + cw * m
        return {v: c for v, c in out.items() if c != 0}

    def b2_coeffs(sa, ta):
        out = {}
        f1 = (sa * sa + ta * ta) / den
        f2 = (sa * ta) / den
        h1 = (sa * sa + ta * ta) * (sa - ta) / (den * (sa + ta))
        h2 = (sa * ta) * (sa - ta) / (den * (sa + ta))
        for i, w in enumerate(l2s_words):
            c = 2 * (f1 * r2s_1[i] + f2 * r2s_2[i])
            out[w] = out.get(w, 0) + c
            fw = flip_word(w)
            out[fw] = out.get(fw, 0) + c
        for i, w in enumerate(l2a_words):
            c = 2 * (h1 * r2a_1[i] + h2 * r2a_2[i])
            out[w] = out.get(w, 0) + c
            fw = flip_word(w)
            out[fw] = out.get(fw, 0) - c
        return out

    def u_ops(a, ch, st, maxd):
        inv = {}
        for k in range(maxd + 1):
            coef = f((-1)**k, 1) / (st**(k + 1))
            for w in all_words(k):
                inv[w] = coef
        fac = {"": a, ch: f(1)}
        ul, ur = {}, {}
        for w1, c1 in inv.items():
            for w2, c2 in fac.items():
                if len(w1) + len(w2) <= maxd:
                    ul[w1 + w2] = ul.get(w1 + w2, 0) + c1 * c2
                    ur[w2 + w1] = ur.get(w2 + w1, 0) + c1 * c2
        return ul, ur

    def shift_adj(cd, ul, ur, min_len):
        out = {}
        for w, cw in cd.items():
            if not cw:
                continue
            n = len(w)
            for i in range(n - min_len + 1):
                cl = ul.get(w[:i], 0)
                if not cl:
                    continue
                for j in range(i + min_len, n + 1):
                    cr = ur.get(w[j:], 0)
                    if not cr:
                        continue
                    v = w[i:j]
                    out[v] = out.get(v, 0) + cw * cl * cr
        return {v: c for v, c in out.items() if c != 0}

    def w3_at(cs_, ct_):
        return {
            "000": cs_ * cs_, "001": -cs_ * cs_ / 2, "100": -cs_ * cs_ / 2,
            "010": -cs_ * cs_ - cs_ * ct_, "011": -ct_ * ct_ / 2, "110": -ct_ * ct_ / 2,
            "101": -cs_ * ct_ - ct_ * ct_, "111": ct_ * ct_,
        }

    def w5_at(cs_, ct_):
        raw = {
            "00000": -24 * cs_**3, "00001": 11 * cs_**3 - 2 * cs_**2 * ct_,
            "00010": 14 * cs_**3 + 4 * cs_**2 * ct_, "00011": -3 * cs_**3 - cs_**2 * ct_,
            "00100": 14 * cs_**3 + 4 * cs_**2 * ct_,
            "00101": -6 * cs_**3 - 2 * cs_**2 * ct_ - cs_ * ct_**2,
            "00110": -8 * cs_**3 - 10 * cs_**2 * ct_ - 6 * cs_ * ct_**2,
            "00111": -cs_ * ct_**2 - 3 * ct_**3, "01000": 14 * cs_**3 + 4 * cs_**2 * ct_,
            "01001": -7 * cs_**3 - 5 * cs_**2 * ct_ - 4 * cs_ * ct_**2,
            "01010": -10 * cs_**3 - 14 * cs_**2 * ct_ - 10 * cs_ * ct_**2,
            "01011": -cs_**2 * ct_ - 2 * cs_ * ct_**2 - 6 * ct_**3,
            "01100": -8 * cs_**3 - 10 * cs_**2 * ct_ - 6 * cs_ * ct_**2,
            "01101": -4 * cs_**2 * ct_ - 5 * cs_ * ct_**2 - 7 * ct_**3,
            "01110": 2 * cs_ * ct_**2 - 6 * ct_**3, "01111": -2 * cs_ * ct_**2 + 11 * ct_**3,
            "10000": 11 * cs_**3 - 2 * cs_**2 * ct_, "10001": -6 * cs_**3 + 2 * cs_**2 * ct_,
            "10010": -7 * cs_**3 - 5 * cs_**2 * ct_ - 4 * cs_ * ct_**2,
            "10011": -6 * cs_**2 * ct_ - 10 * cs_ * ct_**2 - 8 * ct_**3,
            "10100": -6 * cs_**3 - 2 * cs_**2 * ct_ - cs_ * ct_**2,
            "10101": -10 * cs_**2 * ct_ - 14 * cs_ * ct_**2 - 10 * ct_**3,
            "10110": -4 * cs_**2 * ct_ - 5 * cs_ * ct_**2 - 7 * ct_**3,
            "10111": 4 * cs_ * ct_**2 + 14 * ct_**3, "11000": -3 * cs_**3 - cs_**2 * ct_,
            "11001": -6 * cs_**2 * ct_ - 10 * cs_ * ct_**2 - 8 * ct_**3,
            "11010": -cs_**2 * ct_ - 2 * cs_ * ct_**2 - 6 * ct_**3,
            "11011": 4 * cs_ * ct_**2 + 14 * ct_**3, "11100": -cs_ * ct_**2 - 3 * ct_**3,
            "11101": 4 * cs_ * ct_**2 + 14 * ct_**3, "11110": -2 * cs_ * ct_**2 + 11 * ct_**3,
            "11111": -24 * ct_**3,
        }
        return {w: c / 2 for w, c in raw.items()}

    def r1_cl_2_at(cs_, ct_):
        sv, tv = -cs_, -ct_
        c01 = -(7 * sv * sv + 20 * sv * tv + 7 * tv * tv) / (6 * (sv + tv))
        return {
            "00": sv * (5 * sv + 8 * tv) / (3 * (sv + tv)),
            "11": tv * (8 * sv + 5 * tv) / (3 * (sv + tv)),
            "01": c01, "10": c01,
        }

    def r1_op_2_at(cs_, ct_):
        c01 = (5 * cs_**2 + 12 * cs_ * ct_ + 5 * ct_**2) / (4 * (cs_ + ct_))
        return {
            "00": -(3 * cs_**2 + 8 * cs_ * ct_ + 3 * ct_**2) / (4 * (cs_ + ct_)) - 3 * (cs_ - ct_) / 4,
            "11": -(3 * cs_**2 + 8 * cs_ * ct_ + 3 * ct_**2) / (4 * (cs_ + ct_)) + 3 * (cs_ - ct_) / 4,
            "01": c01, "10": c01,
        }

    # 2404.16084v1 Eqs. (3.9) and (3.13) (pure word-length 6 and 5)
    t6p_w = ["000000", "000001", "000010", "000011", "000100", "000101", "000110",
             "000111", "001001", "001010", "001011", "001101", "001110", "010001",
             "010110", "011110"]
    p6p_a = [f(5, 4), f(-5, 4), f(-7, 4), f(11, 4), -2, f(15, 8), 1, 0, f(5, 8), f(1, 2), 0, 0, 0, f(-3, 4), 0, -1]
    p6p_b = [5, -5, -6, 10, f(-13, 2), f(25, 4), 2, f(-27, 4), f(5, 2), f(5, 4), f(-11, 4), f(1, 4), f(15, 4), f(-3, 2), f(1, 2), -3]
    p6p_c = [f(5, 2), f(-5, 2), f(-3, 2), f(-1, 2), -1, f(-3, 4), f(-3, 2), f(19, 4), f(-1, 4), f(-1, 2), 2, f(1, 4), f(-7, 4), f(1, 2), f(-1, 4), f(1, 2)]
    t6m_w = ["000000", "000001", "000010", "000011", "000100", "000101", "000110",
             "001001", "001010", "001101", "001110", "010001", "010110", "011110"]
    p6m_a = [f(5, 4), f(-5, 4), f(-7, 4), f(11, 4), -2, f(15, 8), 1, f(5, 8), f(1, 2), 0, 0, f(-3, 4), 0, 1]
    p6m_b = [f(-5, 2), f(5, 2), f(5, 2), f(-9, 2), f(5, 2), f(-5, 2), 0, f(-5, 4), f(-1, 4), f(-1, 4), f(-3, 4), 0, f(-1, 2), -1]
    t5_w = ["00000", "00001", "00010", "00011", "00100", "00101", "00110", "01001", "01110"]
    p5p_a = [f(-27, 4), f(15, 2), f(75, 8), f(-39, 2), f(39, 8), f(-77, 8), f(1, 2), f(11, 8), f(27, 4)]
    p5p_b = [19, f(-75, 4), f(-81, 4), f(61, 4), f(-41, 4), f(41, 4), f(-3, 4), f(17, 4), f(5, 4)]
    p5p_c = [f(5, 2), f(-7, 2), f(-11, 4), f(11, 4), f(-5, 4), f(3, 2), f(-1, 4), f(3, 4), f(1, 4)]
    p5m_a = [f(-27, 4), f(15, 2), f(75, 8), f(-39, 2), f(39, 8), f(-77, 8), f(1, 2), f(11, 8), f(-27, 4)]
    p5m_b = [f(11, 2), f(-15, 4), f(-3, 2), f(-35, 4), f(-1, 2), -4, f(-3, 4), f(1, 2), f(-11, 4)]

    def g2_op_65(cs_, ct_):
        o6, o5 = {}, {}
        for i, w in enumerate(t6p_w):
            p = (cs_ + ct_)**4 * p6p_a[i] - cs_ * ct_ * (cs_ + ct_)**2 * p6p_b[i] + cs_**2 * ct_**2 * p6p_c[i]
            o6[w] = o6.get(w, 0) + p
            fw = flip_word(w)
            o6[fw] = o6.get(fw, 0) + p
        for i, w in enumerate(t6m_w):
            p = (cs_ - ct_) * (cs_ + ct_)**3 * p6m_a[i] + (cs_ - ct_) * cs_ * ct_ * (cs_ + ct_) * p6m_b[i]
            o6[w] = o6.get(w, 0) + p
            fw = flip_word(w)
            o6[fw] = o6.get(fw, 0) - p
        for i, w in enumerate(t5_w):
            pp = ((cs_ + ct_)**4 * p5p_a[i] + cs_ * ct_ * (cs_ + ct_)**2 * p5p_b[i] + cs_**2 * ct_**2 * p5p_c[i]) / (cs_ + ct_)
            pm = (cs_ - ct_) * (cs_ + ct_)**2 * p5m_a[i] + (cs_ - ct_) * cs_ * ct_ * p5m_b[i]
            o5[w] = o5.get(w, 0) + pp + pm
            fw = flip_word(w)
            o5[fw] = o5.get(fw, 0) + pp - pm
        return o6, o5

    dec4 = build_conv_decomp(4)
    dec5 = build_conv_decomp(5)
    dec6 = build_conv_decomp(6)

    # Check 10 distinct ratios (k, 1) (exceeding homogeneous numerator degree bound 6) + (2, 3)
    pts = [(f(k), f(1)) for k in range(1, 11)] + [(f(2), f(3))]
    for cs_, ct_ in pts:
        cu_ = -cs_ - ct_
        sv, tv = -cs_, -ct_
        st = sv + tv
        c_st = b2_coeffs(cs_, ct_)
        c_ut = apply_adj(b2_coeffs(cu_, ct_), adj_invz[6])
        c_su = apply_adj(b2_coeffs(cs_, cu_), adj_zzm1[6])
        usl, usr = u_ops(sv, "0", st, 2)
        utl, utr = u_ops(tv, "1", st, 2)
        tot = dict(c_st)
        for dd in (shift_adj(c_ut, usl, usr, 4), shift_adj(c_su, utl, utr, 4)):
            for w, c in dd.items():
                tot[w] = tot.get(w, 0) + c
        ah = sym_canon_dict({w: c * st * st for w, c in tot.items() if c != 0})

        w3 = w3_at(cs_, ct_)
        w5 = w5_at(cs_, ct_)
        w3sq_f = sh_dict(w3, w3)
        pred6 = sym_canon_dict({w: c / 2 for w, c in w3sq_f.items()})
        w3r1c = sh_dict(w3, r1_cl_2_at(cs_, ct_))
        pred5 = sym_canon_dict({w: w5.get(w, 0) + w3r1c.get(w, 0) for w in all_words(5)})
        require({w: c for w, c in ah.items() if len(w) == 6} == pred6, f"AH k=2 wt 6 at {(cs_, ct_)}")
        require({w: c for w, c in ah.items() if len(w) == 5} == pred5, f"AH k=2 wt 5 at {(cs_, ct_)}")
        ah4 = {w: c for w, c in ah.items() if len(w) == 4}
        dc4 = decomp_frac(sym_top_dict(ah4), dec4)
        v4_part = {k: v for k, v in dc4.items() if len(k[0]) == 4}
        require(
            v4_part == {("0011", 0, 0): -6 * (cs_ + ct_)**2, ("0101", 0, 0): -3 * (cs_ + ct_)**2},
            f"AH k=2 wt 4 D^2 at {(cs_, ct_)}",
        )

        # Open string k = 2 factorization and monodromy at word lengths 6, 5
        o6, o5 = g2_op_65(cs_, ct_)
        require(diag_top_dict(o6) == diag_top_dict({w: c / 8 for w, c in w3sq_f.items()}),
                f"G2_op wt 6 at {(cs_, ct_)}")
        w3r1o = sh_dict({w: c / 2 for w, c in w3.items()}, r1_op_2_at(cs_, ct_))
        require(
            diag_top_dict(o5) == diag_top_dict({w: w5.get(w, f(0)) / 2 + w3r1o.get(w, f(0)) for w in all_words(5)}),
            f"G2_op wt 5 at {(cs_, ct_)}",
        )

        def psi2(sa, ta):
            a6, a5 = g2_op_65(sa, ta)
            res = {}
            for dd in (diag_top_dict(a6), diag_top_dict(a5)):
                for w, c in dd.items():
                    res[w] = c / (sa + ta)
            return res

        p_st, p_su, p_tu = psi2(cs_, ct_), psi2(cs_, cu_), psi2(ct_, cu_)
        p_su_s = {}
        p_tu_s = {}
        for n in (5, 6):
            p_su_s.update(apply_adj({w: c for w, c in p_su.items() if len(w) == n}, adj_zzm1[n]))
            p_tu_s.update(apply_adj({w: c for w, c in p_tu.items() if len(w) == n}, adj_tu[n]))
        lhs_su = shift_adj(p_su_s, utl, {"": f(1)}, 5)
        lhs_tu = shift_adj(p_tu_s, usl, {"": f(1)}, 5)
        neg_st = {w: -c for w, c in p_st.items()}
        require(lhs_su == neg_st, f"k=2 monodromy SU at {(cs_, ct_)}")
        require(lhs_tu == neg_st, f"k=2 monodromy TU at {(cs_, ct_)}")

    # Symbolic |v| = 6 and |v| = 5 KLT decomposition
    s, t = sp.symbols("s t")
    a1, a2 = s * (s + 2 * t), t * (2 * s + t)
    w3_s = w3_at(-s, -t)
    w5_s = w5_at(-s, -t)
    w3sq_s = sh_dict(w3_s, w3_s)
    cl6 = {w: c / 2 for w, c in sym_top_dict(w3sq_s).items()}
    op6 = {w: c / 4 for w, c in diag_top_dict(w3sq_s).items()}
    d_cl6 = decomp_sym(cl6, dec6)
    d_op6 = decomp_sym(op6, dec6)

    # Exact |v| = 6 equals (a1 * 001 + a2 * 011)^{sh 2}
    q6_exp = decomp_sym(sh_dict({"001": a1, "011": a2}, {"001": a1, "011": a2}), dec6)
    for v in conv_words(6):
        ev = q6_exp.get((v, 0, 0), 0)
        require(sp.cancel(d_cl6.get((v, 0, 0), 0) - ev) == 0, f"cl6 |v|=6 {v}")
        require(sp.cancel(d_op6.get((v, 0, 0), 0) - ev) == 0, f"op6 |v|=6 {v}")

    # Exact |v| = 5 of cl6 and op6 individually lie in span{d_s P1, d_t P1, d_s P2, d_t P2}
    p1 = decomp_sym(sh_dict({"01": 1}, {"001": 1}), dec5)
    p2 = decomp_sym(sh_dict({"01": 1}, {"011": 1}), dec5)
    require(p1 == {("00011", 0, 0): 6, ("00101", 0, 0): 3, ("01001", 0, 0): 1}, "P1")
    require(p2 == {("00111", 0, 0): 6, ("01011", 0, 0): 3, ("01101", 0, 0): 1}, "P2")
    for nm, dd in [("cl6", d_cl6), ("op6", d_op6)]:
        for pq in ((1, 0), (0, 1)):
            c_p1 = dd.get(("00011", pq[0], pq[1]), sp.Integer(0)) / 6
            c_p2 = dd.get(("00111", pq[0], pq[1]), sp.Integer(0)) / 6
            for v in conv_words(5):
                got = dd.get((v, pq[0], pq[1]), sp.Integer(0))
                exp = c_p1 * p1.get((v, 0, 0), sp.Integer(0)) + c_p2 * p2.get((v, 0, 0), sp.Integer(0))
                require(sp.cancel(got - exp) == 0, f"{nm} |v|=5 not in span(P1,P2) at {v},{pq}")

    for v in conv_words(5):
        ds_diff = d_cl6.get((v, 1, 0), 0) - d_op6.get((v, 1, 0), 0)
        dt_diff = d_cl6.get((v, 0, 1), 0) - d_op6.get((v, 0, 1), 0)
        hv = a1 * p1.get((v, 0, 0), 0) + a2 * p2.get((v, 0, 0), 0)
        require(sp.cancel(ds_diff - a1 * hv) == 0, f"diff6 d_s {v}")
        require(sp.cancel(dt_diff + a2 * hv) == 0, f"diff6 d_t {v}")

    # W3 * R1_2 has zero |v| = 5
    for nm, dd in [
        ("W3*R1_cl_2", sym_top_dict(sh_dict(w3_s, r1_cl_2_at(-s, -t)))),
        ("W3*R1_op_2", diag_top_dict(sh_dict(w3_s, r1_op_2_at(-s, -t)))),
    ]:
        dc = decomp_sym(dd, dec5)
        require(all(len(k[0]) < 5 for k in dc), f"{nm} has |v|=5")

    # Right-stripping k_0, k_1 on W3^2
    strip = lambda dd, ch: {w[:-1]: c for w, c in dd.items() if w.endswith(ch)}
    for nm, dd, sc in [
        ("1/2 k0(sym W3^2)", {w: c / 2 for w, c in strip(sym_top_dict(w3sq_s), "0").items()}, -a1),
        ("1/2 k1(sym W3^2)", {w: c / 2 for w, c in strip(sym_top_dict(w3sq_s), "1").items()}, a2),
        ("1/8 k0(diag W3^2)", {w: c / 8 for w, c in strip(diag_top_dict(w3sq_s), "0").items()}, -a1),
        ("1/8 k1(diag W3^2)", {w: c / 8 for w, c in strip(diag_top_dict(w3sq_s), "1").items()}, a2),
    ]:
        dc = decomp_sym(dd, dec5)
        for v in conv_words(5):
            hv = a1 * p1.get((v, 0, 0), 0) + a2 * p2.get((v, 0, 0), 0)
            require(sp.cancel(dc.get((v, 0, 0), 0) - sc * hv) == 0, f"{nm} at {v}")

    # diff5 = sym_top(W5) - diag_top(W5) and Leibniz remainder
    sym_w5 = sym_top_dict(w5_s)
    diag_w5 = diag_top_dict(w5_s)
    dc5 = decomp_sym({w: sym_w5.get(w, 0) - diag_w5.get(w, 0) for w in all_words(5)}, dec5)
    sig2 = s**2 + s * t + t**2
    for v in conv_words(5):
        exp = 3 * sig2 * (s * p1.get((v, 0, 0), 0) - t * p2.get((v, 0, 0), 0))
        require(sp.cancel(dc5.get((v, 0, 0), 0) - exp) == 0, f"diff5 at {v}")
    va1 = sp.expand(a1 * a1.diff(s) - a2 * a1.diff(t))
    va2 = sp.expand(a1 * a2.diff(s) - a2 * a2.diff(t))
    require(sp.expand(va1 - 2 * s * sig2) == 0 and sp.expand(va2 + 2 * t * sig2) == 0, "V(a1), V(a2)")
    rem1, rem2 = 3 * s * sig2 - va1, -3 * t * sig2 - va2
    require(sp.expand(rem1 - s * sig2) == 0 and sp.expand(rem2 + t * sig2) == 0, "Leibniz remainder")
    require(sp.expand(rem1 * a2 - rem2 * a1 - 3 * s * t * (s + t) * sig2) == 0, "obstruction det")

    # Real-line restriction ranks for n = 0..6 and D(z)^2 properties
    exp_dims = [(1, 1), (2, 2), (3, 3), (6, 6), (10, 9), (20, 18), (36, 30)]
    for n, (d_even, d_img) in enumerate(exp_dims):
        ws = all_words(n)
        idx = {w: i for i, w in enumerate(ws)}
        even_w = sorted({canon_word(w) for w in ws})
        require(len(even_w) == d_even, f"dim even n={n}")
        rows = []
        for w in even_w:
            dt = diag_top_dict({w: 1})
            rows.append([QQ(int(dt.get(ww, 0))) for ww in ws])
        rk = DomainMatrix(rows, (len(rows), len(ws)), QQ).rank()
        require(rk == d_img, f"rank rho_{n}: {rk} != {d_img}")

    d_sq = sh_dict({"01": 1, "10": -1}, {"01": 1, "10": -1})
    require(d_sq == {"0011": 4, "1100": 4, "0110": -4, "1001": -4}, "D(z)^2")
    require(diag_top_dict(d_sq) == {}, "rho(D^2) = 0")
    d_sq_v4 = {k: v for k, v in decomp_frac(sym_top_dict(d_sq), dec4).items() if len(k[0]) == 4}
    require(d_sq_v4 == {("0011", 0, 0): f(32), ("0101", 0, 0): f(16)}, "sym_top(D^2) |v|=4")
    # D(z) = cL_01 - cL_10 is S_3-odd (so D(z)^2 is S_3-invariant; W = 1 + O(3) drops out at wt 2)
    d_lin = {"01": 1, "10": -1}
    require(apply_adj(d_lin, adj_invz[2]) == {"01": -1, "10": 1}, "D(1/z) = -D(z)")
    require(apply_adj(d_lin, adj_zzm1[2]) == {"01": -1, "10": 1}, "D(z/(z-1)) = -D(z)")
    # Every element of rho(SVMPL_4^even) has zero |v| = 4 component
    for w in all_words(4):
        dc = decomp_frac(diag_top_dict({w: 1}), dec4)
        require(all(len(k[0]) < 4 for k in dc), f"rho({w}) has |v|=4")
    # Also verify every even wt-4 SVMPL has |v| = 4 proportional to sym_top(D^2)
    for w in all_words(4):
        dc = decomp_frac(sym_top_dict({w: 1}), dec4)
        require(dc.get(("0001", 0, 0), 0) == 0 and dc.get(("0111", 0, 0), 0) == 0, f"sym({w}) 0001/0111")
        require(dc.get(("0011", 0, 0), 0) == 2 * dc.get(("0101", 0, 0), 0), f"sym({w}) 0011/0101")
    print("[PASS] Check 6: k=2 AH/open reductions (11 pts > deg 6), monodromy, (3-2)=1 obstruction, D(z)^2.")


# ---------------------------------------------------------------------------
# Check 7: Theorem A (quasi-shuffle derivations and Lie-bracket pairings)
# ---------------------------------------------------------------------------

def run_check_7() -> None:
    f = Fraction

    def add_d(a, b, sc=f(1)):
        out = dict(a)
        for k, v in b.items():
            nv = out.get(k, f(0)) + sc * v
            if nv != 0:
                out[k] = nv
            elif k in out:
                del out[k]
        return out

    # Full partial-fraction product of omega_x * omega_y at t0 = 1/3
    t0 = f(1, 3)
    pf_cache: dict = {}

    def pf_mul(x, y) -> dict:
        key = (x, y) if x <= y else (y, x)
        if key in pf_cache:
            return pf_cache[key]
        (c1, r1), (c2, r2) = key
        if c1 == c2:
            res = {(c1, r1 + r2): f(1)}
        else:
            # 1 / (s^{r1} (s + t0)^{r2}) = (1/t0) [ 1/(s^{r1} (s+t0)^{r2-1}) - 1/(s^{r1-1} (s+t0)^{r2}) ]
            p1 = {("a", r1): f(1)} if r2 == 1 else pf_mul(("a", r1), ("b", r2 - 1))
            p2 = {("b", r2): f(1)} if r1 == 1 else pf_mul(("a", r1 - 1), ("b", r2))
            res = add_d(add_d({}, p1, f(1) / t0), p2, -f(1) / t0)
        pf_cache[key] = res
        return res

    def qsh_full_words(u, v) -> dict:
        if not u:
            return {v: f(1)}
        if not v:
            return {u: f(1)}
        out = {}
        for w, c in qsh_full_words(u[1:], v).items():
            out[(u[0],) + w] = out.get((u[0],) + w, f(0)) + c
        for w, c in qsh_full_words(u, v[1:]).items():
            out[(v[0],) + w] = out.get((v[0],) + w, f(0)) + c
        dm = pf_mul(u[0], v[0])
        sub = qsh_full_words(u[1:], v[1:])
        for z, cz in dm.items():
            for w, c in sub.items():
                out[(z,) + w] = out.get((z,) + w, f(0)) + cz * c
        return {w: c for w, c in out.items() if c != 0}

    def qsh_full(a, b) -> dict:
        out = {}
        for u, cu in a.items():
            for v, cv in b.items():
                out = add_d(out, qsh_full_words(u, v), cu * cv)
        return out

    def word_prod(u) -> dict:
        cur = {u[0]: f(1)}
        for x in u[1:]:
            nxt = {}
            for y, cy in cur.items():
                nxt = add_d(nxt, pf_mul(y, x), cy)
            cur = nxt
        return cur

    def phi_letter(target):
        def fn(u):
            if not u:
                return f(0)
            k = len(u)
            return f((-1)**(k - 1), k) * word_prod(u).get(target, f(0))
        return fn

    def phi_comm(p1, p2):
        def fn(u):
            tot = f(0)
            for i in range(1, len(u)):
                u1, u2 = u[:i], u[i:]
                tot += p1(u1) * p2(u2) - p2(u1) * p1(u2)
            return tot
        return fn

    def delta_phi(phi, elem):
        out = {}
        for u, cu in elem.items():
            for i in range(1, len(u) + 1):
                pv = phi(u[:i])
                if pv != 0:
                    rem = u[i:]
                    out[rem] = out.get(rem, f(0)) + cu * pv
        return {w: c for w, c in out.items() if c != 0}

    # Test Leibniz rule of delta_phi with full partial-fraction product at t0 = 1/3
    pa1, pa2, pb1, pb2 = phi_letter(("a", 1)), phi_letter(("a", 2)), phi_letter(("b", 1)), phi_letter(("b", 2))
    p_ab = phi_comm(pa1, pb1)
    p_l4 = phi_comm(p_ab, phi_comm(pa2, pb1))
    sample_words = [
        (("a", 1),), (("b", 1),), (("a", 1), ("b", 1)),
        (("a", 2), ("b", 1)), (("b", 1), ("a", 1), ("b", 2)),
    ]
    for phi in (pa1, pa2, pb2, p_ab, p_l4):
        for u in sample_words:
            for v in sample_words[:4]:
                du, dv = {u: f(1)}, {v: f(1)}
                lhs = delta_phi(phi, qsh_full(du, dv))
                rhs = add_d(qsh_full(delta_phi(phi, du), dv), qsh_full(du, delta_phi(phi, dv)))
                require(lhs == rhs, f"Leibniz failed on {u}, {v}")

    # Top-weight quasi-shuffle (a_r * a_q = a_{r+q}, b_r * b_q = b_{r+q}, a * b = 0)
    def qsh_top_words(u, v):
        if not u:
            return {v: 1}
        if not v:
            return {u: 1}
        out = {}
        for w, c in qsh_top_words(u[1:], v).items():
            out[(u[0],) + w] = out.get((u[0],) + w, 0) + c
        for w, c in qsh_top_words(u, v[1:]).items():
            out[(v[0],) + w] = out.get((v[0],) + w, 0) + c
        if u[0][0] == v[0][0]:
            d = (u[0][0], u[0][1] + v[0][1])
            for w, c in qsh_top_words(u[1:], v[1:]).items():
                out[(d,) + w] = out.get((d,) + w, 0) + c
        return out

    def qsh_top(a, b):
        out = {}
        for u, cu in a.items():
            for v, cv in b.items():
                p = cu * cv
                for w, m in qsh_top_words(u, v).items():
                    out[w] = out.get(w, f(0)) + p * m
        return {w: c for w, c in out.items() if c != 0}

    ft_cache = {"": {(): f(1)}}

    def f_top(w):
        if w in ft_cache:
            return ft_cache[w]
        out = {}
        for k in range(1, len(w) + 1):
            sub = f_top(w[k:])
            if k == 1:
                lets = [(("a", 1), 1), (("b", 1), -1)] if w[0] == "0" else [(("b", 1), -1)]
            else:
                lets = [(("b", k), (-1)**k)]
            for x, sc in lets:
                for u, c in sub.items():
                    out[(x,) + u] = out.get((x,) + u, f(0)) + sc * c
        ft_cache[w] = {u: c for u, c in out.items() if c != 0}
        return ft_cache[w]

    def f_sh_top(w1, w2):
        out = {}
        for ww, m in sh_counts(w1, w2).items():
            out = add_d(out, f_top(ww), f(m))
        return out

    def d_let(elem, which):
        out = {}
        for u, c in elem.items():
            for i, (ch, rr) in enumerate(u):
                if ch in which:
                    v = u[:i] + ((ch, rr + 1),) + u[i + 1:]
                    out[v] = out.get(v, f(0)) - rr * c
        return {u: c for u, c in out.items() if c != 0}

    def dab(elem, p, q):
        for _ in range(p):
            elem = d_let(elem, "a")
        for _ in range(q):
            elem = d_let(elem, "b")
        return elem

    for w in words_upto(3):
        if not w:
            continue
        require(d_let(f_top(w), "ab") == add_d(f_sh_top("0", w), qsh_top(f_top("0"), f_top(w)), -f(1)),
                f"D_s f_top({w})")
        require(d_let(f_top(w), "b") == add_d(f_sh_top("1", w), qsh_top(f_top("1"), f_top(w)), -f(1)),
                f"D_t f_top({w})")

    def br(a, b):
        out = {}
        for u, cu in a.items():
            for v, cv in b.items():
                out[u + v] = out.get(u + v, 0) + cu * cv
                out[v + u] = out.get(v + u, 0) - cu * cv
        return {w: c for w, c in out.items() if c != 0}

    def lt(ch, rr):
        return {((ch, rr),): 1}

    def pair(elem, lie):
        return sum((elem.get(w, f(0)) * c for w, c in lie.items()), f(0))

    # Length 2 and 3 pairings (Theorem 1)
    require(pair(f_top("01"), br(lt("a", 1), lt("b", 1))) == -1, "f_01 on [a1, b1]")
    l3a = br(lt("a", 1), br(lt("a", 1), lt("b", 1)))
    l3b = br(br(lt("a", 1), lt("b", 1)), lt("b", 1))
    require(pair(f_top("001"), l3a) == -1 and pair(f_top("001"), l3b) == -1, "f_001 pairings")
    require(pair(f_top("011"), l3a) == 0 and pair(f_top("011"), l3b) == 1, "f_011 pairings")

    # Length 4 pairings (Theorem 4 Step 2)
    h_0101 = add_d(f_sh_top("01", "01"), qsh_top(f_top("01"), f_top("01")), -f(1))
    gp1 = add_d(f_sh_top("01", "001"), qsh_top(f_top("01"), f_top("001")), -f(1))
    gp2 = add_d(f_sh_top("01", "011"), qsh_top(f_top("01"), f_top("011")), -f(1))
    require(max(len(u) for u in h_0101) == 3, "len(g_0101) <= 3")
    require(max(len(u) for u in gp1) == 4 and max(len(u) for u in gp2) == 4, "len(g_P1, g_P2) <= 4")

    lb1 = br(br(lt("a", 1), lt("b", 1)), br(lt("a", 2), lt("b", 1)))
    lb2 = br(br(lt("a", 1), lt("b", 1)), br(lt("a", 1), lt("b", 2)))
    require(pair(gp1, lb1) == 1 and pair(gp1, lb2) == 1, "g_P1 base pairings")
    require(pair(gp2, lb1) == 0 and pair(gp2, lb2) == -1, "g_P2 base pairings")

    # Also verify full (non-graded) f_w at t0 = 1/3 has the exact same length-4, weight-5 pairings
    ff_cache = {"": {(): f(1)}}

    def f_full(w):
        if w in ff_cache:
            return ff_cache[w]
        out = {}
        for k in range(1, len(w) + 1):
            sub = f_full(w[k:])
            uk = {("b", k): f((-1)**k)}
            if w[k - 1] == "0":
                extra = {("a", 1): f(1)} if k == 1 else pf_mul(("a", 1), ("b", k - 1))
                uk = add_d(uk, extra, f((-1)**(k - 1)))
            for x, sc in uk.items():
                for u, c in sub.items():
                    out[(x,) + u] = out.get((x,) + u, f(0)) + sc * c
        # Add an arbitrary nonzero constant c_w = 1/7 to verify independence of integration constants
        out[()] = out.get((), f(0)) + f(1, 7)
        ff_cache[w] = {u: c for u, c in out.items() if c != 0}
        return ff_cache[w]

    gp1_full = {}
    for ww, m in sh_counts("01", "001").items():
        gp1_full = add_d(gp1_full, f_full(ww), f(m))
    gp1_full = add_d(gp1_full, qsh_full(f_full("01"), f_full("001")), -f(1))
    require(max(len(u) for u in gp1_full) == 4, "full g_P1 len <= 4")
    require(delta_phi(p_l4, gp1_full) == {(): f(1)}, "full delta_phi(L4)(g_P1) = 1")
    for v in ("0001", "0011", "0101", "0111"):
        require(delta_phi(p_l4, d_let(f_full(v), "a")) == {}, f"full delta_phi(L4)(D_a f_{v}) = 0")

    for nn in range(4):
        brs = [
            br(br(lt("a", 1), lt("b", 1)), br(lt("a", nn + 2), lt("b", 1))),
            br(br(lt("a", 1), lt("b", 1)), br(lt("a", 1), lt("b", nn + 2))),
        ]
        for rr in range(1, nn + 1):
            kk = nn + 1 - rr
            brs.append(br(br(lt("a", 1), lt("b", 1)), br(lt("a", rr + 1), lt("b", kk + 1))))
            brs.append(br(br(lt("a", rr + 1), lt("b", 1)), br(lt("a", 1), lt("b", kk + 1))))
        for v in ("0001", "0011", "0101", "0111"):
            for p in range(nn + 2):
                fv = dab(f_top(v), p, nn + 1 - p)
                for b_ in brs:
                    require(pair(fv, b_) == 0, f"B^{{+-}} nonzero on f_{v}")
        gens = [dab(gp1, p, nn - p) for p in range(nn + 1)] + [dab(gp2, p, nn - p) for p in range(nn + 1)]
        mat = DomainMatrix(
            [[QQ(pair(g, b_).numerator, pair(g, b_).denominator) for b_ in brs] for g in gens],
            (len(gens), len(brs)),
            QQ,
        )
        exp_abs_det = (2**nn) * (ifact(nn + 1)**2)
        for rr in range(1, nn + 1):
            exp_abs_det *= (ifact(rr) * ifact(nn + 1 - rr))**2
        require(abs(int(mat.det())) == exp_abs_det, f"det mismatch at N={nn}")

    # Length 5 pairings (Theorem 4 Step 1)
    l5 = br(lt("a", 1), br(lt("a", 1), br(lt("a", 1), br(lt("a", 1), lt("b", 2)))))
    for nm, w1, w2, ev in [("g6_11", "001", "001", 6), ("g6_12", "001", "011", 0), ("g6_22", "011", "011", 0)]:
        gg = add_d(f_sh_top(w1, w2), qsh_top(f_top(w1), f_top(w2)), -f(1))
        require(max(len(u) for u in gg) == 5, f"len({nm}) <= 5")
        require(pair(gg, l5) == ev, f"{nm} on L5")
        # Also verify no length-5 word in gg has 4 a's with an a_2 (so (D_a^*)^{p-1}(D_b^*)^{q+1} gives 0)
        for u in gg:
            if len(u) == 5 and sum(1 for ch, _ in u if ch == "a") == 4:
                require(all(rr == 1 for ch, rr in u if ch == "a"), f"{nm} unexpected 4-a word {u}")
    print("[PASS] Check 7: Theorem A quasi-shuffle Leibniz rule and all Lie-bracket pairings.")


# ---------------------------------------------------------------------------
# Check 8: Certified arb ball-arithmetic check of direct 1D disk integrals
# ---------------------------------------------------------------------------

def run_check_8() -> None:
    ctx.dps = 50
    nterms = 120
    half = arb(1) / 2
    ln_half = half.log()
    pi_a = arb.pi()
    z2_a = pi_a**2 / 6
    z3_a = arb(3).zeta()

    # Exact power series on [0, 1/2] for L_w(x) = sum_{r=0}^4 (log x)^r / r! * sum_{k>=0} c_{w,r,k} x^k
    # via the recursive KZ equation d/dx L_{0w} = L_w / x, d/dx L_{1w} = -L_w * sum_{j>=0} x^j.
    # Rigorous coefficient bound by induction on n = |w|:
    #   sum_{r=0}^n |c_{w,r,k}| <= n! for all k >= 0.
    #   Base n = 0: c_{'',0,0} = 1 = 0!.
    #   Step n - 1 -> n (n >= 1): for 0 <= r <= n - 1 and k >= 1,
    #     sum_{j=0}^r k^{-(r-j+1)} <= (r + 1) / k <= n / k.
    #   For L_{0w}: k = 0 shifts r -> r + 1 (<= (n-1)!); k >= 1 gives <= (n/k)(n-1)! <= n!.
    #   For L_{1w}: k = 0 is 0; k >= 1 has sum_r |sum_{m=0}^{k-1} c_{w,r,m}| <= k (n-1)!,
    #     times n / k gives <= n!.
    maxw = 4
    l_ser: dict[str, list[list[arb]]] = {
        "": [[arb(1)] + [arb(0)] * (nterms - 1)]
    }
    for n in range(1, maxw + 1):
        for w in all_words(n - 1):
            prev = l_ser[w]
            # 0 + w
            c0 = [[arb(0)] * nterms for _ in range(n + 1)]
            for r in range(len(prev)):
                c0[r + 1][0] += prev[r][0]
                for k in range(1, nterms):
                    val = prev[r][k]
                    if val.is_zero():
                        continue
                    invk = arb(1) / k
                    fac = invk
                    for j in range(r, -1, -1):
                        c0[j][k] += val * fac
                        fac = -fac * invk
            l_ser["0" + w] = c0
            # 1 + w
            c1 = [[arb(0)] * nterms for _ in range(n + 1)]
            for r in range(len(prev)):
                psum = arb(0)
                for k in range(1, nterms):
                    psum += prev[r][k - 1]
                    if psum.is_zero():
                        continue
                    invk = arb(1) / k
                    fac = -invk
                    for j in range(r, -1, -1):
                        c1[j][k] += psum * fac
                        fac = -fac * invk
            l_ser["1" + w] = c1

    def j_half(sv: arb, tv: arb, mw: int = 4) -> dict[str, arb]:
        # Requires 1 < sv < 2 and 1 < tv < 2 so |b_j| <= 1 for (1 - x)^{tv - 1} = sum b_j x^j.
        require(bool(sv > 1 and sv < 2 and tv > 1 and tv < 2), "sv, tv must lie in (1, 2)")
        b = [arb(1)]
        alpha = tv - 1
        for j in range(1, nterms):
            b.append(b[-1] * (-(alpha - (j - 1))) / j)
        # Moments M[r][m] = int_0^{1/2} x^{sv + m - 1} (log x)^r / r! dx
        #   = (1/2)^{a} sum_{j=0}^r (-1)^{r-j} a^{-(r-j+1)} (log(1/2))^j / j!, a = sv + m.
        ln_pows = [ln_half**j / ifact(j) for j in range(mw + 1)]
        mom = [[arb(0)] * nterms for _ in range(mw + 1)]
        hp = half**sv
        for m in range(nterms):
            inva = arb(1) / (sv + m)
            for r in range(mw + 1):
                acc = arb(0)
                fac = inva
                for j in range(r, -1, -1):
                    acc += fac * ln_pows[j]
                    fac = -fac * inva
                mom[r][m] = hp * acc
            hp *= half
        # Precompute K[r][k] = sum_{j=0}^{nterms-1-k} b[j] * mom[r][k+j]
        ker = [[arb(0)] * nterms for _ in range(mw + 1)]
        for r in range(mw + 1):
            for k in range(nterms):
                acc = arb(0)
                for j in range(nterms - k):
                    acc += b[j] * mom[r][k + j]
                ker[r][k] = acc
        # Tail bound for m = k + j >= nterms:
        #   |c_{w,r,k}| <= mw! = 24, |b_j| <= 1 => |sum_{k+j=m} c_{w,r,k} b_j| <= (m + 1) * mw!.
        #   |mom[r][m]| <= int_0^{1/2} x^{m} |log x|^r / r! dx (since sv > 1).
        #   Since |log x| = log 2 + y for x = (1/2) e^{-y},
        #   int_0^{1/2} x^m |log x|^r / r! dx = 2^{-(m+1)} int_0^inf e^{-(m+1)y} (log 2 + y)^r / r! dy
        #   Since (log 2 + y)^r / r! <= exp(log 2 + y) = 2 exp(y) for y >= 0,
        #   this integral is <= 2^{-m} int_0^inf exp(-m y) dy = 2^{-m} / m (for m >= 1).
        #   Summing over r = 0..mw and m >= N: (mw + 1) * mw! * sum_{m>=N} ((m+1)/m) 2^{-m}
        #   <= 2 * (mw + 1)! * 2^{-(N-1)} = 4 * (mw + 1)! * 2^{-N}.
        tail_rad = arb(4 * ifact(mw + 1)) * (half**nterms)
        err = arb(0, tail_rad)
        out = {}
        for w in words_upto(mw):
            ser = l_ser[w]
            acc = arb(0)
            for r in range(len(ser)):
                for k in range(nterms):
                    acc += ser[r][k] * ker[r][k]
            out[w] = acc + err
        return out

    def nc_mul_a(a, b, mw=3):
        out = {}
        for w1, c1 in a.items():
            for w2, c2 in b.items():
                if len(w1) + len(w2) <= mw:
                    w = w1 + w2
                    out[w] = out.get(w, arb(0)) + c1 * c2
        return out

    def nc_add_a(a, b, sc=arb(1)):
        out = dict(a)
        for w, c in b.items():
            out[w] = out.get(w, arb(0)) + sc * c
        return out

    # Drinfeld associator Z(e0, e1) to weight 4 from L(e0, e1; 1/2) = L(e1, e0; 1/2) Z(e0, e1).
    def l_at_half(mw=4):
        ln_pows = [ln_half**r / ifact(r) for r in range(mw + 1)]
        hp = [half**k for k in range(nterms)]
        # Tail: sum_{r=0}^mw |log 2|^r/r! * mw! * sum_{k>=N} 2^{-k} <= 2 * mw! * 2^{-(N-1)} = 4 * mw! * 2^{-N}
        err = arb(0, arb(4 * ifact(mw)) * (half**nterms))
        out = {}
        for w in words_upto(mw):
            ser = l_ser[w]
            acc = arb(0)
            for r in range(len(ser)):
                acc += ln_pows[r] * sum((ser[r][k] * hp[k] for k in range(nterms)), arb(0))
            out[w] = acc + err
        return out

    def nc_inv_a(a, mw=4):
        a0 = a[""]
        x = {w: -c / a0 for w, c in a.items() if w != ""}
        res = {"": arb(1)}
        cur = {"": arb(1)}
        for _ in range(mw):
            cur = nc_mul_a(cur, x, mw)
            res = nc_add_a(res, cur)
        return {w: c / a0 for w, c in res.items()}

    lh = l_at_half(4)
    lh_flip = {flip_word(w): v for w, v in lh.items()}
    z01_4 = nc_mul_a(nc_inv_a(lh_flip, 4), lh, 4)
    tol = arb(1) / (arb(10)**25)
    require(bool(abs(z01_4["01"] + z2_a) < tol), "arb Z_01")
    require(bool(abs(z01_4["001"] + z3_a) < tol), "arb Z_001")
    require(bool(abs(z01_4["0001"] + pi_a**4 / 90) < tol), "arb Z_0001")
    require(bool(abs(z01_4["0011"] - pi_a**4 / 360) < tol), "arb Z_0011 = zeta(3,1) = z4/4")

    def j_all_a(sv: arb, tv: arb, mw: int = 4) -> dict[str, arb]:
        if bool(sv < 1):
            jp = j_all_a(sv + 1, tv, mw)
            inv_s = {"0" * k: arb((-1)**k) / sv**(k + 1) for k in range(mw + 1)}
            return nc_mul_a(nc_mul_a(inv_s, {"": sv + tv, "0": arb(1), "1": arb(1)}, mw), jp, mw)
        if bool(tv < 1):
            jp = j_all_a(sv, tv + 1, mw)
            inv_t = {"1" * k: arb((-1)**k) / tv**(k + 1) for k in range(mw + 1)}
            return nc_mul_a(nc_mul_a(inv_t, {"": sv + tv, "0": arb(1), "1": arb(1)}, mw), jp, mw)
        jh1 = j_half(sv, tv, mw)
        jh2 = j_half(tv, sv, mw)
        jh2_f = {flip_word(w): v for w, v in jh2.items()}
        return nc_add_a(jh1, nc_mul_a(jh2_f, z01_4, mw))

    def dj_a(jd, ch):
        return {
            w: sum((m * jd[ww] for ww, m in sh_counts(ch, w).items()), arb(0))
            for w in words_upto(3)
        }

    def psi1_coeffs(a: arb, b: arb) -> dict[str, arb]:
        ab = a + b
        return {
            "": arb(3) / ab**2 - a**2 * z3_a / ab,
            "0": (a - 4 * b) / ab**2,
            "1": (b - 4 * a) / ab**2,
            "01": (5 * a**2 + 12 * a * b + 5 * b**2) / ab**2,
            "10": (5 * a**2 + 12 * a * b + 5 * b**2) / ab**2,
            "00": -2 * a * (3 * a + 4 * b) / ab**2,
            "11": -2 * b * (4 * a + 3 * b) / ab**2,
            "001": a * (3 * a + 2 * b) / ab,
            "010": a * (3 * a + 2 * b) / ab,
            "100": 2 * a**2 / ab,
            "000": -4 * a**2 / ab,
            "101": b * (2 * a + 3 * b) / ab,
            "110": b * (2 * a + 3 * b) / ab,
            "011": 2 * b**2 / ab,
            "111": -4 * b**2 / ab,
        }

    def d_psi1_coeffs(a: sp.Rational, b: sp.Rational, da: int, db: int) -> dict[str, arb]:
        # Exact dual-number differentiation of psi1_coeffs(a, b)
        sa, sb = sp.symbols("sa sb")
        ab = sa + sb
        z3s = sp.Symbol("z3s")
        raw = {
            "": 3 / ab**2 - sa**2 * z3s / ab,
            "0": (sa - 4 * sb) / ab**2, "1": (sb - 4 * sa) / ab**2,
            "01": (5 * sa**2 + 12 * sa * sb + 5 * sb**2) / ab**2,
            "10": (5 * sa**2 + 12 * sa * sb + 5 * sb**2) / ab**2,
            "00": -2 * sa * (3 * sa + 4 * sb) / ab**2,
            "11": -2 * sb * (4 * sa + 3 * sb) / ab**2,
            "001": sa * (3 * sa + 2 * sb) / ab, "010": sa * (3 * sa + 2 * sb) / ab,
            "100": 2 * sa**2 / ab, "000": -4 * sa**2 / ab,
            "101": sb * (2 * sa + 3 * sb) / ab, "110": sb * (2 * sa + 3 * sb) / ab,
            "011": 2 * sb**2 / ab, "111": -4 * sb**2 / ab,
        }
        out = {}
        for w, ex in raw.items():
            dex = sp.cancel(da * ex.diff(sa) + db * ex.diff(sb))
            num, den = sp.fraction(dex)
            # Evaluate at exact rational (a, b) via Fraction
            require(not den.has(z3s), "unexpected z3 in denominator")
            num_e = sp.expand(num.subs({sa: a, sb: b}))
            c0 = sp.Rational(num_e.subs(z3s, 0))
            c1 = sp.Rational(num_e.coeff(z3s))
            require(sp.expand(num_e - (c0 + c1 * z3s)) == 0, "unexpected z3 degree")
            dv = sp.Rational(sp.expand(den.subs({sa: a, sb: b})))
            out[w] = (arb(c0.p) / c0.q + (arb(c1.p) / c1.q) * z3_a) / (arb(dv.p) / dv.q)
        return out

    def a_ven_and_deriv(af: sp.Rational, bf: sp.Rational):
        aa, bb = arb(af.p) / af.q, arb(bf.p) / bf.q
        jd = j_all_a(aa, bb, 4)
        jda, jdb = dj_a(jd, "0"), dj_a(jd, "1")
        pc = psi1_coeffs(aa, bb)
        pca = d_psi1_coeffs(af, bf, 1, 0)
        pcb = d_psi1_coeffs(af, bf, 0, 1)
        a1_v = sum((pc[w] * jd[w] for w in pc), arb(0))
        a1_da = sum((pca[w] * jd[w] + pc[w] * jda[w] for w in pc), arb(0))
        a1_db = sum((pcb[w] * jd[w] + pc[w] * jdb[w] for w in pc), arb(0))
        ab = aa + bb
        a0_v = -jd[""] / ab
        a0_da = -jda[""] / ab + jd[""] / ab**2
        a0_db = -jdb[""] / ab + jd[""] / ab**2
        return jd, (a0_v, a0_da, a0_db), (a1_v, a1_da, a1_db)

    sf, tf = sp.Rational(1, 3), sp.Rational(1, 5)
    uf = -sf - tf
    sv, tv, uv = arb(1) / 3, arb(1) / 5, arb(-8) / 15
    j_st, a0_u, a1_u = a_ven_and_deriv(sf, tf)  # args (s, t)
    _, a0_t, a1_t = a_ven_and_deriv(sf, uf)     # args (s, u)
    _, a0_s, a1_s = a_ven_and_deriv(tf, uf)     # args (t, u)

    # Convert (val, d_arg1, d_arg2) to (val, d_s, d_t)
    def to_st(trip, kind):
        v, d1, d2 = trip
        if kind == "u":
            return (v, d1, d2)
        if kind == "t":
            return (v, d1 - d2, -d2)
        return (v, -d2, d1 - d2)

    a0d = {"s": to_st(a0_s, "s"), "t": to_st(a0_t, "t"), "u": to_st(a0_u, "u")}
    a1d = {"s": to_st(a1_s, "s"), "t": to_st(a1_t, "t"), "u": to_st(a1_u, "u")}

    def apply_da(trip, a):
        _, ds_, dt_ = trip
        if a == "s":
            return dt_
        if a == "t":
            return -ds_
        return ds_ - dt_

    # Compute B_0 at O(g^0) and O(g^1)
    ang = {"s": sv, "t": tv, "u": uv}
    b0_0, b0_1 = arb(0), arb(0)
    for a, b, c in [("s", "t", "u"), ("t", "u", "s"), ("u", "s", "t")]:
        sa, ca = (pi_a * ang[a]).sin(), (pi_a * ang[a]).cos()
        b0_0 += -sa / pi_a * a0d[b][0] * a0d[c][0]
        b0_0 += ca / pi_a**2 * (a0d[c][0] * apply_da(a0d[b], a) - a0d[b][0] * apply_da(a0d[c], a))
        b0_1 += -sa / pi_a * (a0d[b][0] * a1d[c][0] + a1d[b][0] * a0d[c][0])
        b0_1 += ca / pi_a**2 * (
            a0d[c][0] * apply_da(a1d[b], a) + a1d[c][0] * apply_da(a0d[b], a)
            - a0d[b][0] * apply_da(a1d[c], a) - a1d[b][0] * apply_da(a0d[c], a)
        )

    # Compute K, M_X, M_Yt, and A_VS^(1) at (1/3, 1/5)
    csv, ctv, cuv = (pi_a * sv).cot(), (pi_a * tv).cot(), (pi_a * uv).cot()
    z01_3 = {w: v for w, v in z01_4.items() if len(w) <= 3}
    z10_3 = {flip_word(w): v for w, v in z01_3.items()}
    cot_s_a = lambda c, ch: {
        "": c, ch: -pi_a * (1 + c**2), ch * 2: pi_a**2 * c * (1 + c**2),
        ch * 3: -pi_a**3 * (1 + c**2) * (1 + 3 * c**2) / 3,
    }
    kinv_a = {
        w: pi_a * v
        for w, v in nc_add_a(cot_s_a(csv, "0"), nc_mul_a(nc_mul_a(z10_3, cot_s_a(ctv, "1")), z01_3)).items()
    }
    k_a = nc_inv_a(kinv_a, 3)
    sin0_a = {"": arb(1), "0": pi_a * csv, "00": -pi_a**2 / 2, "000": -pi_a**3 * csv / 6}
    sin1_a = nc_mul_a(nc_mul_a(z10_3, {"": arb(1), "1": pi_a * ctv, "11": -pi_a**2 / 2, "111": -pi_a**3 * ctv / 6}), z01_3)
    mx_a = {w: pi_a * v / (pi_a * sv).sin() for w, v in nc_mul_a(k_a, nc_inv_a(sin0_a, 3)).items()}
    myt_a = {w: pi_a * v / (pi_a * tv).sin() for w, v in nc_mul_a(k_a, nc_inv_a(sin1_a, 3)).items()}
    j_st3 = {w: v for w, v in j_st.items() if len(w) <= 3}
    pc_st = psi1_coeffs(sv, tv)
    jmx = nc_mul_a(j_st3, mx_a)
    jmyt = nc_mul_a(j_st3, myt_a)
    mon_err_t = a1d["t"][0] + sum((pc_st[w] * jmx[w] for w in pc_st), arb(0))
    mon_err_s = a1d["s"][0] + sum((pc_st[w] * jmyt[w] for w in pc_st), arb(0))
    tol_a = arb(1) / (arb(10)**20)
    require(
        mon_err_t.is_finite() and mon_err_t.contains(0) and bool(abs(mon_err_t) < tol_a),
        f"arb mon_t: {mon_err_t}",
    )
    require(
        mon_err_s.is_finite() and mon_err_s.contains(0) and bool(abs(mon_err_s) < tol_a),
        f"arb mon_s: {mon_err_s}",
    )

    jr_a = {w: j_st3[w[::-1]] for w in j_st3}
    i_a = nc_mul_a(nc_mul_a(j_st3, k_a), jr_a)
    st = sv + tv
    avs0 = -sv.gamma() * tv.gamma() * uv.gamma() / ((1 - sv).gamma() * (1 - tv).gamma() * (1 - uv).gamma())
    avs1 = (
        (-3 / st + 2 * sv**2 * z3_a) * i_a[""]
        - (3 * sv - 7 * tv) / (3 * st) * i_a["0"]
        + (7 * sv - 3 * tv) / (3 * st) * i_a["1"]
        + sv * (5 * sv + 8 * tv) / (3 * st) * i_a["00"]
        - (7 * sv**2 + 20 * sv * tv + 7 * tv**2) / (3 * st) * i_a["01"]
        + tv * (8 * sv + 5 * tv) / (3 * st) * i_a["11"]
        + sv**2 * i_a["000"] - sv**2 * i_a["001"] - sv * st * i_a["010"]
        - tv**2 * i_a["011"] - tv * st * i_a["101"] + tv**2 * i_a["111"]
    ) / st**2

    # Compute B_1(Phi_0, Phi_0) using flint.acb.polygamma (exact real part)
    def psi_k(k: int, x: arb) -> arb:
        return flint.acb(x).polygamma(k).real

    ps_ = [psi_k(k, sv) for k in range(3)]
    pt_ = [psi_k(k, tv) for k in range(3)]
    pu_ = [psi_k(k, uv) for k in range(3)]
    ls_, lt_ = ps_[0] - pu_[0], pt_[0] - pu_[0]
    phi0 = -sv.gamma() * tv.gamma() * uv.gamma() / pi_a
    k0v = -(pi_a * sv).sin() * (pi_a * tv).sin() * (pi_a * uv).sin() / pi_a
    c1v = csv + ctv + cuv
    sig2v = sv**2 + sv * tv + tv**2
    # Evaluate B_1 via exact polygamma identities for each term of B_1(Phi_0, Phi_0):
    d2_log = sv * ps_[1] + tv * pt_[1] + uv * pu_[1]
    d2_bil = sv * ls_**2 - 2 * st * ls_ * lt_ + tv * lt_**2
    d2_k0_k0 = 2 * pi_a**2 * (sv * ctv * cuv + tv * csv * cuv + uv * csv * ctv)
    kls, klt = pi_a * (csv - cuv), pi_a * (ctv - cuv)
    d2_k0f2_k0 = (
        2 * d2_log + 4 * d2_bil + d2_k0_k0
        + 4 * (sv * kls * ls_ - st * (kls * lt_ + klt * ls_) + tv * klt * lt_)
    )
    r3_v = (
        sv**2 * (ps_[2] + ps_[1] * (2 * ps_[0] - pt_[0] - pu_[0]))
        + tv**2 * (pt_[2] + pt_[1] * (2 * pt_[0] - pu_[0] - ps_[0]))
        + uv**2 * (pu_[2] + pu_[1] * (2 * pu_[0] - ps_[0] - pt_[0]))
    )
    cd2_log = (ctv + cuv) * ps_[1] + (csv + cuv) * pt_[1] + (csv + ctv) * pu_[1]
    e_log = sv * ls_ + tv * lt_
    e2_log = sv**2 * ps_[1] + tv**2 * pt_[1] + uv**2 * pu_[1]
    b1_v = phi0**2 * (
        k0v * (
            -d2_k0f2_k0 / 6 + d2_k0_k0 / 2 + r3_v
            + (d2_log + d2_bil) + 5 * d2_log
            - pi_a * sig2v * cd2_log
            - pi_a * c1v * (e2_log + 4 * e_log + 8)
        )
        + 2 * pi_a**2 * sig2v
    )
    err0 = b0_0 - avs0
    err1 = b0_1 + b1_v - avs1
    require(err0.is_finite() and err0.contains(0) and bool(abs(err0) < tol_a), f"arb B_0^(0) - A_VS^(0): {err0}")
    require(err1.is_finite() and err1.contains(0) and bool(abs(err1) < tol_a), f"arb B_0^(1)+B_1 - A_VS^(1): {err1}")
    require(
        bool(avs1.rad() < tol_a and b0_1.rad() < tol_a and b1_v.rad() < tol_a and avs0.rad() < tol_a),
        "arb output radius exceeds 10^-20",
    )
    # Also confirm D(i)^2 < 0 (strictly negative off the real line, certifying I[D^2] < 0)
    zi = flint.acb(0, 1)
    # D(z) = cL_01(z) - cL_10(z) = -2(Li_2(z) - Li_2(zb)) - log|z|^2 (log(1-z) - log(1-zb))
    d_at_i = -2 * (zi.polylog(2) - (-zi).polylog(2))  # |i| = 1 so log|i|^2 = 0
    d_sq_i = d_at_i**2
    require(
        d_at_i.is_finite() and d_at_i.real.contains(0) and d_sq_i.imag.contains(0)
        and bool(d_sq_i.real < arb(-10)),
        f"D(i)^2: {d_sq_i}",
    )
    print(
        "[PASS] Check 8: certified arb (50 dps, N=120) at (s,t)=(1/3,1/5): "
        "monodromy and B_0+B_1=A_VS^(1) enclosures contain 0 with |err| < 10^-20; "
        f"A_VS^(0) = {avs0.str(15, radius=False)}, "
        f"A_VS^(1) = {avs1.str(15, radius=False)}, B_0^(1) = {b0_1.str(15, radius=False)}, "
        f"B_1 = {b1_v.str(15, radius=False)}, D(i)^2 = {d_sq_i.real.str(12, radius=False)}."
    )


def main() -> None:
    print(
        f"PC-7975 exact verification | Python {sys.version.split()[0]} | "
        f"SymPy {sp.__version__} | python-flint {flint.__version__}"
    )
    run_checks_1_to_5()
    run_check_6()
    run_check_7()
    run_check_8()
    print("ALL 8 CHECKS PASSED.")


if __name__ == "__main__":
    main()
