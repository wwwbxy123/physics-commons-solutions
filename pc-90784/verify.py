#!/usr/bin/env python3
"""Independent exact and certified-interval verifier for the SU(N) chain proof.

The proof in PROOF.md is purely analytic and does not rely on any numerical
certificate. This companion script checks every algebraic identity (via exact
Laurent polynomials over Z, exact rationals, and SymPy), every finite-size
combinatorial claim (via exact enumeration and dynamic programming), and the
continuum/special-function formulas (via certified python-flint arb/acb ball
arithmetic with explicit tail bounds). No floating-point arithmetic is used.
"""

import argparse
from collections import deque
from fractions import Fraction
import itertools
import re
import sys
import time

import flint
from flint import acb, arb, ctx
import sympy as sp

PREC_RE = re.compile(r"[1-9][0-9]*\Z")
MIN_PREC = 64
MAX_PREC = 4096
DEFAULT_PREC = 192


class VerifyError(Exception):
    """Raised when a verification check fails."""


def require(cond, msg):
    if not cond:
        raise VerifyError(msg)


# ---------------------------------------------------------------------------
# Exact Laurent polynomials over Z in k variables: dict[tuple[int, ...], int]
# ---------------------------------------------------------------------------

def lp_mono(exp, coeff=1):
    if coeff == 0:
        return {}
    return {exp: coeff}


def lp_add(a, b):
    if not a:
        return dict(b)
    if not b:
        return dict(a)
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0) + v
        if nv:
            out[k] = nv
        else:
            out.pop(k, None)
    return out


def lp_sub(a, b):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0) - v
        if nv:
            out[k] = nv
        else:
            out.pop(k, None)
    return out


def lp_neg(a):
    return {k: -v for k, v in a.items()}


def lp_mul(a, b):
    if not a or not b:
        return {}
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            kc = tuple(x + y for x, y in zip(ka, kb))
            nv = out.get(kc, 0) + va * vb
            if nv:
                out[kc] = nv
            else:
                out.pop(kc, None)
    return out


def lp_eq(a, b):
    return a == b


def lp_2sinh(exp):
    """Return e^exp - e^{-exp} = 2 sinh(exp) for a Laurent-monomial exponent."""
    neg = tuple(-x for x in exp)
    return lp_sub(lp_mono(exp, 1), lp_mono(neg, 1))


def lp_2cosh(exp):
    """Return e^exp + e^{-exp} = 2 cosh(exp)."""
    neg = tuple(-x for x in exp)
    return lp_add(lp_mono(exp, 1), lp_mono(neg, 1))


def exp_add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def exp_sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def exp_neg(a):
    return tuple(-x for x in a)


# Sparse linear operators on tuple basis states: dict[in_state, dict[out_state, lp]]

def vec_add_scaled(dst, state, poly):
    if not poly:
        return
    cur = dst.get(state)
    if cur is None:
        dst[state] = dict(poly)
    else:
        nxt = lp_add(cur, poly)
        if nxt:
            dst[state] = nxt
        else:
            del dst[state]


def op_apply_2site(vec, two_op, i, j):
    """Apply a 2-site sparse LP operator to slots (i, j) of a sparse vector."""
    out = {}
    for st, coeff in vec.items():
        pair = (st[i], st[j])
        imgs = two_op.get(pair)
        if not imgs:
            continue
        for (ni, nj), w in imgs.items():
            prod = lp_mul(coeff, w)
            if not prod:
                continue
            lst = list(st)
            lst[i] = ni
            lst[j] = nj
            vec_add_scaled(out, tuple(lst), prod)
    return out


def vec_scale(vec, poly):
    if not poly:
        return {}
    out = {}
    for st, c in vec.items():
        p = lp_mul(c, poly)
        if p:
            out[st] = p
    return out


def vec_add(v1, v2):
    out = {st: dict(c) for st, c in v1.items()}
    for st, c in v2.items():
        vec_add_scaled(out, st, c)
    return out


def vec_sub(v1, v2):
    out = {st: dict(c) for st, c in v1.items()}
    for st, c in v2.items():
        vec_add_scaled(out, st, lp_neg(c))
    return out


def make_g_lp(r, nvars):
    """Hecke operator g^{(r)} over Z[q^{+-1}, ...], variable 0 is q = e^{-eta}."""
    z = (0,) * nvars
    q_inv = (-1,) + (0,) * (nvars - 1)
    q_pos = (1,) + (0,) * (nvars - 1)
    one = lp_mono(z, 1)
    qi = lp_mono(q_inv, 1)
    tau = lp_sub(qi, lp_mono(q_pos, 1))
    op = {}
    for i in range(1, r + 1):
        for j in range(1, r + 1):
            if i == j:
                op[(i, j)] = {(i, i): qi}
            elif i < j:
                op[(i, j)] = {(j, i): one}
            else:
                op[(i, j)] = {(j, i): one, (i, j): tau}
    return op


def make_p_lp(r, nvars):
    one = lp_mono((0,) * nvars, 1)
    return {(i, j): {(j, i): one} for i in range(1, r + 1) for j in range(1, r + 1)}


def make_2rcheck_lp(r, u_exp):
    """Return 2 * Rcheck^{(r)}(u) = e^u g - e^{-u} g^{-1} (var 0 is q = e^{-eta})."""
    nvars = len(u_exp)
    eta_exp = (-1,) + (0,) * (nvars - 1)
    a2 = lp_2sinh(exp_add(u_exp, eta_exp))
    b2 = lp_2sinh(u_exp)
    sh2 = lp_2sinh(eta_exp)
    cp2 = lp_mul(sh2, lp_mono(u_exp, 1))
    cm2 = lp_mul(sh2, lp_mono(exp_neg(u_exp), 1))
    op = {}
    for i in range(1, r + 1):
        for j in range(1, r + 1):
            if i == j:
                op[(i, j)] = {(i, i): a2}
            elif i < j:
                op[(i, j)] = {(j, i): b2, (i, j): cm2}
            else:
                op[(i, j)] = {(j, i): b2, (i, j): cp2}
    return op


def make_2r_lp(r, u_exp):
    """Return 2 * R^{(r)}(u) = P * (2 * Rcheck^{(r)}(u))."""
    rc = make_2rcheck_lp(r, u_exp)
    out = {}
    for pair, imgs in rc.items():
        out[pair] = {(nj, ni): w for (ni, nj), w in imgs.items() if w}
    return out


def make_2h_lp(r):
    """Return 2 * h(eta) over Z[q^{+-1}] (var 0 is q = e^{-eta})."""
    ch2 = lp_2cosh((-1,))
    sh2 = lp_2sinh((-1,))
    two = lp_mono((0,), 2)
    op = {}
    for i in range(1, r + 1):
        for j in range(1, r + 1):
            if i == j:
                op[(i, j)] = {(i, i): ch2}
            elif i < j:
                op[(i, j)] = {(j, i): two, (i, j): lp_neg(sh2)}
            else:
                op[(i, j)] = {(j, i): two, (i, j): sh2}
    return op


def check_lemma_3_1():
    """Step [2]: Hecke relation, braid relation, YBE, unitarity, intertwining."""
    # g^2 = tau g + I for r = 1..4
    one1 = lp_mono((0,), 1)
    qi1 = lp_mono((-1,), 1)
    q1 = lp_mono((1,), 1)
    tau1 = lp_sub(qi1, q1)
    for r in (1, 2, 3, 4):
        g = make_g_lp(r, 1)
        for st in itertools.product(range(1, r + 1), repeat=2):
            v = {st: one1}
            gv = op_apply_2site(v, g, 0, 1)
            g2v = op_apply_2site(gv, g, 0, 1)
            rhs = vec_add(vec_scale(gv, tau1), v)
            require(g2v == rhs, f"Hecke quadratic failed for r={r}, st={st}")

    # Involution J, 8 explicit braid cases, 13 order types, full 27x27 braid
    g3 = make_g_lp(3, 1)

    def apply_j(vec):
        return {(4 - s[2], 4 - s[1], 4 - s[0]): c for s, c in vec.items()}

    def braid_l(st):
        v = {st: one1}
        return op_apply_2site(op_apply_2site(op_apply_2site(v, g3, 0, 1), g3, 1, 2), g3, 0, 1)

    def braid_r(st):
        v = {st: one1}
        return op_apply_2site(op_apply_2site(op_apply_2site(v, g3, 1, 2), g3, 0, 1), g3, 1, 2)

    for st in itertools.product((1, 2, 3), repeat=3):
        v = {st: one1}
        require(apply_j(apply_j(v)) == v, f"J^2 != I at {st}")
        require(
            apply_j(op_apply_2site(apply_j(v), g3, 0, 1)) == op_apply_2site(v, g3, 1, 2),
            f"J g1 J != g2 at {st}",
        )
        require(braid_l(st) == braid_r(st), f"braid failed at {st}")

    # Verify the 8 explicit representative formulas and 13 order-type coverage
    qi2 = lp_mul(qi1, qi1)
    qi3 = lp_mul(qi2, qi1)
    tau2 = lp_mul(tau1, tau1)
    tau3 = lp_mul(tau2, tau1)
    tqi = lp_mul(tau1, qi1)
    tqi2 = lp_mul(tau1, qi2)
    expected = {
        (1, 1, 1): {(1, 1, 1): qi3},
        (1, 1, 3): {(3, 1, 1): qi1},
        (1, 3, 1): {(1, 3, 1): qi1, (3, 1, 1): tqi},
        (3, 1, 1): {(1, 1, 3): qi1, (1, 3, 1): tqi, (3, 1, 1): tqi2},
        (1, 2, 3): {(3, 2, 1): one1},
        (2, 1, 3): {(3, 1, 2): one1, (3, 2, 1): tau1},
        (2, 3, 1): {(1, 3, 2): one1, (3, 1, 2): tau1, (2, 3, 1): tau1, (3, 2, 1): tau2},
        (3, 2, 1): {
            (1, 2, 3): one1,
            (2, 1, 3): tau1,
            (1, 3, 2): tau1,
            (3, 1, 2): tau2,
            (2, 3, 1): tau2,
            (3, 2, 1): lp_add(tau1, tau3),
        },
    }
    for st, exp_vec in expected.items():
        require(braid_l(st) == exp_vec, f"explicit braid formula mismatch at {st}")
    require(apply_j(expected[(3, 2, 1)]) == expected[(3, 2, 1)], "J-invariance of (3,2,1) failed")

    def order_type(st):
        vals = sorted(set(st))
        return tuple(vals.index(x) for x in st)

    all_types = {order_type(st) for st in itertools.product((1, 2, 3), repeat=3)}
    covered = set()
    for st in expected:
        covered.add(order_type(st))
        covered.add(order_type((4 - st[2], 4 - st[1], 4 - st[0])))
    require(len(all_types) == 13 and covered == all_types, "13 order types not covered")

    # Verify 2*Rcheck(u) == e^u g - e^{-u} (g - tau I) == 2*sinh(u) g + tau e^{-u} I,
    # unitarity, R(0) = sinh(eta) P, and Rcheck'(0) = h(eta) for r = 3, 4
    one2 = lp_mono((0, 0), 1)
    tau2v = lp_2sinh((-1, 0))
    u_e = (0, 1)
    mu_e = (0, -1)
    eta_e = (-1, 0)
    a2_u = lp_2sinh(exp_add(u_e, eta_e))
    a2_mu = lp_2sinh(exp_add(mu_e, eta_e))
    for r in (3, 4):
        g = make_g_lp(r, 2)
        rc_u = make_2rcheck_lp(r, u_e)
        rc_mu = make_2rcheck_lp(r, mu_e)
        r0 = make_2r_lp(r, (0, 0))
        p_op = make_p_lp(r, 2)
        h2 = make_2h_lp(r)
        for st in itertools.product(range(1, r + 1), repeat=2):
            v = {st: one2}
            gv = op_apply_2site(v, g, 0, 1)
            ginv_v = vec_sub(gv, vec_scale(v, tau2v))
            f1 = vec_sub(vec_scale(gv, lp_mono(u_e, 1)), vec_scale(ginv_v, lp_mono(mu_e, 1)))
            f2 = vec_add(vec_scale(gv, lp_2sinh(u_e)), vec_scale(v, lp_mul(tau2v, lp_mono(mu_e, 1))))
            rcv = op_apply_2site(v, rc_u, 0, 1)
            require(rcv == f1 and rcv == f2, f"Rcheck formula mismatch r={r} st={st}")
            # Unitarity: (2 Rcheck(u))(2 Rcheck(-u)) = (2 a(u))(2 a(-u)) I
            uv = op_apply_2site(op_apply_2site(v, rc_mu, 0, 1), rc_u, 0, 1)
            require(uv == vec_scale(v, lp_mul(a2_u, a2_mu)), f"unitarity failed r={r} st={st}")
            # 2 R(0) = 2 sinh(eta) P
            require(
                op_apply_2site(v, r0, 0, 1) == vec_scale(op_apply_2site(v, p_op, 0, 1), tau2v),
                f"R(0) failed r={r} st={st}",
            )
            # d/du (2 Rcheck(u))|_{u=0} = 2 h(eta)
            deriv = {}
            for ost, poly in rcv.items():
                dp = {}
                for (eq, eu), c in poly.items():
                    if eu != 0:
                        dp = lp_add(dp, lp_mono((eq,), c * eu))
                if dp:
                    deriv[ost] = dp
            require(deriv == h2[st], f"Rcheck'(0) != h(eta) r={r} st={st}")
            # Symmetry of h(eta) and h(0) == P (q = 1)
            for ost, poly in h2[st].items():
                require(h2[ost].get(st, {}) == poly, f"h not symmetric r={r}")
            h0 = {ost: sum(poly.values()) for ost, poly in h2[st].items() if sum(poly.values()) != 0}
            require(h0 == {(st[1], st[0]): 2}, f"h(0) != P r={r} st={st}")

    # Braided YBE, standard YBE, P12 P13 P23 = P13 = P23 P13 P12 (r = 3, vars q, U, V)
    one3 = lp_mono((0, 0, 0), 1)
    u3, v3 = (0, 1, 0), (0, 0, 1)
    rc_u = make_2rcheck_lp(3, u3)
    rc_v = make_2rcheck_lp(3, v3)
    rc_uv = make_2rcheck_lp(3, exp_add(u3, v3))
    r_umv = make_2r_lp(3, exp_sub(u3, v3))
    r_u = make_2r_lp(3, u3)
    r_v = make_2r_lp(3, v3)
    p3 = make_p_lp(3, 3)
    for st in itertools.product((1, 2, 3), repeat=3):
        v = {st: one3}
        bl = op_apply_2site(op_apply_2site(op_apply_2site(v, rc_v, 0, 1), rc_uv, 1, 2), rc_u, 0, 1)
        br = op_apply_2site(op_apply_2site(op_apply_2site(v, rc_u, 1, 2), rc_uv, 0, 1), rc_v, 1, 2)
        require(bl == br, f"braided YBE failed at {st}")
        yl = op_apply_2site(op_apply_2site(op_apply_2site(v, r_v, 1, 2), r_u, 0, 2), r_umv, 0, 1)
        yr = op_apply_2site(op_apply_2site(op_apply_2site(v, r_umv, 0, 1), r_u, 0, 2), r_v, 1, 2)
        require(yl == yr, f"standard YBE failed at {st}")
        p13 = op_apply_2site(v, p3, 0, 2)
        pl = op_apply_2site(op_apply_2site(op_apply_2site(v, p3, 1, 2), p3, 0, 2), p3, 0, 1)
        pr = op_apply_2site(op_apply_2site(op_apply_2site(v, p3, 0, 1), p3, 0, 2), p3, 1, 2)
        require(pl == p13 and pr == p13, f"perm identity failed at {st}")

    # Intertwining on (0, 1, 2) in vars (q, W, V1, V2)
    one4 = lp_mono((0, 0, 0, 0), 1)
    w4, v14, v24 = (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
    rc_12 = make_2rcheck_lp(3, exp_sub(v14, v24))
    r_w1 = make_2r_lp(3, exp_sub(w4, v14))
    r_w2 = make_2r_lp(3, exp_sub(w4, v24))
    for st in itertools.product((1, 2, 3), repeat=3):
        v = {st: one4}
        il = op_apply_2site(op_apply_2site(op_apply_2site(v, r_w1, 0, 1), r_w2, 0, 2), rc_12, 1, 2)
        ir = op_apply_2site(op_apply_2site(op_apply_2site(v, rc_12, 1, 2), r_w2, 0, 1), r_w1, 0, 2)
        require(il == ir, f"intertwining failed at {st}")

    print("[2] Lemma 3.1 OK: Hecke r=1..4, 8/13 J-orbit + 27x27 braid, Rcheck/unitarity/h r=3..4, braided/std YBE + intertwining exact")


def check_lemma_3_2():
    """Step [3]: Exact t(0) = (sinh eta)^L S and sinh(eta) t(0)^{-1} t'(0) = H_{N,L}(eta)."""
    one1 = lp_mono((0,), 1)
    sh2 = lp_2sinh((-1,))
    pairs = ((2, 2), (2, 3), (3, 3), (3, 4), (4, 3))
    for n, length in pairs:
        r0 = make_2r_lp(n, (0,))
        h2 = make_2h_lp(n)
        # 2 R'(0) = P (2 h(eta))
        rp0 = {pair: {(nj, ni): w for (ni, nj), w in imgs.items()} for pair, imgs in h2.items()}
        sh2_lm1 = one1
        for _ in range(length - 1):
            sh2_lm1 = lp_mul(sh2_lm1, sh2)
        sh2_l = lp_mul(sh2_lm1, sh2)
        for st in itertools.product(range(1, n + 1), repeat=length):
            t0_v = {}
            tp0_v = {}
            for a0 in range(1, n + 1):
                # Track dual vector (val, deriv) of 2^L * T_0(u) at u = 0
                val = {(a0,) + st: one1}
                der = {}
                for k in range(1, length + 1):
                    der = vec_add(op_apply_2site(der, r0, 0, k), op_apply_2site(val, rp0, 0, k))
                    val = op_apply_2site(val, r0, 0, k)
                for ost, c in val.items():
                    if ost[0] == a0:
                        vec_add_scaled(t0_v, ost[1:], c)
                for ost, c in der.items():
                    if ost[0] == a0:
                        vec_add_scaled(tp0_v, ost[1:], c)
            s_st = (st[-1],) + st[:-1]
            require(t0_v == {s_st: sh2_l}, f"t(0) mismatch (N,L)=({n},{length}) st={st}")
            # Apply S^{-1} to 2^L t'(0) and compare with (2 sinh eta)^{L-1} * (2 H)
            sinv_tp0 = {ost[1:] + (ost[0],): c for ost, c in tp0_v.items()}
            h2_v = {}
            for j in range(length):
                jp = (j + 1) % length
                h2_v = vec_add(h2_v, op_apply_2site({st: one1}, h2, j, jp))
            require(
                sinv_tp0 == vec_scale(h2_v, sh2_lm1),
                f"t'(0) != S H mismatch (N,L)=({n},{length}) st={st}",
            )
            # Check S H |st> == H S |st>
            s_h2_v = {(ost[-1],) + ost[:-1]: c for ost, c in h2_v.items()}
            h2_sv = {}
            for j in range(length):
                jp = (j + 1) % length
                h2_sv = vec_add(h2_sv, op_apply_2site({s_st: one1}, h2, j, jp))
            require(s_h2_v == h2_sv, f"[S, H] != 0 at (N,L)=({n},{length}) st={st}")

    # Confirm orientation sensitivity: on (1, 2, 3), sum h_{j,j+1} != sum h_{j+1,j}
    h2_3 = make_2h_lp(3)
    fwd = {}
    rev = {}
    for j in range(3):
        jp = (j + 1) % 3
        fwd = vec_add(fwd, op_apply_2site({(1, 2, 3): one1}, h2_3, j, jp))
        rev = vec_add(rev, op_apply_2site({(1, 2, 3): one1}, h2_3, jp, j))
    require(fwd != rev, "orientation check failed")
    print(f"[3] Lemma 3.2 OK: t(0)=(sinh eta)^L S, sinh(eta) t(0)^(-1) t'(0)=H, [S,H]=0 exact for {len(pairs)} (N,L) pairs")


# ---------------------------------------------------------------------------
# Exact Fraction helpers for full Claim (A) / Claim (D) / RTT operator checks
# ---------------------------------------------------------------------------

def q_sinh(eu):
    return (eu - Fraction(1, 1) / eu) / 2


def q_weights(eu, q):
    """Return (a, b, c_+, c_-) as exact Fractions for e^u = eu, q = e^{-eta}."""
    e_eta = Fraction(1, 1) / q
    sh_eta = q_sinh(e_eta)
    return (
        q_sinh(eu * e_eta),
        q_sinh(eu),
        sh_eta * eu,
        sh_eta / eu,
    )


def q_apply_r(vec, i, j, w, checked=False):
    """Apply R (or Rcheck if checked) to slots (i, j) of dict[tuple, Fraction]."""
    a, b, cp, cm = w
    out = {}
    for st, c in vec.items():
        if c == 0:
            continue
        x, y = st[i], st[j]
        if x == y:
            terms = (((x, x), a),)
        elif x < y:
            terms = (((y, x), b), ((x, y), cm)) if checked else (((x, y), b), ((y, x), cm))
        else:
            terms = (((y, x), b), ((x, y), cp)) if checked else (((x, y), b), ((y, x), cp))
        for (nx, ny), wt in terms:
            if wt == 0:
                continue
            lst = list(st)
            lst[i] = nx
            lst[j] = ny
            key = tuple(lst)
            nv = out.get(key, Fraction(0)) + c * wt
            if nv:
                out[key] = nv
            else:
                out.pop(key, None)
    return out


def q_apply_p(vec, i, j):
    out = {}
    for st, c in vec.items():
        lst = list(st)
        lst[i], lst[j] = lst[j], lst[i]
        out[tuple(lst)] = c
    return out


def q_scale(vec, s):
    if s == 0:
        return {}
    return {k: v * s for k, v in vec.items() if v * s != 0}


def q_add_into(dst, src, s=Fraction(1)):
    if s == 0:
        return
    for k, v in src.items():
        nv = dst.get(k, Fraction(0)) + v * s
        if nv:
            dst[k] = nv
        else:
            dst.pop(k, None)


def q_apply_tij(qvec, i_out, j_in, eu, exis, q):
    """Apply T_{i_out, j_in}(u; xi) to a sparse vector on Q = (C^r)^{otimes K}."""
    cur = {(j_in,) + st: c for st, c in qvec.items()}
    for k, exi in enumerate(exis, start=1):
        cur = q_apply_r(cur, 0, k, q_weights(eu / exi, q), checked=False)
    return {st[1:]: c for st, c in cur.items() if st[0] == i_out}


def q_apply_b_seq(wvec, qvec, evs, exis, q):
    """Compute B(v_1, ..., v_M)(wvec otimes qvec) on Q."""
    out = {}
    for alphas, wc in wvec.items():
        cur = q_scale(qvec, wc)
        for alpha, ev in zip(reversed(alphas), reversed(evs)):
            cur = q_apply_tij(cur, 1, alpha, ev, exis, q)
            if not cur:
                break
        q_add_into(out, cur)
    return out


def q_apply_sj(wvec, evs, j_idx, q, offset=0):
    """Apply S_j(v) (0-based j_idx) on W-slots starting at offset."""
    cur = dict(wvec)
    for s in range(j_idx - 1, -1, -1):
        w = q_weights(evs[s] / evs[j_idx], q)
        cur = q_scale(q_apply_r(cur, offset + s, offset + s + 1, w, checked=True), Fraction(1) / w[0])
    return cur


def q_apply_sub_mono(w0vec, eu, evs, start_slot, q):
    """Apply R_{0, start+len-1}(u - v_last) ... R_{0, start}(u - v_1)."""
    cur = dict(w0vec)
    for idx, ev in enumerate(evs):
        cur = q_apply_r(cur, 0, start_slot + idx, q_weights(eu / ev, q), checked=False)
    return cur


def q_apply_b_d0(w0vec, qvec, ev_b, eu_d, r, exis, q, d_cache=None):
    """Compute B(ev_b) D_0(eu_d) (w0vec otimes qvec) as dict[(a0, qst), Fraction]."""
    if d_cache is None:
        d_cache = {
            (a0, b0): q_apply_tij(qvec, a0, b0, eu_d, exis, q)
            for b0 in range(2, r + 1)
            for a0 in range(2, r + 1)
        }
    # Group w0vec by b0 = st[0]
    by_b0 = {}
    for st, c in w0vec.items():
        by_b0.setdefault(st[0], {})[st[1:]] = c
    out = {}
    for b0, wsub in by_b0.items():
        for a0 in range(2, r + 1):
            dq = d_cache[(a0, b0)]
            if not dq:
                continue
            res = q_apply_b_seq(wsub, dq, ev_b, exis, q)
            for qst, c in res.items():
                key = (a0, qst)
                nv = out.get(key, Fraction(0)) + c
                if nv:
                    out[key] = nv
                else:
                    out.pop(key, None)
    return out


def check_lemma_3_3():
    """Step [4]: Claim (A)/(D) symbolic brackets, exact RTT/ABA, SymPy phase/BAE."""
    # Symbolic Claim (A) and Claim (D) bracket identities over Z[q^{+-1}, X^{+-1}, Y^{+-1}]
    one3 = lp_mono((0, 0, 0), 1)
    eta = (-1, 0, 0)
    x = (0, 1, 0)
    y = (0, 0, 1)
    mx = exp_neg(x)
    xy = exp_add(x, y)
    mxy = exp_neg(xy)
    sh2 = lp_2sinh(eta)
    a2_x = lp_2sinh(exp_add(x, eta))
    a2_mx = lp_2sinh(exp_add(mx, eta))
    a2_xy = lp_2sinh(exp_add(xy, eta))
    a2_mxy = lp_2sinh(exp_add(mxy, eta))
    b2_x = lp_2sinh(x)
    b2_mx = lp_2sinh(mx)
    b2_y = lp_2sinh(y)
    b2_xy = lp_2sinh(xy)
    b2_mxy = lp_2sinh(mxy)
    cm2_y = lp_mul(sh2, lp_mono(exp_neg(y), 1))
    cm2_mx = lp_mul(sh2, lp_mono(x, 1))
    cm2_xy = lp_mul(sh2, lp_mono(mxy, 1))

    for rw in (1, 2, 3):
        rc_x = make_2rcheck_lp(rw, x)
        rc_mx = make_2rcheck_lp(rw, mx)
        rc_xy = make_2rcheck_lp(rw, xy)
        rc_mxy = make_2rcheck_lp(rw, mxy)
        r_mx = make_2r_lp(rw, mx)
        r_mxy = make_2r_lp(rw, mxy)
        pw = make_p_lp(rw, 3)
        # Claim (A) cleared by b2(x) b2(y) b2(x+y) b2(-x):
        # c_-(y) b(x+y) b(-x) Rcheck(x) + c_-(-x) c_-(x+y) b(x) b(y) I
        # == c_-(y) b(x) b(-x) Rcheck(x+y)
        ca1 = lp_mul(lp_mul(cm2_y, b2_xy), b2_mx)
        ca2 = lp_mul(lp_mul(cm2_mx, cm2_xy), lp_mul(b2_x, b2_y))
        ca3 = lp_mul(lp_mul(cm2_y, b2_x), b2_mx)
        for st in itertools.product(range(1, rw + 1), repeat=2):
            v = {st: one3}
            lhs = vec_add(vec_scale(op_apply_2site(v, rc_x, 0, 1), ca1), vec_scale(v, ca2))
            rhs = vec_scale(op_apply_2site(v, rc_xy, 0, 1), ca3)
            require(lhs == rhs, f"Claim (A) bracket failed rw={rw} st={st}")

        # Claim (D) 3-site identities on (0, 1, 2)
        # Clear by a2(x) a2(x+y) b2(-x) b2(y) b2(x+y) b2(-x-y):
        cd1 = lp_neg(lp_mul(lp_mul(cm2_y, a2_xy), lp_mul(b2_xy, b2_mxy)))
        cd2 = lp_mul(lp_mul(cm2_mx, cm2_xy), lp_mul(lp_mul(a2_x, a2_xy), lp_mul(b2_y, b2_mxy)))
        cd3 = lp_neg(lp_mul(lp_mul(cm2_y, a2_x), lp_mul(b2_mx, b2_xy)))
        for st in itertools.product(range(1, rw + 1), repeat=3):
            v = {st: one3}
            # P02 P01 Rcheck01(-x) == Rcheck12(-x) P02 P01
            p02p01_v = op_apply_2site(op_apply_2site(v, pw, 0, 1), pw, 0, 2)
            l1 = op_apply_2site(op_apply_2site(op_apply_2site(v, rc_mx, 0, 1), pw, 0, 1), pw, 0, 2)
            r1 = op_apply_2site(p02p01_v, rc_mx, 1, 2)
            require(l1 == r1, f"Claim (D) perm 1 failed rw={rw} st={st}")
            # Rcheck02(-x-y) P01 == P01 Rcheck12(-x-y)
            l2 = op_apply_2site(op_apply_2site(v, pw, 0, 1), rc_mxy, 0, 2)
            r2 = op_apply_2site(op_apply_2site(v, rc_mxy, 1, 2), pw, 0, 1)
            require(l2 == r2, f"Claim (D) perm 2 failed rw={rw} st={st}")
            # Full bracket
            t1 = op_apply_2site(op_apply_2site(op_apply_2site(v, r_mx, 0, 1), pw, 0, 2), rc_x, 1, 2)
            t3 = op_apply_2site(op_apply_2site(op_apply_2site(v, rc_xy, 1, 2), pw, 0, 1), r_mxy, 0, 2)
            lhs = vec_add(vec_scale(t1, cd1), vec_scale(p02p01_v, cd2))
            rhs = vec_scale(t3, cd3)
            require(lhs == rhs, f"Claim (D) bracket failed rw={rw} st={st}")

    # Also verify the scalar sinh identity directly
    require(
        lp_eq(
            lp_sub(lp_mul(a2_mx, b2_xy), lp_mul(sh2, b2_y)),
            lp_mul(b2_x, a2_mxy),
        ),
        "Claim (D) scalar sinh identity failed",
    )

    # Exact Fraction check of (BB), (AB), (DB), vacuum action, full Claim (A),
    # full Claim (D), and S_j intertwining for (r, K, M)
    q_val = Fraction(3, 7)
    eu = Fraction(5, 3)
    all_evs = (Fraction(11, 5), Fraction(13, 7), Fraction(17, 11))
    all_exis = (Fraction(2, 1), Fraction(7, 4), Fraction(19, 13))
    # Include K >= M and non-vacuum states with >= M copies of colour 1 so B(v)|q> != 0
    configs = (
        (2, 3, 2, list(itertools.product((1, 2), repeat=3))),
        (3, 3, 2, [(1, 1, 1), (1, 1, 2), (1, 2, 1), (2, 1, 1), (1, 1, 3), (1, 3, 1), (3, 1, 1)]),
        (3, 3, 3, [(1, 1, 1)]),
        (4, 3, 2, [(1, 1, 1), (1, 1, 2), (1, 3, 1), (4, 1, 1)]),
    )
    for r, k_len, m_len, q_states in configs:
        evs = all_evs[:m_len]
        exis = all_exis[:k_len]
        # Vacuum action
        vac = {(1,) * k_len: Fraction(1)}
        lp_val = Fraction(1)
        lm_val = Fraction(1)
        for exi in exis:
            w = q_weights(eu / exi, q_val)
            lp_val *= w[0]
            lm_val *= w[1]
        require(q_apply_tij(vac, 1, 1, eu, exis, q_val) == {(1,) * k_len: lp_val}, "A|vac> failed")
        for al in range(2, r + 1):
            require(q_apply_tij(vac, al, 1, eu, exis, q_val) == {}, "C|vac> != 0")
            for be in range(2, r + 1):
                exp_d = {(1,) * k_len: lm_val} if al == be else {}
                require(q_apply_tij(vac, al, be, eu, exis, q_val) == exp_d, "D|vac> failed")

        # (BB) on selected q_states and all (al, be)
        w_uv = q_weights(evs[0] / evs[1], q_val)
        nz_bb = 0
        for qst in q_states:
            qv = {qst: Fraction(1)}
            for al, be in itertools.product(range(2, r + 1), repeat=2):
                wv = {(al, be): Fraction(1)}
                lhs = q_scale(q_apply_b_seq(wv, qv, (evs[0], evs[1]), exis, q_val), w_uv[0])
                rhs = q_apply_b_seq(
                    q_apply_r(wv, 0, 1, w_uv, checked=True), qv, (evs[1], evs[0]), exis, q_val
                )
                require(lhs == rhs, f"BB failed (r,K)=({r},{k_len})")
                if lhs:
                    nz_bb += 1
        require(nz_bb > 0, f"BB trivially zero for (r,K)=({r},{k_len})")

        w_states = list(itertools.product(range(2, r + 1), repeat=m_len))
        # Precompute S_j intertwining on all w_states
        for j in range(m_len):
            v_perm = (evs[j],) + evs[:j] + evs[j + 1:]
            for wst in w_states:
                wv = {wst: Fraction(1)}
                # t(u; v) wv
                tw = {}
                for a0 in range(2, r + 1):
                    res = q_apply_sub_mono({(a0,) + wst: Fraction(1)}, eu, evs, 1, q_val)
                    for st, c in res.items():
                        if st[0] == a0:
                            q_add_into(tw, {st[1:]: c})
                lhs = q_apply_sj(tw, evs, j, q_val, offset=0)
                sw = q_apply_sj(wv, evs, j, q_val, offset=0)
                rhs = {}
                for a0 in range(2, r + 1):
                    in0 = {(a0,) + st: c for st, c in sw.items()}
                    res = q_apply_sub_mono(in0, eu, v_perm, 1, q_val)
                    for st, c in res.items():
                        if st[0] == a0:
                            q_add_into(rhs, {st[1:]: c})
                require(lhs == rhs, f"S_j intertwining failed (r,M,j)=({r},{m_len},{j})")

        # Claim (A) and Claim (D) on q_states (all w_states, all b0)
        nz_a = 0
        nz_d = 0
        for qst in q_states:
            qv = {qst: Fraction(1)}
            au_q = q_apply_tij(qv, 1, 1, eu, exis, q_val)
            av_q = [q_apply_tij(qv, 1, 1, ev, exis, q_val) for ev in evs]
            du_cache = {
                (a0, b0): q_apply_tij(qv, a0, b0, eu, exis, q_val)
                for b0 in range(2, r + 1)
                for a0 in range(2, r + 1)
            }
            dv_caches = [
                {
                    (a0, b0): q_apply_tij(qv, a0, b0, ev, exis, q_val)
                    for b0 in range(2, r + 1)
                    for a0 in range(2, r + 1)
                }
                for ev in evs
            ]
            for wst in w_states:
                wv = {wst: Fraction(1)}
                bv = q_apply_b_seq(wv, qv, evs, exis, q_val)
                lhs_a = q_apply_tij(bv, 1, 1, eu, exis, q_val)
                prod_w = Fraction(1)
                for ev in evs:
                    w = q_weights(ev / eu, q_val)
                    prod_w *= w[0] / w[1]
                rhs_a = q_scale(q_apply_b_seq(wv, au_q, evs, exis, q_val), prod_w)
                for j in range(m_len):
                    w_uj = q_weights(eu / evs[j], q_val)
                    coef = w_uj[3] / w_uj[1]
                    for k in range(m_len):
                        if k != j:
                            w_kj = q_weights(evs[k] / evs[j], q_val)
                            coef *= w_kj[0] / w_kj[1]
                    vj = evs[:j] + evs[j + 1:]
                    sw = q_apply_sj(wv, evs, j, q_val, offset=0)
                    q_add_into(rhs_a, q_apply_b_seq(sw, av_q[j], (eu,) + vj, exis, q_val), coef)
                require(lhs_a == rhs_a, f"Claim (A) failed (r,K,M)=({r},{k_len},{m_len})")
                if lhs_a:
                    nz_a += 1

                for b0 in range(2, r + 1):
                    lhs_d = {}
                    for a0 in range(2, r + 1):
                        res = q_apply_tij(bv, a0, b0, eu, exis, q_val)
                        for oq, c in res.items():
                            lhs_d[(a0, oq)] = c
                    w0 = {(b0,) + wst: Fraction(1)}
                    prod_d = Fraction(1)
                    for ev in evs:
                        prod_d /= q_weights(eu / ev, q_val)[1]
                    tw0 = q_apply_sub_mono(w0, eu, evs, 1, q_val)
                    rhs_d = q_scale(q_apply_b_d0(tw0, qv, evs, eu, r, exis, q_val, du_cache), prod_d)
                    for j in range(m_len):
                        w_uj = q_weights(eu / evs[j], q_val)
                        coef = -w_uj[3] / w_uj[1]
                        for k in range(m_len):
                            if k != j:
                                coef /= q_weights(evs[j] / evs[k], q_val)[1]
                        vj = evs[:j] + evs[j + 1:]
                        sw0 = q_apply_sj(w0, evs, j, q_val, offset=1)
                        psw0 = q_apply_p(sw0, 0, 1)
                        tpsw0 = q_apply_sub_mono(psw0, evs[j], vj, 2, q_val)
                        q_add_into(
                            rhs_d,
                            q_apply_b_d0(tpsw0, qv, (eu,) + vj, evs[j], r, exis, q_val, dv_caches[j]),
                            coef,
                        )
                    require(lhs_d == rhs_d, f"Claim (D) failed (r,K,M)=({r},{k_len},{m_len})")
                    if lhs_d:
                        nz_d += 1
        require(nz_a > 0 and nz_d > 0, f"Claim (A)/(D) trivially zero for (r,K,M)=({r},{k_len},{m_len})")

    # SymPy phase, Poisson kernel, energy derivative, and BAE factor identities
    xs, et, us, rs = sp.symbols("x eta u r", real=True)
    for s in (1, 2):
        qs = sp.exp(-s * et)
        ratio = sp.sinh(sp.I * xs / 2 + s * et / 2) / sp.sinh(sp.I * xs / 2 - s * et / 2)
        target = -sp.exp(sp.I * xs) * (1 - qs * sp.exp(-sp.I * xs)) / (1 - qs * sp.exp(sp.I * xs))
        require(sp.simplify((ratio - target).rewrite(sp.exp)) == 0, f"phase ratio failed s={s}")
    ps = xs + 2 * sp.atan(rs * sp.sin(xs) / (1 - rs * sp.cos(xs)))
    dps = sp.diff(ps, xs)
    require(sp.simplify(dps - (1 - rs**2) / (1 - 2 * rs * sp.cos(xs) + rs**2)) == 0, "p_s' failed")
    require(
        sp.cancel(
            (
                (1 - sp.exp(-2 * et)) / (1 - 2 * sp.exp(-et) * sp.cos(xs) + sp.exp(-2 * et))
                - sp.sinh(et) / (sp.cosh(et) - sp.cos(xs))
            ).rewrite(sp.exp)
        ) == 0,
        "p_s' sinh/cosh form failed",
    )
    v_sym = sp.I * xs / 2 - et / 2
    fac = sp.sinh(v_sym - us + et) / sp.sinh(v_sym - us)
    logd = sp.sinh(et) * sp.diff(fac, us).subs(us, 0) / fac.subs(us, 0)
    require(
        sp.simplify((logd + 2 * sp.sinh(et)**2 / (sp.cosh(et) - sp.cos(xs))).rewrite(sp.exp)) == 0,
        "energy log-derivative failed",
    )
    # BAE factors (ii) and (iii)
    xj, xk = sp.symbols("xj xk", real=True)
    f_ii = sp.sinh(sp.I * (xk - xj) / 2 - et / 2) / sp.sinh(sp.I * (xk - xj) / 2 + et / 2)
    f_ii_t = sp.sinh(sp.I * (xj - xk) / 2 + et / 2) / sp.sinh(sp.I * (xj - xk) / 2 - et / 2)
    require(sp.simplify(f_ii - f_ii_t) == 0, "BAE factor (ii) failed")
    f_iii = sp.sinh(sp.I * (xk - xj) / 2 + et) / sp.sinh(sp.I * (xj - xk) / 2 + et)
    f_iii_t = -sp.sinh(sp.I * (xj - xk) / 2 - et) / sp.sinh(sp.I * (xj - xk) / 2 + et)
    require(sp.simplify(f_iii - f_iii_t) == 0, "BAE factor (iii) failed")
    ms, ns, ls, js = sp.symbols("m N l j", integer=True)
    require(sp.simplify(ms * (ns - ls + 1) + ms * (ns - ls - 1) - 2 * ms * (ns - ls)) == 0, "M parity failed")
    ml = sp.Symbol("Ml", integer=True)
    require(sp.simplify(sp.expand(sp.exp(2 * sp.pi * sp.I * (js - (ml + 1) / sp.Integer(2)))) - (-1)**(ml - 1)) == 0, "I_j phase failed")

    print(f"[4] Lemma 3.3 OK: Claim (A)/(D) brackets rw=1..3, exact Q RTT/vac/Claim (A)/(D)/S_j on {len(configs)} configs, SymPy phase/BAE/energy")


def multiset_perms(n, m):
    """Generate all distinct tuples in {1, ..., n}^{m*n} with m of each colour."""
    counts = [m] * n
    length = m * n
    cur = [0] * length
    out = []

    def rec(pos):
        if pos == length:
            out.append(tuple(cur))
            return
        for c in range(n):
            if counts[c] > 0:
                counts[c] -= 1
                cur[pos] = c + 1
                rec(pos + 1)
                counts[c] += 1

    rec(0)
    return out


def inv_parity(a):
    inv = 0
    ln = len(a)
    for i in range(ln):
        ai = a[i]
        for j in range(i + 1, ln):
            if ai > a[j]:
                inv += 1
    return -1 if (inv & 1) else 1


def check_lemmas_2_2_and_2_3():
    """Step [5]: Hakobyan sign rule, irreducibility, shift parity, ascent uniqueness."""
    pairs = ((2, 2), (2, 3), (3, 1), (3, 2), (4, 1))
    total_states = 0
    for n, m in pairs:
        length = m * n
        m1 = m * (n - 1)
        shift_sign = -1 if (m1 & 1) else 1
        bm = multiset_perms(n, m)
        total_states += len(bm)
        sig = {a: inv_parity(a) for a in bm}
        a_star = tuple(range(1, n + 1)) * m
        orbit = set()
        cur = a_star
        for _ in range(n):
            orbit.add(cur)
            cur = (cur[-1],) + cur[:-1]
        require(cur == a_star and len(orbit) == n, f"orbit failed (N,m)=({n},{m})")
        max_asc = set()
        for a in bm:
            sa = (a[-1],) + a[:-1]
            require(sig[sa] == shift_sign * sig[a], f"shift sign failed {a}")
            for j in range(length):
                jp = (j + 1) % length
                if a[j] != a[jp]:
                    lst = list(a)
                    lst[j], lst[jp] = lst[jp], lst[j]
                    b = tuple(lst)
                    require(sig[b] == -sig[a], f"swap sign failed {a} j={j}")
            n_asc = sum(1 for j in range(length) if a[j] < a[(j + 1) % length])
            require(n_asc <= m1, f"n_asc > M_1 for {a}")
            if n_asc == m1:
                max_asc.add(a)
        require(max_asc == orbit, f"ascent maximizers != orbit for (N,m)=({n},{m})")
        # BFS connectivity via adjacent distinct swaps
        start = bm[0]
        seen = {start}
        dq = deque([start])
        while dq:
            a = dq.popleft()
            for j in range(length - 1):
                if a[j] != a[j + 1]:
                    lst = list(a)
                    lst[j], lst[j + 1] = lst[j + 1], lst[j]
                    b = tuple(lst)
                    if b not in seen:
                        seen.add(b)
                        dq.append(b)
        require(len(seen) == len(bm), f"graph disconnected for (N,m)=({n},{m})")
    print(f"[5] Lemmas 2.2-2.3 OK: sign rule, shift parity, BFS irreducibility, unique N-orbit on {len(pairs)} pairs ({total_states} states)")


def backward_rows(sp_state, maximal_only=False):
    """Yield (alpha, s_tuple, n_cminus) for all valid rows ending at sp_state."""
    k_len = len(sp_state)
    s = [0] * k_len
    out = []

    def rec(k, hk, ncm):
        if k == 0:
            if hk >= 2:
                out.append((hk, tuple(s), ncm))
            return
        spk = sp_state[k - 1]
        if hk == spk:
            # Type a: (hk, hk) -> (hk, hk)
            if not (maximal_only and hk >= 2):
                s[k - 1] = hk
                rec(k - 1, hk, ncm)
        else:
            # Type b: (hk, spk) -> (hk, spk)
            if not (maximal_only and spk >= 2):
                s[k - 1] = spk
                rec(k - 1, hk, ncm)
            if hk < spk:
                # Type c_+: (spk, hk) -> (hk, spk)
                if not (maximal_only and hk >= 2):
                    s[k - 1] = hk
                    rec(k - 1, spk, ncm)
            else:
                # Type c_-: (spk, hk) -> (hk, spk), here s_k = hk > spk >= 1
                s[k - 1] = hk
                rec(k - 1, spk, ncm + 1)

    rec(k_len, 1, 0)
    return out


def count_grid_dp(s_top, m_rows, maximal_only=False):
    """Exact backward DP from s_top over m_rows to 1^K.

    Returns (total_count, max_ncm, max_count, max_alphas_set).
    """
    k_len = len(s_top)
    # state -> [total_count, max_ncm, max_count, set_of_alphas_up_to_2]
    dp = {s_top: [1, 0, 1, {()}]}
    for _ in range(m_rows):
        nxt = {}
        for st, (tot, mx, mxc, als) in dp.items():
            for alpha, s_prev, ncm in backward_rows(st, maximal_only=maximal_only):
                nmx = mx + ncm
                entry = nxt.get(s_prev)
                if entry is None:
                    new_als = {a + (alpha,) for a in als}
                    nxt[s_prev] = [tot, nmx, mxc, new_als]
                else:
                    entry[0] += tot
                    if nmx > entry[1]:
                        entry[1] = nmx
                        entry[2] = mxc
                        entry[3] = {a + (alpha,) for a in als}
                    elif nmx == entry[1]:
                        entry[2] += mxc
                        if len(entry[3]) < 4:
                            for a in als:
                                entry[3].add(a + (alpha,))
        dp = nxt
    vac = (1,) * k_len
    if vac not in dp:
        return (0, -1, 0, set())
    return tuple(dp[vac])


def check_lemma_3_4():
    """Step [6]: Rescaled R weights and exact vertex-model maximal-c_- uniqueness."""
    th, et = sp.symbols("theta eta", real=True)
    q = sp.exp(-et)
    u = sp.I * th - et / 2
    sc = 2 * sp.exp(-et / 2)
    require(sp.simplify((sc * sp.sinh(u + et) - (sp.exp(sp.I * th) - q * sp.exp(-sp.I * th))).rewrite(sp.exp)) == 0, "tilde_a failed")
    require(sp.simplify((sc * sp.sinh(u) - (-sp.exp(-sp.I * th) + q * sp.exp(sp.I * th))).rewrite(sp.exp)) == 0, "tilde_b failed")
    require(sp.simplify((sc * sp.sinh(et) * sp.exp(u) - (1 - q**2) * sp.exp(sp.I * th)).rewrite(sp.exp)) == 0, "tilde_c+ failed")
    require(sp.simplify((sc * sp.sinh(et) * sp.exp(-u) - sp.exp(et) * (1 - q**2) * sp.exp(-sp.I * th)).rewrite(sp.exp)) == 0, "tilde_c- failed")

    full_pairs = ((2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (4, 1), (5, 1))
    counts_summary = []
    for r, m in full_pairs:
        k_len = m * r
        m_rows = m * (r - 1)
        target_ncm = m_rows * (m_rows - 1) // 2
        a_star = tuple(range(1, r + 1)) * m
        exp_alpha = tuple(range(2, r + 1)) * m
        tot, mx, mxc, als = count_grid_dp(a_star, m_rows, maximal_only=False)
        require(tot <= 2 ** (k_len * m_rows), f"total > 2^(KM) for (r,m)=({r},{m})")
        require(mx == target_ncm, f"max c_- {mx} != {target_ncm} for (r,m)=({r},{m})")
        require(mxc == 1 and als == {exp_alpha}, f"non-unique max c_- for (r,m)=({r},{m}): {mxc}, {als}")
        counts_summary.append(f"({r},{m}):{tot}")

    # Also check ALL s^{(M)} in B_{r,m} satisfy tot <= 2^{KM} and max c_- <= C(M, 2)
    for r, m in ((2, 2), (3, 1), (4, 1)):
        k_len = m * r
        m_rows = m * (r - 1)
        target_ncm = m_rows * (m_rows - 1) // 2
        for st in multiset_perms(r, m):
            tot, mx, _, _ = count_grid_dp(st, m_rows, maximal_only=False)
            require(tot <= 2 ** (k_len * m_rows) and mx <= target_ncm, f"upper bound failed {st}")

    # Larger (r, m) via exact maximal-row backward DP
    max_pairs = ((3, 3), (4, 2), (6, 1))
    for r, m in max_pairs:
        m_rows = m * (r - 1)
        target_ncm = m_rows * (m_rows - 1) // 2
        a_star = tuple(range(1, r + 1)) * m
        exp_alpha = tuple(range(2, r + 1)) * m
        tot, mx, mxc, als = count_grid_dp(a_star, m_rows, maximal_only=True)
        require(tot == 1 and mx == target_ncm and mxc == 1 and als == {exp_alpha}, f"max-DP failed ({r},{m})")

    print(f"[6] Lemma 3.4 OK: unique max-c_-=C(M,2) config on {len(full_pairs)} full-DP [{', '.join(counts_summary)}] + {len(max_pairs)} max-DP")


def rat(p, q=1):
    return arb(p) / arb(q)


def arb_ball_from_rad(center, rad):
    """Return certified arb containing [center - rad, center + rad] for rad >= 0."""
    require(rad >= 0, "negative radius")
    return center + arb(0, rad)


def check_continuum_and_theorem(prec):
    """Step [7]: SymPy identities + certified arb/acb checks for Sections 4-6."""
    t, w, ns, ls, om, et, u = sp.symbols("t w N l omega eta u", real=True)
    # q-Cartan recurrence
    lhs_q = (1 + sp.exp(-2 * t)) * sp.sinh((ns - ls) * t)
    rhs_q = sp.exp(-t) * (sp.sinh((ns - ls + 1) * t) + sp.sinh((ns - ls - 1) * t))
    require(sp.simplify((lhs_q - rhs_q).rewrite(sp.exp)) == 0, "q-Cartan failed")
    # K_l simple-pole residues (symbolic in N, l and concrete N = 2, 3, 4):
    # verify den(z_k) == 0, den'(z_k) == +- 2 pi i sin(pi l / N) != 0, num(z_k)/den'(z_k).
    z = sp.Symbol("z")
    num_k = sp.sin(sp.pi * ls / ns) * sp.exp(-sp.I * om * z)
    den_k = 2 * ns * (sp.cosh(sp.pi * z / ns) - sp.cos(sp.pi * ls / ns))
    dden_k = sp.diff(den_k, z)
    for z0, sgn, exp_r in (
        (sp.I * ls, 1, sp.exp(ls * om) / (2 * sp.pi * sp.I)),
        (sp.I * (2 * ns - ls), -1, -sp.exp((2 * ns - ls) * om) / (2 * sp.pi * sp.I)),
    ):
        require(sp.simplify(den_k.subs(z, z0).rewrite(sp.exp)) == 0, "K_l pole den != 0")
        dd0 = dden_k.subs(z, z0)
        require(
            sp.simplify((dd0 - sgn * 2 * sp.pi * sp.I * sp.sin(sp.pi * ls / ns)).rewrite(sp.exp)) == 0,
            "K_l pole den' mismatch",
        )
        require(sp.simplify((num_k.subs(z, z0) / dd0 - exp_r).rewrite(sp.exp)) == 0, "K_l residue mismatch")
    for n_val in (2, 3, 4):
        for l_val in range(1, n_val):
            require(sp.sin(sp.pi * l_val / n_val) > 0, f"sin <= 0 at {n_val},{l_val}")
    c_ratio = (sp.exp(ls * om) - sp.exp((2 * ns - ls) * om)) / (1 - sp.exp(2 * ns * om))
    require(sp.simplify((c_ratio - sp.sinh((ns - ls) * om) / sp.sinh(ns * om)).rewrite(sp.exp)) == 0, "contour ratio failed")
    # f_N identities
    fn_lhs = sp.exp(-t) * sp.sinh((ns - 1) * t) / sp.sinh(ns * t)
    fn_rhs = (sp.exp(-2 * t) - sp.exp(-2 * ns * t)) / (1 - sp.exp(-2 * ns * t))
    require(sp.simplify((fn_lhs - fn_rhs).rewrite(sp.exp)) == 0, "f_N(2t) failed")
    for n_val in range(2, 9):
        fn = (sp.exp(-w) - sp.exp(-n_val * w)) / (1 - sp.exp(-n_val * w))
        fn_m = 1 - 1 / (1 + sum(sp.exp(-k * w) for k in range(1, n_val)))
        require(sp.simplify(fn - fn_m) == 0, f"f_N monotone form failed N={n_val}")
    # Energy lower bound, AM-GM sine identity, rho_min algebra, h-P norm identity
    require(sp.simplify((2 * sp.sinh(et)**2 / (sp.cosh(et) + 1) - (sp.exp(et) + sp.exp(-et) - 2)).rewrite(sp.exp)) == 0, "energy lb failed")
    require(sp.simplify(sp.expand_trig(sp.sin(sp.pi * (ls - 1) / ns) + sp.sin(sp.pi * (ls + 1) / ns) - 2 * sp.sin(sp.pi * ls / ns) * sp.cos(sp.pi / ns))) == 0, "sine id failed")
    require(sp.simplify(1 / ns - 2 / (4 * ns - 1) - 1 / (3 * ns) - (2 * ns - 2) / (3 * ns * (4 * ns - 1))) == 0, "rho_min frac failed")
    require(sp.simplify((sp.sinh(et) - (sp.cosh(et) - 1) - (1 - sp.exp(-et))).rewrite(sp.exp)) == 0, "h-P norm id failed")
    # Exact SymPy integrals for N = 2, 3, 4
    require(sp.simplify(1 - 2 * sp.integrate(1 / (1 + u), (u, 0, 1)) - (1 - 2 * sp.log(2))) == 0, "e_0(2) failed")
    require(sp.simplify(1 - 2 * sp.integrate((1 + u) / (1 + u + u**2), (u, 0, 1)) - (1 - sp.log(3) - sp.pi / (3 * sp.sqrt(3)))) == 0, "e_0(3) failed")
    require(sp.simplify(1 - 2 * sp.integrate((1 + u + u**2) / (1 + u + u**2 + u**3), (u, 0, 1)) - (1 - sp.Rational(3, 2) * sp.log(2) - sp.pi / 4)) == 0, "e_0(4) failed")

    # Certified arb/acb checks
    pi = arb.pi()
    tol = arb(1) / (arb(2) ** (prec // 2))
    rho_checks = 0
    for n_val in (2, 3, 4, 5):
        eta1 = arb(4 * n_val).log()
        for eta_num, eta_den in ((1, 5), (1, 1), (3, 1), (5, 1)):
            eta_a = rat(eta_num, eta_den)
            q_a = (-eta_a).exp()
            # Choose Fourier truncation T so q^{T+1} <= 2^{-prec}
            t_four = int((prec * eta_den) // eta_num) + 10
            # Choose Poisson truncation K so (2 pi K - pi)/eta >= (N/pi) * max(ln 4, prec)
            k_pois = int((n_val * prec * eta_num) // (6 * eta_den)) + 10
            rmin_1 = arb(1) / (6 * pi * n_val)
            rmin_2 = (pi / n_val).sin() / (2 * n_val * eta1 * ((pi * pi / (n_val * eta_a)).cosh() + 1))
            rmin = rmin_1.min(rmin_2)
            for l_val in range(1, n_val):
                s_l = (pi * l_val / n_val).sin()
                c_l = (pi * l_val / n_val).cos()
                for x_a in (arb(0), pi / 3, pi):
                    # Fourier series + explicit tail
                    fs = rat(n_val - l_val, n_val) / (2 * pi)
                    for nn in range(1, t_four + 1):
                        rh = ((n_val - l_val) * nn * eta_a).sinh() / (n_val * nn * eta_a).sinh()
                        fs += rh * (nn * x_a).cos() / pi
                    f_tail = (q_a ** (t_four + 1)) / (pi * (1 - q_a))
                    fs_enc = arb_ball_from_rad(fs, f_tail)
                    # Poisson sum + explicit tail (for |k| > k_pois)
                    ps_sum = arb(0)
                    for kk in range(-k_pois, k_pois + 1):
                        tt = (x_a + 2 * pi * kk) / eta_a
                        ps_sum += s_l / (2 * n_val * eta_a * ((pi * tt / n_val).cosh() - c_l))
                    t_min = (2 * pi * (k_pois + 1) - pi) / eta_a
                    require(pi * t_min / n_val >= arb(4).log(), "Poisson tail threshold failed")
                    ratio_p = (-2 * pi * pi / (n_val * eta_a)).exp()
                    p_tail = 2 * (arb(2) / (n_val * eta_a)) * (-pi * t_min / n_val).exp() / (1 - ratio_p)
                    ps_enc = arb_ball_from_rad(ps_sum, p_tail)
                    require(fs_enc.overlaps(ps_enc), f"rho != g at N={n_val},l={l_val},eta={eta_num}/{eta_den}")
                    require(abs(fs_enc - ps_enc) < tol, f"rho-g wide at N={n_val},l={l_val}")
                    require(ps_enc >= rmin, f"rho < rho_min at N={n_val},l={l_val},eta={eta_num}/{eta_den}")
                    rho_checks += 1

    # Certified acb.integral of K_l(t) e^{-i omega t} on [-R, R] + tail
    ft_checks = 0
    for n_val in (3, 4):
        r_cut = n_val * (prec // 3 + 6)
        r_a = arb(r_cut)
        require(pi * r_a / n_val >= arb(4).log(), "FT tail threshold failed")
        # 2 * int_R^inf (2/N) e^{-pi t / N} dt = (4/pi) e^{-pi R / N}
        ft_tail = (arb(4) / pi) * (-pi * r_a / n_val).exp()
        for l_val in (1, 2):
            s_l = acb((pi * l_val / n_val).sin())
            c_l = acb((pi * l_val / n_val).cos())
            for om_num, om_den in ((0, 1), (1, 2), (3, 2)):
                om_a = rat(om_num, om_den)
                om_c = acb(om_a)

                def integrand(zz, _analytic, _n=n_val, _s=s_l, _c=c_l, _om=om_c):
                    return _s * (acb(0, -1) * _om * zz).exp() / (2 * _n * ((acb.pi() * zz / _n).cosh() - _c))

                ft_goal = arb(1) / (arb(2) ** (prec // 2 + 16))
                val = acb.integral(integrand, acb(-r_cut), acb(r_cut), rel_tol=ft_goal, abs_tol=ft_goal)
                re_enc = arb_ball_from_rad(val.real, ft_tail)
                im_enc = arb_ball_from_rad(val.imag, ft_tail)
                if om_num == 0:
                    exact = rat(n_val - l_val, n_val)
                else:
                    exact = ((n_val - l_val) * om_a).sinh() / (n_val * om_a).sinh()
                require(re_enc.overlaps(exact) and im_enc.overlaps(arb(0)), f"FT mismatch N={n_val},l={l_val}")
                require(abs(re_enc - exact) < tol and abs(im_enc) < tol, f"FT wide N={n_val},l={l_val}")
                ft_checks += 1

    # Certified 3-form agreement of e_0(N) for N = 2..6
    z2 = arb(2).zeta()
    psi1 = arb(1).digamma()
    e0_strs = []
    for n_val in (2, 3, 4, 5, 6):
        e_dig = 1 - rat(2, n_val) * (psi1 - rat(1, n_val).digamma())
        t_z = prec + 10
        e_z = arb(-1)
        for k in range(2, t_z + 1):
            term = 2 * arb(k).zeta() / (arb(n_val) ** k)
            e_z = e_z + term if (k % 2 == 0) else e_z - term
        # Tail: 2 sum_{k >= T+1} zeta(k)/N^k <= 2 zeta(2) / (N^T (N - 1))
        z_tail = 2 * z2 / ((arb(n_val) ** t_z) * (n_val - 1))
        e_z_enc = arb_ball_from_rad(e_z, z_tail)

        def u_int(zz, _analytic, _n=n_val):
            num = acb(0)
            den = acb(0)
            pw = acb(1)
            for k in range(_n):
                den += pw
                if k < _n - 1:
                    num += pw
                pw *= zz
            return num / den

        u_goal = arb(1) / (arb(2) ** (prec - 24))
        iv = acb.integral(u_int, acb(0), acb(1), rel_tol=u_goal, abs_tol=u_goal)
        require(iv.imag.overlaps(arb(0)) and abs(iv.imag) < tol, f"e_0({n_val}) imag nonzero")
        e_int = 1 - 2 * iv.real
        require(e_dig.overlaps(e_z_enc) and e_dig.overlaps(e_int), f"e_0({n_val}) forms disagree")
        require(abs(e_dig - e_z_enc) < tol and abs(e_dig - e_int) < tol, f"e_0({n_val}) diff wide")
        if prec >= 192:
            tol40 = arb(1) / (arb(10) ** 40)
            require(abs(e_dig - e_z_enc) < tol40 and abs(e_dig - e_int) < tol40, f"e_0({n_val}) 3-form > 1e-40")
        # Elementary bounds and problem-statement intervals
        require(e_dig > arb(-1) and e_dig < arb(-1) + rat(n_val + 1, n_val * n_val), f"e_0({n_val}) trivial bound")
        if n_val == 3:
            require(e_dig > rat(-75120, 100000) and e_dig < rat(-66082, 100000), "e_0(3) interval failed")
            e3_closed = 1 - arb(3).log() - pi / (3 * arb(3).sqrt())
            require(e_dig.overlaps(e3_closed) and abs(e_dig - e3_closed) < tol, "e_0(3) closed failed")
        if n_val == 4:
            require(e_dig > rat(-86827, 100000) and e_dig < rat(-77508, 100000), "e_0(4) interval failed")
        e0_strs.append(f"N={n_val}:{e_dig.str(12, radius=False)}")

    # Integral comparison bound for f_N(2 n eta_0)
    for n_val in (3, 4):
        int_fn = (psi1 - rat(1, n_val).digamma()) / n_val
        for e_num, e_den in ((1, 10), (1, 2)):
            eta0 = rat(e_num, e_den)
            t_s = int((prec * e_den) // (2 * e_num)) + 10
            sm = arb(0)
            for nn in range(1, t_s + 1):
                ww = 2 * nn * eta0
                sm += ((-ww).exp() - (-n_val * ww).exp()) / (1 - (-n_val * ww).exp())
            # 0 < f_N(w) <= (N - 1) e^{-w}
            r_s = (-2 * eta0).exp()
            s_tail = (n_val - 1) * (r_s ** (t_s + 1)) / (1 - r_s)
            rs_enc = 2 * eta0 * arb_ball_from_rad(sm, s_tail)
            diff = int_fn - rs_enc
            require(diff > arb(0) and diff < 2 * eta0 * rat(n_val - 1, n_val), f"integral cmp failed N={n_val}")

    print(f"[7] Sections 4-6 OK: SymPy ids + {rho_checks} rho/Poisson + {ft_checks} FT + e_0 3-form [{', '.join(e0_strs)}]")


def parse_prec(raw):
    if not PREC_RE.match(raw):
        raise argparse.ArgumentTypeError(f"invalid integer precision: {raw!r}")
    val = int(raw)
    if not (MIN_PREC <= val <= MAX_PREC):
        raise argparse.ArgumentTypeError(f"precision must be in [{MIN_PREC}, {MAX_PREC}]")
    return val


def run_selftest():
    """Confirm that require() rejects a violated identity."""
    caught = False
    try:
        require(lp_eq(lp_mono((0,), 1), lp_mono((0,), -1)), "intentional mismatch")
    except VerifyError:
        caught = True
    require(caught, "selftest failed to catch VerifyError")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Exact and certified-interval companion verifier for the SU(N) chain proof.",
        allow_abbrev=False,
    )
    parser.add_argument(
        "--prec",
        type=parse_prec,
        default=DEFAULT_PREC,
        help=f"arb/acb working precision in bits ({MIN_PREC}..{MAX_PREC}, default {DEFAULT_PREC})",
    )
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="also run an internal negative check before the full verification",
    )
    args = parser.parse_args(argv)

    t0 = time.monotonic_ns()
    ctx.threads = 1
    ctx.prec = args.prec
    py_ver = f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}"
    print(f"[1] SU(N) chain companion verifier: prec={args.prec} python={py_ver} sympy={sp.__version__} flint={flint.__version__}")
    try:
        if args.selftest:
            run_selftest()
        check_lemma_3_1()
        check_lemma_3_2()
        check_lemma_3_3()
        check_lemmas_2_2_and_2_3()
        check_lemma_3_4()
        check_continuum_and_theorem(args.prec)
    except VerifyError as exc:
        print(f"ERROR: {exc}")
        print("NOT VERIFIED")
        return 1
    dt_ns = time.monotonic_ns() - t0
    sec = dt_ns // 1_000_000_000
    ms = (dt_ns // 1_000_000) % 1000
    print(f"[8] elapsed={sec}.{ms:03d}s")
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
