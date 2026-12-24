#!/usr/bin/env python3
"""Standalone offline verifier for PC-10287 (exact and certified arithmetic).

Uses only Python standard library (fractions, itertools, sys), SymPy, and
python-flint (arb). Contains zero floating-point literals, zero float() calls,
and zero assert statements; every check goes through require().
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import sys

import flint
from flint import arb, ctx
import sympy as sp

CHECKS = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean gate raising RuntimeError on failure."""
    global CHECKS
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"verification error: {msg}")
    CHECKS += 1


def require_arb_lt(a: arb, b: arb, msg: str) -> None:
    """Verify two finite arb balls satisfy a < b strictly."""
    require(bool(a.is_finite()) and bool(b.is_finite()), f"{msg} (non-finite)")
    require(bool(a < b), msg)


def require_arb_in(x: arb, lo: Fraction, hi: Fraction, msg: str) -> None:
    """Verify a finite arb ball lies strictly inside (lo, hi)."""
    require(bool(x.is_finite()), f"{msg} (non-finite)")
    require(bool(arb_frac(lo) < x) and bool(x < arb_frac(hi)), msg)


def arb_frac(q: Fraction) -> arb:
    """Convert an exact Fraction to an arb ball at current ctx.prec."""
    return arb(q.numerator) / arb(q.denominator)


def ceil_div(a: int, b: int) -> int:
    """Exact ceiling of a / b for a >= 0 and b > 0."""
    require(a >= 0 and b > 0, "ceil_div domain")
    return (a + b - 1) // b


def factorial(n: int) -> int:
    """Exact integer factorial for n >= 0."""
    res = 1
    for i in range(2, n + 1):
        res *= i
    return res


def comb(n: int, k: int) -> int:
    """Exact binomial coefficient for integers n >= 0, k."""
    if k < 0 or k > n:
        return 0
    kk = k if k <= n - k else n - k
    res = 1
    for i in range(kk):
        res = res * (n - i) // (i + 1)
    return res


def catalan(k: int) -> int:
    """Exact k-th Catalan number for k >= 0."""
    return comb(2 * k, k) // (k + 1)


def w_blue(k: int) -> int:
    """Signed Catalan weight (-1)^(k-1) Cat(k-1) for a blue face of degree 2k."""
    sgn = 1 if (k % 2 == 1) else -1
    return sgn * catalan(k - 1)


def fmt_dec(q: Fraction, digits: int) -> str:
    """Format a non-negative Fraction with exact denominator 10**digits."""
    scale = 10 ** digits
    num = q * scale
    require(num.denominator == 1 and num.numerator >= 0, "fmt_dec exact")
    n = num.numerator
    whole = n // scale
    frac = n % scale
    return f"{whole}.{frac:0{digits}d}"


def p_comp(p: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
    """Composition (p o q)(i) = p[q[i]]."""
    return tuple(p[q[i]] for i in range(len(p)))


def p_inv(p: tuple[int, ...]) -> tuple[int, ...]:
    """Inverse of a permutation tuple."""
    out = [0] * len(p)
    for i, v in enumerate(p):
        out[v] = i
    return tuple(out)


def p_cycles(p: tuple[int, ...]) -> list[list[int]]:
    """Cycle decomposition of a permutation tuple."""
    n = len(p)
    seen = [False] * n
    out: list[list[int]] = []
    for i in range(n):
        if not seen[i]:
            cyc: list[int] = []
            x = i
            while not seen[x]:
                seen[x] = True
                cyc.append(x)
                x = p[x]
            out.append(cyc)
    return out


def p_norm(p: tuple[int, ...]) -> int:
    """Reflection length n - #cycles(p)."""
    return len(p) - len(p_cycles(p))


def p_mob(p: tuple[int, ...]) -> int:
    """Non-crossing Moebius function on a permutation."""
    w = 1
    for cyc in p_cycles(p):
        w *= w_blue(len(cyc))
    return w


def max_2sep_int(vals: list[int]) -> int:
    """Exact maximum sum of a 2-separated subset of non-negative integers."""
    prev2 = 0
    prev1 = 0
    for v in vals:
        cand = prev2 + v
        cur = prev1 if prev1 >= cand else cand
        prev2 = prev1
        prev1 = cur
    return prev1


# ---------------------------------------------------------------------------
# Section 1: Bootstrapped weighted sup-norm MLE lower-bound certificates
# ---------------------------------------------------------------------------

def certify_mle_row(
    label: str,
    d: int,
    b: Fraction,
    corner: bool,
    m0: Fraction,
    r_val: Fraction,
    eps: Fraction,
    m_cap: int,
    t_steps: int,
    m1: int,
    j_cut: int,
    s_cache: dict[Fraction, tuple[list[int], Fraction]],
) -> Fraction:
    """Certify one bootstrapped weighted sup-norm MLE lower bound."""
    require(d >= 2 and b > 0 and m0 >= 0 and eps > 0, f"{label}: params")
    require(m_cap >= 4 and t_steps >= 1 and m1 >= 4 * j_cut and j_cut >= 1, f"{label}: dims")
    q = 2 * (d - 1)
    # Monotonicity of A(m) = eps * R^m / (m + m0)^2 for all m >= 2.
    ratio_min = (m0 + 3) / (m0 + 2)
    require(r_val >= ratio_min * ratio_min, f"{label}: R monotonicity")

    # Fixed-denominator upward-rounded bootstrap B_t[m] = b_int[m] / scale_b.
    scale_b = 1 << 40
    bp = b.numerator
    bq = b.denominator
    b_int = [scale_b] * (m_cap + 3)
    for _ in range(t_steps):
        bn = [scale_b] * (m_cap + 3)
        # m = 2: b * (1 + (q - 1) * B[3] + q * B[4])
        num2 = bp * (scale_b + (q - 1) * b_int[3] + q * b_int[4])
        rhs2 = ceil_div(num2, bq)
        bn[2] = b_int[2] if b_int[2] <= rhs2 else rhs2
        for m in range(3, m_cap + 1):
            if m >= 4:
                prods: list[int] = []
                for h in range(2, m - 1):
                    mh = m - h
                    prods.append(b_int[h] * b_int[mh])
                sp_num = max_2sep_int(prods)
            else:
                sp_num = 0
            if corner:
                def_lin = b_int[m] + (q - 1) * b_int[m + 1] + q * b_int[m + 2]
            else:
                def_lin = q * b_int[m + 1] + q * b_int[m + 2]
            # sp_num / scale_b^2 + (bp / bq) * def_lin / scale_b
            # scaled by scale_b: (sp_num * bq + bp * def_lin * scale_b) / (bq * scale_b)
            rhs_m = ceil_div(sp_num * bq + bp * def_lin * scale_b, bq * scale_b)
            val = b_int[m] if b_int[m] <= rhs_m else rhs_m
            prev_idx = m - 1
            if val < bn[prev_idx]:
                val = bn[prev_idx]
            bn[m] = val
        # Check monotonicity and decrease invariants.
        for m in range(2, m_cap + 2):
            require(0 <= bn[m] <= bn[m + 1] <= scale_b, f"{label}: B mono")
            require(bn[m] <= b_int[m], f"{label}: B dec")
        b_int = bn

    # Exact verification of A(m) >= B_T(m) for 2 <= m <= M and A(M + 1) >= 1.
    def a_of(m: int) -> Fraction:
        den = m + m0
        return eps * (r_val ** m) / (den * den)

    r_pow = r_val * r_val
    for m in range(2, m_cap + 1):
        den = m + m0
        am = eps * r_pow / (den * den)
        require(am >= Fraction(b_int[m], scale_b), f"{label}: A({m}) >= B({m})")
        r_pow *= r_val
    den_next = (m_cap + 1) + m0
    a_next = eps * r_pow / (den_next * den_next)
    require(a_next >= 1, f"{label}: A(M+1) >= 1")
    if not corner:
        # Needed for monotonicity of (c/(d-1)) * (1 - A(3)) in d.
        require(a_of(3) <= 1, f"{label}: A(3) <= 1")

    # Precompute upward-rounded S(m) bounds with denominator scale_s = 2^60.
    scale_s = 1 << 60
    if m0 not in s_cache:
        # Write m0 = p0 / q0 so (m + m0) = (q0*m + p0) / q0.
        p0 = m0.numerator
        q0 = m0.denominator
        q0_sq = q0 * q0
        s_arr = [0] * m1
        for m in range(4, m1):
            mm = q0 * m + p0
            mm_sq = mm * mm
            if m < 80:
                vals: list[int] = []
                for h in range(2, m - 1):
                    d1 = q0 * h + p0
                    d2 = q0 * (m - h) + p0
                    dd = d1 * d2
                    vals.append(ceil_div(scale_s * q0_sq * mm_sq, dd * dd))
                s_arr[m] = max_2sep_int(vals)
            else:
                acc = 0
                for j in range(1, m // 4 + 1):
                    h = 2 * j
                    d1 = q0 * h + p0
                    d2 = q0 * (m - h) + p0
                    dd = d1 * d2
                    acc += ceil_div(scale_s * q0_sq * mm_sq, dd * dd)
                s_arr[m] = 2 * acc
        # Exact tail bound for all m >= m1.
        st = Fraction(0)
        for j in range(1, j_cut + 1):
            fac = (m1 + m0) / (m1 - 2 * j + m0)
            term = fac / (2 * j + m0)
            st += term * term
        st += Fraction(4) / (2 * (2 * j_cut + m0))
        s_cache[m0] = (s_arr, 2 * st)

    s_arr, s_tail = s_cache[m0]

    # Contraction factor at m = 2.
    a2 = a_of(2)
    a3 = a_of(3)
    a4 = a_of(4)
    theta_max = (b + b * (q - 1) * a3 + b * q * a4) / a2
    require(theta_max < 1, f"{label}: theta_2 < 1")

    # Contraction factor for 3 <= m < m1.
    r_sq = r_val * r_val
    for m in range(3, m1):
        u1 = (m + m0) / (m + 1 + m0)
        u2 = (m + m0) / (m + 2 + m0)
        if corner:
            df = b + b * (q - 1) * r_val * u1 * u1 + b * q * r_sq * u2 * u2
        else:
            df = b * q * r_val * u1 * u1 + b * q * r_sq * u2 * u2
        th = df + (eps * Fraction(s_arr[m], scale_s) if m >= 4 else Fraction(0))
        require(th < 1, f"{label}: theta_{m} < 1")
        if th > theta_max:
            theta_max = th

    # Contraction factor for all m >= m1.
    if corner:
        df_tail = b + b * (q - 1) * r_val + b * q * r_sq
    else:
        df_tail = b * q * r_val + b * q * r_sq
    th_tail = df_tail + eps * s_tail
    require(th_tail < 1, f"{label}: theta_tail < 1")
    if th_tail > theta_max:
        theta_max = th_tail

    # Round theta_max up to 10^-6 and verify still strictly < 1.
    th_up = Fraction(ceil_div(theta_max.numerator * 1000000, theta_max.denominator), 1000000)
    require(theta_max <= th_up < 1, f"{label}: theta_up < 1")
    return th_up


def check_section1_mle() -> None:
    """Run all MLE lower-bound certificates and Chatterjee (2019) comparison."""
    s_cache: dict[Fraction, tuple[list[int], Fraction]] = {}
    rows = [
        ("d=2", 2, Fraction(1, 12), True, Fraction(3, 2), Fraction(81, 49), Fraction(3, 5), 60, 60),
        ("d>=3", 3, Fraction(1, 20), False, Fraction(5, 2), Fraction(121, 81), Fraction(4, 5), 80, 80),
        ("d=3", 3, Fraction(53, 1000), True, Fraction(3, 1), Fraction(36, 25), Fraction(21, 20), 120, 120),
        ("d>=4", 4, Fraction(1, 27), False, Fraction(7, 2), Fraction(169, 121), Fraction(26, 25), 120, 120),
        ("d=4", 4, Fraction(19, 500), True, Fraction(7, 2), Fraction(169, 121), Fraction(21, 20), 120, 120),
        ("d=5", 5, Fraction(3, 100), True, Fraction(4, 1), Fraction(49, 36), Fraction(11, 10), 120, 120),
        ("d>=10", 10, Fraction(3, 200), False, Fraction(6, 1), Fraction(81, 64), Fraction(27, 20), 150, 150),
        ("d>=100", 100, Fraction(37, 24750), False, Fraction(7, 1), Fraction(100, 81), Fraction(1, 2), 150, 150),
    ]
    parts: list[str] = []
    for label, d, b, corner, m0, r_val, eps, m_cap, t_steps in rows:
        th_up = certify_mle_row(label, d, b, corner, m0, r_val, eps, m_cap, t_steps, 1200, 150, s_cache)
        parts.append(f"{label}:theta<={fmt_dec(th_up, 6)}")
    # Check c = (d - 1) * b relations.
    require(Fraction(3, 200) * 9 == Fraction(27, 200), "d=10 c")
    require(Fraction(37, 24750) * 99 == Fraction(37, 250), "d=100 c")
    require(Fraction(1, 10) < Fraction(53, 1000) * 2 == Fraction(53, 500) < Fraction(1, 9), "d>=3 combined")
    require(Fraction(1, 32) < Fraction(1, 10), "SZZ comparison")

    # Certify max of Chatterjee (2019) Thm. 9.2 uniqueness condition (L = 1):
    # (1 - 4*x - 4*x^3) / (4/x^4 + 4/(1 - x)) < 692/10^7 for all x in (0, 1/4],
    # and > 691/10^7 at x = 19/100 (with 19/100 < 2^(-4/3), i.e. 19^3 * 16 < 100^3).
    x = sp.Symbol("x")
    cap = sp.Rational(692, 10000000)
    # Multiply by x^4 * (1 - x) > 0:
    # 4 * cap * (1 - x + x^4) - x^4 * (1 - x) * (1 - 4*x - 4*x^3) > 0 on [0, 1/4].
    poly_expr = sp.expand(4 * cap * (1 - x + x**4) - x**4 * (1 - x) * (1 - 4 * x - 4 * x**3))
    poly = sp.Poly(poly_expr, x, domain="QQ")
    require(int(poly.count_roots(sp.Rational(0), sp.Rational(1, 4))) == 0, "Chatterjee no root")
    require(bool(poly_expr.subs(x, sp.Rational(0)) > 0), "Chatterjee pos at 0")
    x0 = Fraction(19, 100)
    ch_val = (1 - 4 * x0 - 4 * x0**3) / (4 / (x0**4) + 4 / (1 - x0))
    require(Fraction(691, 10000000) < ch_val < Fraction(692, 10000000), "Chatterjee at 19/100")
    require(16 * (19 ** 3) < 100 ** 3, "19/100 < 2^(-4/3)")
    print("S1_MLE PASS " + " ".join(parts) + " ch_bd_in_(6.91e-5,6.92e-5)")


# ---------------------------------------------------------------------------
# Section 2: NC(r) pinching, NPM/forest lemma, master cancellation, cube k=2
# ---------------------------------------------------------------------------

def dict_cycles(f: dict[str, str]) -> list[list[str]]:
    """Cycle decomposition of a bijection represented as a dict."""
    seen: set[str] = set()
    out: list[list[str]] = []
    for k in sorted(f):
        if k not in seen:
            cyc: list[str] = []
            cur = k
            while cur not in seen:
                seen.add(cur)
                cyc.append(cur)
                cur = f[cur]
            out.append(cyc)
    return out


def dict_inv(f: dict[str, str]) -> dict[str, str]:
    """Inverse of a dict bijection."""
    return {v: k for k, v in f.items()}


class LabeledMap:
    """Bipartite-oriented labeled embedded map in the permutation model."""

    def __init__(
        self,
        ep: list[str],
        em: list[str],
        col: dict[str, str],
        yp: dict[str, str],
        ym: dict[str, str],
        sig: dict[str, str],
        tau: dict[str, str],
    ) -> None:
        self.ep = ep
        self.em = em
        self.col = col
        self.yp = yp
        self.ym = ym
        self.sig = sig
        self.tau = tau

    def stats(
        self,
    ) -> tuple[list[list[str]], list[list[str]], list[list[str]], list[list[str]], list[set[str]]]:
        isig = dict_inv(self.sig)
        itau = dict_inv(self.tau)
        bf_map = {a: isig[self.tau[a]] for a in self.ep}
        vo_map = {b: self.yp[itau[b]] for b in self.em}
        ve_map = {a: self.ym[self.sig[a]] for a in self.ep}
        yf_map = {a: self.ym[self.yp[a]] for a in self.ep}
        bfs = dict_cycles(bf_map)
        vos = dict_cycles(vo_map)
        ves = dict_cycles(ve_map)
        yfs = dict_cycles(yf_map)
        uadj: dict[str, set[str]] = {a: set() for a in self.ep}
        for a in self.ep:
            for nx in (yf_map[a], bf_map[a], ve_map[a]):
                uadj[a].add(nx)
                uadj[nx].add(a)
        seen: set[str] = set()
        comps: list[set[str]] = []
        for a in self.ep:
            if a not in seen:
                comp: set[str] = set()
                stack = [a]
                seen.add(a)
                while stack:
                    cur = stack.pop()
                    comp.add(cur)
                    for nx in uadj[cur]:
                        if nx not in seen:
                            seen.add(nx)
                            stack.append(nx)
                comps.append(comp)
        return bfs, vos, ves, yfs, comps

    def dual_nonsep(self, bfs: list[list[str]], yfs: list[list[str]]) -> bool:
        yf_id: dict[str, int] = {}
        for i, cyc in enumerate(yfs):
            for a in cyc:
                yf_id[a] = i
                yf_id[self.yp[a]] = i
        ny = len(yfs)
        for e in sorted({self.col[a] for a in self.ep}):
            kept = [cyc for cyc in bfs if self.col[cyc[0]] != e]
            nv = ny + len(kept)
            adj: list[list[int]] = [[] for _ in range(nv)]
            for bi, cyc in enumerate(kept):
                u = ny + bi
                for a in cyc:
                    b = self.tau[a]
                    ya = yf_id[a]
                    yb = yf_id[b]
                    adj[u].append(ya)
                    adj[ya].append(u)
                    adj[u].append(yb)
                    adj[yb].append(u)
            seen = {0}
            stack = [0]
            while stack:
                cur = stack.pop()
                for nx in adj[cur]:
                    if nx not in seen:
                        seen.add(nx)
                        stack.append(nx)
            if len(seen) != nv:
                return False
        return True

    def ie_graph(
        self,
        e: str,
        bfs: list[list[str]],
        vos: list[list[str]],
        ves: list[list[str]],
    ) -> tuple[bool, dict[tuple[str, int], tuple[str, int]], dict[str, int], dict[str, int]]:
        vo_id = {b: i for i, cyc in enumerate(vos) for b in cyc}
        ve_id = {a: i for i, cyc in enumerate(ves) for a in cyc}
        parent: dict[tuple[str, int], tuple[str, int]] = {}

        def find(node: tuple[str, int]) -> tuple[str, int]:
            parent.setdefault(node, node)
            while parent[node] != node:
                parent[node] = parent[parent[node]]
                node = parent[node]
            return node

        ok = True
        for bi, cyc in enumerate(bfs):
            if self.col[cyc[0]] != e:
                continue
            bn = ("b", bi)
            for a in cyc:
                b = self.tau[a]
                for vn in (("v", vo_id[b]), ("u", ve_id[a])):
                    r1 = find(bn)
                    r2 = find(vn)
                    if r1 == r2:
                        ok = False
                    else:
                        parent[r1] = r2
        # Flatten all entries so callers can look up roots directly.
        roots = {k: find(k) for k in list(parent)}
        return ok, roots, vo_id, ve_id

    def forest_nonsep(
        self,
        bfs: list[list[str]],
        vos: list[list[str]],
        ves: list[list[str]],
    ) -> bool:
        for e in sorted({self.col[a] for a in self.ep}):
            ok, _, _, _ = self.ie_graph(e, bfs, vos, ves)
            if not ok:
                return False
        return True

    def weight(self, bfs: list[list[str]]) -> int:
        w = 1
        for cyc in bfs:
            w *= w_blue(len(cyc))
        return w

    def unpinch_tree(self, etp: set[str], etm: set[str]) -> LabeledMap:
        itau = dict_inv(self.tau)
        tau0 = dict(self.tau)
        sig0 = dict(self.sig)
        for a in etp:
            b = self.yp[a]
            while b not in etm:
                b = self.yp[itau[b]]
            tau0[a] = b
        for b in etm:
            a = self.ym[b]
            while a not in etp:
                a = self.ym[self.sig[a]]
            sig0[a] = b
        return LabeledMap(self.ep, self.em, self.col, self.yp, self.ym, sig0, tau0)

    def has_arc_on_b(
        self,
        e: str,
        b_cyc: list[str],
        bfs: list[list[str]],
        vos: list[list[str]],
        ves: list[list[str]],
    ) -> bool:
        vo_id = {b: i for i, cyc in enumerate(vos) for b in cyc}
        ve_id = {a: i for i, cyc in enumerate(ves) for a in cyc}
        bv = {("v", vo_id[self.tau[a]]) for a in b_cyc}
        bu = {("u", ve_id[a]) for a in b_cyc}
        require(len(bv) == len(b_cyc) and len(bu) == len(b_cyc), "isolated star distinct")
        for ep in sorted({self.col[a] for a in self.ep}):
            if ep == e:
                continue
            ok, roots, _, _ = self.ie_graph(ep, bfs, vos, ves)
            require(ok, "has_arc_on_b forest")
            for subset in (bv, bu):
                rs = [roots.get(node, node) for node in subset]
                if len(set(rs)) < len(rs):
                    return True
        return False

    def key(self) -> tuple[tuple[tuple[str, str], ...], tuple[tuple[str, str], ...]]:
        return (tuple(sorted(self.sig.items())), tuple(sorted(self.tau.items())))


def enum_pm_npm(
    faces_list: list[tuple[str, list[tuple[str, str, int]]]],
) -> tuple[int, int, list[LabeledMap], int, int]:
    """Enumerate all labeled PM and NPM maps, verifying forest == dual_nonsep."""
    ep: list[str] = []
    em: list[str] = []
    col: dict[str, str] = {}
    yp: dict[str, str] = {}
    ym: dict[str, str] = {}
    for _, seq in faces_list:
        ln = len(seq)
        for i, (eid, c, s) in enumerate(seq):
            col[eid] = c
            neid = seq[(i + 1) % ln][0]
            if s == 1:
                ep.append(eid)
                yp[eid] = neid
            else:
                em.append(eid)
                ym[eid] = neid
    by_p: dict[str, list[str]] = {}
    by_m: dict[str, list[str]] = {}
    for a in ep:
        by_p.setdefault(col[a], []).append(a)
    for b in em:
        by_m.setdefault(col[b], []).append(b)
    if set(by_p) != set(by_m):
        return 0, 0, [], 0, 0
    cols = sorted(by_p)
    for c in cols:
        if len(by_p[c]) != len(by_m[c]):
            return 0, 0, [], 0, 0
    opts = [list(itertools.permutations(by_m[c])) for c in cols]
    pm_cnt = 0
    pm_sum = 0
    npms: list[LabeledMap] = []
    npm_sum = 0
    npm_abs = 0
    for sp_tup in itertools.product(*opts):
        sig: dict[str, str] = {}
        for c, pm in zip(cols, sp_tup):
            for a, b in zip(by_p[c], pm):
                sig[a] = b
        for tp_tup in itertools.product(*opts):
            tau: dict[str, str] = {}
            for c, pm in zip(cols, tp_tup):
                for a, b in zip(by_p[c], pm):
                    tau[a] = b
            mp = LabeledMap(ep, em, col, yp, ym, sig, tau)
            bfs, vos, ves, yfs, comps = mp.stats()
            if len(comps) == 1 and len(vos) + len(ves) - 2 * len(ep) + len(yfs) + len(bfs) == 2:
                w = mp.weight(bfs)
                pm_cnt += 1
                pm_sum += w
                fn = mp.forest_nonsep(bfs, vos, ves)
                dn = mp.dual_nonsep(bfs, yfs)
                require(fn == dn, "forest != dual_nonsep")
                if fn:
                    npms.append(mp)
                    npm_sum += w
                    npm_abs += abs(w)
    return pm_cnt, pm_sum, npms, npm_sum, npm_abs


def check_cube_chiral_k2() -> tuple[int, int, int, int]:
    """Exact enumeration of 3-cube chiral k=2 PM and NPM via F_2^{12}."""
    # 6 outward-oriented faces of {0,1}^3; each edge has multiplicity 2.
    # For k=2, S_2 = {0, 1} (id, swap). At each of the 8 vertices (deg 3),
    # the vertex splits into 2 cycles iff the XOR of its 3 incident bits is 0.
    # Each edge e has 2 blue faces iff sig[e] == tau[e] (d[e] = 0), else 1 (w = -1).
    # Connectedness + planarity: V + F_B = 38 <=> (16 - V) + (24 - F_B) = 2.
    faces = [
        [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)],
        [(0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)],
        [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)],
        [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)],
        [(1, 1, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)],
        [(0, 1, 0), (0, 0, 0), (0, 0, 1), (0, 1, 1)],
    ]
    # Orient each cube edge even -> odd (sum of coords mod 2).
    edge_pos: dict[tuple[tuple[int, int, int], tuple[int, int, int]], int] = {}
    edge_neg: dict[tuple[tuple[int, int, int], tuple[int, int, int]], int] = {}
    for fi, f in enumerate(faces):
        for k in range(4):
            u = f[k]
            v = f[(k + 1) % 4]
            if (u[0] + u[1] + u[2]) % 2 == 0:
                edge_pos[(u, v)] = fi
            else:
                edge_neg[(v, u)] = fi
    edges = sorted(edge_pos)
    require(len(edges) == 12 and set(edge_pos) == set(edge_neg), "cube edges")
    even_v = sorted({u for u, _ in edges})
    odd_v = sorted({v for _, v in edges})
    require(len(even_v) == 4 and len(odd_v) == 4, "cube bipartite")
    even_masks = [sum(1 << i for i, (u, _) in enumerate(edges) if u == w) for w in even_v]
    odd_masks = [sum(1 << i for i, (_, v) in enumerate(edges) if v == w) for w in odd_v]
    fp = [edge_pos[e] for e in edges]
    fn = [edge_neg[e] for e in edges]

    # Precompute d masks of popcount <= 2 (1 + 12 + 66 = 79).
    d_masks = [0]
    for i in range(12):
        d_masks.append(1 << i)
    for i in range(12):
        for j in range(i + 1, 12):
            d_masks.append((1 << i) | (1 << j))
    # Fix gauge on face copies 1..5: K! = (2!)^5 = 32; iterate all 4096 sig
    # directly so no quotient assumption is needed, then divide by 32.
    def is_dual_conn(sig: int, tau: int, skip: int) -> bool:
        parent = list(range(12))

        def find(x: int) -> int:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def union(a: int, b: int) -> None:
            ra = find(a)
            rb = find(b)
            if ra != rb:
                parent[ra] = rb

        for i in range(12):
            if i == skip:
                continue
            sb = (sig >> i) & 1
            tb = (tau >> i) & 1
            a0 = 2 * fp[i]
            b0 = 2 * fn[i]
            union(a0, b0 + sb)
            union(a0 + 1, b0 + (1 ^ sb))
            if sb != tb:
                union(a0, b0 + tb)
        r0 = find(0)
        return all(find(x) == r0 for x in range(12))

    pm_cnt = 0
    pm_sum = 0
    npm_cnt = 0
    npm_sum = 0
    for sig in range(1 << 12):
        odd_e = 0
        for mk in even_masks:
            odd_e += (sig & mk).bit_count() & 1
        if odd_e > 2:
            continue
        for dm in d_masks:
            dc = dm.bit_count()
            if odd_e + dc > 2:
                continue
            tau = sig ^ dm
            odd_o = 0
            for mk in odd_masks:
                odd_o += (tau & mk).bit_count() & 1
            if odd_e + odd_o + dc != 2:
                continue
            if not is_dual_conn(sig, tau, -1):
                continue
            w = 1 if (dc % 2 == 0) else -1
            pm_cnt += 1
            pm_sum += w
            if all(is_dual_conn(sig, tau, i) for i in range(12)):
                npm_cnt += 1
                npm_sum += w
    require(pm_cnt % 32 == 0 and pm_sum % 32 == 0, "cube k=2 PM div 32")
    require(npm_cnt % 32 == 0 and npm_sum % 32 == 0, "cube k=2 NPM div 32")
    return pm_cnt // 32, pm_sum // 32, npm_cnt // 32, npm_sum // 32


def check_section2_mle_maps() -> None:
    """Verify NC(r) pinching, NPM counts, (S_L, S_R) bijection, and cube k=2."""
    # 2a. NC(r) pinching cancellation for r = 1..5.
    for r in range(1, 6):
        gamma = tuple((i + 1) % r for i in range(r))
        nc = [
            p for p in itertools.permutations(range(r))
            if p_norm(p) + p_norm(p_comp(p_inv(p), gamma)) == r - 1
        ]
        require(len(nc) == catalan(r), f"NC({r}) size")
        chains: list[tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...], int]] = []
        for pi in nc:
            ipi = p_inv(pi)
            for rho in nc:
                lam = p_comp(ipi, rho)
                kap = p_comp(p_inv(rho), gamma)
                if p_norm(pi) + p_norm(lam) + p_norm(kap) == r - 1:
                    chains.append((pi, rho, kap, p_mob(lam)))
        require(len(chains) == comb(3 * r, r) // (2 * r + 1), f"NC({r}) chains")
        require(sum(w for _, _, _, w in chains) == 1, f"NC({r}) total=1")
        for pi in nc:
            for i in range(r):
                if pi[i] == (i + 1) % r:
                    continue
                buckets: dict[tuple[tuple[int, ...], ...], int] = {}
                for pi2, _, kap, w in chains:
                    if pi2 != pi:
                        continue
                    rest = tuple(sorted(
                        tuple(sorted(x for x in c if x != i))
                        for c in p_cycles(kap)
                        if any(x != i for x in c)
                    ))
                    buckets[rest] = buckets.get(rest, 0) + w
                require(all(v == 0 for v in buckets.values()), f"NC({r}) v-side")
        for rho in nc:
            for i in range(r):
                if rho[i] == i:
                    continue
                buckets = {}
                for pi, rho2, _, w in chains:
                    if rho2 != rho:
                        continue
                    rest = tuple(sorted(
                        tuple(sorted(x for x in c if x != i))
                        for c in p_cycles(pi)
                        if any(x != i for x in c)
                    ))
                    buckets[rest] = buckets.get(rest, 0) + w
                require(all(v == 0 for v in buckets.values()), f"NC({r}) u-side")

    # 2b. Exact NPM counts on Z^2 (and 2-gon counterexample without simplicity).
    plaqs = {
        "p": [("e1", 1), ("e2", -1), ("e3", 1), ("e4", -1)],
        "pi": [("e4", 1), ("e3", -1), ("e2", 1), ("e1", -1)],
        "q": [("e1", 1), ("f2", -1), ("f3", 1), ("f4", -1)],
        "qi": [("f4", 1), ("f3", -1), ("f2", 1), ("e1", -1)],
        "d2": [("e1", 1), ("e2", -1)],
        "d2i": [("e2", 1), ("e1", -1)],
    }

    def run_case(
        loop: list[tuple[str, int]],
        k_names: list[str],
        k_fact: int,
    ) -> tuple[int, int, int, int, int]:
        fl = [("ext", [(f"L{i}", c, s) for i, (c, s) in enumerate(loop)])]
        for j, pn in enumerate(k_names):
            fl.append((f"P{j}", [(f"P{j}_{i}", c, s) for i, (c, s) in enumerate(plaqs[pn])]))
        pc, ps, npms, ns, na = enum_pm_npm(fl)
        nc_cnt = len(npms)
        for val in (pc, ps, nc_cnt, ns, na):
            require(val % k_fact == 0, "K! divisibility")
        return pc // k_fact, ps // k_fact, nc_cnt // k_fact, ns // k_fact, na // k_fact

    require(run_case(plaqs["p"], ["pi"], 1) == (1, 1, 1, 1, 1), "p k=1")
    require(run_case(plaqs["p"], ["p", "pi", "pi"], 2) == (28, -4, 16, 0, 16), "p k=2")
    require(run_case(plaqs["p"] + plaqs["p"], ["pi", "pi"], 2)[2:4] == (8, 0), "p^2")
    # 1x2 rectangle: p and qi share e1 oppositely -> boundary f4 f3^-1 f2 e2^-1 e3 e4^-1.
    rect12 = [("f4", 1), ("f3", -1), ("f2", 1), ("e2", -1), ("e3", 1), ("e4", -1)]
    require(run_case(rect12 + rect12, ["pi", "pi", "q", "q"], 4)[2:4] == (13, -1), "(1x2)^2")
    require(run_case(plaqs["p"], ["pi", "q", "qi"], 1)[2:4] == (0, 0), "p {pi,q,qi}")
    require(run_case([("e1", 1), ("e1", -1)], [], 1)[2:4] == (1, 1), "ee^-1 K=0")
    require(run_case([("e1", 1), ("e1", -1)], ["p", "pi"], 1)[2:4] == (0, 0), "ee^-1 {p,pi}")
    require(
        run_case([("e1", 1), ("e2", -1), ("e2", 1), ("e1", -1)], ["p", "pi"], 1)[2:4] == (4, 0),
        "e1e2e2^-1e1^-1 {p,pi}",
    )
    require(run_case(plaqs["p"] + [("e1", 1), ("e1", -1)], ["pi"], 1)[2:4] == (3, 1), "p ee^-1")
    # Non-simple 2-gon shows simplicity is essential (NPM sum = 1 != 0).
    require(run_case(plaqs["d2"], ["d2", "d2i", "d2i"], 2)[:4] == (6, -2, 1, 1), "2-gon k=2")

    # 2c. Exact (S_L, S_R) master-cancellation bijection on 6 instances.
    mc_cases = [
        ("ee^-1,{p,pi}", [("e1", 1), ("e1", -1)], [("P0", "p"), ("Q0", "pi")], 1, 0, 1),
        ("e1e2,{p,pi}", [("e1", 1), ("e2", -1), ("e2", 1), ("e1", -1)], [("P0", "p"), ("Q0", "pi")], 1, 0, 1),
        ("p,{p,2pi}", plaqs["p"], [("P0", "p"), ("Q0", "pi"), ("Q1", "pi")], 2, 0, 2),
        ("p,{pi,q,qi}", plaqs["p"], [("Q0", "pi"), ("R0", "q"), ("S0", "qi")], 1, 0, 1),
        ("p^2,{2pi}", plaqs["p"] + plaqs["p"], [("Q0", "pi"), ("Q1", "pi")], 0, 0, 0),
        ("ee^-1,{2p,2pi}", [("e1", 1), ("e1", -1)], [("P0", "p"), ("P1", "p"), ("Q0", "pi"), ("Q1", "pi")], 40, 16, 0),
    ]
    for name, loop_seq, k_list, exp_n, exp_arc, exp_sum in mc_cases:
        e = "e1"
        ext_edges = [(f"L{i}", c, s) for i, (c, s) in enumerate(loop_seq)]
        e1 = "L0"
        pi_seq = ext_edges[1:]
        f1 = pi_seq[0][0]
        flast = pi_seq[len(pi_seq) - 1][0]
        p_faces = {
            fid: [(f"{fid}_{i}", c, s) for i, (c, s) in enumerate(plaqs[pn])]
            for fid, pn in k_list
        }
        minus_sum = 0
        minus_u: dict[object, list[object]] = {}
        minus_pairs: dict[object, tuple[bool, int]] = {}
        for fid, _ in k_list:
            seq = p_faces[fid]
            if seq[3][1] != e or seq[3][2] != -1:
                continue
            g1, g2, g3, be = seq
            fl = [("ext", [g1, g2, g3] + pi_seq)] + [
                (fid2, p_faces[fid2]) for fid2, _ in k_list if fid2 != fid
            ]
            _, _, npms, _, _ = enum_pm_npm(fl)
            for mp in npms:
                bfs, vos, ves, _, _ = mp.stats()
                _, roots, vo_id, ve_id = mp.ie_graph(e, bfs, vos, ves)
                xs = ("u", ve_id[g1[0]])
                ys = ("v", vo_id[f1])
                rx = roots.get(xs, xs)
                if rx != roots.get(ys, ys):
                    continue
                wm = mp.weight(bfs)
                minus_sum += wm
                etp: set[str] = set()
                etm: set[str] = set()
                for bi, cyc in enumerate(bfs):
                    if mp.col[cyc[0]] == e and roots.get(("b", bi), ("b", bi)) == rx:
                        for a in cyc:
                            etp.add(a)
                            etm.add(mp.tau[a])
                m0 = mp.unpinch_tree(etp, etm)
                k0 = (fid, m0.key())
                if k0 not in minus_u:
                    b0, vo0, ve0, yf0, c0 = m0.stats()
                    require(len(c0) == 1 and len(vo0) + len(ve0) - 2 * len(m0.ep) + len(yf0) + len(b0) == 2, name)
                    require(m0.forest_nonsep(b0, vo0, ve0), name)
                    bcs = [cyc for cyc in b0 if set(cyc) == etp]
                    require(len(bcs) == 1, name)
                    bc = bcs[0]
                    arc = m0.has_arc_on_b(e, bc, b0, vo0, ve0)
                    wr = 1
                    for cyc in b0:
                        if cyc != bc:
                            wr *= w_blue(len(cyc))
                    minus_u[k0] = [fid, m0, 0, 0 if arc else wr, arc, wr, bc]
                minus_u[k0][2] = int(minus_u[k0][2]) + wm  # type: ignore[arg-type]
        for rec in minus_u.values():
            fid = str(rec[0])
            m0 = rec[1]
            require(isinstance(m0, LabeledMap), name)
            sw = int(rec[2])  # type: ignore[arg-type]
            ew = int(rec[3])  # type: ignore[arg-type]
            arc = bool(rec[4])
            wr = int(rec[5])  # type: ignore[arg-type]
            bc = list(rec[6])  # type: ignore[arg-type]
            require(sw == ew, f"{name}: minus pinching")
            g1, _, g3, be = p_faces[fid]
            b = be[0]
            ep = m0.ep + [e1]
            em = m0.em + [b]
            col = dict(m0.col)
            col[e1] = e
            col[b] = e
            yp = dict(m0.yp)
            ym = dict(m0.ym)
            yp[g3[0]] = b
            yp[e1] = f1
            ym[flast] = e1
            ym[b] = g1[0]
            sig = dict(m0.sig)
            tau = dict(m0.tau)
            sig[e1] = b
            tau[e1] = b
            mhat = LabeledMap(ep, em, col, yp, ym, sig, tau)
            _, voh, veh, _, _ = mhat.stats()
            ve_e1 = [cyc for cyc in veh if e1 in cyc][0]
            ap_list = [a for a in bc if a in ve_e1]
            vo_b = [cyc for cyc in voh if b in cyc][0]
            a_list = [a for a in bc if tau[a] in vo_b]
            require(len(ap_list) == 1 and len(a_list) == 1, f"{name}: unique corners")
            ap = ap_list[0]
            a = a_list[0]
            sig[e1], sig[ap] = sig[ap], sig[e1]
            tau[e1], tau[a] = tau[a], tau[e1]
            ms = LabeledMap(ep, em, col, yp, ym, sig, tau)
            bs, vos, ves, yfs, cs = ms.stats()
            require(len(cs) == 2 and len(vos) + len(ves) - 2 * len(ep) + len(yfs) + len(bs) == 4, name)
            require(ms.forest_nonsep(bs, vos, ves) and ((e1 in cs[0]) != (a in cs[0])), name)
            require(tau[a] == b, name)
            pk = (ms.key(), a)
            require(pk not in minus_pairs, f"{name}: minus inj")
            minus_pairs[pk] = (arc, wr)

        plus_sum = 0
        plus_u: dict[object, list[object]] = {}
        plus_pairs: dict[object, tuple[bool, int]] = {}
        for fid, _ in k_list:
            seq = p_faces[fid]
            if seq[0][1] != e or seq[0][2] != 1:
                continue
            ae, h1, h2, h3 = seq
            fl = [("ext", [ext_edges[0], h1, h2, h3, ae] + pi_seq)] + [
                (fid2, p_faces[fid2]) for fid2, _ in k_list if fid2 != fid
            ]
            _, _, npms, _, _ = enum_pm_npm(fl)
            for mp in npms:
                bfs, vos, ves, _, _ = mp.stats()
                _, roots, _, _ = mp.ie_graph(e, bfs, vos, ves)
                b1 = [i for i, cyc in enumerate(bfs) if e1 in cyc][0]
                b2 = [i for i, cyc in enumerate(bfs) if ae[0] in cyc][0]
                r1 = roots.get(("b", b1), ("b", b1))
                if r1 != roots.get(("b", b2), ("b", b2)):
                    continue
                wm = mp.weight(bfs)
                plus_sum += wm
                etp = set()
                etm = set()
                for bi, cyc in enumerate(bfs):
                    if mp.col[cyc[0]] == e and roots.get(("b", bi), ("b", bi)) == r1:
                        for a in cyc:
                            etp.add(a)
                            etm.add(mp.tau[a])
                m0 = mp.unpinch_tree(etp, etm)
                k0 = (fid, m0.key())
                if k0 not in plus_u:
                    b0, vo0, ve0, yf0, c0 = m0.stats()
                    require(len(c0) == 1 and len(vo0) + len(ve0) - 2 * len(m0.ep) + len(yf0) + len(b0) == 2, name)
                    require(m0.forest_nonsep(b0, vo0, ve0), name)
                    bcs = [cyc for cyc in b0 if set(cyc) == etp]
                    require(len(bcs) == 1, name)
                    bc = bcs[0]
                    arc = m0.has_arc_on_b(e, bc, b0, vo0, ve0)
                    wr = 1
                    for cyc in b0:
                        if cyc != bc:
                            wr *= w_blue(len(cyc))
                    plus_u[k0] = [fid, m0, 0, 0 if arc else wr, arc, wr]
                plus_u[k0][2] = int(plus_u[k0][2]) + wm  # type: ignore[arg-type]
        for rec in plus_u.values():
            fid = str(rec[0])
            m0 = rec[1]
            require(isinstance(m0, LabeledMap), name)
            sw = int(rec[2])  # type: ignore[arg-type]
            ew = int(rec[3])  # type: ignore[arg-type]
            arc = bool(rec[4])
            wr = int(rec[5])  # type: ignore[arg-type]
            require(sw == ew, f"{name}: plus pinching")
            a = p_faces[fid][0][0]
            yp = dict(m0.yp)
            tau = dict(m0.tau)
            yp[e1], yp[a] = yp[a], yp[e1]
            tau[e1], tau[a] = tau[a], tau[e1]
            ms = LabeledMap(m0.ep, m0.em, m0.col, yp, m0.ym, m0.sig, tau)
            bs, vos, ves, yfs, cs = ms.stats()
            require(len(cs) == 2 and len(vos) + len(ves) - 2 * len(m0.ep) + len(yfs) + len(bs) == 4, name)
            require(ms.forest_nonsep(bs, vos, ves) and ((e1 in cs[0]) != (a in cs[0])), name)
            pk = (ms.key(), a)
            require(pk not in plus_pairs, f"{name}: plus inj")
            plus_pairs[pk] = (arc, wr)

        require(minus_pairs == plus_pairs, f"{name}: bijection")
        require(len(minus_pairs) == exp_n, f"{name}: count")
        require(sum(1 for arc, _ in minus_pairs.values() if arc) == exp_arc, f"{name}: arcs")
        require(minus_sum == plus_sum == exp_sum, f"{name}: sum")

    # 2d. 3-cube chiral k=2 exact enumeration.
    cube_res = check_cube_chiral_k2()
    require(cube_res == (190, -2, 154, 10), f"cube k=2: {cube_res}")
    print("S2_MAPS PASS NC(1..5) npm_cases=10 master_cancel=6 cube_k2=(PM:190/-2,NPM:154/10)")


# ---------------------------------------------------------------------------
# Section 3: Chiral a-face sphere, Toda identity, and single-cube upper bound
# ---------------------------------------------------------------------------

def gen_partitions(n: int, max_part: int | None = None) -> list[tuple[int, ...]]:
    """All integer partitions of n in weakly decreasing order."""
    if n == 0:
        return [()]
    lim = n if max_part is None else (n if n < max_part else max_part)
    out: list[tuple[int, ...]] = []
    for first in range(lim, 0, -1):
        for rest in gen_partitions(n - first, first):
            out.append((first,) + rest)
    return out


def f_lam_over_kfact(lam: tuple[int, ...]) -> Fraction:
    """Exact f^lambda / |lambda|! via the Frobenius formula."""
    m = len(lam)
    if m == 0:
        return Fraction(1)
    h = [lam[i] + m - 1 - i for i in range(m)]
    num = 1
    for i in range(m):
        for j in range(i + 1, m):
            num *= h[i] - h[j]
    den = 1
    for hi in h:
        den *= factorial(hi)
    return Fraction(num, den)


def poly_mul(a: list[Fraction], b: list[Fraction], deg: int) -> list[Fraction]:
    """Truncated polynomial product up to degree deg."""
    out = [Fraction(0)] * (deg + 1)
    for i, ai in enumerate(a):
        if ai == 0 or i > deg:
            continue
        lim = deg - i
        for j, bj in enumerate(b):
            if j > lim:
                break
            if bj != 0:
                out[i + j] += ai * bj
    return out


def poly_log(z: list[Fraction], deg: int) -> list[Fraction]:
    """Truncated log(z) for z[0] == 1 up to degree deg."""
    require(z[0] == 1, "poly_log z[0]=1")
    out = [Fraction(0)] * (deg + 1)
    for k in range(1, deg + 1):
        acc = k * z[k]
        for j in range(1, k):
            kj = k - j
            acc -= j * out[j] * z[kj]
        out[k] = acc / k
    return out


def poly_exp(s: list[Fraction], deg: int) -> list[Fraction]:
    """Truncated exp(s) for s[0] == 0 up to degree deg."""
    require(s[0] == 0, "poly_exp s[0]=0")
    out = [Fraction(0)] * (deg + 1)
    out[0] = Fraction(1)
    for k in range(1, deg + 1):
        acc = Fraction(0)
        for j in range(1, k + 1):
            kj = k - j
            acc += j * s[j] * out[kj]
        out[k] = acc / k
    return out


def reduce_word(word: list[tuple[str, int]]) -> list[tuple[str, int]]:
    """Free-group reduction of a word of (generator, +-1) pairs."""
    st: list[tuple[str, int]] = []
    for g, s in word:
        if st and st[len(st) - 1] == (g, -s):
            st.pop()
        else:
            st.append((g, s))
    return st


def check_section3_chiral_cube() -> None:
    """Verify 3-cube gauge, Hankel-Toda, ODE, Lagrange inversion, and bounds."""
    # 3a. Explicit 3-cube spanning tree and 6-face holonomy word.
    verts = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    tree = [
        ((0, 0, 0), (0, 0, 1)), ((1, 0, 0), (1, 0, 1)),
        ((1, 1, 0), (1, 1, 1)), ((0, 1, 0), (0, 1, 1)),
        ((0, 0, 0), (1, 0, 0)), ((1, 0, 0), (1, 1, 0)), ((1, 1, 0), (0, 1, 0)),
    ]
    adj: dict[tuple[int, int, int], list[tuple[int, int, int]]] = {v: [] for v in verts}
    for u, v in tree:
        adj[u].append(v)
        adj[v].append(u)
    seen = {(0, 0, 0)}
    stack = [(0, 0, 0)]
    while stack:
        cur = stack.pop()
        for nx in adj[cur]:
            if nx not in seen:
                seen.add(nx)
                stack.append(nx)
    require(len(tree) == 7 and len(seen) == 8, "3-cube spanning tree")
    # Express non-tree edges in terms of W1..W5:
    # W1 = U1^-1, W2 = U1 U5^-1 (so U5 = W2^-1 W1^-1), W3 = U4^-1, W4 = U3^-1, W5 = U2^-1.
    nt_words = {
        ((0, 1, 0), (0, 0, 0)): [("W1", -1)],
        ((0, 0, 1), (1, 0, 1)): [("W5", -1)],
        ((1, 0, 1), (1, 1, 1)): [("W4", -1)],
        ((1, 1, 1), (0, 1, 1)): [("W3", -1)],
        ((0, 1, 1), (0, 0, 1)): [("W2", -1), ("W1", -1)],
    }
    faces = [
        [(0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)],
        [(0, 1, 0), (0, 0, 0), (0, 0, 1), (0, 1, 1)],
        [(1, 1, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)],
        [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)],
        [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)],
        [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)],
    ]
    expected = [
        [("W1", 1)], [("W2", 1)], [("W3", 1)], [("W4", 1)], [("W5", 1)],
        [("W5", -1), ("W4", -1), ("W3", -1), ("W2", -1), ("W1", -1)],
    ]
    ecnt: dict[tuple[tuple[int, int, int], tuple[int, int, int]], int] = {}
    for f, exp_w in zip(faces, expected):
        w: list[tuple[str, int]] = []
        for k in range(4):
            u = f[k]
            v = f[(k + 1) % 4]
            ecnt[(u, v)] = ecnt.get((u, v), 0) + 1
            if (u, v) in nt_words:
                w.extend(nt_words[(u, v)])
            elif (v, u) in nt_words:
                w.extend([(g, -s) for g, s in reversed(nt_words[(v, u)])])
        require(reduce_word(w) == exp_w, "3-cube face word")
    require(len(ecnt) == 24 and all(v == 1 for v in ecnt.values()), "3-cube coherence")
    # Also verify W1 W2 W3 W4 W5 * face_6 reduces to empty word.
    prod_w = [("W1", 1), ("W2", 1), ("W3", 1), ("W4", 1), ("W5", 1)] + expected[5]
    require(reduce_word(prod_w) == [], "3-cube product=1")

    # 3b. Schur/Plancherel Z_{a,n} vs Hankel determinant and Toda identity.
    deg = 6
    parts_by_k = [gen_partitions(k) for k in range(deg + 1)]
    fl_cache = {lam: f_lam_over_kfact(lam) for k in range(deg + 1) for lam in parts_by_k[k]}
    for a in range(2, 7):
        z_tab: dict[int, list[Fraction]] = {0: [Fraction(1)] + [Fraction(0)] * deg}
        for n in range(1, 6):
            zs = [Fraction(0)] * (deg + 1)
            for k in range(deg + 1):
                acc = Fraction(0)
                for lam in parts_by_k[k]:
                    if len(lam) > n:
                        continue
                    fl = fl_cache[lam]
                    cp = 1
                    for i, li in enumerate(lam):
                        for j in range(1, li + 1):
                            cp *= n + j - (i + 1)
                    acc += fl * fl / (cp ** (a - 2))
                zs[k] = acc
            z_tab[n] = zs
            # Compare against Hankel determinant for n <= 4.
            if n <= 4:
                shift = n * (n - 1) // 2
                hdeg = shift + deg
                c_ser = [
                    [Fraction((1 if m == 0 else h ** m), factorial(h) ** a) for h in range(hdeg + 1)]
                    for m in range(2 * n - 1)
                ]
                # Leibniz determinant of n x n (n <= 4, at most 24 terms).
                det_p = [Fraction(0)] * (hdeg + 1)
                for perm in itertools.permutations(range(n)):
                    sgn = 1 if (p_norm(perm) % 2 == 0) else -1
                    term = [Fraction(sgn)] + [Fraction(0)] * hdeg
                    for i in range(n):
                        term = poly_mul(term, c_ser[i + perm[i]], hdeg)
                    for idx in range(hdeg + 1):
                        det_p[idx] += term[idx]
                for idx in range(shift):
                    require(det_p[idx] == 0, f"Hankel shift a={a} n={n}")
                pref = 1
                for r in range(n):
                    pref *= factorial(r) ** (a - 2)
                for k in range(deg + 1):
                    require(det_p[shift + k] * pref == zs[k], f"Hankel a={a} n={n} k={k}")
        # Verify Toda: Z_n^2 * D^2 log Z_n == x * n^(2-a) * Z_{n+1} * Z_{n-1}.
        for n in range(1, 5):
            lz = poly_log(z_tab[n], deg)
            d2lz = [Fraction(k * k) * lz[k] for k in range(deg + 1)]
            lhs = poly_mul(poly_mul(z_tab[n], z_tab[n], deg), d2lz, deg)
            rhs_raw = poly_mul(z_tab[n + 1], z_tab[n - 1], deg - 1)
            fac = Fraction(1, n ** (a - 2))
            rhs = [Fraction(0)] + [fac * rhs_raw[k] for k in range(deg)]
            require(lhs == rhs, f"Toda a={a} n={n}")

    # 3c. Symbolic rational-function verification of the Toda ODE solution.
    a_s, w_s = sp.symbols("a w")
    dlogu_dw = sp.Rational(1) / w_s - (a_s - 1) ** 2 / (1 - (a_s - 1) * w_s)
    u_dw_du = sp.cancel(1 / dlogu_dw)
    require(sp.cancel(u_dw_du - w_s * (1 - (a_s - 1) * w_s) / (1 - a_s * (a_s - 1) * w_s)) == 0, "u dw/du")
    g_s = w_s - a_s * (a_s - 1) * w_s * w_s / 2
    h_s = w_s * (1 - (a_s - 1) * w_s)
    require(sp.cancel(sp.diff(g_s, w_s) * u_dw_du - h_s) == 0, "u g' = h")
    df_dw = (3 * a_s * sp.diff(g_s, w_s) - a_s * a_s * sp.diff(h_s, w_s) + (a_s - 2) * (a_s - 1) / (1 - (a_s - 1) * w_s)) / 2
    require(sp.cancel(df_dw * u_dw_du - g_s) == 0, "u f' = g")
    # Also check (a*j - 1)*(a*j - 2) == a^2*j^2 - 3*a*j + 2.
    j_s = sp.Symbol("j")
    require(sp.expand((a_s * j_s - 1) * (a_s * j_s - 2) - (a_s**2 * j_s**2 - 3 * a_s * j_s + 2)) == 0, "aj poly")

    # 3d. Closed-form c_k vs Toda recurrence for a = 2..7, k = 1..25.
    for a in range(2, 8):
        f_rec = [Fraction(0)] * 26
        f_rec[1] = Fraction(1)
        for k in range(2, 26):
            arg = [Fraction(0)] * k
            for j in range(1, k):
                arg[j] = (a * j - 1) * (a * j - 2) * f_rec[j]
            ex = poly_exp(arg, k - 1)
            f_rec[k] = ex[k - 1] / (k * k)
        for k in range(1, 26):
            ck = k * f_rec[k]
            if a == 2:
                exp_ck = Fraction(1 if k == 1 else 0)
            else:
                exp_ck = Fraction((a - 2) * ((a - 1) ** (k - 1)) * comb(a * k - 2, k - 1), k * (a * k - 2))
            require(ck == exp_ck and ck.denominator == 1, f"c_k a={a} k={k}")
        if a == 6:
            require([int(k * f_rec[k]) for k in range(1, 5)] == [1, 10, 250, 8750], "a=6 first 4")

    # 3e. Direct 1/n expansion of log Z_{a,n}(x) for a = 3..6, k = 1..7.
    # Write y = n^a * x, so [y^k] Z_{a,n} = n^{2k} * sum (f^lam/k!)^2 prod (1 + (j-i)/n)^{-(a-2)}.
    # Let t = 1/n; expand [y^k] Z_{a,n} in t up to degree 2*(kmax - 1) as n^{2k} * P_k(t).
    # Then [y^k] log Z_{a,n} = n^{2k} * Q_k(t); require [t^r] Q_k == 0 for r < 2k - 2,
    # and k * [t^{2k-2}] Q_k == c_k.
    kmax = 7
    tdeg = 2 * (kmax - 1)
    parts7 = [gen_partitions(k) for k in range(kmax + 1)]
    fl7 = {lam: f_lam_over_kfact(lam) for k in range(kmax + 1) for lam in parts7[k]}
    for a in range(3, 7):
        p_list: list[list[Fraction]] = [[Fraction(1)] + [Fraction(0)] * tdeg]
        for k in range(1, kmax + 1):
            pk = [Fraction(0)] * (tdeg + 1)
            for lam in parts7[k]:
                fl = fl7[lam]
                ser = [fl * fl] + [Fraction(0)] * tdeg
                for i, li in enumerate(lam):
                    for j in range(1, li + 1):
                        c_ij = j - (i + 1)
                        if c_ij == 0:
                            continue
                        # Multiply by (1 + c_ij * t)^{-(a-2)}.
                        fac_s = [
                            Fraction(comb(a - 3 + r, r) * ((-c_ij) ** r))
                            for r in range(tdeg + 1)
                        ]
                        ser = poly_mul(ser, fac_s, tdeg)
                for r in range(tdeg + 1):
                    pk[r] += ser[r]
            p_list.append(pk)
        q_list: list[list[Fraction]] = [[Fraction(0)] * (tdeg + 1)]
        for k in range(1, kmax + 1):
            acc = [k * v for v in p_list[k]]
            for j in range(1, k):
                kj = k - j
                pr = poly_mul(q_list[j], p_list[kj], tdeg)
                for r in range(tdeg + 1):
                    acc[r] -= j * pr[r]
            qk = [v / k for v in acc]
            q_list.append(qk)
            for r in range(2 * k - 2):
                require(qk[r] == 0, f"1/n cancel a={a} k={k} r={r}")
            exp_ck = Fraction((a - 2) * ((a - 1) ** (k - 1)) * comb(a * k - 2, k - 1), k * (a * k - 2))
            require(k * qk[2 * k - 2] == exp_ck, f"1/n lead a={a} k={k}")

    # 3f. Exact inequalities and arb enclosures.
    require(5 ** 2 < 3 ** 3, "5^(2/3)/6 < 1/2")
    require((2 ** 7) * (6 ** 5) > 7 ** 7, "6^(5/7)/7 > 1/2")
    require((15 ** 3) * (5 ** 8) < 6 ** 12 < (18 ** 3) * (5 ** 8), "d=7 vs d=8 crossover")
    r_cube = (arb(5) ** (arb(2) / arb(3))) / arb(6)
    require_arb_in(r_cube, Fraction(4873362897, 10**10), Fraction(4873362898, 10**10), "5^(2/3)/6")
    r_d7 = arb(15) ** (arb(-1) / arb(4))
    r_d8 = arb(18) ** (arb(-1) / arb(4))
    require_arb_in(r_d7, Fraction(5081327481, 10**10), Fraction(5081327482, 10**10), "15^(-1/4)")
    require_arb_in(r_d8, Fraction(4854917717, 10**10), Fraction(4854917718, 10**10), "18^(-1/4)")
    require_arb_lt(r_d8, r_cube, "d=8 beats cube")
    require_arb_lt(r_cube, arb_frac(Fraction(1, 2)), "cube < 1/2")
    r_a7 = (arb(6) ** (arb(5) / arb(7))) / arb(7)
    require_arb_in(r_a7, Fraction(5137174068, 10**10), Fraction(5137174069, 10**10), "6^(5/7)/7")
    require_arb_in((arb(2) ** (arb(1) / arb(3))) / arb(3), Fraction(4199736832, 10**10), Fraction(4199736833, 10**10), "2^(1/3)/3")
    require_arb_in(arb(3).sqrt() / arb(4), Fraction(4330127018, 10**10), Fraction(4330127019, 10**10), "sqrt(3)/4")
    require_arb_in((arb(4) ** (arb(3) / arb(5))) / arb(5), Fraction(4594793419, 10**10), Fraction(4594793420, 10**10), "4^(3/5)/5")
    print("S3_CUBE PASS 3cube_gauge Hankel_Toda(a=2..6,n=1..4) ODE c_k(k<=25) 1/n(k<=7) 5^(2/3)/6_in_(0.4873362897,0.4873362898)")


# ---------------------------------------------------------------------------
# Section 4: Directed 3-cube walk bound (3(d-2))^(-1/4)
# ---------------------------------------------------------------------------

def oriented_plaq_edges(
    v: tuple[int, ...],
    a: int,
    b: int,
    sgn: int,
) -> list[tuple[tuple[int, ...], tuple[int, ...]]]:
    """Four oriented edges of plaquette (v, a, b) (a < b) with orientation sgn."""
    va = list(v)
    va[a] += 1
    vb = list(v)
    vb[b] += 1
    vab = list(v)
    vab[a] += 1
    vab[b] += 1
    pts = [v, tuple(va), tuple(vab), tuple(vb)]
    if sgn == -1:
        pts = [pts[0], pts[3], pts[2], pts[1]]
    return [(pts[i], pts[(i + 1) % 4]) for i in range(4)]


def check_section4_cube_walk() -> None:
    """Verify directed 3-cube walks for (d, m) in (3,1..5), (4,1..4), (5,1..3)."""
    def cube_boundary(
        v: tuple[int, ...],
        axes: tuple[int, int, int],
        sgn: int,
    ) -> list[tuple[tuple[int, ...], int, int, int]]:
        # Standard oriented boundary of [v, v+e_{i0}+e_{i1}+e_{i2}] (i0 < i1 < i2).
        i0, i1, i2 = axes
        out: list[tuple[tuple[int, ...], int, int, int]] = []
        for idx, (drop, a, b) in enumerate([(i0, i1, i2), (i1, i0, i2), (i2, i0, i1)]):
            par = sgn if (idx % 2 == 0) else -sgn
            vp = list(v)
            vp[drop] += 1
            out.append((tuple(vp), a, b, par))
            out.append((v, a, b, -par))
        return out

    total_walks = 0
    for d, m_max in [(3, 5), (4, 4), (5, 3)]:
        origin = (0,) * d
        p0_key = (origin, 0, 1)
        # State: (current_face_key (v, a, b), current_face_sgn_in_chain, dict_of_faces)
        # Start with p0 having orientation +1 in the closed 2-sphere (so K = chain \ {p0}).
        for m in range(1, m_max + 1):
            seen_k: set[tuple[tuple[tuple[int, ...], int, int, int], ...]] = set()

            def rec(
                step: int,
                cur_key: tuple[tuple[int, ...], int, int],
                cur_sgn: int,
                chain: dict[tuple[tuple[int, ...], int, int], int],
            ) -> None:
                v, a, b = cur_key
                for c in range(d):
                    if c == a or c == b:
                        continue
                    ax_s = sorted((a, b, c))
                    axes = (ax_s[0], ax_s[1], ax_s[2])
                    # Choose cube orientation so cur_key gets +1 at step 0 (matching p0),
                    # or -cur_sgn at step >= 1 (canceling cur_key).
                    bd_plus = cube_boundary(v, axes, 1)
                    s_cur = [s for (fv, fa, fb, s) in bd_plus if (fv, fa, fb) == cur_key][0]
                    target = 1 if step == 0 else -cur_sgn
                    csgn = 1 if s_cur == target else -1
                    bd = cube_boundary(v, axes, csgn)
                    nchain = dict(chain)
                    plus_faces: list[tuple[tuple[tuple[int, ...], int, int], int]] = []
                    for fv, fa, fb, fs in bd:
                        fk = (fv, fa, fb)
                        nv = nchain.get(fk, 0) + fs
                        if nv == 0:
                            del nchain[fk]
                        else:
                            require(abs(nv) == 1, "walk face mult")
                            nchain[fk] = nv
                        if fv != v:
                            plus_faces.append((fk, fs))
                    require(len(plus_faces) == 3, "3 plus faces")
                    if step + 1 == m:
                        require(nchain.get(p0_key, 0) == 1, "p0 kept")
                        require(len(nchain) == 4 * m + 2, "area 4m+1")
                        # Check every oriented edge has multiplicity 1 and each unoriented
                        # edge has both orientations; check Euler char and dual non-sep.
                        faces_l = sorted(nchain.items())
                        ecnt: dict[tuple[tuple[int, ...], tuple[int, ...]], int] = {}
                        uedge_faces: dict[tuple[tuple[int, ...], tuple[int, ...]], list[int]] = {}
                        vset: set[tuple[int, ...]] = set()
                        for fi, ((fv, fa, fb), fs) in enumerate(faces_l):
                            for u, w in oriented_plaq_edges(fv, fa, fb, fs):
                                ecnt[(u, w)] = ecnt.get((u, w), 0) + 1
                                vset.add(u)
                                ue = (u, w) if u < w else (w, u)
                                uedge_faces.setdefault(ue, []).append(fi)
                        require(all(cnt == 1 for cnt in ecnt.values()), "edge mult 1")
                        require(all(len(fl) == 2 for fl in uedge_faces.values()), "2 faces/edge")
                        nf = len(faces_l)
                        ne = len(uedge_faces)
                        require(ne == 2 * nf, "2E=4F")
                        # Verify each lattice vertex has a single cyclic link (so map V = |vset|).
                        # In the unique 2-gon-glued map: V_map = |vset| iff every vertex link is 1 cycle.
                        v_next: dict[tuple[int, ...], dict[tuple[int, ...], tuple[int, ...]]] = {}
                        for (fv, fa, fb), fs in faces_l:
                            es = oriented_plaq_edges(fv, fa, fb, fs)
                            for i in range(4):
                                u_prev, w = es[i]
                                _, u_next = es[(i + 1) % 4]
                                v_next.setdefault(w, {})[u_prev] = u_next
                        v_map = 0
                        for w, mp in v_next.items():
                            vis: set[tuple[int, ...]] = set()
                            for x in mp:
                                if x not in vis:
                                    v_map += 1
                                    cur = x
                                    while cur not in vis:
                                        vis.add(cur)
                                        cur = mp[cur]
                        require(v_map - ne + nf == 2, "walk Euler char 2")
                        # Check dual graph is 2-edge-connected (non-separable for every e).
                        adj: list[list[tuple[int, int]]] = [[] for _ in range(nf)]
                        for ei, fl in enumerate(uedge_faces.values()):
                            adj[fl[0]].append((fl[1], ei))
                            adj[fl[1]].append((fl[0], ei))
                        # Tarjan bridge check (iterative/recursive; nf <= 22).
                        tin = [-1] * nf
                        low = [0] * nf
                        timer = [0]
                        bridges = [0]

                        def dfs(u: int, pe: int) -> None:
                            tin[u] = timer[0]
                            low[u] = timer[0]
                            timer[0] += 1
                            for nb, ei in adj[u]:
                                if ei == pe:
                                    continue
                                if tin[nb] == -1:
                                    dfs(nb, ei)
                                    if low[nb] < low[u]:
                                        low[u] = low[nb]
                                    if low[nb] > tin[u]:
                                        bridges[0] += 1
                                elif tin[nb] < low[u]:
                                    low[u] = tin[nb]

                        dfs(0, -1)
                        require(timer[0] == nf and bridges[0] == 0, "walk 2-edge-conn")
                        k_key = tuple((fv, fa, fb, fs) for (fv, fa, fb), fs in faces_l if (fv, fa, fb) != p0_key)
                        seen_k.add(k_key)
                    else:
                        for fk, fs in plus_faces:
                            rec(step + 1, fk, fs, nchain)

            rec(0, p0_key, 1, {})
            exp_cnt = (d - 2) * ((3 * (d - 2)) ** (m - 1))
            require(len(seen_k) == exp_cnt, f"walk count d={d} m={m}")
            total_walks += len(seen_k)
    print(f"S4_WALK PASS total_verified_walks={total_walks} (d=3:m<=5,d=4:m<=4,d=5:m<=3)")


# ---------------------------------------------------------------------------
# Section 5: Double-sum threshold R_A(d) (upper and lower bounds)
# ---------------------------------------------------------------------------

def check_section5_ra() -> None:
    """Verify R_A(d) upper bound (71-17*sqrt(17))/8 and lower bound 1/(380*sqrt(2(d-1)))."""
    # 5a. NC(k) convolution s_k = (|Mob| * zeta * |Mob|)(gamma_k) and P*Q = z*B.
    def nc_conv_pq(f_seq: list[int], g_seq: list[int], kmax: int) -> tuple[list[int], list[int], list[int]]:
        b_s = [0] * (kmax + 1)
        p_s = [0] * (kmax + 1)
        q_s = [0] * (kmax + 1)
        for k in range(1, kmax + 1):
            gam = tuple((i + 1) % k for i in range(k))
            for pi in itertools.permutations(range(k)):
                kap = p_comp(p_inv(pi), gam)
                if p_norm(pi) + p_norm(kap) != k - 1:
                    continue
                fv = 1
                for c in p_cycles(pi):
                    fv *= f_seq[len(c)]
                gv = 1
                for c in p_cycles(kap):
                    gv *= g_seq[len(c)]
                val = fv * gv
                b_s[k] += val
                if pi[0] == 0:
                    q_s[k] += val
                if kap[0] == 0:
                    p_s[k] += val
        return b_s, p_s, q_s

    def ser_comp(f_seq: list[Fraction], g_seq: list[Fraction], deg: int) -> list[Fraction]:
        out = [Fraction(0)] * (deg + 1)
        gp = [Fraction(1)] + [Fraction(0)] * deg
        for m in range(1, deg + 1):
            gp = poly_mul(gp, g_seq, deg)
            for i in range(deg + 1):
                out[i] += f_seq[m] * gp[i]
        return out

    amob = [0] + [catalan(k - 1) for k in range(1, 6)]
    zeta = [0] + [1] * 5
    b1, p1, q1 = nc_conv_pq(amob, zeta, 5)
    b2, p2, q2 = nc_conv_pq(b1, amob, 5)
    for f_i, g_i, b_i, p_i, q_i in [(amob, zeta, b1, p1, q1), (b1, amob, b2, p2, q2)]:
        ff = [Fraction(v) for v in f_i]
        gf = [Fraction(v) for v in g_i]
        bf = [Fraction(v) for v in b_i]
        pf = [Fraction(v) for v in p_i]
        qf = [Fraction(v) for v in q_i]
        require(ser_comp(ff, qf, 5) == bf, "B = F(Q)")
        require(ser_comp(gf, pf, 5) == bf, "B = G(P)")
        pq = poly_mul(pf, qf, 5)
        require(pq == [Fraction(0)] + bf[:5], "P*Q = z*B")
    require(b2[1:] == [1, 3, 14, 79, 494], "s_k 1..5")

    # Reversion of z = M * (1 - M)^2 / (1 + M), i.e. M * (1 - 2M + M^2) = z * (1 + M).
    m_ser = [Fraction(0)] * 16
    for k in range(1, 16):
        # M = z + z*M + 2*M^2 - M^3
        m2 = poly_mul(m_ser, m_ser, k)
        m3 = poly_mul(m2, m_ser, k)
        m_ser[k] = (Fraction(1) if k == 1 else Fraction(0)) + m_ser[k - 1] + 2 * m2[k] - m3[k]
        require(m_ser[k] > 0 and m_ser[k].denominator == 1, f"M_{k} pos int")
    require([int(m_ser[k]) for k in range(1, 6)] == [1, 3, 14, 79, 494], "M reversion 1..5")

    # Symbolic check of chi(w) = w*(1-w)^2/(1+w) and its maximum on [0, 1].
    w_s = sp.Symbol("w")
    chi = w_s * (1 - w_s) ** 2 / (1 + w_s)
    dchi = sp.cancel(sp.diff(chi, w_s))
    require(sp.cancel(dchi - (1 - w_s) * (1 - 3 * w_s - 2 * w_s * w_s) / (1 + w_s) ** 2) == 0, "chi'")
    w_star = (sp.sqrt(17) - 3) / 4
    chi_star = (71 - 17 * sp.sqrt(17)) / 8
    require(sp.expand((1 - 3 * w_star - 2 * w_star * w_star)) == 0, "w* root")
    require(sp.expand(w_star * (1 - w_star) ** 2 - chi_star * (1 + w_star)) == 0, "chi(w*)")
    chi_arb = (arb(71) - arb(17) * arb(17).sqrt()) / arb(8)
    require_arb_in(chi_arb, Fraction(1134005455, 10**10), Fraction(1134005456, 10**10), "chi(w*) arb")
    w_arb = (arb(17).sqrt() - arb(3)) / arb(4)
    require_arb_in(w_arb, Fraction(2807764064, 10**10), Fraction(2807764065, 10**10), "w* arb")

    # 5b. Exact E^{eo} single-plaquette s_k^2 family for k = 1..4.
    for k in range(1, 5):
        idp = tuple(range(k))
        gam = tuple((i + 1) % k for i in range(k))
        igam = p_inv(gam)
        s0, s1, s2, s3 = idp, igam, gam, idp
        nc_g = [p for p in itertools.permutations(range(k)) if p_norm(p) + p_norm(p_comp(p_inv(p), gam)) == k - 1]
        nc_ig = [p for p in itertools.permutations(range(k)) if p_norm(p) + p_norm(p_comp(p_inv(p), igam)) == k - 1]
        ch1 = [(t0, p_inv(u1)) for t0 in nc_g for u1 in nc_g if p_norm(t0) + p_norm(p_comp(p_inv(t0), u1)) + p_norm(p_comp(p_inv(u1), gam)) == k - 1]
        ch2 = [(t3, p_inv(u2)) for t3 in nc_ig for u2 in nc_ig if p_norm(t3) + p_norm(p_comp(p_inv(t3), u2)) + p_norm(p_comp(p_inv(u2), igam)) == k - 1]
        # Verify trivial stabilizer of (s0, s2) under (alpha, beta) with alpha(0) = 0.
        for al in itertools.permutations(range(k)):
            if al[0] != 0:
                continue
            be = al  # forced by be o s0 o al^-1 = s0 = id
            if p_comp(be, p_comp(s2, p_inv(al))) == s2:
                require(al == idp and be == idp, "trivial stabilizer")
        w_tot = 0
        for t0, t1 in ch1:
            for t3, t2 in ch2:
                v_cnt = (
                    len(p_cycles(p_comp(s3, s0)))
                    + len(p_cycles(p_comp(t1, t0)))
                    + len(p_cycles(p_comp(s1, s2)))
                    + len(p_cycles(p_comp(t3, t2)))
                )
                bf0 = p_comp(p_inv(s0), t0)
                bf1 = p_comp(p_inv(s1), t1)
                bf2 = p_comp(p_inv(s2), t2)
                bf3 = p_comp(p_inv(s3), t3)
                fb_cnt = len(p_cycles(bf0)) + len(p_cycles(bf1)) + len(p_cycles(bf2)) + len(p_cycles(bf3))
                require(v_cnt - 8 * k + 2 * k + fb_cnt == 2, f"R_A Euler k={k}")
                w_tot += abs(p_mob(bf0) * p_mob(bf1) * p_mob(bf2) * p_mob(bf3))
        require(w_tot == b2[k] * b2[k], f"R_A s_k^2 k={k}")
        # Verify dual non-separability via the sigma-edges alone (removing any j in 0..3).
        for skip in range(4):
            adj = [set() for _ in range(2 * k)]
            for i in range(k):
                if skip != 0:
                    adj[i].add(k + s0[i]); adj[k + s0[i]].add(i)
                if skip != 1:
                    adj[k + i].add(s1[i]); adj[s1[i]].add(k + i)
                if skip != 2:
                    adj[i].add(k + s2[i]); adj[k + s2[i]].add(i)
                if skip != 3:
                    adj[k + i].add(s3[i]); adj[s3[i]].add(k + i)
            vis = {0}
            st = [0]
            while st:
                cur = st.pop()
                for nb in adj[cur]:
                    if nb not in vis:
                        vis.add(nb); st.append(nb)
            require(len(vis) == 2 * k, f"R_A dual nonsep k={k} skip={skip}")

    # 5c. Abstract PPS peeling W_A(r) <= U_A(r) and exact (x, g, z) = (1/12, 1/5, 1/380).
    u_tab: dict[tuple[int, int], int] = {}

    def get_u(r: int, a: int) -> int:
        if r == 0:
            return 1 if a == 0 else 0
        if a < 0:
            return 0
        if (r, a) in u_tab:
            return u_tab[(r, a)]
        acc = 0
        for r1 in range(r):
            for a1 in range(a + 1):
                acc += get_u(r1, a1) * get_u(r - 1 - r1, a - a1)
        for r1 in range(1, r):
            for a1 in range(a + 1):
                acc += get_u(r1, a1) * get_u(r - r1, a - a1)
        if a >= 1:
            acc += get_u(r + 1, a - 1) + get_u(r + 2, a - 1)
        u_tab[(r, a)] = acc
        return acc

    def count_pm_abs(r: int, a: int) -> int:
        n = r + 2 * a
        ym_l = [0] * n
        for i in range(r):
            ym_l[i] = (i + 1) % r
        for j in range(a):
            base = r + 2 * j
            ym_l[base] = base + 1
            ym_l[base + 1] = base
        ym = tuple(ym_l)
        fy = 1 + a
        perms = list(itertools.permutations(range(n)))
        tot = 0
        for sig in perms:
            isig = p_inv(sig)
            ve = len(p_cycles(p_comp(ym, sig)))
            for tau in perms:
                vo = len(p_cycles(tau))
                bf = p_comp(isig, tau)
                fb = len(p_cycles(bf))
                if ve + vo - 2 * n + fy + fb != 2:
                    continue
                vis = {0}
                st = [0]
                while st:
                    cur = st.pop()
                    for nx in (ym[cur], sig[cur], tau[cur]):
                        if nx not in vis:
                            vis.add(nx)
                            st.append(nx)
                if len(vis) == n:
                    tot += abs(p_mob(bf))
        div = factorial(a) * (2 ** a)
        require(tot % div == 0, f"PM_abs div r={r} a={a}")
        return tot // div

    exp_pm = [
        (1, 0, 1, 1), (2, 0, 3, 3), (3, 0, 13, 13), (4, 0, 67, 67),
        (1, 1, 12, 16), (2, 1, 111, 144), (3, 1, 900, 1152), (1, 2, 690, 1296),
    ]
    for r, a, ew, eu in exp_pm:
        w = count_pm_abs(r, a)
        u = get_u(r, a)
        require(w == ew and u == eu and w <= u, f"PM_abs r={r} a={a}")

    x = Fraction(1, 12)
    g = Fraction(1, 5)
    z = Fraction(1, 380)
    require(x + 2 * x * g + (1 + x) * g * g + z * ((g - x) / x + (g - x - 3 * x * x) / (x * x)) == g, "PPS exact")
    require(x + 2 * x * g + (1 + x) * g * g == g - Fraction(1, 25), "PPS M=0")
    require((g - x - 3 * x * x) / (x * x) == Fraction(69, 5), "PPS 69/5")
    require(380 * Fraction(69, 5) == Fraction(5244), "PPS 5244")
    # Partial-sum check on U_A(r).
    psum = Fraction(0)
    for r in range(1, 13):
        for a in range(0, 9):
            psum += (z ** a) * get_u(r, a) * (x ** r)
    require(psum < g, "PPS partial sum < 1/5")

    # 5d. Exact zone-counting check on all PM_abs(r=1, A=2) maps for l = e1 e1^-1, d = 2, 3.
    # For r=1, A=2, n=5: ext = (0+, 0-), 4-gon 0 = (1+, 1-, 2+, 2-), 4-gon 1 = (3+, 3-, 4+, 4-).
    ym_12 = (0, 2, 1, 4, 3)
    perms5 = list(itertools.permutations(range(5)))
    for d in (2, 3):
        steps: list[tuple[int, ...]] = []
        for ax in range(d):
            for sgn in (-1, 1):
                v = [0] * d
                v[ax] = sgn
                steps.append(tuple(v))
        e0_u = (0,) * d
        e0_v = tuple(1 if i == 0 else 0 for i in range(d))
        max_emb = 0
        # Deduplicate by blue-face incidence signature (B(0+), B(0-), y0, y1).
        seen_sig: set[tuple[int, ...]] = set()
        for sig in perms5:
            isig = p_inv(sig)
            ve = len(p_cycles(p_comp(ym_12, sig)))
            for tau in perms5:
                vo = len(p_cycles(tau))
                bf = p_comp(isig, tau)
                bcs = p_cycles(bf)
                if ve + vo - 10 + 3 + len(bcs) != 2:
                    continue
                vis = {0}
                st = [0]
                while st:
                    cur = st.pop()
                    for nx in (ym_12[cur], sig[cur], tau[cur]):
                        if nx not in vis:
                            vis.add(nx)
                            st.append(nx)
                if len(vis) != 5:
                    continue
                bp_id = [0] * 5
                bm_id = [0] * 5
                for bi, cyc in enumerate(bcs):
                    for a in cyc:
                        bp_id[a] = bi
                        bm_id[tau[a]] = bi
                key = (
                    bp_id[0], bm_id[0],
                    bp_id[1], bm_id[1], bp_id[2], bm_id[2],
                    bp_id[3], bm_id[3], bp_id[4], bm_id[4],
                )
                if key in seen_sig:
                    continue
                seen_sig.add(key)
                # Count valid psi: BF -> E^{eo} with psi(B(0+)) = psi(B(0-)) = (e0_u, e0_v).
                ys = [
                    (bp_id[1], bm_id[1], bp_id[2], bm_id[2]),
                    (bp_id[3], bm_id[3], bp_id[4], bm_id[4]),
                ]
                init_psi = {bp_id[0]: (e0_u, e0_v), bm_id[0]: (e0_u, e0_v)}

                def add_v(u: tuple[int, ...], s: tuple[int, ...]) -> tuple[int, ...]:
                    return tuple(u[i] + s[i] for i in range(d))

                def sub_v(u: tuple[int, ...], s: tuple[int, ...]) -> tuple[int, ...]:
                    return tuple(u[i] - s[i] for i in range(d))

                def expand_y(
                    y: tuple[int, int, int, int],
                    psi: dict[int, tuple[tuple[int, ...], tuple[int, ...]]],
                ) -> list[dict[int, tuple[tuple[int, ...], tuple[int, ...]]]]:
                    # Find a known slot of y; generate all 2(d-1) plaquettes consistent with it.
                    b1, b2, b3, b4 = y
                    known = [idx for idx, bi in enumerate(y) if bi in psi]
                    require(len(known) >= 1, "zone connected")
                    k0 = known[0]
                    # A plaquette has (u1, v1=u1+s1, u3=v1+s2, v3=u1+s2) with s1 perp s2:
                    # B1=(u1,v1), B2=(u3,v1), B3=(u3,v3), B4=(u1,v3).
                    ku, kv = psi[y[k0]]
                    ds = sub_v(kv, ku)
                    out_p: list[dict[int, tuple[tuple[int, ...], tuple[int, ...]]]] = []
                    for t in steps:
                        if t == ds or t == tuple(-c for c in ds):
                            continue
                        if k0 == 0:
                            u1, v1 = ku, kv
                            u3, v3 = add_v(v1, t), add_v(u1, t)
                        elif k0 == 1:
                            u3, v1 = ku, kv
                            u1, v3 = add_v(v1, t), add_v(u3, t)
                        elif k0 == 2:
                            u3, v3 = ku, kv
                            u1, v1 = add_v(v3, t), add_v(u3, t)
                        else:
                            u1, v3 = ku, kv
                            v1, u3 = add_v(u1, t), add_v(v3, t)
                        cand = [(b1, (u1, v1)), (b2, (u3, v1)), (b3, (u3, v3)), (b4, (u1, v3))]
                        npsi = dict(psi)
                        ok = True
                        for bi, ev in cand:
                            if bi in npsi and npsi[bi] != ev:
                                ok = False
                                break
                            npsi[bi] = ev
                        if ok:
                            out_p.append(npsi)
                    return out_p

                order = (0, 1) if any(bi in init_psi for bi in ys[0]) else (1, 0)
                cnt = 0
                for p1_d in expand_y(ys[order[0]], init_psi):
                    cnt += len(expand_y(ys[order[1]], p1_d))
                require(cnt <= 2 * (d - 1), f"zone bound d={d} cnt={cnt}")
                if cnt > max_emb:
                    max_emb = cnt
        require(max_emb == 2 * (d - 1), f"zone sharp d={d}")

    # 5e. Enclosures of 1/(380*sqrt(2*(d-1))) for d = 2, 3, 4.
    ra2 = arb(1) / (arb(380) * arb(2).sqrt())
    require_arb_in(ra2, Fraction(1860807, 10**9), Fraction(1860808, 10**9), "R_A(2) lb")
    require(Fraction(1, 380 * 2) == Fraction(1, 760), "R_A(3) lb = 1/760")
    ra4 = arb(1) / (arb(380) * arb(6).sqrt())
    require_arb_in(ra4, Fraction(1074337, 10**9), Fraction(1074338, 10**9), "R_A(4) lb")
    # Crossover where 1/(380*sqrt(2(d-1))) >= 37/(250(d-1)) <=> d - 1 >= 2*(380*37/250)^2.
    # 2 * (380 * 37)^2 / 250^2 = 2 * 14060^2 / 62500 = 6325.8752 -> d - 1 >= 6326 (d >= 6327).
    require(2 * (380 * 37) ** 2 > 6325 * (250 ** 2), "R_A crossover lo")
    require(2 * (380 * 37) ** 2 < 6326 * (250 ** 2), "R_A crossover hi")
    print("S5_RA PASS s_k=[1,3,14,79,494] chi*_in_(0.1134005455,0.1134005456) PPS_z=1/380 zone_sharp(d=2,3) ra_cross=6327")


# ---------------------------------------------------------------------------
# Section 6: GWW, Remark 1.19, Gibbs variational bound, sign flip, Weingarten
# ---------------------------------------------------------------------------

def check_section6_gww_gibbs_wg() -> None:
    """Verify GWW identities, Remark 1.19, Gibbs c_MF/d_0, sign flip, Weingarten."""
    # 6a. GWW symbolic identities.
    r_s, x_s, b_s = sp.symbols("r x beta")
    # For x > 1, r = 2x - 1 - 2*sqrt(x*(x-1)) satisfies (1 + r^2)/(2r) = 2x - 1.
    r_expr = 2 * x_s - 1 - 2 * sp.sqrt(x_s * (x_s - 1))
    require(sp.expand(1 + r_expr * r_expr - 2 * r_expr * (2 * x_s - 1)) == 0, "GWW r eq")
    gap_r = (1 / r_s - r_s) / 2 + sp.log(r_s)
    require(sp.cancel(sp.diff(gap_r, r_s) + (1 - r_s) ** 2 / (2 * r_s * r_s)) == 0, "GWW gap'(r)")
    # (2x - 1) - (-log r + r) == (r^-1 - r)/2 + log r when 2x - 1 = (r + r^-1)/2.
    require(sp.cancel((r_s + 1 / r_s) / 2 - r_s - (1 / r_s - r_s) / 2) == 0, "GWW J gap")
    # Simple-loop gap: b - (1 - 1/(4b)) == (2b - 1)^2 / (4b).
    require(sp.cancel(b_s - (1 - 1 / (4 * b_s)) - (2 * b_s - 1) ** 2 / (4 * b_s)) == 0, "GWW loop gap")
    # f_GWW(1/2) = 1/4 and f_GWW(1) = 5/4 - (1/2) log 2 > 0.
    fg1 = arb_frac(Fraction(5, 4)) - arb(2).log() / arb(2)
    require_arb_in(fg1, Fraction(903426409, 10**9), Fraction(903426410, 10**9), "f_GWW(1)")

    # 6b. Remark 1.19 Fourier-series radius rho_a = (a-1)^((a-1)/a) / a.
    rho3 = (arb(2) ** (arb(2) / arb(3))) / arb(3)
    require_arb_in(rho3, Fraction(529133683, 10**9), Fraction(529133684, 10**9), "rho_3")
    rho10 = (arb(9) ** (arb(9) / arb(10))) / arb(10)
    require_arb_in(rho10, Fraction(722467405, 10**9), Fraction(722467406, 10**9), "rho_10")

    # 6c. Gibbs variational bound: c_MF = min_{h >= 1/2} I(h) / u(h)^4.
    h_s = sp.Symbol("h")
    i_s = sp.Rational(1, 4) + sp.log(2 * h_s) / 2
    u_s = 1 - 1 / (4 * h_s)
    deriv = sp.diff(i_s / (u_s ** 4), h_s)
    target = (h_s - sp.Rational(3, 4) - sp.log(2 * h_s)) / (2 * h_s * h_s * (u_s ** 5))
    require(sp.cancel(deriv - target) == 0, "c_MF deriv")

    def psi_arb(h: arb) -> arb:
        return h - arb_frac(Fraction(3, 4)) - (arb(2) * h).log()

    def i_arb(h: arb) -> arb:
        return arb_frac(Fraction(1, 4)) + (arb(2) * h).log() / arb(2)

    def u_arb(h: arb) -> arb:
        return arb(1) - arb(1) / (arb(4) * h)

    require_arb_lt(psi_arb(arb_frac(Fraction(1, 2))), arb(0), "psi(1/2) < 0")
    require_arb_lt(psi_arb(arb(1)), arb(0), "psi(1) < 0")
    # Certified 50-digit enclosure of h* via sign change of strictly increasing psi on [1, inf).
    h_lo = Fraction(22573297836494160727809227348786653654886365113507, 10**49)
    h_hi = Fraction(22573297836494160727809227348786653654886365113509, 10**49)
    require_arb_lt(psi_arb(arb_frac(h_lo)), arb(0), "psi(h_lo) < 0")
    require_arb_lt(arb(0), psi_arb(arb_frac(h_hi)), "psi(h_hi) > 0")
    # Enclose h* in a single arb ball [h_lo, h_hi] via union and evaluate I(h)/u(h)^4.
    h_ball = arb_frac(h_lo).union(arb_frac(h_hi))
    require(bool(h_ball.is_finite()), "h_ball finite")
    require(bool(h_ball.contains(arb_frac(h_lo))) and bool(h_ball.contains(arb_frac(h_hi))), "h_ball contains")
    u_ball = u_arb(h_ball)
    u2 = u_ball * u_ball
    c_mf_ball = i_arb(h_ball) / (u2 * u2)
    c_lo = Fraction(1605069588081589370188739225847288204438793629682, 10**48)
    c_hi = Fraction(1605069588081589370188739225847288204438793629684, 10**48)
    require_arb_in(c_mf_ball, c_lo, c_hi, "c_MF 49-digit")
    require_arb_in(c_mf_ball, Fraction(16050695880, 10**10), Fraction(16050695881, 10**10), "c_MF 10-digit")

    # Explicit threshold: for all d >= 834633 (d - 1 >= 834632),
    # at c' = 169/100 < 17/10 and c = 17/10, with h = 5/2:
    # (1) 380 * sqrt(2) * c / sqrt(d - 1) <= 1 <=> 2 * (380 * p)^2 <= q^2 * (d - 1),
    # (2) 5244 * c / (d - 1) < u(5/2)^4 - I(5/2) / c.
    d0_m1 = 834632
    require(2 * (380 * 17) ** 2 == (10 ** 2) * d0_m1, "d0 exact for 17/10")
    h_test = arb_frac(Fraction(5, 2))
    ut = u_arb(h_test)
    ut4 = (ut * ut) * (ut * ut)
    it = i_arb(h_test)
    for c_q in (Fraction(169, 100), Fraction(17, 10)):
        require(2 * (380 * c_q.numerator) ** 2 <= (c_q.denominator ** 2) * d0_m1, f"rad {c_q}")
        phi_ub = arb_frac(Fraction(5244) * c_q / d0_m1)
        eta_lb = ut4 - it / arb_frac(c_q)
        require_arb_lt(phi_ub, eta_lb, f"Gibbs gap {c_q}")
    require(Fraction(17, 10 * d0_m1) < Fraction(1, 2), "17/(10(d0-1)) < 1/2")
    # Also check strict separation beta^*_C(d) < 17/(10(d-1)) <= 1/(380*sqrt(2(d-1))) <= R_A(d).
    require(2 * (380 * 169) ** 2 < (100 ** 2) * d0_m1, "strict 169/100 < R_A")

    # 6d. Checkerboard sign flip eps(x, i) = (-1)^{sum_{j < i} x_j} on [0, 3]^d, d = 2..5.
    for d in range(2, 6):
        for x in itertools.product(range(3), repeat=d):
            for i in range(d):
                for j in range(i + 1, d):
                    xi = list(x); xi[i] += 1
                    xj = list(x); xj[j] += 1
                    p1 = sum(x[:i])
                    p2 = sum(xi[:j])
                    p3 = sum(xj[:i])
                    p4 = sum(x[:j])
                    require((p1 + p2 + p3 + p4) % 2 == 1, f"sign flip d={d}")

    # 6e. Weingarten asymptotic-freeness exponent bound for m = 2, 3, 4 (incl. double trace).
    def color_perms(cols: tuple[int, ...], derange: bool) -> list[tuple[int, ...]]:
        n = len(cols)
        groups: dict[int, list[int]] = {}
        for idx, c in enumerate(cols):
            groups.setdefault(c, []).append(idx)
        keys = sorted(groups)
        g_opts: list[list[tuple[int, ...]]] = []
        for c in keys:
            idxs = groups[c]
            ps = [
                pm for pm in itertools.permutations(idxs)
                if (not derange) or all(pm[t] != idxs[t] for t in range(len(idxs)))
            ]
            g_opts.append(ps)
        out: list[tuple[int, ...]] = []
        for tup in itertools.product(*g_opts):
            arr = [0] * n
            for c, pm in zip(keys, tup):
                for src, dst in zip(groups[c], pm):
                    arr[src] = dst
            out.append(tuple(arr))
        return out

    for m, cols in [(2, (0, 1)), (3, (0, 1, 2)), (4, (0, 1, 0, 1)), (4, (0, 1, 0, 2))]:
        gam = tuple((r + 1) % m for r in range(m))
        sigs = color_perms(cols, False)
        taus = color_perms(cols, True)
        for sig in sigs:
            gs = p_comp(gam, sig)
            require(all(gs[r] != r for r in range(m)), "wg1 no fp")
            c_gs = len(p_cycles(gs))
            isig = p_inv(sig)
            for tau in taus:
                exp1 = -1 + c_gs + len(p_cycles(tau)) - m - p_norm(p_comp(tau, isig))
                require(exp1 <= -2, f"wg1 exp={exp1}")
        cols2 = cols + cols[::-1]
        gam2 = tuple((r + 1) % m for r in range(m)) + tuple(m + (r + 1) % m for r in range(m))
        sigs2 = color_perms(cols2, False)
        taus2 = color_perms(cols2, True)
        tau_c = [len(p_cycles(t)) for t in taus2]
        for sig in sigs2:
            gs = p_comp(gam2, sig)
            require(all(gs[r] != r for r in range(2 * m)), "wg2 no fp")
            c_gs = len(p_cycles(gs))
            isig = p_inv(sig)
            for tau, ct in zip(taus2, tau_c):
                exp2 = -2 + c_gs + ct - 2 * m - p_norm(p_comp(tau, isig))
                require(exp2 <= -2, f"wg2 exp={exp2}")

    # Exact m=2 Weingarten variance check for centered A1, A2:
    # E[|tr(V1 A1 V1^* V2 A2 V2^*)|^2] = tr(A1 A1^*) tr(A2 A2^*) / (N^2 - 1).
    for n in (2, 3, 4, 5):
        wg_id = Fraction(1, n * n - 1)
        wg_sw = Fraction(-1, n * (n * n - 1))
        # cols2 = (0, 1, 1, 0), gam2 = (1, 0, 3, 2); unique derangement tau = (3, 2, 1, 0).
        gam2 = (1, 0, 3, 2)
        tau = (3, 2, 1, 0)
        coeff = Fraction(0)
        for s0 in (0, 1):
            for s1 in (0, 1):
                sig = (3 if s0 else 0, 2 if s1 else 1, 1 if s1 else 2, 0 if s0 else 3)
                c_gs = len(p_cycles(p_comp(gam2, sig)))
                w0 = wg_id if s0 == 1 else wg_sw
                w1 = wg_id if s1 == 1 else wg_sw
                # Factor N^{-2} * N^{c_gs} * N^{c(tau)=2} = N^{c_gs}.
                coeff += (n ** c_gs) * w0 * w1
        require(coeff == Fraction(1, n * n - 1), f"wg m=2 exact N={n}")

    print("S6_GWW_GIBBS_WG PASS f_GWW(1)>0.903426409 c_MF_in_(1.6050695880,1.6050695881) d0=834633 sign_flip(d=2..5) wg(m=2..4)")


def main() -> int:
    ctx.prec = 256
    check_section1_mle()
    check_section2_mle_maps()
    check_section3_chiral_cube()
    check_section4_cube_walk()
    check_section5_ra()
    check_section6_gww_gibbs_wg()
    print(
        f"ALL_PASS total_checks={CHECKS} python={sys.version.split()[0]} "
        f"sympy={sp.__version__} flint={flint.__version__} prec={ctx.prec}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
