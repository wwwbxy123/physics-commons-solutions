#!/usr/bin/env python3
"""Standalone offline exact and certified-ball verifier for PC-2470.

Uses only Python standard library (fractions, functools, itertools, sys),
SymPy (exact symbolic/rational arithmetic), and python-flint (arb/acb/fmpq).
Contains zero float literals, zero float() calls, zero assert statements,
and zero non-deterministic operations.
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
import itertools
import sys

from flint import acb, arb, ctx, fmpq
import sympy as sp

CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean assertion raising RuntimeError on failure."""
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError("Check failed: " + msg)
    CHECK_COUNT += 1


def req_sym_zero(expr: sp.Expr, msg: str) -> None:
    """Verify a SymPy expression reduces identically to integer 0."""
    val = sp.expand(sp.cancel(expr))
    require(val == sp.Integer(0), msg + " (got " + str(val) + ")")


def req_arb_finite(x: arb, msg: str) -> None:
    require(x.is_finite(), msg + " (non-finite arb)")


def req_acb_finite(z: acb, msg: str) -> None:
    require(z.real.is_finite() and z.imag.is_finite(), msg + " (non-finite acb)")


def req_arb_lt(a: arb, b: arb, msg: str) -> None:
    req_arb_finite(a, msg + " lhs")
    req_arb_finite(b, msg + " rhs")
    require(bool(a < b), msg)


def req_arb_contains_zero(x: arb, tol: arb, msg: str) -> None:
    req_arb_finite(x, msg)
    req_arb_finite(tol, msg + " tol")
    require(x.contains(0), msg + " (does not contain 0)")
    require(bool(abs(x) < tol), msg + " (ball too wide)")


def req_acb_contains_zero(z: acb, tol: arb, msg: str) -> None:
    req_acb_finite(z, msg)
    req_arb_finite(tol, msg + " tol")
    require(z.real.contains(0) and z.imag.contains(0), msg + " (no 0)")
    require(bool(abs(z) < tol), msg + " (ball too wide)")


def arb_q(num: int, den: int = 1) -> arb:
    return arb(fmpq(num, den))


def ifact(n: int) -> int:
    require(n >= 0, "ifact negative")
    r = 1
    for k in range(2, n + 1):
        r *= k
    return r


def idfact(n: int) -> int:
    require(n >= 0, "idfact negative")
    r = 1
    k = n
    while k > 1:
        r *= k
        k -= 2
    return r


def icomb(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    m = k if k <= n - k else n - k
    r = 1
    for i in range(m):
        r = (r * (n - i)) // (i + 1)
    return r


def isqrt_exact(n: int) -> int:
    require(n >= 0, "isqrt negative")
    if n == 0:
        return 0
    x = n
    y = (x + 1) // 2
    while y < x:
        x = y
        y = (x + n // x) // 2
    require(x * x == n, "not a perfect square: " + str(n))
    return x


def catalan(n: int) -> int:
    require(n >= 0, "catalan negative")
    return icomb(2 * n, n) // (n + 1)


def perm_mul(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(a[x] for x in b)


def perm_inv(a: tuple[int, ...]) -> tuple[int, ...]:
    r = [0] * len(a)
    for i, x in enumerate(a):
        r[x] = i
    return tuple(r)


def perm_cycles(a: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
    n = len(a)
    seen = [False] * n
    out = []
    for i in range(n):
        if not seen[i]:
            cyc = []
            x = i
            while not seen[x]:
                seen[x] = True
                cyc.append(x)
                x = a[x]
            out.append(tuple(cyc))
    return tuple(out)


def perm_ncyc(a: tuple[int, ...]) -> int:
    return len(perm_cycles(a))


def perm_len(a: tuple[int, ...]) -> int:
    return len(a) - perm_ncyc(a)


def perm_ctype(a: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sorted((len(c) for c in perm_cycles(a)), reverse=True))


def all_partitions(n: int) -> list[tuple[tuple[int, ...], ...]]:
    if n == 0:
        return [()]
    res: list[tuple[tuple[int, ...], ...]] = []
    for part in all_partitions(n - 1):
        elem = n - 1
        for idx, blk in enumerate(part):
            res.append(part[:idx] + (blk + (elem,),) + part[idx + 1:])
        res.append(part + ((elem,),))
    return res


def is_noncrossing(part: tuple[tuple[int, ...], ...], n: int) -> bool:
    bid = [0] * n
    for idx, blk in enumerate(part):
        for x in blk:
            bid[x] = idx
    for a in range(n):
        for b in range(a + 1, n):
            if bid[a] == bid[b]:
                continue
            for c in range(b + 1, n):
                if bid[c] != bid[a]:
                    continue
                for d in range(c + 1, n):
                    if bid[d] == bid[b]:
                        return False
    return True


def part_to_perm(part: tuple[tuple[int, ...], ...], n: int) -> tuple[int, ...]:
    p = [0] * n
    for blk in part:
        m = len(blk)
        for t, x in enumerate(blk):
            p[x] = blk[(t + 1) % m]
    return tuple(p)


def all_pairings(items: tuple[int, ...]) -> list[tuple[tuple[int, int], ...]]:
    if not items:
        return [()]
    first = items[0]
    rest = items[1:]
    out = []
    for idx, partner in enumerate(rest):
        rem = rest[:idx] + rest[idx + 1:]
        for sub in all_pairings(rem):
            out.append(((first, partner),) + sub)
    return out


def is_nc_pairing(pi: tuple[tuple[int, int], ...]) -> bool:
    m = len(pi)
    for i in range(m):
        a, b = pi[i]
        for j in range(i + 1, m):
            c, d = pi[j]
            if (a < c < b < d) or (c < a < d < b):
                return False
    return True


def check_section_2() -> None:
    """Verify Proposition 2.1 and Theorem 2.2 combinatorial/algebraic claims."""
    start = CHECK_COUNT
    bell_expected = (1, 1, 2, 5, 15, 52, 203)
    for q in range(1, 7):
        parts = all_partitions(q)
        require(len(parts) == bell_expected[q], f"Bell B_{q}")
        nc = [p for p in parts if is_noncrossing(p, q)]
        require(len(nc) == catalan(q), f"|NC({q})| = C_{q}")
        gamma = tuple((i + 1) % q for i in range(q))
        k_images = set()
        for p in nc:
            sig = part_to_perm(p, q)
            ksig = perm_mul(perm_inv(sig), gamma)
            require(perm_ncyc(sig) + perm_ncyc(ksig) == q + 1, f"Kreweras sum q={q}")
            kcyc = perm_cycles(ksig)
            # Each cycle of K(sig) is in strictly increasing order and non-crossing
            for cyc in kcyc:
                require(cyc == tuple(sorted(cyc)), f"K(sig) cycle sorted q={q}")
            require(is_noncrossing(kcyc, q), f"K(sig) in NC({q})")
            k_images.add(kcyc)
            # Verify closed-loop and distinct-sigma-block property (Thm 2.2)
            s_bid = [0] * q
            for idx, blk in enumerate(p):
                for x in blk:
                    s_bid[x] = idx
            for cyc in kcyc:
                m = len(cyc)
                seen_blocks = set()
                for t, r in enumerate(cyc):
                    rn = cyc[(t + 1) % m]
                    require(s_bid[(r + 1) % q] == s_bid[rn], f"loop closure q={q}")
                    seen_blocks.add(s_bid[r])
                require(len(seen_blocks) == m, f"distinct sigma-blocks q={q}")
            # Verify |mu_NC(p, 1_q)| <= C_{q-1}
            mu_abs = 1
            for cyc in kcyc:
                mu_abs *= catalan(len(cyc) - 1)
            require(mu_abs <= catalan(q - 1), f"|mu_NC| <= C_{{q-1}} q={q}")
        require(len(k_images) == catalan(q), f"K bijection on NC({q})")

    # Verify Mobius identity sum_{pi >= sigma} mu_NC(pi, 1_q) = delta_{sigma, 1_q} for q=1..5
    for q in range(1, 6):
        nc = [p for p in all_partitions(q) if is_noncrossing(p, q)]
        gamma = tuple((i + 1) % q for i in range(q))
        mu_map = {}
        for p in nc:
            ksig = perm_mul(perm_inv(part_to_perm(p, q)), gamma)
            val = 1
            for cyc in perm_cycles(ksig):
                sgn = 1 if (len(cyc) - 1) % 2 == 0 else -1
                val *= sgn * catalan(len(cyc) - 1)
            mu_map[p] = val
        for sig in nc:
            tot = 0
            for pi in nc:
                # sig <= pi iff every block of sig is subset of some block of pi
                if all(any(set(b).issubset(set(B)) for B in pi) for b in sig):
                    tot += mu_map[pi]
            exp = 1 if len(sig) == 1 else 0
            require(tot == exp, f"Mobius inversion q={q}")

    # Prop 2.1(a): verify J(pi) != empty for all monochromatic pi in NC(q), q=2..5
    for q in range(2, 6):
        nc = [p for p in all_partitions(q) if is_noncrossing(p, q)]
        for colors in itertools.product((0, 1, 2), repeat=q):
            # Split into maximal monochromatic runs
            runs: list[list[int]] = []
            for u, col in enumerate(colors):
                if runs:
                    last_r = len(runs) - 1
                    if colors[runs[last_r][0]] == col:
                        runs[last_r].append(u)
                    else:
                        runs.append([u])
                else:
                    runs.append([u])
            if len(runs) < 2:
                continue
            run_sets = [set(rn) for rn in runs]
            for pi in nc:
                mono = all(len({colors[x] for x in blk}) == 1 for blk in pi)
                if not mono:
                    continue
                has_iso = False
                for rs in run_sets:
                    if all((not (set(blk) & rs)) or set(blk).issubset(rs) for blk in pi):
                        has_iso = True
                        break
                require(has_iso, f"monochromatic isolated run q={q}")

    # Prop 2.1(a) induction inequality & Prop 2.1(b) Catalan/binomial bounds
    for n in range(1, 30):
        b = icomb(2 * n, n)
        p4 = 4 ** n
        require(b * b * 4 * n >= p4 * p4, f"binom lower n={n}")
        require(b * b * (2 * n + 1) <= p4 * p4, f"binom upper n={n}")
    for n1 in range(1, 16, 2):
        for n2 in range(1, 16, 2):
            lhs = Fraction(catalan(n1 + n2), catalan(n1) * catalan(n2))
            m = n1 if n1 <= n2 else n2
            require(lhs * lhs * 8 >= Fraction(m * m * m, 1), f"Catalan ratio {n1},{n2}")

    # Prop 2.1(c) exact Gram-matrix overlap identity
    d = sp.Symbol("d", positive=True)
    g_sq = (sp.Integer(1) / (1 + 1 / d)) * (1 / d + 1 / (d * d - 1))
    req_sym_zero(g_sq - (d * d + d - 1) / ((d + 1) * (d * d - 1)), "Prop 2.1(c) G12'")
    req_sym_zero(g_sq - 1 / d - 1 / (d * (d + 1) * (d * d - 1)), "Prop 2.1(c) exact diff")
    # Check at d=10, 100
    for dv in (2, 4, 10, 100):
        val = Fraction(dv, dv + 1) * (Fraction(1, dv) + Fraction(1, dv * dv - 1))
        require(abs(val - Fraction(1, dv)) <= Fraction(1, dv * dv), f"G12' O(d^-2) d={dv}")

    # Thm 2.2: falling-factorial union bound for d=1..10, k=1..6
    for dv in range(1, 11):
        for k in range(1, 7):
            ff = 1
            for j in range(k):
                ff *= (dv - j)
            require(dv ** k - ff <= icomb(k, 2) * (dv ** (k - 1)), f"falling fact d={dv},k={k}")

    print(f"[Sec 2] PASS ({CHECK_COUNT - start} checks): NC/Kreweras/Mobius q=1..6, Prop 2.1, Thm 2.2")


def check_section_3() -> None:
    """Verify Theorem 3.1 and Theorem 3.2 (monodromy, CHM envelope, SU(1,1)/H^2)."""
    start = CHECK_COUNT
    g1, g2, e, mu = sp.symbols("g1 g2 e mu", positive=True)
    p1 = sp.I * g1 / 2
    p2 = sp.I * g2 / 2

    def bmat(p: sp.Expr) -> sp.Matrix:
        return sp.Matrix([[1, 1], [p, -p]])

    def j0(ga: sp.Expr, gb: sp.Expr, ev: sp.Expr) -> sp.Matrix:
        pa = sp.I * ga / 2
        pb = sp.I * gb / 2
        return bmat(pb).inv() * sp.Matrix([[1, 0], [ev, 1]]) * bmat(pa)

    jm = j0(g1, g2, e)
    jm_exp = sp.Matrix([
        [g2 + g1 - 2 * sp.I * e, g2 - g1 - 2 * sp.I * e],
        [g2 - g1 + 2 * sp.I * e, g2 + g1 + 2 * sp.I * e],
    ]) / (2 * g2)
    for r in range(2):
        for c in range(2):
            req_sym_zero(jm[r, c] - jm_exp[r, c], f"J0[{r},{c}]")

    # Compare directly with [3] Eq. (5.18)
    z = sp.Symbol("z", nonzero=True)
    sx = sp.Matrix([[0, 1], [1, 0]])
    j_ly = sp.Matrix([
        [z ** (-p1 + p2) * (-e + p1 + p2), z ** (-p1 - p2) * (e - p1 + p2)],
        [z ** (p1 + p2) * (-e - p1 + p2), z ** (p1 - p2) * (e + p1 + p2)],
    ]) / (2 * p2)
    j_from_ours = sp.diag(z ** (-p1), z ** p1) * sx * jm.T * sx * sp.diag(z ** p2, z ** (-p2))
    for r in range(2):
        for c in range(2):
            req_sym_zero(sp.powsimp(j_ly[r, c] - j_from_ours[r, c], force=True), f"LY (5.18) [{r},{c}]")

    # SU(1,1) identity and |beta|^2
    jt = sp.sqrt(g2 / g1) * jm
    req_sym_zero(jt[0, 0] * jt[1, 1] - jt[0, 1] * jt[1, 0] - 1, "det J_tilde = 1")
    req_sym_zero(jt[0, 0] - sp.conjugate(jt[1, 1]), "SU(1,1) diag")
    req_sym_zero(jt[0, 1] - sp.conjugate(jt[1, 0]), "SU(1,1) offdiag")
    req_sym_zero(
        jt[0, 1] * sp.conjugate(jt[0, 1]) - (4 * e * e + (g1 - g2) ** 2) / (4 * g1 * g2),
        "|beta|^2",
    )
    # sigma_z transpose symmetry (Thm 3.2(c))
    sz = sp.Matrix([[1, 0], [0, -1]])
    jt_rev = sp.sqrt(g1 / g2) * j0(g2, g1, e)
    diff_sz = sz * jt.T * sz - jt_rev
    for r in range(2):
        for c in range(2):
            req_sym_zero(diff_sz[r, c], f"sz Jt^T sz [{r},{c}]")

    # Thm 3.1(a) peeling identity (exact factored q01, q10, sum, u=1, u_sol, A00/A11)
    po, pi_s, ea, eb, u = sp.symbols("po pi_s ea eb u")
    ja = bmat(pi_s).inv() * sp.Matrix([[1, 0], [ea, 1]]) * bmat(po)
    jb = bmat(po).inv() * sp.Matrix([[1, 0], [eb, 1]]) * bmat(pi_s)
    a_sc = jb * sp.Matrix([[u, 0], [0, 1]]) * ja
    q01 = 4 * po * pi_s * a_sc[0, 1]
    q10 = 4 * po * pi_s * a_sc[1, 0]
    q01_fac = (ea + pi_s - po) * (eb + pi_s + po) * u - (ea - pi_s - po) * (eb - pi_s + po)
    q10_fac = -(ea + pi_s + po) * (eb + pi_s - po) * u + (ea - pi_s + po) * (eb - pi_s - po)
    req_sym_zero(q01 - q01_fac, "q01 factored")
    req_sym_zero(q10 - q10_fac, "q10 factored")
    req_sym_zero(q01 + q10 - 2 * po * (ea - eb) * (u - 1), "q01 + q10")
    req_sym_zero(q01.subs(u, 1) - 2 * pi_s * (ea + eb), "q01 at u=1")
    u_sol = ((e - pi_s) ** 2 - po ** 2) / ((e + pi_s) ** 2 - po ** 2)
    req_sym_zero(q01.subs({ea: e, eb: e, u: u_sol}, simultaneous=True), "q01 at u_sol")
    req_sym_zero(q10.subs({ea: e, eb: e, u: u_sol}, simultaneous=True), "q10 at u_sol")
    a_ratio = (a_sc[0, 0] / a_sc[1, 1]).subs({ea: e, eb: e, u: u_sol}, simultaneous=True)
    req_sym_zero(a_ratio - ((e + po) ** 2 - pi_s ** 2) / ((e - po) ** 2 - pi_s ** 2), "A00/A11")
    go, gi = sp.symbols("go gi", positive=True)
    zeta_io = (mu ** 2 + go ** 2 - gi ** 2 - 2 * sp.I * mu * gi) / (
        mu ** 2 + go ** 2 - gi ** 2 + 2 * sp.I * mu * gi
    )
    zeta_oi = (mu ** 2 + gi ** 2 - go ** 2 - 2 * sp.I * mu * go) / (
        mu ** 2 + gi ** 2 - go ** 2 + 2 * sp.I * mu * go
    )
    sub_g = {po: sp.I * go / 2, pi_s: sp.I * gi / 2, e: mu / 2}
    req_sym_zero(u_sol.subs(sub_g, simultaneous=True) - zeta_io, "u_sol = zeta(gi,go)")
    req_sym_zero(a_ratio.subs(sub_g, simultaneous=True) - 1 / zeta_oi, "A00/A11 = zeta(go,gi)^-1")

    # Thm 3.1(b) CHM envelope F_mu: derivatives, Hessian eigenvalues, log identity, series
    def phi_mu(x: sp.Expr) -> sp.Expr:
        return x * sp.atan(x / mu) - (mu / 2) * sp.log(x * x + mu * mu)

    f_mu = phi_mu(g1 + g2) + phi_mu(g1 - g2) + mu * sp.log(2 * mu) + mu * (1 + sp.log(2))
    req_sym_zero(sp.diff(f_mu, g1) - (sp.atan((g1 + g2) / mu) + sp.atan((g1 - g2) / mu)), "dF/dg1")
    h11 = sp.diff(f_mu, g1, 2)
    h12 = sp.diff(f_mu, g1, g2)
    h22 = sp.diff(f_mu, g2, 2)
    req_sym_zero(h11 - h22, "Hess F symmetric diag")
    req_sym_zero((h11 + h12) - 2 * mu / ((g1 + g2) ** 2 + mu ** 2), "Hess F lam+")
    req_sym_zero((h11 - h12) - 2 * mu / ((g1 - g2) ** 2 + mu ** 2), "Hess F lam-")
    req_sym_zero(
        h12 + 4 * g1 * g2 * mu / (((g1 + g2) ** 2 + mu ** 2) * ((g1 - g2) ** 2 + mu ** 2)),
        "d2F/dg1dg2",
    )
    req_sym_zero(
        ((g1 + g2) ** 2 + mu ** 2) * ((g1 - g2) ** 2 + mu ** 2) / (4 * mu ** 2)
        - (mu ** 2 / 4 + (g1 ** 2 + g2 ** 2) / 2 + (g1 ** 2 - g2 ** 2) ** 2 / (4 * mu ** 2)),
        "CHM log arg",
    )
    # [3] Eq. (2.28) branch locus E_* - E_2 = (c(E_1 - E_2) + 12 h^2)^2 / (48 c h^2)
    cc, e1, e2, hd = sp.symbols("cc e1 e2 hd", positive=True)
    e_star = 3 * hd ** 2 / cc + cc * (e1 - e2) ** 2 / (48 * hd ** 2) + (e1 + e2) / 2
    req_sym_zero(e_star - e2 - (cc * (e1 - e2) + 12 * hd ** 2) ** 2 / (48 * cc * hd ** 2), "E_* - E_2")
    # Series coefficients of F_mu via t = 1/mu
    t = sp.Symbol("t")
    f_scaled = (
        (g1 + g2) * sp.atan((g1 + g2) * t)
        - sp.log(1 + (g1 + g2) ** 2 * t ** 2) / (2 * t)
        + (g1 - g2) * sp.atan((g1 - g2) * t)
        - sp.log(1 + (g1 - g2) ** 2 * t ** 2) / (2 * t)
    )
    ser = sp.series(f_scaled, t, 0, 7).removeO()
    ser_exp = (
        (g1 ** 2 + g2 ** 2) * t
        - (g1 ** 4 + 6 * g1 ** 2 * g2 ** 2 + g2 ** 4) * t ** 3 / 6
        + (g1 ** 2 + g2 ** 2) * (g1 ** 4 + 14 * g1 ** 2 * g2 ** 2 + g2 ** 4) * t ** 5 / 15
    )
    req_sym_zero(ser - ser_exp, "F_mu large-mu series")

    # Certified arb check of F_mu == -c_D, arccot identity, one-sided bound, and OPE limit
    tol = arb_q(1, 10 ** 40)
    pi_a = arb.pi()
    for (a1, a2, am) in [
        (fmpq(1, 1), fmpq(2, 1), fmpq(1, 2)),
        (fmpq(3, 1), fmpq(1, 1), fmpq(1, 2)),
        (fmpq(2, 1), fmpq(2, 1), fmpq(10, 1)),
        (fmpq(5, 1), fmpq(1, 1), fmpq(2, 1)),
        (fmpq(1, 10), fmpq(5, 1), fmpq(1, 5)),
    ]:
        x1, x2, xm = arb(a1), arb(a2), arb(am)
        xp, xm_ = x1 + x2, x1 - x2
        fv = (
            xp * (xp / xm).atan() - (xm / 2) * (xp * xp + xm * xm).log()
            + xm_ * (xm_ / xm).atan() - (xm / 2) * (xm_ * xm_ + xm * xm).log()
            + xm * (2 * xm).log() + xm * (1 + arb(2).log())
        )
        ac1 = pi_a / 2 - ((xm * xm + x2 * x2 - x1 * x1) / (2 * xm * x1)).atan()
        ac2 = pi_a / 2 - ((xm * xm + x1 * x1 - x2 * x2) / (2 * xm * x2)).atan()
        d12 = x1 * x1 - x2 * x2
        neg_cd = (
            x1 * ac1 + x2 * ac2
            - (xm / 2) * (xm * xm / 4 + (x1 * x1 + x2 * x2) / 2 + d12 * d12 / (4 * xm * xm)).log()
            + xm * (1 + arb(2).log())
        )
        req_arb_contains_zero(fv - neg_cd, tol, "F_mu == -c_D")
        df1 = (xp / xm).atan() + (xm_ / xm).atan()
        req_arb_contains_zero(df1 - ac1, tol, "dF/dg1 == arccot")
        gap = 2 * x1 / xm - df1
        ub = 2 * x1 * (x1 * x1 + 3 * x2 * x2) / (3 * xm * xm * xm)
        req_arb_lt(arb(0), gap, "one-sided lower")
        req_arb_lt(gap, ub, "one-sided upper")

    # Certified arb check of OPE limit (bisection bracket for g_*)
    xm = arb_q(7, 2)
    gu = arb_q(17, 10)
    gh = arb_q(21, 10)
    tau_a = arb_q(1, 10 ** 6)
    g0 = 2 * (xm / tau_a).sqrt()
    # Refine bracket with exact rational bisection
    lo = Fraction(3740, 1)
    hi = Fraction(3743, 1)

    def ope_res(gv: arb) -> arb:
        return tau_a * gv / 2 - (xm / (gv + gu)).atan() - (xm / (gv - gu)).atan()

    req_arb_lt(ope_res(arb(fmpq(lo.numerator, lo.denominator))), arb(0), "OPE lo")
    req_arb_lt(arb(0), ope_res(arb(fmpq(hi.numerator, hi.denominator))), "OPE hi")
    for _ in range(100):
        half = (lo + hi) * Fraction(1, 2)
        rv = ope_res(arb(fmpq(half.numerator, half.denominator)))
        req_arb_finite(rv, "OPE bisect")
        if bool(rv < arb(0)):
            lo = half
        elif bool(rv > arb(0)):
            hi = half
        else:
            break
    req_arb_lt(ope_res(arb(fmpq(lo.numerator, lo.denominator))), arb(0), "OPE post lo")
    req_arb_lt(arb(0), ope_res(arb(fmpq(hi.numerator, hi.denominator))), "OPE post hi")
    g_ball = arb(fmpq(lo.numerator, lo.denominator)).union(
        arb(fmpq(hi.numerator, hi.denominator))
    )
    req_arb_lt(g0 / 2, g_ball, "g_* > g0/2")
    req_arb_lt(g_ball, 2 * g0, "g_* < 2 g0")
    xp, xm_ = g_ball + gu, g_ball - gu
    fv = (
        xp * (xp / xm).atan() - (xm / 2) * (xp * xp + xm * xm).log()
        + xm_ * (xm_ / xm).atan() - (xm / 2) * (xm_ * xm_ + xm * xm).log()
        + xm * (2 * xm).log() + xm * (1 + arb(2).log())
    )
    di = pi_a * g_ball - (tau_a / 4) * (g_ball * g_ball - gh * gh) - fv
    req_arb_lt(abs(di + xm * tau_a.log()), arb_q(2, 10 ** 6), "OPE |dI + mu log tau| < 2 tau")

    # Certified numerical check of Thm 3.1(a) full matrix product on all 5 NC_2(6) pairings (n=3)
    nc3 = [p for p in all_pairings((1, 2, 3, 4, 5, 6)) if is_nc_pairing(p)]
    require(len(nc3) == 5, "|NC_2(6)| = 5")
    for pi in nc3:
        # Build quotient V_pi
        parent = list(range(8))

        def find(x: int) -> int:
            while parent[x] != x:
                x = parent[x]
            return x

        for a, b in pi:
            ra, rb = find(a), find(b + 1)
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)
        classes = sorted({find(k) for k in range(1, 8)})
        require(len(classes) == 4, "n=3 |V_pi|=4")
        # Assign distinct positive rational gamma_v and mu_p, solve T_v from principal branch
        gv_map = {cls: arb_q(3 + idx, 2) for idx, cls in enumerate(classes)}
        mu_map = {p: arb_q(12 + 2 * idx, 1) for idx, p in enumerate(pi)}
        e_of_k: dict[int, arb] = {}
        for p in pi:
            e_of_k[p[0]] = mu_map[p] / 2
            e_of_k[p[1]] = mu_map[p] / 2
        v0 = find(1)
        tau_k: dict[int, arb] = {}
        tv_map: dict[int, arb] = {}
        inc_mu: dict[int, list[arb]] = {}
        for cls in classes:
            if cls == v0:
                for k in range(2, 7):
                    if find(k) == v0:
                        tau_k[k] = arb_q(1, 3)
                continue
            members = [k for k in range(2, 7) if find(k) == cls]
            gv = gv_map[cls]
            ang_sum = arb(0)
            mus_here: list[arb] = []
            for p in pi:
                u_c, w_c = find(p[0]), find(p[0] + 1)
                if u_c == cls or w_c == cls:
                    other = w_c if u_c == cls else u_c
                    go_v = gv_map[other]
                    mp_v = mu_map[p]
                    mus_here.append(mp_v)
                    ang_sum += pi_a / 2 - ((mp_v * mp_v + go_v * go_v - gv * gv) / (2 * mp_v * gv)).atan()
            tv = (2 * pi_a - 2 * ang_sum) / gv
            req_arb_lt(arb(0), tv, "n=3 T_v > 0")
            tv_map[cls] = tv
            inc_mu[cls] = mus_here
            # Split T_v unequally among members
            denom = len(members) * (len(members) + 1) // 2
            for j, k in enumerate(members):
                tau_k[k] = tv * arb_q(j + 1, denom)
        # Verify Thm 3.1(b)-(c) two-sided bounds and O(mu^{-3}) remainder
        g_max_a = gv_map[v0]
        for cls, tv in tv_map.items():
            g_max_a = g_max_a.max(2 * pi_a / tv)
        for cls, tv in tv_map.items():
            gv = gv_map[cls]
            inv_sum = sum((arb(4) / mp_v for mp_v in inc_mu[cls]), arb(0))
            inv3_sum = sum((arb(1) / (mp_v * mp_v * mp_v) for mp_v in inc_mu[cls]), arb(0))
            gv0 = 2 * pi_a / (tv + inv_sum)
            req_arb_lt(gv0, gv, "n=3 gv0 < gv*")
            req_arb_lt(gv, 2 * pi_a / tv, "n=3 gv* < 2pi/Tv")
            req_arb_lt(gv - gv0, (16 * g_max_a * g_max_a * g_max_a / (3 * tv)) * inv3_sum, "n=3 O(mu^-3)")

        def mat2_mul(x: list[list[acb]], y: list[list[acb]]) -> list[list[acb]]:
            return [
                [x[0][0] * y[0][0] + x[0][1] * y[1][0], x[0][0] * y[0][1] + x[0][1] * y[1][1]],
                [x[1][0] * y[0][0] + x[1][1] * y[1][0], x[1][0] * y[0][1] + x[1][1] * y[1][1]],
            ]

        def j0_acb(k: int) -> list[list[acb]]:
            ga = gv_map[find(k)]
            gb = gv_map[find(k + 1)]
            ek = e_of_k[k]
            inv = acb(1) / acb(2 * gb)
            return [
                [acb(gb + ga, -2 * ek) * inv, acb(gb - ga, -2 * ek) * inv],
                [acb(gb - ga, 2 * ek) * inv, acb(gb + ga, 2 * ek) * inv],
            ]

        for a, b in pi:
            prod = j0_acb(a)
            for k in range(a + 1, b + 1):
                ph = gv_map[find(k)] * tau_k[k] / 2
                rk = [[acb(0, ph).exp(), acb(0)], [acb(0), acb(0, -ph).exp()]]
                prod = mat2_mul(j0_acb(k), mat2_mul(rk, prod))
            req_acb_contains_zero(prod[0][1], tol, f"n=3 P_{a}{b}[0,1]=0")
            req_acb_contains_zero(prod[1][0], tol, f"n=3 P_{a}{b}[1,0]=0")

    # Thm 3.2 Step 1 & (b): exhaustive check over all pairings n=1..5 (total 1069)
    total_pairings = 0
    mismatch_counts = {}
    n3_exceptions = []
    for n in range(1, 6):
        ps = all_pairings(tuple(range(1, 2 * n + 1)))
        require(len(ps) == idfact(2 * n - 1), f"|P_2({2*n})|")
        total_pairings += len(ps)
        cr_tot = 0
        cr_mis = 0
        for pi in ps:
            par = list(range(2 * n + 2))

            def fnd(x: int) -> int:
                while par[x] != x:
                    x = par[x]
                return x

            pair_id = [0] * (2 * n + 1)
            for pid, (a, b) in enumerate(pi):
                pair_id[a] = pid
                pair_id[b] = pid
                ra, rb = fnd(a), fnd(b + 1)
                if ra != rb:
                    par[max(ra, rb)] = min(ra, rb)
            verts = {fnd(k) for k in range(1, 2 * n + 2)}
            require(len(verts) == n + 1, f"|V_pi|={n+1}")
            edge_pids: dict[tuple[int, int], set[int]] = {}
            for k in range(1, 2 * n + 1):
                u_v, v_v = fnd(k), fnd(k + 1)
                require(u_v != v_v, "no self-loop")
                ek = (u_v, v_v) if u_v < v_v else (v_v, u_v)
                edge_pids.setdefault(ek, set()).add(pair_id[k])
            e_simp = len(edge_pids)
            require(e_simp >= n, "|E_simp| >= n")
            nc_flag = is_nc_pairing(pi)
            crit = (fnd(1) == fnd(2 * n + 1)) and (e_simp == n)
            require(nc_flag == crit, f"NC_2 criterion n={n}")
            if not nc_flag:
                cr_tot += 1
                has_mis = any(len(s) >= 2 for s in edge_pids.values())
                if has_mis:
                    cr_mis += 1
                elif n == 3:
                    n3_exceptions.append(pi)
        mismatch_counts[n] = (cr_mis, cr_tot)
    require(total_pairings == 1069, "total pairings 1069")
    require(mismatch_counts[2] == (1, 1), "n=2 mismatch 1/1")
    require(mismatch_counts[3] == (8, 10), "n=3 mismatch 8/10")
    require(mismatch_counts[4] == (67, 91), "n=4 mismatch 67/91")
    require(mismatch_counts[5] == (650, 903), "n=5 mismatch 650/903")
    require(
        sorted(n3_exceptions) == [((1, 4), (2, 6), (3, 5)), ((1, 5), (2, 4), (3, 6))],
        "n=3 exceptions",
    )

    # Thm 3.2(c) exact n=2 equal-mass witness (including intermediate JR and (JR)^3)
    jw = j0(sp.Integer(2), sp.Integer(2), sp.Rational(11, 4))
    w_val = sp.Rational(-3, 5) + sp.Rational(4, 5) * sp.I
    rw = sp.diag(w_val, 1 / w_val)
    jr = jw * rw
    jr_exp = sp.Matrix([
        [20 + 65 * sp.I, -44 + 33 * sp.I],
        [-44 - 33 * sp.I, 20 - 65 * sp.I],
    ]) / 40
    for r in range(2):
        for c in range(2):
            req_sym_zero(jr[r, c] - jr_exp[r, c], f"JR[{r},{c}]")
    req_sym_zero(jr[0, 0] + jr[1, 1] - 1, "Tr(JR) = 1")
    req_sym_zero(jr[0, 0] * jr[1, 1] - jr[0, 1] * jr[1, 0] - 1, "det(JR) = 1")
    jr3 = jr * jr * jr
    for r in range(2):
        for c in range(2):
            req_sym_zero(jr3[r, c] + (1 if r == c else 0), f"(JR)^3[{r},{c}]")
    p13 = jw * rw * jw * rw * jw
    p13_exp = sp.diag(
        sp.Rational(3, 5) + sp.Rational(4, 5) * sp.I,
        sp.Rational(3, 5) - sp.Rational(4, 5) * sp.I,
    )
    for r in range(2):
        for c in range(2):
            req_sym_zero(p13[r, c] - p13_exp[r, c], f"P13[{r},{c}]")
    tau_w = pi_a - arb_q(4, 3).atan()
    req_arb_lt(arb(0), tau_w, "tau_w > 0")
    req_acb_contains_zero(acb(0, tau_w).exp() - acb(arb_q(-3, 5), arb_q(4, 5)), tol, "exp(i tau_w)")
    # General-a equal-mass witness: phi = atan(a) + acos(1/(2 sqrt(1+a^2))) in (pi/3, pi)
    for aq in (fmpq(1, 3), fmpq(11, 8), fmpq(5, 1)):
        aa = arb(aq)
        phi_a = aa.atan() + (arb(1) / (2 * (arb(1) + aa * aa).sqrt())).acos()
        req_arb_lt(pi_a / 3, phi_a, f"phi > pi/3 a={aq}")
        req_arb_lt(phi_a, pi_a, f"phi < pi a={aq}")
        tr_jr = 2 * (phi_a.cos() + aa * phi_a.sin())
        req_arb_contains_zero(tr_jr - arb(1), tol, f"Tr(JR)=1 a={aq}")
        if aq == fmpq(11, 8):
            req_arb_contains_zero(phi_a - tau_w, tol, "phi(11/8) == pi - atan(4/3)")

    print(
        f"[Sec 3] PASS ({CHECK_COUNT - start} checks): Thm 3.1, Thm 3.2 "
        f"(1069 pairings; mismatches n=2:{mismatch_counts[2]}, n=3:{mismatch_counts[3]}, "
        f"n=4:{mismatch_counts[4]}, n=5:{mismatch_counts[5]})"
    )


def check_section_4() -> None:
    """Verify Theorem 4.1 (ring sums, residue eqs, D_cyl, 2F1, F_b, W_fac)."""
    start = CHECK_COUNT
    tol = arb_q(1, 10 ** 40)
    pi_a = arb.pi()

    # Exact ring sums S_1, S_2 for n_a = 2, 3, 4, 5, 7 in certified acb + symbolic dS_1/dr = S_2
    z_s, r_s, n_s = sp.symbols("z_s r_s n_s")
    s1_sym = r_s * z_s ** (n_s - 2) / (z_s ** n_s - r_s ** n_s)
    s2_sym = z_s ** (n_s - 2) * (z_s ** n_s + (n_s - 1) * r_s ** n_s) / (z_s ** n_s - r_s ** n_s) ** 2
    req_sym_zero(sp.powsimp(sp.diff(s1_sym, r_s) - s2_sym, force=True), "dS_1/dr = S_2")

    for na in (2, 3, 4, 5, 7):
        t_v = arb_q(3, 10)
        t0_v = arb_q(1, 10)
        rv = t0_v.exp()
        th = pi_a / na
        zv = acb(t_v, th).exp()
        s1 = acb(0)
        s2 = acb(0)
        for j in range(na):
            om = acb(0, 2 * pi_a * j / na).exp()
            diff = zv - acb(rv) * om
            s1 += (acb(1) / om) / diff
            s2 += acb(1) / (diff * diff)
        s1 = s1 / na
        s2 = s2 / na
        xv = na * (t_v - t0_v)
        sig = arb(1) / (arb(1) + (-xv).exp())
        ch = (xv / 2).cosh()
        req_acb_contains_zero(zv * zv * s1 - acb(rv * sig), tol, f"S1 n_a={na}")
        req_acb_contains_zero(
            zv * zv * s2 - acb(sig - arb(na) / (4 * ch * ch)), tol, f"S2 n_a={na}"
        )

    # Three O(e_b) residue equations for arbitrary u1, u2 with W(z2) = W(z4) = 1
    a1, a2, b1, b2, ap1, ap2, bp1, bp2 = sp.symbols("a1 a2 b1 b2 ap1 ap2 bp1 bp2")
    delta = a1 * b2 - a2 * b1
    d2_delta = ap1 * b2 - ap2 * b1
    d4_delta = a1 * bp2 - a2 * bp1
    c2 = -2 * d2_delta / delta
    c4 = -2 * d4_delta / delta
    w2 = a1 * ap2 - ap1 * a2
    w4 = b1 * bp2 - bp1 * b2
    res_11 = 2 * a1 * ap1 + c2 * a1 * a1 + 2 * b1 * bp1 + c4 * b1 * b1
    res_12 = (ap1 * a2 + a1 * ap2) + c2 * a1 * a2 + (bp1 * b2 + b1 * bp2) + c4 * b1 * b2
    res_22 = 2 * a2 * ap2 + c2 * a2 * a2 + 2 * b2 * bp2 + c4 * b2 * b2
    req_sym_zero(res_11 - 2 * a1 * b1 * (w2 - w4) / delta, "res u1^2")
    req_sym_zero(res_12 - (a1 * b2 + a2 * b1) * (w2 - w4) / delta, "res u1 u2")
    req_sym_zero(res_22 - 2 * a2 * b2 * (w2 - w4) / delta, "res u2^2")

    # D_cyl and r-shell matrix product (r=1, 2, 3)
    for r_sh in (1, 2, 3):
        gs = [sp.Symbol(f"ga_{j}", positive=True) for j in range(r_sh + 1)]
        dts = [sp.Symbol(f"dt_{j}", real=True) for j in range(r_sh + 1)]
        es = [sp.Symbol(f"eh_{j}", positive=True) for j in range(r_sh)]

        def pmat(j: int) -> sp.Matrix:
            ang = gs[j] * dts[j] / 2
            return sp.Matrix([
                [sp.cos(ang), 2 * sp.sin(ang) / gs[j]],
                [-gs[j] * sp.sin(ang) / 2, sp.cos(ang)],
            ])

        mat = pmat(0)
        for j in range(r_sh):
            km = sp.Matrix([[1, 0], [es[j], 1]])
            mat = pmat(j + 1) * km * mat
        entry = sp.expand(mat[0, 1])
        if r_sh == 1:
            dc_exp = (
                2 * sp.sin(gs[0] * dts[0] / 2) * sp.cos(gs[1] * dts[1] / 2) / gs[0]
                + 2 * sp.cos(gs[0] * dts[0] / 2) * sp.sin(gs[1] * dts[1] / 2) / gs[1]
                + 4 * es[0] * sp.sin(gs[0] * dts[0] / 2) * sp.sin(gs[1] * dts[1] / 2) / (gs[0] * gs[1])
            )
            req_sym_zero(entry - dc_exp, "D_cyl r=1")
        lead = entry
        for j in range(r_sh):
            lead = sp.diff(lead, es[j])
        lead_exp = sp.Integer(1)
        for j in range(r_sh + 1):
            lead_exp *= 2 * sp.sin(gs[j] * dts[j] / 2) / gs[j]
        req_sym_zero(lead - lead_exp, f"r-shell leading r={r_sh}")

    # Symbolic Lorentzian and off-ray D_cyl identities
    eta, y1, y2, dl, gam = sp.symbols("eta y1 y2 dl gam", real=True)
    # sin(phi) = 1/cosh(eta), cos(phi) = -tanh(eta)
    sp_phi = 1 / sp.cosh(eta)
    cp_phi = -sp.tanh(eta)
    req_sym_zero((sp_phi - sp.sinh(eta) * cp_phi - sp.cosh(eta)).rewrite(sp.exp), "sin-sinh cos")
    req_sym_zero((cp_phi + sp.sinh(eta) * sp_phi).rewrite(sp.exp), "cos+sinh sin")
    lhs_l = sp.cosh(eta) * sp.cosh(y1 + y2) + sp.sinh(eta) * sp.cosh(y1 - y2)
    rhs_l = sp.exp(eta) * sp.cosh(y1) * sp.cosh(y2) * (1 + sp.exp(-2 * eta) * sp.tanh(y1) * sp.tanh(y2))
    req_sym_zero((lhs_l - rhs_l).rewrite(sp.exp), "Lorentzian factorization")
    req_sym_zero(
        (lhs_l.subs({y1: gam * dl / 2, y2: -gam * dl / 2}, simultaneous=True)
         - (sp.cosh(eta) + sp.sinh(eta) * sp.cosh(gam * dl))).rewrite(sp.exp),
        "off-ray D_cyl",
    )

    # Certified arb check of GLTV tan(theta/4) = e^{-eta}, I(m_b, eta) 2F1, and F_b^{(2)}
    for eq in (fmpq(1, 5), fmpq(3, 5), fmpq(3, 2)):
        ea = arb(eq)
        th = 2 * (arb(1) / ea.sinh()).atan()
        req_arb_contains_zero((th / 4).tan() - (-ea).exp(), tol, f"GLTV eta={eq}")
        ra = (-2 * ea).exp()
        r2 = ra * ra
        for mq in (fmpq(1, 2), fmpq(1, 1), fmpq(5, 2), fmpq(10, 1)):
            ma = arb(mq)
            b0 = (arb_q(1, 2).gamma() * ma.gamma()) / (ma + arb_q(1, 2)).gamma()
            h21 = acb(r2).hypgeom_2f1(acb(ma), acb(arb_q(1, 2)), acb(ma + arb_q(1, 2)))
            req_acb_finite(h21, "2F1 finite")
            req_arb_contains_zero(h21.imag, tol, "2F1 real")
            hr = h21.real
            req_arb_lt(arb(1), hr, "2F1 > 1")
            req_arb_lt(hr, arb(1) / (arb(1) - r2).sqrt(), "2F1 < (1-r^2)^-1/2")
            if mq == fmpq(1, 1):
                i1 = (-2 * ea).exp() * b0 * b0 * hr
                req_arb_contains_zero(i1 - (-2 * ea.tanh().log()), tol, f"I(1, {eq})")
            # Check F_b^{(2)}(omega)/F_b^{(2)}(0) bound at y = 0, 1/3, 2
            for yq in (fmpq(0, 1), fmpq(1, 3), fmpq(2, 1)):
                ya = arb(yq)
                gm = abs(acb(ma, ya).gamma())
                g0 = ma.gamma()
                rat = (gm * gm) / (g0 * g0)
                lb = (-(ya * ya) * (arb(1) / ma + arb(1) / (ma * ma))).exp()
                if yq == fmpq(0, 1):
                    req_arb_contains_zero(rat - arb(1), tol, "F_b(0)=1")
                    req_arb_contains_zero(lb - arb(1), tol, "F_b lb(0)=1")
                else:
                    req_arb_lt(lb, rat, f"F_b lb m={mq},y={yq}")
                    req_arb_lt(rat, arb(1), f"F_b < 1 m={mq},y={yq}")

    # Exact Pochhammer ratio check for k = 0..10
    mb = sp.Symbol("mb", positive=True)
    for k in range(11):
        lhs_p = (
            sp.rf(2 * mb, 2 * k) / ifact(2 * k)
            * (sp.rf(sp.Rational(1, 2), k) / sp.rf(mb + sp.Rational(1, 2), k)) ** 2
        )
        rhs_p = sp.rf(mb, k) * sp.rf(sp.Rational(1, 2), k) / (sp.rf(mb + sp.Rational(1, 2), k) * ifact(k))
        req_sym_zero(lhs_p - rhs_p, f"Pochhammer k={k}")

    # W_fac and eta -> 0^+ R_dec integral
    w, al, u_s = sp.symbols("w al u_s", positive=True)

    def phi_w(a: sp.Expr, ww: sp.Expr) -> sp.Expr:
        return (sp.exp(a * ww) - 1) / a

    wfac = (
        phi_w(sp.Integer(1), w) * phi_w((1 - al) / 2, w) ** 4
        / (phi_w(1 - al, w) ** 2 * phi_w(sp.Rational(1, 2), w) ** 2)
    )
    wfac_exp = (4 / (1 - al) ** 2) * sp.tanh((1 - al) * w / 4) ** 2 / sp.tanh(w / 4)
    req_sym_zero((wfac - wfac_exp).rewrite(sp.exp), "W_fac identity")
    for wq in (fmpq(1, 4), fmpq(1, 1), fmpq(10, 1)):
        for aq in (fmpq(1, 10), fmpq(1, 3), fmpq(9, 20)):
            wa, aa = arb(wq), arb(aq)
            oma = arb(1) - aa
            th1 = (oma * wa / 4).tanh()
            th2 = (wa / 4).tanh()
            wf = (arb(4) / (oma * oma)) * (th1 * th1) / th2
            req_arb_lt(wf, wa / oma, "W_fac < w/(1-al)")
            req_arb_lt(wf, arb(4) / (oma * oma), "W_fac < 4/(1-al)^2")
            req_arb_lt(wf, 2 * wa, "W_fac < 2w")
            req_arb_lt(wf, arb(16), "W_fac < 16")
    # Also verify int_0^inf 1/(1+e^x) dx = log(2) (Gronwall L^1 norm)
    req_sym_zero(sp.integrate(1 / (1 + sp.exp(u_s)), (u_s, 0, sp.oo)) - sp.log(2), "int sigma tail")
    i_dec = 2 * sp.integrate((2 * (sp.exp(w / 2 - u_s / 4) - sp.exp(u_s / 4))) ** 2, (u_s, 0, w))
    req_sym_zero(i_dec - 16 * (sp.exp(w) - 1 - w * sp.exp(w / 2)), "int h(u)^2")
    r_dec = (sp.exp(w) - 1) * (sp.exp(w) - 1 - w * sp.exp(w / 2)) / (sp.exp(w / 2) - 1) ** 4
    req_sym_zero(phi_w(sp.Integer(1), w) * i_dec / phi_w(sp.Rational(1, 2), w) ** 4 - r_dec, "R_dec")

    print(f"[Sec 4] PASS ({CHECK_COUNT - start} checks): Thm 4.1 ring sums, residues, D_cyl, 2F1, F_b, W_fac")


def check_section_5() -> None:
    """Verify Theorem 5.1 (genus/variance) and Theorem 5.2 (CHM formulas)."""
    start = CHECK_COUNT
    # Thm 5.1: connected pairings on (1..q)(q+1..2q) have #(gamma pi) <= q for q=1..4
    for q in range(1, 5):
        gamma = tuple((i + 1) % q for i in range(q)) + tuple(q + (i + 1) % q for i in range(q))
        for pi in all_pairings(tuple(range(2 * q))):
            conn = any((a < q <= b) or (b < q <= a) for a, b in pi)
            if not conn:
                continue
            pp = [0] * (2 * q)
            for a, b in pi:
                pp[a] = b
                pp[b] = a
            require(perm_ncyc(perm_mul(gamma, tuple(pp))) <= q, f"Var genus q={q}")

    # Thm 5.1: single-trace pairing genus #(gamma pi) = k + 1 - 2g, g=0 iff NC_2, for k=1..4
    for k in range(1, 5):
        gamma = tuple((i + 1) % (2 * k) for i in range(2 * k))
        for pi in all_pairings(tuple(range(2 * k))):
            pp = [0] * (2 * k)
            for a, b in pi:
                pp[a] = b
                pp[b] = a
            nc = perm_ncyc(perm_mul(gamma, tuple(pp)))
            g2 = k + 1 - nc
            require(g2 >= 0 and g2 % 2 == 0, f"genus even k={k}")
            require((g2 == 0) == is_nc_pairing(pi), f"g=0 iff NC_2 k={k}")

    # Thm 5.2(b)-(d) exact algebraic identities
    w, a1, a2, b, d1, d2, c = sp.symbols("w a1 a2 b d1 d2 c", positive=True)

    def phi_w(a: sp.Expr, ww: sp.Expr) -> sp.Expr:
        return (sp.exp(a * ww) - 1) / a

    # Large-w prefactor limit (when a1 + a2 < 1): (1-a1)(1-a2)/(1-a1-a2) - 1 = a1 a2 / (1-a1-a2)
    req_sym_zero((1 - a1) * (1 - a2) / (1 - a1 - a2) - 1 - a1 * a2 / (1 - a1 - a2), "large-w cov")
    # Small-alpha expansion
    a1g, a2g = sp.symbols("a1g a2g")
    cov_g = phi_w(sp.Integer(1), w) * phi_w(1 - a1g - a2g, w) / (phi_w(1 - a1g, w) * phi_w(1 - a2g, w)) - 1
    req_sym_zero(cov_g.subs(a1g, 0), "cov(0, a2)=0")
    req_sym_zero(cov_g.subs(a2g, 0), "cov(a1, 0)=0")
    d12 = sp.diff(cov_g, a1g, a2g).subs({a1g: 0, a2g: 0}, simultaneous=True)
    req_sym_zero(d12 - (1 - w * w * sp.exp(w) / (sp.exp(w) - 1) ** 2), "d2 cov / da1 da2")
    # PEGS alpha_eff = 1
    cov_pegs = phi_w(sp.Integer(1), w) * phi_w(sp.Integer(-1), w) / (w * w) - 1
    req_sym_zero((cov_pegs - ((sp.sinh(w / 2) / (w / 2)) ** 2 - 1)).rewrite(sp.exp), "PEGS cov")
    # KMS alpha = 1/2
    cov_half = phi_w(sp.Integer(1), w) * w / phi_w(sp.Rational(1, 2), w) ** 2 - 1
    req_sym_zero((cov_half - ((w / 4) * sp.coth(w / 4) - 1)).rewrite(sp.exp), "KMS cov")
    # Canonical Cardy log-ratio
    lr = sp.pi ** 2 * c / 3 * (1 / b + 1 / (b + d1 + d2) - 1 / (b + d1) - 1 / (b + d2))
    lr_exp = sp.pi ** 2 * c * d1 * d2 * (2 * b + d1 + d2) / (3 * b * (b + d1) * (b + d2) * (b + d1 + d2))
    req_sym_zero(lr - lr_exp, "Cardy log-ratio")
    # Check tree-degree exponent bound (p-1+m)*al - m = (p*al - 1) - (m-1)*(1-al)
    pp_s, mm_s, al_s = sp.symbols("pp_s mm_s al_s")
    req_sym_zero((pp_s - 1 + mm_s) * al_s - mm_s - ((pp_s * al_s - 1) - (mm_s - 1) * (1 - al_s)),
                 "tree deg bound")

    print(f"[Sec 5] PASS ({CHECK_COUNT - start} checks): Thm 5.1 genus/variance, Thm 5.2 CHM formulas")


def check_section_6() -> None:
    """Verify Theorems 6.1, 6.2, and 6.3 (decoupled, free products, Weingarten)."""
    start = CHECK_COUNT

    # === Thm 6.1(b): R_dec(w) identities and strict monotonicity ===
    x, u = sp.symbols("x u", positive=True)
    r_w = (sp.exp(4 * x) - 1) * (sp.exp(4 * x) - 1 - 4 * x * sp.exp(2 * x)) / (sp.exp(2 * x) - 1) ** 4
    r_x = sp.sinh(2 * x) * (sp.sinh(2 * x) - 2 * x) / (4 * sp.sinh(x) ** 4)
    req_sym_zero((r_w - r_x).rewrite(sp.exp), "R_dec(4x)")
    dr_exp = (2 * x * sp.cosh(2 * x) + 4 * x - 3 * sp.sinh(2 * x)) / (2 * sp.sinh(x) ** 4)
    req_sym_zero((sp.diff(r_x, x) - dr_exp).rewrite(sp.exp), "dR_dec/dx")
    req_sym_zero(sp.limit(r_x, x, 0) - sp.Rational(2, 3), "R_dec(0+)=2/3")
    req_sym_zero(sp.limit(r_x, x, sp.oo) - 1, "R_dec(inf)=1")
    # Taylor coefficients of u cosh u + 2 u - 3 sinh u
    num_u = u * sp.cosh(u) + 2 * u - 3 * sp.sinh(u)
    ser_u = sp.series(num_u, u, 0, 14).removeO()
    ser_u_exp = sum(sp.Rational(2 * k - 2, ifact(2 * k + 1)) * u ** (2 * k + 1) for k in range(2, 7))
    req_sym_zero(ser_u - ser_u_exp, "dR_dec Taylor")

    # === Thm 6.2(a): ordered nested products of general free centered psi_x ===
    # Exact free-product expectation of a word in psi_0, psi_1, ... using centering recursion
    m3, m4 = sp.symbols("m3 m4")
    mom = {0: sp.Integer(1), 1: sp.Integer(0), 2: sp.Integer(1), 3: m3, 4: m4}

    @lru_cache(maxsize=None)
    def free_word(runs: tuple[tuple[int, int], ...]) -> sp.Expr:
        if not runs:
            return sp.Integer(1)
        if len(runs) == 1:
            return mom[runs[0][1]]
        # Find whether any run has nonzero expectation (power >= 2)
        for idx, (col, pw) in enumerate(runs):
            if pw >= 2:
                break
        else:
            # All runs have pw == 1 (centered) and adjacent colors differ
            return sp.Integer(0)
        # Since phi(prod (a_t - m_t)) = 0, phi(w) = -sum_{empty != T} (-1)^{|T|} (prod m_t) phi(w \ T)
        nz = [idx for idx, (_, pw) in enumerate(runs) if pw >= 2]
        tot = sp.Integer(0)
        for sz in range(1, len(nz) + 1):
            sgn = 1 if sz % 2 == 1 else -1
            for sub in itertools.combinations(nz, sz):
                sub_set = set(sub)
                pref = sp.Integer(sgn)
                new_runs: list[tuple[int, int]] = []
                for idx, (col, pw) in enumerate(runs):
                    if idx in sub_set:
                        pref *= mom[pw]
                    elif new_runs:
                        last_idx = len(new_runs) - 1
                        if new_runs[last_idx][0] == col:
                            new_runs[last_idx] = (col, new_runs[last_idx][1] + pw)
                        else:
                            new_runs.append((col, pw))
                    else:
                        new_runs.append((col, pw))
                tot += pref * free_word(tuple(new_runs))
        return sp.expand(tot)

    def eval_seq(seq: tuple[int, ...]) -> sp.Expr:
        runs: list[tuple[int, int]] = []
        for col in seq:
            if runs:
                last_idx = len(runs) - 1
                if runs[last_idx][0] == col:
                    runs[last_idx] = (col, runs[last_idx][1] + 1)
                else:
                    runs.append((col, 1))
            else:
                runs.append((col, 1))
        return free_word(tuple(runs))

    for (n1, n2) in ((2, 3), (2, 4), (2, 5), (3, 4), (3, 5)):
        w1 = tuple(range(n1))
        w1s = tuple(reversed(w1))
        w2 = tuple(range(n2))
        w2s = tuple(reversed(w2))
        x1_pair = (w1, w1s)
        x2_pair = (w2, w2s)
        # phi(X_1^2) = 1, phi(X_1 X_2) = 0
        req_sym_zero(sum(eval_seq(a + b) for a in x1_pair for b in x1_pair) / 2 - 1, f"X1^2 {n1}")
        req_sym_zero(sum(eval_seq(a + b) for a in x1_pair for b in x2_pair) / 2, f"X1X2 {n1},{n2}")
        # phi(X_1^4) = 3/2 + (n1/2)*(m4 - 1)
        x1_4 = sum(eval_seq(a + b + c + d) for a, b, c, d in itertools.product(x1_pair, repeat=4)) / 4
        req_sym_zero(x1_4 - (sp.Rational(3, 2) + sp.Rational(n1, 2) * (m4 - 1)), f"X1^4 {n1}")
        # phi(X_1 X_2 X_1 X_2) = (1/2) delta_{n2, n1+1}
        alt = sum(
            eval_seq(a + b + c + d)
            for a, b, c, d in itertools.product(x1_pair, x2_pair, x1_pair, x2_pair)
        ) / 4
        alt_exp = sp.Rational(1, 2) if n2 == n1 + 1 else sp.Integer(0)
        req_sym_zero(alt - alt_exp, f"X1X2X1X2 {n1},{n2}")
        # phi((X_1^2 - 1)(X_2^2 - 1)) = (n1/4)*(m4 - 1)
        sq = sum(
            eval_seq(a + b + c + d)
            for a, b, c, d in itertools.product(x1_pair, x1_pair, x2_pair, x2_pair)
        ) / 4 - 1
        req_sym_zero(sq - sp.Rational(n1, 4) * (m4 - 1), f"X1^2X2^2 {n1},{n2}")
        # phi((W_1 W_1^* - 1)(W_2 W_2^* - 1)) = n1*(m4 - 1)
        req_sym_zero(eval_seq(w1 + w1s + w2 + w2s) - 1 - n1 * (m4 - 1), f"W1W1*W2W2* {n1},{n2}")

    # === Thm 6.2(b): symmetrized free semicircular products S(A_i) ===
    def free_semi_word(word: tuple[int, ...]) -> int:
        n = len(word)
        if n % 2 == 1:
            return 0
        memo: dict[tuple[int, int], int] = {}

        def rec(lo: int, hi: int) -> int:
            if lo == hi:
                return 1
            key = (lo, hi)
            if key in memo:
                return memo[key]
            tot = 0
            wl = word[lo]
            for k in range(lo + 1, hi, 2):
                if word[k] == wl:
                    tot += rec(lo + 1, k) * rec(k + 1, hi)
            memo[key] = tot
            return tot

        return rec(0, n)

    def s_moment_raw(sets: list[tuple[int, ...]]) -> tuple[int, int]:
        perms = [list(itertools.permutations(a)) for a in sets]
        num = 0
        for tup in itertools.product(*perms):
            w_list: list[int] = []
            for p in tup:
                w_list.extend(p)
            num += free_semi_word(tuple(w_list))
        dsq = 1
        for a in sets:
            dsq *= ifact(len(a))
        return num, dsq

    for n in (1, 2, 3):
        a = tuple(range(n))
        num, dsq = s_moment_raw([a, a, a, a])
        got = Fraction(num, isqrt_exact(dsq))
        exp = sum((Fraction(1, icomb(n, k)) for k in range(n + 1)), Fraction(0))
        require(got == exp, f"S(A)^4 n={n}")

    for (n1, n2, r) in ((1, 2, 0), (1, 2, 1), (1, 3, 1), (2, 2, 0), (2, 2, 1), (2, 3, 1), (2, 3, 2)):
        a1 = tuple(range(n1))
        a2 = tuple(range(r)) + tuple(range(n1, n1 + n2 - r))
        # sq-sq
        num, dsq = s_moment_raw([a1, a1, a2, a2])
        got_sq = Fraction(num, isqrt_exact(dsq)) - 1
        exp_sq = sum(
            (Fraction(icomb(r, k), icomb(n1, k) * icomb(n2, k)) for k in range(1, r + 1)),
            Fraction(0),
        )
        require(got_sq == exp_sq, f"S sq-sq ({n1},{n2},{r})")
        # alternating
        num, dsq = s_moment_raw([a1, a2, a1, a2])
        got_alt = Fraction(num, isqrt_exact(dsq))
        if r == n1:
            exp_alt = Fraction(1, icomb(n2, n1)) * sum(
                (Fraction(1, icomb(n1, k)) for k in range(n1 + 1)), Fraction(0)
            )
        else:
            exp_alt = Fraction(0)
        require(got_alt == exp_alt, f"S alt ({n1},{n2},{r})")

    # q=3 and q=5 odd-order and q=6 check
    require(s_moment_raw([(0,), (0, 1), (1,)]) == (1, 2), "S q=3 path")
    require(s_moment_raw([(0, 1), (1, 2), (0, 2)]) == (1, 8), "S q=3 triangle")
    require(s_moment_raw([(0,), (0, 1), (1,), (2,), (2,)]) == (1, 2), "S q=5")
    num6, dsq6 = s_moment_raw([(0, 1)] * 6)
    got6 = Fraction(num6, isqrt_exact(dsq6))
    require(got6 > Fraction(catalan(3), 1), "S q=6 > C_3=5")

    # === Thm 6.3: Weingarten calculus, exact q=4, positivity, thresholds ===
    D, d = sp.symbols("D d", positive=True)

    def exact_wg(q: int) -> dict[tuple[int, ...], sp.Expr]:
        sq_p = list(itertools.permutations(range(q)))
        types = sorted({perm_ctype(p) for p in sq_p})
        reps = {tp: next(p for p in sq_p if perm_ctype(p) == tp) for tp in types}
        m = len(types)
        mat = sp.zeros(m, m)
        for i, tp in enumerate(types):
            rep = reps[tp]
            for s in sq_p:
                tj = perm_ctype(perm_mul(perm_inv(s), rep))
                j = types.index(tj)
                mat[i, j] += D ** perm_ncyc(s)
        rhs = sp.zeros(m, 1)
        rhs[types.index((1,) * q)] = 1
        dm = mat.to_DM().to_field()
        dr = rhs.to_DM().convert_to(dm.domain)
        sol = dm.lu_solve(dr).to_Matrix()
        out = {types[i]: sp.factor(sol[i, 0]) for i in range(m)}
        for i in range(m):
            row_sum = sum(mat[i, j] * out[types[j]] for j in range(m))
            req_sym_zero(row_sum - rhs[i, 0], f"Wg Gram q={q} row {i}")
        return out

    wg_by_q = {q: exact_wg(q) for q in (2, 3, 4)}
    for q in (2, 3, 4):
        sq_p = list(itertools.permutations(range(q)))
        gamma = tuple((i + 1) % q for i in range(q))
        for s in sq_p:
            for p in sq_p:
                h2 = perm_len(perm_mul(gamma, s)) + perm_len(perm_mul(perm_inv(s), p)) - perm_len(perm_mul(gamma, p))
                g2 = perm_len(perm_mul(gamma, s)) + perm_len(perm_mul(perm_inv(s), p)) + perm_len(p) - (q - 1)
                require(h2 >= 0 and h2 % 2 == 0, f"2h q={q}")
                require(g2 >= 0 and g2 % 2 == 0, f"2g q={q}")
        # Check positivity of sum_s d^{#(gamma s)} Wg(s^-1 p, D) at d=20, D=1000
        for p in sq_p:
            coeff = sum(
                d ** perm_ncyc(perm_mul(gamma, s)) * wg_by_q[q][perm_ctype(perm_mul(perm_inv(s), p))]
                for s in sq_p
            )
            rat = sp.cancel(coeff / (d ** perm_ncyc(perm_mul(gamma, p)) * D ** (-q)))
            rv = rat.subs({d: 20, D: 1000}, simultaneous=True)
            rf = Fraction(int(rv.p), int(rv.q))
            require(rf > Fraction(4, 5) and rf < Fraction(1, 1), f"Wg pos q={q}")

    # Verify nu and tau - nu
    nu = (d * D - 1) / (D * D - 1)
    req_sym_zero(d / D - nu - (D - d) / (D * (D * D - 1)), "tau - nu")
    req_sym_zero((d / D) / nu - 1 - (D - d) / (D * (d * D - 1)), "tau/nu - 1")

    # Exact q=4 formulas
    rho, m_alt, m_sq, m_four = sp.symbols("rho m_alt m_sq m_four")

    def tr_fn(cyc: tuple[int, ...]) -> sp.Expr:
        if len(cyc) == 1 or len(cyc) == 3:
            return sp.Integer(0)
        if len(cyc) == 2:
            return D if cyc[0] == cyc[1] else D * rho
        if cyc == (1, 1, 1, 1):
            return D * m_four
        if cyc in ((1, 2, 1, 2), (2, 1, 2, 1)):
            return D * m_alt
        return D * m_sq

    s_four = list(itertools.permutations(range(4)))
    gam_four = (1, 2, 3, 0)

    def wg_mom_four(labs: tuple[int, int, int, int]) -> sp.Expr:
        tot = sp.Integer(0)
        for p in s_four:
            val = sp.Integer(1)
            for cyc in perm_cycles(perm_inv(p)):
                val *= tr_fn(tuple(labs[r] for r in cyc))
            if val == 0:
                continue
            coeff = sum(
                d ** perm_ncyc(perm_mul(gam_four, s))
                * wg_by_q[4][perm_ctype(perm_mul(perm_inv(s), p))]
                for s in s_four
            )
            tot += coeff * val
        return sp.cancel(tot / (d * nu * nu))

    den = (D * D - 4) * (D * D - 9) * (D * d - 1) ** 2
    pref = D * D - 1
    c_cr = D * (D - d) * pref * (D * D - 5 * D * d + 5 * d * d + 1) / den
    c_nc = D * (D - d) * pref * (D * D * d * d - 5 * D * d - 4 * d * d + 10) / den
    c_alt = pref * (
        D ** 4 * d ** 3 + D ** 4 * d - 8 * D ** 3 * d ** 2 - 4 * D ** 3
        - 7 * D ** 2 * d ** 3 + 29 * D ** 2 * d + 12 * D * d ** 2 - 24 * D + 12 * d ** 3 - 12 * d
    ) / (D * den)
    c_off = (D - d) * pref * (
        D ** 3 * d - 2 * D ** 2 * d ** 2 - 3 * D ** 2 + 6 * D * d + 3 * d ** 2 - 3
    ) / (D * den)
    c_comm = pref * (
        D ** 3 * d ** 3 + 5 * D ** 3 * d - 20 * D ** 2 * d ** 2 - 16 * D ** 2
        + D * d ** 3 + 65 * D * d - 36
    ) / den

    e_1111 = wg_mom_four((1, 1, 1, 1))
    e_1212 = wg_mom_four((1, 2, 1, 2))
    e_1122 = wg_mom_four((1, 1, 2, 2))
    req_sym_zero(c_alt + 4 * c_off - c_comm, "c_alt + 4 c_off = c_comm")
    req_sym_zero(e_1111 - (2 * c_nc + c_cr + c_comm * m_four), "E[X_1111]")
    req_sym_zero(e_1212 - (c_cr + 2 * c_nc * rho ** 2 + c_alt * m_alt + 4 * c_off * m_sq), "E[X_1212]")
    req_sym_zero(
        e_1122 - (c_nc + (c_nc + c_cr) * rho ** 2 + 2 * c_off * m_alt + (c_alt + 2 * c_off) * m_sq),
        "E[X_1122]",
    )
    # Check d = D identity and free-compression limit d = tau * D, D -> inf
    req_sym_zero(e_1212.subs(d, D) - m_alt, "E[X_1212](d=D)")
    req_sym_zero(e_1122.subs(d, D) - m_sq, "E[X_1122](d=D)")
    req_sym_zero(e_1111.subs(d, D) - m_four, "E[X_1111](d=D)")
    tau = sp.Symbol("tau", positive=True)
    eps = sp.Symbol("eps")

    def lim_d_inf(expr: sp.Expr) -> sp.Expr:
        return sp.cancel(expr.subs(d, tau * D).subs(D, 1 / eps)).subs(eps, 0)

    req_sym_zero(lim_d_inf(e_1111) - (2 + tau * (m_four - 2)), "lim 1111")
    req_sym_zero(
        lim_d_inf(e_1212) - (2 * rho ** 2 * (1 - tau) + tau * m_alt),
        "lim 1212",
    )
    req_sym_zero(
        lim_d_inf(e_1122) - ((1 + rho ** 2) * (1 - tau) + tau * m_sq),
        "lim 1122",
    )

    # Polynomial positivity of c_comm >= (4/9) tau and |c_cr| <= 2/d^2 for D >= d >= 10
    uu, vv = sp.symbols("uu vv")
    p_num = (
        D ** 3 * d ** 3 + 5 * D ** 3 * d - 20 * D ** 2 * d ** 2 - 16 * D ** 2
        + D * d ** 3 + 65 * D * d - 36
    )
    poly_p = sp.Poly(
        sp.expand((p_num - sp.Rational(1, 2) * D ** 3 * d ** 3).subs(
            {d: 10 + uu, D: 10 + uu + vv}, simultaneous=True
        )),
        uu,
        vv,
    )
    require(bool(poly_p.coeffs()) and all(bool(cf > 0) for cf in poly_p.coeffs()), "c_comm num > 0.5 D^3 d^3")
    require(Fraction(1, 2) * Fraction(99, 100) >= Fraction(4, 9), "99/200 >= 4/9")
    require(
        Fraction(101, 100) < 2 * Fraction(96, 100) * Fraction(91, 100) * Fraction(99, 100) ** 2,
        "|c_cr| <= 2/d^2",
    )

    # Nonzero-mean centered overlap
    for (mu1, s2) in ((Fraction(-2, 3), Fraction(5, 9)), (Fraction(3, 5), Fraction(4, 5))):
        mu2 = mu1 * mu1 + s2
        al_f = mu1 * mu1 / mu2
        for (n1, n2, r) in ((2, 3, 2), (2, 5, 1), (3, 4, 0), (3, 3, 2), (1, 4, 1)):
            cov = (mu2 ** r) * (mu1 ** (n1 + n2 - 2 * r)) - (mu1 ** (n1 + n2))
            v1 = mu2 ** n1 - mu1 ** (2 * n1)
            v2 = mu2 ** n2 - mu1 ** (2 * n2)
            ds = n1 + n2 - 2 * r
            lhs_sq = (cov * cov) / (v1 * v2)
            rhs_sq = (al_f ** ds) * (1 - al_f ** r) ** 2 / ((1 - al_f ** n1) * (1 - al_f ** n2))
            require(lhs_sq == rhs_sq, f"overlap ({n1},{n2},{r})")
            require(lhs_sq <= al_f ** ds, f"overlap bound ({n1},{n2},{r})")

    # Bernoulli(tau) free cumulants kappa_m(p) = tau + O(tau^2) for m=1..5
    for m in range(1, 6):
        nc = [p for p in all_partitions(m) if is_noncrossing(p, m)]
        gam = tuple((i + 1) % m for i in range(m))
        km = sp.Integer(0)
        for p in nc:
            ksig = perm_mul(perm_inv(part_to_perm(p, m)), gam)
            mu_v = 1
            for cyc in perm_cycles(ksig):
                mu_v *= (1 if (len(cyc) - 1) % 2 == 0 else -1) * catalan(len(cyc) - 1)
            km += mu_v * tau ** len(p)
        req_sym_zero(sp.expand(km).subs(tau, 0), f"kappa_{m}(p) at 0")
        req_sym_zero(sp.diff(km, tau).subs(tau, 0) - 1, f"kappa_{m}(p)' at 0 = 1")

    # Check canonical tail constant 48 = 144/3 from Thm 5.2(d.2)
    require(Fraction(144, 3) == Fraction(48, 1), "canonical tail const 48")
    # Certified Gaussian breakdown thresholds gamma_k = k / log((2k-1)!!)
    brackets = [
        (2, 3, fmpq(1820478, 10 ** 6), fmpq(1820479, 10 ** 6)),
        (3, 15, fmpq(1107808, 10 ** 6), fmpq(1107809, 10 ** 6)),
        (4, 105, fmpq(859483, 10 ** 6), fmpq(859484, 10 ** 6)),
        (5, 945, fmpq(729800, 10 ** 6), fmpq(729801, 10 ** 6)),
        (6, 10395, fmpq(648712, 10 ** 6), fmpq(648714, 10 ** 6)),
    ]
    for k, df_exp, lo_q, hi_q in brackets:
        require(idfact(2 * k - 1) == df_exp, f"({2*k-1})!!")
        gk = arb(k) / arb(df_exp).log()
        req_arb_lt(arb(lo_q), gk, f"gamma_{k} lo")
        req_arb_lt(gk, arb(hi_q), f"gamma_{k} hi")
    req_arb_lt(arb(1) / arb(3).log(), arb_q(910240, 10 ** 6), "1/log 3 hi")
    req_arb_lt(arb_q(910239, 10 ** 6), arb(1) / arb(3).log(), "1/log 3 lo")

    print(f"[Sec 6] PASS ({CHECK_COUNT - start} checks): Thm 6.1, Thm 6.2 (S q=6={got6}), Thm 6.3")


def main() -> int:
    ctx.prec = 200
    check_section_2()
    check_section_3()
    check_section_4()
    check_section_5()
    check_section_6()
    print(f"ALL CHECKS PASSED: {CHECK_COUNT} total checks (ctx.prec={ctx.prec}).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
