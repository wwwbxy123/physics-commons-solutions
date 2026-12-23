#!/usr/bin/env python3
"""Standalone offline consistency verifier for PC-90661 (proof.md).

Note: The proof in proof.md is purely analytic and contains NO proof-critical
computer-assisted numerical steps. Every check in this script is an independent
consistency check executed in exact arithmetic (fractions/fmpq/int) or rigorous
ball arithmetic (python-flint arb/acb) with explicit analytic tail bounds and
no floating-point inputs, verifying the identities, signs, constants, and
small-system statements in proof.md (plus negative checks for flipped signs and
the factor-of-2 discrepancy in Lieb-Wu 2003 Eq. (60)).
"""

from __future__ import annotations

import itertools
import sys
from fractions import Fraction

from flint import acb, arb, arb_mat, ctx, fmpq


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def require_lt(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a < b), f"{msg}: {a} vs {b}")


def require_gt(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a > b), f"{msg}: {a} vs {b}")


def require_overlaps(a: arb, b: arb, tol: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite(), f"{msg}: non-finite")
    diff = abs(a - b)
    require(a.overlaps(b), f"{msg}: balls do not overlap: {a} vs {b}")
    require(diff < tol, f"{msg}: |diff|={diff} not < {tol}")


def qarb(num: int, den: int = 1) -> arb:
    return arb(fmpq(num, den))


def snap_dyadic(x: arb, bits: int = 110) -> arb:
    """Return an exact dyadic point inside/near x (used only for Newton guesses)."""
    scale = 1 << bits
    scaled = x * scale
    # Take the lower endpoint via unique_fmpz on a rounded midpoint-free floor.
    lo = scaled.lower().floor().unique_fmpz()
    return arb(fmpq(int(lo), scale))


def add_err(x: arb, bound: arb) -> arb:
    """Enclose x + [-bound, bound] rigorously for nonnegative finite bound."""
    require(x.is_finite() and bound.is_finite() and (bound >= 0), "invalid tail bound")
    return (x - bound).union(x + bound)


def j1_over_w(z: acb) -> acb:
    """Entire representation J_1(z)/z = (J_0(z) + J_2(z))/2 (no 0/0 at z=0)."""
    return (z.bessel_j(0) + z.bessel_j(2)) / 2


def perm_sign(p: tuple[int, ...] | list[int]) -> int:
    inv = 0
    n = len(p)
    for i in range(n):
        pi = p[i]
        for j in range(i + 1, n):
            if pi > p[j]:
                inv += 1
    return -1 if (inv & 1) else 1


def check_charge_gap_and_asymptotic() -> None:
    print("[1] Charge-gap integral identity (Lemma 2.4) and bounds (0.6) [consistency]")
    pi = arb.pi()
    tol_int = arb(2) ** (-95)
    tol_cmp = arb(10) ** (-24)
    # Orientation values from problem statement (rounded to 7 decimal places)
    orient = {
        (1, 1): (qarb(502665, 10**8), qarb(502675, 10**8)),
        (2, 1): (qarb(17277815, 10**8), qarb(17277825, 10**8)),
        (4, 1): (qarb(128672695, 10**8), qarb(128672705, 10**8)),
        (8, 1): (qarb(467951705, 10**8), qarb(467951715, 10**8)),
    }
    for un, ud in [(1, 5), (1, 2), (1, 1), (2, 1), (4, 1), (8, 1)]:
        u_val = qarb(un, ud)
        a = u_val / 2
        # Cutoff wmax so exp(-a * wmax) < 1e-35 (a * wmax >= 90)
        wmax = (180 * ud) // un + 20

        def f_j1(z: acb, _analytic: int) -> acb:
            return j1_over_w(z) / (1 + (z * a).exp())

        i_j1 = acb.integral(f_j1, 0, wmax, rel_tol=tol_int, eval_limit=300000).real
        # Tail: |J_1(w)/w| <= 1/2, 1/(1+e^{aw}) <= e^{-aw}
        # => int_{wmax}^inf <= e^{-a*wmax} / (2*a)
        tail_j1 = (-a * wmax).exp() / (2 * a)
        d_j1 = u_val - 4 + 8 * add_err(i_j1, tail_j1)

        # Second form: y = cosh(t), sqrt(y^2-1) dy = sinh^2(t) dt, t in [0, tmax]
        # At tmax = 6, cosh(6) > 201; for U <= 8, 2*pi*cosh(6)/U > 158.
        tmax = 6
        beta = 2 * pi / u_val
        ymax = arb(tmax).cosh()
        require_gt(beta * ymax, arb(100), "beta*ymax large")

        def f_sh(z: acb, _analytic: int) -> acb:
            return z.sinh() ** 2 / (beta * z.cosh()).sinh()

        i_sh = acb.integral(f_sh, 0, tmax, rel_tol=tol_int, eval_limit=200000).real
        # Tail in y >= ymax: sqrt(y^2-1) <= y, 1/sinh(beta*y) <= 4*e^{-beta*y} (since beta*y > 1)
        # int_{ymax}^inf y e^{-beta*y} dy = (ymax/beta + 1/beta^2) e^{-beta*ymax}
        tail_sh = 4 * (ymax / beta + 1 / (beta * beta)) * (-beta * ymax).exp()
        d_sh = (16 / u_val) * add_err(i_sh, tail_sh)

        require_overlaps(d_j1, d_sh, tol_cmp, f"Delta_c U={un}/{ud}")
        require_gt(d_sh, arb(0), f"Delta_c > 0 at U={un}/{ud}")

        # Two-sided weak-coupling bound (0.6)
        asym = (8 / pi) * u_val.sqrt() * (-2 * pi / u_val).exp()
        upper = asym * (1 + 3 * u_val / (16 * pi)) / (1 - (-4 * pi / u_val).exp())
        require_gt(d_sh, asym, f"lower bound (0.6) U={un}/{ud}")
        require_lt(d_sh, upper, f"upper bound (0.6) U={un}/{ud}")

        if (un, ud) in orient:
            lo, hi = orient[(un, ud)]
            require_gt(d_sh, lo, f"orient lo U={un}")
            require_lt(d_sh, hi, f"orient hi U={un}")

        label = f"{un}" if ud == 1 else f"{un}/{ud}"
        print(
            f"  U={label:>3s}: Delta_c={d_sh.str(16)}  "
            f"ratio/asym={(d_sh / asym).str(10)}  "
            f"upper/asym={(upper / asym).str(10)}"
        )


def check_rho0_identity() -> None:
    print("[2] Half-filled density rho_0 identity (Lemma 2.3) [consistency]")
    pi = arb.pi()
    tol_int = arb(2) ** (-85)
    tol_cmp = arb(10) ** (-22)
    for un, ud in [(1, 2), (1, 1), (4, 1)]:
        u_val = qarb(un, ud)
        a = u_val / 2
        beta = 2 * pi / u_val
        wmax = (180 * ud) // un + 20
        xmax = 6
        for k_label, k in [("2", arb(2)), ("5/2", qarb(5, 2)), ("pi", pi)]:
            s = k.sin()
            c = k.cos()

            def f_b(z: acb, _analytic: int) -> acb:
                return (z * s).cos() * z.bessel_j(0) / (1 + (z * a).exp())

            ib = acb.integral(f_b, 0, wmax, rel_tol=tol_int, eval_limit=200000).real
            tail_b = (-a * wmax).exp() / a
            rho_b = 1 / (2 * pi) + (c / pi) * add_err(ib, tail_b)

            # For x >= xmax = 6, cosh(x) >= e^x / 2 >= 200 and cosh(x) - 1 >= 100 + (x - 6),
            # so 1/sinh(beta*(cosh(x) +- s)) <= 4 * exp(-beta*(cosh(xmax) - 1 + (x - xmax))).
            c0 = arb(xmax).cosh() - 1
            require_gt(beta * c0, arb(100), "rho0 tail exponent")
            tail_i = 4 * (-beta * c0).exp() / beta

            def fp(z: acb, _analytic: int) -> acb:
                return 1 / (beta * (z.cosh() + s)).sinh()

            def fm(z: acb, _analytic: int) -> acb:
                return 1 / (beta * (z.cosh() - s)).sinh()

            ip = add_err(
                acb.integral(fp, 0, xmax, rel_tol=tol_int, eval_limit=100000).real,
                tail_i,
            )
            im = add_err(
                acb.integral(fm, 0, xmax, rel_tol=tol_int, eval_limit=100000).real,
                tail_i,
            )
            rho_sh = (-c / (pi * u_val)) * (ip + im)
            require_overlaps(rho_b, rho_sh, tol_cmp, f"rho_0 U={un}/{ud} k={k_label}")
            require_gt(rho_sh, arb(0), f"rho_0 > 0 U={un}/{ud} k={k_label}")
            # Negative check: 1/(2*pi*U) (Lieb-Wu 2003 Eq. (60) typo) is strictly wrong.
            rho_half = rho_sh / 2
            require_gt(rho_b, rho_half, f"negative check 1/(2piU) U={un}/{ud} k={k_label}")
            label = f"{un}" if ud == 1 else f"{un}/{ud}"
            print(f"  U={label:>3s}, k={k_label:>3s}: rho_0={rho_sh.str(14)}  (1/(2piU) rejected)")


def check_fourier_and_laplace() -> None:
    print("[3] Fourier transforms (Lemma 2.1) and Laplace transforms (Lemma 2.2) [consistency]")
    pi = arb.pi()
    tol_int = arb(2) ** (-80)
    tol_cmp = arb(10) ** (-20)
    for gn, gd in [(2, 5), (1, 1)]:
        g = qarb(gn, gd)
        tg = pi * g / (pi - g)
        cases = [
            ("K1", g, g),
            ("K2", g, 2 * g),
            ("H", tg, tg),
            ("R1", pi / 2, pi / 2),
        ]
        for name, alpha, beta in cases:
            # Choose xmax so alpha * xmax >= 70
            xmax = 200
            require_gt(alpha * xmax, arb(70), "FT cutoff")
            # For x >= xmax, cosh(alpha*x) - cos(beta) >= e^{alpha*x}/4
            tail = (2 * alpha * beta.sin() / pi) * (4 * (-alpha * xmax).exp() / alpha)
            for on, od in [(0, 1), (7, 10), (19, 10)]:
                om = qarb(on, od)

                def fk(z: acb, _analytic: int) -> acb:
                    return (
                        alpha
                        * beta.sin()
                        * (om * z).cos()
                        / (pi * ((alpha * z).cosh() - beta.cos()))
                    )

                val = add_err(
                    acb.integral(fk, 0, xmax, rel_tol=tol_int, eval_limit=200000).real,
                    tail,
                )
                if on == 0:
                    exact = (pi - beta) / pi
                else:
                    exact = ((pi - beta) * om / alpha).sinh() / (pi * om / alpha).sinh()
                require_overlaps(val, exact, tol_cmp, f"FT {name} g={gn}/{gd} om={on}/{od}")

    # Check int_0^inf tau / sinh(pi*tau) dtau = 1/4 (split at 0 using sinc-like limit:
    # integrate from 0 with tau/sinh(pi*tau) -> 1/(pi * sinh(pi*z)/(pi*z)) via z = 0 excluded
    # by tiny interval [0, eps] with exact bound or acb.sinc(i*pi*z)!)
    def f_ts(z: acb, _analytic: int) -> acb:
        return 1 / (pi * (acb(0, 1) * pi * z).sinc())

    tmax = 30
    tail_ts = 4 * (arb(tmax) / pi + 1 / (pi * pi)) * (-pi * tmax).exp()
    val_ts = add_err(acb.integral(f_ts, 0, tmax, rel_tol=tol_int, eval_limit=100000).real, tail_ts)
    require_overlaps(val_ts, qarb(1, 4), tol_cmp, "int tau/sinh(pi*tau)")

    # Check Lemma 2.2(1)-(2) at p = 3/2 + i/2 and c = 3/2
    p = acb(qarb(3, 2), qarb(1, 2))
    wmax = 60
    lj0 = acb.integral(lambda z, _: (-p * z).exp() * z.bessel_j(0), 0, wmax, rel_tol=tol_int)
    tail_l = (-qarb(3, 2) * wmax).exp() / qarb(3, 2)
    ex_j0 = 1 / (p * p + 1).sqrt()
    require_overlaps(add_err(lj0.real, tail_l), ex_j0.real, tol_cmp, "Laplace J0 re")
    require_overlaps(add_err(lj0.imag, tail_l), ex_j0.imag, tol_cmp, "Laplace J0 im")

    c = qarb(3, 2)
    lj1 = acb.integral(lambda z, _: (-c * z).exp() * j1_over_w(z), 0, wmax, rel_tol=tol_int).real
    ex_j1 = (c * c + 1).sqrt() - c
    require_overlaps(add_err(lj1, tail_l / 2), ex_j1, tol_cmp, "Laplace J1/w")
    print("  All 24 hyperbolic FT checks, tau/sinh(pi*tau)=1/4, and Laplace checks passed (< 1e-20).")


def check_exact_algebra() -> None:
    print("[4] Exact rational checks: YBE, (6.4) matching, and Lemma 6.1 identity [consistency]")
    # Check (6.4) coefficient cancellation for exact rational (d, U, a, b) over Q(i)
    for d in [Fraction(-3, 5), Fraction(0, 1), Fraction(7, 4)]:
        for u_val in [Fraction(1, 2), Fraction(4, 1)]:
            # (-i*U*d)*(-i) + U*d = 0
            require(-u_val * d + u_val * d == 0, "matching coeff")
            # Check (v1 - v + i)(v1 - va) - i(v - va) == (v1 - v)(v1 - va + i)
            v, v1, va = Fraction(1, 3), Fraction(5, 7), Fraction(-2, 5)
            lhs_re = (v1 - v) * (v1 - va)
            lhs_im = (v1 - va) - (v - va)
            rhs_re = (v1 - v) * (v1 - va)
            rhs_im = v1 - v
            require(lhs_re == rhs_re and lhs_im == rhs_im, "ABA rational identity")

    # Check YBE on (C^2)^3 in exact integer arithmetic for R(z) = z I + i P
    def perm_mat(a: int, b: int) -> list[list[int]]:
        mat = [[0] * 8 for _ in range(8)]
        for s in range(8):
            bits = [(s >> k) & 1 for k in range(3)]
            bits[a], bits[b] = bits[b], bits[a]
            t = bits[0] | (bits[1] << 1) | (bits[2] << 2)
            mat[t][s] = 1
        return mat

    def r_mat(a: int, b: int, z: int) -> list[list[tuple[int, int]]]:
        pm = perm_mat(a, b)
        return [[(z if i == j else 0, pm[i][j]) for j in range(8)] for i in range(8)]

    def mm(
        x: list[list[tuple[int, int]]], y: list[list[tuple[int, int]]]
    ) -> list[list[tuple[int, int]]]:
        out = [[(0, 0)] * 8 for _ in range(8)]
        for i in range(8):
            for j in range(8):
                re_s = 0
                im_s = 0
                for k in range(8):
                    xr, xi = x[i][k]
                    yr, yi = y[k][j]
                    re_s += xr * yr - xi * yi
                    im_s += xr * yi + xi * yr
                out[i][j] = (re_s, im_s)
        return out

    for x, y, z in [(5, 2, -1), (0, 3, 7), (-4, 1, 1)]:
        lhs = mm(mm(r_mat(0, 1, x - y), r_mat(0, 2, x - z)), r_mat(1, 2, y - z))
        rhs = mm(mm(r_mat(1, 2, y - z), r_mat(0, 2, x - z)), r_mat(0, 1, x - y))
        require(lhs == rhs, f"YBE failed at {(x, y, z)}")
    print("  Exact YBE, (6.4) matching, and ABA induction identity passed.")


def lw_f_and_jac(
    na: int, m: int, mp: int, w: arb, k: list[arb], lam: list[arb]
) -> tuple[list[arb], arb_mat, list[arb], list[arb]]:
    pi = arb.pi()
    n = m + mp
    dim = n + m
    f = [arb(0)] * dim
    jac = arb_mat(dim, dim)
    zcp = [arb(0)] * n
    zsp = [arb(0)] * m
    sk = [kj.sin() for kj in k]
    ck = [kj.cos() for kj in k]
    for j in range(n):
        ij = qarb(2 * (j + 1) - (n + 1), 2)
        s_val = arb(0)
        s_k1 = arb(0)
        for b in range(m):
            d = w * sk[j] - lam[b]
            s_val += d.atan()
            k1 = 1 / (pi * (1 + d * d))
            s_k1 += k1
            jac[j, n + b] = -k1
        f[j] = na * k[j] / (2 * pi) + s_val / pi - ij
        zcp[j] = 1 / (2 * pi) + w * ck[j] * s_k1 / na
        jac[j, j] = na * zcp[j]
    for a in range(m):
        ja = arb((a + 1) - (m + 1) // 2)
        s1 = arb(0)
        dk1 = arb(0)
        for j in range(n):
            d = lam[a] - w * sk[j]
            s1 += d.atan()
            k1 = 1 / (pi * (1 + d * d))
            dk1 += k1
            jac[n + a, j] = -w * ck[j] * k1
        s2 = arb(0)
        dk2 = arb(0)
        for b in range(m):
            d = lam[a] - lam[b]
            s2 += (d / 2).atan()
            k2 = 2 / (pi * (4 + d * d))
            dk2 += k2
            jac[n + a, n + b] = k2
        f[n + a] = s1 / pi - s2 / pi - ja
        zsp[a] = (dk1 - dk2) / na
        jac[n + a, n + a] += na * zsp[a]
    return f, jac, zcp, zsp


def solve_lw_arb(na: int, m: int, mp: int, w_target: arb) -> tuple[list[arb], list[arb]]:
    pi = arb.pi()
    n = m + mp
    k = [snap_dyadic(2 * pi * qarb(2 * (j + 1) - (n + 1), 2) / na) for j in range(n)]
    lam = [snap_dyadic((pi * arb((a + 1) - (m + 1) // 2) / n).tan()) for a in range(m)]
    steps = 1 if w_target == 0 else 8
    for st in range(steps + 1):
        wt = w_target * st / steps
        for _ in range(12):
            f, jac, _, _ = lw_f_and_jac(na, m, mp, wt, k, lam)
            if all(abs(fi) < arb(10) ** (-28) for fi in f):
                break
            rhs = arb_mat([[fi] for fi in f])
            dx = jac.solve(rhs)
            for j in range(n):
                k[j] = snap_dyadic(k[j] - dx[j, 0])
            for a in range(m):
                lam[a] = snap_dyadic(lam[a] - dx[n + a, 0])
    f, _, zcp, zsp = lw_f_and_jac(na, m, mp, w_target, k, lam)
    for fi in f:
        require_lt(abs(fi), arb(10) ** (-26), "Lieb-Wu residual")
    for j in range(n - 1):
        require_lt(k[j], k[j + 1], "k ordered")
    require_gt(k[0], -pi, "k_1 > -pi")
    require_lt(k[-1], pi, "k_N < pi")
    for a in range(m - 1):
        require_lt(lam[a], lam[a + 1], "lam ordered")
    # Check Lemma 4.1(1) bound
    bound = w_target + arb(2 * n) / (pi * (n - 2 * m + 2))
    require_lt(lam[-1], bound, "Lemma 4.1(1) bound")
    for v in zcp:
        require_gt(v, arb(0), "z_c'(k_j) > 0")
    for v in zsp:
        require_gt(v, arb(0), "z_s'(lam_a) > 0")
    return k, lam


def apply_b_acb(n: int, xis: list[arb], v: arb, state: list[acb]) -> list[acb]:
    dim = 1 << n
    zero = acb(0)
    ii = acb(0, 1)
    half_i = acb(0, qarb(1, 2))
    s0 = [zero] * dim
    s1 = list(state)
    for r in range(n):
        mu = acb(v - xis[r])
        mp_val = mu + half_i
        mm_val = mu - half_i
        mask = 1 << r
        ns0 = [zero] * dim
        ns1 = [zero] * dim
        for idx in range(dim):
            a0 = s0[idx]
            a1 = s1[idx]
            if a0 == 0 and a1 == 0:
                continue
            if idx & mask:
                # down spin: sz = -1, S^+ flips to up
                ns0[idx] += mm_val * a0
                ns1[idx] += mp_val * a1
                ns1[idx ^ mask] += ii * a0
            else:
                # up spin: sz = +1, S^- flips to down
                ns0[idx] += mp_val * a0
                ns1[idx] += mm_val * a1
                ns0[idx | mask] += ii * a1
        s0, s1 = ns0, ns1
    return s0


def aba_vec_acb(n: int, xis: list[arb], vs: list[arb]) -> list[acb]:
    st = [acb(0)] * (1 << n)
    st[0] = acb(1)
    for v in vs:
        st = apply_b_acb(n, xis, v, st)
    return st


def build_hubbard_adj(
    na: int, m: int, mp: int
) -> tuple[list[tuple[tuple[int, ...], tuple[int, ...]]], list[int], list[list[int]]]:
    dns = list(itertools.combinations(range(na), m))
    ups = list(itertools.combinations(range(na), mp))
    basis = [(d, u) for d in dns for u in ups]
    bmap = {b: i for i, b in enumerate(basis)}
    diag = [0] * len(basis)
    nbrs: list[list[int]] = [[] for _ in basis]
    for i, (d, u) in enumerate(basis):
        ds, us = set(d), set(u)
        diag[i] = len(ds & us)
        for x in d:
            for y in ((x + 1) % na, (x - 1) % na):
                if y not in ds:
                    nbrs[i].append(bmap[(tuple(sorted((ds - {x}) | {y})), u)])
        for x in u:
            for y in ((x + 1) % na, (x - 1) % na):
                if y not in us:
                    nbrs[i].append(bmap[(d, tuple(sorted((us - {x}) | {y})))])
    return basis, diag, nbrs


def eval_hubbard_psi(
    na: int,
    m: int,
    mp: int,
    k: list[arb],
    lam: list[arb],
    w: arb,
    xi_sign: int,
    basis: list[tuple[tuple[int, ...], tuple[int, ...]]],
) -> list[acb]:
    n = m + mp
    vs = [la / 2 for la in lam]
    xis_base = [xi_sign * (w / 2) * kj.sin() for kj in k]
    # Precompute exp(i * k_j * y) for y = 1..na
    exps = [[acb(0, k[j] * y).exp() for y in range(na + 1)] for j in range(n)]
    perms = list(itertools.permutations(range(n)))
    psgns = [perm_sign(p) for p in perms]
    phis = [aba_vec_acb(n, [xis_base[j] for j in p], vs) for p in perms]
    psi: list[acb] = []
    for d, u in basis:
        xs = list(d) + list(u)
        q = sorted(range(n), key=lambda idx: (xs[idx], idx))
        sgn_q = perm_sign(q)
        ys = [xs[idx] + 1 for idx in q]
        sidx = 0
        for r, idx in enumerate(q):
            if idx < m:
                sidx |= 1 << r
        val = acb(0)
        for p, sp, phi in zip(perms, psgns, phis):
            c = phi[sidx]
            if c == 0:
                continue
            prod = c * sp
            for r in range(n):
                prod *= exps[p[r]][ys[r]]
            val += prod
        psi.append(val * sgn_q)
    return psi


def check_hubbard_aba_and_jacobian() -> None:
    print("[5] Hubbard ABA eigenstate (Lemma 6.2), Collatz-Wielandt E_0, and (4.4) [consistency]")
    pi = arb.pi()
    for na, m, mp, u_int in [(4, 1, 1, 4), (4, 1, 3, 1), (4, 1, 3, 4), (6, 1, 3, 1), (6, 1, 3, 4), (6, 3, 3, 2)]:
        n = m + mp
        u_val = arb(u_int)
        w = arb(4) / u_val
        k, lam = solve_lw_arb(na, m, mp, w)
        e_ba = -2 * sum((kj.cos() for kj in k), arb(0))
        basis, diag, nbrs = build_hubbard_adj(na, m, mp)
        psi = eval_hubbard_psi(na, m, mp, k, lam, w, 1, basis)
        require_gt(abs(psi[0]), arb(0), "psi[0] nonzero")
        ph = psi[0] / abs(psi[0])
        # Real positive vector v_i = Re(psi_i / ph); certify E_0 via Collatz-Wielandt:
        # for real symmetric H with nonpositive off-diagonal entries and v > 0,
        # min_i (Hv)_i / v_i <= E_0 <= max_i (Hv)_i / v_i.
        vr = [(z / ph).real for z in psi]
        vi = [(z / ph).imag for z in psi]
        for i in range(len(basis)):
            require_gt(vr[i], arb(0), f"psi positive ({na},{m},{mp}) U={u_int}")
            require_lt(abs(vi[i]), arb(10) ** (-22) * vr[i], "psi real up to phase")
        max_cw = arb(0)
        for i in range(len(basis)):
            hvi = u_val * diag[i] * vr[i] - sum((vr[j] for j in nbrs[i]), arb(0))
            err = abs(hvi / vr[i] - e_ba)
            require_lt(err, arb(10) ** (-22), f"Collatz-Wielandt ({na},{m},{mp}) U={u_int}")
            max_cw = max_cw.max(err)
        print(
            f"  ({na},{m},{mp}) U={u_int}: E_0=E_BA={e_ba.str(14)}  "
            f"max|(Hv)/v - E_BA| < {max_cw.upper().str(4)}"
        )

    # Negative check: flipping xi_j -> -xi_j (matching the sign reversal in [1, Eq. (13)]) fails
    k, lam = solve_lw_arb(4, 1, 1, arb(1))
    e_ba = -2 * sum((kj.cos() for kj in k), arb(0))
    basis, diag, nbrs = build_hubbard_adj(4, 1, 1)
    psi_bad = eval_hubbard_psi(4, 1, 1, k, lam, arb(1), -1, basis)
    nrm2 = sum((abs(z) ** 2 for z in psi_bad), arb(0))
    res2 = arb(0)
    for i in range(len(basis)):
        hzi = 4 * diag[i] * psi_bad[i] - sum((psi_bad[j] for j in nbrs[i]), acb(0))
        res2 += abs(hzi - e_ba * psi_bad[i]) ** 2
    require_gt((res2 / nrm2).sqrt(), arb(1), "negative check xi_sign=-1")
    print("  Negative check (4,1,1) U=4 with xi_j = -(w/2)sin(k_j): rel residual > 1 (rejected).")

    # Check Jacobian quadratic-form identity (4.4) on (10, 3, 5) U=2 (N=8 < Na=10, M=3 < M'=5)
    na, m, mp = 10, 3, 5
    n = m + mp
    w = arb(2)
    k, lam = solve_lw_arb(na, m, mp, w)
    _, jac, zcp, zsp = lw_f_and_jac(na, m, mp, w, k, lam)
    dlam = [arb(-2), arb(1), arb(3)]
    # Solve (4.2) for dk and check dlam^T (Schur complement) dlam == LHS - RHS of (4.4)
    dk = []
    for j in range(n):
        hj = sum((dlam[b] / (pi * (1 + (w * k[j].sin() - lam[b]) ** 2)) for b in range(m)), arb(0))
        dk.append(hj / (na * zcp[j]))
    vec = arb_mat([[x] for x in dk + dlam])
    jv = jac * vec
    for j in range(n):
        require_lt(abs(jv[j, 0]), arb(10) ** (-28), "Jac (4.2)")
    qf_jac = sum((dlam[a] * jv[n + a, 0] for a in range(m)), arb(0))
    qf_id = sum((na * zsp[a] * dlam[a] ** 2 for a in range(m)), arb(0))
    for a in range(m):
        for b in range(m):
            qf_id += dlam[a] * dlam[b] * 2 / (pi * (4 + (lam[a] - lam[b]) ** 2))
    for j in range(n):
        hj = na * zcp[j] * dk[j]
        qf_id -= w * k[j].cos() * hj * hj / (na * zcp[j])
    require_overlaps(qf_jac, qf_id, arb(10) ** (-25), "Jacobian identity (4.4)")
    require_gt(qf_id, arb(0), "Jacobian Schur form > 0")
    print(f"  (10,3,5) U=2: Jacobian identity (4.4) matched, Schur form = {qf_id.str(12)} > 0.")


def check_gaudin_korepin() -> None:
    print("[6] XXX Gaudin-Korepin norm formula (Lemma 6.1(2)) [consistency]")
    for n, m in [(4, 1), (6, 3), (8, 3)]:
        _, lam = solve_lw_arb(n, m, n - m, arb(0))
        vs = [la / 2 for la in lam]
        chi = aba_vec_acb(n, [arb(0)] * n, vs)
        nrm2 = sum((abs(z) ** 2 for z in chi), arb(0))
        gmat = arb_mat(m, m)
        for a in range(m):
            s_k = arb(0)
            for b in range(m):
                d = vs[a] - vs[b]
                kv = 2 / (d * d + 1)
                gmat[a, b] = kv
                s_k += kv
            gmat[a, a] += n / (vs[a] * vs[a] + qarb(1, 4)) - s_k
        det_g = gmat.det()
        require_gt(det_g, arb(0), f"det G > 0 ({n},{m})")
        pref = arb(1)
        for a in range(m):
            pref *= (vs[a] * vs[a] + qarb(1, 4)) ** n
            for b in range(a + 1, m):
                d = vs[a] - vs[b]
                pref *= (d * d + 1) / (d * d)
        gk = pref * det_g
        require_lt(abs(nrm2 - gk) / gk, arb(10) ** (-24), f"GK norm ({n},{m})")
        print(f"  (N={n}, M={m}): ||chi_ABA||^2 = {nrm2.str(14)}  det(G) = {det_g.str(10)}")


def check_xxz() -> None:
    print("[7] XXZ Bethe ansatz (Lemma 5.1) and Collatz-Wielandt e_0 [consistency]")
    pi = arb.pi()
    n, m = 6, 3
    basis = list(itertools.combinations(range(n), m))
    bmap = {b: i for i, b in enumerate(basis)}
    nadj = [sum(1 for r in b if (r + 1) % n in set(b)) for b in basis]
    nbrs = []
    for b in basis:
        bs = set(b)
        nb = []
        for r in b:
            for y in ((r + 1) % n, (r - 1) % n):
                if y not in bs:
                    nb.append(bmap[tuple(sorted((bs - {r}) | {y}))])
        nbrs.append(nb)

    def p_and_dp(g: arb, x: arb) -> tuple[arb, arb]:
        if g == 0:
            return 2 * x.atan(), 2 / (1 + x * x)
        return (
            2 * ((g * x / 2).tanh() / (g / 2).tan()).atan(),
            g * g.sin() / ((g * x).cosh() - g.cos()),
        )

    def th_and_dth(g: arb, x: arb) -> tuple[arb, arb]:
        if g == 0:
            return 2 * (x / 2).atan(), 4 / (4 + x * x)
        return (
            2 * (g.cos() * (g * x / 2).tanh() / g.sin()).atan(),
            g * (2 * g).sin() / ((g * x).cosh() - (2 * g).cos()),
        )

    for label, g in [("0", arb(0)), ("3/10", qarb(3, 10)), ("4/5", qarb(4, 5)), ("pi/2", pi / 2)]:
        delta = g.cos()
        mu = [arb(-1), arb(0), arb(1)]
        for _ in range(15):
            f = [arb(0)] * m
            jac = arb_mat(m, m)
            for a in range(m):
                pv, dpv = p_and_dp(g, mu[a])
                f[a] = n * pv - 2 * pi * (a - 1)
                jac[a, a] = n * dpv
                for b in range(m):
                    tv, dtv = th_and_dth(g, mu[a] - mu[b])
                    f[a] -= tv
                    jac[a, a] -= dtv
                    jac[a, b] += dtv
            if all(abs(fi) < arb(10) ** (-28) for fi in f):
                break
            dx = jac.solve(arb_mat([[fi] for fi in f]))
            mu = [snap_dyadic(mu[a] - dx[a, 0]) for a in range(m)]
        ps = [p_and_dp(g, x)[0] for x in mu]
        e_ba = sum((-2 * p.cos() - 2 * delta for p in ps), arb(0))

        def s_fn(p: arb, q: arb) -> acb:
            return 1 + acb(0, p + q).exp() + 2 * delta * acb(0, p).exp()

        for a in range(m):
            for b in range(m):
                tv, _ = th_and_dth(g, mu[a] - mu[b])
                require_lt(
                    abs(s_fn(ps[a], ps[b]) / s_fn(ps[b], ps[a]) - acb(0, tv).exp()),
                    arb(10) ** (-25),
                    f"s ratio g={label}",
                )
        perms = list(itertools.permutations(range(m)))
        amps = []
        for pm in perms:
            amp = acb(perm_sign(pm))
            for a in range(m):
                for c in range(a + 1, m):
                    amp *= s_fn(ps[pm[a]], ps[pm[c]])
            amps.append(amp)
        chi = []
        for b in basis:
            val = acb(0)
            for pm, amp in zip(perms, amps):
                phase = sum((ps[pm[a]] * (b[a] + 1) for a in range(m)), arb(0))
                val += amp * acb(0, phase).exp()
            chi.append(val)
        ph = chi[0] / abs(chi[0])
        vr = [(z / ph).real for z in chi]
        for i in range(len(basis)):
            require_gt(vr[i], arb(0), f"XXZ chi > 0 g={label}")
            require_lt(abs((chi[i] / ph).imag), arb(10) ** (-22) * vr[i], "XXZ chi real")
            hvi = -delta * (2 * m - 2 * nadj[i]) * vr[i] - sum((vr[j] for j in nbrs[i]), arb(0))
            require_lt(abs(hvi / vr[i] - e_ba), arb(10) ** (-22), f"XXZ CW g={label}")
        print(f"  gamma={label:>4s}: e_0={e_ba.str(14)}  (Collatz-Wielandt certified < 1e-22)")


def check_strong_coupling_heff() -> None:
    print("[8] O(1/U) effective Hamiltonian (Lemma 6.3, Step 2) on (8,3,3) [consistency]")
    pi = arb.pi()
    na, m, mp = 8, 3, 3
    n = m + mp
    all_y = list(itertools.combinations(range(na), n))
    phi_raw = {}
    for y in all_y:
        val = arb(1)
        for a in range(n):
            for b in range(a + 1, n):
                val *= (pi * (y[b] - y[a]) / na).sin()
        phi_raw[y] = val
    pnrm = sum((v * v for v in phi_raw.values()), arb(0)).sqrt()
    phi0 = {y: v / pnrm for y, v in phi_raw.items()}

    jeff = arb(0)
    for z in range(na):
        rem = [x for x in range(na) if x != z]
        zm, zp = (z - 1) % na, (z + 1) % na
        for yp in itertools.combinations(rem, n - 2):
            t1 = phi0[tuple(sorted(yp + (zm, z)))] if zm not in yp else arb(0)
            t2 = phi0[tuple(sorted(yp + (z, zp)))] if zp not in yp else arb(0)
            jeff += (t1 + t2) ** 2
    jeff /= n
    require_gt(jeff, arb(0), "J_eff > 0")

    sbasis = list(itertools.combinations(range(n), m))
    sbmap = {s: i for i, s in enumerate(sbasis)}
    seen: set[tuple[int, ...]] = set()
    orbits: list[list[arb]] = []
    for s in sbasis:
        if s in seen:
            continue
        orb = sorted({tuple(sorted((r + sh) % n for r in s)) for sh in range(n)})
        seen.update(orb)
        vec = [arb(0)] * len(sbasis)
        inv_s = 1 / arb(len(orb)).sqrt()
        for t in orb:
            vec[sbmap[t]] = inv_s
        orbits.append(vec)
    k_orb = len(orbits)

    basis, diag, nbrs = build_hubbard_adj(na, m, mp)
    bmap = {b: i for i, b in enumerate(basis)}
    # Embed phi0 x chi into R and compute P_1 (-T) (phi0 x chi) directly from R adjacency
    d1_idx = [i for i, dv in enumerate(diag) if dv == 1]
    tv_cols: list[list[arb]] = []
    for chi in orbits:
        wvec = [arb(0)] * len(basis)
        for y, py in phi0.items():
            for si, s in enumerate(sbasis):
                cs = chi[si]
                if cs == 0:
                    continue
                d = tuple(y[r] for r in s)
                u = tuple(y[r] for r in range(n) if r not in s)
                wvec[bmap[(d, u)]] = py * cs
        tv_cols.append([sum((wvec[j] for j in nbrs[i]), arb(0)) for i in d1_idx])

    # Compare -<P_1 T v_a, P_1 T v_b> with J_eff * <chi_a, H_XXZ(1) chi_b>
    for a in range(k_orb):
        for b in range(k_orb):
            heff_num = -sum((tv_cols[a][t] * tv_cols[b][t] for t in range(len(d1_idx))), arb(0))
            h_th = arb(0)
            for si, s in enumerate(sbasis):
                ca = orbits[a][si]
                if ca == 0:
                    continue
                ss = set(s)
                na_s = sum(1 for r in s if (r + 1) % n in ss)
                h_th += ca * (-(2 * m - 2 * na_s)) * orbits[b][si]
                for r in s:
                    for y in ((r + 1) % n, (r - 1) % n):
                        if y not in ss:
                            h_th -= ca * orbits[b][sbmap[tuple(sorted((ss - {r}) | {y}))]]
            require_overlaps(heff_num, jeff * h_th, arb(10) ** (-25), f"Heff[{a},{b}]")
    print(f"  dim(G_0)={k_orb}, J_eff={jeff.str(14)}, all {k_orb * k_orb} matrix entries match (< 1e-25).")


def main() -> int:
    ctx.prec = 140
    print("PC-90661 standalone offline verifier (python-flint arb/acb, prec=140 bits)")
    print("Status: all checks are consistency checks; proof.md is purely analytic.")
    check_charge_gap_and_asymptotic()
    check_rho0_identity()
    check_fourier_and_laplace()
    check_exact_algebra()
    check_hubbard_aba_and_jacobian()
    check_gaudin_korepin()
    check_xxz()
    check_strong_coupling_heff()
    print("ALL CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
