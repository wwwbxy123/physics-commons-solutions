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

            # For x >= xmax = 6, sinh(x) >= sinh(6) > 1, so cosh(x) - 1 >= cosh(6) - 1 + (x - 6),
            # hence 1/sinh(beta*(cosh(x) +- s)) <= 4 * exp(-beta*(cosh(xmax) - 1 + (x - xmax))).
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
    print("[4] Exact rational checks: YBE, (6.4) matching, ABA, and twisted trace [consistency]")

    def qadd(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        return (a[0] + b[0], a[1] + b[1])

    def qsub(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        return (a[0] - b[0], a[1] - b[1])

    def qmul(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def qdiv(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        den = b[0] * b[0] + b[1] * b[1]
        require(den != 0, "Q(i) division by zero")
        return ((a[0] * b[0] + a[1] * b[1]) / den, (a[1] * b[0] - a[0] * b[1]) / den)

    z0 = (Fraction(0), Fraction(0))
    qi = (Fraction(0), Fraction(1))
    # Check full (6.4) continuity and two-body matching over Q(i) using rational unit-circle e^{ip}, e^{iq}
    unit_pts = [
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(5, 13), Fraction(-12, 13)),
        (Fraction(-8, 17), Fraction(15, 17)),
    ]
    for eip in unit_pts:
        for eiq in unit_pts:
            emip = (eip[0], -eip[1])
            emiq = (eiq[0], -eiq[1])
            for u_val in [Fraction(1, 2), Fraction(4, 1)]:
                d = Fraction(2) * (eip[1] - eiq[1]) / u_val
                d_c = (d, Fraction(0))
                denom = (d, Fraction(-1))
                # Arbitrary [Q, pi'] and [Q', pi'] in Q(i)
                q_pp = (Fraction(2, 3), Fraction(-5, 7))
                qp_pp = (Fraction(-3, 4), Fraction(11, 5))
                q_p = qadd(qmul(qdiv(qi, denom), q_pp), qmul(qdiv(d_c, denom), qp_pp))
                qp_p = qadd(qmul(qdiv(qi, denom), qp_pp), qmul(qdiv(d_c, denom), q_pp))
                amp = qadd(q_p, q_pp)
                require(amp == qadd(qp_p, qp_pp), "(6.4) continuity failed")
                t1 = qmul(qsub(q_p, qp_pp), qadd(eip, emiq))
                t2 = qmul(qsub(q_pp, qp_p), qadd(eiq, emip))
                t3 = qmul((u_val, Fraction(0)), amp)
                require(qadd(qadd(t1, t2), t3) == z0, "(6.4) two-body matching failed")
                # Negative check: flipping d -> -d fails whenever d != 0
                if d != 0:
                    dn = (-d, Fraction(-1))
                    q_pb = qadd(qmul(qdiv(qi, dn), q_pp), qmul(qdiv((-d, Fraction(0)), dn), qp_pp))
                    qp_pb = qadd(qmul(qdiv(qi, dn), qp_pp), qmul(qdiv((-d, Fraction(0)), dn), q_pp))
                    bad = qadd(
                        qadd(
                            qmul(qsub(q_pb, qp_pp), qadd(eip, emiq)),
                            qmul(qsub(q_pp, qp_pb), qadd(eiq, emip)),
                        ),
                        qmul((u_val, Fraction(0)), qadd(q_pb, q_pp)),
                    )
                    require(bad != z0, "(6.4) negative check should fail")

    # Check Lemma 6.1(1) ABA rational identity: f(v1,v)g(v,va) + g(v,v1)g(v1,va) = g(v,va)f(v1,va)
    for v, v1, va in [
        (Fraction(1, 3), Fraction(5, 7), Fraction(-2, 5)),
        (Fraction(-3, 2), Fraction(1, 4), Fraction(7, 3)),
    ]:
        def ff(x: Fraction, y: Fraction) -> tuple[Fraction, Fraction]:
            return qdiv((x - y, Fraction(1)), (x - y, Fraction(0)))

        def gg(x: Fraction, y: Fraction) -> tuple[Fraction, Fraction]:
            return qdiv(qi, (x - y, Fraction(0)))

        require(
            qadd(qmul(ff(v1, v), gg(v, va)), qmul(gg(v, v1), gg(v1, va)))
            == qmul(gg(v, va), ff(v1, va)),
            "ABA rational identity",
        )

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

    # Check exact twisted XXX trace identity (Lemma 8.2(2)) and V_M conjugation for N = 3, 4, 5, 6:
    # t(i/2) = i^N * T0, t'(i/2) = i^{N-1} * sum_r T_skip(r), so i t(i/2)^{-1} t'(i/2) = T0^{-1} sum_r T_skip(r).
    for n in [3, 4, 5, 6]:
        kappa = 1 if (n % 2 == 0) else -1
        dim = 1 << n

        def apply_tr_p(state: int, skip: int) -> tuple[int, int]:
            # Sum_{a in {0,1}} (kappa if a==1 else 1) <a|_0 P_{0,N}...P_{0,1} |a>_0 |state>
            out_s = -1
            out_c = 0
            for a_init in (0, 1):
                a = a_init
                s = state
                for r in range(n):
                    if r == skip:
                        continue
                    br = (s >> r) & 1
                    if br != a:
                        s ^= 1 << r
                        a = br
                if a == a_init:
                    require(out_s == -1, "unexpected double trace branch")
                    out_s = s
                    out_c = kappa if a_init == 1 else 1
            require(out_s != -1, "missing trace branch")
            return out_s, out_c

        # T0 is a signed permutation matrix; record its inverse.
        inv_t0: dict[int, tuple[int, int]] = {}
        for s in range(dim):
            ts, tc = apply_tr_p(s, -1)
            inv_t0[ts] = (s, tc)
        require(len(inv_t0) == dim, f"T0 not invertible N={n}")
        vm = [
            -1 if (sum(r + 1 for r in range(n) if (s >> r) & 1) & 1) else 1
            for s in range(dim)
        ]
        for s in range(dim):
            col: dict[int, int] = {s: -n}
            for skip in range(n):
                ts, tc = apply_tr_p(s, skip)
                us, uc = inv_t0[ts]
                col[us] = col.get(us, 0) + tc * uc
            col = {k: v for k, v in col.items() if v != 0}
            exp_col: dict[int, int] = {}
            exp_xxz: dict[int, int] = {}
            for r in range(n):
                rn = (r + 1) % n
                if ((s >> r) & 1) != ((s >> rn) & 1):
                    tw = kappa if r == n - 1 else 1
                    ns = s ^ (1 << r) ^ (1 << rn)
                    exp_col[s] = exp_col.get(s, 0) - 1
                    exp_col[ns] = exp_col.get(ns, 0) + tw
                    exp_xxz[s] = exp_xxz.get(s, 0) - 1
                    exp_xxz[ns] = exp_xxz.get(ns, 0) - 1
            require(col == exp_col, f"twisted trace mismatch N={n} s={s}")
            vm_col = {k: vm[k] * v * vm[s] for k, v in col.items()}
            require(vm_col == exp_xxz, f"Marshall conjugation mismatch N={n} s={s}")
    print("  Exact YBE, full Q(i) (6.4) matching, ABA identity, and twisted trace (N=3..6) passed.")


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
        ja = qarb(2 * (a + 1) - (m + 1), 2)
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
    lam = [
        snap_dyadic(
            (4 / pi) * (pi * qarb(2 * (a + 1) - (m + 1), 2) / n).tan().atanh()
        )
        for a in range(m)
    ]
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


def check_m3_finite_ring() -> None:
    print("[9] Milestone 3: bootstrap constants, twisted ABA/GK/XXZ, H_eff, and gap [consistency]")
    pi = arb.pi()
    e_val = arb(1).exp()
    # (a) Bootstrap constants of Lemma 8.3 and Prop. 8.4
    require_gt(pi, arb(3), "pi > 3")
    require_lt(pi, arb(4), "pi < 4")
    require_gt(e_val, qarb(5, 2), "e > 5/2")
    require_lt(e_val, arb(3), "e < 3")
    require(Fraction(1) + Fraction(7, 10) + Fraction(49, 200) + Fraction(343, 6000) > 2, "e^0.7 > 2")
    require_lt(arb(2).log(), qarb(7, 10), "ln 2 < 7/10")
    require_lt((arb(2).log() / pi) * qarb(11, 20), qarb(13, 100), "L_H bound")
    require(Fraction(5, 2) ** 6 == Fraction(15625, 64) and Fraction(15625, 64) > 200, "(5/2)^6 > 200")
    require_lt((-2 * pi).exp(), qarb(1, 200), "eps_0 < 1/200")
    require(Fraction(3) / (2 * Fraction(201, 200)) * Fraction(9, 40) == Fraction(45, 134), "45/134")
    require(Fraction(45, 134) > Fraction(1, 3), "45/134 > 1/3")
    require(Fraction(1, 3) - Fraction(13, 100) == Fraction(61, 300) and Fraction(61, 300) > Fraction(1, 5), "Z_s' > 1/5")
    require(Fraction(1, 2) + Fraction(1, 200) * Fraction(41, 40) < Fraction(21, 40), "phi(0) < 21/40")
    require(Fraction(1, 2) + Fraction(1, 200) < Fraction(21, 40), "phi(d*) < 21/40")
    require(Fraction(150, 13) > 11 and 1 - 11 * Fraction(9, 40) < 0, "u'(x) < 0")
    require_lt(qarb(113, 20) + 2 * (pi / 2).exp(), arb(24), "unit-interval bound < 24")
    # Also verify 2*G_1(0) = ln(2)/pi via acb.integral
    tol_int = arb(2) ** (-80)
    wmax = 40
    g1_0 = (2 / pi) * add_err(
        acb.integral(lambda z, _: 1 / (1 + (2 * z).exp()), 0, wmax, rel_tol=tol_int).real,
        (-arb(2 * wmax)).exp() / 2,
    )
    require_overlaps(g1_0, arb(2).log() / pi, arb(10) ** (-20), "2 G_1(0) = ln 2 / pi")
    print("  Lemma 8.3 and Prop. 8.4 constants + 2*G_1(0)=ln(2)/pi verified.")

    # (b) Exact complement bijection for Lemma 8.1(2) on (5, 3, 3) <-> (5, 2, 2) and (4, 2, 3) <-> (4, 2, 1)
    for na, m, mp in [(5, 3, 3), (4, 2, 3)]:
        b1, d1, nb1 = build_hubbard_adj(na, m, mp)
        b2, d2, nb2 = build_hubbard_adj(na, na - m, na - mp)
        m2 = {b: i for i, b in enumerate(b2)}
        full = set(range(na))
        for i, (d, u) in enumerate(b1):
            dc = tuple(sorted(full - set(d)))
            uc = tuple(sorted(full - set(u)))
            j = m2[(dc, uc)]
            require(d1[i] == d2[j] + (m + mp - na), "PH diag mismatch")
            img_nb = sorted(
                m2[(tuple(sorted(full - set(b1[t][0]))), tuple(sorted(full - set(b1[t][1]))))]
                for t in nb1[i]
            )
            require(img_nb == sorted(nb2[j]), "PH adj mismatch")
    print("  Lemma 8.1(2) exact complement bijection verified on (5,3,3) and (4,2,3).")

    # (c) Twisted H^PF ABA + Collatz-Wielandt + Peierls variational upper bound (Lemma 8.1(1), 8.2(3))
    for na, m, mp, u_int in [
        (4, 2, 2, 4),
        (4, 1, 2, 1),
        (4, 1, 2, 4),
        (5, 2, 2, 4),
        (5, 2, 3, 4),
        (6, 2, 3, 2),
        (6, 2, 3, 4),
    ]:
        u_val = arb(u_int)
        w = arb(4) / u_val
        k, lam = solve_lw_arb(na, m, mp, w)
        e_ba = -2 * sum((kj.cos() for kj in k), arb(0))
        basis, diag, nbrs = build_hubbard_adj(na, m, mp)
        psi = eval_hubbard_psi(na, m, mp, k, lam, w, 1, basis)
        require_gt(abs(psi[0]), arb(0), "twisted psi[0] nonzero")
        ph = psi[0] / abs(psi[0])
        vr = [(z / ph).real for z in psi]
        max_cw = arb(0)
        for i in range(len(basis)):
            require_gt(vr[i], arb(0), f"twisted psi > 0 ({na},{m},{mp})")
            require_lt(abs((psi[i] / ph).imag), arb(10) ** (-22) * vr[i], "twisted psi real")
            hvi = u_val * diag[i] * vr[i] - sum((vr[j] for j in nbrs[i]), arb(0))
            err = abs(hvi / vr[i] - e_ba)
            require_lt(err, arb(10) ** (-22), f"twisted CW ({na},{m},{mp}) U={u_int}")
            max_cw = max_cw.max(err)
        # Check Peierls Rayleigh quotient <G^dag Phi, H_Na G^dag Phi> - E_0^PF <= pi^2 / Na
        phi_d = arb(0) if (m % 2 == 1) else pi
        phi_u = arb(0) if (mp % 2 == 1) else pi
        nrm2 = sum((x * x for x in vr), arb(0))
        gpsi = [
            vr[i]
            * acb(
                0,
                -(phi_d * sum(x + 1 for x in d) + phi_u * sum(x + 1 for x in u)) / na,
            ).exp()
            for i, (d, u) in enumerate(basis)
        ]
        bmap = {b: i for i, b in enumerate(basis)}
        rq = acb(0)
        for i, (d, u) in enumerate(basis):
            ds, us = set(d), set(u)
            hgi = u_val * diag[i] * gpsi[i]
            for x in d:
                for y in ((x + 1) % na, (x - 1) % na):
                    if y not in ds:
                        wrap = (x == 0 and y == na - 1) or (x == na - 1 and y == 0)
                        sgn = (-1 if (m % 2 == 0) else 1) if wrap else 1
                        hgi -= sgn * gpsi[bmap[(tuple(sorted((ds - {x}) | {y})), u)]]
            for x in u:
                for y in ((x + 1) % na, (x - 1) % na):
                    if y not in us:
                        wrap = (x == 0 and y == na - 1) or (x == na - 1 and y == 0)
                        sgn = (-1 if (mp % 2 == 0) else 1) if wrap else 1
                        hgi -= sgn * gpsi[bmap[(d, tuple(sorted((us - {x}) | {y})))]]
            rq += gpsi[i].conjugate() * hgi
        rq_val = rq.real / nrm2
        require_lt(abs(rq.imag) / nrm2, arb(10) ** (-25), "Peierls RQ real")
        require_gt(rq_val - e_ba, -arb(10) ** (-22), "Peierls RQ >= E_0^PF")
        require_lt(rq_val - e_ba, pi * pi / na, f"Peierls RQ <= pi^2/Na ({na},{m},{mp})")
        print(
            f"  H^PF ({na},{m},{mp}) U={u_int}: E_0^PF={e_ba.str(12)}  "
            f"CW<{max_cw.upper().str(3)}  Peierls_shift={(rq_val - e_ba).str(6)}"
        )

    # (d) Twisted XXX Gaudin-Korepin norm (Lemma 8.2(2)) for kappa = (-1)^N, even/odd M
    for n, m in [(3, 1), (4, 2), (5, 2), (7, 3), (8, 4)]:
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
        require_gt(det_g, arb(0), f"twisted det G > 0 ({n},{m})")
        pref = arb(1)
        for a in range(m):
            pref *= (vs[a] * vs[a] + qarb(1, 4)) ** n
            for b in range(a + 1, m):
                d = vs[a] - vs[b]
                pref *= (d * d + 1) / (d * d)
        gk = pref * det_g
        require_lt(abs(nrm2 - gk) / gk, arb(10) ** (-24), f"twisted GK ({n},{m})")
    print("  Twisted XXX GK norm matched (< 1e-24) on (3,1), (4,2), (5,2), (7,3), (8,4).")

    # (e) XXZ Lemma 5.1 for even M and odd N: (4, 2) and (5, 2)
    for n, m in [(4, 2), (5, 2)]:
        basis = list(itertools.combinations(range(n), m))
        bmap = {b: i for i, b in enumerate(basis)}
        nadj = [sum(1 for r in b if (r + 1) % n in set(b)) for b in basis]
        nbrs = [
            [
                bmap[tuple(sorted((set(b) - {r}) | {y}))]
                for r in b
                for y in ((r + 1) % n, (r - 1) % n)
                if y not in b
            ]
            for b in basis
        ]
        for g in [arb(0), qarb(3, 10), pi / 2]:
            delta = g.cos()
            mu = [qarb(-1, 2), qarb(1, 2)]
            for _ in range(15):
                f = [arb(0)] * m
                jac = arb_mat(m, m)
                for a in range(m):
                    ja = qarb(2 * (a + 1) - (m + 1), 2)
                    if g == 0:
                        pv, dpv = 2 * mu[a].atan(), 2 / (1 + mu[a] * mu[a])
                    else:
                        pv = 2 * ((g * mu[a] / 2).tanh() / (g / 2).tan()).atan()
                        dpv = g * g.sin() / ((g * mu[a]).cosh() - g.cos())
                    f[a] = n * pv - 2 * pi * ja
                    jac[a, a] = n * dpv
                    for b in range(m):
                        dx_ab = mu[a] - mu[b]
                        if g == 0:
                            tv, dtv = 2 * (dx_ab / 2).atan(), 4 / (4 + dx_ab * dx_ab)
                        else:
                            tv = 2 * (g.cos() * (g * dx_ab / 2).tanh() / g.sin()).atan()
                            dtv = g * (2 * g).sin() / ((g * dx_ab).cosh() - (2 * g).cos())
                        f[a] -= tv
                        jac[a, a] -= dtv
                        jac[a, b] += dtv
                if all(abs(fi) < arb(10) ** (-28) for fi in f):
                    break
                step = jac.solve(arb_mat([[fi] for fi in f]))
                mu = [snap_dyadic(mu[a] - step[a, 0]) for a in range(m)]
            ps = [
                2 * x.atan() if g == 0 else 2 * ((g * x / 2).tanh() / (g / 2).tan()).atan()
                for x in mu
            ]
            e_ba = sum((-2 * p.cos() - 2 * delta for p in ps), arb(0))
            s01 = 1 + acb(0, ps[0] + ps[1]).exp() + 2 * delta * acb(0, ps[0]).exp()
            s10 = 1 + acb(0, ps[0] + ps[1]).exp() + 2 * delta * acb(0, ps[1]).exp()
            chi = [
                s01 * acb(0, ps[0] * (b[0] + 1) + ps[1] * (b[1] + 1)).exp()
                - s10 * acb(0, ps[1] * (b[0] + 1) + ps[0] * (b[1] + 1)).exp()
                for b in basis
            ]
            ph = chi[0] / abs(chi[0])
            vr = [(z / ph).real for z in chi]
            for i in range(len(basis)):
                require_gt(vr[i], arb(0), f"XXZ even-M > 0 ({n},{m})")
                hvi = -delta * (2 * m - 2 * nadj[i]) * vr[i] - sum((vr[j] for j in nbrs[i]), arb(0))
                require_lt(abs(hvi / vr[i] - e_ba), arb(10) ** (-22), f"XXZ even-M CW ({n},{m})")
    print("  XXZ even-M Collatz-Wielandt certified (< 1e-22) on (4,2) and (5,2).")

    # (f) O(1/U) H_eff (Lemma 8.2(4)) on (6, 2, 3) (odd N < Na) and (6, 3, 3) (N = Na, J_eff = 2, full spin space)
    for na, m, mp in [(6, 2, 3), (6, 3, 3)]:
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
        sbasis = list(itertools.combinations(range(n), m))
        sbmap = {s: i for i, s in enumerate(sbasis)}
        if n == na:
            jeff = arb(2)
            vecs = [[arb(1 if i == j else 0) for i in range(len(sbasis))] for j in range(len(sbasis))]
        else:
            jeff = arb(0)
            for z in range(na):
                rem = [x for x in range(na) if x != z]
                zm, zp = (z - 1) % na, (z + 1) % na
                for yp in itertools.combinations(rem, n - 2):
                    t1 = phi0[tuple(sorted(yp + (zm, z)))] if zm not in yp else arb(0)
                    t2 = phi0[tuple(sorted(yp + (z, zp)))] if zp not in yp else arb(0)
                    jeff += (t1 + t2) ** 2
            jeff /= n
            seen: set[tuple[int, ...]] = set()
            vecs = []
            for s in sbasis:
                if s in seen:
                    continue
                orb = sorted({tuple(sorted((r + sh) % n for r in s)) for sh in range(n)})
                seen.update(orb)
                vec = [arb(0)] * len(sbasis)
                inv_s = 1 / arb(len(orb)).sqrt()
                for t in orb:
                    vec[sbmap[t]] = inv_s
                vecs.append(vec)
        basis, diag, nbrs = build_hubbard_adj(na, m, mp)
        bmap = {b: i for i, b in enumerate(basis)}
        d1_idx = [i for i, dv in enumerate(diag) if dv == 1]
        tv_cols = []
        for chi_v in vecs:
            wvec = [arb(0)] * len(basis)
            for y, py in phi0.items():
                for si, s in enumerate(sbasis):
                    if chi_v[si] == 0:
                        continue
                    d = tuple(y[r] for r in s)
                    u = tuple(y[r] for r in range(n) if r not in s)
                    wvec[bmap[(d, u)]] = py * chi_v[si]
            tv_cols.append([sum((wvec[j] for j in nbrs[i]), arb(0)) for i in d1_idx])
        for a in range(len(vecs)):
            for b in range(len(vecs)):
                h_num = -sum((tv_cols[a][t] * tv_cols[b][t] for t in range(len(d1_idx))), arb(0))
                h_th = arb(0)
                for si, s in enumerate(sbasis):
                    ca = vecs[a][si]
                    if ca == 0:
                        continue
                    ss = set(s)
                    na_s = sum(1 for r in s if (r + 1) % n in ss)
                    h_th += ca * (-(2 * m - 2 * na_s)) * vecs[b][si]
                    for r in s:
                        for y in ((r + 1) % n, (r - 1) % n):
                            if y not in ss:
                                h_th -= ca * vecs[b][sbmap[tuple(sorted((ss - {r}) | {y}))]]
                require_overlaps(h_num, jeff * h_th, arb(10) ** (-25), f"Heff ({na},{m},{mp})")
        print(f"  O(1/U) H_eff ({na},{m},{mp}): dim(G_0)={len(vecs)}, J_eff={jeff.str(12)} matched (< 1e-25).")

    # (g) Finite-ring E_BA(Na) - E_BA(Na-1) vs mu_-(4) and bootstrap bounds at U = 4 (Na = 12, 24, 48, 25)
    u_val = arb(4)
    i_j1 = add_err(
        acb.integral(lambda z, _: j1_over_w(z) / (1 + (2 * z).exp()), 0, 50, rel_tol=tol_int).real,
        (-arb(100)).exp() / 4,
    )
    mu_minus = 2 - 4 * i_j1
    for na in [12, 24, 25, 48]:
        k0, l0 = solve_lw_arb(na, na // 2, (na + 1) // 2, arb(1))
        k1, l1 = solve_lw_arb(na, (na - 1) // 2, na // 2, arb(1))
        e0 = -2 * sum((kj.cos() for kj in k0), arb(0))
        e1 = -2 * sum((kj.cos() for kj in k1), arb(0))
        diff = (e0 - e1) - mu_minus
        # Check Z_s'(lam_a) >= 1/5 at all roots for both solutions
        for n_cur, kc, lc in [(na, k0, l0), (na - 1, k1, l1)]:
            _, _, _, zsp = lw_f_and_jac(na, n_cur // 2, (n_cur + 1) // 2, arb(1), kc, lc)
            for zv in zsp:
                require_gt(na * zv, qarb(1, 5), f"Z_s' >= 1/5 Na={na} N={n_cur}")
        print(f"  U=4, Na={na:2d}: E_BA(Na)-E_BA(Na-1) - mu_- = {diff.str(8)}")


def check_m5_susceptibility() -> None:
    print("[10] Milestone 5: Wiener-Hopf (Lemma 9.2), chi_0(1,U), and (9.5) [consistency]")
    pi = arb.pi()
    e_val = arb(1).exp()
    tol_int = arb(2) ** (-80)
    tol_cmp = arb(10) ** (-20)

    def log_1p_exp_m2(z: acb, analytic: int) -> acb:
        # Guard the principal-branch cut (-inf, 0] of log when acb.integral checks analyticity.
        arg = 1 + (-2 * z).exp()
        if analytic and not (arg.real > 0 or arg.imag > 0 or arg.imag < 0):
            return acb(arb.nan(), arb.nan())
        return arg.log()

    # (a) Check q(x) IBP identity and 0 <= q(x) <= 2/(pi x^2) in Lemma 9.2
    wmax = 40
    for xn, xd in [(1, 2), (2, 1), (5, 1)]:
        x = qarb(xn, xd)
        q1 = (1 / pi) * add_err(
            acb.integral(
                lambda z, an: (z * x).cos() * log_1p_exp_m2(z, an),
                0,
                wmax,
                rel_tol=tol_int,
                eval_limit=200000,
            ).real,
            (-arb(2 * wmax)).exp() / 2,
        )
        # ell''(w) = 4 e^{2w} / (1 + e^{2w})^2 = 1 / cosh(w)^2 <= 4 e^{-2w}; |1 - cos| <= 2
        q2 = (1 / (pi * x * x)) * add_err(
            acb.integral(
                lambda z, _: (1 - (z * x).cos()) / (z.cosh() ** 2),
                0,
                wmax,
                rel_tol=tol_int,
                eval_limit=200000,
            ).real,
            4 * (-arb(2 * wmax)).exp(),
        )
        require_overlaps(q1, q2, tol_cmp, f"q(x) IBP x={xn}/{xd}")
        require_gt(q2, arb(0), f"q(x) > 0 x={xn}/{xd}")
        require_lt(q2, 2 / (pi * x * x), f"q(x) <= 2/(pi x^2) x={xn}/{xd}")

    # (b) Check G_+(i pi/2) = exp(int_0^inf e^{-pi x/2} q(x) dx)
    # By Fubini: int_0^inf e^{-pi x/2} q(x) dx = int_0^inf ln(1 + e^{-2w}) / (2 * ((pi/2)^2 + w^2)) dw.
    log_gp = add_err(
        acb.integral(
            lambda z, an: log_1p_exp_m2(z, an) / (2 * ((pi / 2) ** 2 + z * z)),
            0,
            wmax,
            rel_tol=tol_int,
            eval_limit=200000,
        ).real,
        (-arb(2 * wmax)).exp() / (4 * (pi / 2) ** 2),
    )
    gp = log_gp.exp()
    require_overlaps(gp, (pi / e_val).sqrt(), tol_cmp, "G_+(i pi/2) = sqrt(pi/e)")
    require_gt(gp, 1 / arb(2).sqrt(), "G_+ >= 2^{-1/2}")
    require_lt(gp, arb(2).sqrt(), "G_+ <= 2^{1/2}")
    i0_wh = 2 * arb(2).sqrt() * gp / pi
    i1_wh = gp * gp / pi
    require_overlaps(i1_wh / (i0_wh * i0_wh), pi / 8, tol_cmp, "I1/I0^2 = pi/8")
    print(
        f"  q(x) IBP verified; G_+(i*pi/2)={gp.str(14)}, "
        f"I0={i0_wh.str(12)}, I1={i1_wh.str(12)}, I1/I0^2=pi/8."
    )

    # (c) Check half-filled chi_0(1, U) = I_0(2pi/U) / (4 pi I_1(2pi/U)) vs (0.10) integrals
    for u_int in [1, 2, 4, 8]:
        z_val = 2 * pi / u_int
        num = (1 / (2 * pi)) * acb.integral(
            lambda k, _: (z_val * k.sin()).cosh(), -pi, pi, rel_tol=tol_int
        ).real
        den = acb.integral(
            lambda k, _: 2 * k.sin() * (z_val * k.sin()).sinh(), -pi, pi, rel_tol=tol_int
        ).real
        chi_int = num / den
        i0_b = acb(z_val).bessel_i(0).real
        i1_b = acb(z_val).bessel_i(1).real
        require_overlaps(num, i0_b, tol_cmp, f"I_0 U={u_int}")
        require_overlaps(den, 4 * pi * i1_b, tol_cmp, f"4 pi I_1 U={u_int}")
        chi_b = i0_b / (4 * pi * i1_b)
        require_overlaps(chi_int, chi_b, tol_cmp, f"chi_0(1,{u_int})")
        print(f"  U={u_int}: chi_0(1,U)={chi_b.str(14)}  (4*chi_0={(4 * chi_b).str(12)})")

    # (d) Discrete Nystrom consistency check of (9.5) and (0.10) at U = 4 (u = 1), Q0 = 1, pi/2, 11/5
    # using 32-point Gauss-Legendre in arb (G_1(x) = Re[psi(1 + ix/4) - psi(1/2 + ix/4)] / (4 pi)).
    def g1_arb(x: arb) -> arb:
        ix = acb(0, x / 4)
        return ((1 + ix).digamma() - (acb(qarb(1, 2)) + ix).digamma()).real / (4 * pi)

    # Verify g1_arb against Fourier integral at x = 0, 1, 3
    for xv in [arb(0), arb(1), arb(3)]:
        gf = (1 / pi) * add_err(
            acb.integral(
                lambda z, _: (z * xv).cos() / (1 + (2 * z).exp()), 0, wmax, rel_tol=tol_int
            ).real,
            (-arb(2 * wmax)).exp() / 2,
        )
        require_overlaps(g1_arb(xv), gf, tol_cmp, f"G_1 digamma x={xv}")

    # Compute 32-point Gauss-Legendre nodes/weights on [-1, 1] by Newton on P_32 in arb
    ng = 32
    gl_x: list[arb] = [arb(0)] * ng
    gl_w: list[arb] = [arb(0)] * ng
    for i in range(ng // 2):
        t = snap_dyadic((pi * qarb(4 * (i + 1) - 1, 4 * ng + 2)).cos())
        for _ in range(10):
            p0, p1 = arb(1), t
            for j in range(2, ng + 1):
                p0, p1 = p1, ((2 * j - 1) * t * p1 - (j - 1) * p0) / j
            dp = ng * (t * p1 - p0) / (t * t - 1)
            if abs(p1) < arb(10) ** (-30):
                break
            t = snap_dyadic(t - p1 / dp)
        p0, p1 = arb(1), t
        for j in range(2, ng + 1):
            p0, p1 = p1, ((2 * j - 1) * t * p1 - (j - 1) * p0) / j
        dp = ng * (t * p1 - p0) / (t * t - 1)
        require_lt(abs(p1), arb(10) ** (-28), "GL node residual")
        wt = 2 / ((1 - t * t) * dp * dp)
        gl_x[i], gl_x[ng - 1 - i] = -t, t
        gl_w[i], gl_w[ng - 1 - i] = wt, wt

    u_val = arb(4)
    z_val = 2 * pi / u_val
    for label, q0 in [("1", arb(1)), ("pi/2", pi / 2), ("11/5", qarb(11, 5))]:
        ks = [q0 * t for t in gl_x]
        wks = [q0 * wt for wt in gl_w]
        sk = [k.sin() for k in ks]
        ck = [k.cos() for k in ks]
        mcc = arb_mat(ng, ng)
        madj = arb_mat(ng, ng)
        for i in range(ng):
            mcc[i, i] = arb(1)
            madj[i, i] = arb(1)
            for j in range(ng):
                gv = g1_arb(sk[i] - sk[j])
                mcc[i, j] -= ck[i] * gv * wks[j]
                madj[i, j] -= gv * ck[j] * wks[j]
        rho = mcc.solve(arb_mat([[1 / (2 * pi)] for _ in range(ng)]))
        zeta = mcc.solve(arb_mat([[2 * sk[i]] for i in range(ng)]))
        ve = madj.solve(arb_mat([[-2 * ck[i]] for i in range(ng)]))
        vn = madj.solve(arb_mat([[arb(1)] for _ in range(ng)]))
        sq0 = q0.sin()
        ve_q = -2 * q0.cos() + sum(
            (g1_arb(sq0 - sk[j]) * ck[j] * wks[j] * ve[j, 0] for j in range(ng)), arb(0)
        )
        vn_q = 1 + sum(
            (g1_arb(sq0 - sk[j]) * ck[j] * wks[j] * vn[j, 0] for j in range(ng)), arb(0)
        )
        require_gt(vn_q, arb(1), "v_n(Q0) >= 1")
        mu0 = ve_q / vn_q
        a_eps_1 = sum(
            (wks[i] * (-(ve[i, 0] - mu0 * vn[i, 0])) * ck[i] * (z_val * sk[i]).cosh() for i in range(ng)),
            arb(0),
        )
        a_eps_2 = (u_val / (2 * pi)) * sum(
            (wks[i] * zeta[i, 0] * (z_val * sk[i]).sinh() for i in range(ng)), arb(0)
        )
        a_eps_lb = (u_val / (2 * pi)) * sum(
            (wks[i] * 2 * sk[i] * (z_val * sk[i]).sinh() for i in range(ng)), arb(0)
        )
        # Note: GL-32 discretization error is O(1e-18) (not enclosed; consistency check only).
        require_lt(abs(a_eps_1 - a_eps_2), arb(10) ** (-14), f"(9.5) GL-32 Q0={label}")
        require_gt(a_eps_2, a_eps_lb, f"A_eps > lb Q0={label}")
        n0 = sum((wks[i] * rho[i, 0] for i in range(ng)), arb(0))
        a_rho = sum((wks[i] * rho[i, 0] * (z_val * sk[i]).cosh() for i in range(ng)), arb(0))
        chi0 = (u_val / (2 * pi)) * a_rho / a_eps_2
        print(
            f"  U=4, Q0={label:>4s} (GL-32): n={n0.str(10)}, "
            f"chi_0={chi0.str(10)}, |A_eps1-A_eps2|<{abs(a_eps_1 - a_eps_2).upper().str(3)}"
        )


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
    check_m3_finite_ring()
    check_m5_susceptibility()
    print("ALL CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
