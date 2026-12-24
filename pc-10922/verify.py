#!/usr/bin/env python3
"""Standalone offline verification script for PC-10922 (proof.md).

Uses only Python stdlib (sys, fractions), SymPy (exact symbolic/rational
algebra; note SymPy internals are not claimed to avoid floating-point
heuristics internally, though no user-level floats or evalf calls are used),
and python-flint (exact fmpq and rigorous arb/acb ball arithmetic).
"""

from fractions import Fraction
import sys

import flint
from flint import acb, arb, ctx, fmpq
import sympy as sp
from sympy.physics.quantum.cg import CG


CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean guard (never uses assert; rejects non-bool values)."""
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def arb_q(p, q=1):
    """Exact rational p/q converted into an arb ball at current ctx.prec."""
    return arb(fmpq(int(p), int(q)))


def arb_from_frac(fr):
    """Convert fractions.Fraction to arb ball without floats."""
    return arb(fmpq(fr.numerator, fr.denominator))


def arb_from_sym_sqrt(expr):
    """Convert an exact SymPy expression of the form +-sqrt(p/q) to arb."""
    if expr == 0:
        return arb(0)
    sq = sp.simplify(expr * expr)
    require(isinstance(sq, sp.Rational), f"Expected rational square, got {sq}")
    r = sp.Rational(sq)
    require(int(r.p) >= 0, f"Negative square {r}")
    mag = arb_q(int(r.p), int(r.q)).sqrt()
    if expr.is_positive is True:
        return mag
    if expr.is_negative is True:
        return -mag
    raise RuntimeError(f"Could not determine exact sign of {expr}")


def require_arb_zero(x, tol, msg):
    """Require arb ball x to be finite, contain 0, and satisfy |x| < tol."""
    require(x.is_finite(), f"{msg}: not finite")
    require(x.contains(0), f"{msg}: does not contain 0 ({x.str(12)})")
    require(abs(x) < tol, f"{msg}: |x| >= tol ({x.str(12)})")


def poch(x, n):
    """Exact rising factorial (x)_n."""
    res = sp.Integer(1)
    for k in range(n):
        res *= x + k
    return res


def check_lemma1_and_theorem1():
    """Verify Lemma 1, Lemma 2, and Theorem 1."""
    print("[Section 3] Lemma 1, Lemma 2, and Theorem 1")
    D, t, u, s, nu, mu = sp.symbols("D t u s nu mu")
    pi = sp.pi

    # 1. Lemma 1: both Legendre-Bochner-Hecke and Chu-Vandermonde for 2J = 0..8
    n_hel = 0
    for two_j in range(9):
        par = two_j % 2
        kmax = (two_j - par) // 2
        j_rat = sp.Rational(two_j, 2)
        for p in range(two_j + 1):
            q = two_j - p
            m = p - j_rat
            poly = sp.expand((t * u + s) ** p * (s * u - t) ** q)
            f_t = sp.expand(
                sp.Poly(poly, u).coeff_monomial(u**p).subs(s**2, 1 - t**2)
            )
            # Check binomial expansion of f_t
            f_bin = sp.Integer(0)
            for jj in range(min(p, q) + 1):
                f_bin += (
                    sp.binomial(p, jj)
                    * sp.binomial(q, jj)
                    * (-1) ** (q - jj)
                    * t ** (two_j - 2 * jj)
                    * (1 - t**2) ** jj
                )
            require(sp.expand(f_t - f_bin) == 0, f"f_t binom 2J={two_j} m={m}")

            # Legendre-Bochner-Hecke polynomial factor
            ft_poly = sp.Integer(0)
            for k in range(kmax + 1):
                ell = 2 * k + par
                c_ell = sp.Rational(2 * ell + 1, 2) * sp.integrate(
                    f_t * sp.legendre(ell, t), (t, -1, 1)
                )
                if c_ell != 0:
                    ft_poly += (
                        c_ell
                        * (-sp.I) ** ell
                        * poch(sp.Rational(3 + par, 2) - D, k)
                        * poch(D + sp.Rational(par, 2) + k, kmax - k)
                    )
            if par == 0:
                am = abs(int(m))
                pred = poch(D - 1, am) * poch(2 - D + am, kmax - am)
                pred_top = poch(D - 1, kmax)
            else:
                sgn = 1 if m > 0 else -1
                rr = int(abs(m) - sp.Rational(1, 2))
                pred = (
                    -sp.I
                    * sgn
                    * poch(D - sp.Rational(1, 2), rr)
                    * poch(sp.Rational(5, 2) - D + rr, kmax - rr)
                )
                pred_top = -sp.I * poch(D - sp.Rational(1, 2), kmax)
            require(
                sp.expand(ft_poly - pred) == 0,
                f"Lemma 1 Legendre 2J={two_j} m={m}",
            )

            # Chu-Vandermonde sum ratio vs pred / pred_top
            cv_sum = sp.Integer(0)
            for jj in range(min(p, q) + 1):
                cv_sum += (
                    poch(-p, jj)
                    * poch(-q, jj)
                    / (sp.factorial(jj) * poch(2 - D - j_rat, jj))
                )
            cv_ratio = (-1) ** q * cv_sum
            require(
                sp.cancel(cv_ratio - pred / pred_top) == 0,
                f"Lemma 1 CV 2J={two_j} m={m}",
            )

            # Shadow-product m-independence (exact polynomial)
            prod_m = sp.expand(pred * pred.subs(D, 3 - D))
            prod_top = sp.expand(pred_top * pred_top.subs(D, 3 - D))
            require(prod_m == prod_top, f"Shadow m-indep 2J={two_j} m={m}")
            n_hel += 1

        # Certified arb check of full shadow product at nu = 1/5, 3/7
        ctx.prec = 256
        tol = arb(1) / arb(10**60)
        for num, den in ((1, 5), (3, 7)):
            nv = arb_q(num, den)
            dp = arb_q(3, 2) + nv
            dm = arb_q(3, 2) - nv
            ja = arb_q(two_j, 2)
            ap = arb.pi()
            if par == 0:
                kp = (
                    ap ** arb_q(3, 2)
                    * (arb_q(3, 2) - dp).gamma()
                    / ((dp - 1).gamma() * (dp + ja - 1))
                )
                km = (
                    ap ** arb_q(3, 2)
                    * (arb_q(3, 2) - dm).gamma()
                    / ((dm - 1).gamma() * (dm + ja - 1))
                )
                lhs = kp * km
                rhs = -(ap**3) * (ap * nv).cos() / (
                    nv * (ap * nv).sin() * ((ja + arb_q(1, 2)) ** 2 - nv**2)
                )
            else:
                kp = (
                    ap ** arb_q(3, 2)
                    * (arb(2) - dp).gamma()
                    / ((dp - arb_q(1, 2)).gamma() * (dp + ja - 1))
                )
                km = (
                    ap ** arb_q(3, 2)
                    * (arb(2) - dm).gamma()
                    / ((dm - arb_q(1, 2)).gamma() * (dm + ja - 1))
                )
                lhs = -(kp * km)  # (-i)^2 = -1
                rhs = -(ap**3) * (ap * nv).sin() / (
                    nv * (ap * nv).cos() * ((ja + arb_q(1, 2)) ** 2 - nv**2)
                )
            require_arb_zero(lhs - rhs, tol, f"Shadow prod 2J={two_j} nu={num}/{den}")
    print(f"  Lemma 1: {n_hel} helicities (2J=0..8) exact + shadow products OK")

    # 2. Lemma 2: S^3 Funk-Hecke eigenvalues (l = 0..8) and Rodrigues formula
    x = sp.Symbol("x")
    for ell in range(9):
        u_ell = sp.expand(sp.chebyshevu(ell, 1 - 2 * x) / (ell + 1))
        rod = (
            sp.sqrt(pi)
            / (2 * sp.gamma(ell + sp.Rational(3, 2)))
            * sp.diff(
                x ** (ell + sp.Rational(1, 2))
                * (1 - x) ** (ell + sp.Rational(1, 2)),
                x,
                ell,
            )
        )
        require(
            sp.simplify(rod / (x ** sp.Rational(1, 2) * (1 - x) ** sp.Rational(1, 2)) - u_ell)
            == 0,
            f"Rodrigues l={ell}",
        )
        px = sp.Poly(u_ell, x)
        lhs = sp.Integer(0)
        for k in range(ell + 1):
            lhs += (
                px.coeff_monomial(x**k)
                * poch(sp.Rational(3, 2) - D, k)
                * poch(3 - D + k, ell - k)
            )
        require(sp.expand(lhs - poch(D, ell)) == 0, f"Funk-Hecke l={ell}")

    # 3. Theorem 1: eq (3.1), S^3 wrong-sign & zero-mode counts, CRT phases, eq (4.13)
    eps = sp.Symbol("eps")
    for n in range(6):
        lim = sp.limit(
            sp.cos(pi * (sp.Rational(3, 2) + n + eps)) * sp.gamma(-n - eps),
            eps,
            0,
        )
        require(lim == -pi / sp.factorial(n), f"CRT limit n={n}")

    ctx.prec = 256
    for k in range(13):
        dv = arb(3 + k) + arb_q(1, 4)
        wrong = 0
        for ell in range(k + 5):
            # Sign of Re[e^{i pi D} lambda_l(D)] = -pi / (Gamma(D-1/2) Gamma(3-D+l)) * (D)_l
            inv_g = arb(1) / (arb(3 + ell) - dv).gamma()
            if ell <= k and (k - ell) % 2 == 0:
                require(inv_g < 0, f"S^3 wrong sign k={k} l={ell}")
                wrong += (ell + 1) ** 2
            else:
                require(inv_g > 0, f"S^3 right sign k={k} l={ell}")
        require(
            wrong == (k + 1) * (k + 2) * (k + 3) // 6,
            f"N_- count k={k}",
        )
        zcnt = sum((ell + 1) ** 2 for ell in range(k + 1))
        require(
            zcnt == (k + 1) * (k + 2) * (2 * k + 3) // 6,
            f"zero-mode count k={k}",
        )

    # Integer spin J = 1..6: helicity signs and CRT phases
    for jv in range(1, 7):
        # Allowed PM/conserved D = 2 + t
        for tv in range(jv):
            dv = 2 + tv
            for m in range(-jv, jv + 1):
                am = abs(m)
                qm = int(poch(dv - 1, am) * poch(2 - dv + am, jv - am))
                if am <= tv:
                    require(qm == 0, f"PM zero J={jv} t={tv} m={m}")
                else:
                    require(qm > 0, f"PM pos J={jv} t={tv} m={m}")
            f_phase = (-1) ** tv
            re_val = arb(f_phase) * (arb_q(3, 2) - arb(dv)).gamma()
            require(re_val < 0, f"PM CRT phase J={jv} t={tv}")
        # Forbidden sample points: D = 1/2, 0, 5/2, J+3/2, J+2, 1-J (if != 0)
        for dq in (
            Fraction(1, 2),
            Fraction(0, 1),
            Fraction(5, 2),
            Fraction(2 * jv + 3, 2),
            Fraction(jv + 2, 1),
            Fraction(1 - jv, 1),
        ):
            ds = sp.Rational(dq.numerator, dq.denominator)
            q0 = poch(ds - 1, 0) * poch(2 - ds, jv)
            q1 = poch(ds - 1, 1) * poch(3 - ds, jv - 1)
            require(q0 != 0 and q1 != 0, f"nonzero Q J={jv} D={dq}")
            ratio_q = sp.Rational(q1 / q0)
            require(
                ratio_q == (ds - 1) / (2 - ds) and int(ratio_q.p) < 0,
                f"ghost ratio J={jv} D={dq}",
            )

    # Check [5, eq. (4.13)] for d = 1..8
    for dv in range(1, 9):
        dj = dv - 1
        exact = sp.simplify(sp.I * sp.exp(sp.I * pi * (dj - sp.Rational(dv - 2, 2))))
        require(exact == sp.I ** (dv + 1), f"eq 4.13 d={dv}")
        require(exact == -(sp.I ** (dv - 1)), f"eq 4.13 opp N^2 d={dv}")
        require(exact != sp.I ** (dv - 4), f"eq 4.13 typo d={dv}")

    # Complex-Delta Casimir identity and kappa_J(mu)
    sig = sp.Symbol("sig", real=True)
    mur = sp.Symbol("mur", real=True)
    dc = sig + sp.I * mur
    db = sig - sp.I * mur
    require(
        sp.expand(db * (3 - db) - dc * (3 - dc) + 2 * sp.I * mur * (3 - 2 * sig))
        == 0,
        "complex Casimir diff",
    )
    mur_p = sp.Symbol("mur_p", real=True, positive=True)
    j_sym = sp.Symbol("j_sym")
    nu_i = sp.I * mur_p
    sh_int = -pi**3 * sp.cos(pi * nu_i) / (
        nu_i * sp.sin(pi * nu_i) * ((j_sym + sp.Rational(1, 2)) ** 2 - nu_i**2)
    )
    kap_sq = pi**3 / (
        mur_p * sp.tanh(pi * mur_p) * ((j_sym + sp.Rational(1, 2)) ** 2 + mur_p**2)
    )
    require(
        sp.cancel((sh_int - kap_sq).rewrite(sp.exp)) == 0,
        "kappa_J(mu)^2 symbolic",
    )
    old_prec = ctx.prec
    ctx.prec = 200
    ap_k = arb.pi()
    tol_k = arb(1) / arb(10**45)
    for jv_k in range(5):
        for pn, qn in ((1, 3), (7, 5)):
            mv = arb_q(pn, qn)
            dc_k = acb(arb_q(3, 2), mv)
            kap_a = ap_k ** arb_q(3, 2) / (
                mv * (ap_k * mv).tanh() * ((arb(jv_k) + arb_q(1, 2)) ** 2 + mv**2)
            ).sqrt()
            for m in range(-jv_k, jv_k + 1):
                am = abs(m)
                kh = (
                    acb(ap_k ** arb_q(3, 2))
                    * (acb(arb_q(3, 2)) - dc_k).gamma()
                    / (dc_k + jv_k).gamma()
                )
                for ri in range(am):
                    kh *= dc_k - 1 + ri
                for ri in range(jv_k - am):
                    kh *= 2 - dc_k + am + ri
                require_arb_zero(abs(kh) - kap_a, tol_k, f"kappa J={jv_k} m={m} mu={pn}/{qn}")
    ctx.prec = old_prec
    print("  Lemma 2 (l=0..8) and Theorem 1 (k=0..12, J=1..6, d=1..8) OK")


def c_arb(d):
    """Harish-Chandra c(Delta) = (4/sqrt(pi)) Gamma(3/2 - Delta) / Gamma(3 - Delta)."""
    return arb(4) / arb.pi().sqrt() * (arb_q(3, 2) - d).gamma() / (arb(3) - d).gamma()


def i3_arb(d1, d2, d3):
    """Exact closed-form I_3(d1, d2, d3) in arb."""
    s = d1 + d2 + d3
    del1 = s - 2 * d1
    del2 = s - 2 * d2
    del3 = s - 2 * d3
    half = arb_q(1, 2)
    num = (
        arb(8)
        * ((s - 3) * half).gamma()
        * (arb(3) - s * half).gamma()
        * (del1 * half).gamma()
        * ((3 - del1) * half).gamma()
        * (del2 * half).gamma()
        * ((3 - del2) * half).gamma()
        * (del3 * half).gamma()
        * ((3 - del3) * half).gamma()
    )
    den = (
        arb.pi() ** 2
        * d1.gamma()
        * (3 - d1).gamma()
        * d2.gamma()
        * (3 - d2).gamma()
        * d3.gamma()
        * (3 - d3).gamma()
    )
    return num / den


def certify_i3_via_r(d_frac, lam_max_int):
    """Rigorous arb enclosure of int_0^inf sinh^3(l) R(l) dl + 6 C / ((S^2-1)(S^2-9))
    for N=3 equal scalars with Delta = d_frac in {1/2, 4/5}, compared against I_3.
    Uses acb.integral on [0, lam_max] plus an explicit analytic tail bound on [lam_max, inf).
    """
    old_prec = ctx.prec
    ctx.prec = 220
    d = arb_from_frac(d_frac)
    dc = acb(d)
    cd = c_arb(d)
    c3 = cd**3
    c3c = acb(c3)
    s = 3 * d
    sc = acb(s)
    three_half = acb(arb_q(3, 2))
    three = acb(3)

    def integrand(z, analytic):
        # 1 - exp(-2 z) avoids the branch cut [1, inf) whenever |Im(z)| < pi/2.
        in_strip = abs(z.imag) < arb_q(1, 2)
        if analytic and not in_strip:
            return acb(arb.nan())
        u = (-2 * z).exp()
        g = (1 - u).hypgeom_2f1(dc, three_half, three)
        r_val = (-sc * z).exp() * (g**3 - c3c)
        return z.sinh() ** 3 * r_val

    lam_max = arb(lam_max_int)
    # Split [0, lam_max] into a few segments for fast certified integration.
    part1 = arb(0)
    pts = [0, 2, 6, 14, lam_max_int]
    for a, b in zip(pts[:-1], pts[1:]):
        if b <= a:
            continue
        iv = acb.integral(
            integrand,
            a,
            b,
            rel_tol=arb(1) / arb(2**60),
            abs_tol=arb(1) / arb(2**60),
        )
        require(iv.real.is_finite() and iv.imag.is_finite(), "acb.integral finite")
        require(iv.imag.contains(0), "acb.integral imag contains 0")
        part1 += iv.real

    # Explicit rigorous tail bound on [lam_max, inf) from Lemma 3:
    # 0 < c(d) - g(u) = (8 d / pi) int_0^u dv int_0^1 x^{1/2} (1-x)^{3/2} (x + v(1-x))^{-d-1} dx.
    # On [1/2, 1]: x + v(1-x) >= 1/2, integrand <= 2^{d+1}, integral <= 2^d.
    # On [0, 1/2]: x + v(1-x) >= x + v/2.
    #   If d = 1/2: x^{1/2}(x+v/2)^{-3/2} <= (x+v/2)^{-1}, int <= log(1 + 1/v) <= 1 + log(1/v).
    #     int_0^u (2^{1/2} + 1 + log(1/v)) dv = u (2^{1/2} + 2 + log(1/u)).
    #     For u = e^{-2l}: 0 < c - g <= (4/pi) e^{-2l} (2^{1/2} + 2 + 2 l).
    #     0 < -R <= 3 c^2 e^{-3l/2} (c - g), sinh^3(l) <= e^{3l}/8,
    #     so sinh^3(l) |R(l)| <= K (A + 2 l) e^{-l/2}.
    #   If d in (1/2, 3/2): x^{1/2}(x+v/2)^{-d-1} <= (x+v/2)^{-d-1/2},
    #     int_0^{1/2} <= (v/2)^{1/2-d} / (d - 1/2).
    #     int_0^u (2^d + 2^{d-1/2} v^{1/2-d} / (d-1/2)) dv
    #       = 2^d u + 2^{d-1/2} u^{3/2-d} / ((d-1/2)(3/2-d))
    #       <= B u^{3/2-d} (since u <= 1 and 3/2 - d < 1).
    #     sinh^3(l) |R(l)| <= (3 c^2 / 8) (8 d / pi) B e^{-d l}.
    ap = arb.pi()
    if d_frac == Fraction(1, 2):
        k_const = arb(3) * cd**2 / (arb(2) * ap)
        a_const = arb(2).sqrt() + arb(2)
        # int_L^inf (A + 2 l) e^{-l/2} dl = 2 (A + 2 L + 4) e^{-L/2}
        tail_ub = k_const * arb(2) * (a_const + 2 * lam_max + 4) * (-lam_max / 2).exp()
    else:
        require(d > arb_q(1, 2) and d < arb_q(3, 2), "d in (1/2, 3/2)")
        b_const = arb(2) ** d + arb(2) ** (d - arb_q(1, 2)) / (
            (d - arb_q(1, 2)) * (arb_q(3, 2) - d)
        )
        k_const = arb(3) * cd**2 * d * b_const / ap
        tail_ub = k_const * (-d * lam_max).exp() / d
    require(tail_ub.is_finite() and tail_ub > 0, "tail_ub positive")
    # Since R < 0, tail lies strictly in [-tail_ub, 0].
    tail_ball = arb(0).union(-tail_ub)
    part2 = arb(6) * c3 / ((s**2 - 1) * (s**2 - 9))
    total = part1 + tail_ball + part2
    exact = i3_arb(d, d, d)
    require(total.contains(exact), f"I_3 enclosure D={d_frac}: {total} vs {exact}")
    require(total < part2 and part2 < 0, f"strict negativity D={d_frac}")
    require(abs(total - exact) < arb(1) / arb(10**4), f"tight I_3 D={d_frac}")
    ctx.prec = old_prec
    return total, exact, part2


def check_theorem2():
    """Verify Theorem 2 (symbolic IBP, norm, residue cancellation, certified arb bounds)."""
    print("[Section 4] Lemma 3 and Theorem 2")
    s_sym, lam = sp.symbols("s lam")

    # 1. Exact partial fraction for int sinh^3(lam) e^{-s lam} dlam
    pf = sp.Rational(1, 8) * (
        1 / (s_sym - 3) - 3 / (s_sym - 1) + 3 / (s_sym + 1) - 1 / (s_sym + 3)
    )
    require(
        sp.cancel(pf - 6 / ((s_sym**2 - 1) * (s_sym**2 - 9))) == 0,
        "sinh^3 partial fraction",
    )
    mu_s = s_sym * (3 - s_sym)
    require(
        sp.cancel(
            mu_s**2 * 6 / ((s_sym**2 - 1) * (s_sym**2 - 9))
            + 6 * s_sym**2 * (3 - s_sym) / ((s_sym**2 - 1) * (s_sym + 3))
        )
        == 0,
        "upper bound algebra",
    )
    # Boundary-term cancellation and (L - mu)(e^{-s lam})
    l_exp = -sp.diff(sp.exp(-s_sym * lam), lam, 2) - 3 * sp.coth(lam) * sp.diff(
        sp.exp(-s_sym * lam), lam
    )
    require(
        sp.cancel(
            (
                (l_exp - mu_s * sp.exp(-s_sym * lam))
                - 6 * s_sym * sp.exp(-s_sym * lam) / (sp.exp(2 * lam) - 1)
            ).rewrite(sp.exp)
        )
        == 0,
        "eq (4.7)",
    )
    require(
        sp.cancel(-mu_s * s_sym / 8 + mu_s**2 / (8 * (3 - s_sym))) == 0,
        "IBP boundary cancellation",
    )

    # 2. Hypergeometric ODE L phi_D = D(3-D) phi_D and ||psi||^2 = (L-mu)^2 F(0) for N=3, 4
    def phi_ser(dv):
        z = -sp.sinh(lam / 2) ** 2
        return (
            1
            + dv * (3 - dv) * sp.Rational(1, 2) * z
            + dv * (dv + 1) * (3 - dv) * (4 - dv) * sp.Rational(1, 12) * z**2
        )

    dv_sym = sp.Symbol("dv")
    ps = sp.series(phi_ser(dv_sym), lam, 0, 6).removeO()
    lps = sp.series(
        -sp.diff(ps, lam, 2) - 3 * sp.coth(lam) * sp.diff(ps, lam), lam, 0, 4
    ).removeO()
    require(
        sp.expand(lps - sp.series(dv_sym * (3 - dv_sym) * ps, lam, 0, 4).removeO())
        == 0,
        "L phi_D = D(3-D) phi_D",
    )

    for n_part in (3, 4):
        ds = sp.symbols(f"a0:{n_part}")
        prod_f = sp.Integer(1)
        for a in ds:
            prod_f *= phi_ser(a)
        f_ser = sp.series(prod_f, lam, 0, 6).removeO()
        sig = sum(ds)
        mu_n = sig * (3 - sig)
        lf = sp.series(
            -sp.diff(f_ser, lam, 2) - 3 * sp.coth(lam) * sp.diff(f_ser, lam),
            lam,
            0,
            4,
        ).removeO()
        l2f = sp.series(
            -sp.diff(lf, lam, 2) - 3 * sp.coth(lam) * sp.diff(lf, lam), lam, 0, 2
        ).removeO()
        val0 = sp.expand((l2f - 2 * mu_n * lf + mu_n**2 * f_ser).subs(lam, 0))
        s_pair = sum(
            ds[i] * ds[j] for i in range(n_part) for j in range(i + 1, n_part)
        )
        s_cas = sum(
            ds[i] * (3 - ds[i]) * ds[j] * (3 - ds[j])
            for i in range(n_part)
            for j in range(i + 1, n_part)
        )
        require(sp.expand(val0 - ((2 * s_pair) ** 2 + s_cas)) == 0, f"norm N={n_part}")

    # 3. Certified arb upper bounds across Delta_- in (0, 1)
    ctx.prec = 256
    samples = [
        Fraction(1, 100),
        Fraction(1, 10),
        Fraction(1, 5),
        Fraction(1, 4),
        Fraction(1, 3),
        Fraction(2, 5),
        Fraction(1, 2),
        Fraction(3, 5),
        Fraction(4, 5),
        Fraction(99, 100),
    ]
    ub_map = {}
    for df in samples:
        if df > Fraction(1, 3):
            n_val = 3
        else:
            # ceil(3 / df) - 1 using exact integer arithmetic
            num = 3 * df.denominator
            den = df.numerator
            n_val = (num + den - 1) // den - 1
        sig_f = n_val * df
        require(n_val >= 3, f"N>=3 {df}")
        require(Fraction(1, 1) < sig_f < Fraction(3, 1), f"1<S<3 {df}")
        require(sig_f > 2 * df, f"S>2D {df}")
        da = arb_from_frac(df)
        sa = arb_from_frac(sig_f)
        ca = c_arb(da) ** n_val
        ub = -arb(6) * ca * sa**2 * (3 - sa) / ((sa**2 - 1) * (sa + 3))
        mu_a = sa * (arb(3) - sa)
        pf_a = (
            arb(1) / (sa - 3)
            - arb(3) / (sa - 1)
            + arb(3) / (sa + 1)
            - arb(1) / (sa + 3)
        ) / arb(8)
        require(ub.is_finite() and ub < 0, f"ub < 0 for D={df}")
        require_arb_zero(ub - mu_a**2 * ca * pf_a, arb(1) / arb(10**50), f"ub pf D={df}")
        ub_map[df] = ub
        print(f"  D={df}, N={n_val}, Sigma={sig_f}: GA_norm < {ub.str(8)}")
    # Exact closed-form check at D = 1/2 (c(1/2) = 16/(3 pi), N = 3, Sigma = 3/2)
    require_arb_zero(
        ub_map[Fraction(1, 2)] + arb(8192) / (arb(15) * arb.pi() ** 3),
        arb(1) / arb(10**50),
        "ub exact D=1/2",
    )

    # 4. Certified acb.integral + analytic tail check of eq (4.5) at D=4/5 and D=1/2
    for df, lmax in ((Fraction(4, 5), 25), (Fraction(1, 2), 36)):
        tot, ex, p2 = certify_i3_via_r(df, lmax)
        sa_c = arb_from_frac(3 * df)
        mu_c = sa_c * (arb(3) - sa_c)
        require_arb_zero(
            ub_map[df] - mu_c**2 * p2,
            arb(1) / arb(10**45),
            f"ub vs mu^2*p2 D={df}",
        )
        require(mu_c**2 * ex < ub_map[df], f"mu^2*I_3 < ub D={df}")
        print(
            f"  eq (4.5) certified D={df}: I_3={ex.str(10)}, "
            f"part2={p2.str(8)}, enclosed OK"
        )

    # 5. Consistency check outside (0, 1): D = 6/5 gives I_3 > 0; D = 1 gives mu = 0
    i3_pos = i3_arb(arb_q(6, 5), arb_q(6, 5), arb_q(6, 5))
    require(i3_pos.is_finite() and i3_pos > 0, "I_3(6/5) > 0")
    require(3 * (3 - 3) == 0, "mu(3) = 0")
    print(f"  Consistency D=6/5: I_3={i3_pos.str(10)} > 0 OK")


def build_w_basis(j1, j2, j3):
    """Build exact helicity basis, (J12, L) basis, and arb CG matrix U at ctx.prec."""
    hel = []
    for m1 in range(-j1, j1 + 1):
        for m2 in range(-j2, j2 + 1):
            m3 = -m1 - m2
            if -j3 <= m3 <= j3:
                hel.append((m1, m2, m3))
    jl = []
    for j12 in range(abs(j1 - j2), j1 + j2 + 1):
        for ell in range(abs(j12 - j3), j12 + j3 + 1):
            jl.append((j12, ell))
    n = len(hel)
    require(len(jl) == n and n % 2 == 1, f"dim W mismatch {(j1, j2, j3)}")
    u_mat = [[arb(0) for _ in range(n)] for _ in range(n)]
    for r, (j12, ell) in enumerate(jl):
        for c, (m1, m2, m3) in enumerate(hel):
            m12 = m1 + m2
            if abs(m12) <= j12:
                c1 = CG(j1, m1, j2, m2, j12, m12).doit()
                c2 = CG(j12, m12, j3, m3, ell, 0).doit()
                u_mat[r][c] = arb_from_sym_sqrt(c1 * c2)
    return hel, jl, u_mat


def mat_mul(a, b):
    """Multiply two rectangular lists-of-lists of arb/acb."""
    nr = len(a)
    nk = len(b)
    nc = len(b[0])
    out = []
    for i in range(nr):
        ai = a[i]
        row = []
        for j in range(nc):
            acc = ai[0] * b[0][j]
            for k in range(1, nk):
                acc += ai[k] * b[k][j]
            row.append(acc)
        out.append(row)
    return out


def mat_t(a):
    return [[a[r][c] for r in range(len(a))] for c in range(len(a[0]))]


def k_hat_int_arb(jv, d, m):
    """Exact arb value of K_hat_J(Delta; m) for integer J."""
    am = abs(m)
    val = arb.pi() ** arb_q(3, 2) * (arb_q(3, 2) - d).gamma() / (d + jv).gamma()
    for r in range(am):
        val *= d - 1 + r
    for r in range(am, jv):
        val *= 2 - d + r
    return val


def build_parity_proj(hel, eps):
    """Orthonormal basis matrix Q (cols = I^eps basis in hel coords) and index list."""
    idx = {m: i for i, m in enumerate(hel)}
    n = len(hel)
    inv_s2 = arb(1) / arb(2).sqrt()
    cols = []
    reps = []
    if eps == 1:
        v = [arb(0)] * n
        v[idx[(0, 0, 0)]] = arb(1)
        cols.append(v)
        reps.append((0, 0, 0))
    for m in hel:
        if m > (0, 0, 0):
            nm = (-m[0], -m[1], -m[2])
            v = [arb(0)] * n
            v[idx[m]] = inv_s2
            v[idx[nm]] = inv_s2 if eps == 1 else -inv_s2
            cols.append(v)
            reps.append(m)
    if not cols:
        return [], []
    q = [[cols[c][r] for c in range(len(cols))] for r in range(n)]
    return q, reps


def compute_m_sector(j1, j2, j3, hel, jl, u_mat, d1, d2, d3, eps):
    """Compute real M^eps = S23 S1 in the I^eps basis using exact real arb arithmetic."""
    q, reps = build_parity_proj(hel, eps)
    if not reps:
        return [], [], []
    jl_idx = [
        r for r, (_, ell) in enumerate(jl) if ((-1) ** (ell + j1 + j2 + j3)) == eps
    ]
    ells = [jl[r][1] for r in jl_idx]
    k_dim = len(reps)
    require(len(jl_idx) == k_dim, "parity sector dim mismatch")
    # U_eps: rows = L-basis of W^eps, cols = I^eps basis (orthogonal k_dim x k_dim)
    u_sub = [u_mat[r] for r in jl_idx]
    u_eps = mat_mul(u_sub, q)
    u_eps_t = mat_t(u_eps)

    s = d1 + d2 + d3
    del1, del2, del3 = s - 2 * d1, s - 2 * d2, s - 2 * d3
    half = arb_q(1, 2)
    # Within W^eps, all L share the same parity p0 = L % 2.
    # For L = 2q + p0, i^{L'} (-i)^L = (-1)^{q' - q} = (-1)^{q'} (-1)^q (strictly real!).
    def f_real(a):
        return [
            arb((-1) ** (ell // 2))
            * ((3 + ell) * half - a).gamma()
            / (a + ell * half).gamma()
            for ell in ells
        ]

    def finv_real(ap):
        return [
            arb((-1) ** (ell // 2))
            * (ap + ell * half).gamma()
            / ((3 + ell) * half - ap).gamma()
            for ell in ells
        ]

    def scale_rows(d_vec, m):
        return [[d_vec[i] * m[i][j] for j in range(len(m[0]))] for i in range(len(m))]

    def scale_cols(m, d_vec):
        return [[m[i][j] * d_vec[j] for j in range(len(m[0]))] for i in range(len(m))]

    k1 = [k_hat_int_arb(j1, d1, m[0]) for m in reps]
    k23 = [k_hat_int_arb(j2, d2, m[1]) * k_hat_int_arb(j3, d3, m[2]) for m in reps]
    r_vec = [arb((-1) ** (j2 - m[1])) for m in reps]

    # S23 = U^T diag(finv(d1/2)) U diag(k23) U^T diag(f((6-S)/2)) U
    left23 = mat_mul(scale_cols(u_eps_t, finv_real(del1 * half)), u_eps)
    right23 = mat_mul(scale_cols(u_eps_t, f_real((6 - s) * half)), u_eps)
    s23 = mat_mul(scale_cols(left23, k23), right23)

    # S1 = R U^T diag(finv(d2/2)) U diag(k1) U^T diag(f((3-d3)/2)) U R
    left1 = mat_mul(scale_cols(u_eps_t, finv_real(del2 * half)), u_eps)
    right1 = mat_mul(scale_cols(u_eps_t, f_real((3 - del3) * half)), u_eps)
    s1 = scale_cols(scale_rows(r_vec, mat_mul(scale_cols(left1, k1), right1)), r_vec)

    # Also compute reversed order S1' S23' = A1 (A2 A3) independently
    left1p = mat_mul(scale_cols(u_eps_t, finv_real(del3 * half)), u_eps)
    right1p = mat_mul(scale_cols(u_eps_t, f_real((3 - del2) * half)), u_eps)
    s1p = scale_cols(scale_rows(r_vec, mat_mul(scale_cols(left1p, k1), right1p)), r_vec)
    left23p = mat_mul(scale_cols(u_eps_t, finv_real((s - 3) * half)), u_eps)
    right23p = mat_mul(scale_cols(u_eps_t, f_real((3 - del1) * half)), u_eps)
    s23p = mat_mul(scale_cols(left23p, k23), right23p)

    m_mat = mat_mul(s23, s1)
    m_rev = mat_mul(s1p, s23p)
    return m_mat, m_rev, (reps, ells)


def certified_ldlt_signature(m_mat, tol):
    """Certified Sylvester signature (n_pos, n_neg) and det of a real symmetric arb matrix
    via symmetric-pivoted LDL^T with explicit P M P^T = L D L^T enclosure check.
    """
    n = len(m_mat)
    # Symmetrize after verifying symmetry within tol
    a = [[(m_mat[i][j] + m_mat[j][i]) * arb_q(1, 2) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            require_arb_zero(m_mat[i][j] - m_mat[j][i], tol, f"sym ({i},{j})")
    perm = list(range(n))
    l_mat = [[arb(1) if i == j else arb(0) for j in range(n)] for i in range(n)]
    d_vec = [arb(0)] * n
    n_pos = 0
    n_neg = 0
    for k in range(n):
        # Choose diagonal pivot with largest certified ball magnitude
        best = -1
        best_mag = arb(-1)
        for i in range(k, n):
            piv = a[i][i]
            if piv.is_finite() and (piv > 0 or piv < 0):
                mag = abs(piv)
                if mag > best_mag:
                    best_mag = mag
                    best = i
        require(best >= 0, f"No certified nonzero 1x1 pivot at step {k}")
        if best != k:
            perm[k], perm[best] = perm[best], perm[k]
            a[k], a[best] = a[best], a[k]
            for i in range(n):
                a[i][k], a[i][best] = a[i][best], a[i][k]
            for j in range(k):
                l_mat[k][j], l_mat[best][j] = l_mat[best][j], l_mat[k][j]
        dk = a[k][k]
        require(dk.is_finite(), f"pivot {k} finite")
        if dk > 0:
            n_pos += 1
        elif dk < 0:
            n_neg += 1
        else:
            raise RuntimeError(f"Pivot {k} sign uncertified")
        d_vec[k] = dk
        for i in range(k + 1, n):
            l_mat[i][k] = a[i][k] / dk
        for i in range(k + 1, n):
            lik = l_mat[i][k]
            for j in range(k + 1, n):
                a[i][j] = a[i][j] - lik * dk * l_mat[j][k]
    # Verify P M P^T = L D L^T explicitly
    for i in range(n):
        for j in range(n):
            acc = arb(0)
            for k in range(min(i, j) + 1):
                acc += l_mat[i][k] * d_vec[k] * l_mat[j][k]
            require_arb_zero(acc - m_mat[perm[i]][perm[j]], tol, f"LDLT ({i},{j})")
    det_val = arb(1)
    for dk in d_vec:
        det_val *= dk
    return (n_pos, n_neg), det_val


def det_formula_arb(j1, j2, j3, d1, d2, d3, reps, ells):
    """Exact eq (5.1) determinant in arb."""
    s = d1 + d2 + d3
    dels = (s - 2 * d1, s - 2 * d2, s - 2 * d3)
    half = arb_q(1, 2)
    val = arb(1)
    for m in reps:
        val *= (
            k_hat_int_arb(j1, d1, m[0])
            * k_hat_int_arb(j2, d2, m[1])
            * k_hat_int_arb(j3, d3, m[2])
        )
    for ell in ells:
        val *= ((s - 3 + ell) * half).gamma() / ((6 - s + ell) * half).gamma()
        for di in dels:
            val *= ((di + ell) * half).gamma() / ((3 - di + ell) * half).gamma()
    return val


def check_theorem3():
    """Verify Theorem 3: c_G, I_3, (0,J,J) residue, M^eps symmetry/det/signatures."""
    print("[Section 5] Theorem 3 (Bochner-Hecke Gram matrix and signatures)")
    pi = sp.pi

    # 1. Exact symbolic c_G = 1 / (2 pi^5) and eps -> 0+ residue 8 / (3 eps)
    d1s, d2s, d3s = sp.symbols("d1 d2 d3")
    ss = d1s + d2s + d3s
    dl1, dl2, dl3 = ss - 2 * d1s, ss - 2 * d2s, ss - 2 * d3s
    t3 = (
        2 ** (7 - ss)
        * pi**5
        / sp.gamma(sp.Rational(3, 2))
        * sp.gamma(3 - ss / 2)
        * sp.gamma((3 - dl1) / 2)
        * sp.gamma((3 - dl2) / 2)
        * sp.gamma((3 - dl3) / 2)
        / (sp.gamma(3 - d1s) * sp.gamma(3 - d2s) * sp.gamma(3 - d3s))
    )
    m000 = (
        pi ** sp.Rational(9, 2)
        * sp.gamma(sp.Rational(3, 2) - d1s)
        * sp.gamma(sp.Rational(3, 2) - d2s)
        * sp.gamma(sp.Rational(3, 2) - d3s)
        / (sp.gamma(d1s) * sp.gamma(d2s) * sp.gamma(d3s))
        * sp.gamma((ss - 3) / 2)
        / sp.gamma(3 - ss / 2)
        * sp.gamma(dl1 / 2)
        * sp.gamma(dl2 / 2)
        * sp.gamma(dl3 / 2)
        / (
            sp.gamma((3 - dl1) / 2)
            * sp.gamma((3 - dl2) / 2)
            * sp.gamma((3 - dl3) / 2)
        )
    )
    nrm = (2 * pi**2) ** 6
    for dv in (d1s, d2s, d3s):
        nrm *= (
            4 ** (1 - dv)
            / sp.sqrt(pi)
            * sp.gamma(sp.Rational(3, 2) - dv)
            / sp.gamma(3 - dv)
        )
    i3s = (
        8
        / pi**2
        * sp.gamma((ss - 3) / 2)
        * sp.gamma(3 - ss / 2)
        * sp.gamma(dl1 / 2)
        * sp.gamma((3 - dl1) / 2)
        * sp.gamma(dl2 / 2)
        * sp.gamma((3 - dl2) / 2)
        * sp.gamma(dl3 / 2)
        * sp.gamma((3 - dl3) / 2)
        / (
            sp.gamma(d1s)
            * sp.gamma(3 - d1s)
            * sp.gamma(d2s)
            * sp.gamma(3 - d2s)
            * sp.gamma(d3s)
            * sp.gamma(3 - d3s)
        )
    )
    cg_expr = sp.simplify(i3s / (t3**2 * m000 / nrm))
    require(cg_expr == 1 / (2 * pi**5), f"c_G={cg_expr}")
    ep = sp.Symbol("ep", positive=True)
    res_i3 = sp.limit(ep * i3s.subs({d1s: 1 + ep, d2s: 1 + ep, d3s: 1 + ep}), ep, 0)
    require(res_i3 == sp.Rational(8, 3), f"I_3 residue={res_i3}")

    # Residue cancellation of q_Delta at Delta = 1/2
    dv = sp.Symbol("dv")
    c_s = 4 / sp.sqrt(pi) * sp.gamma(sp.Rational(3, 2) - dv) / sp.gamma(3 - dv)
    r1 = sp.limit((dv - sp.Rational(1, 2)) * c_s * 3 * dv / (2 * (dv - sp.Rational(1, 2))), dv, sp.Rational(1, 2))
    r2 = sp.limit((dv - sp.Rational(1, 2)) * c_s.subs(dv, 3 - dv), dv, sp.Rational(1, 2))
    require(r1 == 4 / pi and r2 == -4 / pi, f"q_Delta residues {r1}, {r2}")
    print("  c_G = 1/(2*pi^5), I_3 residue = 8/3, D=1/2 residue cancel OK")

    # 2. Exact F^{-1}(D2) K_J(D2) |e_0> = R |e_0> and <e_0|v> = 1/(2J+1) for J = 1..6
    ctx.prec = 256
    tol = arb(1) / arb(10**50)
    basis_cache = {}

    def get_basis(j1, j2, j3):
        key = (j1, j2, j3)
        if key not in basis_cache:
            basis_cache[key] = build_w_basis(j1, j2, j3)
        return basis_cache[key]

    for jv in range(1, 7):
        hel, jl, u_mat = get_basis(0, jv, jv)
        n = len(hel)
        idx0 = [i for i, (_, ell) in enumerate(jl) if ell == 0][0]
        e0 = [u_mat[idx0][c] for c in range(n)]
        v = [arb((-1) ** (jv - hel[c][1])) * e0[c] for c in range(n)]
        dot_ev = sum((e0[c] * v[c] for c in range(n)), arb(0))
        require_arb_zero(dot_ev - arb_q(1, 2 * jv + 1), tol, f"<e0|v> J={jv}")
        d2 = arb_q(5, 4)
        ke0 = [k_hat_int_arb(jv, d2, hel[c][1]) * e0[c] for c in range(n)]
        # Transform to L-basis (only even L nonzero), apply F^{-1}(d2), transform back
        u_ke0 = [sum((u_mat[r][c] * ke0[c] for c in range(n)), arb(0)) for r in range(n)]
        pi_m32 = arb.pi() ** arb_q(-3, 2)
        finv_l = []
        for r, (_, ell) in enumerate(jl):
            if ell % 2 == 1:
                require_arb_zero(u_ke0[r], tol, f"odd L J={jv}")
                finv_l.append(arb(0))
            else:
                fac = (
                    arb((-1) ** (ell // 2))
                    * pi_m32
                    * (d2 + arb(ell // 2)).gamma()
                    / (arb_q(3 + ell, 2) - d2).gamma()
                )
                finv_l.append(fac * u_ke0[r])
        out = [sum((u_mat[r][c] * finv_l[r] for r in range(n)), arb(0)) for c in range(n)]
        for c in range(n):
            require_arb_zero(out[c] - v[c], tol, f"Finv K e0 = v J={jv} c={c}")
        # Check limit constant -16 pi^3 / (2J+1)^2 at eta = 10^{-12}
        eta = arb(1) / arb(10**12)
        d3 = arb_q(3, 2) - eta
        d1 = d3 - d2
        uv = [sum((u_mat[r][c] * v[c] for c in range(n)), arb(0)) for r in range(n)]
        pi_32 = arb.pi() ** arb_q(3, 2)
        fv_l = [
            (
                arb((-1) ** (ell // 2))
                * pi_32
                * (arb_q(3 + ell, 2) - (3 - d3)).gamma()
                / (3 - d3 + arb(ell // 2)).gamma()
                * uv[r]
            )
            if ell % 2 == 0
            else arb(0)
            for r, (_, ell) in enumerate(jl)
        ]
        fv = [sum((u_mat[r][c] * fv_l[r] for r in range(n)), arb(0)) for c in range(n)]
        k23_fv = [
            k_hat_int_arb(jv, d2, hel[c][1])
            * k_hat_int_arb(jv, d3, hel[c][2])
            * fv[c]
            for c in range(n)
        ]
        uk = [sum((u_mat[r][c] * k23_fv[c] for c in range(n)), arb(0)) for r in range(n)]
        qf = arb(0)
        for r, (_, ell) in enumerate(jl):
            if ell % 2 == 0:
                fac = (
                    arb((-1) ** (ell // 2))
                    * pi_m32
                    * (d2 + arb(ell // 2)).gamma()
                    / (arb_q(3 + ell, 2) - d2).gamma()
                )
                qf += uv[r] * fac * uk[r]
        r_eig = (
            arb(2)
            * d1.gamma()
            / (arb_q(3, 2).gamma() * (arb_q(3, 2) - d1).gamma())
            * k_hat_int_arb(0, d1, 0)
            * qf
        )
        scaled = eta * r_eig / eta.gamma()
        target = -arb(16) * arb.pi() ** 3 / arb((2 * jv + 1) ** 2)
        require(r_eig < 0, f"r_eig < 0 J={jv}")
        require(abs(scaled - target) < arb(1) / arb(10**8), f"res lim J={jv}")
    print("  (0,J,J) F^{-1}(D2) K_J |e_0> = R |e_0> and -16*pi^3/(2J+1)^2 (J=1..6) OK")

    # 3. Certified symmetry, commutativity, det (5.1), and LDL^T signatures across Table 2
    F = Fraction
    cases = [
        # (0,0,0): all 5 chambers
        ((0, 0, 0), (F(6, 5), F(6, 5), F(6, 5)), (1, 0), None),
        ((0, 0, 0), (F(4, 5), F(4, 5), F(4, 5)), (0, 1), None),
        ((0, 0, 0), (F(1, 5), F(1, 5), F(1, 1)), (1, 0), None),
        ((0, 0, 0), (F(1, 4), F(1, 4), F(1, 4)), (1, 0), None),
        ((0, 0, 0), (F(1, 10), F(1, 10), F(1, 2)), (0, 1), None),
        # (0,0,1): all 3 chambers
        ((0, 0, 1), (F(1, 2), F(1, 2), F(6, 5)), (1, 0), None),
        ((0, 0, 1), (F(1, 5), F(1, 5), F(6, 5)), (0, 1), None),
        ((0, 0, 1), (F(1, 10), F(1, 10), F(7, 5)), (1, 0), None),
        # (0,0,J), J >= 2
        ((0, 0, 2), (F(1, 10), F(1, 10), F(7, 5)), (1, 0), None),
        ((0, 0, 3), (F(1, 10), F(1, 10), F(27, 20)), (1, 0), None),
        # (0,J,J), J = 1..5 (R0, R1, R2, R3)
        ((0, 1, 1), (F(4, 5), F(6, 5), F(13, 10)), (2, 0), (1, 0)),
        ((0, 1, 1), (F(1, 2), F(11, 10), F(11, 10)), (1, 1), (1, 0)),
        ((0, 1, 1), (F(1, 10), F(7, 5), F(11, 10)), (2, 0), (1, 0)),
        ((0, 1, 1), (F(1, 10), F(11, 10), F(7, 5)), (2, 0), (1, 0)),
        ((0, 2, 2), (F(1, 2), F(11, 10), F(11, 10)), (2, 1), (2, 0)),
        ((0, 2, 2), (F(1, 10), F(11, 10), F(7, 5)), (3, 0), (2, 0)),
        ((0, 3, 3), (F(1, 2), F(11, 10), F(11, 10)), (3, 1), (3, 0)),
        ((0, 3, 3), (F(1, 10), F(11, 10), F(7, 5)), (4, 0), (3, 0)),
        ((0, 4, 4), (F(1, 2), F(11, 10), F(11, 10)), (4, 1), (4, 0)),
        ((0, 4, 4), (F(1, 10), F(11, 10), F(7, 5)), (5, 0), (4, 0)),
        ((0, 5, 5), (F(1, 2), F(11, 10), F(11, 10)), (5, 1), (5, 0)),
        ((0, 5, 5), (F(1, 10), F(11, 10), F(7, 5)), (6, 0), (5, 0)),
        # (0, J2, J3), J2 < J3
        ((0, 1, 2), (F(1, 10), F(11, 10), F(6, 5)), (2, 0), (1, 0)),
        ((0, 1, 2), (F(1, 10), F(11, 10), F(7, 5)), (2, 0), (1, 0)),
        # (J1, J2, J3), J1 >= 1
        ((1, 1, 1), (F(11, 10), F(6, 5), F(13, 10)), (4, 0), (3, 0)),
        ((1, 1, 2), (F(11, 10), F(6, 5), F(13, 10)), (5, 0), (4, 0)),
        ((1, 2, 2), (F(11, 10), F(6, 5), F(13, 10)), (7, 0), (6, 0)),
        ((2, 2, 2), (F(11, 10), F(6, 5), F(13, 10)), (10, 0), (9, 0)),
    ]
    mat_tol = arb(1) / arb(10**40)
    rel_tol = arb(1) / arb(10**40)
    for (j1, j2, j3), (f1, f2, f3), exp_p, exp_m in cases:
        hel, jl, u_mat = get_basis(j1, j2, j3)
        d1, d2, d3 = arb_from_frac(f1), arb_from_frac(f2), arb_from_frac(f3)
        for eps, exp_sig in ((1, exp_p), (-1, exp_m)):
            m_mat, m_rev, info = compute_m_sector(
                j1, j2, j3, hel, jl, u_mat, d1, d2, d3, eps
            )
            if exp_sig is None:
                require(len(m_mat) == 0, f"expected empty {(j1,j2,j3)} eps={eps}")
                continue
            reps, ells = info
            kd = len(m_mat)
            for i in range(kd):
                for j in range(kd):
                    require_arb_zero(
                        m_mat[i][j] - m_rev[i][j],
                        mat_tol,
                        f"comm {(j1,j2,j3)} eps={eps} ({i},{j})",
                    )
            sig, det_ldlt = certified_ldlt_signature(m_mat, mat_tol)
            require(
                sig == exp_sig,
                f"sig {(j1,j2,j3)} {(f1,f2,f3)} eps={eps}: got {sig}, exp {exp_sig}",
            )
            det_f = det_formula_arb(j1, j2, j3, d1, d2, d3, reps, ells)
            require(det_f.is_finite() and (det_f > 0 or det_f < 0), "det_f nonzero")
            require_arb_zero(
                det_ldlt / det_f - arb(1),
                rel_tol,
                f"det {(j1,j2,j3)} eps={eps}",
            )
        if (j1, j2, j3) == (0, 0, 0):
            i3v = i3_arb(d1, d2, d3)
            if exp_p == (1, 0):
                require(i3v > 0, f"I3 > 0 {(f1,f2,f3)}")
            else:
                require(i3v < 0, f"I3 < 0 {(f1,f2,f3)}")
    print(f"  All {len(cases)} Table 2 cases: sym, comm, det (5.1), LDL^T sig OK")


def fast_res_su2(expr_num, p_den, r_sym, z_sym):
    """Exact (2/pi) int_0^pi sin^2(th) * expr_num / (1+r^2+2r cos th)^p_den dth
    where expr_num is a Laurent polynomial in z = e^{i th} and |r| < 1.
    """
    st2 = -((z_sym - 1 / z_sym) ** 2) * sp.Rational(1, 4)
    # 2 * st2 * expr_num / (z * ((1+r z)(z+r)/z)^p) = 2 * st2 * expr_num * z^{p-1} / ((1+r z)^p (z+r)^p)
    g = sp.cancel(2 * st2 * expr_num * z_sym ** (p_den - 1))
    num, den = sp.fraction(g)
    # Determine pole order at z = 0
    z_ord = 0
    if den != 1:
        pd = sp.Poly(den, z_sym)
        z_ord = pd.degree()
    res0 = sp.Integer(0)
    if z_ord > 0:
        h0 = sp.cancel(g * z_sym**z_ord) / ((1 + r_sym * z_sym) ** p_den * (z_sym + r_sym) ** p_den)
        res0 = sp.diff(h0, z_sym, z_ord - 1).subs(z_sym, 0) / sp.factorial(z_ord - 1)
    res_r = sp.Integer(0)
    if p_den > 0:
        hr = g / (1 + r_sym * z_sym) ** p_den
        res_r = sp.diff(hr, z_sym, p_den - 1).subs(z_sym, -r_sym) / sp.factorial(p_den - 1)
    return sp.cancel(res0 + res_r)


def check_theorem4():
    """Verify Lemma 5 and Theorem 4."""
    print("[Section 6] Lemma 5 and Theorem 4")
    # 1. Harmonicity of L(q)^{2J} and exact SU(2) Poisson integral for 2J = 1..6
    z1, zb1, z2, zb2, a, b, c, d = sp.symbols("z1 zb1 z2 zb2 a b c d")
    lin = c * a * z1 - c * b * zb2 + d * a * z2 + d * b * zb1
    r, z, s, t = sp.symbols("r z s t")
    for two_j in range(1, 7):
        poly = lin**two_j
        lap = sp.expand(sp.diff(poly, z1, zb1) + sp.diff(poly, z2, zb2))
        require(lap == 0, f"harmonic 2J={two_j}")
        tr_s = sum((1 + r * z) ** k * (1 + r / z) ** (two_j - k) for k in range(two_j + 1))
        avg = fast_res_su2(tr_s, 2, r, z) / (two_j + 1)
        require(
            sp.cancel(avg - (1 - r**2) ** (two_j - 1)) == 0,
            f"SU(2) Poisson 2J={two_j}",
        )
        if two_j >= 2:
            jr = sp.Rational(two_j, 2)
            ga = 8 * sp.integrate(s * (1 - s) ** (two_j - 2), (s, 0, 1))
            require(ga == 4 / (jr * (2 * jr - 1)), f"singlet GA 2J={two_j}")
            deg = (2 * jr + 1) / ga
            require(deg == jr * (4 * jr**2 - 1) / 4, f"formal deg 2J={two_j}")
            # Matches 2*pi^2 * d^{J,0;J} of Takahashi (1963), Chap. II, Sec. 5, eq. (20)
            require(
                deg == (2 * jr + 1) * (2 * jr - 1) * (2 * jr) / 8,
                f"Takahashi deg 2J={two_j}",
            )
            if two_j == 4:
                require(
                    ga == sp.Rational(2, 3) and deg == sp.Rational(15, 2),
                    "graviton literal GA=2/3, d=15/2",
                )
    print("  Sp(1,1) harmonicity + Poisson integral (2J=1..6), d(U_{2,1})=15/2, GA=2/3 OK")

    # 1b. Sp(1,1) Cayley chart, chirality FT (Lemma 5(3)), Ad(a(+-lam)), and Dixmier 2F1(1)
    cx1, cx2, cx3, cy1, cy2, cy3, clam, cth = sp.symbols(
        "cx1 cx2 cx3 cy1 cy2 cy3 clam cth", real=True
    )
    pauli = (
        sp.Matrix([[0, 1], [1, 0]]),
        sp.Matrix([[0, -sp.I], [sp.I, 0]]),
        sp.Matrix([[1, 0], [0, -1]]),
    )
    i2, z2 = sp.eye(2), sp.zeros(2)

    def x_quat(u1, u2, u3):
        return -sp.I * (u1 * pauli[0] + u2 * pauli[1] + u3 * pauli[2])

    def nbar_mat(xm):
        return sp.BlockMatrix(
            [[i2 + xm * sp.Rational(1, 2), -xm * sp.Rational(1, 2)],
             [xm * sp.Rational(1, 2), i2 - xm * sp.Rational(1, 2)]]
        ).as_explicit()

    j_sp = sp.BlockMatrix([[i2, z2], [z2, -i2]]).as_explicit()
    xm = x_quat(cx1, cx2, cx3)
    ym = x_quat(cy1, cy2, cy3)
    nbx = nbar_mat(xm)
    a_sp = sp.BlockMatrix(
        [[sp.cosh(clam / 2) * i2, sp.sinh(clam / 2) * i2],
         [sp.sinh(clam / 2) * i2, sp.cosh(clam / 2) * i2]]
    ).as_explicit()
    a_spm = a_sp.subs(clam, -clam)
    require(sp.expand(nbx.H * j_sp * nbx - j_sp) == sp.zeros(4), "nbar in Sp(1,1)")
    require(sp.expand(nbx * nbar_mat(ym) - nbar_mat(xm + ym)) == sp.zeros(4), "nbar add")
    require(
        (a_sp * nbx * a_spm - nbar_mat(sp.exp(clam) * xm)).applyfunc(
            lambda e: sp.cancel(e.rewrite(sp.exp))
        )
        == sp.zeros(4),
        "a nbar a^-1",
    )
    require(sp.expand(nbx[2:, :2] * (-i2) + nbx[2:, 2:] - (i2 - xm)) == z2, "j(nbar,-1)")
    require(sp.expand(nbx[:2, :2] * (-i2) + nbx[:2, 2:] + (i2 + xm)) == z2, "nbar.(-1)")
    require(sp.expand(nbx[2:, :2] * i2 + nbx[2:, 2:] - i2) == z2, "j(nbar,1)")
    require(sp.expand(nbx[:2, :2] * i2 + nbx[:2, 2:] - i2) == z2, "nbar.(1)")
    q_rot = sp.cos(cth / 2) * i2 - sp.I * sp.sin(cth / 2) * pauli[2]
    x_rot = x_quat(
        cx1 * sp.cos(cth) - cx2 * sp.sin(cth),
        cx1 * sp.sin(cth) + cx2 * sp.cos(cth),
        cx3,
    )
    require(
        (q_rot * xm * q_rot.H - x_rot).applyfunc(
            lambda e: sp.cancel(e.rewrite(sp.exp))
        )
        == z2,
        "M rotation orientation",
    )
    # Weyl element w_0 = diag(-1, 1): u(-x/|x|^2) = -u(x) and (x.sigma)(|x|^2 + i x.sigma) = i |x|^2 (1 - i x.sigma)
    cr2 = cx1**2 + cx2**2 + cx3**2
    xs = cx1 * pauli[0] + cx2 * pauli[1] + cx3 * pauli[2]
    require(sp.expand(xs * (cr2 * i2 + sp.I * xs) - sp.I * cr2 * (i2 - sp.I * xs)) == z2, "w0 spin")
    require(sp.expand((cr2 * i2 - xm) * (i2 - xm) + (i2 + xm) * (cr2 * i2 + xm)) == z2, "w0 u")
    # Exact 1D/3D Fourier integrals: J_m(k) = int e^{-i k x3} (1 + x3^2)^{-(m+1)} dx3
    a_par, k_sym = sp.symbols("a_par k_sym", positive=True)
    j1d = []
    cur = a_par ** sp.Rational(-1, 2) * sp.exp(-k_sym * sp.sqrt(a_par))
    for nn in range(9):
        if nn > 0:
            cur = -sp.diff(cur, a_par)
        j1d.append(sp.expand(sp.pi / sp.factorial(nn) * cur.subs(a_par, 1)))
    for two_j in range(1, 9):
        jr = sp.Rational(two_j, 2)
        t_list = (
            [sp.Integer(tv) for tv in range(two_j // 2)]
            if two_j % 2 == 0
            else [sp.Rational(2 * qv - 1, 2) for qv in range((two_j + 1) // 2)]
        )
        for tv in t_list:
            nn = int(jr + tv)
            i_n = sp.expand(sp.pi / (nn + 1) * j1d[nn])
            fp, fm = i_n, i_n
            for _ in range(two_j):
                fp = sp.expand(fp + sp.diff(fp, k_sym))
                fm = sp.expand(fm - sp.diff(fm, k_sym))
            require(fp == 0, f"Cayley m=+J zero J={jr} t={tv}")
            fm_poly = sp.Poly(sp.expand(fm * sp.exp(k_sym)), k_sym)
            lead_exp = sp.Integer(2) ** int(jr - tv) * sp.pi**2 / sp.factorial(nn + 1)
            require(
                fm_poly.degree() == nn and sp.expand(fm_poly.LC() - lead_exp) == 0,
                f"Cayley m=-J lead J={jr} t={tv}",
            )
            if two_j == 4 and tv == 1:
                require(
                    sp.expand(fm_poly.as_expr() - sp.pi**2 * k_sym**3 / 12) == 0,
                    "Cayley graviton pi^2 k^3 / 12",
                )
            # For integer J = 1..3, also verify every helicity m in {-J, ..., J}
            if two_j % 2 == 0 and two_j <= 6:
                jv_i = two_j // 2
                n_big = nn + 2
                for mv_i in range(-jv_i, jv_i + 1):
                    pv, qv = jv_i + mv_i, jv_i - mv_i
                    acc = sp.Integer(0)
                    for jj in range(min(pv, qv) + 1):
                        coef = (
                            sp.binomial(pv, jj)
                            * sp.binomial(qv, jj)
                            * (-1) ** jj
                            * sp.pi
                            * sp.factorial(jj)
                            * sp.factorial(n_big - jj - 2)
                            / sp.factorial(n_big - 1)
                        )
                        term = j1d[n_big - jj - 2]
                        for _ in range(pv - jj):
                            term = sp.expand(term + sp.diff(term, k_sym))
                        for _ in range(qv - jj):
                            term = sp.expand(term - sp.diff(term, k_sym))
                        acc = sp.expand(acc + coef * term)
                    if mv_i > -(int(tv) + 1):
                        require(acc == 0, f"Cayley zero J={jv_i} t={tv} m={mv_i}")
                    else:
                        require(acc != 0, f"Cayley nonzero J={jv_i} t={tv} m={mv_i}")
        # Dixmier (1961) Sec. 9 Jacobi polynomial at x = 1 (nonzero for all q > 0)
        q_start = 1 if two_j % 2 == 1 else 2
        for two_q in range(q_start, two_j + 1, 2):
            mq = (two_j - two_q) // 2
            qr = sp.Rational(two_q, 2)
            f1 = sum(
                poch(-mq, ri) * poch(jr + qr + 1, ri) / (poch(2, ri) * sp.factorial(ri))
                for ri in range(mq + 1)
            )
            f1_exp = (-1) ** mq * poch(2 * qr, mq) / sp.factorial(mq + 1)
            require(f1 == f1_exp and f1 != 0, f"Dixmier 2F1(1) J={jr} q={qr}")
    # so(1,4) Ad(a(+-lam)) identity for Table 1 Delta_eff propagation
    def e5(ii, jj):
        mm5 = sp.zeros(5)
        mm5[ii, jj] = 1
        return mm5

    x4 = e5(0, 4) + e5(4, 0)
    a5p, a5m = sp.exp(clam * x4), sp.exp(-clam * x4)
    for ii in (1, 2, 3):
        xi = e5(0, ii) + e5(ii, 0)
        yi = e5(ii, 4) - e5(4, ii)
        require(xi * x4 - x4 * xi == yi and yi * x4 - x4 * yi == xi, f"so(1,4) i={ii}")
        require(
            (a5m * yi * a5p - (sp.cosh(clam) * yi + sp.sinh(clam) * xi)).applyfunc(
                lambda e: sp.cancel(e.rewrite(sp.exp))
            )
            == sp.zeros(5),
            f"Ad(a(-lam)) i={ii}",
        )
        require(
            (a5p * yi * a5m - (sp.cosh(clam) * yi - sp.sinh(clam) * xi)).applyfunc(
                lambda e: sp.cancel(e.rewrite(sp.exp))
            )
            == sp.zeros(5),
            f"Ad(a(+lam)) i={ii}",
        )
    print("  Cayley chirality FT (2J=1..8; all m for J=1..3), Ad(a(+-lam)), 2F1(1) OK")

    # 2. 3D moment vanishing T_{a,ij}=0 and S_{ab,ij}=0 (plus 4D Weyl nullity=10 check)
    t_map = {}
    t_vars = []
    for a_i in range(3):
        for i1 in range(3):
            for i2 in range(i1, 3):
                sym = sp.Symbol(f"T_{a_i}_{i1}_{i2}")
                t_vars.append(sym)
                t_map[(a_i, i1, i2)] = sym
                t_map[(a_i, i2, i1)] = sym
    t_eqs = [
        t_map[(a_i, i1, i2)] + t_map[(i1, a_i, i2)]
        for a_i in range(3)
        for i1 in range(3)
        for i2 in range(3)
    ]
    mat_t0, _ = sp.linear_eq_to_matrix(t_eqs, t_vars)
    require(len(t_vars) == 18 and mat_t0.rank() == 18, "T_{a,ij} 3D nullity=0")
    for dim, exp_null in ((3, 0), (4, 10)):
        s_map = {}
        vlist = []
        for i1 in range(dim):
            for i2 in range(i1, dim):
                for j1 in range(dim):
                    for j2 in range(j1, dim):
                        sym = sp.Symbol(f"S{dim}_{i1}{i2}_{j1}{j2}")
                        vlist.append(sym)
                        for p1, p2 in ((i1, i2), (i2, i1)):
                            for q1, q2 in ((j1, j2), (j2, j1)):
                                s_map[(p1, p2, q1, q2)] = sym
        eqs = []
        for i1 in range(dim):
            for i2 in range(dim):
                eqs.append(sum(s_map[(i1, i2, k, k)] for k in range(dim)))
                for j1 in range(dim):
                    for j2 in range(dim):
                        eqs.append(
                            s_map[(i1, i2, j1, j2)]
                            + s_map[(i2, j1, i1, j2)]
                            + s_map[(j1, i1, i2, j2)]
                        )
        mat_a, _ = sp.linear_eq_to_matrix(eqs, vlist)
        rk = mat_a.rank()
        nullity = len(vlist) - rk
        require(nullity == exp_null, f"S_{{ab,ij}} dim={dim} nullity={nullity}")
        if dim == 3:
            require(len(vlist) == 36 and rk == 36, "S_{ab,ij} 3D rank 36/36")
        else:
            require(len(vlist) == 100 and rk == 90, "S_{ab,ij} 4D rank 90/100")
    print("  Moment tensors: T_{a,ij} 3D nullity=0 (18/18), S_{ab,ij} 3D nullity=0 (36/36), 4D nullity=10 OK")

    # 3. Exact Sigma = 3 boundary examples (C_{1,0}^2 x V_{1,0} and V_{1,0}^3)
    ct = (z + 1 / z) * sp.Rational(1, 2)
    st = (z - 1 / z) / (2 * sp.I)
    den_z = (1 + r * z) * (z + r) / z
    ctp_n = (1 + r**2) * ct + 2 * r
    stp_n = (1 - r**2) * st
    # C_{1,0}: u_{0,0}, u_{1,0}, u_{1,1}
    u00 = (1 - r**2) * fast_res_su2(sp.Integer(1), 1, r, z)
    u10 = (1 - r**2) * fast_res_su2(ct * ctp_n, 2, r, z) / fast_res_su2(ct**2, 0, r, z)
    u11 = (1 - r**2) * fast_res_su2(st * stp_n, 2, r, z) / fast_res_su2(st**2, 0, r, z)
    require(sp.cancel(u00 - (1 - r**2)) == 0, "u00")
    require(sp.cancel(u10 - (1 - r**2) * (1 - 3 * r**2)) == 0, "u10")
    require(sp.cancel(u11 - (1 - r**2) ** 2) == 0, "u11")
    # V_{1,0}: v_{1,0}, v_{1,1}, v_{2,0}, v_{2,1}, v_{2,2}
    v10 = fast_res_su2(ct * ctp_n, 1, r, z) / fast_res_su2(ct**2, 0, r, z)
    v11 = fast_res_su2(st * stp_n, 1, r, z) / fast_res_su2(st**2, 0, r, z)
    v20 = fast_res_su2((4 * ct**2 - 1) * (4 * ctp_n**2 - den_z**2), 2, r, z) / fast_res_su2((4 * ct**2 - 1) ** 2, 0, r, z)
    v21 = fast_res_su2(st * ct * stp_n * ctp_n, 2, r, z) / fast_res_su2((st * ct) ** 2, 0, r, z)
    v22 = fast_res_su2(st**2 * stp_n**2, 2, r, z) / fast_res_su2(st**4, 0, r, z)
    tt = 1 - r**2
    require(sp.cancel(v10 - tt**2) == 0, "v10")
    require(sp.cancel(v11 - tt * (2 + tt) / 3) == 0, "v11")
    require(sp.cancel(v20 - tt**2 * (5 * tt - 4)) == 0, "v20")
    require(sp.cancel(v21 - tt * (5 * tt**2 - tt - 2) / 2) == 0, "v21")
    require(sp.cancel(v22 - tt**2 * (1 + tt) / 2) == 0, "v22")
    q_001 = sp.cancel(u00 * (u10 * v10 + 3 * u11 * v11) / 4)
    require(sp.cancel(q_001 - tt**5) == 0, "C1^2 x V1 = t^5")
    require(sp.integrate(8 * (1 - t) * t, (t, 0, 1)) == sp.Rational(4, 3), "GA 4/3")
    s_v3 = sp.cancel(
        (5 * v11**2 * v22 + 3 * v11 * v10 * v21 + (9 * v10**2 + 3 * v11**2) * v20 / 12) / 9
    )
    require(
        sp.cancel(s_v3 + tt**4 * (20 * r**6 - 70 * r**4 + 81 * r**2 - 27) / 27) == 0,
        "V1^3 s(r)",
    )
    require(sp.integrate(sp.cancel(s_v3 * 16 * r**3 / tt**4), (r, 0, 1)) == 0, "V1^3 GA=0")
    print("  Sigma=3 boundary: C_{1,0}^2 x V_{1,0} = 4/3, V_{1,0}^3 (1,1,2) = 0 OK")

    # 4. Certified acb.integral check of eq (6.2) for J = 1, 3/2, 2 and D = 1/5, 1/2, 1, 3/2 + i
    ctx.prec = 160
    for two_j in (2, 3, 4):
        for dc in (acb(arb_q(1, 5)), acb(arb_q(1, 2)), acb(1), acb(arb_q(3, 2), arb(1))):
            # Integrate on [0, 1] in s = tanh^2(lam/2); use [0, 1 - 1/1024] + exact tail |phi_D| <= 1!
            s_cut = arb_q(1023, 1024)
            two_c = acb(2)
            exp_c = acb(two_j - 2)

            def f_gg(w, analytic):
                # -w/(1-w) avoids [1, inf) when Re(w) < 1 and |Im(w)| < 1/4
                ok = (w.real < arb(1)) and (abs(w.imag) < arb_q(1, 4))
                if analytic and not ok:
                    return acb(arb.nan())
                omw = 1 - w
                phi = (-w / omw).hypgeom_2f1(dc, 3 - dc, two_c)
                return acb(8) * w * (omw**exp_c) * phi

            iv = acb.integral(
                f_gg, 0, s_cut, rel_tol=arb(1) / arb(2**50), abs_tol=arb(1) / arb(2**50)
            )
            # Since |phi_D(lam)| <= 1 (unitary matrix element of unit vector!),
            # tail on [s_cut, 1] has |8 s (1-s)^{2J-2} phi| <= 8 (1-s)^{2J-2},
            # integral = 8 (1 - s_cut)^{2J-1} / (2J - 1).
            tail_ub = arb(8) * (arb(1) - s_cut) ** (two_j - 1) / arb(two_j - 1)
            encl = iv.real + (-tail_ub).union(tail_ub)
            pred = (
                acb(8)
                * (dc + two_j - 1).gamma()
                * (two_j + 2 - dc).gamma()
                / (acb(two_j + 1).gamma() * acb(two_j + 2).gamma())
            )
            require(
                iv.real.is_finite() and iv.imag.is_finite() and iv.imag.contains(0),
                f"eq 6.2 iv finite/real 2J={two_j} D={dc}",
            )
            require(pred.imag.contains(0) and pred.real > 0, "eq 6.2 pred > 0")
            require(encl.contains(pred.real), f"eq 6.2 2J={two_j} D={dc}")
            require(
                abs(encl - pred.real) < arb_q(1, 50),
                f"eq 6.2 tight 2J={two_j} D={dc}",
            )
    print("  eq (6.2) certified for J=1, 3/2, 2 and D=1/5, 1/2, 1, 3/2+i OK")

    # 5. Chiral 3-point helicity selection rule check (incl. J=1,2,3,4 with U_{2,1}^+ x U_{2,1}^-)
    for j1 in range(6):
        cnt_pm = sum(1 for h3 in (-2,) if -j1 <= 2 - h3 <= j1)
        cnt_pp = sum(1 for h3 in (2,) if -j1 <= 2 - h3 <= j1)
        require(cnt_pm == (0 if j1 < 4 else 1), f"Bel-Robinson J1={j1}")
        require(cnt_pp == 1, f"same-hel J1={j1}")
    # Also verify exact chiral M_{J,J,J} at J=1 (D=2) and J=2 (D=3) using rgamma.
    # For physical helicities (h1, h2, h3) in {+-1}^3: conjugation by g_tau = r_2 o tau
    # introduces P_2 (flipping m1 -> -m1, so s1 = -h1), while convolving leg 2 in x_3 - x_2
    # evaluates K_2 at -k (so -m2 = h2 * J, m3 = h3 * J).
    ctx.prec = 200
    tol_ch = arb(1) / arb(10**40)
    for jv, dv_int in ((1, 2), (2, 3)):
        hel, jl, u_mat = build_w_basis(jv, jv, jv)
        n = len(hel)
        dv = arb(dv_int)
        sv = 3 * dv
        half = arb_q(1, 2)
        uc = [[acb(u_mat[i][j]) for j in range(n)] for i in range(n)]
        uct = mat_t(uc)
        ic = acb(0, 1)
        f1 = [
            ((-ic) ** ell)
            * acb(((3 + ell) * half - (6 - sv) * half).gamma() * ((6 - sv + ell) * half).rgamma())
            for _, ell in jl
        ]
        fi1 = [
            (ic**ell) * acb(((dv + ell) * half).gamma() * ((3 + ell - dv) * half).rgamma())
            for _, ell in jl
        ]
        f2 = [
            ((-ic) ** ell) * acb(((dv + ell) * half).gamma() * ((3 - dv + ell) * half).rgamma())
            for _, ell in jl
        ]
        l23 = mat_mul([[uct[i][j] * fi1[j] for j in range(n)] for i in range(n)], uc)
        r23 = mat_mul([[uct[i][j] * f1[j] for j in range(n)] for i in range(n)], uc)
        l1 = l23
        r1 = mat_mul([[uct[i][j] * f2[j] for j in range(n)] for i in range(n)], uc)
        rv = [acb((-1) ** (jv - m2)) for _, m2, _ in hel]
        for h1 in (-1, 1):
            for h2 in (-1, 1):
                for h3 in (-1, 1):
                    s1 = -h1
                    k1 = [acb(1 if m1 == s1 * jv else 0) for m1, _, _ in hel]
                    k23 = [acb(1 if (-m2 == h2 * jv and m3 == h3 * jv) else 0) for _, m2, m3 in hel]
                    s23 = mat_mul([[l23[i][j] * k23[j] for j in range(n)] for i in range(n)], r23)
                    s1m = mat_mul([[l1[i][j] * k1[j] for j in range(n)] for i in range(n)], r1)
                    s1m = [[rv[i] * s1m[i][j] * rv[j] for j in range(n)] for i in range(n)]
                    mm = mat_mul(s23, s1m)
                    tr = sum((mm[i][i] for i in range(n)), acb(0))
                    if h1 == h2 == h3:
                        require(tr.real > arb_q(1, 2), f"chiral same J={jv} {(h1,h2,h3)}")
                        require_arb_zero(tr.imag, tol_ch, f"chiral tr imag J={jv}")
                        mm2 = mat_mul(mm, mm)
                        for i in range(n):
                            for j in range(n):
                                dh = mm[i][j] - mm[j][i].conjugate()
                                require_arb_zero(dh.real, tol_ch, f"chiral herm re J={jv}")
                                require_arb_zero(dh.imag, tol_ch, f"chiral herm im J={jv}")
                                dr1 = mm2[i][j] - tr * mm[i][j]
                                require_arb_zero(dr1.real, tol_ch, f"chiral rk1 re J={jv}")
                                require_arb_zero(dr1.imag, tol_ch, f"chiral rk1 im J={jv}")
                    else:
                        for i in range(n):
                            for j in range(n):
                                require_arb_zero(mm[i][j].real, tol_ch, f"chiral null re J={jv} {(h1,h2,h3)}")
                                require_arb_zero(mm[i][j].imag, tol_ch, f"chiral null im J={jv} {(h1,h2,h3)}")
    print("  Chiral 3-point selection rules (J=1,2: +++/--- rank-1 > 0, all 6 mixed = 0) OK")


def check_theorem5():
    """Verify Lemma 6 and Theorem 5."""
    print("[Section 7] Lemma 6 and Theorem 5")
    x = sp.symbols("x0 x1 x2", real=True)
    r2 = x[0] ** 2 + x[1] ** 2 + x[2] ** 2
    pi = sp.pi
    e3 = {x[0]: 0, x[1]: 0, x[2]: 1}

    def imat(a, b):
        return (1 if a == b else 0) - 2 * x[a] * x[b] / r2

    # 1. eq (7.1) and eq (7.2): C_T^{in-in} and <dT_j dT_l> for all (j, l)
    g_n, h_s, dt = sp.symbols("G H dT", positive=True)
    kt2 = sp.Rational(1, 8) * pi ** sp.Rational(3, 2) * sp.gamma(sp.Rational(-3, 2)) / (sp.gamma(2) * 4)
    require(sp.simplify(kt2 - pi**2 / 24) == 0, "KT_2 = pi^2/24")
    ct_in = sp.simplify(1 / (16 * pi * g_n * h_s**2 * kt2))
    require(ct_in == 3 / (2 * pi**3 * g_n * h_s**2), "C_T^{in-in}")

    def p2(i, j, k, l):
        return sp.Rational(1, 2) * (imat(i, k) * imat(j, l) + imat(i, l) * imat(j, k)) - sp.Rational(1, 3) * (1 if i == j else 0) * (1 if k == l else 0)

    for j in range(3):
        for l in range(3):
            expr = sum(-sp.diff(p2(i, j, k, l) * r2 ** (-dt), x[i], x[k]) for i in range(3) for k in range(3))
            val = sp.factor(expr.subs(e3))
            if j != l:
                require(val == 0, f"dT ({j},{l})=0")
            elif j < 2:
                require(sp.expand(val - sp.Rational(2, 3) * (dt - 3) * (3 * dt - 4)) == 0, f"dT ({j},{j})")
            else:
                require(sp.expand(val + sp.Rational(2, 3) * (dt - 3) * (4 * dt - 7)) == 0, "dT (2,2)")

    # 2. Lemma 6: symbolic-kappa proof for ALL 9 components (j, l)
    dp, dj, kap = sp.symbols("Dp dJ kap")
    dm = 3 - dp
    fp, fm = r2 ** (-dp), r2 ** (-dm)

    def tr_ss(a, b, c, d):
        return -kap * ((1 if a == c and b == d else 0) - (1 if a == d and b == c else 0))

    def tr_rss(a, b, c, d):
        return kap * sum(
            int(sp.LeviCivita(a, b, e)) * int(sp.LeviCivita(c, d, f)) * imat(e, f)
            for e in range(3)
            for f in range(3)
        )

    for j in range(3):
        for l in range(3):
            aa_sc = dj * (
                -((dm / 3) ** 2) * sp.diff(fp, x[j], x[l]) * fm
                + (dp * dm / 9) * (sp.diff(fp, x[j]) * sp.diff(fm, x[l]) + sp.diff(fp, x[l]) * sp.diff(fm, x[j]))
                - ((dp / 3) ** 2) * fp * sp.diff(fm, x[j], x[l])
            )
            aa_w = 4 * kap * r2 ** (-4) * ((1 if j == l else 0) - x[j] * x[l] / r2)
            ab = -sp.Rational(1, 2) * sum(
                sp.diff(r2 ** (-4) * 2 * sum(x[c] * tr_ss(c, j, b, l) for c in range(3)), x[b])
                for b in range(3)
            )
            ba = -sp.Rational(1, 2) * sum(
                sp.diff(r2 ** (-4) * 2 * sum(x[c] * tr_ss(c, l, a, j) for c in range(3)), x[a])
                for a in range(3)
            )
            bb = sp.Rational(1, 4) * sum(
                sp.diff(r2 ** (-3) * tr_rss(a, j, b, l), x[a], x[b])
                for a in range(3)
                for b in range(3)
            )
            i_jl = 0 if j != l else (1 if j < 2 else -1)
            d_jl = 1 if j == l else 0
            x_jl = 1 if (j == 2 and l == 2) else 0
            require(
                sp.expand(sp.simplify(aa_sc.subs(e3)) - sp.Rational(2, 3) * dj * dp * (3 - dp) * i_jl) == 0,
                f"AA_sc ({j},{l})",
            )
            require(
                sp.expand(aa_w.subs(e3) - 4 * kap * (d_jl - x_jl)) == 0,
                f"AA_w ({j},{l})",
            )
            require(
                sp.expand(sp.simplify(ab.subs(e3)) - kap * (-6 * d_jl + 8 * x_jl)) == 0,
                f"AB ({j},{l})",
            )
            require(sp.simplify((ab - ba).subs(e3)) == 0, f"AB=BA ({j},{l})")
            require(
                sp.expand(sp.simplify(bb.subs(e3)) - kap * (6 * d_jl - 8 * x_jl)) == 0,
                f"BB ({j},{l})",
            )
            tot = sp.simplify((aa_sc + aa_w + ab + ba + bb).subs(e3))
            exp_v = (sp.Rational(2, 3) * dj * dp * (3 - dp) - 2 * kap) * i_jl
            require(sp.expand(tot - exp_v) == 0, f"Lemma 6 ({j},{l})")

    # 3. Direct SU(2) spin-matrix verification of Lemma 6 for 2J = 0..5
    for two_j in range(6):
        jr = sp.Rational(two_j, 2)
        n = two_j + 1
        ms = [jr - k for k in range(n)]
        jp, jm, jz = sp.zeros(n, n), sp.zeros(n, n), sp.zeros(n, n)
        for k, m in enumerate(ms):
            jz[k, k] = m
            if k > 0:
                jp[k - 1, k] = sp.sqrt(jr * (jr + 1) - m * (m + 1))
            if k < n - 1:
                jm[k + 1, k] = sp.sqrt(jr * (jr + 1) - m * (m - 1))
        js = [(jp + jm) * sp.Rational(1, 2), (jp - jm) / (2 * sp.I), jz]
        sig = [
            [sum((sp.I * int(sp.LeviCivita(a, b, c)) * js[c] for c in range(3)), sp.zeros(n, n)) for b in range(3)]
            for a in range(3)
        ]
        r0 = sp.diag(*[(-1) ** k for k in range(n)])
        am = [-sp.I * js[1], sp.I * js[0], sp.zeros(n, n)]
        dr = [am[a] * r0 - r0 * am[a] for a in range(3)]
        ddr = [[sp.zeros(n, n) for _ in range(3)] for _ in range(3)]
        for a in range(2):
            for b in range(2):
                ddr[a][b] = sp.Rational(1, 2) * (
                    am[a] * dr[b] - dr[b] * am[a] + am[b] * dr[a] - dr[a] * am[b]
                )
            ddr[a][2] = -dr[a]
            ddr[2][a] = -dr[a]

        def g_der(dv):
            df = [0, 0, -2 * dv]
            ddf = [[-2 * dv, 0, 0], [0, -2 * dv, 0], [0, 0, 2 * dv * (2 * dv + 1)]]
            return (
                r0,
                [df[a] * r0 + dr[a] for a in range(3)],
                [[ddf[a][b] * r0 + df[a] * dr[b] + df[b] * dr[a] + ddr[a][b] for b in range(3)] for a in range(3)],
            )

        gp, dgp, ddgp = g_der(dp)
        gm, dgm, ddgm = g_der(dm)
        eye = sp.eye(n)
        for j, l, i_jl in ((0, 0, 1), (2, 2, -1), (0, 1, 0)):
            tot = sp.Integer(0)
            for a in range(3):
                pja = (-dm / 3 if j == a else 0) * eye - sp.Rational(1, 2) * sig[a][j]
                qja = (dp / 3 if j == a else 0) * eye - sp.Rational(1, 2) * sig[a][j]
                for b in range(3):
                    plb = (-dm / 3 if l == b else 0) * eye + sp.Rational(1, 2) * sig[b][l]
                    qlb = (dp / 3 if l == b else 0) * eye + sp.Rational(1, 2) * sig[b][l]
                    tot -= (
                        ddgp[a][b] * pja * gm * plb
                        + dgp[a] * pja * dgm[b] * qlb
                        + dgp[b] * qja * dgm[a] * plb
                        + gp * qja * ddgm[a][b] * qlb
                    ).trace()
            exp_v = sp.Rational(2, 3) * (2 * jr + 1) * (dp * (3 - dp) - jr * (jr + 1)) * i_jl
            require(sp.expand(tot - exp_v) == 0, f"spin-mat 2J={two_j} ({j},{l})")

    # 3b. Cartesian J=1 invariance under arbitrary (3,2) primary shift c * S_{ij}
    c_sym = sp.Symbol("c_shift")

    def precomp_g1(dv):
        g0 = [[(imat(a, b) * r2 ** (-dv)).subs(e3) for b in range(3)] for a in range(3)]
        g1 = [
            [[sp.diff(imat(a, b) * r2 ** (-dv), x[k]).subs(e3) for b in range(3)] for a in range(3)]
            for k in range(3)
        ]
        g2 = [
            [
                [[sp.diff(imat(a, b) * r2 ** (-dv), x[k], x[l]).subs(e3) for b in range(3)] for a in range(3)]
                for l in range(3)
            ]
            for k in range(3)
        ]
        return g0, g1, g2

    gp0, gp1, gp2 = precomp_g1(dp)
    gm0, gm1, gm2 = precomp_g1(dm)
    for j, i_jj in ((0, 1), (2, -1)):
        terms = []
        for a in range(3):
            for r_i in range(3):
                for u_i in range(3):
                    anti = -sp.Rational(1, 2) * (
                        (1 if (r_i == a and u_i == j) else 0)
                        - (1 if (r_i == j and u_i == a) else 0)
                    )
                    sym_s = -c_sym * (
                        (1 if (r_i == a and u_i == j) else 0)
                        + (1 if (r_i == j and u_i == a) else 0)
                        - (sp.Rational(2, 3) if (a == j and r_i == u_i) else 0)
                    )
                    pv = (-dm / 3 if (j == a and r_i == u_i) else 0) + anti + sym_s
                    qv = (dp / 3 if (j == a and r_i == u_i) else 0) + anti + sym_s
                    if pv != 0 or qv != 0:
                        terms.append((a, r_i, u_i, pv, qv))
        tot = sp.Integer(0)
        for a, r_i, u_i, p1, q1 in terms:
            for b, s_i, v_i, p2v, q2v in terms:
                tot -= (
                    p1 * p2v * gp2[a][b][r_i][s_i] * gm0[u_i][v_i]
                    + p1 * q2v * gp1[a][r_i][s_i] * gm1[b][u_i][v_i]
                    + q1 * p2v * gp1[b][r_i][s_i] * gm1[a][u_i][v_i]
                    + q1 * q2v * gp0[r_i][s_i] * gm2[a][b][u_i][v_i]
                )
        require(
            sp.expand(tot - 2 * (dp - 1) * (2 - dp) * i_jj) == 0,
            f"J=1 S_ij shift j={j}",
        )

    # 4. Theorem 5: gamma_T, [10, eq. (3.13)], 1:3:12, Stueckelberg, Higuchi pole, Wronskians
    j_s, nu = sp.symbols("J nu")
    mu = sp.Symbol("mu", real=True, positive=True)
    gh2 = g_n * h_s**2
    gt = (
        -gh2
        / 15
        * nu
        / sp.sin(2 * pi * nu)
        * (2 * j_s + 1)
        * ((j_s + sp.Rational(1, 2)) ** 2 - nu**2)
        * (sp.Rational(9, 4) - nu**2 - j_s * (j_s + 1))
    )
    # Match [10, eq. (3.13)] at d = 3 with kappa^2 = 32 pi G H^2 (symbolic reflection + arb)
    gt_0_mu = sp.simplify(gt.subs({j_s: 0, nu: sp.I * mu}))
    require(
        sp.simplify(gt_0_mu + gh2 * mu * (16 * mu**4 + 40 * mu**2 + 9) / (240 * sp.sinh(2 * pi * mu)))
        == 0,
        "gamma_T(0, i mu)",
    )
    # Certified arb comparison of st_313 and gt_0_mu at mu = 1/3, 7/5
    ctx.prec = 200
    for pn, qn in ((1, 3), (7, 5)):
        mv = arb_q(pn, qn)
        ap = arb.pi()
        imc = acb(0, mv)
        lhs = (
            acb(32) * acb(ap)
            * (1 - imc).gamma() * (1 + imc).gamma()
            * (acb(arb_q(5, 2)) - imc).gamma() * (acb(arb_q(5, 2)) + imc).gamma()
            / (acb(4) * acb(ap ** arb_q(5, 2)) * acb(arb_q(-1, 2).gamma()) * acb(120))
        )
        rhs = -mv * (16 * mv**4 + 40 * mv**2 + 9) / (arb(240) * (2 * ap * mv).sinh())
        require_arb_zero(lhs.real - rhs, arb(1) / arb(10**50), f"ST 3.13 mu={pn}/{qn}")
        require_arb_zero(lhs.imag, arb(1) / arb(10**50), f"ST 3.13 imag mu={pn}/{qn}")

    g_conf = sp.limit(gt.subs(j_s, 0), nu, sp.Rational(1, 2))
    g_massless = sp.limit(gt.subs(j_s, 0), nu, sp.Rational(3, 2))
    g_zero = sp.limit(gt.subs(j_s, 0), nu, 0)
    g_proca = sp.limit(gt.subs(j_s, 1), nu, sp.Rational(1, 2))
    g_weyl = sp.limit(gt.subs(j_s, sp.Rational(1, 2)), nu, 0)
    g_dirac_mu = sp.simplify(2 * gt.subs({j_s: sp.Rational(1, 2), nu: sp.I * mu}))
    g_max = -2 * gh2 / (5 * pi)
    require(g_conf == -gh2 / (30 * pi), "conformal scalar")
    require(g_massless == 3 * gh2 / (10 * pi), "massless scalar")
    require(g_zero == -3 * gh2 / (160 * pi), "scalar mu=0")
    require(g_weyl == -gh2 / (10 * pi), "Weyl fermion")
    require(g_proca == -gh2 / (10 * pi), "Proca limit")
    require(g_max + g_massless == g_proca, "Stueckelberg")
    require(g_weyl / g_conf == 3 and g_max / g_conf == 12, "1:3:12 ratio")
    require(
        sp.simplify(g_dirac_mu + 2 * gh2 * mu * (mu**2 + 1) * (2 * mu**2 + 3) / (15 * sp.sinh(2 * pi * mu)))
        == 0,
        "Dirac gamma_T",
    )
    # Higuchi residue (7.7) and J=2 Casimir zero
    res_h = sp.factor(sp.limit(gt * (sp.Rational(1, 2) - nu), nu, sp.Rational(1, 2)))
    require(
        sp.expand(res_h - gh2 * (j_s - 1) * j_s * (j_s + 1) * (j_s + 2) * (2 * j_s + 1) / (60 * pi))
        == 0,
        "Higuchi residue",
    )
    require(sp.simplify(gt.subs({j_s: 2, nu: sp.I * sp.sqrt(15) / 2})) == 0, "J=2 C2=0")
    # Scalar Wronskian and Dirac normalization
    ap2 = sp.exp(pi * mu) / (4 * mu * sp.sinh(pi * mu))
    am2 = sp.exp(-pi * mu) / (4 * mu * sp.sinh(pi * mu))
    require(sp.cancel((2 * mu * (ap2 - am2) - 1).rewrite(sp.exp)) == 0, "scalar Wronskian")
    require(
        sp.cancel(((-2 * sp.I * mu) ** 2 * ap2 * am2 + 1 / (4 * sp.sinh(pi * mu) ** 2)).rewrite(sp.exp)) == 0,
        "scalar prod",
    )
    up2 = sp.exp(pi * mu) / (2 * sp.cosh(pi * mu))
    vp2 = sp.exp(-pi * mu) / (2 * sp.cosh(pi * mu))
    require(sp.cancel((up2 + vp2 - 1).rewrite(sp.exp)) == 0, "Dirac norm")
    require(
        sp.cancel((up2 * vp2 - 1 / (4 * sp.cosh(pi * mu) ** 2)).rewrite(sp.exp)) == 0,
        "Dirac prod",
    )
    # Scalar Weyl trace identity
    dpp, dmm = sp.Rational(3, 2) + sp.I * mu, sp.Rational(3, 2) - sp.I * mu
    require(sp.simplify(-dpp - (-2 * sp.I * mu * dpp / 3 - sp.Rational(2, 3) * dpp * dmm)) == 0, "Weyl +")
    require(sp.simplify(-dmm - (2 * sp.I * mu * dmm / 3 - sp.Rational(2, 3) * dpp * dmm)) == 0, "Weyl -")
    print("  Lemma 6 (all 9 comps + 2J=0..5) and Theorem 5 (1:3:12, Stueckelberg, Higuchi) OK")


def main():
    print("PC-10922 standalone verification")
    print(f"Python {sys.version.split()[0]}, SymPy {sp.__version__}, python-flint {flint.__version__}")
    check_lemma1_and_theorem1()
    check_theorem2()
    check_theorem3()
    check_theorem4()
    check_theorem5()
    print(f"ALL {CHECK_COUNT} CHECKS PASSED")


if __name__ == "__main__":
    main()
