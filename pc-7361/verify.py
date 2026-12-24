#!/usr/bin/env python3
"""Standalone offline exact and interval-certified verifier for PC-7361.

Uses only the Python standard library (__future__, fractions, sys) and python-flint
(arb at dps=60, fmpz_mpoly_ctx). No floating-point literals, no file I/O,
no network calls, no randomness module, and no assert statements.
"""

from __future__ import annotations

from fractions import Fraction
import sys

from flint import arb, ctx, fmpz_mpoly_ctx

ctx.dps = 60

CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Enforce an exact boolean condition and count verified checks."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")
    CHECK_COUNT += 1


def req_lt(a: arb, b: arb, msg: str) -> None:
    """Certify a < b for finite arb balls."""
    require(a.is_finite() and b.is_finite(), f"finite: {msg}")
    require(a < b, msg)


def req_le(a: arb, b: arb, msg: str) -> None:
    """Certify a <= b for finite arb balls."""
    require(a.is_finite() and b.is_finite(), f"finite: {msg}")
    require(a <= b, msg)


def arb_frac(q: Fraction) -> arb:
    """Convert an exact Fraction to an arb ball without float intermediates."""
    return arb(q.numerator) / arb(q.denominator)


def radd(x: tuple, y: tuple) -> tuple:
    return (x[0] * y[1] + y[0] * x[1], x[1] * y[1])


def rsub(x: tuple, y: tuple) -> tuple:
    return (x[0] * y[1] - y[0] * x[1], x[1] * y[1])


def rmul(x: tuple, y: tuple) -> tuple:
    return (x[0] * y[0], x[1] * y[1])


def rdiv(x: tuple, y: tuple) -> tuple:
    return (x[0] * y[1], x[1] * y[0])


def req_req(x: tuple, y: tuple, msg: str) -> None:
    """Check exact equality of polynomial fractions x[0]/x[1] == y[0]/y[1]."""
    require(x[1] != 0 and y[1] != 0, f"nonzero denom: {msg}")
    require(x[0] * y[1] - y[0] * x[1] == 0, msg)


def check_stt_algebra() -> None:
    """Section 1: Exact polynomial identities for STT, eta(R), log y', and M."""
    # 1a. Generic q in [1, 4): set A = exp(i*r*alpha), B = exp(i*r*beta),
    # P = exp(i*r*pi). Then C = exp(i*r*gamma) = P / (A*B).
    # For X = exp(i*x), 2i*sin(x) = (X^2 - 1) / X, and
    # 2i*sin(r*pi - x) = (P^2 - X^2) / (P*X).
    # sqrt(q) = 2*cos(r*pi) = (P^2 + 1) / P.
    ring = fmpz_mpoly_ctx.get(["A", "B", "P"], "lex")
    A, B, P = ring.gens()
    one = (ring.constant(1), ring.constant(1))
    sq = (P * P + 1, P)
    q = rmul(sq, sq)

    def s_of(x: tuple) -> tuple:
        # (x^2 - 1) / x for rational X = n/d
        n, d = x
        return (n * n - d * d, n * d)

    def c_of(x: tuple) -> tuple:
        # 2*cos(x) = (x^2 + 1) / x
        n, d = x
        return (n * n + d * d, n * d)

    def y_of(x: tuple) -> tuple:
        # y(theta) = sqrt(q) * sin(r*(pi - theta)) / sin(r*theta)
        px = rdiv((P, ring.constant(1)), x)
        return rmul(sq, rdiv(s_of(px), s_of(x)))

    xA = (A, ring.constant(1))
    xB = (B, ring.constant(1))
    xP = (P, ring.constant(1))
    xC = (P, A * B)  # gamma = pi - alpha - beta
    xpA = rdiv(xP, xA)
    xpB = rdiv(xP, xB)
    xpC = rdiv(xP, xC)  # pi - gamma = alpha + beta

    # Duality: y(theta) * y(pi - theta) = q
    req_req(rmul(y_of(xA), y_of(xpA)), q, "duality q<4")

    # Triangle odds (angles pi-alpha, pi-beta, pi-gamma) and star odds (alpha, beta, gamma)
    ya, yb, yc = y_of(xpA), y_of(xpB), y_of(xpC)
    yap, ybp, ycp = y_of(xA), y_of(xB), y_of(xC)

    # Star-triangle relation: ya*yb*yc + ya*yb + yb*yc + yc*ya = q
    tri_all = radd(radd(rmul(rmul(ya, yb), yc), rmul(ya, yb)), radd(rmul(yb, yc), rmul(yc, ya)))
    req_req(tri_all, q, "STT relation q<4")

    # Exact proportionality across all 5 connectivity partitions of {A, B, C}
    ratio = rdiv(rmul(q, q), rmul(rmul(ya, yb), yc))
    star_none = radd(radd(q, yap), radd(ybp, ycp))
    req_req(star_none, rmul(ratio, one), "STT partition {A}{B}{C} q<4")
    req_req(rmul(yap, ybp), rmul(ratio, yc), "STT partition {AB}{C} q<4")
    req_req(rmul(ybp, ycp), rmul(ratio, ya), "STT partition {BC}{A} q<4")
    req_req(rmul(ycp, yap), rmul(ratio, yb), "STT partition {CA}{B} q<4")
    req_req(rmul(rmul(yap, ybp), ycp), rmul(ratio, tri_all), "STT partition {ABC} q<4")

    # Transition probabilities sum to 1 and all 4 key probabilities equal eta(R)
    eta = rdiv(rmul(s_of(xA), s_of(xB)), rmul(s_of(xpA), s_of(xpB)))
    p_tri_111 = rdiv(rmul(rmul(ya, yb), yc), q)
    p_tri_ab = rdiv(rmul(ya, yb), q)
    p_tri_bc = rdiv(rmul(yb, yc), q)
    p_tri_ca = rdiv(rmul(yc, ya), q)
    req_req(radd(radd(p_tri_111, p_tri_ab), radd(p_tri_bc, p_tri_ca)), one, "star->tri sum=1 q<4")
    req_req(p_tri_ab, eta, "fwd Case A / bwd Case B == eta q<4")

    p_st_000 = rdiv(q, star_none)
    p_st_a = rdiv(yap, star_none)
    p_st_b = rdiv(ybp, star_none)
    p_st_c = rdiv(ycp, star_none)
    req_req(radd(radd(p_st_000, p_st_a), radd(p_st_b, p_st_c)), one, "tri->star sum=1 q<4")
    req_req(p_st_c, eta, "bwd Case A / fwd Case B == eta q<4")
    req_req(p_st_000, rdiv(rmul(q, q), rmul(rmul(yap, ybp), ycp)), "tri->star (0,0,0) = q^2/(ya'yb'yc') q<4")
    req_req(p_st_000, p_tri_111, "tri->star (0,0,0) == star->tri (1,1,1) q<4")

    # Exact 1 - eta(R) identity
    one_minus_eta = rdiv(rmul(s_of(xC), s_of(xP)), rmul(s_of(xpA), s_of(xpB)))
    req_req(rsub(one, eta), one_minus_eta, "1 - eta identity q<4")

    # Exact (1 - eta) / eta identity
    req_req(rdiv(rsub(one, eta), eta), rdiv(rmul(s_of(xC), s_of(xP)), rmul(s_of(xA), s_of(xB))), "(1-eta)/eta q<4")

    # Exact derivative identity: cot(r*(pi-theta)) + cot(r*theta) = sin(r*pi)/(sin(r*theta)*sin(r*(pi-theta)))
    # Note: 2*cos(x)/(2i*sin(x)) = (1/i)*cot(x), and (2i*sin(r*pi))/((2i*sin(u))*(2i*sin(v))) = (1/(2i))*...
    # So c(u)*s(v) + c(v)*s(u) = 2*s(u+v).
    lhs_d = radd(rmul(c_of(xpA), s_of(xA)), rmul(c_of(xA), s_of(xpA)))
    rhs_d = rmul((ring.constant(2), ring.constant(1)), s_of(xP))
    req_req(lhs_d, rhs_d, "log y' trig identity q<4")

    # 1b. Limit q = 4 in Z[a, b, p], with c = p - a - b and y(theta) = 2*(p - theta)/theta
    r4 = fmpz_mpoly_ctx.get(["a", "b", "p"], "lex")
    a, b, p = r4.gens()
    c = p - a - b
    o4 = (r4.constant(1), r4.constant(1))
    q4 = (r4.constant(4), r4.constant(1))
    y4 = lambda th: (2 * (p - th), th)
    req_req(rmul(y4(a), y4(p - a)), q4, "duality q=4")
    ya4, yb4, yc4 = y4(p - a), y4(p - b), y4(p - c)
    yap4, ybp4, ycp4 = y4(a), y4(b), y4(c)
    tri4 = radd(radd(rmul(rmul(ya4, yb4), yc4), rmul(ya4, yb4)), radd(rmul(yb4, yc4), rmul(yc4, ya4)))
    req_req(tri4, q4, "STT relation q=4")
    rat4 = rdiv(rmul(q4, q4), rmul(rmul(ya4, yb4), yc4))
    sn4 = radd(radd(q4, yap4), radd(ybp4, ycp4))
    req_req(sn4, rat4, "STT partition {A}{B}{C} q=4")
    req_req(rmul(yap4, ybp4), rmul(rat4, yc4), "STT partition {AB}{C} q=4")
    req_req(rmul(ybp4, ycp4), rmul(rat4, ya4), "STT partition {BC}{A} q=4")
    req_req(rmul(ycp4, yap4), rmul(rat4, yb4), "STT partition {CA}{B} q=4")
    req_req(rmul(rmul(yap4, ybp4), ycp4), rmul(rat4, tri4), "STT partition {ABC} q=4")
    eta4 = (a * b, (p - a) * (p - b))
    req_req(rdiv(rmul(ya4, yb4), q4), eta4, "fwd Case A == eta q=4")
    req_req(rdiv(ycp4, sn4), eta4, "fwd Case B == eta q=4")
    req_req(rsub(o4, eta4), (p * c, (p - a) * (p - b)), "1 - eta identity q=4")
    req_req(radd((r4.constant(1), p - a), (r4.constant(1), a)), (p, a * (p - a)), "log y' identity q=4")

    # 1c. M_{beta, alpha} (2,2) entry and M^k formula in Z[sa, sb, dv, s, lam]
    rm = fmpz_mpoly_ctx.get(["sa", "sb", "dv", "s", "lam"], "lex")
    sa, sb, dv, s, lam = rm.gens()
    m22 = radd((rm.constant(1), rm.constant(1)), (dv * (sa + sb), (sa - dv) * sb))
    req_req(m22, (sa * (sb + dv), sb * (sa - dv)), "M_{beta,alpha} (2,2) entry")
    # Check M^k = [[1, s*(1 - lam^k)/(1 - lam)], [0, lam^k]] for k = 1..6 and inverse k = -1
    cur_s, cur_l = rm.constant(0), rm.constant(1)
    for k in range(1, 7):
        cur_s, cur_l = s + cur_s * lam, cur_l * lam
        require(cur_s * (1 - lam) == s * (1 - cur_l), f"M^{k} (1,2) entry")
    # Inverse: [[1, -s/lam], [0, 1/lam]] matches s*(1 - lam^{-1})/(1 - lam) = -s/lam
    req_req((-s, lam), (s * (lam - 1), lam * (1 - lam)), "M^{-1} (1,2) entry")

    # 1d. Spot-check problem.md odds at q=1,2,3,4, theta=pi/2, and q=1 tri/hex
    pi = arb.pi()
    for qv in (1, 2, 3):
        sqv = arb(qv).sqrt()
        rv = (sqv / arb(2)).acos() / pi
        yv = sqv * (rv * pi / arb(2)).sin() / (rv * pi / arb(2)).sin()
        req_lt(abs(yv - sqv), arb(10) ** (-50), f"square lattice y at q={qv}")
    # q=1: r = 1/3, theta = 2*pi/3 (triangular, p = 2*sin(pi/18)), theta = pi/3 (hex, p = 1 - 2*sin(pi/18))
    r1 = arb(1) / arb(3)
    y_tri = (r1 * pi / arb(3)).sin() / (r1 * arb(2) * pi / arb(3)).sin()
    p_tri = y_tri / (arb(1) + y_tri)
    p_tri_ref = arb(2) * (pi / arb(18)).sin()
    req_lt(abs(p_tri - p_tri_ref), arb(10) ** (-50), "q=1 triangular p_c = 2*sin(pi/18)")
    y_hex = (r1 * arb(2) * pi / arb(3)).sin() / (r1 * pi / arb(3)).sin()
    p_hex = y_hex / (arb(1) + y_hex)
    req_lt(abs(p_hex - (arb(1) - p_tri_ref)), arb(10) ** (-50), "q=1 hexagonal p_c = 1 - 2*sin(pi/18)")
    print("[PASS] Section 1: exact STT, eta(R), log y', and M_{beta,alpha} algebra")


def check_certified_constants() -> None:
    """Section 2: Interval-certified analytic constants (arb, dps=60) and box arithmetic."""
    pi = arb.pi()
    sqrt2 = arb(2).sqrt()
    sqrt3 = arb(3).sqrt()

    # 2a. q = 4 special values (square, triangular, hexagonal)
    require(Fraction(2 * 1, 1) == 2, "q=4 square y=2")
    require(Fraction(2 * 1, 2) == 1, "q=4 tri y=1 (p=1/2)")
    require(Fraction(2 * 2, 1) == 4, "q=4 hex y=4 (p=4/5)")

    # 2b. Area bound: eta(R) <= sqrt(2) * sin((alpha + beta)/2)
    # For alpha + beta in [pi/2, pi): sin((a+b)/2) >= sin(pi/4) = 1/sqrt(2), and eta < 1.
    # For alpha + beta in (0, pi/2]: sin(r*a) <= r*a, sin(r*(pi-a)) >= sin(r*pi/2) >= r
    # (since r*pi/2 in (0, pi/6] subset (0, pi/2], sin(x) >= (2/pi)*x),
    # so eta <= a*b <= (a+b)^2/4 <= (pi/8)*(a+b) <= (pi^2/8)*sin((a+b)/2)
    # (since sin(t) >= (2/pi)*t for t = (a+b)/2 in (0, pi/4]).
    req_lt(pi * pi / arb(8), sqrt2, "pi^2/8 < sqrt(2)")
    # Also check sin(pi/3)/(pi/3) = 3*sqrt(3)/(2*pi)
    sinc_pi3 = (pi / arb(3)).sin() / (pi / arb(3))
    req_lt(abs(sinc_pi3 - arb(3) * sqrt3 / (arb(2) * pi)), arb(10) ** (-50), "sinc(pi/3)")
    # Spot-check eta(R) <= exp(-ell_R/pi) and eta(R) <= sqrt(2)*sin((a+b)/2) in arb
    for rn, rd in ((0, 1), (1, 10), (1, 4), (1, 3)):
        for an, bn, den in ((1, 1, 100), (1, 48, 100), (25, 25, 100), (49, 49, 100), (1, 98, 100), (30, 40, 100)):
            a = pi * arb(an) / arb(den)
            b = pi * arb(bn) / arb(den)
            g = pi - a - b
            ell = arb(2) * (g / arb(2)).sin()
            if rn == 0:
                eta = (a * b) / ((pi - a) * (pi - b))
            else:
                rv = arb(rn) / arb(rd)
                eta = (rv * a).sin() * (rv * b).sin() / ((rv * (pi - a)).sin() * (rv * (pi - b)).sin())
            req_lt(eta, (-ell / pi).exp(), f"eta < exp(-ell/pi) r={rn}/{rd} ({an},{bn})")
            req_lt(eta, sqrt2 * ((a + b) / arb(2)).sin(), f"eta < sqrt(2)*sin((a+b)/2) r={rn}/{rd} ({an},{bn})")

    # 2c. Multi-track Chernoff constant: lambda_inf = 81, lambda = 120
    # Area(Q_z + B(0, 4)) <= Area(z + [-4, 5]^2) = 81.
    # For l >= 6, L = l - 5 >= 1: P(D_k(z) >= l - 3) <= (81*sqrt(2)/2)*exp(2/pi)*exp(-(l-5)/pi)
    #   = C_m * exp(-l/pi), with C_m = (81*sqrt(2)/2)*exp(7/pi).
    # Note also (sqrt(2)/2)*exp(2/pi) < 2 for the single-track Markov prefactor.
    c_single = (sqrt2 / arb(2)) * (arb(2) / pi).exp()
    req_lt(c_single, arb(2), "(sqrt(2)/2)*exp(2/pi) < 2")
    c_m = (arb(81) * sqrt2 / arb(2)) * (arb(7) / pi).exp()
    r_dec = (-arb(1) / (arb(2) * pi)).exp()
    req_lt(arb(0), r_dec, "0 < r_dec")
    req_lt(r_dec, arb(1), "r_dec < 1")
    # Verify exact shell count: |{z in Z^2 : ||z||_inf = l}| = 1 for l=0, 8*l for l>=1
    for l in range(1, 10):
        require((2 * l + 1) ** 2 - (2 * l - 1) ** 2 == 8 * l, f"shell count l={l}")
    # Verify closed-form tail identity sum_{l=L0}^inf l * r^l = r^L0 * (L0*(1-r) + r) / (1-r)^2
    # algebraically: (1-r)^2 * S = L0*r^L0 - (L0-1)*r^{L0+1} = r^L0*(L0*(1-r) + r).
    l0 = 20
    require(l0 >= 6, "L0 >= 6")
    k0 = arb(1)
    for l in range(1, l0):
        k0 += arb(8 * l) * (arb(l) / (arb(2) * pi)).exp()
    tail = arb(8) * c_m * (r_dec ** l0) * (arb(l0) * (arb(1) - r_dec) + r_dec) / ((arb(1) - r_dec) ** 2)
    k0 += tail
    lam_inf_exact = arb(2) * pi * (k0.log() + arb(2))
    req_lt(lam_inf_exact, arb(81), "2*pi*(log K0 + 2) < 81")
    req_lt(k0 * (-arb(81) / (arb(2) * pi)).exp(), (-arb(2)).exp(), "K0 * exp(-81/(2*pi)) < exp(-2)")
    req_lt(sqrt2 * (arb(81) + arb(2)), arb(120), "sqrt(2)*(81 + 2) < 120")

    # 2d. Upward-drag constants for theta_min = pi/8 and general theta_min
    # C'(theta_min) = 2*pi^2/(3*sqrt(3)*theta_min^2) + 2*pi/(3*sqrt(3)*theta_min)
    th_min = pi / arb(8)
    c_prime = (arb(2) * pi * pi) / (arb(3) * sqrt3 * th_min * th_min) + (arb(2) * pi) / (arb(3) * sqrt3 * th_min)
    req_lt(abs(c_prime - arb(16) * sqrt3), arb(10) ** (-50), "C'(pi/8) == 16*sqrt(3)")
    req_lt(c_prime, arb(28), "C'(pi/8) < 28")
    # Also check -log(eta/(1+y12)) <= 28*gamma at sample points with a,b >= pi/8
    for rn, rd in ((0, 1), (1, 4), (1, 3)):
        for an, bn in ((1, 1), (1, 6), (3, 4), (2, 5)):
            a = pi * arb(an) / arb(8)
            b = pi * arb(bn) / arb(8)
            g = pi - a - b
            if rn == 0:
                eta = (a * b) / ((pi - a) * (pi - b))
                y12 = arb(2) * g / (pi - g)
            else:
                rv = arb(rn) / arb(rd)
                sqv = arb(2) * (rv * pi).cos()
                eta = (rv * a).sin() * (rv * b).sin() / ((rv * (pi - a)).sin() * (rv * (pi - b)).sin())
                y12 = sqv * (rv * g).sin() / (rv * (pi - g)).sin()
            req_lt(-(eta / (arb(1) + y12)).log(), arb(28) * g, f"upward drag r={rn}/{rd} ({an},{bn})")
    # Height-function slope constants c_h = 3/10
    req_lt(arb(3) / arb(10), (arb(3) * pi / arb(4)).sin() / (arb(3) * pi / arb(4)), "sin(3pi/4)/(3pi/4) > 3/10")
    req_lt(arb(3) / arb(10), (pi / arb(3)).sin() / (arb(2) * pi / arb(3)), "sin(pi/3)/(2pi/3) > 3/10")
    req_lt(arb(3) / arb(10), arb(2) / pi, "2/pi > 3/10")
    req_lt(arb(1) / arb(3), (pi / arb(8)).sin(), "sin(pi/8) > 1/3")
    req_lt(pi / arb(8), pi / arb(6) - pi / arb(100), "pi/6 - pi/100 > pi/8")
    # p_0 = exp(-3 * 28 / (3/10)) = exp(-280)
    require(Fraction(3 * 28, 1) / Fraction(3, 10) == 280, "3*28/(3/10) == 280")
    req_lt(arb(0), (-arb(280)).exp(), "exp(-280) > 0")
    # Step 2 of base-graph RSW: interval of length <= pi/3 + 2*pi/100 avoids one of pi/6, 5*pi/6 by >= pi/8
    req_lt(pi / arb(3) + arb(2) * pi / arb(100) + arb(2) * pi / arb(8), arb(5) * pi / arb(6) - pi / arb(6),
           "one of pi/6, 5*pi/6 avoids s_tilde by >= pi/8")

    # 2e. Log-odds derivative and finite-energy bounds (for theta in [sigma, pi-sigma], sigma <= pi/2)
    req_lt(arb(4) * pi / (arb(3) * sqrt3), arb(3), "4*pi/(3*sqrt(3)) < 3")
    req_lt(arb(1) / arb(4), arb(3) * sqrt3 / (arb(2) * pi * pi), "3*sqrt(3)/(2*pi^2) > 1/4")
    # y/(q+y) >= (sigma/4)/(4 + sigma/4) = sigma/(16 + sigma) >= sigma/20 since sigma <= pi/2 < 4
    req_lt(pi / arb(2), arb(4), "pi/2 < 4")
    req_lt(arb(4) * pi * pi / (arb(3) * sqrt3), arb(8), "4*pi^2/(3*sqrt(3)) < 8")
    # 1/(1+y) >= sigma/(8 + sigma) >= sigma/10 since sigma <= pi/2 < 2
    req_lt(pi / arb(2), arb(2), "pi/2 < 2")

    # 2f. Nail-grid rotation and face-diameter constants
    req_lt(arb(3) * (pi / arb(6) + pi / arb(100)), pi, "3*(pi/6 + pi/100) < pi")
    req_lt((pi / arb(12)).cos() / (pi / arb(12)).sin(), arb(4), "cot(pi/12) < 4")
    req_lt(arb(2), arb(11) / arb(17).sqrt(), "11/sqrt(17) > 2")
    req_lt((arb(40) ** 2 + arb(1) ** 2).sqrt(), arb(41), "sqrt(40^2 + 1) < 41")
    # Track-count bound: for N >= 10, pi*(96*N + 128) <= pi*108.8*N < 400*N
    req_lt(pi * (arb(96) + arb(128) / arb(10)), arb(400), "pi*(96 + 12.8) < 400")
    # Single-track-push exponent: 100/pi > 30
    req_lt(arb(30), arb(100) / pi, "100/pi > 30")

    # 2g. Bump-growing box arithmetic (exact Fraction, s >= 100, cell-rounding margin 4 <= s/25)
    # Use s = 100 (worst-case margin 4/s = 1/25; all expressions are affine with positive s-coeff).
    s = Fraction(100)
    err = Fraction(4)
    # (1.b) vertical bump: y = f(x), |f'| <= 11/10, |y0 - f(x0)| <= 3.1*s,
    # B^+ = [x0-3s, x0+3s] x [y0+4s, y0+12s], y(v*') in [y0+10s-err, y0+12s+err]
    lip = Fraction(11, 10)
    req_lt((pi / arb(4) + arb(1) / arb(10000)).tan(), arb(11) / arb(10), "tan(pi/4 + 1e-4) < 11/10")
    require(1 + lip * lip < Fraction(9, 4), "sqrt(1 + (11/10)^2) < 3/2")
    require(10 * s - err - ((2 + lip) * s + lip * (3 * s + err)) > s, "bump (1.b) y=f(x) lower")
    require(12 * s + err + ((2 + lip) * s + lip * (3 * s + err)) <= 40 * s, "bump (1.b) y=f(x) upper")
    # (1.b) shifted-right bump: x = f(y), |f'| <= 11/10, |x0 - f(y0)| <= 3.1*s,
    # B^+ = [x0+18s, x0+24s] x [y0+4s, y0+10s], y(v*') in [y0+8s-err, y0+10s+err]
    require(18 * s - err - ((2 + lip) * s + lip * (10 * s + err)) > s, "bump (1.b) x=f(y) lower")
    require(24 * s + err + ((2 + lip) * s + lip * (10 * s + err)) <= 40 * s, "bump (1.b) x=f(y) upper")
    # (1.a) orthogonal (theta = pi/2): L(C') in [x0-5s-err, x0-s+err], x(v*') in [x0+18s-err, x0+24s+err]
    require((18 * s - err) - (-s + err) > s, "bump (1.a) orth lower")
    require((24 * s + err) - (-5 * s - err) <= 40 * s, "bump (1.a) orth upper")
    # (3.b) almost-extremum (using vertical bump, y(v*') in [y0+10s-err, y0+12s+err], y(w) in [y0-2s, y0+s])
    require((10 * s - err) - s > s, "bump (3.b) lower")
    require((12 * s + err) - (-2 * s) <= 40 * s, "bump (3.b) upper")
    require(42 + 13 < 40 * 40, "bump (3.b) radius margin")
    # (1.a) general angle theta in (0, pi): e_b = (-sin_t, cos_t) in (e_d^perp, e_d) frame,
    # shift a_0 = ceil(20 / sin_t), B^+ = [x0+a0*s, x0+(a0+6)*s] x [y0+4s, y0+10s].
    # Check for several sin_t values: gap' = max_{C'} <., e_b> - <v*', e_b>
    # Since C' hits B (so contains a point with x <= x0-s, y in [y0-3s, y0+2s]),
    # <u, e_b> - <v*', e_b> >= sin_t*(a0*s - err - (-s + err)) - |cos_t|*(13*s + 2*err) >= 20s - 14s > s.
    # And V^+ subset [x0-5s, x0+(a0+7)s] x [y0-5s, y0+10s], while C has max <., e_b> <= <v*, e_b> + s
    # <= <(x0,y0), e_b> + 3s, so max_{C'} <., e_b> <= <(x0,y0), e_b> + 16s,
    # giving gap' <= 16s + (a0+6)s + 10s + 2*err <= (a0 + 32)*s + 8 <= 4*a0*s (since a0 >= 20).
    for st in (Fraction(1, 1), Fraction(1, 2), Fraction(1, 10), Fraction(1, 100)):
        a0 = (20 * st.denominator + st.numerator - 1) // st.numerator
        require(st * (a0 * s + s - 2 * err) - (13 * s + 2 * err) > s, f"bump (1.a) gen lower st={st}")
        require(16 * s + (a0 + 6) * s + 10 * s + 2 * err <= 4 * a0 * s, f"bump (1.a) gen upper st={st}")
    # Overlap count of B^+ = [x0+a0*s, x0+(a0+6)*s] x [y0+4s, y0+12s] over grid 2s*Z^2:
    # width <= 7s (<= 4 grid cols), height <= 9s (<= 5 grid rows) -> <= 20 <= 25.
    require(4 * 5 <= 25, "bump B^+ overlap <= 25")

    # 2h. Flat-base stacking overlap: [3/8 - 1/3, 3/8 + 1/3] = [1/24, 17/24] subset [0, 3/4]
    require(Fraction(3, 8) - Fraction(1, 3) == Fraction(1, 24), "stacking lower")
    require(Fraction(3, 8) + Fraction(1, 3) < Fraction(3, 4), "stacking upper")
    # h_0 = eta / (20 * kappa_s * lambda): (1 + 4*kappa_s*lambda)*h_0 < eta/4 for all kappa_s >= 1
    require(Fraction(1 + 4 * 120, 20 * 120) < Fraction(1, 4), "h_0 displacement < eta/4")
    # Strip avoidance for g_1 >= delta_1: 100 strips of width n/100; 12 corners * 3 + 2 staircases * 4 < 100
    require(12 * 3 + 2 * 4 < 100, "strip avoidance count")
    # Row-height, Phi path, RN/coin, and Section 8 constants
    req_lt(arb(5) * sqrt2 / arb(2), arb(4), "5*sqrt(2)/2 < 4")
    req_lt(arb(1) / arb(2), (pi / arb(6) + pi / arb(100)).cos(), "cos(pi/6 + pi/100) > 1/2")
    req_lt(arb(4) * pi, arb(20), "4*pi < 20")
    req_lt(arb(96) * pi, arb(400), "4*24*pi < 400 (RN)")
    req_lt(arb(320) * pi, arb(1200), "40*8*pi < 1200 (coin TV)")
    req_lt(arb(2) * pi, arb(7), "2*pi < 7 (J_0 <= 8*N^{2*alpha})")
    req_lt(arb(4) * sqrt2, arb(6), "4*sqrt(2) < 6 (Lambda_{4N} subset B(0, 6N))")

    print(f"[PASS] Section 2: certified constants (C_m={c_m.str(12)}, K0={k0.str(12)}, "
          f"lam_inf={lam_inf_exact.str(12)} < 81, C'(pi/8)={c_prime.str(12)} < 28)")


def _ek(u, v) -> tuple:
    return (u, v) if u < v else (v, u)


def rhombus_strands(p1, d1, p2, d2, is_open: int) -> list[tuple]:
    """Directed medial strands (dual on left, primal on right) in CCW rhombus (p1,d1,p2,d2)."""
    e0, e1, e2, e3 = _ek(p1, d1), _ek(d1, p2), _ek(p2, d2), _ek(d2, p1)
    if is_open == 1:
        return [(e1, e0), (e3, e2)]
    return [(e1, e2), (e3, e0)]


def trace_hex(strands: list[tuple]) -> tuple[dict, list[tuple]]:
    nxt: dict = {}
    for a, b in strands:
        require(a not in nxt, "unique outgoing medial strand")
        nxt[a] = b
    vals = set(nxt.values())
    ins = sorted(k for k in nxt if k not in vals)
    outs = set(v for v in vals if v not in nxt)
    paths: dict = {}
    used: set = set()
    for s in ins:
        cur = s
        p = [cur]
        while cur not in outs:
            used.add(cur)
            cur = nxt[cur]
            p.append(cur)
        paths[s] = tuple(p)
    loops: list[tuple] = []
    for s in sorted(nxt):
        if s not in used:
            cur = s
            lp = []
            while cur not in used:
                used.add(cur)
                lp.append(cur)
                cur = nxt[cur]
            loops.append(tuple(lp))
    return paths, loops


# Explicit 1-step strand correspondence rules for Case A (p0 primal, star -> tri).
# Each entry maps (old_strand, new_strand) -> tuple of (old_idx, new_idx) pairs.
STRAND_RULES_A: dict[tuple[tuple[str, ...], tuple[str, ...]], tuple[tuple[int, int], ...]] = {
    (("s2", "b2"), ("s2", "j2", "b2")): ((0, 0), (1, 1), (1, 2)),
    (("b1", "s1"), ("b1", "j1", "s1")): ((0, 0), (0, 1), (1, 2)),
    (("u2", "u1"), ("u2", "mf", "u1")): ((0, 0), (0, 1), (1, 2)),
    (("b1", "i1", "i2", "m0", "s1"), ("b1", "j1", "s1")): ((0, 0), (1, 1), (2, 1), (3, 1), (4, 2)),
    (("s2", "m0", "i1", "i2", "b2"), ("s2", "j2", "b2")): ((0, 0), (1, 1), (2, 1), (3, 1), (4, 2)),
    (("u2", "i2", "m0", "i1", "u1"), ("u2", "mf", "u1")): ((0, 0), (1, 1), (2, 1), (3, 1), (4, 2)),
    (("s2", "m0", "s1"), ("s2", "s1")): ((0, 0), (1, 1), (2, 1)),
    (("b1", "i1", "i2", "b2"), ("b1", "j1", "j2", "b2")): ((0, 0), (1, 1), (2, 2), (3, 3)),
    (("s2", "m0", "i1", "u1"), ("s2", "j2", "mf", "u1")): ((0, 0), (1, 1), (2, 2), (3, 3)),
    (("u2", "i2", "b2"), ("u2", "b2")): ((0, 0), (1, 1), (2, 1)),
    (("b1", "i1", "u1"), ("b1", "u1")): ((0, 0), (1, 0), (2, 1)),
    (("u2", "i2", "m0", "s1"), ("u2", "mf", "j1", "s1")): ((0, 0), (1, 1), (2, 2), (3, 3)),
    (("b1", "i1", "u1"), ("b1", "j1", "j2", "mf", "u1")): ((0, 0), (1, 1), (1, 2), (1, 3), (2, 4)),
    (("u2", "i2", "b2"), ("u2", "mf", "j1", "j2", "b2")): ((0, 0), (1, 1), (1, 2), (1, 3), (2, 4)),
    (("s2", "m0", "s1"), ("s2", "j2", "mf", "j1", "s1")): ((0, 0), (1, 1), (1, 2), (1, 3), (2, 4)),
}

SWAP_12 = {
    "s1": "s2", "s2": "s1", "u1": "u2", "u2": "u1",
    "b1": "b2", "b2": "b1", "i1": "i2", "i2": "i1",
    "j1": "j2", "j2": "j1", "m0": "m0", "mf": "mf",
}

PAIRS_A = (
    ((0, 0, 0), (0, 0, 0)), ((1, 0, 0), (0, 0, 0)), ((0, 1, 0), (0, 0, 0)), ((0, 0, 1), (0, 0, 0)),
    ((1, 1, 0), (1, 0, 0)), ((0, 1, 1), (0, 1, 0)), ((1, 0, 1), (0, 0, 1)),
    ((1, 1, 1), (1, 1, 0)), ((1, 1, 1), (1, 0, 1)), ((1, 1, 1), (0, 1, 1)), ((1, 1, 1), (1, 1, 1)),
)

PAIRS_B = tuple(
    ((1 - s[0], 1 - s[1], 1 - s[2]), (1 - t[0], 1 - t[1], 1 - t[2]))
    for s, t in PAIRS_A
)


def _part3(edges: list[tuple[int, int]]) -> tuple[tuple[int, ...], ...]:
    parent = [0, 1, 2]
    def find(x: int) -> int:
        while parent[x] != x:
            x = parent[x]
        return x
    for u, v in edges:
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[max(ru, rv)] = min(ru, rv)
    groups: dict[int, list[int]] = {}
    for x in (0, 1, 2):
        groups.setdefault(find(x), []).append(x)
    return tuple(sorted(tuple(g) for g in groups.values()))


def check_medial_tables_and_stt_rules() -> None:
    """Section 3a: Exhaustive 11-pair medial-loop, F_k, primal-walk, and upward-drag checks."""
    # Verify PAIRS_A is the exact set of connectivity-preserving (star, tri) pairs on {0=p1',1=p2',2=p12}
    # star = (s1=(O,0), s2=(O,1), top=(O,2)); tri = (bot=(0,1), s1'=(1,2), s2'=(0,2))
    valid_a = []
    for s in ((a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)):
        open_s = [i for i in (0, 1, 2) if s[i] == 1]
        ps = _part3([(open_s[0], x) for x in open_s[1:]] if open_s else [])
        for t in ((a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)):
            te = []
            if t[0]: te.append((0, 1))
            if t[1]: te.append((1, 2))
            if t[2]: te.append((0, 2))
            if ps == _part3(te):
                valid_a.append((s, t))
    require(sorted(valid_a) == sorted(PAIRS_A) and len(PAIRS_A) == 11, "exact 11 Case A pairs")

    # Verify PAIRS_B is the exact set of connectivity-preserving (tri, star) pairs on {0=p0',1=p1,2=p2}
    # tri = (s1=(0,1), s2=(0,2), top=(1,2)); star = (bot=(O,0), s1'=(O,2), s2'=(O,1))
    valid_b = []
    for tr in ((a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)):
        te = []
        if tr[0]: te.append((0, 1))
        if tr[1]: te.append((0, 2))
        if tr[2]: te.append((1, 2))
        pt = _part3(te)
        for st in ((a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)):
            open_s = []
            if st[0]: open_s.append(0)
            if st[1]: open_s.append(2)
            if st[2]: open_s.append(1)
            if pt == _part3([(open_s[0], x) for x in open_s[1:]] if open_s else []):
                valid_b.append((tr, st))
    require(sorted(valid_b) == sorted(PAIRS_B) and len(PAIRS_B) == 11, "exact 11 Case B pairs")

    # Check every rule in STRAND_RULES_A is monotone, surjective, and satisfies (U),(M1),(M2),(S)
    for (os_, ns_), rel in sorted(STRAND_RULES_A.items()):
        require(rel[0] == (0, 0) and rel[-1] == (len(os_) - 1, len(ns_) - 1), f"endpoints {os_}->{ns_}")
        for (i1, j1), (i2, j2) in zip(rel, rel[1:]):
            require(0 <= i2 - i1 <= 1 and 0 <= j2 - j1 <= 1 and (i2 - i1) + (j2 - j1) >= 1,
                    f"monotone step {os_}->{ns_}")
        for i, j in rel:
            oe, ne = os_[i], ns_[j]
            if ne in ("u1", "u2"):
                require(oe == ne, f"(U) singleton {oe}->{ne}")
            elif ne == "b1":
                require(oe in ("b1", "i1"), f"b1 only from b1,i1: {oe}")
            elif ne == "b2":
                require(oe in ("b2", "i2"), f"b2 only from b2,i2: {oe}")
            elif ne in ("s1", "s2"):
                require(oe in (ne, "m0"), f"s only from self or m0: {oe}->{ne}")
            elif ne in ("j1", "j2"):
                require(oe not in ("s1", "s2"), f"no S->S chaining: {oe}->{ne}")
            elif ne == "mf":
                if oe == "m0":
                    require(
                        (os_, ns_) in (
                            (("u2", "i2", "m0", "i1", "u1"), ("u2", "mf", "u1")),
                            (("s2", "m0", "s1"), ("s2", "j2", "mf", "j1", "s1")),
                        ),
                        f"m0->mf only on fwd/bwd coin: {os_}->{ns_}",
                    )
                else:
                    require(oe in ("u1", "u2", "i1", "i2"), f"mf fresh from U: {oe}")

    # Verify all 11 Case A pairs, all 11 Case B pairs, and exact duality bijection
    names = {
        _ek("p0p", "p1p"): "s1", _ek("p0p", "p2p"): "s2",
        _ek("p1", "p12"): "u1", _ek("p2", "p12"): "u2",
        _ek("p1p", "p1"): "b1", _ek("p2p", "p2"): "b2",
        _ek("p0p", "p0"): "m0", _ek("p12p", "p12"): "mf",
        _ek("p0", "p1"): "i1", _ek("p0", "p2"): "i2",
        _ek("p1p", "p12p"): "j1", _ek("p2p", "p12p"): "j2",
    }
    etype = {"s1": "S", "s2": "S", "j1": "S", "j2": "S",
             "u1": "U", "u2": "U", "i1": "U", "i2": "U",
             "b1": "M", "b2": "M", "m0": "M", "mf": "M"}
    ren = lambda p: tuple(names[x] for x in p)
    used_rules: set = set()

    for (st, tr) in PAIRS_A:
        sb = (rhombus_strands("p0", "p2", "p12", "p1", st[2])
              + rhombus_strands("p0", "p1", "p1p", "p0p", st[0])
              + rhombus_strands("p2p", "p2", "p0", "p0p", st[1]))
        sa = (rhombus_strands("p2p", "p12p", "p1p", "p0p", tr[0])
              + rhombus_strands("p2p", "p2", "p12", "p12p", tr[1])
              + rhombus_strands("p1p", "p12p", "p12", "p1", tr[2]))
        pb, lb = trace_hex(sb)
        pa, la = trace_hex(sa)
        require(sorted(pb.keys()) == sorted(pa.keys()), "Case A same in-edges")
        for k in sorted(pb):
            os_, ns_ = ren(pb[k]), ren(pa[k])
            require(os_[-1] == ns_[-1], "Case A same out-edge")
            require((os_, ns_) in STRAND_RULES_A, f"missing rule {os_}->{ns_}")
            used_rules.add((os_, ns_))
            if (os_, ns_) == (("u2", "i2", "m0", "i1", "u1"), ("u2", "mf", "u1")):
                require((st, tr) == ((0, 0, 1), (0, 0, 0)), "bwd coin unique")
            if (os_, ns_) == (("s2", "m0", "s1"), ("s2", "j2", "mf", "j1", "s1")):
                require((st, tr) == ((1, 1, 1), (0, 1, 1)), "fwd coin unique")
        require((len(lb) == 1) == ((st, tr) == ((0, 0, 0), (0, 0, 0))), "destroyed loop unique")
        require((len(la) == 1) == ((st, tr) == ((1, 1, 1), (1, 1, 1))), "created loop unique")
        nb = {names[a]: names[b] for a, b in sb}
        na = {names[a]: names[b] for a, b in sa}
        prb = {names[b]: names[a] for a, b in sb}
        pra = {names[b]: names[a] for a, b in sa}
        require((etype[nb["b1"]], etype[na["b1"]]) != ("S", "U"), "Case A b1 no S->U")
        require((etype[prb["b2"]], etype[pra["b2"]]) != ("S", "U"), "Case A b2 no S->U")

        # Exact duality with Case B: complement bits AND swap (s1,s2) and (s1',s2')
        tr_b = (1 - st[1], 1 - st[0], 1 - st[2])
        st_b = (1 - tr[0], 1 - tr[2], 1 - tr[1])
        require((tr_b, st_b) in PAIRS_B, "dual pair in PAIRS_B")
        sbb = (rhombus_strands("p2", "p12", "p1", "p0", tr_b[2])
               + rhombus_strands("p0p", "p0", "p1", "p1p", tr_b[0])
               + rhombus_strands("p0p", "p2p", "p2", "p0", tr_b[1]))
        sab = (rhombus_strands("p0p", "p2p", "p12p", "p1p", st_b[0])
               + rhombus_strands("p2", "p12", "p12p", "p2p", st_b[1])
               + rhombus_strands("p12p", "p12", "p1", "p1p", st_b[2]))
        require(sorted((SWAP_12[names[a]], SWAP_12[names[b]]) for a, b in sb)
                == sorted((names[a], names[b]) for a, b in sbb), "Case A/B before duality")
        require(sorted((SWAP_12[names[a]], SWAP_12[names[b]]) for a, b in sa)
                == sorted((names[a], names[b]) for a, b in sab), "Case A/B after duality")
        # Also verify direct (1-s, 1-t) gives exact strand reversal!
        tr_r = (1 - st[0], 1 - st[1], 1 - st[2])
        sbr = (rhombus_strands("p2", "p12", "p1", "p0", tr_r[2])
               + rhombus_strands("p0p", "p0", "p1", "p1p", tr_r[0])
               + rhombus_strands("p0p", "p2p", "p2", "p0", tr_r[1]))
        require(sorted((names[b], names[a]) for a, b in sb)
                == sorted((names[a], names[b]) for a, b in sbr), "Case A/B complement reversal")
    require(len(used_rules) == len(STRAND_RULES_A), "all 15 strand rules exercised")

    # Verify F_k locality (for any choice of which 1 of the 3 edges is the sliding lozenge)
    for loz in (0, 1, 2):
        outs_star = [t for s, t in PAIRS_A if all(s[k] == 0 for k in (0, 1, 2) if k != loz)]
        require(outs_star == [(0, 0, 0), (0, 0, 0)], f"F_k star loz={loz}")
        outs_tri = [s for t, s in PAIRS_B if all(t[k] == 1 for k in (0, 1, 2) if k != loz)]
        require(outs_tri == [(1, 1, 1), (1, 1, 1)], f"F_k tri loz={loz}")

    # Verify upward-drag Case B: if s1=1 or s2=1, then st[0]=1 (p12' connected to p0') ALWAYS;
    # if s1=s2=top=0, then st=(1,0,0) is a valid outcome (prob eta(R)).
    for tr, st in PAIRS_B:
        if tr[0] == 1 or tr[1] == 1:
            require(st[0] == 1, f"upward drag Case B forced: {tr}->{st}")
    require(((0, 0, 0), (1, 0, 0)) in PAIRS_B, "upward drag Case B coin outcome")

    # Verify primal-walk 2-line invariant in Case A: (p1', p2') connected in star without
    # (p1', p2') directly open in triangle happens ONLY at (1,1,1) -> (0,1,1).
    detours = [(s, t) for s, t in PAIRS_A if s[0] == 1 and s[1] == 1 and t[0] == 0]
    require(detours == [((1, 1, 1), (0, 1, 1))], "primal-walk Case A unique p12 detour")
    print("[PASS] Section 3a: all 11+11 STT medial-loop, duality, F_k, walk, and drag tables")


class _Lcg:
    """Deterministic 64-bit integer LCG (no floats, no random module)."""

    def __init__(self, seed: int) -> None:
        self.state = seed & ((1 << 64) - 1)

    def next_int(self, bound: int) -> int:
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        return (self.state >> 16) % bound


def _pyth_vec(t: Fraction) -> tuple[Fraction, Fraction]:
    """Exact unit vector ((1-t^2)/(1+t^2), 2t/(1+t^2)) for t in (-1, 1)."""
    d = 1 + t * t
    return ((1 - t * t) / d, (2 * t) / d)


def _compose_monotone(buckets: list[list], rel: tuple[tuple[int, int], ...], n_new: int) -> list[list]:
    """Compose non-empty ordered origin-buckets along a monotone 1-step relation rel.

    For each old index i, buckets[i] is a non-empty list of origin items in order.
    On the first occurrence of i in rel we emit the full buckets[i]; on any later
    occurrence of i we emit [buckets[i][-1]]. Every output bucket is a subset of
    the union of its paired input buckets, and the concatenation remains monotone
    and surjective.
    """
    out: list[list] = [[] for _ in range(n_new)]
    seen: set[int] = set()
    for i, j in rel:
        b = buckets[i]
        if i not in seen:
            out[j].extend(b)
            seen.add(i)
        else:
            out[j].append(b[-1])
    return out


def _signed_area2(pts: list[tuple[Fraction, Fraction]]) -> Fraction:
    acc = Fraction(0)
    n = len(pts)
    for i in range(n):
        x1, y1 = pts[i]
        x2, y2 = pts[(i + 1) % n]
        acc += x1 * y2 - x2 * y1
    return acc


def _dist2(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> Fraction:
    dx, dy = a[0] - b[0], a[1] - b[1]
    return dx * dx + dy * dy


def check_zonogon_push_replay() -> None:
    """Section 3b: Exact-rational replay of explicit R_m on 60 non-periodic zonogons."""
    rng = _Lcg(20261224)
    # Pool of exact rational slopes t = tan(theta/2) in (-1, 1) (small denominators)
    wide_pool = [Fraction(k, 12) for k in range(-10, 11)]
    narrow_pool = [Fraction(k, 40) for k in range(-5, 6)]
    total_flips = 0
    total_surv_loops = 0
    total_created = 0
    total_destroyed = 0
    total_strands = 0

    for trial in range(60):
        pool = list(narrow_pool if trial % 3 == 0 else wide_pool)
        m_tracks = 4 + rng.next_int(5)  # 4..8 tracks
        chosen: list[Fraction] = []
        for _ in range(m_tracks):
            idx = rng.next_int(len(pool))
            chosen.append(pool.pop(idx))
        chosen.sort()
        vecs = [_pyth_vec(t) for t in chosen]
        for vx, vy in vecs:
            require(vx * vx + vy * vy == 1 and vx > 0, "exact unit vector with cos > 0")

        # Random zonogon tiling via adjacent swaps of (0, ..., m-1) -> (m-1, ..., 0)
        perm = list(range(m_tracks))
        rhombi = []
        while True:
            cands = [k for k in range(m_tracks - 1) if perm[k] < perm[k + 1]]
            if not cands:
                break
            k = cands[rng.next_int(len(cands))]
            i, j = perm[k], perm[k + 1]
            sm = 0
            for r in range(k):
                sm |= 1 << perm[r]
            rhombi.append((sm | (1 << i), sm, sm | (1 << i) | (1 << j), sm | (1 << j), i, j))
            perm[k], perm[k + 1] = j, i
        require(len(rhombi) == m_tracks * (m_tracks - 1) // 2, "zonogon rhombus count")

        pos_cache: dict[tuple[int, int], tuple[Fraction, Fraction]] = {}
        def pos(node: tuple[int, int]) -> tuple[Fraction, Fraction]:
            if node not in pos_cache:
                mask, lay = node
                x = Fraction(0)
                y = Fraction(lay - 1)
                for ii in range(m_tracks):
                    if (mask >> ii) & 1:
                        x += vecs[ii][0]
                        y += vecs[ii][1]
                pos_cache[node] = (x, y)
            return pos_cache[node]

        def epos(e: tuple) -> tuple[Fraction, Fraction]:
            a, b = pos(e[0]), pos(e[1])
            return ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)

        def is_primal(node: tuple[int, int]) -> bool:
            return (node[0].bit_count() + node[1]) % 2 == 0

        def make_rh(v0, v1, v2, v3, op: int) -> tuple:
            return (v0, v1, v2, v3, op) if is_primal(v0) else (v1, v2, v3, v0, op)

        state: dict = {}
        for idx, (p0, p1, p2, p12, _i, _j) in enumerate(rhombi):
            state[("top", idx)] = make_rh((p0, 1), (p2, 1), (p12, 1), (p1, 1), rng.next_int(2))
        sm = 0
        for ii in range(m_tracks):
            sn = sm | (1 << ii)
            state[("tr", sm, sn)] = make_rh((sm, 0), (sn, 0), (sn, 1), (sm, 1), rng.next_int(2))
            sm = sn

        def get_nxt() -> dict:
            nxt: dict = {}
            for key in sorted(state):
                p1, d1, p2, d2, op = state[key]
                for a, b in rhombus_strands(p1, d1, p2, d2, op):
                    nxt[a] = b
            return nxt

        nxt0 = get_nxt()
        vals0 = set(nxt0.values())
        ins0 = sorted(k for k in nxt0 if k not in vals0)
        outs0 = set(v for v in vals0 if v not in nxt0)

        # Each curve: (is_loop, seq0_or_None, seq_cur, buckets_cur)
        # For surviving curves, bucket items are (origin_index_in_seq0, origin_pos).
        # For created loops, bucket items are (0, birth_p12_pos).
        curves: dict[int, tuple] = {}
        used: set = set()
        cid = 0
        for s in ins0:
            cur = s; seq = [cur]
            while cur not in outs0:
                used.add(cur); cur = nxt0[cur]; seq.append(cur)
            bks = [[(idx, epos(e))] for idx, e in enumerate(seq)]
            curves[cid] = (False, list(seq), list(seq), bks)
            cid += 1
        for s in sorted(nxt0):
            if s not in used:
                cur = s; seq = []
                while cur not in used:
                    used.add(cur); seq.append(cur); cur = nxt0[cur]
                bks = [[(idx, epos(e))] for idx, e in enumerate(seq)]
                curves[cid] = (True, list(seq), list(seq), bks)
                cid += 1

        fwd_prev: dict[int, int] = {}  # p12 -> p0
        bwd_prev: dict[int, int] = {}  # p12 -> p0
        fwd_next: dict[int, int] = {}  # p0 -> p12
        bwd_next: dict[int, int] = {}  # p0 -> p12
        destroyed: list[tuple[list, int]] = []
        created_birth: dict[int, int] = {}
        all_verts = sorted({v for rh in rhombi for v in rh[:4]})

        def reach(prev_map: dict[int, int], p: int) -> list[int]:
            res = [p]
            while p in prev_map:
                p = prev_map[p]
                res.append(p)
            return res

        def e_kind(e: tuple) -> str:
            if e[0][1] == 1 and e[1][1] == 1:
                return "U"
            if e[0][1] == 0 and e[1][1] == 0:
                return "S"
            return "M"

        for idx, (p0, p1, p2, p12, _i, _j) in enumerate(rhombi):
            total_flips += 1
            r_top = state.pop(("top", idx))
            r_s1 = state.pop(("tr", p1, p0))
            r_s2 = state.pop(("tr", p0, p2))
            e_top, e_s1, e_s2 = r_top[4], r_s1[4], r_s2[4]
            p0_pr = is_primal((p0, 1))
            if p0_pr:
                st = (e_s1, e_s2, e_top)
                if e_s1 + e_s2 + e_top <= 1:
                    tr = (0, 0, 0)
                    if st == (0, 0, 1):
                        bwd_prev[p12] = p0; bwd_next[p0] = p12
                elif st == (1, 1, 0): tr = (1, 0, 0)
                elif st == (0, 1, 1): tr = (0, 1, 0)
                elif st == (1, 0, 1): tr = (0, 0, 1)
                else:
                    roll = rng.next_int(10)
                    tr = (0, 1, 1) if roll < 7 else ((1, 1, 0), (1, 0, 1), (1, 1, 1))[roll - 7]
                    if tr == (0, 1, 1):
                        fwd_prev[p12] = p0; fwd_next[p0] = p12
                f_bot, f_s1p, f_s2p = tr
            else:
                tr = (e_s1, e_s2, e_top)
                if tr == (0, 0, 0):
                    roll = rng.next_int(10)
                    st = (1, 0, 0) if roll < 7 else ((0, 1, 0), (0, 0, 1), (0, 0, 0))[roll - 7]
                    if st == (1, 0, 0):
                        fwd_prev[p12] = p0; fwd_next[p0] = p12
                elif tr == (1, 0, 0): st = (1, 0, 1)
                elif tr == (0, 1, 0): st = (1, 1, 0)
                elif tr == (0, 0, 1): st = (0, 1, 1)
                else:
                    st = (1, 1, 1)
                    if tr == (1, 1, 0):
                        bwd_prev[p12] = p0; bwd_next[p0] = p12
                f_bot, f_s1p, f_s2p = st

            r_bot = make_rh((p0, 0), (p2, 0), (p12, 0), (p1, 0), f_bot)
            r_s1p = make_rh((p2, 0), (p2, 1), (p12, 1), (p12, 0), f_s1p)
            r_s2p = make_rh((p1, 0), (p12, 0), (p12, 1), (p1, 1), f_s2p)
            state[("bot", idx)] = r_bot
            state[("tr", p1, p12)] = r_s2p
            state[("tr", p12, p2)] = r_s1p

            hnames = {
                _ek((p0, 0), (p1, 0)): "s1", _ek((p0, 0), (p2, 0)): "s2",
                _ek((p1, 1), (p12, 1)): "u1", _ek((p2, 1), (p12, 1)): "u2",
                _ek((p1, 0), (p1, 1)): "b1", _ek((p2, 0), (p2, 1)): "b2",
                _ek((p0, 0), (p0, 1)): "m0", _ek((p12, 0), (p12, 1)): "mf",
                _ek((p0, 1), (p1, 1)): "i1", _ek((p0, 1), (p2, 1)): "i2",
                _ek((p1, 0), (p12, 0)): "j1", _ek((p2, 0), (p12, 0)): "j2",
            }
            sb = rhombus_strands(*r_top) + rhombus_strands(*r_s1) + rhombus_strands(*r_s2)
            sa = rhombus_strands(*r_bot) + rhombus_strands(*r_s1p) + rhombus_strands(*r_s2p)
            pb, lb = trace_hex(sb)
            pa, la = trace_hex(sa)
            int_b = set(x for p in pb.values() for x in p[1:-1])

            if lb:
                lset = set(lb[0])
                found = [k for k in sorted(curves) if curves[k][0] and set(curves[k][2]) == lset]
                require(len(found) == 1, "unique destroyed loop")
                dk = found[0]
                require(dk not in created_birth, "created loop never destroyed")
                destroyed.append((curves.pop(dk)[1], p0))

            for k in sorted(curves):
                il, s0, sc, bks = curves[k]
                if not any(a in pb for a in sc):
                    continue
                if il:
                    # Rotate so sc[0] is not in int_b (out-edge wrap at end_i == 0 is handled below)
                    for rot in range(len(sc)):
                        if sc[rot] not in int_b:
                            sc = sc[rot:] + sc[:rot]
                            bks = bks[rot:] + bks[:rot]
                            break
                n = len(sc)
                new_sc: list = []
                new_bks: list = []
                # Copy bks so updated out-edge bucket is visible if an out-edge were revisited
                # (in fact out-edges of H are disjoint from in-edges of H!).
                cur_bks = list(bks)
                pi_ = 0
                while pi_ < n:
                    e = sc[pi_]
                    if e in pb:
                        po, pn = pb[e], pa[e]
                        on = tuple(hnames[x] for x in po)
                        nn = tuple(hnames[x] for x in pn)
                        if not p0_pr:
                            on = tuple(SWAP_12[x] for x in on)
                            nn = tuple(SWAP_12[x] for x in nn)
                        rel = STRAND_RULES_A[(on, nn)]
                        sub_b = [cur_bks[(pi_ + t) % n] for t in range(len(po))]
                        comp = _compose_monotone(sub_b, rel, len(pn))
                        new_sc.extend(pn[:-1])
                        new_bks.extend(comp[:-1])
                        end_i = (pi_ + len(po) - 1) % n
                        if end_i == 0 and il:
                            new_bks[0] = comp[-1]
                        else:
                            cur_bks[end_i] = comp[-1]
                        pi_ += len(po) - 1
                    else:
                        new_sc.append(e)
                        new_bks.append(cur_bks[pi_])
                        pi_ += 1
                curves[k] = (il, s0, new_sc, new_bks)

            if la:
                lp = list(la[0])
                bp = pos((p12, 1))
                curves[cid] = (True, None, lp, [[(0, bp)] for _ in lp])
                created_birth[cid] = p12
                cid += 1

            # Verify exact invariants (U), (M1), (M2), and (S) on all touched edges of H
            nxt_m = get_nxt()
            prv_m = {b: a for a, b in nxt_m.items()}
            touched = set(hnames.keys())
            for k in sorted(curves):
                _il, _s0, sc, bks = curves[k]
                for e, bk in zip(sc, bks):
                    if e not in touched:
                        continue
                    kd = e_kind(e)
                    if kd == "U":
                        require(len(bk) == 1 and bk[0][1] == epos(e), "inv (U)")
                    elif kd == "M":
                        pm = e[0][0]
                        t_l = e_kind(prv_m[e]) if e in prv_m else "U"
                        t_r = e_kind(nxt_m[e]) if e in nxt_m else "U"
                        if t_l == "S" and t_r == "S":
                            pts = [pos((q, 1)) for r in reach(fwd_prev, pm) for q in reach(bwd_prev, r)]
                        else:
                            pts = [pos((q, 1)) for q in reach(bwd_prev, pm)]
                        for _oi, op_ in bk:
                            require(any(_dist2(op_, qp) <= 4 for qp in pts), "inv (M1/M2)")
                    else:
                        # (S): for all of s1, s2, j1, j2, every x in B_m(e) is within dist 2
                        # of bf_m(p) for some vertex p with |e - p| <= 3 (and for j1, j2,
                        # p lies directly in {p0, p1, p2, p12}).
                        ep = epos(e)
                        pool_p = (p0, p1, p2, p12) if hnames[e] in ("j1", "j2") else all_verts
                        cands_p = [p for p in pool_p if _dist2(ep, pos((p, 1))) <= 9]
                        pts = [pos((q, 1)) for p in cands_p for r in reach(fwd_prev, p) for q in reach(bwd_prev, r)]
                        for _oi, op_ in bk:
                            require(any(_dist2(op_, qp) <= 4 for qp in pts), "inv (S) on s1/s2/j1/j2")

        # Compute certified arb upper bounds on L_fwd and L_bwd
        def max_chain_arb(nmap: dict[int, int]) -> arb:
            best = arb(0)
            for p in sorted(nmap):
                cur = p
                tot = arb(0)
                while cur in nmap:
                    nx = nmap[cur]
                    tot += arb_frac(_dist2(pos((cur, 1)), pos((nx, 1)))).sqrt()
                    cur = nx
                best = (best + tot + abs(best - tot)) / arb(2)
            return best

        lf = max_chain_arb(fwd_next)
        lb = max_chain_arb(bwd_next)
        bound = lf + lb + arb(5)

        for s0, _p0 in destroyed:
            total_destroyed += 1
            pts = [epos(e) for e in s0]
            for a in pts:
                for b in pts:
                    req_le(arb_frac(_dist2(a, b)).sqrt(), lb + arb(4), "destroyed loop diam <= Lb+4")

        for k in sorted(curves):
            il, s0, sc, bks = curves[k]
            if k in created_birth:
                total_created += 1
                pts = [epos(e) for e in sc]
                for a in pts:
                    for b in pts:
                        req_le(arb_frac(_dist2(a, b)).sqrt(), lf + arb(6), "created loop diam <= Lf+6")
            else:
                flat = [oi for bk in bks for oi, _ in bk]
                n0 = len(s0)
                require(all(len(bk) >= 1 for bk in bks), "non-empty buckets")
                require(set(flat) == set(range(n0)), "surjective onto seq0")
                if not il:
                    total_strands += 1
                    require(flat[0] == 0 and flat[-1] == n0 - 1, "strand endpoints")
                    require(all(0 <= flat[i + 1] - flat[i] <= 1 for i in range(len(flat) - 1)), "strand monotone")
                else:
                    total_surv_loops += 1
                    # Cyclic monotone of winding 1
                    steps = [(flat[(i + 1) % len(flat)] - flat[i]) % n0 for i in range(len(flat))]
                    require(all(st in (0, 1) for st in steps) and sum(steps) == n0, "loop cyclic monotone")
                    # Loop type (CW vs CCW) preserved via exact signed area
                    a0 = _signed_area2([epos(e) for e in s0])
                    a1 = _signed_area2([epos(e) for e in sc])
                    require(a0 != 0 and a1 != 0 and (a0 > 0) == (a1 > 0), "loop type preserved")
                for e, bk in zip(sc, bks):
                    ep = epos(e)
                    for _oi, op_ in bk:
                        req_le(arb_frac(_dist2(op_, ep)).sqrt(), bound, "|x-y| <= Lf+Lb+5")

    print(f"[PASS] Section 3b: 60 exact-rational zonogons ({total_flips} flips, "
          f"{total_strands} strands, {total_surv_loops} surviving loops, "
          f"{total_created} created, {total_destroyed} destroyed)")


def _odd_even_sort(arr: list[int]) -> list[int]:
    """Run exactly K rounds of odd-even transposition sort on an array of length K."""
    a = list(arr)
    k = len(a)
    for rnd in range(k):
        start = rnd % 2
        for i in range(start, k - 1, 2):
            if a[i] > a[i + 1]:
                a[i], a[i + 1] = a[i + 1], a[i]
    return a


def _all_perms(items: list[int]) -> list[list[int]]:
    if len(items) <= 1:
        return [list(items)]
    out: list[list[int]] = []
    for idx, x in enumerate(items):
        rest = items[:idx] + items[idx + 1:]
        for p in _all_perms(rest):
            out.append([x] + p)
    return out


def check_combinatorics() -> None:
    """Section 4: Cube-flip parity, odd-even sort, partial convexification, and flip count."""
    # 4a. Cube-flip parity, relative-order preservation, and (+1 a, -1 b) cell shift
    for k in (2, 4, 6, 8, 10):
        seq = [("b", i) for i in range(1, k + 1)] + [("a", i) for i in range(1, k + 1)]
        hist = [list(seq)]
        for t in range(2 * k):
            if t % 2 == 0:
                for i in range(1, 2 * k):
                    if seq[i - 1][0] == "a" and seq[i][0] == "b":
                        require(i % 2 == 0, f"even-t parity k={k} t={t} i={i}")
                # Check relative order of 'a' and 'b' preserved
                require([x[1] for x in seq if x[0] == "a"] == list(range(1, k + 1)), "a order")
                require([x[1] for x in seq if x[0] == "b"] == list(range(1, k + 1)), "b order")
            ns = list(seq)
            start = 2 if t % 2 == 0 else 3
            for i in range(start, 2 * k + 1, 2):
                if ns[i - 2][0] == "b" and ns[i - 1][0] == "a":
                    ns[i - 2], ns[i - 1] = ns[i - 1], ns[i - 2]
            seq = ns
            hist.append(list(seq))
        require(seq == [("a", i) for i in range(1, k + 1)] + [("b", i) for i in range(1, k + 1)],
                f"cube flipped at t=2K for k={k}")
        # Verify exact cell shift at every interior active 2j for even t -> t+2:
        # whenever t_{2j-1}, t_{2j}, t_{2j+1}, t_{2j+2} == (b, a, b, a) at even t,
        # t_1..t_{2j-1} (for x_{2i-1,2j-1}) loses t_{2j-1} and gains t_{2j}, and
        # t_1..t_{2j} (for x_{2i,2j}) loses t_{2j-1} and gains t_{2j+2}.
        for t in range(0, 2 * k, 2):
            s0, s2 = hist[t], hist[t + 2]
            for j in range(1, k):
                if [s0[2 * j - 2][0], s0[2 * j - 1][0], s0[2 * j][0], s0[2 * j + 1][0]] == ["b", "a", "b", "a"]:
                    pre0_odd = set(s0[:2 * j - 1])
                    pre2_odd = set(s2[:2 * j - 1])
                    require(pre0_odd - pre2_odd == {s0[2 * j - 2]}, "cell shift 2j-1 lost exact b")
                    require(pre2_odd - pre0_odd == {s0[2 * j - 1]}, "cell shift 2j-1 gained exact a")
                    pre0 = set(s0[:2 * j])
                    pre2 = set(s2[:2 * j])
                    require(pre0 - pre2 == {s0[2 * j - 2]}, "cell shift lost exact b")
                    require(pre2 - pre0 == {s0[2 * j + 1]}, "cell shift gained exact a")

    # 4b. Odd-even transposition sort: all 2^K binary strings (K=1..10), inductive
    # invariant of Section 8.2 (Stage 3), and all 6! permutations
    for k in range(1, 11):
        for mask in range(1 << k):
            arr = [(mask >> i) & 1 for i in range(k)]
            require(_odd_even_sort(arr) == sorted(arr), f"odd-even binary k={k}")
            q_init = [i for i in range(k - 1, -1, -1) if arr[i] == 1]
            cur = list(arr)
            for t in range(k + 1):
                pos = [i for i in range(k - 1, -1, -1) if cur[i] == 1]
                for j, pj in enumerate(pos):
                    if pj < k - 1 - j:
                        lb = q_init[j] + t - 1 - j
                        require(pj >= lb, "odd-even inv lb")
                        if pj == lb:
                            require(pj % 2 == t % 2, "odd-even inv parity")
                if t < k:
                    for i in range(t % 2, k - 1, 2):
                        if cur[i] > cur[i + 1]:
                            cur[i], cur[i + 1] = cur[i + 1], cur[i]
    for p in _all_perms([0, 1, 2, 3, 4, 5]):
        require(_odd_even_sort(p) == [0, 1, 2, 3, 4, 5], "odd-even perm 6")

    # 4c. Partial + full convexification (cyclic bubble-sort) and no-antipodal-swap check
    rng = _Lcg(7361)
    for trial in range(25):
        m = 4 + rng.next_int(6)  # 4..9 tracks
        # Distinct rational angles in [0, 1) representing [0, pi) (in units of pi),
        # grouped into 3 bins: [0, 1/3), [1/3, 2/3), [2/3, 1).
        pool = [Fraction(k, 30) for k in range(30)]
        angs: list[Fraction] = []
        for _ in range(m):
            angs.append(pool.pop(rng.next_int(len(pool))))
        # Build a cyclic sequence of length 2m with phi_j - phi_k < 1 (i.e. < pi) for j < k
        # by starting from sorted [angs, angs+1] and performing random reverse swaps
        # (removing rhombi of a valid zonogon, keeping phi_j - phi_k < 1)
        angs.sort()
        phi = list(angs) + [a + 1 for a in angs]
        # Track bin index of each lifted angle: floor(3 * phi)
        def get_phi(seq: list[Fraction], idx: int) -> Fraction:
            q_, r_ = divmod(idx, 2 * m)
            return seq[r_] + 2 * q_

        def set_swap(seq: list[Fraction], idx: int) -> None:
            r0 = idx % (2 * m)
            if r0 < 2 * m - 1:
                seq[r0], seq[r0 + 1] = seq[r0 + 1], seq[r0]
            else:
                # swap phi_{2m-1} and phi_{2m} = seq[0] + 2
                v0, v1 = seq[2 * m - 1], seq[0] + 2
                seq[2 * m - 1], seq[0] = v1, v0 - 2

        def inv_count(seq: list[Fraction]) -> int:
            cnt = 0
            for i in range(2 * m):
                vi = get_phi(seq, i)
                for j in range(i + 1, i + 2 * m):
                    if vi > get_phi(seq, j):
                        cnt += 1
            return cnt

        def bidx(v: Fraction) -> int:
            return (3 * v.numerator) // v.denominator

        # Start from a random permutation of distinct-bin-only and same-bin swaps
        # that leaves all phi_j - phi_k < 1 (simulate peeling rhombi from Z).
        for _ in range(m * (m - 1) // 2):
            cands = [i for i in range(2 * m)
                     if get_phi(phi, i) < get_phi(phi, i + 1)
                     and get_phi(phi, i + 1) - get_phi(phi, i) < 1]
            if not cands:
                break
            set_swap(phi, cands[rng.next_int(len(cands))])
        # Check invariant phi_j - phi_k < 1 for all j < k
        for i in range(2 * m):
            for j in range(i + 1, i + 2 * m):
                require(get_phi(phi, i) - get_phi(phi, j) < 1, "phi_i - phi_j < pi init")
        inv0 = inv_count(phi)
        # Phase 1: partial convexification (swap only distinct bins with phi_i > phi_{i+1})
        steps1 = 0
        while True:
            cands = [i for i in range(2 * m)
                     if get_phi(phi, i) > get_phi(phi, i + 1)
                     and bidx(get_phi(phi, i)) != bidx(get_phi(phi, i + 1))]
            if not cands:
                break
            i = cands[0]
            diff = get_phi(phi, i) - get_phi(phi, i + 1)
            require(0 < diff < 1, "non-degenerate partial swap")
            set_swap(phi, i)
            steps1 += 1
        # Bin indices must now be weakly increasing around the full cycle
        for i in range(2 * m):
            require(bidx(get_phi(phi, i)) <= bidx(get_phi(phi, i + 1)), "partial bins monotone")
        # Phase 2: same-bin swaps (pockets) to full convexification
        steps2 = 0
        while True:
            cands = [i for i in range(2 * m) if get_phi(phi, i) > get_phi(phi, i + 1)]
            if not cands:
                break
            i = cands[0]
            require(bidx(get_phi(phi, i)) == bidx(get_phi(phi, i + 1)), "pocket swap same bin")
            diff = get_phi(phi, i) - get_phi(phi, i + 1)
            require(0 < diff < 1, "non-degenerate pocket swap")
            set_swap(phi, i)
            steps2 += 1
        require(steps1 + steps2 == inv0 and inv_count(phi) == 0, "exact inversion drop")

    # 4c'. Proposition 4.2(2) with J_0 = 6 bins, eps_* = pi/6, phi_j - phi_k <= pi - 2*eps_*:
    # verify that Phase 1 never swaps two edges in the same bin modulo pi (antipodal bins).
    eps_star = Fraction(1, 6)
    cap_diff = Fraction(1) - 2 * eps_star
    for trial in range(25):
        m = 6 + rng.next_int(6)  # 6..11 tracks
        pool = [Fraction(k, 60) for k in range(60)]
        angs = [pool.pop(rng.next_int(len(pool))) for _ in range(m)]
        angs.sort()
        phi = list(angs) + [a + 1 for a in angs]
        for _ in range(m * (m - 1)):
            cands = [i for i in range(2 * m)
                     if get_phi(phi, i) < get_phi(phi, i + 1)
                     and get_phi(phi, i + 1) - get_phi(phi, i) <= cap_diff]
            if not cands:
                break
            set_swap(phi, cands[rng.next_int(len(cands))])
        for i in range(2 * m):
            for j in range(i + 1, i + 2 * m):
                require(get_phi(phi, i) - get_phi(phi, j) <= cap_diff, "phi_i - phi_j <= pi - 2*eps_*")
        while True:
            cands = [i for i in range(2 * m)
                     if get_phi(phi, i) > get_phi(phi, i + 1)
                     and (6 * get_phi(phi, i).numerator) // get_phi(phi, i).denominator
                     != (6 * get_phi(phi, i + 1).numerator) // get_phi(phi, i + 1).denominator]
            if not cands:
                break
            i = cands[0]
            vi, vj = get_phi(phi, i), get_phi(phi, i + 1)
            bi = (6 * vi.numerator) // vi.denominator
            bj = (6 * vj.numerator) // vj.denominator
            require(0 < vi - vj <= cap_diff, "partial swap <= pi - 2*eps_*")
            require(bi % 6 != bj % 6, "no antipodal same-bin swap")
            set_swap(phi, i)
        for i in range(2 * m):
            vi, vj = get_phi(phi, i), get_phi(phi, i + 1)
            require((6 * vi.numerator) // vi.denominator <= (6 * vj.numerator) // vj.denominator,
                    "6-bin partial monotone")

    # 4d. Standard-paving cube-flip bound: sum_{l=1}^M (l-1)*(l-2)/2 == C(M, 3),
    # 2*C(M, 3) <= M^3/3, and sum_{l=1}^M l*(l-1)/2 == C(M+1, 3)
    for m in range(1, 30):
        s_flips = sum(l * (l - 1) // 2 for l in range(1, m + 1))
        # Note: pushing track t_l in a zonogon of l tracks crosses at most C(l-1, 2) rhombi!
        s_exact = sum((l - 1) * (l - 2) // 2 for l in range(1, m + 1))
        c_m3 = m * (m - 1) * (m - 2) // 6
        require(s_exact == c_m3, f"sum C(l-1,2) == C(M,3) for M={m}")
        require(2 * c_m3 * 3 <= m ** 3, f"2*C(M,3) <= M^3/3 for M={m}")
        require(s_flips == (m + 1) * m * (m - 1) // 6, f"sum C(l,2) for M={m}")
    print("[PASS] Section 4: cube-flip parity, odd-even sort (K<=10, 6!), partial convexification, flip bound")


def check_exponent_hierarchy() -> None:
    """Section 5: Exact symbolic (all parameters in (0,1]^4) and rational exponent checks."""
    # Symbolic proof in Q: let c0, ci, xi, cr in (0, 1], and m = min(c0, xi * ci) in (0, min(c0, ci, xi)].
    # Define:
    #   rho    = c0 / 20                      <= 1/20
    #   mu     = 6 * rho = 3*c0 / 10          <= 3/10
    #   beta0  = (rho / 16) * m               <= rho/16 <= c0/320 <= 1/320
    #   eta1   = beta0 / 10                   <= 1/3200
    #   eta2   = beta0 / 20
    #   eta3   = beta0 / 40
    #   eta4   = (eta2 - eta3) * cr / 4       = beta0 * cr / 160 <= beta0 / 160
    #   eta5   = eta4 / 2                     = beta0 * cr / 320
    #   c_cube = eta5 / 2                     = beta0 * cr / 640 <= 1/204800
    #   kappa_K = c_cube / 10                 <= beta0 / 6400 <= rho / 102400
    F = Fraction
    rho_max = F(1, 20)
    beta0_max = rho_max / 16
    eta1_max = beta0_max / 10
    c_cube_max = beta0_max / 640
    # 1 - eta1 - 2*rho >= 1 - 1/3200 - 1/10 = 2879/3200 > 1/2
    one_m = 1 - eta1_max - 2 * rho_max
    require(one_m == F(2879, 3200) and one_m > F(1, 2), "1 - eta1 - 2*rho >= 2879/3200")
    # (1.a distinct): (1 - eta1 - 2*rho)*xi >= (2879/3200)*m > (1/320)*m >= (rho/16)*m = beta0
    require(one_m > beta0_max, "(1.a distinct) coeff")
    # (1.b curves): (1 - eta1 - 2*rho)*c0 - mu >= (2879/3200 - 3/10)*c0 > (1/320)*c0 >= beta0
    require(one_m - F(3, 10) > beta0_max, "(1.b curves) coeff")
    # (2. IIC TV): rho * ci >= rho * m = 16 * beta0 > beta0
    require(F(16) > F(1), "(2. IIC TV) coeff")
    # (2. RN + coins): mu - 4*rho - 2*kappa_K = 2*rho - 2*kappa_K >= (2 - 2/102400)*rho > rho/16 >= beta0
    require(F(2) - F(2, 102400) > F(1, 16), "(2. RN + coins) coeff")
    # (3.a F_k): rho - 2*kappa_K >= (1 - 2/102400)*rho > 0
    require(F(1) - F(2, 102400) > 0, "(3.a F_k) coeff")
    # Markov fail prob: beta0/2 - 2*eta1 = (3/10)*beta0 > (1/320)*beta0 >= eta5
    require(F(1, 2) - 2 * F(1, 10) > F(1, 320), "Markov fail prob coeff")
    # Nail displacement: beta0/2 > eta1 (1/2 > 1/10) and 1/3 > eta1_max
    require(F(1, 2) > F(1, 10) and F(1, 3) > eta1_max, "nail displacement coeff")
    # |Phi(v) - v|: mu = 6*rho >= 96*beta0 > eta1 and mu > kappa_K
    require(F(96) > F(1, 10) and F(96) > F(1, 6400), "Phi shift and bi-Lipschitz coeff")
    # Nail existence: (eta2 - eta3)*cr - 2*eta4 = 2*eta4 = 4*eta5 > eta5
    require(F(1, 40) - 2 * F(1, 160) == 4 * F(1, 320), "nail existence coeff")
    # Ordering of eta's: 1/10 > 1/20 > 1/40 > 1/160 > 1/320 > 1/640
    require(F(1, 10) > F(1, 20) > F(1, 40) > F(1, 160) > F(1, 320) > F(1, 640) > 0, "eta order")

    # Outer exponents in units of c_cube (with 0 < c_cube <= 1/204800):
    # alpha = c_cube/200, kappa = c_cube/20, gamma = c_cube/10
    a_r, k_r, g_r = F(1, 200), F(1, 20), F(1, 10)
    # kappa / (1 - gamma) <= (1/20) / (1 - c_cube_max/10) * c_cube < (1/10) * c_cube = kappa_K
    require(k_r / (1 - g_r * c_cube_max) < F(1, 10), "kappa/(1-gamma) < kappa_K")
    require(k_r > 2 * a_r, "kappa > 2*alpha")
    require(1 + a_r * c_cube_max < 2, "alpha*(1+alpha) < 2*alpha")
    # 1 - e_bad = kappa - 3*alpha = 7/200 * c_cube > 1/40 * c_cube
    require(k_r - 3 * a_r == F(7, 200) and F(7, 200) > F(1, 40), "e_bad margin")
    # 1 - e_batch = gamma - 2*alpha = 18/200 * c_cube > 1/40 * c_cube
    require(g_r - 2 * a_r == F(9, 100) and F(9, 100) > F(1, 40), "e_batch margin")
    # mb = max(alpha + gamma, 2*alpha) = 21/200 * c_cube
    mb_r = max(a_r + g_r, 2 * a_r)
    require(mb_r == F(21, 200), "mb coeff")
    # 1 - e_cube_disp = gamma + c_cube - gamma*c_cube - 3*mb >= (1/10 + 1 - c_cube_max/10 - 63/200)*c_cube > 1/2 * c_cube
    require(g_r + 1 - g_r * c_cube_max - 3 * mb_r > F(1, 2), "e_cube_disp margin")
    # -e_cube_prob = (1 - gamma)*c_cube - 3*mb >= (1 - c_cube_max/10 - 63/200)*c_cube > 1/2 * c_cube
    require(1 - g_r * c_cube_max - 3 * mb_r > F(1, 2), "e_cube_prob margin")
    # Choose c1 = c_cube / 40, small-loop upgrade D' = N^{1 - c2} with c2 = c1 * cr / 8 (cr in (0,1]):
    # # grid balls in Lambda_N is O((N/D')^2) = O(N^{2*c2});
    # fail prob per ball <= C*(D/D')^{cr} = C*N^{-(c1 - c2)*cr};
    # (c1 - c2)*cr - 2*c2 >= (7/8)*c1*cr - (2/8)*c1*cr = (5/8)*c1*cr = 5*c2 > c2!
    require(F(7, 8) - F(2, 8) == F(5, 8) and F(5, 8) > F(1, 8), "small-loop upgrade coeff")
    # d_CN rescaling: N = ceil(delta^{-2/(2 - c2)}), eps_0 = delta * D' ~ delta^{c2/(2 - c2)},
    # window delta * N >= delta^{-c2/(2 - c2)} = 1/eps_0, fail prob N^{-c2} <= delta^{2*c2/(2 - c2)} << eps_0!
    # Check 1 - (1 - c2)*2/(2 - c2) == c2/(2 - c2) and 2/(2 - c2) - 1 == c2/(2 - c2).
    # Set c = c2 / 4 < c2 / (2 - c2) (since 0 < c2 < 1 => 2 - c2 < 2 => c2/(2 - c2) > c2/2 > c2/4).
    # Also check: with c = c2/4, eps = delta^c satisfies delta * D' = O(delta^{c2/(2-c2)}) < eps,
    # 1/eps = delta^{-c} < delta^{-c2/(2-c2)} <= delta * N, and fail prob O(N^{-c2}) < eps!

    # Concrete exact-Fraction verification across extreme parameter tuples
    pts = (
        (F(1), F(1), F(1), F(1)),
        (F(1, 100), F(1, 2), F(1, 5), F(1, 10)),
        (F(1, 2), F(1, 1000), F(1, 2), F(1, 2)),
        (F(1, 2), F(1, 2), F(1, 1000), F(1, 2)),
        (F(1, 2), F(1, 2), F(1, 2), F(1, 1000)),
        (F(1, 10**20), F(1, 10**20), F(1, 10**20), F(1, 10**20)),
    )
    for c0, ci, xi, cr in pts:
        rho = c0 / 20
        mu = 6 * rho
        beta0 = (rho / 16) * min(c0, xi * ci)
        eta1, eta2, eta3 = beta0 / 10, beta0 / 20, beta0 / 40
        eta4 = (eta2 - eta3) * cr / 4
        eta5 = eta4 / 2
        cc = eta5 / 2
        kk = cc / 10
        require(0 < cc < eta5 < eta4 < eta3 < eta2 < eta1 < beta0 < rho < mu < 1, "order")
        require((1 - eta1 - 2 * rho) * xi > beta0, "1a dist")
        require((1 - eta1 - 2 * rho) * c0 - mu > beta0, "1b curves")
        require(rho * ci > beta0, "2 iic")
        require(mu - 4 * rho - 2 * kk > beta0, "2 rn")
        require(rho > 2 * kk, "3a fk")
        require((rho / 2) * c0 >= beta0 and (rho / 16) * xi * ci >= beta0, "3b/3c")
        require(beta0 / 2 - 2 * eta1 > eta5, "markov")
        require(beta0 / 2 > eta1 and F(1, 3) > eta1, "disp")
        require(mu > eta1 and mu > kk, "phi")
        require((eta2 - eta3) * cr - 2 * eta4 > eta5, "nails")
        require(2 * rho < 1 - eta1 and kk < eta5, "R < r_min and sigma")
        al, ka, ga = cc / 200, cc / 20, cc / 10
        require(ka / (1 - ga) < kk and ka > 2 * al and al * (1 + al) < 2 * al, "outer basic")
        c1 = cc / 40
        mb = max(al + ga, 2 * al)
        require(1 + 3 * al - ka < 1 - c1, "e_bad < 1 - c1")
        require(1 + 2 * al - ga < 1 - c1, "e_batch < 1 - c1")
        require(3 * mb + (1 - ga) * (1 - cc) < 1 - c1, "e_cube_disp < 1 - c1")
        require(3 * mb - (1 - ga) * cc < -c1, "e_cube_prob < -c1")
        c2 = c1 * cr / 8
        require((c1 - c2) * cr - 2 * c2 > c2, "small loop")
        exp_n = F(2) / (2 - c2)
        exp_eps = c2 / (2 - c2)
        require(1 - (1 - c2) * exp_n == exp_eps, "d_CN disp scaling")
        require(exp_n - 1 == exp_eps, "d_CN window scaling")
        require(c2 * exp_n > exp_eps, "d_CN prob scaling")
        c_fin = c2 / 4
        require(0 < c_fin < exp_eps, "final c < c2/(2-c2)")
    print("[PASS] Section 5: exact symbolic and rational exponent hierarchy (incl. 10^-20)")


def main() -> int:
    check_stt_algebra()
    check_certified_constants()
    check_medial_tables_and_stt_rules()
    check_zonogon_push_replay()
    check_combinatorics()
    check_exponent_hierarchy()
    print(f"ALL CHECKS PASSED: {CHECK_COUNT} require() checks verified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
