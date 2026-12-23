#!/usr/bin/env python3
"""Standalone exact symbolic and rational verifier for PC-8276.

Verifies every algebraic, symbolic, resonance, multiscale, Hamiltonian, and
quasilinear modified-energy identity used in proof.md using only the Python
standard library and SymPy (exact integer, rational, and symbolic arithmetic;
no floating-point arithmetic, no network access, no external files).
"""

from __future__ import annotations

import sys
from fractions import Fraction
import sympy as sp


def require(cond: bool, msg: str) -> None:
    """Raise RuntimeError if an exact verification condition fails."""
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def require_zero(expr: sp.Expr, msg: str) -> None:
    """Require a SymPy expression to simplify identically to zero."""
    val = sp.simplify(expr)
    if val != 0:
        val = sp.simplify(sp.factor(val, deep=True))
    if val != 0:
        val = sp.simplify(sp.powsimp(sp.expand(val)))
    if val != 0:
        raise RuntimeError(f"VERIFICATION FAILED: {msg} (got {val})")


def check_dispersion_and_resonances() -> None:
    """Section 1 & Section 3: dispersion, nondimensionalization, and resonances."""
    g, rho, sigma, k0, k, b, p, x, y, j = sp.symbols(
        "g rho sigma k0 k b p x y j", positive=True
    )
    om = sp.sqrt(k + b * k**3)
    omp = sp.diff(om, k)
    ompp = sp.diff(om, k, 2)

    require_zero(
        omp - (1 + 3 * b * k**2) / (2 * sp.sqrt(k + b * k**3)),
        "omega'(k) formula",
    )
    require_zero(
        ompp - (3 * b**2 * k**4 + 6 * b * k**2 - 1) / (4 * k**sp.Rational(3, 2) * (1 + b * k**2)**sp.Rational(3, 2)),
        "omega''(k) formula",
    )

    # Zero-dispersion Bond number beta_0 = 2/sqrt(3) - 1
    beta0 = 2 / sp.sqrt(3) - 1
    require_zero(3 * beta0**2 + 6 * beta0 - 1, "beta_0 solves 3 b^2 + 6 b - 1 = 0")
    # Exact check 0 < beta_0 < 1/2 (so k_c^2 = beta_0 / beta < 1/4 for all beta >= 2)
    require(Fraction(4, 3) > Fraction(1, 1), "beta_0 > 0")
    require(Fraction(4, 3) < Fraction(9, 4), "beta_0 < 1/2")
    # Also exact rational bracket 1547/10000 < beta_0 < 1548/10000
    require((Fraction(1547, 10000) + 1)**2 * 3 < 4, "beta_0 lower bound")
    require((Fraction(1548, 10000) + 1)**2 * 3 > 4, "beta_0 upper bound")

    # Dimensional dispersion and NLS coefficient scaling
    beta_dim = sigma * k0**2 / (rho * g)
    om_dim = sp.sqrt(g * k + (sigma / rho) * k**3)
    om0_dim = sp.sqrt(g * k0 * (1 + beta_dim))
    require_zero(om_dim.subs(k, k0) - om0_dim, "dimensional omega_0")
    require_zero(
        sp.diff(om_dim, k).subs(k, k0) - (1 + 3 * beta_dim) * om0_dim / (2 * (1 + beta_dim) * k0),
        "dimensional omega'(k_0)",
    )
    require_zero(
        sp.diff(om_dim, k, 2).subs(k, k0)
        - (3 * beta_dim**2 + 6 * beta_dim - 1) * om0_dim / (4 * (1 + beta_dim)**2 * k0**2),
        "dimensional omega''(k_0)",
    )
    nu_nd = -(8 + b + 2 * b**2) / (4 * sp.sqrt(1 + b) * (1 - 2 * b))
    nu_dim = -om0_dim * k0**2 * (8 + beta_dim + 2 * beta_dim**2) / (4 * (1 + beta_dim) * (1 - 2 * beta_dim))
    require_zero(
        sp.sqrt(g * k0) * k0**2 * nu_nd.subs(b, beta_dim) - nu_dim,
        "dimensional nu scaling",
    )

    # Harmonic resonance matrix M_j and determinant
    I = sp.I
    om0 = sp.sqrt(1 + b)
    Mj = sp.Matrix([[I * j * om0, -I * j], [-I * (1 + b * j**2), I * j * om0]])
    require_zero(Mj.det() - j * (j - 1) * (b * j - 1), "det M_j = j(j-1)(b j - 1)")
    require_zero(Mj.det() - (j * (1 + b * j**2) - j**2 * (1 + b)), "det M_j = om(j)^2 - j^2 om(1)^2")
    for jv in (2, 3, 4):
        require_zero(Mj.det().subs({j: jv, b: sp.Rational(1, jv)}), f"det M_{jv} vanishes at b=1/{jv}")

    # Decay resonance: (om(x) + om(1-x))^2 - om(1)^2 = 2 sqrt(p(1 + b(1-2p) + b^2 p^2)) - 3 b p
    require_zero(x + b * x**3 + (1 - x) + b * (1 - x)**3 - (1 + b) + 3 * b * x * (1 - x), "cubic sum identity")
    require_zero(
        (1 + b * x**2) * (1 + b * (1 - x)**2) - (1 + b * (1 - 2 * p) + b**2 * p**2).subs(p, x * (1 - x)),
        "radicand in terms of p = x(1-x)",
    )
    Q_poly = 4 * b**2 * p**2 - (9 * b**2 + 8 * b) * p + 4 * (1 + b)
    require_zero(
        4 * (1 + b * x**2) * (1 + b * (1 - x)**2) - 9 * b**2 * x * (1 - x) - Q_poly.subs(p, x * (1 - x)),
        "Q_beta(p) rationalization",
    )
    require_zero(Q_poly.subs(p, 0) - 4 * (1 + b), "Q_beta(0)")
    require_zero(Q_poly.subs(p, sp.Rational(1, 4)) - 2 * (2 - b) * (1 + b), "Q_beta(1/4)")
    Qp = sp.diff(Q_poly, p)
    require_zero(Qp - (8 * b**2 * p - 9 * b**2 - 8 * b), "Q_beta'(p)")
    require_zero(Qp.subs(p, sp.Rational(1, 4)) + b * (7 * b + 8), "Q_beta'(1/4)")
    disc = (9 * b**2 + 8 * b)**2 - 64 * b**2 * (1 + b)
    require_zero(disc - b**3 * (81 * b + 80), "Q_beta discriminant")
    p_star = (9 * b + 8 - sp.sqrt(b * (81 * b + 80))) / (8 * b)
    require_zero(Q_poly.subs(p, p_star), "Q_beta(p_*(b)) = 0")
    require_zero(p_star.subs(b, 2) - sp.Rational(1, 4), "p_*(2) = 1/4")
    # Also verify exact rationalization of (om(x) + om(1-x) - om(1)) denominator bound at b = 2, x = 1/2
    require_zero(2 * om.subs({k: sp.Rational(1, 2), b: 2}) - om.subs({k: 1, b: 2}), "2 om(1/2) = om(1) at b=2")
    # Explicit decay-root group velocity at b = 2: om'(1/2) = 5/(2 sqrt(3)) < 7/(2 sqrt(3)) = om'(1)
    require_zero(omp.subs({k: sp.Rational(1, 2), b: 2}) - 5 / (2 * sp.sqrt(3)), "om'(1/2) at b=2")
    require_zero(omp.subs({k: 1, b: 2}) - 7 / (2 * sp.sqrt(3)), "om'(1) at b=2")

    # Sum resonance: om(1+y)^2 - (om(1) + om(y))^2 = 3 b y (1+y) - 2 sqrt(y(1+b)(1 + b y^2))
    require_zero(
        (1 + y) + b * (1 + y)**3 - (1 + b) - (y + b * y**3) - 3 * b * y * (1 + y),
        "sum cubic identity",
    )
    S_poly = 9 * b**2 * y**3 + (14 * b**2 - 4 * b) * y**2 + 9 * b**2 * y - 4 * (1 + b)
    require_zero(
        9 * b**2 * y * (1 + y)**2 - 4 * (1 + b) * (1 + b * y**2) - S_poly,
        "S_beta(y) rationalization",
    )
    require_zero(S_poly.subs(y, 0) + 4 * (1 + b), "S_beta(0)")
    require_zero(S_poly.subs(y, 1) - 4 * (2 * b - 1) * (4 * b + 1), "S_beta(1)")
    # Exact check of S_beta(y) > 0 for y = 1 + 1/b (explicit upper bound on y_*(b) for all b > 0):
    # Actually test y = 1 + 1/b:
    S_up = sp.expand(b * S_poly.subs(y, 1 + 1 / b))
    # Every coefficient of b in b * S_beta(1 + 1/b) should be strictly positive!
    S_up_poly = sp.Poly(S_up, b)
    require(all(c > 0 for c in S_up_poly.all_coeffs()), f"S_beta(1+1/b) > 0 (got {S_up})")

    # Exact rational spot checks of Q_beta and S_beta at sample beta >= 2:
    # verify exact rational brackets separating 0 < y_* < x_* <= 1/2
    for bv in (sp.Integer(2), sp.Rational(5, 2), sp.Integer(3), sp.Integer(5), sp.Integer(10), sp.Integer(100)):
        # Bisect Q_beta(p) on [0, 1/4] and S_beta(y) on [0, 1/2] using exact Fraction arithmetic
        bf = Fraction(int(bv.p), int(bv.q))
        def qf(pf: Fraction) -> Fraction:
            return 4 * bf * bf * pf * pf - (9 * bf * bf + 8 * bf) * pf + 4 * (1 + bf)
        def sf(yf: Fraction) -> Fraction:
            return 9 * bf * bf * yf * (1 + yf)**2 - 4 * (1 + bf) * (1 + bf * yf * yf)
        if bf == 2:
            x_lo = Fraction(1, 2)
            x_hi = Fraction(1, 2)
        else:
            x_lo, x_hi = Fraction(0, 1), Fraction(1, 2)
            require(qf(x_lo * (1 - x_lo)) > 0 and qf(x_hi * (1 - x_hi)) < 0, f"Q bracket b={bf}")
            for _ in range(30):
                xm = (x_lo + x_hi) / 2
                if qf(xm * (1 - xm)) > 0:
                    x_lo = xm
                else:
                    x_hi = xm
        # Since S_beta(0) < 0 and S_beta(x_lo) > 0, y_* < x_lo <= x_*!
        require(sf(Fraction(0, 1)) < 0 and sf(x_lo) > 0, f"y_* < x_* at b={bf}")
        # Also verify om'(x)^2 < om'(1)^2 and om'(1-x)^2 < om'(1)^2 at x_lo (and x_hi)
        def omp2(kf: Fraction) -> Fraction:
            return (1 + 3 * bf * kf * kf)**2 / (4 * (kf + bf * kf**3))
        require(omp2(x_lo) < omp2(Fraction(1, 1)), f"om'(x_lo) < om'(1) at b={bf}")
        require(omp2(x_hi) < omp2(Fraction(1, 1)), f"om'(x_hi) < om'(1) at b={bf}")
        require(omp2(1 - x_lo) < omp2(Fraction(1, 1)), f"om'(1-x_lo) < om'(1) at b={bf}")

    print(f"[PASS] 1. Dispersion & resonances: b*S_beta(1+1/b) = {S_up}; Q_beta(1/4) = 2*(2-b)*(1+b); S_beta(1) = 4*(2*b-1)*(4*b+1)")


def check_nls_coefficient_and_holomorphic() -> None:
    """Section 2 & Section 4: Eulerian vs holomorphic nu(beta), curvature, zero mode, mass conservation."""
    I = sp.I
    b, om0, A = sp.symbols("b om0 A", positive=True)

    def add(p: dict, q: dict, s=1) -> dict:
        r = dict(p)
        for k, v in q.items():
            r[k] = sp.expand(r.get(k, 0) + s * v)
        return {k: v for k, v in r.items() if v != 0}

    def sc(p: dict, c) -> dict:
        return {k: sp.expand(c * v) for k, v in p.items() if sp.expand(c * v) != 0}

    def mul(p: dict, q: dict) -> dict:
        r: dict = {}
        for k1, v1 in p.items():
            for k2, v2 in q.items():
                r[k1 + k2] = r.get(k1 + k2, 0) + v1 * v2
        return {k: sp.expand(v) for k, v in r.items() if sp.expand(v) != 0}

    def dx(p: dict) -> dict:
        return {k: sp.expand(I * k * v) for k, v in p.items() if k != 0}

    def absD(p: dict) -> dict:
        return {k: sp.expand(abs(k) * v) for k, v in p.items() if k != 0}

    def G0(psi: dict) -> dict:
        return absD(psi)

    def G1(eta: dict, psi: dict) -> dict:
        return add(sc(dx(mul(eta, dx(psi))), -1), sc(absD(mul(eta, absD(psi))), -1))

    def G2(eta: dict, psi: dict) -> dict:
        e2 = mul(eta, eta)
        return add(
            add(sc(absD(mul(e2, dx(dx(psi)))), sp.Rational(1, 2)), sc(dx(dx(mul(e2, absD(psi)))), sp.Rational(1, 2))),
            absD(mul(eta, absD(mul(eta, absD(psi))))),
        )

    # Verify G0, G1, G2 on exact harmonic functions phi(x, y) = e^{i k x + |k| y}
    c1, c2 = sp.symbols("c1 c2")
    eta_t = {1: c1, -1: c1, 2: c2, -2: c2}
    for kv in (-2, -1, 1, 2, 3):
        ak = abs(kv)
        p0 = {kv: sp.Integer(1)}
        p1 = sc(mul(eta_t, p0), ak)
        p2 = sc(mul(mul(eta_t, eta_t), p0), sp.Rational(1, 2) * ak**2)
        ex0 = sc(p0, ak)
        ex1 = add(sc(p1, ak), sc(mul(dx(eta_t), p0), -I * kv))
        ex2 = add(sc(p2, ak), sc(mul(dx(eta_t), p1), -I * kv))
        require(len(add(G0(p0), ex0, -1)) == 0, f"G0 k={kv}")
        require(len(add(add(G0(p1), G1(eta_t, p0)), ex1, -1)) == 0, f"G1 k={kv}")
        require(len(add(add(add(G0(p2), G1(eta_t, p1)), G2(eta_t, p0)), ex2, -1)) == 0, f"G2 k={kv}")

    # Eulerian NLS coefficient for eta = eps (A e^{i theta} + Abar e^{-i theta})
    eta1 = {1: A, -1: A}
    psi1 = {1: -I * om0 * A, -1: I * om0 * A}
    rhs_e2 = G1(eta1, psi1)
    rhs_p2 = add(sc(mul(dx(psi1), dx(psi1)), -sp.Rational(1, 2)), sc(mul(absD(psi1), absD(psi1)), sp.Rational(1, 2)))
    require(len(rhs_e2) == 0, "Eulerian rhs_e2 == 0")
    require_zero(rhs_p2[2] + A**2 * om0**2, "Eulerian rhs_p2[2] = -A^2 om0^2")
    require_zero(rhs_p2.get(0, sp.Integer(0)), "Eulerian rhs_p2[0] = 0")

    e2s, p2s = sp.symbols("e2s p2s")
    sol2 = sp.solve(
        [-2 * I * om0 * e2s - 2 * p2s, -2 * I * om0 * p2s + (1 + 4 * b) * e2s - rhs_p2[2]],
        [e2s, p2s],
    )
    e2v = sp.simplify(sol2[e2s].subs(om0**2, 1 + b))
    p2v = sp.simplify(sol2[p2s].subs(om0**2, 1 + b))
    eta2 = {2: e2v, -2: sp.conjugate(e2v)}
    psi2 = {2: p2v, -2: sp.conjugate(p2v)}

    rhs_e3 = add(add(G1(eta1, psi2), G1(eta2, psi1)), G2(eta1, psi1))
    rhs_p3 = sc(mul(mul(dx(eta1), dx(eta1)), dx(dx(eta1))), -sp.Rational(3, 2) * b)
    rhs_p3 = add(rhs_p3, sc(mul(dx(psi1), dx(psi2)), -1))
    rhs_p3 = add(rhs_p3, mul(absD(psi1), add(add(absD(psi2), mul(dx(eta1), dx(psi1))), G1(eta1, psi1))))

    nu = sp.Symbol("nu")
    eq_solv = -I * om0 * (rhs_e3[1] - I * nu * A**3) + (rhs_p3[1] - om0 * nu * A**3)
    nu_eul = sp.simplify(sp.solve(eq_solv, nu)[0].subs(om0, sp.sqrt(1 + b)))
    nu_expected = -(8 + b + 2 * b**2) / (4 * sp.sqrt(1 + b) * (1 - 2 * b))
    require_zero(nu_eul - nu_expected, "Eulerian nu(beta)")
    require_zero(nu_expected.subs(b, 0) + 2, "nu(0) = -2")
    require_zero(sp.limit(nu_expected / sp.sqrt(1 + b), b, sp.oo) - sp.Rational(1, 4), "lim nu/om0 = 1/4")
    # Residue / simple pole at b = 1/2
    require_zero((8 + b + 2 * b**2).subs(b, sp.Rational(1, 2)) - 9, "numerator of nu at b=1/2 is 9")
    # Nonzero 2nd-harmonic resonant forcing at b = 1/2 and 3rd-harmonic at b = 1/3
    s2_half = sp.simplify((-2 * I * om0 * rhs_e2.get(2, 0) + 2 * rhs_p2[2]).subs(om0, sp.sqrt(1 + b)).subs(b, sp.Rational(1, 2)))
    require_zero(s2_half + 3 * A**2, "Eulerian 2nd-harmonic resonant forcing at b=1/2")
    s3_third = sp.simplify((-3 * I * om0 * rhs_e3.get(3, 0) + 3 * rhs_p3.get(3, 0)).subs(om0, sp.sqrt(1 + b)).subs(b, sp.Rational(1, 3)))
    require_zero(s3_third + sp.Rational(123, 2) * A**3, "Eulerian 3rd-harmonic resonant forcing at b=1/3")

    # Curvature identity in holomorphic coordinates
    xa, ya, xaa, yaa = sp.symbols("xa ya xaa yaa", real=True)
    Za = xa + I * ya
    bZa = xa - I * ya
    Zaa = xaa + I * yaa
    bZaa = xaa - I * yaa
    J = xa**2 + ya**2
    require_zero(
        (Zaa / Za - bZaa / bZa) / (2 * I) - (xa * yaa - ya * xaa) / J,
        "holomorphic curvature identity",
    )
    # h_1 = Z^{-1/2} - 1 curvature rewriting
    al = sp.Symbol("al")
    Uf = sp.Function("U")(al)
    bUf = sp.Function("bU")(al)
    Zf, bZf = 1 + Uf, 1 + bUf
    h1 = Zf**(-sp.Rational(1, 2)) - 1
    bh1 = bZf**(-sp.Rational(1, 2)) - 1
    kap_raw = sp.diff(Uf, al) * Zf**(-sp.Rational(3, 2)) * bZf**(-sp.Rational(1, 2)) - sp.diff(bUf, al) * Zf**(-sp.Rational(1, 2)) * bZf**(-sp.Rational(3, 2))
    kap_h1 = -2 * sp.diff(h1, al) + 2 * sp.diff(bh1, al) - 2 * (sp.diff(h1, al) * bh1 - h1 * sp.diff(bh1, al))
    require_zero(kap_raw - kap_h1, "curvature in terms of h_1 = Z^{-1/2} - 1")

    # Holomorphic NLS matrices M_1, N_1, S_1, V_1, L_1 and dispersion identity
    om0_b = sp.sqrt(1 + b)
    cg = (1 + 3 * b) / (2 * om0_b)
    om2 = (3 * b**2 + 6 * b - 1) / (4 * om0_b**3)
    M1 = sp.Matrix([[I * om0_b, -I], [-I * om0_b**2, I * om0_b]])
    N1 = sp.Matrix([[-cg, 1], [2 * b, -cg]])
    S1 = sp.Matrix([[0, 0], [I * b, 0]])
    V1 = sp.Matrix([1, om0_b])
    L1 = sp.Matrix([[om0_b, 1]])
    require_zero((M1 * V1)[0], "M1 V1 [0]")
    require_zero((M1 * V1)[1], "M1 V1 [1]")
    require_zero((L1 * M1)[0], "L1 M1 [0]")
    require_zero((L1 * M1)[1], "L1 M1 [1]")
    require_zero((L1 * N1 * V1)[0], "L1 N1 V1 = 0")
    u12_p = sp.Matrix([0, I * (cg - om0_b)])
    require_zero((M1 * u12_p + N1 * V1)[0], "M1 u12_p + N1 V1 [0]")
    require_zero((M1 * u12_p + N1 * V1)[1], "M1 u12_p + N1 V1 [1]")
    require_zero((L1 * (S1 * V1 + N1 * u12_p))[0] - 2 * om0_b * (I * om2 / 2), "NLS dispersion coefficient")

    # Holomorphic nu(beta) and exact (W_{2,2}, Q_{2,2}), (G_{0,3}, Q_{0,2})
    ep = sp.Symbol("ep", real=True)
    B = sp.Symbol("B", complex=True)
    bB = sp.conjugate(B)

    def conj_d(p: dict) -> dict:
        return {-k: sp.expand(sp.conjugate(v)) for k, v in p.items()}

    def P_d(p: dict) -> dict:
        return {k: v for k, v in p.items() if k < 0}

    def trunc(p: dict, deg: int = 3) -> dict:
        out = {}
        for k, v in p.items():
            s = sp.expand(v)
            val = sum(s.coeff(ep, jj) * ep**jj for jj in range(deg + 1))
            if val != 0:
                out[k] = sp.expand(val)
        return out

    def tmul(p: dict, q: dict) -> dict:
        return trunc(mul(p, q), 3)

    def hol_gk(W1: dict, Q1: dict, W2: dict, Q2: dict):
        W = add(sc(W1, ep), sc(W2, ep**2))
        Q = add(sc(Q1, ep), sc(Q2, ep**2))
        Wa, Waa, Qa = dx(W), dx(dx(W)), dx(Q)
        bWa, bQa = conj_d(Wa), conj_d(Qa)
        one = {0: sp.Integer(1)}
        invJ = tmul(add(add(one, Wa, -1), tmul(Wa, Wa)), add(add(one, bWa, -1), tmul(bWa, bWa)))
        F = P_d(tmul(add(Qa, bQa, -1), invJ))
        G = add(sc(tmul(F, add(one, Wa)), -1), Qa)
        f1 = add(add(one, sc(Wa, -sp.Rational(3, 2))), sc(tmul(Wa, Wa), sp.Rational(15, 8)))
        f2 = add(add(one, sc(bWa, -sp.Rational(1, 2))), sc(tmul(bWa, bWa), sp.Rational(3, 8)))
        kh = tmul(Waa, tmul(f1, f2))
        kap = add(kh, conj_d(kh), -1)
        K = add(
            add(sc(tmul(F, Qa), -1), sc(P_d(tmul(tmul(Qa, bQa), invJ)), -1)),
            add(sc(P_d(kap), -I * b), sc(Waa, I * b)),
        )
        def co(p: dict, d: int) -> dict:
            return {k: sp.expand(v).coeff(ep, d) for k, v in p.items() if sp.expand(v).coeff(ep, d) != 0}
        return co(G, 2), co(K, 2), co(G, 3), co(K, 3)

    W1 = {-1: B}
    Q1 = {-1: om0_b * B}
    G2h, K2h, _, _ = hol_gk(W1, Q1, {}, {})
    require(len(G2h) == 0, "Holomorphic G_{2,2} = 0")
    require_zero(K2h[-2] - (1 - b * sp.Rational(1, 2)) * B**2, "Holomorphic K_{2,2} = (1 - b/2) B^2")
    require_zero(K2h[-2].subs(b, sp.Rational(1, 2)) - sp.Rational(3, 4) * B**2, "K_{2,2} at b=1/2 = (3/4) B^2")
    w22 = I * (2 - b) * B**2 / (2 * (2 * b - 1))
    q22 = om0_b * w22
    M2 = sp.Matrix([[2 * I * om0_b, -2 * I], [-I * (1 + 4 * b), 2 * I * om0_b]])
    require_zero((M2 * sp.Matrix([w22, q22]))[0], "M2 U_{2,2} [0]")
    require_zero((M2 * sp.Matrix([w22, q22]))[1] - K2h[-2], "M2 U_{2,2} [1]")
    _, _, G3h, K3h = hol_gk(W1, Q1, {-2: w22}, {-2: q22})
    # Check G_{1,3} and K_{1,3} solvability: om0 G_{1,3} + K_{1,3} = -2 om0 * (i nu / 4) |B|^2 B
    require_zero(
        om0_b * G3h.get(-1, 0) + K3h.get(-1, 0) + 2 * om0_b * (I * nu_expected / 4) * B**2 * bB,
        "Holomorphic NLS solvability matches Eulerian nu(beta)",
    )
    # Also verify G_{1,3} and K_{1,3} explicitly (used in proof.md Eq. (4.6))
    g13_s = sp.factor(sp.simplify(G3h.get(-1, 0) / (B**2 * bB)))
    k13_s = sp.factor(sp.simplify(K3h.get(-1, 0) / (B**2 * bB)))
    require_zero(g13_s, "Holomorphic G_{1,3} = 0")
    require_zero(
        k13_s + I * (2 * b**2 + b + 8) / (8 * (2 * b - 1)),
        "Holomorphic K_{1,3} formula",
    )

    # Zero-mode G_{0,3}, Q_{0,2}, and exact mass-conservation identity
    Bs, bBs, BXs, bBXs = sp.symbols("Bs bBs BXs bBXs")
    prod1 = (-I * om0_b * Bs) * bBXs + (cg * BXs) * (I * bBs)
    cprod1 = (I * om0_b * bBs) * BXs + (cg * bBXs) * (-I * Bs)
    require_zero(prod1 - cprod1 - I * (cg - om0_b) * (Bs * bBXs + BXs * bBs), "G_{0,3} formula")
    require_zero(-I * cg * (Bs * bBXs + BXs * bBs) + (prod1 - cprod1) + I * om0_b * (Bs * bBXs + BXs * bBs), "Q_{0,2,X} formula")

    f1r, f2r, Xar, Yar = sp.symbols("f1r f2r Xar Yar", real=True)
    V1r = -f1r * (1 + Xar) + f2r * Yar
    V2r = -f1r * Yar - f2r * (1 + Xar)
    require_zero(V2r * (1 + Xar) - Yar * V1r + f2r * ((1 + Xar)**2 + Yar**2), "exact mass-conservation identity")

    # Also verify exact symbolic holomorphic-to-Zakharov quadratic identity for ALL 0 < k1 < k2
    k1s, ds, gs = sp.symbols("k1s ds gs", positive=True)
    def sgn_m(m: sp.Expr) -> int:
        me = sp.expand(m)
        if me == 0:
            return 0
        ck = me.coeff(k1s)
        cd = me.coeff(ds)
        if ck >= 0 and cd >= 0 and (ck > 0 or cd > 0):
            return 1
        if ck <= 0 and cd <= 0 and (ck < 0 or cd < 0):
            return -1
        raise RuntimeError(f"Ambiguous mode sign: {me}")

    def sadd(p: dict, q: dict, s=1) -> dict:
        r = dict(p)
        for kk, v in q.items():
            ke = sp.expand(kk)
            r[ke] = sp.expand(r.get(ke, 0) + s * v)
        return {kk: v for kk, v in r.items() if v != 0}

    def smul(p: dict, q: dict) -> dict:
        r: dict = {}
        for m1, v1 in p.items():
            for m2, v2 in q.items():
                mm = sp.expand(m1 + m2)
                r[mm] = r.get(mm, 0) + v1 * v2
        return {kk: sp.expand(v) for kk, v in r.items() if sp.expand(v) != 0}

    def sconj(p: dict) -> dict:
        return {sp.expand(-kk): sp.expand(sp.conjugate(v)) for kk, v in p.items()}

    def sre(p: dict) -> dict:
        return sc(sadd(p, sconj(p)), sp.Rational(1, 2))

    def sim(p: dict) -> dict:
        return sc(sadd(p, sconj(p), -1), -I * sp.Rational(1, 2))

    def sabsD(p: dict) -> dict:
        return {kk: sp.expand(sgn_m(kk) * kk * v) for kk, v in p.items() if kk != 0}

    def sP(p: dict) -> dict:
        return {kk: v for kk, v in p.items() if sgn_m(kk) < 0}

    w1, w2, q1, q2 = sp.symbols("w1 w2 q1 q2", complex=True)
    W = {-k1s: w1, sp.expand(-(k1s + ds)): w2}
    Q = {-k1s: q1, sp.expand(-(k1s + ds)): q2}
    Wa, Waa, Qa = dx(W), dx(dx(W)), dx(Q)
    bWa, bQa = sconj(Wa), sconj(Qa)
    Wt1 = sc(Qa, -1)
    Qt1 = sadd(sc(W, I * gs), sc(Waa, -I * b))
    Wt2 = sP(sadd(smul(Qa, bWa), smul(bQa, Wa), -1))
    kap2_h = smul(Waa, sadd(sc(Wa, -sp.Rational(3, 2)), sc(bWa, -sp.Rational(1, 2))))
    Qt2 = sadd(sadd(sc(smul(Qa, Qa), -1), sc(sP(smul(Qa, bQa)), -1)), sc(sP(sadd(kap2_h, sconj(kap2_h), -1)), -I * b))
    e1, p1 = sim(W), sre(Q)
    e2p = sc(smul(sre(W), sim(Wa)), -1)
    p2p = sc(smul(sre(W), sre(Qa)), -1)
    et2 = sadd(sim(Wt2), sadd(smul(sre(Wt1), sim(Wa)), smul(sre(W), sim(dx(Wt1)))), -1)
    pt2 = sadd(sre(Qt2), sadd(smul(sre(Wt1), sre(Qa)), smul(sre(W), sre(dx(Qt1)))), -1)
    ze2 = sadd(sabsD(p2p), sadd(dx(smul(e1, dx(p1))), sabsD(smul(e1, sabsD(p1)))), -1)
    zp2 = sadd(
        sadd(sc(e2p, -gs), sc(dx(dx(e2p)), b)),
        sadd(sc(smul(dx(p1), dx(p1)), -sp.Rational(1, 2)), sc(smul(sabsD(p1), sabsD(p1)), sp.Rational(1, 2))),
    )
    for kk, v in sadd(et2, ze2, -1).items():
        if kk != 0:
            require_zero(v, f"eta_* quadratic identity at mode {kk}")
    for kk, v in sadd(pt2, zp2, -1).items():
        if kk != 0:
            require_zero(v, f"psi_* quadratic identity at mode {kk}")

    # Verify K_{0,2} = -P[|B_1|^2] and Im(W_{0,2}) + (Y_1 X_{1,a})_0 = 0 at mode -ds as ds -> 0
    K02 = sp.simplify(Qt2[-ds].subs({q1: om0_b * w1, q2: om0_b * w2, k1s: 1, ds: 0}))
    require_zero(K02 + w2 * sp.conjugate(w1), "K_{0,2} = -P[|B_1|^2]")
    YXa = sp.simplify(smul(sim(W), sre(Wa))[-ds].subs({k1s: 1, ds: 0}))
    require_zero(I * K02 / (2 * I) + YXa, "Im(W_{0,2}) + (Y_1 X_{1,a})_0 = 0")

    print(f"[PASS] 2. NLS coeff & holomorphic-Zakharov: nu = {sp.factor(nu_eul)}; G13/(|B|^2 B) = {g13_s}; K13/(|B|^2 B) = {k13_s}")


def check_exact_multiscale_ansatz_order4() -> None:
    """Section 4: exact Gaussian-rational check of the full O(eps^4) multiscale ansatz.

    Uses beta = 5/4 (om0 = 3/2, in (0,2)), beta = 21/100 (om0 = 11/10, in (0,1/2)),
    and beta = 3 (om0 = 2, in [2,inf)) so all arithmetic lies in Q(i) (exact Fractions!).
    """
    class Qi:
        __slots__ = ("re", "im")
        def __init__(self, re: Fraction, im: Fraction = Fraction(0)) -> None:
            self.re = re
            self.im = im
        def __add__(self, o: "Qi") -> "Qi":
            return Qi(self.re + o.re, self.im + o.im)
        def __sub__(self, o: "Qi") -> "Qi":
            return Qi(self.re - o.re, self.im - o.im)
        def __neg__(self) -> "Qi":
            return Qi(-self.re, -self.im)
        def __mul__(self, o: "Qi") -> "Qi":
            return Qi(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
        def __truediv__(self, o: "Qi") -> "Qi":
            d = o.re * o.re + o.im * o.im
            return Qi((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)
        def conj(self) -> "Qi":
            return Qi(self.re, -self.im)
        def is_zero(self) -> bool:
            return self.re == 0 and self.im == 0

    Z0 = Qi(Fraction(0))
    ONE = Qi(Fraction(1))
    II = Qi(Fraction(0), Fraction(1))
    HALF = Qi(Fraction(1, 2))
    MAXM = 4

    # A Fourier polynomial in X is dict[int, Qi]
    def fadd(a: dict, c: dict, s: Qi = ONE) -> dict:
        r = dict(a)
        for k, v in c.items():
            nv = r.get(k, Z0) + s * v
            if nv.is_zero():
                r.pop(k, None)
            else:
                r[k] = nv
        return r

    def fsc(a: dict, c: Qi) -> dict:
        if c.is_zero():
            return {}
        return {k: c * v for k, v in a.items() if not (c * v).is_zero()}

    def fmul(a: dict, c: dict) -> dict:
        r: dict = {}
        for k1, v1 in a.items():
            for k2, v2 in c.items():
                kk = k1 + k2
                r[kk] = r.get(kk, Z0) + v1 * v2
        return {k: v for k, v in r.items() if not v.is_zero()}

    def fconj(a: dict) -> dict:
        return {-k: v.conj() for k, v in a.items()}

    def fdX(a: dict, m: int = 1) -> dict:
        r = {}
        for k, v in a.items():
            if k == 0:
                continue
            fac = ONE
            ik = Qi(Fraction(0), Fraction(k))
            for _ in range(m):
                fac = fac * ik
            r[k] = fac * v
        return r

    def fPX(a: dict) -> dict:
        r = {}
        for k, v in a.items():
            if k < 0:
                r[k] = v
            elif k == 0:
                r[k] = HALF * v
        return r

    def run_case(bf: Fraction, om0f: Fraction, b2_on: bool) -> dict:
        require(om0f * om0f == 1 + bf, "om0^2 = 1 + beta")
        bv = Qi(bf)
        om0v = Qi(om0f)
        cgv = Qi((1 + 3 * bf) / (2 * om0f))
        om2v = Qi((3 * bf * bf + 6 * bf - 1) / (4 * om0f**3))
        nuv = Qi((2 * bf * bf + bf + 8) / (4 * om0f * (2 * bf - 1)))

        # Series: dict[(m, j), dict[int, Qi]]
        def sadd(a: dict, c: dict, s: Qi = ONE) -> dict:
            r = {kk: dict(v) for kk, v in a.items()}
            for kk, v in c.items():
                if kk[0] <= MAXM:
                    nv = fadd(r.get(kk, {}), v, s)
                    if nv:
                        r[kk] = nv
                    else:
                        r.pop(kk, None)
            return r

        def smul(a: dict, c: dict) -> dict:
            r: dict = {}
            for (m1, j1), v1 in a.items():
                for (m2, j2), v2 in c.items():
                    if m1 + m2 <= MAXM:
                        kk = (m1 + m2, j1 + j2)
                        nv = fadd(r.get(kk, {}), fmul(v1, v2))
                        if nv:
                            r[kk] = nv
                        else:
                            r.pop(kk, None)
            return r

        def sconj(a: dict) -> dict:
            return {(m, -j): fconj(v) for (m, j), v in a.items()}

        def sda(a: dict) -> dict:
            r: dict = {}
            for (m, j), v in a.items():
                if j != 0:
                    r[(m, j)] = fadd(r.get((m, j), {}), fsc(v, Qi(Fraction(0), Fraction(-j))))
                if m + 1 <= MAXM:
                    dv = fdX(v, 1)
                    if dv:
                        r[(m + 1, j)] = fadd(r.get((m + 1, j), {}), dv)
            return {kk: v for kk, v in r.items() if v}

        def sP(a: dict) -> dict:
            r = {}
            for (m, j), v in a.items():
                if j > 0:
                    r[(m, j)] = dict(v)
                elif j == 0:
                    pv = fPX(v)
                    if pv:
                        r[(m, 0)] = pv
            return r

        def spow1p(a: dict, alpha: Fraction) -> dict:
            one = {(0, 0): {0: ONE}}
            res = dict(one)
            cur = dict(one)
            cf = Fraction(1)
            for pi in range(1, MAXM + 1):
                cf = cf * (alpha - pi + 1) / pi
                cur = smul(cur, a)
                res = sadd(res, cur, Qi(cf))
            return res

        def compute_GK(W: dict, Q: dict):
            Wa = sda(W)
            Waa = sda(Wa)
            Qa = sda(Q)
            bWa = sconj(Wa)
            bQa = sconj(Qa)
            one = {(0, 0): {0: ONE}}
            invJ = smul(spow1p(Wa, Fraction(-1)), spow1p(bWa, Fraction(-1)))
            F = sP(smul(sadd(Qa, bQa, -ONE), invJ))
            V = sadd({}, smul(F, sadd(one, Wa)), -ONE)
            G = sadd(Qa, V)
            kh = smul(Waa, smul(spow1p(Wa, Fraction(-3, 2)), spow1p(bWa, Fraction(-1, 2))))
            kap = sadd(kh, sconj(kh), -ONE)
            K = sadd(
                sadd(sadd({}, smul(F, Qa), -ONE), sP(smul(smul(Qa, bQa), invJ)), -ONE),
                sadd(sP(kap), Waa, -ONE),
                -II * bv,
            )
            return G, K, V

        def solve_Mj(j: int, r1: dict, r2: dict):
            a11 = II * Qi(Fraction(j)) * om0v
            a12 = -II * Qi(Fraction(j))
            a21 = -II * Qi(1 + bf * j * j)
            a22 = a11
            det = a11 * a22 - a12 * a21
            require(not det.is_zero(), f"det M_{j} != 0")
            w = fadd(fsc(r1, a22 / det), fsc(r2, -a12 / det))
            q = fadd(fsc(r1, -a21 / det), fsc(r2, a11 / det))
            return w, q

        def Nj_app(j: int, w: dict, q: dict):
            return fadd(fsc(fdX(w), -cgv), fdX(q)), fadd(fsc(fdX(w), Qi(2 * bf * j)), fsc(fdX(q), -cgv))

        # Generic asymmetric 2-mode B1 and B2 in Q(i)
        B1 = {1: Qi(Fraction(1), Fraction(1, 2)), 2: Qi(Fraction(-1, 3), Fraction(1, 4))}
        B1_sq = fmul(B1, fconj(B1))
        B1_T = fadd(fsc(fdX(B1, 2), -II * HALF * om2v), fsc(fmul(B1_sq, B1), -II * Qi(Fraction(1, 4)) * nuv))
        B2 = {1: Qi(Fraction(2, 5), Fraction(-1, 5)), -1: Qi(Fraction(1, 7), Fraction(3, 7))} if b2_on else {}

        W: dict = {(1, 1): B1}
        Q: dict = {(1, 1): fsc(B1, om0v)}
        G, K, _ = compute_GK(W, Q)
        require(not G.get((2, 0), {}), "G_{0,2} = 0")
        W[(2, 0)] = fsc(K[(2, 0)], II)
        require(not fadd(W[(2, 0)], fsc(fPX(B1_sq), II)), "W_{0,2} = -i P_X(|B_1|^2)")
        W[(2, 1)] = B2
        Q[(2, 1)] = fadd(fsc(B2, om0v), fsc(fdX(B1), II * (cgv - om0v)))
        W[(2, 2)], Q[(2, 2)] = solve_Mj(2, G.get((2, 2), {}), K.get((2, 2), {}))

        G, K, _ = compute_GK(W, Q)
        Q[(2, 0)] = fsc(fPX(B1_sq), -II * om0v)
        require(not fadd(fadd(fsc(fdX(W[(2, 0)]), -cgv), fdX(Q[(2, 0)])), G.get((3, 0), {}), -ONE), "m=3, j=0 eq1")
        W[(3, 0)] = fsc(fadd(K.get((3, 0), {}), fsc(fdX(Q[(2, 0)]), cgv)), II)

        n1, n2 = Nj_app(1, W[(2, 1)], Q[(2, 1)])
        r13 = fadd(fadd(G.get((3, 1), {}), n1, -ONE), B1_T, -ONE)
        r23 = fadd(fadd(fadd(K.get((3, 1), {}), n2, -ONE), fsc(fdX(W[(1, 1)], 2), II * bv), -ONE), fsc(B1_T, om0v), -ONE)
        require(not fadd(fsc(r13, om0v), r23), "m=3, j=1 NLS solvability")
        W[(3, 1)] = {}
        Q[(3, 1)] = fsc(r13, II)

        n1, n2 = Nj_app(2, W[(2, 2)], Q[(2, 2)])
        W[(3, 2)], Q[(3, 2)] = solve_Mj(2, fadd(G.get((3, 2), {}), n1, -ONE), fadd(K.get((3, 2), {}), n2, -ONE))
        W[(3, 3)], Q[(3, 3)] = solve_Mj(3, G.get((3, 3), {}), K.get((3, 3), {}))

        G, K, V = compute_GK(W, Q)
        YW = sadd({}, sadd(W, sconj(W), -ONE), -II * HALF)
        XWa = sadd({}, sadd(sda(W), sconj(sda(W))), HALF)
        V1 = sadd({}, sadd(V, sconj(V)), HALF)
        YXa = smul(YW, XWa)
        YV1 = smul(YW, V1)
        M2_0 = fadd(YW.get((2, 0), {}), YXa.get((2, 0), {}))
        require(not M2_0, "M_{2,0} = 0 identically")
        M3_0 = fadd(YW.get((3, 0), {}), YXa.get((3, 0), {}))
        Q[(3, 0)] = fsc(fPX(fadd(YV1.get((3, 0), {}), fsc(M3_0, cgv))), Qi(Fraction(0), Fraction(2)))
        B1_sq_T = fadd(fmul(B1_T, fconj(B1)), fmul(B1, fconj(B1_T)))
        W20_T = fsc(fPX(B1_sq_T), -II)
        Q20_T = fsc(fPX(B1_sq_T), -II * om0v)
        err_g04 = fadd(fadd(fadd(fsc(fdX(W[(3, 0)]), -cgv), fdX(Q[(3, 0)])), W20_T), G.get((4, 0), {}), -ONE)
        require(not err_g04, f"m=4, j=0 eq1 exact (beta={bf})")

        # Check j=1, m=4 solvability and solve for B2_T and U_{1,4}, U_{2,4}, U_{3,4}, U_{4,4}, W_{0,4}
        n1, n2 = Nj_app(1, W[(3, 1)], Q[(3, 1)])
        Q21_pT = fsc(fdX(B1_T), II * (cgv - om0v))
        solv4 = fadd(
            fsc(fadd(G.get((4, 1), {}), n1, -ONE), om0v),
            fadd(fadd(fadd(K.get((4, 1), {}), n2, -ONE), fsc(fdX(W[(2, 1)], 2), II * bv), -ONE), Q21_pT, -ONE),
        )
        B2_T = fsc(solv4, ONE / (Qi(Fraction(2)) * om0v))
        lin_B2 = fadd(
            fsc(fdX(B2, 2), II * HALF * om2v),
            fsc(fadd(fsc(fmul(B1_sq, B2), Qi(Fraction(2))), fmul(fmul(B1, B1), fconj(B2))), II * Qi(Fraction(1, 4)) * nuv),
        )
        S4 = fadd(B2_T, lin_B2)

        r14 = fadd(fadd(G.get((4, 1), {}), n1, -ONE), B2_T, -ONE)
        W[(4, 1)] = {}
        Q[(4, 1)] = fsc(r14, II)
        c22 = II * Qi((2 - bf) / (2 * (2 * bf - 1)))
        W22_T = fsc(fmul(B1, B1_T), Qi(Fraction(2)) * c22)
        Q22_T = fsc(W22_T, om0v)
        n1, n2 = Nj_app(2, W[(3, 2)], Q[(3, 2)])
        W[(4, 2)], Q[(4, 2)] = solve_Mj(
            2,
            fadd(fadd(G.get((4, 2), {}), n1, -ONE), W22_T, -ONE),
            fadd(fadd(fadd(K.get((4, 2), {}), n2, -ONE), fsc(fdX(W[(2, 2)], 2), II * bv), -ONE), Q22_T, -ONE),
        )
        n1, n2 = Nj_app(3, W[(3, 3)], Q[(3, 3)])
        W[(4, 3)], Q[(4, 3)] = solve_Mj(3, fadd(G.get((4, 3), {}), n1, -ONE), fadd(K.get((4, 3), {}), n2, -ONE))
        W[(4, 4)], Q[(4, 4)] = solve_Mj(4, G.get((4, 4), {}), K.get((4, 4), {}))
        W[(4, 0)] = fsc(
            fadd(fadd(fadd(K.get((4, 0), {}), fsc(fdX(Q[(3, 0)]), cgv)), Q20_T, -ONE), fsc(fdX(W[(2, 0)], 2), II * bv), -ONE),
            II,
        )

        # Recompute G, K on the COMPLETE (W, Q) and verify ALL residuals for m <= 4, all j vanish!
        Gf, Kf, _ = compute_GK(W, Q)
        WT = {(1, 1): B1_T, (2, 0): W20_T, (2, 1): B2_T, (2, 2): W22_T}
        QT = {(1, 1): fsc(B1_T, om0v), (2, 0): Q20_T, (2, 1): fadd(fsc(B2_T, om0v), Q21_pT), (2, 2): Q22_T}
        all_keys = set(W) | set(Q) | set(Gf) | set(Kf) | {(m, j) for m in range(1, 5) for j in range(0, m + 1)}
        for (m, j) in all_keys:
            if m > 4:
                continue
            wm, qm = W.get((m, j), {}), Q.get((m, j), {})
            lhs1 = fadd(fsc(wm, II * Qi(Fraction(j)) * om0v), fsc(qm, -II * Qi(Fraction(j))))
            lhs2 = fadd(fsc(wm, -II * Qi(1 + bf * j * j)), fsc(qm, II * Qi(Fraction(j)) * om0v))
            if m >= 2:
                nn1, nn2 = Nj_app(j, W.get((m - 1, j), {}), Q.get((m - 1, j), {}))
                lhs1 = fadd(lhs1, nn1)
                lhs2 = fadd(lhs2, nn2)
            if m >= 3:
                lhs1 = fadd(lhs1, WT.get((m - 2, j), {}))
                lhs2 = fadd(fadd(lhs2, QT.get((m - 2, j), {})), fsc(fdX(W.get((m - 2, j), {}), 2), II * bv))
            require(not fadd(lhs1, Gf.get((m, j), {}), -ONE), f"res1 (m={m}, j={j}, b={bf})")
            require(not fadd(lhs2, Kf.get((m, j), {}), -ONE), f"res2 (m={m}, j={j}, b={bf})")
        return S4

    tested = [(Fraction(21, 100), Fraction(11, 10)), (Fraction(5, 4), Fraction(3, 2)), (Fraction(3, 1), Fraction(2, 1))]
    for bf, om0f in tested:
        s4_on = run_case(bf, om0f, True)
        s4_off = run_case(bf, om0f, False)
        require(not fadd(s4_on, s4_off, -ONE), f"S_4 independent of B_2 at beta={bf}")

    print("[PASS] 3. Exact Q(i) O(eps^4) multiscale ansatz: all residuals m<=4 vanish and S_4 independent of B_2 for beta in {21/100, 5/4, 3}")


def check_zakharov_kernels_and_twi() -> None:
    """Section 5: Zakharov canonical kernels K_1, K_2, K_3, action identity, normal form signs, and TWI."""
    I = sp.I
    b, q_sym, k_sym = sp.symbols("b q_sym k_sym", positive=True)
    # Single-branch support of a_0 for W_1 supported in k < 0, Q_1 = (om/|D|) W_1
    W1h = sp.Symbol("W1h", complex=True)
    mu_q = ((1 + b * q_sym**2) / q_sym)**sp.Rational(1, 4)
    om_q = sp.sqrt(q_sym * (1 + b * q_sym**2))
    require_zero(om_q / q_sym - mu_q**2, "om(q)/q = mu(q)^2")
    # At k = -q < 0: eta0_hat = W1h/(2i), psi0_hat = mu_q^2 W1h / 2
    a0_neg = (mu_q * (W1h / (2 * I)) + I * (1 / mu_q) * (mu_q**2 * W1h / 2)) / sp.sqrt(2)
    require_zero(a0_neg, "a_0(-q) = 0")
    # At k = +q > 0: eta0_hat = i conj(W1h)/2, psi0_hat = mu_q^2 conj(W1h) / 2
    a0_pos = (mu_q * (I * sp.conjugate(W1h) / 2) + I * (1 / mu_q) * (mu_q**2 * sp.conjugate(W1h) / 2)) / sp.sqrt(2)
    require_zero(a0_pos - I * mu_q * sp.conjugate(W1h) / sp.sqrt(2), "a_0(+q) formula")

    # Verify i d_t r_nl and d/dt sum w(k) |r(k)|^2 across ALL sign regions of k (q = 3, and also q = 4 with k = 2 = q/2!)
    def L(a: int, c: int) -> int:
        return a * c + abs(a) * abs(c)

    for q, modes in [(3, [-5, -4, -2, -1, 1, 2, 4, 5]), (4, [-6, -2, 2, 6])]:
        mu_s = {m: sp.Symbol(f"mu{m}", positive=True) for m in range(1, 12)}
        om_s = {m: sp.Symbol(f"om{m}", positive=True) for m in range(1, 12)}
        w_s = {m: sp.Symbol(f"w_{m if m > 0 else 'm' + str(-m)}", real=True) for m in modes}
        r = {m: sp.Symbol(f"r_{m if m > 0 else 'm' + str(-m)}") for m in modes}
        br = {m: sp.Symbol(f"br_{m if m > 0 else 'm' + str(-m)}") for m in modes}
        a0, ba0 = sp.symbols("a0 ba0")

        def mu(m: int):
            return mu_s[abs(m)]

        def e0(m: int):
            if m == q:
                return a0 / (sp.sqrt(2) * mu(q))
            if m == -q:
                return ba0 / (sp.sqrt(2) * mu(q))
            return sp.Integer(0)

        def p0(m: int):
            if m == q:
                return mu(q) * a0 / (I * sp.sqrt(2))
            if m == -q:
                return -mu(q) * ba0 / (I * sp.sqrt(2))
            return sp.Integer(0)

        def et(m: int):
            return (r[m] + br[-m]) / (sp.sqrt(2) * mu(m)) if m in r else sp.Integer(0)

        def ps(m: int):
            return mu(m) * (r[m] - br[-m]) / (I * sp.sqrt(2)) if m in r else sp.Integer(0)

        def dt_r_nl(kv: int):
            de = sp.Integer(0)
            dp = sp.Integer(0)
            for k0 in (q, -q):
                m = kv - k0
                de += -I * kv * (e0(k0) * (I * m) * ps(m) + et(m) * (I * k0) * p0(k0))
                de += -abs(kv) * (e0(k0) * abs(m) * ps(m) + et(m) * abs(k0) * p0(k0))
                dp += -(I * k0) * p0(k0) * (I * m) * ps(m) + abs(k0) * p0(k0) * abs(m) * ps(m)
            return sp.expand((mu(kv) * de + I * dp / mu(kv)) / sp.sqrt(2))

        def K1(kv: int, qv: int):
            return (
                -L(-kv, kv - qv) * mu(kv) * mu(kv - qv) / mu(qv)
                + L(qv, kv - qv) * mu(qv) * mu(kv - qv) / mu(kv)
                - L(qv, -kv) * mu(qv) * mu(kv) / mu(kv - qv)
            ) / (2 * sp.sqrt(2))

        def K2(kv: int, qv: int):
            return (
                L(-kv, kv - qv) * mu(kv) * mu(qv - kv) / mu(qv)
                - L(qv, kv - qv) * mu(qv) * mu(qv - kv) / mu(kv)
                - L(qv, -kv) * mu(qv) * mu(kv) / mu(qv - kv)
            ) / (2 * sp.sqrt(2))

        def K3(kv: int, qv: int):
            return (
                L(-kv, kv + qv) * mu(kv) * mu(kv + qv) / mu(qv)
                + L(-qv, kv + qv) * mu(qv) * mu(kv + qv) / mu(kv)
                + L(-qv, -kv) * mu(qv) * mu(kv) / mu(kv + qv)
            ) / (2 * sp.sqrt(2))

        conj_map = {a0: ba0, ba0: a0}
        for m in modes:
            conj_map[r[m]] = br[m]
            conj_map[br[m]] = r[m]

        def fconj(expr: sp.Expr) -> sp.Expr:
            return sp.expand(expr.subs(I, -I).xreplace(conj_map))

        def fim(z: sp.Expr) -> sp.Expr:
            return (z - fconj(z)) / (2 * I)

        def fre(z: sp.Expr) -> sp.Expr:
            return (z + fconj(z)) / 2

        for kv in modes:
            rhs_k = sp.Integer(0)
            if kv - q in modes:
                rhs_k += K1(kv, q) * a0 * r[kv - q]
            if kv + q in modes:
                rhs_k += K1(kv + q, q) * ba0 * r[kv + q]
            if q - kv in modes:
                rhs_k += K2(kv, q) * a0 * br[q - kv]
            if -q - kv in modes:
                rhs_k += K3(kv, q) * ba0 * br[-q - kv]
            require_zero(sp.expand(I * dt_r_nl(kv)) - rhs_k, f"i dt_r_nl({kv}) for q={q}")

        dE_exact = sp.Integer(0)
        for kv in modes:
            dr = dt_r_nl(kv)
            dE_exact += w_s[kv] * (br[kv] * dr + r[kv] * fconj(dr))

        dE_form = sp.Integer(0)
        E3_low = sp.Integer(0)
        for kv in modes:
            if kv - q in modes:
                Om1 = om_s[abs(kv)] - om_s[abs(kv - q)] - om_s[q]
                term = (w_s[kv] - w_s[kv - q]) * K1(kv, q) * a0 * br[kv] * r[kv - q]
                dE_form += 2 * fim(term)
                E3_low += 2 * fre(term / Om1)
            if q - kv in modes:
                Om2 = om_s[abs(kv)] + om_s[abs(q - kv)] - om_s[q]
                term = (w_s[kv] + w_s[q - kv]) * K2(kv, q) * a0 * br[kv] * br[q - kv]
                dE_form += fim(term)
                E3_low += fre(term / Om2)
            if -q - kv in modes:
                Om3 = om_s[abs(kv)] + om_s[abs(q + kv)] + om_s[q]
                term = (w_s[kv] + w_s[-q - kv]) * K3(kv, q) * ba0 * br[kv] * br[-q - kv]
                dE_form += fim(term)
                E3_low += fre(term / Om3)
        require_zero(dE_exact - dE_form, f"dE_exact == dE_form for q={q}")

        # Verify linear time derivative of E3_low cancels dE_form identically (termwise over monomials for speed)
        dE3_lin = sp.diff(E3_low, a0) * (-I * om_s[q] * a0) + sp.diff(E3_low, ba0) * (I * om_s[q] * ba0)
        for m in modes:
            dE3_lin += sp.diff(E3_low, r[m]) * (-I * om_s[abs(m)] * r[m])
            dE3_lin += sp.diff(E3_low, br[m]) * (I * om_s[abs(m)] * br[m])
        gens = [a0, ba0] + [r[m] for m in modes] + [br[m] for m in modes]
        diff_poly = sp.Poly(sp.expand(dE_form + dE3_lin), *gens)
        for coeff in diff_poly.coeffs():
            require_zero(sp.cancel(coeff), f"E_low^(3) cancels dE_form for q={q}")

    # Verify exact u-normalized piecewise formulas |K_tilde_1|, |K_tilde_2|
    def mu_f(m):
        return ((1 + b * m**2) / m)**sp.Rational(1, 4)
    def om_f(m):
        return sp.sqrt(m * (1 + b * m**2))
    # For 0 < x < q: K2(x, q) / sqrt(om(x) om(q-x)) = sqrt(x(q-x)) / (sqrt(2) mu(q))
    xs, ys = sp.symbols("xs ys", positive=True)  # q = xs + ys
    K2_in = 2 * xs * ys * mu_f(xs) * mu_f(ys) / (2 * sp.sqrt(2) * mu_f(xs + ys))
    require_zero(
        K2_in / sp.sqrt(om_f(xs) * om_f(ys)) - sp.sqrt(xs * ys) / (sp.sqrt(2) * mu_f(xs + ys)),
        "K_tilde_2 on (0, q)",
    )
    # For k = q + y > q: K1(k, q) / sqrt(om(k) om(y)) = q * sqrt(y) * mu(q) / sqrt(2 (1 + b k^2))
    K1_hi = 2 * q_sym * ys * mu_f(q_sym) * mu_f(ys) / (2 * sp.sqrt(2) * mu_f(q_sym + ys))
    require_zero(
        K1_hi / sp.sqrt(om_f(q_sym + ys) * om_f(ys))
        - q_sym * sp.sqrt(ys) * mu_f(q_sym) / sp.sqrt(2 * (1 + b * (q_sym + ys)**2)),
        "K_tilde_1 on (q, inf)",
    )
    # For k = -x < 0: |K1(-x, q)| / sqrt(om(x) om(x+q)) = q * sqrt(x) * mu(q) / sqrt(2 (1 + b (x+q)^2))
    K1_lo = 2 * q_sym * xs * mu_f(q_sym) * mu_f(xs) / (2 * sp.sqrt(2) * mu_f(xs + q_sym))
    require_zero(
        K1_lo / sp.sqrt(om_f(xs) * om_f(xs + q_sym))
        - q_sym * sp.sqrt(xs) * mu_f(q_sym) / sp.sqrt(2 * (1 + b * (xs + q_sym)**2)),
        "K_tilde_1 on (-inf, 0)",
    )

    # TWI eigenvalues: decay triad (i c1_t = kappa a0 conj(c2), i c2_t = kappa a0 conj(c1))
    kap, ar = sp.symbols("kap ar", positive=True)
    M_dec = sp.Matrix([[0, -I * kap * ar], [I * kap * ar, 0]])
    require(set(M_dec.eigenvals().keys()) == {kap * ar, -kap * ar}, "decay TWI eigenvalues +-kap*a")
    # Degenerate decay triad at beta = 2 (i c_t = kappa a0 conj(c), c = u + i v, a0 = ar > 0):
    # u_t = -kappa ar v, v_t = -kappa ar u
    M_deg = sp.Matrix([[0, -kap * ar], [-kap * ar, 0]])
    require(set(M_deg.eigenvals().keys()) == {kap * ar, -kap * ar}, "degenerate decay TWI eigenvalues +-kap*a")
    # Sum triad (i c2_t = kappa a0 c1, i c1_t = kappa conj(a0) c2)
    M_sum = sp.Matrix([[0, -I * kap * ar], [-I * kap * ar, 0]])
    require(set(M_sum.eigenvals().keys()) == {I * kap * ar, -I * kap * ar}, "sum TWI eigenvalues +-i*kap*a")

    print("[PASS] 4. Zakharov kernels K_1, K_2, K_3 (incl. k=q/2), action identity, E_low^(3) sign, and TWI eigenvalues")


def check_quasilinear_modified_energy() -> None:
    """Section 6: exact E_1, E_2, E_3 quasilinear cancellations and general-n cubic symbols."""
    I = sp.I
    # (a) Exact Leibniz top and sub-top coefficients of U_t^{(m-1)} and R_t^{(m-2)} for m = 4..7
    x = sp.Symbol("x")
    U = sp.Function("U")(x)
    bU = sp.Function("bU")(x)
    R = sp.Function("R")(x)
    bR = sp.Function("bR")(x)
    Z, bZ = 1 + U, 1 + bU
    L, bL = sp.symbols("L bL")
    h1 = Z**(-sp.Rational(1, 2)) - 1
    bh1 = bZ**(-sp.Rational(1, 2)) - 1
    kap_expr = -2 * sp.diff(h1, x) - 2 * (sp.diff(h1, x) * bh1 - h1 * sp.diff(bh1, x))
    R_cap = Z**(-1) * sp.diff(kap_expr, x)
    Ut_expr = -sp.diff(Z * (R / bZ - bR / Z), x)
    h0 = Z**(-sp.Rational(5, 2)) * bZ**(-sp.Rational(1, 2))
    for mv in (4, 5, 6):
        dr = sp.expand(sp.diff(R_cap, x, mv - 2))
        require_zero(dr.coeff(sp.diff(U, x, mv)) / h0 - 1, f"R_cap U^(m) m={mv}")
        cn1 = (dr.coeff(sp.diff(U, x, mv - 1)) / h0).subs({sp.diff(U, x): L * Z, sp.diff(bU, x): bL * bZ})
        require_zero(
            cn1 + sp.Rational(5 * mv - 4, 2) * L + sp.Rational(mv - 2, 2) * bL,
            f"R_cap U^(m-1) m={mv}",
        )
        du = sp.expand(sp.diff(Ut_expr, x, mv - 1))
        require_zero(du.coeff(sp.diff(R, x, mv)) / (Z / bZ) + 1, f"Ut R^(m) m={mv}")
        cr1 = (du.coeff(sp.diff(R, x, mv - 1)) / (Z / bZ)).subs({sp.diff(U, x): L * Z, sp.diff(bU, x): bL * bZ})
        require_zero(cr1 + mv * (L - bL), f"Ut R^(m-1) m={mv}")

    # (b) Symbolic-m cancellation of E_1 sub-top order (+1/2)
    m, p_s, c1_s = sp.symbols("m p_s c1_s")
    q_s = p_s + sp.Rational(3, 2)
    t_ibp = (p_s + 1) * (L + bL) - 2 * bL
    t_U = -m * (L - bL)
    t_R1 = sp.Rational(1, 2) * (5 * m - 4) * bL + sp.Rational(1, 2) * (m - 2) * L
    t_R2 = sp.Rational(1, 2) * q_s * (L + bL)
    t_c1 = sp.Rational(1, 2) * c1_s * (L - bL)
    tot_sub = sp.expand(t_ibp + t_U + t_R1 + t_R2 + t_c1)
    sol_e1 = sp.solve([tot_sub.coeff(L), tot_sub.coeff(bL)], [p_s, c1_s])
    require_zero(sol_e1[p_s] - (sp.Rational(1, 2) - m), "E_1 unique p = 1/2 - m")
    require_zero(sol_e1[c1_s] - (4 * m - 3), "E_1 unique c_1 = 4m - 3")
    require_zero(q_s.subs(sol_e1) - (2 - m), "E_1 unique q = 2 - m")
    # Negative check: perturbing c_1 breaks cancellation
    require(sp.simplify(tot_sub.subs({p_s: sp.Rational(1, 2) - m, c1_s: 4 * m - 2})) != 0, "c_1 perturbation nonzero")

    # (c) General symbolic-n cubic symbol of d/dt(E_1 + E_2 + E_3)
    n, q, b, g = sp.symbols("n q b g", real=True)
    s = sp.Symbol("s", positive=True)
    u0, r0, w1, r1, bw2, br2 = sp.symbols("u0 r0 w1 r1 bw2 br2")

    def K2s(alpha, order: int = 5):
        res = sp.Integer(1)
        term = sp.Integer(1)
        for jj in range(1, order + 1):
            term = term * (alpha - jj + 1) / jj * (q * s)
            res += term
        return res

    def build_cubic_series(c2_val, c3a_val, c3b_val):
        k1 = 1 / s
        k2 = (1 + q * s) / s
        p = sp.Rational(1, 2) - n
        qv = 2 - n
        c1 = 4 * n - 3
        pg = 1 - n
        w2t_2 = I * k2 * (u0 * r1 + w1 * r0)
        r2t_2 = I * k2 * r0 * r1 - 2 * I * g * u0 * w1 - I * b * (k1**2 + q**2 + sp.Rational(3, 2) * k2**2) * u0 * w1
        bw1t_2 = -I * k1 * (-br2 * u0 + r0 * bw2)
        br1t_2 = -I * k1 * br2 * r0 + sp.Rational(1, 2) * I * b * k1 * (k2 + q) * bw2 * u0
        dE2 = (
            (b * s**2 * K2s(2 * n - 2) + g * s**4 * K2s(2 * n - 4)) * bw2 * w2t_2
            + (b * s**2 + g * s**4) * bw1t_2 * w1
            + s**3 * K2s(2 * n - 3) * br2 * r2t_2
            + s**3 * br1t_2 * r1
        )
        def E3f(u0v, r0v, w1v, r1v, bw2v, br2v):
            e1_w = b * p * u0v * s**2 * K2s(n - 1) * bw2v * w1v
            e1_g = g * pg * u0v * s**4 * K2s(n - 2) * bw2v * w1v
            e1_r = qv * u0v * sp.Rational(1, 2) * (k1 + k2) * s**4 * K2s(n - 2) * br2v * r1v
            e1_c1 = b * c1 * (-q * sp.Rational(1, 2) * u0v) * sp.Rational(1, 2) * (k1 + k2) * s**4 * K2s(n - 2) * bw2v * w1v
            e2 = c2_val * (r0v * sp.Rational(1, 2)) * sp.Rational(1, 2) * s**4 * K2s(n - 2) * (k2 * bw2v * r1v + k1 * br2v * w1v)
            ph3 = (c3a_val * (-q * sp.Rational(1, 2)) + c3b_val / (2 * q)) * u0v
            e3 = ph3 * (
                b * sp.Rational(1, 2) * (k1 + k2) * s**4 * K2s(n - 2) * bw2v * w1v
                + s**4 * K2s(n - 2) * br2v * r1v
            )
            return e1_w + e1_g + e1_r + e1_c1 + e2 + e3
        dE3 = (
            E3f(I * q * r0, I * (g + b * q**2) * u0, w1, r1, bw2, br2)
            + E3f(u0, r0, I * k1 * r1, I * (g + b * k1**2) * w1, bw2, br2)
            + E3f(u0, r0, w1, r1, -I * k2 * br2, -I * (g + b * k2**2) * bw2)
        )
        return sp.expand(dE2 + dE3)

    # Verify exact intermediate contributions of dE_1, dE_2, dE_3 (Lemma 6.3)
    c2_s, c3a_s, c3b_s = sp.symbols("c2_s c3a_s c3b_s", real=True)
    t_e1 = build_cubic_series(sp.Integer(0), sp.Integer(0), sp.Integer(0))
    t_e2 = sp.expand(build_cubic_series(c2_s, sp.Integer(0), sp.Integer(0)) - t_e1)
    t_e3 = sp.expand(build_cubic_series(sp.Integer(0), c3a_s, c3b_s) - t_e1)
    require_zero(t_e1.coeff(r0 * bw2 * w1).coeff(s, 1), "dE_1 ww s^1")
    require_zero(t_e1.coeff(r0 * bw2 * w1).coeff(s, 2) - I * b * q * (2 * n - 1) / 2, "dE_1 ww s^2")
    require_zero(t_e1.coeff(r0 * br2 * r1).coeff(s, 2), "dE_1 rr s^2")
    require_zero(t_e1.coeff(r0 * br2 * r1).coeff(s, 3) - I * n * q, "dE_1 rr s^3")
    for jj in (1, 2):
        require_zero(t_e1.coeff(u0 * bw2 * r1).coeff(s, jj), f"dE_1 wr s^{jj}")
        require_zero(t_e1.coeff(u0 * br2 * w1).coeff(s, jj), f"dE_1 rw s^{jj}")
    require_zero(t_e1.coeff(u0 * bw2 * r1).coeff(s, 3) - I * b * q**2 * (3 * n**2 - n - 3) / 4, "dE_1 wr s^3")
    require_zero(t_e1.coeff(u0 * br2 * w1).coeff(s, 3) - I * b * q**2 * (-3 * n**2 + 13 * n - 15) / 4, "dE_1 rw s^3")
    require_zero(t_e2.coeff(r0 * bw2 * w1).coeff(s, 1), "dE_2 ww s^1")
    require_zero(t_e2.coeff(r0 * bw2 * w1).coeff(s, 2) + I * b * c2_s * q / 4, "dE_2 ww s^2")
    require_zero(t_e2.coeff(r0 * br2 * r1).coeff(s, 2), "dE_2 rr s^2")
    require_zero(t_e2.coeff(r0 * br2 * r1).coeff(s, 3) + I * c2_s * q / 2, "dE_2 rr s^3")
    for jj in (1, 2):
        require_zero(t_e2.coeff(u0 * bw2 * r1).coeff(s, jj), f"dE_2 wr s^{jj}")
        require_zero(t_e2.coeff(u0 * br2 * w1).coeff(s, jj), f"dE_2 rw s^{jj}")
    require_zero(t_e2.coeff(u0 * bw2 * r1).coeff(s, 3) - I * c2_s * (b * q**2 + g) / 4, "dE_2 wr s^3")
    require_zero(t_e2.coeff(u0 * br2 * w1).coeff(s, 3) - I * c2_s * (b * q**2 + g) / 4, "dE_2 rw s^3")
    for jj in (1, 2):
        require_zero(t_e3.coeff(r0 * bw2 * w1).coeff(s, jj), f"dE_3 ww s^{jj}")
        require_zero(t_e3.coeff(u0 * bw2 * r1).coeff(s, jj), f"dE_3 wr s^{jj}")
        require_zero(t_e3.coeff(u0 * br2 * w1).coeff(s, jj), f"dE_3 rw s^{jj}")
    for jj in (2, 3):
        require_zero(t_e3.coeff(r0 * br2 * r1).coeff(s, jj), f"dE_3 rr s^{jj}")
    require_zero(t_e3.coeff(u0 * bw2 * r1).coeff(s, 3) - 3 * I * b * (c3a_s * q**2 - c3b_s) / 4, "dE_3 wr s^3")
    require_zero(t_e3.coeff(u0 * br2 * w1).coeff(s, 3) - 3 * I * b * (c3a_s * q**2 - c3b_s) / 4, "dE_3 rw s^3")

    # Verify J_tilde normal-form cancellation sign for all 4 branch pairs (s1, s2)
    omq, om1, om2, S_sym = sp.symbols("omq om1 om2 S_sym")
    for s1 in (1, -1):
        for s2 in (1, -1):
            Om_hi = omq + s1 * om1 - s2 * om2
            m_hi = -S_sym / (I * Om_hi)
            dt_lin_factor = I * omq + I * s1 * om1 - I * s2 * om2
            require_zero(S_sym + m_hi * dt_lin_factor, f"J_tilde cancellation ({s1},{s2})")

    c2 = sp.Rational(1, 3) * (8 * n - 2)
    c3a = -sp.Rational(1, 9) * (26 * n - 29)
    c3b = sp.Rational(1, 9) * (8 * n - 2) * g / b
    tot = build_cubic_series(c2, c3a, c3b)
    c_ww = sp.expand(tot.coeff(r0 * bw2 * w1))
    c_rr = sp.expand(tot.coeff(r0 * br2 * r1))
    c_wr = sp.expand(tot.coeff(u0 * bw2 * r1))
    c_rw = sp.expand(tot.coeff(u0 * br2 * w1))

    for jj in (-1, 0, 1):
        require_zero(c_ww.coeff(s, jj), f"c_ww s^{jj}")
    for jj in (-1, 0, 1, 2):
        require_zero(c_rr.coeff(s, jj), f"c_rr s^{jj}")
        require_zero(c_wr.coeff(s, jj), f"c_wr s^{jj}")
        require_zero(c_rw.coeff(s, jj), f"c_rw s^{jj}")
    require_zero(c_ww.coeff(s, 2) - I * b * q * (n - 1) / 3, "c_ww s^2")
    require_zero(c_rr.coeff(s, 3) + I * q * (n - 1) / 3, "c_rr s^3")
    require_zero(c_wr.coeff(s, 3) - I * b * q**2 * (3 * n**2 - 7 * n + 6) / 4, "c_wr s^3")
    require_zero(c_rw.coeff(s, 3) + I * b * q**2 * (3 * n**2 - 7 * n + 6) / 4, "c_rw s^3")
    for mon in (u0 * bw2 * w1, u0 * br2 * r1, r0 * bw2 * r1, r0 * br2 * w1):
        require_zero(tot.coeff(mon), f"vanishing monomial {mon}")

    # Negative check: flipping sign of c_2 or dropping gravity term c3b fails cancellation
    tot_bad_c2 = build_cubic_series(-c2, c3a, c3b)
    bad_r0 = sp.simplify(tot_bad_c2.coeff(r0 * bw2 * w1).coeff(s, 2) / b + tot_bad_c2.coeff(r0 * br2 * r1).coeff(s, 3))
    require(bad_r0 != 0, "flipped c_2 must fail cancellation")
    tot_bad_g = build_cubic_series(c2, c3a, sp.Integer(0))
    bad_u0 = sp.simplify(tot_bad_g.coeff(u0 * bw2 * r1).coeff(s, 3) + tot_bad_g.coeff(u0 * br2 * w1).coeff(s, 3))
    require(bad_u0 != 0, "omitting gravity in Phi_3 must fail cancellation")

    # (d) Exact untruncated polynomial verification for n = 4..10
    k = sp.Symbol("k", positive=True)
    for nv in range(4, 11):
        k1, k2 = k, k + q
        pv, qvv, c1v, pgv = sp.Rational(1, 2) - nv, 2 - nv, 4 * nv - 3, 1 - nv
        c2v = sp.Rational(8 * nv - 2, 3)
        ph3_c = sp.Rational(26 * nv - 29, 18) * q + sp.Rational(8 * nv - 2, 18) * g / (b * q)
        w2t_2 = I * k2 * (u0 * r1 + w1 * r0)
        r2t_2 = I * k2 * r0 * r1 - 2 * I * g * u0 * w1 - I * b * (k1**2 + q**2 + sp.Rational(3, 2) * k2**2) * u0 * w1
        bw1t_2 = -I * k1 * (-br2 * u0 + r0 * bw2)
        br1t_2 = -I * k1 * br2 * r0 + sp.Rational(1, 2) * I * b * k1 * (k2 + q) * bw2 * u0
        dE2 = (
            (b * k2**(2 * nv - 2) + g * k2**(2 * nv - 4)) * bw2 * w2t_2
            + (b * k1**(2 * nv - 2) + g * k1**(2 * nv - 4)) * bw1t_2 * w1
            + k2**(2 * nv - 3) * br2 * r2t_2
            + k1**(2 * nv - 3) * br1t_2 * r1
        )
        def E3p(u0v, r0v, w1v, r1v, bw2v, br2v):
            return (
                b * pv * u0v * (k1 * k2)**(nv - 1) * bw2v * w1v
                + g * pgv * u0v * (k1 * k2)**(nv - 2) * bw2v * w1v
                + qvv * u0v * sp.Rational(1, 2) * (k1 + k2) * (k1 * k2)**(nv - 2) * br2v * r1v
                + b * c1v * (-q * sp.Rational(1, 2) * u0v) * sp.Rational(1, 2) * (k1 + k2) * (k1 * k2)**(nv - 2) * bw2v * w1v
                + c2v * r0v * sp.Rational(1, 4) * (k1 * k2)**(nv - 2) * (k2 * bw2v * r1v + k1 * br2v * w1v)
                + ph3_c * u0v * (
                    b * sp.Rational(1, 2) * (k1 + k2) * (k1 * k2)**(nv - 2) * bw2v * w1v
                    + (k1 * k2)**(nv - 2) * br2v * r1v
                )
            )
        dE3 = (
            E3p(I * q * r0, I * (g + b * q**2) * u0, w1, r1, bw2, br2)
            + E3p(u0, r0, I * k1 * r1, I * (g + b * k1**2) * w1, bw2, br2)
            + E3p(u0, r0, w1, r1, -I * k2 * br2, -I * (g + b * k2**2) * bw2)
        )
        tp = sp.expand(dE2 + dE3)
        p_ww = sp.Poly(tp.coeff(r0 * bw2 * w1), k)
        p_rr = sp.Poly(tp.coeff(r0 * br2 * r1), k)
        p_wr = sp.Poly(tp.coeff(u0 * bw2 * r1), k)
        p_rw = sp.Poly(tp.coeff(u0 * br2 * w1), k)
        require(p_ww.degree() == 2 * nv - 2, f"deg p_ww n={nv}")
        require(p_rr.degree() == 2 * nv - 3, f"deg p_rr n={nv}")
        require(p_wr.degree() == 2 * nv - 3, f"deg p_wr n={nv}")
        require(p_rw.degree() == 2 * nv - 3, f"deg p_rw n={nv}")
        require_zero(p_ww.LC() / b + p_rr.LC(), f"same-branch order 0 n={nv}")
        require_zero(p_wr.LC() + p_rw.LC(), f"same-branch order -1/2 n={nv}")

    # (e) Parabolic regularization identity and dissipation sign
    require_zero(
        sp.diff(R * Z, x, 4) - R * sp.diff(Z, x, 4)
        - (Z * sp.diff(R, x, 4) + 4 * sp.diff(R, x, 3) * sp.diff(U, x)
           + 6 * sp.diff(R, x, 2) * sp.diff(U, x, 2) + 4 * sp.diff(R, x) * sp.diff(U, x, 3)),
        "4th-order Leibniz identity for R_t",
    )
    for nv in (4, 9):
        # Im(conj(r^(n-1)) * r^(n+2)) on e^{-i k x} equals +k^{2n+1}
        require_zero(sp.im((I * k)**(nv - 1) * (-I * k)**(nv + 2)) - k**(2 * nv + 1), f"dissipation sign n={nv}")
        # Im(conj(r^(n-1)) * r^(n-2)) on e^{-i k x} equals +k^{2n-3}
        require_zero(sp.im((I * k)**(nv - 1) * (-I * k)**(nv - 2)) - k**(2 * nv - 3), f"energy positivity sign n={nv}")

    # (f) Weight-persistence inequality |chi_R'(X)|^2 <= 4 chi_R(X) for R >= 1
    X = sp.Symbol("X", real=True)
    Rs = sp.Symbol("Rs", positive=True)
    chiR = (1 + X**2) / (1 + X**2 / Rs**2)
    chiRp = sp.diff(chiR, X)
    # 4 chiR - (chiRp)^2 = 4 / (1 + X^2/R^2)^4 * [ (1+X^2)(1+X^2/R^2)^3 - X^2 (1 - 1/R^2)^2 ]
    gap_num = sp.expand((1 + X**2) * (1 + X**2 / Rs**2)**3 - X**2 * (1 - 1 / Rs**2)**2)
    require_zero(4 * chiR - chiRp**2 - 4 * gap_num / (1 + X**2 / Rs**2)**4, "chi_R gap identity")
    # Write gap_num with t = 1/R^2 in (0, 1], u = X^2 >= 0:
    t, u = sp.symbols("t u", nonnegative=True)
    gn = sp.expand(gap_num.subs({X**2: u, Rs: 1 / sp.sqrt(t)}))
    # Explicitly verify gn >= 1 for 0 <= t <= 1, u >= 0: (1+u)(1+tu)^3 - u(1-t)^2 = 1 + u(1-(1-t)^2) + ...
    require_zero(
        gn - (1 + u * t * (2 - t) + (1 + u) * (3 * t * u + 3 * t**2 * u**2 + t**3 * u**3)),
        "chi_R gap positivity decomposition",
    )

    # (g) Exact bright soliton of i A_T + (1/2) om2 A_XX + nu |A|^2 A = 0 for om2, nu > 0
    T, a_s, om2_s, nu_s = sp.symbols("T a_s om2_s nu_s", positive=True)
    kap_s = a_s * sp.sqrt(nu_s / om2_s)
    Om_s = sp.Rational(1, 2) * nu_s * a_s**2
    A_sol = a_s * sp.sech(kap_s * X) * sp.exp(I * Om_s * T)
    require_zero(
        I * sp.diff(A_sol, T) + sp.Rational(1, 2) * om2_s * sp.diff(A_sol, X, 2) + nu_s * (a_s * sp.sech(kap_s * X))**2 * A_sol,
        "NLS bright soliton",
    )

    print("[PASS] 5. Quasilinear E_1+E_2+E_3: unique (p,q,c1)=(1/2-m,2-m,4m-3), c2=(8n-2)/3, c3a=-(26n-29)/9, c3b=(8n-2)g/(9b), general n & n=4..10, dissipation, chi_R, soliton")


def main() -> int:
    print(f"PC-8276 exact verifier (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    check_dispersion_and_resonances()
    check_nls_coefficient_and_holomorphic()
    check_exact_multiscale_ansatz_order4()
    check_zakharov_kernels_and_twi()
    check_quasilinear_modified_energy()
    print("ALL 5 VERIFICATION SUITES PASSED (exact arithmetic, 0 failures).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
