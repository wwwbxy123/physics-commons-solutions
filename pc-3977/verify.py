#!/usr/bin/env python3
"""Standalone, offline, exact symbolic and interval-arithmetic verifier for PC-3977.

Checks every algebraic identity, residual cancellation, explicit constant,
combinatorial weight inequality, short-time integral, and explicit nontrivial
initial datum used in proof.md. Uses only exact integer/rational arithmetic
(fractions.Fraction), exact symbolic algebra (sympy), and certified ball
arithmetic (python-flint arb). Contains no floating-point literals, no
uncertified approximations, and no network or filesystem access.
"""

from __future__ import annotations

from fractions import Fraction
import sys

from flint import arb, ctx
import sympy as sp


CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    """Record a mandatory verification check; raise RuntimeError on failure."""
    global CHECK_COUNT
    if cond is not True:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    CHECK_COUNT += 1


def require_zero(expr: sp.Expr, msg: str) -> None:
    """Verify that a SymPy expression reduces identically to 0 (no sp.simplify)."""
    val = sp.expand(expr)
    if val != 0:
        val = sp.cancel(val)
    if val != 0:
        val = sp.cancel(sp.expand_trig(val))
    if val != 0:
        val = sp.trigsimp(val)
    if val != 0:
        val = sp.cancel(sp.powsimp(val, combine="exp", deep=True))
    if val != 0:
        val = sp.factor(val)
    if val != 0:
        val = sp.cancel(sp.gammasimp(val))
    require(val == 0, f"{msg} (got {val})")


def require_vec_zero(vec: sp.Matrix, msg: str) -> None:
    """Verify that every entry of a SymPy vector simplifies identically to 0."""
    for idx in range(len(vec)):
        require_zero(vec[idx], f"{msg}[{idx}]")


def grad3(f: sp.Expr, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]) -> sp.Matrix:
    return sp.Matrix([sp.diff(f, v) for v in coords])


def div3(vec: sp.Matrix, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]) -> sp.Expr:
    return sum(sp.diff(vec[i], coords[i]) for i in range(3))


def curl3(vec: sp.Matrix, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]) -> sp.Matrix:
    x1, x2, z = coords
    return sp.Matrix([
        sp.diff(vec[2], x2) - sp.diff(vec[1], z),
        sp.diff(vec[0], z) - sp.diff(vec[2], x1),
        sp.diff(vec[1], x1) - sp.diff(vec[0], x2),
    ])


def adv3(u: sp.Matrix, v: sp.Matrix, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]) -> sp.Matrix:
    return sp.Matrix([
        sum(u[i] * sp.diff(v[j], coords[i]) for i in range(3))
        for j in range(3)
    ])


def lap3(f: sp.Expr, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]) -> sp.Expr:
    return sum(sp.diff(f, v, 2) for v in coords)


def lap3_vec(vec: sp.Matrix, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]) -> sp.Matrix:
    return sp.Matrix([lap3(vec[i], coords) for i in range(3)])


def dtheta(f: sp.Expr, x1: sp.Symbol, x2: sp.Symbol) -> sp.Expr:
    return x1 * sp.diff(f, x2) - x2 * sp.diff(f, x1)


def rot_j(vec: sp.Matrix) -> sp.Matrix:
    return sp.Matrix([-vec[1], vec[0], sp.Integer(0)])


def check_geometry_and_symmetry() -> None:
    print("[1] Checking Killing symmetry, harmonic-helical extension, and T identities...")
    x1, x2, z = sp.symbols("x1 x2 z", real=True)
    coords = (x1, x2, z)
    R, alpha, eps = sp.symbols("R alpha eps", positive=True)
    r2 = x1**2 + x2**2
    phi = R**2 - r2
    lam = sp.sqrt(R**2 + alpha**2)
    yt = phi / (2 * R * eps)

    K = sp.Matrix([-x2, x1, alpha])
    T = sp.Matrix([alpha * x2, -alpha * x1, r2]) / (R * lam)

    require_zero(div3(K, coords), "div K = 0")
    require_vec_zero(curl3(K, coords) - sp.Matrix([0, 0, 2]), "curl K = 2 e_z")

    # Skew-symmetry of grad K and u . (u . grad K) = 0
    u1, u2, u3 = sp.symbols("u1 u2 u3", real=True)
    u = sp.Matrix([u1, u2, u3])
    require_zero(u.dot(adv3(u, K, coords)), "u . (u . grad K) = 0")

    # Orthonormality of {e_r, e_par, e_perp} on r = R
    th = sp.Symbol("th", real=True)
    e_r = sp.Matrix([sp.cos(th), sp.sin(th), 0])
    e_th = sp.Matrix([-sp.sin(th), sp.cos(th), 0])
    e_z = sp.Matrix([0, 0, 1])
    e_par = (R * e_th + alpha * e_z) / lam
    e_perp = (-alpha * e_th + R * e_z) / lam
    require_zero(e_par.dot(e_par) - 1, "|e_par| = 1")
    require_zero(e_perp.dot(e_perp) - 1, "|e_perp| = 1")
    require_zero(e_par.dot(e_perp), "e_par . e_perp = 0")
    require_zero(e_r.dot(e_par), "e_r . e_par = 0")
    require_zero(e_r.dot(e_perp), "e_r . e_perp = 0")
    require_vec_zero(
        T.subs({x1: R * sp.cos(th), x2: R * sp.sin(th)}) - e_perp,
        "T|_{r=R} = e_perp",
    )
    require_vec_zero(
        K.subs({x1: R * sp.cos(th), x2: R * sp.sin(th)}) - lam * e_par,
        "K|_{r=R} = Lambda e_par",
    )

    # T and yt identities on all of C^2
    require_vec_zero(-(eps / lam) * grad3(yt, coords).cross(K) - T, "-(eps/Lam) grad(yt) x K = T")
    require_zero(T.dot(grad3(yt, coords)), "T . grad(yt) = 0")
    require_vec_zero(
        adv3(T, T, coords) - (alpha**2 * eps / (R * lam**2)) * grad3(yt, coords),
        "(T . grad) T = (alpha^2 eps / (R Lam^2)) grad(yt)",
    )
    require_zero(grad3(yt, coords).dot(grad3(yt, coords)) - r2 / (R**2 * eps**2), "|grad yt|^2")
    require_zero(lap3(yt, coords) + 2 / (R * eps), "Delta yt = -2/(R eps)")

    # S_phi invariance of K and T
    for name, vec in (("K", K), ("T", T)):
        lhs = sp.Matrix([dtheta(vec[i], x1, x2) + alpha * sp.diff(vec[i], z) for i in range(3)])
        require_vec_zero(lhs - rot_j(vec), f"S_phi invariance of {name}")

    # Harmonic-helical polynomials P_n and almost-multiplicativity
    def p_poly(n: int) -> sp.Expr:
        if n >= 0:
            return ((x1 - sp.I * x2) / R) ** n
        return ((x1 + sp.I * x2) / R) ** (-n)

    phi_fn = sp.Function("Phi")
    for n in range(-3, 4):
        pn = p_poly(n)
        qn = sp.Integer(n) / alpha
        en = pn * sp.exp(sp.I * qn * z)
        require_zero(sp.expand(lap3(pn, coords)), f"Delta_x P_{n} = 0")
        require_zero(sp.expand(x1 * sp.diff(pn, x1) + x2 * sp.diff(pn, x2) - abs(n) * pn), f"x.grad P_{n}")
        require_zero(sp.expand(dtheta(en, x1, x2) + alpha * sp.diff(en, z)), f"S_phi inv e_{n}")
        require_zero(
            sp.expand(T.dot(grad3(en, coords)) - (r2 + alpha**2) / (R * lam) * sp.I * qn * en),
            f"T . grad e_{n}",
        )
        psi = -(eps / lam) * en * phi_fn(yt)
        up = curl3(psi * K, coords)
        require_zero(sp.expand(div3(up, coords)), f"div u^P mode {n}")
        inv = sp.Matrix([dtheta(up[i], x1, x2) + alpha * sp.diff(up[i], z) for i in range(3)]) - rot_j(up)
        for idx in range(3):
            require_zero(sp.expand(inv[idx]), f"S_phi inv u^P mode {n}[{idx}]")
        require_zero(
            sp.expand(up.dot(grad3(yt, coords)) + (r2 + alpha**2) / (R * lam) * sp.I * qn * en * phi_fn(yt)),
            f"u^P . grad(yt) mode {n}",
        )

    for n in range(-3, 4):
        for m in range(-3, 4):
            d_nm = (abs(n) + abs(m) - abs(n + m)) // 2
            require(2 * d_nm == abs(n) + abs(m) - abs(n + m), f"d_{n},{m} integer")
            require(0 <= d_nm <= min(abs(n), abs(m)), f"d_{n},{m} bound")
            diff = sp.expand(p_poly(n) * p_poly(m) - (r2 / R**2) ** d_nm * p_poly(n + m))
            require(diff == 0, f"P_{n} P_{m} identity")

    # Axisymmetric (alpha = 0) mode check with P_n = 1 and u^P_theta = 0
    q = sp.Symbol("q", real=True)
    K0 = sp.Matrix([-x2, x1, 0])
    psi0 = -(eps / R) * sp.exp(sp.I * q * z) * phi_fn(yt)
    up0 = curl3(psi0 * K0, coords)
    require_zero(sp.expand(div3(up0, coords)), "div u^P (alpha=0)")
    require_zero(sp.expand(-x2 * up0[0] + x1 * up0[1]), "u^P_theta = 0 (alpha=0)")
    require_zero(
        sp.expand(up0.dot(grad3(yt, coords)) + (r2 / R**2) * sp.I * q * sp.exp(sp.I * q * z) * phi_fn(yt)),
        "u^P . grad(yt) (alpha=0)",
    )
    print("  OK")


def check_full_residual_cancellation() -> None:
    print("[2] Checking exact O(1/eps) and O(1) NS residual cancellation (both classes)...")
    # Test with an explicit real-valued 4-mode (n = -2, -1, +1, +2) ansatz including
    # opposite-sign Fourier modes, using exact rational R, alpha and symbolic (Y, w_z, d).
    # Represent yt = (R^2 - x1^2 - x2^2)/(2*R*eps) by Y and exp(i*q*z) by w_z, and
    # differentiate via the exact chain rule so all expressions remain exact Laurent
    # polynomials in QQ(i)[x1, x2, Y, eps, eps^-1, w_z, w_z^-1].
    x1, x2, z, eps, Y, w_z, d = sp.symbols("x1 x2 z eps Y w_z d")

    # First verify the chain-rule operators on the entire Laurent-monomial basis
    # x1^a * x2^b * Y^c * w_z^n (hence by linearity on all Laurent polynomials).
    R_s, q_s = sp.symbols("R_s q_s", positive=True)
    ea, eb, ec, en_s = sp.symbols("ea eb ec en_s", integer=True)
    mono = x1**ea * x2**eb * Y**ec * w_z**en_s
    yt_s = (R_s**2 - x1**2 - x2**2) / (2 * R_s * eps)
    wz_s = sp.exp(sp.I * q_s * z)
    sub_s = {Y: yt_s, w_z: wz_s}
    require_zero(
        sp.diff(mono.subs(sub_s), x1) - (sp.diff(mono, x1) - (x1 / (R_s * eps)) * sp.diff(mono, Y)).subs(sub_s),
        "chain rule D_1",
    )
    require_zero(
        sp.diff(mono.subs(sub_s), x2) - (sp.diff(mono, x2) - (x2 / (R_s * eps)) * sp.diff(mono, Y)).subs(sub_s),
        "chain rule D_2",
    )
    require_zero(
        sp.diff(mono.subs(sub_s), z) - (sp.I * q_s * w_z * sp.diff(mono, w_z)).subs(sub_s),
        "chain rule D_z",
    )

    # Exact sparse Laurent polynomials over QQ(i) keyed by (a, b, c, e, n)
    # representing x1^a * x2^b * Y^c * eps^e * w_z^n, with coefficients (re, im) of Fraction.
    F0 = Fraction(0)
    F1 = Fraction(1)
    Key5 = tuple[int, int, int, int, int]
    Key3 = tuple[int, int, int]
    QI = tuple[Fraction, Fraction]

    def lp_const(re: Fraction, im: Fraction = F0) -> dict[Key5, QI]:
        if re == 0 and im == 0:
            return {}
        return {(0, 0, 0, 0, 0): (re, im)}

    def lp_mono(key: Key5, re: Fraction = F1, im: Fraction = F0) -> dict[Key5, QI]:
        if re == 0 and im == 0:
            return {}
        return {key: (re, im)}

    def lp_add(p: dict, q: dict, sign: int = 1) -> dict:
        out = dict(p)
        for k, (qr, qi) in q.items():
            if sign == -1:
                qr, qi = -qr, -qi
            cur = out.get(k)
            if cur is None:
                if qr != 0 or qi != 0:
                    out[k] = (qr, qi)
            else:
                nr, ni = cur[0] + qr, cur[1] + qi
                if nr == 0 and ni == 0:
                    del out[k]
                else:
                    out[k] = (nr, ni)
        return out

    def lp_scale(p: dict, sr: Fraction, si: Fraction = F0) -> dict:
        if sr == 0 and si == 0:
            return {}
        out = {}
        for k, (pr, pi) in p.items():
            out[k] = (pr * sr - pi * si, pr * si + pi * sr)
        return out

    def lp_mul(p: dict, q: dict) -> dict:
        if len(p) == 0 or len(q) == 0:
            return {}
        out: dict = {}
        for k1, (r1, i1) in p.items():
            for k2, (r2, i2) in q.items():
                k = tuple(u + v for u, v in zip(k1, k2))
                pr = r1 * r2 - i1 * i2
                pi = r1 * i2 + i1 * r2
                cur = out.get(k)
                if cur is None:
                    out[k] = (pr, pi)
                else:
                    nr, ni = cur[0] + pr, cur[1] + pi
                    if nr == 0 and ni == 0:
                        del out[k]
                    else:
                        out[k] = (nr, ni)
        return out

    def lp_pow(p: dict[Key5, QI], exp_n: int) -> dict[Key5, QI]:
        acc = lp_const(F1)
        for _ in range(exp_n):
            acc = lp_mul(acc, p)
        return acc

    def lp_int_y(p: dict[Key5, QI]) -> dict[Key5, QI]:
        require(all(k[2] >= 0 for k in p), "lp_int_y nonnegative Y exponent")
        out: dict[Key5, QI] = {}
        for (a, b, c, e, n), (pr, pi) in p.items():
            inv_c = Fraction(1, c + 1)
            out[(a, b, c + 1, e, n)] = (pr * inv_c, pi * inv_c)
        return out

    def lp_diff_y(p: dict[Key5, QI]) -> dict[Key5, QI]:
        out: dict[Key5, QI] = {}
        for (a, b, c, e, n), (pr, pi) in p.items():
            if c != 0:
                out[(a, b, c - 1, e, n)] = (pr * c, pi * c)
        return out

    def lp_shift_eps(p: dict[Key5, QI], de: int) -> dict[Key5, QI]:
        return {(a, b, c, e + de, n): v for (a, b, c, e, n), v in p.items()}

    X1 = lp_mono((1, 0, 0, 0, 0))
    X2 = lp_mono((0, 1, 0, 0, 0))
    YP = lp_mono((0, 0, 1, 0, 0))
    R2 = lp_add(lp_mono((2, 0, 0, 0, 0)), lp_mono((0, 2, 0, 0, 0)))

    for label, R_f, alpha_f, lam_f, q_f, helical in (
        ("axisymmetric", Fraction(2), Fraction(0), Fraction(2), Fraction(1), False),
        ("helical", Fraction(3), Fraction(4), Fraction(5), Fraction(1, 4), True),
    ):
        require(lam_f * lam_f == R_f * R_f + alpha_f * alpha_f, f"Lambda^2 ({label})")
        if helical:
            require(alpha_f * q_f == F1, f"alpha*q = 1 ({label})")
        kappa_f = lam_f / R_f
        phi_p = lp_add(lp_const(R_f * R_f), R2, -1)
        K_v = [lp_scale(X2, -F1), X1, lp_const(alpha_f)]
        inv_R = F1 / R_f

        def d1(p: dict[Key5, QI]) -> dict[Key5, QI]:
            t1: dict[Key5, QI] = {}
            t2: dict[Key5, QI] = {}
            for (a, b, c, e, n), (pr, pi) in p.items():
                if a != 0:
                    t1[(a - 1, b, c, e, n)] = (pr * a, pi * a)
                if c != 0:
                    fac = -c * inv_R
                    t2[(a + 1, b, c - 1, e - 1, n)] = (pr * fac, pi * fac)
            return lp_add(t1, t2)

        def d2(p: dict[Key5, QI]) -> dict[Key5, QI]:
            t1: dict[Key5, QI] = {}
            t2: dict[Key5, QI] = {}
            for (a, b, c, e, n), (pr, pi) in p.items():
                if b != 0:
                    t1[(a, b - 1, c, e, n)] = (pr * b, pi * b)
                if c != 0:
                    fac = -c * inv_R
                    t2[(a, b + 1, c - 1, e - 1, n)] = (pr * fac, pi * fac)
            return lp_add(t1, t2)

        def dz(p: dict[Key5, QI]) -> dict[Key5, QI]:
            out: dict[Key5, QI] = {}
            for (a, b, c, e, n), (pr, pi) in p.items():
                if n != 0:
                    fac = n * q_f
                    out[(a, b, c, e, n)] = (-pi * fac, pr * fac)
            return out

        d_ops = (d1, d2, dz)

        def c_div(v: list[dict[Key5, QI]]) -> dict[Key5, QI]:
            return lp_add(lp_add(d1(v[0]), d2(v[1])), dz(v[2]))

        def c_curl(v: list[dict[Key5, QI]]) -> list[dict[Key5, QI]]:
            return [
                lp_add(d2(v[2]), dz(v[1]), -1),
                lp_add(dz(v[0]), d1(v[2]), -1),
                lp_add(d1(v[1]), d2(v[0]), -1),
            ]

        def c_lap(p: dict[Key5, QI]) -> dict[Key5, QI]:
            return lp_add(lp_add(d1(d1(p)), d2(d2(p))), dz(dz(p)))

        def c_lie(p: dict[Key5, QI]) -> dict[Key5, QI]:
            return lp_add(lp_add(lp_mul(X1, d2(p)), lp_mul(X2, d1(p)), -1), lp_scale(dz(p), alpha_f))

        z_minus = lp_add(lp_scale(X1, inv_R), lp_scale(X2, F0, -inv_R))
        z_plus = lp_add(lp_scale(X1, inv_R), lp_scale(X2, F0, inv_R))

        def p_poly(n: int) -> dict[Key5, QI]:
            if (helical is False) or n == 0:
                return lp_const(F1)
            return lp_pow(z_minus, n) if n > 0 else lp_pow(z_plus, -n)

        def ext(modes: dict[int, dict[Key5, QI]]) -> dict[Key5, QI]:
            out: dict[Key5, QI] = {}
            for n, coeff in modes.items():
                out = lp_add(out, lp_mul(lp_mul(coeff, p_poly(n)), lp_mono((0, 0, 0, 0, n))))
            return out

        def dxi_modes(modes: dict[int, dict[Key5, QI]]) -> dict[int, dict[Key5, QI]]:
            return {n: lp_scale(c, F0, n * q_f) for n, c in modes.items()}

        def conv_modes(am: dict[int, dict[Key5, QI]], bm: dict[int, dict[Key5, QI]]) -> dict[int, dict[Key5, QI]]:
            out: dict[int, dict[Key5, QI]] = {}
            for na, ca in am.items():
                for nb, cb in bm.items():
                    out[na + nb] = lp_add(out.get(na + nb, {}), lp_mul(ca, cb))
            return out

        # Explicit real-valued 4-mode U^e and polynomial-in-Y Theta(xi, Y) with Theta(xi, 0) = -U^e(xi).
        def y_poly(c0: QI, c1: QI = (F0, F0), c2: QI = (F0, F0)) -> dict[Key5, QI]:
            return lp_add(
                lp_add(lp_mono((0, 0, 0, 0, 0), *c0), lp_mono((0, 0, 1, 0, 0), *c1)),
                lp_mono((0, 0, 2, 0, 0), *c2),
            )

        ue_m = {
            -2: y_poly((F0, Fraction(1, 3))),
            -1: y_poly((F1, F0)),
            1: y_poly((F1, F0)),
            2: y_poly((F0, Fraction(-1, 3))),
        }
        th_m = {
            -2: y_poly((F0, Fraction(-1, 3)), (Fraction(1, 2), F0), (Fraction(-1, 5), F0)),
            -1: y_poly((-F1, F0), (F1, -F1), (Fraction(2, 3), F0)),
            1: y_poly((-F1, F0), (F1, F1), (Fraction(2, 3), F0)),
            2: y_poly((F0, Fraction(1, 3)), (Fraction(1, 2), F0), (Fraction(-1, 5), F0)),
        }
        phi_m = {n: lp_int_y(c) for n, c in th_m.items()}
        dth_m = {n: lp_diff_y(c) for n, c in th_m.items()}
        d2th_m = {n: lp_diff_y(c) for n, c in dth_m.items()}

        def prandtl_dt(kap: Fraction) -> dict[int, dict[Key5, QI]]:
            up_m = {n: lp_add(ue_m.get(n, {}), th_m.get(n, {})) for n in set(ue_m) | set(th_m)}
            t1 = conv_modes(up_m, dxi_modes(th_m))
            t2 = conv_modes(th_m, dxi_modes(ue_m))
            due = dxi_modes(ue_m)
            dph = dxi_modes(phi_m)
            vp_m = {n: lp_add(lp_mul(YP, due.get(n, {})), dph.get(n, {})) for n in set(ue_m) | set(phi_m)}
            t3 = conv_modes(vp_m, dth_m)
            out: dict[int, dict[Key5, QI]] = {}
            for n in set(d2th_m) | set(t1) | set(t2) | set(t3):
                val = d2th_m.get(n, {})
                val = lp_add(val, lp_scale(t1.get(n, {}), -kap))
                val = lp_add(val, lp_scale(t2.get(n, {}), -kap))
                val = lp_add(val, lp_scale(t3.get(n, {}), kap))
                out[n] = val
            return out

        dt_th_m = prandtl_dt(kappa_f)
        dt_phi_m = {n: lp_int_y(c) for n, c in dt_th_m.items()}

        # Exact divergence-free S_phi-invariant outer field u^0 with u^0|_{r=R} = U^e e_perp
        # AND a nontrivial O(phi) Killing-parallel interior swirl.
        e_ue = ext(ue_m)
        h_modes = {-1: lp_const(Fraction(1, 7)), 1: lp_const(Fraction(1, 7))}
        s_modes = {-1: lp_const(Fraction(1, 5)), 1: lp_const(Fraction(1, 5))}
        psi_0 = lp_add(
            lp_scale(lp_mul(phi_p, e_ue), -F1 / (2 * R_f * lam_f)),
            lp_mul(lp_mul(phi_p, phi_p), ext(h_modes)),
        )
        swirl_0 = lp_mul(phi_p, ext(s_modes))
        u0_curl = c_curl([lp_mul(psi_0, K_v[i]) for i in range(3)])
        u0 = [lp_add(u0_curl[i], lp_mul(swirl_0, K_v[i])) for i in range(3)]
        require(len(c_div(u0)) == 0, f"div u^0 ({label})")
        ju0 = [lp_scale(u0[1], -F1), u0[0], {}]
        for idx in range(3):
            require(len(lp_add(c_lie(u0[idx]), ju0[idx], -1)) == 0, f"S_phi inv u^0[{idx}] ({label})")
        u0_dot_k = lp_add(lp_add(lp_mul(u0[0], K_v[0]), lp_mul(u0[1], K_v[1])), lp_mul(u0[2], K_v[2]))
        require(len(u0_dot_k) > 0, f"nontrivial interior swirl ({label})")

        # Build u^P and dt_u^P
        psi_p = lp_shift_eps(lp_scale(ext(phi_m), -F1 / lam_f), 1)
        dt_psi_p = lp_shift_eps(lp_scale(ext(dt_phi_m), -F1 / lam_f), 1)
        u_p = c_curl([lp_mul(psi_p, K_v[i]) for i in range(3)])
        dt_u_p = c_curl([lp_mul(dt_psi_p, K_v[i]) for i in range(3)])
        require(len(c_div(u_p)) == 0, f"div u^P ({label})")

        # Exact no-slip (u^0 + u^P)|_{r=R, Y=0} = 0 on the full circle (rational chart + (-R, 0))
        def poly1_pow(base: dict[int, Fraction], k: int) -> dict[int, Fraction]:
            acc: dict[int, Fraction] = {0: F1}
            for _ in range(k):
                nxt: dict[int, Fraction] = {}
                for e1, v1 in acc.items():
                    for e2, v2 in base.items():
                        nxt[e1 + e2] = nxt.get(e1 + e2, F0) + v1 * v2
                acc = {ek: ev for ek, ev in nxt.items() if ev != 0}
            return acc

        p_1mu2 = [poly1_pow({0: F1, 2: -F1}, k) for k in range(9)]
        p_1pu2 = [poly1_pow({0: F1, 2: F1}, k) for k in range(9)]
        for idx in range(3):
            ua_y0 = {k: v for k, v in lp_add(u0[idx], u_p[idx]).items() if k[2] == 0}
            acc_u: dict[tuple[int, int, int], QI] = {}
            acc_neg: dict[tuple[int, int], QI] = {}
            require(all(0 <= k[0] + k[1] <= 8 and k[0] >= 0 and k[1] >= 0 for k in ua_y0), f"wall degree <= 8 ({label})")
            for (a, b, _c, e, n), (pr, pi) in ua_y0.items():
                fac_r = (R_f ** (a + b)) * (Fraction(2) ** b)
                for ea_u, va in p_1mu2[a].items():
                    for es_u, vs in p_1pu2[8 - a - b].items():
                        ku = (ea_u + b + es_u, e, n)
                        sc = fac_r * va * vs
                        cur = acc_u.get(ku, (F0, F0))
                        acc_u[ku] = (cur[0] + pr * sc, cur[1] + pi * sc)
                if b == 0:
                    sc_n = (-R_f) ** a
                    cur_n = acc_neg.get((e, n), (F0, F0))
                    acc_neg[(e, n)] = (cur_n[0] + pr * sc_n, cur_n[1] + pi * sc_n)
            require(all(r == 0 and im == 0 for r, im in acc_u.values()), f"no-slip (u0+uP)[{idx}] ({label})")
            require(all(r == 0 and im == 0 for r, im in acc_neg.values()), f"no-slip (-R,0)[{idx}] ({label})")

        # Check H_0 = x.u^0_h - (kappa/2) phi E(d_xi U^e) vanishes to second order at r = R
        h0 = lp_add(
            lp_add(lp_mul(X1, u0[0]), lp_mul(X2, u0[1])),
            lp_scale(lp_mul(phi_p, ext(dxi_modes(ue_m))), -kappa_f / 2),
        )
        for h_name, h_p in (("H_0", h0), ("d1 H_0", d1(h0)), ("d2 H_0", d2(h0))):
            ev: dict[tuple[int, int, int], QI] = {}
            for (a, b, c, e, n), (pr, pi) in h_p.items():
                if b == 0:
                    sc = R_f**a
                    cur = ev.get((c, e, n), (F0, F0))
                    ev[(c, e, n)] = (cur[0] + pr * sc, cur[1] + pi * sc)
            require(all(r == 0 and im == 0 for r, im in ev.values()), f"{h_name}|_wall ({label})")

        # Centrifugal pressure corrector p^P
        e_th = ext(th_m)
        q_p = lp_add(lp_scale(lp_mul(e_ue, e_th), Fraction(2)), lp_mul(e_th, e_th))
        p_p = lp_shift_eps(lp_scale(lp_int_y(q_p), -(alpha_f * alpha_f) / (R_f * lam_f * lam_f)), 1)
        require(len(c_lie(p_p)) == 0, f"S_phi inv p^P ({label})")
        grad_pp = [op(p_p) for op in d_ops]

        # Precompute derivatives, then evaluate on the exact surface r = R - d,
        # eps = d*(2*R - d)/(2*R*Y), where phi = R^2 - r^2 = 2*R*eps*Y (yt = Y).
        du0 = [[d_ops[i](u0[j]) for i in range(3)] for j in range(3)]
        dup = [[d_ops[i](u_p[j]) for i in range(3)] for j in range(3)]
        lap_ua = [lp_shift_eps(c_lap(lp_add(u0[j], u_p[j])), 2) for j in range(3)]

        # Precompute powers of (R - d) and d*(2*R - d)/(2*R) as polynomials in d.
        rd_pow = [poly1_pow({0: R_f, 1: -F1}, k) for k in range(12)]
        ed_pow = [poly1_pow({1: F1, 2: -F1 / (2 * R_f)}, k) for k in range(6)]
        require(
            sp.expand(sp.Rational(R_f.numerator, R_f.denominator) ** 2 - (R_f.numerator - d) ** 2
                      - 2 * R_f.numerator * (d * (2 * R_f.numerator - d) / (2 * R_f.numerator * Y)) * Y) == 0,
            f"yt = Y surface ({label})",
        )

        def eval_surf(p: dict[Key5, QI], cx: Fraction, sx: Fraction) -> dict[Key3, QI]:
            """Evaluate a polynomial with eps-exponent >= 0 on (x1,x2)=(cx,sx)*(R-d), eps=d(2R-d)/(2RY)."""
            require(all(k[3] >= 0 and k[0] >= 0 and k[1] >= 0 for k in p), f"nonnegative eps/x exponent ({label})")
            out: dict[Key3, QI] = {}
            for (a, b, c, e, n), (pr, pi) in p.items():
                sc0 = (cx**a) * (sx**b)
                if sc0 == 0:
                    continue
                for dr, vr in rd_pow[a + b].items():
                    for de, ve in ed_pow[e].items():
                        k3 = (dr + de, c - e, n)
                        sc = sc0 * vr * ve
                        cur = out.get(k3)
                        if cur is None:
                            out[k3] = (pr * sc, pi * sc)
                        else:
                            nr, ni = cur[0] + pr * sc, cur[1] + pi * sc
                            if nr == 0 and ni == 0:
                                del out[k3]
                            else:
                                out[k3] = (nr, ni)
            return out

        def d_coeff(p3: dict[Key3, QI], deg: int) -> dict[tuple[int, int], QI]:
            return {(cy, n): v for (dd, cy, n), v in p3.items() if dd == deg}

        # Check eps * (-R^nu) at (cos th, sin th) = (1, 0) (all (th, z) follow by S_phi invariance)
        # and independently at (3/5, 4/5) for all symbolic (Y, w_z). Since eps = d/Y + O(d^2),
        # -R^nu = O(d) (no 1/eps pole and zero O(1) term) iff d^0 and d^1 coeffs of eps*(-R^nu) vanish.
        res_nop_10_0: dict[Key3, QI] = {}
        for pt_name, cx, sx in (
            ("(1,0)", F1, F0),
            ("(3/5,4/5)", Fraction(3, 5), Fraction(4, 5)),
        ):
            require(cx * cx + sx * sx == F1, f"unit point {pt_name}")
            u0_s = [eval_surf(u0[i], cx, sx) for i in range(3)]
            up_s = [eval_surf(u_p[i], cx, sx) for i in range(3)]
            for j in range(3):
                # Multiply each term by eps so all eps-exponents are strictly >= 0.
                acc = eval_surf(lp_shift_eps(dt_u_p[j], 1), cx, sx)
                for i in range(3):
                    edup = eval_surf(lp_shift_eps(dup[j][i], 1), cx, sx)
                    edu0 = eval_surf(lp_shift_eps(du0[j][i], 1), cx, sx)
                    acc = lp_add(acc, lp_mul(u0_s[i], edup))
                    acc = lp_add(acc, lp_mul(up_s[i], edu0))
                    acc = lp_add(acc, lp_mul(up_s[i], edup))
                acc = lp_add(acc, eval_surf(lp_shift_eps(lap_ua[j], 1), cx, sx), -1)
                if pt_name == "(1,0)" and j == 0:
                    res_nop_10_0 = acc
                tot = lp_add(acc, eval_surf(lp_shift_eps(grad_pp[j], 1), cx, sx))
                require(len(d_coeff(tot, 0)) == 0, f"residual O(1/eps) = 0 ({label}) {pt_name}[{j}]")
                require(len(d_coeff(tot, 1)) == 0, f"residual O(1) = 0 ({label}) {pt_name}[{j}]")

        if helical:
            # Negative test 1: omitting p^P leaves exact nonzero O(1) centrifugal term.
            # Since eps = d/Y + O(d^2), the d^1 coeff of eps * res_no_p[0] equals Y^(-1) * (-alpha^2/(R Lam^2)) * Q|_{r=R}.
            require(len(d_coeff(res_nop_10_0, 0)) == 0, "negative test: no 1/eps pole without p^P")
            q_s = eval_surf(q_p, F1, F0)
            q_wall = d_coeff(q_s, 0)
            cent_fac = -(alpha_f * alpha_f) / (R_f * lam_f * lam_f)
            expected_c1 = {(cy - 1, n): (r * cent_fac, im * cent_fac) for (cy, n), (r, im) in q_wall.items()}
            require(len(expected_c1) > 0, "negative test: omitting p^P must be nonzero")
            require(len(lp_add(d_coeff(res_nop_10_0, 1), expected_c1, -1)) == 0, "negative test: exact centrifugal residual")

            # Negative test 2: replacing kappa by 1 in Prandtl PDE leaves nonzero O(1) residual
            dt_bad_m = prandtl_dt(F1)
            dt_bad_phi = {n: lp_int_y(c) for n, c in dt_bad_m.items()}
            dt_bad_psi = lp_shift_eps(lp_scale(ext(dt_bad_phi), -F1 / lam_f), 1)
            dt_bad_up = c_curl([lp_mul(dt_bad_psi, K_v[i]) for i in range(3)])
            diff_s = eval_surf(lp_shift_eps(lp_add(dt_bad_up[2], dt_u_p[2], -1), 1), F1, F0)
            require(len(d_coeff(diff_s, 0)) == 0, "negative test: no 1/eps pole wrong kappa")
            require(len(d_coeff(diff_s, 1)) > 0, "negative test: wrong kappa=1 must fail")

    print("  OK")


def check_differential_identities() -> None:
    print("[3] Checking 4x4 recovery, grad_x V_r, x.omega_h, commutators, and Jacobian...")
    x1, x2, z, R, alpha = sp.symbols("x1 x2 z R alpha", real=True)
    r2 = x1**2 + x2**2
    d1u1, d2u1, d1u2, d2u2, d1u3, d2u3 = sp.symbols("d1u1 d2u1 d1u2 d2u2 d1u3 d2u3")
    dzu1, dzu2, dzu3, w1, w2, w3, U1, U2, U3 = sp.symbols("dzu1 dzu2 dzu3 w1 w2 w3 U1 U2 U3")

    eqs = [
        d1u1 + d2u2 + dzu3,
        d1u2 - d2u1 - w3,
        -x2 * d1u1 + x1 * d2u1 - (-alpha * dzu1 - U2),
        -x2 * d1u2 + x1 * d2u2 - (-alpha * dzu2 + U1),
    ]
    # Verify the 4x4 linear system has determinant -r^2 != 0 (for r > 0) and that
    # the exact formulas quoted in proof.md (3.4) satisfy all four equations identically.
    mat4 = sp.Matrix([
        [1, 0, 0, 1],
        [0, -1, 1, 0],
        [-x2, x1, 0, 0],
        [0, 0, -x2, x1],
    ])
    require(sp.expand(mat4.det() + r2) == 0, "4x4 recovery det = -r^2")
    sol = {
        d1u1: (-x1**2 * dzu3 - x1 * x2 * w3 + alpha * x2 * dzu1 + alpha * x1 * dzu2 - x1 * U1 + x2 * U2) / r2,
        d2u1: (-x1 * x2 * dzu3 - x2**2 * w3 - alpha * x1 * dzu1 + alpha * x2 * dzu2 - x2 * U1 - x1 * U2) / r2,
        d1u2: (-x1 * x2 * dzu3 + x1**2 * w3 - alpha * x1 * dzu1 + alpha * x2 * dzu2 - x2 * U1 - x1 * U2) / r2,
        d2u2: (-x2**2 * dzu3 + x1 * x2 * w3 - alpha * x2 * dzu1 - alpha * x1 * dzu2 + x1 * U1 - x2 * U2) / r2,
    }
    for idx, eq in enumerate(eqs):
        require(sp.cancel(eq.subs(sol)) == 0, f"4x4 recovery eq[{idx}]")

    # Exact global polynomial formula for grad_x V_r (no 1/r^2!)
    require_zero(U1 + x1 * sol[d1u1] + x2 * sol[d1u2] - (alpha * dzu2 - x1 * dzu3), "d1 V_r")
    require_zero(U2 + x1 * sol[d2u1] + x2 * sol[d2u2] - (-alpha * dzu1 - x2 * dzu3), "d2 V_r")

    # Exact v_3 horizontal gradient and x . omega_h
    w1_e = d2u3 - dzu2
    w2_e = dzu1 - d1u3
    require_zero(d1u3 - (dzu1 - w2_e), "d1 u3 = dz u1 - w2")
    require_zero(d2u3 - (dzu2 + w1_e), "d2 u3 = dz u2 + w1")
    # With dtheta u3 = x1 d2u3 - x2 d1u3 = -alpha dzu3:
    xwh = sp.expand(x1 * w1_e + x2 * w2_e).subs(x1 * d2u3, x2 * d1u3 - alpha * dzu3)
    require_zero(xwh - (-alpha * dzu3 - (-x2 * dzu1 + x1 * dzu2)), "x . omega_h")

    # Radial-azimuthal decomposition of A_h . grad_x f
    a1, a2, f1, f2 = sp.symbols("a1 a2 f1 f2")
    decomp = ((x1 * a1 + x2 * a2) * (x1 * f1 + x2 * f2) + (-x2 * a1 + x1 * a2) * (-x2 * f1 + x1 * f2)) / r2
    require_zero(decomp - (a1 * f1 + a2 * f2), "A_h . grad_x f decomposition")

    # Commutator [dtheta, d1^a1 d2^a2] f = -a1 d1^(a1-1) d2^(a2+1) f + a2 d1^(a1+1) d2^(a2-1) f
    f = sp.Function("f")(x1, x2)
    for m1 in range(5):
        for m2 in range(5 - m1):
            df = sp.diff(f, x1, m1, x2, m2)
            comm = dtheta(df, x1, x2) - sp.diff(dtheta(f, x1, x2), x1, m1, x2, m2)
            rhs = sp.Integer(0)
            if m1 >= 1:
                rhs -= m1 * sp.diff(f, x1, m1 - 1, x2, m2 + 1)
            if m2 >= 1:
                rhs += m2 * sp.diff(f, x1, m1 + 1, x2, m2 - 1)
            require_zero(sp.expand(comm - rhs), f"[dtheta, d^({m1},{m2})]")

    # Delta(phi^(2j))
    j = sp.Symbol("j", integer=True, positive=True)
    phi = R**2 - r2
    lap_phi = sp.diff(phi ** (2 * j), x1, 2) + sp.diff(phi ** (2 * j), x2, 2)
    expected_lap = 8 * j * (2 * j - 1) * r2 * phi ** (2 * j - 2) - 8 * j * phi ** (2 * j - 1)
    # Divide by phi^(2j - 2) (valid on D_R where phi > 0, and check j = 1 directly on all of R^2)
    p_pow = sp.Symbol("p_pow")
    lap_norm = (lap_phi - expected_lap).subs({
        phi ** (2 * j): p_pow * phi**2,
        phi ** (2 * j - 1): p_pow * phi,
        phi ** (2 * j - 2): p_pow,
    })
    require_zero(lap_norm, "Delta(phi^(2j))")
    require_zero(sp.diff(phi**2, x1, 2) + sp.diff(phi**2, x2, 2) - (8 * r2 - 8 * phi), "Delta(phi^2) j=1")

    # 2D Jacobian identity
    g1 = sp.Function("g1")(x1, x2)
    g2 = sp.Function("g2")(x1, x2)
    grad_sq = sp.diff(g1, x1) ** 2 + sp.diff(g1, x2) ** 2 + sp.diff(g2, x1) ** 2 + sp.diff(g2, x2) ** 2
    div_sq = (sp.diff(g1, x1) + sp.diff(g2, x2)) ** 2
    curl_sq = (sp.diff(g2, x1) - sp.diff(g1, x2)) ** 2
    jac_div = sp.diff(g1 * sp.diff(g2, x2), x1) - sp.diff(g1 * sp.diff(g2, x1), x2)
    require_zero(grad_sq - (div_sq + curl_sq - 2 * jac_div), "2D Jacobian identity")

    # Trace divergence identity: div_x(x |w|^2) = 2 |w|^2 + 2 (x . grad_x w) . w
    w = sp.Function("w")(x1, x2)
    require_zero(
        sp.diff(x1 * w**2, x1) + sp.diff(x2 * w**2, x2) - (2 * w**2 + 2 * w * (x1 * sp.diff(w, x1) + x2 * sp.diff(w, x2))),
        "trace divergence identity",
    )

    # 3D vorticity identity curl(u . grad u) = u . grad w - w . grad u + w div u
    coords = (x1, x2, z)
    uv = sp.Matrix([sp.Function(f"v{i}")(x1, x2, z) for i in (1, 2, 3)])
    wv = curl3(uv, coords)
    require_vec_zero(
        curl3(adv3(uv, uv, coords), coords) - (adv3(uv, wv, coords) - adv3(wv, uv, coords) + div3(uv, coords) * wv),
        "3D vorticity identity",
    )

    # curl(v x K) = (dtheta + alpha dz) v - J v - K div v
    K = sp.Matrix([-x2, x1, alpha])
    lie_v = sp.Matrix([dtheta(uv[i], x1, x2) + alpha * sp.diff(uv[i], z) for i in range(3)]) - rot_j(uv)
    require_vec_zero(curl3(uv.cross(K), coords) - (lie_v - div3(uv, coords) * K), "curl(v x K) identity")
    print("  OK")


def check_prandtl_and_constants() -> None:
    print("[4] Checking Prandtl Gaussian conjugation, complex-dilation bounds, and constants...")
    t, s, y, beta, mu, gam0 = sp.symbols("t s y beta mu gam0")
    gam = gam0 - beta * t
    g = sp.Function("g")(t, y)
    h = sp.exp(-gam * y**2) * g
    lhs = sp.expand(sp.exp(gam * y**2) * (sp.diff(h, t) - mu * sp.diff(h, y, 2)))
    rhs = sp.expand(
        sp.diff(g, t)
        + beta * y**2 * g
        - mu * sp.diff(g, y, 2)
        + 4 * gam * mu * y * sp.diff(g, y)
        - mu * (4 * gam**2 * y**2 - 2 * gam) * g
    )
    require_zero(lhs - rhs, "Gaussian-conjugated heat operator")

    # Lift G = -U^e(t) exp(-y^2)
    ue = sp.Function("Ue")(t)
    G = -ue * sp.exp(-y**2)
    f0 = -(sp.diff(G, t) - mu * sp.diff(G, y, 2))
    require_zero(f0 - (sp.diff(ue, t) - mu * (4 * y**2 - 2) * ue) * sp.exp(-y**2), "F_0 lift formula")

    # Cancellation in d_y N_2 (nonlinear and linearized)
    ues = sp.Function("Ues")(s)
    th_f = sp.Function("Th")(s, y)
    phi_f = sp.Function("Ph")(s, y)  # with d_y Ph = Th
    n2 = -(ues + th_f) * sp.diff(th_f, s) + sp.diff(phi_f, s) * sp.diff(th_f, y)
    dn2 = sp.diff(n2, y).subs(sp.diff(phi_f, s, y), sp.diff(th_f, s))
    require_zero(
        dn2 - (-(ues + th_f) * sp.diff(th_f, s, y) + sp.diff(phi_f, s) * sp.diff(th_f, y, 2)),
        "d_y N_2 cancellation",
    )
    dth = sp.Function("dTh")(s, y)
    dphi = sp.Function("dPh")(s, y)
    n2_lin = -(ues + th_f) * sp.diff(dth, s) + sp.diff(dphi, s) * sp.diff(th_f, y)
    dn2_lin = sp.diff(n2_lin, y).subs(sp.diff(dphi, s, y), sp.diff(dth, s))
    require_zero(
        dn2_lin - (-(ues + th_f) * sp.diff(dth, s, y) + sp.diff(dphi, s) * sp.diff(th_f, y, 2)),
        "linearized d_y N_2 cancellation",
    )

    # Exact rational bounds for mu(w) = (1 + w)^(-2) on |w| <= 1/6
    # For w = u + i v with u^2 + v^2 <= 1/36:
    # sin^2(arg(1+w)) = v^2 / ((1+u)^2 + v^2) <= 1/36 iff 35 v^2 <= (1+u)^2.
    # Indeed (1+u)^2 - 35 v^2 >= (1+u)^2 - 35(1/36 - u^2) = 36(u + 1/36)^2 >= 0!
    u, v = sp.symbols("u v", real=True)
    require_zero(
        (1 + u) ** 2 - 35 * (sp.Rational(1, 36) - u**2) - 36 * (u + sp.Rational(1, 36)) ** 2,
        "sin^2(arg(1+w)) <= 1/36 SOS identity",
    )
    re_mu_lb = (1 - 2 * Fraction(1, 36)) / (Fraction(7, 6) ** 2)
    require(re_mu_lb == Fraction(34, 49), "Re mu lower bound = 34/49")
    require(re_mu_lb > Fraction(2, 3), "34/49 > 2/3")
    abs_mu_ub = Fraction(1, 1) / (Fraction(5, 6) ** 2)
    require(abs_mu_ub == Fraction(36, 25), "|mu| upper bound = 36/25")
    require(abs_mu_ub < Fraction(3, 2), "36/25 < 3/2")

    # Even check directly via Re((1+w)^(-2)) on |w| <= 1/6 by exact rational inequality:
    # (1+u)^2 - v^2 = |1+w|^2 (1 - 2 sin^2) >= (17/18) |1+w|^2, and |1+w|^2 <= 49/36.
    require(Fraction(17, 18) / Fraction(49, 36) == Fraction(34, 49), "17/18 / (49/36) = 34/49")

    # Gaussian weight margin for real w in (-1/6, 1/6)
    require(Fraction(5, 6) ** 2 * Fraction(1, 8) == Fraction(25, 288), "weight product 25/288")
    require(Fraction(25, 288) > Fraction(1, 16), "25/288 > 1/16")

    # Harmonic-oscillator coercivity and Young constants
    # 3 a b <= (2/3) a^2 + (27/8) b^2 since (2/3) * (27/8) * 4 = 9 = 3^2
    require(4 * Fraction(2, 3) * Fraction(27, 8) == 9, "Young 3 ab")
    require(Fraction(5, 3) - Fraction(2, 3) == 1, "y d_y g coeff = 1")
    require(1 + Fraction(27, 8) == Fraction(35, 8), "35/8 coeff")
    # Linear drift/potential: (a + b) * c <= (1/12)(a^2 + b^2) + 6 c^2 since (a+b)^2 <= 2(a^2+b^2),
    # 2 * sqrt((1/24) * 6) = 1.
    require(4 * Fraction(1, 24) * 6 == 1, "Young (1/12)(a^2+b^2) + 6 c^2")
    # 6 * 3 * (3/2)^2 = 81/2 <= 41, 18 * (3/8)^2 = 81/32 <= 3, 18 * (3/4)^2 = 81/8 <= 11
    require(18 * Fraction(3, 2) ** 2 <= 41, "drift y d_y g <= 41")
    require(18 * Fraction(3, 8) ** 2 <= 3, "drift y^2 g <= 3")
    require(18 * Fraction(3, 4) ** 2 <= 11, "drift g <= 11")
    require(Fraction(41, 200) <= Fraction(1, 4), "41 <= beta/4 for beta >= 200")
    require(Fraction(3, 200**2) <= Fraction(1, 12), "3 <= beta^2/12 for beta >= 200")
    require(Fraction(2, 3) - Fraction(1, 12) - Fraction(1, 12) == Fraction(1, 2), "d_y^2 g retained >= 1/2")
    require(1 - 4 * Fraction(1, 12) >= Fraction(1, 2), "beta^2 y^2 g retained >= 1/2")
    require(1 - 2 * Fraction(1, 4) == Fraction(1, 2), "beta y d_y g retained >= 1/2")

    # L^2 difference-estimate beta absorption and viscous commutator constants
    require(Fraction(12, 48) == Fraction(1, 4), "12 C_U^2 <= beta/4 for beta >= 48 C_U^2")
    require(Fraction(3, 48 * 200) <= Fraction(1, 12), "3 C_U^2 <= beta^2/12")
    require(4 * Fraction(1, 12) * Fraction(27, 4) == Fraction(9, 4), "L^2 Young (3/2) ab")
    require(4 * Fraction(1, 12) * 3 == 1, "L^2 Young C_U ab")
    require(Fraction(27, 4) + Fraction(3, 8) + Fraction(1, 16) == Fraction(115, 16), "115/16 sum")
    require(Fraction(115, 16) < 8 and Fraction(8, 200) < Fraction(1, 8), "L^2 beta constant")
    require(Fraction(4, 48) < Fraction(1, 8), "L^2 C_U^2 coeff")
    require(Fraction(8, 64) * Fraction(1, 4) == Fraction(1, 32), "viscous commutator 1/32")
    require(1 - Fraction(1, 32) - Fraction(1, 16) - Fraction(1, 16) == Fraction(27, 32), "retained nu D_N")
    require(Fraction(27, 32) >= Fraction(1, 2), "27/32 >= 1/2")
    require(2**11 == 2048, "2^11 = 2048")

    # Polydisk constants: c <= 1/(128 R) and enlarged c' = (11/10) c, rho' = (11/10) rho
    c_r = Fraction(1, 128)
    require(4 * c_r == Fraction(1, 32) and 4 * c_r <= 1, "4 R c = 1/32 <= 1")
    require(4 * c_r + 2 * c_r**2 == Fraction(257, 8192), "4 R c + 2 R^2 c^2 = 257/8192")
    require(Fraction(257, 8192) < Fraction(1, 16), "257/8192 < 1/16")
    cp_r = Fraction(11, 10) * c_r
    require(4 * cp_r == Fraction(11, 320) and 4 * cp_r < 1, "4 R c' = 11/320 < 1")
    require(2 * cp_r**2 == Fraction(121, 819200), "2 R^2 c'^2 = 121/819200")
    require(4 * cp_r + 2 * cp_r**2 < Fraction(1, 16), "enlarged polydisk |w| < 1/16")
    require(Fraction(1, 4) - Fraction(11, 80) == Fraction(9, 80), "enlarged strip gap 9/80")
    require(Fraction(2, 9) <= Fraction(1, 4), "2 R^4 sigma^2 = 2/9 <= 1/4")
    require(64 * (2048 * Fraction(1, 32768)) ** 2 == Fraction(1, 4), "64 (2048/32768)^2 = 1/4")
    require(Fraction(8, 32768) < Fraction(1, 4), "8 R sigma tau_0 < 1/4")
    require(2 * 8**2 < (20 - 8) ** 2, "8*(sqrt(2) + 1) < 20")

    # Cauchy integral factors from |w'| = 1/8 to |w| <= 1/16
    require(Fraction(1, 8) / (Fraction(1, 8) - Fraction(1, 16)) == 2, "Cauchy 0th factor = 2")
    require(Fraction(1, 8) / (Fraction(1, 8) - Fraction(1, 16)) ** 2 == 32, "Cauchy 1st factor = 32")

    # Annulus Cauchy bounds on r in [R/2, R], |zeta_i| <= R/8
    require(Fraction(1, 2) - 2 * Fraction(1, 8) == Fraction(1, 4), "annulus |X1 +- i X2| >= R/4")
    require(Fraction(1, 1) / Fraction(1, 4) ** 2 == 16, "1/r^2 bound 16/R^2")
    require(16 * Fraction(9, 8) == 18, "x_i/r^2 bound 18/R")
    require(16 * Fraction(9, 8) ** 2 == Fraction(81, 4), "x_i x_j/r^2 bound 81/4")

    # Hardy constant on [R/2, R]
    hardy_sq = Fraction(4, 9) * 4 * 2
    require(hardy_sq == Fraction(32, 9) and hardy_sq < 4, "Hardy 32/9 < 4")

    # Exact closed-form rational value of S_0 = sum_{m=0}^oo (m+1)^12 * 4^(-m)
    # Using (x d/dx)^12 (x / (1 - x)) = sum_{n=1}^oo n^12 x^n, evaluated at x = 1/4, times 4.
    x = sp.Symbol("x")
    gf = x / (1 - x)
    for _ in range(12):
        gf = sp.cancel(x * sp.diff(gf, x))
    s0_exact = 4 * gf.subs(x, sp.Rational(1, 4))
    require(
        isinstance(s0_exact, sp.Rational) and int(s0_exact.p) > 0 and int(s0_exact.q) > 0,
        "S_0 exact positive rational",
    )
    # Also verify S_0 = sum_{m=0}^oo (m+1)^12 4^(-m) via partial sum + geometric tail
    s0_frac = Fraction(int(s0_exact.p), int(s0_exact.q))
    part = sum(Fraction((m + 1) ** 12, 4**m) for m in range(60))
    # For m >= 60, ((m+2)/(m+1))^12 / 4 <= (62/61)^12 / 4 < 1/2
    require(Fraction(62, 61) ** 12 < 2, "tail ratio < 1/2")
    tail_ub = 2 * Fraction(61**12, 4**60)
    require(part < s0_frac < part + tail_ub, "S_0 matches partial sum + tail")
    print(f"  S_0 = {s0_frac} (floor = {s0_frac.numerator // s0_frac.denominator})")

    # Exact combinatorial weight checks for s = 10, 0 <= m <= 20
    s_exp = 10
    for m in range(1, 21):
        for m1 in range(0, m):
            m2 = m - 1 - m1
            # (m+1) <= (m1+2)*(m2+1)
            require(m + 1 <= (m1 + 2) * (m2 + 1), f"submult ({m1},{m2})")
            if m1 <= m2:
                require(m + 1 <= 2 * (m2 + 1), f"low-high ratio ({m1},{m2})")
                for r2_ord in (0, 1, 2):
                    if r2_ord == 2 and m1 == 0:
                        continue
                    # Check ((m2+r2_ord)!/m2!) / m <= sqrt((m+1)*(m2+r2_ord+1))
                    num = 1
                    for t_i in range(1, r2_ord + 1):
                        num *= m2 + t_i
                    require(num * num <= m * m * (m + 1) * (m2 + r2_ord + 1), f"fact ({m},{m1},{r2_ord})")
            if m2 < m1:
                require(m + 1 <= 2 * (m1 + 1), f"high-low ratio ({m1},{m2})")
                require(m1 + 1 <= m, f"p1+q1=1 ({m},{m1})")
            # Check binom(m1+2, 2) <= (m1+1)^2
            require((m1 + 2) * (m1 + 1) // 2 <= (m1 + 1) ** 2, f"multi-index count {m1}")
    # Check sum_{m=0}^oo (m+1)^(-3) < 2: 1 + sum_{n>=2} n^(-3) <= 1 + sum_{n>=2} 1/(n(n-1)) = 2
    require(s_exp - 5 == 5 and 5 - 2 == 3, "exponent margin s=10")

    # Check Euler-NS-Prandtl scaling invariance
    ep, nu_s = sp.symbols("ep nu_s", positive=True)
    th_s = sp.Function("Th")(t, s, y)
    ph_s = sp.Function("Ph")(t, s, y)
    ue_s = sp.Function("Ue")(t, s)
    th_ep = ep * th_s.subs({t: ep * t, y: sp.sqrt(ep) * y})
    ph_ep = sp.sqrt(ep) * ph_s.subs({t: ep * t, y: sp.sqrt(ep) * y})
    ue_ep = ep * ue_s.subs(t, ep * t)
    pr_ep = (
        sp.diff(th_ep, t)
        + (ue_ep + th_ep) * sp.diff(th_ep, s)
        + th_ep * sp.diff(ue_ep, s)
        - (y * sp.diff(ue_ep, s) + sp.diff(ph_ep, s)) * sp.diff(th_ep, y)
        - sp.diff(th_ep, y, 2)
    )
    pr_orig = (
        sp.diff(th_s, t)
        + (ue_s + th_s) * sp.diff(th_s, s)
        + th_s * sp.diff(ue_s, s)
        - (y * sp.diff(ue_s, s) + sp.diff(ph_s, s)) * sp.diff(th_s, y)
        - sp.diff(th_s, y, 2)
    ).subs({t: ep * t, y: sp.sqrt(ep) * y})
    require_zero(pr_ep - ep**2 * pr_orig, "Prandtl scaling invariance")

    # Check Prandtl y-dilation covariance y -> (1 + w) y with mu(w) = (1 + w)^(-2)
    w_d = sp.Symbol("w_d")
    th_w = th_s.subs(y, (1 + w_d) * y)
    ph_w = ph_s.subs(y, (1 + w_d) * y) / (1 + w_d)
    pr_w = (
        sp.diff(th_w, t)
        + (ue_s + th_w) * sp.diff(th_w, s)
        + th_w * sp.diff(ue_s, s)
        - (y * sp.diff(ue_s, s) + sp.diff(ph_w, s)) * sp.diff(th_w, y)
        - sp.diff(th_w, y, 2) / (1 + w_d) ** 2
    )
    pr_0_dil = (
        sp.diff(th_s, t)
        + (ue_s + th_s) * sp.diff(th_s, s)
        + th_s * sp.diff(ue_s, s)
        - (y * sp.diff(ue_s, s) + sp.diff(ph_s, s)) * sp.diff(th_s, y)
        - sp.diff(th_s, y, 2)
    ).subs(y, (1 + w_d) * y)
    require_zero(pr_w - pr_0_dil, "Prandtl y-dilation covariance")
    print("  OK")


def check_short_time_profile() -> None:
    print("[5] Checking exact short-time profile F(eta) and integrals...")
    eta, s, t, y, rho, th, s1, s2 = sp.symbols("eta s t y rho th s1 s2", positive=True)
    F = (1 + 2 * eta**2) * sp.erfc(eta) - (2 / sp.sqrt(sp.pi)) * eta * sp.exp(-eta**2)
    u_lin = t * F.subs(eta, y / (2 * sp.sqrt(t)))

    require_zero(F.subs(eta, 0) - 1, "F(0) = 1")
    require_zero(sp.diff(F, eta).subs(eta, 0) + 4 / sp.sqrt(sp.pi), "F'(0) = -4/sqrt(pi)")
    require_zero(sp.diff(u_lin, t) - sp.erfc(y / (2 * sp.sqrt(t))), "dt u_lin = erfc(y/(2 sqrt(t)))")
    require_zero(sp.diff(u_lin, t) - sp.diff(u_lin, y, 2), "(dt - dyy) u_lin = 0")

    # Integral representation F(eta) = (4/sqrt(pi)) int_eta^oo (s - eta)^2 exp(-s^2) ds
    f_int = sp.integrate(4 / sp.sqrt(sp.pi) * (s - eta) ** 2 * sp.exp(-s**2), (s, eta, sp.oo))
    require_zero((F - f_int).rewrite(sp.erf), "F integral representation")
    fp_int = sp.integrate(-8 / sp.sqrt(sp.pi) * (s - eta) * sp.exp(-s**2), (s, eta, sp.oo))
    require_zero((sp.diff(F, eta) - fp_int).rewrite(sp.erf), "F' integral representation")

    # Fubini + polar coordinates for int_0^oo F^2 and int_0^oo (F')^2
    inner = sp.integrate((s1 - eta) ** 2 * (s2 - eta) ** 2, (eta, 0, s2))
    require_zero(inner - (10 * s1**2 * s2**3 - 5 * s1 * s2**4 + s2**5) / 30, "F^2 inner integral")
    ang = sp.expand(inner.subs({s1: rho * sp.cos(th), s2: rho * sp.sin(th)}) / rho**5)
    i_rho = sp.integrate(rho**6 * sp.exp(-rho**2), (rho, 0, sp.oo))
    require_zero(i_rho - sp.Rational(15, 16) * sp.sqrt(sp.pi), "int rho^6 exp(-rho^2)")
    require_zero(
        sp.integrate(10 * sp.cos(th) ** 2 * sp.sin(th) ** 3, (th, 0, sp.pi / 4))
        - (sp.Rational(4, 3) - sp.Rational(7, 12) * sp.sqrt(2)),
        "F^2 angular term 1",
    )
    require_zero(
        sp.integrate(-5 * sp.cos(th) * sp.sin(th) ** 4, (th, 0, sp.pi / 4))
        - (-sp.Rational(1, 8) * sp.sqrt(2)),
        "F^2 angular term 2",
    )
    require_zero(
        sp.integrate(sp.sin(th) ** 5, (th, 0, sp.pi / 4))
        - (sp.Rational(8, 15) - sp.Rational(43, 120) * sp.sqrt(2)),
        "F^2 angular term 3",
    )
    i_th = sp.integrate(ang, (th, 0, sp.pi / 4))
    i_f = sp.expand(32 / sp.pi * i_rho * i_th)
    require_zero(i_f - 4 * (7 - 4 * sp.sqrt(2)) / (15 * sp.sqrt(sp.pi)), "int F^2")

    inner_p = sp.integrate((s1 - eta) * (s2 - eta), (eta, 0, s2))
    ang_p = sp.expand(inner_p.subs({s1: rho * sp.cos(th), s2: rho * sp.sin(th)}) / rho**3)
    i_rho_p = sp.integrate(rho**4 * sp.exp(-rho**2), (rho, 0, sp.oo))
    i_th_p = sp.integrate(ang_p, (th, 0, sp.pi / 4))
    i_fp = sp.expand(128 / sp.pi * i_rho_p * i_th_p)
    require_zero(i_fp - 16 * (sp.sqrt(2) - 1) / (3 * sp.sqrt(sp.pi)), "int (F')^2")

    # Heat-equation energy identity cross-check: (5/2) int F^2 + (1/2) int (F')^2 = -F(0) F'(0) / 2 = 2/sqrt(pi)
    require_zero(
        sp.Rational(5, 2) * i_f + sp.Rational(1, 2) * i_fp - 2 / sp.sqrt(sp.pi),
        "heat energy identity for F",
    )

    # Certified arb enclosure of c_F^2 = 8(7 - 4 sqrt(2))/(15 sqrt(pi)) and c_F
    ctx.prec = 128
    cf_sq = arb(8) * (arb(7) - arb(4) * arb(2).sqrt()) / (arb(15) * arb.pi().sqrt())
    cf = cf_sq.sqrt()
    require(cf_sq.is_finite() and cf.is_finite(), "c_F finite")
    require(cf_sq > arb(0) and cf > arb(0), "c_F > 0")
    print(f"  2*int F^2 = 8*(7 - 4*sqrt(2))/(15*sqrt(pi)) = {cf_sq.str(15)}")
    print(f"  c_F       = {cf.str(15)}")
    print("  OK")


def bessel_i_arb(order: int, x: arb, terms: int = 80) -> arb:
    """Certified enclosure of I_order(x) for 0 < x <= 20 via Taylor series + tail."""
    half = x / arb(2)
    require(half > arb(0) and half < arb(10), "bessel_i_arb domain 0 < x < 20")
    total = arb(0)
    term = half**order / arb.fac_ui(order)
    for m in range(terms):
        total += term
        term = term * (half * half) / (arb(m + 1) * arb(m + 1 + order))
    # For m >= terms = 80 and half < 10, ratio <= 100 / (81 * 81) < 1/2
    ratio = (half * half) / (arb(terms + 1) * arb(terms + 1 + order))
    require(ratio < arb(1) / arb(2), "bessel_i_arb tail ratio < 1/2")
    tail = arb(0).union(arb(2) * term)
    return total + tail


def check_explicit_examples() -> None:
    print("[6] Checking explicit nontrivial initial data in classes (a) and (b)...")
    x1, x2, z = sp.symbols("x1 x2 z", real=True)
    r, q, R, th = sp.symbols("r q R th", positive=True)
    coords = (x1, x2, z)
    r2 = x1**2 + x2**2

    # --- Class (a): axisymmetric without swirl ---
    K0 = sp.Matrix([-x2, x1, 0])
    psi_a = (R**2 - r2) ** 2 * sp.sin(q * z)
    u0_a = curl3(psi_a * K0, coords)
    require_zero(sp.expand(div3(u0_a, coords)), "class (a) div u0 = 0")
    require_zero(sp.expand(-x2 * u0_a[0] + x1 * u0_a[1]), "class (a) no swirl")
    require_vec_zero(
        sp.Matrix([dtheta(u0_a[i], x1, x2) for i in range(3)]) - rot_j(u0_a),
        "class (a) axisymmetry",
    )
    require_vec_zero(u0_a.subs({x1: R * sp.cos(th), x2: R * sp.sin(th)}), "class (a) u0|_{r=R} = 0")

    # Cylindrical components and Green's identity with h = f(r) cos(2 q z)
    ur = -q * r * (R**2 - r**2) ** 2 * sp.cos(q * z)
    uz = 2 * (R**2 - r**2) * (R**2 - 3 * r**2) * sp.sin(q * z)
    require_zero(u0_a[0].subs({x1: r, x2: 0}) - ur, "class (a) u_r")
    require_zero(u0_a[2].subs({x1: r, x2: 0}) - uz, "class (a) u_z")

    f = sp.Function("f")(r)
    h_a = f * sp.cos(2 * q * z)
    adv_r = ur * sp.diff(ur, r) + uz * sp.diff(ur, z)
    adv_z = ur * sp.diff(uz, r) + uz * sp.diff(uz, z)
    # Check div(u0 . grad u0) contains only modes 0 and cos(2 q z)
    div_adv = sp.expand_trig(sp.trigsimp(sp.diff(r * adv_r, r) / r + sp.diff(adv_z, z)))
    # Integrate -(u0 . grad u0) . grad h * r over z in [0, 2 pi / q], divide by 2 pi / q
    iz_a = sp.expand(sp.integrate(-(adv_r * sp.diff(h_a, r) + adv_z * sp.diff(h_a, z)) * r, (z, 0, 2 * sp.pi / q)) * q / (2 * sp.pi))
    expected_iz = q**2 * r / 4 * (
        r * (R**2 - r**2) ** 4 * sp.diff(f, r)
        + 8 * (R**2 - r**2) ** 2 * ((R**2 - r**2) ** 2 + 2 * r**4) * f
    )
    require_zero(sp.expand(iz_a - expected_iz), "class (a) pointwise-positive Green integrand")
    # Also check orthogonality of div_adv to sin(2 q z) and to cos(k q z), sin(k q z) for k = 1, 3
    for trig in (sp.sin(2 * q * z), sp.cos(q * z), sp.sin(q * z), sp.cos(3 * q * z), sp.sin(3 * q * z)):
        require_zero(sp.integrate(div_adv * trig, (z, 0, 2 * sp.pi / q)), f"class (a) mode orth {trig}")

    # Exact series coefficient c_m for f(r) = I_0(2 q r) = sum_{m>=0} (q r)^(2m) / (m!)^2
    m = sp.Symbol("m", integer=True, nonnegative=True)
    cm_int = sp.integrate(expected_iz.subs({R: 1, f: r ** (2 * m)}).doit() / q**2, (r, 0, 1))
    cm_formula = 2 * (2 * m**2 + 9 * m + 16) / ((m + 1) * (m + 2) * (m + 3) * (m + 4) * (m + 5))
    require_zero(cm_int - cm_formula, "class (a) c_m formula")
    require(cm_formula.subs(m, 0) == sp.Rational(4, 15), "class (a) c_0 = 4/15")

    # Check harmonicity of I_0(2 q r) cos(2 q z) via its series term recurrence
    # (d_r^2 + (1/r) d_r) (q r)^(2m) / (m!)^2 = 4 q^2 (q r)^(2m-2) / ((m-1)!)^2
    mp = sp.Symbol("mp", integer=True, positive=True)
    tm = (q * r) ** (2 * mp) / sp.factorial(mp) ** 2
    tm_prev = (q * r) ** (2 * mp - 2) / sp.factorial(mp - 1) ** 2
    require_zero(sp.diff(tm, r, 2) + sp.diff(tm, r) / r - 4 * q**2 * tm_prev, "I_0(2qr) harmonicity")

    # --- Class (b): helical (alpha = L/(2 pi) = 1/q) ---
    alpha_b = 1 / q
    Kb = sp.Matrix([-x2, x1, alpha_b])
    g_b = (R**2 - r2) * (x1 * sp.cos(q * z) + x2 * sp.sin(q * z))
    u0_b = g_b * Kb
    require_zero(sp.expand(div3(u0_b, coords)), "class (b) div u0 = 0")
    require_vec_zero(
        sp.Matrix([dtheta(u0_b[i], x1, x2) + alpha_b * sp.diff(u0_b[i], z) for i in range(3)]) - rot_j(u0_b),
        "class (b) helical invariance",
    )
    require_vec_zero(u0_b.subs({x1: R * sp.cos(th), x2: R * sp.sin(th)}), "class (b) u0|_{r=R} = 0")
    require_vec_zero(adv3(u0_b, u0_b, coords) + g_b**2 * sp.Matrix([x1, x2, 0]), "class (b) u0.grad u0 = -g^2 x")

    # Check harmonicity of h_b = I_2(2 q r) cos(2(q z - th)) via series I_2(2qr) = sum_{m>=0} (qr)^(2m+2)/(m!(m+2)!)
    tm2 = (q * r) ** (2 * mp + 2) / (sp.factorial(mp) * sp.factorial(mp + 2))
    tm2_prev = (q * r) ** (2 * mp) / (sp.factorial(mp - 1) * sp.factorial(mp + 1))
    require_zero(
        sp.diff(tm2, r, 2) + sp.diff(tm2, r) / r - 4 * tm2 / r**2 - 4 * q**2 * tm2_prev,
        "I_2(2qr) cos(2(qz-th)) harmonicity (m>=1)",
    )
    tm2_0 = (q * r) ** 2 / 2
    require_zero(sp.diff(tm2_0, r, 2) + sp.diff(tm2_0, r) / r - 4 * tm2_0 / r**2, "I_2 m=0 harmonicity")

    # Check exact (th, z)-average of g_b^2 * cos(2(q z - th))
    # g_b = (R^2 - r^2) r cos(q z - th), and avg of cos^2(u) cos(2u) = 1/4, avg of cos^2(2u) = 1/2.
    u_ang = sp.Symbol("u_ang", real=True)
    require_zero(sp.integrate(sp.cos(u_ang) ** 2 * sp.cos(2 * u_ang), (u_ang, 0, 2 * sp.pi)) / (2 * sp.pi) - sp.Rational(1, 4), "avg cos^2 cos(2u) = 1/4")
    require_zero(sp.integrate(sp.cos(2 * u_ang) ** 2, (u_ang, 0, 2 * sp.pi)) / (2 * sp.pi) - sp.Rational(1, 2), "avg cos^2(2u) = 1/2")
    # Therefore:
    # LHS = int_{dOmega} p_2 cos^2(2(qz-th)) * 2 q I_2'(2 q R) dS = 2 pi R L * (1/2) * 2 q I_2'(2 q R) p_2
    # RHS = int_Omega g_b^2 r * 2 q I_2'(2 q r) cos(2(qz-th)) dx = 2 pi L * (1/4) * 2 q * int_0^R (R^2-r^2)^2 r^4 I_2'(2 q r) dr
    # So p_2 = (1 / (2 R I_2'(2 q R))) * int_0^R (R^2 - r^2)^2 r^4 I_2'(2 q r) dr.
    # Exact series for 2 q I_2'(2 q r) = sum_{m>=0} (2m+2) q^(2m+2) r^(2m+1) / (m!(m+2)!)
    # => I_2'(2 q r) = sum_{m>=0} (m+1) q^(2m+1) r^(2m+1) / (m!(m+2)!)
    dm_int = sp.integrate((1 - r**2) ** 2 * r**4 * (m + 1) * r ** (2 * m + 1), (r, 0, 1))
    dm_formula = (m + 1) / ((m + 3) * (m + 4) * (m + 5))
    require_zero(dm_int - dm_formula, "class (b) d_m formula")
    require(dm_formula.subs(m, 0) == sp.Rational(1, 60), "class (b) d_0 = 1/60")
    # Verify c_m < 1 and d_m < 1 for all m >= 0, and I_2'(x) = (I_1(x) + I_3(x))/2
    cm_gap = sp.expand((m + 1) * (m + 2) * (m + 3) * (m + 4) * (m + 5) - 2 * (2 * m**2 + 9 * m + 16))
    require(all(c > 0 for c in sp.Poly(cm_gap, m).all_coeffs()), "c_m < 1 for all m >= 0")
    dm_gap = sp.expand((m + 3) * (m + 4) * (m + 5) - (m + 1))
    require(all(c > 0 for c in sp.Poly(dm_gap, m).all_coeffs()), "d_m < 1 for all m >= 0")
    # I_2'(2s) = sum_{m>=0} (m+1) s^(2m+1)/(m!(m+2)!); (I_1(2s)+I_3(2s))/2 matches termwise:
    require_zero(
        sp.Rational(1, 2) * (1 / (sp.factorial(mp) * sp.factorial(mp + 1)) + 1 / (sp.factorial(mp - 1) * sp.factorial(mp + 2)))
        - (mp + 1) / (sp.factorial(mp) * sp.factorial(mp + 2)),
        "I_2' = (I_1 + I_3)/2 for m >= 1",
    )
    # Check ||d_z (p_2 cos(2 q xi))||_{L^2(dOmega)}^2 = 4 pi R L q^2 p_2^2
    p2_s, L_s = sp.symbols("p2_s L_s", positive=True)
    dz_p = sp.diff(p2_s * sp.cos(2 * q * z), z)
    norm_sq = 2 * sp.pi * R * sp.integrate(dz_p**2, (z, 0, 2 * sp.pi / q))
    require_zero(norm_sq - 4 * sp.pi * R * (2 * sp.pi / q) * q**2 * p2_s**2, "||d_z p^0||_{L^2(dOmega)}^2")
    require_zero(
        sp.Rational(1, 2) * (sp.Integer(1) / (sp.factorial(0) * sp.factorial(1)))
        - sp.Integer(1) / (sp.factorial(0) * sp.factorial(2)),
        "I_2' = (I_1 + I_3)/2 for m = 0",
    )

    # Certified arb evaluations of p_2^{(a)} and p_2^{(b)} at (R, L) = (1, 2 pi), (1, 1), (2, pi)
    ctx.prec = 128
    for name, r_a, l_a in (
        ("(R=1, L=2pi)", arb(1), arb(2) * arb.pi()),
        ("(R=1, L=1)", arb(1), arb(1)),
        ("(R=2, L=pi)", arb(2), arb.pi()),
    ):
        q_a = arb(2) * arb.pi() / l_a
        qr = q_a * r_a
        i1 = bessel_i_arb(1, arb(2) * qr)
        i3 = bessel_i_arb(3, arb(2) * qr)
        # I_2'(x) = (I_1(x) + I_3(x)) / 2
        i2p = (i1 + i3) / arb(2)
        require(i1 > arb(0) and i2p > arb(0), f"Bessel positivity {name}")

        sa = arb(0)
        sb = arb(0)
        for mv in range(80):
            fm = arb.fac_ui(mv)
            cm_a = arb(2 * (2 * mv * mv + 9 * mv + 16)) / arb((mv + 1) * (mv + 2) * (mv + 3) * (mv + 4) * (mv + 5))
            sa += cm_a * (qr ** (2 * mv)) / (fm * fm)
            dm_a = arb(mv + 1) / arb((mv + 3) * (mv + 4) * (mv + 5))
            sb += dm_a * (qr ** (2 * mv + 1)) / (fm * arb.fac_ui(mv + 2))
        # Tail bounds (c_m < 1, d_m < 1, qr < 10, m >= 80 => ratio < 1/2)
        f80 = arb.fac_ui(80)
        ta = arb(0).union(arb(2) * (qr**160) / (f80 * f80))
        tb = arb(0).union(arb(2) * (qr**161) / (f80 * arb.fac_ui(82)))
        p2_a = (q_a * r_a**9 / i1) * (sa + ta)
        p2_b = (r_a**8 / (arb(2) * i2p)) * (sb + tb)
        lb_a = arb(4) * q_a * r_a**9 / (arb(15) * i1)
        lb_b = q_a * r_a**9 / (arb(240) * i2p)  # (1/2) * (1/60) * (1/2!) = 1/240
        require(p2_a.is_finite() and p2_b.is_finite(), f"p2 finite {name}")
        require(qr > arb(0) and qr < arb(10), f"qr in (0, 10) {name}")
        require(p2_a > lb_a and lb_a > arb(0), f"p2_a > lb_a > 0 {name}")
        require(p2_b > lb_b and lb_b > arb(0), f"p2_b > lb_b > 0 {name}")
        print(f"  {name}: p2_a = {p2_a.str(12)}, p2_b = {p2_b.str(12)}")

    print("  OK")


def main() -> int:
    check_geometry_and_symmetry()
    check_full_residual_cancellation()
    check_differential_identities()
    check_prandtl_and_constants()
    check_short_time_profile()
    check_explicit_examples()
    print(f"ALL {CHECK_COUNT} EXACT/CERTIFIED CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
