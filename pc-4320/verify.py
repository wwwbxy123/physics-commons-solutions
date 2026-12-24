"""Standalone offline verifier for PC-4320 (exact rational, symbolic, and ball arithmetic).

Uses only the Python standard library (fractions, sys), SymPy, and python-flint
(fmpq, fmpq_mat, arb, acb, ctx). Contains no floating-point literals, no float
conversions, and no assert statements.
"""

from fractions import Fraction
import sys

import flint
from flint import acb, arb, ctx, fmpq, fmpq_mat
import sympy as sp
from sympy.combinatorics import Permutation


CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean assertion raising RuntimeError on failure."""
    global CHECK_COUNT
    if type(cond) is not bool or cond is False:
        raise RuntimeError("verification check failed: " + msg)
    CHECK_COUNT += 1


def require_zero(expr, msg):
    """Require a SymPy expression to expand identically to zero."""
    val = sp.expand(expr)
    require(val == sp.Integer(0), f"{msg} (got {val})")


def require_pos(val, msg):
    """Require an arb ball to be finite and strictly positive."""
    require(val.is_finite() and val > arb(0), f"{msg} (got {val.str(8)})")


def iv(lo, hi):
    """Rigorous finite arb hull enclosing [lo, hi]."""
    if lo.is_finite() is not True or hi.is_finite() is not True:
        raise RuntimeError("verification check failed: non-finite iv endpoint")
    hull = lo.union(hi)
    if hull.is_finite() is not True:
        raise RuntimeError("verification check failed: non-finite iv hull")
    return hull


def update_min_lb(cur, val, msg):
    """Track the minimum finite lower bound of an arb ball (for display only)."""
    lb = val.lower()
    if val.is_finite() is not True or lb.is_finite() is not True:
        raise RuntimeError(f"verification check failed: non-finite {msg}")
    if cur is None:
        return lb
    if cur.is_finite() is not True:
        raise RuntimeError(f"verification check failed: non-finite {msg}")
    if lb.is_finite() and cur.is_finite() and lb < cur:
        return lb
    return cur


# ---------------------------------------------------------------------------
# Section 1: Theorem 1 — Untwisting action T_A and model metric g_{C,0}
# ---------------------------------------------------------------------------


def j_zero(deg):
    z0 = sp.Integer(0)
    return [(z0, z0, z0) for _ in range(deg + 1)]


def j_const(c0, cx, cy, deg):
    out = j_zero(deg)
    out[0] = (sp.sympify(c0), sp.sympify(cx), sp.sympify(cy))
    return out


def j_add(ja, jb, deg):
    return [
        (ja[k][0] + jb[k][0], ja[k][1] + jb[k][1], ja[k][2] + jb[k][2])
        for k in range(deg + 1)
    ]


def j_sub(ja, jb, deg):
    return [
        (ja[k][0] - jb[k][0], ja[k][1] - jb[k][1], ja[k][2] - jb[k][2])
        for k in range(deg + 1)
    ]


def j_scale(sc, ja, deg):
    return [
        (sc * ja[k][0], sc * ja[k][1], sc * ja[k][2])
        for k in range(deg + 1)
    ]


def j_mul(ja, jb, deg):
    out = []
    for k in range(deg + 1):
        c0 = sp.Integer(0)
        cx = sp.Integer(0)
        cy = sp.Integer(0)
        for i in range(k + 1):
            a0, ax, ay = ja[i]
            b0, bx, by = jb[k - i]
            if a0 != 0 and b0 != 0:
                c0 += a0 * b0
            if a0 != 0 and bx != 0:
                cx += a0 * bx
            if ax != 0 and b0 != 0:
                cx += ax * b0
            if a0 != 0 and by != 0:
                cy += a0 * by
            if ay != 0 and b0 != 0:
                cy += ay * b0
        out.append((sp.expand(c0), sp.expand(cx), sp.expand(cy)))
    return out


def j_deriv(ja, deg):
    out = []
    z0 = sp.Integer(0)
    for k in range(deg + 1):
        if k + 1 < len(ja):
            a0, ax, ay = ja[k + 1]
            out.append(((k + 1) * a0, (k + 1) * ax, (k + 1) * ay))
        else:
            out.append((z0, z0, z0))
    return out


def check_untwisting_case(is_model):
    lam_c, c_par = sp.symbols("L C")
    a1, a2, a11, a12, a22 = sp.symbols("a1 a2 a11 a12 a22")
    max_s = 3 if is_model else 2
    deg = max_s + 1
    r_j = j_zero(deg)
    r_j[1] = (sp.Integer(1), sp.Integer(0), sp.Integer(0))
    x_j = j_zero(deg)
    x_j[0] = (sp.Integer(0), sp.Integer(1), sp.Integer(0))
    x_j[1] = (-a1, -a11, -a12)
    y_j = j_zero(deg)
    y_j[0] = (sp.Integer(0), sp.Integer(0), sp.Integer(1))
    y_j[1] = (-a2, -a12, -a22)
    v_j = j_zero(deg)
    v_j[1] = (
        -sp.Rational(1, 2) * (a1 * a1 + a2 * a2),
        -(a1 * a11 + a2 * a12),
        -(a1 * a12 + a2 * a22),
    )

    f3, f3x, f3y = sp.symbols("f3 f3x f3y")
    h1, h2, h1x, h1y, h2x, h2y = sp.symbols("h1 h2 h1x h1y h2x h2y")
    k11, k12, k22 = sp.symbols("k11 k12 k22")
    k11x, k11y, k12x, k12y, k22x, k22y = sp.symbols(
        "k11x k11y k12x k12y k22x k22y"
    )

    def metric_jets(rj, xj, yj, d):
        one = j_const(1, 0, 0, d)
        r2 = j_mul(rj, rj, d)
        r3 = j_mul(r2, rj, d)
        r4 = j_mul(r3, rj, d)
        rho2 = j_add(j_mul(xj, xj, d), j_mul(yj, yj, d), d)
        rho4 = j_mul(rho2, rho2, d)
        # Conformal metric (1 + (L/4)(x^2+y^2))^{-2} (dx^2+dy^2), Gauss curvature L.
        om = j_add(
            j_sub(one, j_scale(lam_c * sp.Rational(1, 2), rho2, d), d),
            j_scale(lam_c * lam_c * sp.Rational(3, 16), rho4, d),
            d,
        )
        fac_dom = j_add(
            j_const(-lam_c, 0, 0, d),
            j_scale(lam_c * lam_c * sp.Rational(3, 4), rho2, d),
            d,
        )
        domx = j_mul(fac_dom, xj, d)
        domy = j_mul(fac_dom, yj, d)
        if is_model:
            ph = j_add(
                j_sub(
                    j_scale(lam_c, r2, d),
                    j_scale(c_par * lam_c * sp.Rational(1, 3), r3, d),
                    d,
                ),
                j_scale(c_par * c_par * lam_c * sp.Rational(1, 6), r4, d),
                d,
            )
            b1 = j_zero(d)
            b2 = j_zero(d)
            sc = j_add(
                j_add(one, j_scale(c_par, rj, d), d),
                j_scale(c_par * c_par * sp.Rational(1, 4), r2, d),
                d,
            )
            m11 = j_mul(sc, om, d)
            m12 = j_zero(d)
            m22 = m11
            dm11x = j_mul(sc, domx, d)
            dm11y = j_mul(sc, domy, d)
            dm12x = j_zero(d)
            dm12y = j_zero(d)
            dm22x = dm11x
            dm22y = dm11y
            dphx = j_zero(d)
            dphy = j_zero(d)
            db1x = j_zero(d)
            db1y = j_zero(d)
            db2x = j_zero(d)
            db2y = j_zero(d)
        else:
            f3j = j_add(
                j_const(f3, 0, 0, d),
                j_add(j_scale(f3x, xj, d), j_scale(f3y, yj, d), d),
                d,
            )
            ph = j_add(
                j_scale(lam_c, r2, d),
                j_scale(sp.Rational(1, 6), j_mul(f3j, r3, d), d),
                d,
            )
            dphx = j_scale(f3x * sp.Rational(1, 6), r3, d)
            dphy = j_scale(f3y * sp.Rational(1, 6), r3, d)
            h1j = j_add(
                j_const(h1, 0, 0, d),
                j_add(j_scale(h1x, xj, d), j_scale(h1y, yj, d), d),
                d,
            )
            h2j = j_add(
                j_const(h2, 0, 0, d),
                j_add(j_scale(h2x, xj, d), j_scale(h2y, yj, d), d),
                d,
            )
            b1 = j_scale(sp.Rational(1, 2), j_mul(h1j, r2, d), d)
            b2 = j_scale(sp.Rational(1, 2), j_mul(h2j, r2, d), d)
            db1x = j_scale(h1x * sp.Rational(1, 2), r2, d)
            db1y = j_scale(h1y * sp.Rational(1, 2), r2, d)
            db2x = j_scale(h2x * sp.Rational(1, 2), r2, d)
            db2y = j_scale(h2y * sp.Rational(1, 2), r2, d)
            k11j = j_add(
                j_const(k11, 0, 0, d),
                j_add(j_scale(k11x, xj, d), j_scale(k11y, yj, d), d),
                d,
            )
            k12j = j_add(
                j_const(k12, 0, 0, d),
                j_add(j_scale(k12x, xj, d), j_scale(k12y, yj, d), d),
                d,
            )
            k22j = j_add(
                j_const(k22, 0, 0, d),
                j_add(j_scale(k22x, xj, d), j_scale(k22y, yj, d), d),
                d,
            )
            m11 = j_add(om, j_mul(rj, k11j, d), d)
            m12 = j_mul(rj, k12j, d)
            m22 = j_add(om, j_mul(rj, k22j, d), d)
            dm11x = j_add(domx, j_scale(k11x, rj, d), d)
            dm11y = j_add(domy, j_scale(k11y, rj, d), d)
            dm12x = j_scale(k12x, rj, d)
            dm12y = j_scale(k12y, rj, d)
            dm22x = j_add(domx, j_scale(k22x, rj, d), d)
            dm22y = j_add(domy, j_scale(k22y, rj, d), d)
        return (
            ph, b1, b2, m11, m12, m22,
            dphx, dphy, db1x, db1y, db2x, db2y,
            dm11x, dm11y, dm12x, dm12y, dm22x, dm22y,
        )

    for k in range(2, max_s + 1):
        d = k - 1
        rp = j_deriv(r_j, d)
        xp = j_deriv(x_j, d)
        yp = j_deriv(y_j, d)
        vp = j_deriv(v_j, d)
        (
            ph, b1, b2, m11, m12, m22,
            dphx, dphy, db1x, db1y, db2x, db2y,
            dm11x, dm11y, dm12x, dm12y, dm22x, dm22y,
        ) = metric_jets(r_j, x_j, y_j, d)
        pv = j_add(
            j_add(j_mul(ph, vp, d), rp, d),
            j_add(j_mul(b1, xp, d), j_mul(b2, yp, d), d),
            d,
        )
        r_j[k] = tuple(sp.expand(-u * sp.Rational(1, k)) for u in pv[k - 1])
        px = j_add(j_mul(b1, vp, d), j_add(j_mul(m11, xp, d), j_mul(m12, yp, d), d), d)
        py = j_add(j_mul(b2, vp, d), j_add(j_mul(m12, xp, d), j_mul(m22, yp, d), d), d)
        d2 = k - 2
        vp2 = j_mul(vp, vp, d2)
        xp2 = j_mul(xp, xp, d2)
        yp2 = j_mul(yp, yp, d2)
        xpyp = j_mul(xp, yp, d2)
        xpvp = j_mul(xp, vp, d2)
        ypvp = j_mul(yp, vp, d2)

        def make_rhs(dp, db1, db2, dm11, dm12, dm22):
            acc = j_mul(dp, vp2, d2)
            acc = j_add(acc, j_scale(2, j_add(j_mul(db1, xpvp, d2), j_mul(db2, ypvp, d2), d2), d2), d2)
            acc = j_add(acc, j_add(j_mul(dm11, xp2, d2), j_mul(dm22, yp2, d2), d2), d2)
            acc = j_add(acc, j_scale(2, j_mul(dm12, xpyp, d2), d2), d2)
            return j_scale(sp.Rational(1, 2), acc, d2)

        rx = make_rhs(dphx, db1x, db2x, dm11x, dm12x, dm22x)
        ry = make_rhs(dphy, db1y, db2y, dm11y, dm12y, dm22y)
        inv_kk = sp.Rational(1, k * (k - 1))
        x_j[k] = tuple(sp.expand((rx[d2][i] - (k - 1) * px[d][i]) * inv_kk) for i in range(3))
        y_j[k] = tuple(sp.expand((ry[d2][i] - (k - 1) * py[d][i]) * inv_kk) for i in range(3))
        rp = j_deriv(r_j, d)
        xp = j_deriv(x_j, d)
        yp = j_deriv(y_j, d)
        bx = j_add(j_mul(b1, xp, d), j_mul(b2, yp, d), d)
        lag2 = j_mul(vp, j_add(j_add(j_const(1, 0, 0, d), rp, d), bx, d), d)
        lag2 = j_add(lag2, j_mul(m11, j_mul(xp, xp, d), d), d)
        lag2 = j_add(lag2, j_scale(2, j_mul(m12, j_mul(xp, yp, d), d), d), d)
        lag2 = j_add(lag2, j_mul(m22, j_mul(yp, yp, d), d), d)
        v_j[k] = tuple(sp.expand(-u * sp.Rational(1, 2 * k)) for u in lag2[d])

    ph, b1, b2, m11, m12, m22 = metric_jets(r_j, x_j, y_j, deg)[:6]
    s = sp.Symbol("s")

    def spoly(jj, idx, d_lim):
        return sum(jj[k][idx] * s**k for k in range(d_lim + 1))

    ph0 = spoly(ph, 0, deg)
    b10 = spoly(b1, 0, max_s)
    b20 = spoly(b2, 0, max_s)
    m110 = spoly(m11, 0, max_s - 1)
    m120 = spoly(m12, 0, max_s - 1)
    m220 = spoly(m22, 0, max_s - 1)
    wv = [a1 + spoly(v_j, 1, max_s), a2 + spoly(v_j, 2, max_s)]
    dr = [spoly(r_j, 1, max_s), spoly(r_j, 2, max_s)]
    dx = [spoly(x_j, 1, max_s), spoly(x_j, 2, max_s)]
    dy = [spoly(y_j, 1, max_s), spoly(y_j, 2, max_s)]
    beta_a = [sp.expand(ph0 * wv[i] + dr[i] + b10 * dx[i] + b20 * dy[i]) for i in range(2)]

    def mu_a(i, j):
        return sp.expand(
            ph0 * wv[i] * wv[j]
            + wv[i] * dr[j]
            + wv[j] * dr[i]
            + (b10 * dx[i] + b20 * dy[i]) * wv[j]
            + (b10 * dx[j] + b20 * dy[j]) * wv[i]
            + m110 * dx[i] * dx[j]
            + m120 * (dx[i] * dy[j] + dy[i] * dx[j])
            + m220 * dy[i] * dy[j]
        )

    rp0 = sp.diff(spoly(r_j, 0, max_s), s)
    xp0 = sp.diff(spoly(x_j, 0, max_s), s)
    yp0 = sp.diff(spoly(y_j, 0, max_s), s)
    vp0 = sp.diff(spoly(v_j, 0, max_s), s)
    for i in range(2):
        gsa = sp.expand(
            wv[i] * (ph0 * vp0 + rp0 + b10 * xp0 + b20 * yp0)
            + vp0 * dr[i]
            + (b10 * vp0 + m110 * xp0 + m120 * yp0) * dx[i]
            + (b20 * vp0 + m120 * xp0 + m220 * yp0) * dy[i]
        )
        for k in range(max_s):
            require_zero(gsa.coeff(s, k), f"T_A g_sa[{i}][{k}]")

    if is_model is False:
        for i in range(3):
            require_zero(r_j[2][i], f"T_A general R2[{i}]")
        require_zero(ph0.coeff(s, 0), "T_A phi0")
        require_zero(ph0.coeff(s, 1), "T_A phi1")
        require_zero(ph0.coeff(s, 2) - lam_c, "T_A phi2")
        require_zero(beta_a[0].coeff(s, 0), "T_A b0_0")
        require_zero(beta_a[0].coeff(s, 1), "T_A b1_0")
        require_zero(beta_a[1].coeff(s, 0), "T_A b0_1")
        require_zero(beta_a[1].coeff(s, 1), "T_A b1_1")
        require_zero(mu_a(0, 0).coeff(s, 1) - (k11 - 2 * a11), "T_A mu1_11")
        require_zero(mu_a(0, 1).coeff(s, 1) - (k12 - 2 * a12), "T_A mu1_12")
        require_zero(mu_a(1, 1).coeff(s, 1) - (k22 - 2 * a22), "T_A mu1_22")
        require_zero(2 * beta_a[0].coeff(s, 2) - (h1 + 2 * lam_c * a1), "T_A beta2_1")
        require_zero(2 * beta_a[1].coeff(s, 2) - (h2 + 2 * lam_c * a2), "T_A beta2_2")
        require_zero(6 * ph0.coeff(s, 3) - f3, "T_A phi3")
    else:
        a_sq = a1 * a1 + a2 * a2
        require_zero(r_j[3][0] - lam_c * a_sq * sp.Rational(1, 6), "T_A model R3")
        require_zero(
            2 * mu_a(0, 0).coeff(s, 2)
            - (
                c_par * c_par * sp.Rational(1, 2)
                - 2 * c_par * a11
                + 2 * (a11 * a11 + a12 * a12)
                - 2 * lam_c * a_sq
                + 4 * lam_c * a1 * a1
            ),
            "T_A model mu2_11",
        )
        require_zero(
            2 * mu_a(0, 1).coeff(s, 2)
            - (-2 * c_par * a12 + 2 * (a11 * a12 + a12 * a22) + 4 * lam_c * a1 * a2),
            "T_A model mu2_12",
        )
        require_zero(
            2 * mu_a(1, 1).coeff(s, 2)
            - (
                c_par * c_par * sp.Rational(1, 2)
                - 2 * c_par * a22
                + 2 * (a12 * a12 + a22 * a22)
                - 2 * lam_c * a_sq
                + 4 * lam_c * a2 * a2
            ),
            "T_A model mu2_22",
        )
        require_zero(
            6 * beta_a[0].coeff(s, 3) - (-4 * lam_c * (a1 * a11 + a2 * a12) - 2 * c_par * lam_c * a1),
            "T_A model beta3_1",
        )
        require_zero(
            6 * beta_a[1].coeff(s, 3) - (-4 * lam_c * (a1 * a12 + a2 * a22) - 2 * c_par * lam_c * a2),
            "T_A model beta3_2",
        )
        require_zero(
            24 * ph0.coeff(s, 4) - (4 * c_par * c_par * lam_c + 8 * lam_c * lam_c * a_sq),
            "T_A model phi4",
        )


def verify_theorem_1():
    # KL eq. (54) at d=4 equals Lambda * rho^2 * (1 + C*rho/6) / (1 + C*rho/2).
    lam_c, c_par, rho = sp.symbols("L C rho")
    u = 1 + c_par * rho * sp.Rational(1, 2)
    phi_kl = (
        -4
        * lam_c
        / (c_par * c_par)
        * (1 - sp.Rational(2, 3) / u - sp.Rational(1, 3) * u * u)
    )
    phi_c = lam_c * rho * rho * (1 + c_par * rho * sp.Rational(1, 6)) / u
    require_zero(sp.cancel(phi_kl - phi_c), "KL eq (54) d=4")
    # Taylor coefficients through rho^4 (used in check_untwisting_case(True)).
    require_zero(sp.diff(phi_c, rho, 2).subs(rho, 0) - 2 * lam_c, "phi_C^(2)")
    require_zero(sp.diff(phi_c, rho, 3).subs(rho, 0) + 2 * c_par * lam_c, "phi_C^(3)")
    require_zero(sp.diff(phi_c, rho, 4).subs(rho, 0) - 4 * c_par * c_par * lam_c, "phi_C^(4)")

    # Verify g_{C,0} satisfies Ric = Lambda g and compute K_C and Weyl scalars (type D).
    v, x, y, m_par = sp.symbols("v x y m")
    om2 = 1 - lam_c * (x * x + y * y) * sp.Rational(1, 2)
    coords = [v, rho, x, y]
    z = {x: 0, y: 0}

    def check_sads(phi_fn, rad_sq, exp_psi2, exp_k, tag):
        gm = [
            [phi_fn, sp.Integer(1), sp.Integer(0), sp.Integer(0)],
            [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)],
            [sp.Integer(0), sp.Integer(0), rad_sq * om2, sp.Integer(0)],
            [sp.Integer(0), sp.Integer(0), sp.Integer(0), rad_sq * om2],
        ]
        gi = [
            [sp.Integer(0), sp.Integer(1), sp.Integer(0), sp.Integer(0)],
            [sp.Integer(1), -phi_fn, sp.Integer(0), sp.Integer(0)],
            [sp.Integer(0), sp.Integer(0), 1 / rad_sq, sp.Integer(0)],
            [sp.Integer(0), sp.Integer(0), sp.Integer(0), 1 / rad_sq],
        ]
        dg = [
            [[sp.diff(gm[a][b], coords[c]).subs(z, simultaneous=True) for c in range(4)] for b in range(4)]
            for a in range(4)
        ]
        ddg = [
            [
                [[sp.diff(gm[a][b], coords[c], coords[d]).subs(z, simultaneous=True) for d in range(4)] for c in range(4)]
                for b in range(4)
            ]
            for a in range(4)
        ]
        gl = [
            [[sp.Rational(1, 2) * (dg[e][b][c] + dg[e][c][b] - dg[b][c][e]) for c in range(4)] for b in range(4)]
            for e in range(4)
        ]
        gz = [[gm[a][b].subs(z, simultaneous=True) for b in range(4)] for a in range(4)]

        def riem(a, b, c, d):
            if a == b or c == d:
                return sp.Integer(0)
            acc = sp.Rational(1, 2) * (ddg[a][d][b][c] + ddg[b][c][a][d] - ddg[a][c][b][d] - ddg[b][d][a][c])
            for e in range(4):
                for f in range(4):
                    if gi[e][f] != 0:
                        acc += gi[e][f] * (gl[e][a][d] * gl[f][b][c] - gl[e][a][c] * gl[f][b][d])
            return sp.cancel(acc)

        for b in range(4):
            for d in range(b, 4):
                ric = sum(gi[a][c] * riem(a, b, c, d) for a in range(4) for c in range(4) if gi[a][c] != 0)
                require_zero(sp.cancel(ric - lam_c * gz[b][d]), f"{tag} Ric[{b},{d}]")

        def weyl(a, b, c, d):
            return sp.cancel(riem(a, b, c, d) - lam_c * sp.Rational(1, 3) * (gz[a][c] * gz[b][d] - gz[a][d] * gz[b][c]))

        rs = sp.sqrt(rad_sq)
        lv = [0, 1, 0, 0]
        nv = [-1, phi_fn * sp.Rational(1, 2), 0, 0]
        mv = [0, 0, 1 / (sp.sqrt(2) * rs), sp.I / (sp.sqrt(2) * rs)]
        mbv = [0, 0, 1 / (sp.sqrt(2) * rs), -sp.I / (sp.sqrt(2) * rs)]

        def wcon(u1, u2, u3, u4):
            acc = sp.Integer(0)
            for a in range(4):
                if u1[a] == 0:
                    continue
                for b in range(4):
                    if u2[b] == 0 or a == b:
                        continue
                    for c in range(4):
                        if u3[c] == 0:
                            continue
                        for d in range(4):
                            if u4[d] == 0 or c == d:
                                continue
                            acc += weyl(a, b, c, d) * u1[a] * u2[b] * u3[c] * u4[d]
            return sp.cancel(sp.expand(acc))

        require_zero(wcon(lv, mv, lv, mv), f"{tag} Psi0")
        require_zero(wcon(lv, nv, lv, mv), f"{tag} Psi1")
        require_zero(wcon(lv, nv, mbv, nv), f"{tag} Psi3")
        require_zero(wcon(nv, mbv, nv, mbv), f"{tag} Psi4")
        require_zero(sp.cancel(wcon(lv, mv, mbv, nv) - exp_psi2), f"{tag} Psi2")
        # Kretschmann scalar from C^2 + (8/3) Lambda^2 (also directly from Riemann pairs).
        pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        rtab = {(p, q): riem(p[0], p[1], q[0], q[1]) for p in pairs for q in pairs}
        g2 = {
            (p, q): sp.cancel(gi[p[0]][q[0]] * gi[p[1]][q[1]] - gi[p[0]][q[1]] * gi[p[1]][q[0]])
            for p in pairs
            for q in pairs
        }
        k_val = sp.Integer(0)
        for p in pairs:
            for q in pairs:
                if rtab[(p, q)] == 0:
                    continue
                for p2 in pairs:
                    if g2[(p, p2)] == 0:
                        continue
                    for q2 in pairs:
                        if g2[(q, q2)] != 0 and rtab[(p2, q2)] != 0:
                            k_val += 4 * rtab[(p, q)] * rtab[(p2, q2)] * g2[(p, p2)] * g2[(q, q2)]
        require_zero(sp.cancel(k_val - exp_k), f"{tag} Kretschmann")

    check_sads(
        phi_c,
        u * u,
        -lam_c / (3 * u**3),
        lam_c * lam_c * (sp.Rational(8, 3) + sp.Rational(16, 3) / u**6),
        "g_{C,0}",
    )
    # General-mass hyperbolic Schwarzschild-AdS with Lambda = -1 (section curvature -1, r = rho):
    # g = -(-1 - m/r + r^2/3) dv^2 + 2 dv dr + r^2 gamma_0 (here om2 has K = L, so set phi = -(L - m/r - L r^2/3)).
    phi_m = -(lam_c - m_par / rho - lam_c * rho * rho * sp.Rational(1, 3))
    check_sads(
        phi_m,
        rho * rho,
        -m_par / (2 * rho**3),
        sp.Rational(8, 3) * lam_c * lam_c + 12 * m_par * m_par / rho**6,
        "SAdS_m",
    )

    check_untwisting_case(False)
    check_untwisting_case(True)
    print("[PASS] Section 1 (Theorem 1): KL eq. (54), g_{C,0} and SAdS_m (type D/O, K_C), T_A order 1 (general) and order 2 (model).")


# ---------------------------------------------------------------------------
# Section 2: Theorem 2(c) — Certified Lambert quadrilateral Q(a) & S(a_*)
# ---------------------------------------------------------------------------


def p_cap_arb(u_val, mu_val):
    kap = (mu_val - arb(1) / arb(4)).sqrt()
    ku = kap * u_val
    return mu_val * ku.sin() / (kap * ku.cos() - ku.sin() / arb(2))


def int_cos_cosh(om_val, r_val):
    return (
        r_val.sinh() * (om_val * r_val).cos()
        + om_val * r_val.cosh() * (om_val * r_val).sin()
    ) / (arb(1) + om_val * om_val)


def require_pd3(mat, tag):
    d1 = mat[0][0]
    d2 = mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
    d3 = (
        mat[0][0] * (mat[1][1] * mat[2][2] - mat[1][2] * mat[2][1])
        - mat[0][1] * (mat[1][0] * mat[2][2] - mat[1][2] * mat[2][0])
        + mat[0][2] * (mat[1][0] * mat[2][1] - mat[1][1] * mat[2][0])
    )
    require_pos(d1, f"{tag} d1")
    require_pos(d2, f"{tag} d2")
    require_pos(d3, f"{tag} d3")


def verify_theorem_2c():
    # Symbolic checks: antiderivative, cap Riccati ODE, hyperboloid normals.
    om_s, r_s, u_s, kap_s = sp.symbols("om r u kap")
    anti = (sp.sinh(r_s) * sp.cos(om_s * r_s) + om_s * sp.cosh(r_s) * sp.sin(om_s * r_s)) / (1 + om_s * om_s)
    require_zero(sp.cancel(sp.diff(anti, r_s) - sp.cos(om_s * r_s) * sp.cosh(r_s)), "int_cos_cosh deriv")
    require_zero(anti.subs(r_s, 0), "int_cos_cosh(0)")

    mu_s = kap_s * kap_s + sp.Rational(1, 4)
    sn, cs = sp.symbols("sn cs")
    # p(u) = mu * sn / (kap * cs - sn/2), with sn' = kap * cs, cs' = -kap * sn, sn^2 + cs^2 = 1.
    den = kap_s * cs - sn * sp.Rational(1, 2)
    p_expr = mu_s * sn / den
    p_prime = mu_s * (kap_s * cs * den - sn * (-kap_s * kap_s * sn - kap_s * cs * sp.Rational(1, 2))) / (den * den)
    diff_ric = sp.cancel(p_prime - (p_expr * p_expr + p_expr + mu_s))
    require_zero(diff_ric, "cap Riccati ODE p' = p^2 + p + mu")

    # Hyperboloid outward normals in (-, +, +) with sinh(a)*sinh(b) = 1/2.
    sa, ca, sb, cb = sp.symbols("sa ca sb cb")
    n1 = (0, 0, -1)
    n2 = (0, -1, 0)
    n3 = (sa, ca, 0)
    n4 = (sb, 0, cb)

    def mdot(p, q):
        return -p[0] * q[0] + p[1] * q[1] + p[2] * q[2]

    hyp_sub = {ca * ca: 1 + sa * sa, cb * cb: 1 + sb * sb, sa * sb: sp.Rational(1, 2)}
    for idx, nv in enumerate((n1, n2, n3, n4), 1):
        require_zero(sp.expand(mdot(nv, nv)).subs(hyp_sub, simultaneous=True) - 1, f"Q(a) |n{idx}|^2")
    require_zero(mdot(n1, n2), "Q(a) n1.n2")
    require_zero(mdot(n1, n3), "Q(a) n1.n3")
    require_zero(mdot(n2, n4), "Q(a) n2.n4")
    require_zero(sp.expand(mdot(n3, n4)).subs(hyp_sub, simultaneous=True) + sp.Rational(1, 2), "Q(a) n3.n4")
    # Also verify Euler characteristic of 4-hexagon gluing: V=6, E=12, F=4 -> chi=-2, genus=2.
    require(6 - 12 + 4 == -2, "S(a) Euler characteristic")
    require(Fraction(37, 4) - Fraction(39, 10) == Fraction(107, 20), "PL slope numerator")

    # Certified arb bounds on [23/100, 49/200].
    ctx.dps = 50
    pi = arb.pi()
    mu18 = arb(181) / arb(10)
    kap18 = (mu18 - arb(1) / arb(4)).sqrt()
    a_lo = arb(23) / arb(100)
    a_hi = arb(49) / arb(200)
    r0 = arb(1) / arb(2)
    q1 = arb(37) / arb(4)
    qb = arb(39) / arb(10)
    sl1 = arb(37) / arb(2)
    lam_up = arb(89) / arb(5)

    n_a = 64
    n_s = 128
    n_t = 128
    min_ric_lb = None
    min_cap_lb = None
    for ia in range(n_a):
        ai = iv(
            a_lo + (a_hi - a_lo) * arb(ia) / arb(n_a),
            a_lo + (a_hi - a_lo) * arb(ia + 1) / arb(n_a),
        )
        bi = (arb(1) / (arb(2) * ai.sinh())).asinh()
        require_pos(bi - r0, f"b > 1/2 at ia={ia}")
        arg_ra = bi.tanh() * ai.cosh()
        require_pos(arb(1) - arg_ra, f"tanh(b)cosh(a) < 1 at ia={ia}")
        r_a = arg_ra.atanh()
        hi = r_a - bi
        require_pos(hi, f"R(a) > b at ia={ia}")
        ui = iv(arb(0), hi)
        require_pos(kap18 * (kap18 * ui).cos() - (kap18 * ui).sin() / arb(2), f"cap18 denom ia={ia}")
        cap_gap = qb - p_cap_arb(hi, mu18)
        require_pos(cap_gap, f"qb > p_cap18 ia={ia}")
        min_cap_lb = update_min_lb(min_cap_lb, cap_gap, f"cap_gap ia={ia}")

        pa2 = (pi / ai) * (pi / ai)
        for iseg in range(n_s):
            ri = iv(r0 * arb(iseg) / arb(n_s), r0 * arb(iseg + 1) / arb(n_s))
            qi = sl1 * ri
            ch = ri.cosh()
            margin = pa2 / (ch * ch) - mu18 - (sl1 + qi * ri.tanh() + qi * qi)
            require_pos(margin, f"Riccati seg1 ia={ia} is={iseg}")
            min_ric_lb = update_min_lb(min_ric_lb, margin, f"Riccati seg1 ia={ia} is={iseg}")

        sl2 = (q1 - qb) / (bi - r0)
        for iseg in range(n_s):
            ti = iv(arb(iseg) / arb(n_s), arb(iseg + 1) / arb(n_s))
            ri = r0 + ti * (bi - r0)
            qi = q1 - (q1 - qb) * ti
            ch = ri.cosh()
            margin = pa2 / (ch * ch) - mu18 - (-sl2 + qi * ri.tanh() + qi * qi)
            require_pos(margin, f"Riccati seg2 ia={ia} is={iseg}")
            min_ric_lb = update_min_lb(min_ric_lb, margin, f"Riccati seg2 ia={ia} is={iseg}")

        # 1D f_0 lower bounds for lambda_2^N >= 9 and lambda_3^N >= 181/10.
        t2 = arb(3) * pi / (arb(2) * bi)
        t3 = arb(5) * pi / (arb(2) * bi)
        require_pos(t2 * t2 + arb(1) / arb(4) - arb(9), f"f0 lam2 ia={ia}")
        require_pos(t3 * t3 + arb(1) / arb(4) - mu18, f"f0 lam3 ia={ia}")

        # 3x3 Rayleigh-Ritz (scaled by 1/a > 0): lambda_2^N(Q(a)) < 89/5.
        li = bi + arb(1) / arb(20)
        oms = [arb(i) * pi / li for i in range(3)]
        m_mat = [[arb(0)] * 3 for _ in range(3)]
        d_mat = [[arb(0)] * 3 for _ in range(3)]
        for it in range(n_t):
            ti = ai * iv(arb(it) / arb(n_t), arb(it + 1) / arb(n_t))
            ri = (bi.tanh() * ti.cosh()).atanh()
            for i in range(3):
                for j in range(i, 3):
                    cm = int_cos_cosh(oms[i] - oms[j], ri)
                    cp = int_cos_cosh(oms[i] + oms[j], ri)
                    m_mat[i][j] += (cm + cp) / arb(2 * n_t)
                    d_mat[i][j] += (
                        (lam_up - oms[i] * oms[j]) * cm
                        + (lam_up + oms[i] * oms[j]) * cp
                    ) / arb(2 * n_t)
        for i in range(3):
            for j in range(i):
                m_mat[i][j] = m_mat[j][i]
                d_mat[i][j] = d_mat[j][i]
        require_pd3(m_mat, f"RR3 M ia={ia}")
        require_pd3(d_mat, f"RR3 (89/5)M-K ia={ia}")

    # Left endpoint a = 23/100: 2x2 Rayleigh-Ritz (scaled by 1/a) for lambda_1^N < 79/20.
    b0 = (arb(1) / (arb(2) * a_lo.sinh())).asinh()
    l0 = b0 + arb(1) / arb(20)
    lu1 = arb(79) / arb(20)
    n_t0 = 512
    m2 = [[arb(0)] * 2 for _ in range(2)]
    d2 = [[arb(0)] * 2 for _ in range(2)]
    for it in range(n_t0):
        ti = a_lo * iv(arb(it) / arb(n_t0), arb(it + 1) / arb(n_t0))
        ri = (b0.tanh() * ti.cosh()).atanh()
        for i in range(2):
            oi = arb(i) * pi / l0
            for j in range(2):
                oj = arb(j) * pi / l0
                cm = int_cos_cosh(oi - oj, ri)
                cp = int_cos_cosh(oi + oj, ri)
                m2[i][j] += (cm + cp) / arb(2 * n_t0)
                d2[i][j] += ((lu1 - oi * oj) * cm + (lu1 + oi * oj) * cp) / arb(2 * n_t0)
    det_m2 = m2[0][0] * m2[1][1] - m2[0][1] * m2[1][0]
    det_d2 = d2[0][0] * d2[1][1] - d2[0][1] * d2[1][0]
    require_pos(m2[0][0], "RR2 M00")
    require_pos(det_m2, "RR2 det M")
    require_pos(d2[0][0], "RR2 D00")
    require_pos(det_d2, "RR2 det D (79/20)")

    # Right endpoint a = 49/200: lambda_1^N >= 401/100 with r_1 = 41/50.
    mu4 = arb(401) / arb(100)
    kap4 = (mu4 - arb(1) / arb(4)).sqrt()
    b1 = (arb(1) / (arb(2) * a_hi.sinh())).asinh()
    r1 = arb(41) / arb(50)
    require_pos(b1 - r1, "b(49/200) > 41/50")
    h1 = (b1.tanh() * a_hi.cosh()).atanh() - b1
    u1 = iv(arb(0), h1)
    require_pos(kap4 * (kap4 * u1).cos() - (kap4 * u1).sin() / arb(2), "cap4 denom")
    kl = (mu4 - arb(1) / arb(4) - arb(1) / (arb(4) * r1.cosh() * r1.cosh())).sqrt()
    kr = (mu4 - arb(1) / arb(4) - arb(1) / (arb(4) * b1.cosh() * b1.cosh())).sqrt()
    left_gap = pi / (arb(2) * r1) - kl
    require_pos(left_gap, "f0 left gap")
    require_pos(kr * (b1 - r1), "kr*(b-r1) > 0")
    require_pos(pi - kr * (b1 - r1), "kr*(b-r1) < pi")
    lhs_f0 = b1.cosh() * (kr * (kr * (b1 - r1)).cos() / (kr * (b1 - r1)).sin() - b1.tanh() / arb(2))
    n_t1 = 512
    w_sum = arb(0)
    w2_sum = arb(0)
    for it in range(n_t1):
        ti = a_hi * iv(arb(it) / arb(n_t1), arb(it + 1) / arb(n_t1))
        ri = (b1.tanh() * ti.cosh()).atanh()
        wi = b1.cosh() * p_cap_arb(ri - b1, mu4)
        w_sum += wi / arb(n_t1)
        w2_sum += (wi * wi) / arb(n_t1)
    wmax = b1.cosh() * p_cap_arb(h1, mu4)
    cqb = b1.cosh() * qb
    require_pos(cqb - wmax, "cqb > wmax at mu=401/100")
    var_w = w2_sum - w_sum * w_sum
    need_f0 = w_sum + var_w / (cqb - wmax)
    f0_gap = lhs_f0 - need_f0
    require_pos(f0_gap, "f0 right gap at mu=401/100")

    print(
        "[PASS] Section 2 (Theorem 2c): Q(a) on [23/100, 49/200] certified: "
        f"lam1(23/100) < 79/20 (det_D2={det_d2.str(5)}), "
        f"lam1(49/200) >= 401/100 (left_gap={left_gap.str(5)}, lhs={lhs_f0.str(6)}, need={need_f0.str(5)}), "
        f"9 <= lam2 < 89/5, lam3 >= 181/10 "
        f"(min_ric_lb={min_ric_lb.str(5)}, min_cap_lb={min_cap_lb.str(5)})."
    )


# ---------------------------------------------------------------------------
# Section 3: Theorem 3 — GNC Bianchi, linearized invariants, Petrov type I
# ---------------------------------------------------------------------------


def verify_theorem_3():
    # 3a. Full nonlinear 4D GNC contracted Bianchi identity when
    # E_{rr} = E_{vr} = E_{ra} = 0, E_{ab} = tf * mu_{ab}, E_{va} = J_a, E_{vv} = V.
    v, r, x, y = sp.symbols("v r x y")
    ph = sp.Function("ph")(r, x, y)
    b1 = sp.Function("b1")(r, x, y)
    b2 = sp.Function("b2")(r, x, y)
    m11 = sp.Function("m11")(r, x, y)
    m12 = sp.Function("m12")(r, x, y)
    m22 = sp.Function("m22")(r, x, y)
    tf = sp.Function("tf")(r, x, y)
    j1 = sp.Function("j1")(r, x, y)
    j2 = sp.Function("j2")(r, x, y)
    vf = sp.Function("vf")(r, x, y)
    det_m = m11 * m22 - m12 * m12
    mi = [[m22 / det_m, -m12 / det_m], [-m12 / det_m, m11 / det_m]]
    bu = [mi[0][0] * b1 + mi[0][1] * b2, mi[1][0] * b1 + mi[1][1] * b2]
    bsq = b1 * bu[0] + b2 * bu[1]
    gm = sp.Matrix([
        [ph, 1, b1, b2],
        [1, 0, 0, 0],
        [b1, 0, m11, m12],
        [b2, 0, m12, m22],
    ])
    gi = sp.Matrix([
        [0, 1, 0, 0],
        [1, bsq - ph, -bu[0], -bu[1]],
        [0, -bu[0], mi[0][0], mi[0][1]],
        [0, -bu[1], mi[1][0], mi[1][1]],
    ])
    prod = gm * gi
    for a in range(4):
        for b in range(4):
            exp_ab = sp.Integer(1) if a == b else sp.Integer(0)
            require_zero(sp.cancel(prod[a, b] - exp_ab), f"GNC g*g^-1[{a},{b}]")

    # G_{mu nu} = E_{mu nu} - (1/2) tr(E) g_{mu nu}; tr(E) = 2*tf.
    # nabla_nu G_mu^nu = (1/sqrt(det_m)) d_nu (sqrt(det_m) E_mu^nu) - (1/2) E^{ab} d_mu g_{ab} - d_mu tf.
    em = sp.Matrix([
        [vf, 0, j1, j2],
        [0, 0, 0, 0],
        [j1, 0, tf * m11, tf * m12],
        [j2, 0, tf * m12, tf * m22],
    ])
    em_mix = (em * gi).applyfunc(sp.cancel)
    em_up = (gi * em_mix).applyfunc(sp.cancel)
    tr_e = sp.cancel(sum(em_mix[a, a] for a in range(4)))
    require_zero(tr_e - 2 * tf, "GNC tr(E) = 2*tf")
    cs = [v, r, x, y]
    h_b = sp.diff(det_m, r) / (2 * det_m)

    def div_g(mu_idx, subs_zero):
        acc = -sp.diff(tf, cs[mu_idx])
        for nu in range(1, 4):
            entry = em_mix[mu_idx, nu]
            if entry != 0:
                acc += sp.diff(entry, cs[nu]) + entry * sp.diff(det_m, cs[nu]) / (2 * det_m)
        for a in range(4):
            for b in range(4):
                if em_up[a, b] != 0:
                    dg_ab = sp.diff(gm[a, b], cs[mu_idx])
                    if dg_ab != 0:
                        acc -= sp.Rational(1, 2) * em_up[a, b] * dg_ab
        if subs_zero:
            acc = acc.subs(subs_zero, simultaneous=True).doit()
        return sp.cancel(acc)

    require_zero(sp.cancel(div_g(1, {}) + (sp.diff(tf, r) + h_b * tf)), "GNC Bianchi r")
    require_zero(sp.cancel(div_g(2, {tf: 0}) - (sp.diff(j1, r) + h_b * j1)), "GNC Bianchi x")
    require_zero(sp.cancel(div_g(3, {tf: 0}) - (sp.diff(j2, r) + h_b * j2)), "GNC Bianchi y")
    require_zero(sp.cancel(div_g(0, {tf: 0, j1: 0, j2: 0}) - (sp.diff(vf, r) + h_b * vf)), "GNC Bianchi v")

    # Linearized weight-k E_{v rho} from [1, eq. (58)] at Lambda = -1 (including T_k).
    k_s, eps_s, phi_k, tk_s, h11_k, h12_k, div_bk = sp.symbols(
        "k_s eps_s phi_k tk_s h11_k h12_k div_bk"
    )
    rk = r ** k_s
    phi_lin = -r * r + eps_s * phi_k * r * r * rk
    det_lin = (
        (1 + eps_s * (tk_s * sp.Rational(1, 2) + h11_k) * rk)
        * (1 + eps_s * (tk_s * sp.Rational(1, 2) - h11_k) * rk)
        - (eps_s * h12_k * rk) ** 2
    )
    sdet_lin = sp.sqrt(det_lin)
    r_vr_lin = (
        sp.diff(sdet_lin * sp.diff(phi_lin, r), r) / (2 * sdet_lin)
        + sp.Rational(1, 2) * eps_s * sp.diff(r * rk, r) * div_bk
    )
    evr_k = sp.cancel(sp.diff(r_vr_lin + 1, eps_s).subs(eps_s, 0) / rk)
    require_zero(
        evr_k
        - (
            sp.Rational(1, 2) * (k_s + 2) * (k_s + 1) * phi_k
            + sp.Rational(1, 2) * (k_s + 1) * div_bk
            - sp.Rational(1, 2) * k_s * tk_s
        ),
        "GNC lin E_vr weight k",
    )

    # 3b. General (x, y) 4-jet of (f_S, f_P) on Poincare disk (Lambda = -1), symbolic n.
    n = sp.Symbol("n")
    lam = n * n + n - 2

    def make_eig_4(prefix):
        c = {}
        for i in (0, 1):
            for j in range(5 - i):
                c[(i, j)] = sp.Symbol(f"{prefix}_{i}{j}")
        for d in range(2, 5):
            for i in range(2, d + 1):
                j = d - i
                ii = i - 2
                rhs = c[(ii, j)]
                if ii >= 2:
                    rhs += c[(ii - 2, j)] * sp.Rational(1, 2)
                if j >= 2:
                    rhs += c[(ii, j - 2)] * sp.Rational(1, 2)
                c[(i, j)] = sp.expand(
                    (-lam * rhs - (j + 2) * (j + 1) * c[(ii, j + 2)]) * sp.Rational(1, i * (i - 1))
                )
        return sum(c[(i, j)] * x**i * y**j for (i, j) in c), c

    f_s, c_s = make_eig_4("s")
    f_p, c_p = make_eig_4("p")
    w = (x * x + y * y) * sp.Rational(1, 4) + (x * x + y * y) ** 2 * sp.Rational(1, 32)
    wx = sp.diff(w, x)
    wy = sp.diff(w, y)

    def s_tens(fn):
        fx = sp.diff(fn, x)
        fy = sp.diff(fn, y)
        h11 = sp.diff(fx, x) - wx * fx + wy * fy
        h22 = sp.diff(fy, y) + wx * fx - wy * fy
        h12 = sp.diff(fx, y) - wy * fx - wx * fy
        return (h11 - h22) * sp.Rational(1, 2), h12

    def tr2(expr):
        ex = sp.expand(expr)
        return sum(ex.coeff(x, i).coeff(y, j) * x**i * y**j for i in range(3) for j in range(3 - i))

    s11, s12 = s_tens(f_s)
    q11, q12 = s_tens(f_p)
    k11 = tr2(s11 + q12)
    k12 = tr2(s12 - q11)
    k22 = -k11
    bv1 = tr2(n * sp.Rational(1, 2) * (sp.diff(f_s, x) + sp.diff(f_p, y)))
    bv2 = tr2(n * sp.Rational(1, 2) * (sp.diff(f_s, y) - sp.diff(f_p, x)))
    pf = tr2(n * (n - 1) * sp.Rational(1, 2) * f_s)

    rn = sp.Symbol("Rn")
    z = {x: 0, y: 0}
    om2 = 1 + (x * x + y * y) * sp.Rational(1, 2)
    g0_m = [[sp.Integer(0)] * 4 for _ in range(4)]
    g0_m[0][0] = -r * r
    g0_m[0][1] = sp.Integer(1)
    g0_m[1][0] = sp.Integer(1)
    g0_m[2][2] = om2
    g0_m[3][3] = om2
    g1_spec = [[(0, sp.Integer(0))] * 4 for _ in range(4)]
    g1_spec[0][0] = (2, pf)
    g1_spec[0][2] = (1, bv1)
    g1_spec[2][0] = (1, bv1)
    g1_spec[0][3] = (1, bv2)
    g1_spec[3][0] = (1, bv2)
    g1_spec[2][2] = (0, k11)
    g1_spec[2][3] = (0, k12)
    g1_spec[3][2] = (0, k12)
    g1_spec[3][3] = (0, k22)

    def diff_g1(a, b, ds):
        sh, poly = g1_spec[a][b]
        if poly == 0:
            return sp.Integer(0)
        fac = sp.Integer(1)
        pw = sh
        for c in ds:
            if c == 0:
                return sp.Integer(0)
            if c == 1:
                fac *= n + pw
                pw -= 1
            elif c == 2:
                poly = sp.diff(poly, x)
            else:
                poly = sp.diff(poly, y)
        val = poly.subs(z, simultaneous=True)
        return sp.expand(fac * rn * r**pw * val) if val != 0 else sp.Integer(0)

    g0z = [[sp.expand(g0_m[a][b].subs(z, simultaneous=True)) for b in range(4)] for a in range(4)]
    g1z = [[diff_g1(a, b, []) for b in range(4)] for a in range(4)]
    dg0 = [[[sp.expand(sp.diff(g0_m[a][b], cs[c]).subs(z, simultaneous=True)) for c in range(4)] for b in range(4)] for a in range(4)]
    dg1 = [[[diff_g1(a, b, [c]) for c in range(4)] for b in range(4)] for a in range(4)]
    ddg0 = [[[[sp.expand(sp.diff(g0_m[a][b], cs[c], cs[d]).subs(z, simultaneous=True)) for d in range(4)] for c in range(4)] for b in range(4)] for a in range(4)]
    ddg1 = [[[[diff_g1(a, b, [c, d]) for d in range(4)] for c in range(4)] for b in range(4)] for a in range(4)]
    gl0 = [[[sp.expand(sp.Rational(1, 2) * (dg0[e][b][c] + dg0[e][c][b] - dg0[b][c][e])) for c in range(4)] for b in range(4)] for e in range(4)]
    gl1 = [[[sp.expand(sp.Rational(1, 2) * (dg1[e][b][c] + dg1[e][c][b] - dg1[b][c][e])) for c in range(4)] for b in range(4)] for e in range(4)]
    gi0 = [[0, 1, 0, 0], [1, r * r, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    gi1 = [[sp.expand(-sum(gi0[a][c] * g1z[c][d] * gi0[d][b] for c in range(4) for d in range(4))) for b in range(4)] for a in range(4)]

    def r_dual(a, b, c, d):
        u0 = sp.Rational(1, 2) * (ddg0[a][d][b][c] + ddg0[b][c][a][d] - ddg0[a][c][b][d] - ddg0[b][d][a][c])
        u1 = sp.Rational(1, 2) * (ddg1[a][d][b][c] + ddg1[b][c][a][d] - ddg1[a][c][b][d] - ddg1[b][d][a][c])
        for e in range(4):
            for f in range(4):
                q0 = gl0[e][a][d] * gl0[f][b][c] - gl0[e][a][c] * gl0[f][b][d]
                if gi0[e][f] != 0:
                    u0 += gi0[e][f] * q0
                    q1 = (
                        gl1[e][a][d] * gl0[f][b][c]
                        + gl0[e][a][d] * gl1[f][b][c]
                        - gl1[e][a][c] * gl0[f][b][d]
                        - gl0[e][a][c] * gl1[f][b][d]
                    )
                    u1 += gi0[e][f] * q1
                if gi1[e][f] != 0 and q0 != 0:
                    u1 += gi1[e][f] * q0
        return sp.expand(u0), sp.expand(u1)

    r0_t = {}
    r1_t = {}
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(4):
                    if a == b or c == d:
                        r0_t[(a, b, c, d)] = sp.Integer(0)
                        r1_t[(a, b, c, d)] = sp.Integer(0)
                    elif a < b and c < d and (a, b) <= (c, d):
                        u0, u1 = r_dual(a, b, c, d)
                        for p, q, sg1 in ((a, b, 1), (b, a, -1)):
                            for u, wv, sg2 in ((c, d, 1), (d, c, -1)):
                                r0_t[(p, q, u, wv)] = sg1 * sg2 * u0
                                r0_t[(u, wv, p, q)] = sg1 * sg2 * u0
                                r1_t[(p, q, u, wv)] = sg1 * sg2 * u1
                                r1_t[(u, wv, p, q)] = sg1 * sg2 * u1

    for b in range(4):
        for d in range(b, 4):
            require_zero(g0z[b][d] + sum(gi0[a][c] * r0_t[(a, b, c, d)] for a in range(4) for c in range(4)), f"E0[{b},{d}]")
            require_zero(
                g1z[b][d] + sum(gi0[a][c] * r1_t[(a, b, c, d)] + gi1[a][c] * r0_t[(a, b, c, d)] for a in range(4) for c in range(4)),
                f"dE[{b},{d}]",
            )

    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]

    def g2_dual(p, q):
        a, b = p
        c, d = q
        u0 = gi0[a][c] * gi0[b][d] - gi0[a][d] * gi0[b][c]
        u1 = sp.expand(gi1[a][c] * gi0[b][d] + gi0[a][c] * gi1[b][d] - gi1[a][d] * gi0[b][c] - gi0[a][d] * gi1[b][c])
        return u0, u1

    k0 = sp.Integer(0)
    k1 = sp.Integer(0)
    for p in pairs:
        for q in pairs:
            for p2 in pairs:
                gp0, gp1 = g2_dual(p, p2)
                if gp0 == 0 and gp1 == 0:
                    continue
                for q2 in pairs:
                    gq0, gq1 = g2_dual(q, q2)
                    if gq0 == 0 and gq1 == 0:
                        continue
                    a0, a1 = r0_t[p + q], r1_t[p + q]
                    b0, b1_ = r0_t[p2 + q2], r1_t[p2 + q2]
                    if a0 != 0 and b0 != 0:
                        k0 += 4 * a0 * b0 * gp0 * gq0
                        k1 += 4 * a0 * b0 * (gp1 * gq0 + gp0 * gq1)
                    if gp0 != 0 and gq0 != 0:
                        if a1 != 0 and b0 != 0:
                            k1 += 4 * a1 * b0 * gp0 * gq0
                        if a0 != 0 and b1_ != 0:
                            k1 += 4 * a0 * b1_ * gp0 * gq0
    require_zero(k0 - 8, "K0 = 8")
    require_zero(k1 + 4 * (n - 1) * n * (n + 1) * (n + 2) * rn * c_s[(0, 0)], "dK")

    def levi(p, q):
        lst = list(p) + list(q)
        return 0 if len(set(lst)) < 4 else Permutation(lst).signature()

    p0_v = sp.Integer(0)
    p1_v = sp.Integer(0)
    for p in pairs:
        for e in pairs:
            sg = levi(p, e)
            if sg == 0:
                continue
            for c in pairs:
                for c2 in pairs:
                    gc0, gc1 = g2_dual(c, c2)
                    a0, a1 = r0_t[e + c], r1_t[e + c]
                    b0, b1_ = r0_t[p + c2], r1_t[p + c2]
                    if a0 != 0 and b0 != 0:
                        p0_v += 4 * (-sg) * a0 * b0 * gc0
                        p1_v += 4 * (-sg) * a0 * b0 * gc1
                    if gc0 != 0:
                        if a1 != 0 and b0 != 0:
                            p1_v += 4 * (-sg) * a1 * b0 * gc0
                        if a0 != 0 and b1_ != 0:
                            p1_v += 4 * (-sg) * a0 * b1_ * gc0
    require_zero(p0_v, "P0 = 0")
    require_zero(p1_v - 4 * (n - 1) * n * (n + 1) * (n + 2) * rn * c_p[(0, 0)], "d(*RR)")

    # Weyl scalars in normalized null tetrad (g(l,n)=-1, g(m,mbar)=1) to O(eps).
    def c_dual_comp(a, b, c, d):
        c0 = r0_t[(a, b, c, d)] + sp.Rational(1, 3) * (g0z[a][c] * g0z[b][d] - g0z[a][d] * g0z[b][c])
        c1 = r1_t[(a, b, c, d)] + sp.Rational(1, 3) * (
            g0z[a][c] * g1z[b][d] + g1z[a][c] * g0z[b][d] - g0z[a][d] * g1z[b][c] - g1z[a][d] * g0z[b][c]
        )
        return c0, c1

    ii = sp.I
    pf0 = pf.subs(z, simultaneous=True)
    bv10 = bv1.subs(z, simultaneous=True)
    bv20 = bv2.subs(z, simultaneous=True)
    k110 = k11.subs(z, simultaneous=True)
    k120 = k12.subs(z, simultaneous=True)
    k220 = k22.subs(z, simultaneous=True)
    l0, l1 = [0, 1, 0, 0], [0, 0, 0, 0]
    n0, n1 = [-1, -r * r * sp.Rational(1, 2), 0, 0], [0, rn * r * r * pf0 * sp.Rational(1, 2), 0, 0]
    m0 = [0, 0, 1 / sp.sqrt(2), ii / sp.sqrt(2)]
    m1 = [
        0,
        -rn * r * (bv10 + ii * bv20) / sp.sqrt(2),
        -rn * (k110 + ii * k120) / (2 * sp.sqrt(2)),
        -rn * (k120 + ii * k220) / (2 * sp.sqrt(2)),
    ]
    mb0 = [0, 0, 1 / sp.sqrt(2), -ii / sp.sqrt(2)]
    mb1 = [sp.sympify(u).subs(ii, -ii) for u in m1]

    def gdot_dual(u_pair, v_pair):
        u0, u1 = u_pair
        v0, v1 = v_pair
        d0 = sum(g0z[a][b] * u0[a] * v0[b] for a in range(4) for b in range(4))
        d1 = sum(
            g1z[a][b] * u0[a] * v0[b] + g0z[a][b] * (u1[a] * v0[b] + u0[a] * v1[b])
            for a in range(4)
            for b in range(4)
        )
        return d0, d1

    for up, vp, ex in (
        ((l0, l1), (l0, l1), 0),
        ((n0, n1), (n0, n1), 0),
        ((l0, l1), (n0, n1), -1),
        ((m0, m1), (m0, m1), 0),
        ((m0, m1), (mb0, mb1), 1),
        ((l0, l1), (m0, m1), 0),
        ((n0, n1), (m0, m1), 0),
    ):
        d0, d1 = gdot_dual(up, vp)
        require_zero(d0 - ex, "tetrad d0")
        require_zero(d1, "tetrad d1")

    def c_con(u1p, u2p, u3p, u4p):
        u0, u1 = u1p
        v0, v1 = u2p
        w0, w1 = u3p
        t0, t1 = u4p
        s0 = sp.Integer(0)
        s1 = sp.Integer(0)
        for a in range(4):
            for b in range(4):
                if a == b:
                    continue
                for c in range(4):
                    for d in range(4):
                        if c == d:
                            continue
                        c0, c1 = c_dual_comp(a, b, c, d)
                        p0 = u0[a] * v0[b] * w0[c] * t0[d]
                        if p0 != 0:
                            s0 += c0 * p0
                            s1 += c1 * p0
                        if c0 != 0:
                            p1 = (
                                u1[a] * v0[b] * w0[c] * t0[d]
                                + u0[a] * v1[b] * w0[c] * t0[d]
                                + u0[a] * v0[b] * w1[c] * t0[d]
                                + u0[a] * v0[b] * w0[c] * t1[d]
                            )
                            if p1 != 0:
                                s1 += c0 * p1
        return sp.expand(s0), sp.expand(s1)

    psi0 = c_con((l0, l1), (m0, m1), (l0, l1), (m0, m1))
    psi2 = c_con((l0, l1), (m0, m1), (mb0, mb1), (n0, n1))
    psi4 = c_con((n0, n1), (mb0, mb1), (n0, n1), (mb0, mb1))
    s11_0 = s11.subs(z, simultaneous=True)
    s12_0 = s12.subs(z, simultaneous=True)
    q11_0 = q11.subs(z, simultaneous=True)
    q12_0 = q12.subs(z, simultaneous=True)
    z_plus = (s11_0 - ii * q11_0) + ii * (s12_0 - ii * q12_0)
    z_minus = (s11_0 - ii * q11_0) - ii * (s12_0 - ii * q12_0)
    require_zero(psi0[0], "Psi0_0")
    require_zero(psi4[0], "Psi4_0")
    require_zero(psi2[0] - sp.Rational(1, 3), "Psi2_0")
    require_zero(psi0[1] + sp.Rational(1, 2) * n * (n - 1) * rn * r**(-2) * z_plus, "Psi0_1")
    require_zero(psi4[1] + sp.Rational(1, 8) * n * (n - 1) * rn * r**2 * z_minus, "Psi4_1")
    require_zero(
        psi2[1] + sp.Rational(1, 8) * (n - 1) * n * (n + 1) * (n + 2) * rn * (c_s[(0, 0)] - ii * c_p[(0, 0)]),
        "Psi2_1",
    )
    # Also verify |Z_+|^2 = (1/2)|S(f_S)+P(f_P)|^2 and |Z_-|^2 = (1/2)|S(f_S)-P(f_P)|^2.
    require_zero(z_plus * z_plus.subs(ii, -ii) - ((s11_0 + q12_0) ** 2 + (s12_0 - q11_0) ** 2), "|Z_+|^2")
    require_zero(z_minus * z_minus.subs(ii, -ii) - ((s11_0 - q12_0) ** 2 + (s12_0 + q11_0) ** 2), "|Z_-|^2")

    # PND quartic discriminant and leading expansion of I^3 - 27 J^2.
    zs, p0, p1, p2, p3, p4, eps = sp.symbols("zs P0 P1 P2 P3 P4 eps")
    quart = p0 + 4 * p1 * zs + 6 * p2 * zs**2 + 4 * p3 * zs**3 + p4 * zs**4
    iw = p0 * p4 - 4 * p1 * p3 + 3 * p2**2
    jw = p0 * p2 * p4 + 2 * p1 * p2 * p3 - p2**3 - p0 * p3**2 - p1**2 * p4
    require_zero(sp.discriminant(quart, zs) - 256 * (iw**3 - 27 * jw**2), "PND disc")
    disc_e = sp.expand(
        (iw**3 - 27 * jw**2).subs(
            {p0: eps * p0, p1: eps * p1, p3: eps * p3, p4: eps * p4},
            simultaneous=True,
        )
    )
    require_zero(disc_e.coeff(eps, 0), "I^3-27J^2 O(1)")
    require_zero(disc_e.coeff(eps, 1), "I^3-27J^2 O(eps)")
    require_zero(disc_e.coeff(eps, 2) - 81 * p2**4 * p0 * p4, "I^3-27J^2 O(eps^2)")
    require_zero(
        81 * sp.Rational(1, 3) ** 4 * sp.Rational(-1, 2) * sp.Rational(-1, 8) - sp.Rational(1, 16),
        "Petrov I prefactor 1/16",
    )
    print("[PASS] Section 3 (Theorem 3): 4D GNC Bianchi (4/4), general 4-jet dE=0 (10/10), dK, d(*RR), Psi_0/2/4, PND disc, Petrov type I.")


# ---------------------------------------------------------------------------
# Section 4: Theorem 4 — Geroch reduction, order-2n obstruction, direct 4D GNC
# ---------------------------------------------------------------------------


def verify_geroch_2jet():
    t, x1, x2, x3 = sp.symbols("t x1 x2 x3")
    xs = [x1, x2, x3]
    coords = [t, x1, x2, x3]
    v0 = sp.Symbol("V0", positive=True)
    v1 = [sp.Symbol(f"V_{i}") for i in range(3)]
    v2 = [[sp.Symbol(f"V_{min(i, j)}{max(i, j)}") for j in range(3)] for i in range(3)]
    vf = (
        v0
        + sum(v1[i] * xs[i] for i in range(3))
        + sp.Rational(1, 2) * sum(v2[i][j] * xs[i] * xs[j] for i in range(3) for j in range(3))
    )
    w0 = [sp.Symbol(f"w{a}") for a in range(3)]
    w1 = [[sp.Symbol(f"w{a}_{i}") for i in range(3)] for a in range(3)]
    w2 = [[[sp.Symbol(f"w{a}_{min(i, j)}{max(i, j)}") for j in range(3)] for i in range(3)] for a in range(3)]
    om = [
        w0[a]
        + sum(w1[a][i] * xs[i] for i in range(3))
        + sp.Rational(1, 2) * sum(w2[a][i][j] * xs[i] * xs[j] for i in range(3) for j in range(3))
        for a in range(3)
    ]
    g3 = [
        [
            (sp.Integer(1) if i == j else sp.Integer(0))
            + sp.Rational(1, 2)
            * sum(
                sp.Symbol(f"q{min(i, j)}{max(i, j)}_{min(k, l)}{max(k, l)}") * xs[k] * xs[l]
                for k in range(3)
                for l in range(3)
            )
            for j in range(3)
        ]
        for i in range(3)
    ]
    gm = sp.zeros(4, 4)
    gm[0, 0] = -vf * vf
    for i in range(3):
        gm[0, i + 1] = -vf * vf * om[i]
        gm[i + 1, 0] = -vf * vf * om[i]
        for j in range(3):
            gm[i + 1, j + 1] = g3[i][j] - vf * vf * om[i] * om[j]
    gi0 = sp.zeros(4, 4)
    gi0[0, 0] = -1 / (v0 * v0) + sum(w0[i] * w0[i] for i in range(3))
    for i in range(3):
        gi0[0, i + 1] = -w0[i]
        gi0[i + 1, 0] = -w0[i]
        gi0[i + 1, i + 1] = 1
    z = {x1: 0, x2: 0, x3: 0}
    dg = [[[sp.expand(sp.diff(gm[a, b], coords[c]).subs(z, simultaneous=True)) for c in range(4)] for b in range(4)] for a in range(4)]
    ddg = [[[[sp.expand(sp.diff(gm[a, b], coords[c], coords[d]).subs(z, simultaneous=True)) for d in range(4)] for c in range(4)] for b in range(4)] for a in range(4)]
    gl = [[[sp.expand(sp.Rational(1, 2) * (dg[e][b][c] + dg[e][c][b] - dg[b][c][e])) for c in range(4)] for b in range(4)] for e in range(4)]
    gu = [[[sp.expand(sum(gi0[e, f] * gl[f][b][c] for f in range(4))) for c in range(4)] for b in range(4)] for e in range(4)]

    def ric_comp(b, d):
        res = sp.Integer(0)
        for a in range(4):
            for c in range(4):
                if gi0[a, c] == 0 or a == b or c == d:
                    continue
                rabcd = sp.Rational(1, 2) * (ddg[a][d][b][c] + ddg[b][c][a][d] - ddg[a][c][b][d] - ddg[b][d][a][c])
                rabcd += sum(gu[f][a][d] * gl[f][b][c] - gu[f][a][c] * gl[f][b][d] for f in range(4))
                res += gi0[a, c] * rabcd
        return sp.expand(res)

    r_mat = [[sp.Integer(0)] * 4 for _ in range(4)]
    for b in range(4):
        for d in range(b, 4):
            r_mat[b][d] = ric_comp(b, d)
            r_mat[d][b] = r_mat[b][d]

    fm = [[w1[j][i] - w1[i][j] for j in range(3)] for i in range(3)]
    eta = [v0**3 * fm[1][2], v0**3 * fm[2][0], v0**3 * fm[0][1]]
    eta_sq = sum(e * e for e in eta)
    lap_v = sum(v2[i][i] for i in range(3))
    require_zero(r_mat[0][0] - v0 * (lap_v + eta_sq / (2 * v0**3)), "Geroch R_00")
    eta_f = [
        vf**3 * (sp.diff(om[2], x2) - sp.diff(om[1], x3)),
        vf**3 * (sp.diff(om[0], x3) - sp.diff(om[2], x1)),
        vf**3 * (sp.diff(om[1], x1) - sp.diff(om[0], x2)),
    ]
    curl_eta = [
        (sp.diff(eta_f[2], x2) - sp.diff(eta_f[1], x3)).subs(z, simultaneous=True),
        (sp.diff(eta_f[0], x3) - sp.diff(eta_f[2], x1)).subs(z, simultaneous=True),
        (sp.diff(eta_f[1], x1) - sp.diff(eta_f[0], x2)).subs(z, simultaneous=True),
    ]
    for i in range(3):
        r0i = r_mat[0][i + 1] - w0[i] * r_mat[0][0]
        require_zero(r0i + curl_eta[i] / (2 * v0), f"Geroch R_0{i+1}")
    ddg3 = [[[[sp.diff(g3[a][b], xs[c], xs[d]).subs(z, simultaneous=True) for d in range(3)] for c in range(3)] for b in range(3)] for a in range(3)]
    for i in range(3):
        for j in range(i, 3):
            ric3 = sum(
                sp.Rational(1, 2) * (ddg3[a][j][i][a] + ddg3[i][a][a][j] - ddg3[a][a][i][j] - ddg3[i][j][a][a])
                for a in range(3)
            )
            rij = r_mat[i + 1][j + 1] - w0[i] * r_mat[0][j + 1] - w0[j] * r_mat[0][i + 1] + w0[i] * w0[j] * r_mat[0][0]
            rhs = ric3 - v2[i][j] / v0 - (eta[i] * eta[j] - (eta_sq if i == j else 0)) / (2 * v0**4)
            require_zero(rij - rhs, f"Geroch R_{i+1}{j+1}")


def verify_direct_gnc_2n():
    """Verify exact 4D GNC order-2n Fredholm pairings on all 351 basis vectors of Sym^2(R^26)."""
    def p_add(pa, pb, d):
        return {(i, j): pa.get((i, j), fmpq(0)) + pb.get((i, j), fmpq(0)) for i in range(d + 1) for j in range(d + 1 - i)}

    def p_sub(pa, pb, d):
        return {(i, j): pa.get((i, j), fmpq(0)) - pb.get((i, j), fmpq(0)) for i in range(d + 1) for j in range(d + 1 - i)}

    def p_sc(sc, pa, d):
        return {(i, j): sc * pa.get((i, j), fmpq(0)) for i in range(d + 1) for j in range(d + 1 - i)}

    def p_mul(pa, pb, d):
        out = {}
        for (i1, j1), v1 in pa.items():
            if not v1 or i1 + j1 > d:
                continue
            for (i2, j2), v2 in pb.items():
                if not v2 or i1 + j1 + i2 + j2 > d:
                    continue
                kk = (i1 + i2, j1 + j2)
                out[kk] = out.get(kk, fmpq(0)) + v1 * v2
        return out

    def p_dx(pa, d):
        return {
            (i, j): (i + 1) * pa[(i + 1, j)]
            for i in range(d + 1)
            for j in range(d + 1 - i)
            if (i + 1, j) in pa and pa[(i + 1, j)]
        }

    def p_dy(pa, d):
        return {
            (i, j): (j + 1) * pa[(i, j + 1)]
            for i in range(d + 1)
            for j in range(d + 1 - i)
            if (i, j + 1) in pa and pa[(i, j + 1)]
        }

    r2_p = {(2, 0): fmpq(1), (0, 2): fmpq(1)}
    r4_p = p_mul(r2_p, r2_p, 6)
    r6_p = p_mul(r4_p, r2_p, 6)
    w_p = p_add(p_add(p_sc(fmpq(1, 4), r2_p, 6), p_sc(fmpq(1, 32), r4_p, 6), 6), p_sc(fmpq(1, 192), r6_p, 6), 6)
    wx_p = p_dx(w_p, 5)
    wy_p = p_dy(w_p, 5)
    iom_p = p_add(p_sub({(0, 0): fmpq(1)}, p_sc(fmpq(1, 2), r2_p, 6), 6), p_sc(fmpq(1, 16), r4_p, 6), 6)
    iom2_p = p_mul(iom_p, iom_p, 6)
    g0_p = [
        [[wx_p, wy_p], [wy_p, p_sc(fmpq(-1), wx_p, 5)]],
        [[p_sc(fmpq(-1), wy_p, 5), wx_p], [wx_p, wy_p]],
    ]
    dp_fn = [p_dx, p_dy]

    def p_lap(pa, d):
        return p_mul(iom_p, p_add(p_dx(p_dx(pa, d + 1), d), p_dy(p_dy(pa, d + 1), d), d), d)

    def cov1_p(vv, d):
        out = [[None] * 2 for _ in range(2)]
        for a in range(2):
            for b in range(2):
                acc = dp_fn[a](vv[b], d)
                acc = p_sub(acc, p_mul(g0_p[0][a][b], vv[0], d), d)
                acc = p_sub(acc, p_mul(g0_p[1][a][b], vv[1], d), d)
                out[a][b] = acc
        return out

    def cov2_p(tt, d):
        out = [[[None] * 2 for _ in range(2)] for _ in range(2)]
        for c in range(2):
            for a in range(2):
                for b in range(2):
                    acc = dp_fn[c](tt[a][b], d)
                    for e in range(2):
                        acc = p_sub(acc, p_mul(g0_p[e][c][a], tt[e][b], d), d)
                        acc = p_sub(acc, p_mul(g0_p[e][c][b], tt[a][e], d), d)
                    out[c][a][b] = acc
        return out

    def s_poly(fn, d):
        fx = p_dx(fn, d + 1)
        fy = p_dy(fn, d + 1)
        h11 = p_add(p_sub(p_dx(fx, d), p_mul(wx_p, fx, d), d), p_mul(wy_p, fy, d), d)
        h22 = p_sub(p_add(p_dy(fy, d), p_mul(wx_p, fx, d), d), p_mul(wy_p, fy, d), d)
        h12 = p_sub(p_sub(p_dy(fx, d), p_mul(wy_p, fx, d), d), p_mul(wx_p, fy, d), d)
        return p_sc(fmpq(1, 2), p_sub(h11, h22, d), d), h12

    # Verify div div S(g) = (1/2)(-Delta)(-Delta+2)g, curl div S(g) = 0,
    # div div P(g) = 0, curl div P(g) = (1/2)(-Delta)(-Delta+2)g on all 15 4-jets.
    for i in range(5):
        for j in range(5 - i):
            mon = {(i, j): fmpq(1)}
            s11, s12 = s_poly(mon, 2)
            ds = cov2_p([[s11, s12], [s12, p_sc(fmpq(-1), s11, 2)]], 1)
            vs0 = p_mul(iom_p, p_add(ds[0][0][0], ds[1][0][1], 1), 1)
            vs1 = p_mul(iom_p, p_add(ds[0][1][0], ds[1][1][1], 1), 1)
            dp = cov2_p([[s12, p_sc(fmpq(-1), s11, 2)], [p_sc(fmpq(-1), s11, 2), p_sc(fmpq(-1), s12, 2)]], 1)
            vp0 = p_mul(iom_p, p_add(dp[0][0][0], dp[1][0][1], 1), 1)
            vp1 = p_mul(iom_p, p_add(dp[0][1][0], dp[1][1][1], 1), 1)
            ml = p_sc(fmpq(-1), p_lap(mon, 2), 2)
            ml2 = p_sc(fmpq(-1), p_lap(ml, 0), 0)
            exp_dd = fmpq(1, 2) * (ml2.get((0, 0), fmpq(0)) + 2 * ml.get((0, 0), fmpq(0)))
            require(vs0.get((1, 0), fmpq(0)) + vs1.get((0, 1), fmpq(0)) == exp_dd, "div div S")
            require(vs0.get((0, 1), fmpq(0)) - vs1.get((1, 0), fmpq(0)) == fmpq(0), "curl div S")
            require(vp0.get((1, 0), fmpq(0)) + vp1.get((0, 1), fmpq(0)) == fmpq(0), "div div P")
            require(vp0.get((0, 1), fmpq(0)) - vp1.get((1, 0), fmpq(0)) == exp_dd, "curl div P")

    def mode6_from_vec(vec, lam_q):
        c = {}
        idx = 0
        for i in (0, 1):
            for j in range(7 - i):
                c[(i, j)] = fmpq(vec[idx])
                idx += 1
        for d in range(2, 7):
            for i in range(2, d + 1):
                j = d - i
                ii = i - 2
                rhs = c[(ii, j)]
                if ii >= 2:
                    rhs += c[(ii - 2, j)] * fmpq(1, 2)
                if j >= 2:
                    rhs += c[(ii, j - 2)] * fmpq(1, 2)
                if ii >= 4:
                    rhs += c[(ii - 4, j)] * fmpq(3, 16)
                if ii >= 2 and j >= 2:
                    rhs += c[(ii - 2, j - 2)] * fmpq(3, 8)
                if j >= 4:
                    rhs += c[(ii, j - 4)] * fmpq(3, 16)
                c[(i, j)] = (-lam_q * rhs - (j + 2) * (j + 1) * c[(ii, j + 2)]) / fmpq(i * (i - 1))
        return {k: v for k, v in c.items() if v}

    def sample_gnc_2n(nv, v_s, v_p):
        lam_q = fmpq(nv * nv + nv - 2)
        fs = mode6_from_vec(v_s, lam_q)
        fp = mode6_from_vec(v_p, lam_q)
        s11, s12 = s_poly(fs, 4)
        q11, q12 = s_poly(fp, 4)
        k11 = p_add(s11, q12, 4)
        k12 = p_sub(s12, q11, 4)
        km = [[k11, k12], [k12, p_sc(fmpq(-1), k11, 4)]]
        bv = [
            p_sc(fmpq(nv, 2), p_add(p_dx(fs, 4), p_dy(fp, 4), 4), 4),
            p_sc(fmpq(nv, 2), p_sub(p_dy(fs, 4), p_dx(fp, 4), 4), 4),
        ]
        pf = p_sc(fmpq(nv * (nv - 1), 2), fs, 4)
        ksq = p_sc(fmpq(2), p_mul(iom2_p, p_add(p_mul(k11, k11, 4), p_mul(k12, k12, 4), 4), 4), 4)
        dk = cov2_p(km, 3)
        dg = [
            [
                [
                    p_sc(fmpq(1, 2), p_mul(iom_p, p_sub(p_add(dk[a][e][b], dk[b][e][a], 2), dk[e][a][b], 2), 2), 2)
                    for b in range(2)
                ]
                for a in range(2)
            ]
            for e in range(2)
        ]
        # Omit c_J * d_a |k|^2 here and add its exact S(|k|^2) pairing via div div S above.
        b2p0 = [
            p_sc(fmpq(nv), p_mul(iom_p, p_add(p_mul(km[a][0], bv[0], 3), p_mul(km[a][1], bv[1], 3), 3), 3), 3)
            for a in range(2)
        ]
        db2p0 = cov1_p(b2p0, 2)
        db = cov1_p(bv, 2)
        div_b = p_mul(iom_p, p_add(db[0][0], db[1][1], 2), 2)
        qm = [[None] * 2 for _ in range(2)]
        for a in range(2):
            for b in range(2):
                t1 = p_sub(
                    p_sc(fmpq(1, 2), p_add(db2p0[a][b], db2p0[b][a], 2), 2),
                    p_sc(fmpq(2 * nv + 1), p_add(p_mul(dg[0][a][b], bv[0], 2), p_mul(dg[1][a][b], bv[1], 2), 2), 2),
                    2,
                )
                t2 = p_sc(fmpq(nv * (2 * nv + 1), 2), p_mul(pf, km[a][b], 2), 2)
                t4 = p_sc(
                    fmpq(nv, 2),
                    p_add(
                        p_mul(div_b, km[a][b], 2),
                        p_mul(iom_p, p_add(p_mul(bv[0], dk[0][a][b], 2), p_mul(bv[1], dk[1][a][b], 2), 2), 2),
                        2,
                    ),
                    2,
                )
                t5 = p_sc(fmpq(-(nv + 1) * (nv + 1), 2), p_mul(bv[a], bv[b], 2), 2)
                t6s = p_add(
                    p_add(p_mul(km[0][a], db[0][b], 2), p_mul(km[0][b], db[0][a], 2), 2),
                    p_add(p_mul(km[1][a], db[1][b], 2), p_mul(km[1][b], db[1][a], 2), 2),
                    2,
                )
                t6 = p_sc(fmpq(-nv, 2), p_mul(iom_p, t6s, 2), 2)
                t_tr = p_sc(fmpq(-(nv + 1), 2), p_mul(div_b, km[a][b], 2), 2)
                qm[a][b] = p_add(p_add(p_add(t1, t2, 2), p_add(t4, t5, 2), 2), p_add(t6, t_tr, 2), 2)
        qt11 = p_sc(fmpq(1, 2), p_sub(qm[0][0], qm[1][1], 2), 2)
        qt12 = qm[0][1]
        dqt = cov2_p([[qt11, qt12], [qt12, p_sc(fmpq(-1), qt11, 2)]], 1)
        v0 = p_mul(iom_p, p_add(dqt[0][0][0], dqt[1][0][1], 1), 1)
        v1 = p_mul(iom_p, p_add(dqt[0][1][0], dqt[1][1][1], 1), 1)
        dds0 = v0.get((1, 0), fmpq(0)) + v1.get((0, 1), fmpq(0))
        ddp = v0.get((0, 1), fmpq(0)) - v1.get((1, 0), fmpq(0))

        def lp(fn, maxj):
            out = [fn.get((0, 0), fmpq(0))]
            cur = fn
            for j in range(1, maxj + 1):
                cur = p_sc(fmpq(-1), p_lap(cur, 2 * (maxj - j)), 2 * (maxj - j))
                out.append(cur.get((0, 0), fmpq(0)))
            return out

        jsp = p_mul(iom_p, p_sub(p_mul(p_dx(fs, 4), p_dy(fp, 4), 4), p_mul(p_dy(fs, 4), p_dx(fp, 4), 4), 4), 4)
        row = lp(p_mul(fs, fs, 6), 3) + lp(p_mul(fp, fp, 6), 3) + lp(p_mul(fs, fp, 6), 3) + lp(jsp, 2)
        return row, dds0, ddp, ksq.get((0, 0), fmpq(0))

    vecs = []
    for i in range(26):
        vec = [0] * 26
        vec[i] = 1
        vecs.append(vec)
        for j in range(i + 1, 26):
            vec = [0] * 26
            vec[i] = 1
            vec[j] = 1
            vecs.append(vec)
    require(len(vecs) == 351, "351 spanning vectors")

    summary = []
    nb = 15
    for nv in (2, 3, 4):
        aug_rows = []
        for vec in vecs:
            rw, ds0, dp, k0 = sample_gnc_2n(nv, vec[:13], vec[13:])
            aug_rows.append(rw + [ds0, dp, k0])
        r_mat, rk = fmpq_mat(aug_rows).rref()
        require(rk == nb, f"GNC 2n rank n={nv}")
        for k in range(nb):
            require(r_mat[k, k] == fmpq(1), f"GNC 2n pivot {k} n={nv}")
        sol_s0 = [r_mat[k, nb] for k in range(nb)]
        sol_p = [r_mat[k, nb + 1] for k in range(nb)]
        sol_k = [r_mat[k, nb + 2] for k in range(nb)]
        mu_q = fmpq((2 * nv) * (2 * nv) + 2 * nv - 2)

        def at_mu(sol):
            return (
                sum(sol[j] * mu_q**j for j in range(4)),
                sum(sol[4 + j] * mu_q**j for j in range(4)),
                sum(sol[8 + j] * mu_q**j for j in range(4)),
                sum(sol[12 + j] * mu_q**j for j in range(3)),
            )

        es0 = at_mu(sol_s0)
        ek = at_mu(sol_k)
        ep = at_mu(sol_p)
        c_j = fmpq(nv - 1, 8 * (2 * nv - 1))
        fac_k = c_j * fmpq(1, 2) * mu_q * (mu_q + 2)
        es = tuple(es0[i] + fac_k * ek[i] for i in range(4))

        uf = fmpq(-(nv * nv - 1), 4)
        wf = fmpq(nv * (nv - 1), 2)
        uf2 = fmpq(-((2 * nv) * (2 * nv) - 1), 4)
        wf2 = fmpq(2 * nv * (2 * nv - 1), 2)
        bf = fmpq(-(9 * nv * nv + nv - 4), nv + 1)
        bw = fmpq((nv + 1) * (7 * nv - 1), 4 * nv)
        bchi = fmpq(-8 * (2 * nv - 1), 1)
        norm = fmpq(-1, 4) * mu_q * (mu_q + 2)
        require(es[0] == norm * bf * uf * uf / uf2, f"GNC 2n SS n={nv}")
        require(es[1] == norm * bw * wf * wf / uf2, f"GNC 2n PP n={nv}")
        require(es[2] == fmpq(0), f"GNC 2n polar SP n={nv}")
        require(es[3] == fmpq(0), f"GNC 2n polar J n={nv}")
        require(ep[0] == fmpq(0), f"GNC 2n axial SS n={nv}")
        require(ep[1] == fmpq(0), f"GNC 2n axial PP n={nv}")
        require(ep[2] == norm * bchi * uf * wf / wf2, f"GNC 2n axial SP n={nv}")
        require(ep[3] == fmpq(0), f"GNC 2n axial J n={nv}")
        summary.append(f"n={nv}:(SS={es[0]},PP={es[1]},SP={ep[2]},J=0)")
    return ", ".join(summary)


def verify_theorem_4():
    verify_geroch_2jet()
    n = sp.Symbol("n")
    lam = n * n + n - 2
    mu = (2 * n) ** 2 + 2 * n - 2
    # GNC-to-GN map at weight n.
    p_c = n * (n - 1) * sp.Rational(1, 2)
    rho1 = -p_c / (2 * n)
    uf = sp.cancel(rho1 - p_c * sp.Rational(1, 2))
    wf = n * (n - 1) * sp.Rational(1, 2)
    xi_s = sp.cancel(-(n * sp.Rational(1, 2) + rho1) / n)
    xi_p = sp.cancel(-(n * sp.Rational(1, 2)) / n)
    require_zero(sp.cancel(uf + (n * n - 1) * sp.Rational(1, 4)), "u_GN factor")
    require_zero(sp.cancel((1 + 2 * xi_s) + 2 * uf / (n * (n + 1))), "h1_S")
    require_zero(sp.cancel(1 + 2 * xi_p), "h1_P = 0")
    require_zero(sp.cancel((-xi_s * lam) + (n + 2) * uf / n), "h1_tr_half")
    require_zero(sp.expand((n + 2) * wf - n * lam * sp.Rational(1, 2)), "chi_1 d_s")

    # Bochner reduction of 3D Geroch order-2n equations (all n >= 2).
    i_d = sp.expand(lam - mu * sp.Rational(1, 2))
    i_s = sp.expand((lam + 1 - mu * sp.Rational(1, 2)) * i_d - lam * lam * sp.Rational(1, 2))
    require_zero(i_d + (n * n + 1), "I_d explicit")
    require_zero(i_s - sp.Rational(1, 2) * (n**4 - 2 * n**3 + 5 * n * n + 4 * n - 4), "I_S explicit")
    cp = -(n + 2) / n
    cq = -2 / (n * (n + 1))
    kk = 2 * n
    r_ss_f = -sp.Rational(1, 2) * n * n * cp * cp - sp.Rational(1, 4) * n * n * cq * cq * i_s - n * n
    r_ss_w = sp.Rational(1, 2) * i_d
    div_sf_df = -(lam + 2) * sp.Rational(1, 2) * i_d + i_s
    r_v_f = n * n + n * n * cp + cp * lam - cq * div_sf_df + i_d
    r_v_w = sp.Rational(1, 2) * ((n + 2) ** 2 + i_d)
    bf = sp.cancel(r_v_f + r_ss_f / kk)
    bw = sp.cancel(r_v_w + r_ss_w / kk)
    bchi = sp.cancel((n * cp - 3 * n) * (n + 2) + cp * lam - cq * div_sf_df - 3 * i_d)
    require_zero(sp.cancel(bf + (9 * n * n + n - 4) / (n + 1)), "B_f(n)")
    require_zero(sp.cancel(bw - (n + 1) * (7 * n - 1) / (4 * n)), "B_w(n)")
    require_zero(sp.cancel(bchi + 8 * (2 * n - 1)), "B_chi(n)")
    require_zero(
        sp.cancel(-(bw * wf * wf) / (bf * uf * uf) - n * (7 * n - 1) / (9 * n * n + n - 4)),
        "GNC polar/axial ratio",
    )
    require_zero(
        sp.cancel(bf * uf * uf + (n - 1) ** 2 * (n + 1) * (9 * n * n + n - 4) * sp.Rational(1, 16)),
        "GNC polar prefactor",
    )
    require_zero(
        sp.cancel(bchi * uf * wf - n * (n - 1) ** 2 * (n + 1) * (2 * n - 1)),
        "GNC axial prefactor",
    )
    # Euclidean Kahler-Einstein / complex Monge-Ampere cross-check at f_P = +- i f_S.
    uf2 = -((2 * n) ** 2 - 1) * sp.Rational(1, 4)
    wf2 = (2 * n) * (2 * n - 1) * sp.Rational(1, 2)
    require_zero(sp.cancel((9 * n * n + n - 4) + n * (7 * n - 1) - 4 * (2 * n - 1) * (2 * n + 1)), "KE sum")
    require_zero(sp.cancel((bf * uf * uf - bw * wf * wf) / uf2 - (n - 1) ** 2 * (n + 1)), "CMA polar")
    require_zero(sp.cancel(bchi * uf * wf / wf2 - (n - 1) ** 2 * (n + 1)), "CMA axial")
    # Also verify strict positivity of 9n^2+n-4 and n(7n-1) for n = 2 + k, k >= 0.
    k = sp.Symbol("k")
    require_zero((9 * (k + 2) ** 2 + (k + 2) - 4) - (9 * k * k + 37 * k + 34), "9n^2+n-4 shift")
    require_zero(((k + 2) * (7 * (k + 2) - 1)) - (7 * k * k + 27 * k + 26), "n(7n-1) shift")

    gnc_msg = verify_direct_gnc_2n()
    print(f"[PASS] Section 4 (Theorem 4): Geroch 2-jet (10/10), GNC-to-GN, B_f/B_w/B_chi, KE/CMA, direct 4D GNC (351/351): {gnc_msg}.")


# ---------------------------------------------------------------------------
# Section 5: Theorem 5 — Static Euclidean DeTurck diagonalization & BVP matrix
# ---------------------------------------------------------------------------


def verify_theorem_5():
    tau, s, x, y = sp.symbols("tau s x y")
    cs4 = [tau, s, x, y]
    om2 = 1 + (x * x + y * y) * sp.Rational(1, 2)
    g0 = sp.Matrix([[sp.exp(-2 * s), 0, 0, 0], [0, 1, 0, 0], [0, 0, om2, 0], [0, 0, 0, om2]])
    g0i = sp.Matrix([[sp.exp(2 * s), 0, 0, 0], [0, 1, 0, 0], [0, 0, 1 / om2, 0], [0, 0, 0, 1 / om2]])
    af = sp.Function("A")(s, x, y)
    bf = sp.Function("B")(s, x, y)
    c1 = sp.Function("C1")(s, x, y)
    c2 = sp.Function("C2")(s, x, y)
    tf = sp.Function("T")(s, x, y)
    h1 = sp.Function("H1")(s, x, y)
    h2 = sp.Function("H2")(s, x, y)
    hm = sp.Matrix([
        [af * sp.exp(-2 * s), 0, 0, 0],
        [0, bf, c1, c2],
        [0, c1, tf * om2 * sp.Rational(1, 2) + h1, h2],
        [0, c2, h2, tf * om2 * sp.Rational(1, 2) - h1],
    ])
    gam0 = [
        [
            [
                sp.Rational(1, 2)
                * g0i[m, m]
                * (sp.diff(g0[m, a], cs4[b]) + sp.diff(g0[m, b], cs4[a]) - sp.diff(g0[a, b], cs4[m]))
                for b in range(4)
            ]
            for a in range(4)
        ]
        for m in range(4)
    ]

    def nh(c, a, b):
        return sp.diff(hm[a, b], cs4[c]) - sum(
            gam0[e][c][a] * hm[e, b] + gam0[e][c][b] * hm[a, e]
            for e in range(4)
            if gam0[e][c][a] != 0 or gam0[e][c][b] != 0
        )

    dgam = [
        [
            [sp.Rational(1, 2) * g0i[m, m] * (nh(a, m, b) + nh(b, m, a) - nh(m, a, b)) for b in range(4)]
            for a in range(4)
        ]
        for m in range(4)
    ]
    ql = [g0[m, m] * sum(g0i[a, a] * dgam[m][a][a] for a in range(4)) for m in range(4)]
    z3 = {s: 0, x: 0, y: 0}
    require_zero(ql[0].subs(z3, simultaneous=True), "DT Q_0")
    exp_q1 = (
        af
        - bf
        - sp.diff(af, s) * sp.Rational(1, 2)
        + sp.diff(bf, s) * sp.Rational(1, 2)
        - sp.diff(tf, s) * sp.Rational(1, 2)
        + sp.diff(c1, x)
        + sp.diff(c2, y)
    )
    exp_q2 = (
        -c1
        + sp.diff(c1, s)
        - sp.diff(af, x) * sp.Rational(1, 2)
        - sp.diff(bf, x) * sp.Rational(1, 2)
        + sp.diff(h1, x)
        + sp.diff(h2, y)
    )
    exp_q3 = (
        -c2
        + sp.diff(c2, s)
        - sp.diff(af, y) * sp.Rational(1, 2)
        - sp.diff(bf, y) * sp.Rational(1, 2)
        + sp.diff(h2, x)
        - sp.diff(h1, y)
    )
    require_zero((ql[1] - exp_q1).subs(z3, simultaneous=True), "DT Q_1")
    require_zero((ql[2] - exp_q2).subs(z3, simultaneous=True), "DT Q_2")
    require_zero((ql[3] - exp_q3).subs(z3, simultaneous=True), "DT Q_3")

    def nq(a, b):
        return sp.diff(ql[b], cs4[a]) - sum(gam0[e][a][b] * ql[e] for e in range(4) if gam0[e][a][b] != 0)

    def d_ric(a, b):
        res = sp.Integer(0)
        for m in range(4):
            res += sp.diff(dgam[m][a][b], cs4[m]) - sp.diff(dgam[m][a][m], cs4[b])
            for e in range(4):
                if gam0[m][m][e] != 0:
                    res += gam0[m][m][e] * dgam[e][a][b]
                if gam0[e][m][a] != 0:
                    res -= gam0[e][m][a] * dgam[m][e][b]
                if gam0[e][m][b] != 0:
                    res -= gam0[e][m][b] * dgam[m][a][e]
                if gam0[e][b][a] != 0:
                    res += gam0[e][b][a] * dgam[m][e][m]
        return res

    def l_dt(a, b):
        return sp.expand((2 * (d_ric(a, b) + hm[a, b]) - (nq(a, b) + nq(b, a))).subs(z3, simultaneous=True))

    def laps_1(vv, a):
        return sp.expand(
            sum(
                sp.diff(sp.diff(vv[a], cs4[c]) - sum(gam0[e][c][a + 2] * vv[e - 2] for e in (2, 3)), cs4[c])
                for c in (2, 3)
            ).subs(z3, simultaneous=True)
        )

    def laps_2(mm, a, b):
        return sp.expand(
            sum(
                sp.diff(
                    sp.diff(mm[a][b], cs4[c])
                    - sum(gam0[e][c][a + 2] * mm[e - 2][b] + gam0[e][c][b + 2] * mm[a][e - 2] for e in (2, 3)),
                    cs4[c],
                )
                for c in (2, 3)
            ).subs(z3, simultaneous=True)
        )

    def box_s(fn):
        return (-sp.diff(fn, s, 2) + sp.diff(fn, s) - sp.diff(fn, x, 2) - sp.diff(fn, y, 2)).subs(z3, simultaneous=True)

    require_zero(l_dt(0, 0) - (box_s(af) + 2 * af.subs(z3, simultaneous=True)), "DT A")
    for idx in (1, 2, 3):
        require_zero(l_dt(0, idx), f"DT 0{idx}")
    require_zero(l_dt(1, 1) - (box_s(bf) + 2 * bf.subs(z3, simultaneous=True)), "DT B")
    require_zero((l_dt(2, 2) + l_dt(3, 3)) - (box_s(tf) + 2 * tf.subs(z3, simultaneous=True)), "DT T")
    for a, cf in ((0, c1), (1, c2)):
        require_zero(
            l_dt(1, a + 2) - ((-sp.diff(cf, s, 2) + sp.diff(cf, s) + cf).subs(z3, simultaneous=True) - laps_1([c1, c2], a)),
            f"DT C{a+1}",
        )
    hhat = [[h1, h2], [h2, -h1]]
    require_zero(
        (l_dt(2, 2) - l_dt(3, 3)) * sp.Rational(1, 2)
        - ((-sp.diff(h1, s, 2) + sp.diff(h1, s) - 2 * h1).subs(z3, simultaneous=True) - laps_2(hhat, 0, 0)),
        "DT H1",
    )
    require_zero(
        l_dt(2, 3) - ((-sp.diff(h2, s, 2) + sp.diff(h2, s) - 2 * h2).subs(z3, simultaneous=True) - laps_2(hhat, 0, 1)),
        "DT H2",
    )

    # Gauge operator -B_{g0}(L_W g0) for W = (0, w1, wa1, wa2).
    w1f = sp.Function("w1")(s, x, y)
    wa1 = sp.Function("wa1")(s, x, y)
    wa2 = sp.Function("wa2")(s, x, y)
    wv = [sp.Integer(0), w1f, wa1, wa2]

    def nw(a, b):
        return sp.diff(wv[b], cs4[a]) - sum(gam0[e][a][b] * wv[e] for e in range(4) if gam0[e][a][b] != 0)

    def lw(a, b):
        return nw(a, b) + nw(b, a)

    tr_lw = sum(g0i[a, a] * lw(a, a) for a in range(4))

    def mblw(b):
        res = sp.Rational(1, 2) * sp.diff(tr_lw, cs4[b])
        for a in range(4):
            res -= sp.diff(lw(a, b), cs4[a]) - sum(
                gam0[e][a][a] * lw(e, b) + gam0[e][a][b] * lw(a, e)
                for e in range(4)
                if gam0[e][a][a] != 0 or gam0[e][a][b] != 0
            )
        return sp.expand(res.subs(z3, simultaneous=True))

    require_zero(mblw(0), "P_g0 0")
    require_zero(mblw(1) - (box_s(w1f) + 2 * w1f.subs(z3, simultaneous=True)), "P_g0 1")
    for a, wf in ((0, wa1), (1, wa2)):
        require_zero(
            mblw(a + 2) - ((-sp.diff(wf, s, 2) + sp.diff(wf, s) + wf).subs(z3, simultaneous=True) - laps_1([wa1, wa2], a)),
            f"P_g0 a{a+1}",
        )

    # Normalized boundary matrix M_hat and shifted 1D ODE factorization.
    al, sl, delta, xi = sp.symbols("al sl delta xi")
    lam_a = al * al + al - 2
    m_hat = sp.Matrix([
        [(al + 2) * sp.Rational(1, 2), -sl],
        [-sl * sp.Rational(1, 2), -(al + 1)],
    ])
    det_mh = sp.expand(m_hat[0, 0] * m_hat[1, 1] - m_hat[0, 1] * m_hat[1, 0]).subs(sl * sl, lam_a)
    require_zero(det_mh + al * (al + 2), "det M_hat")
    m_inv = sp.Matrix([
        [al + 1, -sl],
        [-sl * sp.Rational(1, 2), -(al + 2) * sp.Rational(1, 2)],
    ]) / (al * (al + 2))
    prod = m_hat * m_inv
    for i in range(2):
        for j in range(2):
            entry = sp.cancel(sp.expand(prod[i, j]).subs(sl * sl, lam_a))
            require_zero(entry - (1 if i == j else 0), f"M_hat inv [{i},{j}]")
    # Shifted 1D operator: -((xi-delta)^2) + (xi-delta) + al*(al+1) = -(xi + al - delta)*(xi - (al + 1 + delta)).
    require_zero(
        (-((xi - delta) ** 2) + (xi - delta) + al * (al + 1))
        + (xi + al - delta) * (xi - (al + 1 + delta)),
        "1D ODE factorization",
    )

    # Static DeTurck weight-n seed (used in Theorem 7b): A1 = -(n^2-1)/2, C1 = -(n+1)/4, B1=T1=0, H1=S(f).
    n = sp.Symbol("n")
    a_seed = -(n * n - 1) * sp.Rational(1, 2)
    c_seed = -(n + 1) * sp.Rational(1, 4)
    lam_n = n * n + n - 2
    require_zero((n + 2) * sp.Rational(1, 2) * a_seed - lam_n * c_seed, "DT seed Q_1")
    require_zero(-sp.Rational(1, 2) * a_seed - (n + 1) * c_seed - n * (n + 1) * sp.Rational(1, 2), "DT seed Q_a")
    # Check GN-to-GNC inverse map at weight n (u_1 = f -> f_S = -4/(n^2-1) f).
    f_s_fac = -4 / (n * n - 1)
    require_zero(sp.cancel(-(n + 2) / n + lam_n / (n * (n - 1))), "GN->GNC tr mu_n = 0")
    require_zero(sp.cancel(-2 / (n * (n + 1)) - 2 / (n * (n - 1)) - f_s_fac), "GN->GNC S coeff")
    require_zero(sp.cancel(-1 / (n - 1) - 1 / (n + 1) - n * sp.Rational(1, 2) * f_s_fac), "GN->GNC beta")
    require_zero(sp.cancel(-(2 - 2 / (n + 1)) - n * (n - 1) * sp.Rational(1, 2) * f_s_fac), "GN->GNC phi")
    # Check DT seed -> GN gauge via x = y - (n+1)/(4n) r^n grad f.
    xi_dt = -(n + 1) / (4 * n)
    u_dt = a_seed * sp.Rational(1, 2)
    require_zero(sp.cancel(1 + 2 * xi_dt + 2 * u_dt / (n * (n + 1))), "DT seed -> GN S")
    require_zero(sp.cancel(-xi_dt * lam_n + (n + 2) * u_dt / n), "DT seed -> GN tr")
    # Check Wick rotation of g_E = V^2 dtau^2 + g_3 vs g_L = -V^2 dt^2 + g_3 (sign of R_00).
    v0 = sp.Symbol("V0", positive=True)
    v1x, v2xx = sp.symbols("v1x v2xx")
    vf = v0 + v1x * s + sp.Rational(1, 2) * v2xx * s * s
    # R_{00} for diag(sig*V^2, 1): Gamma^1_{00} = -sig*V*V', Gamma^0_{01} = V'/V,
    # R_{00} = d_1 Gamma^1_{00} + Gamma^0_{10} Gamma^1_{00} - 2 Gamma^0_{01} Gamma^1_{00} = -sig*V*V''.
    sig = sp.Symbol("sig")
    g100 = -sig * vf * sp.diff(vf, s)
    g001 = sp.diff(vf, s) / vf
    r00_w = sp.cancel((sp.diff(g100, s) - g001 * g100).subs(s, 0))
    require_zero(r00_w + sig * v0 * v2xx, "Wick R_00")
    print("[PASS] Section 5 (Theorem 5): static DeTurck (7/7), Q_0 (4/4), P_{g0} (4/4), M_hat, 1D factorization, DT seed, GN->GNC.")


# ---------------------------------------------------------------------------
# Section 6: Theorem 6 — Convergent stationary horocyclic metrics on H^2
# ---------------------------------------------------------------------------


def solve_horo_exact(nv, m_max, cs_val, cp_val):
    dq = fmpq(nv * (nv + 1)) - fmpq(9, 4)
    zero = (fmpq(0), fmpq(0))
    one = (fmpq(1), fmpq(0))

    def qadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def qsub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def qmul(a, b):
        return (a[0] * b[0] - dq * a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def qdiv(a, b):
        nm = b[0] * b[0] + dq * b[1] * b[1]
        require(nm > fmpq(0), "horocyclic nonzero norm")
        return ((a[0] * b[0] + dq * a[1] * b[1]) / nm, (a[1] * b[0] - a[0] * b[1]) / nm)

    def qsc(sc, a):
        return (sc * a[0], sc * a[1])

    def sadd(sa, sb, lim=m_max):
        return {k: qadd(sa.get(k, zero), sb.get(k, zero)) for k in (set(sa) | set(sb)) if k[0] + k[1] <= lim}

    def ssub(sa, sb, lim=m_max):
        return {k: qsub(sa.get(k, zero), sb.get(k, zero)) for k in (set(sa) | set(sb)) if k[0] + k[1] <= lim}

    def ssc(sc, sa, lim=m_max):
        return {k: qsc(sc, v) for k, v in sa.items() if k[0] + k[1] <= lim}

    def smul(sa, sb, lim=m_max):
        out = {}
        for (j1, k1), v1 in sa.items():
            if v1 == zero or j1 + k1 > lim:
                continue
            for (j2, k2), v2 in sb.items():
                if v2 == zero or j1 + k1 + j2 + k2 > lim:
                    continue
                kk = (j1 + j2, k1 + k2)
                out[kk] = qadd(out.get(kk, zero), qmul(v1, v2))
        return out

    def sexp(sa, lim=m_max):
        out = {(0, 0): one}
        term = {(0, 0): one}
        for step in range(1, lim + 1):
            term = ssc(fmpq(1, step), smul(term, sa, lim), lim)
            out = sadd(out, term, lim)
        return out

    def ds(sa):
        return {(j, k): qsc(fmpq(-(j + k) * nv), v) for (j, k), v in sa.items()}

    def dx(sa):
        return {(j, k): qmul((fmpq(j + k, 2), fmpq(j - k)), v) for (j, k), v in sa.items()}

    def residuals(us_s, ps_s, qs_s, ws_s, lim):
        us = ds(us_s)
        uss = ds(us)
        ux = dx(us_s)
        uxx = dx(ux)
        usx = dx(us)
        ps = ds(ps_s)
        pss = ds(ps)
        px = dx(ps_s)
        pxx = dx(px)
        psx = dx(ps)
        qs = ds(qs_s)
        qss = ds(qs)
        qx = dx(qs_s)
        qxx = dx(qx)
        qsx = dx(qs)
        ws = ds(ws_s)
        wx = dx(ws_s)
        wxx = dx(wx)
        em2a = sexp(ssc(fmpq(-1), sadd(ps_s, qs_s, lim), lim), lim)
        em4u = sexp(ssc(fmpq(-4), us_s, lim), lim)
        cs = ssub(ws, ssc(fmpq(2), ws_s, lim), lim)
        c2 = sadd(smul(cs, cs, lim), smul(em2a, smul(wx, wx, lim), lim), lim)
        ev = sadd(sadd(ssub(uss, ssc(fmpq(2), us, lim), lim), smul(us, us, lim), lim), ssub(smul(ps, us, lim), ps, lim), lim)
        ev = sadd(ev, smul(em2a, ssub(sadd(uxx, smul(ux, ux, lim), lim), sadd(ux, smul(qx, ux, lim), lim), lim), lim), lim)
        ev = sadd(ev, ssc(fmpq(1, 2), smul(em4u, c2, lim), lim), lim)
        ess = ssub(ssc(fmpq(-1), pss, lim), ssc(fmpq(1, 2), sadd(smul(ps, ps, lim), smul(qs, qs, lim), lim), lim), lim)
        ess = ssub(ess, sadd(ssub(uss, ssc(fmpq(2), us, lim), lim), smul(us, us, lim), lim), lim)
        ess = sadd(ess, ssc(fmpq(1, 2), smul(em4u, smul(em2a, smul(wx, wx, lim), lim), lim), lim), lim)
        etf = ssub(ssc(fmpq(-1), qss, lim), smul(qs, ps, lim), lim)
        etf = ssub(etf, smul(em2a, ssub(sadd(sadd(uxx, smul(ux, ux, lim), lim), ux, lim), smul(px, ux, lim), lim), lim), lim)
        etf = ssub(etf, ssub(smul(qs, us, lim), qs, lim), lim)
        etf = ssub(etf, ssc(fmpq(1, 2), smul(em4u, smul(em2a, smul(wx, wx, lim), lim), lim), lim), lim)
        echi = sadd(sadd(ds(cs), cs, lim), smul(ssub(ps, ssc(fmpq(3), us, lim), lim), cs, lim), lim)
        echi = sadd(echi, smul(em2a, ssub(ssub(wxx, wx, lim), smul(sadd(qx, ssc(fmpq(3), ux, lim), lim), wx, lim), lim), lim), lim)
        bsx = ssc(fmpq(1, 2), ssub(psx, qsx, lim), lim)
        bx = ssub(ssc(fmpq(1, 2), ssub(px, qx, lim), lim), {(0, 0): one}, lim)
        as_ = ssc(fmpq(1, 2), sadd(ps, qs, lim), lim)
        esx = sadd(ssc(fmpq(-1), bsx, lim), smul(bx, qs, lim), lim)
        esx = ssub(esx, ssub(sadd(usx, ssub(smul(ux, us, lim), ux, lim), lim), smul(as_, ux, lim), lim), lim)
        esx = ssub(esx, ssc(fmpq(1, 2), smul(em4u, smul(cs, wx, lim), lim), lim), lim)
        bxx = ssc(fmpq(1, 2), ssub(pxx, qxx, lim), lim)
        k2 = ssc(fmpq(-1), smul(em2a, ssub(bxx, smul(bx, sadd({(0, 0): one}, qx, lim), lim), lim), lim), lim)
        etr = ssub(ssub(ssc(fmpq(2), k2, lim), pss, lim), smul(ps, ps, lim), lim)
        etr = ssub(etr, smul(em2a, ssub(sadd(uxx, smul(ux, ux, lim), lim), sadd(ux, smul(qx, ux, lim), lim), lim), lim), lim)
        etr = ssub(etr, ssub(smul(ps, us, lim), ps, lim), lim)
        etr = sadd(etr, {(0, 0): (fmpq(2), fmpq(0))}, lim)
        etr = sadd(etr, ssc(fmpq(1, 2), smul(em4u, ssub(ssc(fmpq(2), c2, lim), smul(em2a, smul(wx, wx, lim), lim), lim), lim), lim), lim)
        return ev, ess, etf, echi, esx, etr

    u_s = {(1, 0): (cs_val, fmpq(0)), (0, 1): (cs_val, fmpq(0))}
    w_s = {(1, 0): (cp_val, fmpq(0)), (0, 1): (cp_val, fmpq(0))}
    p_s = {}
    q_s = {}
    for j, k in ((1, 0), (0, 1)):
        kk = fmpq(nv)
        al = (fmpq(1, 2), fmpq(j - k))
        p_s[(j, k)] = qsc(-(kk + 2) / kk, u_s[(j, k)])
        q_s[(j, k)] = qsc(fmpq(-1) / (kk * (kk + 1)), qmul(qmul(al, qadd(al, one)), u_s[(j, k)]))

    for m in range(2, m_max + 1):
        ev, ess, etf, echi, _, _ = residuals(u_s, p_s, q_s, w_s, m)
        kk = fmpq(m * nv)
        for j in range(m + 1):
            k = m - j
            al = (fmpq(m, 2), fmpq(j - k))
            d_mk = qadd((kk * (kk + 1) - 2, fmpq(0)), qmul(al, qsub(al, one)))
            r_ev = ev.get((j, k), zero)
            r_ess = ess.get((j, k), zero)
            r_etf = etf.get((j, k), zero)
            r_echi = echi.get((j, k), zero)
            u_mk = qdiv(qsc(fmpq(-1), qadd(r_ev, qsc(fmpq(1) / kk, r_ess))), d_mk)
            p_mk = qadd(qsc(-(kk + 2) / kk, u_mk), qsc(fmpq(1) / (kk * kk), r_ess))
            q_mk = qsc(fmpq(1) / (kk * (kk + 1)), qsub(r_etf, qmul(qmul(al, qadd(al, one)), u_mk)))
            w_mk = qdiv(qsc(fmpq(-1), r_echi), d_mk)
            u_s[(j, k)] = u_mk
            p_s[(j, k)] = p_mk
            q_s[(j, k)] = q_mk
            w_s[(j, k)] = w_mk

    ev, ess, etf, echi, esx, etr = residuals(u_s, p_s, q_s, w_s, m_max)
    for name, res in (("ev", ev), ("ess", ess), ("etf", etf), ("echi", echi), ("esx", esx), ("etr", etr)):
        for kk in sorted(res):
            require(res[kk] == zero, f"horo n={nv} {name}{kk}")
    for ser in (u_s, p_s, q_s, w_s):
        for j, k in sorted(ser):
            v1 = ser[(j, k)]
            v2 = ser.get((k, j), zero)
            require(v1[0] == v2[0] and v1[1] == -v2[1], f"horo reality n={nv} ({j},{k})")
    rhs_os = ssc(fmpq(-1), smul(sexp(ssub(ssc(fmpq(-3), u_s), q_s)), dx(w_s)))
    rhs_ox = smul(sexp(sadd(ssc(fmpq(-3), u_s), p_s)), ssub(ds(w_s), ssc(fmpq(2), w_s)))
    om_s = {(j, k): qsc(fmpq(1, 1 - (j + k) * nv), val) for (j, k), val in rhs_os.items() if j + k >= 1}
    diff_ox = ssub(ssub(dx(om_s), om_s), rhs_ox)
    for kk in sorted(diff_ox):
        require(diff_ox[kk] == zero, f"horo omega_x n={nv} {kk}")


def verify_theorem_6():
    # 6a. Algebraic identities for |D_{m,d}| >= (sqrt(15)/16) n m^2 > (3/16) n m^2.
    n, m, d, nu = sp.symbols("n m d nu")
    nu2 = n * (n + 1) - sp.Rational(9, 4)
    al = m * sp.Rational(1, 2) + sp.I * d * nu
    d_md = sp.expand(m * n * (m * n + 1) - 2 + al * (al - 1))
    re_d = m * m * (n * n + sp.Rational(1, 4)) - d * d * nu * nu + m * (n - sp.Rational(1, 2)) - 2
    im_d = d * (m - 1) * nu
    require_zero(d_md - (re_d + sp.I * im_d), "D_{m,d} Re/Im")
    require_zero(
        (n * n + sp.Rational(1, 4) - nu2 * sp.Rational(1, 4))
        - (n * n * sp.Rational(1, 2) + ((2 * n - 1) ** 2 + 12) * sp.Rational(1, 16)),
        "D_{m,d} Re bound",
    )
    require_zero(nu2 - sp.Rational(15, 16) * n * n - (n - 2) * (n + 18) * sp.Rational(1, 16), "nu_n^2 bound")
    # Also check (1/4 + nu^2) = n(n+1) - 2 < (n+1)^2.
    require_zero(sp.Rational(1, 4) + nu2 - (n * (n + 1) - 2), "|alpha| bound")

    # 6b. Exact 3D Geroch Bianchi identity and reduced horocyclic equations.
    s, x, y = sp.symbols("s x y")
    u = sp.Function("u")(s, x)
    a = sp.Function("a")(s, x)
    b = sp.Function("b")(s, x)
    chi = sp.Function("chi")(s, x)
    vf = sp.exp(-s + u)
    g3d = [sp.Integer(1), sp.exp(2 * a), sp.exp(2 * b)]
    cs = [s, x, y]

    def g3c(i, j, k):
        num = sp.Integer(0)
        if i == j:
            num += sp.diff(g3d[i], cs[k])
        if i == k:
            num += sp.diff(g3d[i], cs[j])
        if j == k:
            num -= sp.diff(g3d[j], cs[i])
        return sp.expand(num / (2 * g3d[i]))

    def r3(j, l):
        res = sp.Integer(0)
        for i in range(3):
            res += sp.diff(g3c(i, j, l), cs[i]) - sp.diff(g3c(i, j, i), cs[l])
            for mm in range(3):
                res += g3c(i, i, mm) * g3c(mm, j, l) - g3c(i, l, mm) * g3c(mm, j, i)
        return sp.expand(res)

    def hess(fn, i, j):
        return sp.expand(sp.diff(fn, cs[i], cs[j]) - sum(g3c(k, i, j) * sp.diff(fn, cs[k]) for k in range(3)))

    dchi = [sp.diff(chi, s), sp.diff(chi, x), sp.Integer(0)]
    dchi2 = dchi[0] ** 2 + sp.exp(-2 * a) * dchi[1] ** 2
    ev = sp.expand((hess(vf, 0, 0) + sp.exp(-2 * a) * hess(vf, 1, 1) + sp.exp(-2 * b) * hess(vf, 2, 2) - vf + dchi2 / (2 * vf**3)) / vf)
    echi = sp.expand(sp.exp(-a - b) * (sp.diff(sp.exp(a + b) * vf**(-3) * dchi[0], s) + sp.diff(sp.exp(b - a) * vf**(-3) * dchi[1], x)))

    def e3(i, j):
        gij = g3d[i] if i == j else sp.Integer(0)
        return sp.expand(r3(i, j) - hess(vf, i, j) / vf + gij - (dchi[i] * dchi[j] - dchi2 * gij) / (2 * vf**4))

    ess = e3(0, 0)
    esx = e3(0, 1)
    require_zero(e3(0, 2), "horo Esy = 0")
    require_zero(e3(1, 2), "horo Exy = 0")
    exx_u = sp.expand(e3(1, 1) * sp.exp(-2 * a))
    eyy_u = sp.expand(e3(2, 2) * sp.exp(-2 * b))
    tr_e = ess + exx_u + eyy_u
    gss = ess - tr_e * sp.Rational(1, 2)
    gxx_u = exx_u - tr_e * sp.Rational(1, 2)
    gyy_u = eyy_u - tr_e * sp.Rational(1, 2)
    as_, ax, bs, bx = sp.diff(a, s), sp.diff(a, x), sp.diff(b, s), sp.diff(b, x)
    lhs_s = (
        sp.diff(gss, s)
        + (as_ + bs) * gss
        - as_ * gxx_u
        - bs * gyy_u
        + sp.exp(-2 * a) * (sp.diff(esx, x) + (bx - ax) * esx)
        + (sp.diff(vf, s) / vf) * ess
        + sp.exp(-2 * a) * (sp.diff(vf, x) / vf) * esx
    )
    rhs_s = -sp.diff(ev, s) * sp.Rational(1, 2) - (sp.diff(vf, s) / vf) * ev - dchi[0] * echi / (2 * vf)
    require_zero(lhs_s - rhs_s, "Geroch Bianchi s")
    lhs_x = (
        sp.diff(esx, s)
        + (as_ + bs) * esx
        + sp.diff(gxx_u, x)
        + bx * (gxx_u - gyy_u)
        + (sp.diff(vf, s) / vf) * esx
        + (sp.diff(vf, x) / vf) * exx_u
    )
    rhs_x = -sp.diff(ev, x) * sp.Rational(1, 2) - (sp.diff(vf, x) / vf) * ev - dchi[1] * echi / (2 * vf)
    require_zero(lhs_x - rhs_x, "Geroch Bianchi x")

    # Verify the 4 reduced (u, p, q, psi) equations and 2 constraints match the 3D Geroch formulas.
    pf = sp.Function("p")(s, x)
    qf = sp.Function("q")(s, x)
    psif = sp.Function("psi")(s, x)
    pq_sub = {
        a: (pf + qf) * sp.Rational(1, 2),
        b: -x + (pf - qf) * sp.Rational(1, 2),
        chi: sp.exp(-2 * s) * psif,
    }
    us, uss, ux, uxx, usx = sp.diff(u, s), sp.diff(u, s, 2), sp.diff(u, x), sp.diff(u, x, 2), sp.diff(u, s, x)
    ps, pss, px, pxx, psx = sp.diff(pf, s), sp.diff(pf, s, 2), sp.diff(pf, x), sp.diff(pf, x, 2), sp.diff(pf, s, x)
    qs, qss, qx, qxx, qsx = sp.diff(qf, s), sp.diff(qf, s, 2), sp.diff(qf, x), sp.diff(qf, x, 2), sp.diff(qf, s, x)
    ws, wx, wxx = sp.diff(psif, s), sp.diff(psif, x), sp.diff(psif, x, 2)
    em2a = sp.exp(-pf - qf)
    em4u = sp.exp(-4 * u)
    cs_p = ws - 2 * psif
    c2_p = cs_p * cs_p + em2a * wx * wx
    ev_exp = uss - 2 * us + us * us + ps * (us - 1) + em2a * (uxx + ux * ux - (1 + qx) * ux) + sp.Rational(1, 2) * em4u * c2_p
    ess_exp = -pss - sp.Rational(1, 2) * (ps * ps + qs * qs) - (uss - 2 * us + us * us) + sp.Rational(1, 2) * em4u * em2a * wx * wx
    etf_exp = -qss - qs * ps - em2a * (uxx + ux * ux + (1 - px) * ux) - qs * (us - 1) - sp.Rational(1, 2) * em4u * em2a * wx * wx
    echi_exp = sp.diff(cs_p, s) + cs_p + (ps - 3 * us) * cs_p + em2a * (wxx - wx - (qx + 3 * ux) * wx)
    bx_p = -1 + (px - qx) * sp.Rational(1, 2)
    esx_exp = -(psx - qsx) * sp.Rational(1, 2) + bx_p * qs - (usx + ux * (us - 1) - (ps + qs) * sp.Rational(1, 2) * ux) - sp.Rational(1, 2) * em4u * cs_p * wx
    k2_p = -em2a * ((pxx - qxx) * sp.Rational(1, 2) - bx_p * (1 + qx))
    etr_exp = 2 * k2_p - pss - ps * ps - em2a * (uxx + ux * ux - (1 + qx) * ux) - ps * (us - 1) + 2 + sp.Rational(1, 2) * em4u * (2 * c2_p - em2a * wx * wx)
    require_zero(ev.subs(pq_sub, simultaneous=True).doit() - ev_exp, "horo EV reduced")
    require_zero(ess.subs(pq_sub, simultaneous=True).doit() - ess_exp, "horo Ess reduced")
    require_zero((exx_u - eyy_u).subs(pq_sub, simultaneous=True).doit() - etf_exp, "horo Etf reduced")
    require_zero((sp.exp(3 * u - s) * echi).subs(pq_sub, simultaneous=True).doit() - echi_exp, "horo Echi reduced")
    require_zero(esx.subs(pq_sub, simultaneous=True).doit() - esx_exp, "horo Esx reduced")
    require_zero((exx_u + eyy_u).subs(pq_sub, simultaneous=True).doit() - etr_exp, "horo Etr reduced")

    # 6c. Determinant of 4D Eddington-Finkelstein horocyclic metric = -exp(2u + 2p - 2x).
    r_s, e2u, epq, epmq, om_s = sp.symbols("r e2u epq epmq om")
    g_ef = sp.Matrix([
        [-r_s * r_s * e2u, e2u, 0, -r_s * r_s * e2u * om_s],
        [e2u, (1 - e2u) / (r_s * r_s), 0, e2u * om_s],
        [0, 0, epq, 0],
        [-r_s * r_s * e2u * om_s, e2u * om_s, 0, epmq - r_s * r_s * e2u * om_s * om_s],
    ])
    require_zero(sp.cancel(g_ef.det() + e2u * epq * epmq), "horo det g_EF")

    # 6d. Exact series verification over Q(i*nu_n) for (n, M) = (2, 5), (3, 4), (4, 3).
    solve_horo_exact(2, 5, fmpq(1, 2), fmpq(1, 3))
    solve_horo_exact(3, 4, fmpq(1, 2), fmpq(1, 3))
    solve_horo_exact(4, 3, fmpq(1, 2), fmpq(1, 3))
    print("[PASS] Section 6 (Theorem 6): |D_{m,d}| bound, Geroch Bianchi (s,x), det(g_EF), exact Q(i*nu_n) series (n=2 M=5, n=3 M=4, n=4 M=3).")


# ---------------------------------------------------------------------------
# Section 7: Theorem 7 — Gevrey bound & geodesic-flow non-reducibility
# ---------------------------------------------------------------------------


def verify_theorem_7():
    # 7a. Gevrey factorial inequality: (m-1)^2 - 4(m-3) = (m-3)^2 + 4 > 0, and exact S_2(m) <= 3.
    m = sp.Symbol("m")
    require_zero((m - 1) ** 2 - 4 * (m - 3) - ((m - 3) ** 2 + 4), "Gevrey poly")
    facts = [1]
    for k in range(1, 41):
        facts.append(facts[-1] * k)
    for mv in range(2, 41):
        den = facts[mv - 1] ** 2
        total = sum(Fraction((facts[i] * facts[mv - i]) ** 2, den) for i in range(1, mv))
        require(total <= Fraction(3, 1), f"Gevrey S_2({mv}) <= 3")

    # 7b. Null-cone symbol reduction in GN and GNC.
    n, u1, x2u, fs, xfs, x2fs = sp.symbols("n u1 x2u fs xfs x2fs")
    lam = n * n + n - 2
    h1_xi = -(n + 2) / n * u1 - 2 / (n * (n + 1)) * (x2u + lam * sp.Rational(1, 2) * u1)
    require_zero(sp.cancel(h1_xi - (-4 / (n + 1) * u1 - 2 / (n * (n + 1)) * (x2u + n * n * u1))), "h1(xi,xi) GN")
    require_zero(sp.cancel(-4 / (n + 1) * (-(n * n - 1) * sp.Rational(1, 4)) - (n - 1)), "GN->GNC (n-1)")
    for sgn in (1, -1):
        gnc_null = (
            -n * (n - 1) * sp.Rational(1, 2) * fs
            + sgn * sp.I * n * xfs
            + x2fs
            + lam * sp.Rational(1, 2) * fs
        )
        require_zero(gnc_null - ((n - 1) * fs + (x2fs + sgn * sp.I * n * xfs)), f"GNC null sgn={sgn}")

    # 7c. Laplace integral ODE for P_alpha(cosh t) and Weierstrass substitution.
    ch, sh, cs, sn, al = sp.symbols("ch sh cs sn al")
    aa = ch + sh * cs
    at = sh + ch * cs
    lhs = sh * (al * (al - 1) * at * at + al * aa * aa) + ch * al * aa * at - al * (al + 1) * sh * aa * aa
    rhs = al * cs * aa - al * (al - 1) * sh * sn * sn
    diff_ode = sp.expand(lhs - rhs).subs({ch * ch: 1 + sh * sh, sn * sn: 1 - cs * cs}, simultaneous=True)
    diff_ode = sp.expand(diff_ode).subs(ch**3, ch * (1 + sh * sh))
    require_zero(diff_ode, "Laplace integral ODE")

    et, xv = sp.symbols("et xv")
    ch_e = (et + 1 / et) * sp.Rational(1, 2)
    sh_e = (et - 1 / et) * sp.Rational(1, 2)
    cos_e = (1 - xv * xv) / (1 + xv * xv)
    require_zero(sp.cancel((ch_e + sh_e * cos_e) - et * (1 + (xv / et) ** 2) / (1 + xv * xv)), "Weierstrass sub")

    # 7d. Certified acb values of I(nu_n, n) and reflection identity |Gamma(1/2+i nu)|^2 = pi/cosh(pi nu).
    ctx.dps = 50
    pi = arb.pi()
    vals = []
    for nv in (2, 3, 4):
        nu = (arb(nv * (nv + 1)) - arb(9) / arb(4)).sqrt()
        om = arb(nv)
        gh = abs(acb(arb(1) / arb(2), nu).gamma())
        refl_diff = abs(gh * gh - pi / (pi * nu).cosh())
        require_pos(arb(10) ** (-40) - refl_diff, f"Gamma reflection n={nv}")
        g1 = abs(acb(arb(1) / arb(4), (nu + om) / arb(2)).gamma())
        g2 = abs(acb(arb(1) / arb(4), (nu - om) / arb(2)).gamma())
        i_val = (pi * nu).cosh() / (arb(2) * pi * pi) * (g1 * g1) * (g2 * g2)
        require_pos(i_val - arb(1), f"I(nu_{nv}, {nv}) > 1")
        vals.append(f"I(nu_{nv},{nv})={i_val.str(10)}")
    print(f"[PASS] Section 7 (Theorem 7): Gevrey S_2<=3 (m=2..40), null-cone symbol, Laplace ODE, Weierstrass, {', '.join(vals)}.")


def main():
    print(
        f"PC-4320 standalone verifier (Python {sys.version.split()[0]}, "
        f"SymPy {sp.__version__}, python-flint {flint.__version__})"
    )
    verify_theorem_1()
    verify_theorem_2c()
    verify_theorem_3()
    verify_theorem_4()
    verify_theorem_5()
    verify_theorem_6()
    verify_theorem_7()
    print(f"ALL CHECKS PASSED: {CHECK_COUNT} exact/certified checks.")


if __name__ == "__main__":
    main()
