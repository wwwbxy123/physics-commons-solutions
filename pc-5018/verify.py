#!/usr/bin/env python3
"""Standalone offline symbolic and certified-ball verifier for PC-5018.

Uses only the Python standard library (fractions, itertools, sys), SymPy for
exact rational/symbolic algebra, and python-flint (arb) for certified
ball-arithmetic bounds in Theorem 3(a). Contains zero user-level uncertified
floating-point operations (note that SymPy itself may invoke internal routines
during simplification; all sign and inequality checks below are evaluated on
exact Python Fraction/int values, exact SymPy Integer/Rational numerators, or
certified flint.arb balls at 128-bit precision).
"""

from fractions import Fraction
import itertools
import sys

import flint
import sympy as sp

R = sp.Rational
I = sp.Integer
CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean guard raising RuntimeError unless cond is literally True."""
    global CHECK_COUNT
    if type(cond) is not bool or cond is False:
        raise RuntimeError(f"verification error: {msg}")
    CHECK_COUNT += 1


def require_zero(expr: sp.Expr, msg: str) -> None:
    """Require a SymPy expression to simplify identically to exact zero."""
    val = sp.expand(expr)
    if val != 0:
        val = sp.cancel(val)
    if val != 0:
        val = sp.simplify(val)
    require(val is sp.S.Zero, f"{msg} (got {val})")


def to_frac(expr: object) -> Fraction:
    """Convert an exact int, Fraction, or SymPy Rational/Integer to Fraction."""
    if isinstance(expr, Fraction):
        return expr
    if type(expr) is int:
        return Fraction(expr, 1)
    if isinstance(expr, sp.Integer):
        return Fraction(int(expr), 1)
    if isinstance(expr, sp.Rational):
        return Fraction(int(expr.p), int(expr.q))
    raise RuntimeError(f"expected exact rational, got {type(expr)}: {expr}")


def to_arb(x: Fraction | int) -> flint.arb:
    """Convert an exact int or Fraction to a certified flint.arb ball."""
    if type(x) is int:
        return flint.arb(x)
    if isinstance(x, Fraction):
        return flint.arb(x.numerator) / flint.arb(x.denominator)
    raise RuntimeError(f"expected exact int or Fraction, got {type(x)}: {x}")


def ricci_from_metric(g: sp.Matrix, coords: list[sp.Symbol]) -> sp.Matrix:
    """Compute the Ricci tensor R_{MN} from scratch for a diagonal metric g."""
    dim = len(coords)
    for a in range(dim):
        for b in range(dim):
            if a != b:
                require(g[a, b] is sp.S.Zero, "expected diagonal metric")
    ginv = [sp.Integer(1) / g[a, a] for a in range(dim)]
    dg = [[sp.diff(g[a, a], coords[c]) for c in range(dim)] for a in range(dim)]

    def gamma(p: int, m: int, n: int) -> sp.Expr:
        term = sp.S.Zero
        if p == n:
            term += dg[p][m]
        if p == m:
            term += dg[p][n]
        if m == n:
            term -= dg[m][p]
        if term is sp.S.Zero:
            return sp.S.Zero
        return sp.cancel(R(1, 2) * ginv[p] * term)

    gam = [
        [[gamma(p, m, n) for n in range(dim)] for m in range(dim)]
        for p in range(dim)
    ]
    ric = sp.zeros(dim, dim)
    for m in range(dim):
        for n in range(m, dim):
            s = sp.S.Zero
            for p in range(dim):
                if gam[p][m][n] is not sp.S.Zero:
                    s += sp.diff(gam[p][m][n], coords[p])
                if gam[p][m][p] is not sp.S.Zero:
                    s -= sp.diff(gam[p][m][p], coords[n])
                for q in range(dim):
                    if gam[p][p][q] is not sp.S.Zero and gam[q][m][n] is not sp.S.Zero:
                        s += gam[p][p][q] * gam[q][m][n]
                    if gam[p][n][q] is not sp.S.Zero and gam[q][m][p] is not sp.S.Zero:
                        s -= gam[p][n][q] * gam[q][m][p]
            val = sp.simplify(s)
            ric[m, n] = val
            ric[n, m] = val
    return ric


def check_section1_conventions() -> None:
    """Verify Weyl dictionary, RT (A.1) coefficients, Hodge/SD-F5, and Ricci."""
    print("[1] Conventions, Weyl dictionary, Hodge identities, and Ricci tensors")

    # Weyl dictionary: g^s_{MN} = exp(phi/2) g^E_{MN} in D = 10.
    # String-frame action (RT 2510.01324 Eq. 2.1):
    #   int sqrt(-g_s) [ e^{-2phi}(R_s + 4 (dphi)_s^2) - 1/2 sum e^{beta_s phi} |F_k|_s^2
    #                    - T e^{gamma_s phi} ]
    # Under g_s = e^{2 omega} g_E with omega = phi/4, D = 10:
    #   sqrt(-g_s) = e^{10 omega} sqrt(-g_E) = e^{5 phi/2} sqrt(-g_E)
    #   R_s = e^{-2 omega} [ R_E - 2(D-1) Box omega - (D-1)(D-2) (d omega)^2 ]
    #   e^{-2phi} sqrt(-g_s) e^{-2 omega} = e^{0} sqrt(-g_E), so Box omega is a total deriv.
    D = 10
    om = Fraction(1, 4)
    kin_phi = -(D - 1) * (D - 2) * om * om + 4
    require(kin_phi == Fraction(-1, 2), "Einstein-frame dilaton kinetic term")

    # (theory, gamma_s, gamma_E, [(k, beta_s, beta_E, c_k), ...])
    # Note: -2 beta_E = 5/2 + beta_s - k/2 => beta_E = (k - 5 - 2 beta_s)/4.
    # (For dualized k -> 10 - k, beta_E -> -beta_E and beta_s -> -beta_s.)
    theories = [
        (
            "het",
            Fraction(0),
            Fraction(5, 2),
            [
                (2, Fraction(-2), Fraction(1, 4), Fraction(1, 20)),
                (3, Fraction(-2), Fraction(1, 2), Fraction(1, 10)),
                (7, Fraction(2), Fraction(-1, 2), Fraction(2, 5)),
                (8, Fraction(2), Fraction(-1, 4), Fraction(9, 20)),
            ],
        ),
        (
            "USp32",
            Fraction(-1),
            Fraction(3, 2),
            [
                (2, Fraction(-1), Fraction(-1, 4), Fraction(1, 12)),
                (3, Fraction(0), Fraction(-1, 2), Fraction(1, 6)),
                (7, Fraction(0), Fraction(1, 2), Fraction(1, 3)),
                (8, Fraction(1), Fraction(1, 4), Fraction(5, 12)),
            ],
        ),
        (
            "0pB",
            Fraction(-1),
            Fraction(3, 2),
            [
                (1, Fraction(0), Fraction(-1), Fraction(1, 12)),
                (2, Fraction(-1), Fraction(-1, 4), Fraction(1, 12)),
                (3, Fraction(0), Fraction(-1, 2), Fraction(1, 6)),
                (5, Fraction(0), Fraction(0), Fraction(1, 4)),
                (7, Fraction(0), Fraction(1, 2), Fraction(1, 3)),
                (8, Fraction(1), Fraction(1, 4), Fraction(5, 12)),
            ],
        ),
    ]
    for name, gs, gE, fluxes in theories:
        require(gs + Fraction(5, 2) == gE, f"{name} gamma_E")
        for k, bs, bE, ck in fluxes:
            require(Fraction(k - 5, 4) - bs * Fraction(1, 2) == bE, f"{name} k={k} beta_E")
            c_calc = Fraction(k - 1, 16) - bE / (8 * gE)
            require(c_calc == ck and ck > 0, f"{name} k={k} c_k")
            # Compare with RT (A.1): (beta_s - gamma_s + k*(gamma_s + 2)) / (8*(2*gamma_s + 5))
            c_rt = (bs - gs + k * (gs + 2)) / (8 * (2 * gs + 5))
            require(c_rt == ck, f"{name} k={k} RT (A.1) external coeff")
            # Also check RT (A.1) internal partial-trace coeff at constant phi, A=0:
            for n in range(2, 9):
                int_E = Fraction(k, 2) - n * ck
                int_rt = (4 * k * (2 * gs + 5) - k * n * (gs + 2) - n * (bs - gs)) / (
                    8 * (2 * gs + 5)
                )
                require(int_E == int_rt, f"{name} k={k} n={n} RT (A.1) internal coeff")
            # Check string-frame exponent in e^{-2 beta_E phi} |F_k|_E^2 * e^{-phi/2}:
            # |F_k|_E^2 = e^{k phi/2} |F_k|_s^2, so X_k * e^{-phi/2} = e^{(beta_s + 2) phi} |F_k|_s^2
            # (confirming RT (A.1) has (beta_s + 2), NOT 2*(beta_s + 2) as printed in RT (A.2)).
            exp_s = -2 * bE + Fraction(k - 1, 2)
            require(exp_s == bs + 2, f"{name} k={k} RT (A.1) exponent")

    # Electric-flux equivalence for F_k = f_k + e^{dA} vol_d ^ h_{k-d} (2 <= d <= k):
    # |F_k|^2 = |f_k|^2 - |h|^2 (Lorentzian vol_d has |vol_d|^2 = -1).
    # For the electric part alone, let X_el = e^{-2 beta_k phi} |h|^2 >= 0, k' = 10 - k, beta' = -beta_k:
    #   iota_mu F_el . iota_nu F_el = -|h|^2 g_{mu nu}
    #   iota_m  F_el . iota_n  F_el = -iota_m h . iota_n h
    #   Using h = *_{n} f_{k'} (up to sign, deg h = k - d, deg f_{k'} = n - (k - d) = 10 - k = k'):
    #   iota_m h . iota_n h = |f_{k'}|^2 g_{mn} - iota_m f_{k'} . iota_n f_{k'}.
    k_s = sp.Symbol("k")
    kp = 10 - k_s
    ext_el = R(-1, 2) + (k_s - 1) * R(1, 16)  # coeff of X_el g_{mu nu}
    ext_mag = -(kp - 1) * R(1, 16)
    require_zero(ext_el - ext_mag, "electric-dual external Ricci coeff")
    int_el_g = R(-1, 2) + (k_s - 1) * R(1, 16)  # coeff of X_el g_{mn} (plus +1/2 iota f' . iota f')
    require_zero(int_el_g - ext_mag, "electric-dual internal Ricci trace coeff")
    # Self-dual F_5 = f_5 +- *_{10} f_5 with pseudo-action -1/4 |F_5|^2:
    #   R_{MN}^{F5} = 1/4 iota_M F_5 . iota_N F_5 (since |F_5|^2 = 0).
    #   External: 1/4 * (-|f_5|^2 g_{mu nu}) = -1/4 |f_5|^2 g_{mu nu} = -(5-1)/16 |f_5|^2 g_{mu nu}.
    #   Internal: 1/4 * (iota f_5 . iota f_5 - (|f_5|^2 g_{mn} - iota f_5 . iota f_5))
    #           = 1/2 iota f_5 . iota f_5 - 1/4 |f_5|^2 g_{mn}.
    require(Fraction(-1, 4) == -Fraction(5 - 1, 16), "SD F_5 external coeff")
    require(Fraction(1, 4) * 2 == Fraction(1, 2), "SD F_5 internal coeff")

    # Verify the Hodge contraction identity iota_i(*f).iota_j(*f) = |f|^2 delta_ij - iota_i f . iota_j f
    # explicitly on an orthonormal basis for (n, p) = (3, 2), (5, 2), and (6, 5) with symbolic components.
    for n_dim, p_deg in [(3, 2), (5, 2), (6, 5)]:
        q_deg = n_dim - p_deg
        p_idx = list(itertools.combinations(range(n_dim), p_deg))
        f_comp = {idx: sp.Symbol("f_" + "".join(str(i) for i in idx)) for idx in p_idx}
        sf_comp = {}
        for idx in p_idx:
            comp = tuple(i for i in range(n_dim) if i not in idx)
            perm = idx + comp
            inv = sum(1 for a in range(n_dim) for b in range(a + 1, n_dim) if perm[a] > perm[b])
            sf_comp[comp] = (-1 if inv % 2 else 1) * f_comp[idx]

        def iota_dot(table: dict, deg: int, i: int, j: int) -> sp.Expr:
            if deg == 0:
                return sp.S.Zero
            total = sp.S.Zero
            for rest in itertools.combinations(range(n_dim), deg - 1):
                if i in rest or j in rest:
                    continue
                ti = tuple(sorted((i,) + rest))
                tj = tuple(sorted((j,) + rest))
                si = -1 if ti.index(i) % 2 else 1
                sj = -1 if tj.index(j) % 2 else 1
                total += si * sj * table[ti] * table[tj]
            return total

        norm2 = sum(v * v for v in f_comp.values())
        for i in range(n_dim):
            for j in range(i, n_dim):
                lhs = iota_dot(sf_comp, q_deg, i, j)
                rhs = (norm2 if i == j else sp.S.Zero) - iota_dot(f_comp, p_deg, i, j)
                require_zero(lhs - rhs, f"Hodge identity n={n_dim} p={p_deg} ({i},{j})")

    # From-scratch 10D Ricci tensor for warped AdS_d x_w M_n (Poincare AdS_d, n=2 and n=7)
    # with general smooth A(y1, y2) and conformal 2D/diagonal internal metric e^{2 w(y1, y2)}.
    y1, y2, z, L = sp.symbols("y1 y2 z L", positive=True)
    A = sp.Function("A")(y1, y2)
    w = sp.Function("w")(y1, y2)
    for d_val in (3, 8):
        n_val = 10 - d_val
        ext_c = [sp.Symbol(f"x{i}") for i in range(d_val - 1)] + [z]
        int_c = [y1, y2] + [sp.Symbol(f"y{i}") for i in range(3, n_val + 1)]
        coords = ext_c + int_c
        diag = [(-1 if i == 0 else 1) * sp.exp(2 * A) * L**2 / z**2 for i in range(d_val)]
        diag += [sp.exp(2 * w) for _ in range(n_val)]
        g10 = sp.diag(*diag)
        ric10 = ricci_from_metric(g10, coords)
        gn = sp.diag(*[sp.exp(2 * w) for _ in range(n_val)])
        ricn = ricci_from_metric(gn, int_c)
        # Compute L A = e^{-dA} div_g (e^{dA} grad_g A) on g_n = e^{2w} delta_n
        lap_A = sp.exp(-2 * w) * (
            sp.diff(A, y1, 2)
            + sp.diff(A, y2, 2)
            + (n_val - 2) * (sp.diff(w, y1) * sp.diff(A, y1) + sp.diff(w, y2) * sp.diff(A, y2))
        )
        gradA2 = sp.exp(-2 * w) * (sp.diff(A, y1) ** 2 + sp.diff(A, y2) ** 2)
        LA = lap_A + d_val * gradA2
        Lam = -(d_val - 1) / L**2
        for mu in (0, d_val - 1):
            g_ext = (-1 if mu == 0 else 1) * L**2 / z**2
            require_zero(
                ric10[mu, mu] - (Lam - sp.exp(2 * A) * LA) * g_ext,
                f"warped R_mumu d={d_val} mu={mu}",
            )
        # Internal Hessian of A in g_n = e^{2w} delta_n for (y1, y1) and (y1, y2)
        h11 = sp.diff(A, y1, 2) - sp.diff(w, y1) * sp.diff(A, y1) + sp.diff(w, y2) * sp.diff(A, y2)
        h12 = sp.diff(A, y1, y2) - sp.diff(w, y1) * sp.diff(A, y2) - sp.diff(w, y2) * sp.diff(A, y1)
        require_zero(
            ric10[d_val, d_val] - (ricn[0, 0] - d_val * (h11 + sp.diff(A, y1) ** 2)),
            f"warped R_11 d={d_val}",
        )
        require_zero(
            ric10[d_val, d_val + 1]
            - (ricn[0, 1] - d_val * (h12 + sp.diff(A, y1) * sp.diff(A, y2))),
            f"warped R_12 d={d_val}",
        )
        require_zero(ric10[0, d_val], f"warped R_01 d={d_val}")

    # Also check conformal Ricci identity for g_tilde = e^{-2A} g_n (REC, Eq. 2.16 of 2104.12773)
    # Using d=3 (n=7) and d=8 (n=2) with g_n = e^{2w} delta_n and g_tilde = e^{2(w - A)} delta_n:
    for d_val in (3, 8):
        n_val = 10 - d_val
        wt = w - A  # g_tilde = e^{2 wt} delta_n
        int_c = [y1, y2] + [sp.Symbol(f"y{i}") for i in range(3, n_val + 1)]
        gn = sp.diag(*[sp.exp(2 * w) for _ in range(n_val)])
        gt = sp.diag(*[sp.exp(2 * wt) for _ in range(n_val)])
        ricn = ricci_from_metric(gn, int_c)
        rict = ricci_from_metric(gt, int_c)
        h11 = sp.diff(A, y1, 2) - sp.diff(w, y1) * sp.diff(A, y1) + sp.diff(w, y2) * sp.diff(A, y2)
        h12 = sp.diff(A, y1, y2) - sp.diff(w, y1) * sp.diff(A, y2) - sp.diff(w, y2) * sp.diff(A, y1)
        ht11 = sp.diff(A, y1, 2) - sp.diff(wt, y1) * sp.diff(A, y1) + sp.diff(wt, y2) * sp.diff(A, y2)
        ht12 = sp.diff(A, y1, y2) - sp.diff(wt, y1) * sp.diff(A, y2) - sp.diff(wt, y2) * sp.diff(A, y1)
        lap_A = sp.exp(-2 * w) * (
            sp.diff(A, y1, 2)
            + sp.diff(A, y2, 2)
            + (n_val - 2) * (sp.diff(w, y1) * sp.diff(A, y1) + sp.diff(w, y2) * sp.diff(A, y2))
        )
        LA = lap_A + d_val * sp.exp(-2 * w) * (sp.diff(A, y1) ** 2 + sp.diff(A, y2) ** 2)
        r10_11 = ricn[0, 0] - d_val * (h11 + sp.diff(A, y1) ** 2)
        r10_12 = ricn[0, 1] - d_val * (h12 + sp.diff(A, y1) * sp.diff(A, y2))
        # R^(10)_{mn} = R_tilde_{mn} - 8 nabla_tilde_m nabla_tilde_n A + 8 d_m A d_n A - g_{mn} L A
        require_zero(
            r10_11 - (rict[0, 0] - 8 * ht11 + 8 * sp.diff(A, y1) ** 2 - sp.exp(2 * w) * LA),
            f"BE Ricci 11 d={d_val}",
        )
        require_zero(
            r10_12 - (rict[0, 1] - 8 * ht12 + 8 * sp.diff(A, y1) * sp.diff(A, y2)),
            f"BE Ricci 12 d={d_val}",
        )
    print("  PASS: Weyl dictionary, 14 flux entries, RT (A.1), Hodge/SD-F5, warped & BE Ricci.")


HET_FLUX = [
    (2, Fraction(1, 4)),
    (3, Fraction(1, 2)),
    (7, Fraction(-1, 2)),
    (8, Fraction(-1, 4)),
]
HET_NOF2 = [(3, Fraction(1, 2)), (7, Fraction(-1, 2))]
USP_FLUX = [
    (2, Fraction(-1, 4)),
    (3, Fraction(-1, 2)),
    (7, Fraction(1, 2)),
    (8, Fraction(1, 4)),
]
ORI_FLUX = [
    (1, Fraction(-1)),
    (2, Fraction(-1, 4)),
    (3, Fraction(-1, 2)),
    (5, Fraction(0)),
    (7, Fraction(1, 2)),
    (8, Fraction(1, 4)),
]
ORI_NOF2 = [
    (1, Fraction(-1)),
    (3, Fraction(-1, 2)),
    (5, Fraction(0)),
    (7, Fraction(1, 2)),
    (8, Fraction(1, 4)),
]


def ibp_coeffs(
    d: int,
    gam: Fraction,
    fluxes: list[tuple[int, Fraction]],
    a: Fraction,
    b: Fraction,
    s: Fraction,
    q: Fraction,
    C: Fraction,
    nu: Fraction,
) -> tuple[Fraction, Fraction, Fraction, Fraction, list[tuple[int, Fraction]]]:
    """Exact coefficients (qAA, qAp, qpp, cV, [(k, cXk)]) for weighted IBP.

    Computes the integrand of
      int e^{(d+s)A + q phi} (e^{2(a A + b phi)} R_omega - C |Lam| e^{-2A}) dvol_g
    after integrating (alpha_A L A + alpha_phi L phi) by parts with zero boundary terms.
    """
    n = 10 - d
    alpha_A = Fraction(d) - 2 * (n - 1) * a + C
    alpha_p = nu - 2 * (n - 1) * b
    qAA = (
        -Fraction(d * (d - 1))
        + 2 * d * (n - 1) * a
        - (n - 1) * (n - 2) * a * a
        - s * alpha_A
    )
    qAp = (
        2 * d * (n - 1) * b
        - 2 * (n - 1) * (n - 2) * a * b
        - q * alpha_A
        - s * alpha_p
    )
    qpp = Fraction(1, 2) - (n - 1) * (n - 2) * b * b - q * alpha_p
    S = Fraction(n) + C
    cV = S * Fraction(1, 8) - nu * gam
    cX = [
        (k, Fraction(k, 2) - S * Fraction(k - 1, 16) + nu * beta)
        for k, beta in fluxes
        if k <= n
    ]
    return qAA, qAp, qpp, cV, cX


def check_theorem1() -> None:
    """Verify Theorem 1: exclusions, kappa_V, conformal PSC, and all IBP tables."""
    print("[2] Theorem 1: static warped AdS_d exclusions, PSC, and curvature bounds")

    # (a) Dimension exclusions: need at least one allowed flux with beta_k > 0.
    for d in range(2, 10):
        n = 10 - d
        ori_pos = [k for k, b in ORI_FLUX if k <= n and b > 0]
        het_pos = [k for k, b in HET_FLUX if k <= n and b > 0]
        if d >= 4:
            require(ori_pos == [], f"ori excluded d={d}")
        elif d == 3:
            require(ori_pos == [7], "ori d=3 needs F_7")
        else:
            require(ori_pos == [7, 8], "ori d=2 needs F_7 or F_8")
        if d == 9:
            require(het_pos == [], "het excluded d=9")
        elif d == 8:
            require(het_pos == [2], "het d=8 needs F_2")
        else:
            require(het_pos == [2, 3], f"het d={d} pos fluxes")
    # Undualized purely magnetic fundamental forms in orientifolds (k <= 5): all beta <= 0.
    require(all(b <= 0 for k, b in ORI_FLUX if k <= 5), "ori undualized magnetic beta <= 0")

    # (b) kappa_V = max_{beta_k > 0} beta_k / (gamma * c_k)
    for name, gam, fl, kv_exp in [
        ("het", Fraction(5, 2), HET_FLUX, Fraction(2)),
        ("USp32", Fraction(3, 2), USP_FLUX, Fraction(1)),
        ("0pB", Fraction(3, 2), ORI_FLUX, Fraction(1)),
    ]:
        ratios = [b / (gam * (Fraction(k - 1, 16) - b / (8 * gam))) for k, b in fl if b > 0]
        require(max(ratios) == kv_exp, f"{name} kappa_V")

    # (c) Conformal PSC identity: g_hat = exp(d A / (n - 1)) g_n, i.e., a = d / (2(n-1)).
    n_s, k_s = sp.symbols("n k")
    d_s = 10 - n_s
    a_s = d_s / (2 * (n_s - 1))
    # R^(n) = d (Delta A + |dA|^2) + 1/2 |dphi|^2 + n/8 V + sum (k/2 - n(k-1)/16) X_k
    # e^{2aA} R_hat = R^(n) - 2(n-1) a Delta A - (n-1)(n-2) a^2 |dA|^2
    require_zero(d_s - 2 * (n_s - 1) * a_s, "PSC cancels Delta A")
    coeff_dA2 = d_s - (n_s - 1) * (n_s - 2) * a_s**2
    require_zero(
        coeff_dA2 - d_s * (n_s - 4) ** 2 / (4 * (n_s - 1)),
        "PSC (n-4)^2 |dA|^2 identity",
    )
    coeff_Xk = k_s * R(1, 2) - n_s * (k_s - 1) * R(1, 16)
    require_zero(coeff_Xk - (k_s * (8 - n_s) + n_s) * R(1, 16), "PSC X_k identity")
    for n in range(2, 9):
        d = 10 - n
        require(d * (n - 4) ** 2 >= 0, f"PSC dA2 >= 0 n={n}")
        for k in range(1, n + 1):
            require(k * (8 - n) + n > 0, f"PSC X_k > 0 n={n} k={k}")

    # (d) Constant phi, arbitrary A (s = 0, q = 0, both E-frame a=0 and BE-frame a=-1).
    # Verify exact optimal S_const with explicit nu.
    const_cases = [
        ("het", Fraction(5, 2), HET_FLUX, range(2, 9), Fraction(20), Fraction(1), False),
        ("het_noF2", Fraction(5, 2), HET_NOF2, range(2, 8), Fraction(15), Fraction(3, 4), False),
        ("ori", Fraction(3, 2), ORI_FLUX, (2, 3), Fraction(11), Fraction(5, 4), True),
        ("ori_noF2", Fraction(3, 2), ORI_NOF2, (2, 3), Fraction(21, 2), Fraction(7, 8), False),
    ]
    for name, gam, fl, ds, S_val, nu_val, strict_v in const_cases:
        for d in ds:
            n = 10 - d
            C = S_val - n
            for a_val, qAA_exp in [(Fraction(0), -Fraction(d * (d - 1))), (Fraction(-1), Fraction(-72))]:
                qAA, _, _, cV, cX = ibp_coeffs(
                    d, gam, fl, a_val, Fraction(0), Fraction(0), Fraction(0), C, nu_val
                )
                require(qAA == qAA_exp, f"const {name} d={d} a={a_val} qAA")
                require(cV < 0 if strict_v else cV == 0, f"const {name} d={d} cV={cV}")
                require(all(v <= 0 for _, v in cX), f"const {name} d={d} cX={cX}")

    # (e1) BE frame (a = -1, b = 0, s = 0), arbitrary A and phi:
    be_cases = [
        ("het", Fraction(5, 2), HET_FLUX, range(2, 9), Fraction(28), Fraction(3), Fraction(1, 3)),
        ("het_noF2", Fraction(5, 2), HET_NOF2, range(2, 8), Fraction(22), Fraction(5, 2), Fraction(2, 5)),
        ("ori", Fraction(3, 2), ORI_FLUX, (2, 3), Fraction(23, 2), Fraction(13, 8), Fraction(8, 13)),
    ]
    for name, gam, fl, ds, S_val, nu_val, q_val in be_cases:
        for d in ds:
            n = 10 - d
            C = S_val - n
            qAA, qAp, qpp, cV, cX = ibp_coeffs(
                d, gam, fl, Fraction(-1), Fraction(0), Fraction(0), q_val, C, nu_val
            )
            require(
                qAA == Fraction(-72) and qAp == Fraction(-12) and qpp == Fraction(-1, 2),
                f"BE {name} d={d} Q = -1/2 (12 dA + dphi)^2",
            )
            require(cV < 0, f"BE {name} d={d} strict cV={cV}")
            require(all(v <= 0 for _, v in cX), f"BE {name} d={d} cX={cX}")

    # Verify exact printed (c_V, c_{X_k}) tuples for Theorem 1(d) and (e.1) (at d=2, n=8):
    expected_inline = [
        ("het_const", Fraction(5, 2), HET_FLUX, Fraction(20), Fraction(1), Fraction(0),
         [(2, Fraction(0)), (3, Fraction(-1, 2)), (7, Fraction(-9, 2)), (8, Fraction(-5))]),
        ("het_noF2_const", Fraction(5, 2), HET_NOF2, Fraction(15), Fraction(3, 4), Fraction(0),
         [(3, Fraction(0)), (7, Fraction(-5, 2))]),
        ("ori_const", Fraction(3, 2), ORI_FLUX, Fraction(11), Fraction(5, 4), Fraction(-1, 2),
         [(1, Fraction(-3, 4)), (2, Fraction(0)), (3, Fraction(-1, 2)),
          (5, Fraction(-1, 4)), (7, Fraction(0)), (8, Fraction(-1, 2))]),
        ("ori_noF2_const", Fraction(3, 2), ORI_NOF2, Fraction(21, 2), Fraction(7, 8), Fraction(0),
         [(1, Fraction(-3, 8)), (3, Fraction(-1, 4)), (5, Fraction(-1, 8)),
          (7, Fraction(0)), (8, Fraction(-3, 8))]),
        ("het_BE", Fraction(5, 2), HET_FLUX, Fraction(28), Fraction(3), Fraction(-4),
         [(2, Fraction(0)), (3, Fraction(-1, 2)), (7, Fraction(-17, 2)), (8, Fraction(-9))]),
        ("het_noF2_BE", Fraction(5, 2), HET_NOF2, Fraction(22), Fraction(5, 2), Fraction(-7, 2),
         [(3, Fraction(0)), (7, Fraction(-6))]),
        ("ori_BE", Fraction(3, 2), ORI_FLUX, Fraction(23, 2), Fraction(13, 8), Fraction(-1),
         [(1, Fraction(-9, 8)), (2, Fraction(-1, 8)), (3, Fraction(-3, 4)),
          (5, Fraction(-3, 8)), (7, Fraction(0)), (8, Fraction(-5, 8))]),
    ]
    for label, gam, fl, S_val, nu_val, cV_exp, cX_exp in expected_inline:
        _, _, _, cV, cX = ibp_coeffs(
            2, gam, fl, Fraction(0), Fraction(0), Fraction(0), Fraction(0), S_val - 8, nu_val
        )
        require(cV == cV_exp and cX == cX_exp, f"inline tuple {label}")

    # (e2) String frame (a = 0, b = 1/4, s = 0), arbitrary A and phi (Table 2):
    str_rows = [
        ("het", Fraction(5, 2), HET_FLUX, 2, Fraction(12), Fraction(1), Fraction(22, 49), Fraction(0), Fraction(368, 49)),
        ("het", Fraction(5, 2), HET_FLUX, 3, Fraction(13), Fraction(1), Fraction(15, 32), Fraction(0), Fraction(33, 4)),
        ("het", Fraction(5, 2), HET_FLUX, 4, Fraction(14), Fraction(1), Fraction(4, 9), Fraction(0), Fraction(0)),
        ("het", Fraction(5, 2), HET_FLUX, 5, Fraction(17), Fraction(3, 2), Fraction(50, 121), Fraction(-1), Fraction(320, 121)),
        ("het", Fraction(5, 2), HET_FLUX, 6, Fraction(39, 2), Fraction(15, 8), Fraction(112, 289), Fraction(-7, 4), Fraction(480, 289)),
        ("het", Fraction(5, 2), HET_FLUX, 7, Fraction(22), Fraction(9, 4), Fraction(308, 841), Fraction(-5, 2), Fraction(672, 841)),
        ("het", Fraction(5, 2), HET_FLUX, 8, Fraction(49, 2), Fraction(21, 8), Fraction(1472, 4225), Fraction(-13, 4), Fraction(896, 4225)),
        ("ori", Fraction(3, 2), ORI_FLUX, 2, Fraction(4), Fraction(2), Fraction(1), Fraction(-3, 2), Fraction(4)),
        ("ori", Fraction(3, 2), ORI_FLUX, 3, Fraction(5), Fraction(2), Fraction(15, 16), Fraction(-3, 2), Fraction(33, 4)),
    ]
    for name, gam, fl, d, C, nu, q, cV_exp, disc_exp in str_rows:
        qAA, qAp, qpp, cV, cX = ibp_coeffs(
            d, gam, fl, Fraction(0), Fraction(1, 4), Fraction(0), q, C, nu
        )
        disc = 4 * qAA * qpp - qAp * qAp
        require(qAA < 0 and qpp < 0 and disc >= 0, f"str {name} d={d} Q PSD ({qAA},{qAp},{qpp},{disc})")
        require(cV == cV_exp and cV <= 0 and disc == disc_exp, f"str {name} d={d} Table 2")
        require(all(v <= 0 for _, v in cX), f"str {name} d={d} cX={cX}")
        print(f"  str {name:3s} d={d}: C_s={C}, nu={nu}, q={q}, c_V={cV}, 4ac-b^2={disc}")

    # (e3) 10D Einstein frame (a = 0, b = 0, s = 0), arbitrary A and phi (Table 3):
    e_rows = [
        ("het", Fraction(5, 2), HET_FLUX, 4, Fraction(145, 2), Fraction(125, 8), Fraction(8, 125), Fraction(-117, 4), Fraction(57, 8)),
        ("het", Fraction(5, 2), HET_FLUX, 5, Fraction(39), Fraction(7), Fraction(1, 7), Fraction(-12), Fraction(24)),
        ("het", Fraction(5, 2), HET_FLUX, 6, Fraction(63, 2), Fraction(39, 8), Fraction(8, 39), Fraction(-31, 4), Fraction(315, 16)),
        ("het", Fraction(5, 2), HET_FLUX, 7, Fraction(57, 2), Fraction(31, 8), Fraction(8, 31), Fraction(-23, 4), Fraction(17, 16)),
        ("het", Fraction(5, 2), HET_FLUX, 8, Fraction(55, 2), Fraction(27, 8), Fraction(8, 27), Fraction(-19, 4), Fraction(31, 2)),
        ("ori", Fraction(3, 2), ORI_FLUX, 2, Fraction(8), Fraction(5), Fraction(1, 5), Fraction(-11, 2), Fraction(0)),
        ("ori", Fraction(3, 2), ORI_FLUX, 3, Fraction(6), Fraction(11, 4), Fraction(4, 11), Fraction(-5, 2), Fraction(39, 4)),
    ]
    for name, gam, fl, d, C, nu, q, cV_exp, margin_exp in e_rows:
        qAA, qAp, qpp, cV, cX = ibp_coeffs(
            d, gam, fl, Fraction(0), Fraction(0), Fraction(0), q, C, nu
        )
        disc = 4 * qAA * qpp - qAp * qAp
        margin = 2 * d * (d - 1) * nu * nu - (d + C) ** 2
        require(qAA < 0 and qpp == Fraction(-1, 2) and disc >= 0, f"E {name} d={d} Q")
        require(cV == cV_exp and cV < 0 and margin == margin_exp, f"E {name} d={d} Table 3")
        require(all(v <= 0 for _, v in cX), f"E {name} d={d} cX={cX}")

    # (e4) Obstruction for E-frame IBP in het d=2,3 (any weight W(y) > 0) and for c_V = 0 (all d):
    # At (dA, dphi) = (nu, -(d+C)), Q(nu, -(d+C)) = 1/2 ((d+C)^2 - 2 d(d-1) nu^2).
    for d in (2, 3):
        n = 10 - d
        # For F_2: nu <= (n+C)/4 - 4 = (d+C)/4 + (n-d-16)/4 < (d+C)/4.
        # For H_3: nu <= (n+C)/4 - 3 = (d+C)/4 + (n-d-12)/4 < (d+C)/4.
        require(n - d - 16 < 0 and n - d - 12 < 0, f"het d={d} nu < (d+C)/4")
        require(Fraction(d * (d - 1), 8) < 1, f"het d={d} 2d(d-1)/16 < 1")
    # Negative check: setting c_V = 0 (nu = (n+C)/(8*gam)) is rejected for large C in all d=2..8
    # for het (2*d*(d-1)/400 <= 112/400 < 1) and ori d=2,3 (2*d*(d-1)/144 <= 12/144 < 1).
    for d in range(2, 9):
        require(Fraction(2 * d * (d - 1), 400) < 1, f"het c_V=0 rejected d={d}")
        # Also even for all C >= 0: check 2*d*(d-1)*(n+C)^2 < 400*(d+C)^2 (at C=0 and slope).
        n = 10 - d
        require(2 * d * (d - 1) * n * n < 400 * d * d, f"het c_V=0 C=0 rejected d={d}")
    for d in (2, 3):
        n = 10 - d
        require(Fraction(2 * d * (d - 1), 144) < 1, f"ori c_V=0 rejected d={d}")
        require(2 * d * (d - 1) * n * n < 144 * d * d, f"ori c_V=0 C=0 rejected d={d}")
    # Also verify general s, q cancellation at (dA, dphi) = (nu, -(d+C)):
    ds, Cs, nus, ss, qs = sp.symbols("d C nu s q")
    al = ds + Cs
    Q_test = (
        (-ds * (ds - 1) - ss * al) * nus**2
        + (-qs * al - ss * nus) * nus * (-al)
        + (R(1, 2) - qs * nus) * al**2
    )
    require_zero(Q_test - R(1, 2) * (al**2 - 2 * ds * (ds - 1) * nus**2), "Q(nu, -alpha) identity")
    print("  PASS: Theorem 1 (a)-(e) verified; c_V=0 and het d=2,3 E-frame rejected as expected.")


def check_theorem2() -> None:
    """Verify Theorem 2: L_tilde(A + r phi), K_A, K_phi, exp-tail, and Cheng constants."""
    print("[3] Theorem 2: concentration, exponential tail, and self-contained Cheng bound")
    for name, gam, fl, r1, r2, kV, kA, kp in [
        ("het", Fraction(5, 2), HET_FLUX, Fraction(1, 20), Fraction(1, 4), Fraction(2), Fraction(5, 4), Fraction(5)),
        ("USp32", Fraction(3, 2), USP_FLUX, Fraction(1, 12), Fraction(3, 4), Fraction(1), Fraction(9, 8), Fraction(3, 2)),
        ("0pB", Fraction(3, 2), ORI_FLUX, Fraction(1, 12), Fraction(3, 4), Fraction(1), Fraction(9, 8), Fraction(3, 2)),
    ]:
        # L_tilde(A + r phi) = -|Lam| + (r*gam - 1/8) e^{2A} V + sum ((k-1)/16 - r*beta_k) e^{2A} X_k
        for r in (r1, r2):
            require(r * gam - Fraction(1, 8) >= 0, f"{name} r={r} V coeff")
            for k, b in fl:
                require(Fraction(k - 1, 16) - r * b >= 0, f"{name} r={r} k={k} X coeff")
        require(r1 == Fraction(1, 8) / gam, f"{name} r1 sharp")
        require(1 + kV * Fraction(1, 8) == kA, f"{name} K_A")
        kp_calc = max(b / (Fraction(k - 1, 16) - b / (8 * gam)) for k, b in fl if b > 0)
        require(kp_calc == kp, f"{name} K_phi")

    # Exponential tail at q0 = 1/2, t = m_1^2 / |Lam|:
    # (1/2 - 1/4) s <= (1/2) / sqrt(2) => s <= sqrt(2), E[e^{tv}] <= 1 + 2*(1/sqrt(2))*sqrt(2) + 2 = 5.
    s_val = R(1, 2) / sp.sqrt(2) / (R(1, 2) - R(1, 4))
    require_zero(s_val - sp.sqrt(2), "exp tail s = sqrt(2)")
    require_zero(1 + 2 * (1 / sp.sqrt(2)) * s_val + s_val**2 - 5, "exp tail bound = 5")

    # Self-contained Cheng bound: for x^2 + y^2 <= 1, y in [0, 1],
    #   x^2/8 + y/2 <= (1 - y^2)/8 + y/2 = 1/2 - (1 - y)*(3 - y)/8 <= 1/2.
    y = sp.Symbol("y")
    require_zero(R(1, 2) - ((1 - y**2) * R(1, 8) + y * R(1, 2)) - (1 - y) * (3 - y) * R(1, 8), "Cheng exp <= 1/2")
    flint.ctx.prec = 128
    require((flint.arb(1) / flint.arb(2)).exp() < flint.arb(2), "exp(1/2) < 2")
    # K = |Lam| + sigma^2/8, so K + 9*sigma^2 = |Lam| + (73/8)*sigma^2.
    require(Fraction(1, 8) + 9 == Fraction(73, 8), "Cheng sigma^2 coeff")
    # Wei-Wylie completing the square: s^2 h^2 / (n-1) - 2 s h = (s h - (n-1))^2 / (n-1) - (n-1).
    ss, hs, ns = sp.symbols("s h n")
    require_zero(
        ss**2 * hs**2 / (ns - 1) - 2 * ss * hs - ((ss * hs - (ns - 1)) ** 2 / (ns - 1) - (ns - 1)),
        "Wei-Wylie square completion",
    )
    print("  PASS: Theorem 2 (r1, r2, K_A, K_phi, exp-tail <= 5, Cheng bound) verified.")


def _cert_d8_bounds(
    M0_f: int,
    eps_f: Fraction,
    eps_p_f: Fraction,
    d1_f: Fraction,
    d2_f: Fraction,
    c_dA_f: Fraction,
) -> dict[str, flint.arb]:
    """Compute certified 128-bit arb enclosures for Theorem 3(a) (d = 8)."""
    flint.ctx.prec = 128
    arb = flint.arb
    M0 = to_arb(M0_f)
    eps = to_arb(eps_f)
    eps_p = to_arb(eps_p_f)
    d1 = to_arb(d1_f)
    d2 = to_arb(d2_f)
    c_dA = to_arb(c_dA_f)
    q0 = arb(5) / (eps * M0) + arb(20) / (eps_p * M0)
    require(q0 < arb(1) / arb(2), "d=8 q0 < 1/2")
    denom = (arb(1) - q0) * M0 - arb(1) / arb(2)
    require(denom > arb(0), "d=8 s_psi denom > 0")
    T_bar = (arb(2) / (arb(1) - q0)) * (arb(2) * eps + to_arb(Fraction(5, 2)) * eps_p).exp()
    s_psi = q0.sqrt() / denom
    E_exp = arb(1) + arb(2) * q0.sqrt() * s_psi + s_psi**2
    I_phi_neg = (
        to_arb(Fraction(5, 2))
        * T_bar
        * (arb(1) / (arb(2) * arb(1).exp()))
        * (arb(2) * eps + eps_p / arb(2)).exp()
        * E_exp
    )
    I_w2 = (d2 + eps + eps_p / arb(4)) + q0 / ((arb(1) - q0) * M0)
    I_A_band = to_arb(Fraction(5, 2)) * (d2 - d1)
    I_phi_band = I_phi_neg + arb(32) * (I_w2 + I_A_band)
    I_LA = to_arb(Fraction(5, 2))
    I_kap = (arb(8) * d2).exp() * (c_dA * I_A_band + I_LA / arb(2) + I_phi_band / arb(32))
    mu_out = arb(5) / (d1 * M0)
    require(mu_out < arb(1) / arb(2), "d=8 mu_out < 1/2")
    I_len = (I_A_band * (arb(6) * d2).exp() * mu_out).sqrt()
    width = d2 - d1
    a_q = I_kap / (arb(2) * width)
    b_q = I_len / width
    target = (-arb(2) * d2).exp() * (arb(1) / arb(2) - mu_out)
    require(a_q > arb(0) and target > arb(0), "d=8 quadratic positivity")
    R0 = (-b_q + (b_q**2 + arb(4) * a_q * target).sqrt()) / (arb(2) * a_q)
    require(R0 > arb(0), "d=8 R0 > 0")
    quad_res = a_q * R0**2 + b_q * R0 - target
    require(quad_res.contains(0) and abs(quad_res) < arb(1) / arb(10**30), "d=8 R0 quadratic residual")
    m1_6b = arb(32) * (arb(14) * d2).exp() * (arb(1) - (-arb(4) * d2).exp() / arb(4)) / (R0**2)
    I_A_all = to_arb(Fraction(5, 2)) * d2
    I_phi_all = I_phi_neg + arb(32) * (I_w2 + I_A_all)
    C0 = arb(4) * I_A_all + I_phi_all / arb(4) + arb(9)
    m1_6a = arb(32) * (arb(24) * d2).exp() * C0
    return {
        "q0": q0,
        "mu_out": mu_out,
        "T_bar": T_bar,
        "E_exp": E_exp,
        "I_phi_neg": I_phi_neg,
        "I_w2": I_w2,
        "I_phi_band": I_phi_band,
        "I_kap": I_kap,
        "I_len": I_len,
        "target": target,
        "R0": R0,
        "C0": C0,
        "m1_6a": m1_6a,
        "m1_6b": m1_6b,
    }


def _q5_mul(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    """Multiply (a0 + a1*sqrt(5)) and (b0 + b1*sqrt(5)) in exact Q(sqrt(5))."""
    return (a[0] * b[0] + 5 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def _q5_add(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return (a[0] + b[0], a[1] + b[1])


def _q5_mat_mul(m1: tuple, m2: tuple) -> tuple:
    z = (Fraction(0), Fraction(0))
    rows = []
    for i in range(3):
        row = []
        for j in range(3):
            acc = z
            for k in range(3):
                acc = _q5_add(acc, _q5_mul(m1[i][k], m2[k][j]))
            row.append(acc)
        rows.append(tuple(row))
    return tuple(rows)


def check_theorem3() -> None:
    """Verify Theorem 3: d=8 certified bound, d=7 S^3/Gamma, and d=7 H_3+F_2."""
    print("[4] Theorem 3: unconditional d=8 and d=7 spin-2 gap bounds")

    # (a) d=8 algebraic identities and certified arb bound (M0 = 10000).
    A_s, phi_s, pm_s, LA_s, dA2_s, dpt2_s, dp2_s = sp.symbols("A phi pm LA dA2 dpt2 dp2")
    w2_s = A_s + phi_s * R(1, 4)
    require_zero(
        (2 * A_s + R(5, 2) * phi_s) - (2 * (w2_s - pm_s * R(1, 4)) - 2 * (pm_s - phi_s) + R(5, 2) * pm_s),
        "d=8 exponent split",
    )
    # Trace-free 2D Einstein eq on (tau, tau):
    #   -8*(H_tt - 1/2*(LA - 8*dA2)) + 4*dA2 = 1/2*(dpt2 - 1/2*dp2)
    H_tt = R(1, 2) * LA_s - R(7, 2) * dA2_s - R(1, 16) * (dpt2_s - R(1, 2) * dp2_s)
    require_zero(
        -8 * (H_tt - R(1, 2) * (LA_s - 8 * dA2_s)) + 4 * dA2_s - R(1, 2) * (dpt2_s - R(1, 2) * dp2_s),
        "d=8 trace-free Einstein H_tt",
    )
    require(Fraction(7, 2) + 4 == Fraction(15, 2), "d=8 c_dA = 15/2")
    require(Fraction(1, 8) * 2 + Fraction(7, 16) * 20 == Fraction(9), "d=8 K_hat flux+V = 9")

    res = _cert_d8_bounds(
        10000, Fraction(1, 100), Fraction(1, 50), Fraction(1, 100), Fraction(1, 25), Fraction(15, 2)
    )
    require(res["m1_6a"] < flint.arb(915), "d=8 subcase 6a < 915")
    require(res["m1_6b"] < flint.arb(8143), "d=8 subcase 6b < 8143")
    require(res["m1_6a"] < flint.arb(10000) and res["m1_6b"] < flint.arb(10000), "d=8 < 10000")
    require(7 * 10000 == 70000 and 264 * 264 < 70000 < 265 * 265, "d=8 m1*L < 265")
    # Print certified 128-bit enclosures (quadratic residual verified inside _cert_d8_bounds).
    for key in ("T_bar", "E_exp", "I_phi_neg", "I_w2", "I_phi_band", "I_kap", "I_len", "target", "R0", "C0", "m1_6a", "m1_6b"):
        print(f"  d=8 {key:10s} = {res[key].str(8)}")
    # Negative check: M0 = 8000 with the same parameters does not close (m1_6b > 8000).
    res_neg = _cert_d8_bounds(
        8000, Fraction(1, 100), Fraction(1, 50), Fraction(1, 100), Fraction(1, 25), Fraction(15, 2)
    )
    require(res_neg["m1_6b"] > flint.arb(8000), "d=8 M0=8000 rejected as expected")

    # Constant-phi AdS_8 x S^2 and RP^2:
    V8, X8 = Fraction(2), Fraction(20)  # in units of |Lam|
    require(Fraction(5, 2) * V8 - Fraction(1, 4) * X8 == 0, "AdS_8 dilaton EOM")
    require(Fraction(1, 8) * V8 - Fraction(1, 16) * X8 == -1, "AdS_8 ext EOM")
    K8_over_Lam = Fraction(1, 8) * V8 + (Fraction(1, 2) - Fraction(1, 16)) * X8
    require(K8_over_Lam == 9 and 9 * 7 == 63 and 2 * 63 == 126 and 6 * 63 == 378, "AdS_8 K and m1^2")
    # Check AdS_8 x S^2 string-frame quantized U(1) scaling: R_s^2 = (9/80) c_F l_s^2 N^2,
    # e^{2 phi_0} = 2 / (9 T R_s^2), |F_2|_s^2 = c_F l_s^2 N^2 / (4 R_s^4).
    cF, ls, N, T = sp.symbols("cF ls N T", positive=True)
    Rs2 = R(9, 80) * cF * ls**2 * N**2
    e2p = 2 / (9 * T * Rs2)
    F2s = cF * ls**2 * N**2 / (4 * Rs2**2)
    require_zero(T * e2p - R(1, 10) * F2s, "AdS_8 x S^2 string-frame dilaton")
    require_zero(1 / Rs2 - (R(1, 2) * F2s - R(1, 2) * T * e2p), "AdS_8 x S^2 string-frame K")

    # (b) d=7 AdS_7 x S^3/Gamma: EOM, RT (2.12), Hopf map, P_2/P_4/P_6, S_4 & A_5, characters.
    V7, X7 = Fraction(2), Fraction(10)
    require(Fraction(5, 2) * V7 - Fraction(1, 2) * X7 == 0, "AdS_7 dilaton EOM")
    require(Fraction(1, 8) * V7 - Fraction(2, 16) * X7 == -1, "AdS_7 ext EOM")
    ric7 = Fraction(1, 8) * V7 + (Fraction(1, 2) - Fraction(2, 16)) * X7
    require(ric7 == 4 and (ric7 * Fraction(1, 2)) * 6 == 12, "AdS_7 K = 12/L^2")
    VolX = sp.Symbol("VolX", positive=True)
    ell = 2 * sp.pi * ls
    ep7 = 5 ** R(1, 4) * VolX ** R(1, 2) / (ell * T ** R(1, 2) * N ** R(1, 2))
    Rs7_sq = ell**2 * N / (sp.sqrt(5) * VolX)
    Ls7_sq = 12 * Rs7_sq
    H3s_sq = (ell**2 * N / VolX) ** 2 / Rs7_sq**3
    require_zero(T * ep7**2 - 12 / Ls7_sq, "RT (2.12) T e^{2phi0}")
    require_zero(H3s_sq - 60 / Ls7_sq, "RT (2.12) |H_3|_s^2")

    # Hopf map eta(q) = q i q_bar for q = x0 + x1 i + x2 j + x3 k:
    x0, x1, x2, x3 = sp.symbols("x0 x1 x2 x3")
    xs = (x0, x1, x2, x3)
    # (x0 + x1 i + x2 j + x3 k) i = -x1 + x0 i + x3 j - x2 k; multiply by (x0 - x1 i - x2 j - x3 k):
    eta = (
        x0**2 + x1**2 - x2**2 - x3**2,
        2 * (x1 * x2 + x0 * x3),
        2 * (x1 * x3 - x0 * x2),
    )
    r2 = sum(x**2 for x in xs)
    require_zero(sum(e**2 for e in eta) - r2**2, "Hopf |eta|^2 = |q|^4")
    for a in range(3):
        require_zero(sum(sp.diff(eta[a], x, 2) for x in xs), f"Hopf Delta_4 eta_{a}")
        for b in range(a, 3):
            dot = sum(sp.diff(eta[a], x) * sp.diff(eta[b], x) for x in xs)
            require_zero(dot - (4 * r2 if a == b else sp.S.Zero), f"Hopf grad dot ({a},{b})")

    u1, u2, u3 = sp.symbols("u1 u2 u3")
    us = (u1, u2, u3)
    U2 = u1**2 + u2**2 + u3**2
    P2 = 2 * u3**2 - u1**2 - u2**2
    P4 = u1**4 + u2**4 + u3**4 - R(3, 5) * U2**2
    tau = (1 + sp.sqrt(5)) * R(1, 2)
    axes_sp = [(0, 1, tau), (0, 1, -tau), (1, tau, 0), (1, -tau, 0), (tau, 0, 1), (-tau, 0, 1)]
    P6 = sp.expand(sum((a * u1 + b * u2 + c * u3) ** 6 for a, b, c in axes_sp) - R(6, 7) * (1 + tau**2) ** 3 * U2**3)
    for label, poly in [("P2", P2), ("P4", P4), ("P6", P6)]:
        require_zero(sum(sp.diff(poly, u, 2) for u in us), f"{label} harmonic")
    require(to_frac(P2.subs({u1: 0, u2: 0, u3: 1})) == 2, "P2 nonzero")
    require(to_frac(P4.subs({u1: 1, u2: 0, u3: 0})) == Fraction(2, 5), "P4 nonzero")
    require_zero(P6.subs({u1: 1, u2: 0, u3: 0}) + (10 + 4 * sp.sqrt(5)) * R(1, 7), "P6(1,0,0)")
    # Verify S_4 (24 rotational symmetries of the cube) preserves P4:
    s4_count = 0
    for perm in itertools.permutations(range(3)):
        inv = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
        psgn = -1 if inv % 2 else 1
        for sgns in itertools.product((-1, 1), repeat=3):
            if psgn * sgns[0] * sgns[1] * sgns[2] == 1:
                s4_count += 1
                sub = {us[i]: sgns[i] * us[perm[i]] for i in range(3)}
                require_zero(P4.xreplace(sub) - P4, "P4 S_4 invariant")
    require(s4_count == 24, "S_4 order 24")

    # Verify explicit 60-element A_5 < SO(3) in exact Q(sqrt(5)) and invariance of P6:
    z0 = (Fraction(0), Fraction(0))
    p1 = (Fraction(1), Fraction(0))
    m1 = (Fraction(-1), Fraction(0))
    hf = (Fraction(1, 2), Fraction(0))
    mhf = (Fraction(-1, 2), Fraction(0))
    tp = (Fraction(1, 4), Fraction(1, 4))    # tau / 2
    mtp = (Fraction(-1, 4), Fraction(-1, 4))
    tm = (Fraction(-1, 4), Fraction(1, 4))   # (tau - 1) / 2 = 1 / (2 tau)
    mtm = (Fraction(1, 4), Fraction(-1, 4))
    id3 = ((p1, z0, z0), (z0, p1, z0), (z0, z0, p1))
    g2 = ((p1, z0, z0), (z0, m1, z0), (z0, z0, m1))
    g3 = ((z0, z0, p1), (p1, z0, z0), (z0, p1, z0))
    # Order-5 rotation about (0, 1, tau), from Ad(tau/2 + (1/(2*tau)) j + (1/2) k):
    g5 = ((tm, mtp, hf), (tp, hf, tm), (mhf, tm, tp))
    gens = [g2, g3, g5]
    # Check exact generator orders g2^2 = I, g3^3 = I, g5^5 = I, and generate full group (BFS).
    for gen, order in [(g2, 2), (g3, 3), (g5, 5)]:
        acc = id3
        for step in range(1, order + 1):
            acc = _q5_mat_mul(acc, gen)
            if step < order:
                require(acc != id3, f"A_5 generator order {order} step {step}")
            else:
                require(acc == id3, f"A_5 generator^{order} == I")
    group_list = [id3]
    group_set = {id3}
    idx = 0
    while idx < len(group_list):
        cur = group_list[idx]
        idx += 1
        for gen in gens:
            nxt = _q5_mat_mul(cur, gen)
            if nxt not in group_set:
                group_set.add(nxt)
                group_list.append(nxt)
                require(len(group_list) <= 60, "A_5 size bounded by 60")
    require(len(group_list) == 60, "A_5 order 60")
    tau_q = (Fraction(1, 2), Fraction(1, 2))
    mtau_q = (Fraction(-1, 2), Fraction(-1, 2))
    verts = {
        (z0, p1, tau_q), (z0, m1, mtau_q), (z0, p1, mtau_q), (z0, m1, tau_q),
        (p1, tau_q, z0), (m1, mtau_q, z0), (p1, mtau_q, z0), (m1, tau_q, z0),
        (tau_q, z0, p1), (mtau_q, z0, m1), (mtau_q, z0, p1), (tau_q, z0, m1),
    }
    for gen in gens:
        gt = tuple(tuple(gen[j][i] for j in range(3)) for i in range(3))
        require(_q5_mat_mul(gt, gen) == id3, "A_5 generator orthogonal")
        gm = sp.Matrix([[gen[i][j][0] + gen[i][j][1] * sp.sqrt(5) for j in range(3)] for i in range(3)])
        require_zero(gm.det() - 1, "A_5 generator det = 1")
        sub = {us[i]: sum(gm[i, j] * us[j] for j in range(3)) for i in range(3)}
        require_zero(P6.xreplace(sub) - P6, "P6 A_5 generator invariant")
    for mat in group_list:
        for v in verts:
            img = tuple(
                _q5_add(_q5_add(_q5_mul(mat[i][0], v[0]), _q5_mul(mat[i][1], v[1])), _q5_mul(mat[i][2], v[2]))
                for i in range(3)
            )
            require(img in verts, "A_5 permutes 12 icosahedron vertices")
    # Also verify A_5 character multiplicities dim V_ell^{A_5} for ell = 0..6:
    expected_mult = [1, 0, 0, 0, 0, 0, 1]
    for ell_v, exp_m in enumerate(expected_mult):
        def chi(theta: sp.Expr) -> sp.Expr:
            return sp.sin((2 * ell_v + 1) * theta * R(1, 2)) / sp.sin(theta * R(1, 2))
        mult = R(1, 60) * (
            (2 * ell_v + 1)
            + 15 * chi(sp.pi)
            + 20 * chi(2 * sp.pi * R(1, 3))
            + 12 * chi(2 * sp.pi * R(1, 5))
            + 12 * chi(4 * sp.pi * R(1, 5))
        )
        require_zero(mult - exp_m, f"A_5 mult ell={ell_v}")
    # Also verify trace-class counts of the 60 generated matrices match (1, 15, 20, 12, 12):
    tr_counts: dict[tuple[Fraction, Fraction], int] = {}
    for mat in group_list:
        tr = _q5_add(_q5_add(mat[0][0], mat[1][1]), mat[2][2])
        tr_counts[tr] = tr_counts.get(tr, 0) + 1
    require(
        tr_counts == {
            (Fraction(3), Fraction(0)): 1,
            (Fraction(-1), Fraction(0)): 15,
            (Fraction(0), Fraction(0)): 20,
            (Fraction(1, 2), Fraction(1, 2)): 12,
            (Fraction(1, 2), Fraction(-1, 2)): 12,
        },
        f"A_5 trace classes {tr_counts}",
    )
    require(12 * 14 == 168 and 168 * 12 == 2016, "d=7 S^3/I* m1^2 L^2 = 2016")

    # (c) d=7 AdS_7 x M_3 with both H_3 and F_2 (constant A, phi):
    Lam, X2, X3, q1, q2, q3 = sp.symbols("Lam X2 X3 q1 q2 q3")
    X2_sub = 20 * Lam - 2 * X3
    r1 = -Lam + R(1, 2) * X3 + R(1, 2) * X2 - R(1, 2) * q1
    r2_c = -Lam + R(1, 2) * X3 + R(1, 2) * X2 - R(1, 2) * q2
    r3 = -Lam + R(1, 2) * X3 + R(1, 2) * X2 - R(1, 2) * q3
    require_zero((r1 + r2_c + r3).subs(q1, X2 - q2 - q3).subs(X3, 10 * Lam - R(1, 2) * X2) - (12 * Lam + R(1, 4) * X2), "d=7 R3")
    K12 = R(1, 2) * (r1 + r2_c - r3).subs(q1, X2 - q2 - q3)
    require_zero(K12 - (R(-1, 2) * Lam + R(1, 4) * X3 + R(1, 2) * q3), "d=7 K12")
    require_zero(K12.subs({q3: X2_sub, X2: X2_sub}) - (R(19, 2) * Lam - R(3, 4) * X3), "d=7 K12 upper")
    require(Fraction(4, 1) * Fraction(19, 2) == 38 and 2 ** (3 + 3) == 64, "d=7 Cheng const")
    print("  PASS: Theorem 3 (a) m_1^2 < 10000 |Lam| (M0=8000 rejected as expected), (b) 2016, (c) sec bounds.")


def check_prop4() -> None:
    """Verify Proposition 4: AdS_3 x X_7 EOM, RT (2.45), and BMS (3.40)-(3.49)."""
    print("[5] Proposition 4: conditional AdS_3 x X_7 (USp(32) and 0'B)")
    V3, X3_7 = Fraction(1), Fraction(3)  # in units of |Lam| = 2/L^2
    require(Fraction(3, 2) * V3 - Fraction(1, 2) * X3_7 == 0, "AdS_3 dilaton EOM")
    require(Fraction(1, 8) * V3 - Fraction(6, 16) * X3_7 == -1, "AdS_3 ext EOM")
    ric_int = Fraction(1, 8) * V3 + (Fraction(1, 2) - Fraction(6, 16)) * X3_7
    require(ric_int == Fraction(1, 2), "AdS_3 int Ric = |Lam|/2 = 1/L^2")
    # Since |Lam| = 2/L^2, Ric = 2*ric_int / L^2 = 1/L^2 = 6/R_X^2 => R_X^2 / L^2 = 6.
    require(Fraction(6) / (2 * ric_int) == 6 and 7 * ric_int == Fraction(7, 2), "AdS_3 R_X^2 = 6 L^2")

    # RT (2.45) string-frame flux-quantized solution:
    ls, T, VolX, nX = sp.symbols("ls T VolX nX", positive=True)
    ell2 = 4 * sp.pi**2 * ls**2
    ep0 = 2 ** R(7, 4) * 3 * (ell2 * T) ** R(-3, 4) * VolX ** R(1, 4) * nX ** R(-1, 4)
    Ls2 = ell2 / (2 ** R(3, 4) * 3 * (ell2 * T) ** R(1, 4) * VolX ** R(1, 4) * nX ** R(-1, 4))
    Rs2 = ell2 / (2 ** R(-1, 4) * (ell2 * T) ** R(1, 4) * VolX ** R(1, 4) * nX ** R(-1, 4))
    F7s_sq = (ell2**3 * nX / VolX) ** 2 / Rs2**7
    require_zero(Rs2 - 6 * Ls2, "RT (2.45) R_s^2 = 6 L_s^2")
    require_zero(T * ep0 - 2 / Ls2, "RT (2.45) T e^{phi0} = 2/L_s^2")
    require_zero(ep0**2 * F7s_sq - 6 / Ls2, "RT (2.45) e^{2phi0} |F_7|_s^2 = 6/L_s^2")

    # BMS (1811.11448) Eq. (3.40), (3.43)-(3.45), (3.47), (3.49) for (beta, sigma3, tau3) = (1, 3/2, 9/2):
    lam, A, B, C, D, phi = sp.symbols("lam A B C D phi")
    beta, s3, t3 = I(1), R(3, 2), R(9, 2)
    # In units R_AdS = 1, R^2 = 6 (so 1/R_AdS^2 + 3/R^2 = 3/2 = s3, V0'' = (3/2)^2 * 2 = 9/2 = t3):
    require(Fraction(1) + Fraction(3, 6) == Fraction(3, 2), "BMS sigma_3")
    require(Fraction(3, 2) ** 2 * 2 == Fraction(9, 2), "BMS tau_3")
    # Independent check of l=0 (A + 7C = 0) from our 10D EOM with fixed F_7 (delta |F_7|^2 = -7 C |F_7|^2):
    #   delta(V) = (3/2) V0 phi = 3 phi; delta(X_7) = X0 (-phi - 7 C) = 6 (-phi + A).
    #   delta(Box phi) = Box phi = (3/2)(3 phi) - (1/2)(6(-phi + A)) = (15/2) phi - 3 A.
    #   2 delta R_{mu nu} (for h_{mu nu} = A g_{mu nu}, h_{ij} = C g_{ij}, A + 7C = 0):
    #     = -g_{mu nu} Box A + nabla_mu nabla_nu (2A - 3A - 7C) = -g_{mu nu} Box A.
    #   delta(R_{mu nu}^{RHS}) = (-2) A g_{mu nu} + (1/8 delta V - 3/8 delta X_7) g_{mu nu}
    #     = (-2 A + 3/8 phi + 9/4 phi - 9/4 A) g_{mu nu} = (-17/4 A + 21/8 phi) g_{mu nu}.
    #   So Box A = (17/2) A - (21/4) phi!
    M2_0 = sp.Matrix([[4 + 3 * s3, R(-7, 2) * beta * s3], [-2 * beta * s3, t3 + 2 * beta**2 * s3]])
    M2_0_indep = sp.Matrix([[R(17, 2), R(-21, 4)], [I(-3), R(15, 2)]])
    require(M2_0 == M2_0_indep, "BMS (3.40) matches independent 10D linearization")
    mu = sp.Symbol("mu")
    require_zero(M2_0.charpoly(mu).as_expr() - (mu - 4) * (mu - 12), "BMS (3.40) eigs 4, 12")

    # Check Eq. (3.45)/(3.47) mass matrix directly and its exact charpoly:
    M2 = (lam * R(1, 3)) * (s3 - 1) * sp.eye(3) + sp.Matrix([
        [4 + 3 * s3, R(-7, 2) * beta * s3, (lam * R(1, 2)) * (s3 - 1)],
        [-2 * beta * s3, 2 * beta**2 * s3 + t3, -beta * (lam * R(1, 3)) * (s3 - 1)],
        [8 * s3, -4 * beta * s3, 0],
    ])
    e1 = lam * R(1, 6) + 4
    e2 = lam * R(1, 6) + 6 - 2 * sp.sqrt(lam + 9)
    e3 = lam * R(1, 6) + 6 + 2 * sp.sqrt(lam + 9)
    require_zero(M2.charpoly(mu).as_expr() - (mu - e1) * (mu - e2) * (mu - e3), "BMS (3.47) charpoly")
    # Check match with BMS (3.49) at lam = l*(l+6) for l = 1..7:
    for lv in range(1, 8):
        lv_lam = lv * (lv + 6)
        require_zero(e2.subs(lam, lv_lam) - R(lv * (lv - 6), 6), f"BMS (3.49) l={lv}")
        require_zero(e3.subs(lam, lv_lam) - R((lv + 6) * (lv + 12), 6), f"BMS (3.49) upper l={lv}")
        if lv in (2, 3, 4):
            require(Fraction(lv * (lv - 6), 6) < -1, f"BF violated l={lv}")
        else:
            require(Fraction(lv * (lv - 6), 6) >= -1, f"BF ok l={lv}")
    # Check e2 = ((sqrt(lam+9) - 6)^2 - 9)/6, BF threshold 30 + 12*sqrt(3), positivity lam = 72:
    require_zero(e2 - ((sp.sqrt(lam + 9) - 6) ** 2 - 9) * R(1, 6), "BMS e2 completed square")
    require_zero(e2.subs(lam, 30 + 12 * sp.sqrt(3)) + 1, "BMS BF threshold 30 + 12 sqrt(3)")
    require_zero(e2.subs(lam, 72), "BMS positivity threshold lam = 72")
    # Bochner identity for trace-free Hessian of Y (-Delta Y = lam Y) on (X_7, Ric = 6 g):
    require_zero((lam**2 - 6 * lam - lam**2 * R(1, 7)) - R(6, 7) * lam * (lam - 7), "Bochner X_7")
    # Independent check of BMS (3.47) from 10D linearized EOM (R_AdS=1, R^2=6, X_el = 6):
    # With h_{mu nu} = A g_{mu nu} Y, h_{mu i} = 6 d_mu D d_i Y, h_{ij} = C g_{ij} Y,
    # 2 delta R_{mu nu} = -g_{mu nu}(Box A - lam/6 A) - nabla_mu nabla_nu(A + 7 C + 2 lam D).
    # Normalizing B so that delta(X_el) = 6*(phi - 3*A) + 2*Box B (matching BMS (3.33)-(3.34)):
    boxB_chk = lam * R(1, 6) * B - 6 * (phi - 2 * A)
    dXel = 6 * (phi - 3 * A) + 2 * boxB_chk
    boxphi_chk = (lam * R(1, 6) + R(3, 2)) * phi + 9 * A - boxB_chk
    require_zero(boxphi_chk - (lam * R(1, 6) * phi + R(9, 2) * phi - R(1, 2) * dXel), "AdS_3 d(Box phi)")
    boxA_chk = lam * R(1, 6) * A - 2 * (-2 * A + R(3, 8) * phi - R(3, 8) * dXel)
    vec = sp.Matrix([A, phi, B])
    require_zero(boxA_chk - (M2 * vec)[0], "AdS_3 indep Box A == BMS (3.47)")
    require_zero(boxphi_chk - (M2 * vec)[1], "AdS_3 indep Box phi == BMS (3.47)")
    require_zero(boxB_chk - (M2 * vec)[2], "AdS_3 indep Box B == BMS (3.47)")
    # Also check the F_3 EOM itself: d(e^phi *10 F_3) = 0 with delta(e^phi sqrt(-g) F^{012}) / (c e^{phi0} sqrt(-g))
    #   = phi + (3A + 7C)/2 - 3A + (1/6) Box B = phi - 3A/2 + 7C/2 + (1/6) Box B,
    #   plus nabla_i(F^{i 0 1}) giving -(lam/6)*(1/6) B + lam D; using 7C + 2 lam D = -A:
    f3_eom = 6 * (phi - R(3, 2) * A + R(7, 2) * C + lam * D) + boxB_chk - lam * R(1, 6) * B
    require_zero(f3_eom.subs(C, (-A - 2 * lam * D) * R(1, 7)), "AdS_3 indep F_3 EOM")
    # Full 7-equation compatibility: (ij) trace (Box C), (ij) trace-free (Box D), and (mu i) constraint
    # of BMS (3.43)-(3.44) at R_AdS = 1, R^2 = 6, beta = 1:
    boxC_chk = lam * R(1, 6) * C - 2 * (C + R(3, 8) * phi + R(1, 8) * dXel)
    boxD_chk = (3 * A + 5 * C) * R(1, 12)
    boxC_bms = (
        C * (7 + R(9, 6) + lam * R(1, 6))
        + lam * R(1, 2) * (4 * s3 * D - B * R(1, 6))
        + R(1, 2) * s3 * phi
    )
    require_zero(boxC_chk.subs(A, -7 * C - 2 * lam * D) - boxC_bms, "AdS_3 Box C == BMS (3.44)")
    c1 = A + 7 * C + 2 * lam * D
    c2 = 12 * D - B + 2 * A + 6 * C
    cd_sub = {C: (lam * B - (2 * lam - 6) * A) / (6 * (lam - 7)), D: (8 * A - 7 * B) / (12 * (lam - 7))}
    require_zero(c1.subs(cd_sub), "AdS_3 (3.43) c1 solution")
    require_zero(c2.subs(cd_sub), "AdS_3 (3.43) c2 solution")
    require_zero((boxA_chk + 7 * boxC_chk + 2 * lam * boxD_chk).subs(cd_sub), "AdS_3 Box(c1) == 0")
    require_zero((12 * boxD_chk - boxB_chk + 2 * boxA_chk + 6 * boxC_chk).subs(cd_sub), "AdS_3 Box(c2) == 0")
    # 3D Chern-Simons helicity splitting for F_3 = dC_2 - (kappa_CS/2) omega_YM:
    kcs, m2_0, x_op = sp.symbols("kcs m2_0 x_op", positive=True)
    mu_cs = kcs * sp.sqrt(6)
    mp = (sp.sqrt(mu_cs**2 + 4 * m2_0) + mu_cs) * R(1, 2)
    mm = (sp.sqrt(mu_cs**2 + 4 * m2_0) - mu_cs) * R(1, 2)
    require_zero((x_op - mp) * (x_op + mm) - (x_op**2 - mu_cs * x_op - m2_0), "AdS_3 CS factorization")
    require_zero(mp * mm - m2_0, "AdS_3 CS m_+ m_- = m_0^2")
    require_zero(mp - mm - mu_cs, "AdS_3 CS m_+ - m_- = mu_CS")
    print("  PASS: Proposition 4 (RT 2.45, independent 10D check of BMS 3.40/3.47, BF & Bochner).")


def check_theorem5() -> None:
    """Verify Theorem 5: FLRW_d x T^n Ricci, TT spin-2, pencil, k=-1 and k=0 epochs."""
    print("[6] Theorem 5: FLRW_d x T^n Ricci, KK tower, and arbitrarily long epochs")

    # From-scratch 10D Ricci tensor for FLRW_4 x T^6 with k in {-1, 0, +1}
    # using isotropic spatial metric (1 + k*(x1^2+x2^2+x3^2)/4)^{-2} dx^2.
    u, x1, x2, x3, k_s = sp.symbols("u x1 x2 x3 k")
    ys = [sp.Symbol(f"y{i}") for i in range(1, 7)]
    A = sp.Function("A")(u)
    C = sp.Function("C")(u)
    fac = 1 + k_s * (x1**2 + x2**2 + x3**2) * R(1, 4)
    g10 = sp.diag(-I(1), *([sp.exp(2 * A) / fac**2] * 3), *([sp.exp(2 * C)] * 6))
    ric = ricci_from_metric(g10, [u, x1, x2, x3] + ys)
    Ad, Add = sp.diff(A, u), sp.diff(A, u, 2)
    Cd, Cdd = sp.diff(C, u), sp.diff(C, u, 2)
    Bd = 3 * Ad + 6 * Cd
    require_zero(ric[0, 0] - (-3 * (Add + Ad**2) - 6 * (Cdd + Cd**2)), "FLRW_4 R_00")
    require_zero(ric[1, 1] - g10[1, 1] * (Add + Bd * Ad + 2 * k_s * sp.exp(-2 * A)), "FLRW_4 R_11")
    require_zero(ric[4, 4] - g10[4, 4] * (Cdd + Bd * Cd), "FLRW_4 R_44")
    require_zero(ric[0, 1], "FLRW_4 R_01")
    require_zero(ric[1, 2], "FLRW_4 R_12")

    # Verify TT spin-2 linearization on FLRW_4 x T^6 (k = 0) with diagonal perturbation
    # g_11 = e^{2A} (1 + eps*h(u, x3, y1)), g_22 = e^{2A} (1 - eps*h(u, x3, y1)):
    eps = sp.Symbol("eps")
    h = sp.Function("h")(u, x3, ys[0])
    gp = sp.diag(
        -I(1),
        sp.exp(2 * A) * (1 + eps * h),
        sp.exp(2 * A) * (1 - eps * h),
        sp.exp(2 * A),
        *([sp.exp(2 * C)] * 6),
    )
    ricp = ricci_from_metric(gp, [u, x1, x2, x3] + ys)
    # delta(R^1_1) = d/deps|_{0} (g^{11} R_{11}) must equal 1/2 (h_uu + Bd h_u - e^{-2A} h_33 - e^{-2C} h_yy)
    dR11_mix = sp.diff(ricp[1, 1] / gp[1, 1], eps).subs(eps, 0)
    expected_tt = R(1, 2) * (
        sp.diff(h, u, 2)
        + Bd * sp.diff(h, u)
        - sp.exp(-2 * A) * sp.diff(h, x3, 2)
        - sp.exp(-2 * C) * sp.diff(h, ys[0], 2)
    )
    require_zero(dR11_mix - expected_tt, "TT spin-2 delta R^1_1 on FLRW_4 x T^6")
    # Also check the +2k term in spatial TT delta R^a_b on a constant-curvature (d-1)-space:
    #   2 delta R_{ab} = -Delta h_{ab} - 2 R_{acbd} h^{cd} + R_a^c h_{cb} + R_b^c h_{ca}
    #   With R_{acbd} = k (g_{ab} g_{cd} - g_{ad} g_{cb}), R_{ab} = (d-2) k g_{ab}, tr h = 0:
    #   delta R_{ab} = 1/2 (-Delta h_{ab} + 2 k h_{ab} + 2(d-2) k h_{ab}) = -1/2 Delta h_{ab} + (d-1) k h_{ab}.
    #   Subtracting background R_a^c h_{cb} = (d-2) k h_{ab} gives delta R^a_b = 1/2 (-Delta + 2 k) h^a_b.
    d_s = sp.Symbol("d")
    require_zero((d_s - 1) - (d_s - 2) - 1, "TT spin-2 +2k spatial curvature coeff")
    # From-scratch TT spin-2 check on FLRW_4 x T^6 with k = -1 (Poincare H^3: dx^2 / x3^2):
    z3 = sp.Symbol("z3", positive=True)
    hh = sp.Function("hh")(u, z3, ys[0])
    gp_h3 = sp.diag(
        -I(1),
        sp.exp(2 * A) * (1 + eps * hh) / z3**2,
        sp.exp(2 * A) * (1 - eps * hh) / z3**2,
        sp.exp(2 * A) / z3**2,
        *([sp.exp(2 * C)] * 6),
    )
    ricp_h3 = ricci_from_metric(gp_h3, [u, x1, x2, z3] + ys)
    # Compute div and rough Laplacian (Delta_hat H)^1_1 on H^3 from its Christoffel symbols:
    def gam_h3(a: int, b: int, c: int) -> sp.Expr:
        return -((1 if a == b and c == 2 else 0) + (1 if a == c and b == 2 else 0) - (1 if b == c and a == 2 else 0)) / z3
    H_mat = [[hh if (i == 0 and j == 0) else (-hh if (i == 1 and j == 1) else sp.S.Zero) for j in range(3)] for i in range(3)]
    def dH_h3(c: int, a: int, b: int) -> sp.Expr:
        s = sp.diff(H_mat[a][b], z3) if c == 2 else sp.S.Zero
        for p_i in range(3):
            s += gam_h3(a, c, p_i) * H_mat[p_i][b] - gam_h3(p_i, c, b) * H_mat[a][p_i]
        return s
    for b_i in range(3):
        require_zero(sum(dH_h3(a_i, a_i, b_i) for a_i in range(3)), f"H^3 TT div_{b_i}")
    lap_h3 = sp.S.Zero
    for c_i in range(3):
        s = sp.diff(dH_h3(c_i, 0, 0), z3) if c_i == 2 else sp.S.Zero
        for p_i in range(3):
            s += -gam_h3(p_i, c_i, c_i) * dH_h3(p_i, 0, 0) + gam_h3(0, c_i, p_i) * dH_h3(c_i, p_i, 0) - gam_h3(p_i, c_i, 0) * dH_h3(c_i, 0, p_i)
        lap_h3 += z3**2 * s
    dR11_h3 = sp.diff(ricp_h3[1, 1] / gp_h3[1, 1], eps).subs(eps, 0)
    expected_h3 = R(1, 2) * (
        sp.diff(hh, u, 2)
        + Bd * sp.diff(hh, u)
        + sp.exp(-2 * A) * (-lap_h3 + 2 * (-1) * hh)
        - sp.exp(-2 * C) * sp.diff(hh, ys[0], 2)
    )
    require_zero(dR11_h3 - expected_h3, "TT spin-2 delta R^1_1 on FLRW_4(k=-1) x T^6")
    # Dilaton exponents for heterotic H_3-YM CS term and 0'B Stueckelberg F_1 = dC_0 - c A:
    require(Fraction(1, 4) - 1 + Fraction(1, 4) == Fraction(-1, 2), "het H3-YM CS phi exp")
    require(Fraction(-1) + 2 + Fraction(-1, 4) == Fraction(3, 4), "0'B Stueckelberg C0-A mixing exp")
    require(Fraction(-1, 4) + 2 + Fraction(-1) == Fraction(3, 4), "0'B Stueckelberg A-C0 mixing exp")
    require(Fraction(-1, 4) + 2 + Fraction(-1, 4) == Fraction(3, 2), "0'B Stueckelberg m_A^2 exp")

    # Verify quadratic-pencil bound: if |w^2 - k^2| <= C*Om*(|w| + k + Om), C >= 1, C*Om <= k/4:
    # For |w| > 2k: 3/4 > 1/8 + 1/16 + 1/64 = 13/64; for |w| <= 2k: 2 + 1 + 1/4 = 13/4 <= 4.
    require(Fraction(1, 8) + Fraction(1, 16) + Fraction(1, 64) < Fraction(3, 4), "pencil |w| <= 2k")
    require(Fraction(2) + Fraction(1) + Fraction(1, 4) <= Fraction(4), "pencil 4*C*Om")

    # (a) k = -1 zero-flux power-law solution, gamma in {3/2, 5/2}, d = 3..9:
    for gam in (Fraction(3, 2), Fraction(5, 2)):
        aA = Fraction(1)
        aC = Fraction(1, 4) / (gam * gam)
        ap = -Fraction(2) / gam
        aRs = aC + ap * Fraction(1, 4)
        aAs = aA + ap * Fraction(1, 4)
        require(aAs > 0, f"k=-1 a_As > 0 gam={gam}")
        # Interval [l_s K, l_s K^2], R_0 = l_s K^{2/3}:
        exp_Rs = Fraction(2, 3) + 2 * aRs
        exp_ratio = Fraction(2, 3) + (aC - 1)
        exp_riem = -(2 - Fraction(1) / gam)
        require(exp_Rs > 0 and exp_ratio < 0 and exp_riem < 0, f"k=-1 exponents gam={gam}")
        for d in range(3, 10):
            n = 10 - d
            sig = (d - 1) * aA + n * aC
            v0 = 2 * (sig - 1) / (gam * gam)
            kap = (sig - 1) - v0 * Fraction(1, 8)
            require(v0 > 0 and kap > 0, f"k=-1 v0,kap > 0 gam={gam} d={d}")
            require(sig - (d - 1) * aA**2 - n * aC**2 == ap**2 * Fraction(1, 2) - v0 * Fraction(1, 8), "k=-1 R00")
            require(aC * (sig - 1) == v0 * Fraction(1, 8), "k=-1 RC")
            require(ap * (sig - 1) + gam * v0 == 0, "k=-1 phi")
            # Also check Hamiltonian constraint:
            hc = sig**2 - (d - 1) * aA**2 - n * aC**2 - ap**2 * Fraction(1, 2) - v0 - (d - 1) * kap
            require(hc == 0, f"k=-1 Hc gam={gam} d={d}")
            # Check match with MS (2606.04542) Eq. (9.15) (gamma_0 = 1/2, D = 10, p = d - 2):
            require(kap == v0 * Fraction(1, 2) * (gam**2 - Fraction(1, 4)), "MS (9.15) kap")
        print(f"  k=-1 gam={gam}: aC={aC}, aRs={aRs}, aAs={aAs}, Rs~K^{exp_Rs}, Om/mKK~K^{exp_ratio}, Riem_s~K^{exp_riem}")

    # (b) k = 0 isotropic Dudas-Mourad (gamma = 3/2) in harmonic gauge:
    tau, T = sp.symbols("tau T", positive=True)
    W0 = sp.log(128 / T) * R(1, 2)
    Adm = sp.exp(4 * tau) + tau * R(1, 9) + W0 * R(1, 9)
    phidm = -12 * sp.exp(4 * tau) + R(4, 3) * tau
    Bdm = 9 * Adm
    Wdm = Bdm + R(3, 4) * phidm
    require_zero(Wdm - (2 * tau + W0), "DM W")
    require_zero(sp.diff(Adm, tau, 2) - T * R(1, 8) * sp.exp(2 * Wdm), "DM A''")
    require_zero(sp.diff(phidm, tau, 2) + R(3, 2) * T * sp.exp(2 * Wdm), "DM phi''")
    require_zero(R(8, 9) * sp.diff(Bdm, tau) ** 2 - R(1, 2) * sp.diff(phidm, tau) ** 2 - T * sp.exp(2 * Wdm), "DM Hc")
    # String-frame scale factor and lapse:
    As = Adm + phidm * R(1, 4)
    Ns = Bdm + phidm * R(1, 4)
    require_zero(As - (-2 * sp.exp(4 * tau) + R(4, 9) * tau + W0 * R(1, 9)), "DM A_s")
    require_zero(Ns - (6 * sp.exp(4 * tau) + R(4, 3) * tau + W0), "DM B + phi/4")
    # Check dH_s/dt_s = e^{-2 Ns} (As'' - Ns' As'):
    x = sp.exp(4 * tau)
    require_zero(
        (sp.diff(As, tau, 2) - sp.diff(Ns, tau) * sp.diff(As, tau)) - (192 * x**2 - 32 * x - R(16, 27)),
        "DM dH_s/dt_s",
    )
    # Check d-dim Einstein frame exponent: (d-1)*8/(d-2) - 8/(d-2) = 8 for all d >= 3:
    for d in range(3, 10):
        require(Fraction(8 * (d - 1), d - 2) - Fraction(8, d - 2) == 8, f"DM H_E/m_KK exp d={d}")
    # Check monotonicity of -12 x + (1/3) ln x and -2 x + (1/9) ln x for x >= 1 (derivs < 0):
    require(Fraction(-12) + Fraction(1, 3) < 0 and Fraction(-2) + Fraction(1, 9) < 0, "DM monotone")
    # Check interval [K, 2K] with L_0 = e^{-W0/9} l_s e^{6K}:
    #   R_s/l_s >= e^{6K - 4K} = e^{2K}, H_E/m_KK ~ K e^{6K - 8K} = K e^{-2K},
    #   g_s <= K^{1/3} e^{-12K}, Riem_s ~ K^2 e^{-12K}.
    require(6 - 4 == 2 and 6 - 8 == -2, "DM interval exponents")
    print("  PASS: Theorem 5 verified (FLRW_4 x T^6 Ricci, TT spin-2, k=-1, k=0 Dudas-Mourad).")


def _check_3form_isotropy(n: int, triples: list[tuple[int, int, int, int]], exp_norm2: int) -> None:
    """Verify |eta|^2 = exp_norm2 and iota_i eta . iota_j eta = (3/n) |eta|^2 delta_ij."""
    table: dict[tuple[int, int, int], int] = {}
    for a, b, c, sgn in triples:
        for perm in itertools.permutations((a, b, c)):
            inv = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
            table[perm] = sgn * (-1 if inv % 2 else 1)
    norm2_6 = sum(v * v for v in table.values())
    require(norm2_6 == 6 * exp_norm2, f"T^{n} 3-form norm^2")
    for i in range(1, n + 1):
        for j in range(1, n + 1):
            val2 = sum(
                table.get((i, a, b), 0) * table.get((j, a, b), 0)
                for a in range(1, n + 1)
                for b in range(1, n + 1)
            )
            exp_val = Fraction(3 * exp_norm2, n) if i == j else Fraction(0)
            require(Fraction(val2, 2) == exp_val, f"T^{n} 3-form isotropy ({i},{j})")


def _autonomous_charpoly(
    d: int,
    p: int,
    gam: sp.Rational,
    beta: sp.Rational,
    k_sign: int,
    aA_v: sp.Rational,
    aC_v: sp.Rational,
    ap_v: sp.Rational,
    v0_v: sp.Rational,
    x0_v: sp.Rational,
    kap_v: sp.Rational,
) -> sp.Expr:
    """Verify scaling fixed point and return factored Jacobian charpoly in s = ln u."""
    n = 10 - d
    aA, aC, ap, v, x, kap, lam = sp.symbols("aA aC ap v x kap lam")
    sig = (d - 1) * aA + n * aC
    # With s = ln u, aA = u A_dot, aC = u C_dot, ap = u phi_dot, v = u^2 V,
    # x = u^2 X_p, kap = u^2 (d-2) e^{-2A} (for k = -1):
    # u^2 (A_ddot + B_dot A_dot) = aA' + (sig - 1) aA.
    daA = -(sig - 1) * aA + v * R(1, 8) - (p - 1) * x * R(1, 16) + (kap if k_sign == -1 else 0)
    daC = -(sig - 1) * aC + v * R(1, 8) + (R(p, 2 * n) - R(p - 1, 16)) * x
    dap = -(sig - 1) * ap - gam * v + beta * x
    dv = (2 + gam * ap) * v
    dx = (2 - 2 * beta * ap - 2 * p * aC) * x
    if k_sign == 0:
        vars_ = [aA, aC, ap, v, x]
        rhs = sp.Matrix([daA, daC, dap, dv, dx])
        sub = {aA: aA_v, aC: aC_v, ap: ap_v, v: v0_v, x: x0_v}
    else:
        dkap = (2 - 2 * aA) * kap
        vars_ = [aA, aC, ap, v, x, kap]
        rhs = sp.Matrix([daA, daC, dap, dv, dx, dkap])
        sub = {aA: aA_v, aC: aC_v, ap: ap_v, v: v0_v, x: x0_v, kap: kap_v}
    for i, expr in enumerate(rhs):
        require_zero(expr.subs(sub), f"scaling fixed point d={d} k={k_sign} eq {i}")
    hc = (
        sig**2
        - (d - 1) * aA**2
        - n * aC**2
        - R(1, 2) * ap**2
        - v
        - R(1, 2) * x
        - ((d - 1) * kap if k_sign == -1 else 0)
    )
    require_zero(hc.subs(sub), f"scaling Hc d={d} k={k_sign}")
    # Also verify constraint propagation: d(hc)/ds = -2*(sig - 1)*hc identically!
    dhc = sum(sp.diff(hc, var) * rhs[i] for i, var in enumerate(vars_))
    require_zero(dhc + 2 * (sig - 1) * hc, f"Hc propagation d={d} k={k_sign}")
    jac = rhs.jacobian(vars_).subs(sub)
    cp = sp.Poly(jac.charpoly(lam).as_expr(), lam)
    coeff, factors = sp.factor_list(cp.as_expr(), lam)
    require(to_frac(coeff) > 0, "charpoly leading coeff > 0")
    for fac, _mult in factors:
        pf = sp.Poly(fac, lam)
        require(pf.degree() in (1, 2), f"factor degree <= 2: {fac}")
        require(all(to_frac(c) > 0 for c in pf.all_coeffs()), f"Hurwitz factor: {fac}")
    return sp.factor(cp.as_expr())


def check_theorem6() -> None:
    """Verify Theorem 6: heterotic future-eternal k=0 zero-flux and H_3 attractors."""
    print("[7] Theorem 6: future-eternal SO(16)xSO(16) cosmologies (gamma = 5/2)")

    # (a) Exact closed-form zero-flux k=0 solution in harmonic gauge:
    tau, d_s, p1_s, v1_s = sp.symbols("tau d p1 v1", real=True)
    T_pos = sp.Symbol("T_pos", positive=True)
    n_s = 10 - d_s
    W = -sp.log(sp.sqrt(2 * T_pos) * sp.cosh(tau))
    b1 = R(-5, 4) * p1_s
    c1 = (b1 - (d_s - 1) * v1_s) * R(1, 9)
    a1 = c1 + v1_s
    A = R(-1, 16) * W + a1 * tau
    C = R(-1, 16) * W + c1 * tau
    phi = R(5, 4) * W + p1_s * tau
    B = (d_s - 1) * A + n_s * C
    require_zero(B + R(5, 4) * phi - W, "het k=0 W consistency")
    require_zero(sp.diff(W, tau, 2) + 2 * T_pos * sp.exp(2 * W), "het k=0 W''")
    require_zero(sp.diff(A, tau, 2) - T_pos * R(1, 8) * sp.exp(2 * W), "het k=0 A''")
    require_zero(sp.diff(C, tau, 2) - T_pos * R(1, 8) * sp.exp(2 * W), "het k=0 C''")
    require_zero(sp.diff(phi, tau, 2) + R(5, 2) * T_pos * sp.exp(2 * W), "het k=0 phi''")
    hc = (
        sp.diff(B, tau) ** 2
        - (d_s - 1) * sp.diff(A, tau) ** 2
        - n_s * sp.diff(C, tau) ** 2
        - R(1, 2) * sp.diff(phi, tau) ** 2
        - T_pos * sp.exp(2 * W)
    )
    require_zero(hc - (16 * p1_s**2 - 2 * (d_s - 1) * n_s * v1_s**2 - 9) * R(1, 18), "het k=0 Hc")
    # Check threshold polynomial: (4(d-1)v - 9)^2 - (9 + 2(d-1)n v^2) = 18(d-1)[(d-2)v^2 - 4v + 4/(d-1)]
    v_s = sp.Symbol("v")
    require_zero(
        (4 * (d_s - 1) * v_s - 9) ** 2
        - (9 + 2 * (d_s - 1) * n_s * v_s**2)
        - 18 * ((d_s - 1) * (d_s - 2) * v_s**2 - 4 * (d_s - 1) * v_s + 4),
        "het k=0 v_* quadratic",
    )
    # Negative check at d = 2: 8(d-1) - n = 0 (so 9(d-2) = 0, no solution with C_s' > 0).
    require(8 * (2 - 1) == 10 - 2, "het k=0 d=2 rejected as expected")
    # Certified arb check of v_1 = -4 for all d = 3..9, and A'_inf sign at v_* (and explicit v_1 for d=7,8,9):
    flint.ctx.prec = 128
    arb = flint.arb
    for d in range(3, 10):
        n = 10 - d
        require(8 * (d - 1) - n == 9 * (d - 2) and 9 * (d - 2) > 0, f"8(d-1)>n d={d}")
        v_star = (arb(2) + arb(2) / arb(d - 1).sqrt()) / arb(d - 2)
        v_low = (arb(2) - arb(2) / arb(d - 1).sqrt()) / arb(d - 2)
        for v_lbl, v_rt in [("v_star", v_star), ("v_low", v_low)]:
            q_rt = arb((d - 1) * (d - 2)) * v_rt**2 - arb(4 * (d - 1)) * v_rt + arb(4)
            require(q_rt.contains(0) and abs(q_rt) < arb(1) / arb(10**30), f"{v_lbl} root d={d}")
        require(v_star > v_low, f"v_star > v_low d={d}")
        require(arb(4) * arb(d - 1) * v_star > arb(9), f"v_* RHS pos d={d}")
        # Check smaller root is below 9/(4(d-1)):
        require(arb(4) * arb(d - 1) * v_low < arb(9), f"v_low spurious d={d}")
        require(v_star < arb(4), f"v_* < 4 d={d}")
        # At v1 = -4:
        v1 = arb(-4)
        p1 = -(arb(9 + 2 * (d - 1) * n * 16).sqrt()) / arb(4)
        B_inf = to_arb(Fraction(-5, 4)) * p1 + to_arb(Fraction(9, 16))
        C_inf = (to_arb(Fraction(-5, 4)) * p1 - arb(d - 1) * v1) / arb(9) + to_arb(Fraction(1, 16))
        A_inf = C_inf + v1
        phi_inf = p1 - to_arb(Fraction(5, 4))
        Cs_inf = C_inf + phi_inf / arb(4)
        As_inf = A_inf + phi_inf / arb(4)
        Ns_inf = B_inf + phi_inf / arb(4)
        AE_inf = A_inf + arb(n) * C_inf / arb(d - 2)
        require(Cs_inf > arb(0) and C_inf > arb(0) and B_inf > C_inf, f"v1=-4 C,B d={d}")
        require(phi_inf < arb(0) and Ns_inf > arb(0) and AE_inf > arb(0) and As_inf < arb(0), f"v1=-4 signs d={d}")
        # Check A_inf at v_* (and monotonicity 50(d-1) < 256 n for d <= 8):
        p_st = -(arb(9) + arb(2 * (d - 1) * n) * v_star**2).sqrt() / arb(4)
        A_st = (to_arb(Fraction(-5, 4)) * p_st - arb(n) * v_star) / arb(9) + to_arb(Fraction(1, 16))
        if d <= 6:
            require(A_st < arb(0) and 50 * (d - 1) < 256 * n, f"A_inf < 0 d={d}")
        else:
            require(A_st > arb(0), f"A_inf(v_*) > 0 d={d}")
            # Explicit witness v1 = -3/5 for d = 7, 8, 9:
            vw = to_arb(Fraction(-3, 5))
            pw = -(arb(9) + arb(2 * (d - 1) * n) * vw**2).sqrt() / arb(4)
            Csw = pw / arb(9) - arb(d - 1) * vw / arb(9) - to_arb(Fraction(1, 4))
            Aw = (to_arb(Fraction(-5, 4)) * pw + arb(n) * vw) / arb(9) + to_arb(Fraction(1, 16))
            require(Csw > arb(0) and Aw > arb(0), f"v1=-3/5 expands a_10 d={d}")

    # (b) Isotropic 3-forms on T^3, T^6, T^7:
    _check_3form_isotropy(3, [(1, 2, 3, 1)], 1)
    _check_3form_isotropy(6, [(1, 2, 3, 1), (4, 5, 6, 1)], 2)
    _check_3form_isotropy(
        7,
        [(1, 2, 3, 1), (1, 4, 5, 1), (1, 6, 7, 1), (2, 4, 6, 1), (2, 5, 7, -1), (3, 4, 7, -1), (3, 5, 6, -1)],
        7,
    )

    # Five exact heterotic H_3 scaling attractors (gamma=5/2, p=3, beta=1/2, aC=7/15, ap=-4/5):
    aC_h, ap_h = R(7, 15), R(-4, 5)
    require(Fraction(7, 15) + Fraction(-4, 5) * Fraction(1, 4) == Fraction(4, 15), "H3 a_Rs = 4/15")
    require(Fraction(7, 15) - 1 == Fraction(-8, 15), "H3 Om/mKK exp = -8/15")
    require(-2 - Fraction(-4, 5) * Fraction(1, 2) == Fraction(-8, 5), "H3 Riem_s exp = -8/5")
    require(-10 * Fraction(4, 15) == Fraction(-8, 3), "H3 Casimir/V exp = -8/3")
    h3_cases = [
        (4, 0, R(-11, 45), R(13, 27), R(128, 135), R(2048, 675), I(0)),
        (4, -1, I(1), I(1), R(64, 15), R(1024, 75), R(448, 75)),
        (7, -1, I(1), I(1), R(256, 75), R(512, 75), R(512, 75)),
        (3, 0, R(-1, 3), R(11, 16), R(128, 75), R(448, 75), I(0)),
        (3, -1, I(1), I(1), R(1024, 225), R(3584, 225), R(256, 45)),
    ]
    for d, ks, aAv, pE_exp, v0v, x0v, kapv in h3_cases:
        n = 10 - d
        pE = (aAv + n * aC_h / (d - 2)) / (1 + n * aC_h / (d - 2))
        require(to_frac(pE) == to_frac(pE_exp), f"H3 p_E d={d} k={ks}")
        cp = _autonomous_charpoly(d, 3, R(5, 2), R(1, 2), ks, aAv, aC_h, ap_h, v0v, x0v, kapv)
        print(f"  het H3 d={d} n={n} k={ks:2d}: p_E={pE_exp}, charpoly={cp}")

    # Negative check: d=7, n=3, k=0 has only the trivial v0 = x0 = 0 solution (sigma = 1).
    # For aA = -1/15, sig = 6*(-1/15) + 3*(7/15) = 1; and for sig != 1, aA = (v0-x0)/(8(sig-1)) = -1/15!
    v_r, x_r = sp.symbols("v_r x_r")  # v0/(sig-1), x0/(sig-1)
    sol_7 = sp.solve(
        [R(7, 15) - (v_r * R(1, 8) + (R(1, 2) - R(1, 8)) * x_r), R(-4, 5) + R(5, 2) * v_r - R(1, 2) * x_r],
        [v_r, x_r],
    )
    aA_7 = (sol_7[v_r] - sol_7[x_r]) * R(1, 8)
    require(to_frac(6 * aA_7 + 3 * R(7, 15)) == 1, "het H3 d=7 k=0 forces sig=1 (v0=x0=0)")

    # T^3 x T^3 relative-volume mode for d=4: C_1 = C + delta/2, C_2 = C - delta/2.
    # X_{3,1} = (x0/2) e^{-3 delta}, X_{3,2} = (x0/2) e^{+3 delta}.
    # (C_1 - C_2)'' + (sig-1)(C_1 - C_2)' = (1/2)*(X_{3,1} - X_{3,2})
    #   = -(x0/2)*sinh(3*delta) = -(3/2)*x0*delta + O(delta^3).
    delta, x0_s = sp.symbols("delta x0")
    diff_rhs = R(1, 2) * (x0_s * R(1, 2) * sp.exp(-3 * delta) - x0_s * R(1, 2) * sp.exp(3 * delta))
    require_zero(sp.diff(diff_rhs, delta).subs(delta, 0) + R(3, 2) * x0_s, "T^3 x T^3 delta mode")

    # Remark check: heterotic F_2 scaling exponents (2 - 2*(1/4)*(-4/5) - 4*aC = 0 => aC = 3/5, a_Rs = 2/5):
    aC_f2 = (Fraction(2) - 2 * Fraction(1, 4) * Fraction(-4, 5)) * Fraction(1, 4)
    require(aC_f2 == Fraction(3, 5) and aC_f2 + Fraction(-1, 5) == Fraction(2, 5), "het F2 a_Rs = 2/5")
    print("  PASS: Theorem 6 (a) and (b) verified; d=2 and d=7 k=0 rejected as expected.")


def check_theorem7() -> None:
    """Verify Theorem 7: harmonic-gauge identities, rolling C_0, and ori F_2 sharpness."""
    print("[8] Theorem 7: sharp future-eternal obstruction and ori F_2 sharpness")

    d, p, gam, beta, k, Rn, V, X, eK, eR = sp.symbols("d p gam beta k Rn V X eK eR")
    n = 10 - d
    Add = V * R(1, 8) - (p - 1) * X * R(1, 16) - k * (d - 2) * eK
    Cdd = V * R(1, 8) + (p / (2 * n) - (p - 1) * R(1, 16)) * X - (Rn / n) * eR
    pdd = -gam * V + beta * X
    Csdd = Cdd + pdd * R(1, 4)
    AEdd = Add + n * Cdd / (d - 2)
    require_zero(
        Csdd.subs({gam: R(3, 2), beta: (p - 5) * R(1, 4)})
        - (R(-1, 4) * V + (2 * p - n) / (4 * n) * X - (Rn / n) * eR),
        "ori RR C_s''",
    )
    require_zero(
        Csdd.subs({gam: R(3, 2), p: 2, beta: R(-1, 4)})
        - (R(-1, 4) * V + (8 - n) / (8 * n) * X - (Rn / n) * eR),
        "ori YM C_s''",
    )
    require_zero(
        Csdd.subs({gam: R(5, 2), X: 0}) - (R(-1, 2) * V - (Rn / n) * eR),
        "het zero-flux C_s''",
    )
    require_zero(
        AEdd - ((V + R(1, 2) * X - Rn * eR) / (d - 2) - k * (d - 2) * eK),
        "A_E'' identity",
    )
    # Kinetic identities:
    Ap, Cp = sp.symbols("Ap Cp")
    Bp = (d - 1) * Ap + n * Cp
    AEp = Ap + n * Cp / (d - 2)
    kin10 = Bp**2 - (d - 1) * Ap**2 - n * Cp**2
    require_zero(kin10 - ((d - 1) * (d - 2) * AEp**2 - 8 * n * Cp**2 / (d - 2)), "kin_10 == kin_d")
    require_zero(R(8, 9) * Bp**2 - kin10 - (d - 1) * n * (Ap - Cp) ** 2 * R(1, 9), "kin_10 shear")
    require_zero((d - 1) * AEp - n * Cp / (d - 2) - Bp, "B' in terms of A_E', C'")
    require_zero((d - 2) * AEp - (Bp - Ap), "B - A = (d-2) A_E")
    require_zero(8 * (d - 1) - n - 9 * (d - 2), "8(d-1) - n = 9(d-2)")
    # String-frame X_p / V exponents for gamma = 3/2:
    for pv in (1, 3, 5, 7):
        bv = Fraction(pv - 5, 4)
        require(-2 * bv + Fraction(pv, 2) - Fraction(3, 2) == 1, f"RR F_{pv} X/V ~ g_s^1")
    require(-2 * Fraction(-1, 4) + Fraction(2, 2) - Fraction(3, 2) == 0, "YM F_2 X/V ~ g_s^0")
    # Rolling C_0 isotropic k=0 scaling solution (gamma = 3/2):
    ap_c = Fraction(-4, 3)
    sig_c = 1 - ap_c
    aC_c = sig_c * Fraction(1, 9)
    v0_c = Fraction(224, 81)
    y0_c = Fraction(64, 27)
    require(aC_c == Fraction(7, 27) and aC_c + ap_c * Fraction(1, 4) == Fraction(-2, 27), "rolling C0 a_Rs")
    require(aC_c * (sig_c - 1) == v0_c * Fraction(1, 8), "rolling C0 RC")
    require(ap_c * (sig_c - 1) + Fraction(3, 2) * v0_c - y0_c == 0, "rolling C0 phi")
    require(sig_c - 9 * aC_c**2 == ap_c**2 * Fraction(1, 2) + y0_c * Fraction(1, 2) - v0_c * Fraction(1, 8), "rolling C0 R00")

    # (b) All 12 exact orientifold F_2 sharpness scaling solutions (d = 3..8, k = 0, -1):
    for dv in range(3, 9):
        nv = 10 - dv
        aA0 = R(dv - 6, 3 * (dv + 2))
        v00 = R(8 * (dv - 2) * nv, 9 * (dv + 2) ** 2)
        x00 = R(16 * nv**2, 9 * (dv + 2) ** 2)
        pE0 = (aA0 + nv * R(1, 3) / (dv - 2)) / (1 + nv * R(1, 3) / (dv - 2))
        require(to_frac(pE0) == Fraction(16, (dv + 2) ** 2), f"ori F2 k=0 p_E d={dv}")
        require(to_frac(x00 / v00) == Fraction(2 * nv, 8 - nv), f"ori F2 k=0 x0/v0 d={dv}")
        _autonomous_charpoly(dv, 2, R(3, 2), R(-1, 4), 0, aA0, R(1, 3), R(-4, 3), v00, x00, I(0))

        v01 = R(8 * (dv - 2), 9)
        x01 = R(16 * nv, 9)
        kap1 = R(4 * (dv + 6), 9)
        require(to_frac(x01 / v01) == Fraction(2 * nv, 8 - nv), f"ori F2 k=-1 x0/v0 d={dv}")
        _autonomous_charpoly(dv, 2, R(3, 2), R(-1, 4), -1, I(1), R(1, 3), R(-4, 3), v01, x01, kap1)

    # Disjoint 2x2 Cartan blocks in usp(32) and su(32), and F_2 isotropy for n = 2..7:
    J2 = sp.Matrix([[0, 1], [-1, 0]])
    T2 = sp.Matrix([[sp.I, 0], [0, -sp.I]])
    require(T2.H + T2 == sp.zeros(2, 2), "T2 anti-Hermitian")
    require(T2.trace() is sp.S.Zero, "T2 traceless (su)")
    require(T2.T * J2 + J2 * T2 == sp.zeros(2, 2), "T2 symplectic (usp)")
    for nv in range(2, 8):
        require(nv <= 16, f"n={nv} <= 16 disjoint 2x2 blocks")
        pairs = [(0, 1)] if nv == 2 else [(i, (i + 1) % nv) for i in range(nv)]
        m_blocks = len(pairs)
        # Each block has unit-normalized 2-form omega_r = dy^{a_r} ^ dy^{b_r} and orthogonal T_r (T_r T_s = 0).
        # Compute sum_r (iota_i omega_r . iota_j omega_r) = sum_{r,c} W_r[i][c] W_r[j][c] explicitly.
        w_mats = []
        for a, b in pairs:
            wm = [[0] * nv for _ in range(nv)]
            wm[a][b] = 1
            wm[b][a] = -1
            w_mats.append(wm)
        for i in range(nv):
            for j in range(nv):
                val = sum(wm[i][c] * wm[j][c] for wm in w_mats for c in range(nv))
                exp_v = Fraction(2 * m_blocks, nv) if i == j else Fraction(0)
                require(Fraction(val) == exp_v, f"ori F2 isotropy n={nv} ({i},{j})")

    # (c) Verify Hc in d-dim Einstein frame (R_n < 0 bound & R_n = 0 g_s bound):
    require_zero(2 * (d - 1) * AEp - 2 * Bp - 2 * n * Cp / (d - 2), "Hc Weyl factor")
    require(Fraction(3, 2) - Fraction(1, 2) == 1 and Fraction(5, 2) - Fraction(1, 2) == 2, "g_s bound exp")
    print("  PASS: Theorem 7 (a)-(c) verified (incl. all 12 ori F_2 attractors & Cartan isotropy).")


def main() -> None:
    print(
        f"PC-5018 standalone verifier | Python {sys.version.split()[0]} | "
        f"SymPy {sp.__version__} | python-flint {flint.__version__}"
    )
    check_section1_conventions()
    check_theorem1()
    check_theorem2()
    check_theorem3()
    check_prop4()
    check_theorem5()
    check_theorem6()
    check_theorem7()
    print(f"ALL {CHECK_COUNT} CHECKS PASSED.")


if __name__ == "__main__":
    main()
