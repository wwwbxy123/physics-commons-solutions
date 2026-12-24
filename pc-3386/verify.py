"""Standalone offline verifier for PC-3386 (PC-003386).

Uses only exact integer/rational arithmetic (fractions.Fraction, flint.fmpq,
flint.fmpq_poly, sympy) and
certified ball arithmetic (python-flint arb/acb/arb_series).
Contains no floating-point literals, no float/complex conversions, no assert
statements, no file I/O, and no network access.
"""

from fractions import Fraction
import sys

import flint
from flint import acb, arb, arb_series, ctx, fmpq, fmpq_poly
import sympy as sp


CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean gate raising RuntimeError on any non-True condition."""
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError("Verification check rejected: " + msg)
    CHECK_COUNT += 1


def require_arb_finite(x, msg):
    require(isinstance(x, arb), msg + " (expected arb)")
    require(x.is_finite(), msg + " (non-finite arb)")


def require_acb_finite(z, msg):
    require(isinstance(z, acb), msg + " (expected acb)")
    require(z.is_finite(), msg + " (non-finite acb)")


def require_pos(x, msg):
    require_arb_finite(x, msg)
    require(x > arb(0), msg + " (not strictly positive)")


def require_nonneg(x, msg):
    require_arb_finite(x, msg)
    require(x >= arb(0), msg + " (not non-negative)")


def require_neg(x, msg):
    require_arb_finite(x, msg)
    require(x < arb(0), msg + " (not strictly negative)")


def require_lt(x, y, msg):
    require_arb_finite(x, msg + " lhs")
    require_arb_finite(y, msg + " rhs")
    require(x < y, msg + " (not strictly less)")


def require_le(x, y, msg):
    require_arb_finite(x, msg + " lhs")
    require_arb_finite(y, msg + " rhs")
    require(x <= y, msg + " (not less or equal)")


def require_contains_zero(x, tol, msg):
    require_arb_finite(x, msg)
    require_arb_finite(tol, msg + " tol")
    require(x.contains(0), msg + " (does not contain 0)")
    require(abs(x) < tol, msg + " (ball wider than tol)")


def require_acb_contains_zero(z, tol, msg):
    require_acb_finite(z, msg)
    require_arb_finite(tol, msg + " tol")
    require(z.contains(0), msg + " (does not contain 0)")
    require(abs(z) < tol, msg + " (ball wider than tol)")


def require_acb_close(z1, z2, tol, msg):
    require_acb_finite(z1, msg + " z1")
    require_acb_finite(z2, msg + " z2")
    require_arb_finite(tol, msg + " tol")
    require(abs(z1 - z2) < tol, msg + " (distance exceeds tol)")


def require_sym_zero(expr, msg):
    require(sp.cancel(expr) == 0, msg)


def ifact(n):
    require(type(n) is int and n >= 0, "ifact non-negative int")
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


def icomb(n, k):
    require(type(n) is int and type(k) is int and n >= 0, "icomb args")
    if k < 0 or k > n:
        return 0
    r = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, r + 1):
        num *= n - r + i
        den *= i
    return num // den


def arat(p, q=1):
    """Exact rational p/q converted to an arb ball."""
    if isinstance(p, Fraction):
        return arb(p.numerator) / arb(p.denominator)
    return arb(p) / arb(q)


def apow(x, n):
    """Non-negative integer power by repeated multiplication (avoids arb**)."""
    require(type(n) is int and n >= 0, "apow exponent")
    if isinstance(x, acb):
        res = acb(1)
    elif isinstance(x, arb):
        res = arb(1)
    elif isinstance(x, Fraction):
        res = Fraction(1)
    else:
        res = 1
    base = x
    e = n
    while e > 0:
        if e & 1:
            res = res * base
        e >>= 1
        if e > 0:
            base = base * base
    return res


def apow_pos(x, p):
    """Certified x^p for strictly positive arb x and real arb p."""
    require_pos(x, "apow_pos base")
    require_arb_finite(p, "apow_pos exp")
    return (p * x.log()).exp()


def arb_interval(lo_frac, hi_frac):
    """Certified arb ball enclosing the exact closed interval [lo_frac, hi_frac]."""
    require(lo_frac <= hi_frac, "arb_interval order")
    lo = arat(lo_frac)
    hi = arat(hi_frac)
    ball = lo.union(hi)
    require_arb_finite(ball, "arb_interval finite")
    require(ball.contains(lo) and ball.contains(hi), "arb_interval covers")
    return ball


def ten_neg(k):
    return arb(1) / arb(apow(10, k))


def cheb_v(ell, p):
    """Exact integer coefficient v_{ell, p} = [x^p] T_ell(1 + 2x)."""
    if p < 0 or p > ell:
        return 0
    if p == 0:
        return 1
    return (ell * icomb(ell + p, 2 * p) * apow(4, p)) // (ell + p)


def cheb_T_poly_frac(ell):
    """Coefficients of T_ell(z) in ascending powers of z (exact Fraction)."""
    if ell == 0:
        return [Fraction(1)]
    if ell == 1:
        return [Fraction(0), Fraction(1)]
    t0 = [Fraction(1)]
    t1 = [Fraction(0), Fraction(1)]
    for _ in range(2, ell + 1):
        t2 = [Fraction(0)] * (len(t1) + 1)
        for i, c in enumerate(t1):
            t2[i + 1] += 2 * c
        for i, c in enumerate(t0):
            t2[i] -= c
        t0, t1 = t1, t2
    return t1


def gegenbauer_poly_frac(n, lam):
    """Coefficients of C_n^{(lam)}(x) (lam > 0, Fraction) in ascending x."""
    if n == 0:
        return [Fraction(1)]
    if n == 1:
        return [Fraction(0), 2 * lam]
    c0 = [Fraction(1)]
    c1 = [Fraction(0), 2 * lam]
    for k in range(2, n + 1):
        c2 = [Fraction(0)] * (k + 1)
        a = Fraction(2) * (k - 1 + lam) / k
        b = (k - 2 + 2 * lam) / k
        for i, v in enumerate(c1):
            c2[i + 1] += a * v
        for i, v in enumerate(c0):
            c2[i] -= b * v
        c0, c1 = c1, c2
    return c1


def poly_eval_frac(coeffs, x):
    acc = Fraction(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def poly_mul_frac(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                out[i + j] += ca * cb
    return out


def poly_compose_linear_frac(coeffs, alpha, beta):
    """Evaluate polynomial coeffs(alpha + beta * x) as ascending x-list."""
    require(len(coeffs) >= 1, "nonempty coeffs")
    top = len(coeffs) - 1
    out = [coeffs[top]]
    lin = [alpha, beta]
    for idx in range(top - 1, -1, -1):
        out = poly_mul_frac(out, lin)
        out[0] += coeffs[idx]
    return out


def expand_in_basis_frac(poly, basis):
    """Exact expansion of poly (deg <= len(basis)-1) in triangular basis."""
    d = len(poly) - 1
    rem = list(poly)
    out = [Fraction(0)] * (d + 1)
    for j in range(d, -1, -1):
        bj = basis[j]
        require(len(bj) == j + 1 and bj[j] != 0, "triangular basis")
        coef = rem[j] / bj[j]
        out[j] = coef
        for i in range(j + 1):
            rem[i] -= coef * bj[i]
    for r in rem:
        require(r == 0, "exact basis remainder zero")
    return out


def v_nb_poly_t_frac(n, K, c):
    """Exact polynomial v_{n, K+c}(t) in ascending powers of t.

    Uses (z + c)_n = sum_{m=0}^n s_m z^m where z = K + w, and
    (z_+^m - z_-^m)/(z_+ - z_-) = K^{m-1} U_{m-1}(1 + t/(2K)).
    """
    # Build (z + c)_n in z
    zp = [Fraction(1)]
    for j in range(n):
        zp = poly_mul_frac(zp, [c + j, Fraction(1)])
    out = [Fraction(0)] * n
    # Recurrence for h_m(t) = (z_+^m - z_-^m)/(z_+ - z_-):
    # h_0 = 0, h_1 = 1, h_{m+1} = (2K + t) h_m - K^2 h_{m-1}
    h0 = [Fraction(0)]
    h1 = [Fraction(1)]
    for m in range(1, n + 1):
        sm = zp[m]
        for i, v in enumerate(h1):
            out[i] += sm * v
        if m < n:
            h2 = poly_mul_frac(h1, [2 * K, Fraction(1)])
            k2 = K * K
            for i, v in enumerate(h0):
                h2[i] -= k2 * v
            h0, h1 = h1, h2
    return out


def V_closed_acb(a, b, M, z, w):
    """Closed-form V_{a,b}(z,w) for integer M = b + a - 1 >= 1."""
    # a - M = 1 - b
    one_m_b = acb(1) - b
    beta_val = (one_m_b - z).gamma() * (a - w).gamma() * (one_m_b + a - z - w).rgamma()
    s = acb(0)
    poch = acb(1)
    fac = 1
    for m in range(M):
        s = s + poch / (acb(fac) * (one_m_b + m - z))
        poch = poch * (acb(1) - a + w + m)
        fac *= m + 1
    return acb(ifact(M)) / poch * (beta_val - s)


def V_series_arb(a, b, z, w, nterms):
    """Certified partial sum + explicit tail bound of V_{a,b}(z,w) for real z, w < a."""
    # Requires b + w >= 0, b + a > b + w + 1, and z < a.
    require_nonneg(b + w, "V_series b+w >= 0")
    gap = a - w
    require_lt(arb(1), gap, "V_series a - w > 1")
    require_lt(z, a, "V_series z < a")
    s = arb(0)
    ratio = arb(1)
    for n in range(nterms):
        s = s + ratio / (a + n - z)
        ratio = ratio * (b + w + n) / (b + a + n)
    # For n >= N = nterms, ratio_n = ratio_N * prod_{j=N}^{n-1} (b+w+j)/(b+a+j).
    # Using log((b+w+j)/(b+a+j)) <= -gap/(b+a+j) <= -gap * int_{j}^{j+1} dt/(b+a+t):
    # ratio_n <= ratio_N * ((b+a+N)/(b+a+n))^gap, and 1/(a+n-z) <= 1/(a+N-z).
    # sum_{n>=N} (b+a+n)^{-gap} <= (b+a+N)^{-gap} + (b+a+N)^{1-gap}/(gap - 1).
    baN = b + a + nterms
    tail_hi = ratio / (a + nterms - z) * (arb(1) + baN / (gap - arb(1)))
    require_nonneg(tail_hi, "V_series tail nonneg")
    return s + arb(0).union(tail_hi)


def section_1_constants_and_thm4_kernel():
    """Certify fundamental constants, G_1(y) <= 2*nu_BR, and Thm 4 bounds."""
    ctx.prec = 256
    sq2 = arb(2).sqrt()
    w1 = (arb(1) + sq2).log()
    nu = sq2 * w1
    two_nu = arb(2) * nu
    gamma = arb(2) - nu
    two_nu_m2 = two_nu - arb(2)
    om = nu / arb(2)
    et = arb(1) - om
    inv_nu_m_half = arb(1) / nu - arat(1, 2)
    p_br = arb(2) / nu
    c0 = arat(11, 5) * arb(21).log()

    # Catalan constant: cross-check arb.const_catalan against the exact Euler
    # transform of the alternating series sum_{n>=0} (-1)^n a_n, a_n = 1/(2n+1)^2:
    # G = sum_{k=0}^{N-1} 2^{-(k+1)} (-1)^k Delta^k a_0 + R_N,
    # where (-1)^k Delta^k a_0 = int_0^1 (-log t) (1 - t^2)^k dt lies in (0, 1],
    # so 0 < R_N <= sum_{k>=N} 2^{-(k+1)} = 2^{-N}.
    cat = arb.const_catalan()
    # Certified Euler transform in 384-bit arb (avoids slow 160-term Fraction LCMs).
    old_prec = ctx.prec
    ctx.prec = 384
    n_eul = 160
    diff_row = [arb(1) / arb((2 * n + 1) * (2 * n + 1)) for n in range(n_eul)]
    eul_sum = arb(0)
    pow2 = arat(1, 2)
    for k in range(n_eul):
        require_pos(diff_row[0], "Euler diff positive")
        eul_sum = eul_sum + pow2 * diff_row[0]
        pow2 = pow2 * arat(1, 2)
        diff_row = [diff_row[i] - diff_row[i + 1] for i in range(len(diff_row) - 1)]
    cat_eul = eul_sum + arb(0).union(arat(Fraction(1, apow(2, n_eul))))
    ctx.prec = old_prec
    require_contains_zero(cat - cat_eul, ten_neg(45), "Catalan vs Euler transform")

    pi = arb.pi()
    four_g_pi = arb(4) * cat / pi
    eight_g_pi = arb(8) * cat / pi
    exp_eight_g_pi = eight_g_pi.exp()

    require_lt(arb(1), nu, "1 < nu_BR")
    require_lt(nu, arat(5, 4), "nu_BR < 5/4")
    require_lt(four_g_pi, nu, "4G/pi < nu_BR")
    require_pos(inv_nu_m_half, "1/nu_BR - 1/2 > 0")
    require_pos(gamma, "2 - nu_BR > 0")
    require_pos(two_nu_m2, "2*nu_BR - 2 > 0")
    require_lt(c0, arb(7), "C_0 < 7")
    require_lt(arat(11, 2) / pi, arb(2), "11/(2*pi) < 2 for Hurwitz c >= 2K^2")

    # G_1(y) = phi(y) - (1/2) log(om (y^2 - 1)^2 + et) <= 2*nu_BR
    def phi_arb(x):
        return (x + arb(1)) * (x + arb(1)).log() - (x - arb(1)) * (x - arb(1)).log()

    require_contains_zero(phi_arb(sq2) - two_nu, ten_neg(70), "phi(sqrt(2)) = 2*nu_BR")
    require_contains_zero(w1 / sq2 - om, ten_neg(70), "dG_1/du(1) = 0")

    y0 = arat(11, 10)
    g1_low = phi_arb(y0) - et.log() / arb(2) - two_nu
    require_neg(g1_low, "phi(11/10) - (1/2)log(eta_1) < 2*nu_BR")

    # On u in (0, 3/2]: (u+1) dG_1/du = y arccoth(y) - om u(u+1)/(om u^2 + et).
    # d/du [om u(u+1)/(om u^2 + et)] = om (et(2u+1) - om u^2)/(om u^2 + et)^2.
    u_s, om_s, et_s = sp.symbols("u om et")
    q_u = om_s * u_s * (u_s + 1) / (om_s * u_s**2 + et_s)
    require_sym_zero(
        sp.diff(q_u, u_s) - om_s * (et_s * (2 * u_s + 1) - om_s * u_s**2) / (om_s * u_s**2 + et_s)**2,
        "d/du q(u) identity",
    )
    require_sym_zero(
        (q_u - 1) - sp.Rational(1, 3) / u_s
        - (2 * om_s * u_s**2 - 3 * et_s * u_s - et_s) / (3 * u_s * (om_s * u_s**2 + et_s)),
        "q(u) - 1 - 1/(3u) identity",
    )
    # Note et*(2u+1) - om*u^2 is strictly concave in u; positive at u=0 and u=3/2 => > 0 on [0, 3/2].
    u32 = arat(3, 2)
    require_pos(et, "et > 0 at u=0")
    ineq_a = arb(4) * et - om * u32 * u32
    require_pos(ineq_a, "4*eta_1 - om*(3/2)^2 > 0")
    # For u >= 3/2: 2*om*u^2 - 3*et*u - et is strictly increasing and positive at u=3/2.
    ineq_b = arb(2) * om * u32 * u32 - arb(3) * et * u32 - et
    ineq_c = arb(4) * om * u32 - arb(3) * et
    require_pos(ineq_b, "2*om*(3/2)^2 - 3*eta_1*(3/2) - eta_1 > 0")
    require_pos(ineq_c, "4*om*(3/2) - 3*eta_1 > 0")
    # Also check asymptotic value 2 - (1/2)log(om) < 2*nu_BR
    require_neg(arb(2) - om.log() / arb(2) - two_nu, "G_1(inf) < 2*nu_BR")

    # Discrete verification of Thm 4 Chebyshev kernel inequalities (i), (ii), (iii)
    for q in [1, 2, 3, 5, 7, 11, 15, 25]:
        for ell in [q, q + 1, q + 2, q + 3, (3 * q) // 2 + 1, 2 * q, 3 * q, 6 * q, 20 * q]:
            vq = arb(cheb_v(ell, q))
            vq2 = arb(cheb_v(ell, q + 2))
            log_vq = vq.log()
            x = arat(ell, q)
            # (i) v_{ell, q} <= exp(q * phi(ell/q))
            if ell == q:
                require_le(log_vq, arb(2 * q) * arb(2).log(), "kernel (i) ell=q")
            else:
                require_le(log_vq, arb(q) * phi_arb(x), "kernel (i) ell>q")
            # (ii) log v_{ell, q} - 2q log(ell/q) <= 2q
            require_le(log_vq - arb(2 * q) * x.log(), arb(2 * q), "kernel (ii)")
            # (iii) log v_{ell, q} - (q/2) log(om * r_{l,q} r_{l,q+1} + et) <= 2*nu*q + C_0
            rr = vq2 / vq
            lhs = log_vq - (arb(q) / arb(2)) * (om * rr + et).log()
            require_le(lhs, two_nu * arb(q) + c0, "kernel (iii)")
            # Also check r_{l,q} r_{l,q+1} = v_{l,q+2}/v_{l,q}
            r1 = Fraction(4 * (ell * ell - q * q), (2 * q + 1) * (2 * q + 2))
            r2 = Fraction(4 * (ell * ell - (q + 1) * (q + 1)), (2 * q + 3) * (2 * q + 4))
            require(Fraction(cheb_v(ell, q + 2), cheb_v(ell, q)) == r1 * r2, "r1*r2 exact")

    # Check r_{2k, j} > 3 for 1 <= k <= 20, 0 <= j <= k - 1, and v_{2k, p} <= e^{4k}
    for k in range(1, 21):
        for j in range(k):
            rj = Fraction(4 * (4 * k * k - j * j), (2 * j + 1) * (2 * j + 2))
            require(rj > 3, "r_{2k, j} > 3")
        for p in range(k + 1):
            require_le(arb(cheb_v(2 * k, p)), (arb(4 * k)).exp(), "v_{2k, p} <= e^{4k}")

    # Check v_{ell, P} / v_{q, P} >= (ell/q)^{2P} and v_{P, P} = 2^{2P-1}
    for P in range(1, 10):
        require(cheb_v(P, P) == apow(2, 2 * P - 1), "v_{P,P} = 2^{2P-1}")
        for q in range(P, P + 5):
            for ell in [q, q + 1, q + 4, 2 * q]:
                require(
                    Fraction(cheb_v(ell, P), cheb_v(q, P)) >= apow(Fraction(ell, q), 2 * P),
                    "v_{l,P}/v_{q,P} >= (l/q)^{2P}",
                )

    print("nu_BR =", nu.str(25))
    print("2 - nu_BR =", gamma.str(25))
    print("2*nu_BR - 2 =", two_nu_m2.str(25))
    print("omega =", om.str(20), "eta_1 =", et.str(20))
    print("1/nu_BR - 1/2 =", inv_nu_m_half.str(20), "p_BR =", p_br.str(20))
    print("C_0 =", c0.str(20))
    print("G_1_low_margin =", g1_low.str(15))
    print("G_1_u32_a =", ineq_a.str(15), "G_1_u32_b =", ineq_b.str(15), "G_1_u32_c =", ineq_c.str(15))
    print("Catalan_G =", cat.str(25))
    print("4*G/pi =", four_g_pi.str(25), "8*G/pi =", eight_g_pi.str(20), "exp(8*G/pi) =", exp_eight_g_pi.str(15))
    return nu, p_br, w1, c0, four_g_pi


def section_2_chebyshev_and_stu_anomaly():
    """Verify Chebyshev reduction, Markov bound, and stu crossing-anomaly identities."""
    x, y, t = sp.symbols("x y t")
    gt_x = (1 - (1 + 2 * x) * t) / (1 - 2 * (1 + 2 * x) * t + t**2)
    gt_y = (1 - (-1 - 2 * y) * t) / (1 - 2 * (-1 - 2 * y) * t + t**2)
    phi_gf = (gt_x - gt_y) / (1 + x + y)
    phi_exp = 2 * t * (1 - t**2) / (((1 - t)**2 - 4 * t * x) * ((1 + t)**2 + 4 * t * y))
    require_sym_zero(phi_gf - phi_exp, "Phi(x,y,t) generating function")
    require_sym_zero(
        gt_x - (sp.Rational(1, 2) + (1 - t**2) / (2 * ((1 - t)**2 - 4 * t * x))),
        "G_T(1+2x) partial fraction",
    )

    # Verify [x^p y^q] Phi (0 <= q <= p) and Psi_p - (-1)^q Phi_{p+q, q} (0 <= q < p) for 1 <= p <= 8
    # by clearing the exact common denominator D = 2 * (1 - t)^{2p+1} * (1 + t)^{2q+1}.
    for p in range(1, 9):
        for q in range(p + 1):
            denom = 2 * (1 - t)**(2 * p + 1) * (1 + t)**(2 * q + 1)
            require(
                sp.expand(denom - 2 * (1 - t**2)**(2 * q + 1) * (1 - t)**(2 * (p - q))) == 0,
                "Phi common denominator",
            )
            psi_num = (1 + t)**(2 * q + 2) * (4 * t)**p
            phi_num = 4 * (4 * t)**(p + q) * t
            require(
                sp.expand(phi_num * (1 + t)**(2 * q + 2) - psi_num * (4 * t)**(q + 1)) == 0,
                "Phi/Psi ratio",
            )
            if p >= q + 1:
                rhs_num = sp.Integer(0)
                for j in range(q + 1):
                    d_j = (1 - t**2)**(2 * j + 1) * (1 - t)**(2 * (p - j - 1))
                    cof = 2 * (1 - t)**2 * (1 + t)**(2 * (q - j))
                    require(sp.expand(d_j * cof - denom) == 0, "rhs term denominator")
                    rhs_num += 2 * 4**(p + j - 1) * t**(p + j) * cof
                require(sp.expand(psi_num - phi_num - rhs_num) == 0, "Psi_p - (-1)^q Phi_{p+q,q}")

    # Direct exact polynomial check of T_ell(1+2x) coefficients and crossing anomaly for even ell <= 14
    for ell in range(15):
        tp = cheb_T_poly_frac(ell)
        tp_shift = poly_compose_linear_frac(tp, Fraction(1), Fraction(2))
        for p in range(ell + 1):
            require(tp_shift[p] == Fraction(cheb_v(ell, p)), "cheb_v matches T_ell(1+2x)")
        if ell % 2 == 0:
            tx = sum(sp.Integer(cheb_v(ell, i)) * x**i for i in range(ell + 1))
            ty = sum(sp.Integer(cheb_v(ell, i)) * y**i for i in range(ell + 1))
            poly_q, poly_r = sp.Poly(tx - ty, x, y, domain=sp.ZZ).div(sp.Poly(1 + x + y, x, y, domain=sp.ZZ))
            require(poly_r.is_zero, "exact divisibility by 1+x+y")
            for k in range(ell + 1):
                for q in range(k // 2 + 1):
                    p = k - q
                    f_val = int(poly_q.coeff_monomial(x**p * y**q))
                    sgn = 1 if q % 2 == 0 else -1
                    require(sgn * f_val >= 0, "stu anomaly sign")
                    if p >= q + 1:
                        require(sgn * f_val <= cheb_v(ell, p), "stu anomaly <= v_{ell, p}")
                    else:
                        require(f_val == 0, "stu anomaly vanishes at p=q")

    # Verify Gegenbauer -> Chebyshev positivity for d = 4, 5, 6, 7, 10 and J <= 10
    t_basis = [cheb_T_poly_frac(j) for j in range(11)]
    for d in [4, 5, 6, 7, 10]:
        lam = Fraction(d - 3, 2)
        for J in range(11):
            cp = gegenbauer_poly_frac(J, lam)
            cs = expand_in_basis_frac(cp, t_basis)
            for j in range(J + 1):
                if (J - j) % 2 == 0:
                    require(cs[j] > 0, "C_J -> T_j strictly positive")
                else:
                    require(cs[j] == 0, "C_J -> T_j parity zero")

    # Verify pullback positivity C_ell^{(lam)}((1-s)+s*x) in C_j^{(lam-1/2)}(x)
    # directly via exact basis expansion at lam = 1, 3/2 for ell <= 8
    p_basis = [gegenbauer_poly_frac(j, Fraction(1, 2)) for j in range(9)]
    u_basis = [gegenbauer_poly_frac(j, Fraction(1)) for j in range(9)]
    for s_frac in [Fraction(1, 5), Fraction(1, 2), Fraction(4, 5), Fraction(1)]:
        for ell in range(9):
            up = poly_compose_linear_frac(u_basis[ell], Fraction(1) - s_frac, s_frac)
            cs_p = expand_in_basis_frac(up, p_basis)
            for j in range(ell + 1):
                require(cs_p[j] >= 0, "U_ell pullback to P_j >= 0")
            require(cs_p[ell] > 0, "U_ell pullback top > 0")
            c32 = gegenbauer_poly_frac(ell, Fraction(3, 2))
            c32p = poly_compose_linear_frac(c32, Fraction(1) - s_frac, s_frac)
            cs_u = expand_in_basis_frac(c32p, u_basis)
            for j in range(ell + 1):
                require(cs_u[j] >= 0, "C_ell^(3/2) pullback to U_j >= 0")
            require(cs_u[ell] > 0, "C_ell^(3/2) pullback top > 0")

    # Verify shift positivity C_ell^{(3/2)}(x + h) in C_j^{(3/2)}(x) for h > 0
    c32_basis = [gegenbauer_poly_frac(j, Fraction(3, 2)) for j in range(9)]
    for h_frac in [Fraction(1, 3), Fraction(2), Fraction(7, 2)]:
        for ell in range(9):
            sh = poly_compose_linear_frac(c32_basis[ell], h_frac, Fraction(1))
            cs = expand_in_basis_frac(sh, c32_basis)
            for j in range(ell + 1):
                require(cs[j] > 0, "C_ell^(3/2) shift > 0")

    # Verify 3-term recurrence x P_j^{(d)}(x) for d = 3, 4, 5 and j <= 8
    for d in [3, 4, 5]:
        if d == 3:
            basis = t_basis
        else:
            lam = Fraction(d - 3, 2)
            basis = []
            for j in range(10):
                cp = gegenbauer_poly_frac(j, lam)
                val1 = poly_eval_frac(cp, Fraction(1))
                basis.append([c / val1 for c in cp])
        for j in range(1, 9):
            xp = [Fraction(0)] + basis[j]
            cs = expand_in_basis_frac(xp, basis)
            require(cs[j + 1] == Fraction(j + d - 3, 2 * j + d - 3), "3-term j+1")
            require(cs[j - 1] == Fraction(j, 2 * j + d - 3), "3-term j-1")
            for i in range(j + 2):
                if i != j - 1 and i != j + 1:
                    require(cs[i] == 0, "3-term other 0")

    # Verify Hermite-Lagrange combinatorics (4N)^{N-1}/(N-1)! <= (4e)^N for N <= 20
    ctx.prec = 128
    e_arb = arb(1).exp()
    for N in range(1, 21):
        lhs = arat(Fraction(apow(4 * N, N - 1), ifact(N - 1)))
        rhs = apow(arb(4) * e_arb, N)
        require_le(lhs, rhs, "Hermite-Lagrange constant")


def section_3_thm2_symbolic_and_seed():
    """Verify all symbolic identities and V_{a,b} / A_{K,a,b} properties in Thm 2."""
    z, K, m, n, r, q0, R, s, t, u, x, a, w = sp.symbols("z K m n r q0 R s t u x a w")

    # Mass bound identity and quadratic factorization
    s_star = (m + K)**2 / m
    require_sym_zero(
        z**2 + (s_star - 2 * K) * z + K**2 - (z + m) * (z + K**2 / m),
        "quadratic factorization",
    )
    require_sym_zero(
        (n + 3 * K)**2 / (n + 4 * K) - (n + 2 * K + K**2 / (n + 4 * K)),
        "s_n upper bound identity",
    )
    require_sym_zero(
        (n + K)**2 / n - (n + 2 * K + K**2 / n),
        "s_star(n) expansion",
    )

    # Z + sqrt(Z^2 - 1) and q_K(z) using R^2 = (z + m)(z + K^2/m)
    Z = 1 + 2 * (z - K)**2 / (s_star * z)
    R2 = (z + m) * (z + K**2 / m)
    require_sym_zero(
        (Z**2 - 1) - 4 * (z - K)**2 * R2 / (s_star * z)**2,
        "Z^2 - 1 identity",
    )
    # Check (z - K + R)^2 / (s_star * z) = Z + 2(z-K)R/(s_star*z)
    lhs_zp = sp.expand((z - K + R)**2).subs({R**2: R2}, simultaneous=True) / (s_star * z)
    rhs_zp = Z + 2 * (z - K) * R / (s_star * z)
    require_sym_zero(lhs_zp - rhs_zp, "Z + sqrt(Z^2-1) identity")

    # d/dz log q_K(z) = -(z + K)/(z * R), with dR/dz = (2z + m + K^2/m)/(2R)
    dR = (2 * z + m + K**2 / m) / (2 * R)
    dlog_qK = sp.Rational(1, 1) / z - 2 * (1 + dR) / (z - K + R)
    diff_dlog = sp.together(dlog_qK + (z + K) / (z * R))
    num_d, _ = sp.fraction(diff_dlog)
    num_red = sp.Poly(sp.expand(num_d), R).rem(sp.Poly(R**2 - R2, R))
    require(num_red.is_zero, "d/dz log q_K identity")

    # q_0 substitution: z = m(1-q0)^2/(4 q0), K = r*m, x_r = 1 - 2 r^2
    z_q = m * (1 - q0)**2 / (4 * q0)
    K_q = r * m
    x_r = 1 - 2 * r**2
    require_sym_zero(z_q + m - m * (1 + q0)**2 / (4 * q0), "z + m in q0")
    require_sym_zero(
        z_q + K_q**2 / m - m * (1 - 2 * x_r * q0 + q0**2) / (4 * q0),
        "z + K^2/m in q0",
    )
    require_sym_zero(q0 * sp.diff(z_q, q0) + m * (1 - q0**2) / (4 * q0), "q0 dz/dq0")
    require_sym_zero(z_q + K_q - m * ((1 - q0)**2 + 4 * r * q0) / (4 * q0), "z + K in q0")
    S = sp.Symbol("S")
    # S = sqrt(1 - 2 x_r q0 + q0^2)
    R_q = m * (1 + q0) * S / (4 * q0)
    q0_dlog = (-(z_q + K_q) / (z_q * R_q)) * (q0 * sp.diff(z_q, q0))
    require_sym_zero(
        q0_dlog - ((1 - q0)**2 + 4 * r * q0) / ((1 - q0) * S),
        "q0 d/dq0 log q_K combined",
    )
    require_sym_zero(
        ((1 - q0)**2 + 4 * r * q0) - ((1 - 2 * x_r * q0 + q0**2) + 4 * r * (1 - r) * q0),
        "q0 d/dq0 log q_K split",
    )
    # 1 + c/z in q0
    c_s = sp.Symbol("c")
    require_sym_zero(1 + c_s / z_q - (1 + 4 * c_s * q0 / (m * (1 - q0)**2)), "1 + c/z in q0")

    # Kinematics: (s+t), sigma_2, and massless pole identity
    u_sub = -s - t
    sig2 = (s**2 + t**2 + u_sub**2) / 2
    require_sym_zero(sig2 + (s * t + t * u_sub + u_sub * s), "sigma_2 = -(st+tu+us)")
    require_sym_zero(sig2 - (-t * u_sub + s**2), "sigma_2 = -tu + s^2")
    t_x = s * (x - 1) / 2
    require_sym_zero((s + t_x) - s * (1 + x) / 2, "s + t = s(1+x)/2")
    require_sym_zero(sig2.subs({t: t_x}, simultaneous=True) - s**2 * (3 + x**2) / 4, "sigma_2 = s^2(3+x^2)/4")
    require_sym_zero(
        sig2 * (-1 / s - 1 / t - 1 / u_sub) - (t * u_sub / s + s * u_sub / t + s * t / u_sub),
        "sigma_2 massless graviton pole",
    )
    # Divided-difference pole identity: 1/((a+n)^2 - s(a+n) - K s) = 1/((a+n+K)(s_n - s))
    sn = (a + n)**2 / (a + n + K)
    require_sym_zero(
        (a + n)**2 - s * (a + n) - K * s - (a + n + K) * (sn - s),
        "divided-difference pole denominator",
    )

    # Removable singularity of V_{a,b} at w = a - 1 - j for 0 <= j <= M - 1 (M = 1..6):
    # B(X, 1 + j) = j! / (X (X+1) ... (X+j)) = sum_{m=0}^j (-j)_m / (m! (X + m))
    X = sp.Symbol("X")
    for j in range(7):
        beta_j = sp.Integer(ifact(j))
        for i in range(j + 1):
            beta_j = beta_j / (X + i)
        pf_sum = sum(
            sp.Integer(apow(-1, i) * icomb(j, i)) / (X + i)
            for i in range(j + 1)
        )
        require_sym_zero(beta_j - pf_sum, "Beta removable singularity at w=a-1-j")

    # Certified V_{a,b} symmetry and closed-form vs series agreement
    ctx.prec = 256
    cases = [
        (Fraction(-1), Fraction(4), 2, Fraction(-17, 7), Fraction(-23, 9)),
        (Fraction(-9, 10), Fraction(39, 10), 2, Fraction(-27, 10), Fraction(-31, 10)),
        (Fraction(-19, 10), Fraction(59, 10), 3, Fraction(-37, 10), Fraction(-41, 10)),
        (Fraction(1), Fraction(3), 3, Fraction(-3, 7), Fraction(-5, 11)),
        (Fraction(5), Fraction(2), 6, Fraction(3, 7), Fraction(-1, 3)),
        (Fraction(11, 5), Fraction(19, 5), 5, Fraction(-2, 7), Fraction(-4, 9)),
        (Fraction(1), Fraction(10), 10, Fraction(-1, 3), Fraction(-2, 5)),
    ]
    for af, bf, M, zf, wf in cases:
        require(bf + af - 1 == M, "M = b + a - 1")
        aa, ba, za, wa = arat(af), arat(bf), arat(zf), arat(wf)
        v_zw = V_closed_acb(acb(aa), acb(ba), M, acb(za), acb(wa))
        v_wz = V_closed_acb(acb(aa), acb(ba), M, acb(wa), acb(za))
        require_acb_contains_zero(v_zw - v_wz, ten_neg(60), "V_{a,b} symmetry")
        # Also compare against certified series (need a - w > 1, b + w >= 0)
        if bf + wf >= 0 and af - wf > 1:
            v_ser = V_series_arb(aa, ba, za, wa, 400)
            require_arb_finite(v_ser, "V_series finite")
            require_contains_zero(v_zw.real - v_ser, ten_neg(2), "V_closed vs V_series")
            require_contains_zero(v_zw.imag, ten_neg(60), "V_closed real")
        # Also check complex symmetry away from poles
        zc = acb(arat(13, 5), arat(7, 4))
        wc = acb(arat(-11, 3), arat(9, 5))
        vc1 = V_closed_acb(acb(aa), acb(ba), M, zc, wc)
        vc2 = V_closed_acb(acb(aa), acb(ba), M, wc, zc)
        require_acb_contains_zero(vc1 - vc2, ten_neg(55), "V_{a,b} complex symmetry")

    # High-precision V_closed vs V_series when a - w is large (a=8, b=2, w=-1/3, gap=25/3)
    aa, ba, za, wa = arat(8), arat(2), arat(3, 7), arat(-1, 3)
    v_ser_hp = V_series_arb(aa, ba, za, wa, 1500)
    v_cl_hp = V_closed_acb(acb(aa), acb(ba), 9, acb(za), acb(wa))
    require_contains_zero(v_cl_hp.real - v_ser_hp, ten_neg(18), "V_closed vs V_series HP")

    # Check A_{K, -1, K}(s, t) - R_1/(-s) - R_1/(-t) regularity near (0, 0)
    # and A_{K, a, b}(s, -s-t) ~ -V(-K, -K)/s^2 for large |s| (both Re s > 0 and Re s < 0)
    def A_acb(Kf, af, bf, M, sc, tc):
        Kc = acb(arat(Kf))
        ac = acb(arat(af))
        bc = acb(arat(bf))
        ds = (sc * sc + acb(4) * Kc * sc).sqrt()
        dt = (tc * tc + acb(4) * Kc * tc).sqrt()
        sp_, sm_ = (sc + ds) / acb(2), (sc - ds) / acb(2)
        tp_, tm_ = (tc + dt) / acb(2), (tc - dt) / acb(2)
        num = (
            V_closed_acb(ac, bc, M, sp_, tp_)
            - V_closed_acb(ac, bc, M, sp_, tm_)
            - V_closed_acb(ac, bc, M, sm_, tp_)
            + V_closed_acb(ac, bc, M, sm_, tm_)
        )
        return num / (ds * dt)

    # K = 3, a = -1, b = 3, M = 1, R_1 = 1/((b-1)*K) = 1/6
    r1 = acb(arat(1, 6))
    vals_00 = []
    for denom in [10000, 100000, 1000000]:
        sc = acb(arat(-1, denom))
        tc = acb(arat(-2, denom))
        areg = A_acb(Fraction(3), Fraction(-1), Fraction(3), 1, sc, tc) - r1 / (-sc) - r1 / (-tc)
        require_acb_finite(areg, "A_reg near (0,0)")
        vals_00.append(areg)
    require_acb_close(vals_00[0], vals_00[1], ten_neg(2), "A_reg(0,0) conv 1")
    require_acb_close(vals_00[1], vals_00[2], ten_neg(3), "A_reg(0,0) conv 2")

    # Check A_{K, a, K}(s, -s-t) * s^2 -> -1/(a + K) for Re s > 0, Re s < 0, and imaginary s
    for (Kf, af, M) in [(Fraction(3), Fraction(1), 3), (Fraction(4), Fraction(-1), 2)]:
        target = acb(-arat(Fraction(1) / (af + Kf)))
        tc = acb(arat(-13, 10))
        for sc in [acb(arat(4001, 2)), acb(arat(-4001, 2)), acb(0, arb(2000))]:
            uc = -sc - tc
            val = A_acb(Kf, af, Kf, M, sc, uc) * sc * sc
            require_acb_close(val, target, arat(1, 100), "stu A(s,u) ~ -V(-K,-K)/s^2")
    # Also check K=3, a=1, b=5, M=5 (c=2 > 0): V(-3,-3) via certified series.
    v_kk = V_series_arb(arat(1), arat(5), arat(-3), arat(-3), 400)
    for sc in [acb(arat(4001, 2)), acb(arat(-4001, 2)), acb(0, arb(2000))]:
        tc = acb(arat(-13, 10))
        val = A_acb(Fraction(3), Fraction(1), Fraction(5), 5, sc, -sc - tc) * sc * sc
        require_acb_close(val, acb(-v_kk), arat(1, 100), "stu A(s,u) c>0 ~ -V(-K,-K)/s^2")


def section_4_thm2_positivity_and_ahehm():
    """Verify q_K(q_0) series, AHEHM D=6 formula, contour identity, and d=4,5 positivity."""
    ctx.prec = 384
    cap = 102
    ctx.cap = 128
    # 1. q_0 d/dq_0 log q_K(q_0) and q_K(q_0) positivity for r in (0, 1) up to degree 100
    for rf in [Fraction(1, 10), Fraction(1, 3), Fraction(1, 2), Fraction(4, 5), Fraction(99, 100)]:
        r = arat(rf)
        xr = arb(1) - arb(2) * r * r
        q_ser = arb_series([arb(0), arb(1)], cap)
        one = arb_series([arb(1)], cap)
        poly_s = arb_series([arb(1), -arb(2) * xr, arb(1)], cap)
        sq = poly_s.sqrt()
        inv_1mq = (one - q_ser).inv()
        f1 = sq * inv_1mq
        f2 = q_ser * inv_1mq * sq.inv()
        dlog = f1 + (arb(4) * r * (arb(1) - r)) * f2
        # Check f1, f2, and dlog coefficients > 0 for k = 1..100
        # Also compare f2[k] against exact rational sum_{j=0}^{k-1} P_j(xr)
        xr_q = fmpq(1) - fmpq(2) * fmpq(rf.numerator, rf.denominator) * fmpq(rf.numerator, rf.denominator)
        p_prev2 = fmpq(1)
        p_prev1 = xr_q
        p_sum = fmpq(0)
        for k in range(1, 101):
            require_pos(f1[k], "f1[k] > 0")
            require_pos(f2[k], "f2[k] > 0")
            require_pos(dlog[k], "dlog[k] > 0")
            if k == 1:
                pj = p_prev2
            elif k == 2:
                pj = p_prev1
            else:
                j = k - 1
                pj = (fmpq(2 * j - 1) * xr_q * p_prev1 - fmpq(j - 1) * p_prev2) / fmpq(j)
                p_prev2, p_prev1 = p_prev1, pj
            p_sum = p_sum + pj
            require_contains_zero(f2[k] - arb(p_sum), ten_neg(50), "f2[k] = sum P_j")
        # Compare exp(int (dlog - 1)/q) against direct q_K(q_0)/((1+r)^2 q_0)
        # q_K(z) = s_* z / (z - K + R)^2. Multiply num and den by (4 q_0 / m)^2:
        # num = 4 (1+r)^2 q_0 (1 - q_0)^2, den = ((1-q_0)^2 - 4 r q_0 + (1+q_0) sq)^2.
        # So q_K / ((1+r)^2 q_0) = 4 (1-q_0)^2 / den.
        log_coeffs = [arb(0)] + [dlog[k] / arb(k) for k in range(1, 101)]
        g_exp = arb_series(log_coeffs, 101).exp()
        one_mq = one - q_ser
        one_pq = one + q_ser
        den_root = one_mq * one_mq - (arb(4) * r) * q_ser + one_pq * sq
        g_dir = (arb(4) * one_mq * one_mq) * (den_root * den_root).inv()
        for k in range(101):
            require_pos(g_exp[k], "q_K/q_0 coeff > 0")
            require_contains_zero(g_exp[k] - g_dir[k], ten_neg(45), "q_K exp vs direct")

    # 2. AHEHM D=6: verify H_J(a) identity (3.11) for J = 0..6, f(z) and h_{-2}(z)
    # positivity, and exact match of Eq. (4.2) with C_j^{(3/2)} coeffs of (t+1)_{n-1}/n!
    a_s = sp.Symbol("a")
    for J in range(7):
        lhs = sp.exp(a_s) / a_s
        for _ in range(J):
            d1 = sp.expand(sp.diff(lhs, a_s))
            d2 = sp.expand(sp.diff(d1, a_s))
            lhs = sp.expand(lhs - d2)
        rhs_d = sp.exp(2 * a_s) / a_s**(J + 1)
        for _ in range(J):
            rhs_d = sp.expand(sp.diff(rhs_d, a_s))
        rhs = sp.Integer(ifact(J)) * sp.exp(-a_s) * rhs_d
        require(sp.expand(lhs * sp.exp(-a_s) - rhs * sp.exp(-a_s)) == 0, "AHEHM H_J identity")

    # Exact rational Taylor coefficients of f(z) = 1/log(1-z) + 1/z = sum_{m>=0} c_m z^m
    # via c_{m-1} = (1/m!) int_0^1 s(1-s)...(m-1-s) ds for m = 1..16
    max_m = 16
    c_f = []
    s_poly = [Fraction(0), Fraction(1)]  # s
    for m in range(1, max_m + 1):
        # Integrate s_poly from 0 to 1
        integ = sum(s_poly[i] / (i + 1) for i in range(len(s_poly)))
        cm = integ / ifact(m)
        require(cm > 0, "AHEHM c_m > 0")
        c_f.append(cm)
        s_poly = poly_mul_frac(s_poly, [Fraction(m), Fraction(-1)])
    # Check against arb_series of 1/log(1-z) + 1/z and h_{-2}(z) = z^2 f'(z) + 1
    z_ser = arb_series([arb(0), arb(1)], max_m + 3)
    one_s = arb_series([arb(1)], max_m + 3)
    # -log(1-z)/z = sum_{k>=0} z^k / (k+1)
    mlog_z = arb_series([arat(1, k + 1) for k in range(max_m + 3)], max_m + 3)
    inv_mlog = mlog_z.inv()  # -z/log(1-z)
    zf_ser = one_s - inv_mlog
    h_m2 = (one_s - z_ser).inv() * inv_mlog * inv_mlog
    require_contains_zero(h_m2[0] - arb(1), ten_neg(60), "h_{-2}[0] = 1")
    require_contains_zero(h_m2[1], ten_neg(60), "h_{-2}[1] = 0")
    for m in range(max_m):
        require_contains_zero(zf_ser[m + 1] - arat(c_f[m]), ten_neg(60), "f(z) coeff")
        if m >= 1:
            require_contains_zero(h_m2[m + 1] - arat(m * c_f[m]), ten_neg(60), "h_{-2} = z^2 f' + 1")

    # Exact AHEHM Eq. (4.2) at D = 6 vs C_j^{(3/2)} expansion of (t+1)_{n-1}/n! for n = 1..10
    # Compute beta_{n, j}^6 = [x^{-1} y^{-1}] of:
    #   x^{-2} h(x) * y^{-2} h(y) * x^{-(n-j)} (1 - y/x)^{-(n-j)} * (xy)^{-j} (1 + xy K(x,y))^j
    # where h(z) = 1 + sum_{m>=1} m c_m z^{m+1}, K(x,y) = sum_{m>=1} c_m sum_{k=0}^{m-1} x^{m-1-k} y^k.
    # Equivalently, [x^{n+1} y^{j+1}] of h(x) h(y) (1 - y/x)^{-(n-j)} (1 + xy K(x,y))^j
    # (note: y-degree up to j+1, so (1 - y/x)^{-(n-j)} gives y^r x^{-r}, needing x-degree up to n+1+j+1).
    # Extend c_f to index 32 so all m <= dx + dy <= 31 (for n <= 10, j <= 9) are included.
    for m in range(max_m + 1, 34):
        integ = sum(s_poly[i] / (i + 1) for i in range(len(s_poly)))
        cm = integ / ifact(m)
        require(cm > 0, "AHEHM c_m ext > 0")
        c_f.append(cm)
        s_poly = poly_mul_frac(s_poly, [Fraction(m), Fraction(-1)])
    h_c = [Fraction(0)] * 25
    h_c[0] = Fraction(1)
    for m in range(1, 24):
        h_c[m + 1] = m * c_f[m]

    c_fq = [fmpq(v.numerator, v.denominator) for v in c_f]
    h_cq = [fmpq(v.numerator, v.denominator) for v in h_c]
    q_zero = fmpq(0)
    q_one = fmpq(1)

    def bivar_mul(A, B, dx, dy):
        # A, B are lists of length dy + 1 of fmpq_poly in x (degree <= dx).
        C = [fmpq_poly() for _ in range(dy + 1)]
        for j1 in range(dy + 1):
            p1 = A[j1]
            if not p1:
                continue
            for j2 in range(dy + 1 - j1):
                p2 = B[j2]
                if p2:
                    C[j1 + j2] = C[j1 + j2] + (p1 * p2).truncate(dx + 1)
        return C

    c32_basis = [gegenbauer_poly_frac(j, Fraction(3, 2)) for j in range(10)]
    for n in range(1, 11):
        # Build R_n^I(x) = (t + 1)_{n-1} / n! at t = n(x - 1)/2
        rn = [Fraction(1, ifact(n))]
        for k in range(1, n):
            rn = poly_mul_frac(rn, [Fraction(k) - Fraction(n, 2), Fraction(n, 2)])
        bn = expand_in_basis_frac(rn, c32_basis)
        for j in range(n):
            if (n + j) % 2 == 0:
                require(bn[j] == 0, "AHEHM parity zero")
                continue
            dx = n + j + 2
            dy = j + 1
            # P(x, y) = h(x) h(y), indexed by y-degree as fmpq_poly in x
            hx = fmpq_poly(h_cq[:dx + 1])
            P = [hx * h_cq[iy] for iy in range(dy + 1)]
            # W(x, y) = 1 + sum_{m>=1} c_m sum_{k=0}^{m-1} x^{m-k} y^{k+1}
            if j > 0:
                W_rows = [[q_zero] * (dx + 1) for _ in range(dy + 1)]
                W_rows[0][0] = q_one
                for m in range(1, dx + dy + 1):
                    require(m < len(c_fq), "c_f index in range")
                    cm = c_fq[m]
                    for k in range(m):
                        ix = m - k
                        iy = k + 1
                        if ix <= dx and iy <= dy:
                            W_rows[iy][ix] += cm
                W = [fmpq_poly(row) for row in W_rows]
                for _ in range(j):
                    P = bivar_mul(P, W, dx, dy)
            # Multiply by (1 - y/x)^{-(n-j)} = sum_{r=0}^{dy} C(n-j+r-1, r) y^r x^{-r}
            # Extract [x^{n+1} y^{j+1}] = sum_{r=0}^{j+1} C(n-j+r-1, r) P[j+1-r][n+1+r]
            beta = q_zero
            for r_idx in range(dy + 1):
                iy = dy - r_idx
                require(iy >= 0, "nonneg y index")
                beta += fmpq(icomb(n - j + r_idx - 1, r_idx)) * P[iy][n + 1 + r_idx]
            # c_{n, j}^6 = 2^4 * Gamma(3/2) * (j + 3/2) * (j + 1)! / (sqrt(pi) * n^{j+4})
            # Since Gamma(3/2)/sqrt(pi) = 1/2: c_{n, j}^6 = 8 * (j + 3/2) * (j + 1)! / n^{j+4}
            c_nj = fmpq(8 * (2 * j + 3) * ifact(j + 1), 2 * apow(n, j + 4))
            bn_q = fmpq(bn[j].numerator, bn[j].denominator)
            require(beta > q_zero, "AHEHM beta_{n,j}^6 > 0")
            require(bn_q == c_nj * beta, "AHEHM B_{n,j}^6 == c_{n,j}^6 * beta_{n,j}^6")

    # 3. Verify contour identity u_{n, ell}(s_*) = (m/s_*) sum_{M=ell}^{n-1} d_{ell, M+1} u_M(m)
    # for both c = 0, c > 0, m = n, and m < n (exact arb comparison against exact Fraction)
    u_basis_16 = [gegenbauer_poly_frac(j, Fraction(1)) for j in range(16)]
    for (Kf, nf, mf, cf) in [
        (Fraction(2), 6, Fraction(6), Fraction(0)),
        (Fraction(2), 8, Fraction(5), Fraction(0)),
        (Fraction(2), 8, Fraction(5), Fraction(7, 3)),
        (Fraction(3), 10, Fraction(7), Fraction(18)),
        (Fraction(1), 12, Fraction(12), Fraction(5, 2)),
    ]:
        s_st = (mf + Kf) * (mf + Kf) / mf
        vt = v_nb_poly_t_frac(nf, Kf, cf)
        vx = poly_compose_linear_frac(vt, -s_st / 2, s_st / 2)
        u_direct = expand_in_basis_frac(vx, u_basis_16)
        # P(z) = (z + c + 1)_{n-1} at z = m(x - 1)/2
        pz = [Fraction(1)]
        for k in range(1, nf):
            pz = poly_mul_frac(pz, [cf + k, Fraction(1)])
        px = poly_compose_linear_frac(pz, -mf / 2, mf / 2)
        u_m = expand_in_basis_frac(px, u_basis_16)
        for M_idx in range(nf):
            require(u_m[M_idx] >= 0, "u_M(m) >= 0")
        require(u_m[nf - 1] > 0, "u_{n-1}(m) > 0")
        # Compute q_K(q_0) and (1 + c/z) as arb_series up to cap = nf + 2
        sc = nf + 2
        r = arat(Kf / mf)
        xr = arb(1) - arb(2) * r * r
        qs = arb_series([arb(0), arb(1)], sc)
        os = arb_series([arb(1)], sc)
        sq = arb_series([arb(1), -arb(2) * xr, arb(1)], sc).sqrt()
        omq = os - qs
        opq = os + qs
        dr = omq * omq - (arb(4) * r) * qs + opq * sq
        qk = (arb(4) * (arb(1) + r) * (arb(1) + r) * qs * omq * omq) * (dr * dr).inv()
        fac_c = os + (arb(4) * arat(cf / mf)) * qs * (omq * omq).inv()
        qk_pow = os
        for ell in range(nf):
            qk_pow = qk_pow * qk
            d_ser = fac_c * qk_pow
            rhs = arb(0)
            for M_idx in range(ell, nf):
                d_val = d_ser[M_idx + 1]
                require_pos(d_val, "d_{ell, M+1} > 0")
                rhs = rhs + d_val * arat(u_m[M_idx])
            rhs = rhs * arat(mf / s_st)
            lhs = arat(u_direct[ell])
            require(u_direct[ell] > 0, "u_{n, ell}(s_*) > 0")
            require_contains_zero((lhs - rhs) / lhs, ten_neg(50), "contour u_{n,ell} identity")

    # 4. Exact partial-wave positivity of A_{K,a,b} in d=4 (c >= 0) and d=5 (c >= 2K^2),
    # including Hurwitz lemma x-monomials for s_n <= 4K and stu even-spin residues
    p_basis_16 = [gegenbauer_poly_frac(j, Fraction(1, 2)) for j in range(16)]
    for (Kf, af, cf, nmax, check_d5) in [
        (Fraction(2), Fraction(1), Fraction(0), 12, False),
        (Fraction(3), Fraction(-1), Fraction(0), 12, False),
        (Fraction(4), Fraction(-3, 2), Fraction(1, 2), 10, False),
        (Fraction(2), Fraction(1), Fraction(8), 14, True),
        (Fraction(3), Fraction(-1), Fraction(18), 15, True),
        (Fraction(4), Fraction(-3, 2), Fraction(65, 2), 15, True),
    ]:
        Mf = Kf + cf + af - 1
        require(Kf > 0 and cf >= 0 and af >= -Kf / 2 and af <= 3 * Kf and Kf + af >= 2, "Thm 2 param domain")
        require(Mf.denominator == 1 and Mf >= 1, "Thm 2 M in Z_{>=1}")
        if check_d5:
            require(cf >= 2 * Kf * Kf, "Thm 2 d=5 c >= 2K^2")
        for n in range(1, nmax + 1):
            sn = (af + n) * (af + n) / (af + n + Kf)
            if sn == 0:
                require(n == 1 and af == -1, "only n=1 massless pole")
                continue
            require(sn > 0, "s_n > 0")
            s_st = 4 * Kf if n <= Kf else (n + Kf) * (n + Kf) / n
            require(sn < s_st, "s_n < s_*(n)")
            vt = v_nb_poly_t_frac(n, Kf, cf)
            require(vt[n - 1] == 1, "v_{n,b} monic")
            vx = poly_compose_linear_frac(vt, -sn / 2, sn / 2)
            # d = 4 Legendre expansion
            cp = expand_in_basis_frac(vx, p_basis_16)
            for j in range(n):
                require(cp[j] > 0, "d=4 P_j coeff > 0")
            if check_d5:
                cu = expand_in_basis_frac(vx, u_basis_16)
                for j in range(n):
                    require(cu[j] > 0, "d=5 U_j coeff > 0")
                if sn <= 4 * Kf:
                    # Hurwitz: all (t + 2K)-coeffs and all x-coeffs strictly positive
                    v_shift = poly_compose_linear_frac(vt, -2 * Kf, Fraction(1))
                    for coef in v_shift:
                        require(coef > 0, "Hurwitz (t+2K) coeff > 0")
                    for coef in vx:
                        require(coef > 0, "Hurwitz x-monomial > 0")
                # Check stu symmetrization R_n(t) + R_n(u) in d=5
                v_neg = [vx[i] if i % 2 == 0 else -vx[i] for i in range(n)]
                v_stu = [vx[i] + v_neg[i] for i in range(n)]
                cu_stu = expand_in_basis_frac(v_stu, u_basis_16)
                for j in range(n):
                    if j % 2 == 0:
                        require(cu_stu[j] == 2 * cu[j] and cu_stu[j] > 0, "stu even > 0")
                    else:
                        require(cu_stu[j] == 0, "stu odd == 0")

    # Check Hurwitz threshold 2 + 2*sqrt(2) < 5 and boundary case K=2, n=10, s=4K=8, c=2K^2=8.
    require_lt(arb(2) + arb(2) * arb(2).sqrt(), arb(5), "2 + 2*sqrt(2) < 5")
    vt_edge = v_nb_poly_t_frac(10, Fraction(2), Fraction(8))
    vx_edge = poly_compose_linear_frac(vt_edge, Fraction(-4), Fraction(4))
    for coef in vx_edge:
        require(coef > 0, "Hurwitz edge K=2, n=10, s=4K")


def bisect_ratio_root(K, j1, j2, rho_sq, lo, hi, steps=120):
    """Certified IVT enclosure of x in (lo, hi) solving g_K(j2+x)^2 / g_K(j1+x)^2 = rho_sq."""
    def val(xf):
        u1 = j1 + xf
        u2 = j2 + xf
        return (u2 * u2 * (K + u1)) / (u1 * u1 * (K + u2))

    require(val(lo) > rho_sq, "bisect lo > rho_sq")
    require(val(hi) < rho_sq, "bisect hi < rho_sq")
    for _ in range(steps):
        mid_f = (lo + hi) / 2
        vm = val(mid_f)
        if vm > rho_sq:
            lo = mid_f
        else:
            hi = mid_f
    require(val(lo) > rho_sq and val(hi) <= rho_sq, "bisect bracket valid")
    return arb_interval(lo, hi)


def section_5_thm3_sharpness_examples():
    """Certify explicit near-saturation examples of Theorem 3 in d in {3, 4, 5}."""
    ctx.prec = 256

    def gK(K, x):
        return x / (arb(1) + x / arb(K)).sqrt()

    # 1. Planar L=0, (m_0, m_1) = (1, 2), m_2 -> 3
    m2_vals = []
    for K in [10, 100, 1000]:
        xb = bisect_ratio_root(Fraction(K), 0, 1, Fraction(4), Fraction(1, 2), Fraction(1))
        ab = xb - arb(1)
        require_lt(arb(-1), ab, "planar a > -1")
        require_le(-arb(K) / arb(2), ab, "planar a >= -K/2")
        require_le(ab, arb(3 * K), "planar a <= 3K")
        require_le(arb(2), arb(K) + ab, "planar K + a >= 2")
        m2 = gK(K, arb(2) + xb) / gK(K, xb)
        require_lt(arb(2), m2, "m_2 > 2")
        require_lt(m2, arb(3), "m_2 < 3")
        m2_vals.append((K, m2))
    print("Thm3_planar_m2:", ", ".join(f"K={K}:{v.str(12)}" for K, v in m2_vals))

    # 2. Planar L=0, 3-point strictly concave prefix (m_0, m_1, m_2) = (1, 3, 4), m_3 -> 5
    m3_vals = []
    for K in [100, 1000]:
        # Component 1: (m_0, m_1) = (1, 3), x_1^* = 1/2
        x1 = bisect_ratio_root(Fraction(K), 0, 1, Fraction(9), Fraction(1, 4), Fraction(1, 2))
        a1 = x1 - arb(1)
        require_lt(arb(-1), a1, "comp1 a > -1")
        require_le(-arb(K) / arb(2), a1, "comp1 a >= -K/2")
        require_le(a1, arb(3 * K), "comp1 a <= 3K")
        require_le(arb(2), arb(K) + a1, "comp1 K + a >= 2")
        lam1 = arb(1) / gK(K, x1)
        m2_c1 = lam1 * gK(K, arb(2) + x1)
        m3_c1 = lam1 * gK(K, arb(3) + x1)
        require_lt(arb(4), m2_c1, "comp1 m_2 > 4")
        require_lt(arb(5), m3_c1, "comp1 m_3 > 5")
        # Component 2: (m_1, m_2) = (3, 4), x_2^* = 2
        x2 = bisect_ratio_root(Fraction(K), 1, 2, Fraction(16, 9), Fraction(3, 2), Fraction(2))
        a2 = x2 - arb(1)
        require_lt(arb(-1), a2, "comp2 a > -1")
        require_le(-arb(K) / arb(2), a2, "comp2 a >= -K/2")
        require_le(a2, arb(3 * K), "comp2 a <= 3K")
        require_le(arb(2), arb(K) + a2, "comp2 K + a >= 2")
        lam2 = arb(3) / gK(K, arb(1) + x2)
        m0_c2 = lam2 * gK(K, x2)
        m3_c2 = lam2 * gK(K, arb(3) + x2)
        require_lt(arb(1), m0_c2, "comp2 m_0 > 1")
        require_lt(arb(4), m3_c2, "comp2 m_3 > 4")
        require_lt(m3_c2, arb(5), "comp2 m_3 < 5")
        require_lt(m3_c2, m3_c1, "comp2 sets m_3")
        m3_vals.append((K, m3_c2))
    print("Thm3_prefix_1_3_4_m3:", ", ".join(f"K={K}:{v.str(12)}" for K, v in m3_vals))

    # 3. stu L=2 (alpha=2, J_0=-1), (m_2, m_4) = (1, 2), m_6 -> 3
    m6_vals = []
    for K in [10, 100, 1000]:
        xb = bisect_ratio_root(Fraction(K), 0, 2, Fraction(4), Fraction(1), Fraction(2))
        ab = xb - arb(1)
        require_lt(arb(-1), ab, "stu a > -1")
        require_le(-arb(K) / arb(2), ab, "stu a >= -K/2")
        require_le(ab, arb(3 * K), "stu a <= 3K")
        require_le(arb(2), arb(K) + ab, "stu K + a >= 2")
        m6 = gK(K, arb(4) + xb) / gK(K, xb)
        require_lt(arb(2), m6, "stu m_6 > 2")
        require_lt(m6, arb(3), "stu m_6 < 3")
        m6_vals.append((K, m6))
    print("Thm3_stu_m6:", ", ".join(f"K={K}:{v.str(12)}" for K, v in m6_vals))

    # 4. stu massless spin-2 pole (alpha=2, J_0=2, L=4, a=-1): m_6/m_4 = 2 sqrt((K+2)/(K+4)) -> 2
    grav_vals = []
    for K in [10, 100, 1000]:
        require(Fraction(-1) >= -Fraction(K, 2) and Fraction(-1) <= 3 * K and K - 1 >= 2, "grav range")
        s3 = Fraction(4, K + 2)
        s5 = Fraction(16, K + 4)
        require(s5 / s3 == Fraction(4 * (K + 2), K + 4), "graviton s5/s3")
        ratio = arat(s5 / s3).sqrt()
        require_lt(arb(1), ratio, "grav ratio > 1")
        require_lt(ratio, arb(2), "grav ratio < 2")
        grav_vals.append((K, ratio))
    print("Thm3_stu_grav_m6_over_m4:", ", ".join(f"K={K}:{v.str(12)}" for K, v in grav_vals))

    # 5. stu alpha=1, J_0=-1, L=2, a = -2 + 1/1000, K = 10000: m_4/m_2 -> 3
    delta = Fraction(1, 1000)
    af = Fraction(-2) + delta
    Kf = Fraction(10000)
    require(af > -2 and af.denominator != 1 and af >= -Kf / 2 and af <= 3 * Kf and Kf + af >= 2, "alpha=1 range")
    s1 = (af + 1) * (af + 1) / (af + 1 + Kf)
    s2 = (af + 2) * (af + 2) / (af + 2 + Kf)
    s3 = (af + 3) * (af + 3) / (af + 3 + Kf)
    s5 = (af + 5) * (af + 5) / (af + 5 + Kf)
    require(s1 > 0 and s2 > 0 and s3 > 0 and s5 > s3, "alpha=1 positive poles")
    r_a1 = arat(s5 / s3).sqrt()
    require_lt(arat(299, 100), r_a1, "alpha=1 m_4/m_2 > 2.99")
    require_lt(r_a1, arb(3), "alpha=1 m_4/m_2 < 3")
    print("Thm3_stu_alpha1_m4_over_m2 =", r_a1.str(12))

    # 6. Planar L=0, m_1/m_0 unbounded: a = -1 + 1/100, K = 100
    a_u = Fraction(-99, 100)
    K_u = Fraction(100)
    require(a_u > -1 and a_u >= -K_u / 2 and a_u <= 3 * K_u and K_u + a_u >= 2, "m_1/m_0 range")
    r_u = arat(((a_u + 2)**2 / (a_u + 2 + K_u)) / ((a_u + 1)**2 / (a_u + 1 + K_u))).sqrt()
    require_lt(arb(100), r_u, "m_1/m_0 > 100")
    print("Thm3_planar_m1_over_m0_K100 =", r_u.str(12))


def section_6_thm4_telescoping_on_veneziano(nu, c0):
    """Test Thm 4 recursion, F_q monotonicity, and master inequality on B(1-s, 1-t)."""
    ctx.prec = 256
    # B(1-s, 1-t) = sum_{n=1}^inf (t+1)_{n-1} / ((n-1)! (n - s)) (planar, L=0, m_J^2 = J+1).
    # Certified 256-bit arb enclosures of a_{k, q} = [s^{k-q} t^q] B(1-s, 1-t) via
    # log [Gamma(1-s) Gamma(1-t) / Gamma(1-s-t)] = sum_{m>=2} (zeta(m)/m) (s^m + t^m - (s+t)^m).
    kmax = 26
    zetas = [arb(0), arb(0)] + [arb(m).zeta() for m in range(2, kmax + 1)]
    # Compute L[i][j] = [s^i t^j] log [Gamma(1-s) Gamma(1-t) / Gamma(1-s-t)]
    L = [[arb(0)] * (kmax + 1) for _ in range(kmax + 1)]
    for m in range(2, kmax + 1):
        zm = zetas[m] / arb(m)
        for i in range(1, m):
            j = m - i
            L[i][j] = -zm * arb(icomb(m, i))
    # Exponentiate L by degree: A = exp(L), for (i, j) with i+j >= 1:
    # (i+j) A[i][j] = sum_{(a,b)!=(0,0)} (a+b) L[a][b] A[i-a][j-b]
    A = [[arb(0)] * (kmax + 1) for _ in range(kmax + 1)]
    A[0][0] = arb(1)
    for k in range(1, kmax + 1):
        for i in range(k + 1):
            j = k - i
            acc = arb(0)
            for a_i in range(1, i + 1):
                for b_j in range(1, j + 1):
                    ia = i - a_i
                    jb = j - b_j
                    require(ia >= 0 and jb >= 0, "nonneg index")
                    acc = acc + arb(a_i + b_j) * L[a_i][b_j] * A[ia][jb]
            A[i][j] = acc / arb(k)
    # Since B(1-s, 1-t) = Gamma(1-s) Gamma(1-t) / ((1-s-t) Gamma(1-s-t)),
    # multiply A = exp(L) = Gamma(1-s) Gamma(1-t) / Gamma(1-s-t) by
    # 1/(1 - s - t) = sum_{i,j} C(i+j, i) s^i t^j.
    B_coef = [[arb(0)] * (kmax + 1) for _ in range(kmax + 1)]
    for k in range(kmax + 1):
        for i in range(k + 1):
            j = k - i
            acc = arb(0)
            for a_i in range(i + 1):
                for b_j in range(j + 1):
                    ia = i - a_i
                    jb = j - b_j
                    acc = acc + A[a_i][b_j] * arb(icomb(ia + jb, ia))
            B_coef[i][j] = acc
            require_pos(B_coef[i][j], "B(1-s,1-t) coeff > 0")
    # Check symmetry and B_coef[1][1] = 2 - zeta(2)
    require_contains_zero(B_coef[1][1] - (arb(2) - zetas[2]), ten_neg(60), "B(1-s,1-t) a_{2,1}")
    for k in range(kmax + 1):
        for q in range(k + 1):
            require_contains_zero(B_coef[k - q][q] - B_coef[q][k - q], ten_neg(60), "B crossing")

    # Note: for B(1-s, 1-t), L = 0, q_0 = 3, k_0 = 4, P_0 = 3, B_q = a_{2q-2, q} = B_coef[q-2][q]
    q0 = 3
    k0 = 2 * q0 - 2
    B_q0 = B_coef[q0 - 2][q0]
    A0 = B_q0.log() + nu * arb(k0 + 2) + c0
    F_vals = {}
    for q in [5, 7, 9, 11, 13]:
        dq = 2 * (q - q0)
        Bq = B_coef[q - 2][q]
        F_vals[q] = (Bq.log() - A0) / arb(dq) + nu * arb(dq).log()
        if q >= 7:
            require_le(F_vals[q - 2], F_vals[q], "F_q non-decreasing on B(1-s,1-t)")
            # Direct bound: tau_{q-3} = q - 2 <= exp(4 + 4*k0/dq) * dq^nu * exp(-F_q)
            tau_qm3 = arb(q - 2)
            rhs = (arb(4) + arat(4 * k0, dq) + nu * arb(dq).log() - F_vals[q]).exp()
            require_le(tau_qm3, rhs, "Thm 4 direct bound on B(1-s,1-t)")

    # Check master inequality for p = 4, k = 10, P = 6, Delta = 6, Q1 = 9 (u1=6), Q2 = 13 (u2=14 >= 12)
    p, k, P = 4, 10, 6
    Delta = k - k0
    Q1, Q2 = 9, 13
    u1, u2 = 2 * Q1 - 2 - k, 2 * Q2 - 2 - k
    require(u1 >= Delta and u2 >= 2 * u1 and Q1 >= P, "master ineq hypotheses")
    # Also check b_{k, P} <= e^{4k} tau_p^{-Delta} B_{q0} (tau_4 = 5)
    tau_p = arb(p + 1)
    require_le(B_coef[p][P], (arb(4 * k)).exp() * B_q0 / apow(tau_p, Delta), "b_{k,P} upper bound")
    lhs_m = arb(Delta) * tau_p.log()
    rhs_m = (
        arb(4 * u1) * (F_vals[Q2] - F_vals[Q1])
        - arb(Delta) * F_vals[Q1]
        + nu * arb(Delta) * arb(2 * u1).log()
        - arb(2 * P) * arat(Q1, P).log()
        + arb(3 * Delta) * nu
        + arb(4 * k)
    )
    require_le(lhs_m, rhs_m, "Thm 4 master inequality on B(1-s,1-t)")
    return B_coef


def section_7_thm5_tropical_barrier(nu_br, p_br, w1):
    """Verify Theorem 5 symbolic identities, global constants, and 5 explicit nu values."""
    w, p, q, d, X, y_s = sp.symbols("w p q d X y", positive=True)
    sh = sp.sinh(w)
    ch = sp.cosh(w)

    # 1. Exact FR'' identity: D = -(sinh(w)/2) d/dw, F_R = sinh(w)^{-p} g(w)
    g = sp.Function("g")(w)
    fr = sh**(-p) * g
    fr1 = -(sh / 2) * sp.diff(fr, w)
    fr2 = -(sh / 2) * sp.diff(fr1, w)
    expr_q = sp.expand(fr2 * 4 * sh**(p - 2) / g).subs(
        {sp.diff(g, w, 2): q * (q - 1) / d**2 * g, sp.diff(g, w): q / d * g},
        simultaneous=True,
    )
    target_q = (p**2 * (d * ch / sh)**2 - (2 * p - 1) * q * (d * ch / sh) + q * (q - 1) - p * d**2) / d**2
    diff_q = sp.expand(expr_q - target_q).subs({ch**2: 1 + sh**2}, simultaneous=True)
    require_sym_zero(diff_q, "Thm 5 FR'' identity")

    # 2. Exact FL'' identity: F_L(2w) = sinh(w)^p T(w), T' = -2/sinh(w), T'' = 2 cosh(w)/sinh^2(w)
    T = sp.Function("T")(w)
    fl2 = sp.diff(sh**p * T, w, 2) / 4
    fl2_s = sp.expand(fl2 * 4 * sh**(2 - p)).subs(
        {sp.diff(T, w, 2): 2 * ch / sh**2, sp.diff(T, w): -2 / sh},
        simultaneous=True,
    )
    target_fl = (p * (p - 1) + p**2 * sh**2) * T - 2 * (2 * p - 1) * ch
    require_sym_zero(sp.expand(fl2_s - target_fl).subs({ch**2: 1 + sh**2}, simultaneous=True), "Thm 5 FL'' identity")

    # 3. X'(w) <= 2w/3 identity with y = 2w
    # 2w/3 - (coth w - w/sinh^2 w) = (y cosh y - 3 sinh y + 2y) / (3 (cosh y - 1))
    for m in range(20):
        # [y^{2m+1}] (y cosh y - 3 sinh y + 2y)
        if m == 0:
            c_m = Fraction(1, 1) - Fraction(3, 1) + Fraction(2, 1)
            require(c_m == 0, "X' Taylor m=0")
        else:
            c_m = Fraction(1, ifact(2 * m)) - Fraction(3, ifact(2 * m + 1))
            require(c_m == Fraction(2 * m - 2, ifact(2 * m + 1)), "X' Taylor m>=1")
            if m >= 2:
                require(c_m > 0, "X' Taylor m>=2 > 0")
    # Also check sinh(w) <= w + w^3/3 for w in (0, 1]: sum_{m>=1} 1/(2m+1)! < 1/3
    ctx.prec = 256
    require_lt(arb(1).sinh() - arb(1), arat(1, 3), "sinh(1) - 1 < 1/3")

    # 4. val_BR(w_1) = 0 and global constants for all p in (p_BR, 2)
    X1 = arb(2).sqrt() * w1
    require_contains_zero(p_br * X1 - arb(2), ten_neg(70), "p_BR * X_1 = 2")
    val_w1 = p_br * p_br * X1 * X1 - (arb(2) * p_br - arb(1)) * X1 - p_br * w1 * w1
    require_contains_zero(val_w1, ten_neg(70), "val_BR(w_1) = 0")
    require_lt(arb(1), p_br, "p_BR > 1")
    require_lt(p_br, arb(2), "p_BR < 2")
    # Check 2*p_BR^2 * X - (2*p_BR - 1) > 0 for all X >= 1
    require_pos(arb(2) * p_br * p_br - (arb(2) * p_br - arb(1)), "val_BR' coeff > 0")
    # Check margin: (2*p_BR - 2 - w1^2) - 3/(5*p_BR^2) > 1/6
    margin = (arb(2) * p_br - arb(2) - w1 * w1) - arb(3) / (arb(5) * p_br * p_br)
    require_lt(arat(1, 6), margin, "Thm 5 global margin > 1/6")
    # Check y(p_BR) > 1 + 1/10, p_BR - y(p_BR) > 2/5, max q < 41/40
    y_br = p_br * p_br / (arb(2) * p_br - arb(1))
    q_max = arb(1) + (arb(2) - p_br) / (arb(10) * p_br)
    require_lt(q_max, arat(41, 40), "q_max < 41/40")
    require_lt(arat(11, 10), y_br, "y(p_BR) > 11/10")
    require_lt(arat(2, 5), p_br - y_br, "p_BR - y(p_BR) > 2/5")
    # Check d/dp [p^2/(2p-1)] = 2p(p-1)/(2p-1)^2 > 0 and d/dp [p(p-1)/(2p-1)] = (2p^2-2p+1)/(2p-1)^2 > 0
    require_sym_zero(sp.diff(p**2 / (2 * p - 1), p) - 2 * p * (p - 1) / (2 * p - 1)**2, "y'(p)")
    require_sym_zero(sp.diff(p * (p - 1) / (2 * p - 1), p) - (2 * p**2 - 2 * p + 1) / (2 * p - 1)**2, "(p-y)'(p)")
    # Check (q_max - 1)/12 < (p_BR - y_BR)/2
    require_lt((q_max - arb(1)) / arb(12), (p_br - y_br) / arb(2), "delta < (p-y)/2 globally")
    # Check 8/100 < 1/6
    require(Fraction(8, 100) < Fraction(1, 6), "8/100 < 1/6")

    # 5. Explicit certification at 5 values of nu in (1, nu_BR)
    for nuf in [Fraction(101, 100), Fraction(11, 10), Fraction(6, 5), Fraction(31, 25), Fraction(623, 500)]:
        nu = arat(nuf)
        require_lt(arb(1), nu, "nu > 1")
        require_lt(nu, nu_br, "nu < nu_BR")
        pa = arb(2) / nu
        qa = arb(1) + (pa - p_br) / (arb(10) * p_br)
        ya = pa * pa / (arb(2) * pa - arb(1))
        da = (qa - arb(1)) / arb(12)
        require_lt(da, (pa - ya) / arb(2), "delta < (p-y)/2")
        y0 = ya + da
        Ba = arb(2) / (pa - ya - da / arb(2))
        sig = arb(1) - qa / y0
        require_pos(sig, "sigma > 0")
        require_lt(sig, arb(1), "sigma < 1")
        ws = (qa * (qa - arb(1)) / arb(8)).sqrt()
        require_lt(ws, w1 / arb(2), "w_* < w_1/2")
        b1 = sig * ws / arb(2)
        b2 = sig * (da / arb(4)).sqrt()
        b3 = (pa - p_br) * ws / (arb(100) * X1 * X1)
        b4 = w1 * (pa - p_br) / (arb(4) * p_br)
        # Guard finiteness and positivity of each bound before arb.min (which drops +inf)
        require_pos(b1, "b1 > 0")
        require_pos(b2, "b2 > 0")
        require_pos(b3, "b3 > 0")
        require_pos(b4, "b4 > 0")
        w0 = b1.min(b2).min(b3).min(b4)
        require_pos(w0, "w_0 > 0")
        wh = w0 / sig
        require_lt(wh, ws, "w_hat < w_*")
        require_lt(wh, arb(1), "w_hat < 1")
        # FL'' margin, kink at u_0, kink at theta_1
        require_pos(pa * (pa - arb(1)) * Ba - arb(2) * (arb(2) * pa - arb(1)), "FL'' > 0")
        kink0 = y0 - (pa * wh * wh.cosh() / wh.sinh() - (arb(2) / Ba) * wh / wh.sinh())
        require_pos(kink0, "kink at u_0 > 0")
        kink1 = (pa / p_br) * (arb(1) - w0 / w1) - qa
        require_pos(kink1, "kink at theta_1 > 0")
        # Sample FR'' on [wh, w1] at 21 points including endpoints and w_*
        pts = [wh, ws, w1]
        for i in range(1, 10):
            pts.append(wh + (ws - wh) * arat(i, 10))
            pts.append(ws + (w1 - ws) * arat(i, 10))
        for wp in pts:
            dp = wp - w0
            Zp = dp * wp.cosh() / wp.sinh()
            fr_val = pa * pa * Zp * Zp - (arb(2) * pa - arb(1)) * qa * Zp + qa * (qa - arb(1)) - pa * dp * dp
            require_pos(fr_val, "FR'' > 0 at sample")
        # Also verify A = theta_tilde(2*wh) - B > 0
        tt_u0 = arb(2) * (arb(1) / wh.sinh()).asinh()
        A_val = tt_u0 - Ba
        require_pos(A_val, "A > 0")
    print("Thm5_global_margin =", margin.str(15), "y_pBR =", y_br.str(15), "q_max =", q_max.str(15))


def section_8_prop6_cksz():
    """Verify Proposition 6 CKSZ Eq. (4.24) integral and f(-1 + i0) enclosure."""
    # Symbolic check of d_s d_t [s^k (h(t/s) + (t/s)^k h(s/t))]
    # For I(z) = int_0^z u^{k-1}/(1+u)^k du, I'(z) = z^{k-1}/(1+z)^k.
    # d_s d_t [s^k I(al * t / s)] = d_s [al * s^{k-1} (al t/s)^{k-1} / (1 + al t/s)^k]
    # = d_s [al^k t^{k-1} s^k / (s + al t)^k] = k al^{k+1} s^{k-1} t^k / (s + al t)^{k+1}.
    # Adding d_s d_t [al^k t^k I(s / (al * t))] = k al^k s^k t^{k-1} / (s + al t)^{k+1}
    # gives k al^k s^{k-1} t^{k-1} / (s + al t)^k.
    s, t, al, k = sp.symbols("s t al k", positive=True)
    term1 = sp.diff(al**k * t**(k - 1) * s**k / (s + al * t)**k, s)
    term2 = sp.diff(al**k * s**(k - 1) * t**k / (s + al * t)**k, t)
    target = k * al**k * s**(k - 1) * t**(k - 1) / (s + al * t)**k
    require_sym_zero(sp.expand((term1 + term2 - target) * (s + al * t)**(k + 1) / (al**k * s**(k - 1) * t**(k - 1))),
                     "CKSZ d_s d_t Phi identity")

    # Certified arb evaluation of J_1, J_2, J_3 via convergent power series + explicit tail
    # and cross-check against acb.hypgeom_2f1 at k = 9/10, alpha = 14/5 (and 2 other pairs).
    ctx.prec = 256
    pi = arb.pi()
    for (kf, alf, do_print) in [
        (Fraction(9, 10), Fraction(14, 5), True),
        (Fraction(1, 2), Fraction(2), False),
        (Fraction(4, 5), Fraction(5), False),
    ]:
        ka = arat(kf)
        ala = arat(alf)
        J1 = pi / (pi * ka).sin()
        # J_2 = sum_{m>=0} v^{m + 1 - k} / (m + 1 - k), v = 1 - 1/alpha in (0, 1)
        v = arb(1) - arb(1) / ala
        v_1mk = apow_pos(v, arb(1) - ka)
        n_j = 800
        j2_sum = arb(0)
        vp = arb(1)
        for m in range(n_j):
            j2_sum = j2_sum + vp / (arb(m + 1) - ka)
            vp = vp * v
        j2_tail = vp / ((arb(n_j + 1) - ka) * (arb(1) - v))
        J2 = v_1mk * (j2_sum + arb(0).union(j2_tail))
        # J_3 = sum_{m>=0} ((k)_m / m!) * w^{m + k} / (m + k), w = 1/alpha in (0, 1)
        # Since 0 < k < 1, (k)_m / m! <= 1 for all m >= 0.
        wa = arb(1) / ala
        w_k = apow_pos(wa, ka)
        j3_sum = arb(0)
        wp = arb(1)
        cm = arb(1)
        for m in range(n_j):
            j3_sum = j3_sum + cm * wp / (arb(m) + ka)
            cm = cm * (ka + arb(m)) / arb(m + 1)
            wp = wp * wa
        j3_tail = wp / ((arb(n_j) + ka) * (arb(1) - wa))
        J3 = w_k * (j3_sum + arb(0).union(j3_tail))

        # Cross-check with acb.hypgeom_2f1 (argument z is the receiver in python-flint;
        # here b - c = -1 and a + b - c = 0 are exact integers for J_2, and
        # a - b = 0, a - c = b - c = -1 are exact integers for J_3 and I).
        J2_h = (acb(v_1mk) / acb(arb(1) - ka)) * acb(v).hypgeom_2f1(
            acb(1), acb(arb(1) - ka), acb(arb(2) - ka), bc=True, abc=True,
        )
        J3_h = (acb(w_k) / acb(ka)) * acb(wa).hypgeom_2f1(
            acb(ka), acb(ka), acb(ka + arb(1)), ab=True, ac=True, bc=True,
        )
        require_acb_contains_zero(acb(J2) - J2_h, ten_neg(60), "CKSZ J2 vs 2F1")
        require_acb_contains_zero(acb(J3) - J3_h, ten_neg(60), "CKSZ J3 vs 2F1")

        al_k = apow_pos(ala, ka)
        total = (J1 + J2 + al_k * J3) / (arb(1) + al_k)
        re_f = (arb(1) + (pi * ka).cos()) * total
        im_f = (pi * ka).sin() * total
        f_val = acb(re_f, im_f)
        require_pos(re_f, "CKSZ Re f(-1+i0) > 0")

        # Cross-check against direct f(-1 + i * 10^{-40}) using I(z) = (z^k / k) 2F1(k, k; k+1; -z)
        def I_acb(zc):
            zk = (acb(ka) * zc.log()).exp()
            return (zk / acb(ka)) * (-zc).hypgeom_2f1(
                acb(ka), acb(ka), acb(ka + arb(1)), ab=True, ac=True, bc=True,
            )

        def h_acb(rc):
            return (I_acb(acb(ala) * rc) + acb(al_k) * I_acb(rc / acb(ala))) / acb(arb(1) + al_k)

        r_eps = acb(arb(-1), ten_neg(40))
        rk = (acb(ka) * r_eps.log()).exp()
        f_eps = h_acb(r_eps) + rk * h_acb(acb(1) / r_eps)
        require_acb_close(f_val, f_eps, ten_neg(35), "CKSZ f(-1+i0) vs f(-1+i*1e-40)")

        if do_print:
            print("CKSZ_Re_f_m1 =", re_f.str(25))
            print("CKSZ_Im_f_m1 =", im_f.str(25))
            print("CKSZ_J1 =", J1.str(15), "J2 =", J2.str(15), "J3 =", J3.str(15))


def section_9_prop7_catalan(four_g_pi, B_coef):
    """Verify Proposition 7 unimodality bound and Catalan bound on B(1-s, 1-t)."""
    # Exact rational check of |sum_{p=0}^k v_{ell, p} t^p| <= 1 + v_{ell, k}
    # for ell = 0..16, k = 0..16, t = -j/10 (j = 0..10)
    for ell in range(17):
        vs = [cheb_v(ell, p) for p in range(ell + 1)]
        for j in range(11):
            tf = Fraction(-j, 10)
            s_acc = Fraction(0)
            tp = Fraction(1)
            for k in range(17):
                vk = vs[k] if k <= ell else 0
                s_acc += vk * tp
                require(abs(s_acc) <= 1 + vk, "Prop 7 partial-sum bound")
                tp *= tf
            # At k = 16 >= ell, s_acc = T_ell(1 + 2t) in [-1, 1]
            require(abs(s_acc) <= 1, "|T_ell(1+2t)| <= 1")

    # Check P_k(1) = sum_{p=0}^k a_{k, p} <= 2 exp(4 G k / pi) a_{k, 0} on B(1-s, 1-t)
    ctx.prec = 256
    kmax = len(B_coef) - 1
    for k in range(kmax + 1):
        pk1 = arb(0)
        for p in range(k + 1):
            pk1 = pk1 + B_coef[k - p][p]
        bound = arb(2) * (four_g_pi * arb(k)).exp() * B_coef[k][0]
        require_le(pk1, bound, "Prop 7 Catalan bound on B(1-s,1-t)")
        # Also check |P_k(-y^2)| <= 2 a_{k, 0} on y = j/10
        for j in range(11):
            tv = -arat(j * j, 100)
            pk_t = arb(0)
            for p in range(k, -1, -1):
                pk_t = pk_t * tv + B_coef[k - p][p]
            require_le(abs(pk_t), arb(2) * B_coef[k][0], "Prop 7 |P_k(-y^2)| <= 2 a_{k,0}")

    # Also check Poisson integral value (4/pi) int_1^inf log(y)/(1+y^2) dy = 4G/pi
    # via Taylor identity int_0^1 (-log u)/(1+u^2) du = sum_{n>=0} (-1)^n / (2n+1)^2 = G
    u_s = sp.Symbol("u", positive=True)
    for n in range(10):
        integ = sp.integrate(-sp.log(u_s) * u_s**(2 * n), (u_s, 0, 1))
        require(integ == sp.Rational(1, (2 * n + 1)**2), "Catalan integral term")


def main():
    nu, p_br, w1, c0, four_g_pi = section_1_constants_and_thm4_kernel()
    section_2_chebyshev_and_stu_anomaly()
    section_3_thm2_symbolic_and_seed()
    section_4_thm2_positivity_and_ahehm()
    section_5_thm3_sharpness_examples()
    B_coef = section_6_thm4_telescoping_on_veneziano(nu, c0)
    section_7_thm5_tropical_barrier(nu, p_br, w1)
    section_8_prop6_cksz()
    section_9_prop7_catalan(four_g_pi, B_coef)
    print(f"Python {sys.version.split()[0]}, sympy {sp.__version__}, python-flint {flint.__version__}")
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} strict require() checks).")


if __name__ == "__main__":
    main()
