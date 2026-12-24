"""Standalone offline exact and certified-interval verifier for PC-12662.

Verifies all symbolic, algebraic, polynomial, power-series, and certified
ball-arithmetic claims in proof.md using only exact integer/rational arithmetic
(fractions.Fraction, sympy, python-flint fmpq/fmpz_mpoly) and
256-bit python-flint arb ball arithmetic.
"""

from fractions import Fraction
import sympy as sp
from flint import arb, ctx as flint_ctx, fmpq, fmpz_mpoly_ctx

CHECKS = 0


def require(cond, msg):
    """Fail-closed boolean check accepting only an exact Python bool True."""
    global CHECKS
    if type(cond) is not bool or not cond:
        raise RuntimeError("Verification check did not hold: " + msg)
    CHECKS += 1


def req_contains(outer, inner, msg):
    """Fail-closed arb containment check (guards against NaN/inf balls)."""
    require(outer.is_finite(), msg + " (outer non-finite)")
    require(inner.is_finite(), msg + " (inner non-finite)")
    require(outer.contains(inner), msg)


def req_pos(x, msg):
    """Fail-closed strict positivity check for a finite arb ball."""
    require(x.is_finite(), msg + " (non-finite)")
    require(x > arb(0), msg)


def req_lt(a, b, msg):
    """Fail-closed strict inequality a < b for two finite arb balls."""
    require(a.is_finite(), msg + " (lhs non-finite)")
    require(b.is_finite(), msg + " (rhs non-finite)")
    require(a < b, msg)


def req_zero_sp(expr, msg):
    """Verify that a SymPy rational/algebraic expression cancels to exact 0."""
    val = sp.cancel(expr)
    require(val == sp.Integer(0), msg + " (got " + str(val) + ")")


def req_expand_zero(expr, msg):
    """Verify that a SymPy expression expands to exact 0."""
    val = sp.expand(expr)
    require(val == sp.Integer(0), msg + " (got " + str(val) + ")")


def binom(n, k):
    """Exact integer binomial coefficient."""
    if k < 0 or k > n:
        return 0
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def isqrt_floor(n):
    """Exact integer floor of sqrt(n) for nonnegative integer n."""
    require(n >= 0, "isqrt_floor negative input")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def arb_frac(fr):
    """Convert an exact Fraction into an arb ball enclosing it."""
    return arb(fmpq(fr.numerator, fr.denominator))


def arb_pow(x, k):
    """Nonnegative integer power of an arb via repeated multiplication."""
    require(k >= 0, "arb_pow negative exponent")
    res = arb(1)
    base = x
    e = k
    while e > 0:
        if e & 1:
            res = res * base
        e >>= 1
        if e > 0:
            base = base * base
    return res


def fmt_arb_fixed(x, digits):
    """Return strictly certified nearest-decimal string for arb x."""
    require(x.is_finite(), "fmt_arb_fixed non-finite arb")
    scale = 10**digits
    y = x * arb(scale)
    half = arb(1) / arb(2)
    kf = (y + half).floor().unique_fmpz()
    require(kf is not None, "fmt_arb_fixed ambiguous rounding")
    k = int(kf)
    two_y = arb(2) * y
    require(arb(2 * k - 1) < two_y, "fmt_arb_fixed lower bracket")
    require(two_y < arb(2 * k + 1), "fmt_arb_fixed upper bracket")
    sign = "-" if k < 0 else ""
    ak = -k if k < 0 else k
    if digits == 0:
        return sign + str(ak)
    q, r = divmod(ak, scale)
    return sign + str(q) + "." + str(r).zfill(digits)


def fmt_arb_sci(x, digits):
    """Return strictly certified scientific-notation string for positive arb x."""
    req_pos(x, "fmt_arb_sci requires positive finite arb")
    exp10 = 0
    scaled = x
    ten = arb(10)
    one = arb(1)
    while scaled < one:
        scaled = scaled * ten
        exp10 -= 1
    while scaled >= ten:
        scaled = scaled / ten
        exp10 += 1
    require(scaled >= one, "fmt_arb_sci lower")
    require(scaled < ten, "fmt_arb_sci upper")
    return fmt_arb_fixed(scaled, digits) + "e" + str(exp10)


def ps_trim(a, n):
    """Pad or truncate a list of exact Fractions/ints to length n."""
    out = [Fraction(a[i]) if i < len(a) else Fraction(0) for i in range(n)]
    return out


def ps_add(a, b, n):
    """Add two truncated power series modulo t^n."""
    aa, bb = ps_trim(a, n), ps_trim(b, n)
    return [aa[i] + bb[i] for i in range(n)]


def ps_sub(a, b, n):
    """Subtract two truncated power series modulo t^n."""
    aa, bb = ps_trim(a, n), ps_trim(b, n)
    return [aa[i] - bb[i] for i in range(n)]


def ps_scale(c, a, n):
    """Multiply a truncated power series by an exact Fraction c modulo t^n."""
    cf = Fraction(c)
    aa = ps_trim(a, n)
    return [cf * aa[i] for i in range(n)]


def ps_mul(a, b, n):
    """Multiply two truncated power series modulo t^n."""
    aa, bb = ps_trim(a, n), ps_trim(b, n)
    out = [Fraction(0)] * n
    for i in range(n):
        if aa[i] == 0:
            continue
        for j in range(n - i):
            out[i + j] += aa[i] * bb[j]
    return out


def ps_inv(a, n):
    """Multiplicative inverse of a truncated power series with a[0] != 0."""
    aa = ps_trim(a, n)
    require(aa[0] != Fraction(0), "ps_inv zero constant term")
    out = [Fraction(0)] * n
    out[0] = Fraction(1) / aa[0]
    for k in range(1, n):
        acc = sum((aa[j] * out[k - j] for j in range(1, k + 1)), Fraction(0))
        out[k] = -acc / aa[0]
    require(ps_mul(aa, out, n) == ps_trim([1], n), "ps_inv check")
    return out


def ps_sqrt(a, n):
    """Square root of a truncated power series with a[0] == 1."""
    aa = ps_trim(a, n)
    require(aa[0] == Fraction(1), "ps_sqrt requires constant term 1")
    out = [Fraction(0)] * n
    out[0] = Fraction(1)
    for k in range(1, n):
        acc = sum((out[j] * out[k - j] for j in range(1, k)), Fraction(0))
        out[k] = (aa[k] - acc) / 2
    require(ps_mul(out, out, n) == aa, "ps_sqrt check")
    return out


def ps_log(a, n):
    """Logarithm of a truncated power series with a[0] == 1."""
    aa = ps_trim(a, n)
    require(aa[0] == Fraction(1), "ps_log requires constant term 1")
    da = [aa[k] * k for k in range(1, n)] + [Fraction(0)]
    q = ps_mul(da, ps_inv(aa, n), n)
    out = [Fraction(0)] * n
    for k in range(1, n):
        out[k] = q[k - 1] / k
    return out


def ps_compose(f, g, n):
    """Compute f(g(t)) modulo t^n for g[0] == 0."""
    ff, gg = ps_trim(f, n), ps_trim(g, n)
    require(gg[0] == Fraction(0), "ps_compose requires g[0] == 0")
    res = [Fraction(0)] * n
    for k in range(n - 1, -1, -1):
        res = ps_mul(res, gg, n)
        res[0] += ff[k]
    return res


def ps_revert(f, n):
    """Compositional inverse of f modulo t^n for f[0] == 0 and f[1] != 0."""
    ff = ps_trim(f, n)
    require(ff[0] == Fraction(0) and ff[1] != Fraction(0), "ps_revert hypothesis")
    g = [Fraction(0)] * n
    g[1] = Fraction(1) / ff[1]
    for k in range(2, n):
        fg = ps_compose(ff, g, k + 1)
        g[k] = -fg[k] / ff[1]
    require(ps_compose(ff, g, n) == ps_trim([0, 1], n), "ps_revert check")
    return g


def mink(a, b):
    """Minkowski inner product (-, +, +) on R^{2,1}."""
    return -a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def block1_hyperboloid():
    """Verify Lemma 2.1 (hyperboloid, tension, barrier) and Lemma 2.3."""
    u1, v1, u2, v2 = sp.symbols("u1 v1 u2 v2")
    e1, e2 = sp.symbols("e1 e2")  # e1 = exp(2*u1), e2 = exp(2*u2)
    half = sp.Rational(1, 2)
    x1 = (half * (e1 + 1 / e1) + 2 * e1 * v1**2,
          half * (1 / e1 - e1) + 2 * e1 * v1**2,
          2 * e1 * v1)
    x2 = (half * (e2 + 1 / e2) + 2 * e2 * v2**2,
          half * (1 / e2 - e2) + 2 * e2 * v2**2,
          2 * e2 * v2)
    req_zero_sp(mink(x1, x1) + 1, "hyperboloid <X,X> = -1")
    req_zero_sp((x1[0] - x1[1]) - e1, "hyperboloid X0 - X1 = e^{2u}")
    req_zero_sp(x1[2] / (2 * (x1[0] - x1[1])) - v1, "hyperboloid inverse v")
    sig_expected = half * (e1 / e2 + e2 / e1) + 2 * e1 * e2 * (v1 - v2)**2
    req_zero_sp(-mink(x1, x2) - sig_expected, "hyperboloid -<X1,X2>")

    # Gaussian curvature of b = du^2 + g(u)^2 dv^2 with g(u) = exp(2u): K = -g''/g
    g_u = sp.exp(2 * u1)
    req_zero_sp(-sp.diff(g_u, u1, 2) / g_u + 4, "Gaussian curvature K = -4")

    # Pullback metric and tension field in 3D Cartesian coordinates
    c1, c2, c3 = sp.symbols("c1 c2 c3")
    coords = (c1, c2, c3)
    uf = sp.Function("u")(c1, c2, c3)
    vf = sp.Function("v")(c1, c2, c3)
    eu = sp.exp(2 * uf)
    yv = (half * (eu + sp.exp(-2 * uf)) + 2 * eu * vf**2,
          half * (sp.exp(-2 * uf) - eu) + 2 * eu * vf**2,
          2 * eu * vf)
    dy = [[sp.diff(yv[j], ck) for j in range(3)] for ck in coords]
    dy_sq = sum(mink(dy[k], dy[k]) for k in range(3))
    gu_sq = sum(sp.diff(uf, ck)**2 for ck in coords)
    gv_sq = sum(sp.diff(vf, ck)**2 for ck in coords)
    gu_gv = sum(sp.diff(uf, ck) * sp.diff(vf, ck) for ck in coords)
    req_expand_zero(dy_sq - 4 * (gu_sq + sp.exp(4 * uf) * gv_sq), "<dY,dY> = 4|dPhi|_b^2")

    lap_y = [sum(sp.diff(yv[j], ck, 2) for ck in coords) for j in range(3)]
    ty = [lap_y[j] - dy_sq * yv[j] for j in range(3)]
    req_expand_zero(mink(ty, yv), "<T_Y, Y> = 0")
    tau_u = sum(sp.diff(uf, ck, 2) for ck in coords) - 2 * sp.exp(4 * uf) * gv_sq
    tau_v = sum(sp.diff(vf, ck, 2) for ck in coords) + 4 * gu_gv
    req_expand_zero(mink(ty, ty) - 4 * (tau_u**2 + sp.exp(4 * uf) * tau_v**2),
                    "<T_Y, T_Y> = 4|tau|_b^2")

    # Frame calculation for Delta r and geodesic convexity (r = 2 d_b > 0)
    rr, s, ak, bk, ck_s, ek, ty1, ty2 = sp.symbols("rr s ak bk ck ek ty1 ty2")
    ch, sh = sp.cosh(rr), sp.sinh(rr)
    xf = (sp.Integer(1), sp.Integer(0), sp.Integer(0))
    yf = (ch, sh, sp.Integer(0))
    xk = (sp.Integer(0), ak, bk)
    yk = (ck_s * sh, ck_s * ch, ek)
    tyf = (ty1 * sh, ty1 * ch, ty2)
    req_expand_zero(mink(xk, xf), "<X_k, X> = 0")
    req_expand_zero(mink(yk, yf), "<Y_k, Y> = 0")
    req_expand_zero(mink(tyf, yf), "<T_Y, Y> = 0 in frame")
    req_expand_zero(mink(tyf, tyf).subs({ch**2: 1 + sh**2}, simultaneous=True)
                    - (ty1**2 + ty2**2), "<T_Y, T_Y> in frame")
    sig_k = -mink(xk, yf) - mink(xf, yk)
    rk = ck_s - ak
    req_expand_zero(sig_k - rk * sh, "sigma_k = (c - a) sinh r")
    dx_k = (ak**2 + bk**2)
    dy_k = (ck_s**2 + ek**2)
    lap_sig = dx_k * ch - 2 * mink(xk, yk) + dy_k * ch - mink(xf, tyf)
    req_expand_zero(lap_sig - ch * rk**2
                    - ((bk**2 + ek**2) * ch - 2 * bk * ek + ty1 * sh),
                    "sinh(r) Delta r identity")
    req_expand_zero((bk**2 + ek**2) * ch - 2 * bk * ek
                    - ((bk - ek)**2 + (ch - 1) * (bk**2 + ek**2)),
                    "Delta r quadratic positivity")

    # Geodesic Z(s) = A_s X + B_s Y (substitute er = exp(r), es = exp(s*r) for fast exact algebra)
    a_s = sp.sinh((1 - s) * rr) / sh
    b_s = sp.sinh(s * rr) / sh
    da_r = sp.diff(a_s, rr)
    db_r = sp.diff(b_s, rr)
    zk = [da_r * rk * xf[j] + db_r * rk * yf[j] + a_s * xk[j] + b_s * yk[j]
          for j in range(3)]
    er, es = sp.symbols("er es")
    hyp_sub = {
        sp.sinh(rr): half * (er - 1 / er),
        sp.cosh(rr): half * (er + 1 / er),
        sp.sinh(s * rr): half * (es - 1 / es),
        sp.cosh(s * rr): half * (es + 1 / es),
        sp.sinh((1 - s) * rr): half * (er / es - es / er),
        sp.cosh((1 - s) * rr): half * (er / es + es / er),
    }
    zk_r = [sp.cancel(comp.subs(hyp_sub, simultaneous=True)) for comp in zk]
    a_sr = a_s.subs(hyp_sub, simultaneous=True)
    b_sr = b_s.subs(hyp_sub, simultaneous=True)
    target_r = ((1 - s) * ak + s * ck_s)**2 + (a_sr * bk + b_sr * ek)**2
    req_zero_sp(mink(zk_r, zk_r) - target_r, "geodesic <Z_k, Z_k>")
    q_s = ((1 - s) * ak + s * ck_s)**2 + (a_s * bk + b_s * ek)**2
    q_ss_target = (2 * (ck_s - ak)**2
                   + 2 * (sp.diff(a_s, s) * bk + sp.diff(b_s, s) * ek)**2
                   + 2 * rr**2 * (a_s * bk + b_s * ek)**2)
    req_expand_zero(sp.diff(q_s, s, 2) - q_ss_target, "geodesic d^2/ds^2 >= 0")
    v_vec = [sp.diff(a_s, s).subs({s: 0}, simultaneous=True) * xf[j]
             + sp.diff(b_s, s).subs({s: 0}, simultaneous=True) * yf[j]
             for j in range(3)]
    req_zero_sp(mink(xf, v_vec), "<X, d_s Z(0)> = 0")

    # Smooth C^infty radial barrier w(x) = 2 C0 a^3 / sqrt(r^2 + a^2)
    r, a = sp.symbols("r a", positive=True)
    w0 = (r**2 + a**2)**(-half)
    neg_lap = -sp.diff(r**2 * sp.diff(w0, r), r) / r**2
    req_zero_sp(neg_lap - 3 * a**2 * (r**2 + a**2)**(-sp.Rational(5, 2)),
                "-Delta (r^2 + a^2)^{-1/2}")
    # On r <= a: (3 / (4 sqrt(2)))^2 = 9/32 > 1/4 = (1/2)^2
    require(Fraction(3, 4)**2 * Fraction(1, 2) == Fraction(9, 32), "barrier 9/32")
    require(Fraction(9, 32) > Fraction(1, 4), "barrier 9/32 > 1/4")
    # Cutoff integral constants in Lemma 2.3(b)
    require(Fraction(2) * Fraction(4) * Fraction(4) * Fraction(1, 2) == Fraction(16),
            "log cutoff 16 pi R")
    require(Fraction(4) * Fraction(4, 3) == Fraction(16, 3), "puncture cutoff 16/3")
    require(Fraction(4, 3) * Fraction(8 - 1) == Fraction(28, 3), "outer cutoff 28/3")
    print("[PASS] Block 1: hyperboloid, tension, geodesic convexity, barrier, cutoffs")


def block2_extreme_kerr():
    """Verify Lemma 2.2 (extreme Kerr PDEs, alpha, global bounds, phi, tension)."""
    r, m, c = sp.symbols("r m c")
    s2 = 1 - c**2
    sig = (r + m)**2 + m**2 * c**2
    ak = (r + m)**2 + m**2 + 2 * m**3 * (r + m) * s2 / sig
    req_zero_sp(ak * sig - (((r + m)**2 + m**2)**2 - r**2 * m**2 * s2),
                "A_K * Sigma identity")
    vk = m**2 * c * (3 - c**2) + m**4 * s2**2 * c / sig
    # Verify extreme Kerr harmonic-map PDEs and alpha quadrature in Z[r, m, c]
    kr = fmpz_mpoly_ctx.get(("r", "m", "c"), "lex")
    rk, mk, ck = kr.gens()
    kzero = kr.constant(0)
    ks2 = 1 - ck * ck
    ksig = (rk + mk)**2 + mk * mk * ck * ck
    kp = ((rk + mk)**2 + mk * mk)**2 - rk * rk * mk * mk * ks2  # A_K = P / Sigma
    kvn = mk * mk * ck * (3 - ck * ck) * ksig + mk**4 * ks2 * ks2 * ck  # v_K = V_n / Sigma
    # 2 U_K = 2 ln r + ln Sigma - ln P; e^{4 u_K} = Sigma^2 / (P^2 s2^2)
    # v_r = (V_nr Sigma - V_n Sigma_r) / Sigma^2 =: kvr / Sigma^2
    ksr, ksc = ksig.derivative(0), ksig.derivative(2)
    kpr, kpc = kp.derivative(0), kp.derivative(2)
    kvr = kvn.derivative(0) * ksig - kvn * ksr
    kvc = kvn.derivative(2) * ksig - kvn * ksc
    kvr_s2, rem_vr = divmod(kvr, ks2 * ks2)
    kvc_s, rem_vc = divmod(kvc, ks2)
    require(rem_vr == kzero and rem_vc == kzero, "extreme Kerr sin^2 factors in dv")
    # r^2 Delta(2 U_K) = 2 + d_r(r^2 (S_r/S - P_r/P)) + d_c(s2 (S_c/S - P_c/P))
    # Multiply by S^2 P^2:
    ls = ((rk * rk * ksr).derivative(0) + (ks2 * ksc).derivative(2)) * ksig - (rk * rk * ksr * ksr + ks2 * ksc * ksc)
    lp = ((rk * rk * kpr).derivative(0) + (ks2 * kpc).derivative(2)) * kp - (rk * rk * kpr * kpr + ks2 * kpc * kpc)
    # 4 r^2 e^{4u} (v_r^2 + s2 v_c^2 / r^2) = 4 (r^2 s2^2 kvr_s2^2 + ks2 kvc_s^2) / (S^2 P^2)
    rhs_ku = 4 * (rk * rk * ks2 * ks2 * kvr_s2 * kvr_s2 + ks2 * kvc_s * kvc_s)
    require(2 * ksig * ksig * kp * kp + ls * kp * kp - lp * ksig * ksig == rhs_ku,
            "extreme Kerr U harmonic-map PDE")
    # r^2 div(e^{4u} grad v) = d_r(r^2 kvr_s2 / P^2) + d_c(kvc_s / P^2) = 0
    div_kv = ((rk * rk * kvr_s2).derivative(0) * kp - 2 * rk * rk * kvr_s2 * kpr
              + kvc_s.derivative(2) * kp - 2 * kvc_s * kpc)
    require(div_kv == kzero, "extreme Kerr v harmonic-map PDE")

    # Verify polar quadrature conversion symbolically:
    st, ct, fr_s, ft_s = sp.symbols("st ct fr_s ft_s")
    f_rho = st * fr_s + ct * ft_s
    f_z = ct * fr_s - st * ft_s
    ar_p = st * (f_rho**2 - f_z**2) + 2 * ct * f_rho * f_z
    at_p = ct * (f_rho**2 - f_z**2) - 2 * st * f_rho * f_z
    req_expand_zero(ar_p - (st * (fr_s**2 - ft_s**2) + 2 * ct * fr_s * ft_s) * (st**2 + ct**2),
                    "polar alpha_r formula")
    req_expand_zero(at_p - (-ct * (fr_s**2 - ft_s**2) + 2 * st * fr_s * ft_s) * (st**2 + ct**2),
                    "polar alpha_theta formula")
    # Apply to extreme Kerr: 2 alpha_K = 2 ln Sigma - ln P
    # 2 r S P U_r = 2 S P + r (S_r P - S P_r); 2 S P U_c = S_c P - S P_c
    ur_n = 2 * ksig * kp + rk * (ksr * kp - ksig * kpr)
    uc_n = ksc * kp - ksig * kpc
    # 4 r^2 S^2 P^2 * (k_rr, k_tt, k_rc):
    krr_n = ur_n * ur_n + 4 * rk * rk * ks2 * ks2 * kvr_s2 * kvr_s2
    ktt_n = ks2 * (uc_n * uc_n + 4 * kvc_s * kvc_s)
    krc_n = ur_n * uc_n + 4 * rk * ks2 * kvr_s2 * kvc_s
    # 4 r S^2 P^2 alpha_r = 2 r S P (2 S_r P - S P_r)
    require(2 * rk * ksig * kp * (2 * ksr * kp - ksig * kpr)
            == ks2 * ((krr_n - ktt_n) - 2 * ck * krc_n),
            "extreme Kerr alpha_r quadrature")
    require(2 * ksig * kp * (2 * ksc * kp - ksig * kpc)
            == ck * (krr_n - ktt_n) + 2 * ks2 * krc_n,
            "extreme Kerr alpha_c quadrature")
    ur = 1 / r - sp.diff(ak, r) / (2 * ak)
    vr = sp.diff(vk, r)
    vc = sp.diff(vk, c)
    req_zero_sp((sig / ak).subs({c: 1}, simultaneous=True) - 1, "alpha_K(0) = 0")
    req_zero_sp((sig / ak).subs({c: -1}, simultaneous=True) - 1, "alpha_K(pi) = 0")

    # Asymptotics of extreme Kerr at r -> infty and r -> 0
    req_zero_sp(ak.subs({r: 0}, simultaneous=True) - 4 * m**2 / (1 + c**2), "A_K(0)")
    req_zero_sp(vk.subs({r: 0}, simultaneous=True) - 4 * m**2 * c / (1 + c**2), "v_K(0)")
    # r^2 * U_r - m = O(r^{-1})
    num_ur, den_ur = sp.fraction(sp.cancel(r**2 * ur - m))
    require(sp.Poly(num_ur, r).degree() < sp.Poly(den_ur, r).degree(),
            "extreme Kerr r^2 U_r - m = O(1/r)")
    # Sigma / A_K - 1 = O(r^{-2})
    num_al, den_al = sp.fraction(sp.cancel(sig / ak - 1))
    require(sp.Poly(den_al, r).degree() - sp.Poly(num_al, r).degree() >= 2,
            "extreme Kerr alpha = O(r^{-2})")

    # Global derivative bounds: check explicit expansions and positive coefficients
    dr_ak_num = sp.expand(sp.cancel(sp.diff(ak, r) * sig**2))
    req_expand_zero(
        dr_ak_num - 2 * (c**4 * m**4 * r + 4 * c**2 * m**5 + 8 * c**2 * m**4 * r
                         + 7 * c**2 * m**3 * r**2 + 2 * c**2 * m**2 * r**3
                         + 3 * m**4 * r + 9 * m**3 * r**2 + 10 * m**2 * r**3
                         + 5 * m * r**4 + r**5),
        "dr_AK explicit polynomial")
    p_dr = sp.Poly(dr_ak_num, r, m, c)
    for mon, cf in p_dr.terms():
        require(cf.is_Integer and mon[2] % 2 == 0 and int(cf) > 0, "dr_AK coeff positive")
    # 2*A_K - r*dr_AK: check explicit expansion and positivity in t = 1 - c^2
    t = sp.Symbol("t")
    two_ak_num = sp.expand(sp.cancel((2 * ak - r * sp.diff(ak, r)) * sig**2))
    req_expand_zero(
        two_ak_num - 2 * m * (4 * c**2 * m**5 + 4 * c**2 * m**4 * r
                              + (17 - c**2) * m**2 * r**3 + 4 * m**5
                              + 16 * m**4 * r + 24 * m**3 * r**2
                              + 6 * m * r**4 + r**5),
        "2*AK - r*dr_AK explicit polynomial")
    p_2ak = sp.Poly(two_ak_num.subs({c**2: 1 - t}, simultaneous=True), r, m, t)
    # Check in Bernstein basis of degree 1 in t (i.e. at t=0 and t=1, since deg_t == 1)
    require(p_2ak.degree(t) == 1, "2*AK - r*dr_AK deg in t is 1")
    for tv in (0, 1):
        pt = sp.Poly(p_2ak.as_expr().subs({t: tv}, simultaneous=True), r, m)
        for _, cf in pt.terms():
            require(cf.is_Integer and int(cf) > 0, "2*AK - r*dr_AK positive at t=" + str(tv))
    # |d_theta U_K| <= 1/2
    req_zero_sp(sp.diff(ak, c) + 4 * c * m**3 * (r + m) * ((r + m)**2 + m**2) / sig**2,
                "dc_AK formula")
    uth_num = sp.expand(sp.cancel(
        ak * sig**2 - 2 * m**3 * (r + m) * ((r + m)**2 + m**2)))
    req_expand_zero(
        uth_num - (c**4 * m**4 * r**2 + 4 * c**2 * m**6 + 8 * c**2 * m**5 * r
                   + 8 * c**2 * m**4 * r**2 + 6 * c**2 * m**3 * r**3
                   + 2 * c**2 * m**2 * r**4 + 8 * m**5 * r + 21 * m**4 * r**2
                   + 24 * m**3 * r**3 + 16 * m**2 * r**4 + 6 * m * r**5 + r**6),
        "AK*Sig^2 - 2*m^3*(r+m)*((r+m)^2+m^2) explicit polynomial")
    p_uth = sp.Poly(uth_num, r, m, c)
    for mon, cf in p_uth.terms():
        require(cf.is_Integer and mon[2] % 2 == 0 and int(cf) > 0,
                "AK*Sig^2 - 2*m^3*(r+m)*((r+m)^2+m^2) >= 0")
    # 0 <= dc_vK / (m^2 s2) <= 4
    vc_ratio = sp.cancel(vc / (m**2 * s2))
    qv_num = sp.expand(sp.cancel(vc_ratio * sig**2))
    qhi_num = sp.expand(sp.cancel((4 - vc_ratio) * sig**2))
    req_expand_zero(
        qv_num - (c**2 * m**2 * r**2 + 2 * c**2 * m**3 * r + 3 * r**4
                  + 12 * m * r**3 + 19 * m**2 * r**2 + 14 * m**3 * r + 4 * m**4),
        "Q_v explicit polynomial")
    req_expand_zero(
        qhi_num - (4 * c**4 * m**4 + 7 * c**2 * m**2 * r**2 + 14 * c**2 * m**3 * r
                   + 8 * c**2 * m**4 + r**4 + 4 * m * r**3 + 5 * m**2 * r**2
                   + 2 * m**3 * r),
        "4*Sig^2 - Q_v explicit polynomial")
    p_vlo = sp.Poly(qv_num, r, m, c)
    p_vhi = sp.Poly(qhi_num, r, m, c)
    for mon, cf in p_vlo.terms():
        require(cf.is_Integer and mon[2] % 2 == 0 and int(cf) > 0, "dc_vK >= 0")
    for mon, cf in p_vhi.terms():
        require(cf.is_Integer and mon[2] % 2 == 0 and int(cf) > 0, "dc_vK <= 4 m^2 sin^2 th")
    req_zero_sp(vr + 2 * m**4 * (r + m) * s2**2 * c / sig**2, "dr_vK formula")

    # phi(c) = c(3 - c^2) identities
    phi_c = c * (3 - c**2)
    req_expand_zero((2 - phi_c) - (1 - c)**2 * (2 + c), "2 - phi(c)")
    req_expand_zero((phi_c + 2) - (1 + c)**2 * (2 - c), "phi(c) + 2")
    req_zero_sp((1 - c)**2 * (2 + c) - s2**2 * (2 + c) / (1 + c)**2, "2 - phi sin^4")
    req_expand_zero(2 * (1 + t)**2 - (2 + t) - t * (3 + 2 * t), "(2+t)/(1+t)^2 <= 2")
    rho, z = sp.symbols("rho z", positive=True)
    rs = sp.sqrt(rho**2 + z**2)
    phi_rz = (z / rs) * (3 - z**2 / rs**2)
    req_zero_sp(sp.diff(phi_rz, z) - 3 * rho**4 / rs**5, "d_z phi = 3 rho^4 / r^5")
    req_zero_sp(sp.diff(phi_rz, rho) + 3 * rho**3 * z / rs**5, "d_rho phi")
    req_zero_sp(sp.diff(phi_rz, rho)**2 + sp.diff(phi_rz, z)**2 - 9 * rho**6 / rs**8,
                "|grad phi|^2 = 9 rho^6 / r^8")

    # Tension cancellation for v = c_j + rho^4 G(rho^2, z)
    gf = sp.Function("G")(rho**2, z)
    vv = rho**4 * gf
    ss = sp.Symbol("ss")
    gs = sp.Function("G")(ss, z)
    lhs_v = sp.diff(vv, rho, 2) - 3 * sp.diff(vv, rho) / rho
    rhs_v = rho**4 * (4 * ss * sp.diff(gs, ss, 2) + 12 * sp.diff(gs, ss)).subs(
        {ss: rho**2}, simultaneous=True)
    req_zero_sp(lhs_v - rhs_v, "rho^4 tension cancellation")
    print("[PASS] Block 2: extreme Kerr PDEs, alpha, global bounds, phi, tension")


def block3_weyl_and_upper_bounds():
    """Verify Lemma 3.1 and all exact constants of Theorem 1.2."""
    rho, z = sp.symbols("rho z", positive=True)
    uf = sp.Function("U")(rho, z)
    vf = sp.Function("v")(rho, z)
    ur, uz = sp.diff(uf, rho), sp.diff(uf, z)
    vr, vz = sp.diff(vf, rho), sp.diff(vf, z)
    e4u = sp.exp(4 * uf) / rho**4
    ar = rho * (ur**2 - uz**2 + e4u * (vr**2 - vz**2))
    az = 2 * rho * (ur * uz + e4u * vr * vz)
    pde_sub = {
        sp.diff(uf, z, 2): -sp.diff(uf, rho, 2) - ur / rho + 2 * e4u * (vr**2 + vz**2),
        sp.diff(vf, z, 2): -sp.diff(vf, rho, 2) + 3 * vr / rho - 4 * (ur * vr + uz * vz),
    }
    req_zero_sp((sp.diff(ar, z) - sp.diff(az, rho)).subs(pde_sub, simultaneous=True),
                "alpha integrability")
    lap2_a = (sp.diff(ar, rho) + sp.diff(az, z)).subs(pde_sub, simultaneous=True)
    req_zero_sp(lap2_a - (-(ur**2 + uz**2) + 3 * e4u * (vr**2 + vz**2)),
                "Delta_{rho,z} alpha identity")

    # Algebraic identity for |grad alpha| / rho
    x1, x2, y1, y2 = sp.symbols("x1 x2 y1 y2")
    lhs_alg = ((x1**2 - x2**2) + (y1**2 - y2**2))**2 + 4 * (x1 * x2 + y1 * y2)**2
    rhs_alg = ((x1**2 + x2**2) - (y1**2 + y2**2))**2 + 4 * (x1 * y1 + x2 * y2)**2
    req_expand_zero(lhs_alg - rhs_alg, "|grad alpha|/rho identity")
    req_expand_zero(((x1**2 + x2**2) + (y1**2 + y2**2))**2 - rhs_alg
                    - 4 * (x1 * y2 - x2 * y1)**2, "|grad alpha|/rho upper bound")

    # Divergence identity
    af = sp.Function("alpha")(rho, z)
    div_vec = (sp.diff(rho * (2 * ur - sp.diff(af, rho) + af / rho), rho) / rho
               + sp.diff(2 * uz - sp.diff(af, z), z))
    lap_u = sp.diff(uf, rho, 2) + ur / rho + sp.diff(uf, z, 2)
    lap2_af = sp.diff(af, rho, 2) + sp.diff(af, z, 2)
    req_zero_sp(div_vec - (2 * lap_u - lap2_af), "divergence identity")

    # Theorem 1.2(a) exact rational constants (J != 0, 0 < d <= sqrt(|J|))
    # U_c = ln(d / (4 sqrt(S))) <= ln(3 d / (2 sqrt(12) m)) since (3/(2 sqrt(12)))^2 = 3/16 > 1/16
    require(Fraction(9, 4 * 12) == Fraction(3, 16), "U_c <= U_K ratio")
    require(Fraction(3, 16) > Fraction(1, 16), "U_c < U_K")
    # Upper bound on U_K - U_c: (2 / sqrt(2)) / (1/4) = 4 sqrt(2) = sqrt(32)
    require(Fraction(4, 2) * 16 == Fraction(32), "ln(32 S / |J|)")
    c_n = (Fraction(2) + Fraction(9, 16) * Fraction(2)) / 8
    require(c_n == Fraction(25, 64), "Thm 1.2(a) N coeff")
    vol_1 = Fraction(4, 3) * (Fraction(3, 2)**3 - 1)
    require(vol_1 == Fraction(19, 6), "vol B_{3d/2} \\ B_d")
    vol_2 = Fraction(4, 3) * (Fraction(2)**3 - Fraction(3, 2)**3)
    require(vol_2 == Fraction(37, 6), "vol B_{2d} \\ B_{3d/2}")
    b_d_const = Fraction(9, 16) * Fraction(4) * Fraction(4, 3)
    require(b_d_const == Fraction(3), "B_d const = 3 pi d")
    # On B_{3d/2} \ B_d: rho^{-2} |grad v| <= 24 + 2*(12 + 1) = 50; * (1/16) = 25/8
    shell1_const = (Fraction(50, 16)**2) * vol_1
    require(shell1_const == Fraction(11875, 384), "shell 1 const")
    shell2_uk = Fraction(5, 4) * Fraction(4) * Fraction(1, 2)
    require(shell2_uk == Fraction(5, 2), "shell 2 U_K const")
    c_0 = (b_d_const + shell1_const + shell2_uk) / 8
    require(c_0 == Fraction(13987, 3072), "Thm 1.2(a) exact const")
    require(c_0 < Fraction(5), "13987/3072 < 5")
    c_log = (Fraction(8) * Fraction(1, 4) * vol_2) / 8
    require(c_log == Fraction(37, 24), "Thm 1.2(a) log^2 coeff")

    # Theorem 1.2(b) exact constants (J = 0, 0 < d <= e^{-4} sqrt(S))
    xi, kp = sp.symbols("xi kp", positive=True)
    h_xi = sp.log((xi + 1) / (xi - 1))
    req_zero_sp(sp.diff(h_xi, xi) + 2 / (xi**2 - 1), "H'(xi) = -2/(xi^2 - 1)")
    # 2 pi kp * 2 * int_{xi0}^infty 4/(xi^2 - 1) dxi = 4 pi kp * 2 H_0 = 4 pi d' H_0
    req_zero_sp(sp.diff(-2 * h_xi, xi) - 4 / (xi**2 - 1), "H energy antiderivative")
    e_val = arb(1).exp()
    e4_val = arb(4).exp()
    req_lt(arb(8) / arb(3), e_val, "e > 8/3")
    req_lt(arb(32), e4_val, "e^4 > 32")
    # Also check elementary partial sum of e^4 > 32: 1 + 4 + 8 + 32/3 + 32/3 = 103/3 > 32
    require(Fraction(1) + 4 + 8 + Fraction(32, 3) + Fraction(32, 3) == Fraction(103, 3),
            "e^4 Taylor partial sum")
    require(Fraction(103, 3) > Fraction(32), "103/3 > 32")
    # Tube and end-cap constants
    require(Fraction(4 + 36, 8) == Fraction(5), "Thm 1.2(b) 5 N a")
    require(Fraction(9 + 75, 8) == Fraction(21, 2), "Thm 1.2(b) (9+75)/8")
    require(Fraction(4, 3) * 7 * 25 == Fraction(700, 3), "Thm 1.2(b) 700/3")
    a_const = (Fraction(12) + Fraction(700, 3)) / 8
    require(a_const == Fraction(92, 3), "Thm 1.2(b) 92/3")
    require(Fraction(21, 2) + Fraction(5) + a_const / 32 < Fraction(17),
            "Thm 1.2(b) total const < 17")
    require(Fraction(4) / (Fraction(2) * Fraction(3, 8)) == Fraction(16, 3),
            "Thm 1.2(b) 16 a^2 / (3 eta)")
    print("[PASS] Block 3: Weyl identities, divergence formula, Theorem 1.2 constants")


def block4_axis_carleman_tangent():
    """Verify Section 4: R^5/R^7 lifts, Carleman lemma, tangent map, zonal polys."""
    rho, z = sp.symbols("rho z", positive=True)
    uf = sp.Function("U")(rho, z)
    vf = sp.Function("v")(rho, z)
    ur, uz = sp.diff(uf, rho), sp.diff(uf, z)
    vr, vz = sp.diff(vf, rho), sp.diff(vf, z)
    wr = 2 * rho**(-3) * sp.exp(4 * uf) * vz
    wz = -2 * rho**(-3) * sp.exp(4 * uf) * vr
    div_v = (sp.diff(rho * rho**(-4) * sp.exp(4 * uf) * vr, rho) / rho
             + sp.diff(rho**(-4) * sp.exp(4 * uf) * vz, z))
    req_zero_sp((sp.diff(wr, z) - sp.diff(wz, rho)) - 2 * rho * div_v,
                "R^5 w integrability")
    req_zero_sp(sp.diff(rho**3 * sp.exp(-4 * uf) * wr, rho)
                + sp.diff(rho**3 * sp.exp(-4 * uf) * wz, z),
                "div_{R^5}(e^{-4U} grad w) = 0")
    req_zero_sp(sp.Rational(1, 2) * rho**2 * sp.exp(-4 * uf) * (wr**2 + wz**2)
                - 2 * rho**(-4) * sp.exp(4 * uf) * (vr**2 + vz**2),
                "U RHS in terms of w")

    # S^3 cap and Morrey constants
    require(Fraction(4, 3) * Fraction(1, 8) == Fraction(1, 6), "S^3 cap pi/6")
    require(Fraction(3, 2)**2 / Fraction(1, 6) == Fraction(27, 2), "Morrey 27/2")

    # R^7 lift for v = c_j + rho^4 h(rho, z)
    hf = sp.Function("h")(rho, z)
    vh = rho**4 * hf
    v_eq = (sp.diff(vh, rho, 2) - 3 * sp.diff(vh, rho) / rho + sp.diff(vh, z, 2)
            + 4 * ur * sp.diff(vh, rho) + 4 * uz * sp.diff(vh, z))
    h_eq = (sp.diff(hf, rho, 2) + 5 * sp.diff(hf, rho) / rho + sp.diff(hf, z, 2)
            + 4 * ur * sp.diff(hf, rho) + 4 * uz * sp.diff(hf, z)
            + 16 * (ur / rho) * hf)
    req_zero_sp(v_eq - rho**4 * h_eq, "R^7 lift PDE for h")
    req_zero_sp(rho**(-3) * (sp.diff(vh, rho)**2 - sp.diff(vh, z)**2)
                - rho**3 * ((4 * hf + rho * sp.diff(hf, rho))**2
                            - rho**2 * sp.diff(hf, z)**2),
                "alpha_rho in terms of h")
    req_zero_sp(rho**(-4) * (sp.diff(vh, rho)**2 + sp.diff(vh, z)**2)
                - (rho**2 * (4 * hf + rho * sp.diff(hf, rho))**2
                   + rho**4 * sp.diff(hf, z)**2),
                "Delta U RHS in terms of h")

    # Carleman lemma identities (Lemma 4.3)
    t, n, cn, tau = sp.symbols("t n cn tau")
    gf = sp.Function("g")(t)
    ff = sp.exp((n - 2) * t / 2) * gf
    req_expand_zero(sp.exp(-(n - 2) * t / 2) * (sp.diff(ff, t, 2) - (n - 2) * sp.diff(ff, t))
                    - (sp.diff(gf, t, 2) - (n - 2)**2 * gf / 4),
                    "Carleman radial conjugation")
    phi = sp.Function("phi")(t)
    psi = sp.Function("psi")(t)
    p1 = sp.diff(phi, t)
    p2, p3, p4 = sp.diff(phi, t, 2), sp.diff(phi, t, 3), sp.diff(phi, t, 4)
    ps1, ps2 = sp.diff(psi, t), sp.diff(psi, t, 2)
    s1 = ps2 + (p1**2 - cn) * psi
    a1 = -2 * p1 * ps1 - p2 * psi
    req_expand_zero(sp.exp(phi) * (sp.diff(sp.exp(-phi) * psi, t, 2) - cn * sp.exp(-phi) * psi)
                    - (s1 + a1), "Carleman P_phi = S + A")
    b1 = -2 * p1 * ps1**2 - 2 * p2 * psi * ps1 + p3 * psi**2 - 2 * p1 * (p1**2 - cn) * psi**2
    req_expand_zero(2 * s1 * a1 - (4 * p2 * ps1**2 + (4 * p1**2 * p2 - p4) * psi**2)
                    - sp.diff(b1, t), "Carleman 1D cross-term identity")
    b2 = -p2 * psi * ps1 + sp.Rational(1, 2) * p3 * psi**2 + p1 * p2 * psi**2
    req_expand_zero(-p2 * psi * (s1 + a1)
                    - (p2 * ps1**2 - (p2 * (p1**2 - cn) + sp.Rational(1, 2) * p4 + p1 * p3) * psi**2)
                    - sp.diff(b2, t), "Carleman auxiliary identity")
    # Explicit weight phi(t) = tau * (t + exp(-t/2)), t >= 0, tau >= 1
    phi_e = tau * (t + sp.exp(-t / 2))
    req_expand_zero(sp.diff(phi_e, t) - tau * (1 - sp.exp(-t / 2) / 2), "phi'")
    req_expand_zero(sp.diff(phi_e, t, 2) - tau * sp.exp(-t / 2) / 4, "phi''")
    req_expand_zero(sp.diff(phi_e, t, 3) + tau * sp.exp(-t / 2) / 8, "phi'''")
    req_expand_zero(sp.diff(phi_e, t, 4) - tau * sp.exp(-t / 2) / 16, "phi''''")
    # 4*(1/2)^2*(1/4) - 1/16 = 3/16; aux coeff: p2*p1^2 + p4/2 + p2^2/2 <= (1/4 + 1/32 + 1/32) tau^3 e^{-t/2} = 5/16
    # (note p1*p3 < 0 and -p2*cn <= 0)
    require(Fraction(4) * Fraction(1, 4) * Fraction(1, 4) - Fraction(1, 16) == Fraction(3, 16),
            "Carleman 3/16")
    require(Fraction(1, 4) + Fraction(1, 32) + Fraction(1, 32) == Fraction(5, 16),
            "Carleman aux 5/16")
    # From (1): int tau e^{-t/2} (psi_t^2 + (3/16) tau^2 psi^2) <= int |P psi|^2
    # From (2): (1/4) int tau e^{-t/2} |grad_S psi|^2 <= (1/2) int |P psi|^2 + (5/16) int tau^3 e^{-t/2} psi^2
    #        <= (1/2 + 5/3) int |P psi|^2 = (13/6) int |P psi|^2
    # So int tau e^{-t/2} (psi_t^2 + |grad_S psi|^2 + tau^2 psi^2) <= (1 + 26/3 + 16/3) = 15 int |P psi|^2
    require(Fraction(1) + 4 * (Fraction(1, 2) + Fraction(5, 3)) + Fraction(16, 3) == Fraction(15),
            "Carleman combined constant 15")

    # Tangent map (u_bar, v_bar) from HKWX26a Eq. (2.7)
    a, b, c, sb = sp.symbols("a b c sb")  # sb = sqrt(1 - b^2)
    s2 = 1 - c**2
    em2s = (1 + c) / (1 - c)
    ch_m2s = (em2s + 1 / em2s) / 2
    sh_m2s = (em2s - 1 / em2s) / 2
    # cosh(atanh b) = 1/sb, sinh(atanh b) = b/sb
    ch_arg = (ch_m2s + b * sh_m2s) / sb
    sh_arg = (sh_m2s + b * ch_m2s) / sb
    q_c = 1 + c**2 + 2 * b * c
    req_zero_sp(ch_arg - q_c / (sb * s2), "tangent cosh")
    vbar = a * sh_arg / ch_arg
    vbar_s = a * (2 * c + b * (1 + c**2)) / q_c
    req_zero_sp(vbar - vbar_s, "tangent v_bar")
    e2u_bar = q_c / (2 * a * sb * s2)
    vbar_c = sp.cancel(sp.diff(vbar_s, c))
    e4u_vth2 = sp.cancel(sp.cancel(e2u_bar**2 * s2 * vbar_c**2).subs(
        {sb**2: 1 - b**2}, simultaneous=True))
    req_zero_sp(e4u_vth2 - (1 - b**2) * s2 / q_c**2, "tangent e^{4 ubar} v_th^2")
    # U_bar = ln r + (1/2) ln(q_c) + const => r U_r = 1, U_c = q_c' / (2 q_c), v_r = 0
    uc_bar = sp.diff(q_c, c) / (2 * q_c)
    r2_krr = sp.Integer(1)
    r2_ktt = s2 * uc_bar**2 + (1 - b**2) * s2 / q_c**2
    r2_krc = uc_bar
    req_zero_sp((r2_krr - r2_ktt) - 2 * c * r2_krc, "tangent r alpha_r = 0")
    req_zero_sp((c * (r2_krr - r2_ktt) + 2 * s2 * r2_krc) - sp.diff(q_c, c) / q_c,
                "tangent alpha_c = d_c ln(1 + c^2 + 2 b c)")
    # Zonal harmonic recurrence for n = 3, 7 and m = 0..6
    for dim in (3, 7):
        for deg in range(7):
            coeffs = [sp.Integer(1)]
            for j in range(deg // 2):
                nxt = -coeffs[-1] * sp.Rational(
                    (deg - 2 * j) * (deg - 2 * j - 1),
                    2 * (j + 1) * (2 * j + dim - 1))
                coeffs.append(nxt)
            poly = sum(coeffs[j] * rho**(2 * j) * z**(deg - 2 * j)
                       for j in range(len(coeffs)))
            lap_p = sp.diff(poly, rho, 2) + (dim - 2) * sp.diff(poly, rho) / rho + sp.diff(poly, z, 2)
            req_zero_sp(lap_p, f"zonal harmonic n={dim} m={deg}")
            if deg % 2 == 0:
                require(coeffs[-1] != 0, f"zonal lambda_m != 0 n={dim} m={deg}")
    print("[PASS] Block 4: R^5/R^7 lifts, Carleman, tangent map, zonal polynomials")


def block5_inner_variation():
    """Verify Proposition 5.1 inner-variation pullback identity."""
    t, fr, fz, hr, hz = sp.symbols("t fr fz hr hz")
    jac = 1 + t * hz
    cap_fz = fz / jac
    cap_fr = fr - t * hr * fz / jac
    lhs = (cap_fr**2 + cap_fz**2) * jac
    rhs = ((fr**2 + fz**2)
           + t * (hz * (fr**2 - fz**2) - 2 * hr * fr * fz)
           + t**2 * (hr**2 + hz**2) * fz**2 / jac)
    req_zero_sp(lhs - rhs, "inner-variation pullback identity")
    rho, z = sp.symbols("rho z")
    hf = sp.Function("h")(rho, z)
    af = sp.Function("alpha")(rho, z)
    req_expand_zero((sp.diff(hf, z) * sp.diff(af, rho) - sp.diff(hf, rho) * sp.diff(af, z))
                    - (sp.diff(sp.diff(hf, z) * af, rho) - sp.diff(sp.diff(hf, rho) * af, z)),
                    "inner-variation curl identity")
    req_lt(arb(2).sqrt() + arb(1), arb(3), "sqrt(2) + 1 < 3")
    print("[PASS] Block 5: inner-variation pullback and curl identities")


def block6_ernst_reduction():
    """Verify Lemma 6.1: prolate spheroidal and Ernst -> (U, w, alpha) identities."""
    # 1. Prolate spheroidal identities (kappa = 1)
    x, y, k = sp.symbols("x y k", positive=True)
    ux = x**2 - 1
    ty = 1 - y**2
    xy = x**2 - y**2
    rho2 = k**2 * ux * ty
    z_p = k * x * y
    req_expand_zero(rho2 + (z_p + k)**2 - k**2 * (x + y)**2, "r_+^2 = k^2 (x+y)^2")
    req_expand_zero(rho2 + (z_p - k)**2 - k**2 * (x - y)**2, "r_-^2 = k^2 (x-y)^2")
    req_expand_zero(rho2 + z_p**2 - k**2 * (x**2 + y**2 - 1), "r^2 = k^2 (x^2+y^2-1)")
    # Quadrature transformation: (rho_x, z_x) = (x sqrt(ty/ux), y), (rho_y, z_y) = (-y sqrt(ux/ty), x)
    su, st, fx, fy = sp.symbols("su st fx fy")  # su = sqrt(ux), st = sqrt(ty)
    # Inverse Jacobian: f_rho = (x st su fx - y su^2 fy) / (xy su) ... verify directly:
    # rho_x = x st / su, z_x = y, rho_y = -y su / st, z_y = x, det = (x^2 st^2 + y^2 su^2)/(su st) = xy/(su st)
    req_expand_zero((x**2 * st**2 + y**2 * su**2).subs(
        {su**2: ux, st**2: ty}, simultaneous=True) - xy, "prolate Jacobian")
    f_rho = (x * su * st * fx - y * su * st * fy) / xy
    f_z = (y * su**2 * fx + x * st**2 * fy) / xy
    req_zero_sp(sp.expand(((x * st / su) * f_rho + y * f_z - fx) * xy).subs(
        {su**2: ux, st**2: ty}, simultaneous=True), "prolate chain fx")
    req_zero_sp(sp.expand(((-y * su / st) * f_rho + x * f_z - fy) * xy).subs(
        {su**2: ux, st**2: ty}, simultaneous=True), "prolate chain fy")
    # Check gamma_x, gamma_y for K = df (x) df (with rho = su * st):
    g_rho = su * st * (f_rho**2 - f_z**2)
    g_z = 2 * su * st * f_rho * f_z
    gx = (x * st / su) * g_rho + y * g_z
    gy = (-y * su / st) * g_rho + x * g_z
    gx_t = (ty / xy) * (x * (ux * fx**2 - ty * fy**2) - 2 * y * ux * fx * fy)
    gy_t = (ux / xy) * (y * (ux * fx**2 - ty * fy**2) + 2 * x * ty * fx * fy)
    req_zero_sp(sp.expand(gx * xy**2).subs({su**2: ux, st**2: ty}, simultaneous=True)
                - sp.expand(gx_t * xy**2), "prolate gamma_x")
    req_zero_sp(sp.expand(gy * xy**2).subs({su**2: ux, st**2: ty}, simultaneous=True)
                - sp.expand(gy_t * xy**2), "prolate gamma_y")
    # Check Hodge dual: if p_rho = -C q_z, p_z = C q_rho, then p_x = -C (st/su) q_y, p_y = C (su/st) q_x
    px = (x * st / su) * (-f_z) + y * f_rho
    py = (-y * su / st) * (-f_z) + x * f_rho
    req_zero_sp(sp.expand(sp.cancel(px * su * xy / st)).subs(
        {su**2: ux, st**2: ty}, simultaneous=True) + fy * xy, "prolate dual p_x")
    req_zero_sp(sp.expand(sp.cancel(py * st * xy / su)).subs(
        {su**2: ux, st**2: ty}, simultaneous=True) - fx * xy, "prolate dual p_y")

    # 2. Homogeneous Ernst equation for (A, B) => (Re E) Delta E = (grad E)^2
    # For E = (A - B)/(A + B), treat A, B, Ab, Bb as independent formal symbols in 1D (bilinear in grad)
    aa, bb, ab, bb_c = sp.symbols("aa bb ab bbc")
    ax, bx, abx, bbx, la, lb = sp.symbols("ax bx abx bbx la lb")
    ss = aa + bb
    cc = aa - bb
    sx = ax + bx
    cx = ax - bx
    ls = la + lb
    lc = la - lb
    ex = (ss * cx - cc * sx) / ss**2
    req_zero_sp(ex + 2 * (aa * bx - bb * ax) / ss**2, "dE = -2(A dB - B dA)/(A+B)^2")
    le = (ss * lc - cc * ls) / ss**2 - 2 * ex * sx / ss
    re_e = (aa * ab - bb * bb_c) / (ss * (ab + bb_c))
    hom = (aa * ab - bb * bb_c) * (aa * lb - bb * la) - 2 * (ab * ax - bb_c * bx) * (aa * bx - bb * ax)
    req_zero_sp(re_e * le - ex**2 + 2 * hom / (ss**3 * (ab + bb_c)),
                "homogeneous Ernst => (Re E) Delta E = (grad E)^2")

    # 3. (f, omega, G) -> (U, w, alpha) on {f != 0, X > 0} (both f > 0 and f < 0)
    # Use fmpz_mpoly-free clean SymPy jet substitution
    rho = sp.Symbol("rho", positive=True)
    f, fr, fz, frr, frz = sp.symbols("f fr fz frr frz")
    om, omr, omz, omrr, omrz = sp.symbols("om omr omz omrr omrz")
    fzz_sub = -frr - fr / rho + (fr**2 + fz**2) / f - f**3 * (omr**2 + omz**2) / rho**2
    omzz_sub = -omrr + omr / rho - 2 * (fr * omr + fz * omz) / f
    two_gr = rho * (fr**2 - fz**2) / (2 * f**2) - f**2 * (omr**2 - omz**2) / (2 * rho)
    two_gz = rho * fr * fz / f**2 - f**2 * omr * omz / rho

    rs, zs = sp.symbols("rs zs", positive=True)
    ff = sp.Function("F")(rs, zs)
    oo = sp.Function("O")(rs, zs)
    xx = rs**2 / ff - ff * oo**2
    xr, xz = sp.diff(xx, rs), sp.diff(xx, zs)
    ur = -(xr / xx - 2 / rs) / 2
    uz = -xz / (2 * xx)
    ww = ff * oo / xx
    wr, wz = sp.diff(ww, rs), sp.diff(ww, zs)
    em4u = xx**2 / rs**4
    weq = sp.diff(rs**3 * em4u * wr, rs) + sp.diff(rs**3 * em4u * wz, zs)
    ueq = sp.diff(ur, rs) + ur / rs + sp.diff(uz, zs) - rs**2 * em4u * (wr**2 + wz**2) / 2
    sub_map = {
        sp.diff(ff, rs, 2): frr, sp.diff(ff, rs, zs): frz, sp.diff(ff, zs, 2): fzz_sub,
        sp.diff(oo, rs, 2): omrr, sp.diff(oo, rs, zs): omrz, sp.diff(oo, zs, 2): omzz_sub,
        sp.diff(ff, rs): fr, sp.diff(ff, zs): fz,
        sp.diff(oo, rs): omr, sp.diff(oo, zs): omz,
        ff: f, oo: om, rs: rho,
    }
    req_zero_sp(weq.subs(sub_map, simultaneous=True), "Ernst -> w PDE")
    req_zero_sp(ueq.subs(sub_map, simultaneous=True), "Ernst -> U PDE")
    # 2 alpha_r = G_r/G - f_r/f - X_r/X + 2/rho (valid for both f > 0 and f < 0)
    two_ar = two_gr - (sp.diff(ff, rs) / ff + xr / xx - 2 / rs).subs(sub_map, simultaneous=True)
    two_az = two_gz - (sp.diff(ff, zs) / ff + xz / xx).subs(sub_map, simultaneous=True)
    two_ar_rhs = (2 * rs * (ur**2 - uz**2 - rs**2 * em4u * (wr**2 - wz**2) / 4)).subs(
        sub_map, simultaneous=True)
    two_az_rhs = (4 * rs * (ur * uz - rs**2 * em4u * wr * wz / 4)).subs(
        sub_map, simultaneous=True)
    req_zero_sp(two_ar - two_ar_rhs, "Ernst -> alpha_r")
    req_zero_sp(two_az - two_az_rhs, "Ernst -> alpha_z")
    print("[PASS] Block 6: prolate spheroidal and Ernst-to-harmonic-map reduction")


def block7_counterrotating():
    """Verify Theorem 1.3 (exact N=2 counterrotating KC) and print Table 1."""
    ring = fmpz_mpoly_ctx.get(("x", "y", "P"), "lex")
    x, y, p = ring.gens()
    one = ring.constant(1)
    zero = ring.constant(0)
    q2 = 1 - p * p
    ux = x * x - 1
    t = 1 - y * y
    xy = x * x - y * y

    # Ernst polynomials (MRS11 Eq. (56) at b = 0), with Q factored out of Im parts
    re_a = p * p * (x**4 - 1) + q2 * xy * xy
    im_a_q = 2 * p * (x * x + y * y - 2 * x * x * y * y)
    re_b = 2 * p * x * (p * p * ux + q2 * xy)
    im_b_q = 2 * p * p * x * t
    # Check B = 2 (P - i Q) P x [P ux + i Q xy]
    require(re_b == 2 * p * x * (p * p * ux + q2 * xy), "CR Re B")
    require(im_b_q == 2 * p * x * (p * xy - p * ux), "CR Im B / Q")

    n_poly = (p * p * ux * ux + q2 * xy * xy)**2 - 16 * p * p * q2 * x * x * y * y * ux * t
    require(n_poly == re_a * re_a + q2 * im_a_q * im_a_q - re_b * re_b - q2 * im_b_q * im_b_q,
            "CR N = |A|^2 - |B|^2")
    re_ab = re_a + re_b
    im_ab_q = im_a_q + im_b_q
    d_poly = re_ab * re_ab + q2 * im_ab_q * im_ab_q
    f_poly = q2 * xy * (3 * x * x + y * y) + p * p * (3 * x**4 + 6 * x * x - 1) + 8 * p * x**3

    # 5-term manifestly positive W
    w0 = (ux * ux + 4 * p * x * ux + 8 * p * p * x * x + 8 * p**3 * x)**2
    w1 = 4 * q2 * t * (ux**3 + 6 * p * x * ux * ux + 12 * p * p * x * x * ux
                       + 16 * p**3 * x**3 + 4 * p**4 * (3 * x * x + 1))
    w2 = 2 * q2 * t * t * (3 * ux * ux + 12 * p * x * ux + 6 * p * p * x**4
                           + 12 * p * p * ux + 8 * p**3 * x**3
                           + 2 * p * p * (5 - 4 * p * p))
    w3 = 4 * q2 * q2 * t**3 * (ux + 2 * p * x)
    w4 = q2 * q2 * t**4
    w_poly = w0 + w1 + w2 + w3 + w4
    require(d_poly * d_poly - 16 * p**4 * q2 * y * y * ux * t * f_poly * f_poly == n_poly * w_poly,
            "CR D^2 - 16 P^4 Q^2 y^2 ux t F^2 = N W")
    require(w_poly.compose(one, one, p) == 64 * p**4 * (1 + p)**2, "CR W(1,1)")
    require(w_poly.compose(one, -one, p) == 64 * p**4 * (1 + p)**2, "CR W(1,-1)")

    # Explicit twist potential v = 2 kappa^2 P^2 Q t^2 V / D (for J_1 > 0)
    # and dual potential w = 4 P^2 Q y F / (kappa W)
    v0 = (3 * x * ux * ux * (x * x + 1)
          + 2 * p * ux * (8 * x**4 + 5 * x * x - 1)
          + 4 * p * p * x * (9 * x**4 - 2 * x * x - 3)
          + 4 * p**3 * (9 * x**4 - 1)
          + 16 * p**4 * x**3)
    v1 = x * ux * (x * x + 3) + 2 * p * (3 * x * x - 1) + 4 * p * p * x
    v2 = 3 * x - x**3 + 2 * p
    v_poly = v0 + 2 * q2 * t * v1 + q2 * t * t * v2

    # Check v_x = -(1/2) kappa^3 ux t^2 (W/D)^2 w_y and v_y = +(1/2) kappa^3 ux^2 t (W/D)^2 w_x
    # (Factor out 2 kappa^2 P^2 Q; check sign: v_num = t^2 V, w_num = y F)
    dx, dy = d_poly.derivative(0), d_poly.derivative(1)
    wx, wy = w_poly.derivative(0), w_poly.derivative(1)
    vx_p = v_poly.derivative(0)
    yf = y * f_poly
    yfx, yfy = yf.derivative(0), yf.derivative(1)
    # (v_x) / (2 k^2 P^2 Q) = t^2 (V_x D - V D_x) / D^2
    # -(1/2) ux t^2 W^2/D^2 * (4 yF/W)_y / 2 = -ux t^2 (yF_y W - yF W_y) / D^2
    # With w = +4 P^2 Q y F / (k W):
    # v_x = -(1/2) k^3 ux t^2 (W/D)^2 w_y, v_y = +(1/2) k^3 ux^2 t (W/D)^2 w_x
    lhs_vx = vx_p * d_poly - v_poly * dx
    rhs_vx = -ux * (yfy * w_poly - yf * wy)
    lhs_vy = (t * t * v_poly).derivative(1) * d_poly - t * t * v_poly * dy
    rhs_vy = ux * ux * t * (yfx * w_poly - yf * wx)
    require(lhs_vx == rhs_vx, "CR v_x matches w = +4 P^2 Q y F / (k W)")
    require(lhs_vy == rhs_vy, "CR v_y matches w = +4 P^2 Q y F / (k W)")
    # (Note: since v_x, v_y satisfy this with smooth w, div(e^{4u} grad v) = 0 holds identically.)

    # Check U-PDE directly: d_x(ux (D_x/D - W_x/W)) + d_y(t (D_y/D - W_y/W))
    #   = 4 * (D^2 / (ux^2 t^2 W^2)) * (ux v_x^2 + t v_y^2)  [with kappa = 1]
    # Note v_x = 2 P^2 Q t^2 lhs_vx / D^2, v_y = 2 P^2 Q lhs_vy / D^2, so
    # RHS = 16 P^4 Q^2 (ux t^4 lhs_vx^2 + t lhs_vy^2) / (ux^2 t^2 D^2 W^2)
    # Using lhs_vx = -ux * gy_w, lhs_vy = +ux^2 * t * gx_w:
    # RHS = 16 P^4 Q^2 ux t (ux gx_w^2 + t gy_w^2) / (D^2 W^2).
    gx_w = yfx * w_poly - yf * wx
    gy_w = yfy * w_poly - yf * wy
    ld = ((ux * dx).derivative(0) + (t * dy).derivative(1)) * d_poly - (ux * dx * dx + t * dy * dy)
    lw = ((ux * wx).derivative(0) + (t * wy).derivative(1)) * w_poly - (ux * wx * wx + t * wy * wy)
    chk_u = ld * w_poly * w_poly - lw * d_poly * d_poly - 16 * p**4 * q2 * ux * t * (ux * gx_w * gx_w + t * gy_w * gy_w)
    require(chk_u == zero, "CR U harmonic-map PDE")

    # Check alpha quadrature directly: e^{2 alpha} = D^2 / (W * xy^4)
    # 2 alpha_x = 2 D_x/D - W_x/W - 8 x / xy, 2 alpha_y = 2 D_y/D - W_y/W + 8 y / xy
    # 4 D^2 W^2 * K_xx = (D_x W - D W_x)^2 + 16 P^4 Q^2 t^2 gy_w^2
    # 4 D^2 W^2 * K_yy = (D_y W - D W_y)^2 + 16 P^4 Q^2 ux^2 gx_w^2
    # 4 D^2 W^2 * K_xy = (D_x W - D W_x)(D_y W - D W_y) - 16 P^4 Q^2 ux t gx_w gy_w
    ux_d = dx * w_poly - d_poly * wx
    uy_d = dy * w_poly - d_poly * wy
    kxx = ux_d * ux_d + 16 * p**4 * q2 * t * t * gy_w * gy_w
    kyy = uy_d * uy_d + 16 * p**4 * q2 * ux * ux * gx_w * gx_w
    kxy = ux_d * uy_d - 16 * p**4 * q2 * ux * t * gx_w * gy_w
    ax_lhs = 2 * d_poly * w_poly * (xy * (2 * dx * w_poly - d_poly * wx) - 8 * x * d_poly * w_poly)
    ax_rhs = t * (x * (ux * kxx - t * kyy) - 2 * y * ux * kxy)
    ay_lhs = 2 * d_poly * w_poly * (xy * (2 * dy * w_poly - d_poly * wy) + 8 * y * d_poly * w_poly)
    ay_rhs = ux * (y * (ux * kxx - t * kyy) + 2 * x * t * kxy)
    require(ax_lhs == ax_rhs, "CR alpha_x quadrature")
    require(ay_lhs == ay_rhs, "CR alpha_y quadrature")

    # Axis values and (x-1)^2 divisibility
    _, rem_x1 = divmod(2 * p * p * q2 * t * t * v_poly - 4 * p * p * (1 + p) * d_poly, (x - 1)**2)
    require(rem_x1 == zero, "CR (x-1)^2 | (Q v - 4 P^2 (1+P)) D")
    d_x1 = d_poly.compose(one, y, p)
    w_x1 = w_poly.compose(one, y, p)
    require(d_x1 * d_x1 == q2 * q2 * w_x1 * t**4, "CR e^{2 alpha}|_{x=1} = (1-P^2)^2")
    d_y1 = d_poly.compose(x, one, p)
    w_y1 = w_poly.compose(x, one, p)
    require(d_y1 * d_y1 == w_y1 * ux**4, "CR e^{2 alpha}|_{y=1} = 1")
    # Evenness in y
    require(d_poly.compose(x, -y, p) == d_poly, "CR D even in y")
    require(w_poly.compose(x, -y, p) == w_poly, "CR W even in y")
    require(v_poly.compose(x, -y, p) == v_poly, "CR V even in y")

    # Leading x-coefficients
    def xc(poly, deg):
        return ring.from_dict({(0, int(e[1]), int(e[2])): c
                               for e, c in poly.terms() if int(e[0]) == deg})

    require(int(d_poly.degrees()[0]) == 8, "CR deg_x D = 8")
    require(int(w_poly.degrees()[0]) == 8, "CR deg_x W = 8")
    require(int(v_poly.degrees()[0]) == 7, "CR deg_x V = 7")
    require(xc(d_poly, 8) == one, "CR D[x^8] = 1")
    require(xc(d_poly, 7) == 4 * p, "CR D[x^7] = 4 P")
    require(xc(w_poly, 8) == one, "CR W[x^8] = 1")
    require(xc(w_poly, 7) == 8 * p, "CR W[x^7] = 8 P")
    require(xc(v_poly, 7) == 3 * one, "CR V[x^7] = 3")

    # Puncture expansion near p_2 = (1, 1) (r_2 = kappa * eps)
    ps, cs, eps, ds = sp.symbols("P c eps d")
    q2s = 1 - ps**2
    xe = 1 + eps * (1 + cs) / 2
    ye = 1 - eps * (1 - cs) / 2
    uxe = xe**2 - 1
    te = 1 - ye**2
    re_e = ps**2 * (xe**4 - 1) + q2s * (xe**2 - ye**2)**2 + 2 * ps * xe * (ps**2 * uxe + q2s * (xe**2 - ye**2))
    im_e_sq = 4 * ps**2 * q2s * (xe**2 + ye**2 - 2 * xe**2 * ye**2 + ps * xe * te)**2
    de_poly = sp.Poly(sp.expand(re_e**2 + im_e_sq), eps)
    require(de_poly.nth(0) == 0 and de_poly.nth(1) == 0, "CR D vanishes to order 2 at p_2")
    b2 = ps**2 / (2 - ps**2)
    req_zero_sp(1 - b2**2 - 4 * q2s / (2 - ps**2)**2, "CR 1 - b2^2")
    req_zero_sp((1 + b2) / (1 - b2) - 1 / q2s, "CR (1+b2)/(1-b2) = 1/(1-P^2)")
    d_lead_exp = 64 * ps**4 * (1 + ps)**2 * (1 + cs**2 + 2 * b2 * cs) / (8 * ps**2 * (1 + ps) / (2 - ps**2))
    req_zero_sp(de_poly.nth(2) - d_lead_exp, "CR D_lead matches tangent map")
    require(v_poly.compose(one, one, p) == 16 * p * p * (1 + p)**2, "CR V(1,1)")
    vbar_q = 2 * ps**2 * (1 + ps) * (1 - (2 * cs + b2 * (1 + cs**2)) / (1 + cs**2 + 2 * b2 * cs))
    req_zero_sp(2 * ps**2 * q2s * (1 - cs)**2 * 16 * ps**2 * (1 + ps)**2 / de_poly.nth(2) - vbar_q,
                "CR v_lead matches tangent map")

    # Derivatives of F(d) and global two-sided inequality
    glp = sp.diff(4 * sp.log(ps) + sp.log(1 + ps) - sp.log(1 - ps), ps)
    req_zero_sp(glp - 2 * (2 + ps - 2 * ps**2) / (ps * (1 - ps**2)), "CR g'/g")
    dp_dd = -4 / (ds * glp)
    f_cr = ds * (ps - sp.Rational(1, 4) * sp.log(1 - ps**2))
    df_dd = sp.diff(f_cr, ds) + sp.diff(f_cr, ps) * dp_dd
    req_zero_sp(df_dd + sp.Rational(1, 4) * sp.log(1 - ps**2), "CR dF/dd")
    d2f_dd2 = sp.diff(-sp.Rational(1, 4) * sp.log(1 - ps**2), ps) * dp_dd
    req_zero_sp(d2f_dd2 + ps**2 / (ds * (2 + ps - 2 * ps**2)), "CR d^2F/dd^2")

    zs = sp.Symbol("z")
    pz = (1 - zs) / (1 + zs)
    req_zero_sp(pz**4 * (1 + pz) / (1 - pz) - 1 / (zs * ((1 + zs) / (1 - zs))**4),
                "CR z parameterization")
    req_zero_sp(1 - pz**2 - 4 * zs / (1 + zs)**2, "CR 1 - P^2 = 4z/(1+z)^2")
    hz = -2 * zs / (1 + zs) + sp.Rational(3, 2) * sp.log(1 + zs) - sp.log(1 - zs)
    req_zero_sp(sp.diff(hz, zs) - (1 + 8 * zs - zs**2) / (2 * (1 - zs) * (1 + zs)**2),
                "CR h'(z)")
    ubz = zs * ((1 + zs) / (1 - zs))**4 / 2
    req_zero_sp(sp.diff(ubz - hz, zs)
                - zs * (1 + 8 * zs - zs**2) * (zs**4 + 4 * zs**3 + 14 * zs**2 + 4 * zs + 9)
                / (2 * (1 - zs)**5 * (1 + zs)**2),
                "CR (u^4/2 - h)'(z)")

    # Exact small-d and large-d series via exact Fraction truncated power series
    ratio = ps_mul([1, 1], ps_inv([1, -1], 5), 5)
    ratio2 = ps_mul(ratio, ratio, 5)
    vz_ser = ps_mul([0, 1], ps_mul(ratio2, ratio2, 5), 5)
    zv_ser = ps_revert(vz_ser, 5)
    hz_ser = ps_sub(
        ps_add(ps_scale(-2, ps_mul([0, 1], ps_inv([1, 1], 5), 5), 5),
               ps_scale(Fraction(3, 2), ps_log([1, 1], 5), 5), 5),
        ps_log([1, -1], 5), 5)
    hv_ser = ps_compose(hz_ser, zv_ser, 4)
    require(hv_ser[:3] == [Fraction(0), Fraction(1, 2), Fraction(-9, 4)],
            "CR small-d h(v) = v/2 - 9 v^2/4")
    require(Fraction(1, 2) / 16 == Fraction(1, 32), "CR 1/32")
    require(Fraction(-9, 4) / 256 == Fraction(-9, 1024), "CR -9/1024")

    # Large-d: w(P) = (P/2) * ((1 + P)/(1 - P))^(1/4)
    rp = ps_mul([1, 1], ps_inv([1, -1], 8), 8)
    wp_ser = ps_scale(Fraction(1, 2), ps_mul([0, 1], ps_sqrt(ps_sqrt(rp, 8), 8), 8), 8)
    pw_ser = ps_revert(wp_ser, 8)
    one_m_p2 = ps_sub([1], ps_mul(pw_ser, pw_ser, 8), 8)
    fw_num = ps_sub(pw_ser, ps_scale(Fraction(1, 4), ps_log(one_m_p2, 8), 8), 8)
    require(fw_num[:7] == [
        Fraction(0), Fraction(2), Fraction(-1), Fraction(1),
        Fraction(-2), Fraction(19, 4), Fraction(-38, 3)],
        "CR large-d series")

    print("[PASS] Block 7a: counterrotating KC exact identities, bounds, and series")
    print("TABLE 1: Counterrotating N=2, J1 = 1, J2 = -1 (256-bit arb, strictly rounded)")
    print("d | P_or_1mP | M | dF_dd | F | F_over_d | DO_M")
    d_list = [
        ("10^-6", Fraction(1, 10**6), "-"),
        ("10^-3", Fraction(1, 10**3), "-"),
        ("10^-2", Fraction(1, 10**2), "-"),
        ("10^-1", Fraction(1, 10), "-"),
        ("0.5", Fraction(1, 2), "1.10"),
        ("1", Fraction(1), "1.41"),
        ("2", Fraction(2), "1.65"),
        ("3", Fraction(3), "1.75"),
        ("4", Fraction(4), "1.80"),
        ("5", Fraction(5), "1.83"),
        ("6", Fraction(6), "1.86"),
        ("7", Fraction(7), "1.87"),
        ("8", Fraction(8), "1.89"),
    ]
    sqrt2 = arb(2).sqrt()
    e_sqrt2 = arb(1).exp() * sqrt2
    thresh_j0 = arb(-4).exp() * sqrt2

    def eval_vz(za):
        r_a = (arb(1) + za) / (arb(1) - za)
        return za * arb_pow(r_a, 4)

    prev_f = arb(0)
    for label, df, do_str in d_list:
        target = df**4 / 16
        t_arb = arb_frac(target)
        lo = Fraction(0)
        hi = target if target < Fraction(1) else Fraction(1)
        if hi == Fraction(1):
            # Find strict upper bound < 1: (1 - z) = 1/2^k
            k = 1
            while True:
                cand = Fraction(2**k - 1, 2**k)
                if eval_vz(arb_frac(cand)) > t_arb:
                    hi = cand
                    break
                k += 1
        for _ in range(220):
            mid = (lo + hi) / 2
            vm = eval_vz(arb_frac(mid))
            if vm < t_arb:
                lo = mid
            elif vm > t_arb:
                hi = mid
            else:
                break
        require(lo > Fraction(0), "CR z lo > 0 for " + label)
        req_lt(eval_vz(arb_frac(lo)), t_arb, "CR z lower bracket " + label)
        req_lt(t_arb, eval_vz(arb_frac(hi)), "CR z upper bracket " + label)
        zb = arb_frac(lo).union(arb_frac(hi))
        da = arb_frac(df)
        pb = (arb(1) - zb) / (arb(1) + zb)
        one_mp = arb(2) * zb / (arb(1) + zb)
        mb = da * pb
        # -1/4 ln(1 - P^2) = -1/4 ln(4 z / (1 + z)^2)
        df_b = -(arb(4) * zb / ((arb(1) + zb) * (arb(1) + zb))).log() / arb(4)
        fb = mb + da * df_b
        lb = da * (e_sqrt2 / da).log()
        ub = lb + arb_pow(da, 5) / arb(32)
        req_lt(lb, fb, "CR F > lb at " + label)
        req_lt(fb, ub, "CR F < ub at " + label)
        req_lt(fb, arb(2), "CR F < 2 at " + label)
        req_lt(prev_f, fb, "CR F strictly increasing at " + label)
        prev_f = fb
        if da <= thresh_j0:
            l0 = (sqrt2 / da).log()
            ub_12 = da * (l0 + l0.log() + arb(17)) + arb(10) * da * da / sqrt2
            req_lt(fb, ub_12, "CR F < Thm 1.2(b) at " + label)
        if df <= Fraction(1, 100):
            p_str = "1-" + fmt_arb_sci(one_mp, 8)
        else:
            p_str = fmt_arb_fixed(pb, 10)
        f_str = fmt_arb_sci(fb, 10) if df == Fraction(1, 10**6) else fmt_arb_fixed(fb, 10)
        print(f"{label} | {p_str} | {fmt_arb_fixed(mb, 10)} | {fmt_arb_fixed(df_b, 10)} | "
              f"{f_str} | {fmt_arb_fixed(fb / da, 10)} | {do_str}")
    print("[PASS] Block 7b: counterrotating Table 1 certified")


def block8_corotating():
    """Verify Theorem 1.4 (exact N=2 corotating KC) and print Table 2."""
    ring = fmpz_mpoly_ctx.get(("x", "y", "s", "q", "T"), "lex")
    x, y, s, q, t_var = ring.gens()
    one = ring.constant(1)
    zero = ring.constant(0)
    ux = x * x - 1
    ty = 1 - y * y
    xy = x * x - y * y
    q2_rule = 1 - s * s
    t2_rule = q * (1 - s) * t_var + s * s * (1 - s)

    def red_q(poly):
        if poly == zero:
            return zero
        by_k = {}
        for exp, coeff in poly.terms():
            ex, ey, es, eq, et = (int(v) for v in exp)
            k, rem = divmod(eq, 2)
            by_k.setdefault(k, {})[(ex, ey, es, rem, et)] = coeff
        res = zero
        for k, d in by_k.items():
            pk = ring.from_dict(d)
            res += pk * (q2_rule**k) if k else pk
        return res

    t_pows = [one, t_var]

    def get_tpow(k):
        while len(t_pows) <= k:
            prev = t_pows[-1] * t_var
            hi = {}
            lo = {}
            for exp, coeff in prev.terms():
                e = [int(v) for v in exp]
                if e[4] == 2:
                    hi[(e[0], e[1], e[2], e[3], 0)] = coeff
                else:
                    lo[tuple(e)] = coeff
            t_pows.append(red_q(ring.from_dict(lo) + ring.from_dict(hi) * t2_rule))
        return t_pows[k]

    def red(poly):
        if poly == zero:
            return zero
        by_t = {}
        for exp, coeff in poly.terms():
            ex, ey, es, eq, et = (int(v) for v in exp)
            by_t.setdefault(et, {})[(ex, ey, es, eq, 0)] = coeff
        res = zero
        for et, d in by_t.items():
            res += ring.from_dict(d) * get_tpow(et)
        return red_q(res)

    # Parameter identities: p = -s, beta = -T/s, Del = 2 T - q (1 - s)
    delta = 2 * t_var - q * (1 - s)
    require(red(delta * delta - (1 - s) * (1 - s + 3 * s * s + s**3)) == zero,
            "CO Delta_S^2")
    require(red(delta * delta - q * q * (1 - s)**2 - 4 * s * s * (1 - s)) == zero,
            "CO Delta_S^2 - q^2(1-s)^2 = 4 s^2 (1-s)")
    require(red((t_var - s * q) * (t_var + s * q - q * (1 - s))
                - s * (1 - s) * (1 - 2 * s * s)) == zero,
            "CO T > s q identity")
    conj_pos = red(-(t_var + s * s - q * (1 - s)) * (1 - s - s * s - q * (1 - s)))
    require(red((t_var - s * s) * conj_pos - s**4 * (1 - 2 * s * s)) == zero,
            "CO (T - s^2) * C_+ = s^4 (1 - 2 s^2)")

    # Scaled Perjes and Ernst polynomials (MR11 Eq. (14), alpha=0, P=1, Q=0, J0=0)
    k2 = red(s**4 - t_var * t_var)
    mu2 = red(s**4 * ux * ux + s * s * q * q * ty * ty - t_var * t_var * xy * xy)
    sig1 = -2 * (s * s * q * xy + t_var * (x * x + y * y))
    pik4 = red(4 * (s * s * k2 * (-s * x * (x * x + 1) + 2 * x * x)
                    - s * k2 * xy * q * t_var * x
                    - 2 * s**4 * t_var * t_var * xy
                    + 4 * s * s * (s * s * q + t_var) * t_var * x * x))
    tauk4 = red(4 * (s * s * k2 * x * (t_var * xy - q * ty)
                     - 2 * s**3 * (q * t_var * t_var + s * s * t_var) * xy
                     + s**3 * (s * s * q + t_var) * ty))

    re_a2 = red(s**4 * (x**4 - 1) - s * s * q * q * (1 - y**4) - t_var * t_var * xy * xy)
    im_a2 = red(-2 * x * y * (-s**3 * q * xy - s * t_var * (x * x + y * y - 2)))
    re_b2 = red(-2 * s * t_var * q * x * xy - 2 * s**3 * x * ux)
    im_b2 = red(2 * s * s * (xy * t_var * y - q * y * ty))
    re_ab2 = re_a2 + re_b2
    im_ab2 = im_a2 + im_b2
    d4 = red(re_ab2 * re_ab2 + im_ab2 * im_ab2)
    neg_re_id = ((t_var * t_var - s**4) * ux * ux
                 + 2 * t_var * t_var * ux * ty
                 + (t_var * t_var - s * s * q * q) * ty * ty
                 + 2 * s * s * q * q * ty
                 + 2 * s**3 * (x - s) * ux
                 + 2 * s * t_var * q * x * xy)
    require(red(-re_ab2 - neg_re_id) == zero, "CO -Re(A+B) positive decomposition")
    require(re_ab2.compose(one, one, s, q, t_var) == zero, "CO Re(A+B)(1,1)=0")
    require(im_ab2.compose(one, one, s, q, t_var) == zero, "CO Im(A+B)(1,1)=0")

    n4 = red(mu2 * mu2 - s * s * ux * ty * sig1 * sig1)
    require(red(n4 - (re_a2 * re_a2 + im_a2 * im_a2 - re_b2 * re_b2 - im_b2 * im_b2)) == zero,
            "CO N = |A|^2 - |B|^2")
    dk6 = red(k2 * n4 + mu2 * pik4 + s * ty * sig1 * tauk4)
    require(red(dk6 - k2 * d4) == zero, "CO DK = K0 |A+B|^2")
    fk6 = red(s * ux * sig1 * pik4 + mu2 * tauk4)
    p4 = red(k2 * mu2 + pik4)
    q4 = red(s * ux * k2 * sig1 - tauk4)
    ux_w8 = red(ux * p4 * p4 - ty * q4 * q4)
    require(red(ux * dk6 * dk6 - ty * fk6 * fk6 - n4 * ux_w8) == zero,
            "CO Perjes identity")

    _, r_tau = divmod(tauk4, x - 1)
    _, r_fk = divmod(fk6, x - 1)
    w8p, r_w = divmod(ux_w8, x - 1)
    require(r_tau == zero and r_fk == zero and r_w == zero, "CO (x-1) divisibility")
    require(d4.compose(x, -y, s, q, t_var) == d4, "CO D even in y")
    require(fk6.compose(x, -y, s, q, t_var) == fk6, "CO F even in y")
    require(w8p.compose(x, -y, s, q, t_var) == w8p, "CO W even in y")

    # Homogeneous Ernst equation, omega quadrature, and G quadrature
    def lap_ps(f):
        return (ux * f.derivative(0)).derivative(0) + (ty * f.derivative(1)).derivative(1)

    def cmul(a, b):
        return (red(a[0] * b[0] - a[1] * b[1]), red(a[0] * b[1] + a[1] * b[0]))

    def csub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    ac = (re_a2, im_a2)
    bc = (re_b2, im_b2)
    la = (lap_ps(ac[0]), lap_ps(ac[1]))
    lb = (lap_ps(bc[0]), lap_ps(bc[1]))
    ax, ay = (ac[0].derivative(0), ac[1].derivative(0)), (ac[0].derivative(1), ac[1].derivative(1))
    bx, by = (bc[0].derivative(0), bc[1].derivative(0)), (bc[0].derivative(1), bc[1].derivative(1))
    al = csub(cmul(ac, lb), cmul(bc, la))
    jx = csub(cmul(ac, bx), cmul(bc, ax))
    jy = csub(cmul(ac, by), cmul(bc, ay))
    hx = csub(cmul((ac[0], -ac[1]), ax), cmul((bc[0], -bc[1]), bx))
    hy = csub(cmul((ac[0], -ac[1]), ay), cmul((bc[0], -bc[1]), by))
    hjx, hjy = cmul(hx, jx), cmul(hy, jy)
    require(red(n4 * al[0] - 2 * (ux * hjx[0] + ty * hjy[0])) == zero, "CO Ernst Re")
    require(red(n4 * al[1] - 2 * (ux * hjx[1] + ty * hjy[1])) == zero, "CO Ernst Im")

    psi4 = red(2 * (re_b2 * im_a2 - im_b2 * re_a2))
    # omega = -kappa ty FK6 / (K2 N4), psi = Psi4 / D4, f = N4 / D4
    # omega_rho = -(rho / f^2) psi_z, omega_z = +(rho / f^2) psi_rho
    # => omega_x = -(kappa ty / f^2) psi_y, omega_y = +(kappa ux / f^2) psi_x.
    require(red((fk6.derivative(0) * n4 - fk6 * n4.derivative(0))
                - k2 * (d4 * psi4.derivative(1) - psi4 * d4.derivative(1))) == zero,
            "CO omega_x quadrature")
    require(red(((ty * fk6).derivative(1) * n4 - ty * fk6 * n4.derivative(1))
                + k2 * ux * (d4 * psi4.derivative(0) - psi4 * d4.derivative(0))) == zero,
            "CO omega_y quadrature")

    jx2 = red(jx[0] * jx[0] + jx[1] * jx[1])
    jy2 = red(jy[0] * jy[0] + jy[1] * jy[1])
    jxy = red(jx[0] * jy[0] + jx[1] * jy[1])
    require(red(n4 * (xy * n4.derivative(0) - 8 * x * n4)
                - 2 * ty * (x * (ux * jx2 - ty * jy2) - 2 * y * ux * jxy)) == zero,
            "CO G_x quadrature")
    require(red(n4 * (xy * n4.derivative(1) + 8 * y * n4)
                - 2 * ux * (y * (ux * jx2 - ty * jy2) + 2 * x * ty * jxy)) == zero,
            "CO G_y quadrature")

    # Axis values of alpha and density of {N != 0}
    n_x1 = n4.compose(one, y, s, q, t_var)
    d_x1 = d4.compose(one, y, s, q, t_var)
    w_x1 = w8p.compose(one, y, s, q, t_var)
    require(red(n_x1 - (s * s * q * q - t_var * t_var)**2 * ty**4) == zero, "CO N(1, y)")
    require(red(w_x1 * n_x1 - 2 * k2 * k2 * d_x1 * d_x1) == zero, "CO alpha(1, y)")
    n_y1 = n4.compose(x, one, s, q, t_var)
    d_y1 = d4.compose(x, one, s, q, t_var)
    w_y1 = w8p.compose(x, one, s, q, t_var)
    require(red(n_y1 - k2 * k2 * ux**4) == zero, "CO N(x, 1)")
    require(red(w_y1 * ux**4 - (x + 1) * d_y1 * d_y1) == zero, "CO alpha(x, 1) = 0")

    # Leading x-coefficients and match to MR11 Eqs. (28)-(29)
    def xc(poly, deg):
        return ring.from_dict({(0, int(e[1]), int(e[2]), int(e[3]), int(e[4])): c
                               for e, c in poly.terms() if int(e[0]) == deg})

    require(int(d4.degrees()[0]) == 8, "CO deg_x D4 = 8")
    require(int(ux_w8.degrees()[0]) == 10, "CO deg_x uxW8 = 10")
    require(int(fk6.degrees()[0]) == 7, "CO deg_x FK6 = 7")
    require(red(xc(d4, 8) - k2 * k2) == zero, "CO D4[x^8] = K2^2")
    require(red(xc(ux_w8, 10) - k2**4) == zero, "CO uxW8[x^10] = K2^4")
    require(red(xc(ux_w8, 9) - k2 * k2 * xc(d4, 7) + 4 * s * (s * s + q * t_var) * k2**3) == zero,
            "CO M leading coeff")
    require(red(2 * xc(d4, 7) * k2 * k2 - xc(ux_w8, 9)) == zero, "CO alpha = O(x^{-2})")
    j_num = red(4 * s * s * (s * s * q + t_var) * (s * s + q * t_var) + 2 * s * s * t_var * k2)
    require(red(xc(fk6, 7) - 2 * j_num * k2) == zero, "CO FK6[x^7] = 2 J_num K2")
    require(int(xc(fk6, 7).degrees()[1]) == 0, "CO FK6[x^7] independent of y")
    require(int(xc(ux_w8, 10).degrees()[1]) == 0, "CO uxW8[x^10] independent of y")

    m_28 = red(q * (delta - q) + s * (1 + s * s))
    j1_28 = red(delta * (1 + s + s * s - 4 * s * q * q)
                - q * (1 - s) * (1 - 3 * s + 3 * s * s) + 4 * s**4 * q)
    dels_2 = red(delta * (2 + s) + s * q * (3 + s))
    require(red(m_28 * k2 + 2 * s * s * (1 - 2 * s * s) * (s * s + q * t_var)) == zero,
            "CO M matches MR11 (28)")
    require(red(j1_28 * k2 * k2 - j_num * s * s * (1 - 2 * s * s)**2) == zero,
            "CO J1 matches MR11 (28)")
    require(red(4 * j1_28 - m_28 * m_28 * dels_2) == zero, "CO delta_S matches MR11 (29)")

    # Exact derivation D_s(f) = q * Delta_S * df/ds
    def d_s(poly):
        return red(q * delta * poly.derivative(2)
                   - s * delta * poly.derivative(3)
                   + ((-s * (1 - s) - q * q) * t_var + q * (2 * s - 3 * s * s)) * poly.derivative(4))

    require(d_s(q * q - (1 - s * s)) == zero, "CO D_s respects q^2 relation")
    require(d_s(t_var * t_var - q * (1 - s) * t_var - s * s * (1 - s)) == zero,
            "CO D_s respects T^2 relation")
    m_n = red(s * (s * s + q * t_var))
    m_d = red(t_var * t_var - s**4)
    e_n = red(t_var * t_var - s * s * q * q)
    require(red(j_num - m_n * m_n * dels_2) == zero, "CO J_num = 2 M_n^2 delta_S")
    require(red(2 * m_n * d_s(dels_2) * e_n
                + dels_2 * (d_s(e_n) * m_d - e_n * d_s(m_d))) == zero,
            "CO exact -2 mhat dS'/dS = gamma_0'")

    dmhat_num = red(d_s(m_n) * m_d - m_n * d_s(m_d))
    dds_num = d_s(dels_2)
    dds_q, r_dds = divmod(red(dds_num * conj_pos), 1 - 2 * s * s)
    require(r_dds == zero, "CO (1-2s^2) | (ddS * C_+)")
    # Since (T - s^2) * C_+ = s^4 (1 - 2 s^2), dds_q * (T - s^2) = s^4 * dds_num.
    require(red(dds_q * (t_var - s * s) - s**4 * dds_num) == zero,
            "CO dds_q * (T - s^2) = s^4 * dds_num")

    # Exact Q(sqrt(2)) limit at s0 = 1/sqrt(2)
    r2 = sp.sqrt(2)
    s0_sp = r2 / 2
    d0_sp = sp.Rational(3, 2) - r2 / 2
    t0_sp = sp.Rational(1, 2)
    req_expand_zero((1 - s0_sp) * (1 - s0_sp + 3 * s0_sp**2 + s0_sp**3) - d0_sp**2,
                    "CO Delta_S(s0) = 3/2 - sqrt(2)/2")
    req_expand_zero((d0_sp + s0_sp * (1 - s0_sp)) / 2 - t0_sp, "CO T(s0) = 1/2")
    req_expand_zero((d0_sp * (2 + s0_sp) + s0_sp * s0_sp * (3 + s0_sp)) / 2 - 2,
                    "CO delta_S(s0) = 2")
    en_q, r_en = divmod(red(e_n * conj_pos), 1 - 2 * s * s)
    ed_q, r_ed = divmod(red(m_d * conj_pos), 1 - 2 * s * s)
    require(r_en == zero and r_ed == zero, "CO E_n, E_d div (1-2s^2)")

    def eval_sp_s0(poly):
        acc = sp.Integer(0)
        for exp, coeff in poly.terms():
            ex, ey, es, eq, et = (int(v) for v in exp)
            require(ex == 0 and ey == 0, "eval_sp_s0 expects (s, q, T) poly")
            acc += sp.Integer(int(coeff)) * s0_sp**es * s0_sp**eq * t0_sp**et
        return sp.expand(acc)

    en0 = eval_sp_s0(en_q)
    ed0 = eval_sp_s0(ed_q)
    require(ed0 == sp.Rational(1, 4), "CO Ed_q(s0) = 1/4")
    req_expand_zero(en0 / ed0 - (6 - 4 * r2), "CO lim e^{gamma_0} = 6 - 4 sqrt(2)")
    req_expand_zero((6 - 4 * r2) * (3 + 2 * r2) / 2 - 1, "CO (6-4r2)^{-1} = (3+2r2)/2")
    req_expand_zero(2 * (r2 - 1)**2 - (6 - 4 * r2), "CO 2(sqrt(2)-1)^2 = 6 - 4 sqrt(2)")
    require(eval_sp_s0(dds_num) == sp.Integer(0), "CO delta_S'(s0) = 0")
    require(eval_sp_s0(m_d) == sp.Integer(0), "CO M_d(s0) = 0")
    req_expand_zero(eval_sp_s0(m_n) - (1 + r2) / 4, "CO M_n(s0) = (1 + sqrt(2))/4")

    # Exact Bernstein expansion of W8p in (a = x - 1 >= 0, t = 1 - y^2 in [0, 1])
    by_k = {}
    for exp, coeff in w8p.terms():
        ex, ey, es, eq, et = (int(v) for v in exp)
        require(ey % 2 == 0, "CO W8p even in y")
        by_k.setdefault(ey // 2, {})[(ex, 0, es, eq, et)] = coeff
    w8t = zero
    for k, d in by_k.items():
        w8t += ring.from_dict(d) * ((1 - y)**k if k else one)
    w8at = w8t.compose(1 + x, y, s, q, t_var)
    require(int(w8at.degrees()[0]) == 9 and int(w8at.degrees()[1]) == 4,
            "CO W8at degrees (9, 4)")
    cpoly_d = {}
    for exp, coeff in w8at.terms():
        i, j, es, eq, et = (int(v) for v in exp)
        cpoly_d.setdefault((i, j), {})[(0, 0, es, eq, et)] = coeff
    cpoly = {k: ring.from_dict(v) for k, v in cpoly_d.items()}

    def to_horner(poly):
        g = {}
        for exp, coeff in poly.terms():
            ex, ey, es, eq, et = (int(v) for v in exp)
            require(ex == 0 and ey == 0 and eq in (0, 1) and et in (0, 1),
                    "to_horner expects reduced (s, q, T) poly")
            g.setdefault((eq, et), {})[es] = int(coeff)
        return [(k[0], k[1], [d.get(r, 0) for r in range(max(d) + 1)])
                for k, d in sorted(g.items())]

    def eval_h(h, sa, qa, ta):
        res = arb(0)
        for eq, et, cs in h:
            acc = arb(0)
            for c in reversed(cs):
                acc = acc * sa + c
            if eq:
                acc = acc * qa
            if et:
                acc = acc * ta
            res += acc
        return res

    # Verify exact reconstruction of 12 * W8at from the 50 Bernstein coefficients,
    # and strip exact powers s^{max(0, 4-i-k)} and (T - s^2)^{max(0, i-5)}.
    bern_h = []
    recon = zero
    for i in range(10):
        for k in range(5):
            bp = zero
            for j in range(k + 1):
                wt = 12 * binom(k, j) // binom(4, j)
                bp += wt * cpoly.get((i, j), zero)
            bp = red(bp)
            recon += bp * binom(4, k) * (x**i) * (y**k) * ((1 - y)**(4 - k))
            ms = max(0, 4 - i - k)
            mt = max(0, i - 5)
            cur = bp
            for _ in range(ms):
                cur, rr = divmod(cur, s)
                require(rr == zero, f"CO s divides b_({i},{k})")
            for _ in range(mt):
                cur, rr = divmod(red(cur * conj_pos), 1 - 2 * s * s)
                require(rr == zero, f"CO (1-2s^2) divides b_({i},{k})*C_+")
                cur, rr = divmod(cur, s**4)
                require(rr == zero, f"CO s^4 divides b_({i},{k}) quotient")
            # Directly verify cur * s^ms * (T - s^2)^mt == bp in the quotient ring.
            require(red(cur * (s**ms) * ((t_var - s * s)**mt) - bp) == zero,
                    f"CO exact factorization b_({i},{k})")
            bern_h.append(to_horner(cur))
    require(red(recon - 12 * w8at) == zero, "CO Bernstein reconstruction of 12*W8at")

    h_dmhat = to_horner(dmhat_num)
    h_dds_lo = to_horner(dds_num)
    h_dds_hi = to_horner(dds_q)

    # Certified 256-subinterval cover of [0, 1/sqrt(2)]
    n_sub = 256
    s_end = arb(1) / arb(2).sqrt()
    req_contains(s_end * s_end * arb(2), arb(1), "CO s_end encloses 1/sqrt(2)")
    nodes = [s_end * arb(idx) / arb(n_sub) for idx in range(n_sub + 1)]
    req_contains(nodes[0], arb(0), "CO cover starts at 0")
    req_contains(nodes[n_sub], s_end, "CO cover ends at 1/sqrt(2)")
    for idx in range(n_sub):
        sa = nodes[idx].union(nodes[idx + 1])
        req_contains(sa, nodes[idx], f"CO box {idx} covers left")
        req_contains(sa, nodes[idx + 1], f"CO box {idx} covers right")
        qa = (arb(1) - sa * sa).sqrt()
        da = ((arb(1) - sa) * (arb(1) - sa + arb(3) * sa * sa + sa * sa * sa)).sqrt()
        ta = (da + qa * (arb(1) - sa)) / arb(2)
        req_pos(eval_h(h_dmhat, sa, qa, ta), f"CO mhat' > 0 box {idx}")
        if idx < n_sub // 2:
            req_pos(eval_h(h_dds_lo, sa, qa, ta), f"CO dS' > 0 box {idx}")
        else:
            req_pos(sa, f"CO s > 0 box {idx}")
            req_pos(eval_h(h_dds_hi, sa, qa, ta), f"CO s^4 dS'/(T-s^2) > 0 box {idx}")
        for bi, h in enumerate(bern_h):
            req_pos(eval_h(h, sa, qa, ta), f"CO bern {bi} > 0 box {idx}")

    # Exact large-d series via exact Fraction truncated power series (s -> 0)
    ord_n = 8
    qp = ps_sqrt([1, 0, -1], ord_n)
    d2p = ps_mul([1, -1], [1, -1, 3, 1], ord_n)
    dp = ps_sqrt(d2p, ord_n)
    tp = ps_scale(Fraction(1, 2), ps_add(dp, ps_mul(qp, [1, -1], ord_n), ord_n), ord_n)
    t2p = ps_mul(tp, tp, ord_n)
    edp = ps_sub(t2p, [0, 0, 0, 0, 1], ord_n)
    enp = ps_sub(t2p, ps_mul([0, 0, 1], [1, 0, -1], ord_n), ord_n)
    mnp = ps_mul([0, 1], ps_add([0, 0, 1], ps_mul(qp, tp, ord_n), ord_n), ord_n)
    mhat_p = ps_mul(mnp, ps_inv(edp, ord_n), ord_n)
    ds_p = ps_scale(Fraction(1, 2),
                    ps_add(ps_mul(dp, [2, 1], ord_n),
                           ps_mul(ps_mul([0, 1], qp, ord_n), [3, 1], ord_n), ord_n),
                    ord_n)
    sqrt_ds = ps_sqrt(ds_p, ord_n)
    ws_p = ps_scale(Fraction(1, 2), ps_mul(mhat_p, sqrt_ds, ord_n), ord_n)
    sw_p = ps_revert(ws_p, ord_n)
    eg0_p = ps_mul(enp, ps_inv(edp, ord_n), ord_n)
    # w * F(w) = 2 w / sqrt(dS(s(w))) - (1/4) ln(eg0(s(w)))
    inv_sds_w = ps_compose(ps_inv(sqrt_ds, ord_n), sw_p, ord_n)
    log_eg0_w = ps_compose(ps_log(eg0_p, ord_n), sw_p, ord_n)
    wf_p = ps_sub(ps_scale(2, ps_mul([0, 1], inv_sds_w, ord_n), ord_n),
                  ps_scale(Fraction(1, 4), log_eg0_w, ord_n), ord_n)
    co_coeffs = wf_p[:7]
    require(co_coeffs == [
        Fraction(0), Fraction(2), Fraction(-1), Fraction(1),
        Fraction(2), Fraction(-77, 4), Fraction(274, 3)],
        "CO large-d series (got " + str(co_coeffs) + ")")
    print(f"[PASS] Block 8a: corotating KC exact PDEs, 50x{n_sub} Bernstein + monotonicity, "
          f"w^5 coeff = {co_coeffs[6]}")

    # Certified limiting slope and Table 2
    sqrt2 = arb(2).sqrt()
    slope0 = ((arb(3) + arb(2) * sqrt2) / arb(2)).log() / arb(4)
    print("CO limiting slope (1/4) ln((3 + 2 sqrt(2))/2) = " + fmt_arb_fixed(slope0, 10))
    print("CO limiting b_2 = ln(6 - 4 sqrt(2)) = " + fmt_arb_fixed(-arb(4) * slope0, 10))
    print("TABLE 2: Corotating N=2, J1 = 1, J2 = 1 (256-bit arb, strictly rounded)")
    print("d | s | b_2 | force | dF_dd | F | DO_M | DO_q1 | DO_F1 | DO_dMdL")

    def eval_co(sa):
        qa = (arb(1) - sa * sa).sqrt()
        da = ((arb(1) - sa) * (arb(1) - sa + arb(3) * sa * sa + sa * sa * sa)).sqrt()
        ta = (da + qa * (arb(1) - sa)) / arb(2)
        s2a = sa * sa
        ed = ta * ta - s2a * s2a
        en = ta * ta - s2a * (arb(1) - s2a)
        mh = sa * (s2a + qa * ta) / ed
        dels = (da * (arb(2) + sa) + sa * qa * (arb(3) + sa)) / arb(2)
        sds = dels.sqrt()
        d_val = arb(2) / (mh * sds)
        b2_val = (en / ed).log()
        f_val = arb(2) / sds - d_val * b2_val / arb(4)
        force_val = (ed / en - arb(1)) / arb(4)
        return d_val, b2_val, force_val, f_val

    hi_init = Fraction(isqrt_floor(2 * (4**120)) // 2, 2**120)
    require(2 * hi_init * hi_init < Fraction(1), "CO hi_init < 1/sqrt(2)")
    lo_init = Fraction(1, 2**60)
    d_co_list = [
        ("10^-3", Fraction(1, 1000), "-", "-", "-", "-"),
        ("10^-2", Fraction(1, 100), "-", "-", "-", "-"),
        ("0.1", Fraction(1, 10), "1.45", "-1.00", "0.430", "0.247"),
        ("1", Fraction(1), "1.62", "-0.53", "0.174", "0.133"),
        ("2", Fraction(2), "1.72", "-0.30", "0.088", "0.074"),
        ("3", Fraction(3), "1.78", "-0.20", "0.054", "0.047"),
        ("4", Fraction(4), "1.82", "-0.14", "0.038", "0.032"),
        ("5", Fraction(5), "1.84", "-0.11", "0.028", "0.023"),
        ("6", Fraction(6), "1.86", "-0.082", "0.021", "0.017"),
        ("7", Fraction(7), "1.88", "-0.067", "0.017", "0.013"),
        ("8", Fraction(8), "1.89", "-0.052", "0.013", "0.011"),
    ]
    prev_f = sqrt2
    for label, df, do_m, do_q, do_f, do_dm in d_co_list:
        t_arb = arb_frac(df)
        lo = lo_init
        hi = hi_init
        req_lt(t_arb, eval_co(arb_frac(lo))[0], "CO init lo " + label)
        req_lt(eval_co(arb_frac(hi))[0], t_arb, "CO init hi " + label)
        for _ in range(200):
            mid = (lo + hi) / 2
            dm = eval_co(arb_frac(mid))[0]
            if dm > t_arb:
                lo = mid
            elif dm < t_arb:
                hi = mid
            else:
                break
        req_lt(t_arb, eval_co(arb_frac(lo))[0], "CO s lower bracket " + label)
        req_lt(eval_co(arb_frac(hi))[0], t_arb, "CO s upper bracket " + label)
        sb = arb_frac(lo).union(arb_frac(hi))
        d_b, b2_b, force_b, f_b = eval_co(sb)
        req_contains(d_b, t_arb, "CO d(s) contains target " + label)
        df_b = -b2_b / arb(4)
        req_lt(sqrt2, f_b, "CO F > sqrt(2) at " + label)
        req_lt(f_b, arb(2), "CO F < 2 at " + label)
        req_lt(f_b, sqrt2 + slope0 * t_arb, "CO F < concavity ub at " + label)
        req_lt(prev_f, f_b, "CO F strictly increasing at " + label)
        prev_f = f_b
        if t_arb <= sqrt2:
            ln32 = arb(32).log()
            ub_12 = sqrt2 + t_arb * (arb(25) * arb(2) / arb(64) + arb(5)
                                     + arb(37) * ln32 * ln32 / arb(24))
            req_lt(f_b, ub_12, "CO F < Thm 1.2(a) at " + label)
        print(f"{label} | {fmt_arb_fixed(sb, 10)} | {fmt_arb_fixed(b2_b, 10)} | "
              f"{fmt_arb_fixed(force_b, 10)} | {fmt_arb_fixed(df_b, 10)} | "
              f"{fmt_arb_fixed(f_b, 10)} | {do_m} | {do_q} | {do_f} | {do_dm}")
    print("[PASS] Block 8b: corotating Table 2 certified")


def main():
    flint_ctx.prec = 256
    block1_hyperboloid()
    block2_extreme_kerr()
    block3_weyl_and_upper_bounds()
    block4_axis_carleman_tangent()
    block5_inner_variation()
    block6_ernst_reduction()
    block7_counterrotating()
    block8_corotating()
    print(f"ALL CHECKS PASSED ({CHECKS} checks verified).")


if __name__ == "__main__":
    main()
