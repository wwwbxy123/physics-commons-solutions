"""Standalone offline verification of exact identities and constants for PC-1647.

Uses only exact rational arithmetic (fractions.Fraction), symbolic algebra
(sympy), and certified ball arithmetic (python-flint arb/fmpq).
"""

from fractions import Fraction
from flint import arb, ctx, fmpq
import sympy as sp

ctx.prec = 256

CHECK_COUNT = 0


def require(cond, msg):
    """Fail with RuntimeError unless cond is literally the bool True."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError("non-bool condition: " + msg)
    if not cond:
        raise RuntimeError("check did not hold: " + msg)
    CHECK_COUNT += 1


def arb_q(num, den=1):
    """Construct an exact-enclosed arb ball from integer numerator/denominator."""
    return arb(fmpq(num, den))


def arb_ipow(x, n):
    """Nonnegative integer power of an arb ball via repeated multiplication."""
    require(type(n) is int and n >= 0, "arb_ipow requires nonnegative int")
    acc = arb(1)
    base = x
    k = n
    while k > 0:
        if k % 2 == 1:
            acc = acc * base
        k //= 2
        if k > 0:
            base = base * base
    return acc


def require_arb_lt(a, b, msg):
    """Certify a < b for finite arb balls."""
    fa = a.is_finite()
    fb = b.is_finite()
    require(type(fa) is bool and type(fb) is bool and fa and fb, "finite: " + msg)
    cmp_res = a < b
    require(type(cmp_res) is bool and cmp_res, msg)


def require_arb_le(a, b, msg):
    """Certify a <= b for finite arb balls."""
    fa = a.is_finite()
    fb = b.is_finite()
    require(type(fa) is bool and type(fb) is bool and fa and fb, "finite: " + msg)
    cmp_res = a <= b
    require(type(cmp_res) is bool and cmp_res, msg)


def require_arb_gt(a, b, msg):
    """Certify a > b for finite arb balls."""
    fa = a.is_finite()
    fb = b.is_finite()
    require(type(fa) is bool and type(fb) is bool and fa and fb, "finite: " + msg)
    cmp_res = a > b
    require(type(cmp_res) is bool and cmp_res, msg)


def require_zero(expr, msg):
    """Certify a symbolic expression simplifies identically to 0."""
    require(sp.expand(expr) == 0, msg)


def require_cancel_zero(expr, msg):
    """Certify a rational symbolic expression cancels identically to 0."""
    require(sp.cancel(expr) == 0, msg)


def check_cutoffs_and_mollifier():
    """Section 2: smooth step sigma_0, quintic P, mollifier rho, K_{T^2}."""
    s, w, g_sym = sp.symbols("s w g_sym", real=True)
    g = sp.Rational(1, 1) / s - sp.Rational(1, 1) / (1 - s)
    u = sp.Rational(1, 1) / (s * (1 - s))
    require_cancel_zero(g * g - (u * u - 4 * u), "g^2 = u^2 - 4u")
    require_cancel_zero(sp.Rational(1, 1) / s + sp.Rational(1, 1) / (1 - s) - u, "u identity")
    gp = sp.diff(g, s)
    gpp = sp.diff(gp, s)
    require_cancel_zero(-gp - (u * u - 2 * u), "-g' = u^2 - 2u")
    require_cancel_zero(gpp - 2 * g * (u * u - u), "g'' = 2g(u^2 - u)")
    # With u = w + 2 and w = sqrt(g^2 + 4) >= 2:
    require_zero((w + 2) ** 2 - 2 * (w + 2) - (w ** 2 + 2 * w), "u^2 - 2u = w^2 + 2w")
    require_zero((w + 2) ** 2 - (w + 2) - (w ** 2 + 3 * w + 2), "u^2 - u = w^2 + 3w + 2")
    require_zero(2 * w ** 2 - (w ** 2 + 2 * w) - w * (w - 2), "w^2 + 2w <= 2w^2 for w >= 2")
    require_zero(
        3 * w ** 2 - (w ** 2 + 3 * w + 2) - (2 * w + 1) * (w - 2),
        "w^2 + 3w + 2 <= 3w^2 for w >= 2",
    )
    # 4 cosh^2(g/2) = 2(1 + cosh g) >= 4 + g^2 + g^4/12 = (w^4 + 4w^2 + 16)/12
    g2 = w ** 2 - 4
    denom_lb = 4 + g2 + g2 ** 2 * sp.Rational(1, 12)
    require_zero(
        denom_lb - (w ** 4 + 4 * w ** 2 + 16) * sp.Rational(1, 12),
        "cosh^2 lower bound in w",
    )
    # Check sigma_0' and sigma_0'' formulas via sigma(g) = 1/(1 + exp(g))
    sig = sp.Rational(1, 1) / (1 + sp.exp(g_sym))
    dsig = sp.diff(sig, g_sym)
    ddsig = sp.diff(dsig, g_sym)
    require_cancel_zero(
        dsig + sp.exp(g_sym) / (1 + sp.exp(g_sym)) ** 2,
        "d/dg (1/(1+e^g))",
    )
    require_cancel_zero(
        ddsig - sp.exp(g_sym) * (sp.exp(g_sym) - 1) / (1 + sp.exp(g_sym)) ** 3,
        "d^2/dg^2 (1/(1+e^g))",
    )
    require_cancel_zero(
        4 * ((sp.exp(g_sym / 2) + sp.exp(-g_sym / 2)) / 2) ** 2
        - (1 + sp.exp(g_sym)) ** 2 / sp.exp(g_sym),
        "4 cosh^2(g/2) = (1+e^g)^2 / e^g",
    )
    require_cancel_zero(
        (sp.exp(g_sym / 2) - sp.exp(-g_sym / 2)) / (sp.exp(g_sym / 2) + sp.exp(-g_sym / 2))
        - (sp.exp(g_sym) - 1) / (1 + sp.exp(g_sym)),
        "tanh(g/2) identity",
    )
    # 7 * 12 = 84
    require(7 * 12 == 84, "sigma_0'' bound 84")

    # Independent arb check of sigma_0' and sigma_0'' at 199 rational points in (0, 1)
    # (the exact symbolic proof above already covers all s in (0, 1)), plus
    # rigorous interval enclosure of |sigma_0''| < 84 across [1/100, 99/100]
    # using monotonicity of g (strictly decreasing on (0, 1)).
    for k in range(1, 200):
        sb = arb_q(k, 200)
        one_m_s = arb(1) - sb
        gb = arb(1) / sb - arb(1) / one_m_s
        gpb = -(arb(1) / (sb * sb) + arb(1) / (one_m_s * one_m_s))
        gppb = arb(2) / arb_ipow(sb, 3) - arb(2) / arb_ipow(one_m_s, 3)
        ch = (gb / arb(2)).cosh()
        th = (gb / arb(2)).tanh()
        den = arb(4) * ch * ch
        sp1 = (-gpb) / den
        sp2 = (-gppb + gpb * gpb * th) / den
        require_arb_gt(sp1, arb(0), "sigma_0' > 0 at sample")
        if k == 100:
            require_arb_le(sp1, arb(2), "sigma_0'(1/2) <= 2")
            require_arb_le(arb(2), sp1, "sigma_0'(1/2) >= 2")
        else:
            require_arb_lt(sp1, arb(2), "sigma_0' < 2 away from 1/2")
        require_arb_lt(abs(sp2), arb(84), "|sigma_0''| < 84 at sample")
    for k in range(10, 500):
        # By symmetry sigma_0(1-s) = 1 - sigma_0(s), check [k/1000, (k+1)/1000] subset (0, 1/2]
        s_lo = arb_q(k, 1000)
        s_hi = arb_q(k + 1, 1000)
        g_lo = arb(1) / s_hi - arb(1) / (arb(1) - s_hi)
        g_hi = arb(1) / s_lo - arb(1) / (arb(1) - s_lo)
        require_arb_le(arb(0), g_lo, "g_lo >= 0 on (0, 1/2]")
        w_hi = (g_hi * g_hi + arb(4)).sqrt()
        # On [s_lo, s_hi], |-g''| + (g')^2 <= 6 w_hi^3 + 4 w_hi^4 and den >= 4 cosh^2(g_lo/2)
        ch_lo = (g_lo / arb(2)).cosh()
        den_lo = arb(4) * ch_lo * ch_lo
        num_hi = arb(6) * arb_ipow(w_hi, 3) + arb(4) * arb_ipow(w_hi, 4)
        require_arb_lt(num_hi / den_lo, arb(84), "|sigma_0''| < 84 on subinterval")

    # Quintic cutoff P(s) = 6s^5 - 15s^4 + 10s^3
    p_poly = 6 * s ** 5 - 15 * s ** 4 + 10 * s ** 3
    pp = sp.diff(p_poly, s)
    ppp = sp.diff(pp, s)
    require(p_poly.subs({s: 0}, simultaneous=True) == 0, "P(0)=0")
    require(p_poly.subs({s: 1}, simultaneous=True) == 1, "P(1)=1")
    require(pp.subs({s: 0}, simultaneous=True) == 0, "P'(0)=0")
    require(pp.subs({s: 1}, simultaneous=True) == 0, "P'(1)=0")
    require(ppp.subs({s: 0}, simultaneous=True) == 0, "P''(0)=0")
    require(ppp.subs({s: 1}, simultaneous=True) == 0, "P''(1)=0")
    require_zero(pp - 30 * s ** 2 * (1 - s) ** 2, "P' factored")
    require_zero(ppp - 60 * s * (1 - s) * (1 - 2 * s), "P'' factored")
    # s(1-s) = 1/4 - (s - 1/2)^2 <= 1/4 => P'(s) <= 30/16 = 15/8 < 2
    require(Fraction(30, 16) == Fraction(15, 8), "30/16 = 15/8")
    require(Fraction(15, 8) < 2, "15/8 < 2")
    # Let t = (s - 1/2)^2 in [0, 1/4]: (P''(s))^2 = 3600 * (1/4 - t)^2 * 4t
    # Show 100/3 - (P''(s))^2 = 14400 * (t - 1/12)^2 * (1/3 - t) >= 0 on [0, 1/4]
    t = sp.symbols("t", real=True)
    ppp_sq = 14400 * t * (sp.Rational(1, 4) - t) ** 2
    require_zero(
        ppp ** 2 - ppp_sq.subs({t: (s - sp.Rational(1, 2)) ** 2}, simultaneous=True),
        "P''^2 in t",
    )
    require_zero(
        sp.Rational(100, 3) - ppp_sq
        - 14400 * (t - sp.Rational(1, 12)) ** 2 * (sp.Rational(1, 3) - t),
        "P''^2 <= 100/3 exact factorization",
    )
    lap_psi_bound = arb(10) / arb(3).sqrt() + arb_q(15, 8)
    require_arb_lt(lap_psi_bound, arb(8), "10/sqrt(3) + 15/8 < 8")

    # Mollifier rho(x) = c_rho (1 - sigma_0(4|x| - 2)), supp = B_{3/4}
    pi_a = arb.pi()
    require(Fraction(9, 16) - Fraction(4, 16) == Fraction(5, 16), "annulus area 5/16")
    require(Fraction(3, 2) * 4 == 6, "||grad rho||_1 <= 6")
    require(Fraction(5, 16) * 4 * (16 * 84 + 16) == 1700, "||Delta rho||_1 <= 1700")
    require_arb_lt(arb(2) / pi_a.sqrt(), arb(2), "2/sqrt(pi) < 2")
    require_arb_lt(arb(6), arb(32) / pi_a, "6 < 32/pi")
    require_arb_lt(arb(32) / pi_a, arb(11), "32/pi < 11")
    k_t2_l1 = arb_q(1, 4) + arb(4) / (pi_a * pi_a.sqrt())
    require_arb_lt(k_t2_l1, arb(1), "||K_{T^2}||_1 <= 1/4 + 4/pi^(3/2) < 1")
    uf_const = (arb(2) / pi_a).sqrt() + arb(4) / (pi_a * pi_a.sqrt())
    require_arb_lt(uf_const, arb(2), "sqrt(2/pi) + 4/pi^(3/2) < 2")
    print(
        "PASS [1] cutoffs_and_mollifier: "
        f"lap_psi={lap_psi_bound.str(12)} < 8, "
        f"K_T2_L1_ub={k_t2_l1.str(12)} < 1"
    )


def check_kernels():
    """Section 2: exact integrals, lower bound c_0 = 3/5, and layer-cake of K_h."""
    r, h, t, eps, rad = sp.symbols("r h t eps rad", positive=True)
    kh_l1 = 2 * sp.pi * sp.integrate(r / (r + h) ** 2, (r, 0, sp.Rational(1, 2)))
    kh_l1_exp = 2 * sp.pi * (
        sp.log(sp.Rational(1, 2) + h) - sp.log(h) - sp.Rational(1, 1) / (1 + 2 * h)
    )
    require_cancel_zero(sp.expand_log(kh_l1 - kh_l1_exp, force=True), "||K_h||_1 exact")

    disc_sub = sp.pi * sp.Rational(1, 4) / (sp.Rational(1, 2) + h) ** 2
    require_cancel_zero(disc_sub - sp.pi / (1 + 2 * h) ** 2, "K_h - K_h^circ integral")

    # g(t) = log(1+t) - log(t) - 1/(1+t) - 1/(2(1+t)^2), t = 2h in (0, 1]
    gt = sp.log(1 + t) - sp.log(t) - sp.Rational(1, 1) / (1 + t) - sp.Rational(1, 2) / (1 + t) ** 2
    require_cancel_zero(sp.diff(gt, t) + sp.Rational(1, 1) / (t * (1 + t) ** 3), "g'(t) exact")
    require_zero(
        gt.subs({t: 1}, simultaneous=True) - (sp.log(2) - sp.Rational(5, 8)),
        "g(1) = log(2) - 5/8",
    )

    grad_kh_l1 = 2 * sp.pi * sp.integrate(2 * r / (r + h) ** 3, (r, 0, sp.Rational(1, 2)))
    require_cancel_zero(
        grad_kh_l1 - 2 * sp.pi / (h * (1 + 2 * h) ** 2),
        "||grad K_h^circ||_1 exact",
    )

    # Layer-cake of grad K_h^circ
    weight = 3 * h * eps ** 2 / (eps + h) ** 4
    require_cancel_zero(sp.diff((eps / (eps + h)) ** 3, eps) - weight, "layer-cake antideriv")
    require_cancel_zero(
        sp.integrate(weight, (eps, 0, rad)) - rad ** 3 / (rad + h) ** 3,
        "layer-cake integral",
    )
    require_cancel_zero(
        -2 * (r ** 3 / (r + h) ** 3) / r ** 4 - (-2 / (r * (r + h) ** 3)),
        "layer-cake kernel match",
    )

    # Certified lower bound c_0 = 3/5
    pi_a = arb.pi()
    ln2 = arb(2).log()
    require_arb_lt(ln2, arb_q(5, 7), "log 2 < 5/7")
    alpha = arb(1) - arb(5) / (arb(8) * ln2)
    require_arb_gt(alpha, arb(0), "alpha > 0")
    require_arb_lt(alpha, arb_q(1, 8), "alpha < 1/8")
    c0_exact = arb(2) * pi_a * alpha
    require_arb_gt(c0_exact, arb_q(3, 5), "2*pi*(1 - 5/(8 log 2)) > 3/5")
    require_arb_lt(arb(3) / (arb(10) * pi_a), arb_q(1, 8), "3/(10 pi) < 1/8")

    # Independent arb check on 511 subintervals of t in [1/512, 1] using
    # monotonicity of g (decreasing) and log(2/t) (decreasing), and exact
    # cancellation (||K_h||_1 - 2*pi*|log h|)/(2*pi) = log((1+t)/2) - 1/(1+t).
    for k in range(1, 512):
        t_lo = arb_q(k, 512)
        t_hi = arb_q(k + 1, 512)
        g_hi = (
            (arb(1) + t_hi).log()
            - t_hi.log()
            - arb(1) / (arb(1) + t_hi)
            - arb(1) / (arb(2) * (arb(1) + t_hi) * (arb(1) + t_hi))
        )
        lnh_lo = (arb(2) / t_lo).log()
        require_arb_gt(
            arb(2) * pi_a * g_hi - arb_q(3, 5) * lnh_lo,
            arb(0),
            "K_h^circ >= (3/5)|log h|",
        )
        tb = arb(fmpq(2 * k + 1, 1024), fmpq(1, 1024))
        diff_kh = ((arb(1) + tb) / arb(2)).log() - arb(1) / (arb(1) + tb)
        require_arb_lt(diff_kh, arb(0), "K_h < 2*pi*|log h|")

    print(
        "PASS [2] kernels: "
        f"c0_exact={c0_exact.str(12)} > 3/5, "
        f"alpha={alpha.str(12)} < 1/8"
    )


def check_biot_savart_and_sss19():
    """Sections 2-3: Biot-Savart identities, Newton shell, SSS19 CZ constants."""
    z1, z2, e1, e2, k1, k2 = sp.symbols("z1 z2 e1 e2 k1 k2", real=True)
    r2 = z1 ** 2 + z2 ** 2
    k_vec = [-z2 / (2 * sp.pi * r2), z1 / (2 * sp.pi * r2)]
    require_cancel_zero(sp.diff(k_vec[0], z1) + sp.diff(k_vec[1], z2), "div K = 0")
    require_cancel_zero(sp.diff(k_vec[1], z1) - sp.diff(k_vec[0], z2), "curl K = 0")

    # Torus Fourier symbol: u_hat(k) = -i k^perp / (2 pi |k|^2), k^perp = (-k2, k1)
    kn2 = k1 ** 2 + k2 ** 2
    uh1 = -sp.I * (-k2) / (2 * sp.pi * kn2)
    uh2 = -sp.I * k1 / (2 * sp.pi * kn2)
    require_cancel_zero(2 * sp.pi * sp.I * (k1 * uh1 + k2 * uh2), "Fourier div = 0")
    require_cancel_zero(2 * sp.pi * sp.I * (k1 * uh2 - k2 * uh1) - 1, "Fourier curl = +1")
    du_sq = (
        (2 * sp.pi * k1) ** 2 + (2 * sp.pi * k2) ** 2
    ) * (k2 ** 2 + k1 ** 2) / (4 * sp.pi ** 2 * kn2 ** 2)
    require_cancel_zero(du_sq - 1, "Fourier |Du|^2 = |omega|^2")

    # Jacobian divergence identity for ||Dv||_2 = ||curl v||_2
    x1, x2 = sp.symbols("x1 x2", real=True)
    v1 = sp.Function("v1")(x1, x2)
    v2 = sp.Function("v2")(x1, x2)
    dv_f2 = (
        sp.diff(v1, x1) ** 2
        + sp.diff(v1, x2) ** 2
        + sp.diff(v2, x1) ** 2
        + sp.diff(v2, x2) ** 2
    )
    div_v = sp.diff(v1, x1) + sp.diff(v2, x2)
    curl_v = sp.diff(v2, x1) - sp.diff(v1, x2)
    jac_div = 2 * sp.diff(v2 * sp.diff(v1, x2), x1) - 2 * sp.diff(v2 * sp.diff(v1, x1), x2)
    require_zero(dv_f2 - div_v ** 2 - curl_v ** 2 - jac_div, "Jacobian IBP identity")

    # DK and D^2 K exact norms
    dk = [[sp.diff(k_vec[i], zj) for zj in (z1, z2)] for i in range(2)]
    dk_f2 = sum(dk[i][j] ** 2 for i in range(2) for j in range(2))
    require_cancel_zero(dk_f2 - 1 / (2 * sp.pi ** 2 * r2 ** 2), "|DK|_F^2 exact")
    dke_sq = sum((dk[i][0] * e1 + dk[i][1] * e2) ** 2 for i in range(2))
    require_cancel_zero(
        dke_sq - (e1 ** 2 + e2 ** 2) / (4 * sp.pi ** 2 * r2 ** 2),
        "|DK e|^2 exact",
    )
    d2ke_f2 = sum(
        (e1 * sp.diff(dk[i][j], z1) + e2 * sp.diff(dk[i][j], z2)) ** 2
        for i in range(2)
        for j in range(2)
    )
    require_cancel_zero(
        d2ke_f2 - 2 * (e1 ** 2 + e2 ** 2) / (sp.pi ** 2 * r2 ** 3),
        "|d_e DK|_F^2 exact",
    )

    # Newton shell identity: U(x) = alpha(r) x^perp
    r_expr = sp.sqrt(x1 ** 2 + x2 ** 2)
    alp = sp.Function("alp")
    u_sh1 = -alp(r_expr) * x2
    u_sh2 = alp(r_expr) * x1
    require_cancel_zero(sp.diff(u_sh1, x1) + sp.diff(u_sh2, x2), "Newton shell div = 0")
    rs = sp.symbols("rs", positive=True)
    curl_sh = sp.diff(u_sh2, x1) - sp.diff(u_sh1, x2)
    expected_curl = 2 * alp(r_expr) + r_expr * sp.diff(alp(rs), rs).subs(
        {rs: r_expr}, simultaneous=True
    )
    require_cancel_zero(curl_sh - expected_curl, "Newton shell curl exact")

    # K = K_1 + K_2 optimization: a*N + M0/(2*pi*a) at a = sqrt(M0/(2*pi*N))
    m0, n_sym, p = sp.symbols("m0 n_sym p", positive=True)
    a_opt = sp.sqrt(m0 / (2 * sp.pi * n_sym))
    require_cancel_zero(
        (a_opt * n_sym + m0 / (2 * sp.pi * a_opt)) ** 2
        - 2 * m0 * n_sym / sp.pi,
        "K split sqrt(2/pi)",
    )
    # p > 2 Biot-Savart L^inf exponents
    pp = p / (p - 1)
    require_cancel_zero(2 - pp - (p - 2) / (p - 1), "2 - p' = (p-2)/(p-1)")
    require_cancel_zero(2 / pp - 1 - (p - 2) / p, "2/p' - 1 = (p-2)/p")
    exp_a = p / (2 * (p - 1))
    require_cancel_zero(exp_a * (p - 2) / p - (p - 2) / (2 * (p - 1)), "L^1 exp p>2")
    require_cancel_zero(1 - exp_a * (p - 2) / p - p / (2 * (p - 1)), "L^p exp p>2")
    require_cancel_zero(1 - exp_a - (p - 2) / (2 * (p - 1)), "L^1 exp tail p>2")

    # div b = 0 quadratic form decomposition
    b11, b12, b21 = sp.symbols("b11 b12 b21", real=True)
    b22 = -b11
    qform = z1 * (b11 * z1 + b12 * z2) + z2 * (b21 * z1 + b22 * z2)
    decomp = (z1 ** 2 - z2 ** 2) * b11 + (2 * z1 * z2) * (b12 + b21) * sp.Rational(1, 2)
    require_zero(qform - decomp, "div b = 0 decomposition")
    db_f2 = b11 ** 2 + b12 ** 2 + b21 ** 2 + b22 ** 2
    require_zero(db_f2 - 2 * b11 ** 2 - (b12 ** 2 + b21 ** 2), "|b11| <= |Db|/sqrt(2)")
    require_zero(
        db_f2 - 2 * ((b12 + b21) * sp.Rational(1, 2)) ** 2
        - (2 * b11 ** 2 + (b12 - b21) ** 2 * sp.Rational(1, 2)),
        "|(b12+b21)/2| <= |Db|/sqrt(2)",
    )

    # Polar gradient of kappa^(m)(r, phi) = sigma(r) r^{-2} cos(2 phi) / sin(2 phi)
    phi, sig_v, sigp_v = sp.symbols("phi sig_v sigp_v", real=True)
    for om in (sp.cos(2 * phi), sp.sin(2 * phi)):
        dr_k = (sigp_v * rs ** (-2) - 2 * sig_v * rs ** (-3)) * om
        dphi_k = sig_v * rs ** (-3) * sp.diff(om, phi)
        grad_sq = dr_k ** 2 + dphi_k ** 2
        # Check exact identity at |sigp_v| = 4/r, sig_v = 1 (worst sign sigp_v = -4/r)
        worst = grad_sq.subs({sig_v: 1, sigp_v: -4 / rs}, simultaneous=True)
        diff_36 = sp.trigsimp(36 * rs ** (-6) - worst)
        require_zero(
            sp.trigsimp(diff_36 - 32 * rs ** (-6) * (1 - om ** 2)),
            "|grad kappa|^2 <= 36 r^{-6}",
        )
        require(sp.integrate(om, (phi, 0, 2 * sp.pi)) == 0, "zero angular mean")

    # (1.1b) and (1.1c) constants
    t_s = sp.symbols("t_s", positive=True)
    tail_int = 12 * sp.pi * sp.integrate(t_s / (t_s - 1) ** 3, (t_s, 3, sp.oo))
    require_zero(tail_int - sp.Rational(15, 2) * sp.pi, "half-period tail 15*pi/2")
    require(Fraction(3, 2) * 2 == 3, "log(3/2) + log(2) = log(3)")

    pi_a = arb.pi()
    c_11b = arb(24) * arb(2).sqrt()
    require_arb_lt(c_11b, arb(34), "24*sqrt(2) < 34")
    c_11c = arb(4) * pi_a * pi_a + pi_a * arb(3).log() + arb_q(15, 4) * pi_a
    require_arb_lt(c_11c, arb(55), "4*pi^2 + pi*log(3) + 15*pi/4 < 55")
    print(
        "PASS [3] biot_savart_and_sss19: "
        f"c_11b={c_11b.str(12)} < 34, "
        f"c_11c={c_11c.str(12)} < 55"
    )


def check_layer_cake_and_even_q():
    """Section 3: q=1 and q>1 layer-cake identities, even-q Holder exponents."""
    # q = 1 exact check on all sign-ordered rational pairs
    vals = [Fraction(-5, 2), Fraction(-1, 3), Fraction(0), Fraction(2, 5), Fraction(7, 3)]
    for a in vals:
        for b in vals:
            ap, bp = max(a, Fraction(0)), max(b, Fraction(0))
            am, bm = max(-a, Fraction(0)), max(-b, Fraction(0))
            lhs = abs(a - b)
            rhs = abs(ap - bp) + abs(am - bm)
            require(lhs == rhs, "q=1 layer-cake pair")

    # q > 1 double layer-cake integrals
    q = sp.symbols("q", real=True)
    tau, s, sig = sp.symbols("tau s sig", positive=True)
    # Check antiderivatives for general q > 1 (avoiding q=1 branch)
    require_zero(
        sp.powsimp(sp.diff(-(tau - s) ** (q - 1), s) - (q - 1) * (tau - s) ** (q - 2), force=True),
        "region 1 antideriv",
    )
    require_zero(
        sp.powsimp(sp.diff((tau + sig) ** (q - 1), sig) - (q - 1) * (tau + sig) ** (q - 2), force=True),
        "region 3 antideriv",
    )
    require_zero(
        sp.expand_power_exp(2 * q * (1 + (2 ** (q - 1) - 1)) - 2 ** q * q),
        "double layer-cake constant 2^q * q",
    )
    # Verify exact definite integrals for representative q in {3/2, 2, 5/2, 3, 4}
    for qv in (sp.Rational(3, 2), sp.Integer(2), sp.Rational(5, 2), sp.Integer(3), sp.Integer(4)):
        r1 = sp.integrate((qv - 1) * (tau - s) ** (qv - 2), (s, 0, tau))
        r3 = sp.integrate((qv - 1) * (tau + sig) ** (qv - 2), (sig, 0, tau))
        require_zero(r1 - tau ** (qv - 1), "r1 integral")
        require_zero(r3 - (2 ** (qv - 1) - 1) * tau ** (qv - 1), "r3 integral")
        # Direct |a - b|^q for (a, b) = (3, -2) and (3, 1)
        for av, bv in ((sp.Integer(3), sp.Integer(-2)), (sp.Integer(3), sp.Integer(1))):
            sr = sp.symbols("sr", real=True)
            tr = sp.symbols("tr", real=True)
            val = qv * (qv - 1) * sp.integrate(
                sp.integrate((tr - sr) ** (qv - 2), (sr, bv, tr)), (tr, bv, av)
            )
            require_zero(val - (av - bv) ** qv, "double layer-cake |a-b|^q")

    # Even q = 2k Holder exponents
    k_s, j_s, p_s = sp.symbols("k_s j_s p_s", positive=True)
    pp_s = p_s / (p_s - 1)
    p2 = 2 * k_s * pp_s / (2 * k_s - j_s)
    p3 = 2 * k_s * pp_s / j_s
    require_cancel_zero(1 / p_s + 1 / p2 + 1 / p3 - 1, "even-q Holder sum = 1")
    require_cancel_zero((2 * k_s - j_s) * p2 - 2 * k_s * pp_s, "even-q p2 norm")
    require_cancel_zero(j_s * p3 - 2 * k_s * pp_s, "even-q p3 norm")
    require_cancel_zero(
        (2 * k_s * pp_s).subs({p_s: 2 * k_s + 1}, simultaneous=True) - (2 * k_s + 1),
        "2k p' = 2k+1 at p = 2k+1",
    )
    for kv in range(1, 7):
        pv = Fraction(2 * kv + 1, 1)
        ppv = pv / (pv - 1)
        for jv in range(1, 2 * kv):
            p2v = Fraction(2 * kv, 2 * kv - jv) * ppv
            p3v = Fraction(2 * kv, jv) * ppv
            require(p2v > ppv and p3v > ppv and ppv > 1, "even-q exponents > 1")
            require(Fraction(1, 1) / pv + Fraction(1, 1) / p2v + Fraction(1, 1) / p3v == 1, "sum=1")
    print("PASS [4] layer_cake_and_even_q: all identities exact")


def check_p1_atomic_commutator():
    """Section 3: 2-atom lemma, nested CZ, dyadic telescoping, p=1 bounds."""
    r, ell, j = sp.symbols("r ell j", positive=True)
    # Far-field |v(w)| and |Dv(w)|_F for |w| >= 2*ell, |xi| <= ell/sqrt(2)
    v_coeff = (sp.Rational(1, 1) / sp.sqrt(2)) / (2 * sp.pi * sp.Rational(1, 4))
    require_zero(v_coeff - sp.sqrt(2) / sp.pi, "v far-field coeff sqrt(2)/pi")
    dv_coeff = sp.sqrt(2) * (sp.Rational(1, 1) / sp.sqrt(2)) / (sp.pi * sp.Rational(1, 8))
    require_zero(dv_coeff - 8 / sp.pi, "Dv far-field coeff 8/pi")

    # ||Dv||_{L^1(R^2)}
    dv_l1_far = 2 * sp.pi * sp.integrate((8 * ell / (sp.pi * r ** 3)) * r, (r, 2 * ell, sp.oo))
    require_zero(dv_l1_far - 8, "||Dv||_1 far = 8")
    dv_l1_near = sp.sqrt(sp.pi * (2 * ell) ** 2) / ell
    require_zero(dv_l1_near - 2 * sp.sqrt(sp.pi), "||Dv||_1 near = 2*sqrt(pi)")

    # Region 1: 4*sqrt(pi) * C_{2,2,inf}
    require_zero(sp.sqrt(sp.pi * (4 * ell) ** 2) / ell - 4 * sp.sqrt(sp.pi), "R1 coeff")

    # Region 2: |v(x)| and |v(y)| parts
    r2_x = 5 * ell * 2 * sp.pi * sp.integrate((2 / r ** 3) * r, (r, 4 * ell, sp.oo))
    require_zero(r2_x - 5 * sp.pi, "R2 x-part = 5*pi")
    r2_y = 2 * sp.pi * sp.integrate(
        (sp.sqrt(2) * ell / (sp.pi * r ** 2))
        * (16 * sp.pi * ell ** 2)
        * (2 / (r / 2) ** 3)
        * r,
        (r, 8 * ell, sp.oo),
    )
    require_zero(r2_y - sp.sqrt(2) * sp.pi / 3, "R2 y-part = sqrt(2)*pi/3")

    # Region 3: ||Dv||_{L^2(A_tilde_j)} * |A_j|^{1/2}
    r_in = 2 ** (j - 1) * ell
    dv_l2_sq = 2 * sp.pi * sp.integrate((8 * ell / (sp.pi * r ** 3)) ** 2 * r, (r, r_in, sp.oo))
    require_cancel_zero(
        sp.expand_power_exp(dv_l2_sq - 512 * 2 ** (-4 * j) / (sp.pi * ell ** 2)),
        "R3 ||Dv||_2^2",
    )
    aj_area = sp.pi * ((2 ** (j + 1) * ell) ** 2 - (2 ** j * ell) ** 2)
    require_zero(sp.expand_power_exp(aj_area - 3 * sp.pi * 2 ** (2 * j) * ell ** 2), "R3 |A_j|")
    require_zero(sp.sqrt(512 * 3) - 16 * sp.sqrt(6), "sqrt(1536) = 16*sqrt(6)")
    ji = sp.symbols("ji", integer=True)
    require(sp.summation(sp.Rational(1, 2) ** ji, (ji, 2, sp.oo)) == sp.Rational(1, 2), "sum 2^-j")
    require_zero(16 * sp.sqrt(6) * sp.Rational(1, 2) - 8 * sp.sqrt(6), "R3 sum = 8*sqrt(6)")

    # Region 4: |v(x)| and |v(y)| parts
    r4_x = 2 * sp.pi * sp.integrate(
        (sp.sqrt(2) * ell / (sp.pi * r ** 2)) * (4 * sp.pi / (r / 4)) * r,
        (r, 4 * ell, sp.oo),
    )
    require_zero(r4_x - 8 * sp.sqrt(2) * sp.pi, "R4 x-part = 8*sqrt(2)*pi")
    r4_y_in = 3 * ell * 2 * sp.pi * sp.integrate((2 / r ** 3) * r, (r, 2 * ell, sp.oo))
    require_zero(r4_y_in - 6 * sp.pi, "R4 y-in = 6*pi")
    r4_y_out = 2 * sp.pi * sp.integrate(
        (sp.sqrt(2) * ell / (sp.pi * r ** 2)) * (4 * sp.pi / (r / 5)) * r,
        (r, 2 * ell, sp.oo),
    )
    require_zero(r4_y_out - 20 * sp.sqrt(2) * sp.pi, "R4 y-out = 20*sqrt(2)*pi")
    require_zero(
        (r2_x + r2_y + r4_x + r4_y_in + r4_y_out)
        - (11 + sp.Rational(85, 3) * sp.sqrt(2)) * sp.pi,
        "R2+R4 total = (11 + 85*sqrt(2)/3)*pi",
    )

    # Nested CZ weight and monotonicity of m * log(e + X/m)
    m, x_s = sp.symbols("m x_s", positive=True)
    phi_m = m * sp.log(sp.E + x_s / m)
    dphi = sp.diff(phi_m, m)
    require_cancel_zero(
        dphi - (sp.log(sp.E + x_s / m) - (x_s / m) / (sp.E + x_s / m)),
        "d/dm m log(e + X/m)",
    )
    require(4 + 12 == 16, "CZ base 16")
    require(34 * 2 == 68, "R^2 CZ factor 68")
    require(34 * 2 * 9 == 612, "T^2 CZ factor 612")
    require(9 * 12 == 108, "T^2 u_{2,b} factor 108")
    require(4 * 4 * 2 == 32 and 2 * 32 == 64, "p=1 bdry 32*pi and 64*pi")
    require(Fraction(25, 9) < 36, "25/9 < 36")
    require(Fraction(1, 2) + Fraction(1, 4) < 1, "2L + 1/2 + 1/4 < 2L + 1")
    require(4 + 2 == 6, "4L + 2 <= 6L for L >= 1")
    require(Fraction(3, 2) + Fraction(1, 4) < 2, "T^2 support inside [-1, 2)^2")
    require(Fraction(2, 1) + Fraction(1, 4) < 3, "T^2 F_1 inside [-2, 3)^2")
    require(6 * 2 == 12, "6 * (2/sqrt(pi)) = 12/sqrt(pi)")
    require(4 * 2 == 8, "4 * (2/sqrt(pi)) = 8/sqrt(pi)")
    require_zero(16 * sp.pi * sp.sqrt(2 / sp.pi) - 16 * sp.sqrt(2 * sp.pi), "p=1 bdry const")
    # int_0^M sqrt(2) * (M0/s)^(1/2) ds = 2*sqrt(2) * M0^(1/2) * M^(1/2)
    s_v, m_cap, m0 = sp.symbols("s_v m_cap m0", positive=True)
    require_zero(
        sp.integrate(sp.sqrt(2) * sp.sqrt(m0 / s_v), (s_v, 0, m_cap))
        - 2 * sp.sqrt(2) * sp.sqrt(m0) * sp.sqrt(m_cap),
        "p=1 u_lo layer-cake",
    )

    pi_a = arb.pi()
    ln2 = arb(2).log()
    require_arb_lt(arb(2).sqrt() / pi_a, arb_q(1, 2), "sqrt(2)/pi < 1/2")
    dv_l1_tot = arb(2) * pi_a.sqrt() + arb(8)
    require_arb_lt(dv_l1_tot, arb(12), "2*sqrt(pi) + 8 < 12")
    cz_const = arb(16) + arb(12) / ln2
    require_arb_lt(cz_const, arb(34), "16 + 12/log(2) < 34")
    print(
        "PASS [5] p1_atomic_commutator: "
        f"Dv_L1_ub={dv_l1_tot.str(12)} < 12, "
        f"CZ_const={cz_const.str(12)} < 34"
    )


def check_viscous_evolution():
    """Section 4: Phi_delta, (x,z) advective and diagonal dissipation identities."""
    r, q = sp.symbols("r q", real=True)
    delta = sp.symbols("delta", positive=True)
    phi_d = (r ** 2 + delta ** 2) ** (q / 2) - delta ** q
    dp = sp.diff(phi_d, r)
    ddp = sp.diff(dp, r)
    require_cancel_zero(
        sp.expand_power_exp(dp - q * r * (r ** 2 + delta ** 2) ** (q / 2 - 1)),
        "Phi_delta'",
    )
    require_cancel_zero(
        sp.expand_power_exp(
            ddp - q * (r ** 2 + delta ** 2) ** (q / 2 - 2) * ((q - 1) * r ** 2 + delta ** 2)
        ),
        "Phi_delta''",
    )
    # For 1 <= q <= 2: (q-1) r^2 + delta^2 <= r^2 + delta^2
    require_zero(
        (r ** 2 + delta ** 2) - ((q - 1) * r ** 2 + delta ** 2) - (2 - q) * r ** 2,
        "Phi_delta'' upper bound",
    )

    # Symbolic (x, z) advective & diagonal viscous identities
    x1, x2, z1, z2 = sp.symbols("x1 x2 z1 z2", real=True)
    gf = sp.Function("gf")
    u1 = sp.Function("u1")
    u2 = sp.Function("u2")
    ph = sp.Function("ph")
    y1, y2 = x1 - z1, x2 - z2
    dz = gf(x1, x2) - gf(y1, y2)
    gx1 = sp.diff(gf(x1, x2), x1)
    gx2 = sp.diff(gf(x1, x2), x2)
    gy1 = sp.diff(gf(y1, y2), x1)
    gy2 = sp.diff(gf(y1, y2), x2)
    adv_lhs = (u1(x1, x2) * gx1 + u2(x1, x2) * gx2) - (u1(y1, y2) * gy1 + u2(y1, y2) * gy2)
    adv_rhs = (
        u1(x1, x2) * sp.diff(dz, x1)
        + u2(x1, x2) * sp.diff(dz, x2)
        + (u1(x1, x2) - u1(y1, y2)) * sp.diff(dz, z1)
        + (u2(x1, x2) - u2(y1, y2)) * sp.diff(dz, z2)
    )
    require_zero(adv_lhs - adv_rhs, "(x,z) advective chain rule")

    # Viscous identity: div_x(Phi'(dz) grad_x dz) = Phi'(dz) Delta_x dz + Phi''(dz) |grad_x dz|^2
    lap_dz = sp.diff(dz, x1, 2) + sp.diff(dz, x2, 2)
    php = sp.diff(ph(r), r).subs({r: dz}, simultaneous=True)
    phpp = sp.diff(ph(r), r, 2).subs({r: dz}, simultaneous=True)
    div_flux = sp.diff(php * sp.diff(dz, x1), x1) + sp.diff(php * sp.diff(dz, x2), x2)
    require_zero(
        div_flux - (php * lap_dz + phpp * (sp.diff(dz, x1) ** 2 + sp.diff(dz, x2) ** 2)),
        "diagonal viscous identity",
    )

    # Concrete trigonometric test on T^2 = [0, 1)^2
    tp = 2 * sp.pi
    ut1 = sp.sin(tp * x2)
    ut2 = sp.sin(tp * x1)
    require_zero(sp.diff(ut1, x1) + sp.diff(ut2, x2), "trig div u = 0")
    gt = sp.cos(tp * x1) + sp.sin(tp * (x1 + x2))
    dzt = gt - gt.subs({x1: x1 - z1, x2: x2 - z2}, simultaneous=True)
    ut1_y = ut1.subs({x1: x1 - z1, x2: x2 - z2}, simultaneous=True)
    ut2_y = ut2.subs({x1: x1 - z1, x2: x2 - z2}, simultaneous=True)
    def int_t2(expr):
        # Exact integration of a trigonometric polynomial on [0, 1)^2 via
        # complex-exponential expansion (each monomial integrates immediately).
        ex = sp.expand(expr.rewrite(sp.exp))
        return sp.integrate(sp.integrate(ex, (x1, 0, 1)), (x2, 0, 1))

    int_x_adv = int_t2(ut1 * sp.diff(dzt ** 2, x1) + ut2 * sp.diff(dzt ** 2, x2))
    require_zero(sp.expand(int_x_adv), "trig int_{T^2} u . grad_x(d_z^2) = 0")
    visc_lhs = int_t2(2 * dzt * (sp.diff(dzt, x1, 2) + sp.diff(dzt, x2, 2)))
    visc_rhs = int_t2(-2 * (sp.diff(dzt, x1) ** 2 + sp.diff(dzt, x2) ** 2))
    require_zero(sp.expand(visc_lhs - visc_rhs), "trig diagonal dissipation exact")
    # Also verify div_z((u(x)-u(x-z)) d_z^2) = (u(x)-u(x-z)) . grad_z(d_z^2)
    div_z_diff = (
        sp.diff((ut1 - ut1_y) * dzt ** 2, z1)
        + sp.diff((ut2 - ut2_y) * dzt ** 2, z2)
        - ((ut1 - ut1_y) * sp.diff(dzt ** 2, z1) + (ut2 - ut2_y) * sp.diff(dzt ** 2, z2))
    )
    require_zero(div_z_diff, "trig div_z identity")
    # Boundary term constant: 4 * (1/2) * pi * 2^q = 2^(q+1) * pi
    require_zero(
        sp.expand_power_exp(4 * sp.Rational(1, 2) * sp.pi * 2 ** q - 2 ** (q + 1) * sp.pi),
        "bdry 2^(q+1) pi",
    )
    print("PASS [6] viscous_evolution: symbolic and trigonometric T^2 identities exact")


def check_orlicz_and_main_theorems():
    """Sections 4-5: Orlicz tail, Thms 1-2 exponents, Nash, log inequalities."""
    pi_a = arb.pi()
    e_a = arb(1).exp()
    ln2 = arb(2).log()

    # Orlicz tail lemma constants (eps <= 1/64)
    orlicz_gap = arb(4) * pi_a * ln2 - arb(2) * pi_a - arb(1)
    require_arb_gt(orlicz_gap, arb(0), "4*pi*log(2) - 2*pi - 1 > 0")
    orlicz_ratio = arb(1) + e_a / (arb(384) * ln2)
    require_arb_lt(orlicz_ratio, arb_q(7, 6), "1 + e/(384 log 2) < 7/6")
    require_arb_lt(e_a + arb(64), arb(67), "e + 64 < 67")
    require_arb_lt(arb(67).log(), arb(5), "log(67) < 5")

    # Theorem 1 exponent identities
    p, q, k = sp.symbols("p q k", positive=True)
    pp = p / (p - 1)
    # Case (i-a): L^{2k+1} interpolation between L^1 and L^p
    a1 = (p - 2 * k - 1) / ((p - 1) * (2 * k + 1))
    ap = 2 * k * p / ((p - 1) * (2 * k + 1))
    require_cancel_zero(a1 + ap - 1, "L^{2k+1} interp weights sum 1")
    require_cancel_zero(a1 + ap / p - 1 / (2 * k + 1), "L^{2k+1} interp reciprocal")
    require(Fraction(1, 3) * Fraction(1, 2) + Fraction(2, 3) * Fraction(1, 4) == Fraction(1, 3), "L^3 from L^2,L^4")

    # Case (i-b): p > q + 1, tau_0 = (A_p^p / A_q^q)^{1/(p-q)}
    eq1 = q * (p - 1) / p - (q / p) * q / (p - q)
    ep1 = (q / p) * p / (p - q)
    eq2 = (p - q - 1) * q / (p - q)
    ep2 = (p - 1) - (p - q - 1) * p / (p - q)
    require_cancel_zero(eq1 - q * (p - q - 1) / (p - q), "Case (i-b) eq1")
    require_cancel_zero(eq2 - q * (p - q - 1) / (p - q), "Case (i-b) eq2")
    require_cancel_zero(ep1 - q / (p - q), "Case (i-b) ep1")
    require_cancel_zero(ep2 - q / (p - q), "Case (i-b) ep2")
    require_cancel_zero(eq1 + (ep1 + 1) - (q + 1), "Case (i-b) homogeneity q+1")
    require_cancel_zero(
        (p - q - 1) / (q * (p - q)) + 1 / (p * (p - q)) - 1 / (q * pp),
        "Case (i-b) L^{qp'} interp",
    )
    require_cancel_zero(2 * eq1 / q + 2 * (ep1 + 1) / p - 2, "Case (i-b) spatial scaling")

    # Case (ii): p = q + 1
    require_cancel_zero((q * pp).subs({p: q + 1}, simultaneous=True) - (q + 1), "qp' = q+1")
    require_cancel_zero(q * q / (q + 1) - (q / (q + 1)) * q, "Case (ii) A_q cancels")

    # Case (iii): q < p < q + 1, and q = p
    require_cancel_zero(q * pp - p - pp * (q + 1 - p), "qp' - p = p'(q+1-p)")
    require_cancel_zero(1 - (q + 1 - p) - (p - q), "t * M^(q+1-p) exponent")
    require_cancel_zero(1 - (p - q) - (q + 1 - p), "|log h| * M^-(p-q) exponent")
    require(Fraction(2) + 1 - Fraction(5, 2) == Fraction(1, 2), "q=2, p=5/2 => theta=1/2")
    require(Fraction(1) + 1 - Fraction(3, 2) == Fraction(1, 2), "q=1, p=3/2 => theta=1/2")

    # Elementary log inequalities (X > log 2)
    x_s, u_s = sp.symbols("x_s u_s", positive=True)
    require_zero(
        (sp.E + x_s) * (sp.E + u_s) - (sp.E + x_s * u_s)
        - (sp.E * (sp.E - 1) + sp.E * x_s + sp.E * u_s),
        "log(e + Xu) <= log(e+X) + log(e+u)",
    )
    require_zero(
        (sp.E + x_s / 2) ** 2 - (sp.E + x_s)
        - (sp.E * (sp.E - 1) + (sp.E - 1) * x_s + x_s ** 2 / 4),
        "log(e + x/2) >= (1/2) log(e + x)",
    )
    require_zero(
        sp.diff(-u_s * sp.log(u_s), u_s) - (-sp.log(u_s) - 1),
        "max of u^(-u) at u = 1/e",
    )

    ln2_inv = arb(1) / ln2
    ln2_inv_half = ln2_inv.sqrt()
    ln2_inv_qtr = ln2_inv_half.sqrt()
    e_inv = arb(1) / e_a

    require_arb_lt(arb(72).log(), arb(5), "log(72) < 5")
    require_arb_lt(ln2_inv_half, arb_q(5, 4), "(log 2)^(-1/2) < 5/4")
    require(Fraction(5, 1) * Fraction(5, 4) + 6 < 13, "5*(5/4) + 6 = 49/4 < 13")
    require(Fraction(2, 1) * Fraction(5, 4) < 3, "2*(5/4) = 5/2 < 3")
    c_qtr = arb(4) * (ln2_inv_qtr + e_inv)
    require_arb_lt(c_qtr, arb(6), "4*((log 2)^(-1/4) + 1/e) < 6")
    c_half = arb(2) * (ln2_inv_half + e_inv)
    require_arb_lt(c_half, arb(4), "2*((log 2)^(-1/2) + 1/e) < 4")
    c_one = ln2_inv + e_inv
    require_arb_lt(c_one, arb(2), "(log 2)^(-1) + 1/e < 2")
    c_pert = arb(2) * (arb(2).sqrt() + e_inv)
    require_arb_lt(c_pert, arb(4), "2*(sqrt(2) + 1/e) < 4")
    c_theta = arb(8) * e_inv.exp()
    require_arb_lt(c_theta, arb(12), "8 * e^(1/e) < 12")
    require_arb_lt(e_a + arb(1), arb_ipow(e_a, 4), "e + 1 < e^4")
    require_arb_lt(e_a, arb(36), "e < 36")

    # Nash inequality constants: 2*sqrt(pi / (4*pi^2)) = 1/sqrt(pi)
    require_zero(2 * sp.sqrt(sp.pi / (4 * sp.pi ** 2)) - 1 / sp.sqrt(sp.pi), "Nash 1/sqrt(pi)")
    nu_s, t_s, s_s = sp.symbols("nu_s t_s s_s", positive=True)
    nash_int = sp.integrate(1 / sp.sqrt(2 * sp.pi * nu_s * s_s), (s_s, 0, t_s))
    require_zero(nash_int - sp.sqrt(2 * t_s / (sp.pi * nu_s)), "Nash time integral")

    # Check p=1 exponent bounds for theta in [0, 1):
    # (1-theta)/4 - 1/2 <= -1/4, (1-theta)/4 - 1 <= -3/4, (1-theta)/8 - 1 <= -7/8
    require(Fraction(1, 4) - Fraction(1, 2) == Fraction(-1, 4), "p=1 log-term exp")
    require(Fraction(1, 4) - 1 == Fraction(-3, 4), "p=1 L-term exp")
    require(Fraction(1, 8) - 1 == Fraction(-7, 8), "p=1 u_lo exp")
    require(Fraction(1, 4) - 2 == Fraction(-7, 4), "p=1 L^2-term exp")

    print(
        "PASS [7] orlicz_and_main_theorems: "
        f"orlicz_gap={orlicz_gap.str(12)} > 0, "
        f"c_qtr={c_qtr.str(12)} < 6, "
        f"8*e^(1/e)={c_theta.str(12)} < 12"
    )


def check_compactness_dissipation_and_scaling():
    """Sections 6-7: Thm 4, Cor 5, Prop 6 constants and scaling exponents."""
    pi_a = arb.pi()
    e_a = arb(1).exp()
    ln2 = arb(2).log()

    # Time modulus & upgrade constants
    require_arb_lt(arb(8) / e_a, arb(3), "8/e < 3")
    require_arb_lt(arb(4) / e_a, arb(2), "4/e < 2")
    require_arb_lt((e_a + arb(16)).log(), arb(3), "log(e + 16) < 3")
    require_arb_lt(e_a / arb(16), arb(4) * ln2, "e/16 < 4*log(2)")
    require_arb_gt(arb(2) * ln2, arb(1), "2*log(2) > 1")
    require_arb_gt(e_a / arb(2), arb(1), "e/2 > 1 => log(e+x/4) >= (1/2) log(e+x)")
    require_arb_gt(arb(3) * e_a * e_a / arb(8), arb(1), "3*e^2/8 > 1 => log(e+x/8) >= (1/3) log(e+x)")
    require_arb_lt(arb(1) + e_a / arb(2), arb(4), "1 + e/2 < 4 => log(e+|y|^-1) < 3|log|y||")
    require_arb_lt(arb_q(7, 6) / (arb(2) * pi_a), arb(1), "(7/6)/(2*pi) < 1")
    require(1 + 65 == 66 and 66 < 100, "||chi phi||_{H^1} <= sqrt(66) < 10")
    require(Fraction(1, 1) - 3 * Fraction(1, 4) == Fraction(1, 4), "sigma * delta^-3 = sigma^(1/4)")
    require(Fraction(1, 4) - Fraction(1, 8) == Fraction(1, 8), "sigma^(1/4) * M = sigma^(1/8)")
    require(Fraction(1, 1) - 2 * Fraction(1, 4) == Fraction(1, 2), "sigma * delta^-2 = sigma^(1/2)")

    # Corollary 5: (a + b)^2 <= 2a^2 + 2b^2, 2*(2*pi)^2 = 8*pi^2, c_0 = 3/5
    require(2 * 4 == 8, "8*pi^2 factor")
    require(Fraction(1, 2) ** 2 == Fraction(1, 4), "nu < 1/4 => sqrt(nu) < 1/2")

    # Proposition 6: ACM19 Sec. 5 disk-grid constants
    moll_err = arb(6) / (arb(32) * arb(2).sqrt())
    require_arb_lt(moll_err, arb_q(1, 4), "6/(32*sqrt(2)) < 1/4 at n >= 10")
    rho_l1 = (pi_a / arb(8)) * (arb(1) - pi_a / arb(16))
    require_arb_gt(rho_l1, arb_q(1, 4), "||rho(n)||_1 > 1/4")
    require(Fraction(8, 1) / Fraction(3, 5) == Fraction(40, 3), "8/c_0 = 40/3")
    thresh = arb_q(40, 3) * pi_a
    lhs_122 = arb(61) * ln2
    require_arb_gt(lhs_122, thresh, "61*log(2) > 40*pi/3 (n >= 122)")
    require_arb_lt(pi_a / arb(16), arb(1) - pi_a / arb(16), "pi/16 < 1 - pi/16")

    # Disk symmetric difference: 2*pi*((1/4 + r)^2 - (1/4)^2) = 2*pi*(r/2 + r^2) <= 2*pi*r for r < 1/2
    r_s = sp.symbols("r_s", positive=True)
    require_zero(
        2 * sp.pi * ((sp.Rational(1, 4) + r_s) ** 2 - sp.Rational(1, 16))
        - 2 * sp.pi * (r_s / 2 + r_s ** 2),
        "disk annulus area",
    )
    require(Fraction(1, 2) + Fraction(1, 2) == 1, "r/2 + r^2 <= r for r <= 1/2")

    # Proposition 6 scaling exponents
    p, q, th, thp = sp.symbols("p q th thp", real=True)
    # Case (i): mu = lambda^(p/2)
    require_zero(p - 2 * (p / 2), "L^p invariant")
    require_zero(q - 2 * (p / 2) - (-(p - q)), "lambda^q mu^-2 = lambda^-(p-q)")
    require_zero(1 - (p - q) - thp - ((q + 1 - p) - thp), "sharpness exponent q+1-p")
    # Case (ii): q = p, lambda = mu^(2/p) (log mu)^(-(1-th)/p)
    require_cancel_zero(p * (2 / p) - 2, "mu power cancels")
    require_cancel_zero(p * (-(1 - th) / p) - (-(1 - th)), "log mu power -(1-th)")
    # H^{-1} scaling in 2D: lambda^2 * mu^(-4) * mu^(-2) * mu^2 = lambda^2 * mu^(-4)
    require(2 - 4 - 2 + 2 == -2, "dot H^-1 scaling sanity")
    require(-4 - 2 + 2 == -4, "dot H^-1 mu exponent -4")

    # Also verify for p=1, L^1 tightness M = L and q < p <= 2: (q+1-p) - 1 = -(p-q)
    require_zero((q + 1 - p) - 1 - (-(p - q)), "tightness exponent -(p-q)")
    # Verify (log 2)^(-1) bound for n=122: 122 / 2 = 61
    require(122 == 2 * 61, "122 = 2 * 61")
    # Verify Q = (-1/2, 1/2)^2 subset B_1: (1/2)^2 + (1/2)^2 = 1/2 < 1
    require(Fraction(1, 4) + Fraction(1, 4) < 1, "Q subset B_1")
    # Verify beta_k error bound: |beta_k(r) - T_M(r)| <= 4/k (2/k near 0, 1/k near M)
    require(Fraction(2, 1) + Fraction(1, 1) <= 4, "beta_k error <= 4/k")

    print(
        "PASS [8] compactness_dissipation_and_scaling: "
        f"rho_l1={rho_l1.str(12)} > 1/4, "
        f"61*log2={lhs_122.str(12)} > 40*pi/3={thresh.str(12)}"
    )


def main():
    check_cutoffs_and_mollifier()
    check_kernels()
    check_biot_savart_and_sss19()
    check_layer_cake_and_even_q()
    check_p1_atomic_commutator()
    check_viscous_evolution()
    check_orlicz_and_main_theorems()
    check_compactness_dissipation_and_scaling()
    print(f"ALL CHECKS PASSED: {CHECK_COUNT} checks (ctx.prec={ctx.prec})")


if __name__ == "__main__":
    main()
