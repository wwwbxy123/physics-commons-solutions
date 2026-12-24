"""Rigorous outward-rounded interval-arithmetic verification for PC-90720.

Uses only the Python standard library (`decimal` with explicit ROUND_FLOOR and
ROUND_CEILING rounding at 45-digit precision) to certify:
  1. Enclosures of the Bretherton / Landau-Levich constants kappa and beta
     for the unique (up to translation) orbit H_1 of H''' = (H - 1) / H^3
     with H_1 > 1 and lim_{x -> -inf} H_1(x) = 1.
  2. The analytic nondegeneracy inequality guaranteeing
     det d(A_-, A_- B_-) / d(M, a) < 0 for all M >= 3.5 and A_- >= 0.64.
  3. Existence and uniqueness of a matching neck orbit parameter
     (M_*, a_*) with A_-(M_*, a_*) = kappa and B_-(M_*, a_*) = beta,
     together with certified enclosures of alpha_1 = A_+(M_*, a_*) > kappa,
     B_+(M_*, a_*), kappa_1 = kappa / alpha_1, R_min, and the unduloid
     period L_und(kappa_1) (bounding the geometry cleanly away from 0 and 1).
  4. Exact leading algebraic identities for g_cyl(h) and the cylindrical
     lubrication scaling constants.
"""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, getcontext
import sys

PREC = 45
CTX = getcontext()
CTX.prec = PREC


def check(cond, message):
    if not cond:
        sys.stderr.write("VERIFICATION FAILED: " + message + "\n")
        sys.exit(1)


class IV:
    """Closed interval [lo, hi] with exact outward-rounded Decimal bounds."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo if isinstance(lo, Decimal) else Decimal(str(lo))
        if hi is None:
            self.hi = self.lo
        else:
            self.hi = hi if isinstance(hi, Decimal) else Decimal(str(hi))
        if self.lo > self.hi:
            raise ValueError(f"Empty interval [{self.lo}, {self.hi}]")

    def __add__(self, other):
        if not isinstance(other, IV):
            other = IV(other)
        CTX.rounding = ROUND_FLOOR
        lo = self.lo + other.lo
        CTX.rounding = ROUND_CEILING
        hi = self.hi + other.hi
        return IV(lo, hi)

    def __sub__(self, other):
        if not isinstance(other, IV):
            other = IV(other)
        CTX.rounding = ROUND_FLOOR
        lo = self.lo - other.hi
        CTX.rounding = ROUND_CEILING
        hi = self.hi - other.lo
        return IV(lo, hi)

    def __neg__(self):
        return IV(self.hi.copy_negate(), self.lo.copy_negate())

    def __mul__(self, other):
        if not isinstance(other, IV):
            other = IV(other)
        a, b, c, d = self.lo, self.hi, other.lo, other.hi
        CTX.rounding = ROUND_FLOOR
        lo = min(a * c, a * d, b * c, b * d)
        CTX.rounding = ROUND_CEILING
        hi = max(a * c, a * d, b * c, b * d)
        return IV(lo, hi)

    def __truediv__(self, other):
        if not isinstance(other, IV):
            other = IV(other)
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError(f"Division by interval containing 0: [{other.lo}, {other.hi}]")
        a, b, c, d = self.lo, self.hi, other.lo, other.hi
        CTX.rounding = ROUND_FLOOR
        lo = min(a / c, a / d, b / c, b / d)
        CTX.rounding = ROUND_CEILING
        hi = max(a / c, a / d, b / c, b / d)
        return IV(lo, hi)

    def sqr(self):
        CTX.rounding = ROUND_FLOOR
        if self.lo <= 0 <= self.hi:
            lo = Decimal(0)
        else:
            lo = min(self.lo * self.lo, self.hi * self.hi)
        CTX.rounding = ROUND_CEILING
        hi = max(self.lo * self.lo, self.hi * self.hi)
        return IV(lo, hi)

    def sqrt(self):
        if self.lo < 0:
            raise ValueError(f"sqrt of negative interval [{self.lo}, {self.hi}]")
        # Decimal.sqrt uses ROUND_HALF_EVEN per spec; step outward and certify by squaring.
        lo = self.lo.sqrt()
        CTX.rounding = ROUND_CEILING
        while lo * lo > self.lo:
            lo = CTX.next_minus(lo)
            if lo < 0:
                lo = Decimal(0)
                break
        hi = self.hi.sqrt()
        CTX.rounding = ROUND_FLOOR
        while hi * hi < self.hi:
            hi = CTX.next_plus(hi)
        CTX.rounding = ROUND_CEILING
        lo2_up = lo * lo
        CTX.rounding = ROUND_FLOOR
        hi2_dn = hi * hi
        if lo < 0 or lo2_up > self.lo or hi2_dn < self.hi:
            raise RuntimeError("sqrt rounding consistency failure")
        return IV(lo, hi)

    def hull(self, other):
        return IV(min(self.lo, other.lo), max(self.hi, other.hi))

    def intersect(self, other):
        return IV(max(self.lo, other.lo), min(self.hi, other.hi))

    def contains(self, other):
        return self.lo <= other.lo and other.hi <= self.hi

    def mid_clamped(self):
        CTX.rounding = ROUND_FLOOR
        m = (self.lo + self.hi) / Decimal(2)
        if m < self.lo:
            return self.lo
        if m > self.hi:
            return self.hi
        return m

    def rad_up(self):
        CTX.rounding = ROUND_CEILING
        return (self.hi - self.lo) / Decimal(2)

    def fmt(self, digits=10):
        fmt_lo = f"{{:.{digits}f}}"
        q = Decimal(10) ** (-digits)
        CTX.rounding = ROUND_FLOOR
        lo_r = self.lo.quantize(q)
        CTX.rounding = ROUND_CEILING
        hi_r = self.hi.quantize(q)
        return f"[{fmt_lo.format(lo_r)}, {fmt_lo.format(hi_r)}]"


ZERO = IV(0)
ONE = IV(1)
TWO = IV(2)
THREE = IV(3)
FOUR = IV(4)
HALF = ONE / TWO

INV_INT = [None] + [ONE / IV(k) for k in range(1, 30)]
INV_TRIPLE = [ONE / IV((k + 1) * (k + 2) * (k + 3)) for k in range(25)]


def taylor_state_and_u(y0, y1, y2, order):
    """Normalized Taylor coefficients c[0..order] for y''' = y^{-2} - y^{-3},
    plus u = 1/y and q = u^2 and dQ[0..order] for Q' = y^{-1} - y^{-2}."""
    c = [y0, y1, y2 * HALF]
    dQ = [ZERO]
    u = []
    q = []
    r = []
    for k in range(order):
        if k == 0:
            uk = ONE / c[0]
        else:
            s = ZERO
            for j in range(1, k + 1):
                s = s + c[j] * u[k - j]
            uk = (-s) / c[0]
        u.append(uk)
        qk = ZERO
        for j in range(k + 1):
            qk = qk + u[j] * u[k - j]
        q.append(qk)
        dQ.append((uk - qk) * INV_INT[k + 1])
        if k < order - 2:
            rk = ZERO
            for j in range(k + 1):
                rk = rk + q[j] * u[k - j]
            r.append(rk)
            c.append((qk - rk) * INV_TRIPLE[k])
    return c, dQ, q, r


def taylor_var(q, r, v_init, order):
    """Normalized Taylor coefficients for V''' = (3 y^{-4} - 2 y^{-3}) V."""
    vpot = []
    vc = [[v_init[col][0], v_init[col][1], v_init[col][2] * HALF] for col in range(3)]
    for k in range(order - 2):
        s4 = ZERO
        for j in range(k + 1):
            s4 = s4 + q[j] * q[k - j]
        vpot.append(THREE * s4 - TWO * r[k])
        fac = INV_TRIPLE[k]
        for col in range(3):
            sv = ZERO
            for j in range(k + 1):
                sv = sv + vpot[j] * vc[col][k - j]
            vc[col].append(sv * fac)
    return vc


def eval_jet_012(c, cR, h, p):
    """Evaluate y, y', y'' at step h with Lagrange remainder coefficient cR[p]."""
    s0 = cR[p] * h + c[p - 1]
    for k in range(p - 2, -1, -1):
        s0 = s0 * h + c[k]
    s1 = IV(p) * cR[p] * h + IV(p - 1) * c[p - 1]
    for k in range(p - 3, -1, -1):
        s1 = s1 * h + IV(k + 1) * c[k + 1]
    s2 = IV(p * (p - 1)) * cR[p] * h + IV((p - 1) * (p - 2)) * c[p - 1]
    for k in range(p - 4, -1, -1):
        s2 = s2 * h + IV((k + 2) * (k + 1)) * c[k + 2]
    return [s0, s1, s2]


def rough_enclosure_state(y, h_dec):
    """Picard-Lindelof rough enclosure of y([0, h_dec]) or y([h_dec, 0])."""
    h_box = IV(min(Decimal(0), h_dec), max(Decimal(0), h_dec))

    def rhs(z):
        u = ONE / z[0]
        u2 = u.sqr()
        return [z[1], z[2], u2 - u2 * u]

    f0 = rhs(y)
    eps0 = IV("-1e-20", "1e-20")
    Y = [y[i] + h_box * f0[i] * IV("1.5") + eps0 for i in range(3)]
    for _ in range(50):
        fy = rhs(Y)
        Yn = [y[i] + h_box * fy[i] for i in range(3)]
        if Y[0].contains(Yn[0]) and Y[1].contains(Yn[1]) and Y[2].contains(Yn[2]):
            return Yn
        for i in range(3):
            w = Yn[i].rad_up()
            pad = IV(-w, w) * HALF + IV("-1e-16", "1e-16")
            Y[i] = Y[i].hull(Yn[i] + pad)
    raise RuntimeError(f"State rough enclosure failed for h={h_dec}")


def rough_enclosure_var(Y, h_dec):
    """Picard-Lindelof rough enclosure of fundamental matrix V, V(0)=I."""
    h_box = IV(min(Decimal(0), h_dec), max(Decimal(0), h_dec))
    u = ONE / Y[0]
    u2 = u.sqr()
    vp = THREE * u2.sqr() - TWO * u2 * u
    V0 = [[ONE if r == c else ZERO for r in range(3)] for c in range(3)]
    eps0 = IV("-1e-20", "1e-20")
    V = [
        [
            V0[c][r] + h_box * (V0[c][r + 1] if r < 2 else vp * V0[c][0]) * IV("1.5") + eps0
            for r in range(3)
        ]
        for c in range(3)
    ]
    for _ in range(50):
        Vn = [
            [
                V0[c][r] + h_box * (V[c][r + 1] if r < 2 else vp * V[c][0])
                for r in range(3)
            ]
            for c in range(3)
        ]
        if all(V[c][r].contains(Vn[c][r]) for c in range(3) for r in range(3)):
            return Vn
        for c in range(3):
            for r in range(3):
                w = Vn[c][r].rad_up()
                pad = IV(-w, w) * HALF + IV("-1e-16", "1e-16")
                V[c][r] = V[c][r].hull(Vn[c][r] + pad)
    raise RuntimeError(f"Variational rough enclosure failed for h={h_dec}")


def mat_mul(A, B):
    return [
        [
            A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j]
            for j in range(3)
        ]
        for i in range(3)
    ]


def mat_vec(A, v):
    return [A[i][0] * v[0] + A[i][1] * v[1] + A[i][2] * v[2] for i in range(3)]


V_ID = [[ONE if r == c else ZERO for r in range(3)] for c in range(3)]


def integrate_ode(m0, r0, Q0, x_end, order=11):
    """Mean-value affine Taylor integrator from x=0 to x=x_end.

    Maintains invariant y(x) in m + B * r0 + s with 0 in r0 and 0 in s,
    and Q(x) in Q where Q'(x) = (y(x) - 1) / y(x)^2.
    """
    for i in range(3):
        check(r0[i].lo <= 0 <= r0[i].hi, "Initial offset r0 must contain 0")
    m = [Decimal(v) for v in m0]
    B = [[ONE if i == j else ZERO for j in range(3)] for i in range(3)]
    s = [ZERO, ZERO, ZERO]
    Q = Q0
    x = Decimal(0)
    sgn = Decimal(1) if x_end > 0 else Decimal(-1)
    h_min_seen = None

    while (sgn > 0 and x < x_end) or (sgn < 0 and x > x_end):
        Br = mat_vec(B, r0)
        y = [IV(m[i]) + Br[i] + s[i] for i in range(3)]
        check(y[0].lo > Decimal(1), f"H dropped to <= 1 at x={x}")
        if h_min_seen is None or y[0].lo < h_min_seen:
            h_min_seen = y[0].lo
        if y[0].lo < Decimal(5):
            st = Decimal("0.2")
        elif y[0].lo < Decimal(30):
            st = Decimal("0.6")
        elif y[0].lo < Decimal(250):
            st = Decimal("2.0")
        elif y[0].lo < Decimal(2500):
            st = Decimal("6.0")
        else:
            st = Decimal("20.0")
        rem = abs(x_end - x)
        if st > rem:
            st = rem
        h_dec = sgn * st
        h = IV(h_dec)

        Y = rough_enclosure_state(y, h_dec)
        check(Y[0].lo > Decimal(1), f"Rough enclosure H <= 1 at x={x}")
        m_iv = [IV(m[i]) for i in range(3)]
        Ym = rough_enclosure_state(m_iv, h_dec)

        cm, _, _, _ = taylor_state_and_u(m_iv[0], m_iv[1], m_iv[2], order - 1)
        cmR, _, _, _ = taylor_state_and_u(Ym[0], Ym[1], Ym[2], order)
        phi_m = eval_jet_012(cm, cmR, h, order)

        _, dyQ, qy, ry = taylor_state_and_u(y[0], y[1], y[2], order - 1)
        _, dYRQ, qY, rY = taylor_state_and_u(Y[0], Y[1], Y[2], order)
        dQ = dYRQ[order] * h + dyQ[order - 1]
        for k in range(order - 2, 0, -1):
            dQ = dQ * h + dyQ[k]
        Q = Q + dQ * h

        vy = taylor_var(qy, ry, V_ID, order - 1)
        Vrough = rough_enclosure_var(Y, h_dec)
        vR = taylor_var(qY, rY, Vrough, order)
        M_cols = [eval_jet_012(vy[col], vR[col], h, order) for col in range(3)]
        M = [[M_cols[col][row] for col in range(3)] for row in range(3)]

        m_new = [phi_m[i].mid_clamped() for i in range(3)]
        z = [phi_m[i] - IV(m_new[i]) for i in range(3)]
        B = mat_mul(M, B)
        Ms = mat_vec(M, s)
        s = [z[i] + Ms[i] for i in range(3)]
        for i in range(3):
            check(s[i].lo <= 0 <= s[i].hi, "Remainder s must contain 0")
        m = m_new
        x += h_dec

    Br = mat_vec(B, r0)
    y_end = [IV(m[i]) + Br[i] + s[i] for i in range(3)]
    return y_end, Q


def forward_tail_bounds(yX, QX):
    """Exact tail bounds for x >= X > 0 when H > 1, H' > 0, H'' > 0, Q > 0."""
    hX, hpX, hppX = yX
    check(hX.lo > 1 and hpX.lo > 0 and hppX.lo > 0, "Forward tail positivity failed")
    Q_chk = hX * hppX - HALF * hpX.sqr()
    Q_best = QX.intersect(Q_chk)
    check(Q_best.lo > 0, "Forward tail Q > 0 failed")
    # For t >= 0, H(X+t) >= (hppX/2)*(t + hpX/hppX)^2 since Q_X > 0.
    # Thus 0 < A_+ - hppX <= 4 / (3 * hppX^2 * (hpX/hppX)^3) = 4 * hppX / (3 * hpX^3).
    A_hi_iv = hppX + FOUR * hppX / (THREE * hpX * hpX.sqr())
    A_plus = IV(hppX.lo, A_hi_iv.hi)
    # Tail of Q: int_X^inf (H-1)/H^2 dx
    tail_hi = (TWO / hpX).hi
    # Upper bound on H(X+t): (A_hi'/2)*(t + s_u)^2 with s_u = hpX / hppX,
    # A_hi' = A_plus.hi + 2 * Q_best / (hppX * s_u^2) = A_plus.hi + 2 * Q_best * hppX / hpX^2.
    A_hi_p = IV(A_plus.hi) + TWO * Q_best * hppX / hpX.sqr()
    tail_lo = ((ONE - ONE / hX) * TWO * hppX / (A_hi_p * hpX)).lo
    Q_plus = Q_best + IV(tail_lo, tail_hi)
    B_plus = Q_plus / A_plus
    return A_plus, Q_plus, B_plus


def backward_tail_bounds(yX, QX, margin=Decimal("1e-5")):
    """Exact tail bounds for x <= -X < 0 when H(-X) > 1, H'(-X) < 0, H''(-X) > 0."""
    hX, hpX, hppX = yX
    ahp = -hpX  # |H'(-X)| > 0
    check(hX.lo > 1 and ahp.lo > 0 and hppX.lo > 0, "Backward tail positivity failed")
    Q_chk = hX * hppX - HALF * hpX.sqr()
    Q_best = QX.intersect(Q_chk)
    check(Q_best.lo > 0, "Backward tail Q > 0 failed")
    # Bootstrap lower bound A_lb for H''(x) on (-inf, -X]
    CTX.rounding = ROUND_FLOOR
    A_lb_dec = hppX.lo - margin
    check(A_lb_dec > 0, "Backward tail A_lb <= 0")
    A_lb = IV(A_lb_dec)
    # s0 = min(|h_p|/A_lb, sqrt(2*h_X/A_lb)) -> H(-X-t) >= (A_lb/2)*(t + s0)^2
    r1 = ahp / A_lb
    r2 = (TWO * hX / A_lb).sqrt()
    s0 = IV(min(r1.lo, r2.lo), min(r1.hi, r2.hi))
    check(s0.lo > 0, "Backward tail s0 <= 0")
    drop_hi = (FOUR / (THREE * A_lb.sqr() * s0 * s0.sqr())).hi
    CTX.rounding = ROUND_FLOOR
    check(hppX.lo - drop_hi > A_lb_dec, "Backward tail bootstrap H'' > A_lb failed")
    A_minus = IV(A_lb_dec, hppX.hi)
    # Tail of Q: Q_- = Q(-X) - int_{-inf}^{-X} (H-1)/H^2 dx
    tail_hi = (TWO / (A_lb * s0)).hi
    # s1 = max(|h_p|/hppX, sqrt(2*h_X/hppX)) -> H(-X-t) <= (hppX/2)*(t + s1)^2
    u1 = ahp / hppX
    u2 = (TWO * hX / hppX).sqrt()
    s1 = IV(max(u1.lo, u2.lo), max(u1.hi, u2.hi))
    tail_lo = ((ONE - ONE / hX) * TWO / (hppX * s1)).lo
    Q_minus = Q_best - IV(tail_lo, tail_hi)
    check(Q_minus.lo > 0, "Backward tail Q_- <= 0")
    B_minus = Q_minus / A_minus
    return A_minus, Q_minus, B_minus


def eval_H2_backward(M_iv, a_iv, X=Decimal(250), order=12):
    mM = M_iv.mid_clamped()
    ma = a_iv.mid_clamped()
    m0 = [mM, Decimal(0), ma]
    r0 = [M_iv - IV(mM), ZERO, a_iv - IV(ma)]
    Q0 = M_iv * a_iv
    yX, QX = integrate_ode(m0, r0, Q0, -X, order=order)
    return backward_tail_bounds(yX, QX)


def eval_H2_forward(M_iv, a_iv, X=Decimal(250), order=12):
    mM = M_iv.mid_clamped()
    ma = a_iv.mid_clamped()
    m0 = [mM, Decimal(0), ma]
    r0 = [M_iv - IV(mM), ZERO, a_iv - IV(ma)]
    Q0 = M_iv * a_iv
    yX, QX = integrate_ode(m0, r0, Q0, X, order=order)
    return forward_tail_bounds(yX, QX)


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: verify.py (takes no arguments)\n")
        sys.exit(2)

    # 0. Sanity-check active directed rounding of Decimal arithmetic (exact check via higher precision)
    t_third = ONE / THREE
    check(t_third.lo < t_third.hi, "Directed rounding inactive for division")
    CTX.prec = PREC + 5
    check(t_third.lo * Decimal(3) < Decimal(1), "Lower bound of 1/3 not strictly < 1/3")
    check(t_third.hi * Decimal(3) > Decimal(1), "Upper bound of 1/3 not strictly > 1/3")
    CTX.prec = PREC

    # 1. Certify kappa, kappa*beta, and beta for H_1
    delta = Decimal("1e-6")
    err = Decimal(2) * delta * delta
    m0 = [Decimal(1) + delta, delta, delta]
    r0 = [IV(-err, err), IV(-err, err), IV(-err, err)]
    Q0 = IV(Decimal(0), delta + delta * delta)
    # Note Q(x) = H H'' - 0.5 H'^2 satisfies Q'(x) = (H - 1)/H^2 > 0, so
    # 0 < Q(0) = int_{-inf}^0 (H - 1)/H^2 dx <= int_{-inf}^0 (delta e^t + 2 delta^2 e^{2t}) dt = delta + delta^2.
    y1, Q1 = integrate_ode(m0, r0, Q0, Decimal(300), order=12)
    kappa, kb, beta = forward_tail_bounds(y1, Q1)

    check(kappa.lo > Decimal("0.6430") and kappa.hi < Decimal("0.6431"), f"kappa out of target: {kappa.fmt(10)}")
    check(beta.lo > Decimal("2.899") and beta.hi < Decimal("2.900"), f"beta out of target: {beta.fmt(10)}")
    check(kb.lo > Decimal("1.864") and kb.hi < Decimal("1.865"), f"kb out of target: {kb.fmt(10)}")
    print(f"CHECK 1 PASS: kappa      in {kappa.fmt(8)}")
    print(f"CHECK 1 PASS: kappa*beta in {kb.fmt(8)}")
    print(f"CHECK 1 PASS: beta       in {beta.fmt(8)}")

    # 2. Certify pi via Machin's formula pi = 16*arctan(1/5) - 4*arctan(1/239)
    #    with alternating-series remainder bound, then certify nondegeneracy for M >= 3.5, A >= 0.64.
    def atan_inv(n_int, terms=20):
        n_iv = IV(n_int)
        n2 = n_iv.sqr()
        p = ONE / n_iv
        s = ZERO
        for k in range(terms):
            t = p / IV(2 * k + 1)
            s = s + t if k % 2 == 0 else s - t
            p = p / n2
        rem = p / IV(2 * terms + 1)
        return s + IV(-rem.hi, rem.hi)

    pi_iv = IV(16) * atan_inv(5, 22) - FOUR * atan_inv(239, 10)
    check(pi_iv.lo > Decimal("3.14159265358979") and pi_iv.hi < Decimal("3.14159265358980"), "pi check failed")
    M_min = IV("3.5")
    A_min = IV("0.64")
    s2A = (TWO / A_min).sqrt()
    sM = M_min.sqrt()
    I1 = s2A / sM * (pi_iv / TWO)
    I2 = s2A / (M_min * sM) * (pi_iv / FOUR)
    I3 = s2A / (M_min * M_min * sM) * (THREE * pi_iv / IV(16))
    q_nondeg = I2 / (TWO * A_min)
    check(q_nondeg.hi < Decimal("0.2"), "q_nondeg >= 0.2")
    C_M = (TWO * I3) / (ONE - q_nondeg)
    lhs_nondeg = C_M * (M_min + I1 / (TWO * A_min))
    check(lhs_nondeg.hi < Decimal("0.55") and lhs_nondeg.hi < A_min.lo, "Nondegeneracy inequality failed")
    print(f"CHECK 2 PASS: pi in {pi_iv.fmt(12)}")
    print(f"CHECK 2 PASS: q in {q_nondeg.fmt(6)}, C_M in {C_M.fmt(6)}, lhs in {lhs_nondeg.fmt(6)} < 0.64")

    # 3. Certify existence & uniqueness of (M_*, a_*) in [3.899, 3.902] x [0.7794, 0.7798]
    ML = IV("3.899")
    MR = IV("3.902")
    M_box = IV("3.899", "3.902")
    a_lo_edge = IV("0.7794")
    a_hi_edge = IV("0.7798")
    a_box = IV("0.7794", "0.7798")

    # Lower edge a = 0.7794, M in M_box: A_- > 0.64 and A_- < kappa.lo
    # Upper edge a = 0.7798, M in M_box: A_- > kappa.hi
    Am_bot, _, _ = eval_H2_backward(M_box, a_lo_edge)
    Am_top, _, _ = eval_H2_backward(M_box, a_hi_edge)
    check(Am_bot.lo > Decimal("0.64") and Am_bot.hi < kappa.lo, f"Bottom edge failed: {Am_bot.fmt(8)}")
    check(Am_top.lo > kappa.hi, f"Top edge failed: {Am_top.fmt(8)}")

    # Left vertical edge M = 3.899: bracket a(ML) and certify Q_-(ML, a(ML)) < kb.lo
    aL_box = IV("0.77961", "0.77967")
    Am_L_lo, _, _ = eval_H2_backward(ML, IV(aL_box.lo))
    Am_L_hi, _, _ = eval_H2_backward(ML, IV(aL_box.hi))
    check(Am_L_lo.hi < kappa.lo and Am_L_hi.lo > kappa.hi, f"Left bracket failed: {Am_L_lo.fmt(8)}, {Am_L_hi.fmt(8)}")
    _, Qm_L, _ = eval_H2_backward(ML, aL_box)
    check(Qm_L.hi < kb.lo, f"Left Q_- not < kb: {Qm_L.fmt(8)} vs {kb.fmt(8)}")

    # Right vertical edge M = 3.902: bracket a(MR) and certify Q_-(MR, a(MR)) > kb.hi
    aR_box = IV("0.77948", "0.77955")
    Am_R_lo, _, _ = eval_H2_backward(MR, IV(aR_box.lo))
    Am_R_hi, _, _ = eval_H2_backward(MR, IV(aR_box.hi))
    check(Am_R_lo.hi < kappa.lo and Am_R_hi.lo > kappa.hi, f"Right bracket failed: {Am_R_lo.fmt(8)}, {Am_R_hi.fmt(8)}")
    _, Qm_R, _ = eval_H2_backward(MR, aR_box)
    check(Qm_R.lo > kb.hi, f"Right Q_- not > kb: {Qm_R.fmt(8)} vs {kb.fmt(8)}")

    # Verify A_-(M_box, a_box) >= 0.64 across the entire box
    Am_full, _, _ = eval_H2_backward(M_box, a_box)
    check(Am_full.lo > Decimal("0.64"), f"Full box A_- < 0.64: {Am_full.fmt(8)}")
    check(a_box.contains(aL_box) and a_box.contains(aR_box), "Edge brackets must lie inside a_box")
    print(f"CHECK 3 PASS: M_* in {M_box.fmt(6)}, a_* in {a_box.fmt(6)}")
    print(f"CHECK 3 PASS: A_-(M_box, a_box) in {Am_full.fmt(8)} (> 0.64)")
    print(f"CHECK 3 PASS: A_-(bot) in {Am_bot.fmt(8)} < kappa < A_-(top) in {Am_top.fmt(8)}")
    print(f"CHECK 3 PASS: A_-(M_L, {aL_box.lo}) in {Am_L_lo.fmt(8)} < kappa < A_-(M_L, {aL_box.hi}) in {Am_L_hi.fmt(8)}")
    print(f"CHECK 3 PASS: A_-(M_R, {aR_box.lo}) in {Am_R_lo.fmt(8)} < kappa < A_-(M_R, {aR_box.hi}) in {Am_R_hi.fmt(8)}")
    print(f"CHECK 3 PASS: Q_-(M_L, a_L) in {Qm_L.fmt(8)} < kappa*beta < Q_-(M_R, a_R) in {Qm_R.fmt(8)}")

    # 4. Forward integration on M_box x a_box (which encloses (M_*, a_*)):
    # certify alpha_1 = A_+(M_*, a_*), Q_+, B_+, kappa_1, R_min, and L_und(kappa_1) > 0.81.
    Ap_full, Qp_full, Bp_full = eval_H2_forward(M_box, a_box)
    check(Ap_full.lo > Decimal("0.905") and Ap_full.hi < Decimal("0.910"), f"alpha_1 out of target: {Ap_full.fmt(8)}")
    check(Ap_full.lo > kappa.hi + Decimal("0.25"), "alpha_1 not strictly larger than kappa")
    check(Bp_full.lo > Decimal("4.45") and Bp_full.hi < Decimal("4.60"), f"B_+ out of target: {Bp_full.fmt(8)}")
    k1 = kappa / Ap_full
    check(k1.lo > Decimal("0.70") and k1.hi < Decimal("0.72"), f"kappa_1 out of target: {k1.fmt(8)}")
    r_min = (ONE - k1) / (ONE + k1)
    check(r_min.lo > Decimal("0.16") and r_min.hi < Decimal("0.18"), f"R_min out of target: {r_min.fmt(8)}")
    # Elementary lower bound on L_und(k) = int_0^{2pi} q(r) / sqrt(((1+k)/2)*(r + q(r))) dphi
    # Since r in [r_min, 1], q(r) = ((1+k)/2)*r^2 + (1-k)/2 >= (1-k)/2 and <= 1, and r + q(r) <= 2:
    # L_und(k) >= 2*pi * ((1-k)/2) / sqrt(1 + k) = pi * (1 - k) / sqrt(1 + k).
    # Even tighter: q(r) >= (1-k)/2 + ((1+k)/2)*r_min^2. Still simple:
    q_lb = (ONE + k1) * HALF * r_min.sqr() + (ONE - k1) * HALF
    L_lb = TWO * pi_iv * q_lb / (ONE + k1).sqrt()
    check(L_lb.lo > Decimal("0.81"), f"L_und lower bound too small: {L_lb.fmt(6)}")
    print(f"CHECK 4 PASS: alpha_1 in {Ap_full.fmt(8)}, B_+ in {Bp_full.fmt(8)}")
    print(f"CHECK 4 PASS: kappa_1 in {k1.fmt(8)}, R_min in {r_min.fmt(8)}, L_lb in {L_lb.fmt(6)} (L_und > 0.81)")

    # 5. Exact elementary arithmetic checks for g_cyl(h) power series and unstable-manifold contraction
    # For u >= 0: g(u) = u/(1+u)^3 - u = -(3u^2 + 3u^3 + u^4)/(1+u)^3 satisfies |g(u)| <= 3 u^2, |g'(u)| <= 6 u.
    # For delta = 1e-6 and ||w||_{e^{2x}} <= 2 delta^2:
    # (3/5) * 3 * (1 + 2*delta)^2 = 9/5 * (1 + 2e-6)^2 < 2, and (3/5) * 6 * (1 + 2*delta) * delta < 1/2.
    d_iv = IV(delta)
    c_map = (IV(9) / IV(5)) * (ONE + TWO * d_iv).sqr()
    c_lip = (IV(18) / IV(5)) * (ONE + TWO * d_iv) * d_iv
    check(c_map.hi < Decimal(2), "Unstable manifold self-map bound failed")
    check(c_lip.hi < Decimal("0.001"), "Unstable manifold contraction bound failed")
    # Also check g_cyl(h) = 16/3 h^3 - 16/3 h^4 + sum_{k>=5} 96/(k(k-1)(k-2)(k-3)(k-4)) h^k
    # Compare exact finite-difference formula 4 * (1/k - 4/(k-1) + 6/(k-2) - 4/(k-3) + 1/(k-4)) for k=5..12
    from fractions import Fraction
    for k in range(5, 13):
        lhs_f = 4 * (
            Fraction(1, k)
            - Fraction(4, k - 1)
            + Fraction(6, k - 2)
            - Fraction(4, k - 3)
            + Fraction(1, k - 4)
        )
        rhs_f = Fraction(96, k * (k - 1) * (k - 2) * (k - 3) * (k - 4))
        check(lhs_f == rhs_f and lhs_f > 0, f"g_cyl series coefficient mismatch at k={k}")
    # Check k = 0..4 coefficients of (1-(1-h)^2)(1-3(1-h)^2) + 4(1-h)^4 * sum_{n>=1} h^n / n
    # Polynomial part P(h) = (2h - h^2)(-2 + 6h - 3h^2) = -4h + 14h^2 - 12h^3 + 3h^4
    P_coeff = [Fraction(0), Fraction(-4), Fraction(14), Fraction(-12), Fraction(3)]
    B_coeff = [Fraction(1), Fraction(-4), Fraction(6), Fraction(-4), Fraction(1)]  # (1-h)^4
    expected = [Fraction(0), Fraction(0), Fraction(0), Fraction(16, 3), Fraction(-16, 3)]
    for k in range(5):
        log_part = sum(B_coeff[j] * Fraction(1, k - j) for j in range(k))
        tot = P_coeff[k] + 4 * log_part
        check(tot == expected[k], f"g_cyl low coefficient mismatch at k={k}: {tot} != {expected[k]}")
    print(f"CHECK 5 PASS: unstable-manifold self-map {c_map.fmt(8)} < 2, lip {c_lip.fmt(10)} < 0.001, g_cyl series exact")

    print("VERIFIED")


if __name__ == "__main__":
    main()
