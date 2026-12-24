"""Deterministic exact-rational and ball-arithmetic verifier for PC-90739.

Verifies every computed identity, matrix inequality, polynomial derivative
bound, geometric separation/packing inequality, and explicit constant entering
Theorems 1 and 2 of PROOF.md (Milestone 1: solid phase and dual-field
delocalization for the 2D triangular-lattice vector Coulomb gas of
dislocations).

Uses only Python standard library (`fractions`, `sys`) and certified ball
arithmetic (`flint.arb` from python-flint >= 0.9). Contains no floating-point
arithmetic and no `assert` statements.
"""

from fractions import Fraction
import sys

import flint
from flint import arb


def require(cond, msg):
    if not cond:
        print(f"FAIL: {msg}")
        print("NOT VERIFIED")
        sys.exit(1)


class Dual2:
    """Two-variable first-order dual number over flint.arb for centered forms."""

    __slots__ = ("val", "du", "dv")

    def __init__(self, val, du=None, dv=None):
        self.val = val
        self.du = arb(0) if du is None else du
        self.dv = arb(0) if dv is None else dv

    def __add__(self, other):
        if isinstance(other, Dual2):
            return Dual2(self.val + other.val, self.du + other.du, self.dv + other.dv)
        return Dual2(self.val + other, self.du, self.dv)

    def __sub__(self, other):
        if isinstance(other, Dual2):
            return Dual2(self.val - other.val, self.du - other.du, self.dv - other.dv)
        return Dual2(self.val - other, self.du, self.dv)

    def __rsub__(self, other):
        return Dual2(other - self.val, -self.du, -self.dv)

    def __mul__(self, other):
        if isinstance(other, Dual2):
            return Dual2(
                self.val * other.val,
                self.du * other.val + self.val * other.du,
                self.dv * other.val + self.val * other.dv,
            )
        return Dual2(self.val * other, self.du * other, self.dv * other)

    def __rmul__(self, other):
        return self.__mul__(other)

    def __truediv__(self, other):
        if isinstance(other, Dual2):
            inv = arb(1) / other.val
            inv2 = inv * inv
            return Dual2(
                self.val * inv,
                (self.du * other.val - self.val * other.du) * inv2,
                (self.dv * other.val - self.val * other.dv) * inv2,
            )
        inv = arb(1) / other
        return Dual2(self.val * inv, self.du * inv, self.dv * inv)

    def sin(self):
        s = self.val.sin()
        c = self.val.cos()
        return Dual2(s, c * self.du, c * self.dv)

    def cos(self):
        s = self.val.sin()
        c = self.val.cos()
        return Dual2(c, -s * self.du, -s * self.dv)


def frac_to_arb(q):
    return arb(q.numerator) / arb(q.denominator)


def verify_d6_identities():
    """Verify exact D_6 tensor identities for b1=(1,0), b2=(1/2, s/2), b3=(1/2, -s/2), s=sqrt(3)."""
    # Represent polynomials in (q1, q2) over Q[sqrt(3)] by keeping track of powers of sqrt(3).
    # For homogeneous polynomials of degree 2 and 4 in (q1, q2), verify coefficient by coefficient.
    # t1 = q1
    # t2 = (1/2) q1 + (sqrt(3)/2) q2
    # t3 = (1/2) q1 - (sqrt(3)/2) q2
    # s1 = -q2
    # s2 = (sqrt(3)/2) q1 - (1/2) q2
    # s3 = -(sqrt(3)/2) q1 - (1/2) q2
    # Here s_j = b_j . q^perp with q^perp = (-q2, q1):
    # b1 . (-q2, q1) = -q2
    # b2 . (-q2, q1) = -(1/2) q2 + (sqrt(3)/2) q1
    # b3 . (-q2, q1) = -(1/2) q2 - (sqrt(3)/2) q1
    # Since t2, t3 and s2, s3 are conjugate under sqrt(3) -> -sqrt(3), odd powers of sqrt(3) cancel identically.

    # Degree 2: sum t_j^2 = (3/2)(q1^2 + q2^2)
    # Coeff of q1^2: 1 + 1/4 + 1/4 = 3/2
    # Coeff of q1 q2: 0 + sqrt(3)/2 - sqrt(3)/2 = 0
    # Coeff of q2^2: 0 + 3/4 + 3/4 = 3/2
    require(Fraction(1) + Fraction(1, 4) + Fraction(1, 4) == Fraction(3, 2), "sum t_j^2 q1^2")
    require(Fraction(3, 4) + Fraction(3, 4) == Fraction(3, 2), "sum t_j^2 q2^2")

    # Degree 4: sum t_j^4 = (9/8)(q1^4 + 2 q1^2 q2^2 + q2^4)
    # (a + b)^4 + (a - b)^4 = 2 a^4 + 12 a^2 b^2 + 2 b^4, with a = q1/2, b = (sqrt(3)/2) q2:
    # a^4 = q1^4/16, a^2 b^2 = (3/16) q1^2 q2^2, b^4 = (9/16) q2^4
    c_q1_4 = Fraction(1) + 2 * Fraction(1, 16)
    c_q1_2_q2_2 = 12 * Fraction(3, 16)
    c_q2_4 = 2 * Fraction(9, 16)
    require(c_q1_4 == Fraction(9, 8), "sum t_j^4 q1^4")
    require(c_q1_2_q2_2 == Fraction(9, 4), "sum t_j^4 q1^2 q2^2")
    require(c_q2_4 == Fraction(9, 8), "sum t_j^4 q2^4")

    # Degree 2 cross: sum t_j s_j = 0
    # t1 s1 = -q1 q2
    # t2 s2 + t3 s3 = 2*( (1/2)q1*(-1/2)q2 + (sqrt(3)/2)q2*(sqrt(3)/2)q1 )
    #               = 2*( -1/4 + 3/4 ) q1 q2 = +q1 q2
    # Odd powers of sqrt(3) in t2 s2 + t3 s3 cancel identically; q1^2 and q2^2 coeffs cancel between t2 s2 and t3 s3.
    c_ts_q1q2 = Fraction(-1) + 2 * (Fraction(-1, 4) + Fraction(3, 4))
    require(c_ts_q1q2 == Fraction(0), "sum t_j s_j = 0")

    # Degree 4 cross: sum t_j^3 s_j = 0
    # t1^3 s1 = -q1^3 q2
    # Write t2 = a + b, s2 = c - d, t3 = a - b, s3 = -c - d where:
    #   a = q1/2, b = (sqrt(3)/2) q2, c = (sqrt(3)/2) q1, d = q2/2.
    # (a+b)^3 (c-d) + (a-b)^3 (-c-d)
    #   = [(a+b)^3 - (a-b)^3] c - [(a+b)^3 + (a-b)^3] d
    #   = (6 a^2 b + 2 b^3) c - (2 a^3 + 6 a b^2) d.
    # Substitute a = q1/2, b = (sqrt(3)/2) q2, c = (sqrt(3)/2) q1, d = q2/2:
    # 6 a^2 b c = 6 * (1/4) * (3/4) q1^3 q2 = (9/8) q1^3 q2
    # 2 b^3 c   = 2 * (3*sqrt(3)/8) q2^3 * (sqrt(3)/2) q1 = (9/8) q1 q2^3
    # -2 a^3 d  = -2 * (1/8) * (1/2) q1^3 q2 = (-1/8) q1^3 q2
    # -6 a b^2 d = -6 * (1/2) * (3/4) * (1/2) q1 q2^3 = (-9/8) q1 q2^3
    c_t3s_31 = Fraction(-1) + Fraction(9, 8) - Fraction(1, 8)
    c_t3s_13 = Fraction(9, 8) - Fraction(9, 8)
    require(c_t3s_31 == Fraction(0), "sum t_j^3 s_j q1^3 q2")
    require(c_t3s_13 == Fraction(0), "sum t_j^3 s_j q1 q2^3")

    # Discrete curl identity: (1/3) sum_{b in B0} (w . b) b^perp = w^perp
    # Equivalent to (2/3) sum_{j=1}^3 b_j b_j^T = I_2:
    # (1,1): (2/3)(1 + 1/4 + 1/4) = 1
    # (2,2): (2/3)(0 + 3/4 + 3/4) = 1
    # (1,2): (2/3)(0 + sqrt(3)/4 - sqrt(3)/4) = 0
    require(Fraction(2, 3) * (Fraction(1) + Fraction(1, 4) + Fraction(1, 4)) == Fraction(1), "curl I11")
    require(Fraction(2, 3) * (Fraction(3, 4) + Fraction(3, 4)) == Fraction(1), "curl I22")
    print("CHECK 1 [D6 & discrete-curl exact tensor identities]: PASS")


def verify_bz_matrix_split():
    """Certify M_loc(q) <= P^T(q)/|q|^2 + delta0 * I_2 on all of BZ \\ {0} with delta0 = 1/500."""
    delta0_frac = Fraction(1, 500)
    pi_a = arb.pi()
    sqrt3_a = arb(3).sqrt()
    delta0_a = frac_to_arb(delta0_frac)

    # Part A: Analytical Taylor region 0 < |q| <= 21/20, which covers 0 < u <= 1/4 in Delta_fund.
    # On Delta_fund, max |q| at u = 1/4, v = 1 is (4*pi/3)*(1/4) = pi/3.
    r_max_frac = Fraction(21, 20)
    r_max_a = frac_to_arb(r_max_frac)
    require(pi_a / arb(3) < r_max_a, "pi/3 < 21/20")
    # Also |t_j| <= |q| <= 21/20 < sqrt(6) so t_j * sin(t_j) >= 0 and D(q).q >= 0.
    require(r_max_frac * r_max_frac < Fraction(6), "r_max^2 < 6")
    # Exact polynomial lower bound on (lambda_d(q)^2 - term1 - term2) / |q|^6:
    #   lam(q) >= |q|^2 - (1/16)|q|^4 > 0
    #   0 <= D(q).q <= |q|^2 - (1/8)|q|^4 + (1/160)|q|^6
    #   |D(q).q^perp| <= (1/320)|q|^6
    # Lower-bound lam(q)^2 - (D.q)^2 - (D.q^perp)^2 / (delta0 |q|^2):
    #   lam^2 >= |q|^4 (1 - (1/8)|q|^2 + (1/256)|q|^4)
    #   (D.q)^2 <= |q|^4 (1 - (1/4)|q|^2 + (1/64 + 1/80)|q|^4 - (1/640)|q|^6 + (1/25600)|q|^8)
    #     note 1/64 + 1/80 = 9/320.
    #   (D.q^perp)^2 / (delta0 |q|^2) <= (1/delta0) * (1/102400) |q|^10 = (500/102400)|q|^10 = (5/1024)|q|^10.
    # Therefore (lam^2 - term1 - term2) / |q|^6 >=
    #   1/8 - (9/320 - 1/256)|q|^2 - (5/1024)|q|^4 - (1/25600)|q|^6
    # (dropping the positive +(1/640)|q|^4 term from -(D.q)^2!).
    require(Fraction(1, 64) + Fraction(1, 80) == Fraction(9, 320), "taylor coeff 9/320")
    require(Fraction(9, 320) - Fraction(1, 256) == Fraction(31, 1280), "taylor coeff 31/1280")
    require(Fraction(1, 102400) / delta0_frac == Fraction(5, 1024), "taylor coeff 5/1024")
    r2 = r_max_frac * r_max_frac
    taylor_lb = (
        Fraction(1, 8)
        - Fraction(31, 1280) * r2
        - Fraction(5, 1024) * (r2 ** 2)
        - Fraction(1, 25600) * (r2 ** 3)
    )
    require(taylor_lb > Fraction(9, 100), "analytical Taylor coeff > 9/100")

    # Part B: Certified arb centered-form subdivision on (u, v) in [1/4, 1] x [0, 1].
    def gap_dual(u, v):
        q2 = (arb(2) * pi_a / sqrt3_a) * u
        q1 = (arb(2) * pi_a / arb(3)) * (u * v)
        q_sq = q1 * q1 + q2 * q2
        t1 = q1
        t2 = q1 * (arb(1) / arb(2)) + q2 * (sqrt3_a / arb(2))
        t3 = q1 * (arb(1) / arb(2)) - q2 * (sqrt3_a / arb(2))
        s1, c1 = t1.sin(), t1.cos()
        s2, c2 = t2.sin(), t2.cos()
        s3, c3 = t3.sin(), t3.cos()
        lam = ((arb(1) - c1) + (arb(1) - c2) + (arb(1) - c3)) * (arb(4) / arb(3))
        d1 = (s1 + (s2 + s3) * (arb(1) / arb(2))) * (arb(2) / arb(3))
        d2 = ((s2 - s3) * (sqrt3_a / arb(2))) * (arb(2) / arb(3))
        d_dot_q = d1 * q1 + d2 * q2
        d_dot_qp = d2 * q1 - d1 * q2
        return lam * lam - (d_dot_q * d_dot_q) / (q_sq * delta0_a + arb(1)) - (d_dot_qp * d_dot_qp) / (q_sq * delta0_a)

    def eval_centered(u0, u1, v0, v1):
        um = (u0 + u1) / arb(2)
        vm = (v0 + v1) / arb(2)
        ru = (u1 - u0) / arb(2)
        rv = (v1 - v0) / arb(2)
        mid = gap_dual(Dual2(um, arb(1), arb(0)), Dual2(vm, arb(0), arb(1))).val
        box = gap_dual(Dual2(arb(um, ru), arb(1), arb(0)), Dual2(arb(vm, rv), arb(0), arb(1)))
        centered = mid + box.du * arb(0, ru) + box.dv * arb(0, rv)
        return centered if centered.lower() > box.val.lower() else box.val

    # Track exact rational box endpoints to guarantee exact partition coverage!
    stack = [(Fraction(1, 4), Fraction(1), Fraction(0), Fraction(1), 0)]
    certified_boxes = 0
    total_area = Fraction(0)
    min_lb_bound = arb(1000)
    max_depth = 0
    while stack:
        u0, u1, v0, v1, depth = stack.pop()
        if depth > max_depth:
            max_depth = depth
        g = eval_centered(frac_to_arb(u0), frac_to_arb(u1), frac_to_arb(v0), frac_to_arb(v1))
        if g > arb(0):
            certified_boxes += 1
            total_area += (u1 - u0) * (v1 - v0)
            gl = g.lower()
            if gl < min_lb_bound:
                min_lb_bound = gl
        else:
            require(depth < 12, f"BZ subdivision failed at depth {depth}")
            um = (u0 + u1) / 2
            vm = (v0 + v1) / 2
            stack.append((u0, um, v0, vm, depth + 1))
            stack.append((u0, um, vm, v1, depth + 1))
            stack.append((um, u1, v0, vm, depth + 1))
            stack.append((um, u1, vm, v1, depth + 1))

    require(total_area == Fraction(3, 4), "exact area coverage of [1/4, 1] x [0, 1]")
    require(min_lb_bound > frac_to_arb(Fraction(9, 10000)), "BZ gap lower bound > 9e-4")
    print(
        f"CHECK 2 [BZ split delta0=1/500]: PASS "
        f"(Taylor lb={taylor_lb} > 9/100; arb boxes={certified_boxes}, max_depth={max_depth}, area={total_area}, min_lb > 9/10000)"
    )


def verify_quintic_hermite_and_annulus_hessian():
    """Verify quintic Hermite spline bounds and annulus Hessian bound ||D^2 b_s||_op <= 12/W."""
    # p(t) = 1 - 10 t^3 + 15 t^4 - 6 t^5
    # p'(t) = -30 t^2 (1 - t)^2
    # p''(t) = -60 t (1 - t) (1 - 2 t)
    def p_val(t):
        return Fraction(1) - 10 * t**3 + 15 * t**4 - 6 * t**5

    def dp_val(t):
        return -30 * t**2 * (1 - t) ** 2

    def dpp_val(t):
        return -60 * t * (1 - t) * (1 - 2 * t)

    require(p_val(Fraction(0)) == Fraction(1) and p_val(Fraction(1)) == Fraction(0), "p endpoints")
    require(dp_val(Fraction(0)) == Fraction(0) and dp_val(Fraction(1)) == Fraction(0), "p' endpoints")
    require(dpp_val(Fraction(0)) == Fraction(0) and dpp_val(Fraction(1)) == Fraction(0), "p'' endpoints")
    # |p'(t)| = 30 (t(1-t))^2 <= 30 * (1/4)^2 = 15/8 (attained at t=1/2)
    require(-dp_val(Fraction(1, 2)) == Fraction(15, 8), "max |p'| = 15/8")

    # |p''(t)| on [0, 1]: critical points of g(t) = t(1-t)(1-2t) satisfy
    # g'(t) = 1 - 6t + 6t^2 = 0 => (2t - 1)^2 = 1/3 => t(1-t) = (1 - (2t-1)^2)/4 = 1/6,
    # so g(t)^2 = (1/6)^2 * (1/3) = 1/108, and max |p''(t)|^2 = 3600 / 108 = 100 / 3 < 36 = 6^2.
    require(Fraction(3600, 108) == Fraction(100, 3) and Fraction(100, 3) < Fraction(36), "max |p''|^2 = 100/3 < 36")

    # Ball flattening Hessian amplification:
    # ||D^2 u^(i)||_op <= (1 + 2*(15/8)*4 + 8*6) H = 64 H
    amp = Fraction(1) + 2 * Fraction(15, 8) * Fraction(4) + Fraction(8) * Fraction(6)
    require(amp == Fraction(64), "flattening amplification = 64")

    # Annulus Hessian bound: ||A(t, theta)||_op <= max(45/8, sup_{t in [0,1]} |a(t)|)
    # where a(t) = 2 p'(t) + (3/2 + t) p''(t).
    # Verify 45/8 < 12, and certify |a(t)| < 12 on [0, 1] by arb subdivision!
    require(Fraction(45, 8) < Fraction(12), "45/8 < 12")

    def a_eval_arb(t):
        dp = arb(-30) * (t * t) * ((arb(1) - t) * (arb(1) - t))
        dpp = arb(-60) * t * (arb(1) - t) * (arb(1) - arb(2) * t)
        return arb(2) * dp + (arb(3) / arb(2) + t) * dpp

    stack = [(Fraction(0), Fraction(1), 0)]
    boxes = 0
    area = Fraction(0)
    max_ub = arb(0)
    while stack:
        t0, t1, depth = stack.pop()
        tm = frac_to_arb((t0 + t1) / 2)
        tr = frac_to_arb((t1 - t0) / 2)
        val = abs(a_eval_arb(arb(tm, tr)))
        if val < arb(12):
            boxes += 1
            area += t1 - t0
            vu = val.upper()
            if vu > max_ub:
                max_ub = vu
        else:
            require(depth < 14, f"a(t) subdivision failed at depth {depth}")
            tmid = (t0 + t1) / 2
            stack.append((t0, tmid, depth + 1))
            stack.append((tmid, t1, depth + 1))

    require(area == Fraction(1), "exact coverage of [0, 1] for |a(t)| < 12")
    require(max_ub < arb(12), "|a(t)| < 12 certified")
    print(f"CHECK 3 [Quintic Hermite & annulus Hessian <= 12/W]: PASS (amp=64, 1D arb boxes={boxes}, sup|a(t)| < 12)")


def verify_constants_and_inequalities():
    """Certify all combinatorial, geometric, packing, spin-wave, and final threshold constants."""
    alpha_frac = Fraction(3, 2)
    m_exp = 18
    M = 2 ** m_exp  # 262144
    b_int = m_exp + 5  # 23
    k_star = 10

    alpha_a = frac_to_arb(alpha_frac)
    M_a = arb(M)
    sqrt2_a = arb(2).sqrt()
    sqrt3_a = arb(3).sqrt()
    pi_a = arb.pi()
    ln2_a = arb(2).log()
    ln3_a = arb(3).log()
    ln6_a = arb(6).log()
    e_a = arb(1).exp()

    # 1. Lemma 4.1 torus covering: 2*2^{gamma(k)} + 2*M*2^{alpha*(gamma(k)+1)} < 2^{k-1} - 1 for all k >= b_int
    # Since alpha*gamma(k) <= k - b_int and gamma(k) <= k - b_int:
    # LHS <= (2 + 2*M*2^{3/2}) * 2^{k - b_int}. Require (2 + 2*M*2^{3/2}) / 2^{b_int} <= 1/4,
    # since (1/4)*2^k < 2^{k-1} - 1 for all k >= 3 (and b_int = 23 >= 3).
    cov_ratio = (arb(2) + arb(2 * M) * (arb(2) * sqrt2_a)) / arb(2 ** b_int)
    require(cov_ratio < arb(1) / arb(4), "Lemma 4.1 torus covering ratio < 1/4")
    require(2 ** (b_int - 2) < 2 ** (b_int - 1) - 1, "2^{k-2} < 2^{k-1} - 1 for k >= b_int")

    # Check |S_{gamma(k)}(rho)| >= 2 for b_int <= k <= n(rho) = ceil(log2(M d^alpha)):
    # k < m_exp + 1 + (3/2) log2(d) => gamma(k) <= (2/3)(k - b_int) < log2(d) - (2/3)*(b_int - m_exp - 1) = log2(d) - 8/3 < log2(d) - 1.
    require(Fraction(2, 3) * Fraction(b_int - m_exp - 1) > Fraction(1), "gamma(k) < log2(d) - 1")

    # 2. Proposition 2.1 constants: k0, D_{1,1}, D_{1,0}
    # k0 = ceil(alpha * (b_int + 1) / (alpha - 1)) = 3 * 24 = 72
    k0_frac = alpha_frac * Fraction(b_int + 1) / (alpha_frac - Fraction(1))
    require(k0_frac == Fraction(72), "k0 = 72")
    k0 = 72
    D11_frac = Fraction(4) * alpha_frac * alpha_frac / ((alpha_frac - Fraction(1)) * (Fraction(2) - alpha_frac))
    require(D11_frac == Fraction(36), "D_{1,1} = 36")
    D11 = 36
    p_exp = ln2_a / (arb(3) / arb(2)).log()  # 1 / log_2(3/2)
    require(p_exp > arb(1), "p = 1/log2(3/2) > 1")
    D10_exact = arb(k0 + 1) + arb(k0) / (p_exp - arb(1)) + arb(k_star * D11)
    D10_int = 535
    require(D10_exact < arb(D10_int), "D_{1,0} < 535")

    # 3. Combinatorial constant D_2 = 25 * ln(3)
    D2_a = arb(25) * ln3_a

    # 4. Biharmonic spin-wave geometric inequalities (k >= k_star = 10, R1 = (3/2)*2^k, R2 = (5/2)*2^k)
    W_min = 2 ** k_star  # 1024
    # Inner square s fits inside B_2(c_s, R1 - 2): sqrt(3)/2 * W < (3/2) * W - 2
    require((sqrt3_a / arb(2)) * arb(W_min) < (arb(3) / arb(2)) * arb(W_min) - arb(2), "s inside R1 - 2")
    # Concentric nesting disjointness: R2(k1) + 1 < R1(k1 + 1) - 1 => (5/2) W + 1 < 3 W - 1 => W/2 > 2
    require(Fraction(W_min, 2) > Fraction(2), "concentric annulus gap > 0")
    # Case 2 induction check: 2 M 2^{alpha*(l+2)} - 2 * 2^l > 2 M 2^{alpha*(l+1)} for all l >= 1
    require(arb(2 * M) * (arb(2) * sqrt2_a - arb(1)) > arb(2), "Case 2 concentric induction separation")
    # Case 3 (non-concentric nesting): 2^{k2} > 2 M 2^{3(k1+1)/2} >= 2 M 2^{3/2} 2^{k1}.
    # Any z in supp(Delta_d u_{s1}) satisfies |z - x|_2 <= R2(k1) + 1 + (sqrt(3)/2) 2^{k1} < 4 * 2^{k1}.
    require(arb(5) / arb(2) + sqrt3_a / arb(2) + arb(1) / arb(W_min) < arb(4), "|z - x|_2 < 4 * 2^{k1}")
    # Hence |z - c_{s2}|_2 < (sqrt(3)/2 + 4 / (2 M 2^{3/2})) 2^{k2} < (3/2) 2^{k2} - 2 = R1(k2) - 2
    require(
        sqrt3_a / arb(2) + arb(4) / (arb(2 * M) * arb(2) * sqrt2_a)
        < arb(3) / arb(2) - arb(2) / arb(W_min),
        "non-concentric inner nesting",
    )
    # Case 1 (disjoint s1, s2 with k1 <= k2): d_2(c_{s2}, c_{s1}) >= (sqrt(3)/2)(2 M 2^{3(k2+1)/2} - 2^{k1}) > R2(k2) + R2(k1) + 2
    require(
        (sqrt3_a / arb(2)) * (arb(2 * M) * arb(2) * sqrt2_a - arb(1))
        > arb(5) + arb(2) / arb(W_min),
        "disjoint separated squares have disjoint annuli",
    )
    # supp(Delta_d u_{s, rho*}) subset D(rho*):
    # For any x in B_2(c_s, R2 + 1), d_infty(x, c_s) <= (2/sqrt(3))*(R2 + 1).
    # Since s in S_k^sep, d_infty(rho*) >= 2 M 2^{3(k+1)/2}.
    # Require (2/sqrt(3)) * (5/2 * 2^k + 1) < d_infty(rho*) - 2^k/2 (so d_infty(x, c(rho*)) < 2 d_infty(rho*)):
    require(
        (arb(2) / sqrt3_a) * (arb(5) / arb(2) + arb(1) / arb(W_min)) + arb(1) / arb(2)
        < arb(2 * M) * arb(2) * sqrt2_a,
        "supp(Delta_d u_s) subset D(rho*)",
    )
    # Non-wrapping on torus: L >= 4 M 2^{3(k+1)/2}, require (2/sqrt(3)) * 3 * 2^k < L / 4
    require((arb(6) / sqrt3_a) < arb(M) * arb(2) * sqrt2_a, "annulus does not wrap torus")

    # Radius of Euclidean ball B(rho') = B_2(c(rho'), r(rho')), r(rho') = 2*sqrt(3)*d + 4:
    # Check D^{++}(rho') subset B(rho'): sqrt(3)*(2d + 2) < 2*sqrt(3)*d + 4
    require(arb(2) * sqrt3_a < arb(4), "D^{++}(rho') subset B(rho')")
    # Check r(rho') <= 8 d (for d >= 1) and r(rho') >= 2*sqrt(3) + 4 > 7.46 => 2 r + 2 <= (7/3) r
    require(arb(2) * sqrt3_a + arb(4) < arb(8), "r(rho') <= 8 d")
    require((arb(2) * sqrt3_a + arb(4)) / arb(3) > arb(2), "2 r + 2 <= (7/3) r")

    # Annulus-touching bound for rho' in N_0(rho*):
    # d_infty(rho', rho*) < (10/sqrt(3)) W + (4/sqrt(3)) * 8 d < 6 W + 19 d
    require(arb(10) / sqrt3_a < arb(6), "10/sqrt(3) < 6")
    require(arb(32) / sqrt3_a < arb(19), "32/sqrt(3) < 19")
    # Also M/(2 sqrt(2)) - 19 > M/3
    require(M_a / (arb(2) * sqrt2_a) - arb(19) > M_a / arb(3), "M/(2 sqrt(2)) - 19 > M/3")
    # Hence d^{3/2} < (18/M) W => rho_l = (M/3) 2^{3l/2} < 6 W,
    # and 4 r(rho') <= 32 d < 32 * (18/M)^{2/3} * W^{2/3} <= 32 * (18/M)^{2/3} * W_min^{-1/3} * W < (1/100) W
    max_4r_over_W = arb(32) * (arb(18) / M_a) ** (arb(2) / arb(3)) * (arb(W_min) ** (-arb(1) / arb(3)))
    require(max_4r_over_W < arb(1) / arb(100), "4 r(rho') < (1/100)(R2 - R1)")

    # Parent-child separation (j < i, 2 B_i cap 2 B_j != empty, d_i <= d_j):
    # (5/2) r_j >= (sqrt(3)/2 * M - 17) d_i^{3/2} > (5/6) M d_i^{3/2} => r_j > (M/3) d_i^{3/2}
    require(arb(5) * sqrt3_a + arb(8) < arb(17), "5*sqrt(3) + 8 < 17")
    require((sqrt3_a / arb(2)) * M_a - arb(17) > (arb(5) / arb(6)) * M_a, "parent-child r_j > (M/3) d_i^{3/2}")
    # Therefore r_j > (M/24) r_i > 10000 r_i > 4 r_i, and 2 r_j + 2 r_i < 3 r_j
    require(Fraction(M, 24) > Fraction(10000), "r_j > 10000 r_i")

    # Pairwise disjointness of B_2(c_i, rho_l) at dyadic scale l (rho_l = (M/3) 2^{3l/2}):
    require((sqrt3_a / arb(2)) * M_a - arb(4) * sqrt3_a > (arb(2) / arb(3)) * M_a, "disjointness 2 rho_l")

    # 5. Biharmonic energy bound C_biharm and D_3
    # Geometric ratio q = 73728 * 64^2 / M^2
    q_frac = Fraction(144 * 256 * 2 * (64 ** 2), M ** 2)
    require(q_frac < Fraction(1, 200), "nesting geometric ratio q < 1/200")
    q_a = frac_to_arb(q_frac)

    # Bulk Voronoi-cell bound on {R1 - 1 <= |r - c_s|_2 <= R2 + 1}:
    # Area of {R1 - 2 <= |x - c_s|_2 <= R2 + 2} is pi * (4 W^2 + 16 W) <= (257/64) pi W^2 (for W >= 1024).
    require(Fraction(4) + Fraction(16, W_min) == Fraction(257, 64), "annulus area factor 257/64")
    # Voronoi circumradius 1/sqrt(3) < 1:
    require(arb(1) / sqrt3_a < arb(1), "Voronoi circumradius < 1")

    # C_biharm = 4 * 12^2 * ( (257*pi)/(32*sqrt(3)) + (2*pi/sqrt(3)) * (49/9) * (373248 * 64^2) / (M^2 * (1 - q)) )
    H0_sq = arb(144)
    bulk_a = arb(4) * H0_sq * (arb(257) * pi_a) / (arb(32) * sqrt3_a)
    pert_num = arb(729 * 256 * 2 * (64 ** 2))
    pert_a = arb(4) * H0_sq * (arb(2) * pi_a / sqrt3_a) * (arb(49) / arb(9)) * pert_num / (M_a * M_a * (arb(1) - q_a))
    C_biharm_a = bulk_a + pert_a
    C_biharm_int = 8650
    require(C_biharm_a < arb(C_biharm_int), "C_biharm < 8650")

    D3_lb = arb(1) / (sqrt3_a * arb(C_biharm_int))

    # 6. Claim 3.1 constant D_4 = 1 (from 36/49 < 1, |t| <= 2/7 < 1/2)
    require(Fraction(2, 7) < Fraction(1, 2), "|t| <= 2/7 < 1/2")
    require(Fraction(4, 7) + Fraction(8, 49) == Fraction(36, 49) and Fraction(36, 49) < Fraction(1), "D_4 = 36/49 < 1")

    # 7. Final explicit thresholds B_* and C_0 (with lambda_d = 2 ln 2)
    lam_d = arb(2) * ln2_a
    B_star_exact = (D2_a + lam_d) * arb(D11) / D3_lb
    C0_exact = (D2_a + lam_d) * arb(D10_int) + D2_a + ln6_a

    B_star_int = 16000000  # 1.6 * 10^7
    C0_int = 15500
    require(B_star_exact < arb(B_star_int), "B_* < 16,000,000")
    require(C0_exact < arb(C0_int), "C_0 < 15,500")

    # Check auxiliary inequalities used in Step 4 / Theorems 1 & 2:
    # (a) 1/(4 e^2) < 1/8  (guarantees |z(beta, rho, N)| < 1/8 when beta E_c' >= C_0 + 1)
    require(arb(1) / (arb(4) * e_a * e_a) < arb(1) / arb(8), "1/(4 e^2) < 1/8")
    # (b) (9/4)/e < 1  (guarantees sup_{n>=2} n^2 e^{-sn} = 4 e^{-2s} for s >= 1)
    require((arb(9) / arb(4)) / e_a < arb(1), "9/(4 e) < 1")
    # (c) e^{-C_0} < 1/3  (guarantees single-site weight W(v) >= 1 - 3z > 0)
    require((-arb(C0_int)).exp() < arb(1) / arb(3), "e^{-C_0} < 1/3")

    print(
        f"CHECK 4 [All constants & thresholds]: PASS "
        f"(M=2^{m_exp}, alpha=3/2, b={b_int}, k*={k_star}, k0={k0}, D11={D11}, D10<={D10_int}, "
        f"q={q_frac}, C_biharm<={C_biharm_int}, B*<={B_star_int}, C0<={C0_int})"
    )


def verify_finite_torus_parseval_and_bounds():
    """Exact ball-arithmetic verification of Parseval core-energy shift on ALL 175 neutral configs of L=2
    and interior-mode structure of L=3."""
    pi_a = arb.pi()
    sqrt3_a = arb(3).sqrt()
    half = arb(1) / arb(2)

    e1 = (arb(1), arb(0))
    e2 = (half, sqrt3_a / arb(2))
    e3 = (half, -sqrt3_a / arb(2))
    B0 = [
        e1, (-e1[0], -e1[1]),
        e2, (-e2[0], -e2[1]),
        e3, (-e3[0], -e3[1]),
    ]
    B0_int = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]
    g1 = (arb(2) * pi_a, -arb(2) * pi_a / sqrt3_a)
    g2 = (arb(0), arb(4) * pi_a / sqrt3_a)

    # Check e_i . g_j = 2*pi*delta_ij in arb (difference contains 0 with tiny radius)
    tol = arb(1) / arb(10 ** 25)
    require(abs(e1[0] * g1[0] + e1[1] * g1[1] - arb(2) * pi_a) < tol, "e1.g1 = 2pi")
    require(abs(e1[0] * g2[0] + e1[1] * g2[1]) < tol, "e1.g2 = 0")
    require(abs(e2[0] * g1[0] + e2[1] * g1[1]) < tol, "e2.g1 = 0")
    require(abs(e2[0] * g2[0] + e2[1] * g2[1] - arb(2) * pi_a) < tol, "e2.g2 = 2pi")

    # Build exact L=2 real-space interaction matrix G_2 and shifted G_{2,delta0}
    L = 2
    area = (sqrt3_a / arb(2)) * arb(L * L)
    delta0 = arb(1) / arb(500)

    # For L=2, the 3 nonzero modes are (m, n) in {(1,0), (0,1), (1,1)}:
    # (1,0): k = g1/2, minimal reps R_k = {+g1/2, -g1/2} (|R_k| = 2)
    # (0,1): k = g2/2, minimal reps R_k = {+g2/2, -g2/2} (|R_k| = 2)
    # (1,1): k = (g1+g2)/2, minimal reps R_k = {+(g1+g2)/2, -(g1+g2)/2} (|R_k| = 2)
    # Note P^T(-q) = P^T(q), so M(k) = P^T(q)/|q|^2 for each of the 3 M-points!
    m_pts = [
        (g1[0] / arb(2), g1[1] / arb(2)),
        (g2[0] / arb(2), g2[1] / arb(2)),
        ((g1[0] + g2[0]) / arb(2), (g1[1] + g2[1]) / arb(2)),
    ]
    # Verify M(k) <= lambda_d(k)^{-1} I_2 and M_loc(k) <= M(k) + delta0 I_2 directly at all 3 M-points
    M_mats = []
    for q in m_pts:
        q2 = q[0] * q[0] + q[1] * q[1]
        m00 = (arb(1) - q[0] * q[0] / q2) / q2
        m01 = (-q[0] * q[1] / q2) / q2
        m11 = (arb(1) - q[1] * q[1] / q2) / q2
        M_mats.append((m00, m01, m11))

    sites = [(0, 0), (1, 0), (0, 1), (1, 1)]
    # Enumerate ALL neutral configs on Lambda_2 (at most 1 unit Burgers vector per site)
    opts_int = [(0, 0)] + B0_int
    opts_vec = [(arb(0), arb(0))] + B0
    neutral_count = 0
    K_a = arb(1)
    Ec_a = arb(1) / arb(2)
    Ec_prime_a = Ec_a - delta0 * K_a / sqrt3_a

    # Precompute phase table cos(k . r_i) for L=2: since k = (m g1 + n g2)/2, k.r = pi*(m*a + n*b) -> +/- 1!
    k_int = [(1, 0), (0, 1), (1, 1)]
    for i0 in range(7):
        for i1 in range(7):
            for i2 in range(7):
                for i3 in range(7):
                    sx = opts_int[i0][0] + opts_int[i1][0] + opts_int[i2][0] + opts_int[i3][0]
                    sy = opts_int[i0][1] + opts_int[i1][1] + opts_int[i2][1] + opts_int[i3][1]
                    if sx != 0 or sy != 0:
                        continue
                    neutral_count += 1
                    idxs = (i0, i1, i2, i3)
                    n_charges = sum(1 for ix in idxs if ix != 0)
                    # Compute H_L(b) and H_{L,delta0}(b) via Fourier sum
                    e_int = arb(0)
                    e_int_d = arb(0)
                    for (km, kn), (m00, m01, m11) in zip(k_int, M_mats):
                        bx = arb(0)
                        by = arb(0)
                        for s_idx, (sa, sb) in enumerate(sites):
                            sgn = arb(1) if ((km * sa + kn * sb) % 2 == 0) else arb(-1)
                            v = opts_vec[idxs[s_idx]]
                            bx += sgn * v[0]
                            by += sgn * v[1]
                        quad = bx * bx * m00 + arb(2) * bx * by * m01 + by * by * m11
                        quad_d = quad + delta0 * (bx * bx + by * by)
                        e_int += quad
                        e_int_d += quad_d
                    H1 = (K_a / (arb(2) * area)) * e_int + Ec_a * arb(n_charges)
                    H2 = (K_a / (arb(2) * area)) * e_int_d + Ec_prime_a * arb(n_charges)
                    require(abs(H1 - H2) < tol, "Parseval exact match on Lambda_2")

    require(neutral_count == 175, "exact neutral config count on Lambda_2 is 175")

    # Also verify L=3 mode classification (6 interior modes with |R_k|=1, 2 K-point boundary modes with |R_k|=3)
    # and direct PSD check of M_rem(k) = M(k) + delta0 I_2 - M_loc(k) on all nonzero modes of Lambda_2 and Lambda_3.
    shifts = [
        (arb(a) * g1[0] + arb(b) * g2[0], arb(a) * g1[1] + arb(b) * g2[1])
        for a in range(-2, 3)
        for b in range(-2, 3)
    ]
    b_vecs = [e1, e2, e3]
    interior_l3 = 0
    boundary_l3 = 0
    for L_test in (2, 3):
        for m in range(L_test):
            for n in range(L_test):
                if m == 0 and n == 0:
                    continue
                kx = (arb(m) * g1[0] + arb(n) * g2[0]) / arb(L_test)
                ky = (arb(m) * g1[1] + arb(n) * g2[1]) / arb(L_test)
                cands = [(kx + sx, ky + sy) for (sx, sy) in shifts]
                lens = [cx * cx + cy * cy for (cx, cy) in cands]
                # Find minimum length using midpoint comparison, then certify strict separation from non-minimal reps
                min_idx = 0
                for idx in range(1, len(lens)):
                    if lens[idx].mid() < lens[min_idx].mid():
                        min_idx = idx
                min_len = lens[min_idx]
                R_k = []
                for idx, lv in enumerate(lens):
                    if abs(lv - min_len) < arb(1) / arb(10 ** 10):
                        R_k.append(cands[idx])
                    else:
                        require(lv > min_len + arb(1) / arb(100), "strict separation of non-minimal reps")
                if L_test == 3:
                    if len(R_k) == 1:
                        interior_l3 += 1
                    else:
                        require(len(R_k) == 3, "L=3 boundary modes are K-points with |R_k|=3")
                        boundary_l3 += 1
                m00 = arb(0)
                m01 = arb(0)
                m11 = arb(0)
                for qx, qy in R_k:
                    q2 = qx * qx + qy * qy
                    m00 += (arb(1) - qx * qx / q2) / q2
                    m01 += (-qx * qy / q2) / q2
                    m11 += (arb(1) - qy * qy / q2) / q2
                inv_rk = arb(1) / arb(len(R_k))
                m00 *= inv_rk
                m01 *= inv_rk
                m11 *= inv_rk
                # Compute M_loc(k)
                lam = arb(0)
                dx = arb(0)
                dy = arb(0)
                for bx, by in b_vecs:
                    t = kx * bx + ky * by
                    lam += (arb(4) / arb(3)) * (arb(1) - t.cos())
                    s = t.sin()
                    dx += (arb(2) / arb(3)) * s * bx
                    dy += (arb(2) / arb(3)) * s * by
                dpx, dpy = -dy, dx
                inv_l2 = arb(1) / (lam * lam)
                r00 = m00 + delta0 - dpx * dpx * inv_l2
                r01 = m01 - dpx * dpy * inv_l2
                r11 = m11 + delta0 - dpy * dpy * inv_l2
                # 2x2 symmetric matrix is strictly positive definite iff r00 > 0 and det > 0
                require(r00 > arb(0) and (r00 * r11 - r01 * r01) > arb(0), f"M_rem > 0 on L={L_test} ({m},{n})")
                # Also verify M(k) <= lam^{-1} I_2 directly:
                u00 = arb(1) / lam - m00
                u01 = -m01
                u11 = arb(1) / lam - m11
                require(u00 > arb(0) and (u00 * u11 - u01 * u01) > arb(0), f"M(k) < lam^-1 I on L={L_test} ({m},{n})")

    require(interior_l3 == 6 and boundary_l3 == 2, "L=3 has 6 interior and 2 boundary modes")
    print(
        f"CHECK 5 [Exact L=2 Parseval ({neutral_count} neutral configs) & L=2,3 mode PSD checks]: PASS"
    )


def verify_algebraic_identities():
    """Verify exact rational coefficients in trigonometric splitting identity (Lemma 4.3)."""
    # (1 + K1 cos1)(1 + K2 cos2) = p1(1 + 3 K1 cos1) + p2(1 + 3 K2 cos2)
    #   + p3(1 + 3 K1 K2 cos(th1 - th2)) + p4(1 + 3 K1 K2 cos(th1 + th2))
    # with p1=p2=1/3, p3=p4=1/6, using cos(th1-th2)+cos(th1+th2) = 2 cos1 cos2.
    p1, p2, p3, p4 = Fraction(1, 3), Fraction(1, 3), Fraction(1, 6), Fraction(1, 6)
    require(p1 + p2 + p3 + p4 == Fraction(1), "convex weights sum to 1")
    require(p1 * 3 == Fraction(1) and p2 * 3 == Fraction(1), "linear cosine coeffs match")
    require((p3 * 3 + p4 * 3) == Fraction(1), "quadratic cosine product coeff matches (using sum = 2 c1 c2 => 1/2 each)")
    # p3*3*cos(th1-th2) + p4*3*cos(th1+th2) = (1/2)*(cos(th1-th2)+cos(th1+th2)) = cos1 cos2.
    require(p3 * 3 == Fraction(1, 2) and p4 * 3 == Fraction(1, 2), "product-to-sum half-weights exact")
    print("CHECK 6 [Trigonometric convex-splitting exact rational weights]: PASS")


def main():
    if len(sys.argv) != 1:
        print("FAIL: unexpected command-line arguments")
        print("NOT VERIFIED")
        sys.exit(2)

    flint.ctx.dps = 40
    verify_d6_identities()
    verify_bz_matrix_split()
    verify_quintic_hermite_and_annulus_hessian()
    verify_constants_and_inequalities()
    verify_finite_torus_parseval_and_bounds()
    verify_algebraic_identities()
    print("VERIFIED")


if __name__ == "__main__":
    main()
