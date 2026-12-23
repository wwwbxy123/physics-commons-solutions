#!/usr/bin/env python3
"""Standalone exact-arithmetic verifier for PC-3979 (proof.md).

Uses only the Python standard library (fractions.Fraction and exact integers).
Zero floating-point operations, zero external dependencies, zero network access.

Verifies:
  1. Certified rational enclosures of pi (Machin's formula with alternating-series
     remainder) and e (Taylor series with geometric remainder).
  2. Every explicit numerical inequality and constant in proof.md (Sections 1-7).
  3. Exact polynomial/differential-ring identities for:
     - (d_y + b) E_f = E_g,
     - similarity-variable transform of E_g to E_h,
     - (d_z + z/2) R = e^{-z^2/8} (d_s h + H h + kappa e^s Phi d_x h - B(h, d_x h)),
     - weak-formulation identity and factorization of a_alpha and (6.4),
     - divergence-form identity in Section 7,
     - A(d_z - z/4) a - a/2 = -H a - a, and d_z^2 F, d_z^3 F,
     - (1 + u)^3 - 4 u^2 = u(u - 1/2)^2 + (11/4) u + 1,
     - mu(1 - mu^2)/(1 + mu^2)^2 - mu/(1 + mu^2) = -2 mu^3/(1 + mu^2)^2,
     - Gaussian heat-kernel inequality (1 + t)(ybar^2 + d^2/t) - (ybar + d)^2,
     - Hermitian operator Q(mu) and Lemma 3.1 algebraic identity,
     - kappa = 0 Burgers projection <B(psi_0, psi_0), psi_0> = -3 pi^{-3/4}.
  4. Exact Hermite polynomial identities, orthogonality, H psi_{2n} = n psi_{2n},
     and exact integrals <Phi psi_{2m}, psi_{2n}> (in Q + Q/pi up to normalization)
     for 0 <= m, n <= 6, including Phi_bar = 1/2, ||chi||^2 = 1/12,
     c_2 = 1/(pi sqrt(2)), and Bessel's inequality sum_{n=1}^6 |<Phi psi_0, psi_{2n}>|^2 < 1/12.
  5. Certified rational-interval LDL* positive-definiteness checks of the
     Galerkin hypocoercive dissipation matrix M_diss(mu) from Lemma 3.1 for
     M in {1, 2, 4, 6} over rational mu spanning [-10^6, 10^6] (and exact
     mu = 0 check), plus negative consistency checks confirming that flipping
     the sign of eta or choosing sigma too large (sigma = 1/20) is rejected.

Note: PC-3979 is an expert-verified PDE problem. This script certifies the
algebraic identities, exact integrals, explicit constant inequalities, and
finite-dimensional Galerkin consistency checks; the infinite-dimensional
functional-analytic arguments are proved in proof.md.
"""

from fractions import Fraction
import sys

F = Fraction
ZERO = F(0)
ONE = F(1)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError("Verification check rejected: " + msg)


def fact(n: int) -> int:
    out = 1
    for i in range(2, n + 1):
        out *= i
    return out


def isqrt_floor(n: int) -> int:
    require(n >= 0, "isqrt_floor negative input")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


# ---------------------------------------------------------------------------
# 1. Certified rational intervals for pi, e, and sqrt
# ---------------------------------------------------------------------------

def atan_inv_bounds(q: int, terms: int) -> tuple[Fraction, Fraction]:
    """Return [lo, hi] enclosing arctan(1/q) for integer q >= 2, terms >= 1.

    Uses the strictly decreasing alternating series sum_{k>=0} (-1)^k / ((2k+1) q^{2k+1}).
    """
    require(q >= 2 and terms >= 1, "invalid atan_inv_bounds args")
    s = ZERO
    for k in range(terms):
        term = F(1, (2 * k + 1) * (q ** (2 * k + 1)))
        if k % 2 == 0:
            s += term
        else:
            s -= term
    nxt = F(1, (2 * terms + 1) * (q ** (2 * terms + 1)))
    if terms % 2 == 0:
        # Next term is positive: s < arctan(1/q) < s + nxt
        return (s, s + nxt)
    # Next term is negative: s - nxt < arctan(1/q) < s
    return (s - nxt, s)


def pi_bounds() -> tuple[Fraction, Fraction]:
    """Machin's formula: pi = 16 arctan(1/5) - 4 arctan(1/239)."""
    a_lo, a_hi = atan_inv_bounds(5, 30)
    b_lo, b_hi = atan_inv_bounds(239, 10)
    return (16 * a_lo - 4 * b_hi, 16 * a_hi - 4 * b_lo)


def e_bounds(terms: int = 12) -> tuple[Fraction, Fraction]:
    """Taylor series for e with 0 < sum_{k>N} 1/k! < 1/(N * N!)."""
    require(terms >= 2, "invalid e_bounds terms")
    s = sum((F(1, fact(k)) for k in range(terms + 1)), ZERO)
    rem = F(1, terms * fact(terms))
    return (s, s + rem)


class Ival:
    """Closed rational interval [lo, hi] with optional outward dyadic rounding."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: Fraction, hi: Fraction) -> None:
        require(lo <= hi, "inverted interval")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def exact(x: Fraction) -> "Ival":
        return Ival(x, x)

    def round_out(self, bits: int = 160) -> "Ival":
        scale = 1 << bits
        lo_num = (self.lo.numerator * scale) // self.lo.denominator
        hi_num = -((-self.hi.numerator * scale) // self.hi.denominator)
        return Ival(F(lo_num, scale), F(hi_num, scale))

    def __add__(self, other: "Ival") -> "Ival":
        return Ival(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: "Ival") -> "Ival":
        return Ival(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self) -> "Ival":
        return Ival(-self.hi, -self.lo)

    def __mul__(self, other: "Ival") -> "Ival":
        prods = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        return Ival(min(prods), max(prods))

    def __truediv__(self, other: "Ival") -> "Ival":
        require(other.lo > ZERO or other.hi < ZERO, "interval division by zero")
        inv = Ival(ONE / other.hi, ONE / other.lo)
        return self * inv


def sqrt_int_ival(n: int, bits: int = 160) -> Ival:
    """Certified dyadic interval enclosing sqrt(n) for integer n >= 0."""
    require(n >= 0, "negative sqrt")
    scale = 1 << bits
    r = isqrt_floor(n * scale * scale)
    if r * r == n * scale * scale:
        return Ival(F(r, scale), F(r, scale))
    return Ival(F(r, scale), F(r + 1, scale))


class CIval:
    """Complex rectangular interval re + i * im."""

    __slots__ = ("re", "im")

    def __init__(self, re: Ival, im: Ival) -> None:
        self.re = re
        self.im = im

    def round_out(self, bits: int = 160) -> "CIval":
        return CIval(self.re.round_out(bits), self.im.round_out(bits))

    def __add__(self, o: "CIval") -> "CIval":
        return CIval(self.re + o.re, self.im + o.im)

    def __sub__(self, o: "CIval") -> "CIval":
        return CIval(self.re - o.re, self.im - o.im)

    def __mul__(self, o: "CIval") -> "CIval":
        return CIval(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def conj(self) -> "CIval":
        return CIval(self.re, -self.im)

    def abs_sq(self) -> Ival:
        def sq(iv: Ival) -> Ival:
            if iv.lo >= ZERO:
                return Ival(iv.lo * iv.lo, iv.hi * iv.hi)
            if iv.hi <= ZERO:
                return Ival(iv.hi * iv.hi, iv.lo * iv.lo)
            m = max(-iv.lo, iv.hi)
            return Ival(ZERO, m * m)
        return sq(self.re) + sq(self.im)


# ---------------------------------------------------------------------------
# 2. Minimal exact multivariate polynomial ring over Q (for PDE identities)
# ---------------------------------------------------------------------------

class Poly:
    """Sparse multivariate polynomial with exact Fraction coefficients."""

    __slots__ = ("terms",)

    def __init__(self, terms: dict[tuple[tuple[str, int], ...], Fraction] | None = None) -> None:
        d: dict[tuple[tuple[str, int], ...], Fraction] = {}
        if terms:
            for k, v in terms.items():
                if v != ZERO:
                    d[k] = v
        self.terms = d

    @staticmethod
    def const(c: Fraction | int) -> "Poly":
        fc = F(c)
        return Poly({(): fc}) if fc != ZERO else Poly()

    @staticmethod
    def var(name: str) -> "Poly":
        return Poly({((name, 1),): ONE})

    def is_zero(self) -> bool:
        return len(self.terms) == 0

    def __add__(self, other: "Poly | Fraction | int") -> "Poly":
        if not isinstance(other, Poly):
            other = Poly.const(other)
        d = dict(self.terms)
        for k, v in other.terms.items():
            nv = d.get(k, ZERO) + v
            if nv == ZERO:
                d.pop(k, None)
            else:
                d[k] = nv
        return Poly(d)

    def __radd__(self, other: "Fraction | int") -> "Poly":
        return self + other

    def __neg__(self) -> "Poly":
        return Poly({k: -v for k, v in self.terms.items()})

    def __sub__(self, other: "Poly | Fraction | int") -> "Poly":
        if not isinstance(other, Poly):
            other = Poly.const(other)
        return self + (-other)

    def __rsub__(self, other: "Fraction | int") -> "Poly":
        return Poly.const(other) - self

    def __mul__(self, other: "Poly | Fraction | int") -> "Poly":
        if not isinstance(other, Poly):
            fc = F(other)
            if fc == ZERO:
                return Poly()
            return Poly({k: v * fc for k, v in self.terms.items()})
        d: dict[tuple[tuple[str, int], ...], Fraction] = {}
        for k1, v1 in self.terms.items():
            for k2, v2 in other.terms.items():
                m: dict[str, int] = dict(k1)
                for var, exp in k2:
                    m[var] = m.get(var, 0) + exp
                key = tuple(sorted(m.items()))
                nv = d.get(key, ZERO) + v1 * v2
                if nv == ZERO:
                    d.pop(key, None)
                else:
                    d[key] = nv
        return Poly(d)

    def __rmul__(self, other: "Fraction | int") -> "Poly":
        return self * other

    def __pow__(self, n: int) -> "Poly":
        require(n >= 0, "negative polynomial power")
        out = Poly.const(1)
        for _ in range(n):
            out = out * self
        return out

    def derive(self, rules: dict[str, "Poly"]) -> "Poly":
        """Apply a derivation D defined on generators by rules (missing -> 0)."""
        out = Poly()
        for mon, coeff in self.terms.items():
            if not mon:
                continue
            for idx, (var, exp) in enumerate(mon):
                dv = rules.get(var)
                if dv is None or dv.is_zero():
                    continue
                rest = list(mon)
                if exp == 1:
                    rest.pop(idx)
                else:
                    rest[idx] = (var, exp - 1)
                out = out + Poly({tuple(rest): coeff * exp}) * dv
        return out


# ---------------------------------------------------------------------------
# 3. Check all explicit numerical constants in proof.md
# ---------------------------------------------------------------------------

def check_constants() -> tuple[Fraction, Fraction]:
    pi_lo, pi_hi = pi_bounds()
    e_lo, e_hi = e_bounds(12)
    require(pi_lo > F(314, 100) and pi_hi < F(315, 100), "pi enclosure")
    require(e_lo > F(271, 100) and e_hi < F(272, 100), "e enclosure")

    # Section 1.3: (1.14)
    sigma = F(1, 120)
    c_star = F(1, 10**7)
    eps_lam_max = 120 * c_star
    require(eps_lam_max == F(3, 250000), "(1.14) equality")

    # Lemma 2.1(1): 5/4 <= 4
    require(F(5, 4) <= F(4), "Lemma 2.1 L_inf bound")

    # Lemma 2.3: (2.8), (2.9), (2.10)
    require(e_lo > F(2), "e > 2 for (2/e)^(1/4) < 1")
    require(4 * pi_hi < F(16), "4*pi < 16 for pi^(1/4)*sqrt(2) < 2")
    require(8 < 9, "(2*sqrt(2))^2 < 3^2 for 1 + 2*sqrt(2) < 4")
    require((F(6) / e_lo) ** 3 < F(27) and 27 < 256, "z^(3/2) e^(-z^2/8) / 2 < 2")
    require(2 < 4, "sqrt(2) < 2 for 2 + sqrt(2) < 4")

    # (2.12): rho1 = 1, rho2 = 5/4
    require(ONE / (ONE - F(4, 5)) ** 2 == F(25), "(2.12) prefactor 25")

    # Section 3: Lemma 3.1
    eta = F(1, 12)
    require(F(1, 2) - eta / 4 == F(23, 48), "(3.5) lower")
    require(F(1, 2) + eta / 4 == F(25, 48), "(3.5) upper")
    require(2 * F(25, 48) == F(25, 24), "(3.5) 2Q norm")
    s2_hi = F(142, 100)
    require(s2_hi * s2_hi == F(20164, 10000) and s2_hi * s2_hi > F(2), "sqrt(2) < 142/100")
    require(12 > 9, "2*sqrt(3) > 3")
    q_coeff_hi = F(9, 8) * F(315, 100) * s2_hi
    require(q_coeff_hi == F(40257, 8000), "40257/8000")
    require(q_coeff_hi + F(1, 3) < F(6), "9/(8 c2) + 1/(2 sqrt(3)) < 6")
    require(eta * 6 == F(1, 2), "eta * 6 = 1/2")
    denom_c2 = 24 * 315 * 142
    require(denom_c2 == 1073520, "24*315*142")
    require(F(10000, denom_c2) > F(1, 110), "eta c2 / 2 > 1/110")
    require(F(1, 4) > F(1, 110), "1/4 > 1/110")
    require(F(1, 110) * F(48, 25) == F(24, 1375), "24/1375")
    require(F(24, 1375) > F(1, 60) and 2 * sigma == F(1, 60), "24/1375 > 2*sigma")
    require(24 * 60 == 1440 and 1440 > 1375, "1440 > 1375")

    # Section 4: Lemma 4.1
    require(pi_hi < F(5), "pi < 5")
    i_bound = F(2) / (ONE - 2 * sigma) + F(2)
    require(i_bound == F(238, 59) and i_bound < F(5), "238/59 < 5")
    require(ONE / sigma == F(120) and ONE / (2 * sigma) == F(60), "1/sigma = 120")
    require(F(9, 4) * F(3, 2) == F(27, 8), "27/8")
    require(27 * 27 * 2 == 1458 and 1458 < 1600 and 40 * 40 == 1600, "27 sqrt(2)/8 < 5")
    require(3 < (1 << 120), "3 < 2^120")
    require(9 * 2 == 18, "Region 2 constant 18")
    # Check (271/100)^5 = 1461660310351 / 10^10 > 144
    p271_5 = 271 ** 5
    require(p271_5 == 1461660310351 and F(p271_5, 10**10) > F(144), "(271/100)^5 > 144")
    require(F(216, 12) == F(18), "216/12 = 18")
    require(F(271, 100) ** 5 < e_lo ** 5, "e^5 > (271/100)^5")

    # Section 5: Proposition 5.1 bootstrap
    require(2 * F(314, 100) == F(628, 100) and F(628, 100) > F(25, 4), "2*pi > 25/4")
    require(F(25, 24) * F(4) / F(5, 2) == F(5, 3) and F(5, 3) < F(2), "25/(6 sqrt(2pi)) < 2")
    require(2 * 5 == 10 and 2 * 18 == 36, "C1=10, C2=36")
    require(2 * F(23, 48) == F(23, 24), "2*(23/48) = 23/24")
    require(F(23, 24) * 12 == F(23, 2) and F(23, 2) >= F(10), "23/2 >= 10")
    require(4 * F(1, 8) * 2592 == 36 * 36 and 2592 // 8 == 324 and 18 * 18 == 324, "Young 2592")
    require(F(25, 48) * 18 * 18 == F(675, 4) and F(675, 4) < F(200), "E_tilde(0) < A0^2/2")
    require(F(1, 2) * 20 * 20 == F(200), "A0^2/2 = 200")
    require(F(48, 23) < F(9, 4) and 48 * 4 == 192 and 23 * 9 == 207, "48/23 < 9/4")
    require(F(3, 2) * 20 == F(30), "30 K^sigma eps")
    c_t1 = 36 * F(27, 8) * 20
    c_t2 = 2592 * F(81, 16) * 400 * 5
    require(c_t1 == F(2430), "2430")
    require(c_t2 == F(26244000), "26244000")
    require(5 < 9, "sqrt(5) < 3")
    t1_hi = c_t1 * 3 * eps_lam_max
    t2_hi = (c_t2 / 120) * (eps_lam_max ** 2)
    require(t1_hi == F(2187, 25000) and t1_hi < F(1, 8), "bootstrap term 1 < 1/8")
    require(t2_hi == F(19683, 625000000) and t2_hi < F(1, 8), "bootstrap term 2 < 1/8")
    require(F(1, 2) + F(1, 8) + F(1, 8) == F(3, 4), "3/4 A0^2")
    require(8 * F(3, 4) == F(6) and 6 * 400 == 2400 and 6 < 9, "D bound 2400")
    c_r = 12 * 20 * (F(3, 2) + F(3))
    require(c_r == F(1080), "1080")
    r_loss_hi = c_r * 3 * eps_lam_max
    require(r_loss_hi == F(243, 6250) and r_loss_hi < F(1, 16), "radius loss < 1/16")
    require(F(3, 2) - F(1, 16) == F(23, 16) and F(23, 16) > F(5, 4), "23/16 > 5/4")

    # Section 5.2: Step 2 constants
    require(F(19, 16) - F(1, 16) == F(9, 8), "19/16 - 1/16 = 9/8")
    require(F(5, 4) - F(19, 16) == F(1, 16), "5/4 - 19/16 = 1/16")
    require(F(39, 32) - F(19, 16) == F(1, 32) and F(5, 4) - F(39, 32) == F(1, 32), "39/32 gaps")
    require(8 * 16 == 128 and 128 * 128 // 2 == 8192, "128 and 8192")
    require(8 * 32 == 256, "256")
    require(F(4) / F(5, 2) < F(2), "4/sqrt(2pi) < 2")
    require(8 * 8 == 64, "64 in R bound")
    require(F(9, 8) - F(1, 16) == F(17, 16) and F(17, 16) > ONE, "17/16")

    # Section 6.3: (1.8)-(1.11)
    require(25 * 30 == 750, "(1.8) 750")
    sum_j2 = ONE / (ONE - F(4, 5)) ** 2 + ONE / (ONE - F(4, 5))
    require(sum_j2 == F(30) and 30 * 30 == 900, "(1.9) 900")
    require(F(5) < 2 * pi_lo, "5 < 2*pi for (1.10) and (7.3)")
    require(25 * 4 == 100 and 25 * 5 == 125, "(6.2) 100, 125")
    require(2400 < 50 * 50 and 100 * 30 == 3000 and 125 * 50 == 6250, "B bound parts")
    require(3000 + 6250 <= 10000, "(1.11) B bound 10^4")
    require(2400 < 60 * 60 and 60 * (30 + 60) == 5400, "5400")
    nl_int_hi = 5400 * 3 * eps_lam_max
    require(nl_int_hi == F(243, 1250) and nl_int_hi < ONE, "243/1250 < 1")
    require(1 + 25 == 26, "26")
    require(ONE + 4 + F(1, 2) <= F(6) and 16 + 1 == 17, "6 and 17")
    require(6 * 750 == 4500 and 17 * 26 == 442 and 4500 + 442 <= 5000, "(1.11) B_tilde 5000")

    # Section 7: uniqueness constants
    require(2 * F(1, 4) == F(1, 2) and 2 * 4 == 8 and 2 * F(1, 4) * 4 == F(2), "beta(s') coeffs")

    print(f"PASS [constants]: 271^5 = {p271_5}, t1_hi = {t1_hi}, t2_hi = {t2_hi}, r_loss_hi = {r_loss_hi}, nl_int_hi = {nl_int_hi}")
    return (pi_lo, pi_hi)


# ---------------------------------------------------------------------------
# 4. Exact symbolic PDE & algebraic identities over Q
# ---------------------------------------------------------------------------

def check_pde_identities() -> None:
    V = Poly.var

    # 4a. (d_y + b) E_f = E_g with s_inv = 1/(1+t), b = y * s_inv / 2.
    # Generators represent independent jet variables of f, v, phi at a point (t, x, y).
    y, invT, kap = V("y"), V("invT"), V("kap")
    f, ft, fx, fy = V("f"), V("ft"), V("fx"), V("fy")
    fty, fxy, fyy, fyyy = V("fty"), V("fxy"), V("fyy"), V("fyyy")
    v = V("v")
    phi, phiy = V("phi"), V("phiy")
    b = F(1, 2) * y * invT
    phiyy = -b * phiy  # exact relation d_y^2 phi + b d_y phi = 0

    dy_rules = {
        "y": Poly.const(1),
        "f": fy, "ft": fty, "fx": fxy, "fy": fyy, "fyy": fyyy,
        "v": -fx,  # d_x f + d_y v = 0
        "phi": phiy, "phiy": phiyy,
    }
    dt_rules = {
        "invT": -(invT ** 2),
        "f": ft, "fy": fty,
    }
    dx_rules = {
        "f": fx, "fy": fxy,
    }

    g = fy + b * f
    gt = g.derive(dt_rules)
    gx = g.derive(dx_rules)
    gy = g.derive(dy_rules)
    gyy = gy.derive(dy_rules)

    Ef = ft - fyy + (kap * phi + f) * fx + v * (kap * phiy + fy)
    Eg = gt - gyy + (kap * phi + f) * gx + v * gy + invT * g - F(1, 2) * invT * v * f
    diff_eg = Ef.derive(dy_rules) + b * Ef - Eg
    require(diff_eg.is_zero(), "(d_y + b) E_f == E_g")

    # 4b. Similarity transform: g = q^3 E h, where q = e^{-s/2} = (1+t)^{-1/2},
    # E = e^{-z^2/8}, z = y * q. Check e^{5s/2} e^{z^2/8} E_g == E_h.
    q, z, E = V("q"), V("z"), V("E")
    h, hs, hx, hz, hzz = V("h"), V("hs"), V("hx"), V("hz"), V("hzz")
    U, Vv, Phi = V("U"), V("Vv"), V("Phi")
    # d_t(q) = -q^3/2, d_t(z) = -z q^2 / 2, d_t(E) = (z^2/8) q^2 E
    # d_y(z) = q, d_y(E) = -(z/4) q E
    dt_sim = {
        "q": -F(1, 2) * (q ** 3),
        "z": -F(1, 2) * z * (q ** 2),
        "E": F(1, 8) * (z ** 2) * (q ** 2) * E,
        "h": (q ** 2) * (hs - F(1, 2) * z * hz),
    }
    dy_sim = {
        "z": q,
        "E": -F(1, 4) * z * q * E,
        "h": q * hz,
        "hz": q * hzz,
    }
    dx_sim = {"h": hx}
    g_s = (q ** 3) * E * h
    f_s = (q ** 2) * U
    v_s = q * Vv
    Eg_s = (
        g_s.derive(dt_sim)
        - g_s.derive(dy_sim).derive(dy_sim)
        + (kap * Phi + f_s) * g_s.derive(dx_sim)
        + v_s * g_s.derive(dy_sim)
        + (q ** 2) * g_s
        - F(1, 2) * (q ** 2) * v_s * f_s
    )
    # Note q^5 * E * (kappa e^s Phi h_x) = q^3 * E * kappa Phi h_x,
    # and q^5 * E * (-1/2 V e^{z^2/8} U) = -1/2 q^5 V U.
    Hh = -hzz + (F(1, 16) * (z ** 2) - F(1, 4)) * h
    Eh_scaled = (
        (q ** 5) * E * (hs + Hh + U * hx + Vv * (hz - F(1, 4) * z * h))
        + (q ** 3) * E * kap * Phi * hx
        - F(1, 2) * (q ** 5) * Vv * U
    )
    require((Eg_s - Eh_scaled).is_zero(), "similarity transform E_g -> E_h")

    # 4c. Recovery identity in Section 6.2: (d_z + z/2) R == e^{-z^2/8} E_h
    Us, Usz, Ux, Uxz, Uz, Uzz, Uzzz = (
        V("Us"), V("Usz"), V("Ux"), V("Uxz"), V("Uz"), V("Uzz"), V("Uzzz")
    )
    Phip, es = V("Phip"), V("es")
    dz_rec = {
        "z": Poly.const(1),
        "U": Uz, "Uz": Uzz, "Uzz": Uzzz,
        "Us": Usz, "Ux": Uxz,
        "Vv": -Ux,
        "Phi": Phip, "Phip": -F(1, 2) * z * Phip,
    }
    G = Uz + F(1, 2) * z * U
    Gs = Usz + F(1, 2) * z * Us
    Gx = Uxz + F(1, 2) * z * Ux
    Gz = G.derive(dz_rec)
    Gzz = Gz.derive(dz_rec)
    R = Us - U - F(1, 2) * z * Uz - Uzz + (kap * es * Phi + U) * Ux + Vv * (kap * es * Phip + Uz)
    lhs_rec = R.derive(dz_rec) + F(1, 2) * z * R
    rhs_rec = Gs - Gzz - F(1, 2) * z * Gz - F(1, 2) * G + (kap * es * Phi + U) * Gx + Vv * (Gz - F(1, 2) * U)
    require((lhs_rec - rhs_rec).is_zero(), "(d_z + z/2) R identity")

    # Check (-d_z^2 - z/2 d_z - 1/2)(E h) == E H h
    dz_E = {"z": Poly.const(1), "E": -F(1, 4) * z * E, "h": hz, "hz": hzz}
    Gh = E * h
    lin_Gh = -Gh.derive(dz_E).derive(dz_E) - F(1, 2) * z * Gh.derive(dz_E) - F(1, 2) * Gh
    require((lin_Gh - E * Hh).is_zero(), "(-d_z^2 - z/2 d_z - 1/2)(e^{-z^2/8} h) == e^{-z^2/8} H h")

    # 4d. Weak-formulation identity for a_alpha (Section 7) and (6.4)
    al = V("al")
    p, ps, pz = V("p"), V("ps"), V("pz")
    # Using e^{-al z^2/4} * e^{+al z^2/4} = 1 after differentiating:
    # d_t psi = e^{al z^2/4} (ps + p - z/2 pz - al z^2/4 p)
    # d_y g = q^4 e^{-al z^2/4} (hz - al z/2 h), d_y psi = q^{-1} e^{al z^2/4} (pz + al z/2 p)
    # Also verify d_t psi via E_p = e^{al z^2/4} and q_inv = e^{s/2} (q * q_inv = 1):
    Ep, Em = V("Ep"), V("Em")
    # (-g d_t psi + g_y psi_y + g psi / <t>) * dy dt:
    dt_psi_coeff = ps + p - F(1, 2) * z * pz - F(1, 4) * al * (z ** 2) * p
    weak_lhs = (
        -h * dt_psi_coeff
        + (hz - F(1, 2) * al * z * h) * (pz + F(1, 2) * al * z * p)
        + h * p
    )
    weak_rhs = -h * ps + (hz + F(1, 2) * (1 - al) * z * h) * (pz + F(1, 2) * al * z * p)
    require((weak_lhs - weak_rhs).is_zero(), "a_alpha factorization")
    # Check (6.4) polynomial identity (with int z Re(pbar pz) = -1/2 ||p||^2):
    # ||(d_z - al z/2) p||^2 = ||pz||^2 + al^2/4 ||zp||^2 + al/2 ||p||^2
    np2, npz2, nzp2 = V("np2"), V("npz2"), V("nzp2")
    re_a = npz2 + F(1, 4) * al * (1 - al) * nzp2 - F(1, 4) * np2
    dm_sq = npz2 + F(1, 4) * (al ** 2) * nzp2 + F(1, 2) * al * np2
    rhs_64 = dm_sq + F(1, 4) * al * (1 - 2 * al) * nzp2 - F(1, 4) * (1 + 2 * al) * np2
    require((re_a - rhs_64).is_zero(), "(6.4) identity")
    # Check beta = (1 - 2 al)/8 in Section 6.3
    beta = F(1, 8) * (1 - 2 * al)
    require((F(1, 4) + 2 * beta - F(1, 2) * (1 - al)).is_zero(), "A(e^{beta z^2} w)")
    require((F(1, 4) - 2 * beta - F(1, 2) * al).is_zero(), "A(e^{-beta z^2} w)")
    # Check d_z (e^{al z^2/4}) and d_t (e^s e^{al z^2/4} p) directly
    ds_op = {"es": es, "p": ps}
    dz_op = {"z": Poly.const(1), "Ep": F(1, 2) * al * z * Ep, "Em": -F(1, 2) * al * z * Em, "p": pz, "h": hz}
    psi_expr = es * Ep * p
    dt_psi_check = psi_expr.derive(ds_op) - F(1, 2) * z * psi_expr.derive(dz_op)
    require((dt_psi_check - es * Ep * dt_psi_coeff).is_zero(), "d_t psi formula")
    require(((Em * h).derive(dz_op) - Em * (hz - F(1, 2) * al * z * h)).is_zero(), "d_y g formula")
    # Check divergence-form term in Section 7:
    # ((d_x f) g psi - v g d_y psi) * dy dt with f = q^2 U, v = -q Wx,
    # g = q^3 Em h, psi = q^{-2} Ep p, dy dt = q^{-3} dz ds (so q powers cancel):
    # (q^2 * q^3 * q^{-2} * q^{-3} = 1, and q * q^3 * q^{-1} * q^{-3} = 1).
    Wx = V("Wx")
    dy_psi_coeff = pz + F(1, 2) * al * z * p
    require(((Ep * p).derive(dz_op) - Ep * dy_psi_coeff).is_zero(), "d_y psi formula")
    div_lhs = Ux * h * p - (-Wx) * h * dy_psi_coeff
    div_rhs = Ux * h * p + Wx * h * (pz + F(1, 2) * al * z * p)
    require((div_lhs - div_rhs).is_zero(), "Section 7 divergence-form identity")
    # Check (d_z - al z/2)(e^{-beta z^2} h) = e^{-beta z^2} (d_z - z/4) h
    require((-2 * beta - F(1, 2) * al - (-F(1, 4))).is_zero(), "h_alpha derivative identity")

    # 4e. A(d_z - z/4) a - a/2 == -H a - a, and d_z^2 F, d_z^3 F
    dz_h = {"z": Poly.const(1), "h": hz, "hz": hzz}
    dm_h = h.derive(dz_h) - F(1, 4) * z * h
    A_dm_h = dm_h.derive(dz_h) + F(1, 4) * z * dm_h
    require((A_dm_h - F(1, 2) * h - (-Hh - h)).is_zero(), "A q == -H a - a")

    d2F = Gz - F(1, 2) * z * G + (F(1, 4) * (z ** 2) - F(1, 2)) * U
    d3F = Gzz - F(1, 2) * z * Gz + (F(1, 4) * (z ** 2) - 1) * G + (F(3, 4) * z - F(1, 8) * (z ** 3)) * U
    require((Uzz - d2F).is_zero(), "d_z^2 F formula")
    require((Uzzz - d3F).is_zero(), "d_z^3 F formula")

    # 4f. Scalar polynomial identities
    u, mu, t, yb, d = V("u"), V("mu"), V("t"), V("yb"), V("d")
    require(((1 + u) ** 3 - 4 * (u ** 2) - (u * (u - F(1, 2)) ** 2 + F(11, 4) * u + 1)).is_zero(),
            "(1+u)^3 - 4 u^2 SOS")
    require((mu * (1 - mu ** 2) - mu * (1 + mu ** 2) - (-2 * (mu ** 3))).is_zero(),
            "-2 mu^3 identity")
    require(((1 + t) * (t * (yb ** 2) + d ** 2) - t * (yb + d) ** 2 - (t * yb - d) ** 2).is_zero(),
            "Gaussian heat-kernel identity")
    # d/dr [(1+r)^3 e^{-r/2}] = 1/2 (1+r)^2 (5 - r) e^{-r/2}
    r = V("r")
    require((3 * (1 + r) ** 2 - F(1, 2) * (1 + r) ** 3 - F(1, 2) * (1 + r) ** 2 * (5 - r)).is_zero(),
            "Lemma 4.1(4) derivative")

    # 4g. Exact Hermitian-form identity in Lemma 3.1 (real/imag parts)
    pr, pi_, q2r, q2i = V("pr"), V("pi"), V("q2r"), V("q2i")
    qcr, qci, qpr, qpi = V("qcr"), V("qci"), V("qpr"), V("qpi")
    pbar, c2 = V("pbar"), V("c2")
    # w0 = -i mu pbar p - i mu qc
    w0r = mu * pbar * pi_ + mu * qci
    w0i = -mu * pbar * pr - mu * qcr
    # w2 = -q2 - i mu c2 p - i mu pbar q2 - i mu qp
    w2r = -q2r + mu * c2 * pi_ + mu * pbar * q2i + mu * qpi
    w2i = -q2i - mu * c2 * pr - mu * pbar * q2r - mu * qpr
    # S v = (-i q2) psi0 + (i p) psi2
    sv0r, sv0i = q2i, -q2r
    sv2r, sv2i = -pi_, pr
    # <S v, v> = 2 Im(conj(p) q2)
    sv_v_re = sv0r * pr + sv0i * pi_ + sv2r * q2r + sv2i * q2i
    sv_v_im = sv0i * pr - sv0r * pi_ + sv2i * q2r - sv2r * q2i
    im_pb_q2 = pr * q2i - pi_ * q2r
    require((sv_v_re - 2 * im_pb_q2).is_zero() and sv_v_im.is_zero(), "<S v, v> == 2 Im(pbar q2)")
    # Re <w_lin, S v>
    re_w_sv = w0r * sv0r + w0i * sv0i + w2r * sv2r + w2i * sv2i
    expected_im = (
        -mu * c2 * (pr ** 2 + pi_ ** 2)
        - im_pb_q2
        + mu * (qcr * q2r + qci * q2i)
        - mu * (pr * qpr + pi_ * qpi)
    )
    require((re_w_sv - expected_im).is_zero(), "Re <w_lin, S v> identity")

    # 4h. Remark 1.4(1): <B(psi0, psi0), psi0> = -3 pi^{-3/4}
    # int_0^inf z e^{-a z^2} dz = 1/(2a):
    # U(psi0) = c0 z e^{-z^2/4}, W(psi0) = 2 c0 (1 - e^{-z^2/4}),
    # (d_z - z/4) psi0 - 1/2 e^{z^2/8} U(psi0) = (-z/2 - z/2) c0 e^{-z^2/8} = -c0 z e^{-z^2/8}.
    # <B(psi0, psi0), psi0> / c0^3 = -int z e^{-z^2/2} - 2 int z e^{-z^2/4} + 2 int z e^{-z^2/2}
    burgers = -F(1, 1) - 2 * F(2, 1) + 2 * F(1, 1)
    require(burgers == F(-3), "kappa=0 Burgers coeff -3")

    print("PASS [pde_identities]: all 23 exact algebraic/differential identities hold over Q")


# ---------------------------------------------------------------------------
# 5. Exact Hermite polynomials and exact <Phi psi_{2m}, psi_{2n}> integrals
# ---------------------------------------------------------------------------

def upoly_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    out = [ZERO] * n
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] += v
    while len(out) > 1 and out[-1] == ZERO:
        out.pop()
    return out


def upoly_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    out = [ZERO] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        for j, vb in enumerate(b):
            out[i + j] += va * vb
    while len(out) > 1 and out[-1] == ZERO:
        out.pop()
    return out


def upoly_deriv(a: list[Fraction]) -> list[Fraction]:
    if len(a) <= 1:
        return [ZERO]
    return [a[i] * i for i in range(1, len(a))]


def gauss_moment(k: int) -> Fraction:
    """Exact int_R w^k e^{-w^2/2} dw / sqrt(2 pi)."""
    if k % 2 == 1:
        return ZERO
    out = 1
    for i in range(1, k, 2):
        out *= i
    return F(out)


def check_hermite_and_phi(max_m: int, pi_lo: Fraction, pi_hi: Fraction) -> list[list[tuple[Fraction, Fraction]]]:
    """Build He_0..He_{4*max_m}, verify identities, and return exact (a, b) such that

    int_0^inf Phi(z) He_{2m}(z/sqrt(2)) He_{2n}(z/sqrt(2)) e^{-z^2/4} dz / sqrt(pi) = a + b / pi.
    """
    deg = 4 * max_m
    he: list[list[Fraction]] = [[ONE]]
    for j in range(1, deg + 1):
        prev = he[j - 1]
        w_prev = [ZERO] + prev
        neg_d = [-c for c in upoly_deriv(prev)]
        he.append(upoly_add(w_prev, neg_d))

    # Verify He_j' = j He_{j-1}, ODE, parity, and orthogonality up to 2*max_m
    for j in range(2 * max_m + 1):
        for idx, c in enumerate(he[j]):
            if idx % 2 != j % 2:
                require(c == ZERO, f"He_{j} parity")
        if j >= 1:
            dj = upoly_deriv(he[j])
            exp_dj = [c * j for c in he[j - 1]]
            require(upoly_add(dj, [-c for c in exp_dj]) == [ZERO], f"He_{j}' = j He_{j-1}")
            ddj = upoly_deriv(dj)
            ode = upoly_add(upoly_add(ddj, [ZERO] + [-c for c in dj]), [c * j for c in he[j]])
            require(ode == [ZERO], f"He_{j} ODE")
        for ell in range(j, 2 * max_m + 1):
            prod = upoly_mul(he[j], he[ell])
            val = sum((c * gauss_moment(k) for k, c in enumerate(prod)), ZERO)
            exp = F(fact(j)) if j == ell else ZERO
            require(val == exp, f"He orthogonality ({j}, {ell})")

    # Exact integral I_{2k} = int_0^inf Phi(z) He_{2k}(z/sqrt(2)) e^{-z^2/4} dz / sqrt(pi):
    # For k = 0: 1/2.
    # For k >= 1: He_{2k}(w) e^{-w^2/2} = -d/dw (He_{2k-1}(w) e^{-w^2/2}), He_{2k-1}(0) = 0,
    # z = sqrt(2) w, d/dw Phi(sqrt(2) w) = sqrt(2/pi) e^{-w^2/2}, so
    # I_{2k} = (2/pi) int_0^inf He_{2k-1}(w) e^{-w^2} dw,
    # and int_0^inf w^{2r+1} e^{-w^2} dw = r! / 2.
    i_even_b: list[Fraction] = [ZERO]  # coefficient of 1/pi for k >= 0
    for k in range(1, 2 * max_m + 1):
        poly = he[2 * k - 1]
        require(poly[0] == ZERO, "He_{2k-1}(0) == 0")
        s = ZERO
        for idx, c in enumerate(poly):
            if c != ZERO:
                require(idx % 2 == 1, "odd degree")
                r = (idx - 1) // 2
                s += c * F(fact(r), 2)
        i_even_b.append(2 * s)

    # Check (3.1), (3.2), (3.3)
    phi_bar = F(1, 2)  # int_0^1 u du
    chi_sq = F(1, 3) - F(1, 2) + F(1, 4)  # int_0^1 (u - 1/2)^2 du
    require(phi_bar == F(1, 2) and chi_sq == F(1, 12), "(3.1)-(3.2)")
    require(i_even_b[1] == ONE, "I_2 = 1/pi so c_2 = 1/(pi sqrt(2))")

    # Expand He_{2m} * He_{2n} in {He_{2k}} by exact Gaussian inner products
    mat: list[list[tuple[Fraction, Fraction]]] = []
    for m in range(max_m + 1):
        row: list[tuple[Fraction, Fraction]] = []
        for n in range(max_m + 1):
            prod = upoly_mul(he[2 * m], he[2 * n])
            a_coeff = ZERO
            b_coeff = ZERO
            for k in range(m + n + 1):
                pk = upoly_mul(prod, he[2 * k])
                ck = sum((c * gauss_moment(idx) for idx, c in enumerate(pk)), ZERO) / fact(2 * k)
                if k == 0:
                    a_coeff += ck * F(1, 2)
                else:
                    b_coeff += ck * i_even_b[k]
            row.append((a_coeff, b_coeff))
        mat.append(row)

    # Bessel check: sum_{n=1}^{max_m} |<Phi psi_0, psi_{2n}>|^2 < ||chi||^2 = 1/12
    bessel_num = sum((mat[0][n][1] ** 2 / fact(2 * n) for n in range(1, max_m + 1)), ZERO)
    require(bessel_num / (pi_lo * pi_lo) < F(1, 12), "Bessel inequality for chi")
    require(bessel_num / (pi_hi * pi_hi) > F(1, 20), "chi partial sum sanity")
    print(f"PASS [hermite_phi]: M<={max_m} exact; I_2 = 1/pi; sum_{{n=1}}^{max_m} |<chi,psi_{{2n}}>|^2 * pi^2 = {bessel_num}")
    return mat


# ---------------------------------------------------------------------------
# 6. Certified interval LDL* check of the Galerkin matrix M_diss(mu)
# ---------------------------------------------------------------------------

def build_m_diss(
    m_sub: int,
    mu: Fraction,
    eta: Fraction,
    sigma: Fraction,
    phi_raw: list[list[tuple[Fraction, Fraction]]],
    pi_iv: Ival,
    bits: int = 160,
) -> list[list[CIval]]:
    """Construct M_diss = Q L + L* Q - Qdot - 2 sigma mu^2/(1+mu^2) Q - (1/4) H."""
    dim = m_sub + 1
    z_iv = Ival.exact(ZERO)
    zc = CIval(z_iv, z_iv)
    inv_pi = (Ival.exact(ONE) / pi_iv).round_out(bits)
    norms = [sqrt_int_ival(fact(2 * n), bits) for n in range(dim)]

    phi_m = [[z_iv] * dim for _ in range(dim)]
    for i in range(dim):
        for j in range(dim):
            a, b = phi_raw[i][j]
            val = (Ival.exact(a) + Ival.exact(b) * inv_pi) / (norms[i] * norms[j])
            phi_m[i][j] = val.round_out(bits)

    # L = H + i mu Phi
    mu_iv = Ival.exact(mu)
    L = [[zc] * dim for _ in range(dim)]
    for i in range(dim):
        for j in range(dim):
            re = Ival.exact(F(i)) if i == j else z_iv
            im = (mu_iv * phi_m[i][j]).round_out(bits)
            L[i][j] = CIval(re, im)

    # Q and Qdot
    denom = ONE + mu * mu
    q_off = (eta / 2) * (mu / denom)
    qd_off = (eta / 2) * (mu * (ONE - mu * mu) / (denom * denom))
    Q = [[zc] * dim for _ in range(dim)]
    Qd = [[zc] * dim for _ in range(dim)]
    for i in range(dim):
        Q[i][i] = CIval(Ival.exact(F(1, 2)), z_iv)
    Q[0][1] = CIval(z_iv, Ival.exact(-q_off))
    Q[1][0] = CIval(z_iv, Ival.exact(q_off))
    Qd[0][1] = CIval(z_iv, Ival.exact(-qd_off))
    Qd[1][0] = CIval(z_iv, Ival.exact(qd_off))

    # Note: in Q L + L* Q, the (1/2) I * (i mu Phi) + (-i mu Phi) * (1/2) I cancels
    # identically! Compute (Q - I/2) L + L* (Q - I/2) + H to avoid catastrophic
    # interval wrapping at huge |mu| (since Q - I/2 = O(1/|mu|)).
    # Also mu * q_off = (eta/2) * mu^2 / (1 + mu^2) is O(1).
    dQ_L = [[zc] * dim for _ in range(dim)]
    for j in range(dim):
        # row 0: Q[0][1] * L[1][j]
        dQ_L[0][j] = (Q[0][1] * L[1][j]).round_out(bits)
        # row 1: Q[1][0] * L[0][j]
        dQ_L[1][j] = (Q[1][0] * L[0][j]).round_out(bits)

    damp = Ival.exact(2 * sigma * (mu * mu) / denom)
    out = [[zc] * dim for _ in range(dim)]
    for i in range(dim):
        for j in range(dim):
            entry = dQ_L[i][j] + dQ_L[j][i].conj() - Qd[i][j]
            entry = entry - CIval(damp * Q[i][j].re, damp * Q[i][j].im)
            if i == j:
                entry = entry + CIval(Ival.exact(F(3 * i, 4)), z_iv)
            out[i][j] = entry.round_out(bits)
    return out


def hermitian_ldl_pivots(mat: list[list[CIval]], bits: int = 160) -> list[Ival]:
    """Certified interval LDL* factorization for a Hermitian matrix."""
    n = len(mat)
    A = [[mat[i][j] for j in range(n)] for i in range(n)]
    pivots: list[Ival] = []
    for k in range(n):
        d = A[k][k].re.round_out(bits)
        require(A[k][k].im.lo <= ZERO and A[k][k].im.hi >= ZERO, "diagonal not real")
        pivots.append(d)
        if d.lo <= ZERO:
            return pivots
        for i in range(k + 1, n):
            lik = CIval(A[i][k].re / d, A[i][k].im / d).round_out(bits)
            A[i][i] = CIval((A[i][i].re - lik.abs_sq() * d).round_out(bits), Ival.exact(ZERO))
            for j in range(k + 1, i):
                A[i][j] = (A[i][j] - lik * A[j][k].conj()).round_out(bits)
    return pivots


def check_galerkin_ldl(
    phi_raw: list[list[tuple[Fraction, Fraction]]],
    pi_lo: Fraction,
    pi_hi: Fraction,
) -> None:
    bits = 180
    pi_iv = Ival(pi_lo, pi_hi).round_out(bits)
    eta = F(1, 12)
    sigma = F(1, 120)
    pos_mus = [
        F(1, 10**6), F(1, 10**4), F(1, 100), F(1, 10), F(1, 2),
        F(1), F(3, 2), F(2), F(5), F(10), F(100), F(10**4), F(10**6),
    ]
    mus = [-m for m in reversed(pos_mus)] + pos_mus

    count = 0
    for m_sub in (1, 2, 4, 6):
        # At mu = 0, M_diss = diag(0, 3/4, 6/4, ..., 3*m_sub/4)
        m0 = build_m_diss(m_sub, ZERO, eta, sigma, phi_raw, pi_iv, bits)
        for i in range(m_sub + 1):
            for j in range(m_sub + 1):
                exp_re = F(3 * i, 4) if i == j else ZERO
                require(m0[i][j].re.lo == exp_re and m0[i][j].re.hi == exp_re, "M_diss(0) re")
                require(m0[i][j].im.lo == ZERO and m0[i][j].im.hi == ZERO, "M_diss(0) im")
        for mu in mus:
            md = build_m_diss(m_sub, mu, eta, sigma, phi_raw, pi_iv, bits)
            piv = hermitian_ldl_pivots(md, bits)
            require(len(piv) == m_sub + 1 and all(d.lo > ZERO for d in piv),
                    f"M_diss not certified PD at M={m_sub}, mu={mu}")
            count += 1

    # Negative consistency checks (must have strictly negative (0,0) entry):
    # 1. Wrong sign of eta (-1/12) at mu = 1
    md_bad_eta = build_m_diss(2, ONE, -eta, sigma, phi_raw, pi_iv, bits)
    require(md_bad_eta[0][0].re.hi < ZERO, "negative check: eta = -1/12 should violate PD")
    # 2. Too-large sigma (1/20) for fixed eta = 1/12 at mu = 1
    md_bad_sig = build_m_diss(2, ONE, eta, F(1, 20), phi_raw, pi_iv, bits)
    require(md_bad_sig[0][0].re.hi < ZERO, "negative check: sigma = 1/20 should violate PD")

    print(f"PASS [galerkin_ldl]: {count} (M, mu) pairs certified strictly PD, plus 4 mu=0 PSD checks")
    print("PASS [negative_checks]: eta=-1/12 and sigma=1/20 both certified non-PSD (rejected as expected)")


def main() -> int:
    pi_lo, pi_hi = check_constants()
    check_pde_identities()
    phi_raw = check_hermite_and_phi(6, pi_lo, pi_hi)
    check_galerkin_ldl(phi_raw, pi_lo, pi_hi)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
