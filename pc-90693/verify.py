#!/usr/bin/env python3
"""Exact-arithmetic verification script for PC-90693 (3D Ising block P3).

Uses only the Python 3 standard library (fractions.Fraction, itertools).
Contains no floating-point literals, no float() calls, and no assert statements;
every check calls require() and raises RuntimeError on failure, so it behaves
identically under python3 -I, -O, and -OO.

What this script certifies:
  1. Rigorous rational enclosures for pi, e, e^2, e^3, e^8, cosh(1), cosh(3),
     ln(2), ln(4), and 2^{-1/8} via alternating/Taylor series with explicit
     remainder bounds.
  2. All algebraic and combinatorial identities used in the proof:
     - l_1-ball cardinality on Z^3 (n = 1..8) and a sample-triple check of the
       discrete Leibniz rule (proved directly in Proposition 4.3);
     - exact tent-function and C^1-cutoff bounds (Section 4);
     - Huang's 16-variable F_2^2 sign algebra (all 256 x 16 = 4096 entries),
       bijection, conditional uniformity (both a = b and a != b), Walsh
       orthogonality, four-insertion coefficients (-1/4 and +1/4), and exact
       four-colour counts (L, R_pi, T) on K_4 and two asymmetric multigraphs
       including the exact factor 1/4 (Section 5);
     - exact finite-graph random-current identities (two-visit with squared
       loss, bond-derivative of G and J including repeated labels, repeated-
       label cancellation, single-jump erasure mean and second-moment bound,
       and two-site four-current inequality) on a 4-vertex 5-edge graph with
       distinct exact rational e^{K_e} weights (zero finite-difference error);
     - exact finite-graph Ursell monotonicity (k = 1, 2, 3) and the double-spin
       (s, t) expansion weights at x = 0;
     - exact polynomial/rational-function identities for W_0, W_4, W_6, their
       s = tanh(x) power-series coefficients and termwise domination
       W_4 >= (1/5) W_0 and W_6 >= (8/175) W_0, the antiderivatives G_0, G_4,
       G_6 (with K_0(d, 0) = 2 G_0(d) and F_j(pi - d) = G_j(d) for j = 4, 6),
       the z = tan(d) positivity derivatives, and the deficit
       normalizations (Section 8);
     - exact finite-lattice 1-spin, 2-spin, and 2x2x2 cube checks of A >= 4,
       plus an exact 1D infrared-bound normalization check at J = 1 showing
       that 1/(2 beta) fails while 1/beta holds.
  3. Every single numerical inequality in the explicit constant chain from
     beta_c in (1/6, 1/2) through C_SS, C_P, C_lin, D, L_0, M, eta_0, L, zeta,
     eta, t, K_t, E_10, Omega_*, kappa, sigma, xi_*, eta_Q, delta_*, r_0,
     eps_0, eps', c_1, c_D4, kappa_R, c_box, and the final separation constant
     eps_* = 10^{-300000000} (using exact (Fraction, int) base-10
     scientific notation m * 10^e, with zero rounding and no huge-integer
     allocation).
  4. Failing negative controls confirming that require() and exact Sci
     comparisons reject violated inequalities.

Note: this script verifies the finite-graph, symbolic, and numerical-constant
steps; it does not replace reading the analytic/probabilistic proof in proof.md.
"""

from __future__ import annotations

from fractions import Fraction
import itertools

CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    """Mandatory check unaffected by -O / -OO."""
    global CHECK_COUNT
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")
    CHECK_COUNT += 1


# ---------------------------------------------------------------------------
# Exact base-10 scientific notation: value = m * 10^e, m: Fraction > 0, e: int
# ---------------------------------------------------------------------------

class Sci:
    """Exact positive rational number m * 10^e supporting huge exponents."""

    __slots__ = ("m", "e")

    def __init__(self, m: Fraction | int, e: int = 0) -> None:
        mf = m if isinstance(m, Fraction) else Fraction(m)
        if mf <= 0:
            raise ValueError("Sci requires strictly positive mantissa")
        self.m = mf
        self.e = int(e)

    def __mul__(self, other: Sci | Fraction | int) -> Sci:
        if isinstance(other, Sci):
            return Sci(self.m * other.m, self.e + other.e)
        return Sci(self.m * Fraction(other), self.e)

    def __rmul__(self, other: Fraction | int) -> Sci:
        return self.__mul__(other)

    def __truediv__(self, other: Sci | Fraction | int) -> Sci:
        if isinstance(other, Sci):
            return Sci(self.m / other.m, self.e - other.e)
        return Sci(self.m / Fraction(other), self.e)

    def __pow__(self, k: int) -> Sci:
        if not isinstance(k, int):
            raise TypeError("Sci exponent must be int")
        if k >= 0:
            return Sci(self.m ** k, self.e * k)
        return Sci(Fraction(1, 1) / (self.m ** (-k)), self.e * k)

    @staticmethod
    def _floor_log10_pos_int(n: int) -> int:
        # Exact floor(log10(n)) for n >= 1 via decimal string length.
        return len(str(n)) - 1

    def _cmp(self, other: Sci) -> int:
        # Compare self.m * 10^self.e vs other.m * 10^other.e strictly exactly.
        # Equivalent to comparing A * 10^d vs B where A, B > 0 are ints.
        a = self.m.numerator * other.m.denominator
        b = other.m.numerator * self.m.denominator
        d = self.e - other.e
        la = self._floor_log10_pos_int(a)
        lb = self._floor_log10_pos_int(b)
        # 10^(la + d) <= a * 10^d < 10^(la + d + 1)
        # 10^lb <= b < 10^(lb + 1)
        if la + d > lb:
            return 1
        if la + d + 1 <= lb:
            return -1
        # Now la + d == lb, so |d| = |lb - la| is at most the digit length of a, b.
        if d >= 0:
            lhs, rhs = a * (10 ** d), b
        else:
            lhs, rhs = a, b * (10 ** (-d))
        if lhs < rhs:
            return -1
        if lhs > rhs:
            return 1
        return 0

    def __lt__(self, other: Sci) -> bool:
        return self._cmp(other) < 0

    def __le__(self, other: Sci) -> bool:
        return self._cmp(other) <= 0

    def __gt__(self, other: Sci) -> bool:
        return self._cmp(other) > 0

    def __ge__(self, other: Sci) -> bool:
        return self._cmp(other) >= 0

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Sci):
            return NotImplemented
        return self._cmp(other) == 0

    def __repr__(self) -> str:
        return f"Sci({self.m}, {self.e})"


def sci_add_upper(terms: list[Sci], target: Sci) -> bool:
    """Exact check that sum(terms) <= target using exact rational scaling."""
    # Accumulate an exact Fraction upper bound on sum(term_i / target),
    # bounding each term <= target * 10^{-60} by 10^{-60} to avoid huge powers.
    acc = Fraction(0)
    tiny = Sci(target.m, target.e - 60)
    for tm in terms:
        if tm > target:
            return False
        if tm <= tiny:
            acc += Fraction(1, 10 ** 60)
        else:
            # Here 10^{-60} < tm / target <= 1, so exact ratio is tiny-exponent.
            ratio_m = tm.m / target.m
            de = tm.e - target.e
            if de >= 0:
                acc += ratio_m * (10 ** de)
            else:
                acc += ratio_m / (10 ** (-de))
    return acc <= 1


def pow2_bounds_sci(k: int) -> tuple[Sci, Sci]:
    """Exact (lo, hi) Sci bounds on 2^k for any integer k >= 0.

    Uses the exact integer inequalities 2^100 > 10^30 and 2^93 < 10^28
    (verified directly in verify_constants_and_transcendentals):
      2^k = (2^100)^q1 * 2^r1 >= 10^{30 q1} * 2^r1,
      2^k = (2^93)^q2 * 2^r2 <= 10^{28 q2} * 2^r2.
    """
    if k < 0:
        raise ValueError("k must be >= 0")
    q1, r1 = divmod(k, 100)
    q2, r2 = divmod(k, 93)
    return Sci(1 << r1, 30 * q1), Sci(1 << r2, 28 * q2)


# ---------------------------------------------------------------------------
# 1. Exact rational enclosures of elementary transcendental constants
# ---------------------------------------------------------------------------

def atan_recip_bracket(q: int, m: int) -> tuple[Fraction, Fraction]:
    """Rigorous bracket for arctan(1/q), q >= 2, using 2m alternating terms."""
    # arctan(x) = sum_{j=0}^inf (-1)^j x^{2j+1} / (2j+1), strictly decreasing.
    # Partial sum of 2m terms (ending with negative term j=2m-1) is lower bound;
    # adding j=2m (positive) is upper bound.
    s = Fraction(0)
    x = Fraction(1, q)
    x2 = x * x
    xp = x
    for j in range(2 * m):
        term = xp / (2 * j + 1)
        s = s + term if j % 2 == 0 else s - term
        xp *= x2
    lo = s
    hi = s + xp / (4 * m + 1)
    return lo, hi


def exp_pos_bracket(x: Fraction, n: int) -> tuple[Fraction, Fraction]:
    """Rigorous bracket for exp(x), x > 0, with n > 2*x.

    Remainder sum_{k=n}^inf x^k/k! <= (x^n/n!) * sum_{j=0}^inf (x/(n+1))^j
                                    = (x^n/n!) / (1 - x/(n+1)).
    """
    require(x > 0 and n > 2 * x, "exp_pos_bracket requires 0 < 2x < n")
    s = Fraction(0)
    term = Fraction(1)
    for k in range(n):
        s += term
        term = term * x / (k + 1)
    rem = term / (1 - x / (n + 1))
    return s, s + rem


def ln2_bracket(m: int) -> tuple[Fraction, Fraction]:
    """Rigorous bracket for ln(2) = 2 * sum_{j=0}^inf 1/((2j+1) * 3^{2j+1})."""
    s = Fraction(0)
    p = Fraction(1, 3)
    for j in range(m):
        s += p / (2 * j + 1)
        p /= 9
    # Tail <= p / (2m+1) * 1/(1 - 1/9) = (9/8) * p / (2m+1)
    rem = Fraction(9, 8) * p / (2 * m + 1)
    return 2 * s, 2 * (s + rem)


def verify_constants_and_transcendentals() -> dict[str, tuple[Fraction, Fraction]]:
    # Machin's formula: pi = 16 arctan(1/5) - 4 arctan(1/239)
    a5_lo, a5_hi = atan_recip_bracket(5, 14)
    a239_lo, a239_hi = atan_recip_bracket(239, 6)
    pi_lo = 16 * a5_lo - 4 * a239_hi
    pi_hi = 16 * a5_hi - 4 * a239_lo
    require(pi_hi - pi_lo < Fraction(1, 10 ** 15), "pi bracket width < 10^-15")
    require(Fraction(314159265, 10 ** 8) < pi_lo and pi_hi < Fraction(314159266, 10 ** 8), "pi sanity")

    e1_lo, e1_hi = exp_pos_bracket(Fraction(1), 20)
    e2_lo, e2_hi = exp_pos_bracket(Fraction(2), 25)
    e3_lo, e3_hi = exp_pos_bracket(Fraction(3), 30)
    e8_lo, e8_hi = exp_pos_bracket(Fraction(8), 45)
    ln2_lo, ln2_hi = ln2_bracket(20)

    # Check pow2_bounds_sci base inequalities
    require((1 << 100) > 10 ** 30, "2^100 > 10^30")
    require((1 << 93) < 10 ** 28, "2^93 < 10^28")

    # beta_c(3) <= beta_c(2) = (1/2) ln(1 + sqrt(2)) < 1/2  <=>  (e - 1)^2 > 2
    require((e1_lo - 1) ** 2 > 2, "e > 1 + sqrt(2)")

    # cosh(1) < 2 and sinh(1) > 1 (used in Section 7 for 0 < tau <= 4)
    cosh1_hi = (e1_hi + Fraction(1, 1) / e1_lo) / 2
    sinh1_lo = (e1_lo - Fraction(1, 1) / e1_lo) / 2
    require(cosh1_hi < 2, "cosh(1) < 2")
    require(sinh1_lo > 1, "sinh(1) > 1")
    require(pi_hi < 4, "pi < 4")

    # (1/2) sech^2(3) > 1/204  <=>  2 cosh(3)^2 < 204
    cosh3_hi = (e3_hi + Fraction(1, 1) / e3_lo) / 2
    require(2 * cosh3_hi * cosh3_hi < 204, "2 cosh(3)^2 < 204")
    require(720 * 204 < 150000, "720 * 204 < 150000")

    # e^2 > 7 and 1 + 78 e^{-2} < 12  <=>  78 < 11 e^2
    require(e2_lo > 7, "e^2 > 7")
    require(78 < 11 * e2_lo, "1 + 78 e^{-2} < 12")

    # e^8 < 3000 and (5/2) sqrt(10) < 8  <=>  250/4 < 64
    require(Fraction(250, 4) < 64, "(5/2) sqrt(10) < 8")
    require(e8_hi < 3000, "e^8 < 3000")

    # 1 + 3 ln(4) < 8  (since ln(4) = 2 ln(2))
    require(1 + 6 * ln2_hi < 8, "1 + 3 ln(4) < 8")
    require(ln2_hi < 1, "ln(2) < 1")

    # 2^{-1/2} < 3/4  <=>  1/2 < 9/16
    require(Fraction(1, 2) < Fraction(9, 16), "2^{-1/2} < 3/4")

    # 1 / (1 - 2^{-1/8}) < 13  <=>  2^{-1/8} < 12/13  <=>  1/2 < (12/13)^8
    require(Fraction(1, 2) < Fraction(12, 13) ** 8, "2^{-1/8} < 12/13")

    # x + 5 < 6 e^{x/2} for x >= 1: at x = 1, 6 < 6 e^{1/2} (trivial since e > 1),
    # and derivative 3 e^{x/2} > 3 > 1.
    require(e1_lo > 1, "e > 1")

    print("[PASS] 1. Exact rational enclosures of pi, e^k, cosh, ln 2, fractional powers")
    return {
        "pi": (pi_lo, pi_hi),
        "e1": (e1_lo, e1_hi),
        "e2": (e2_lo, e2_hi),
        "e3": (e3_lo, e3_hi),
        "e8": (e8_lo, e8_hi),
        "ln2": (ln2_lo, ln2_hi),
    }


# ---------------------------------------------------------------------------
# 2. Exact bivariate/univariate polynomial helpers over Q (no SymPy needed)
# ---------------------------------------------------------------------------

def poly_add(a: dict[tuple[int, int], Fraction], b: dict[tuple[int, int], Fraction]) -> dict[tuple[int, int], Fraction]:
    out = dict(a)
    for k, val in b.items():
        nv = out.get(k, Fraction(0)) + val
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_scale(a: dict[tuple[int, int], Fraction], c: Fraction) -> dict[tuple[int, int], Fraction]:
    if c == 0:
        return {}
    return {k: v * c for k, v in a.items()}


def poly_mul(a: dict[tuple[int, int], Fraction], b: dict[tuple[int, int], Fraction]) -> dict[tuple[int, int], Fraction]:
    out: dict[tuple[int, int], Fraction] = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            k = (i1 + i2, j1 + j2)
            nv = out.get(k, Fraction(0)) + v1 * v2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def poly_deriv_coth(p: dict[tuple[int, int], Fraction]) -> dict[tuple[int, int], Fraction]:
    """d/dx of P(x, v) where v = coth(x), so dv/dx = 1 - v^2."""
    out: dict[tuple[int, int], Fraction] = {}
    for (i, j), c in p.items():
        if i > 0:
            out = poly_add(out, {(i - 1, j): c * i})
        if j > 0:
            out = poly_add(out, {(i, j - 1): c * j, (i, j + 1): -c * j})
    return out


def poly_deriv_cot(p: dict[tuple[int, int], Fraction]) -> dict[tuple[int, int], Fraction]:
    """d/dd of P(d, b) where b = cot(d), so db/dd = -1 - b^2."""
    out: dict[tuple[int, int], Fraction] = {}
    for (i, j), c in p.items():
        if i > 0:
            out = poly_add(out, {(i - 1, j): c * i})
        if j > 0:
            out = poly_add(out, {(i, j - 1): -c * j, (i, j + 1): -c * j})
    return out


def poly_sub_imag(p: dict[tuple[int, int], Fraction]) -> dict[tuple[int, int], Fraction]:
    """Substitute x = i*d, v = -i*b into P(x, v); requires real result."""
    # i^a * (-i)^c = (-1)^c * i^{a+c}
    out: dict[tuple[int, int], Fraction] = {}
    for (a, c), val in p.items():
        require((a + c) % 2 == 0, f"non-real monomial ({a},{c}) under x=id, v=-ib")
        sign = (-1 if c % 2 else 1) * (-1 if ((a + c) // 2) % 2 else 1)
        out = poly_add(out, {(a, c): val * sign})
    return out


def upoly_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    out = [(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(n)]
    while out and out[-1] == 0:
        out.pop()
    return out


def upoly_sub(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    return upoly_add(a, [-c for c in b])


def upoly_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    if not a or not b:
        return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            out[i + j] += ca * cb
    while out and out[-1] == 0:
        out.pop()
    return out


def upoly_diff(a: list[Fraction]) -> list[Fraction]:
    return [a[i] * i for i in range(1, len(a))]


def verify_kernel_identities() -> None:
    F = Fraction
    # pi^2 W_0(x) = (v^2 - 1)(x v - 1)
    w0 = poly_mul({(0, 2): F(1), (0, 0): F(-1)}, {(1, 1): F(1), (0, 0): F(-1)})
    w0_2 = poly_deriv_coth(poly_deriv_coth(w0))
    w0_4 = poly_deriv_coth(poly_deriv_coth(w0_2))

    # Q_4(s) = (2 + s)/6, Q_6(s) = (16 + 16 s + s^2)/120
    w4 = poly_scale(poly_add(poly_scale(w0, F(2)), w0_2), F(1, 6))
    w6 = poly_scale(poly_add(poly_add(poly_scale(w0, F(16)), poly_scale(w0_2, F(16))), w0_4), F(1, 120))

    w4_ref = poly_scale(
        poly_mul(
            {(0, 2): F(1), (0, 0): F(-1)},
            {(1, 3): F(6), (1, 1): F(-3), (0, 2): F(-6), (0, 0): F(1)},
        ),
        F(1, 3),
    )
    w6_ref = poly_scale(
        poly_mul(
            {(0, 2): F(1), (0, 0): F(-1)},
            {(1, 5): F(15), (1, 3): F(-12), (1, 1): F(1), (0, 4): F(-15), (0, 2): F(7)},
        ),
        F(1, 5),
    )
    require(w4 == w4_ref, "W_4 = Q_4(d_x^2) W_0 exact formula")
    require(w6 == w6_ref, "W_6 = Q_6(d_x^2) W_0 exact formula")

    # Power-series coefficient identities in s = tanh(x), x = sum_{k>=0} s^{2k+1}/(2k+1)
    # W_4: (6 - 3 s^2) atanh(s) - 6 s + s^3:
    require(F(6, 1) - 6 == 0, "W_4 s^1 cancels")
    require(F(6, 3) - F(3, 1) + 1 == 0, "W_4 s^3 cancels")
    # For m >= 0 (as polynomial in m): 6(2m+3) - 3(2m+5) == 3(2m+1)
    m_2p3 = [F(3), F(2)]
    m_2p5 = [F(5), F(2)]
    m_2p7 = [F(7), F(2)]
    m_2p1 = [F(1), F(2)]
    m_p1 = [F(1), F(1)]
    lhs4 = upoly_sub(upoly_mul([F(6)], m_2p3), upoly_mul([F(3)], m_2p5))
    require(lhs4 == upoly_mul([F(3)], m_2p1), "W_4 general s^{2m+5} numerator")
    # Check 5(2m+1) - (2m+5) = 8m >= 0 for all m >= 0
    diff4 = upoly_sub(upoly_mul([F(5)], m_2p1), m_2p5)
    require(diff4 == [F(0), F(8)], "W_4 >= (1/5) W_0 termwise")

    # W_6: (15 - 12 s^2 + s^4) atanh(s) - 15 s + 7 s^3:
    require(F(15, 1) - 15 == 0, "W_6 s^1 cancels")
    require(F(15, 3) - F(12, 1) + 7 == 0, "W_6 s^3 cancels")
    require(F(15, 5) - F(12, 3) + F(1, 1) == 0, "W_6 s^5 cancels")
    # 15(2m+5)(2m+3) - 12(2m+7)(2m+3) + (2m+7)(2m+5) == 8(2m+1)(m+1)
    lhs6 = upoly_add(
        upoly_sub(
            upoly_mul([F(15)], upoly_mul(m_2p5, m_2p3)),
            upoly_mul([F(12)], upoly_mul(m_2p7, m_2p3)),
        ),
        upoly_mul(m_2p7, m_2p5),
    )
    rhs6 = upoly_mul([F(8)], upoly_mul(m_2p1, m_p1))
    require(lhs6 == rhs6, "W_6 general s^{2m+7} numerator")
    # Check 35(2m+1)(m+1) - (2m+5)(2m+7) = 66 m^2 + 81 m >= 0 for all m >= 0
    diff6 = upoly_sub(upoly_mul([F(35)], upoly_mul(m_2p1, m_p1)), upoly_mul(m_2p5, m_2p7))
    require(diff6 == [F(0), F(81), F(66)], "W_6 >= (8/175) W_0 termwise")
    require(F(8, 5) * F(1, 35) == F(8, 175), "8/5 * 1/35 = 8/175")

    # Antiderivatives G_j(d) (Lemma 8.2): pi * G_j(d) has d/dd equal to 2 * pi^2 * W_j(i d)
    # (K_0(d, 0) = 2 G_0(d), F_j(pi - d) = G_j(d) for j = 4, 6); pi * G_0(d) = d(1 + b^2) - b
    f0_pi = {(1, 0): F(1), (1, 2): F(1), (0, 1): F(-1)}
    f4_pi = {(0, 3): F(1), (0, 1): F(2, 3), (1, 2): F(-1), (1, 4): F(-1)}
    f6_pi = poly_add(
        poly_mul({(1, 2): F(1), (1, 4): F(1)}, {(0, 2): F(1), (0, 0): F(1, 5)}),
        {(0, 5): F(-1), (0, 3): F(-13, 15)},
    )
    require(poly_deriv_cot(f0_pi) == poly_scale(poly_sub_imag(w0), F(2)), "G_0 antiderivative")
    require(poly_deriv_cot(f4_pi) == poly_scale(poly_sub_imag(w4), F(2)), "G_4 antiderivative")
    require(poly_deriv_cot(f6_pi) == poly_scale(poly_sub_imag(w6), F(2)), "G_6 antiderivative")

    # z = tan(d) bracket derivatives for d in (0, pi/2):
    # h4(z) = z(3 + 2 z^2) / (3(1 + z^2)) - arctan(z)
    # h4'(z) = (N' D - N D') / D^2 - 1/(1+z^2) == 2 z^4 / (3 (1+z^2)^2)
    n4 = [F(0), F(3), F(0), F(2)]
    d4 = [F(3), F(0), F(3)]
    num4 = upoly_sub(upoly_mul(upoly_diff(n4), d4), upoly_mul(n4, upoly_diff(d4)))
    # Subtract 9(1+z^2) since d4^2 = 9(1+z^2)^2
    num4_tot = upoly_sub(num4, [F(9), F(0), F(9)])
    require(num4_tot == [F(0), F(0), F(0), F(0), F(6)], "h4'(z) = 2 z^4 / (3(1+z^2)^2)")

    # h6(z) = arctan(z) - z(15 + 13 z^2) / (15 + 18 z^2 + 3 z^4)
    # Note 15 + 18 z^2 + 3 z^4 = 3(1 + z^2)(5 + z^2)
    n6 = [F(0), F(15), F(0), F(13)]
    d6 = [F(15), F(0), F(18), F(0), F(3)]
    require(d6 == upoly_mul([F(3)], upoly_mul([F(1), F(0), F(1)], [F(5), F(0), F(1)])), "d6 factorization")
    # 1/(1+z^2) = 9(1+z^2)(5+z^2)^2 / d6^2
    atan_num = upoly_mul([F(9)], upoly_mul([F(1), F(0), F(1)], upoly_mul([F(5), F(0), F(1)], [F(5), F(0), F(1)])))
    rat_num = upoly_sub(upoly_mul(upoly_diff(n6), d6), upoly_mul(n6, upoly_diff(d6)))
    require(upoly_sub(atan_num, rat_num) == [F(0)] * 6 + [F(48)], "h6'(z) = 48 z^6 / (15+18z^2+3z^4)^2")

    # P_4, P_6 Laplace coefficients and deficit normalizations:
    # S_2 = chi/2, S_4 = D/12, S_6 = chi_6/240, a_6^2 = 2 chi / D
    require(F(2, 6) == F(1, 3) and F(6, 6) == F(1), "P_4 coeffs")
    require(F(16, 120) == F(2, 15) and F(16 * 6, 120) == F(4, 5) and F(120, 120) == F(1), "P_6 coeffs")
    # (a_6^4 S_6 - (4/5) a_6^2 S_4 + (2/15) S_2) / chi = (4/240) A - (8/60) + (1/15) = (A - 4)/60
    require(F(4, 240) == F(1, 60), "delta_6 A coeff")
    require(-F(4, 5) * F(2, 12) + F(2, 15) * F(1, 2) == F(-4, 60), "delta_6 const coeff")
    # (S_2/3 - a_4^2 S_4) / chi = 1/6 - (4 theta^2 / pi^2) (D / (12 chi)) = 1/6 - 2 B / pi^2
    require(F(1, 2) * F(1, 3) == F(1, 6), "delta_4 const coeff")
    require(F(4, 12) * 6 == 2, "delta_4 B coeff (since D/chi = 6 B / theta^2)")

    # Series bound for W_0(x + iu): sum_{n>=1} n^2 r^{n-1} = (1+r)/(1-r)^3 at r = 1/7
    r = F(1, 7)
    require((1 + r) / (1 - r) ** 3 < 2, "(1 + 1/7)/(1 - 1/7)^3 < 2")
    require(F(2, 1) * F(5, 1) == 10 and F(2, 1) * F(175, 8) == F(175, 4), "C_1 values 10 and 175/4")
    require(24 * F(4, 3) == 32 and 24 * F(13, 4) == 78, "K_0 and M(x) constants 32 and 78")

    print("[PASS] 2. Exact symbolic kernel identities (W_0, W_4, W_6, G_0, G_4, G_6, deficits)")


# ---------------------------------------------------------------------------
# 3. Four-colour sign algebra (Proposition 5.1) and exact multigraph counts
# ---------------------------------------------------------------------------

def verify_four_colour_algebra() -> None:
    F2 = [(0, 0), (0, 1), (1, 0), (1, 1)]

    def q(p: tuple[int, int]) -> int:
        return p[0] * p[1]

    def dot(a: tuple[int, int], b: tuple[int, int]) -> int:
        return (a[0] * b[0] + a[1] * b[1]) & 1

    def add(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
        return (a[0] ^ b[0], a[1] ^ b[1])

    def j0(p: tuple[int, int]) -> tuple[int, int]:
        return (p[1], p[0])

    # Bijection (a, u, c) -> s in {+-1}^{F_2^2}
    seen = set()
    for a in (0, 1):
        for u in F2:
            for c in (0, 1):
                seen.add(tuple(-1 if (a * q(p) + dot(u, p) + c) & 1 else 1 for p in F2))
    require(len(seen) == 16, "bijection (a,u,c) -> {+-1}^4")

    # All 256 x 16 = 4096 values of phi_{h, i}
    checked = 0
    for a in (0, 1):
        for u in F2:
            for c in (0, 1):
                for b in (0, 1):
                    for v in F2:
                        for d in (0, 1):
                            s = {p: (-1 if (a * q(p) + dot(u, p) + c) & 1 else 1) for p in F2}
                            t = {p: (-1 if (b * q(p) + dot(v, p) + d) & 1 else 1) for p in F2}
                            lam = add(u, v)
                            blam = (b * lam[0], b * lam[1])
                            for h in F2:
                                bjh = (b * j0(h)[0], b * j0(h)[1])
                                for i in F2:
                                    lhs = Fraction(-1 if q(i) else 1, 2) * sum(
                                        (-1 if dot(i, p) else 1) * s[p] * t[add(p, h)] for p in F2
                                    )
                                    if a == b:
                                        if i == add(lam, bjh):
                                            ex = (dot(add(v, blam), h) + c + d + q(lam)) & 1
                                            rhs = Fraction(-2 if ex else 2)
                                        else:
                                            rhs = Fraction(0)
                                    else:
                                        ex = (
                                            dot(j0(lam), i)
                                            + dot(add(v, blam), h)
                                            + c + d + q(lam)
                                            + b * dot(i, h)
                                        ) & 1
                                        rhs = Fraction(-1 if ex else 1)
                                    if lhs != rhs:
                                        raise RuntimeError(f"phi mismatch at {(a, u, c, b, v, d, h, i)}")
                                    checked += 1
    require(checked == 4096, "all 4096 phi_{h,i} entries matched")

    # Conditional uniformity on a = b (given b, lam)
    for b in (0, 1):
        for lam in F2:
            blam = (b * lam[0], b * lam[1])
            cnt: dict[tuple[tuple[int, int], int], int] = {}
            for v in F2:
                for c in (0, 1):
                    for d in (0, 1):
                        key = (add(v, blam), (c + d + q(lam)) & 1)
                        cnt[key] = cnt.get(key, 0) + 1
            require(len(cnt) == 8 and set(cnt.values()) == {2}, "uniformity on a=b")

    # Conditional uniformity on a != b
    cnt2: dict[tuple[tuple[int, int], tuple[int, int], int, int], int] = {}
    for b in (0, 1):
        for u in F2:
            for v in F2:
                lam = add(u, v)
                blam = (b * lam[0], b * lam[1])
                for c in (0, 1):
                    for d in (0, 1):
                        key = (j0(lam), add(v, blam), (c + d + q(lam)) & 1, b)
                        cnt2[key] = cnt2.get(key, 0) + 1
    require(len(cnt2) == 64 and set(cnt2.values()) == {2}, "uniformity on a!=b")

    # Orthogonality of O_{i, p} and 4-insertion coefficients
    omat = {(i, p): Fraction(-1 if (q(i) + dot(i, p)) & 1 else 1, 2) for i in F2 for p in F2}
    for p1 in F2:
        for p2 in F2:
            val = sum(omat[(i, p1)] * omat[(i, p2)] for i in F2)
            require(val == (1 if p1 == p2 else 0), "O orthogonality")
    eq_c = sum(omat[(F2[0], p)] * omat[(F2[1], p)] * omat[(F2[2], p)] * omat[(F2[3], p)] for p in F2)
    require(eq_c == Fraction(-1, 4), "equal-colour coeff == -1/4")
    for i0, i1, i2, i3 in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
        pc = sum(
            omat[(F2[i0], p)] * omat[(F2[i1], p)] * omat[(F2[i2], p2)] * omat[(F2[i3], p2)]
            for p in F2 for p2 in F2 if p != p2
        )
        require(pc == Fraction(1, 4), "pairing coeff == +1/4")

    # Exact multigraph 4-colouring checks (including exact 1/4 factor via s,t expansion)
    pairings = [({0, 1}, {2, 3}), ({0, 2}, {1, 3}), ({0, 3}, {1, 2})]
    graphs = [
        ("K4", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
        ("asym1", 4, [(0, 1), (0, 1), (0, 1), (2, 3), (0, 2), (0, 2)]),
        ("star_K14", 5, [(0, 4), (1, 4), (2, 4), (3, 4), (0, 1), (0, 1)]),
    ]
    for name, nv, elist in graphs:
        # Count colourings for every tuple of 4 inserted colours (p0,p1,p2,p3)
        by_src: dict[tuple[frozenset[int], ...], int] = {}
        t_cnt = [0, 0, 0]
        for cols in itertools.product(range(4), repeat=len(elist)):
            deg = [[0] * nv for _ in range(4)]
            for (u, v), col in zip(elist, cols):
                deg[col][u] ^= 1
                deg[col][v] ^= 1
            srcs = tuple(frozenset(v for v in range(nv) if deg[col][v]) for col in range(4))
            by_src[srcs] = by_src.get(srcs, 0) + 1
            if not srcs[2] and not srcs[3]:
                for pi_idx, (s0, s1) in enumerate(pairings):
                    if srcs[0] == s0 and srcs[1] == s1:
                        adj: list[list[int]] = [[] for _ in range(nv)]
                        for (u, v), col in zip(elist, cols):
                            if col in (0, 1):
                                adj[u].append(v)
                                adj[v].append(u)
                        vis = {0}
                        stk = [0]
                        while stk:
                            x = stk.pop()
                            for y in adj[x]:
                                if y not in vis:
                                    vis.add(y)
                                    stk.append(y)
                        if {0, 1, 2, 3}.issubset(vis):
                            t_cnt[pi_idx] += 1
        l_cnt = by_src.get((frozenset({0, 1, 2, 3}), frozenset(), frozenset(), frozenset()), 0)
        r_cnt = [
            by_src.get((frozenset(s0), frozenset(s1), frozenset(), frozenset()), 0)
            for s0, s1 in pairings
        ]
        require(t_cnt[0] == t_cnt[1] == t_cnt[2], f"{name}: T common")
        require(l_cnt == sum(r_cnt) - 2 * t_cnt[0], f"{name}: L = sum R - 2T")
        require(l_cnt * l_cnt <= sum(rv * rv for rv in r_cnt), f"{name}: L^2 <= sum R^2")
        # Direct sum over all 4^4 = 256 colour-insertion tuples of (prod O) * count^2
        exp_val = Fraction(0)
        for p_tup in itertools.product(range(4), repeat=4):
            req_deg = [set() for _ in range(4)]
            for idx_v, col in enumerate(p_tup):
                req_deg[col].add(idx_v)
            key = tuple(frozenset(s) for s in req_deg)
            c_val = by_src.get(key, 0)
            if c_val:
                coeff = Fraction(1)
                for idx_v, col in enumerate(p_tup):
                    coeff *= omat[(F2[idx_v], F2[col])]
                exp_val += coeff * c_val * c_val
        require(
            exp_val == Fraction(sum(rv * rv for rv in r_cnt) - l_cnt * l_cnt, 4),
            f"{name}: exact (sum R^2 - L^2)/4",
        )

    print("[PASS] 3. Four-colour sign algebra (4096 entries, uniformity, 3 multigraphs, exact 1/4)")


# ---------------------------------------------------------------------------
# 4. Exact-rational finite-graph random-current & Ursell checks
# ---------------------------------------------------------------------------

def verify_finite_graph_identities() -> None:
    F = Fraction
    # 4-vertex, 5-edge graph (K_4 minus (1,3)) with distinct exact rational e^{K_e} > 1
    verts = (0, 1, 2, 3)
    edges = [(0, 1), (1, 2), (2, 3), (0, 3), (0, 2)]
    ek_list = [F(5, 4), F(3, 2), F(6, 5), F(7, 5), F(11, 10)]
    ek = dict(zip(edges, ek_list))

    # Cache normalized Z_D = 2^{-|D|} sum_sigma prod_e e^{K_e sigma_u sigma_v}
    # and all spin-product expectations indexed by bitmask of odd-multiplicity vertices.
    cache: dict[frozenset[int], tuple[Fraction, dict[int, Fraction]]] = {}

    def get_moments(sub: frozenset[int]) -> tuple[Fraction, dict[int, Fraction]]:
        if sub in cache:
            return cache[sub]
        if not sub:
            cache[sub] = (F(1), {0: F(1)})
            return cache[sub]
        vs = sorted(sub)
        n = len(vs)
        es = [(u, v) for (u, v) in edges if u in sub and v in sub]
        z = F(0)
        acc = {mask: F(0) for mask in range(16)}
        for bits in range(1 << n):
            sig = {vs[k]: (1 if (bits >> k) & 1 else -1) for k in range(n)}
            w = F(1)
            for u, v in es:
                w *= ek[(u, v)] if sig[u] == sig[v] else F(1, 1) / ek[(u, v)]
            z += w
            for mask in range(16):
                # Only compute masks subset of sub
                prod = 1
                ok = True
                for v in range(4):
                    if (mask >> v) & 1:
                        if v not in sig:
                            ok = False
                            break
                        prod *= sig[v]
                if ok:
                    acc[mask] += w * prod
        mom = {mask: acc[mask] / z for mask in range(16)}
        zn = z / (1 << n)
        cache[sub] = (zn, mom)
        return cache[sub]

    def g_of(sub: frozenset[int], a: int, b: int) -> Fraction:
        if a not in sub or b not in sub:
            return F(0)
        _, mom = get_moments(sub)
        return mom[(1 << a) ^ (1 << b)]

    def m_of(sub: frozenset[int], *xs: int) -> Fraction:
        mask = 0
        for x in xs:
            if x not in sub:
                return F(0)
            mask ^= (1 << x)
        _, mom = get_moments(sub)
        return mom[mask]

    def j_of(sub: frozenset[int], a: int, b: int, c: int, d: int) -> Fraction:
        if not (a in sub and b in sub and c in sub and d in sub):
            return F(0)
        return (
            g_of(sub, a, b) * g_of(sub, c, d)
            + g_of(sub, a, c) * g_of(sub, b, d)
            + g_of(sub, a, d) * g_of(sub, b, c)
            - m_of(sub, a, b, c, d)
        ) / 2

    def d_ke_m(sub: frozenset[int], u: int, v: int, *xs: int) -> Fraction:
        return m_of(sub, u, v, *xs) - m_of(sub, u, v) * m_of(sub, *xs)

    def d_ke_j(sub: frozenset[int], u: int, v: int, a: int, b: int, c: int, d: int) -> Fraction:
        def dg(x: int, y: int) -> Fraction:
            return d_ke_m(sub, u, v, x, y)
        return (
            dg(a, b) * g_of(sub, c, d) + g_of(sub, a, b) * dg(c, d)
            + dg(a, c) * g_of(sub, b, d) + g_of(sub, a, c) * dg(b, d)
            + dg(a, d) * g_of(sub, b, c) + g_of(sub, a, d) * dg(b, c)
            - d_ke_m(sub, u, v, a, b, c, d)
        ) / 2

    # Exact double-current weights grouped by (src1_mask, src2_mask, component_of_each_vertex)
    full = frozenset(verts)
    z_full, _ = get_moments(full)
    ew = []
    for e in edges:
        r = ek[e]
        ch = (r + F(1, 1) / r) / 2
        sh = (r - F(1, 1) / r) / 2
        ew.append([
            (0, 0, 0, F(1)),
            (0, 0, 1, sh * sh),
            (1, 0, 1, sh * ch),
            (0, 1, 1, ch * sh),
            (1, 1, 1, sh * sh),
        ])

    # Precompute connected-component partition weights for src2 == 0
    dc_src1: dict[int, dict[tuple[frozenset[int], ...], Fraction]] = {}
    for st in itertools.product(*ew):
        d1 = 0
        d2 = 0
        w = F(1)
        adj = [0, 0, 0, 0]
        for (u, v), (p1, p2, occ, wt) in zip(edges, st):
            w *= wt
            if p1:
                d1 ^= (1 << u) ^ (1 << v)
            if p2:
                d2 ^= (1 << u) ^ (1 << v)
            if occ:
                adj[u] |= (1 << v)
                adj[v] |= (1 << u)
        if d2 != 0:
            continue
        comps = []
        for root in range(4):
            vis = 1 << root
            front = vis
            while front:
                nxt = 0
                for x in range(4):
                    if (front >> x) & 1:
                        nxt |= adj[x]
                front = nxt & ~vis
                vis |= front
            comps.append(frozenset(x for x in range(4) if (vis >> x) & 1))
        ck = tuple(comps)
        bucket = dc_src1.setdefault(d1, {})
        bucket[ck] = bucket.get(ck, F(0)) + w

    z2 = z_full * z_full
    require(sum(dc_src1[0].values()) == z2, "double-vacuum partition sum == Z^2")

    # Verify (2.7) and (2.8) (expected loss and two-visit with squared loss) for (a,b) in {(0,1),(0,0),(1,3)} and all (i,l)
    for a, b in [(0, 1), (0, 0), (1, 3)]:
        src = (1 << a) ^ (1 << b)
        for i in verts:
            for l in verts:
                ed = F(0)
                ed2 = F(0)
                p_both = F(0)
                for ck, wt in dc_src1[src].items():
                    cstar = ck[a]
                    h_sub = full - cstar
                    dv = g_of(full, i, l) - g_of(h_sub, i, l)
                    ed += wt * dv
                    ed2 += wt * dv * dv
                    if i in cstar and l in cstar:
                        p_both += wt
                ed /= z2
                ed2 /= z2
                p_both /= z2
                require(ed == j_of(full, a, b, i, l), f"eq (2.7) at {(a,b,i,l)}")
                rhs10 = g_of(full, i, l) * (
                    g_of(full, a, i) * g_of(full, b, l) + g_of(full, a, l) * g_of(full, b, i)
                ) - ed2
                require(p_both == rhs10, f"eq (2.8) at {(a,b,i,l)}")

    # Verify exact bond-derivative of G and J (no finite differences) and repeated-label cancellation
    u0, v0 = 0, 1
    for a in verts:
        for z in verts:
            lhs_g = d_ke_m(full, u0, v0, a, z)
            rhs_g = F(0)
            for u, v in ((u0, v0), (v0, u0)):
                src = (1 << u) ^ (1 << a)
                for ck, wt in dc_src1[src].items():
                    rhs_g += wt * g_of(full - ck[u], v, z)
            require(lhs_g == rhs_g / z2, f"exact d_Ke G at {(a, z)}")
            for w in verts:
                lhs_rep = F(0)
                for u, v in ((u0, v0), (v0, u0)):
                    src = (1 << u) ^ (1 << a)
                    for ck, wt in dc_src1[src].items():
                        cset = ck[u]
                        h_sub = full - cset
                        lhs_rep += wt * (
                            g_of(h_sub, v, z) * (g_of(full, z, w) - g_of(h_sub, z, w))
                            + (g_of(h_sub, v, w) if z in cset else F(0))
                        )
                rhs_rep = g_of(full, a, z) * d_ke_m(full, u0, v0, z, w)
                require(lhs_rep / z2 == rhs_rep, f"repeated-label cancellation at {(a, z, w)}")
    for a, z, w, b in [(0, 1, 2, 3), (0, 2, 2, 3), (1, 1, 1, 1), (2, 0, 3, 2), (0, 0, 1, 1), (1, 3, 3, 2)]:
        lhs_j = d_ke_j(full, u0, v0, a, z, w, b)
        rhs_j = F(0)
        for u, v in ((u0, v0), (v0, u0)):
            src = (1 << u) ^ (1 << a)
            for ck, wt in dc_src1[src].items():
                cset = ck[u]
                h_sub = full - cset
                val = (
                    j_of(h_sub, v, z, w, b)
                    + g_of(h_sub, v, z) * (g_of(full, w, b) - g_of(h_sub, w, b))
                    + g_of(h_sub, v, w) * (g_of(full, b, z) - g_of(h_sub, b, z))
                    + g_of(h_sub, v, b) * (g_of(full, z, w) - g_of(h_sub, z, w))
                )
                rhs_j += wt * val
        rhs_j /= z2
        require(lhs_j == rhs_j, f"exact d_Ke J at {(a,z,w,b)}")
        require(lhs_j >= 0, f"d_Ke J >= 0 at {(a,z,w,b)}")

    # Verify single-jump erasure (6.14) with strict-subset Y = {0, 1, 3}
    y_vec = {0: F(1), 1: F(1), 2: F(0), 3: F(1)}
    for l in verts:
        for i in verts:
            sq_mean = F(0)
            for j in verts:
                dm = F(0)
                for ck, wt in dc_src1[0].items():
                    h_sub = full - ck[l]
                    dm += wt * (g_of(full, i, j) - g_of(h_sub, i, j))
                require(dm / z2 == g_of(full, i, l) * g_of(full, l, j), f"erasure mean {(l,i,j)}")
            for ck, wt in dc_src1[0].items():
                h_sub = full - ck[l]
                s_val = sum((g_of(full, i, j) - g_of(h_sub, i, j)) * y_vec[j] for j in verts)
                sq_mean += wt * s_val * s_val
            sq_mean /= z2
            rhs42 = g_of(full, i, l) * sum(
                j_of(full, i, l, a, b) * y_vec[a] * y_vec[b] for a in verts for b in verts
            )
            require(sq_mean <= rhs42, f"erasure 2nd moment {(l,i)}")

    # Verify two-site four-current inequality (Proposition 5.2) for distinct and coincident marks
    b_wt = {(u, v): F(u + 1, v + 2) for u in verts for v in verts}
    for x1, x2, x3, x4 in [(0, 1, 2, 3), (0, 0, 2, 3), (1, 2, 1, 3), (0, 0, 0, 0)]:
        lhs_s = sum(
            b_wt[(u, v)] * g_of(full, x1, u) * g_of(full, x4, v) * j_of(full, x2, u, x3, v)
            for u in verts for v in verts
        )
        eb = F(0)
        for (p1, p2, p3, p4) in [(x1, x2, x3, x4), (x1, x3, x2, x4)]:
            for u in verts:
                for v in verts:
                    for w in verts:
                        for z in verts:
                            h12 = g_of(full, p1, u) * g_of(full, p2, w) + g_of(full, p1, w) * g_of(full, p2, u)
                            h34 = g_of(full, p3, v) * g_of(full, p4, z) + g_of(full, p3, z) * g_of(full, p4, v)
                            eb += b_wt[(u, v)] * b_wt[(w, z)] * g_of(full, u, w) * g_of(full, v, z) * h12 * h34
        require(lhs_s * lhs_s <= j_of(full, x1, x2, x3, x4) * eb, f"Prop 5.2 at {(x1,x2,x3,x4)}")

    # Verify CJN double-spin (s,t) weights at x = 0: sum_U w_U^{u0 v0} == G(u0, v0)
    # Using e^{2 K_e} = ek[e]^2: for each edge, m_e = 0 -> 1, m_e even>0 -> cosh(2K)-1, m_e odd -> sinh(2K)
    ew2 = []
    for e in edges:
        r2 = ek[e] * ek[e]
        ch2 = (r2 + F(1, 1) / r2) / 2
        sh2 = (r2 - F(1, 1) / r2) / 2
        ew2.append([(0, 0, F(1)), (0, 1, ch2 - 1), (1, 1, sh2)])
    for u0, v0 in [(0, 0), (0, 1), (1, 3)]:
        target_src = (1 << u0) ^ (1 << v0)
        tot_w = F(0)
        for mask in range(1, 16):
            if not (((mask >> u0) & 1) and ((mask >> v0) & 1)):
                continue
            uset = frozenset(x for x in range(4) if (mask >> x) & 1)
            ues = [idx for idx, (u, v) in enumerate(edges) if u in uset and v in uset]
            k_sum = F(0)
            for st in itertools.product(*(ew2[idx] for idx in ues)):
                deg = 0
                wt = F(1)
                adj = {x: 0 for x in uset}
                for idx, (par, occ, w) in zip(ues, st):
                    u, v = edges[idx]
                    wt *= w
                    if par:
                        deg ^= (1 << u) ^ (1 << v)
                    if occ:
                        adj[u] |= (1 << v)
                        adj[v] |= (1 << u)
                if deg != target_src:
                    continue
                vis = 1 << u0
                front = vis
                while front:
                    nxt = 0
                    for x in uset:
                        if (front >> x) & 1:
                            nxt |= adj[x]
                    front = nxt & ~vis
                    vis |= front
                if vis == mask:
                    k_sum += wt
            # Unnormalized Z_G = 2^{|G|} z_G, so Z_{U^c}^2 / Z_G^2 = 2^{-2|U|} z_{U^c}^2 / z_G^2
            z_uc, _ = get_moments(full - uset)
            w_u = F(1 << (1 + len(uset)), 1 << (2 * len(uset))) * (z_uc * z_uc / z2) * k_sum
            tot_w += w_u
        require(tot_w == g_of(full, u0, v0), f"CJN Lemma 1 at x=0 for {(u0, v0)}")

    # Verify exact cumulant monotonicity d/dK_e (u_2, -u_4, u_6)(M) >= 0 on this graph,
    # and A >= 4 on 1-spin, and on 2-spin and the 2x2x2 cube at w = e^{2 beta} in {1, 2, 3, 5}
    def total_mag_cumulants(n_v: int, e_list: list[tuple[int, int]], w_list: list[Fraction]) -> tuple[Fraction, Fraction, Fraction]:
        z = F(0)
        m2 = F(0)
        m4 = F(0)
        m6 = F(0)
        for bits in range(1 << n_v):
            s = [1 if (bits >> k) & 1 else -1 for k in range(n_v)]
            wt = F(1)
            for (u, v), we in zip(e_list, w_list):
                if s[u] == s[v]:
                    wt *= we
            mag = sum(s)
            mag2 = mag * mag
            z += wt
            m2 += wt * mag2
            m4 += wt * mag2 * mag2
            m6 += wt * mag2 * mag2 * mag2
        m2 /= z
        m4 /= z
        m6 /= z
        k2 = m2
        k4 = m4 - 3 * m2 * m2
        k6 = m6 - 15 * m4 * m2 + 30 * m2 ** 3
        return k2, k4, k6

    # Exact d/dK_e of u_2(M), -u_4(M), u_6(M) on the 4-vertex 5-edge graph (all 5 edges)
    for eu, ev in edges:
        z_s = F(0)
        e_s = F(0)
        mp = [F(0)] * 4  # M^0, M^2, M^4, M^6
        emp = [F(0)] * 4  # (s_u s_v) * M^{2k}
        for bits in range(16):
            sig = [1 if (bits >> k) & 1 else -1 for k in range(4)]
            wt = F(1)
            for (u, v) in edges:
                wt *= ek[(u, v)] if sig[u] == sig[v] else F(1, 1) / ek[(u, v)]
            mag2 = sum(sig) ** 2
            su_sv = sig[eu] * sig[ev]
            z_s += wt
            e_s += wt * su_sv
            p_m = 1
            for k in range(4):
                mp[k] += wt * p_m
                emp[k] += wt * su_sv * p_m
                p_m *= mag2
        e_s /= z_s
        m2, m4, m6 = mp[1] / z_s, mp[2] / z_s, mp[3] / z_s
        dm2 = emp[1] / z_s - e_s * m2
        dm4 = emp[2] / z_s - e_s * m4
        dm6 = emp[3] / z_s - e_s * m6
        dk2 = dm2
        dk4 = dm4 - 6 * m2 * dm2
        dk6 = dm6 - 15 * (dm4 * m2 + m4 * dm2) + 90 * m2 * m2 * dm2
        require(dk2 >= 0 and -dk4 >= 0 and dk6 >= 0, f"exact d/dK_e u_2,-u_4,u_6 >= 0 on {(eu, ev)}")

    # Exact 1-spin and 2-spin checks of A >= 4
    k2_1, k4_1, k6_1 = total_mag_cumulants(1, [], [])
    require(k2_1 == 1 and k4_1 == -2 and k6_1 == 16 and k2_1 * k6_1 / (k4_1 * k4_1) == 4, "1-spin A = 4")
    for w_int in (1, 2, 3, 5):
        k2_2, k4_2, k6_2 = total_mag_cumulants(2, [(0, 1)], [F(w_int)])
        r2 = k2_2 * k6_2 / (k4_2 * k4_2)
        if w_int == 1:
            require(r2 == 4, "2-spin beta=0 gives A = 4")
        else:
            require(r2 > 4, f"2-spin w={w_int} gives A > 4")

    cube_edges = [(u, v) for u in range(8) for v in range(u + 1, 8) if bin(u ^ v).count("1") == 1]
    require(len(cube_edges) == 12, "2x2x2 cube has 12 edges")
    prev_k2, prev_mk4, prev_k6 = F(0), F(0), F(0)
    for w_int in (1, 2, 3, 5):
        k2, k4, k6 = total_mag_cumulants(8, cube_edges, [F(w_int)] * 12)
        ratio = k2 * k6 / (k4 * k4)
        if w_int == 1:
            require(ratio == 4, "2x2x2 cube beta=0 gives A = 4")
        else:
            require(ratio > 4, f"2x2x2 cube w={w_int} gives A > 4")
        require(k2 >= prev_k2 and -k4 >= prev_mk4 and k6 >= prev_k6, f"cube cumulant monotonicity w={w_int}")
        prev_k2, prev_mk4, prev_k6 = k2, -k4, k6

    # Exact l_1-ball count in Z^3 for n = 1..8
    for n in range(1, 9):
        cnt = sum(
            1
            for x1 in range(-n, n + 1)
            for x2 in range(-n, n + 1)
            for x3 in range(-n, n + 1)
            if abs(x1) + abs(x2) + abs(x3) <= n
        )
        formula = F(4 * n ** 3 + 6 * n ** 2 + 8 * n + 3, 3)
        require(cnt == formula and formula > F(4, 3) * n ** 3, f"l1 ball n={n}")

    # Exact tent-function q_R and C^1-cutoff phi_0 checks
    for r in (1, 2, 3, 4, 8):
        qr = {n: F(r - abs(n), r * r) if abs(n) < r else F(0) for n in range(-r - 2, r + 3)}
        require(sum(qr.values()) == 1, f"||q_{r}||_1 = 1")
        require(sum(abs(qr[n + 1] - qr[n]) for n in range(-r - 1, r + 1)) == F(2, r), f"||grad q_{r}||_1 = 2/r")
        require(
            sum(abs(qr[n + 1] + qr[n - 1] - 2 * qr[n]) for n in range(-r - 1, r + 2)) == F(4, r * r),
            f"||Delta q_{r}||_1 = 4/r^2",
        )
    # phi_0(u) = (1 - u^2)^2: |phi_0'(u)|^2 = 16 u^2 (1 - u^2)^2 <= 64/27 < 4 by AM-GM on (2u^2, 1-u^2, 1-u^2)
    require(F(64, 27) < 4, "max |phi_0'| < 2")

    # Exact C^1 cutoff zeta_s, gamma_s, and |A_s| checks for R in (1, 2, 4) and dyadic s <= R
    def phi0(u: Fraction) -> Fraction:
        if abs(u) >= 1:
            return F(0)
        return (1 - u * u) ** 2

    for r in (1, 2, 4):
        s_val = 1
        while s_val <= r:
            def zeta(n: int, rv: int = r, sv: int = s_val) -> Fraction:
                an = abs(n)
                if an <= 4 * rv:
                    return F(1)
                if an >= 4 * rv + sv:
                    return F(0)
                return phi0(F(an - 4 * rv, sv))

            def gamma(n: int, rv: int = r, sv: int = s_val) -> Fraction:
                an = abs(n)
                if an <= 4 * rv - sv:
                    return F(1)
                if an >= 4 * rv:
                    return F(0)
                return 1 - phi0(F(4 * rv - an, sv))

            for n in range(-(4 * r + s_val + 2), 4 * r + s_val + 3):
                zn, gn = zeta(n), gamma(n)
                require(0 <= gn <= zn <= 1, f"0 <= gamma <= zeta <= 1 at R={r},s={s_val},n={n}")
                require(abs(zeta(n + 1) - zn) <= F(2, s_val), f"|grad zeta| <= 2/s")
                require(abs(gamma(n + 1) - gn) <= F(2, s_val), f"|grad gamma| <= 2/s")
                require(abs(zeta(n + 1) + zeta(n - 1) - 2 * zn) <= F(8, s_val * s_val), f"|Delta zeta| <= 8/s^2")
                require(abs(gamma(n + 1) + gamma(n - 1) - 2 * gn) <= F(8, s_val * s_val), f"|Delta gamma| <= 8/s^2")
            a_cnt = (8 * r + 2 * s_val + 1) ** 3 - (8 * r - 2 * s_val - 1) ** 3
            require(a_cnt <= 1206 * r * r * s_val, f"|A_s| <= 1206 R^2 s at R={r},s={s_val}")
            s_val *= 2

    # Exact discrete Leibniz rule check on sample rational triples
    for um, u0v, up in [(F(1, 2), F(3, 5), F(-2, 7))]:
        for vm, v0v, vp in [(F(4, 3), F(-1, 4), F(5, 6))]:
            lhs_l = up * vp + um * vm - 2 * u0v * v0v
            rhs_l = (
                (up + um - 2 * u0v) * v0v
                + u0v * (vp + vm - 2 * v0v)
                + (up - u0v) * (vp - v0v)
                + (um - u0v) * (vm - v0v)
            )
            require(lhs_l == rhs_l, "discrete Leibniz rule")

    # Exact reflection-plane distance recurrence d_j (Lemma 6.3) for m = 1, 2, 10, j = 0..10
    for m_val in (1, 2, 10):
        a_j, b_j = m_val, m_val
        ds: list[int] = []
        for j in range(11):
            l_plus_1 = a_j + b_j + 2
            require(l_plus_1 == (1 << j) * (2 * m_val + 2), f"L_j + 1 at m={m_val}, j={j}")
            if j % 2 == 0:
                d_j = b_j + 1
                b_j = b_j + l_plus_1
            else:
                d_j = a_j + 1
                a_j = a_j + l_plus_1
            ds.append(d_j)
            if j in (0, 1):
                require(d_j == m_val + 1 and 2 * d_j - F(m_val, 2) > m_val, f"d_{j} base")
            else:
                require(d_j == ds[j - 2] + (1 << (j - 2)) * (2 * m_val + 2), f"d_{j} recurrence")
                require(2 * d_j - F(m_val, 2) > (1 << j) * m_val, f"2 d_{j} - m/2 > 2^j m")

    # Exact 1D L=4 torus infrared-bound normalization check at beta = ln 2 (e^{2 beta} = 4):
    # compares E(pi) G_hat(pi) against 1/(2 beta) and 1/beta.
    ln2_lo, ln2_hi = ln2_bracket(20)
    z4 = F(0)
    corr4 = [F(0)] * 4
    for bits in range(16):
        s = [1 if (bits >> k) & 1 else -1 for k in range(4)]
        wt = F(1)
        for x in range(4):
            if s[x] == s[(x + 1) % 4]:
                wt *= 4
        z4 += wt
        for x in range(4):
            corr4[x] += wt * s[0] * s[x]
    corr4 = [v / z4 for v in corr4]
    ghat_pi = corr4[0] - corr4[1] + corr4[2] - corr4[3]
    e_pi_ghat = 4 * ghat_pi
    require(e_pi_ghat > F(1, 1) / (2 * ln2_lo), "1D L=4 beta=ln2 exceeds 1/(2 beta)")
    require(e_pi_ghat <= F(1, 1) / ln2_hi, "1D L=4 beta=ln2 obeys 1/beta")

    print("[PASS] 4. Exact-rational finite-graph identities (RC, Prop 5.2, CJN, cube, l1-ball, tent, IR)")


# ---------------------------------------------------------------------------
# 5. Full explicit constant chain (Sections 3 - 8) in exact arithmetic
# ---------------------------------------------------------------------------

def verify_constant_chain(consts: dict[str, tuple[Fraction, Fraction]]) -> None:
    F = Fraction
    pi_lo, pi_hi = consts["pi"]

    # --- Section 3: Fourier & sliding-scale IR bound (beta in [1/6, beta_c)) ---
    # 1/(2 beta) <= 3 for beta >= 1/6
    require(F(1, 2) / F(1, 6) == 3, "1/(2 beta) <= 3")

    # Fejer D_m on |k| <= 1/m: u = m|k|/2 <= 1/2, sin(u)/u >= 1 - u^2/6 >= 23/24
    require((1 - F(1, 24)) ** 2 > F(9, 10), "(23/24)^2 > 9/10")
    require(F(9, 10) / pi_hi > F(1, 4), "9/(10 pi) > 1/4")
    require(4 ** 3 == 64, "G_hat(1/m,1/m,1/m) <= 64 X_m")

    # Fejer D_m on |k| <= pi/(6m): u = m|k|/2 <= pi/12, sin(u)/u >= 1 - u^2/6
    u_hi = pi_hi / 12
    sinc_lo = 1 - u_hi * u_hi / 6
    require(sinc_lo * sinc_lo > F(97, 100), "(1 - (pi/12)^2/6)^2 > 97/100")
    require(F(1, 6) * F(97, 100) > F(4, 25), "(1/6)*(97/100) > 4/25")
    require(F(25, 4) ** 3 + 3 < 248, "(25/4)^3 + 3 < 248")

    # X_M <= 32 (M/m)^2 A_m <= 32 * 248 (M/m)^2 X_m <= 8000 (M/m)^2 X_m
    c_ss = 8000
    require(32 * 248 <= c_ss, "32 * 248 <= 8000")
    c_ss_real = 32000
    require(4 * c_ss == c_ss_real, "real-radius C_SS = 32000")

    # Lower bound on G_hat(1/m, 1/m, 1/m): for m >= 2, 3/m <= 3/2 < pi/2
    require(F(3, 2) < pi_lo / 2, "3/2 < pi/2")
    require(pi_lo * pi_lo / 1152 > F(1, 120), "pi^2 / 1152 > 1/120")
    require(F(720, 120) - 3 == F(720, 240), "X_m >= 720 => X_m/120 - 3 >= X_m/240")
    require((2 * 1 + 1) ** 3 < 720, "X_m >= 720 implies m >= 2")

    # Upper bound on w_m(q): 248 * pi^2 / 4 < 612
    require(248 * pi_hi * pi_hi / 4 < 612, "248 pi^2 / 4 < 612")

    # --- Section 4: Cube-boundary prediction & subcritical growth ---
    require(6 * 64 * 3 + 2 * 27 == 1206, "shell size factor 1206")
    require(2 + 3 * (16 * 2 + 8 + 2 * 4 * 4) == 218, "Leibniz factor 218")
    require(1206 * 218 * 218 < 6 * 10 ** 7, "1206 * 218^2 < 6e7")
    pi4_hi = pi_hi ** 4
    require(1 + F(4, 3) * c_ss * pi4_hi < 11 * 10 ** 5, "1 + (4/3)*8000*pi^4 < 1.1e6")
    require(11 * 10 ** 5 * 150000 < 2 * 10 ** 11, "1.1e6 * 1.5e5 < 2e11")
    require(c_ss * 27 * (pi4_hi / 16) * F(4, 3) * 204 < 2 * 10 ** 11, "|k|_inf > 1 branch < 2e11")
    c_p = 6 * 10 ** 18
    require((6 * 10 ** 7) * (2 * 10 ** 11) // 2 == c_p, "C_P = 6e18")

    # Quadratic iteration with u_0 <= 1/4096 => 256 u_0 <= 1/16:
    # sum_{k>=0} 16^{k - (2^k - 1)}: k=0 -> 1, k=1 -> 1, and for k >= 2,
    # 2^k - 1 - k >= k - 1 (since 2^k >= 2k for all k >= 2), so tail <= sum_{k>=2} 16^{-(k-1)} = 1/15.
    require(1 + 1 + F(1, 15) < 3, "quadratic-iteration series < 3")
    require(1 + (33 ** 3) * 3 * F(3, 4) < 10 ** 5, "1 + 33^3 * 3 * 3/4 < 10^5")
    require(4096 * c_p < 10 ** 23, "4096 * C_P < 10^23")
    c_lin = 2 * 10 ** 23
    require(F(3, 2) * 10 ** 23 < c_lin, "(3/2) * 10^23 < C_lin")
    require(F(3, 4) * 10 ** 23 < 10 ** 23, "dyadic C_lin <= 10^23")
    require(32 ** 3 < 10 ** 5, "32^3 < 10^5 => c_A = 10^-28")

    # --- Section 6: Cut-and-restore constants (V = Lambda_{4r}, Q = Lambda_r) ---
    c_v = 10 ** 6
    require(c_ss * 64 <= c_v, "X_{8r}/X_r <= 8000*64 = 512000 <= 10^6 = C_V")
    require(3 * (F(3, 2) + F(3, 4) * c_ss * F(1, 2)) < 48000, "Lemma 6.3 constant < 48000")
    require(9 ** 3 == 729 and 5 ** 3 == 125 and 3 ** 3 == 27, "box volume factors")
    require(72 + F(54, 64) < 100, "|S \\ S_kappa| <= 100 kappa N")
    require(27 * 48000 == 1296000 and 1296000 < 13 * 10 ** 5, "27 * 48000 < 1.3e6")
    require(F(13 * 10 ** 5, 10 ** 11) < F(1, 16000), "sigma <= 10^-11 condition")
    require(729 * 729 * 2 < 1031 * 1031, "729 sqrt(2) < 1031")
    require(16000 * 125 * 27 * 48000 < 3 * 10 ** 12, "Omega D_C coeff < 3e12")
    require(16000 * c_ss * 16 * 1031 < 3 * 10 ** 12, "Omega B coeff < 3e12")
    # Note C_V^{3/2} = 10^9 (exact since C_V = 10^6).
    c_v_32 = 10 ** 9
    require(c_v_32 ** 2 == c_v ** 3, "C_V^{3/2} = 10^9")
    # xi_r: 3/32 < 1/10, and C_V^2 * C_lin + 1 <= 3 * 10^35
    require(F(3, 32) < F(1, 10), "3/32 < 1/10")
    require(c_v ** 2 * c_lin + 1 < 3 * 10 ** 35, "xi_r prefactor < 3e35")

    # Proposition 6.6 (rho_1 = 1/(4 C_lin t), so t * C_lin * rho_1 = 1/4 <= 1/2):
    # sqrt(729 * 125) * 3/4 < 230  <=>  729 * 125 * 9 < 230^2 * 16
    require(729 * 125 * 9 < 230 * 230 * 16, "sqrt(729*125)*3/4 < 230")
    # ||Q_t||_{inf->inf} <= (4/3) * (C_V + 230 t C_V * 64 C_lin^3 t^3) <= 20000 C_V C_lin^3 t^4
    require(F(4, 3) * (1 + 230 * 64) < 20000, "||Q_t|| prefactor < 20000")
    # K_t = 1 + 20000 C_V C_lin^3 t^5 <= 40000 C_V C_lin^3 t^5
    # With C_V = 10^6, C_lin = 2e23: 40000 * 10^6 * 8 * 10^69 = 3.2 * 10^80 < 10^81
    require(1 + 20000 <= 40000, "K_t prefactor <= 40000")
    require(40000 * c_v * (c_lin ** 3) < 10 ** 81, "K_t <= 10^81 * t^5")
    # Erasure: (3/4) * 125 = 93.75 < 100; 400 * 64 + 2 = 25602 < 30000
    require(F(3, 4) * 125 < 100, "(3/4)*125 < 100")
    require(400 * 64 + 2 < 30000, "400 * 64 + 2 < 30000")
    # 30000 * C_lin^3 * 10^81 = 3e4 * 8e69 * 1e81 = 2.4e155 < 10^156
    require(30000 * (c_lin ** 3) * (10 ** 81) < 10 ** 156, "t * alpha <= 10^156 t^11 sqrt(xi_r)")

    # --- Section 7: Quantitative locality (test functions, tails, dilation) ---
    require(16 * pi_hi < 51, "16 pi < 51")
    require(F(3, 64) < F(1, 20), "3/64 < 1/20")
    require(1 - F(1, 6 * 400) > F(99, 100), "sinc on [0, 1/20] > 99/100")
    require(F(99, 100) ** 5 > F(9, 10), "0.99^5 > 9/10")
    require(1 - F(1, 6 * 64) > F(99, 100), "sinc on [0, 1/8] > 99/100")
    require(F(1, 4) * F(99, 100) * F(9, 10) > F(1, 5), "|b_2_hat(q/r)| >= |q|/5")
    require(F(612, 16) < 1000 and 4 * 248 < 1000, "|b_2_hat|^2 w_r <= 1000 |psi_hat|^2")
    require(F(9, 32) < F(1, 2) and 2 - F(5, 32) > F(7, 4) and 2 + F(5, 32) < F(9, 4), "supports of b, d")
    require(F(7, 4) - F(1, 4) == F(3, 2) and F(9, 4) + F(1, 4) == F(5, 2), "separation in [3r/2, 5r/2]")
    require(2 * pi_hi * pi_hi < 20 and 20 ** 3 * 240 < 2 * 10 ** 6, "smoothing penalty < 2e6")

    # Exact rational integrals I_0, I_1, I_2 with B = 51 (using pi >= pi_lo for upper bound)
    b_cut = 51
    i0_num = F(b_cut) + F(b_cut ** 3, 3) + F(b_cut, 4) + F(b_cut ** 3, 2)
    i1_num = F(b_cut ** 2, 2) + F(b_cut ** 4, 4) + F(b_cut ** 2, 3) + F(b_cut ** 4, 1)
    i2_num = (
        F(b_cut) + F(2 * b_cut ** 3, 3) + F(b_cut ** 5, 5)
        + F(b_cut, 9) + F(2 * b_cut ** 3, 7) + F(b_cut ** 5, 5)
    )
    i0_hi = 4 * 10 ** 4
    i1_hi = 3 * 10 ** 6
    i2_hi = 5 * 10 ** 7
    require(i0_num / pi_lo < i0_hi, "I_0 < 4e4")
    require(i1_num / pi_lo < i1_hi, "I_1 < 3e6")
    require(i2_num / pi_lo < i2_hi, "I_2 < 5e7")

    # Clean upper bounds on v_b norms
    c_vinf = 10 ** 17
    require(240 * 4 * (i0_hi ** 3) < c_vinf, "C_vinf <= 10^17")
    c_vgrad = 10 ** 19
    require(240 * 4 * (i0_hi ** 2) * i1_hi < c_vgrad, "C_vgrad <= 10^19")
    c_fgrad = 2 * 10 ** 19
    require(4 * c_vinf + c_vgrad < c_fgrad, "C_fgrad <= 2e19")
    c_v2_sq = 2 * 10 ** 29
    require((240 ** 2) * 16 * (i2_hi ** 3) < c_v2_sq, "C_v2_sq <= 2e29")
    c_vg = 10 ** 9
    require(240 * 16 * (i0_hi ** 3) < c_vg ** 2, "C_vG <= 10^9")

    # 1D tail lemma checks
    require(4 * (F(23, 48) ** 2) > F(1, 2), "s_0 = 4 sin^2(1/(2r)) >= 1/(2 r^2)")
    require((2 + 24) // 2 == 13, "tau <= 4 tail constant 13")
    require(6 * 6 * 2 < 9 * 9, "6 sqrt(2) < 9")
    require(F(32, 15) < 4, "sqrt(2) * 4 / sqrt(15) < 2")
    require(F(513, 512) ** 5 < 16 ** 2, "(513/512)^{5/2} < 16")
    # For n >= 512: C(n, 4) = n(n-1)(n-2)(n-3)/24 >= (n^4/24) * (509/512)^3 > n^4/30.
    require(F(509, 512) ** 3 > F(24, 30), "C(n,4) > n^4/30 for n >= 512")
    require(512 ** 3 > 270 ** 2, "n^{3/2} > 270 for n >= 512 => 9 n^{5/2} < n^4/30 < 2^n")
    require(26 * 480 < 13000, "26 * 480 < 1.3e4")
    # Schur row sum on [-Lr, Lr]^2 x [-2^{k+1} L^4 r, 2^{k+1} L^4 r]:
    require(c_ss * 4 == 32000 and F(3, 4) * c_ss == 6000, "Schur 32000 and 6000")
    require(2 * 25 * 6000 == 3 * 10 ** 5, "2 * 25 * 6000 = 3e5")
    require(32000 + 6 * 10 ** 5 < 7 * 10 ** 5, "Schur row sum < 7e5 (k+1) L^3 X")
    require(F(1, 1) / (1 - F(3, 4)) ** 2 == 16, "sum_{k>=0} (k+1)(3/4)^k = 16")
    # r_1, r_2, r_3 combined: C_rb <= 10^17
    # sqrt(4000) < 64, sqrt(1000) < 32, sqrt(7e5 * 4) = sqrt(2.8e6) < 1700 (even with 16: sqrt(1.12e7) < 3400)
    require(4000 < 64 ** 2 and 1000 < 32 ** 2 and 7 * 10 ** 5 * 4 < 1700 ** 2, "r_1,r_2,r_3 sqrts")
    c_rb = 10 ** 17
    require((64 + 32 + 16 * 1700) * 13000 * i2_hi < c_rb, "C_rb <= 10^17")

    # J_* and Markov selection checks
    require(5 < 3 ** 2 and 3 * 3000 == 9000, "sqrt(5) < 3, 3*3000 = 9000")
    require(625 * pi_hi * pi_hi < 6250, "625 pi^2 < 6250 (evenness gives 4/(4 pi^2) = 1/pi^2)")
    require(192 * 6250 == 12 * 10 ** 5, "192 * 6250 = 1.2e6")
    # tau_0 = 4 r^2 sin^2(1/(4 M r)) >= 1/(8 M^2) since sin(u) >= u(1 - u^2/6) >= (5/6) u for u in [0,1]
    require(4 * F(25, 36) * F(1, 16) > F(1, 8), "tau_0 >= 1/(8 M^2)")
    require(8 < 9, "sqrt(tau_0) >= 1/(3 M)")
    require(9000 * 3 * 12 * 10 ** 5 < 4 * 10 ** 10, "gamma_tilde coeff < 4e10")
    require((1 - F(1, 24 * 128 * 128)) ** 2 > F(99, 100), "s(q) >= (99/100) q^2 for r >= 128")
    require(F(100, 99) * F(11, 10) == F(10, 9) and F(10, 9) < 2, "10/9 < 2")
    require(14 * 240 + 320 + 320 == 4000, "3360 + 320 + 320 = 4000")
    require(8 * 240 // 320 == 6 and (8 * 240) % 320 == 0, "8*240/320 = 6")
    require(7 * 4 * 10 ** 10 == 28 * 10 ** 10, "7 * 4e10 = 2.8e11")

    # Explicit dyadic D, L_0, M with alpha = 25/16
    d_exp = 48
    l0_exp = 47
    m_exp = 174
    d_val = 1 << d_exp
    l0_val = 1 << l0_exp
    m_val = 1 << m_exp
    require(d_val == 2 * l0_val, "D = 2 L_0")
    # D^{2 - 25/16} = D^{7/16} = 2^21 > 64 * 4000 * 4 = 1024000
    require((d_exp * 7) % 16 == 0 and (1 << (d_exp * 7 // 16)) > 64 * 4000 * 4, "D^{7/16} > 1024000")
    require((d_exp * 25) % 16 == 0, "D^{25/16} = 2^75 exact int")
    require(m_val >= 6 * (10 ** 23) * (l0_val ** 2), "M >= 6e23 * L_0^2")
    require(m_val >= d_val and m_val >= 64, "M >= max(D, 64)")

    # Explicit clean power-of-10 parameters in the slow-growth proof
    eta0 = Sci(1, -405)
    require(Sci(28 * 10 ** 10) * (Sci(m_val) ** 7) * eta0 * Sci(l0_val ** 2) <= Sci(320), "eta0 condition")

    big_l = Sci(1, 864)  # integer L = 10^864 >= 4
    # Need 2 * C_vG * C_rb / sqrt(L) <= eta0 / 2  <=>  (4 C_vG C_rb)^2 <= L * eta0^2
    require(Sci(4 * c_vg * c_rb) ** 2 <= big_l * (eta0 ** 2), "L tail condition")

    # A_plus <= 7e5 * L^3 * C_v2_sq / (N X)
    a_plus = Sci(7 * 10 ** 5 * c_v2_sq) * (big_l ** 3)
    zeta = Sci(1, -4290)
    # Need C_vG * (zeta * a_plus)^{1/4} <= eta0 / 2  <=>  (2 C_vG)^4 * zeta * a_plus <= eta0^4
    require((Sci(2 * c_vg) ** 4) * zeta * a_plus <= eta0 ** 4, "zeta condition")

    # h-pigeonhole smoothing constants
    c_0 = 10 ** 42
    require(2 * 27 * c_v * (c_vinf ** 2) < c_0, "C_0 <= 10^42")
    c_diff = 10 ** 24
    require(125 * c_v * 9 * (c_fgrad ** 2) < c_diff ** 2, "C_diff <= 10^24")
    c_sm = 2 * 10 ** 48
    # 2 * sqrt(C_0) * C_diff + C_diff^2; sqrt(C_0) = 10^21
    require(2 * (10 ** 21) * c_diff + c_diff ** 2 < c_sm, "C_sm <= 2e48")
    c_pen = 2 * 10 ** 6 * c_0  # = 2e48

    eta = Sci(1, -4340)  # = 1/(4 K) with integer K = 25 * 10^4338
    require(Sci(2 * (4 * c_0 + 2 * c_sm)) * eta <= zeta / 4, "eta condition")

    t_par = Sci(1, 30380)  # integer t >= 1
    require(Sci(2 * c_pen) / ((eta ** 6) * t_par) <= zeta / 4, "t condition")

    # Need 4 * C_vinf^2 * E_10 <= zeta / 2
    e10_cap = Sci(1, -4326)
    require(Sci(4 * (c_vinf ** 2)) * e10_cap <= zeta / 2, "E_10 cap condition")

    # K_t <= 10^81 * t^5 = 10^151981
    k_t = Sci(1, 81 + 5 * 30380)
    require(k_t.e == 151981, "K_t = 10^151981")

    # Four terms in E_10 <= 2 K_t * [ t K_t Omega_r + t^2 K_t * 729 C_V^2 eta_Q
    #                                + t^2 K_t * C_lin^3 K_t^4 / eta_Q^3 * delta_*
    #                                + 729 C_V * 10^156 t^11 sqrt(xi_r) ]
    # Note: 2 K_t * t K_t = 2 t K_t^2 = 2 * 10^{30380 + 303962} = 2 * 10^334342
    omega_cap = Sci(1, -338670)
    require(Sci(2) * t_par * (k_t ** 2) * omega_cap <= e10_cap / 4, "Omega_r cap")

    # Omega_r <= 100 C_V^2 kappa + 3e12 C_V^2 sigma + 3e12 C_V^{3/2} / (sigma^2 kappa^2) sqrt(xi_r)
    kappa = Sci(1, -338685)
    sigma = Sci(1, -338695)
    xi_cap = Sci(1, -3386904)  # even exponent so sqrt(xi_cap) = 10^{-1693452}
    sqrt_xi_cap = Sci(1, -1693452)
    require(sqrt_xi_cap ** 2 == xi_cap, "exact sqrt(xi_cap)")
    require(kappa <= Sci(F(1, 8)) and sigma <= Sci(1, -11), "kappa, sigma ranges")
    require(
        sci_add_upper(
            [
                Sci(100 * c_v ** 2) * kappa,
                Sci(3 * 10 ** 12 * c_v ** 2) * sigma,
                Sci(3 * 10 ** 12 * c_v_32) * sqrt_xi_cap / ((sigma ** 2) * (kappa ** 2)),
            ],
            omega_cap,
        ),
        "Omega_r <= omega_cap",
    )

    # Term 2 of E_10: 2 t^2 K_t^2 * 729 C_V^2 * eta_Q <= e10_cap / 4
    eta_q = Sci(1, -369065)
    require(eta_q <= Sci(1), "eta_Q <= 1")
    require(Sci(2 * 729 * c_v ** 2) * (t_par ** 2) * (k_t ** 2) * eta_q <= e10_cap / 4, "eta_Q condition")

    # delta_* (multiple of 4 exponent so delta_*^{1/4} is exact power of 10)
    # Need 3e35 * delta_*^{1/4} <= xi_cap = 10^{-3386904}  => delta_*^{1/4} <= 10^{-3386940}
    delta_star_q = Sci(1, -3386940)
    delta_star = delta_star_q ** 4  # 10^{-13547760}
    require(delta_star.e == -13547760, "delta_* = 10^{-13547760}")
    require(delta_star_q <= Sci(F(1, 2)), "rho_xi <= 1/2")
    require(Sci(3 * 10 ** 35) * delta_star_q <= xi_cap, "xi_r <= xi_cap")

    # Term 3 of E_10: 2 t^2 K_t^6 C_lin^3 / eta_Q^3 * delta_* <= e10_cap / 4
    require(
        Sci(2 * (c_lin ** 3)) * (t_par ** 2) * (k_t ** 6) * delta_star / (eta_q ** 3) <= e10_cap / 4,
        "E_10 term 3 (delta_*)",
    )

    # Term 4 of E_10: 2 K_t * 729 C_V * 10^156 * t^11 * sqrt(xi_cap) <= e10_cap / 4
    require(
        Sci(2 * 729 * c_v) * Sci(1, 156) * k_t * (t_par ** 11) * sqrt_xi_cap <= e10_cap / 4,
        "E_10 term 4 (erasure)",
    )

    # Check rho_1, rho_2 in (0, 1/2)
    rho1 = Sci(1) / (Sci(4 * c_lin) * t_par)
    rho2 = eta_q / (Sci(c_lin) * k_t)
    require(rho1 <= Sci(F(1, 2)) and rho2 <= Sci(F(1, 2)), "rho_1, rho_2 <= 1/2")

    # Dyadic threshold r_0 = 2^{11300000}
    # Check 2^{11300000} >= 10^{3390000} (since 11300000 = 113000 * 100, 30 * 113000 = 3390000)
    r0_exp = 11300000
    r0_lo, r0_hi = pow2_bounds_sci(r0_exp)
    require(r0_lo >= Sci(128), "r_0 >= 128")
    require(r0_lo >= Sci(720 * c_lin), "r_0 >= 720 C_lin")
    require(r0_lo * eta >= Sci(2), "eta * r_0 >= 2")
    require(r0_lo * sigma * kappa >= Sci(4), "sigma * kappa * r_0 >= 4")
    require(r0_lo * kappa >= Sci(3), "kappa * r_0 >= 3")
    require(r0_lo * rho1 >= Sci(2), "rho_1 * r_0 >= 2")
    require(r0_lo * rho2 >= Sci(2), "rho_2 * r_0 >= 2")
    require(r0_lo * delta_star_q >= Sci(2), "delta_*^{1/4} * r_0 >= 2")

    # --- Section 7.4: Propagation and Box Lemma (Proposition 7.6, Theorem 1.2) ---
    require(11 ** 3 == 1331, "11^3 = 1331")
    require(11 ** 24 < 10 ** 25, "11^24 < 10^25")
    require(c_ss * 100 // 1000 == 800, "G(U_m, u) <= 800 g_r")
    require(2 * (1600 ** 2) * (800 ** 2) < 10 ** 13, "1st Prop 5.2 E(b) < 10^13")
    require(10 ** 25 * 10 ** 13 == 10 ** 38, "10^25 * 10^13 = 10^38")
    require(c_ss * 900 // 1000 == 7200, "G(U_m, U_n) <= 7200 g_r")
    require((41 ** 3) * (7200 ** 2) < 4 * 10 ** 12, "near centers < 4e12")
    require(F(729 * 9, 16) < 411 and 411 * 13 < 6000, "far shells < 6000")
    require(4 * 10 ** 12 + 6000 < 5 * 10 ** 12, "total centers < 5e12")
    require(2 * (8 ** 4) // 8 == 1024 and (2 * (8 ** 4)) % 8 == 0, "2 * 8^4 / 8 = 1024")
    require(F(1024, 5 * 10 ** 12) > F(1, 10 ** 12), "1024 / 5e12 > 10^-12")
    require(F(125 * 9, 16) < 71 and 1 + 71 * 13 < 1000, "Case 2 shells < 1000")
    require(F(1024, 1000) > F(1, 100), "1024 / 1000 > 1/100")

    c_a = Sci(1, -28)
    c_1 = Sci(1, -38) * (c_a ** 4) * (delta_star ** 2)
    d_2alpha = Sci(1 << 150)  # D^{2 alpha} = (2^48)^{25/8} = 2^150
    require(d_exp * 25 // 8 == 150 and (d_exp * 25) % 8 == 0, "D^{2 alpha} = 2^150")

    c_d4_case0 = Sci(F(2, 1331)) * delta_star
    c_d4_case1 = (c_a ** 4) * (c_1 ** 2) / (Sci(1, 12) * d_2alpha)
    # Case 2: (D r_0)^{2 alpha} = 2^{150} * 2^{r0_exp * 25 / 8} (since 11300000 % 8 == 0).
    require(r0_exp % 8 == 0, "r0_exp divisible by 8")
    _, r0_2alpha_hi = pow2_bounds_sci(r0_exp * 25 // 8)
    c_d4_case2_lo = (c_a ** 8) / (Sci(100) * d_2alpha * r0_2alpha_hi)

    c_d4 = Sci(1, -54200000)
    require(c_d4 <= c_d4_case0, "c_D4 <= Case 0")
    require(c_d4 <= c_d4_case1, "c_D4 <= Case 1")
    require(c_d4 <= c_d4_case2_lo, "c_D4 <= Case 2")

    # eps_0 = 10^{-5} / (8000 M^2), eps' = eps_0 / 32000
    eps_0 = Sci(1, -5) / (Sci(c_ss) * (Sci(m_val) ** 2))
    eps_p = eps_0 / Sci(c_ss_real)
    # kappa_R^3 = c_d4 * eps_p^2; c_box <= kappa_R^2 * eps_p / 32000
    # Equivalently (32000 * c_box)^3 <= c_d4^2 * eps_p^7
    c_box = Sci(1, -36200000)
    require((Sci(c_ss_real) * c_box) ** 3 <= (c_d4 ** 2) * (eps_p ** 7), "c_box <= kappa_R^2 eps' / 32000")
    require(c_box <= eps_p and c_box <= Sci(1), "c_box <= min(eps', 1)")

    # --- Section 8: Quantitative stability -> final eps_sep ---
    require(2 * (F(201, 100) ** 3) < 17, "2 * 2.01^3 < 17")
    require(12 + F(1, 4) < 13 and 17 * 13 * 13 < 3000, "17 * 13^2 < 3000")
    require(F(1, 6000) ** 2 - 3000 * F(1, 6000) ** 3 == F(1, 72000000), "b = c/6000 choice")
    require(F(1, 72000000) > F(1, 10 ** 8), "1/7.2e7 > 10^-8")
    require(24 * 6 == 144 and 2 * 144 == 288, "144 and 288")
    # Check 288^4 < 2401^3 (since 288 < 343 = 7^3 => 288^{4/3} < 7^4 = 2401)
    require(288 < 7 ** 3 and 7 ** 4 == 2401, "288^{4/3} < 2401")
    # A - 4 > (60 / (2 * (175/4) * 288^{4/3})) * 10^{-56/3} * c_box^7
    # Check (240 / (350 * 2401))^3 * 10^{-56} > 10^{-69}  <=>  (240 / (350*2401))^3 * 10^13 > 1
    require((F(240, 350 * 2401) ** 3) * (10 ** 13) > 1, "A - 4 prefactor > 10^-23")
    # pi^2/12 - B > (pi^2 / (40 * 288^{4/3})) * 10^{-56/3} * c_box^7
    require(((pi_lo * pi_lo / (40 * 2401)) ** 3) * (10 ** 13) > 1, "pi^2/12 - B prefactor > 10^-23")
    # Also check x = (2/3) ln(288 / gamma) > 1 for gamma <= 10^-8: (288 * 10^8)^2 > e^3
    require((288 * 10 ** 8) ** 2 > consts["e3"][1], "x = (2/3) ln(288/gamma) > 1")

    eps_sep = Sci(1, -260000000)  # 10^{-2.6 * 10^8}
    require(eps_sep <= Sci(1, -23) * (c_box ** 7), "eps_sep <= 10^-23 * c_box^7")
    # Also verify cleaner headline 10^{-3 * 10^8}
    eps_headline = Sci(1, -300000000)
    require(eps_headline < eps_sep, "10^{-3*10^8} < 10^{-2.6*10^8}")

    print("[PASS] 5. Full explicit constant chain verified in exact arithmetic:")
    print(f"       D = 2^{d_exp}, L_0 = 2^{l0_exp}, M = 2^{m_exp}, alpha = 25/16")
    print(f"       eta_0 = 10^{eta0.e}, L = 10^{big_l.e}, zeta = 10^{zeta.e}, eta = 10^{eta.e}, t = 10^{t_par.e}")
    print(f"       K_t <= 10^{k_t.e}, E_10 <= 10^{e10_cap.e}, Omega_* = 10^{omega_cap.e}, xi_* = 10^{xi_cap.e}")
    print(f"       delta_* = 10^{delta_star.e}, r_0 = 2^{r0_exp}")
    print(f"       c_D4 = 10^{c_d4.e}, c_box = 10^{c_box.e}")
    print(f"       10^-23 * c_box^7 = 10^{-23 + 7 * c_box.e} >= 10^{eps_sep.e} > 10^{eps_headline.e}")


# ---------------------------------------------------------------------------
# 6. Negative controls
# ---------------------------------------------------------------------------

def verify_negative_controls(consts: dict[str, tuple[Fraction, Fraction]]) -> None:
    def expect_fail(fn, label: str) -> None:
        try:
            fn()
        except RuntimeError:
            return
        raise RuntimeError(f"NEGATIVE CONTROL DID NOT FAIL: {label}")

    expect_fail(lambda: require(False, "intentional"), "require(False)")
    expect_fail(lambda: require(Sci(1, -100000000) < Sci(1, -300000000), "bad sci"), "Sci ordering")
    expect_fail(lambda: require(Sci(Fraction(1001, 1000), 5) <= Sci(1, 5), "bad mantissa"), "Sci mantissa")
    expect_fail(lambda: require(sci_add_upper([Sci(Fraction(3, 5)), Sci(Fraction(3, 5))], Sci(1)), "bad sum"), "sci_add_upper")
    # Check that F_4(pi - d) is strictly negative for d = 3 pi / 4 (b = cot(3 pi/4) = -1,
    # y = pi/4 < pi/2), confirming why a <= 2 theta / pi is genuinely needed for j = 4:
    # pi F_4(pi/4) = (-1)(1 + 2/3) - (3 pi / 4)(2)(1) = -5/3 - 3 pi / 2 <= -5/3 - 3 pi_lo / 2 < 0.
    pi_lo, _ = consts["pi"]
    f4_pi_over_4_hi = Fraction(-5, 3) - Fraction(3, 2) * pi_lo
    expect_fail(lambda: require(f4_pi_over_4_hi >= 0, "F_4 at y=pi/4"), "F_4(pi/4) < 0")
    print("[PASS] 6. All 5 negative controls triggered as expected")


def main() -> int:
    consts = verify_constants_and_transcendentals()
    verify_kernel_identities()
    verify_four_colour_algebra()
    verify_finite_graph_identities()
    verify_constant_chain(consts)
    verify_negative_controls(consts)
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} exact checks).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
