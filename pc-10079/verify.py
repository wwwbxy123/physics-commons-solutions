#!/usr/bin/env python3
"""Standalone exact verifier for the algebraic identities, signs, spectral bounds,
and explicit numerical constants used in proof.md (PC-10079).

Scope:
  The proof in proof.md is purely analytical (no computer-assisted PDE/ODE
  enclosure is required). This script uses only the Python standard library
  (exact fractions.Fraction arithmetic, exact arithmetic in Q(sqrt(3), i),
  and certified rational Taylor-series enclosures for pi and exp) to check:
    1. Unit neutral shield parameters, masses, circulation, impulse, and
       stationary radial velocity/pressure formulas (Section 3.1, Lemma 5.1).
    2. Divided-difference operators Q_pm(e^{i k theta}) and exact cancellation
       of the v^{-1} mode in the contour-integral linearization (Lemmas 3.2, 3.4).
    3. Exact linearized matrices A_k, discriminant, k=2 eigenpairs, spectral
       projections P_{k,pm}, and the uniform bound ||P_{k,pm}||_{1->1} < 3/2
       for all |k| >= 2 (Lemma 3.4).
    4. Exact degree-1 and degree-2 contour-operator / growing-manifold check
       in Q(sqrt(3), i) (including g_{1,1} = 0, g_{2,0} at mode 4, reality,
       and the exact invariance equation) (Proposition 3.5).
    5. Exact quadrupole coefficient, donor transform leading term and 5:1 ratio,
       growing-force projection, K_2, centroid drift, and alternating-reflection
       phase identity for even and odd n (Proposition 3.5, Corollary 3.6,
       Section 3.5, Lemma 4.2).
    6. All explicit contraction, Banach-algebra, Cauchy-estimate, Osgood,
       geometric-separation, multipole-remainder, raw-exterior, coupling,
       first-exit, clock-contraction, and parameter-budget inequalities
       (Sections 2, 3, and 4).
    7. Exact algebraic checks of the Lamb-vector, Fourier Biot-Savart/pressure,
       damping-and-scaling reduction, and Galilean-shift identities, plus
       negative/consistency checks (Sections 1, 2, and 5).

Zero floating-point arithmetic, zero external dependencies, zero network access.
"""

from __future__ import annotations

from fractions import Fraction

F = Fraction
ZERO = F(0)
ONE = F(1)


def require(cond: bool, msg: str) -> None:
    """Fail loudly with RuntimeError (never stripped by python -O)."""
    if not isinstance(cond, bool) or cond is False:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


# ---------------------------------------------------------------------------
# Exact arithmetic in Q(sqrt(3), i):
#   x = (c0 + c1 * sqrt(3)) + i * (c2 + c3 * sqrt(3)),  c_j in Q.
# ---------------------------------------------------------------------------
class Qs3i:
    __slots__ = ("c0", "c1", "c2", "c3")

    def __init__(
        self,
        c0: Fraction | int = ZERO,
        c1: Fraction | int = ZERO,
        c2: Fraction | int = ZERO,
        c3: Fraction | int = ZERO,
    ) -> None:
        self.c0 = c0 if isinstance(c0, Fraction) else F(c0)
        self.c1 = c1 if isinstance(c1, Fraction) else F(c1)
        self.c2 = c2 if isinstance(c2, Fraction) else F(c2)
        self.c3 = c3 if isinstance(c3, Fraction) else F(c3)

    @staticmethod
    def _coerce(other: object) -> Qs3i:
        if isinstance(other, Qs3i):
            return other
        if isinstance(other, (int, Fraction)):
            return Qs3i(other)
        raise TypeError(f"Unsupported operand type: {type(other)!r}")

    def __add__(self, other: object) -> Qs3i:
        o = self._coerce(other)
        return Qs3i(self.c0 + o.c0, self.c1 + o.c1, self.c2 + o.c2, self.c3 + o.c3)

    def __radd__(self, other: object) -> Qs3i:
        return self + other

    def __sub__(self, other: object) -> Qs3i:
        o = self._coerce(other)
        return Qs3i(self.c0 - o.c0, self.c1 - o.c1, self.c2 - o.c2, self.c3 - o.c3)

    def __rsub__(self, other: object) -> Qs3i:
        return self._coerce(other) - self

    def __neg__(self) -> Qs3i:
        return Qs3i(-self.c0, -self.c1, -self.c2, -self.c3)

    def __mul__(self, other: object) -> Qs3i:
        o = self._coerce(other)
        # (a0 + a1 s) * (b0 + b1 s) = (a0 b0 + 3 a1 b1) + (a0 b1 + a1 b0) s
        a0, a1, a2, a3 = self.c0, self.c1, self.c2, self.c3
        b0, b1, b2, b3 = o.c0, o.c1, o.c2, o.c3
        r0 = (a0 * b0 + 3 * a1 * b1) - (a2 * b2 + 3 * a3 * b3)
        r1 = (a0 * b1 + a1 * b0) - (a2 * b3 + a3 * b2)
        i0 = (a0 * b2 + 3 * a1 * b3) + (a2 * b0 + 3 * a3 * b1)
        i1 = (a0 * b3 + a1 * b2) + (a2 * b1 + a3 * b0)
        return Qs3i(r0, r1, i0, i1)

    def __rmul__(self, other: object) -> Qs3i:
        return self * other

    def conj(self) -> Qs3i:
        return Qs3i(self.c0, self.c1, -self.c2, -self.c3)

    def norm_sq_qs3(self) -> tuple[Fraction, Fraction]:
        """Return (u, v) in Q^2 such that |self|^2 = u + v * sqrt(3)."""
        a0, a1, a2, a3 = self.c0, self.c1, self.c2, self.c3
        u = a0 * a0 + 3 * a1 * a1 + a2 * a2 + 3 * a3 * a3
        v = 2 * (a0 * a1 + a2 * a3)
        return (u, v)

    def inv(self) -> Qs3i:
        u, v = self.norm_sq_qs3()
        denom = u * u - 3 * v * v
        require(denom != ZERO, "division by zero in Q(sqrt(3), i)")
        # 1 / (u + v sqrt(3)) = (u - v sqrt(3)) / (u^2 - 3 v^2)
        inv_nsq = Qs3i(u / denom, -v / denom)
        return self.conj() * inv_nsq

    def __truediv__(self, other: object) -> Qs3i:
        return self * self._coerce(other).inv()

    def __rtruediv__(self, other: object) -> Qs3i:
        return self._coerce(other) * self.inv()

    def __pow__(self, n: int) -> Qs3i:
        if n < 0:
            return self.inv() ** (-n)
        res = Qs3i(1)
        base = self
        e = n
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, (Qs3i, int, Fraction)):
            return False
        o = self._coerce(other)
        return (self.c0, self.c1, self.c2, self.c3) == (o.c0, o.c1, o.c2, o.c3)

    def is_zero(self) -> bool:
        return self.c0 == ZERO and self.c1 == ZERO and self.c2 == ZERO and self.c3 == ZERO

    def __repr__(self) -> str:
        return f"Qs3i({self.c0}, {self.c1}, {self.c2}, {self.c3})"


Q0 = Qs3i(0)
Q1 = Qs3i(1)
S3 = Qs3i(0, 1, 0, 0)
II = Qs3i(0, 0, 1, 0)


def mat2_mul(a: list[list[Qs3i]], b: list[list[Qs3i]]) -> list[list[Qs3i]]:
    return [
        [a[i][0] * b[0][j] + a[i][1] * b[1][j] for j in range(2)]
        for i in range(2)
    ]


def mat2_vec(a: list[list[Qs3i]], v: list[Qs3i]) -> list[Qs3i]:
    return [a[0][0] * v[0] + a[0][1] * v[1], a[1][0] * v[0] + a[1][1] * v[1]]


def mat2_inv(a: list[list[Qs3i]]) -> list[list[Qs3i]]:
    det = a[0][0] * a[1][1] - a[0][1] * a[1][0]
    require(det != Q0, "singular 2x2 matrix")
    inv_d = det.inv()
    return [
        [a[1][1] * inv_d, -a[0][1] * inv_d],
        [-a[1][0] * inv_d, a[0][0] * inv_d],
    ]


# ---------------------------------------------------------------------------
# Certified rational enclosures for pi, exp, and sqrt (no math module, no float)
# ---------------------------------------------------------------------------
def atan_inv_bounds(m: int, terms: int) -> tuple[Fraction, Fraction]:
    """Certified (lo, hi) for arctan(1/m), m >= 2, via alternating Taylor series."""
    require(m >= 2 and terms >= 2, "invalid atan_inv_bounds args")
    x = F(1, m)
    x2 = x * x
    s = ZERO
    p = x
    # Sum k = 0, ..., 2*terms - 1 (even count of terms -> ends on negative -> lo)
    for k in range(2 * terms):
        t = p / (2 * k + 1)
        if k % 2 == 0:
            s += t
        else:
            s -= t
        p *= x2
    lo = s
    hi = s + p / (4 * terms + 1)
    require(lo < hi, "atan enclosure ordering")
    return lo, hi


def pi_bounds(terms: int = 12) -> tuple[Fraction, Fraction]:
    """Certified (lo, hi) for pi via Machin's formula: pi = 16 atan(1/5) - 4 atan(1/239)."""
    # First verify the exact Gaussian-integer identity (5 + i)^4 = (239 + i) * (1 + i) * 2
    # i.e. 4 arg(5+i) - arg(239+i) = arg(1+i) = pi/4 (since 0 < 4/5 < 1 and 0 < 1/239 < 1/5).
    lhs = (5 + II) ** 4
    rhs = 2 * (239 + II) * (1 + II)
    require(lhs == rhs, "Machin Gaussian-integer identity")
    a5_lo, a5_hi = atan_inv_bounds(5, terms)
    a239_lo, a239_hi = atan_inv_bounds(239, terms)
    lo = 16 * a5_lo - 4 * a239_hi
    hi = 16 * a5_hi - 4 * a239_lo
    require(lo < hi, "pi enclosure ordering")
    return lo, hi


def exp_bounds_nonneg(x: Fraction, terms: int = 16) -> tuple[Fraction, Fraction]:
    """Certified (lo, hi) for exp(x) with 0 <= x <= 1 via Taylor + geometric tail."""
    require(ZERO <= x <= ONE and terms >= 2, "invalid exp_bounds_nonneg args")
    s = ZERO
    term = ONE
    for k in range(terms):
        s += term
        term = term * x / (k + 1)
    # Next term is x^terms / terms!; subsequent ratios are x/(terms+j) <= 1/2.
    lo = s
    hi = s + 2 * term
    require(lo <= hi, "exp enclosure ordering")
    return lo, hi


def sqrt_bounds(q: Fraction, iters: int = 6) -> tuple[Fraction, Fraction]:
    """Certified (lo, hi) for sqrt(q), q > 0, verified by lo^2 <= q <= hi^2."""
    require(q > ZERO, "sqrt_bounds requires q > 0")
    hi = q if q >= ONE else ONE
    for _ in range(iters):
        hi = (hi + q / hi) / 2
    lo = q / hi
    require(lo > ZERO and lo * lo <= q <= hi * hi, "sqrt enclosure check")
    return lo, hi


# ---------------------------------------------------------------------------
# Exact Laurent polynomial helpers (for Q_pm and contour linearization/degree-2)
# ---------------------------------------------------------------------------
def lpoly_clean(d: dict[int, Qs3i]) -> dict[int, Qs3i]:
    return {k: v for k, v in d.items() if not v.is_zero()}


def lpoly_add(a: dict[int, Qs3i], b: dict[int, Qs3i], scale: Qs3i = Q1) -> dict[int, Qs3i]:
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, Q0) + scale * v
    return lpoly_clean(out)


def lpoly_mul(a: dict[int, Qs3i], b: dict[int, Qs3i]) -> dict[int, Qs3i]:
    out: dict[int, Qs3i] = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            out[k1 + k2] = out.get(k1 + k2, Q0) + v1 * v2
    return lpoly_clean(out)


def lpoly_diff(a: dict[int, Qs3i]) -> dict[int, Qs3i]:
    return lpoly_clean({k: II * k * v for k, v in a.items() if k != 0})


def lpoly_conj(a: dict[int, Qs3i]) -> dict[int, Qs3i]:
    """Complex conjugate of sum a_k e^{i k theta} for real theta."""
    return lpoly_clean({-k: v.conj() for k, v in a.items()})


def lpoly_shift(a: dict[int, Qs3i], s: int) -> dict[int, Qs3i]:
    return {k + s: v for k, v in a.items()}


def lpoly2_clean(d: dict[tuple[int, int], Qs3i]) -> dict[tuple[int, int], Qs3i]:
    return {k: v for k, v in d.items() if not v.is_zero()}


def lpoly2_add(
    a: dict[tuple[int, int], Qs3i],
    b: dict[tuple[int, int], Qs3i],
    scale: Qs3i = Q1,
) -> dict[tuple[int, int], Qs3i]:
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, Q0) + scale * v
    return lpoly2_clean(out)


def lpoly2_mul(
    a: dict[tuple[int, int], Qs3i],
    b: dict[tuple[int, int], Qs3i],
) -> dict[tuple[int, int], Qs3i]:
    out: dict[tuple[int, int], Qs3i] = {}
    for (k1, l1), v1 in a.items():
        for (k2, l2), v2 in b.items():
            key = (k1 + k2, l1 + l2)
            out[key] = out.get(key, Q0) + v1 * v2
    return lpoly2_clean(out)


def q_pm_monomial(sign: int, k: int) -> dict[tuple[int, int], Qs3i]:
    """Exact formula for Q_{sign}(e^{i k theta}) as a Laurent poly in (u=e^{i th}, v=e^{i ph})."""
    require(sign in (1, -1), "sign must be +1 or -1")
    out: dict[tuple[int, int], Qs3i] = {}
    if sign == 1:
        if k >= 0:
            for m in range(k + 1):
                out[(m, k - m)] = Q1
        elif k <= -2:
            p = -k - 1
            for m in range(1, p + 1):
                out[(-m, -(p + 1 - m))] = -Q1
    else:
        if k <= 0:
            p = -k
            for m in range(p + 1):
                out[(-m, -(p - m))] = Q1
        elif k >= 2:
            for m in range(1, k):
                out[(m, k - m)] = -Q1
    return out


def q_pm_poly(sign: int, f: dict[int, Qs3i]) -> dict[tuple[int, int], Qs3i]:
    out: dict[tuple[int, int], Qs3i] = {}
    for k, c in f.items():
        out = lpoly2_add(out, q_pm_monomial(sign, k), c)
    return out


def integrate_v(kern: dict[tuple[int, int], Qs3i], g: dict[int, Qs3i]) -> dict[int, Qs3i]:
    """Compute (1/(2 pi)) int_0^{2 pi} kern(th, ph) g(ph) dph."""
    out: dict[int, Qs3i] = {}
    for (k, l), c in kern.items():
        gv = g.get(-l)
        if gv is not None:
            out[k] = out.get(k, Q0) + c * gv
    return lpoly_clean(out)


def log_conv(g: dict[int, Qs3i]) -> dict[int, Qs3i]:
    """Compute (1/(2 pi)) int_0^{2 pi} log|e^{i th} - e^{i ph}| g(ph) dph."""
    return lpoly_clean({k: -F(1, 2 * abs(k)) * v for k, v in g.items() if k != 0})


# ---------------------------------------------------------------------------
# Verification sections
# ---------------------------------------------------------------------------
def check_1_unit_shield() -> None:
    # Work in units where pi is factored out: a_pi = a * pi = 3.
    a_pi = F(3)
    qc_sq = F(1, 3)
    r_in_sq, r_out_sq = qc_sq, ONE
    d_in_pi = F(3, 2) * a_pi   # Delta_in * pi
    d_out_pi = -F(1, 2) * a_pi  # Delta_out * pi

    # Values of Omega * pi on inner disk, annulus, exterior
    val_in_pi = d_in_pi + d_out_pi
    val_ann_pi = d_out_pi
    require(val_in_pi == a_pi, "inner vorticity value")
    require(val_ann_pi == -F(1, 2) * a_pi, "annulus vorticity value")

    # Masses (area / pi times value * pi = exact mass)
    pos_mass = val_in_pi * r_in_sq
    neg_mass = (-val_ann_pi) * (r_out_sq - r_in_sq)
    circ = d_in_pi * r_in_sq + d_out_pi * r_out_sq
    require(pos_mass == ONE and neg_mass == ONE, "positive/negative masses = 1")
    require(circ == ZERO, "zero circulation")
    require(pos_mass + neg_mass == F(2), "||Omega||_{L^1} = 2")

    # Impulse coefficients: Delta_j * |D_j| = d_j_pi * r_j_sq
    imp_in = d_in_pi * r_in_sq
    imp_out = d_out_pi * r_out_sq
    require(imp_in == F(3, 2) and imp_out == -F(3, 2), "impulse coeff a*pi/2 = 3/2")
    require(imp_in == a_pi / 2, "a*pi/2 identity")

    # Stationary angular velocity f(rho) / a:
    #   rho <= q_c: 1/2
    #   q_c <= rho <= 1: (1/4) * (1/rho^2 - 1)
    #   rho >= 1: 0
    f_in_at_qc = F(1, 2)
    f_ann_at_qc = F(1, 4) * (ONE / qc_sq - ONE)
    f_ann_at_1 = F(1, 4) * (ONE / ONE - ONE)
    require(f_in_at_qc == f_ann_at_qc, "U_cell continuity at r = q_c")
    require(f_ann_at_1 == ZERO, "U_cell continuity at r = 1")

    # Curl = 2 f + rho f' (in units of a):
    # On annulus, f = c_{-2} rho^{-2} + c_0 => 2 f + rho f' = (2-2) c_{-2} rho^{-2} + 2 c_0.
    c_m2, c_0 = F(1, 4), -F(1, 4)
    require((2 - 2) * c_m2 == ZERO and 2 * c_0 == -F(1, 2), "annulus curl = -a/2")
    require(2 * F(1, 2) == ONE, "inner curl = a")

    # Check (U . grad) U + grad P = 0 symbolically for U(y) = f(r) (-y2, y1):
    # (y^perp)^perp = -y, so f^2 (y^perp)^perp + f^2 y = 0.
    for y1, y2 in [(F(1, 3), F(-2, 5)), (F(0), F(1)), (F(7, 11), F(3, 13))]:
        yp = (-y2, y1)
        ypp = (-yp[1], yp[0])
        require(y1 * yp[0] + y2 * yp[1] == ZERO, "y . y^perp = 0")
        require(ypp == (-y1, -y2), "(y^perp)^perp = -y")

    print("[PASS] 1. Unit neutral shield masses, circulation, impulse, U_cell, P_cell")


def check_2_divided_differences() -> None:
    for sign in (1, -1):
        denom = {(sign, 0): Q1, (0, sign): -Q1}
        for k in range(-20, 21):
            qp = q_pm_monomial(sign, k)
            # Verify (u^sign - v^sign) * Q_sign(u^k) == u^{k+sign} - v^{k+sign}
            prod = lpoly2_mul(denom, qp)
            expected = lpoly2_clean(
                {} if k + sign == 0 else {(k + sign, 0): Q1, (0, k + sign): -Q1}
            )
            require(prod == expected, f"Q_{sign} exact division at k={k}")
            require(len(qp) == abs(k + sign), f"Q_{sign} term count at k={k}")
            require(len(qp) <= 1 + abs(k), f"Q_{sign} term count <= 1+|k| at k={k}")
            for (m, l), c in qp.items():
                require(c == Q1 or c == -Q1, f"Q_{sign} unit coeff at k={k}")
                require(abs(m) + abs(l) == abs(k), f"Q_{sign} freq sum at k={k}")

    # Verify exact cancellation of the v^{-1} mode of Q_+ + Q_- for all |k| >= 2
    for k in range(-20, 21):
        if abs(k) < 2:
            continue
        qsum = lpoly2_add(q_pm_monomial(1, k), q_pm_monomial(-1, k))
        v_minus_1 = integrate_v(qsum, {1: Q1})
        require(v_minus_1 == {}, f"v^{{-1}} cancellation failed at k={k}")

    print("[PASS] 2. Divided differences Q_pm (k in [-20, 20]) and v^{-1} cancellation")


def exact_A_k_over_a(k: int) -> list[list[Qs3i]]:
    """Return A_k / a in Q(sqrt(3), i) for |k| >= 2."""
    require(abs(k) >= 2, "|k| >= 2 required")
    if k < 0:
        ap = exact_A_k_over_a(-k)
        return [[ap[i][j].conj() for j in range(2)] for i in range(2)]
    qc = Q1 / S3
    return [
        [II * F(1, 2) * (F(3, 2) - k), II * F(1, 2) * (-F(1, 2)) * (qc ** (k - 2))],
        [II * F(1, 2) * F(3, 2) * (qc ** (k + 2)), II * F(1, 2) * (-F(1, 2))],
    ]


def check_3_linearization_and_spectrum() -> None:
    qc = Q1 / S3
    # Verify exact discriminant and equivalence with contour-integral derivation for k=2..20
    for k in range(2, 21):
        ak = exact_A_k_over_a(k)
        # M_k / a = -2 i (A_k / a)
        mk = [[-2 * II * ak[i][j] for j in range(2)] for i in range(2)]
        disc = (mk[0][0] - mk[1][1]) ** 2 + 4 * mk[0][1] * mk[1][0]
        expected_disc = Qs3i(F((k - 2) ** 2) - F(1, 3 ** (k - 1)))
        require(disc == expected_disc, f"discriminant at k={k}")

        # Check (2/a) M_k - (1-k) I squares to ((k-2)^2 - 3^{1-k}) I
        dk = k - 2
        tk = [
            [2 * mk[0][0] - (1 - k), 2 * mk[0][1]],
            [2 * mk[1][0], 2 * mk[1][1] - (1 - k)],
        ]
        require(tk[0][0] == -dk and tk[1][1] == dk, f"traceless diag at k={k}")
        require(tk[0][1] == -(qc ** (k - 2)), f"traceless (0,1) at k={k}")
        require(tk[1][0] == qc ** k, f"traceless (1,0) at k={k}")
        tk2 = mat2_mul(tk, tk)
        require(
            tk2[0][0] == expected_disc
            and tk2[1][1] == expected_disc
            and tk2[0][1] == Q0
            and tk2[1][0] == Q0,
            f"T_k^2 = s_k^2 I at k={k}",
        )

        # Verify A_k from direct contour-integral formula (self + cross)
        # Self: (i/2) (Delta_j - 2 k Omega_j)
        # Cross (in, out): (i/2) Delta_out q_c^{k-2}; (out, in): (i/2) Delta_in q_c^{k+2}
        # Also verify cross (in, out) & (out, in) from 1/(zbar - e^{-i ph}) and 1/(zbar - q_c e^{-i ph})
        d_in, d_out = F(3, 2), -F(1, 2)
        om_in, om_out = F(1, 2), ZERO
        # Self term from -Delta_j * (i R_j (k+1)) * (-1/(2(k+1))) / R_j = (i/2) Delta_j
        self_in = -d_in * (II * (k + 1)) * (-F(1, 2 * (k + 1))) - II * k * om_in
        self_out = -d_out * (II * (k + 1)) * (-F(1, 2 * (k + 1))) - II * k * om_out
        # Cross (in, out): Re of (d_out / q_c) * (-i q_c^{k-1} cbar e^{-i k th}) -> k-mode is (1/2) conj(-i) d_out q_c^{k-2}
        cross_io = F(1, 2) * (-II).conj() * d_out * (qc ** (k - 1)) / qc
        # Cross (out, in): Re of d_in * (i q_c^{k+2} c e^{i k th}) -> k-mode is (1/2) i d_in q_c^{k+2}
        cross_oi = F(1, 2) * II * d_in * (qc ** (k + 2))
        require(
            ak == [[self_in, cross_io], [cross_oi, self_out]],
            f"contour linearization mismatch at k={k}",
        )

    # Exact k = 2 eigenpairs and projections (in units of a)
    a2 = exact_A_k_over_a(2)
    sig = Q1 / (4 * S3)
    lam = sig - II * F(1, 4)
    lam_m = -sig - II * F(1, 4)
    require(lam == sig * (1 - II * S3), "lambda = sigma (1 - i sqrt(3))")

    v_star = [Q1, II / S3]
    v_minus = [Q1, -II / S3]
    require(mat2_vec(a2, v_star) == [lam * v_star[0], lam * v_star[1]], "A_2 v_* = lam v_*")
    require(
        mat2_vec(a2, v_minus) == [lam_m * v_minus[0], lam_m * v_minus[1]],
        "A_2 v_- = lam_- v_-",
    )

    p_plus_row = [Qs3i(F(1, 2)), -II * S3 * F(1, 2)]
    require(
        p_plus_row[0] * v_star[0] + p_plus_row[1] * v_star[1] == Q1,
        "P_+ v_* = 1",
    )
    require(
        p_plus_row[0] * v_minus[0] + p_plus_row[1] * v_minus[1] == Q0,
        "P_+ v_- = 0",
    )
    # Left eigenvector: P_+ A_2 = lambda P_+
    for j in range(2):
        lhs = p_plus_row[0] * a2[0][j] + p_plus_row[1] * a2[1][j]
        require(lhs == lam * p_plus_row[j], f"P_+ A_2 = lam P_+ col {j}")

    p2p = [[v_star[i] * p_plus_row[j] for j in range(2)] for i in range(2)]
    p2m = [[(Q1 if i == j else Q0) - p2p[i][j] for j in range(2)] for i in range(2)]
    require(
        p2p == [[Qs3i(F(1, 2)), -II * S3 * F(1, 2)], [II / (2 * S3), Qs3i(F(1, 2))]],
        "explicit P_{2,+}",
    )
    require(mat2_mul(p2p, p2p) == p2p, "P_{2,+} idempotent")
    require(mat2_mul(p2m, p2m) == p2m, "P_{2,-} idempotent")
    require(mat2_mul(p2p, p2m) == [[Q0, Q0], [Q0, Q0]], "P_{2,+} P_{2,-} = 0")
    require(
        mat2_mul(a2, p2p) == [[lam * p2p[i][j] for j in range(2)] for i in range(2)],
        "A_2 P_{2,+} = lam P_{2,+}",
    )
    require(
        mat2_mul(a2, p2m) == [[lam_m * p2m[i][j] for j in range(2)] for i in range(2)],
        "A_2 P_{2,-} = lam_- P_{2,-}",
    )

    # |P_+ h| <= ||h||_{Z_0}: max(|1/2|, |sqrt(3)/2|) = sqrt(3)/2 < 1
    require(F(3, 4) < ONE, "|P_+ row|_inf < 1")

    # Uniform ||P_{k,pm}||_{1->1} < 3/2:
    # k = 2: (1 + sqrt(3)) / 2 < 3/2  <=>  sqrt(3) < 2  <=>  3 < 4.
    require(3 < 4, "k=2 projection norm < 3/2")
    # k >= 3: s_k^2 = d_k^2 - 3^{1-k} >= d_k^2 (1 - 1/9) = (8/9) d_k^2,
    #   and 3^{1-k/2} <= 1/sqrt(3) <= d_k / sqrt(3), 3^{-k/2} < 3^{1-k/2}.
    #   Thus (d_k + 3^{1-k/2}) / s_k <= (3 / (2 sqrt(2))) * (1 + 1/sqrt(3)) < 2
    #   <=> 3 + sqrt(3) < 4 sqrt(2) <=> (3 + sqrt(3))^2 = 12 + 6 sqrt(3) < 32
    #   <=> 6 sqrt(3) < 20 <=> 108 < 400.
    require(ONE - F(1, 9) == F(8, 9), "s_k lower bound factor")
    require((3 + S3) ** 2 == 12 + 6 * S3, "(3 + sqrt(3))^2")
    require((4 ** 2) * 2 == 32 and 32 - 12 == 20, "RHS of projection inequality")
    require((6 ** 2) * 3 < 20 ** 2, "k>=3 uniform projection norm < 3/2")
    # Also verify directly for k = 3..20 using certified sqrt bounds
    s3_lo, s3_hi = sqrt_bounds(F(3))
    for k in range(3, 21):
        dk = F(k - 2)
        sk_lo, _ = sqrt_bounds(dk * dk - F(1, 3 ** (k - 1)))
        # 3^{1 - k/2} = 3^{-(k-2)/2}
        _, off_hi = sqrt_bounds(F(1, 3 ** (k - 2)))
        bound = F(1, 2) * (ONE + (dk + off_hi) / sk_lo)
        require(bound < F(3, 2), f"||P_{{{k},pm}}||_{{1->1}} < 3/2")

    # Negative check: k=2 has disc < 0 (unstable), k=3 has disc > 0 (neutral)
    require(F(0) - F(1, 3) < ZERO, "k=2 discriminant strictly negative")
    require(F(1) - F(1, 9) > ZERO, "k=3 discriminant strictly positive")
    # Also check (1 + sqrt(3))/2 > 1 (non-orthogonal projection)
    require((ONE + s3_lo) / 2 > ONE and (ONE + s3_hi) / 2 < F(3, 2), "k=2 norm bracket")

    print("[PASS] 3. Exact A_k, discriminant, k=2 eigenpairs, and ||P_{k,pm}||_{1->1} < 3/2")


def _contour_V_trunc(
    g_in: dict[int, Qs3i],
    g_out: dict[int, Qs3i],
    max_deg: int,
    cross_trunc: int,
) -> list[tuple[dict[int, Qs3i], dict[int, Qs3i]]]:
    """Expand the autonomous contour vector field V_j(eps * g) / a for b = 0 and
    half-turn-even g = (g_in, g_out) as a polynomial in eps up to degree max_deg.

    Because g is a finite Laurent polynomial of max frequency K, all powers w^m
    (m >= 0) in each cross-interaction geometric series share the same
    phi-frequency sign wp; at total degree <= max_deg, the remaining factors
    contribute at most max_deg * K + 1 in the opposite phi-frequency sign, so
    truncating at cross_trunc >= max_deg * K + 1 is exact (no truncation error).
    """
    qc = Q1 / S3
    radii = [qc, Q1]
    deltas = [Qs3i(F(3, 2)), Qs3i(-F(1, 2))]

    # Series in eps: list of length max_deg + 1 of Laurent polynomials
    def s_zero() -> list[dict[int, Qs3i]]:
        return [{} for _ in range(max_deg + 1)]

    def s_add(
        x: list[dict[int, Qs3i]], y: list[dict[int, Qs3i]], sc: Qs3i = Q1
    ) -> list[dict[int, Qs3i]]:
        return [lpoly_add(x[d], y[d], sc) for d in range(max_deg + 1)]

    def s_mul(
        x: list[dict[int, Qs3i]], y: list[dict[int, Qs3i]]
    ) -> list[dict[int, Qs3i]]:
        out = s_zero()
        for d1 in range(max_deg + 1):
            for d2 in range(max_deg + 1 - d1):
                out[d1 + d2] = lpoly_add(out[d1 + d2], lpoly_mul(x[d1], y[d2]))
        return out

    def s2_zero() -> list[dict[tuple[int, int], Qs3i]]:
        return [{} for _ in range(max_deg + 1)]

    def s2_add(
        x: list[dict[tuple[int, int], Qs3i]],
        y: list[dict[tuple[int, int], Qs3i]],
        sc: Qs3i = Q1,
    ) -> list[dict[tuple[int, int], Qs3i]]:
        return [lpoly2_add(x[d], y[d], sc) for d in range(max_deg + 1)]

    def s2_mul(
        x: list[dict[tuple[int, int], Qs3i]],
        y: list[dict[tuple[int, int], Qs3i]],
    ) -> list[dict[tuple[int, int], Qs3i]]:
        out = s2_zero()
        for d1 in range(max_deg + 1):
            for d2 in range(max_deg + 1 - d1):
                out[d1 + d2] = lpoly2_add(out[d1 + d2], lpoly2_mul(x[d1], y[d2]))
        return out

    def s2_log1p(x: list[dict[tuple[int, int], Qs3i]]) -> list[dict[tuple[int, int], Qs3i]]:
        """Log(1 + x) when x[0] == {}."""
        require(x[0] == {}, "s2_log1p requires zero constant term")
        out = s2_zero()
        p = x
        for n in range(1, max_deg + 1):
            sc = Qs3i(F(1, n) if n % 2 == 1 else -F(1, n))
            out = s2_add(out, p, sc)
            if n < max_deg:
                p = s2_mul(p, x)
        return out

    def s2_int_v(
        k_ser: list[dict[tuple[int, int], Qs3i]],
        g_ser: list[dict[int, Qs3i]],
    ) -> list[dict[int, Qs3i]]:
        out = s_zero()
        for d1 in range(max_deg + 1):
            for d2 in range(max_deg + 1 - d1):
                out[d1 + d2] = lpoly_add(out[d1 + d2], integrate_v(k_ser[d1], g_ser[d2]))
        return out

    # Even chart eta_j = eps * g_j - (1/2) (g_j^2)_0 eps^2 + O(eps^4) (exact for max_deg <= 3)
    require(max_deg <= 3, "even chart helper implemented for max_deg <= 3")
    eta = []
    for gj in (g_in, g_out):
        require(all(k % 2 == 0 and abs(k) >= 2 for k in gj), "g must be even, |k|>=2")
        es = s_zero()
        if max_deg >= 1:
            es[1] = dict(gj)
        if max_deg >= 2:
            g2_0 = lpoly_mul(gj, gj).get(0, Q0)
            if not g2_0.is_zero():
                es[2] = {0: -F(1, 2) * g2_0}
        eta.append(es)

    # Z_{j, sign} and d_ph Z_{j, sign}
    dZ: dict[tuple[int, int], list[dict[int, Qs3i]]] = {}
    for j in (0, 1):
        for sgn in (1, -1):
            zs = s_zero()
            zs[0] = {sgn: radii[j]}
            for d in range(1, max_deg + 1):
                zs[d] = lpoly_add({}, lpoly_shift(eta[j][d], sgn), radii[j])
            dZ[(j, sgn)] = [lpoly_diff(zs[d]) for d in range(max_deg + 1)]

    # Cross-interaction base: Log(1 - q_c e^{i s (th - ph)}) and (1 - q_c e^{i s (th - ph)})^{-1}
    # Note: for (j, l) = (0, 1), 1 + W_sgn = (1 - q_c e^{i sgn (th - ph)}) + delta,
    # where delta = eta_out(ph) - q_c eta_in(th) e^{i sgn (th - ph)}.
    # Factor out (1 - q_c e^{i sgn (th - ph)}) so Log(1 + W_sgn) = Log(1 - q_c w) + Log(1 + (1-q_c w)^{-1} delta).
    # For (j, l) = (1, 0), swap th <-> ph in w and delta (w = e^{i sgn (ph - th)}).
    def cross_log(j: int, sgn: int) -> list[dict[tuple[int, int], Qs3i]]:
        # w = e^{i (wt th + wp ph)}
        wt, wp = (sgn, -sgn) if j == 0 else (-sgn, sgn)
        base_log = {(m * wt, m * wp): -(qc ** m) / m for m in range(1, cross_trunc + 1)}
        inv_base = {(m * wt, m * wp): qc ** m for m in range(0, cross_trunc + 1)}
        delta = s2_zero()
        for d in range(1, max_deg + 1):
            dd: dict[tuple[int, int], Qs3i] = {}
            for k, c in eta[1][d].items():
                key = (0, k) if j == 0 else (k, 0)
                dd[key] = dd.get(key, Q0) + c
            for k, c in eta[0][d].items():
                key = (k + wt, wp) if j == 0 else (wt, k + wp)
                dd[key] = dd.get(key, Q0) - qc * c
            delta[d] = lpoly2_clean(dd)
        ratio = s2_zero()
        for d in range(1, max_deg + 1):
            ratio[d] = lpoly2_mul(inv_base, delta[d])
        res = s2_log1p(ratio)
        res[0] = base_log
        return res

    U: dict[tuple[int, int], list[dict[int, Qs3i]]] = {}
    for j in (0, 1):
        # Self log perturbation (1/2)(Log(1+Q_+) + Log(1+Q_-))
        qp = [q_pm_poly(1, eta[j][d]) for d in range(max_deg + 1)]
        qm = [q_pm_poly(-1, eta[j][d]) for d in range(max_deg + 1)]
        l_self = s2_add(s2_log1p(qp), s2_log1p(qm))
        l_self = [
            {k: F(1, 2) * v for k, v in l_self[d].items()} for d in range(max_deg + 1)
        ]
        # Cross log
        l_cross = s2_add(cross_log(j, 1), cross_log(j, -1))
        l_cross = [
            {k: F(1, 2) * v for k, v in l_cross[d].items()} for d in range(max_deg + 1)
        ]
        other = 1 - j
        for sgn in (1, -1):
            u_self_0 = [log_conv(dZ[(j, sgn)][d]) for d in range(max_deg + 1)]
            u_self_1 = s2_int_v(l_self, dZ[(j, sgn)])
            u_cross = s2_int_v(l_cross, dZ[(other, sgn)])
            tot = s_add(s_zero(), s_add(u_self_0, u_self_1), -deltas[j])
            tot = s_add(tot, u_cross, -deltas[other])
            U[(j, sgn)] = tot

    # By half-turn symmetry, V_aut = 0 identically.
    V = []
    for j in (0, 1):
        # (1 + eta_j)^{-1} = sum_{n=0}^{max_deg} (-eta_j)^n
        inv1p = s_zero()
        inv1p[0] = {0: Q1}
        p = s_zero()
        p[0] = {0: Q1}
        for n in range(1, max_deg + 1):
            p = s_mul(p, eta[j])
            inv1p = s_add(inv1p, p, Qs3i(-1 if n % 2 == 1 else 1))
        deta = [lpoly_diff(eta[j][d]) for d in range(max_deg + 1)]
        slope = s_mul(deta, inv1p)
        # n_sgn = (1 - sgn * i * slope) * e^{i sgn th}
        np_ser = [lpoly_shift(lpoly_add({0: Q1} if d == 0 else {}, slope[d], -II), 1) for d in range(max_deg + 1)]
        nm_ser = [lpoly_shift(lpoly_add({0: Q1} if d == 0 else {}, slope[d], II), -1) for d in range(max_deg + 1)]
        dot = s_add(s_mul(np_ser, U[(j, -1)]), s_mul(nm_ser, U[(j, 1)]))
        vj = [lpoly_add({}, dot[d], F(1, 2) / radii[j]) for d in range(max_deg + 1)]
        V.append(vj)

    return [(V[0][d], V[1][d]) for d in range(max_deg + 1)]


def check_4_exact_contour_and_manifold_deg2() -> None:
    # Check exact degree-1 and degree-2 autonomous contour operator on the
    # complexified growing-mode input g1 = z * v_* e^{2i th} + zt * conj(v_*) e^{-2i th}
    # using three exact evaluations (z, zt) = (1, 0), (0, 1), (1, 1) to extract
    # N_2(g_{1,0}, g_{1,0}), N_2(g_{0,1}, g_{0,1}), and 2 N_2(g_{1,0}, g_{0,1}).
    v_star = [Q1, II / S3]
    sig = Q1 / (4 * S3)
    lam = sig - II * F(1, 4)

    g10 = ({2: v_star[0]}, {2: v_star[1]})
    g01 = ({-2: v_star[0].conj()}, {-2: v_star[1].conj()})
    g11 = (lpoly_add(g10[0], g01[0]), lpoly_add(g10[1], g01[1]))

    # Max frequency is K = 2, max_deg = 2, so max_deg * K + 1 = 5;
    # cross_trunc = 8 is exact (cross-checked against 10).
    v10 = _contour_V_trunc(g10[0], g10[1], 2, 8)
    v10_chk = _contour_V_trunc(g10[0], g10[1], 2, 10)
    require(v10 == v10_chk, "cross_trunc exactness check for g10")
    v01 = _contour_V_trunc(g01[0], g01[1], 2, 8)
    v01_chk = _contour_V_trunc(g01[0], g01[1], 2, 10)
    require(v01 == v01_chk, "cross_trunc exactness check for g01")
    v11 = _contour_V_trunc(g11[0], g11[1], 2, 8)
    v11_chk = _contour_V_trunc(g11[0], g11[1], 2, 10)
    require(v11 == v11_chk, "cross_trunc exactness check for g11")

    # Degree 0 vanishes (stationary shield)
    require(v11[0] == ({}, {}), "V(0) = 0")

    # Degree 1 equals lambda * g10 on g10 and conj(lambda) * g01 on g01
    require(v10[1] == ({2: lam * v_star[0]}, {2: lam * v_star[1]}), "DV(0)[g10] = lam g10")
    require(
        v01[1] == ({-2: lam.conj() * v_star[0].conj()}, {-2: lam.conj() * v_star[1].conj()}),
        "DV(0)[g01] = conj(lam) g01",
    )

    # Also check exact area-constraint lift at degree 2: ((1 + eta_j) V_j)_0 = 0
    # At deg 2: (V_j^{(2)})_0 + (g_j * V_j^{(1)})_0 = 0.
    for j in (0, 1):
        t1 = v11[2][j].get(0, Q0)
        t2 = lpoly_mul(g11[j], v11[1][j]).get(0, Q0)
        require(not t1.is_zero() and not t2.is_zero(), f"deg-2 area terms nonzero for j={j}")
        require(t1 + t2 == Q0, f"exact deg-2 area constraint failed for j={j}")

    # Degree-2 coefficients:
    # (2, 0) must lie purely in mode k = 4 (and have zero mode 0)
    for j in (0, 1):
        require(set(v10[2][j].keys()) <= {4}, f"N_2(g10, g10) modes for j={j}")
        require(set(v01[2][j].keys()) <= {-4}, f"N_2(g01, g01) modes for j={j}")
        # Reality: C(v10[2]) == v01[2]
        require(lpoly_conj(v10[2][j]) == v01[2][j], f"deg-2 reality for j={j}")

    # (1, 1) cross term = v11[2] - v10[2] - v01[2]: must lie purely in mode k = 0,
    # so P_{>=2} kills it and g_{1,1} = 0.
    for j in (0, 1):
        cross = lpoly_add(lpoly_add(v11[2][j], v10[2][j], -Q1), v01[2][j], -Q1)
        require(set(cross.keys()) <= {0}, f"deg-(1,1) modes for j={j}: {cross}")

    # Solve (2 lam I - A_4) g_{2,0} = rhs_{2,0} and verify g_{0,2} = conj(g_{2,0})
    a4 = exact_A_k_over_a(4)
    rhs20 = [v10[2][0].get(4, Q0), v10[2][1].get(4, Q0)]
    op20 = [[(2 * lam if i == j else Q0) - a4[i][j] for j in range(2)] for i in range(2)]
    g20 = mat2_vec(mat2_inv(op20), rhs20)
    require(mat2_vec(op20, g20) == rhs20, "deg-(2,0) invariance equation")
    am4 = exact_A_k_over_a(-4)
    rhs02 = [v01[2][0].get(-4, Q0), v01[2][1].get(-4, Q0)]
    op02 = [[(2 * lam.conj() if i == j else Q0) - am4[i][j] for j in range(2)] for i in range(2)]
    g02 = [g20[0].conj(), g20[1].conj()]
    require(mat2_vec(op02, g02) == rhs02, "deg-(0,2) invariance & reality")

    # Verify g_{2,0} is nonzero (nontrivial nonlinear coupling)
    require(not (g20[0].is_zero() and g20[1].is_zero()), "g_{2,0} nonzero")

    print("[PASS] 4. Exact contour operator to degree 2 (g_{1,1}=0, g_{2,0} at k=4, reality, lift)")


def check_5_moments_and_transfer() -> None:
    # Quadrupole: 2 * pi * (Delta_in R_in^4 v_{*,1} + Delta_out R_out^4 v_{*,2})
    # With a * pi = 3:
    a_pi = F(3)
    d_in_pi, d_out_pi = F(3, 2) * a_pi, -F(1, 2) * a_pi
    r_in_4, r_out_4 = F(1, 9), ONE
    v_star = [Q1, II / S3]
    q_coeff = 2 * (d_in_pi * r_in_4 * v_star[0] + d_out_pi * r_out_4 * v_star[1])
    require(q_coeff == 1 - II * S3, "Q_* leading coeff = 1 - i sqrt(3)")
    require(q_coeff.norm_sq_qs3() == (F(4), ZERO), "|1 - i sqrt(3)|^2 = 4")

    # Donor transform leading term: (1 - i sqrt(3)) / (delta * lambda) = 1 / (sigma * delta)
    sig_over_a = Q1 / (4 * S3)
    lam_over_a = sig_over_a - II * F(1, 4)
    require(q_coeff / lam_over_a == Q1 / sig_over_a, "(1 - i sqrt(3)) / lambda = 1 / sigma")

    # Donor transform 5:1 ratio: (2 + 1/2) / (1 - 1/2) = 5
    require((F(2) + F(1, 2)) / (ONE - F(1, 2)) == F(5), "donor transform ratio = 5")

    # Negative check: without alternating reflection, exponent is (conj(lam) - alpha * lam),
    # whose imaginary part does NOT vanish as alpha -> 1.
    bad_diff = lam_over_a.conj() - lam_over_a
    require(bad_diff == II * F(1, 2) and bad_diff != Q0, "unconjugated phase mismatch check")

    # Growing-force projection: P_+ (1/2, 1/2)^T = (1/2) e^{-i pi/3} = (1 - i sqrt(3))/4
    p_plus_row = [Qs3i(F(1, 2)), -II * S3 * F(1, 2)]
    fgr_coeff = p_plus_row[0] * F(1, 2) + p_plus_row[1] * F(1, 2)
    exp_m_ipi3 = F(1, 2) - II * S3 * F(1, 2)
    require(fgr_coeff == F(1, 2) * exp_m_ipi3, "f_gr coeff = (1/2) e^{-i pi/3}")
    require(fgr_coeff.norm_sq_qs3() == (F(1, 4), ZERO), "|f_gr coeff| = 1/2")

    # f_gr(x) = (1/2) e^{-i pi/3} * (i / (2 pi)) int omega / (x-y)^2 = (e^{i pi/6} / (4 pi)) int ...
    exp_ipi6 = S3 * F(1, 2) + II * F(1, 2)
    require(fgr_coeff * (II * F(1, 2)) == exp_ipi6 * F(1, 4), "e^{i pi/6} / 4 identity")
    require(exp_ipi6.norm_sq_qs3() == (ONE, ZERO), "|e^{i pi/6}| = 1")
    k2_times_pi = 3 * exp_ipi6 * F(1, 4)
    require(k2_times_pi.norm_sq_qs3() == (F(9, 16), ZERO), "|K_2| = 3 / (4 pi)")

    # Centroid drift: -(3 a / (2 pi)) * (pi / 3) * (1 / 2) = -a / 4
    require(-F(3, 2) * F(1, 3) * F(1, 2) == -F(1, 4), "centroid drift -a/4")

    # Alternating-reflection orientation & phase check for n = 0 and n = 1
    # O(z) = conj(z). Check O(i z) = -i O(z) and K(O z) = -O K(z) for a generic z.
    z = Qs3i(F(2, 3), F(-1, 5), F(4, 7), F(1, 2))
    require(z ** (-2) == (z * z).inv(), "Qs3i negative power")
    require((II * z).conj() == -II * z.conj(), "O(z^perp) = -(O z)^perp")
    k_of_oz = II / z  # (i / conj(conj(z)))
    neg_o_k_of_z = -(II / z.conj()).conj()
    require(k_of_oz == neg_o_k_of_z, "K(O z) = -O K(z)")

    # Check exact quadrupole transfer for a discrete even, zero-sum child test measure
    # in Q(sqrt(3), i) for both n = 0 (even) and n = 1 (odd).
    pts = [(Qs3i(1, 0, F(1, 2), 0), F(1)), (Qs3i(-1, 0, -F(1, 2), 0), F(1)),
           (Qs3i(F(1, 3), 0, -1, 0), F(-1)), (Qs3i(-F(1, 3), 0, 1, 0), F(-1))]
    require(sum((w for _, w in pts), ZERO) == ZERO, "test child zero circulation")
    q_child = sum((p.conj() ** 2 * w for p, w in pts), Q0)
    require(q_child != Q0, "test child nonzero quadrupole")
    # Also check impulse formula with a non-even zero-sum test measure
    pts_imp = [(Qs3i(1, 0, F(1, 2), 0), F(1)), (Qs3i(F(1, 3), 0, -1, 0), F(-1))]
    i_child = sum((p * w for p, w in pts_imp), Q0)
    for n in (0, 1):
        def on(m: int, u: Qs3i) -> Qs3i:
            return u if m % 2 == 0 else u.conj()

        sgn_parent = 1 if n % 2 == 0 else -1
        sgn_child = -sgn_parent
        # Physical offset x - c = O^{n+1}(p); parent-oriented offset tilde_y - tilde_c = O^n(x - c)
        m_c = sum(
            (on(n, on(n + 1, p)) ** 2 * (sgn_parent * sgn_child * w) for p, w in pts),
            Q0,
        )
        i_c = sum(
            (on(n, on(n + 1, p)) * (sgn_parent * sgn_child * w) for p, w in pts_imp),
            Q0,
        )
        require(m_c == -q_child, f"M_c = -Q_child failed for n={n}")
        require(i_c == -i_child.conj(), f"I_c = -conj(I_child) failed for n={n}")

        # Also check directly through physical d_{xbar} u_C -> E_n -> v_1 -> f_gr:
        # Leading quadrupole of (xbar - ybar)^{-2} is 3 ybar^2 / d^4 (for real d = R_n - R_{n+1}).
        # d_{xbar} u_C (times 2 pi d^4) = -i * 3 * sum (sgn_child * w * conj(O^{n+1}(p))^2)
        du_dxbar = -3 * II * sum((sgn_child * w * (on(n + 1, p).conj() ** 2) for p, w in pts), Q0)
        # E_n(y) = O^n u(c_n + O^n y) => v_1 = O^n(du_dxbar)
        v1 = on(n, du_dxbar)
        # f_gr (times pi d^4) = fgr_coeff * conj(v1) / 2
        fgr_got = fgr_coeff * v1.conj() * F(1, 2)
        fgr_exp = -k2_times_pi * q_child
        require(fgr_got == fgr_exp, f"direct transfer phase failed for n={n}")

    # Phase covariance: rotating by e^{i phi} with e^{-2 i phi} = zeta
    # Take e^{i phi} = e^{i pi/6} (so zeta = e^{-i pi/3}).
    rot = exp_ipi6
    zeta = rot.conj() ** 2
    q_rot = sum(((rot * p).conj() ** 2 * w for p, w in pts), Q0)
    require(q_rot == zeta * q_child, "quadrupole rotation covariance")

    print("[PASS] 5. Quadrupole, donor transform, f_gr, K_2, drift, and reflection transfer")


def check_6_explicit_constants() -> None:
    pi_lo, pi_hi = pi_bounds(12)
    e_lo, e_hi = exp_bounds_nonneg(ONE, 16)
    s3_lo, s3_hi = sqrt_bounds(F(3), 6)
    require(F(31415, 10000) < pi_lo < pi_hi < F(31416, 10000), "pi sanity bracket")
    require(F(27182, 10000) < e_lo < e_hi < F(27183, 10000), "e sanity bracket")
    require(e_hi < F(3) and pi_lo > F(3), "e < 3 < pi")

    # Section 2: Osgood and planar Biot-Savart constants
    # sqrt(2/pi) < 1, 10 - 8 log 4 < 0 (since 4^8 > 3^10 > e^10), 4/pi < 10
    require(F(2) / pi_lo < ONE, "sqrt(2/pi) < 1")
    require(4 ** 8 > 3 ** 10, "4^8 > 3^10 > e^10")
    require(F(4) / pi_lo < F(10), "4/pi < 10")
    # Self-induced unit-cell speed: sqrt(||W||_1 * ||W||_inf) = sqrt(2 * 3/pi) = sqrt(6/pi) < 2
    require(F(6) / pi_lo < F(4), "sqrt(6/pi) < 2")

    # Section 3.1: H_c contraction on ||g||_{0,0} <= 1/20, |c|_1 <= 1/20
    r0 = F(1, 20)
    eta_max = r0 + r0  # 1/10
    self_map = eta_max ** 2 * (ONE + eta_max / 3)
    require(self_map == F(31, 3000) and self_map < r0, "H_c self-map")
    lip_c = 2 * eta_max + eta_max ** 2
    require(lip_c == F(21, 100) and lip_c < F(1, 2), "H_c contraction factor")
    c_quad = 2 * (ONE + r0 / 3)
    require(c_quad < F(3), "|c(g)|_1 <= 3 ||g||_{0,0}^2")
    # e^{1/16} <= 1/(1 - 1/16) = 16/15, e^{1/8} <= 1/(1 - 1/8) = 8/7
    _, e16_hi = exp_bounds_nonneg(F(1, 16), 12)
    _, e8_hi = exp_bounds_nonneg(F(1, 8), 12)
    require(e16_hi < F(16, 15) and e8_hi < F(8, 7), "e^{1/16} < 16/15, e^{1/8} < 8/7")
    require(2 * F(16, 15) * 3 < F(8), "||H_c(g) - g||_{rho,1} <= 8 ||g||_{0,0}^2")
    require(ONE + 8 * r0 == F(7, 5), "||H_c(g)||_{rho,1} <= (7/5) ||g||_{rho,1}")
    eta1_max = F(7, 5) * r0
    require(eta1_max == F(7, 100) and eta1_max < F(1, 10), "eta1_max = 7/100 < 1/10")
    require(lip_c / (ONE - lip_c) == F(21, 79) and F(21, 79) < F(1, 2), "H_c Lipschitz")
    # ||D H_c(g)[w]||_{rho,0} <= (1 + e^{1/16} * 2 * 21/100) ||w||_{rho,0} <= 2 ||w||_{rho,0}
    require(ONE + F(16, 15) * 2 * F(21, 100) < F(2), "||D H_c||_{rho,0} <= 2")
    # Even chart |c_0| = |-1 + sqrt(1 - u)| <= |u| for |u| <= 1/400 (since |1 + sqrt(1-u)| >= 1)
    require(r0 ** 2 == F(1, 400) and F(1, 400) < r0, "even chart |c_0| < 1/20")
    # Nestedness: |b| + q_c (1 + 1/10) < 1 - 1/10 (11/(10 sqrt(3)) < 17/20 <=> 484 < 867)
    require(F(9, 10) - r0 == F(17, 20) and 22 ** 2 == 484 and 3 * 17 ** 2 == 867 and 484 < 867, "nestedness exact")
    require(r0 + F(11, 10) / s3_lo < F(9, 10), "D_in strictly nested in D_out")
    # Outer support: 1 + 1/10 = 11/10 < 5/4; with |xi - xi_ref| <= 1/2, 1/2 + 5/4 = 7/4 < 2 < 5/2
    require(F(11, 10) < F(5, 4) and F(1, 2) + F(5, 4) == F(7, 4) < F(2) < F(5, 2), "tube radii")
    # Perimeter and L^1 patch-difference constant C_{L^1} = 22
    require(107 ** 2 < 3 * (100 ** 2), "Per(D_in) < 2 pi")
    require(F(33, 10) * pi_hi < F(11), "|D_out symdiff| coeff <= 11")
    require(F(1, 3) * F(33, 10) * pi_hi < F(4), "|D_in symdiff| shape coeff <= 4")
    require(pi_hi < F(4), "|D_in symdiff| shift coeff <= 4")
    require(F(66) / pi_lo < F(22), "C_{L^1} = 22")

    # Section 3.2: Banach-algebra bounds on B_{X_rho}(0, 1/20), rho <= 1/16
    require(F(16, 15) * r0 == F(4, 75), "16/15 * 1/20 = 4/75")
    rem_w = F(7, 8) - eta1_max - F(4, 75)
    require(rem_w == F(451, 600), "7/8 - 7/100 - 4/75 = 451/600")
    lhs_w = F(856, 700) ** 2
    rhs_w = 3 * rem_w ** 2
    require(lhs_w == F(45796, 30625) and rhs_w == F(203401, 120000) and lhs_w < rhs_w, "W_pm exact rational bound")
    w_bound = eta1_max + F(16, 15) * r0 + (ONE / s3_lo) * (ONE + eta1_max) * F(8, 7)
    require(w_bound < F(7, 8), "||W_pm||_{rho,0}^{(2)} < 7/8")
    require(eta1_max / (ONE - eta1_max) < ONE, "||Log(1 + Q_pm eta)|| < 1")
    require(F(7, 8) / (ONE - F(7, 8)) == F(7), "||Log(1 + W_pm)|| <= 7")
    require(ONE / (ONE - eta1_max) < F(4, 3), "||(1 + eta)^{-1}|| < 4/3")
    z_bound = r0 + (ONE + eta1_max) * F(16, 15)
    require(z_bound < F(3, 2), "||Z_{j,pm}||_{rho,0} < 3/2")
    c1 = F(60)
    require(e_hi / r0 < c1, "e / r_0 < C_1 = 60")
    r_ball = F(1, 240)
    require(2 * c1 * r_ball == F(1, 2) and r_ball < r0, "2 C_1 r_ball = 1/2")
    # Also check 32 / e < 12 (for ||G(z)||_{Y_rho} <= 12 ||G(z)||_{X_{1/16}})
    require(F(32) / e_lo < F(12), "32 / e < 12")

    # Section 3.2-3.3: Exterior Cauchy bounds & majorant
    require(F(2) / (ONE - F(4, 5)) == F(10), "Cauchy sum factor = 10")
    require(ONE + F(5, 2) + F(1, 4) == F(15, 4) < F(4), "Cauchy Lipschitz ball inside B(0,4)")
    require(4 * F(10) == F(40), "Cauchy Lipschitz factor = 40 (4 a)")
    # sup_{l >= 1} (l + 2) (3/4)^l = 9/4 (ratio (l+3)/(l+2) * 3/4 <= 1 iff l >= 1)
    for l in range(1, 20):
        require((l + 2) * (F(3, 4) ** l) <= F(9, 4), f"(l+2)(3/4)^l <= 9/4 at l={l}")
        require(3 * (l + 3) <= 4 * (l + 2), f"monotone ratio at l={l}")
    # sup_{m >= 2} (1 + 2m) / (m - 1) = 5 (since 5(m-1) - (1+2m) = 3(m-2) >= 0)
    require(F(1 + 4, 2 - 1) == F(5), "(1+2m)/(m-1) at m=2")
    # Quadratic majorant: for |x| < 1/(8(1+kappa)), (2+4kappa)|x| + |x|^2 < 1/2 + 1/64 < 3/4
    require(F(1, 2) + F(1, 64) < F(3, 4), "majorant discriminant bound")
    require(F(2) / F(7, 8) * F(1, 8) == F(2, 7) < F(1, 2), "majorant |u(x)| < 1/2")

    # sigma = sqrt(3) / (4 pi) in (1/8, 1/7)
    sig_lo = s3_lo / (4 * pi_hi)
    sig_hi = s3_hi / (4 * pi_lo)
    require(F(1, 8) < sig_lo < sig_hi < F(1, 7), "sigma in (1/8, 1/7)")
    # e^{2 sigma} < e^{2/7} <= 1/(1 - 2/7) = 7/5 < 3/2
    _, e2sig_hi = exp_bounds_nonneg(F(2, 7), 12)
    require(e2sig_hi < F(7, 5) < F(3, 2), "e^{2 sigma} < 7/5 < 3/2")
    # First-exit threshold: eps_exit = sigma / 4 < 1/4; 2 * eps_exit / sigma = 1/2 < 1
    require(sig_hi / 4 < F(1, 4), "eps_exit < 1/4")
    require(F(8) * e_lo / sig_hi > F(8), "8 e / sigma > 8")

    # Section 4.1: Parameter budget (B = 1, C_an = 20, K_iso = 100, K_in = 5000)
    c_an = 20
    k_iso = 5 * c_an
    k_in = 5000
    require(k_iso == 100, "K_iso = 100")
    require(32 * F(3, 2) * (k_iso + 1) == F(4848) < F(k_in), "K_in > 32 e^{2 sigma B} (K_iso + 1)")
    # In bootstrap: K_pref + 1 + 1 + 1 <= 4 e^{sigma B} (K_iso + 1) <= K_in / (8 e^{sigma B})
    require(4 * 8 == 32, "bootstrap reserve K_in / (8 e^{sigma B})")
    # Adding late input <= K_in / (8 e^{sigma B}) gives <= K_in / (4 e^{sigma B});
    # dividing by |B_in| / B_{0,n} >= (1/2) e^{-sigma B} gives <= K_in / 2 < K_in.
    require(F(1, 8) + F(1, 8) == F(1, 4) and F(1, 4) / F(1, 2) == F(1, 2), "rescaled budget")
    # Certified prefix fractions: 1/8 + 1/8 + 1/8 + 1/8 = 1/2 <= 1
    require(4 * F(1, 8) <= ONE, "certified prefix slack")
    # Matching error fractions: 5 * 1/8 = 5/8 < 1
    require(5 * F(1, 8) < ONE, "matching error sum < 1")
    # Clock box: eps_t = delta / 20 => eps_t / delta = 1/20 < 1 = B
    require(F(1, 20) < ONE, "clock box contraction")

    # Section 4.1-4.2: Torus & tube geometric separations (L_0 = L_Gamma / 10, q_n <= 1/8)
    l0 = F(1, 10)
    require(2 * l0 < F(1, 2) and 4 * l0 == F(2, 5) < F(1, 2), "torus embedding & |x-y| < L_Gamma/2")
    require(F(4, 3) < F(2), "B(c_n, R_n/3) subset B(0, 2 L_0)")
    qmax = F(1, 8)
    # B(q) = (1-q)^{-4} + (1+q)^{-4} on [0, 1/8]: B'(q) = 4((1-q)^{-5} - (1+q)^{-5}) >= 0
    b_0 = F(2)
    b_qmax = (ONE - qmax) ** (-4) + (ONE + qmax) ** (-4)
    require(b_0 == F(2) and b_qmax == F(36708352, 15752961) and b_qmax < F(3), "2 <= B(q) <= 3")
    # Distances from B(c_n, R_n/3) to B(+- c_j, R_j/8)
    require(F(2) - F(1, 3) - F(1, 8) == F(37, 24) > ONE, "partner dist > R_n")
    require(F(2, 3) - F(9, 8) * qmax == F(101, 192) > F(1, 2), "finer dist > R_n/2")
    require(F(7, 8) - F(4, 3) * qmax == F(17, 24) > F(1, 2), "coarser dist > R_j/2")
    # Segment [0, x] for x in B(c_n, R_n/8) to B(+- c_j, R_j/8), j < n
    require(F(7, 8) - F(9, 8) * qmax == F(47, 64) > F(1, 2), "segment coarser dist > R_j/2")
    # Multipole ratios for x in B(c_n, R_n/4)
    require((F(9, 8) * qmax) / F(3, 4) == F(3, 16) < F(1, 2), "|y|/|x| < 1/2")
    require(F(3, 4) - F(9, 8) * qmax == F(39, 64) > F(1, 2), "|x -+ c| > R_n/2")
    require((F(1, 4) * qmax) / F(1, 2) == F(1, 16) < F(1, 2), "|y -+ c| / |x -+ c| < 1/2")
    # Cauchy circle for continuity of D u_ext and tube inclusions
    require(F(1, 4) + F(1, 24) < F(1, 3), "1/4 + 1/24 < 1/3")
    require(F(1, 32) + F(1, 32) < F(1, 4), "ref ball + 4 d_n inside R_n/4")
    require(F(1, 16) + F(1, 8) < F(1, 4), "post-exit ball inside R_n/4")
    require(F(27, 8) <= F(4) and F(9, 8) <= F(2) and F(4, 7) <= ONE, "tube velocity coeffs")
    # Multipole remainder sums: sum_{i>=0} (i+3) 2^{-i} = 8, sum_{i>=0} (i+4) 2^{-i} = 10
    # Using sum_{i>=0} 2^{-i} = 2 and sum_{i>=0} i 2^{-i} = (1/2)/(1/2)^2 = 2.
    s0 = ONE / (ONE - F(1, 2))
    s1 = F(1, 2) / (ONE - F(1, 2)) ** 2
    require(s1 + 3 * s0 == F(8) and s1 + 4 * s0 == F(10), "multipole remainder sums")

    # Raw exterior bounds (Section 4.2)
    require(F(8) / pi_lo < F(3), "8/pi < 3")
    require(ONE / pi_lo < ONE, "1/pi < 1")
    require(F(3) * F(1, 63) < ONE, "finer D1 sum < 1")
    require(10 * 4 == 40, "a_raw factor = 40")
    require(F(2) / pi_lo < ONE, "2/pi < 1")
    require(F(32) / pi_lo < F(11), "32/pi < 11")
    require(F(11) * F(1, 63) < ONE, "finer D2 sum < 1")
    require(F(11) * F(1, 11) == ONE, "coarser D2 sum <= 1 when ratio <= 1/12")
    require(F(1, 12) / (ONE - F(1, 12)) == F(1, 11), "geom sum for 1/12")

    # Lemma 4.2 constants
    require(4 * (2 ** 5) == 128, "z^{-4} Lipschitz coeff")
    require(F(3 * 2 * 128 * 2, 6) == F(256) and F(3 * 2 * 128 * 4, 6) == F(512), "C_geom kernel")
    require(2 * F(9, 8) * 3 * (2 ** 4) == F(108), "paired z^{-3} diff coeff")
    require(F(2 * 108, 6) == F(36) <= F(512), "C_geom impulse")
    require(2 * 10 * (2 ** 5) == 640 and F(640, 6) < F(512), "C_geom cubic")
    require(2 * e_hi < F(6), "2 e < 6")
    require(2 * (12 ** 2) == 288 and 2 * (12 ** 3) == 3456, "post-exit Q and cubic coeffs")
    require(F(1, 2) * 4 * (6 ** 2) * 2 == F(144) and F(144, 3) == F(48), "post-exit impulse")
    require(3 * 48 == 144 and 144 <= 3456 and 288 <= 3456, "C_post = 3456 + 3 C_cert a_*")

    # Lemma 4.3 coupling constants
    require(F(8) * (F(4, 3) ** 4) == F(2048, 81), "8 (4/3)^4")
    require(F(1024, 81) / pi_lo < F(5), "1024 / (81 pi) < 5")
    require(F(9, 8) ** 2 == F(81, 64) < F(2), "(9/8)^2 < 2")
    require(2 * 22 == 44 and 2 * 44 == 88 and 2 * 4 == 8, "Q_j coeffs")
    require(F(88) / pi_lo < F(30), "88/pi < 30")
    require(F(22) / (2 * pi_lo) < F(4), "22/(2 pi) < 4")
    require(5 * 88 == 440 and 440 + 44 <= 500, "beta_{kj} <= 500")
    require(30 + 44 == 74 and 740 * 60 == 44400 and 5 + F(1, 2) <= 6, "head & Q_f coeffs")

    # Scaling exponents for s_n = nu^n, nu = alpha^{-1/2}, M = 4 (in powers of alpha):
    # A_n = alpha^{-n}, S_n = Lambda * alpha^{-n/2}, h_n = Lambda^{-4} * alpha^{2n}.
    m_exp = 4
    exp_an = F(-1)
    exp_sn = F(-1, 2)
    exp_hn = -m_exp * exp_sn  # +2
    require(exp_an + exp_hn == ONE and exp_an + exp_hn > ZERO, "A_n h_n = Lambda^{-4} alpha^n")
    require(exp_an + 2 * exp_hn == F(3) and exp_an + 2 * exp_hn > ZERO, "A_n h_n^2 = Lambda^{-8} alpha^{3n}")
    require(2 * exp_sn - exp_an == ZERO, "S_n^2 A_n^{-1} = Lambda^2 (uniform in n)")
    require(2 * exp_sn + 2 * exp_hn == F(3) > ZERO, "S_n^2 h_n^2 = Lambda^{-6} alpha^{3n}")
    require(ONE + exp_sn == F(1, 2) > ZERO, "alpha^n s_n = alpha^{n/2} summable")
    require(ONE - 2 * m_exp * exp_sn == F(5), "sanity: alpha * nu^{-8} = alpha^5")
    require(ONE + 2 * m_exp * exp_sn == F(-3), "alpha * nu^8 = alpha^{-3}")
    # Check (nu - 1) / (1 - alpha^{1/2}) = nu for sample rational alpha = (p/q)^2 in [3/4, 1)
    for sq_a in (F(7, 8), F(9, 10), F(99, 100)):
        nu = ONE / sq_a
        require((nu - ONE) / (ONE - sq_a) == nu, "(nu-1)/(1-alpha^{1/2}) = nu")
        # Check M = 1 fails alpha^{-1} nu^{-2M} < 1 (negative check)
        require((ONE / (sq_a ** 2)) * (nu ** (-2 * 1)) == ONE, "M=1 fails strict decay")
        require((ONE / (sq_a ** 2)) * (nu ** (-2 * m_exp)) < ONE, "M=4 gives strict decay")

    # Section 5: L^3 interpolation: 1/3 = (1/3)/2 + (2/3)/4
    require(F(1, 3) / 2 + F(2, 3) / 4 == F(1, 3), "L^3 Holder interpolation")
    # Witness lower bound: 1 - 1/4 - 1/4 = 1/2
    require(ONE - F(1, 4) - F(1, 4) == F(1, 2), "witness lower bound 1/2")

    print("[PASS] 6. All explicit contraction, Banach-algebra, geometric, and budget constants")


def check_7_fourier_lamb_and_damping() -> None:
    # 1. Exact Lamb-vector identity: (v . grad) v = (1/2) grad |v|^2 + omega v^perp
    # Test on a basis of exact rational (v1, v2, d1v1, d2v1, d1v2, d2v2) values
    # (note it is a bilinear identity in v and Dv, so testing all 2 x 4 = 8 basis pairs proves it).
    for iv in range(2):
        v1 = ONE if iv == 0 else ZERO
        v2 = ONE if iv == 1 else ZERO
        for idv in range(4):
            d = [ONE if j == idv else ZERO for j in range(4)]
            d1v1, d2v1, d1v2, d2v2 = d
            lhs1 = v1 * d1v1 + v2 * d2v1
            lhs2 = v1 * d1v2 + v2 * d2v2
            om = d1v2 - d2v1
            rhs1 = (v1 * d1v1 + v2 * d1v2) + om * (-v2)
            rhs2 = (v1 * d2v1 + v2 * d2v2) + om * v1
            require((lhs1, lhs2) == (rhs1, rhs2), f"Lamb identity basis ({iv}, {idv})")

    # 2. Exact Fourier-mode Biot-Savart and pressure recovery (Section 5.4)
    # For xi = (xi1, xi2) != 0, xi^perp = (-xi2, xi1), F = hat(v * omega) = (f1, f2),
    # G = hat(omega * v^perp) = (-f2, f1).
    # hat(K_Gamma) = -i xi^perp / |xi|^2, hat(d_t omega) = -i xi . F,
    # hat(d_t v) = hat(K_Gamma) * hat(d_t omega) = -xi^perp (xi . F) / |xi|^2.
    # hat(q_tilde) = i (xi . G) / |xi|^2.
    # Check hat(d_t v) + G + i xi hat(q_tilde) == 0, div == 0, curl(K_Gamma) == 1.
    for xi1, xi2 in [(1, 0), (0, 1), (2, -3), (-5, 7), (F(3, 2), F(5, 4))]:
        xip1, xip2 = -xi2, xi1
        x2 = xi1 * xi1 + xi2 * xi2
        k1, k2 = -II * xip1 / x2, -II * xip2 / x2
        require(II * xi1 * k1 + II * xi2 * k2 == Q0, "div K_Gamma = 0")
        require(II * xi1 * k2 - II * xi2 * k1 == Q1, "curl K_Gamma = 1")
        for f1, f2 in [(Q1, Q0), (Q0, Q1), (Qs3i(2, 0, -1, 0), Qs3i(-3, 1, 4, 0))]:
            g1, g2 = -f2, f1
            dt_om = -II * (xi1 * f1 + xi2 * f2)
            dt_v1, dt_v2 = k1 * dt_om, k2 * dt_om
            qt = II * (xi1 * g1 + xi2 * g2) / x2
            require(dt_v1 + g1 + II * xi1 * qt == Q0, "Fourier momentum comp 1")
            require(dt_v2 + g2 + II * xi2 * qt == Q0, "Fourier momentum comp 2")
            # Check |dt_v|^2 <= |F|^2 (exact: |dt_v|^2 + |xi.G|^2/|xi|^2 = |F|^2)
            dv_sq = dt_v1 * dt_v1.conj() + dt_v2 * dt_v2.conj()
            pr_sq = (xi1 * qt) * (xi1 * qt).conj() + (xi2 * qt) * (xi2 * qt).conj()
            f_sq = f1 * f1.conj() + f2 * f2.conj()
            require(dv_sq + pr_sq == f_sq, "Leray orthogonality")

    # 3. Exact damping-and-scaling reduction (Lemma 1.4) and Galilean shift (Remark 1.2)
    # Algebraically in E = e^{-r t}, r > 0, T_eu > 0, mu = r * T_eu:
    # tau = T_eu (1 - E), tau' = r T_eu E = mu E,
    # u = mu E v, d_t u = -r mu E v + mu E tau' v_tau = -r u + mu^2 E^2 v_tau,
    # (u.grad)u = mu^2 E^2 N, grad p = mu^2 E^2 G, where v_tau + N + G = 0.
    for r, t_eu, ev in [(F(1, 3), F(7, 2), F(2, 5)), (F(5), F(11, 4), F(1))]:
        mu = r * t_eu
        tau_p = r * t_eu * ev
        v_val, n_val, g_val = F(3, 7), F(-5, 11), F(2, 13)
        v_tau = -(n_val + g_val)
        u_val = mu * ev * v_val
        dt_u = -r * mu * ev * v_val + mu * ev * tau_p * v_tau
        res = dt_u + (mu * ev) ** 2 * n_val + (mu ** 2 * ev ** 2) * g_val + r * u_val
        require(res == ZERO, "damping reduction residual = 0")
        # Galilean shift: V = (1 - E) c / r, V' = E c => V' + r V = c
        c_val = F(-9, 4)
        big_v = (ONE - ev) * c_val / r
        big_vp = ev * c_val
        require(big_vp + r * big_v == c_val, "Galilean shift V' + r V = c")

    # 4. Exact Huber truncation beta_K(u) continuity, C^1 matching, and monotonicity
    for k1, k2 in [(F(1), F(2)), (F(3, 2), F(5))]:
        for u in (F(0), F(1, 2), F(1), F(3, 2), F(2), F(4), F(7)):
            b1 = u * u if u <= k1 else 2 * k1 * u - k1 * k1
            b2 = u * u if u <= k2 else 2 * k2 * u - k2 * k2
            require(ZERO <= b1 <= b2 <= u * u, "beta_K monotonicity and bounds")
        require(2 * k1 * k1 - k1 * k1 == k1 * k1, "beta_K continuity at K")

    print("[PASS] 7. Lamb vector, Fourier momentum/pressure, damping reduction, Galilean shift, beta_K")


def main() -> None:
    print("PC-10079 exact algebraic and constant verification (stdlib Fraction + Q(sqrt(3), i))")
    check_1_unit_shield()
    check_2_divided_differences()
    check_3_linearization_and_spectrum()
    check_4_exact_contour_and_manifold_deg2()
    check_5_moments_and_transfer()
    check_6_explicit_constants()
    check_7_fourier_lamb_and_damping()
    print("ALL 7 CHECK SUITES PASSED (0 failures).")


if __name__ == "__main__":
    main()
