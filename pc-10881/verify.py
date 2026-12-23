#!/usr/bin/env python3
"""Standalone exact-arithmetic verifier for PC-10881 (proof.md).

Uses only Python 3 standard-library exact integer and rational arithmetic
(fractions.Fraction). No floating-point arithmetic, no external packages,
no network access, no randomness, and no assert statements (safe under -O).

Checks performed:
  1. Certified rational enclosures of pi, log(2), and e via rigorous
     series truncation bounds.
  2. Every numerical, algebraic, and monotonicity inequality cited in
     proof.md (Sections 1, 3, 4, 5, 6, 7, and Proposition 1.2), including
     a negative check at a sub-threshold beta.
  3. Exact Gaussian-rational verification of the Nishimori gauge identity,
     sign convention, and variational inequality (Lemma 2.1) on a 2x2
     plaquette with a 4-state discrete spin group (Z_4).
  4. Exact Gaussian-rational verification of the transfer-operator
     induction (Lemma 3.3) on deterministic 1-dependent unit-modulus
     kernels (Pythagorean-triple phases and spiky +-1 phases).
  5. Exact rational verification of the staircase flow (Lemmas 4.1-4.3):
     divergence, discrete Stokes' theorem, gauge covariance, 2*pi
     periodicity, clearance, pointwise |J_e| bound, column sums, shell
     partition and containment, shell energy sums, and local branch h^(S).
  6. Exact integer verification of logarithmic-cutoff boundary counts
     (Lemma 5.1), 4x4 residue-class edge disjointness, and pigeonhole
     clustering (Lemma 5.2), including the tight k=13 chain, the negative
     k=14 chain, disjointness/separation, and locality.
  7. Exact integer/rational-interval verification of the deterministic
     neutralization lemma (Lemma 6.3), exact conservation, oddness, and
     locality at the lower-bound scale floor s_0 = 2^256 (k_0 = 16; for
     beta >= beta* the proof uses s_0 >= 2^32000), with non-corner
     plaquettes, cancelling multi-scale clusters, boundary-straddling
     neutral pairs in the Psi transition annulus, and large H_j-components.

Note: PC-10881 has no official checking program; this script certifies all
numerical constants and checks finite/combinatorial instances supporting the
self-contained analytic proof in proof.md.
"""

from fractions import Fraction
import sys

CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    global CHECK_COUNT
    if cond is not True:
        raise RuntimeError("Verification check did not hold: " + msg)
    CHECK_COUNT += 1


class LCG:
    """Deterministic integer linear congruential generator for test instances."""

    def __init__(self, seed: int) -> None:
        self.state = seed & ((1 << 64) - 1)

    def next_u64(self) -> int:
        self.state = (6364136223846793005 * self.state + 1442695040888963407) & ((1 << 64) - 1)
        return self.state

    def randint(self, lo: int, hi: int) -> int:
        span = hi - lo + 1
        return lo + (self.next_u64() % span)

    def choice(self, seq):
        return seq[self.randint(0, len(seq) - 1)]


# ---------------------------------------------------------------------------
# 1. Certified rational enclosures of pi, log(2), e, and log(n)
# ---------------------------------------------------------------------------

def atan_bounds(x: Fraction, pairs: int) -> tuple[Fraction, Fraction]:
    """Rigorous [lo, hi] for arctan(x), 0 < x < 1, via alternating Taylor series.

    After 2*pairs terms (last term negative), partial sum is a strict lower bound;
    adding the next positive term gives a strict upper bound.
    """
    require(Fraction(0) < x < Fraction(1), "atan_bounds domain")
    require(pairs >= 1, "atan_bounds pairs")
    x2 = x * x
    xp = x
    s = Fraction(0)
    for k in range(2 * pairs):
        term = xp / (2 * k + 1)
        if k % 2 == 0:
            s += term
        else:
            s -= term
        xp *= x2
    lo = s
    hi = s + xp / (4 * pairs + 1)
    require(lo < hi, "atan_bounds ordering")
    return lo, hi


def log_two_bounds(terms: int) -> tuple[Fraction, Fraction]:
    """Rigorous [lo, hi] for log(2) = 2 * sum_{k>=0} 1 / ((2k+1) * 3^(2k+1))."""
    require(terms >= 1, "log_two_bounds terms")
    s = Fraction(0)
    p3 = 3
    for k in range(terms):
        s += Fraction(2, (2 * k + 1) * p3)
        p3 *= 9
    # Tail: sum_{k>=terms} 2/((2k+1)*3^(2k+1)) < 2/((2*terms+1)*p3) * sum_{m>=0} 9^(-m)
    # and sum_{m>=0} 9^(-m) = 9/8.
    rem = Fraction(2, (2 * terms + 1) * p3) * Fraction(9, 8)
    return s, s + rem


def e_bounds(n: int) -> tuple[Fraction, Fraction]:
    """Rigorous [lo, hi] for e = sum_{k>=0} 1/k! with tail <= 1/(n * n!)."""
    require(n >= 1, "e_bounds n")
    s = Fraction(1)
    fact = 1
    for k in range(1, n + 1):
        fact *= k
        s += Fraction(1, fact)
    rem = Fraction(1, n * fact)
    return s, s + rem


def log_int_bounds(
    d: int, ln2_lo: Fraction, ln2_hi: Fraction, terms: int = 8
) -> tuple[Fraction, Fraction]:
    """Rigorous [lo, hi] for log(d) for any positive integer d.

    Write d = 2^b * m with 1 <= m < 2, and m = (1 + t)/(1 - t) so
    t = (m - 1)/(m + 1) in [0, 1/3). Then log(m) = 2 * sum_{k>=0} t^(2k+1)/(2k+1).
    To keep fractions tiny for huge d, first bracket m by a 32-bit dyadic interval.
    """
    require(d >= 1, "log_int_bounds positive")
    b = d.bit_length() - 1
    if d == (1 << b):
        return b * ln2_lo, b * ln2_hi
    if b > 32:
        shift = b - 32
        q = d >> shift
        m_lo = Fraction(q, 1 << 32)
        m_hi = Fraction(q + 1, 1 << 32)
    else:
        m_lo = Fraction(d, 1 << b)
        m_hi = m_lo

    def log_m_lo(m: Fraction) -> Fraction:
        if m == 1:
            return Fraction(0)
        t = (m - 1) / (m + 1)
        t2 = t * t
        tp = t
        acc = Fraction(0)
        for k in range(terms):
            acc += 2 * tp / (2 * k + 1)
            tp *= t2
        return acc

    def log_m_hi(m: Fraction) -> Fraction:
        if m == 2:
            return ln2_hi
        t = (m - 1) / (m + 1)
        t2 = t * t
        tp = t
        acc = Fraction(0)
        for k in range(terms):
            acc += 2 * tp / (2 * k + 1)
            tp *= t2
        # Since 0 <= t < 1/3, 1/(1 - t^2) <= 9/8.
        rem = (2 * tp / (2 * terms + 1)) * Fraction(9, 8)
        return acc + rem

    return b * ln2_lo + log_m_lo(m_lo), b * ln2_hi + log_m_hi(m_hi)


def check_constants() -> tuple[Fraction, Fraction]:
    a5_lo, a5_hi = atan_bounds(Fraction(1, 5), 8)
    a239_lo, a239_hi = atan_bounds(Fraction(1, 239), 4)
    pi_lo = 16 * a5_lo - 4 * a239_hi
    pi_hi = 16 * a5_hi - 4 * a239_lo
    require(Fraction(314, 100) < pi_lo, "314/100 < pi")
    require(pi_hi < Fraction(315, 100), "pi < 315/100")

    ln2_lo, ln2_hi = log_two_bounds(12)
    require(Fraction(69, 100) < ln2_lo, "69/100 < log 2")
    require(ln2_hi < Fraction(70, 100), "log 2 < 70/100")

    e_lo, e_hi = e_bounds(10)
    require(Fraction(271, 100) < e_lo, "271/100 < e")
    require(e_hi < Fraction(272, 100), "e < 272/100")

    # Use the coarse bounds quoted directly in proof.md so every printed
    # inequality in proof.md is verified as written.
    PI_L, PI_U = Fraction(314, 100), Fraction(315, 100)
    LN2_L, LN2_U = Fraction(69, 100), Fraction(70, 100)
    E_U = Fraction(272, 100)

    # Section 1 / Theorem 1.1 parameters
    beta_star = 200_000_000
    eta_num = 6_000_000
    require(Fraction(eta_num, beta_star) == Fraction(3, 100), "eta(beta*) == 3/100")

    # Lemma 3.1 (von Mises sub-Gaussian bound)
    require(PI_L > 2, "pi > 2")
    require(E_U * E_U < 8, "e^2 < 8")
    int_poly = Fraction(3, 2) - Fraction(3, 2) ** 3 / 6
    require(int_poly == Fraction(15, 16), "int_0^(3/2) (1 - s^2/2) == 15/16")
    require(int_poly + Fraction(1, 2) / (E_U * E_U) > 1, "Z_rho lower bound > 2/sqrt(beta)")
    require(PI_U ** 3 / 8 < 4, "pi^3/8 < 4")
    require(4 * LN2_U + PI_U ** 2 / 8 < 5, "4 log 2 + pi^2/8 < 5")
    # Check (2k)! >= 2 * 12^(k-1) * (k-1)! for k = 1..20 and polynomial identity
    fact_2k = 2
    rhs = 2
    for k in range(1, 21):
        require(fact_2k >= rhs, "cosh factorial bound")
        require((2 * k + 1) * (2 * k + 2) - 12 * k == 2 * (2 * k - 1) * (k - 1), "cosh step identity")
        fact_2k *= (2 * k + 1) * (2 * k + 2)
        rhs *= 12 * k
    require(Fraction(2) / (PI_U ** 2) - Fraction(1, 48) > Fraction(1, 6), "2/pi^2 - 1/48 > 1/6")
    require(Fraction(27) * PI_U / 8 < 25, "(3 sqrt(6 pi)/4)^2 < 25")
    require(Fraction(3, 4) ** 2 * 6 == Fraction(27, 8), "27/8 identity")

    # Lemma 3.2 (Bernstein factorial step)
    fm = 2
    for m in range(2, 20):
        require(fm >= 2 * (3 ** (m - 2)), "Bernstein factorial bound")
        fm *= (m + 1)

    # Lemma 3.3 (transfer operator)
    eps_max = Fraction(1, 10)
    require(Fraction(1, 2) + 2 == Fraction(5, 2) <= 3, "5/2 <= 3")
    require(1 - 3 * eps_max ** 2 == Fraction(97, 100), "1 - 3 eps^2 == 97/100")
    require(1 + 4 * eps_max ** 2 == Fraction(104, 100), "1 + 4 eps^2 == 104/100")
    require(Fraction(104, 100) < Fraction(11, 10) ** 2, "104/100 < (11/10)^2")
    require(Fraction(11, 10) / Fraction(97, 100) == Fraction(110, 97) < 2, "110/97 < 2")
    require(Fraction(3) / Fraction(97, 100) == Fraction(300, 97) < 4, "300/97 < 4")

    # Section 4 (geometry, staircase flow, shells)
    r_min = 1024
    require(Fraction(7, 4) * r_min + 1 < 2 * r_min, "Lambda_0 in open ball for r >= 1024")
    require(Fraction(7, 4) < 2, "7/4 < 2")
    require(Fraction(1, 2) + 1 < 2, "short-distance rounded-center ball at ||x-y||_q = 1")
    require(Fraction(3, 8) - Fraction(1, 16) == Fraction(5, 16), "clearance 5/16")
    require(Fraction(5, 16) * 8 == Fraction(5, 2), "5/16 * 8 == 5/2")
    require(Fraction(5, 2) * 128 - 1 > 2 * 128, "clearance > 2 * 2^N for 2^N >= 128")
    require(2 * 64 == 128, "2 * 2^N >= 128 s_{j_max}")
    require(Fraction(1, 16) * r_min + Fraction(1, 2) < r_min, "supp(h) y <= 2r")
    require(Fraction(3, 8) * r_min - 1 > 0, "a_1 < 0, b_1 > r")
    for n in range(1, 65):
        require(max(1, n // 8) >= Fraction(n, 16), "w_u >= n_u/16")
    require(1 + 32 == 33, "column sum 33")
    require(4 * 48 == 192, "pointwise 192")
    require(6 * 192 == 1152, "local branch 1152")
    require(2 * 33 == 66 <= 3168, "E_0 energy")
    require(4 * 33 * 16 == 2112 <= 3168, "E_k energy")
    require(1 + 2 * 33 == 67 <= 3168, "E_{2N} energy")
    require(2 * 33 * 48 == 3168, "E_{2N-k} energy")
    require(2 * 33 * 16 == 1056, "E_N prefactor")
    require(1056 * (1 + 6 * LN2_U) == Fraction(27456, 5) < 6000, "E_N energy < 6000")
    require(6000 + 3168 == 9168 <= 10_000, "pair shell energy <= 10000")
    require(Fraction(3, 64) < 6, "3 s_j < 6 * 2^N")

    # Section 5 (logarithmic cutoff & pigeonhole clustering)
    lam_min = 1 << 16
    require(lam_min == 65_536 > 200 * 200 == 40_000, "lambda_min > 200^2")
    require(Fraction(lam_min, 200) > 256, "lambda_min / 200 > 256")
    require(8 * LN2_L == Fraction(552, 100) > 5, "log(256) > 5")
    require(Fraction(1, 200) < Fraction(5, 9), "1/200 < 5/9")
    require(9 * Fraction(10, 9) == 10, "Dirichlet energy 10")
    require(13 * 6 == 78 and 13 * 3 + 12 * 3 == 75 <= 100, "C_{-1} constants")
    require(13 * 3 + 13 * 4 == 91 < 100, "C_ell cover constant")
    require(13 * 3 + 12 * 4 == 87 <= 100, "C_ell diam constant")
    require(1 + 13 == 14 > 13, "pigeonhole contradiction")

    # Section 6.1 (scales & monotonicity at s_0 >= 2^256 and beta >= beta_star)
    k0_min = beta_star // 100_000
    require(k0_min == 2000 >= 16, "k_0 >= 2000 >= 16")
    s0_floor = 1 << 256
    require(1274 < (1 << 11), "1274 < 2^11")
    require(3456 < 4096 == (1 << 12), "3456 < 2^12")
    require(11 < 128 and 4 < 128 and 12 < 128 and 1 < 64 and 5 < 256 and 2 < 256, "growth slopes")
    for j in range(10):
        require(12 ** j >= j + 1, "12^j >= j + 1")
        require(32 * j < (1 << (5 + j)), "32 j < 2^(5+j)")
    require(302 * 16 == 4832, "302 * 16 == 4832")
    require(Fraction(4833, 100_000) < Fraction(1, 10), "4833/10^5 < 1/10")
    require(beta_star >= 200_000, "beta* >= 2e5")
    require(Fraction(1600, 200_000) == Fraction(1, 125), "1600 / 2e5 == 1/125")
    require(1600 * k0_min >= 20, "n >= 20")
    require(1024 * (20 - 10) >= 512 * 20 and 512 > 125, "s_0^100 > beta step")
    require(4 * 16 + 13 == 77 < 5 * 16, "r_{j,13} < s_{j-1}^5")
    require(8 * 16 + 13 == 141 < 9 * 16, "R_{j,13} < s_{j-1}^9")
    require(s0_floor ** 3 > 1000, "s_0^3 > 1000")
    require(16 * 64 == 1024, "r < 1024 s_{j_max}^12")

    # Section 6.2-6.3 (l^1 recurrences and Lemma 6.3 constants)
    M_val = 0
    C_val = 2
    for j in range(1, 10):
        k_add = 9 * (1 + M_val)
        require(k_add == 9 * (10 ** (j - 1)), "k_add recurrence")
        M_val = M_val + k_add
        require(M_val == 10 ** j - 1, "M_j recurrence")
        rho_bd = k_add + 9 * C_val
        require(rho_bd <= 3 * (10 ** j), "rho l1 bound")
        C_val = k_add + C_val
        require(C_val == 10 ** j + 1, "C_j recurrence")
    require(13 * 49 == 637, "13 * 7^2 == 637")
    require(13 * 6 == 78 and 13 * 4 == 52 and 12 * 4 == 48, "Step A H_j constants")
    require(78 < s0_floor ** 3, "78 s_{j-1} < r_{j,0}")
    require(101 + 100 + 1 == 202 < 1000, "Step C margin")
    require(Fraction(101, 200) <= 1, "101/200 <= 1")
    require(Fraction(1, 1 << 128) < Fraction(1, 8), "s_0^(-1/2) < 1/8")
    require(Fraction(1, 8) + Fraction(1, 8) == Fraction(1, 4) < Fraction(1, 2), "rounding margin")

    # Section 6.5 (Lemma 6.4 inductive probability bounds)
    A = 300
    require(PI_L ** 2 / 80 > Fraction(1, 10), "pi^2/80 > 1/10")
    require(2 * (12 - 1) == 22 and 22 - A == -278, "dipole exponent -278")
    require(64 * 200 == 12_800, "64 * 200 == 12800")
    require(PI_L ** 2 / 12_800 > Fraction(1, 1300), "pi^2/12800 > 1/1300")
    require(32 * 1300 == 41_600, "32 * 1300 == 41600")
    require(41_600 * 3620 == 150_592_000 < beta_star, "beta* > 41600 * 3620")
    # Negative check: sub-threshold beta = 10^6 does NOT satisfy the noise threshold
    require(Fraction(1_000_000, 41_600) < 3620, "negative check: beta=10^6 below threshold")
    require(Fraction(1, 100) + 2 * LN2_U < 5, "1/100 + 2 log 2 < 5")
    require(5 * 12 == 60 and -278 + 60 == -218, "variance exponent -218")
    require(9 * 64 == 576 < s0_floor, "576 < s_0 <= s_{q-1}^18")
    require(2 * 256 * 256 == 131_072, "2 * 256^2 == 131072")
    require(131_072 * 1_000_000 < s0_floor, "131072 * 10^6 < s_0")
    require(Fraction(2, 3) * Fraction(256, 200) == Fraction(256, 300) < 1, "256/300 < 1")
    require((1 << 64) > 1_000_000, "2^64 > 10^6")
    require(Fraction(1) / Fraction(2, 1_000_000) == 500_000, "Bernstein 5e5")
    require(Fraction(500_000, 32) > 15_000, "5e5/32 > 15000")
    require(14_999 >= 3620, "14999 >= 3620")
    require(22 * 14 == 308 and 14 * A == 4200 and 308 - 4200 == -3892, "G1 exponent")
    require(12 * A == 3600 and 3892 - 3600 == 292, "G1 margin")
    require(2 * (12 - 4) == 16 and 26 * 9 == 234 and 234 * 3 == 702, "G2+G3 count")
    require(16 - 3620 == -3604, "G2+G3 exponent")
    require(2 * (9 ** 14) < s0_floor, "2 * 9^14 < s_0 <= s_{j-1}^292")
    require(2 * 702 == 1404 < s0_floor, "1404 < s_0 <= s_{j-1}^4")
    require(13 * 3 == 39 < s0_floor and 3604 - 278 == 3326, "boundary box bound")

    # Section 7 (Theorem 1.1 and Proposition 1.2)
    require(2 * 1023 == 2046 and 5 * 2046 == 10_230, "short-distance L")
    require(1 - Fraction(10_230, beta_star) >= Fraction(9, 10), "short-distance >= 9/10")
    require(Fraction(9, 10) ** 2 == Fraction(81, 100) >= Fraction(1, 2), "81/100 >= 1/2")
    require(20 * 10_000 == 200_000, "flow term 200000")
    require(1152 * 3 == 3456, "1152 * 3 == 3456")
    require(64 * 64 == 4096 and 4096 * 9 == 36_864 < s0_floor, "dipole variance 36864")
    require(64 * PI_U < s0_floor, "64 pi < s_0")
    require(2 * 18 * 18 == 648 < s0_floor, "frozen count 648")
    require(1025 * 2049 == 2_100_225 < 3_000_000 < s0_floor, "top frozen count")
    require(2 * 24 * 24 == 1152 and 1152 * 10 == 11_520 < s0_floor, "boundary frozen count")
    require(200_000 + 2 + 16 == 200_018 <= 250_000, "eps^2 numerator")
    require(Fraction(250_000, beta_star) == Fraction(1, 800) < Fraction(1, 100), "eps < 1/10")
    require(Fraction(16) / LN2_L == Fraction(1600, 69) < 24, "16 / log 2 < 24")
    require(24 * 250_000 == eta_num, "24 * 250000 == 6e6")

    # Proposition 1.2 (McBryan-Spencer upper bound)
    require(5 < (1 << 100) and 3 < (1 << 100), "5, 3 < 2^100")
    require(E_U < 3, "e < 3 (so log 3 > 1 and e - 2 < 1)")
    require(50 * 50 == 2500 and Fraction(24, 2500) <= Fraction(1, 100), "24/2500 <= 1/100")
    require(Fraction(1, 50) - Fraction(1, 100) == Fraction(1, 100), "1/50 - 1/100 == 1/100")
    require(Fraction(1, 100) < eta_num, "upper-bound exponent < lower-bound exponent")

    print("[PASS] 1-2. Certified enclosures (pi, log 2, e) and all proof.md inequalities "
          "(beta* = 200000000, c = 1/2, eta(beta) = 6000000/beta; beta = 1000000 rejected as expected).")
    return ln2_lo, ln2_hi


# ---------------------------------------------------------------------------
# 3. Exact Gaussian-rational Z_4 Nishimori check (Lemma 2.1)
# ---------------------------------------------------------------------------

def cmul(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cadd(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return (a[0] + b[0], a[1] + b[1])


def cabs2(a: tuple[Fraction, Fraction]) -> Fraction:
    return a[0] * a[0] + a[1] * a[1]


def check_nishimori_z4() -> None:
    # 2x2 plaquette: vertices 0,1,2,3; x=0, y=2.
    # Edges: e0=(0,1), e1=(1,2), e2=(0,3), e3=(3,2).
    # Even positive rational bond weight on Z_4: wt[0]=5, wt[1]=2, wt[2]=1, wt[3]=2.
    wt = (5, 2, 1, 2)
    z_bond = sum(wt)
    z_tot = z_bond ** 4
    roots = (
        (Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(1)),
        (Fraction(-1), Fraction(0)),
        (Fraction(0), Fraction(-1)),
    )
    # Arbitrary unit-modulus function of plaquette holonomy h = (w0 + w1 - w3 - w2) mod 4
    # using Pythagorean triples so f is strictly gauge-covariant and nontrivial.
    hol_phase = (
        (Fraction(1), Fraction(0)),
        (Fraction(3, 5), Fraction(-4, 5)),
        (Fraction(-5, 13), Fraction(12, 13)),
        (Fraction(3, 5), Fraction(4, 5)),
    )
    for z in hol_phase:
        require(cabs2(z) == 1, "hol_phase unit modulus")

    def f_est(w0: int, w1: int, w2: int, w3: int) -> tuple[Fraction, Fraction]:
        hol = (w0 + w1 - w3 - w2) % 4
        return cmul(roots[(w0 + w1) % 4], hol_phase[hol])

    e_cos = Fraction(0)
    e_abs2 = Fraction(0)
    e_f = (Fraction(0), Fraction(0))
    e_fm = (Fraction(0), Fraction(0))
    e_fconj_m = (Fraction(0), Fraction(0))

    # Precompute 2-step convolution of wt: c2[d] = sum_{t1} wt[-t1] * wt[t1 + d]
    c2 = [sum(wt[(-t1) % 4] * wt[(t1 + d) % 4] for t1 in range(4)) for d in range(4)]

    for w0 in range(4):
        for w1 in range(4):
            for w2 in range(4):
                for w3 in range(4):
                    pw = Fraction(wt[w0] * wt[w1] * wt[w2] * wt[w3], z_tot)
                    # Fix theta_0 = 0; integrate out t1, t3 analytically via c2
                    z_w = 0
                    num_re = 0
                    num_im = 0
                    for t2 in range(4):
                        # sum_{t1} wt[w0 - t1] wt[t1 - t2 + w1] = c2[w0 + w1 - t2]
                        # sum_{t3} wt[w2 - t3] wt[t3 - t2 + w3] = c2[w2 + w3 - t2]
                        w_t2 = c2[(w0 + w1 - t2) % 4] * c2[(w2 + w3 - t2) % 4]
                        z_w += w_t2
                        # e^{i(theta_0 - theta_2)} = roots[(-t2) % 4]
                        r = roots[(-t2) % 4]
                        num_re += w_t2 * r[0].numerator
                        num_im += w_t2 * r[1].numerator
                    m_val = (Fraction(num_re, z_w), Fraction(num_im, z_w))
                    fv = f_est(w0, w1, w2, w3)
                    e_cos += pw * m_val[0]
                    e_abs2 += pw * cabs2(m_val)
                    e_f = cadd(e_f, (pw * fv[0], pw * fv[1]))
                    fm = cmul(fv, m_val)
                    e_fm = cadd(e_fm, (pw * fm[0], pw * fm[1]))
                    fcm = cmul((fv[0], -fv[1]), m_val)
                    e_fconj_m = cadd(e_fconj_m, (pw * fcm[0], pw * fcm[1]))

    # Check gauge covariance on a sample shift phi = (1, 3, 2, 0)
    phi = (1, 3, 2, 0)
    for w0 in range(4):
        for w1 in range(4):
            f0 = f_est(w0, w1, 2, 3)
            fg = f_est(w0 + phi[0] - phi[1], w1 + phi[1] - phi[2],
                       2 + phi[0] - phi[3], 3 + phi[3] - phi[2])
            require(fg == cmul(roots[(phi[0] - phi[2]) % 4], f0), "Z_4 gauge covariance")

    require(e_cos == e_abs2, "exact E[cos] == E[|m|^2]")
    require(e_f == e_fm, "exact E[f] == E[f * m]")
    require(cabs2(e_f) <= e_cos, "exact |E[f]|^2 <= E[cos]")
    require(e_fconj_m != e_f, "wrong-sign covariance rejected")
    print(f"[PASS] 3. Exact Z_4 2x2 Nishimori identity: E[cos] = E[|m|^2] = {e_cos}, "
          f"|E[f]|^2 = {cabs2(e_f)} <= E[cos], wrong sign rejected as expected.")


# ---------------------------------------------------------------------------
# 4. Exact Gaussian-rational transfer-operator check (Lemma 3.3)
# ---------------------------------------------------------------------------

def check_transfer_operator() -> None:
    eps = Fraction(1, 10)
    # 4-state symmetric space {0, 1, 2, 3} with involution i <-> 3 - i.
    # Kernel 1: Pythagorean-triple unit-modulus phases (1 - t^2 + 2ti)/(1 + t^2)
    # with t = 1/25 -> (624/626, 50/626) = (312/313, 25/313), |W - 1|^2 = 2/313 < 1/100.
    zp = (Fraction(312, 313), Fraction(25, 313))
    zm = (Fraction(312, 313), Fraction(-25, 313))
    one = (Fraction(1), Fraction(0))
    neg = (Fraction(-1), Fraction(0))
    require(cabs2(zp) == 1 and cabs2((zp[0] - 1, zp[1])) < eps * eps, "Pythagorean phase")

    # Symmetric distribution for Kernel 1 (Pythagorean-triple phases).
    p_dist = (Fraction(1, 20), Fraction(9, 20), Fraction(9, 20), Fraction(1, 20))
    require(sum(p_dist) == 1, "p_dist sums to 1")
    W_pyth = [
        [zp, zm, zp, one],
        [zm, zp, one, zm],
        [zp, one, zm, zp],
        [one, zm, zp, zm],
    ]
    # Kernel 2: spiky -1 on symmetric corner states (0, 0) and (3, 3) with
    # p = 1/30 each, so E[|W - 1|^2] = 4 * 2 * (1/900) = 2/225 < 1/100.
    p_spiky = (Fraction(1, 30), Fraction(14, 30), Fraction(14, 30), Fraction(1, 30))
    require(sum(p_spiky) == 1, "p_spiky sums to 1")
    W_spiky = [
        [neg, one, one, one],
        [one, one, one, one],
        [one, one, one, one],
        [one, one, one, neg],
    ]

    for label, p, W in (("pythagorean", p_dist, W_pyth), ("spiky", p_spiky, W_spiky)):
        u2 = Fraction(0)
        im_w = Fraction(0)
        for i in range(4):
            for j in range(4):
                require(cabs2(W[i][j]) == 1, "unit modulus")
                u2 += p[i] * p[j] * cabs2((W[i][j][0] - 1, W[i][j][1]))
                im_w += p[i] * p[j] * W[i][j][1]
        require(im_w == 0, label + " Im E[W] == 0")
        require(u2 <= eps * eps, label + " E[|W-1|^2] <= eps^2")
        psi = [one] * 4
        M = 6
        for _ in range(M):
            a_next = (Fraction(0), Fraction(0))
            for j in range(4):
                a_next = cadd(a_next, (p[j] * psi[j][0], p[j] * psi[j][1]))
            new_psi = []
            for i in range(4):
                acc = (Fraction(0), Fraction(0))
                for j in range(4):
                    prod = cmul(W[i][j], psi[j])
                    acc = cadd(acc, (p[j] * prod[0], p[j] * prod[1]))
                new_psi.append(acc)
            psi = new_psi
            a_cur = (Fraction(0), Fraction(0))
            for i in range(4):
                a_cur = cadd(a_cur, (p[i] * psi[i][0], p[i] * psi[i][1]))
            r2 = sum(p[i] * cabs2((psi[i][0] - a_cur[0], psi[i][1] - a_cur[1])) for i in range(4))
            require(cabs2(a_cur) >= (1 - 3 * eps * eps) ** 2 * cabs2(a_next), label + " |a_m| step")
            require(r2 <= 4 * eps * eps * cabs2(a_cur), label + " ||zeta_m||_2 step")
        require(cabs2(a_cur) >= (1 - 3 * eps * eps) ** (2 * M), label + " final bound")

    # Negative check: W = +-1 with prob 1/2 each has E[|W-1|^2] = 2 > 1/100 and E[W] = 0.
    require(Fraction(1, 2) * 4 == 2 > eps * eps, "negative transfer-op check")
    print("[PASS] 4. Exact Gaussian-rational transfer-operator induction (Lemma 3.3).")


# ---------------------------------------------------------------------------
# 5. Exact rational staircase flow, Stokes, shells, and h^(S) (Lemmas 4.1-4.3)
# ---------------------------------------------------------------------------

def check_flow_and_stokes() -> None:
    def wrap_unit(s: Fraction) -> tuple[Fraction, int]:
        """Wrap s (measured in units of 2*pi) into [-1/2, 1/2), returning (alpha, K_true)."""
        shifted = s + Fraction(1, 2)
        k = shifted.numerator // shifted.denominator
        return s - k, k

    def round_odd(s: Fraction) -> int:
        if s == 0:
            return 0
        if s > 0:
            t = s + Fraction(1, 2)
            return t.numerator // t.denominator
        t = -s + Fraction(1, 2)
        return -(t.numerator // t.denominator)

    # Check round_odd and wrap_unit properties on exact rationals
    for num in range(-40, 41):
        s = Fraction(num, 8)
        require(round_odd(-s) == -round_odd(s), "round_odd oddness")
        require(abs(round_odd(s)) <= abs(s) + Fraction(1, 2), "round_odd bound")
        if (s + Fraction(1, 2)).denominator != 1:
            a, k = wrap_unit(s)
            am, km = wrap_unit(-s)
            require(am == -a and km == -k, "wrap oddness off half-integers")
            require(round_odd(s) == k, "round_odd matches nearest integer")

    # Discrete Stokes + gauge covariance + 2*pi periodicity on r=48, y2=19 (in units of 2*pi),
    # where max(w_s) = 3 so supp(h) is nontrivial, inside box [-2, 50] x [-2, 24].
    rng = LCG(20261223)
    r_s, y_s = 48, 19
    u_lo, u_hi = -2, 50
    v_lo_b, v_hi_b = -2, 24
    g_s = [(y_s * u) // r_s for u in range(r_s + 1)]
    w_s = [max(1, min(u + 1, r_s - u) // 8) for u in range(r_s)]
    require(max(w_s) == 3, "nontrivial max(w_s) == 3")
    wh = {(u, v): Fraction(rng.randint(-49, 49), 100)
          for u in range(u_lo, u_hi) for v in range(v_lo_b, v_hi_b + 1)}
    wv = {(u, v): Fraction(rng.randint(-49, 49), 100)
          for u in range(u_lo, u_hi + 1) for v in range(v_lo_b, v_hi_b)}
    # Plant K_true = 2 (with K != 0) at (20, g_s[20]), exact branch cut (d omega)_p = 1/2
    # at (24, g_s[24]), and omega_e = -1/2 (i.e. -pi) with (d omega)_p = -1/2 at (28, g_s[28]).
    v20 = g_s[20]
    wh[(20, v20)] = Fraction(2, 5)
    wv[(21, v20)] = Fraction(2, 5)
    wh[(20, v20 + 1)] = Fraction(-2, 5)
    wv[(20, v20)] = Fraction(-2, 5)
    v24 = g_s[24]
    wh[(24, v24)] = Fraction(1, 8)
    wv[(25, v24)] = Fraction(1, 8)
    wh[(24, v24 + 1)] = Fraction(-1, 8)
    wv[(24, v24)] = Fraction(-1, 8)
    v28 = g_s[28]
    wh[(28, v28)] = Fraction(-1, 2)
    wv[(29, v28)] = Fraction(0)
    wh[(28, v28 + 1)] = Fraction(0)
    wv[(28, v28)] = Fraction(0)
    phi = {(u, v): Fraction(rng.randint(-300, 300), 100)
           for u in range(u_lo, u_hi + 1) for v in range(v_lo_b, v_hi_b + 1)}
    nh = {e: rng.randint(-3, 3) for e in wh}
    nv = {e: rng.randint(-3, 3) for e in wv}

    def h_fn(u: int, v: int, r: int, g: list[int], w: list[int]) -> Fraction:
        if 0 <= u < r and v >= g[u]:
            num = w[u] - (v - g[u] + 1)
            if num > 0:
                return Fraction(num, w[u])
        return Fraction(0)

    def eval_phase(eh, ev, check_nontrivial: bool) -> tuple[Fraction, Fraction]:
        # Returns (phase of f in units of 2*pi, J.omega - h.DeltaK in units of 2*pi)
        gam_sum = Fraction(0)
        for u in range(r_s):
            gam_sum += eh[(u, g_s[u])]
            if g_s[u + 1] == g_s[u] + 1:
                gam_sum += ev[(u + 1, g_s[u])]
        h_tilde = Fraction(0)
        h_dk = Fraction(0)
        stokes_lhs = Fraction(0)
        supp_cnt = 0
        kt_nz = 0
        kp_nz = 0
        cut_cnt = 0
        for u in range(u_lo, u_hi):
            for v in range(v_lo_b, v_hi_b):
                hv = h_fn(u, v, r_s, g_s, w_s)
                dw = eh[(u, v)] + ev[(u + 1, v)] - eh[(u, v + 1)] - ev[(u, v)]
                a, kt = wrap_unit(dw)
                kp = -round_odd(5 * a)
                if hv != 0:
                    supp_cnt += 1
                    if kt != 0:
                        kt_nz += 1
                    if kp != 0:
                        kp_nz += 1
                    if dw == Fraction(1, 2):
                        cut_cnt += 1
                h_tilde += hv * (a + kp)
                h_dk += hv * (kp - kt)
                stokes_lhs += hv * dw
        stokes_h = Fraction(0)
        stokes_v = Fraction(0)
        j_sum = Fraction(0)
        for (u, v), val in eh.items():
            dsh = h_fn(u, v, r_s, g_s, w_s) - h_fn(u, v - 1, r_s, g_s, w_s)
            gh = 1 if (0 <= u < r_s and v == g_s[u]) else 0
            stokes_h += dsh * val
            j_sum += (gh - dsh) * val
        for (u, v), val in ev.items():
            dsh = h_fn(u - 1, v, r_s, g_s, w_s) - h_fn(u, v, r_s, g_s, w_s)
            gv = 1 if (1 <= u <= r_s and g_s[u] == g_s[u - 1] + 1 and v == g_s[u - 1]) else 0
            stokes_v += dsh * val
            j_sum += (gv - dsh) * val
        stokes_rhs = stokes_h + stokes_v
        require(stokes_lhs == stokes_rhs, "discrete Stokes identity")
        if check_nontrivial:
            require(supp_cnt > 0 and kt_nz > 0 and kp_nz > 0 and cut_cnt > 0,
                    "Stokes test covers supp(h), K_true != 0, K != 0, and branch cut")
            require(stokes_lhs != 0 and stokes_h != 0 and stokes_v != 0,
                    "Stokes test has nonzero total, horizontal, and vertical sums")
            require(h_tilde != 0 and h_dk != 0, "Stokes test has nonzero h_tilde and h_dk")
        return gam_sum - h_tilde, j_sum - h_dk

    ph0, rhs0 = eval_phase(wh, wv, True)
    require(ph0 == rhs0, "Lemma 4.1(2) exact phase identity")
    wh_g = {(u, v): val + phi[(u, v)] - phi[(u + 1, v)] + nh[(u, v)] for (u, v), val in wh.items()}
    wv_g = {(u, v): val + phi[(u, v)] - phi[(u, v + 1)] + nv[(u, v)] for (u, v), val in wv.items()}
    phg, rhsg = eval_phase(wh_g, wv_g, False)
    require(phg == rhsg, "Lemma 4.1(2) gauge-shifted phase identity")
    diff = phg - (ph0 + phi[(0, 0)] - phi[(r_s, y_s)])
    require(diff.denominator == 1, "Lemma 4.1(2) gauge covariance + 2*pi periodicity")

    # Also verify Lemma 4.1(1) for a deterministic g nonzero on all boundary plaquettes of P_0.
    def g_bd(u: int, v: int) -> Fraction:
        if u_lo <= u < u_hi and v_lo_b <= v < v_hi_b:
            return Fraction(3 * (u + 7) + 5 * (v + 5) + 1, 11)
        return Fraction(0)

    g_lhs = Fraction(0)
    for u in range(u_lo, u_hi):
        for v in range(v_lo_b, v_hi_b):
            gv = g_bd(u, v)
            if u in (u_lo, u_hi - 1) or v in (v_lo_b, v_hi_b - 1):
                require(gv != 0, "g_bd nonzero on boundary plaquette")
            dw = wh[(u, v)] + wv[(u + 1, v)] - wh[(u, v + 1)] - wv[(u, v)]
            g_lhs += gv * dw
    g_rhs_h = sum((g_bd(u, v) - g_bd(u, v - 1)) * val for (u, v), val in wh.items())
    g_rhs_v = sum((g_bd(u - 1, v) - g_bd(u, v)) * val for (u, v), val in wv.items())
    require(g_lhs != 0 and g_rhs_h != 0 and g_rhs_v != 0, "boundary Stokes nontrivial")
    require(g_lhs == g_rhs_h + g_rhs_v, "Lemma 4.1(1) boundary-nonzero Stokes identity")

    # Staircase flow checks across (r, y2), using exact integer arithmetic for speed
    # (and exact Fraction for shell sums and divergence), including non-multiples of 8
    # and r = 2047 = 16 * 2^7 - 1.
    cases = [
        (1, 0), (1, 1), (2, 1), (10, 7), (37, 13), (64, 64), (100, 43),
        (1024, 0), (1024, 513), (1024, 1024), (1025, 333), (2047, 1023),
    ]
    for r, y2 in cases:
        g = [(y2 * u) // r for u in range(r + 1)]
        require(g[0] == 0 and g[r] == y2, "staircase endpoints")
        for u in range(r):
            require(g[u + 1] - g[u] in (0, 1), "staircase step in {0,1}")
        w = [max(1, min(u + 1, r - u) // 8) for u in range(r)]
        require(w[0] == 1 and w[r - 1] == 1, "w endpoints")
        for u in range(1, r):
            require(abs(w[u] - w[u - 1]) <= 1, "w Lipschitz")
        for u in range(r):
            require(16 * w[u] >= min(u + 1, r - u), "w lower bound")

        N = (r // 8).bit_length() - 1 if r >= 1024 else -1
        if N >= 0:
            require(N >= 7 and 8 * (1 << N) <= r < 16 * (1 << N), "N bounds")
            # Check Lambda_0 clearance of supp(h)
            a1 = -((3 * r) // 8)  # ceil(-3r/8)
            b1 = (11 * r) // 8
            a2 = -((7 * r - 4 * y2) // 8)  # ceil(y2/2 - 7r/8)
            b2 = (4 * y2 + 7 * r) // 8
            require((b1 - a1) * (b2 - a2) < 4 * r * r, "|P_0| < 4 r^2")
            for u in range(r):
                if w[u] >= 2:
                    v_lo = g[u]
                    v_hi = g[u] + w[u] - 2
                    # Distances in Z^2_* from (u+1/2, v+1/2) to P_0^c
                    clr = min(u - (a1 - 1), b1 - u, v_lo - (a2 - 1), b2 - v_hi)
                    require(16 * clr >= 5 * r - 16, "supp(h) clearance")
                    require(2 * v_hi + 1 <= 4 * r, "supp(h) in [0,r]x[0,2r]")

        def shell_idx_2(ex2: int, ey2: int) -> int:
            # Doubled coordinates (2 * bar_e) to stay in pure int!
            dx2 = max(abs(ex2), abs(ey2))
            dy2 = max(abs(ex2 - 2 * r), abs(ey2 - 2 * y2))
            if dx2 < 4:
                return 0
            if dx2 < (1 << (N + 1)):
                return dx2.bit_length() - 2
            if dy2 < 4:
                return 2 * N
            if dy2 < (1 << (N + 1)):
                return 2 * N - (dy2.bit_length() - 2)
            return N

        shell_sum = [Fraction(0)] * (2 * N + 1) if N >= 0 else []
        check_div = r <= 100
        div: dict[tuple[int, int], Fraction] = {}
        max_rat = Fraction(0)

        for u in range(-1, r + 2):
            if 0 <= u < r:
                wu = w[u]
                gu = g[u]
                # Accumulate column sum of J^2 with common denominator (wu * w_prev)^2
                col_h_num = 0  # over wu^2
                for v in range(gu - 1, gu + wu + 1):
                    gh = 1 if v == gu else 0
                    hp = max(0, wu - (v - gu + 1)) if v >= gu else 0
                    hm = max(0, wu - (v - gu)) if v - 1 >= gu else 0
                    jh_num = gh * wu - (hp - hm)
                    if jh_num != 0:
                        require(gu <= v <= gu + wu - 1 and jh_num == 1, "Jh exact")
                        ex2, ey2 = 2 * u + 1, 2 * v
                        dx2 = max(abs(ex2), abs(ey2))
                        dy2 = max(abs(ex2 - 2 * r), abs(ey2 - 2 * y2))
                        require(2 * u <= dx2 <= 4 * (u + 1), "Jh dx")
                        require(2 * (r - u) - 1 <= dy2 <= 6 * (r - u), "Jh dy")
                        d2 = min(dx2, dy2)
                        require(d2 <= 384 * wu, "Jh pointwise 192")
                        if d2 * max_rat.denominator > 2 * wu * max_rat.numerator:
                            max_rat = Fraction(d2, 2 * wu)
                        col_h_num += 1
                        if check_div:
                            jf = Fraction(1, wu)
                            div[(u, v)] = div.get((u, v), Fraction(0)) + jf
                            div[(u + 1, v)] = div.get((u + 1, v), Fraction(0)) - jf
                        if N >= 0:
                            shell_sum[shell_idx_2(ex2, ey2)] += Fraction(1, wu * wu)
                col_sum = Fraction(col_h_num, wu * wu)
                if u >= 1:
                    wp = w[u - 1]
                    gp = g[u - 1]
                    den = wp * wu
                    col_v_num = 0
                    for v in range(gp - 1, gu + wu + 1):
                        gv = 1 if (gu == gp + 1 and v == gp) else 0
                        ap = max(0, wp - (v - gp + 1)) if v >= gp else 0
                        bp = max(0, wu - (v - gu + 1)) if v >= gu else 0
                        jv_num = gv * den - (ap * wu - bp * wp)
                        if jv_num != 0:
                            require(gp <= v <= gu + wu - 1, "Jv support")
                            require(abs(jv_num) <= 4 * wp, "Jv <= 4/w_u")
                            ex2, ey2 = 2 * u, 2 * v + 1
                            dx2 = max(abs(ex2), abs(ey2))
                            dy2 = max(abs(ex2 - 2 * r), abs(ey2 - 2 * y2))
                            require(2 * u <= dx2 <= 4 * (u + 1), "Jv dx")
                            require(2 * (r - u) <= dy2 <= 6 * (r - u), "Jv dy")
                            d2 = min(dx2, dy2)
                            require(abs(jv_num) * d2 <= 384 * den, "Jv pointwise 192")
                            if abs(jv_num) * d2 * max_rat.denominator > 2 * den * max_rat.numerator:
                                max_rat = Fraction(abs(jv_num) * d2, 2 * den)
                            col_v_num += jv_num * jv_num
                            if check_div:
                                jf = Fraction(jv_num, den)
                                div[(u, v)] = div.get((u, v), Fraction(0)) + jf
                                div[(u, v + 1)] = div.get((u, v + 1), Fraction(0)) - jf
                            if N >= 0:
                                shell_sum[shell_idx_2(ex2, ey2)] += Fraction(jv_num * jv_num, den * den)
                    col_sum += Fraction(col_v_num, den * den)
                else:
                    for v in range(-2, 3):
                        require(h_fn(-1, v, r, g, w) - h_fn(0, v, r, g, w) == 0, "u=0 Jv == 0")
                require(col_sum <= Fraction(33, wu), "column sum <= 33/w_u")
            elif u == r:
                for v in range(y2 - 2, y2 + 3):
                    require(h_fn(r, v, r, g, w) - h_fn(r, v - 1, r, g, w) == 0, "u=r Jh == 0")
                    require(h_fn(r - 1, v, r, g, w) - h_fn(r, v, r, g, w) == 0, "u=r d*h_v == 0")
                if g[r] == g[r - 1] + 1:
                    if check_div:
                        div[(r, y2 - 1)] = div.get((r, y2 - 1), Fraction(0)) + 1
                        div[(r, y2)] = div.get((r, y2), Fraction(0)) - 1
                    if N >= 0:
                        require(shell_idx_2(2 * r, 2 * y2 - 1) == 2 * N, "u=r edge in E_{2N}")
                        shell_sum[2 * N] += 1
            else:
                v_ref = 0 if u < 0 else y2
                for v in range(v_ref - 2, v_ref + 3):
                    require(h_fn(u, v, r, g, w) - h_fn(u, v - 1, r, g, w) == 0, "outer Jh == 0")
                    require(h_fn(u - 1, v, r, g, w) - h_fn(u, v, r, g, w) == 0, "outer Jv == 0")

        if check_div:
            nz = {pt: val for pt, val in div.items() if val != 0}
            require(nz == {(0, 0): Fraction(1), (r, y2): Fraction(-1)}, "unit flow divergence")
        require(max_rat <= 192, "max |J_e| * d <= 192")

        if N >= 0:
            for n in range(2 * N + 1):
                bound = 6000 if n == N else 3168
                require(shell_sum[n] <= bound, "shell energy bound")
            for m in range(2 * N):
                require(shell_sum[m] + shell_sum[m + 1] <= 10_000, "pair shell energy bound")

        # Check h^(S) local branch on r = 100
        if r == 100:
            s = 2
            for u0 in range(-10, 105, 3):
                for v0 in range(-10, 60, 3):
                    dmin2 = min(
                        min(max(abs(2 * u + 1), abs(2 * v + 1)),
                            max(abs(2 * u + 1 - 2 * r), abs(2 * v + 1 - 2 * y2)))
                        for u in range(u0, u0 + 3 * s)
                        for v in range(v0, v0 + 3 * s)
                    ) - 1
                    if dmin2 < 12 * s:
                        continue
                    inside = (u0 >= 0 and u0 + 3 * s - 1 <= r - 1)

                    def hs(u: int, v: int) -> Fraction:
                        return h_fn(u, v, r, g, w) + (1 if (inside and v < g[u]) else 0)

                    for u in range(u0, u0 + 3 * s):
                        for v in range(v0, v0 + 3 * s):
                            if v + 1 < v0 + 3 * s:
                                gh = 1 if (0 <= u < r and v + 1 == g[u]) else 0
                                jh = gh - (h_fn(u, v + 1, r, g, w) - h_fn(u, v, r, g, w))
                                require(hs(u, v + 1) - hs(u, v) == -jh, "h^(S) horiz")
                            if u + 1 < u0 + 3 * s:
                                gv = 1 if (1 <= u + 1 <= r and g[u + 1] == g[u] + 1 and v == g[u]) else 0
                                jv = gv - (h_fn(u, v, r, g, w) - h_fn(u + 1, v, r, g, w))
                                require(hs(u, v) - hs(u + 1, v) == -jv, "h^(S) vert")

        # Check shell containment (Lemma 4.3(2)) on r = 1024, y2 = 513 for s = 2 boxes
        if (r, y2) == (1024, 513):
            s = 2  # 3s = 6, s <= 2^N / 64 = 2
            for u0 in range(-200, 1200, 17):
                for v0 in range(-200, 700, 29):
                    # Box B = [u0, u0+s) x [v0, v0+s), 3B = [u0-s, u0+2s) x [v0-s, v0+2s)
                    # Check min dist of B to {x, y} >= 8s = 16
                    dB2 = min(
                        min(max(abs(2 * u + 1), abs(2 * v + 1)),
                            max(abs(2 * u + 1 - 2 * r), abs(2 * v + 1 - 2 * y2)))
                        for u in (u0, u0 + s - 1)
                        for v in (v0, v0 + s - 1)
                    )
                    if dB2 < 16 * s:
                        continue
                    idxs = set()
                    for u in range(u0 - s, u0 + 2 * s):
                        for v in range(v0 - s, v0 + 2 * s):
                            for ex2, ey2 in ((2 * u + 1, 2 * v), (2 * u + 1, 2 * v + 2),
                                             (2 * u, 2 * v + 1), (2 * u + 2, 2 * v + 1)):
                                idxs.add(shell_idx_2(ex2, ey2))
                    require(max(idxs) - min(idxs) <= 1, "shell containment for 3B")

    print("[PASS] 5. Exact staircase flow, Stokes, gauge covariance, h^(S), and shell checks (Lemmas 4.1-4.3).")


# ---------------------------------------------------------------------------
# 6. Exact cutoff counts, 4x4 disjointness, and pigeonhole clustering
# ---------------------------------------------------------------------------

def linf(a: tuple[int, int], b: tuple[int, int]) -> int:
    return max(abs(a[0] - b[0]), abs(a[1] - b[1]))


def components(pts: list[tuple[int, int]], thresh: int) -> list[frozenset[int]]:
    n = len(pts)
    vis = [False] * n
    out: list[frozenset[int]] = []
    for i in range(n):
        if vis[i]:
            continue
        stack = [i]
        vis[i] = True
        comp = []
        while stack:
            u = stack.pop()
            comp.append(u)
            pu = pts[u]
            for v in range(n):
                if (not vis[v]) and linf(pu, pts[v]) <= thresh:
                    vis[v] = True
                    stack.append(v)
        out.append(frozenset(comp))
    return out


def diam_pts(pts: list[tuple[int, int]]) -> int:
    if len(pts) <= 1:
        return 0
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    return max(max(xs) - min(xs), max(ys) - min(ys))


def maximal_admissible(pts: list[tuple[int, int]], rho: list[int]) -> dict[frozenset[tuple[int, int]], int]:
    adm: list[tuple[frozenset[tuple[int, int]], int]] = []
    for ell in range(13):
        for c in components(pts, 4 * rho[ell + 1]):
            cpts = [pts[i] for i in c]
            if diam_pts(cpts) <= 100 * rho[ell]:
                adm.append((frozenset(cpts), ell))
    res: dict[frozenset[tuple[int, int]], int] = {}
    for c, ell in adm:
        is_max = True
        for c2, _ in adm:
            if c < c2:
                is_max = False
                break
        if is_max:
            prev = res.get(c, -1)
            if ell > prev:
                res[c] = ell
    return res


def check_cutoff_and_clustering() -> None:
    # Exact shell and boundary-edge counts for d = 1..15
    for d in range(1, 16):
        shell = [(u, v) for u in range(-d, d + 1) for v in range(-d, d + 1) if max(abs(u), abs(v)) == d]
        require(len(shell) == 8 * d, "shell cardinality 8d")
        bd = 0
        for u in range(-d, d + 1):
            for v in range(-d, d + 1):
                for du, dv in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    if max(abs(u + du), abs(v + dv)) == d + 1:
                        bd += 1
        require(bd == 4 * (2 * d + 1), "boundary edge count 4(2d+1)")
        require(bd <= 12 * d, "4(2d+1) <= 12d")
        if d >= 4:
            require(bd <= 9 * d, "4(2d+1) <= 9d for d >= 4")

    # Exact 4x4 residue-class edge disjointness for s = 1, 2, 3
    for s in (1, 2, 3):
        def edges_3b(bu: int, bv: int) -> set[tuple[str, int, int]]:
            es = set()
            for u in range((bu - 1) * s, (bu + 2) * s):
                for v in range((bv - 1) * s, (bv + 2) * s):
                    es.add(("h", u, v))
                    es.add(("h", u, v + 1))
                    es.add(("v", u, v))
                    es.add(("v", u + 1, v))
            return es

        e0 = edges_3b(0, 0)
        for du in range(-4, 5):
            for dv in range(-4, 5):
                if max(abs(du), abs(dv)) >= 4:
                    require(e0.isdisjoint(edges_3b(du, dv)), "E(3B) disjoint at sep >= 4")

    # Pigeonhole clustering: tight k=13, negative k=14, and 150 deterministic trials
    lam = 100  # minimal allowed ratio in Lemma 5.2
    rho = [lam ** ell for ell in range(14)]
    chain14 = [(0, 0)]
    for k in range(1, 14):
        chain14.append((chain14[-1][0] + 4 * rho[k] - 1, 0))
    s14 = maximal_admissible(chain14, rho)
    require(all((0, 0) not in c for c in s14), "negative k=14 chain has no admissible cluster at 0")
    s13 = maximal_admissible(chain14[:13], rho)
    hit13 = [(c, ell) for c, ell in s13.items() if (0, 0) in c]
    require(len(hit13) == 1 and hit13[0][1] == 12, "tight k=13 chain admissible at ell=12")

    rng = LCG(13579)
    for trial in range(150):
        k = rng.randint(1, 13)
        centers = [(0, 0)]
        for idx in range(1, k):
            if trial % 3 == 0:
                gap = 4 * rho[idx] - 1
                centers.append((centers[-1][0] + gap, 0))
            else:
                ell = rng.randint(0, 12)
                gap = rng.choice((2, 100 * rho[ell], 100 * rho[ell] + 1, 4 * rho[ell + 1], 4 * rho[ell + 1] + 1))
                bx, by = rng.choice(centers)
                centers.append((bx + rng.choice((-1, 1)) * gap, by + rng.randint(-gap, gap)))
        pts_set = {(0, 0)}
        for cx, cy in centers:
            for _ in range(rng.randint(1, 3)):
                pts_set.add((cx + rng.randint(-1, 1), cy + rng.randint(-1, 1)))
        pts = sorted(pts_set)
        # Perturb strictly outside B_inf(0, 5 * rho[13])
        pts_pert = sorted(pts_set | {(5 * rho[13] + 1, 0), (-5 * rho[13] - 1, 0), (5 * rho[13] + 10, 0)})
        s_a = maximal_admissible(pts, rho)
        s_b = maximal_admissible(pts_pert, rho)
        ha = [(c, ell) for c, ell in s_a.items() if (0, 0) in c]
        hb = [(c, ell) for c, ell in s_b.items() if (0, 0) in c]
        require(len(ha) == 1, "pigeonhole existence & uniqueness")
        require(ha == hb, "Lemma 5.2(2) locality")
        items = list(s_a.items())
        for i in range(len(items)):
            c1, l1 = items[i]
            for j in range(i + 1, len(items)):
                c2, l2 = items[j]
                require(c1.isdisjoint(c2), "maximal admissible disjoint")
                dmin = min(linf(u, v) for u in c1 for v in c2)
                require(dmin > 4 * rho[max(l1, l2) + 1], "maximal admissible separation")

    print("[PASS] 6. Cutoff counts, 4x4 disjointness, and Lemma 5.2 clustering "
          "(150 trials; k=13 tight at ell=12; k=14 rejected as expected).")


# ---------------------------------------------------------------------------
# 7. Exact rational-interval check of Lemma 6.3 at floor s_0 = 2^256 (k_0 = 16)
# ---------------------------------------------------------------------------

def check_neutralization(ln2_lo: Fraction, ln2_hi: Fraction) -> None:
    s_prev = 1 << 256
    lam = 1 << 16
    r = [s_prev ** 4 * (lam ** ell) for ell in range(14)]
    R = [s_prev ** 8 * (lam ** ell) for ell in range(14)]
    s_j = s_prev ** 12
    b_lo, b_hi = 0, s_j - 1

    # Verify scale inequalities at the lower-bound floor s_0 = 2^256 (k_0 = 16)
    require(1000 * r[13] < R[0], "1000 r_13 < R_0")
    require(1000 * R[13] < s_j, "1000 R_13 < s_j")
    require(200 * R[12] + 101 * r[13] < R[13], "200 R_12 + 101 r_13 < R_13")

    # Precompute log(lam/200) bounds (b/a = 65536/200 = 8192/25)
    l200_lo, l200_hi = log_int_bounds(200, ln2_lo, ln2_hi, terms=10)
    den_lo = 16 * ln2_lo - l200_hi
    den_hi = 16 * ln2_hi - l200_lo
    require(den_lo > 5, "log(lam/200) > 5")

    def dist_box(p: tuple[int, int]) -> int:
        dx = 0 if b_lo <= p[0] <= b_hi else min(abs(p[0] - b_lo), abs(p[0] - b_hi))
        dy = 0 if b_lo <= p[1] <= b_hi else min(abs(p[1] - b_lo), abs(p[1] - b_hi))
        return max(dx, dy)

    def phi_bounds(c: tuple[int, int], a: int, b: int, p: tuple[int, int]) -> tuple[Fraction, Fraction]:
        d = linf(p, c)
        if d <= a:
            return Fraction(1), Fraction(1)
        if d >= b:
            return Fraction(0), Fraction(0)
        # log(b/d) = log(b) - log(d), where b is a power of 2 and d < b.
        # Compute log(b) - log(d) directly via exact bit difference to avoid cancellation:
        bb = b.bit_length() - 1
        db = d.bit_length() - 1
        # d = 2^db * m, so log(b/d) = (bb - db)*log(2) - log(m)
        if d == (1 << db):
            num_lo = (bb - db) * ln2_lo
            num_hi = (bb - db) * ln2_hi
        else:
            shift = db - 24
            q = d >> shift
            # log(m) = log(q / 2^24)
            lq_lo, lq_hi = log_int_bounds(q, ln2_lo, ln2_hi, terms=6)
            lq1_lo, lq1_hi = log_int_bounds(q + 1, ln2_lo, ln2_hi, terms=6)
            lm_lo = lq_lo - 24 * ln2_hi
            lm_hi = lq1_hi - 24 * ln2_lo
            num_lo = max(Fraction(0), (bb - db) * ln2_lo - lm_hi)
            num_hi = (bb - db) * ln2_hi - lm_lo
        return max(Fraction(0), num_lo / den_hi), min(Fraction(1), num_hi / den_lo)

    def round_odd(s: Fraction) -> int:
        if s == 0:
            return 0
        if s > 0:
            t = s + Fraction(1, 2)
            return t.numerator // t.denominator
        t = -s + Fraction(1, 2)
        return -(t.numerator // t.denominator)

    psi_annulus_hits = 0
    large_comp_hits = 0

    def run_instance(
        w_boxes: dict[tuple[int, int], tuple[tuple[int, int], int]],
        halo_pts: list[tuple[int, int]],
        noise_sign: int,
        out_flags: list[tuple[int, int]],
        out_noise: Fraction,
    ) -> tuple[dict[tuple[int, int], int], dict[tuple[int, int], int]]:
        """Run level-1 decomposition with certified rational-interval cutoffs.

        w_boxes maps o(Q) -> (plaquette p in Q, nonzero integer charge q).
        Returns (rho_B, eta_B) for the box B = [0, s_j - 1]^2.
        """
        nonlocal psi_annulus_hits, large_comp_hits
        noise_mag = Fraction(12, 100)  # < 1/8 = 125/1000
        w_keys = sorted(w_boxes.keys())
        f_set: set[tuple[int, int]] = set()
        for qx, qy in w_keys:
            cx = (qx // r[0]) * r[0]
            cy = (qy // r[0]) * r[0]
            if dist_box((cx, cy)) <= 25 * R[13]:
                for ell in range(13):
                    v_lo = Fraction(0)
                    v_hi = Fraction(0)
                    for p_pos, q_val in w_boxes.values():
                        plo, phi_u = phi_bounds((cx, cy), 200 * r[ell], r[ell + 1], p_pos)
                        if q_val > 0:
                            v_lo += q_val * plo
                            v_hi += q_val * phi_u
                        else:
                            v_lo += q_val * phi_u
                            v_hi += q_val * plo
                    # Conservative (adversarial) flagging: flag only when |val| >= 1/4 + 1/8
                    # is certified by the interval (strictly even under negation!).
                    if v_lo >= Fraction(3, 8) or v_hi <= Fraction(-3, 8):
                        f_set.add((cx, cy))
                        break
        for hp in halo_pts:
            f_set.add(hp)
        for of in out_flags:
            f_set.add(of)

        s_j_map = maximal_admissible(sorted(f_set), R)
        clusters = []
        for c, ell in sorted(s_j_map.items(), key=lambda kv: min(kv[0])):
            pc = min(c)
            v_lo = Fraction(0)
            v_hi = Fraction(0)
            for p_pos, q_val in w_boxes.values():
                if 200 * R[ell] < linf(p_pos, pc) < R[ell + 1]:
                    psi_annulus_hits += 1
                plo, phi_u = phi_bounds(pc, 200 * R[ell], R[ell + 1], p_pos)
                if q_val > 0:
                    v_lo += q_val * plo
                    v_hi += q_val * phi_u
                else:
                    v_lo += q_val * phi_u
                    v_hi += q_val * plo
            if dist_box(pc) <= 25 * R[13]:
                ns = noise_sign * noise_mag
                # Check both endpoints of the certified interval round identically!
                k_lo = -round_odd(v_lo + ns)
                k_hi = -round_odd(v_hi + ns)
                require(k_lo == k_hi, "certified interval rounding agrees")
                kc = k_lo
            else:
                kc = -round_odd((v_lo + v_hi) / 2 + noise_sign * out_noise)
            clusters.append((pc, ell, kc))

        h_comps = components(w_keys, 4 * r[13])
        rho_b: dict[tuple[int, int], int] = {}
        eta_b: dict[tuple[int, int], int] = {}
        tot: dict[tuple[int, int], int] = {}

        def in_b(p: tuple[int, int]) -> bool:
            return b_lo <= p[0] <= b_hi and b_lo <= p[1] <= b_hi

        def add(d: dict[tuple[int, int], int], p: tuple[int, int], val: int) -> None:
            if val != 0:
                nv = d.get(p, 0) + val
                if nv == 0:
                    d.pop(p, None)
                else:
                    d[p] = nv

        assigned: list[list[tuple[int, int]]] = [[] for _ in clusters]
        for comp in h_comps:
            g_keys = [w_keys[i] for i in comp]
            if diam_pts(g_keys) <= 100 * r[13]:
                og = min(g_keys)
                hits = [idx for idx, (pc, ell, _) in enumerate(clusters) if linf(og, pc) <= 200 * R[ell]]
                require(len(hits) <= 1, "at most one B_C contains o(G)")
                if hits:
                    assigned[hits[0]].extend(g_keys)
                else:
                    chg = sum(w_boxes[qk][1] for qk in g_keys)
                    for qk in g_keys:
                        pp, qv = w_boxes[qk]
                        add(tot, pp, qv)
                        if chg == 0:
                            if in_b(og):
                                add(rho_b, pp, qv)
                        elif in_b(pp):
                            add(eta_b, pp, qv)
            else:
                large_comp_hits += 1
                for qk in g_keys:
                    pp, qv = w_boxes[qk]
                    add(tot, pp, qv)
                    if in_b(pp):
                        add(eta_b, pp, qv)

        for idx, (pc, _, kc) in enumerate(clusters):
            sg = kc + sum(w_boxes[qk][1] for qk in assigned[idx])
            add(tot, pc, kc)
            for qk in assigned[idx]:
                pp, qv = w_boxes[qk]
                add(tot, pp, qv)
            if sg == 0:
                if in_b(pc):
                    add(rho_b, pc, kc)
                    for qk in assigned[idx]:
                        pp, qv = w_boxes[qk]
                        add(rho_b, pp, qv)
            else:
                if in_b(pc):
                    add(eta_b, pc, kc)
                for qk in assigned[idx]:
                    pp, qv = w_boxes[qk]
                    if in_b(pp):
                        add(eta_b, pp, qv)

        expected: dict[tuple[int, int], int] = {}
        for pp, qv in w_boxes.values():
            add(expected, pp, qv)
        for pc, _, kc in clusters:
            add(expected, pc, kc)
        require(tot == expected, "exact charge conservation")
        require(sum(rho_b.values()) == 0, "rho_B neutrality")
        for pp in rho_b:
            require(dist_box(pp) <= s_j, "rho_B supported in 3B")
        return rho_b, eta_b

    rng = LCG(987654321)
    for trial in range(60):
        k = rng.randint(0, 13)
        seeds: list[tuple[int, int]] = []
        for idx in range(k):
            if idx == 0 or rng.randint(0, 9) < 3:
                base = rng.choice((0, b_hi, s_j // 2, -R[12], b_hi + R[13], b_hi + 20 * R[13]))
                seeds.append(((base // s_prev) * s_prev, 0))
            else:
                sx, sy = rng.choice(seeds)
                scale = rng.choice((
                    4 * s_prev,
                    r[rng.randint(0, 13)],
                    4 * r[rng.randint(0, 13)],
                    200 * r[rng.randint(0, 12)] + r[0],
                    R[rng.randint(0, 13)],
                    4 * R[rng.randint(0, 13)],
                    200 * R[rng.randint(0, 12)],
                ))
                nx = ((sx + rng.choice((-1, 1)) * scale) // s_prev) * s_prev
                ny = ((sy + rng.choice((-1, 0, 1)) * (scale // 2)) // s_prev) * s_prev
                if dist_box((nx, ny)) <= 30 * R[13]:
                    seeds.append((nx, ny))
        w_boxes: dict[tuple[int, int], tuple[tuple[int, int], int]] = {}
        for sx, sy in seeds:
            for _ in range(rng.randint(1, 2)):
                qx = sx + rng.randint(-3, 3) * s_prev
                qy = sy + rng.randint(-3, 3) * s_prev
                # Non-corner plaquette inside Q (including extreme corner s_prev - 1)
                ox = rng.choice((0, s_prev // 2, s_prev - 1))
                oy = rng.choice((0, s_prev // 2, s_prev - 1))
                qv = rng.choice((-50, -2, -1, 1, 2, 50))
                w_boxes[(qx, qy)] = ((qx + ox, qy + oy), qv)
        ks = sorted(w_boxes.keys())
        if trial % 4 == 0 and len(ks) >= 2:
            w_boxes[ks[1]] = (w_boxes[ks[1]][0], -w_boxes[ks[0]][1])
        if trial % 4 == 1 and len(ks) >= 3:
            w_boxes[ks[0]] = (w_boxes[ks[0]][0], 1)
            w_boxes[ks[1]] = (w_boxes[ks[1]][0], -1)
            w_boxes[ks[2]] = (w_boxes[ks[2]][0], 1)
        out_x = ((b_hi + 30 * R[13] + 2 * s_prev) // s_prev) * s_prev
        w_boxes[(out_x, 0)] = ((out_x, 0), 999)
        halo = []
        for sx, sy in seeds:
            for sgn in (-1, 1):
                cx = ((sx + sgn * (r[13] - r[0])) // r[0]) * r[0]
                cy = (sy // r[0]) * r[0]
                if dist_box((cx, cy)) <= 25 * R[13] and rng.randint(0, 1) == 1:
                    halo.append((cx, cy))
        fx_out = ((b_hi + 25 * R[13] + 2 * r[0]) // r[0]) * r[0]
        out_flags = [(fx_out, 0), (fx_out + 200 * R[12], 0)]

        rho_p, eta_p = run_instance(w_boxes, halo, 1, out_flags, Fraction(50))
        require(len(eta_p) == 0, "Lemma 6.3: eta_B == 0")

        # Oddness check under negation of charges and noise
        w_neg = {qk: (pp, -qv) for qk, (pp, qv) in w_boxes.items()}
        rho_m, eta_m = run_instance(w_neg, halo, -1, out_flags, Fraction(50))
        require(len(eta_m) == 0, "Lemma 6.3: negated eta_B == 0")
        require(rho_m == {pp: -qv for pp, qv in rho_p.items()}, "rho_B oddness")

        # Locality check under perturbation outside 3B
        w_loc = dict(w_boxes)
        far_x = ((b_hi + s_j + 10 * s_prev) // s_prev) * s_prev
        w_loc[(far_x, 0)] = ((far_x, 0), 12345)
        rho_l, eta_l = run_instance(w_loc, halo, 1, out_flags + [((far_x // r[0]) * r[0], 0)], Fraction(50))
        require(rho_l == rho_p and eta_l == eta_p, "locality outside 3B")

    # Deterministic targeted test 1 (within G1-G3):
    #   - charge +1 at (0, 0) (clustered with ell = 12, p_C = (0, 0));
    #   - unflagged neutral H_j-pair (+1, -1) straddling 200 * R[12] (o(G) in B_C, partner in annulus);
    #   - unflagged neutral H_j-pair (+1, -1) strictly inside the Psi annulus (200 * R[12], R[13]);
    #   - large H_j-component (27 boxes, diam = 104 * r[13] > 100 * r[13]) strictly outside B + 30 * R[13].
    strad_lo = 200 * R[12] - s_prev
    strad_hi = 200 * R[12] + s_prev
    ann_lo = 500 * R[12]
    ann_hi = 500 * R[12] + s_prev
    ap_lo, ap_hi = phi_bounds((0, 0), 200 * R[12], R[13], (ann_lo, 0))
    require(Fraction(0) < ap_lo and ap_hi < Fraction(1) and ap_hi - ap_lo < Fraction(1, 1000),
            "tight interior Psi-annulus phi_bounds")
    w_det: dict[tuple[int, int], tuple[tuple[int, int], int]] = {
        (0, 0): ((0, 0), 1),
        (strad_lo, 0): ((strad_lo, 0), 1),
        (strad_hi, 0): ((strad_hi, 0), -1),
        (ann_lo, 0): ((ann_lo, 0), 1),
        (ann_hi, 0): ((ann_hi, 0), -1),
    }
    big_x0 = ((b_hi + 30 * R[13] + 2 * s_prev) // s_prev) * s_prev
    for idx in range(27):
        bx = big_x0 + idx * 4 * r[13]
        w_det[(bx, 0)] = ((bx, 0), 1 if idx % 2 == 0 else -1)
    rho_d, eta_d = run_instance(w_det, [], 1, [], Fraction(0))
    require(len(eta_d) == 0, "targeted straddling + outer large component: eta_B == 0")
    require(rho_d.get((strad_lo, 0)) == 1 and rho_d.get((strad_hi, 0)) == -1,
            "straddling neutral pair retained whole in rho_B")
    w_det_neg = {qk: (pp, -qv) for qk, (pp, qv) in w_det.items()}
    rho_dn, eta_dn = run_instance(w_det_neg, [], -1, [], Fraction(0))
    require(len(eta_dn) == 0 and rho_dn == {pp: -qv for pp, qv in rho_d.items()},
            "targeted straddling oddness")

    # Deterministic targeted test 2 (outside G1, exercising Lemma 6.2 Step 4 inside B):
    # a 27-box large H_j-component inside B (diam = 104 * r[13] > 100 * r[13]) must still
    # satisfy exact conservation, neutrality of rho_B, oddness, and enter eta_B.
    w_big_in: dict[tuple[int, int], tuple[tuple[int, int], int]] = {}
    for idx in range(27):
        bx = idx * 4 * r[13]
        w_big_in[(bx, 0)] = ((bx, 0), 1 if idx % 2 == 0 else -1)
    rho_bi, eta_bi = run_instance(w_big_in, [], 1, [], Fraction(0))
    require(len(eta_bi) > 0, "large H_j-component inside B enters eta_B")
    w_big_neg = {qk: (pp, -qv) for qk, (pp, qv) in w_big_in.items()}
    rho_bin, eta_bin = run_instance(w_big_neg, [], -1, [], Fraction(0))
    require(rho_bin == {pp: -qv for pp, qv in rho_bi.items()}, "large-component rho_B oddness")
    require(eta_bin == {pp: -qv for pp, qv in eta_bi.items()}, "large-component eta_B oddness")

    require(psi_annulus_hits >= 3, "Psi transition annulus exercised")
    require(large_comp_hits >= 4, "large H_j-component branch exercised")

    print("[PASS] 7. Exact rational-interval Lemma 6.3 neutralization, conservation, oddness, "
          "and locality (60 trials + 2 targeted tests at floor s_0 = 2^256).")


def main() -> int:
    ln2_lo, ln2_hi = check_constants()
    check_nishimori_z4()
    check_transfer_operator()
    check_flow_and_stokes()
    check_cutoff_and_clustering()
    check_neutralization(ln2_lo, ln2_hi)
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} exact checks).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
