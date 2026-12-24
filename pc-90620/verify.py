#!/usr/bin/env python3
"""Exact rational, symbolic, and certified ball-arithmetic verification for PC-90620.

Verifies every algebraic identity, derivative bound, combinatorial count,
and explicit numerical inequality used in PROOF.md for the Chirikov standard
map f_k at k >= 10^200, using only exact integer/rational arithmetic
(fractions.Fraction, sympy) and certified arbitrary-precision ball arithmetic
(python-flint arb). Takes no command-line arguments.
"""

import os
import sys

for _var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_var] = "1"

from fractions import Fraction
import math
import flint
from flint import arb, ctx
import sympy as sp


def arb_q(q: Fraction) -> arb:
    """Convert an exact Fraction (or int) to a certified arb ball."""
    if isinstance(q, int):
        return arb(q)
    return arb(q.numerator) / arb(q.denominator)


def arb_lt(a: arb, b: arb) -> bool:
    """Certified strict inequality a < b (every point of a is below every point of b)."""
    return bool(a < b)


def arb_le(a: arb, b: arb) -> bool:
    """Certified non-strict inequality a <= b."""
    return bool(a <= b)


def fmt_arb(x: arb, digits: int = 8) -> str:
    """Deterministic decimal string for an arb ball."""
    return x.str(digits)


def elem_sym(vals: list[arb]) -> list[arb]:
    """Elementary symmetric polynomials [e_0, e_1, ..., e_r] of vals."""
    r = len(vals)
    e = [arb(1)] + [arb(0)] * r
    for v in vals:
        for j in range(r, 0, -1):
            e[j] = e[j] + e[j - 1] * v
    return e


def set_partitions(n: int) -> list[list[int]]:
    """Return block-size tuples (with multiplicity) for all set partitions of {1,...,n}."""
    if n == 0:
        return [[]]
    parts: list[list[int]] = [[1]]
    for _ in range(2, n + 1):
        nxt: list[list[int]] = []
        for p in parts:
            for idx in range(len(p)):
                q = list(p)
                q[idx] += 1
                nxt.append(q)
            nxt.append(list(p) + [1])
        parts = nxt
    return parts


def compositions(n: int) -> list[tuple[int, ...]]:
    """All ordered tuples of positive integers summing to n."""
    if n == 0:
        return [()]
    out: list[tuple[int, ...]] = []
    for first in range(1, n + 1):
        for rest in compositions(n - first):
            out.append((first,) + rest)
    return out


class Checker:
    def __init__(self) -> None:
        self.passed = 0
        self.failed = 0

    def check(self, name: str, ok: bool, detail: str = "") -> None:
        if ok:
            self.passed += 1
            tag = "PASS"
        else:
            self.failed += 1
            tag = "FAIL"
        suffix = f" | {detail}" if detail else ""
        print(f"[{tag}] {name}{suffix}")


def ode_remez_constant(
    w_bounds: list[arb], eta_e: Fraction, n_sub: int
) -> tuple[arb, arb, int]:
    """Compute certified (rho, C_ode, max_intervals) for the ODE-Rolle-Lagrange lemma.

    L(D) = prod_{j=1}^r (D^2 + omega_j^2) with |omega_j| <= w_bounds[j-1],
    on [-1, 1], partitioned into n_sub subintervals of length h_0 = 2 / n_sub.
    """
    r = len(w_bounds)
    m = 2 * r
    h0 = arb(2) / arb(n_sub)
    w2 = [w * w for w in w_bounds]
    e_full = elem_sym(w2)
    rho = arb(0)
    for j in range(1, r + 1):
        rho += e_full[j] * (h0 ** (2 * j)) / arb(math.factorial(2 * j))

    # For |E| >= eta_e on [-1, 1], some subinterval I has |E cap I| >= (eta_e / 2) * h0,
    # so h0 / delta_I <= 2 / eta_e.
    ratio = arb_q(Fraction(2, 1) / eta_e)
    base = (arb(2 * (m - 1)) * ratio) ** (m - 1)
    half = arb(1) / arb(2)

    qk_sup = [
        base / arb(math.factorial(m - 1 - k)) * (h0 ** (-k))
        for k in range(m)
    ]
    fm_num = arb(0)
    for j in range(1, r + 1):
        fm_num += e_full[j] * qk_sup[m - 2 * j]
    fm_sup = fm_num / (arb(1) - rho)

    qk_mid = [
        base / arb(math.factorial(m - 1 - k)) * (half ** (m - 1 - k)) * (h0 ** (-k))
        for k in range(m)
    ]
    fk_mid = [
        qk_mid[k] + ((h0 * half) ** (m - k)) / arb(math.factorial(m - k)) * fm_sup
        for k in range(m)
    ]

    # Propagate from midpoint x_0 of I to any x in [-1, 1], so t = |x - x_0| <= 2.
    t_max = arb(2)
    total = arb(0)
    for j in range(r):
        ej = elem_sym(w2[:j])
        gj0 = arb(0)
        gj1 = arb(0)
        for a in range(j + 1):
            gj0 += ej[a] * fk_mid[2 * j - 2 * a]
            gj1 += ej[a] * fk_mid[2 * j - 2 * a + 1]
        total += gj0 * (t_max ** (2 * j)) / arb(math.factorial(2 * j))
        total += gj1 * (t_max ** (2 * j + 1)) / arb(math.factorial(2 * j + 1))

    max_intervals = n_sub * (m - 1) + 1
    return rho, total, max_intervals


def main(argv: list[str]) -> int:
    if len(argv) != 1:
        sys.stderr.write("Usage: verify.py (takes no arguments)\n")
        return 2

    ctx.prec = 512
    if hasattr(ctx, "threads"):
        ctx.threads = 1

    chk = Checker()
    pi = arb.pi()
    log10 = arb(10).log()
    log2 = arb(2).log()
    e_const = arb(1).exp()

    # Master constants
    k0 = 10 ** 200
    M0 = arb(10) ** 200
    K_at_k0 = arb(2) * pi * arb(k0)
    M_at_k0 = K_at_k0 + arb(4)

    eps = Fraction(1, 500)
    p_mom = Fraction(1, 4)
    m0 = 2 ** 14  # 16384
    eta_d = Fraction(1, 100000)  # 10^-5

    c_pre = Fraction(17, 20)
    alpha_pre = 2 * c_pre - 1  # 7/10
    beta_br = Fraction(1, 50)
    kappa_br = Fraction(1, 16)
    B = 16
    sigma_br = Fraction(1, 100)
    C_br = 4096

    c_hyp = Fraction(19, 20)
    c1 = Fraction(21, 25)
    delta_can = Fraction(3, 1000)
    rho_match = Fraction(11, 20)
    p_frac = Fraction(3, 5)
    t_min = 1000
    eta_cov = Fraction(1, 10)
    eta_e = Fraction(2, 25)
    n_sub = 50
    N_cov = 1000
    C_can = 20
    gamma_can = Fraction(1, 50)

    zeta_sl = Fraction(1, 100)
    B_sl = 4 * (10 ** 14)
    mu_sl = Fraction(2, 10000)
    w0 = Fraction(1, 100000)
    d0 = Fraction(1, 1000000)
    r_star = Fraction(1, 10 ** 16)

    C_opp = 10 ** 65
    s_opp = Fraction(1, 10 ** 66)
    zeta_opp = Fraction(1, 200)
    lam_opp = Fraction(1, 10 ** 83)

    C_gen = 10 ** 73
    zeta1_gen = Fraction(1, 500)
    H0_gen = 10 ** 14
    s_hi = Fraction(1, 10 ** 157)
    s_lo = Fraction(1, 10 ** 122)

    delta = delta_can - eps  # 1/1000
    C_dbl = 10 ** 5

    beta = beta_br - eps  # 9/500
    u0 = beta / 8
    u1 = beta / 3
    u2 = Fraction(5, 8) * beta
    M1 = 64 * B  # 1024
    R1 = 4 * M1  # 4096
    k_t = 9
    K1 = 22
    M2 = M1 * (2 ** K1)  # 2^32
    R2 = 6 * M2
    zeta1 = beta / (256 * R1)
    zeta2 = beta / (256 * R2)
    T_mid = 2 * B * B + 1  # 513
    zeta_mid = beta / (256 * T_mid)

    C_bal = 5 * (10 ** 11)
    C_rem = 10 ** 4
    C_quad = 10 ** 71

    # ------------------------------------------------------------------
    # Section 2: Symbolic identities and upper bound on E[log ||A_0||]
    # ------------------------------------------------------------------
    x_s, y_s, k_s, v_s = sp.symbols("x y k v", real=True)
    Pi = sp.Matrix([[1, 0], [1, -1]])
    f_vec = sp.Matrix([x_s + y_s + k_s * sp.sin(2 * sp.pi * x_s),
                       y_s + k_s * sp.sin(2 * sp.pi * x_s)])
    q_vec = Pi * sp.Matrix([x_s, y_s])
    F_of_q = sp.Matrix([2 * q_vec[0] + k_s * sp.sin(2 * sp.pi * q_vec[0]) - q_vec[1],
                        q_vec[0]])
    A_mat = sp.Matrix([[v_s, -1], [1, 0]])
    sig_plus = (sp.Abs(v_s) + sp.sqrt(v_s ** 2 + 4)) / 2
    sig_minus = (-sp.Abs(v_s) + sp.sqrt(v_s ** 2 + 4)) / 2
    ok_s2_conj = (
        Pi * Pi == sp.eye(2)
        and Pi.det() == -1
        and sp.simplify(Pi * f_vec - F_of_q) == sp.Matrix([0, 0])
        and f_vec.jacobian([x_s, y_s]).det().expand() == 1
        and A_mat.det() == 1
        and sp.simplify(sig_plus * sig_minus - 1) == 0
        and sp.simplify(sig_plus ** 2 + sig_minus ** 2 - (v_s ** 2 + 2)) == 0
    )
    chk.check("S2.1 conjugacy and A_i singular values", ok_s2_conj)

    # Plucker identity and SL(2,R) determinant norm identity
    x1, y1, x2, y2, x3, y3, x4, y4 = sp.symbols("x1 y1 x2 y2 x3 y3 x4 y4")
    d12 = x1 * y2 - y1 * x2
    d34 = x3 * y4 - y3 * x4
    d13 = x1 * y3 - y1 * x3
    d24 = x2 * y4 - y2 * x4
    d14 = x1 * y4 - y1 * x4
    d23 = x2 * y3 - y2 * x3
    c1s, c2s, c3s, c4s = sp.symbols("c1 c2 c3 c4", real=True)
    C_mat = sp.Matrix([[c1s, c2s], [c3s, c4s]])
    u_vec = C_mat * sp.Matrix([sp.I, 1])
    det_u = u_vec[0] * 1 - u_vec[1] * sp.I
    det_sq = sp.expand(sp.re(det_u) ** 2 + sp.im(det_u) ** 2)
    frob_minus_2 = c1s ** 2 + c2s ** 2 + c3s ** 2 + c4s ** 2 - 2 * (c1s * c4s - c2s * c3s)
    ok_plucker = (
        sp.expand(d13 * d24 - d12 * d34 - d14 * d23) == 0
        and sp.expand(det_sq - frob_minus_2) == 0
        and Fraction(32, 9) <= 4
    )
    chk.check("S2.2 Plucker identity and SL(2,R) hyperbolicity", ok_plucker)

    # Upper bound on E[log ||A_0||] - log(K/2) for K >= 8
    # For |v| <= K/2 and K >= 8: |cos(2*pi*q)| <= (K/2 + 2)/K <= 3/4,
    # so |sin(2*pi*q)| >= sqrt(1 - 9/16) = sqrt(7)/4 > 1/2, |dv/dq| >= pi*K.
    # Two monotone branches [0, 1/2] and [1/2, 1]:
    #   |v| < 2: (2 / (pi K)) * 2 * int_0^2 log(3/v) dv = (8 / (pi K)) * (1 + log(3/2))
    #   2 <= |v| <= K/2: (2 / (pi K)) * 2 * int_2^{K/2} v^{-2} dv <= 2 / (pi K)
    #   |v| > K/2: 4 / K^2 <= 1 / (2 K) for K >= 8
    ub_coeff_K = (arb(8) / pi) * (arb(1) + (arb(3) / arb(2)).log()) + arb(2) / pi + arb(1) / arb(2)
    ok_s2_ub = (
        Fraction(7, 16) > Fraction(1, 4)
        and arb_lt(arb(1) + arb(2).sqrt(), arb(3))
        and arb_lt(ub_coeff_K, arb(6))
        and arb_lt(arb(6), arb(2) * pi)
    )
    chk.check("S2.3 E[log ||A_0||] - log(K/2) < 6/K < 1/k", ok_s2_ub, f"coeff={fmt_arb(ub_coeff_K)}")

    # Factorization identity for 2 + K cos(2*pi*q)
    q_s, al_s = sp.symbols("q al", real=True)
    z_q = sp.exp(2 * sp.pi * sp.I * q_s)
    fac = (k_s / 2) * sp.exp(-2 * sp.pi * sp.I * q_s) * (z_q - sp.exp(sp.I * al_s)) * (z_q - sp.exp(-sp.I * al_s))
    trig_fac = -2 * k_s * sp.sin(sp.pi * q_s - al_s / 2) * sp.sin(sp.pi * q_s + al_s / 2)
    ok_euler_fac = (
        sp.expand((fac - k_s * (sp.cos(2 * sp.pi * q_s) - sp.cos(al_s))).rewrite(sp.exp)) == 0
        and sp.expand((trig_fac - k_s * (sp.cos(2 * sp.pi * q_s) - sp.cos(al_s))).rewrite(sp.exp)) == 0
    )
    chk.check("S2.4 cosine factorization for Euler integral", ok_euler_fac)

    # ------------------------------------------------------------------
    # Section 3: Additive clock W, short-time bound, and doubling
    # ------------------------------------------------------------------
    # 3-piece chord upper bound on J_{1/4} = (2/pi) int_0^{pi/2} (sin t)^{-1/4} dt
    ys = [arb(0), arb(1) / arb(2), arb(3).sqrt() / arb(2), arb(1)]
    j_chord = arb(0)
    for ya, yb in zip(ys, ys[1:]):
        j_chord += (arb(4) / arb(9)) * (yb ** arb_q(Fraction(3, 4)) - ya ** arb_q(Fraction(3, 4))) / (yb - ya)
    # Cross-check against exact Beta/Gamma value (not used in proof, sanity check)
    j_exact = arb_q(Fraction(3, 8)).gamma() / (pi.sqrt() * arb_q(Fraction(7, 8)).gamma())
    ok_j = arb_lt(j_exact, j_chord) and arb_lt(j_chord, arb_q(Fraction(1236, 1000)))
    chk.check("S3.1 3-piece chord bound J_{1/4} < 1236/1000", ok_j, f"J_chord={fmt_arb(j_chord)}")

    # Distortion in Lemma 3.3: tau = 10^3 K^{-1/2}, K >= 10^200 => V >= 999 sqrt(K)
    K_min = arb(10) ** 200
    sqrt_K_min = K_min.sqrt()
    tau_min = arb(1000) / sqrt_K_min
    eta_d_rhs = arb(2) * pi / (arb(999) ** 2) + arb(2) / (arb(999) * sqrt_K_min)
    cos_var_rhs = arb(2) * pi / (arb(999) * arb(1000))
    cp_raw = ((arb(1) + arb_q(eta_d)) ** 2) * arb_q(Fraction(1236, 1000))
    # On G, ||A_i|| >= K |cos| - 2 >= (1 - 2/(K tau)) K |cos|, and K/M = K/(K+4)
    # So ||A_i|| / M >= (1 - 10^{-5}) |cos| for K >= 10^200
    scale_fac = (arb(1) - arb_q(eta_d)) ** (-arb_q(p_mom))
    cp_eff = cp_raw * scale_fac
    growth_bd = (arb(1) + arb_q(eta_d)) ** m0
    b_m0_coeff = arb(2) * arb(1000) * arb(m0) * growth_bd
    # Moment term at M = M_0 = 10^200 (and check monotonicity exponent eps*p_mom*m0 > 1/2)
    mom_exp = eps * p_mom * m0
    mom_at_M0 = (arb_q(Fraction(1237, 1000)) * (M0 ** (-arb_q(eps * p_mom)))) ** m0
    mom_times_sqrtK = mom_at_M0 * (M0.sqrt())
    ok_s3_mom = (
        arb_lt(arb(3), sqrt_K_min)
        and arb_lt(tau_min, arb(1) / arb(2))
        and arb_lt(eta_d_rhs, arb_q(eta_d))
        and arb_lt(cos_var_rhs, arb_q(eta_d))
        and arb_lt(arb(6) / arb(999), arb(1000))
        and arb_lt(arb(1) - arb_q(eta_d), (arb(1) - arb(2) / (arb(1000) * sqrt_K_min)) * K_min / (K_min + arb(4)))
        and arb_lt(cp_eff, arb_q(Fraction(1237, 1000)))
        and arb_lt(b_m0_coeff, arb(39) * (arb(10) ** 6))
        and mom_exp > Fraction(1, 2)
        and arb_lt(mom_times_sqrtK, arb(1))
        and arb_lt(arb(1), M0.log())
        and arb_lt(arb(39) * (arb(10) ** 6) + arb(1) + arb(5) / M0.log(), arb(4) * (arb(10) ** 7))
        and 4 * (10 ** 7) + 5 <= 5 * (10 ** 7)
    )
    chk.check(
        "S3.2 short-time clock and e_n <= 4e7 K^{-1/2} + 5n/K",
        ok_s3_mom,
        f"b_m0={fmt_arb(b_m0_coeff)}, log10(mom*M0^{{1/2}})={fmt_arb(mom_times_sqrtK.log()/log10)}, exp={mom_exp}",
    )

    # Doubling inequality constants (Lemma 3.5)
    delta_H_max = log2 / M0.log()
    # sum_{t >= t_min} (t + m0) * C_can * exp(-gamma_can * t)
    # Using q = exp(-gamma_can): sum_{t >= t0} (t + m0) q^t = q^{t0} * ((t0 + m0)/(1-q) + q/(1-q)^2)
    q_can = (-arb_q(gamma_can)).exp()
    tail_can = arb(C_can) * (q_can ** t_min) * (
        arb(t_min + m0) / (arb(1) - q_can) + q_can / ((arb(1) - q_can) ** 2)
    )
    c_dbl_rhs = arb(t_min + m0) + arb(4) * delta_H_max / arb_q(delta) + tail_can
    ok_s3_dbl = (
        arb_lt(delta_H_max, arb_q(Fraction(1, 100)))
        and 1 + 4 / delta == 4001
        and arb_lt(c_dbl_rhs, arb(C_dbl))
    )
    chk.check("S3.3 doubling constants (4001, C_dbl=10^5)", ok_s3_dbl, f"rhs={fmt_arb(c_dbl_rhs)}")

    # ------------------------------------------------------------------
    # Section 4: Bridge product estimate
    # ------------------------------------------------------------------
    two_a_m1 = 2 * alpha_pre - 1  # 2/5
    # Lemma 4.2 (prefix growth)
    ok_s4_1 = (
        alpha_pre == Fraction(7, 10)
        and two_a_m1 == Fraction(2, 5)
        and arb_le(M0 ** (-arb_q(2 * c_pre)), arb(1) / arb(2))
        and arb_le(M0 ** arb_q(1 - 3 * c_pre), arb(1) / arb(2))
        and arb_le(arb(9) * (M0 ** (-arb_q(2 * alpha_pre))), arb(1) / arb(2))
        and arb_lt(arb(2) / arb(3), arb(1) / arb(2).sqrt() - pi * (M0 ** (-arb_q(4 * c_pre))))
        and arb_lt(arb(3) * (arb(3) + pi) / arb(2), arb(12))
    )
    chk.check("S4.1 prefix growth and |U_p| <= 12 M^{-alpha(p+1)}", ok_s4_1)

    # Lemma 4.3 (stable/unstable family on |r| < 4/5, ball ||xi||_* <= 20)
    # |G_lp| <= 12 M^{...}, |F_p'(u)| <= 2*pi*M * 20 M^{-alpha(p+1)} => 12*40*pi = 480*pi
    lip_N = arb(480) * pi * (
        (M0 ** (-arb_q(two_a_m1))) / (arb(1) - M0 ** (-arb_q(two_a_m1)))
        + (M0 ** (-arb_q(3 * alpha_pre))) / (arb(1) - M0 ** (-arb_q(3 * alpha_pre)))
    )
    # Distortion on |r|, |r'| <= 3/4 (|r - r'| <= 3/2): |U_p(r)| <= 24 M^{-alpha(p+1)},
    # 24^2 * 2*pi = 1152*pi, times 3/2 = 1728*pi
    dist_log = arb(1728) * pi * (M0 ** (-arb_q(two_a_m1))) / (arb(1) - M0 ** (-arb_q(two_a_m1)))
    slope_max = arb(24) * (M0 ** (-arb_q(alpha_pre)))
    ok_s4_2 = (
        arb_le(lip_N, arb(1) / arb(2))
        and Fraction(12) * Fraction(4, 5) + Fraction(10) < Fraction(20)
        and arb_le(dist_log, log2)
        and arb_lt(slope_max, arb(1) / arb(8))
        and arb_lt(slope_max * arb_q(Fraction(3, 4)), arb(1) / arb(8))
    )
    chk.check("S4.2 stable/unstable family contraction and distortion", ok_s4_2)

    # Theorem 4.5 (bridge product estimate, n >= 200, L <= 6)
    # Middle window [3n/10, 7n/10]: >= 2n/5 - 1 integers, <= 2n/5 + 1 integers.
    # Bad <= 2 * beta_br * n / (1 - c_pre) = 4n/15. Good >= 2n/15 - 1 >= n/10 for n >= 30.
    # Factor: (2n/5 + 1) / (n/10) = 4 + 10/n <= 5 for n >= 10.
    # Observable perturbation: state diff at B_+ <= 20 M^{alpha - 0.3*alpha*n},
    # 6 * 2 * 2*pi * 20 = 480*pi * M^{alpha} * M^{-(0.3*alpha - 3*kappa)*n} <= M^{-sigma_br * n}
    gap_exp = Fraction(3, 10) * alpha_pre - 3 * kappa_br - sigma_br  # 0.21 - 0.1875 - 0.01 = 0.0125
    n_br_min = 200
    pert_ratio = arb(480) * pi * (M0 ** arb_q(alpha_pre - gap_exp * n_br_min))
    c_br_exact = Fraction(5) * 4 * 4 * Fraction(32, 3) * 4  # 1/s0^2 = 4 for s0 = 1/2
    ok_s4_3 = (
        Fraction(2) * beta_br / (1 - c_pre) == Fraction(4, 15)
        and Fraction(2, 5) - Fraction(4, 15) - Fraction(1, n_br_min) >= Fraction(1, 10)
        and Fraction(4) + Fraction(10, n_br_min) <= 5
        and gap_exp == Fraction(1, 80)
        and alpha_pre - gap_exp * n_br_min < 0
        and arb_lt(pert_ratio, arb(1))
        and c_br_exact < C_br
        and Fraction(1, B) == kappa_br
        and Fraction(3 * n_br_min, 10) >= 2
    )
    chk.check("S4.3 bridge estimate (C_br=4096, gap=1/80)", ok_s4_3, f"c_br_exact={c_br_exact}")

    # ------------------------------------------------------------------
    # Section 5: Cancellation scarcity
    # ------------------------------------------------------------------
    # 5.1 Matching count and pattern entropy
    logM_3 = arb(3).log() / M0.log()
    bad_coeff = 2 + 10 + 3 * (Fraction(1, 1) / (1 - c_hyp) + Fraction(3, 1) / (1 - c1))
    # Additive O(1) loss:
    #   Gamma_{tau,-}, Gamma_{ups,-} <= delta*n + log_M 3
    #   Gamma_{tau,+}, Gamma_{ups,+} <= 2*delta*n + log_M 3
    #   T = min(x_A, y_B) - 1 >= (1 - 2*delta)*n - log_M 3 - 2 - 1 = (1 - 2*delta)*n - 3 - log_M 3
    #   |R| > T - 2 >= (1 - 2*delta)*n - 5 - log_M 3
    #   |U| <= 10 * (delta*n + log_M 3)
    #   B_+ + B_- <= 3*delta*n * (1/(1-c) + 3/(1-c1)) + 2*log_M 3 * (1/(1-c) + 3/(1-c1))
    const_loss = arb(5) + logM_3 * (
        arb(1) + arb(10) + arb(2) * arb_q(Fraction(1, 1) / (1 - c_hyp) + Fraction(3, 1) / (1 - c1))
    )
    matched_at_tmin = arb_q(1 - delta_can * bad_coeff) * arb(t_min) - arb(10)
    pf = arb_q(p_frac)
    h_bin = -(pf * pf.log() + (arb(1) - pf) * (arb(1) - pf).log())
    gamma_raw = -pf * arb_q(Fraction(101, 1000)).log() - arb(2) * h_bin
    ok_s5_1 = (
        arb_lt(arb(2) * arb(2).sqrt(), arb(3))
        and arb_lt(logM_3, arb_q(Fraction(1, 100)))
        and 2 * rho_match - 1 == Fraction(1, 10)
        and arb_lt(const_loss, arb(10))
        and 1 - delta_can * bad_coeff > p_frac
        and arb_lt(arb_q(p_frac) * arb(t_min) + arb(1), matched_at_tmin)
        and arb_lt(arb_q(gamma_can), gamma_raw)
        and Fraction(1000, 101) < 10
        and 2 * 10 == C_can
        and Fraction(3 * t_min, 5) + 1 <= t_min - 2
        and arb_lt(arb(2), arb_q(1 - 2 * delta_can) * arb(t_min) - arb(3) - logM_3)
        and arb_lt(M0 ** (-arb_q(c_hyp)), arb_q(Fraction(1, 4)))
        and arb_lt(M0 ** (-arb_q(c_hyp + c1)), arb_q(Fraction(1, 2)))
        and arb_lt(arb_q(eta_cov) + arb(N_cov) * (M0 ** (-arb_q(c_hyp))), arb_q(Fraction(101, 1000)))
    )
    chk.check(
        "S5.1 greedy matching and pattern entropy",
        ok_s5_1,
        f"1-bad={1 - delta_can * bad_coeff}, gamma_raw={fmt_arb(gamma_raw)}",
    )

    # 5.2 Rescaled path derivatives (Lemma 5.5) with |D^p q_l| <= 20^p rho_l^p M^{1-pc} (2<=p<=5)
    gam = M0 ** arb_q(1 - 2 * c_hyp)  # M_0^{-9/10}
    ok_faa = True
    for p in range(2, 6):
        parts = set_partitions(p)
        # Check Bell number <= 52 and 2*(4*pi)^{p-1} <= 20^p / 2
        if len(parts) > 52:
            ok_faa = False
        if not arb_lt(arb(2) * ((arb(4) * pi) ** (p - 1)), arb(20 ** p) / arb(2)):
            ok_faa = False
        # Non-singleton-only partitions with >= 2 blocks: each block b>=2 gives 20^b * gam,
        # each block b=1 gives 2 <= 20; at least one block has b>=2.
        # Product <= 20^p * gam * (2*pi)^{p-1} * M * rho_l^p.
        non_sing = sum(1 for pt in parts if len(pt) >= 2 and max(pt) >= 2)
        if not arb_lt(arb(non_sing) * arb(20 ** p) * gam, arb(1) / arb(100)):
            ok_faa = False
    # Quotient E = Y1 / Y0: |Y1| <= 2 M^{-c}, 1/2 <= |Y0| <= 3/2,
    # |D^i Y0| <= 20^{i+1} gam, |D^i Y1| <= 20^{i+1} gam M^{-c} for 1 <= i <= 4.
    omega_b = [0]
    for i in range(1, 5):
        tot_i = 0
        for pt in set_partitions(i):
            s_blk = len(pt)
            prod_b = 1
            for b in pt:
                prod_b *= 20 ** (b + 1)
            tot_i += math.factorial(s_blk) * (2 ** (s_blk + 1)) * prod_b
        omega_b.append(tot_i)
    c_quot = []
    for p in range(1, 5):
        cp_val = 2 * (20 ** (p + 1)) + 2 * omega_b[p]
        for i in range(1, p):
            cp_val += math.comb(p, i) * (20 ** (p - i + 1)) * omega_b[i]
        c_quot.append(cp_val)
    ok_s5_2 = (
        ok_faa
        and arb_lt(arb_q(Fraction(101, 100)) / (arb(1) - gam), arb(2))
        and arb_le(arb(8) * pi * gam / (arb(1) - gam), arb(1))
        and arb_lt(arb(400) * gam, arb(1) / arb(2))
        and all(cv < 10 ** 14 for cv in c_quot)
        and arb_lt((arb(10) ** 14) * gam, arb(1))
        and arb_lt(arb(4) * (M0 ** (-arb_q(c_hyp))), arb(1))
        and arb_lt(arb(3) / (M0 - arb(4)), arb(4) / M0)
        and arb_lt(arb(1) / (M0 - arb(4)), arb(2) / M0)
    )
    chk.check("S5.2 rescaled path and quotient E derivatives", ok_s5_2, f"max_Cp={max(c_quot)}")

    # 5.3 Fourth derivative of R_j (Lemma 5.6)
    comp_sum = 0
    for comp in compositions(4):
        s_len = len(comp)
        denom = 1
        for pi_val in comp:
            denom *= math.factorial(pi_val)
        comp_sum += (math.factorial(4) // denom) * (4 ** s_len)
    # Check V_p: |D^p v(q_a)| <= 2 * (4*pi)^p M^{1 - c p l_a} (in fact (1 + 10^{-2})*(4*pi)^p)
    # For 1 <= p <= 4, non-singleton partitions of p: <= 15, each <= 20^p * gam * (2*pi)^p
    d4_pref = (arb(101) / arb(100)) ** 4 * ((arb(4) * pi) ** 4) * arb(comp_sum)
    exp_m = 7 * c_hyp - 5  # 33/20
    exp_d = 3 * c_hyp - 2  # 17/20
    geom_fac = arb(1) / ((arb(1) - M0 ** (-arb_q(exp_m))) * ((arb(1) - M0 ** (-arb_q(exp_d))) ** 4))
    d4_bound = d4_pref * geom_fac
    ok_s5_3 = (
        comp_sum == 8676
        and len(set_partitions(4)) == 15
        and arb_lt(arb(15 * (20 ** 4)) * gam, arb(1) / arb(100))
        and exp_m == Fraction(33, 20)
        and exp_d == Fraction(17, 20)
        and arb_lt(d4_bound, arb(10) ** 9)
        and Fraction(10 ** 9, 12) < 10 ** 8
    )
    chk.check("S5.3 L_j^2 |D^4 R_j| <= 10^9 M^{-53/20}", ok_s5_3, f"comp_sum={comp_sum}, pref={fmt_arb(d4_bound)}")

    # 5.4 Symbolic check of sec^{(4)}, (S^{-1})^{(4)}, and opposite-cosine model
    t_s = sp.Symbol("t", real=True)
    sec4 = sp.diff(1 / sp.cos(t_s), t_s, 4)
    sec4_exp = 24 / sp.cos(t_s) ** 5 - 20 / sp.cos(t_s) ** 3 + 1 / sp.cos(t_s)
    S_fn = sp.Function("S")(t_s)
    invS4 = sp.diff(1 / S_fn, t_s, 4)
    Sp1, Sp2, Sp3, Sp4 = [sp.diff(S_fn, t_s, j) for j in (1, 2, 3, 4)]
    invS4_exp = (
        24 * Sp1 ** 4 / S_fn ** 5
        - 36 * Sp1 ** 2 * Sp2 / S_fn ** 4
        + (6 * Sp2 ** 2 + 8 * Sp1 * Sp3) / S_fn ** 3
        - Sp4 / S_fn ** 2
    )
    X_s, sig_s = sp.symbols("X sig")
    rec1 = 1 / (X_s + sig_s) - (1 / X_s - sig_s / X_s ** 2 + sig_s ** 2 / (X_s ** 2 * (X_s + sig_s)))
    rec2 = 1 / (-X_s + sig_s) - (-1 / X_s - sig_s / X_s ** 2 - sig_s ** 2 / (X_s ** 2 * (X_s - sig_s)))
    # Check g'(y)/g(y) polynomial identity
    poly_g = 24 - 20 * y_s ** 2 + y_s ** 4
    poly_gp = 120 - 60 * y_s ** 2 + y_s ** 4
    ok_s5_sym = (
        sp.simplify(sec4 - sec4_exp) == 0
        and sp.simplify(invS4 - invS4_exp) == 0
        and sp.simplify(rec1) == 0
        and sp.simplify(rec2) == 0
        and sp.simplify(sp.diff(poly_g / y_s ** 5, y_s) + poly_gp / y_s ** 6) == 0
        and sp.expand(poly_gp - 5 * poly_g - 4 * y_s ** 2 * (10 - y_s ** 2)) == 0
    )
    chk.check("S5.4 symbolic sec^(4), (1/S)^(4), reciprocal, and g'/g", ok_s5_sym)

    # 5.5 Lagrange-Remez constant 4*e < 11 and cubic coeff bound max |a_j| <= 4 sup |P| <= 24 sup |P|
    h_s, a0, a1, a2, a3 = sp.symbols("h a0 a1 a2 a3", real=True)
    P_cub = a0 + a1 * h_s + a2 * h_s ** 2 + a3 * h_s ** 3
    P0 = P_cub.subs(h_s, 0)
    Pp1, Pm1 = P_cub.subs(h_s, 1), P_cub.subs(h_s, -1)
    Pph, Pmh = P_cub.subs(h_s, sp.Rational(1, 2)), P_cub.subs(h_s, sp.Rational(-1, 2))
    ok_remez = (
        arb_lt(arb(4) * e_const, arb(11))
        and sp.expand(P0 - a0) == 0
        and sp.expand((Pp1 + Pm1) / 2 - P0 - a2) == 0
        and sp.expand(sp.Rational(4, 3) * ((Pp1 - Pm1) / 2 - (Pph - Pmh)) - a3) == 0
        and sp.expand(sp.Rational(4, 3) * (Pph - Pmh) - sp.Rational(1, 6) * (Pp1 - Pm1) - a1) == 0
        and 4 <= 24
    )
    chk.check("S5.5 Lagrange-Remez constant 4e < 11 and cubic coeffs", ok_remez, f"4e={fmt_arb(arb(4)*e_const)}")

    # 5.6 ODE-Rolle-Lagrange constants for opposite and generic cases
    two_pi = arb(2) * pi
    four_pi = arb(4) * pi
    w_opp = [arb(0), arb(0)] + [two_pi] * 3 + [four_pi] * 4
    w_gen = [four_pi] * 4 + [two_pi] * 4 + [two_pi, two_pi]
    rho_opp, code_opp, n_opp = ode_remez_constant(w_opp, eta_e, n_sub)
    rho_gen, code_gen, n_gen = ode_remez_constant(w_gen, eta_e, n_sub)
    ok_ode = (
        arb_lt(rho_opp, arb_q(Fraction(3, 4)))
        and arb_lt(code_opp, arb(C_opp))
        and arb_lt(rho_gen, arb_q(Fraction(3, 4)))
        and arb_lt(code_gen, arb(C_gen))
        and arb_lt(arb_q(s_opp) * arb(C_opp), arb_q(Fraction(1, 8)))
        and n_opp == 851
        and n_gen == 951
    )
    chk.check(
        "S5.6 ODE-Rolle-Lagrange (opp & gen, N_sub=50)",
        ok_ode,
        f"rho_opp={fmt_arb(rho_opp)}, log10(C_opp)={fmt_arb(code_opp.log()/log10)}, "
        f"rho_gen={fmt_arb(rho_gen)}, log10(C_gen)={fmt_arb(code_gen.log()/log10)}",
    )

    # Also symbolically verify ODE annihilation and finite-difference identities
    p0, p1, p2, w_s, ph_s, x0_s = sp.symbols("p0 p1 p2 w ph x0", real=True)
    p_quad = p0 + p1 * h_s + p2 * h_s ** 2
    ok_ann = True
    for d_ord in (1, 3, 4):
        for j in range(d_ord):
            for trig_fn in (sp.cos, sp.sin):
                expr = h_s ** j * trig_fn(w_s * h_s + ph_s)
                for _ in range(d_ord):
                    expr = sp.diff(expr, h_s, 2) + w_s ** 2 * expr
                if sp.expand(expr) != 0:
                    ok_ann = False
    # Verify finite differences of p_quad at x_j = x0 + j/2 and D^4 G for a 2x2 Jacobi matrix
    px = [p_quad.subs(h_s, x0_s + sp.Rational(j, 2)) for j in range(4)]
    fd3 = sum(((-1) ** j) * math.comb(3, j) * px[j] for j in range(4))
    fd2 = px[2] - 2 * px[1] + px[0] - p2 / 2
    fd1 = px[2] - px[1] - sp.Rational(1, 2) * (p1 + p2 * (2 * x0_s + sp.Rational(3, 2)))
    v1_f, v2_f = sp.Function("v1")(t_s), sp.Function("v2")(t_s)
    J2 = sp.Matrix([[v1_f, -1], [-1, v2_f]])
    G2 = J2.inv()
    d4_formula = sp.zeros(2, 2)
    for comp in compositions(4):
        denom = 1
        term = G2
        for pv in comp:
            denom *= math.factorial(pv)
            term = term * J2.diff(t_s, pv) * G2
        d4_formula += ((-1) ** len(comp)) * sp.Rational(24, denom) * term
    ok_ann = (
        ok_ann
        and sp.expand(fd3) == 0
        and sp.expand(fd2) == 0
        and sp.expand(fd1) == 0
        and sp.cancel(G2.diff(t_s, 4)[0, 0] - d4_formula[0, 0]) == 0
        and sp.expand((1 - y_s ** 2) * (19 - y_s ** 2) + 5 - poly_g) == 0
    )
    chk.check("S5.7 symbolic ODE annihilation, finite diffs, and D^4 G", ok_ann)

    # 5.8 Slow-slope case (r <= r_star = 10^-16)
    # Check |S^{(j)}| / r^j bounds using exact Faa di Bruno + Leibniz
    # Ybar = Q_2'/r: |Ybar| <= 1 + 400*gam, |Ybar^{(j)}| <= 20^{j+1} r^j gam (1<=j<=4)
    # Q_2' = r*Ybar, |Q_2^{(b)}| <= 20^b r^b gam (b>=2)
    yb_b = [arb(1) + arb(400) * gam] + [arb(20 ** (j + 1)) * gam for j in range(1, 5)]
    yb2_b = [
        sum((arb(math.comb(j, i)) * yb_b[i] * yb_b[j - i] for i in range(j + 1)), arb(0))
        for j in range(5)
    ]
    # C(h) = cos(2*pi*Q_2(h)) + sigma_2(h), |C^{(j)}| / r^j:
    c_b = [arb(1) + arb(4) / M0]
    for j in range(1, 5):
        tot_j = arb(2) * (M0 ** (-arb_q(1 + c_hyp)))
        for pt in set_partitions(j):
            term = two_pi ** len(pt)
            for b in pt:
                if b == 1:
                    term *= yb_b[0]
                else:
                    term *= arb(20 ** b) * gam
            tot_j += term
        c_b.append(tot_j)
    s_b = [
        sum((arb(math.comb(j, i)) * yb2_b[i] * c_b[j - i] for i in range(j + 1)), arb(0))
        for j in range(5)
    ]
    s_caps = [arb(2), arb(7), arb(45), arb(300), arb(2000)]
    ok_s_deriv = all(arb_lt(s_b[j], s_caps[j]) for j in range(5))
    # When |S| <= 1/100: |cos(2*pi*Q_2)| <= 11/1000, |S'| >= 6 r
    cos_max = arb_q(Fraction(1, 100)) / ((arb(1) - arb(400) * gam) ** 2) + arb(4) / M0
    sin_min = (arb(1) - arb_q(Fraction(11, 1000)) ** 2).sqrt()
    sp_lo = two_pi * ((arb(1) - arb(400) * gam) ** 3) * sin_min - yb2_b[1] * c_b[0] - yb2_b[0] * arb(2) * (M0 ** (-arb_q(1 + c_hyp)))
    # Relative error of Phi_2^{(4)} vs 24 (S')^4 / (r^2 S^5) when |S| <= 1/100 and 6r <= |S'| <= 7r:
    rel_t1 = Fraction(36, 24) * Fraction(45, 36)
    rel_t2 = Fraction(6 * 45 * 45 + 8 * 7 * 300, 24 * (6 ** 4))
    rel_t3 = Fraction(2000, 24 * (6 ** 4))
    # |S(0)| >= w0: |S| >= w0/2, |Phi_2^{(4)}| <= C_p2 * r^2 / w0^5
    c_p2 = (24 * (7 ** 4) + 36 * (7 ** 2) * 45 * 2 + (6 * 45 * 45 + 8 * 7 * 300) * 4 + 2000 * 8) * 32
    phi2_big_s = Fraction(c_p2) * (r_star ** 2) / (w0 ** 5)
    # r/w > d0: |Phi_2^{(4)}| >= (15552/32768) * d0^5 / r^3 >= 2 * B_sl
    phi2_dom = Fraction(12 * (6 ** 4), 8 ** 5) * (d0 ** 5) / (r_star ** 3)
    # r/w <= d0: ratio (S'(h)/S'(0))^4 / (S(h)/S(0))^5
    rat_hi = ((1 + 8 * d0) ** 4) / ((1 - 7 * d0) ** 5) - 1
    rat_lo = 1 - ((1 - 8 * d0) ** 4) / ((1 + 7 * d0) ** 5)
    # Model band:
    g_min = arb(5) * (two_pi ** 4)
    g_max = arb(24) * (two_pi ** 4) * (arb_q(zeta_sl) ** (-5))
    band_d = (arb(1) / arb(5)) * ((arb(1) + arb_q(2 * mu_sl)) / (arb(1) - arb_q(2 * mu_sl))).log()
    band_len = (arb(4) / pi) * arb_q(mu_sl).sqrt()
    # Error eps_sl = 10^8 M^{-33/20} + 16 M^{21/10 - 3*c1} + 2*10^4 M^{-9/10} / zeta_sl^2
    exp_slow = 2 * rho_match + 1 - 3 * c1  # -21/50
    eps_sl = (
        arb(10 ** 8) * (M0 ** (-arb_q(exp_m)))
        + arb(16) * (M0 ** arb_q(exp_slow))
        + arb(2 * 10 ** 4) * gam / (arb_q(zeta_sl) ** 2)
    )
    sub_sl = arb(11 * 30) * ((eps_sl / arb_q(Fraction(1, 5))) ** arb_q(Fraction(1, 4)))
    total_sl = arb_q(Fraction(5, 2) * zeta_sl) + arb_q(Fraction(2, 100)) + sub_sl
    ok_s5_slow = (
        ok_s_deriv
        and arb_lt(cos_max, arb_q(Fraction(11, 1000)))
        and arb_lt(arb(6), sp_lo)
        and rel_t1 + rel_t2 + rel_t3 < 3
        and 7 * r_star < w0 / 2
        and 2 * w0 < Fraction(1, 100)
        and 1 + 7 * d0 < 2
        and Fraction(45, 6) < 8
        and 1000 * mu_sl == Fraction(1, 5)
        and phi2_big_s < 1000
        and phi2_dom > 2 * B_sl
        and rat_hi < 70 * d0
        and rat_lo < 70 * d0
        and 6 * (1 + 70 * d0) < 7
        and 7 * w0 + 70 * d0 < mu_sl
        and arb_lt(arb(7700), g_min)
        and arb_lt(g_max, arb(B_sl))
        and arb_lt(band_d, arb_q(mu_sl))
        and arb_lt(band_len, arb_q(Fraction(2, 100)))
        and exp_slow == Fraction(-21, 50)
        and arb_lt(total_sl, arb_q(eta_cov))
        and 10 + 11 * 4 <= N_cov
    )
    chk.check(
        "S5.8 slow-slope cover (r <= 10^-16)",
        ok_s5_slow,
        f"band_len={fmt_arb(band_len)}, total_sl={fmt_arb(total_sl)}",
    )

    # 5.9 Uniform |U_i - y_i| <= 10^4 M^{1-2c} bound (for i=1,2, all r in (0, 1])
    # |Q_i - a_i| <= (1/2) * 400 * |b_i|^2 * gam <= 200 * gam
    # |Q_i'/|b_i| - sgn(b_i)| <= 400 * |b_i| * gam <= 400 * gam
    # |(Q_i'/|b_i|)^2 - 1| <= 400*gam*(2 + 400*gam) <= 900*gam
    # |cos(2*pi*Q_i) - cos(2*pi*a_i)| <= 2*pi * 200 * gam
    # |sigma_i| <= 4 / M <= 4 * gam (since M^{-1} <= M^{-9/10})
    u_diff_coeff = arb(900) * (arb(1) + arb(4) / M0) + two_pi * arb(200) + arb(4)
    ok_u_diff = (
        arb_lt(arb(400) * (arb(2) + arb(400) * gam), arb(900))
        and arb_lt(u_diff_coeff, arb(10 ** 4))
        and arb_lt(arb(10 ** 4) * gam, arb_q(zeta_sl) / arb(2))
        and arb_lt(arb(10 ** 4) * gam, arb_q(zeta1_gen * r_star) / arb(2))
    )
    chk.check("S5.9 |U_i - cos(2*pi*a_i)| <= 10^4 M^{-9/10}", ok_u_diff, f"coeff={fmt_arb(u_diff_coeff)}")

    # 5.10 Opposite-cosine approximation and cover (ell <= lam_opp = 10^-83)
    # On |cos(2*pi*x)| >= zeta/2 and |y| >= 1/2 (with 0 < zeta <= 1):
    #   |f_x| = 2*pi |y|^{-2} |sin| |cos|^{-2} <= 2*pi * 4 * 4 zeta^{-2} = 32*pi zeta^{-2}
    #   |f_y| = 2 |y|^{-3} |cos|^{-1} <= 2 * 8 * 2 zeta^{-1} = 32 zeta^{-1}
    #   |f_xx| = (2*pi)^2 |y|^{-2} (1 + sin^2) |cos|^{-3} <= 4*pi^2 * 4 * 2 * 8 zeta^{-3} = 256*pi^2 zeta^{-3}
    #   |f_xy| = 4*pi |y|^{-3} |sin| |cos|^{-2} <= 4*pi * 8 * 4 zeta^{-2} = 128*pi zeta^{-2}
    #   |f_yy| = 6 |y|^{-4} |cos|^{-1} <= 6 * 16 * 2 zeta^{-1} = 192 zeta^{-1}
    #   |B_x| = 4*pi |y|^{-2} |sin| |cos|^{-3} <= 4*pi * 4 * 8 zeta^{-3} = 128*pi zeta^{-3}
    #   |B_y| = 2 |y|^{-3} |cos|^{-2} <= 2 * 8 * 4 zeta^{-2} = 64 zeta^{-2}
    f_sym = y_s ** (-2) / sp.cos(2 * sp.pi * x_s)
    B_sym = y_s ** (-2) / sp.cos(2 * sp.pi * x_s) ** 2
    ok_f_sym = (
        sp.simplify(sp.diff(f_sym, x_s) - 2 * sp.pi * y_s ** (-2) * sp.sin(2 * sp.pi * x_s) / sp.cos(2 * sp.pi * x_s) ** 2) == 0
        and sp.simplify(sp.diff(f_sym, y_s) + 2 * y_s ** (-3) / sp.cos(2 * sp.pi * x_s)) == 0
        and sp.simplify(sp.diff(f_sym, x_s, 2) - (2 * sp.pi) ** 2 * y_s ** (-2) * (1 + sp.sin(2 * sp.pi * x_s) ** 2) / sp.cos(2 * sp.pi * x_s) ** 3) == 0
        and sp.simplify(sp.diff(f_sym, x_s, y_s) + 4 * sp.pi * y_s ** (-3) * sp.sin(2 * sp.pi * x_s) / sp.cos(2 * sp.pi * x_s) ** 2) == 0
        and sp.simplify(sp.diff(f_sym, y_s, 2) - 6 * y_s ** (-4) / sp.cos(2 * sp.pi * x_s)) == 0
        and sp.simplify(sp.diff(B_sym, x_s) - 4 * sp.pi * y_s ** (-2) * sp.sin(2 * sp.pi * x_s) / sp.cos(2 * sp.pi * x_s) ** 3) == 0
        and sp.simplify(sp.diff(B_sym, y_s) + 2 * y_s ** (-3) / sp.cos(2 * sp.pi * x_s) ** 2) == 0
    )
    df1 = arb(32) * pi + arb(32)
    df2 = arb(256) * (pi ** 2) + arb(2) * arb(128) * pi + arb(192)
    dB1 = arb(128) * pi + arb(64)
    # With |Q_i'''| <= 20^3 M^{1-3c} = 8000 M^{1-3c}:
    #   |E_i| <= 8000/6 M^{1-3c}, |E_i'| <= 8000/2 M^{1-3c} => max(|E|, |E'|) <= 8000 M^{1-3c}
    #   max(|Q_1 - a|, |y - b_1|) <= 400 gam
    #   |p|, |p'| <= 3 ell; |E|, |E'| <= 8000 M^{1-3c} <= ell (since ell >= K^{-1} > M^{-1})
    #   |sigma_i| <= 3 K^{-1} <= 3 ell (since |E_i_quot| <= 4 M^{-c} < 1)
    #   |E_rec| <= 2 * 4 * (3 ell)^2 / ((zeta/2)^2 * (zeta/4)) = 1152 ell^2 zeta^{-3}
    #   |E_f| <= df1 * 8000 M^{1-3c} zeta^{-2} + (1/2) * df2 * (3 ell)^2 zeta^{-3} + df2 * (400 gam) * (3 ell) zeta^{-3}
    #   sigma replacement: 2 * (4 K^{-1} M^{-c}) * 4 * 4 zeta^{-2} = 128 ell M^{-c} zeta^{-2}
    #   B replacement: 2 K^{-1} * dB1 * (400 gam + 400 gam + 4 ell) zeta^{-3}
    #   |eps| / ell <= M * (10^8 M^{-33/20} + 16 * 4 * M^{1 - 3*c1}) = 10^8 M^{-13/20} + 64 M^{-13/25}
    c_ell_term = arb(1152) + arb(9) * arb(4000) / arb(2) + arb(2) * arb(500) * arb(4)
    c_m_term = (
        arb(200) * arb(8000)
        + arb(4000) * arb(1200)
        + arb(128)
        + arb(2) * arb(500) * arb(800)
        + arb(10 ** 8)
        + arb(64)
    )
    exp_opp_m = min(2 * c_hyp - 1, 3 * c_hyp - 2, c_hyp, 7 * c_hyp - 6, 3 * c1 - 2)  # 13/25
    opp_err_max = arb(10 ** 9) * (arb_q(zeta_opp) ** (-3)) * (arb_q(lam_opp) + M0 ** (-arb_q(exp_opp_m)))
    ok_s5_opp = (
        ok_f_sym
        and arb_lt(df1, arb(200))
        and arb_lt(df2, arb(4000))
        and arb_lt(dB1, arb(500))
        and arb_lt(c_ell_term, arb(10 ** 9))
        and arb_lt(c_m_term, arb(10 ** 9))
        and exp_opp_m == Fraction(13, 25)
        and arb_lt(arb(8000) * (M0 ** arb_q(2 - 3 * c_hyp)), arb(1))
        and arb_lt(arb(400) * gam + arb(4) * arb_q(lam_opp), arb_q(zeta_opp) / arb(100))
        and arb_lt(two_pi / arb(100), arb(1) / arb(2))
        and arb_lt(arb(3) * arb_q(lam_opp), arb_q(zeta_opp) / arb(4))
        and arb_lt(opp_err_max, arb_q(s_opp))
        and arb_lt(arb(8) / pi, arb(8))
        and 1 - lam_opp > Fraction(1, 2)
        and arb_lt(arb_q(Fraction(5, 2) * zeta_opp) + arb_q(eta_e), arb_q(eta_cov))
        and n_opp + 5 <= N_cov
        and arb_lt(arb(400) * gam, arb_q(lam_opp))
        and arb_lt(arb(1) / (M0 - arb(4)), arb_q(lam_opp))
    )
    chk.check(
        "S5.10 opposite-cosine cover (lam=10^-83)",
        ok_s5_opp,
        f"log10(err)={fmt_arb(opp_err_max.log()/log10)}, log10(s_opp)=-66",
    )

    # 5.11 Generic-case cover (r in (r_star, 1], no opposite alignment <= lam_opp)
    # r in (r_star, 1/2]:
    #   r^2 |P(h)| <= 2/zeta1 + 2/(zeta1*r) + 1 <= 2001 / r_star
    #   |F(h)| <= (3 * r^2 |P| + 2) * 10^4 * gam + 4 * (10^8 M^{-33/20} + 16 M^{1-3*c1})
    r2_eps = arb(10 ** 8) * (M0 ** (-arb_q(exp_m))) + arb(16) * (M0 ** arb_q(1 - 3 * c1))
    r2_p_lo = arb(2) / arb_q(zeta1_gen) + arb(2) / arb_q(zeta1_gen * r_star) + arb(1)
    f_err_lo = (arb(3) * r2_p_lo + arb(2)) * arb(10 ** 4) * gam + arb(4) * r2_eps
    # r in (1/2, 1]:
    #   r^2 |P(h)| <= 2/0.002 + 2/0.001 + 1 = 3001, so |P(h)| <= 4 * 3001 < 13000
    #   If ||P||_coeff > H0_gen = 10^14: |{|P| <= 13000}| <= 11 * (24 * 13000 / H0_gen)^{1/3} < 0.08
    r2_p_hi = arb(3001)
    p_hi_cap = arb(13000)
    cubic_len = arb(11) * ((arb(24) * p_hi_cap / arb(H0_gen)) ** arb_q(Fraction(1, 3)))
    f_err_hi = (arb(3) * r2_p_hi + arb(2)) * arb(10 ** 4) * gam + arb(4) * r2_eps
    fpp_coeff = arb(8) + arb(48) * pi + arb(64) * (pi ** 2) + arb(8) * (pi ** 2)
    ok_s5_gen = (
        arb_lt(r2_eps, arb(1))
        and arb_lt(f_err_lo, arb_q(s_lo))
        and arb_lt(arb_q(s_lo) * arb(C_gen), arb_q(r_star ** 3))
        and 4 * 3001 < 13000
        and arb_lt(cubic_len, arb_q(eta_e))
        and arb_lt(f_err_hi, arb_q(s_hi))
        and arb_lt(arb_q(s_hi) * arb(C_gen), arb_q(lam_opp) / arb(4))
        and arb_lt(arb(4) * arb(H0_gen) * arb_q(lam_opp), arb_q(Fraction(1, 10)))
        and arb_lt(arb(5), two_pi * arb_q(Fraction(9, 10)))
        and arb_lt(fpp_coeff, arb(1000))
        and Fraction(9, 4000) > Fraction(1, 5000)
        and Fraction(1, 1000 * H0_gen) < Fraction(1, 2)
        and arb_lt(two_pi * arb_q(lam_opp), pi / arb(2))
        and arb_lt(arb_q(lam_opp) / arb(4), arb(1) / (arb(5000) * arb(H0_gen)))
        and arb_lt(arb_q(Fraction(5, 2) * zeta1_gen * 2) + arb_q(eta_e), arb_q(eta_cov))
        and n_gen + 10 <= N_cov
        and 10 + 3 <= N_cov
    )
    chk.check(
        "S5.11 generic-case cover (lo & hi)",
        ok_s5_gen,
        f"log10(f_err_lo)={fmt_arb(f_err_lo.log()/log10)}, log10(f_err_hi)={fmt_arb(f_err_hi.log()/log10)}, "
        f"cubic_len={fmt_arb(cubic_len)}",
    )

    # ------------------------------------------------------------------
    # Section 6: Two-sided potential balance across scales
    # ------------------------------------------------------------------
    # Check chi and rho symbolic/rational properties
    L_chi = Fraction(3, 2) / (u1 - u0)
    L_chip = Fraction(6, 1) / ((u1 - u0) ** 2)
    C_chi = max(L_chi, (L_chip + L_chi ** 2) / 8)
    # rho(u) = u - (4/beta)*(u - beta/2)^2 on [beta/2, 5*beta/8]:
    u_s, b_s = sp.symbols("u b", positive=True)
    rho_mid = u_s - (4 / b_s) * (u_s - b_s / 2) ** 2
    # Also verify the two-sided potential AM-GM identity
    amgm_diff = (
        ((c1s + c2s) / 2) * ((c3s + c4s) / 2)
        - (c1s * c2s + c3s * c4s) / 2
        - ((c1s - c2s) ** 2 + (c3s - c4s) ** 2) / 8
        + ((c1s + c2s) / 2 - (c3s + c4s) / 2) ** 2 / 2
    )
    ok_rho = (
        sp.simplify(rho_mid.subs(u_s, b_s / 2) - b_s / 2) == 0
        and sp.simplify(rho_mid.subs(u_s, 5 * b_s / 8) - 9 * b_s / 16) == 0
        and sp.simplify(sp.diff(rho_mid, u_s).subs(u_s, b_s / 2) - 1) == 0
        and sp.simplify(sp.diff(rho_mid, u_s).subs(u_s, 5 * b_s / 8)) == 0
        and sp.simplify(sp.diff(rho_mid, u_s, 2) + 8 / b_s) == 0
        and sp.expand(amgm_diff) == 0
        and Fraction(9, 16) * beta < Fraction(1, 2)
        and L_chi == Fraction(36, 5) / beta
        and L_chip == Fraction(3456, 25) / (beta ** 2)
    )
    chk.check("S6.1 chi and rho regularity and bounds", ok_rho)

    # Check all exact rational inequalities of Lemma 6.1, Lemma 6.2, Step 1, Step 2
    t_frac = Fraction(1, 2 ** k_t)  # 2^-9
    sk1_frac = Fraction(1, 2 ** K1)  # 2^-22
    r2_frac = Fraction(1, M2)  # 2^-32
    # In Step 2, 2 D_w + 4 delta_H <= 2*(3*sk1) + 2*r2 + 2*beta*B*r2 + 4*delta_H
    # (here D(fast side) <= beta*B*r2, and 4*delta_H <= r2 since delta_H/r2 <= zeta2/4)
    can_lhs_frac = 6 * sk1_frac + (3 + 2 * beta * B) * r2_frac
    ok_s6_rat = (
        # Lemma 6.1: R*zeta + 2.5*zeta <= beta/128 < beta/32 = gamma/2
        (R1 + Fraction(5, 2)) * zeta1 < beta / 128
        and (R2 + Fraction(5, 2)) * zeta2 < beta / 128
        and Fraction(7, 2) * R1 * zeta1 < beta
        and Fraction(7, 2) * R2 * zeta2 < beta
        and 1 - eps - Fraction(1, 2) > Fraction(2, 5)
        # Step 1 Case (a) and Case (b)
        and u0 - beta / 64 > u0 / 2
        and u0 - beta / 64 > beta / 32
        and u1 + beta / 64 < Fraction(3, 4) * beta
        and Fraction(1, 4) - beta / 128 > u2
        and Fraction(1, 64) * beta < u0 / 2  # beta*B/M1 < u0/2
        and (Fraction(15, 16) - Fraction(3, 64)) * beta > Fraction(3, 4) * beta
        and (Fraction(15, 16) * Fraction(7, 16) - Fraction(3, 64)) * beta > u1
        and (1 - eps) * Fraction(9, 16) - beta / 64 > Fraction(7, 16)
        and beta / 128 + beta / 128 < u0 / 2
        # Lemma 6.2 (middle-speed extension)
        and T_mid * zeta_mid == beta / 256
        and beta / 32 - beta / 256 > beta / 64
        and Fraction(3, 4) * beta + beta / 256 < Fraction(13, 16) * beta
        and Fraction(13, 16) * beta + 2 * (beta / 64 + zeta_mid / 4) < beta
        and zeta_mid < beta / 64
        # Step 2 truncation (h(-s, s) <= beta/8)
        and 1 - eps - beta / 2 > beta / 4
        # Step 2 Case (a)
        and beta / 8 - beta / 64 > beta / 32
        and u2 + beta / 64 < Fraction(3, 4) * beta
        # Step 2 Case (b) cancellation (L < 3*sk1)
        and beta / 4 - can_lhs_frac > 2 * t_frac
        and can_lhs_frac < delta * t_frac
        and 1 + 3 * sk1_frac + t_frac < 3
        # Step 2 Case (b) q_j(y) = 0 and window [-3s, 3s]
        and beta * B * r2_frac + 4 * sk1_frac < u0
        and 1 + 2 * sk1_frac < 2
        and 2 + 2 * sk1_frac < 3
        and Fraction(4 * M2 + 1, M2 // (2 ** K1)) <= 5 * (2 ** K1)
        and (Fraction(15, 16) - Fraction(3, 64)) * beta > u2
        and Fraction(31, 32) * beta - beta / 256 > Fraction(15, 16) * beta
        and Fraction(31, 32) * beta + beta / 128 < beta
        and Fraction(1, 4) + beta / 256 < Fraction(1, 2)
        and u1 + beta / 128 < Fraction(1, 4)
        and 1 - eps - Fraction(13, 16) * beta > Fraction(2, 5)
        and 2 * (beta / 64 + zeta_mid / 4) < beta
        and beta < Fraction(2, 5)
        and beta * B * r2_frac / 2 < beta / 8
        and 1 + 3 * sk1_frac < 2
        and 2 * sk1_frac < 1
        and 4 * M2 + 1 < R2
        and 2 * B * B - 2 * B + 1 < 2 * B * B
        and zeta1 / 4 < beta / 128
        and zeta2 < 1
    )
    chk.check("S6.2 all exact rational inequalities of Section 6", ok_s6_rat)

    # Lipschitz constant of W_i = J + V in l_infty on [0, 1]^3 is <= 2 + 4 = 6.
    # In Step 1: C_exc1, C_mid1; in Step 2: C_exc2, C_mid2
    # For Exc with R and zeta: <= R^2 ordered pairs (i, k) (1<=i<=R-1, 0<=k<=R => (R-1)*(R+1) < R^2).
    # Each pair: (C_br / zeta^2) * (9 e_N + 2 M^{-sigma B r_min}) * (4 e_N / zeta)
    #   = (36 C_br / zeta^3) e_N^2 + (8 C_br / zeta^3) M^{-sigma B r_min} e_N.
    c_exc1 = Fraction(36 * C_br * R1 * R1) / (zeta1 ** 3)
    c_exc2 = Fraction(36 * C_br * R2 * R2) / (zeta2 ** 3)
    # Lemma 6.2 Case (ii): <= 2*B^2 indices t, each (C_br / zeta_mid^2) * (9 e_N + 2 M^{-...}) * (128 e_N / beta)
    c_mid_ii = Fraction(2 * B * B * C_br * 9 * 128) / (zeta_mid ** 2 * beta)
    # Lemma 6.2 Case (i): per weight W with sum E[W] <= 9 e_N: C_br * 9 * 128 / beta
    c_mid_i_unit = Fraction(C_br * 9 * 128) / beta
    # Step 1: sum E[(Delta_tilde_j)_+] <= 2*P(Exc1) + 2*P(Mid_ii) + C_chi * 2 * (Case i unit)
    c_q_quad = 2 * c_exc1 + 2 * c_mid_ii + 2 * C_chi * c_mid_i_unit
    # Step 2: dividing by (9/16)*beta:
    #   e_N <= (32/(9*beta)) e_{s_K1} + (128/(9*beta)) delta_H / s_K1
    #          + 2 * (sum P(Exc2) + sum P(F_j) + sum P(Mid_ii))
    #          + (32/(9*beta)) * (1/beta) * (Case i unit) * e_N^2   [since J + V/beta <= (1/beta)(J+V)]
    #          + 10 * K1 * 2^{K1} * ( (1/u0) e_{s_K1} + sum E[(Delta_tilde_k)_+] )
    c_bal_q = 10 * K1 * (2 ** K1)
    c_bal_exact = Fraction(32, 9) / beta + Fraction(c_bal_q) / u0
    c_quad_exact = (
        2 * c_exc2
        + 2 * c_mid_ii
        + (Fraction(32, 9) / (beta ** 2)) * c_mid_i_unit
        + c_bal_q * c_q_quad
    )
    # Linear error from M^{-sigma B r_min}: <= C_quad * M^{-sigma B r_min} (since 2 < 9 in every term).
    # Cancellation sum: sum_{j >= K1} R2 * C_can * exp(-gamma_can * 2^{-k_t} * s_j)
    #   <= 2 * R2 * C_can * exp(-y) <= 4 * R2 * C_can / y^2 with y = gamma_can * 2^{-k_t} * s_K1
    #   so 2 * sum P(F_j) <= 8 * R2 * C_can / (gamma_can * 2^{-k_t})^2 / s_K1^2 <= 1 / s_K1 for s_K1 >= 10^99
    s_K1_min = sqrt_K_min / arb(2)  # since K >= 10^200, s_K1 > sqrt(K)/2 >= 5e99
    r_min = s_K1_min / arb(M2)
    can_rem_times_sK1 = arb_q(Fraction(8 * R2 * C_can) / ((gamma_can * t_frac) ** 2)) / s_K1_min
    c_rem_exact = arb_q(Fraction(128, 9) / beta) * delta_H_max + can_rem_times_sK1
    # Since M^{-sigma_br * B * r_min} <= M^{-1} (as sigma_br * B * r_min >= 1):
    ok_s6_const = (
        (R1 - 1) * (R1 + 1) < R1 * R1
        and (R2 - 1) * (R2 + 1) < R2 * R2
        and c_bal_exact < C_bal
        and c_quad_exact < C_quad
        and arb_lt(arb(2 ** K1 * M1 * m0), sqrt_K_min)
        and arb_lt(delta_H_max / r_min, arb_q(min(zeta1, zeta2, zeta_mid)) / arb(4))
        and arb_lt(arb(200), arb(B) * r_min)
        and arb_lt(arb(1), arb_q(sigma_br) * arb(B) * r_min)
        and arb_lt(M0 ** (-1), arb_q(min(zeta1, zeta2, beta / 64)) / arb(2))
        and arb_lt(arb(C_quad) * (M0 ** (-1)), arb_q(Fraction(1, 4)))
        and arb_lt(arb(t_min), arb_q(t_frac) * s_K1_min)
        and arb_lt(arb(1), arb_q(gamma_can * t_frac) * s_K1_min)
        and arb_lt(log2, arb(1))
        and arb_lt(M0 ** (-1), arb_q(Fraction(1, 2)))
        and arb_lt(can_rem_times_sK1, arb(1))
        and arb_lt(c_rem_exact, arb(C_rem))
        and arb_lt(arb_q(Fraction(128, 9) / beta) * delta_H_max + arb(1), arb(C_rem))
    )
    chk.check(
        "S6.3 balance constants (C_bal=5e11, C_quad=1e71, C_rem=1e4)",
        ok_s6_const,
        f"log10(C_bal)={fmt_arb(arb_q(c_bal_exact).log()/log10)}, "
        f"log10(C_quad)={fmt_arb(arb_q(c_quad_exact).log()/log10)}, "
        f"c_rem={fmt_arb(c_rem_exact)}",
    )

    # ------------------------------------------------------------------
    # Section 7: Bootstrap and final bounds in Theorem 1.1 & Corollary 1.2
    # ------------------------------------------------------------------
    e0_coeff = 5 * (10 ** 7)  # e_{s_K1} <= 5e7 K^{-1/2}
    theta_coeff = 10 ** 20    # theta = 10^20 K^{-1/2}
    # 2 * C_bal * e0_coeff + 2 * C_rem * 2 <= theta_coeff
    close_coeff = 2 * C_bal * e0_coeff + 4 * C_rem
    # Doubling: 4001 * theta_coeff + 2 * C_dbl <= 5000 * theta_coeff
    dbl_coeff = 4001 * theta_coeff + 2 * C_dbl
    # Quadratic absorption: C_quad * 5000 * theta_coeff * K^{-1/2} <= 1/4
    quad_check = arb(C_quad) * arb(5000) * arb(theta_coeff) / K_at_k0.sqrt()
    # Convert K^{-1/2} to k^{-1/2}: 10^20 / sqrt(2*pi) < 4e19
    e_inf_k_coeff = arb(theta_coeff) / (arb(2) * pi).sqrt()
    # log M / log k at k = k0 (decreasing in k since log(2*pi + 4/k) / log k decreases)
    log_k0 = arb(k0).log()
    log_M_k0 = M_at_k0.log()
    ent_k_coeff = e_inf_k_coeff * (log_M_k0 / log_k0)
    err_at_k0 = arb(10 ** 20) * log_k0 / arb(k0).sqrt()
    log_pi_k0 = (pi * arb(k0)).log()
    deficit_extra = (arb(1) + arb(2) / (pi * arb(k0))).log() + arb(10) ** (-77)
    ok_s7 = (
        arb_lt(arb(6) * M0, K_at_k0)
        and e0_coeff < theta_coeff
        and close_coeff <= theta_coeff
        and dbl_coeff <= 5000 * theta_coeff
        and arb_lt(quad_check, arb_q(Fraction(1, 4)))
        and arb_lt(e_inf_k_coeff, arb(4) * (arb(10) ** 19))
        and arb_lt(ent_k_coeff, arb(10 ** 20))
        and arb_lt(err_at_k0, arb(10) ** (-77))
        and arb_lt(arb(1) / arb(k0), arb(10) ** (-77))
        and arb_lt(deficit_extra, arb(10) ** (-76))
        and arb_lt(log2 + arb(10) ** (-76), arb_q(Fraction(7, 10)))
        and arb_lt(arb(460), log_pi_k0 - arb(10) ** (-77))
        and arb_lt(arb(460), log_M_k0 - arb_q(Fraction(7, 10)))
        and arb_lt(log_pi_k0 + arb(1) / arb(k0), log_M_k0)
        and arb_lt(arb(4) * (arb(10) ** 19) / arb_q(1 - eps), arb(5) * (arb(10) ** 19))
        and arb_lt(arb(5) * (arb(10) ** 19) / arb(k0).sqrt(), arb(10) ** (-80))
        and arb_lt(arb(4) * (arb(10) ** 19) / arb_q(1 - eps - Fraction(1, 2)) / arb(k0).sqrt(), arb(10) ** (-80))
        and arb_lt(arb(1) / arb(k0), log2)
        and arb_lt(e_const ** 2, arb(k0))
        # Remark 1.3 and Section 1.2 numerical comparisons
        and arb_lt(two_pi * arb(10 ** 6), arb_q(Fraction(63, 10)) * arb(10 ** 6))
        and arb_lt((two_pi * arb(10 ** 6) + arb(4)).log(), arb(16))
        and arb_lt(arb_q(Fraction(4, 100)), log2 / (two_pi * arb(10 ** 6) + arb(4)).log())
        and (2 ** 50000) > (10 ** 15051)
    )
    chk.check(
        "S7.1 bootstrap and Theorem 1.1 / Corollary 1.2 bounds",
        ok_s7,
        f"quad_check={fmt_arb(quad_check)}, err_at_k0={fmt_arb(err_at_k0)}, log(pi*k0)={fmt_arb(log_pi_k0)}",
    )

    print(f"Summary: {chk.passed} passed, {chk.failed} failed")
    if chk.failed == 0:
        print("VERIFIED")
        return 0
    print("NOT VERIFIED")
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
