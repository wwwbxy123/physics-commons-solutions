#!/usr/bin/env python3
"""Exact symbolic and rational verification script for PROOF.md (PC-90748).

Uses only exact integer, fractions.Fraction, and sympy arithmetic.
Accepts no command-line arguments (exits 2 on extra arguments).
"""

from fractions import Fraction
import itertools
import math
import sys
import sympy as sp

PASSED = 0


def check(cond: bool, msg: str) -> None:
  global PASSED
  if not cond:
    sys.stdout.write(f"FAIL: {msg}\nNOT VERIFIED\n")
    sys.exit(1)
  PASSED += 1


def check_eq(lhs, rhs, msg: str) -> None:
  check(lhs == rhs, f"{msg}: got {lhs!r}, expected {rhs!r}")


def check_sym_zero(expr, msg: str) -> None:
  val = sp.simplify(expr)
  check(val == 0, f"{msg}: simplified to {val!r}")


def verify_exponents_and_l_powers() -> None:
  # Scaling exponents a where parameter = N^{-a}.
  a_eps = Fraction(1, 2)
  a0 = Fraction(1, 500)      # tau_0
  a1 = Fraction(2, 125)      # tau_1
  ad = Fraction(3, 100)      # delta
  a2 = Fraction(1, 10)       # R_2 (and tau_2 up to 1/(4 V_*))
  aw = Fraction(4, 25)       # w_0
  a3 = Fraction(1, 5)        # R_3
  ath = Fraction(3, 20)      # theta_0
  a12 = Fraction(1, 20)      # eta_12
  am = Fraction(1, 10)       # tau_m

  q0 = 504
  k_max = 4 * q0 + 2
  c_star = 3 * (q0 + 1)
  check_eq(k_max, 2018, "K = 4*q_0 + 2")
  check_eq(c_star, 1515, "C_* = 3*(q_0 + 1)")

  # Asymptotic ordering inequalities (N -> infinity).
  check(0 < a0 < a1 < ad < a_eps, "0 < a0 < a1 < ad < a_eps")
  check(a1 < a2 < a3 < a_eps, "a1 < a2 < a3 < a_eps (R_2 <= tau_1, R_3 << tau_2, eps << R_3)")
  check(0 < aw < a_eps, "0 < aw < a_eps (eps <= w_0 <= 1/2)")
  check(0 < a12 and 0 < ath and 0 < am, "positive a12, ath, am")
  check(2 * a_eps - 2 * a1 > 0, "eps^2 / tau_1^2 -> 0 (Lemma 8.2)")

  # Proposition 6.2: all 24 per-cluster R_2 decay exponents (N^{-exp}).
  r2_cases = {
      "E_near": (a2 + 2 * a_eps - 3 * a1, Fraction(263, 250)),
      "E_sw": (2 * aw + 2 * a_eps - 2 * a2 - 2 * a1, Fraction(136, 125)),
      "P1_disjoint": (4 * a_eps - 4 * a1, Fraction(242, 125)),
      "P1_nested": (4 * a_eps - 2 * a1 - 2 * a2, Fraction(221, 125)),
      "P2_14": (3 * a_eps - 2 * a1 - a2, Fraction(171, 125)),
      "P2_24": (3 * a_eps - 2 * a1 - a2, Fraction(171, 125)),
      "P2_34": (3 * a_eps - 2 * a1 - a2, Fraction(171, 125)),
      "P2_23": (3 * a_eps - 2 * a1 - a2, Fraction(171, 125)),
      "P2_22_big": (3 * a_eps - 2 * a1 - a2 - ath, Fraction(609, 500)),
      "P2_22_small": (2 * a_eps + 2 * ath - 4 * a1, Fraction(309, 250)),
      "P2_33_big": (3 * a_eps - 2 * a1 - a2 - aw - ath, Fraction(529, 500)),
      "P2_33_small": (2 * a_eps + 2 * ath - 4 * a1, Fraction(309, 250)),
      "P2_44_big": (3 * a_eps - 2 * a1 - a2 - ath, Fraction(609, 500)),
      "P2_44_small_1": (2 * a_eps + 2 * ath - 2 * a2 - 2 * a1, Fraction(267, 250)),
      "P2_44_small_2": (2 * a_eps + 3 * a12 - 5 * a1, Fraction(107, 100)),
      "P2_44_small_3": (2 * a_eps + ath - a12 - 3 * a1, Fraction(263, 250)),
      "P3a_short": (2 * a_eps - 2 * a1 + am, Fraction(267, 250)),
      "P3a_long": (4 * a_eps - 2 * a1 - 2 * am, Fraction(221, 125)),
      "P3b_C3_B": (3 * a_eps - 2 * a1 - a2, Fraction(171, 125)),
      "P3b_C3_A_near": (2 * a3 + 2 * a_eps - 2 * a2 - 2 * a1, Fraction(146, 125)),
      "P3b_C3_A_far": (3 * a_eps - 2 * a1 - a3 - aw, Fraction(277, 250)),
      "P3b_C124_far": (3 * a_eps - 2 * a1 - a3, Fraction(317, 250)),
      "P3b_C124_near_i": (2 * a3 + 2 * a_eps - 2 * a2 - 2 * a1, Fraction(146, 125)),
      "P3b_C124_near_ii": (2 * a_eps - 2 * a1 + a3 - a2, Fraction(267, 250)),
  }
  for name, (got, expected) in r2_cases.items():
    check_eq(got, expected, f"R2 exponent {name}")
    check(got >= Fraction(263, 250), f"R2 exponent {name} >= 263/250")

  listed_set = {
      Fraction(263, 250), Fraction(136, 125), Fraction(242, 125),
      Fraction(221, 125), Fraction(171, 125), Fraction(609, 500),
      Fraction(309, 250), Fraction(529, 500), Fraction(267, 250),
      Fraction(107, 100), Fraction(146, 125), Fraction(277, 250),
      Fraction(317, 250),
  }
  check_eq({v[0] for v in r2_cases.values()}, listed_set, "Prop 6.2 distinct exponent set")
  r2_min = min(listed_set)
  check_eq(r2_min, Fraction(263, 250), "min R2 exponent")

  # Section 7: Condition 1 total decay exponents (probability <= C L^p N^{-exp}).
  cond1_cases = {
      "Type0_k1": (Fraction(100, 4) - 1, Fraction(24, 1)),
      "Type0_kge2": (Fraction(100, 8) - 1, Fraction(23, 2)),
      "Type1": ((q0 + 1) * a0 - 1, Fraction(1, 100)),
      "Type3": (r2_min - 1, Fraction(13, 250)),
      "Way2ab": (2 * a_eps - 3 * a0 + a1 - 1, Fraction(1, 100)),
      "W1": (2 * a_eps - 3 * a0 + ad - 1, Fraction(3, 125)),
      "W2": (2 * a_eps - 3 * a0 + a1 - 1, Fraction(1, 100)),
      "W3": (2 * a_eps + 3 * ad - 3 * a0 - 3 * a1 - 1, Fraction(9, 250)),
      "W4": (r2_min - 1 - ad, Fraction(11, 500)),
  }
  for name, (got, expected) in cond1_cases.items():
    check_eq(got, expected, f"Condition 1 exponent {name}")
    check(got >= Fraction(1, 100), f"Condition 1 exponent {name} >= 1/100")

  # Exact L-power audit (V_* = 2*sqrt(L) contributes 1/2).
  h = Fraction(1, 2)
  l_bounds = [
      ("Lem5.3(1) kappa", Fraction(3, 2) + 4 + 1 * h, Fraction(6)),
      ("Lem5.3(1)(i)", 6 + 3 * h, Fraction(15, 2)),
      ("Lem5.3(1)(iii)", 6 + 4 * h, Fraction(8)),
      ("Lem5.3(2)", 6 + 4 * h, Fraction(8)),
      ("Lem5.3(3) b1", Fraction(3, 2) + 5 + (6 + 6 + 1) * h, Fraction(13)),
      ("Lem5.3(3) b3_small_kappa", Fraction(3, 2) + 5 + (4 + 1) * h, Fraction(9)),
      ("Lem5.3(3) b3_small_total", 9 + Fraction(15, 2), Fraction(17)),
      ("Lem5.3(3) b3_big", Fraction(3, 2) + 5 + (6 + 2 + 1) * h, Fraction(11)),
      ("Lem5.3(4) kappa0", 4 + 5 * h, Fraction(7)),
      ("Lem5.3(4) kappa", Fraction(3, 2) + 7, Fraction(9)),
      ("Eq(35) Case1", 7 * h, Fraction(4)),
      ("Eq(35) Cases234", 7 * h + 1, Fraction(5)),
      ("Prop6.1(1)", Fraction(3, 2) + 2 + 5 + 6 + 3 * h, Fraction(16)),
      ("Prop6.1(2)", Fraction(3, 2) + 3 + 5 + 8, Fraction(18)),
      ("Prop6.1(3) Case1", Fraction(3, 2) + 2 + 4, Fraction(8)),
      ("Prop6.1(3) Cases234", Fraction(3, 2) + 2 + 5 + 8, Fraction(17)),
      ("P1_disjoint", Fraction(17 + 17), Fraction(34)),
      ("P1_nested_kappa", Fraction(3, 2) + 4 + 5, Fraction(11)),
      ("P1_nested", Fraction(11 + 17), Fraction(28)),
      ("P2_123_4", Fraction(3, 2) + 3 + (3 + 1 + 6) * h + 8, Fraction(18)),
      ("P2_23", Fraction(3, 2) + 2 + (2 + 2 + 6) * h + 1 + 8, Fraction(18)),
      ("P2_22_big", Fraction(3, 2) + 2 + (4 + 6) * h + 8, Fraction(17)),
      ("P2_22_small", Fraction(3, 2) + (4 + 3 + 3) * h + (6 + 6 * h) + 8, Fraction(24)),
      ("P2_33_big", Fraction(3, 2) + 2 + (5 + 6) * h + 8, Fraction(18)),
      ("P2_33_small", Fraction(3, 2) + (4 + 3 + 3) * h + 1 + (6 + 6 * h) + 8, Fraction(25)),
      ("P2_44_big", Fraction(3, 2) + 4 + (4 + 6) * h + 8, Fraction(19)),
      ("P2_44_small", Fraction(3, 2) + 3 + 4 * h + 17, Fraction(24)),
      ("P3a_short", 1 + 2 + 17, Fraction(20)),
      ("P3a_long_kappa", Fraction(3, 2) + 5 + (4 + 3) * h + 1, Fraction(11)),
      ("P3a_long", Fraction(11 + 17), Fraction(28)),
      ("P3b_C3_B", Fraction(3, 2) + 2 + (2 + 2 + 6) * h + 1 + 8, Fraction(18)),
      ("P3b_C3_A_near", Fraction(3, 2) + 3 + 5 + 8, Fraction(18)),
      ("P3b_C3_A_far", Fraction(3, 2) + 2 + (2 + 1 + 2 + 6) * h + 8, Fraction(18)),
      ("P3b_C124_far", Fraction(3, 2) + 3 + (1 + 1 + 2 + 6) * h + 8, Fraction(19)),
      ("P3b_C124_near_i", Fraction(3, 2) + 4 + 5 + 8, Fraction(19)),
      ("P3b_C124_near_ii", Fraction(3, 2) + 2 + (1 + 1 + 2 + 6) * h + 8, Fraction(19)),
      ("Sec7 Way2ab", Fraction(9 + 2), Fraction(11)),
      ("Sec7 W1", Fraction(9), Fraction(9)),
      ("Sec7 W2", Fraction(9 + 2), Fraction(11)),
      ("Sec7 W3 kappa_rel", 6 + (3 + 3) * h, Fraction(9)),
      ("Sec7 W3 total", Fraction(9 + 2 + 9), Fraction(20)),
      ("Sec7 Type3_W4", Fraction(34), Fraction(c_star)),
  ]
  for name, actual, claimed in l_bounds:
    check(actual <= claimed, f"L-power {name}: {actual} <= {claimed}")

  print(f"[OK] Exponents and L-powers: {len(r2_cases)} R2 cases (min {r2_min}), "
        f"{len(cond1_cases)} Condition 1 terms (min 1/100), {len(l_bounds)} L-bounds, "
        f"K={k_max}, C_*={c_star}")


def verify_constants_and_section2_formulas() -> None:
  # Exact proof that pi < 22/7 via Dalzell's integral (strictly positive integrand on (0, 1)).
  x = sp.Symbol("x", real=True)
  dalzell = sp.integrate(x**4 * (1 - x)**4 / (1 + x**2), (x, 0, 1))
  check_sym_zero(dalzell - (sp.Rational(22, 7) - sp.pi), "Dalzell integral for pi < 22/7")
  pi_hi = Fraction(22, 7)

  # Exact proof that e < 11/4 via Taylor series with geometric tail bound.
  e_hi = (
      sum(Fraction(1, math.factorial(n)) for n in range(4))
      + Fraction(1, math.factorial(4)) * Fraction(5, 4)
  )
  check_eq(e_hi, Fraction(87, 32), "Taylor upper bound on e")
  check(e_hi < Fraction(11, 4), "e < 11/4")
  e_bound = Fraction(11, 4)

  # Section 1 constants.
  check(e_bound**4 < 100, "e^4 < 100 => log(100) > 4 => V_* > 40")
  check(2 * 10 * 2 == 40, "2*sqrt(100*4) = 40")
  # For N = 18: (N-1)*(4*pi/3)*N^{-3/2} < 1 and eps < 1/4.
  check(18 > 16, "N >= 18 => eps < 1/4")
  check((17 * Fraction(4, 3) * pi_hi)**2 < 18**3, "(17*4*pi/3)^2 < 18^3")

  # Section 2 constants (symbolic in k).
  k = sp.Symbol("k", integer=True, positive=True)
  c_k = k**sp.Rational(3, 2)
  r_k_rad = 2 * c_k
  alpha_k = 1 / (2 * r_k_rad)
  delta_k = alpha_k**3 / 64
  q0_k = 32 / alpha_k**2
  check_sym_zero(alpha_k - 1 / (4 * k**sp.Rational(3, 2)), "alpha_k formula")
  check_sym_zero(delta_k - 1 / (4096 * k**sp.Rational(9, 2)), "delta_k formula")
  check_sym_zero(q0_k - 512 * k**3, "Q_0(k) formula")
  check_sym_zero(alpha_k**2 / 4 - 1 / (64 * k**3), "alpha_k^2/4 = 1/(64 k^3)")
  check_sym_zero(1 / (16 * r_k_rad**2) - 1 / (64 * k**3), "1/(16 R_k^2) = 1/(64 k^3)")
  check_sym_zero(4 * r_k_rad / delta_k - 32768 * k**6, "4 R_k / delta_k = 32768 k^6")
  check_sym_zero(
      4 * sp.sqrt(2) * delta_k * (2 / alpha_k) - sp.sqrt(2) * alpha_k**2 / 8,
      "Lemma 2.1 drift coefficient",
  )
  check(Fraction(7, 10)**2 < Fraction(1, 2), "1/sqrt(2) > 7/10")
  check(Fraction(7, 10) - Fraction(1, 5) == Fraction(1, 2), "7/10 - 1/5 = 1/2")
  check(Fraction(1, 4096 * 16) < Fraction(1, 5), "delta_k < 1/5 for k >= 2")
  check(2 < 4, "sqrt(2)/8 < 1/4")
  check(Fraction(3, 32) >= Fraction(1, 16), "3/32 >= 1/16")
  check(1 - Fraction(1, 10**4) > Fraction(99, 100)**2, "1 - 10^{-4} > (99/100)^2")
  check(Fraction(99, 100)**2 >= Fraction(1, 2), "(99/100)^2 >= 1/2")
  check(200**2 > 2 * 100**2, "200/sqrt(2) > 100")
  check_eq(Fraction(1, 100) + Fraction(1, 25), Fraction(1, 20), "1/100 + 1/25 = 1/20")
  check(Fraction(1, 10) < Fraction(99, 100), "1/10 < 99/100")

  # L_m(k) recurrence.
  for kv in (2, 3, 4, 2018):
    q0v = 512 * kv**3
    prev = 1
    check_eq(2 * (q0v + 1)**0 - 1, prev, f"L_1({kv})")
    for mv in range(2, 7):
      cur = 2 * (q0v + 1)**(mv - 1) - 1
      check_eq(cur + 1, (q0v + 1) * (prev + 1), f"L_{mv}({kv}) recurrence")
      prev = cur

  # Theorem 2.2 recursion for k = 1..5 (exact integers for M_k and Q_far(k)).
  m_vals = {1: 0, 2: 1}
  q_far_vals = {}
  for kv in (3, 4, 5):
    pk = kv * m_vals[kv - 1] + 1
    ck_sym = sp.Integer(kv)**sp.Rational(3, 2)
    cap_ck = ck_sym * (1 + 4 * pk)
    ratio = sp.log(800 * ck_sym * cap_ck) / sp.log(1 + 1 / (4 * sp.sqrt(2) * ck_sym))
    qf = 2 + int(sp.ceiling(ratio))
    q_far_vals[kv] = qf
    # Verify exact gap 1 - r_k^2 lies strictly in (0, 3/4) so r_k in (1/2, 1).
    cap_ck_sq = (kv**3) * (1 + 4 * pk)**2
    gap = min(Fraction(1, 64 * kv**3), Fraction(1, 10**4 * qf * pk * cap_ck_sq))
    check(0 < gap < Fraction(3, 4), f"r_{kv} in (1/2, 1)")
    q0v = 512 * kv**3
    l_full = 2 * (q0v + 1)**(math.comb(kv, 2) - 1) - 1
    mk = 2 * (qf * pk - 1) + 32768 * (kv**6) * l_full + 2
    check(mk > pk > m_vals[kv - 1], f"M_{kv} > P_{kv} > M_{kv - 1}")
    m_vals[kv] = mk
  # For all k in [3, 2018], 1/(64 k^3) <= 1/1728 < 3/4, so r_k > sqrt(1727/1728) > 1/2.
  check(Fraction(1, 64 * 3**3) == Fraction(1, 1728) < Fraction(3, 4), "r_k > 1/2 for all k >= 3")

  # Lemma 2.3 Psi jump inequality: max(0, a + b + 2 - 2) <= max(0, a-2) + max(0, b-2) + 4.
  for a in range(21):
    for b in range(21):
      check(
          max(0, a + b) <= max(0, a - 2) + max(0, b - 2) + 4,
          f"Psi jump ({a}, {b})",
      )

  # Sections 3, 4, 8 constants.
  check(Fraction(4, 30) * pi_hi < Fraction(1, 2), "4*pi/30 < 1/2")
  check(pi_hi < Fraction(15, 4), "pi < 15/4")
  check(e_bound < Fraction(13, 10)**4, "e^{1/4} < 13/10")
  check(14**2 * 2 < 20**2, "14*sqrt(2) < 20")
  check(20 * Fraction(13, 10) == 26, "c_M < 26")
  check(8 < 9, "2^{3/2} < 3 = A_0")
  check(e_bound < 4, "e^{1/2} < 2")

  a0_c = 3
  b0_c = 3200
  t0 = Fraction(1, 10**9)
  t1 = 2 * t0
  c_m_hi = 26
  check(pi_hi**3 < 32, "pi^3 < 32")
  check_eq(Fraction(64 * 32, 3 * b0_c), Fraction(16, 75), "64*32/(3*B_0) = 16/75")
  check(Fraction(64, 3 * b0_c) * pi_hi**3 < Fraction(1, 4), "64*pi^3/(3*B_0) < 1/4")
  check(Fraction(16, 3 * b0_c) * pi_hi**3 < 1, "16*pi^3/(3*B_0) < 1")
  check(Fraction(48, b0_c) * pi_hi < 1, "48*pi/B_0 < 1")
  check(pi_hi**2 / 6 < 2, "pi^2/6 < 2")
  check_eq(4 * 2 * 16 * a0_c, 384, "gamma < 384")
  check_eq(16 * b0_c * 384 * 2, 39321600, "16*B_0*384*2")
  check(16 * b0_c * 384 * t1 < Fraction(1, 2), "16*B_0*384*T_1 < 1/2")
  check(16 * pi_hi * c_m_hi * t0 < Fraction(1, 2), "16*pi*c_M*T_0 < 1/2")
  check(32 * pi_hi * c_m_hi * t0 < Fraction(1, 2), "32*pi*c_M*T_0 < 1/2")
  check(2 * a0_c * 16 * 4 * b0_c * t0 < Fraction(1, 2), "e^{1/2}*A_0*Lambda_{1/2}*T_0 < 1/2")

  # Subcase 3b constants.
  check(1 - Fraction(6, 100) >= Fraction(1, 2), "R_3 - 6 c_rho^{-1} eps >= R_3/2")
  check(Fraction(14, 100) <= Fraction(1, 2), "14 c_rho^{-1} eps <= R_3/2")
  check(Fraction(7, 100) * Fraction(1, 2) <= 1, "7 c_rho^{-1} eps <= 1")

  print(f"[OK] Constants & Sec 2: Q_far(3..5)={[q_far_vals[i] for i in (3, 4, 5)]}, "
        f"digits(M_3..M_5)={[len(str(m_vals[i])) for i in (3, 4, 5)]}")


def verify_symbolic_identities() -> None:
  rho = sp.Symbol("rho", positive=True)
  r = sp.Symbol("r", positive=True)
  eps = sp.Symbol("eps", positive=True)
  vi = sp.Matrix(sp.symbols("vi1 vi2 vi3", real=True))
  vj = sp.Matrix(sp.symbols("vj1 vj2 vj3", real=True))
  # Arbitrary unit vector reduced modulo o1^2 + o2^2 + o3^2 - 1.
  om = sp.Matrix(sp.symbols("o1 o2 o3", real=True))
  unit_poly = om[0]**2 + om[1]**2 + om[2]**2 - 1

  def mod_unit(expr):
    num, _ = sp.fraction(sp.together(expr))
    return sp.rem(sp.expand(num), unit_poly, om[2])

  def collide(a, b, w, coeff):
    dot = (a - b).dot(w)
    return a - (1 + coeff) / 2 * dot * w, b + (1 + coeff) / 2 * dot * w

  # (3), (4), momentum, normal flip, time reversal, pre-collisional inverse.
  vip, vjp = collide(vi, vj, om, rho)
  for c in range(3):
    check_sym_zero((vip + vjp - vi - vj)[c], f"momentum[{c}]")
  check_sym_zero(mod_unit((vip - vjp).dot(om) + rho * (vi - vj).dot(om)), "normal velocity flip")
  check_sym_zero(
      mod_unit(
          vip.dot(vip) + vjp.dot(vjp) - vi.dot(vi) - vj.dot(vj)
          + (1 - rho**2) / 2 * ((vi - vj).dot(om))**2
      ),
      "energy identity (4)",
  )

  # Time reversal with 1/rho.
  wap, wbp = collide(-vip, -vjp, om, 1 / rho)
  for c in range(3):
    check_sym_zero(mod_unit(wap[c] + vi[c]), f"time reversal a[{c}]")
    check_sym_zero(mod_unit(wbp[c] + vj[c]), f"time reversal b[{c}]")

  # Pre-collisional map ('v, 'v_*) is inverse of (3) with rho = r.
  vp_r, vsp_r = collide(vi, vj, om, r)
  pre_v = vp_r - (1 + r) / (2 * r) * (vp_r - vsp_r).dot(om) * om
  pre_vs = vsp_r + (1 + r) / (2 * r) * (vp_r - vsp_r).dot(om) * om
  for c in range(3):
    check_sym_zero(mod_unit(pre_v[c] - vi[c]), f"pre-collisional v[{c}]")
    check_sym_zero(mod_unit(pre_vs[c] - vj[c]), f"pre-collisional v_*[{c}]")

  # 6x6 velocity-map Jacobian on a general unit vector (2/7, 3/7, 6/7) and (0, 0, 1).
  for w_vec in (
      sp.Matrix([0, 0, 1]),
      sp.Matrix([sp.Rational(2, 7), sp.Rational(3, 7), sp.Rational(6, 7)]),
  ):
    check_sym_zero(w_vec.dot(w_vec) - 1, "unit vector norm")
    a_p, b_p = collide(vi, vj, w_vec, rho)
    jac6 = sp.Matrix.vstack(a_p, b_p).jacobian(list(vi) + list(vj))
    check_sym_zero(jac6.det() + rho, "6x6 velocity Jacobian det = -rho")

  # 6x6 single-collision phase-space Jacobian det D(Theta) = rho^2 in 3D,
  # computed directly from the exact quadratic root dtau of |D + dtau*u|^2 = eps^2.
  d_vec = sp.Matrix(sp.symbols("d1 d2 d3", real=True))
  u_vec = sp.Matrix(sp.symbols("u1 u2 u3", real=True))
  eta = sp.Symbol("eta", positive=True)
  ux, uy = sp.symbols("ux uy", real=True)
  # Root with (D + dtau*u).u < 0 (incoming contact): dtau = (-D.u - sqrt((D.u)^2 - |u|^2(|D|^2 - eps^2))) / |u|^2.
  du = d_vec.dot(u_vec)
  uu = u_vec.dot(u_vec)
  dd = d_vec.dot(d_vec)
  dtau = (-du - sp.sqrt(du**2 - uu * (dd - eps**2))) / uu
  w_hit = (d_vec + dtau * u_vec) / eps
  u_plus = u_vec - (1 + rho) * u_vec.dot(w_hit) * w_hit
  d_plus = d_vec + dtau * (u_vec - u_plus)
  jac_theta = sp.Matrix.vstack(d_plus, u_plus).jacobian(list(d_vec) + list(u_vec))
  # Evaluate at D = eps * e3, u = (ux, uy, -eta).
  sub_e3 = {d_vec[0]: 0, d_vec[1]: 0, d_vec[2]: eps, u_vec[0]: ux, u_vec[1]: uy, u_vec[2]: -eta}
  jac_e3 = sp.simplify(jac_theta.subs(sub_e3))
  check_sym_zero(jac_e3.det() - rho**2, "det D(Theta) = rho^2 at omega = e3")
  # Also evaluate at non-axis-aligned omega = (2/7, 3/7, 6/7) with u = (1, 2, -3) (u.w = -10/7 < 0).
  w_gen = sp.Matrix([sp.Rational(2, 7), sp.Rational(3, 7), sp.Rational(6, 7)])
  sub_gen = {
      d_vec[0]: eps * w_gen[0], d_vec[1]: eps * w_gen[1], d_vec[2]: eps * w_gen[2],
      u_vec[0]: 1, u_vec[1]: 2, u_vec[2]: -3,
  }
  jac_gen = sp.simplify(jac_theta.subs(sub_gen))
  check_sym_zero(jac_gen.det() - rho**2, "det D(Theta) = rho^2 at omega = (2/7,3/7,6/7)")

  # Center-of-mass velocity Jacobian k^3 for k = 1..6.
  for kv in range(1, 7):
    vbar = sp.Matrix(sp.symbols("vb1 vb2 vb3", real=True))
    tildes = [sp.Matrix(sp.symbols(f"t{j}_1 t{j}_2 t{j}_3", real=True)) for j in range(2, kv + 1)]
    v1 = vbar - sum(tildes, sp.zeros(3, 1))
    vs = [v1] + [vbar + tv for tv in tildes]
    vars_list = list(vbar) + [c for tv in tildes for c in tv]
    jac_cm = sp.Matrix.vstack(*vs).jacobian(vars_list)
    check_eq(jac_cm.det(), kv**3, f"COM Jacobian k={kv}")

  # Identity (5) for internal energy splitting.
  na, nb = sp.symbols("na nb", positive=True)
  va_bar = sp.Matrix(sp.symbols("vab1 vab2 vab3", real=True))
  vb_bar = sp.Matrix(sp.symbols("vbb1 vbb2 vbb3", real=True))
  vi_bar = (na * va_bar + nb * vb_bar) / (na + nb)
  check_sym_zero(
      na * va_bar.dot(va_bar) + nb * vb_bar.dot(vb_bar)
      - (na + nb) * vi_bar.dot(vi_bar)
      - na * nb / (na + nb) * (va_bar - vb_bar).dot(va_bar - vb_bar),
      "COM energy splitting (5)",
  )

  # Lemma 5.1(3) exact integrals and Gaussian moments c_M, c_M'.
  s, z, rad, rv = sp.symbols("s z rad rv", positive=True)
  check_sym_zero(sp.integrate(4 * sp.pi, (s, 0, rad)) - 4 * sp.pi * rad, "ball |x|^{-2}")
  cyl_int = sp.integrate(2 * sp.pi * s * sp.integrate(1 / (s**2 + z**2), (z, -sp.oo, sp.oo)), (s, 0, eta))
  check_sym_zero(cyl_int - 2 * sp.pi**2 * eta, "cylinder |x|^{-2}")
  log_int = 4 * sp.pi * sp.integrate(s * (1 + sp.log(rv / s)), (s, 0, eta))
  check_sym_zero(
      log_int - 4 * sp.pi * eta**2 * (sp.Rational(3, 4) + sp.Rational(1, 2) * sp.log(rv / eta)),
      "Lemma 5.1(3) log integral",
  )
  c_m_exact = sp.integrate(
      4 * sp.pi * s**2 * (1 + s**2) * sp.exp((1 + s**2) / 4)
      * (2 * sp.pi)**sp.Rational(-3, 2) * sp.exp(-s**2 / 2),
      (s, 0, sp.oo),
  )
  check_sym_zero(c_m_exact - 14 * sp.sqrt(2) * sp.exp(sp.Rational(1, 4)), "c_M exact")
  c_mp_exact = sp.integrate(
      4 * sp.pi * s**2 * (1 + s**2) * sp.exp(3 * (1 + s**2) / 8)
      * (2 * sp.pi)**sp.Rational(-3, 2) * sp.exp(-s**2 / 2),
      (s, 0, sp.oo),
  )
  check_sym_zero(c_mp_exact - 104 * sp.exp(sp.Rational(3, 8)), "c_M' exact")

  # Lemma 5.2 matrices X^{(1)}, X^{(2)}, X^{(4)} and Cases 1-4 + Prop 6.2 identities.
  p_om = w_gen * w_gen.T
  m1 = sp.eye(3) - (1 + rho) * p_om
  m2 = sp.eye(3) - (1 + rho) / 2 * p_om
  m4 = sp.eye(3)
  check_sym_zero(m1.det() - (-rho), "det X^{(1)}")
  check_sym_zero(m2.det() - (1 - rho) / 2, "det X^{(2)}")
  check_sym_zero(m4.det() - 1, "det X^{(4)}")
  check(sp.simplify(m1 * (sp.eye(3) + (1 + rho) / rho * (-p_om)) - sp.eye(3)) == sp.zeros(3, 3), "inv X^{(1)}")
  check(sp.simplify(m2 * (sp.eye(3) + (1 + rho) / (1 - rho) * p_om) - sp.eye(3)) == sp.zeros(3, 3), "inv X^{(2)}")

  va = sp.Matrix(sp.symbols("va1 va2 va3", real=True))
  vp = sp.Matrix(sp.symbols("vp1 vp2 vp3", real=True))
  vqa = sp.Matrix(sp.symbols("vqa1 vqa2 vqa3", real=True))
  tvc = sp.Matrix(sp.symbols("tvc1 tvc2 tvc3", real=True))
  tvq = sp.Matrix(sp.symbols("tvq1 tvq2 tvq3", real=True))
  vbar_b = sp.Matrix(sp.symbols("vbb_1 vbb_2 vbb_3", real=True))
  vc = tvc + vbar_b
  vqb = tvq + vbar_b
  um = va - vc
  x1 = m1 * um
  x2 = m2 * um
  x3 = -(1 + rho) / 2 * um.dot(w_gen) * w_gen
  x4 = um
  vap, vcp = collide(va, vc, w_gen, rho)
  check(sp.simplify((vap - vcp) - x1) == sp.zeros(3, 1), "Case 1")
  check(sp.simplify((vap - vqb) - (tvc - tvq + x2)) == sp.zeros(3, 1), "Case 2a")
  check(sp.simplify((vcp - vqa) - (va - vqa - x2)) == sp.zeros(3, 1), "Case 2b")
  check(sp.simplify((vap - vqa) - (va - vqa + x3)) == sp.zeros(3, 1), "Case 3a")
  check(sp.simplify((vcp - vqb) - (tvc - tvq - x3)) == sp.zeros(3, 1), "Case 3b")
  check(sp.simplify((vp - vqb) - (vp - va + tvc - tvq + x4)) == sp.zeros(3, 1), "Case 4")
  check(sp.simplify((vqb - vp) - (tvq - tvc + va - vp - x4)) == sp.zeros(3, 1), "Subcase 3a Case 4")

  # Type (2, 3) identity in terms of u_perp and w = X^{(3)}.
  s_p = -um.dot(w_gen)
  u_perp = um + s_p * w_gen
  check(
      sp.simplify((vcp - vqa) - (va - vqa - u_perp + (1 - rho) / (1 + rho) * x3)) == sp.zeros(3, 1),
      "Type (2, 3) identity",
  )

  # Subcase 3b(ii) all 4 identities.
  check_sym_zero(um.dot(w_gen) + x1.dot(w_gen) / rho, "3b(ii) C1 dot")
  check(sp.simplify((vap - vqa) - (va - vqa + (1 + rho) / (2 * rho) * x1.dot(w_gen) * w_gen)) == sp.zeros(3, 1), "3b(ii) C1")
  check_sym_zero(um.dot(w_gen) - 2 / (1 - rho) * x2.dot(w_gen), "3b(ii) C2 dot")
  check(sp.simplify((vap - vqa) - (va - vqa - (1 + rho) / (1 - rho) * x2.dot(w_gen) * w_gen)) == sp.zeros(3, 1), "3b(ii) C2a")
  check(sp.simplify((vcp - vqb) - (tvc - tvq + (1 + rho) / (1 - rho) * x2.dot(w_gen) * w_gen)) == sp.zeros(3, 1), "3b(ii) C2b")
  check(sp.simplify((vap - vp) - (va - vp - (1 + rho) / 2 * um.dot(w_gen) * w_gen)) == sp.zeros(3, 1), "3b(ii) C4")

  # Subcase 3b Jacobian of Xi(sigma_1, omega_1) in spherical coordinates.
  h_t, th, ph = sp.symbols("h_t th ph", positive=True)
  dl = sp.Matrix(sp.symbols("dl1 dl2 dl3", real=True))
  w_sph = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
  xi_map = (dl + eps * w_sph) / h_t
  jac_xi = xi_map.jacobian([h_t, th, ph]).det()
  check_sym_zero(
      sp.trigsimp(jac_xi + eps**2 * xi_map.dot(w_sph) * sp.sin(th) / h_t**3),
      "Xi Jacobian (37)",
  )

  # sigma-representation and MMR (1.12) formula.
  u_rel = vi - vj
  u_norm = sp.sqrt(u_rel.dot(u_rel))
  u_hat = u_rel / u_norm
  sigma = u_hat - 2 * u_hat.dot(w_gen) * w_gen
  z_vec = (1 - r) / 2 * u_hat + (1 + r) / 2 * sigma
  vp_sig = (vi + vj) / 2 + u_norm / 2 * z_vec
  vp_112 = vi - (1 + r) / 4 * (u_rel - u_norm * sigma)
  vp_ref, _ = collide(vi, vj, w_gen, r)
  check(sp.simplify(vp_sig - vp_ref) == sp.zeros(3, 1), "sigma-representation v^+")
  check(sp.simplify(vp_112 - vp_ref) == sp.zeros(3, 1), "MMR (1.12) v^+")
  check_sym_zero(sp.trigsimp(2 * sp.sin(sp.pi - 2 * th) - 4 * sp.cos(th) * sp.sin(th)), "sigma Jacobian")
  check_sym_zero(sp.integrate(2 * sp.pi * sp.cos(th) * sp.sin(th), (th, 0, sp.pi / 2)) - sp.pi, "collision rate pi|w|")

  # Polynomial inequalities: (47) and DiBlasio (via squared differences with nonnegative coefficients).
  a, b = sp.symbols("a b", nonnegative=True)
  diff_47 = sp.expand(36 * (1 + a**2)**3 * (1 + b**2)**3 - ((2 + 2 * a**2 + b**2) * (a + b))**2)
  # Even simpler: 3*(1+a^2)*(1+b^2) - (2+2*a^2+b^2) and 4*(1+a^2)*(1+b^2) - (a+b)^2.
  p1 = sp.Poly(sp.expand(3 * (1 + a**2) * (1 + b**2) - (2 + 2 * a**2 + b**2)), a, b)
  check(all(c > 0 for c in p1.coeffs()), "(47) factor 1")
  p2 = sp.expand(4 * (1 + a**2) * (1 + b**2) - (a + b)**2 - (a - b)**2)
  check(all(c > 0 for c in sp.Poly(p2, a, b).coeffs()), "(47) factor 2")
  check(diff_47.subs({a: 1, b: 1}) > 0, "(47) sample")
  p_db = sp.expand(4 * (1 + a**2)**2 * (1 + b**2) - (a + b)**2 - (a - b)**2)
  check(all(c > 0 for c in sp.Poly(p_db, a, b).coeffs()), "DiBlasio factor")

  print("[OK] Symbolic identities: collision map, det D(Theta)=rho^2, COM, Lem 5.1-5.2, "
        "Prop 6.2, Xi, sigma-rep, Q_r/DiBlasio")


def prufer_trees(k: int):
  if k == 1:
    return [[]]
  if k == 2:
    return [[(0, 1)]]
  trees = []
  for seq in itertools.product(range(k), repeat=k - 2):
    deg = [1] * k
    for v in seq:
      deg[v] += 1
    edges = []
    for v in seq:
      for u in range(k):
        if deg[u] == 1:
          edges.append((min(u, v), max(u, v)))
          deg[u] -= 1
          deg[v] -= 1
          break
    rem = [u for u in range(k) if deg[u] == 1]
    edges.append((rem[0], rem[1]))
    trees.append(edges)
  return trees


def verify_cayley_and_envelopes() -> None:
  weights = [Fraction(3, 2), Fraction(5, 3), Fraction(7, 4), Fraction(11, 5), Fraction(13, 6)]

  def cal_c(subset):
    if len(subset) == 1:
      return Fraction(1)
    prod = Fraction(1)
    tot = Fraction(0)
    for i in subset:
      prod *= weights[i]
      tot += weights[i]
    return prod * (tot ** (len(subset) - 2))

  # Verify weighted Cayley formula and (17) for k = 2..5 (with pi*eps^2 = 1).
  for k in range(2, 6):
    full = list(range(k))
    tree_sum = Fraction(0)
    for edges in prufer_trees(k):
      term = Fraction(1)
      for u, v in edges:
        term *= weights[u] * weights[v]
      tree_sum += term
    check_eq(tree_sum, cal_c(full), f"Prufer weighted Cayley k={k}")

    lhs = Fraction(0)
    for mask in range(1, (1 << k) - 1):
      a_set = [i for i in full if (mask >> i) & 1]
      b_set = [i for i in full if not ((mask >> i) & 1)]
      wa = sum(weights[i] for i in a_set)
      wb = sum(weights[i] for i in b_set)
      lhs += cal_c(a_set) * cal_c(b_set) * wa * wb
    check_eq(lhs * Fraction(1, 2), (k - 1) * cal_c(full), f"Cayley identity (17) k={k}")

  # Verify alpha_{k, q} inequality and Pascal step for k = 2..10.
  def alpha(kv, qv):
    return math.comb(kv - 1, qv) * math.factorial(kv - 1) // math.factorial(kv - 1 - qv)

  for k in range(2, 11):
    for q in range(k):
      check(alpha(k, q) <= k ** (2 * q), f"alpha_{{{k},{q}}} <= k^{{2q}}")
      c1 = math.comb(k - 2, q) if 0 <= q <= k - 2 else 0
      c2 = math.comb(k - 2, q - 1) if 0 <= q - 1 <= k - 2 else 0
      rhs = (c1 + c2) * math.factorial(k - 1) // math.factorial(k - 1 - q)
      check_eq(rhs, alpha(k, q), f"alpha Pascal k={k}, q={q}")
    for k1 in range(1, k):
      k2 = k - k1
      for m0 in range(k - 1):
        s_val = sum(
            alpha(k1, q1) * alpha(k2, m0 - q1)
            for q1 in range(m0 + 1)
            if q1 <= k1 - 1 and m0 - q1 <= k2 - 1
        )
        bound = math.comb(k - 2, m0) * math.factorial(k - 2) // math.factorial(k - 2 - m0)
        check(s_val <= bound, f"alpha conv k1={k1}, k2={k2}, m0={m0}")

  # Verify envelope convolution sums (20)-(22) and (48) for k = 2..30.
  pi_hi = Fraction(22, 7)
  b0 = 3200
  e_lo = sum(Fraction(1, math.factorial(n)) for n in range(10))  # strictly < e
  for k in range(1, 31):
    # (1 + 1/(2k-1))^{2(k-1)} < e_lo < e (and in general (2k-2)/(2k-1) < 1).
    wl = Fraction(2 * k, 2 * k - 1) ** (2 * (k - 1))
    check(wl < e_lo, f"weight-loss factor k={k} < e")
  for k in range(2, 31):
    s_env = sum(Fraction(1, j**2 * (k - j)**2) for j in range(1, k))
    check(s_env <= Fraction(4, 3 * k**2) * pi_hi**2, f"env sum k={k}")
    for q in (0, 1, 2):
      if k >= q + 2:
        check(Fraction(4, b0) * pi_hi * Fraction(k**3, k - 1 - q) * s_env < Fraction(1, 4), f"(20) k={k}, q={q}")
    check(Fraction(4, b0) * pi_hi * k**3 * s_env < k, f"(22) k={k}")
    s_48 = sum(Fraction(1, j * (k - j)**2) for j in range(1, k))
    check(s_48 < Fraction(6, k), f"(48) sum k={k}")
    check(Fraction(4, b0 * (k - 1)) * pi_hi * s_48 < Fraction(1, k**2), f"(48) ratio k={k}")

  print("[OK] Cayley & envelopes: Prufer k=2..5, alpha k=2..10, convolutions k=2..30")


def verify_lemma21_exact_and_collapse_control() -> None:
  # Exact 1D 3-ball simulation (embedded in R^3) in Fraction arithmetic.
  # Check Lemma 2.1's two telescoping identities (multiplied by 2 to avoid sqrt(2)).
  def sim_1d(x0, v0, r_val, max_steps):
    x = list(x0)
    v = list(v0)
    t = Fraction(0)
    events = []  # (t_j, pair (p, q), v_minus, v_plus, xi_sqrt2)
    for _ in range(max_steps):
      best_dt = None
      best_p = None
      for p in (0, 1):
        dv = v[p] - v[p + 1]
        if dv > 0:
          dt = (x[p + 1] - x[p] - 1) / dv
          if best_dt is None or dt < best_dt:
            best_dt = dt
            best_p = p
      if best_p is None:
        break
      check(best_dt > 0, "strictly positive dt in 1D sim")
      t += best_dt
      x = [x[i] + best_dt * v[i] for i in range(3)]
      p, q = best_p, best_p + 1
      # Delta_e = x_p - x_q = -1, so sqrt(2)*xi = -(v_p - v_q)*(-1) = v_p - v_q > 0.
      vm = list(v)
      s_xi = vm[p] - vm[q]
      vp = list(v)
      vp[p] = vm[p] - (1 + r_val) * s_xi / 2
      vp[q] = vm[q] + (1 + r_val) * s_xi / 2
      events.append((t, (p, q), vm, vp, s_xi))
      v = vp
    return events

  def check_telescoping(events, r_val):
    v_init = events[0][2]
    v_fin = events[-1][3]
    for idx in range(len(events)):
      v_star = events[idx][3]
      lhs1 = sum((v_init[i] - v_star[i])**2 for i in range(3))
      # xi_j^2 = s_xi^2 / 2, and xi_j * <V*, n_j> = (s_xi / 2) * (v*_q - v*_p).
      rhs1 = sum(
          (1 - r_val**2) * ev[4]**2 / 2
          + (1 + r_val) * ev[4] * (v_star[ev[1][1]] - v_star[ev[1][0]])
          for ev in events[:idx + 1]
      )
      check_eq(lhs1, rhs1, f"Lemma 2.1 id1 idx={idx}")

      v_prev = events[idx][2]
      lhs2 = sum((v_fin[i] - v_prev[i])**2 for i in range(3))
      rhs2 = sum(
          -(1 - r_val**2) * ev[4]**2 / 2
          - (1 + r_val) * ev[4] * (v_prev[ev[1][1]] - v_prev[ev[1][0]])
          for ev in events[idx:]
      )
      check_eq(lhs2, rhs2, f"Lemma 2.1 id2 idx={idx}")

  # Positive case: r = 9999/10000 satisfies 1 - r^2 <= 1/(64*3^3) = 1/1728.
  r_good = Fraction(9999, 10000)
  check(1 - r_good**2 <= Fraction(1, 64 * 27), "r_good satisfies Lemma 2.1 for k=3")
  ev_good = sim_1d(
      [Fraction(-101, 100), Fraction(0), Fraction(102, 100)],
      [Fraction(1, 2), Fraction(0), Fraction(-1, 2)],
      r_good,
      50,
  )
  check(len(ev_good) == 3, f"3-ball near-elastic count={len(ev_good)}")
  check_telescoping(ev_good, r_good)

  # Symbolic 3D completing-the-square identity in Lemma 2.1.
  vs = sp.Matrix(sp.symbols("vs1 vs2 vs3", real=True))
  we = sp.Matrix(sp.symbols("we1 we2 we3", real=True))
  check_sym_zero(
      -vs.dot(vs + we) - (-(vs + we / 2).dot(vs + we / 2) + we.dot(we) / 4),
      "Lemma 2.1 completing the square",
  )

  # Negative control: r = 1/20 < 7 - 4*sqrt(3) (since (7 - 1/20)^2 = 19321/400 > 48 = 19200/400).
  r_bad = Fraction(1, 20)
  check((7 - r_bad)**2 > 48, "1/20 < 7 - 4*sqrt(3)")
  check(1 - r_bad**2 > Fraction(1, 64 * 27), "r_bad violates Lemma 2.1 hypothesis")
  # Classic 3-ball 1D collapse: (0, 1) and (1, 2) alternate with shrinking gaps.
  ev_bad = sim_1d(
      [Fraction(-1) - Fraction(1, 1000), Fraction(0), Fraction(1) + Fraction(1, 100)],
      [Fraction(1), Fraction(0), Fraction(-1)],
      r_bad,
      24,
  )
  check_eq(len(ev_bad), 24, "3-ball 1D collapse reaches 24 collisions at r=1/20")
  check_telescoping(ev_bad[:6], r_bad)
  # Verify alternating pairs and strictly shrinking time steps after the first 2 collisions.
  for j in range(1, len(ev_bad)):
    check(ev_bad[j][1] != ev_bad[j - 1][1], f"alternating pair at {j}")
  dts = [ev_bad[j][0] - ev_bad[j - 1][0] for j in range(1, len(ev_bad))]
  check(dts[-1] < dts[0] * Fraction(1, 10**6), "collapse intervals shrink by > 10^6")

  print(f"[OK] Lemma 2.1 exact & control: r=9999/10000 gives {len(ev_good)} collisions; "
        f"r=1/20 gives >=24 alternating collisions (dt_23/dt_1 < 10^-6)")


def verify_cluster_ghost_expansion_exact() -> None:
  # Exact check of (41)/(43) against the nonlinear Boltzmann ODE df/dt = Q(f, f)
  # up to order t^3 on a 3-state discrete inelastic model with distinct symmetric
  # collision rates K[a][b] and symmetric deterministic collision rule (a, b) -> (a', b').
  states = (0, 1, 2)
  rate = (
      (Fraction(1), Fraction(3), Fraction(2)),
      (Fraction(3), Fraction(5), Fraction(7)),
      (Fraction(2), Fraction(7), Fraction(4)),
  )
  # Inelastic-like (non-bijective, energy-dissipating) symmetric post-collisional rule.
  rule = {
      (0, 0): (0, 0),
      (0, 1): (0, 0), (1, 0): (0, 0),
      (0, 2): (1, 0), (2, 0): (0, 1),
      (1, 1): (0, 0),
      (1, 2): (1, 1), (2, 1): (1, 1),
      (2, 2): (1, 1),
  }
  for a in states:
    for b in states:
      check_eq(rate[a][b], rate[b][a], f"rate sym ({a},{b})")
      check_eq(rule[(a, b)], (rule[(b, a)][1], rule[(b, a)][0]), f"rule sym ({a},{b})")

  f0 = (Fraction(1, 5), Fraction(3, 10), Fraction(1, 2))
  check_eq(sum(f0), Fraction(1), "f0 sums to 1")
  psi = (Fraction(2), Fraction(-3), Fraction(7))

  # Exact ODE Taylor coefficients f(t) = sum_{n>=0} f_n t^n / n!,
  # where Q(g, h)(x) = sum_{a,b} g[a] h[b] rate[a][b] (1_{rule(a,b)[0]==x} - 1_{a==x}).
  def q_bilin(g, h):
    out = [Fraction(0), Fraction(0), Fraction(0)]
    for a in states:
      for b in states:
        w = g[a] * h[b] * rate[a][b]
        out[rule[(a, b)][0]] += w
        out[a] -= w
    return tuple(out)

  f_deriv = [f0]
  for n in range(1, 4):
    acc = [Fraction(0), Fraction(0), Fraction(0)]
    for j in range(n):
      qj = q_bilin(f_deriv[j], f_deriv[n - 1 - j])
      cj = math.comb(n - 1, j)
      for x in states:
        acc[x] += cj * qj[x]
    f_deriv.append(tuple(acc))
  ode_coeff = [
      sum(psi[x] * f_deriv[n][x] for x in states) / math.factorial(n)
      for n in range(4)
  ]

  # Compute coefficient of t^{m-1} in I(k_tuple; psi, t) directly from (41).
  # Every linear ordering of the m-1 edges in Sigma_T(t) has simplex volume t^{m-1}/(m-1)!.
  def i_coeff(k_tuple):
    d = len(k_tuple) - 1
    m = sum(k_tuple)
    if m == 1:
      return sum(psi[x] * f0[x] for x in states)
    blocks = []
    cur = 0
    for ka in k_tuple:
      blocks.append(list(range(cur, cur + ka)))
      cur += ka
    u_prefix = []
    acc_u = []
    for bl in blocks:
      acc_u = acc_u + bl
      u_prefix.append(list(acc_u))
    block_trees = []
    for bl in blocks:
      block_trees.append([[(bl[u], bl[v]) for u, v in tr] for tr in prufer_trees(len(bl))])
    ghost_choices = [
        list(itertools.product(u_prefix[a - 1], blocks[a]))
        for a in range(1, d + 1)
    ]
    denom = math.factorial(k_tuple[0] - 1)
    for ka in k_tuple[1:]:
      denom *= math.factorial(ka)
    simplex_vol = Fraction(1, math.factorial(m - 1))

    total = Fraction(0)
    for tr_tuple in itertools.product(*block_trees):
      for gh_tuple in itertools.product(*ghost_choices):
        # Tag edges: ("r", a, p, q) or ("g", a, p, q).
        edges = []
        for a, tr in enumerate(tr_tuple):
          for p, q in tr:
            edges.append(("r", a, p, q))
        for a_idx, (p, q) in enumerate(gh_tuple, start=1):
          edges.append(("g", a_idx, p, q))
        for perm in itertools.permutations(edges):
          pos_g = {}
          for idx, ed in enumerate(perm):
            if ed[0] == "g":
              pos_g[ed[1]] = idx
          # Require 0 < tau^(d) < ... < tau^(1) < t.
          if any(pos_g[a + 1] >= pos_g[a] for a in range(1, d)):
            continue
          # Require s_e < tau^(a) for all real edges in T_a (a >= 1).
          ok = True
          for idx, ed in enumerate(perm):
            if ed[0] == "r" and ed[1] >= 1 and idx >= pos_g[ed[1]]:
              ok = False
              break
          if not ok:
            continue
          for v0 in itertools.product(states, repeat=m):
            v = list(v0)
            wt = Fraction(1)
            for x in v0:
              wt *= f0[x]
            for kind, _, p, q in perm:
              wt *= rate[v[p]][v[q]]
              if kind == "r":
                v[p], v[q] = rule[(v[p], v[q])]
            total += wt * psi[v[0]]
    return total * simplex_vol / denom

  def compositions(m):
    if m == 1:
      return [(1,)]
    out = [(m,)]
    for first in range(1, m):
      for rest in compositions(m - first):
        out.append((first,) + rest)
    return out

  for n in range(4):
    m = n + 1
    cg = Fraction(0)
    for kt in compositions(m):
      d = len(kt) - 1
      cg += ((-1) ** d) * i_coeff(kt)
    check_eq(cg, ode_coeff[n], f"cluster-ghost t^{n} coeff vs Boltzmann ODE")

  # Check 2-particle shuffle factorization of simplex volumes for d1, d2 in 0..4.
  for d1 in range(5):
    for d2 in range(5):
      check_eq(
          Fraction(math.comb(d1 + d2, d1), math.factorial(d1 + d2)),
          Fraction(1, math.factorial(d1) * math.factorial(d2)),
          f"shuffle volume ({d1}, {d2})",
      )

  print(f"[OK] Cluster-ghost expansion vs 3-state Boltzmann ODE: exact match for t^0..t^3 "
        f"({[str(c) for c in ode_coeff]})")


def main() -> int:
  if len(sys.argv) != 1:
    sys.stderr.write("usage: verify.py\n")
    return 2
  verify_exponents_and_l_powers()
  verify_constants_and_section2_formulas()
  verify_symbolic_identities()
  verify_cayley_and_envelopes()
  verify_lemma21_exact_and_collapse_control()
  verify_cluster_ghost_expansion_exact()
  print(f"ALL CHECKS PASSED ({PASSED} checks)")
  print("VERIFIED")
  return 0


if __name__ == "__main__":
  sys.exit(main())
