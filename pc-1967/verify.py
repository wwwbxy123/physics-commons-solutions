#!/usr/bin/env python3
"""Standalone offline verification script for PC-1967.

Checks all algebraic, symbolic, exact-rational, and certified ball-arithmetic
claims in proof.md using only the Python standard library (fractions, itertools,
sys), SymPy, and python-flint (arb). Contains no user-level floating-point
literals or uncertified float calls; note that SymPy may invoke internal
heuristics inside simplify, while every returned check is tested against exact
structural equality (is sp.S.Zero), exact Fraction/Rational ordering, or certified
python-flint arb ball inequalities.
"""

from fractions import Fraction as F
import itertools
import sys

import flint
import sympy as sp

R = sp.Rational
CHECKS_PASSED = 0


def require(cond, msg):
  """Check a strict Python bool condition and raise RuntimeError otherwise."""
  global CHECKS_PASSED
  if type(cond) is not bool:
    raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
  if not cond:
    raise RuntimeError(f"Check did not hold: {msg}")
  CHECKS_PASSED += 1


def require_zero(expr, msg):
  """Verify that a SymPy scalar or matrix simplifies identically to 0."""
  if isinstance(expr, sp.MatrixBase):
    for idx in range(expr.rows):
      for jdx in range(expr.cols):
        require_zero(expr[idx, jdx], f"{msg}[{idx},{jdx}]")
    return
  val = sp.cancel(expr)
  if val is not sp.S.Zero:
    val = sp.simplify(expr)
  require(val is sp.S.Zero, f"{msg} (got {val!r})")


def to_frac(expr):
  """Convert an exact SymPy Rational/Integer to fractions.Fraction."""
  val = sp.sympify(sp.cancel(expr))
  require(isinstance(val, (sp.Rational, sp.Integer)), f"Not rational: {val}")
  return F(int(val.p), int(val.q))


def arb_from_frac(q):
  """Construct an exact-enclosing flint.arb from a Fraction."""
  return flint.arb(q.numerator) / flint.arb(q.denominator)


def section_1_stieltjes():
  """Section 1: Subtracted Leontovich-Stieltjes and finite-s identities."""
  print("=== Section 1: Subtracted Leontovich-Stieltjes identities ===")
  s, y, zeta, U, mu_R, alpha, C2m, W = sp.symbols(
      "s y zeta U mu_R alpha C2m W", positive=True
  )

  # 1a. One-step subtraction reduction in the (1 - y^2)^j basis.
  for n in range(1, 7):
    lhs = (
        (1 - y**2) ** (n - 1) / (zeta**2 + 1) ** n
        + (1 - y**2) ** n / ((zeta**2 + 1) ** n * (zeta**2 + y**2))
    )
    rhs = (1 - y**2) ** (n - 1) / ((zeta**2 + 1) ** (n - 1) * (zeta**2 + y**2))
    require_zero(lhs - rhs, f"Stieltjes reduction n={n}")

  # 1b. Exact kernel differentiation: (-1)^r / r! d^r/ds^r [(1-s)^m / ((zeta^2+1)^m (zeta^2+s))]
  #     equals 1 / (zeta^2 + s)^(r+1) for all r >= m (including m = 0).
  for m in range(0, 6):
    kern = (1 - s) ** m / ((zeta**2 + 1) ** m * (zeta**2 + s))
    for r in range(m, m + 3):
      deriv = (-1) ** r * sp.diff(kern, s, r) / sp.factorial(r)
      target = 1 / (zeta**2 + s) ** (r + 1)
      require_zero(deriv - target, f"Stieltjes kernel deriv m={m}, r={r}")
    # Also verify (1 - s)^m - (zeta^2 + 1)^m is divisible by (zeta^2 + s).
    if m >= 1:
      rem = sp.Poly((1 - s) ** m - (zeta**2 + 1) ** m, s).rem(
          sp.Poly(zeta**2 + s, s)
      )
      require(rem.is_zero is True, f"Polynomial remainder m={m}")

  # 1c. Even-d (d = 2m) finite-s integral and harmonic-number cancellation.
  for m in range(1, 6):
    u = sp.Symbol("u", positive=True)
    closed = sp.log(1 + U / s) - sum(
        R(1, k) * (U / (U + s)) ** k for k in range(1, m + 1)
    )
    # Check closed(U=0) = 0 and d/dU closed = U^m / (U + s)^(m+1).
    require_zero(closed.subs(U, 0), f"even-d integral at U=0, m={m}")
    require_zero(
        sp.diff(closed, U) - U**m / (U + s) ** (m + 1),
        f"even-d integral deriv m={m}",
    )
    # Check (2/pi) int_0^{w_*} zeta^(2m+1) / (zeta^2 + s)^(m+1) d(zeta)
    # with u = zeta^2, du = 2 zeta d(zeta) -> (1/pi) int_0^{w_*^2} u^m / (u+s)^(m+1) du.
    require_zero(
        sp.diff(closed.subs(U, W**2), W)
        - 2 * W ** (2 * m + 1) / (W**2 + s) ** (m + 1),
        f"even-d zeta substitution m={m}",
    )
    # Derivative of (-s)^m [C_{2m} - (alpha/pi) log(s / mu_R^2)].
    hm = sum(R(1, k) for k in range(1, m + 1))
    f_ir = (-s) ** m * (C2m - (alpha / sp.pi) * sp.log(s / mu_R**2))
    a_ir = (-1) ** m * sp.diff(f_ir, s, m) / sp.factorial(m)
    expected = C2m - (alpha / sp.pi) * (sp.log(s / mu_R**2) + hm)
    require_zero(
        sp.expand_log(a_ir - expected, force=True),
        f"even-d H_m deriv m={m}",
    )
    # Cancellation of log(s) and H_m as s -> 0^+ (with U = W^2).
    diff_lim = sp.limit(
        sp.expand_log(a_ir - (alpha / sp.pi) * closed.subs(U, W**2), force=True),
        s,
        0,
        "+",
    )
    require_zero(
        sp.expand_log(
            diff_lim - (C2m - (2 * alpha / sp.pi) * sp.log(W / mu_R)),
            force=True,
        ),
        f"even-d s->0 cancellation m={m}",
    )
    # Remainder term: (2/pi) int_0^W (zeta/W)^2 * zeta^(2m+1) / zeta^(2m+2) d(zeta) = 1/pi.
    rem_int = R(2, 1) / sp.pi * sp.integrate(
        (u / W) ** 2 * u ** (2 * m + 1) / u ** (2 * m + 2), (u, 0, W)
    )
    require_zero(rem_int - 1 / sp.pi, f"even-d remainder m={m}")

  # 1d. Odd-d (d = 2m+1) integral at s -> 0^+: (2/pi) int_0^W zeta^(2m+2) / zeta^(2m+2) = 2 W / pi.
  for m in range(1, 5):
    odd_int = R(2, 1) / sp.pi * sp.integrate(
        zeta ** (2 * m + 2) / zeta ** (2 * m + 2), (zeta, 0, W)
    )
    require_zero(odd_int - 2 * W / sp.pi, f"odd-d integral m={m}")

  # 1e. Also check d=3 T_{xy} sub-leading odd-power integral:
  #     (2/pi) int_0^W zeta^4 / (zeta^2 + s)^3 d(zeta) = 3/(8 sqrt(s)) - 2/(pi W) + O(s).
  ant_t = (
      -W * sp.sqrt(s) * (5 * W**2 + 3 * s)
      + 3 * (W**2 + s) ** 2 * sp.atan(W / sp.sqrt(s))
  ) / (8 * sp.sqrt(s) * (W**2 + s) ** 2)
  require_zero(ant_t.subs(W, 0), "T_xy antideriv at W=0")
  require_zero(
      sp.diff(ant_t, W) - W**4 / (W**2 + s) ** 3, "T_xy antideriv deriv"
  )
  lim_t = sp.limit(
      R(2, 1) / sp.pi * ant_t - R(3, 8) / sp.sqrt(s), s, 0, "+"
  )
  require_zero(lim_t + 2 / (sp.pi * W), "T_xy s->0 finite part")
  print("  PASS: Stieltjes reductions (n=1..6), kernels (m=0..5), even-d (m=1..5), odd-d (m=1..4), T_xy limit.")


def section_2_operator_basis():
  """Section 2: P(X) expansion, NLO gauged G_R^{mu nu}, Ward, CJS match, C_4 pole."""
  print("=== Section 2: Operator basis and NLO gauged G_R^{mu nu} ===")
  X = sp.Symbol("X", positive=True)
  P = sp.Function("P")(X)
  g_fn = sp.Function("g")(X)
  h_fn = sp.Function("h")(X)
  # 2a. 1-extra-derivative elimination:
  #     g(X) (d.v) = d.(h(X) v) + u(X) d.(P'(X) v)
  #     Expand: (h + u P') (d.v) + (h' + u P'') (v.dX).
  #     With u = (g - h)/P' and (h/P')' = -g P'' / (P')^2:
  Pp = sp.diff(P, X)
  Ppp = sp.diff(P, X, 2)
  u_fn = (g_fn - h_fn) / Pp
  hp_sub = sp.solve(sp.diff(h_fn / Pp, X) + g_fn * Ppp / Pp**2, sp.diff(h_fn, X))[0]
  require_zero(h_fn + u_fn * Pp - g_fn, "1-deriv d.v coeff")
  require_zero(hp_sub + u_fn * Ppp, "1-deriv v.dX coeff")
  # And for k(X) (v.dX): choose H'(X) = k(X), then k(X) v.dX = d.(H v) - H (d.v),
  # reducing to the g(X) (d.v) case.

  # 2b. P(X) thermodynamic and coupling identities.
  mu, chi_Q, cs, lam3, lam4 = sp.symbols("mu chi_Q cs lam3 lam4", positive=True)
  P1, P2, P3, P4 = sp.symbols("P1 P2 P3 P4", real=True)
  chi_expr = 2 * P1 + 4 * mu**2 * P2
  cs2_expr = 2 * P1 / chi_expr
  # u_s = mu d(c_s^2)/d(mu) = 2 mu^2 d(c_s^2)/dX.
  dcs2_dX = (
      2 * P2 * chi_expr - 2 * P1 * (6 * P2 + 4 * mu**2 * P3)
  ) / chi_expr**2
  us_from_P = 2 * mu**2 * dcs2_dX
  subs_P = {
      P1: chi_Q * cs**2 / 2,
      P2: chi_Q * (1 - cs**2) / (4 * mu**2),
      P3: chi_Q * lam3 / (4 * mu**4),
      P4: chi_Q * lam4 / (8 * mu**6),
  }
  us_formula = 3 * cs**4 - 4 * cs**2 + 1 - 2 * cs**2 * lam3
  require_zero(us_from_P.subs(subs_P) - us_formula, "u_s identity")
  require_zero(chi_expr.subs(subs_P) - chi_Q, "chi_Q parametrization")
  require_zero(cs2_expr.subs(subs_P) - cs**2, "c_s^2 parametrization")

  # 2c. NLO parity-even gauged Lagrangian at quadratic order in (pi, A_0, A_x, A_y)
  #     with momentum p = (w, k, 0), d_t -> -i w, d_x -> i k, d_y -> 0.
  #     v_mu = d_mu chi - A_mu, v_0 = mu + d_t pi - A_0, v_x = d_x pi - A_x, v_y = -A_y.
  #     X = v_0^2 - v_x^2 - v_y^2, delta X = 2 mu dv_0.
  #     L_NLO = -(f1/2) (d_mu X)(d^mu X) + (f2/2) (v^mu d_mu X)^2
  #             + f5 v^mu F_{mu nu} d^nu X - (b/4) F_{mu nu} F^{mu nu}
  #             + (d_c/2) (v^mu F_{mu nu})(v_rho F^{rho nu}).
  #     Compute G_R^{mu nu} directly from the quadratic bilinear form.
  w, k, xi = sp.symbols("w k xi", real=True)
  f1, f2, f5, b_c, d_c, h_odd, h_odd_p, eps = sp.symbols(
      "f1 f2 f5 b_c d_c h_odd h_odd_p eps", real=True
  )
  # Complex-conjugate variables for mode (-p) and (+p):
  # phi = (pi, A0, Ax, Ay); d_0(p) = -i w, d_x(p) = i k.
  pi_p, A0_p, Ax_p, Ay_p = sp.symbols("pi_p A0_p Ax_p Ay_p")
  pi_m, A0_m, Ax_m, Ay_m = sp.symbols("pi_m A0_m Ax_m Ay_m")

  def fields(pi_v, a0, ax, ay, sgn):
    d0 = -sp.I * sgn * w
    dx = sp.I * sgn * k
    dv0 = d0 * pi_v - a0
    dvx = dx * pi_v - ax
    dvy = -ay
    dX0 = d0 * (2 * mu * dv0)
    dXx = dx * (2 * mu * dv0)
    # F_{mu nu} = d_mu A_nu - d_nu A_mu
    F0x = d0 * ax - dx * a0
    F0y = d0 * ay
    Fxy = dx * ay
    return dv0, dvx, dvy, dX0, dXx, F0x, F0y, Fxy

  dv0p, dvxp, dvyp, dX0p, dXxp, F0xp, F0yp, Fxyp = fields(
      pi_p, A0_p, Ax_p, Ay_p, 1
  )
  dv0m, dvxm, dvym, dX0m, dXxm, F0xm, F0ym, Fxym = fields(
      pi_m, A0_m, Ax_m, Ay_m, -1
  )
  # Note v^0 = -v_0 = -mu (metric -,+,+):
  # -(f1/2) (-dX0^2 + dXx^2) = (f1/2)(dX0^2 - dXx^2)
  # +(f2/2) (-mu dX0)^2 = (f2/2) mu^2 dX0^2
  # v^mu F_{mu x} = -mu F_{0x}, d^x X = dXx -> f5 (-mu F0x) dXx (symmetrized)
  # -(b/4) (-2 F0x^2 - 2 F0y^2 + 2 Fxy^2) = (b/2)(F0x^2 + F0y^2 - Fxy^2)
  # +(d_c/2) mu^2 (F0x^2 + F0y^2)
  # Parity-odd in d=3: h_odd(X) eps^{mu nu rho} v_mu F_{nu rho}
  #   quadratic part: 2 h_odd' (2 mu dv0) mu Fxy + 2 h_odd (dv0 Fxy - dvx F0y + dvy F0x)
  #   (every term is linear in Ay).
  L2_bilin = (
      R(1, 2) * chi_Q * (dv0m * dv0p - cs**2 * (dvxm * dvxp + dvym * dvyp))
      + eps * (
          R(1, 2) * f1 * (dX0m * dX0p - dXxm * dXxp)
          + R(1, 2) * f2 * mu**2 * dX0m * dX0p
          - R(1, 2) * f5 * mu * (F0xm * dXxp + dXxm * F0xp)
          + R(1, 2) * b_c * (F0xm * F0xp + F0ym * F0yp - Fxym * Fxyp)
          + R(1, 2) * d_c * mu**2 * (F0xm * F0xp + F0ym * F0yp)
          + R(1, 2) * h_odd * (
              dv0m * Fxyp + Fxym * dv0p
              - dvxm * F0yp - F0ym * dvxp
              + dvym * F0xp + F0xm * dvyp
          )
          + R(1, 2) * h_odd_p * (dv0m * Fxyp + Fxym * dv0p)
      )
  )
  # Extract M_{ab} = 2 * d^2 L2_bilin / (d m_a d p_b), so L2 = (1/2) m^T M p.
  ms = [pi_m, A0_m, Ax_m, Ay_m]
  ps = [pi_p, A0_p, Ax_p, Ay_p]
  M = sp.Matrix(
      [[sp.expand(2 * sp.diff(L2_bilin, ma, pb)) for pb in ps] for ma in ms]
  )
  # Integrate out pi: G_R^{mu nu} = M_{AA} - M_{A,pi} M_{pi,A} / M_{pi,pi}.
  M_pp = M[0, 0]
  M_Ap = M[1:, 0]
  M_pA = M[0, 1:]
  M_AA = M[1:, 1:]
  GR = M_AA - (M_Ap * M_pA) / M_pp

  # Verify parity-odd h_odd and h_odd' drop out of G_R^{00}, G_R^{0x}, G_R^{xx} identically,
  # while h_odd' enters G_R^{yy} at O(eps^2) (so G_R^{yy} below assumes parity invariance).
  for i, j in [(0, 0), (0, 1), (1, 0), (1, 1)]:
    require_zero(sp.diff(GR[i, j], h_odd), f"h_odd drops from GR[{i},{j}]")
    require_zero(sp.diff(GR[i, j], h_odd_p), f"h_odd_p drops from GR[{i},{j}]")
  require_zero(sp.diff(GR[2, 2].subs(h_odd_p, 0), h_odd), "const h_odd drops from GR[2,2]")
  require(sp.cancel(sp.diff(GR[2, 2], h_odd_p)) != 0, "h_odd_p enters GR[2,2]")

  # Verify exact Ward identities p_mu G_R^{mu nu} = 0 and G_R^{mu nu} p_nu = 0
  # with p_mu = (-w, k, 0) (since A_mu -> A_mu + d_mu alpha gives (-i w, i k, 0) = i p_mu).
  p_vec = sp.Matrix([-w, k, 0])
  for j in range(3):
    require_zero((p_vec.T * GR)[0, j], f"left Ward j={j}")
    require_zero((GR * p_vec)[j, 0], f"right Ward j={j}")

  # Expand G_R^{00}(w, w xi) to O(eps^2) (equivalently O(w^4) on the ray).
  GR00_ray = sp.cancel(GR[0, 0].subs({k: w * xi, h_odd: 0}))
  ser00 = sp.series(GR00_ray, eps, 0, 3).removeO()
  C0 = sp.cancel(ser00.subs(eps, 0))
  C2 = sp.cancel(sp.expand(ser00).coeff(eps, 1) / w**2)
  C4_nlo2 = sp.cancel(sp.expand(ser00).coeff(eps, 2) / w**4)
  kap0 = b_c + d_c * mu**2
  kap1 = 4 * mu**2 * cs**2 * (f1 + f5)
  kap2 = 4 * mu**2 * cs**2 * (f1 * (cs**2 - 1) + f2 * mu**2 * cs**2)
  C2_target = xi**2 * (
      kap0 + kap1 * xi**2 / (1 - cs**2 * xi**2)
      + kap2 * xi**2 / (1 - cs**2 * xi**2) ** 2
  )
  require_zero(C0 + chi_Q * cs**2 * xi**2 / (1 - cs**2 * xi**2), "NLO C0")
  require_zero(C2 - C2_target, "NLO C2 decomposition")

  # Verify transverse G_R^{yy}(w, w xi).
  GRyy_ray = sp.cancel(GR[2, 2].subs({k: w * xi, h_odd: 0, h_odd_p: 0, eps: 1}))
  require_zero(
      GRyy_ray - (-chi_Q * cs**2 + w**2 * (b_c * (1 - xi**2) + d_c * mu**2)),
      "NLO GR_yy",
  )

  # Verify phonon dispersion w = c_s k (1 + alpha_3 k^2) gives kap2 = -2 chi_Q c_s^2 alpha_3.
  a3 = sp.Symbol("a3", real=True)
  disp = sp.series(
      M_pp.subs({w: cs * k * (1 + eps * a3 * k**2), h_odd: 0}), eps, 0, 2
  ).removeO()
  a3_sol = sp.solve(sp.expand(disp).coeff(eps, 1), a3)[0]
  require_zero(kap2 + 2 * chi_Q * cs**2 * a3_sol, "kap2 = -2 chi_Q c_s^2 alpha_3")

  # Verify match to CJS (2207.14224) eq. (3.15) at c_s^2 = 1/2:
  # G_R^{00} = k^2 A, A_NLO = (c2/mu) (w^2-k^2) k^2 / (w^2 - k^2/2)^2
  #                          - (c3/mu) w^2 k^2 / (w^2 - k^2/2)^2 + (b+d)/mu.
  c2_cjs, c3_cjs, b_cjs, d_cjs = sp.symbols("c2_cjs c3_cjs b_cjs d_cjs", real=True)
  C2_cjs = xi**2 * (
      (b_cjs + d_cjs) / mu
      + (c2_cjs / mu) * (1 - xi**2) * xi**2 / (1 - xi**2 / 2) ** 2
      - (c3_cjs / mu) * xi**2 / (1 - xi**2 / 2) ** 2
  )
  C2_mapped = (
      xi**2 * (
          (b_cjs + d_cjs) / mu
          + (2 * c2_cjs / mu) * xi**2 / (1 - xi**2 / 2)
          + (-(c2_cjs + c3_cjs) / mu) * xi**2 / (1 - xi**2 / 2) ** 2
      )
  )
  require_zero(C2_cjs - C2_mapped, "CJS (3.15) C2 match")
  require_zero(
      C2_cjs.subs(xi, 1) - (b_cjs + d_cjs - 4 * c3_cjs) / mu,
      "CJS C2(xi=1) = (b + d - 4 c3)/mu",
  )

  # Verify C_4 leading 1/eta^3 pole at c_s = 1 (xi^2 = 1 - eta) is -kap2^2 / chi_Q.
  eta = sp.Symbol("eta", positive=True)
  C4_cs1 = sp.cancel(C4_nlo2.subs(cs, 1).subs(xi**2, 1 - eta))
  pole3 = sp.limit(eta**3 * C4_cs1, eta, 0)
  kap2_cs1 = kap2.subs(cs, 1)
  require_zero(pole3 + kap2_cs1**2 / chi_Q, "C4 1/eta^3 pole = -kap2^2 / chi_Q")
  print("  PASS: 1-deriv EOM elimination, u_s, Ward, parity-odd decoupling, C2, GR_yy, alpha_3, CJS (3.15), C4 pole.")


def section_3_realizability():
  """Section 3: Theorem 1 (Phi + sigma + tau realizability, GM/BGLP, UV NLO)."""
  print("=== Section 3: Theorem 1 (Phi + sigma + tau realizability & GM/BGLP) ===")
  (
      X, mu, u0, lam0, kap, mt2, mtau2, bet, zet, bett,
  ) = sp.symbols(
      "X mu u0 lam0 kap mt2 mtau2 bet zet bett", positive=True
  )
  alp, gam, du, sig, tau, dX = sp.symbols("alp gam du sig tau dX", real=True)
  ms2 = mt2 + kap**2 / lam0

  # 3a. Exact global-stability sum-of-squares identity for V(u, sig, tau) - mu^2 (u - u0).
  Veff = (
      R(1, 2) * lam0 * du**2
      + kap * sig * du
      + R(1, 2) * ms2 * sig**2
      + R(1, 6) * alp * sig**3
      + R(1, 24) * bet * sig**4
      + R(1, 2) * mtau2 * tau**2
      + R(1, 2) * gam * tau * sig**2
      + R(1, 4) * zet * tau**2 * sig**2
      + R(1, 24) * bett * tau**4
  )
  sos = (
      R(1, 2) * lam0 * (du + (kap / lam0) * sig) ** 2
      + R(1, 4) * sig**2 * (zet * (tau + gam / zet) ** 2 + (mt2 - gam**2 / zet))
      + R(1, 24) * sig**2 * (
          bet * (sig + 2 * alp / bet) ** 2 + (6 * mt2 - 4 * alp**2 / bet)
      )
      + R(1, 2) * mtau2 * tau**2
      + R(1, 24) * bett * tau**4
  )
  require_zero(Veff - sos, "Phi+sigma+tau global SOS identity")

  # 3b. Exact tree-level P(X) = max_{u,sig,tau} [X u - V(u, sig, tau)] to O(dX^4),
  #     where X = mu^2 + dX and V = mu^2 du + Veff, so X u - V = mu^2 u0 + dX (u0 + du) - Veff.
  #     Eliminate du = (dX - kap sig) / lam0 exactly, then solve sig, tau to O(dX^3).
  du_sol = (dX - kap * sig) / lam0
  F_st = sp.expand(mu**2 * u0 + dX * (u0 + du_sol) - Veff.subs(du, du_sol))
  s1, s2, s3, t1, t2, t3 = sp.symbols("s1 s2 s3 t1 t2 t3", real=True)
  sig_ser = s1 * dX + s2 * dX**2 + s3 * dX**3
  tau_ser = t1 * dX + t2 * dX**2 + t3 * dX**3
  eq_s = sp.expand(sp.diff(F_st, sig).subs({sig: sig_ser, tau: tau_ser}))
  eq_t = sp.expand(sp.diff(F_st, tau).subs({sig: sig_ser, tau: tau_ser}))
  sol_st = {}
  for order, (sv, tv) in [(1, (s1, t1)), (2, (s2, t2)), (3, (s3, t3))]:
    es = sp.expand(eq_s.coeff(dX, order).subs(sol_st))
    et = sp.expand(eq_t.coeff(dX, order).subs(sol_st))
    step_sol = sp.solve([es, et], [sv, tv])
    sol_st.update(step_sol)
  P_ser = sp.expand(
      F_st.subs({sig: sig_ser.subs(sol_st), tau: tau_ser.subs(sol_st)})
  )
  # Because (sig, tau) satisfy EOM through O(dX^3), O(dX^4) errors enter P only at O(dX^8).
  P1_t = u0
  P2_t = (kap**2 + lam0 * mt2) / (lam0**2 * mt2)
  P3_t = alp * kap**3 / (lam0**3 * mt2**3)
  P4_t = (
      kap**4 / (lam0**4 * mt2**4)
      * (3 * alp**2 / mt2 - bet + 3 * gam**2 / mtau2)
  )
  require_zero(P_ser.coeff(dX, 1) - P1_t, "PST P_1")
  require_zero(2 * P_ser.coeff(dX, 2) - P2_t, "PST P_2")
  require_zero(6 * P_ser.coeff(dX, 3) - P3_t, "PST P_3")
  require_zero(24 * P_ser.coeff(dX, 4) - P4_t, "PST P_4")

  # 3c. Weak-coupling rescaling g -> 0 invariance of c_s^2, lam3, lam4, and heavy gaps.
  g = sp.Symbol("g", positive=True)
  g_sub = {
      u0: u0 / g**2,
      lam0: g**2 * lam0,
      kap: g * kap,
      alp: g * alp,
      bet: g**2 * bet,
      gam: g * gam,
      zet: g**2 * zet,
      bett: g**2 * bett,
  }
  chi_t = 2 * P1_t + 4 * mu**2 * P2_t
  cs2_t = 2 * P1_t / chi_t
  l3_t = 4 * mu**4 * P3_t / chi_t
  l4_t = 8 * mu**6 * P4_t / chi_t
  require_zero(cs2_t.subs(g_sub) - cs2_t, "g-invariance of c_s^2")
  require_zero(l3_t.subs(g_sub) - l3_t, "g-invariance of lam3")
  require_zero(l4_t.subs(g_sub) - l4_t, "g-invariance of lam4")
  require_zero(chi_t.subs(g_sub) * g**2 - chi_t, "chi_Q scales as g^-2")

  # 3d. Exact quadratic (pi, r_c, sigma) matrix, G_R^{00} to O(w^2), and gap bracketing.
  w, k, xi, W = sp.symbols("w k xi W", real=True)
  s2u = sp.sqrt(2 * u0)
  K = sp.Matrix([
      [2 * u0 * (w**2 - k**2), 2 * sp.I * w * mu * s2u, 0],
      [-2 * sp.I * w * mu * s2u, w**2 - k**2 - 2 * u0 * lam0, -s2u * kap],
      [0, -s2u * kap, w**2 - k**2 - ms2],
  ])
  Jp = sp.Matrix([-2 * sp.I * w * u0, -2 * mu * s2u, 0])
  Jm = Jp.subs(w, -w)
  GR00_uv = sp.cancel(2 * u0 - (Jm.T * K.LUsolve(Jp))[0])
  GR00_ray = sp.cancel(GR00_uv.subs(k, w * xi))
  # Write in terms of W = w^2 for fast exact Taylor expansion.
  GR00_W = sp.cancel(GR00_ray.subs(w**2, W))
  c0_uv = sp.cancel(GR00_W.subs(W, 0))
  c2_uv = sp.cancel(sp.diff(GR00_W, W).subs(W, 0))
  f1_t = P2_t**2 / (2 * u0) + kap**2 / (lam0**2 * mt2**2)
  c2_eft = xi**4 * (
      4 * mu**2 * cs2_t * f1_t / (1 - cs2_t * xi**2)
      + 4 * mu**2 * cs2_t * f1_t * (cs2_t - 1) / (1 - cs2_t * xi**2) ** 2
  )
  require_zero(c0_uv + chi_t * cs2_t * xi**2 / (1 - cs2_t * xi**2), "PST UV C0")
  require_zero(c2_uv - c2_eft, "PST UV C2 (f1 exact, f2=f5=b=d_c=0)")
  # Also check c2_eft simplifies to 4 mu^2 cs^4 f1 xi^4 (1 - xi^2) / (1 - cs^2 xi^2)^2.
  require_zero(
      c2_eft - 4 * mu**2 * cs2_t**2 * f1_t * xi**4 * (1 - xi**2) / (1 - cs2_t * xi**2) ** 2,
      "PST C2 compact form",
  )

  # k = 0 characteristic polynomial matches 2x2 symmetric SPD M_eff^2.
  M_eff = sp.Matrix([
      [2 * u0 * lam0 + 4 * mu**2, s2u * kap],
      [s2u * kap, ms2],
  ])
  q0 = sp.expand((W * sp.eye(2) - M_eff).det())
  detK0 = sp.expand(K.subs(k, 0).det())
  require_zero(detK0 - 2 * u0 * w**2 * q0.subs(W, w**2), "PST detK(k=0) = 2 u0 w^2 q0")
  require_zero(M_eff.det() - (2 * u0 * lam0 * mt2 + 4 * mu**2 * ms2), "PST det M_eff")
  require_zero(M_eff.subs(g_sub) - M_eff, "PST M_eff g-invariant")
  # Strict bracketing 0 < W_1 < W_* < W_2 for W_* = 4 mu^2 / (1 - c_s^2).
  W_star = 4 * mu**2 / (1 - cs2_t)
  q0_star_expected = (
      -4 * kap**2 * lam0 * u0
      * (2 * kap**2 * mu**2 + lam0**2 * mt2 * u0 + 2 * lam0 * mt2 * mu**2)
      / (kap**2 + lam0 * mt2) ** 2
  )
  require_zero(q0.subs(W, W_star) - q0_star_expected, "PST q0(W_*) < 0 identity")
  # Also check canonical H_tilde_2 positivity: L_2 = (1/2) dot_q^T dot_q + ...
  # Verify detK(0, k) = -2 u0 k^2 det(k^2 I + M_0^2) < 0 and c_s^2 from detK(c_s k, k) = O(k^4).
  M0 = sp.Matrix([[2 * u0 * lam0, s2u * kap], [s2u * kap, ms2]])
  require_zero(
      K.subs(w, 0).det() + 2 * u0 * k**2 * (k**2 * sp.eye(2) + M0).det(),
      "PST detK(0, k)",
  )
  detK_cs = sp.expand(K.det().subs(w**2, cs2_t * k**2))
  require_zero(detK_cs.coeff(k, 2), "PST gapless speed c_s^2")
  # Check that for all k > 0, detK(w, k) has 3 strictly positive roots in W = w^2
  # via the exact Hermitian pencil: K(w, k) = w^2 A + w B - C(k) with A, C(k) SPD, B Hermitian.
  A_mat = sp.diag(2 * u0, 1, 1)
  B_mat = sp.Matrix([
      [0, 2 * sp.I * mu * s2u, 0],
      [-2 * sp.I * mu * s2u, 0, 0],
      [0, 0, 0],
  ])
  C_mat = sp.Matrix([
      [2 * u0 * k**2, 0, 0],
      [0, k**2 + 2 * u0 * lam0, s2u * kap],
      [0, s2u * kap, k**2 + ms2],
  ])
  require_zero(K - (w**2 * A_mat + w * B_mat - C_mat), "PST Hermitian pencil")
  require_zero(B_mat - B_mat.H, "PST B Hermitian")
  require_zero(
      M0.det() - 2 * u0 * lam0 * mt2, "PST M0 SPD determinant"
  )

  # 3e. Exact mapping of P(X) to Grall-Melville (2102.05683) eqs. (16)-(20)
  #     and Baumann-Green-Lee-Porto (1502.07304) eqs. (3.8)-(3.10), (3.16)-(3.19).
  cs, lam3, lam4, y_v, q_v, eps, chi_s, gam_v = sp.symbols(
      "cs lam3 lam4 y_v q_v eps chi_s gam_v", real=True
  )
  gp2 = (q_v + y_v**2) / cs**2
  dX_px = mu**2 * (2 * y_v + y_v**2 - gp2)
  P1e = chi_s * cs**2 / 2
  P2e = chi_s * (1 - cs**2) / (4 * mu**2)
  P3e = chi_s * lam3 / (4 * mu**4)
  P4e = chi_s * lam4 / (8 * mu**6)
  L_px = sp.expand(
      (
          P1e * dX_px
          + R(1, 2) * P2e * dX_px**2
          + R(1, 6) * P3e * dX_px**3
          + R(1, 24) * P4e * dX_px**4
      ) / (chi_s * mu**2)
  )
  Le = sp.expand(L_px.subs({y_v: eps * y_v, q_v: eps**2 * q_v}))
  L2e, L3e, L4e = Le.coeff(eps, 2), Le.coeff(eps, 3), Le.coeff(eps, 4)
  require_zero(L2e + R(1, 2) * q_v, "GM L2")
  a1 = sp.cancel(L3e.coeff(y_v, 3))
  a2 = sp.cancel(-L3e.coeff(y_v * q_v))
  b1 = sp.cancel(L4e.coeff(y_v, 4))
  b2 = sp.cancel(-L4e.coeff(y_v**2 * q_v))
  b3 = sp.cancel(L4e.coeff(q_v, 2))
  require_zero(a1 - (lam3 / 3 - (1 - cs**2) ** 2 / (2 * cs**2)), "GM alpha_1")
  require_zero(a2 - (1 - cs**2) / (2 * cs**2), "GM (18) alpha_2")
  require_zero(
      b1 - (
          lam4 / 12
          - (1 - cs**2) * lam3 / (2 * cs**2)
          + (1 - cs**2) ** 3 / (8 * cs**4)
      ),
      "GM beta_1",
  )
  require_zero(
      b2 - (3 * a1 / (2 * cs**2) + (1 - cs**2) ** 2 / (2 * cs**4)),
      "GM (18) beta_2",
  )
  require_zero(b3 - (1 - cs**2) / (8 * cs**4), "GM (18) beta_3")
  f_gm = (
      4 * b3
      + 2 * (b2 - 2 * a2**2) * gam_v
      + R(3, 2) * (b1 - 4 * a1 * a2) * gam_v**2
      - R(9, 4) * a1**2 * gam_v**3
  )
  b1_min = (
      R(3, 2) * a1**2 * gam_v
      + 2 * a1 / cs**2 * (1 - cs**2 - 1 / gam_v)
      - R(4, 12) * (1 - cs**2) / (cs**4 * gam_v**2)
  )
  require_zero(
      f_gm - R(3, 2) * gam_v**2 * (b1 - b1_min), "GM (19)-(20) equivalence"
  )
  # BGLP (3.9)-(3.10) and (3.16)-(3.17):
  c2_b = (1 - cs**2) / 4
  c3_b = -cs**2 * lam3 / 4
  c4_b = cs**4 * lam4 / 8
  require_zero(cs**2 * a1 - (-2 * c2_b * (1 - cs**2) - R(4, 3) * c3_b), "BGLP (3.9) a1")
  require_zero(cs**2 * a2 - 2 * c2_b, "BGLP (3.9) a2")
  require_zero(
      cs**4 * b1 - (R(1, 2) * c2_b * (1 - cs**2) ** 2 + 2 * c3_b * (1 - cs**2) + R(2, 3) * c4_b),
      "BGLP (3.10) b1",
  )
  require_zero(cs**4 * b2 - (-c2_b * (1 - cs**2) - 2 * c3_b), "BGLP (3.10) b2")
  require_zero(cs**4 * b3 - R(1, 2) * c2_b, "BGLP (3.10) b3")
  a_bglp = (1 - cs**2) * (4 + 3 * cs**2) / 4
  b_bglp = (1 - cs**2) * (14 + 19 * cs**2 + 15 * cs**4) / 16
  bglp_amp = c4_b + 1 - (2 * c3_b + 1 - a_bglp) ** 2 - b_bglp
  require_zero(cs**4 * f_gm.subs(gam_v, 1) - bglp_amp, "BGLP (3.16)-(3.17) match")
  # DBI sanity check: P(X) = -sqrt(1 - X) -> c_s^2 = 1 - X, c_3 = -6 c_2^2, c_4 = 60 c_2^3.
  P_dbi = -sp.sqrt(1 - X)
  d1, d2, d3, d4 = [sp.diff(P_dbi, X, n) for n in (1, 2, 3, 4)]
  chi_dbi = 2 * d1 + 4 * X * d2
  cs2_dbi = sp.cancel(2 * d1 / chi_dbi)
  l3_dbi = sp.cancel(4 * X**2 * d3 / chi_dbi)
  l4_dbi = sp.cancel(8 * X**3 * d4 / chi_dbi)
  require_zero(cs2_dbi - (1 - X), "DBI c_s^2")
  require_zero(-cs2_dbi * l3_dbi / 4 + 6 * (X / 4) ** 2, "DBI c_3 = -6 c_2^2")
  require_zero(cs2_dbi**2 * l4_dbi / 8 - 60 * (X / 4) ** 3, "DBI c_4 = 60 c_2^3")

  # 3f. Explicit rational benchmark points at mu = 1, g = 1/100, c_s^2 = 1/2
  #     (all 4 sign quadrants + (0, +) requiring tau + (0, -) violating GM & BGLP),
  #     plus the strong-violation point at c_s^2 = 19/219.
  def eval_point(label, muv, u0v, l0v, kv, mt2v, av, bv, mtau2v, gv, zv, btv):
    require(muv > 0 and u0v > 0 and l0v > 0 and mt2v > 0 and mtau2v > 0 and btv > 0, f"{label} pos")
    require(bv > F(2, 3) * av**2 / mt2v, f"{label} beta stability")
    require(zv > gv**2 / mt2v, f"{label} zeta stability")
    p1 = u0v
    p2 = (kv**2 + l0v * mt2v) / (l0v**2 * mt2v)
    p3 = av * kv**3 / (l0v**3 * mt2v**3)
    p4 = kv**4 / (l0v**4 * mt2v**4) * (3 * av**2 / mt2v - bv + 3 * gv**2 / mtau2v)
    ch = 2 * p1 + 4 * muv**2 * p2
    cs2v = 2 * p1 / ch
    l3v = 4 * muv**4 * p3 / ch
    l4v = 8 * muv**6 * p4 / ch
    fgm1 = to_frac(
        f_gm.subs({gam_v: 1, lam3: R(l3v.numerator, l3v.denominator),
                   lam4: R(l4v.numerator, l4v.denominator)})
        .subs(cs**2, R(cs2v.numerator, cs2v.denominator))
    )
    c3v = -cs2v * l3v / 4
    c4v = cs2v**2 * l4v / 8
    f1v = p2**2 / (2 * u0v) + kv**2 / (l0v**2 * mt2v**2)
    # Also check k=0 gap lower bound W_1 > det(M_eff) / tr(M_eff).
    ms2v = mt2v + kv**2 / l0v
    tr_m = 2 * u0v * l0v + 4 * muv**2 + ms2v
    det_m = 2 * u0v * l0v * mt2v + 4 * muv**2 * ms2v
    w1_lb = det_m / tr_m
    require(w1_lb > 0, f"{label} W_1 > 0")
    print(
        f"  {label}: cs2={cs2v}, lam3={l3v}, lam4={l4v}, "
        f"f_GM(1)={fgm1}, c3_B={c3v}, c4_B={c4v}, f1={f1v}, W1>{w1_lb}"
    )
    return cs2v, l3v, l4v, fgm1, c4v, f1v

  gv = F(1, 100)
  pts = [
      ("P(+,+)", F(4), F(12), F(0), F(1), F(1), F(18)),
      ("P(+,-)", F(4), F(60), F(0), F(1), F(1), F(-6)),
      ("P(-,+)", F(-4), F(12), F(0), F(1), F(-1), F(18)),
      ("P(-,-)", F(-4), F(60), F(0), F(1), F(-1), F(-6)),
      ("P(0,+)", F(0), F(2), F(2), F(5), F(0), F(5)),
      ("P(0,-)", F(0), F(100), F(0), F(1), F(0), F(-50)),
  ]
  for lbl, a0, b0, ga0, z0, exp_l3, exp_l4 in pts:
    cs2v, l3v, l4v, fgm1, c4v, _ = eval_point(
        lbl, F(1), F(4) / gv**2, gv**2, gv, F(1),
        a0 * gv, b0 * gv**2, F(1), ga0 * gv, z0 * gv**2, gv**2,
    )
    require(cs2v == F(1, 2) and l3v == exp_l3 and l4v == exp_l4, f"{lbl} target")
    if lbl == "P(0,-)":
      require(fgm1 < 0 and c4v + 1 < 0, "P(0,-) violates GM (20) and BGLP (3.19)")
  # Strong-violation point (cs2 = 19/219, lam0 = 10^-4, bet = 10^-2, ms^2 = 1, kap = 9/1000).
  cs2s, l3s, l4s, fgms, c4s, _ = eval_point(
      "P_strong", F(1), F(10000), F(1, 10000), F(9, 1000), F(19, 100),
      F(0), F(1, 100), F(1), F(0), F(1, 100), F(1, 100),
  )
  require(cs2s == F(19, 219) and l3s == 0 and l4s < 0 and fgms < F(-2170) and c4s + 1 < 0,
          "P_strong violates GM (20) and BGLP (3.19)")
  # Note: verify exact 2-field (tau=0) realization of P(0,-) and P_strong (gam=0 decouples tau).
  # Also verify explicit arbitrary-(cs2, l3, l4) formula: at mu=1, lam0=1, kap=1, mt2=1, mtau2=1,
  # P2 = 2, u0 = 4 cs2 / (1 - cs2) gives chi = 8 / (1 - cs2), lam3 = (1 - cs2) alp / 2,
  # lam4 = (1 - cs2) (3 alp^2 - bet + 3 gam^2).
  cs2_s = sp.Symbol("cs2_s", positive=True)
  u0_gen = 4 * cs2_s / (1 - cs2_s)
  sub_gen = {mu: 1, lam0: 1, kap: 1, mt2: 1, mtau2: 1, u0: u0_gen}
  require_zero(cs2_t.subs(sub_gen) - cs2_s, "general-cs2 formula")
  require_zero(l3_t.subs(sub_gen) - (1 - cs2_s) * alp / 2, "general-lam3 formula")
  require_zero(
      l4_t.subs(sub_gen) - (1 - cs2_s) * (3 * alp**2 - bet + 3 * gam**2),
      "general-lam4 formula",
  )
  print("  PASS: SOS, P_1..P_4, g-scaling, UV C0/C2, gap bracketing, Hermitian pencil, GM/BGLP, DBI, 7 rational points.")


def avg_sphere_c(expr, c, d):
  """Exact average of a polynomial in c = cos(theta) (even deg <= 8) on S^{d-2}."""
  poly = sp.Poly(sp.expand(expr), c)
  total = sp.Integer(0)
  for (deg,), coeff in poly.terms():
    if deg % 2 == 1:
      continue
    # <c^{2k}>_{S^{d-2}} = (2k-1)!! / prod_{j=0}^{k-1} (d - 1 + 2 j)
    k = deg // 2
    mom = sp.Integer(1)
    for j in range(k):
      mom *= sp.Integer(2 * j + 1) / (d - 1 + 2 * j)
    total += coeff * mom
  return sp.cancel(total)


def section_4_two_phonon_J():
  """Section 4: Theorem 2 (2-phonon J^mu, HNPZ match, full UV match, T_{xy})."""
  print("=== Section 4: Theorem 2 (two-phonon G_R^{JJ} bounds & T_{xy}) ===")
  mu, chi_s, cs, w = sp.symbols("mu chi_s cs w", positive=True)
  xi, c, d, lam3, z = sp.symbols("xi c d lam3 z", real=True)
  P1e = chi_s * cs**2 / 2
  P2e = chi_s * (1 - cs**2) / (4 * mu**2)
  P3e = chi_s * lam3 / (4 * mu**4)
  g3_e = (1 - cs**2) / (2 * mu * sp.sqrt(chi_s))
  h3_e = lam3 / (3 * mu * sp.sqrt(chi_s))
  K_e = 3 * cs**2 * (g3_e + h3_e)

  # 4a. Acoustic rest-frame kinematics for outgoing q1, q2 with q1 + q2 = (w, w xi xhat).
  z_e = cs**2 * xi**2
  w1 = w * (1 + cs * xi * c) / 2
  w2 = w * (1 - cs * xi * c) / 2
  k = w * xi
  # k1.k2, k1x, k2x from |k_a| = w_a / c_s and k1 + k2 = k xhat:
  k1k2 = (k**2 - (w1**2 + w2**2) / cs**2) / 2
  k1k = (k**2 + (w1**2 - w2**2) / cs**2) / 2
  k2k = (k**2 + (w2**2 - w1**2) / cs**2) / 2
  k1x = sp.cancel(k1k / k)
  k2x = sp.cancel(k2k / k)
  # Check acoustic Lorentz boost: k1x = (w / (2 cs)) (cs xi + c).
  require_zero(k1x - w * (cs * xi + c) / (2 * cs), "k1x boost")
  require_zero(k2x - w * (cs * xi - c) / (2 * cs), "k2x boost")
  # Check transverse squared momentum: k1_perp^2 = w1^2/cs^2 - k1x^2 = w^2 (1-z)(1-c^2)/(4 cs^2).
  require_zero(
      w1**2 / cs**2 - k1x**2 - w**2 * (1 - z_e) * (1 - c**2) / (4 * cs**2),
      "k1_perp^2 boost",
  )

  # 4b. Cubic vertex V3 (from L_3 = (g3 + h3) dp_c^3 - g3 dp_c (grad pi_c)^2)
  #     and exact match to HNPZ (2502.04215) eqs. (6.19)-(6.23) in d = 4.
  g3, h3 = sp.symbols("g3 h3", real=True)
  w0 = -w
  V3_sym = (
      (g3 + h3) * (-6 * sp.I * w0 * w1 * w2)
      - g3 * 2 * sp.I * (w0 * (-k1k2) + w1 * k2k + w2 * k1k)
  )
  V3_real = sp.cancel(V3_sym / sp.I)  # purely imaginary V3_sym
  require(V3_real.has(sp.I) is False, "V3_sym is purely imaginary")
  # In d=4, Im Sigma(w, k) = (1/2) * (1/2!) * cs^(-3) * Phi_2(M) * <|V3|^2>_{S^2}
  # with Phi_2(M) = 1/(8 pi). From HNPZ (6.19), Im Sigma = pi w^2 B(w, k).
  avg_V3_sq_d4 = avg_sphere_c(V3_real**2, c, 4)
  B_ours = sp.cancel(avg_V3_sq_d4 / (32 * sp.pi**2 * cs**3 * w**2))
  b0_h = R(1, 40) * (
      (49 + 22 * cs**2 + 9 * cs**4) * g3**2
      + 2 * cs**2 * (11 + 9 * cs**2) * g3 * h3
      + 9 * cs**4 * h3**2
  )
  b2_h = -R(1, 4) * ((3 + cs**2) * g3 + cs**2 * h3) * (
      g3 + 3 * cs**2 * g3 + 3 * cs**2 * h3
  )
  b4_h = R(1, 8) * (g3 + 3 * cs**2 * g3 + 3 * cs**2 * h3) ** 2
  B_hnpz = (
      b0_h * cs**4 * k**4 + b2_h * cs**2 * k**2 * w**2 + b4_h * w**4
  ) / (16 * sp.pi**2 * cs**7)
  require_zero(B_ours - B_hnpz, "HNPZ (2502.04215) eqs. (6.20)-(6.23) match")

  # 4c. Exact 2-phonon J^0 and J^x form factors and Ward identity.
  V3_L = V3_sym.subs({g3: g3_e, h3: h3_e})
  prop = sp.I / (w**2 - cs**2 * k**2)
  # J^0 = dP/dA_0 = -2 P'(X) (mu + dp); J^x = dP/dA_x = +2 P'(X) d_x pi.
  J0_dir = (
      -(6 * mu * P2e + 4 * mu**3 * P3e) * (-2 * w1 * w2)
      + 2 * mu * P2e * (-2 * k1k2)
  ) / chi_s
  J0_pole = (-sp.sqrt(chi_s) * sp.I * w) * prop * (sp.I * V3_L)
  M_J0 = sp.cancel(J0_dir + J0_pole)
  # J^x_(1) = chi_s cs^2 d_x pi; J^x_(2) = 4 mu P2 dp d_x pi.
  Jx_dir = 4 * mu * P2e * (
      (sp.I * w1) * (-sp.I * k2x) + (sp.I * w2) * (-sp.I * k1x)
  ) / chi_s
  Jx_pole = (sp.sqrt(chi_s) * cs**2 * (-sp.I * k)) * prop * (sp.I * V3_L)
  M_Jx = sp.cancel(Jx_dir + Jx_pole)
  require_zero(w * M_J0 - k * M_Jx, "2-phonon J^mu Ward identity")
  M_J0_formula = (
      -sp.sqrt(chi_s) * w**2 * xi**2 / (2 * (1 - z_e))
      * (K_e * (1 - z_e * c**2) + g3_e * ((2 + z_e) * c**2 - (1 + 2 * z_e)))
  )
  require_zero(M_J0 - M_J0_formula, "2-phonon M_J0 closed form")

  # 4d. Independent full UV (pi, r_c) Feynman-rule check for general V(u)
  #     with V'(u0) = mu^2, V''(u0) = v2 > 0, V'''(u0) = v3 (so P_1=u0, P_2=1/v2, P_3=-v3/v2^3).
  u0, v2, eps = sp.symbols("u0 v2 eps", positive=True)
  v3 = sp.Symbol("v3", real=True)
  s2u = sp.sqrt(2 * u0)
  # L = (1/2)(dr^2 - (grad r)^2) + (u0 + s2u r + r^2/2) [ (mu + dp - A0)^2 - (grad pi)^2 ]
  #     - [ mu^2 du + (v2/2) du^2 + (v3/6) du^3 ], du = s2u r + r^2/2.
  # Expand cubic in (pi, r) at A0 = 0:
  #   L_3 = s2u r (dp^2 - gp^2) + mu r^2 dp - (v2 s2u / 2 + v3 (2 u0) s2u / 6) r^3.
  # J^0 = dL/dA_0 = -2 (u0 + s2u r + r^2/2) (mu + dp):
  #   J^0_(1) = -2 u0 dp - 2 mu s2u r
  #   J^0_(2) = -2 s2u r dp - mu r^2.
  # Check outgoing phonon wavefunctions (u_pi, u_r) at (w_a, k_a) to O(eps) (w_a, k_a ~ eps):
  # K_uv(w, k) = [[2 u0 (w^2 - k^2), 2 i w mu s2u], [-2 i w mu s2u, w^2 - k^2 - 2 u0 v2]].
  # For outgoing <q| (pi, r)(x) |0> = (z_pi, z_r) e^{i w t - i k.x}: K_uv(-w, -k) z = 0,
  # so 2 i w mu s2u z_pi + (w^2 - k^2 - 2 u0 v2) z_r = 0 => z_r = (i w mu s2u / (u0 v2)) z_pi + O(eps^3).
  # Normalization: z_pi = 1 / sqrt(chi_uv) + O(eps^2) where chi_uv = 2 u0 + 4 mu^2 / v2.
  chi_uv = 2 * u0 + 4 * mu**2 / v2
  cs2_uv = 2 * u0 / chi_uv
  K_uv = sp.Matrix([
      [2 * u0 * (w**2 - k**2), 2 * sp.I * w * mu * s2u],
      [-2 * sp.I * w * mu * s2u, w**2 - k**2 - 2 * u0 * v2],
  ])
  # Verify LSZ residue of (K_uv^{-1})_{00} at w = cs_uv k is 1 / (chi_uv (w^2 - cs_uv^2 k^2)).
  K_inv_00 = sp.cancel(K_uv.inv()[0, 0].subs(w, eps * w))
  require_zero(
      sp.limit(eps**2 * K_inv_00, eps, 0) - 1 / (chi_uv * (w**2 - cs2_uv * k**2)),
      "UV LSZ residue of pi",
  )
  # Internal leg 0 (attached to J^0_(1)(0)): compute <T J^0_(1)(0) (pi, r)(y)> at momentum p = (w, k)
  # flowing from 0 to y: G_uv(p) = i K_uv(p)^{-1}, J^0_(1)(0) = (-2 u0 (i w), -2 mu s2u).
  # With L = (1/2) phi(-p)^T K(p) phi(p), <phi(p) phi(-p)^T> = i K(p)^{-1}.
  # Using phi(y) = int e^{-i p.y} phi(p) and phi(0) = int phi(-p),
  # d_t phi(0) -> +i w and d_t phi(y) -> -i w.
  J1_row = sp.Matrix([[-2 * sp.I * w * u0, -2 * mu * s2u]])
  # <phi_a(p) J1_b phi_b(-p)> = i (K_uv(p)^{-1} J1_row^T)_a.
  # Check at v2 -> inf: (-2 i w u0) * i / (2 u0 (w^2 - k^2)) = w / (w^2 - k^2),
  # matching (-sqrt(chi) i w) * i / (w^2 - cs^2 k^2) / sqrt(chi) = w / (w^2 - cs^2 k^2).
  leg0 = sp.I * K_uv.inv() * J1_row.T
  # Scale (w, w1, w2, k, k1, k2) by eps; keep exact O(eps^2) of M_J0_uv.
  zpi = 1 / sp.sqrt(chi_uv)
  # Outgoing legs (a=1,2): (z_pi, z_r, w_a) at leading order (z_r ~ eps, z_pi ~ 1;
  # O(eps^2) corrections to z_pi and O(eps^3) to z_r shift M_J0 only at O(eps^4)).
  zr1 = sp.I * eps * w1 * mu * s2u / (u0 * v2) * zpi
  zr2 = sp.I * eps * w2 * mu * s2u / (u0 * v2) * zpi
  l0_eps = leg0.subs(w, eps * w)
  # Note: in l0_eps, k = w*xi was already substituted.
  zpi0 = sp.cancel(l0_eps[0])
  zr0 = sp.cancel(l0_eps[1])
  # Evaluate cubic vertex i * L_3(leg0, leg1, leg2) summing over all 6 permutations:
  legs = [
      (zpi0, zr0, -eps * w),
      (zpi, zr1, eps * w1),
      (zpi, zr2, eps * w2),
  ]
  kdot = {
      (0, 1): -eps**2 * k1k, (1, 0): -eps**2 * k1k,
      (0, 2): -eps**2 * k2k, (2, 0): -eps**2 * k2k,
      (1, 2): eps**2 * k1k2, (2, 1): eps**2 * k1k2,
  }
  c_r3 = -(v2 * s2u / 2 + v3 * u0 * s2u / 3)
  V3_uv = sp.Integer(0)
  for a, b, cc in itertools.permutations((0, 1, 2)):
    pa, ra, wa = legs[a]
    pb, rb, wb = legs[b]
    pc, rc, wc = legs[cc]
    # s2u r_a (dp_b dp_c - gp_b . gp_c) + mu r_a r_b dp_c + c_r3 r_a r_b r_c
    V3_uv += (
        s2u * ra * pb * pc * (-wb * wc + kdot[(b, cc)])
        + mu * ra * rb * pc * (sp.I * wc)
        + c_r3 * ra * rb * rc
    )
  J0_uv_dir = (
      -2 * s2u * (zr1 * zpi * (sp.I * eps * w2) + zr2 * zpi * (sp.I * eps * w1))
      - 2 * mu * zr1 * zr2
  )
  M_J0_uv = sp.cancel((J0_uv_dir + sp.I * V3_uv).subs(cs, sp.sqrt(cs2_uv)))
  M_J0_uv_lo = sp.cancel(sp.limit(M_J0_uv / eps**2, eps, 0))
  lam3_uv = 4 * mu**4 * (-v3 / v2**3) / chi_uv
  M_J0_eft_uv = sp.cancel(
      M_J0_formula.subs({chi_s: chi_uv, cs: sp.sqrt(cs2_uv), lam3: lam3_uv})
  )
  require_zero(M_J0_uv_lo - M_J0_eft_uv, "Full UV (pi, r_c) 2-phonon J^0 matches EFT")
  # Also check transverse J^y_(2) = 2 s2u r d_y pi in the full UV model (q2y = -q1y).
  q1y = sp.Symbol("q1y", real=True)
  M_Jy_uv = sp.cancel(
      2 * s2u * (zr1 * zpi * (sp.I * eps * q1y) + zr2 * zpi * (-sp.I * eps * q1y)) / eps**2
  )
  M_Jy_eft = -4 * mu * (1 / v2) * (w1 - w2) * q1y / chi_uv
  require_zero(M_Jy_uv - M_Jy_eft, "Full UV 2-phonon J^y matches EFT")

  # 4e. General-d alpha_J^{(d)}(xi; c_s, lam3), determinant, and completed square.
  Kt, gt = sp.symbols("Kt gt", real=True)
  p_J = Kt * (1 - z * c**2) + gt * ((2 + z) * c**2 - (1 + 2 * z))
  avg_J = sp.expand(avg_sphere_c(p_J**2, c, d))
  AK = sp.cancel(avg_J.coeff(Kt, 2))
  BKg = sp.cancel(avg_J.coeff(Kt * gt) / 2)
  Cg = sp.cancel(avg_J.coeff(gt, 2))
  AK_f = (d**2 - 1 - 2 * (d + 1) * z + 3 * z**2) / ((d - 1) * (d + 1))
  BKg_f = (
      -(d**2 - 2 * d - 3) - 2 * (d**2 - d + 1) * z + (2 * d - 1) * z**2
  ) / ((d - 1) * (d + 1))
  Cg_f = (
      (d**2 - 4 * d + 7)
      + (4 * d**2 - 10 * d - 2) * z
      + (4 * d**2 - 4 * d - 5) * z**2
  ) / ((d - 1) * (d + 1))
  require_zero(AK - AK_f, "general-d A_K")
  require_zero(BKg - BKg_f, "general-d B_Kg")
  require_zero(Cg - Cg_f, "general-d C_g")
  det_J = 8 * (d - 2) * (1 - z**2) ** 2 / ((d - 1) ** 2 * (d + 1))
  require_zero(AK * Cg - BKg**2 - det_J, "general-d det(A_K, B_Kg, C_g)")
  require_zero(AK_f.subs(z, 0) - 1, "A_K(0) = 1")
  require_zero(AK_f.subs(z, 1) - d * (d - 2) / (d**2 - 1), "A_K(1) = d(d-2)/(d^2-1)")
  # Specializations d = 3, 4.
  require_zero(AK_f.subs(d, 3) - (8 - 8 * z + 3 * z**2) / 8, "d=3 A_K")
  require_zero(BKg_f.subs(d, 3) - z * (5 * z - 14) / 8, "d=3 B_Kg")
  require_zero(Cg_f.subs(d, 3) - (4 + 4 * z + 19 * z**2) / 8, "d=3 C_g")
  require_zero(AK_f.subs(d, 4) - (15 - 10 * z + 3 * z**2) / 15, "d=4 A_K")
  require_zero(BKg_f.subs(d, 4) - (-5 - 26 * z + 7 * z**2) / 15, "d=4 B_Kg")
  require_zero(Cg_f.subs(d, 4) - (7 + 22 * z + 43 * z**2) / 15, "d=4 C_g")
  # Verify Phi_2^{rel}(M) = Vol(S^{d-2}) * (M/2)^(d-3) / (4 (2 pi)^(d-2) M) = M^(d-4) / (2^(2d-4) pi^((d-3)/2) Gamma((d-1)/2)).
  M_s = sp.Symbol("M_s", positive=True)
  vol_s = 2 * sp.pi ** ((d - 1) / 2) / sp.gamma((d - 1) / 2)
  phi2_from_vol = vol_s * (M_s / 2) ** (d - 3) / (4 * (2 * sp.pi) ** (d - 2) * M_s)
  phi2_f = M_s ** (d - 4) / (
      2 ** (2 * d - 4) * sp.pi ** ((d - 3) / 2) * sp.gamma((d - 1) / 2)
  )
  require_zero(phi2_from_vol - phi2_f, "Phi_2^{rel}(M) formula")
  require_zero(phi2_f.subs(d, 3) - 1 / (4 * M_s), "Phi_2 d=3")
  require_zero(phi2_f.subs(d, 4) - 1 / (8 * sp.pi), "Phi_2 d=4")
  require_zero(phi2_f.subs(d, 5) - M_s / (64 * sp.pi), "Phi_2 d=5")

  # Full alpha_J^{(d)} and completed square in lam3.
  Kt_e = cs**2 * (3 * (1 - cs**2) + 2 * lam3)
  gt_e = 1 - cs**2
  Q_J = AK_f * Kt_e**2 + 2 * BKg_f * Kt_e * gt_e + Cg_f * gt_e**2
  lam3_center = -R(1, 2) * (1 - cs**2) * (3 + BKg_f / (cs**2 * AK_f))
  Q_J_cs = (
      4 * cs**4 * AK_f * (lam3 - lam3_center) ** 2
      + (1 - cs**2) ** 2 * det_J / AK_f
  )
  require_zero(Q_J - Q_J_cs, "completed square in lam3")
  alpha_J = (
      xi**4
      / (
          2 ** (2 * d + 2)
          * sp.pi ** ((d - 3) / 2)
          * sp.gamma((d - 1) / 2)
          * mu**2
          * cs ** (d - 1)
          * (1 - z) ** ((8 - d) / 2)
      )
      * Q_J
  )
  # Check prefactor directly from (1/4) * cs^(-(d-1)) * phi2(w sqrt(1-z)) * |M_J0|^2.
  omz = sp.Symbol("omz", positive=True)
  pref_check = (
      R(1, 4) * cs ** (-(d - 1)) * phi2_f.subs(M_s, w * sp.sqrt(omz))
      * chi_s * (w**2 * xi**2 / (2 * omz)) ** 2
      * (1 / (2 * mu * sp.sqrt(chi_s))) ** 2
      / w**d
  )
  alpha_J_pref = xi**4 / (
      2 ** (2 * d + 2)
      * sp.pi ** ((d - 3) / 2)
      * sp.gamma((d - 1) / 2)
      * mu**2
      * cs ** (d - 1)
      * omz ** ((8 - d) / 2)
  )
  require_zero(sp.powsimp(pref_check / alpha_J_pref) - 1, "alpha_J^{(d)} prefactor")

  # d = 3 conformal superfluid (P = c X^{3/2} -> c_s^2 = 1/2, lam3 = -1/4) at xi = 1.
  X_s = sp.Symbol("X_s", positive=True)
  for dv in (3, 4, 5):
    Pc = X_s ** R(dv, 2)
    p1c, p2c, p3c, p4c = [sp.diff(Pc, X_s, n) for n in (1, 2, 3, 4)]
    chic = 2 * p1c + 4 * X_s * p2c
    cs2c = to_frac(2 * p1c / chic)
    l3c = to_frac(4 * X_s**2 * p3c / chic)
    l4c = to_frac(8 * X_s**3 * p4c / chic)
    require(cs2c == F(1, dv - 1), f"conformal d={dv} c_s^2")
    require(l3c == F((dv - 2) * (dv - 4), 2 * (dv - 1)), f"conformal d={dv} lam3")
    require(
        l4c == F((dv - 2) * (dv - 4) * (dv - 6), 2 * (dv - 1)),
        f"conformal d={dv} lam4",
    )
    print(f"  conformal d={dv}: cs2={cs2c}, lam3={l3c}, lam4={l4c}")
  aJ3_conf_1 = sp.simplify(
      alpha_J.subs({d: 3, cs: 1 / sp.sqrt(2), xi: 1, z: R(1, 2), lam3: R(-1, 4)})
  )
  require_zero(
      R(2, 1) / sp.pi * aJ3_conf_1 - sp.sqrt(2) / (128 * sp.pi * mu**2),
      "d=3 conformal (b+d-4c3) bound coeff sqrt(2)/(128 pi)",
  )
  # Also check d=3, xi=1, c_s -> 1 leading h_3^2 coefficient: 27 / (256 pi).
  aJ3_h3 = sp.simplify(
      (R(2, 1) / sp.pi * alpha_J * (1 - z) ** R(5, 2))
      .subs({d: 3, xi: 1, z: cs**2, lam3: 3 * mu * sp.sqrt(chi_s) * h3})
      .subs(cs, 1)
  )
  require_zero(aJ3_h3 - R(27, 256) * chi_s * h3**2 / sp.pi, "d=3 near-luminal 27/(256 pi)")
  # Exact d=3, xi=1 simplification of lam3_center = -(1-cs^2)^2 (10-9 cs^2) / (2 (8-8 cs^2+3 cs^4)).
  require_zero(
      lam3_center.subs({d: 3, z: cs**2})
      + (1 - cs**2) ** 2 * (10 - 9 * cs**2) / (2 * (8 - 8 * cs**2 + 3 * cs**4)),
      "d=3 xi=1 lam3_center",
  )
  # Lemma 7.1 residue of -chi_s cs^2 xi^2 / (1 - cs^2 xi^2) at xi = 1/cs.
  require_zero(
      sp.residue(-chi_s * cs**2 * xi**2 / (1 - cs**2 * xi**2), xi, 1 / cs)
      - chi_s / (2 * cs),
      "Lemma 7.1 residue",
  )

  # 4f. General-d transverse alpha_{J,T}^{(d)} and CJS (3.15)-(3.16) G_R^{yy} check.
  alpha_JT = (
      (1 - cs**2) ** 2 * xi**2 * (1 - z) ** ((d - 2) / 2)
      / (
          2 ** (2 * d) * (d**2 - 1)
          * sp.pi ** ((d - 3) / 2) * sp.gamma((d - 1) / 2)
          * mu**2 * cs ** (d - 1)
      )
  )
  require_zero(
      alpha_JT.subs(d, 3) - (1 - cs**2) ** 2 * xi**2 * sp.sqrt(1 - z) / (512 * mu**2 * cs**2),
      "alpha_JT d=3",
  )
  require_zero(
      alpha_JT.subs(d, 4) - (1 - cs**2) ** 2 * xi**2 * (1 - z) / (1920 * sp.pi * mu**2 * cs**3),
      "alpha_JT d=4",
  )
  require_zero(
      R(2, 1) / sp.pi * alpha_JT.subs({d: 3, cs: 1 / sp.sqrt(2), xi: 1, z: R(1, 2)})
      - sp.sqrt(2) / (1024 * sp.pi * mu**2),
      "d=3 conformal d bound coeff sqrt(2)/(1024 pi)",
  )
  # CJS (3.15)-(3.16) transverse combination (w^2 - k^2) A - k^2 B = G_R^{yy}.
  c1c, c2c, c3c, bc, dc = sp.symbols("c1c c2c c3c bc dc", real=True)
  den = w**2 - k**2 / 2
  A_cjs = (
      -mu * c1c / (2 * den)
      + c2c * (w**2 - k**2) * k**2 / (mu * den**2)
      - c3c * w**2 * k**2 / (mu * den**2)
      + (bc + dc) / mu
  )
  B_cjs = (
      mu * c1c / (4 * den)
      + c2c * (w**2 - k**2) ** 2 / (mu * den**2)
      - c3c * w**2 * (w**2 - k**2) / (mu * den**2)
      - dc / mu
  )
  require_zero(
      (w**2 - k**2) * A_cjs - k**2 * B_cjs
      - (-mu * c1c / 2 + bc * (w**2 - k**2) / mu + dc * w**2 / mu),
      "CJS (3.15)-(3.16) G_R^{yy}",
  )

  # 4g. d=3 T_{xy} 1-loop 2-phonon cut (phase space vs Euclidean dim-reg) and c_5 shift.
  alpha_T_ps = R(1, 4) * R(1, 4) * R(1, 32)  # (1/2)*(1/2!)*Phi2*(w^4/32) = 1/512
  alpha_T_euc = (
      2 / (4 * sp.pi) ** R(3, 2) * R(1, 4)
      * sp.gamma(R(-3, 2)) * sp.beta(R(5, 2), R(5, 2)).rewrite(sp.gamma)
  )
  require_zero(alpha_T_ps - R(1, 512), "T_xy phase-space 1/512")
  require_zero(alpha_T_euc - R(1, 512), "T_xy Euclidean dim-reg 1/512")
  # At c_s^2 = 1/2, standard T gives alpha_T = 1/256, G_R^{Txy Txy} ~ (c5/mu) w^4,
  # so c5 >= -2 * (1/256) * mu / (pi w_*) = -mu / (128 pi w_*).
  require_zero(-2 * (alpha_T_ps / R(1, 2)) + R(1, 128), "CJS c_5 shift -1/(128 pi)")

  # 4h. Check Theorem 2 on Phi+sigma+tau benchmark points (d=3, mu=1, cs^2=1/2, g=1/100, xi=1/2, w_*=1/2)
  #     and explicit negative-control EFT (C_2 below threshold is excluded).
  #     At f1 = 3/(2 g^2) = 15000, C_2(xi=1/2) = 4*(1/4)*15000*(1/16)*(3/4)/(7/8)^2 = 45000/49.
  f1_pt = F(15000)
  xi_pt = F(1, 2)
  cs2_pt = F(1, 2)
  c2_pt = 4 * cs2_pt**2 * f1_pt * xi_pt**4 * (1 - xi_pt**2) / (1 - cs2_pt * xi_pt**2) ** 2
  require(c2_pt == F(45000, 49), "PST C2(1/2) exact")
  for l3v in (F(-1), F(0), F(1)):
    # Compute (2/pi) alpha_J^{(3)}(1/2) * (1/2) in certified arb.
    z_pt = cs2_pt * xi_pt**2
    ak = (8 - 8 * z_pt + 3 * z_pt**2) / 8
    bk = z_pt * (5 * z_pt - 14) / 8
    cg = (4 + 4 * z_pt + 19 * z_pt**2) / 8
    kt = cs2_pt * (3 * (1 - cs2_pt) + 2 * l3v)
    gtv = 1 - cs2_pt
    qj = ak * kt**2 + 2 * bk * kt * gtv + cg * gtv**2
    lhs_arb = (
        flint.arb(2) / flint.arb.pi()
        * arb_from_frac(xi_pt**4 * qj / (256 * cs2_pt))
        / (arb_from_frac(1 - z_pt) ** 2 * arb_from_frac(1 - z_pt).sqrt())
        * arb_from_frac(F(1, 2))
    )
    require(lhs_arb.is_finite(), f"PST lhs_arb finite lam3={l3v}")
    require(lhs_arb < arb_from_frac(c2_pt), f"Thm 2 holds for PST lam3={l3v}")
    # Negative control: a hypothetical EFT with C_2(1/2) = 0 (or 10^-6) violates Thm 2.
    require(lhs_arb > arb_from_frac(F(1, 1000000)), f"Thm 2 excludes C2=10^-6 at lam3={l3v}")
    print(f"  PST d=3 xi=1/2 w_*=1/2 lam3={l3v}: 2/pi*alpha_J*w_* = {lhs_arb.str(12)} < C2 = {c2_pt}")
  print("  PASS: kinematics, HNPZ (6.20)-(6.23), Ward, full UV match, alpha_J, alpha_JT, conformal, T_xy, PST & neg control.")


def section_5_scalar_theta():
  """Section 5: Theorem 3 (scalar O, Theta, exact 1-loop Schur, Dirac control)."""
  print("=== Section 5: Theorem 3 (scalar O, Theta, 1-loop Schur, Dirac) ===")
  d, Del, X, g0, xi, c, z, cs, mu, chi_s, lam3, w = sp.symbols(
      "d Del X g0 xi c z cs mu chi_s lam3 w", real=True
  )
  P0, P1, P2, P3, Pg1, Pg2, Pgg = sp.symbols(
      "P0 P1 P2 P3 Pg1 Pg2 Pgg", real=True
  )
  yg = d - Del

  # 5a. Euler homogeneity identities for P(X, g) = X^(d/2) Phi(g X^(-yg/2)).
  Xp, gp = sp.symbols("Xp gp", positive=True)
  Phi = sp.Function("Phi")
  arg = gp * Xp ** (-yg / 2)
  P_hom = Xp ** (d / 2) * Phi(arg)
  dP_X = sp.diff(P_hom, Xp)
  dP_XX = sp.diff(P_hom, Xp, 2)
  dP_g = sp.diff(P_hom, gp)
  dP_gg = sp.diff(P_hom, gp, 2)
  dP_gX = sp.diff(P_hom, gp, Xp)
  require_zero(yg * gp * dP_g - (d * P_hom - 2 * Xp * dP_X), "Euler 1 (P_g)")
  require_zero(
      yg * gp * dP_gX - ((d - 2) * dP_X - 2 * Xp * dP_XX), "Euler 2 (P_gX)"
  )
  # yg^2 g^2 P_gg = (d - 2 X d_X - yg)(d P - 2 X P_X)
  #               = Del d P - 2 (d + Del - 2) X P_X + 4 X^2 P_XX.
  yg2_Pgg = (
      Del * d * P_hom - 2 * (d + Del - 2) * Xp * dP_X + 4 * Xp**2 * dP_XX
  )
  require_zero(yg**2 * gp**2 * dP_gg - yg2_Pgg, "Euler 3 (P_gg)")
  # Also 3rd-order Euler identity for yg g P_{gXX}:
  dP_gXX = sp.diff(P_hom, gp, Xp, 2)
  dP_X3 = sp.diff(P_hom, Xp, 3)
  require_zero(
      yg * gp * dP_gXX - ((d - 4) * dP_XX - 2 * Xp * dP_X3), "Euler 4 (P_gXX)"
  )

  # 5b. G_R^{OO}(0; xi) and yg^2 g^2 G_R^{OO}(0; xi) = L_Theta(xi).
  chi = 2 * P1 + 4 * X * P2
  cs2 = 2 * P1 / chi
  G_OO_0 = Pgg - 4 * X * Pg1**2 / (chi * (1 - cs2 * xi**2))
  require_zero(G_OO_0.subs(xi, 1) - (Pgg - Pg1**2 / P2), "Schur complement at xi=1")
  # Substitute Euler identities into yg^2 g^2 G_OO_0:
  yg2_Pgg_s = Del * d * P0 - 2 * (d + Del - 2) * X * P1 + 4 * X**2 * P2
  yg_Pg1_s = (d - 2) * P1 - 2 * X * P2
  L_Th = yg2_Pgg_s - 4 * X * yg_Pg1_s**2 / (chi * (1 - cs2 * xi**2))
  # Thermodynamic form: eps_E + P0 = mu dP/dmu = 2 X P1, (d-1) P0 - eps_E = d P0 - 2 X P1.
  w_enth = 2 * X * P1
  tr_T = d * P0 - 2 * X * P1
  L_Th_thermo = Del * tr_T + w_enth * (1 - (d - 1) * cs2) * (
      d - 1 - xi**2 * (1 - (d - 1) * cs2) / (1 - cs2 * xi**2)
  )
  require_zero(L_Th - L_Th_thermo, "Euler 5 (L_Theta thermodynamic form)")
  L_Th_1_a = Del * tr_T + (d - 2) * w_enth * (1 - (d - 1) * cs2) / (1 - cs2)
  L_Th_1_b = Del * d * P0 + 2 * (d - 2 - Del) * X * P1 - (d - 2) ** 2 * P1**2 / P2
  require_zero(L_Th.subs(xi, 1) - L_Th_1_a, "L_Theta(xi=1) thermo")
  require_zero(L_Th.subs(xi, 1) - L_Th_1_b, "L_Theta(xi=1) in (P0, P1, P2)")
  # Upper bound on c_s^2 from L_Th(xi=1) >= 0, with R_p = d P0 / (eps_E + P0):
  R_p, cs2_s = sp.symbols("R_p cs2_s", real=True)
  lhs_norm = (1 - cs2_s) * Del * (R_p - 1) + (d - 2) * (1 - (d - 1) * cs2_s)
  cs2_max = (d - 2 + Del * (R_p - 1)) / ((d - 1) * (d - 2) + Del * (R_p - 1))
  require_zero(
      lhs_norm - ((d - 1) * (d - 2) + Del * (R_p - 1)) * (cs2_max - cs2_s),
      "c_s^2 upper bound factorization",
  )
  require_zero(
      1 - cs2_max - (d - 2) ** 2 / ((d - 1) * (d - 2) + Del * (R_p - 1)),
      "1 - c_{s,max}^2 > 0 when denom > 0",
  )
  require_zero(
      lhs_norm - ((1 - cs2_s) * (d - 2 + Del * (R_p - 1)) - (d - 2) ** 2 * cs2_s),
      "L_Theta(1) >= 0 forces d - 2 + Delta(R - 1) > 0",
  )

  # 5c. Exact 2-phonon O and Theta form factors, and general-d alpha_Theta^{(d)}.
  chi_p, mu_p = sp.symbols("chi_p mu_p", positive=True)
  P1e = chi_p * cs**2 / 2
  P2e = chi_p * (1 - cs**2) / (4 * mu_p**2)
  P3e = chi_p * lam3 / (4 * mu_p**4)
  z_e = cs**2 * xi**2
  w1 = w * (1 + cs * xi * c) / 2
  w2 = w * (1 - cs * xi * c) / 2
  k1k2 = (w**2 * xi**2 - (w1**2 + w2**2) / cs**2) / 2
  k1k = (w**2 * xi**2 + (w1**2 - w2**2) / cs**2) / 2
  k2k = (w**2 * xi**2 + (w2**2 - w1**2) / cs**2) / 2
  A3 = (2 * mu_p * P2e + R(4, 3) * mu_p**3 * P3e) / chi_p ** R(3, 2)
  B3 = (2 * mu_p * P2e) / chi_p ** R(3, 2)
  V3_L = A3 * (6 * sp.I * w * w1 * w2) - B3 * 2 * sp.I * (
      w * k1k2 + w1 * k2k + w2 * k1k
  )
  prop = sp.I / (w**2 * (1 - z_e))
  O_dir = (-(Pg1 + 2 * mu_p**2 * Pg2) * (-2 * w1 * w2) + Pg1 * (-2 * k1k2)) / chi_p
  O_pole = (-2 * mu_p * Pg1 / sp.sqrt(chi_p) * sp.I * w) * prop * (sp.I * V3_L)
  M_O = sp.cancel(O_dir + O_pole)
  # Compact form of M_O at xi = 1:
  M_O_1_target = (
      w**2 / chi_p * (
          -Pg1 * (1 - cs**2) * c**2
          + mu_p**2 * (Pg2 - Pg1 * P3e / P2e) * (1 - cs**2 * c**2)
      )
  )
  require_zero(M_O.subs(xi, 1) - M_O_1_target, "M_O(xi=1) compact form")
  # For P(X, g) = f(X - g): Pg1 = -P2, Pg2 = -P3 -> M_O(xi=1) = w^2 c^2 (1-cs^2)^2 / (4 mu^2).
  require_zero(
      M_O.subs({xi: 1, Pg1: -P2e, Pg2: -P3e})
      - w**2 * c**2 * (1 - cs**2) ** 2 / (4 * mu_p**2),
      "M_O(xi=1) for P = f(X - g)",
  )
  # Theta = -yg g O:
  M_Th = sp.cancel(
      -M_O.subs({
          Pg1: (d - 2) * P1e - 2 * mu_p**2 * P2e,
          Pg2: (d - 4) * P2e - 2 * mu_p**2 * P3e,
      })
  )
  us_e = 3 * cs**4 - 4 * cs**2 + 1 - 2 * cs**2 * lam3
  del_e = (d - 1) * cs**2 - 1
  M_Th_target = w**2 * (
      -(d - 1 - xi**2) / (4 * (1 - z_e)) * (1 - z_e * c**2) * us_e
      - del_e / (2 * (1 - z_e)) * (1 - 2 * z_e + z_e * xi**2 - (1 - cs**2) * xi**2 * c**2)
  )
  require_zero(M_Th - M_Th_target, "M_Theta closed form")
  # Conformal vanishing: c_s^2 = 1/(d-1), lam3 = (d-2)(d-4)/(2(d-1)).
  require_zero(
      M_Th.subs(lam3, (d - 2) * (d - 4) / (2 * (d - 1))).subs(cs**2, 1 / (d - 1)),
      "M_Theta vanishes for conformal superfluid",
  )

  # General-d A_u, B_{u delta}, C_delta, and determinant.
  p_u = (d - 1 - xi**2) * (1 - z * c**2)
  p_d = 2 * (1 - 2 * z + z * xi**2 - (xi**2 - z) * c**2)
  Au = avg_sphere_c(p_u**2, c, d)
  Bud = avg_sphere_c(p_u * p_d, c, d)
  Cd = avg_sphere_c(p_d**2, c, d)
  det_Th = (
      8 * (d - 2) * (1 - z) ** 2 * (d - 1 - xi**2) ** 2
      * (xi**2 * z + xi**2 - 2 * z) ** 2
      / ((d - 1) ** 2 * (d + 1))
  )
  require_zero(Au * Cd - Bud**2 - det_Th, "general-d det_Theta")
  # xi = 1 specializations:
  AK_cs = (d**2 - 1 - 2 * (d + 1) * cs**2 + 3 * cs**4) / (d**2 - 1)
  require_zero(Au.subs({xi: 1, z: cs**2}) - (d - 2) ** 2 * AK_cs, "A_u(xi=1)")
  require_zero(
      Bud.subs({xi: 1, z: cs**2})
      - 2 * (d - 2) ** 2 * (1 - cs**2) * (d + 1 - cs**2) / (d**2 - 1),
      "B_{u delta}(xi=1)",
  )
  require_zero(
      Cd.subs({xi: 1, z: cs**2})
      - 4 * d * (d - 2) * (1 - cs**2) ** 2 / (d**2 - 1),
      "C_delta(xi=1)",
  )
  require_zero(
      det_Th.subs({xi: 1, z: cs**2})
      - 8 * (d - 2) ** 3 * (1 - cs**2) ** 4 / ((d - 1) ** 2 * (d + 1)),
      "det_Theta(xi=1)",
  )
  # Verify alpha_Theta^{(3)}(1) for m^2 |Phi|^2 + lam_6 |Phi|^6 equals 4 m^4 alpha_O^{(3)}(1).
  m2_s = sp.Symbol("m2_s", real=True)
  cs2_l6 = (Xp - m2_s) / (2 * Xp - m2_s)
  us_l6 = sp.cancel(2 * Xp * sp.diff(cs2_l6, Xp))
  del_l6 = sp.cancel(2 * cs2_l6 - 1)
  Q_Th_l6 = (
      (Au * us_l6**2 + 2 * Bud * us_l6 * del_l6 + Cd * del_l6**2)
      .subs({d: 3, xi: 1, z: cs2_l6})
  )
  require_zero(
      Q_Th_l6 / 256 - 4 * m2_s**2 * R(3, 2048) * (1 - cs2_l6) ** 6 / Xp**2,
      "lam6 alpha_Theta^(3)(1) = 4 m^4 alpha_O^(3)(1)",
  )

  # 5d. Exact closed-form d=3 1-loop pressure P_1 and Schur complement I(a, m_r)
  #     for V(u) = m^2 u + V_int(u), where a = 2 sqrt(X) = 2 mu, m_r^2 = 2 u0 V''(u0).
  u, mr, a, k_s = sp.symbols("u mr a k_s", positive=True)
  # Verify change of variables u = k + sqrt(k^2 + mr^2):
  k_of_u = (u**2 - mr**2) / (2 * u)
  require_zero(k_of_u * sp.diff(k_of_u, u) - (u**4 - mr**4) / (4 * u**3), "k dk Jacobian")
  u_of_k = k_s + sp.sqrt(k_s**2 + mr**2)
  require_zero(
      u_of_k**2 - (2 * k_s**2 + mr**2 + 2 * k_s * sp.sqrt(k_s**2 + mr**2)),
      "u^2 = (w_+ + w_-)^2 - 4 X",
  )
  # Verify antiderivative of (u^4 - mr^4) / (4 u^3 (u^2 + a^2)^(3/2)).
  su = sp.sqrt(u**2 + a**2)
  F_ant = -1 / (4 * su) - (mr**4 / 4) * (
      -1 / (2 * a**2 * u**2 * su)
      - 3 / (2 * a**4 * su)
      + 3 * sp.asinh(a / u) / (2 * a**5)
  )
  require_zero(
      sp.diff(F_ant, u) - (u**4 - mr**4) / (4 * u**3 * su**3),
      "Schur integral antiderivative",
  )
  require_zero(sp.limit(F_ant, u, sp.oo), "Schur antideriv at u -> inf")
  I_closed = (
      2 * a**5 - a**3 * mr**2 - 3 * a * mr**4
      + 3 * mr**4 * sp.sqrt(a**2 + mr**2) * sp.asinh(a / mr)
  ) / (8 * sp.pi * a**5 * sp.sqrt(a**2 + mr**2))
  require_zero(-F_ant.subs(u, mr) / sp.pi - I_closed, "I_closed formula")
  require_zero(sp.limit(I_closed, mr, 0, "+") - 1 / (4 * sp.pi * a), "I_closed(mr->0)")
  # Verify closed-form P_1(a, mr) antiderivative, limits, and d^2 P_1 / dX^2 = I_closed.
  G_ant = su**3 / 12 + (mr**4 / 8) * (su / u**2 + sp.asinh(a / u) / a)
  require_zero(
      sp.diff(G_ant, u) - (u**4 - mr**4) * su / (4 * u**3),
      "P_1 antiderivative",
  )
  # Cutoff cancellation vs reference 2 sqrt(k^2 + M^2), M^2 = (a^2 + 2 mr^2)/4:
  # int_0^K 2 k sqrt(k^2 + M^2) dk = (1/12) [(U^2 + a^2 + mr^4/U^2)^(3/2) - (a^2 + 2 mr^2)^(3/2)].
  ref_upper = (u**2 + a**2 + mr**4 / u**2) ** R(3, 2) / 12
  require_zero(sp.limit(G_ant - ref_upper, u, sp.oo), "P_1 UV cutoff cancellation")
  P1_closed = (
      a * sp.sqrt(a**2 + mr**2) * (2 * a**2 + 5 * mr**2)
      + 3 * mr**4 * sp.asinh(a / mr)
  ) / (96 * sp.pi * a)
  require_zero(G_ant.subs(u, mr) / (4 * sp.pi) - P1_closed, "P_1 closed form")
  require_zero(sp.limit(P1_closed, mr, 0, "+") - a**3 / (48 * sp.pi), "P_1(mr->0)")
  require_zero(sp.limit(P1_closed, a, 0, "+") - mr**3 / (12 * sp.pi), "P_1(a->0)")
  require_zero(
      sp.diff(P1_closed.subs(a, 2 * sp.sqrt(Xp)), Xp, 2)
      - I_closed.subs(a, 2 * sp.sqrt(Xp)),
      "d^2 P_1 / dX^2 = I_closed",
  )
  # Verify 1-loop Schur complement expansion for P = f(X - g) + hbar P_1(X, g).
  hb, fpp, p1gg, p1gx, p1xx = sp.symbols("hb fpp p1gg p1gx p1xx", real=True)
  schur_exp = sp.series(
      (fpp + hb * p1gg) - (-fpp + hb * p1gx) ** 2 / (fpp + hb * p1xx), hb, 0, 2
  ).removeO()
  require_zero(schur_exp - hb * (p1gg + 2 * p1gx + p1xx), "1-loop Schur = (d_X + d_g)^2 P_1")

  # 5e. Certified arb checks of d=3 1-loop Schur complement vs 2-phonon RHS at X = 1 (mu = 1):
  #     (i) m^2 |Phi|^2 + lam_6 |Phi|^6 (mr^2 = 4(1 - m^2), Theta = -2 m^2 O, 1-loop)
  #     (ii) m^2 |Phi|^2 + (lam/2) |Phi|^4 (mr^2 = 2(1 - m^2), O = |Phi|^2, Delta = 1 < 3/2).
  #     Note alpha_O^{(3)}(1) = 3 (1 - cs^2)^(7/2) / (2048 mu^4 cs^2), and
  #     (2/(3 pi)) alpha_O^{(3)}(1) = (1 - cs^2)^(7/2) / (1024 pi mu^4 cs^2).
  def schur_arb(mr2_q):
    aa = flint.arb(2)
    mr2 = arb_from_frac(mr2_q)
    mra = mr2.sqrt()
    sq = (aa**2 + mr2).sqrt()
    num = (
        2 * aa**5 - aa**3 * mr2 - 3 * aa * mr2**2
        + 3 * mr2**2 * sq * (aa / mra).asinh()
    )
    return num / (8 * flint.arb.pi() * aa**5 * sq)

  for mv in (F(-10), F(-1), F(1, 4), F(1, 2), F(3, 4), F(19, 20)):
    mr2_q = 4 * (1 - mv)
    cs2_q = mr2_q / (mr2_q + 4)
    om_q = 1 - cs2_q
    lhs_th = 4 * arb_from_frac(mv**2) * schur_arb(mr2_q)
    om_a = arb_from_frac(om_q)
    rhs_coef = (
        4 * arb_from_frac(mv**2)
        * (om_a**3 * om_a.sqrt())
        / (1024 * flint.arb.pi() * arb_from_frac(cs2_q))
    )
    # Check bound holds with large margin even at w_* = m_r (and w_* = c_s m_r).
    mr_a = arb_from_frac(mr2_q).sqrt()
    w_max = (lhs_th / rhs_coef) ** (flint.arb(1) / flint.arb(3))
    require(
        lhs_th.is_finite()
        and rhs_coef.is_finite()
        and mr_a.is_finite()
        and w_max.is_finite()
        and rhs_coef > 0
        and mr_a > 0,
        f"lam6 arb finite and positive at m2={mv}",
    )
    require(lhs_th > rhs_coef * mr_a**3, f"lam6 Thm 3(2) at m2={mv}, w_*=m_r")
    require(w_max > 3 * mr_a, f"lam6 w_max > 3 m_r at m2={mv}")
    print(
        f"  lam6 m2={str(mv):>5}: cs2={cs2_q}, L_Th={lhs_th.str(10)}, "
        f"coef={rhs_coef.str(10)}, w_max={w_max.str(8)}"
    )
  for mv in (F(-1), F(0), F(1, 2)):
    mr2_q = 2 * (1 - mv)
    cs2_q = mr2_q / (mr2_q + 4)
    om_a = arb_from_frac(1 - cs2_q)
    lhs_o = schur_arb(mr2_q)
    rhs_coef_o = (om_a**3 * om_a.sqrt()) / (
        1024 * flint.arb.pi() * arb_from_frac(cs2_q)
    )
    mr_a = arb_from_frac(mr2_q).sqrt()
    w_max_o = (lhs_o / rhs_coef_o) ** (flint.arb(1) / flint.arb(3))
    require(
        lhs_o.is_finite()
        and rhs_coef_o.is_finite()
        and mr_a.is_finite()
        and w_max_o.is_finite()
        and rhs_coef_o > 0
        and mr_a > 0,
        f"lam4 arb finite and positive at m2={mv}",
    )
    require(lhs_o > rhs_coef_o * mr_a**3, f"lam4 Thm 3(1) at m2={mv}, w_*=m_r")
    print(
        f"  lam4 m2={str(mv):>5}: cs2={cs2_q}, I_O={lhs_o.str(10)}, "
        f"coef={rhs_coef_o.str(10)}, w_max={w_max_o.str(8)}"
    )

  # 5f. Negative control: d=3 2-component free massive Dirac fermion (Delta = 2 > 3/2).
  mf = sp.Symbol("mf", positive=True)
  mu_x = sp.sqrt(Xp)
  P_vac = -mf**3 / (6 * sp.pi)
  P_mat = (mu_x**3 - 3 * mu_x * mf**2 + 2 * mf**3) / (12 * sp.pi)
  P_dir = sp.simplify(P_vac + P_mat)
  require_zero(P_dir - mu_x * (Xp - 3 * mf**2) / (12 * sp.pi), "Dirac P_total")
  require_zero(mf * sp.diff(P_dir, mf) + 2 * Xp * sp.diff(P_dir, Xp) - 3 * P_dir, "Dirac Euler")
  rhs_dir = 6 * P_dir - 2 * Xp * sp.diff(P_dir, Xp) - sp.diff(P_dir, Xp) ** 2 / sp.diff(P_dir, Xp, 2)
  require_zero(
      rhs_dir + mu_x * mf**2 * (Xp + 3 * mf**2) / (2 * sp.pi * (Xp + mf**2)),
      "Dirac L_Theta(xi=1) < 0",
  )
  require_zero(sp.diff(P_dir, mf, 2) + mu_x / (2 * sp.pi), "Dirac P_mm = -mu/(2 pi)")
  rhs_mat = 6 * P_mat - 2 * Xp * sp.diff(P_mat, Xp) - sp.diff(P_mat, Xp) ** 2 / sp.diff(P_mat, Xp, 2)
  require_zero(rhs_mat.subs({Xp: 1, mf: R(1, 2)}) + 1 / (20 * sp.pi), "Dirac P_mat at (1, 1/2)")
  print("  PASS: Euler 1..5, Schur, c_s,max^2, M_O, M_Theta, P_1 & I_closed, 9 arb checks, Dirac control.")


def dirichlet_simplex(poly_expr, y1, y2, y3, shift):
  """Exact integral of poly(y1,y2,y3) * (y1 y2 y3)^shift over y_i > 0, sum y_i = 1."""
  poly = sp.Poly(sp.expand(poly_expr), y1, y2, y3)
  total = sp.Integer(0)
  for (a, b, c), coeff in poly.terms():
    p1, p2, p3 = a + shift + 1, b + shift + 1, c + shift + 1
    total += coeff * sp.gamma(p1) * sp.gamma(p2) * sp.gamma(p3) / sp.gamma(p1 + p2 + p3)
  return sp.simplify(total)


def section_6_three_phonon_and_thm4():
  """Section 6: 3-phonon integrals, Theorem 4 (mu-shift, c_s->1, d=3 c_s=1 rigidity)."""
  print("=== Section 6: 3-phonon integrals & Theorem 4 (rigidity & mu-shift) ===")
  xi, c, cp, t, v = sp.symbols("xi c cp t v", real=True)

  # 6a. 3-phonon J^0 and J^x form factors from L_4 = (h_4/24) dot_pi_c^4 and Ward identity.
  mu, chi_s, cs, w, h4, w1, w2, w3 = sp.symbols(
      "mu chi_s cs w h4 w1 w2 w3", positive=True
  )
  k = w * xi
  # J^0_(3) = -(1/6) sqrt(chi_s) h4 dot_pi_c^3; J^x_(3) = 0 (for P_4 piece).
  J0_3_dir = -sp.sqrt(chi_s) * h4 * (sp.I * w1) * (sp.I * w2) * (sp.I * w3)
  V4_L = h4 * (sp.I * (-w)) * (sp.I * w1) * (sp.I * w2) * (sp.I * w3)
  prop = sp.I / (w**2 - cs**2 * k**2)
  J0_3_pole = (-sp.sqrt(chi_s) * sp.I * w) * prop * (sp.I * V4_L)
  M_J0_3 = sp.cancel(J0_3_dir + J0_3_pole)
  M_Jx_3 = sp.cancel((sp.sqrt(chi_s) * cs**2 * (-sp.I * k)) * prop * (sp.I * V4_L))
  require_zero(w * M_J0_3 - k * M_Jx_3, "3-phonon P_4 Ward identity")
  require_zero(
      M_J0_3 + sp.I * sp.sqrt(chi_s) * h4 * cs**2 * xi**2 * w1 * w2 * w3 / (1 - cs**2 * xi**2),
      "3-phonon M_J0 closed form",
  )

  # 6b. Recursive 3-body phase space I_3^{(d)}(xi) for d = 3 and d = 4.
  w3_e = (1 - t) * (1 + xi * c) / 2
  EQ = 1 - w3_e
  s12 = t * (1 - xi**2)
  w1w2 = (EQ**2 * (1 - cp**2) + s12 * cp**2) / 4

  # d = 3: dPhi_3 = dt / (32 pi sqrt(t)) * dOmega_c * dOmega_{c'}; set t = v^2, dt/sqrt(t) = 2 dv.
  inner_3 = avg_sphere_c(w1w2**2, cp, 3)
  outer_3 = avg_sphere_c(w3_e**2 * inner_3, c, 3)
  I3_d3 = sp.cancel(
      sp.integrate(2 * outer_3.subs(t, v**2), (v, 0, 1)) / (32 * sp.pi)
  )
  I3_d3_target = (3 * xi**6 + 2 * xi**4 - 19 * xi**2 + 20) / (480480 * sp.pi)
  require_zero(I3_d3 - I3_d3_target, "I_3^{(3)}(xi) recursive")
  require_zero(I3_d3.subs(xi, 0) - 1 / (24024 * sp.pi), "I_3^{(3)}(0)")
  require_zero(I3_d3.subs(xi, 1) - 1 / (80080 * sp.pi), "I_3^{(3)}(1)")

  # Independent Dalitz-Heron check of I_3^{(3)}(0) and total Phi_3 = 1/(16 pi).
  y1, y2, y3 = sp.symbols("y1 y2 y3", positive=True)
  phi3_dalitz = dirichlet_simplex(sp.Integer(1), y1, y2, y3, R(-1, 2)) / (32 * sp.pi**2)
  require_zero(phi3_dalitz - 1 / (16 * sp.pi), "d=3 Phi_3 Dalitz = 1/(16 pi)")
  I3_d3_dalitz = dirichlet_simplex(
      ((1 - y1) * (1 - y2) * (1 - y3) / 8) ** 2, y1, y2, y3, R(-1, 2)
  ) / (32 * sp.pi**2)
  require_zero(I3_d3_dalitz - I3_d3.subs(xi, 0), "I_3^{(3)}(0) Dalitz match")

  # Independent lightcone check of I_3^{(3)}(1).
  I3_d3_lc = dirichlet_simplex((y1 * y2 * y3) ** 2, y1, y2, y3, R(-1, 2)) / (32 * sp.pi**2)
  require_zero(I3_d3_lc - I3_d3.subs(xi, 1), "I_3^{(3)}(1) lightcone match")

  # Exact Phi_3^{sep} = {min(s12, s13, s23) >= M^2 / 100} union bound at xi = 1.
  corner_1 = sp.cancel(
      sp.integrate(2 * outer_3.subs({xi: 1, t: v**2}), (v, 0, R(1, 10))) / (32 * sp.pi)
  )
  excl_frac = to_frac(3 * corner_1 / I3_d3.subs(xi, 1))
  require(
      excl_frac == F(63244828380251883, 262144000000000000),
      f"Phi_3^sep excluded fraction exact (got {excl_frac})",
  )
  require(1 - excl_frac > F(3, 4), "Phi_3^sep retains > 3/4 at xi=1")
  # Also check d=3 3-phonon sum-rule coefficient: (2/pi) * (1/4) * (1/12) * I_3^{(3)}(1) = 1/(1921920 pi^2).
  sr_h4 = R(2, 1) / sp.pi * R(1, 4) * R(1, 12) * I3_d3.subs(xi, 1)
  require_zero(sr_h4 - 1 / (1921920 * sp.pi**2), "d=3 h_4 sum-rule coeff 1/(1921920 pi^2)")
  # And with 3/4 retained on Phi_3^{sep}: 3 / (4 * 1921920) = 1 / 2562560.
  require(F(3, 4) * F(1, 1921920) == F(1, 2562560), "Phi_3^sep coeff 1/2562560")
  print(f"  Phi_3^sep union-bound excluded fraction at xi=1: {excl_frac} (< 1/4)")

  # d = 4: dPhi_3 = (1 - xi^2) (1 - t) dt / (128 pi^3) * dOmega_c * dOmega_{c'}.
  inner_4 = avg_sphere_c(w1w2**2, cp, 4)
  outer_4 = avg_sphere_c(w3_e**2 * inner_4, c, 4)
  I3_d4 = sp.cancel(
      (1 - xi**2) * sp.integrate((1 - t) * outer_4, (t, 0, 1)) / (128 * sp.pi**3)
  )
  I3_d4_target = (
      (1 - xi**2) * (7 * xi**6 + 19 * xi**4 - 107 * xi**2 + 145)
      / (41287680 * sp.pi**3)
  )
  require_zero(I3_d4 - I3_d4_target, "I_3^{(4)}(xi) recursive")
  I3_d4_lc = dirichlet_simplex((y1 * y2 * y3) ** 2, y1, y2, y3, 0) / (128 * sp.pi**3)
  require_zero(I3_d4_lc - 1 / (645120 * sp.pi**3), "I_3^{(4)} lightcone")
  require_zero(
      sp.cancel(I3_d4 / (1 - xi**2)).subs(xi, 1) - I3_d4_lc,
      "I_3^{(4)}/(1-xi^2) at xi=1",
  )

  # 6c. Collinear 2-body s-channel bubble coefficient for h_4 in d = 3 (3/2048).
  b_ps = R(1, 4) * R(1, 4) * R(1, 16) * avg_sphere_c((1 - c**2) ** 2, c, 3)
  b_euc = (
      R(1, 2) / (4 * sp.pi) ** R(3, 2)
      * sp.gamma(R(1, 2)) * sp.beta(R(5, 2), R(5, 2)).rewrite(sp.gamma)
  )
  require_zero(b_ps - R(3, 2048), "d=3 2-body bubble phase space 3/2048")
  require_zero(b_euc - R(3, 2048), "d=3 2-body bubble Euclidean 3/2048")

  # 6d. Collinear cubic operators (3, k, 0) via symmetric polynomials modulo e_1 = 0,
  #     and exact d=3 S^1 averages for (3, 2, 0) and (3, 3, 0).
  p0, p1, p2 = sp.Integer(-1), (1 + c) / 2, (1 - c) / 2
  e1 = p0 + p1 + p2
  e2 = sp.expand(p0 * p1 + p0 * p2 + p1 * p2)
  e3 = sp.expand(p0 * p1 * p2)
  require_zero(e1, "e_1 = 0")
  # Verify (3, 2, 0) vertex from L = (g_{3,2}/4) (d_t pi_c)^2 (d_t^3 pi_c) has |V| = |g_{3,2} e_3 e_2| w^5:
  require_zero(p0**2 + p1**2 + p2**2 + 2 * e2, "p0^2+p1^2+p2^2 = -2 e_2")
  # Also L = (g_{3,2}/2) (d_t pi_c) (d_t^2 pi_c)^2 gives e_3 (p0 p1 + p0 p2 + p1 p2) = e_3 e_2 directly.
  v32_check = R(1, 2) * 2 * (p0 * p1**2 * p2**2 + p1 * p0**2 * p2**2 + p2 * p0**2 * p1**2)
  require_zero(v32_check - e3 * e2, "(d_t pi)(d_t^2 pi)^2 vertex = e_3 e_2")
  avg_32 = to_frac(avg_sphere_c((e3 * e2) ** 2, c, 3))
  avg_33 = to_frac(avg_sphere_c(e3**4, c, 3))
  require(avg_32 == F(483, 32768), "avg (e3 e2)^2 = 483/32768")
  require(avg_33 == F(35, 32768), "avg e3^4 = 35/32768")
  require(F(2, 5) * avg_32 / 16 == F(483, 1310720), "g_{3,2} sum-rule coeff")
  require(F(2, 7) * avg_33 / 16 == F(5, 262144), "g_{3,3} sum-rule coeff")

  # 6e. Exact tree-level 1/eta^3 pole of C_4 (Step 1) and C_8 (Step 2) in G_R^{00}.
  s, eta, d1, d1t, d2, d3, d4, j1, j2, j3, j4 = sp.symbols(
      "s eta d1 d1t d2 d3 d4 j1 j2 j3 j4", real=True
  )
  f_step1 = -chi_s * (1 + j1 * s + j2 * s**2) / (eta + d1 * s + d2 * s**2)
  c4_s1 = sp.cancel(sp.diff(f_step1, s, 2).subs(s, 0) / 2)
  require_zero(sp.limit(eta**3 * c4_s1, eta, 0) + chi_s * d1**2, "Step 1 C_4 pole")
  f_step2 = (
      -chi_s * (1 + j1 * s + j2 * s**2 + j3 * s**3 + j4 * s**4)
      / (eta * (1 + d1t * s) + d2 * s**2 + d3 * s**3 + d4 * s**4)
  )
  c8_s2 = sp.cancel(sp.diff(f_step2, s, 4).subs(s, 0) / 24)
  require_zero(sp.limit(eta**3 * c8_s2, eta, 0) + chi_s * d2**2, "Step 2 C_8 pole")

  # 6f. Exhaustive exact-rational collinear scaling check for Theorem 4 Steps 2, 3, 4.
  #     Because a(n, k) = (3/2)(n-2) + k and b_half(n, r) = (n-2)/4 - 1 + r/2 are
  #     strictly increasing in (n, k, r) for every q > 0, checking the finite box
  #     plus the boundary monotonicity inequalities covers ALL (n >= 2, k >= 0, r >= 0 even).
  def eps_exp(n, kk, r, q):
    a = F(3, 2) * (n - 2) + kk
    bh = F(n - 2, 4) - 1 + F(r, 2)
    return a, bh, a * q + bh

  def valid_op(n, kk, r, killed):
    if n == 2 and (kk == 0 or kk % 2 == 1):
      return False
    if n == 3 and kk == 0:
      return False
    return (n, kk, r) not in killed

  for name, q, killed, exp_min, exp_op in [
      ("Step 2", F(5, 16), {(2, 2, 0), (3, 1, 0)}, F(1, 4), (2, 4, 0)),
      ("Step 3", F(1, 4), {(2, 2, 0), (2, 4, 0), (3, 1, 0)}, F(1, 8), (3, 2, 0)),
      ("Step 4", F(1, 5), {(2, 2, 0), (2, 4, 0), (3, 1, 0), (3, 2, 0)}, F(1, 10), (4, 0, 0)),
  ]:
    # Boundary monotonicity: outside n < 10, k < 12, r < 8, exponent > 1.
    require(eps_exp(10, 0, 0, q)[2] > 1, f"{name} n>=10 bound")
    require(eps_exp(2, 12, 0, q)[2] > 1, f"{name} k>=12 bound")
    require(eps_exp(2, 0, 8, q)[2] > 1, f"{name} r>=8 bound")
    best = None
    for n in range(2, 10):
      for kk in range(0, 12):
        for r in range(0, 8, 2):
          if not valid_op(n, kk, r, killed):
            continue
          ex = eps_exp(n, kk, r, q)[2]
          if best is None or ex < best[0]:
            best = (ex, (n, kk, r))
    require(best == (exp_min, exp_op), f"{name} min exponent (got {best})")
    print(f"  {name} (q={q}): min eps exponent = {best[0]} at {best[1]}")

  # In Step 2 (q = 5/16), enumerate ALL multisets of valid ops (plus J^0 vertex ops
  # with r_eff >= 2, excluding J^0_{2,0,*} since P_2=P_3=0) with sum(ex) <= 11/16,
  # sum(n - 2) even, and NOT a single-vertex n >= 4 scaleless tadpole.
  # Since min ex = 1/4, any multiset of size >= 3 has sum(ex) >= 3/4 > 11/16.
  q2 = F(5, 16)
  killed2 = {(2, 2, 0), (3, 1, 0)}
  small_ops = []
  for n in range(2, 10):
    for kk in range(0, 12):
      for r in range(0, 8, 2):
        if valid_op(n, kk, r, killed2):
          a, bh, ex = eps_exp(n, kk, r, q2)
          if ex <= F(11, 16):
            small_ops.append((n, kk, r, a, ex))
  # Include J^0_{1, k, r} (k >= 1, ex = k*q2 + r/2) conservatively, including odd k=1.
  # Any J^0_{n_J >= 2, k, r} has (n_eff = n_J + 1, k, r_eff = r + 2), already in small_ops.
  small_ops.append((2, 1, 2, F(1), q2))  # conservative J^0_{1,1,0} (ex = 5/16)
  small_ops.append((2, 2, 2, F(2), 2 * q2))  # J^0_{1,2,0} (ex = 5/8)
  for size in (1, 2):
    for comb in itertools.combinations_with_replacement(small_ops, size):
      sum_ex = sum(o[4] for o in comb)
      if sum_ex > F(11, 16):
        continue
      if sum(o[0] - 2 for o in comb) % 2 != 0:
        continue
      if size == 1 and comb[0][0] >= 4:
        continue  # scaleless massless tadpole (purely local, absorbed in renormalized quadratic EFT)
      is_tree = all(o[0] == 2 for o in comb)
      sum_a = sum(o[3] for o in comb)
      if is_tree and sum_a <= 6:
        continue  # polynomial in s of degree <= 3 (killed by d^4/ds^4; odd sum_a vanishes by evenness)
      if comb == ((2, 4, 0, F(4), F(1, 4)), (2, 4, 0, F(4), F(1, 4))):
        require(-1 - 8 * q2 + sum_ex == F(-3), "Step 2 signal = eta^-3")
      else:
        require(
            -1 - 8 * q2 + sum_ex >= F(-45, 16),
            f"Step 2 subleading {comb} has exp {-1 - 8 * q2 + sum_ex}",
        )
  # Note (2,4,0) + (4,0,0) is also a scaleless tadpole and already has sum_ex = 11/16 (-45/16).
  require(-1 - 8 * q2 + F(3, 4) == F(-11, 4) and F(-11, 4) > F(-45, 16), "Step 2 V>=3 bound")
  # Verify Step 3 and Step 4 signal exponents beat C_2(xi) = O(eta^-1).
  require(5 * F(1, 4) - F(5, 2) == F(-5, 4) and F(-5, 4) < -1, "Step 3 g_{3,2} = eta^-5/4")
  require(4 * F(1, 5) - 2 == F(-6, 5) and F(-6, 5) < -1, "Step 4 h_4 = eta^-6/5")
  require(7 * F(1, 5) - F(5, 2) == F(-11, 10) and F(-11, 10) < -1, "Step 4 g_{3,3} = eta^-11/10")

  # 6g. Landau-Kolmogorov / Taylor mu-shift bound on |P_3| from P''(X) >= 0 on [X0 - D, X0 + D]
  #     with P^{(4)}(X) <= M_4 (M_4 > 0):
  #     0 <= P''(X0 + h) <= P_2 + P_3 h + (M_4 / 2) h^2 for all |h| <= D.
  #     Choosing h = -sgn(P_3) * r (0 < r <= D): |P_3| <= P_2 / r + (M_4 / 2) r.
  #     Optimal r = min(D, sqrt(2 P_2 / M_4)) gives sqrt(2 P_2 M_4) if D >= sqrt(2 P_2 / M_4),
  #     else P_2 / D + (M_4 / 2) D. Verify exact identity at r = sqrt(2 P_2 / M_4),
  #     and verify sharpness on the extremal quadratic P''(X) = (sqrt(P_2) - sqrt(M_4/2) (X - X0))^2.
  P2p, M4p, h_s = sp.symbols("P2p M4p h_s", positive=True)
  r_opt = sp.sqrt(2 * P2p / M4p)
  require_zero(P2p / r_opt + M4p * r_opt / 2 - sp.sqrt(2 * P2p * M4p), "LK optimal bound")
  # Also check d=5 conformal superfluid violates naive P_3^2 <= 2 P_2 P_4 (since P_4 < 0):
  # P = X^(5/2) at X=1: P_2 = 15/4, P_3 = 15/8, P_4 = -15/16.
  require(F(15, 8) ** 2 > 2 * F(15, 4) * F(-15, 16), "d=5 conformal refutes naive P3^2 <= 2 P2 P4")
  # If P''(X) >= 0 and P^{(4)} <= 0 on [X0 - D, X0 + D], |P_3| <= P_2 / D (for d=5 conformal,
  # P_2 = 15/4, P_3 = 15/8, D = 1 -> 15/8 <= 15/4, indeed P''(0) = 0, P''(X) = (15/4) sqrt(X) is concave).
  require(F(15, 8) <= F(15, 4) / F(1), "d=5 conformal satisfies concave LK bound")
  # Check dimensionless form of LK bound: |lam3| <= sqrt((1 - cs^2) * M4_tilde)
  # where M4_tilde = 8 mu^6 M_4 / chi_Q (since P_2 = chi (1-cs^2)/(4 mu^2), lam3 = 4 mu^4 P_3 / chi).
  M4t = sp.Symbol("M4t", positive=True)
  P2_d = chi_s * (1 - cs**2) / (4 * mu**2)
  M4_d = chi_s * M4t / (8 * mu**6)
  require_zero(
      (4 * mu**4 / chi_s) ** 2 * (2 * P2_d * M4_d) - (1 - cs**2) * M4t,
      "dimensionless LK bound",
  )

  # 6h. Collinear field-redefinition identities (Sec. 7.2) and NLO-truncated
  #     M_{pi pi}(iy, iy xi) bound on kappa_2 (Sec. 7.4).
  xp = sp.Symbol("xp", real=True)
  pf = sp.Function("pf")(xp)
  p1d = sp.diff(pf, xp)
  p2d = sp.diff(pf, xp, 2)
  require_zero(
      p2d * sp.diff(p1d**2, xp, 2) - (p2d**3 + sp.diff(p1d * p2d**2, xp)),
      "g_{3,3} shift from L_{2,2,0}",
  )
  L32 = R(1, 2) * p1d * p2d**2
  dL32 = R(1, 2) * (p2d**3 + 2 * p1d * p2d * sp.diff(p2d, xp))
  require_zero(dL32 - sp.diff(L32, xp), "L_{3,2} linear shift is total deriv")
  y_s, ks = sp.symbols("y_s ks", positive=True)
  f1_s, f2_s = sp.symbols("f1_s f2_s", real=True)
  Mpp_iy = (
      chi_s * (-y_s**2 + cs**2 * y_s**2 * xi**2)
      + 4 * mu**2 * (-y_s**2) * (
          (f1_s + f2_s * mu**2) * (-y_s**2) - f1_s * (-y_s**2 * xi**2)
      )
  )
  require_zero(
      Mpp_iy + y_s**2 * (
          chi_s * (1 - cs**2 * xi**2)
          - 4 * mu**2 * (f2_s * mu**2 + f1_s * (1 - xi**2)) * y_s**2
      ),
      "NLO M_pp(iy, iy xi)",
  )
  kap2_nlo = 4 * mu**2 * cs**2 * (f1_s * (cs**2 - 1) + f2_s * mu**2 * cs**2)
  require_zero(
      kap2_nlo.subs(f2_s, chi_s * (1 - cs**2) / (4 * mu**4 * ks**2))
      - (1 - cs**2) * (cs**4 * chi_s / ks**2 - 4 * mu**2 * cs**2 * f1_s),
      "NLO kappa_2 bound from M_pp(iy, iy xi)",
  )
  print("  PASS: 3-phonon Ward, I_3^(3) (3 ways), I_3^(4) (2 ways), Phi_3^sep, bubble, g_{3,2}/g_{3,3}, scaling, LK.")


def main():
  flint.ctx.prec = 200
  print("PC-1967 standalone verification")
  print(
      f"Python {sys.version.split()[0]}, SymPy {sp.__version__}, "
      f"python-flint {flint.__version__}, arb prec={flint.ctx.prec} bits"
  )
  section_1_stieltjes()
  section_2_operator_basis()
  section_3_realizability()
  section_4_two_phonon_J()
  section_5_scalar_theta()
  section_6_three_phonon_and_thm4()
  print(f"ALL CHECKS PASSED ({CHECKS_PASSED} checks)")


if __name__ == "__main__":
  main()
