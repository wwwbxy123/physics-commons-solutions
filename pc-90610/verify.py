#!/usr/bin/env python3
"""Independent exact and certified-interval check for PC-90610 (PROOF.md).

The proof of Theorem 1.1 in PROOF.md is purely analytic and does not rely on
computer-assisted bounds. This script independently checks:
  (a) Sections 2, 3.2, 3.4: lattice/dual-lattice, (s, q) bijection, neighbor
      table, Lemma 3.2 graph-distance bounds on a finite box, Lemma 2.2(1)
      sign symmetries, Lemma 2.3 reflection identities, and G(M, q_0).
  (b) Sections 4, 5: Lemma 4.1 gauged 4x4 recurrence (M_+, M_0, M_-), parity
      commutation, Lemma 4.2 duality and parity doubling, Lemma 4.3 Riccati
      step, (5.1)-(5.2), G_0 gauge conjugation, and (5.4) expansion.
  (c) Section 6: Lemma 6.1 (6.2)-(6.6), certified sample check of (6.5),
      WKB basis P(t) in (6.7), Lemma 6.3 multiplier identity, and Lemma 6.4
      resolvent identity and Prop 6.5 off-diagonal cancellation.
  (d) Section 7: Regime 1 (0 < mu < kappa) midpoint algebra, (7.1),
      beta_+(1/2, eta), both resonant cross-terms, and Wronskian prefactor.
  (e) Section 8: Regime 2 (mu = kappa) rank-one algebra, (8.3), (8.7),
      gluing, pi-periodicity, Lambda_{N-1}, exact P_21'(0), and certified
      acb checks of Lemma 8.1 (8.1) (with rigorous tail bound) and I(p),
      plus Lemma 8.2 (8.5)-(8.6) at sample parameters.
  (f) Section 9: Regime 3 (mu > kappa) null-vector basis (9.7)-(9.10),
      P_J(t), q_+(0), shearing matrix S_sh(t), z_sigma(t), Lemma 9.1 Airy
      phases/arc angles/Wronskian/(9.2)-(9.4) (certified acb), Lemma 9.2
      (9.5)-(9.6) (symbolic + certified acb.integral with rigorous tail),
      Step 4 basis matching, Step 6 phase cancellation and prefactor, and
      Step 1 nonvanishing algebra.
  (g) All explicit elementary numerical inequalities and exponent identities
      in PROOF.md (exact Fraction and certified arb).

Uses only exact integer/rational arithmetic, SymPy symbolic arithmetic, and
python-flint arb/acb interval arithmetic. Contains no floating-point
arithmetic, no assert statements, and no file I/O.

Usage:
  python -I -B -O verify.py [--prec BITS]
"""

import argparse
from collections import deque
from fractions import Fraction
import sys
import time

import flint
from flint import acb, acb_mat, arb, ctx
import sympy as sp

R = sp.Rational
I_SP = sp.I
SQ3_SP = sp.sqrt(3)
SQ2_SP = sp.sqrt(2)
OMEGA = R(-1, 2) + I_SP * SQ3_SP / 2
OMEGA_BAR = R(-1, 2) - I_SP * SQ3_SP / 2
EP3 = R(1, 2) + I_SP * SQ3_SP / 2
EM3 = R(1, 2) - I_SP * SQ3_SP / 2

I2 = sp.eye(2)
SIG1 = sp.Matrix([[0, 1], [1, 0]])
SIG2 = sp.Matrix([[0, -I_SP], [I_SP, 0]])
SIG3 = sp.Matrix([[1, 0], [0, -1]])
JB = sp.Matrix([[0, 1], [-1, 0]])


class Checker:
  """Tracks named verification checks without using assert."""

  def __init__(self):
    self.passed = 0
    self.failed = 0
    self.failures = []

  def require(self, name, cond):
    if cond is True:
      self.passed += 1
    else:
      self.failed += 1
      self.failures.append(name)
      print(f"  FAIL: {name}")

  @staticmethod
  def _is_zero(expr):
    val = sp.expand(sp.cancel(sp.expand(expr)))
    if val == 0:
      return True
    val2 = sp.expand(sp.cancel(sp.expand(sp.expand_trig(expr).rewrite(sp.exp))))
    if val2 == 0:
      return True
    val3 = sp.expand(sp.cancel(sp.expand(sp.expand_complex(val2))))
    if val3 == 0:
      return True
    return sp.simplify(val2) == 0

  def zero(self, name, expr):
    self.require(name, self._is_zero(expr))

  def mat_zero(self, name, mat):
    ok = True
    for i in range(mat.rows):
      for j in range(mat.cols):
        if not self._is_zero(mat[i, j]):
          ok = False
          break
      if not ok:
        break
    self.require(name, ok)

  def arb_lt(self, name, lhs, rhs):
    self.require(name, lhs.is_finite() and rhs.is_finite() and bool(lhs < rhs))

  def arb_le(self, name, lhs, rhs):
    self.require(name, lhs.is_finite() and rhs.is_finite() and bool(lhs <= rhs))

  def acb_contains_zero(self, name, z, max_rad):
    self.require(
        name,
        z.is_finite()
        and max_rad.is_finite()
        and bool(z.contains(0))
        and bool(abs(z) < max_rad),
    )


def ab_of_sq(s, q):
  if (s + q) % 2 == 1:
    ab = 3 * q - 1
    layer = 1
  else:
    ab = 3 * q - 2
    layer = 2
  return (ab - s) // 2, (ab + s) // 2, layer


def sq_of_ab(a, b):
  mod = (a + b) % 3
  if mod == 2:
    return b - a, (a + b + 1) // 3, 1
  if mod == 1:
    return b - a, (a + b + 2) // 3, 2
  return None


def check_sec2_3(ck):
  start = ck.passed
  # Lemma 2.1: dual lattice and fundamental cell area
  a, b, m, n = sp.symbols("a b m n", real=True)
  K = R(4, 3) * sp.pi
  G0 = (a + b * OMEGA) * K
  ck.zero("L2.1 <1, G0>", sp.re(G0) - R(2, 3) * sp.pi * (2 * a - b))
  ck.zero(
      "L2.1 <omega, G0>",
      sp.re(OMEGA * sp.conjugate(G0)) - R(2, 3) * sp.pi * (2 * b - a),
  )
  ck.zero("L2.1 inv a", (2 * (2 * m + n) - (m + 2 * n)) - 3 * m)
  ck.zero("L2.1 inv b", (2 * (m + 2 * n) - (2 * m + n)) - 3 * n)
  ck.zero("L2.1 |Omega|", sp.im(OMEGA) - SQ3_SP / 2)
  ck.zero("L2.1 1+omega=e^{i pi/3}", 1 + OMEGA - EP3)
  ck.zero("L2.1 omega-1=i sqrt(3) e^{i pi/3}", OMEGA - 1 - I_SP * SQ3_SP * EP3)
  ck.zero("L2.1 omega^2=-1-omega", OMEGA**2 - (-1 - OMEGA))
  ck.zero("L2.1 |a+b omega|^2", (a + b * OMEGA) * (a + b * OMEGA_BAR) - (a**2 - a * b + b**2))

  # P e^{i<z, rK>} = r K e^{i<z, rK>}
  x, y, rx, ry = sp.symbols("x y rx ry", real=True)
  pw = sp.exp(I_SP * K * (x * rx + y * ry))
  P_pw = -I_SP * (sp.diff(pw, x) + I_SP * sp.diff(pw, y))
  ck.zero("L2.1 P plane wave", P_pw / pw - (rx + I_SP * ry) * K)

  # Lemma 2.2(1): sign symmetries
  P_s, U_p, U_m, V_p, V_m, al, lam, k1, k2 = sp.symbols(
      "P_s U_p U_m V_p V_m al lam k1 k2"
  )
  D_al = sp.Matrix([[P_s, al * U_p], [al * U_m, P_s]])
  W_m = sp.Matrix([[0, V_p], [V_m, 0]])
  ck.mat_zero("L2.2 Sigma D_al Sigma", SIG3 * D_al * SIG3 - D_al.subs(al, -al))
  ck.mat_zero("L2.2 Sigma W Sigma", SIG3 * W_m * SIG3 + W_m)
  H_blk = sp.Matrix([[lam * V_p, k2], [k1, lam * V_p]])
  ck.mat_zero(
      "L2.2 diag(I,-I) H diag(I,-I)",
      SIG3 * H_blk * SIG3 + H_blk.subs(lam, -lam),
  )

  # Lemma 2.3: omega * conj(d_ell) permutation and Q_G identities
  ds = [sp.Integer(1), OMEGA, OMEGA**2]
  ck.zero("L2.3 omega conj(d0)=d1", OMEGA * sp.conjugate(ds[0]) - ds[1])
  ck.zero("L2.3 omega conj(d1)=d0", OMEGA * sp.conjugate(ds[1]) - ds[0])
  ck.zero("L2.3 omega conj(d2)=d2", OMEGA * sp.conjugate(ds[2]) - ds[2])
  ck.zero("L2.3 omega conj(a+b w)=b+a w", OMEGA * (a + b * OMEGA_BAR) - (b + a * OMEGA))
  for i in range(3):
    for j in range(3):
      diff = ds[i] - ds[j]
      nsq = sp.expand(diff * sp.conjugate(diff))
      ck.require(f"L3.2 |d{i}-d{j}|^2", nsq == (0 if i == j else 3))

  # (s, q) bijection, neighbor table, r(s, q) formula, and G(M, q0)
  d_ab = [(1, 0), (0, 1), (-1, -1)]
  bij_ok = True
  nbr_ok = True
  for s in range(-10, 11):
    for q in range(-8, 9):
      ai, bi, lay = ab_of_sq(s, q)
      if sq_of_ab(ai, bi) != (s, q, lay):
        bij_ok = False
      if ai * ai - ai * bi + bi * bi < 1:
        bij_ok = False
      if lay == 1:
        exp_nbrs = [(s + 1, q, 2), (s - 1, q, 2), (s, q + 1, 2)]
        got_nbrs = [sq_of_ab(ai - da, bi - db) for da, db in d_ab]
      else:
        exp_nbrs = [(s - 1, q, 1), (s + 1, q, 1), (s, q - 1, 1)]
        got_nbrs = [sq_of_ab(ai + da, bi + db) for da, db in d_ab]
      if got_nbrs != exp_nbrs:
        nbr_ok = False
  ck.require("S3.2 (s,q) bijection on [-10,10]x[-8,8]", bij_ok)
  ck.require("S3.2 r(1,0) = -1 in L_1", ab_of_sq(1, 0) == (-1, 0, 1))
  ck.require("S3.2 neighbor table on [-10,10]x[-8,8]", nbr_ok)

  # Symbolic r(s, q) and G(M, q0)
  s_sym, q_sym, M_sym, q0_sym = sp.symbols("s q M q0", real=True)
  for shift in (-1, -2):
    ab_s = 3 * q_sym + shift
    r_expr = ((ab_s - s_sym) / 2) + ((ab_s + s_sym) / 2) * OMEGA
    ck.zero(
        f"S3.2 r(s,q) shift={shift}",
        r_expr - EP3 * (ab_s / 2 + I_SP * SQ3_SP * s_sym / 2),
    )
  aG = (3 * q0_sym + M_sym) / 2
  bG = (3 * q0_sym - M_sym) / 2
  G_expr = aG + bG * OMEGA
  ck.zero(
      "S3.4 G(M,q0) formula",
      G_expr - EP3 * (R(3, 2) * q0_sym - I_SP * SQ3_SP * M_sym / 2),
  )
  ck.zero(
      "S3.4 |G(M,q0)|^2",
      G_expr * sp.conjugate(G_expr) - (R(3, 4) * M_sym**2 + R(9, 4) * q0_sym**2),
  )
  Gp_expr = -OMEGA * sp.conjugate(G_expr)
  ck.zero("S3.4 G(M,q0)' = G(M,-q0)", Gp_expr - G_expr.subs(q0_sym, -q0_sym))
  ck.zero("L2.3 omega conj(G') = -G", OMEGA * sp.conjugate(Gp_expr) + G_expr)
  ck.zero("L2.3 conj(G') = -omega_bar G", sp.conjugate(Gp_expr) + OMEGA_BAR * G_expr)

  g_shift_ok = True
  for Mv, q0v in [(4, 0), (5, 1), (6, -2), (7, 3)]:
    aGv, bGv = (3 * q0v + Mv) // 2, (3 * q0v - Mv) // 2
    for s in range(-3, 4):
      for q in range(-3, 4):
        ai, bi, lay = ab_of_sq(s, q)
        if sq_of_ab(ai + aGv, bi + bGv) != (s - Mv, q + q0v, lay):
          g_shift_ok = False
        if sq_of_ab(bi + bGv, ai + aGv) != (Mv - s, q + q0v, lay):
          g_shift_ok = False
  ck.require("S3.4/L4.2 r+G and omega conj(r+G)", g_shift_ok)

  # Lemma 3.2: exact BFS from (1, 0) on padded box (max d <= 30 for |s|<=10, |q|<=8)
  s_pad, q_pad = 35, 35
  dist = {(1, 0): 0}
  dq = deque([(1, 0)])
  while dq:
    s, q = dq.popleft()
    dv = dist[(s, q)]
    if dv >= 30:
      continue
    if (s + q) % 2 == 1:
      nbrs = ((s + 1, q), (s - 1, q), (s, q + 1))
    else:
      nbrs = ((s - 1, q), (s + 1, q), (s, q - 1))
    for ns, nq in nbrs:
      if (ns, nq) not in dist and abs(ns) <= s_pad and abs(nq) <= q_pad:
        dist[(ns, nq)] = dv + 1
        dq.append((ns, nq))
  sq3 = arb(3).sqrt()
  l32_ok = True
  for s in range(-10, 11):
    for q in range(-8, 9):
      if (s, q) not in dist:
        l32_ok = False
        break
      dv = dist[(s, q)]
      ai, bi, _ = ab_of_sq(s, q)
      r_abs = arb(ai * ai - ai * bi + bi * bi).sqrt()
      dr_abs = arb((ai + 1) ** 2 - (ai + 1) * bi + bi * bi).sqrt()
      if not (
          dv <= abs(s - 1) + 2 * abs(q) + 1
          and abs(s - 1) + abs(q) <= dv
          and bool(dr_abs <= sq3 * dv / 2 + 1)
          and bool(r_abs <= sq3 * dv / 2 + 2)
          and bool(arb(dv) <= 3 * r_abs + 4)
      ):
        l32_ok = False
        break
  ck.require("L3.2 BFS distance bounds on [-10,10]x[-8,8]", l32_ok)

  # Lemma 2.3 exact operator action on a finite periodic-free support (interior)
  al_s = sp.Symbol("al", real=True)
  # Check Q A_0 Q = omega B_0 and Q W Q = -W on basis vector e_{r0} and Q_G
  def apply_A(vec, G_ab=(0, 0)):
    out = {}
    for (ai, bi), val in vec.items():
      _, _, lay = sq_of_ab(ai, bi)
      eps = 1 if lay == 1 else -1
      r = (ai + G_ab[0]) + (bi + G_ab[1]) * OMEGA
      out[(ai, bi)] = out.get((ai, bi), 0) + r * val
      for (da, db), dl in zip(d_ab, ds):
        # (A f)_{r'} gets -i al dl f_{r' - eps(r') dl}; r' = r - eps(r) dl
        rp = (ai - eps * da, bi - eps * db)
        out[rp] = out.get(rp, 0) - I_SP * al_s * dl * val
    return out

  def apply_B(vec, G_ab=(0, 0)):
    out = {}
    for (ai, bi), val in vec.items():
      _, _, lay = sq_of_ab(ai, bi)
      eps = 1 if lay == 1 else -1
      rb = (ai + G_ab[0]) + (bi + G_ab[1]) * OMEGA_BAR
      out[(ai, bi)] = out.get((ai, bi), 0) + rb * val
      for (da, db), dl in zip(d_ab, ds):
        rp = (ai - eps * da, bi - eps * db)
        out[rp] = out.get(rp, 0) + I_SP * al_s * sp.conjugate(dl) * val
    return out

  def apply_W(vec):
    out = {}
    for (ai, bi), val in vec.items():
      _, _, lay = sq_of_ab(ai, bi)
      eps = 1 if lay == 1 else -1
      for da, db in d_ab:
        rp = (ai - eps * da, bi - eps * db)
        out[rp] = out.get(rp, 0) + val
    return out

  def apply_Q(vec):
    out = {}
    for (ai, bi), val in vec.items():
      _, _, lay = sq_of_ab(ai, bi)
      eps = 1 if lay == 1 else -1
      out[(bi, ai)] = eps * val
    return out

  def apply_T(vec, G_ab):
    # (T_G f)_r = f_{r + G}, so T_G e_r = e_{r - G}
    return {(ai - G_ab[0], bi - G_ab[1]): val for (ai, bi), val in vec.items()}

  def vec_eq(v1, v2, scale=1):
    keys = set(v1) | set(v2)
    return all(sp.expand(v1.get(k, 0) - scale * v2.get(k, 0)) == 0 for k in keys)

  G_ab = (4, -1)  # G(5, 1): aG=4, bG=-1
  mG_ab = (-4, 1)
  Gp_ab = (1, -4)  # -bG, -aG
  l23_ok = True
  for r0_ab in [(-1, 0), (1, 0), (2, 3), (-2, 4)]:
    e = {r0_ab: sp.Integer(1)}
    if not vec_eq(apply_Q(apply_A(apply_Q(e))), apply_B(e), OMEGA):
      l23_ok = False
    if not vec_eq(apply_Q(apply_B(apply_Q(e))), apply_A(e), OMEGA_BAR):
      l23_ok = False
    if not vec_eq(apply_Q(apply_W(apply_Q(e))), apply_W(e), -1):
      l23_ok = False
    qge = apply_T(apply_Q(e), G_ab)
    inv_qge = apply_Q(apply_T(qge, mG_ab))
    if not vec_eq(inv_qge, e):
      l23_ok = False
    if not vec_eq(apply_Q(apply_T(e, mG_ab)), apply_T(apply_Q(e), Gp_ab)):
      l23_ok = False
    if not vec_eq(apply_Q(apply_T(apply_B(qge, G_ab), mG_ab)), apply_A(e), OMEGA_BAR):
      l23_ok = False
    if not vec_eq(apply_Q(apply_T(apply_A(qge), mG_ab)), apply_B(e, Gp_ab), OMEGA):
      l23_ok = False
    if not vec_eq(apply_Q(apply_T(apply_W(qge), mG_ab)), apply_W(e), -1):
      l23_ok = False
    # Q_G T_{G'} = Q (used in Lemma 3.1(3))
    if not vec_eq(apply_T(apply_Q(apply_T(e, Gp_ab)), G_ab), apply_Q(e)):
      l23_ok = False
  ck.require("L2.3 Q and Q_G exact action on basis vectors", l23_ok)

  print(f"[a] Sections 2, 3.2, 3.4: {ck.passed - start} checks passed")


def check_sec4_5(ck):
  start = ck.passed
  al, c, s, M, q0, xi, eta = sp.symbols("al c s M q0 xi eta", real=True)
  kap = 2 * al / SQ3_SP
  mu = 2 * c / SQ3_SP
  c1 = (OMEGA - 1) / 2
  c2 = (1 - OMEGA_BAR) / 2
  ck.zero("S4.1 c1", c1 - I_SP * SQ3_SP * EP3 / 2)
  ck.zero("S4.1 c2", c2 - I_SP * SQ3_SP * EM3 / 2)
  ck.zero("S4.1 c1/c2 = omega", c1 / c2 - OMEGA)
  ck.zero("L4.2 c1(-omega_bar) = -c2", c1 * (-OMEGA_BAR) + c2)
  ck.zero("S4.1 |c1|^2 = 3/4", c1 * sp.conjugate(c1) - R(3, 4))
  ck.zero("S4.1 |c2|^2 = 3/4", c2 * sp.conjugate(c2) - R(3, 4))

  Ug = sp.diag(1, EM3)
  Uh = sp.diag(1, EP3)
  S1 = sp.Matrix([[1, 1], [1, -1]]) / SQ2_SP
  ck.mat_zero("S4.1 S1^2 = I", S1 * S1 - I2)
  ck.mat_zero("S4.1 S1 s1 S1 = s3", S1 * SIG1 * S1 - SIG3)
  ck.mat_zero("S4.1 S1 s3 S1 = s1", S1 * SIG3 * S1 - SIG1)
  ck.mat_zero("S4.1 S1 s2 S1 = -s2", S1 * SIG2 * S1 + SIG2)
  ck.mat_zero("L4.2 (S1 Uh^-1)^T (S1 Ug^-1) = I", (S1 * Uh.inv()).T * (S1 * Ug.inv()) - I2)
  ck.mat_zero("L4.2 (S1 Ug^-1)^T (S1 Uh^-1) = I", (S1 * Ug.inv()).T * (S1 * Uh.inv()) - I2)

  # Derive M_+, M_0(s), M_- from raw g_s[H F] using t = e^{i eta}
  t = sp.exp(I_SP * eta)
  q = xi + R(1, 2)
  r1 = EP3 * ((3 * q - 1) / 2 + I_SP * SQ3_SP * s / 2)
  r2 = EP3 * ((3 * q - 2) / 2 + I_SP * SQ3_SP * s / 2)
  G = EP3 * (R(3, 2) * q0 - I_SP * SQ3_SP * M / 2)
  Gb = sp.conjugate(G)

  A_sm1 = -I_SP * al * sp.Matrix([[0, OMEGA], [1, 0]])
  A_s0 = sp.diag(r1, r2) - I_SP * al * sp.Matrix([[0, OMEGA**2 / t], [OMEGA**2 * t, 0]])
  A_sp1 = -I_SP * al * sp.Matrix([[0, 1], [OMEGA, 0]])

  B_sm1 = I_SP * al * sp.Matrix([[0, OMEGA_BAR], [1, 0]])
  B_s0 = sp.diag(sp.conjugate(r1) + Gb, sp.conjugate(r2) + Gb) + I_SP * al * sp.Matrix(
      [[0, OMEGA / t], [OMEGA * t, 0]]
  )
  B_sp1 = I_SP * al * sp.Matrix([[0, 1], [OMEGA_BAR, 0]])

  W_sm1 = c * SIG1
  W_s0 = c * sp.Matrix([[0, 1 / t], [t, 0]])
  W_sp1 = c * SIG1

  def blk(X11, X12, X21, X22):
    return sp.BlockMatrix([[X11, X12], [X21, X22]]).as_explicit()

  L_tr = blk(S1 * Ug.inv() / c1, sp.zeros(2), sp.zeros(2), S1 * Uh.inv() / c2)
  R_tr = blk(Ug * S1, sp.zeros(2), sp.zeros(2), Uh * S1)

  Mp_raw = L_tr * blk(A_sm1, W_sm1, W_sm1, B_sm1) * R_tr
  M0_raw = L_tr * blk(A_s0, W_s0, W_s0, B_s0) * R_tr
  Mm_raw = L_tr * blk(A_sp1, W_sp1, W_sp1, B_sp1) * R_tr

  E = sp.Matrix([[kap, I_SP * mu], [I_SP * mu, -kap]])
  Ep = -E
  Mp = sp.kronecker_product(Ep, SIG3)
  Mm = (
      sp.kronecker_product(sp.Matrix([[kap / 2, -I_SP * mu], [-I_SP * mu, -kap / 2]]), SIG3)
      + SQ3_SP * kap / 2 * sp.kronecker_product(I2, SIG2)
  )
  cp = sp.cos(eta + sp.pi / 3)
  cm = sp.cos(eta - sp.pi / 3)
  sp_ = sp.sin(eta + sp.pi / 3)
  sm_ = sp.sin(eta - sp.pi / 3)
  V0 = (
      sp.kronecker_product(
          sp.Matrix([[kap * cp, -I_SP * mu * sp.cos(eta)], [-I_SP * mu * sp.cos(eta), -kap * cm]]),
          SIG3,
      )
      - sp.kronecker_product(
          sp.Matrix([[kap * sp_, -I_SP * mu * sp.sin(eta)], [-I_SP * mu * sp.sin(eta), -kap * sm_]]),
          SIG2,
      )
  )
  D_eta = -I_SP * SQ3_SP * xi
  delta = -I_SP * SQ3_SP * q0
  M0 = (
      sp.kronecker_product(sp.diag(s + D_eta, M - s + D_eta + delta), I2)
      - I_SP / (2 * SQ3_SP) * sp.kronecker_product(I2, SIG1)
      + V0
  )

  ck.mat_zero("L4.1 M_+", Mp_raw - Mp)
  ck.mat_zero("L4.1 M_-", Mm_raw - Mm)
  ck.mat_zero("L4.1 M_0(s)", M0_raw - M0)

  # Parity operator P: (P f)(eta) = -i (I2 x s1) f(eta + pi)
  Pmat = sp.kronecker_product(I2, SIG1)
  ck.mat_zero("L4.3 P M_+ P = -M_+", Pmat * Mp * Pmat + Mp)
  ck.mat_zero("L4.3 P M_- P = -M_-", Pmat * Mm * Pmat + Mm)
  ck.mat_zero("L4.3 P M_0(eta+pi) P = M_0(eta)", Pmat * M0.subs(eta, eta + sp.pi) * Pmat - M0)

  # Lemma 4.2(1) duality matrix and (4.6) parity doubling
  ck.mat_zero("L4.2 S1 Uh^-1 s3 = s1 S1 Uh^-1", S1 * Uh.inv() * SIG3 - SIG1 * S1 * Uh.inv())
  ck.mat_zero("L4.2 S1 Ug^-1 s3 = s1 S1 Ug^-1", S1 * Ug.inv() * SIG3 - SIG1 * S1 * Ug.inv())
  om0 = sp.Symbol("om0")
  dual_lhs = blk(
      sp.zeros(2),
      c1 * (-om0 * OMEGA_BAR) * SIG1,
      c2 * om0 * SIG1,
      sp.zeros(2),
  )
  ck.mat_zero("L4.2 (4.4) matrix", dual_lhs - (-c2 * om0) * sp.kronecker_product(JB, SIG1))
  # (4.6): for f_- = -i (-1)^s f_+(eta+pi), g_- = +i (-1)^{s+1} g_+(eta+pi)
  for par in (1, -1):
    fp = sp.Matrix(sp.symbols("fp1 fp2"))
    gp = sp.Matrix(sp.symbols("gp1 gp2"))
    fm = -I_SP * par * fp
    gm = I_SP * (-par) * gp
    ck.zero(f"L4.2 (4.6) par={par}", (gm.T * (-Ep) * fm - gp.T * Ep * fp)[0, 0])

  # Section 5: (5.1), (5.2), A_- unitarity, G_0 gauge, (5.4) noncommutative
  n_s = sp.Symbol("n", real=True)
  ms = s / (s - I_SP * SQ3_SP * xi)
  msm1 = (s - 1) / (s - 1 - I_SP * SQ3_SP * xi)
  ck.zero(
      "S5 (5.1) identity",
      ms - msm1 - (-I_SP * SQ3_SP * xi) / ((s - I_SP * SQ3_SP * xi) * (s - 1 - I_SP * SQ3_SP * xi)),
  )
  msn = s / (s - I_SP * SQ3_SP * (xi + n_s))
  ck.zero(
      "S5 (5.2) identity",
      msn - ms - (I_SP * SQ3_SP * n_s * s) / ((s - I_SP * SQ3_SP * (xi + n_s)) * (s - I_SP * SQ3_SP * xi)),
  )
  Am = kap / 2 * SIG3 + SQ3_SP * kap / 2 * SIG2
  ck.mat_zero("P5.1 A_-^* A_- = kap^2 I", Am.H * Am - kap**2 * I2)
  # G_0^{-1} (D_eta + kap cos(eta+pi/3) s3) G_0 = D_eta
  G0 = sp.diag(sp.exp(kap / SQ3_SP * sp_), sp.exp(-kap / SQ3_SP * sp_))
  ck.mat_zero(
      "S5 G_0 gauge",
      G0.inv() * (-SQ3_SP * sp.diff(G0, eta) + kap * cp * SIG3 * G0),
  )
  Qoff = G0.inv() * (-I_SP / (2 * SQ3_SP) * SIG1 - kap * sp_ * SIG2) * G0
  ck.mat_zero("S5 s3 Q_off s3 = -Q_off", SIG3 * Qoff * SIG3 + Qoff)

  # (5.4) noncommutative expansion (with s3 Q s3 = -Q, s3 F_{s-1} s3 = Ft)
  Ks, Km, Q, Fs, Ft = sp.symbols("Ks Km Q Fs Ft", commutative=False)
  Ls = 1 - Q * Ks / s + Fs
  Lm_conj = 1 + Q * Km / (s - 1) + Ft  # s3 L_{s-1} s3
  lhs_54 = Ks * Ls * Km * Lm_conj - Ks * Km
  Rs = Ks * (
      -Q * Ks * Km * Q * Km / (s * (s - 1))
      + Fs * Km * Lm_conj
      + (1 - Q * Ks / s) * Km * Ft
  )
  rhs_54 = Ks * (-Q * Ks / s + Km * Q / (s - 1)) * Km + Rs
  ck.require("P5.1 (5.4) noncommutative", sp.expand(lhs_54 - rhs_54) == 0)
  comm_lhs = -Q * Ks / s + Km * Q / (s - 1)
  comm_rhs = (Ks * Q - Q * Ks) / s + (Km - Ks) * Q / s + Km * Q / (s * (s - 1))
  ck.require("P5.1 (5.4) commutator split", sp.simplify(sp.expand(comm_lhs - comm_rhs)) == 0)

  print(f"[b] Sections 4, 5: {ck.passed - start} checks passed")


def check_sec6(ck):
  start = ck.passed
  mu, r0, z, t, eta, delta = sp.symbols("mu r0 z t eta delta", positive=True)
  kap = r0 * mu
  E = sp.Matrix([[kap, I_SP * mu], [I_SP * mu, -kap]])
  Dt = sp.diag(t, 1 - t)
  Tp = Dt.inv() * E
  ck.zero("S6.1 tr T_+", Tp.trace() - kap * (1 - 2 * t) / (t * (1 - t)))
  ck.zero("S6.1 det T_+", Tp.det() - (mu**2 - kap**2) / (t * (1 - t)))
  ck.zero(
      "S6.1 disc T_+",
      Tp.trace() ** 2 - 4 * Tp.det() - (kap**2 - 4 * mu**2 * t * (1 - t)) / (t**2 * (1 - t) ** 2),
  )

  # Lemma 6.1 (6.2)-(6.4) in terms of z
  pz = r0 * z**2 - 2 * z + r0
  tz = z * (z - r0) / (z**2 - 1)
  omtz = (r0 * z - 1) / (z**2 - 1)
  Rz = mu * pz / (1 - z**2)
  lamz = mu * (1 - z**2) / z
  ck.zero("L6.1 (6.2) 1-t", 1 - tz - omtz)
  ck.zero("L6.1 (6.2) R^2", Rz**2 - (kap**2 - 4 * mu**2 * tz * omtz))
  ck.zero("L6.1 (6.2) z = 2 mu t / (kap + R)", 2 * mu * tz / (kap + Rz) - z)
  ck.zero("L6.1 (6.2) lambda", (kap * (1 - 2 * tz) + Rz) / (2 * tz * omtz) - lamz)

  wz = sp.Matrix([1, I_SP * z])
  Dz = sp.diag(tz, omtz)
  ck.mat_zero("L6.1 E w = lam D w", E * wz - lamz * Dz * wz)
  ck.zero("L6.1 w^T E w = mu p(z)", (wz.T * E * wz)[0, 0] - mu * pz)
  ck.zero("L6.1 w^T D w = z R / mu", (wz.T * Dz * wz)[0, 0] - z * Rz / mu)

  v11, v22, vv = sp.symbols("v11 v22 vv")
  Vm = sp.Matrix([[v11, -I_SP * vv], [-I_SP * vv, v22]])
  lhs_63 = -(wz.T * Vm * wz)[0, 0] / (wz.T * Dz * wz)[0, 0]
  rhs_63 = -(1 + kap / Rz) / (2 * tz) * v11 - (1 - kap / Rz) / (2 * omtz) * v22 - 2 * mu / Rz * vv
  ck.zero("L6.1 (6.3)", lhs_63 - rhs_63)

  zp = (1 - z**2) ** 2 / pz
  ck.zero("L6.1 (6.4) z'(t)", sp.diff(tz, z) * zp - 1)
  ck.zero("L6.1 (6.4) coeff 1", -(1 + kap / Rz) / (2 * tz) - zp / (z * (z**2 - 1)))
  ck.zero("L6.1 (6.4) coeff 2", -(1 - kap / Rz) / (2 * omtz) + z * zp / (z**2 - 1))
  ck.zero("L6.1 (6.4) coeff 3", -2 * mu / Rz - 2 * zp / (z**2 - 1))
  ck.zero(
      "L6.1 (6.4) sum = z'/z",
      (1 + kap / Rz) / (2 * tz) + (1 - kap / Rz) / (2 * omtz) - zp / z,
  )

  # (6.5) IBP kernel and (6.6) transport identity
  u = sp.Symbol("u")
  h_uz = (kap * u * z / 2 + mu) / (u**2 * z**2 - 1)
  ck.zero("L6.1 (6.5) IBP kernel", z * sp.diff(z * h_uz, z) - sp.diff(u * z * h_uz, u))
  ck.zero(
      "L6.1 (6.6) delta term",
      sp.diff(-delta / 2 * sp.log(1 - z**2), z) * zp + (1 - kap / Rz) / (2 * omtz) * delta,
  )
  cp = sp.cos(eta + sp.pi / 3)
  cm = sp.cos(eta - sp.pi / 3)
  g_rhs = (zp / z) * (-kap * cp + z * (kap * z + 2 * mu) / (z**2 - 1) * sp.cos(eta))
  L_tau_pot = (
      -(1 + kap / Rz) / (2 * tz) * kap * cp
      + (1 - kap / Rz) / (2 * omtz) * kap * cm
      - 2 * mu**2 / Rz * sp.cos(eta)
  )
  ck.zero("L6.1 (6.6) g_1 PDE -> L_tau", g_rhs - L_tau_pot)

  # (6.7) WKB basis P(t) (use sq = sqrt(r0/p(z)) via sq^2 = r0/p(z))
  sq = sp.Symbol("sq", positive=True)
  vp = sq * sp.Matrix([1, I_SP * z])
  vm = sp.Matrix([I_SP * (r0 * z - 1), r0 - z]) / r0
  P = sp.Matrix.hstack(vp, vm)
  ck.mat_zero("S6.2 v_+(0)", vp.subs({z: 0, sq: 1}) - sp.Matrix([1, 0]))
  ck.mat_zero("S6.2 v_-(0)", vm.subs(z, 0) - sp.Matrix([-I_SP / r0, 1]))
  ck.zero("S6.2 (det P)^2 = p(z)/r0", (P.det() ** 2).subs(sq**2, r0 / pz) - pz / r0)
  ck.zero("S6.2 v_+^T E v_+ = kap", (vp.T * E * vp)[0, 0].subs(sq**2, r0 / pz) - kap)
  ck.zero("S6.2 v_+^T E v_- = 0", (vp.T * E * vm)[0, 0])
  lamm = mu * (r0**2 - 1) * (z**2 - 1) / ((z - r0) * (r0 * z - 1))
  ck.zero("S6.2 lam_+ lam_- = det T_+", lamz * lamm - (mu**2 - kap**2) / (tz * omtz))
  ck.mat_zero("S6.2 E v_- = lam_- D v_-", E * vm - lamm * Dz * vm)
  ck.mat_zero("S6.2 E v_- (r0=1) = 0", (E * vm).subs(r0, 1))
  ck.mat_zero(
      "S6.2 P^-1 row 1 = kap^-1 v_+^T E",
      (sp.Matrix([vp.T * E / kap]) * P - sp.Matrix([[1, 0]])).subs(sq**2, r0 / pz),
  )
  # (P^-1 P')_11 = 0: d/dz (sq) = -sq * p'(z) / (2 p(z))
  vp_z = (-sq * sp.diff(pz, z) / (2 * pz)) * sp.Matrix([1, I_SP * z]) + sq * sp.Matrix([0, I_SP])
  ck.zero("S6.2 (P^-1 P')_11 = 0", (vp.T * E * vp_z)[0, 0])
  ck.zero("S6.2 v_-^T D v_+ = 0", (vm.T * Dz * vp)[0, 0])
  Pinv_Dinv = sp.Matrix.vstack(
      vp.T / (vp.T * Dz * vp)[0, 0],
      vm.T / (vm.T * Dz * vm)[0, 0],
  )
  ck.mat_zero("S6.2 rows of P^-1 D^-1", Pinv_Dinv * Dz * P - I2)

  # Lemma 6.3 K_{2,s} - K_{1,s}
  s_s, M_s, xi_s, q0_s = sp.symbols("s M xi q0", real=True)
  K1 = s_s / (s_s - I_SP * SQ3_SP * xi_s)
  K2 = (M_s - s_s) / (M_s - s_s - I_SP * SQ3_SP * (xi_s + q0_s))
  ck.zero(
      "L6.3 K2 - K1",
      K2 - K1 - (-I_SP * SQ3_SP * ((M_s - 2 * s_s) * xi_s - s_s * q0_s))
      / ((s_s - I_SP * SQ3_SP * xi_s) * (M_s - s_s - I_SP * SQ3_SP * (xi_s + q0_s))),
  )

  # Lemma 6.4 resolvent identity (noncommutative)
  X, Xi, V, Sig = sp.symbols("X Xi V Sig", commutative=False)
  # (X + V - Sig) * (-Xi + Xi V Xi) + 1 with X Xi = 1
  res_lhs = sp.expand(1 + (X + V - Sig) * (-Xi + Xi * V * Xi)).subs(X * Xi, 1)
  res_rhs = V * Xi * V * Xi + Sig * Xi - Sig * Xi * V * Xi
  ck.require("L6.4 resolvent identity", sp.expand(res_lhs - res_rhs) == 0)

  # Prop 6.5 off-diagonal cancellation
  ma, mb, Qs, Qm, fs, fm, Ms = sp.symbols("ma mb Qs Qm fs fm Ms")
  Bab = (mb - ma) * Qs
  lhs_off = Qs * fs / Ms - ma / Ms**2 * Qm * (Ms / mb * fm) - Bab / Ms**2 * (Ms / mb * fm)
  rhs_off = (Qs * (fs - fm) + (ma / mb) * (Qs - Qm) * fm) / Ms
  ck.zero("P6.5 off-diagonal identity", lhs_off - rhs_off)

  # Certified acb.integral check of (6.5) at z = 1/3 + i/4, kap = 3/5, mu = 7/10
  ii = acb(0, 1)
  gam = arb(3).sqrt()
  kap_a = acb(3) / 5
  mu_a = acb(7) / 10
  z_a = acb(1) / 3 + ii / 4
  T_cut = 100
  for sig in (1, -1):
    def f_I(tv, _an, sig=sig):
      uv = (-tv).exp()
      hz = (kap_a * uv * z_a / 2 + mu_a) / (uv * uv * z_a * z_a - 1)
      return z_a * hz * ((-1 + ii * sig * gam) * tv).exp()

    def f_zIp(tv, _an, sig=sig):
      uv = (-tv).exp()
      w = uv * z_a
      # z d/dz (z h(u z)) = z (h(w) + w h'(w))
      den = w * w - 1
      num = kap_a * w / 2 + mu_a
      dnum = kap_a / 2
      hz = num / den
      hp = (dnum * den - num * 2 * w) / (den * den)
      return z_a * (hz + w * hp) * ((-1 + ii * sig * gam) * tv).exp()

    Iv = acb.integral(f_I, 0, T_cut, rel_tol=arb(2) ** (-115), abs_tol=arb(2) ** (-115))
    zIpv = acb.integral(f_zIp, 0, T_cut, rel_tol=arb(2) ** (-115), abs_tol=arb(2) ** (-115))
    # Rigorous tail on [T_cut, inf): |z_a| = 5/12 < 1/2, u <= e^{-T_cut},
    # |w| < 1/2, 3/4 < |den| < 5/4, |num| < 1, |dnum| = 3/10,
    # |hz| < 4/3, |hp| < (3/8 + 1)/(9/16) = 22/9, |z_a (hz + w hp)| < 2 < 10.
    eT = (-arb(T_cut)).exp()
    tail_I = (arb(3) / 10 + arb(7) / 10) / (arb(3) / 4) * eT
    tail_d = arb(10) * eT
    Iv = Iv + acb(arb(0, tail_I), arb(0, tail_I))
    zIpv = zIpv + acb(arb(0, tail_d), arb(0, tail_d))
    zh = z_a * (kap_a * z_a / 2 + mu_a) / (z_a * z_a - 1)
    ck.acb_contains_zero(
        f"L6.1 (6.5) acb.integral sig={sig}",
        zIpv - ii * sig * gam * Iv - zh,
        arb(10) ** (-30),
    )

  print(f"[c] Section 6: {ck.passed - start} checks passed")


def check_sec7(ck):
  start = ck.passed
  rho0, u, eta, t = sp.symbols("rho0 u eta t", positive=True)
  kap = rho0 * (1 + u**2) / (1 - u**2)
  mu = rho0 * 2 * u / (1 - u**2)
  r0 = (1 + u**2) / (2 * u)
  pu = (1 - u**2) ** 2 / (2 * u)
  ck.zero("S7 kap^2 - mu^2 = rho0^2", kap**2 - mu**2 - rho0**2)
  ck.zero("S7 z_h = u", mu / (kap + rho0) - u)
  ck.zero("S7 r0", kap / mu - r0)
  ck.zero("S7 p(u)", r0 * u**2 - 2 * u + r0 - pu)
  ck.zero(
      "S7 (7.1) R^2 - kap^2(1-2t)^2",
      (kap**2 - 4 * mu**2 * t * (1 - t)) - kap**2 * (1 - 2 * t) ** 2 - 4 * rho0**2 * t * (1 - t),
  )

  # Use s = sqrt(1 + u^2) symbol with s^2 = 1 + u^2
  su = sp.Symbol("su", positive=True)
  vp = su / (1 - u**2) * sp.Matrix([1, I_SP * u])
  vm = (1 - u**2) / (1 + u**2) * sp.Matrix([-I_SP * u, 1])
  vm_from_67 = sp.Matrix([I_SP * (r0 * u - 1), r0 - u]) / r0
  ck.mat_zero("P7.1 v_-(1/2) matches (6.7)", vm - vm_from_67)
  ck.zero("P7.1 r0/p(u) = (1+u^2)/(1-u^2)^2", r0 / pu - (1 + u**2) / (1 - u**2) ** 2)

  E = sp.Matrix([[kap, I_SP * mu], [I_SP * mu, -kap]])
  Ep = -E
  ck.mat_zero("P7.1 E v_+ = rho0 v_+", E * vp - rho0 * vp)
  ck.mat_zero("P7.1 E v_- = -rho0 v_-", E * vm + rho0 * vm)
  ck.mat_zero("P7.1 J_b v_+", JB * vp + su * (1 + u**2) / (1 - u**2) ** 2 * vm)
  ck.mat_zero("P7.1 J_b^T E_+ symmetric", JB.T * Ep - (JB.T * Ep).T)
  ck.mat_zero(
      "P7.1 J_b^T E_+ explicit",
      JB.T * Ep - sp.Matrix([[I_SP * mu, -kap], [-kap, -I_SP * mu]]),
  )
  ck.zero("P7.1 (J_b v_+)^T E_+ v_+ = 0", ((JB * vp).T * Ep * vp)[0, 0])
  ck.zero("P7.1 v_-^T v_-", (vm.T * vm)[0, 0] - (1 - u**2) ** 3 / (1 + u**2) ** 2)
  pair_pm = ((JB * vp).T * Ep * vm)[0, 0]
  pair_mp = ((JB * vm).T * Ep * vp)[0, 0]
  ck.zero(
      "P7.1 (J_b v_+)^T E_+ v_-",
      sp.expand(pair_pm * su + rho0 * (1 - u**2)).subs(su**2, 1 + u**2),
  )
  ck.zero("P7.1 (J_b v_-)^T E_+ v_+ = pair_pm", pair_mp - pair_pm)

  # (V_tot)_{-,+} and (V_tot)_{+,-}
  B_sin = sp.Matrix([
      [kap * sp.sin(eta + sp.pi / 3), -I_SP * mu * sp.sin(eta)],
      [-I_SP * mu * sp.sin(eta), -kap * sp.sin(eta - sp.pi / 3)],
  ])
  V_mp = -I_SP / (2 * SQ3_SP) * I2 - SIG2[1, 0] * B_sin
  V_pm = -I_SP / (2 * SQ3_SP) * I2 - SIG2[0, 1] * B_sin
  ck.mat_zero("P7.1 V_{+,-}(eta) = V_{-,+}(eta+pi)", V_pm - V_mp.subs(eta, eta + sp.pi))

  beta_p = -(vm.T * V_mp * vp)[0, 0] / (vm.T * (I2 / 2) * vm)[0, 0]
  # (1 + u^2)^{5/2} = su * (1 + u^2)^2 since su = sqrt(1 + u^2)
  beta_p_exp = 6 * u * su * (1 + u**2) ** 2 / (1 - u**2) ** 4 * rho0 * sp.sin(eta)
  ck.zero("P7.1 beta_+(1/2, eta)", beta_p - beta_p_exp)
  target = 3 * kap**2 * mu / rho0 * sp.sin(eta)
  term1 = sp.expand(beta_p.subs(eta, -eta) * pair_mp).subs(su**2, 1 + u**2)
  ck.zero("P7.1 cross-term 1", term1 - target)
  # Cross-term 2 after shifting eta + pi -> eta, for both parities of q0 (M = q0 mod 2)
  beta_m = -(vm.T * V_pm * vp)[0, 0] / (vm.T * (I2 / 2) * vm)[0, 0]
  for q0_par in (0, 1):
    m_plus_s_sign = -1 if q0_par == 0 else 1  # (-1)^{M - 1}
    eq0_shift = 1 if q0_par == 0 else -1  # e^{i q0 (eta - pi)} / e^{i q0 eta}
    f_sign = (-I_SP) * I_SP  # f_-(eta) * f'_(-eta)
    term2 = sp.expand(
        m_plus_s_sign * eq0_shift * f_sign
        * beta_m.subs(eta, eta - sp.pi) * pair_pm
    ).subs(su**2, 1 + u**2)
    ck.zero(f"P7.1 cross-term 2 q0_par={q0_par}", term2 - target)

  print(f"[d] Section 7: {ck.passed - start} checks passed")


def check_sec8(ck):
  start = ck.passed
  kap, eta, m, b, zeta, t, w = sp.symbols("kap eta m b zeta t w", real=True)
  delta = sp.Symbol("delta")
  u = sp.Matrix([1, I_SP])
  E = kap * sp.Matrix([[1, I_SP], [I_SP, -1]])
  ck.mat_zero("S8 E = kap u u^T", E - kap * u * u.T)
  ck.zero("S8 u^T u = 0", (u.T * u)[0, 0])
  ck.mat_zero("S8 u^T J_b = -i u^T", u.T * JB + I_SP * u.T)
  zt = t / (1 - t)
  vp = sp.Matrix([1, I_SP * zt]) / (1 - zt)
  ck.zero("S8 u^T v_+(t) = 1", (u.T * vp)[0, 0] - 1)
  wz = sp.Matrix([1, I_SP * zt])
  ck.zero("P8.3 w^T D w", (wz.T * sp.diag(t, 1 - t) * wz)[0, 0] - t * (1 - 2 * t) / (1 - t))
  ck.zero("P8.3 partial fraction", (w + 2) / (w**2 - 1) - (R(3, 2) / (w - 1) - R(1, 2) / (w + 1)))

  # (u^T x I2) V_tot (u x I2) and -(...) s3
  cp, cm = sp.cos(eta + sp.pi / 3), sp.cos(eta - sp.pi / 3)
  sp_, sm_ = sp.sin(eta + sp.pi / 3), sp.sin(eta - sp.pi / 3)
  Vtot = (
      sp.kronecker_product(
          sp.Matrix([[kap * cp, -I_SP * kap * sp.cos(eta)], [-I_SP * kap * sp.cos(eta), -kap * cm]]),
          SIG3,
      )
      - sp.kronecker_product(
          sp.Matrix([[kap * sp_, -I_SP * kap * sp.sin(eta)], [-I_SP * kap * sp.sin(eta), -kap * sm_]]),
          SIG2,
      )
      - I_SP / (2 * SQ3_SP) * sp.kronecker_product(I2, SIG1)
  )
  uI = sp.kronecker_product(u, I2)
  uV = uI.T * Vtot * uI
  ck.mat_zero(
      "P8.3 u^T V_tot u",
      uV - (3 * kap * sp.cos(eta) * SIG3 - 3 * kap * sp.sin(eta) * SIG2),
  )
  ck.mat_zero(
      "P8.3 -(u^T V_tot u) s3",
      -uV * SIG3 - (-3 * kap * sp.cos(eta) * I2 + 3 * I_SP * kap * sp.sin(eta) * SIG1),
  )

  # B_m identities (8.3), (8.7), ||d_eta B_m|| = 3 kap, gluing, pi-periodicity
  def Bm(mv, ev, dv):
    return (-2 * mv + dv) * SIG3 - 3 * kap * sp.cos(ev) * I2 + 3 * I_SP * kap * sp.sin(ev) * SIG1

  B = Bm(m, eta, delta)
  ck.mat_zero("S8.1 B_m^T = B_m", B.T - B)
  ck.mat_zero("S8.1 (8.3a)", SIG1 * Bm(-m, -eta, -delta).T * SIG1 - SIG3 * B * SIG3)
  ck.mat_zero("S8.1 (8.3b)", SIG1 * B * SIG1 + Bm(m, eta + sp.pi, delta))
  dB = sp.diff(B, eta)
  ck.mat_zero("P8.3 (d_eta B)^* (d_eta B) = 9 kap^2 I", dB.H * dB - 9 * kap**2 * I2)

  def Bt(mv, zv):
    return sp.diag(b - 2 * mv + delta, b + 2 * mv - delta) + I_SP * zv * SIG1

  Dm = sp.diag(b - 2 * m + delta, b + 2 * m - delta)
  Dmp1 = sp.diag(b - 2 * (m + 1) + delta, b + 2 * (m + 1) - delta)
  ck.mat_zero(
      "L8.2 (8.7)",
      Bt(m + 1, zeta) * Bt(m, zeta)
      - (Dmp1 * Dm + I_SP * zeta * sp.Matrix([[0, 2 * b - 2], [2 * b + 2, 0]]) - zeta**2 * I2),
  )
  ck.mat_zero("L8.2 s3 Bt(z) s3 = Bt(-z)", SIG3 * Bt(m, zeta) * SIG3 - Bt(m, -zeta))

  # Gluing and pi-periodicity for K0 = 2
  left_p = Bm(-1, -eta, -delta) * Bm(-2, -eta, -delta)
  right_p = Bm(0, eta, delta) * Bm(-1, eta, delta) * Bm(-2, eta, delta)
  P2 = I2
  for mv in range(-2, 3):
    P2 = Bm(mv, eta, delta) * P2
  ck.mat_zero("P8.3 gluing K0=2", left_p.T * SIG1 * SIG3 * right_p - SIG1 * SIG3 * P2)
  ck.mat_zero(
      "P8.3 pi-periodicity K0=2",
      SIG1 * SIG1 * SIG3 * P2 * SIG1 - SIG1 * SIG3 * P2.subs(eta, eta + sp.pi),
  )
  ck.mat_zero("P8.3 s1 s3", SIG1 * SIG3 - sp.Matrix([[0, -1], [1, 0]]))

  # Exact Lambda_{N-1} identity for N = 2..20
  lam_ok = True
  for N in range(2, 21):
    prod = Fraction(1)
    for ell in range(1, N):
      prod *= Fraction(2 * (N - ell), ell * (2 * N - ell))
    nf = 1
    for k in range(1, N + 1):
      nf *= k
    dnf = 1
    for k in range(1, 2 * N):
      dnf *= k
    if prod != Fraction(2 ** (N - 1) * nf, dnf):
      lam_ok = False
  ck.require("P8.3 Lambda_{N-1} for N=2..20", lam_ok)

  # Prop 8.3 overall sign: (-i) * (-i) * (-1) = +1
  ck.zero("P8.3 Laplace sign", (-I_SP) * (-I_SP) * (-1) - 1)

  # Certified acb check of Lemma 8.1 I(p) via acb.integral
  ii = acb(0, 1)
  pi_a = arb.pi()
  for b_num, b_den, p_re, p_im in [(5, 2, -1, 2), (7, 3, 2, -1)]:
    b_a = arb(b_num) / b_den
    p_a = acb(p_re) / 3 + ii * acb(p_im) / 2
    eps_c = arb(10) ** (-12)
    def f_Ip(th, an, b_a=b_a, p_a=p_a):
      # (1 + e^{i th})^b = (2 cos(th/2))^b e^{i b th / 2}, analytic away from +-pi
      return (2 * (th / 2).cos()).pow(acb(b_a), analytic=an) * (ii * (acb(b_a) / 2 - p_a) * th).exp()
    Iv = acb.integral(
        f_Ip, -pi_a + eps_c, pi_a - eps_c,
        rel_tol=arb(2) ** (-115), abs_tol=arb(2) ** (-115),
    ) / (2 * pi_a)
    # Tail on [pi - eps_c, pi] and [-pi, -pi + eps_c]: 2 cos(th/2) <= eps_c
    tail = 2 * eps_c * (eps_c ** b_a) * (abs(p_a.imag) * pi_a).exp() / (2 * pi_a)
    Iv = Iv + acb(arb(0, tail), arb(0, tail))
    rhs_I = acb(b_a + 1).gamma() * (p_a + 1).rgamma() * (acb(b_a) - p_a + 1).rgamma()
    ck.acb_contains_zero(
        f"L8.1 I(p) b={b_num}/{b_den}",
        Iv - rhs_I,
        arb(10) ** (-30),
    )

  # Certified acb check of Lemma 8.1 (8.1) with rigorous tail bound (b = 9/2, delta = -2i sqrt(3))
  b_a = arb(9) / 2
  del_a = -2 * ii * arb(3).sqrt()
  a_a = (acb(b_a) + del_a) / 2
  ap_a = (acb(b_a) - del_a) / 2
  K_sum = 300
  s_val = acb(0)
  for mv in range(-K_sum, K_sum + 1):
    s_val += (a_a - mv + 1).rgamma() * (ap_a + mv + 1).rgamma()
  # Rigorous tail for m >= K_sum + 1 (b_a = 9/2, K_sum = 300):
  # |t_{j+1} / t_j| = |j - a| / |j + a' + 1| <= (j - 1) / (j + 2) for all j >= 300,
  # since (j - 9/4)^2 + 3 <= (j - 1)^2 (difference -5j/2 + 65/16 + 3 < 0 for j >= 3)
  # and (j + 13/4)^2 + 3 >= (j + 2)^2 (for all j >= 0). Thus
  # prod_{j=K}^{m-1} (j-1)/(j+2) = (K-1)K(K+1) / ((m-1)m(m+1)), and
  # sum_{m=K+1}^inf 1/((m-1)m(m+1)) = 1/(2 K (K+1)), so sum_{m>=K+1} |t_m| <= |t_K| * (K-1)/2.
  tK_pos = abs((a_a - K_sum + 1).rgamma() * (ap_a + K_sum + 1).rgamma())
  tK_neg = abs((a_a + K_sum + 1).rgamma() * (ap_a - K_sum + 1).rgamma())
  # Verify the two algebraic inequalities at j = K_sum (and monotone for j >= K_sum)
  ck.arb_le(
      "L8.1 tail num bound",
      (arb(K_sum) - b_a / 2) ** 2 + arb(3),
      (arb(K_sum) - 1) ** 2,
  )
  ck.arb_le(
      "L8.1 tail den bound",
      (arb(K_sum) + 2) ** 2,
      (arb(K_sum) + b_a / 2 + 1) ** 2 + arb(3),
  )
  tail_81 = (tK_pos + tK_neg) * arb(K_sum - 1) / 2
  s_enc = s_val + acb(arb(0, tail_81), arb(0, tail_81))
  rhs_81 = (arb(2) ** b_a) * acb(b_a + 1).rgamma()
  ck.acb_contains_zero("L8.1 (8.1) certified b=9/2", s_enc - rhs_81, arb(10) ** (-9))

  # Exact P_21'(0) formula in Lemma 8.2 for K0 = 2, 4, 6 (both delta != 0 and delta = 0)
  for del_c, tag in [(del_a, "im"), (acb(0), "zero")]:
    b_c = arb(2)  # integer b/2 = 1 tests the 1/Gamma = 0 poles when delta = 0
    ac = (acb(b_c) + del_c) / 2
    apc = (acb(b_c) - del_c) / 2
    for K0 in (2, 4, 6):
      # Forward-mode derivative (P, dP) at zeta = 0
      Pm = acb_mat([[1, 0], [0, 1]])
      dPm = acb_mat([[0, 0], [0, 0]])
      is1 = acb_mat([[0, ii], [ii, 0]])
      for mv in range(-K0, K0 + 1):
        Dmc = acb_mat([[acb(b_c - 2 * mv) + del_c, 0], [0, acb(b_c + 2 * mv) - del_c]])
        dPm = Dmc * dPm + is1 * Pm
        Pm = Dmc * Pm
      gam_sum = acb(0)
      for m0 in range(-K0, K0 + 1):
        gam_sum += (ac - m0 + 1).rgamma() * (apc + m0 + 1).rgamma()
      rhs_dp = (
          ii * (arb(2) ** (2 * K0))
          * (K0 + ac + 1).gamma() * (K0 + apc + 1).gamma()
          * gam_sum
      )
      ck.acb_contains_zero(
          f"L8.2 P_21'(0) K0={K0} del={tag}",
          (dPm[1, 0] - rhs_dp) / abs(rhs_dp),
          arb(10) ** (-30),
      )

  # Certified sample check of Lemma 8.2 (8.5)-(8.6) at kap = 7/10, eps = 1/100, K0 = 200
  kap_c = arb(7) / 10
  eta_c = pi_a - arb(1) / 100
  b_c = -3 * kap_c * eta_c.cos()
  s0_c = 3 * kap_c * eta_c.sin()
  K0 = 200
  Pn = acb_mat([[1, 0], [0, 1]])
  for mv in range(-K0, K0 + 1):
    sc = arb(max(1, 2 * abs(mv)))
    Bmc = acb_mat([
        [(acb(b_c - 2 * mv) + del_a) / sc, ii * s0_c / sc],
        [ii * s0_c / sc, (acb(b_c + 2 * mv) - del_a) / sc],
    ])
    Pn = Bmc * Pn
  Pn = Pn * (arb(K0) ** (-b_c))
  tgt = ii * s0_c * (arb(2) ** b_c) * acb(b_c + 1).rgamma()
  ck.arb_lt("L8.2 (8.5) sample K0=200", abs(Pn[1, 0] - tgt), arb(1) / 1000)
  for i, j in ((0, 0), (0, 1), (1, 1)):
    ck.arb_lt(f"L8.2 (8.6) sample ({i+1},{j+1})", abs(Pn[i, j]), arb(1) / 100)

  print(f"[e] Section 8: {ck.passed - start} checks passed")


def check_sec9(ck):
  start = ck.passed
  # Rational-in-s parametrization of (a, b) = (sqrt(1+nu0), sqrt(1-nu0)) with a^2 + b^2 = 2
  s, mu, t = sp.symbols("s mu t", positive=True)
  a = SQ2_SP * (1 - s**2) / (1 + s**2)
  b = SQ2_SP * (2 * s) / (1 + s**2)
  nu0 = (a**2 - b**2) / 2
  r0 = a * b
  kap = r0 * mu
  tp = (1 + nu0) / 2
  tm = (1 - nu0) / 2
  ck.zero("S9.2 a^2 + b^2 = 2", a**2 + b**2 - 2)
  ck.zero("S9.2 r0^2 + nu0^2 = 1", r0**2 + nu0**2 - 1)
  ck.zero("S9.2 4 t_-(1-t_-) = r0^2", 4 * tm * (1 - tm) - r0**2)
  ck.zero(
      "S9.2 kap^2 - 4 mu^2 t(1-t)",
      kap**2 - 4 * mu**2 * t * (1 - t) - 4 * mu**2 * (tp - t) * (tm - t),
  )

  J0 = sp.Matrix([[a, -b], [I_SP * b, -I_SP * a]])
  E = sp.Matrix([[kap, I_SP * mu], [I_SP * mu, -kap]])
  Ep = -E
  ck.zero("S9.2 det J_0", J0.det() + 2 * I_SP * nu0)
  ck.mat_zero("S9.2 (9.7a) J_0^T E J_0", J0.T * E * J0 - 2 * mu * nu0**2 * SIG1)
  ck.mat_zero("S9.2 (9.7b) J_0^-1 J_b J_0", J0.inv() * JB * J0 + I_SP * SIG1)
  ck.mat_zero("S9.2 (9.7c) (J_b J_0)^T E_+ J_0", (JB * J0).T * Ep * J0 - 2 * I_SP * mu * nu0**2 * I2)

  Tp = sp.diag(t, 1 - t).inv() * E
  rhs_98 = sp.Matrix([
      [kap * (1 - 2 * t), 2 * mu * (tp - t)],
      [2 * mu * (tm - t), kap * (1 - 2 * t)],
  ]) / (2 * t * (1 - t))
  ck.mat_zero("S9.2 (9.8)", J0.inv() * Tp * J0 - rhs_98)

  # P_J diagonalization on both sides of t_-, (9.9), q_+^T E q_+, q_+(0)
  rho, d_s, R_s, S_s, Del = sp.symbols("rho d_s R_s S_s Del", positive=True)
  Ul = sp.Matrix([[1, 1], [1, -1]])
  Ur = sp.Matrix([[1, 1], [I_SP, -I_SP]])
  Dr = sp.diag(1 / rho, rho)
  Ml = sp.Matrix([[d_s, R_s / rho**2], [R_s * rho**2, d_s]])
  Mr = sp.Matrix([[d_s, S_s / rho**2], [-S_s * rho**2, d_s]])
  ck.mat_zero("S9.2 P_J diag t < t_-", (Dr * Ul).inv() * Ml * (Dr * Ul) - sp.diag(d_s + R_s, d_s - R_s))
  ck.mat_zero("S9.2 P_J diag t > t_-", (Dr * Ur).inv() * Mr * (Dr * Ur) - sp.diag(d_s + I_SP * S_s, d_s - I_SP * S_s))
  for U, tag in ((Ul, "left"), (Ur, "right")):
    ck.mat_zero(f"S9.2 U^-1 s3 U ({tag})", U.inv() * SIG3 * U - SIG1)
    ck.mat_zero(
        f"S9.2 (9.9) ({tag})",
        U.inv() * sp.diag(sp.exp(Del), sp.exp(-Del)) * U
        - (sp.cosh(Del) * I2 + sp.sinh(Del) * SIG1),
    )
    PJ = J0 * Dr * U
    qp, qm = PJ.col(0), PJ.col(1)
    ck.zero(f"S9.2 q_+^T E q_- = 0 ({tag})", (qp.T * E * qm)[0, 0])
  qp_l = (J0 * Dr * Ul).col(0)
  ck.zero("S9.2 q_+^T E q_+ = 4 mu nu0^2", (qp_l.T * E * qp_l)[0, 0] - 4 * mu * nu0**2)
  # q_+(0): multiply by sqrt(a*b) = r0^{1/2}; rho(0) = sqrt(b/a), so sqrt(ab)/rho(0) = a, sqrt(ab)*rho(0) = b
  ck.mat_zero("S9.2 r0^{1/2} q_+(0) = (2 nu0, 0)^T", J0 * sp.Matrix([a, b]) - sp.Matrix([2 * nu0, 0]))
  ck.zero("S9.2 rho(0)^4 = (b/a)^2", tm / tp - (b / a) ** 2)
  ck.zero("S9.2 c_J^2 * 4 mu nu0^2 = kap", (kap / (4 * nu0**2 * mu)) * 4 * mu * nu0**2 - kap)
  # g(t) = rho'/rho = nu0 / (4 (t - t_-)(t_+ - t))
  ck.zero("S9.2 g(t)", R(1, 4) * (1 / (t - tm) + 1 / (tp - t)) - nu0 / (4 * (t - tm) * (tp - t)))

  # (9.10) scaling parameters and Taylor values at t_-
  a3 = 4 * mu**2 / (kap**2 * nu0)
  c0_s = sp.Symbol("c0", positive=True)  # c0^3 = a3
  gam0 = kap * c0_s / (2 * mu)
  ck.zero("S9.2 gam0^2 c0 nu0 = 1", (gam0**2 * c0_s * nu0).subs(c0_s**3, a3) - 1)
  sq_tm = r0 / 2  # sqrt(t_-(1 - t_-))
  ck.zero("S9.2 d(t_-) = 1", kap * (1 - 2 * tm) / (2 * mu * nu0 * sq_tm) - 1)
  a_tm = (tp - tm) / (nu0 * sq_tm)
  bp_tm = -1 / (nu0 * sq_tm)
  ck.zero("S9.2 a(t_-) = 2 mu / kap", a_tm - 2 * mu / kap)
  ck.zero("S9.2 b'(t_-) = -2 mu / (kap nu0)", bp_tm + 2 * mu / (kap * nu0))
  ck.zero("S9.2 (9.10) gam0 a(t_-) = c0", gam0 * a_tm - c0_s)
  ck.zero("S9.2 (9.10) bp/(gam0 c0) = -c0", (bp_tm / (gam0 * c0_s) + c0_s) * c0_s**2 - (c0_s**3 - a3))

  # Step 2 shearing matrix S_sh(t)
  lp, lm, g_s, M_s = sp.symbols("lp lm g M")
  S_sh = I2 + (g_s / M_s) * sp.Matrix([[0, lp / (lm - lp)], [lm / (lp - lm), 0]])
  Lm = sp.diag(lp, lm)
  ck.mat_zero("P9.4 S_sh cancellation", Lm * (S_sh - I2) - (S_sh - I2) * Lm + (g_s / M_s) * Lm * SIG1)

  # Step 3 z_sigma(t) identities (with S^2 = 4 mu^2 t(1-t) - kap^2)
  S2 = 4 * mu**2 * t * (1 - t) - kap**2
  ck.zero("P9.4 |z_sig|^2 = t/(1-t)", 4 * mu**2 * t**2 / (kap**2 + S2) - t / (1 - t))
  ck.zero("P9.4 Re z_sig", 2 * mu * t * kap / (kap**2 + S2) - kap / (2 * mu * (1 - t)))
  ck.zero("P9.4 |z_sig - 1|^2", 1 + t / (1 - t) - r0 / (1 - t) - (1 - r0) / (1 - t))
  for sig in (1, -1):
    ck.zero(
        f"P9.4 z_sig(1/2) sig={sig}",
        mu / (kap + I_SP * sig * mu * nu0) - (r0 - I_SP * sig * nu0),
    )

  # Step 4 basis matching at s_a and s_b
  xa, xb, gh = sp.symbols("xa xb gh", positive=True)  # gh = (gamma_0 h)^{1/2}
  rho_a = gh * xa  # here xa stands for x_a^{1/4}
  rho_b = gh * xb
  Ma = gh * sp.diag(1, 1 / gh**2) * sp.diag(1 / rho_a, rho_a) * Ul
  ck.mat_zero("P9.4 Step 4 match s_a", Ma - sp.Matrix([[1 / xa, 1 / xa], [xa, -xa]]))
  Mb = (1 / gh) * Ur.inv() * sp.diag(rho_b, 1 / rho_b) * sp.diag(1, gh**2)
  ck.mat_zero(
      "P9.4 Step 4 match s_b",
      Mb - R(1, 2) * sp.Matrix([[xb, -I_SP / xb], [xb, I_SP / xb]]),
  )
  ck.mat_zero("P9.4 Step 4 s_b (+)", Mb * sp.Matrix([1 / xb, I_SP * xb]) - sp.Matrix([1, 0]))
  ck.mat_zero("P9.4 Step 4 s_b (-)", Mb * sp.Matrix([1 / xb, -I_SP * xb]) - sp.Matrix([0, 1]))

  # Step 6 pairing, WKB phase, q0 phase, overall constant
  for sp_s in (1, -1):
    for s_s in (1, -1):
      qp = J0 * sp.Matrix([1, I_SP * sp_s])
      qs = J0 * sp.Matrix([1, I_SP * s_s])
      ck.zero(
          f"P9.4 (J_b q_{sp_s})^T E_+ q_{s_s}",
          ((JB * qp).T * Ep * qs)[0, 0] - 2 * I_SP * mu * nu0**2 * (1 - sp_s * s_s),
      )
  for Mv in (2, 3, 4, 5, 6, 7):
    sa = Mv // 2
    ma = Mv - sa - 1
    ma_sgn = 1 if ma % 2 == 0 else -1
    m_sgn = 1 if Mv % 2 == 0 else -1
    for sig in (1, -1):
      extra = I_SP * sig if sa == ma + 1 else sp.Integer(1)
      lhs_ph = ma_sgn * extra
      rhs_ph = -I_SP * sig * sp.exp(I_SP * sig * sp.pi * Mv / 2)
      ck.zero(f"P9.4 WKB phase M={Mv} sig={sig}", lhs_ph - rhs_ph)
    ck.zero(
        f"P9.4 e^{{-i pi M/2}} M={Mv}",
        sp.exp(-I_SP * sp.pi * Mv / 2) - m_sgn * sp.exp(I_SP * sp.pi * Mv / 2),
    )
  phi0, q0_s, eta_s = sp.symbols("phi0 q0 eta", real=True)
  for sig in (1, -1):
    zs = sp.exp(-I_SP * sig * phi0)
    ck.zero(
        f"P9.4 1 - z_sig^2 sig={sig}",
        1 - zs**2 - 2 * sp.sin(phi0) * sp.exp(I_SP * sig * (sp.pi / 2 - phi0)),
    )
    eta_c = eta_s - I_SP * sig * SQ3_SP * phi0
    sig0_s = sp.pi * SQ3_SP / 2
    ck.zero(
        f"P9.4 q0 phase sig={sig}",
        I_SP * q0_s * eta_s - sig * SQ3_SP * q0_s * (sp.pi / 2 - phi0)
        - I_SP * q0_s * (eta_c + I_SP * sig * sig0_s),
    )
  c2_s, om0_s = sp.symbols("c2 om0")
  cJ2 = kap / (4 * nu0**2 * mu)
  ck.zero(
      "P9.4 overall constant",
      (2 * I_SP * c2_s * om0_s) * (4 * I_SP * mu * nu0**2) * cJ2 * (-I_SP)
      - 2 * I_SP * kap * c2_s * om0_s,
  )

  # Lemma 9.2 symbolic: u = 1/r, (9.5) from J_sigma, (9.6), and reflection symmetry
  r_s, zs_s, kap_s, mu_s, sig0 = sp.symbols("r zs kap mu sig0", positive=True)
  u_inv = 1 / r_s
  lhs_sub = -(kap_s * u_inv / (2 * zs_s) + mu_s) / (u_inv**2 / zs_s**2 - 1) / zs_s / r_s**2
  rhs_sub = (kap_s / (2 * r_s * zs_s) + mu_s) / (r_s**2 * zs_s**2 - 1) * zs_s
  ck.zero("L9.2 u=1/r substitution", lhs_sub - rhs_sub)

  def g_sig_sp(sig, ev):
    return (
        sp.pi * kap_s / (2 * sp.sinh(sig0)) * sp.sin(ev + I_SP * sig * sig0)
        + I_SP * sig * sp.pi * mu_s / sp.cosh(sig0) * sp.cos(ev + I_SP * sig * sig0)
    )

  for sig in (1, -1):
    sum_tau = sum(
        sp.exp(I_SP * tau * eta_s) * sp.exp(-sig * tau * sig0)
        * (tau * sp.pi * kap_s / (4 * I_SP * sp.sinh(sig0))
           + I_SP * sig * sp.pi * mu_s / (2 * sp.cosh(sig0)))
        for tau in (1, -1)
    )
    ck.zero(f"L9.2 (9.5) tau-sum sig={sig}", sum_tau - g_sig_sp(sig, eta_s))
  ck.zero(
      "L9.2 (9.6)",
      g_sig_sp(1, eta_s - I_SP * sig0) - g_sig_sp(-1, eta_s + sp.pi + I_SP * sig0)
      - sp.pi * kap_s / sp.sinh(sig0) * sp.sin(eta_s),
  )
  ck.zero(
      "P9.4 g_+(-eta+pi-i sig0) = g_-(eta+i sig0)",
      g_sig_sp(1, -eta_s + sp.pi - I_SP * sig0) - g_sig_sp(-1, eta_s + I_SP * sig0),
  )

  # Step 1: A/B elimination and d_x d_y cos((x-y)/2)
  Fp0, Fm0, Fpp, Fmp = sp.symbols("Fp0 Fm0 Fpp Fmp")
  A0, Ap, B0, Bp = Fp0 - Fm0, Fpp - Fmp, Fp0 + Fm0, Fpp + Fmp
  ck.zero("P9.4 Step 1 A+B elim", (A0 + Ap) + (B0 - Bp) - 2 * (Fp0 - Fmp))
  xs, ys = sp.symbols("x y", real=True)
  ck.zero("P9.4 Step 1 sin(eta)=cos((x-y)/2)", sp.sin((xs - ys + sp.pi) / 2) - sp.cos((xs - ys) / 2))
  ck.zero("P9.4 Step 1 d_x d_y", sp.diff(sp.cos((xs - ys) / 2), xs, ys) - R(1, 4) * sp.cos((xs - ys) / 2))

  # Lemma 9.2 certified acb.integral check at 4 sample (r0, sig, eta_c) points
  ii = acb(0, 1)
  pi_a = arb.pi()
  gam = arb(3).sqrt()
  sig0_a = pi_a * gam / 2
  T_cut = 100
  eT = (-arb(T_cut)).exp()

  def g1_acb(kap_a, mu_a, z_a, eta_a):
    # |z_a| = 1, z_a = e^{+-i phi0} with phi0 in (0, pi/2)
    tot = acb(0)
    for tau in (1, -1):
      c0_a = kap_a * (ii * tau * pi_a / 3).exp() / (2 * ii * tau * gam)
      def fn(tv, _an, tau=tau):
        uv = (-tv).exp()
        return ((kap_a * uv * z_a / 2 + mu_a) / (uv * uv * z_a * z_a - 1)) * z_a * ((-1 + ii * tau * gam) * tv).exp()
      Iv = acb.integral(fn, 0, T_cut, rel_tol=arb(2) ** (-115), abs_tol=arb(2) ** (-115))
      # For t >= T_cut, u <= e^{-T_cut} < 1/2, |u^2 z^2 - 1| >= 3/4
      tail = (abs(kap_a) / 2 + abs(mu_a)) * arb(4) / 3 * eT
      Iv = Iv + acb(arb(0, tail), arb(0, tail))
      tot += (c0_a + Iv) * (ii * tau * eta_a).exp()
    return tot

  for kap_n, mu_n, ec_re, ec_im in [(3, 5, 1, 0), (4, 5, 7, 2)]:
    kap_a = arb(kap_n) / 5
    mu_a = arb(mu_n) / 5
    phi0_a = (kap_a / mu_a).acos()
    ec_a = acb(ec_re) / 4 + ii * acb(ec_im) / 5
    for sig in (1, -1):
      zs_a = (-ii * sig * phi0_a).exp()
      zms_a = (ii * sig * phi0_a).exp()
      eta_a = ec_a + ii * sig * gam * phi0_a
      lhs_g = g1_acb(kap_a, mu_a, zs_a, eta_a) + g1_acb(kap_a, mu_a, zms_a, -eta_a + pi_a)
      rhs_g = (
          pi_a * kap_a / (2 * sig0_a.sinh()) * (ec_a + ii * sig * sig0_a).sin()
          + ii * sig * pi_a * mu_a / sig0_a.cosh() * (ec_a + ii * sig * sig0_a).cos()
      )
      ck.acb_contains_zero(
          f"L9.2 (9.5) acb r0={kap_n}/{mu_n} sig={sig}",
          lhs_g - rhs_g,
          arb(10) ** (-30),
      )

  # Lemma 9.1 Airy: symbolic phases, cubic expansion, arc-angle bounds, acb.airy
  zh_s, w_s = sp.symbols("zh w")
  ck.zero(
      "L9.1 cubic expansion",
      (zh_s + w_s) ** 3 / 3 - zh_s**2 * (zh_s + w_s)
      - (-R(2, 3) * zh_s**3 + zh_s * w_s**2 + w_s**3 / 3),
  )
  ck.zero("L9.1 -omega e^{i pi/6} = e^{-i pi/6}", -sp.exp(2 * I_SP * sp.pi / 3) * sp.exp(I_SP * sp.pi / 6) - sp.exp(-I_SP * sp.pi / 6))
  ck.zero("L9.1 -omega e^{i pi/12} = e^{-i pi/4}", -sp.exp(2 * I_SP * sp.pi / 3) * sp.exp(I_SP * sp.pi / 12) - sp.exp(-I_SP * sp.pi / 4))
  ck.zero("L9.1 -omega^2 e^{-i pi/12} = e^{i pi/4}", -sp.exp(4 * I_SP * sp.pi / 3) * sp.exp(-I_SP * sp.pi / 12) - sp.exp(I_SP * sp.pi / 4))
  ck.zero("L9.1 -omega e^{-i pi/3} = omega^2", -sp.exp(2 * I_SP * sp.pi / 3) * sp.exp(-I_SP * sp.pi / 3) - sp.exp(4 * I_SP * sp.pi / 3))
  ck.zero("L9.1 -omega^2 e^{i pi/3} = omega", -sp.exp(4 * I_SP * sp.pi / 3) * sp.exp(I_SP * sp.pi / 3) - sp.exp(2 * I_SP * sp.pi / 3))

  # Arc-angle bounds in Lemma 9.1 (exact endpoints + certified arb over full intervals)
  th1 = (pi_a / 3).union(11 * pi_a / 24)
  th2 = (11 * pi_a / 24).union(pi_a / 2)
  arg_zh = (-pi_a / 3).union(pi_a / 3)
  ck.require(
      "L9.1 arc1 3*th in [pi, 11pi/8] and arc2 in [11pi/8, 3pi/2]",
      3 * Fraction(1, 3) == 1
      and 3 * Fraction(11, 24) == Fraction(11, 8)
      and 3 * Fraction(1, 2) == Fraction(3, 2),
  )
  ck.zero("L9.1 cos(11pi/8) = -sin(pi/8)", sp.cos(R(11, 8) * sp.pi) + sp.sin(sp.pi / 8))
  ck.arb_lt("L9.1 cos(3 th) < -3/8 on arc1", (3 * th1).cos(), -arb(3) / 8)
  ck.arb_lt("L9.1 -sin(pi/8) < 0", -(pi_a / 8).sin(), arb(0))
  ck.zero("L9.1 cos(3pi/2) = 0", sp.cos(R(3, 2) * sp.pi))
  ck.require(
      "L9.1 arc2 angle range",
      Fraction(11, 12) - Fraction(1, 3) == Fraction(7, 12)
      and Fraction(1, 1) + Fraction(1, 3) == Fraction(4, 3),
  )
  ck.arb_lt("L9.1 cos(2th+arg) < -1/4 on arc2", (2 * th2 + arg_zh).cos(), -arb(1) / 4)
  ck.arb_lt("L9.1 cos(4pi/3) < -sin(pi/12)", (4 * pi_a / 3).cos(), -(pi_a / 12).sin())
  ck.zero("L9.1 cos(7pi/12) = -sin(pi/12)", sp.cos(R(7, 12) * sp.pi) + sp.sin(sp.pi / 12))

  # Certified acb.airy checks: connection, Wronskian, (9.3), (9.4), (9.2)
  om_a = (2 * ii * pi_a / 3).exp()
  om2_a = om_a * om_a
  for z_t in (acb(1) + ii / 2, acb(-3) + 2 * ii):
    s_ai = z_t.airy_ai() + om_a * (om_a * z_t).airy_ai() + om2_a * (om2_a * z_t).airy_ai()
    ck.acb_contains_zero(f"L9.1 Ai 3-term {z_t.real.mid().str(2)}", s_ai, arb(10) ** (-25))

  def X_airy(yv):
    zv = -acb(yv)
    ai0, aip0, _, _ = zv.airy()
    ai1, aip1, _, _ = (om_a * zv).airy()
    return acb_mat([[ai0, ai1], [-aip0, -om_a * aip1]])

  det_exp = -(-ii * pi_a / 6).exp() / (2 * pi_a)
  for yv in (-5, 0, 7):
    ck.acb_contains_zero(f"L9.1 det X({yv})", X_airy(yv).det() - det_exp, arb(10) ** (-25))

  # (9.3) at |z| = 16, arg z in {0, 2pi/3, -2pi/3}
  for ang_n in (0, 2, -2):
    zv = arb(16) * (ii * ang_n * pi_a / 3).exp()
    ai, aip, _, _ = zv.airy()
    zh = zv.sqrt()
    zq = zh.sqrt()
    ef = (-acb(2) / 3 * zv * zh).exp()
    ai_as = ef / (2 * pi_a.sqrt() * zq)
    aip_as = -zq * ef / (2 * pi_a.sqrt())
    ck.arb_lt(f"L9.1 (9.3) Ai ang={ang_n}pi/3", abs(ai / ai_as - 1), arb(1) / 100)
    ck.arb_lt(f"L9.1 (9.3) Ai' ang={ang_n}pi/3", abs(aip / aip_as - 1), arb(1) / 100)

  # (9.2) at x_a = 16, x_b = 25 (using exact 2x2 adjugate and verified det)
  xa_a, xb_a = arb(16), arb(25)
  Xa = X_airy(-xa_a)
  ck.acb_contains_zero("L9.1 det X(-16)", Xa.det() - det_exp, arb(10) ** (-25))
  Xa_inv = acb_mat([[Xa[1, 1], -Xa[0, 1]], [-Xa[1, 0], Xa[0, 0]]]) * (acb(1) / Xa.det())
  Phi = X_airy(xb_a) * Xa_inv
  vin = acb_mat([[xa_a ** (-arb(1) / 4)], [xa_a ** (arb(1) / 4)]])
  vout = Phi * vin
  pred = acb_mat([[0], [0]])
  for sig in (1, -1):
    ph = (ii * sig * (arb(2) / 3 * xb_a ** (arb(3) / 2) - pi_a / 4)).exp()
    pred = pred + acb_mat([[ph * xb_a ** (-arb(1) / 4)], [ph * ii * sig * xb_a ** (arb(1) / 4)]])
  grow = (arb(2) / 3 * xa_a ** (arb(3) / 2)).exp()
  diff = vout - pred * grow
  d_norm = (
      (1 + xb_a) ** (arb(1) / 2) * abs(diff[0, 0]) ** 2
      + (1 + xb_a) ** (-arb(1) / 2) * abs(diff[1, 0]) ** 2
  ).sqrt() / grow
  ck.arb_lt("L9.1 (9.2) xa=16, xb=25", d_norm, arb(1) / 100)

  print(f"[f] Section 9: {ck.passed - start} checks passed")


def check_inequalities(ck):
  start = ck.passed
  sq2 = arb(2).sqrt()
  sq3 = arb(3).sqrt()
  pi_a = arb.pi()

  ck.arb_lt("L3.2 2/sqrt(3) < 5/3", arb(2) / sq3, arb(5) / 3)
  ck.require("L3.2 5/3 + 4/3 = 3, 4/3 + 2 <= 4", Fraction(5, 3) + Fraction(4, 3) == 3 and Fraction(4, 3) + 2 <= 4)
  ck.require("L3.3 1 + 3 + 5/10 <= 5", Fraction(1) + 3 + Fraction(5, 10) <= 5)
  ck.require("L3.3 15/48 <= 1/2", Fraction(15, 48) <= Fraction(1, 2))
  ck.require("L3.3 1 + 8/20 <= 4", 1 + Fraction(8, 20) <= 4)
  # (1 + eta)(1 + 3 eta/2) - (1 + 11 eta/4) = eta * (3 eta/2 - 1/4) < 0 on (0, 1/8)
  eta_s = sp.Symbol("eta")
  ck.zero("P3.4 eta poly", (1 + eta_s) * (1 + R(3, 2) * eta_s) - (1 + R(11, 4) * eta_s) - eta_s * (R(3, 2) * eta_s - R(1, 4)))
  ck.require("P3.4 3/2 * 1/8 < 1/4", Fraction(3, 2) * Fraction(1, 8) < Fraction(1, 4))
  ck.require("L4.2 2*(1-1/40) = 39/20 > 19/10", 2 * (1 - Fraction(1, 40)) == Fraction(39, 20) > Fraction(19, 10))
  ck.require("L4.3 2*(1-1/20) > 37/20", 2 * (1 - Fraction(1, 20)) > Fraction(37, 20))
  ck.require("L4.3 1-1/20 > 9/10", 1 - Fraction(1, 20) > Fraction(9, 10))
  ck.require("L4.3 9/10 + 2/5 > 6/5 > 21/20", Fraction(9, 10) + Fraction(2, 5) > Fraction(6, 5) > Fraction(21, 20))
  ck.arb_le("S4.3 1/2 + sqrt(3)/2 <= 2", arb(1) / 2 + sq3 / 2, arb(2))
  ck.arb_lt("S4.3 1/(2 sqrt(3)) < 1", arb(1) / (2 * sq3), arb(1))
  ck.require("L4.3 8/(10*16) <= 1/4", Fraction(8, 160) <= Fraction(1, 4))
  ck.require("P5.1 4/(10*16) <= 1/2", Fraction(4, 160) <= Fraction(1, 2))
  ck.arb_le("P5.1 9 + 2 sqrt(3) <= 20", arb(9) + 2 * sq3, arb(20))
  ck.arb_lt("P5.1 9 pi / (4 sqrt(3)) < 8", 9 * pi_a / (4 * sq3), arb(8))
  ck.arb_lt("P5.1 pi^2 / 2 < 8", pi_a**2 / 2, arb(8))
  ck.arb_lt("P9.4 pi sqrt(3) / 2 < 3", pi_a * sq3 / 2, arb(3))
  ck.require("P6.5 S_0 exponents", Fraction(1, 10) + Fraction(1, 20) == Fraction(3, 20) and Fraction(1, 2) - Fraction(3, 20) == Fraction(7, 20))
  ck.require("S7 (7.1) 4*(7/64)/2 = 7/32", 4 * Fraction(7, 64) / 2 == Fraction(7, 32))
  ck.require("P7.1 1/8 * 1/4 > 1/40", Fraction(1, 8) * Fraction(1, 4) > Fraction(1, 40))
  ck.arb_lt("L8.2 2/3 < cos(1/2)", arb(2) / 3, (arb(1) / 2).cos())
  ck.require("P8.3 1/2 - (1/2)^2/24 > 1/4", Fraction(1, 2) - Fraction(1, 96) > Fraction(1, 4))
  ck.require("P8.3 3/4 > 1/2", Fraction(3, 4) > Fraction(1, 2))
  ck.arb_lt("L9.3 5 + 2 sqrt(2) < 8", arb(5) + 2 * sq2, arb(8))
  ck.require("L9.3 5/2 * 1/3 = 5/6 < 1", Fraction(5, 2) * Fraction(1, 3) == Fraction(5, 6) < 1)
  # Section 9.3 exponent arithmetic (h = M^{-1/3}, Y = M^{1/15})
  eh = Fraction(-1, 3)
  eY = Fraction(1, 15)
  ck.require("P9.4 Y^{-3/2} = M^{-1/10}", eY * Fraction(-3, 2) == Fraction(-1, 10))
  ck.require("P9.4 Y h^2 = M^{-3/5}", eY + 2 * eh == Fraction(-3, 5))
  ck.require("P9.4 (Y h^2)^{1/2} = M^{-3/10}", (eY + 2 * eh) / 2 == Fraction(-3, 10))
  ck.require("P9.4 (M Y h^2)^{-1} = M^{-2/5}", -(1 + eY + 2 * eh) == Fraction(-2, 5))
  ck.require("P9.4 Y^{7/2} h = M^{-1/10}", eY * Fraction(7, 2) + eh == Fraction(-1, 10))
  ck.require("P9.4 Y^{1/2} h < 0", eY / 2 + eh < 0)
  ck.require("P9.4 Y^{5/2} h^2 < 0", eY * Fraction(5, 2) + 2 * eh < 0)
  ck.require("P9.4 1/100 - 1/10 = -9/100", Fraction(1, 100) - Fraction(1, 10) == Fraction(-9, 100))
  ck.require("P9.4 1/100 - 9/100 = -2/25", Fraction(1, 100) - Fraction(9, 100) == Fraction(-2, 25))
  ck.require("P9.4 1/3 - 8 < -7 and 1/3 - 9 < -8", Fraction(1, 3) - 8 < -7 and Fraction(1, 3) - 9 < -8)
  ck.require("P9.4 (9.12) -8 + 2 + 1/100 < -5", -8 + 2 + Fraction(1, 100) < -5)
  ck.require("P9.4 A_1/100 = 10 > 9", Fraction(1000, 100) == 10 > 9)
  ck.require("S10 19/10 - 1 = 9/10 > 0", Fraction(19, 10) - 1 == Fraction(9, 10) > 0)

  print(f"[g] Elementary inequalities & exponents: {ck.passed - start} checks passed")


def parse_prec(text):
  try:
    val = int(text, 10)
  except ValueError as exc:
    raise argparse.ArgumentTypeError(f"invalid integer precision: {text!r}") from exc
  if val < 128 or val > 2000:
    raise argparse.ArgumentTypeError("precision must be in [128, 2000]")
  return val


def main(argv=None):
  parser = argparse.ArgumentParser(
      description="Independent exact and interval-arithmetic check for PC-90610.",
      allow_abbrev=False,
  )
  parser.add_argument(
      "--prec",
      type=parse_prec,
      default=200,
      help="Working precision in bits for python-flint arb/acb (128..2000, default 200).",
  )
  args = parser.parse_args(argv)

  t0 = time.monotonic_ns()
  ctx.prec = args.prec
  print(
      f"PC-90610 verify.py | Python {sys.version.split()[0]} | "
      f"sympy {sp.__version__} | python-flint {flint.__version__} | "
      f"prec={args.prec} bits"
  )

  ck = Checker()
  check_sec2_3(ck)
  check_sec4_5(ck)
  check_sec6(ck)
  check_sec7(ck)
  check_sec8(ck)
  check_sec9(ck)
  check_inequalities(ck)

  elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
  print(
      f"Summary: {ck.passed} passed, {ck.failed} failed "
      f"(elapsed {elapsed_ms // 1000}.{elapsed_ms % 1000:03d} s)"
  )
  if ck.failed == 0 and ck.passed > 0:
    print("VERIFIED")
    return 0
  print("NOT VERIFIED")
  return 1


if __name__ == "__main__":
  sys.exit(main())
