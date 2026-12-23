#!/usr/bin/env python3
"""Standalone exact-arithmetic verifier for PC-90645 (p_th >= 1/100 = 0.01).

Uses only the Python 3 standard library (int and fractions.Fraction, zero
floating-point arithmetic, zero runtime assert statements) together with a
64-bit C++17 compiler (g++, c++, or clang++) to compile and run the companion
exact-integer shape-DP verifier verify_dp.cpp inside a temporary directory.

Checks performed:
  1. BCC lattice <-> Freudenthal-Kuhn triangulation isomorphism, strict
     Delaunay empty-sphere property of all 6 tetrahedron types (radius^2 = 5/4),
     star counts (14/36/24), and the Kubica-Preskill Eq. (D13) baseline.
  2. Explicit 23-orbit C_3-symmetric Sweep Rule phi (Table 1 of proof.md):
     exhaustive verification on all 63 nonempty even subsets of P, membership
     in [1, Appendix B] and [1, Appendix A, condition (ii)], mid = empty,
     |ext| <= 1, safe sets S_i, fixed points, local filling psi on all 4096
     chains in St_2^+(0) (64 in ker A), and Q_i boundary properties.
  3. Exhaustive verification of the (X, Z) domination lemma over all 7-vertex
     past-cube configurations (including W_ep[0..2] and Y_i closure).
  4. Exact Fraction parameter bounds, monotonicity preconditions (p_0 < 1/12,
     empty chain excluded), tag sub-multiplicativity, all (u, S) and
     pusher-count inequalities, exact G_0 and S_1d shortcut weights, and an
     independent BFS check of fixed triangular-lattice site animals (k = 1..8).
  5. Compilation and execution of verify_dp.cpp (--selftest and certified run),
     verification of every echoed 2^88-scaled input, exact first-crossing
     convolution for T_0, and assembly of P_exit, S_0, and S_0^3 * P_exit.
  6. Pure-integer 64-bit normalized upward-rounded dyadic verification of the
     pre-box (m_* = 5) + overlap-plus-peel recursion up to M, plus exact
     Fraction verification of the analytic doubling-block tail.
  7. Supplementary exact checks (not relied on by the proof, deterministic
     64-bit integer LCG): brute-force port-labeled rooted tree counts;
     end-to-end Sweep Decoder + (X, Z) + G_0^A + directed-path trials on Omega;
     3-torus decoding with G_0-based exact 3-chain boundary filling
     d_3(beta) == eps + rho on both L*Z^3 (with H^2(T^3; F_2) cocycle pairing
     I_3) and Phi^{-1}((2L*Z)^3); and pre-box + overlap-plus-peel cluster
     isolation, T_k <= 3*k*S_0, and explicit k=3 cone filling on Z^3.
"""

from collections import defaultdict
from fractions import Fraction
import itertools
import os
import shutil
import subprocess
import sys
import tempfile

# --- Proof parameters (all exact integers / Fractions) ---

P0 = Fraction(1, 100)
SHIFT = 88
ONE_FP = 1 << SHIFT

# Rational upper bounds passed to verify_dp.cpp (verified in Section [4]).
PARAM_UB = {
    "pn": Fraction(46132621, 50000000),
    "q1_push": Fraction(496217, 6250000),
    "qc": Fraction(7351, 250000),
    "q0": Fraction(88309, 100000000),
    "q0zX1": Fraction(189513, 100000000),
    "q0zX2": Fraction(261501, 100000000),
    "q0zX3": Fraction(79197, 25000000),
    "q0zZ": Fraction(733779, 100000000),
    "qz0": Fraction(55523, 50000000),
    "qz1": Fraction(27, 1000),
    "qz1b": Fraction(35, 10000),
    "a_s0": Fraction(27, 100),
    "a_bd": Fraction(26, 1000),
}
F_WT_UB = Fraction(4, 101)

# Shape-DP and cutoff parameters.
PR_TH = Fraction(1, 10**17)
PK_DIV = 5
S_MAX = 22
SPAN_MAX = 12
KMAX_CAP = 5
A_MAX = 46
A_STEPS = A_MAX + 1
T0 = 66
R_B = 25
R_F = 14
R_P = 36
MU_B = Fraction(3, 1)
MU_P = Fraction(11, 5)
MU_F = Fraction(6, 1)
WARM_STEPS = 12

# Pre-box + overlap-plus-peel parameters.
PU_TARGET = Fraction(1, 500)  # 0.002
M_STAR = 5
M_PEEL = 1500
Z0_PEEL = Fraction(28, 25)    # 1.12
Z_INF = Fraction(101, 100)    # 1.01
LAM_LO = Fraction(129, 1250)  # 0.1032 <= ln(1.12 / 1.01)
USE_TK = True


class _Lcg:
  """Deterministic 64-bit integer PRNG for supplementary checks only."""

  def __init__(self, seed: int) -> None:
    self._state = seed & ((1 << 64) - 1)

  def randrange(self, n: int) -> int:
    self._state = (
        6364136223846793005 * self._state + 1442695040888963407
    ) & ((1 << 64) - 1)
    return (self._state >> 32) % n


def require(cond: bool, msg: str) -> None:
  if not cond:
    raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def ceil_fp(x: Fraction) -> int:
  require(x >= 0, "ceil_fp expects nonnegative Fraction")
  return (x.numerator * ONE_FP + x.denominator - 1) // x.denominator


def fmt_dec(x: Fraction, digits: int, mode: str) -> str:
  """Format a nonnegative Fraction to fixed decimal digits (floor or ceil)."""
  require(x >= 0, "fmt_dec expects nonnegative Fraction")
  scale = 10**digits
  num = x.numerator * scale
  den = x.denominator
  if mode == "floor":
    q = num // den
  elif mode == "ceil":
    q = (num + den - 1) // den
  else:
    raise ValueError(mode)
  whole, frac = divmod(q, scale)
  return f"{whole}.{frac:0{digits}d}"


def fmt_sci_ceil(x: Fraction, frac_digits: int = 4) -> str:
  """Format a nonnegative Fraction as d.dddd e+-kk, strictly rounded UP."""
  require(x >= 0, "fmt_sci_ceil expects nonnegative Fraction")
  if x == 0:
    return "0." + ("0" * frac_digits) + "e+00"
  # Find integer exp such that 10^exp <= x < 10^(exp+1).
  num, den = x.numerator, x.denominator
  exp = 0
  if num >= den:
    while num >= den * (10 ** (exp + 1)):
      exp += 1
  else:
    while num * (10 ** (-exp)) < den:
      exp -= 1
  # Compute ceil(x * 10^(frac_digits - exp)).
  sh = frac_digits - exp
  if sh >= 0:
    sn, sd = num * (10**sh), den
  else:
    sn, sd = num, den * (10 ** (-sh))
  q = (sn + sd - 1) // sd
  scale = 10**frac_digits
  if q == 10 * scale:
    q = scale
    exp += 1
  whole, frac = divmod(q, scale)
  sign = "+" if exp >= 0 else "-"
  return f"{whole}.{frac:0{frac_digits}d}e{sign}{abs(exp):02d}"


def exp_bounds(x: Fraction, n: int = 12) -> tuple[Fraction, Fraction]:
  """Return (lo, hi) with lo <= exp(x) <= hi for 0 <= x <= 1."""
  require(isinstance(x, Fraction), "x must be Fraction")
  require(Fraction(0) <= x <= Fraction(1), "x out of [0, 1]")
  s = Fraction(1)
  term = Fraction(1)
  for k in range(1, n + 1):
    term = term * x / k
    s += term
  nxt = term * x / (n + 1)
  return s, s + 2 * nxt


# --- Lattice primitives (0-indexed basis e_0, e_1, e_2) ---

ZERO = (0, 0, 0)
U = (1, 1, 1)
P = [v for v in itertools.product((0, 1), repeat=3) if v != ZERO]
PIDX = {v: i for i, v in enumerate(P)}
E = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
E2 = [(0, 1, 1), (1, 0, 1), (1, 1, 0)]


def leq(u, v) -> bool:
  return u[0] <= v[0] and u[1] <= v[1] and u[2] <= v[2]


def add(u, v):
  return (u[0] + v[0], u[1] + v[1], u[2] + v[2])


def sub(u, v):
  return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def sup_set(vs):
  return (max(v[0] for v in vs), max(v[1] for v in vs), max(v[2] for v in vs))


def inf_set(vs):
  return (min(v[0] for v in vs), min(v[1] for v in vs), min(v[2] for v in vs))


def ht(v) -> int:
  return v[0] + v[1] + v[2]


def phi_to_xyz(v):
  a, b, c = v
  return (-a + b + c, a - b + c, a + b - c)


def phi_inv_to_abc(w):
  x, y, z = w
  require(x % 2 == y % 2 == z % 2, "point not in BCC lattice")
  return ((y + z) // 2, (x + z) // 2, (x + y) // 2)


def det3(m) -> int:
  return (
      m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
      - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
      + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
  )


FACES = [(a, b) for a in P for b in P if a != b and leq(a, b)]
FIDX = {f: i for i, f in enumerate(FACES)}
FACE_TYPES = [(ZERO, a, b) for a, b in FACES]
TET_TYPES = []
for _perm in itertools.permutations(range(3)):
  _cur = [0, 0, 0]
  _vs = [ZERO]
  for _idx in _perm:
    _cur[_idx] = 1
    _vs.append(tuple(_cur))
  TET_TYPES.append(tuple(_vs))

Q = [
    [FIDX[(E[j], add(E[j], E[k]))], FIDX[(E[k], add(E[j], E[k]))]]
    for i in range(3)
    for j, k in [[x for x in range(3) if x != i]]
]
Q_MASKS = [
    [((1 << Q[i][0]) if b & 1 else 0) | ((1 << Q[i][1]) if b & 2 else 0)
     for b in range(4)]
    for i in range(3)
]

TETS = []
HEX_TO_TET = {}
for _i in range(3):
  for _j in range(3):
    if _i == _j:
      continue
    _k = 3 - _i - _j
    _eij = add(E[_i], E[_j])
    _ejk = add(E[_j], E[_k])
    _fh = FIDX[(E[_i], _eij)]
    _loc = (1 << _fh) | (1 << FIDX[(E[_i], U)]) | (1 << FIDX[(_eij, U)])
    _rf = FIDX[(E[_j], _ejk)]
    _bit = 1 << Q[_i].index(_rf)
    HEX_TO_TET[_fh] = len(TETS)
    TETS.append((_i, _bit, _loc, 1 << _rf, (ZERO, E[_i], _eij, U)))


def f_A(F: int) -> int:
  m = 0
  for idx in range(12):
    if (F >> idx) & 1:
      a, b = FACES[idx]
      m ^= (1 << PIDX[a]) ^ (1 << PIDX[b])
  return m


def c_bit(F: int, i: int) -> int:
  return (f_A(F) >> PIDX[E[i]]) & 1


def extra_info(F: int):
  es = set()
  for idx in range(12):
    if (F >> idx) & 1:
      a, b = FACES[idx]
      for e in ((ZERO, a), (ZERO, b), (a, b)):
        if e in es:
          es.remove(e)
        else:
          es.add(e)
  aset = {y for x, y in es if x == ZERO}
  vs = {v for x, y in es for v in (x, y) if v != ZERO}
  ext = vs - aset
  mid = {v for v in ext if any(x == v for x, _ in es)}
  return aset, ext, mid, es


def psi_of(D: int):
  tm = 0
  pm = [0, 0, 0]
  pb = [0, 0, 0]
  for fh, ti in HEX_TO_TET.items():
    if (D >> fh) & 1:
      i, bit, _, rf, _ = TETS[ti]
      tm |= 1 << ti
      pm[i] ^= rf
      pb[i] ^= bit
  return tm, pm, (pb[0], pb[1], pb[2])


def rot_v(v):
  return (v[2], v[0], v[1])


def rot_f(fi: int) -> int:
  a, b = FACES[fi]
  return FIDX[(rot_v(a), rot_v(b))]


def rot_F(F: int) -> int:
  return sum(1 << rot_f(i) for i in range(12) if (F >> i) & 1)


def rot_A(A: int) -> int:
  return sum(1 << PIDX[rot_v(P[i])] for i in range(7) if (A >> i) & 1)


def _pv(s: str):
  return (int(s[0]), int(s[1]), int(s[2]))


# Explicit 23 C_3-orbit representatives of phi (Table 1 of proof.md).
# Each entry is (orbit_size, A_vertices, phi_faces_as_pairs_of_P).
PHI_ORBITS = [
    (3, ("010", "001"), (("001", "011"), ("010", "011"))),
    (3, ("001", "011"), (("001", "011"),)),
    (3, ("010", "011"), (("010", "011"),)),
    (3, ("100", "011"), (("011", "111"), ("100", "111"))),
    (3, ("101", "011"), (("011", "111"), ("101", "111"))),
    (3, ("001", "111"), (("001", "111"),)),
    (3, ("011", "111"), (("011", "111"),)),
    (3, ("100", "010", "001", "011"), (("001", "101"), ("010", "011"), ("100", "101"))),
    (3, ("010", "001", "101", "011"), (("001", "101"), ("010", "011"))),
    (3, ("100", "001", "101", "011"), (("001", "011"), ("100", "101"))),
    (3, ("100", "010", "101", "011"), (("010", "011"), ("100", "101"))),
    (3, ("001", "110", "101", "011"), (("001", "101"), ("011", "111"), ("110", "111"))),
    (3, ("010", "001", "011", "111"), (("001", "011"), ("010", "011"), ("011", "111"))),
    (1, ("100", "010", "001", "111"), (("001", "111"), ("010", "111"), ("100", "111"))),
    (3, ("100", "001", "011", "111"), (("001", "101"), ("011", "111"), ("100", "101"))),
    (3, ("100", "010", "011", "111"), (("010", "011"), ("100", "111"))),
    (3, ("001", "101", "011", "111"), (("001", "101"), ("011", "111"))),
    (3, ("010", "101", "011", "111"), (("010", "011"), ("101", "111"))),
    (3, ("100", "101", "011", "111"), (("011", "111"), ("100", "101"))),
    (1, ("110", "101", "011", "111"), (("011", "111"), ("101", "111"), ("110", "111"))),
    (1, ("100", "010", "001", "110", "101", "011"), (("001", "011"), ("010", "110"), ("100", "101"))),
    (3, ("100", "010", "001", "101", "011", "111"), (("001", "011"), ("010", "011"), ("011", "111"), ("100", "101"))),
    (3, ("010", "001", "110", "101", "011", "111"), (("001", "101"), ("010", "110"), ("011", "111"))),
]

SF0 = [FIDX[((1, 0, 0), (1, 1, 0))], FIDX[((1, 1, 0), (1, 1, 1))]]
SF = [SF0, [rot_f(x) for x in SF0], [rot_f(rot_f(x)) for x in SF0]]
S_SAFE = [
    {Q_MASKS[i][b] ^ f for b in range(4) for f in (0, 1 << SF[i][0], 1 << SF[i][1])}
    for i in range(3)
]
W_PP_SET = {
    (1 << FIDX[(E2[i], U)]) | (1 << FIDX[(E2[j], U)])
    for i in range(3)
    for j in range(i + 1, 3)
}
W_EP_LIST = [(1 << FIDX[(E[i], U)]) | (1 << FIDX[(E2[i], U)]) for i in range(3)]
Q_LIST = [Q_MASKS[i][3] for i in range(3)]


def check_lattice() -> None:
  print("[1] Checking BCC <-> Freudenthal-Kuhn isomorphism, Delaunay, and baseline")
  basis = [phi_to_xyz(e) for e in E]
  require(basis == [(-1, 1, 1), (1, -1, 1), (1, 1, -1)], "basis mismatch")
  require(det3(basis) == 4, "det(Phi) != 4")
  for v in itertools.product(range(-3, 4), repeat=3):
    w = phi_to_xyz(v)
    require(w[0] % 2 == w[1] % 2 == w[2] % 2, "parity mismatch")
    require(phi_inv_to_abc(w) == v and sum(w) == ht(v), "Phi inverse/height")
  for w in itertools.product(range(-4, 5), repeat=3):
    if w[0] % 2 == w[1] % 2 == w[2] % 2:
      require(phi_to_xyz(phi_inv_to_abc(w)) == w, "Phi roundtrip")
  bcc_edges = [
      (sx, sy, sz) for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)
  ] + [(2, 0, 0), (-2, 0, 0), (0, 2, 0), (0, -2, 0), (0, 0, 2), (0, 0, -2)]
  require(len(bcc_edges) == 14 and all(sum(e) != 0 for e in bcc_edges), "edges")
  require({phi_inv_to_abc(e) for e in bcc_edges if sum(e) > 0} == set(P), "fut")
  require({phi_inv_to_abc(e) for e in bcc_edges if sum(e) < 0} == {sub(ZERO, a) for a in P}, "past")
  for perm, tet in zip(itertools.permutations(range(3)), TET_TYPES):
    pts = [phi_to_xyz(v) for v in tet]
    d2 = sorted(sum((p[i] - q[i]) ** 2 for i in range(3)) for p, q in itertools.combinations(pts, 2))
    require(d2 == [3, 3, 3, 3, 4, 4], "disphenoid edge lengths")
    mat = [[pts[j][i] - pts[0][i] for i in range(3)] for j in (1, 2, 3)]
    require(abs(det3(mat)) == 4, "tet |det| != 4")
    cc = [Fraction(0), Fraction(0), Fraction(0)]
    cc[perm[2]] = Fraction(1)
    cc[perm[1]] = Fraction(1, 2)
    r2 = Fraction(5, 4)
    for p in pts:
      require(sum((Fraction(p[i]) - cc[i]) ** 2 for i in range(3)) == r2, "on sphere")
    pset = set(pts)
    for w in itertools.product(range(-3, 5), repeat=3):
      if w[0] % 2 == w[1] % 2 == w[2] % 2 and w not in pset:
        require(sum((Fraction(w[i]) - cc[i]) ** 2 for i in range(3)) > r2, "empty sphere")
  st1 = {(ZERO, a) for a in P} | {(sub(ZERO, a), ZERO) for a in P}
  st2 = {tuple(add(x, sub(ZERO, q)) for x in ft) for ft in FACE_TYPES for q in ft}
  st3 = {tuple(add(x, sub(ZERO, q)) for x in tt) for tt in TET_TYPES for q in tt}
  require(len(FACES) == 12 and (len(st1), len(st2), len(st3)) == (14, 36, 24), "stars")
  q_kp = 6 * 2 * 3
  denom_kp = (((2 * q_kp) ** 3 * 24) ** 2) * 36
  require(denom_kp == 2888816545234944, "Eq. (D13) denominator")
  p_kp = Fraction(1, denom_kp)
  ratio_kp = P0 / p_kp
  require(ratio_kp == Fraction(722204136308736, 25), "ratio_kp")
  require(Fraction(288, 100) * 10**13 < ratio_kp < Fraction(289, 100) * 10**13, "ratio_kp bracket")
  ratio_prev = P0 / Fraction(29, 25000)
  require(ratio_prev == Fraction(250, 29), "ratio_prev")
  print(f"  PASS: det(Phi)=4, |St_1|=14, |St_2|=36, |St_3|=24, 6 strict Delaunay disphenoids.")
  print(f"  Eq. (D13) baseline: 1/{denom_kp}; p_0/p*_th = {ratio_kp} (> 2.88e13); p_0/(29/25000) = {ratio_prev}.")


def check_rule():
  print("[2] Checking explicit 23-orbit C_3-symmetric Sweep Rule phi and psi")
  require(len(PHI_ORBITS) == 23, "expected 23 orbits")
  phi = {0: 0}
  seen_orbs = 0
  for sz, a_strs, f_strs in PHI_ORBITS:
    am = 0
    for s in a_strs:
      am |= 1 << PIDX[_pv(s)]
    require(am.bit_count() == len(a_strs) and am.bit_count() % 2 == 0 and am != 0, "bad A")
    fm = 0
    for sa, sb in f_strs:
      fi = FIDX[(_pv(sa), _pv(sb))]
      require(not ((fm >> fi) & 1), "duplicate face in orbit")
      fm |= 1 << fi
    orb = set()
    ca, cf = am, fm
    for _ in range(3):
      orb.add(ca)
      if ca in phi:
        require(phi[ca] == cf, "C_3 orbit conflict")
      else:
        phi[ca] = cf
      ca, cf = rot_A(ca), rot_F(cf)
    require(len(orb) == sz, "orbit size mismatch")
    seen_orbs += sz
  require(seen_orbs == 63 and len(phi) == 64, "did not cover all 63 nonzero even A")
  ext_zero = 0
  for am in range(1, 128):
    if am.bit_count() % 2 != 0:
      continue
    require(am in phi, "missing even A")
    fm = phi[am]
    require(phi[rot_A(am)] == rot_F(fm), "not C_3-equivariant")
    aset, ext, mid, es = extra_info(fm)
    exp_a = {P[i] for i in range(7) if (am >> i) & 1}
    require(aset == exp_a and f_A(fm) == am, "local boundary mismatch")
    require(not mid and len(ext) <= 1, "mid/ext condition failed")
    if not ext:
      ext_zero += 1
    v_sig = {ZERO} | aset
    v_phi = {ZERO} | {v for i in range(12) if (fm >> i) & 1 for v in FACES[i]}
    v_bd = {v for e in es for v in e}
    dia = (ZERO, sup_set(aset))
    require((inf_set(v_sig), sup_set(v_sig)) == dia, "sigma diamond")
    require((inf_set(v_phi), sup_set(v_phi)) == dia, "phi diamond")
    require((inf_set(v_bd), sup_set(v_bd)) == dia, "d2(phi) diamond")
    # Also verify no edge of d2(phi) outside sigma|_0 is incident to ZERO.
    require(all(ZERO not in e or e[1] in aset for e in es), "outer edge at 0")
  # Fixed points: singletons, Q_i, W_pp, W_ep, and S_safe[i].
  for fi in range(12):
    require(phi[f_A(1 << fi)] == (1 << fi), "singleton not fixed")
  for fm in W_PP_SET | set(W_EP_LIST) | set(Q_LIST):
    require(phi[f_A(fm)] == fm, "special chain not fixed")
  for i in range(3):
    require(len(S_SAFE[i]) == 12, "S_safe size")
    require(not (set(Q[i]) & set(SF[i])), "Q_i and sf_i overlap")
    for fm in S_SAFE[i]:
      require(phi[f_A(fm)] == fm, "S_safe not fixed")
      _, ext, mid, _ = extra_info(fm)
      require(not mid and ext <= {E2[i]}, "S_safe ext/mid")
    for b in range(4):
      qm = Q_MASKS[i][b]
      require(c_bit(qm, i) == 0, "Q_i has c_i != 0")
      if b != 0:
        require(f_A(qm).bit_count() == 2, "Q_i |A| != 2")
  # Exact psi(D) on all 4096 chains (64 in ker A), and bijection with St_3^+(0).
  ker_cnt = 0
  for D in range(4096):
    if f_A(D) == 0:
      ker_cnt += 1
      tm, _, _ = psi_of(D)
      loc = 0
      for ti in range(6):
        if (tm >> ti) & 1:
          loc ^= TETS[ti][2]
      require(loc == D, "psi(D) failed")
  require(ker_cnt == 64, "ker(A) size != 64")
  for tm in range(64):
    loc = 0
    for ti in range(6):
      if (tm >> ti) & 1:
        loc ^= TETS[ti][2]
    require(f_A(loc) == 0 and psi_of(loc)[0] == tm, "psi not inverse of loc")
  print(f"  PASS: 23 orbits (63 nonzero even A; {ext_zero} with ext=empty, "
        f"{63 - ext_zero} with |ext|=1), all mid=empty, psi exact on 64/4096.")
  return phi


def check_domination(phi) -> None:
  print("[3] Checking exhaustive (X, Z) domination lemma and Y_i closure")
  past_v = [ZERO, E[0], E[1], E[2], E2[0], E2[1], E2[2]]
  pvidx = {v: i for i, v in enumerate(past_v)}

  def sig_at_u(w, F: int):
    pm = 0
    fm = 0
    for idx in range(12):
      if (F >> idx) & 1:
        a, b = FACES[idx]
        wa, wb = add(w, a), add(w, b)
        for x, y in ((w, wa), (w, wb), (wa, wb)):
          if y == U:
            pm ^= 1 << pvidx[x]
          elif x == U:
            fm ^= 1 << PIDX[sub(y, U)]
    return (pm, fm)

  all_nomid = []
  c_noext = []
  for F in range(4096):
    _, ext, mid, _ = extra_info(F)
    if not mid:
      all_nomid.append(F)
      if not ext:
        c_noext.append(F)
  require(set(phi.values()) <= set(all_nomid), "im(phi) not in all_nomid")
  yif = [
      [m ^ f for m in Q_MASKS[i] for f in [0] + [1 << fi for fi, (a, _) in enumerate(FACES) if a[i] == 1]]
      for i in range(3)
  ]
  for i in range(3):
    require(S_SAFE[i] <= set(yif[i]), "S_safe not in Yif")
  w_pp = [0] + sorted(W_PP_SET)
  w_ep = [[0, W_EP_LIST[i]] for i in range(3)]
  q_only = [[0, Q_LIST[i]] for i in range(3)]

  def sub_sig(w, A, B) -> bool:
    return {sig_at_u(w, F) for F in A} <= {sig_at_u(w, F) for F in B}

  for k in range(3):
    require(sub_sig(ZERO, q_only[k], c_noext), "w0 Q <= C_noext")
    require(sub_sig(ZERO, yif[k], c_noext), "w0 Yif <= C_noext")
  for i in range(3):
    ex_e = w_pp + w_ep[0] + w_ep[1] + w_ep[2] + sum((q_only[j] for j in range(3) if j != i), [])
    require(sub_sig(E[i], ex_e, c_noext), "e_i extra <= C_noext")
    require(sub_sig(E[i], q_only[i], yif[i]), "e_i Q_i <= Yif[i]")
    ex_p = w_pp + w_ep[0] + w_ep[1] + w_ep[2] + q_only[0] + q_only[1] + q_only[2]
    require(sub_sig(E2[i], ex_p, c_noext), "p_i extra <= C_noext")
    ep0 = [F for F in ex_p if c_bit(F, i) == 0]
    cn0 = [F for F in c_noext if c_bit(F, i) == 0]
    require(sub_sig(E2[i], ep0, cn0), "p_i extra (c_i=0) <= C_noext (c_i=0)")

  allow = {"O": 0}
  for i in range(3):
    allow[f"Y{i}"] = sum(1 << PIDX[d] for d in P if d[i] == 0)

  # Precompute raw signature sets for speed.
  def sigs(w, Fs):
    return sorted({sig_at_u(w, F) for F in Fs})

  def mk_tbl(raw, bb: int):
    d = {}
    for pm, fm in raw:
      bf = fm & bb
      if pm not in d:
        d[pm] = bf
      elif d[pm] != bf:
        d[pm] = -1
    return d

  def has_viol(tbls) -> bool:
    dp = {0: 0}
    for d in tbls:
      ndp = {}
      for p1, f1 in dp.items():
        for p2, f2 in d.items():
          pm = p1 ^ p2
          fm = -1 if (f1 == -1 or f2 == -1) else (f1 ^ f2)
          if pm not in ndp:
            ndp[pm] = fm
          elif ndp[pm] != fm:
            ndp[pm] = -1
      dp = ndp
    return 0 in dp and dp[0] != 0

  s_w0_c = sigs(ZERO, c_noext)
  s_w0_z = sigs(ZERO, c_noext + w_pp)
  s_w0_x = sigs(ZERO, all_nomid)
  s_w0_ep = [sigs(ZERO, w_ep[k]) for k in range(3)]
  s_e_x = [sigs(E[i], all_nomid) for i in range(3)]
  s_e_noz = [sigs(E[i], c_noext + sum((yif[j] for j in range(3) if j != i), [])) for i in range(3)]
  s_e_z = [sigs(E[i], c_noext + yif[0] + yif[1] + yif[2]) for i in range(3)]
  s_e_yi = [sigs(E[i], yif[i]) for i in range(3)]
  s_p = {}
  for i in range(3):
    s_p[(i, "X")] = sigs(E2[i], all_nomid)
    for k in range(3):
      s_p[(i, f"Y{k}")] = sigs(E2[i], yif[k])
    s_p[(i, "N1")] = sigs(E2[i], c_noext + yif[i])
    s_p[(i, "N0")] = sigs(E2[i], [F for F in c_noext + yif[i] if c_bit(F, i) == 0])

  n_cfg = 0
  for e_mask in range(8):
    ex = [(e_mask >> i) & 1 for i in range(3)]
    p_opts = []
    for i in range(3):
      j, k = [x for x in range(3) if x != i]
      if ex[j] and ex[k]:
        p_opts.append(["X"])
      elif ex[j]:
        p_opts.append(["X", f"Y{k}"])
      elif ex[k]:
        p_opts.append(["X", f"Y{j}"])
      else:
        p_opts.append(["X", "N0", "N1"])
    for pt in itertools.product(*p_opts):
      xs = [i for i in range(3) if pt[i] == "X"]
      if len(xs) >= 2:
        continue
      n_cfg += 1
      ut = "O" if not xs else f"Y{xs[0]}"
      bb = 127 ^ allow[ut]
      s_flag = [pt[i] in ("X", "N1") for i in range(3)]
      rule_z = (sum(ex) == 1 and any(ex[i] and s_flag[i] for i in range(3))) or (
          sum(ex) == 0 and sum(s_flag) >= 2
      )
      ptbls = [mk_tbl(s_p[(i, pt[i])], bb) for i in range(3)]
      et_noz = [mk_tbl(s_e_x[i] if ex[i] else s_e_noz[i], bb) for i in range(3)]
      et_z = [mk_tbl(s_e_x[i] if ex[i] else s_e_z[i], bb) for i in range(3)]
      et_x = [mk_tbl(s_e_x[i] if ex[i] else s_e_yi[i], bb) for i in range(3)]
      require(not has_viol([mk_tbl(s_w0_c, bb)] + et_noz + ptbls), f"noZ viol {ex} {pt}")
      if not rule_z:
        require(not has_viol([mk_tbl(s_w0_z, bb)] + et_z + ptbls), f"Z viol {ex} {pt}")
        require(not has_viol([mk_tbl(s_w0_x, bb)] + et_x + ptbls), f"w0X viol {ex} {pt}")
      for k in range(3):
        tw = mk_tbl(s_w0_ep[k], bb)
        if not ex[k]:
          e1 = list(et_noz)
          e1[k] = {0: 0}
          require(not has_viol([tw] + e1 + ptbls), f"Wep{k} noZ viol {ex} {pt}")
          if not rule_z:
            e2 = list(et_z)
            e2[k] = {0: 0}
            require(not has_viol([tw] + e2 + ptbls), f"Wep{k} Z viol {ex} {pt}")
        elif not rule_z:
          require(not has_viol([tw] + et_z + ptbls), f"Wep{k} eX viol {ex} {pt}")

  # Verify Y_i closure under firing (even fm in allow[Y_i]) and pushes m in Q_i.
  for i in range(3):
    am = allow[f"Y{i}"]
    sf_mask = (1 << SF[i][0]) | (1 << SF[i][1])
    even_fms = [m for m in range(128) if (m & ~am) == 0 and m.bit_count() % 2 == 0]
    require(len(even_fms) == 4, "expected 4 even fms")
    for eta in S_SAFE[i]:
      for qm in Q_MASKS[i]:
        require((eta ^ qm) in S_SAFE[i] and ((eta ^ qm) & sf_mask) == (eta & sf_mask), "Y_i push")
        for fm in even_fms:
          nxt = eta ^ phi[f_A(eta) ^ fm] ^ qm
          require(nxt in S_SAFE[i] and (nxt & sf_mask) == 0, "Y_i fire")
  print(f"  PASS: {n_cfg} past-cube role configs (noZ, Z, w0X, W_ep[0..2]) and Y_i closure verified.")


def check_parameters(phi):
  print("[4] Checking exact Fraction parameters, (u, S) bounds, G_0/S_1d, and animals")
  require(Fraction(0) < P0 < Fraction(1, 12), "p_0 not in (0, 1/12)")
  o_clean = {F for F in range(4096) if phi[f_A(F)] == F and not extra_info(F)[1]}
  require(0 in o_clean, "0 not in O_clean")
  cls = [None] * 4096
  for eps in range(4096):
    F = phi[f_A(eps)]
    _, _, pb = psi_of(eps ^ F)
    _, ext, _, _ = extra_info(F)
    nd = sum(1 for x in pb if x > 0)
    if nd == 0 and not ext:
      cls[eps] = ("O",)
    elif nd == 1 and not ext and max(pb) in (1, 2):
      i = [d for d in range(3) if pb[d]][0]
      cls[eps] = ("1d1f", i, pb[i])
    elif nd == 1 and not ext and max(pb) == 3:
      i = [d for d in range(3) if pb[d]][0]
      cls[eps] = ("1d2f0", i)
    elif nd == 1 and F in W_PP_SET and max(pb) == 3:
      i = [d for d in range(3) if pb[d]][0]
      cls[eps] = ("1dwpp", i)
    elif nd == 0 and F in W_EP_LIST:
      cls[eps] = ("Wep", W_EP_LIST.index(F))
    elif nd == 0 and F in Q_LIST:
      cls[eps] = ("Q", Q_LIST.index(F))
    elif nd == 0 and F in W_PP_SET:
      cls[eps] = ("Wpp",)
    else:
      cls[eps] = ("X",)
  require(cls[0] == ("O",), "cls[0] != O")

  # Verify c_i face sets are pairwise disjoint and of size 3.
  c_sets = [{fi for fi, (a, _) in enumerate(FACES) if a == E[i]} for i in range(3)]
  for i in range(3):
    require(len(c_sets[i]) == 3, "C_i size")
    for j in range(i + 1, 3):
      require(not (c_sets[i] & c_sets[j]), "C_i not disjoint")
    for F in range(4096):
      require(c_bit(F, i) == (sum((F >> fi) & 1 for fi in c_sets[i]) % 2), "c_bit parity")

  q = 1 - P0
  wt = [P0 ** F.bit_count() * q ** (12 - F.bit_count()) for F in range(4096)]
  require(sum(wt, Fraction(0)) == 1, "weights sum to 1")

  def pc(pred) -> Fraction:
    require(not pred(0), "positive event contains empty chain")
    return sum((wt[F] for F in range(4096) if pred(F)), Fraction(0))

  p_oc = pc(lambda F: cls[F][0] != "O")
  p_1f = [pc(lambda F, i=i: cls[F][0] == "1d1f" and cls[F][1] == i) for i in range(3)]
  p_2f0 = [pc(lambda F, i=i: cls[F] == ("1d2f0", i)) for i in range(3)]
  p_wpp1 = [pc(lambda F, i=i: cls[F] == ("1dwpp", i)) for i in range(3)]
  p_wep = [pc(lambda F, i=i: cls[F] == ("Wep", i)) for i in range(3)]
  p_q = [pc(lambda F, i=i: cls[F] == ("Q", i)) for i in range(3)]
  for arr in (p_1f, p_2f0, p_wpp1, p_wep, p_q):
    require(arr[0] == arr[1] == arr[2], "C_3 class asymmetry")
  p_wpp = pc(lambda F: cls[F] == ("Wpp",))
  p_self = pc(lambda F: cls[F] == ("X",))
  p_push = p_1f[0] + p_2f0[0] + p_wpp1[0] + p_wep[0]
  p_zpush = p_wpp1[0] + p_wep[0]
  p_nzpush = p_1f[0] + p_2f0[0]
  p_nz = pc(lambda F: F != 0)
  require(p_nz == 1 - q**12, "p_nz")

  p_coll_1f = []
  for i in range(3):
    s = Fraction(0)
    for b in (1, 2):
      qm = Q_MASKS[i][b]
      s += pc(lambda F, i=i, b=b: cls[F] == ("1d1f", i, b)) * pc(lambda F, qm=qm: (F ^ qm) not in o_clean)
    p_coll_1f.append(s)
  require(p_coll_1f[0] == p_coll_1f[1] == p_coll_1f[2], "p_coll_1f C_3")
  p_coll_nz = p_coll_1f[0] + p_2f0[0] * p_nz
  p_coll_z = p_zpush * p_nz
  q0_tot = p_self + 3 * (p_coll_nz + p_coll_z) + 3 * p_push * p_push

  q1_0 = 1 - q**9 * (1 + P0)
  pn = 1 - q1_0
  qc = 3 * P0 * q * q + P0**3
  for i in range(3):
    require(pc(lambda F, i=i: F not in S_SAFE[i]) == q1_0, "q1_0")
    require(pc(lambda F, i=i: c_bit(F, i) == 1) == qc, "qc")
    # Sub-multiplicativity of b_i=0 with c_i=1 and f_i=f.
    p_sc = pc(lambda F, i=i: F in S_SAFE[i] and c_bit(F, i) == 1)
    require(p_sc == pn * (P0 / (1 + P0)) and P0 / (1 + P0) <= qc, "b_i=0 & c_i=1")
    for fi in SF[i]:
      p_sf = pc(lambda F, i=i, fi=fi: F in S_SAFE[i] and bool((F >> fi) & 1))
      require(p_sf == pn * Fraction(1, 101) and p_sf <= Fraction(1, 101), "f_i tag")
  require(4 * Fraction(1, 101) == F_WT_UB, "f_wt")

  q1_push = q1_0 + 2 * p_push
  q0z_z = p_oc + 3 * p_push
  q0z_x = [Fraction(0)]
  for k in (1, 2, 3):
    vals = []
    for iset in itertools.combinations(range(3), k):
      ps = pc(lambda F, iset=iset: cls[F] == ("X",) or (F not in o_clean and any(c_bit(F, i) for i in iset)))
      vals.append(ps)
    require(all(v == vals[0] for v in vals), "q0z_X C_3")
    q0z_x.append(vals[0] + (p_push * p_nz if k == 1 else Fraction(0)))

  p_z_q = 2 * p_q[0]
  p_z_ind = p_wpp + 2 * (p_2f0[0] + p_wpp1[0]) + p_zpush + p_z_q
  qz0 = p_wpp + 3 * (p_2f0[0] + p_wpp1[0]) + 3 * p_q[0]

  exact_map = {
      "pn": pn, "q1_push": q1_push, "qc": qc, "q0": q0_tot,
      "q0zX1": q0z_x[1], "q0zX2": q0z_x[2], "q0zX3": q0z_x[3],
      "q0zZ": q0z_z, "qz0": qz0,
  }
  for k, val in exact_map.items():
    require(val <= PARAM_UB[k], f"PARAM_UB[{k}] too small")

  qz1 = PARAM_UB["qz1"]
  qz1b = PARAM_UB["qz1b"]
  a_s0 = PARAM_UB["a_s0"]
  a_bd = PARAM_UB["a_bd"]
  require(p_z_ind <= qz1b <= qz1, "p_z_ind <= qz1b <= qz1")

  # Verify (u, S) and |pushers \ S| inequalities for all S <= {0, 1, 2}.
  for mask in range(8):
    S = {i for i in range(3) if (mask >> i) & 1}
    ws0 = p_self * (p_z_ind ** len(S))
    ls0 = Fraction(0)
    for j in range(3):
      rem = len(S - {j})
      if j in S:
        ws0 += (p_coll_nz * p_z_q + p_coll_z) * (p_z_ind**rem)
      else:
        t = (p_coll_nz + p_coll_z) * (p_z_ind**rem)
        ws0 += t
        ls0 += t
    for j, k in itertools.combinations(range(3), 2):
      rem = len(S - {j, k})
      fj = (p_zpush + p_nzpush * p_z_q) if j in S else p_push
      fk = (p_zpush + p_nzpush * p_z_q) if k in S else p_push
      t = fj * fk * (p_z_ind**rem)
      ws0 += t
      ls0 += t * len({j, k} - S)
    require(ws0 <= PARAM_UB["q0"] * (qz1 ** len(S)), f"s0 (u,S) {S}")
    require(ls0 <= PARAM_UB["q0"] * (qz1 ** len(S)) * a_s0, f"s0 push {S}")

    wsz = p_oc * (p_z_ind ** len(S))
    for j in range(3):
      rem = len(S - {j})
      fj = (p_zpush + p_nzpush * p_z_q) if j in S else p_push
      wsz += fj * (p_z_ind**rem)
    require(wsz <= PARAM_UB["q0zZ"] * (qz1 ** len(S)), f"sZ_Z (u,S) {S}")

    for k in (1, 2, 3):
      ps = q0z_x[k] - (p_push * p_nz if k == 1 else Fraction(0))
      wx = ps * (p_z_ind ** len(S))
      if k == 1:
        rem = len(S - {0})
        f0 = (p_zpush + p_nzpush * p_z_q) if 0 in S else p_push
        wx += f0 * p_nz * (p_z_ind**rem)
      require(wx <= PARAM_UB[f"q0zX{k}"] * (qz1 ** len(S)), f"sZ_X{k} (u,S) {S}")

    if 2 not in S:
      wbd = q1_0 * (p_z_ind ** len(S))
      lbd = Fraction(0)
      for j in (0, 1):
        rem = len(S - {j})
        if j in S:
          wbd += (p_zpush + p_nzpush * p_z_q) * (p_z_ind**rem)
        else:
          t = p_push * (p_z_ind**rem)
          wbd += t
          lbd += t
      require(wbd <= PARAM_UB["q1_push"] * (qz1b ** len(S)), f"bd (u,S) {S}")
      require(lbd <= PARAM_UB["q1_push"] * (qz1b ** len(S)) * a_bd, f"bd push {S}")

  # Exact G_0 and S_1d shortcut weights (verified identical across coords 0,1,2).
  def fverts(F: int):
    return {x for i in range(12) if (F >> i) & 1 for x in FACES[i]}

  g0_d = []
  s1_len1_d = []
  s1_len2_d = []
  for c in range(3):
    a0 = a1 = b0 = b1 = c0 = c1 = Fraction(0)
    for F in range(1, 4096):
      w = wt[F]
      for v in fverts(F):
        if v[c] == 0:
          a0 += w
        else:
          a1 += w
      cl = cls[F]
      if cl[0] in ("1d1f", "1d2f0", "1dwpp"):
        i = cl[1]
        for v in fverts(phi[f_A(F)]):
          if v[c] == 0:
            b0 += w
          else:
            b1 += w
        qm = Q_MASKS[i][cl[2]] if cl[0] == "1d1f" else Q_MASKS[i][3]
        for d in fverts(qm):
          if d[c] == 0:
            b0 += w
          else:
            b1 += w
          dw = add(E[i], d)
          require(dw[c] in (0, 1), "S_1d dw outside {0,1}^3")
          if dw[c] == 0:
            c0 += w
          else:
            c1 += w
    g0_d.append((a0, a1))
    s1_len1_d.append((b0, b1))
    s1_len2_d.append((c0, c1))
  require(g0_d[0] == g0_d[1] == g0_d[2], "g0 C_3")
  require(s1_len1_d[0] == s1_len1_d[1] == s1_len1_d[2], "s1_len1 C_3")
  require(s1_len2_d[0] == s1_len2_d[1] == s1_len2_d[2], "s1_len2 C_3")

  # Independent BFS enumeration of fixed triangular-lattice site animals (k=1..8).
  d6 = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1))
  cur = {frozenset(((0, 0),))}
  acnts = [1]
  for _ in range(2, 9):
    nxt = set()
    for s in cur:
      for x, y in s:
        for dx, dy in d6:
          pt = (x + dx, y + dy)
          if pt not in s:
            ns = s | {pt}
            mx, my = min(ns)
            nxt.add(frozenset((a - mx, b - my) for a, b in ns))
    cur = nxt
    acnts.append(len(cur))
  require(acnts == [1, 3, 11, 44, 186, 814, 3652, 16689], f"animal BFS mismatch: {acnts}")

  g_bulk_1 = g0_d[0][0] + g0_d[0][1] + s1_len1_d[0][0] + s1_len1_d[0][1]
  g_bulk_2 = s1_len2_d[0][0] + s1_len2_d[0][1]
  g_bulk_x0 = g0_d[0][0] + s1_len1_d[0][0] + s1_len2_d[0][0]
  g_bulk_x1 = g0_d[0][1] + s1_len1_d[0][1] + s1_len2_d[0][1]
  print(f"  PASS: all 13 rational upper bounds, (u, S) and pusher-count bounds, "
        f"and C_3 equalities hold at p_0 = {P0}.")
  print(f"  Bulk shortcut: g_bulk_1 <= {fmt_dec(g_bulk_1, 6, 'ceil')}, "
        f"g_bulk_2 <= {fmt_dec(g_bulk_2, 6, 'ceil')}, "
        f"g_bulk_x(d0=0) <= {fmt_dec(g_bulk_x0, 6, 'ceil')}, "
        f"g_bulk_x(d0=1) <= {fmt_dec(g_bulk_x1, 6, 'ceil')}.")
  print(f"  PASS: fixed triangular-lattice site animals k=1..8 = {acnts}.")
  return o_clean, cls, (g_bulk_1, g_bulk_2, g_bulk_x0, g_bulk_x1)


def check_dp(bulk):
  print("[5] Compiling and running exact-integer verify_dp.cpp")
  g_bulk_1, g_bulk_2, g_bulk_x0, g_bulk_x1 = bulk
  cxx = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
  require(cxx is not None, "no C++17 compiler (g++/c++/clang++) found in PATH")
  src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_dp.cpp")
  require(os.path.isfile(src), "verify_dp.cpp missing")

  with tempfile.TemporaryDirectory() as tmp:
    exe = os.path.join(tmp, "verify_dp")
    cp = subprocess.run(
        [cxx, "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-Wpedantic", src, "-o", exe],
        capture_output=True, text=True, check=False,
    )
    require(cp.returncode == 0, f"verify_dp.cpp compilation failed (rc={cp.returncode})")
    st = subprocess.run([exe, "--selftest"], capture_output=True, text=True, check=False)
    require(st.returncode == 0 and st.stdout.strip() == "SELFTEST_OK", "verify_dp --selftest failed")

    args = [f"{k}={v.numerator}/{v.denominator}" for k, v in PARAM_UB.items()] + [
        f"pr_th={PR_TH.numerator}/{PR_TH.denominator}",
        f"pk_div={PK_DIV}",
        f"S_max={S_MAX}",
        f"span_max={SPAN_MAX}",
        f"A_max={A_MAX}",
        f"mu_b={MU_B.numerator}/{MU_B.denominator}",
        f"mu_p={MU_P.numerator}/{MU_P.denominator}",
        f"mu_f={MU_F.numerator}/{MU_F.denominator}",
        f"warm_steps={WARM_STEPS}",
    ]
    run = subprocess.run([exe] + args, capture_output=True, text=True, check=False)
    require(run.returncode == 0, f"verify_dp failed (rc={run.returncode})")
    out_text = run.stdout

  kv = {}
  for line in out_text.strip().splitlines():
    require("=" in line, "malformed verify_dp output line")
    k, v = line.split("=", 1)
    require(k not in kv, f"duplicate key {k}")
    kv[k] = v

  require(kv.get("STATUS") == "CERTIFIED", "DP not certified")
  require(int(kv["SHIFT"]) == SHIFT, "SHIFT mismatch")
  for k, v in PARAM_UB.items():
    require(int(kv[f"IN_{k}"]) == ceil_fp(v), f"IN_{k} mismatch")
  require(int(kv["IN_f_wt"]) == ceil_fp(F_WT_UB), "IN_f_wt mismatch")
  pr_fp = ceil_fp(PR_TH)
  require(int(kv["IN_pr_th"]) == pr_fp, "IN_pr_th mismatch")
  require(int(kv["IN_pk_th"]) == (pr_fp + PK_DIV - 1) // PK_DIV, "IN_pk_th mismatch")
  require(int(kv["IN_S_max"]) == S_MAX and int(kv["IN_span_max"]) == SPAN_MAX, "S/span mismatch")
  require(int(kv["IN_A_max"]) == A_MAX, "A_max mismatch")
  require(kv["IN_mu_b"] == f"{MU_B.numerator}/{MU_B.denominator}", "mu_b mismatch")
  require(kv["IN_mu_p"] == f"{MU_P.numerator}/{MU_P.denominator}", "mu_p mismatch")
  require(kv["IN_mu_f"] == f"{MU_F.numerator}/{MU_F.denominator}", "mu_f mismatch")

  def fp(key: str) -> Fraction:
    val = int(kv[key])
    require(val >= 0, f"negative {key}")
    return Fraction(val, ONE_FP)

  ex_parts = [fp(k) for k in ("ex_hit", "ex_c", "ex_pr", "ex_sz", "ex_h", "ex_mA", "ex_mR", "ex_wd")]
  ex_dp = fp("ex_dp")
  require(sum(ex_parts, Fraction(0)) == ex_dp, "ex_dp sum mismatch")
  ex_age = fp("ex_age")
  require(ex_age == fp(f"d_w1_{A_MAX - 1}") + fp(f"d_q_{A_MAX}"), "ex_age mismatch")

  sum_b = fp("sumB_all")
  sum_f = fp("sumF_all")
  ex_b = sum_b / (MU_B ** (R_B + 1))
  ex_f = sum_f / (MU_F ** (R_F + 1))

  # Exact first-crossing convolution for path length >= T0 (using 2^88-rounded-up g[k]).
  k_max = A_MAX + 2
  g_fp = [0] * (k_max + 1)
  gx0 = fp("sum_p_nb") * (3 + F_WT_UB)
  g_fp[1] += ceil_fp(g_bulk_1 + gx0)
  g_fp[2] += ceil_fp(g_bulk_2)
  for t in range(A_MAX + 1):
    g_fp[t + 1] += int(kv[f"gx1_{t}"])
    g_fp[t + 2] += int(kv[f"gx2_{t}"])
  # Upward-rounded 2^128 fixed-point convolution (fast, exact, zero floats).
  cs = 128
  c_one = 1 << cs
  g_c = [x << (cs - SHIFT) for x in g_fp]
  u_c = [0] * T0
  u_c[0] = c_one
  for s in range(1, T0):
    acc = 0
    for k in range(1, min(s, k_max) + 1):
      acc += (u_c[s - k] * g_c[k] + c_one - 1) // c_one
    u_c[s] = acc
  tail_c = 0
  for s in range(T0):
    rem = T0 - s
    if rem <= k_max:
      gs = sum(g_c[rem : k_max + 1])
      tail_c += (u_c[s] * gs + c_one - 1) // c_one
  ex_t0 = Fraction(tail_c, c_one)

  # Coordinate-span path exit bound.
  g_x_x = fp("g_X_x")
  g_x_tot = g_bulk_x0 + g_bulk_x1 * MU_P + g_x_x

  print(f"  PASS: verify_dp CERTIFIED (|K_P|={kv['K_P']}, |K_Q|={kv['K_Q']}, "
        f"|K_T|={kv['K_T']}, |K_M0|={kv['K_M0']}, edges={kv['total_edges']}, "
        f"cert_iters={kv['cert_iters']}).")
  print(f"  sum_P <= {fmt_sci_ceil(fp('sum_P'))}, vf1 <= {fmt_sci_ceil(fp('vf1_cert'))}, "
        f"vf2 <= {fmt_sci_ceil(fp('vf2_cert'))}, vw1 <= {fmt_sci_ceil(fp('vw1_cert'))}.")
  print(f"  ex_dp  <= {fmt_sci_ceil(ex_dp)} "
        f"(hit={fmt_sci_ceil(ex_parts[0])}, c={fmt_sci_ceil(ex_parts[1])}, "
        f"pr={fmt_sci_ceil(ex_parts[2])}, sz={fmt_sci_ceil(ex_parts[3])}, "
        f"h={fmt_sci_ceil(ex_parts[4])}, mA={fmt_sci_ceil(ex_parts[5])}, "
        f"mR={fmt_sci_ceil(ex_parts[6])}, wd={fmt_sci_ceil(ex_parts[7])}).")
  print(f"  ex_age <= {fmt_sci_ceil(ex_age)} (A_max={A_MAX}, A={A_STEPS}).")
  print(f"  sumB_all <= {fmt_sci_ceil(sum_b)} (mu_b={MU_B}) => ex_B <= {fmt_sci_ceil(ex_b)} (R_b={R_B}).")
  print(f"  sumF_all <= {fmt_sci_ceil(sum_f)} (mu_f={MU_F}) => ex_F <= {fmt_sci_ceil(ex_f)} (R_f={R_F}).")
  print(f"  ex_T0  <= {fmt_sci_ceil(ex_t0)} (T_0={T0}).")
  require(g_x_tot < 1, f"g_x_tot >= 1: {fmt_dec(g_x_tot, 6, 'ceil')}")
  ex_rp = 3 * (g_x_tot / (1 - g_x_tot)) / (MU_P ** (R_P + 1))

  p_exit = ex_dp + ex_age + ex_b + ex_f + ex_t0 + ex_rp

  # Dependency box and initial box side S_0.
  r_bp = R_B + max(R_P + 2, SPAN_MAX + 2 * (KMAX_CAP + 1))
  r_fp = R_F + 2
  r_w = r_bp + r_fp
  m_b = T0 + A_STEPS + 1
  m_f = SPAN_MAX + KMAX_CAP + 1
  s0 = m_b + m_f + 2 * r_w + 1
  require(s0 > r_w, "S_0 <= R_W")
  pu = (s0**3) * p_exit
  print(f"  g_X_x  <= {fmt_dec(g_x_x, 6, 'ceil')}, g_x_tot <= {fmt_dec(g_x_tot, 6, 'ceil')} < 1 "
        f"(mu_p={MU_P}) => ex_Rp <= {fmt_sci_ceil(ex_rp)} (R_p={R_P}).")
  print(f"  P_exit <= {fmt_sci_ceil(p_exit, 6)}.")
  print(f"  R_b'={r_bp}, R_f'={r_fp}, R_W={r_w}, M_b={m_b}, M_f={m_f}, S_0={s0}.")
  require(pu <= PU_TARGET, f"S_0^3 * P_exit > PU_TARGET: {fmt_sci_ceil(pu, 6)}")
  print(f"  S_0^3 * P_exit <= {fmt_sci_ceil(pu, 6)} <= {PU_TARGET} ({fmt_dec(PU_TARGET, 4, 'ceil')}).")
  return s0, p_exit


# --- Pure-integer 64-bit normalized upward-rounded dyadic arithmetic ---

_PREC = 64
_HI = 1 << _PREC


def _d_norm(m: int, e: int):
  if m == 0:
    return (0, 0)
  bl = m.bit_length()
  if bl < _PREC:
    sh = _PREC - bl
    return (m << sh, e - sh)
  if bl == _PREC:
    return (m, e)
  sh = bl - _PREC
  q = m >> sh
  if m & ((1 << sh) - 1):
    q += 1
    if q == _HI:
      q >>= 1
      sh += 1
  return (q, e + sh)


def _d_int(n: int):
  return _d_norm(n, 0)


def _d_rat(num: int, den: int):
  if num == 0:
    return (0, 0)
  sh = max(0, den.bit_length() - num.bit_length() + _PREC + 2)
  return _d_norm(((num << sh) + den - 1) // den, -sh)


def _d_add(a, b):
  am, ae = a
  bm, be = b
  if am == 0:
    return b
  if bm == 0:
    return a
  if ae < be:
    am, ae, bm, be = bm, be, am, ae
  diff = ae - be
  if diff >= _PREC + 2:
    return _d_norm(am + 1, ae)
  bq = bm >> diff
  if diff > 0 and (bm & ((1 << diff) - 1)):
    bq += 1
  return _d_norm(am + bq, ae)


def _d_mul(a, b):
  if a[0] == 0 or b[0] == 0:
    return (0, 0)
  return _d_norm(a[0] * b[0], a[1] + b[1])


def _d_div_int(a, d: int):
  if a[0] == 0:
    return (0, 0)
  sh = d.bit_length() + 2
  return _d_norm(((a[0] << sh) + d - 1) // d, a[1] - sh)


def _d_pow(a, k: int):
  res = _d_int(1)
  base = a
  while k > 0:
    if k & 1:
      res = _d_mul(res, base)
    k >>= 1
    if k:
      base = _d_mul(base, base)
  return res


def _d_le(a, b) -> bool:
  if a[0] == 0:
    return True
  if b[0] == 0:
    return False
  if a[1] != b[1]:
    return a[1] < b[1]
  return a[0] <= b[0]


def _d_to_frac(a) -> Fraction:
  m, e = a
  if m == 0:
    return Fraction(0)
  if e >= 0:
    return Fraction(m << e, 1)
  return Fraction(m, 1 << (-e))


def _d_exp_up(x, n: int = 20):
  require(_d_le(x, _d_int(1)), "d_exp_up arg > 1")
  s = _d_int(1)
  term = _d_int(1)
  for k in range(1, n + 1):
    term = _d_div_int(_d_mul(term, x), k)
    s = _d_add(s, term)
  nxt = _d_div_int(_d_mul(term, x), n + 1)
  return _d_add(s, _d_mul(nxt, _d_int(2)))


def check_peel(s0: int) -> None:
  print("[6] Checking pre-box + overlap-plus-peel (64-bit dyadic) and doubling-block tail")
  ms = M_STAR
  M = M_PEEL
  s03 = s0**3
  pu = _d_rat(PU_TARGET.numerator, PU_TARGET.denominator)
  c = [(0, 0)] * (2 * ms)
  c[1] = pu
  for m in range(2, 2 * ms - 1):
    s = (0, 0)
    for a in range(1, min(m, ms)):
      b = m - a
      if b < ms:
        vol = _d_rat(((a + b) * s0 + 1) ** 3, s03)
        s = _d_add(s, _d_mul(_d_mul(c[a], c[b]), vol))
    c[m] = _d_div_int(s, 2)
  y = [(0, 0)] * ms
  for j in range(1, ms):
    y[j] = _d_mul(_d_rat((3 * j * s0 + s0 + 1) ** 3, s03), c[j])

  # Pre-box Step 2: r[m] = sum_{m0} c[m0] * (m0/m) * [u^{m-m0}] exp(m * sum y_j u^j).
  r = [(0, 0)] * M
  jy = [_d_mul(_d_int(j), y[j]) for j in range(ms)]
  for m in range(ms, M):
    nmax = m - ms
    a = [(0, 0)] * (nmax + 1)
    a[0] = _d_int(1)
    dm = _d_int(m)
    for n in range(1, nmax + 1):
      s = (0, 0)
      jhi = ms - 1 if ms - 1 < n else n
      for j in range(1, jhi + 1):
        s = _d_add(s, _d_mul(jy[j], a[n - j]))
      a[n] = _d_div_int(_d_mul(dm, s), n)
    rm = (0, 0)
    for m0 in range(ms, min(m, 2 * ms - 2) + 1):
      rm = _d_add(rm, _d_div_int(_d_mul(_d_mul(c[m0], _d_int(m0)), a[m - m0]), m))
    r[m] = rm

  S = [0] * M
  for m in range(ms, M):
    best = (3 * m - 2 * ms) * s0
    for k in range(ms, m):
      if m % k == 0:
        best = max(best, (m // k) * S[k])
      if m - k > k:
        add_s = S[k] + min(2 * S[k], 3 * k * s0) if USE_TK else 3 * S[k]
        best = max(best, S[m - k] + add_s)
    require(best <= m * m * s0, f"S[{m}] > m^2 S_0")
    S[m] = best

  rk = [(0, 0)] * M
  vo = [(0, 0)] * M
  vz = [(0, 0)] * M
  for k in range(ms, M):
    vo[k] = _d_rat((2 * S[k] + 1) ** 3, s03)
    add_s = S[k] + min(2 * S[k], 3 * k * s0) if USE_TK else 3 * S[k]
    vz[k] = _d_rat((add_s + s0 + 1) ** 3, s03)
    rk[k] = r[k]
    if rk[k][0] == 0:
      continue
    x = _d_mul(vo[k], rk[k])
    xp = rk[k]
    for t in range(2, (M - 1) // k + 1):
      xp = _d_div_int(_d_mul(xp, x), t)
      term = _d_mul(xp, _d_pow(_d_int(t), t - 2)) if t > 2 else xp
      r[t * k] = _d_add(r[t * k], term)
    yk = _d_mul(vz[k], rk[k])
    tmax = (M - 1 - (k + 1)) // k
    if tmax <= 0:
      continue
    ytf = [(0, 0)] * (tmax + 1)
    ytf[0] = _d_int(1)
    for t in range(1, tmax + 1):
      ytf[t] = _d_div_int(_d_mul(ytf[t - 1], yk), t)
    r_old = r[:]
    for m in range(2 * k + 1, M):
      dm = _d_int(m)
      mp = _d_int(1)
      acc = r[m]
      tlim = (m - (k + 1)) // k
      for t in range(1, tlim + 1):
        m0 = m - t * k
        ro = r_old[m0]
        if ro[0]:
          acc = _d_add(acc, _d_mul(_d_mul(_d_norm(ro[0] * m0, ro[1]), mp), ytf[t]))
        mp = _d_mul(mp, dm)
      r[m] = acc

  # Backward z_k from z_M = Z0_PEEL.
  ln2_half_bound = Fraction(346, 1000)
  require(exp_bounds(2 * ln2_half_bound, 12)[1] < 2, "exp(0.692) >= 2")
  bump = _d_rat(1001, 1000)
  one_d = _d_int(1)
  z = _d_rat(Z0_PEEL.numerator, Z0_PEEL.denominator)
  max_wk = (0, 0)
  max_la = (0, 0)
  for k in range(M - 1, ms - 1, -1):
    zk = _d_pow(z, k)
    a = _d_mul(_d_mul(_d_norm(vz[k][0] * k, vz[k][1]), rk[k]), zk)
    wk = a
    for _ in range(60):
      nw = _d_mul(a, _d_exp_up(wk, 16))
      if _d_le(nw, wk):
        break
      wk = _d_mul(nw, bump)
    require(_d_le(wk, one_d) and _d_le(_d_mul(a, _d_exp_up(wk, 20)), wk), f"Step B fail k={k}")
    if _d_le(max_wk, wk):
      max_wk = wk
    z = _d_mul(z, _d_exp_up(_d_div_int(wk, k), 20))
    lhs_a = _d_mul(_d_mul(vo[k], rk[k]), _d_pow(z, k))
    require(_d_to_frac(lhs_a) <= ln2_half_bound, f"Step A fail k={k}")
    if _d_le(max_la, lhs_a):
      max_la = lhs_a

  # Pre-box Step 2 fixed point w at z_{m_*}.
  w = (0, 0)
  for _ in range(100):
    zew = _d_mul(z, _d_exp_up(w, 20))
    nw = (0, 0)
    zp = one_d
    for j in range(1, ms):
      zp = _d_mul(zp, zew)
      nw = _d_add(nw, _d_mul(y[j], zp))
    if _d_le(nw, w):
      break
    w = _d_mul(nw, bump)
  zew = _d_mul(z, _d_exp_up(w, 20))
  chk = (0, 0)
  for j in range(1, ms):
    chk = _d_add(chk, _d_mul(y[j], _d_pow(zew, j)))
  require(_d_le(w, one_d) and _d_le(chk, w), "pre-box w fixed point fail")

  g0_d = (0, 0)
  for m0 in range(ms, 2 * ms - 1):
    g0_d = _d_add(g0_d, _d_mul(c[m0], _d_pow(zew, m0)))
  g0_f = _d_to_frac(g0_d)

  # Exact Fraction doubling-block tail (M_j = M * 2^j, j >= 0).
  require(M >= 4, "M < 4")
  require(Z_INF * exp_bounds(LAM_LO, 12)[1] <= Z0_PEEL, "LAM_LO > ln(z0/z_inf)")
  d0 = Fraction(2, 5) * LAM_LO
  eps0 = d0 / 100
  require(2 * eps0 <= Fraction(1, 100) and eps0 < ln2_half_bound, "eps0 range")
  require((Fraction(25, 8) ** 3) * exp_bounds(Fraction(1, 100), 12)[1] <= 32, "32 const")
  c0 = Fraction(99, 100) * d0 * M
  require(c0 >= 30, "c0 < 30")
  e1_lo = exp_bounds(Fraction(1), 12)[0]
  require(Fraction(640, 3) < e1_lo**6, "tail ratio >= 1")
  c0_fl = c0.numerator // c0.denominator
  a0_hi = (4096 * g0_f * (M**7)) / (eps0 * (e1_lo**c0_fl))
  require(a0_hi < 1, "a_0 >= 1")
  pref = g0_f / s03
  require(pref < Fraction(1, 10**12), "prefactor >= 1e-12")
  l_min = 800 * s0 + T0 + 1
  print(f"  PASS: pu={PU_TARGET}, m_*={ms}, M={M}, z_0={Z0_PEEL}, Z_inf={Z_INF}, "
        f"use_Tk={USE_TK}, max_w_k <= {fmt_sci_ceil(_d_to_frac(max_wk))}, "
        f"max_u_k <= {fmt_sci_ceil(_d_to_frac(max_la))} <= 0.346 < ln(2)/2.")
  print(f"  z_{ms} <= {fmt_dec(_d_to_frac(z), 6, 'ceil')}, "
        f"w <= {fmt_dec(_d_to_frac(w), 6, 'ceil')}, "
        f"G_0 <= {fmt_sci_ceil(g0_f)}, G_0/S_0^3 <= {fmt_sci_ceil(pref)} < 1e-12.")
  print(f"  Tail: Lambda={LAM_LO}, c_0={fmt_dec(c0, 4, 'floor')} >= 30, "
        f"a_0 <= {fmt_sci_ceil(a0_hi)} < 1, L_min = {l_min}.")


def _boundary2(faces):
  bd = set()
  for u, v, w in faces:
    for e in ((u, v), (u, w), (v, w)):
      if e in bd:
        bd.remove(e)
      else:
        bd.add(e)
  return bd


def _boundary3(tets):
  bd = set()
  for v0, v1, v2, v3 in tets:
    for f in ((v0, v1, v2), (v0, v1, v3), (v0, v2, v3), (v1, v2, v3)):
      if f in bd:
        bd.remove(f)
      else:
        bd.add(f)
  return bd


def _fill_2cycle(z):
  cur = set(z)
  require(not _boundary2(cur), "not a 2-cycle")
  beta = set()
  while cur:
    vs = {x for f in cur for x in f}
    v = min(vs, key=lambda x: (ht(x), x))
    zv = [f for f in cur if v in f]
    c = sup_set({x for f in zv for x in f})
    psi = {(f[0], f[1], f[2], c) for f in zv if f[2] != c}
    beta ^= psi
    cur ^= _boundary3(psi)
  require(_boundary3(beta) == set(z), "fill_2cycle mismatch")
  return beta


def check_supplementary(phi, o_clean, cls) -> None:
  print("[7] Running supplementary exact checks (not relied on by the proof)")
  # 7a. Brute-force port-labeled rooted tree count.
  cases = [(1, (1, 1)), (1, (1, 1, 1)), (2, (1, 2)), (3, (1, 2, 3)), (2, (2, 2, 2)), (4, (1, 3, 1, 2))]
  for m0, js in cases:
    t = len(js)
    ws = (m0,) + js
    tot = 0
    for par in itertools.product(range(t + 1), repeat=t):
      ok = True
      for r in range(1, t + 1):
        cur = r
        for _ in range(t):
          if cur == 0:
            break
          cur = par[cur - 1]
        if cur != 0:
          ok = False
          break
      if ok:
        prod = 1
        for r in range(1, t + 1):
          prod *= ws[par[r - 1]]
        tot += prod
    require(tot == m0 * (m0 + sum(js)) ** (t - 1), "Prufer count mismatch")

  # 7b. End-to-end Sweep Decoder + (X, Z) + G_0^A + Lemma 3 on Omega = [0, N-1]^3.
  rng = _Lcg(20261223)

  def comp_sig(chain):
    sig = set()
    for v, F in chain.items():
      if not F:
        continue
      for i in range(12):
        if (F >> i) & 1:
          a, b = FACES[i]
          va, vb = add(v, a), add(v, b)
          for e in ((v, va), (v, vb), (va, vb)):
            if e in sig:
              sig.remove(e)
            else:
              sig.add(e)
    return sig

  def step_phi(sig):
    past = set()
    fut = defaultdict(int)
    for x, y in sig:
      past.add(y)
      fut[x] ^= 1 << PIDX[sub(y, x)]
    return {v: phi[am] for v, am in fut.items() if v not in past and am != 0}

  def apply_g0(chain):
    out = defaultdict(int, chain)
    for v, F in list(chain.items()):
      if F and f_A(F) == 0:
        _, pm, _ = psi_of(F)
        out[v] ^= F
        for i in range(3):
          if pm[i]:
            out[add(v, E[i])] ^= pm[i]
    return {v: F for v, F in out.items() if F}

  tot_trials = tot_x = tot_fc = tot_sv = 0
  for p_m, xi_m, ntr, N, t0_s, a_s in (
      (50, 0, 40, 6, 6, 3), (100, 0, 40, 6, 8, 4), (150, 50, 30, 5, 8, 4),
      (250, 0, 20, 5, 10, 5), (400, 0, 10, 4, 8, 3),
      (80, 0, 40, 6, 20, 2), (80, 0, 40, 6, 20, 5),
  ):
    u0 = (N - 1, N - 1, N - 1)
    u0m1 = (N - 2, N - 2, N - 2)
    for _ in range(ntr):
      tot_trials += 1
      eps = {}
      xi = set()
      for v in itertools.product(range(N), repeat=3):
        F = 0
        for i in range(12):
          if rng.randrange(1000) < p_m:
            F |= 1 << i
        if F:
          eps[v] = F
        if rng.randrange(1000) < xi_m:
          xi.add(v)
      X, Z, s1d, f_cor, z_base, s0_set = set(), set(), set(), set(), set(), set()
      role, wep_at, d2f0_at = {}, {}, {}
      pushes, ix_m, iz_m, q_at = defaultdict(list), defaultdict(set), defaultdict(set), defaultdict(set)

      def do_set3(v, ev, pv):
        if len(pv) >= 2:
          X.add(v); role[v] = "X"
        elif len(pv) == 1:
          i, kind, qm = pv[0]
          if kind == "1d1f" and (ev ^ qm) in o_clean:
            role[v] = "O"
          elif kind in ("1d2f0", "1dwpp") and ev == 0:
            role[v] = ("Q", i)
          elif kind == "Wep" and ev == 0:
            role[v] = "0"
          else:
            X.add(v); role[v] = "X"
        else:
          cl = cls[ev]
          if cl[0] == "O":
            role[v] = "O"
          elif cl[0] == "1d1f":
            i, b = cl[1], cl[2]; s1d.add(v); role[v] = "O"
            pushes[add(v, E[i])].append((i, "1d1f", Q_MASKS[i][b]))
          elif cl[0] == "1d2f0":
            i = cl[1]; s1d.add(v); role[v] = "O"; d2f0_at[v] = i
            pushes[add(v, E[i])].append((i, "1d2f0", Q_MASKS[i][3]))
          elif cl[0] == "1dwpp":
            i = cl[1]; s1d.add(v); role[v] = "Wpp"; z_base.add(v)
            pushes[add(v, E[i])].append((i, "1dwpp", Q_MASKS[i][3]))
          elif cl[0] == "Wep":
            i = cl[1]; role[v] = ("Wep", i); wep_at[v] = i
            pushes[add(v, E[i])].append((i, "Wep", 0))
          elif cl[0] == "Q":
            i = cl[1]; role[v] = ("Q", i); q_at[sub(v, E[i])].add(i)
          elif cl[0] == "Wpp":
            role[v] = "Wpp"; z_base.add(v)
          else:
            X.add(v); role[v] = "X"

      for h in range(ht(u0) + 1):
        for v in itertools.product(range(N), repeat=3):
          if ht(v) != h:
            continue
          ev = eps.get(v, 0)
          xp = [i for i in range(3) if sub(v, E[i]) in X]
          pv = pushes.get(v, [])
          if len(xp) >= 2 or v in f_cor:
            X.add(v); role[v] = "X"
          elif len(xp) == 1:
            i = xp[0]
            if ev not in S_SAFE[i] or v in xi or pv:
              X.add(v); role[v] = "X"
            else:
              role[v] = ("Y", i)
          elif iz_m.get(v):
            if ev not in o_clean or pv:
              X.add(v); role[v] = "X"
            else:
              role[v] = "O"
          elif ix_m.get(v):
            ix = ix_m[v]
            for pi, _, _ in pv:
              require(ix == {pi}, "unexpected push into I_X")
            if cls[ev][0] == "X" or (ev not in o_clean and any(c_bit(ev, i) for i in ix)) or (pv and ev != 0):
              X.add(v); role[v] = "X"
            else:
              if ev not in o_clean or pv:
                tot_sv += 1
              do_set3(v, ev, pv)
              require(v not in X, "I_X kept entered X")
          else:
            do_set3(v, ev, pv)
            if v in X:
              s0_set.add(v)
        zc = {w for w in X if ht(w) == h - 1} | {w for w in z_base if ht(w) == h - 1}
        for w, i in d2f0_at.items():
          if ht(w) == h - 1 and add(w, E[i]) not in X:
            zc.add(w)
        for w, i in wep_at.items():
          if ht(w) == h - 1 and add(w, E[i]) in X:
            zc.add(w)
        for w in q_at:
          if ht(w) == h - 1:
            zc.add(w)
        for w in zc:
          if not leq(w, u0m1):
            continue
          Z.add(w)
          xc = [i for i in range(3) if add(w, E[i]) in X]
          tgt = ix_m if w in X else iz_m
          if not xc:
            for d in range(3):
              tgt[add(w, E2[d])].add(d)
          elif len(xc) == 1:
            tgt[add(w, E2[xc[0]])].add(xc[0])
        for w in Z:
          if ht(w) != h - 2:
            continue
          xc = [i for i in range(3) if add(w, E[i]) in X]
          if len(xc) >= 2:
            continue
          sf_d = [(add(w, E2[d]) in X) or bool(c_bit(eps.get(add(w, E2[d]), 0), d)) for d in range(3)]
          if (len(xc) == 1 and sf_d[xc[0]]) or (not xc and sum(sf_d) >= 2):
            f_cor.add(add(w, U))
        for u in X:
          if ht(u) != h - 1:
            continue
          for d in range(3):
            w = sub(u, E[d])
            pd = add(w, E2[d])
            if (leq(w, u0m1)
                and sum(1 for r in range(3) if add(w, E[r]) in X) == 1
                and pd in X and pd not in s0_set):
              f_cor.add(add(w, U))

      def gfix(chain, verts):
        for v in sorted(verts, key=ht):
          F = chain.get(v, 0)
          if not F:
            continue
          ft = phi[f_A(F)]
          if F != ft:
            _, pm, _ = psi_of(F ^ ft)
            chain[v] = ft
            for i in range(3):
              if pm[i]:
                chain[add(v, E[i])] ^= pm[i]
        return defaultdict(int, {v: F for v, F in chain.items() if F})

      eta = gfix(defaultdict(int, eps), X | s1d)
      eta0 = dict(eta)
      g_in = defaultdict(list)
      for v in X:
        for d in P:
          g_in[add(v, d)].append(v)
      for v, r in role.items():
        if isinstance(r, tuple) and r[0] == "Y":
          i = r[1]
          ds = {d for d in P if d[i] == 0}
          ev = eps.get(v, 0)
          for fi in SF[i]:
            if (ev >> fi) & 1:
              ds.update(FACES[fi])
          for d in ds:
            g_in[add(v, d)].append(v)
      for v, F in eta0.items():
        if leq(v, u0) and v not in X and not (isinstance(role.get(v), tuple) and role[v][0] == "Y"):
          for d in {x for fi in range(12) if (F >> fi) & 1 for x in FACES[fi]}:
            g_in[add(v, d)].append(v)
      lp = {}

      def get_lp(v):
        if v in lp:
          return lp[v]
        best = 0 if (v in eta0 and leq(v, u0)) else -1
        for u in g_in.get(v, ()):
          lu = get_lp(u)
          if lu >= 0 and lu + 1 > best:
            best = lu + 1
        lp[v] = best
        return best

      eps_t = defaultdict(int, eps)
      for t in range(t0_s + 1):
        for v, F in eta.items():
          if not F or not leq(v, u0):
            continue
          r = role.get(v, "O")
          require(phi[f_A(F)] == F, "not fixed point")
          if r == "X":
            pass
          elif isinstance(r, tuple) and r[0] == "Y":
            require(F in S_SAFE[r[1]], "Y_i left S_safe")
          elif r == "0":
            require(False, "role 0 nonzero")
          else:
            require(F == eta0.get(v, 0), "bulk eta changed")
          require(get_lp(v) >= t, "path lemma failed")
        if t < t0_s:
          sig = comp_sig(eps_t)
          require(sig == comp_sig(eta), "sigma mismatch")
          for v, F in step_phi(sig).items():
            eps_t[v] ^= F
            eta[v] ^= F
          eta = gfix(eta, X)
      zeta = {v: F for v, F in eps_t.items() if F}
      for _ in range(a_s):
        zeta = apply_g0(zeta)
      epx = {}

      def get_epx(v):
        if v not in X:
          return 0
        if v in epx:
          return epx[v]
        best = 0
        for i in range(3):
          w = sub(v, E[i])
          if w in X:
            best = max(best, get_epx(w) + 1)
          elif w in s1d:
            best = max(best, 1)
        epx[v] = best
        return best

      for u in zeta:
        if leq(u, u0):
          near = any(leq(w, u) and ht(u) - ht(w) <= a_s for w in eta)
          longx = any(get_epx(v) >= a_s for v in [u] + [sub(u, E[i]) for i in range(3)])
          require(near or longx, "G_0^A lemma failed")
      tot_x += len(X)
      tot_fc += len(f_cor)

  # 7c. 3-torus decoding + G_0^A + exact d_3(beta) == eps + rho on L*Z^3 (with H^2 cocycles)
  #     and Phi^{-1}((2L*Z)^3) at p = 1/100 (L = 6, T_max = 12).
  l_sz = 6
  def mod_prim(v):
    return (v[0] % l_sz, v[1] % l_sz, v[2] % l_sz)
  def mod_bcc(v):
    m = 2 * l_sz
    x, y, z = phi_to_xyz(v)
    return phi_inv_to_abc((x % m, y % m, z % m))

  # Verify H^2(T^3; F_2) cocycles on L*Z^3.
  cocs = []
  for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    coc = set()
    for s in range(l_sz):
      u = tuple(s if m == i else 0 for m in range(3))
      coc.add((u, FIDX[(E[k], add(E[j], E[k]))]))
      coc.add((u, FIDX[(E[k], U)]))
      coc.add((u, FIDX[(add(E[i], E[k]), U)]))
    for u in itertools.product(range(l_sz), repeat=3):
      for di, _, loc, rf, _ in TETS:
        cnt = sum(1 for fi in range(12) if ((loc >> fi) & 1) and (u, fi) in coc)
        cnt += sum(1 for fi in range(12) if ((rf >> fi) & 1) and (mod_prim(add(u, E[di])), fi) in coc)
        require(cnt % 2 == 0, "not a 2-cocycle")
    cocs.append(coc)
  for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    sheet = set()
    for sj in range(l_sz):
      for sk in range(l_sz):
        u = [0, 0, 0]; u[j] = sj; u[k] = sk; ut = tuple(u)
        sheet.add((ut, FIDX[(E[j], add(E[j], E[k]))]))
        sheet.add((ut, FIDX[(E[k], add(E[j], E[k]))]))
    require([len(sheet & coc) % 2 for coc in cocs] == [1 if m == i else 0 for m in range(3)], "H_2 pairing")

  def run_torus(verts, mod_fn, use_cocs: bool):
    ok_d3 = 0
    for _ in range(30):
      eps = defaultdict(int)
      for v in verts:
        F = 0
        for fi in range(12):
          if rng.randrange(100) < 1:
            F |= 1 << fi
        if F:
          eps[v] = F
      cur = defaultdict(int, eps)
      for _ in range(12):
        sig = set()
        for v, F in cur.items():
          if not F:
            continue
          for fi in range(12):
            if (F >> fi) & 1:
              a, b = FACES[fi]
              for e in ((v, a), (v, b), (mod_fn(add(v, a)), sub(b, a))):
                if e in sig:
                  sig.remove(e)
                else:
                  sig.add(e)
        if not sig:
          break
        past = {mod_fn(add(v, d)) for v, d in sig}
        fut = defaultdict(int)
        for v, d in sig:
          fut[v] ^= 1 << PIDX[d]
        for v, am in fut.items():
          if v not in past and am != 0:
            cur[v] ^= phi[am]
      if sig:
        continue
      # Fill residual 2-cycle cur = eps + rho explicitly using G_0 on the torus!
      rem = defaultdict(int, {v: F for v, F in cur.items() if F})
      beta = defaultdict(int)
      for _ in range(20):
        if not rem:
          break
        nxt = defaultdict(int, rem)
        for v, F in list(rem.items()):
          if F and f_A(F) == 0:
            tm, pm, _ = psi_of(F)
            beta[v] ^= tm
            nxt[v] ^= F
            for i in range(3):
              if pm[i]:
                nxt[mod_fn(add(v, E[i]))] ^= pm[i]
        rem = defaultdict(int, {v: F for v, F in nxt.items() if F})
      if not rem:
        # Verify d_3(beta) == cur explicitly.
        bd3 = defaultdict(int)
        for v, tm in beta.items():
          for ti in range(6):
            if (tm >> ti) & 1:
              di, _, loc, rf, _ = TETS[ti]
              bd3[v] ^= loc
              bd3[mod_fn(add(v, E[di]))] ^= rf
        require({v: F for v, F in bd3.items() if F} == {v: F for v, F in cur.items() if F}, "d3(beta) != eps+rho")
        if use_cocs:
          fset = {(v, fi) for v, F in cur.items() for fi in range(12) if (F >> fi) & 1}
          require(all(len(fset & coc) % 2 == 0 for coc in cocs), "nonzero H_2 pairing")
        ok_d3 += 1
    return ok_d3

  prim_verts = list(itertools.product(range(l_sz), repeat=3))
  bcc_verts = sorted(
      phi_inv_to_abc((x, y, z))
      for x in range(2 * l_sz)
      for y in range(2 * l_sz)
      for z in range(2 * l_sz)
      if x % 2 == y % 2 == z % 2
  )
  require(len(bcc_verts) == 2 * l_sz**3, "bcc vertex count")
  ok_p = run_torus(prim_verts, mod_prim, True)
  ok_b = run_torus(bcc_verts, mod_bcc, False)

  # 7d. Pre-box + overlap-plus-peel isolation, T_k, and explicit k=3 filling on Z^3.
  def run_sweep_z3(faces):
    sig = _boundary2(faces)
    rho = set()
    steps = 0
    while sig:
      fl = step_phi(sig)
      ff = {
          (v, add(v, FACES[fi][0]), add(v, FACES[fi][1]))
          for v, F in fl.items()
          for fi in range(12)
          if (F >> fi) & 1
      }
      rho ^= ff
      sig ^= _boundary2(ff)
      steps += 1
    return rho, steps

  peel_ok = 0
  peel_clusters = 0
  for tr in range(24):
    s0_t = 2
    ms_t = 3 if tr < 12 else 5
    box_n = 10 if tr < 12 else 14
    n_pts = 14 if tr < 12 else 18
    pts = []
    for _ in range(n_pts):
      u = (rng.randrange(box_n), rng.randrange(box_n), rng.randrange(box_n))
      if u not in pts:
        pts.append(u)
    zeta_u = {}
    all_f = set()
    for u in pts:
      fs = set()
      for _ in range(4):
        x = (u[0] + rng.randrange(s0_t), u[1] + rng.randrange(s0_t), u[2] + rng.randrange(s0_t))
        a, b = FACES[rng.randrange(12)]
        f = (x, add(x, a), add(x, b))
        if f not in all_f:
          fs.add(f); all_f.add(f)
      zeta_u[u] = fs

    def cbox(K):
      a = inf_set(K)
      c = tuple(max(u[i] for u in K) + s0_t for i in range(3))
      return a, c

    def bovl(K1, K2):
      a1, c1 = cbox(K1)
      a2, c2 = cbox(K2)
      return all(a1[i] <= c2[i] and a2[i] <= c1[i] for i in range(3))

    # Pre-box Step 1: binary merge of overlapping small clusters (|K| < ms_t).
    small = [[u] for u in pts]
    big = []
    while True:
      merged = False
      for i in range(len(small)):
        for j in range(i + 1, len(small)):
          if bovl(small[i], small[j]):
            nk = small[i] + small[j]
            small.pop(j); small.pop(i)
            (small if len(nk) < ms_t else big).append(nk)
            merged = True
            break
        if merged:
          break
      if not merged:
        break
    for K in small + big:
      a, c = cbox(K)
      require(all(c[i] - a[i] <= len(K) * s0_t for i in range(3)), "pre-box1 side")

    def absorb(pool, hosts, lo_fn, hi_fn):
      while True:
        rem = []
        adds = defaultdict(list)
        for K in pool:
          a, _ = cbox(K)
          j = len(K)
          lo_d, hi_d = lo_fn(j), hi_fn(j)
          best = None
          for hi, H in enumerate(hosts):
            for u in H:
              if all(lo_d <= a[c] - u[c] <= hi_d for c in range(3)):
                key = (sub(u, a), hi)
                if best is None or key < best:
                  best = key
          if best is None:
            rem.append(K)
          else:
            adds[best[1]].extend(K)
        if not adds:
          return rem
        for hi, extra in adds.items():
          hosts[hi].extend(extra)
        pool = rem

    # Pre-box Step 2: synchronous BFS absorption of small into big.
    peeled = absorb(small, big, lambda j: -j * s0_t, lambda j: s0_t + 2 * j * s0_t)
    for K in big:
      a, c = cbox(K)
      require(all(c[i] - a[i] <= (3 * len(K) - 2 * ms_t) * s0_t for i in range(3)), "pre-box2 side")

    # Overlap-plus-peel for k = ms_t, ms_t + 1, ...
    active = big
    s_tbl = {}
    for m in range(ms_t, len(pts) + 1):
      bv = (3 * m - 2 * ms_t) * s0_t
      for k in range(ms_t, m):
        if m % k == 0:
          bv = max(bv, (m // k) * s_tbl[k])
        if m - k > k:
          ad = s_tbl[k] + min(2 * s_tbl[k], 3 * k * s0_t) if USE_TK else 3 * s_tbl[k]
          bv = max(bv, s_tbl[m - k] + ad)
      s_tbl[m] = bv
    k = ms_t
    while active:
      ck = [K for K in active if len(K) == k]
      hosts = [K for K in active if len(K) > k]
      if ck:
        # Step A: connected components of overlapping mass-k clusters.
        vis = [False] * len(ck)
        solo = []
        for i in range(len(ck)):
          if vis[i]:
            continue
          comp = [i]; vis[i] = True; q = [i]
          while q:
            cur_i = q.pop()
            for j in range(len(ck)):
              if not vis[j] and bovl(ck[cur_i], ck[j]):
                vis[j] = True; comp.append(j); q.append(j)
          if len(comp) == 1:
            solo.append(ck[i])
          else:
            hosts.append([u for idx in comp for u in ck[idx]])
        # Step B: synchronous BFS absorption of solo mass-k into hosts.
        sk = s_tbl[k]
        hi_k = s0_t + (min(2 * sk, 3 * k * s0_t) if USE_TK else 2 * sk)
        peeled.extend(absorb(solo, hosts, lambda _j, s=sk: -s, lambda _j, h=hi_k: h))
      for K in hosts:
        a, c = cbox(K)
        require(all(c[i] - a[i] <= s_tbl[len(K)] for i in range(3)), "peel side")
      active = hosts
      k += 1

    rho_glob, steps_glob = run_sweep_z3(all_f)
    require(steps_glob <= 3 * len(pts) * s0_t, "global T_k bound exceeded")
    rho_sum = set()
    for K in peeled:
      fk = set()
      for u in K:
        fk |= zeta_u[u]
      rk, sk_steps = run_sweep_z3(fk)
      require(sk_steps <= 3 * len(K) * s0_t, "cluster T_k bound exceeded")
      _fill_2cycle(fk ^ rk)
      rho_sum ^= rk
    require(rho_sum == rho_glob, "peel isolation mismatch")
    peel_ok += 1
    peel_clusters += len(peeled)

  print(f"  PASS: 6/6 Prufer counts; {tot_trials}/{tot_trials} Omega trials "
        f"(X={tot_x}, F_corner={tot_fc}, I_X_kept={tot_sv}); "
        f"L=6 p=0.01 exact d_3(beta)=eps+rho: L*Z^3 {ok_p}/30 (H_2 pairing I_3), "
        f"(2L*Z)^3 {ok_b}/30; {peel_ok}/24 peel-isolation + T_k + k=3 filling "
        f"checks ({peel_clusters} clusters).")


def main() -> int:
  check_lattice()
  phi = check_rule()
  check_domination(phi)
  o_clean, cls, bulk = check_parameters(phi)
  s0, _ = check_dp(bulk)
  check_peel(s0)
  check_supplementary(phi, o_clean, cls)
  print("ALL CHECKS PASSED: p_th >= 1/100 (0.01).")
  return 0


if __name__ == "__main__":
  sys.exit(main())
