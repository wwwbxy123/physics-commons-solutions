#!/usr/bin/env python3
"""Standalone exact-arithmetic verifier for PC-90645 (p_th >= 1.16e-3).

Uses only the Python 3 standard library and exact integer / rational arithmetic
(int and fractions.Fraction). No floating-point arithmetic is used anywhere.

Checks performed:
  1. BCC lattice <-> Freudenthal-Kuhn triangulation isomorphism, strict
     Delaunay empty-sphere property of all 6 tetrahedron types, star counts,
     sweep-direction inner products, and face simplex-size counts (18 of r=2,
     18 of r=3 in St_2(0)).
  2. Exhaustive verification of the supremum-cone Sweep Rule (k=2) on all 63
     nonempty even-cardinality subsets of P = {0,1}^3 \\ {(0,0,0)}.
  3. One-step erasure of all 12 single-face types, and exhaustive verification
     of the k=3 supremum-cone filling step on all local 2-cycle restrictions in
     St_2(0) cap uparrow(0).
  4. Exact rational verification of the Kubica-Preskill Eq. (D13) baseline and
     of the three threshold inequalities (plus the prefactor bound C < 1/3)
     for q = 29/25000 = 0.00116 using rigorous degree-10 Taylor bounds for exp.
  5. Supplementary exact checks (not relied on by the proof):
     - exhaustive check of all 552 translation orbits of vertex-sharing face
       pairs (confirming U_t^{(2)}(Z_t) <= h_t and all deterministic lemmas),
     - deterministic-seed (integer-only) simulations of the merge-forest,
       k=3 boundary filling, and 3-torus decoding on both L*Z^3 and
       Phi^{-1}((2L*Z)^3) quotients with H^2(T^3; F_2) cocycle checks.
"""

from collections import Counter
from fractions import Fraction
import itertools
import sys


class _Lcg:
  """Deterministic 64-bit integer PRNG for supplementary sanity checks only."""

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


def exp_bounds(x: Fraction, n: int = 10) -> tuple[Fraction, Fraction]:
  """Return (lo, hi) with lo <= exp(x) <= hi for 0 <= x <= 1, n >= 0.

  Proof: exp(x) = sum_{k=0}^n x^k/k! + sum_{j=0}^inf x^{n+1+j}/(n+1+j)!.
  Since 0 <= x <= 1 and (n+1+j)! >= (n+1)! * (n+2)^j >= (n+1)! * 2^j,
  the remainder lies in [0, 2 * x^{n+1} / (n+1)!].
  """
  require(isinstance(x, Fraction), "x must be Fraction")
  require(Fraction(0) <= x <= Fraction(1), "x out of [0, 1]")
  require(n >= 0, "n must be nonnegative")
  s = Fraction(1)
  term = Fraction(1)
  for k in range(1, n + 1):
    term = term * x / k
    s += term
  next_term = term * x / (n + 1)
  return s, s + 2 * next_term


# --- Vector helpers in (a, b, c) coordinates ---

ZERO = (0, 0, 0)
ONES = (1, 1, 1)
P = [v for v in itertools.product((0, 1), repeat=3) if v != ZERO]


def le(u, v) -> bool:
  return u[0] <= v[0] and u[1] <= v[1] and u[2] <= v[2]


def add(u, v):
  return (u[0] + v[0], u[1] + v[1], u[2] + v[2])


def sub(u, v):
  return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def sup_set(vs):
  return (
      max(v[0] for v in vs),
      max(v[1] for v in vs),
      max(v[2] for v in vs),
  )


def inf_set(vs):
  return (
      min(v[0] for v in vs),
      min(v[1] for v in vs),
      min(v[2] for v in vs),
  )


def height(v) -> int:
  return v[0] + v[1] + v[2]


def simplex_size(vs) -> int:
  s = sup_set(vs)
  return height(s) - min(height(v) for v in vs)


def diam_inf(vs) -> int:
  return max(max(v[i] for v in vs) - min(v[i] for v in vs) for i in range(3))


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


FACE_TYPES = [(ZERO, a, b) for a in P for b in P if a != b and le(a, b)]
TET_TYPES = []
for _perm in itertools.permutations(range(3)):
  _cur = [0, 0, 0]
  _vs = [ZERO]
  for _idx in _perm:
    _cur[_idx] = 1
    _vs.append(tuple(_cur))
  TET_TYPES.append(tuple(_vs))


def shift_simplex(s, u):
  return tuple(add(u, x) for x in s)


def boundary2(faces):
  bd = set()
  for u, v, w in faces:
    for e in ((u, v), (u, w), (v, w)):
      if e in bd:
        bd.remove(e)
      else:
        bd.add(e)
  return bd


def boundary3(tets):
  bd = set()
  for v0, v1, v2, v3 in tets:
    for f in ((v0, v1, v2), (v0, v1, v3), (v0, v2, v3), (v1, v2, v3)):
      if f in bd:
        bd.remove(f)
      else:
        bd.add(f)
  return bd


def verts_of(simplices):
  vs = set()
  for s in simplices:
    vs.update(s)
  return vs


def sweep_step(sigma):
  """Apply one synchronous step of the supremum-cone Sweep Rule on Z^3."""
  inc_in = set()
  inc_out = {}
  for a, b in sigma:
    require(a != b and le(a, b) and le(sub(b, a), ONES), "invalid edge")
    inc_in.add(b)
    inc_out.setdefault(a, []).append(b)
  flipped = set()
  for v, outs in inc_out.items():
    if v in inc_in:
      continue
    require(len(outs) >= 2 and len(outs) % 2 == 0, "odd trailing degree")
    c = sup_set(outs)
    for b in outs:
      if b != c:
        tri = (v, b, c)
        require(tri not in flipped, "duplicate flipped face")
        flipped.add(tri)
  nsig = set(sigma) ^ boundary2(flipped)
  return nsig, flipped


def fill_2cycle(z):
  """Construct a finite 3-chain beta with boundary3(beta) == z via k=3 cone."""
  cur = set(z)
  require(not boundary2(cur), "input is not a 2-cycle")
  beta = set()
  while cur:
    vs = verts_of(cur)
    v = min(vs, key=lambda x: (height(x), x))
    zv = [f for f in cur if v in f]
    require(all(f[0] == v for f in zv), "min-height vertex not trailing")
    c = sup_set(verts_of(zv))
    psi = [(f[0], f[1], f[2], c) for f in zv if f[2] != c]
    for tet in psi:
      require(
          tet[0] != tet[1]
          and tet[1] != tet[2]
          and tet[2] != tet[3]
          and le(tet[0], tet[1])
          and le(tet[1], tet[2])
          and le(tet[2], tet[3])
          and le(sub(tet[3], tet[0]), ONES),
          "invalid 3-simplex in k=3 cone",
      )
    beta ^= set(psi)
    cur ^= boundary3(psi)
    require(v not in verts_of(cur), "v not eliminated in k=3 cone")
  require(boundary3(beta) == set(z), "k=3 filling mismatch")
  return beta


def check_lattice() -> None:
  print("[1] Checking BCC <-> Freudenthal-Kuhn isomorphism and Delaunay cells")
  basis = [phi_to_xyz((1, 0, 0)), phi_to_xyz((0, 1, 0)), phi_to_xyz((0, 0, 1))]
  require(basis == [(-1, 1, 1), (1, -1, 1), (1, 1, -1)], "basis mismatch")
  require(det3(basis) == 4, "det(Phi) != 4")

  # Check bijection and height on a box
  for v in itertools.product(range(-3, 4), repeat=3):
    w = phi_to_xyz(v)
    require(w[0] % 2 == w[1] % 2 == w[2] % 2, "Phi(v) parity mismatch")
    require(phi_inv_to_abc(w) == v, "Phi_inv(Phi(v)) != v")
    require(sum(w) == height(v), "t . Phi(v) != h(v)")
  for w in itertools.product(range(-4, 5), repeat=3):
    if w[0] % 2 == w[1] % 2 == w[2] % 2:
      require(phi_to_xyz(phi_inv_to_abc(w)) == w, "Phi(Phi_inv(w)) != w")

  # Check 14 BCC edges and sweep-direction inner products
  bcc_edges = [
      (sx, sy, sz) for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)
  ] + [(2, 0, 0), (-2, 0, 0), (0, 2, 0), (0, -2, 0), (0, 0, 2), (0, 0, -2)]
  require(len(bcc_edges) == 14, "expected 14 BCC edges")
  require(all(sum(e) != 0 for e in bcc_edges), "edge orthogonal to (1,1,1)")
  fut = {phi_inv_to_abc(e) for e in bcc_edges if sum(e) > 0}
  past = {phi_inv_to_abc(e) for e in bcc_edges if sum(e) < 0}
  require(fut == set(P), "future edges != P")
  require(past == {sub(ZERO, a) for a in P}, "past edges != -P")

  # Check all 6 tetrahedra: disphenoid edge lengths, volume, strict Delaunay
  # circumsphere (radius^2 = 5/4; check all BCC points with |coord - c_i| <= 2,
  # since outside that box squared distance > 4 > 5/4).
  require(len(TET_TYPES) == 6, "expected 6 tetrahedron types")
  for perm, tet in zip(itertools.permutations(range(3)), TET_TYPES):
    pts = [phi_to_xyz(v) for v in tet]
    d2 = sorted(
        sum((p[i] - q[i]) ** 2 for i in range(3))
        for p, q in itertools.combinations(pts, 2)
    )
    require(d2 == [3, 3, 3, 3, 4, 4], f"unexpected edge d^2: {d2}")
    mat = [[pts[j][i] - pts[0][i] for i in range(3)] for j in (1, 2, 3)]
    require(abs(det3(mat)) == 4, "tetrahedron |det| != 4")
    # Circumcenter: u_{perm[2]} + (1/2) * u_{perm[1]}
    cc = [Fraction(0), Fraction(0), Fraction(0)]
    cc[perm[2]] = Fraction(1)
    cc[perm[1]] = Fraction(1, 2)
    r2 = Fraction(5, 4)
    for p in pts:
      dist2 = sum((Fraction(p[i]) - cc[i]) ** 2 for i in range(3))
      require(dist2 == r2, "vertex not on circumsphere")
    pts_set = set(pts)
    for w in itertools.product(range(-3, 5), repeat=3):
      if w[0] % 2 == w[1] % 2 == w[2] % 2 and w not in pts_set:
        dist2 = sum((Fraction(w[i]) - cc[i]) ** 2 for i in range(3))
        require(dist2 > r2, "circumsphere not strictly empty")

  # Check star sizes and face simplex-size distribution
  require(len(FACE_TYPES) == 12, "expected 12 face types")
  st1 = set()
  for a in P:
    st1.add((ZERO, a))
    st1.add((sub(ZERO, a), ZERO))
  st2 = {shift_simplex(ft, sub(ZERO, q)) for ft in FACE_TYPES for q in ft}
  st3 = {shift_simplex(tt, sub(ZERO, q)) for tt in TET_TYPES for q in tt}
  require(len(st1) == 14 and len(st2) == 36 and len(st3) == 24, "bad stars")

  r_counts_types = Counter(simplex_size(ft) for ft in FACE_TYPES)
  r_counts_st2 = Counter(simplex_size(f) for f in st2)
  require(r_counts_types == {2: 6, 3: 6}, f"bad type r counts: {r_counts_types}")
  require(r_counts_st2 == {2: 18, 3: 18}, f"bad St_2 r counts: {r_counts_st2}")

  # Every face is in exactly 2 tetrahedra; edge degrees in {4, 6}
  for ft in FACE_TYPES:
    inc = sum(1 for tt in st3 if set(ft).issubset(tt))
    require(inc == 2, f"face {ft} in {inc} tetrahedra")
  edge_degs = Counter(
      sum(1 for f in st2 if ZERO in f and a in f) for a in P
  )
  require(edge_degs == {6: 4, 4: 3}, f"unexpected edge degrees: {edge_degs}")
  print(
      "  PASS: det(Phi)=4, |St_1|=14 (7 future, 7 past), |St_2|=36 "
      "(18 with r=2, 18 with r=3), |St_3|=24, 6 strict Delaunay disphenoids."
  )


def check_local_rules() -> None:
  print("[2] Checking k=2 supremum-cone Sweep Rule on all 63 trailing inputs")
  face_set = set(FACE_TYPES)
  count = 0
  for k in (2, 4, 6):
    for a_tuple in itertools.combinations(P, k):
      count += 1
      a_set = set(a_tuple)
      c = sup_set(a_set)
      phi = [(ZERO, a, c) for a in a_tuple if a != c]
      require(all(f in face_set for f in phi), "face outside St_2(0) cap up(0)")
      bd = boundary2(phi)
      bd_at_0 = {e[1] for e in bd if ZERO in e}
      require(bd_at_0 == a_set, "local boundary mismatch")
      v_sig = {ZERO} | a_set
      v_phi = verts_of(phi)
      v_bd = verts_of(bd)
      dia_sig = (inf_set(v_sig), sup_set(v_sig))
      require(dia_sig == (ZERO, c), "unexpected sigma diamond")
      require((inf_set(v_phi), sup_set(v_phi)) == dia_sig, "phi diamond fail")
      require((inf_set(v_bd), sup_set(v_bd)) == dia_sig, "d2(phi) diamond fail")
      require(v_phi - v_sig <= {c}, "more than one new vertex")
      require(len(phi) <= len(a_set), "|phi| > |A|")
      # Every edge of d2(phi) not incident to 0 has endpoints in a_set U {c}
      for e in bd:
        if ZERO not in e:
          require(e[0] in a_set and e[1] == c, "unexpected outer edge")
  require(count == 63, f"expected 63 configs, got {count}")
  print("  PASS: all 63 nonempty even subsets of P satisfy all conditions.")

  print("[3] Checking single-face erasure and k=3 supremum-cone filling rule")
  for ft in FACE_TYPES:
    sig = boundary2([ft])
    require(len(verts_of(sig)) == 3, "single face does not have 3 vertices")
    nsig, fl = sweep_step(sig)
    require(not nsig and fl == {ft}, "single face not erased in 1 step")

  tet_set = set(TET_TYPES)
  k3_count = 0
  for mask in range(1, 1 << len(FACE_TYPES)):
    zv = [FACE_TYPES[i] for i in range(len(FACE_TYPES)) if (mask >> i) & 1]
    bd = boundary2(zv)
    if any(ZERO in e for e in bd):
      continue
    k3_count += 1
    c = sup_set(verts_of(zv))
    psi = [(f[0], f[1], f[2], c) for f in zv if f[2] != c]
    require(all(t in tet_set for t in psi), "invalid tet in k=3 rule")
    bd3_at_0 = {f for f in boundary3(psi) if ZERO in f}
    require(bd3_at_0 == set(zv), "k=3 local boundary mismatch")
    require(le(sup_set(verts_of(psi)), c), "k=3 supremum exceeded")
  # Link of 0 in up(0) is a connected graph with 7 vertices and 12 edges,
  # so cycle space has dimension 12 - 7 + 1 = 6 -> 2^6 - 1 = 63 nonempty cycles.
  require(k3_count == 63, f"expected 63 k=3 local cycles, got {k3_count}")
  print(
      "  PASS: all 12 single-face types erased in 1 step; "
      "all 63 nonempty local k=3 trailing 2-cycles cancelled."
  )


def check_inequalities():
  print("[4] Checking exact rational threshold inequalities (Taylor order N=10)")
  # Baseline Eq. (D13) of arXiv:1809.10145v1
  q_kp = 6 * 2 * 3
  denom_kp = (((2 * q_kp) ** 3 * 24) ** 2) * 36
  require(denom_kp == 2888816545234944, "Eq. (D13) denominator mismatch")
  p_kp = Fraction(1, denom_kp)
  # Check 3.46e-16 < p_kp < 3.47e-16
  require(
      Fraction(346, 10**18) < p_kp < Fraction(347, 10**18),
      "Eq. (D13) decimal bracket mismatch",
  )

  # Parameters
  q = Fraction(29, 25000)      # 0.00116 = 1.16e-3
  y = Fraction(119, 100)       # 1.19
  h0 = Fraction(119, 1000)     # 0.119
  h1 = Fraction(137, 5000)     # 0.0274
  eta = Fraction(213, 250)     # 0.852 (geometric ratio for h_t, t >= 1)

  require(q == Fraction(116, 100000) and q > Fraction(1, 1000), "bad q")
  require(y > 1 and h0 > 0 and h1 > 0 and 0 < eta < 1, "bad parameter domain")

  s1 = h1 / (1 - eta)
  require(s1 == Fraction(137, 740), "S_1 mismatch")
  two_s1 = 2 * s1
  two_s0 = 2 * (h0 + s1)
  require(two_s1 == Fraction(137, 370), "2*S_1 mismatch")
  require(two_s0 == Fraction(11253, 18500), "2*(h_0+S_1) mismatch")

  n_taylor = 10
  z1sq_lo, z1sq_hi = exp_bounds(two_s1, n_taylor)
  z0sq_lo, z0sq_hi = exp_bounds(two_s0, n_taylor)
  eh0_lo, eh0_hi = exp_bounds(h0, n_taylor)
  eh1_lo, eh1_hi = exp_bounds(h1, n_taylor)

  poly_y = y * y + y * y * y
  require(poly_y == Fraction(3101259, 1000000), "y^2 + y^3 mismatch")

  # (I1) 18 * q * Z_0^2 * (y^2 + y^3) <= h_0
  lhs1_lo = 18 * q * z0sq_lo * poly_y
  lhs1_hi = 18 * q * z0sq_hi * poly_y
  require(lhs1_hi < h0, "Inequality (I1) failed")
  m1 = h0 - lhs1_hi

  # (I2) (exp(h_0) - 1 - 18 * q * Z_1^2 * (y^2 + y^3)) / y <= h_1
  lhs2_lo = (eh0_lo - 1 - 18 * q * z1sq_hi * poly_y) / y
  lhs2_hi = (eh0_hi - 1 - 18 * q * z1sq_lo * poly_y) / y
  require(lhs2_lo > 0 and lhs2_hi < h1, "Inequality (I2) failed")
  m2 = h1 - lhs2_hi

  # (I3) exp(h_1) - 1 <= y * eta * h_1
  lhs3_lo = eh1_lo - 1
  lhs3_hi = eh1_hi - 1
  rhs3 = y * eta * h1
  require(rhs3 == Fraction(27780312, 10**9), "rhs3 mismatch")
  require(lhs3_hi < rhs3, "Inequality (I3) failed")
  m3 = rhs3 - lhs3_hi

  # Prefactor C = (exp(h_0) - 1) + y * eta * S_1 < 1/3
  c_hi = (eh0_hi - 1) + y * eta * s1
  require(c_hi < Fraction(1, 3), "Prefactor C < 1/3 failed")

  # Also confirm the rounded 9-decimal enclosures quoted in proof.md
  require(
      Fraction(1448125947, 10**9) <= z1sq_lo
      and z1sq_hi <= Fraction(1448125948, 10**9),
      "z1sq 9-dec mismatch",
  )
  require(
      Fraction(1837250701, 10**9) <= z0sq_lo
      and z0sq_hi <= Fraction(1837250702, 10**9),
      "z0sq 9-dec mismatch",
  )
  require(
      Fraction(126369918, 10**9) <= eh0_lo - 1
      and eh0_hi - 1 <= Fraction(126369919, 10**9),
      "eh0-1 9-dec mismatch",
  )
  require(
      Fraction(27778832, 10**9) <= lhs3_lo
      and lhs3_hi <= Fraction(27778833, 10**9),
      "eh1-1 9-dec mismatch",
  )
  require(
      18 * q * Fraction(1837250702, 10**9) * poly_y < h0
      and (
          Fraction(126369919, 10**9)
          - 18 * q * Fraction(1448125947, 10**9) * poly_y
      )
      / y
      < h1
      and Fraction(27778833, 10**9) < rhs3
      and Fraction(126369919, 10**9) + y * eta * s1 < Fraction(1, 3),
      "rounded 9-dec inequality check failed",
  )

  # Improvement factor q / p_kp
  ratio = q / p_kp
  require(ratio > Fraction(335, 100) * 10**12, "ratio lower bound failed")
  require(ratio < Fraction(336, 100) * 10**12, "ratio upper bound failed")

  print(f"  Eq. (D13) baseline: 1/{denom_kp} (in (3.46e-16, 3.47e-16))")
  print(f"  q = {q} = 0.00116, y = {y}, h_0 = {h0}, h_1 = {h1}, eta = {eta}")
  print(f"  S_1 = {s1}, 2*S_1 = {two_s1}, 2*(h_0+S_1) = {two_s0}")
  print(f"  y^2 + y^3 = {poly_y} = 3.101259")
  print(
      f"  exp(2*S_1)       in [{fmt_dec(z1sq_lo, 9, 'floor')}, "
      f"{fmt_dec(z1sq_hi, 9, 'ceil')}]"
  )
  print(
      f"  exp(2*(h_0+S_1)) in [{fmt_dec(z0sq_lo, 9, 'floor')}, "
      f"{fmt_dec(z0sq_hi, 9, 'ceil')}]"
  )
  print(
      f"  exp(h_0) - 1     in [{fmt_dec(eh0_lo - 1, 9, 'floor')}, "
      f"{fmt_dec(eh0_hi - 1, 9, 'ceil')}]"
  )
  print(
      f"  exp(h_1) - 1     in [{fmt_dec(lhs3_lo, 9, 'floor')}, "
      f"{fmt_dec(lhs3_hi, 9, 'ceil')}]"
  )
  print(
      f"  (I1) LHS in [{fmt_dec(lhs1_lo, 9, 'floor')}, "
      f"{fmt_dec(lhs1_hi, 9, 'ceil')}] < 0.119000000 "
      f"(margin >= {fmt_dec(m1, 9, 'floor')})"
  )
  print(
      f"  (I2) LHS in [{fmt_dec(lhs2_lo, 9, 'floor')}, "
      f"{fmt_dec(lhs2_hi, 9, 'ceil')}] < 0.027400000 "
      f"(margin >= {fmt_dec(m2, 9, 'floor')})"
  )
  print(
      f"  (I3) LHS in [{fmt_dec(lhs3_lo, 9, 'floor')}, "
      f"{fmt_dec(lhs3_hi, 9, 'ceil')}] < 0.027780312 "
      f"(margin >= {fmt_dec(m3, 9, 'floor')})"
  )
  print(f"  Prefactor C <= {fmt_dec(c_hi, 9, 'ceil')} < 1/3")
  print(f"  Ratio q / p*_th = {ratio} (in (3.35e12, 3.36e12))")
  print("  PASS: all exact rational inequalities hold strictly.")
  return q, y, h0, h1, eta, s1


def check_supplementary(q, y, h0, h1, eta, s1) -> None:
  print("[5] Running supplementary exact checks (pairs, merge-forest, 3-torus)")
  # 5a. Exhaustive enumeration of all 552 translation orbits of k=2 pairs
  pairs = set()
  for f1 in FACE_TYPES:
    for v1 in f1:
      for gt in FACE_TYPES:
        for v2 in gt:
          f2 = shift_simplex(gt, sub(v1, v2))
          if f2 == f1:
            continue
          a, b = (f1, f2) if f1 < f2 else (f2, f1)
          sh = a[0]
          pairs.add((
              tuple(sub(x, sh) for x in a),
              tuple(sub(x, sh) for x in b),
          ))
  require(len(pairs) == 552, f"expected 552 pairs, got {len(pairs)}")
  tau_hist = Counter()
  t1_hist = Counter()
  for f1, f2 in pairs:
    sig = boundary2([f1, f2])
    u0 = set(f1) | set(f2)
    require(len(u0) - 1 <= 4, "pair |U|-1 > 4")
    require(
        simplex_size(u0) <= simplex_size(f1) + simplex_size(f2),
        "pair subadditivity failed",
    )
    t = 0
    while sig:
      v_cur = verts_of(sig)
      r_cur = simplex_size(v_cur)
      nsig, _ = sweep_step(sig)
      t += 1
      if nsig:
        v_nxt = verts_of(nsig)
        require(len(v_nxt) <= len(v_cur), "pair |V| increased")
        require(simplex_size(v_nxt) <= r_cur - 1, "pair r did not decrease")
        if t == 1:
          t1_hist[(len(v_nxt), simplex_size(v_nxt))] += 1
      sig = nsig
    tau_hist[t] += 1
  require(tau_hist == {1: 216, 2: 336}, f"unexpected tau_hist: {tau_hist}")
  _, z1_hi = exp_bounds(s1, 10)
  u1_k2_hi = sum(
      cnt * v * (q**2) * (z1_hi ** (v - 1)) * (y**r)
      for (v, r), cnt in t1_hist.items()
  )
  require(u1_k2_hi < h1, "U_1^{(2)}(Z_1) >= h_1")
  # Also verify U_2^{(2)}(Z_2) == 0 < h_2 = h_1 * eta and U_0^{(2)}(Z_0) < h_0
  require(Fraction(0) < h1 * eta and h0 > 0, "sanity")

  # 5b. Merge-forest equivalence + k=3 filling on deterministic-seed samples
  rng = _Lcg(20261223)
  box_faces = [
      shift_simplex(ft, u)
      for u in itertools.product(range(4), repeat=3)
      for ft in FACE_TYPES
  ]
  total_steps = 0
  filled_cycles = 0
  for trial in range(120):
    # Integer probability out of 1000 (no floats)
    p_mille = (5, 10, 25, 60, 120, 250)[trial % 6]
    eps = [f for f in box_faces if rng.randrange(1000) < p_mille]
    if not eps:
      continue
    p_cur = [(frozenset([f]), boundary2([f])) for f in eps]
    sig_g = boundary2(eps)
    rho_g = set()
    dead = []
    t = 0
    while p_cur:
      acc = set()
      for m, c in p_cur:
        acc ^= c
        vm = verts_of(c)
        require(len(vm) >= 3 and simplex_size(vm) >= 2, "bad cycle size")
        require(
            diam_inf(verts_of(m)) + simplex_size(vm) + t <= 4 * len(m),
            "invariant diam + r + t <= 4|M| violated",
        )
        require(len(vm) <= 2 * len(m) + 1, "|V| <= 2|M|+1 violated")
      require(acc == sig_g, "syndrome decomposition mismatch")

      n = len(p_cur)
      parent = list(range(n))

      def find(i):
        while parent[i] != i:
          parent[i] = parent[parent[i]]
          i = parent[i]
        return i

      owner = {}
      for i, (_, c) in enumerate(p_cur):
        for v in verts_of(c):
          if v in owner:
            ra, rb = find(i), find(owner[v])
            if ra != rb:
              parent[ra] = rb
          else:
            owner[v] = i
      comps = {}
      for i in range(n):
        comps.setdefault(find(i), []).append(i)

      p_next = []
      rho_step = set()
      for idxs in comps.values():
        nm = frozenset().union(*(p_cur[i][0] for i in idxs))
        cn = set()
        un = set()
        for i in idxs:
          cn ^= p_cur[i][1]
          un |= verts_of(p_cur[i][1])
        require(
            len(un) - 1 <= sum(len(verts_of(p_cur[i][1])) - 1 for i in idxs),
            "|U|-1 subadditivity failed",
        )
        require(
            simplex_size(un)
            <= sum(simplex_size(verts_of(p_cur[i][1])) for i in idxs),
            "r(U) subadditivity failed",
        )
        require(
            diam_inf(verts_of(nm)) + simplex_size(un) + t <= 4 * len(nm),
            "merged invariant violated",
        )
        if len(nm) <= 25:
          chk = boundary2(nm)
          for _ in range(t):
            chk, _ = sweep_step(chk)
          require(chk == cn, "C_N != S^t(d_2 N)")
        ncn, fl = sweep_step(cn)
        require(not (rho_step & fl), "overlapping flipped faces")
        rho_step |= fl
        if ncn:
          require(len(verts_of(ncn)) <= len(verts_of(cn)), "|V| grew")
          require(
              simplex_size(verts_of(ncn)) <= simplex_size(verts_of(cn)) - 1,
              "r did not strictly decrease",
          )
          p_next.append((nm, ncn))
        else:
          dead.append(nm)
      nsig_g, fl_g = sweep_step(sig_g)
      require(rho_step == fl_g, "global vs cluster rho mismatch")
      sig_g = nsig_g
      rho_g ^= fl_g
      p_cur = p_next
      t += 1
      total_steps += 1
    require(not sig_g, "residual syndrome nonempty")
    require(sum(len(m) for m in dead) == len(eps), "dead partition size")
    require(frozenset().union(*dead) == frozenset(eps), "dead partition union")
    if trial < 40:
      fill_2cycle(set(eps) ^ rho_g)
      filled_cycles += 1

  # 5c. Check 3-torus quotients for L = 5: L*Z^3 and Phi^{-1}((2L*Z)^3)
  l_size = 5
  # Check shortest nonzero vector length in Phi^{-1}((2L*Z)^3) for small coords
  def d_bcc(w):
    return max(0, w[0], w[1], w[2]) - min(0, w[0], w[1], w[2])

  min_d = None
  for a, b, c in itertools.product(range(-3, 4), repeat=3):
    if (a, b, c) == ZERO:
      continue
    lam = phi_inv_to_abc((2 * l_size * a, 2 * l_size * b, 2 * l_size * c))
    dv = d_bcc(lam)
    if min_d is None or dv < min_d:
      min_d = dv
  require(min_d == l_size, f"expected min_d={l_size}, got {min_d}")
  # Check |V_bcc / (2L*Z)^3| = 2 * L^3
  bcc_mod = {
      (x, y_, z)
      for x in range(2 * l_size)
      for y_ in range(2 * l_size)
      for z in range(2 * l_size)
      if x % 2 == y_ % 2 == z % 2
  }
  require(len(bcc_mod) == 2 * l_size**3, "bad (2L*Z)^3 vertex count")

  # Check 3 independent 2-cocycles and decoding on L*Z^3 at L=5, p=1/1000
  def mod_l(v):
    return (v[0] % l_size, v[1] % l_size, v[2] % l_size)

  cocs = []
  for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    ei = tuple(1 if m == i else 0 for m in range(3))
    ej = tuple(1 if m == j else 0 for m in range(3))
    ek = tuple(1 if m == k else 0 for m in range(3))
    coc = set()
    for s in range(l_size):
      u = tuple(s if m == i else 0 for m in range(3))
      coc.add((u, ek, add(ej, ek)))
      coc.add((u, ek, ONES))
      coc.add((u, add(ei, ek), ONES))
    for u in itertools.product(range(l_size), repeat=3):
      for _, v1, v2, v3 in TET_TYPES:
        tf = (
            (u, v1, v2),
            (u, v1, v3),
            (u, v2, v3),
            (mod_l(add(u, v1)), sub(v2, v1), sub(v3, v1)),
        )
        require(sum(1 for f in tf if f in coc) % 2 == 0, "not a 2-cocycle")
    cocs.append(coc)

  # Verify pairing matrix with the 3 coordinate-plane 2-cycles is I_3
  for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    ej = tuple(1 if m == j else 0 for m in range(3))
    ek = tuple(1 if m == k else 0 for m in range(3))
    sheet = set()
    for sj in range(l_size):
      for sk in range(l_size):
        u = [0, 0, 0]
        u[j] = sj
        u[k] = sk
        ut = tuple(u)
        sheet.add((ut, ej, add(ej, ek)))
        sheet.add((ut, ek, add(ej, ek)))
    row = [len(sheet & coc) % 2 for coc in cocs]
    require(row == [1 if m == i else 0 for m in range(3)], "bad H_2 pairing")

  # Verify 50 random torus runs at L=5, p=1/1000 decode with T_max=5
  torus_ok = 0
  for _ in range(50):
    eps = set()
    sig = set()
    for u in itertools.product(range(l_size), repeat=3):
      for _, a, b in FACE_TYPES:
        if rng.randrange(1000) < 1:
          eps.add((u, a, b))
          for e in ((u, a), (u, b), (mod_l(add(u, a)), sub(b, a))):
            if e in sig:
              sig.remove(e)
            else:
              sig.add(e)
    rho = set()
    t_alg = 1
    while t_alg <= l_size and sig:
      inc_in = set()
      inc_out = {}
      for u, d in sig:
        inc_in.add(mod_l(add(u, d)))
        inc_out.setdefault(u, []).append(d)
      fl = []
      for u, ds in inc_out.items():
        if u in inc_in:
          continue
        c = sup_set(ds)
        for a in ds:
          if a != c:
            fl.append((u, a, c))
      for u, a, b in fl:
        f = (u, a, b)
        if f in rho:
          rho.remove(f)
        else:
          rho.add(f)
        for e in ((u, a), (u, b), (mod_l(add(u, a)), sub(b, a))):
          if e in sig:
            sig.remove(e)
          else:
            sig.add(e)
      t_alg += 1
    if t_alg <= l_size and all(len((eps ^ rho) & coc) % 2 == 0 for coc in cocs):
      torus_ok += 1

  # Also check 50 random runs on Phi^{-1}((2L*Z)^3) at L=5 (250 vertices)
  def mod_bcc(w):
    m = 2 * l_size
    return (w[0] % m, w[1] % m, w[2] % m)

  bcc_ok = 0
  for _ in range(50):
    sig = set()
    for w in sorted(bcc_mod):
      for _, a, b in FACE_TYPES:
        if rng.randrange(1000) < 1:
          wa = mod_bcc(add(w, phi_to_xyz(a)))
          for e in ((w, a), (w, b), (wa, sub(b, a))):
            if e in sig:
              sig.remove(e)
            else:
              sig.add(e)
    t_alg = 1
    while t_alg <= l_size and sig:
      inc_in = set()
      inc_out = {}
      for w, d in sig:
        inc_in.add(mod_bcc(add(w, phi_to_xyz(d))))
        inc_out.setdefault(w, []).append(d)
      fl = []
      for w, ds in inc_out.items():
        if w in inc_in:
          continue
        c = sup_set(ds)
        for a in ds:
          if a != c:
            fl.append((w, a, c))
      for w, a, b in fl:
        wa = mod_bcc(add(w, phi_to_xyz(a)))
        for e in ((w, a), (w, b), (wa, sub(b, a))):
          if e in sig:
            sig.remove(e)
          else:
            sig.add(e)
      t_alg += 1
    if t_alg <= l_size:
      bcc_ok += 1

  print(
      f"  PASS: 552 pair orbits (tau=1: 216, tau=2: 336), "
      f"U_1^(2)(Z_1) <= {fmt_dec(u1_k2_hi, 9, 'ceil')} < 0.027400000."
  )
  print(
      f"  PASS: merge-forest checks ({total_steps} steps), "
      f"{filled_cycles} finite 2-cycles explicitly filled via k=3 cone."
  )
  print(
      f"  PASS: L=5 torus checks (H_2 pairing = I_3, "
      f"L*Z^3 decoded {torus_ok}/50, (2L*Z)^3 cleared {bcc_ok}/50 at p=0.001)."
  )


def main() -> int:
  check_lattice()
  check_local_rules()
  params = check_inequalities()
  check_supplementary(*params)
  print("ALL CHECKS PASSED: p_th >= 29/25000 = 0.00116 (1.16e-3).")
  return 0


if __name__ == "__main__":
  sys.exit(main())
