"""Exact deterministic verifier for the zero-temperature 2D KLS proof."""

import sys
import math
from fractions import Fraction
from collections import deque, Counter
from itertools import combinations


def check(cond, msg):
  if not cond:
    sys.stderr.write(f"FAIL: {msg}\n")
    raise SystemExit(1)


def a_min(c, lx):
  v = c + 2 - lx
  return v if v > 0 else 0


def b_max(c):
  return c if c < 2 else 2


def v_min(c, lx):
  return 1 if c == lx else 0


def v_max(c):
  return 1 if c >= 1 else 0


def rc_cost(counts, lx, y, s):
  ly = len(counts)
  cf = counts[y]
  ct = counts[(y + s) % ly]
  if cf == 0 or ct == lx:
    return 99
  cp = counts[(y - s) % ly]
  cn = counts[(y + 2 * s) % ly]
  val = a_min(cf, lx) + v_min(cp, lx) - b_max(ct) - v_max(cn)
  return val if val > 0 else 0


def in_gseed(counts, lx):
  ly = len(counts)
  for i in range(ly):
    s = 0
    for r in range(1, ly + 1):
      v = counts[(i + r - 1) % ly]
      if v == 0 or v == lx:
        break
      s += v
      if r >= 3 and s >= lx - 1 and r * lx - s >= lx - 1:
        return True
  return False


def is_thick(counts, lx):
  ly = len(counts)
  for x in counts:
    if x != 0 and x != lx:
      return False
  for y in range(ly):
    if counts[y] != counts[(y - 1) % ly] and counts[y] != counts[(y + 1) % ly]:
      return False
  return True


def is_reduced(counts, lx):
  ly = len(counts)
  for y in range(ly):
    v = counts[y]
    if 0 < v < lx:
      ym = counts[(y - 1) % ly]
      yp = counts[(y + 1) % ly]
      if 0 < yp < lx:
        return False
      ym2 = counts[(y - 2) % ly]
      yp2 = counts[(y + 2) % ly]
      if ym == 0 and yp == 0:
        if v != lx - 1 or ym2 != 0 or yp2 != 0:
          return False
      elif ym == lx and yp == lx:
        if v != 1 or ym2 != lx or yp2 != lx:
          return False
      else:
        s = 1 if (ym == 0 and yp == lx) else -1
        l2 = counts[(y - 2 * s) % ly]
        r2 = counts[(y + 2 * s) % ly]
        l3 = counts[(y - 3 * s) % ly]
        r3 = counts[(y + 3 * s) % ly]
        if v <= lx - 2 and 0 < l2 < lx:
          return False
        if v >= 2 and 0 < r2 < lx:
          return False
        if v == 1 and l2 == lx and 2 <= l3 <= lx - 1:
          return False
        if v == lx - 1 and r2 == 0 and 1 <= r3 <= lx - 2:
          return False
        if 2 <= v <= lx - 2:
          if l2 == 0 and r2 == lx:
            pass
          elif v == 2 and l2 == lx and r2 == lx and l3 == lx:
            pass
          elif v == lx - 2 and l2 == 0 and r2 == 0 and r3 == 0:
            pass
          else:
            return False
  return True


def tarjan_scc(n, adj):
  index = [-1] * n
  low = [0] * n
  onst = bytearray(n)
  st = []
  cid = [-1] * n
  comps = []
  cur = 0
  for s in range(n):
    if index[s] != -1:
      continue
    call = [(s, 0)]
    index[s] = low[s] = cur
    cur += 1
    st.append(s)
    onst[s] = 1
    while call:
      u, ei = call[-1]
      au = adj[u]
      if ei < len(au):
        call[-1] = (u, ei + 1)
        v = au[ei]
        if index[v] == -1:
          index[v] = low[v] = cur
          cur += 1
          st.append(v)
          onst[v] = 1
          call.append((v, 0))
        elif onst[v] and index[v] < low[u]:
          low[u] = index[v]
      else:
        if low[u] == index[u]:
          comp = []
          while True:
            w = st.pop()
            onst[w] = 0
            cid[w] = len(comps)
            comp.append(w)
            if w == u:
              break
          comps.append(comp)
        call.pop()
        if call and low[u] < low[call[-1][0]]:
          low[call[-1][0]] = low[u]
  return cid, comps


def d_neigh_44(st, x, y, ey):
  r = st[y]
  tot = ((r >> ((x - 1) & 3)) & 1) + ((r >> ((x + 1) & 3)) & 1)
  for ny in ((y - 1) & 3, (y + 1) & 3):
    if ny != ey:
      tot += (st[ny] >> x) & 1
  return tot


def ham_44(st):
  pairs = 0
  for y in range(4):
    r = st[y]
    r2 = st[(y + 1) & 3]
    for x in range(4):
      if (r >> x) & 1:
        if (r >> ((x + 1) & 3)) & 1:
          pairs += 1
        if (r2 >> x) & 1:
          pairs += 1
  return -4 * pairs


def spin_ham_44(st):
  tot = 0
  for y in range(4):
    r = st[y]
    r2 = st[(y + 1) & 3]
    for x in range(4):
      s = 2 * ((r >> x) & 1) - 1
      sx = 2 * ((r >> ((x + 1) & 3)) & 1) - 1
      sy = 2 * ((r2 >> x) & 1) - 1
      tot += s * sx + s * sy
  return -tot - 32


def nbrs_44(st):
  res = []
  for y in range(4):
    r = st[y]
    for x in range(4):
      xp = (x + 1) & 3
      if ((r >> x) & 1) and not ((r >> xp) & 1):
        ns = list(st)
        ns[y] = r ^ (1 << x) ^ (1 << xp)
        res.append((tuple(ns), 0, "h+"))
    yp = (y + 1) & 3
    r2 = st[yp]
    for x in range(4):
      bx = (r >> x) & 1
      by = (r2 >> x) & 1
      if bx != by:
        if bx:
          diff = d_neigh_44(st, x, y, yp) - d_neigh_44(st, x, yp, y)
        else:
          diff = d_neigh_44(st, x, yp, y) - d_neigh_44(st, x, y, yp)
        k = diff if diff > 0 else 0
        ns = list(st)
        ns[y] ^= 1 << x
        ns[yp] ^= 1 << x
        res.append((tuple(ns), k, "v"))
  return res


def cp_44(st):
  return tuple(
      (((r ^ 15) & 1) << 3)
      | (((r ^ 15) & 2) << 1)
      | (((r ^ 15) & 4) >> 1)
      | (((r ^ 15) & 8) >> 3)
      for r in st
  )


def canon_44(state):
  best = state
  for cp in (False, True):
    s = cp_44(state) if cp else state
    for yf in (False, True):
      sy = s[::-1] if yf else s
      for dy in range(4):
        syd = sy[dy:] + sy[:dy]
        for dx in range(4):
          cand = tuple(((r >> dx) | ((r << (4 - dx)) & 15)) for r in syd)
          if cand < best:
            best = cand
  return best


def check_1_costs_and_44_hamiltonian():
  # Verify a_min, b_max, v_min, v_max on all rows for Lx in 4..8.
  for lx in range(4, 9):
    for c in range(lx + 1):
      rows = []
      for comb in combinations(range(lx), c):
        m = 0
        for p in comb:
          m |= 1 << p
        rows.append(m)
      if c >= 1:
        mn = min(
            ((r >> ((x - 1) % lx)) & 1) + ((r >> ((x + 1) % lx)) & 1)
            for r in rows
            for x in range(lx)
            if (r >> x) & 1
        )
        check(mn == a_min(c, lx), f"a_min mismatch lx={lx} c={c}")
      if c <= lx - 1:
        mx = max(
            ((r >> ((x - 1) % lx)) & 1) + ((r >> ((x + 1) % lx)) & 1)
            for r in rows
            for x in range(lx)
            if not ((r >> x) & 1)
        )
        check(mx == b_max(c), f"b_max mismatch lx={lx} c={c}")
      check(
          min((r & 1) for r in rows) == v_min(c, lx),
          f"v_min mismatch lx={lx} c={c}",
      )
      check(
          max((r & 1) for r in rows) == v_max(c), f"v_max mismatch lx={lx} c={c}"
      )

  # Enumerate all 12870 states of 4x4.
  states = []
  for comb in combinations(range(16), 8):
    rows = [0, 0, 0, 0]
    for p in comb:
      rows[p >> 2] |= 1 << (p & 3)
    states.append(tuple(rows))
  check(len(states) == 12870, "4x4 state count")

  h_min = 999
  gs = []
  phi2_sum = 0
  # Verify H_4, spin identity, ground states, phi_4, and dH = 4*(da - db).
  s_idx = {st: i for i, st in enumerate(states)}
  for st in states:
    h = ham_44(st)
    check(h == spin_ham_44(st), f"spin ham mismatch {st}")
    if h < h_min:
      h_min = h
      gs = [st]
    elif h == h_min:
      gs.append(st)
    # e^{2*pi*i*y/4} = i^y: real part = S_0 - S_2, imag part = S_1 - S_3
    rs = [2 * r.bit_count() - 4 for r in st]
    re = rs[0] - rs[2]
    im = rs[1] - rs[3]
    phi2_sum += re * re + im * im
    for ns, k, kind in nbrs_44(st):
      if kind == "v":
        dh = ham_44(ns) - h
        check(dh % 4 == 0, "dh mod 4")
        check(max(0, dh // 4) == k, f"cost mismatch {st} -> {ns}")
    # Check CP symmetry preserves transitions and costs.
    cst = cp_44(st)
    c_out = sorted((ns, k) for ns, k, _ in nbrs_44(cst))
    s_out = sorted((cp_44(ns), k) for ns, k, _ in nbrs_44(st))
    check(c_out == s_out, f"CP symmetry failed at {st}")

  check(h_min == -48 and len(gs) == 8, f"4x4 ground states {h_min} {len(gs)}")
  h_strips = {tuple((15, 15, 0, 0)[(y - d) & 3] for y in range(4)) for d in range(4)}
  v_strips = {tuple([((3 << d) | (3 >> (4 - d))) & 15] * 4) for d in range(4)}
  check(set(gs) == h_strips | v_strips, "4x4 ground state set")
  chi0 = Fraction(phi2_sum, 16 * len(states))
  check(chi0 == Fraction(16, 15), f"chi0={chi0}")

  # Check 4-row quotient cost matches exact microscopic minimum on all 4x4 edges.
  by_rc = {}
  for st in states:
    rc = tuple(r.bit_count() for r in st)
    by_rc.setdefault(rc, []).append(st)
  check(len(by_rc) == 85, f"4x4 rc count {len(by_rc)}")
  for rc, fib in by_rc.items():
    for y in range(4):
      for s in (-1, 1):
        pred = rc_cost(rc, 4, y, s)
        if pred == 99:
          continue
        tgt = list(rc)
        tgt[y] -= 1
        tgt[(y + s) & 3] += 1
        tgt = tuple(tgt)
        best = 99
        for st in fib:
          for ns, k, kind in nbrs_44(st):
            if kind == "v" and tuple(r.bit_count() for r in ns) == tgt:
              if k < best:
                best = k
        check(best == pred, f"rc_cost mismatch {rc} y={y} s={s}: {best} vs {pred}")

  print(
      f"CHECK 1 PASS: a_min/b_max/v_min/v_max (Lx=4..8), 4x4 n=12870, "
      f"H_min={h_min} (8 single strips), chi_perp(0;4)={chi0}, CP and 4-row "
      f"quotient costs exact (85 fibers)."
  )
  return states, s_idx, h_strips, v_strips


def check_2_tasep_diameter():
  def pack_to_canonical(mask, lx, c):
    # Freeze an empty site, pack contiguous, shift to {0..c-1}.
    if c == 0 or c == lx:
      return 0
    steps = 0
    cur = mask
    # Find an empty site e.
    e = next(x for x in range(lx) if not ((cur >> x) & 1))
    # Particle offsets modulo lx relative to e in (1..lx-1), move forward to (lx-c..lx-1).
    while True:
      pos = sorted((x - e) % lx for x in range(lx) if (cur >> x) & 1)
      if pos == list(range(lx - c, lx)):
        break
      moved = False
      for d in reversed(pos):
        if d < lx - 1:
          x = (e + d) % lx
          xp = (x + 1) % lx
          if not ((cur >> xp) & 1):
            cur ^= (1 << x) ^ (1 << xp)
            steps += 1
            moved = True
            break
      check(moved, "pack stuck")
    # Block currently starts at s = (e + lx - c) % lx; shift forward by (lx - s) % lx.
    s = (e + lx - c) % lx
    shift = (lx - s) % lx
    for _ in range(shift):
      for k in range(c - 1, -1, -1):
        x = (s + k) % lx
        xp = (x + 1) % lx
        check(((cur >> x) & 1) and not ((cur >> xp) & 1), "shift step invalid")
        cur ^= (1 << x) ^ (1 << xp)
        steps += 1
      s = (s + 1) % lx
    check(cur == (1 << c) - 1, "pack did not reach canonical block")
    check(steps <= c * (lx - 1 - c) + c * (lx - 1), "pack step bound")
    return steps

  def unpack_from_canonical(target, lx, c):
    if c == 0 or c == lx:
      return 0
    tpos = [x for x in range(lx) if (target >> x) & 1]
    cur = (1 << c) - 1
    steps = 0
    for k in range(c - 1, -1, -1):
      for x in range(k, tpos[k]):
        xp = (x + 1) % lx
        check(((cur >> x) & 1) and not ((cur >> xp) & 1), "unpack step invalid")
        cur ^= (1 << x) ^ (1 << xp)
        steps += 1
    check(cur == target, "unpack did not reach target")
    check(steps <= c * (lx - c), "unpack step bound")
    return steps

  total_pairs = 0
  for lx in range(4, 9):
    for c in range(lx + 1):
      rows = []
      for comb in combinations(range(lx), c):
        m = 0
        for p in comb:
          m |= 1 << p
        rows.append(m)
      p_steps = [pack_to_canonical(r, lx, c) for r in rows]
      u_steps = [unpack_from_canonical(r, lx, c) for r in rows]
      bound = 3 * c * lx - 2 * c * c - 2 * c if 1 <= c <= lx - 1 else 0
      check(bound <= 2 * lx * lx, "bound <= 2*lx^2")
      mx = max(p_steps) + max(u_steps)
      check(mx <= bound, f"tasep bound lx={lx} c={c}: {mx} > {bound}")
      total_pairs += len(rows) * len(rows)
  print(
      f"CHECK 2 PASS: 1D TASEP explicit pack-shift-unpack verified for Lx=4..8 "
      f"({total_pairs} ordered fiber pairs), all <= 3cLx - 2c^2 - 2c <= 2Lx^2."
  )


def check_3_symbols_and_44_micro(states, s_idx, h_strips, v_strips):
  # 5-symbol table (using Lx=6 representative: 0->0, 1->1, M->3, H->5, F->6).
  rep = {"0": 0, "1": 1, "M": 3, "H": 5, "F": 6}
  syms = ["0", "1", "M", "H", "F"]
  counts = Counter()
  for cp in syms:
    for cf in syms:
      for ct in syms:
        for cn in syms:
          ec = rc_cost((rep[cp], rep[cf], rep[ct], rep[cn]), 6, 1, 1)
          if ec <= 3:
            counts[ec] += 1
          # Confirm Lx-independence across all M in [2, Lx-2] for Lx in 4..8.
          if cf != "0" and ct != "F":
            for lx in (4, 5, 6, 7, 8):
              m_vals = range(2, lx - 1)
              vals = lambda s: (
                  (0,)
                  if s == "0"
                  else (1,)
                  if s == "1"
                  else (lx - 1,)
                  if s == "H"
                  else (lx,)
                  if s == "F"
                  else m_vals
              )
              for vp in vals(cp):
                for vf in vals(cf):
                  for vt in vals(ct):
                    for vn in vals(cn):
                      ec2 = rc_cost((vp, vf, vt, vn), lx, 1, 1)
                      check(ec2 == ec, f"symbol independence failed lx={lx}")
  check(
      dict(sorted(counts.items())) == {0: 352, 1: 37, 2: 10, 3: 1},
      f"symbol cost counts {counts}",
  )

  # Full 4x4 microscopic cost-0 Tarjan SCC.
  n = len(states)
  adj0 = [[] for _ in range(n)]
  for i, st in enumerate(states):
    for ns, k, _ in nbrs_44(st):
      if k == 0:
        adj0[i].append(s_idx[ns])
  cid, comps = tarjan_scc(n, adj0)
  is_sink = [True] * len(comps)
  for u in range(n):
    cu = cid[u]
    if is_sink[cu]:
      for v in adj0[u]:
        if cid[v] != cu:
          is_sink[cu] = False
          break
  sinks = [comps[c] for c in range(len(comps)) if is_sink[c]]
  alts = {(0, 15, 0, 15), (15, 0, 15, 0)}
  check(len(sinks) == 6 and all(len(c) == 1 for c in sinks), "4x4 sink SCCs")
  sink_states = {states[c[0]] for c in sinks}
  check(sink_states == h_strips | alts, "4x4 sink set")

  # Check finite-E thresholds on 4x4: forward jumps have dH <= 12, backward preserve fiber with dH >= -12.
  max_fwd_dh = -99
  min_bwd_dh = 99
  bwd_eq_m12 = 0
  for st in states:
    h = ham_44(st)
    rc = tuple(r.bit_count() for r in st)
    for y in range(4):
      r = st[y]
      for x in range(4):
        xp = (x + 1) & 3
        if ((r >> x) & 1) and not ((r >> xp) & 1):
          ns = list(st)
          ns[y] = r ^ (1 << x) ^ (1 << xp)
          dh = ham_44(tuple(ns)) - h
          if dh > max_fwd_dh:
            max_fwd_dh = dh
        elif not ((r >> x) & 1) and ((r >> xp) & 1):
          ns = list(st)
          ns[y] = r ^ (1 << x) ^ (1 << xp)
          nt = tuple(ns)
          check(tuple(rr.bit_count() for rr in nt) == rc, "bwd leaves fiber")
          dh = ham_44(nt) - h
          if dh < min_bwd_dh:
            min_bwd_dh = dh
          if dh == -12:
            bwd_eq_m12 += 1
  check(
      max_fwd_dh == 12 and min_bwd_dh == -12 and bwd_eq_m12 > 0,
      f"finite E dH extremes {max_fwd_dh} {min_bwd_dh} {bwd_eq_m12}",
  )
  # Check vertical strips: every forward/backward jump has dH = +12, no vertical jumps.
  for vs in v_strips:
    h = ham_44(vs)
    for y in range(4):
      check(vs[y] == vs[(y + 1) & 3], "vstrip vertical jump")
      r = vs[y]
      for x in range(4):
        xp = (x + 1) & 3
        if ((r >> x) & 1) != ((r >> xp) & 1):
          ns = list(vs)
          ns[y] = r ^ (1 << x) ^ (1 << xp)
          check(ham_44(tuple(ns)) - h == 12, "vstrip dH != 12")
  print(
      f"CHECK 3 PASS: 5-symbol rules {dict(sorted(counts.items()))} (Lx=4..8 "
      f"independent); full 4x4 cost-0 graph has 6 singleton sink SCCs "
      f"(4 thick + 2 alt); max fwd dH=12, min bwd dH=-12 ({bwd_eq_m12} edges "
      f"at -12); 4 vertical strips have all horizontal dH=12 and 0 vertical edges."
  )


def do_move(cur, lx, y_from, s):
  ly = len(cur)
  check(rc_cost(cur, lx, y_from, s) == 0, f"non-zero cost move {cur} {y_from} {s}")
  cur[y_from] -= 1
  cur[(y_from + s) % ly] += 1


def arc_adjust_endpoint(cur, lx, arc, target_u):
  # arc = [u, v, ..., w] contiguous cyclic arc, all in [1, lx-1], len >= 3.
  # Move particles along arc to set cur[arc[0]] == target_u keeping rest in [1, lx-1].
  ly = len(cur)
  r = len(arc)
  step_dir = 1 if (arc[1] - arc[0]) % ly == 1 else -1
  moves = 0
  while cur[arc[0]] < target_u:
    j = next(i for i in range(1, r) if cur[arc[i]] >= 2)
    for k in range(j, 0, -1):
      do_move(cur, lx, arc[k], -step_dir)
      moves += 1
  while cur[arc[0]] > target_u:
    j = next(i for i in range(1, r) if cur[arc[i]] <= lx - 2)
    for k in range(j - 1, -1, -1):
      do_move(cur, lx, arc[k], step_dir)
      moves += 1
  return moves


def expand_seed(start, lx):
  cur = list(start)
  ly = len(cur)
  # Find seed arc.
  arc = None
  for i in range(ly):
    s = 0
    for r in range(1, ly + 1):
      y = (i + r - 1) % ly
      if cur[y] == 0 or cur[y] == lx:
        break
      s += cur[y]
      if r >= 3 and s >= lx - 1 and r * lx - s >= lx - 1:
        arc = [(i + k) % ly for k in range(r)]
        break
    if arc is not None:
      break
  check(arc is not None, f"not a seed {start}")
  moves = 0
  while len(arc) < ly:
    u = (arc[0] - 1) % ly
    if 1 <= cur[u] <= lx - 1:
      arc = [u] + arc
    elif cur[u] == 0:
      if cur[arc[0]] == 1:
        moves += arc_adjust_endpoint(cur, lx, arc, 2)
      elif cur[arc[0]] == lx - 1:
        moves += arc_adjust_endpoint(cur, lx, arc, lx - 2)
      do_move(cur, lx, arc[0], -1)
      moves += 1
      arc = [u] + arc
    else:
      if cur[arc[0]] == 1:
        moves += arc_adjust_endpoint(cur, lx, arc, 2)
      elif cur[arc[0]] == lx - 1:
        moves += arc_adjust_endpoint(cur, lx, arc, lx - 2)
      do_move(cur, lx, u, 1)
      moves += 1
      arc = [u] + arc
  check(all(1 <= v <= lx - 1 for v in cur), "expand failed")
  check(moves <= ly * ly, f"expand moves {moves} > {ly * ly}")
  return cur, moves


def triple_peel(start_interior, target, lx):
  cur = list(start_interior)
  ly = len(cur)
  moves = 0
  # Find U_3 with lx <= S(U_3) <= 2*lx.
  a = next(
      y
      for y in range(ly)
      if lx <= target[y] + target[(y + 1) % ly] + target[(y + 2) % ly] <= 2 * lx
  )
  # Find U_2 in {{a, a+1}, {a+1, a+2}} with 2 <= S(U_2) <= 2*lx - 2.
  p1 = target[a] + target[(a + 1) % ly]
  if 2 <= p1 <= 2 * lx - 2:
    u3_u, u3_v, u3_w = (a + 2) % ly, (a + 1) % ly, a
  else:
    u3_u, u3_v, u3_w = a, (a + 1) % ly, (a + 2) % ly
  s2 = target[u3_v] + target[u3_w]
  check(2 <= s2 <= 2 * lx - 2, "U_2 bound")
  # Arc starting at a+3 going +1 around to a+2 (length ly).
  arc = [(a + 3 + k) % ly for k in range(ly)]
  while len(arc) > 3:
    u = arc[0]
    v = arc[1]
    cu = target[u]
    if 1 <= cu <= lx - 1:
      moves += arc_adjust_endpoint(cur, lx, arc, cu)
      arc = arc[1:]
    elif cu == 0:
      moves += arc_adjust_endpoint(cur, lx, arc, 1)
      if cur[v] == lx - 1:
        moves += arc_adjust_endpoint(cur, lx, arc[1:], lx - 2)
      do_move(cur, lx, u, 1)
      moves += 1
      arc = arc[1:]
    else:
      moves += arc_adjust_endpoint(cur, lx, arc, lx - 1)
      if cur[v] == 1:
        moves += arc_adjust_endpoint(cur, lx, arc[1:], 2)
      do_move(cur, lx, v, -1)
      moves += 1
      arc = arc[1:]
  # Now arc is [a, a+1, a+2]. Orient as [u3_u, u3_v, u3_w].
  tri = [u3_u, u3_v, u3_w]
  sd = 1 if (u3_v - u3_u) % ly == 1 else -1
  cu = target[u3_u]

  def set_tri(tu, tv, tw):
    nonlocal moves
    moves += arc_adjust_endpoint(cur, lx, tri, tu)
    while cur[u3_v] < tv:
      do_move(cur, lx, u3_w, -sd)
      moves += 1
    while cur[u3_v] > tv:
      do_move(cur, lx, u3_v, sd)
      moves += 1
    check(cur[u3_w] == tw, "set_tri mismatch")

  if s2 == lx:
    if 1 <= cu <= lx - 1:
      set_tri(cu, 2, lx - 2)
    elif cu == 0:
      set_tri(1, 1, lx - 2)
      do_move(cur, lx, u3_u, sd)
      moves += 1
    else:
      set_tri(lx - 1, 3, lx - 2)
      do_move(cur, lx, u3_v, -sd)
      moves += 1
  else:
    if 1 <= cu <= lx - 1:
      va = min(lx - 1, max(1, s2 - 1))
      set_tri(cu, va, s2 - va)
    elif cu == 0:
      va = min(lx - 2, max(1, s2 - 2))
      set_tri(1, va, s2 - 1 - va)
      do_move(cur, lx, u3_u, sd)
      moves += 1
    else:
      va = min(lx - 1, max(2, s2))
      set_tri(lx - 1, va, s2 + 1 - va)
      do_move(cur, lx, u3_v, -sd)
      moves += 1

  # Final pair adjustment.
  while cur[u3_v] < target[u3_v]:
    do_move(cur, lx, u3_w, -sd)
    moves += 1
  while cur[u3_v] > target[u3_v]:
    do_move(cur, lx, u3_v, sd)
    moves += 1
  check(tuple(cur) == tuple(target), f"triple_peel mismatch {cur} vs {target}")
  check(moves <= 2 * lx * ly * ly - ly * ly, f"peel moves {moves}")
  return moves


def gen_rc(lx, ly):
  states = []

  def rec(i, rem, cur):
    if i == ly:
      if rem == 0:
        states.append(tuple(cur))
      return
    lo = max(0, rem - lx * (ly - 1 - i))
    hi = min(lx, rem)
    for v in range(lo, hi + 1):
      cur.append(v)
      rec(i + 1, rem - v, cur)
      cur.pop()

  rec(0, lx * ly // 2, [])
  return states


def check_4_giant_sea():
  tested = 0
  max_ratio_num = 0
  max_ratio_den = 1
  for lx, ly, seed in [
      (4, 4, [1, 1, 2, 4]),
      (5, 4, [1, 1, 3, 5]),
      (6, 4, [1, 3, 2, 6]),
      (6, 6, [1, 3, 1, 6, 6, 1]),
  ]:
    check(len(seed) == ly and sum(seed) == lx * ly // 2, f"seed ({lx},{ly})")
    interior, em = expand_seed(seed, lx)
    for tgt in gen_rc(lx, ly):
      pm = triple_peel(interior, tgt, lx)
      tot = em + pm
      check(tot <= 2 * lx * ly * ly, f"tot > 2 Lx Ly^2 at {lx},{ly}")
      if tot * max_ratio_den > max_ratio_num * (lx * ly * ly):
        max_ratio_num = tot
        max_ratio_den = lx * ly * ly
      tested += 1

  # Also test ALL balanced row-constant states + skewed Lx=Ly targets for L=8,10,12, plus odd Lx=7, Ly=6 samples.
  rc_tested = 0
  for l in (8, 10, 12):
    seed = [1, 1, l - 3] + [l] * (l // 2 - 1) + [1] + [0] * (l // 2 - 3)
    interior, em = expand_seed(seed, l)
    for comb in combinations(range(l), l // 2):
      tgt = [0] * l
      for y in comb:
        tgt[y] = l
      pm = triple_peel(interior, tgt, l)
      tot = em + pm
      check(tot <= 2 * l**3, f"rowconst peel L={l}")
      if tot * max_ratio_den > max_ratio_num * (l**3):
        max_ratio_num = tot
        max_ratio_den = l**3
      rc_tested += 1
    # Test extremal s2 = l targets and nearly-empty/full seeds.
    seed2 = [l - 2, 1, l - 2] + [l] * (l // 2 - 2) + [3] + [0] * (l // 2 - 2)
    int2, em2 = expand_seed(seed2, l)
    for extra in [
        [0, l, 0] + [l] * (l // 2 - 1) + [0] * (l // 2 - 2),
        [l // 2] * l,
        [1, l - 1] * (l // 2),
        [2, l - 2] + [0] * (l // 2 - 1) + [l] * (l // 2 - 1),
    ]:
      check(sum(extra) == l * l // 2, "extra sum")
      pm = triple_peel(int2, extra, l)
      tot = em2 + pm
      check(tot <= 2 * l**3, "extra peel")
      if tot * max_ratio_den > max_ratio_num * (l**3):
        max_ratio_num = tot
        max_ratio_den = l**3
      rc_tested += 1
  int76, em76 = expand_seed([1, 4, 1, 7, 7, 1], 7)
  for comb in combinations(range(6), 3):
    tgt = [0] * 6
    for y in comb:
      tgt[y] = 7
    pm = triple_peel(int76, tgt, 7)
    tot = em76 + pm
    check(tot <= 2 * 7 * 36, "rowconst peel (7,6)")
    if tot * max_ratio_den > max_ratio_num * (7 * 36):
      max_ratio_num = tot
      max_ratio_den = 7 * 36
    rc_tested += 1
  print(
      f"CHECK 4 PASS: explicit seed-expansion + triple-peeling verified on "
      f"{tested} exhaustive targets ((4,4),(5,4),(6,4),(6,6)) and {rc_tested} "
      f"L=8,10,12 and (7,6) targets (max moves/(Lx Ly^2) = "
      f"{Fraction(max_ratio_num, max_ratio_den)} <= 2)."
  )


def check_5_sinks_and_tiers():
  # Includes Lx >= Ly (incl. odd Lx=5) plus extra Lx < Ly quotient cross-checks (4,6),(4,8).
  expected = {
      (4, 4): (85, 4, 0, 0, 0, 18, 2, 16, 63),
      (5, 4): (146, 4, 0, 0, 0, 18, 2, 16, 124),
      (6, 4): (231, 4, 0, 0, 0, 18, 2, 16, 209),
      (4, 6): (1751, 6, 12, 12, 0, 56, 20, 36, 1677),
      (6, 6): (9331, 6, 12, 12, 0, 68, 32, 36, 9245),
      (4, 8): (38165, 12, 32, 16, 16, 338, 194, 144, 37783),
  }
  for (lx, ly), exp in expected.items():
    states = gen_rc(lx, ly)
    idx = {s: i for i, s in enumerate(states)}
    n = len(states)
    adj0 = [[] for _ in range(n)]
    adj1 = [[] for _ in range(n)]
    adj2 = [[] for _ in range(n)]
    adj3 = [[] for _ in range(n)]
    for i, u in enumerate(states):
      for y in range(ly):
        for s in (-1, 1):
          ec = rc_cost(u, lx, y, s)
          if ec <= 3:
            v = list(u)
            v[y] -= 1
            v[(y + s) % ly] += 1
            j = idx[tuple(v)]
            if ec == 0:
              adj0[i].append(j)
            elif ec == 1:
              adj1[i].append(j)
            elif ec == 2:
              adj2[i].append(j)
            else:
              adj3[i].append(j)
    cid, comps = tarjan_scc(n, adj0)
    is_sink = [True] * len(comps)
    for u in range(n):
      cu = cid[u]
      if is_sink[cu]:
        for v in adj0[u]:
          if cid[v] != cu:
            is_sink[cu] = False
            break
    sink_nodes = {u for c in range(len(comps)) if is_sink[c] for u in comps[c]}
    # Check reduced characterization (fp=0, fn=0).
    for i, u in enumerate(states):
      if is_reduced(u, lx):
        check(i in sink_nodes, f"reduced fp ({lx},{ly}) {u}")
    for c, comp in enumerate(comps):
      if is_sink[c]:
        check(
            any(is_reduced(states[u], lx) for u in comp),
            f"reduced fn ({lx},{ly}) {states[comp[0]]}",
        )
        # Check Ly=4: only 6 row-constant singletons.
        if ly == 4:
          check(
              len(comp) == 1 and all(x in (0, lx) for x in states[comp[0]]),
              f"Ly=4 non-rowconst sink {states[comp[0]]}",
          )
        # Check size is 2^a * 3^b.
        sz = len(comp)
        while sz % 2 == 0:
          sz //= 2
        while sz % 3 == 0:
          sz //= 3
        check(sz == 1, f"sink size not 2^a 3^b: {len(comp)}")

    t_set = {i for i, u in enumerate(states) if is_thick(u, lx)}
    b1_all = set()
    b1_3 = set()
    s0_adj_nodes = set()
    s0_adj_cids = set()
    for zi in t_set:
      z = states[zi]
      y0 = next(y for y in range(ly) if z[y] != z[(y - 1) % ly])
      runs = []
      cy = y0
      while True:
        ch = z[cy]
        run = []
        while z[cy] == ch:
          run.append(cy)
          cy = (cy + 1) % ly
        runs.append((ch, run))
        if cy == y0:
          break
      bz = {zi}
      for ir in range(len(runs)):
        c1, r1 = runs[ir]
        c2, r2 = runs[(ir + 1) % len(runs)]
        rf, re = (r1, r2) if c1 == lx else (r2, r1)
        for yh in rf:
          for yp in re:
            v = list(z)
            v[yh] -= 1
            v[yp] += 1
            bz.add(idx[tuple(v)])
      check(not (bz & b1_all), "B1_adj overlap")
      b1_all |= bz
      for u in bz:
        for v in adj0[u]:
          check(v in bz, "cost-0 leaves B1_adj")
      sz_set = {u for u in bz if u != zi and u in sink_nodes}
      s0_adj_nodes |= sz_set
      for u in sz_set:
        s0_adj_cids.add(cid[u])
      r3 = set()
      q = deque()
      for v in adj3[zi]:
        check(v in bz, "cost-3 from z leaves B1_adj")
        if v != zi and v not in sz_set and v not in r3:
          r3.add(v)
          q.append(v)
      for u in sz_set:
        for v in adj1[u]:
          check(v in bz, "cost-1 from S0_adj leaves B1_adj")
          if v != zi and v not in sz_set and v not in r3:
            r3.add(v)
            q.append(v)
      while q:
        u = q.popleft()
        for v in adj0[u]:
          if v != zi and v not in sz_set and v not in r3:
            r3.add(v)
            q.append(v)
      b1_3 |= r3

    gseed = {i for i, u in enumerate(states) if in_gseed(u, lx)}
    # Verify every state in gseed reaches all n states in adj0 (incl. extra Lx < Ly checks).
    s0_g = next(iter(gseed))
    fwd_g = {s0_g}
    dq_g = deque([s0_g])
    while dq_g:
      ug = dq_g.popleft()
      for vg in adj0[ug]:
        if vg not in fwd_g:
          fwd_g.add(vg)
          dq_g.append(vg)
    check(len(fwd_g) == n, f"gseed cannot reach all states ({lx},{ly})")
    radj0 = [[] for _ in range(n)]
    for ug in range(n):
      for vg in adj0[ug]:
        radj0[vg].append(ug)
    rev_g = {s0_g}
    dq_g = deque([s0_g])
    while dq_g:
      ug = dq_g.popleft()
      for pg in radj0[ug]:
        if pg not in rev_g:
          rev_g.add(pg)
          dq_g.append(pg)
    check(gseed <= rev_g, f"not all gseed strongly connected ({lx},{ly})")
    # G_2: states reaching G_seed in <= 2 cost-0 vertical moves.
    g2 = set(gseed)
    for _ in range(2):
      nxt = set(g2)
      for i in range(n):
        if i not in nxt and any(v in g2 for v in adj0[i]):
          nxt.add(i)
      g2 = nxt

    s0_2_nodes = set()
    s0_1_nodes = set()
    s0_2_cids = set()
    s0_1_cids = set()
    for ci, comp in enumerate(comps):
      if not is_sink[ci] or comp[0] in t_set or ci in s0_adj_cids:
        continue
      cset = set(comp)
      mc = 99
      for u in comp:
        if any(v not in cset for v in adj1[u]):
          mc = min(mc, 1)
        if any(v not in cset for v in adj2[u]):
          mc = min(mc, 2)
      if mc == 2:
        s0_2_cids.add(ci)
        s0_2_nodes |= cset
        for u in comp:
          check(any(v in g2 for v in adj2[u]), f"s0_2 no cost-2 to G2 ({lx},{ly})")
      else:
        check(mc == 1, f"unexpected mc={mc}")
        s0_1_cids.add(ci)
        s0_1_nodes |= cset

    # Verify every s0_1 sink reaches T U S0_adj U S0_2 U G2 via level-1 paths.
    l1_adj = {ci: set() for ci in s0_1_cids}
    ok_l1 = set()
    for ci in s0_1_cids:
      seen = set()
      q = deque()
      for u in comps[ci]:
        for v in adj1[u]:
          if v not in seen:
            seen.add(v)
            q.append(v)
      while q:
        u = q.popleft()
        if u in g2 or u in t_set or u in s0_adj_nodes or u in s0_2_nodes:
          ok_l1.add(ci)
        elif u in sink_nodes and cid[u] != ci:
          l1_adj[ci].add(cid[u])
        for v in adj0[u]:
          if v not in seen:
            seen.add(v)
            q.append(v)
    changed = True
    while changed:
      changed = False
      for ci in s0_1_cids:
        if ci not in ok_l1 and any(cj in ok_l1 for cj in l1_adj[ci]):
          ok_l1.add(ci)
          changed = True
    check(ok_l1 == s0_1_cids, f"unexpected level-1 trap on ({lx},{ly})")

    dv0 = len(t_set)
    dv2 = len(s0_adj_nodes | s0_2_nodes)
    dv3 = len(s0_1_nodes | b1_3)
    dv4 = n - dv0 - dv2 - dv3
    got = (n, dv0, dv2, len(s0_adj_nodes), len(s0_2_nodes), dv3, len(s0_1_nodes), len(b1_3), dv4)
    check(got == exp, f"tier mismatch ({lx},{ly}): {got} vs {exp}")
    print(
        f"  ({lx},{ly}) n={n}: dv0={dv0}, dv2={dv2} (adj={len(s0_adj_nodes)}, "
        f"s0_2={len(s0_2_nodes)}), dv3={dv3} (s0_1={len(s0_1_nodes)}, "
        f"b1_3={len(b1_3)}), dv4={dv4} OK"
    )

  # Check explicit larger-L examples (local forward cost-0 BFS, capped).
  def verify_sink_scc(seed, lx, exp_sz):
    check(sum(seed) == lx * len(seed) // 2, f"half-filling {seed}")
    check(is_reduced(seed, lx), f"not reduced {seed}")
    seen = {seed}
    q = deque([seed])
    while q:
      u = q.popleft()
      check(len(seen) <= exp_sz, f"escaped cap {exp_sz} for {seed}")
      for y in range(len(u)):
        for s in (-1, 1):
          if rc_cost(u, lx, y, s) == 0:
            v = list(u)
            v[y] -= 1
            v[(y + s) % len(u)] += 1
            tv = tuple(v)
            if tv not in seen:
              seen.add(tv)
              q.append(tv)
    check(len(seen) == exp_sz, f"sink size {len(seen)} != {exp_sz}")
    for x in seen:
      f2 = {x}
      q = deque([x])
      while q:
        u = q.popleft()
        for y in range(len(u)):
          for s in (-1, 1):
            if rc_cost(u, lx, y, s) == 0:
              v = list(u)
              v[y] -= 1
              v[(y + s) % len(u)] += 1
              tv = tuple(v)
              if tv not in f2:
                f2.add(tv)
                q.append(tv)
      check(f2 == seen, "not strongly connected")
    return seen

  # 1. L=12 size-9 oscillator product (two locked 2/(Lx-2) gaps).
  verify_sink_scc((12, 12, 0, 2, 12, 12, 0, 0, 12, 10, 0, 0), 12, 9)
  # 2. L=16 mixed size-6 oscillator product (2-state * 3-state, Lx = Ly = 16).
  verify_sink_scc((16, 16, 2, 0, 16, 16, 1, 0, 16, 16, 16, 13, 0, 0, 0, 0), 16, 6)
  # 3. L=12 Type III S0^(2) size-4 sink with m_C = 2.
  s4 = verify_sink_scc((0, 0, 11, 12, 0, 0, 12, 12, 1, 0, 12, 12), 12, 4)
  for u in s4:
    for y in range(12):
      for s in (-1, 1):
        ec = rc_cost(u, 12, y, s)
        if ec == 1:
          check(False, f"L=12 s4 has cost-1 exit {u}")
  # 4. L=18 level-1 trap: 4 singleton sinks + 4 bridge rc-states = 8.
  k_sinks = {
      (18, 18, 1, 0, 0, 18, 18, 0, 0, 17, 18, 18, 0, 0, 0, 0, 18, 18),
      (18, 18, 0, 0, 1, 18, 18, 0, 0, 17, 18, 18, 0, 0, 0, 0, 18, 18),
      (18, 18, 1, 0, 0, 18, 18, 0, 0, 18, 18, 17, 0, 0, 0, 0, 18, 18),
      (18, 18, 0, 0, 1, 18, 18, 0, 0, 18, 18, 17, 0, 0, 0, 0, 18, 18),
  }
  for ks in k_sinks:
    verify_sink_scc(ks, 18, 1)
  k_hat = set(k_sinks)
  q = deque()
  for u in k_sinks:
    for y in range(18):
      for s in (-1, 1):
        if rc_cost(u, 18, y, s) == 1:
          v = list(u)
          v[y] -= 1
          v[(y + s) % 18] += 1
          tv = tuple(v)
          if tv not in k_hat:
            k_hat.add(tv)
            q.append(tv)
  while q:
    u = q.popleft()
    for y in range(18):
      for s in (-1, 1):
        if rc_cost(u, 18, y, s) == 0:
          v = list(u)
          v[y] -= 1
          v[(y + s) % 18] += 1
          tv = tuple(v)
          if tv not in k_hat:
            k_hat.add(tv)
            q.append(tv)
  check(len(k_hat) == 8, f"L=18 trap |K_hat|={len(k_hat)}")
  # Verify every bridge reaches k_sinks in 1 cost-0 move, and every sink has cost-2 to G_seed in 1 step.
  for br in k_hat - k_sinks:
    ok_br = False
    for y in range(18):
      for s in (-1, 1):
        if rc_cost(br, 18, y, s) == 0:
          v = list(br)
          v[y] -= 1
          v[(y + s) % 18] += 1
          if tuple(v) in k_sinks:
            ok_br = True
    check(ok_br, "L=18 bridge does not reach K in 1 step")
  for ks in k_sinks:
    ok_ex = False
    for y in range(18):
      for s in (-1, 1):
        if rc_cost(ks, 18, y, s) == 2:
          v = list(ks)
          v[y] -= 1
          v[(y + s) % 18] += 1
          tv = tuple(v)
          for y2 in range(18):
            for s2 in (-1, 1):
              if rc_cost(tv, 18, y2, s2) == 0:
                w = list(tv)
                w[y2] -= 1
                w[(y2 + s2) % 18] += 1
                if in_gseed(tuple(w), 18):
                  ok_ex = True
    check(ok_ex, "L=18 sink lacks cost-2 exit to G_1")
  print(
      "CHECK 5 PASS: reduced sink-SCC characterization (fp=0, fn=0), G_seed "
      "reachability, and exact Delta V tier counts on 6 tori (incl. odd Lx=5 "
      "and extra Lx<Ly checks), plus L=12 (size-9, size-4 m_C=2), "
      "L=16 (size-6), and L=18 level-1 trap (|K|=4, |K_hat|=8) verified."
  )


def check_6_b1_adj_patterns():
  pats = [
      ("1100", 4),
      ("111000", 6),
      ("11110000", 8),
      ("11001100", 8),
      ("1100011100", 10),
      ("111000111000", 12),
      ("110011001100", 12),
      ("110000111100", 12),
      ("111100110000", 12),
      ("1111000011110000", 16),
  ]
  for pat, lx in pats:
    ly = len(pat)
    z = tuple(lx if ch == "1" else 0 for ch in pat)
    check(is_thick(z, lx) and sum(z) == lx * ly // 2, f"bad pat {pat}")
    y0 = next(y for y in range(ly) if z[y] != z[(y - 1) % ly])
    runs = []
    cy = y0
    while True:
      ch = z[cy]
      run = []
      while z[cy] == ch:
        run.append(cy)
        cy = (cy + 1) % ly
      runs.append((ch, run))
      if cy == y0:
        break
    bz = {z}
    for ir in range(len(runs)):
      c1, r1 = runs[ir]
      c2, r2 = runs[(ir + 1) % len(runs)]
      rf, re = (r1, r2) if c1 == lx else (r2, r1)
      for yh in rf:
        for yp in re:
          v = list(z)
          v[yh] -= 1
          v[yp] += 1
          bz.add(tuple(v))
    nodes = sorted(bz)
    idx = {u: i for i, u in enumerate(nodes)}
    adj0 = [[] for _ in nodes]
    adj1 = [[] for _ in nodes]
    adj3 = [[] for _ in nodes]
    for i, u in enumerate(nodes):
      for y in range(ly):
        for s in (-1, 1):
          ec = rc_cost(u, lx, y, s)
          if ec <= 3:
            v = list(u)
            v[y] -= 1
            v[(y + s) % ly] += 1
            tv = tuple(v)
            if ec == 0:
              check(tv in bz, f"cost-0 leaves B1_adj on {pat}")
              adj0[i].append(idx[tv])
            elif tv in bz:
              if ec == 1:
                adj1[i].append(idx[tv])
              elif ec == 3:
                adj3[i].append(idx[tv])
    cid, comps = tarjan_scc(len(nodes), adj0)
    is_sink = [True] * len(comps)
    for u in range(len(nodes)):
      cu = cid[u]
      if is_sink[cu]:
        for v in adj0[u]:
          if cid[v] != cu:
            is_sink[cu] = False
            break
    zi = idx[z]
    sinks = [c for c in range(len(comps)) if is_sink[c] and c != cid[zi]]
    k = len(runs) // 2
    if k == 1:
      pred = 0 if ly == 4 else 2
    else:
      pred = 0
      for ir in range(len(runs)):
        l1 = len(runs[ir][1])
        l2 = len(runs[(ir + 1) % len(runs)][1])
        if l1 >= 3 and l2 >= 3:
          pred += 3
        elif l1 >= 3 or l2 >= 3:
          pred += 1
    check(len(sinks) == pred, f"B1_adj sink count {pat}: {len(sinks)} vs {pred}")
    sink_set = {u for c in sinks for u in comps[c]}
    for u in sink_set:
      st = nodes[u]
      for y in range(ly):
        for s in (-1, 1):
          if rc_cost(st, lx, y, s) == 1:
            v = list(st)
            v[y] -= 1
            v[(y + s) % ly] += 1
            check(tuple(v) in bz, f"cost-1 from sink leaves B1_adj on {pat}")
    # Verify exact B_1^{adj,3}(z) equivalence: BFS == at least one endpoint.
    r3 = set()
    q = deque()
    for v in adj3[zi]:
      if v != zi and v not in sink_set and v not in r3:
        r3.add(v)
        q.append(v)
    for u in sink_set:
      for v in adj1[u]:
        if v != zi and v not in sink_set and v not in r3:
          r3.add(v)
          q.append(v)
    while q:
      u = q.popleft()
      for v in adj0[u]:
        if v != zi and v not in sink_set and v not in r3:
          r3.add(v)
          q.append(v)
    pred_r3 = set()
    for ir in range(len(runs)):
      c1, r1 = runs[ir]
      c2, r2 = runs[(ir + 1) % len(runs)]
      rf, re = (r1, r2) if c1 == lx else (r2, r1)
      ef = {rf[0], rf[-1]}
      ee = {re[0], re[-1]}
      for yh in rf:
        for yp in re:
          v = list(z)
          v[yh] -= 1
          v[yp] += 1
          ui = idx[tuple(v)]
          if ui not in sink_set and (yh in ef or yp in ee):
            pred_r3.add(ui)
    check(r3 == pred_r3, f"B1_adj_3 mismatch on {pat}")
    # Verify exact minimal-cost in-arborescence upper bound inside bz via iterative rev-BFS for every w in {z} U sink_set U r3.
    radj0 = [[] for _ in nodes]
    for u in range(len(nodes)):
      for v in adj0[u]:
        radj0[v].append(u)

    def rev_bfs0(seed_set):
      res = set(seed_set)
      dq = deque(seed_set)
      while dq:
        u = dq.popleft()
        for p in radj0[u]:
          if p not in res:
            res.add(p)
            dq.append(p)
      return res

    def can_route_all(root, target_cost):
      # Attach sinks at cost 1 and z at cost 3 greedily whenever reachable into current R.
      rset = rev_bfs0({root})
      cost_used = 0
      z_done = zi in rset
      s_done = {c for c in sinks if comps[c][0] in rset}
      while len(rset) < len(nodes):
        prog = False
        if not z_done and any(v in rset for v in adj3[zi]):
          rset = rev_bfs0(rset | {zi})
          cost_used += 3
          z_done = True
          prog = True
        for c in sinks:
          if c not in s_done and any(v in rset for u in comps[c] for v in adj1[u]):
            rset = rev_bfs0(rset | set(comps[c]))
            cost_used += 1
            s_done.add(c)
            prog = True
        if not prog:
          return False
      return cost_used == target_cost

    check(can_route_all(zi, pred), f"z route failed {pat}")
    for w in sink_set:
      check(can_route_all(w, pred + 2), f"sink route failed {pat}")
    for w in r3:
      check(can_route_all(w, pred + 3), f"r3 route failed {pat}")
  print(
      f"CHECK 6 PASS: B_1^adj(z) structure, |S_0^adj(z)| formula, B_1^(adj,3) "
      f"equivalence, and explicit cycle-free rev-BFS arborescences verified on "
      f"{len(pats)} thick patterns (L=4..16)."
  )


def check_7_enumeration_and_qsqrt5():
  vals = []
  for l in range(4, 17, 2):
    m = l // 2
    bf = 0
    for comb in combinations(range(l), m):
      arr = [0] * l
      for y in comb:
        arr[y] = 1
      if all(arr[y] == arr[(y - 1) % l] or arr[y] == arr[(y + 1) % l] for y in range(l)):
        bf += 1
    form = sum(
        Fraction(l, k) * math.comb(m - k - 1, k - 1) ** 2
        for k in range(1, m // 2 + 1)
    )
    check(form.denominator == 1 and int(form) == bf, f"|T_{l}| mismatch")
    vals.append((l, bf))
  check(
      vals == [(4, 4), (6, 6), (8, 12), (10, 30), (12, 70), (14, 168), (16, 412)],
      f"vals {vals}",
  )
  # Fibonacci identities for m = 2..40.
  fib = [0, 1]
  for _ in range(45):
    fib.append(fib[-1] + fib[-2])
  for m in range(2, 41):
    s = sum(math.comb(m - k - 1, k - 1) for k in range(1, m // 2 + 1))
    check(s == fib[m - 1], f"fib sum m={m}")
    l = 2 * m
    tl = sum(
        Fraction(l, k) * math.comb(m - k - 1, k - 1) ** 2
        for k in range(1, m // 2 + 1)
    )
    check(tl >= Fraction(16, l) * fib[m - 1] ** 2, f"CS lower bound L={l}")

  # Exact Q(sqrt(5)) arithmetic as (a, b) = a + b*sqrt(5).
  def add(u, v):
    return (u[0] + v[0], u[1] + v[1])

  def sub(u, v):
    return (u[0] - v[0], u[1] - v[1])

  def mul(u, v):
    return (u[0] * v[0] + 5 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])

  def inv(u):
    d = u[0] * u[0] - 5 * u[1] * u[1]
    return (u[0] / d, -u[1] / d)

  def q(n, d=1):
    return (Fraction(n, d), Fraction(0))

  s5 = (Fraction(0), Fraction(1))
  phi = (Fraction(1, 2), Fraction(1, 2))
  xs = (Fraction(1, 2), Fraction(-1, 10))
  omx = sub(q(1), xs)
  om2x = sub(q(1), mul(q(2), xs))
  check(omx == mul(phi, inv(s5)), "1 - x_*")
  check(om2x == inv(s5), "1 - 2x_*")
  check(mul(om2x, om2x) == mul(xs, omx), "(1-2x_*)^2 = x_*(1-x_*)")
  check(mul(omx, inv(om2x)) == phi, "(1-x_*)/(1-2x_*) = phi")
  hpp = mul(q(2), sub(sub(inv(omx), inv(xs)), mul(q(4), inv(om2x))))
  check(hpp == mul(q(-10), s5), f"h''(x_*)={hpp}")
  # C_*^2 * pi = 4 / ((1-x_*)^2 * (1-2x_*)^2 * |h''(x_*)|) == 2*sqrt(5) / phi^2.
  den = mul(mul(mul(omx, omx), mul(om2x, om2x)), mul(q(10), s5))
  c2pi = mul(q(4), inv(den))
  check(c2pi == mul(mul(q(2), s5), inv(mul(phi, phi))), "C_*^2 identity")
  # Single-strip order parameter squared: (2*Lx / sin(pi/Ly))^2 / (Lx*Ly).
  # Ly=4: sin^2 = 1/2 -> (4 / (1/2)) / 4 = 2. Ly=6: sin^2 = 1/4 -> (4 / (1/4)) / 6 = 8/3.
  check(Fraction(4, 1) * 2 / 4 == 2, "Ly=4 chi_perp/Lx")
  check(Fraction(4, 1) * 4 / 6 == Fraction(8, 3), "Ly=6 chi_perp/Lx")
  print(
      f"CHECK 7 PASS: |T_L| exact for L=4..16 ({vals}), Fibonacci sums & CS "
      f"bound (m=2..40), and Q(sqrt(5)) Laplace constants verified."
  )


def check_8_exact_44_b1(h_strips):
  full_b1 = set()
  for s in h_strips:
    for v, k, _ in nbrs_44(s):
      check(k == 3, "strip exit cost != 3")
      full_b1.add(v)
  q = deque(full_b1)
  while q:
    u = q.popleft()
    for v, k, _ in nbrs_44(u):
      if k == 0 and v not in h_strips and v not in full_b1:
        full_b1.add(v)
        q.append(v)
  check(len(full_b1) == 256, f"|B1|={len(full_b1)}")
  # Verify every state in full_b1 reaches h_strips at cost 0.
  reach = set(h_strips)
  dq = deque(h_strips)
  radj = {u: [] for u in full_b1 | h_strips}
  for u in full_b1:
    for v, k, _ in nbrs_44(u):
      if k == 0:
        check(v in full_b1 or v in h_strips, "cost-0 leaves B1 U T")
        radj[v].append(u)
  while dq:
    u = dq.popleft()
    for p in radj[u]:
      if p not in reach:
        reach.add(p)
        dq.append(p)
  check(reach == full_b1 | h_strips, "not all B1 states reach T at cost 0")

  # Group into the 8 symmetry orbits and verify exact lumpability on all 256 states.
  orbs = {}
  reps = []
  sz = []
  for st in sorted(full_b1):
    c = canon_44(st)
    if c not in orbs:
      orbs[c] = len(reps)
      reps.append(c)
      sz.append(0)
    sz[orbs[c]] += 1
  check(len(reps) == 8 and sz == [32] * 8, f"B1 orbits {sz}")

  def out_profile(st):
    prof = Counter()
    for v, k, _ in nbrs_44(st):
      if k == 0:
        prof[orbs[canon_44(v)] if v in full_b1 else -1] += 1
    return prof

  rep_profs = [out_profile(r) for r in reps]
  for st in full_b1:
    oi = orbs[canon_44(st)]
    check(out_profile(st) == rep_profs[oi], f"lumpability fail at {st}")

  m = 8
  mat = [[Fraction(0)] * m for _ in range(m)]
  rhs = [Fraction(0)] * m
  for s in h_strips:
    for v, k, _ in nbrs_44(s):
      rhs[orbs[canon_44(v)]] += Fraction(1, 4)
  for i in range(m):
    prof = rep_profs[i]
    mat[i][i] += sum(prof.values())
    for j, cnt in prof.items():
      if j >= 0:
        mat[j][i] -= cnt

  # Exact Gaussian elimination over Q.
  aug = [mat[i][:] + [rhs[i]] for i in range(m)]
  for col in range(m):
    piv = next(r for r in range(col, m) if aug[r][col] != 0)
    aug[col], aug[piv] = aug[piv], aug[col]
    pv = aug[col][col]
    for c in range(col, m + 1):
      aug[col][c] /= pv
    for r in range(m):
      if r != col and aug[r][col] != 0:
        f = aug[r][col]
        for c in range(col, m + 1):
          aug[r][c] -= f * aug[col][c]
  sol = [aug[i][m] for i in range(m)]
  # Verify exact microscopic balance on all 256 states.
  nu = {st: sol[orbs[canon_44(st)]] / 32 for st in full_b1}
  inflow = {st: Fraction(0) for st in full_b1}
  for s in h_strips:
    for v, k, _ in nbrs_44(s):
      inflow[v] += Fraction(1, 4)
  for u in full_b1:
    for v, k, _ in nbrs_44(u):
      if k == 0 and v in full_b1:
        inflow[v] += nu[u]
  for u in full_b1:
    out_rate = sum(1 for _, k, _ in nbrs_44(u) if k == 0)
    check(nu[u] * out_rate == inflow[u], f"micro balance fail at {u}")

  # Explicitly map each orbit to (kind, delta) with delta = (x_h - x_p) mod 4.
  def orbit_label(st):
    yp = next(y for y in range(4) if st[y].bit_count() == 1)
    yh = next(y for y in range(4) if st[y].bit_count() == 3)
    xp = next(x for x in range(4) if (st[yp] >> x) & 1)
    xh = next(x for x in range(4) if not ((st[yh] >> x) & 1))
    kind = "A" if (yh - yp) % 4 in (1, 3) else "S"
    return (kind, (xh - xp) % 4)

  labels = [orbit_label(r) for r in reps]
  check(
      set(labels) == {(k, d) for k in ("A", "S") for d in range(4)},
      f"bad labels {labels}",
  )
  for st in full_b1:
    check(orbit_label(st) == labels[orbs[canon_44(st)]], f"label not invariant {st}")
  by_lbl = {labels[i]: sol[i] for i in range(m)}
  A = [by_lbl[("A", d)] for d in range(4)]
  S = [by_lbl[("S", d)] for d in range(4)]
  check(A == [Fraction(8), Fraction(16), Fraction(200, 13), Fraction(176, 13)], f"A={A}")
  check(
      S == [Fraction(320, 13), Fraction(216, 13), Fraction(224, 13), Fraction(248, 13)],
      f"S={S}",
  )
  # Verify explicit 8x8 linear system (29).
  check(5 * A[0] - 2 * A[1] == 8, "eq A0")
  for d in (1, 2, 3):
    check(4 * A[d] - 2 * A[(d + 1) % 4] - 2 * S[d] == 0, f"eq A{d}")
  check(2 * S[0] - 2 * A[0] - 2 * S[1] == 0, "eq S0")
  for d in (1, 2, 3):
    check(4 * S[d] - 2 * A[d] - 2 * S[(d + 1) % 4] == 0, f"eq S{d}")
  adj_sum = sum(A)
  sep_sum = sum(S)
  tot = adj_sum + sep_sum
  check(
      adj_sum == Fraction(688, 13)
      and sep_sum == Fraction(1008, 13)
      and tot == Fraction(1696, 13),
      f"B1 sums {adj_sum} {sep_sum} {tot}",
  )
  print(
      f"CHECK 8 PASS: 4x4 B_1\\T_4 (256 states, 8 orbits of 32) exact rational "
      f"balance verified on all 256 states: adj={adj_sum}, sep={sep_sum}, "
      f"total={tot}."
  )


def check_9_theorem3_inequalities():
  cnt = 0
  for lx in range(4, 81):
    for ly in range(4, lx + 1, 2):
      d = 2 * lx * ly
      check(d >= 32, "Delta >= 32")
      ell0 = 117 * lx**3 * ly**2
      ell_gp = 19 * lx**3 * ly**2
      check(4 * ell0 <= d**4, "4*ell0 <= D^4")
      if ly == 4:
        ell1 = 27 * lx**2
        check(4 * ell1 <= d**3, "4*ell1 <= D^3")
        check(10 * ell0 <= d**5, "10*ell0 <= D^5")
        exp4 = ell0 + ell_gp + ell1 + 11
        check(exp4 <= 150 * lx**3 * ly**2, "Ly=4 exp4")
      else:
        ell_u = 9 * lx**2 * ly
        d1 = 18 * lx**2
        check(4 * ell_u <= d**3, "4*ell_u <= D^3")
        check(8 * (d1 + 1) <= d**3, "8*(d1+1) <= D^3")
        check(d1 <= 2 * ell_u and d1 <= ell0, "d1 bounds")
        check(2 * ly <= d and ell_u + 5 <= ell0 + 4, "Ly/ell_u bounds")
        check(ly * (d1 + ell_u + 5) <= 3 * lx**3 * ly**2, "Type II exp")
        check(8 * ell_u <= 2 * lx**3 * ly**2, "8*ell_u exp")
        check(26 <= lx**3 * ly**2, "26 exp")
        exp_tau = (ell0 + 6) + ly * (d1 + ell_u + 5) + 3 * ell_u + ell_gp + 6
        exp_tot = 5 * ell_u + 14 + exp_tau
        check(exp_tot <= 142 * lx**3 * ly**2 <= 150 * lx**3 * ly**2, "Ly>=6 exp")
      cnt += 1
  for l in range(4, 201, 2):
    check(2 * l * l <= l**3, "2L^2 <= L^3")
  check(150 * 3 < 8 * 57, "square torus threshold 57")
  for lx in range(4, 201):
    check(8 * lx <= lx**3, "8Lx <= Lx^3")
  check(150 * 16 * 3 < 12 * 601, "Ly=4 threshold 601")
  for lx in range(6, 201):
    check(12 * lx <= lx**3, "12Lx <= Lx^3")
  check(150 * 36 * 3 < 8 * 2026, "Ly=6 threshold 2026")
  print(
      f"CHECK 9 PASS: all Theorem 3 and corollary integer inequalities verified "
      f"across {cnt} pairs (4 <= Ly <= Lx <= 80, Ly even) with C=150."
  )


def check_10_negative_controls():
  # 1. Microscopic Lx=2, Ly=8 partial-row sink fiber with row counts (2,2,2,1,0,0,0,1).
  # (Computed directly from the 2x8 nearest-neighbor Hamiltonian, outside Lx >= 4.)
  def ham_28(st):
    pairs = 0
    for y in range(8):
      r = st[y]
      if r == 3:
        pairs += 1  # single undirected horizontal bond on Z/2Z
      r2 = st[(y + 1) % 8]
      for x in (0, 1):
        if ((r >> x) & 1) and ((r2 >> x) & 1):
          pairs += 1
    return -4 * pairs

  for b3 in (1, 2):
    for b7 in (1, 2):
      st = (3, 3, 3, b3, 0, 0, 0, b7)
      h0 = ham_28(st)
      for y in range(8):
        y2 = (y + 1) % 8
        for x in (0, 1):
          if ((st[y] >> x) & 1) != ((st[y2] >> x) & 1):
            ns = list(st)
            ns[y] ^= 1 << x
            ns[y2] ^= 1 << x
            check(ham_28(tuple(ns)) > h0, f"2x8 vertical cost-0 exit {st}")
  # 2. Lx=3 has empty M-class: a_min(2,3) = 1 > 0, so (0, 2, 0, 0) fails to be free-sliding.
  check(a_min(2, 3) == 1, "Lx=3 a_min(2)")
  # 3. Verify S_0^adj is empty at Ly=4: every state in B_1^adj((4,4,0,0)) \ {(4,4,0,0)} reaches (4,4,0,0) at cost 0.
  z4 = (4, 4, 0, 0)
  for u in ((4, 3, 1, 0), (3, 4, 1, 0), (4, 3, 0, 1), (3, 4, 0, 1)):
    seen = {u}
    dq = deque([u])
    while dq:
      cur = dq.popleft()
      for y in range(4):
        for s in (-1, 1):
          if rc_cost(cur, 4, y, s) == 0:
            nv = list(cur)
            nv[y] -= 1
            nv[(y + s) % 4] += 1
            nt = tuple(nv)
            if nt not in seen:
              seen.add(nt)
              dq.append(nt)
    check(z4 in seen, f"Ly=4 B_1^adj state {u} does not reach z4 at cost 0")
  # 4. At Ly=6, z=(6,6,6,0,0,0) has 2 sinks (bF,aE)=(6,6,5,0,0,1) and (aF,bE)=(5,6,6,1,0,0) in B_1^adj(z).
  s6a = (6, 6, 5, 0, 0, 1)
  for y in range(6):
    for s in (-1, 1):
      check(rc_cost(s6a, 6, y, s) >= 1, "s6a not a sink")
  print(
      "CHECK 10 PASS: negative controls verified (Lx=2 partial sink, Lx=3 "
      "empty M-class, Ly=6 adj sink (6,6,5,0,0,1) absent at Ly=4)."
  )


def main():
  if len(sys.argv) != 1:
    sys.stderr.write("usage: verify.py\n")
    raise SystemExit(2)
  states, s_idx, h_strips, v_strips = check_1_costs_and_44_hamiltonian()
  check_2_tasep_diameter()
  check_3_symbols_and_44_micro(states, s_idx, h_strips, v_strips)
  check_4_giant_sea()
  check_5_sinks_and_tiers()
  check_6_b1_adj_patterns()
  check_7_enumeration_and_qsqrt5()
  check_8_exact_44_b1(h_strips)
  check_9_theorem3_inequalities()
  check_10_negative_controls()
  print("VERIFIED")


if __name__ == "__main__":
  main()
