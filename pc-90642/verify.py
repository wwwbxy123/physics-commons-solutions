#!/usr/bin/env python3
"""Self-contained verification script for PC-90642 (release_v1: u <= 10^-4).

Uses only the Python 3 standard library and a C++20 compiler (g++ by default,
overridable via CXX). No external Python packages are required.

Checks performed:
  1. Ground-state properties (10 distinct MISs, c == 1, lattice generators,
     Isom(Z^2) transitivity, 2-orbit stabilizer action).
  2. Lemma 3.1 (2x2 plaquette rigidity) by exhaustive enumeration of all 2^12
     subsets of N_1(P_{0,0}).
  3. Lemma 3.2 (adjacent defect-free plaquettes and active whiskers) by exact
     exhaustive backtracking over all pairs of distinct ground states.
  4. Lemma 6.3 (bounded-component boundary-phase bound): for s >= 5 and
     0 < z <= 1/2, the sum over compatible phases on a bounded component of
     U(M)^c is at most 1.
  5. Compiles verify_tm.cpp with strict IEEE-754 directed-rounding flags and
     cross-checks its [FE_DOWNWARD, FE_UPWARD] intervals against:
       (a) exact rational (Fraction) brute-force enumeration of A(W, H) and
           A_1(W, H; tau) on small rectangles (including every tau in Sigma_W,
           and both y1 == H-2 and y1 <= H-3 branches, plus z=0 and z=1 counts,
           including the 4883 exact-extension count on 5x5);
       (b) an independent exact rational (Fraction) dictionary-based DP on
           (6, 6), (6, 7), (7, 6), including the exact value of M_1(6, 6; 21/128);
       (c) D_4 symmetry of Z_in(W, H; C; 21/128) on asymmetric rectangles.
  6. Runs verify_tm on the five production quantities at z_0 = 21/128 with both
     FE_DOWNWARD and FE_UPWARD, parses the exact IEEE-754 binary64 hexfloat
     outputs into fractions.Fraction, and verifies all rational upper bounds
     and final inequalities of the proof in exact rational arithmetic.

Prints VERIFIED on the final line iff every single check passes.
"""

from fractions import Fraction
import os
import platform
import subprocess
import sys
import tempfile
import time


GS = [(sigma, r) for sigma in (1, -1) for r in range(5)]


def in_gs(q, x, y):
    sigma, r = q
    return (x - 2 * sigma * y) % 5 == r


def ball1(x, y):
    return ((x, y), (x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1))


def nbrs(x, y):
    return ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1))


def check_ground_states():
    # 1. Generators of X^(+1, 0): (2, 1) and (-1, 2)
    assert 2 * 2 - (-1) * 1 == 5
    assert in_gs((1, 0), 2, 1) and in_gs((1, 0), -1, 2)
    for x in range(-5, 6):
        for y in range(-5, 6):
            # Solve a*(2,1) + b*(-1,2) = (x,y) => 5a = 2x+y, 5b = -x+2y
            in_lat = ((2 * x + y) % 5 == 0) and ((-x + 2 * y) % 5 == 0)
            assert in_lat == in_gs((1, 0), x, y)
    # 2. All 10 have c == 1 everywhere (periodic mod 5 in both coords) and are distinct
    seen = set()
    for q in GS:
        for x in range(5):
            for y in range(5):
                assert sum(in_gs(q, u, v) for u, v in ball1(x, y)) == 1
        pat = frozenset((x, y) for x in range(5) for y in range(2) if in_gs(q, x, y))
        seen.add(pat)
    assert len(seen) == 10
    # 3. Reflection (x, y) -> (x, -y) maps (+1, r) to (-1, r); translation (r, 0) shifts r
    for r in range(5):
        for x in range(5):
            for y in range(5):
                assert in_gs((1, 0), x - r, y) == in_gs((1, r), x, y)
                assert in_gs((1, r), x, -y) == in_gs((-1, r), x, y)
    # 4. 90-degree rotation R(x, y) = (-y, x) preserves X^(+1, 0) and cycles nonzero residues
    for x in range(5):
        for y in range(5):
            assert in_gs((1, 0), -y, x) == in_gs((1, 0), x, y)
    orbit = set()
    px, py = 1, 0
    for _ in range(4):
        orbit.add((px - 2 * py) % 5)
        px, py = -py, px
    assert orbit == {1, 2, 3, 4}
    print("[PASS] 1. Ground-state properties (10 distinct MISs, generators, symmetries).")


def check_lemma_b1():
    S = [(0, 0), (1, 0), (0, 1), (1, 1)]
    V = sorted({u for p in S for u in ball1(*p)})
    assert len(V) == 12
    gs_pats = {frozenset(p for p in V if in_gs(q, *p)): q for q in GS}
    assert len(gs_pats) == 10
    found = set()
    for mask in range(1 << 12):
        X = frozenset(V[i] for i in range(12) if (mask >> i) & 1)
        if any((x + 1, y) in X or (x, y + 1) in X for x, y in X):
            continue
        if all(sum(u in X for u in ball1(*p)) == 1 for p in S):
            found.add(X)
    assert found == set(gs_pats.keys())
    print("[PASS] 2. Lemma 3.1 (2x2 plaquette rigidity, exhaustive over 2^12 = 4096 subsets).")


def has_mis_extension(fixed, must_dom, must_eq1):
    """Exact backtracking: does there exist an independent set X on W = fixed U (must_dom+B_1)
    agreeing with `fixed` (dict pos -> 0/1), with c(v) >= 1 on must_dom and c(v) == 1 on must_eq1?
    """
    W = set(fixed.keys())
    for p in must_dom | must_eq1:
        W.update(ball1(*p))
    val = dict(fixed)

    # Check initial independence
    for p, v in val.items():
        if v == 1:
            for nb in nbrs(*p):
                if val.get(nb) == 1:
                    return False

    def propagate(state):
        changed = True
        while changed:
            changed = False
            for p, v in list(state.items()):
                if v == 1:
                    for nb in nbrs(*p):
                        if nb in W:
                            nv = state.get(nb)
                            if nv == 1:
                                return None
                            if nv is None:
                                state[nb] = 0
                                changed = True
            for p in must_dom | must_eq1:
                b = ball1(*p)
                ones = sum(1 for u in b if state.get(u) == 1)
                unk = [u for u in b if u not in state]
                if p in must_eq1 and ones > 1:
                    return None
                if ones == 0:
                    if not unk:
                        return None
                    if len(unk) == 1:
                        state[unk[0]] = 1
                        changed = True
                elif p in must_eq1 and ones == 1 and unk:
                    for u in unk:
                        state[u] = 0
                    changed = True
        return state

    def bt(state):
        st = propagate(dict(state))
        if st is None:
            return False
        # Pick unassigned variable in a most-constrained ball
        best_unk = None
        for p in must_dom | must_eq1:
            unk = [u for u in ball1(*p) if u not in st]
            if unk and (best_unk is None or len(unk) < len(best_unk)):
                best_unk = unk
        if best_unk is None:
            return True
        u = best_unk[0]
        for choice in (1, 0):
            st2 = dict(st)
            st2[u] = choice
            if bt(st2):
                return True
        return False

    return bt(val)


def check_lemma_b2():
    P1 = [(0, 0), (1, 0), (0, 1), (1, 1)]
    P2 = [(0, 1), (1, 1), (0, 2), (1, 2)]
    V1 = {u for p in P1 for u in ball1(*p)}
    V2 = {u for p in P2 for u in ball1(*p)}
    I = V1 & V2
    assert len(I) == 8
    # Small domination window capturing the proof of Lemma B2
    must_dom = {(x, y) for x in range(-2, 4) for y in range(-1, 4)}
    agree_pairs = []
    feasible_pairs = []
    for q1 in GS:
        for q2 in GS:
            if q1 == q2:
                continue
            if any(in_gs(q1, *p) != in_gs(q2, *p) for p in I):
                continue
            agree_pairs.append((q1, q2))
            fixed = {p: int(in_gs(q1, *p)) for p in V1}
            fixed.update({p: int(in_gs(q2, *p)) for p in V2})
            if has_mis_extension(fixed, must_dom, set(P1) | set(P2)):
                feasible_pairs.append((q1, q2))
                if fixed[(0, 1)] == 1:
                    assert fixed[(2, 0)] == 1 and fixed[(2, 2)] == 1  # (2,1) in D(X)
                    # Check {(-1,0), (-1,1), (-1,2)} cannot all be defect-free
                    assert not has_mis_extension(
                        fixed, must_dom, set(P1) | set(P2) | {(-1, 0), (-1, 1), (-1, 2)}
                    )
                else:
                    assert fixed[(1, 1)] == 1
                    assert fixed[(-1, 0)] == 1 and fixed[(-1, 2)] == 1  # (-1,1) in D(X)
                    assert not has_mis_extension(
                        fixed, must_dom, set(P1) | set(P2) | {(2, 0), (2, 1), (2, 2)}
                    )
    assert len(agree_pairs) == 4 and len(feasible_pairs) == 2
    assert set(feasible_pairs) == {((-1, 2), (1, 3)), ((1, 4), (-1, 3))}
    print("[PASS] 3. Lemma 3.2 (adjacent plaquettes & active whiskers: 4 agreeing, 2 feasible, both endpoints in Q(D)).")


def check_bounded_component_lemma():
    bot = [(x, -1) for x in range(5)]
    left = [(-1, y) for y in range(5)]
    for q in GS:
        assert sum(in_gs(q, *p) for p in bot) == 1
        assert sum(in_gs(q, *p) for p in left) == 1
    collisions = []
    for i, q1 in enumerate(GS):
        for q2 in GS[i + 1:]:
            if all(in_gs(q1, *p) == in_gs(q2, *p) for p in bot + left):
                collisions.append((q1, q2))
    assert collisions == [((1, 1), (-1, 2))]
    q_plus, q_minus = collisions[0]
    assert in_gs(q_plus, 4, -1) and in_gs(q_plus, -1, 4)
    assert in_gs(q_plus, 1, 0) and not in_gs(q_minus, 1, 0)
    assert in_gs(q_minus, 2, 0) and not in_gs(q_plus, 2, 0)
    assert not in_gs(q_plus, 1, -1) and not in_gs(q_plus, 2, -1)
    # Also verify for all 4 combinations of (c1(1) >= 1, c1(2) >= 1) and z = 1/2:
    z = Fraction(1, 2)
    for d1 in (0, 1):
        for d2 in (0, 1):
            total = Fraction(0)
            for q in (q_plus, q_minus):
                g1, g2 = int(in_gs(q, 1, 0)), int(in_gs(q, 2, 0))
                if (d1 == 0 and g1 == 0) or (d2 == 0 and g2 == 0):
                    continue
                total += z ** (d1 * g1 + d2 * g2)
            assert total <= 1
    print("[PASS] 4. Lemma 6.3 (bounded-component phase bound: unique collision {(1,1),(-1,2)}, weight <= 1 for z <= 1/2).")


def gen_sigma(W):
    res = []
    def rec(i, prev, acc):
        if i == W:
            res.append(tuple(acc))
            return
        for c in (0, 1, 2):
            if prev == 0 and c != 1:
                continue
            if prev == 2 and c == 0:
                continue
            acc.append(c)
            rec(i + 1, c, acc)
            acc.pop()
    rec(0, -1, [])
    return res


def brute_A(W, H):
    """Enumerate all Y in A(W, H) via row-by-row independent-set backtracking.
    Returns list of (E_in, defect_set, exact_corner_ok).
    """
    # Independent sets of a single row of length W
    rows = [m for m in range(1 << W) if (m & (m << 1)) == 0]
    out = []
    grid = [0] * H

    def rec(y):
        if y == H:
            # Compute c_R(x, y)
            undom = set()
            defs = set()
            ein = 0
            for yy in range(H):
                rm = grid[yy]
                rp = grid[yy - 1] if yy > 0 else 0
                rn = grid[yy + 1] if yy + 1 < H else 0
                for xx in range(W):
                    c = ((rm >> xx) & 1) + ((rp >> xx) & 1) + ((rn >> xx) & 1)
                    if xx > 0:
                        c += (rm >> (xx - 1)) & 1
                    if xx + 1 < W:
                        c += (rm >> (xx + 1)) & 1
                    if c == 0:
                        if 1 <= xx <= W - 2 and 1 <= yy <= H - 2:
                            return
                        undom.add((xx, yy))
                    elif c >= 2:
                        defs.add((xx, yy))
                        ein += c - 1
            for xx in range(1, W - 2):
                if (xx, 0) in undom and (xx + 1, 0) in undom:
                    return
                if (xx, H - 1) in undom and (xx + 1, H - 1) in undom:
                    return
            for yy in range(1, H - 2):
                if (0, yy) in undom and (0, yy + 1) in undom:
                    return
                if (W - 1, yy) in undom and (W - 1, yy + 1) in undom:
                    return
            corner_ok = True
            for cp, n1, n2 in (
                ((0, 0), (0, 1), (1, 0)),
                ((W - 1, 0), (W - 1, 1), (W - 2, 0)),
                ((0, H - 1), (0, H - 2), (1, H - 1)),
                ((W - 1, H - 1), (W - 1, H - 2), (W - 2, H - 1)),
            ):
                if cp in undom and n1 in undom and n2 in undom:
                    corner_ok = False
            out.append((ein, frozenset(defs), corner_ok))
            return
        prev = grid[y - 1] if y > 0 else 0
        for m in rows:
            if m & prev:
                continue
            # Early prune: interior of row y-1 (for y >= 2) must be dominated
            if y >= 2:
                pp = grid[y - 2]
                dom_prev = prev | (prev << 1) | (prev >> 1) | pp | m
                inner_mask = ((1 << (W - 1)) - 1) ^ 1
                if (dom_prev & inner_mask) != inner_mask:
                    continue
            grid[y] = m
            rec(y + 1)

    rec(0)
    return out


def brute_M1_all(W, H, z):
    """Exact Fraction sum over A_1(W, H; tau) for every tau in Sigma_W."""
    rows = [m for m in range(1 << W) if (m & (m << 1)) == 0]
    # Pre-enumerate all independent sets on W x H whose strictly interior rows 1..H-2 are dominated
    # (for W*H <= 16 this is tiny).
    grids = []
    grid = [0] * H

    def rec(y):
        if y == H:
            grids.append(tuple(grid))
            return
        prev = grid[y - 1] if y > 0 else 0
        for m in rows:
            if m & prev:
                continue
            if y >= 2:
                pp = grid[y - 2]
                dom_prev = prev | (prev << 1) | (prev >> 1) | pp | m
                inner_mask = ((1 << (W - 1)) - 1) ^ 1
                if (dom_prev & inner_mask) != inner_mask:
                    continue
            grid[y] = m
            rec(y + 1)

    rec(0)
    res = {}
    for tau in gen_sigma(W):
        t0 = sum(1 << x for x in range(W) if tau[x] == 0)
        t2_in = sum(1 << x for x in range(1, W - 1) if tau[x] == 2)
        total = Fraction(0)
        for g in grids:
            r0 = g[0]
            if r0 & t0:
                continue
            if (r0 & t2_in) != t2_in:
                continue
            ok = True
            de = sum(1 for x in range(W) if tau[x] == 1 and ((r0 >> x) & 1))
            uL = [1 if (tau[0] == 2 and not (r0 & 1)) else 0]
            uR = [1 if (tau[W - 1] == 2 and not ((r0 >> (W - 1)) & 1)) else 0]
            top_u = []
            for yy in range(H):
                rm = g[yy]
                rp = g[yy - 1] if yy > 0 else t0
                rn = g[yy + 1] if yy + 1 < H else 0
                for xx in range(W):
                    c = ((rm >> xx) & 1) + ((rp >> xx) & 1) + ((rn >> xx) & 1)
                    if xx > 0:
                        c += (rm >> (xx - 1)) & 1
                    if xx + 1 < W:
                        c += (rm >> (xx + 1)) & 1
                    if c == 0 and 1 <= xx <= W - 2 and yy <= H - 2:
                        ok = False
                        break
                    if c >= 2:
                        de += c - 1
                    if xx == 0 and yy <= H - 2:
                        uL.append(1 if c == 0 else 0)
                    if xx == W - 1 and yy <= H - 2:
                        uR.append(1 if c == 0 else 0)
                    if yy == H - 1 and 1 <= xx <= W - 2:
                        top_u.append(1 if c == 0 else 0)
                if not ok:
                    break
            if not ok:
                continue
            if any(uL[i] and uL[i + 1] for i in range(len(uL) - 1)):
                continue
            if any(uR[i] and uR[i + 1] for i in range(len(uR) - 1)):
                continue
            if any(top_u[i] and top_u[i + 1] for i in range(len(top_u) - 1)):
                continue
            total += z ** de
        res["".join(str(c) for c in tau)] = total
    return res


def exact_row_dp_zin(W, H, z, core):
    """Independent exact-Fraction full-row (NOT broken-profile) DP for Z_in(W, H; core; z)."""
    cx0, cx1, cy0, cy1 = core
    rows = [m for m in range(1 << W) if (m & (m << 1)) == 0]
    # State after row y: (tuple of {0,1,2} of len W, lb, rb, seen)
    # where lb = 1 iff (0, y-1) was finalized undom (for y-1 in 1..H-2).
    dp = {}
    for m in rows:
        st = []
        e = 0
        for x in range(W):
            if (m >> x) & 1:
                st.append(0)
            else:
                c = ((m >> (x - 1)) & 1 if x > 0 else 0) + ((m >> (x + 1)) & 1 if x + 1 < W else 0)
                if c == 0:
                    st.append(2)
                else:
                    st.append(1)
                    e += c - 1
        key = (tuple(st), 0, 0, 0)
        dp[key] = dp.get(key, Fraction(0)) + z ** e

    zpow = [z ** k for k in range(4 * W + 1)]
    for y in range(1, H):
        ndp = {}
        for (pst, lb, rb, seen), w in dp.items():
            for m in rows:
                ok = True
                e = 0
                nseen = seen
                nlb = 0
                nrb = 0
                prev_bot_u = 0
                # Finalize row y-1
                for x in range(W):
                    b = (m >> x) & 1
                    ps = pst[x]
                    if ps == 0 and b == 1:
                        ok = False
                        break
                    if ps == 1 and b == 1:
                        e += 1
                        if cx0 <= x <= cx1 and cy0 <= y - 1 <= cy1:
                            nseen = 1
                    if ps == 2 and b == 0:
                        if y - 1 >= 1 and 1 <= x <= W - 2:
                            ok = False
                            break
                        if y == 1 and 1 <= x <= W - 2:
                            if prev_bot_u:
                                ok = False
                                break
                            prev_bot_u = 1
                        if x == 0 and 1 <= y - 1 <= H - 2:
                            if lb:
                                ok = False
                                break
                            nlb = 1
                        if x == W - 1 and 1 <= y - 1 <= H - 2:
                            if rb:
                                ok = False
                                break
                            nrb = 1
                    else:
                        if y == 1 and 1 <= x <= W - 2:
                            prev_bot_u = 0
                if not ok:
                    continue
                # Build state of row y
                nst = []
                for x in range(W):
                    if (m >> x) & 1:
                        nst.append(0)
                    else:
                        c = (1 if pst[x] == 0 else 0)
                        if x > 0:
                            c += (m >> (x - 1)) & 1
                        if x + 1 < W:
                            c += (m >> (x + 1)) & 1
                        if c == 0:
                            nst.append(2)
                        else:
                            nst.append(1)
                            if c >= 2:
                                e += c - 1
                                if cx0 <= x <= cx1 and cy0 <= y <= cy1:
                                    nseen = 1
                key = (tuple(nst), nlb, nrb, nseen)
                ndp[key] = ndp.get(key, Fraction(0)) + w * zpow[e]
        dp = ndp

    ans = Fraction(0)
    for (st, lb, rb, seen), w in dp.items():
        if not seen:
            continue
        if any(st[x] == 2 and st[x + 1] == 2 for x in range(1, W - 2)):
            continue
        ans += w
    return ans


def exact_row_dp_m1(W, H, z):
    """Independent exact-Fraction full-row backward DP for M_1(W, H; z)."""
    rows = [m for m in range(1 << W) if (m & (m << 1)) == 0]
    sig = gen_sigma(W)
    zpow = [z ** k for k in range(4 * W + 1)]
    # Precompute transitions from (pst, lb, rb)
    val = {}
    for st in sig:
        ok = not any(st[x] == 2 and st[x + 1] == 2 for x in range(1, W - 2))
        v = Fraction(1 if ok else 0)
        for lb in (0, 1):
            for rb in (0, 1):
                val[(st, lb, rb)] = v
    trans = {}
    for pst in sig:
        lst = []
        for m in rows:
            ok = True
            e = 0
            u0 = 0
            u1 = 0
            for x in range(W):
                b = (m >> x) & 1
                ps = pst[x]
                if ps == 0 and b == 1:
                    ok = False
                    break
                if ps == 1 and b == 1:
                    e += 1
                if ps == 2 and b == 0:
                    if 1 <= x <= W - 2:
                        ok = False
                        break
                    if x == 0:
                        u0 = 1
                    if x == W - 1:
                        u1 = 1
            if not ok:
                continue
            nst = []
            for x in range(W):
                if (m >> x) & 1:
                    nst.append(0)
                else:
                    c = (1 if pst[x] == 0 else 0)
                    if x > 0:
                        c += (m >> (x - 1)) & 1
                    if x + 1 < W:
                        c += (m >> (x + 1)) & 1
                    if c == 0:
                        nst.append(2)
                    else:
                        nst.append(1)
                        e += c - 1
            lst.append((tuple(nst), u0, u1, zpow[e]))
        trans[pst] = lst
    for _ in range(H):
        nval = {}
        for pst in sig:
            for lb in (0, 1):
                for rb in (0, 1):
                    acc = Fraction(0)
                    for nst, u0, u1, wt in trans[pst]:
                        if (lb and u0) or (rb and u1):
                            continue
                        acc += wt * val[(nst, u0, u1)]
                    nval[(pst, lb, rb)] = acc
        val = nval
    return {"".join(str(c) for c in st): val[(st, 0, 0)] for st in sig}


def run_tm(exe, rmode, num, den, mode, *args):
    cmd = [exe, rmode, str(num), str(den), mode] + [str(a) for a in args]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        print(f"ERROR running verify_tm ({rmode} {mode} {args}): {proc.stderr.strip()}",
              file=sys.stderr)
        sys.exit(1)
    entries = {}
    res_hex = None
    res_dec = None
    extra = ""
    for line in proc.stdout.splitlines():
        parts = line.split()
        if parts[0] == "ENTRY":
            entries[parts[1]] = Fraction.from_float(float.fromhex(parts[2]))
        elif parts[0] == "RESULT":
            res_hex = parts[3]
            res_dec = parts[4]
            if len(parts) > 5:
                extra = " ".join(parts[5:])
    assert res_hex is not None
    return Fraction.from_float(float.fromhex(res_hex)), res_hex, res_dec, extra, entries


def main():
    t_start = time.monotonic()
    script_dir = os.path.dirname(os.path.abspath(__file__))
    cpp_src = os.path.join(script_dir, "verify_tm.cpp")

    print("=== PC-90642 Verification (release_v1: 0 < u <= 10^-4) ===")
    check_ground_states()
    check_lemma_b1()
    check_lemma_b2()
    check_bounded_component_lemma()

    cxx = os.environ.get("CXX", "g++")
    flags = ["-O2", "-std=c++20", "-Wall", "-Wextra", "-Werror",
             "-frounding-math", "-ffp-contract=off", "-fno-fast-math"]
    if platform.machine().lower() in ("x86_64", "amd64", "i386", "i686"):
        flags.append("-mfpmath=sse")

    z_num, z_den = 21, 128
    z0 = Fraction(z_num, z_den)

    with tempfile.TemporaryDirectory() as tmpd:
        exe = os.path.join(tmpd, "verify_tm")
        print(f"Compiling verify_tm.cpp with {cxx} {' '.join(flags)} ...")
        comp = subprocess.run([cxx] + flags + [cpp_src, "-o", exe],
                              capture_output=True, text=True, check=False)
        if comp.returncode != 0:
            print("COMPILATION FAILED:\n" + comp.stderr, file=sys.stderr)
            print("NOT VERIFIED")
            sys.exit(1)
        print("[PASS] 5a. Compiled verify_tm.cpp cleanly (zero warnings, -Werror).")

        # 5b. Brute-force cross-checks for Z_in
        bf_cases = [
            (3, 4, (1, 1, 2, 2)),
            (4, 4, (1, 2, 2, 2)),
            (4, 5, (1, 2, 2, 2)),  # y1 = H-3 (exercises cy1+2 == H-1 drop branch)
            (4, 5, (2, 2, 2, 3)),  # y1 = H-2 (exercises base_f == 4 branch)
            (5, 4, (1, 3, 2, 2)),
            (5, 5, (2, 2, 2, 2)),
            (5, 5, (1, 2, 2, 3)),
        ]
        cache_A = {}
        for W, H, core in bf_cases:
            if (W, H) not in cache_A:
                cache_A[(W, H)] = brute_A(W, H)
                # Also check unfiltered "all" at z0
                ex_all = sum(z0 ** e for e, _, _ in cache_A[(W, H)])
                lo_a, *_ = run_tm(exe, "down", z_num, z_den, "all", W, H)
                hi_a, *_ = run_tm(exe, "up", z_num, z_den, "all", W, H)
                assert lo_a <= ex_all <= hi_a, (W, H, float(lo_a), float(ex_all), float(hi_a))
            cx0, cx1, cy0, cy1 = core
            ex = sum(
                z0 ** e for e, defs, _ in cache_A[(W, H)]
                if any(cx0 <= x <= cx1 and cy0 <= y <= cy1 for x, y in defs)
            )
            lo, *_ = run_tm(exe, "down", z_num, z_den, "core", W, H, cx0, cx1, cy0, cy1)
            hi, *_ = run_tm(exe, "up", z_num, z_den, "core", W, H, cx0, cx1, cy0, cy1)
            assert lo <= ex <= hi, (W, H, core, float(lo), float(ex), float(hi))
        # Check 5x5 counts at z=0 and z=1 (and kappa=4883 with exact corner condition)
        assert sum(1 for e, _, _ in cache_A[(5, 5)] if e == 0) == 10
        assert sum(1 for _, _, cok in cache_A[(5, 5)] if cok) == 4883
        lo0, *_ = run_tm(exe, "down", 0, 1, "all", 5, 5)
        hi0, *_ = run_tm(exe, "up", 0, 1, "all", 5, 5)
        assert lo0 == hi0 == 10
        lo1, *_ = run_tm(exe, "down", 1, 1, "all", 5, 5)
        hi1, *_ = run_tm(exe, "up", 1, 1, "all", 5, 5)
        assert lo1 == hi1 == len(cache_A[(5, 5)]) == 5864
        print("[PASS] 5b. Exact-Fraction brute-force check of Z_in (7 core cases, 5 all cases, 5x5 kappa=4883).")

        # 5c. Brute-force cross-checks for M_1 (every single tau in Sigma_W)
        for W, H in ((3, 3), (4, 3), (3, 4), (4, 4), (5, 3)):
            ex_map = brute_M1_all(W, H, z0)
            lo_m, _, _, _, lo_e = run_tm(exe, "down", z_num, z_den, "m1_all", W, H)
            hi_m, _, _, _, hi_e = run_tm(exe, "up", z_num, z_den, "m1_all", W, H)
            assert set(ex_map.keys()) == set(lo_e.keys()) == set(hi_e.keys())
            for tau, ex_v in ex_map.items():
                assert lo_e[tau] <= ex_v <= hi_e[tau], (W, H, tau)
            assert lo_m <= max(ex_map.values()) <= hi_m
        print("[PASS] 5c. Exact-Fraction brute-force check of M_1 for every tau on (3,3),(4,3),(3,4),(4,4),(5,3).")

        # 5d. Independent exact-Fraction full-row DP on (6,6), (6,7), and M_1(6,6)
        for W, H, core in ((6, 6, (2, 3, 2, 3)), (6, 7, (1, 2, 2, 3)), (7, 6, (2, 3, 2, 3))):
            ex = exact_row_dp_zin(W, H, z0, core)
            lo, *_ = run_tm(exe, "down", z_num, z_den, "core", W, H, *core)
            hi, *_ = run_tm(exe, "up", z_num, z_den, "core", W, H, *core)
            assert lo <= ex <= hi and lo < hi, (W, H, core)
        ex_m1_6 = exact_row_dp_m1(6, 6, z0)
        lo_m6, _, _, _, lo_e6 = run_tm(exe, "down", z_num, z_den, "m1_all", 6, 6)
        hi_m6, _, _, _, hi_e6 = run_tm(exe, "up", z_num, z_den, "m1_all", 6, 6)
        assert len(ex_m1_6) == 157
        for tau, ex_v in ex_m1_6.items():
            assert lo_e6[tau] <= ex_v <= hi_e6[tau], ("m1_6", tau)
        assert lo_m6 < max(ex_m1_6.values()) < hi_m6
        # D_4 symmetry check on (7, 8) vs (8, 7) (transpose swaps x and y)
        lo_s1, *_ = run_tm(exe, "down", z_num, z_den, "core", 7, 8, 2, 3, 2, 4)
        hi_s1, *_ = run_tm(exe, "up", z_num, z_den, "core", 7, 8, 2, 3, 2, 4)
        lo_s2, *_ = run_tm(exe, "down", z_num, z_den, "core", 8, 7, 2, 4, 2, 3)
        hi_s2, *_ = run_tm(exe, "up", z_num, z_den, "core", 8, 7, 2, 4, 2, 3)
        assert lo_s1 <= hi_s2 and lo_s2 <= hi_s1
        # Vertical reflection of [2,3]x[2,4] in 7x8 is [2,3]x[3,5]
        lo_s3, *_ = run_tm(exe, "down", z_num, z_den, "core", 7, 8, 2, 3, 3, 5)
        hi_s3, *_ = run_tm(exe, "up", z_num, z_den, "core", 7, 8, 2, 3, 3, 5)
        assert lo_s1 <= hi_s3 and lo_s3 <= hi_s1
        print("[PASS] 5d. Independent exact-Fraction full-row DP on (6,6),(6,7),(7,6) and all 157 entries of M_1(6,6); D_4 symmetry on 7x8.")

        # 6. Five production certified quantities at z_0 = 21/128 (s = 6, 3s = 18)
        print(f"\n--- 6. Certified DP bounds at z_0 = {z_num}/{z_den} = {float(z0):.7f} (s = 6, 3s = 18) ---")
        prod_specs = [
            ("M_1(6, 6)",  "m1",   (6, 6),              Fraction(3, 2)),
            ("M_1(12, 6)", "m1",   (12, 6),             Fraction(3, 2)),
            ("M_1(18, 6)", "m1",   (18, 6),             Fraction(3, 2)),
            ("Z_ctr",      "core", (18, 18, 8, 8, 8, 8), Fraction(12, 10**7)),
            ("Z_core",     "core", (18, 18, 6, 11, 6, 11), Fraction(7, 10**5)),
        ]
        hi_vals = {}
        for name, mode, args, cap in prod_specs:
            t0 = time.monotonic()
            lo, lo_hex, lo_dec, _, _ = run_tm(exe, "down", z_num, z_den, mode, *args)
            hi, hi_hex, hi_dec, extra, _ = run_tm(exe, "up", z_num, z_den, mode, *args)
            dt = time.monotonic() - t0
            assert lo < hi, (name, lo_hex, hi_hex)
            rel_w = float((hi - lo) / hi)
            assert rel_w < 1e-11, (name, rel_w)
            assert hi <= cap, f"{name}: hi={hi_dec} exceeds cap={float(cap)}"
            hi_vals[name] = hi
            print(f"  {name:10s}: lo = {lo_hex} ({lo_dec})")
            print(f"              hi = {hi_hex} ({hi_dec})  <= {cap}  [rel_width={rel_w:.2e}, {dt:.1f}s] {extra}".rstrip())
            sys.stdout.flush()

    # Check |Sigma_W| counts quoted in Section 7.1 of PROOF.md
    n0, n1, n2 = 1, 1, 1
    sig_sz = [1, 3]
    for _ in range(2, 19):
        n0, n1, n2 = n1, n0 + n1 + n2, n1 + n2
        sig_sz.append(n0 + n1 + n2)
    assert (sig_sz[6], sig_sz[12], sig_sz[18]) == (157, 20216, 2601899)
    assert max(sig_sz[k] * sig_sz[18 - k] for k in range(19)) == 3473862

    # 7. Exact rational verification of every final inequality in PROOF.md
    print("\n--- 7. Exact rational verification of proof inequalities ---")
    M_bar = Fraction(3, 2)
    Z_ctr_bar = Fraction(12, 10**7)   # 1.2e-6
    Z_core_bar = Fraction(7, 10**5)   # 7e-5
    assert max(hi_vals["M_1(6, 6)"], hi_vals["M_1(12, 6)"], hi_vals["M_1(18, 6)"]) <= M_bar
    assert hi_vals["Z_ctr"] <= Z_ctr_bar
    assert hi_vals["Z_core"] <= Z_core_bar
    assert 0 < z0 <= Fraction(1, 2)

    ring_bar = M_bar ** 8
    assert ring_bar == Fraction(6561, 256) < 26
    w_bar = Fraction(18, 10000)       # 0.0018
    w0_bar = Fraction(31, 10**6)      # 3.1e-5
    assert Z_core_bar * ring_bar <= w_bar
    assert Z_ctr_bar * ring_bar <= w0_bar
    print(f"  M_bar^8 = {ring_bar} = {float(ring_bar):.8f}")
    print(f"  Z_core_bar * M_bar^8 = {Z_core_bar * ring_bar} <= {w_bar} = {float(w_bar)}")
    print(f"  Z_ctr_bar  * M_bar^8 = {Z_ctr_bar * ring_bar} <= {w0_bar} = {float(w0_bar)}")

    # BFS-tree fixed point for KP condition: w * (1 + x)^95 <= w / (1 - 95x) <= x
    x = Fraction(1, 400)
    assert 95 * x < 1 and 96 * x < 1
    assert (1 + x) ** 95 <= Fraction(1, 1 - 95 * x)
    assert w_bar / (1 - 95 * x) <= x
    assert (1 + x) ** 96 <= Fraction(1, 1 - 96 * x) == Fraction(25, 19)
    alpha = Fraction(1, 2500)  # 4e-4
    kp_lhs = 9 * w0_bar * Fraction(25, 19)
    assert kp_lhs <= alpha
    print(f"  x = {x}: w_bar/(1-95x) = {w_bar/(1-95*x)} <= {x}; 9*w0_bar*(25/19) = {kp_lhs} ({float(kp_lhs):.6e}) <= alpha = {alpha}")

    # Boundary-error constant: 2*24 + (4/45)*16 = 48 + 64/45 <= 50; 50 + 9 = 59
    assert 2 * 24 + Fraction(4, 45) * 16 == Fraction(2224, 45) <= 50
    assert 50 + 9 == 59

    # Activity threshold: for all 0 < u <= 10^-4, u^(1/5) * exp(59*alpha) <= z0
    # Using exp(t) <= 1/(1-t) for 0 <= t < 1, suffices 10^-4 <= (z0 * (1 - 59*alpha))^5.
    t = 59 * alpha
    assert 0 < t < 1
    z_eff = z0 * (1 - t)
    assert z_eff == Fraction(51261, 320000) > Fraction(4, 25)
    assert Fraction(4, 25) ** 5 == Fraction(1024, 9765625) > Fraction(1, 10000)
    assert z_eff ** 5 > Fraction(1, 10000)
    print(f"  z0*(1 - 59*alpha) = {z_eff} ({float(z_eff):.9f}) > 4/25 = 0.16; (4/25)^5 = {float(Fraction(4,25)**5):.9e} > 1e-4")

    # Occupation-probability bound:
    # For all m >= 1, 3*(32*m + 2) <= 102*m <= 204*(4/3)^(m-1).
    for m in range(1, 10):
        assert 3 * (32 * m + 2) <= 102 * m
        assert m <= 2 * Fraction(4, 3) ** (m - 1)
    # (For m >= 3, (m+1)/m <= 4/3, so induction holds for all m >= 1.)
    w_tilt = Fraction(4, 3) * w_bar
    y = Fraction(1, 250)
    assert 95 * y < 1 and 96 * y < 1
    assert (1 + y) ** 95 <= Fraction(1, 1 - 95 * y)
    assert w_tilt / (1 - 95 * y) <= y
    assert (1 + y) ** 96 <= Fraction(1, 1 - 96 * y) == Fraction(125, 77)
    eps_bound = 204 * w0_bar * Fraction(125, 77)
    assert eps_bound < Fraction(1, 50) < Fraction(1, 4)
    # Also compute tighter bound directly from the exact (1+y)^96 and unrounded hi_vals
    M_hi = max(hi_vals["M_1(6, 6)"], hi_vals["M_1(12, 6)"], hi_vals["M_1(18, 6)"])
    w0_hi = hi_vals["Z_ctr"] * (M_hi ** 8)
    w_hi = hi_vals["Z_core"] * (M_hi ** 8)
    assert Fraction(4, 3) * w_hi * (1 + y) ** 95 <= y
    eps_tight = 204 * w0_hi * (1 + y) ** 96
    assert eps_tight < Fraction(1, 100)
    print(f"  y = {y}: (4/3)*w_bar/(1-95y) = {w_tilt/(1-95*y)} <= {y}")
    print(f"  P(X(v) != X^(q)(v)) <= 204*w0_bar*(125/77) = {eps_bound} ({float(eps_bound):.6f}) < 1/50 < 1/4")
    print(f"  (using exact hi_vals and (1+y)^96: <= {float(eps_tight):.6f})")

    # Also double-check exact (1+x)^95, (1+y)^95 directly with unrounded hi_vals
    assert w_hi * (1 + x) ** 95 <= x
    assert 9 * w0_hi * (1 + x) ** 96 <= alpha

    elapsed = time.monotonic() - t_start
    print(f"\nAll checks passed in {elapsed:.1f}s.")
    print("VERIFIED")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        import traceback
        traceback.print_exc()
        print("NOT VERIFIED")
        sys.exit(1)
