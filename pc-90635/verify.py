#!/usr/bin/env python3
"""Standalone offline verifier for PC-90635 (p_th >= 1.01e-3, Milestones 1-4).

Uses ONLY the Python 3 standard library (collections, fractions, sys; requires
Python 3.10+ for int.bit_count). Run with: python3 -I -B verify.py
Zero floating-point arithmetic, zero assert statements (every check calls
check(), raising RuntimeError even under python3 -O), and zero randomness
(Check 5 uses a deterministic 64-bit integer LCG for simulation tests only).

Checks:
  1. Exact 14-row X-fault propagation table and FCC supports U(l) of the
     infinite periodic rotated surface code circuit (arXiv:2602.20238v2,
     SI S1, Eqs. (S6)-(S9) with the Z-CNOT target subscript corrected from
     f_X to f_Z), X/Z commutation, telescoping logical-Z parity, and the
     21 nontrivial single-qubit wire outputs per unit cell.
  2. Exact finite-patch injection (both 14-type gate and 21-type wire),
     e_fin == e_inf cap D, logical-Z parity, Z-commutation, 1q == 2q graph,
     dist(B_L, B_R) == d, |B_L| == |B_R| == ((d+1)/2)*(R_max+1), induced
     FCC subgraph (realized in rounds 0..R_max-1 without init/finalMZ),
     all-pairs isometry for d in {3, 5, 7} (both R_max = d and R_max = d-1),
     and B_FCC(r), S_FCC(r) = 10*r^2 + 2 for r = 0..12.
  3. Edge multiplicities xi, 14-functional max_fp, exact S1, S2, S3 canonical
     support-shape enumeration, non-backtracking walk DP W_walk(4..12),
     wrap-free odd-width FCC bitmask transition upper bounds (with bit-plane
     accumulation), and direct brute-force cross-checks.
  4. Exact zero-float dyadic (scale 2^80) supersolution verification of
     Phi(E*) <=_dom E* and exm + M Z* <= Z*, plus exact Fraction verification
     of the finite-size prefactor C, for both the 14-location gate-level
     circuit and the 21-location single-qubit-wire convention.
  5. Deterministic UF simulator checks (V U E and independent 0/1/2-counter
     union-find, shared-boundary equivalence, Lemma 3(1d) parity-0 boundary
     clusters, dual feasibility, peeled-correction contrapositive, Lemma 4
     Steiner-free M* + Voronoi witness, and Lemma 5 minimal-tree reduction).
"""

from collections import defaultdict, deque
from fractions import Fraction
import sys


def check(cond, msg="verification check failed"):
    if not cond:
        raise RuntimeError(msg)


def fmt_dec_ceil(num, den, digits=6):
    """Format nonnegative rational num/den rounded UP to `digits` decimal places (no float)."""
    check(num >= 0 and den > 0, "fmt_dec_ceil domain")
    scale = 10 ** digits
    q = (num * scale + den - 1) // den
    ip, fp = divmod(q, scale)
    return f"{ip}.{fp:0{digits}d}"


class LCG:
    """Deterministic 64-bit integer PRNG (Check 5 simulations only)."""

    def __init__(self, seed):
        self.s = seed & ((1 << 64) - 1)

    def next_u32(self):
        self.s = (self.s * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        return self.s >> 32

    def randrange(self, n):
        return self.next_u32() % n

    def randint(self, a, b):
        return a + self.randrange(b - a + 1)


# Doubled integer coordinates: data (x, y) -> (2x, 2y), face (x+1/2, y+1/2) -> (2x+1, 2y+1).
E_LT = (-1, 1)
E_LB = (-1, -1)
E_RT = (1, 1)
E_RB = (1, -1)
X_ORD = (E_LT, E_LB, E_RT, E_RB)
Z_ORD = (E_LT, E_RT, E_LB, E_RB)
ALL_OFFS = (E_LT, E_LB, E_RT, E_RB)

FCC_STEPS = tuple(
    (dx, dy, dz)
    for dx in (-1, 0, 1)
    for dy in (-1, 0, 1)
    for dz in (-1, 0, 1)
    if abs(dx) + abs(dy) + abs(dz) == 2
)
# Doubled 14 linear functionals: 2 * f(X, Y, Z) for f in F_14.
FUNCS_2 = tuple(
    [(2 * s, 0, 0) for s in (-1, 1)]
    + [(0, 2 * s, 0) for s in (-1, 1)]
    + [(0, 0, 2 * s) for s in (-1, 1)]
    + [(a, b, c) for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)]
)


def fd(a, b):
    ax = a[0] - b[0]
    if ax < 0:
        ax = -ax
    ay = a[1] - b[1]
    if ay < 0:
        ay = -ay
    az = a[2] - b[2]
    if az < 0:
        az = -az
    m = ax if ax >= ay else ay
    if az > m:
        m = az
    h = (ax + ay + az) >> 1
    return h if h > m else m


def is_fz_inf(p):
    if p[0] % 2 != 1 or p[1] % 2 != 1:
        return False
    return (((p[0] - 1) // 2) + ((p[1] - 1) // 2)) % 2 == 0


def is_fx_inf(p):
    if p[0] % 2 != 1 or p[1] % 2 != 1:
        return False
    return (((p[0] - 1) // 2) + ((p[1] - 1) // 2)) % 2 == 1


def face_xy(p):
    return ((p[0] - 1) // 2, (p[1] - 1) // 2)


def data_xy(p):
    return (p[0] // 2, p[1] // 2)


def fcc(fz, r):
    x, y = face_xy(fz)
    check((x + y) % 2 == 0, "fcc parity")
    return (y + r, x, r)


def prop_inf_x(init_r, init_s, init_q):
    """Propagate an X-type fault in the infinite periodic circuit."""
    xs = set(init_q)
    m0 = set()
    if init_s < 5:
        for s in range(init_s + 1, 5):
            nf = set()
            for kind, pos in xs:
                if kind == "X":
                    ox, oy = X_ORD[s - 1]
                    nf ^= {("D", (pos[0] + ox, pos[1] + oy))}
                elif kind == "D":
                    ox, oy = Z_ORD[s - 1]
                    fz = (pos[0] - ox, pos[1] - oy)
                    if is_fz_inf(fz):
                        nf ^= {("Z", fz)}
            xs ^= nf
        m0 = {pos for kind, pos in xs if kind == "Z"}
    dx_set = {pos for kind, pos in xs if kind == "D"}
    m1 = set()
    for q in dx_set:
        for ox, oy in ALL_OFFS:
            fz = (q[0] - ox, q[1] - oy)
            if is_fz_inf(fz):
                m1 ^= {fz}
    dets = {(fz, init_r) for fz in m0} | {(fz, init_r + 1) for fz in (m0 ^ m1)}
    return frozenset(dets), frozenset(dx_set)


def check_1_infinite_table():
    print("[1] Checking infinite periodic circuit (14 gate types, 21 wire types)...")
    fz = (1, 1)
    fx = (1, -1)
    q0 = (0, 0)
    q1 = (0, -2)

    for q in (q0, q1):
        for s in range(4):
            pfz = (q[0] - Z_ORD[s][0], q[1] - Z_ORD[s][1])
            pfx = (q[0] - X_ORD[s][0], q[1] - X_ORD[s][1])
            check(is_fz_inf(pfz) ^ is_fx_inf(pfx), "unique CNOT partner")

    dt_rx, dx_rx = prop_inf_x(0, 0, [("X", fx)])
    check(len(dt_rx) == 0 and len(dx_rx) == 4, "RX commutation")
    zs = {("Z", fz)}
    for s in range(4):
        nf = set()
        for kind, pos in zs:
            if kind == "Z":
                ox, oy = Z_ORD[s]
                nf ^= {("D", (pos[0] + ox, pos[1] + oy))}
            elif kind == "D":
                ox, oy = X_ORD[s]
                pfx = (pos[0] - ox, pos[1] - oy)
                if is_fx_inf(pfx):
                    nf ^= {("X", pfx)}
        zs ^= nf
    check(not any(k == "X" for k, _ in zs), "RZ Z-commutation")
    check(len([p for k, p in zs if k == "D"]) == 4, "RZ Z-support")

    specs = [
        ("RZ", 0, [[("Z", fz)]]),
        ("MZ", 4, [[("Z", fz)]]),
        ("idle0_q0", 0, [[("D", q0)]]),
        ("idle5_q0", 5, [[("D", q0)]]),
        ("idle0_q1", 0, [[("D", q1)]]),
        ("idle5_q1", 5, [[("D", q1)]]),
    ]
    for s in (1, 2, 3, 4):
        q = (fz[0] + Z_ORD[s - 1][0], fz[1] + Z_ORD[s - 1][1])
        specs.append((f"CX_Z_{s}", s, [[("D", q)], [("Z", fz)], [("D", q), ("Z", fz)]]))
    for s in (1, 2, 3, 4):
        q = (fx[0] + X_ORD[s - 1][0], fx[1] + X_ORD[s - 1][1])
        specs.append((f"CX_X_{s}", s, [[("X", fx)], [("D", q)], [("X", fx), ("D", q)]]))

    expected_table = {
        "RZ": [frozenset({(0, 0, 0), (0, 0, 1)})],
        "MZ": [frozenset({(0, 0, 0), (0, 0, 1)})],
        "idle0_q0": [frozenset({(-1, -1, 0), (0, 0, 0)})],
        "idle5_q0": [frozenset({(-1, -1, 1), (0, 0, 1)})],
        "idle0_q1": [frozenset({(-1, -1, 0), (0, -2, 0)})],
        "idle5_q1": [frozenset({(-1, -1, 1), (0, -2, 1)})],
        "CX_X_1": [
            frozenset({(-1, -1, 0), (0, 0, 0)}),
            frozenset({(-1, -1, 0), (0, 0, 0)}),
            frozenset(),
        ],
        "CX_X_4": [
            frozenset(),
            frozenset({(0, -2, 1), (1, -1, 1)}),
            frozenset({(0, -2, 1), (1, -1, 1)}),
        ],
        "CX_Z_1": [
            frozenset({(-1, 1, 0), (0, 0, 1)}),
            frozenset({(0, 0, 0), (0, 0, 1)}),
            frozenset({(-1, 1, 0), (0, 0, 0)}),
        ],
        "CX_Z_2": [
            frozenset({(0, 0, 1), (1, 1, 0)}),
            frozenset({(0, 0, 0), (0, 0, 1)}),
            frozenset({(0, 0, 0), (1, 1, 0)}),
        ],
        "CX_Z_3": [
            frozenset({(-1, -1, 1), (0, 0, 1)}),
            frozenset({(0, 0, 0), (0, 0, 1)}),
            frozenset({(-1, -1, 1), (0, 0, 0)}),
        ],
        "CX_Z_4": [
            frozenset({(0, 0, 1), (1, -1, 1)}),
            frozenset({(0, 0, 0), (0, 0, 1)}),
            frozenset({(0, 0, 0), (1, -1, 1)}),
        ],
        "CX_X_2": [
            frozenset({(0, -2, 1), (0, 0, 0)}),
            frozenset({(-1, -1, 0), (0, -2, 1)}),
            frozenset({(-1, -1, 0), (0, 0, 0)}),
        ],
        "CX_X_3": [
            frozenset({(0, -2, 1), (1, -1, 1)}),
            frozenset({(0, 0, 0), (1, -1, 1)}),
            frozenset({(0, -2, 1), (0, 0, 0)}),
        ],
    }
    expected_supports = {
        "RZ": ((0, 0, 0), (1, 0, 1)),
        "MZ": ((0, 0, 0), (1, 0, 1)),
        "idle0_q0": ((-1, -1, 0), (0, 0, 0)),
        "idle5_q0": ((0, -1, 1), (1, 0, 1)),
        "idle0_q1": ((-2, 0, 0), (-1, -1, 0)),
        "idle5_q1": ((-1, 0, 1), (0, -1, 1)),
        "CX_X_1": ((-1, -1, 0), (0, 0, 0)),
        "CX_X_4": ((-1, 0, 1), (0, 1, 1)),
        "CX_Z_1": ((0, 0, 0), (1, -1, 0), (1, 0, 1)),
        "CX_Z_2": ((0, 0, 0), (1, 0, 1), (1, 1, 0)),
        "CX_Z_3": ((0, -1, 1), (0, 0, 0), (1, 0, 1)),
        "CX_Z_4": ((0, 0, 0), (0, 1, 1), (1, 0, 1)),
        "CX_X_2": ((-1, -1, 0), (-1, 0, 1), (0, 0, 0)),
        "CX_X_3": ((-1, 0, 1), (0, 0, 0), (0, 1, 1)),
    }

    gate_locs = []
    wire_locs = []
    n_single = 0
    n_tri = 0
    for name, s, subs in specs:
        uniq = set()
        got_rows = []
        for wi, sub in enumerate(subs):
            dt, dx = prop_inf_x(0, s, sub)
            got_rows.append(frozenset((face_xy(p)[0], face_xy(p)[1], rr) for p, rr in dt))
            check(len(dt) in (0, 2), "fault weight")
            for c in range(-3, 4):
                lhs = sum(1 for q in dx if data_xy(q)[0] == c) % 2
                rhs = sum(1 for (p, _) in dt if face_xy(p)[0] < c) % 2
                check(lhs == rhs, "telescoping parity")
            if len(dt) == 2:
                u, v = sorted(dt)
                cu, cv = fcc(*u), fcc(*v)
                check((cv[0] - cu[0], cv[1] - cu[1], cv[2] - cu[2]) in FCC_STEPS, "FCC step")
                check(u[1] in (0, 1) and v[1] in (0, 1), "round support")
                edge = (cu, cv) if cu < cv else (cv, cu)
                uniq.add(edge)
                if len(sub) == 1:
                    wire_locs.append((f"{name}_w{wi}", [edge], list(edge)))
            elif len(sub) == 1:
                check(name == "CX_X_4" and sub[0][0] == "X", "only trivial wire is CX_X_4 f_X")
        check(got_rows == expected_table[name], f"table mismatch for {name}")
        es = sorted(uniq)
        supp = tuple(sorted({p for e in es for p in e}))
        check(supp == expected_supports[name], f"support mismatch for {name}: {supp}")
        check(max(fd(a, b) for a in supp for b in supp) == 1, f"diam != 1 for {name}")
        if len(es) == 1:
            check(len(supp) == 2, "single-edge support size")
            n_single += 1
        else:
            check(len(es) == 3 and len(supp) == 3, "triangle support size")
            n_tri += 1
        gate_locs.append((name, es, list(supp)))

    check(n_single == 8 and n_tri == 6 and len(gate_locs) == 14, "gate counts")
    check(len(wire_locs) == 21, "wire counts")
    print(f"    PASS: {n_single} single-edge + {n_tri} triangle = 14 gate types, "
          f"{len(wire_locs)} nontrivial wire types/cell.")
    return gate_locs, wire_locs


def build_finite_patch(d, rounds, include_final_mz=True):
    check(d >= 3 and d % 2 == 1 and rounds >= 1, "patch params")
    data_set = {(2 * x, 2 * y) for x in range(d) for y in range(d)}
    fx_list = (
        [(2 * x + 1, 2 * y + 1) for x in range(d - 1) for y in range(d - 1) if (x + y) % 2 == 1]
        + [(-1, 4 * i + 1) for i in range((d - 1) // 2)]
        + [(2 * d - 1, 4 * i + 3) for i in range((d - 1) // 2)]
    )
    fz_list = (
        [(2 * x + 1, 2 * y + 1) for x in range(d - 1) for y in range(d - 1) if (x + y) % 2 == 0]
        + [(4 * i + 3, -1) for i in range((d - 1) // 2)]
        + [(4 * i + 1, 2 * d - 1) for i in range((d - 1) // 2)]
    )
    check(len(fx_list) == (d * d - 1) // 2 and len(fz_list) == (d * d - 1) // 2, "face counts")
    fx_set, fz_set = set(fx_list), set(fz_list)
    d_set = {(fz, r) for fz in fz_list for r in range(rounds + 1)}

    def prop_fin_x(init_r, init_s, init_q):
        xs = set(init_q)
        m0 = set()
        if init_s < 5:
            for s in range(init_s + 1, 5):
                nf = set()
                for kind, pos in xs:
                    if kind == "X":
                        ox, oy = X_ORD[s - 1]
                        q = (pos[0] + ox, pos[1] + oy)
                        if q in data_set:
                            nf ^= {("D", q)}
                    elif kind == "D":
                        ox, oy = Z_ORD[s - 1]
                        fz = (pos[0] - ox, pos[1] - oy)
                        if fz in fz_set:
                            nf ^= {("Z", fz)}
                xs ^= nf
            m0 = {pos for kind, pos in xs if kind == "Z"}
        dx_set = {pos for kind, pos in xs if kind == "D"}
        m1 = set()
        for q in dx_set:
            for ox, oy in ALL_OFFS:
                fz = (q[0] - ox, q[1] - oy)
                if fz in fz_set:
                    m1 ^= {fz}
        dets = {(fz, init_r) for fz in m0} | {(fz, init_r + 1) for fz in (m0 ^ m1)}
        lz = sum(1 for q in dx_set if q[0] == 0) % 2
        return frozenset(dets), lz

    def q_cell(q):
        qx, qy = data_xy(q)
        return ((qx, qy), "q0") if (qx + qy) % 2 == 0 else ((qx, qy + 1), "q1")

    seen_inf = set()
    seen_wire = set()
    edge_lz = {}
    edges_1q = set()
    edges_1q_core = set()
    edges_2q = set()

    def record(inf_loc, r_fin, s_fin, r_inf, s_inf, subs, is_core):
        check(inf_loc not in seen_inf, "gate injection collision")
        seen_inf.add(inf_loc)
        for sub in subs:
            df, lz = prop_fin_x(r_fin, s_fin, sub)
            di, _ = prop_inf_x(r_inf, s_inf, sub)
            check(df == (di & d_set), "sigma != e_inf cap D")
            if len(sub) == 1:
                wkey = (inf_loc, sub[0][0])
                if inf_loc[2] == "CX_X_4" and sub[0][0] == "X":
                    check(not di and not df and lz == 0, "trivial 22nd wire")
                else:
                    check(wkey not in seen_wire, "wire injection collision")
                    seen_wire.add(wkey)
            if not df:
                check(lz == 0, "empty sigma flipped Z_L")
                continue
            check(len(di) == 2, "e_inf size")
            if df in edge_lz:
                check(edge_lz[df] == lz, "ambiguous logical parity")
            edge_lz[df] = lz
            edges_2q.add(df)
            if len(sub) == 1:
                edges_1q.add(df)
                if is_core:
                    edges_1q_core.add(df)
            xs = sorted(face_xy(p)[0] for p, _ in di)
            if len(df) == 2:
                check(0 <= xs[0] <= xs[1] <= d - 2 and lz == 0, "interior edge")
            else:
                check(xs in ([-1, 0], [d - 2, d - 1]), "boundary edge x")
                check(lz == (1 if xs == [-1, 0] else 0), "boundary edge lz")

    for fx in fx_list:
        qs = [(fx[0] + ox, fx[1] + oy) for ox, oy in ALL_OFFS
              if (fx[0] + ox, fx[1] + oy) in data_set]
        check(sum(1 for q in qs if q[0] == 0) % 2 == 0, "Z_L commutes with X stab")
        check(prop_fin_x(0, 0, [("X", fx)]) == (frozenset(), 0), "finite RX")
        check(prop_fin_x(0, 4, [("X", fx)]) == (frozenset(), 0), "finite MX")
    for fz in fz_list:
        qs = [(fz[0] + ox, fz[1] + oy) for ox, oy in ALL_OFFS
              if (fz[0] + ox, fz[1] + oy) in data_set]
        check(sum(1 for q in qs if q[1] == 0) % 2 == 0, "X_L commutes with Z stab")
        zs = {("Z", fz)}
        for s in range(4):
            nf = set()
            for kind, pos in zs:
                if kind == "Z":
                    q = (pos[0] + Z_ORD[s][0], pos[1] + Z_ORD[s][1])
                    if q in data_set:
                        nf ^= {("D", q)}
                elif kind == "D":
                    pfx = (pos[0] - X_ORD[s][0], pos[1] - X_ORD[s][1])
                    if pfx in fx_set:
                        nf ^= {("X", pfx)}
            zs ^= nf
        check(not any(k == "X" for k, _ in zs), "finite Z-commutation")
        check({pos for k, pos in zs if k == "D"} == set(qs), "finite Z-support")

    for q in sorted(data_set):
        cell, tag = q_cell(q)
        record((cell, -1, f"idle5_{tag}"), 0, 0, -1, 5, [[("D", q)]], False)
        if include_final_mz:
            record((cell, rounds, f"idle0_{tag}"), rounds - 1, 5, rounds, 0, [[("D", q)]], False)
    for r in range(rounds):
        for fz in fz_list:
            cell = face_xy(fz)
            record((cell, r, "RZ"), r, 0, r, 0, [[("Z", fz)]], True)
            record((cell, r, "MZ"), r, 4, r, 4, [[("Z", fz)]], True)
        for q in sorted(data_set):
            cell, tag = q_cell(q)
            record((cell, r, f"idle0_{tag}"), r, 0, r, 0, [[("D", q)]], True)
            record((cell, r, f"idle5_{tag}"), r, 5, r, 5, [[("D", q)]], True)
        for s in (1, 2, 3, 4):
            active = set()
            for fx in fx_list:
                q = (fx[0] + X_ORD[s - 1][0], fx[1] + X_ORD[s - 1][1])
                cx, cy = face_xy(fx)
                cell = (cx, cy + 1)
                if q in data_set:
                    check(("D", q) not in active, "disjoint CNOT X")
                    active.add(("X", fx))
                    active.add(("D", q))
                    record((cell, r, f"CX_X_{s}"), r, s, r, s,
                           [[("X", fx)], [("D", q)], [("X", fx), ("D", q)]], True)
                else:
                    record((cell, r, f"CX_X_{s}"), r, s, r, s, [[("X", fx)]], True)
            for fz in fz_list:
                q = (fz[0] + Z_ORD[s - 1][0], fz[1] + Z_ORD[s - 1][1])
                cell = face_xy(fz)
                if q in data_set:
                    check(("D", q) not in active, "disjoint CNOT Z")
                    active.add(("Z", fz))
                    active.add(("D", q))
                    record((cell, r, f"CX_Z_{s}"), r, s, r, s,
                           [[("D", q)], [("Z", fz)], [("D", q), ("Z", fz)]], True)
                else:
                    record((cell, r, f"CX_Z_{s}"), r, s, r, s, [[("Z", fz)]], True)
            for q in sorted(data_set):
                if ("D", q) not in active:
                    pfz = (q[0] - Z_ORD[s - 1][0], q[1] - Z_ORD[s - 1][1])
                    pfx = (q[0] - X_ORD[s - 1][0], q[1] - X_ORD[s - 1][1])
                    if is_fz_inf(pfz):
                        check(pfz not in fz_set, "idleD Z")
                        inf_loc = (face_xy(pfz), r, f"CX_Z_{s}")
                    else:
                        check(is_fx_inf(pfx) and pfx not in fx_set, "idleD X")
                        cx, cy = face_xy(pfx)
                        inf_loc = ((cx, cy + 1), r, f"CX_X_{s}")
                    record(inf_loc, r, s, r, s, [[("D", q)]], True)

    check(edges_1q == edges_2q and edges_1q_core == edges_2q, "1q/core/2q graph equality")

    d_list = sorted(d_set)
    vid = {v: i for i, v in enumerate(d_list)}
    n_d = len(d_list)
    bl, br = set(), set()
    edges = []
    edge_keys = []
    nxt = n_d
    for df, lz in sorted(edge_lz.items(), key=lambda kv: sorted(kv[0])):
        edge_keys.append(df)
        if len(df) == 2:
            u, v = sorted(df)
            edges.append((vid[u], vid[v]))
        else:
            u = next(iter(df))
            b = nxt
            nxt += 1
            (bl if lz == 1 else br).add(b)
            edges.append((vid[u], b))

    exp_bdy = ((d + 1) // 2) * (rounds + 1)
    check(len(bl) == exp_bdy and len(br) == exp_bdy, "boundary leaf count")
    adj = [[] for _ in range(nxt)]
    d_adj = [[] for _ in range(n_d)]
    int_edges = set()
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
        if u < n_d and v < n_d:
            d_adj[u].append(v)
            d_adj[v].append(u)
            int_edges.add((u, v) if u < v else (v, u))
    dist = {b: 0 for b in bl}
    dq = deque(sorted(bl))
    while dq:
        u = dq.popleft()
        for v in adj[u]:
            if v not in dist:
                dist[v] = dist[u] + 1
                dq.append(v)
    min_dist = min(dist[b] for b in br)
    max_deg = max(len(a) for a in adj)
    check(min_dist == d and max_deg <= 12, "distance/degree")

    d_fcc = [fcc(*v) for v in d_list]
    fcc_to_i = {pt: i for i, pt in enumerate(d_fcc)}
    for u, (px, py, pz) in enumerate(d_fcc):
        check((px + py + pz) % 2 == 0 and 0 <= py <= d - 2 and 0 <= pz <= rounds
              and -1 <= px - pz <= d - 1, "phi_inf(D) box")
        for dx, dy, dz in FCC_STEPS:
            v = fcc_to_i.get((px + dx, py + dy, pz + dz))
            if v is not None:
                check(((u, v) if u < v else (v, u)) in int_edges, "induced FCC edge")
    if d <= 7:
        for s in range(n_d):
            ds = [-1] * n_d
            ds[s] = 0
            dq = deque([s])
            while dq:
                u = dq.popleft()
                for v in d_adj[u]:
                    if ds[v] == -1:
                        ds[v] = ds[u] + 1
                        dq.append(v)
            ps = d_fcc[s]
            for t in range(n_d):
                check(ds[t] == fd(ps, d_fcc[t]), "FCC isometry")
    return {
        "nV": nxt, "D": set(range(n_d)), "BL": bl, "BR": br, "edges": edges,
        "edge_keys": edge_keys, "d_fcc": d_fcc, "n_locs": len(seen_inf),
        "n_wires": len(seen_wire), "max_deg": max_deg, "min_dist": min_dist,
    }


def check_2_finite_patches():
    print("[2] Checking finite patches, induced FCC isometry, and B_FCC/S_FCC...")
    for r in range(13):
        cnt = sum(
            1 for x in range(-r, r + 1) for y in range(-r, r + 1) for z in range(-r, r + 1)
            if (x + y + z) % 2 == 0 and fd((0, 0, 0), (x, y, z)) <= r
        )
        exp_b = (10 * r**3 + 15 * r**2 + 11 * r + 3) // 3
        check(cnt == exp_b, f"B_FCC({r})")
        if r >= 1:
            prev_b = (10 * (r - 1)**3 + 15 * (r - 1)**2 + 11 * (r - 1) + 3) // 3
            check(exp_b - prev_b == 10 * r * r + 2, f"S_FCC({r})")
    patches = {}
    for d in (3, 5, 7, 9, 11):
        p = build_finite_patch(d, d, True)
        patches[d] = p
        iso_tag = "all-pairs-iso" if d <= 7 else "induced"
        if d <= 7:
            build_finite_patch(d, d - 1, False)
            iso_tag += "+Rmax=d-1"
        print(f"    d={d:2d}: PASS |D|={len(p['D']):4d}, |E|={len(p['edges']):4d}, "
              f"|BL|=|BR|={len(p['BL']):2d}, |locs|={p['n_locs']:4d}, "
              f"|wires|={p['n_wires']:5d}, dist={p['min_dist']}, {iso_tag}")
    print("    PASS: B_FCC(r) and S_FCC(r) = 10*r^2 + 2 verified for r = 0..12.")
    return patches


# --- Odd-width half-size FCC bitmask grid and exact bit-plane arithmetic ---

class Grid:
    """Injective bit-packing of [-O, O]^3 cap Lambda using odd stride W = 2*O + 1.

    For (x, y, z) in Lambda, raw = (x+O)*W^2 + (y+O)*W + (z+O) has parity O mod 2,
    so idx = raw >> 1 is injective on [-O, O]^3 cap Lambda, and shifting by any
    (dx, dy, dz) in Lambda shifts idx by (dx*W^2 + dy*W + dz) >> 1 with zero
    wrap-around whenever all shifted coordinates remain in [-O, O].
    """

    def __init__(self, o_rad, max_r):
        check(max_r <= o_rad, "Grid max_r > O")
        self.O = o_rad
        self.W = 2 * o_rad + 1
        self.W2 = self.W * self.W
        self.ball = [0] * (max_r + 1)
        self.shell = [0] * (max_r + 1)
        for x in range(-max_r, max_r + 1):
            for y in range(-max_r, max_r + 1):
                for z in range(-max_r, max_r + 1):
                    if (x + y + z) & 1:
                        continue
                    d = fd((0, 0, 0), (x, y, z))
                    if d <= max_r:
                        self.shell[d] |= 1 << self.idx(x, y, z)
        self.ball[0] = self.shell[0]
        check(self.ball[0].bit_count() == 1, "B(0)")
        for r in range(1, max_r + 1):
            check(self.shell[r].bit_count() == 10 * r * r + 2, f"S({r})")
            self.ball[r] = self.ball[r - 1] | self.shell[r]

    def idx(self, x, y, z):
        o = self.O
        return ((x + o) * self.W2 + (y + o) * self.W + (z + o)) >> 1

    def shift_of(self, x, y, z):
        return (x * self.W2 + y * self.W + z) >> 1

    def sh(self, m, dx, dy, dz):
        s = (dx * self.W2 + dy * self.W + dz) >> 1
        return (m << s) if s >= 0 else (m >> (-s))

    def dilate(self, m, u_set, sign=1):
        out = 0
        w2, w = self.W2, self.W
        for x, y, z in u_set:
            s = (sign * (x * w2 + y * w + z)) >> 1
            out |= (m << s) if s >= 0 else (m >> (-s))
        return out

    def pts_of(self, m):
        o, w, w2 = self.O, self.W, self.W2
        par = o & 1
        out = []
        while m:
            lb = m & -m
            raw = ((lb.bit_length() - 1) << 1) | par
            x, rem = divmod(raw, w2)
            y, z = divmod(rem, w)
            out.append((x - o, y - o, z - o))
            m ^= lb
        return out


def planes_add(planes, mask, mult):
    """Exact bitwise ripple-carry addition of `mult` at every set bit of `mask`."""
    b = 0
    while mult:
        if mult & 1:
            c = mask
            j = b
            while c:
                while j >= len(planes):
                    planes.append(0)
                pj = planes[j]
                planes[j] = pj ^ c
                c = pj & c
                j += 1
        mult >>= 1
        b += 1


def planes_sum(planes, keep):
    """Exact sum of H[i] over all bit positions i with keep bit i == 1."""
    tot = 0
    for b, pl in enumerate(planes):
        if pl:
            tot += (pl & keep).bit_count() << b
    return tot


def planes_total(planes):
    tot = 0
    for b, pl in enumerate(planes):
        if pl:
            tot += pl.bit_count() << b
    return tot


def planes_or_shifted(dst, src, shift, part_mask):
    """For pairwise disjoint part_masks, merge (src << shift) & part_mask into dst."""
    while len(dst) < len(src):
        dst.append(0)
    if shift >= 0:
        for b, pl in enumerate(src):
            if pl:
                dst[b] |= (pl << shift) & part_mask
    else:
        ns = -shift
        for b, pl in enumerate(src):
            if pl:
                dst[b] |= (pl >> ns) & part_mask


def canon_u(u_set):
    s = sorted(set(u_set))
    x0, y0, z0 = s[0]
    return tuple((x - x0, y - y0, z - z0) for x, y, z in s)


def build_ha_planes(grid, a_le, shapes, r_lo, r_hi, bk_fn=None, nb=1):
    """Return dict r -> list of nb bit-plane lists for H_A[r, bk].

    For each (U_B, m) (U_B sorted lex) and each w with rho(U_A, U_B + w) == r,
    adds m at p = min_lex((U_B + w) cap S_A(r)), where S_A(1) = B_A(1).
    """
    w2, w = grid.W2, grid.W
    sm = {r: (a_le[1] if r == 1 else (a_le[r] & ~a_le[r - 1])) for r in range(r_lo, r_hi + 1)}
    out = {r: [[] for _ in range(nb)] for r in range(r_lo, r_hi + 1)}
    for ub, m in shapes:
        bk = bk_fn(ub) if bk_fn is not None else 0
        prev = 0 if r_lo == 1 else grid.dilate(a_le[r_lo - 1], ub, -1)
        for r in range(r_lo, r_hi + 1):
            cur = grid.dilate(a_le[r], ub, -1)
            rem = cur if r == 1 else (cur & ~prev)
            prev = cur
            smr = sm[r]
            pl = out[r][bk]
            for qx, qy, qz in ub:
                s = (qx * w2 + qy * w + qz) >> 1
                pm = ((rem << s) if s >= 0 else (rem >> (-s))) & smr
                if not pm:
                    continue
                rem &= ~((pm >> s) if s >= 0 else (pm << (-s)))
                planes_add(pl, pm, m)
            check(rem == 0, "build_ha_planes leftover")
    return out


def upd_suf(dst, off, src, n):
    s = 0
    for i in range(n - 1, -1, -1):
        s += src[i]
        if s > dst[off + i]:
            dst[off + i] = s


def fin_suf(dst, off, n):
    for i in range(n - 1):
        dst[off + i] -= dst[off + i + 1]
        check(dst[off + i] >= 0, "negative suffix diff")


def sh_ub(r, delta):
    return sum(10 * (r + j) * (r + j) + 2 for j in range(delta + 1))


def tail_sh_ub_frac(z, r_start, delta):
    """Exact Fraction for sum_{r >= r_start} sum_{j=0}^delta S_FCC(r+j) z^r."""
    om = Fraction(1) - z
    s0 = Fraction(1) / om
    s1 = z / (om * om)
    s2 = z * (Fraction(1) + z) / (om * om * om)
    acc = Fraction(0)
    for j in range(delta + 1):
        a = r_start + j
        acc += (10 * a * a + 2) * s0 + (20 * a) * s1 + 10 * s2
    return acc * (z ** r_start)


def build_model_and_bounds(mode, locs, nq_target, ex_s2=False, s3_full=False,
                           r_m=10, r_2=8, r_3=8, r_s=5):
    """Enumerate exact S1/S2/S3 shapes, W_walk(4..12), and transition upper bounds."""
    b_max = 3
    # Explicit wrap-around bounds for Gs (O=13) and Gl (O=18):
    check(r_s == 5 and r_m == 10 and r_2 == 8 and r_3 == 8, "grid parameter lock")
    check((b_max + r_s - 1) + 2 + (b_max + 1) <= 13, "Gs wrap S1->S2")
    check(r_s + 1 + 3 + 3 <= 13, "Gs wrap S1->S3 H_A")
    check(r_s + 2 + 2 + 2 <= 13, "Gs wrap S2->S2 H_A")
    check((r_s + 1) + 2 + (2 + 2) <= 13, "Gs wrap S2->S2 exact")
    check((r_s + 1) + 1 + (2 + 3) <= 13, "Gs wrap S3->S1 exact")
    check(r_s + 3 + 2 + 2 <= 13, "Gs wrap S3->S2 H_A")
    check((b_max + r_m - 1) + 1 + (b_max + 1) <= 18, "Gl wrap S1->S1")
    check(r_3 + 1 + 3 + 3 <= 18, "Gl wrap S1->S3 H_A")
    check(r_3 + 3 + 3 <= 18, "Gl wrap S3 H_v")

    s1_m = defaultdict(int)
    for _, _, u in locs:
        c = canon_u(u)
        check(max(fd(a, b) for a in c for b in c) == 1, "S1 diam")
        s1_m[c] += 1
    s1s = sorted(s1_m.items())
    n1 = len(s1s)
    n_cls = 2 if any(len(u) == 3 for u, _ in s1s) else 1
    nc = [sum(m for u, m in s1s if len(u) == 2 + ci) for ci in range(n_cls)]

    inc0 = []
    xi_map = defaultdict(int)
    for j, (_, fes, _) in enumerate(locs):
        for a, b in fes:
            inc0.append((j, (-a[0], -a[1], -a[2]), (b[0] - a[0], b[1] - a[1], b[2] - a[2])))
            inc0.append((j, (-b[0], -b[1], -b[2]), (a[0] - b[0], a[1] - b[1], a[2] - b[2])))
            xi_map[(b[0] - a[0], b[1] - a[1], b[2] - a[2])] += 1
            xi_map[(a[0] - b[0], a[1] - b[1], a[2] - b[2])] += 1
    xi = [xi_map[d] for d in FCC_STEPS]
    opp = [FCC_STEPS.index((-d[0], -d[1], -d[2])) for d in FCC_STEPS]
    for k in range(12):
        check(xi[k] == xi[opp[k]], "xi symmetry")
    sum_xi = sum(xi)
    max_fp = 0
    for fx, fy, fz in FUNCS_2:
        for dx, dy, dz in FCC_STEPS:
            check(fx * dx + fy * dy + fz * dz in (-2, 0, 2), "F_14 step value")
        fp = sum(xi[k] for k, (dx, dy, dz) in enumerate(FCC_STEPS)
                 if fx * dx + fy * dy + fz * dz == 2)
        if fp > max_fp:
            max_fp = fp
    u_order = ((1, 0, 1), (1, 0, -1), (-1, 1, 0), (0, 1, 1), (0, 1, -1), (1, 1, 0))
    if mode == "gate":
        check([xi_map[d] for d in u_order] == [6, 2, 4, 4, 2, 8], "gate xi table")
        check(sum_xi == 52 and max_fp == 20, "gate Xi/max_fp")
    else:
        check(mode == "wire", "unknown mode")
        check([xi_map[d] for d in u_order] == [6, 1, 3, 3, 1, 7], "wire xi table")
        check(sum_xi == 42 and max_fp == 17, "wire Xi/max_fp")

    # Exact S2 enumeration (middle vertex placed at origin via inc0).
    s2_u = {1: defaultdict(set), 2: defaultdict(set)}
    for i1 in range(len(inc0)):
        j1, v1, a = inc0[i1]
        l1 = (j1, v1)
        for i2 in range(i1 + 1, len(inc0)):
            j2, v2, c = inc0[i2]
            l2 = (j2, v2)
            if l1 == l2 or a == c:
                continue
            p1, p2 = (l1, l2) if l1 < l2 else (l2, l1)
            sx, sy, sz = p1[1]
            key = (p1[0], p2[0], (p2[1][0] - sx, p2[1][1] - sy, p2[1][2] - sz))
            st = s2_u[fd(a, c)][key]
            st.add((a[0] - sx, a[1] - sy, a[2] - sz))
            st.add((c[0] - sx, c[1] - sy, c[2] - sz))
    s2_m = {1: defaultdict(int), 2: defaultdict(int)}
    for d in (1, 2):
        for st in s2_u[d].values():
            c = canon_u(st)
            check(max(fd(a, b) for a in c for b in c) <= 2, "S2 diam")
            s2_m[d][c] += 1
    s2d1 = sorted(s2_m[1].items())
    s2d2 = sorted(s2_m[2].items())
    sz1 = sorted({len(u) for u, _ in s2d1})
    sz2 = sorted({len(u) for u, _ in s2d2})
    if mode == "gate":
        check(sz1 == [2, 3, 4] and sz2 == [2, 3, 4], "gate S2 sizes")
    else:
        check(sz1 == [2] and sz2 == [2], "wire S2 sizes")
    bk1_map = {s: i for i, s in enumerate(sz1)}
    bk2_map = {s: i for i, s in enumerate(sz2)}
    nb1, nb2 = len(sz1), len(sz2)
    m1_bk = [sum(m for u, m in s2d1 if bk1_map[len(u)] == k) for k in range(nb1)]
    m2_bk = [sum(m for u, m in s2d2 if bk2_map[len(u)] == k) for k in range(nb2)]

    # Exact S3 enumeration (middle edge's witness placed at cell (0,0,0)).
    s3_u = {1: defaultdict(set), 2: defaultdict(set), 3: defaultdict(set)}
    for i, (_, fes, _) in enumerate(locs):
        l2 = (i, (0, 0, 0))
        for b, c in fes:
            for j1, dv1, ow1 in inc0:
                l1 = (j1, (b[0] + dv1[0], b[1] + dv1[1], b[2] + dv1[2]))
                if l1 == l2:
                    continue
                a = (b[0] + ow1[0], b[1] + ow1[1], b[2] + ow1[2])
                if a == c:
                    continue
                for j3, dv3, ow3 in inc0:
                    l3 = (j3, (c[0] + dv3[0], c[1] + dv3[1], c[2] + dv3[2]))
                    if l3 == l2 or l3 == l1:
                        continue
                    q = (c[0] + ow3[0], c[1] + ow3[1], c[2] + ow3[2])
                    if q == b or q == a:
                        continue
                    tr = sorted((l1, l2, l3))
                    sx, sy, sz = tr[0][1]
                    key = (
                        tr[0][0],
                        tr[1][0], (tr[1][1][0] - sx, tr[1][1][1] - sy, tr[1][1][2] - sz),
                        tr[2][0], (tr[2][1][0] - sx, tr[2][1][1] - sy, tr[2][1][2] - sz),
                    )
                    st = s3_u[fd(a, q)][key]
                    st.add((a[0] - sx, a[1] - sy, a[2] - sz))
                    st.add((q[0] - sx, q[1] - sy, q[2] - sz))
    s3s = []
    m3_tot = []
    for d in (1, 2, 3):
        mp = defaultdict(int)
        for st in s3_u[d].values():
            c = canon_u(st)
            check(max(fd(a, b) for a in c for b in c) <= 3, "S3 diam")
            mp[c] += 1
        s3s.append(sorted(mp.items()))
        m3_tot.append(sum(mp.values()))

    # Exact xi-weighted non-backtracking walk DP (avoiding origin) for s = 4..12.
    dp_p = {FCC_STEPS[k]: [xi[k] if j == k else 0 for j in range(12)] for k in range(12)}
    w_walk = {}
    for s in range(2, 13):
        ndp = {}
        for (px, py, pz), arr in dp_p.items():
            tot = sum(arr)
            for k in range(12):
                dx, dy, dz = FCC_STEPS[k]
                q = (px + dx, py + dy, pz + dz)
                if q == (0, 0, 0):
                    continue
                v = (tot - arr[opp[k]]) * xi[k]
                if v:
                    na = ndp.get(q)
                    if na is None:
                        na = [0] * 12
                        ndp[q] = na
                    na[k] += v
        dp_p = ndp
        if s >= 4:
            wd = [0] * (s + 1)
            for p, arr in dp_p.items():
                wd[fd((0, 0, 0), p)] += sum(arr)
            check(wd[0] == 0 and sum(wd) <= sum_xi ** s, "W_walk sanity")
            w_walk[s] = wd
    # Direct brute-force cross-check of W_walk[4].
    w4_bf = [0] * 5
    for k1 in range(12):
        p1 = FCC_STEPS[k1]
        for k2 in range(12):
            if k2 == opp[k1]:
                continue
            d2 = FCC_STEPS[k2]
            p2 = (p1[0] + d2[0], p1[1] + d2[1], p1[2] + d2[2])
            if p2 == (0, 0, 0):
                continue
            for k3 in range(12):
                if k3 == opp[k2]:
                    continue
                d3 = FCC_STEPS[k3]
                p3 = (p2[0] + d3[0], p2[1] + d3[1], p2[2] + d3[2])
                if p3 == (0, 0, 0):
                    continue
                w123 = xi[k1] * xi[k2] * xi[k3]
                for k4 in range(12):
                    if k4 == opp[k3]:
                        continue
                    d4 = FCC_STEPS[k4]
                    p4 = (p3[0] + d4[0], p3[1] + d4[1], p3[2] + d4[2])
                    if p4 != (0, 0, 0):
                        w4_bf[fd((0, 0, 0), p4)] += w123 * xi[k4]
    check(w4_bf == w_walk[4], "W_walk[4] brute-force mismatch")

    gs = Grid(13, 8)
    gl = Grid(18, 12)
    s1_as = [[gs.dilate(gs.ball[r], u, 1) for r in range(r_s + 1)] for u, _ in s1s]
    s1_bs = [[gs.dilate(gs.ball[r], u, -1) for r in range(r_s + 3)] for u, _ in s1s]
    s1_al = [[gl.dilate(gl.ball[r], u, 1) for r in range(r_m + 1)] for u, _ in s1s]
    s1_bl = [[gl.dilate(gl.ball[r], u, -1) for r in range(r_m + 3)] for u, _ in s1s]

    # S1 single-vertex anchor score: 100*c1 + 30*c2 + 9*c3 + 3*c4 (exact integer).
    sc_wt = (0, 100, 30, 9, 3)
    u0_lists = {}
    sc_by_cb = defaultdict(list)
    for si, (ua, _) in enumerate(s1s):
        ci = len(ua) - 2
        wsc = []
        for ub, mb in s1s:
            arr = [0] * 5
            prev = 0
            for r in range(1, 5):
                cur = gs.dilate(s1_as[si][r], ub, -1)
                arr[r] = cur if r == 1 else (cur & ~prev)
                prev = cur
            wsc.append((mb, arr))
        for b in (1, 2, 3):
            um = s1_as[si][1] if b == 1 else (s1_as[si][b] & ~s1_as[si][b - 1])
            lst = []
            for u0 in gs.pts_of(um):
                sh0 = gs.shift_of(*u0)
                tot = 0
                for r in range(1, 5):
                    k = b + r - 1
                    cr = 0
                    for sb, (mb, arr) in enumerate(wsc):
                        bl = s1_bs[sb][k]
                        fb = (bl << sh0) if sh0 >= 0 else (bl >> (-sh0))
                        cr += mb * (arr[r] & ~fb).bit_count()
                    tot += sc_wt[r] * cr
                lst.append((u0, tot))
                sc_by_cb[(ci, b)].append(tot)
            u0_lists[(si, b)] = lst

    thresh = {}
    nq_cb = {}
    s1_off = {}
    idx = 0
    for ci in range(n_cls):
        for b in (1, 2, 3):
            sv = sorted(sc_by_cb[(ci, b)])
            mx = sv[-1]
            ths = sorted({
                sv[(len(sv) * k) // nq_target]
                for k in range(1, nq_target)
                if sv[(len(sv) * k) // nq_target] < mx
            })
            thresh[(ci, b)] = ths
            nq_cb[(ci, b)] = len(ths) + 1
            s1_off[(ci, b)] = idx
            idx += len(ths) + 1
    ns1 = idx
    s2d1_off = idx
    idx += nb1 * 3
    s2d2_off = idx
    idx += nb2 * 3
    s3_off = idx
    idx += 9
    s4_off = idx
    idx += 2
    nst = idx

    def get_q(ci, b, sc):
        q = 0
        for t in thresh[(ci, b)]:
            if sc > t:
                q += 1
        return q

    u0_q = {}
    for si, (ua, _) in enumerate(s1s):
        ci = len(ua) - 2
        for b in (1, 2, 3):
            for u0, sc in u0_lists[(si, b)]:
                u0_q[(si, b, u0)] = get_q(ci, b, sc)

    # Best-anchor bucket DP for r = 0..r_m.
    neg_u_qs = {}
    neg_u_ql = {}
    best_q_map = {}
    for sb, (ub, _) in enumerate(s1s):
        cb = len(ub) - 2
        bq = {}
        for r in range(0, r_m + 1):
            br = 1 if r <= 1 else (2 if r == 2 else 3)
            nq = nq_cb[(cb, br)]
            ms = [0] * nq if r <= r_s else None
            ml = [0] * nq
            um = s1_al[sb][0] if r == 0 else (s1_al[sb][r] & ~s1_al[sb][r - 1])
            for u in gl.pts_of(um):
                if r <= 3:
                    q = u0_q[(sb, br, u)]
                else:
                    q = nq
                    ux, uy, uz = u
                    for dx, dy, dz in FCC_STEPS:
                        qv = bq.get((ux + dx, uy + dy, uz + dz))
                        if qv is not None and qv[0] == r - 1 and qv[1] < q:
                            q = qv[1]
                    check(q < nq, "best_q DP")
                bq[u] = (r, q)
                ml[q] |= 1 << gl.idx(-u[0], -u[1], -u[2])
                if ms is not None:
                    ms[q] |= 1 << gs.idx(-u[0], -u[1], -u[2])
            neg_u_ql[(sb, r)] = ml
            if ms is not None:
                neg_u_qs[(sb, r)] = ms
        best_q_map[sb] = bq
        # Cross-check best_q for first 10 points of r = 4 and r = 5 on sb = 0.
        if sb == 0:
            for r in (4, 5):
                pts = gl.pts_of(s1_al[0][r] & ~s1_al[0][r - 1])[:10]
                for u in pts:
                    q_got = bq[u][1]
                    q_bf = min(
                        u0_q[(0, 3, u0)]
                        for u0, _ in u0_lists[(0, 3)]
                        if fd(u, u0) == r - 3
                    )
                    check(q_got == q_bf, "best_q cross-check")

    def split_s1(grid, ua, a_le, r_lo, r_hi, neg_u_q, compat):
        out = {}
        uas = set(ua)
        for sb, (ub, _) in enumerate(s1s):
            cb = len(ub) - 2
            prev = 0 if r_lo == 1 else grid.dilate(a_le[r_lo - 1], ub, -1)
            for r in range(r_lo, r_hi + 1):
                cur = grid.dilate(a_le[r], ub, -1)
                weq = cur if r == 1 else (cur & ~prev)
                prev = cur
                if r == 1 and compat:
                    lim = len(ua) + len(ub) - 4
                    if lim < min(len(ua), len(ub)):
                        for x, y, z in {(a[0] - p[0], a[1] - p[1], a[2] - p[2]) for a in ua for p in ub}:
                            if sum(1 for px, py, pz in ub if (px + x, py + y, pz + z) in uas) > lim:
                                weq &= ~(1 << grid.idx(x, y, z))
                br = 1 if r == 1 else (2 if r == 2 else 3)
                nq = nq_cb[(cb, br)]
                masks = [0] * nq
                rem = weq
                d_list = (0, 1) if r == 1 else (r,)
                for q in range(nq):
                    cand = 0
                    for dd in d_list:
                        mq = neg_u_q[(sb, dd)][q]
                        if mq:
                            cand |= grid.dilate(mq, ua, 1)
                    take = rem & cand
                    masks[q] = take
                    rem &= ~take
                check(rem == 0, "split_s1 leftover")
                out[(sb, r)] = masks
        return out

    def new_rec(r1, diam_a, mult_tail):
        return {
            "R1": r1, "diamA": diam_a, "mt": mult_tail,
            "cs1": [[0] * ns1 for _ in range(r1 + 1)],
            "cm1": [[0] * ns1 for _ in range(r1 + 1)],
            "csd1": [[0] * nb1 for _ in range(r_2 + 1)],
            "cmd1": [[0] * nb1 for _ in range(r_2 + 1)],
            "csd2": [[0] * nb2 for _ in range(r_2 + 1)],
            "cmd2": [[0] * nb2 for _ in range(r_2 + 1)],
            "cs3": [[0, 0, 0] for _ in range(r_3 + 1)],
            "cm3": [[0, 0, 0] for _ in range(r_3 + 1)],
            "csv": [0] * (r1 + 1),
            "cmv": [0] * (r1 + 1),
        }

    def finalize_rec(ac):
        for r in range(1, ac["R1"] + 1):
            br = 1 if r == 1 else (2 if r == 2 else 3)
            for cb in range(n_cls):
                off, nq = s1_off[(cb, br)], nq_cb[(cb, br)]
                fin_suf(ac["cs1"][r], off, nq)
                fin_suf(ac["cm1"][r], off, nq)
        for r in range(1, r_2 + 1):
            fin_suf(ac["csd1"][r], 0, nb1)
            fin_suf(ac["cmd1"][r], 0, nb1)
            fin_suf(ac["csd2"][r], 0, nb2)
            fin_suf(ac["cmd2"][r], 0, nb2)

    # Precompute S2 B_le on Gs (r = 0..7) for exact S1 -> S2 at r = 1..5.
    d1_bs = [[gs.dilate(gs.ball[k], u, -1) for k in range(r_s + 3)] for u, _ in s2d1]
    d2_bs = [[gs.dilate(gs.ball[k], u, -1) for k in range(r_s + 3)] for u, _ in s2d2]
    d1_meta = [(bk1_map[len(u)], m) for u, m in s2d1]
    d2_meta = [(bk2_map[len(u)], m) for u, m in s2d2]

    def prep_weq_s(ua, a_le, lst):
        """Exact w-masks on Gs for rho(ua, ub + w) == r (1 <= r <= r_s) with |ua U (ub+w)| >= 4."""
        uas = set(ua)
        res = []
        for ub, _ in lst:
            arr = [0] * (r_s + 1)
            prev = 0
            for r in range(1, r_s + 1):
                cur = gs.dilate(a_le[r], ub, -1)
                weq = cur if r == 1 else (cur & ~prev)
                prev = cur
                if r == 1:
                    lim = len(ua) + len(ub) - 4
                    if lim < min(len(ua), len(ub)):
                        for x, y, z in {(a[0] - p[0], a[1] - p[1], a[2] - p[2]) for a in ua for p in ub}:
                            if sum(1 for px, py, pz in ub if (px + x, py + y, pz + z) in uas) > lim:
                                weq &= ~(1 << gs.idx(x, y, z))
                arr[r] = weq
            res.append(arr)
        return res

    # Precompute per-sa data for S1.
    s1_ws_s = []
    s1_ws_l = []
    s1_veq_s = []
    s1_veq_l = []
    s1_wd1_s = []
    s1_wd2_s = []
    s1_hd1_l = []
    s1_hd2_l = []
    s1_h3_s = []
    s1_h3_l = []
    for sa, (ua, _) in enumerate(s1s):
        s1_ws_s.append(split_s1(gs, ua, s1_as[sa], 1, r_s, neg_u_qs, True))
        s1_ws_l.append(split_s1(gl, ua, s1_al[sa], r_s + 1, r_m, neg_u_ql, True))
        vs = [0] * (r_s + 1)
        vs[1] = s1_as[sa][1] if len(ua) == 3 else (s1_as[sa][1] & ~s1_as[sa][0])
        for r in range(2, r_s + 1):
            vs[r] = s1_as[sa][r] & ~s1_as[sa][r - 1]
        s1_veq_s.append(vs)
        vl = {r: (s1_al[sa][r] & ~s1_al[sa][r - 1]) for r in range(r_s + 1, r_m + 1)}
        s1_veq_l.append(vl)
        s1_wd1_s.append(prep_weq_s(ua, s1_as[sa], s2d1))
        s1_wd2_s.append(prep_weq_s(ua, s1_as[sa], s2d2))
        s1_hd1_l.append(build_ha_planes(gl, s1_al[sa], s2d1, r_s + 1, r_2, lambda u: bk1_map[len(u)], nb1))
        s1_hd2_l.append(build_ha_planes(gl, s1_al[sa], s2d2, r_s + 1, r_2, lambda u: bk2_map[len(u)], nb2))
        s1_h3_s.append([build_ha_planes(gs, s1_as[sa], s3s[di], 1, r_s) for di in range(3)])
        s1_h3_l.append([build_ha_planes(gl, s1_al[sa], s3s[di], r_s + 1, r_3) for di in range(3)])

    # Group (sa, b, st) by u0 to share shifted forbidden masks across all 9 S1 shapes.
    by_u0 = defaultdict(list)
    bucket_counts = [0] * ns1
    for sa, (ua, _) in enumerate(s1s):
        ci = len(ua) - 2
        for b in (1, 2, 3):
            for u0, sc in u0_lists[(sa, b)]:
                st = s1_off[(ci, b)] + get_q(ci, b, sc)
                by_u0[u0].append((sa, b, st))
                bucket_counts[st] += 1
    check(all(c > 0 for c in bucket_counts), "empty S1 bucket")

    s1_recs = [new_rec(r_m, 1, 1) for _ in range(ns1)]
    s1_meta = [(len(u) - 2, m) for u, m in s1s]
    for u0 in sorted(by_u0.keys()):
        entries = by_u0[u0]
        shs = gs.shift_of(*u0)
        shl = gl.shift_of(*u0)
        # Lazy per-u0 caches of ~shifted masks
        fb_s = {}
        fb_l = {}
        fs1_s = {}
        fs1_l = {}
        fd1_s = {}
        fd2_s = {}

        def get_fbs(k):
            v = fb_s.get(k)
            if v is None:
                bl = gs.ball[k]
                v = ~((bl << shs) if shs >= 0 else (bl >> (-shs)))
                fb_s[k] = v
            return v

        def get_fbl(k):
            v = fb_l.get(k)
            if v is None:
                bl = gl.ball[k]
                v = ~((bl << shl) if shl >= 0 else (bl >> (-shl)))
                fb_l[k] = v
            return v

        def get_fs1s(k):
            v = fs1_s.get(k)
            if v is None:
                if shs >= 0:
                    v = [~(s1_bs[sb][k] << shs) for sb in range(n1)]
                else:
                    ns = -shs
                    v = [~(s1_bs[sb][k] >> ns) for sb in range(n1)]
                fs1_s[k] = v
            return v

        def get_fs1l(k):
            v = fs1_l.get(k)
            if v is None:
                if shl >= 0:
                    v = [~(s1_bl[sb][k] << shl) for sb in range(n1)]
                else:
                    ns = -shl
                    v = [~(s1_bl[sb][k] >> ns) for sb in range(n1)]
                fs1_l[k] = v
            return v

        def get_fd1s(k):
            v = fd1_s.get(k)
            if v is None:
                if shs >= 0:
                    v = [~(d1_bs[sb][k] << shs) for sb in range(len(s2d1))]
                else:
                    ns = -shs
                    v = [~(d1_bs[sb][k] >> ns) for sb in range(len(s2d1))]
                fd1_s[k] = v
            return v

        def get_fd2s(k):
            v = fd2_s.get(k)
            if v is None:
                if shs >= 0:
                    v = [~(d2_bs[sb][k] << shs) for sb in range(len(s2d2))]
                else:
                    ns = -shs
                    v = [~(d2_bs[sb][k] >> ns) for sb in range(len(s2d2))]
                fd2_s[k] = v
            return v

        for sa, b, st in entries:
            ac = s1_recs[st]
            wss = s1_ws_s[sa]
            wsl = s1_ws_l[sa]
            veqs = s1_veq_s[sa]
            veql = s1_veq_l[sa]
            wd1 = s1_wd1_s[sa]
            wd2 = s1_wd2_s[sa]
            h3s = s1_h3_s[sa]
            h3l = s1_h3_l[sa]
            hd1l = s1_hd1_l[sa]
            hd2l = s1_hd2_l[sa]
            for r in range(1, r_s + 1):
                ksc = b + r - 1
                km = r if b <= 2 else 2
                ks_b = get_fbs(ksc)
                km_b = ks_b if km == ksc else get_fbs(km)
                vs = (veqs[r] & ks_b).bit_count()
                vm = vs if km == ksc else (veqs[r] & km_b).bit_count()
                if vs > ac["csv"][r]:
                    ac["csv"][r] = vs
                if vm > ac["cmv"][r]:
                    ac["cmv"][r] = vm
                br = 1 if r == 1 else (2 if r == 2 else 3)
                rs = [0] * ns1
                rm = [0] * ns1
                f1s = get_fs1s(ksc)
                f1m = f1s if km == ksc else get_fs1s(km)
                for sb in range(n1):
                    cb, mb = s1_meta[sb]
                    off = s1_off[(cb, br)]
                    ms = wss[(sb, r)]
                    fs = f1s[sb]
                    if km == ksc:
                        for q2, mq in enumerate(ms):
                            if mq:
                                c = mb * (mq & fs).bit_count()
                                rs[off + q2] += c
                                rm[off + q2] += c
                    else:
                        fm = f1m[sb]
                        for q2, mq in enumerate(ms):
                            if mq:
                                rs[off + q2] += mb * (mq & fs).bit_count()
                                rm[off + q2] += mb * (mq & fm).bit_count()
                for cb in range(n_cls):
                    off, nq = s1_off[(cb, br)], nq_cb[(cb, br)]
                    upd_suf(ac["cs1"][r], off, rs[off:off + nq], nq)
                    upd_suf(ac["cm1"][r], off, rm[off:off + nq], nq)
                # Exact S1 -> S2_d1, S2_d2
                a_s = [0] * nb1
                a_m = [0] * nb1
                fds = get_fd1s(ksc)
                fdm = fds if km == ksc else get_fd1s(km)
                for sb, (bk, mb) in enumerate(d1_meta):
                    wq = wd1[sb][r]
                    c = mb * (wq & fds[sb]).bit_count()
                    a_s[bk] += c
                    a_m[bk] += c if km == ksc else mb * (wq & fdm[sb]).bit_count()
                upd_suf(ac["csd1"][r], 0, a_s, nb1)
                upd_suf(ac["cmd1"][r], 0, a_m, nb1)
                b_s = [0] * nb2
                b_m = [0] * nb2
                fds = get_fd2s(ksc)
                fdm = fds if km == ksc else get_fd2s(km)
                for sb, (bk, mb) in enumerate(d2_meta):
                    wq = wd2[sb][r]
                    c = mb * (wq & fds[sb]).bit_count()
                    b_s[bk] += c
                    b_m[bk] += c if km == ksc else mb * (wq & fdm[sb]).bit_count()
                upd_suf(ac["csd2"][r], 0, b_s, nb2)
                upd_suf(ac["cmd2"][r], 0, b_m, nb2)
                # S1 -> S3 via exact H_A bit-planes
                for di in range(3):
                    pl = h3s[di][r][0]
                    ss = planes_sum(pl, ks_b)
                    sm_ = ss if km == ksc else planes_sum(pl, km_b)
                    if ss > ac["cs3"][r][di]:
                        ac["cs3"][r][di] = ss
                    if sm_ > ac["cm3"][r][di]:
                        ac["cm3"][r][di] = sm_
            for r in range(r_s + 1, r_m + 1):
                ksc = b + r - 1
                km = r if b <= 2 else 2
                ks_b = get_fbl(ksc)
                km_b = ks_b if km == ksc else get_fbl(km)
                vs = (veql[r] & ks_b).bit_count()
                vm = vs if km == ksc else (veql[r] & km_b).bit_count()
                if vs > ac["csv"][r]:
                    ac["csv"][r] = vs
                if vm > ac["cmv"][r]:
                    ac["cmv"][r] = vm
                rs = [0] * ns1
                rm = [0] * ns1
                f1s = get_fs1l(ksc)
                f1m = f1s if km == ksc else get_fs1l(km)
                for sb in range(n1):
                    cb, mb = s1_meta[sb]
                    off = s1_off[(cb, 3)]
                    ms = wsl[(sb, r)]
                    fs = f1s[sb]
                    if km == ksc:
                        for q2, mq in enumerate(ms):
                            if mq:
                                c = mb * (mq & fs).bit_count()
                                rs[off + q2] += c
                                rm[off + q2] += c
                    else:
                        fm = f1m[sb]
                        for q2, mq in enumerate(ms):
                            if mq:
                                rs[off + q2] += mb * (mq & fs).bit_count()
                                rm[off + q2] += mb * (mq & fm).bit_count()
                for cb in range(n_cls):
                    off, nq = s1_off[(cb, 3)], nq_cb[(cb, 3)]
                    upd_suf(ac["cs1"][r], off, rs[off:off + nq], nq)
                    upd_suf(ac["cm1"][r], off, rm[off:off + nq], nq)
                if r <= r_2:
                    a_s = [planes_sum(hd1l[r][k], ks_b) for k in range(nb1)]
                    a_m = a_s if km == ksc else [planes_sum(hd1l[r][k], km_b) for k in range(nb1)]
                    upd_suf(ac["csd1"][r], 0, a_s, nb1)
                    upd_suf(ac["cmd1"][r], 0, a_m, nb1)
                    b_s = [planes_sum(hd2l[r][k], ks_b) for k in range(nb2)]
                    b_m = b_s if km == ksc else [planes_sum(hd2l[r][k], km_b) for k in range(nb2)]
                    upd_suf(ac["csd2"][r], 0, b_s, nb2)
                    upd_suf(ac["cmd2"][r], 0, b_m, nb2)
                if r <= r_3:
                    for di in range(3):
                        pl = h3l[di][r][0]
                        ss = planes_sum(pl, ks_b)
                        sm_ = ss if km == ksc else planes_sum(pl, km_b)
                        if ss > ac["cs3"][r][di]:
                            ac["cs3"][r][di] = ss
                        if sm_ > ac["cm3"][r][di]:
                            ac["cm3"][r][di] = sm_
    for ac in s1_recs:
        finalize_rec(ac)

    # Single-vertex H_v bit-planes on Gs (r = 1..5) and Gl (r = 6..8).
    def build_hv_s1_planes(grid, r_lo, r_hi, neg_u_q):
        w2, w = grid.W2, grid.W
        out = {}
        for r in range(r_lo, r_hi + 1):
            br = 1 if r == 1 else (2 if r == 2 else 3)
            out[r] = [[[] for _ in range(nq_cb[(cb, br)])] for cb in range(n_cls)]
        for sb, (ub, mb) in enumerate(s1s):
            cb = len(ub) - 2
            prev = 0 if r_lo == 1 else grid.dilate(grid.ball[r_lo - 1], ub, -1)
            for r in range(r_lo, r_hi + 1):
                br = 1 if r == 1 else (2 if r == 2 else 3)
                cur = grid.dilate(grid.ball[r], ub, -1)
                weq = cur if r == 1 else (cur & ~prev)
                prev = cur
                sm = grid.ball[1] if r == 1 else grid.shell[r]
                d_list = (0, 1) if r == 1 else (r,)
                cov = 0
                for q2 in range(nq_cb[(cb, br)]):
                    qm = 0
                    for dd in d_list:
                        qm |= neg_u_q[(sb, dd)][q2]
                    rem = weq & qm
                    check((cov & rem) == 0, "hv_s1 disjoint q")
                    cov |= rem
                    pl = out[r][cb][q2]
                    for qx, qy, qz in ub:
                        s = (qx * w2 + qy * w + qz) >> 1
                        pm = ((rem << s) if s >= 0 else (rem >> (-s))) & sm
                        if not pm:
                            continue
                        rem &= ~((pm >> s) if s >= 0 else (pm << (-s)))
                        planes_add(pl, pm, mb)
                    check(rem == 0, "hv_s1 leftover")
                check(cov == weq, "hv_s1 cover")
        return out

    hv_d1_s = build_ha_planes(gs, gs.ball, s2d1, 1, r_s, lambda u: bk1_map[len(u)], nb1)
    hv_d1_l = build_ha_planes(gl, gl.ball, s2d1, r_s + 1, r_2, lambda u: bk1_map[len(u)], nb1)
    hv_d2_s = build_ha_planes(gs, gs.ball, s2d2, 1, r_s, lambda u: bk2_map[len(u)], nb2)
    hv_d2_l = build_ha_planes(gl, gl.ball, s2d2, r_s + 1, r_2, lambda u: bk2_map[len(u)], nb2)
    hv_s3_s = [build_ha_planes(gs, gs.ball, s3s[di], 1, r_s) for di in range(3)]
    hv_s3_l = [build_ha_planes(gl, gl.ball, s3s[di], r_s + 1, r_3) for di in range(3)]
    hv_s1_s = build_hv_s1_planes(gs, 1, r_s, neg_u_qs)
    hv_s1_l = build_hv_s1_planes(gl, r_s + 1, r_2, neg_u_ql)

    def partition_shell(grid, ua, sm_a, r):
        """Partition S_A(r) by lex-first a in UA with p in S_a(r)."""
        s0 = grid.ball[1] if r == 1 else grid.shell[r]
        rem = sm_a
        parts = []
        for ax, ay, az in ua:
            sh = grid.shift_of(ax, ay, az)
            sa_m = (s0 << sh) if sh >= 0 else (s0 >> (-sh))
            pa = rem & sa_m
            if pa:
                parts.append((sh, pa))
                rem &= ~pa
        check(rem == 0, "partition_shell leftover")
        return parts

    def merge_hv(parts, src_planes):
        dst = []
        for sh, pa in parts:
            planes_or_shifted(dst, src_planes, sh, pa)
        return dst

    # Direct brute-force cross-checks on sa = 0 (S1->S1, S1->S2_d2, H_A, H_v).
    ua0 = s1s[0][0]
    for b_chk in (1, 2, 3):
        u0_chk = u0_lists[(0, b_chk)][0][0]
        for r_chk in (1, 2):
            k_chk = b_chk + r_chk - 1
            # S1 -> S1 brute force
            br = r_chk
            bf_s1 = [0] * ns1
            bm_s1 = [0] * ns1
            sh0 = gs.shift_of(*u0_chk)
            for sb, (ub, mb) in enumerate(s1s):
                cb = len(ub) - 2
                off = s1_off[(cb, br)]
                bl = s1_bs[sb][k_chk]
                fk = ~((bl << sh0) if sh0 >= 0 else (bl >> (-sh0)))
                for q2, mq in enumerate(s1_ws_s[0][(sb, r_chk)]):
                    bm_s1[off + q2] += mb * (mq & fk).bit_count()
                rad = r_chk + 2
                for wx in range(-rad, rad + 1):
                    for wy in range(-rad, rad + 1):
                        for wz in range(-rad, rad + 1):
                            if (wx + wy + wz) & 1:
                                continue
                            ubw = [(px + wx, py + wy, pz + wz) for px, py, pz in ub]
                            dab = min(fd(a, p) for a in ua0 for p in ubw)
                            if max(1, dab) != r_chk:
                                continue
                            if r_chk == 1 and len(set(ua0) | set(ubw)) < 4:
                                continue
                            if min(fd(u0_chk, p) for p in ubw) <= k_chk:
                                continue
                            q_best = min(
                                best_q_map[sb][(a[0] - wx, a[1] - wy, a[2] - wz)][1]
                                for a in ua0
                                if max(1, min(fd(a, p) for p in ubw)) == r_chk
                            )
                            bf_s1[off + q_best] += mb
            check(bf_s1 == bm_s1, f"S1->S1 BF mismatch b={b_chk} r={r_chk}")
            # S1 -> S2_d2 (first 5 shapes) brute force vs bitmask
            for sb in range(min(5, len(s2d2))):
                ub, _ = s2d2[sb]
                bl = d2_bs[sb][k_chk]
                fk = ~((bl << sh0) if sh0 >= 0 else (bl >> (-sh0)))
                got = (s1_wd2_s[0][sb][r_chk] & fk).bit_count()
                rad = r_chk + 3
                exp = 0
                for wx in range(-rad, rad + 1):
                    for wy in range(-rad, rad + 1):
                        for wz in range(-rad, rad + 1):
                            if (wx + wy + wz) & 1:
                                continue
                            ubw = [(px + wx, py + wy, pz + wz) for px, py, pz in ub]
                            if max(1, min(fd(a, p) for a in ua0 for p in ubw)) != r_chk:
                                continue
                            if r_chk == 1 and len(set(ua0) | set(ubw)) < 4:
                                continue
                            if min(fd(u0_chk, p) for p in ubw) > k_chk:
                                exp += 1
                check(got == exp, f"S1->S2 BF mismatch sb={sb}")
    # Cross-check H_A and H_v bit-planes on S2_d2[0] (r = 1, 2) against naive dict.
    ua_t = s2d2[0][0]
    al_t = [gs.dilate(gs.ball[r], ua_t, 1) for r in range(3)]
    ha_t = build_ha_planes(gs, al_t, s2d2[:8], 1, 2)
    hv_t = build_ha_planes(gs, gs.ball, s2d2[:8], 1, 2)
    for r_chk in (1, 2):
        sm_t = al_t[1] if r_chk == 1 else (al_t[2] & ~al_t[1])
        parts_t = partition_shell(gs, ua_t, sm_t, r_chk)
        hv_m = merge_hv(parts_t, hv_t[r_chk][0])
        u0_t = (1, 1, 0)
        fk = ~gs.sh(gs.ball[r_chk], *u0_t)
        ex_cnt = 0
        ha_cnt = 0
        for ub, mb in s2d2[:8]:
            rad = r_chk + 4
            for wx in range(-rad, rad + 1):
                for wy in range(-rad, rad + 1):
                    for wz in range(-rad, rad + 1):
                        if (wx + wy + wz) & 1:
                            continue
                        ubw = [(px + wx, py + wy, pz + wz) for px, py, pz in ub]
                        if max(1, min(fd(a, p) for a in ua_t for p in ubw)) != r_chk:
                            continue
                        if min(fd(u0_t, p) for p in ubw) > r_chk:
                            ex_cnt += mb
                        p_min = min(p for p in ubw if max(1, min(fd(a, p) for a in ua_t)) == r_chk)
                        if fd(u0_t, p_min) > r_chk:
                            ha_cnt += mb
        got_ha = planes_sum(ha_t[r_chk][0], fk)
        got_hv = planes_sum(hv_m, fk)
        check(got_ha == ha_cnt and ex_cnt <= got_ha <= got_hv, "H_A/H_v BF mismatch")
    # Cross-check exact S2->S2 (when ex_s2) and exact S3->S1 (when s3_full).
    if ex_s2:
        al_t5 = [gs.dilate(gs.ball[r], ua_t, 1) for r in range(r_s + 1)]
        wd_t = prep_weq_s(ua_t, al_t5, s2d2[:8])
        u0_t = gs.pts_of(al_t5[2] & ~al_t5[1])[0]
        sh_t = gs.shift_of(*u0_t)
        for r_chk in (1, 2):
            for sb, (ub, _) in enumerate(s2d2[:8]):
                bl = d2_bs[sb][r_chk]
                fb = (bl << sh_t) if sh_t >= 0 else (bl >> (-sh_t))
                got = (wd_t[sb][r_chk] & ~fb).bit_count()
                rad = r_chk + 4
                exp = 0
                for wx in range(-rad, rad + 1):
                    for wy in range(-rad, rad + 1):
                        for wz in range(-rad, rad + 1):
                            if (wx + wy + wz) & 1:
                                continue
                            ubw = [(px + wx, py + wy, pz + wz) for px, py, pz in ub]
                            if max(1, min(fd(a, p) for a in ua_t for p in ubw)) != r_chk:
                                continue
                            if r_chk == 1 and len(set(ua_t) | set(ubw)) < 4:
                                continue
                            if min(fd(u0_t, p) for p in ubw) > r_chk:
                                exp += 1
                check(got == exp, f"S2->S2 BF mismatch r={r_chk} sb={sb}")
    if s3_full:
        ua3 = s3s[2][0][0]
        al3 = [gs.dilate(gs.ball[r], ua3, 1) for r in range(3)]
        ws3 = split_s1(gs, ua3, al3, 1, 2, neg_u_qs, True)
        u0_3 = gs.pts_of(al3[2] & ~al3[1])[0]
        sh_3 = gs.shift_of(*u0_3)
        for r_chk in (1, 2):
            k_chk = r_chk - 1 if r_chk >= 2 else 1
            for sb, (ub, _) in enumerate(s1s):
                bl = s1_bs[sb][k_chk]
                fk = ~((bl << sh_3) if sh_3 >= 0 else (bl >> (-sh_3)))
                got = [(mq & fk).bit_count() for mq in ws3[(sb, r_chk)]]
                exp = [0] * len(got)
                rad = r_chk + 4
                for wx in range(-rad, rad + 1):
                    for wy in range(-rad, rad + 1):
                        for wz in range(-rad, rad + 1):
                            if (wx + wy + wz) & 1:
                                continue
                            ubw = [(px + wx, py + wy, pz + wz) for px, py, pz in ub]
                            if max(1, min(fd(a, p) for a in ua3 for p in ubw)) != r_chk:
                                continue
                            if r_chk == 1 and len(set(ua3) | set(ubw)) < 4:
                                continue
                            if min(fd(u0_3, p) for p in ubw) <= k_chk:
                                continue
                            qb = min(
                                best_q_map[sb][(a[0] - wx, a[1] - wy, a[2] - wz)][1]
                                for a in ua3
                                if max(1, min(fd(a, p) for p in ubw)) == r_chk
                            )
                            exp[qb] += 1
                check(got == exp, f"S3->S1 BF mismatch r={r_chk} sb={sb}")

    # Precompute ~shifted ball and s1_bs masks on Gs for S2/S3 (u0 in B(5) around origin).
    ball_keep_cache = {}

    def get_ball_keep_s(k, sh0):
        key = (k, sh0)
        v = ball_keep_cache.get(key)
        if v is None:
            bl = gs.ball[k]
            v = ~((bl << sh0) if sh0 >= 0 else (bl >> (-sh0)))
            ball_keep_cache[key] = v
        return v

    s1_keep_cache = {}

    def get_s1_keep_s(k, sh0):
        key = (k, sh0)
        v = s1_keep_cache.get(key)
        if v is None:
            if sh0 >= 0:
                v = [~(s1_bs[sb][k] << sh0) for sb in range(n1)]
            else:
                ns = -sh0
                v = [~(s1_bs[sb][k] >> ns) for sb in range(n1)]
            s1_keep_cache[key] = v
        return v

    def make_s2_s3_bounds(shapes, d_val, diam_a, nb, bk_fn, ex_s1, ha_s2, b1_rmax, b2_rmax,
                          compat_v=True, use_ex_s2=False):
        if use_ex_s2:
            check(b1_rmax == r_s and b2_rmax == r_s and diam_a <= 2, "use_ex_s2 params")
        accs = [new_rec(r_2, diam_a, 1) for _ in range(nb * 3)]
        for ua, _ in shapes:
            bk = bk_fn(ua)
            a_s = [gs.dilate(gs.ball[r], ua, 1) for r in range(r_s + 1)]
            a_l = {r: gl.dilate(gl.ball[r], ua, 1) for r in range(r_s, r_2 + 1)}
            veq_s = [0] * (r_s + 1)
            if compat_v and len(ua) == 2:
                veq_s[1] = a_s[1] & ~a_s[0]
            elif (not compat_v) and len(ua) == 1:
                veq_s[1] = a_s[1] & ~a_s[0]
            else:
                veq_s[1] = a_s[1]
            for r in range(2, r_s + 1):
                veq_s[r] = a_s[r] & ~a_s[r - 1]

            ws1_s = split_s1(gs, ua, a_s, 1, r_s, neg_u_qs, True) if ex_s1 else None
            wd1_s = prep_weq_s(ua, a_s, s2d1) if use_ex_s2 else None
            wd2_s = prep_weq_s(ua, a_s, s2d2) if use_ex_s2 else None
            if ha_s2 and not use_ex_s2:
                pd1_s = build_ha_planes(gs, a_s, s2d1, 1, r_s, lambda u: bk1_map[len(u)], nb1)
                pd2_s = build_ha_planes(gs, a_s, s2d2, 1, r_s, lambda u: bk2_map[len(u)], nb2)
            else:
                pd1_s = {}
                pd2_s = {}
            ps3_s = {}
            ps1_s = {}
            for r in range(1, r_s + 1):
                sm = a_s[1] if r == 1 else (a_s[r] & ~a_s[r - 1])
                parts = partition_shell(gs, ua, sm, r)
                if not ha_s2 and not use_ex_s2:
                    pd1_s[r] = [merge_hv(parts, hv_d1_s[r][k]) for k in range(nb1)]
                    pd2_s[r] = [merge_hv(parts, hv_d2_s[r][k]) for k in range(nb2)]
                ps3_s[r] = [merge_hv(parts, hv_s3_s[di][r][0]) for di in range(3)]
                if not ex_s1:
                    br = 1 if r == 1 else (2 if r == 2 else 3)
                    ps1_s[r] = [
                        [merge_hv(parts, hv_s1_s[r][cb][q2]) for q2 in range(nq_cb[(cb, br)])]
                        for cb in range(n_cls)
                    ]

            def record_raw_s(r, bms):
                br = 1 if r == 1 else (2 if r == 2 else 3)
                vc = veq_s[r].bit_count()
                ad1 = [planes_total(pd1_s[r][k]) for k in range(nb1)]
                ad2 = [planes_total(pd2_s[r][k]) for k in range(nb2)]
                a3 = [planes_total(ps3_s[r][di]) for di in range(3)]
                s1_cb = []
                if ex_s1:
                    for cb in range(n_cls):
                        s1_cb.append([0] * nq_cb[(cb, br)])
                    for sb in range(n1):
                        cb, mb = s1_meta[sb]
                        arr = s1_cb[cb]
                        for q2, mq in enumerate(ws1_s[(sb, r)]):
                            if mq:
                                arr[q2] += mb * mq.bit_count()
                else:
                    for cb in range(n_cls):
                        s1_cb.append([planes_total(pl) for pl in ps1_s[r][cb]])
                for bm in bms:
                    ac = accs[bk * 3 + bm]
                    for cb in range(n_cls):
                        off, nq = s1_off[(cb, br)], nq_cb[(cb, br)]
                        upd_suf(ac["cs1"][r], off, s1_cb[cb], nq)
                        upd_suf(ac["cm1"][r], off, s1_cb[cb], nq)
                    upd_suf(ac["csd1"][r], 0, ad1, nb1)
                    upd_suf(ac["cmd1"][r], 0, ad1, nb1)
                    upd_suf(ac["csd2"][r], 0, ad2, nb2)
                    upd_suf(ac["cmd2"][r], 0, ad2, nb2)
                    if vc > ac["csv"][r]:
                        ac["csv"][r] = vc
                    if vc > ac["cmv"][r]:
                        ac["cmv"][r] = vc
                    for di in range(3):
                        if a3[di] > ac["cs3"][r][di]:
                            ac["cs3"][r][di] = a3[di]
                        if a3[di] > ac["cm3"][r][di]:
                            ac["cm3"][r][di] = a3[di]

            def eval_filtered(b, bms, rmax):
                for r in range(rmax + 1, r_s + 1):
                    record_raw_s(r, bms)
                if rmax <= 0:
                    return
                um = a_s[1] if b == 1 else (a_s[2] & ~a_s[1])
                u0_shs = [gs.shift_of(*u0) for u0 in gs.pts_of(um)]
                for r in range(1, rmax + 1):
                    br = 1 if r == 1 else (2 if r == 2 else 3)
                    if b == 1:
                        ks = (r,)
                    else:
                        ksc = (r + 1) if d_val == 1 else (r if d_val == 2 else (r - 1 if r >= 2 else 1))
                        ks = tuple(sorted({1, r, ksc}))
                    for sh0 in u0_shs:
                        res_k = {}
                        for k in ks:
                            kb = get_ball_keep_s(k, sh0)
                            vc = (veq_s[r] & kb).bit_count()
                            if use_ex_s2:
                                ad1 = [0] * nb1
                                for sb, (bk_, mb_) in enumerate(d1_meta):
                                    bl = d1_bs[sb][k]
                                    fb = (bl << sh0) if sh0 >= 0 else (bl >> (-sh0))
                                    ad1[bk_] += mb_ * (wd1_s[sb][r] & ~fb).bit_count()
                                ad2 = [0] * nb2
                                for sb, (bk_, mb_) in enumerate(d2_meta):
                                    bl = d2_bs[sb][k]
                                    fb = (bl << sh0) if sh0 >= 0 else (bl >> (-sh0))
                                    ad2[bk_] += mb_ * (wd2_s[sb][r] & ~fb).bit_count()
                            else:
                                ad1 = [planes_sum(pd1_s[r][j], kb) for j in range(nb1)]
                                ad2 = [planes_sum(pd2_s[r][j], kb) for j in range(nb2)]
                            a3 = [planes_sum(ps3_s[r][di], kb) for di in range(3)]
                            if ex_s1:
                                f1 = get_s1_keep_s(k, sh0)
                                s1_cb = [[0] * nq_cb[(cb, br)] for cb in range(n_cls)]
                                for sb in range(n1):
                                    cb, mb = s1_meta[sb]
                                    arr = s1_cb[cb]
                                    fk = f1[sb]
                                    for q2, mq in enumerate(ws1_s[(sb, r)]):
                                        if mq:
                                            arr[q2] += mb * (mq & fk).bit_count()
                            else:
                                s1_cb = [
                                    [planes_sum(pl, kb) for pl in ps1_s[r][cb]]
                                    for cb in range(n_cls)
                                ]
                            res_k[k] = (s1_cb, ad1, ad2, a3, vc)
                        for bm in bms:
                            if bm == 0:
                                ks_, km_ = r, r
                            elif bm == 1:
                                ks_, km_ = (r + 1 if d_val == 1 else r), r
                            else:
                                ks_ = (r + 1) if d_val == 1 else (r if d_val == 2 else (r - 1 if r >= 2 else 1))
                                km_ = 1
                            s1s_, d1s_, d2s_, a3s, vcs = res_k[ks_]
                            s1m_, d1m_, d2m_, a3m, vcm = res_k[km_]
                            ac = accs[bk * 3 + bm]
                            for cb in range(n_cls):
                                off, nq = s1_off[(cb, br)], nq_cb[(cb, br)]
                                upd_suf(ac["cs1"][r], off, s1s_[cb], nq)
                                upd_suf(ac["cm1"][r], off, s1m_[cb], nq)
                            upd_suf(ac["csd1"][r], 0, d1s_, nb1)
                            upd_suf(ac["cmd1"][r], 0, d1m_, nb1)
                            upd_suf(ac["csd2"][r], 0, d2s_, nb2)
                            upd_suf(ac["cmd2"][r], 0, d2m_, nb2)
                            if vcs > ac["csv"][r]:
                                ac["csv"][r] = vcs
                            if vcm > ac["cmv"][r]:
                                ac["cmv"][r] = vcm
                            for di in range(3):
                                if a3s[di] > ac["cs3"][r][di]:
                                    ac["cs3"][r][di] = a3s[di]
                                if a3m[di] > ac["cm3"][r][di]:
                                    ac["cm3"][r][di] = a3m[di]

            eval_filtered(1, (0,), b1_rmax)
            eval_filtered(2, (1, 2), b2_rmax)

            # r = 6..8: unfiltered H_v on Gl (fast, tight, zero u0 loop).
            for r in range(r_s + 1, r_2 + 1):
                sm = a_l[r] & ~a_l[r - 1]
                vc = sm.bit_count()
                parts = partition_shell(gl, ua, sm, r)
                ad1 = [0] * nb1
                ad2 = [0] * nb2
                a3 = [0, 0, 0]
                s1_cb = [[0] * nq_cb[(cb, 3)] for cb in range(n_cls)]
                for sh, pa in parts:
                    pa0 = (pa >> sh) if sh >= 0 else (pa << (-sh))
                    for j in range(nb1):
                        ad1[j] += planes_sum(hv_d1_l[r][j], pa0)
                    for j in range(nb2):
                        ad2[j] += planes_sum(hv_d2_l[r][j], pa0)
                    for di in range(3):
                        a3[di] += planes_sum(hv_s3_l[di][r][0], pa0)
                    for cb in range(n_cls):
                        arr = s1_cb[cb]
                        for q2, pl in enumerate(hv_s1_l[r][cb]):
                            arr[q2] += planes_sum(pl, pa0)
                for bm in (0, 1, 2):
                    ac = accs[bk * 3 + bm]
                    for cb in range(n_cls):
                        off, nq = s1_off[(cb, 3)], nq_cb[(cb, 3)]
                        upd_suf(ac["cs1"][r], off, s1_cb[cb], nq)
                        upd_suf(ac["cm1"][r], off, s1_cb[cb], nq)
                    upd_suf(ac["csd1"][r], 0, ad1, nb1)
                    upd_suf(ac["cmd1"][r], 0, ad1, nb1)
                    upd_suf(ac["csd2"][r], 0, ad2, nb2)
                    upd_suf(ac["cmd2"][r], 0, ad2, nb2)
                    if vc > ac["csv"][r]:
                        ac["csv"][r] = vc
                    if vc > ac["cmv"][r]:
                        ac["cmv"][r] = vc
                    for di in range(3):
                        if a3[di] > ac["cs3"][r][di]:
                            ac["cs3"][r][di] = a3[di]
                        if a3[di] > ac["cm3"][r][di]:
                            ac["cm3"][r][di] = a3[di]
        for ac in accs:
            finalize_rec(ac)
        return accs

    r_d1 = make_s2_s3_bounds(s2d1, 1, 2, nb1, lambda u: bk1_map[len(u)], True, True,
                             r_s, r_s, use_ex_s2=ex_s2)
    r_d2 = make_s2_s3_bounds(s2d2, 2, 2, nb2, lambda u: bk2_map[len(u)], True, True,
                             r_s, r_s, use_ex_s2=ex_s2)
    r_s3 = []
    s3_rm = r_s if s3_full else 0
    for d in (1, 2, 3):
        r_s3.extend(make_s2_s3_bounds(s3s[d - 1], d, 3, 1, lambda u: 0,
                                      s3_full, s3_full, s3_rm, s3_rm))
    r_v = make_s2_s3_bounds([(((0, 0, 0),), 1)], 4, 0, 1, lambda u: 0, False, False, r_s, 0, compat_v=False)
    r_s4 = []
    for bm in (0, 1):
        ac = new_rec(r_2, 0, 2)
        ra = r_v[0] if bm == 0 else r_v[2]
        rb = r_v[2]
        for r in range(1, r_2 + 1):
            ac["cs1"][r] = ac["cm1"][r] = [ra["cs1"][r][i] + rb["cs1"][r][i] for i in range(ns1)]
            ac["csd1"][r] = ac["cmd1"][r] = [ra["csd1"][r][i] + rb["csd1"][r][i] for i in range(nb1)]
            ac["csd2"][r] = ac["cmd2"][r] = [ra["csd2"][r][i] + rb["csd2"][r][i] for i in range(nb2)]
            ac["csv"][r] = ac["cmv"][r] = ra["csv"][r] + rb["csv"][r]
        for r in range(1, r_3 + 1):
            ac["cs3"][r] = ac["cm3"][r] = [ra["cs3"][r][di] + rb["cs3"][r][di] for di in range(3)]
        r_s4.append(ac)

    all_recs = s1_recs + r_d1 + r_d2 + r_s3 + r_s4
    check(len(all_recs) == nst, "NST mismatch")
    mono_groups = []
    for cb in range(n_cls):
        for b in (1, 2, 3):
            off = s1_off[(cb, b)]
            mono_groups.append(list(range(off, off + nq_cb[(cb, b)])))
    for bm in range(3):
        mono_groups.append([s2d1_off + k * 3 + bm for k in range(nb1)])
        mono_groups.append([s2d2_off + k * 3 + bm for k in range(nb2)])

    return {
        "mode": mode, "n_cls": n_cls, "nc": nc, "n1": n1,
        "sum_xi": sum_xi, "max_fp": max_fp,
        "nb1": nb1, "nb2": nb2, "sz1": sz1, "sz2": sz2,
        "m1_bk": m1_bk, "m2_bk": m2_bk, "m3_tot": m3_tot,
        "n_s2d1": len(s2d1), "n_s2d2": len(s2d2), "n_s3": [len(x) for x in s3s],
        "w_walk": w_walk, "nq_cb": nq_cb, "s1_off": s1_off,
        "ns1": ns1, "s2d1_off": s2d1_off, "s2d2_off": s2d2_off,
        "s3_off": s3_off, "s4_off": s4_off, "nst": nst,
        "r_m": r_m, "r_2": r_2, "r_3": r_3,
        "recs": all_recs, "mono_groups": mono_groups,
    }


# --- Exact zero-float dyadic (scale 2^80) supersolution verifier ---

BITS = 80
ONE = 1 << BITS
MASK = ONE - 1


def ceil_frac(f):
    check(f >= 0, "ceil_frac negative")
    return (f.numerator * ONE + f.denominator - 1) // f.denominator


def mul_hi(a, b):
    return (a * b + MASK) >> BITS


def exp_m1_mx_hi(t):
    """Return exact dyadic integer >= (exp(t / ONE) - 1 - t / ONE) * ONE for t >= 0."""
    check(t >= 0, "exp domain")
    if t == 0:
        return 0
    term = t  # n = 1: t^1 / 1!
    acc = 0
    k = 1
    while True:
        k += 1
        den = k * ONE
        term = (term * t + den - 1) // den
        acc += term
        if (k + 1) * ONE > 2 * t and (term <= 1 or k >= 80):
            break
    # Geometric remainder: sum_{m >= k+1} t^m / m! <= (t^k / k!) * t / (k + 1 - t).
    rem_den = (k + 1) * ONE - t
    check(rem_den > 0, "exp remainder denom")
    rem = (term * t + rem_den - 1) // rem_den
    return acc + rem


def tails_of(vec):
    s = len(vec) - 1
    out = [0] * (s + 1)
    acc = 0
    for k in range(s, -1, -1):
        acc += vec[k]
        out[k] = acc
    return out


def vec_from_tails(tl):
    s = len(tl) - 1
    out = [0] * (s + 1)
    for k in range(s):
        d = tl[k] - tl[k + 1]
        check(d >= 0, "non-monotone tails")
        out[k] = d
    out[s] = tl[s]
    return out


def certify_threshold(mdl, p0, z, s_cap, c_bound):
    """Find and rigorously verify dyadic supersolutions (E*, Z*) at (p0, z)."""
    check(Fraction(0) < p0 and Fraction(0) < z < Fraction(1), "p0/z range")
    nst = mdl["nst"]
    ns1 = mdl["ns1"]
    n_cls = mdl["n_cls"]
    nc = mdl["nc"]
    nb1, nb2 = mdl["nb1"], mdl["nb2"]
    m1_bk, m2_bk, m3_tot = mdl["m1_bk"], mdl["m2_bk"], mdl["m3_tot"]
    s1_off, nq_cb = mdl["s1_off"], mdl["nq_cb"]
    s2d1_off, s2d2_off, s3_off, s4_off = mdl["s2d1_off"], mdl["s2d2_off"], mdl["s3_off"], mdl["s4_off"]
    r_2, r_3 = mdl["r_2"], mdl["r_3"]
    sum_xi, max_fp = mdl["sum_xi"], mdl["max_fp"]
    recs = mdl["recs"]
    mono_groups = mdl["mono_groups"]
    w_s1 = [s1_off[(cb, 3)] + nq_cb[(cb, 3)] - 1 for cb in range(n_cls)]

    # Exact Fraction constants, rounded UP to multiples of 2^-80.
    mu = p0 * (Fraction(sum_xi) + max_fp * (Fraction(1) / z + z - 2))
    check(mu < 1, "mu >= 1")
    w4_f = [Fraction(0)] * (s_cap + 1)
    for s in range(4, 13):
        ps = p0 ** s
        wd = mdl["w_walk"][s]
        for d in range(1, s + 1):
            w4_f[d if d < s_cap else s_cap] += ps * wd[d] / (z ** d)
    w4_f[s_cap] += Fraction(14) * (mu ** 13) / (Fraction(1) - mu)
    w4_hi = [ceil_frac(x) for x in w4_f]
    w4_nz = [(d, w4_hi[d]) for d in range(1, s_cap + 1) if w4_hi[d] > 0]
    w4t_hi = ceil_frac(sum(w4_f))

    q1_hi = ceil_frac(p0 / z)
    qd1_hi = ceil_frac((p0 * p0) / z)
    qd2_hi = ceil_frac((p0 * p0) / (z * z))
    q3_hi = [ceil_frac((p0 ** 3) / (z ** d)) for d in (1, 2, 3)]
    zp_hi = [ceil_frac(z ** r) for r in range(s_cap + 1)]

    # Precompile per-state sparse (r -> list of (target_idx, count_sc, count_m))
    # for r = 1..r_m, plus shared (diamA, mt) tail lists for r = r_m+1..s_cap-1
    # and r >= s_cap tail weights.
    r_m = mdl["r_m"]
    check(s_cap >= 13 and r_m < s_cap and r_2 <= r_m and r_3 <= r_m, "cutoff order")
    comp_r = []
    tail_keys = sorted({(rc["diamA"], rc["mt"]) for rc in recs})
    tail_items = {}
    tail_s_map = {}
    for da, mt in tail_keys:
        tr = {}
        for r in range(r_m + 1, s_cap):
            items = []
            u1 = sh_ub(r, da + 1) * mt
            for cb in range(n_cls):
                items.append((w_s1[cb], nc[cb] * u1))
            items.append((s4_off + 1, sh_ub(r, da) * mt))
            u2 = sh_ub(r, da + 2) * mt
            for k in range(nb1):
                items.append((s2d1_off + k * 3 + 2, m1_bk[k] * u2))
            for k in range(nb2):
                items.append((s2d2_off + k * 3 + 2, m2_bk[k] * u2))
            u3 = sh_ub(r, da + 3) * mt
            for di in range(3):
                items.append((s3_off + di * 3 + 2, m3_tot[di] * u3))
            tr[r] = items
        tail_items[(da, mt)] = tr
        ts = []
        t1 = tail_sh_ub_frac(z, s_cap, da + 1) * mt
        for cb in range(n_cls):
            ts.append((w_s1[cb], ceil_frac(nc[cb] * t1)))
        ts.append((s4_off + 1, ceil_frac(tail_sh_ub_frac(z, s_cap, da) * mt)))
        t2 = tail_sh_ub_frac(z, s_cap, da + 2) * mt
        for k in range(nb1):
            ts.append((s2d1_off + k * 3 + 2, ceil_frac(m1_bk[k] * t2)))
        for k in range(nb2):
            ts.append((s2d2_off + k * 3 + 2, ceil_frac(m2_bk[k] * t2)))
        t3 = tail_sh_ub_frac(z, s_cap, da + 3) * mt
        for di in range(3):
            ts.append((s3_off + di * 3 + 2, ceil_frac(m3_tot[di] * t3)))
        tail_s_map[(da, mt)] = ts
    st_tkey = [(rc["diamA"], rc["mt"]) for rc in recs]
    for rc in recs:
        r1 = rc["R1"]
        check(1 <= r1 <= r_m, "r1 cutoff")
        da = rc["diamA"]
        mt = rc["mt"]
        by_r = [None] * (r_m + 1)
        for r in range(1, r_m + 1):
            items = []
            if r <= r1:
                br = 1 if r == 1 else (2 if r == 2 else 3)
                rs, rm = rc["cs1"][r], rc["cm1"][r]
                seen_s = seen_m = 0
                for cb in range(n_cls):
                    off = s1_off[(cb, br)]
                    for i in range(off, off + nq_cb[(cb, br)]):
                        if rs[i] or rm[i]:
                            items.append((i, rs[i], rm[i]))
                            seen_s += rs[i]
                            seen_m += rm[i]
                check(seen_s == sum(rs) and seen_m == sum(rm), "cs1/cm1 outside br")
                vs, vm = rc["csv"][r], rc["cmv"][r]
                if vs or vm:
                    items.append((s4_off + (0 if r == 1 else 1), vs, vm))
            else:
                u1 = sh_ub(r, da + 1) * mt
                for cb in range(n_cls):
                    c = nc[cb] * u1
                    items.append((w_s1[cb], c, c))
                uv = sh_ub(r, da) * mt
                items.append((s4_off + 1, uv, uv))
            if r <= r_2:
                bm = 0 if r == 1 else (1 if r == 2 else 2)
                for k in range(nb1):
                    cs, cm = rc["csd1"][r][k], rc["cmd1"][r][k]
                    if cs or cm:
                        items.append((s2d1_off + k * 3 + bm, cs, cm))
                for k in range(nb2):
                    cs, cm = rc["csd2"][r][k], rc["cmd2"][r][k]
                    if cs or cm:
                        items.append((s2d2_off + k * 3 + bm, cs, cm))
            else:
                u2 = sh_ub(r, da + 2) * mt
                for k in range(nb1):
                    c = m1_bk[k] * u2
                    items.append((s2d1_off + k * 3 + 2, c, c))
                for k in range(nb2):
                    c = m2_bk[k] * u2
                    items.append((s2d2_off + k * 3 + 2, c, c))
            if r <= r_3:
                bm = 0 if r == 1 else (1 if r == 2 else 2)
                for di in range(3):
                    cs, cm = rc["cs3"][r][di], rc["cm3"][r][di]
                    if cs or cm:
                        items.append((s3_off + di * 3 + bm, cs, cm))
            else:
                u3 = sh_ub(r, da + 3) * mt
                for di in range(3):
                    c = m3_tot[di] * u3
                    items.append((s3_off + di * 3 + 2, c, c))
            by_r[r] = items
        comp_r.append(by_r)

    def phi_hi(e_mat):
        """Compute rigorous dyadic upper bound (nE, exm_hi) with Phi(E) <=_dom nE."""
        y = [[0] * (s_cap + 1) for _ in range(nst)]
        for i in range(ns1):
            ei, yi = e_mat[i], y[i]
            for k in range(s_cap - 1):
                yi[k + 1] = (q1_hi * ei[k] + MASK) >> BITS
            yi[s_cap] = (q1_hi * (ei[s_cap - 1] + ei[s_cap]) + MASK) >> BITS
        for i in range(s2d1_off, s2d1_off + nb1 * 3):
            ei, yi = e_mat[i], y[i]
            for k in range(s_cap - 1):
                yi[k + 1] = (qd1_hi * ei[k] + MASK) >> BITS
            yi[s_cap] = (qd1_hi * (ei[s_cap - 1] + ei[s_cap]) + MASK) >> BITS
        for i in range(s2d2_off, s2d2_off + nb2 * 3):
            ei, yi = e_mat[i], y[i]
            for k in range(s_cap - 2):
                yi[k + 2] = (qd2_hi * ei[k] + MASK) >> BITS
            yi[s_cap] = (qd2_hi * (ei[s_cap - 2] + ei[s_cap - 1] + ei[s_cap]) + MASK) >> BITS
        for di in range(3):
            d = di + 1
            qd = q3_hi[di]
            for bm in range(3):
                i = s3_off + di * 3 + bm
                ei, yi = e_mat[i], y[i]
                for k in range(s_cap - d):
                    yi[k + d] = (qd * ei[k] + MASK) >> BITS
                yi[s_cap] = (qd * sum(ei[s_cap - d:]) + MASK) >> BITS
        for bm in (0, 1):
            i = s4_off + bm
            ei, yi = e_mat[i], y[i]
            for d, wd in w4_nz:
                for k in range(s_cap + 1):
                    idx = k + d if k + d < s_cap else s_cap
                    yi[idx] += (wd * ei[k] + MASK) >> BITS

        # Precompute shared r > r_m tail contributions for each distinct (diamA, mt).
        tail_x = {}
        for key in tail_keys:
            tx = [0] * (s_cap + 1)
            tr = tail_items[key]
            for r in range(r_m + 1, s_cap):
                zr = zp_hi[r]
                items = tr[r]
                a_s = 0
                for ti, c in items:
                    a_s += c * y[ti][s_cap]
                if a_s:
                    tx[s_cap] += (a_s * zr + MASK) >> BITS
                for j in range(1, s_cap - r):
                    sj = j + r
                    acc = 0
                    for ti, c in items:
                        acc += c * y[ti][sj]
                    if acc:
                        tx[j] += (acc * zr + MASK) >> BITS
            for ti, wh in tail_s_map[key]:
                ys = y[ti][s_cap]
                if ys:
                    tx[s_cap] += (wh * ys + MASK) >> BITS
            tail_x[key] = tx

        ne = [None] * nst
        exm = [0] * nst
        for st in range(nst):
            tx = tail_x[st_tkey[st]]
            xsc = list(tx)
            xm = list(tx)
            by_r = comp_r[st]
            for r in range(1, r_m + 1):
                zr = zp_hi[r]
                items = by_r[r]
                # Accumulate exact integer sums before multiplying by zr and rounding UP.
                lim = s_cap - r
                as_s = 0
                am_s = 0
                for ti, cs, cm in items:
                    ys = y[ti][s_cap]
                    if ys:
                        as_s += cs * ys
                        am_s += cm * ys
                if as_s:
                    xsc[s_cap] += (as_s * zr + MASK) >> BITS
                if am_s:
                    xm[s_cap] += (am_s * zr + MASK) >> BITS
                for j in range(1, lim):
                    sj = j + r
                    a_s = 0
                    a_m = 0
                    for ti, cs, cm in items:
                        yv = y[ti][sj]
                        if yv:
                            a_s += cs * yv
                            a_m += cm * yv
                    if a_s:
                        xsc[j] += (a_s * zr + MASK) >> BITS
                    if a_m:
                        xm[j] += (a_m * zr + MASK) >> BITS
            tot = sum(xm[1:])
            if tot > 12 * ONE:
                return None, None
            # Lower bounds o_lo[i], g_lo[i] for 0 <= i < s_cap; push all excess into G[s_cap].
            o_lo = [0] * s_cap
            o_lo[0] = ONE
            o_lo[1] = xm[1]
            g_vec = [0] * (s_cap + 1)
            g_sum = 0
            for i in range(2, s_cap):
                acc = 0
                for j in range(1, i):
                    acc += j * xm[j] * o_lo[i - j]
                gi = acc // (i * ONE)
                g_vec[i] = gi
                g_sum += gi
                o_lo[i] = xm[i] + gi
            g_tot_hi = exp_m1_mx_hi(tot)
            check(g_tot_hi >= g_sum, "g_tot_hi < g_sum")
            g_vec[s_cap] = g_tot_hi - g_sum
            exm[st] = ONE + tot + g_tot_hi
            ev = [ONE] + [xsc[k] + g_vec[k] for k in range(1, s_cap + 1)]
            ne[st] = ev
        return ne, exm

    def enforce_mono(e_mat):
        out = list(e_mat)
        for grp in mono_groups:
            if len(grp) <= 1:
                continue
            suf = [0] * (s_cap + 1)
            for i in grp:
                tl = tails_of(out[i])
                for k in range(s_cap + 1):
                    if tl[k] > suf[k]:
                        suf[k] = tl[k]
                out[i] = vec_from_tails(suf)
        return out

    def is_dom_all(lhs, rhs):
        for st in range(nst):
            tl = tails_of(lhs[st])
            tr = tails_of(rhs[st])
            for k in range(s_cap + 1):
                if tl[k] > tr[k]:
                    return False
        return True

    # Find candidate E* via monotone iteration + periodic geometric extrapolation.
    e_cur = [[ONE] + [0] * s_cap for _ in range(nst)]
    t_prev = None
    d_prev_sum = 0
    e_star = None
    iters_used = 0
    for it in range(1, 1501):
        iters_used = it
        ne, _ = phi_hi(e_cur)
        check(ne is not None, f"E diverged at iter {it}")
        ne_m = enforce_mono(ne)
        if is_dom_all(ne, e_cur):
            e_star = e_cur
            break
        t_cur = [tails_of(ne_m[i]) for i in range(nst)]
        if t_prev is not None:
            d_sum = sum(
                max(0, t_cur[i][k] - t_prev[i][k])
                for i in range(nst) for k in range(s_cap + 1)
            )
            if it >= 60 and it % 20 == 0 and 0 < d_sum < d_prev_sum:
                # Extrapolate candidate supersolution with 2x safety factor.
                mult = (2 * d_sum) // (d_prev_sum - d_sum) + 4
                if mult > 600:
                    mult = 600
                for fac in (mult, mult * 2):
                    e_try = []
                    for i in range(nst):
                        tl = [0] * (s_cap + 1)
                        run = 0
                        for k in range(s_cap, -1, -1):
                            dk = t_cur[i][k] - t_prev[i][k]
                            val = t_cur[i][k] + (fac * dk if dk > 0 else 0)
                            if val < run:
                                val = run
                            run = val
                            tl[k] = val
                        e_try.append(vec_from_tails(tl))
                    e_try = enforce_mono(e_try)
                    nt, _ = phi_hi(e_try)
                    if nt is not None and is_dom_all(nt, e_try):
                        e_star = e_try
                        break
                if e_star is not None:
                    break
            d_prev_sum = d_sum
        t_prev = t_cur
        e_cur = ne_m
    check(e_star is not None, "failed to find E* supersolution")

    # Independent strict verification of E* invariants (base case, monotonicity, Phi(E*) <=_dom E*).
    for st in range(nst):
        check(all(v >= 0 for v in e_star[st]), "E* negative entry")
        check(sum(e_star[st]) >= ONE, "E* base case T_0 < 1")
    for grp in mono_groups:
        for a, b in zip(grp, grp[1:]):
            ta, tb = tails_of(e_star[a]), tails_of(e_star[b])
            check(all(ta[k] <= tb[k] for k in range(s_cap + 1)), "E* monotonicity")
    e_chk, exm_chk = phi_hi(e_star)
    check(e_chk is not None and is_dom_all(e_chk, e_star), "E* supersolution check failed")

    # Build exact upper-bound spine matrix M_hi (dyadic scale 2^80).
    nw_hi = [0] * nst
    for i in range(ns1):
        nw_hi[i] = q1_hi
    for i in range(s2d1_off, s2d1_off + nb1 * 3):
        nw_hi[i] = qd1_hi
    for i in range(s2d2_off, s2d2_off + nb2 * 3):
        nw_hi[i] = qd2_hi
    for di in range(3):
        for bm in range(3):
            nw_hi[s3_off + di * 3 + bm] = q3_hi[di]
    nw_hi[s4_off] = nw_hi[s4_off + 1] = w4t_hi

    m_hi = [[0] * nst for _ in range(nst)]
    for st in range(nst):
        ems = exm_chk[st]
        fo = ems - ONE
        check(fo >= 0, "exm < 1")
        row = m_hi[st]
        by_r = comp_r[st]
        for r in range(1, r_m + 1):
            zr = zp_hi[r]
            for ti, cs, cm in by_r[r]:
                # (cs + fo * cm) * zr * nw_hi[ti], rounded UP
                cf = cs * ONE + cm * fo
                row[ti] += mul_hi(mul_hi(cf, zr), nw_hi[ti])
        tr = tail_items[st_tkey[st]]
        for r in range(r_m + 1, s_cap):
            zr = zp_hi[r]
            for ti, c in tr[r]:
                row[ti] += mul_hi(mul_hi(c * ems, zr), nw_hi[ti])
        for ti, wh in tail_s_map[st_tkey[st]]:
            row[ti] += mul_hi(mul_hi(ems, wh), nw_hi[ti])

    # Find monotone Perron vector v via power iteration, then construct Z* = alpha * v.
    v = [ONE] * nst
    for _ in range(120):
        nv = [sum(mul_hi(m_hi[i][j], v[j]) for j in range(nst) if m_hi[i][j]) for i in range(nst)]
        for grp in mono_groups:
            for a, b in zip(grp, grp[1:]):
                if nv[b] < nv[a]:
                    nv[b] = nv[a]
        mx = max(nv)
        check(mx > 0, "zero Perron vector")
        v = [(x * ONE + mx - 1) // mx for x in nv]
    mv = [sum(mul_hi(m_hi[i][j], v[j]) for j in range(nst) if m_hi[i][j]) for i in range(nst)]
    rho_hi = Fraction(0)
    alpha = 0
    for i in range(nst):
        check(v[i] > mv[i], f"spine not contracting at state {i}")
        ri = Fraction(mv[i], v[i])
        if ri > rho_hi:
            rho_hi = ri
        # Need alpha * (v[i] - mv[i]) >= exm_chk[i] * ONE (plus small slack for rounding)
        gap = v[i] - mv[i]
        need = (exm_chk[i] * ONE + gap - 1) // gap
        if need > alpha:
            alpha = need
    alpha += ONE  # generous margin for dyadic rounding in mul_hi
    z_star = [mul_hi(alpha, v[i]) for i in range(nst)]
    # Tighten Z* downward by 40 monotone iterations (still verifying strictly below).
    for _ in range(40):
        nz = [
            exm_chk[i] + sum(mul_hi(m_hi[i][j], z_star[j]) for j in range(nst) if m_hi[i][j])
            for i in range(nst)
        ]
        for grp in mono_groups:
            for a, b in zip(grp, grp[1:]):
                if nz[b] < nz[a]:
                    nz[b] = nz[a]
        if all(nz[i] <= z_star[i] for i in range(nst)):
            z_star = nz
        else:
            break

    # Independent strict verification of Z*.
    for grp in mono_groups:
        for a, b in zip(grp, grp[1:]):
            check(z_star[a] <= z_star[b], "Z* monotonicity")
    for i in range(nst):
        rhs = exm_chk[i] + sum(mul_hi(m_hi[i][j], z_star[j]) for j in range(nst) if m_hi[i][j])
        check(z_star[i] >= exm_chk[i] >= ONE and rhs <= z_star[i], f"Z* check failed at {i}")

    # Exact Fraction prefactor:
    #   |B_L| * |B_R| <= (d+1)^4 / 4
    #   tree term <= (1/4) * W_bdy^2 * Z*[s4+1] * exm[s4+1] * (d+1)^4 * (p/p0)^((d+1)/2)
    #   direct term <= (1/2) * (d+1)^2 * (Xi*p0)^3 / (1 - Xi*p0) * (p/p0)^((d+1)/2)
    #   (and (d+1)^2 <= (d+1)^4 / 16 for d >= 3).
    w_bdy = Fraction(1) + (sum_xi * p0 / z) * (Fraction(1) + Fraction(14) * mu / (Fraction(1) - mu))
    z_root = Fraction(z_star[s4_off + 1], ONE)
    exm_root = Fraction(exm_chk[s4_off + 1], ONE)
    xp = sum_xi * p0
    check(xp < 1, "Xi * p0 >= 1")
    c_tree = Fraction(1, 4) * w_bdy * w_bdy * z_root * exm_root
    c_dir = Fraction(1, 32) * (xp ** 3) / (Fraction(1) - xp)
    c_tot = c_tree + c_dir
    if c_bound is not None:
        check(c_tot < c_bound, f"C_tot >= {c_bound}")
    max_es = max(e_star[i][s_cap] for i in range(nst))
    return {
        "iters": iters_used, "mu": mu, "rho_hi": rho_hi,
        "max_es": Fraction(max_es, ONE), "w_bdy": w_bdy,
        "z_root": z_root, "exm_root": exm_root, "c_tot": c_tot,
    }


# --- Check 5: UF simulator and Lemma 4 + Lemma 5 verification ---

def reduce_estar(bl, br, edges, e_star):
    b_set = bl | br
    adj = defaultdict(dict)

    def fp(s, t):
        par = {s: None}
        dq = deque([s])
        while dq:
            u = dq.popleft()
            if u == t:
                break
            for v, ei in adj[u].items():
                if v not in par:
                    par[v] = (u, ei)
                    dq.append(v)
        if t not in par:
            return None
        out = []
        cur = t
        while par[cur] is not None:
            p, ei = par[cur]
            out.append(ei)
            cur = p
        return out

    for ei in sorted(e_star):
        u, v = edges[ei]
        path = fp(u, v)
        if path is None:
            adj[u][v] = ei
            adj[v][u] = ei
        else:
            for e2 in path:
                a, b = edges[e2]
                del adj[a][b]
                del adj[b][a]
    while True:
        vis = set()
        found = False
        for b in sorted(b_set):
            if b in vis or not adj[b]:
                continue
            dq = deque([b])
            vis.add(b)
            bs = [b]
            while dq:
                u = dq.popleft()
                for v in adj[u]:
                    if v not in vis:
                        vis.add(v)
                        dq.append(v)
                        if v in b_set:
                            bs.append(v)
            if len(bs) >= 2:
                b1, b2 = bs[0], bs[1]
                path = fp(b1, b2)
                if (b1 in bl and b2 in br) or (b1 in br and b2 in bl):
                    return "DIRECT", set(path)
                for e2 in path:
                    a, c = edges[e2]
                    del adj[a][c]
                    del adj[c][a]
                found = True
                break
        if not found:
            break
    return "FOREST", {ei for u in adj for ei in adj[u].values()}


def decompose_mstar(edges, e0):
    inc = defaultdict(list)
    for ei in sorted(e0):
        u, v = edges[ei]
        inc[u].append(ei)
        inc[v].append(ei)
    mate = {}
    for v, lst in inc.items():
        for k in range(0, len(lst) - 1, 2):
            e1, e2 = lst[k], lst[k + 1]
            mate[(v, e1)] = e2
            mate[(v, e2)] = e1
    used = set()
    paths = []
    for v in sorted(inc.keys()):
        lst = inc[v]
        if len(lst) % 2 == 1:
            ei = lst[-1]
            if ei in used:
                continue
            cur_v, cur_e = v, ei
            ps = []
            while True:
                used.add(cur_e)
                ps.append(cur_e)
                a, b = edges[cur_e]
                nxt_v = b if a == cur_v else a
                if (nxt_v, cur_e) in mate:
                    cur_e = mate[(nxt_v, cur_e)]
                    cur_v = nxt_v
                else:
                    paths.append((v, nxt_v, ps))
                    break
    check(used == e0, "decompose_mstar incomplete")
    return paths


def merge_clusters(grown):
    nc = len(grown)
    cp = list(range(nc))

    def cf(x):
        while cp[x] != x:
            cp[x] = cp[cp[x]]
            x = cp[x]
        return x

    def cu(a, b):
        a, b = cf(a), cf(b)
        if a != b:
            cp[a] = b

    sv, se = {}, {}
    for ci, (cv, ce) in enumerate(grown):
        for v in cv:
            if v in sv:
                cu(ci, sv[v])
            else:
                sv[v] = ci
        for ei in ce:
            if ei in se:
                cu(ci, se[ei])
            else:
                se[ei] = ci
    out = defaultdict(lambda: [set(), set()])
    for ci, (cv, ce) in enumerate(grown):
        r = cf(ci)
        out[r][0] |= cv
        out[r][1] |= ce
    return [(a, b) for a, b in out.values()]


def run_uf_check(n_v, d_set, bl, br, edges, e_star, patch=None, check_dn=False, check_sh=False):
    b_set = bl | br
    n_e = len(edges)
    v_inc = [[] for _ in range(n_v)]
    full_adj = [[] for _ in range(n_v)]
    for ei, (u, v) in enumerate(edges):
        v_inc[u].append(ei)
        v_inc[v].append(ei)
        full_adj[u].append(v)
        full_adj[v].append(u)
    deg_e = [0] * n_v
    for ei in e_star:
        u, v = edges[ei]
        deg_e[u] ^= 1
        deg_e[v] ^= 1
    t_set = {v for v in d_set if deg_e[v] == 1}

    kind, e0 = reduce_estar(bl, br, edges, e_star)
    if kind == "DIRECT":
        if patch is not None:
            check(len(e0) >= patch["min_dist"], "direct path < d")
        return ("DIRECT", 0, 0, 0)
    paths = decompose_mstar(edges, e0)
    ends = [x for a, c, _ in paths for x in (a, c)]
    check(len(ends) == len(set(ends)), "M* not matching")
    check(t_set == {v for v in ends if v in d_set}, "T mismatch")
    b0 = {v for v in ends if v in b_set}
    bl_par = sum(1 for ei in e_star if edges[ei][0] in bl or edges[ei][1] in bl) % 2
    check((len(b0 & bl) % 2) == bl_par, "B_L parity mismatch")

    gp = list(range(n_v))
    gb = [v if v in b_set else -1 for v in range(n_v)]

    def gf(x):
        while gp[x] != x:
            gp[x] = gp[gp[x]]
            x = gp[x]
        return x

    g_edges = []
    birth = {}
    for j, (a, c, _) in enumerate(paths):
        ru, rv = gf(a), gf(c)
        check(ru != rv and not (gb[ru] != -1 and gb[rv] != -1), "M* joins B")
        if gb[ru] != -1:
            gp[rv] = ru
        else:
            gp[ru] = rv
        ek = ("M", j)
        g_edges.append((ek, a, c))
        birth[ek] = 0

    clusters = [({v}, set()) for v in sorted(t_set)]
    sh_clusters = [({v}, set()) for v in sorted(t_set)] if check_sh else None
    dn_cnt = [0] * n_e
    dn_par = list(range(n_v))

    def dn_find(x):
        while dn_par[x] != x:
            dn_par[x] = dn_par[dn_par[x]]
            x = dn_par[x]
        return x

    e_full = set()
    history = []
    cross = [0] * n_e
    eb = None
    t_star = None
    saw_split_a = 0
    t = 0
    while True:
        c_of = [-1] * n_v
        e_to_c = {}
        act_idx = []
        act_vs = {}
        for ci, (cv, ce) in enumerate(clusters):
            for v in cv:
                check(c_of[v] == -1, "vertex in 2 clusters")
                c_of[v] = ci
            if check_dn:
                for ei in ce:
                    e_to_c[ei] = ci
            p0 = all(edges[ei][0] in cv and edges[ei][1] in cv for ei in ce)
            p1 = all(ei in ce for v in cv for ei in v_inc[v])
            check(p0 or p1, "Lemma 3(1a)")
            if cv & b_set:
                check(p0, "Lemma 3(1d) boundary parity 0")
            elif len(cv & t_set) % 2 == 1:
                check(p0 if t % 2 == 0 else p1, "Lemma 3(1b)")
                act_idx.append(ci)
                act_vs[ci] = sorted(cv)
        if check_dn:
            for ei, (u, v) in enumerate(edges):
                ci = e_to_c.get(ei, -2)
                exp = (c_of[u] == ci) + (c_of[v] == ci) if ci >= 0 else 0
                check(dn_cnt[ei] == exp, "DN counter mismatch")
        if check_sh:
            nb_sp = {(frozenset(cv), frozenset(ce)) for cv, ce in clusters if not (cv & b_set)}
            nb_sh = {(frozenset(cv), frozenset(ce)) for cv, ce in sh_clusters if -1 not in cv}
            check(nb_sp == nb_sh, "Lemma 2(1)")
            bd_v_sp = {v for cv, _ in clusters if cv & b_set for v in cv if v not in b_set}
            bd_e_sp = {ei for cv, ce in clusters if cv & b_set for ei in ce}
            bd_v_sh = {v for cv, _ in sh_clusters if -1 in cv for v in cv if v != -1}
            bd_e_sh = {ei for cv, ce in sh_clusters if -1 in cv for ei in ce}
            check(bd_v_sp == bd_v_sh and bd_e_sp == bd_e_sh, "Lemma 2(2)")
        if not act_idx:
            break
        act_s = set(act_idx)
        for ei, (u, v) in enumerate(edges):
            cu, cv = c_of[u], c_of[v]
            if cu != cv:
                if cu in act_s:
                    cross[ei] += 1
                if cv in act_s:
                    cross[ei] += 1
        if eb is None:
            z_of = [gf(v) for v in range(n_v)]
            z_bdy = {r: gb[r] for r in set(z_of)}
            for ci in act_idx:
                zs = {z_of[v] for v in act_vs[ci]}
                if len(zs) > 1:
                    saw_split_a += 1
                    bs = [z_bdy[z] for z in zs]
                    check(all(b in bl for b in bs) or all(b in br for b in bs), "split A invariant")
            history.append((z_of, z_bdy, c_of, act_s, act_vs))
        if check_dn:
            dn_odd = defaultdict(int)
            for v in t_set:
                dn_odd[dn_find(v)] ^= 1
            dn_b = {dn_find(v) for v in b_set}
            dn_act = {v for v in range(n_v) if dn_odd[dn_find(v)] == 1 and dn_find(v) not in dn_b}
            for ei, (u, v) in enumerate(edges):
                inc = (u in dn_act) + (v in dn_act)
                if inc:
                    dn_cnt[ei] = min(2, dn_cnt[ei] + inc)
                    if dn_cnt[ei] == 2:
                        ru, rv = dn_find(u), dn_find(v)
                        if ru != rv:
                            dn_par[ru] = rv
        grown = []
        for ci, (cv, ce) in enumerate(clusters):
            if ci in act_s:
                nv, ne = set(cv), set(ce)
                for ei in ce:
                    nv.add(edges[ei][0])
                    nv.add(edges[ei][1])
                for v in cv:
                    ne.update(v_inc[v])
                grown.append((nv, ne))
            else:
                grown.append((cv, ce))
        clusters = merge_clusters(grown)
        if check_sh:
            sg = []
            for cv, ce in sh_clusters:
                if -1 not in cv and len(cv & t_set) % 2 == 1:
                    nv, ne = set(cv), set(ce)
                    for ei in ce:
                        u, v = edges[ei]
                        nv.add(-1 if u in b_set else u)
                        nv.add(-1 if v in b_set else v)
                    for v in cv:
                        ne.update(v_inc[v])
                    sg.append((nv, ne))
                else:
                    sg.append((cv, ce))
            sh_clusters = merge_clusters(sg)
        new_full = []
        for cv, ce in clusters:
            for ei in sorted(ce):
                if ei not in e_full:
                    u, v = edges[ei]
                    if u in cv and v in cv:
                        e_full.add(ei)
                        new_full.append(ei)
        new_full.sort()
        if eb is None:
            for ei in new_full:
                u, v = edges[ei]
                ru, rv = gf(u), gf(v)
                if ru != rv and not (gb[ru] != -1 and gb[rv] != -1):
                    check(c_of[u] == -1 or c_of[u] != c_of[v], "G_t edge in same C_t")
                    check(cross[ei] == 2, "G_t edge cross != 2")
                    if gb[ru] != -1:
                        gp[rv] = ru
                    else:
                        gp[ru] = rv
                    ek = ("F", ei)
                    g_edges.append((ek, u, v))
                    birth[ek] = t + 1
            for ei in new_full:
                u, v = edges[ei]
                bu, bv = gb[gf(u)], gb[gf(v)]
                if (bu in bl and bv in br) or (bu in br and bv in bl):
                    check(c_of[u] == -1 or c_of[u] != c_of[v], "e* in same C_t*")
                    check(cross[ei] == 2, "e* cross != 2")
                    eb = (("F", ei), u, v)
                    birth[("F", ei)] = t + 1
                    t_star = t
                    break
        t += 1

    check(all(c <= 2 for c in cross), "Lemma 3(2) cross > 2")
    if eb is None:
        # Contrapositive: no final cluster spans B_L and B_R, and peeling yields no logical error.
        for cv, _ in clusters:
            check(not ((cv & bl) and (cv & br)), "spanning cluster without bridge")
        ef_adj = [[] for _ in range(n_v)]
        for ei in sorted(e_full):
            u, v = edges[ei]
            ef_adj[u].append((v, ei))
            ef_adj[v].append((u, ei))
        vis = [False] * n_v
        r_set = set()
        for s0 in sorted(b_set) + sorted(d_set):
            if vis[s0]:
                continue
            vis[s0] = True
            order = []
            pe = {s0: None}
            dq = deque([s0])
            while dq:
                u = dq.popleft()
                order.append(u)
                for v, ei in ef_adj[u]:
                    if not vis[v]:
                        vis[v] = True
                        pe[v] = (u, ei)
                        dq.append(v)
            odd = {u: (1 if u in t_set else 0) for u in order}
            for u in reversed(order):
                if pe[u] is not None and odd[u] == 1:
                    p, ei = pe[u]
                    r_set.add(ei)
                    odd[p] ^= 1
            if s0 not in b_set:
                check(odd[s0] == 0, "peeling parity")
        sym = r_set ^ e_star
        check(sum(1 for ei in sym if edges[ei][0] in bl or edges[ei][1] in bl) % 2 == 0,
              "logical error without bridge")
        return None

    # Construct Lemma 4 witness W and Voronoi tree T_0.
    g_adj = defaultdict(list)
    for ek, u, v in g_edges + [eb]:
        g_adj[u].append((v, ek))
        g_adj[v].append((u, ek))
    bu, bv = gb[gf(eb[1])], gb[gf(eb[2])]
    b_l, b_r = (bu, bv) if bu in bl else (bv, bu)
    par = {b_l: None}
    dq = deque([b_l])
    while dq:
        u = dq.popleft()
        for v, ek in g_adj[u]:
            if v not in par:
                par[v] = (u, ek)
                dq.append(v)
    wv = {b_l}
    we = set()

    def add_v(u):
        cur = u
        while cur not in wv:
            wv.add(cur)
            p, ek = par[cur]
            we.add(ek)
            cur = p

    add_v(b_r)
    for tt in range(t_star, -1, -1):
        z_of, z_bdy, _, act_s, act_vs = history[tt]
        z_acts = defaultdict(list)
        for ci in sorted(act_s):
            zr = z_of[act_vs[ci][0]]
            if z_bdy[zr] == -1:
                z_acts[zr].append(ci)
        for zr in sorted({z_of[v] for v in wv if z_bdy[z_of[v]] == -1}):
            acts = z_acts.get(zr, [])
            if not acts:
                continue
            check(len(acts) >= 2 and len(acts) % 2 == 0, "even active count")
            for ci in acts[:2]:
                cur_vs = act_vs[ci]
                for s in range(tt - 1, -1, -1):
                    _, _, cs_of, as_s, av_s = history[s]
                    chosen = next(cs_of[v] for v in cur_vs if cs_of[v] in as_s)
                    cur_vs = av_s[chosen]
                add_v(cur_vs[0])

    dc = {}

    def dist_g(a, b):
        if a == b:
            return 0
        if a not in dc:
            ds = {a: 0}
            q = deque([a])
            while q:
                u = q.popleft()
                for v in full_adj[u]:
                    if v not in ds:
                        ds[v] = ds[u] + 1
                        q.append(v)
            dc[a] = ds
        return dc[a][b]

    seeds = wv & (t_set | {b_l, b_r})
    wf = sorted(ek for ek in we if ek[0] == "F")
    mw = sorted(ek[1] for ek in we if ek[0] == "M")
    wf_adj = defaultdict(list)
    for ek in wf:
        u, v = edges[ek[1]]
        wf_adj[u].append((v, ek))
        wf_adj[v].append((u, ek))
    tau = {x: 0 for x in seeds}
    owner = {x: x for x in seeds}
    odist = {x: 0 for x in seeds}
    for s in range(1, t_star + 2):
        dq = deque(sorted(owner.keys()))
        while dq:
            u = dq.popleft()
            for v, ek in wf_adj[u]:
                if v not in owner and birth[ek] <= s:
                    check(birth[ek] == s and tau[u] < s, "Voronoi birth")
                    tau[v] = s
                    owner[v] = owner[u]
                    odist[v] = odist[u] + 1
                    check(2 * odist[v] <= tau[v], "2*odist <= tau")
                    dq.append(v)
    check(set(owner.keys()) == wv, "Voronoi cover")

    node_of, node_d, node_s, node_ends = {}, {}, {}, {}
    for j in mw:
        a, c, ps = paths[j]
        nd = ("M", j)
        node_of[a] = node_of[c] = nd
        node_d[nd] = dist_g(a, c)
        node_s[nd] = len(ps)
        node_ends[nd] = (a, c)
    saw_b0_unm = 0
    for b in (b_l, b_r):
        if b not in node_of:
            if b in b0:
                saw_b0_unm += 1
            nd = ("B", b)
            node_of[b] = nd
            node_d[nd] = node_s[nd] = 0
            node_ends[nd] = (b,)
    check(set(node_of.keys()) == seeds, "all seeds matched")

    t0_edges = []
    for ek in wf:
        u, v = edges[ek[1]]
        if owner[u] != owner[v]:
            na, nb = node_of[owner[u]], node_of[owner[v]]
            check(na != nb, "T0 loop")
            r = 1 + odist[u] + odist[v]
            check(r >= dist_g(owner[u], owner[v]) >= 1, "T0 edge len")
            t0_edges.append((na, nb, r))
    check(len(t0_edges) == len(node_d) - 1, "T0 tree size")
    check(sum(r for _, _, r in t0_edges) <= sum(node_d.values()), "Lemma 4 eq (3)")
    n_st = sum(1 for w in wv - seeds if len(wf_adj[w]) >= 3)

    # Lemma 5 local reduction.
    n_l, n_r = node_of[b_l], node_of[b_r]
    if patch is not None:
        d_fcc = patch["d_fcc"]

        def psi(v):
            if v in d_set:
                return d_fcc[v]
            pw = d_fcc[full_adj[v][0]]
            return (pw[0] - 1, pw[1] - 1, pw[2]) if v in bl else (pw[0] + 1, pw[1] + 1, pw[2])

        u_map = {nd: tuple(psi(v) for v in node_ends[nd]) for nd in node_d}

        def rho(x, y):
            return max(1, min(fd(a, b) for a in u_map[x] for b in u_map[y]))
    else:
        def rho(x, y):
            return max(1, min(dist_g(a, b) for a in node_ends[x] for b in node_ends[y]))

    adj = defaultdict(list)
    for a, b, _ in t0_edges:
        adj[a].append(b)
        adj[b].append(a)
    tpar = {n_l: None}
    dq = deque([n_l])
    while dq:
        u = dq.popleft()
        for v in adj[u]:
            if v not in tpar:
                tpar[v] = u
                dq.append(v)
    while True:
        ch = defaultdict(list)
        for v, p in tpar.items():
            if p is not None:
                ch[p].append(v)
        changed = False
        for v in sorted(tpar.keys()):
            p = tpar[v]
            if p is None:
                continue
            sub = [v]
            for u in sub:
                sub.extend(ch[u])
            if n_r in sub:
                continue
            sd = sum(node_d[x] for x in sub)
            sr = sum(rho(tpar[x], x) for x in sub if x != v)
            if sd - sr <= rho(p, v):
                for x in sub:
                    del tpar[x]
                changed = True
                break
        if changed:
            continue
        for x1 in sorted(tpar.keys()):
            x0 = tpar[x1]
            if x0 is None or x1 == n_r or len(ch[x1]) != 1:
                continue
            x2 = ch[x1][0]
            if rho(x0, x2) <= rho(x0, x1) + rho(x1, x2) - node_d[x1]:
                tpar[x2] = x0
                del tpar[x1]
                changed = True
                break
        if changed:
            continue
        for x2 in sorted(tpar.keys()):
            x1 = tpar[x2]
            if x1 is None or tpar[x1] is None:
                continue
            x0 = tpar[x1]
            if rho(x0, x2) <= rho(x1, x2):
                tpar[x2] = x0
                changed = True
                break
            if rho(x0, x2) < rho(x0, x1):
                tpar[x2] = x0
                tpar[x1] = x2
                changed = True
                break
        if not changed:
            break
    check(sum(rho(p, v) for v, p in tpar.items() if p is not None)
          <= sum(node_d[v] for v in tpar), "Lemma 5 feasibility")
    if patch is not None:
        check(2 * sum(node_s[v] for v in tpar) >= fd(psi(b_l), psi(b_r)) >= patch["min_dist"],
              "Lemma 5(a)")
    else:
        check(2 * sum(node_s[v] for v in tpar) >= dist_g(b_l, b_r), "Lemma 5(a)")
    return ("TREE", n_st, saw_split_a, saw_b0_unm)


def check_5_simulations(patches):
    print("[5] Running deterministic UF, Lemma 4, and Lemma 5 simulations...")
    rng = LCG(20261223)
    for d, nt, do_dn, do_sh in ((3, 150, True, True), (5, 80, True, True),
                                (7, 25, True, False), (9, 8, False, False)):
        p = patches[d]
        ne = len(p["edges"])
        tr = dr = st = sp = 0
        for _ in range(nt):
            num = rng.randint(2, 16)
            es = {i for i in range(ne) if rng.randrange(100) < num}
            res = run_uf_check(p["nV"], p["D"], p["BL"], p["BR"], p["edges"], es, p, do_dn, do_sh)
            if res is None:
                continue
            if res[0] == "DIRECT":
                dr += 1
            else:
                tr += 1
                st += res[1]
                sp += res[2]
        print(f"    surf d={d}: PASS {nt} trials (tree={tr}, direct={dr}, split_A={sp})")

    # 1D exhaustive d = 3, 5, 7, 9
    for length in (3, 5, 7, 9):
        edges = [(i, i + 1) for i in range(length)]
        for mask in range(1 << length):
            es = {i for i in range(length) if (mask >> i) & 1}
            run_uf_check(length + 1, set(range(1, length)), {0}, {length}, edges, es,
                         check_dn=True, check_sh=True)

    # Explicit case where b_L in B_0 has its M*-mate c_L outside V(W):
    # b_L=0 - w_L=1 - 2 - 3 - c_L=4 (all in E*), and w_L=1 - t_1=5 - 6 - 7 - 8 - b_R=9
    # with {5,6},{6,7},{7,8},{8,9} in E* (so t_1=5 grows into 1 at t=2 and b_L=0 at t=4,
    # while c_L=4 is at distance 3 from 1 and only meets 1 at t=4; add 4-10 to make c_L=10 at dist 4).
    ex_edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 10),
                (1, 5), (5, 6), (6, 7), (7, 8), (8, 9)]
    ex_es = {0, 1, 2, 3, 4, 6, 7, 8, 9}
    ex_res = run_uf_check(11, {1, 2, 3, 4, 5, 6, 7, 8, 10}, {0}, {9}, ex_edges, ex_es,
                          check_dn=True, check_sh=True)
    check(ex_res is not None and ex_res[0] == "TREE" and ex_res[3] >= 1, "b0_unmatched example")

    # Hook + boundary-heavy on d = 5
    p5 = patches[5]
    hooks = [ei for ei, df in enumerate(p5["edge_keys"])
             if len(df) == 2 and abs(face_xy(sorted(df)[1][0])[1] - face_xy(sorted(df)[0][0])[1]) == 2]
    bdys = [ei for ei, df in enumerate(p5["edge_keys"]) if len(df) == 1]
    for _ in range(40):
        es = {ei for ei in hooks if rng.randrange(10) < 4}
        es |= {ei for ei in bdys if rng.randrange(10) < 4}
        es |= {ei for ei in range(len(p5["edges"])) if rng.randrange(100) < 5}
        run_uf_check(p5["nV"], p5["D"], p5["BL"], p5["BR"], p5["edges"], es, p5, True, True)
    print("    adversarial (1D exhaustive d=3..9, b0-unmatched, hook+bdy d=5): PASS")

    # General graphs: random and star-Steiner hubs
    for label, nt in (("random", 250), ("star_steiner", 300)):
        tr = dr = st = sp = 0
        for _ in range(nt):
            if label == "random":
                nd = rng.randint(6, 28)
                pg = rng.randint(8, 22)
                edges = [(i, j) for i in range(nd) for j in range(i + 1, nd)
                         if rng.randrange(100) < pg]
                bl, br = set(), set()
                nxt = nd
                for _ in range(rng.randint(2, 5)):
                    bl.add(nxt)
                    edges.append((rng.randrange(nd), nxt))
                    nxt += 1
                for _ in range(rng.randint(2, 5)):
                    br.add(nxt)
                    edges.append((rng.randrange(nd), nxt))
                    nxt += 1
                pe = rng.randint(5, 35)
                es = {i for i in range(len(edges)) if rng.randrange(100) < pe}
            else:
                edges = [(0, 1), (1, 2), (2, 3)]
                nxt = 4
                es = set()
                for hub in (0, 1, 2, 3):
                    for _ in range(rng.randint(1, 3)):
                        gap = rng.randint(1, 3)
                        run = rng.randint(1, 7)
                        cur = hub
                        for k in range(gap + run):
                            ei = len(edges)
                            edges.append((cur, nxt))
                            if k >= gap and rng.randrange(10) < 9:
                                es.add(ei)
                            cur = nxt
                            nxt += 1
                nd = nxt
                bl, br = {nxt}, {nxt + 1}
                edges.append((0, nxt))
                edges.append((3, nxt + 1))
                nxt += 2
            res = run_uf_check(nxt, set(range(nd)), bl, br, edges, es)
            if res is None:
                continue
            if res[0] == "DIRECT":
                dr += 1
            else:
                tr += 1
                st += res[1]
                sp += res[2]
        print(f"    {label}: PASS {nt} trials (tree={tr}, direct={dr}, "
              f"steiner_elim={st}, split_A={sp})")


def main():
    gate_locs, wire_locs = check_1_infinite_table()
    patches = check_2_finite_patches()

    print("[3] Building exact shape tables, W_walk(4..12), and transition bounds...")
    configs = [
        ("gate", gate_locs, 12, False, False, Fraction(101, 100000), Fraction(3, 10), 64, 78),
        ("wire", wire_locs, 12, True, True, Fraction(1, 1000), Fraction(13, 50), 64, 145),
    ]
    models = []
    for mode, locs, nq, ex_s2, s3_full, p0, z, s_cap, c_bnd in configs:
        mdl = build_model_and_bounds(mode, locs, nq, ex_s2=ex_s2, s3_full=s3_full)
        models.append((mdl, p0, z, s_cap, c_bnd))
        nq_str = ",".join(f"{k[0]}/{k[1]}:{v}" for k, v in sorted(mdl["nq_cb"].items()))
        print(f"    {mode}: PASS Xi={mdl['sum_xi']}, max_fp={mdl['max_fp']}, "
              f"S1={mdl['n1']} shapes {mdl['nc']}, "
              f"S2d1={mdl['n_s2d1']} shapes sz={mdl['sz1']} {mdl['m1_bk']} (sum={sum(mdl['m1_bk'])}), "
              f"S2d2={mdl['n_s2d2']} shapes sz={mdl['sz2']} {mdl['m2_bk']} (sum={sum(mdl['m2_bk'])}), "
              f"S3={mdl['n_s3']} shapes {mdl['m3_tot']}, "
              f"nq=[{nq_str}], NST={mdl['nst']} (NS1={mdl['ns1']}), BF cross-checks OK", flush=True)

    print("[4] Verifying exact dyadic (2^80) supersolutions and Fraction prefactors...")
    for mdl, p0, z, s_cap, c_bnd in models:
        res = certify_threshold(mdl, p0, z, s_cap, c_bnd)
        print(f"    {mdl['mode']}: PASS p_0={p0} (z={z}, S={s_cap}, iters={res['iters']}), "
              f"mu={res['mu']}<={fmt_dec_ceil(res['mu'].numerator, res['mu'].denominator, 6)}, "
              f"rho<={fmt_dec_ceil(res['rho_hi'].numerator, res['rho_hi'].denominator, 6)}, "
              f"max_E[S]<={fmt_dec_ceil(res['max_es'].numerator, res['max_es'].denominator, 8)}, "
              f"W_bdy<={fmt_dec_ceil(res['w_bdy'].numerator, res['w_bdy'].denominator, 4)}, "
              f"exm_root<={fmt_dec_ceil(res['exm_root'].numerator, res['exm_root'].denominator, 4)}, "
              f"Z_root<={fmt_dec_ceil(res['z_root'].numerator, res['z_root'].denominator, 2)}, "
              f"C_tot<={fmt_dec_ceil(res['c_tot'].numerator, res['c_tot'].denominator, 2)} < {c_bnd}",
              flush=True)

    check_5_simulations(patches)
    print("ALL CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
