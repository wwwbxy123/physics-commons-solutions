#!/usr/bin/env python3
"""Standalone offline verifier for PC-90635.

Uses ONLY the Python 3 standard library (exact integer and rational arithmetic;
no floating-point arithmetic is used in any proof-critical check).

Checks:
  1. Exact 14-row X-fault propagation table of the infinite periodic rotated
     surface code circuit (arXiv:2602.20238v2, SI S1, Eqs. (S6)-(S9) with the
     Z-CNOT target subscript corrected from f_X to f_Z), plus X/Z commutation,
     FCC embedding (X, Y, Z) = (y + r, x, r), hitting sets H(l), and the
     telescoping parity identity for logical Z.
  2. Exact 1-to-1 injection of all finite-circuit locations into the infinite
     periodic circuit (including noisy initial data RZ, all idles, and noisy
     final data MZ), e_fin == e_inf cap D, logical-Z parity, equivalence of
     1-qubit-X and 2-qubit-{I,X}^2 detector graphs, and graph distance d,
     for odd d in {3, 5, 7, 9, 11}.
  3. Exact cube location-count formula L_M = 7*M^3 + 6*M^2 - 3*M by direct
     enumeration on M in {2, 4, 6, 8, 10}, and exact crossing-count averaging
     for all 12 FCC steps.
  4. Exact integer-arithmetic proof of the threshold inequalities:
       p_0(gate, M=8) > 1904 / 10^8 = 1.904e-5 (and > 1.9e-5),
       p_0(wire, M=8) > 1397 / 10^8 = 1.397e-5,
     plus exact verification of the 5-ary tree bound g_h(256/3125) <= 5/4
     and the geometric-series prefactor inequality.
  5. Exact deterministic simulation of the simultaneous half-edge UF decoder
     (both the V U E formulation and the 0/1/2 half-edge counter formulation),
     checking the parity invariant, boundary-splitting equivalence (including
     shared B_L/B_R and single-boundary-vertex half-grown-edge case), dual
     feasibility, tightness, and the Connected Witness Lemma |W_F| <= 2|W_E|
     (using connected components of R U E*) plus the random-shift cube
     existence bound |A_s| <= 1 + floor(6k/M), on d in {3, 5, 7, 9},
     adversarial patterns (hooks, boundaries, 1D/2D tight cases), and random
     graphs.
"""

from collections import defaultdict, deque
from fractions import Fraction
import random
import sys


def check(cond, msg="verification check failed"):
    if not cond:
        raise RuntimeError(msg)

# Use doubled integer coordinates (2x, 2y) to avoid all floating point.
# Data qubit (x, y) -> (2x, 2y). Face (x+1/2, y+1/2) -> (2x+1, 2y+1).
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


def is_fz_inf(p):
    # p = (2x+1, 2y+1) with x+y even
    if p[0] % 2 != 1 or p[1] % 2 != 1:
        return False
    x, y = (p[0] - 1) // 2, (p[1] - 1) // 2
    return (x + y) % 2 == 0


def is_fx_inf(p):
    if p[0] % 2 != 1 or p[1] % 2 != 1:
        return False
    x, y = (p[0] - 1) // 2, (p[1] - 1) // 2
    return (x + y) % 2 == 1


def face_xy(p):
    return ((p[0] - 1) // 2, (p[1] - 1) // 2)


def data_xy(p):
    return (p[0] // 2, p[1] // 2)


def fcc(fz, r):
    x, y = face_xy(fz)
    check((x + y) % 2 == 0, "line 91")
    return (y + r, x, r)


def is_fcc_step(a, b):
    d = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
    return d in FCC_STEPS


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


def unit_cell_hitting_sets():
    """Return canonical hitting sets in FCC offsets relative to v = (y+r, x, r)
    for the 14 location types at cell (x, y, r) = (0, 0, 0)."""
    return {
        "RZ": ((0, 0, 0),),
        "MZ": ((0, 0, 0),),
        "idle0_q0": ((0, 0, 0),),
        "idle5_q0": ((1, 0, 1),),
        "idle0_q1": ((-1, -1, 0),),
        "idle5_q1": ((0, -1, 1),),
        "CX_X_1": ((0, 0, 0),),
        "CX_X_4": ((-1, 0, 1),),
        "CX_Z_1": ((0, 0, 0), (1, 0, 1)),
        "CX_Z_2": ((0, 0, 0), (1, 0, 1)),
        "CX_Z_3": ((0, 0, 0), (1, 0, 1)),
        "CX_Z_4": ((0, 0, 0), (1, 0, 1)),
        "CX_X_2": ((0, 0, 0), (-1, 0, 1)),
        "CX_X_3": ((0, 0, 0), (-1, 0, 1)),
    }


def check_1_infinite_table():
    print("[1] Checking infinite periodic circuit (14 location types)...")
    fz = (1, 1)    # (0.5, 0.5), i.e. (x, y) = (0, 0)
    fx = (1, -1)   # (0.5, -0.5), i.e. (x, y-1) = (0, -1)
    q0 = (0, 0)    # (0, 0)
    q1 = (0, -2)   # (0, -1)

    # Check every data qubit has a unique CNOT partner in each step s=1..4.
    for q in (q0, q1):
        for s in range(4):
            pfz = (q[0] - Z_ORD[s][0], q[1] - Z_ORD[s][1])
            pfx = (q[0] - X_ORD[s][0], q[1] - X_ORD[s][1])
            check(is_fz_inf(pfz) ^ is_fx_inf(pfx), "line 162")

    # Check X-ancilla reset (RX) X-fault and Z-ancilla reset (RZ) Z-fault commutation.
    dt_rx, dx_rx = prop_inf_x(0, 0, [("X", fx)])
    check(len(dt_rx) == 0 and len(dx_rx) == 4, "line 166")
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
    check(not any(k == "X" for k, _ in zs), "line 180")
    check(len([p for k, p in zs if k == "D"]) == 4, "line 181")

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

    # Literal expected e_infty sets (in (x, y, r) coordinates) matching proof.md Section 2.3.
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
    hsets = unit_cell_hitting_sets()
    n_single = 0
    n_tri = 0
    n_wire_nontriv = 0
    for name, s, subs in specs:
        uniq = set()
        got_rows = []
        for sub in subs:
            dt, dx = prop_inf_x(0, s, sub)
            got_rows.append(frozenset((face_xy(p)[0], face_xy(p)[1], rr) for p, rr in dt))
            check(len(dt) in (0, 2), "line 257")
            if len(sub) == 1 and len(dt) == 2:
                n_wire_nontriv += 1
            # Telescoping parity identity for all c in {-3, ..., 3}
            for c in range(-3, 4):
                lhs = sum(1 for q in dx if data_xy(q)[0] == c) % 2
                rhs = sum(1 for (p, _) in dt if face_xy(p)[0] < c) % 2
                check(lhs == rhs, "line 264")
            if len(dt) == 2:
                u, v = sorted(dt)
                cu, cv = fcc(*u), fcc(*v)
                check(is_fcc_step(cu, cv), "line 268")
                check(u[1] in (0, 1) and v[1] in (0, 1), "line 269")
                uniq.add(frozenset((cu, cv)))
        check(got_rows == expected_table[name], f"Table mismatch for {name}")
        h = set(hsets[name])
        for pt in h:
            check(sum(pt) % 2 == 0, "line 274")
        for e in uniq:
            check(h & e, f"Hitting set {h} misses edge {e} of {name}")
        if len(uniq) == 1:
            check(len(h) == 1, "line 278")
            n_single += 1
        else:
            check(len(uniq) == 3 and len(h) == 2, "line 281")
            a, b = hsets[name]
            check((b[0] - a[0], b[1] - a[1], b[2] - a[2]) in ((1, 0, 1), (-1, 0, 1)), "line 283")
            n_tri += 1
    check(n_single == 8 and n_tri == 6 and n_wire_nontriv == 21, "line 285")
    print(f"    PASS: {n_single} single-edge types, {n_tri} triangle types, "
          f"{n_wire_nontriv} nontrivial single-qubit-wire outputs/cell.")


def build_finite_patch(d, rounds):
    check(d >= 3 and d % 2 == 1, "line 291")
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
    check(len(fx_list) == (d * d - 1) // 2, "line 303")
    check(len(fz_list) == (d * d - 1) // 2, "line 304")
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
        if (qx + qy) % 2 == 0:
            return (qx, qy), "q0"
        return (qx, qy + 1), "q1"

    seen_inf = {}
    edge_lz = {}
    edges_1q = set()
    edges_2q = set()
    # Store for each edge a list of (inf_loc, e_inf_fcc)
    edge_witness = defaultdict(list)

    def record(fin_loc, inf_loc, r_fin, s_fin, r_inf, s_inf, subs):
        check(inf_loc not in seen_inf, "line 352")
        seen_inf[inf_loc] = fin_loc
        for sub in subs:
            df, lz = prop_fin_x(r_fin, s_fin, sub)
            di, _ = prop_inf_x(r_inf, s_inf, sub)
            check(df == (di & d_set), "line 357")
            if not df:
                check(lz == 0, "line 359")
                continue
            check(len(di) == 2, "line 361")
            if df in edge_lz:
                check(edge_lz[df] == lz, "line 363")
            edge_lz[df] = lz
            edges_2q.add(df)
            if len(sub) == 1:
                edges_1q.add(df)
            xs = sorted(face_xy(p)[0] for p, _ in di)
            if len(df) == 2:
                check(0 <= xs[0] <= xs[1] <= d - 2 and lz == 0, "line 370")
            else:
                check(xs in ([-1, 0], [d - 2, d - 1]), "line 372")
                check(lz == (1 if xs == [-1, 0] else 0), "line 373")
            edge_witness[df].append((inf_loc, tuple(fcc(*w) for w in di)))

    # Check Z_L commutes with all X stabilizers and X_L commutes with all Z stabilizers.
    for fx in fx_list:
        qs = [(fx[0] + ox, fx[1] + oy) for ox, oy in ALL_OFFS
              if (fx[0] + ox, fx[1] + oy) in data_set]
        check(sum(1 for q in qs if q[0] == 0) % 2 == 0, "line 380")
        # Also check RX X-fault and MX X-fault are trivial
        check(prop_fin_x(0, 0, [("X", fx)]) == (frozenset(), 0), "line 382")
        check(prop_fin_x(0, 4, [("X", fx)]) == (frozenset(), 0), "line 383")
    for fz in fz_list:
        qs = [(fz[0] + ox, fz[1] + oy) for ox, oy in ALL_OFFS
              if (fz[0] + ox, fz[1] + oy) in data_set]
        check(sum(1 for q in qs if q[1] == 0) % 2 == 0, "line 387")
        # Finite-circuit Z-commutation: Z on fz after RZ never reaches any fx in F_X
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
        check(not any(k == "X" for k, _ in zs), "line 402")
        check({pos for k, pos in zs if k == "D"} == set(qs), "line 403")

    for q in sorted(data_set):
        cell, tag = q_cell(q)
        record(("init", q), (cell, -1, f"idle5_{tag}"), 0, 0, -1, 5, [[("D", q)]])
        record(("finalMZ", q), (cell, rounds, f"idle0_{tag}"), rounds - 1, 5, rounds, 0, [[("D", q)]])
    for r in range(rounds):
        for fz in fz_list:
            cell = face_xy(fz)
            record(("RZ", r, fz), (cell, r, "RZ"), r, 0, r, 0, [[("Z", fz)]])
            record(("MZ", r, fz), (cell, r, "MZ"), r, 4, r, 4, [[("Z", fz)]])
        for q in sorted(data_set):
            cell, tag = q_cell(q)
            record(("idle0", r, q), (cell, r, f"idle0_{tag}"), r, 0, r, 0, [[("D", q)]])
            record(("idle5", r, q), (cell, r, f"idle5_{tag}"), r, 5, r, 5, [[("D", q)]])
        for s in (1, 2, 3, 4):
            active = set()
            for fx in fx_list:
                q = (fx[0] + X_ORD[s - 1][0], fx[1] + X_ORD[s - 1][1])
                cx, cy = face_xy(fx)
                cell = (cx, cy + 1)
                if q in data_set:
                    check(("D", q) not in active, "line 425")
                    active.add(("X", fx))
                    active.add(("D", q))
                    record(("CX_X", r, s, fx), (cell, r, f"CX_X_{s}"), r, s, r, s,
                           [[("X", fx)], [("D", q)], [("X", fx), ("D", q)]])
                else:
                    record(("idleX", r, s, fx), (cell, r, f"CX_X_{s}"), r, s, r, s,
                           [[("X", fx)]])
            for fz in fz_list:
                q = (fz[0] + Z_ORD[s - 1][0], fz[1] + Z_ORD[s - 1][1])
                cell = face_xy(fz)
                if q in data_set:
                    check(("D", q) not in active, "line 437")
                    active.add(("Z", fz))
                    active.add(("D", q))
                    record(("CX_Z", r, s, fz), (cell, r, f"CX_Z_{s}"), r, s, r, s,
                           [[("D", q)], [("Z", fz)], [("D", q), ("Z", fz)]])
                else:
                    record(("idleZ", r, s, fz), (cell, r, f"CX_Z_{s}"), r, s, r, s,
                           [[("Z", fz)]])
            for q in sorted(data_set):
                if ("D", q) not in active:
                    pfz = (q[0] - Z_ORD[s - 1][0], q[1] - Z_ORD[s - 1][1])
                    pfx = (q[0] - X_ORD[s - 1][0], q[1] - X_ORD[s - 1][1])
                    if is_fz_inf(pfz):
                        check(pfz not in fz_set, "line 450")
                        inf_loc = (face_xy(pfz), r, f"CX_Z_{s}")
                    else:
                        check(is_fx_inf(pfx) and pfx not in fx_set, "line 453")
                        cx, cy = face_xy(pfx)
                        inf_loc = ((cx, cy + 1), r, f"CX_X_{s}")
                    record(("idleD", r, s, q), inf_loc, r, s, r, s, [[("D", q)]])

    check(edges_1q == edges_2q, f"1q vs 2q edge diff: {edges_2q - edges_1q}")

    # Build split-boundary graph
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

    # Check exact BFS distance B_L to B_R and max degree
    adj = [[] for _ in range(nxt)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    dist = {b: 0 for b in bl}
    dq = deque(bl)
    while dq:
        u = dq.popleft()
        for v in adj[u]:
            if v not in dist:
                dist[v] = dist[u] + 1
                dq.append(v)
    min_dist = min(dist[b] for b in br)
    check(min_dist == d, "line 494")
    max_deg = max(len(a) for a in adj)
    check(max_deg <= 12, "line 496")

    d_fcc = [fcc(*v) for v in d_list]
    return {
        "nV": nxt, "D": set(range(n_d)), "BL": bl, "BR": br, "edges": edges,
        "edge_keys": edge_keys, "edge_witness": edge_witness, "d_fcc": d_fcc,
        "n_locs": len(seen_inf), "max_deg": max_deg, "min_dist": min_dist,
    }


def check_2_finite_patches():
    print("[2] Checking finite-patch injection, 1q==2q graph, and distance...")
    patches = {}
    for d in (3, 5, 7, 9, 11):
        p = build_finite_patch(d, d)
        patches[d] = p
        print(f"    d={d:2d}: PASS |D|={len(p['D']):4d}, |E|={len(p['edges']):4d}, "
              f"|locs|={p['n_locs']:4d}, max_deg={p['max_deg']:2d}, "
              f"dist(B_L,B_R)={p['min_dist']}, 1q==2q")
    return patches


def check_3_cube_counts():
    print("[3] Checking exact cube location counts L_M = 7M^3 + 6M^2 - 3M...")
    hsets = unit_cell_hitting_sets()
    for m in (2, 4, 6, 8, 10):
        expected = 7 * m**3 + 6 * m**2 - 3 * m
        # Check both even and odd cube-origin parities (X0, Y0, Z0)
        for origin in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 1)):
            x0, y0, z0 = origin
            cnt = 0
            for x in range(x0 - 2, x0 + m + 2):
                for y in range(y0 - 2, y0 + m + 2):
                    for z in range(z0 - 2, z0 + m + 2):
                        if (x + y + z) % 2 != 0:
                            continue
                        for h in hsets.values():
                            if any(
                                x0 <= x + dx < x0 + m
                                and y0 <= y + dy < y0 + m
                                and z0 <= z + dz < z0 + m
                                for dx, dy, dz in h
                            ):
                                cnt += 1
            check(cnt == expected, f"M={m}, origin={origin}: {cnt} != {expected}")
        # Check exact crossing-count sum over all M^3 shifts for all 12 FCC steps
        for dx, dy, dz in FCC_STEPS:
            # Canonical intermediate vertex changing first nonzero coord in (X, Y, Z)
            if dx != 0:
                z1 = (dx, 0, 0)
            else:
                z1 = (0, dy, 0)
            z0, z2 = (0, 0, 0), (dx, dy, dz)
            total = 0
            for sx in range(m):
                for sy in range(m):
                    for sz in range(m):
                        p0 = ((z0[0] + sx) // m, (z0[1] + sy) // m, (z0[2] + sz) // m)
                        p1 = ((z1[0] + sx) // m, (z1[1] + sy) // m, (z1[2] + sz) // m)
                        p2 = ((z2[0] + sx) // m, (z2[1] + sy) // m, (z2[2] + sz) // m)
                        check(sum(abs(p1[i] - p0[i]) for i in range(3)) <= 1, "line 556")
                        check(sum(abs(p2[i] - p1[i]) for i in range(3)) <= 1, "line 557")
                        total += (p0 != p1) + (p1 != p2)
            check(total == 2 * m * m, "line 559")
        print(f"    M={m:2d}: PASS L_M={expected}, avg_crossings=2/{m}")


def check_4_exact_arithmetic():
    print("[4] Checking exact integer/rational threshold inequalities...")
    # 5-ary tree fixed point: g_{h+1}(z) = 1 + z * g_h(z)^5 <= 5/4 at z = 256/3125
    z = Fraction(256, 3125)
    g_star = Fraction(5, 4)
    check(1 + z * (g_star ** 5) == g_star, "line 568")
    check(Fraction(1, 1) <= g_star, "line 569")

    # Geometric-series check: for R >= 2, (1/4) * R / (R - 1) <= 1/2 <= 1.
    mu = Fraction(3125, 256)
    check(mu > 2, "line 573")
    check(Fraction(1, 4) * mu / (mu - 1) < 1, "line 574")

    # Gate-level M = 8: L_8 = 3944, a = (6/8)*3944 = 2958, u = 1/2957.
    # p_0 = (1/2957) * (256/3125)^(3/4) * (2957/2958)^2958
    #     = (256/3125)^(3/4) * 2957^2957 / 2958^2958.
    # Check p_0 > num / den  <==>  num^4 * 3125^3 * 2958^(4*2958) < den^4 * 256^3 * 2957^(4*2957)
    # Note 256^3 = 64^4, 3125^3 = 5^15.
    m = 8
    l8 = 7 * m**3 + 6 * m**2 - 3 * m
    check(l8 == 3944, "line 583")
    a = (6 * l8) // m
    check(6 * l8 == a * m and a == 2958, "line 585")
    u_den = a - 1  # 2957

    # Compute exact bracket [190468, 190469] / 10^10 using pure Python ints
    pow_num = (u_den ** u_den) ** 4 * (256 ** 3)
    pow_den = (a ** a) ** 4 * (3125 ** 3)
    scale = 10 ** 10
    lo_g = 190468
    hi_g = 190469
    check((lo_g ** 4) * pow_den < (scale ** 4) * pow_num, "line 594")
    check((hi_g ** 4) * pow_den > (scale ** 4) * pow_num, "line 595")
    print(f"    PASS gate-level (M=8, L_8={l8}, a={a}): "
          f"{lo_g}/10^10 < p_0 < {hi_g}/10^10  (so p_0 > 1.904e-5 > 1.9e-5)")

    # Also verify the closed-form pencil-and-paper bound using 1 + x <= e^x:
    # Since 2958^2958 / 2957^2957 = 2958 * (1 + 1/2957)^2957 < 2958 * e and e < 27183/10000:
    # Check e < 27183/10000 via Taylor series: sum_{n=0}^7 1/n! + 1/(7*7!) < 27183/10000.
    fact = 1
    e_hi = Fraction(0)
    for n in range(8):
        if n > 0:
            fact *= n
        e_hi += Fraction(1, fact)
    e_hi += Fraction(1, 7 * fact)
    check(e_hi < Fraction(27183, 10000), "line 609")
    # Check (1904/10^8) * 2958 * (27183/10000) * (3125/256)^(3/4) < 1
    lhs_hand = (1904 * 2958 * 27183) ** 4 * (3125 ** 3)
    rhs_hand = (10 ** 12) ** 4 * (256 ** 3)
    check(lhs_hand < rhs_hand, "line 613")
    print("    PASS pencil-and-paper bound: p_0 > 1/(2958 * e * (3125/256)^(3/4)) > 1.904e-5")

    # Single-qubit-wire-level M = 8: L_8_wire = 21 * 8^3 / 2 = 5376, a_w = 4032.
    l8_w = 21 * m**3 // 2
    check(l8_w == 5376, "line 618")
    a_w = (6 * l8_w) // m
    check(6 * l8_w == a_w * m and a_w == 4032, "line 620")
    pow_num_w = ((a_w - 1) ** (a_w - 1)) ** 4 * (256 ** 3)
    pow_den_w = (a_w ** a_w) ** 4 * (3125 ** 3)
    lo_w, hi_w = 139727, 139728
    check((lo_w ** 4) * pow_den_w < (scale ** 4) * pow_num_w, "line 624")
    check((hi_w ** 4) * pow_den_w > (scale ** 4) * pow_num_w, "line 625")
    # Also pencil-and-paper check for 1.397e-5
    check((1397 * 4032 * 27183) ** 4 * (3125 ** 3) < (10 ** 12) ** 4 * (256 ** 3), "line 627")
    print(f"    PASS wire-level (M=8, L_8={l8_w}, a={a_w}): "
          f"{lo_w}/10^10 < p_0_wire < {hi_w}/10^10  (so p_0_wire > 1.397e-5)")

    # Check M=8 prefactor constant: R = mu * (1 + 1/2957)^3944 < 50
    check(3125 * (2958 ** 3944) < 50 * 256 * (2957 ** 3944), "line 632")
    # Also with u = 1/2958: mu * e^(4/3) < 50
    check((3125 ** 3) * (27183 ** 4) < (50 ** 3) * (256 ** 3) * (10000 ** 4), "line 634")
    print("    PASS prefactor bound: mu * (1 + u)^3944 < 50 (for u = 1/2957 and 1/2958)")


def run_uf_witness(n_v, d_set, bl, br, edges, e_star, check_dn=True,
                   check_shared_bdy=False, allow_half_grown_bdy=False):
    """Run UF, verify all invariants, and extract the connected witness (W_F, W_E)
    using connected components of (V, R U E*)."""
    b_set = bl | br
    n_e = len(edges)
    v_inc = [[] for _ in range(n_v)]
    for ei, (u, v) in enumerate(edges):
        v_inc[u].append(ei)
        v_inc[v].append(ei)
    deg_e = [0] * n_v
    for ei in e_star:
        u, v = edges[ei]
        deg_e[u] ^= 1
        deg_e[v] ^= 1
    t_set = {v for v in d_set if deg_e[v] == 1}

    clusters = [({v}, set()) for v in sorted(t_set)]
    dn_cnt = [0] * n_e
    dn_par = list(range(n_v))

    def dn_find(x):
        while dn_par[x] != x:
            dn_par[x] = dn_par[dn_par[x]]
            x = dn_par[x]
        return x
    # Optional shared-boundary UF (all of B collapsed into a single vertex -1)
    if check_shared_bdy:
        sh_clusters = [({v}, set()) for v in sorted(t_set)]

    f_parent = list(range(n_v))
    f_bdy = [v if v in b_set else -1 for v in range(n_v)]

    def f_find(x):
        while f_parent[x] != x:
            f_parent[x] = f_parent[f_parent[x]]
            x = f_parent[x]
        return x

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

    f_edges = []
    history = []
    e_full = set()
    t = 0
    while True:
        active_idx = []
        v_to_c, e_to_c = {}, {}
        for ci, (cv, ce) in enumerate(clusters):
            for v in cv:
                check(v not in v_to_c, "line 720")
                v_to_c[v] = ci
            for ei in ce:
                check(ei not in e_to_c, "line 723")
                e_to_c[ei] = ci
            p0 = all(edges[ei][0] in cv and edges[ei][1] in cv for ei in ce)
            p1 = all(ei in ce for v in cv for ei in v_inc[v])
            check(p0 or p1, "line 727")
            if (len(cv & t_set) % 2 == 1) and not (cv & b_set):
                check(p0 if (t % 2 == 0) else p1, "line 729")
                active_idx.append(ci)

        if check_dn:
            for ei, (u, v) in enumerate(edges):
                if ei in e_to_c:
                    ci = e_to_c[ei]
                    exp = (v_to_c.get(u) == ci) + (v_to_c.get(v) == ci)
                else:
                    exp = 0
                check(dn_cnt[ei] == exp, "line 739")

        if check_shared_bdy:
            nb_split = {
                (frozenset(cv), frozenset(ce))
                for cv, ce in clusters if not (cv & b_set)
            }
            nb_sh = {
                (frozenset(cv), frozenset(ce))
                for cv, ce in sh_clusters if -1 not in cv
            }
            check(nb_split == nb_sh, "line 750")
            bd_v_split = set().union(*(cv - b_set for cv, _ in clusters if cv & b_set)) if any(cv & b_set for cv, _ in clusters) else set()
            bd_e_split = set().union(*(ce for cv, ce in clusters if cv & b_set)) if any(cv & b_set for cv, _ in clusters) else set()
            bd_v_sh = set().union(*(cv - {-1} for cv, _ in sh_clusters if -1 in cv)) if any(-1 in cv for cv, _ in sh_clusters) else set()
            bd_e_sh = set().union(*(ce for cv, ce in sh_clusters if -1 in cv)) if any(-1 in cv for cv, _ in sh_clusters) else set()
            check(bd_v_split == bd_v_sh and bd_e_split == bd_e_sh, "line 755")

        if not active_idx:
            break

        comp_of = [f_find(v) for v in range(n_v)]
        comp_odd = defaultdict(int)
        for v in t_set:
            comp_odd[comp_of[v]] ^= 1
        act_c, inact_c = set(), set()
        for r in set(comp_of):
            if f_bdy[r] == -1:
                if comp_odd[r] == 1:
                    act_c.add(r)
                else:
                    inact_c.add(r)
        check(len(act_c) == len(active_idx), "line 771")
        history.append((comp_of, act_c, inact_c))

        if check_dn:
            dn_odd = defaultdict(int)
            dn_has_b = set()
            for v in t_set:
                dn_odd[dn_find(v)] ^= 1
            for v in b_set:
                dn_has_b.add(dn_find(v))
            dn_act_v = {v for v in range(n_v)
                        if dn_odd[dn_find(v)] == 1 and dn_find(v) not in dn_has_b}
            act_v = set().union(*(clusters[ci][0] for ci in active_idx))
            check(dn_act_v == act_v, "line 784")
            for ei, (u, v) in enumerate(edges):
                inc = (u in dn_act_v) + (v in dn_act_v)
                if inc:
                    dn_cnt[ei] = min(2, dn_cnt[ei] + inc)
                    if dn_cnt[ei] == 2:
                        ru, rv = dn_find(u), dn_find(v)
                        if ru != rv:
                            dn_par[ru] = rv

        act_set = set(active_idx)
        grown = []
        for ci, (cv, ce) in enumerate(clusters):
            if ci in act_set:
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

        if check_shared_bdy:
            sh_grown = []
            for cv, ce in sh_clusters:
                if (-1 not in cv) and (len(cv & t_set) % 2 == 1):
                    nv, ne = set(cv), set(ce)
                    for ei in ce:
                        u, v = edges[ei]
                        nv.add(-1 if u in b_set else u)
                        nv.add(-1 if v in b_set else v)
                    for v in cv:
                        ne.update(v_inc[v])
                    sh_grown.append((nv, ne))
                else:
                    sh_grown.append((cv, ce))
            sh_clusters = merge_clusters(sh_grown)

        new_full = []
        for cv, ce in clusters:
            for ei in ce:
                if ei not in e_full:
                    u, v = edges[ei]
                    if u in cv and v in cv:
                        e_full.add(ei)
                        new_full.append(ei)
        for ei in new_full:
            u, v = edges[ei]
            ru, rv = f_find(u), f_find(v)
            if ru != rv and not (f_bdy[ru] != -1 and f_bdy[rv] != -1):
                if f_bdy[ru] != -1:
                    f_parent[rv] = ru
                else:
                    f_parent[ru] = rv
                f_edges.append(ei)
        t += 1

    # Verify dual feasibility and tightness
    cross = [0] * n_e
    for comp_of, act_c, _ in history:
        for ei, (u, v) in enumerate(edges):
            cu, cv = comp_of[u], comp_of[v]
            if cu != cv:
                if cu in act_c:
                    cross[ei] += 1
                if cv in act_c:
                    cross[ei] += 1
    check(all(c <= 2 for c in cross), "line 854")
    check(all(cross[ei] == 2 for ei in f_edges), "line 855")

    # Peel each tree of F to form R
    f_adj = [[] for _ in range(n_v)]
    for ei in f_edges:
        u, v = edges[ei]
        f_adj[u].append((v, ei))
        f_adj[v].append((u, ei))
    r_set = set()
    vis = [False] * n_v
    for start in range(n_v):
        if vis[start]:
            continue
        rt = f_bdy[f_find(start)]
        if rt == -1:
            rt = start
        order = []
        par_e = {rt: None}
        dq = deque([rt])
        vis[rt] = True
        while dq:
            u = dq.popleft()
            order.append(u)
            for v, ei in f_adj[u]:
                if not vis[v]:
                    vis[v] = True
                    par_e[v] = (u, ei)
                    dq.append(v)
        odd = {u: (1 if u in t_set else 0) for u in order}
        for u in reversed(order):
            if par_e[u] is not None and odd[u] == 1:
                p, ei = par_e[u]
                r_set.add(ei)
                odd[p] ^= 1
        if rt not in b_set:
            check(odd[rt] == 0, "line 890")

    case = None
    e_bridge = None
    for cv, ce in clusters:
        if (cv & bl) and (cv & br):
            case = "A"
            for ei in ce:
                if ei in e_full:
                    u, v = edges[ei]
                    bu, bv = f_bdy[f_find(u)], f_bdy[f_find(v)]
                    if (bu in bl and bv in br) or (bu in br and bv in bl):
                        e_bridge = ei
                        break
            check(e_bridge is not None and cross[e_bridge] == 2, "line 904")
            break
    if case is None and allow_half_grown_bdy:
        for cv, ce in clusters:
            if cv & b_set:
                for ei in ce:
                    u, v = edges[ei]
                    if (u in b_set) ^ (v in b_set):
                        bu, bv = f_bdy[f_find(u)], f_bdy[f_find(v)]
                        if (bu in bl and bv in br) or (bu in br and bv in bl):
                            case = "A_half"
                            e_bridge = ei
                            check(cross[e_bridge] >= 1, "line 916")
                            break
            if case is not None:
                break
    if case is None:
        sym = r_set ^ e_star
        if sum(1 for ei in sym if edges[ei][0] in bl or edges[ei][1] in bl) % 2 == 1:
            case = "B"
        else:
            return None

    fp_adj = [list(x) for x in f_adj]
    if e_bridge is not None:
        u, v = edges[e_bridge]
        fp_adj[u].append((v, e_bridge))
        fp_adj[v].append((u, e_bridge))

    def tree_path(x, y):
        if x == y:
            return []
        par = {x: None}
        dq = deque([x])
        while dq:
            u = dq.popleft()
            if u == y:
                break
            for v, ei in fp_adj[u]:
                if v not in par:
                    par[v] = (u, ei)
                    dq.append(v)
        out = []
        cur = y
        while par[cur] is not None:
            p, ei = par[cur]
            out.append(ei)
            cur = p
        return out

    # Connected components of (V, R U E*)
    re_adj = defaultdict(list)
    for ei in (r_set | e_star):
        u, v = edges[ei]
        re_adj[u].append((v, ei))
        re_adj[v].append((u, ei))
    seen_v = set()
    pieces = []
    for s0 in sorted(re_adj.keys()):
        if s0 in seen_v:
            continue
        dq = deque([s0])
        seen_v.add(s0)
        pe = set()
        while dq:
            u = dq.popleft()
            for v, ei in re_adj[u]:
                pe.add(ei)
                if v not in seen_v:
                    seen_v.add(v)
                    dq.append(v)
        pieces.append((pe & r_set, pe & e_star))

    in_s = set()
    wf, rs, we = set(), set(), set()
    if case in ("A", "A_half"):
        u, v = edges[e_bridge]
        wf = set(tree_path(f_bdy[f_find(u)], f_bdy[f_find(v)]))
    else:
        for pi, (pr, pe) in enumerate(pieces):
            psym = pr ^ pe
            if sum(1 for ei in psym if edges[ei][0] in bl or edges[ei][1] in bl) % 2 == 1:
                in_s.add(pi)
                rs |= pr
                wf |= pr
                we |= pe
                break
        check(in_s, "line 991")

    while True:
        changed = False
        for comp_of, act_c, inact_c in history:
            wf_b = defaultdict(list)
            for ei in wf:
                u, v = edges[ei]
                cu, cv = comp_of[u], comp_of[v]
                if cu != cv:
                    wf_b[cu].append((ei, u))
                    wf_b[cv].append((ei, v))
            for c, lst in wf_b.items():
                if c in inact_c and len(lst) == 1:
                    e1, x = lst[0]
                    check(e1 in rs, "line 1006")
                    found = None
                    for pi, (pr, pe) in enumerate(pieces):
                        if pi in in_s:
                            continue
                        cr = [
                            edges[ei][0] if comp_of[edges[ei][0]] == c else edges[ei][1]
                            for ei in pr
                            if (comp_of[edges[ei][0]] == c) != (comp_of[edges[ei][1]] == c)
                        ]
                        if len(cr) % 2 == 1:
                            found = (pi, cr[0])
                            break
                    check(found is not None, "line 1019")
                    pi, y = found
                    pr, pe = pieces[pi]
                    in_s.add(pi)
                    rs |= pr
                    wf |= pr
                    we |= pe
                    wf |= set(tree_path(x, y))
                    changed = True
                    break
            if changed:
                break
            we_has = set()
            for ei in we:
                u, v = edges[ei]
                cu, cv = comp_of[u], comp_of[v]
                if cu != cv:
                    we_has.add(cu)
                    we_has.add(cv)
            for c, lst in wf_b.items():
                if c in act_c and c not in we_has:
                    _, x = lst[0]
                    found = None
                    for pi, (pr, pe) in enumerate(pieces):
                        if pi in in_s:
                            continue
                        ce = sum(
                            1 for ei in pe
                            if (comp_of[edges[ei][0]] == c) != (comp_of[edges[ei][1]] == c)
                        )
                        if ce % 2 == 1:
                            cr = [
                                edges[ei][0] if comp_of[edges[ei][0]] == c else edges[ei][1]
                                for ei in pr
                                if (comp_of[edges[ei][0]] == c) != (comp_of[edges[ei][1]] == c)
                            ]
                            check(len(cr) % 2 == 1, "line 1055")
                            found = (pi, cr[0])
                            break
                    check(found is not None, "line 1058")
                    pi, y = found
                    pr, pe = pieces[pi]
                    in_s.add(pi)
                    rs |= pr
                    wf |= pr
                    we |= pe
                    wf |= set(tree_path(x, y))
                    changed = True
                    break
            if changed:
                break
        if not changed:
            break

    w = wf | we
    w_adj = defaultdict(list)
    for ei in w:
        u, v = edges[ei]
        w_adj[u].append(v)
        w_adj[v].append(u)
    wv = set(w_adj.keys())
    check((wv & bl) and (wv & br), "line 1080")
    s0 = next(iter(wv))
    seen = {s0}
    dq = deque([s0])
    while dq:
        u = dq.popleft()
        for v in w_adj[u]:
            if v not in seen:
                seen.add(v)
                dq.append(v)
    check(seen == wv, "line 1090")
    check(len(wf) <= 2 * len(we), f"|W_F|={len(wf)} > 2*|W_E|={2*len(we)}")
    return case, wf, we


def check_shift_for_witness(patch, wf, we, m=8):
    """Verify existence of a shift s in [0, M)^3 with |A_s| <= 1 + 6k//M,
    6-connectivity of A_s, and containment of all witness locations."""
    edges = patch["edges"]
    b_set = patch["BL"] | patch["BR"]
    d_fcc = patch["d_fcc"]
    hsets = unit_cell_hitting_sets()
    k = len(we)
    # Build W' by dropping boundary edges of W_F \ W_E
    wp = [ei for ei in (wf | we)
          if (ei in we) or (edges[ei][0] not in b_set and edges[ei][1] not in b_set)]
    adj = defaultdict(list)
    for ei in wp:
        u, v = edges[ei]
        adj[u].append((v, ei))
        adj[v].append((u, ei))
    # Spanning tree of W'
    r0 = next(iter(adj.keys()))
    seen = {r0}
    dq = deque([r0])
    t_edges = []
    while dq:
        u = dq.popleft()
        for v, ei in adj[u]:
            if v not in seen:
                seen.add(v)
                t_edges.append(ei)
                dq.append(v)
    check(len(seen) == len(adj) and len(t_edges) <= 3 * k, "line 1123")

    # Pick an arbitrary witness (inf_loc, e_inf_fcc) for each e in W_E (for testing phi)
    phi = {}
    for v in seen:
        if v not in b_set:
            phi[v] = d_fcc[v]
    chosen_inf = []
    for ei in we:
        u, v = edges[ei]
        inf_loc, e_inf = patch["edge_witness"][patch["edge_keys"][ei]][0]
        chosen_inf.append(inf_loc)
        if u in b_set or v in b_set:
            b, w = (u, v) if u in b_set else (v, u)
            pw = d_fcc[w]
            other = e_inf[1] if e_inf[0] == pw else e_inf[0]
            phi[b] = other

    pts = list(phi.values())
    for ei in t_edges:
        a, b = phi[edges[ei][0]], phi[edges[ei][1]]
        check(is_fcc_step(a, b), "line 1144")
        dx, dy, _ = b[0] - a[0], b[1] - a[1], b[2] - a[2]
        z1 = (a[0] + dx, a[1], a[2]) if dx != 0 else (a[0], a[1] + dy, a[2])
        pts.append(z1)

    bound = 1 + (6 * k) // m
    for sx in range(m):
        for sy in range(m):
            for sz in range(m):
                a_s = {((x + sx) // m, (y + sy) // m, (z + sz) // m) for x, y, z in pts}
                if len(a_s) <= bound:
                    # Check 6-connectivity
                    c0 = next(iter(a_s))
                    cs = {c0}
                    cdq = deque([c0])
                    while cdq:
                        cx, cy, cz = cdq.popleft()
                        for dx, dy, dz in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
                            nc = (cx + dx, cy + dy, cz + dz)
                            if nc in a_s and nc not in cs:
                                cs.add(nc)
                                cdq.append(nc)
                    check(cs == a_s, "line 1166")
                    # Check every chosen_inf's hitting set meets a_s
                    for (cx, cy), cr, tag in chosen_inf:
                        vx, vy, vz = cy + cr, cx, cr
                        check(any(
                            ((vx + dx + sx) // m, (vy + dy + sy) // m, (vz + dz + sz) // m) in a_s
                            for dx, dy, dz in hsets[tag]
                        ), "line 1170")
                    return
    raise RuntimeError(f"No shift achieved |A_s| <= {bound}")


def check_5_simulations(patches):
    print("[5] Running UF & Connected Witness Lemma simulations...")
    rng = random.Random(20261223)

    # 5a. Surface code patches d = 3, 5, 7, 9
    for d, ntrials, do_dn, do_sh, n_shift in (
        (3, 250, True, True, 20),
        (5, 120, True, True, 15),
        (7, 30, True, False, 10),
        (9, 10, False, False, 5),
    ):
        p = patches[d]
        n_e = len(p["edges"])
        counts = defaultdict(int)
        max_ratio = Fraction(0)
        shifts_checked = 0
        for _ in range(ntrials):
            # Rational-free sampling (simulation only, not part of proof)
            num = rng.randint(2, 16)
            e_star = {ei for ei in range(n_e) if rng.randrange(100) < num}
            res = run_uf_witness(
                p["nV"], p["D"], p["BL"], p["BR"], p["edges"], e_star,
                check_dn=do_dn, check_shared_bdy=do_sh, allow_half_grown_bdy=True,
            )
            if res is not None:
                case, wf, we = res
                check(3 * len(we) >= d, "line 1204")
                counts[case] += 1
                max_ratio = max(max_ratio, Fraction(len(wf), len(we)))
                if shifts_checked < n_shift:
                    check_shift_for_witness(p, wf, we, m=8)
                    shifts_checked += 1
        print(f"    surf d={d}: PASS {ntrials} trials, cases={dict(sorted(counts.items()))}, "
              f"max |W_F|/|W_E|={max_ratio}, shifts_ok={shifts_checked}")

    # 5b. Adversarial patterns: 1D paths (including half-grown single-boundary case)
    # and hook-heavy + boundary-heavy surface-code patterns
    for length in (3, 5, 7, 9, 11):
        # bL = 0, D = 1..length-1, bR = length
        edges = [(i, i + 1) for i in range(length)]
        d_set = set(range(1, length))
        bl, br = {0}, {length}
        for mask in range(1 << min(length, 9)):
            if length > 9:
                mask = rng.randrange(1 << length)
            e_star = {i for i in range(length) if (mask >> i) & 1}
            res = run_uf_witness(length + 1, d_set, bl, br, edges, e_star,
                                 check_dn=True, check_shared_bdy=True,
                                 allow_half_grown_bdy=True)
            if res is not None:
                check(3 * len(res[2]) >= length, "line 1228")
    # Hook-only + boundary-heavy on d=5
    p5 = patches[5]
    hook_edges = [
        ei for ei, df in enumerate(p5["edge_keys"])
        if len(df) == 2 and abs(face_xy(sorted(df)[1][0])[1] - face_xy(sorted(df)[0][0])[1]) == 2
    ]
    bdy_edges = [ei for ei, df in enumerate(p5["edge_keys"]) if len(df) == 1]
    check(hook_edges and bdy_edges, "line 1236")
    for _ in range(60):
        e_star = set(ei for ei in hook_edges if rng.randrange(10) < 4)
        e_star |= set(ei for ei in bdy_edges if rng.randrange(10) < 4)
        e_star |= set(ei for ei in range(len(p5["edges"])) if rng.randrange(100) < 5)
        res = run_uf_witness(p5["nV"], p5["D"], p5["BL"], p5["BR"], p5["edges"], e_star,
                             check_dn=True, check_shared_bdy=True, allow_half_grown_bdy=True)
        if res is not None:
            check(3 * len(res[2]) >= 5, "line 1244")
    print("    adversarial (1D exhaustive d=3..9, sampled d=11, hook+bdy d=5): PASS")

    # 5c. Random graphs (testing general-graph validity of the witness lemma)
    counts = defaultdict(int)
    max_ratio = Fraction(0)
    for _ in range(300):
        n_d = rng.randint(6, 30)
        edges = [(i, j) for i in range(n_d) for j in range(i + 1, n_d)
                 if rng.randrange(100) < 18]
        bl, br = set(), set()
        nxt = n_d
        for _ in range(rng.randint(1, 5)):
            bl.add(nxt)
            edges.append((rng.randrange(n_d), nxt))
            nxt += 1
        for _ in range(rng.randint(1, 5)):
            br.add(nxt)
            edges.append((rng.randrange(n_d), nxt))
            nxt += 1
        pe = rng.randint(5, 35)
        e_star = {ei for ei in range(len(edges)) if rng.randrange(100) < pe}
        res = run_uf_witness(nxt, set(range(n_d)), bl, br, edges, e_star,
                             check_dn=True, check_shared_bdy=True,
                             allow_half_grown_bdy=True)
        if res is not None:
            counts[res[0]] += 1
            max_ratio = max(max_ratio, Fraction(len(res[1]), len(res[2])))
    print(f"    random graphs: PASS 300 trials, cases={dict(sorted(counts.items()))}, "
          f"max |W_F|/|W_E|={max_ratio}")


def main():
    check_1_infinite_table()
    patches = check_2_finite_patches()
    check_3_cube_counts()
    check_4_exact_arithmetic()
    check_5_simulations(patches)
    print("ALL CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
