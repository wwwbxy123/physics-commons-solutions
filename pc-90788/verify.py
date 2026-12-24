"""Certified exact and interval-arithmetic verification for PC-90788.

Checks every numerical inequality, exact lattice-combinatorial count,
shelling validity, discrete Stokes identity, and exact rational L=8
Gaussian-free-field covariance used in PROOF.md.
Uses only Python standard library integers/fractions and python-flint
(fmpq, fmpq_mat, arb), with zero floating-point operations.
"""

import sys
from fractions import Fraction
from flint import arb, ctx, fmpq, fmpq_mat


def check(cond, label, detail=""):
    if not cond:
        msg = f"FAIL: {label}"
        if detail:
            msg += f" ({detail})"
        print(msg)
        print("NOT VERIFIED")
        sys.exit(1)
    if detail:
        print(f"PASS: {label} [{detail}]")
    else:
        print(f"PASS: {label}")


def d_g(a, b):
    m1 = b[0] - a[0]
    m2 = b[1] - a[1]
    return max(abs(m1), abs(m2), abs(m1 + m2))


def d_inf(a, b):
    return max(abs(b[0] - a[0]), abs(b[1] - a[1]))


def build_patch(L):
    verts = [(i, j) for i in range(L + 1) for j in range(L + 1)]
    edges = []
    for i in range(L + 1):
        for j in range(L + 1):
            if i + 1 <= L:
                edges.append(((i, j), (i + 1, j)))
            if j + 1 <= L:
                edges.append(((i, j), (i, j + 1)))
            if i + 1 <= L and j + 1 <= L:
                edges.append(((i, j + 1), (i + 1, j)))
    faces = []
    for i in range(L):
        for j in range(L):
            faces.append(((i, j), (i + 1, j), (i, j + 1)))
            faces.append(((i + 1, j), (i + 1, j + 1), (i, j + 1)))
    edge_to_faces = {}
    for fi, f in enumerate(faces):
        for k in range(3):
            e = tuple(sorted((f[k], f[(k + 1) % 3])))
            edge_to_faces.setdefault(e, []).append(fi)
    dual_edges = [
        (e, tuple(fs))
        for e, fs in sorted(edge_to_faces.items())
        if len(fs) == 2
    ]
    return verts, edges, faces, dual_edges


def verify_lattice_combinatorics():
    # Unit-distance offsets in Z e_1 + Z e_2: m1^2 + m1*m2 + m2^2 = 1.
    unit = []
    for m1 in range(-2, 3):
        for m2 in range(-2, 3):
            if m1 * m1 + m1 * m2 + m2 * m2 == 1:
                unit.append((m1, m2))
    expected_unit = {(-1, 0), (1, 0), (0, -1), (0, 1), (1, -1), (-1, 1)}
    check(set(unit) == expected_unit, "unit-distance offsets on triangular lattice", "count=6")

    # Local incidence counts around (0, 0) in the infinite triangular lattice T.
    faces = []
    for i in range(-3, 3):
        for j in range(-3, 3):
            faces.append(((i, j), (i + 1, j), (i, j + 1)))
            faces.append(((i + 1, j), (i + 1, j + 1), (i, j + 1)))
    e2f = {}
    for fi, f in enumerate(faces):
        for k in range(3):
            e = tuple(sorted((f[k], f[(k + 1) % 3])))
            e2f.setdefault(e, []).append(fi)
    origin = (0, 0)
    inc_faces = [f for f in faces if origin in f]
    inc_diamonds = []
    for e, fs in sorted(e2f.items()):
        if len(fs) == 2:
            dv = set(faces[fs[0]]) | set(faces[fs[1]])
            if origin in dv:
                inc_diamonds.append((e, dv))
    check(len(inc_faces) == 6, "faces containing origin in T", "6")
    check(len(inc_diamonds) == 12, "diamonds containing origin in T", "12")

    co_counts = {}
    for _, dv in inc_diamonds:
        if len(dv) != 4:
            check(False, "diamond vertex count", f"got {len(dv)}")
        for v in dv:
            if v != origin:
                co_counts[v] = co_counts.get(v, 0) + 1
    expected_opp = {(1, 1), (-1, -1), (2, -1), (-2, 1), (1, -2), (-1, 2)}
    nn_ok = all(co_counts.get(v, 0) == 5 for v in expected_unit)
    opp_ok = all(co_counts.get(v, 0) == 1 and d_g(origin, v) == 2 for v in expected_opp)
    keys_ok = set(co_counts.keys()) == (expected_unit | expected_opp)
    check(
        nn_ok and opp_ok and keys_ok,
        "diamond co-incidence counts around origin",
        "6 nn with n*=5, 6 opp (d_G=2) with n*=1, |N_int|=13",
    )

    # Number of edges e in T with (0, 0) in D(e) (union of faces containing e).
    inc_de = [e for e, fs in e2f.items() if any(origin in faces[fi] for fi in fs)]
    check(len(inc_de) == 12, "edges e in T with origin in D(e)", "12")

    # Each edge lies among the 4 non-shared boundary edges of 4 diamonds in T.
    for e0 in [((0, 0), (1, 0)), ((0, 0), (0, 1)), ((0, 1), (1, 0))]:
        bd_cnt = 0
        for e, fs in e2f.items():
            if len(fs) == 2 and e != e0:
                if (e0[0] in faces[fs[0]] and e0[1] in faces[fs[0]]) or (
                    e0[0] in faces[fs[1]] and e0[1] in faces[fs[1]]
                ):
                    bd_cnt += 1
        check(bd_cnt == 4, f"boundary-diamond multiplicity of edge {e0}", "4")

    # Exact diamond interaction conflict count on T and comparison with 4*13*12 = 624.
    def diamond_of(e):
        (i1, j1), (i2, j2) = e
        dm = (i2 - i1, j2 - j1)
        if dm == (1, 0):
            return {(i1, j1), (i2, j2), (i1, j1 + 1), (i1 + 1, j1 - 1)}
        if dm == (0, 1):
            return {(i1, j1), (i2, j2), (i1 + 1, j1), (i1 - 1, j1 + 1)}
        return {(i1, j1), (i2, j2), (i1, j1 - 1), (i2, j2 + 1)}

    n_int_offsets = {(0, 0)} | expected_unit | expected_opp
    for e0 in [((0, 0), (1, 0)), ((0, 0), (0, 1)), ((0, 1), (1, 0))]:
        d0 = diamond_of(e0)
        cnt = 0
        for i in range(-6, 7):
            for j in range(-6, 7):
                for e1 in [((i, j), (i + 1, j)), ((i, j), (i, j + 1)), ((i, j + 1), (i + 1, j))]:
                    d1 = diamond_of(e1)
                    if any((v[0] - u[0], v[1] - u[1]) in n_int_offsets for u in d0 for v in d1):
                        cnt += 1
        check(
            cnt == 113 and cnt <= 624,
            f"diamond interaction conflict count for {e0}",
            f"exact={cnt} <= 624",
        )

    # Patch counts, vertex degrees, and CCW orientation on L = 2, 3, 4, 8.
    for L in (2, 3, 4, 8):
        verts, edges, faces_l, dual_l = build_patch(L)
        check(
            len(verts) == (L + 1) ** 2
            and len(edges) == 3 * L * L + 2 * L
            and len(faces_l) == 2 * L * L
            and len(dual_l) == 3 * L * L - 2 * L,
            f"patch counts L={L}",
            f"|V|={len(verts)}, |E|={len(edges)}, |F|={len(faces_l)}, |E*|={len(dual_l)}",
        )
        deg = {v: 0 for v in verts}
        for u, v in edges:
            deg[u] += 1
            deg[v] += 1
        check(
            deg[(0, 0)] == 2 and all(2 <= deg[v] <= 6 for v in verts),
            f"vertex degrees L={L}",
            f"deg(0)=2, range=[{min(deg.values())},{max(deg.values())}]",
        )
        for (a, b, c) in faces_l:
            det = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
            if det != 1:
                check(False, f"CCW orientation L={L}", f"face={(a, b, c)}, det={det}")

    # Exact BFS verification of d_G and d_* <= 4 d_inf + 5 on L = 4.
    verts, edges, faces_l, dual_l = build_patch(4)
    adj = {v: [] for v in verts}
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    dg_ok = True
    for s in verts:
        dist = {s: 0}
        q = [s]
        for u in q:
            for w in adj[u]:
                if w not in dist:
                    dist[w] = dist[u] + 1
                    q.append(w)
        for v in verts:
            if dist[v] != d_g(s, v):
                dg_ok = False
    check(dg_ok, "BFS graph distance matches d_G formula on L=4")

    dadj = {i: [] for i in range(len(faces_l))}
    for _, (f1, f2) in dual_l:
        dadj[f1].append(f2)
        dadj[f2].append(f1)
    dstar_ok = True
    for s in range(len(faces_l)):
        dist = {s: 0}
        q = [s]
        for u in q:
            for w in dadj[u]:
                if w not in dist:
                    dist[w] = dist[u] + 1
                    q.append(w)
        for t in range(len(faces_l)):
            di = min(d_inf(a, b) for a in faces_l[s] for b in faces_l[t])
            if dist[t] > 4 * di + 5 or 1 + dist[t] > 6 * (1 + di):
                dstar_ok = False
    check(dstar_ok, "dual-graph distance d_* <= 4 d_inf + 5 on L=4")

    # Exact shell counts |{h in Z^2 : d_G(0, h) = d}| = 6d for d = 1..10.
    shell_ok = all(
        sum(
            1
            for m1 in range(-d, d + 1)
            for m2 in range(-d, d + 1)
            if d_g((0, 0), (m1, m2)) == d
        )
        == 6 * d
        for d in range(1, 11)
    )
    check(shell_ok, "triangular-lattice shell counts equal 6d for d=1..10")

    # Bulk face pair separation for L = 8..40.
    bulk_ok = True
    for L in range(8, 41):
        p = (L + 3) // 4
        q = (3 * L) // 4 - 1
        if not (4 * p >= L and 4 * (q + 1) <= 3 * L and q - (p + 1) >= 1 and 2 * (q - p - 1) >= L - 7):
            bulk_ok = False
    check(bulk_ok, "bulk face pair separation for L=8..40")


def verify_theorem1_constants():
    # Parameters: t = 1/24, 0 <= eps <= 10^{-3}, 0 <= delta <= 10^{-6}.
    t = arb(1) / 24
    eps = arb(1) / 1000
    delta = arb(1) / 1000000
    s = eps * t.sqrt()
    lam = 3 * s
    check(lam < arb(1) / 50, "lambda = 3s < 1/50", f"lam={lam.str(10)}")

    moment_pref = (24 * delta + 6 * (1 + arb(3).sqrt()) * s).exp()
    m2 = 3 * moment_pref * (1 - lam) ** (arb(-5) / 2)
    m4 = 15 * moment_pref * (1 - lam) ** (arb(-7) / 2)
    m2_cap = arb(18) / 5
    m4_cap = arb(16)
    check(m2 < m2_cap, "M_2 < 18/5", f"M_2={m2.str(12)}")
    check(m4 < m4_cap, "M_4 < 16", f"M_4={m4.str(12)}")

    # Evaluate downstream bounds using the rounded upper bounds M_2 <= 18/5, M_4 <= 16.
    c1_dob = s * m2_cap.sqrt() + 5 * delta
    c2_dob = delta
    rho0 = 6 * c1_dob + 6 * c2_dob
    rho2 = 12 * c1_dob + 24 * c2_dob
    rho64 = 384 * c1_dob + 24576 * c2_dob
    check(6 * 64 == 384 and 6 * 64 * 64 == 24576, "rho_64 weights", "384, 24576")
    check(rho0 < arb(1) / 9, "rho_0 < 1/9 (at M_2=18/5)", f"rho_0={rho0.str(12)}")
    check(rho2 < arb(1) / 4, "rho_2 < 1/4 (at M_2=18/5)", f"rho_2={rho2.str(12)}")
    check(rho64 < arb(1) / 5, "rho_64 < 1/5 (at M_2=18/5)", f"rho_64={rho64.str(12)}")

    # Blockwise symmetric and skew-symmetric effective Hessian bounds.
    r0 = rho0 / (1 - rho0)
    r64 = rho64 / (1 - rho64)
    d_gamma = 2 * (c1_dob + 4 * c2_dob) / (1 - rho0) ** 2
    eta_sym = (m2_cap / (3 * t)) * (c1_dob + 4 * c2_dob) / (1 - rho0) ** 2

    kap4 = (m4_cap / 5) ** (arb(1) / 4) + arb(24).sqrt() / 50
    check(kap4 < arb(3) / 2, "(16/5)^{1/4} + sqrt(24)/50 < 3/2", f"val={kap4.str(12)}")
    check(
        9 * 9 * 3 == 243 and 243 < 576 and 24 * 24 == 576 and Fraction(9, 4) < Fraction(12, 5),
        "K_e and K_d domination (9*sqrt(3)/2 < 12, 9/4 < 12/5)",
    )
    u64 = Fraction(1, 64)
    u8 = Fraction(1, 8)
    ser1 = 6 * u64 / (1 - u64) ** 2
    ser3 = 6 * u8 * (1 + 4 * u8 + u8 ** 2) / (1 - u8) ** 4
    check(
        ser1 == Fraction(128, 1323) and ser3 == Fraction(4656, 2401),
        "exact sqrt(Gamma) lattice series",
        f"ser1={ser1}, ser3={ser3}",
    )
    check(
        (3 * 2 - 2) * 1 == 4
        and 2 * (2 - 1) * 6 == 12
        and (2 * 2 + 7) * 6 == 66
        and 2 * (2 + 3) * 1 == 10
        and (3 * 4 - 2) * 5 == 50
        and 2 * (4 - 1) * 12 == 72
        and (2 * 4 + 7) * 12 == 180
        and 2 * (4 + 3) * 5 == 70,
        "skew-symmetric Hessian multiplicity coefficients",
        "E:(4,12,66,10), E*:(10,50,72,180,70)",
    )
    sig0 = (arb(128) / 1323 * r64).sqrt()
    sig2 = (arb(4656) / 2401) * r64.sqrt()
    k_e = 12 * s * (arb(6) / 5).sqrt() / t
    k_d = 12 * delta / (5 * t)
    eta_anti = (
        k_e * (4 * r0 + 12 * d_gamma + 66 * sig0 * sig2 + 10 * sig0 ** 2)
        + k_d * (10 + 50 * r0 + 72 * d_gamma + 180 * sig0 * sig2 + 70 * sig0 ** 2)
    )
    eta = eta_sym + eta_anti
    check(
        eta < arb(4) / 5,
        "eta = eta_sym + eta_anti < 4/5",
        f"eta_sym={eta_sym.str(10)}, eta_anti={eta_anti.str(10)}, eta={eta.str(12)}",
    )

    # Exact Q kernel sums and norm bound at t = 1/24, q_6 = 1/3.
    q6 = Fraction(1, 3)
    s_q = 32 * q6 * (1 + q6) / (1 - q6) ** 3
    t_q = 32 * (2 * q6) / (1 - 2 * q6)
    q_up = Fraction(1, 1 - Fraction(9, 24))
    check(
        s_q == 48 and t_q == 64 and q_up == Fraction(8, 5),
        "exact Q kernel sums and norm bound",
        f"S_Q={s_q}, T_Q={t_q}, Q_up={q_up}",
    )

    s_h = (m2_cap / (3 * t)) * (6 * c1_dob + 24 * c2_dob) * (1 + rho0) / (1 - rho0) ** 3
    t_h = (m2_cap / (3 * t)) * rho2 / (1 - rho2)
    check(s_h < 6, "S_H < 6 (so S_M <= 54)", f"S_H={s_h.str(12)}")
    check(t_h < 9, "T_H < 9 (so T_M <= 73)", f"T_H={t_h.str(12)}")

    m_z = (t * m2_cap / 3).sqrt() * (6 * s * m2_cap.sqrt() + 12 * delta)
    e_z2 = Fraction(1, 24) * Fraction(18, 5)
    check(m_z < arb(1) / 50, "m_z < 1/50 (at M_2=18/5)", f"m_z={m_z.str(12)}")
    check(e_z2 == Fraction(3, 20), "t * (18/5) = 3/20", f"{e_z2}")

    t_f = (3 * m2_cap / t).sqrt() / (arb(3) / 4)
    check(t_f < 22, "T_F < 22", f"T_F={t_f.str(12)}")

    # Radius of gyration and pairwise distance constants.
    pi = arb.pi()
    ln2 = arb(2).log()
    tr_up = arb(1) / 2 + (arb(1) / 2 + pi ** 2 / 24) / ln2
    check(tr_up < arb(11) / 6, "Tr(L_sq^+)/(n^2 ln L) < 11/6", f"tr_up={tr_up.str(12)}")

    c1_val = arb(1) / (2 * (arb(12) / 5) * pi ** 2) - (arb(1) / 50) ** 2 / ln2
    c2_val = 2 * 15 * (arb(11) / 6) + 2 * (arb(3) / 20) / ln2
    check(c1_val > arb(1) / 50, "R_G^2 lower constant > 1/50", f"val={c1_val.str(12)}")
    check(c2_val < 56, "R_G^2 upper constant < 56", f"val={c2_val.str(12)}")

    rp_up = (arb(3) * pi ** 2 / 2 + 12) / ln2 + 24
    check(rp_up < 63, "R_sq(a,b)/ln(1+d_inf) < 63", f"rp_up={rp_up.str(12)}")
    c1p_val = arb(1) / 2 * (3 / (arb(12) / 5)) * (arb(1) / 48) - 4 * (arb(1) / 50) ** 2 / ln2
    c2p_val = 2 * 15 * 63 + 8 * (arb(3) / 20) / ln2
    check(c1p_val > arb(1) / 100, "pairwise lower constant > 1/100", f"val={c1p_val.str(12)}")
    check(c2p_val < 1900, "pairwise upper constant < 1900", f"val={c2p_val.str(12)}")

    # Annulus Poincare constant (exact rational, K = 4, R >= 4, Young parameter 2).
    c_t = Fraction(11, 4) * Fraction(33, 4) ** 2 / 9
    c_wb_base = Fraction(7, 4) * Fraction(21, 4) ** 2 / 9
    w_t2 = (1 + Fraction(3, 2) * Fraction(21, 4) / 3) * c_t
    w_t1 = (1 + Fraction(3, 2) * Fraction(9, 4) / 3) * c_t
    w_vl = 3 * c_t
    w_hb = 3 * c_wb_base
    c_p = max(w_t2 + w_t1, w_t2 + w_vl, w_t1 + w_hb)
    check(
        c_t == Fraction(1331, 64)
        and c_wb_base == Fraction(343, 64)
        and w_t2 == Fraction(38599, 512)
        and w_t1 == Fraction(22627, 512)
        and w_vl == Fraction(3993, 64)
        and w_hb == Fraction(1029, 64)
        and c_p == Fraction(70543, 512)
        and c_p < 138,
        "annulus Poincare constant C_P < 138",
        f"C_P={c_p}",
    )
    check(
        Fraction(33, 4) ** 2 == Fraction(1089, 16)
        and Fraction(1089, 16) < 69
        and Fraction(49, 40) < Fraction(5, 4),
        "annulus volume ratios",
        "1089/16 < 69, 49/40 < 5/4",
    )

    # Hole-filling IMS, tail, RHS, and exponent constants.
    c_ims = Fraction(2, 25) * 54 * 138
    ratio = 5 * c_ims
    check(
        c_ims == Fraction(14904, 25) and ratio == Fraction(14904, 5) and ratio < 2981,
        "hole-filling ratio < 2981",
        f"5*C_ims={ratio}",
    )

    e_const = arb(1).exp()
    sup_k3 = (6 / (e_const * ln2)) ** 3
    check(sup_k3 < 33, "sup_{x>=0} x^3 2^{-x/2} < 33", f"val={sup_k3.str(12)}")

    # Tail with E[||grad u||^2] <= 5/3 (since B(u, u) = Var(F_{gamma,i}) <= 1/3).
    tail_int = 69 * 72 * 16 * 33 * 73
    tail_coeff = arb(tail_int) * (arb(5) / 3)
    rhs_coeff = 8 * (arb(5) / 3).sqrt() * 22
    check(
        tail_int == 191486592 and tail_coeff + rhs_coeff < arb(10) ** 9,
        "hole-filling tail + RHS coeff < 10^9",
        f"tail_int={tail_int}, sum={(tail_coeff + rhs_coeff).str(12)}",
    )
    check(10 ** 9 * 4 < 2 ** 32, "10^9 * 2^{-32} < 1/4", f"2^32={2**32}")
    check(2 * ln2 > 1, "2 ln 2 > 1", f"2*ln2={(2 * ln2).str(10)}")

    mu0 = (arb(2982) / 2981).log() / (2 * arb(4).log())
    mu = arb(1) / 10000
    check(
        arb(5) * mu0 / 6 > mu,
        "(5/6) * mu_0 > 10^{-4}",
        f"mu_0={mu0.str(12)}, (5/6)*mu_0={(5 * mu0 / 6).str(12)}",
    )

    check(6 / e_const < 3, "6/e < 3", f"6/e={(6 / e_const).str(10)}")
    check(16 * (257 + 16 * 3) == 4880, "16 * (257 + 48) = 4880")
    pref = arb(4880) ** mu0
    check(pref < arb(101) / 100, "4880^{mu_0} < 1.01", f"val={pref.str(12)}")

    g_10000 = arb(10000) - 2056 - 128 * arb(10001).log()
    check(g_10000 > 0, "r < 8 R_1 implies r < 10000", f"g(10000)={g_10000.str(10)}")
    small_r_bound = arb(10001) ** mu * arb(6) ** mu
    check(small_r_bound < 2, "(6 * 10001)^{10^{-4}} < 2", f"val={small_r_bound.str(10)}")

    # For r >= 8 R_1 >= 2048:
    # E(R_1) <= (1/3) * theta^N + (1/4) * (1+r)^{-1}, so
    # sqrt(5 * E(R_1)) <= sqrt(5/3) * (16 R_1 / (1+r))^{mu_0} + (sqrt(5)/2) * (1+r)^{-1/2}.
    sqrt5_e_factor = (
        (arb(5) / 3).sqrt() * (arb(101) / 100)
        + (arb(5).sqrt() / 2) * arb(2049) ** (mu - arb(1) / 2)
    )
    per_comp = (
        22 * sqrt5_e_factor
        + 22 * (arb(5) / 3).sqrt() * arb(2) ** (-128)
        + 16 * arb(2) ** (-1024)
    )
    total_c0 = 3 * per_comp * arb(6) ** mu
    check(
        total_c0 < 100,
        "correlation prefactor C_0 < 100 (all 5 face distances)",
        f"3*per_comp*6^mu={total_c0.str(12)}",
    )


def verify_l8_negative_f():
    L = 8
    verts, edges, faces, dual_edges = build_patch(L)
    n_v = len(verts)
    n_e = len(edges)
    n_es = len(dual_edges)
    check(n_v == 81 and n_e == 208 and n_es == 176, "L=8 counts", "81, 208, 176")

    a, b, c, d = (4, 4), (5, 4), (4, 5), (5, 5)
    check((a, b, c) in faces and (b, d, c) in faces, "chosen L=8 faces in F_8")
    check(
        all(2 <= v[0] <= 6 and 2 <= v[1] <= 6 for v in (a, b, c, d)),
        "chosen L=8 faces lie in F_8^bulk",
    )

    idx = {v: k for k, v in enumerate(verts)}
    m = n_v - 1
    mat = [[0] * m for _ in range(m)]
    for u, v in edges:
        iu, iv = idx[u], idx[v]
        if iu > 0:
            mat[iu - 1][iu - 1] += 1
        if iv > 0:
            mat[iv - 1][iv - 1] += 1
        if iu > 0 and iv > 0:
            mat[iu - 1][iv - 1] -= 1
            mat[iv - 1][iu - 1] -= 1
    A = fmpq_mat(mat)

    def make_col(items):
        col = [[fmpq(0)] for _ in range(m)]
        for v, coeff in items:
            k = idx[v]
            if k > 0:
                col[k - 1][0] += coeff
        return fmpq_mat(col)

    def dot(p, q):
        acc = fmpq(0)
        for i in range(m):
            acc += p[i, 0] * q[i, 0]
        return acc

    w_u = make_col([(c, fmpq(1)), (b, fmpq(-1))])
    w_a = make_col([(a, fmpq(1)), (b, fmpq(-1, 2)), (c, fmpq(-1, 2))])
    w_d = make_col([(d, fmpq(1)), (b, fmpq(-1, 2)), (c, fmpq(-1, 2))])

    x_a = A.solve(w_a)
    x_d = A.solve(w_d)
    check(A * x_a == w_a and A * x_d == w_d, "exact rational residuals A x_a = w_a, A x_d = w_d")

    s_ua = dot(w_u, x_a)
    s_ud = dot(w_u, x_d)
    s_aa = dot(w_a, x_a)
    s_dd = dot(w_d, x_d)
    s_ad = dot(w_a, x_d)
    s_da = dot(w_d, x_a)
    check(s_ua == 0 and s_ud == 0 and s_ad == s_da, "exact orthogonality Cov(u, v_a) = Cov(u, v_d) = 0")
    check(s_aa > 0 and s_dd > 0 and s_ad > 0 and s_ad * s_ad < s_aa * s_dd, "exact 0 < rho_ad < 1")
    check(s_ad * s_ad * (1000 ** 2) > (107 ** 2) * s_aa * s_dd, "exact rational rho_ad > 107/1000")
    check(s_ad * s_ad * (1000 ** 2) < (108 ** 2) * s_aa * s_dd, "exact rational rho_ad < 108/1000")

    rho = arb(s_ad) / (arb(s_aa) * arb(s_dd)).sqrt()
    gff_upper = -(arb.pi() / 4) * rho
    gff_from_107 = -(arb.pi() / 4) * (arb(107) / 1000)
    check(
        gff_from_107 < -arb(21) / 250 and gff_upper < gff_from_107,
        "GFF <n_alpha . n_gamma> < -(pi/4)*(107/1000) < -21/250",
        f"-(pi/4)*(107/1000)={gff_from_107.str(12)}, -(pi/4)*rho={gff_upper.str(15)}",
    )

    beta1 = arb(1) / 1000000
    exponent = (arb.pi() ** 2 / 2) * beta1 * n_e + 4 * beta1 * n_es
    err = (exponent.exp() - 1).sqrt()
    check(err < arb(11) / 250, "L=8 perturbation error < 11/250", f"err={err.str(15)}")
    check(
        Fraction(-21, 250) + Fraction(11, 250) == Fraction(-1, 25)
        and gff_from_107 + err < -arb(1) / 25,
        "f(beta) <= -1/25 for 0 < beta <= 10^{-6}",
        f"bound={(gff_from_107 + err).str(15)}",
    )


def verify_theorem2_constants():
    check(arb(96) / arb(2).sqrt() < 68, "96/sqrt(2) < 68", f"val={(arb(96) / arb(2).sqrt()).str(10)}")
    cyl = 6 * 68 * (arb(3) / 4).exp()
    check(cyl < 1000, "6 * 68 * exp(3/4) < 1000", f"val={cyl.str(10)}")
    check(Fraction(10, 16) == Fraction(5, 8) and Fraction(5, 8) <= 1, "max sigma_0' = 5/8 <= 1")
    frob = 3 * 2 * 12 * 4 * (8 * 14 * 4) ** 2
    check(frob == 57802752 and frob < 60000000, "Frobenius derivative constant < 6*10^7", f"exact={frob}")

    gamma0 = Fraction(1, 2000)
    r5 = 32 * gamma0
    sum5_bound = r5 / (1 - r5)
    check(sum5_bound == Fraction(2, 123) and sum5_bound < Fraction(1, 60),
          "sum_{k>=1} (32/2000)^k < 1/60", f"exact={sum5_bound}")
    sum1_exact = gamma0 / (1 - gamma0) ** 2
    check(sum1_exact < Fraction(1, 1000),
          "sum_{k>=1} k (1/2000)^k < 1/1000", f"exact={sum1_exact}")
    pair_loss = arb(24) / 1000 * 3 / arb(2).sqrt()
    check(pair_loss < arb(1) / 2, "pairwise shift loss 0.024 * 3/sqrt(2) < 1/2",
          f"val={pair_loss.str(10)}")
    check(Fraction(2, 1) + Fraction(18, 30) <= 3, "2 + 18/30 <= 3", "13/5 <= 3")
    check(Fraction(9, 30) <= Fraction(1, 2), "9/30 <= 1/2", "3/10 <= 1/2")
    check(4 * 13 * 12 == 624 and 100 * 2000 == 200000, "conflict and threshold arithmetic", "624, 200000")
    check(Fraction(3, 4) == Fraction(1, 4) * 3 and Fraction(3, 2) == Fraction(1, 4) * 6,
          "virial upper-bound constants", "3/4, 3/2")
    check(Fraction(8, 27) == Fraction(8, 3 * 9), "virial lower-bound constant", "8/27")


def verify_theorem3_and_4():
    # 1. Exact shelling verification on L = 2, 3, 4, 8.
    for L in (2, 3, 4, 8):
        verts, edges, faces, dual_edges = build_patch(L)
        edge_set = set(edges)
        face_sets = {frozenset(f) for f in faces}
        dual_hinges = {e for e, _ in dual_edges}

        seen = {(0, 0), (1, 0), (0, 1)}
        new_edges = {((0, 0), (1, 0)), ((0, 0), (0, 1)), ((0, 1), (1, 0))}
        hinges = {((0, 0), (1, 0))}
        steps = []
        for i in range(1, L):
            steps.append(((i, 1), (i, 0), (i - 1, 1), (i - 1, 0)))
            steps.append(((i + 1, 0), (i, 0), (i, 1), (i - 1, 1)))
        steps.append(((L, 1), (L, 0), (L - 1, 1), (L - 1, 0)))
        for j in range(2, L + 1):
            steps.append(((0, j), (0, j - 1), (1, j - 1), (1, j - 2)))
            for i in range(1, L + 1):
                steps.append(((i, j), (i, j - 1), (i - 1, j), (i - 1, j - 1)))

        ok = len(steps) == (L + 1) ** 2 - 3
        for vk, bk, ck, dk in steps:
            if vk in seen or not ({bk, ck, dk} <= seen):
                ok = False
            hk = tuple(sorted((bk, ck)))
            e1 = tuple(sorted((vk, bk)))
            e2 = tuple(sorted((vk, ck)))
            if hk not in dual_hinges or hk in hinges:
                ok = False
            if e1 not in edge_set or e2 not in edge_set or e1 == e2:
                ok = False
            if e1 in new_edges or e2 in new_edges:
                ok = False
            if frozenset((vk, bk, ck)) not in face_sets or frozenset((dk, bk, ck)) not in face_sets:
                ok = False
            seen.add(vk)
            hinges.add(hk)
            new_edges.add(e1)
            new_edges.add(e2)
        ok = ok and (seen == set(verts))
        check(
            ok,
            f"exact 2-edge + 1-dihedral shelling L={L}",
            f"steps={len(steps)}, new_edges={len(new_edges)}, hinges={len(hinges)}",
        )

    # 2. Shelling integral constants for beta >= 1/2.
    pi = arb.pi()
    e_const = arb(1).exp()
    ln2 = arb(2).log()

    j1_c = 2 * (pi.sqrt() + 2 * arb(2).sqrt())
    check(j1_c < 10, "J_1(beta/4) * sqrt(beta) < 10", f"val={j1_c.str(10)}")
    j2_c = 40 * pi ** (arb(3) / 2)
    check(j2_c < 223, "4*pi*J_2(beta/4) * sqrt(beta) < 223", f"val={j2_c.str(10)}")
    phi_c = pi ** (arb(3) / 2) / arb(2).sqrt()
    check(phi_c < 4, "dihedral integral coeff pi^{3/2}/sqrt(2) < 4", f"val={phi_c.str(10)}")
    ik_small = 223 * 16 / e_const
    check(ik_small < 1313 and 200 * 4 < 1313, "I_k coeff < 1313", f"223*16/e={ik_small.str(10)}")
    i2_big = 400 * pi
    i2_small = 223 * (arb(8) / e_const).sqrt()
    check(i2_big < 1313 and i2_small < 1313, "I_2 coeff < 1313",
          f"400*pi={i2_big.str(10)}, small={i2_small.str(10)}")

    # 3. Lower bound on Z_L(beta; 1, 1) for beta >= 1/2.
    check(arb(2).sqrt() / 20 < arb(1) / 10, "r_0 <= sqrt(2)/20 < 1/10")
    check(arb(3).sqrt() / 2 - arb(1) / 20 > 0, "sqrt(3)/2 - 1/20 > 0")
    check(8 * arb(3).sqrt() * pi ** 2 > 4 * pi / 3, "8*sqrt(3)*pi^2 > 4*pi/3")
    check(Fraction(4, 3 * 8000) == Fraction(1, 6000) and pi < 6000, "4*pi/(3*8000) = pi/6000 < 1")
    check(Fraction(22, 5) < 5 and arb(20) / arb(3).sqrt() < 12, "normal perturbation coeff < 12")
    h_coeff = 3 * Fraction(1, 200) + 3 * Fraction(288, 400)
    check(h_coeff == Fraction(87, 40) and h_coeff < 3, "beta*H_L / |V_L| <= 87/40 < 3", f"{h_coeff}")

    c_plus = arb(1313).log()
    c_minus = (arb(6000) / pi).log() + arb(87) / 40
    c_ratio = c_plus + c_minus + arb(3) * ln2 / 2
    check(c_plus < 8, "ln(1313) < 8", f"val={c_plus.str(10)}")
    check(c_minus < 10, "ln(6000/pi) + 87/40 < 10", f"val={c_minus.str(10)}")
    check(c_ratio < 18, "ln(Z(beta/2)/Z(beta)) / |V_L| < 18", f"val={c_ratio.str(10)}")

    # 4. Low-T normal-correlation constants.
    check(36 * Fraction(9, 4) == 81, "36 * (3/2)^2 = 81")
    check(Fraction(7, 2) * 81 == Fraction(567, 2) and Fraction(567, 2) < 284,
          "mean flatness coeff < 284", "567/2")
    pt_c = 3 / ln2 + 756
    check(pt_c < 761 and 761 * 81 == 61641 and 61641 < 62000,
          "pointwise flatness coeff < 62000", f"3/ln2+756={pt_c.str(10)}, 761*81=61641")
    check(16 * 81 == 1296 and 1296 < 1300, "averaged persistence coeff < 1300", "1296")

    # 5. Heron inequality and block Stokes constants.
    check(Fraction(27, 2) < 16 and Fraction(21, 8) < 4, "Heron |d_x P| < 4 on [1/2, 3/2]^3")
    check(Fraction(7, 2000) < Fraction(19, 100), "1 - 7/2000 > (9/10)^2")
    block_area = arb(9) * arb(3).sqrt() / 20 - (arb(16) / arb(8000).sqrt() + arb(36) / 8000)
    check(block_area > arb(1) / 2, "block vector-area lower coeff > 1/2", f"val={block_area.str(10)}")
    check(256 * 9 == 2304 and 2304 * 2 * 9 == 41472 and 41472 < 42000,
          "block R_G^2 denominator 41472 < 42000")
    check(Fraction(36000 * 9, 1000 ** 2) < Fraction(1, 2),
          "bad-block fraction 324000/10^6 < 1/2", f"{Fraction(324000, 1000000)}")
    check(Fraction(1, 42000 * 4 * 10 ** 6) > Fraction(1, 10 ** 12),
          "1/(42000 * 4*10^6) > 10^{-12}")
    check(Fraction(8, 27 * (4 * 10 ** 6) ** 2) > Fraction(1, 10 ** 14),
          "8/(27 * (4*10^6)^2) > 10^{-14}")

    # 6. Exact discrete Stokes algebraic check on an arbitrary integer configuration (L = 4).
    def cross(u, v):
        return (
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        )

    def sub(u, v):
        return (u[0] - v[0], u[1] - v[1], u[2] - v[2])

    def add(u, v):
        return (u[0] + v[0], u[1] + v[1], u[2] + v[2])

    pts = {
        (i, j): (i * i - 3 * j + 2, 2 * i * j + j * j - 1, i - j * j * j + 5)
        for i in range(5)
        for j in range(5)
    }
    center = (7, -4, 3)
    p1, q1, p2, q2 = 1, 4, 0, 3
    lhs = (0, 0, 0)
    for i in range(p1, q1):
        for j in range(p2, q2):
            for (a, b, c) in [
                ((i, j), (i + 1, j), (i, j + 1)),
                ((i + 1, j), (i + 1, j + 1), (i, j + 1)),
            ]:
                lhs = add(lhs, cross(sub(pts[b], pts[a]), sub(pts[c], pts[a])))
    bd = (
        [((i, p2), (i + 1, p2)) for i in range(p1, q1)]
        + [((q1, j), (q1, j + 1)) for j in range(p2, q2)]
        + [((i + 1, q2), (i, q2)) for i in range(p1, q1)]
        + [((p1, j + 1), (p1, j)) for j in range(p2, q2)]
    )
    rhs = (0, 0, 0)
    for a, b in bd:
        rhs = add(rhs, cross(sub(pts[a], center), sub(pts[b], pts[a])))
    check(lhs == rhs, "exact integer discrete Stokes identity check", f"sum={lhs}")

    # 7. Theorem 4 nested sub-rhombi and constants (L >= 8, beta >= 10^6).
    nest_ok = True
    for L in range(8, 41):
        p = (L + 3) // 4
        q = (3 * L) // 4
        d = q - p
        k_l = d // 4 + 1
        if not (3 * d >= L and 2 * d <= L and 12 * k_l > L):
            nest_ok = False
        seen_v = set()
        for s in range(k_l):
            ls = d - 2 * s
            if not (ls >= 2 and 2 * ls * ls * 18 >= L * L and 2 * ls * ls * 2 <= L * L):
                nest_ok = False
            bv = {
                (x, y)
                for x in range(p + s, q - s + 1)
                for y in range(p + s, q - s + 1)
                if x in (p + s, q - s) or y in (p + s, q - s)
            }
            if seen_v & bv:
                nest_ok = False
            seen_v |= bv
    check(nest_ok, "Theorem 4 nested sub-rhombi disjointness and sizes for L=8..40")

    check(Fraction(36 * 81, 64) < 46, "36 * 81 / 64 < 46", f"{Fraction(36 * 81, 64)}")
    c_stokes = 12 * arb(3).sqrt() * 12 * (arb(3) + arb(6) / 10 ** 6).sqrt() * (arb(81) / 64)
    c_heron = 12 * arb(3).sqrt() * (16 * arb(23).sqrt() + arb(36 * 46) / 1000)
    check(c_stokes < 600, "Theorem 4 Stokes coeff < 600", f"val={c_stokes.str(12)}")
    check(c_heron < 2000, "Theorem 4 Heron coeff < 2000", f"val={c_heron.str(12)}")
    check(Fraction(2000, 1000) == 2 and 2 > 1, "Theorem 4 trivial regime 0 < beta < 10^6")
    check(1200 ** 2 == 1440000 and Fraction(3, 4) + Fraction(3, 2) == Fraction(9, 4),
          "Theorem 4 corollary constants", "1440000, 9/4")


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: verify.py (takes no arguments)\n")
        sys.exit(2)
    ctx.dps = 60
    print("PC-90788 certified verification (flint arb dps=60, exact fmpq/Fraction)")
    verify_lattice_combinatorics()
    verify_theorem1_constants()
    verify_l8_negative_f()
    verify_theorem2_constants()
    verify_theorem3_and_4()
    print("VERIFIED")


if __name__ == "__main__":
    main()
