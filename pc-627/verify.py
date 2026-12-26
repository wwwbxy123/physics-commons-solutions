"""Standalone exact-arithmetic verifier for PC-627 (3D Ising block B6).

Uses only the Python standard library (exact int and fractions.Fraction).
Contains no floating-point literals, no float() calls, and no assert statements
so behavior is identical under -I, -B, -O, and -OO.

Credits for prior accepted Physics Commons methods re-implemented/extended here:
- Punctured-lattice covariance bound, single-site two-copy bonus, and pair-deficit
  affine majorant follow the framework of Feng-Yuan Kuang (#5389), building on
  the single-edge FK conditioning of Huai-Ming Yu (#4685).
- The two-copy disagreement-set plaquette surgery (Theorem 1), multi-edge
  monotone-difference FKG lemma and diagonal-pair two-stage bound (Theorem 2),
  global closed-form FK bound (Theorem 2), z=0-separator B_3 factorization,
  and bit-rotated 4x4x7 exact transfer matrix are implemented from scratch here.
"""

from fractions import Fraction
from itertools import product, repeat
from operator import add, mul


def require(cond, msg):
    if not cond:
        raise RuntimeError("VERIFICATION FAILED: " + msg)


def fmt_floor(q, digits=9):
    """Exact decimal truncation of a nonnegative Fraction q to `digits` places."""
    require(q >= 0, "fmt_floor requires nonnegative Fraction")
    scale = 10 ** digits
    n = (q.numerator * scale) // q.denominator
    whole, frac = divmod(n, scale)
    return f"{whole}.{frac:0{digits}d}"


def fmt_ceil(q, digits=9):
    """Exact decimal ceiling of a nonnegative Fraction q to `digits` places."""
    require(q >= 0, "fmt_ceil requires nonnegative Fraction")
    scale = 10 ** digits
    n = -((-q.numerator * scale) // q.denominator)
    whole, frac = divmod(n, scale)
    return f"{whole}.{frac:0{digits}d}"


def prod_frac(xs):
    p = Fraction(1, 1)
    for x in xs:
        p *= x
    return p


def hyp_from_r(r):
    """Return exact (tanh(2K), sinh(2K), cosh(2K)) for r = exp(2K) >= 1."""
    require(isinstance(r, Fraction) and r >= 1, "r must be Fraction >= 1")
    r2 = r * r
    return (r2 - 1) / (r2 + 1), (r2 - 1) / (2 * r), (r2 + 1) / (2 * r)


def ch_sum_r(rs):
    """Exact cosh(sum_k 2K_k) where rs[k] = exp(2K_k)."""
    P = prod_frac(rs)
    return (P * P + 1) / (2 * P)


def sh_sum_r(rs):
    """Exact sinh(sum_k 2K_k) where rs[k] = exp(2K_k)."""
    P = prod_frac(rs)
    return (P * P - 1) / (2 * P)


def th_sum_r(rs):
    """Exact tanh(sum_k 2K_k) where rs[k] = exp(2K_k)."""
    P = prod_frac(rs)
    return (P * P - 1) / (P * P + 1)


def l1_dist(a, b=(0, 0, 0)):
    return abs(a[0] - b[0]) + abs(a[1] - b[1]) + abs(a[2] - b[2])


def canon_edge(u, v):
    return (u, v) if u < v else (v, u)


# =============================================================================
# Theorem 1: Two-copy disagreement-set plaquette surgery (c_spin)
# =============================================================================

def case_d_bounds(B_rs, C_rs, r2_hi, rh, has_g):
    """Exact rational (a1, a2) such that for x in D0 = D \\ {u, u'}:
        M_D(x, u) <= a1 * M_{D\\{u'}}(x, u) + a2 * M_{D\\{u}}(x, u').
    Here r2_hi >= exp(2 K_{u,u'}), B_rs are upper bounds on exp(2 K_{u,b}) for
    b in B = N_{D0}(u)\\{g}, C_rs on exp(2 K_{u',c}) for c in C = N_{D0}(u')\\{g},
    and rh >= exp(2 h) (active iff has_g and rh > 1).
    """
    t2, _, ch2 = hyp_from_r(r2_hi)
    if has_g and rh > 1:
        th, _, chh = hyp_from_r(rh)
    else:
        th, chh = Fraction(0, 1), Fraction(1, 1)
        has_g = False

    chB = prod_frac([hyp_from_r(r)[2] for r in B_rs])
    chC = prod_frac([hyp_from_r(r)[2] for r in C_rs])
    tB = [hyp_from_r(r)[0] for r in B_rs]
    tC = [hyp_from_r(r)[0] for r in C_rs]

    def even_odd(ts):
        pp = prod_frac([1 + t for t in ts])
        pm = prod_frac([1 - t for t in ts])
        return (pp + pm) / 2, (pp - pm) / 2

    Be, Bo = even_odd(tB)
    Ce, Co = even_odd(tC)
    c00 = 1 + t2 * th * th
    c11 = t2 + th * th
    cg = th * (1 + t2)
    # Upper-bound 1 - th^2 <= 1 so every coefficient is manifestly nondecreasing
    # in (t2, th, tB, tC), hence valid uniformly for all h in [0, h_0].
    rem1 = t2 if has_g else Fraction(0, 1)

    max_b = Fraction(0, 1)
    for i in range(len(tB)):
        re, ro = even_odd(tB[:i] + tB[i + 1:])
        cb = (
            c00 * re * (Ce - 1)
            + c11 * ro * Co
            + cg * (ro * (Ce - 1) + re * Co)
            + th * rem1 * ro
        )
        if cb > max_b:
            max_b = cb

    max_c = Fraction(0, 1)
    for j in range(len(tC)):
        re, ro = even_odd(tC[:j] + tC[j + 1:])
        cc = c00 * Bo * ro + c11 * (Be - 1) * re + cg * (Be * ro + Bo * re)
        if cc > max_c:
            max_c = cc

    if has_g:
        mg = rem1 * Be + (1 + t2) * (Be * (Ce - 1) + Bo * Co)
        # Allocate mg to max_c alone so a1 and a2 are each individually
        # nondecreasing in (t2, th, tB, tC).
        if mg > max_c:
            max_c = mg

    a1 = 2 * ch2 * chh * chC * (c00 + max_b)
    a2 = 2 * ch2 * chh * chB * (c11 + max_c)
    return a1, a2


def c_spin_worst_load(r_lo, r_hi, rh=Fraction(1, 1)):
    """Exact upper bound W on the load of every target oriented j-edge (a, b)
    across all local disagreement-set configurations and all x != y in V_h,
    yielding D_j <sigma_x sigma_y> >= (1 / W) D_i <sigma_x sigma_y>.
    Axis order is (i, j, k) = (0, 1, 2).
    """
    t1l, sh1l, ch1l = hyp_from_r(r_lo[0])
    t2l, sh2l, ch2l = hyp_from_r(r_lo[1])
    _, _, ch3l = hyp_from_r(r_lo[2])
    for ax in range(3):
        require(r_lo[ax] > 1 and r_lo[ax] <= r_hi[ax], "invalid r_lo/r_hi box")
    require(rh >= 1, "rh must be >= 1")
    c_A = Fraction(1, 1) / (t1l * t2l)

    d_cache = {}

    def get_d(b1, b2, b3, c1, c2, c3, hg):
        key = (b1, b2, b3, c1, c2, c3, hg)
        if key not in d_cache:
            B_rs = [r_hi[0]] * b1 + [r_hi[1]] * b2 + [r_hi[2]] * b3
            C_rs = [r_hi[0]] * c1 + [r_hi[1]] * c2 + [r_hi[2]] * c3
            d_cache[key] = case_d_bounds(B_rs, C_rs, r_hi[1], rh, hg)
        return d_cache[key]

    worst = Fraction(0, 1)
    g_opts = (False,) if rh == 1 else (False, True)
    for gD in g_opts:
        giD = gD and (rh > 1)
        giDc = (not gD) and (rh > 1)
        # Drop cosh(2h) >= 1 in denominators so the bound holds uniformly for all h in [0, h_0].
        cgD = Fraction(1, 1)
        cgDc = Fraction(1, 1)
        c1_D = ch_sum_r(
            [r_hi[0], r_hi[1], r_hi[2], r_hi[2]] + ([rh] if giD else [])
        ) / (sh1l * sh2l * cgDc)
        c1_Dc = ch_sum_r(
            [r_hi[0], r_hi[1], r_hi[2], r_hi[2]] + ([rh] if giDc else [])
        ) / (sh1l * sh2l * cgD)

        for xa in (0, 1):
            for yb in (0, 1):
                for a2 in (0, 1):
                    for a3 in (0, 1, 2):
                        den_a_p = (ch2l ** a2) * (ch3l ** a3) * cgD
                        for b2 in (0, 1):
                            for b3 in (0, 1, 2):
                                den_b_c = (ch2l ** (1 - b2)) * (ch3l ** (2 - b3)) * cgDc
                                s00 = [None, None, None, None]
                                s11 = [None, None, None, None]
                                s01 = [None, None, None, None]
                                for po in (0, 1):
                                    for qo in (0, 1):
                                        idx = po * 2 + qo
                                        # Side (0, 0): p, q in D_t^c.
                                        # D_1 has (u, u') = (a, b); D_2 has reversed (u, u') = (b, a),
                                        # so D_2 swaps (R_B, R_C) -> (R_C, R_B) and shares denominator dCc.
                                        v = c_A
                                        if not yb:
                                            dCc = (ch1l ** (1 - qo)) * den_b_c
                                            if xa:
                                                d1 = ch_sum_r(
                                                    [r_hi[1]]
                                                    + [r_hi[0]] * qo
                                                    + [r_hi[1]] * b2
                                                    + [r_hi[2]] * b3
                                                    + ([rh] if giD else [])
                                                ) / (sh1l * t2l * dCc)
                                                d2 = sh_sum_r(
                                                    [r_hi[1]]
                                                    + [r_hi[0]] * qo
                                                    + [r_hi[1]] * b2
                                                    + [r_hi[2]] * b3
                                                    + ([rh] if giD else [])
                                                ) / (sh1l * dCc)
                                            else:
                                                a1v = get_d(po, a2, a3, qo, b2, b3, giD)[0]
                                                a2v = get_d(qo, b2, b3, po, a2, a3, giD)[1]
                                                d1 = a1v / (2 * sh1l * t2l * dCc)
                                                d2 = a2v / (2 * sh1l * dCc)
                                            v += (c1_D + d1 + d2) / 2
                                        s00[idx] = v

                                        # Side (1, 1): p, q in D_t.
                                        # D_1' has (v, v') = (b, a); D_2' has reversed (v, v') = (a, b),
                                        # so D_2' swaps (R_{C^c}, R_{B^c}) -> (R_{B^c}, R_{C^c}) and shares dCpc.
                                        v = c_A
                                        if not xa:
                                            dCpc = (ch1l ** po) * den_a_p
                                            if yb:
                                                d1 = ch_sum_r(
                                                    [r_hi[1]]
                                                    + [r_hi[0]] * (1 - po)
                                                    + [r_hi[1]] * (1 - a2)
                                                    + [r_hi[2]] * (2 - a3)
                                                    + ([rh] if giDc else [])
                                                ) / (sh1l * t2l * dCpc)
                                                d2 = sh_sum_r(
                                                    [r_hi[1]]
                                                    + [r_hi[0]] * (1 - po)
                                                    + [r_hi[1]] * (1 - a2)
                                                    + [r_hi[2]] * (2 - a3)
                                                    + ([rh] if giDc else [])
                                                ) / (sh1l * dCpc)
                                            else:
                                                a1v = get_d(
                                                    1 - qo, 1 - b2, 2 - b3,
                                                    1 - po, 1 - a2, 2 - a3,
                                                    giDc,
                                                )[0]
                                                a2v = get_d(
                                                    1 - po, 1 - a2, 2 - a3,
                                                    1 - qo, 1 - b2, 2 - b3,
                                                    giDc,
                                                )[1]
                                                d1 = a1v / (2 * sh1l * t2l * dCpc)
                                                d2 = a2v / (2 * sh1l * dCpc)
                                            v += (c1_Dc + d1 + d2) / 2
                                        s11[idx] = v

                                        # Side (0, 1): p in D_t^c, q in D_t (two distinct preimages)
                                        c2a = th_sum_r(
                                            [r_hi[0]] * po
                                            + [r_hi[1]] * a2
                                            + [r_hi[2]] * a3
                                            + ([rh] if giD else [])
                                        )
                                        c2b = th_sum_r(
                                            [r_hi[0]] * (1 - qo)
                                            + [r_hi[1]] * (1 - b2)
                                            + [r_hi[2]] * (2 - b3)
                                            + ([rh] if giDc else [])
                                        )
                                        s01[idx] = (c2a if xa else c2a / 2) + (c2b if yb else c2b / 2)

                                for sp in range(4):
                                    for sm in range(4):
                                        if sp == 0:
                                            vp = s00[sm]
                                        elif sp == 1:
                                            vp = s01[sm]
                                        elif sp == 2:
                                            vp = Fraction(0, 1)
                                        else:
                                            vp = s11[sm]
                                        if sm == 0:
                                            vm = s00[sp]
                                        elif sm == 1:
                                            vm = s01[sp]
                                        elif sm == 2:
                                            vm = Fraction(0, 1)
                                        else:
                                            vm = s11[sp]
                                        tot = (vp + vm) / 2
                                        if tot > worst:
                                            worst = tot
    return worst


def c_spin_closed_simple(r_lo, r_hi, rh=Fraction(1, 1)):
    """Single-line closed-form upper bound W_simple >= c_spin_worst_load
    valid for all r_lo <= r_hi (strictly > 1) and rh >= 1."""
    t1l, sh1l, _ = hyp_from_r(r_lo[0])
    t2l, sh2l, _ = hyp_from_r(r_lo[1])
    c_A = Fraction(1, 1) / (t1l * t2l)
    has_g = rh > 1
    full_rs = [r_hi[0], r_hi[1], r_hi[2], r_hi[2]]
    c1 = ch_sum_r(full_rs + ([rh] if has_g else [])) / (sh1l * sh2l)
    a1_max, a2_max = case_d_bounds(full_rs, full_rs, r_hi[1], rh, has_g)
    a1_x = 2 * ch_sum_r([r_hi[1]] + full_rs + ([rh] if has_g else []))
    a2_x = 2 * sh_sum_r([r_hi[1]] + full_rs + ([rh] if has_g else []))
    d1 = max(a1_max, a1_x) / (2 * sh1l * t2l)
    d2 = max(a2_max, a2_x) / (2 * sh1l)
    return max(c_A + (c1 + d1 + d2) / 2, Fraction(2, 1))


# =============================================================================
# Theorem 2: Exact z=0-separator B_3 wired kernel & 4x4x7 free transfer matrix
# =============================================================================

M0_PTS = (
    (2, 0, 0), (-2, 0, 0), (0, 2, 0), (0, -2, 0),
    (1, 1, 0), (1, -1, 0), (-1, 1, 0), (-1, -1, 0),
)
MP1_PTS = ((1, 0, 1), (-1, 0, 1), (0, 1, 1), (0, -1, 1))
A0_PTS = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0))
M0_IDX = {v: i for i, v in enumerate(M0_PTS)}
MP1_IDX = {v: i for i, v in enumerate(MP1_PTS)}
A0_IDX = {v: i for i, v in enumerate(A0_PTS)}
OUT0_PTS = tuple(
    v for v in product(range(-3, 4), repeat=3) if l1_dist(v) == 3 and v[2] == 0
)
B3_ALL_PTS = tuple(v for v in product(range(-3, 4), repeat=3) if l1_dist(v) <= 3)


def make_b3_evaluator(ab, del_edges=(), contract_edges=(), rem_sites=(), wired=True):
    """Exact integer Ising evaluator on B_3(0) with origin (0,0,0) deleted.

    ab = ((a0, b0), (a1, b1), (a2, b2)) with positive ints a_k / b_k = exp(2 K_k).
    Each edge weight is a_k if spins agree and b_k if spins disagree.
    External vertices at l1-distance 4 are pinned + (bit 0) when wired=True,
    or omitted when wired=False.
    Contracted edges with one endpoint at distance 3 and one at distance 4
    pin the distance-3 endpoint to + when wired=True.
    Supports fields on A0_PTS, M0_PTS, (0,0,+-1), and (-1,0,+-1).
    """
    de = {canon_edge(u, v) for u, v in del_edges}
    ce = {canon_edge(u, v) for u, v in contract_edges}
    rem = set(rem_sites)
    require((0, 0, 0) not in rem, "origin is implicitly deleted")
    for u, v in de | ce:
        require(l1_dist(u, v) == 1, "edge must be nearest-neighbor")
    rem_m0_mask = sum((1 << i) for i, pt in enumerate(M0_PTS) if pt in rem)
    sym_z = (
        all(pt[2] == 0 for e in de | ce for pt in e)
        and all(pt[2] == 0 for pt in rem)
    )
    az, bz = ab[2]
    half_cache = {}
    out1_struct_cache = {}

    def site_weight(v, gs, arm_z=None, f_up=1, f_dn=1):
        if v in rem:
            return 1
        forced = None
        up = 1
        dn = 1
        dv = l1_dist(v)
        for ax in range(3):
            a, b = ab[ax]
            for d in (-1, 1):
                u = (
                    v[0] + (d if ax == 0 else 0),
                    v[1] + (d if ax == 1 else 0),
                    v[2] + (d if ax == 2 else 0),
                )
                if u == (0, 0, 0) and dv == 1:
                    continue
                if u in rem:
                    continue
                ek = canon_edge(v, u)
                if ek in de:
                    continue
                if l1_dist(u) == 4:
                    if wired:
                        if ek in ce:
                            if forced is not None and forced != 0:
                                return 0
                            forced = 0
                        else:
                            up *= a
                            dn *= b
                    continue
                su = gs(u)
                if ek in ce:
                    if forced is not None and forced != su:
                        return 0
                    forced = su
                else:
                    if su == 0:
                        up *= a
                        dn *= b
                    else:
                        up *= b
                        dn *= a
        if v == arm_z:
            if forced == 0:
                return up * f_up
            if forced == 1:
                return dn * f_dn
            return up * f_up + dn * f_dn
        if forced == 0:
            return up
        if forced == 1:
            return dn
        return up + dn

    def get_out1_rows(sign_z):
        if sign_z in out1_struct_cache:
            return out1_struct_cache[sign_z]
        out1 = (
            (2, 0, sign_z), (-2, 0, sign_z), (0, 2, sign_z), (0, -2, sign_z),
            (1, 1, sign_z), (1, -1, sign_z), (-1, 1, sign_z), (-1, -1, sign_z),
        )
        rows = []
        for ov in out1:
            m0_ids = []
            mp1_ids = []
            for ax in range(3):
                for d in (-1, 1):
                    u = (
                        ov[0] + (d if ax == 0 else 0),
                        ov[1] + (d if ax == 1 else 0),
                        ov[2] + (d if ax == 2 else 0),
                    )
                    if u in M0_IDX:
                        m0_ids.append(M0_IDX[u])
                    elif u[2] == sign_z and (u[0], u[1], 1) in MP1_IDX:
                        mp1_ids.append(MP1_IDX[(u[0], u[1], 1)])
            m0_pos = {idx: k for k, idx in enumerate(m0_ids)}
            mp1_pos = {idx: k for k, idx in enumerate(mp1_ids)}
            tbl = {}
            for bm0 in range(1 << len(m0_ids)):
                for bm1 in range(1 << len(mp1_ids)):
                    def gs(u, bm0=bm0, bm1=bm1):
                        if u in M0_IDX:
                            return (bm0 >> m0_pos[M0_IDX[u]]) & 1
                        return (bm1 >> mp1_pos[MP1_IDX[(u[0], u[1], 1)]]) & 1
                    tbl[(bm0, bm1)] = site_weight(ov, gs)
            rows_bm0 = []
            for bm0 in range(1 << len(m0_ids)):
                r16 = [0] * 16
                for mp1 in range(16):
                    bm1 = 0
                    for k, idx in enumerate(mp1_ids):
                        if (mp1 >> idx) & 1:
                            bm1 |= (1 << k)
                    r16[mp1] = tbl[(bm0, bm1)]
                rows_bm0.append(r16)
            m0_map = []
            for m0 in range(256):
                bm0 = 0
                for k, idx in enumerate(m0_ids):
                    if (m0 >> idx) & 1:
                        bm0 |= (1 << k)
                m0_map.append(rows_bm0[bm0])
            rows.append(m0_map)
        out1_struct_cache[sign_z] = rows
        return rows

    def half_table(sign_z, f_up, f_dn, fm1_up, fm1_dn):
        key = (sign_z, f_up, f_dn, fm1_up, fm1_dn)
        if key in half_cache:
            return half_cache[key]
        if sym_z and sign_z == -1:
            res = half_table(1, f_up, f_dn, fm1_up, fm1_dn)
            half_cache[key] = res
            return res
        p2 = (0, 0, 2 * sign_z)
        arm_z = (0, 0, sign_z)
        out3 = (0, 0, 3 * sign_z)
        out2 = (
            (1, 0, 2 * sign_z), (-1, 0, 2 * sign_z),
            (0, 1, 2 * sign_z), (0, -1, 2 * sign_z),
        )
        mp1_pts = (
            (1, 0, sign_z), (-1, 0, sign_z),
            (0, 1, sign_z), (0, -1, sign_z),
        )
        w_mp1 = [0] * 16
        mp2_vals = (0,) if p2 in rem else (0, 1)
        rem_mp1_mask = sum((1 << i) for i, pt in enumerate(mp1_pts) if pt in rem)
        for mp1 in range(16):
            if mp1 & rem_mp1_mask:
                continue
            tot = 0
            for s2 in mp2_vals:
                def gs(u, s2=s2, mp1=mp1):
                    if u == p2:
                        return s2
                    return (mp1 >> MP1_IDX[(u[0], u[1], 1)]) & 1
                val = (
                    site_weight(out3, gs)
                    * site_weight(arm_z, gs, arm_z, f_up, f_dn)
                )
                for ov in out2:
                    val *= site_weight(ov, gs)
                tot += val
            w_mp1[mp1] = tot * (fm1_dn if ((mp1 >> 1) & 1) else fm1_up)

        out1_rows = get_out1_rows(sign_z)
        out = [None] * 256
        for m0 in range(256):
            if m0 & rem_m0_mask:
                continue
            arr = w_mp1[:]
            for m0_map in out1_rows:
                r16 = m0_map[m0]
                for i in range(16):
                    arr[i] *= r16[i]
            for i in range(4):
                u = A0_PTS[i]
                v = mp1_pts[i]
                bit = 1 << i
                ek = canon_edge(u, v)
                if u in rem:
                    for base in range(0, 16, bit << 1):
                        for j in range(base, base + bit):
                            arr[j] = arr[j] + arr[j | bit]
                            arr[j | bit] = 0
                elif v in rem or ek in de:
                    for base in range(0, 16, bit << 1):
                        for j in range(base, base + bit):
                            s = arr[j] + arr[j | bit]
                            arr[j] = s
                            arr[j | bit] = s
                elif ek in ce:
                    pass
                else:
                    for base in range(0, 16, bit << 1):
                        for j in range(base, base + bit):
                            vp, vm = arr[j], arr[j | bit]
                            arr[j] = az * vp + bz * vm
                            arr[j | bit] = bz * vp + az * vm
            out[m0] = arr
        half_cache[key] = out
        return out

    w_a0m0 = [None] * 256
    for m0 in range(256):
        if m0 & rem_m0_mask:
            continue
        def gs0(u, m0=m0):
            return (m0 >> M0_IDX[u]) & 1
        wo = 1
        for ov in OUT0_PTS:
            wo *= site_weight(ov, gs0)
            if wo == 0:
                break
        if wo == 0:
            w_a0m0[m0] = [0] * 16
            continue
        ups = [1, 1, 1, 1]
        dns = [1, 1, 1, 1]
        for i, av in enumerate(A0_PTS):
            if av in rem:
                ups[i] = 1
                dns[i] = 0
                continue
            up = 1
            dn = 1
            forced = None
            for ax in (0, 1):
                a, b = ab[ax]
                for d in (-1, 1):
                    u = (
                        av[0] + (d if ax == 0 else 0),
                        av[1] + (d if ax == 1 else 0),
                        0,
                    )
                    if u == (0, 0, 0) or u in rem:
                        continue
                    ek = canon_edge(av, u)
                    if ek in de:
                        continue
                    su = (m0 >> M0_IDX[u]) & 1
                    if ek in ce:
                        if forced is not None and forced != su:
                            forced = -1
                        else:
                            forced = su
                    else:
                        if su == 0:
                            up *= a
                            dn *= b
                        else:
                            up *= b
                            dn *= a
            if forced == -1:
                ups[i] = 0
                dns[i] = 0
            elif forced == 0:
                ups[i] = up
                dns[i] = 0
            elif forced == 1:
                ups[i] = 0
                dns[i] = dn
            else:
                ups[i] = up
                dns[i] = dn
        arr = [wo] * 16
        for i in range(4):
            bit = 1 << i
            ui, di = ups[i], dns[i]
            for j in range(16):
                arr[j] *= di if (j & bit) else ui
        w_a0m0[m0] = arr

    def evaluate(fp, fm, m0_weights, a0_weights):
        hp = half_table(1, fp[0], fp[1], fp[2], fp[3])
        hm = half_table(-1, fm[0], fm[1], fm[2], fm[3])
        tot = 0
        for m0 in range(256):
            if m0 & rem_m0_mask:
                continue
            mw = m0_weights[m0]
            if mw == 0:
                continue
            rb = w_a0m0[m0]
            rp = hp[m0]
            rm = hm[m0]
            s = 0
            for j in range(16):
                s += rb[j] * rp[j] * rm[j] * a0_weights[j]
            tot += mw * s
        return tot

    return evaluate


# Exact 4x4x7 free-BC Ising transfer matrix (bit-rotated map propagation)
M16 = 1 << 16


def slot4(x, y):
    return x * 4 + y


def in_layer_4x4(ab0, ab1, rem_slots=(), del_edges=(), contract_edges=()):
    rem = set(rem_slots)
    de = {canon_edge(u, v) for u, v in del_edges}
    ce = {canon_edge(u, v) for u, v in contract_edges}
    a0, b0 = ab0
    a1, b1 = ab1
    # Fast exact construction: build 4-bit row weights (16 ints each), expand via tensor product,
    # then multiply inter-row x-bonds via C-level map/slice.
    row_w = []
    for x in range(4):
        rw = [1] * 16
        for y in range(4):
            u = slot4(x, y)
            if u in rem:
                for m in range(16):
                    if (m >> y) & 1:
                        rw[m] = 0
            if y < 3:
                v = slot4(x, y + 1)
                if u not in rem and v not in rem and (u, v) not in de:
                    is_c = (u, v) in ce
                    for m in range(16):
                        same = ((m >> y) & 1) == ((m >> (y + 1)) & 1)
                        if is_c:
                            if not same:
                                rw[m] = 0
                        else:
                            rw[m] *= a1 if same else b1
        row_w.append(rw)
    # Pair (row0, row1) -> 256, then pair (row2, row3) -> 256
    def merge_rows(rx, w_lo, w_hi, n_lo, n_hi):
        # Multiply w_lo[i] * w_hi[j] * x-bonds between row rx and row rx+1 (4 bits).
        # For each pair of 4-bit slices (i & 15) and (j & 15), compute 16x16 x-bond factor.
        xb = [[1] * 16 for _ in range(16)]
        for y in range(4):
            u = slot4(rx, y)
            v = slot4(rx + 1, y)
            if u in rem or v in rem or (u, v) in de:
                continue
            is_c = (u, v) in ce
            for p in range(16):
                bp = (p >> y) & 1
                row_p = xb[p]
                for q in range(16):
                    same = bp == ((q >> y) & 1)
                    if is_c:
                        if not same:
                            row_p[q] = 0
                    else:
                        row_p[q] *= a0 if same else b0
        out = [0] * (n_lo * n_hi)
        shift = n_lo
        for j in range(n_hi):
            wj = w_hi[j]
            if wj == 0:
                continue
            base = j * shift
            q4 = j & 15
            for i in range(n_lo):
                out[base + i] = w_lo[i] * wj * xb[i >> (shift.bit_length() - 5)][q4]
        return out

    r01 = merge_rows(0, row_w[0], row_w[1], 16, 16)
    r23 = merge_rows(2, row_w[2], row_w[3], 16, 16)
    # Precompute 16x16 bond table between row 1 (top 4 bits of r01) and row 2 (bottom 4 bits of r23)
    xb12 = [[1] * 16 for _ in range(16)]
    for y in range(4):
        u = slot4(1, y)
        v = slot4(2, y)
        if u in rem or v in rem or (u, v) in de:
            continue
        is_c = (u, v) in ce
        for p in range(16):
            bp = (p >> y) & 1
            for q in range(16):
                same = bp == ((q >> y) & 1)
                if is_c:
                    if not same:
                        xb12[p][q] = 0
                else:
                    xb12[p][q] *= a0 if same else b0
    # Expand each 256-entry r01 scaled by xb12[p][q] for q in 0..15 (16 templates of length 256)
    tmpl = []
    for q in range(16):
        tq = []
        for p in range(16):
            f = xb12[p][q]
            seg = r01[p * 16:(p + 1) * 16]
            tq.extend(list(map(mul, seg, repeat(f))))
        tmpl.append(tq)
    w = []
    for j in range(256):
        wj = r23[j]
        if wj == 0:
            w.extend([0] * 256)
        else:
            w.extend(list(map(mul, tmpl[j & 15], repeat(wj))))
    return w


def propagate_z_rot(vec, az, bz, skip_slots=(), n_bits=16):
    """Exact 1D z-bond sweep across n_bits slots via C-level slice+map bit rotation."""
    res = vec
    sk = set(skip_slots)
    for s in range(n_bits):
        p = res[0::2]
        q = res[1::2]
        if s in sk:
            t = list(map(add, p, q))
            res = t + t
        else:
            np_ = list(map(add, map(mul, p, repeat(az)), map(mul, q, repeat(bz))))
            nq_ = list(map(add, map(mul, p, repeat(bz)), map(mul, q, repeat(az))))
            res = np_ + nq_
    return res


def propagate_z_ref(vec, az, bz, skip_slots=(), n_bits=16):
    """Independent reference implementation of the z-bond sweep (no bit rotation)."""
    res = vec[:]
    sk = set(skip_slots)
    M = 1 << n_bits
    for s in range(n_bits):
        bit = 1 << s
        if s in sk:
            for base in range(0, M, bit << 1):
                for i in range(base, base + bit):
                    t = res[i] + res[i | bit]
                    res[i] = t
                    res[i | bit] = t
        else:
            for base in range(0, M, bit << 1):
                for i in range(base, base + bit):
                    p = res[i]
                    q = res[i | bit]
                    res[i] = az * p + bz * q
                    res[i | bit] = bz * p + az * q
    return res


def free_4x4x7_corr_table(ab_lo, include_free=False):
    """Compute exact free-BC <s_O s_W> lower bounds on 4x4x7 for primary g0,
    using only 4 propagate_z_rot sweeps (H1, H2, HY, HY_zp), plus fast exact
    free-BC B_3 lower bounds for auxiliary single-site-deleted correlations gv.
    Both 4x4x7 and B_3 are subgraphs of T_L^3 (L >= 8), so GKS gives valid
    lower bounds on every correlation.
    """
    ab0, ab1, (az, bz) = ab_lo
    wf = in_layer_4x4(ab0, ab1)
    H1 = list(map(mul, propagate_z_rot(wf, az, bz), wf))
    H2 = list(map(mul, propagate_z_rot(H1, az, bz), wf))

    sY = slot4(1, 2)
    sO = slot4(1, 1)
    sW = slot4(2, 2)
    sX = slot4(2, 1)
    sZ = slot4(0, 1)
    sZP = slot4(0, 2)

    sgn_ow = [
        1 if (((m >> sO) & 1) == ((m >> sW) & 1)) else -1
        for m in range(M16)
    ]

    def corr(H, rem, de, ce):
        w3 = in_layer_4x4(ab0, ab1, rem, de, ce)
        ww = list(map(mul, w3, map(mul, H, H)))
        Z = sum(ww)
        require(Z > 0, "zero partition function in 4x4x7")
        S = sum(map(mul, ww, sgn_ow))
        require(S >= 0, "negative correlation in 4x4x7")
        return Fraction(S, Z)

    b3_f_cache = {}
    m1 = [1] * 256
    a1_arr = [1] * 16
    s_ow_b3 = [1 if ((j & 1) == ((j >> 3) & 1)) else -1 for j in range(16)]

    def b3_free_g(de_b3, ce_b3, rem_b3):
        key = (
            tuple(sorted(canon_edge(u, v) for u, v in de_b3)),
            tuple(sorted(canon_edge(u, v) for u, v in ce_b3)),
            tuple(sorted(rem_b3)),
        )
        if key not in b3_f_cache:
            ev = make_b3_evaluator(ab_lo, del_edges=key[0], contract_edges=key[1], rem_sites=key[2], wired=False)
            b3_f_cache[key] = Fraction(
                ev((1, 1, 1, 1), (1, 1, 1, 1), m1, s_ow_b3),
                ev((1, 1, 1, 1), (1, 1, 1, 1), m1, a1_arr),
            )
        return b3_f_cache[key]

    O_b, X_b, Z_b, ZP_b = (0, -1, 0), (1, -1, 0), (-1, -1, 0), (-1, 0, 0)
    out = {}
    HY = propagate_z_rot(H2, az, bz, (sY,))
    HY_zp = propagate_z_rot(H2, az, bz, (sY, sZP))

    modes = ("free", "0", "1") if include_free else ("0", "1")
    for e2m in modes:
        de = ((sO, sZ),) if e2m == "0" else ()
        ce = ((sO, sZ),) if e2m == "1" else ()
        de_b = ((O_b, Z_b),) if e2m == "0" else ()
        ce_b = ((O_b, Z_b),) if e2m == "1" else ()
        g0 = corr(HY, (sY,), de, ce)
        gv_z = b3_free_g(de_b, ce_b, ((0, 0, 1),))
        gv = {
            (-1, 0, 0): corr(HY_zp, (sY, sZP), de, ce),
            (0, 1, 0): b3_free_g(de_b, ce_b, ((0, 1, 0),)),
            (0, 0, 1): gv_z,
            (0, 0, -1): gv_z,
        }
        out[("1pin", e2m)] = (g0, gv)

    # 2-pin: P = {Y, ZP}; (0,0) and (0,1) use 4x4x7 g0 + B_3 gv;
    # (1,0) and (1,1) have (O, X) contracted so O=X is adjacent to W (edge (X, W) along axis j),
    # giving immediate 1-edge GKS bound g >= tanh(K_j^lo) = (a1-b1)/(a1+b1) and gv >= 0.
    tj_lo = Fraction(ab1[0] - ab1[1], ab1[0] + ab1[1])
    for e2m in ("0", "1"):
        de = ((sO, sX), (sO, sZ)) if e2m == "0" else ((sO, sX),)
        ce = () if e2m == "0" else ((sO, sZ),)
        de_b = ((O_b, X_b), (O_b, Z_b)) if e2m == "0" else ((O_b, X_b),)
        ce_b = () if e2m == "0" else ((O_b, Z_b),)
        g0 = corr(HY_zp, (sY, sZP), de, ce)
        gv_zY = b3_free_g(de_b, ce_b, (ZP_b, (0, 0, 1)))
        gv_zZP = b3_free_g(de_b, ce_b, (ZP_b, (-1, 0, 1)))
        gv = {
            (0, 1, 0): b3_free_g(de_b, ce_b, (ZP_b, (0, 1, 0))),
            (0, 0, 1): gv_zY,
            (0, 0, -1): gv_zY,
            (-2, 0, 0): g0,  # outside 4x4x7 -> already deleted
            (-1, 1, 0): b3_free_g(de_b, ce_b, (ZP_b, (-1, 1, 0))),
            (-1, 0, 1): gv_zZP,
            (-1, 0, -1): gv_zZP,
        }
        if e2m != "1":
            gv[(-1, -1, 0)] = b3_free_g(de_b, ce_b, (ZP_b, (-1, -1, 0)))
        out[("2pin", "0", e2m)] = (g0, gv)
    for e2m in ("0", "1"):
        out[("2pin", "1", e2m)] = (tj_lo, None)
    return out


class ExactFKCertifier:
    """Cached exact rational evaluator for Theorem 2 bounds."""

    def __init__(self):
        self.av_cache = {}
        self.b3_cache = {}
        self.tm_cache = {}

    def get_tm(self, ab_lo, include_free=False):
        key = (ab_lo, include_free)
        if key in self.tm_cache:
            return self.tm_cache[key]
        if not include_free and (ab_lo, True) in self.tm_cache:
            return self.tm_cache[(ab_lo, True)]
        self.tm_cache[key] = free_4x4x7_corr_table(ab_lo, include_free=include_free)
        return self.tm_cache[key]

    def get_av_sq(self, ab_hi, omit_arm, contract_edges, extra_rem):
        # Canonicalize by z -> -z reflection symmetry when possible
        rem = tuple(sorted(set((omit_arm,)) | set(extra_rem)))
        ce = tuple(sorted(canon_edge(u, v) for u, v in contract_edges))
        key1 = (ab_hi, rem, ce)
        if key1 in self.av_cache:
            return self.av_cache[key1]
        def flip_z(p):
            return (p[0], p[1], -p[2])
        rem_f = tuple(sorted(flip_z(p) for p in rem))
        ce_f = tuple(sorted(canon_edge(flip_z(u), flip_z(v)) for u, v in ce))
        key2 = (ab_hi, rem_f, ce_f)
        if key2 in self.av_cache:
            return self.av_cache[key2]

        ev = make_b3_evaluator(ab_hi, contract_edges=ce, rem_sites=rem, wired=True)
        m1 = [1] * 256
        a1 = [1] * 16
        Z = ev((1, 1, 1, 1), (1, 1, 1, 1), m1, a1)
        aw_p = [1] * 16
        aw_m = [1] * 16
        prod_ab = 1
        rem_s = set(rem)
        for i, av in enumerate(A0_PTS):
            if av in rem_s:
                continue
            a, b = ab_hi[0 if av[0] != 0 else 1]
            prod_ab *= a * b
            for j in range(16):
                aw_p[j] *= b if ((j >> i) & 1) else a
                aw_m[j] *= a if ((j >> i) & 1) else b
        az, bz = ab_hi[2]
        fp_p = (1, 1, 1, 1) if (0, 0, 1) in rem_s else (az, bz, 1, 1)
        fp_m = (1, 1, 1, 1) if (0, 0, 1) in rem_s else (bz, az, 1, 1)
        fm_p = (1, 1, 1, 1) if (0, 0, -1) in rem_s else (az, bz, 1, 1)
        fm_m = (1, 1, 1, 1) if (0, 0, -1) in rem_s else (bz, az, 1, 1)
        if (0, 0, 1) not in rem_s:
            prod_ab *= az * bz
        if (0, 0, -1) not in rem_s:
            prod_ab *= az * bz
        Sp = ev(fp_p, fm_p, m1, aw_p)
        Sm = ev(fp_m, fm_m, m1, aw_m)
        val = Fraction((Sp + Sm) * (Sp + Sm), 4 * Z * Z * prod_ab)
        self.av_cache[key1] = val
        return val

    def eval_R(self, ab_lo, ab_hi, e1_mode, e2_mode, e4_mode, g0, gv_dict, m0, use_pair_corr=True):
        """Exact rational lower bound on R_{e3, f | e1, e2, e4} across the box
        [ab_lo, ab_hi], using the concave quadratic test at g = g0 and g = 1.
        """
        require(len(ab_lo) == 3 and len(ab_hi) == 3, "ab_lo and ab_hi must have length 3")
        for ax in range(3):
            alo, blo = ab_lo[ax]
            ahi, bhi = ab_hi[ax]
            require(
                isinstance(alo, int) and isinstance(blo, int) and alo > blo > 0,
                "ab_lo entries must be positive ints with a > b",
            )
            require(
                isinstance(ahi, int) and isinstance(bhi, int) and ahi > bhi > 0,
                "ab_hi entries must be positive ints with a > b",
            )
            require(alo * bhi <= ahi * blo, "ab_lo must be <= ab_hi")
        require(isinstance(g0, Fraction) and g0 >= 0, "g0 must be nonnegative Fraction")
        require(isinstance(m0, Fraction), "m0 must be Fraction")
        Y = (0, 0, 0)
        O = (0, -1, 0)
        W = (1, 0, 0)
        X = (1, -1, 0)
        Z_pt = (-1, -1, 0)
        ZP = (-1, 0, 0)
        de = []
        ce = []
        if e1_mode == "0":
            de.append((O, X))
        elif e1_mode == "1":
            ce.append((O, X))
        if e2_mode == "0":
            de.append((O, Z_pt))
        elif e2_mode == "1":
            ce.append((O, Z_pt))
        if e4_mode == "0":
            de.append((Y, ZP))
        rem = (ZP,) if e4_mode == "1" else ()

        fields = [(W, "A0", ab_lo[0])]
        if e2_mode == "1" and e4_mode == "1":
            a1, b1 = ab_hi[1]
            fields.append((O, "A0", (a1 * a1, b1 * b1)))
        else:
            fields.append((O, "A0", ab_hi[1]))
        if e4_mode == "free":
            fields.append((ZP, "A0", ab_hi[0]))
        fields.append(((0, 1, 0), "A0", ab_hi[1]))
        fields.append(((0, 0, 1), "zp", ab_hi[2]))
        fields.append(((0, 0, -1), "zm", ab_hi[2]))
        if e4_mode == "1":
            fields.append(((-2, 0, 0), "M0", ab_hi[0]))
            fields.append(((-1, 1, 0), "M0", ab_hi[1]))
            if e2_mode != "1":
                fields.append(((-1, -1, 0), "M0", ab_hi[1]))
            fields.append(((-1, 0, 1), "mp1_p", ab_hi[2]))
            fields.append(((-1, 0, -1), "mp1_m", ab_hi[2]))

        b3_key = (ab_hi, e1_mode, e2_mode, e4_mode)
        if b3_key not in self.b3_cache:
            self.b3_cache[b3_key] = make_b3_evaluator(
                ab_hi, del_edges=de, contract_edges=ce, rem_sites=rem, wired=True
            )
        ev = self.b3_cache[b3_key]
        m1 = [1] * 256
        a1_arr = [1] * 16
        Zu = ev((1, 1, 1, 1), (1, 1, 1, 1), m1, a1_arr)
        nF = len(fields)
        m0_p = [1] * 256
        m0_m = [1] * 256
        a0_p = [1] * 16
        a0_m = [1] * 16
        fp_p = [1, 1, 1, 1]
        fp_m = [1, 1, 1, 1]
        fm_p = [1, 1, 1, 1]
        fm_m = [1, 1, 1, 1]
        denom_J = 1
        prod_ab = 1
        for coord, lt, (a, b) in fields:
            denom_J *= (a + b)
            prod_ab *= a * b
            if lt == "A0":
                i = A0_IDX[coord]
                for j in range(16):
                    a0_p[j] *= b if ((j >> i) & 1) else a
                    a0_m[j] *= a if ((j >> i) & 1) else b
            elif lt == "M0":
                i = M0_IDX[coord]
                for m in range(256):
                    m0_p[m] *= b if ((m >> i) & 1) else a
                    m0_m[m] *= a if ((m >> i) & 1) else b
            elif lt == "zp":
                fp_p[0] *= a; fp_p[1] *= b; fp_m[0] *= b; fp_m[1] *= a
            elif lt == "zm":
                fm_p[0] *= a; fm_p[1] *= b; fm_m[0] *= b; fm_m[1] *= a
            elif lt == "mp1_p":
                fp_p[2] *= a; fp_p[3] *= b; fp_m[2] *= b; fp_m[3] *= a
            elif lt == "mp1_m":
                fm_p[2] *= a; fm_p[3] *= b; fm_m[2] *= b; fm_m[3] *= a
        Sp = ev(tuple(fp_p), tuple(fm_p), m0_p, a0_p)
        Sm = ev(tuple(fp_m), tuple(fm_m), m0_m, a0_m)
        x0_p = [(-a0_p[j] if (j & 1) else a0_p[j]) for j in range(16)]
        x0_m = [(-a0_m[j] if (j & 1) else a0_m[j]) for j in range(16)]
        Xp = ev(tuple(fp_p), tuple(fm_p), m0_p, x0_p)
        Xm = ev(tuple(fp_m), tuple(fm_m), m0_m, x0_m)
        scale = Fraction(1 << nF, 2 * Zu * denom_J)
        A_n = (Sp + Sm) * scale
        X_n = (Xp - Xm) * scale
        J_sq = Fraction(denom_J * denom_J, (1 << (2 * nF)) * prod_ab)

        def spin_w(coord, lt):
            mw = m1
            aw = a1_arr
            fp = (1, 1, 1, 1)
            fm = (1, 1, 1, 1)
            if lt == "A0":
                i = A0_IDX[coord]
                aw = [-1 if ((j >> i) & 1) else 1 for j in range(16)]
            elif lt == "M0":
                i = M0_IDX[coord]
                mw = [-1 if ((m >> i) & 1) else 1 for m in range(256)]
            elif lt == "zp":
                fp = (1, -1, 1, 1)
            elif lt == "zm":
                fm = (1, -1, 1, 1)
            elif lt == "mp1_p":
                fp = (1, 1, 1, -1)
            elif lt == "mp1_m":
                fm = (1, 1, 1, -1)
            return fp, fm, mw, aw

        def pair_U(c1, lt1, c2, lt2):
            fp1, fm1, m_1, a_1 = spin_w(c1, lt1)
            fp2, fm2, m_2, a_2 = spin_w(c2, lt2)
            fp = tuple(fp1[k] * fp2[k] for k in range(4))
            fm = tuple(fm1[k] * fm2[k] for k in range(4))
            mw = m_1 if m_2 is m1 else (m_2 if m_1 is m1 else list(map(mul, m_1, m_2)))
            aw = a_1 if a_2 is a1_arr else (a_2 if a_1 is a1_arr else list(map(mul, a_1, a_2)))
            return Fraction(ev(fp, fm, mw, aw), Zu)

        def t_of(pair):
            return Fraction(pair[0] - pair[1], pair[0] + pair[1])

        tW = t_of(ab_lo[0])
        tO = t_of(fields[1][2])
        Kd = Fraction(ab_lo[0][0] + ab_lo[0][1], ab_lo[0][0] - ab_lo[0][1])
        require(0 <= m0 <= 1 and Kd >= 3, "m0 in [0,1] and Kd >= 3 (r_lo <= 2)")
        cc = Kd + (Kd - 1) * m0 / 2
        ll = (Kd - 1) / 2 - m0
        require(cc > 0 and ll >= 0, "positive weights required in B0")
        den = (1 + m0) * (Kd - m0)
        B0 = cc * A_n + ll * X_n
        U_ow = pair_U(O, "A0", W, "A0")
        require(U_ow >= g0, "upper moment must dominate lower moment")
        w_ow = (cc * tW + ll) * tO
        bonus = Fraction(0, 1)
        corr0 = w_ow * U_ow
        slope = w_ow
        pair_cache = {}
        P_set = (Y, ZP) if e4_mode == "1" else (Y,)
        for coord, lt, abv in fields[2:]:
            if gv_dict is None:
                continue
            ckey = (coord[0], coord[1], abs(coord[2]))
            if ckey not in pair_cache:
                Uov = pair_U(O, "A0", coord, lt)
                Uwv = pair_U(W, "A0", coord, lt)
                rem_v = [
                    (p[0] - coord[0], p[1] - coord[1], p[2] - coord[2])
                    for p in P_set if l1_dist(p, coord) <= 3
                ]
                ce_v = []
                for p, q in ce:
                    ps = (p[0] - coord[0], p[1] - coord[1], p[2] - coord[2])
                    qs = (q[0] - coord[0], q[1] - coord[1], q[2] - coord[2])
                    if min(l1_dist(ps), l1_dist(qs)) <= 3:
                        ce_v.append((ps, qs))
                omits = [r for r in rem_v if l1_dist(r) == 1]
                require(len(omits) == 1, "each aux site has exactly 1 neighbor in P")
                omit = omits[0]
                extra = [r for r in rem_v if r != omit]
                Av_sq = self.get_av_sq(ab_hi, omit, ce_v, extra)
                pair_cache[ckey] = (Uov, Uwv, Av_sq)
            Uov, Uwv, Av_sq = pair_cache[ckey]
            dv = gv_dict[coord] / Av_sq
            sh2 = Fraction((abv[0] - abv[1]) * (abv[0] - abv[1]), 4 * abv[0] * abv[1])
            bonus += sh2 * dv
            if use_pair_corr:
                require(Uov > 0 and Uwv > 0, "upper pair moments must be positive")
                tv = t_of(abv)
                w_ov = (cc + ll * tW) * tO * tv
                w_wv = (cc * tW + ll) * tv
                kap = min(w_ov / Uwv, w_wv / Uov)
                corr0 += kap * (Uov * Uwv + dv)
                slope += kap

        def r_at(g):
            Bg = B0 - corr0 + slope * g
            require(Bg > 0, "affine majorant must stay positive")
            return (g + bonus) * den / (J_sq * Bg * Bg)

        r_lo_end = r_at(g0)
        r_hi_end = r_at(Fraction(1, 1))
        return min(r_lo_end, r_hi_end), r_lo_end, r_hi_end

    def eval_tile_2stage(self, r_lo, r_hi, m0, use_pair_corr=True):
        """Evaluate ALL 6 required slices (2 Stage-0 + 4 Stage-1) on [r_lo, r_hi]."""
        ab_lo = tuple((r.numerator, r.denominator) for r in r_lo)
        ab_hi = tuple((r.numerator, r.denominator) for r in r_hi)
        tm = self.get_tm(ab_lo)

        g0_0, gv_0 = tm[("1pin", "0")]
        g0_1, gv_1 = tm[("1pin", "1")]
        rd0, _, _ = self.eval_R(ab_lo, ab_hi, "free", "0", "free", g0_0, gv_0, m0, use_pair_corr)
        rd1, _, _ = self.eval_R(ab_lo, ab_hi, "free", "1", "free", g0_1, gv_1, m0, use_pair_corr)
        a0 = min(rd0, rd1)

        s1_vals = {}
        for e1m in ("0", "1"):
            for e2m in ("0", "1"):
                g0_s, gv_s = tm[("2pin", e1m, e2m)]
                rs, _, _ = self.eval_R(ab_lo, ab_hi, e1m, e2m, "1", g0_s, gv_s, m0, use_pair_corr)
                s1_vals[(e1m, e2m)] = rs
        b0 = min(s1_vals.values())

        p_lo = 1 - Fraction(1, 1) / r_lo[0]
        p_hi = 1 - Fraction(1, 1) / r_hi[0]
        rho = p_hi * (1 - p_lo) / (2 - p_lo)
        require(a0 - 2 * rho * b0 > 0, "stage-0 residual coefficient must be positive")
        c_tot = 2 * a0 + 2 * (1 - 2 * rho) * b0
        return c_tot, a0, b0, rho, (rd0, rd1), s1_vals


def c_fk_global(r_lo, r_hi):
    """Exact single-line global closed-form lower bound on D_j / D_i for all
    increasing q=2 FK functions on T_L^3 (L >= 4) with K_e in [K_lo, K_hi].
    Axis order is (i, j, k) = (0, 1, 2), r = exp(2K) > 1.
    """
    for ax in range(3):
        require(
            isinstance(r_lo[ax], Fraction) and isinstance(r_hi[ax], Fraction),
            "c_fk_global requires Fraction inputs",
        )
        require(r_lo[ax] > 1 and r_lo[ax] <= r_hi[ax], "invalid global FK box")
    t1l = (r_lo[0] - 1) / (r_lo[0] + 1)
    t2l = (r_lo[1] - 1) / (r_lo[1] + 1)
    # P = r_lo[0] * r_hi[0] * r_hi[1]^2 * r_hi[2]^2 = exp(2 * (K1_lo + K1_hi + 2 K2_hi + 2 K3_hi))
    P = r_lo[0] * r_hi[0] * (r_hi[1] * r_hi[1]) * (r_hi[2] * r_hi[2])
    ch_sq = (P + 1) * (P + 1) / (4 * P)
    # m_* = tanh(K1_lo + K1_hi + 2 K2_hi + 2 K3_hi) = (P - 1) / (P + 1)
    m_star = (P - 1) / (P + 1)
    Kd = (r_lo[0] + 1) / (r_lo[0] - 1)
    m_peak = (Kd - 1) / 2
    m_eff = min(m_star, m_peak)
    M_den = (1 + m_eff) * (Kd - m_eff)
    return (2 * t1l * t2l) / (M_den * ch_sq)


# =============================================================================
# Partition verification helper
# =============================================================================

def verify_exact_partition(tiles, box):
    """Verify `tiles` is a pairwise-disjoint (up to faces) exact cover of `box`
    by exact recursive volume check + pairwise interior disjointness."""
    (X0, X1), (Y0, Y1), (Z0, Z1) = box
    expected_vol = (X1 - X0) * (Y1 - Y0) * (Z1 - Z0)
    total_vol = Fraction(0, 1)
    for t in tiles:
        (x0, x1), (y0, y1), (z0, z1) = t
        require(X0 <= x0 < x1 <= X1, "tile x out of box")
        require(Y0 <= y0 < y1 <= Y1, "tile y out of box")
        require(Z0 <= z0 < z1 <= Z1, "tile z out of box")
        total_vol += (x1 - x0) * (y1 - y0) * (z1 - z0)
    require(total_vol == expected_vol, "tile volume mismatch")
    n = len(tiles)
    for i in range(n):
        (ax0, ax1), (ay0, ay1), (az0, az1) = tiles[i]
        for j in range(i + 1, n):
            (bx0, bx1), (by0, by1), (bz0, bz1) = tiles[j]
            overlap = (
                max(ax0, bx0) < min(ax1, bx1)
                and max(ay0, by0) < min(ay1, by1)
                and max(az0, bz0) < min(az1, bz1)
            )
            require(not overlap, f"overlapping tiles {i} and {j}")


# =============================================================================
# Part A: Exact finite-graph, algebraic, and combinatorial checks
# =============================================================================

def run_part_a():
    print("[Part A] Exact finite-graph, algebraic, and combinatorial checks")

    # A1: Two-copy disagreement-set derivative identity on a 5-vertex graph (exact Fraction)
    # Parameterize exp(K_e) = q_e > 1 rational (so weight = q_e if s_u==s_v else 1/q_e).
    n5 = 5
    edges5 = [
        (0, 1, Fraction(6, 5)), (1, 2, Fraction(5, 4)), (2, 3, Fraction(4, 3)),
        (3, 4, Fraction(7, 6)), (4, 0, Fraction(9, 8)), (0, 2, Fraction(11, 10)),
        (1, 3, Fraction(13, 10)),
    ]

    def z_and_m(verts, q_pow=1, a=None, b=None):
        vl = list(verts)
        k = len(vl)
        pos = {v: i for i, v in enumerate(vl)}
        sub_e = [(pos[u], pos[v], q ** q_pow) for u, v, q in edges5 if u in pos and v in pos]
        tot = Fraction(0, 1)
        for mask in range(1 << k):
            w = Fraction(1, 1)
            for i, j, q in sub_e:
                if ((mask >> i) & 1) == ((mask >> j) & 1):
                    w *= q
                else:
                    w /= q
            if a is not None:
                if ((mask >> pos[a]) & 1) != ((mask >> pos[b]) & 1):
                    w = -w
            tot += w
        return tot

    Z = z_and_m(range(n5), 1)
    # Check x=0, y=3, e=(1, 2)
    x, y, eu, ev = 0, 3, 1, 2
    num_xy = Fraction(0, 1)
    num_uv = Fraction(0, 1)
    num_xyuv = Fraction(0, 1)
    for mask in range(1 << n5):
        w = Fraction(1, 1)
        for u, v, q in edges5:
            w = w * q if (((mask >> u) & 1) == ((mask >> v) & 1)) else w / q
        sxy = 1 if (((mask >> x) & 1) == ((mask >> y) & 1)) else -1
        suv = 1 if (((mask >> eu) & 1) == ((mask >> ev) & 1)) else -1
        num_xy += w * sxy
        num_uv += w * suv
        num_xyuv += w * sxy * suv
    lhs_a1 = (Z * num_xyuv - num_xy * num_uv) / 4  # (Z^2 / 4) * Cov(s_x s_y, s_u s_v)
    rhs_a1 = Fraction(0, 1)
    for dmask in range(1 << n5):
        if not ((dmask >> x) & 1) or ((dmask >> y) & 1):
            continue
        D = [v for v in range(n5) if (dmask >> v) & 1]
        Dc = [v for v in range(n5) if not ((dmask >> v) & 1)]
        if ((dmask >> eu) & 1) and not ((dmask >> ev) & 1):
            rhs_a1 += z_and_m(D, 2, x, eu) * z_and_m(Dc, 2, y, ev)
        elif ((dmask >> ev) & 1) and not ((dmask >> eu) & 1):
            rhs_a1 += z_and_m(D, 2, x, ev) * z_and_m(Dc, 2, y, eu)
    require(lhs_a1 == rhs_a1, "two-copy disagreement-set identity mismatch")
    print("  A1 two-copy disagreement-set derivative identity (5-vertex exact): PASS")

    # A2: Single-source switching & Simon's inequality on a 6-vertex graph
    n6 = 6
    edges6 = [
        (0, 1, Fraction(5, 4)), (1, 2, Fraction(6, 5)), (2, 3, Fraction(4, 3)),
        (3, 4, Fraction(7, 5)), (4, 5, Fraction(3, 2)), (5, 0, Fraction(8, 7)),
        (0, 3, Fraction(9, 8)), (1, 4, Fraction(11, 10)), (2, 5, Fraction(10, 9)),
    ]
    def corr_set(verts, S):
        vl = list(verts)
        k = len(vl)
        pos = {v: i for i, v in enumerate(vl)}
        sub_e = [(pos[u], pos[v], q) for u, v, q in edges6 if u in pos and v in pos]
        Z6 = Fraction(0, 1)
        num = Fraction(0, 1)
        smask = 0
        for v in S:
            smask ^= (1 << pos[v])
        for mask in range(1 << k):
            w = Fraction(1, 1)
            for i, j, q in sub_e:
                w = w * q if (((mask >> i) & 1) == ((mask >> j) & 1)) else w / q
            Z6 += w
            if (mask & smask).bit_count() & 1:
                num -= w
            else:
                num += w
        return num / Z6, Z6

    all6 = list(range(n6))
    for A in ([1, 2, 3], [0, 1, 2], [1, 2, 3, 4, 5]):
        g_lhs, _ = corr_set(all6, [0] + A)
        g_rhs = Fraction(0, 1)
        for a in A:
            ga, _ = corr_set(all6, [0, a])
            gr, _ = corr_set(all6, [v for v in A if v != a])
            g_rhs += ga * gr
        require(g_lhs <= g_rhs, f"single-source switching failed for A={A}")
    # Simon's inequality: <s_0 s_3>_D <= <s_0 s_3>_{D\{2\}} + <s_0 s_2>_D <s_2 s_3>_D
    g03, Z6 = corr_set(all6, [0, 3])
    g03_p, Z5 = corr_set([0, 1, 3, 4, 5], [0, 3])
    g02, _ = corr_set(all6, [0, 2])
    g23, _ = corr_set(all6, [2, 3])
    require(g03 <= g03_p + g02 * g23, "Simon's inequality failed")
    # Also check M_D(0,3) <= 2 cosh(sum_{z~2} 2K) M_{D'}(0,3) + <s_2 s_3>_D M_D(0,2)
    nbr2_rs = [q for u, v, q in edges6 if u == 2 or v == 2]
    require(Z6 <= 2 * ch_sum_r(nbr2_rs) * Z5, "partition-function vertex bound failed")
    print("  A2 single-source switching & Simon's inequality (6-vertex exact): PASS")

    # A3: Case D lemma (with and without ghost g, including x=g, B=empty, C=empty)
    def eval_m(n, edges, verts, p, q):
        vl = list(verts)
        k = len(vl)
        pos = {v: i for i, v in enumerate(vl)}
        sub_e = [(pos[u], pos[v], r) for u, v, r in edges if u in pos and v in pos]
        tot = Fraction(0, 1)
        bp = 1 << pos[p]
        bq = 1 << pos[q]
        for mask in range(1 << k):
            w = Fraction(1, 1)
            for i, j, r in sub_e:
                w = w * r if (((mask >> i) & 1) == ((mask >> j) & 1)) else w / r
            if bool(mask & bp) != bool(mask & bq):
                w = -w
            tot += w
        return tot

    # 7 vertices (no ghost): 0=x, 1=u, 2=u', 3,4=B, 5,6=C; plus 7=g when has_g=True
    r2 = Fraction(4, 3)
    rB = [Fraction(6, 5), Fraction(5, 4)]
    rC = [Fraction(7, 6), Fraction(11, 10)]
    base_e = [
        (0, 3, Fraction(5, 4)), (0, 5, Fraction(6, 5)), (3, 4, Fraction(4, 3)),
        (5, 6, Fraction(7, 6)), (3, 6, Fraction(9, 8)), (4, 5, Fraction(10, 9)),
        (1, 2, r2),
    ]
    for B_on, C_on in ((True, True), (False, True), (True, False), (False, False)):
        e_cur = list(base_e)
        br = []
        cr = []
        if B_on:
            e_cur.extend([(1, 3, rB[0]), (1, 4, rB[1])])
            br = rB
        if C_on:
            e_cur.extend([(2, 5, rC[0]), (2, 6, rC[1])])
            cr = rC
        for rh in (Fraction(1, 1), Fraction(6, 5)):
            has_g = rh > 1
            nv = 8 if has_g else 7
            ee = list(e_cur) + ([(i, 7, rh) for i in range(7)] if has_g else [])
            vs = list(range(nv))
            v_nup = [v for v in vs if v != 2]
            v_nu = [v for v in vs if v != 1]
            a1, a2 = case_d_bounds(br, cr, r2, rh, has_g)
            # Test x = 0, and also x = 7 (ghost) when has_g.
            for xv in ([0, 7] if has_g else [0]):
                lhs = eval_m(nv, ee, vs, xv, 1)
                rhs = a1 * eval_m(nv, ee, v_nup, xv, 1) + a2 * eval_m(nv, ee, v_nu, xv, 2)
                require(lhs <= rhs, f"Case D failed B={B_on} C={C_on} rh={rh} x={xv}")
            # Test boundary x = u and x = u'
            lhs_u = eval_m(nv, ee, vs, 1, 1)
            rhs_u = 2 * ch_sum_r([r2] + cr + ([rh] if has_g else [])) * eval_m(nv, ee, v_nup, 1, 1)
            require(lhs_u <= rhs_u, "Case D x=u failed")
            lhs_up = eval_m(nv, ee, vs, 2, 1)
            rhs_up = 2 * sh_sum_r([r2] + br + ([rh] if has_g else [])) * eval_m(nv, ee, v_nu, 2, 2)
            require(lhs_up <= rhs_up, "Case D x=u' failed")
    print("  A3 Case D lemma (with/without ghost, x=g, empty B/C, x=u,u'): PASS")

    # A4: Torus-side 12-site disjointness & torus-size embedding checks
    def twelve_sites_distinct(L):
        def modL(p):
            return (p[0] % L, p[1] % L, p[2] % L)
        u = (0, 0, 0)
        v = (1, 0, 0)
        up = (0, 1, 0)
        vp = (1, 1, 0)
        B0 = [(-1, 0, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
        C0 = [(-1, 1, 0), (0, 2, 0), (0, 1, 1), (0, 1, -1)]
        pts = [modL(p) for p in [u, v, up, vp] + B0 + C0]
        return len(set(pts)) == 12

    require(twelve_sites_distinct(4), "T_4^3 must have 12 distinct sites")
    require(not twelve_sites_distinct(3), "T_3^3 should collide (negative control)")
    # Verify B_3(0) (63 sites) embeds injectively in T_L^3 for L = 7, 8 (and 4x4x7 embeds in L = 8)
    def b3_embeds(L):
        return len({(p[0] % L, p[1] % L, p[2] % L) for p in B3_ALL_PTS}) == len(B3_ALL_PTS)
    require(len(B3_ALL_PTS) == 63, "B_3 has 63 sites")
    require(b3_embeds(8) and not b3_embeds(6), "B_3 embedding check")
    require(
        len({(x % 8, y % 8, z % 8) for x in range(4) for y in range(4) for z in range(7)}) == 112,
        "4x4x7 embeds injectively in T_8^3",
    )
    require(
        len({(x % 6, y % 6, z % 6) for x in range(4) for y in range(4) for z in range(7)}) < 112,
        "4x4x7 collides on T_6^3",
    )
    # Full combinatorial routing-map injectivity check on T_4^3 around target (a, b) = ((0,0,0),(0,1,0))
    # Enumerate ALL oriented x-edges e=(u, v) on T_4^3, both s2 in {-1, +1}, and check which (D; u, v)
    # can produce a target (D_t; a, b) with a=(0,0,0) in D_t, b=(0,1,0) not in D_t.
    def m4(p):
        return (p[0] % 4, p[1] % 4, p[2] % 4)
    a_t = (0, 0, 0)
    b_t = (0, 1, 0)
    # Enumerate all candidate preimages (e_u, e_v, s2, flip_set_xor) landing on (a_t, b_t)
    # Side +1: p=(1,0,0), q=(1,1,0); Side -1: p=(3,0,0), q=(3,1,0)
    hits_by_side_and_state = {}
    for x0, y0, z0 in product(range(4), repeat=3):
        u = (x0, y0, z0)
        for s1 in (-1, 1):
            v = m4((x0 + s1, y0, z0))
            for s2 in (-1, 1):
                up = m4((x0, y0 + s2, z0))
                vp = m4((x0 + s1, y0 + s2, z0))
                # Possible outputs (tag, targ_a, targ_b, req_D_in_4, flip_vtx_or_None)
                # req_D_in_4 gives required bits of (u, v, up, vp) in D_source
                outs = [
                    ("A1", u, up, (1, 0, 0, 0), None),
                    ("B1", vp, v, (1, 0, 1, 1), None),
                    ("C1", u, up, (1, 0, 0, 1), vp),
                    ("C1p", vp, v, (1, 0, 0, 1), up),
                    ("C2a", vp, v, (1, 0, 0, 1), None),
                    ("C2b", u, up, (1, 0, 0, 1), None),
                    ("D1", u, up, (1, 0, 1, 0), up),
                    ("D2", up, u, (1, 0, 1, 0), u),
                    ("D1p", vp, v, (1, 0, 1, 0), vp),
                    ("D2p", v, vp, (1, 0, 1, 0), v),
                ]
                for tag, ta, tb, req, fl in outs:
                    if ta == a_t and tb == b_t:
                        sq = [u, v, up, vp]
                        # Compute state in D_t
                        dt = {sq[k]: (req[k] ^ (1 if sq[k] == fl else 0)) for k in range(4)}
                        require(dt[a_t] == 1 and dt[b_t] == 0, "target edge must cross D_t")
                        # Side is the other two vertices
                        other = sorted(set(sq) - {a_t, b_t})
                        side = 1 if other[0][0] == 1 else -1
                        p_s = (side % 4, 0, 0)
                        q_s = (side % 4, 1, 0)
                        st = (dt[p_s], dt[q_s])
                        key = (side, st)
                        # Check source (fl, u, v) is distinct within each key.
                        rec = (tag, u, v, fl)
                        hits_by_side_and_state.setdefault(key, []).append(rec)
    for side in (-1, 1):
        for st, expected_tags in (
            ((0, 0), {"A1", "C1", "D1", "D2"}),
            ((1, 1), {"B1", "C1p", "D1p", "D2p"}),
            ((0, 1), {"C2a", "C2b"}),
            ((1, 0), set()),
        ):
            recs = hits_by_side_and_state.get((side, st), [])
            tags = [r[0] for r in recs]
            require(len(tags) == len(expected_tags) and set(tags) == expected_tags,
                    f"routing tags mismatch side={side} st={st}: {tags}")
            # Also check source (fl, u, v, s2) uniquely identifies each (D, e, s2)
            # In particular all (u, v, fl) are distinct, so no double-counting of (D, e)
            src_de = [(r[3], r[1], r[2]) for r in recs]
            require(len(set(src_de)) == len(src_de), f"duplicate source (D, e) at {side},{st}")
    # (a) Literal forward-routed weights on T_4^3 across all 8,192 (D_t, g_D, x_a, y_b) configs
    # (plus 2,048 configs with x or y on (1,0,0)/(1,1,0)) at an anisotropic inhomogeneous point with r_h > 1.
    rl_t = (Fraction(6, 5), Fraction(4, 3), Fraction(7, 5))
    rh_t = (Fraction(3, 2), Fraction(8, 5), Fraction(2, 1))
    rg_t = Fraction(5, 4)
    ti_l, si_l, ci_l = hyp_from_r(rl_t[0])
    tj_l, sj_l, cj_l = hyp_from_r(rl_t[1])
    _, _, ck_l = hyp_from_r(rl_t[2])
    cA_t = Fraction(1, 1) / (ti_l * tj_l)
    cd_memo = {}
    def cd_get(brs, crs, hg):
        key = (tuple(sorted(brs)), tuple(sorted(crs)), hg)
        if key not in cd_memo:
            cd_memo[key] = case_d_bounds(list(brs), list(crs), rh_t[1], rg_t, hg)
        return cd_memo[key]
    def nbrs_t4(pt):
        x, y, z = pt
        return (
            (m4((x + 1, y, z)), 0), (m4((x - 1, y, z)), 0),
            (m4((x, y + 1, z)), 1), (m4((x, y - 1, z)), 1),
            (m4((x, y, z + 1)), 2), (m4((x, y, z - 1)), 2),
        )
    # Precompute all candidate (tag, u, v, up, vp, fl) on T_4^3 that can hit (a_t, b_t)
    cand_routes = []
    for x0, y0, z0 in product(range(4), repeat=3):
        u = (x0, y0, z0)
        for s1 in (-1, 1):
            v = m4((x0 + s1, y0, z0))
            for s2 in (-1, 1):
                up = m4((x0, y0 + s2, z0))
                vp = m4((x0 + s1, y0 + s2, z0))
                for tag, ta, tb, req, fl in (
                    ("A1", u, up, (1, 0, 0, 0), None),
                    ("B1", vp, v, (1, 0, 1, 1), None),
                    ("C1", u, up, (1, 0, 0, 1), vp),
                    ("C1p", vp, v, (1, 0, 0, 1), up),
                    ("C2a", vp, v, (1, 0, 0, 1), None),
                    ("C2b", u, up, (1, 0, 0, 1), None),
                    ("D1", u, up, (1, 0, 1, 0), up),
                    ("D2", up, u, (1, 0, 1, 0), u),
                    ("D1p", vp, v, (1, 0, 1, 0), vp),
                    ("D2p", v, vp, (1, 0, 1, 0), v),
                ):
                    if ta == a_t and tb == b_t:
                        cand_routes.append((tag, u, v, up, vp, req, fl))
    require(len(cand_routes) == 20, "expected 20 candidate routes into (a_t, b_t)")
    loc_pts = (
        (1, 0, 0), (1, 1, 0), (3, 0, 0), (3, 1, 0),
        (0, 3, 0), (0, 0, 1), (0, 0, 3),
        (0, 2, 0), (0, 1, 1), (0, 1, 3),
    )
    rfull_t = [rh_t[0], rh_t[1], rh_t[2], rh_t[2]]
    cl_t = (ci_l, cj_l, ck_l)
    def forward_load(dt_set, gD, x_pt, y_pt):
        # Compute literal sum of Case A/B/C/D routed weights into (dt_set; a_t, b_t)
        tot = Fraction(0, 1)
        for tag, u, v, up, vp, req, fl in cand_routes:
            ds = dt_set ^ ({fl} if fl is not None else set())
            if (u in ds, v in ds, up in ds, vp in ds) != tuple(bool(b) for b in req):
                continue
            if (x_pt in ds) is False or (y_pt in ds) is True:
                continue
            if tag in ("A1", "B1"):
                w = cA_t
            elif tag == "C1":
                if x_pt == vp or y_pt == up:
                    continue
                w = ch_sum_r(rfull_t + ([rg_t] if gD else [])) / (2 * si_l * sj_l)
            elif tag == "C1p":
                if x_pt == vp or y_pt == up:
                    continue
                w = ch_sum_r(rfull_t + ([rg_t] if not gD else [])) / (2 * si_l * sj_l)
            elif tag == "C2a":
                nbr_rs = [rh_t[ax] for q, ax in nbrs_t4(vp) if q in ds]
                if gD:
                    nbr_rs.append(rg_t)
                if x_pt == vp:
                    w = th_sum_r(nbr_rs)
                elif y_pt == up:
                    continue
                else:
                    w = th_sum_r(nbr_rs) / 2
            elif tag == "C2b":
                if x_pt == vp:
                    continue
                nbr_rs = [rh_t[ax] for q, ax in nbrs_t4(up) if q not in ds]
                if not gD:
                    nbr_rs.append(rg_t)
                w = th_sum_r(nbr_rs) if y_pt == up else th_sum_r(nbr_rs) / 2
            elif tag in ("D1", "D2"):
                B_in = [rh_t[ax] for q, ax in nbrs_t4(u) if q != up and q != v and q in ds]
                C_in = [rh_t[ax] for q, ax in nbrs_t4(up) if q != u and q != vp and q in ds]
                B_out = prod_frac([cl_t[ax] for q, ax in nbrs_t4(u) if q != up and q != v and q not in ds])
                C_out = prod_frac([cl_t[ax] for q, ax in nbrs_t4(up) if q != u and q != vp and q not in ds])
                if tag == "D1":
                    if x_pt == up:
                        continue
                    if x_pt == u:
                        w = ch_sum_r([rh_t[1]] + C_in + ([rg_t] if gD else [])) / (2 * si_l * tj_l * C_out)
                    else:
                        w = cd_get(B_in, C_in, gD)[0] / (4 * si_l * tj_l * C_out)
                else:
                    if x_pt == u:
                        continue
                    if x_pt == up:
                        w = sh_sum_r([rh_t[1]] + B_in + ([rg_t] if gD else [])) / (2 * si_l * B_out)
                    else:
                        w = cd_get(B_in, C_in, gD)[1] / (4 * si_l * B_out)
            else:
                # Mirror D1p, D2p: swap (u, u') -> (v, v'), ds -> ds^c, x -> y, gD -> not gD
                B_in = [rh_t[ax] for q, ax in nbrs_t4(v) if q != vp and q != u and q not in ds]
                C_in = [rh_t[ax] for q, ax in nbrs_t4(vp) if q != v and q != up and q not in ds]
                B_out = prod_frac([cl_t[ax] for q, ax in nbrs_t4(v) if q != vp and q != u and q in ds])
                C_out = prod_frac([cl_t[ax] for q, ax in nbrs_t4(vp) if q != v and q != up and q in ds])
                if tag == "D1p":
                    if y_pt == vp:
                        continue
                    if y_pt == v:
                        w = ch_sum_r([rh_t[1]] + C_in + ([rg_t] if not gD else [])) / (2 * si_l * tj_l * C_out)
                    else:
                        w = cd_get(B_in, C_in, not gD)[0] / (4 * si_l * tj_l * C_out)
                else:
                    if y_pt == v:
                        continue
                    if y_pt == vp:
                        w = sh_sum_r([rh_t[1]] + B_in + ([rg_t] if not gD else [])) / (2 * si_l * B_out)
                    else:
                        w = cd_get(B_in, C_in, not gD)[1] / (4 * si_l * B_out)
            tot += w / 2
        return tot
    def eq3_side_load(ps, qs, po, qo, a2, a3, b2, b3, gD, xa, yb):
        if (ps, qs) == (1, 0):
            return Fraction(0, 1)
        if (ps, qs) == (0, 1):
            c2a = th_sum_r([rh_t[0]] * po + [rh_t[1]] * a2 + [rh_t[2]] * a3 + ([rg_t] if gD else []))
            c2b = th_sum_r([rh_t[0]] * (1 - qo) + [rh_t[1]] * (1 - b2) + [rh_t[2]] * (2 - b3) + ([rg_t] if not gD else []))
            return (c2a if xa else c2a / 2) + (c2b if yb else c2b / 2)
        if (ps, qs) == (0, 0):
            if yb:
                return cA_t
            dCc = (ci_l ** (1 - qo)) * (cj_l ** (1 - b2)) * (ck_l ** (2 - b3))
            c1v = ch_sum_r(rfull_t + ([rg_t] if gD else [])) / (si_l * sj_l)
            RB = [rh_t[0]] * po + [rh_t[1]] * a2 + [rh_t[2]] * a3
            RC = [rh_t[0]] * qo + [rh_t[1]] * b2 + [rh_t[2]] * b3
            if xa:
                d1v = ch_sum_r([rh_t[1]] + RC + ([rg_t] if gD else [])) / (si_l * tj_l * dCc)
                d2v = sh_sum_r([rh_t[1]] + RC + ([rg_t] if gD else [])) / (si_l * dCc)
            else:
                d1v = cd_get(RB, RC, gD)[0] / (2 * si_l * tj_l * dCc)
                d2v = cd_get(RC, RB, gD)[1] / (2 * si_l * dCc)
            return cA_t + (c1v + d1v + d2v) / 2
        if xa:
            return cA_t
        dCpc = (ci_l ** po) * (cj_l ** a2) * (ck_l ** a3)
        c1v = ch_sum_r(rfull_t + ([rg_t] if not gD else [])) / (si_l * sj_l)
        RBc = [rh_t[0]] * (1 - po) + [rh_t[1]] * (1 - a2) + [rh_t[2]] * (2 - a3)
        RCc = [rh_t[0]] * (1 - qo) + [rh_t[1]] * (1 - b2) + [rh_t[2]] * (2 - b3)
        if yb:
            d1v = ch_sum_r([rh_t[1]] + RBc + ([rg_t] if not gD else [])) / (si_l * tj_l * dCpc)
            d2v = sh_sum_r([rh_t[1]] + RBc + ([rg_t] if not gD else [])) / (si_l * dCpc)
        else:
            d1v = cd_get(RCc, RBc, not gD)[0] / (2 * si_l * tj_l * dCpc)
            d2v = cd_get(RBc, RCc, not gD)[1] / (2 * si_l * dCpc)
        return cA_t + (c1v + d1v + d2v) / 2
    far_x, far_y = (2, 2, 2), (2, 3, 2)
    max_fwd = Fraction(0, 1)
    for mask in range(1 << len(loc_pts)):
        dt_base = {a_t, far_x}
        for k, pt in enumerate(loc_pts):
            if (mask >> k) & 1:
                dt_base.add(pt)
        pp, qp, pm, qm = ((mask >> k) & 1 for k in range(4))
        a2 = ((mask >> 4) & 1)
        a3 = ((mask >> 5) & 1) + ((mask >> 6) & 1)
        b2 = ((mask >> 7) & 1)
        b3 = ((mask >> 8) & 1) + ((mask >> 9) & 1)
        for gD in (False, True):
            for xa in (0, 1):
                for yb in (0, 1):
                    xp = a_t if xa else far_x
                    yp = b_t if yb else far_y
                    flw = forward_load(dt_base, gD, xp, yp)
                    eqw = (
                        eq3_side_load(pp, qp, pm, qm, a2, a3, b2, b3, gD, xa, yb)
                        + eq3_side_load(pm, qm, pp, qp, a2, a3, b2, b3, gD, xa, yb)
                    ) / 2
                    require(flw == eqw, "T_4^3 forward-routed weight mismatch vs Eq. (3)")
                    if flw > max_fwd:
                        max_fwd = flw
            # Also check boundary placements x = (1,1,0) (when in D_t) and y = (1,0,0) (when not in D_t)
            if qp:
                fl_x = forward_load(dt_base, gD, (1, 1, 0), far_y)
                eq_0 = (
                    eq3_side_load(pp, qp, pm, qm, a2, a3, b2, b3, gD, 0, 0)
                    + eq3_side_load(pm, qm, pp, qp, a2, a3, b2, b3, gD, 0, 0)
                ) / 2
                require(fl_x <= eq_0, "T_4^3 forward load exceeded Eq. (3) at x=(1,1,0)")
            if not pp:
                fl_y = forward_load(dt_base, gD, far_x, (1, 0, 0))
                eq_0 = (
                    eq3_side_load(pp, qp, pm, qm, a2, a3, b2, b3, gD, 0, 0)
                    + eq3_side_load(pm, qm, pp, qp, a2, a3, b2, b3, gD, 0, 0)
                ) / 2
                require(fl_y <= eq_0, "T_4^3 forward load exceeded Eq. (3) at y=(1,0,0)")
    w_t = c_spin_worst_load(rl_t, rh_t, rg_t)
    require(max_fwd == w_t and w_t <= c_spin_closed_simple(rl_t, rh_t, rg_t),
            "c_spin_worst_load mismatch vs T_4^3 forward routing")
    # (b) Exact anisotropic regression points exposing the former D_2/D_2' swap
    r_reg1 = (Fraction(10, 1), Fraction(10, 1), Fraction(101, 100))
    w_reg1 = c_spin_worst_load(r_reg1, r_reg1)
    require(Fraction(104107281, 10 ** 6) < w_reg1 < Fraction(104107282, 10 ** 6), "reg1 check failed")
    require(w_reg1 <= c_spin_closed_simple(r_reg1, r_reg1), "reg1 simple bound failed")
    r_reg2 = (Fraction(4, 1), Fraction(6, 1), Fraction(1001, 1000))
    w_reg2 = c_spin_worst_load(r_reg2, r_reg2)
    require(Fraction(39516144, 10 ** 6) < w_reg2 < Fraction(39516146, 10 ** 6), "reg2 check failed")
    require(w_reg2 <= c_spin_closed_simple(r_reg2, r_reg2), "reg2 simple bound failed")
    # (c) Concrete 7-vertex exact-spin-sum Case D_2 and Case D_2' weight checks
    # Vertices: 0=a, 1=b, 2=q, 3..6=K_4 neighbors of b in D_t (r=100 internally, r=2 to b); r=2 on (a,b),(b,q).
    r2_c = Fraction(2, 1)
    rK_c = Fraction(100, 1)
    e_d2 = [(0, 1, r2_c), (1, 2, r2_c)] + [(1, k, r2_c) for k in range(3, 7)]
    e_d2 += [(i, j, rK_c) for i in range(3, 7) for j in range(i + 1, 7)]
    T_src = eval_m(7, e_d2, [0, 1, 3, 4, 5, 6], 0, 1) * eval_m(7, e_d2, [2], 2, 2)
    T_tgt = eval_m(7, e_d2, [0, 3, 4, 5, 6], 0, 0) * eval_m(7, e_d2, [1, 2], 2, 1)
    rat_d2 = T_src / T_tgt
    _, sh2_c, ch2_c = hyp_from_r(r2_c)
    d2_fixed = sh_sum_r([r2_c] * 5) / sh2_c
    d2_swapped = sh_sum_r([r2_c]) / (sh2_c * (ch2_c ** 4))
    require(d2_fixed == Fraction(341, 16) and d2_swapped == Fraction(256, 625), "D2 bound fraction check")
    require(d2_swapped < rat_d2 < Fraction(257, 32) < d2_fixed, "D2 concrete weight check failed")
    require(Fraction(8031249, 10 ** 6) < rat_d2 < Fraction(8031251, 10 ** 6), "D2 ratio value check")
    # Mirror D_2': vertices 0=b, 1=a, 2=p, 3..6=K_4 neighbors of a in D_t^c; D={p}, D^c=D_t^c U {a}, y=b, x=p
    T_src_p = eval_m(7, e_d2, [2], 2, 2) * eval_m(7, e_d2, [0, 1, 3, 4, 5, 6], 0, 1)
    T_tgt_p = eval_m(7, e_d2, [1, 2], 2, 1) * eval_m(7, e_d2, [0, 3, 4, 5, 6], 0, 0)
    require(T_src_p / T_tgt_p == rat_d2 <= d2_fixed, "D2' mirror concrete weight check failed")
    print(f"  A4 T_4^3 embeddings, routing injectivity & 8192 forward-weight checks, D2/D2' ({fmt_floor(rat_d2,6)}<={fmt_floor(d2_fixed,6)}): PASS")

    # A5: Quadratic envelope identity D(A+X)(Kd*A - X) = (cA + lX)^2 - ((Kd+1)/2)^2 (X - m0 A)^2
    # Exact symbolic bivariate polynomial verification over Q[Kd, m0] for A^2, A*X, X^2 coefficients
    def p_add(p, q):
        r = dict(p)
        for k, v in q.items():
            nv = r.get(k, Fraction(0, 1)) + v
            if nv == 0:
                r.pop(k, None)
            else:
                r[k] = nv
        return r
    def p_sub(p, q):
        return p_add(p, {k: -v for k, v in q.items()})
    def p_mul(p, q):
        r = {}
        for (a1, b1), v1 in p.items():
            for (a2, b2), v2 in q.items():
                k = (a1 + a2, b1 + b2)
                nv = r.get(k, Fraction(0, 1)) + v1 * v2
                if nv == 0:
                    r.pop(k, None)
                else:
                    r[k] = nv
        return r
    p1 = {(0, 0): Fraction(1, 1)}
    pK = {(1, 0): Fraction(1, 1)}
    pm = {(0, 1): Fraction(1, 1)}
    phalf = {(0, 0): Fraction(1, 2)}
    pD = p_mul(p_add(p1, pm), p_sub(pK, pm))
    pcc = p_add(pK, p_mul(phalf, p_mul(p_sub(pK, p1), pm)))
    pll = p_sub(p_mul(phalf, p_sub(pK, p1)), pm)
    pkp = p_mul(phalf, p_add(pK, p1))
    pkp2 = p_mul(pkp, pkp)
    # LHS = D*Kd*A^2 + D*(Kd-1)*A*X - D*X^2
    # RHS = (cc^2 - k^2 m0^2)*A^2 + (2*cc*ll + 2*k^2 m0)*A*X + (ll^2 - k^2)*X^2
    p2 = {(0, 0): Fraction(2, 1)}
    require(p_mul(pD, pK) == p_sub(p_mul(pcc, pcc), p_mul(pkp2, p_mul(pm, pm))), "A5 coeff A^2")
    require(p_mul(pD, p_sub(pK, p1)) == p_add(p_mul(p2, p_mul(pcc, pll)), p_mul(p2, p_mul(pkp2, pm))), "A5 coeff AX")
    require({k: -v for k, v in pD.items()} == p_sub(p_mul(pll, pll), pkp2), "A5 coeff X^2")
    print("  A5 quadratic denominator envelope identity (exact symbolic over Q[Kd,m0]): PASS")

    # A6: Cross-check z=0 separator B_3 (A_5^2 at 8/5, free 2-pin g0 at 3/2, independent r=1)
    # and prop_z_rot vs reference & 2x2x3 brute force
    abH = ((8, 5), (8, 5), (8, 5))
    abL = ((3, 2), (3, 2), (3, 2))
    ab1 = ((1, 1), (1, 1), (1, 1))
    ev1 = make_b3_evaluator(ab1, wired=True)
    m1 = [1] * 256
    a1 = [1] * 16
    s_ow1 = [1 if ((j & 1) == ((j >> 3) & 1)) else -1 for j in range(16)]
    require(ev1((1, 1, 1, 1), (1, 1, 1, 1), m1, a1) == (1 << 62), "B_3 at r=1 must have Z = 2^62")
    require(ev1((1, 1, 1, 1), (1, 1, 1, 1), m1, s_ow1) == 0, "B_3 at r=1 must have <s_O s_W>=0")
    ev_f2 = make_b3_evaluator(abL, rem_sites=((-1, 0, 0),), wired=False)
    g0_f2 = Fraction(
        ev_f2((1, 1, 1, 1), (1, 1, 1, 1), m1, s_ow1),
        ev_f2((1, 1, 1, 1), (1, 1, 1, 1), m1, a1),
    )
    require(
        Fraction(59889235, 10 ** 9) < g0_f2 < Fraction(59889236, 10 ** 9),
        "B_3 free 2-pin g0 at 3/2 mismatch",
    )
    ev5 = make_b3_evaluator(abH, wired=True)
    Z5 = ev5((1, 1, 1, 1), (1, 1, 1, 1), m1, a1)
    awp = [1] * 16
    awm = [1] * 16
    for j in range(16):
        for i in (1, 2, 3):  # omit (1,0,0)
            awp[j] *= 5 if ((j >> i) & 1) else 8
            awm[j] *= 8 if ((j >> i) & 1) else 5
    Sp5 = ev5((8, 5, 1, 1), (8, 5, 1, 1), m1, awp)
    Sm5 = ev5((5, 8, 1, 1), (5, 8, 1, 1), m1, awm)
    a5_sq_restored = Fraction((Sp5 + Sm5) * (Sp5 + Sm5), 4 * Z5 * Z5 * (40 ** 5))
    require(
        Fraction(2054960536, 10 ** 9) < a5_sq_restored < Fraction(2054960537, 10 ** 9),
        "A_5^2 at 8/5 cross-check mismatch",
    )
    # Cross-check propagate_z_rot against propagate_z_ref on n_bits=8 (256 entries)
    v_test = [(i * 17 + 5) * (i + 1) for i in range(256)]
    require(
        propagate_z_rot(v_test, 31, 20, skip_slots=(2, 5), n_bits=8)
        == propagate_z_ref(v_test, 31, 20, skip_slots=(2, 5), n_bits=8),
        "propagate_z_rot mismatch vs reference",
    )
    # Direct 2^11 brute-force check of 2x2x3 (with (0,0,1) deleted, (1,0,1)-(1,1,1) contracted)
    ab2 = ((3, 2), (5, 4), (7, 5))
    verts12 = [(x, y, z) for x in range(2) for y in range(2) for z in range(3) if (x, y, z) != (0, 0, 1)]
    e12 = []
    for u in verts12:
        for v in verts12:
            if u < v and l1_dist(u, v) == 1:
                ax = 0 if u[0] != v[0] else (1 if u[1] != v[1] else 2)
                e12.append((u, v, ab2[ax]))
    pos12 = {u: i for i, u in enumerate(verts12)}
    Z_bf = 0
    S_bf = 0
    for mask in range(1 << len(verts12)):
        if ((mask >> pos12[(1, 0, 1)]) & 1) != ((mask >> pos12[(1, 1, 1)]) & 1):
            continue
        w = 1
        for u, v, (a, b) in e12:
            if (u, v) == ((1, 0, 1), (1, 1, 1)):
                continue
            w *= a if (((mask >> pos12[u]) & 1) == ((mask >> pos12[v]) & 1)) else b
        Z_bf += w
        S_bf += w if (((mask >> pos12[(0, 1, 1)]) & 1) == ((mask >> pos12[(1, 0, 1)]) & 1)) else -w
    # Same via 2x2x3 z-reflection + propagate_z_rot
    def in2(rem=(), ce=()):
        ww = [1] * 16
        def sl(x, y):
            return x * 2 + y
        for x in range(2):
            for y in range(2):
                u = sl(x, y)
                if u in rem:
                    continue
                for nx, ny, (a, b) in ((x + 1, y, ab2[0]), (x, y + 1, ab2[1])):
                    if nx >= 2 or ny >= 2:
                        continue
                    v = sl(nx, ny)
                    if v in rem:
                        continue
                    for m in range(16):
                        same = ((m >> u) & 1) == ((m >> v) & 1)
                        if canon_edge(u, v) in ce:
                            if not same:
                                ww[m] = 0
                        else:
                            ww[m] *= a if same else b
        for u in rem:
            for m in range(16):
                if (m >> u) & 1:
                    ww[m] = 0
        return ww
    w0 = in2()
    H0 = propagate_z_rot(w0, 7, 5, skip_slots=(0,), n_bits=4)
    w_mid = in2(rem=(0,), ce=(canon_edge(2, 3),))
    Z_tm = 0
    S_tm = 0
    for m in range(16):
        val = w_mid[m] * H0[m] * H0[m]
        Z_tm += val
        S_tm += val if (((m >> 1) & 1) == ((m >> 2) & 1)) else -val
    require(Z_tm == Z_bf and S_tm == S_bf, "2x2x3 TM vs brute-force mismatch")
    # Spot-check tensor-product in_layer_4x4 against direct edge-by-edge product
    w_chk = in_layer_4x4((3, 2), (5, 4), rem_slots=(6,), del_edges=((5, 1),), contract_edges=((5, 9),))
    for mm in (0, 1, 17, 255, 12345, 54321, 65535 ^ (1 << 6)):
        ew = 0 if ((mm >> 6) & 1) else 1
        for xx in range(4):
            for yy in range(4):
                uu = xx * 4 + yy
                if uu == 6:
                    continue
                bu = (mm >> uu) & 1
                for nxx, nyy, aa, bb in ((xx + 1, yy, 3, 2), (xx, yy + 1, 5, 4)):
                    if nxx >= 4 or nyy >= 4:
                        continue
                    vv = nxx * 4 + nyy
                    if vv == 6:
                        continue
                    ek = canon_edge(uu, vv)
                    if ek == (1, 5):
                        continue
                    bv = (mm >> vv) & 1
                    if ek == (5, 9):
                        if bu != bv:
                            ew = 0
                    else:
                        ew *= aa if bu == bv else bb
        require(w_chk[mm] == ew, f"in_layer_4x4 mismatch at mask {mm}")
    print(f"  A6 B_3 A_5^2(8/5)={fmt_floor(a5_sq_restored)}..{fmt_ceil(a5_sq_restored)}, g0_f2={fmt_floor(g0_f2)}, prop_z_rot & 2x2x3 TM & in_layer_4x4: PASS")

    # A7: Small-K asymptotic sharpness check (1/2 of exact optimum for both c_spin and c_FK^glob)
    # 2-square (4-cycle) check: on a 4-cycle with (r1, r2, r1, r2), exact <s_0 s_1> = (t1 + t1 t2^2)/(1 + t1^2 t2^2)
    e1 = Fraction(1, 10000)
    e2 = Fraction(2, 10000)
    e3 = Fraction(3, 10000)
    r_small = (1 + e1, 1 + e2, 1 + e3)
    # Since r = exp(2K) = 1 + e with e > 0, K = log(1 + e)/2 < e/2, so 2 K1 K2 < e1 e2 / 2
    # and 2 K1^2 K2 < e1^2 e2 / 4; thus c / (e1 e2 / 2) < c / (2 K1 K2), making the printed >= valid.
    cs_small = Fraction(1, 1) / c_spin_worst_load(r_small, r_small)
    rat_spin = cs_small / (e1 * e2 / 2)
    require(Fraction(999, 1000) < rat_spin < 1, "small-K c_spin ratio mismatch")
    cfk_small = c_fk_global(r_small, r_small)
    rat_fk = cfk_small / (e1 * e1 * e2 / 4)
    require(Fraction(999, 1000) < rat_fk < 1, "small-K c_FK^glob ratio mismatch")
    print(f"  A7 small-K ratios: c_spin/(2K1K2)>={fmt_floor(rat_spin, 6)}, c_FK^glob/(2K1^2 K2)>={fmt_floor(rat_fk, 6)}: PASS")


# =============================================================================
# Part B: Theorem 1 exact certification (c_spin)
# =============================================================================

def build_cspin_hom_tiles(rL, rH, targ_w, max_depth=12, max_tiles=2000):
    stack = [(((rL, rH), (rL, rH), (rL, rH)), 0)]
    leaves = []
    while stack:
        (b1, b2, b3), depth = stack.pop()
        w = c_spin_worst_load((b1[0], b2[0], b3[0]), (b1[1], b2[1], b3[1]))
        if w <= targ_w:
            leaves.append(((b1, b2, b3), w))
            require(len(leaves) <= max_tiles, "build_cspin_hom_tiles exceeded max_tiles")
        else:
            require(depth < max_depth, "build_cspin_hom_tiles exceeded max_depth")
            require(len(leaves) + len(stack) + 2 <= max_tiles, "build_cspin_hom_tiles exceeded max_tiles")
            lens = [b1[1] - b1[0], b2[1] - b2[0], b3[1] - b3[0]]
            ax = lens.index(max(lens))
            bs = [b1, b2, b3]
            mid = (bs[ax][0] + bs[ax][1]) / 2
            left = list(bs)
            left[ax] = (bs[ax][0], mid)
            right = list(bs)
            right[ax] = (mid, bs[ax][1])
            stack.append((tuple(right), depth + 1))
            stack.append((tuple(left), depth + 1))
    return leaves


def run_part_b():
    print("[Part B] Theorem 1: exact c_spin certification")
    rL = Fraction(3, 2)
    rH = Fraction(8, 5)
    box = ((rL, rH), (rL, rH), (rL, rH))
    c_5389 = Fraction(111127, 20000000)
    c_4685 = Fraction(736, 711555)

    # B1: Inhomogeneous [3/2, 8/5], h = 0
    w_inh = c_spin_worst_load((rL, rL, rL), (rH, rH, rH))
    c_inh = Fraction(1, 1) / w_inh
    q_inh = Fraction(149, 5000)
    require(c_inh > q_inh and q_inh > Fraction(1, 34), "c_spin inh below target")
    require(q_inh / c_5389 > Fraction(5363, 1000) and c_inh / c_5389 > Fraction(5370, 1000), "B1 ratio check")
    print(
        f"  B1 inh [3/2,8/5] h=0: W_ceil={fmt_ceil(w_inh)}, c_floor={fmt_floor(c_inh)} "
        f"(> 149/5000 > 1/34; stated > {fmt_floor(q_inh/c_5389, 3)}x #5389, > {fmt_floor(q_inh/c_4685, 3)}x #4685; "
        f"raw > {fmt_floor(c_inh/c_5389, 3)}x #5389, > {fmt_floor(c_inh/c_4685, 3)}x #4685)"
    )

    # B2: Homogeneous [3/2, 8/5]^3, h = 0 (23-tile exact dyadic partition, W <= 59/2)
    targ_w = Fraction(59, 2)
    leaves = build_cspin_hom_tiles(rL, rH, targ_w)
    tiles = [t for t, _ in leaves]
    require(len(tiles) == 23, "expected exactly 23 c_spin tiles")
    verify_exact_partition(tiles, box)
    max_w = None
    max_idx = -1
    for idx, (t, w) in enumerate(leaves):
        if max_w is None or w > max_w:
            max_w = w
            max_idx = idx
        print(
            f"     spin tile {idx:02d} [{t[0][0]},{t[0][1]}]x[{t[1][0]},{t[1][1]}]x[{t[2][0]},{t[2][1]}]: "
            f"W_ceil={fmt_ceil(w,6)} c_floor={fmt_floor(Fraction(1,1)/w,6)}"
        )
    c_hom = Fraction(1, 1) / max_w
    q_hom = Fraction(2, 59)
    require(max_w < targ_w and c_hom > q_hom and q_hom > Fraction(1, 30), "c_spin hom below 2/59")
    require(q_hom / c_5389 > Fraction(6100, 1000) and c_hom / c_5389 > Fraction(6105, 1000), "B2 ratio check")
    print(
        f"  B2 hom [3/2,8/5]^3 h=0: {len(tiles)} tiles (worst #{max_idx:02d}), max_W_ceil={fmt_ceil(max_w)}, "
        f"c_floor={fmt_floor(c_hom)} (> 2/59 > 1/30; stated > {fmt_floor(q_hom/c_5389, 3)}x #5389, "
        f"> {fmt_floor(q_hom/c_4685, 3)}x #4685; raw > {fmt_floor(c_hom/c_5389, 3)}x #5389, > {fmt_floor(c_hom/c_4685, 3)}x #4685)"
    )

    # Check all 8 corners of [3/2, 8/5]^3 and confirm (3/2, 3/2, 8/5) is the unique worst corner
    worst_corner_w = c_spin_worst_load((rL, rL, rH), (rL, rL, rH))
    for pt in product((rL, rH), repeat=3):
        wp = c_spin_worst_load(pt, pt)
        require(wp <= max_w, "corner must lie below max tile load")
        if pt != (rL, rL, rH):
            require(wp < worst_corner_w, "expected (3/2,3/2,8/5) to be unique worst corner")
        print(f"     corner ({pt[0]},{pt[1]},{pt[2]}): W_ceil={fmt_ceil(wp, 6)}, c_floor={fmt_floor(Fraction(1,1)/wp, 6)}")

    # B3: External field h > 0 on inhomogeneous [3/2, 8/5]
    for rh, min_f in (
        (Fraction(10001, 10000), Fraction(1, 41)),
        (Fraction(101, 100), Fraction(1, 42)),
        (Fraction(11, 10), Fraction(1, 44)),
        (Fraction(3, 2), Fraction(1, 56)),
        (Fraction(2, 1), Fraction(1, 73)),
    ):
        wh = c_spin_worst_load((rL, rL, rL), (rH, rH, rH), rh)
        ch = Fraction(1, 1) / wh
        ws = c_spin_closed_simple((rL, rL, rL), (rH, rH, rH), rh)
        require(ws >= wh and ch > min_f, f"h>0 c_spin bound failed at rh={rh}")
        print(f"  B3 inh [3/2,8/5] rh={rh}: W_ceil={fmt_ceil(wh, 6)}, c_floor={fmt_floor(ch, 6)}, W_simple_ceil={fmt_ceil(ws, 6)}")

    # B4: Sample global points across (0, inf)^3 (including r > 2 and strong anisotropy)
    for label, rlo, rhi in (
        ("weak (11/10)^3", (Fraction(11, 10),) * 3, (Fraction(11, 10),) * 3),
        ("strong (2)^3", (Fraction(2, 1),) * 3, (Fraction(2, 1),) * 3),
        ("aniso (3,2,3/2)", (Fraction(3, 1), Fraction(2, 1), Fraction(3, 2)), (Fraction(3, 1), Fraction(2, 1), Fraction(3, 2))),
        ("aniso (5,3/2,3/2)", (Fraction(5, 1), Fraction(3, 2), Fraction(3, 2)), (Fraction(5, 1), Fraction(3, 2), Fraction(3, 2))),
    ):
        wg = c_spin_worst_load(rlo, rhi)
        ws = c_spin_closed_simple(rlo, rhi)
        require(ws >= wg and wg > 0, "global c_spin check failed")
        print(f"  B4 global {label}: c_floor={fmt_floor(Fraction(1,1)/wg, 9)}, c_simple_floor={fmt_floor(Fraction(1,1)/ws, 9)}")
    return w_inh, max_w


# =============================================================================
# Part C: Theorem 2 exact certification (c_FK)
# =============================================================================

# 22-tile exact dyadic partition of [3/2, 8/5]^3 (all denominators <= 40)
CFK_HOM_TILES_STR = (
    (("3/2", "61/40"), ("3/2", "61/40"), ("3/2", "61/40")),
    (("3/2", "61/40"), ("3/2", "61/40"), ("31/20", "63/40")),
    (("3/2", "61/40"), ("3/2", "61/40"), ("63/40", "8/5")),
    (("3/2", "31/20"), ("3/2", "61/40"), ("61/40", "31/20")),
    (("3/2", "31/20"), ("61/40", "31/20"), ("3/2", "61/40")),
    (("3/2", "31/20"), ("61/40", "31/20"), ("61/40", "31/20")),
    (("3/2", "31/20"), ("61/40", "31/20"), ("31/20", "63/40")),
    (("3/2", "31/20"), ("61/40", "31/20"), ("63/40", "8/5")),
    (("3/2", "31/20"), ("31/20", "63/40"), ("3/2", "61/40")),
    (("3/2", "31/20"), ("31/20", "63/40"), ("61/40", "31/20")),
    (("3/2", "31/20"), ("31/20", "63/40"), ("31/20", "63/40")),
    (("3/2", "31/20"), ("31/20", "8/5"), ("63/40", "8/5")),
    (("3/2", "31/20"), ("63/40", "8/5"), ("3/2", "61/40")),
    (("3/2", "31/20"), ("63/40", "8/5"), ("61/40", "31/20")),
    (("3/2", "31/20"), ("63/40", "8/5"), ("31/20", "63/40")),
    (("61/40", "31/20"), ("3/2", "61/40"), ("3/2", "61/40")),
    (("61/40", "31/20"), ("3/2", "61/40"), ("31/20", "63/40")),
    (("61/40", "31/20"), ("3/2", "61/40"), ("63/40", "8/5")),
    (("31/20", "8/5"), ("3/2", "31/20"), ("3/2", "31/20")),
    (("31/20", "8/5"), ("3/2", "31/20"), ("31/20", "8/5")),
    (("31/20", "8/5"), ("31/20", "8/5"), ("3/2", "31/20")),
    (("31/20", "8/5"), ("31/20", "8/5"), ("31/20", "8/5")),
)


def parse_tiles(tstrs):
    return tuple(
        tuple((Fraction(a), Fraction(b)) for a, b in t)
        for t in tstrs
    )


def run_part_c(cert):
    print("[Part C] Theorem 2: exact c_FK certification")
    rL = Fraction(3, 2)
    rH = Fraction(8, 5)
    c_5389 = Fraction(111127, 20000000)
    c_4685 = Fraction(736, 711555)

    # C1: Global closed-form bound (no finite-ball computer evaluation)
    cg_inh = c_fk_global((rL, rL, rL), (rH, rH, rH))
    cg_iso = c_fk_global((rL, rL, rL), (rL, rL, rL))
    require(cg_inh == Fraction(250, 107679) and cg_inh > Fraction(1, 431), "c_FK^glob inh check")
    require(cg_inh > 2 * c_4685, "c_FK^glob inh must exceed 2x #4685")
    require(cg_iso > Fraction(1, 323), "c_FK^glob iso check")
    # Also check r > 2 (m_peak < m_star branch)
    cg_strong = c_fk_global((Fraction(5, 2),) * 3, (Fraction(5, 2),) * 3)
    require(cg_strong > 0, "c_FK^glob strong positive")
    print(f"  C1 global closed-form: inh={cg_inh} (floor {fmt_floor(cg_inh)}, > {fmt_floor(cg_inh/c_4685, 3)}x #4685), iso(3/2) floor={fmt_floor(cg_iso)}, iso(5/2) floor={fmt_floor(cg_strong)}")

    # C2: Exact single-edge R_{ef} on inhomogeneous [3/2, 8/5]
    abL = ((3, 2), (3, 2), (3, 2))
    abH = ((8, 5), (8, 5), (8, 5))
    tmL = cert.get_tm(abL, include_free=True)
    g0_1, gv_1 = tmL[("1pin", "free")]
    r_single, rs_lo, rs_hi = cert.eval_R(abL, abH, "free", "free", "free", g0_1, gv_1, Fraction(3, 5))
    require(r_single > Fraction(494, 10 ** 5) and r_single > Fraction(4425, 10 ** 6), "single-edge check")
    print(f"  C2 single-edge R_ef inh [3/2,8/5]: floor={fmt_floor(r_single)} (at g0={fmt_floor(rs_lo, 6)}, at 1={fmt_floor(rs_hi, 6)})")

    # C3: Exact 2-stage inhomogeneous c_FK on [3/2, 8/5] (all 6 slices verified)
    c_inh, a0_i, b0_i, rho_i, (rd0, rd1), s1_i = cert.eval_tile_2stage(
        (rL, rL, rL), (rH, rH, rH), Fraction(3, 5)
    )
    require(rho_i == Fraction(3, 20), "rho on [3/2,8/5] must be 3/20")
    q_fk_inh = Fraction(207, 20000)
    require(c_inh > q_fk_inh and q_fk_inh > Fraction(1, 97), "c_FK inh below target")
    print(
        f"  C3 inh [3/2,8/5]: a0={fmt_floor(a0_i)} (d0={fmt_floor(rd0,6)}, d1={fmt_floor(rd1,6)}), "
        f"b0={fmt_floor(b0_i)} (00={fmt_floor(s1_i[('0','0')],6)}, 01={fmt_floor(s1_i[('0','1')],6)}, "
        f"10={fmt_floor(s1_i[('1','0')],6)}, 11={fmt_floor(s1_i[('1','1')],6)}), rho={rho_i}"
    )
    print(
        f"     c_FK_inh floor={fmt_floor(c_inh)} (> 207/20000 > 1/97; "
        f"stated > {fmt_floor(q_fk_inh/c_5389, 3)}x #5389, > {fmt_floor(q_fk_inh/c_4685, 3)}x #4685; "
        f"raw > {fmt_floor(c_inh/c_5389, 3)}x #5389, > {fmt_floor(c_inh/c_4685, 3)}x #4685)"
    )

    # C4: Exact 2-stage homogeneous c_FK on [3/2, 8/5]^3 (22-tile exact dyadic partition)
    tiles = parse_tiles(CFK_HOM_TILES_STR)
    verify_exact_partition(tiles, ((rL, rH), (rL, rH), (rL, rH)))
    min_c = None
    min_idx = -1
    for idx, t in enumerate(tiles):
        rlo = (t[0][0], t[1][0], t[2][0])
        rhi = (t[0][1], t[1][1], t[2][1])
        m0 = Fraction(1, 2) if rhi[0] <= Fraction(31, 20) else Fraction(11, 20)
        ct, a0, b0, rho, _, _ = cert.eval_tile_2stage(rlo, rhi, m0)
        if min_c is None or ct < min_c:
            min_c = ct
            min_idx = idx
        print(
            f"     tile {idx:02d} [{t[0][0]},{t[0][1]}]x[{t[1][0]},{t[1][1]}]x[{t[2][0]},{t[2][1]}]: "
            f"a0={fmt_floor(a0,6)} b0={fmt_floor(b0,6)} c={fmt_floor(ct,6)}"
        )
    q_fk_hom = Fraction(1339, 100000)
    require(min_c > q_fk_hom and q_fk_hom > Fraction(1, 75), "c_FK hom below 1339/100000")
    print(
        f"  C4 hom [3/2,8/5]^3 ({len(tiles)} tiles, worst #{min_idx:02d}): min c floor={fmt_floor(min_c)} "
        f"(> 1339/100000 > 1/75; stated > {fmt_floor(q_fk_hom/c_5389, 3)}x #5389, "
        f"> {fmt_floor(q_fk_hom/c_4685, 3)}x #4685; raw > {fmt_floor(min_c/c_5389, 3)}x #5389, > {fmt_floor(min_c/c_4685, 3)}x #4685)"
    )
    return c_inh, min_c, r_single


# =============================================================================
# Part D: Failing negative controls (must fail and be caught)
# =============================================================================

def run_part_d(cert, w_spin_inh, w_spin_hom, c_fk_inh, c_fk_hom):
    print("[Part D] Failing negative controls")
    rL = Fraction(3, 2)
    rH = Fraction(8, 5)
    # D1: Inflated c_spin inh target 1/33 fails
    require(Fraction(1, 1) / w_spin_inh < Fraction(1, 33), "neg ctrl D1: 1/33 must fail")
    # D2: Inflated c_spin hom target 1/29 fails on both the worst tile and corner (3/2, 3/2, 8/5)
    w_corner = c_spin_worst_load((rL, rL, rH), (rL, rL, rH))
    require(Fraction(1, 1) / w_spin_hom < Fraction(1, 29), "neg ctrl D2a: 1/29 must fail on worst tile")
    require(Fraction(1, 1) / w_corner < Fraction(1, 29), "neg ctrl D2b: 1/29 must fail at corner")
    # D3: Fixed inflated c_FK inh target 10355/10^6 fails
    require(c_fk_inh < Fraction(10355, 10 ** 6), "neg ctrl D3: 10355/10^6 must fail")
    # D4: Fixed inflated c_FK hom target 13400/10^6 fails
    require(c_fk_hom < Fraction(13400, 10 ** 6), "neg ctrl D4: 13400/10^6 must fail")
    # D5: Dropping pair-deficit correction invalidates c_FK inh at 1/100
    c_nopc, _, _, _, _, _ = cert.eval_tile_2stage(
        (rL, rL, rL), (rH, rH, rH), Fraction(3, 5), use_pair_corr=False
    )
    require(c_nopc < Fraction(1, 100), "neg ctrl D5: dropping pair correction must drop below 1/100")
    # D6: Partition checker rejects dropping a tile (volume mismatch)
    bad_tiles = parse_tiles(CFK_HOM_TILES_STR)[:-1]
    caught = False
    try:
        verify_exact_partition(bad_tiles, ((rL, rH), (rL, rH), (rL, rH)))
    except RuntimeError as exc:
        require("tile volume mismatch" in str(exc), f"D6 unexpected error: {exc}")
        caught = True
    require(caught, "neg ctrl D6: missing tile must be rejected")
    # D7: Partition checker rejects an equal-volume overlapping-plus-gap pair (exercises overlap loop)
    t0 = ((rL, Fraction(31, 20)), (rL, rH), (rL, rH))
    caught = False
    try:
        verify_exact_partition((t0, t0), ((rL, rH), (rL, rH), (rL, rH)))
    except RuntimeError as exc:
        require("overlapping tiles" in str(exc), f"D7 unexpected error: {exc}")
        caught = True
    require(caught, "neg ctrl D7: overlapping tiles must be rejected")
    # D8: Naive 3-body switching counterexample on 6 vertices (3 disjoint dimers (0,1),(2,4),(3,5))
    # With r = exp(K) = 2: B = {1,2,3}, C = {4,5}, x = 0.
    # <s_0 s_{1,2,3,4,5}> = t^3 > 0, whereas every RHS term pairs across disconnected dimers (= 0).
    edges_d = ((0, 1, Fraction(2, 1)), (2, 4, Fraction(2, 1)), (3, 5, Fraction(2, 1)))
    def c_dimer(S):
        sm = 0
        for v in S:
            sm ^= (1 << v)
        Zd = Fraction(0, 1)
        Nd = Fraction(0, 1)
        for mask in range(64):
            w = Fraction(1, 1)
            for u, v, r in edges_d:
                w = w * r if (((mask >> u) & 1) == ((mask >> v) & 1)) else w / r
            Zd += w
            Nd += -w if ((mask & sm).bit_count() & 1) else w
        return Nd / Zd
    lhs_d = c_dimer((0, 1, 2, 3, 4, 5))
    rhs_d = c_dimer((0, 1, 2, 3)) * c_dimer((4, 5)) + sum(
        c_dimer((0, w)) * c_dimer([v for v in (1, 2, 3, 4, 5) if v != w]) for w in (4, 5)
    )
    require(lhs_d > 0 and rhs_d == 0 and lhs_d > rhs_d, "neg ctrl D8: 3-body switching counterexample")
    print(f"  D1..D8 negative controls all triggered (no-pair-corr c_inh={fmt_floor(c_nopc, 6)} < 1/100, dimer lhs={lhs_d} > rhs=0): PASS")


def main():
    run_part_a()
    w_spin_inh, w_spin_hom = run_part_b()
    cert = ExactFKCertifier()
    c_fk_inh, c_fk_hom, _ = run_part_c(cert)
    run_part_d(cert, w_spin_inh, w_spin_hom, c_fk_inh, c_fk_hom)
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
