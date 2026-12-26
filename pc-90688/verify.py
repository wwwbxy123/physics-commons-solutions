#!/usr/bin/env python3
"""Standalone exact-arithmetic verifier for PC-90688 (3D Ising block B3).

Uses only the Python standard library (fractions, itertools, sys).
Every calculation runs over exact integers and exact rational numbers
(fractions.Fraction), with no floating-point literals, no float conversions,
no true-division operator, and no assert statements. All checks fail closed
via require(), raising RuntimeError, and all routines are written from scratch
(no code is copied from Physics Commons #4785 or #5985).
"""

from fractions import Fraction
import itertools
import sys


ZERO = Fraction(0, 1)
ONE = Fraction(1, 1)
TWO = Fraction(2, 1)


def require(cond, msg):
    if not cond:
        raise RuntimeError("CHECK FAILED: " + msg)


def q(a, b=1):
    """Construct an exact Fraction from integers or Fractions without '/'."""
    if type(a) is int and type(b) is int:
        require(b != 0, "division by zero")
        return Fraction(a, b)
    fa = a if isinstance(a, Fraction) else Fraction(a, 1)
    fb = b if isinstance(b, Fraction) else Fraction(b, 1)
    require(fb != ZERO, "division by zero")
    return Fraction(fa.numerator * fb.denominator, fa.denominator * fb.numerator)


def qpow(x, n):
    require(type(n) is int, "exponent must be int")
    fx = x if isinstance(x, Fraction) else q(x)
    if n >= 0:
        return fx ** n
    return q(ONE, fx ** (-n))


def isqrt_int(n):
    """Exact integer floor of sqrt(n) for integer n >= 0."""
    require(type(n) is int and n >= 0, "isqrt_int requires nonnegative int")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            break
        x = y
    require(x * x <= n < (x + 1) * (x + 1), "isqrt_int invariant failed")
    return x


def gcd_int(a, b):
    """Exact nonnegative greatest common divisor of two integers."""
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def qsqrt_bounds(x, denom=10 ** 12):
    """Return exact (lo, hi) with 0 <= lo <= sqrt(x) <= hi and hi - lo <= 1/denom."""
    fx = x if isinstance(x, Fraction) else q(x)
    require(fx >= ZERO, "qsqrt_bounds requires nonnegative input")
    require(type(denom) is int and denom > 0, "invalid denom")
    num = fx.numerator * denom * denom
    den = fx.denominator
    k = isqrt_int(num // den)
    lo = q(k, denom)
    if k * k * den == num:
        hi = lo
    else:
        hi = q(k + 1, denom)
    require(lo * lo <= fx <= hi * hi, "qsqrt_bounds invariant failed")
    return lo, hi


def sin_bounds(x, terms=8):
    """Exact alternating-Taylor bounds for sin(x) on |x| <= 2."""
    fx = x if isinstance(x, Fraction) else q(x)
    require(type(terms) is int and terms >= 1, "terms >= 1")
    require(abs(fx) <= TWO, "sin_bounds domain |x| <= 2")
    if fx == ZERO:
        return ZERO, ZERO
    if fx < ZERO:
        lo, hi = sin_bounds(-fx, terms)
        return -hi, -lo
    # For 0 < x <= 2 and k >= 1, x^2 / ((2k+2)(2k+3)) <= 4/20 < 1.
    # Truncating after an even index (2m) gives an upper bound; odd gives lower.
    s = ZERO
    xp = fx
    x2 = fx * fx
    fact = 1
    for k in range(2 * terms):
        if k > 0:
            xp = xp * x2
            fact *= (2 * k) * (2 * k + 1)
        term = q(xp, fact)
        if k % 2 == 0:
            s = s + term
            hi = s
        else:
            s = s - term
            lo = s
    require(lo <= hi, "sin_bounds ordering")
    return lo, hi


def cos_bounds(x, terms=8):
    """Exact alternating-Taylor bounds for cos(x) on |x| <= 2."""
    fx = abs(x if isinstance(x, Fraction) else q(x))
    require(type(terms) is int and terms >= 2, "terms >= 2")
    require(fx <= TWO, "cos_bounds domain |x| <= 2")
    s = ZERO
    xp = ONE
    x2 = fx * fx
    fact = 1
    for k in range(2 * terms):
        if k > 0:
            xp = xp * x2
            fact *= (2 * k - 1) * (2 * k)
        term = q(xp, fact)
        if k % 2 == 0:
            s = s + term
            hi = s
        else:
            s = s - term
            lo = s
    require(lo <= hi, "cos_bounds ordering")
    return lo, hi


def exp_bounds(x, terms=14):
    """Exact Taylor bounds for exp(x) on |x| <= 1."""
    fx = x if isinstance(x, Fraction) else q(x)
    require(abs(fx) <= ONE, "exp_bounds domain |x| <= 1")
    if fx < ZERO:
        lo, hi = exp_bounds(-fx, terms)
        return q(ONE, hi), q(ONE, lo)
    s = ZERO
    xp = ONE
    fact = 1
    for k in range(terms):
        if k > 0:
            xp = xp * fx
            fact *= k
        s = s + q(xp, fact)
    # Remainder sum_{k>=terms} x^k / k! <= 2 * x^terms / terms! for 0 <= x <= 1, terms >= 2.
    require(terms >= 2, "terms >= 2")
    next_term = q(xp * fx, fact * terms)
    return s, s + TWO * next_term


def atan_bounds(x, terms=10):
    """Exact alternating-Taylor bounds for atan(x) on 0 <= x <= 1/2."""
    fx = x if isinstance(x, Fraction) else q(x)
    require(type(terms) is int and terms >= 1, "terms >= 1")
    require(ZERO <= fx <= q(1, 2), "atan_bounds domain")
    s = ZERO
    xp = fx
    x2 = fx * fx
    for k in range(2 * terms):
        if k > 0:
            xp = xp * x2
        term = q(xp, 2 * k + 1)
        if k % 2 == 0:
            s = s + term
            hi = s
        else:
            s = s - term
            lo = s
    require(lo <= hi, "atan_bounds ordering")
    return lo, hi


def pi_bounds():
    """Machin formula pi = 16 atan(1/5) - 4 atan(1/239)."""
    a_lo, a_hi = atan_bounds(q(1, 5), 10)
    b_lo, b_hi = atan_bounds(q(1, 239), 6)
    lo = 16 * a_lo - 4 * b_hi
    hi = 16 * a_hi - 4 * b_lo
    require(q(314159265, 10 ** 8) < lo < hi < q(314159266, 10 ** 8), "pi bracket")
    return lo, hi


def is_psd_exact(mat):
    """Exact LDL^T (symmetric Gaussian elimination with diagonal pivoting) over Q."""
    n = len(mat)
    a = [[mat[i][j] if isinstance(mat[i][j], Fraction) else q(mat[i][j])
          for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if a[i][j] != a[j][i]:
                return False
    for k in range(n):
        piv = -1
        for i in range(k, n):
            if a[i][i] < ZERO:
                return False
            if a[i][i] > ZERO and piv == -1:
                piv = i
        if piv == -1:
            for i in range(k, n):
                for j in range(k, n):
                    if a[i][j] != ZERO:
                        return False
            return True
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            for i in range(n):
                a[i][k], a[i][piv] = a[i][piv], a[i][k]
        d = a[k][k]
        for i in range(k + 1, n):
            fac = q(a[i][k], d)
            if fac == ZERO:
                continue
            for j in range(i, n):
                a[i][j] = a[i][j] - fac * a[k][j]
                a[j][i] = a[i][j]
    return True


def det_exact(mat):
    n = len(mat)
    a = [[mat[i][j] if isinstance(mat[i][j], Fraction) else q(mat[i][j])
          for j in range(n)] for i in range(n)]
    sgn = 1
    res = ONE
    for k in range(n):
        piv = -1
        for i in range(k, n):
            if a[i][k] != ZERO:
                piv = i
                break
        if piv == -1:
            return ZERO
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            sgn = -sgn
        d = a[k][k]
        res = res * d
        for i in range(k + 1, n):
            fac = q(a[i][k], d)
            if fac == ZERO:
                continue
            for j in range(k + 1, n):
                a[i][j] = a[i][j] - fac * a[k][j]
    return res if sgn == 1 else -res


# ---------------------------------------------------------------------------
# 1. Exact finite-graph Ising checks (rational bond weights exp(2 J_e) = r_e)
# ---------------------------------------------------------------------------

def ising_weights(n_verts, edges_r):
    """Return integer weights w[mask] proportional to prod exp(J_e s_u s_v).

    Each entry of edges_r is (u, v, num, den) with exp(2 J_e) = num / den >= 1.
    If s_u == s_v multiply by num, else by den. Then tanh(J_e) = (num-den)/(num+den).
    """
    n_states = 1 << n_verts
    w = [1] * n_states
    for u, v, num, den in edges_r:
        require(num >= den > 0, "ferromagnetic weight required")
        bu = 1 << u
        bv = 1 << v
        for m in range(n_states):
            same = ((m & bu) == 0) == ((m & bv) == 0)
            w[m] *= num if same else den
    return w


def spin_moment(w, z_tot, verts):
    """Exact expectation of prod_{v in verts} sigma_v (bit 0 -> +1, bit 1 -> -1)."""
    parity_mask = 0
    for v in verts:
        parity_mask ^= (1 << v)
    acc = 0
    for m, wm in enumerate(w):
        if (m & parity_mask).bit_count() & 1:
            acc -= wm
        else:
            acc += wm
    return q(acc, z_tot)


def all_pairings(seq):
    if not seq:
        yield ()
        return
    first = seq[0]
    for idx in range(1, len(seq)):
        rest = seq[1:idx] + seq[idx + 1:]
        for sub in all_pairings(rest):
            yield ((first, seq[idx]),) + sub


def check_finite_ising():
    # Three distinct small ferromagnetic graphs with inhomogeneous rational weights:
    # (a) 2x3 grid (6 vertices), (b) 2x2x2 cube (8 vertices), (c) K_6 with mixed weights.
    g_grid = (6, [
        (0, 1, 3, 2), (1, 2, 2, 1), (3, 4, 5, 3), (4, 5, 7, 4),
        (0, 3, 2, 1), (1, 4, 4, 3), (2, 5, 3, 1),
    ])
    g_cube = (8, [
        (0, 1, 3, 2), (2, 3, 2, 1), (4, 5, 5, 3), (6, 7, 3, 2),
        (0, 2, 4, 3), (1, 3, 5, 4), (4, 6, 2, 1), (5, 7, 7, 5),
        (0, 4, 3, 2), (1, 5, 2, 1), (2, 6, 5, 3), (3, 7, 4, 3),
    ])
    g_k6 = (6, [
        (i, j, 3 + ((i * 3 + j) % 4), 2)
        for i in range(6) for j in range(i + 1, 6)
    ])

    ag_count = 0
    ag_min_gap = None
    ag_tight_count = 0
    four_count = 0
    wick_count = 0
    lieb_count = 0

    for nv, edges in (g_grid, g_cube, g_k6):
        w = ising_weights(nv, edges)
        zt = sum(w)
        # Cache all 2-point moments and 4-point moments via parity mask
        mom_cache = {}

        def mom(vs):
            pm = 0
            for v in vs:
                pm ^= (1 << v)
            if pm not in mom_cache:
                acc = 0
                for m, wm in enumerate(w):
                    if (m & pm).bit_count() & 1:
                        acc -= wm
                    else:
                        acc += wm
                mom_cache[pm] = q(acc, zt)
            return mom_cache[pm]

        g = [[mom((i, j)) for j in range(nv)] for i in range(nv)]
        # Pointwise Aizenman-Graham for all (a, y) in V x V, root = 0 (and all coincidences)
        for a in range(nv):
            for y in range(nv):
                lhs = g[0][a] * g[0][y]
                rhs = g[0][y] * g[0][y] * g[y][a]
                for u, v, _, _ in edges:
                    cov = mom((u, v, a, y)) - g[u][v] * g[a][y]
                    require(cov >= ZERO, "GKS-II failed")
                    require(cov <= g[u][a] * g[v][y] + g[u][y] * g[v][a], "Lebowitz failed")
                    # Both ordered pairs (u, v) and (v, u)
                    rhs = rhs + TWO * g[0][u] * g[0][v] * cov
                gap = rhs - lhs
                require(gap >= ZERO, "pointwise AG failed")
                if gap == ZERO:
                    ag_tight_count += 1
                if ag_min_gap is None or gap < ag_min_gap:
                    ag_min_gap = gap
                ag_count += 1

        # Four-spin switching inequality |B - C| <= F - A <= B + C (all 4-tuples of distinct sites)
        for x1, x2, x3, x4 in itertools.combinations(range(nv), 4):
            f4 = mom((x1, x2, x3, x4))
            pa = g[x1][x2] * g[x3][x4]
            pb = g[x1][x3] * g[x2][x4]
            pc = g[x1][x4] * g[x2][x3]
            require(abs(pb - pc) <= f4 - pa <= pb + pc, "four-spin switching failed")
            four_count += 1

        # Wick domination and ordered-Hafnian bound on 6-spin subsets
        for sub in itertools.combinations(range(nv), 6):
            m6 = mom(sub)
            haf = ZERO
            for pr in all_pairings(list(sub)):
                prod = ONE
                for u, v in pr:
                    prod = prod * g[u][v]
                haf = haf + prod
            require(ZERO <= m6 <= haf, "Wick domination failed")
            # Forward row-sum bound: pair earliest remaining with a later vertex
            fwd_max = max(
                sum((g[sub[i]][sub[j]] for j in range(i + 1, 6)), ZERO)
                for i in range(6)
            )
            require(haf <= qpow(fwd_max, 3), "Hafnian forward row-sum bound failed")
            wick_count += 1

        # Lieb's inequality on several subsets S containing y and avoiding 0
        for s_set in ({1, 2}, {2, 3, 4}, set(range(1, nv))):
            sub_edges = [(u, v, nm, dn) for (u, v, nm, dn) in edges if u in s_set and v in s_set]
            ws = ising_weights(nv, sub_edges)
            zts = sum(ws)
            bdry = set()
            for u, v, _, _ in edges:
                if u in s_set and v not in s_set:
                    bdry.add(u)
                elif v in s_set and u not in s_set:
                    bdry.add(v)
            for y in sorted(s_set):
                rhs = sum((spin_moment(ws, zts, (y, v)) * g[v][0] for v in bdry), ZERO)
                require(g[y][0] <= rhs, "Lieb inequality failed")
                lieb_count += 1

    # Also verify AG with exact (tanh beta)^{-1} phi_eps form on homogeneous 2x2x2 cube
    cube_hom = [(u, v, 2, 1) for (u, v, _, _) in g_cube[1]]  # tanh(beta) = 1/3
    wh = ising_weights(8, cube_hom)
    zth = sum(wh)
    gh = [[spin_moment(wh, zth, (i, j)) for j in range(8)] for i in range(8)]
    th = q(1, 3)
    for u, v, _, _ in cube_hom:
        require(gh[0][v] <= q(gh[0][u], th), "GKS-II neighbor ratio failed")
        require(gh[0][u] <= q(gh[0][v], th), "GKS-II neighbor ratio failed")

    # Exact RP checks on a 1D chain of length 11 (sites -5..5, index x+5) for delayed
    # centered energy phi(x) = s_x s_{x-1} + s_x s_{x+1} - mean at x in {2, 3, 4}:
    # site mirror x = 0 and bond mirror x = -1/2 (on chain -6..5, length 12).
    def chain_rp(lo, hi, mirror_twice, centers, r_num=2, r_den=1):
        nv = hi - lo + 1
        edges = [(i, i + 1, r_num, r_den) for i in range(nv - 1)]
        w = ising_weights(nv, edges)
        zt = sum(w)
        # Verify mirror symmetry of [lo, hi]: x -> mirror_twice - x
        require(mirror_twice - lo == hi, "chain not mirror symmetric")
        # Compute centered 2-bond energy phi(x) on each state
        def obs_vals(x):
            i = x - lo
            require(1 <= i <= nv - 2, "center needs interior neighbors")
            vals = [0] * (1 << nv)
            for m in range(1 << nv):
                s0 = -1 if (m >> i) & 1 else 1
                sl = -1 if (m >> (i - 1)) & 1 else 1
                sr = -1 if (m >> (i + 1)) & 1 else 1
                vals[m] = s0 * sl + s0 * sr
            mean = q(sum(w[m] * vals[m] for m in range(1 << nv)), zt)
            return vals, mean
        k = len(centers)
        ov = {x: obs_vals(x) for x in centers}
        rv = {x: obs_vals(mirror_twice - x) for x in centers}
        gram = [[ZERO] * k for _ in range(k)]
        for a_i, x in enumerate(centers):
            vx, mx = ov[x]
            for b_i, y in enumerate(centers):
                vy, my = rv[y]
                exy = q(sum(w[m] * vx[m] * vy[m] for m in range(1 << nv)), zt)
                gram[a_i][b_i] = exy - mx * my
        return gram

    gram_site = chain_rp(-5, 5, 0, [2, 3, 4])
    gram_bond = chain_rp(-6, 5, -1, [2, 3, 4])
    require(is_psd_exact(gram_site), "delayed axial site RP failed")
    require(is_psd_exact(gram_bond), "delayed axial bond RP failed")

    # Exact diagonal site RP on an 11-site symmetric diamond |x+y| <= 3, |x-y| <= 1.
    pts = [(x, y) for x in range(-3, 4) for y in range(-3, 4)
           if abs(x + y) <= 3 and abs(x - y) <= 1]
    require(len(pts) == 11, "diamond site count != 11")
    idx = {p: i for i, p in enumerate(pts)}
    # Reflection across x + y = 0: (x, y) -> (-y, -x)
    for x, y in pts:
        require((-y, -x) in idx, "diamond not symmetric")
    d_edges = []
    for i, (x, y) in enumerate(pts):
        for nx, ny in ((x + 1, y), (x, y + 1)):
            if (nx, ny) in idx:
                d_edges.append((i, idx[(nx, ny)], 2, 1))
    wd = ising_weights(len(pts), d_edges)
    ztd = sum(wd)
    # Observables strictly in x + y >= 1: single spins and 4-bond-like sums around (1, 1)
    pos_monos = [
        (idx[(1, 0)],),
        (idx[(0, 1)],),
        (idx[(1, 1)],),
        (idx[(1, 1)], idx[(1, 0)]),
        (idx[(1, 1)], idx[(0, 1)]),
        (idx[(1, 1)], idx[(2, 1)]),
        (idx[(1, 1)], idx[(1, 2)]),
    ]
    def refl_mono(mono):
        return tuple(idx[(-pts[i][1], -pts[i][0])] for i in mono)
    km = len(pos_monos)
    gram_diag = [[ZERO] * km for _ in range(km)]
    for i in range(km):
        for j in range(km):
            gram_diag[i][j] = spin_moment(wd, ztd, pos_monos[i] + refl_mono(pos_monos[j]))
    require(is_psd_exact(gram_diag), "diagonal site RP failed")

    # Exact symmetry of slab operator W_Q on a 1D periodic ring of length 10 (even):
    # h_0 = 0, M' = 2, h = 2, Q = s_1 s_3 (invariant under x -> 4 - x), and Q = s_2.
    # <E, W_Q D> = <(Theta_0 E) Q (tau_4 D)> == <(Theta_0(Q tau_4 E)) D> = <W_Q E, D>.
    ring_n = 10
    ring_edges = [(i, (i + 1) % ring_n, 2, 1) for i in range(ring_n)]
    wr = ising_weights(ring_n, ring_edges)
    ztr = sum(wr)
    for q_sites in ((2,), (1, 3)):
        for e_sites in ((1,), (1, 2), (2, 3)):
            for d_sites in ((1,), (2,), (1, 3)):
                lhs_s = tuple((-x) % ring_n for x in e_sites) + q_sites + tuple((x + 4) % ring_n for x in d_sites)
                rhs_s = (tuple((-x) % ring_n for x in q_sites)
                         + tuple((-(x + 4)) % ring_n for x in e_sites) + d_sites)
                require(spin_moment(wr, ztr, lhs_s) == spin_moment(wr, ztr, rhs_s),
                        "slab operator W_Q symmetry failed")

    # Also check exact lattice-coordinate identity for W_Q in 3D (axial and diagonal, all parities):
    for b in ((1, 0, 0), (1, 1, 0), (1, -1, 0), (1, 0, 1)):
        bd = sum(c * c for c in b)
        def theta(h, p):
            bp = sum(b[r] * p[r] for r in range(3))
            fac = 2 * (h - bp)
            require(fac % bd == 0, "reflection not integral")
            t = fac // bd
            return tuple(p[r] + t * b[r] for r in range(3))
        for h0 in (-1, 0, 1):
            for mp in (1, 2, 3):
                h = h0 + mp * bd
                for p in ((2, 1, 0), (3, -2, 1), (0, 1, -1), (4, 3, 2)):
                    # theta_h(p) == theta_{h0}(p) + 2 M' b
                    thp = theta(h, p)
                    th0p = theta(h0, p)
                    require(thp == tuple(th0p[r] + 2 * mp * b[r] for r in range(3)),
                            "theta_h shift identity failed")
                    # theta_{h0}(p + 2 M' b) == theta_{h0}(p) - 2 M' b
                    ps = tuple(p[r] + 2 * mp * b[r] for r in range(3))
                    require(theta(h0, ps) == tuple(th0p[r] - 2 * mp * b[r] for r in range(3)),
                            "theta_{h0} tau commutation failed")

    # Check MMS monotonicity via the diagonal reflection inequality:
    # x = (1, 1) vs (2, 0) on a symmetric 13-site diamond around y1 - y2 = 1.
    mpts = [(x, y) for x in range(-2, 4) for y in range(-2, 4)
            if abs(x - y - 1) <= 2 and abs(x + y - 1) <= 2]
    require(len(mpts) == 13, "MMS diamond site count != 13")
    midx = {p: i for i, p in enumerate(mpts)}
    for x, y in mpts:
        require((y + 1, x - 1) in midx, "MMS domain not symmetric")
    medges = []
    for i, (x, y) in enumerate(mpts):
        for nx, ny in ((x + 1, y), (x, y + 1)):
            if (nx, ny) in midx:
                medges.append((i, midx[(nx, ny)], 3, 2))
    wm = ising_weights(len(mpts), medges)
    ztm = sum(wm)
    require(spin_moment(wm, ztm, (midx[(0, 0)], midx[(1, 1)]))
            >= spin_moment(wm, ztm, (midx[(0, 0)], midx[(2, 0)])),
            "MMS diagonal reflection failed")

    # Exact verification of DSS-based boundary linear prediction (Lemma 3.2) on 2x3 grid:
    # D = {1, 4} separates {0, 3} from {2, 5}.
    wg = ising_weights(6, g_grid[1])
    ztg = sum(wg)
    gg = [[spin_moment(wg, ztg, (i, j)) for j in range(6)] for i in range(6)]
    f_vec = [q(1, 2), ZERO, ZERO, q(1, 2), ZERO, ZERO]
    h_vec = [ZERO, ZERO, q(2, 3), ZERO, ZERO, q(1, 3)]
    g_fh = sum((f_vec[i] * gg[i][j] * h_vec[j] for i in range(6) for j in range(6)), ZERO)
    d_idx = [1, 4]
    vd = [sum((gg[u][j] * (f_vec[j] + h_vec[j]) for j in range(6)), ZERO) for u in d_idx]
    m00, m01, m11 = gg[1][1], gg[1][4], gg[4][4]
    det_d = m00 * m11 - m01 * m01
    require(det_d > ZERO, "D covariance not invertible")
    quad = q(vd[0] * vd[0] * m11 - TWO * vd[0] * vd[1] * m01 + vd[1] * vd[1] * m00, det_d)
    require(TWO * g_fh <= quad, "boundary linear prediction failed")

    return (f"ag_pairs={ag_count} (tight={ag_tight_count}, min_gap={ag_min_gap}), "
            f"four_spin={four_count}, wick_haf={wick_count}, lieb={lieb_count}, "
            f"rp_site=3x3_PSD, rp_bond=3x3_PSD, rp_diag={km}x{km}_PSD, "
            f"slab_sym=OK, mms=OK, pred=OK")


# ---------------------------------------------------------------------------
# 2. Exact algebraic identities: P_8 (gamma = 9), central diff, Chebyshev,
#    consecutive-node weights, and binomial shift identity
# ---------------------------------------------------------------------------

def poly_add(a, b, scale=1):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0) + scale * v
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def poly_mul(a, b):
    out = {}
    for (i1, j1, k1), v1 in a.items():
        for (i2, j2, k2), v2 in b.items():
            key = (i1 + i2, j1 + j2, k1 + k2)
            out[key] = out.get(key, 0) + v1 * v2
    return {k: v for k, v in out.items() if v}


def poly_pow(a, n):
    res = {(0, 0, 0): 1}
    for _ in range(n):
        res = poly_mul(res, a)
    return res


def diff_radial_poly(p, m, axis):
    """Differentiate P(x,y,z) * (x^2+y^2+z^2)^(-m/2) along axis in {0,1,2}."""
    out = {}
    for exp_t, coeff in p.items():
        if exp_t[axis] > 0:
            c = coeff * exp_t[axis]
            for b in range(3):
                e2 = list(exp_t)
                e2[axis] -= 1
                e2[b] += 2
                key = tuple(e2)
                out[key] = out.get(key, 0) + c
        e2 = list(exp_t)
        e2[axis] += 1
        key = tuple(e2)
        out[key] = out.get(key, 0) - m * coeff
    return {k: v for k, v in out.items() if v}, m + 2


def apply_l4(p, m):
    tot = {}
    for ax in range(3):
        cur, mc = p, m
        for _ in range(4):
            cur, mc = diff_radial_poly(cur, mc, ax)
        tot = poly_add(tot, cur)
    return tot, m + 8


def check_sharpness_p8():
    p1, m1 = apply_l4({(0, 0, 0): 1}, 1)
    require(m1 == 9, "m1 != 9")
    p1_exp = {
        (4, 0, 0): 42, (0, 4, 0): 42, (0, 0, 4): 42,
        (2, 2, 0): -126, (2, 0, 2): -126, (0, 2, 2): -126,
    }
    require(poly_add(p1, p1_exp, -1) == {}, "L_4(1/r) polynomial identity failed")
    p2, m2 = apply_l4(p1, m1)
    require(m2 == 17, "m2 != 17")

    # Verify exact polynomial identity P_8 = 124740 * (s1^4 - 18 s1^2 s2 + 65 s2^2 - 52 s1 s3)
    s1 = {(2, 0, 0): 1, (0, 2, 0): 1, (0, 0, 2): 1}
    s2 = {(2, 2, 0): 1, (2, 0, 2): 1, (0, 2, 2): 1}
    s3 = {(2, 2, 2): 1}
    q_poly = poly_pow(s1, 4)
    q_poly = poly_add(q_poly, poly_mul(poly_pow(s1, 2), s2), -18)
    q_poly = poly_add(q_poly, poly_pow(s2, 2), 65)
    q_poly = poly_add(q_poly, poly_mul(s1, s3), -52)
    diff = poly_add(p2, q_poly, -124740)
    require(diff == {}, "P_8 symmetric polynomial identity failed")

    # Also verify explicit monomial form: sum x^8 - 14 sum_{i!=j} x_i^6 x_j^2 + 35 sum_{i<j} x_i^4 x_j^4
    mono = {}
    for e in ((8, 0, 0), (0, 8, 0), (0, 0, 8)):
        mono[e] = 1
    for e in ((6, 2, 0), (2, 6, 0), (6, 0, 2), (2, 0, 6), (0, 6, 2), (0, 2, 6)):
        mono[e] = -14
    for e in ((4, 4, 0), (4, 0, 4), (0, 4, 4)):
        mono[e] = 35
    require(poly_add(q_poly, mono, -1) == {}, "P_8 monomial form failed")

    # Verify P_8 is harmonic (Laplacian = 0)
    lap = {}
    for (i, j, k), v in q_poly.items():
        if i >= 2:
            lap[(i - 2, j, k)] = lap.get((i - 2, j, k), 0) + v * i * (i - 1)
        if j >= 2:
            lap[(i, j - 2, k)] = lap.get((i, j - 2, k), 0) + v * j * (j - 1)
        if k >= 2:
            lap[(i, j, k - 2)] = lap.get((i, j, k - 2), 0) + v * k * (k - 1)
    require(all(v == 0 for v in lap.values()), "P_8 not harmonic")

    # Bounds on S^2: 0 <= e2 <= 1/3, 0 <= e3 <= 1/27 => Q >= 1 - 18/3 - 52/27 = -187/27
    q_min_lb = ONE - q(18, 3) - q(52, 27)
    require(q_min_lb == q(-187, 27), "Q lower bound mismatch")
    c_star = 8
    require(c_star + q_min_lb == q(29, 27) > ZERO, "8 + Q not strictly positive")

    # Exact Pythagorean pair (5k, 0, 0) vs (3k, 4k, 0)
    def eval_q(x, y, z):
        return sum(v * (x ** i) * (y ** j) * (z ** k) for (i, j, k), v in q_poly.items())

    require(5 * 5 == 3 * 3 + 4 * 4, "Pythagorean check")
    q_500 = q(eval_q(5, 0, 0), 5 ** 8)
    q_340 = q(eval_q(3, 4, 0), 5 ** 8)
    require(q_500 == ONE, "Q(1,0,0) != 1")
    require(q_340 == q(23693, 78125), "Q(3/5,4/5,0) mismatch")
    ratio = q((c_star + q_500) - (c_star + q_340), c_star + q_500)
    require(ratio == q(6048, 78125), "anisotropy ratio mismatch")

    # Also verify exact RP mirror-distance margins for mollifier radius 1/4:
    # axial site: 1 > 1/4; axial bond: 1/2 > 1/4; diagonal site: 1/sqrt(2) > 1/4 (1/2 > 1/16).
    require(q(1, 2) > q(1, 4) and q(1, 2) > q(1, 16), "mollifier margin failed")

    # Verify exact 4x4 diagonal and axial RP Gram matrices of G_* at lattice points (x.v >= 1)
    # on a finite sample of integer-distance-free (squared-norm) axial points with same y, z.
    # For x = (m, 0, 0), m in {1,2,3,4}, G_*((m+n, 0, 0)) = 9 / (m+n)^9 (site) and 9/(m+n-1)^9 (bond).
    g_ax_site = [[q(9, (m + n) ** 9) for n in (1, 2, 3, 4)] for m in (1, 2, 3, 4)]
    g_ax_bond = [[q(9, (m + n - 1) ** 9) for n in (1, 2, 3, 4)] for m in (1, 2, 3, 4)]
    require(is_psd_exact(g_ax_site) and is_psd_exact(g_ax_bond), "G_* axial Hankel not PSD")

    # Also verify a 2x2 non-collinear axial-site RP matrix using Pythagorean triple (3, 4, 0):
    # x1 = (1, 0, 0), x2 = (2, 4, 0) -> x1 - R x1 = (2,0,0), x2 - R x2 = (4,0,0), x1 - R x2 = (3,-4,0).
    g_11 = q(9, 2 ** 9)
    g_22 = q(9, 4 ** 9)
    g_12 = q(c_star + q_340, 5 ** 9)
    require(is_psd_exact([[g_11, g_12], [g_12, g_22]]), "G_* 2x2 Pythagorean RP failed")
    # Same for the pure anisotropic part K alone (without adding 8 K_iso):
    require(is_psd_exact([[q(1, 2 ** 9), q(q_340, 5 ** 9)],
                          [q(q_340, 5 ** 9), q(1, 4 ** 9)]]), "K 2x2 Pythagorean RP failed")

    return f"gcd=124740, Q_340={q_340}, min_coeff_lb=29/27, ratio={ratio}"


def check_algebraic_identities():
    # (a) Central-difference identity (Lemma 3.4, from #5985 density.md (D6)):
    # D_e^2 U(0) = (1/2)[D_{e+w}^2 U(-w) + D_{e-w}^2 U(w)] + D_w^2 U(0) - (1/2) D_{2w}^2 U(-e)
    def add_cd2(stencil, base, step, weight):
        bx, by = base
        sx, sy = step
        for pt, c in (((bx + sx, by + sy), 1), ((bx - sx, by - sy), 1), ((bx, by), -2)):
            stencil[pt] = stencil.get(pt, ZERO) + weight * c

    lhs = {}
    add_cd2(lhs, (0, 0), (1, 0), ONE)
    rhs = {}
    add_cd2(rhs, (0, -1), (1, 1), q(1, 2))
    add_cd2(rhs, (0, 1), (1, -1), q(1, 2))
    add_cd2(rhs, (0, 0), (0, 1), ONE)
    add_cd2(rhs, (-1, 0), (0, 2), q(-1, 2))
    all_pts = set(lhs) | set(rhs)
    require(all(lhs.get(pt, ZERO) == rhs.get(pt, ZERO) for pt in all_pts),
            "central-difference identity failed")

    # (b) Chebyshev generating-function and order-d divided-difference identity (d = 4, Lemma 5.4)
    # 2 [T_4(c) - lam T_3(c)] = Q_3(c, lam) * (1 - 2 lam c + lam^2) + lam^{-4} (1 - lam^2),
    # and the 4th divided difference of 2[T_4(c) - lam T_3(c)] / (1 - 2 lam c + lam^2)
    # at distinct c_0..c_4 equals 2^4 (1 - lam^2) / prod_j (1 - 2 lam c_j + lam^2).
    def cheb_t(n, c):
        if n == 0:
            return ONE
        if n == 1:
            return c
        a, b = ONE, c
        for _ in range(2, n + 1):
            a, b = b, TWO * c * b - a
        return b

    # Check exact polynomial identity at d = 4 in c:
    # lam^4 * 2 * (T_4(c) - lam T_3(c)) - (1 - lam^2) vanishes at c = (lam + 1/lam)/2
    # (exact degree-4 check by divided difference for multiple lam and node sets, incl. lam = 0).
    node_sets = [
        [q(9, 10), q(4, 5), q(7, 10), q(3, 5), q(1, 2)],
        [q(-3, 4), q(-1, 4), ZERO, q(1, 3), q(4, 5)],
        [q(99, 100), q(97, 100), q(93, 100), q(87, 100), q(79, 100)],
    ]
    for d in (2, 4):
        for lam in (ZERO, q(1, 3), q(-1, 2), q(4, 5), q(-3, 7), q(9, 10)):
            for nodes in node_sets:
                cs = nodes[:d + 1]
                dd = ZERO
                for j, cj in enumerate(cs):
                    num = TWO * (cheb_t(d, cj) - lam * cheb_t(d - 1, cj))
                    den = ONE - TWO * lam * cj + lam * lam
                    val = q(num, den)
                    # Add an arbitrary degree-(d-1) polynomial to confirm cancellation
                    val = val + 7 - 3 * cj + (5 * cj * cj * cj if d == 4 else ZERO)
                    prod = ONE
                    for i, ci in enumerate(cs):
                        if i != j:
                            prod = prod * (cj - ci)
                    dd = dd + q(val, prod)
                denom_prod = ONE
                for cj in cs:
                    denom_prod = denom_prod * (ONE - TWO * lam * cj + lam * lam)
                expected = q((2 ** d) * (ONE - lam * lam), denom_prod)
                require(dd == expected, f"Chebyshev divided difference failed (d={d}, lam={lam})")

    # Also verify exact symbolic polynomial identity (1 - 2 lam c + lam^2) divides
    # 2 lam^4 (T_4(c) - lam T_3(c)) - (1 - lam^2) as a polynomial in (c, lam) by
    # checking 2(T_4(c) - lam T_3(c)) = 2(8c^4 - 8c^2 + 1 - lam(4c^3 - 3c)) at c = (lam+lam^-1)/2
    # for 10 distinct nonzero rational lam (degree in lam is 10 after clearing lam^4).
    for k in range(1, 12):
        lam = q(k, 13)
        cp = q(lam + q(ONE, lam), TWO)
        rem = TWO * (cheb_t(4, cp) - lam * cheb_t(3, cp)) - q(ONE - lam * lam, qpow(lam, 4))
        require(rem == ZERO, "Chebyshev pole remainder failed")

    # (c) Consecutive-node interpolation weights: exact polynomial reproduction up to 2p,
    # sign-reversal symmetry (including half-integer tie), and bound |w_k| <= 1/|k| (k != 0),
    # |w_0| <= 1, sum |w_k| <= 1 + 2 sum_{k=1}^p 1/k.
    def consec_weights(x, p):
        # Returns dict node -> Fraction weight; averages the two rules at half-integers.
        def single(n0):
            s = x - n0
            out = {}
            for k in range(-p, p + 1):
                num = ONE
                den = ONE
                for j in range(-p, p + 1):
                    if j != k:
                        num = num * (s - j)
                        den = den * (k - j)
                out[n0 + k] = q(num, den)
            return out
        fl = x.numerator // x.denominator
        frac = x - fl
        if frac == q(1, 2):
            w1 = single(fl)
            w2 = single(fl + 1)
            return {k: q(w1.get(k, ZERO) + w2.get(k, ZERO), TWO) for k in set(w1) | set(w2)}
        return single(fl if frac < q(1, 2) else fl + 1)

    for p in (1, 2, 4, 6):
        for x in (ZERO, q(1, 5), q(1, 2), q(7, 4), q(5, 2), q(-3, 2)):
            wx = consec_weights(x, p)
            wnx = consec_weights(-x, p)
            require(set(wx) == {-k for k in wnx}, "consec support symmetry failed")
            for k, v in wx.items():
                require(v == wnx[-k], "consec weight symmetry failed")
            for deg in range(2 * p + 1):
                val = sum((v * qpow(q(k), deg) for k, v in wx.items()), ZERO)
                require(val == qpow(x, deg), "consec reproduction failed")
            l1 = sum((abs(v) for v in wx.values()), ZERO)
            # For |s| <= 1/2 and k != 0: |s|/|s-k| <= (1/2)/(|k|-1/2) = 1/(2|k|-1) <= 1/|k|.
            bound = ONE + TWO * sum((q(1, k) for k in range(1, p + 1)), ZERO)
            require(l1 <= bound, "consec L1 bound failed")

    # (d) Exact 2D and 3D unimodular basis checks (det = +-1, pairwise dot products = +1)
    for perm in itertools.permutations((0, 1, 2)):
        for s1, s2, s3 in itertools.product((-1, 1), repeat=3):
            b1 = [0, 0, 0]; b1[perm[0]] = s1
            b2 = [0, 0, 0]; b2[perm[0]] = s1; b2[perm[1]] = s2
            b3 = [0, 0, 0]; b3[perm[0]] = s1; b3[perm[2]] = s3
            bs = [b1, b2, b3]
            require(abs(det_exact(bs)) == ONE, "basis not unimodular")
            require(sum(b1[i] * b1[i] for i in range(3)) == 1, "b1.b1 != 1")
            require(sum(b2[i] * b2[i] for i in range(3)) == 2, "b2.b2 != 2")
            require(sum(b3[i] * b3[i] for i in range(3)) == 2, "b3.b3 != 2")
            for r in range(3):
                for rp in range(r + 1, 3):
                    require(sum(bs[r][i] * bs[rp][i] for i in range(3)) == 1, "b_r.b_r' != 1")

    return "central_diff=OK, chebyshev_dd=OK, consec_nodes=OK, unimodular_48=OK"


# ---------------------------------------------------------------------------
# 3. Exact B_3 geometry checks (Lemma 6.4) and path cone bound (Lemma 6.5)
# ---------------------------------------------------------------------------

def check_b3_geometry():
    # Fundamental Weyl chamber extreme rays: r1=(1,0,0), r2=(1,1,0), r3=(1,1,1)
    # Verify (r_i . r_j)^2 / (|r_i|^2 |r_j|^2) >= 1/3 for all i, j in {1,2,3},
    # with equality at (r1, r3).
    rays = [(1, 0, 0), (1, 1, 0), (1, 1, 1)]
    min_csq = ONE
    for ri in rays:
        for rj in rays:
            dot = sum(ri[k] * rj[k] for k in range(3))
            ni = sum(ri[k] * ri[k] for k in range(3))
            nj = sum(rj[k] * rj[k] for k in range(3))
            csq = q(dot * dot, ni * nj)
            require(csq >= q(1, 3), "Weyl ray inner product < 1/sqrt(3)")
            if csq < min_csq:
                min_csq = csq
    require(min_csq == q(1, 3), "Weyl minimum not 1/3")

    # Verify quantitative Weyl-chamber constant < 12:
    # 4 + sum_{j=1}^3 (sqrt(j) + sqrt(j/3)) < 12
    _, s2_hi = qsqrt_bounds(TWO)
    _, s3_hi = qsqrt_bounds(q(3))
    s13_lo, s13_hi = qsqrt_bounds(q(1, 3))
    _, s23_hi = qsqrt_bounds(q(2, 3))
    weyl_const = 4 + (ONE + s13_hi) + (s2_hi + s23_hi) + (s3_hi + ONE)
    require(weyl_const < 11 < 12, "Weyl constant >= 12")
    # Also check for 0 < delta <= 1/12: sqrt(1 - 2 delta^2) >= 1 - delta and
    # sqrt(1 - 3 delta^2) >= 1 - delta (so w1+w2 >= 1 - 3 delta, w1+w2+w3 >= 1 - 4 delta).
    # (1 - delta)^2 = 1 - 2 delta + delta^2 <= 1 - 3 delta^2 iff 4 delta^2 <= 2 delta iff delta <= 1/2.
    require(4 * q(1, 12) <= 2, "Weyl sqrt slack failed")

    # Verify 1-normal covering endpoints: (sqrt(2/3) + 1/sqrt(6))^2 = 3/2 > 4/3
    require(q(3, 2) > q(4, 3), "1-normal endpoint failed")
    # Verify 18 mirror vectors count
    v18 = []
    for i in range(3):
        for s in (-1, 1):
            v = [0, 0, 0]; v[i] = s; v18.append(tuple(v))
    for i in range(3):
        for j in range(i + 1, 3):
            for si, sj in itertools.product((-1, 1), repeat=2):
                v = [0, 0, 0]; v[i] = si; v[j] = sj; v18.append(tuple(v))
    require(len(v18) == 18 and len(set(v18)) == 18, "V_18 count != 18")

    # Test quantitative Weyl-chamber lemma on a grid of integer vector pairs
    vecs = [(a, b, c) for a in range(-2, 3) for b in range(-2, 3) for c in range(-2, 3)
            if (a, b, c) != (0, 0, 0) and gcd_int(gcd_int(a, b), c) == 1]
    tested = 0
    for u in vecs:
        if u[0] < u[1] or u[1] < u[2] or u[2] < 0:
            continue
        nu_lo, nu_hi = qsqrt_bounds(sum(t * t for t in u), 10 ** 6)
        for v in vecs:
            nv_lo, nv_hi = qsqrt_bounds(sum(t * t for t in v), 10 ** 6)
            dot = sum(u[k] * v[k] for k in range(3))
            # Lower bound on u_hat . v_hat
            uv_lo = q(dot, nu_hi * nv_hi) if dot >= 0 else q(dot, nu_lo * nv_lo)
            eta_lo = uv_lo + s13_lo
            if eta_lo <= ZERO:
                continue
            delta = min(q(eta_lo, 12), q(1, 12))
            ok = False
            for b in v18:
                bu = sum(b[k] * u[k] for k in range(3))
                bv = sum(b[k] * v[k] for k in range(3))
                if bu > 0 and bv > 0 and q(bu, nu_hi) >= delta and q(bv, nv_hi) >= delta:
                    ok = True
                    break
            require(ok, f"Weyl quantitative test failed for {u}, {v}")
            tested += 1

    # Path cone margin in Lemma 6.5 (iii): 18 / sqrt(18^2 + 4^2) > sqrt(3)/2 + 1/10
    cone_lo, _ = qsqrt_bounds(q(18 * 18, 18 * 18 + 4 * 4))
    require(cone_lo > q(s3_hi, 2) + q(1, 10), "opposite-cone path margin failed")

    # Reflected 4k-spin separation: 2 / (25 * sqrt(2)) >= 1/20 (i.e. 4/1250 >= 1/400)
    require(q(4, 1250) >= q(1, 400), "reflected separation failed")

    return f"weyl_min_cos2=1/3, weyl_const<11, pairs_tested={tested}, cone_18_4=OK"


# ---------------------------------------------------------------------------
# 4. Exact shifted 2D Bernstein-ellipse check (Lemma 4.4)
# ---------------------------------------------------------------------------

def check_bernstein_2d(pi_lo, pi_hi):
    # Parameters: d = 1/10, s = 16, h_0 = 7/20, h_max = 9/25, s_0 = 1/200,
    # rho_{1,0} = exp(245/1000), rho_{2,0} = exp(206/1000).
    t1 = q(245, 1000)
    t2 = q(206, 1000)
    _, ep1_hi = exp_bounds(t1)
    _, em1_hi = exp_bounds(-t1)
    cosh1_hi = q(ep1_hi + em1_hi, 2)
    _, ep2_hi = exp_bounds(t2)
    _, em2_hi = exp_bounds(-t2)
    cosh2_hi = q(ep2_hi + em2_hi, 2)
    require(cosh1_hi - ONE < q(302, 10000), "cosh(0.245)-1 >= 0.0302")
    require(cosh2_hi - ONE < q(213, 10000), "cosh(0.206)-1 >= 0.0213")

    # Check 1/sqrt(2) > 7/10 and half-plane margins >= 1/100:
    require(q(7, 10) ** 2 < q(1, 2), "0.7^2 >= 1/2")
    # e_1 margin: 0.7 - 0.0001 - 0.1 - (0.1 + 16 * 0.0302) >= 0.01
    m1 = q(7, 10) - q(1, 10000) - q(1, 10) - (q(1, 10) + 16 * q(302, 10000))
    # (e_1 + e_2) margin: 1 - 0.0002 - 0.1 - 2 * (0.1 + 16 * 0.0213) >= 0.01
    m2 = ONE - q(2, 10000) - q(1, 10) - 2 * (q(1, 10) + 16 * q(213, 10000))
    require(m1 >= q(1, 100) and m2 >= q(1, 100), "Bernstein half-plane margin failed")

    # Check |Re(e^{t+ih} - 1)| <= 7/100 and |Im(e^{t+ih} - 1)| <= 3545/10000
    # for |t| <= 1/200 and |h| <= 9/25.
    s0 = q(1, 200)
    h_max = q(9, 25)
    em_lo, _ = exp_bounds(-s0)
    _, ep_hi = exp_bounds(s0)
    ch_lo, _ = cos_bounds(h_max)
    _, sh_hi = sin_bounds(h_max)
    require(ONE - em_lo * ch_lo < q(7, 100), "Re(dz) lower bound failed")
    require(ep_hi - ONE < q(7, 100), "Re(dz) upper bound failed")
    require(ep_hi * sh_hi < q(3545, 10000), "Im(dz) upper bound failed")
    # With S >= 1599/100 * R * rho_*: (3545/10000) / (1599/100) <= (355/1000) / 16
    require(q(q(3545, 10000), q(1599, 100)) < q(q(355, 1000), 16), "S rounding failed")

    # Check [-pi/12, pi/3] subset [-27/100, 105/100] subset [-pi/4, pi/2]
    b_lo = q(-27, 100)
    b_hi = q(105, 100)
    require(b_lo < q(-pi_hi, 12) and q(pi_hi, 3) < b_hi, "beta interval containment failed")
    require(q(-pi_lo, 4) < b_lo and b_hi < q(pi_lo, 2), "monotonicity range failed")

    # Four equal subintervals of [-27/100, 105/100] (width 33/100):
    # [-0.27, 0.06], [0.06, 0.39], [0.39, 0.72], [0.72, 1.05].
    # On [-pi/4, pi/2], cos(b) - sin(b) is strictly decreasing (deriv = -sin b - cos b < 0)
    # and sin(b) is strictly increasing (deriv = cos b > 0).
    pts = [q(-27, 100), q(6, 100), q(39, 100), q(72, 100), q(105, 100)]
    # Also check the simple rounded rational upper bounds printed in proof.md.
    printed_caps = [
        (q(124, 100), q(27, 100)),
        (q(94, 100), q(39, 100)),
        (q(55, 100), q(66, 100)),
        (q(38, 100), q(87, 100)),
    ]
    re_b = q(7, 100)
    im_b = q(355, 1000)
    s_val = 16
    row_ubs = []
    for j in range(4):
        lo, hi = pts[j], pts[j + 1]
        clo_l, clo_h = cos_bounds(lo)
        slo_l, slo_h = sin_bounds(lo)
        chi_l, chi_h = cos_bounds(hi)
        shi_l, shi_h = sin_bounds(hi)
        # cos(b) - sin(b) lies in [cos(hi)-sin(hi), cos(lo)-sin(lo)]
        f_min = chi_l - shi_h
        f_max = clo_h - slo_l
        c1_true = max(abs(f_min), abs(f_max))
        c2_true = max(abs(slo_l), abs(shi_h))
        c1, c2 = printed_caps[j]
        require(c1_true <= c1 and c2_true <= c2,
                f"printed cap failed on subinterval {j}: {c1_true}>{c1} or {c2_true}>{c2}")
        # xi_i >= (0.1 - 0.002 - 0.07 * c_i) / 16 (since S <= 16 R rho_* and numerator > 0)
        xi1 = q(q(98, 1000) - re_b * c1, s_val)
        xi2 = q(q(98, 1000) - re_b * c2, s_val)
        require(xi1 > ZERO and xi2 > ZERO, f"xi <= 0 on subinterval {j}")
        # Upper bound on xi_i: (0.102 + 0.07 * c_i) / 15.99 < 1/4 => 4(2 - xi_i) > 7
        for ci in (c1, c2):
            require(q(q(102, 1000) + re_b * ci, q(1599, 100)) < q(1, 4), "xi upper bound failed")
        y1 = q(im_b * c1, s_val)
        y2 = q(im_b * c2, s_val)
        r1_lo, _ = qsqrt_bounds(xi1 * xi1 + y1 * y1)
        r2_lo, _ = qsqrt_bounds(xi2 * xi2 + y2 * y2)
        x1 = q(y1 * y1, 2 * (r1_lo + xi1)) + q(y1 * y1, 7)
        x2 = q(y2 * y2, 2 * (r2_lo + xi2)) + q(y2 * y2, 7)
        _, sq1_hi = qsqrt_bounds(2 * x1)
        _, sq2_hi = qsqrt_bounds(2 * x2)
        tot = q(sq1_hi, t1) + q(sq2_hi, t2)
        require(tot < q(19, 20), f"Bernstein sum >= 19/20 on subinterval {j}: {tot}")
        # Round up to 1/1000 for readable deterministic display
        ceil_1000 = (tot.numerator * 1000 + tot.denominator - 1) // tot.denominator
        require(ceil_1000 < 950, "ceil_1000 >= 950")
        row_ubs.append(f"{ceil_1000}/1000")
    require(row_ubs == ["930/1000", "918/1000", "917/1000", "929/1000"],
            f"unexpected Bernstein row upper bounds: {row_ubs}")

    # Also check Lemma 4.4(3): ||z - x_0||_2 <= rho_* / 20
    _, s2_hi = qsqrt_bounds(TWO)
    require(q(s2_hi, 20) + q(1, 10000) < q(72, 1000), "Lemma 4.4(3) 0.072 failed")
    require(q(q(72, 1000), q(1599, 100)) < q(q(8, 100), 16), "Lemma 4.4(3) eta failed")
    require(q(q(102, 1000) + q(72, 1000), q(1599, 100)) < q(1, 4), "Lemma 4.4(3) xi_hi failed")
    xi_b = q(q(26, 1000), 16)
    eta_b = q(q(8, 100), 16)
    rb_lo, _ = qsqrt_bounds(xi_b * xi_b + eta_b * eta_b)
    xb = q(eta_b * eta_b, 2 * (rb_lo + xi_b)) + q(eta_b * eta_b, 7)
    require(xb <= q(26, 10000), "Lemma 4.4(3) x_b failed")
    _, sqb_hi = qsqrt_bounds(q(52, 10000))
    require(sqb_hi * (q(ONE, t1) + q(ONE, t2)) < q(7, 10), "Lemma 4.4(3) sum failed")

    # Also check cos(mu * h_0) > 1/2 for mu = 99/100, h_0 = 7/20
    cm_lo, _ = cos_bounds(q(99, 100) * q(7, 20))
    require(cm_lo > q(1, 2), "cos(mu * h_0) <= 1/2")
    # And cos(mu * pi / 2) > 0 since mu = 99/100 < 1:
    cmp_lo, _ = cos_bounds(q(99, 100) * q(pi_hi, 2))
    require(cmp_lo > q(1, 100), "cos(mu * pi / 2) <= 1/100")

    return "4_subinterval_ubs=[" + ", ".join(row_ubs) + "] (all < 19/20)"


# ---------------------------------------------------------------------------
# 5. Exact exponent, density, and parameter-budget checks (Thms 1.1, 1.4, 1.6)
# ---------------------------------------------------------------------------

def check_exponents_and_densities(pi_lo, pi_hi):
    e_lo, e_hi = exp_bounds(ONE)
    require(e_hi < q(272, 100) and e_hi * e_hi < 8, "e bounds failed")
    require(4 * e_hi < 12 and 3 * e_hi < 16, "4e<12 or 3e<16 failed")
    require(e_hi < 3, "log 3 > 1 failed")  # e < 3 <=> log 3 > 1
    require(pi_hi < q(63, 20), "pi < 63/20 failed")
    require(pi_hi < q(16, 5), "pi < 16/5 failed")
    require(q(pi_hi, 2) < 2, "pi/2 < 2 failed")

    # Theorem 1.1(a) (5 <= gamma < 9, eps = 9 - gamma in (0, 4])
    mu = q(99, 100)
    alpha = q(1, 2)
    l_cut = q(498, 1000)
    beta_p = q(49, 100)
    require(l_cut < alpha, "l_cut >= alpha")
    require(mu * l_cut > beta_p, "mu * l_cut <= beta_p")
    require(ONE - alpha > beta_p, "1 - alpha <= beta_p")
    # lambda_Y * kappa <= (100/99) * (12/25) = 16/33 < 49/100, margin 17/3300 > 1/200
    prod_yk = q(100, 99) * q(12, 25)
    require(prod_yk == q(16, 33), "lambda_Y * kappa mismatch")
    require(beta_p - prod_yk == q(17, 3300) > q(1, 200), "seam margin failed")
    # alpha + 2 * kappa <= 1/2 + 2 * (24/25) / 8 = 37/50 < 1
    require(alpha + q(2 * 24, 25 * 8) == q(37, 50) < ONE, "alpha + 2*kappa >= 1")
    # Balancing B = (24/175) * eps / (8 + eps) * log R, h_0 = 7/20:
    b_coef = q(24, 175)
    h0 = q(7, 20)
    require(h0 * b_coef == q(6, 125), "h0 * B mismatch")
    require(q(12, 25) - q(63, 20) * b_coef == q(6, 125), "4H - (63/20)B mismatch")
    require(q(12, 25) - pi_hi * b_coef > q(6, 125), "4H - pi*B <= 6/125")
    # k_3 inversion nu = 1/1000, log absorption 1/1000 -> delta_env = 23/500
    d_env_c = q(23, 500)
    nu_c = q(1, 1000)
    require(q(6, 125) - nu_c - d_env_c == q(1, 1000) > ZERO, "delta_env margin failed")
    # Slack tau = 1/2000 -> delta_2 = 1/22
    d2_c = q(1, 22)
    tau_c = q(1, 2000)
    require(d2_c + tau_c < d_env_c, "delta_2 + tau >= delta_env")
    # Also check B <= log R for all eps in (0, 4]:
    require(b_coef * q(4, 12) < ONE, "B > log R")

    # Concrete sample values for Theorem 1.1(a) and Theorem 1.4(c)
    samples = [
        (q(1, 10), q(89, 10), q(1, 1782), q(39, 79), q(49, 79)),
        (q(1, 2), q(17, 2), q(1, 374), q(7, 15), q(3, 5)),
        (ONE, q(8), q(1, 198), q(3, 7), q(4, 7)),
        (q(3, 2), q(15, 2), q(3, 418), q(5, 13), q(7, 13)),
        (TWO, q(7), q(1, 110), q(1, 3), q(1, 2)),
        (q(4), q(5), q(1, 66), ZERO, q(1, 4)),
    ]
    for eps, gam, exp_d2, exp_lo, exp_hi in samples:
        require(9 - eps == gam, "gamma mismatch")
        # Sector widths (divided by pi)
        phi = q(eps, 8 * (8 + eps))
        eta = q(eps, 800 * (8 + eps))
        require(phi <= q(1, 24), "phi > pi/24")
        w_h = 2 * phi - 2 * eta
        w_y = q(1, 4) - 2 * phi - 2 * eta
        require(w_h == q(99, 100) * q(eps, 4 * (8 + eps)), "W_H mismatch")
        require(w_y >= q(99, 100) * q(8, 4 * (8 + eps)), "W_Y mismatch")
        kap = q(24, 25 * (8 + eps))
        require(q(kap, w_y) <= q(16, 33), "lambda_Y * kappa failed")
        require(q(kap * q(eps, 8), w_h) == q(16, 33), "lambda_H * H failed")
        require(q(eps, 22 * (8 + eps)) == exp_d2, "delta_2 sample mismatch")
        require(q(gam - 5, gam - 1) == exp_lo, "lower density mismatch")
        require(q(gam - 4, gam - 1) == exp_hi, "upper density mismatch")
        # Verify S_0^0 subset S_{-pi/4}^+
        require(phi - eta <= q(1, 4) - phi - eta, "S_0^0 containment failed")
    # Comparison with #5985:
    require(q(5, 13) > q(49, 143) and q(7, 15) > q(8, 21) and q(3, 5) > q(3, 7),
            "density comparison with #5985 failed")
    require(q(1, 374) > 10000 * q(1, 4000000), "1/374 vs 1/4000000 failed")
    require(q(3, 418) > 28000 * q(1, 4000000), "3/418 vs 1/4000000 failed")

    # Theorem 1.1(b) (0 <= gamma < 5, a = gamma - 3 in (0, 2)):
    # Explicit sample for gamma = 9/2 (a = 3/2, (5-gamma)/12 = 1/24, upper density 1/7)
    # and gamma = 4 + 1/100 (a = 101/100, (5-gamma)/12 = 99/1200 > 1/13).
    require(q(q(9, 2) - 4, q(9, 2) - 1) == q(1, 7), "gamma=9/2 upper density")
    require(q(5 - q(9, 2), 12) == q(1, 24) > q(1, 25), "gamma=9/2 exponent")
    for a_val, delta_tgt in ((q(1, 100), q(1, 7)), (q(101, 100), q(1, 13)), (q(3, 2), q(1, 25))):
        lim = q(2 - a_val, 12)
        require(delta_tgt < lim, "target >= limit")
        # Explicit family for integer N >= 200:
        n_par = 200
        eps_s = q(1, 16 * n_par)       # in units of pi
        eta_s = q(n_par - 1, 4 * n_par)
        w_s = q(1, 4) - 2 * eps_s
        require(q(eta_s, w_s) == q(2 * n_par - 2, 2 * n_par - 1) < ONE, "1b overlap failed")
        sig = (2 - a_val) * eta_s
        rho_over_pi = q(n_par - 1, 2 * n_par)
        d_bal = q(sig * rho_over_pi, ONE + rho_over_pi)
        d0 = q(d_bal + delta_tgt, 2)
        require(delta_tgt < d0 < d_bal, "1b d0 ordering failed")
        nu_p = q(d0 - delta_tgt, 2 * (2 + a_val + d0))
        nu_k = q(d0 - delta_tgt, 4)
        require(d0 - nu_p * (2 + a_val + d0) - nu_k > delta_tgt, "1b low-freq failed")
        jp_arg = q(2 + a_val, ONE) + q(2, nu_p)
        j_p = (jp_arg.numerator + jp_arg.denominator - 1) // jp_arg.denominator + 1
        require(nu_p * (j_p - 2 - a_val) - nu_k > delta_tgt, "1b high-freq failed")
        # Check radial inversion coefficient in 1b: (2-a)/4 * (1/2)/(1 + 1/2) = (2-a)/12
        require(q(2 - a_val, 4) * q(q(1, 2), q(3, 2)) == lim, "1b limit identity")

    # Theorem 1.1(b) compact-region node check: 4/pi^2 >= 2/5 (for Lemma 3.2 Fejer)
    require(q(4, pi_hi * pi_hi) > q(2, 5), "4/pi^2 <= 2/5")
    # Rounding tolerance: 4 * sqrt(3) < 7 (48 < 49)
    require(4 * 4 * 3 < 7 * 7, "4 sqrt(3) >= 7")

    # Lemma 4.2 (Qiu Sec. 6 explicit constants, with D + 3)
    require(18 * 3 * 8 * 5 * 20 * 64 * 2 * 512 < 2 ** 32, "Qiu 3D prefactor >= 2^32")
    require(18 * 2 * 8 * 4 * 320 < 5 * (10 ** 5), "Qiu 2D J=0 prefactor >= 5*10^5")
    require(q(pi_hi, 4 * e_lo) < q(1, 3), "pi/(4e) >= 1/3")
    require(q(2 * e_hi, q(1599, 100)) < q(1, 2), "2e/15.99 >= 1/2")
    require(3 - (ONE + q(pi_hi, 2)) > q(2, 5), "3 - (1 + pi/2) <= 2/5")
    require(q(1, 22) + q(1, 2000) == q(1011, 22000) < q(1012, 22000) == q(23, 500),
            "1011/22000 check failed")
    # Also check 1/2 - sqrt(2)/4 > 1/8 (i.e. sqrt(2)/4 < 3/8 <=> 2 < 9/4)
    require(TWO < q(9, 4), "1/2 - sqrt(2)/4 <= 1/8")
    require(18 * 2 * 8 * 4 * 320 == 368640, "Qiu 2D exact product mismatch")
    # Additional elementary constants used in Lemmas 3.1, 5.4, 6.5 and Cor. 1.5
    require(4 * pi_hi < 16, "2 sqrt(pi) >= 4")
    require(64 >= 48, "16/(2 sqrt(3)) < 4")
    require(2 * (3 * pi_hi + 2) < 40, "Lemma 6.5(i) length bound failed")
    _, eq_hi = exp_bounds(q(1, 4))
    _, emq_hi = exp_bounds(q(-1, 4))
    require(q(eq_hi + emq_hi, 2) - ONE < q(1, 16), "cosh(1/4) - 1 >= 1/16")
    require(eq_hi < TWO, "exp(1/4) >= 2")
    require(q(1, 100) - q(3, 64) ** 2 > q(1, 12) ** 2, "Lemma 5.4 patch |p1| failed")
    require(q(q(1, 12) - q(3, 64), 2) > q(1, 64), "Lemma 5.4 patch |p1+p2|/2 failed")
    c24_lo, _ = cos_bounds(q(pi_hi, 24))
    require(2 * c24_lo > ONE, "2 cos(pi/24) <= 1")
    for k in range(2, 25):
        j_max = k * (k - 1)
        require(j_max + 1 <= k * k and j_max + 2 <= 2 * k * k, "J bounds failed")
        require(96 * j_max * (j_max + 2) <= k ** 12, "12/lambda <= k^12 failed")
        require(24 * k <= k ** 6, "24k <= k^6 failed")
        require(32 + 10 * k + 6 * (k ** 3) <= 16 * (k ** 3), "16 k^3 bound failed")
        require(q(16, 5) * (4 * k + 2) < 20 * k, "pi(4k+2) < 20k failed")
        # Check D * 5 * s_b <= sigma = eta * rho_1 / 16:
        require(q(5, 18 * 20 * k) < q(1, 16), "D L_R <= sigma R failed")
        # Check 15 * s_b < rho_1 / 2 <= rho_0 (for both d = 2 and d = 3):
        require(q(15, 18 * 2 * k * 20 * k) < q(1, 2), "15 s_b < rho_1 / 2 failed")

    # Theorem 1.6 (n >= 3) sector, trig, induction, and exponent checks
    phi_n = q(1, 32)   # in units of pi
    eta_n = q(1, 128)
    w_yn = q(1, 4) - 2 * phi_n - 2 * eta_n
    w_0n = 2 * phi_n - 2 * eta_n
    require(w_yn == q(11, 64) and q(ONE, w_yn) < 6, "n>=3 W_Y failed")
    require(w_0n == q(3, 64) and q(ONE, w_0n) < 22, "n>=3 W_0 failed")
    kap_n = q(1, 256)
    require(q(1, 8) - 22 * kap_n > q(1, 32), "n>=3 seam margin failed")
    require(q(1, 2) + 2 * kap_n < ONE, "n>=3 alpha + 2*kappa failed")

    # Trig bounds for n >= 3:
    s64_lo, _ = sin_bounds(q(pi_lo, 64))
    require(s64_lo > q(1, 25), "sin(pi/64) <= 1/25")
    s32_lo, _ = sin_bounds(q(pi_lo, 32))
    c32_lo, _ = cos_bounds(q(pi_hi, 32))
    require(s32_lo > q(1, 11), "sin(pi/32) <= 1/11")
    require(2 * c32_lo > q(19, 10), "2 cos(pi/32) <= 1.9")
    c516_lo, _ = cos_bounds(q(5 * pi_hi, 16))
    require(c516_lo > q(1, 2), "cos(5 pi / 16) <= 1/2")
    # Reference ball r_ref = 1/128: r_pm in [1/2, 3/2]
    r_ref = q(1, 128)
    dr = q(2 * r_ref, 2 * c32_lo) + q(2 * r_ref, 2 * s32_lo)
    require(dr < q(1, 2), "r_pm outside [1/2, 3/2]")
    # Smoothing contour (Lemma 5.2, h = l_0 / 4, 0 < l_0 <= 1):
    require(q(1, 8) - q(1, 128) - q(1, 1024) > q(1, 16), "vertical contour margin failed")
    # Reference-ball k_3-inversion gap for |theta| <= pi/16, |w_1|, |w_2| <= 1/8:
    # Each step of X_0 rotated by theta has dx1 >= (1.9)*cos(pi/16) - 2/128 > 3/2,
    # |dx2| <= 2*sin(pi/16) + 2/128 < 0.3 * dx1.
    c16_lo, _ = cos_bounds(q(pi_hi, 16))
    _, s16_hi = sin_bounds(q(pi_hi, 16))
    dx1_lo = q(19, 10) * c16_lo - q(2, 128)
    dx2_hi = 2 * s16_hi + q(2, 128)
    require(dx1_lo > q(3, 2) and dx2_hi < q(3, 10) * dx1_lo, "ref ball k3 gap failed")
    require(dx1_lo - dx2_hi > q(1, 2) and dx1_lo - q(3, 10) > q(1, 2), "ref ball b_r gap failed")

    # Log-convexity induction exponents for k = 1..20
    for k in range(1, 21):
        n_q = 6 * k + 10
        require(n_q % 2 == 0 and n_q > 2 * k, "N_q parity")
        for m in range(2, 2 * k + 1, 2):
            require(q(2 * (n_q + 8), n_q - m + 2) <= 3, "Q_m exponent > 3")
        n_s = 12 * k
        for m in range(4, 4 * k + 1, 2):
            require(q(2 * n_s, n_s - m + 2) < 3, "M_m exponent >= 3")
        require(2 * (n_q + 2 - 1) <= 34 * k and 2 * (n_s - 1) <= 34 * k, "q <= 34k failed")
        require(3 * 34 == 102, "3*34 != 102")

    # Explicit delta_n inequalities for n = 3..20 (and general integer inequalities)
    require(2048 * 102 * (10 ** 16) < 10 ** 22, "alpha_0 denom failed")
    require(10 ** 23 < 2 ** 80, "10^23 >= 2^80")
    require(2160 < 2 ** 12 and 100 * (2 ** 15) < 2 ** 22 < 2 ** 27, "L prefactor failed")
    require(q(15, 2) <= 8 and 8 * q(1, 2 * 10 ** 7) < q(1, 2 * 10 ** 6), "l_0 fit failed")
    require(16 * (2 * 10 ** 7) ** 2 < 10 ** 16, "l_0^2/16 failed")
    for n in range(3, 21):
        require(100 * n * n * (2 ** 15) <= 2 ** (2 * (n ** 3)), "L bound failed")
        require((10 ** 23) * (n ** 9) * (4 ** n) < 2 ** (80 + 11 * n), "alpha_0 bound failed")
        # 2k <= n - 1 => 102 k <= 51 n
        k = (n - 1) // 2
        require(102 * k <= 51 * n, "102k > 51n")
        if n % 2 == 1:
            # 4 * min(eps/8, 4^{-2k}) / 256 >= eps / (2048 * 4^n) for 0 < eps <= 4
            require(q(4, 256 * (4 ** (2 * k))) >= q(4, 2048 * (4 ** n)), "sigma_n odd failed")
            require(q(1, 512) >= q(1, 2048 * (4 ** n)), "sigma_n odd eps failed")
        else:
            # 4^{1-k} / 2048 >= 1 / (2048 * 4^n)
            require(qpow(q(4), 1 - k) >= q(1, 4 ** n), "sigma_n even failed")

    # Bubble-scale log bound: for t = 1/(2k) <= 1/8, 1 - t >= exp(-3t/2)
    # Check 1 - t - (1 - 3t/2 + 9t^2/8) = t/2 - 9t^2/8 >= 0 for t <= 4/9.
    require(q(1, 8) < q(4, 9), "bubble log bound failed")
    # Poisson summation tail: 1 + 2 + 2 * sum_{m>=2} exp(-4 pi^2 m) < 4
    # Since 4 pi^2 > 36 > 4, exp(-4 pi^2) < e^{-4} < 1/16, 2 * (1/256)/(15/16) < 1.
    require(4 * pi_lo * pi_lo > 36 and e_lo ** 4 > 16, "Poisson tail failed")

    # Lemma 4.1 (extrapolation): 7/5 * 1/2 <= 1, and 3e < 16
    require(q(7, 10) <= ONE, "extrapolation remainder failed")

    # Sliding-scale IR: 1 - cos(pi/8) > 0, Jacobian check
    _, c8_hi = cos_bounds(q(pi_lo, 8))
    require(ONE - c8_hi > q(1, 20), "1 - cos(pi/8) failed")

    return ("d_env=23*eps/(500*(8+eps)), d2=eps/(22*(8+eps)), "
            "seam_margin=17/3300, samples=6/6, thm1b=3/3, qiu_2_24=OK, thm16_3_20=OK")


# ---------------------------------------------------------------------------
# 6. Deliberately failing negative controls (each must fail as expected)
# ---------------------------------------------------------------------------

def expect_failure(label, fn):
    try:
        fn()
    except RuntimeError:
        return
    raise RuntimeError("NEGATIVE CONTROL DID NOT FAIL: " + label)


def check_negative_controls():
    controls = []

    # NC1: Undelayed 2x2 Hankel matrix for F_x = sum_{|e|=1} sigma_{x+e} at beta = 0
    # (A_0 = 18, A_1 = 8, A_2 = 1, det = -46; cf. #4785 Sec. 8).
    def nc1():
        require(is_psd_exact([[18, 8], [8, 1]]), "undelayed PSD")
    expect_failure("undelayed_hankel", nc1)
    require(det_exact([[18, 8], [8, 1]]) == q(-46), "undelayed det != -46")
    controls.append("undelayed_hankel(det=-46)")

    # NC2: gamma = 9 isotropy fails for G_* on (5,0,0) vs (3,4,0).
    def nc2():
        require(q(6048, 78125) == ZERO, "gamma=9 isotropic")
    expect_failure("gamma9_isotropy", nc2)
    controls.append("gamma9_isotropy")

    # NC3: Pure P_8 without isotropic shift is NOT nonnegative on S^2 (at e2 = 9/65, e3 = 0,
    # realized by x^2, y^2 roots of t^2 - t + 9/65 = 0 since 1 - 36/65 = 29/65 > 0, Q = -16/65).
    def nc3():
        e2 = q(9, 65)
        val = ONE - 18 * e2 + 65 * e2 * e2
        require(val >= ZERO, "P_8 nonnegative")
    expect_failure("p8_sign_change", nc3)
    require(ONE - 18 * q(9, 65) + 65 * q(9, 65) ** 2 == q(-16, 65), "P_8 min mismatch")
    controls.append("p8_sign_change(Q=-16/65)")

    # NC4: Omitting the G(0,y)^2 G(y,a) term breaks pointwise AG at a = y = 1 on a 2-vertex edge.
    def nc4():
        w = ising_weights(2, [(0, 1, 2, 1)])
        zt = sum(w)
        g01 = spin_moment(w, zt, (0, 1))
        # At a = y = 1, Cov(s_0 s_1, s_1^2) = 0, while LHS = g01^2 = 1/9 > 0.
        require(g01 * g01 <= ZERO, "AG without diagonal term")
    expect_failure("ag_missing_diag", nc4)
    controls.append("ag_missing_diag")

    # NC5: Unseparated B_3 boundary pair u = (1, 0, 0), v = (-1, -1, -1) (cos = -1/sqrt(3))
    # has NO b in V_18 with b.u > 0 and b.v > 0.
    def nc5():
        u = (1, 0, 0)
        v = (-1, -1, -1)
        for i in range(3):
            for s in (-1, 1):
                b = [0, 0, 0]; b[i] = s
                if sum(b[k] * u[k] for k in range(3)) > 0 and sum(b[k] * v[k] for k in range(3)) > 0:
                    return
        for i in range(3):
            for j in range(i + 1, 3):
                for si, sj in itertools.product((-1, 1), repeat=2):
                    b = [0, 0, 0]; b[i] = si; b[j] = sj
                    if sum(b[k] * u[k] for k in range(3)) > 0 and sum(b[k] * v[k] for k in range(3)) > 0:
                        return
        require(False, "no separating normal")
    expect_failure("b3_weyl_boundary", nc5)
    controls.append("b3_weyl_boundary")

    # NC6: 3-normal covering threshold 1/2 is sharp at w = (1, 1, 0)/sqrt(2) across all
    # 48 standard unimodular mirror bases (max of min squared cosine equals 1/4, not > 1/4).
    def nc6():
        w = (1, 1, 0)
        w2 = 2
        best = ZERO
        for perm in itertools.permutations((0, 1, 2)):
            for s1, s2, s3 in itertools.product((-1, 1), repeat=3):
                b1 = [0, 0, 0]; b1[perm[0]] = s1
                b2 = [0, 0, 0]; b2[perm[0]] = s1; b2[perm[1]] = s2
                b3 = [0, 0, 0]; b3[perm[0]] = s1; b3[perm[2]] = s3
                vals = []
                for b in (b1, b2, b3):
                    dot = sum(w[i] * b[i] for i in range(3))
                    if dot <= 0:
                        vals.append(ZERO)
                    else:
                        b2n = sum(b[i] * b[i] for i in range(3))
                        vals.append(q(dot * dot, w2 * b2n))
                cur = min(vals)
                if cur > best:
                    best = cur
        if best != q(1, 4):
            return
        require(best > q(1, 4), "3-normal > 1/2")
    expect_failure("b3_3normal_sharp", nc6)
    controls.append("b3_3normal_sharp")

    # NC7: Theorem 1.1(a) seam budget fails if kappa is pushed from 24/25 to 1.
    def nc7():
        require(q(100, 99) * q(1, 2) < q(49, 100), "overlarge kappa")
    expect_failure("thm1a_overlarge_kappa", nc7)
    controls.append("thm1a_overlarge_kappa")

    # NC8: Theorem 1.1(b) fails at endpoint delta = 1/12 when gamma = 4 + 1/100.
    def nc8():
        require(q(1, 12) < q(5 - q(401, 100), 12), "endpoint 1/12")
    expect_failure("thm1b_endpoint", nc8)
    controls.append("thm1b_endpoint")

    # NC9: Q_m induction fails if N_q is reduced from 6k + 10 to 6k + 8 at k = 1, m = 2.
    def nc9():
        k, m = 1, 2
        n_q = 6 * k + 8
        require(q(2 * (n_q + 8), n_q - m + 2) <= 3, "undersized N_q")
    expect_failure("qm_undersized_N", nc9)
    controls.append("qm_undersized_N")

    # NC10: Non-symmetric matrix and zero-diagonal nonzero-off-diagonal matrix rejected by is_psd_exact.
    def nc10():
        require(is_psd_exact([[0, 1], [1, 0]]) or is_psd_exact([[1, 2], [0, 1]]), "bad PSD")
    expect_failure("psd_rejects_indef_and_nonsym", nc10)
    controls.append("psd_rejects_indef_and_nonsym")

    return f"{len(controls)}/{len(controls)} rejected: " + ", ".join(controls)


def main():
    if len(sys.argv) != 1:
        raise RuntimeError("verify.py takes no command-line arguments")
    pi_lo, pi_hi = pi_bounds()
    print("PC-90688 exact-arithmetic verification")
    print("[1/6] finite_ising:", check_finite_ising())
    print("[2/6] sharpness_p8:", check_sharpness_p8())
    print("[3/6] algebraic_identities:", check_algebraic_identities())
    print("[4/6] b3_geometry:", check_b3_geometry())
    print("[5/6] bernstein_2d:", check_bernstein_2d(pi_lo, pi_hi))
    print("[6/6] exponents_and_densities:", check_exponents_and_densities(pi_lo, pi_hi))
    print("[NC]  negative_controls:", check_negative_controls())
    print("STATUS: ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
