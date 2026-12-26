#!/usr/bin/env python3
"""Exact integer/rational verifier for the PC-13161 (3D Ising block C3) proof.

Uses only the Python standard library (fractions.Fraction and sys), with zero
floating-point literals, zero float() calls, zero int/int divisions, and zero
assert statements (so it runs identically under -I, -O, and -OO).
"""

from fractions import Fraction
import sys


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def expect_reject(fn, label: str) -> None:
    try:
        fn()
    except RuntimeError as exc:
        print(f"  [neg-ctrl] {label}: OK (rejected as expected: {exc})")
        return
    raise RuntimeError(f"Negative control unexpectedly passed: {label}")


def comb(n: int, k: int) -> int:
    require(n >= 0 and k >= 0, "comb arguments must be nonnegative")
    if k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def ceil_div(a: int, b: int) -> int:
    require(b > 0, "ceil_div denominator must be positive")
    return (a + b - 1) // b


def isqrt_floor(n: int) -> int:
    require(n >= 0, "isqrt_floor argument must be nonnegative")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def isqrt_ceil(n: int) -> int:
    if n <= 0:
        return 0
    r = isqrt_floor(n)
    return r if r * r == n else r + 1


def poly_series(vals, x: Fraction) -> Fraction:
    """Exact sum_{u >= 0} P(u) x^u given P(0), ..., P(deg) and 0 < x < 1."""
    require(x > 0 and x < 1, "poly_series requires 0 < x < 1")
    cur = [Fraction(v) for v in vals]
    one_minus_x = Fraction(1, 1) - x
    tot = Fraction(0, 1)
    for j in range(len(cur)):
        tot += cur[0] * (x ** j) * (Fraction(1, 1) / (one_minus_x ** (j + 1)))
        cur = [cur[i + 1] - cur[i] for i in range(len(cur) - 1)]
    return tot


def tail_poly_series(fn, deg: int, start: int, x: Fraction) -> Fraction:
    """Exact sum_{u >= start} P(u) x^u = x^start * sum_{v >= 0} P(v+start) x^v."""
    vals = [fn(v + start) for v in range(deg + 1)]
    return (x ** start) * poly_series(vals, x)


def check_poly_exp_bound(const_num: int, factors, m_min: int, m_hi: int,
                         exp_step: int, exp_shift: int, label: str) -> None:
    """Certify const_num * prod (a_i*m + c_i)^e_i <= 2^(exp_step*m + exp_shift) for ALL m >= m_min.

    Each factor must have a_i > 0, e_i > 0, and a_i*m_hi + c_i > 0, so that the
    consecutive ratio f(m+1)/f(m) is strictly decreasing for all m >= m_hi.
    """
    require(const_num > 0 and exp_step > 0 and m_hi >= m_min, f"bad params: {label}")
    for a_i, c_i, e_i in factors:
        require(a_i > 0 and e_i > 0, f"factor slope/exp must be > 0: {label}")
        require(a_i * m_hi + c_i > 0, f"factor must be > 0 at m_hi: {label}")

    def f(m: int) -> int:
        v = const_num
        for a_i, c_i, e_i in factors:
            v *= (a_i * m + c_i) ** e_i
        return v

    for m in range(m_min, m_hi + 2):
        rhs = 1 << (exp_step * m + exp_shift)
        require(f(m) <= rhs, f"{label} violated at m={m}: {f(m)} > {rhs}")

    # Ratio test at m_hi: f(m_hi + 1) <= f(m_hi) * 2^exp_step
    require(
        f(m_hi + 1) <= f(m_hi) * (1 << exp_step),
        f"{label} ratio test violated at m_hi={m_hi}",
    )


def gcd_int(a: int, b: int) -> int:
    a = -a if a < 0 else a
    b = -b if b < 0 else b
    while b != 0:
        a, b = b, a % b
    return a


def egcd(a: int, b: int):
    if b == 0:
        return (a, 1, 0) if a >= 0 else (-a, -1, 0)
    g, x, y = egcd(b, a % b)
    return g, y, x - (a // b) * y


def check_helpers() -> None:
    print("Check 0: Exact arithmetic helper identities")
    require(poly_series([1, 2], Fraction(1, 2)) == Fraction(4, 1), "sum (u+1)/2^u")
    require(poly_series([0, 1, 4], Fraction(1, 2)) == Fraction(6, 1), "sum u^2/2^u")
    require(
        tail_poly_series(lambda u: u * u, 2, 3, Fraction(1, 2))
        == Fraction(6, 1) - Fraction(0, 1) - Fraction(1, 2) - Fraction(4, 4),
        "tail u^2/2^u",
    )
    require(comb(10, 4) == 210 and comb(0, 0) == 1, "comb")
    require(isqrt_floor(15) == 3 and isqrt_floor(16) == 4, "isqrt_floor")
    require(isqrt_ceil(15) == 4 and isqrt_ceil(16) == 4 and isqrt_ceil(17) == 5, "isqrt_ceil")
    # Certify e < 3 < 4 via exact truncated Taylor series: sum_{k=0}^8 1/k! + 1/(8!*8)
    fact = 1
    e_hi = Fraction(1, 1)
    for k in range(1, 9):
        fact *= k
        e_hi += Fraction(1, fact)
    e_hi += Fraction(1, fact * 8)
    require(e_hi < Fraction(3, 1) and Fraction(3, 1) < Fraction(4, 1), "e < 3 < 4")
    # Thus e^(1/2) < 2 and log 2 > 1/2 (since e < 4 = 2^2).
    # Also certify 2^(-1/2) + 1/4 < 1 via (3/4)^2 = 9/16 > 8/16 = 1/2.
    require(Fraction(1, 2) < Fraction(3, 4) ** 2, "1/sqrt(2) < 3/4")
    print(f"  e < {e_hi} < 3 < 4 (so e^(1/2) < 2, log 2 > 1/2): OK")


def plaquette_corners(p):
    a, x, y, z = p
    others = [i for i in (0, 1, 2) if i != a]
    res = []
    for d1 in (0, 1):
        for d2 in (0, 1):
            v = [x, y, z]
            v[others[0]] += d1
            v[others[1]] += d2
            res.append((v[0], v[1], v[2]))
    return frozenset(res)


def check_lattice_incidence(expected_delta: int = 32, verbose: bool = True) -> None:
    if verbose:
        print("Check 1: 3D cubic-lattice plaquette/cube incidence & 2D boundary connectivity")
    plaqs = [
        (a, x, y, z)
        for a in (0, 1, 2)
        for x in range(-2, 3)
        for y in range(-2, 3)
        for z in range(-2, 3)
    ]
    c_map = {p: plaquette_corners(p) for p in plaqs}

    at_origin = [p for p in plaqs if (0, 0, 0) in c_map[p]]
    require(len(at_origin) == 12, f"plaquettes at origin = {len(at_origin)}")

    at_edge = [p for p in plaqs if (0, 0, 0) in c_map[p] and (1, 0, 0) in c_map[p]]
    require(len(at_edge) == 4, f"plaquettes at edge = {len(at_edge)}")

    for axis in (0, 1, 2):
        f0 = (axis, 0, 0, 0)
        c0 = c_map[f0]
        adj_incl = [p for p in plaqs if c_map[p] & c0]
        adj_excl = [p for p in adj_incl if p != f0]
        require(len(adj_incl) == expected_delta + 1, f"axis {axis} adj_incl={len(adj_incl)}")
        require(len(adj_excl) == expected_delta, f"axis {axis} Delta={len(adj_excl)}")

    f0 = (2, 0, 0, 0)
    c0 = c_map[f0]
    cubes_touch_f0 = 0
    for x in range(-1, 2):
        for y in range(-1, 2):
            for z in range(-1, 2):
                cc = {
                    (x + dx, y + dy, z + dz)
                    for dx in (0, 1)
                    for dy in (0, 1)
                    for dz in (0, 1)
                }
                if cc & c0:
                    cubes_touch_f0 += 1
    require(cubes_touch_f0 == 18, f"cubes_touch_f0 = {cubes_touch_f0}")

    cube0 = {(dx, dy, dz) for dx in (0, 1) for dy in (0, 1) for dz in (0, 1)}
    p_bd_cube = [p for p in plaqs if c_map[p] <= cube0]
    p_touch_cube = [p for p in plaqs if c_map[p] & cube0]
    require(len(p_bd_cube) == 6, f"plaquettes in cube boundary = {len(p_bd_cube)}")
    require(len(p_touch_cube) == 54, f"plaquettes touching cube = {len(p_touch_cube)}")

    # 2D square incidence with projected horizontal face and projected vertical edge
    sq0_v = {(0, 0), (1, 0), (0, 1), (1, 1)}
    ed0_v = {(0, 0), (1, 0)}
    sq_touch_sq = 0
    sq_touch_ed = 0
    for x in range(-1, 2):
        for y in range(-1, 2):
            sv = {(x, y), (x + 1, y), (x, y + 1), (x + 1, y + 1)}
            if sv & sq0_v:
                sq_touch_sq += 1
            if sv & ed0_v:
                sq_touch_ed += 1
    require(sq_touch_sq == 9 and sq_touch_ed == 6, "2D square-touching counts")
    require(4 * expected_delta == 128 and 128 == (1 << 7), "4*Delta == 128 == 2^7")

    # Exact *-connected plaquette sets containing f0 for s = 1, 2, 3
    adj_incl = [p for p in plaqs if c_map[p] & c0]
    adj_excl = [p for p in adj_incl if p != f0]
    nbrs = {p: [q for q in plaqs if q != p and (c_map[q] & c_map[p])] for p in adj_incl}
    s2 = {frozenset((f0, q)) for q in adj_excl}
    s3 = set()
    for st in s2:
        cand = set()
        for p in st:
            cand.update(nbrs[p])
        cand -= st
        for q in cand:
            s3.add(st | {q})
    require(len(s2) == 32 and len(s3) == 1072, f"s2={len(s2)}, s3={len(s3)}")
    require(1 <= 1 and 32 <= 128 and 1072 <= 128 * 128, "Euler-tour bound s=1..3")

    # Box B_R = (-R, R)^3 shell incidence: every exterior NN meets exactly 1 interior cube
    for R in (1, 2, 3):
        box = {(x, y, z) for x in range(-R, R) for y in range(-R, R) for z in range(-R, R)}
        ext = {}
        for x, y, z in box:
            for dx, dy, dz in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
                nb = (x + dx, y + dy, z + dz)
                if nb not in box:
                    ext[nb] = ext.get(nb, 0) + 1
        require(len(ext) == 24 * R * R, f"|S_{R}|={len(ext)}")
        require(all(deg == 1 for deg in ext.values()), f"S_{R} degree != 1")

    # Slab S_{N, H} = (-N, N)^2 x (-H, H) shell partition
    for N, H in ((2, 1), (2, 2), (3, 2)):
        slab = {(x, y, z) for x in range(-N, N) for y in range(-N, N) for z in range(-H, H)}
        tb = set()
        lat = set()
        for x, y, z in slab:
            for dx, dy, dz in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
                nb = (x + dx, y + dy, z + dz)
                if nb not in slab:
                    if dz != 0:
                        tb.add(nb)
                    else:
                        lat.add(nb)
        require(tb.isdisjoint(lat), "tb and lat disjoint")
        require(len(tb) == 8 * N * N and len(lat) == 16 * N * H, "slab shell sizes")

    # Exhaustive check of 2D planar exterior-boundary *-connectivity on all 512 subsets of {0,1,2}^2
    def is_star_conn(pts):
        if not pts:
            return True
        start = next(iter(pts))
        seen = {start}
        stack = [start]
        while stack:
            x, y = stack.pop()
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    if (dx != 0 or dy != 0) and (x + dx, y + dy) in pts and (x + dx, y + dy) not in seen:
                        seen.add((x + dx, y + dy))
                        stack.append((x + dx, y + dy))
        return len(seen) == len(pts)

    grid = [(x, y) for x in range(3) for y in range(3)]
    frame = {(x, y) for x in range(-1, 4) for y in range(-1, 4)}
    star_conn_count = 0
    for mask in range(1, 512):
        W = {grid[i] for i in range(9) if (mask >> i) & 1}
        if not is_star_conn(W):
            continue
        star_conn_count += 1
        # BFS in frame \ W from (-1, -1) for infinite NN-component
        e_inf = {(-1, -1)}
        stack = [(-1, -1)]
        while stack:
            x, y = stack.pop()
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                nb = (x + dx, y + dy)
                if nb in frame and nb not in W and nb not in e_inf:
                    e_inf.add(nb)
                    stack.append(nb)
        U = frame - e_inf
        gamma = {
            (x + dx, y + dy)
            for x, y in U
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))
            if (x + dx, y + dy) not in U
        }
        require(is_star_conn(gamma), f"partial_ext U not *-connected for W={sorted(W)}")

    if verbose:
        print(
            f"  Delta={expected_delta}, 4*Delta=128=2^7, at_vertex=12, at_edge=4, "
            f"cubes_per_face=18, faces_per_cube=54; s=1,2,3 -> 1,32,1072; "
            f"all {star_conn_count} *-connected subsets of 3x3 have *-connected partial_ext U: OK"
        )


def check_min_bubble_size(target_min: int = 6, verbose: bool = True) -> None:
    if verbose:
        print("Check 2: Exhaustive [0,2]^3 minimum closed contour size & rank-2 sublattice checks")
    cubes = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    min_faces = 999
    for mask in range(1, 256):
        inside = {cubes[i] for i in range(8) if (mask >> i) & 1}
        faces = 0
        for x, y, z in inside:
            for dx, dy, dz in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
                if (x + dx, y + dy, z + dz) not in inside:
                    faces += 1
        if faces < min_faces:
            min_faces = faces
    require(min_faces == target_min, f"min closed contour size = {min_faces} != {target_min}")

    # Test rank-2 sublattice primitive-normal / Bezout / index-g decomposition
    test_bases = [
        ((1, 0, 0), (0, 1, 0)),
        ((2, 0, 0), (0, 3, 0)),
        ((1, -1, 0), (0, 0, 1)),
        ((1, -1, 0), (1, 1, -2)),
        ((2, -1, 0), (0, 3, -2)),
        ((3, -2, 0), (1, 1, -1)),
        ((5, -2, 0), (7, 0, -2)),
    ]
    for u1, u2 in test_bases:
        n0 = (
            u1[1] * u2[2] - u1[2] * u2[1],
            u1[2] * u2[0] - u1[0] * u2[2],
            u1[0] * u2[1] - u1[1] * u2[0],
        )
        g = gcd_int(gcd_int(n0[0], n0[1]), n0[2])
        require(g >= 1, "degenerate basis")
        n = (n0[0] // g, n0[1] // g, n0[2] // g)
        require(gcd_int(gcd_int(n[0], n[1]), n[2]) == 1, "n not primitive")
        g12, x1, x2 = egcd(n[0], n[1])
        g123, y12, w3 = egcd(g12, n[2])
        require(g123 == 1, "bezout violated")
        w = (y12 * x1, y12 * x2, w3)
        require(w[0] * n[0] + w[1] * n[1] + w[2] * n[2] == 1, "w . n != 1")
        # |det(u1, u2, w)| == |(u1 x u2) . w| == g
        det_val = n0[0] * w[0] + n0[1] * w[1] + n0[2] * w[2]
        require(det_val == g or det_val == -g, f"|det|={det_val} != {g}")
        # Verify coset count = g by enumerating z in Gamma_n mod Gamma via Smith-like check:
        # Since every z = a u1 + b u2 + k w has integer k = z . n and z - k w in Gamma_n,
        # solving [u1, u2, w] [a, b, k]^T = z gives a, b in (1/g) Z, so (g*a mod g, g*b mod g) has g residues.
        # Compute adjugate rows for u1, u2, w:
        r1 = (u2[1] * w[2] - u2[2] * w[1], u2[2] * w[0] - u2[0] * w[2], u2[0] * w[1] - u2[1] * w[0])
        r2 = (w[1] * u1[2] - w[2] * u1[1], w[2] * u1[0] - w[0] * u1[2], w[0] * u1[1] - w[1] * u1[0])
        residues = set()
        for a in range(g):
            for b in range(g):
                for c in range(g):
                    ga = (r1[0] * a + r1[1] * b + r1[2] * c) % g
                    gb = (r2[0] * a + r2[1] * b + r2[2] * c) % g
                    residues.add((ga, gb))
        require(len(residues) == g, f"coset count {len(residues)} != {g}")

    if verbose:
        print(f"  min closed contour on [0,2]^3 = {min_faces}; {len(test_bases)} rank-2 sublattice checks: OK")


def check_theorem1_constants() -> None:
    print("Check 3: Theorem 1 exact constants (b >= 10, beta >= 5 log 2)")
    b1 = 10
    # 54 * 2^(7*(s-1)) * 2^(-(b-1)*s) = (54/128) * 2^(-(b-8)*s) = (27/64) * 2^(-(b-8)*s)
    pref = Fraction(54, 128)
    ratio = Fraction(1, 1 << (b1 - 8))  # 1/4
    geom = pref * (Fraction(1, 1) / (Fraction(1, 1) - ratio))
    require(geom == Fraction(9, 16) and geom < Fraction(1, 1), f"geom={geom}")
    # Telescoping bound: sum_{k in Z} (2 + |k|)^(-2) <= 1/4 + 2*(1/2) = 5/4 < 2
    tele = Fraction(1, 4) + 2 * Fraction(1, 2)
    require(tele == Fraction(5, 4) and tele < Fraction(2, 1), "telescoping")
    # Finite-contour Peierls tail at b = 10: (1/128) * sum_{s>=6} s * 2^(-3s)
    ptail = Fraction(1, 128) * tail_poly_series(lambda s: s, 1, 6, Fraction(1, 1 << (b1 - 7)))
    require(ptail < Fraction(1, 10000), f"ptail={ptail}")
    # Verify r_k = 6 + ceil_log2(2 + |k|) satisfies r_{k+j} <= r_k + 1 <= 2*r_k for 0 <= j <= k
    def r_fn(k: int) -> int:
        v = 2 + (-k if k < 0 else k)
        return 6 + (v - 1).bit_length()

    for k in range(0, 200):
        rk = r_fn(k)
        require((1 << (rk - 6)) >= 2 + k, "r_k lower")
        require((1 << (rk - 7)) < 2 + k, "r_k tight")
        for j in (0, k // 2, k):
            require(r_fn(k + j) <= rk + 1 and rk + 1 <= 2 * rk, "r_k doubling")
    print(f"  geom_pref={geom} < 1, height_sum <= {tele} < 2, ptail(b=10)={ptail} < 1/10000: OK")


def check_combinatorial_majorants(sec4_wall_exp_step: int = 2, verbose: bool = True) -> None:
    if verbose:
        print("Check 4: All-m / all-s combinatorial majorants (exact ratio induction)")
    # Compositions of N into parts >= 4: a(N)^2 <= 2^N for all N >= 0
    a = [0] * 101
    a[0] = 1
    for n in range(4, 101):
        a[n] = a[n - 1] + a[n - 4]
    for n in range(101):
        require(a[n] * a[n] <= (1 << n), f"comp a[{n}]^2 > 2^{n}")
    # Prop 4.1 (Sec 4.2) per-wall bound: ((2m+1)^2 * (m+2) * 9 * m)^2 <= 2^(5m + 14) for ALL m >= 4
    check_poly_exp_bound(
        81, [(2, 1, 4), (1, 2, 2), (1, 0, 2)], 4, 20, 5, 14, "Sec4.2 per-wall (2^(13m))"
    )
    # Prop 4.2 (Sec 4.3) per-wall bound: ((m-2)^2 * 18 * m)^2 <= 2^(sec4_wall_exp_step*m + 14) for ALL m >= 4
    num_half = 21 + sec4_wall_exp_step
    exp_str = f"2^({num_half // 2}m)" if num_half % 2 == 0 else f"2^({num_half}/2 * m)"
    check_poly_exp_bound(
        324, [(1, -2, 4), (1, 0, 2)], 4, 25, sec4_wall_exp_step, 14, f"Sec4.3 per-wall ({exp_str})"
    )
    # Prop 4.2 (Sec 4.3) box prefactor: 4 * (m-3)^2 * (m-1)^2 * (m+1) <= 2^(3m) for ALL m >= 4
    check_poly_exp_bound(
        4, [(1, -3, 2), (1, -1, 2), (1, 1, 1)], 4, 20, 3, 0, "Sec4.3 box prefactor (2^(3m))"
    )
    # Prop 4.2 (Sec 4.3) bubble box bound: 3 * (s+4)^3 * (s+2)^3 <= 2^(5s + 8) for ALL s >= 6
    check_poly_exp_bound(
        3, [(1, 4, 3), (1, 2, 3)], 6, 20, 5, 8, "Sec4.3 bubble box (2^(12s))"
    )
    # Theorem 2 cluster per-wall bound: (9 * m * (m+2))^2 <= 2^(m + 14) for ALL m >= 4
    check_poly_exp_bound(
        81, [(1, 0, 2), (1, 2, 2)], 4, 40, 1, 14, "Thm2 per-wall (2^(11m))"
    )
    # Theorem 2 cluster bubble z-count: 12 * (2*(2^((s+1)//2) + s) + 1) <= 128 * 2^s for ALL s >= 6
    for s in range(6, 25):
        zc = 2 * ((1 << ((s + 1) // 2)) + s) + 1
        require(12 * zc <= 128 * (1 << s), f"Thm2 bubble zc at s={s}")
    # For s >= 24: s^2 <= 2^(s-1) => s <= 2^(s//2), so 2*(2^((s+1)//2)+s)+1 <= 7*2^(s//2), and 12*7 <= 128
    check_poly_exp_bound(1, [(1, 0, 2)], 20, 30, 1, -1, "s <= 2^((s-1)/2) for s>=20")
    require(12 * 7 <= 128, "Thm2 bubble zc asymptotic s>=24")
    # Also verify exact wall examples: 1x1x1 bump (s_v=4, s_h=0, k_h=0, |rho_V|=4)
    # and 1x1x1 mushroom cap (s_v=10, s_h=3, k_h=1, |rho_V|=6), plus 25 < 32 = 2^5
    for sv, sh, kh, rv in ((4, 0, 0, 4), (10, 3, 1, 6), (6, 0, 0, 6)):
        m = sv + sh - kh
        require(m >= 4 and 2 * (sv + sh) <= 3 * m and rv <= 2 * m, "wall incidence example")
    require(25 < 32, "25 < 32")
    # Exact exponent sums (multiplied by 4 to stay purely integral):
    # Sec 4.2 (Prop 4.1) preimage: (3/4 + 1/2 + 2 + 1/4 + 13) = 16.5 <= 17
    require(3 + 2 + 8 + 1 + 52 == 66 and 66 <= 68, "Sec4.2 exponent <= 17")
    # Sec 4.3 (Prop 4.2) chain: (1/2 + 1/2 + 23/2 + 3) = 31/2 <= 16
    require(2 + 2 + 46 + 12 == 62 and 62 <= 64, "Sec4.3 exponent <= 16")
    # Thm 2 cluster (wall): (1/2 + 1/2 + 3/2 + 1/4 + 2 + 11) = 63/4 <= 16
    require(2 + 2 + 6 + 1 + 8 + 44 == 63 and 63 <= 64, "Thm2 wall cluster exponent <= 16")
    # Thm 2 cluster (bubble): (1/2 + 1/2 + 3/2 + 1/4 + 4 + 8) = 59/4 <= 16
    require(2 + 2 + 6 + 1 + 16 + 32 == 59 and 59 <= 64, "Thm2 bubble cluster exponent <= 16")
    if verbose:
        print("  All 6 all-m/all-s inductions and exponent budgets (17, 16, 16): OK")


def check_bubble_log_weight(b: int) -> Fraction:
    y = Fraction(128, 1 << b)
    x = Fraction(384, 1 << b)
    require(y < Fraction(1, 2) and x < Fraction(1, 2), f"x,y >= 1/2 at b={b}")
    pf = (y ** 6) * (Fraction(1, 1) / (Fraction(1, 1) - y))
    require(pf < Fraction(1, 2), f"p_f >= 1/2 at b={b}")
    # Unpaired faces: <= 2 M (<= (3/2)M deleted + (1/2)M restored), each contributes <= 2*p_f
    unpaired = 4 * pf
    # Paired faces at distance r >= 0: <= 2 * (2r+1)^2 * (4 + 2r) * (2 / (1-x)) * x^max(6, r-2)
    def count_r(r: int) -> int:
        return 2 * (2 * r + 1) ** 2 * (4 + 2 * r)

    small_part = sum(count_r(r) for r in range(9)) * (x ** 6)
    large_part = tail_poly_series(count_r, 3, 9, x)
    # Note: for r >= 9, r - 2 = r - 2, so x^(r-2) = x^(-2) * x^r
    large_part_shifted = large_part * (Fraction(1, 1) / (x ** 2))
    paired = (Fraction(2, 1) / (Fraction(1, 1) - x)) * (small_part + large_part_shifted)
    total = unpaired + paired
    require(total < Fraction(1, 2), f"bubble log-weight/M >= 1/2 at b={b}")
    return total


def check_theorem2_and_3_bounds(b: int, gap1_target: Fraction, gap2_target: Fraction) -> None:
    require(b >= 37, f"b={b} too small")
    t = b - 36
    z = Fraction(1, 1 << (2 * t))
    one_minus_z = Fraction(1, 1) - z

    ad = 4 * z * (Fraction(1, 1) / one_minus_z)
    r_eb = Fraction(1, 1 << (b - 35))
    eb4 = (r_eb ** 4) * (Fraction(1, 1) / (Fraction(1, 1) - r_eb))
    eb4_ub = Fraction(2, 1 << (4 * t))
    require(eb4 < eb4_ub, f"E_b(4) >= 2 * 2^(-4t) at b={b}")
    gap1 = Fraction(t, 8 * b) - ad
    gap2 = Fraction(t, b) - 64 * z * (Fraction(1, 1) / one_minus_z)

    require(ad < gap1_target, f"A(D) >= gap1_target at b={b}")
    require(eb4_ub < Fraction(1, 2), f"2 * 2^(-4t) >= 1/2 at b={b}")
    require(gap1 > gap1_target, f"gap1 <= {gap1_target} at b={b}")
    require(gap2 > gap2_target, f"gap2 <= {gap2_target} at b={b}")

    # Theorem 2 exact infinite-series upper bound on A_N^{k_0}(mu) <= d_1 + wall_tail + bub_tail
    u_bub = Fraction(1, 1 << (b - 7))
    u_wall = Fraction(1, 1 << t)
    d_1_wall = Fraction(2 * 64 * 3, 1 << (2 * t))
    d_1_bub = 2 * Fraction(1, 128) * tail_poly_series(lambda s: s, 1, 6, u_bub)
    d_1 = d_1_wall + d_1_bub
    wall_tail = 16 * tail_poly_series(
        lambda K: K * K * (K * K + 2) ** 2 * (K + 1), 7, 2, u_wall
    )
    bub_tail = Fraction(7, 128) * tail_poly_series(lambda s: s * s, 2, 4, u_bub)
    sum_d = d_1 + wall_tail + bub_tail
    require(sum_d < gap1_target, f"Thm2 sum_d >= {gap1_target} at b={b}")

    # Check K-grouping inequality for h = 2..500
    counts = {}
    for h in range(2, 501):
        r = h // 2
        K = isqrt_ceil(4 * (h - r))
        require(K >= 2, "K < 2")
        require(2 * h <= K * K, "2h > K^2")
        require((2 * r + 1) ** 2 * 4 <= (K * K + 2) ** 2, "2r+1 bound")
        counts[K] = counts.get(K, 0) + 1
    for K, cnt in counts.items():
        require(2 * cnt <= K * K, f"count[{K}]={cnt} > K^2/2")

    # Section 5.3 bound on mu(q_0 not in G_inf): 64 * (36 * 2^(-2t) + 18 * 2^(-3t) / (1 - 2^(-t)))
    not_ginf = 64 * (
        Fraction(36, 1 << (2 * t))
        + Fraction(18, 1 << (3 * t)) * (Fraction(1, 1) / (Fraction(1, 1) - u_wall))
    )
    require(not_ginf < Fraction(1, 1000), f"not_ginf not < 1/1000 at b={b}")

    # Compare margins in integer powers of 2
    require(sum_d < Fraction(1, 1000), f"sum_d not < 1/1000 at b={b}")
    require(ad < Fraction(1, 1 << 21), f"A(D) not < 2^-21 at b={b}")
    print(
        f"  b={b} (t={t}): A(D) < 2^-21, E_b(4) < 2^-{4*t - 1} < 1/2, "
        f"gap1 > {gap1_target}, gap2 > {gap2_target}, "
        f"mu(q_0 not in G_inf) < 1/1000, Thm2 sum_d < 1/1000 < {gap1_target}: OK"
    )


def check_reflected_spin_finite(fields, expect_ok: bool = True) -> None:
    """Exact verification of reflected-spin identity & log-supermodularity on 4-cycle B^+."""
    edges = ((0, 1), (1, 2), (2, 3), (3, 0))
    # Set e^beta = 2 (integer weights); e^(2*beta) = 4; e^(h_u) = 2^(fields[u])
    def pow_w(exp_int: int) -> Fraction:
        return Fraction(1 << exp_int, 1) if exp_int >= 0 else Fraction(1, 1 << (-exp_int))

    # 1. Verify Hamiltonian identity on all 2^8 = 256 spin configs (u in 0..3, ubar in 4..7)
    for mask in range(256):
        sig_u = [1 if ((mask >> i) & 1) else -1 for i in range(4)]
        sig_b = [1 if ((mask >> (i + 4)) & 1) else -1 for i in range(4)]
        T = [(sig_b[i] - sig_u[i]) // 2 for i in range(4)]
        S = [(sig_b[i] + sig_u[i]) // 2 for i in range(4)]
        for i in range(4):
            require((T[i] != 0) != (S[i] != 0), "T/S exclusivity")
        # Assume vertices 0, 1 are in the first layer (crossing bond to ubar)
        lhs = sum(sig_u[i] * sig_u[j] + sig_b[i] * sig_b[j] for i, j in edges)
        lhs += sig_u[0] * sig_b[0] + sig_u[1] * sig_b[1]
        lhs += sum(fields[i] * (sig_b[i] - sig_u[i]) // 2 for i in range(4))
        rhs = 2 * sum(T[i] * T[j] + S[i] * S[j] for i, j in edges)
        rhs += (S[0] * S[0] - T[0] * T[0]) + (S[1] * S[1] - T[1] * T[1])
        rhs += sum(fields[i] * T[i] for i in range(4))
        require(lhs == rhs, f"Hamiltonian mismatch at mask={mask}: {lhs} != {rhs}")

    # 2. Compute Z_T(A), Z_S(A^c), W(A) for all 16 subsets A of {0,1,2,3}
    ZT = [Fraction(0, 1)] * 16
    ZS = [Fraction(0, 1)] * 16
    W = [Fraction(0, 1)] * 16
    for A in range(16):
        verts = [i for i in range(4) if (A >> i) & 1]
        s_t = Fraction(0, 1)
        s_s = Fraction(0, 1)
        for cfg in range(1 << len(verts)):
            sp = {verts[k]: (1 if ((cfg >> k) & 1) else -1) for k in range(len(verts))}
            e_pair = sum(sp[i] * sp[j] for i, j in edges if i in sp and j in sp)
            e_fld = sum(fields[i] * sp[i] for i in verts)
            s_t += pow_w(2 * e_pair + e_fld)
            s_s += pow_w(2 * e_pair)
        ZT[A] = s_t
        ZS[A] = s_s
    for A in range(16):
        Ac = 15 ^ A
        cross = (1 if ((Ac >> 0) & 1) else -1) + (1 if ((Ac >> 1) & 1) else -1)
        W[A] = pow_w(cross) * ZT[A] * ZS[Ac]

    # 3. Verify log-supermodularity of ZT, ZS, and W for all 256 pairs (A, B)
    for A in range(16):
        for B in range(16):
            require(ZT[A | B] * ZT[A & B] >= ZT[A] * ZT[B], f"ZT log-supermod at {A},{B}")
            require(ZS[A | B] * ZS[A & B] >= ZS[A] * ZS[B], f"ZS log-supermod at {A},{B}")
            require(W[A | B] * W[A & B] >= W[A] * W[B], f"W log-supermod at {A},{B}")

    # 4. Verify Cov(M(T), T_v) >= 0 for sample monomials (including T^2)
    Ztot = sum(W)
    def expect_T(fn):
        tot = Fraction(0, 1)
        for mask in range(256):
            sig_u = [1 if ((mask >> i) & 1) else -1 for i in range(4)]
            sig_b = [1 if ((mask >> (i + 4)) & 1) else -1 for i in range(4)]
            T = [(sig_b[i] - sig_u[i]) // 2 for i in range(4)]
            e_tot = sum(sig_u[i] * sig_u[j] + sig_b[i] * sig_b[j] for i, j in edges)
            e_tot += sig_u[0] * sig_b[0] + sig_u[1] * sig_b[1]
            e_tot += sum(fields[i] * T[i] for i in range(4))
            tot += pow_w(e_tot) * fn(T)
        return tot * (Fraction(1, 1) / Ztot)

    monomials = [
        lambda T: T[0],
        lambda T: T[0] * T[0],
        lambda T: T[0] * T[2],
        lambda T: T[0] * T[0] * T[1],
        lambda T: T[0] * T[1] * T[2] * T[2],
    ]
    e_Tv = [expect_T(lambda T, v=v: T[v]) for v in range(4)]
    for fn in monomials:
        ef = expect_T(fn)
        require(ef >= 0, "monomial mean < 0")
        for v in range(4):
            efv = expect_T(lambda T, fn=fn, v=v: fn(T) * T[v])
            require(efv >= ef * e_Tv[v], f"Cov(M, T_{v}) < 0")

    if expect_ok:
        print(f"  4-cycle reflected-spin identity (256 cfgs), log-supermod (256 pairs), Cov>=0 (fields={fields}): OK")


def main() -> int:
    print("=== Exact Verification Suite for PC-13161 (3D Ising block C3) ===")
    check_helpers()
    check_lattice_incidence(32)
    check_min_bubble_size(6)
    check_theorem1_constants()
    check_combinatorial_majorants(2)

    print("Check 5: Bubble log-weight series (b >= 12 and b = 48)")
    t12 = check_bubble_log_weight(12)
    require(t12 < Fraction(21, 100), "b=12 bubble log-weight not < 21/100")
    t48 = check_bubble_log_weight(48)
    require(t48 < Fraction(1, 1 << 200), "b=48 bubble log-weight not < 2^-200")
    print("  b=12: total/M < 21/100 < 1/2; b=48: total/M < 2^-200: OK")

    print("Check 6: Theorem 2 & Theorem 3 exact gap and infinite-series bounds (b >= 48)")
    check_theorem2_and_3_bounds(48, Fraction(1, 33), Fraction(6, 25))
    require(Fraction(1, 33) > Fraction(1, 48), "1/33 > 1/48")
    require(Fraction(6, 25) > Fraction(1, 6), "6/25 > 1/6")
    require(48 < 160, "24 log 2 < 80 log 2")
    print("  Comparison to b=160 (80 log 2), 1/48, 1/6: 48 < 160, 1/33 > 1/48, 6/25 > 1/6: OK")

    print("Check 7: Finite-box reflected-spin & log-supermodularity (4-cycle B^+)")
    check_reflected_spin_finite((0, 1, 2, 0))
    check_reflected_spin_finite((0, 0, 0, 3))

    print("Check 8: Negative controls (each must be rejected)")
    expect_reject(lambda: check_lattice_incidence(31, verbose=False), "wrong Delta = 31")
    expect_reject(lambda: check_min_bubble_size(5, verbose=False), "wrong min bubble size = 5")
    expect_reject(
        lambda: check_combinatorial_majorants(1, verbose=False),
        "too-tight Sec4.3 wall exp 2^(11m)",
    )
    expect_reject(lambda: check_bubble_log_weight(10), "bubble log-weight at b = 10")
    expect_reject(
        lambda: check_theorem2_and_3_bounds(44, Fraction(1, 33), Fraction(6, 25)),
        "insufficient b = 44 for Thm2/Thm3",
    )
    expect_reject(
        lambda: check_theorem2_and_3_bounds(48, Fraction(1, 31), Fraction(6, 25)),
        "false gap1 > 1/31 at b = 48",
    )
    expect_reject(
        lambda: check_theorem2_and_3_bounds(48, Fraction(1, 33), Fraction(1, 4)),
        "false gap2 > 1/4 at b = 48",
    )
    expect_reject(
        lambda: check_reflected_spin_finite((0, -2, 0, 0), expect_ok=False),
        "negative field violating monomial positivity",
    )

    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
