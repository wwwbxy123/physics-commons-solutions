"""Certified verification script for PC-90813 rigorous bounds.

All checks use exact integer/rational arithmetic, exact symbolic algebra
(sympy), or certified ball arithmetic (python-flint arb). No floating-point
literals, no float() conversions, and no assert statements are used.
"""

from fractions import Fraction
import itertools
import math
import sys

import flint
import sympy


def require(cond, msg):
    if not cond:
        sys.stdout.write("NOT VERIFIED\n")
        sys.stderr.write("VERIFICATION FAILED: " + msg + "\n")
        sys.exit(1)


def to_arb(q):
    if isinstance(q, int):
        return flint.arb(q)
    return flint.arb(q.numerator) / flint.arb(q.denominator)


def arb_upper_dec(x, digits):
    """Return a certified decimal string u >= sup(x) with `digits` decimals."""
    require(x.is_finite(), "non-finite arb in arb_upper_dec")
    scale = 10**digits
    y = x * scale
    lo = -1
    while not (flint.arb(lo) < y):
        lo *= 2
    hi = 1
    while not (y < flint.arb(hi)):
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if y <= flint.arb(mid):
            hi = mid
        else:
            lo = mid
    require(y <= flint.arb(hi), "upper rounding verification failed")
    return fmt_scaled_int(hi, digits)


def arb_lower_dec(x, digits):
    """Return a certified decimal string l <= inf(x) with `digits` decimals."""
    require(x.is_finite(), "non-finite arb in arb_lower_dec")
    scale = 10**digits
    y = x * scale
    lo = -1
    while not (flint.arb(lo) < y):
        lo *= 2
    hi = 1
    while not (y < flint.arb(hi)):
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if flint.arb(mid) <= y:
            lo = mid
        else:
            hi = mid
    require(flint.arb(lo) <= y, "lower rounding verification failed")
    return fmt_scaled_int(lo, digits)


def fmt_scaled_int(n, digits):
    if digits == 0:
        return str(n)
    neg = n < 0
    an = -n if neg else n
    s = str(an).rjust(digits + 1, "0")
    out = s[:-digits] + "." + s[-digits:]
    return ("-" + out) if neg else out


def det_int(mat):
    """Exact Bareiss determinant of a square list-of-lists integer matrix."""
    n = len(mat)
    if n == 0:
        return 1
    a = [row[:] for row in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        piv = k
        while piv < n and a[piv][k] == 0:
            piv += 1
        if piv == n:
            return 0
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            sign = -sign
        pk = a[k][k]
        for i in range(k + 1, n):
            aik = a[i][k]
            row_i = a[i]
            row_k = a[k]
            for j in range(k + 1, n):
                num = pk * row_i[j] - aik * row_k[j]
                q, rem = divmod(num, prev)
                require(rem == 0, "Bareiss non-exact division")
                row_i[j] = q
            row_i[k] = 0
        prev = pk
    return sign * a[n - 1][n - 1]


def submat(mat, rows, cols):
    return [[mat[r][c] for c in cols] for r in rows]


def build_two_m_sparse(L):
    """Return [2*M_0, 2*M_1, 2*M_2] as dicts (i, j) -> int in {-2, -1, 1, 2}."""
    mats = [{}, {}, {}]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                i = (x * L + y) * L + z
                etas = (1, -1 if (x & 1) else 1, -1 if ((x + y) & 1) else 1)
                for a in range(3):
                    for sgn in (1, -1):
                        c = [x, y, z]
                        c[a] += sgn
                        bc = -1 if (c[a] < 0 or c[a] >= L) else 1
                        c[a] %= L
                        j = (c[0] * L + c[1]) * L + c[2]
                        val = sgn * etas[a] * bc
                        mats[a][(i, j)] = mats[a].get((i, j), 0) + val
    for a in range(3):
        mats[a] = {k: v for k, v in mats[a].items() if v != 0}
    return mats


def sparse_to_dense(d, n):
    m = [[0] * n for _ in range(n)]
    for (i, j), v in d.items():
        m[i][j] = v
    return m


def sparse_add(a, b, ca=1, cb=1):
    out = {}
    for k, v in a.items():
        out[k] = ca * v
    for k, v in b.items():
        nv = out.get(k, 0) + cb * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return {k: v for k, v in out.items() if v != 0}


def sparse_mul(a, b):
    b_rows = {}
    for (k, j), v in b.items():
        b_rows.setdefault(k, []).append((j, v))
    out = {}
    for (i, k), va in a.items():
        for j, vb in b_rows.get(k, ()):
            nv = out.get((i, j), 0) + va * vb
            if nv == 0:
                out.pop((i, j), None)
            else:
                out[(i, j)] = nv
    return out


def sparse_T(a):
    return {(j, i): v for (i, j), v in a.items()}


def sparse_id(n):
    return {(i, i): 1 for i in range(n)}


def check_arb_semantics():
    """Confirm python-flint arb comparisons are strict across the whole ball."""
    x = flint.arb(1)
    eps = flint.arb(1) / 10
    ball = x.union(x + eps)
    require(not (ball < flint.arb(105) / 100), "arb < failed strictness")
    require(ball < flint.arb(12) / 10, "arb < failed true inequality")
    require(not (flint.arb(105) / 100 < ball), "arb > failed strictness")
    require(not (ball <= flint.arb(105) / 100), "arb <= failed strictness")
    require(not (flint.arb(105) / 100 <= ball), "arb >= failed strictness")
    require(ball <= flint.arb(12) / 10, "arb <= failed true inequality")
    require(flint.arb(9) / 10 <= ball, "arb >= failed true inequality")
    print("CHECK_0 arb_strict_ball_semantics OK")


def check_z2_and_duality():
    """Verify Z_2(U), M_2^2, M_4^2, HS identity, positivity, and <u_(1,1,1) ubar_0>."""
    two_m2_list = build_two_m_sparse(2)
    two_m2 = sparse_add(sparse_add(two_m2_list[0], two_m2_list[1]), two_m2_list[2])
    # On L = 2, entries of M_2 are in {-1, 0, 1}, so 2*M_2 has entries in {-2, 0, 2}.
    m2 = [[0] * 8 for _ in range(8)]
    for (i, j), v in two_m2.items():
        q, rem = divmod(v, 2)
        require(rem == 0, "M_2 entry not integral")
        m2[i][j] = q
    for i in range(8):
        for j in range(8):
            require(m2[i][j] == -m2[j][i], "M_2 not skew-symmetric")
    # M_2^2 = -3 I_8
    for i in range(8):
        for j in range(8):
            s = sum(m2[i][k] * m2[k][j] for k in range(8))
            require(s == (-3 if i == j else 0), "M_2^2 != -3 I")

    # Monomer expansion of Z_2(U)
    coeffs = [0] * 9
    all_sites = list(range(8))
    for r in range(9):
        for nset in itertools.combinations(all_sites, r):
            bset = [i for i in all_sites if i not in nset]
            d = det_int(submat(m2, bset, bset))
            require(d >= 0, "det M_B < 0")
            coeffs[r] += d * d
    expected = [6561, 0, 972, 0, 126, 0, 12, 0, 1]
    require(coeffs == expected, f"Z_2(U) mismatch: {coeffs}")

    # Exact duality: U^8 Z_2(9/U) = 3^8 Z_2(U) => c_k * 9^k = 3^8 * c_{8-k}
    for k in range(9):
        require(coeffs[k] * (9**k) == (3**8) * coeffs[8 - k], "Z_2 duality failed")

    # Exact symbolic HS verification: (1/256) sum_sigma det(M_2 + s sigma)^2 = Z_2(s^2)
    s_sym = sympy.Symbol("s")
    m2_sym = sympy.Matrix(m2)
    hs_sum = sympy.Integer(0)
    for sig in itertools.product((-1, 1), repeat=8):
        kmat = m2_sym + s_sym * sympy.diag(*sig)
        d = sympy.expand(kmat.det())
        hs_sum += sympy.expand(d * d)
    hs_poly = sympy.Poly(hs_sum, s_sym)
    for deg in range(17):
        got = int(hs_poly.nth(deg))
        want = 256 * coeffs[deg // 2] if (deg % 2 == 0) else 0
        require(got == want, f"HS mismatch at s^{deg}: {got} vs {want}")

    # Exact L = 2, U = 1 bilinear positivity and <sigma_x sigma_y> = 2(<uu>+<ud>)
    z2_u1 = sum(coeffs)
    require(z2_u1 == 7672, "Z_2(1) != 7672")
    par = [((i >> 2) + ((i >> 1) & 1) + (i & 1)) & 1 for i in range(8)]
    uu_num = [0] * 8
    ud_num = [0] * 8
    for r in range(9):
        for nset in itertools.combinations(all_sites, r):
            if 0 in nset:
                continue
            bset = [i for i in all_sites if i not in nset]
            db = det_int(submat(m2, bset, bset))
            b_no0 = [i for i in bset if i != 0]
            d_no0 = det_int(submat(m2, b_no0, b_no0))
            for x in range(1, 8):
                if x in nset:
                    continue
                b_nox = [i for i in bset if i != x]
                b_no0x = [i for i in b_no0 if i != x]
                uu_num[x] += det_int(submat(m2, b_no0x, b_no0x)) * db
                ud_num[x] += d_no0 * det_int(submat(m2, b_nox, b_nox))
    ss_num = [0] * 8
    for sig in itertools.product((-1, 1), repeat=8):
        kmat = [row[:] for row in m2]
        for i in range(8):
            kmat[i][i] += sig[i]
        dk = det_int(kmat)
        w = dk * dk
        for x in range(1, 8):
            ss_num[x] += w * sig[0] * sig[x]
    for x in range(1, 8):
        require(uu_num[x] >= 0 and ud_num[x] >= 0, "negative bilinear on L=2")
        if par[x] == 0:
            require(uu_num[x] == 0, "same-parity <uu> nonzero")
        else:
            require(ud_num[x] == 0, "opposite-parity <ud> nonzero")
        require(
            ss_num[x] == 256 * 2 * (uu_num[x] + ud_num[x]),
            f"HS spin-bilinear mismatch at x={x}",
        )

    # Exact <u_{(1,1,1)} ubar_0>_{2,1} = 0 (index 7) via Cramer's rule in HS representation
    g7_num = 0
    for sig in itertools.product((-1, 1), repeat=8):
        kmat = [row[:] for row in m2]
        for i in range(8):
            kmat[i][i] += sig[i]
        dk = det_int(kmat)
        # (K^{-1})_{7, 0} * det(K) = (-1)^{7+0} det K_{[0..7]\{0}, [0..7]\{7}}
        cof = -det_int(submat(kmat, list(range(1, 8)), list(range(0, 7))))
        g7_num += dk * cof
    require(g7_num == 0, f"<u_(1,1,1) ubar_0>_{{2,1}} != 0: {g7_num}")

    # Verify M_4^2 = -(3/2) I_64, i.e., (2 M_4)^2 = -6 I_64
    two_m4_list = build_two_m_sparse(4)
    two_m4 = sparse_add(sparse_add(two_m4_list[0], two_m4_list[1]), two_m4_list[2])
    two_m4_sq = sparse_mul(two_m4, two_m4)
    require(two_m4_sq == {(i, i): -6 for i in range(64)}, "M_4^2 != -(3/2) I")

    print("CHECK_1 Z2_poly=[6561,0,972,0,126,0,12,0,1] duality HS_positivity M4_sq OK")


def check_theorem3_identities():
    """Verify Cauchy-Binet RP identity, M block structure, and det(X+Y) matching."""
    # Exact Cauchy-Binet identity on 4x4 integer matrices (incl. singular X, Y, deg B)
    cases = [
        (
            [[1, 2, -1, 0], [1, 2, -1, 0], [3, 0, 1, -2], [-1, 1, 2, 1]],
            [[2, -1, 0, 1], [1, 3, -2, 0], [0, 1, 1, -1], [-2, 0, 2, 3]],
            [1, 0, 2, 0],
        ),
        (
            [[2, 1, 0, -1], [-1, 2, 3, 0], [1, 0, 1, 2], [0, -1, 2, 1]],
            [[1, 0, 0, 2], [3, -1, 0, 1], [-2, 2, 0, -1], [0, 1, 0, 3]],
            [1, 1, 0, 1],
        ),
        (
            [[0, 1, -2, 1], [-1, 0, 1, -1], [2, -1, 0, 2], [-1, 1, -2, 0]],
            [[0, -1, 1, 2], [1, 0, -2, 1], [-1, 2, 0, -1], [-2, -1, 1, 0]],
            [1, 0, 0, 1],
        ),
        (
            [[3, -1, 2, 0], [0, 2, -1, 1], [1, 0, 3, -2], [-2, 1, 0, 2]],
            [[-1, 2, 1, 0], [3, 0, -2, 1], [0, -1, 2, 3], [2, 1, -1, 0]],
            [2, 1, 3, 1],
        ),
    ]
    idx4 = list(range(4))
    for X, Y, b in cases:
        K = [[0] * 8 for _ in range(8)]
        for i in range(4):
            for j in range(4):
                K[i][j] = X[i][j]
                K[i + 4][j + 4] = Y[j][i]
            K[i][i + 4] = b[i]
            K[i + 4][i] = -b[i]
        lhs = det_int(K)
        rhs = 0
        for k in range(5):
            for S in itertools.combinations(idx4, k):
                Sc = [i for i in idx4 if i not in S]
                bs = math.prod(b[s] for s in S)
                for T in itertools.combinations(idx4, k):
                    Tc = [i for i in idx4 if i not in T]
                    bt = math.prod(b[t] for t in T)
                    rhs += bs * bt * det_int(submat(X, Tc, Sc)) * det_int(submat(Y, Tc, Sc))
        require(lhs == rhs, "Cauchy-Binet RP identity failed")

    # Exact block split of 2*M_L under theta(x1,x2,x3) = (L-1-x1,x2,x3) on L=2,4,6
    for L in (2, 4, 6):
        ml = build_two_m_sparse(L)
        two_m = sparse_add(sparse_add(ml[0], ml[1]), ml[2])
        hp = [((x * L + y) * L + z) for x in range(L // 2) for y in range(L) for z in range(L)]
        hm = [(((L - 1 - x) * L + y) * L + z) for x in range(L // 2) for y in range(L) for z in range(L)]
        hp_pos = {v: i for i, v in enumerate(hp)}
        hm_pos = {v: i for i, v in enumerate(hm)}
        app, amm, apm = {}, {}, {}
        for (u, v), val in two_m.items():
            if u in hp_pos and v in hp_pos:
                app[(hp_pos[u], hp_pos[v])] = val
            elif u in hm_pos and v in hm_pos:
                amm[(hm_pos[u], hm_pos[v])] = val
            elif u in hp_pos and v in hm_pos:
                apm[(hp_pos[u], hm_pos[v])] = val
        require(amm == {k: -v for k, v in app.items()}, f"M_-- != -M_++ at L={L}")
        want_b = {2} if L == 2 else {1}
        for (i, j), val in apm.items():
            require(i == j and val in want_b, f"M_+- not nonnegative diag at L={L}")
        require(sparse_T(two_m) == {k: -v for k, v in two_m.items()}, f"M not skew at L={L}")

    # Exact matching expansion of det(X + Y) on sparse Y (4x4 integer test)
    X = [[2, -1, 1, 0], [0, 3, -1, 2], [1, 1, 2, -1], [-1, 0, 1, 3]]
    Y = [[0, 1, 0, 0], [0, 0, -2, 0], [1, 0, 0, 0], [0, 0, 0, 3]]
    XY = [[X[i][j] + Y[i][j] for j in range(4)] for i in range(4)]
    lhs = det_int(XY)
    edges = [(i, j, Y[i][j]) for i in range(4) for j in range(4) if Y[i][j] != 0]
    rhs = 0
    for k in range(len(edges) + 1):
        for F in itertools.combinations(edges, k):
            rs = [e[0] for e in F]
            cs = [e[1] for e in F]
            if len(set(rs)) < k or len(set(cs)) < k:
                continue
            rc = [i for i in range(4) if i not in rs]
            cc = [j for j in range(4) if j not in cs]
            inv = sum(1 for a in range(k) for b in range(a + 1, k) if cs[a] > cs[b])
            sgn = -1 if ((sum(rs) + sum(cs) + inv) & 1) else 1
            rhs += sgn * math.prod(e[2] for e in F) * det_int(submat(X, rc, cc))
    require(lhs == rhs, "det(X+Y) matching expansion failed")

    print("CHECK_2 theorem3_RP_CauchyBinet_blocks_L246_matching OK")


def check_theorem2():
    """Verify Ihara-Bass trace, plaquette activity, S_NB bound, and U_+ = 319/50."""
    # 1. Symbolic 6x6 Ihara-Bass determinant
    z = sympy.Symbol("z")
    u1, u2, u3 = sympy.symbols("u1 u2 u3")
    phases = [u1, u2, u3, 1 / u1, 1 / u2, 1 / u3]
    Tq = sympy.Matrix(
        6,
        6,
        lambda i, j: phases[i] if (j != (i + 3) % 6) else sympy.Integer(0),
    )
    det_expr = sympy.expand((sympy.eye(6) - z * Tq).det())
    lam = u1 + 1 / u1 + u2 + 1 / u2 + u3 + 1 / u3
    want_expr = sympy.expand((1 - z**2) ** 2 * (1 - z * lam + 5 * z**2))
    require(det_expr == want_expr, "Ihara-Bass 6x6 determinant mismatch")

    # 2. Exact closed tailless non-backtracking walks nb_{2k} for k = 1..24
    K = 24
    a_s = []
    for k in range(K + 1):
        f2k = math.factorial(2 * k)
        s = 0
        for i in range(k + 1):
            fi = math.factorial(i)
            for j in range(k + 1 - i):
                den = (fi * math.factorial(j) * math.factorial(k - i - j)) ** 2
                q, rem = divmod(f2k, den)
                require(rem == 0, "a_srw non-exact division")
                s += q
        a_s.append(s)
    g_s = [
        sum(math.comb(2 * k - s, s) * ((-5) ** s) * a_s[k - s] for s in range(k + 1))
        for k in range(K + 1)
    ]
    nb = [0] + [4 + g_s[k] - 5 * g_s[k - 1] for k in range(1, K + 1)]
    require(nb[1:5] == [0, 24, 264, 4584], f"nb[1..4] unexpected: {nb[1:5]}")

    # Direct exact enumeration on Z^3 for lengths 2, 4, 6 (starting step fixed to +e1, *6)
    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (0, -1, 0), (0, 0, -1)]
    # State: (x, y, z, last_dir) -> count
    states = {(1, 0, 0, 0): 1}
    for step in range(2, 7):
        nxt = {}
        for (x, y, zc, ld), cnt in states.items():
            for nd in range(6):
                if nd == (ld + 3) % 6:
                    continue
                dx, dy, dz = dirs[nd]
                key = (x + dx, y + dy, zc + dz, nd)
                nxt[key] = nxt.get(key, 0) + cnt
        states = nxt
        if step % 2 == 0:
            # Tailless: last_dir != -(+e1) = 3
            cnt_closed = 6 * sum(
                cnt for (x, y, zc, ld), cnt in states.items()
                if x == 0 and y == 0 and zc == 0 and ld != 3
            )
            require(cnt_closed == nb[step // 2], f"DFS nb_{step} mismatch")

    # 3. Exact plaquette count through 0 and activity 7/128 on L = 6 (incl. boundary)
    L = 6
    ml = build_two_m_sparse(L)
    two_m6 = sparse_add(sparse_add(ml[0], ml[1]), ml[2])
    def id6(x, y, zc):
        return ((x % L) * L + (y % L)) * L + (zc % L)
    plaquettes_0 = set()
    for a in range(3):
        for b in range(a + 1, 3):
            for sa in (-1, 1):
                for sb in (-1, 1):
                    v0 = [0, 0, 0]
                    v1 = [0, 0, 0]; v1[a] = sa
                    v2 = [0, 0, 0]; v2[a] = sa; v2[b] = sb
                    v3 = [0, 0, 0]; v3[b] = sb
                    cyc = [id6(*v0), id6(*v1), id6(*v2), id6(*v3)]
                    plaquettes_0.add(frozenset(cyc))
                    prod_2m = (
                        two_m6[(cyc[0], cyc[1])]
                        * two_m6[(cyc[1], cyc[2])]
                        * two_m6[(cyc[2], cyc[3])]
                        * two_m6[(cyc[3], cyc[0])]
                    )
                    require(prod_2m == -1, f"plaquette flux != -1: {prod_2m}")
                    mat_p = [[two_m6.get((u, v), 0) for v in cyc] for u in cyc]
                    dp = det_int(mat_p)  # det(2 M_P) = 16 det(M_P)
                    require(dp == 4, f"det(2 M_P) != 4: {dp}")
                    # phi_L(P; 1) = det(M_P)^2 - 2*(1/16)^2 = (4/16)^2 - 2/256 = 7/128
                    act = Fraction(dp, 16) ** 2 - 2 * Fraction(1, 256)
                    require(act == Fraction(7, 128), "plaquette activity != 7/128")
    require(len(plaquettes_0) == 12, "plaquette count != 12")
    require(12 * Fraction(7, 128) == Fraction(21, 32), "plaquette sum != 21/32")

    # 4. Certified arb upper bound on S_NB^{(L)}(999/5000) for all even L >= 10000
    z0_q = Fraction(999, 5000)
    z0 = to_arb(z0_q)
    gap = (1 - z0) * (1 - 5 * z0)
    require(gap > 0, "gap <= 0")
    ts = [flint.arb(0)]
    for k in range(-10, 15):
        base = flint.arb(2) ** k
        step = base / 128
        for j in range(128):
            ts.append(base + j * step)
    ts.append(flint.arb(2) ** 15)
    tot = flint.arb(0)
    for i in range(len(ts) - 1):
        t_i = ts[i]
        u = 2 * z0 * t_i
        tot += (ts[i + 1] - t_i) * (-gap * t_i).exp() * ((-u).exp() * u.bessel_i(0)) ** 3
    T_inf = flint.arb(2) ** 15
    uT = 2 * z0 * T_inf
    tail_inf = (-gap * T_inf).exp() / gap * ((-uT).exp() * uT.bessel_i(0)) ** 3
    S_inf = 6 * z0**2 + 4 * z0**2 / (1 - z0**2) - 1 + (1 - 5 * z0**2) * (tot + tail_inf)

    L0 = 10000
    require(L0 % 2 == 0 and L0 >= 2 * K and L0 >= 6, "invalid L0")
    T_L = flint.arb(30000)
    tail_L = (-gap * T_L).exp() / gap
    main_L = (
        6 * T_L
        * (2 * z0 * T_L * (flint.arb(1).cosh() - 1) - L0).exp()
        / (1 - flint.arb(-L0).exp())
    )
    diff_S = (1 - 5 * z0**2) * (tail_L + main_L)
    S_L = S_inf + diff_S
    S_cap_q = Fraction(40075, 100000)
    require(S_L < to_arb(S_cap_q), "S_L exceeds 40075/100000")

    # 5. Exact Fraction post-fixed-point f[a][b] >= (T f)[a][b] (no floats)
    q = [Fraction(0)] * (K + 1)
    q[1] = 6 * z0_q**2
    for k in range(2, K):
        q[k] = nb[k] * z0_q ** (2 * k)
    q[K] = S_cap_q - sum(q[1:K])
    require(q[K] > 0, "q[K] <= 0")
    require(sum(q[1 : K + 1]) == S_cap_q and S_cap_q < 1, "q sum invalid")

    # Integer fixed-point iteration scaled by Df = 10**12 to generate candidate f
    Df = 10**12
    q_int = [((x.numerator * Df) + x.denominator - 1) // x.denominator for x in q]
    fi = [[0] * (K + 1) for _ in range(K + 1)]
    for i in range(3, K + 1):
        fi[i][i] = Df
    for _ in range(350):
        nf = [row[:] for row in fi]
        for ia in range(K + 1):
            for ib in range(K + 1):
                if (ia == K and ib == K) or (ia == ib and ia >= 3):
                    nf[ia][ib] = Df
                    continue
                bu = sum(q_int[k] * fi[min(K, ia + k)][ib] for k in range(1, K + 1)) // Df
                bd = sum(q_int[k] * fi[ia][min(K, ib + k)] for k in range(1, K + 1)) // Df
                if ib == 0 and ia >= 1:
                    nf[ia][ib] = bd
                elif ia == 0 and ib >= 1:
                    nf[ia][ib] = bu
                else:
                    nf[ia][ib] = max(bu, bd)
        fi = nf

    fq = [[Fraction(0)] * (K + 1) for _ in range(K + 1)]
    for ia in range(K + 1):
        for ib in range(K + 1):
            if (ia == K and ib == K) or (ia == ib and ia >= 3):
                fq[ia][ib] = Fraction(1)
            else:
                fq[ia][ib] = min(Fraction(1), Fraction(fi[ia][ib] + 1000, Df))

    for ia in range(K + 1):
        for ib in range(K + 1):
            require(0 <= fq[ia][ib] <= 1, "fq out of [0, 1]")
            if (ia == K and ib == K) or (ia == ib and ia >= 3):
                require(fq[ia][ib] == 1, "boundary fq != 1")
                continue
            bu = sum(q[k] * fq[min(K, ia + k)][ib] for k in range(1, K + 1))
            bd = sum(q[k] * fq[ia][min(K, ib + k)] for k in range(1, K + 1))
            if ib == 0 and ia >= 1:
                req = bd
            elif ia == 0 and ib >= 1:
                req = bu
            else:
                req = max(bu, bd)
            require(fq[ia][ib] >= req, f"post-fixed-point failed at ({ia},{ib})")

    tb_q = sum(q[k] * fq[k][0] for k in range(1, K + 1))

    # 6. Verify Fernandez-Procacci criterion at U_+ = 319/50 with exact t_*, r_a
    U_plus = Fraction(319, 50)
    t_star = Fraction(10187, 10000)
    r_alpha = Fraction(20001, 20000)
    c_scale = 4 * z0_q**2
    s_tilt = t_star * r_alpha
    require(t_star > 1 and r_alpha > 1, "t_* or r_alpha <= 1")
    require(s_tilt < c_scale * U_plus, "s_tilt >= 4 z0^2 U_+")
    sigma_lhs = (
        Fraction(3, 8) * (s_tilt / U_plus) ** 2
        + Fraction(21, 32) * (s_tilt / U_plus) ** 4
        + tb_q * (s_tilt / (c_scale * U_plus)) ** 6
    )
    require(sigma_lhs < t_star - 1, "FP condition failed")
    alpha0 = to_arb(r_alpha).log()
    require(alpha0 > flint.arb(0), "alpha0 <= 0")
    u_open = U_plus / r_alpha  # U_+ * e^{-alpha0}

    print(
        f"CHECK_3 theorem2 L0={L0} S_L_hi={arb_upper_dec(S_L, 10)}"
        f" tb_hi={arb_upper_dec(to_arb(tb_q), 12)}"
        f" U_plus={U_plus} t_star={t_star} r_alpha={r_alpha}"
        f" sigma_hi={arb_upper_dec(to_arb(sigma_lhs), 10)}"
        f" alpha0_lo={arb_lower_dec(alpha0, 10)}"
        f" U_open_hi={arb_upper_dec(to_arb(u_open), 6)} OK"
    )


def check_theorem1_algebra():
    """Verify 8 lattice symmetries, Clifford matrices, and Chebyshev identities."""
    cell = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    gammas = []
    for a in range(3):
        G = [[0] * 8 for _ in range(8)]
        for i, (x, y, z) in enumerate(cell):
            if a == 0:
                e = 1
            elif a == 1:
                e = -1 if (x & 1) else 1
            else:
                e = -1 if ((x + y) & 1) else 1
            q = [x, y, z]
            q[a] ^= 1
            G[i][cell.index(tuple(q))] = e
        gammas.append(G)
    for a in range(3):
        for i in range(8):
            for j in range(8):
                require(gammas[a][i][j] == gammas[a][j][i], f"Gamma_{a} not symmetric")
        for b in range(3):
            for i in range(8):
                for j in range(8):
                    ac = sum(
                        gammas[a][i][k] * gammas[b][k][j]
                        + gammas[b][i][k] * gammas[a][k][j]
                        for k in range(8)
                    )
                    want = 2 if (a == b and i == j) else 0
                    require(ac == want, f"Clifford relation failed ({a},{b})")

    for L in (4, 6):
        n3 = L**3
        def idx(x, y, z):
            return ((x % L) * L + (y % L)) * L + (z % L)
        def bT(a, p):
            out = {}
            for x in range(L):
                for y in range(L):
                    for z in range(L):
                        c = [x, y, z]
                        c[a] += p
                        w, c[a] = divmod(c[a], L)
                        out[(idx(x, y, z), idx(*c))] = -1 if (w & 1) else 1
            return out
        def diag_fn(fn):
            return {
                (idx(x, y, z), idx(x, y, z)): fn(x, y, z)
                for x in range(L) for y in range(L) for z in range(L)
            }
        etas = [
            diag_fn(lambda x, y, z: 1),
            diag_fn(lambda x, y, z: -1 if (x & 1) else 1),
            diag_fn(lambda x, y, z: -1 if ((x + y) & 1) else 1),
        ]
        two_ms = [sparse_mul(etas[a], sparse_add(bT(a, 1), bT(a, -1), 1, -1)) for a in range(3)]
        xis = [
            diag_fn(lambda x, y, z: -1 if ((y + z) & 1) else 1),
            diag_fn(lambda x, y, z: -1 if (z & 1) else 1),
            diag_fn(lambda x, y, z: 1),
        ]
        Ss = [sparse_mul(xis[a], bT(a, 1)) for a in range(3)]
        Is = []
        for a in range(3):
            rm = {}
            for x in range(L):
                for y in range(L):
                    for z in range(L):
                        c = [x, y, z]
                        sgn = -1 if (c[a] & 1) else 1
                        if c[a] == 0:
                            sgn = -sgn
                        else:
                            c[a] = L - c[a]
                        rm[(idx(x, y, z), idx(*c))] = sgn
            Is.append(rm)
        W12 = {
            (idx(x, y, z), idx(y, x, z)): (-1 if ((x * y) & 1) else 1)
            for x in range(L) for y in range(L) for z in range(L)
        }
        W23 = {
            (idx(x, y, z), idx(x, z, y)): (-1 if ((y * z) & 1) else 1)
            for x in range(L) for y in range(L) for z in range(L)
        }
        eye = sparse_id(n3)
        for Q in Ss + Is + [W12, W23]:
            require(sparse_mul(Q, sparse_T(Q)) == eye, f"symmetry not orthogonal L={L}")
        for Q in Ss + Is:
            for a in range(3):
                require(
                    sparse_mul(sparse_mul(Q, two_ms[a]), sparse_T(Q)) == two_ms[a],
                    f"S/I invariance failed L={L}",
                )
        require(sparse_mul(sparse_mul(W12, two_ms[0]), W12) == two_ms[1], "W12 M0")
        require(sparse_mul(sparse_mul(W12, two_ms[1]), W12) == two_ms[0], "W12 M1")
        require(sparse_mul(sparse_mul(W12, two_ms[2]), W12) == two_ms[2], "W12 M2")
        require(sparse_mul(sparse_mul(W23, two_ms[0]), W23) == two_ms[0], "W23 M0")
        require(sparse_mul(sparse_mul(W23, two_ms[1]), W23) == two_ms[2], "W23 M1")
        require(sparse_mul(sparse_mul(W23, two_ms[2]), W23) == two_ms[1], "W23 M2")
        require(
            sparse_mul(sparse_mul(W12, W23), W12) == sparse_mul(sparse_mul(W23, W12), W23),
            f"W12 W23 W12 != W23 W12 W23 L={L}",
        )
        # Verify W12, W23 permute the single-step operators eta_a T_a
        eTs = [sparse_mul(etas[a], bT(a, 1)) for a in range(3)]
        require(sparse_mul(sparse_mul(W12, eTs[0]), W12) == eTs[1], "W12 eT0")
        require(sparse_mul(sparse_mul(W12, eTs[1]), W12) == eTs[0], "W12 eT1")
        require(sparse_mul(sparse_mul(W12, eTs[2]), W12) == eTs[2], "W12 eT2")
        require(sparse_mul(sparse_mul(W23, eTs[0]), W23) == eTs[0], "W23 eT0")
        require(sparse_mul(sparse_mul(W23, eTs[1]), W23) == eTs[2], "W23 eT1")
        require(sparse_mul(sparse_mul(W23, eTs[2]), W23) == eTs[1], "W23 eT2")

        # Verify S_1 S_2 S_3 is symmetric
        m123 = sparse_mul(sparse_mul(two_ms[0], two_ms[1]), two_ms[2])
        require(sparse_T(m123) == m123, f"M1 M2 M3 not symmetric L={L}")

        # Verify 1D Chebyshev identities:
        #   twoS(a, r) = eta_a (T^r - T^{-r}), twoC(a, r) = T^r + T^{-r}
        #   P(a, n) = sum_{m=-n..n step 2} T^m
        #   D(a, r) = twoS(a, r//2) P(a, r//2 - 1)  (= 2 S(r/2) P(r/2-1))
        #   B(a, r) = 2 sum_{k=1}^{(r-1)//2} D(a, 2k)
        def twoS(a, r):
            return sparse_mul(etas[a], sparse_add(bT(a, r), bT(a, -r), 1, -1))
        def twoC(a, r):
            return sparse_add(bT(a, r), bT(a, -r), 1, 1)
        def Pop(a, n):
            acc = {}
            for m in range(-n, n + 1, 2):
                acc = sparse_add(acc, bT(a, m), 1, 1)
            return acc
        def Dop(a, r):
            if r == 0:
                return {}
            return sparse_mul(twoS(a, r // 2), Pop(a, r // 2 - 1))
        def Bop(a, r):
            acc = {}
            for k in range(1, (r - 1) // 2 + 1):
                acc = sparse_add(acc, Dop(a, 2 * k), 1, 2)
            return acc

        for a in range(3):
            for r in range(1, L // 2 + 1, 2):
                # S(r) = M P(r-1) => twoS(r) = twoM P(r-1)
                require(twoS(a, r) == sparse_mul(two_ms[a], Pop(a, r - 1)), "S=MP")
                # S(r) - r M = M B(r) M => 2*(twoS(r) - r*twoM) = twoM B(r) twoM
                lhs = sparse_add(twoS(a, r), two_ms[a], 2, -2 * r)
                rhs = sparse_mul(sparse_mul(two_ms[a], Bop(a, r)), two_ms[a])
                require(lhs == rhs, f"S-rM=MBM L={L} r={r}")
                require(sparse_T(Bop(a, r)) == {k: -v for k, v in Bop(a, r).items()}, "B^T=-B")
                # row-0 l1 norm of S(r) is 1, i.e., row-0 l1 norm of twoS(r) is 2
                r0 = sum(abs(v) for (i, j), v in twoS(a, r).items() if i == 0)
                require(r0 == 2, f"row-0 norm twoS(r) L={L} r={r}")
            for r in range(0, L // 2, 2):
                # C(r) - I = M D(r) = D(r) M => twoC(r) - 2 I = twoM D(r) = D(r) twoM
                lhs = sparse_add(twoC(a, r), eye, 1, -2)
                require(lhs == sparse_mul(two_ms[a], Dop(a, r)), f"C-I=MD L={L} r={r}")
                require(lhs == sparse_mul(Dop(a, r), two_ms[a]), f"C-I=DM L={L} r={r}")
                require(sparse_T(Dop(a, r)) == {k: -v for k, v in Dop(a, r).items()}, "D^T=-D")
                r0 = sum(abs(v) for (i, j), v in twoC(a, r).items() if i == 0)
                require(r0 == 2, f"row-0 norm twoC(r) L={L} r={r}")
            if (L // 2) % 2 == 0:
                require(twoC(a, L // 2) == {}, "C(L/2) != 0 for L=0 mod 4")
        # Verify S_mu and I_mu invariance of sample P, D, B on L = 6 (skipped on L = 4)
        if L == 6:
            for Q in Ss + Is:
                require(sparse_mul(sparse_mul(Q, Pop(0, 2)), sparse_T(Q)) == Pop(0, 2), "P inv")
                require(sparse_mul(sparse_mul(Q, Bop(0, 3)), sparse_T(Q)) == Bop(0, 3), "B inv")
                require(sparse_mul(sparse_mul(Q, Dop(1, 2)), sparse_T(Q)) == Dop(1, 2), "D inv")
            # Verify 3D W_23-equivariant odd-parity identity (72) on L = 6 (incl. H_13 != 0).
            # Multiply (72) by 32:
            #   32*(S1 C2 C3 - r1 M1) = 4*twoS1 twoC2 twoC3 - 16*r1*twoM1
            #   32*M1 (B1 C2 C3) M1   = 2*twoM1 B1 twoC2 twoC3 twoM1
            #   32*(1/2)*M1 H_12 M2   = twoM1 (r1*(D2 twoC3 + 2*D2)) twoM2  (similarly H_13)
            for r1, r2, r3 in ((3, 2, 0), (3, 2, 2)):
                op32 = sparse_add(
                    sparse_mul(sparse_mul(twoS(0, r1), twoC(1, r2)), twoC(2, r3)),
                    two_ms[0],
                    4,
                    -16 * r1,
                )
                t11 = sparse_mul(
                    sparse_mul(two_ms[0], sparse_mul(sparse_mul(Bop(0, r1), twoC(1, r2)), twoC(2, r3))),
                    two_ms[0],
                )
                h12 = sparse_add(sparse_mul(Dop(1, r2), twoC(2, r3)), Dop(1, r2), r1, 2 * r1)
                h13 = sparse_add(sparse_mul(Dop(2, r3), twoC(1, r2)), Dop(2, r3), r1, 2 * r1)
                rhs32 = {k: 2 * v for k, v in t11.items()}
                for a_l, h_m, a_r in (
                    (0, h12, 1),
                    (1, h12, 0),
                    (0, h13, 2),
                    (2, h13, 0),
                ):
                    rhs32 = sparse_add(
                        rhs32,
                        sparse_mul(sparse_mul(two_ms[a_l], h_m), two_ms[a_r]),
                        1,
                        1,
                    )
                require(op32 == rhs32, f"3D odd-parity (72) failed on L=6 at {(r1, r2, r3)}")

            # Verify exact even-parity left and right factorizations on L = 6, including
            # nonzero all-even triples r in R_6^(000) \ {0} (so c_I != c(0)) and all three
            # two-odd families, with W_23-invariant coefficients.
            # Scale every matrix by 48 so 48 * Phi(r) = 6 * twoPhi1 * twoPhi2 * twoPhi3
            # and M_beta * R_beta = (1/96) * twoM_beta * (48 * R_beta).
            def phi8(r1, r2, r3):
                f1 = twoS(0, r1) if (r1 & 1) else twoC(0, r1)
                f2 = twoS(1, r2) if (r2 & 1) else twoC(1, r2)
                f3 = twoS(2, r3) if (r3 & 1) else twoC(2, r3)
                return sparse_mul(sparse_mul(f1, f2), f3)

            def even_factors_48(r1, r2, r3):
                """Return (R_left_48, R_right_48) for Phi(r) - delta_{all-even} I."""
                odds = (r1 & 1, r2 & 1, r3 & 1)
                if odds == (0, 0, 0):
                    c0, c1, c2 = twoC(0, r1), twoC(1, r2), twoC(2, r3)
                    d0, d1, d2 = Dop(0, r1), Dop(1, r2), Dop(2, r3)
                    # 48 * (1/6) * D_1 * (2 C2 C3 + C2 + C3 + 2 I)
                    # = 8 * D_1 * ((twoC2 twoC3)/2 + twoC2/2 + twoC3/2 + 2 I)
                    # = 4 * D_1 * (twoC2 twoC3 + twoC2 + twoC3 + 4 I)
                    def r_all_even(da, cb, cc):
                        if not da:
                            return {}
                        mid = sparse_add(sparse_mul(cb, cc), cb, 1, 1)
                        mid = sparse_add(mid, cc, 1, 1)
                        mid = sparse_add(mid, eye, 1, 4)
                        return {k: 4 * v for k, v in sparse_mul(da, mid).items()}
                    rl = [r_all_even(d0, c1, c2), r_all_even(d1, c2, c0), r_all_even(d2, c0, c1)]
                    return rl, [dict(m) for m in rl]
                if odds == (1, 1, 0):
                    # 48 * (1/2) * P1 S2 C3 = 6 * P1 twoS2 twoC3
                    r_a = {k: 6 * v for k, v in sparse_mul(sparse_mul(Pop(0, r1 - 1), twoS(1, r2)), twoC(2, r3)).items()}
                    r_b = {k: -6 * v for k, v in sparse_mul(sparse_mul(twoS(0, r1), Pop(1, r2 - 1)), twoC(2, r3)).items()}
                    rl = [r_a, r_b, {}]
                elif odds == (1, 0, 1):
                    # S1 C2 S3 = -S3 S1 C2 = (1/2) M1 (P1 C2 S3) - (1/2) M3 (S1 C2 P3)
                    r_a = {k: 6 * v for k, v in sparse_mul(sparse_mul(Pop(0, r1 - 1), twoC(1, r2)), twoS(2, r3)).items()}
                    r_c = {k: -6 * v for k, v in sparse_mul(sparse_mul(twoS(0, r1), twoC(1, r2)), Pop(2, r3 - 1)).items()}
                    rl = [r_a, {}, r_c]
                else:
                    require(odds == (0, 1, 1), f"unexpected parity {odds}")
                    r_b = {k: 6 * v for k, v in sparse_mul(sparse_mul(twoC(0, r1), Pop(1, r2 - 1)), twoS(2, r3)).items()}
                    r_c = {k: -6 * v for k, v in sparse_mul(sparse_mul(twoC(0, r1), twoS(1, r2)), Pop(2, r3 - 1)).items()}
                    rl = [{}, r_b, r_c]
                rr = [{k: -v for k, v in m.items()} for m in rl]
                return rl, rr

            # W_23-invariant integer test kernel K_{0,1} (with c(0)=3, sum_{all-even} c = 10 != 3)
            even_coeffs = {
                (0, 0, 0): 3,
                (2, 0, 0): 5,
                (0, 2, 0): -2,
                (0, 0, 2): -2,
                (2, 2, 2): 6,
                (1, 1, 0): 4,
                (1, 0, 1): 4,
                (3, 2, 1): -3,
                (3, 1, 2): -3,
                (0, 3, 1): 7,
                (0, 1, 3): -7,
                (2, 3, 1): -1,
                (2, 1, 3): 1,
            }
            c_I = sum(v for r, v in even_coeffs.items() if (r[0] & 1) == 0 and (r[1] & 1) == 0 and (r[2] & 1) == 0)
            require(c_I == 10 and c_I != even_coeffs[(0, 0, 0)], "unexpected c_I")
            k01_96 = {}
            R_left_48 = [{}, {}, {}]
            R_right_48 = [{}, {}, {}]
            for r, coeff in even_coeffs.items():
                k01_96 = sparse_add(k01_96, phi8(*r), 1, 12 * coeff)
                rl, rr = even_factors_48(*r)
                for b in range(3):
                    R_left_48[b] = sparse_add(R_left_48[b], rl[b], 1, coeff)
                    R_right_48[b] = sparse_add(R_right_48[b], rr[b], 1, coeff)
            require(sparse_mul(sparse_mul(W23, k01_96), W23) == k01_96, "K_{0,1} not W23-inv")
            lhs_96 = sparse_add(k01_96, eye, 1, -96 * c_I)
            rhs_l_96 = {}
            rhs_r_96 = {}
            for b in range(3):
                rhs_l_96 = sparse_add(rhs_l_96, sparse_mul(two_ms[b], R_left_48[b]), 1, 1)
                rhs_r_96 = sparse_add(rhs_r_96, sparse_mul(R_right_48[b], two_ms[b]), 1, 1)
            require(lhs_96 == rhs_l_96, "even-parity left factorization failed on L=6")
            require(lhs_96 == rhs_r_96, "even-parity right factorization failed on L=6")
            # Confirm W_23-equivariance and S_mu, I_mu-invariance of R_left_48, R_right_48
            tau23 = (0, 2, 1)
            for b in range(3):
                require(
                    sparse_mul(sparse_mul(W23, R_left_48[b]), W23) == R_left_48[tau23[b]],
                    "R_left W23 equivariance failed",
                )
                for Q in Ss + Is:
                    require(
                        sparse_mul(sparse_mul(Q, R_left_48[b]), sparse_T(Q)) == R_left_48[b],
                        "R_left S/I inv failed",
                    )
                    require(
                        sparse_mul(sparse_mul(Q, R_right_48[b]), sparse_T(Q)) == R_right_48[b],
                        "R_right S/I inv failed",
                    )
            # Confirm K_{1,0} = -K_{0,1}^T gives K_{1,0} + c_I I = sum_b R_b^T M_b
            k10_96 = {k: -v for k, v in sparse_T(k01_96).items()}
            rhs_k10 = {}
            for b in range(3):
                rhs_k10 = sparse_add(rhs_k10, sparse_mul(sparse_T(R_left_48[b]), two_ms[b]), 1, 1)
            require(sparse_add(k10_96, eye, 1, 96 * c_I) == rhs_k10, "K_{1,0} factorization failed")
            # Confirm K_{0,2} = W12 K_{0,1} W12 and K_{0,3} = W23 K_{0,2} W23 factor with same c_I
            tau12 = (1, 0, 2)
            R2_48 = [sparse_mul(sparse_mul(W12, R_left_48[tau12[b]]), W12) for b in range(3)]
            R3_48 = [sparse_mul(sparse_mul(W23, R2_48[tau23[b]]), W23) for b in range(3)]
            k02_96 = sparse_mul(sparse_mul(W12, k01_96), W12)
            k03_96 = sparse_mul(sparse_mul(W23, k02_96), W23)
            for kmat, rlist, tag in ((k02_96, R2_48, "K02"), (k03_96, R3_48, "K03")):
                rhs = {}
                for b in range(3):
                    rhs = sparse_add(rhs, sparse_mul(two_ms[b], rlist[b]), 1, 1)
                require(sparse_add(kmat, eye, 1, -96 * c_I) == rhs, f"{tag} factorization failed")
            # Verify S_3-compatibility: W12 R3_{tau12(b)} W12 == R3_b (since tau12 fixes 3)
            for b in range(3):
                require(
                    sparse_mul(sparse_mul(W12, R3_48[tau12[b]]), W12) == R3_48[b],
                    "R3 W12 equivariance failed",
                )

    # Verify Lemma 5.3 symbolically as Laurent polynomials for 0 <= r <= 10 (incl. even r/2),
    # writing t for T_alpha (commuting with eta_alpha, eta_alpha^2 = 1).
    ts = sympy.Symbol("t")
    twoM_l = ts - ts ** (-1)
    def P_l(n):
        return sum((ts ** (-n + 2 * k) for k in range(n + 1)), sympy.Integer(0))
    def D_l(r):
        if r == 0:
            return sympy.Integer(0)
        return (ts ** (r // 2) - ts ** (-(r // 2))) * P_l(r // 2 - 1)
    def B_l(r):
        return 2 * sum((D_l(2 * k) for k in range(1, (r - 1) // 2 + 1)), sympy.Integer(0))
    for r in range(1, 11, 2):
        twoS_l = ts**r - ts ** (-r)
        require(sympy.expand(twoS_l - twoM_l * P_l(r - 1)) == 0, f"Laurent S=MP r={r}")
        require(sympy.expand(2 * (twoS_l - r * twoM_l) - twoM_l**2 * B_l(r)) == 0, f"Laurent S-rM=MBM r={r}")
        require(sympy.expand(P_l(r - 1) - P_l(r - 1).subs(ts, ts ** (-1))) == 0, f"Laurent P sym r={r}")
        require(sympy.expand(B_l(r) + B_l(r).subs(ts, ts ** (-1))) == 0, f"Laurent B skew r={r}")
        p_poly = sympy.Poly(sympy.expand(ts ** (r - 1) * P_l(r - 1)), ts)
        require(all(((e[0] - (r - 1)) & 1) == 0 for e in p_poly.monoms()), f"Laurent P parity r={r}")
    for r in range(0, 11, 2):
        twoC_l = ts**r + ts ** (-r)
        require(sympy.expand(twoC_l - 2 - twoM_l * D_l(r)) == 0, f"Laurent C-I=MD r={r}")
        require(sympy.expand(D_l(r) + D_l(r).subs(ts, ts ** (-1))) == 0, f"Laurent D skew r={r}")
        if r > 0:
            d_poly = sympy.Poly(sympy.expand(ts**r * D_l(r)), ts)
            require(all(((e[0] - r) & 1) == 1 for e in d_poly.monoms()), f"Laurent D parity r={r}")

    # Verify exact 1-step Gaussian Schur-complement shift identity for V_0 = -delta (ubar M u + dbar M d).
    # Splitting C = c0 + c1 with c0 = (1-chi1)/M, c1 = chi1/M and integrating out c0 gives
    # W_0 = -(delta / denom) * (ubar M u + dbar M d) with denom = 1 + delta*(1-chi1),
    # i.e. W_0 = -delta*(ubar M u + dbar M d) + V_1 with V_1 = (delta^2*(1-chi1)/denom)*(ubar M u + dbar M d).
    # Here a1_eff and z1_eff absorb the full W_0 directly (without splitting off V_1 into L_1, R_1, D_1);
    # we also verify a1_eff = A_1 + L_1 where A_1 = 1 - delta*(1-chi1) and L_1 = delta^2*(1-chi1)^2/denom.
    dlt, ch1 = sympy.symbols("dlt ch1")
    denom = 1 + dlt * (1 - ch1)
    A_1 = 1 - dlt * (1 - ch1)
    L_1 = dlt**2 * (1 - ch1) ** 2 / denom
    a1_eff = 1 - dlt * (1 - ch1) / denom
    z1_eff = 1 + dlt * ch1 / denom
    require(sympy.simplify((A_1 + L_1) - a1_eff) == 0, "toy A_1 + L_1 != a1_eff")
    require(
        sympy.simplify((1 + dlt * ch1 - dlt**2 * (1 - ch1) * ch1 / denom) - z1_eff) == 0,
        "toy Z_1 split mismatch",
    )
    g_tot = sympy.simplify(
        (1 - ch1) - dlt * (1 - ch1) ** 2 / denom + a1_eff**2 * ch1 / z1_eff
    )
    require(sympy.simplify(g_tot - 1 / (1 + dlt)) == 0, "toy G shift algebra failed")

    print("CHECK_4 theorem1_symmetries_Clifford_Chebyshev_L46_toyG OK")


def check_theorem1_constants():
    """Verify every numerical constant inequality in Theorem 1."""
    e1 = flint.arb(1).exp()
    pi = flint.arb.pi()

    # Analyticity strip constants (c_0 = 1/8, kappa_j = 2^{-j-3}, sigma_j = 2^{-j-2})
    s14 = (flint.arb(1) / 4).sinh() / (flint.arb(1) / 4)
    require(s14**2 < flint.arb(17) / 16, "sinh^2(1/4) bound")
    require(Fraction(51, 64) < Fraction(4, 5), "51/64 < 4/5")
    require(Fraction(51, 256) < Fraction(1, 5), "51/256 < 1/5")
    require((flint.arb(1) / 5).exp() < flint.arb(5) / 4, "exp(1/5) < 5/4")
    require((flint.arb(4) / 5).exp() < flint.arb(9) / 4, "exp(4/5) < 9/4")
    require((flint.arb(17) / 64) < flint.arb(1) / 3, "17/64 < 1/3")
    require(Fraction(51, 64) < Fraction(1, 1), "51/64 < 1")

    # 1D Riemann sum and Gram constant Gamma_0 = 5
    require((flint.arb(2) / e1).sqrt() + pi.sqrt() / 2 < flint.arb(2), "Theta_1 constant < 2")
    require(flint.arb(128) / (3 * pi.sqrt()) < flint.arb(25), "Gram constant < 25")
    require(flint.arb(7) / flint.arb(3).sqrt() < flint.arb(25), "J_L=0 Gram constant < 25")
    require(flint.arb(4) * flint.arb(3).sqrt() < flint.arb(25), "j=0<J_L Gram constant < 25")
    Gamma_0 = 5

    # Propagator bounds K_inf = 800, K_0 = 2_500_000, Omega_0 = 100_000
    require((pi / 2) ** (flint.arb(3) / 2) < flint.arb(2), "(pi/2)^(3/2) < 2")
    c14 = (flint.arb(1) / 4).cosh()
    require(c14 < flint.arb(26) / 25, "cosh(1/4) < 26/25")
    i0_bound = 12 * (flint.arb(4) / 5).exp() * c14**3
    require(i0_bound < flint.arb(30), "I_{0,r} < 30")
    for r in (1, 2, 3):
        cr = flint.arb(r) ** (flint.arb(r) / 2) * (-flint.arb(3 * r - 1) / 6).exp()
        ijr = 16 * (flint.arb(4) / 5).exp() * cr / (r + 1)
        require(ijr < flint.arb(30), f"I_{{j,{r}}} < 30")
    # C'_3 = max_{x>=0} (x+1)^{3/2} e^{-x/2} = 3^{3/2} e^{-1} < 2 (for G_lead)
    require(flint.arb(3) ** (flint.arb(3) / 2) / e1 < flint.arb(2), "C'_3 < 2")
    # Poisson wrap and sublattice shift and l1 sum
    require(1 / (1 - flint.arb(-4).exp()) < flint.arb(50) / 49, "1/(1-e^-4) < 50/49")
    pw = (flint.arb(2) / (1 - flint.arb(-4).exp())) ** 3
    sub = (flint.arb(9) / 8).exp()
    K_inf = 800
    K_0 = 2_500_000
    Omega_0 = 100_000
    require(pw * sub * 30 < flint.arb(K_inf), "K_inf < 800")
    require(1 - (-flint.arb(1) / 4).exp() >= flint.arb(7) / 32, "1 - e^-1/4 < 7/32")
    require(Fraction(1, 1) - Fraction(1, 8) == Fraction(7, 8), "1 - 1/8 != 7/8")
    require(4 * flint.arb(K_inf) * (flint.arb(64) / 7) ** 3 < flint.arb(K_0), "K_0 < 2.5e6")
    require(Omega_0 * Gamma_0**2 == K_0, "Omega_0 * Gamma_0^2 != K_0")
    # j = J_L bounds (both J_L >= 1 and J_L = 0)
    require(flint.arb(25) * flint.arb(3).exp() < flint.arb(K_inf), "J_L K_inf bound")
    require(4 * flint.arb(3).exp() * flint.arb(1024) / 3 < flint.arb(K_0), "J_L>=1 K_0 bound")
    require(
        4 * flint.arb(3).exp() * flint.arb(14) ** (flint.arb(3) / 2) * 7 / flint.arb(3).sqrt()
        < flint.arb(K_0),
        "J_L=0 K_0 bound",
    )
    require(flint.arb(2) / e1 < flint.arb(1) and flint.arb(4) / e1**2 < flint.arb(1), "x^r e^-x <= 1")
    # A_j-dressed bounds (|A_hat_j| <= 2): K_A_inf = 2 K_inf = 1600, K_A = 2 K_0 = 5_000_000
    K_A_inf = 2 * K_inf
    K_A = 2 * K_0
    require(flint.arb(50) * flint.arb(3).exp() < flint.arb(K_A_inf), "J_L K_A_inf bound")

    # Chebyshev exponential-moment bounds (kappa_j = 2^{-j-3})
    require(flint.arb(1024) / e1**2 < flint.arb(140), "(4/(e kappa_j))^2 < 140 * 4^j")
    require(flint.arb(16) / e1 < flint.arb(6), "2/(e kappa_j) < 6 * 2^j")
    require(flint.arb(8) / e1 < flint.arb(3), "1/(e kappa_j) < 3 * 2^j")

    # Bulk 2x2 recurrence: A = 100, h_j = 500 * 2^{-j}, h'_j = 515 * 2^{-j}
    r_h = Fraction(103, 200)
    require(8 * r_h**4 < Fraction(3, 5), "8 r_h^4 < 3/5")
    require(Fraction(71, 4) * 8 * r_h**2 < Fraction(40, 1), "C' < 40")
    eps0 = Fraction(1, 10**6)
    require(201 * eps0 <= Fraction(1, 100), "201 eps0 <= 1/100")
    require(Fraction(100, 99) * (201**2) * eps0 <= Fraction(1, 5), "quad <= 1/5")
    require(Fraction(3, 5) * Fraction(6, 5) <= Fraction(4, 5), "u_{j+1} closure")
    require(Fraction(1, 2) * 200 + 40 * Fraction(6, 5) <= 200 * Fraction(4, 5), "q_{j+1} closure")

    # |delta z_j| <= C_z eps0 (4/5)^j
    C_z = Fraction(3, 250_000 * Omega_0) * Fraction(6, 5)
    require(5 * C_z * eps0 * Fraction(5, 4) <= Fraction(1, 4), "|Z_j - 1| <= 1/4")
    # |Z_j(p+is) - Z_j(0)| and |A_j(p+is) - A_j(0)| geometric factors
    require(Fraction(4, 1) * Fraction(5, 4) * Fraction(5, 11) < Fraction(3, 1), "Z diff factor")
    require(
        Fraction(25, 16) * Fraction(16, 3) * Fraction(5, 4) * Fraction(5, 11) < Fraction(5, 1),
        "A diff factor",
    )

    # Two-point source 2x2 recurrence (l_j, m_j)
    require(6 * r_h * Fraction(100, 99) <= Fraction(7, 2), "6 r_h * 100/99 <= 7/2")
    require(2 * r_h**3 * Fraction(100, 99) <= Fraction(3, 10), "2 r_h^3 * 100/99 <= 3/10")
    require(Fraction(3, 2) * r_h**2 < 1, "m r_h^{2m} decreasing for m>=2")
    C_1 = Fraction(K_A, 515 * Omega_0)
    C_2 = 8 * r_h**4 * C_1
    require(C_1 <= Fraction(1, 10) and C_2 <= Fraction(1, 10), "C_1, C_2 <= 1/10")
    M_star = Fraction(1, 1)
    L_star = Fraction(100, 1)
    require(
        Fraction(3, 10) * (M_star + L_star * 201 * eps0) + C_2 * Fraction(6, 5)
        <= Fraction(4, 5) * M_star,
        "m_{j+1} closure",
    )
    require(
        Fraction(1, 2) * L_star
        + Fraction(7, 2) * (L_star * 201 * eps0 + M_star)
        + C_1 * 160
        <= Fraction(4, 5) * L_star,
        "l_{j+1} closure",
    )
    C_a = Fraction(1, 500) * Fraction(100, 99) * (L_star * 201 * eps0 + M_star)
    require(5 * C_a * eps0 <= Fraction(1, 4), "sum |a_j| <= 1/4")
    sum_beta = Fraction(50, 3) * C_z * eps0
    require(to_arb(sum_beta).exp() < flint.arb(5) / 4, "prod(1+|beta_l|) < 5/4")
    require(Fraction(5, 4) * Fraction(5, 4) < 2, "|A_hat_j| < 2")

    # Doubly-pinned 2x2 recurrence (d_j^{(2)}, d_j^{(>=4)})
    require((flint.arb(4) / e1) ** (flint.arb(1) / 4) + 1 <= 3, "(1+r)^{1/4} birth factor <= 3")
    require(512 * 25**4 < 625 * 24**4, "(4/5)*2^{1/4} < 24/25")
    require(4**4 * 2**1 < 5**4, "(4/5) < 2^{-1/4}")
    require(Fraction(4, 3) * r_h**2 < 1, "m r_h^{2m-2} decreasing for m>=3")
    require(Fraction(16, 9) * r_h**2 < 1, "m^2 r_h^{2m-2} decreasing for m>=3")
    require(4 * r_h**4 * Fraction(100, 99) <= Fraction(3, 10), "4 r_h^4 * 100/99 <= 3/10")
    require(4 * r_h**2 * Fraction(100, 99) <= Fraction(11, 10), "4 r_h^2 * 100/99 <= 11/10")
    P2 = Fraction(K_inf, Gamma_0**2) * Fraction(100, 99) * (L_star + M_star) ** 2 * eps0
    P3 = 2 * Fraction(K_A_inf, 500) * Fraction(100, 99) * (L_star + M_star)
    P4 = Fraction(K_A_inf * K_A, 250_000 * Omega_0) * Fraction(6, 5)
    B2 = 12 * (P2 * r_h**2 + P3 * 2 * r_h**2 + P4 * 4 * r_h**2)
    B4 = 12 * (P2 * r_h**4 + P3 * 3 * r_h**4 + P4 * 9 * r_h**4)
    D4 = Fraction(3000, 1)
    D2 = Fraction(400_000, 1)
    require(
        Fraction(3, 10) * (D4 + D2 * 201 * eps0) + B4 <= Fraction(24, 25) * D4,
        "D4 closure",
    )
    require(
        25 * (Fraction(11, 10) * D4 + B2) + 5 * Fraction(11, 10) * D2 * 201 * eps0 <= D2,
        "D2 closure",
    )

    # Initial coupling U_- = 10^{-22}
    U_minus = Fraction(1, 10**22)
    u0_at_Uminus = Fraction(Omega_0, 2) * U_minus * (515**4)
    require(u0_at_Uminus <= eps0, "u_0(U_-) > eps_0")

    # Clustering (C) ratios
    require(r_h * Fraction(100, 99) <= Fraction(53, 100), "clustering odd step")
    require(r_h**2 * Fraction(100, 99) <= Fraction(3, 10), "clustering even step")
    require(Fraction(53, 100) ** 2 < Fraction(29, 100), "0.53^2 < 0.29")
    require(Fraction(3, 10) ** 2 < Fraction(1, 8), "0.3 < 2^{-3/2}")
    # Also check c_{j+1}^{cl} <= 0.3 c_j^{cl} + 33 * 0.29^j K_k^2 => c_j^{cl} <= 3300 * 0.31^j K_k^2
    require(Fraction(K_inf, Gamma_0**2) * Fraction(100, 99) <= 33, "K_inf/Gamma_0^2 * 100/99 <= 33")
    require(Fraction(31, 100) ** 2 < Fraction(1, 8), "0.31 < 2^{-3/2}")
    require(Fraction(3, 10) * 3300 + 33 <= Fraction(31, 100) * 3300, "clustering D closure")
    require(Fraction(100, 99) * 3300 + 33 <= 3400, "clustering scalar coeff > 3400")

    print(
        f"CHECK_5 theorem1_constants Gamma0={Gamma_0} K_inf={K_inf} K_0={K_0}"
        f" Omega0={Omega_0} eps0={eps0} U_minus={U_minus}"
        f" u0_hi={arb_upper_dec(to_arb(u0_at_Uminus), 10)}"
        f" B2_hi={arb_upper_dec(to_arb(B2), 4)}"
        f" B4_hi={arb_upper_dec(to_arb(B4), 4)} OK"
    )


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("error: verify.py accepts no arguments\n")
        sys.exit(2)
    flint.ctx.dps = 60
    check_arb_semantics()
    check_z2_and_duality()
    check_theorem3_identities()
    check_theorem2()
    check_theorem1_algebra()
    check_theorem1_constants()
    print("VERIFIED")


if __name__ == "__main__":
    main()
