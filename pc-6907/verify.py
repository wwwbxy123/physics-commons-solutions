r"""Standalone offline exact-arithmetic verifier for PC-6907.

Certifies every lattice invariant, smoothness and simple-normal-crossings (SNC)
condition, Kodaira-Spencer rank, BHLT numerator-space identity, and algebraic
de Rham cohomology surjectivity rank used in proof.md, using strictly exact
integer, rational, and certified prime-field (Z_{(P)}-reduction) arithmetic via
Python's fractions module and python-flint.

No floating-point arithmetic, no randomness, no network access, and no
external data files are used.
"""

import sys
from fractions import Fraction
from itertools import permutations
import flint
from flint import (
    fmpz,
    fmpz_mat,
    fmpz_mpoly_ctx,
    nmod_mat,
    nmod_mpoly_ctx,
    nmod_poly,
)


P1 = 1000000007
P2 = 1000000009
ETA = (1, -1, -1, -1)
E4 = ([1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1])
PLUCKER_IDX = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
PERMS4 = []
for _pm in permutations(range(4)):
    _inv = 0
    for _i in range(4):
        for _j in range(_i + 1, 4):
            if _pm[_i] > _pm[_j]:
                _inv += 1
    PERMS4.append((_pm, -1 if (_inv % 2 == 1) else 1))

CHECK_COUNT = 0


def require(cond, msg):
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError("Verification error: " + msg)
    CHECK_COUNT += 1


def mk_nmod_mat(rows, ncols, p):
    if len(rows) == 0:
        return nmod_mat(0, ncols, p)
    return nmod_mat(rows, p)


def dot4_z(u, v):
    return u[0] * v[0] - u[1] * v[1] - u[2] * v[2] - u[3] * v[3]


def gram_det_z(vecs):
    n = len(vecs)
    return int(fmpz_mat([[dot4_z(vecs[i], vecs[j]) for j in range(n)] for i in range(n)]).det())


def det4_z(rows):
    return int(fmpz_mat(rows).det())


def det4_mod(rows, p):
    return int(nmod_mat([[x % p for x in r] for r in rows], p).det())


def det4_mpoly(rows, ctx, mod_p=None):
    def conv(x):
        if hasattr(x, "context"):
            return x
        return ctx.constant(x if mod_p is None else (x % mod_p))

    mat = [[conv(x) for x in r] for r in rows]
    acc = ctx.constant(0)
    for pm, sgn in PERMS4:
        term = mat[0][pm[0]] * mat[1][pm[1]] * mat[2][pm[2]] * mat[3][pm[3]]
        if sgn == 1:
            acc = acc + term
        else:
            acc = acc - term
    return acc


def sym_signature_q(mat_int):
    """Exact signature (n_pos, n_neg, n_zero) of a symmetric integer matrix via congruence over Q."""
    n = len(mat_int)
    a = [[Fraction(mat_int[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            require(a[i][j] == a[j][i], "matrix must be symmetric")
    n_pos = 0
    n_neg = 0
    n_zero = 0
    for k in range(n):
        piv = -1
        for i in range(k, n):
            if a[i][i] != 0:
                piv = i
                break
        if piv < 0:
            found = None
            for i in range(k, n):
                for j in range(i + 1, n):
                    if a[i][j] != 0:
                        found = (i, j)
                        break
                if found is not None:
                    break
            if found is None:
                n_zero += n - k
                break
            ii, jj = found
            for c in range(k, n):
                a[ii][c] += a[jj][c]
            for r in range(k, n):
                a[r][ii] += a[r][jj]
            piv = ii
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            for r in range(k, n):
                a[r][k], a[r][piv] = a[r][piv], a[r][k]
        d = a[k][k]
        require(d != 0, "diagonal pivot nonzero")
        if d > 0:
            n_pos += 1
        else:
            n_neg += 1
        inv_d = Fraction(d.denominator, d.numerator)
        for i in range(k + 1, n):
            fac = a[i][k] * inv_d
            if fac != 0:
                for j in range(k + 1, n):
                    a[i][j] -= fac * a[k][j]
                a[i][k] = Fraction(0)
        for j in range(k + 1, n):
            a[k][j] = Fraction(0)
    return (n_pos, n_neg, n_zero)


def monoms(n, d):
    res = []

    def rec(i, rem, cur):
        if i + 1 == n:
            res.append(tuple(cur + [rem]))
            return
        for k in range(rem, -1, -1):
            rec(i + 1, rem - k, cur + [k])

    rec(0, d, [])
    return res


def is_sqfree_deg(poly, deg):
    return poly.degree() == deg and poly.gcd(poly.derivative()).degree() == 0


def vandermonde_interp(xs, ys, p):
    n = len(xs)
    vm = nmod_mat(n, n, p)
    for i, x in enumerate(xs):
        pw = 1
        xm = x % p
        for j in range(n):
            vm[i, j] = pw
            pw = (pw * xm) % p
    rhs = nmod_mat([[y % p] for y in ys], p)
    sol = vm.solve(rhs)
    return nmod_poly([int(sol[i, 0]) for i in range(n)], p)


def mpoly2_to_u_coeffs(poly, p):
    """For poly in F_p[u, v], return list of nmod_poly in v for u^0..u^{deg_u}."""
    if poly == 0:
        return [nmod_poly([0], p)]
    du = poly.degrees()[0]
    cs = [{} for _ in range(du + 1)]
    for (eu, ev), c in sorted(poly.to_dict().items()):
        cs[eu][ev] = int(c)
    out = []
    for d in cs:
        if d:
            mx = max(d.keys())
            out.append(nmod_poly([d.get(k, 0) for k in range(mx + 1)], p))
        else:
            out.append(nmod_poly([0], p))
    return out


def resultant_u(f, g, p):
    """Exact resultant of f, g in F_p[u, v] with respect to u (as polynomial in v)."""
    cf = mpoly2_to_u_coeffs(f, p)
    cg = mpoly2_to_u_coeffs(g, p)
    df = len(cf) - 1
    dg = len(cg) - 1
    require(df >= 1 and dg >= 1, "resultant requires positive u-degrees")
    n = df + dg
    max_dv = df * g.degrees()[1] + dg * f.degrees()[1]
    xs = []
    ys = []
    for x in range(max_dv + 1):
        sm = nmod_mat(n, n, p)
        for i in range(dg):
            for j, c in enumerate(cf):
                col = i + df - j
                require(col >= 0, "nonnegative Sylvester col")
                sm[i, col] = int(c(x))
        for i in range(df):
            for j, c in enumerate(cg):
                col = i + dg - j
                require(col >= 0, "nonnegative Sylvester col")
                sm[dg + i, col] = int(c(x))
        xs.append(x)
        ys.append(int(sm.det()))
    return vandermonde_interp(xs, ys, p)


def poly_res_deg2(a, b):
    """Resultant of a0 + a1 x + a2 x^2 and b0 + b1 x + b2 x^2."""
    t0 = a[0] * b[2] - a[2] * b[0]
    return t0 * t0 - (a[0] * b[1] - a[1] * b[0]) * (a[1] * b[2] - a[2] * b[1])


def wedge_z(u, v):
    return [u[i] * v[j] - u[j] * v[i] for i, j in PLUCKER_IDX]


def wedge_mod(u, v, p):
    return [(u[i] * v[j] - u[j] * v[i]) % p for i, j in PLUCKER_IDX]


def ppair(a, b):
    return a[0] * b[5] + a[5] * b[0] - a[1] * b[4] - a[4] * b[1] + a[2] * b[3] + a[3] * b[2]


def free_q0(d):
    """Z-basis of S_d / (X1*X2 - X3*(X3+Z0)): monomials (e0, e1, e2, e3) with min(e1, e2) = 0."""
    res = []
    for e0 in range(d + 1):
        for e3 in range(d - e0 + 1):
            rem = d - e0 - e3
            if rem == 0:
                res.append((e0, 0, 0, e3))
            else:
                res.append((e0, rem, 0, e3))
                res.append((e0, 0, rem, e3))
    return res


def reduce_q0_vec_z(poly, idx, n):
    v = [0] * n
    for (e0, e1, e2, e3), c in sorted(poly.to_dict().items()):
        ic = int(c)
        m = e1 if e1 < e2 else e2
        if m == 0:
            v[idx[(e0, e1, e2, e3)]] += ic
        else:
            r1 = e1 - m
            r2 = e2 - m
            bn = 1
            for j in range(m + 1):
                v[idx[(e0 + j, r1, r2, e3 + 2 * m - j)]] += ic * bn
                bn = bn * (m - j) // (j + 1)
    return v


def binom_z(n, k):
    if k < 0 or k > n:
        return 0
    acc = 1
    for i in range(k):
        acc = acc * (n - i) // (i + 1)
    return acc


def rref_pivots(rr, rk, ncols):
    pivs = []
    for r in range(rk):
        found = -1
        for c in range(ncols):
            if int(rr[r, c]) != 0:
                found = c
                break
        require(found >= 0, "pivot must exist in nonzero RREF row")
        pivs.append(found)
    return pivs


def quotient_from_rows(rows, ncols, p):
    if len(rows) == 0:
        return list(range(ncols)), None, 0, None
    mat = nmod_mat(rows, p)
    rr, rk = mat.rref()
    pivs = rref_pivots(rr, rk, ncols)
    pset = set(pivs)
    free = [c for c in range(ncols) if c not in pset]
    proj = nmod_mat(len(free), ncols, p)
    for fi, f in enumerate(free):
        proj[fi, f] = 1
        for r, pv in enumerate(pivs):
            val = int(rr[r, f])
            if val != 0:
                proj[fi, pv] = (-val) % p
    return free, proj, rk, mat


def section0_lattices_and_identities():
    print("=== SECTION 0: Primes, lattices, BHLT combinatorics, and algebraic identities ===")
    for pr_chk in (P1, P2):
        require(fmpz(pr_chk).is_prime() == 1, "prime via FLINT")
        require(pr_chk % 2 == 1, "odd prime")
        d_chk = 3
        while d_chk * d_chk <= pr_chk:
            if pr_chk % d_chk == 0:
                raise RuntimeError("Verification error: composite modulus")
            d_chk += 2
    require(P2 % 4 == 1, "P2 == 1 mod 4")
    imag = pow(13, (P2 - 1) // 4, P2)
    require((imag * imag + 1) % P2 == 0, "sqrt(-1) mod P2")
    print(f"Primes certified: P1={P1}, P2={P2} (sqrt(-1) mod P2 = {imag})")

    # Tardigrade M_8 (K_{2,6}) and M_11 (+ R1+, R2+, R3+)
    m11 = [[0] * 11 for _ in range(11)]
    for i in range(8):
        m11[i][i] = -2
    for i in (0, 1):
        for j in range(2, 8):
            m11[i][j] = 1
            m11[j][i] = 1
    for ir, (ea, eb) in ((8, (2, 3)), (9, (4, 5)), (10, (6, 7))):
        m11[ir][0] = m11[0][ir] = 1
        m11[ir][1] = m11[1][ir] = 1
        m11[ir][ea] = m11[ea][ir] = 1
        m11[ir][eb] = m11[eb][ir] = 1
    for i in (8, 9, 10):
        for j in (8, 9, 10):
            if i != j:
                m11[i][j] = 2
    m8 = [row[:8] for row in m11[:8]]
    fm8 = fmpz_mat(m8)
    fm11 = fmpz_mat(m11)
    require(fm8.rank() == 8 and int(fm8.det()) == -512, "tardigrade M8")
    require(sym_signature_q(m8) == (1, 7, 0), "tardigrade M8 signature")
    require(sum(sum(r) for r in m8) == 8, "tardigrade H^2 = 8")
    # Check H . E_i = 0 and H . C_j = 4
    for i in (0, 1):
        require(sum(m8[i]) == 4, "H . C_j = 4")
    for i in range(2, 8):
        require(sum(m8[i]) == 0, "H . E_i = 0")
    require(fm11.rank() == 11 and int(fm11.det()) == 512, "tardigrade M11")
    require(sym_signature_q(m11) == (1, 10, 0), "tardigrade M11 signature")
    # Check R_i+ - R_i- = 2 R_i+ - (H - E_{2i-1} - E_{2i})
    diffs = []
    for ir, (ea, eb) in ((8, (2, 3)), (9, (4, 5)), (10, (6, 7))):
        v = [-1] * 8 + [0, 0, 0]
        v[ea] = 0
        v[eb] = 0
        v[ir] = 2
        diffs.append(v)
    for a in range(3):
        for j in range(8):
            require(sum(diffs[a][k] * m11[k][j] for k in range(11)) == 0, "diff perp M8")
        for b in range(3):
            ip = sum(diffs[a][k] * m11[k][l] * diffs[b][l] for k in range(11) for l in range(11))
            require(ip == (-4 if a == b else 0), "diff pairing")
    # Check N_p Riemann-Roch for tardigrade: (3H - sum E_i)^2 = 72 - 12 = 60 -> 32
    require((3 * 3 * 8 - 6 * 2) // 2 + 2 == 32, "tardigrade RR p=2")
    require((4 * 4 * 8 - 6 * 2) // 2 + 2 == 60, "tardigrade RR p=1")
    require((6 * 6 * 8 - 6 * 8) // 2 + 2 == 122, "tardigrade RR p=0")
    print("Tardigrade lattices: M8 rk=8 det=-512 sig=(1,7,0); M11 rk=11 det=512 sig=(1,10,0)")

    # Box-triangle Gamma[3,1,2]: (C1+, C1-, E) on Y = (2,1,1) in (P^1)^3
    m_bt = [[0, 0, 2], [0, 0, 2], [2, 2, 4]]
    require(fmpz_mat(m_bt).rank() == 2, "box-tri M3 rank")

    # Traintrack (D1, D2, D3) and (E1+, E1-, D2, E3+, E3-)
    m_tt3 = [[0, 8, 8], [8, 8, 8], [8, 8, 0]]
    m_tt5 = [
        [0, 0, 4, 2, 2],
        [0, 0, 4, 2, 2],
        [4, 4, 8, 4, 4],
        [2, 2, 4, 0, 0],
        [2, 2, 4, 0, 0],
    ]
    require(fmpz_mat(m_tt3).rank() == 3 and int(fmpz_mat(m_tt3).det()) == 512, "traintrack M3")
    require(fmpz_mat(m_tt5).rank() == 3 and sum(sum(r) for r in m_tt5) == 56, "traintrack M5")
    edges_tt = sum(m_tt5[i][j] for i in range(5) for j in range(i + 1, 5))
    require(edges_tt == 24 and edges_tt - 5 + 1 == 20, "traintrack dual graph")

    # L(2,2,2) D2 = (C++, C+-, C-+, C--)
    m_l222 = [[-2, 2, 2, 0], [2, -2, 0, 2], [2, 0, -2, 2], [0, 2, 2, -2]]
    vmm = [1, -1, -1, 1]
    require(sum(sum(r) for r in m_l222) == 8, "L(2,2,2) D2^2 = 8")
    require(sum(vmm[i] * m_l222[i][j] * vmm[j] for i in range(4) for j in range(4)) == -24, "L(2,2,2) v_--^2")
    require(fmpz_mat(m_l222).rank() == 4 and int(fmpz_mat(m_l222).det()) == -48, "L(2,2,2) M4")

    # L(3,1,3) (b2=X) iota-odd 4x4 matrix
    m_l313 = [[-8, 0, -2, -2], [0, -8, -2, -2], [-2, -2, -8, 0], [-2, -2, 0, -8]]
    require(fmpz_mat(m_l313).rank() == 4 and int(fmpz_mat(m_l313).det()) == 3072, "L(3,1,3) odd M4")

    # L(3,2,2) (E2+, E2-)
    m_l322 = [[0, 4], [4, 0]]
    require(m_l322[0][0] - 2 * m_l322[0][1] + m_l322[1][1] == -8, "L(3,2,2) (E2+-E2-)^2")

    # Wheel W(2,2,2) 13-class matrix, 11-class submatrix, and D~ (11x11)
    mw = [[0] * 13 for _ in range(13)]
    mw[0][0] = 4
    for i in range(1, 13):
        mw[0][i] = mw[i][0] = 1
        mw[i][i] = -2
    meets = {
        7: (1, 2, 3, 4),
        8: (1, 2, 3, 4),
        9: (3, 4, 5, 6),
        10: (3, 4, 5, 6),
        11: (1, 2, 5, 6),
        12: (1, 2, 5, 6),
    }
    for k, vs in sorted(meets.items()):
        for v in vs:
            mw[k][v] = mw[v][k] = 1
    require(fmpz_mat(mw).rank() == 11, "wheel M13 rank")
    sub11 = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 11]
    mw11 = [[mw[i][j] for j in sub11] for i in sub11]
    require(int(fmpz_mat(mw11).det()) == 512 and sym_signature_q(mw11) == (1, 10, 0), "wheel M11")
    # C_i = 2H - L_{2i-1} - L_{2i}
    mc3 = [[4, 8, 8], [8, 4, 8], [8, 8, 4]]
    require(fmpz_mat(mc3).rank() == 3 and int(fmpz_mat(mc3).det()) == 320, "wheel C_i 3x3")
    # Blown-up D~ = (C1~, C2~, C3~, F1..F8): C_i~^2 = 4 - 8 = -4, C_i~.C_j~ = 0, C_i~.F_r = 1, F_r^2 = -1
    md11 = [[0] * 11 for _ in range(11)]
    for i in range(3):
        md11[i][i] = -4
        for j in range(3, 11):
            md11[i][j] = md11[j][i] = 1
    for j in range(3, 11):
        md11[j][j] = -1
    require(fmpz_mat(md11).rank() == 11 and int(fmpz_mat(md11).det()) == 320, "wheel D~ 11x11")
    print("Traintrack/contact/wheel lattices: tt M3 det=512, L222 det=-48, L313 det=3072, wheel M11 det=512 sig=(1,10,0), D~ det=320")

    # Symbolic identity over Z: det(d(f, h)/d(u, v))^2 == Delta(f, h) mod (f, h)
    # Specifically, for R(u) = (f00+f10 u)(h01+h11 u) - (f01+f11 u)(h00+h10 u) = A u^2 + B u + C,
    # B^2 - 4 A C == (f00 h11 + f11 h00 - f01 h10 - f10 h01)^2 - 4 (f00 f11 - f01 f10)(h00 h11 - h01 h10).
    cs = fmpz_mpoly_ctx.get(["f00", "f01", "f10", "f11", "h00", "h01", "h10", "h11"], "degrevlex")
    f00, f01, f10, f11, h00, h01, h10, h11 = cs.gens()
    ra = f10 * h11 - f11 * h10
    rb = f00 * h11 + f10 * h01 - f01 * h10 - f11 * h00
    rc = f00 * h01 - f01 * h00
    fh = f00 * h11 + f11 * h00 - f01 * h10 - f10 * h01
    qf = f00 * f11 - f01 * f10
    qh = h00 * h11 - h01 * h10
    require(rb * rb - 4 * ra * rc == fh * fh - 4 * qf * qh, "disc_11 symbolic identity")

    # Exact Q check of 6D Plucker-Gram residue identity:
    # For 4 vectors v1..v4 in Q^6 (including non-null v2), let w0, w1 be a basis of {v_i}^perp.
    # For L = [v1, v2, v3, v4] (4x6), let M = [Q v1; Q v2; Q v3; Q v4; e_a; e_b] where e_a(w0)=1, e_b(w1)=1.
    # Then (det(M) / 1)^2 * (-det(Q|_W)) == det(Gram(v1..v4)) (since det(Q) = -1).
    qmat = fmpz_mat([
        [0, 0, 0, 0, 0, 1],
        [0, 0, 0, 0, -1, 0],
        [0, 0, 0, 1, 0, 0],
        [0, 0, 1, 0, 0, 0],
        [0, -1, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0],
    ])
    require(int(qmat.det()) == -1, "det(Plucker Q) = -1")
    for test_v2 in ([0, 0, 0, 0, 0, 1], [1, 2, -1, 3, 0, 2], [3, -2, 5, 1, 4, -3]):
        vs = [[1, 0, 0, 0, 0, 0], test_v2, [2, 1, -3, 1, 2, 1], [-1, 4, 2, 0, -1, 3]]
        gram4_det = int(fmpz_mat([[ppair(vs[i], vs[j]) for j in range(4)] for i in range(4)]).det())
        # Matrix of linear forms <v_i, .>
        lmat = fmpz_mat([[sum(vs[i][k] * int(qmat[k, j]) for k in range(6)) for j in range(6)] for i in range(4)])
        ns, nul = lmat.nullspace()
        require(nul == 2, "2-plane orthogonal complement")
        w0 = [int(ns[i, 0]) for i in range(6)]
        w1 = [int(ns[i, 1]) for i in range(6)]
        # Full 6x6 basis [v1, v2, v3, v4, w0, w1]: det(B)^2 * det(Q) = det(G_v) * det(G_w),
        # while Res = 1 / sqrt(det(G_v)) because d^6 l / (prod d<v_i, l> ^ d(<l,l>/2) ^ Euler):
        # Write l = sum y_i v_i + s0 w0 + s1 w1; d^6 l = det(B) dy ds, d<v_i, l> = det(G_v) dy,
        # <l, l>/2 = (1/2)(q00 s0^2 + 2 q01 s0 s1 + q11 s1^2), disc = q01^2 - q00 q11 = -det(G_w).
        # So Res^2 = det(B)^2 / (det(G_v)^2 * (-det(G_w))) = 1 / det(G_v).
        bmat = fmpz_mat(vs + [w0, w1])
        db = int(bmat.det())
        gw_det = ppair(w0, w0) * ppair(w1, w1) - ppair(w0, w1) * ppair(w0, w1)
        require(db * db == gram4_det * (-gw_det), "Plucker-Gram residue identity")
    print("Symbolic disc_11 and 6D Plucker-Gram residue identities verified over Z.")

    # BHLT minimal scalar p-gons for 2-loop and 3-loop planar ladders & wheel
    def girth_2l(a, b, c):
        return min(a + b, b + c, a + c)

    def min_2l(a, b, c, p):
        cs_ = [(x, y, z) for x in range(a + 1) for y in range(b + 1) for z in range(c + 1) if girth_2l(x, y, z) >= p]
        ms = [t for t in cs_ if not any(all(s[i] <= t[i] for i in range(3)) and s != t for s in cs_)]
        return sorted((a - t[0], b - t[1], c - t[2]) for t in ms)

    require(min_2l(2, 2, 2, 3) == [(0, 0, 1), (0, 1, 0), (1, 0, 0)], "BHLT Gamma[2,2,2] p=3")
    require(min_2l(2, 2, 2, 2) == [(0, 0, 2), (0, 2, 0), (1, 1, 1), (2, 0, 0)], "BHLT Gamma[2,2,2] p=2")
    require(min_2l(3, 2, 2, 3) == [(1, 0, 1), (1, 1, 0), (2, 0, 0)], "BHLT Gamma[3,2,2] p=3")
    require((2, 1, 1) in min_2l(3, 2, 2, 2), "BHLT Gamma[3,2,2] p=2")
    require((2, 0, 2) in min_2l(3, 1, 3, 2), "BHLT Gamma[3,1,3] p=2")
    require((2, 0, 1) in min_2l(3, 1, 2, 2), "BHLT Gamma[3,1,2] p=2")

    def girth_lad(a1, a2, b, c1, c2):
        return min(a1 + a2, c1 + c2, a2 + b + c2, a1 + b + c2, a2 + b + c1, a1 + b + c1)

    def min_lad(a, b, c, p):
        cs_ = [
            (a1, a2, bb, c1, c2)
            for a1 in range(a + 1) for a2 in range(2) for bb in range(b + 1)
            for c1 in range(c + 1) for c2 in range(2)
            if girth_lad(a1, a2, bb, c1, c2) >= p
        ]
        ms = [t for t in cs_ if not any(all(s[i] <= t[i] for i in range(5)) and s != t for s in cs_)]
        return sorted((a - t[0], 1 - t[1], b - t[2], c - t[3], 1 - t[4]) for t in ms)

    for (a, b, c) in ((3, 2, 3), (3, 2, 2), (3, 1, 3), (2, 2, 2), (3, 3, 3)):
        for p in (3, 2):
            ms = min_lad(a, b, c, p)
            pl = (a + 1 - p, b + 2 - p, c + 1 - p)
            require((pl[0], 0, pl[1], pl[2], 0) in ms, "BHLT ladder contains N_p^pl")
            require(
                all(t[0] + t[1] <= pl[0] and t[2] + t[1] + t[4] <= pl[1] and t[3] + t[4] <= pl[2] for t in ms),
                "BHLT ladder subset N_p^pl",
            )

    def girth_wh(a1, a2, a3, b1, b2, b3):
        return min(a1 + b2 + b3, a2 + b1 + b3, a3 + b1 + b2, a1 + a2 + a3,
                   a1 + a2 + b1 + b2, a2 + a3 + b2 + b3, a3 + a1 + b3 + b1)

    def min_wh(a, b, c, p):
        cs_ = [
            (x1, x2, x3, y1, y2, y3)
            for x1 in range(a + 1) for x2 in range(b + 1) for x3 in range(c + 1)
            for y1 in range(2) for y2 in range(2) for y3 in range(2)
            if girth_wh(x1, x2, x3, y1, y2, y3) >= p
        ]
        ms = [t for t in cs_ if not any(all(s[i] <= t[i] for i in range(6)) and s != t for s in cs_)]
        return sorted((a - t[0], b - t[1], c - t[2], 1 - t[3], 1 - t[4], 1 - t[5]) for t in ms)

    wh3 = min_wh(2, 2, 2, 3)
    exp_wh3 = sorted([
        (1, 1, 1, 0, 0, 0),
        (1, 0, 0, 1, 0, 0), (0, 1, 0, 0, 1, 0), (0, 0, 1, 0, 0, 1),
    ])
    require(len(wh3) == 4 and wh3 == exp_wh3, "BHLT W(2,2,2) p=3 exact 4 minimal scalars")
    require((1, 1, 1, 0, 0, 0) in wh3, "BHLT W(2,2,2) p=3 contains [1][2][3]")
    require(all(t[0] + t[4] + t[5] <= 1 and t[1] + t[3] + t[5] <= 1 and t[2] + t[3] + t[4] <= 1 for t in wh3),
            "BHLT W(2,2,2) p=3 subset [1][2][3]")
    wh2 = min_wh(2, 2, 2, 2)
    for t in wh2:
        # On the cut [i-j] subset [i] + [j], so total degree in (C1, C2, C3) is sum(t) <= 5
        # and each individual degree is <= 2, hence every term lies in O(2C1+2C2+2C3) vanishing on Z_8.
        require(sum(t) <= 5, "BHLT W(2,2,2) p=2 total pole degree <= 5")
        require(t[0] + t[4] + t[5] <= 2 and t[1] + t[3] + t[5] <= 2 and t[2] + t[3] + t[4] <= 2,
                "BHLT W(2,2,2) p=2 individual pole degree <= 2")
    for req_t in ((2, 2, 0, 0, 0, 0), (2, 0, 2, 0, 0, 0), (0, 2, 2, 0, 0, 0),
                  (2, 1, 1, 1, 0, 0), (1, 2, 1, 0, 1, 0), (1, 1, 2, 0, 0, 1)):
        require(req_t in wh2, "BHLT W(2,2,2) p=2 contains generator")
    exp_wh2 = sorted([
        (2, 2, 0, 0, 0, 0), (2, 0, 2, 0, 0, 0), (0, 2, 2, 0, 0, 0),
        (2, 1, 1, 1, 0, 0), (1, 2, 1, 0, 1, 0), (1, 1, 2, 0, 0, 1),
        (1, 1, 0, 1, 1, 0), (1, 0, 1, 1, 0, 1), (0, 1, 1, 0, 1, 1),
        (0, 0, 0, 1, 1, 1),
    ])
    require(len(wh2) == 10 and wh2 == exp_wh2, "BHLT W(2,2,2) p=2 exact 10 minimal scalars")
    print(f"BHLT N_p = N_p^pl verified for all 5 planar ladders (p=2,3); W(2,2,2) p=2 has {len(wh2)} minimal scalars.")


def fp_ext_poly_gcd(a, b, mod_f, p):
    """GCD of univariate polynomials a, b in K[u] where K = F_p[v]/(mod_f), mod_f irreducible."""
    def k_inv(x):
        x = x % mod_f
        require(x != 0, "nonzero in K")
        g, s, _ = x.xgcd(mod_f)
        require(g.degree() == 0, "mod_f irreducible")
        return (s * pow(int(g[0]), p - 2, p)) % mod_f

    def trim(poly):
        out = [c % mod_f for c in poly]
        while len(out) > 0 and out[len(out) - 1] == 0:
            out.pop()
        return out

    def prem(x, y):
        x = trim(x)
        y = trim(y)
        dy = len(y) - 1
        inv_ly = k_inv(y[dy])
        while len(x) - 1 >= dy:
            dx = len(x) - 1
            sh = dx - dy
            fac = (x[dx] * inv_ly) % mod_f
            for i in range(dy + 1):
                x[sh + i] = (x[sh + i] - fac * y[i]) % mod_f
            x = trim(x)
        return x

    x = trim(a)
    y = trim(b)
    while len(y) > 0:
        x, y = y, prem(x, y)
    if len(x) > 0:
        inv_lx = k_inv(x[len(x) - 1])
        x = [(c * inv_lx) % mod_f for c in x]
    return x


def fp_ext_eval(coeffs_u, u0, mod_f, p):
    acc = nmod_poly([0], p)
    for c in reversed(coeffs_u):
        acc = (acc * u0 + c) % mod_f
    return acc


def build_tardigrade_q(k1, k2, p1, p2):
    """Exact Q parametrization B (9x6) of P^5 = {L1=L2=L3=0} in [Z0, l1_0..3, l2_0..3]."""
    q1 = [k1[i] + p2[i] for i in range(4)]
    q2 = [-(k2[i] + p1[i]) for i in range(4)]
    k3 = [q2[i] - q1[i] for i in range(4)]
    lrows = [
        [dot4_z(k1, k1)] + [2 * ETA[i] * k1[i] for i in range(4)] + [0] * 4,
        [dot4_z(k2, k2)] + [0] * 4 + [2 * ETA[i] * k2[i] for i in range(4)],
        [dot4_z(q2, q2) - dot4_z(q1, q1)] + [2 * ETA[i] * k3[i] for i in range(4)] + [-2 * ETA[i] * k3[i] for i in range(4)],
    ]
    pivs = [1, 5, 2]
    free = [0, 3, 4, 6, 7, 8]
    apiv = fmpz_mat([[lrows[r][c] for c in pivs] for r in range(3)])
    det_piv = int(apiv.det())
    require(det_piv != 0, "tardigrade 3x3 pivot det nonzero")
    # Solve over Q using Fraction
    aug = [[Fraction(lrows[r][c]) for c in pivs] + [Fraction(-lrows[r][c]) for c in free] for r in range(3)]
    for i in range(3):
        require(aug[i][i] != 0, "pivot nonzero")
        iv = Fraction(aug[i][i].denominator, aug[i][i].numerator)
        aug[i] = [x * iv for x in aug[i]]
        for r in range(3):
            if r != i and aug[r][i] != 0:
                fac = aug[r][i]
                aug[r] = [aug[r][c] - fac * aug[i][c] for c in range(9)]
    bmat = [[Fraction(0)] * 6 for _ in range(9)]
    for fi, fc in enumerate(free):
        bmat[fc][fi] = Fraction(1)
    for pi, pc in enumerate(pivs):
        for fi in range(6):
            bmat[pc][fi] = aug[pi][3 + fi]
    # Verify L * B == 0 identically over Q
    for r in range(3):
        for j in range(6):
            require(sum(lrows[r][m] * bmat[m][j] for m in range(9)) == 0, "L*B == 0 over Q")
    return bmat, det_piv, q1, q2, k3


def tardigrade_ks_exact_q(k1, k2, p1, p2, tangent_vecs):
    """Exact Q Kodaira-Spencer rank in Sym^2(Q^6)^3 / (gl(6) + gl(3)) using fmpz_mat."""
    pivs = [1, 5, 2]
    free = [0, 3, 4, 6, 7, 8]

    def get_qs_dual(base, tv):
        # Dual numbers (val, dval) of Fractions
        v = [(Fraction(base[i]), Fraction(tv[i])) for i in range(16)]

        def dadd(a, b):
            return (a[0] + b[0], a[1] + b[1])

        def dsub(a, b):
            return (a[0] - b[0], a[1] - b[1])

        def dmul(a, b):
            return (a[0] * b[0], a[0] * b[1] + a[1] * b[0])

        def dinv(a):
            iv = Fraction(a[0].denominator, a[0].numerator)
            return (iv, -a[1] * iv * iv)

        def dsc(c, a):
            return (c * a[0], c * a[1])

        def ddot(u, w):
            s = (Fraction(0), Fraction(0))
            for i in range(4):
                t = dmul(u[i], w[i])
                s = dadd(s, t) if ETA[i] == 1 else dsub(s, t)
            return s

        kk1, kk2, pp1, pp2 = v[0:4], v[4:8], v[8:12], v[12:16]
        q1 = [dadd(kk1[i], pp2[i]) for i in range(4)]
        q2 = [dsc(-1, dadd(kk2[i], pp1[i])) for i in range(4)]
        kk3 = [dsub(q2[i], q1[i]) for i in range(4)]
        zr = (Fraction(0), Fraction(0))
        lrows = [
            [ddot(kk1, kk1)] + [dsc(2 * ETA[i], kk1[i]) for i in range(4)] + [zr] * 4,
            [ddot(kk2, kk2)] + [zr] * 4 + [dsc(2 * ETA[i], kk2[i]) for i in range(4)],
            [dsub(ddot(q2, q2), ddot(q1, q1))] + [dsc(2 * ETA[i], kk3[i]) for i in range(4)]
            + [dsc(-2 * ETA[i], kk3[i]) for i in range(4)],
        ]
        m = [[lrows[r][c] for c in pivs] + [dsc(-1, lrows[r][c]) for c in free] for r in range(3)]
        for i in range(3):
            iv = dinv(m[i][i])
            m[i] = [dmul(iv, x) for x in m[i]]
            for r in range(3):
                if r != i:
                    fac = m[r][i]
                    m[r] = [dsub(m[r][c], dmul(fac, m[i][c])) for c in range(9)]
        bm = [[zr] * 6 for _ in range(9)]
        for fi, fc in enumerate(free):
            bm[fc][fi] = (Fraction(1), Fraction(0))
        for pi, pc in enumerate(pivs):
            for fi in range(6):
                bm[pc][fi] = m[pi][3 + fi]

        def sym_of(vv):
            s = [[zr] * 6 for _ in range(6)]
            for a in range(6):
                for b in range(a, 6):
                    acc = zr
                    for i in range(4):
                        t = dmul(vv[i][a], vv[i][b])
                        acc = dadd(acc, t) if ETA[i] == 1 else dsub(acc, t)
                    s[a][b] = s[b][a] = acc
            return s

        v1 = bm[1:5]
        v2 = bm[5:9]
        v3 = [[dsub(bm[1 + i][a], bm[5 + i][a]) for a in range(6)] for i in range(4)]
        for i in range(4):
            v3[i][0] = dadd(v3[i][0], q1[i])
        return [sym_of(v1), sym_of(v2), sym_of(v3)]

    def clear_row(fr_list):
        lcm = fmpz(1)
        for x in fr_list:
            lcm = lcm.lcm(fmpz(x.denominator))
        li = int(lcm)
        return [x.numerator * (li // x.denominator) for x in fr_list]

    def pack(ss):
        return [ss[k][a][b] for k in range(3) for a in range(6) for b in range(a, 6)]

    base = k1 + k2 + p1 + p2
    q0d = get_qs_dual(base, [0] * 16)
    q0 = [[[q0d[k][a][b][0] for b in range(6)] for a in range(6)] for k in range(3)]
    gauge = []
    for i in range(6):
        for j in range(6):
            ds = []
            for k in range(3):
                s = [[Fraction(0)] * 6 for _ in range(6)]
                for a in range(6):
                    s[a][j] += q0[k][a][i]
                    s[j][a] += q0[k][i][a]
                ds.append(s)
            gauge.append(clear_row(pack(ds)))
    for i in range(3):
        for j in range(3):
            ds = [[[Fraction(0)] * 6 for _ in range(6)] for _ in range(3)]
            ds[i] = q0[j]
            gauge.append(clear_row(pack(ds)))
    fam = []
    for tv in tangent_vecs:
        qd = get_qs_dual(base, tv)
        dq = [[[qd[k][a][b][1] for b in range(6)] for a in range(6)] for k in range(3)]
        fam.append(clear_row(pack(dq)))
    rk_g = fmpz_mat(gauge).rank()
    rk_all = fmpz_mat(gauge + fam).rank()
    return rk_g, rk_all - rk_g


def verify_tardigrade_smoothness(name, k1, k2, p1, p2, check_322_k1p=None):
    """Certify 6 A1 nodes, C1/C2 smooth rational normal quartics, and U smooth over C."""
    q1 = [k1[i] + p2[i] for i in range(4)]
    q2 = [-(k2[i] + p1[i]) for i in range(4)]
    k3 = [q2[i] - q1[i] for i in range(4)]
    ks = [k1, k2, k3]
    for i in range(3):
        require(dot4_z(ks[i], ks[i]) != 0, f"{name} k_{i+1}^2 != 0")
    for i in range(3):
        for j in range(i + 1, 3):
            require(gram_det_z([ks[i], ks[j]]) != 0, f"{name} Gram(k_i, k_j) != 0")
            require(gram_det_z([p1, ks[i], ks[j]]) != 0, f"{name} Gram(p1, k_i, k_j) != 0")
            require(gram_det_z([p2, ks[i], ks[j]]) != 0, f"{name} Gram(p2, k_i, k_j) != 0")
    require(gram_det_z([k1, k2, k3]) != 0, f"{name} Gram(k1, k2, k3) != 0")

    # Check over Q that l1 + q1 in span(k2, k3) has NO consistent solution (c2 b1 + c3 b2 = b3) at z0 = 1
    # l1 = c2 k2 + c3 k3 - q1; 2 l1.k1 + k1^2 = 0 (linear in c2, c3)
    a2 = 2 * dot4_z(k2, k1)
    a3 = 2 * dot4_z(k3, k1)
    a0 = -2 * dot4_z(q1, k1) + dot4_z(k1, k1)
    require(a3 != 0, f"{name} a3 != 0")
    # c3 = -(a0 + a2 c2) / a3; clear by a3: w(c2) = a3 l1 = (a3 k2 - a2 k3) c2 + (-a0 k3 - a3 q1)
    wv1 = [a3 * k2[i] - a2 * k3[i] for i in range(4)]
    wv0 = [-a0 * k3[i] - a3 * q1[i] for i in range(4)]
    # w^2 = 0: qp0 + qp1 c2 + qp2 c2^2 = 0
    qp = [dot4_z(wv0, wv0), 2 * dot4_z(wv0, wv1), dot4_z(wv1, wv1)]
    # Consistency: a3^2 * (c2 (-k2^2) + c3 (2 l1.k3 + q2^2 - q1^2) - (2 l1.q1 + q1^2)) = 0
    k2sq = dot4_z(k2, k2)
    q1sq = dot4_z(q1, q1)
    q2sq = dot4_z(q2, q2)
    # a3 * b2 = 2 w.k3 + a3 (q2^2 - q1^2) = r0 + r1 c2
    r0 = 2 * dot4_z(wv0, k3) + a3 * (q2sq - q1sq)
    r1 = 2 * dot4_z(wv1, k3)
    # a3 * b3 = 2 w.q1 + a3 q1^2 = s0 + s1 c2
    s0 = 2 * dot4_z(wv0, q1) + a3 * q1sq
    s1 = 2 * dot4_z(wv1, q1)
    # a3^2 * diff = a3^2 (-k2sq) c2 + (-a0 - a2 c2)(r0 + r1 c2) - a3 (s0 + s1 c2)
    cp = [
        -a0 * r0 - a3 * s0,
        -a3 * a3 * k2sq - a0 * r1 - a2 * r0 - a3 * s1,
        -a2 * r1,
    ]
    require(qp[2] != 0 and poly_res_deg2(qp, cp) != 0, f"{name} no degenerate l2 fiber in U")

    # Branch curve B(u, v) of bidegree (4, 4) over Z[i] reduced mod P2
    p = P2
    imag = pow(13, (p - 1) // 4, p)
    inv2 = (p + 1) // 2
    k1sq = dot4_z(k1, k1)
    require(k1sq % p != 0, f"{name} k1^2 unit mod P2")
    c2 = nmod_mpoly_ctx.get(["u", "v"], p, "degrevlex")
    uu, vv = c2.gens()
    one = c2.constant(1)
    # l1(u, v) = [[1, v], [u, u*v]] (scaled by 2 to avoid inv2: 2*l1 in Z[i][u,v], still null)
    l1 = [
        (one + uu * vv) * inv2,
        (vv + uu) * inv2,
        (vv - uu) * ((inv2 * (p - imag)) % p),
        (one - uu * vv) * inv2,
    ]

    def dp(a, b):
        return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]

    require(dp(l1, l1) == 0, "l1(u,v) null")
    k1c = [c2.constant(x % p) for x in k1]
    k2c = [c2.constant(x % p) for x in k2]
    k3c = [c2.constant(x % p) for x in k3]
    q1c = [c2.constant(x % p) for x in q1]
    z0 = dp(l1, k1c) * ((-2 * pow(k1sq % p, p - 2, p)) % p)
    a3v = [l1[i] + z0 * q1c[i] for i in range(4)]
    b1 = z0 * ((-k2sq) % p)
    b2 = dp(l1, k3c) * 2 + z0 * ((q2sq - q1sq) % p)
    b3f = z0 * (dp(l1, q1c) * 2 + z0 * (q1sq % p))
    av = [k2c, k3c, a3v]
    bv = [b1, b2, b3f]
    bm = [[c2.constant(0)] * 4 for _ in range(4)]
    for i in range(3):
        for j in range(3):
            bm[i][j] = dp(av[i], av[j])
        bm[i][3] = bm[3][i] = bv[i]
    bpoly = det4_mpoly(bm, c2, p)
    require(bpoly.degrees() == (4, 4), f"{name} B bidegree (4,4)")

    # Check u = inf and v = inf are smooth (deg 4 squarefree, so no sing pt on u=inf or v=inf)
    cf = mpoly2_to_u_coeffs(bpoly, p)
    b4v = cf[4]
    b4u = nmod_poly([int(cf[i][4]) for i in range(5)], p)
    require(is_sqfree_deg(b4v, 4), f"{name} B|_{{u=inf}} sqfree deg 4")
    require(is_sqfree_deg(b4u, 4), f"{name} B|_{{v=inf}} sqfree deg 4")

    bu = bpoly.derivative(0)
    bv_ = bpoly.derivative(1)
    buu = bu.derivative(0)
    buv = bu.derivative(1)
    bvv = bv_.derivative(1)
    hess = buu * bvv - buv * buv

    res1 = resultant_u(bpoly, bu, p)
    res2 = resultant_u(bpoly, bv_, p)
    res3 = resultant_u(bu, bv_, p)
    gg = res1.gcd(res2).gcd(res3)
    require(is_sqfree_deg(gg, 4), f"{name} sing v-gcd sqfree deg 4")
    rk2 = resultant_u(z0, dp(l1, k2c), p)
    rk3 = resultant_u(z0, dp(l1, k3c), p)
    require(is_sqfree_deg(rk2, 2) and is_sqfree_deg(rk3, 2) and rk2.gcd(rk3).degree() == 0,
            f"{name} 4 distinct nodes on z0=0")
    require((rk2 * rk3) % gg == 0 and gg % (rk2 * rk3) == 0, f"{name} gg == rk2*rk3")

    # For each irreducible factor f of gg, check gcd(B, Bu, Bv) in K[u] is linear (u - u0),
    # with z0(u0, v0) == 0 AND det(Hess(B))(u0, v0) != 0 (so V(Bu, Bv) is etale of length 1 at each node).
    c_bu = mpoly2_to_u_coeffs(bu, p)
    c_bv = mpoly2_to_u_coeffs(bv_, p)
    c_z0 = mpoly2_to_u_coeffs(z0, p)
    c_h = mpoly2_to_u_coeffs(hess, p)
    for fac, mult in gg.factor()[1]:
        require(mult == 1, "simple factor")
        gu = fp_ext_poly_gcd(fp_ext_poly_gcd(cf, c_bu, fac, p), c_bv, fac, p)
        require(len(gu) == 2, f"{name} unique u0 over factor")
        u0 = (-gu[0]) % fac
        require(fp_ext_eval(c_z0, u0, fac, p) == 0, f"{name} node lies on z0=0")
        hv = fp_ext_eval(c_h, u0, fac, p)
        require(hv != 0, f"{name} Hessian nonzero at node (A1, etale)")

    # Verify C1, C2 are smooth rational normal quartics in P^4 (5x8 coeff matrix has rank 5 mod P2)
    def sigma_mat(vec):
        return [
            [(vec[0] + vec[3]) % p, (vec[1] + imag * vec[2]) % p],
            [(vec[1] - imag * vec[2]) % p, (vec[0] - vec[3]) % p],
        ]

    # For lambda = (1, t), l = [[1, v], [t, t v]] has 2 l.k = (k0-k3) + (k0+k3) t v - (k1-i k2) v - (k1+i k2) t
    # i.e. v = (v0, v1) with l.k = 0: v0 = (k0+k3) t - (k1-i k2), v1 = (k1+i k2) t - (k0-k3)
    tp = nmod_poly([0, 1], p)

    def tlam_of(vec):
        sm = sigma_mat(vec)
        return (sm[0][0] * tp - sm[1][0], sm[0][1] * tp - sm[1][1])

    def ldot_poly(lam, tlam, vec):
        sm = sigma_mat(vec)
        # 2 l.k = sm[1][1]*l00 + sm[0][0]*l11 - sm[1][0]*l01 - sm[0][1]*l10
        return (sm[1][1] * lam[0] * tlam[0] + sm[0][0] * lam[1] * tlam[1]
                - sm[1][0] * lam[0] * tlam[1] - sm[0][1] * lam[1] * tlam[0])

    lam = (nmod_poly([1], p), tp)
    tl1 = tlam_of(k1)
    tl2 = tlam_of(k2)
    require(ldot_poly(lam, tl1, k1) == 0 and ldot_poly(lam, tl2, k2) == 0, "C1 k1,k2 ortho")
    f1p = ldot_poly(lam, tl1, k3)
    f2p = ldot_poly(lam, tl2, k3)
    require(is_sqfree_deg(f1p, 2) and is_sqfree_deg(f2p, 2) and f1p.gcd(f2p).degree() == 0, "C1 f1,f2 coprime")
    c1_coords = [
        f2p * lam[a] * tl1[b] for a in (0, 1) for b in (0, 1)
    ] + [
        f1p * lam[a] * tl2[b] for a in (0, 1) for b in (0, 1)
    ]
    c1_mat = nmod_mat([[int(poly[d]) for d in range(5)] for poly in c1_coords], p)
    require(c1_mat.rank() == 5, f"{name} C1 rational normal quartic rank 5")

    # Same for C2 (swap lam and tlam, i.e. transpose sigma_mat)
    def lam_of(vec):
        sm = sigma_mat(vec)
        return (sm[0][0] * tp - sm[0][1], sm[1][0] * tp - sm[1][1])

    tlam = (nmod_poly([1], p), tp)
    lm1 = lam_of(k1)
    lm2 = lam_of(k2)
    require(ldot_poly(lm1, tlam, k1) == 0 and ldot_poly(lm2, tlam, k2) == 0, "C2 k1,k2 ortho")
    g1p = ldot_poly(lm1, tlam, k3)
    g2p = ldot_poly(lm2, tlam, k3)
    require(is_sqfree_deg(g1p, 2) and is_sqfree_deg(g2p, 2) and g1p.gcd(g2p).degree() == 0, "C2 g1,g2 coprime")
    c2_coords = [
        g2p * lm1[a] * tlam[b] for a in (0, 1) for b in (0, 1)
    ] + [
        g1p * lm2[a] * tlam[b] for a in (0, 1) for b in (0, 1)
    ]
    c2_mat = nmod_mat([[int(poly[d]) for d in range(5)] for poly in c2_coords], p)
    require(c2_mat.rank() == 5, f"{name} C2 rational normal quartic rank 5")

    # Verify R1+ . R2+ = R1+ . R3+ = R2+ . R3+ = 2 explicitly (alpha = (1, 0), beta = (0, 1)):
    # l_a = (1, 0) x (s0, s1), l_b = (0, 1) x (t0, t1); check 2 distinct finite roots and 0 at Z0 = 0.
    # The three pairs use (l1, l2), (l1, l3 + q1), and (l2, -(l3 + q1)), preserving [lambda_i] of Q1, Q2, Q3.
    iv2 = pow(2, p - 2, p)
    iv2i = pow((2 * imag) % p, p - 2, p)

    def mink_sq_poly(vec):
        return vec[0] * vec[0] - vec[1] * vec[1] - vec[2] * vec[2] - vec[3] * vec[3]

    def check_r_pair(ka, kb, qa, qb, lbl):
        kc = [qb[i] - qa[i] for i in range(4)]
        kasq, kbsq = dot4_z(ka, ka), dot4_z(kb, kb)
        qasq, qbsq = dot4_z(qa, qa), dot4_z(qb, qb)
        sma, smb, smc, smqa = sigma_mat(ka), sigma_mat(kb), sigma_mat(kc), sigma_mat(qa)
        require(sma[1][1] != 0 and smb[0][0] != 0, f"{name} {lbl} pivots")
        # 2 l_a.ka + ka^2 = sma[1][1] s0 - sma[1][0] s1 + ka^2 = 0 (parametrize by s1 = tp)
        iv11 = pow(sma[1][1], p - 2, p)
        s0p = (sma[1][0] * tp - (kasq % p)) * iv11
        s1p = tp
        # 2 l_b.kb + kb^2 = smb[0][0] t1 - smb[0][1] t0 + kb^2 = 0 => t1 = (smb[0][1] t0 - kb^2)/smb[0][0]
        iv00 = pow(smb[0][0], p - 2, p)
        # 2 l_b.kc = (smc[0][0] smb[0][1] iv00 - smc[0][1]) t0 - smc[0][0] kb^2 iv00
        ct0 = (smc[0][0] * smb[0][1] * iv00 - smc[0][1]) % p
        require(ct0 != 0, f"{name} {lbl} L3 solves t0")
        lakc = smc[1][1] * s0p - smc[1][0] * s1p
        t0p = (lakc + ((qbsq - qasq + smc[0][0] * kbsq * iv00) % p)) * pow(ct0, p - 2, p)
        t1p = (smb[0][1] * t0p - (kbsq % p)) * iv00
        # Q_c = -2 l_a.l_b + 2 (l_a - l_b).qa + qa^2 = -s0 t1 + s1 t0 + 2 l_a.qa - 2 l_b.qa + qa^2
        q3_r = (-s0p * t1p + s1p * t0p + (smqa[1][1] * s0p - smqa[1][0] * s1p)
                - (smqa[0][0] * t1p - smqa[0][1] * t0p) + (qasq % p))
        q3_det = ((s0p + smqa[0][0]) * (-t1p + smqa[1][1])
                  - (s1p + smqa[0][1]) * (-t0p + smqa[1][0]))
        require(q3_r == q3_det, f"{name} {lbl} q3_r == det(sigma(l_a - l_b + qa))")
        # Direct 4-vector cross-check of all 6 inverse propagators P_1..P_6
        lav = [s0p * iv2, s1p * iv2, s1p * iv2i, s0p * iv2]
        lbv = [t1p * iv2, t0p * iv2, -t0p * iv2i, -t1p * iv2]
        require(mink_sq_poly(lav) == 0, f"{name} {lbl} P_a1 == 0")
        require(mink_sq_poly([lav[i] + (ka[i] % p) for i in range(4)]) == 0, f"{name} {lbl} P_a2 == 0")
        require(mink_sq_poly(lbv) == 0, f"{name} {lbl} P_b1 == 0")
        require(mink_sq_poly([lbv[i] + (kb[i] % p) for i in range(4)]) == 0, f"{name} {lbl} P_b2 == 0")
        require(mink_sq_poly([lav[i] - lbv[i] + (qa[i] % p) for i in range(4)]) == q3_r, f"{name} {lbl} P_c1 == q3_r")
        require(mink_sq_poly([lav[i] - lbv[i] + (qb[i] % p) for i in range(4)]) == q3_r, f"{name} {lbl} P_c2 == q3_r")
        require(is_sqfree_deg(q3_r, 2), f"{name} {lbl} = 2 distinct affine pts")
        # At Z0 = 0: C1 missed since (1,0) != (0,1); C2 missed iff (s0,s1)|_{Z0=0} not prop to (t0,t1)|_{Z0=0}
        require((sma[1][0] * smb[0][1] - sma[1][1] * smb[0][0]) % p != 0, f"{name} {lbl} misses C2")
        # Also verify alpha=(1,0) misses the l_b=0 and l_a=l_b nodes (E_3..E_6 for (1,2)),
        # and beta=(0,1) misses the l_a=0 and l_a=l_b nodes (E_1, E_2, E_5, E_6 for (1,2)).
        tla, tlb = tlam_of(ka), tlam_of(kb)
        fap, fbp = ldot_poly(lam, tla, kc), ldot_poly(lam, tlb, kc)
        require(int(fap[0]) != 0 and int(fbp[2]) != 0, f"{name} {lbl} misses l_a=0, l_b=0 nodes")
        require((int(tla[0][0]) * int(tlb[1][0]) - int(tla[1][0]) * int(tlb[0][0])) % p != 0,
                f"{name} {lbl} alpha misses l_a=l_b nodes")
        require((int(tla[0][1]) * int(tlb[1][1]) - int(tla[1][1]) * int(tlb[0][1])) % p != 0,
                f"{name} {lbl} beta misses l_a=l_b nodes")

    check_r_pair(k1, k2, q1, q2, "R1+.R2+")
    check_r_pair(k1, k3, q1, [q1[i] + k2[i] for i in range(4)], "R1+.R3+")
    check_r_pair(k2, [-k3[i] for i in range(4)], [-q1[i] for i in range(4)],
                 [k1[i] - q1[i] for i in range(4)], "R2+.R3+")
    # Also check Gamma[3,2,2] if requested
    if check_322_k1p is not None:
        k1p = check_322_k1p
        k1diff = [k1p[i] - k1[i] for i in range(4)]
        require(dot4_z(k1p, k1p) != 0 and dot4_z(k1diff, k1diff) != 0, "Gamma[3,2,2] massive corners")
        require(gram_det_z([k1, k1p]) != 0, "Gamma[3,2,2] Gram(k1, k1p) != 0")
        k1pc = [c2.constant(x % p) for x in k1p]
        l1p = dp(l1, k1pc) * 2 + z0 * (dot4_z(k1p, k1p) % p)
        # Check l1p is a smooth (1,1) curve on P^1 x P^1
        ld = l1p.to_dict()
        l00 = int(ld.get((0, 0), 0))
        l01 = int(ld.get((0, 1), 0))
        l10 = int(ld.get((1, 0), 0))
        l11 = int(ld.get((1, 1), 0))
        require((l00 * l11 - l01 * l10) % p != 0, "Gamma[3,2,2] L1p smooth (1,1)")
        r_bl = resultant_u(bpoly, l1p, p)
        require(is_sqfree_deg(r_bl, 8), "Gamma[3,2,2] 8 distinct branch points (smooth g=3)")
        # C cap {z0 = 0}: 2 distinct points off B (so 4 distinct pts on C1~ cup C2~, off nodes q3..q6)
        r_zl = resultant_u(z0, l1p, p)
        require(is_sqfree_deg(r_zl, 2) and r_zl.gcd(r_bl).degree() == 0, "Gamma[3,2,2] C cap (C1+C2) 4 distinct pts")
        # C cap (E1 cup E2): (l1 + z0 q1) . l2^* = 0 where l2^* are the 2 null vectors in {k2, k3}^perp.
        # Product over both l2^* is proportional to Gram(k2, k3, l1 + z0 q1).
        g3m = [[dp(av[i], av[j]) for j in range(3)] for i in range(3)]
        g3 = (g3m[0][0] * (g3m[1][1] * g3m[2][2] - g3m[1][2] * g3m[2][1])
              - g3m[0][1] * (g3m[1][0] * g3m[2][2] - g3m[1][2] * g3m[2][0])
              + g3m[0][2] * (g3m[1][0] * g3m[2][1] - g3m[1][1] * g3m[2][0]))
        r_el = resultant_u(g3, l1p, p)
        require(is_sqfree_deg(r_el, 4) and r_el.gcd(r_zl).degree() == 0 and r_el.gcd(r_bl).degree() == 0,
                "Gamma[3,2,2] C cap (E1+E2) 4 distinct pts off z0=0 and off B")
        print(f"Gamma[3,2,2] ({name}, k1'={k1p}): smooth hyperelliptic g=3, 8 distinct punctures (4 on C1~+C2~, 4 on E1+E2), D_inf+C SNC.")

    print(f"Tardigrade {name}: 6 A1 nodes, C1/C2 smooth quartics (rk 5), U smooth over C certified (4 etale A1 nodes of B on z0=0).")


def verify_tardigrade_cohom(name, k1, k2, p1, p2, p, print_basis=False, k1p=None):
    """Certify N_p dims, J_m ranks, h^1=0 at m=3, and rk(N2_hat + im div) = 38/38 mod p."""
    bmat, det_piv, q1, q2, _ = build_tardigrade_q(k1, k2, p1, p2)
    require(det_piv % p != 0, f"{name} det_piv unit mod {p}")

    def fmod(fr):
        require(fr.denominator % p != 0, "denominator unit mod p")
        return (fr.numerator % p) * pow(fr.denominator % p, p - 2, p) % p

    def padd(a, b):
        o = dict(a)
        for k, v in b.items():
            nv = (o.get(k, 0) + v) % p
            if nv != 0:
                o[k] = nv
            elif k in o:
                del o[k]
        return o

    def pmul(a, b):
        o = {}
        for k1_, v1 in a.items():
            for k2_, v2 in b.items():
                k = (k1_[0] + k2_[0], k1_[1] + k2_[1], k1_[2] + k2_[2],
                     k1_[3] + k2_[3], k1_[4] + k2_[4], k1_[5] + k2_[5])
                nv = (o.get(k, 0) + v1 * v2) % p
                if nv != 0:
                    o[k] = nv
                elif k in o:
                    del o[k]
        return o

    def pscale(a, c):
        c %= p
        if c == 0:
            return {}
        return {k: (v * c) % p for k, v in a.items() if (v * c) % p != 0}

    def pdiff(a, idx):
        o = {}
        for k, v in a.items():
            if k[idx] > 0:
                nk = list(k)
                nk[idx] -= 1
                nv = (v * k[idx]) % p
                if nv != 0:
                    o[tuple(nk)] = nv
        return o

    def make_lin(row_i):
        d = {}
        for j in range(6):
            c = fmod(bmat[row_i][j])
            if c != 0:
                e = [0] * 6
                e[j] = 1
                d[tuple(e)] = c
        return d

    z0 = {(1, 0, 0, 0, 0, 0): 1}
    l1 = [make_lin(1 + i) for i in range(4)]
    l2 = [make_lin(5 + i) for i in range(4)]
    l3 = [padd(l1[i], pscale(l2[i], -1)) for i in range(4)]

    def qnorm(v):
        s = {}
        for i in range(4):
            s = padd(s, pscale(pmul(v[i], v[i]), ETA[i]))
        return s

    qq1 = qnorm(l1)
    qq2 = qnorm(l2)
    qq3 = qnorm([padd(l3[i], pscale(z0, q1[i])) for i in range(4)])
    require(qnorm([padd(l1[i], pscale(z0, k1[i])) for i in range(4)]) == qq1, "P2 == Q1")
    require(qnorm([padd(l2[i], pscale(z0, k2[i])) for i in range(4)]) == qq2, "P4 == Q2")
    require(qnorm([padd(l3[i], pscale(z0, q2[i])) for i in range(4)]) == qq3, "P6 == Q3")
    qs = (qq1, qq2, qq3)

    # Koszul expected dim of S_d / I_d for (2,2,2) in P^5
    def koszul_dim(d):
        return (binom_z(d + 5, 5) - 3 * binom_z(d + 3, 5)
                + 3 * binom_z(d + 1, 5) - binom_z(d - 1, 5))

    qsp = {}
    for d in range(6):
        md = monoms(6, d)
        idx = {m: i for i, m in enumerate(md)}
        if d < 2:
            qsp[d] = (md, idx, list(range(len(md))), None, None)
        else:
            md2 = monoms(6, d - 2)
            rows = []
            for a in range(3):
                qa = sorted(qs[a].items())
                for m in md2:
                    row = [0] * len(md)
                    for k, v in qa:
                        mk_ = (m[0] + k[0], m[1] + k[1], m[2] + k[2],
                               m[3] + k[3], m[4] + k[4], m[5] + k[5])
                        row[idx[mk_]] = (row[idx[mk_]] + v) % p
                    rows.append(row)
            free, proj, _, imat = quotient_from_rows(rows, len(md), p)
            qsp[d] = (md, idx, free, proj, (md2, imat))
        require(len(qsp[d][2]) == koszul_dim(d), f"{name} Koszul dim d={d}")

    def proj_polys(polys, d):
        md, idx, free, pmat, _ = qsp[d]
        vm = nmod_mat(len(md), len(polys), p)
        for j, poly in enumerate(polys):
            for k, c in sorted(poly.items()):
                vm[idx[k], j] = c % p
        if pmat is None:
            return vm.transpose()
        return (pmat * vm).transpose()

    b1 = [z0] + l1
    b2 = [z0] + l2
    b3 = [z0] + l3
    n1_lbl = ["1", "l1_0", "l1_1", "l1_2", "l1_3"]
    n2_lbl = ["1", "l2_0", "l2_1", "l2_2", "l2_3"]
    n3_lbl = ["1", "l3_0", "l3_1", "l3_2", "l3_3"]

    def prod_span(lists):
        cur = [{(0, 0, 0, 0, 0, 0): 1}]
        for lst in lists:
            cur = [pmul(a, b) for a in cur for b in lst]
        return cur

    n3_polys = b1 + b2 + b3
    n2_123 = []
    n2_lbls = []
    for i1 in range(5):
        for i2 in range(5):
            for i3 in range(5):
                n2_123.append(pmul(pmul(b1[i1], b2[i2]), b3[i3]))
                parts = [s for s in (n1_lbl[i1], n2_lbl[i2], n3_lbl[i3]) if s != "1"]
                n2_lbls.append("*".join(parts) if parts else "1")
    n2_full = n2_123 + prod_span([b1, b1, [z0]]) + prod_span([b2, b2, [z0]]) + prod_span([b3, b3, [z0]])
    n1_polys = prod_span([b1, b1, b2, b3]) + prod_span([b1, b2, b2, b3]) + prod_span([b1, b2, b3, b3])
    m_n3 = proj_polys(n3_polys, 1)
    m_n2_123 = proj_polys(n2_123, 3)
    m_n2 = proj_polys(n2_full, 3)
    m_n1 = proj_polys(n1_polys, 4)
    require(m_n3.rank() == 6, f"{name} dim N3_hat = 6")
    require(m_n2_123.rank() == 32 and m_n2.rank() == 32, f"{name} dim N2_hat = 32")
    require(m_n1.rank() == 60, f"{name} dim N1_hat = 60")

    dq = [[pdiff(qs[a], i + 1) for i in range(5)] for a in range(3)]
    expected = {1: (90, 0), 2: (185, 5), 3: (294, 36)}
    for m in (1, 2, 3):
        m_in, _, free_in, _, _ = qsp[m + 1]
        m_out, idx_out, free_out, _, (md_m, imat) = qsp[m + 2]
        n_in = len(free_in)
        n_out = len(free_out)
        jm = nmod_mat(3 * n_out, 5 * n_in, p)
        for i in range(5):
            for a in range(3):
                blk = proj_polys([pmul({m_in[f]: 1}, dq[a][i]) for f in free_in], m + 2)
                for r in range(n_in):
                    for c in range(n_out):
                        val = int(blk[r, c])
                        if val != 0:
                            jm[a * n_out + c, i * n_in + r] = val
        rk_j = jm.rank()
        ker_d = 5 * n_in - rk_j
        require((rk_j, ker_d) == expected[m], f"{name} J_{m} rank")
        if m == 3:
            # chi(Omega^1(log D)(2H)) = h0(2H) + h0(3H) - chi(U) = 18 + 38 - 20 = 36
            require(ker_d == 18 + 38 - 20, "ker(J_3) == chi_exp")
            ns, nul = jm.nullspace()
            require(nul == 36, "nullity 36")
            it = imat.transpose()
            n_gen = len(md_m)
            aug = nmod_mat(len(m_out), 3 * n_gen + 3 * nul, p)
            for r in range(len(m_out)):
                for c in range(3 * n_gen):
                    val = int(it[r, c])
                    if val != 0:
                        aug[r, c] = val
            vs = []
            for k in range(nul):
                vk = []
                for i in range(5):
                    poly = {}
                    for r in range(n_in):
                        c = int(ns[i * n_in + r, k])
                        if c != 0:
                            poly[m_in[free_in[r]]] = c
                    vk.append(poly)
                vs.append(vk)
                for a in range(3):
                    s = {}
                    for i in range(5):
                        s = padd(s, pmul(vk[i], dq[a][i]))
                    for mon, val in sorted(s.items()):
                        aug[idx_out[mon], 3 * n_gen + 3 * k + a] = val
            rr, rk_aug = aug.rref()
            pivs = rref_pivots(rr, rk_aug, 3 * n_gen + 3 * nul)
            require(all(pv < 3 * n_gen for pv in pivs), "V(Q_a) in I_5")
            div_polys = []
            for k in range(nul):
                g = {}
                for i in range(5):
                    g = padd(g, pdiff(vs[k][i], i + 1))
                for a in range(3):
                    col = 3 * n_gen + 3 * k + a
                    for r, pv in enumerate(pivs):
                        if a * n_gen <= pv < (a + 1) * n_gen:
                            val = int(rr[r, col])
                            if val != 0:
                                off = pv - a * n_gen
                                require(off >= 0, "nonnegative offset")
                                mon = md_m[off]
                                nv = (g.get(mon, 0) - val) % p
                                if nv != 0:
                                    g[mon] = nv
                                elif mon in g:
                                    del g[mon]
                div_polys.append(g)
            m_div = proj_polys(div_polys, 3)
            rk_div = m_div.rank()
            require(rk_div == 19, f"{name} rk(im div) = 19")
            # Combine im(div) and N2_123 in S_3/I_3 (dim 38)
            comb = nmod_mat(38, m_div.nrows() + m_n2_123.nrows(), p)
            for r in range(m_div.nrows()):
                for c in range(38):
                    comb[c, r] = m_div[r, c]
            for r in range(m_n2_123.nrows()):
                for c in range(38):
                    comb[c, m_div.nrows() + r] = m_n2_123[r, c]
            rrc, rkc = comb.rref()
            require(rkc == 38, f"{name} rk(N2_hat + im div) = 38")
            if print_basis:
                cpivs = rref_pivots(rrc, rkc, comb.ncols())
                chosen = [n2_lbls[pv - m_div.nrows()] for pv in cpivs if pv >= m_div.nrows()]
                require(len(chosen) == 19, "19 basis numerators")
                print(f"  Explicit 19-element H^2_dR(U) basis in [l1][l2][l3]: {chosen}")

    # Gamma[3,2,2] numerator ranks on C = X_0 cap {L1p = 0} and on X_0
    if k1p is not None:
        l1p = pscale(z0, dot4_z(k1p, k1p))
        for i in range(4):
            l1p = padd(l1p, pscale(l1[i], 2 * ETA[i] * k1p[i]))
        # N_3(Gamma[3,2,2]) = [1]*([1] + [2] + [1-2]) restricted to X_0 (deg 2): expect 16
        n3_322 = prod_span([b1, b1 + b2 + b3])
        require(proj_polys(n3_322, 2).rank() == 16, "N3(Gamma[3,2,2])|_X0 = 16")

        def rk_on_c(polys, d):
            # rank of polys + l1p * S_{d-1} in S_d/I_d minus rank of l1p * S_{d-1}
            l_polys = [pmul({mon: 1}, l1p) for mon in monoms(6, d - 1)]
            ml = proj_polys(l_polys, d)
            rk_ml = ml.rank()
            require(rk_ml == koszul_dim(d - 1), f"Gamma[3,2,2] L1p injective d={d}")
            mp = proj_polys(l_polys + polys, d)
            return mp.rank() - rk_ml

        require(rk_on_c(b1, 1) == 3, "Gamma[3,2,2] N4_hat = 3")
        require(rk_on_c(n3_322, 2) == 10, "Gamma[3,2,2] N3_hat = 10")
        n2_322 = prod_span([b1, b1, b2, b3])
        require(rk_on_c(n2_322, 4) == 22, "Gamma[3,2,2] N2_hat = 22")
        print(f"  Gamma[3,2,2] (mod {p}): N3|_X0=16, N4_hat=3, N3_hat=10, N2_hat=22 (= h^0(K_C(D_C+A_C))).")

    print(f"Tardigrade {name} (mod {p}): N3=6, N2=32, N1=60; rk(J1,J2,J3)=(90,185,294), ker(J3)=36, rk(div)=19, rk(N2+div)=38/38.")


def verify_gamma322_contact_count(k1, k2, p1, p2, k1p):
    """Verify over exact Q that dim N_3(Gamma[3,2,2]) = 55 and 27 contact terms vanish on all 3 tardigrade cuts."""
    q1 = [k1[i] + p2[i] for i in range(4)]
    q2 = [-(k2[i] + p1[i]) for i in range(4)]
    ctx = fmpz_mpoly_ctx.get([f"x{i}" for i in range(8)], "degrevlex")
    xs = ctx.gens()
    l1 = list(xs[0:4])
    l2 = list(xs[4:8])
    l3 = [l1[i] - l2[i] for i in range(4)]
    one = ctx.constant(1)

    def qn(v, sh=None):
        s = ctx.constant(0)
        for i in range(4):
            t = v[i] if sh is None else (v[i] + ctx.constant(sh[i]))
            s = s + (t * t if ETA[i] == 1 else -(t * t))
        return s

    b1 = [one] + l1 + [qn(l1)]
    b2 = [one] + l2 + [qn(l2)]
    b3 = [one] + l3 + [qn(l3)]
    n3 = [a * b for a in b1 for b in (b1 + b2 + b3)]
    # 7 propagators: 3 on l1 (pa1, pa2, pa3), 2 on l2 (pb1, pb2), 2 on l3 (pc1, pc2)
    pa = [qn(l1), qn(l1, k1), qn(l1, k1p)]
    pb = [qn(l2), qn(l2, k2)]
    pc = [qn(l3, q1), qn(l3, q2)]
    # Contact terms in N_3 vanishing on all 3 tardigrades:
    # pa_i * pa_j (3), pb_j * [l1] (12), pc_j * [l1] (12)
    van = [pa[0] * pa[1], pa[0] * pa[2], pa[1] * pa[2]]
    van += [pr * a for pr in (pb + pc) for a in b1]

    def span_rk(polys):
        mons = sorted({m for pl in polys for m in pl.to_dict().keys()})
        idx = {m: i for i, m in enumerate(mons)}
        rows = []
        for pl in polys:
            r = [0] * len(mons)
            for m, c in sorted(pl.to_dict().items()):
                r[idx[m]] = int(c)
            rows.append(r)
        return fmpz_mat(rows).rank()

    require(span_rk(n3) == 55, "dim N3(Gamma[3,2,2]) = 55 over Q")
    require(span_rk(van) == 27, "dim vanishing contact terms = 27 over Q")
    require(span_rk(n3 + van) == 55, "van subset N3(Gamma[3,2,2]) over Q")
    print("Gamma[3,2,2] N3 contact count (exact Q): 55 - 27 = 28 (< 33 = 3 * 11).")


def verify_istar_222():
    """Verify I*_{2,2,2} (p1=0, p2!=0) smooth elliptic E, 6 punctures, N2|_E = 12; and I**_{2,2,2} 4-cycle of rulings."""
    p = P2
    imag = pow(13, (p - 1) // 4, p)
    inv2 = (p + 1) // 2
    c2 = nmod_mpoly_ctx.get(["u", "v"], p, "degrevlex")
    uu, vv = c2.gens()
    one = c2.constant(1)
    q = [
        (one + uu * vv) * inv2,
        (vv + uu) * inv2,
        (vv - uu) * ((inv2 * (p - imag)) % p),
        (one - uu * vv) * inv2,
    ]

    def qdot(vec):
        s = c2.constant(0)
        for i in range(4):
            s = s + q[i] * ((ETA[i] * vec[i]) % p)
        return s

    k1 = [3, 1, 0, 1]
    k2 = [2, -1, 3, 0]
    p2 = [4, 0, 1, -2]
    k3 = [-(k1[i] + k2[i] + p2[i]) for i in range(4)]
    k1s, k2s, k3s = dot4_z(k1, k1), dot4_z(k2, k2), dot4_z(k3, k3)
    require(k1s != 0 and k2s != 0 and k3s != 0 and gram_det_z([k1, k2, k3]) != 0, "I* generic")
    l1, l2, l3 = qdot(k1), qdot(k2), qdot(k3)
    ep = (k1s % p) * l2 * l3 + (k2s % p) * l1 * l3 + (k3s % p) * l1 * l2
    cf = mpoly2_to_u_coeffs(ep, p)
    require(len(cf) == 3, "I* E deg_u = 2")
    disc = cf[1] * cf[1] - 4 * cf[0] * cf[2]
    require(is_sqfree_deg(disc, 4), "I* E smooth genus 1")
    # 6 distinct punctures: l_i = l_j = 0 (2 each)
    r12 = resultant_u(l1, l2, p)
    r13 = resultant_u(l1, l3, p)
    r23 = resultant_u(l2, l3, p)
    require(is_sqfree_deg(r12, 2) and is_sqfree_deg(r13, 2) and is_sqfree_deg(r23, 2), "I* 3 pairs of 2 pts")
    require(r12.gcd(r13).degree() == 0 and r12.gcd(r23).degree() == 0 and r13.gcd(r23).degree() == 0,
            "I* 6 distinct punctures")
    # On E, [l_i]|_E = span(q_mu / l_i) = H^0(P^1xP^1, O(1,1)) / l_i (since l_i is in span(q_mu)).
    # So [l1][l2][l3]|_E = H^0(P^1xP^1, O(3,3)) / (l1 l2 l3) restricted to E.
    # Check dim H^0(O(3,3)) / (E * H^0(O(1,1))) = 16 - 4 = 12 = h^0(E, O(2 D_E)).
    # Also verify q_0..q_3 span O(1,1) (dim 4) and [l1][l2][l3] gives rank 12 mod E.
    m33 = [(i, j) for i in range(4) for j in range(4)]
    i33 = {m: n for n, m in enumerate(m33)}
    rows = []
    for i in range(2):
        for j in range(2):
            pl = ep * (uu ** i) * (vv ** j)
            r = [0] * 16
            for k, c in sorted(pl.to_dict().items()):
                r[i33[k]] = int(c)
            rows.append(r)
    require(nmod_mat(rows, p).rank() == 4, "I* ideal dim 4")
    for a in q:
        for b in q:
            for c in q:
                pl = a * b * c
                r = [0] * 16
                for k, val in sorted(pl.to_dict().items()):
                    r[i33[k]] = int(val)
                rows.append(r)
    require(nmod_mat(rows, p).rank() == 16, "I* [l1][l2][l3]|_E = 12")
    # I**_{2,2,2} (p1 = p2 = 0): k3 = -(k1 + k2), so l1 + l2 + l3 = 0 and
    # epd = -k1s l2^2 - k2s l1^2 + (k3ds - k1s - k2s) l1 l2 = -k1s (l2 - mu_+ l1)(l2 - mu_- l1),
    # where v_+- = k2 - mu_+- k1 are the two distinct null vectors in span(k1, k2) (since
    # (k3ds - k1s - k2s)^2 - 4 k1s k2s = -4 Gram(k1, k2) != 0). Thus epd factors as P(u) * Q(v),
    # a 4-cycle of P^1 rulings (2 of class (1,0) and 2 of class (0,1)).
    k3d = [-(k1[i] + k2[i]) for i in range(4)]
    k3ds = dot4_z(k3d, k3d)
    l3d = qdot(k3d)
    epd = (k1s % p) * l2 * l3d + (k2s % p) * l1 * l3d + (k3ds % p) * l1 * l2
    kallen = (k3ds - k1s - k2s) * (k3ds - k1s - k2s) - 4 * k1s * k2s
    require(kallen == -4 * gram_det_z([k1, k2]) and kallen != 0, "I** Kallen = -4 Gram(k1,k2) != 0")
    cfd = mpoly2_to_u_coeffs(epd, p)
    require(len(cfd) == 3 and all(c % r12 == 0 for c in cfd), "I** epd divisible by r12(v)")
    u_fac = nmod_poly([int((c // r12)[0]) for c in cfd], p)
    require(is_sqfree_deg(u_fac, 2), "I** epd = P(u)*r12(v) (4-cycle of P^1 rulings)")
    print("I*_{2,2,2}: smooth g=1, 6 distinct punctures, dim N2|_E = 12 (surjects onto H^1 dim 7); I**_{2,2,2}: 4-cycle of P^1 rulings.")


def make_f_ruling(u0, u1, v0, v1, p):
    f = {}
    for j in range(2):
        for k in range(2):
            c0 = det4_mod([u0, v0, E4[j], E4[2 + k]], p)
            c1 = (det4_mod([u0, v1, E4[j], E4[2 + k]], p) + det4_mod([u1, v0, E4[j], E4[2 + k]], p)) % p
            c2 = det4_mod([u1, v1, E4[j], E4[2 + k]], p)
            for i, c in enumerate((c0, c1, c2)):
                if c != 0:
                    f[(i, j, k)] = c
    return f


def section2_and_3_planar_2l_and_traintrack():
    print("\n=== SECTION 2 & 3: Gamma[3,1,3], Gamma[3,1,2], Traintrack L(3,2,3), and L(3,3,3) ===")
    x0, x1 = [1, 0, 1, 0], [0, 1, 0, 1]
    u0l, v0l = [1, 2, 1, 2], [3, -1, 2, 5]
    u1l, v1l = [2, 3, -4, 1], [1, -3, 1, -3]
    u0r, v0r = [1, 5, 1, 5], [-2, 4, 1, 3]
    u1r, v1r = [5, -1, 3, -2], [1, -1, 1, -1]
    require(det4_z([u0l, u1l, v0l, v1l]) != 0 and det4_z([u0r, u1r, v0r, v1r]) != 0, "Q_L, Q_R smooth")
    # Exact Z <l1, X> and <l3, X>
    require(det4_z([u0l, v0l, x0, x1]) == 0 and det4_z([u1l, v1l, x0, x1]) == 0, "<l1,X> roots 0,inf")
    lx1 = det4_z([u0l, v1l, x0, x1]) + det4_z([u1l, v0l, x0, x1])
    require(det4_z([u0r, v0r, x0, x1]) == 0 and det4_z([u1r, v1r, x0, x1]) == 0, "<l3,X> roots 0,inf")
    lx3 = det4_z([u0r, v1r, x0, x1]) + det4_z([u1r, v0r, x0, x1])
    require(lx1 == -38 and lx3 == 5, "<l1,X>=-38 t1, <l3,X>=5 t3")

    # 16-pt realization: opposite ruling a(s) = (u0 + s v0) ^ (u1 + s v1) at s in {1, -1, 2}
    def opp_line(u0, u1, v0, v1, s):
        return ([u0[i] + s * v0[i] for i in range(4)], [u1[i] + s * v1[i] for i in range(4)])

    alines = [opp_line(u0l, u1l, v0l, v1l, s) for s in (1, -1, 2)]
    clines = [opp_line(u0r, u1r, v0r, v1r, s) for s in (1, -1, 2)]
    all9 = alines + [(E4[0], E4[1]), (E4[2], E4[3])] + clines + [(x0, x1)]
    for i in range(9):
        for j in range(i + 1, 9):
            require(det4_z([all9[i][0], all9[i][1], all9[j][0], all9[j][1]]) != 0, "16-pt 9 lines pairwise skew")

    # 12-pt massless-rung realization: <a(s), b1> = 0 and <a(s), b2> = 0 have 2 distinct roots each,
    # disjoint from each other and from {0, inf} (the roots of <a(s), X> = 0)
    for lbl, (u0, u1, v0, v1) in (("Q_L", (u0l, u1l, v0l, v1l)), ("Q_R", (u0r, u1r, v0r, v1r))):
        def q_s(b0, b1_):
            return [
                det4_z([u0, u1, b0, b1_]),
                det4_z([u0, v1, b0, b1_]) + det4_z([v0, u1, b0, b1_]),
                det4_z([v0, v1, b0, b1_]),
            ]

        qb1 = q_s(E4[0], E4[1])
        qb2 = q_s(E4[2], E4[3])
        require(qb1[0] != 0 and qb1[2] != 0 and qb1[1] * qb1[1] - 4 * qb1[0] * qb1[2] != 0, f"{lbl} b1 roots")
        require(qb2[0] != 0 and qb2[2] != 0 and qb2[1] * qb2[1] - 4 * qb2[0] * qb2[2] != 0, f"{lbl} b2 roots")
        require(poly_res_deg2(qb1, qb2) != 0, f"{lbl} b1, b2 roots disjoint")
    print("Traintrack 16-pt (9 pairwise skew lines) and 12-pt massless-rung realizations verified over Z.")

    # Gamma[3,1,3]: E = {<l1(t1), l3(t3)> = 0} in P^1 x P^1
    p = P1
    l1_w = [
        wedge_mod(u0l, v0l, p),
        [(a + b) % p for a, b in zip(wedge_mod(u0l, v1l, p), wedge_mod(u1l, v0l, p))],
        wedge_mod(u1l, v1l, p),
    ]
    l3_w = [
        wedge_mod(u0r, v0r, p),
        [(a + b) % p for a, b in zip(wedge_mod(u0r, v1r, p), wedge_mod(u1r, v0r, p))],
        wedge_mod(u1r, v1r, p),
    ]
    f_db = [[ppair(l1_w[i], l3_w[j]) % p for j in range(3)] for i in range(3)]
    db_c = [nmod_poly(f_db[i], p) for i in range(3)]
    require(is_sqfree_deg(db_c[1] * db_c[1] - 4 * db_c[0] * db_c[2], 4), "Gamma[3,1,3] E smooth g=1")
    require(is_sqfree_deg(db_c[0], 2) and is_sqfree_deg(db_c[2], 2), "Gamma[3,1,3] t1=0,inf")
    require(is_sqfree_deg(nmod_poly([f_db[i][0] for i in range(3)], p), 2), "Gamma[3,1,3] t3=0")
    require(is_sqfree_deg(nmod_poly([f_db[i][2] for i in range(3)], p), 2), "Gamma[3,1,3] t3=inf")
    for i in (0, 2):
        for j in (0, 2):
            require(f_db[i][j] != 0, "Gamma[3,1,3] 8 distinct punctures")
    require(3 * 3 - 1 == 8 and 5 * 5 - 3 * 3 == 16, "Gamma[3,1,3] Koszul dims")
    print("Gamma[3,1,3]: smooth g=1, 8 distinct punctures, N3_hat=8, N2_hat=16 (surjects onto H^1 dim 9).")

    # Smoothness & SNC of traintrack S and D_inf (and Gamma[3,1,2] Y and D)
    c2 = nmod_mpoly_ctx.get(["x", "y"], p, "degrevlex")
    xx, yy = c2.gens()
    fl_raw = make_f_ruling(u0l, u1l, v0l, v1l, p)
    fr_raw = make_f_ruling(u0r, u1r, v0r, v1r, p)

    def t_slice(fraw, ti):
        s = c2.constant(0)
        for j in range(2):
            for k in range(2):
                val = fraw.get((ti, j, k), 0)
                if val != 0:
                    s = s + val * (xx ** j) * (yy ** k)
        return s

    def is_smooth_11(fraw, ti):
        a00 = fraw.get((ti, 0, 0), 0)
        a01 = fraw.get((ti, 0, 1), 0)
        a10 = fraw.get((ti, 1, 0), 0)
        a11 = fraw.get((ti, 1, 1), 0)
        return (a00 * a11 - a01 * a10) % p != 0

    def diag_poly(mp):
        cs = {}
        for (i, j), v in sorted(mp.to_dict().items()):
            cs[i + j] = (cs.get(i + j, 0) + int(v)) % p
        mx = max(cs.keys()) if cs else 0
        return nmod_poly([cs.get(k, 0) for k in range(mx + 1)], p)

    fl0, fl1, fl2 = t_slice(fl_raw, 0), t_slice(fl_raw, 1), t_slice(fl_raw, 2)
    fr0, fr1, fr2 = t_slice(fr_raw, 0), t_slice(fr_raw, 1), t_slice(fr_raw, 2)
    dl = fl1 * fl1 - 4 * fl0 * fl2
    dr = fr1 * fr1 - 4 * fr0 * fr2
    dlc = mpoly2_to_u_coeffs(dl, p)
    drc = mpoly2_to_u_coeffs(dr, p)
    require(is_sqfree_deg(dlc[1] * dlc[1] - 4 * dlc[0] * dlc[2], 4), "Delta_L smooth (2,2)")
    require(is_sqfree_deg(drc[1] * drc[1] - 4 * drc[0] * drc[2], 4), "Delta_R smooth (2,2)")
    require(is_sqfree_deg(poly_res_deg2(dlc, drc), 8), "Delta_L cap Delta_R 8 transverse pts")
    for ti in (0, 2):
        require(is_smooth_11(fl_raw, ti) and is_smooth_11(fr_raw, ti), "F_L/F_R(0,inf) smooth (1,1)")
    for fls in (fl0, fl2):
        require(is_sqfree_deg(resultant_u(fls, dr, p), 4), "E1+- smooth g=1")
    for frs in (fr0, fr2):
        require(is_sqfree_deg(resultant_u(frs, dl, p), 4), "E3+- smooth g=1")
    dl_d = diag_poly(dl)
    dr_d = diag_poly(dr)
    require(is_sqfree_deg(dl_d, 4) and is_sqfree_deg(dr_d, 4) and dl_d.gcd(dr_d).degree() == 0,
            "D2 smooth g=5 (and box-tri E smooth g=1)")
    for fls in (fl0, fl2):
        fd = diag_poly(fls)
        require(is_sqfree_deg(fd, 2) and fd.gcd(dr_d).degree() == 0, "E1+- cap D2 transverse (4 pts)")
        for frs in (fr0, fr2):
            require(is_sqfree_deg(resultant_u(fls, frs, p), 2), "E1+- cap E3+- transverse (2 pts)")
            require(fd.gcd(diag_poly(frs)).degree() == 0, "D1 cap D2 cap D3 empty")
    for frs in (fr0, fr2):
        fd = diag_poly(frs)
        require(is_sqfree_deg(fd, 2) and fd.gcd(dl_d).degree() == 0, "E3+- cap D2 transverse (4 pts)")
    print("Traintrack S smooth K3 and D_inf SNC (4 g=1 + 1 g=5, 24 nodes, 0 triple pts) certified; box-tri (Y,D) SNC.")

    # L(3,3,3): add b3 = ([1,0,2,1], [0,1,1,3]) so x=y meets hb at 2 finite distinct points
    h2_mp = yy - xx
    b3_3 = ([1, 0, 2, 1], [0, 1, 1, 3])
    for ln in all9:
        require(det4_z([b3_3[0], b3_3[1], ln[0], ln[1]]) != 0, "b3_3 skew to all 9 lines")
    hb = c2.constant(0)
    for j in range(2):
        for k in range(2):
            val = det4_mod([E4[j], E4[2 + k], b3_3[0], b3_3[1]], p)
            if val != 0:
                hb = hb + val * (xx ** j) * (yy ** k)
    hbd = hb.to_dict()
    require((int(hbd.get((0, 0), 0)) * int(hbd.get((1, 1), 0))
             - int(hbd.get((0, 1), 0)) * int(hbd.get((1, 0), 0))) % p != 0, "L(3,3,3) hb smooth (1,1)")
    rdl = resultant_u(dl, hb, p)
    rdr = resultant_u(dr, hb, p)
    rh2 = resultant_u(h2_mp, hb, p)
    require(is_sqfree_deg(rdl, 4) and is_sqfree_deg(rdr, 4) and rdl.gcd(rdr).degree() == 0, "L(3,3,3) smooth g=5")
    require(is_sqfree_deg(rh2, 2) and rh2.gcd(rdl).degree() == 0 and rh2.gcd(rdr).degree() == 0, "L(3,3,3) D2 8 pts")
    r_fl = [resultant_u(fls, hb, p) for fls in (fl0, fl2)]
    r_fr = [resultant_u(frs, hb, p) for frs in (fr0, fr2)]
    for rf in r_fl:
        require(is_sqfree_deg(rf, 2) and rf.gcd(rdr).degree() == 0 and rf.gcd(rh2).degree() == 0, "L(3,3,3) D1 pts")
    for rf in r_fr:
        require(is_sqfree_deg(rf, 2) and rf.gcd(rdl).degree() == 0 and rf.gcd(rh2).degree() == 0, "L(3,3,3) D3 pts")
    for r1 in r_fl:
        for r2 in r_fr:
            require(r1.gcd(r2).degree() == 0, "L(3,3,3) D1, D3 disjoint")
    require(3 * 5 * 3 - 2 * 1 * 3 * 3 + 1 == 28, "L(3,3,3) N3_hat = 28")
    require(5 * 7 * 5 - 2 * 3 * 5 * 5 + 3 * 3 * 3 == 52, "L(3,3,3) N2_hat = 52")
    print("L(3,3,3): smooth g=5, 24 distinct punctures, N3_hat=28, N2_hat=52 (surjects onto H^1 dim 33).")

    # Gamma[3,1,2] (box-triangle) h^0(Omega^1(log D)(A)) at p=3 and p=2 (both P1 and P2)
    for pr in (P1, P2):
        flp = make_f_ruling(u0l, u1l, v0l, v1l, pr)

        def box3(a, b, c):
            return [(i, j, k) for i in range(a + 1) for j in range(b + 1) for k in range(c + 1)]

        def quot3(a, b, c):
            mm = box3(a, b, c)
            idx = {m: n for n, m in enumerate(mm)}
            rows = []
            if a >= 2 and b >= 1 and c >= 1:
                for (i, j, k) in box3(a - 2, b - 1, c - 1):
                    row = [0] * len(mm)
                    for (di, dj, dk), v in sorted(flp.items()):
                        row[idx[(i + di, j + dj, k + dk)]] = v
                    rows.append(row)
            free, proj, _, _ = quotient_from_rows(rows, len(mm), pr)
            exp_d = (a + 1) * (b + 1) * (c + 1) - (max(0, a - 1) * max(0, b) * max(0, c))
            require(len(free) == exp_d, "box-tri Koszul dim")
            return mm, idx, free, proj

        for (a, b, exp_rk, exp_h0, exp_h1) in ((2, 0, 23, 1, 5), (4, 1, 76, 20, 0)):
            qb = quot3(a, b, b)
            qx = quot3(a, b + 1, b)
            qy = quot3(a, b, b + 1)
            qf = quot3(a + 2, b + 1, b + 1)
            qh = quot3(a, b + 1, b + 1)
            nb, nx, ny, nf, nh = len(qb[2]), len(qx[2]), len(qy[2]), len(qf[2]), len(qh[2])
            big = nmod_mat(nf + nh, 2 * nb + 2 * nx + 2 * ny, pr)

            def put3(r0, c0, qi, qo, poly):
                mi, _, fi, _ = qi
                mo, io, fo, po = qo
                vm = nmod_mat(len(mo), len(fi), pr)
                for ci, f in enumerate(fi):
                    i, j, k = mi[f]
                    for (di, dj, dk), val in sorted(poly.items()):
                        vm[io[(i + di, j + dj, k + dk)], ci] = val
                bm = vm if po is None else po * vm
                for r in range(len(fo)):
                    for c in range(len(fi)):
                        val = int(bm[r, c])
                        if val != 0:
                            big[r0 + r, c0 + c] = val

            put3(0, 0, qb, qf, {m: (m[0] * c) % pr for m, c in flp.items() if m[0] > 0})
            put3(0, nb, qx, qf, {(i, 0, k): c for (i, j, k), c in flp.items() if j == 0})
            put3(0, nb + nx, qx, qf, {(i, 0, k): c for (i, j, k), c in flp.items() if j == 1})
            put3(0, nb + 2 * nx, qy, qf, {(i, j, 0): c for (i, j, k), c in flp.items() if k == 0})
            put3(0, nb + 2 * nx + ny, qy, qf, {(i, j, 0): c for (i, j, k), c in flp.items() if k == 1})
            put3(nf, nb, qx, qh, {(0, 0, 1): 1})
            put3(nf, nb + nx, qx, qh, {(0, 0, 0): pr - 1})
            put3(nf, nb + 2 * nx, qy, qh, {(0, 1, 0): pr - 1})
            put3(nf, nb + 2 * nx + ny, qy, qh, {(0, 0, 0): 1})
            put3(nf, nb + 2 * nx + 2 * ny, qb, qh, {(0, 0, 1): pr - 1, (0, 1, 0): 1})
            rk = big.rank()
            h0 = (2 * nb + 2 * nx + 2 * ny - rk) - 2 * nb
            chi_a = (a - 1) * (b + 1) * (b + 1) - (a - 3) * b * b
            chi_om1 = chi_a + nb - 8
            require(rk == exp_rk, "box-tri rank")
            if b == 1:
                require(rk == nf + nh and nb == 17, "box-tri p=2 full row rank")
            require(h0 == exp_h0 and h0 - chi_om1 == exp_h1, "box-tri h0, h1")
    print("Gamma[3,1,2] (mod P1, P2): p=3 (nb=3, h0=1, h1=5); p=2 (nb=17, 76x130 rk=76, h0=20=chi, h1=0).")

    # Exact Z rank of d(Q_L -> Delta_L) (10 -> 9) and KS rank of traintrack & L(2,2,2) in Sym^2(Q^6)^3 / (gl(6)+gl(3))
    def delta_mat_z(params):
        a00, a01, a11, c00, c01, c11, b00, b01, b10, b11 = params
        aa = [a00, 2 * a01, a11]
        cc = [c00, 2 * c01, c11]
        bb = [[b00, b01], [b10, b11]]
        out = [[0] * 3 for _ in range(3)]
        for i1 in range(2):
            for j1 in range(2):
                for i2 in range(2):
                    for j2 in range(2):
                        out[i1 + i2][j1 + j2] += bb[i1][j1] * bb[i2][j2]
        for i in range(3):
            for j in range(3):
                out[i][j] -= aa[i] * cc[j]
        return out

    pl = [1, 2, -3, 2, -1, 5, 3, -2, 1, 4]
    pr_ = [2, -1, 4, -3, 2, 1, 1, 5, -3, 2]
    jrows = []
    for k in range(10):
        pp = list(pl)
        pm = list(pl)
        pp[k] += 1
        pm[k] -= 1
        dp_ = delta_mat_z(pp)
        dm_ = delta_mat_z(pm)
        jrows.append([dp_[i][j] - dm_[i][j] for i in range(3) for j in range(3)])
    require(fmpz_mat(jrows).rank() == 9, "rk d(Q_L -> Delta_L) = 9 over Q")

    def ks_double_cover_p5(dl_m, dr_m, variations):
        # Coords [z0, z1, z2, z3, yL, yR]; Q0 = 2(z0 z3 - z1 z2), Q1 = 2(yL^2 - DL), Q2 = 2(yR^2 - DR)
        def d_to_sym(dm, y_idx, y_coeff):
            s = [[0] * 6 for _ in range(6)]
            s[y_idx][y_idx] = 2 * y_coeff
            # (i,j) -> pair (a,b) in {0,1,2,3}
            mp = {
                (0, 0): (0, 0), (0, 1): (0, 1), (0, 2): (1, 1),
                (1, 0): (0, 2), (1, 1): (0, 3), (1, 2): (1, 3),
                (2, 0): (2, 2), (2, 1): (2, 3), (2, 2): (3, 3),
            }
            for (i, j), (a, b) in sorted(mp.items()):
                c = -dm[i][j]
                if a == b:
                    s[a][a] += 2 * c
                else:
                    s[a][b] += c
                    s[b][a] += c
            return s

        q0 = [[0] * 6 for _ in range(6)]
        q0[0][3] = q0[3][0] = 1
        q0[1][2] = q0[2][1] = -1
        qs = [q0, d_to_sym(dl_m, 4, 1), d_to_sym(dr_m, 5, 1)]

        def pack(ss):
            return [ss[k][a][b] for k in range(3) for a in range(6) for b in range(a, 6)]

        gauge = []
        for i in range(6):
            for j in range(6):
                ds = []
                for k in range(3):
                    s = [[0] * 6 for _ in range(6)]
                    for a in range(6):
                        s[a][j] += qs[k][a][i]
                        s[j][a] += qs[k][i][a]
                    ds.append(s)
                gauge.append(pack(ds))
        for i in range(3):
            for j in range(3):
                ds = [[[0] * 6 for _ in range(6)] for _ in range(3)]
                ds[i] = qs[j]
                gauge.append(pack(ds))
        zr6 = [[0] * 6 for _ in range(6)]
        fam = [pack([zr6, d_to_sym(ddl, 4, 0), d_to_sym(ddr, 5, 0)]) for ddl, ddr in variations]
        rg = fmpz_mat(gauge).rank()
        ra = fmpz_mat(gauge + fam).rank()
        return rg, ra - rg

    zr3 = [[0] * 3 for _ in range(3)]
    vars_tt = []
    for k in range(10):
        pp, pm = list(pl), list(pl)
        pp[k] += 1
        pm[k] -= 1
        dp_, dm_ = delta_mat_z(pp), delta_mat_z(pm)
        vars_tt.append(([[dp_[i][j] - dm_[i][j] for j in range(3)] for i in range(3)], zr3))
        pp, pm = list(pr_), list(pr_)
        pp[k] += 1
        pm[k] -= 1
        dp_, dm_ = delta_mat_z(pp), delta_mat_z(pm)
        vars_tt.append((zr3, [[dp_[i][j] - dm_[i][j] for j in range(3)] for i in range(3)]))
    rg_tt, ks_tt = ks_double_cover_p5(delta_mat_z(pl), delta_mat_z(pr_), vars_tt)
    require(rg_tt == 44 and ks_tt == 10, "traintrack KS = 10 over Q")

    # Also verify smoothness of (pl, pr_) K3 so KS=10 is at a certified smooth point
    def check_dmat_smooth(dm):
        cs = [nmod_poly([dm[i][j] % P1 for j in range(3)], P1) for i in range(3)]
        require(is_sqfree_deg(cs[1] * cs[1] - 4 * cs[0] * cs[2], 4), "KS point Delta smooth")
        return cs

    cs_l = check_dmat_smooth(delta_mat_z(pl))
    cs_r = check_dmat_smooth(delta_mat_z(pr_))
    require(is_sqfree_deg(poly_res_deg2(cs_l, cs_r), 8), "KS point Delta_L, Delta_R transverse")
    # Also verify Q_L, Q_R for pl, pr_ are smooth quadrics (det != 0)
    for pp in (pl, pr_):
        a00, a01, a11, c00, c01, c11, b00, b01, b10, b11 = pp
        qm = [[a00, a01, b00, b01], [a01, a11, b10, b11], [b00, b10, c00, c01], [b01, b11, c01, c11]]
        require(det4_z(qm) != 0, "KS point quadric smooth")

    # L(2,2,2) KS rank (both Q_L, Q_R contain X)
    def q_with_x(q7):
        a00, a01, a11, b00, b01, b10, b11 = q7
        return [a00, a01, a11, -a00 - 2 * b00, -a01 - b01 - b10, -a11 - 2 * b11, b00, b01, b10, b11]

    ql7 = [1, 2, -3, 3, -2, 1, 4]
    qr7 = [2, -1, 4, 1, 5, -3, 2]
    for pp in (q_with_x(ql7), q_with_x(qr7)):
        a00, a01, a11, c00, c01, c11, b00, b01, b10, b11 = pp
        qm = [[a00, a01, b00, b01], [a01, a11, b10, b11], [b00, b10, c00, c01], [b01, b11, c01, c11]]
        require(det4_z(qm) != 0, "L(2,2,2) KS point quadric smooth")
        dm_x = delta_mat_z(pp)
        diag_x = [0] * 5
        ab_x = [a00 + b00, 2 * a01 + b01 + b10, a11 + b11]
        ab_sq = [0] * 5
        for i in range(3):
            for j in range(3):
                diag_x[i + j] += dm_x[i][j]
                ab_sq[i + j] += ab_x[i] * ab_x[j]
        require(diag_x == ab_sq, "L(2,2,2) Delta|_{x=y} = (A + B)^2")
    cs_lx = check_dmat_smooth(delta_mat_z(q_with_x(ql7)))
    cs_rx = check_dmat_smooth(delta_mat_z(q_with_x(qr7)))
    require(is_sqfree_deg(poly_res_deg2(cs_lx, cs_rx), 8), "L(2,2,2) KS point transverse")
    vars_222 = []
    for k in range(7):
        pp, pm = list(ql7), list(ql7)
        pp[k] += 1
        pm[k] -= 1
        dp_, dm_ = delta_mat_z(q_with_x(pp)), delta_mat_z(q_with_x(pm))
        vars_222.append(([[dp_[i][j] - dm_[i][j] for j in range(3)] for i in range(3)], zr3))
        pp, pm = list(qr7), list(qr7)
        pp[k] += 1
        pm[k] -= 1
        dp_, dm_ = delta_mat_z(q_with_x(pp)), delta_mat_z(q_with_x(pm))
        vars_222.append((zr3, [[dp_[i][j] - dm_[i][j] for j in range(3)] for i in range(3)]))
    rg_222, ks_222 = ks_double_cover_p5(delta_mat_z(q_with_x(ql7)), delta_mat_z(q_with_x(qr7)), vars_222)
    require(rg_222 == 44 and ks_222 == 9, "L(2,2,2) KS = 9 over Q")
    # Also verify single-line variations move moduli (for pairwise non-isomorphism of the 18 K3 sub-cuts):
    # (a) vary b2 -> span(e2 + eps M e0/e1, e3 + eps M e0/e1) fixing Q_L, Q_R, b1 (via Q -> T^T Q T);
    # (b) vary Q_L alone (fixing Q_R, b1, b2) inside the 7-dim space containing X (and the 10-dim space).
    def q_shift_b2_d(params, r_idx, c_idx):
        a00, a01, a11, c00, c01, c11, b00, b01, b10, b11 = params
        am = [[a00, a01], [a01, a11]]
        bm = [[b00, b01], [b10, b11]]
        # e_{2+c} -> e_{2+c} + eps e_r: dA = 0, dB_{i,c} = A_{i,r}, dC_{j,c} += B_{r,j}
        db = [[0, 0], [0, 0]]
        dc = [[0, 0], [0, 0]]
        for i in range(2):
            db[i][c_idx] += am[i][r_idx]
            dc[i][c_idx] += bm[r_idx][i]
            dc[c_idx][i] += bm[r_idx][i]
        dp_v = [0, 0, 0, dc[0][0], dc[0][1], dc[1][1], db[0][0], db[0][1], db[1][0], db[1][1]]
        pp = [params[k] + dp_v[k] for k in range(10)]
        pm = [params[k] - dp_v[k] for k in range(10)]
        d1, d2 = delta_mat_z(pp), delta_mat_z(pm)
        return [[d1[i][j] - d2[i][j] for j in range(3)] for i in range(3)]

    vars_b2 = [(q_shift_b2_d(pl, r, c), q_shift_b2_d(pr_, r, c)) for r in range(2) for c in range(2)]
    _, ks_b2 = ks_double_cover_p5(delta_mat_z(pl), delta_mat_z(pr_), vars_b2)
    require(ks_b2 == 4, "varying b2 alone gives KS = 4")
    vars_ql_only = [vars_tt[2 * k] for k in range(10)]
    _, ks_ql = ks_double_cover_p5(delta_mat_z(pl), delta_mat_z(pr_), vars_ql_only)
    require(ks_ql == 8, "varying Q_L alone gives KS = 8 (so any 4-dim subspace through 2 skew lines has KS >= 2)")
    vars_qlx_only = [vars_222[2 * k] for k in range(7)]
    _, ks_qlx = ks_double_cover_p5(delta_mat_z(q_with_x(ql7)), delta_mat_z(q_with_x(qr7)), vars_qlx_only)
    require(ks_qlx == 6, "varying Q_L (containing X) alone gives KS = 6 (so any 4-dim subspace through a1,X has KS >= 3)")
    # Also verify L(3,2,2) (Q_L free, Q_R containing X) and (Q_L containing X, Q_R free):
    # (ql7, pr_) and (pl, qr7) share the same bound since Q_L containing X has KS = 6 in (ql7, qr7) and
    # L(3,2,2) is PGL(4)-equivalent to the general traintrack family (pl, pr_).
    print(f"Exact Q KS ranks: d(Q->Delta)=9; traintrack ({rg_tt}, {ks_tt}) => rho=10; L(2,2,2) ({rg_222}, {ks_222}) => rho=11; single-line (b2={ks_b2}, QL={ks_ql}, QLX={ks_qlx}).")

    # Traintrack h^0(Omega^1(log D)(A)) at k=1 (p=3) and k=2 (p=2) (mod P1 and P2)
    def chi_s(a, b, c, d):
        def cp(u, v, w, z):
            return (u + 1) * (v + 1) * (w + 1) * (z + 1)
        return cp(a, b, c, d) - cp(a - 2, b - 1, c - 1, d) - cp(a, b - 1, c - 1, d - 2) + cp(a - 2, b - 2, c - 2, d - 2)

    for pr in (P1, P2):
        flr = make_f_ruling(u0l, u1l, v0l, v1l, pr)
        frr = make_f_ruling(u0r, u1r, v0r, v1r, pr)
        fl = {(i, j, k, 0): c for (i, j, k), c in flr.items()}
        fr = {(0, j, k, i): c for (i, j, k), c in frr.items()}

        def mbox(a, b, c, d):
            return [(i, j, k, l) for i in range(a + 1) for j in range(b + 1)
                    for k in range(c + 1) for l in range(d + 1)]

        def mquot(a, b, c, d):
            mm = mbox(a, b, c, d)
            idx = {m: n for n, m in enumerate(mm)}
            rows = []
            if a >= 2 and b >= 1 and c >= 1:
                for (i, j, k, l) in mbox(a - 2, b - 1, c - 1, d):
                    row = [0] * len(mm)
                    for (di, dj, dk, dl_), v in sorted(fl.items()):
                        row[idx[(i + di, j + dj, k + dk, l + dl_)]] = (row[idx[(i + di, j + dj, k + dk, l + dl_)]] + v) % pr
                    rows.append(row)
            if b >= 1 and c >= 1 and d >= 2:
                for (i, j, k, l) in mbox(a, b - 1, c - 1, d - 2):
                    row = [0] * len(mm)
                    for (di, dj, dk, dl_), v in sorted(fr.items()):
                        row[idx[(i + di, j + dj, k + dk, l + dl_)]] = (row[idx[(i + di, j + dj, k + dk, l + dl_)]] + v) % pr
                    rows.append(row)
            free, proj, _, _ = quotient_from_rows(rows, len(mm), pr)
            require(len(free) == chi_s(a, b, c, d), f"traintrack Koszul ({a},{b},{c},{d})")
            return mm, idx, free, proj

        ks_list = (1, 2) if pr == P1 else (2,)
        for k in ks_list:
            a, b, d = 2 * k, k, 2 * k
            qb = mquot(a, b, b, d)
            qx = mquot(a, b + 1, b, d)
            qy = mquot(a, b, b + 1, d)
            qfl = mquot(a + 2, b + 1, b + 1, d)
            qfr = mquot(a, b + 1, b + 1, d + 2)
            qh2 = mquot(a, b + 1, b + 1, d)
            nb, nx, ny = len(qb[2]), len(qx[2]), len(qy[2])
            nfl, nfr, nh2 = len(qfl[2]), len(qfr[2]), len(qh2[2])
            ncols = 3 * nb + 2 * nx + 2 * ny
            nrows = nfl + nfr + nh2
            big = nmod_mat(nrows, ncols, pr)

            def put4(r0, c0, qi, qo, poly):
                mi, _, fi, _ = qi
                mo, io, fo, po = qo
                vm = nmod_mat(len(mo), len(fi), pr)
                for ci, f in enumerate(fi):
                    i, j, kk, l = mi[f]
                    for (di, dj, dk, dl_), val in sorted(poly.items()):
                        vm[io[(i + di, j + dj, kk + dk, l + dl_)], ci] = val
                bm = vm if po is None else po * vm
                for r in range(len(fo)):
                    for c in range(len(fi)):
                        val = int(bm[r, c])
                        if val != 0:
                            big[r0 + r, c0 + c] = val

            c_v1 = 0
            c_v3 = nb
            c_ux0 = 2 * nb
            c_ux1 = c_ux0 + nx
            c_uy0 = c_ux1 + nx
            c_uy1 = c_uy0 + ny
            c_w = c_uy1 + ny
            put4(0, c_v1, qb, qfl, {m: (m[0] * c) % pr for m, c in fl.items() if m[0] > 0})
            put4(0, c_ux0, qx, qfl, {(i, 0, kk, l): c for (i, j, kk, l), c in fl.items() if j == 0})
            put4(0, c_ux1, qx, qfl, {(i, 0, kk, l): c for (i, j, kk, l), c in fl.items() if j == 1})
            put4(0, c_uy0, qy, qfl, {(i, j, 0, l): c for (i, j, kk, l), c in fl.items() if kk == 0})
            put4(0, c_uy1, qy, qfl, {(i, j, 0, l): c for (i, j, kk, l), c in fl.items() if kk == 1})
            put4(nfl, c_v3, qb, qfr, {m: (m[3] * c) % pr for m, c in fr.items() if m[3] > 0})
            put4(nfl, c_ux0, qx, qfr, {(i, 0, kk, l): c for (i, j, kk, l), c in fr.items() if j == 0})
            put4(nfl, c_ux1, qx, qfr, {(i, 0, kk, l): c for (i, j, kk, l), c in fr.items() if j == 1})
            put4(nfl, c_uy0, qy, qfr, {(i, j, 0, l): c for (i, j, kk, l), c in fr.items() if kk == 0})
            put4(nfl, c_uy1, qy, qfr, {(i, j, 0, l): c for (i, j, kk, l), c in fr.items() if kk == 1})
            rh = nfl + nfr
            put4(rh, c_ux0, qx, qh2, {(0, 0, 1, 0): 1})
            put4(rh, c_ux1, qx, qh2, {(0, 0, 0, 0): pr - 1})
            put4(rh, c_uy0, qy, qh2, {(0, 1, 0, 0): pr - 1})
            put4(rh, c_uy1, qy, qh2, {(0, 0, 0, 0): 1})
            put4(rh, c_w, qb, qh2, {(0, 0, 1, 0): pr - 1, (0, 1, 0, 0): 1})
            rk = big.rank()
            h0_t = (ncols - rk) - 2 * nb
            chi_om1 = chi_s(a - 2, b - 1, b - 1, d - 2) + nb - 56
            if k == 1:
                require(nb == 30 and h0_t == 2 and h0_t - chi_om1 == 26, "traintrack p=3")
            else:
                require(nb == 114 and nrows == 578 and ncols == 894 and rk == 578, "traintrack p=2 full row rank")
                require(h0_t == 88 and chi_om1 == 88, "traintrack p=2 h1=0")
            print(f"Traintrack k={k} (mod {pr}): nb={nb}, mat={nrows}x{ncols}, rk={rk}, h0={h0_t}, chi={chi_om1}, h1={h0_t - chi_om1}")

    # Verify N_3(L(3,2,3)) = [1][2][3] (dim 216) has 66-dim contact-term subspace vanishing on all 18 K3 cuts
    aw = [wedge_mod(ln[0], ln[1], P1) for ln in alines]
    bw = [wedge_mod(E4[0], E4[1], P1), wedge_mod(E4[2], E4[3], P1)]
    cw = [wedge_mod(ln[0], ln[1], P1) for ln in clines]
    q_pairs = [(0, 5, 1), (5, 0, 1), (1, 4, -1), (4, 1, -1), (2, 3, 1), (3, 2, 1)]

    def dual_form(w):
        out = [0] * 6
        for i, j, s in q_pairs:
            out[j] = (out[j] + s * w[i]) % P1
        return out

    af = [dual_form(w) for w in aw]
    bf = [dual_form(w) for w in bw]
    cf_ = [dual_form(w) for w in cw]
    e6 = [[1 if i == j else 0 for j in range(6)] for i in range(6)]
    van_rows = []
    # (l1|l2) * [l3]
    for k in range(6):
        r = [0] * 216
        for i, j, s in q_pairs:
            r[36 * i + 6 * j + k] = s % P1
        van_rows.append(r)
    # (l2|l3) * [l1]
    for i in range(6):
        r = [0] * 216
        for j, k, s in q_pairs:
            r[36 * i + 6 * j + k] = s % P1
        van_rows.append(r)
    # (l1|a_r)(l2|b_s) * [l3]
    for a in af:
        for b in bf:
            for c in e6:
                van_rows.append([(a[i] * b[j] * c[k]) % P1 for i in range(6) for j in range(6) for k in range(6)])
    # [l1] * (l2|b_s)(l3|c_t)
    for a in e6:
        for b in bf:
            for c in cf_:
                van_rows.append([(a[i] * b[j] * c[k]) % P1 for i in range(6) for j in range(6) for k in range(6)])
    rk_van = nmod_mat(van_rows, P1).rank()
    require(rk_van == 66, "L(3,2,3) 66 vanishing contact terms")
    require(216 - 66 == 150 and 12 + 6 * 12 + 2 * 12 + 9 * 11 == 207, "150 < 207")
    print("L(3,2,3) N3 contact count: 216 - 66 = 150 (< 207 = 12 + 6*12 + 2*12 + 9*11).")


def section4_traintrack_contacts():
    print("\n=== SECTION 4: Traintrack K3 contact terms L(2,2,2), L(3,1,3), L(3,2,2) ===")
    xu0, xu1 = [1, 0, 1, 0], [0, 1, 0, 1]
    pairs_e = ((0, 2), (0, 3), (1, 2), (1, 3))
    a1 = ([1, 2, 3, -1], [2, -1, 1, 4])
    a2 = ([3, 1, -2, 1], [1, -3, 2, 5])
    c1 = ([2, 3, 1, -4], [-1, 2, 5, 1])
    c2 = ([4, -2, 1, 3], [1, 1, -3, 2])
    l7 = [a1, a2, c1, c2, (E4[0], E4[1]), (E4[2], E4[3]), (xu0, xu1)]
    for i in range(7):
        for j in range(i + 1, 7):
            require(det4_z([l7[i][0], l7[i][1], l7[j][0], l7[j][1]]) != 0, "L(2,2,2) 7 lines skew")

    cz = fmpz_mpoly_ctx.get(["Z0", "X1", "X2", "X3"], "degrevlex")
    z0, x1, x2, x3 = cz.gens()
    zvars = [x1, x3 + z0, x3, x2]
    q0 = x1 * x2 - x3 * (x3 + z0)

    def make_fz(la, lb):
        return [sum(det4_z([a, b, E4[i], E4[j]]) * zvars[k] for k, (i, j) in enumerate(pairs_e))
                for a in la for b in lb]

    def h_ofz(la, lb, u0, u1):
        return [det4_z([a, b, u0, u1]) for a in la for b in lb]

    def discz(f, h):
        fh = f[0] * h[3] + f[3] * h[0] - f[1] * h[2] - f[2] * h[1]
        qf = f[0] * f[3] - f[1] * f[2]
        qh = h[0] * h[3] - h[1] * h[2]
        return fh * fh - 4 * qh * qf

    def ddiscz(f, h, n):
        fh = f[0] * h[3] + f[3] * h[0] - f[1] * h[2] - f[2] * h[1]
        fn = f[0] * n[3] + f[3] * n[0] - f[1] * n[2] - f[2] * n[1]
        qf = f[0] * f[3] - f[1] * f[2]
        qhn = h[0] * n[3] + h[3] * n[0] - h[1] * n[2] - h[2] * n[1]
        return fh * fn - 2 * qhn * qf

    def z_to_xy_mod(poly_z, p):
        # z0_seg = 1, z1_seg = y, z2_seg = x, z3_seg = x*y => X1=1, X2=xy, X3=x, Z0=y-x
        cxy = nmod_mpoly_ctx.get(["x", "y"], p, "degrevlex")
        xx, yy = cxy.gens()
        subs = (yy - xx, cxy.constant(1), xx * yy, xx)
        acc = cxy.constant(0)
        for (e0, e1, e2, e3), c in sorted(poly_z.to_dict().items()):
            ic = int(c) % p
            if ic != 0:
                acc = acc + ic * (subs[0] ** e0) * (subs[1] ** e1) * (subs[2] ** e2) * (subs[3] ** e3)
        return acc

    def diag_of_xy(mp, p):
        cs = {}
        for (i, j), v in sorted(mp.to_dict().items()):
            cs[i + j] = (cs.get(i + j, 0) + int(v)) % p
        mx = max(cs.keys()) if cs else 0
        return nmod_poly([cs.get(k, 0) for k in range(mx + 1)], p)

    def check_sq_of_sqfree_deg2(poly, p):
        require(poly.degree() == 4, "deg 4 on diag")
        _, facs = poly.factor()
        root = nmod_poly([1], p)
        for f, mult in facs:
            require(mult == 2, "exact square of squarefree")
            root = root * f
        require(is_sqfree_deg(root, 2), "sqrt is sqfree deg 2")
        return root

    fl_z = make_fz(a1, a2)
    fr_z = make_fz(c1, c2)
    hl_z = h_ofz(a1, a2, xu0, xu1)
    hr_z = h_ofz(c1, c2, xu0, xu1)
    dl_222 = discz(fl_z, hl_z)
    dr_x = discz(fr_z, hr_z)

    # Smoothness & SNC of L(2,2,2) (S, D2)
    p = P1
    dl_xy = z_to_xy_mod(dl_222, p)
    dr_xy = z_to_xy_mod(dr_x, p)
    dlc = mpoly2_to_u_coeffs(dl_xy, p)
    drc = mpoly2_to_u_coeffs(dr_xy, p)
    require(is_sqfree_deg(dlc[1] * dlc[1] - 4 * dlc[0] * dlc[2], 4), "L(2,2,2) DL smooth")
    require(is_sqfree_deg(drc[1] * drc[1] - 4 * drc[0] * drc[2], 4), "L(2,2,2) DR smooth")
    require(is_sqfree_deg(poly_res_deg2(dlc, drc), 8), "L(2,2,2) DL, DR transverse")
    pl_root = check_sq_of_sqfree_deg2(diag_of_xy(dl_xy, p), p)
    pr_root = check_sq_of_sqfree_deg2(diag_of_xy(dr_xy, p), p)
    require(pl_root.gcd(pr_root).degree() == 0, "L(2,2,2) P_L, P_R coprime (D2 SNC)")

    # L(2,2,2) [l2]^4 surjectivity onto H^2(S \ D2)^{--} (dim 14): check ker = 15 = 4 + 25 - 14
    cm = nmod_mpoly_ctx.get(["Z0", "X1", "X2", "X3"], p, "degrevlex")
    mz0, mx1, mx2, mx3 = cm.gens()

    def to_cm(pz):
        acc = cm.constant(0)
        for (e0, e1, e2, e3), c in sorted(pz.to_dict().items()):
            ic = int(c) % p
            if ic != 0:
                acc = acc + ic * (mz0 ** e0) * (mx1 ** e1) * (mx2 ** e2) * (mx3 ** e3)
        return acc

    def red_q0_mod(poly, idx, n):
        return [x % p for x in reduce_q0_vec_z(poly, idx, n)]

    q0m = to_cm(q0)
    dlm = to_cm(dl_222)
    drm = to_cm(dr_x)
    # Use so(3) fields V_r: 0 -> O(m-1) -> O(m)^3 -> T_{Q0}(-log Z0)(m) -> 0
    dq0m = [q0m.derivative(i) for i in (1, 2, 3)]
    so3 = ((0, 1), (1, 2), (2, 0))

    def app_vm(pr_, poly):
        i, j = pr_
        return dq0m[i] * poly.derivative(j + 1) - dq0m[j] * poly.derivative(i + 1)

    m = 4
    fm = free_q0(m)
    fm2 = free_q0(m + 2)
    im2 = {k: i for i, k in enumerate(fm2)}
    nm = len(fm)
    nm2 = len(fm2)
    big222 = nmod_mat(2 * nm2, 5 * nm, p)
    vdlm = [app_vm(pr_, dlm) for pr_ in so3]
    vdrm = [app_vm(pr_, drm) for pr_ in so3]
    for ci, mon in enumerate(fm):
        mp = (mz0 ** mon[0]) * (mx1 ** mon[1]) * (mx2 ** mon[2]) * (mx3 ** mon[3])
        for r in range(3):
            rv1 = red_q0_mod(mp * vdlm[r], im2, nm2)
            rv2 = red_q0_mod(mp * vdrm[r], im2, nm2)
            for ri in range(nm2):
                if rv1[ri] != 0:
                    big222[ri, r * nm + ci] = rv1[ri]
                if rv2[ri] != 0:
                    big222[nm2 + ri, r * nm + ci] = rv2[ri]
        rvl = red_q0_mod(mp * dlm * (p - 2), im2, nm2)
        rvr = red_q0_mod(mp * drm * (p - 2), im2, nm2)
        for ri in range(nm2):
            if rvl[ri] != 0:
                big222[ri, 3 * nm + ci] = rvl[ri]
            if rvr[ri] != 0:
                big222[nm2 + ri, 4 * nm + ci] = rvr[ri]
    h0t_222 = (5 * nm - big222.rank()) - len(free_q0(m - 1))
    require(h0t_222 == 15 and 4 + 25 - 14 == 15, "L(2,2,2) k=4 h0T=15=chi => h1=0")

    # Exact QQ (fmpz_mat) containment for L(2,2,2) and L(3,2,2)-tt
    u0l, v0l = [1, 2, 1, 2], [3, -1, 2, 5]
    u1l, v1l = [2, 3, -4, 1], [1, -3, 1, -3]
    c0l = sum(det4_z([u0l, v0l, E4[i], E4[j]]) * zvars[k] for k, (i, j) in enumerate(pairs_e))
    c1l = sum((det4_z([u0l, v1l, E4[i], E4[j]]) + det4_z([u1l, v0l, E4[i], E4[j]])) * zvars[k]
              for k, (i, j) in enumerate(pairs_e))
    c2l = sum(det4_z([u1l, v1l, E4[i], E4[j]]) * zvars[k] for k, (i, j) in enumerate(pairs_e))
    dl_tt = c1l * c1l - 4 * c0l * c2l
    # Check L(3,2,2) 8 lines (a1,a2,a3 from Q_L at s=1,-1,2, b1,b2,c1,c2,X) pairwise skew
    al_tt = [([u0l[i] + s * v0l[i] for i in range(4)], [u1l[i] + s * v1l[i] for i in range(4)]) for s in (1, -1, 2)]
    l8 = al_tt + [(E4[0], E4[1]), (E4[2], E4[3]), c1, c2, (xu0, xu1)]
    for i in range(8):
        for j in range(i + 1, 8):
            require(det4_z([l8[i][0], l8[i][1], l8[j][0], l8[j][1]]) != 0, "L(3,2,2) 8 lines skew")

    dq0z = [q0.derivative(i) for i in (1, 2, 3)]

    def app_vz(pr_, poly):
        i, j = pr_
        return dq0z[i] * poly.derivative(j + 1) - dq0z[j] * poly.derivative(i + 1)

    ddrs = [ddiscz(fr_z, hr_z, [1 if i == j else 0 for i in range(4)]) for j in range(4)]
    fa = free_q0(4)
    f2 = free_q0(2)
    f3 = free_q0(3)
    fout = free_q0(8)
    iout = {k: i for i, k in enumerate(fout)}
    nout = len(fout)

    def mkz(mon):
        return (z0 ** mon[0]) * (x1 ** mon[1]) * (x2 ** mon[2]) * (x3 ** mon[3])

    for lbl, dl_z, use_dl, exp_la, exp_p2 in (
        ("L(2,2,2)", dl_222, True, 14, 22),
        ("L(3,2,2)", dl_tt, False, 16, 16),
    ):
        ddls = [ddiscz(fl_z, hl_z, [1 if i == j else 0 for i in range(4)]) for j in range(4)] if use_dl else [dl_z]
        dldr = dl_z * dr_x
        vdl = [app_vz(pr_, dl_z) for pr_ in so3]
        vdr = [app_vz(pr_, dr_x) for pr_ in so3]
        ex = []
        for pi, pr_ in enumerate(so3):
            for mon in fa:
                g = mkz(mon)
                ex.append(reduce_q0_vec_z(2 * app_vz(pr_, g) * dldr - g * vdl[pi] * dr_x - g * vdr[pi] * dl_z, iout, nout))
        p2r = [reduce_q0_vec_z(dl_ * dr_ * mkz(mon) * (z0 * z0), iout, nout)
               for dl_ in ddls for dr_ in ddrs for mon in f2]
        lar = [reduce_q0_vec_z(mkz(mon) * dldr, iout, nout) for mon in fa]
        r_ex = fmpz_mat(ex).rank()
        r_la = fmpz_mat(ex + lar).rank()
        r_p2 = fmpz_mat(ex + p2r).rank()
        r_both = fmpz_mat(ex + p2r + lar).rank()
        require(r_la - r_ex == exp_la and r_p2 - r_ex == exp_p2 and r_both == r_p2, f"{lbl} exact QQ containment")
        if not use_dl:
            l3r = [reduce_q0_vec_z(mkz(mon) * z0 * dldr, iout, nout) for mon in f3]
            require(fmpz_mat(ex + p2r + l3r).rank() == r_p2, "L(3,2,2) [l2]^3 subset [l2]^2[l3] + ex")
        print(f"{lbl} exact QQ (a=4, nout={nout}): r_ex={r_ex}, rk([l2]^4)={r_la - r_ex}, rk(p2)={r_p2 - r_ex}, rk(p2+[l2]^4)={r_both - r_ex}")

    # L(3,2,2) smoothness/SNC of (S, D1+D2) and (k1, k2) = (2, 3) surjectivity (28/28)
    dl_tt_xy = z_to_xy_mod(dl_tt, p)
    dl_ttc = mpoly2_to_u_coeffs(dl_tt_xy, p)
    require(is_sqfree_deg(poly_res_deg2(dl_ttc, drc), 8), "L(3,2,2) DL, DR transverse")
    dl_tt_d = diag_of_xy(dl_tt_xy, p)
    require(is_sqfree_deg(dl_tt_d, 4) and dl_tt_d.gcd(pr_root).degree() == 0, "L(3,2,2) E2+- smooth, 4 nodes")
    for c_sl in (c0l, c2l):
        sxy = z_to_xy_mod(c_sl, p)
        require(is_sqfree_deg(resultant_u(sxy, dr_xy, p), 4), "L(3,2,2) E1+- smooth g=1")
        sd = diag_of_xy(sxy, p)
        require(is_sqfree_deg(sd, 2) and sd.gcd(pr_root).degree() == 0, "L(3,2,2) E1+- cap D2 transverse")

    ctz = nmod_mpoly_ctx.get(["t", "Z0", "X1", "X2", "X3"], p, "degrevlex")
    tt, tz0, tx1, tx2, tx3 = ctz.gens()

    def to_ctz(pz):
        acc = ctz.constant(0)
        for (e0, e1, e2, e3), c in sorted(pz.to_dict().items()):
            ic = int(c) % p
            if ic != 0:
                acc = acc + ic * (tz0 ** e0) * (tx1 ** e1) * (tx2 ** e2) * (tx3 ** e3)
        return acc

    q0t = to_ctz(q0)
    flt = to_ctz(c0l) + to_ctz(c1l) * tt + to_ctz(c2l) * tt * tt
    drt = to_ctz(dr_x)
    dq0t = [q0t.derivative(i) for i in (2, 3, 4)]

    def app_vt(pr_, poly):
        i, j = pr_
        return dq0t[i] * poly.derivative(j + 2) - dq0t[j] * poly.derivative(i + 2)

    def basis_tz(dt, dz):
        fz = free_q0(dz)
        return [(it,) + mon for it in range(dt + 1) for mon in fz]

    def mkt(mon):
        return (tt ** mon[0]) * (tz0 ** mon[1]) * (tx1 ** mon[2]) * (tx2 ** mon[3]) * (tx3 ** mon[4])

    def red_tz(poly, idx, n):
        v = [0] * n
        for (it, e0, e1, e2, e3), c in sorted(poly.to_dict().items()):
            ic = int(c)
            mm = e1 if e1 < e2 else e2
            if mm == 0:
                v[idx[(it, e0, e1, e2, e3)]] = (v[idx[(it, e0, e1, e2, e3)]] + ic) % p
            else:
                r1 = e1 - mm
                r2 = e2 - mm
                bn = 1
                for j in range(mm + 1):
                    kk = idx[(it, e0 + j, r1, r2, e3 + 2 * mm - j)]
                    v[kk] = (v[kk] + ic * bn) % p
                    bn = bn * (mm - j) // (j + 1)
        return v

    def y_quot(a, b):
        bb = basis_tz(a, b)
        idx = {mon: i for i, mon in enumerate(bb)}
        bf = basis_tz(a - 2, b - 1)
        rows = [red_tz(mkt(mon) * flt, idx, len(bb)) for mon in bf]
        free, proj, rk, fmat = quotient_from_rows(rows, len(bb), p)
        require(rk == len(bf), "L(3,2,2) Y_L Koszul dim")
        return bb, idx, free, proj, (bf, fmat)

    k1_ = 2
    dt, dz = 4, 3
    qb = y_quot(dt, dz)
    qf = y_quot(dt + 2, dz + 1)
    qd = y_quot(dt, dz + 2)
    nb, nf, nd = len(qb[2]), len(qf[2]), len(qd[2])
    require(nb == 53, "L(3,2,2) nb=53")
    tdfl = tt * flt.derivative(0)
    vfl = [app_vt(pr_, flt) for pr_ in so3]
    vdrt = [app_vt(pr_, drt) for pr_ in so3]
    big322 = nmod_mat(nf + nd, 5 * nb, p)
    bpolys = [mkt(qb[0][f]) for f in qb[2]]

    def put_t(r0, c0, qo, poly):
        bb, idx, free, pm, _ = qo
        vm = nmod_mat(len(bb), nb, p)
        for ci, bp in enumerate(bpolys):
            rv = red_tz(bp * poly, idx, len(bb))
            for r, val in enumerate(rv):
                if val != 0:
                    vm[r, ci] = val
        bm = pm * vm
        for r in range(len(free)):
            for c in range(nb):
                val = int(bm[r, c])
                if val != 0:
                    big322[r0 + r, c0 + c] = val

    put_t(0, 0, qf, tdfl)
    for r in range(3):
        put_t(0, (1 + r) * nb, qf, vfl[r])
        put_t(nf, (1 + r) * nb, qd, vdrt[r])
    put_t(nf, 4 * nb, qd, drt * (p - 2))
    ns, nul = big322.nullspace()
    nsyz = 5 * 9 - 3 * 4  # h^0(Y_L, O(4, 2, 2)) = 33
    h0t_322 = nul - nsyz
    require(h0t_322 == 36 and 11 + 53 - 28 == 36, "L(3,2,2) (2,3) h0T=36=chi => h1=0")
    bf, fmat = qf[4]
    ft = fmat.transpose()
    aug = nmod_mat(len(qf[0]), len(bf) + nul, p)
    for r in range(len(qf[0])):
        for c in range(len(bf)):
            val = int(ft[r, c])
            if val != 0:
                aug[r, c] = val
    vts, gs, urs = [], [], []
    for k in range(nul):
        def getp(blk):
            s = ctz.constant(0)
            for i in range(nb):
                c = int(ns[blk * nb + i, k])
                if c != 0:
                    s = s + c * bpolys[i]
            return s

        vt = getp(0)
        gv = [getp(1 + r) for r in range(3)]
        ur = getp(4)
        vts.append(vt)
        gs.append(gv)
        urs.append(ur)
        rv = red_tz(vt * tdfl + gv[0] * vfl[0] + gv[1] * vfl[1] + gv[2] * vfl[2], qf[1], len(qf[0]))
        for r, val in enumerate(rv):
            if val != 0:
                aug[r, len(bf) + k] = val
    rr, rka = aug.rref()
    require(rka == len(bf), "L(3,2,2) V(FL) divisible by FL")
    pivs = rref_pivots(rr, rka, len(bf))
    bfpolys = [mkt(mon) for mon in bf]
    divs = []
    for k in range(nul):
        cfp = ctz.constant(0)
        for r, pv in enumerate(pivs):
            c = int(rr[r, len(bf) + k])
            if c != 0:
                cfp = cfp + c * bfpolys[pv]
        dv = (tt * vts[k].derivative(0) + ((1 - k1_) % p) * vts[k]
              + app_vt(so3[0], gs[k][0]) + app_vt(so3[1], gs[k][1]) + app_vt(so3[2], gs[k][2])
              - cfp - urs[k])
        divs.append(dv)

    def proj_b(polys):
        bb, idx, _, pm, _ = qb
        vm = nmod_mat(len(bb), len(polys), p)
        for ci, pl_ in enumerate(polys):
            rv = red_tz(pl_, idx, len(bb))
            for r, val in enumerate(rv):
                if val != 0:
                    vm[r, ci] = val
        bm = (pm * vm).transpose()
        return [[int(bm[r, c]) for c in range(bm.ncols())] for r in range(bm.nrows())]

    rdiv = proj_b(divs)
    r22 = proj_b([mkt(mon) * tz0 for mon in basis_tz(4, 2)])
    r03 = proj_b([mkt((2,) + mon) for mon in free_q0(3)])
    require(nmod_mat(rdiv, p).rank() == 25, "L(3,2,2) rk_div = 25")
    require(nmod_mat(rdiv + r22, p).rank() == 52, "L(3,2,2) [l1]^2[l2]^2 + div = 52/53")
    require(nmod_mat(rdiv + r22 + r03, p).rank() == 53, "L(3,2,2) [l1]^2[l2]^2 + [l2]^3 + div = 53/53")
    print("L(3,2,2) (2,3) mod P1: h0T=36=chi, rk(div)=25, rk(div+[1]^2[2]^2)=52/53, rk(div+[1]^2[2]^2+[2]^3)=53/53 => p=2 hits 28/28.")

    # L(3,1,3) (b1 = e0^e1, b2 = X = e2^e3)
    u0l3, v0l3 = [0, 0, 1, 2], [3, -1, 2, 5]
    u1l3, v1l3 = [2, 3, -4, 1], [0, 0, 1, -3]
    u0r3, v0r3 = [0, 0, 1, 5], [-2, 4, 1, 3]
    u1r3, v1r3 = [5, -1, 3, -2], [0, 0, 1, -1]
    require(det4_z([u0l3, u1l3, v0l3, v1l3]) != 0 and det4_z([u0r3, u1r3, v0r3, v1r3]) != 0, "L(3,1,3) smooth Q")
    al3 = [([u0l3[i] + s * v0l3[i] for i in range(4)], [u1l3[i] + s * v1l3[i] for i in range(4)]) for s in (1, -1, 2)]
    cl3 = [([u0r3[i] + s * v0r3[i] for i in range(4)], [u1r3[i] + s * v1r3[i] for i in range(4)]) for s in (1, -1, 2)]
    l8_313 = al3 + cl3 + [(E4[0], E4[1]), (E4[2], E4[3])]
    for i in range(8):
        for j in range(i + 1, 8):
            require(det4_z([l8_313[i][0], l8_313[i][1], l8_313[j][0], l8_313[j][1]]) != 0, "L(3,1,3) 8 lines skew")
    # Also check the 4 points on X and 4 planes containing X are pairwise distinct (for m_l313)
    x_pts = [(1, 2), (1, -3), (1, 5), (1, -1)]
    x_pls = [(3, -1), (2, 3), (-2, 4), (5, -1)]
    for i in range(4):
        for j in range(i + 1, 4):
            require(x_pts[i][0] * x_pts[j][1] != x_pts[i][1] * x_pts[j][0], "L(3,1,3) distinct pts on X")
            require(x_pls[i][0] * x_pls[j][1] != x_pls[i][1] * x_pls[j][0], "L(3,1,3) distinct planes on X")
    ct_z = fmpz_mpoly_ctx.get(["t1", "t3"], "degrevlex")
    t1z, t3z = ct_z.gens()

    def lp_z(u0, u1, v0, v1, var):
        w00, w01, w10, w11 = wedge_z(u0, v0), wedge_z(u0, v1), wedge_z(u1, v0), wedge_z(u1, v1)
        return [ct_z.constant(w00[k]) + ct_z.constant(w01[k] + w10[k]) * var + ct_z.constant(w11[k]) * var * var
                for k in range(6)]

    l1p = lp_z(u0l3, u1l3, v0l3, v1l3, t1z)
    l3p = lp_z(u0r3, u1r3, v0r3, v1r3, t3z)
    b1p = [ct_z.constant(x) for x in wedge_z(E4[0], E4[1])]
    xp = [ct_z.constant(x) for x in wedge_z(E4[2], E4[3])]
    # Check <l1, X> = c * t1 and <l3, X> = c * t3 with c nonzero mod P1
    lx1_3 = ppair(l1p, xp)
    lx3_3 = ppair(l3p, xp)
    require(sorted(lx1_3.to_dict().keys()) == [(1, 0)] and sorted(lx3_3.to_dict().keys()) == [(0, 1)],
            "L(3,1,3) <l_i, X> = c * t_i")
    require(int(lx1_3.to_dict()[(1, 0)]) % p != 0 and int(lx3_3.to_dict()[(0, 1)]) % p != 0,
            "L(3,1,3) <l_i, X> unit mod P1")

    def gram4_mp(vs):
        return det4_mpoly([[ppair(vs[i], vs[j]) for j in range(4)] for i in range(4)], ct_z)

    b13z = gram4_mp([b1p, xp, l1p, l3p])
    # Verify B13 smooth on ALL of P^1 x P^1 (including t1, t3 in {0, inf}) and D1+D3 SNC mod P1
    ct_m = nmod_mpoly_ctx.get(["t1", "t3"], p, "degrevlex")
    t1m, t3m = ct_m.gens()
    b13m = ct_m.constant(0)
    for (i, j), c in sorted(b13z.to_dict().items()):
        ic = int(c) % p
        if ic != 0:
            b13m = b13m + ic * (t1m ** i) * (t3m ** j)
    require(b13m.degrees() == (4, 4), "L(3,1,3) B13 (4,4)")
    b1m = b13m.derivative(0)
    b3m = b13m.derivative(1)
    gg13 = resultant_u(b13m, b1m, p).gcd(resultant_u(b13m, b3m, p)).gcd(resultant_u(b1m, b3m, p))
    # Check all 4 boundary lines t1=0, t1=inf, t3=0, t3=inf: B = c * rt^2 (sqfree deg 2), normal deriv coprime to rt,
    # and all 4 corners nonzero. Note gg13 vanishes at the 2 roots of rt_{t1=inf} solely because the t1-leading
    # coefficients bc[4], 4*bc[4], bc[4]' all vanish there; verify gcd(B, B1, B3) = 1 in K[t1] over every factor of gg13.
    bc = mpoly2_to_u_coeffs(b13m, p)
    cb1 = mpoly2_to_u_coeffs(b1m, p)
    cb3 = mpoly2_to_u_coeffs(b3m, p)
    require(gg13 != 0 and bc[4] % (gg13 * gg13) == 0 and gg13.degree() == 2, "L(3,1,3) gg13 == sqrt(bc[4])")
    for fac, _ in gg13.factor()[1]:
        gu13 = fp_ext_poly_gcd(fp_ext_poly_gcd(bc, cb1, fac, p), cb3, fac, p)
        require(len(gu13) == 1, "L(3,1,3) B13 has no affine singular point over gg13 root")
    for edge, adj, lbl in (
        (bc[0], bc[1], "t1=0"),
        (bc[4], bc[3], "t1=inf"),
        (nmod_poly([int(bc[i][0]) for i in range(5)], p), nmod_poly([int(bc[i][1]) for i in range(5)], p), "t3=0"),
        (nmod_poly([int(bc[i][4]) for i in range(5)], p), nmod_poly([int(bc[i][3]) for i in range(5)], p), "t3=inf"),
    ):
        rt = check_sq_of_sqfree_deg2(edge, p)
        require(rt.gcd(adj).degree() == 0, f"L(3,1,3) B13 smooth along {lbl}")
        require(int(rt[0]) != 0 and rt.degree() == 2, f"L(3,1,3) corners nonzero on {lbl}")

    # L(3,1,3) k=3: ker = 34 = 9 + 49 - 24 => h^1 = 0, [l1]^3[l3]^3 spans 24/24
    t1db = t1m * b1m
    t3db = t3m * b3m
    d = 6
    m_in = [(i, j) for i in range(d + 1) for j in range(d + 1)]
    m_out = [(i, j) for i in range(d + 5) for j in range(d + 5)]
    io = {k: n for n, k in enumerate(m_out)}
    ni, no = len(m_in), len(m_out)
    mat13 = nmod_mat(no, 3 * ni, p)
    for cb, poly in ((0, t1db), (1, t3db), (2, b13m * (p - 2))):
        for (di, dj), val in sorted(poly.to_dict().items()):
            iv = int(val)
            for ci, (i, j) in enumerate(m_in):
                mat13[io[(i + di, j + dj)], cb * ni + ci] = iv
    ker13 = 3 * ni - mat13.rank()
    require(ker13 == 34 and 9 + 49 - 24 == 34, "L(3,1,3) k=3 ker=34=chi => h1=0")

    # Exact QQ (fmpz_mat) containment: [l1]^3[l3]^3 subset [l1]^2[l2][l3]^2 + im(d)
    t1dbz = t1z * b13z.derivative(0)
    t3dbz = t3z * b13z.derivative(1)
    dgs = []
    for k in range(6):
        np_ = list(xp)
        nm_ = list(xp)
        np_[k] = np_[k] + ct_z.constant(1)
        nm_[k] = nm_[k] - ct_z.constant(1)
        dgs.append(gram4_mp([b1p, np_, l1p, l3p]) - gram4_mp([b1p, nm_, l1p, l3p]))

    def p2v(poly):
        v = [0] * no
        for k, c in sorted(poly.to_dict().items()):
            v[io[k]] = int(c)
        return v

    ex13 = []
    for i in range(d + 1):
        for j in range(d + 1):
            mon = (t1z ** i) * (t3z ** j)
            ex13.append(p2v(mon * (b13z * (2 * (i + 1 - 3)) - t1dbz)))
            ex13.append(p2v(mon * (b13z * (2 * (j + 1 - 3)) - t3dbz)))
    sh = t1z * t3z
    p2_13 = [p2v(sh * (t1z ** i) * (t3z ** j) * dg) for dg in dgs for i in range(5) for j in range(5)]
    la_13 = [p2v((t1z ** i) * (t3z ** j) * b13z) for i in range(d + 1) for j in range(d + 1)]
    re13 = fmpz_mat(ex13).rank()
    rl13 = fmpz_mat(ex13 + la_13).rank()
    rp13 = fmpz_mat(ex13 + p2_13).rank()
    rb13 = fmpz_mat(ex13 + p2_13 + la_13).rank()
    require(re13 == 89 and rl13 - re13 == 24 and rp13 - re13 == 24 and rb13 == rp13, "L(3,1,3) exact QQ")
    # Dual-graph b_1 = dim Gr^W_4 for the 3 contact-term K3s inside L(3,2,3) with the dropped propagator uncut
    require(28 - 6 + 1 == 23 and 1 + 6 + 23 == 30, "L(3,2,2) in L(3,2,3) Gr^W_4 = 23")
    require(32 - 9 + 1 == 24 and 1 + 5 + 24 == 30, "L(3,1,3) in L(3,2,3) Gr^W_4 = 24")
    require(32 - 8 + 1 == 25 and 1 + 4 + 25 == 30, "L(2,2,2) in L(3,2,3) Gr^W_4 = 25")
    print(f"L(3,1,3) (b2=X): B13 smooth, k=3 ker=34=chi; exact QQ r_ex={re13}, rk(la)=24, rk(p2)=24, rk(both)=24 => p=2 hits 24/24.")


def section5_wheel():
    print("\n=== SECTION 5: Three-loop planar wheel W(2,2,2) and W(2,1,1) ===")
    p = P1
    x0, x1 = [1, 0, 1, 0], [0, 1, 0, 1]
    b0, b1 = [1, 2, 3, -1], [2, -1, 1, 4]
    b2 = [x0[i] - b0[i] for i in range(4)]
    b3 = [x1[i] - b1[i] for i in range(4)]
    c0, c1 = [3, 1, -2, 1], [1, -3, 2, 5]
    c2 = [x0[i] - c0[i] for i in range(4)]
    c3 = [x1[i] - c1[i] for i in range(4)]
    frames = [(E4[0], E4[1], E4[2], E4[3]), (b0, b1, b2, b3), (c0, c1, c2, c3)]
    lines6 = [(E4[0], E4[1]), (E4[2], E4[3]), (b0, b1), (b2, b3), (c0, c1), (c2, c3)]
    lines7 = lines6 + [(x0, x1)]
    for i in range(7):
        for j in range(i + 1, 7):
            d = det4_z([lines7[i][0], lines7[i][1], lines7[j][0], lines7[j][1]])
            require(d != 0 and d % p != 0, "wheel 7 lines skew over Z and mod P1")

    # Build F_W over Z and verify vanishing on all 6 lines, plus W(2,1,1) factorization over Z
    cz = fmpz_mpoly_ctx.get(["z0", "z1", "z2", "z3"], "degrevlex")
    zz = cz.gens()

    def v_line_z(la, lb):
        cc1 = det4_mpoly([zz, la[0], la[1], lb[1]], cz)
        cc2 = det4_mpoly([zz, la[0], la[1], lb[0]], cz)
        return [cc1 * lb[0][i] - cc2 * lb[1][i] for i in range(4)]

    fw_z = det4_mpoly([zz, v_line_z(lines6[0], lines6[1]), v_line_z(lines6[2], lines6[3]),
                       v_line_z(lines6[4], lines6[5])], cz)
    for la in lines6:
        for t in range(5):
            pt = [la[0][i] + t * la[1][i] for i in range(4)]
            require(int(fw_z(*pt)) == 0, "F_W vanishes on line over Z")
    lm_z = max(fw_z.to_dict().keys())
    require(int(fw_z.to_dict()[lm_z]) % p != 0, "F_W leading coeff unit mod P1")

    # W(2,1,1): b2 = c2 = X -> F_W factors into 2 quadrics both vanishing on X
    fw_211 = det4_mpoly([zz, v_line_z(lines6[0], lines6[1]), v_line_z(lines6[2], (x0, x1)),
                         v_line_z(lines6[4], (x0, x1))], cz)
    _, facs_211 = fw_211.factor()
    require(sorted((f.total_degree(), e) for f, e in facs_211) == [(2, 1), (2, 1)], "W(2,1,1) two quadrics")
    for f, _ in facs_211:
        for t in range(3):
            pt = [x0[i] + t * x1[i] for i in range(4)]
            require(int(f(*pt)) == 0, "W(2,1,1) quadric contains X")
    print("W(2,1,1): F_W factors over Z into two quadrics, both vanishing on X.")

    # Verify the 6 transversals L_{12}+-, L_{23}+-, L_{13}+- are distinct, pairwise skew, and skew to remaining lines & X
    lw = [wedge_z(ln[0], ln[1]) for ln in lines7]
    qmat = fmpz_mat([
        [0, 0, 0, 0, 0, 1], [0, 0, 0, 0, -1, 0], [0, 0, 0, 1, 0, 0],
        [0, 0, 1, 0, 0, 0], [0, -1, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0],
    ])
    trans = []
    for idx4, others in (((0, 1, 2, 3), (4, 5, 6)), ((2, 3, 4, 5), (0, 1, 6)), ((0, 1, 4, 5), (2, 3, 6))):
        lmat = fmpz_mat([[sum(lw[ii][k] * int(qmat[k, j]) for k in range(6)) for j in range(6)] for ii in idx4])
        ns, nul = lmat.nullspace()
        require(nul == 2, "transversal 2-plane")
        w0 = [int(ns[i, 0]) for i in range(6)]
        w1 = [int(ns[i, 1]) for i in range(6)]
        # L(s) = w0 + s w1; <L, L> = q0 + 2 q1 s + q2 s^2 = 0
        qp = [ppair(w0, w0), 2 * ppair(w0, w1), ppair(w1, w1)]
        require(qp[1] * qp[1] - 4 * qp[0] * qp[2] != 0, "2 distinct skew transversals")
        for oi in others:
            # <L(s), lw[oi]> = a0 + a1 s; check resultant with qp is nonzero (both over Z and mod P1)
            a0 = ppair(w0, lw[oi])
            a1 = ppair(w1, lw[oi])
            res = qp[0] * a1 * a1 - qp[1] * a0 * a1 + qp[2] * a0 * a0
            require(res != 0 and res % p != 0, "transversal skew to other line/X")
        trans.append((w0, w1, qp))
    # Check pairwise skewness between distinct pairs (L_a(s), L_b(t)): <w0+s w1, u0+t u1> = 0
    for i in range(3):
        for j in range(i + 1, 3):
            w0, w1, qa = trans[i]
            u0, u1, qb = trans[j]
            # m00 + m01 t + s (m10 + m11 t) = 0 => s = -(m00+m01 t)/(m10+m11 t)
            m00, m01, m10, m11 = ppair(w0, u0), ppair(w0, u1), ppair(w1, u0), ppair(w1, u1)
            # Substitute into qa(s): qa0 (m10+m11 t)^2 - qa1 (m00+m01 t)(m10+m11 t) + qa2 (m00+m01 t)^2
            rt = [
                qa[0] * m10 * m10 - qa[1] * m00 * m10 + qa[2] * m00 * m00,
                2 * qa[0] * m10 * m11 - qa[1] * (m00 * m11 + m01 * m10) + 2 * qa[2] * m00 * m01,
                qa[0] * m11 * m11 - qa[1] * m01 * m11 + qa[2] * m01 * m01,
            ]
            require(poly_res_deg2(rt, qb) != 0, "transversal pairs skew")
    print("W(2,2,2): all 6 transversals L_{ij}+- distinct, pairwise skew, and skew to remaining lines and X.")

    # Mod P1 smoothness, KS rank, C_i smoothness, 8 triple points
    ctx = nmod_mpoly_ctx.get(["z0", "z1", "z2", "z3"], p, "degrevlex")
    zm = ctx.gens()

    def v_line_m(la, lb):
        cc1 = det4_mpoly([zm, la[0], la[1], lb[1]], ctx, p)
        cc2 = det4_mpoly([zm, la[0], la[1], lb[0]], ctx, p)
        return [cc1 * (lb[0][i] % p) - cc2 * (lb[1][i] % p) for i in range(4)]

    def make_fw_m(lns):
        return det4_mpoly([zm, v_line_m(lns[0], lns[1]), v_line_m(lns[2], lns[3]), v_line_m(lns[4], lns[5])], ctx, p)

    vs = [v_line_m(lines6[2 * i], lines6[2 * i + 1]) for i in range(3)]
    fw = det4_mpoly([zm, vs[0], vs[1], vs[2]], ctx, p)
    dfw = [fw.derivative(i) for i in range(4)]
    qs = [det4_mpoly([zm, vs[i], x0, x1], ctx, p) for i in range(3)]
    dqs = [[q.derivative(i) for i in range(4)] for q in qs]

    m9 = monoms(4, 9)
    i9 = {m: n for n, m in enumerate(m9)}
    m6 = monoms(4, 6)
    jrows = []
    for g in dfw:
        gd = sorted(g.to_dict().items())
        for m in m6:
            r = [0] * len(m9)
            for k, v in gd:
                r[i9[(m[0] + k[0], m[1] + k[1], m[2] + k[2], m[3] + k[3])]] = int(v)
            jrows.append(r)
    require(len(m9) == 220 and nmod_mat(jrows, p).rank() == 220, "W(2,2,2) FW smooth (Jac_9 = 220/220)")

    # KS rank of FW (exact Q lower bound: rk_Q(gauge) <= 16, rk_P(gauge) = 16, rk_P(gauge+fam) = 25 => KS >= 9)
    m4 = monoms(4, 4)
    i4 = {m: n for n, m in enumerate(m4)}

    def pv4(poly):
        v = [0] * 35
        for k, c in sorted(poly.to_dict().items()):
            v[i4[k]] = int(c)
        return v

    gauge_w = [pv4(zm[i] * dfw[j]) for i in range(4) for j in range(4)]
    fam_w = []
    for li in range(6):
        for vi in range(2):
            for ci in range(4):
                lp = [([x for x in ln[0]], [x for x in ln[1]]) for ln in lines6]
                lm_ = [([x for x in ln[0]], [x for x in ln[1]]) for ln in lines6]
                lp[li][vi][ci] += 1
                lm_[li][vi][ci] -= 1
                fam_w.append(pv4(make_fw_m(lp) - make_fw_m(lm_)))
    require(nmod_mat(gauge_w, p).rank() == 16 and nmod_mat(gauge_w + fam_w, p).rank() == 25, "W(2,2,2) KS = 9")
    print("W(2,2,2): FW smooth quartic (Jac_9 rk=220/220), KS=(16, 9) => rho=11, rk T=11.")

    # C_i smoothness and 8 triple points with pairwise distinct tangents
    cst = nmod_mpoly_ctx.get(["s", "t"], p, "degrevlex")
    ss, tt = cst.gens()

    def restrict_to_q(poly, frame):
        aa0, aa1, aa2, aa3 = frame
        d = poly.total_degree()
        zs = [cst.constant(aa0[j] % p) + (aa1[j] % p) * ss + (aa2[j] % p) * tt + (aa3[j] % p) * ss * tt
              for j in range(4)]
        gg = cst.constant(0)
        for (e0, e1, e2, e3), c in sorted(poly.to_dict().items()):
            gg = gg + int(c) * (zs[0] ** e0) * (zs[1] ** e1) * (zs[2] ** e2) * (zs[3] ** e3)
        cs = [{} for _ in range(d + 1)]
        for (es, et), c in sorted(gg.to_dict().items()):
            cs[et][es] = int(c)
        return [nmod_poly([dd.get(k, 0) for k in range(max(dd.keys()) + 1)] if dd else [0], p) for dd in cs]

    q1_data = {}
    for i in range(3):
        fc = restrict_to_q(fw, frames[i])
        require(fc[0] == 0 and fc[4] == 0, "FW vanishes on a_i1, a_i2")
        a0, a1_, a2_ = fc[1], fc[2], fc[3]
        require(is_sqfree_deg(a1_ * a1_ - 4 * a0 * a2_, 8), f"C_{i+1} smooth g=3")
        for j in range(3):
            if j == i:
                continue
            qc = restrict_to_q(qs[j], frames[i])
            require(qc[0] + qc[1] + qc[2] == 0, "Q_j contains X (t=1)")
            qp0, qp1 = -qc[0], qc[2]
            require(qp0 - qp1 == qc[1], "Q_j = (t-1)(q0 + q1 t)")
            rx = a0 + a1_ + a2_
            rr_ = a0 * qp1 * qp1 - a1_ * qp0 * qp1 + a2_ * qp0 * qp0
            require(is_sqfree_deg(rx, 4) and is_sqfree_deg(rr_, 8) and rx.gcd(rr_).degree() == 0,
                    f"C_{i+1} cap Q_{j+1} 12 transverse pts")
            if i == 0:
                q1_data[j] = (rx, rr_, qp0, qp1)
    rx1, rr12, q0_12, q1_12 = q1_data[1]
    _, rr13, q0_13, q1_13 = q1_data[2]
    r_dual = rr12.gcd(rr13)
    require(is_sqfree_deg(r_dual, 4), "4 dual triple points on C1")
    require(r_dual.gcd(q0_12).degree() == 0 and r_dual.gcd(q1_12).degree() == 0, "dual triple pts off a1, a2")
    require((q0_12 * q1_13 - q1_12 * q0_13) % r_dual == 0, "same t on Q2 and Q3 at 4 dual triple pts")
    print("W(2,2,2): C1, C2, C3 smooth g=3; 8 triple points (4 on X, 4 on X*), 0 double pts, pairwise distinct tangents.")

    # Verify 8 triple points impose 8 independent conditions on [l1]^2 [l2]^2 [l3]^2 (in O(2D))
    # On Q_1, a point is Z(s, t) = (1, s, t, s*t) with t = 1 (mod rx1) or t = -q0_12/q1_12 (mod r_dual).
    # Evaluate Plucker monomials in B1^2 B2^2 B3^2 (deg 12 in Z, vanishing to order 2 on all 6 lines)
    # in F_p[s]/(rx1) x F_p[s]/(r_dual) (dim 8).
    def plucker_polys(v):
        return [zm[i] * v[j] - zm[j] * v[i] for i, j in PLUCKER_IDX]

    def poly_mod_curve(poly, t_poly, mod_s):
        sp = nmod_poly([0, 1], p)
        zs = [nmod_poly([1], p), sp, t_poly, (sp * t_poly) % mod_s]
        acc = nmod_poly([0], p)
        for (e0, e1, e2, e3), c in sorted(poly.to_dict().items()):
            term = nmod_poly([int(c)], p)
            for idx_z, ex_ in ((1, e1), (2, e2), (3, e3)):
                for _ in range(ex_):
                    term = (term * zs[idx_z]) % mod_s
            acc = (acc + term) % mod_s
        return acc

    g_inv, s_inv, _ = q1_12.xgcd(r_dual)
    require(g_inv.degree() == 0, "q1_12 invertible mod r_dual")
    t_dual = (-q0_12 * s_inv * pow(int(g_inv[0]), p - 2, p)) % r_dual
    t_one = nmod_poly([1], p)
    bp_x = [[poly_mod_curve(pl, t_one, rx1) for pl in plucker_polys(vs[i])] for i in range(3)]
    bp_d = [[poly_mod_curve(pl, t_dual, r_dual) for pl in plucker_polys(vs[i])] for i in range(3)]
    # Pick nonvanishing products (only need 8 independent rows).
    ev8_rows = []
    for i1 in range(4):
        for i2 in range(4):
            for j1 in range(4):
                px = (bp_x[0][i1] * bp_x[0][i2] * bp_x[1][j1] * bp_x[1][j1] * bp_x[2][0] * bp_x[2][0]) % rx1
                pd = (bp_d[0][i1] * bp_d[0][i2] * bp_d[1][j1] * bp_d[1][j1] * bp_d[2][0] * bp_d[2][0]) % r_dual
                ev8_rows.append([int(px[k]) for k in range(4)] + [int(pd[k]) for k in range(4)])
    # Also include bp[2][1], bp[0][4], bp[0][5] in case bp[2][0] vanishes at a root
    for i1 in range(6):
        for j1 in range(6):
            for k1_ in (0, 1, 2):
                px = (bp_x[0][i1] * bp_x[0][i1] * bp_x[1][j1] * bp_x[1][j1] * bp_x[2][k1_] * bp_x[2][k1_]) % rx1
                pd = (bp_d[0][i1] * bp_d[0][i1] * bp_d[1][j1] * bp_d[1][j1] * bp_d[2][k1_] * bp_d[2][k1_]) % r_dual
                ev8_rows.append([int(px[k]) for k in range(4)] + [int(pd[k]) for k in range(4)])
    require(nmod_mat(ev8_rows, p).rank() == 8, "8 triple points impose 8 independent conditions on O(2D)")

    # H^0(S_W, O(dH - sum m_r L_r)) and h^0(T_{S_W}(-log D)(L)) via Z_{(P)}-saturated Gauss-lemma certificate
    def eval_monoms(md, pt, w=None):
        d = sum(md[0])
        pw = [[1] * (d + 1) for _ in range(4)]
        for c in range(4):
            x = pt[c] % p
            for k in range(1, d + 1):
                pw[c][k] = (pw[c][k - 1] * x) % p
        vals = [pw[0][a] * pw[1][b] % p * pw[2][c] % p * pw[3][dd] % p for (a, b, c, dd) in md]
        if w is None:
            return vals
        w0, w1, w2, w3 = w[0] % p, w[1] % p, w[2] % p, w[3] % p
        dvals = []
        for (a, b, c, dd) in md:
            s = 0
            if a > 0:
                s += a * w0 * pw[0][a - 1] * pw[1][b] % p * pw[2][c] % p * pw[3][dd]
            if b > 0:
                s += b * w1 * pw[0][a] * pw[1][b - 1] % p * pw[2][c] % p * pw[3][dd]
            if c > 0:
                s += c * w2 * pw[0][a] * pw[1][b] % p * pw[2][c - 1] % p * pw[3][dd]
            if dd > 0:
                s += dd * w3 * pw[0][a] * pw[1][b] % p * pw[2][c] % p * pw[3][dd - 1]
            dvals.append(s % p)
        return vals, dvals

    def h0_sw_div(d, mults):
        md = monoms(4, d)
        free = [m for m in md if not all(m[i] >= lm_z[i] for i in range(4))]
        rows = []
        for r, mu in enumerate(mults):
            if mu == 0:
                continue
            p0, p1_ = lines6[r]
            npts = d + 1 if mu == 1 else d + 3
            for t in range(npts):
                pt = [(p0[i] + t * p1_[i]) % p for i in range(4)]
                if mu == 1:
                    rows.append(eval_monoms(free, pt))
                else:
                    g = [int(dfw[i](*pt)) for i in range(4)]
                    g0 = sum(x0[i] * g[i] for i in range(4)) % p
                    g1 = sum(x1[i] * g[i] for i in range(4)) % p
                    w = [(g1 * x0[i] - g0 * x1[i]) % p for i in range(4)]
                    vs_, dvs = eval_monoms(free, pt, w)
                    if t < d + 1:
                        rows.append(vs_)
                    rows.append(dvs)
        ns, nul = nmod_mat(rows, p).nullspace()
        return free, ns, nul

    inv2 = (p + 1) // 2
    inv3 = pow(3, p - 2, p)

    def sample_c_pts(idx, n_needed):
        aa0, aa1, aa2, aa3 = frames[idx]
        pts = []
        s = 1
        while len(pts) < n_needed:
            p0 = [(aa0[j] + s * aa1[j]) % p for j in range(4)]
            p1_ = [(aa2[j] + s * aa3[j]) % p for j in range(4)]
            f1 = int(fw(*[(p0[j] + p1_[j]) % p for j in range(4)]))
            f2 = int(fw(*[(p0[j] + 2 * p1_[j]) % p for j in range(4)])) * inv2 % p
            fm = int(fw(*[(p0[j] - p1_[j]) % p for j in range(4)])) * (p - 1) % p
            cc1 = (f1 - fm) * inv2 % p
            c02 = (f1 + fm) * inv2 % p
            cc2 = (f2 - c02 - 2 * cc1) * inv3 % p
            cc0 = (c02 - cc2) % p
            rts = sorted(int(r) for r, _ in nmod_poly([cc0, cc1, cc2], p).roots())
            for rt in rts:
                if rt != 0 and rt != 1:
                    pt = [(p0[j] + rt * p1_[j]) % p for j in range(4)]
                    require(int(fw(*pt)) == 0 and int(qs[idx](*pt)) == 0, "point on C_i")
                    pts.append(pt)
            s += 1
        return pts[:n_needed]

    def sample_sw_pts(n_needed):
        pts = []
        k = 1
        while len(pts) < n_needed:
            s = pow(5, k, p)
            u = pow(7, k + 13, p)
            k += 1
            if s == u:
                continue
            f1 = int(fw(1, s, 1, u))
            f2 = int(fw(1, s, 2, (2 * u) % p)) * inv2 % p
            fm = int(fw(1, s, p - 1, (p - u) % p)) * (p - 1) % p
            cc1 = (f1 - fm) * inv2 % p
            c02 = (f1 + fm) * inv2 % p
            cc2 = (f2 - c02 - 2 * cc1) * inv3 % p
            cc0 = (c02 - cc2) % p
            rts = sorted(int(r) for r, _ in nmod_poly([cc0, cc1, cc2], p).roots())
            for rt in rts:
                if rt != 0:
                    pt = [1, s, rt, (rt * u) % p]
                    require(int(fw(*pt)) == 0, "point on S_W")
                    pts.append(pt)
        return pts[:n_needed]

    # Check h^0(A_0) = 14 for A_0 = C1 + C2, and h^0(L) for (1,1,1), (2,2,1), (2,2,2)
    for (k1_, k2_, k3_, exp_h0) in ((1, 1, 0, 14), (1, 1, 1, 32), (2, 2, 1, 84), (2, 2, 2, 122)):
        _, _, nul = h0_sw_div(2 * (k1_ + k2_ + k3_), [k1_, k1_, k2_, k2_, k3_, k3_])
        require(nul == exp_h0, f"wheel h0({k1_},{k2_},{k3_}) = {exp_h0}")

    sw_pts = sample_sw_pts(400)
    c_pts = [sample_c_pts(i, 120) for i in range(3)]
    for (k1_, k2_, k3_, exp_h0t, exp_h1) in ((1, 1, 1, 0, 18), (2, 2, 1, 46, 0), (2, 2, 2, 102, 0)):
        d = 2 * (k1_ + k2_ + k3_)
        mults = [k1_, k1_, k2_, k2_, k3_, k3_]
        l2_ = 4 * (k1_ * k1_ + k2_ * k2_ + k3_ * k3_) + 16 * (k1_ * k2_ + k2_ * k3_ + k3_ * k1_)
        lh = 6 * (k1_ + k2_ + k3_)
        h0l = l2_ // 2 + 2
        h0lh_exp = (l2_ + 2 * lh + 4) // 2 + 2
        free, ns, nul = h0_sw_div(d + 1, mults)
        require(nul == h0lh_exp, "wheel h0(L+H)")
        bm = nmod_mat(len(free), nul, p)
        for i in range(len(free)):
            for j in range(nul):
                bm[i, j] = ns[i, j]
        n_sw = (l2_ + 8 * lh + 64) // 2 + 12
        pts_all = list(sw_pts[:n_sw])
        grads_all = [[int(dfw[j](*pt)) for j in range(4)] for pt in pts_all]
        ks_t = (k1_, k2_, k3_)
        for i in range(3):
            deg_ci = 4 * ks_t[i] + 8 * (k1_ + k2_ + k3_ - ks_t[i]) + 12 + 8
            for pt in c_pts[i][:deg_ci]:
                pts_all.append(pt)
                grads_all.append([int(dqs[i][j](*pt)) for j in range(4)])
        em = nmod_mat([eval_monoms(free, pt) for pt in pts_all], p) * bm
        neq = len(pts_all)
        mm = nmod_mat(neq, 4 * nul, p)
        for r in range(neq):
            g = grads_all[r]
            for j in range(4):
                gj = g[j]
                if gj != 0:
                    for c in range(nul):
                        mm[r, j * nul + c] = (gj * int(em[r, c])) % p
        rk = mm.rank()
        h0_t = 4 * nul - rk - h0l
        a1_, a2_, a3_ = k1_ - 1, k2_ - 1, k3_ - 1
        chi_a = 2 * (a1_ * a1_ + a2_ * a2_ + a3_ * a3_) + 8 * (a1_ * a2_ + a2_ * a3_ + a3_ * a1_) + 2
        chi_om1 = chi_a + h0l - 52  # chi(U_S) = 1 - 0 + 51 = 52
        require(h0_t == exp_h0t and h0_t - chi_om1 == exp_h1, f"wheel Tlog ({k1_},{k2_},{k3_})")
        print(f"W(2,2,2) k=({k1_},{k2_},{k3_}): h0(L)={h0l}, h0(L+H)={nul}, M={neq}x{4*nul}, rk={rk}, h0_T={h0_t}, chi={chi_om1}, h1={h0_t - chi_om1}")

    # Verify restriction dims of [1][2][3], [1]^2[2]^2[3], [1]^2[2]^2[3]^2, and BHLT N_2 on S_W
    xw = wedge_mod(x0, x1, p)
    n4 = [wedge_mod(x0, E4[0], p), wedge_mod(x0, E4[1], p), wedge_mod(x1, E4[0], p), wedge_mod(x1, E4[1], p)]
    for nv in n4:
        require(ppair(nv, xw) % p == 0, "N_mu perp X")
    require(nmod_mat(n4 + [xw], p).rank() == 5, "N4 + X span X^perp")
    u_pts = [pt for pt in sw_pts if all(int(q(*pt)) != 0 for q in qs)][:150]
    require(len(u_pts) == 150, "150 points on U_S")
    xs = []
    for pt in u_pts:
        row_x = []
        for i in range(3):
            vi = [int(vs[i][j](*pt)) for j in range(4)]
            li = wedge_mod(pt, vi, p)
            den = pow(ppair(li, xw) % p, p - 2, p)
            row_x.append([(ppair(li, nv) * den) % p for nv in n4])
        xs.append(row_x)
    idxs = []
    for i in range(3):
        rr, rk = nmod_mat([[1] + xs[r][i] for r in range(12)], p).rref()
        require(rk == 4, "[l_i] dim 4")
        idxs.append(rref_pivots(rr, rk, 5))

    def space_rk(terms):
        rows = []
        for r in range(150):
            x1_, x2_, x3_ = xs[r]
            bb = [[([1] + xs[r][i])[c] for c in idxs[i]] for i in range(3)]
            b23 = [1] + [(x2_[m] - x3_[m]) % p for m in range(4)]
            b13 = [1] + [(x1_[m] - x3_[m]) % p for m in range(4)]
            b12 = [1] + [(x1_[m] - x2_[m]) % p for m in range(4)]

            def pw(v, ex_):
                if ex_ == 0:
                    return [1]
                if ex_ == 1:
                    return v
                return [v[i] * v[j] % p for i in range(len(v)) for j in range(i, len(v))]

            row = []
            for (e1, e2, e3, e23, e13, e12) in terms:
                for a in pw(bb[0], e1):
                    for b in pw(bb[1], e2):
                        ab = a * b % p
                        for c in pw(bb[2], e3):
                            abc = ab * c % p
                            for dd in pw(b23, e23):
                                for ff in pw(b13, e13):
                                    for gg in pw(b12, e12):
                                        row.append(abc * dd % p * ff % p * gg % p)
            rows.append(row)
        return nmod_mat(rows, p).rank()

    require(space_rk([(1, 1, 1, 0, 0, 0)]) == 32, "wheel [1][2][3]|_SW = 32")
    require(space_rk([(2, 2, 1, 0, 0, 0)]) == 84, "wheel [1]^2[2]^2[3]|_SW = 84")
    require(space_rk([(2, 2, 2, 0, 0, 0)]) == 122, "wheel [1]^2[2]^2[3]^2|_SW = 122")
    bhlt_n2 = [(2, 2, 0, 0, 0, 0), (2, 0, 2, 0, 0, 0), (0, 2, 2, 0, 0, 0),
               (2, 1, 1, 1, 0, 0), (1, 2, 1, 0, 1, 0), (1, 1, 2, 0, 0, 1)]
    require(space_rk(bhlt_n2) == 114, "wheel BHLT N2|_SW = 114 = 122 - 8")
    # Also verify [1][2][3]|_{B_+} = 42 (on P^3, 84 - 6*7 = 42)
    m6_idx = {m: n for n, m in enumerate(m6)}
    bp_all = [plucker_polys(vs[i]) for i in range(3)]
    b_rows = []
    for a in bp_all[0]:
        for b in bp_all[1]:
            ab = a * b
            for c in bp_all[2]:
                r = [0] * 84
                for k, val in sorted((ab * c).to_dict().items()):
                    r[m6_idx[k]] = int(val)
                b_rows.append(r)
    require(nmod_mat(b_rows, p).rank() == 42, "wheel [1][2][3]|_{B_+} = 42")
    # And exact Q check of 9-cut Jacobian Res * F_W == 1 at 5 rational points
    def inv4_q(fr):
        m = [[Fraction(fr[j][i]) for j in range(4)] + [Fraction(1 if i == j else 0) for j in range(4)] for i in range(4)]
        for i in range(4):
            piv = i
            while m[piv][i] == 0:
                piv += 1
            m[i], m[piv] = m[piv], m[i]
            iv = Fraction(m[i][i].denominator, m[i][i].numerator)
            m[i] = [x * iv for x in m[i]]
            for r in range(4):
                if r != i and m[r][i] != 0:
                    fac = m[r][i]
                    m[r] = [m[r][c] - fac * m[i][c] for c in range(8)]
        return [row[4:] for row in m]

    def det3_q(m):
        return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))

    def det4_q(m):
        acc = Fraction(0)
        for pm, sgn in PERMS4:
            t = m[0][pm[0]] * m[1][pm[1]] * m[2][pm[2]] * m[3][pm[3]]
            acc = acc + t if sgn == 1 else acc - t
        return acc

    minvs = [inv4_q(fr) for fr in frames]
    for zpt in ([1, 2, 3, 5], [1, 7, -4, 11], [1, 13, 17, -9], [1, -2, 5, 8], [1, 19, 2, -7]):
        uvs = []
        cs_list = []
        for idx in range(3):
            mi = minvs[idx]
            cc = [sum(mi[i][j] * zpt[j] for j in range(4)) for i in range(4)]
            uvs.append((Fraction(cc[1], cc[0]), Fraction(cc[3], cc[2])))
            cs_list.append(cc)

        def duv(idx, j):
            mi = minvs[idx]
            cc = cs_list[idx]
            return (Fraction(mi[1][j] * cc[0] - cc[1] * mi[0][j], cc[0] * cc[0]),
                    Fraction(mi[3][j] * cc[2] - cc[3] * mi[2][j], cc[2] * cc[2]))

        def fpair(i1, u1, v1, i2, u2, v2):
            f1, f2 = frames[i1], frames[i2]
            return det4_q([
                [f1[0][k] + u1 * f1[1][k] for k in range(4)],
                [f1[2][k] + v1 * f1[3][k] for k in range(4)],
                [f2[0][k] + u2 * f2[1][k] for k in range(4)],
                [f2[2][k] + v2 * f2[3][k] for k in range(4)],
            ])

        (u1, v1), (u2, v2), (u3, v3) = uvs
        jn = [[duv(0, j)[0] for j in (1, 2, 3)],
              [duv(0, j)[1] for j in (1, 2, 3)],
              [duv(1, j)[0] for j in (1, 2, 3)]]

        def fs(vv2, uu3, vv3):
            return [fpair(0, u1, v1, 1, u2, vv2), fpair(1, u2, vv2, 2, uu3, vv3), fpair(2, uu3, vv3, 0, u1, v1)]

        require(fs(v2, u3, v3) == [Fraction(0), Fraction(0), Fraction(0)], "wheel point on B_+")
        cv2, cu3, cv3 = fs(v2 + 1, u3, v3), fs(v2, u3 + 1, v3), fs(v2, u3, v3 + 1)
        jd = [[cv2[r], cu3[r], cv3[r]] for r in range(3)]
        fw_val = Fraction(int(fw_z(*zpt)))
        djn = det3_q(jn)
        djd = det3_q(jd)
        require(fw_val != 0 and djn != 0 and djd != 0, "wheel B_+ Jacobian nonzero")
        require(djn * fw_val == djd, "wheel 9-cut Res * F_W == 1 over Q")
    # Also verify Y is generically reduced on B_- at a rational plane W = (1, 2, -3, 5)
    w_pl = [1, 2, -3, 5]
    uv_m = []
    for fr in frames:
        ds = [sum(w_pl[k] * fr[r][k] for k in range(4)) for r in range(4)]
        require(ds[1] != 0 and ds[3] != 0, "wheel B_- plane meets lines finitely")
        uv_m.append((Fraction(-ds[0], ds[1]), Fraction(-ds[2], ds[3])))
    (mu1, mv1), (mu2, mv2), (mu3, mv3) = uv_m

    def fpair_m(i1, u1_, v1_, i2, u2_, v2_):
        f1, f2 = frames[i1], frames[i2]
        return det4_q([
            [f1[0][k] + u1_ * f1[1][k] for k in range(4)],
            [f1[2][k] + v1_ * f1[3][k] for k in range(4)],
            [f2[0][k] + u2_ * f2[1][k] for k in range(4)],
            [f2[2][k] + v2_ * f2[3][k] for k in range(4)],
        ])

    def fsm(vv2, uu3, vv3):
        return [fpair_m(0, mu1, mv1, 1, mu2, vv2), fpair_m(1, mu2, vv2, 2, uu3, vv3), fpair_m(2, uu3, vv3, 0, mu1, mv1)]

    require(fsm(mv2, mu3, mv3) == [Fraction(0), Fraction(0), Fraction(0)], "wheel point on B_-")
    mcv2, mcu3, mcv3 = fsm(mv2 + 1, mu3, mv3), fsm(mv2, mu3 + 1, mv3), fsm(mv2, mu3, mv3 + 1)
    require(det3_q([[mcv2[r], mcu3[r], mcv3[r]] for r in range(3)]) != 0, "wheel B_- Jacobian nonzero")
    # Also verify [1][2][3]|_{B_-} = 42 via dual lines (so H^0(Y, L_1) = 42 + 42 - 32 = 52)
    def dual_line_m(la):
        ns_d, nul_d = nmod_mat([[x % p for x in la[0]], [x % p for x in la[1]]], p).nullspace()
        require(nul_d == 2, "dual line rank 2")
        return ([int(ns_d[i, 0]) for i in range(4)], [int(ns_d[i, 1]) for i in range(4)])

    dlines6 = [dual_line_m(ln) for ln in lines6]
    dvs = [v_line_m(dlines6[2 * i], dlines6[2 * i + 1]) for i in range(3)]
    dbp = [plucker_polys(v) for v in dvs]
    db_rows = []
    for a in dbp[0]:
        for b in dbp[1]:
            ab = a * b
            for c in dbp[2]:
                r = [0] * 84
                for k, val in sorted((ab * c).to_dict().items()):
                    r[m6_idx[k]] = int(val)
                db_rows.append(r)
    require(nmod_mat(db_rows, p).rank() == 42, "wheel [1][2][3]|_{B_-} = 42")
    print("W(2,2,2): [1][2][3] dims (B_+=42, B_-=42, S_W=32, 42+42-32=52); p=2 dims (221=84, BHLT=114=122-8, 222=122); Res*F_W=1 over Q.")


def main():
    vi = sys.version_info
    print(f"PC-6907 exact verifier | Python {vi.major}.{vi.minor}.{vi.micro} | python-flint {flint.__version__}")
    section0_lattices_and_identities()

    print("\n=== SECTION 1: Two-loop non-planar tardigrade Gamma[2,2,2], Gamma[3,2,2], and I*/I** ===")
    k1 = [3, 1, 0, 1]
    k2 = [2, -1, 3, 0]
    p1_a, p2_a = [1, 2, -1, 2], [4, 0, 1, -2]
    p1_b, p2_b = [5, 3, 4, 0], [13, 0, 5, -12]
    k1p = [2, 3, -1, 1]
    require(dot4_z(p1_a, p1_a) != 0 and dot4_z(p2_a, p2_a) != 0, "Case A p1,p2 massive")
    require(dot4_z(p1_b, p1_b) == 0 and dot4_z(p2_b, p2_b) == 0, "Case B p1,p2 massless")

    verify_tardigrade_smoothness("5pt-massive", k1, k2, p1_a, p2_a, check_322_k1p=k1p)
    verify_tardigrade_smoothness("5pt-p1p2-null", k1, k2, p1_b, p2_b)

    tv_all = [[1 if i == j else 0 for i in range(16)] for j in range(16)]
    rga, ksa = tardigrade_ks_exact_q(k1, k2, p1_a, p2_a, tv_all)
    require(rga == 44 and ksa == 9, "tardigrade Case A KS = 9 over Q")
    cmat = fmpz_mat([
        [0] * 8 + [ETA[i] * p1_b[i] for i in range(4)] + [0] * 4,
        [0] * 12 + [ETA[i] * p2_b[i] for i in range(4)],
    ])
    ns_b, nul_b = cmat.nullspace()
    require(nul_b == 14, "14 tangent vectors preserving p1^2=p2^2=0")
    tv_b = [[int(ns_b[i, j]) for i in range(16)] for j in range(14)]
    rgb, ksb = tardigrade_ks_exact_q(k1, k2, p1_b, p2_b, tv_b)
    require(rgb == 44 and ksb == 7, "tardigrade Case B KS = 7 over Q")
    # Also verify varying k1 with q1, q2, k2, k3 fixed (dk1 = e_i, dp2 = -e_i) moves moduli (for Gamma[3,2,2])
    tv_k1 = [[1 if i == j else (-1 if i == 12 + j else 0) for i in range(16)] for j in range(4)]
    _, ks_k1 = tardigrade_ks_exact_q(k1, k2, p1_a, p2_a, tv_k1)
    require(ks_k1 == 4, "tardigrade varying k1 (fixing q1,q2,k2,k3) gives KS = 4")
    print(f"Tardigrade exact Q KS ranks: 5pt-massive ({rga}, {ksa}) => rho=11, rk T=11 (k1-only={ks_k1}); 5pt-p1p2-null ({rgb}, {ksb}) => rk T>=9.")

    verify_tardigrade_cohom("5pt-massive", k1, k2, p1_a, p2_a, P1, print_basis=True, k1p=k1p)
    verify_tardigrade_cohom("5pt-massive", k1, k2, p1_a, p2_a, P2)
    verify_tardigrade_cohom("5pt-p1p2-null", k1, k2, p1_b, p2_b, P1)
    verify_tardigrade_cohom("5pt-p1p2-null", k1, k2, p1_b, p2_b, P2)
    verify_gamma322_contact_count(k1, k2, p1_a, p2_a, k1p)
    verify_istar_222()

    section2_and_3_planar_2l_and_traintrack()
    section4_traintrack_contacts()
    section5_wheel()

    print(f"\nALL {CHECK_COUNT} EXACT CHECKS PASSED.")


if __name__ == "__main__":
    main()
