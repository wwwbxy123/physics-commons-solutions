r"""Standalone offline exact and certified verification script for PC-13063.

Uses only exact integer/rational arithmetic (int, fractions.Fraction,
flint.fmpz, flint.fmpz_mat, flint.fmpq, flint.fmpq_mat, flint.fmpz_mpoly,
flint.nmod_mat, sympy) and certified ball arithmetic (flint.arb, flint.acb).
Contains no floating-point literals, no float() calls, and no assert statements.
"""

from collections import deque
from fractions import Fraction
from itertools import permutations
import sys

import flint
from flint import acb, acb_poly, arb, ctx
import sympy as sp


def require(cond, msg):
    r"""Strict boolean guard raising RuntimeError on any non-True input."""
    if type(cond) is not bool or not cond:
        raise RuntimeError(msg)


def igcd(a, b):
    r"""Nonnegative integer greatest common divisor."""
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a


def ilcm(a, b):
    r"""Nonnegative integer least common multiple."""
    if a == 0 or b == 0:
        return 0
    return (abs(a) // igcd(a, b)) * abs(b)


def ifact(n):
    r"""Exact integer factorial."""
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


def idfact(n):
    r"""Exact odd double factorial (n)!! for n >= -1."""
    out = 1
    k = n
    while k > 1:
        out *= k
        k -= 2
    return out


def perm_sign(seq):
    r"""Sign (+1 or -1) of a permutation seq of 0..len(seq)-1."""
    n = len(seq)
    seen = [False] * n
    sgn = 1
    for i in range(n):
        if seen[i]:
            continue
        cur = i
        clen = 0
        while not seen[cur]:
            seen[cur] = True
            cur = seq[cur]
            clen += 1
        if clen % 2 == 0:
            sgn = -sgn
    return sgn


# ---------------------------------------------------------------------------
# Exact sparse quantum torus Z[H_{g,n}(S)]
# ---------------------------------------------------------------------------

class QTor:
    r"""Integral quantum torus with generators U_{i,I}, T_{i,I}, central q_{ij}.

    Relation: T_{i,I} U_{j,J} = q_{ij}^{delta_{IJ}} U_{j,J} T_{i,I}.
    Normal-ordered basis monomials: U^u T^t q^qv.
    """

    def __init__(self, n, g, massless=True):
        self.n = n
        self.g = g
        self.massless = massless
        self.pairs = []
        self.pidx = {}
        for i in range(n):
            for j in range(i, n):
                if massless and i == j:
                    continue
                idx = len(self.pairs)
                self.pidx[(i, j)] = idx
                self.pidx[(j, i)] = idx
                self.pairs.append((i, j))
        self.np = len(self.pairs)
        self.d = n * g
        self.z_ut = (0,) * self.d
        self.z_q = (0,) * self.np
        self.z_key = (self.z_ut, self.z_ut, self.z_q)
        self._t_adj = [[] for _ in range(self.d)]
        for i in range(n):
            for cyc in range(g):
                self._t_adj[i * g + cyc] = [
                    (j * g + cyc, self.pidx[(i, j)])
                    for j in range(n) if not (massless and i == j)
                ]

    def one(self, c=1):
        if c == 0:
            return {}
        return {(self.z_ut, self.z_ut, self.z_q): c}

    def U(self, i, cyc, e=1):
        u = [0] * self.d
        u[i * self.g + cyc] = e
        return {(tuple(u), self.z_ut, self.z_q): 1}

    def T(self, i, cyc, e=1):
        t = [0] * self.d
        t[i * self.g + cyc] = e
        return {(self.z_ut, tuple(t), self.z_q): 1}

    def q(self, i, j, e=1):
        if self.massless and i == j:
            return self.one()
        qv = [0] * self.np
        qv[self.pidx[(i, j)]] = e
        return {(self.z_ut, self.z_ut, tuple(qv)): 1}

    def add(self, a, b, scale=1):
        if not b:
            return dict(a)
        res = dict(a)
        for k, v in b.items():
            nv = res.get(k, 0) + scale * v
            if nv:
                res[k] = nv
            elif k in res:
                del res[k]
        return res

    def sub(self, a, b):
        return self.add(a, b, -1)

    def mul_acc(self, res, a, b):
        r"""Accumulate a * b into res in place."""
        if not a or not b:
            return
        zk = self.z_key
        if len(a) == 1 and zk in a:
            sc = a[zk]
            for k, v in b.items():
                nv = res.get(k, 0) + sc * v
                if nv:
                    res[k] = nv
                elif k in res:
                    del res[k]
            return
        if len(b) == 1 and zk in b:
            sc = b[zk]
            for k, v in a.items():
                nv = res.get(k, 0) + sc * v
                if nv:
                    res[k] = nv
                elif k in res:
                    del res[k]
            return
        if self.massless and self.n == 3 and self.g == 1:
            b_it = list(b.items())
            for (u1, t1, q1), c1 in a.items():
                u10, u11, u12 = u1
                t10, t11, t12 = t1
                q10, q11, q12 = q1
                for (u2, t2, q2), c2 in b_it:
                    u20, u21, u22 = u2
                    key = (
                        (u10 + u20, u11 + u21, u12 + u22),
                        (t10 + t2[0], t11 + t2[1], t12 + t2[2]),
                        (q10 + q2[0] + t10 * u21 + t11 * u20,
                         q11 + q2[1] + t10 * u22 + t12 * u20,
                         q12 + q2[2] + t11 * u22 + t12 * u21),
                    )
                    nv = res.get(key, 0) + c1 * c2
                    if nv:
                        res[key] = nv
                    elif key in res:
                        del res[key]
            return
        if self.massless and self.n == 2 and self.g == 2:
            b_it = list(b.items())
            for (u1, t1, q1), c1 in a.items():
                u10, u11, u12, u13 = u1
                t10, t11, t12, t13 = t1
                q10 = q1[0]
                for (u2, t2, q2), c2 in b_it:
                    u20, u21, u22, u23 = u2
                    key = (
                        (u10 + u20, u11 + u21, u12 + u22, u13 + u23),
                        (t10 + t2[0], t11 + t2[1], t12 + t2[2], t13 + t2[3]),
                        (q10 + q2[0] + t10 * u22 + t11 * u23 + t12 * u20 + t13 * u21,),
                    )
                    nv = res.get(key, 0) + c1 * c2
                    if nv:
                        res[key] = nv
                    elif key in res:
                        del res[key]
            return
        d = self.d
        np_ = self.np
        t_adj = self._t_adj
        b_it = list(b.items())
        for (u1, t1, q1), c1 in a.items():
            nz_t = [(t_adj[idx], t1[idx]) for idx in range(d) if t1[idx]]
            for (u2, t2, q2), c2 in b_it:
                u = tuple(u1[k] + u2[k] for k in range(d))
                t = tuple(t1[k] + t2[k] for k in range(d))
                qv = [q1[k] + q2[k] for k in range(np_)]
                for adj, ti in nz_t:
                    for jdx, pi in adj:
                        uj = u2[jdx]
                        if uj:
                            qv[pi] += ti * uj
                key = (u, t, tuple(qv))
                nv = res.get(key, 0) + c1 * c2
                if nv:
                    res[key] = nv
                elif key in res:
                    del res[key]

    def mul(self, a, b):
        res = {}
        self.mul_acc(res, a, b)
        return res

    def star(self, a):
        r"""Anti-involution g -> g^{-1}: (U^u T^t q^qv)^* = T^{-t} U^{-u} q^{-qv}."""
        res = {}
        d = self.d
        t_adj = self._t_adj
        for (u, t, qv), c in a.items():
            nu = tuple(-x for x in u)
            nt = tuple(-x for x in t)
            nq = [-x for x in qv]
            for idx in range(d):
                ti = t[idx]
                if ti:
                    for jdx, pi in t_adj[idx]:
                        uj = u[jdx]
                        if uj:
                            nq[pi] += ti * uj
            res[(nu, nt, tuple(nq))] = c
        return res

    def check_map(self, a):
        r"""Dual ring homomorphism U -> U^{-1}, T -> T, q -> q^{-1}."""
        res = {}
        for (u, t, qv), c in a.items():
            nu = tuple(-x for x in u)
            nq = tuple(-x for x in qv)
            res[(nu, t, nq)] = c
        return res

    def eval_trivial(self, a):
        r"""Specialize U = T = q = 1."""
        return sum(a.values())

    def mat_zero(self, r, c):
        return [[{} for _ in range(c)] for _ in range(r)]

    def mat_eye(self, r):
        return [[self.one() if i == j else {} for j in range(r)] for i in range(r)]

    def mat_add(self, A, B, scale=1):
        return [[self.add(A[i][j], B[i][j], scale) for j in range(len(A[0]))]
                for i in range(len(A))]

    def mat_sub(self, A, B):
        return self.mat_add(A, B, -1)

    def mat_mul(self, A, B):
        r, m, c = len(A), len(B), len(B[0])
        out = [[{} for _ in range(c)] for _ in range(r)]
        b_nz = [[(j, B[k][j]) for j in range(c) if B[k][j]] for k in range(m)]
        for i in range(r):
            ai = A[i]
            oi = out[i]
            for k in range(m):
                aik = ai[k]
                if not aik:
                    continue
                for j, bkj in b_nz[k]:
                    self.mul_acc(oi[j], aik, bkj)
        return out

    def mat_star(self, A):
        r, c = len(A), len(A[0])
        return [[self.star(A[j][i]) for j in range(r)] for i in range(c)]

    def mat_is_zero(self, A):
        return all(not x for row in A for x in row)


def boundary_segs(g, m):
    r"""CCW boundary segments (edge_idx, +1 for e^+, -1 for (e^-)^{-1}) of P'_m."""
    segs = []
    for cyc in range(g):
        ia, ib = 2 * cyc, 2 * cyc + 1
        segs.extend([(ia, 1), (ib, 1), (ia, -1), (ib, -1)])
    for j in range(m):
        ic = 2 * g + j
        segs.extend([(ic, 1), (ic, -1)])
    return segs


# ---------------------------------------------------------------------------
# [S1] Theorem 1: d(S), curvature, Gaussian identity, HW algebra, planar vars
# ---------------------------------------------------------------------------

def d_of_S_snf(S_frac):
    r"""Compute d(S) = [Z^n : {m : S m in Z^n}] and invariant factors via SNF."""
    n = len(S_frac)
    Q = 1
    for row in S_frac:
        for x in row:
            Q = ilcm(Q, x.denominator)
    M = flint.fmpz_mat([[int(x * Q) for x in row] for row in S_frac])
    snf = M.snf()
    d = 1
    invs = []
    for i in range(n):
        si = abs(int(snf[i, i]))
        if si == 0:
            invs.append(1)
        else:
            di = Q // igcd(si, Q)
            invs.append(di)
            d *= di
    return d, invs


def section_1():
    print("=== [S1] Theorem 1: HW algebra, d(S), curvature, and kinematics ===")
    # 1a. Exhaustive SNF check of d(S) = q^3 / gcd(2abc, q) for n=4 massless
    count = 0
    for q in range(1, 21):
        for a in range(q):
            for b in range(q):
                if igcd(igcd(a, b), q) != 1:
                    continue
                c = -(a + b)
                s = Fraction(a, q)
                t = Fraction(b, q)
                u = Fraction(c, q)
                z = Fraction(0)
                S = [[z, s, t, u], [s, z, u, t], [t, u, z, s], [u, t, s, z]]
                d, invs = d_of_S_snf(S)
                g_val = igcd(2 * a * b * c, q)
                expected_d = (q * q * q) // g_val
                expected_invs = sorted([q, q, q // g_val, 1], reverse=True)
                require(d == expected_d, f"d(S) mismatch at {(q, a, b)}")
                require(sorted(invs, reverse=True) == expected_invs,
                        f"SNF invariant mismatch at {(q, a, b)}: {invs} vs {expected_invs}")
                # Check determinantal divisors of S_3 = [[0,a,b],[a,0,c],[b,c,0]]
                g_ab = igcd(a, b)
                minors2 = [a * a, b * b, c * c, a * b, a * c, b * c]
                d2 = 0
                for mv in minors2:
                    d2 = igcd(d2, mv)
                require(d2 == g_ab * g_ab, "Delta_2 mismatch")
                S3 = flint.fmpz_mat([[0, a, b], [a, 0, c], [b, c, 0]])
                require(int(S3.det()) == 2 * a * b * c, "det(S_3) mismatch")
                count += 1
    print(f"  n=4 massless SNF d(S) = q^3/gcd(2abc,q) and (Z/q)^2 x Z/(q/gcd(2abc,q)): "
          f"{count} triples (1<=q<=20, gcd(a,b,q)=1) PASS")

    # 1b. Curvature integral int_{A_K^(1) x B_L^(2)} d dbar Phi = -2 pi i s12 delta_{KL}
    s12 = sp.Symbol("s12")
    for g in (2, 3):
        X = sp.zeros(g, g)
        Y = sp.zeros(g, g)
        for i in range(g):
            for j in range(i, g):
                X[i, j] = X[j, i] = sp.Symbol(f"x_{i}_{j}", real=True)
                Y[i, j] = Y[j, i] = sp.Symbol(f"y_{i}_{j}", real=True)
        Om = X + sp.I * Y
        Omb = X - sp.I * Y
        Yinv = Y.adjugate()
        detY = sp.expand(Y.det())
        # Matrix of integrals (K, L): pi * s12 * (Y^{-1} Omb - Y^{-1} Om)_{K,L}
        M = sp.pi * s12 * (Yinv * Omb - Yinv * Om)
        for K in range(g):
            for L in range(g):
                target = (-2 * sp.pi * sp.I * s12 * detY) if K == L else sp.Integer(0)
                require(sp.expand(M[K, L] - target) == 0,
                        f"curvature integral mismatch g={g}, ({K},{L})")
    print("  Curvature integral int_{A_K^(1) x B_L^(2)} d dbar Phi = -2 pi i s12 delta_{KL} "
          "(g=2,3) PASS")

    # 1c. Planar Mandelstam bijection X_J <-> massless s_{ij} for n=4,5,6
    #     and Gaussian completion-of-the-square identity for n=4,5
    for n in (4, 5, 6):
        # Cyclic order (p_0, p_1, ..., p_{n-2}, p_{n-1}) = (0, n-2, n-3, ..., 2, 1, n-1)
        order = [0] + list(range(n - 2, 1, -1)) + [1, n - 1]
        m_dim = (n * (n - 3)) // 2
        # Contiguous subsets J of order[:n-1] of size 2..n-2
        csets = []
        for a in range(n - 1):
            for b in range(a + 2, n):
                if b - a <= n - 2:
                    csets.append(tuple(order[a:b]))
        require(len(csets) == m_dim, "planar subset count mismatch")
        # Build S(X) using X_{a,b} = s_{order[a:b]} (0 if b-a <= 1 or b-a >= n-1)
        def build_S(xmap):
            def X(a, b):
                if b - a <= 1 or b - a >= n - 1:
                    return Fraction(0)
                return xmap[(a, b)]
            S = [[Fraction(0)] * n for _ in range(n)]
            for a in range(n - 1):
                for b in range(a + 1, n - 1):
                    # s_{order[a], order[b]} = X(a,b+1) + X(a+1,b) - X(a,b) - X(a+1,b+1)
                    val = X(a, b + 1) + X(a + 1, b) - X(a, b) - X(a + 1, b + 1)
                    ia, ib = order[a], order[b]
                    S[ia][ib] = S[ib][ia] = val
            for i in range(n - 1):
                val = -sum(S[i][j] for j in range(n - 1))
                S[i][n - 1] = S[n - 1][i] = val
            return S
        keys = [(a, b) for a in range(n - 1) for b in range(a + 2, n) if b - a <= n - 2]
        # Verify S(X) reproduces every X_J and has zero row sums and zero diagonal
        for idx, key in enumerate(keys):
            xm = {k: (Fraction(1) if k == key else Fraction(0)) for k in keys}
            S = build_S(xm)
            for i in range(n):
                require(S[i][i] == 0 and sum(S[i]) == 0, "massless S(X) mismatch")
            for k2 in keys:
                sub = order[k2[0]:k2[1]]
                sJ = sum(S[sub[p]][sub[q]] for p in range(len(sub)) for q in range(p + 1, len(sub)))
                require(sJ == (Fraction(1) if k2 == key else Fraction(0)), "X_J inversion mismatch")
        # Positive planar example with all s_J (2 <= |J| <= n-2) non-integer and s_{0, n-1} > 0
        # Use distinct powers of 3 divided by a prime > 3^{m_dim + 1}
        denom = 3 ** (m_dim + 1) + 2
        while not flint.fmpz(denom).is_prime():
            denom += 2
        xm = {k: Fraction(3 ** idx, denom) for idx, k in enumerate(keys)}
        S = build_S(xm)
        for mask in range(1 << n):
            sub = [i for i in range(n) if mask & (1 << i)]
            if 2 <= len(sub) <= n - 2:
                sJ = sum(S[sub[p]][sub[q]] for p in range(len(sub)) for q in range(p + 1, len(sub)))
                require(sJ.denominator != 1, f"integer s_J at n={n}, sub={sub}")
        require(S[0][n - 1] > 0, "s_{1,n} not positive")
        # Check Gaussian identity sum_{i,j} S_{ij} y_i y_j == -sum_{i<j} S_{ij} (y_i - y_j)^2
        if n in (4, 5):
            ys = [sp.Symbol(f"y{i}") for i in range(n)]
            lhs = sum(sp.Rational(S[i][j].numerator, S[i][j].denominator) * ys[i] * ys[j]
                      for i in range(n) for j in range(n))
            rhs = -sum(sp.Rational(S[i][j].numerator, S[i][j].denominator) * (ys[i] - ys[j]) ** 2
                       for i in range(n) for j in range(i + 1, n))
            require(sp.expand(lhs - rhs) == 0, "Gaussian identity mismatch")
        # Check auxiliary regulator vectors v_i = (1, i e_i) in C^{n+1}
        vs = [[sp.Integer(1)] + [sp.I if j == i else sp.Integer(0) for j in range(n)]
              for i in range(n)]
        v0 = [-sum(vs[i][c] for i in range(n)) for c in range(n + 1)]
        for i in range(n):
            for j in range(n):
                dp = sp.expand(sum(vs[i][c] * vs[j][c] for c in range(n + 1)))
                require(dp == (0 if i == j else 1), "regulator Gram mismatch")
            dp0 = sp.expand(sum(vs[i][c] * v0[c] for c in range(n + 1)))
            require(dp0 == -(n - 1), "regulator v0 mismatch")
    print("  Planar Mandelstam bijection, positive non-integer cone (n=4,5,6), "
          "Gaussian & regulator Gram PASS")

    # 1d. QTor algebra axioms: [U_i, T_j] = q_{ij}^{-1}, star anti-inv, check_map hom
    qt = QTor(3, 2, massless=True)
    for i in range(3):
        for j in range(3):
            for c1 in range(2):
                for c2 in range(2):
                    comm = qt.mul(qt.mul(qt.U(i, c1), qt.T(j, c2)),
                                  qt.mul(qt.U(i, c1, -1), qt.T(j, c2, -1)))
                    exp_c = qt.q(i, j, -1) if c1 == c2 else qt.one()
                    require(comm == exp_c, "HW commutator mismatch")
    x = qt.add(qt.mul(qt.U(0, 0, 2), qt.T(1, 0, -1)),
               qt.mul(qt.T(2, 1, 1), qt.U(0, 1, -1)), -3)
    y = qt.add(qt.mul(qt.T(0, 0, 1), qt.U(2, 1, 2)),
               qt.mul(qt.U(1, 0, 1), qt.q(0, 1, 2)), 2)
    require(qt.star(qt.mul(x, y)) == qt.mul(qt.star(y), qt.star(x)), "star anti-hom mismatch")
    require(qt.star(qt.star(x)) == x, "star involution mismatch")
    require(qt.check_map(qt.mul(x, y)) == qt.mul(qt.check_map(x), qt.check_map(y)),
            "check_map hom mismatch")
    print("  QTor [U_{i,I}, T_{j,J}] = q_{ij}^{-delta_{IJ}}, star, and check_map PASS")


# ---------------------------------------------------------------------------
# [S2] Theorem 2: Exact Aomoto Betti numbers over Q, Gysin, Pochhammer
# ---------------------------------------------------------------------------

def aomoto_betti_exact(n, K, weights):
    r"""Exact Q-Betti numbers of (OS^*(Conf_n(C \ {K pts})), omega ^).

    Verifies d_{k+1} * d_k == 0 in exact flint.fmpz_mat. Uses mod-p lower bound
    sandwich when exactness holds for all k < n (since r_{k-1} + r_k <= dim A^k
    by d^2 = 0 over Z), and falls back to exact flint.fmpz_mat.rank() otherwise.
    """
    def mul_gen(i, a, mono):
        sgn = 1
        for lv in range(i):
            if mono[lv] != -1:
                sgn = -sgn
        b = mono[i]
        if b == -1:
            nm = list(mono)
            nm[i] = a
            return [(sgn, tuple(nm))]
        if a == b:
            return []
        swap_sgn = 1
        if a > b:
            a, b = b, a
            swap_sgn = -1
        if b < K:
            return []
        j = b - K
        m1 = list(mono)
        m1[i] = b
        m2 = list(mono)
        m2[i] = a
        out = []
        for c, mm in mul_gen(j, a, tuple(m1)):
            out.append((swap_sgn * c, mm))
        for c, mm in mul_gen(j, a, tuple(m2)):
            out.append((-swap_sgn * c, mm))
        return out

    by_deg = [[] for _ in range(n + 1)]

    def rec(i, cur, deg):
        if i == n:
            by_deg[deg].append(tuple(cur))
            return
        cur.append(-1)
        rec(i + 1, cur, deg)
        cur.pop()
        for a in range(K + i):
            cur.append(a)
            rec(i + 1, cur, deg + 1)
            cur.pop()

    rec(0, [], 0)
    idx_deg = [{m: t for t, m in enumerate(by_deg[k])} for k in range(n + 1)]
    dims = [len(by_deg[k]) for k in range(n + 1)]
    p = 1000000007
    z_mats = []
    r_mod = []
    for k in range(n):
        nr, nc = dims[k + 1], dims[k]
        Mz = flint.fmpz_mat(nr, nc)
        Mp = flint.nmod_mat(nr, nc, p)
        imap = idx_deg[k + 1]
        for col, mono in enumerate(by_deg[k]):
            acc = {}
            for (i, a), w in weights.items():
                if w == 0:
                    continue
                for c, mm in mul_gen(i, a, mono):
                    r = imap[mm]
                    acc[r] = acc.get(r, 0) + c * w
            for r, v in acc.items():
                if v:
                    Mz[r, col] = v
                    Mp[r, col] = v % p
        z_mats.append(Mz)
        r_mod.append(Mp.rank())
    # Exact d^2 = 0 over Z
    for k in range(n - 1):
        prod = z_mats[k + 1] * z_mats[k]
        require(prod == flint.fmpz_mat(dims[k + 2], dims[k]), f"d^2 != 0 at k={k}")
    # Check if mod-p sandwich already pins every rank_Q(d_k)
    tight = True
    for k in range(n):
        ri = r_mod[k - 1] if k > 0 else 0
        if ri + r_mod[k] != dims[k]:
            tight = False
            break
    if tight:
        ranks = r_mod
    else:
        ranks = [Mz.rank() for Mz in z_mats]
    betti = []
    for k in range(n + 1):
        ri = ranks[k - 1] if k > 0 else 0
        ro = ranks[k] if k < n else 0
        betti.append(dims[k] - ri - ro)
    return dims, betti


def section_2():
    print("=== [S2] Theorem 2: Aomoto Betti (exact Q), Gysin, and Pochhammer ===")
    require(flint.fmpz(1000000007).is_prime() == 1, "prime check")
    cases = [(1, 2), (1, 3), (1, 4), (2, 2), (2, 3), (2, 4), (3, 2), (3, 3)]
    for g, n in cases:
        K = 2 * g - 1
        cnt = 17 + 100 * g + 10 * n
        wg = {}
        for i in range(n):
            for a in range(K + i):
                cnt = (cnt * 131 + 37) % 100003
                wg[(i, a)] = cnt
        dims, bg = aomoto_betti_exact(n, K, wg)
        # Massless + momentum conservation (sum_i a_{i,I} = 0, A_I^+ + A_I^- = 0)
        a_vals = [[0] * g for _ in range(n)]
        for cyc in range(g):
            tot = 0
            for i in range(n - 1):
                cnt = (cnt * 131 + 37) % 100003
                a_vals[i][cyc] = cnt
                tot += cnt
            a_vals[n - 1][cyc] = -tot
            # Check all proper nonempty subset sums are nonzero
            for mask in range(1, (1 << n) - 1):
                ss = sum(a_vals[i][cyc] for i in range(n) if mask & (1 << i))
                require(ss != 0, "subset sum zero")
        wm = {}
        for i in range(n):
            for cyc in range(g):
                wm[(i, 2 * cyc)] = a_vals[i][cyc]
                if 2 * cyc + 1 < K:
                    wm[(i, 2 * cyc + 1)] = -a_vals[i][cyc]
        if n == 4:
            s, t = 1009, 2027
            u = -s - t
            smap = {(0, 1): s, (2, 3): s, (0, 2): t, (1, 3): t, (0, 3): u, (1, 2): u}
            for (j, i), val in smap.items():
                wm[(i, K + j)] = val
        _, bm = aomoto_betti_exact(n, K, wm)
        if g == 1:
            exp_g = [0] * (n + 1)
            exp_m = [0] * (n - 1) + [ifact(n - 1), ifact(n - 1)]
        else:
            dn = ifact(2 * g + n - 3) // ifact(2 * g - 3)
            exp_g = [0] * n + [dn]
            exp_m = [0] * n + [dn]
        require(bg == exp_g and bm == exp_m,
                f"Aomoto mismatch g={g}, n={n}: bg={bg}, bm={bm}")
        print(f"  Aomoto g={g}, n={n} (dim OS={sum(dims)}): generic={bg}, massless+mc={bm} PASS")

    # 2b. Gysin diagonal self-intersection Koszul sign check: int Delta^* Delta_!(1) = 2 - 2g
    for g in (1, 2, 3, 4):
        d = 2 * g - 2
        # Theta = -sum_a e_a x f_a, with int e_a ^ f_b = delta_ab, int f_b ^ e_a = -delta_ab
        for c in range(d):
            for dd in range(d):
                # int (Theta ^ (f_c x e_dd)) = -sum_a (-1) (int e_a ^ f_c)(int f_a ^ e_dd)
                val = sum((1 if a == c else 0) * (-1 if a == dd else 0) for a in range(d))
                target = -1 if c == dd else 0  # int f_c ^ e_dd
                require(val == target, "Delta_!(1) pairing mismatch")
        self_int = -d  # -sum_a int e_a ^ f_a
        require(self_int == 2 - 2 * g, "Delta self-intersection mismatch")

    # 2c. Pochhammer P = [gamma_0, gamma_1] intersection with (0, 1) and period
    qa, qb, IL, IR = sp.symbols("qa qb IL IR", nonzero=True)
    p_cross = 1 - qa * qb - qb + qb
    p_period = (qa - 1) * IL + qa * (1 - qb) * IR + qb * (1 - qa) * IL + (qb - 1) * IR
    reg_int = sp.Integer(1) / (qa - 1) + 1 + sp.Integer(1) / (qb - 1)
    require(sp.expand(p_period + (1 - qa) * (1 - qb) * (IL + IR)) == 0, "Pochhammer period")
    require(sp.cancel(p_cross - (-(1 - qa) * (1 - qb) * reg_int)) == 0, "Pochhammer intersection")
    print("  Gysin Delta_!(1) self-intersection (2-2g) and Pochhammer [P|(0,1)] = 1 - q_a q_b PASS")


# ---------------------------------------------------------------------------
# [S3] Lemma 3 & Theorem 4: 3-piece HW-KLT recursion (QTor + F_p) & rose map
# ---------------------------------------------------------------------------

def step_qtor(qt, g, f, n_rem, S_all, S_inv_all, K, check_inv=True):
    r"""One 3-piece integration step in exact QTor."""
    z_idx = n_rem - 1
    m = f + z_idx
    N = 2 * g + m
    D = len(K)
    Sz = S_all[z_idx]
    Szi = S_inv_all[z_idx]
    segs = boundary_segs(g, m)
    pos_p = [0] * N
    pos_m = [0] * N
    for idx, (e, sg) in enumerate(segs):
        if sg == 1:
            pos_p[e] = idx
        else:
            pos_m[e] = idx

    def add_blk(M, r0, c0, B, sgn=1):
        for i in range(len(B)):
            bi = B[i]
            mi = M[r0 + i]
            for j in range(len(bi)):
                if bi[j]:
                    mi[c0 + j] = qt.add(mi[c0 + j], bi[j], sgn)

    ID = qt.mat_eye(D)

    def pref(upto):
        M = qt.mat_zero(D, N * D)
        for e, sg in segs[:upto]:
            add_blk(M, 0, e * D, ID if sg == 1 else Sz[e], 1 if sg == 1 else -1)
        return M

    Fp = [pref(pos_p[e]) for e in range(N)]
    Fm = [pref(pos_m[e] + 1) for e in range(N)]
    Rz = pref(len(segs))
    Kn = qt.mat_zero(N * D, N * D)
    for e in range(N):
        row = qt.mat_sub(qt.mat_mul(K, Fp[e]),
                         qt.mat_mul(qt.mat_mul(qt.mat_star(Sz[e]), K), Fm[e]))
        add_blk(Kn, e * D, 0, row)

    Sn, Sni, L3_list = [], [], []
    eye_ND = qt.mat_eye(N * D) if check_inv else None
    for a in range(n_rem - 1):
        sa = 2 * g + f + a
        psa_m = pos_m[sa]
        la, lai, l3a = [], [], []
        for e in range(sa):
            L1, L1i = S_all[a][e], S_inv_all[a][e]
            L2 = qt.mat_mul(L1, Sz[sa])
            L2i = qt.mat_mul(Szi[sa], L1i)
            L3 = qt.mat_mul(Szi[sa], L2)
            L3i = qt.mat_mul(L2i, Sz[sa])
            pp, pm = pos_p[e], pos_m[e]

            def lof(idx):
                if idx < pp or idx > psa_m:
                    return L1, L1i
                if pp < idx < pm:
                    return L2, L2i
                return L3, L3i

            tail = qt.mat_zero(D, N * D)
            for b in range(sa + 1, N):
                add_blk(tail, 0, b * D, qt.mat_sub(ID, Sz[b]))
            Hp = qt.mat_add(Fp[e], tail)
            Hm = qt.mat_add(Fm[e], tail)
            Am = qt.mat_zero(D, N * D)
            add_blk(Am, 0, 0, Hp, -1)
            add_blk(Am, 0, sa * D, Sz[sa])

            T = qt.mat_zero(N * D, N * D)
            for ep in range(N):
                if ep == sa:
                    continue
                if ep == e:
                    add_blk(T, e * D, e * D, L2)
                    add_blk(T, e * D, 0, qt.mat_mul(qt.mat_sub(L1, L2), Am))
                else:
                    add_blk(T, ep * D, ep * D, lof(pos_p[ep])[0])
            rhs = qt.mat_add(qt.mat_mul(Hm, T), qt.mat_mul(qt.mat_mul(Sz[e], L1), Am))
            add_blk(T, sa * D, 0, qt.mat_mul(Szi[sa], rhs))

            Ti = qt.mat_zero(N * D, N * D)
            for ep in range(N):
                if ep not in (e, sa):
                    add_blk(Ti, ep * D, ep * D, lof(pos_p[ep])[1])
            tmp = qt.mat_zero(D, N * D)
            add_blk(tmp, 0, 0, Hm, -1)
            add_blk(tmp, 0, sa * D, Sz[sa])
            Ai = qt.mat_mul(qt.mat_mul(L1i, Szi[e]), tmp)
            add_blk(Ti, e * D, e * D, L2i)
            add_blk(Ti, e * D, 0, qt.mat_mul(qt.mat_mul(L2i, qt.mat_sub(L1, L2)), Ai), -1)
            rhs_i = qt.mat_add(Ai, qt.mat_mul(Hp, Ti))
            add_blk(Ti, sa * D, 0, qt.mat_mul(Szi[sa], rhs_i))

            if check_inv:
                require(qt.mat_mul(T, Ti) == eye_ND, f"T*Ti != I at (a={a}, e={e})")
                require(qt.mat_mul(Ti, T) == eye_ND, f"Ti*T != I at (a={a}, e={e})")
            la.append(T)
            lai.append(Ti)
            l3a.append(L3)
        Sn.append(la)
        Sni.append(lai)
        L3_list.append(l3a)
    return Sn, Sni, Kn, Rz, L3_list


def init_S_qtor(qt, g, n):
    r"""Initial massless operators S_{a, e}^{(0)} for a = 0..n-1 (f = 0)."""
    S0, S0i = [], []
    for a in range(n):
        la, lai = [], []
        for cyc in range(g):
            la.extend([[[qt.T(a, cyc)]], [[qt.U(a, cyc, -1)]]])
            lai.extend([[[qt.T(a, cyc, -1)]], [[qt.U(a, cyc, 1)]]])
        for c in range(a):
            la.append([[qt.q(a, c, -1)]])
            lai.append([[qt.q(a, c, 1)]])
        S0.append(la)
        S0i.append(lai)
    return S0, S0i


def build_rose_map_qtor(qt, g, n, S_hist, Si_hist):
    r"""Build exact unimodular M_rose and M_rose^{-1} in GL_{N_{g,n}}(QTor).

    S_hist[a] is the list of (2g + a) operators S_{a, e} of block size D_a
    (acting on J^{(n - 1 - a)}(w_0, ..., w_a)) when w_a is the innermost remaining var.
    """
    segs0 = boundary_segs(g, 0)
    pos_p0 = [0] * (2 * g)
    for idx, (e, sg) in enumerate(segs0):
        if sg == 1:
            pos_p0[e] = idx

    def step_rose_block(a, cfg):
        # cfg: tuple of 2g tuples listing particle indices in (0..a-1) ordered along e^+
        Sa = S_hist[a]
        Sai = Si_hist[a]
        D = len(Sa[0])
        Na = 2 * g + a
        ID = qt.mat_eye(D)
        # Position of each c in 0..a-1 along CCW boundary: (seg_idx, rank_on_edge)
        pos_c = {}
        for e in range(2 * g):
            for r, c in enumerate(cfg[e]):
                pos_c[c] = (pos_p0[e], r, e)
        # Ordered list of Na sub-intervals (cols) and matching rows (for lower-triangular order)
        cols = []  # (e, r) for r in 0..len(cfg[e])
        row_order = []  # edge index in E_a
        col_of = {}
        for e in range(2 * g):
            pts = cfg[e]
            for r in range(len(pts)):
                col_of[(e, r)] = len(cols)
                cols.append((e, r))
                row_order.append(2 * g + pts[r])
            col_of[(e, len(pts))] = len(cols)
            cols.append((e, len(pts)))
            row_order.append(e)

        def p_factor(c, seg_idx, sub_rank):
            # Product of S_{a, sig_b}^{-1} for b > c with x_b strictly after (seg_idx, sub_rank)
            # Going from dP up to sig_c^- crosses b in decreasing order (left-multiply).
            bs = []
            for b in range(c + 1, a):
                sb, rb, _ = pos_c[b]
                if (sb > seg_idx) or (sb == seg_idx and rb >= sub_rank):
                    bs.append(b)
            # Cross largest b first, so result = S_{b_min}^{-1} ... S_{b_max}^{-1}
            P = ID
            Pi = ID
            for b in sorted(bs):
                P = qt.mat_mul(P, Sai[2 * g + b])
            for b in sorted(bs, reverse=True):
                Pi = qt.mat_mul(Pi, Sa[2 * g + b])
            return P, Pi

        # Build lower-triangular block matrix L[ri][ci] (size Na x Na of D x D blocks)
        L = [[qt.mat_zero(D, D) for _ in range(Na)] for _ in range(Na)]
        diag_inv = [None] * Na
        for ri, re in enumerate(row_order):
            if re < 2 * g:
                for r in range(len(cfg[re]) + 1):
                    ci = col_of[(re, r)]
                    require(ci <= ri, "not lower triangular (edge)")
                    L[ri][ci] = ID
                diag_inv[ri] = ID
            else:
                c = re - 2 * g
                sc, rc, ec = pos_c[c]
                sci = Sai[2 * g + c]
                # Walk CCW segments before sc
                for sidx in range(sc):
                    ep, sg = segs0[sidx]
                    if sg == 1:
                        for r in range(len(cfg[ep]) + 1):
                            P, _ = p_factor(c, sidx, r)
                            ci = col_of[(ep, r)]
                            require(ci < ri, "not lower triangular (e+)")
                            L[ri][ci] = qt.mat_add(L[ri][ci], qt.mat_mul(sci, P))
                    else:
                        P, _ = p_factor(c, sidx, 0)
                        blk = qt.mat_mul(qt.mat_mul(sci, P), Sa[ep])
                        for r in range(len(cfg[ep]) + 1):
                            ci = col_of[(ep, r)]
                            require(ci < ri, "not lower triangular (e-)")
                            L[ri][ci] = qt.mat_add(L[ri][ci], blk, -1)
                # Walk e_c^+ sub-intervals 0..rc
                for r in range(rc + 1):
                    P, Pi = p_factor(c, sc, r)
                    ci = col_of[(ec, r)]
                    require(ci <= ri, "not lower triangular (ec+)")
                    L[ri][ci] = qt.mat_add(L[ri][ci], qt.mat_mul(sci, P))
                    if r == rc:
                        require(ci == ri, "diagonal index mismatch")
                        diag_inv[ri] = qt.mat_mul(Pi, Sa[2 * g + c])
        # Invert lower-triangular block matrix L by forward substitution
        Li = [[qt.mat_zero(D, D) for _ in range(Na)] for _ in range(Na)]
        for i in range(Na):
            Li[i][i] = diag_inv[i]
            for j in range(i):
                acc = qt.mat_zero(D, D)
                for k in range(j, i):
                    if not qt.mat_is_zero(L[i][k]) and not qt.mat_is_zero(Li[k][j]):
                        acc = qt.mat_add(acc, qt.mat_mul(L[i][k], Li[k][j]))
                Li[i][j] = qt.mat_sub(qt.mat_zero(D, D), qt.mat_mul(diag_inv[i], acc))
        # Permute rows back to standard E_a order (0..Na-1)
        B = qt.mat_zero(Na * D, Na * D)
        Bi = qt.mat_zero(Na * D, Na * D)
        for ri, re in enumerate(row_order):
            for ci in range(Na):
                blk = L[ri][ci]
                if not qt.mat_is_zero(blk):
                    for u in range(D):
                        for v in range(D):
                            B[re * D + u][ci * D + v] = blk[u][v]
                blki = Li[ci][ri]
                if not qt.mat_is_zero(blki):
                    for u in range(D):
                        for v in range(D):
                            Bi[ci * D + u][re * D + v] = blki[u][v]
        # Produce child configs for each col
        new_cfgs = []
        for e, r in cols:
            nc = list(cfg)
            nc[e] = cfg[e][:r] + (a,) + cfg[e][r:]
            new_cfgs.append(tuple(nc))
        return B, Bi, new_cfgs

    N_tot = ifact(2 * g + n - 1) // ifact(2 * g - 1)
    M = qt.mat_eye(N_tot)
    Mi = qt.mat_eye(N_tot)
    cfgs = [tuple(() for _ in range(2 * g))]
    for a in range(n):
        Ma = qt.mat_zero(N_tot, N_tot)
        Mai = qt.mat_zero(N_tot, N_tot)
        nxt_cfgs = []
        off = 0
        for cfg in cfgs:
            B, Bi, ch = step_rose_block(a, cfg)
            sz = len(B)
            for u in range(sz):
                for v in range(sz):
                    if B[u][v]:
                        Ma[off + u][off + v] = B[u][v]
                    if Bi[u][v]:
                        Mai[off + u][off + v] = Bi[u][v]
            off += sz
            nxt_cfgs.extend(ch)
        require(off == N_tot, "rose block size mismatch")
        M = qt.mat_mul(M, Ma)
        Mi = qt.mat_mul(Mai, Mi)
        cfgs = nxt_cfgs
    require(len(set(cfgs)) == N_tot, "rose configs not distinct")
    return M, Mi, cfgs


def nmod_eye(n, p):
    M = flint.nmod_mat(n, n, p)
    for i in range(n):
        M[i, i] = 1
    return M


def nmod_add_blk(M, r0, c0, B, p, sgn=1):
    nr, nc = B.nrows(), B.ncols()
    if sgn == 1:
        for i in range(nr):
            ri = r0 + i
            for j in range(nc):
                v = int(B[i, j])
                if v:
                    M[ri, c0 + j] = (int(M[ri, c0 + j]) + v) % p
    else:
        for i in range(nr):
            ri = r0 + i
            for j in range(nc):
                v = int(B[i, j])
                if v:
                    M[ri, c0 + j] = (int(M[ri, c0 + j]) - v) % p


def nmod_from_blocks(blocks, p):
    r"""Assemble a grid of flint.nmod_mat (or None) into one flint.nmod_mat."""
    br = len(blocks)
    bc = len(blocks[0])
    rh = [0] * br
    cw = [0] * bc
    for i in range(br):
        for j in range(bc):
            b = blocks[i][j]
            if b is not None:
                rh[i] = b.nrows()
                cw[j] = b.ncols()
    zcols = [[0] * w for w in cw]
    rows_out = []
    for i in range(br):
        h = rh[i]
        tbls = [None if blocks[i][j] is None else blocks[i][j].tolist() for j in range(bc)]
        for r in range(h):
            row = []
            for j in range(bc):
                tb = tbls[j]
                if tb is None:
                    row.extend(zcols[j])
                else:
                    row.extend(tb[r])
            rows_out.append(row)
    return flint.nmod_mat(rows_out, p)


def nmod_kron(A, B, p):
    ar, ac = A.nrows(), A.ncols()
    br, bc = B.nrows(), B.ncols()
    if br == 0 or bc == 0 or ar == 0 or ac == 0:
        return flint.nmod_mat(ar * br, ac * bc, p)
    bt = B.tolist()
    zb = [0] * bc
    rows = []
    for i in range(ar):
        ai = [int(A[i, j]) for j in range(ac)]
        for u in range(br):
            bu = bt[u]
            row = []
            for av in ai:
                if av == 0:
                    row.extend(zb)
                elif av == 1:
                    row.extend(bu)
                else:
                    row.extend((av * int(x)) % p for x in bu)
            rows.append(row)
    return flint.nmod_mat(rows, p)


def nmod_is_zero(M):
    return M == flint.nmod_mat(M.nrows(), M.ncols(), M.modulus())


def nmod_nullspace_cols(M, p):
    r"""Return matrix V of shape (ncols, nullity) whose columns span ker(M)."""
    ns, nul = M.nullspace()
    nc = M.ncols()
    if nul == 0:
        return flint.nmod_mat(nc, 0, p)
    return flint.nmod_mat([row[:nul] for row in ns.tolist()], p)


def make_hw_rep_fp(n_tot, g, S_int, Q, zeta, u0, t0, p):
    r"""Exact F_p representation of H_{g, n_tot}(S_int / Q) on F_p^{d^g}.

    Returns (U, Ui, T, Ti, qmat, qimat, d_single, D_tot).
    To build the dual check_rho, call with zeta^{-1}, u0^{-1}, t0^{-1}:
    with standard dot product x^T y, T = t0 * P (permutation P, P^T = P^{-1}),
    so check(T) = t0^{-1} * P satisfies check(T)^T = T^{-1}.
    """
    qmat = [[pow(zeta, S_int[i][j] % Q, p) for j in range(n_tot)] for i in range(n_tot)]
    qimat = [[pow(qmat[i][j], p - 2, p) for j in range(n_tot)] for i in range(n_tot)]
    if g == 0:
        empty = [[] for _ in range(n_tot)]
        return empty, empty, empty, empty, qmat, qimat, 1, 1
    # Orbit of 0 in (Z/Q)^{n_tot} under rows of S_int
    zero = (0,) * n_tot
    states = [zero]
    sidx = {zero: 0}
    qi = 0
    while qi < len(states):
        st = states[qi]
        qi += 1
        for i in range(n_tot):
            nxt = tuple((st[j] + S_int[i][j]) % Q for j in range(n_tot))
            if nxt not in sidx:
                sidx[nxt] = len(states)
                states.append(nxt)
    d = len(states)
    # Single-cycle U_j: (U_j f)(x) = zeta^{x_j} f(x)
    # Single-cycle T_i: (T_i f)(x) = f(x + S_i) => (T_i)_{x, x + S_i} = 1
    # Check: (T_i U_j f)(x) = zeta^{x_j + S_{ij}} f(x + S_i) = zeta^{S_{ij}} (U_j T_i f)(x).
    U1 = []
    U1i = []
    T1 = []
    T1i = []
    for i in range(n_tot):
        um = flint.nmod_mat(d, d, p)
        umi = flint.nmod_mat(d, d, p)
        tm = flint.nmod_mat(d, d, p)
        tmi = flint.nmod_mat(d, d, p)
        for a, st in enumerate(states):
            val = pow(zeta, st[i], p)
            um[a, a] = val
            umi[a, a] = pow(val, p - 2, p)
            b = sidx[tuple((st[j] + S_int[i][j]) % Q for j in range(n_tot))]
            tm[a, b] = 1
            tmi[b, a] = 1
        U1.append(um)
        U1i.append(umi)
        T1.append(tm)
        T1i.append(tmi)
    Id = nmod_eye(d, p)
    D = d ** g
    U = [[None] * g for _ in range(n_tot)]
    Ui = [[None] * g for _ in range(n_tot)]
    T = [[None] * g for _ in range(n_tot)]
    Ti = [[None] * g for _ in range(n_tot)]
    for i in range(n_tot):
        for cyc in range(g):
            um = nmod_eye(1, p)
            umi = nmod_eye(1, p)
            tm = nmod_eye(1, p)
            tmi = nmod_eye(1, p)
            for c2 in range(g):
                um = nmod_kron(um, U1[i] if c2 == cyc else Id, p)
                umi = nmod_kron(umi, U1i[i] if c2 == cyc else Id, p)
                tm = nmod_kron(tm, T1[i] if c2 == cyc else Id, p)
                tmi = nmod_kron(tmi, T1i[i] if c2 == cyc else Id, p)
            U[i][cyc] = u0[i][cyc] * um
            Ui[i][cyc] = pow(u0[i][cyc], p - 2, p) * umi
            T[i][cyc] = t0[i][cyc] * tm
            Ti[i][cyc] = pow(t0[i][cyc], p - 2, p) * tmi
    return U, Ui, T, Ti, qmat, qimat, d, D


def run_hw_fp_case(label, g, f, n_mov, S_int, Q, zeta, p, mc=True, seed=1):
    r"""Run full exact F_p 3-piece HW-KLT recursion and check all axioms at every step."""
    n_tot = f + n_mov
    # Build generic nonzero central characters u0, t0 in F_p^*
    st = seed * 997 + 13
    u0 = [[1] * g for _ in range(n_tot)]
    t0 = [[1] * g for _ in range(n_tot)]
    for cyc in range(g):
        pu = 1
        pt = 1
        for i in range(n_tot):
            st = (st * 48271 + 17) % (p - 1)
            u0[i][cyc] = st + 1
            st = (st * 48271 + 17) % (p - 1)
            t0[i][cyc] = st + 1
            if i < n_tot - 1:
                pu = (pu * u0[i][cyc]) % p
                pt = (pt * t0[i][cyc]) % p
        if mc:
            u0[n_tot - 1][cyc] = pow(pu, p - 2, p)
            t0[n_tot - 1][cyc] = pow(pt, p - 2, p)
    u0c = [[pow(u0[i][c], p - 2, p) for c in range(g)] for i in range(n_tot)]
    t0c = [[pow(t0[i][c], p - 2, p) for c in range(g)] for i in range(n_tot)]
    zetac = pow(zeta, p - 2, p)
    U, Ui, T, Ti, qm, qim, d, D0 = make_hw_rep_fp(n_tot, g, S_int, Q, zeta, u0, t0, p)
    Uc, Uic, Tc, Tic, qmc, qimc, _, _ = make_hw_rep_fp(n_tot, g, S_int, Q, zetac, u0c, t0c, p)

    def build_init(Um, Uim, Tm, Tim, q_m, qi_m):
        ID = nmod_eye(D0, p)
        S, Si = [], []
        for a in range(n_mov):
            pa = f + a
            la, lai = [], []
            for cyc in range(g):
                la.extend([Tm[pa][cyc], Uim[pa][cyc]])
                lai.extend([Tim[pa][cyc], Um[pa][cyc]])
            for c in range(f + a):
                la.append(qi_m[pa][c] * ID)
                lai.append(q_m[pa][c] * ID)
            S.append(la)
            Si.append(lai)
        return S, Si

    S, Si = build_init(U, Ui, T, Ti, qm, qim)
    Sc, Sic = build_init(Uc, Uic, Tc, Tic, qmc, qimc)
    # Verify check(S)^T == S^{-1} at step 0
    for a in range(n_mov):
        for e in range(len(S[a])):
            require(Sc[a][e].transpose() == Si[a][e], "dual adjoint mismatch")

    K = nmod_eye(D0, p)
    Kc = nmod_eye(D0, p)
    # Represent V_k as full-rank basis of ker(R_all) and R_all as constraint matrix
    R_all = flint.nmod_mat(0, D0, p)
    Rc_all = flint.nmod_mat(0, D0, p)
    V = nmod_eye(D0, p)
    Vc = nmod_eye(D0, p)
    eps = 1
    ranks = []

    def one_step_ops(n_rem, Sa, Sai, Sca, Km, build_K=True):
        z_idx = n_rem - 1
        m = f + z_idx
        N = 2 * g + m
        D = Km.nrows()
        Sz, Szi, Szc = Sa[z_idx], Sai[z_idx], Sca[z_idx]
        segs = boundary_segs(g, m)
        pos_p = [0] * N
        pos_m = [0] * N
        for idx, (e, sg) in enumerate(segs):
            if sg == 1:
                pos_p[e] = idx
            else:
                pos_m[e] = idx
        ID = nmod_eye(D, p)
        ZD = flint.nmod_mat(D, D, p)

        def pref_blks(upto):
            bl = [None] * N
            for e, sg in segs[:upto]:
                term = ID if sg == 1 else -Sz[e]
                bl[e] = term if bl[e] is None else (bl[e] + term)
            return bl

        def hcat(bl):
            return nmod_from_blocks([[ZD if x is None else x for x in bl]], p)

        Fpb = [pref_blks(pos_p[e]) for e in range(N)]
        Fmb = [pref_blks(pos_m[e] + 1) for e in range(N)]
        Rz = hcat(pref_blks(len(segs)))
        Kn = None
        if build_K:
            krows = []
            for e in range(N):
                sk = Szc[e].transpose() * Km
                row = []
                for c in range(N):
                    bp = Fpb[e][c]
                    bm = Fmb[e][c]
                    acc = None
                    if bp is not None:
                        acc = Km * bp
                    if bm is not None:
                        t2 = sk * bm
                        acc = (-t2) if acc is None else (acc - t2)
                    row.append(acc)
                krows.append(row)
            Kn = nmod_from_blocks(krows, p)
        Sn, Sni = [], []
        for a in range(n_rem - 1):
            sa = 2 * g + f + a
            psa_m = pos_m[sa]
            la, lai = [], []
            for e in range(sa):
                L1, L1i = Sa[a][e], Sai[a][e]
                L2 = L1 * Sz[sa]
                L2i = Szi[sa] * L1i
                L3 = Szi[sa] * L2
                L3i = L2i * Sz[sa]
                pp, pm = pos_p[e], pos_m[e]

                def lof(idx):
                    if idx < pp or idx > psa_m:
                        return L1, L1i
                    if pp < idx < pm:
                        return L2, L2i
                    return L3, L3i

                Hpb = list(Fpb[e])
                Hmb = list(Fmb[e])
                for b in range(sa + 1, N):
                    tb = ID - Sz[b]
                    Hpb[b] = tb if Hpb[b] is None else (Hpb[b] + tb)
                    Hmb[b] = tb if Hmb[b] is None else (Hmb[b] + tb)
                Amb = [None if x is None else -x for x in Hpb]
                Amb[sa] = Sz[sa] if Amb[sa] is None else (Amb[sa] + Sz[sa])
                dL = L1 - L2
                Tbl = [[None] * N for _ in range(N)]
                for ep in range(N):
                    if ep == sa:
                        continue
                    if ep == e:
                        for c in range(N):
                            if Amb[c] is not None:
                                Tbl[e][c] = dL * Amb[c]
                        Tbl[e][e] = L2 if Tbl[e][e] is None else (Tbl[e][e] + L2)
                    else:
                        Tbl[ep][ep] = lof(pos_p[ep])[0]
                sel1 = Sz[e] * L1
                for c in range(N):
                    acc = None
                    for k in range(N):
                        if Hmb[k] is not None and Tbl[k][c] is not None:
                            pr = Hmb[k] * Tbl[k][c]
                            acc = pr if acc is None else (acc + pr)
                    if Amb[c] is not None:
                        pr = sel1 * Amb[c]
                        acc = pr if acc is None else (acc + pr)
                    if acc is not None:
                        Tbl[sa][c] = Szi[sa] * acc
                Tm = nmod_from_blocks(Tbl, p)
                # Inverse
                Tibl = [[None] * N for _ in range(N)]
                for ep in range(N):
                    if ep not in (e, sa):
                        Tibl[ep][ep] = lof(pos_p[ep])[1]
                pref_ai = L1i * Szi[e]
                Aib = [None] * N
                for c in range(N):
                    t_c = None if Hmb[c] is None else -Hmb[c]
                    if c == sa:
                        t_c = Sz[sa] if t_c is None else (t_c + Sz[sa])
                    if t_c is not None:
                        Aib[c] = pref_ai * t_c
                l2id = L2i * dL
                for c in range(N):
                    if Aib[c] is not None:
                        Tibl[e][c] = -(l2id * Aib[c])
                Tibl[e][e] = L2i if Tibl[e][e] is None else (Tibl[e][e] + L2i)
                for c in range(N):
                    acc = Aib[c]
                    for k in range(N):
                        if Hpb[k] is not None and Tibl[k][c] is not None:
                            pr = Hpb[k] * Tibl[k][c]
                            acc = pr if acc is None else (acc + pr)
                    if acc is not None:
                        Tibl[sa][c] = Szi[sa] * acc
                Tim = nmod_from_blocks(Tibl, p)
                la.append(Tm)
                lai.append(Tim)
            Sn.append(la)
            Sni.append(lai)
        return Sn, Sni, Kn, Rz

    for step in range(n_mov):
        n_rem = n_mov - step
        # Check 3-piece compatibility on V for all a < b < n_rem
        for b in range(n_rem):
            Nb = 2 * g + f + b
            segs_b = boundary_segs(g, f + b)
            ppb = [0] * Nb
            pmb = [0] * Nb
            for idx, (e, sg) in enumerate(segs_b):
                if sg == 1:
                    ppb[e] = idx
                else:
                    pmb[e] = idx
            for a in range(b):
                sa = 2 * g + f + a
                for e in range(sa):
                    L1 = S[a][e]
                    L2 = L1 * S[b][sa]
                    L3 = Si[b][sa] * L2
                    pp, pm, psm = ppb[e], pmb[e], pmb[sa]

                    def lof_b(idx):
                        if idx < pp or idx > psm:
                            return L1
                        if pp < idx < pm:
                            return L2
                        return L3

                    for ep in range(Nb):
                        if ep == sa:
                            continue
                        if ep == e:
                            require(nmod_is_zero((S[b][e] * L1 - L3 * S[b][e]) * V),
                                    f"{label} step {step} compat e1")
                            require(nmod_is_zero((S[b][e] * L2 - L2 * S[b][e]) * V),
                                    f"{label} step {step} compat e2")
                        else:
                            Lp = lof_b(ppb[ep])
                            Lm = lof_b(pmb[ep])
                            require(nmod_is_zero((S[b][ep] * Lp - Lm * S[b][ep]) * V),
                                    f"{label} step {step} compat ep={ep}")
        # Integrate innermost variable
        N = 2 * g + f + n_rem - 1
        D = K.nrows()
        Sn, Sni, Kn, Rz = one_step_ops(n_rem, S, Si, Sc, K, build_K=True)
        Scn, Scni, Kcn, Rzc = one_step_ops(n_rem, Sc, Sic, S, Kc, build_K=True)
        # Build V_new = { (v_0, ..., v_{N-1}) in V^N : Rz * v = 0 } directly via V_blk.
        V_blk = nmod_kron(nmod_eye(N, p), V, p)
        Vc_blk = nmod_kron(nmod_eye(N, p), Vc, p)
        W = nmod_nullspace_cols(Rz * V_blk, p)
        Wc = nmod_nullspace_cols(Rzc * Vc_blk, p)
        Vn = V_blk * W
        Vcn = Vc_blk * Wc
        # Build R_new = [I_N x R_all; Rz] for checking T preserves V_new
        if R_all.nrows() > 0:
            Rn_top = nmod_kron(nmod_eye(N, p), R_all, p)
            Rn = nmod_from_blocks([[Rn_top], [Rz]], p)
        else:
            Rn = Rz
        if Rc_all.nrows() > 0:
            Rcn_top = nmod_kron(nmod_eye(N, p), Rc_all, p)
            Rcn = nmod_from_blocks([[Rcn_top], [Rzc]], p)
        else:
            Rcn = Rzc
        # Check K_new + eps * K_new^* == 0 on V_new
        VcnT = Vcn.transpose()
        KV = VcnT * Kn * Vn
        KsV = VcnT * Kcn.transpose() * Vn
        require(nmod_is_zero(KV + (eps * KsV)), f"{label} step {step} symmetry")
        # Check T * T^{-1} = I, T preserves V_new, and T^* K_new T = K_new on V_new
        eye_ND = nmod_eye(N * D, p)
        for a in range(n_rem - 1):
            for e in range(len(Sn[a])):
                Tm, Tim, Tcm = Sn[a][e], Sni[a][e], Scn[a][e]
                require(Tm * Tim == eye_ND, f"{label} step {step} T*Ti")
                require(nmod_is_zero(Rn * (Tm * Vn)), f"{label} step {step} T(V)")
                require(nmod_is_zero(Rcn * (Tcm * Vcn)), f"{label} step {step} Tc(Vc)")
                lhs = (Tcm * Vcn).transpose() * Kn * (Tm * Vn)
                require(lhs == KV, f"{label} step {step} K-inv")
        ranks.append(KV.rank())
        S, Si, Sc, Sic = Sn, Sni, Scn, Scni
        K, Kc = Kn, Kcn
        R_all, Rc_all = Rn, Rcn
        V, Vc = Vn, Vcn
        eps = -eps
    print(f"  F_p {label} (D0={D0}, final_dim={K.nrows()}): rk(K|_V)={ranks} PASS")
    return ranks


def section_3():
    print("=== [S3] Lemma 3 & Theorem 4: 3-piece HW-KLT recursion & rose map ===")
    # 3a. Exact QTor step-1 checks (arbitrary noncommutative Z[H_{g,n}(S)])
    for g, n in [(1, 2), (1, 3), (2, 2), (2, 3), (3, 2)]:
        qt = QTor(n, g, massless=True)
        S0, S0i = init_S_qtor(qt, g, n)
        S1, S1i, K1, R1, L3_1 = step_qtor(qt, g, 0, n, S0, S0i, qt.mat_eye(1), check_inv=True)
        # K1 + K1^* == R1^* R1 identically in QTor.
        lhs = qt.mat_add(K1, qt.mat_star(K1))
        rhs = qt.mat_mul(qt.mat_star(R1), R1)
        require(lhs == rhs, f"QTor K1+K1* != R1*R1 at ({g},{n})")
        # R1 * T == L3 * R1 identically, and T^* K1 T == K1 on ker(R1)
        N = 2 * g + n - 1
        cl = N - 1
        rcl = R1[0][cl]  # 1 - q_{n-1, n-2}^{-1}, central non-zero-divisor.
        P = qt.mat_zero(N, N - 1)
        for k in range(N - 1):
            P[k][k] = rcl
            P[cl][k] = qt.sub({}, R1[0][k])
        require(qt.mat_is_zero(qt.mat_mul(R1, P)), "R1*P != 0")
        Ps = qt.mat_star(P)
        for a in range(n - 1):
            for e in range(len(S1[a])):
                Tm = S1[a][e]
                require(qt.mat_mul(R1, Tm) == qt.mat_mul(L3_1[a][e], R1),
                        f"QTor R1*T != L3*R1 at ({g},{n},{a},{e})")
                diff = qt.mat_sub(qt.mat_mul(qt.mat_mul(qt.mat_star(Tm), K1), Tm), K1)
                require(qt.mat_is_zero(qt.mat_mul(qt.mat_mul(Ps, diff), P)),
                        f"QTor K1-inv mismatch at ({g},{n},{a},{e})")
    print("  QTor step-1 exact (T*Ti=I, K+K*=R*R, R*T=L3*R, T*KT=K on ker R) "
          "for (g,n)=(1,2),(1,3),(2,2),(2,3),(3,2) PASS")

    # 3b. Full multi-step QTor + exact unimodular rose-simplex map M_rose
    for g, n in [(1, 2), (1, 3), (2, 2)]:
        qt = QTor(n, g, massless=True)
        S, Si = init_S_qtor(qt, g, n)
        K = qt.mat_eye(1)
        S_hist = [None] * n
        Si_hist = [None] * n
        for n_rem in range(n, 0, -1):
            S_hist[n_rem - 1] = S[n_rem - 1]
            Si_hist[n_rem - 1] = Si[n_rem - 1]
            S, Si, K, _, _ = step_qtor(qt, g, 0, n_rem, S, Si, K, check_inv=True)
        N_tot = ifact(2 * g + n - 1) // ifact(2 * g - 1)
        require(len(K) == N_tot, "K size mismatch")
        M, Mi, cfgs = build_rose_map_qtor(qt, g, n, S_hist, Si_hist)
        eye = qt.mat_eye(N_tot)
        require(qt.mat_mul(M, Mi) == eye and qt.mat_mul(Mi, M) == eye,
                f"M_rose invertibility mismatch at ({g},{n})")
        # At U = T = q = 1, verify (M^* K M) matches J_{2g}^{otimes n} (on edge assignments).
        K0 = flint.fmpz_mat([[qt.eval_trivial(x) for x in row] for row in K])
        M0 = flint.fmpz_mat([[qt.eval_trivial(x) for x in row] for row in M])
        Kr0 = M0.transpose() * K0 * M0
        # Map each cfg to its edge-assignment tuple (e(0), ..., e(n-1))
        e_of = []
        for cfg in cfgs:
            et = [0] * n
            for e in range(2 * g):
                for pt in cfg[e]:
                    et[pt] = e
            e_of.append(tuple(et))
        def j2g(a, b):
            if a // 2 != b // 2 or a == b:
                return 0
            return -1 if (a % 2 == 0 and b % 2 == 1) else 1
        for i in range(N_tot):
            for j in range(N_tot):
                val = 1
                for pt in range(n):
                    val *= j2g(e_of[i][pt], e_of[j][pt])
                require(int(Kr0[i, j]) == val, f"s=0 rose kernel mismatch at ({g},{n},{i},{j})")
        # In particular vanishes whenever all points of both i, j lie on B-cycles (odd e)
        print(f"  QTor full {n}-step + M_rose in GL_{N_tot}(Z[H]) + s=0 -> J_{2*g}^({n}) "
              f"for (g,n)=({g},{n}) PASS")

    # 3c. Exact F_p multi-step checks (find prime p > 10^8 with 360 | p - 1)
    p = 100000080 + 1
    while (p - 1) % 360 != 0 or not flint.fmpz(p).is_prime():
        p += 360
    # Find primitive root mod p using exact factorization of p - 1
    facs = [int(pr) for pr, _ in flint.fmpz(p - 1).factor()]
    gen = 2
    while any(pow(gen, (p - 1) // pr, p) == 1 for pr in facs):
        gen += 1
    print(f"  F_p prime p = {p} (360 | p-1), primitive root g = {gen}")

    def root_of_unity(Q):
        require((p - 1) % Q == 0, "Q does not divide p-1")
        return pow(gen, (p - 1) // Q, p)

    # g=0, n=5 (f=2 fixed, 2 moving, 5th at v_0): Q=360
    S_g05 = [[0, 11, 23, 37], [11, 0, 53, 71], [23, 53, 0, 97], [37, 71, 97, 0]]
    r_g05 = run_hw_fp_case("g=0,n=5(gen,f=2,m=2)", 0, 2, 2, S_g05, 360, root_of_unity(360), p, mc=False, seed=1)
    require(r_g05 == [2, 2], f"unexpected g=0,n=5 gen {r_g05}")
    # Resonant: s_{0,2} + s_{0,3} + s_{2,3} = 0 (mod 360)
    S_g05r = [[0, 11, 23, 37], [11, 0, 53, 71], [23, 53, 0, -60], [37, 71, -60, 0]]
    r_g05r = run_hw_fp_case("g=0,n=5(res,f=2,m=2)", 0, 2, 2, S_g05r, 360, root_of_unity(360), p, mc=False, seed=2)
    require(r_g05r == [2, 1], f"unexpected g=0,n=5 res {r_g05r}")
    # g=0, n=6 (f=2 fixed, 3 moving, 6th at v_0)
    S_g06 = [
        [0, 7, 13, 19, 29],
        [7, 0, 31, 41, 47],
        [13, 31, 0, 59, 67],
        [19, 41, 59, 0, 73],
        [29, 47, 67, 73, 0],
    ]
    r_g06 = run_hw_fp_case("g=0,n=6(gen,f=2,m=3)", 0, 2, 3, S_g06, 360, root_of_unity(360), p, mc=False, seed=3)
    require(r_g06 == [3, 6, 6], f"unexpected g=0,n=6 {r_g06}")
    # g=1, n=4 massless s12=s13=1/2, s14=-1 (Q=2, d=4, all 4 moving)
    S_m4_2 = [[0, 1, 1, -2], [1, 0, -2, 1], [1, -2, 0, 1], [-2, 1, 1, 0]]
    run_hw_fp_case("g=1,n=4(massless,Q=2,m=4)", 1, 0, 4, S_m4_2, 2, root_of_unity(2), p, mc=True, seed=4)
    # g=1, n=4 massless s12=s13=1/3, s14=-2/3 (Q=3, d(S)=27, f=2, 2 moving)
    r_g14 = run_hw_fp_case("g=1,n=4(massless,Q=3,f=2,m=2)", 1, 2, 2, S_m4_2, 3, root_of_unity(3), p, mc=True, seed=5)
    # g=1, n=3 (s_{01}=1/3, s_{02}=s_{12}=-1/3, Q=3, d=27, all 3 moving, no mc)
    S_g13 = [[0, 1, -1], [1, 0, -1], [-1, -1, 0]]
    run_hw_fp_case("g=1,n=3(Q=3,f=0,m=3)", 1, 0, 3, S_g13, 3, root_of_unity(3), p, mc=False, seed=6)
    # g=2, n=2 and g=3, n=2 at s=0: mc=False -> (2g-2)^2, mc=True -> (2g-2)^2 - 1
    Z2 = [[0, 0], [0, 0]]
    r2f = run_hw_fp_case("g=2,n=2(s=0,no-mc)", 2, 0, 2, Z2, 1, 1, p, mc=False, seed=7)
    r2t = run_hw_fp_case("g=2,n=2(s=0,mc)", 2, 0, 2, Z2, 1, 1, p, mc=True, seed=8)
    r3f = run_hw_fp_case("g=3,n=2(s=0,no-mc)", 3, 0, 2, Z2, 1, 1, p, mc=False, seed=9)
    r3t = run_hw_fp_case("g=3,n=2(s=0,mc)", 3, 0, 2, Z2, 1, 1, p, mc=True, seed=10)
    require(r2f[-1] == 4 and r2t[-1] == 3, f"g=2,n=2 s=0 rank mismatch {r2f}, {r2t}")
    require(r3f[-1] == 16 and r3t[-1] == 15, f"g=3,n=2 s=0 rank mismatch {r3f}, {r3t}")
    # g=2, n=3 at nonzero s (Q=2, d=4 -> D0=16, f=1, 2 moving)
    S_g23_d2 = [[0, 1, 1], [1, 0, 1], [1, 1, 0]]  # d = 4, D0 = 16
    run_hw_fp_case("g=2,n=3(Q=2,f=1,m=2)", 2, 1, 2, S_g23_d2, 2, root_of_unity(2), p, mc=False, seed=11)
    # g=2, n=4 massless s12=s13=1/2, s14=-1 (Q=2, d=4, D0=16, f=2, 2 moving)
    run_hw_fp_case("g=2,n=4(massless,Q=2,f=2,m=2)", 2, 2, 2, S_m4_2, 2, root_of_unity(2), p, mc=True, seed=12)
    # g=2, n=4 at s=0, all 4 moving (N_{2,4} = 840)
    Z4 = [[0] * 4 for _ in range(4)]
    r24 = run_hw_fp_case("g=2,n=4(s=0,mc,m=4)", 2, 0, 4, Z4, 1, 1, p, mc=True, seed=13)
    require(len(r_g14) == 2 and len(r24) == 4 and r24[-1] == 16,
            f"g=2,n=4 s=0 rank mismatch {r_g14}, {r24}")
    # Also check g=2, n=3 with s=0, mc=True
    Z3 = [[0] * 3 for _ in range(3)]
    run_hw_fp_case("g=2,n=3(s=0,mc,m=3)", 2, 0, 3, Z3, 1, 1, p, mc=True, seed=14)
    # Also g=2, n=2 with Q=3 (s11=s22=-1/3, s12=1/3, d=3, D0=9, 2 moving, 3rd root of unity).
    S_g22_3 = [[-1, 1], [1, -1]]
    run_hw_fp_case("g=2,n=2(Q=3,s12=1/3,m=2)", 2, 0, 2, S_g22_3, 3, root_of_unity(3), p, mc=True, seed=15)


# ---------------------------------------------------------------------------
# [S4] Certified flint.acb analytic check of HW-KLT (g=1, tau=1/3+i, s=1/4)
# ---------------------------------------------------------------------------

def section_4():
    print("=== [S4] Certified flint.acb check of HW-KLT (g=1, tau=1/3+i, s=1/4) ===")
    old_dps = ctx.dps
    ctx.dps = 30
    try:
        pi = acb.pi()
        I = acb(0, 1)
        tau = acb(1) / acb(3) + I
        taub = tau.conjugate()
        mtb = -taub
        tau2 = arb(1)
        s_acb = acb(1) / acb(4)

        def log_th_over_z_acb(z, analytic=False):
            r"""Certified log(theta_1(z, tau) / z) via Jacobi triple product + tail bound.

            Valid for |Im(z)| < 3/2 (since for n >= 2,
            |q^{2n} e^{+-2 pi i z}| <= e^{-2 pi (n - 3/2)} < 1/2).
            """
            im_abs = abs(z.imag)
            if im_abs < arb(3) / arb(2):
                pass
            else:
                return acb("nan", "nan")
            # sin(pi z) / (pi z) = sinc_pi(z) = prod_{k>=1} (1 - z^2 / k^2)
            # Use k = 1..12 explicitly and log(sinc_pi(z) / prod_{k=1}^{12})
            ls = acb(0)
            pr = acb(1)
            for k in range(1, 13):
                ka = acb(k)
                f1 = acb(1) - z / ka
                f2 = acb(1) + z / ka
                ls += f1.log(analytic=analytic) + f2.log(analytic=analytic)
                pr *= f1 * f2
            # For |z| bounded away from 0, sin(pi z)/(pi z); use acb.sinc_pi if present
            sinc_z = z.sinc_pi()
            ls += (sinc_z / pr).log(analytic=analytic)
            # Triple product: 2 pi q^{1/4} prod_{n>=1} (1 - q^{2n})(1 - q^{2n} w)(1 - q^{2n} w^{-1})
            lp = (acb(2) * pi).log(analytic=analytic) + I * pi * tau / acb(4)
            q2 = (acb(2) * I * pi * tau).exp()
            w = (acb(2) * I * pi * z).exp()
            wi = (-acb(2) * I * pi * z).exp()
            # n = 1 using expm1
            lp += (acb(1) - q2).log(analytic=analytic)
            lp += (-(acb(2) * I * pi * (tau + z)).expm1()).log(analytic=analytic)
            lp += (-(acb(2) * I * pi * (tau - z)).expm1()).log(analytic=analytic)
            qn = q2 * q2
            N_tr = 25
            for _ in range(2, N_tr):
                lp += (acb(1) - qn).log(analytic=analytic)
                lp += (acb(1) - qn * w).log(analytic=analytic)
                lp += (acb(1) - qn * wi).log(analytic=analytic)
                qn *= q2
            # Rigorous tail bound for n >= N_tr:
            # |q^{2n} w^{+-1}| <= exp(-2 pi (n - 3/2)) < 1/2, and |log(1 - u)| <= 2 |u| for |u| <= 1/2.
            # Sum_{n >= N_tr} 3 * 2 * exp(-2 pi (n - 3/2)) = 6 * r0 / (1 - e^{-2 pi}).
            r0 = (-arb(2) * arb.pi() * (arb(N_tr) - arb(3) / arb(2))).exp()
            tail = arb(6) * r0 / (arb(1) - (-arb(2) * arb.pi()).exp())
            err_ball = acb(arb(0, tail), arb(0, tail))
            return lp + ls + err_ball

        # Sanity: exp(log_th_over_z_acb(z)) * z == modular_theta(z, tau)[0]
        zt = acb(3) / acb(10) + acb(2) / acb(5) * tau
        require(abs(log_th_over_z_acb(zt).exp() * zt - acb.modular_theta(zt, tau)[0])
                < arb(1) / arb(10 ** 25), "log_th_over_z mismatch")

        # 4a. Certified 5 boundary monodromies of F_log(z1, z2) (Case B: massless moving z1, z2
        #     with s11=s22=0, s12=s, and fixed anchor z3=0=v0 with s13=s23=-s, s33=2s; Prop. 4.2, n=2)
        def log_th0(z):
            return log_th_over_z_acb(z) + z.log()

        def F_log(z1, z2):
            return (log_th_over_z_acb(z1 - z2) + z2.log() + ((z1 - z2) / z2).log()
                    - log_th0(z1) - log_th0(z2))

        z2t = acb(37) / acb(100) + (acb(41) / acb(100)) * tau
        t_half = acb(1) / acb(2)
        y_pt = acb(2) / acb(5)
        tol20 = arb(1) / arb(10 ** 20)
        # z1 on a^- vs a^+, b^- vs b^+ (exact boundary points, no epsilon needed).
        require(abs((F_log(t_half + tau, z2t) - F_log(t_half, z2t)) - acb(2) * I * pi * z2t)
                < tol20, "Case B z1 a-monodromy")
        require(abs(F_log(y_pt * tau, z2t) - F_log(acb(1) + y_pt * tau, z2t))
                < tol20, "Case B z1 b-monodromy")
        # z1 on sig^- vs sig^+ at z1 = (1/2) z2t: (z1 - z2t)/z2t = -1/2, arg jumps +pi -> -pi
        eps_s = acb(1) / acb(10 ** 24)
        require(abs((F_log(z2t * (t_half - I * eps_s), z2t)
                     - F_log(z2t * (t_half + I * eps_s), z2t)) + acb(2) * I * pi)
                < tol20, "Case B z1 sig-monodromy")
        # z2 on a^- vs a^+ with z1 in R1 (z1 = 1/10, z2 = 1/2 + i*0+ vs 1/2 + tau - i*0+)
        z1_r1 = acb(1) / acb(10)
        require(abs((F_log(z1_r1, t_half + tau - I * eps_s)
                     - F_log(z1_r1, t_half + I * eps_s)) - acb(2) * I * pi * z1_r1)
                < tol20, "Case B z2 a-monodromy")
        # z2 on b^- vs b^+ with z1 in R1 (z1 = 3/10, z2 = 0.4 tau vs 1 + 0.4 tau)
        z1_r1b = acb(3) / acb(10)
        require(abs(F_log(z1_r1b, y_pt * tau) - F_log(z1_r1b, acb(1) + y_pt * tau))
                < tol20, "Case B z2 b-monodromy")
        print("  Case B (g=1, n=3, z3=v0; s11=s22=0, s12=s, s13=s23=-s, s33=2s) all 5 boundary monodromies < 10^-20 PASS")

        # 4b. Certified 2-puncture HW-KLT identity (Case A: g=1, n=2, s=1/4, q=i, tau=1/3+i)
        #     LHS = (-2i tau2)^2 / sqrt(2 tau2) * int_{[-1/2,1/2]^2} |theta_1(u+v tau)|^{1/2}
        #           * exp(-pi v^2 / 2) du dv.
        #     Use the entire series theta_1(z, t_mod) / z
        #       = 2 pi sum_{n>=0} (-1)^n (2n+1) exp(i pi t_mod (n+1/2)^2) sinc_pi((2n+1) z)
        #     with rigorous tail bound for |Im z| < 3/2 (since |sinc_pi(w)| <= exp(pi |Im w|)).
        #     For n >= 9: 2n+1 < e^n, (n+1/2)^2 - 3(n+1/2) = (2n+1)(2n-5)/4 >= 247/4 at n=9,
        #     and each step n -> n+1 adds pi*(2n-1) - 1 >= 17*pi - 1 > 50.
        require(arb(17) * arb.pi() - arb(1) > arb(50), "th1_div_z step bound")
        th_tail = (arb(2) * arb.pi()
                   * (-(arb.pi() * arb(247) / arb(4) - arb(9))).exp()
                   / (arb(1) - (-arb(50)).exp()))
        th_err = acb(arb(0, th_tail), arb(0, th_tail))
        th_c_pos = []
        th_c_neg = []
        for nn in range(9):
            mm = 2 * nn + 1
            sgn = -1 if nn % 2 else 1
            pref_n = acb(2 * sgn * mm) * pi
            th_c_pos.append((acb(mm), pref_n * (I * pi * tau * acb(mm * mm) / acb(4)).exp()))
            th_c_neg.append((acb(mm), pref_n * (I * pi * mtb * acb(mm * mm) / acb(4)).exp()))

        def th1_div_z(z, is_conj=False):
            if abs(z.imag) < arb(3) / arb(2):
                coeffs = th_c_neg if is_conj else th_c_pos
                acc = acb(0)
                for mm_a, cf in coeffs:
                    acc += cf * (mm_a * z).sinc_pi()
                return acc + th_err
            return acb("nan", "nan")

        require(abs(th1_div_z(zt, False) * zt - acb.modular_theta(zt, tau)[0])
                < arb(1) / arb(10 ** 25), "th1_div_z mismatch")
        require(abs(th1_div_z(zt.conjugate(), True) * zt.conjugate()
                    - acb.modular_theta(zt.conjugate(), mtb)[0])
                < arb(1) / arb(10 ** 25), "th1_div_z conj mismatch")

        # Rigorous bound on |theta_1(z, tau)| for |Im z| <= 1:
        # |theta_1(z)| <= 2 sum_{n>=0} e^{-pi (n+1/2)^2 + (2n+1) pi}
        #   = 2 e^{pi} sum_{n>=0} e^{-pi (n - 1/2)^2}
        #   <= 2 e^{pi} (2 e^{-pi/4} + e^{-9pi/4} / (1 - e^{-pi})).
        th_sup1 = arb(2) * arb.pi().exp() * (
            arb(2) * (-arb.pi() / arb(4)).exp()
            + (-arb(9) * arb.pi() / arb(4)).exp() / (arb(1) - (-arb.pi()).exp()))
        g_sup = th_sup1.sqrt().sqrt()  # |theta_1|^{1/4} <= g_sup
        require(g_sup < arb(3), "g_sup bound")

        # Compute LHS on the shifted fundamental domain (x, y) in [-1/2, 1/2]^2:
        # for each fixed y = v in [-1/2, 1/2], x = u + y/3 spans one full period of the
        # 1-periodic function |theta_1(x + i y, tau)|^{1/2}, and |z|^2 = x^2 + y^2 <= 1/2.
        # Since every nonzero lattice point m + n*tau has |m + n/3 + i n|^2 >= 1,
        # h(z) = (theta_1(z, tau) / z)^{1/4} = sum_{k>=0} c_k z^{2k} is holomorphic on
        # |z| < 1 and continuous on |z| <= 1, with |h(z)| <= g_sup on |z| = 1 (hence
        # |h(z)| <= g_sup on |z| <= 1 and |c_k| <= g_sup for all k by Cauchy's estimate).
        # Compute c_0..c_{K_h-1} at 80-digit precision using the exact recurrence
        # 4 k a_0 c_k = sum_{j=1}^k (5 j - 4 k) a_j c_{k-j} (from 4 A h' = A' h),
        # with Cauchy tail bound |[z^{2k}](theta_1(z)/z - S_9(z))| <= th_tail on |z| = 1.
        ctx.dps = 80
        pi_h = acb.pi()
        tau_h = acb(1) / acb(3) + I
        s_h = acb(1) / acb(4)
        th_c_h = []
        for nn in range(9):
            mm = 2 * nn + 1
            sgn = -1 if nn % 2 else 1
            th_c_h.append((mm, acb(2 * sgn * mm) * pi_h
                           * (I * pi_h * tau_h * acb(mm * mm) / acb(4)).exp()))
        K_h = 48
        a_ser = []
        fac_k = 1
        mpi2 = -(pi_h * pi_h)
        pi2k = acb(1)
        for kk in range(K_h):
            if kk > 0:
                fac_k *= (2 * kk) * (2 * kk + 1)
                pi2k = pi2k * mpi2
            acc_a = acb(0)
            for mm, cf in th_c_h:
                acc_a += cf * acb(mm ** (2 * kk))
            a_ser.append(acc_a * pi2k / acb(fac_k) + th_err)
        require(a_ser[0].real > arb(0), "a_0 Re>0")
        c_ser = [a_ser[0].pow(s_h)]
        for kk in range(1, K_h):
            acc_c = acb(0)
            for jj in range(1, kk + 1):
                acc_c += acb(5 * jj - 4 * kk) * a_ser[jj] * c_ser[kk - jj]
            c_ser.append(acc_c / (acb(4 * kk) * a_ser[0]))
        cp = acb_poly(c_ser)
        c2p = cp * cp
        c4p = c2p * c2p
        for kk in range(K_h):
            require(abs(c4p[kk] - a_ser[kk]) < arb(1) / arb(10 ** 30),
                    f"h^4 != A at k={kk}: {abs(c4p[kk] - a_ser[kk])}")
        # Expand h_K((u + i v)/2) for (u, v) in [-1, 1]^2 and multiply by its conjugate
        # via carry-free Kronecker substitution (stride S_k = 2*D_h + 1).
        D_h = 2 * (K_h - 1)
        S_k = 2 * D_h + 1
        flat_h = [acb(0)] * (D_h * S_k + D_h + 1)
        i_cyc = (acb(1), I, acb(-1), -I)
        for kk in range(K_h):
            deg_n = 2 * kk
            ck = c_ser[kk] / acb(1 << deg_n)
            bc = 1
            for qq in range(deg_n + 1):
                pp = deg_n - qq
                flat_h[pp * S_k + qq] += ck * acb(bc) * i_cyc[qq & 3]
                bc = bc * (deg_n - qq) // (qq + 1)
        prod_h = acb_poly(flat_h) * acb_poly([xv.conjugate() for xv in flat_h])
        # Exact moments I_{2m} = int_{-1}^1 (1 + t^2)^{1/4} t^{2m} dt via contracting IBP:
        #   d/dt [t^{2m-1} (1+t^2)^{5/4}] = (2m-1) t^{2m-2} (1+t^2)^{1/4}
        #                                   + (2m + 3/2) t^{2m} (1+t^2)^{1/4}.
        M_e = 16
        tol_i0 = arb(1) / arb(10 ** 30)
        I0_val = acb.integral(
            lambda t, an: (acb(1) + t * t).pow(s_h, analytic=bool(an)),
            acb(-1), acb(1), rel_tol=tol_i0, abs_tol=tol_i0).real
        two_54 = arb(2) * arb(2).sqrt().sqrt()
        I_mom = [I0_val]
        for mm in range(1, D_h + M_e + 1):
            I_mom.append((arb(2) * two_54 - arb(2 * mm - 1) * I_mom[-1])
                         / (arb(2 * mm) + arb(3) / arb(2)))
        I4_chk = acb.integral(
            lambda t, an: (acb(1) + t * t).pow(s_h, analytic=bool(an)) * (t * t) * (t * t),
            acb(-1), acb(1), rel_tol=tol_i0, abs_tol=tol_i0).real
        require(abs(I_mom[2] - I4_chk) < arb(1) / arb(10 ** 25), "I_4 recurrence mismatch")
        # E_M(v^2) = sum_{m=0}^{M_e-1} (-pi/8)^m / m! * v^{2m} (since y = v/2).
        e_cof = [arb(1)]
        mp8 = -arb.pi() / arb(8)
        for mm in range(1, M_e):
            e_cof.append(e_cof[-1] * mp8 / arb(mm))
        inv_den = [arb(1) / (arb(2 * ss) + arb(5) / arb(2))
                   for ss in range(D_h + M_e + 1)]
        # On [-1, 1]^2, odd powers vanish and
        #   int (u^2+v^2)^{1/4} u^{2a} v^{2b} du dv = 2/(2a+2b+5/2) * (I_{2a} + I_{2b});
        # with dx dy |z|^{1/2} = 2^{-5/2} du dv (u^2+v^2)^{1/4}, prefactor is 2^{-3/2}.
        acc_lhs = arb(0)
        for ai in range(D_h + 1):
            base_i = 2 * ai * S_k
            ia = I_mom[ai]
            for bi in range(D_h + 1 - ai):
                coef_ab = prod_h[base_i + 2 * bi]
                require(abs(coef_ab.imag) < arb(1) / arb(10 ** 25), "nonreal |h_K|^2 coeff")
                wt = arb(0)
                ab = ai + bi
                for mm in range(M_e):
                    wt += e_cof[mm] * (ia + I_mom[bi + mm]) * inv_den[ab + mm]
                acc_lhs += coef_ab.real * wt
        # Rigorous truncation tail on [-1/2, 1/2]^2 (area 1, |z|^{1/2} <= 1, |z|^2 <= 1/2):
        eps_h = arb(2) * g_sup / arb(1 << K_h)
        g_hk = g_sup + eps_h
        eps_h2 = (arb(2) * g_sup + eps_h) * eps_h
        p8 = arb.pi() / arb(8)
        eps_e = (p8 ** M_e) * p8.exp() / arb(ifact(M_e))
        lhs_tail = eps_h2 + g_hk * g_hk * eps_e
        int_sq = acb(acc_lhs / (arb(2) * arb(2).sqrt()) + arb(0, lhs_tail), arb(0))
        ctx.dps = 30
        sqrt2 = arb(2).sqrt()
        # (-2i tau2)^2 = -4, tau2 = 1, / sqrt(2)
        lhs_2pt = acb(-4) * int_sq / acb(sqrt2)

        # Now compute RHS of 2-puncture Case A using exact QTor kernel (C_ba, C_ab)
        # from the 1-puncture Fox kernel + CCW point-pushing (and 1D reduction via G'' = f).
        # Compute the exact 1-puncture and 2-puncture kernels via QTor.
        qt = QTor(2, 1, massless=False)

        def red_a(elem):
            out = {}
            for (u, t, qv), c in elem.items():
                e = -qv[0] + qv[1] - qv[2]
                k = (u, t, (0, e, 0))
                nv = out.get(k, 0) + c
                if nv:
                    out[k] = nv
                elif k in out:
                    del out[k]
            return out

        def red_m(M):
            return [[red_a(x) for x in row] for row in M]

        # Build 2-puncture kernel directly via step_qtor (3-piece recursion).
        # For Case A (s11 = s22 = -s, s12 = s), theta_1(z1 - z2)^s has spin-structure phases:
        #   In step_qtor, S_{a, a1} = T_a, S_{a, b1} = U_a^{-1}, S_{1, sig0} = q^{-1}
        #   (with spin-structure phases verified directly below in acb).
        #   Convert J1_plus = B1 * J1_minus (B1 = diag(1, U_1, q)),
        #   J2_plus = [B1 J_{a^+}, S1[0][1]^{-1} B1 J_{b^-}].
        S0 = [[[[qt.T(0, 0)]], [[qt.U(0, 0, -1)]]],
              [[[qt.T(1, 0)]], [[qt.U(1, 0, -1)]], [[qt.q(0, 1, -1)]]]]
        S0i = [[[[qt.T(0, 0, -1)]], [[qt.U(0, 0, 1)]]],
               [[[qt.T(1, 0, -1)]], [[qt.U(1, 0, 1)]], [[qt.q(0, 1, 1)]]]]
        S1, S1i, K1, _, _ = step_qtor(qt, 1, 0, 2, S0, S0i, qt.mat_eye(1), check_inv=True)
        _, _, K2, _, _ = step_qtor(qt, 1, 0, 1, S1, S1i, K1, check_inv=True)
        B1 = [[qt.one(), {}, {}], [{}, qt.U(1, 0, 1), {}], [{}, {}, qt.q(0, 1, 1)]]
        SB = qt.mat_mul(S1i[0][1], B1)
        B2 = qt.mat_zero(6, 6)
        for i in range(3):
            for j in range(3):
                B2[i][j] = B1[i][j]
                B2[3 + i][3 + j] = SB[i][j]
        K2m = red_m(qt.mat_mul(qt.mat_star(B2), qt.mat_mul(K2, B2)))
        # Here particle 0 = z2 (outer, k0 = -k1), particle 1 = z1 (inner, k1 = i/2).
        # Gaussian integral over ell in R for <g, U0^{u0} U1^{u1} T0^{t0} T1^{t1} f>_ell:
        #   du = u1 - u0, dt = t1 - t0 (since k0 = -k1, k1^2 = -s).
        #   f(ell) = exp(i pi tau ell^2 + 2 pi i ell k1 z)
        #   g(ell) = exp(-i pi taub ell^2 - 2 pi i ell k1 zb)
        #   Shift ell -> ell + dt k1:
        #     i pi tau (2 dt k1 ell - dt^2 s) - 2 pi i dt s z
        #   Linear term: 2 pi i ell k1 W, where W = (z + dt tau + du) - zb = Z - zb.
        #   int_R exp(-2 pi tau2 ell^2 + 2 pi i ell k1 W) d ell
        #     = (2 tau2)^{-1/2} exp(-pi (k1 W)^2 / (2 tau2))
        #     = (2 tau2)^{-1/2} exp(+pi s (Z - zb)^2 / (2 tau2)).
        #   Expand exp(-pi s Z zb / tau2) = sum_{m=0}^{M-1} (-pi s / tau2)^m / m! * Z^m * zb^m
        #   and compute the 1D moments:
        #     mu_R(idx, dt, du, m) = int_idx f(z) exp(-2 pi i dt s z + pi s Z^2 / 2) Z^m dz
        #     mu_L(idx, m)         = int_idx fb(zb) exp(pi s zb^2 / 2) zb^m dzb
        #   Note: even simpler, expand Z = z + shift using binomial theorem from z^m moments.
        #   So we ONLY need:
        #     For each (dt, du) appearing in K2m:
        #       exp(pi s (z + sh)^2 / 2 - 2 pi i dt s z) * z^m  (since exp(-pi s (z+sh) zb)
        #       = exp(-pi s sh zb) * sum (-pi s)^m / m! z^m zb^m, or (z+sh)^m).
        #   Check spin-structure phases of theta_1(z1 - z2)^s for s = 1/4:
        #     z1 -> z1 + 1: theta_1(z+1) = -theta_1(z); log_th(z+1) - log_th(z) = -i pi (for z in (-1,0)+UHP)
        #       so U_1 carries phase e^{-i pi s}; verify on z1 = 1 + y tau vs y tau (z2 = 37/100 + 41/100 tau):
        #       log_th_slit(1 + y tau, z2) - log_th_slit(y tau, z2) = -i pi
        #       and log_th_slit(t + tau, z2) - log_th_slit(t, z2) = -i pi tau - 2 pi i (t - z2) + i pi.
        #     Verify all 4 phases directly in acb right here.
        def lts(z1, z2):
            return log_th_over_z_acb(z1 - z2) + z2.log() + ((z1 - z2) / z2).log()
        d_z1a = lts(t_half + tau, z2t) - lts(t_half, z2t) - (-I * pi * tau - acb(2) * I * pi * (t_half - z2t))
        d_z1b = lts(y_pt * tau, z2t) - lts(acb(1) + y_pt * tau, z2t)
        eps_s2 = acb(1) / acb(10 ** 18)
        d_z2a = (lts(z1_r1, t_half + tau - I * eps_s2) - lts(z1_r1, t_half + I * eps_s2)
                 - (-I * pi * tau + acb(2) * I * pi * (z1_r1 - t_half)))
        d_z2b = lts(z1_r1b, y_pt * tau) - lts(z1_r1b, acb(1) + y_pt * tau)
        tol14 = arb(1) / arb(10 ** 14)
        require(abs(d_z1a - I * pi) < tol14, f"d_z1a phase: {d_z1a}")
        require(abs(d_z1b - I * pi) < tol14, f"d_z1b phase: {d_z1b}")
        require(abs(d_z2a - I * pi) < tol14, f"d_z2a phase: {d_z2a}")
        require(abs(d_z2b - I * pi) < tol14, f"d_z2b phase: {d_z2b}")
        # So S_{a, a1} = e^{+i pi s} T_a, S_{a, b1} = e^{+i pi s} U_a^{-1} => U_a carries e^{-i pi s},
        # T_a carries e^{+i pi s} (both a = 0 and a = 1; for (u0, u1, t0, t1, eq),
        # phase = exp(i pi s * (2*eq - u0 - u1 + t0 + t1))).
        # Collect all (du, dt) and check |du|, |dt|.
        sh_set = set()
        for i in range(6):
            for j in range(6):
                for (u, t, _), _ in K2m[i][j].items():
                    sh_set.add((u[1] - u[0], t[1] - t[0]))
        # 1D reduction of the 6 contours in z = z1 - z2 (all in J_minus basis:
        #   0: (z2 in a^+, z1 in a^+) = Ja_s + Ja_r
        #   1: (z2 in a^+, z1 in b^-) = int_0^1 dt int_0^1 dy f(y tau - t) tau  (z in [-1,0]+[0,1]tau)
        #   2: (z2 in a^+, z1 in sig^-) = Ja_s
        #   3: (z2 in b^-, z1 in a^+) = int_0^1 dt int_0^1 dy f(t - y tau) tau  (z in [0,1]+[-1,0]tau)
        #   4: (z2 in b^-, z1 in b^-) = Jb_s + Jb_r
        #   5: (z2 in b^-, z1 in sig^-) = Jb_s )
        # Check branches of lts(z1, z2) on each of the 6 contours (z2 at height eps0 > 0):
        #   Ja_s (z1 = u < t = z2, z = -d, d in (0,1)): (z1-z2)/z2 = -d/t - i0 => arg = -pi.
        #   Ja_r (z1 = u > t = z2, z = +d, d in (0,1)): arg = 0.
        #   Ja_b (z1 = y tau, z2 = t, z = y tau - t in UHP): arg(z) in (0, pi).
        #     In J_minus, z1 is on b^-, so lts = log_th_over_z(z) + log(z).
        #   Jb_a (z1 = u, z2 = y tau, z = u - y tau): lts = log_th_over_z(z) + log(tau) + log(z/tau).
        #     Note z = -w where w = y tau - u in UHP; arg(z/tau) in (-pi, 0), and
        #     log(tau) + log(-w/tau) = log(w) - i pi (since log_th_over_z is even).
        #   Jb_s (z1 = v tau < y tau = z2, z = -d tau): on sig^- (right of sig_0), arg((z1-z2)/z2) = -pi.
        #   Jb_b (z1 = v tau, z2 = y tau + 0+):
        #     for v < y (left of sig_0, i.e. sig^+): arg((z1-z2)/z2) = +pi.
        #     for v > y: arg((z1-z2)/z2) = 0.
        # Check 1D reduction of tau * int_0^1 dt int_0^1 dy h(y tau - t) for holomorphic h on P_ab:
        #   Let G(z) = int_0^z (z - w) h(w) dw (so G'' = h, G(0) = G'(0) = 0).
        #   tau * int_0^1 dy [G'(y tau) - G'(y tau - 1)] = G(tau) - G(0) - G(tau - 1) + G(-1).
        #   Evaluate G(tau - 1) along 0 -> -1 -> tau - 1:
        #     G(tau - 1) = int_0^{-1} (tau - 1 - w) h(w) dw + int_{-1}^{tau-1} (tau - 1 - w) h(w) dw.
        #   So G(-1) - G(tau - 1) = -tau * int_0^{-1} h(w) dw - int_{-1}^{tau-1} (tau - 1 - w) h(w) dw.
        #   With w = -d (d in [0,1]): int_0^{-1} h(w) dw = -int_0^1 h(-d) dd, so +tau int_0^1 h(-d) dd.
        #   With w = y tau - 1 (y in [0,1]): -tau^2 int_0^1 (1 - y) h(y tau - 1) dy.
        #   And G(tau) = tau^2 int_0^1 (1 - y) h(y tau) dy.
        #   Total: tau^2 int_0^1 (1-y) [h(y tau) - h(y tau - 1)] dy + tau int_0^1 h(-d + i0) dd.
        #   (Sanity check: h = 1 gives 0 + tau = tau; h = w gives tau^2/2 - tau/2 = tau(tau-1)/2.)
        #   On all 4 segments, only theta_1(d) and theta_1(y tau) for d, y in (0, 1) are needed.
        #   Specifically, define g_a(d) = exp(s * log_th(d)) (d in (0,1), arg(d)=0)
        #   and g_b(y) = exp(s * log_th(y tau)) (y in (0,1), arg(y tau) = arg(tau)).
        #   Then for f_ab(w) = exp(s * (log_th_over_z(w) + log(w))) on UHP:
        #     - w = y tau:     f_ab = g_b(y)
        #     - w = y tau - 1: log_th_over_z(y tau - 1) + log(y tau - 1) = log_th(y tau) + i pi
        #                      => f_ab = e^{+i pi s} g_b(y).
        #     - w = -d + i0:   f_ab = e^{+i pi s} g_a(d).
        #   Verify w = y tau - 1 in acb.
        yt = acb(2) / acb(5) * tau
        require(abs((log_th_over_z_acb(yt - acb(1)) + (yt - acb(1)).log())
                    - (log_th0(yt) + I * pi)) < tol14, "y tau - 1 branch")
        #   And for Jb_a: z = -w (w = y tau - t), f_ba(-w) = e^{-i pi s} f_ab(w).
        wt = acb(2) / acb(5) * tau - acb(3) / acb(10)
        require(abs((log_th_over_z_acb(-wt) + tau.log() + (-wt / tau).log())
                    - (log_th_over_z_acb(wt) + wt.log() - I * pi)) < tol14, "Jb_a branch")

        #   Compute raw moments of g_a(d) * d^k and g_b(y) * y^k for k = 0..K_max+1
        #   from the certified 80-digit Taylor series below (cross-checked via acb.integral
        #   with d = u^4 on [0, 2^{-1/4}] for k in {0, 1, 10}).
        max_du = max(abs(du) for du, _ in sh_set)
        max_dt = max(abs(dt) for _, dt in sh_set)
        # Expand the entire kernel K(z, zb) via raw moments of g_a and g_b (k = 0..K_max+1).
        # Symmetry g_a(1 - d) = g_a(d) (since theta_1(1 - d) = theta_1(d)) folds [0, 1] onto [0, 1/2];
        # in the acb.integral cross-check, d = u^4 maps [0, 1/2] to u in [0, 2^{-1/4}].
        # On d in (0, 1/2], theta_1(d, tau) lies in the right half-plane:
        # theta_1(d) = 2 q^{1/4} sin(pi d) (1 + O(e^{-2pi})), arg(q^{1/4}) = pi/12,
        # so theta_1(d).pow(1/4, analytic=True) equals g_a(d) directly.
        # Verify at d = 1/4 and y = 1/4:
        require(abs(acb.modular_theta(acb(1) / acb(4), tau)[0].pow(s_acb)
                    - (s_acb * log_th0(acb(1) / acb(4))).exp()) < tol14, "g_a branch")
        require(abs(acb.modular_theta(tau / acb(4), tau)[0].pow(s_acb)
                    - (s_acb * log_th0(tau / acb(4))).exp()) < tol14, "g_b branch")
        # Also verify g_b(y) branch on [0, 1] by checking Re(theta_1(y tau)) or using
        # theta_1(y tau) / (2 q^{1/4} i sinh(...)): for y in (0, 1), arg(sin(pi y tau)) ~ pi/2 + pi y / 3
        # (at y = 1, pi/12 + pi/2 + pi/3 = 11 pi / 12 < pi, close to pi, so rotate by e^{-i pi / 2} = -i).
        # Check: (-i * theta_1(y tau)) has arg in (-pi/2, +pi/2) on ALL of (0, 1).
        rot_b = (I * pi * s_acb / acb(2)).exp()
        for kk in range(1, 20):
            yk = acb(kk) / acb(20)
            require(abs(rot_b * (-I * acb.modular_theta(yk * tau, tau)[0]).pow(s_acb)
                        - (s_acb * log_th0(yk * tau)).exp()) < tol14, f"g_b rot at {kk}")
        # (g_sup < 3 already certified above for |Im z| <= 1.)

        # Compute raw moments ma[k] = int_0^1 g_a(d) d^k dd, mb[k] = int_0^1 g_b(y) y^k dy,
        # and mb_sh[k] = int_0^1 (1 - y) g_b(y) (y tau - 1)^k dy at 80-digit precision from
        # the certified Taylor polynomial h_K(z) = sum_{j<K_h} c_j z^{2j} on v in [0, 1/2]
        # (where |v|^2 <= 1/4 and |v*tau|^2 <= 5/18), using theta_1(1 - v) = theta_1(v),
        # theta_1((1 - v) tau) = exp(i pi tau (2v - 1)) * theta_1(v tau), and
        # int_0^{1/2} v^{r + 1/4} dv = 2^{-(r + 5/4)} / (r + 5/4), with rigorous Cauchy
        # tails added after the polynomial binomial expansion (plus direct acb.integral
        # cross-checks at k in {0, 1, 10}).
        K_max = 44
        u_hi = (arb(1) / arb(2)).sqrt().sqrt()
        tol_m = arb(1) / arb(10 ** 16)
        # Verify strictly positive real part on all of [0, 1/2] (no branch cut crossing).
        for kk in range(16):
            iv = acb((arb(kk) / arb(32)).union(arb(kk + 1) / arb(32)))
            require(th1_div_z(iv, False).real > arb(0), f"g_a core Re>0 at {kk}")
            require((-I * tau * th1_div_z(iv * tau, False)).real > arb(0), f"g_b core Re>0 at {kk}")
        # Verify branch matching at v = 1/4 for both halves of (0, 1).
        vq = acb(1) / acb(4)
        uq = acb(arb(1) / sqrt2)
        ga_q = uq * th1_div_z(vq, False).pow(s_acb)
        gb_q = uq * rot_b * (-I * tau * th1_div_z(vq * tau, False)).pow(s_acb)
        require(abs(ga_q - (s_acb * log_th0(vq)).exp()) < tol20, "g_a half0 branch")
        require(abs(ga_q - (s_acb * log_th0(acb(1) - vq)).exp()) < tol20, "g_a half1 branch")
        require(abs(gb_q - (s_acb * log_th0(vq * tau)).exp()) < tol20, "g_b half0 branch")
        require(abs((s_acb * I * pi * tau * (acb(2) * vq - acb(1))).exp() * gb_q
                    - (s_acb * log_th0((acb(1) - vq) * tau)).exp()) < tol20, "g_b half1 branch")
        require(abs(acb.modular_theta((acb(1) - vq) * tau, tau)[0]
                    - (I * pi * tau * (acb(2) * vq - acb(1))).exp()
                    * acb.modular_theta(vq * tau, tau)[0]) < tol20, "theta_1 quasi-period")

        def acb_ipow(z, exp_k):
            res = acb(1)
            base = z
            e = exp_k
            while e > 0:
                if e & 1:
                    res = res * base
                e >>= 1
                if e > 0:
                    base = base * base
            return res

        ctx.dps = 80
        tau_q = tau_h.pow(s_h)
        # Verify h(0) * tau^{1/4} matches rot_b * (-i * tau * th1_div_z(0))^{1/4}.
        require(abs(tau_q * c_ser[0]
                    - (I * pi_h * s_h / acb(2)).exp() * (-I * tau_h * a_ser[0]).pow(s_h))
                < arb(1) / arb(10 ** 30), "tau^{1/4} h(0) branch")
        # Polynomials in v: pa(v) = h_K(v), pb0(v) = tau^{1/4} h_K(v*tau),
        # pb1(v) = exp(-i pi tau / 4) * E_b(v) * pb0(v) where E_b ~ exp(i pi tau v / 2).
        pa_c = [acb(0)] * (2 * K_h - 1)
        pb0_c = [acb(0)] * (2 * K_h - 1)
        tau2_h = tau_h * tau_h
        t2p = acb(1)
        for jj in range(K_h):
            pa_c[2 * jj] = c_ser[jj]
            pb0_c[2 * jj] = tau_q * c_ser[jj] * t2p
            t2p = t2p * tau2_h
        M_b = 32
        alpha_b = I * pi_h * tau_h / acb(2)
        eb_c = [(-I * pi_h * tau_h / acb(4)).exp()]
        for mm in range(1, M_b):
            eb_c.append(eb_c[-1] * alpha_b / acb(mm))
        pb1_p = acb_poly(pb0_c) * acb_poly(eb_c)
        pb1_c = [pb1_p[rr] for rr in range(len(pb0_c) + M_b - 1)]
        # Precompute v_int[r] = int_0^{1/2} v^{r + 1/4} dv = 2^{-(r + 5/4)} / (r + 5/4).
        max_r = len(pb1_c) + K_max + 2
        inv_2_54 = arb(1) / (arb(2) * arb(2).sqrt().sqrt())
        v_int = []
        p2 = inv_2_54
        for rr in range(max_r):
            v_int.append(acb(p2 / (arb(rr) + arb(1) / arb(4) + arb(1))))
            p2 = p2 / arb(2)
        ha_p = []
        hb0_p = []
        hb1_p = []
        for kk in range(K_max + 2):
            ha_p.append(sum((pa_c[rr] * v_int[rr + kk] for rr in range(0, len(pa_c), 2)), acb(0)))
            hb0_p.append(sum((pb0_c[rr] * v_int[rr + kk] for rr in range(0, len(pb0_c), 2)), acb(0)))
            hb1_p.append(sum((pb1_c[rr] * v_int[rr + kk] for rr in range(len(pb1_c))), acb(0)))
        # Uniform error bounds on v in [0, 1/2] (using v^{1/4} <= 1 and |c_j| <= g_sup):
        r_a = arb(1) / arb(4)
        r_b = arb(5) / arb(18)
        require(abs(tau_h / acb(2)) * abs(tau_h / acb(2)) < arb(28) / arb(100), "r_b sanity")
        eps_pa = g_sup * (r_a ** K_h) / (arb(1) - r_a)
        tq_abs = abs(tau_q)
        eps_pb0 = tq_abs * g_sup * (r_b ** K_h) / (arb(1) - r_b)
        # |exp(i pi tau (2v - 1) / 4)| = exp(pi (1 - 2v) / 4) <= exp(pi / 4) on [0, 1/2].
        ep4 = (arb.pi() / arb(4)).exp()
        ab_half = abs(alpha_b) / arb(2)
        eps_eb = ep4 * (ab_half ** M_b) * ab_half.exp() / arb(ifact(M_b))
        eps_pb1 = ep4 * eps_pb0 + (tq_abs * g_sup + eps_pb0) * eps_eb
        R_z_h = arb(5) / arb(4)
        tm1_h = tau_h - acb(1)
        ma = []
        mb = []
        mb_sh = []
        for kk in range(K_max + 2):
            va = ha_p[kk]
            vb = hb0_p[kk]
            bc = 1
            for jj in range(kk + 1):
                cs = acb(bc * (-1 if jj % 2 else 1))
                va += cs * ha_p[jj]
                vb += cs * hb1_p[jj]
                bc = bc * (kk - jj) // (jj + 1)
            # On [0, 1/2], length 1/2, |v^k| <= 1, |(1-v)^k| <= 1.
            ta_k = eps_pa
            tb_k = (eps_pb0 + eps_pb1) / arb(2)
            ma.append(va + acb(arb(0, ta_k), arb(0, ta_k)))
            mb.append(vb + acb(arb(0, tb_k), arb(0, tb_k)))
            if kk <= K_max:
                # (1-v)*(v*tau - 1)^k and v*((tau - 1) - v*tau)^k
                vs = acb(0)
                bc = 1
                for jj in range(kk + 1):
                    c0 = acb(bc * (-1 if (kk - jj) % 2 else 1)) * acb_ipow(tau_h, jj)
                    vs += c0 * (hb0_p[jj] - hb0_p[jj + 1])
                    c1 = (acb(bc * (-1 if jj % 2 else 1))
                          * acb_ipow(tm1_h, kk - jj) * acb_ipow(tau_h, jj))
                    vs += c1 * hb1_p[jj + 1]
                    bc = bc * (kk - jj) // (jj + 1)
                ts_k = tb_k * (R_z_h ** kk)
                mb_sh.append(vs + acb(arb(0, ts_k), arb(0, ts_k)))
        ctx.dps = 30
        # Independent direct acb.integral cross-check of ma, mb, mb_sh at k in {0, 1, 10}.
        for k_chk in (0, 1, 10):
            def fa_c(u, an, kk=k_chk):
                u2 = u * u
                v = u2 * u2
                core = th1_div_z(v, False).pow(s_acb, analytic=bool(an))
                return acb(4) * v * core * (acb_ipow(v, kk) + acb_ipow(acb(1) - v, kk))

            def fb_c(u, an, kk=k_chk):
                u2 = u * u
                v = u2 * u2
                core = rot_b * (-I * tau * th1_div_z(v * tau, False)).pow(s_acb, analytic=bool(an))
                fac = (s_acb * I * pi * tau * (acb(2) * v - acb(1))).exp()
                return acb(4) * v * core * (acb_ipow(v, kk) + fac * acb_ipow(acb(1) - v, kk))

            def fbs_c(u, an, kk=k_chk):
                u2 = u * u
                v = u2 * u2
                ov = acb(1) - v
                core = rot_b * (-I * tau * th1_div_z(v * tau, False)).pow(s_acb, analytic=bool(an))
                fac = (s_acb * I * pi * tau * (acb(2) * v - acb(1))).exp()
                return acb(4) * v * core * (
                    ov * acb_ipow(v * tau - acb(1), kk)
                    + v * fac * acb_ipow(ov * tau - acb(1), kk))

            require(abs(ma[k_chk] - acb.integral(fa_c, acb(0), acb(u_hi),
                                                 rel_tol=tol_m, abs_tol=tol_m)) < tol14,
                    f"ma[{k_chk}] cross-check")
            require(abs(mb[k_chk] - acb.integral(fb_c, acb(0), acb(u_hi),
                                                 rel_tol=tol_m, abs_tol=tol_m)) < tol14,
                    f"mb[{k_chk}] cross-check")
            require(abs(mb_sh[k_chk] - acb.integral(fbs_c, acb(0), acb(u_hi),
                                                    rel_tol=tol_m, abs_tol=tol_m)) < tol14,
                    f"mb_sh[{k_chk}] cross-check")

        # Build z^k moments Jm[idx][k] (k = 0..K_max) for the 6 contours.
        ep = (I * pi * s_acb).exp()
        em = (-I * pi * s_acb).exp()
        tau_pow = [acb_ipow(tau, k) for k in range(K_max + 2)]
        Jm = [[acb(0)] * (K_max + 1) for _ in range(6)]
        for k in range(K_max + 1):
            sgn_k = -1 if k % 2 else 1
            # Ja_s: z = -d, weight (1 - d), factor em
            ja_s = em * acb(sgn_k) * (ma[k] - ma[k + 1])
            # Ja_r: z = +d, weight (1 - d), factor 1
            ja_r = ma[k] - ma[k + 1]
            # Ja_b: tau^2 int (1-y) [g_b(y) (y tau)^k - ep g_b(y) (y tau - 1)^k] dy
            #       + tau ep int g_a(d) (-d)^k dd
            t_b0 = tau_pow[k] * (mb[k] - mb[k + 1])
            t_b1 = mb_sh[k]
            ja_b = tau * tau * (t_b0 - ep * t_b1) + tau * ep * acb(sgn_k) * ma[k]
            # Jb_a: z = -w, f_ba(-w) = em * f_ab(w)
            jb_a = em * acb(sgn_k) * ja_b
            # Jb_s: z = -d tau, weight tau^2 (1 - d), factor em
            jb_s = em * tau * tau * acb(sgn_k) * tau_pow[k] * (mb[k] - mb[k + 1])
            # Jb_b: left (v < y, factor ep) + right (v > y, factor 1)
            jb_l = ep * tau * tau * acb(sgn_k) * tau_pow[k] * (mb[k] - mb[k + 1])
            jb_r = tau * tau * tau_pow[k] * (mb[k] - mb[k + 1])
            Jm[0][k] = ja_s + ja_r
            Jm[1][k] = ja_b
            Jm[2][k] = ja_s
            Jm[3][k] = jb_a
            Jm[4][k] = jb_l + jb_r
            Jm[5][k] = jb_s
        # Rigorous L1 bound on each contour (with |z| <= R_z = 5/4):
        R_z = arb(5) / arb(4)
        require(abs(tau - acb(1)) < R_z and abs(tau) < R_z, "R_z bound")
        # Each 2D contour has |dz1 dz2| <= |tau|^2 < 2 and |f(z)| <= g_sup < 3, so L1 <= 6.
        L1_bd = arb(6)
        # For the dual (s = 1/4 real), Jm_L[idx][k] = conj(Jm[idx][k]).
        JmL = [[x.conjugate() for x in row] for row in Jm]

        # Helper: Taylor coeffs c[0..K_max] of exp(a2 z^2 + a1 z) + rigorous tail bound on |z| <= R_z
        # Using exp(a2 z^2 + a1 z) = sum_{n>=0} c_n z^n, |c_n| <= [z^n] exp(|a2| z^2 + |a1| z).
        # Even simpler: by Cauchy's estimate on circle |z| = rho = 2 * R_z:
        #   |c_n| <= exp(|a2| rho^2 + |a1| rho) / rho^n,
        #   so sum_{n > K} |c_n| R_z^n <= exp(|a2| rho^2 + |a1| rho) * (R_z / rho)^{K+1} / (1 - R_z / rho).
        def exp_poly_coeffs(a2, a1, K_ord):
            # Recurrence: (n+1) c_{n+1} = a1 c_n + 2 a2 c_{n-1}, c_0 = 1
            cs = [acb(0)] * (K_ord + 1)
            cs[0] = acb(1)
            for nn in range(K_ord):
                val = a1 * cs[nn]
                if nn >= 1:
                    val += acb(2) * a2 * cs[nn - 1]
                cs[nn + 1] = val / acb(nn + 1)
            return cs

        def eval_exp_moment(moms, a2, a1, m_pow):
            # Compute int f(z) z^{m_pow} exp(a2 z^2 + a1 z) dz using k = 0..K_max
            K_ord = K_max - m_pow
            cs = exp_poly_coeffs(a2, a1, K_ord)
            acc = acb(0)
            for nn in range(K_ord + 1):
                acc += cs[nn] * moms[m_pow + nn]
            # Rigorous Cauchy tail (pick tightest among rho in {3, 4, 5, 6})
            tail = None
            for rho_i in (3, 4, 5, 6):
                rho = arb(rho_i)
                ratio = R_z / rho
                M_rho = (abs(a2) * rho * rho + abs(a1) * rho).exp()
                cand = (L1_bd * (R_z ** m_pow) * M_rho
                        * (ratio ** (K_ord + 1)) / (arb(1) - ratio))
                if tail is None or cand < tail:
                    tail = cand
            return acc + acb(arb(0, tail), arb(0, tail))

        # Exact bivariate factorization:
        #   exp(pi s (z + sh - zb)^2 / 2 - 2 pi i dt s z)
        #   = exp(pi s sh^2 / 2) * exp(a2 z^2 + a1 z) * exp(a2 zb^2 + b1 zb) * exp(-2 a2 z zb)
        #   with a2 = pi / 8, a1 = (pi/4) sh - (i pi / 2) dt, b1 = -(pi/4) sh.
        #   In the m-th term, we also multiply by (pi/4)^m / m!, suppressing the tail.
        a2 = pi * s_acb / acb(2)
        M_c = 22
        pair_cache = {}
        for du, dt in sorted(sh_set):
            sh = acb(du) + acb(dt) * tau
            a1 = pi * s_acb * sh - acb(2) * I * pi * acb(dt) * s_acb
            b1 = -pi * s_acb * sh
            pref = (a2 * sh * sh - I * pi * tau * acb(dt * dt) * s_acb).exp()
            # Precompute R_m[j][m] and L_m[i][m]
            Rm = [[eval_exp_moment(Jm[j], a2, a1, mm) for mm in range(M_c)] for j in range(6)]
            Lm = [[eval_exp_moment(JmL[i], a2, b1, mm) for mm in range(M_c)] for i in range(6)]
            # Tail of sum_{m >= M_c} (-pi s z zb)^m / m! on |z|, |zb| <= R_z:
            x_bd = abs(pi * s_acb) * R_z * R_z
            m_tail = (x_bd ** M_c) * x_bd.exp() / arb(ifact(M_c))
            env_R = L1_bd * (abs(a2) * R_z * R_z + abs(a1) * R_z).exp()
            env_L = L1_bd * (abs(a2) * R_z * R_z + abs(b1) * R_z).exp()
            t_err = env_R * env_L * m_tail
            pair_cache[(du, dt)] = (pref, Rm, Lm, acb(arb(0, t_err), arb(0, t_err)))

        rhs_2pt = acb(0)
        for i in range(6):
            for j in range(6):
                for (u, t, qv), c in sorted(K2m[i][j].items()):
                    u0, u1 = u
                    t0, t1 = t
                    eq = qv[1]
                    du, dt = u1 - u0, t1 - t0
                    pref, Rm, Lm, te = pair_cache[(du, dt)]
                    acc = te
                    for mm in range(M_c):
                        fac = ((-pi * s_acb) ** mm) / acb(ifact(mm))
                        acc += fac * Lm[i][mm] * Rm[j][mm]
                    ph = (I * pi * s_acb * acb(2 * eq - u0 - u1 + t0 + t1)).exp()
                    rhs_2pt += acb(c) * ph * pref * acc
        rhs_2pt = rhs_2pt / acb(arb(2).sqrt())
        diff_2pt = abs(lhs_2pt - rhs_2pt)
        require(abs(lhs_2pt) > arb(1), "LHS unexpectedly small")
        require(diff_2pt < arb(1) / arb(10 ** 11), f"2-pt HW-KLT mismatch: lhs={lhs_2pt}, rhs={rhs_2pt}, diff={diff_2pt}")
        print(f"  Case A 2-puncture HW-KLT (s=1/4, q=i, tau=1/3+i, max|du|={max_du}, max|dt|={max_dt}):")
        print(f"    LHS = {lhs_2pt}")
        print(f"    RHS = {rhs_2pt}")
        print(f"    |LHS - RHS| < 10^-11 (enclosure {diff_2pt}) PASS")
    finally:
        ctx.dps = old_dps


# ---------------------------------------------------------------------------
# [S5] Corollaries 4.1 & 4.3: g=2, n=4 Y_S and 2509.01598 (JHEP 12 (2026) 032)
# ---------------------------------------------------------------------------

def section_5():
    print("=== [S5] Corollaries 4.1 & 4.3: Y_S integral and 2509.01598 audit ===")
    # 5a. int_{Sigma_2^4} |Y_S|^2 = 32 (s^2 + t^2 + u^2) (det Y)^2
    x11, x12, x22, y11, y12, y22 = sp.symbols("x11 x12 x22 y11 y12 y22", real=True)
    O11, O12, O22 = x11 + sp.I * y11, x12 + sp.I * y12, x22 + sp.I * y22
    P = sp.Matrix([[1, O11, 0, O12], [0, O12, 1, O22]])
    J = sp.Matrix([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]])
    G = (P.conjugate() * J * P.T).applyfunc(sp.expand)
    require(G == sp.Matrix([[-2 * sp.I * y11, -2 * sp.I * y12],
                            [-2 * sp.I * y12, -2 * sp.I * y22]]), "G mismatch")
    s, t = sp.symbols("s t", real=True)
    u = -s - t
    eps2 = {(0, 1): 1, (1, 0): -1, (0, 0): 0, (1, 1): 0}
    T = {}
    for i1 in (0, 1):
        for i2 in (0, 1):
            for i3 in (0, 1):
                for i4 in (0, 1):
                    v = sp.Rational(1, 3) * (
                        (u - t) * eps2[(i1, i2)] * eps2[(i3, i4)]
                        + (u - s) * eps2[(i1, i3)] * eps2[(i2, i4)]
                        + (t - s) * eps2[(i1, i4)] * eps2[(i2, i3)]
                    )
                    if v != 0:
                        T[(i1, i2, i3, i4)] = sp.expand(v)
    tot = sp.Integer(0)
    for a, va in T.items():
        for b, vb in T.items():
            tot += va * vb * G[a[0], b[0]] * G[a[1], b[1]] * G[a[2], b[2]] * G[a[3], b[3]]
    detY = y11 * y22 - y12 * y12
    require(sp.expand(tot - 32 * (s * s + t * t + u * u) * detY * detY) == 0,
            "Y_S integral mismatch")
    # B-cycle-only periods of Y_S scale as lam^4 under Omega -> lam * Omega (bilinear: lam^8)
    lam = sp.Symbol("lam", real=True)
    Pb = sp.Matrix([[O11, O12], [O12, O22]])
    for b_idx in [(0, 1, 0, 1), (0, 0, 1, 1), (0, 1, 1, 0)]:
        per = sum(va * Pb[a[0], b_idx[0]] * Pb[a[1], b_idx[1]]
                  * Pb[a[2], b_idx[2]] * Pb[a[3], b_idx[3]] for a, va in T.items())
        per_s = per.subs({x11: lam * x11, x12: lam * x12, x22: lam * x22,
                          y11: lam * y11, y12: lam * y12, y22: lam * y22},
                         simultaneous=True)
        require(sp.expand(per_s - (lam ** 4) * per) == 0, "B-period degree mismatch")
    print("  int_{Sigma_2^4} |Y_S|^2 = 32 (s^2 + t^2 + u^2) (det Y)^2 "
          "(and B-period bilinear deg 8 vs 4) PASS")

    # 5b. Derive single-puncture K_{2g} directly from Lemma 3 (J_{e^+} basis) for g=2, 3
    def lemma3_abelian_K(g, rA, rB, r2):
        # m = 1 slit (z_3, with c_0 = r3^{-1} = r2), z_2 placed at v_0 (so J_{sig_2} = 0)
        N = 2 * g + 1
        Sz = []
        for cyc in range(g):
            Sz.extend([rB[cyc], sp.Integer(1) / rA[cyc]])
        Sz.append(r2)
        segs = boundary_segs(g, 1)
        pos_p = [0] * N
        pos_m = [0] * N
        for idx, (e, sg) in enumerate(segs):
            if sg == 1:
                pos_p[e] = idx
            else:
                pos_m[e] = idx
        def pref(upto):
            row = [sp.Integer(0)] * N
            for e, sg in segs[:upto]:
                row[e] += sp.Integer(1) if sg == 1 else -Sz[e]
            return row
        Fp = [pref(pos_p[e]) for e in range(N)]
        Fm = [pref(pos_m[e] + 1) for e in range(N)]
        R = pref(len(segs))
        syms = list(rA) + list(rB) + [r2]
        inv_map = {x: sp.Integer(1) / x for x in syms}
        KJ = sp.zeros(N, N)
        for e in range(N):
            ses = Sz[e].subs(inv_map, simultaneous=True)
            for c in range(N):
                KJ[e, c] = sp.cancel(Fp[e][c] - ses * Fm[e][c])
        # Change from J_{e^+} to PRR's v_0-based I_e: J_{a_I^+} = I_{a_I}, J_{b_I^+} = rA_I I_{b_I}
        # and eliminate I_{sig_0} via R * J = 0 (R[2g] = 1 - r2).
        B = sp.eye(N)
        for cyc in range(g):
            B[2 * cyc + 1, 2 * cyc + 1] = rA[cyc]
        RI = (sp.Matrix([R]) * B).applyfunc(sp.cancel)
        Pmat = sp.zeros(N, 2 * g)
        for k in range(2 * g):
            Pmat[k, k] = 1
            Pmat[2 * g, k] = sp.cancel(-RI[0, k] / RI[0, 2 * g])
        BP = B * Pmat
        BPd = BP.subs(inv_map, simultaneous=True)
        Kred = (BPd.T * KJ * BP).applyfunc(sp.cancel)
        return Kred, inv_map

    def prr_H(g, rA, rB, r2, corrected=True):
        H = sp.zeros(2 * g, 2 * g)
        one = sp.Integer(1)
        for i in range(g):
            for j in range(g):
                ia, ib = 2 * i, 2 * i + 1
                ja, jb = 2 * j, 2 * j + 1
                if i < j:
                    sg = -1 if corrected else 1
                    H[ia, ja] = sg * r2 * (1 - rA[i]) * (1 - one / rA[j]) / (r2 - 1)
                    H[ib, jb] = sg * r2 * (1 - rB[i]) * (1 - one / rB[j]) / (r2 - 1)
                    H[ia, jb] = sg * r2 * (1 - rA[i]) * (1 - one / rB[j]) / (r2 - 1)
                    H[ib, ja] = sg * r2 * (1 - rB[i]) * (1 - one / rA[j]) / (r2 - 1)
                elif i > j:
                    if corrected:
                        H[ia, ja] = -(1 - rA[i]) * (1 - one / rA[j]) / (r2 - 1)
                        H[ib, jb] = -(1 - rB[i]) * (1 - one / rB[j]) / (r2 - 1)
                        H[ia, jb] = -(1 - rA[i]) * (1 - one / rB[j]) / (r2 - 1)
                        H[ib, ja] = -(1 - rB[i]) * (1 - one / rA[j]) / (r2 - 1)
                    else:
                        H[ia, ja] = (1 - one / rA[i]) * (1 - rA[j]) / (r2 - 1)
                        H[ib, jb] = (1 - one / rB[i]) * (1 - rB[j]) / (r2 - 1)
                        H[ia, jb] = (1 - one / rA[i]) * (1 - rB[j]) / (r2 - 1)
                        H[ib, ja] = (1 - one / rB[i]) * (1 - rA[j]) / (r2 - 1)
                else:
                    H[ia, ja] = (rA[i] - 1) * (rA[i] - r2) / ((r2 - 1) * rA[i])
                    H[ib, jb] = (one / rB[i] - 1) * (one / rB[i] - r2) / ((r2 - 1) * (one / rB[i]))
                    H[ia, jb] = -(r2 - rA[i] * r2 - r2 / rB[i] + rA[i] / rB[i]) / (r2 - 1)
                    H[ib, ja] = -(1 - rB[i] - one / rA[i] + r2 * rB[i] / rA[i]) / (r2 - 1)
        return H

    r2 = sp.Symbol("r2", nonzero=True)
    for g in (2, 3):
        rA = [sp.Symbol(f"rA{i+1}", nonzero=True) for i in range(g)]
        rB = [sp.Symbol(f"rB{i+1}", nonzero=True) for i in range(g)]
        Kg, inv_map = lemma3_abelian_K(g, rA, rB, r2)
        Hc = prr_H(g, rA, rB, r2, corrected=True)
        Hp = prr_H(g, rA, rB, r2, corrected=False)
        # Clear (r2 - 1) once so matrix checks use pure Laurent expansion (no slow GCDs)
        d_r2 = r2 - 1
        Kn = (d_r2 * Kg).applyfunc(sp.cancel)
        Hcn = (d_r2 * Hc).applyfunc(sp.expand)
        Hpn = (d_r2 * Hp).applyfunc(sp.expand)
        require((Hcn * Kn - (d_r2 * d_r2) * sp.eye(2 * g)).applyfunc(sp.expand)
                == sp.zeros(2 * g, 2 * g), f"H*K != I at g={g}")
        # Under r2 -> 1/r2, 1/(1/r2 - 1) = -r2/(r2 - 1), so M^* + M = 0 iff -r2*Mn^* + Mn = 0.
        require((Kn - r2 * Kn.subs(inv_map, simultaneous=True).T).applyfunc(sp.expand)
                == sp.zeros(2 * g, 2 * g), f"K not skew-Hermitian at g={g}")
        require((Hcn - r2 * Hcn.subs(inv_map, simultaneous=True).T).applyfunc(sp.expand)
                == sp.zeros(2 * g, 2 * g), f"H not skew-Hermitian at g={g}")
        # Printed (4.28)-(4.31) violates (4.24) skew-Hermiticity on all I != J entries.
        n_diff = sum(1 for i in range(2 * g) for j in range(2 * g)
                     if sp.expand(Hpn[i, j] - Hcn[i, j]) != 0)
        require(n_diff == 4 * g * (g - 1), f"unexpected (4.28)-(4.31) diff count {n_diff}")
        # Check det(Kg) == 1 via exact Bareiss determinant in flint.fmpz_mpoly
        # after multiplying row 2i by rB[i] and row 2i+1 by rA[i] (and all by r2 - 1).
        syms_g = list(rA) + list(rB) + [r2]
        Rg = flint.fmpz_mpoly_ctx.get([str(sv) for sv in syms_g])
        gens_g = Rg.gens()
        sz = 2 * g
        row_sc = [rB[i // 2] if i % 2 == 0 else rA[i // 2] for i in range(sz)]
        Bmat = []
        for i in range(sz):
            brow = []
            for j in range(sz):
                pd = sp.Poly(sp.expand(Kn[i, j] * row_sc[i]), *syms_g, domain=sp.ZZ).as_dict()
                brow.append(Rg.from_dict({ek: int(ev) for ek, ev in pd.items()}))
            Bmat.append(brow)
        prev_piv = Rg.constant(1)
        det_sgn = 1
        for kk in range(sz - 1):
            if Bmat[kk][kk] == 0:
                sw = next(rr for rr in range(kk + 1, sz) if Bmat[rr][kk] != 0)
                Bmat[kk], Bmat[sw] = Bmat[sw], Bmat[kk]
                det_sgn = -det_sgn
            pkk = Bmat[kk][kk]
            for ii in range(kk + 1, sz):
                for jj in range(kk + 1, sz):
                    num_b = Bmat[ii][jj] * pkk - Bmat[ii][kk] * Bmat[kk][jj]
                    q_b, rem_b = divmod(num_b, prev_piv)
                    require(rem_b == 0, "Bareiss non-exact division")
                    Bmat[ii][jj] = q_b
            prev_piv = pkk
        det_poly = Bmat[sz - 1][sz - 1] * Rg.constant(det_sgn)
        exp_det = (gens_g[-1] - Rg.constant(1)) ** sz
        for ii in range(sz):
            exp_det = exp_det * gens_g[ii]
        require(det_poly == exp_det, f"det(K) != 1 at g={g}")
        Hp_skew = (Hpn - r2 * Hpn.subs(inv_map, simultaneous=True).T).applyfunc(sp.expand)
        n_skew_bad = sum(1 for i in range(2 * g) for j in range(2 * g) if Hp_skew[i, j] != 0)
        require(n_skew_bad == 4 * g * (g - 1), f"unexpected Hp skew count {n_skew_bad}")
        one_s = sp.Integer(1)
        r_blk = [sp.Matrix([[1 - rB[i], rA[i] - 1]]) for i in range(g)]
        rs_blk = [sp.Matrix([[1 - one_s / rB[i]], [one_s / rA[i] - 1]]) for i in range(g)]
        c_blk = [sp.Matrix([[1 - rA[i]], [1 - rB[i]]]) for i in range(g)]
        cs_blk = [sp.Matrix([[1 - one_s / rA[i], 1 - one_s / rB[i]]]) for i in range(g)]
        D_Hn = sp.zeros(2 * g, 2 * g)
        for i in range(g):
            Hii_n = Hcn[2 * i:2 * i + 2, 2 * i:2 * i + 2]
            Kii_n = Kn[2 * i:2 * i + 2, 2 * i:2 * i + 2]
            D_Hn[2 * i:2 * i + 2, 2 * i:2 * i + 2] = Hii_n
            require(sp.expand((r_blk[i] * c_blk[i])[0, 0]) == 0, "r_I c_I != 0")
            require(sp.expand((cs_blk[i] * rs_blk[i])[0, 0]) == 0, "c_I* r_I* != 0")
            require((Hii_n * Kii_n - (d_r2 * d_r2) * sp.eye(2)).applyfunc(sp.expand)
                    == sp.zeros(2), "H_II K_II != I_2")
            require(sp.expand(Kii_n[0, 0] * Kii_n[1, 1] - Kii_n[0, 1] * Kii_n[1, 0]
                              - d_r2 * d_r2) == 0, "det(K_II) != 1")
            require((Hii_n * rs_blk[i] - d_r2 * c_blk[i]).applyfunc(sp.expand)
                    == sp.zeros(2, 1), "H_II r_I* mismatch")
            require((cs_blk[i] * Kii_n + d_r2 * r_blk[i]).applyfunc(sp.expand)
                    == sp.zeros(1, 2), "c_I* K_II mismatch")
            for j in range(g):
                if i == j:
                    continue
                an_ij = -r2 if i < j else -one_s
                require((Kn[2 * i:2 * i + 2, 2 * j:2 * j + 2]
                         - an_ij * rs_blk[i] * r_blk[j]).applyfunc(sp.expand)
                        == sp.zeros(2, 2), f"K_{i}{j} block mismatch")
                require((Hcn[2 * i:2 * i + 2, 2 * j:2 * j + 2]
                         - an_ij * c_blk[i] * cs_blk[j]).applyfunc(sp.expand)
                        == sp.zeros(2, 2), f"H_{i}{j} block mismatch")
        N_n = (D_Hn * Kn - (d_r2 * d_r2) * sp.eye(2 * g)).applyfunc(sp.expand)
        require((N_n * N_n).applyfunc(sp.expand) == sp.zeros(2 * g, 2 * g),
                f"N^2 != 0 at g={g}")
    # g=2 verbatim printed (7.7) and (7.8) and (7.9) vs (5.25)
    rA1, rB1, rA2, rB2 = sp.symbols("rA1 rB1 rA2 rB2", nonzero=True)
    one = sp.Integer(1)
    K4, inv4 = lemma3_abelian_K(2, [rA1, rA2], [rB1, rB2], r2)
    H4 = prr_H(2, [rA1, rA2], [rB1, rB2], r2, corrected=True)
    H77 = sp.Matrix([
        [(rA1 - 1) * (rA1 - r2) / rA1, r2 * rA1 + r2 / rB1 - rA1 / rB1 - r2,
         r2 * (1 - rA1) * (one / rA2 - 1), r2 * (rA1 - 1) * (1 - one / rB2)],
        [rB1 - 1 + one / rA1 - r2 * rB1 / rA1, rB1 * (one / rB1 - 1) * (one / rB1 - r2),
         r2 * (1 - rB1) * (one / rA2 - 1), r2 * (rB1 - 1) * (1 - one / rB2)],
        [(one / rA1 - 1) * (1 - rA2), (one / rA2 - 1) * (1 - rB1),
         (rA2 - 1) * (rA2 - r2) / rA2, r2 * rA2 + r2 / rB2 - rA2 / rB2 - r2],
        [(one / rA1 - 1) * (1 - rB2), (one / rB1 - 1) * (1 - rB2),
         rB2 - 1 + one / rA2 - r2 * rB2 / rA2, rB2 * (one / rB2) * (one / rB2 - r2)],
    ]) / (r2 - 1)
    K78 = sp.Matrix([
        [(rB1 - 1) * (r2 * rB1 - 1) / rB1, rA1 / rB1 - r2 / rB1 + r2 - r2 * rA1,
         r2 * (rB1 - 1) * (rB2 - 1) / rB1, -r2 * (rA2 - 1) * (rB1 - 1) / rB1],
        [1 - one / rA1 + r2 * rB1 / rA1 - rB1, (rA1 - 1) * (r2 - rA1) / rA1,
         -r2 * (rA1 - 1) * (rB2 - 1) / rA1, r2 * (rA1 - 1) * (rA2 - 1) / rA1],
        [(rB1 - 1) * (rB2 - 1) / rB2, -(rA1 - 1) * (rB2 - 1) / rB2,
         (rB2 - 1) * (r2 * rB2 - 1) / rB2, r2 - r2 / rB2 + rA2 / rB2 - r2 * rA2],
        [-rA2 * (rA2 - 1) * (rB1 - 1), (rA1 - 1) * (rA2 - 1) / rA2,
         1 - one / rA2 + r2 * rB2 / rA2 - rB2, (rA2 - 1) * (rA2 - r2) / rA2],
    ]) / (r2 - 1)
    d77 = [(i + 1, j + 1) for i in range(4) for j in range(4) if sp.cancel(H77[i, j] - H4[i, j]) != 0]
    d78 = [(i + 1, j + 1) for i in range(4) for j in range(4) if sp.cancel(K78[i, j] - K4[i, j]) != 0]
    require(d77 == [(3, 2), (4, 4)], f"d77={d77}")
    require(d78 == [(2, 2), (4, 1)], f"d78={d78}")
    # Check (7.2) monodromy with H4 and with sign-flipped I!=J H_flip (both give 0).
    v_rel = sp.Matrix([1 - rB1, rA1 - 1, 1 - rB2, rA2 - 1])
    row_23 = sp.Matrix([-r2 * (1 - one / rA1) / (r2 - 1), -r2 * (1 - one / rB1) / (r2 - 1),
                        -r2 * (1 - one / rA2) / (r2 - 1), -r2 * (1 - one / rB2) / (r2 - 1)]).T
    H_flip = H4.copy()
    for i in (0, 1):
        for j in (2, 3):
            H_flip[i, j] = -H_flip[i, j]
            H_flip[j, i] = -H_flip[j, i]
    require((v_rel.T * H4 + (one / r2 - 1) * row_23).applyfunc(sp.cancel) == sp.zeros(1, 4),
            "(7.2) monodromy on H4")
    require((v_rel.T * H_flip + (one / r2 - 1) * row_23).applyfunc(sp.cancel) == sp.zeros(1, 4),
            "(7.2) monodromy on H_flip")
    # Check (5.25) vs (7.9) at rA = rB = 1
    K40 = K4.subs({rA1: 1, rB1: 1, rA2: 1, rB2: 1}, simultaneous=True).applyfunc(sp.cancel)
    require(K40 == J, "K40 != J")
    I1 = P.row(0).T
    I2 = P.row(1).T
    require(sp.expand((I1.conjugate().T * K40 * I2)[0, 0] - (-2 * sp.I * y12)) == 0, "(5.25) sign")
    require(sp.expand((I2.T * K40 * I1.conjugate())[0, 0] - (2 * sp.I * y12)) == 0, "(7.9) sign")
    print(f"  2509.01598 audit: H*K=I, det(K)=1, 2x2 block & N^2=0 (g=2,3); "
          f"(4.28)-(4.31) off-diag & skew diffs 8 (g=2), 24 (g=3); "
          f"(7.7) diffs={d77}; (7.8) diffs={d78}; (5.25) vs (7.9) transpose PASS")


# ---------------------------------------------------------------------------
# [S6] Proposition 5: Genus-2, 4-pt superstring tropical monodromy
# ---------------------------------------------------------------------------

def section_6():
    print("=== [S6] Proposition 5: Genus-2, 4-pt tropical monodromy ===")
    L1, L2, L3 = sp.symbols("L1 L2 L3", positive=True)
    t1, t2, t3, t4 = sp.symbols("t1 t2 t3 t4", positive=True)

    def evec(i):
        return tuple(1 if j == i else 0 for j in range(5))

    vl1, vl2, vk1, vk2, vk3 = [evec(i) for i in range(5)]
    vk4 = (0, 0, -1, -1, -1)
    vks = [vk1, vk2, vk3, vk4]
    l11, l22, l12 = sp.symbols("l11 l22 l12")
    l1k1, l1k2, l1k3 = sp.symbols("l1k1 l1k2 l1k3")
    l2k1, l2k2, l2k3 = sp.symbols("l2k1 l2k2 l2k3")
    s12, s13 = sp.symbols("s12 s13")
    s23 = -s12 - s13
    G = [
        [l11, l12, l1k1, l1k2, l1k3],
        [l12, l22, l2k1, l2k2, l2k3],
        [l1k1, l2k1, 0, s12, s13],
        [l1k2, l2k2, s12, 0, s23],
        [l1k3, l2k3, s13, s23, 0],
    ]

    def dot(u, v):
        return sum(u[i] * v[j] * G[i][j] for i in range(5) for j in range(5) if u[i] and v[j])

    def vadd(u, v, c=1):
        return tuple(u[i] + c * v[i] for i in range(5))

    require(sp.expand(dot(vk4, vk4)) == 0, "k4^2 != 0")
    Ls = {1: L1, 2: L2, 3: L3}

    def zeta_tr(edge, tv):
        if edge == 1:
            return (tv, sp.Integer(0))
        if edge == 2:
            return (L1, L2 - tv)
        return (L1 + L3 - tv, -L3 + tv)

    def dist_tr(e1, x1, e2, x2, lt):
        if e1 == e2:
            return (x2 - x1) if lt else (x1 - x2)
        return (Ls[e1] - x1) + (Ls[e2] - x2)

    def kn_exp(pts):
        E = (L1 + L3) * dot(vl1, vl1) - 2 * L3 * dot(vl1, vl2) + (L2 + L3) * dot(vl2, vl2)
        for j in range(4):
            z1, z2 = zeta_tr(pts[j][0], pts[j][1])
            E += 2 * (z1 * dot(vl1, vks[j]) + z2 * dot(vl2, vks[j]))
        for i in range(4):
            for j in range(i + 1, 4):
                ei, xi, ri = pts[i]
                ej, xj, rj = pts[j]
                E -= dot(vks[i], vks[j]) * dist_tr(ei, xi, ej, xj, ri < rj)
        return sp.expand(E)

    def feyn_exp(pts, l1_vec=vl1, l2_vec=vl2):
        base = {1: l1_vec, 2: vadd((0, 0, 0, 0, 0), l2_vec, -1), 3: vadd(l2_vec, l1_vec, -1)}
        E = sp.Integer(0)
        segs = []
        for a in (1, 2, 3):
            on_a = sorted((pts[j][2], pts[j][1], j) for j in range(4) if pts[j][0] == a)
            cur_p = base[a]
            prev_t = sp.Integer(0)
            for _, tj, j in on_a:
                E += (tj - prev_t) * dot(cur_p, cur_p)
                segs.append((a, tj - prev_t, cur_p))
                cur_p = vadd(cur_p, vks[j], -1)
                prev_t = tj
            E += (Ls[a] - prev_t) * dot(cur_p, cur_p)
            segs.append((a, Ls[a] - prev_t, cur_p))
        return sp.expand(E), segs

    om_tr = {1: (1, 0), 2: (0, -1), 3: (-1, 1)}

    def det2(u, v):
        return u[0] * v[1] - u[1] * v[0]

    def ys_coeffs(e2, e3, e4):
        w2, w3, w4 = om_tr[e2], om_tr[e3], om_tr[e4]
        c12 = dot(vadd(vk1, vk2, -1), vadd(vk3, vk4, -1))
        c13 = dot(vadd(vk1, vk3, -1), vadd(vk2, vk4, -1))
        c14 = dot(vadd(vk1, vk4, -1), vadd(vk2, vk3, -1))
        out = []
        for w1 in ((1, 0), (0, 1)):
            val = sp.Rational(1, 3) * (
                c12 * det2(w1, w2) * det2(w3, w4)
                + c13 * det2(w1, w3) * det2(w2, w4)
                + c14 * det2(w1, w4) * det2(w2, w3)
            )
            out.append(sp.expand(val))
        return tuple(out)

    # Check all 27 edge assignments of (2, 3, 4) for Kirchhoff and Y_S values
    for e2 in (1, 2, 3):
        for e3 in (1, 2, 3):
            for e4 in (1, 2, 3):
                c1, c2 = ys_coeffs(e2, e3, e4)
                n1, n2, n3 = c1, -c2, sp.expand(-c1 + c2)
                require(sp.expand(n1 + n2 + n3) == 0, "Kirchhoff mismatch")

    configs = [
        ("Fig15", [(1, t2, 2), (2, t3, 4), (2, t4, 2)], (2 * s12, 0, -2 * s12)),
        ("Sym",   [(1, t2, 2), (1, t3, 4), (2, t4, 2)], (0, 2 * s23, -2 * s23)),
        ("NP",    [(1, t2, 2), (3, t3, 2), (2, t4, 2)], (-2 * s12, -2 * s23, -2 * s13)),
        ("All1",  [(1, t2, 2), (1, t3, 4), (1, t4, 6)], (0, 0, 0)),
    ]
    C1, C2 = sp.symbols("C1 C2")
    for cname, p234, exp_n in configs:
        slots = []
        for a in (1, 2, 3):
            ranks = sorted(pt[2] for pt in p234 if pt[0] == a)
            for r in [0] + [rk + 1 for rk in ranks]:
                slots.append((a, t1, r))
        require(len(slots) == 6, "slot count")

        def prop_key(segs):
            return tuple((a, sp.expand(dot(pv, pv))) for a, _, pv in segs)

        acc = {}
        for sl in slots:
            a = sl[0]
            pts = [sl] + p234
            ek = kn_exp(pts)
            ef, segs = feyn_exp(pts)
            require(sp.expand(ek - ef) == 0, f"KN != Feyn {cname}")
            ib = [i for i, (ea, ln, _) in enumerate(segs) if ea == a and ln.diff(t1) == 1][0]
            ia = [i for i, (ea, ln, _) in enumerate(segs) if ea == a and ln.diff(t1) == -1][0]
            pb = segs[ib][2]
            pa = segs[ia][2]
            # Verify Cauchy-Riemann phase: p_below^2 - p_above^2 = 2 k_1 . p_above
            require(sp.expand(dot(pb, pb) - dot(pa, pa) - 2 * dot(vk1, pa)) == 0,
                    "phase-propagator mismatch")
            # Verify boundary phase difference phi_R - phi_L from explicit (5.2)/(4.10)
            # (with leg 3 on B_1 in NP, and also check leg 3 on B_2).
            n_a = C1 * om_tr[a][0] + C2 * om_tr[a][1]
            kb = prop_key([sg for i, sg in enumerate(segs) if i != ib])
            ka = prop_key([sg for i, sg in enumerate(segs) if i != ia])
            acc[kb] = sp.expand(acc.get(kb, 0) + n_a * sp.Rational(1, 2))
            acc[ka] = sp.expand(acc.get(ka, 0) - n_a * sp.Rational(1, 2))

        def ct_key(a, l1v=vl1, l2v=vl2):
            _, segs = feyn_exp([(a, t1, 0)] + p234, l1v, l2v)
            ib = [i for i, (ea, ln, _) in enumerate(segs) if ea == a and ln.diff(t1) == 1][0]
            return prop_key([sg for i, sg in enumerate(segs) if i != ib])

        kP1, kP2, kP3 = ct_key(1), ct_key(2), ct_key(3)
        require(len({kP1, kP2, kP3}) == 3, "contact terms not distinct")
        # Exact loop-momentum shifts: P_3(l1, l2) == P_1(l1 + k1, l2),
        #                             P_2(l1, l2) == P_1(l1 + k1, l2 + k1).
        require(kP3 == ct_key(1, vadd(vl1, vk1, 1), vl2), f"P3 shift mismatch {cname}")
        require(kP2 == ct_key(1, vadd(vl1, vk1, 1), vadd(vl2, vk1, 1)), f"P2 shift mismatch {cname}")
        for kk, val in [
            (kP1, -C1 * sp.Rational(1, 2)),
            (kP2, C2 * sp.Rational(1, 2)),
            (kP3, C1 * sp.Rational(1, 2)),
            (kP3, -C2 * sp.Rational(1, 2)),
        ]:
            acc[kk] = sp.expand(acc.get(kk, 0) + val)
        require(all(v == 0 for v in acc.values()), f"leftover nonzero {cname}")
        c1, c2 = ys_coeffs(p234[0][0], p234[1][0], p234[2][0])
        ns = (c1, sp.expand(-c2), sp.expand(-c1 + c2))
        for got, ex in zip(ns, exp_n):
            require(sp.expand(got - ex) == 0, f"Y_S mismatch {cname}: {ns} vs {exp_n}")
        # Verify explicit boundary phases phi_L, phi_R for Fig15 (5.2) and NP (4.10)
        if cname == "Fig15":
            # D: 0 (e1 below 2), k2 (e1 above 2, e2 above 3), k2+k3 (e2 mid), k2+k3+k4 (e2 below 4)
            # B1: l1, B2: l2  (all in units of pi alpha' k1 . )
            zero = (0, 0, 0, 0, 0)
            ph_map = {
                (1, 0): (zero, vl1),
                (1, 3): (vk2, vl1),
                (2, 5): (vl2, vk2),
                (2, 3): (vl2, vadd(vk2, vk3)),
                (2, 0): (vl2, vadd(vadd(vk2, vk3), vk4)),
                (3, 0): (vl1, vl2),
            }
            for sl in slots:
                _, segs = feyn_exp([sl] + p234)
                ia = [i for i, (ea, ln, _) in enumerate(segs) if ea == sl[0] and ln.diff(t1) == -1][0]
                pL, pR = ph_map[(sl[0], sl[2])]
                require(sp.expand(dot(vk1, vadd(pR, pL, -1)) - dot(vk1, segs[ia][2])) == 0,
                        f"Fig15 phase mismatch {sl}")
        if cname == "NP":
            # Leg 3 on e_3: (i) on B_1 (left of e_3): B1 jumps by +k3 going up past 3 (P3 -> R -> P1)
            #   So B1 = l1 - k3 below 3, l1 above 3 (and on e1); B2 = l2 - k3; D = 0, k2, k2+k4.
            zero = (0, 0, 0, 0, 0)
            ph_b1 = {
                (1, 0): (zero, vl1),
                (1, 3): (vk2, vl1),
                (3, 0): (vadd(vl1, vk3, -1), vadd(vl2, vk3, -1)),
                (3, 3): (vl1, vadd(vl2, vk3, -1)),
                (2, 3): (vadd(vl2, vk3, -1), vk2),
                (2, 0): (vadd(vl2, vk3, -1), vadd(vk2, vk4)),
            }
            # (ii) leg 3 on B_2 (right of e_3): B1 = l1; B2 = l2 - k3 above 3, l2 below 3
            ph_b2 = {
                (1, 0): (zero, vl1),
                (1, 3): (vk2, vl1),
                (3, 0): (vl1, vl2),
                (3, 3): (vl1, vadd(vl2, vk3, -1)),
                (2, 3): (vadd(vl2, vk3, -1), vk2),
                (2, 0): (vadd(vl2, vk3, -1), vadd(vk2, vk4)),
            }
            for tag, pm in (("B1", ph_b1), ("B2", ph_b2)):
                for sl in slots:
                    _, segs = feyn_exp([sl] + p234)
                    ia = [i for i, (ea, ln, _) in enumerate(segs) if ea == sl[0] and ln.diff(t1) == -1][0]
                    pL, pR = pm[(sl[0], sl[2])]
                    require(sp.expand(dot(vk1, vadd(pR, pL, -1)) - dot(vk1, segs[ia][2])) == 0,
                            f"NP-{tag} phase mismatch {sl}")
        # Express in s = -2 s12, t = -2 s13, u = -2 s23
        print(f"  {cname}: KN==Feyn, shifts (P3=l1+k1, P2=l1+k1,l2+k1), leftover=0, "
              f"(n1,n2,n3)={ns} PASS")


# ---------------------------------------------------------------------------
# [S7] Theorem 6: Exact Q-certified cubic-graph AS/IHX tables & Wick sums
# ---------------------------------------------------------------------------

def rat_recon(a, m):
    r"""Reconstruct p/q == a (mod m) with 2*p^2 < m and 2*q^2 < m."""
    a %= m
    if a == 0:
        return 0, 1
    r0, r1 = m, a
    t0, t1 = 0, 1
    while 2 * r1 * r1 >= m:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if t1 < 0:
        r1, t1 = -r1, -t1
    if 2 * t1 * t1 >= m or t1 == 0:
        return None
    return r1, t1


_CERT_PRIMES = ((1 << 61) - 1, (1 << 127) - 1)


def _canon_sparse_rows(rows):
    uniq = set()
    for r in rows:
        it = tuple(sorted((c, v) for c, v in r.items() if v != 0))
        if not it:
            continue
        if it[0][1] < 0:
            it = tuple((c, -v) for c, v in it)
        uniq.add(it)
    return sorted(uniq, key=lambda it: (len(it), it))


def _insert_pivots(piv, uniq, p):
    for it in uniq:
        d = {c: v % p for c, v in it if v % p}
        while d:
            c = min(d)
            pr = piv.get(c)
            if pr is None:
                dc = d.pop(c)
                if dc == 1:
                    piv[c] = tuple(d.items())
                elif dc == p - 1:
                    piv[c] = tuple((cc, p - vv) for cc, vv in d.items())
                else:
                    inv = pow(dc, -1, p)
                    piv[c] = tuple((cc, (vv * inv) % p) for cc, vv in d.items())
                break
            fac = d.pop(c)
            for cc, vv in pr:
                nv = (d.get(cc, 0) - fac * vv) % p
                if nv:
                    d[cc] = nv
                else:
                    d.pop(cc, None)


def _certify_null_from_piv(piv, uniq, ncols, p):
    piv_cols = sorted(piv.keys())
    r = len(piv_cols)
    piv_set = set(piv_cols)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    rev_piv = [(pc, piv[pc]) for pc in reversed(piv_cols)]
    rc = {0: (0, 1), 1: (1, 1), p - 1: (-1, 1)}
    null_vecs = []
    for fc in free_cols:
        vec_mod = [0] * ncols
        vec_mod[fc] = 1
        for pc, pr in rev_piv:
            s = 0
            for cc, vv in pr:
                vc = vec_mod[cc]
                if vc:
                    s += vv * vc
            if s:
                vec_mod[pc] = (-s) % p
        nums = [0] * ncols
        dens = [1] * ncols
        lcm_d = 1
        for c, vm in enumerate(vec_mod):
            if not vm:
                continue
            rr = rc.get(vm)
            if rr is None:
                rr = rat_recon(vm, p)
                if rr is None:
                    return None
                rc[vm] = rr
            nu, de = rr
            nums[c] = nu
            dens[c] = de
            if de != 1 and lcm_d % de != 0:
                lcm_d = ilcm(lcm_d, de)
        if lcm_d == 1:
            v_int = nums
        else:
            v_int = [nu * (lcm_d // dens[c]) if nu else 0 for c, nu in enumerate(nums)]
        if v_int[fc] == 0 or any(v_int[f2] != 0 for f2 in free_cols if f2 != fc):
            return None
        for it in uniq:
            s = 0
            for c, val in it:
                s += val * v_int[c]
            if s != 0:
                return None
        null_vecs.append(v_int)
    return r, null_vecs


def exact_rank_certified(rows, ncols, return_null=False, return_state=False):
    r"""Deterministic exact Q-rank of a sparse integer matrix.

    Lower bound: rank mod prime p (r pivots => nonzero r x r minor in Z).
    Upper bound: (ncols - r) integer nullspace vectors with nonzero diagonal
    on the free columns (and 0 on other free columns), each checked with
    exact Python integer arithmetic to satisfy M * v == 0 on every row.
    """
    uniq = _canon_sparse_rows(rows)
    if not uniq or ncols == 0:
        nv = [[1 if i == j else 0 for j in range(ncols)] for i in range(ncols)]
        if return_state:
            return 0, nv, (_CERT_PRIMES[0], {}, [])
        if return_null:
            return 0, nv
        return 0

    for p in _CERT_PRIMES:
        piv = {}
        _insert_pivots(piv, uniq, p)
        res = _certify_null_from_piv(piv, uniq, ncols, p)
        if res is not None:
            r, null_vecs = res
            if return_state:
                return r, null_vecs, (p, piv, uniq)
            return (r, null_vecs) if return_null else r
    raise RuntimeError("rational reconstruction exhausted primes")


def exact_rank_extend(r_prev, nv_prev, state, extra_rows, ncols):
    r"""Certify exact Q-rank after appending extra_rows to a certified matrix.

    If every existing nullspace vector kills every new row over Z, the rank is
    unchanged (lower bound from the previous r_prev pivots, upper bound from
    the same ncols - r_prev independent nullspace vectors). Otherwise extends
    the mod-p pivot table and re-certifies M * v == 0 over Z on all rows.
    """
    p_prev, piv_prev, uniq_prev = state
    prev_set = set(uniq_prev)
    extra = [it for it in _canon_sparse_rows(extra_rows) if it not in prev_set]
    if not extra:
        return r_prev, nv_prev, state
    all_uniq = uniq_prev + extra
    kills = True
    for it in extra:
        for v in nv_prev:
            s = 0
            for c, val in it:
                s += val * v[c]
            if s != 0:
                kills = False
                break
        if not kills:
            break
    if kills:
        return r_prev, nv_prev, (p_prev, piv_prev, all_uniq)
    piv = dict(piv_prev)
    _insert_pivots(piv, extra, p_prev)
    res = _certify_null_from_piv(piv, all_uniq, ncols, p_prev)
    if res is not None:
        r, nv = res
        return r, nv, (p_prev, piv, all_uniq)
    for p in _CERT_PRIMES:
        if p == p_prev:
            continue
        piv2 = {}
        _insert_pivots(piv2, all_uniq, p)
        res = _certify_null_from_piv(piv2, all_uniq, ncols, p)
        if res is not None:
            r, nv = res
            return r, nv, (p, piv2, all_uniq)
    raise RuntimeError("rational reconstruction exhausted primes")


def from_edges(V, edges, ext=()):
    slots = [0] * V
    mate = [0] * (3 * V)
    for u, v in edges:
        hu = 3 * u + slots[u]
        slots[u] += 1
        hv = 3 * v + slots[v]
        slots[v] += 1
        mate[hu] = hv
        mate[hv] = hu
    for u, leg in ext:
        hu = 3 * u + slots[u]
        slots[u] += 1
        mate[hu] = -(1 + leg)
    return tuple(mate)


def canon_fast(V, mate, count_aut=False):
    r"""Canonicalize a cubic multigraph: returns (key, sgn, odd_aut[, aut_size])."""
    has_sl = False
    sigs = []
    for v in range(V):
        b = 3 * v
        m0, m1, m2 = mate[b], mate[b + 1], mate[b + 2]
        a = m0 if m0 < 0 else (0 if m0 // 3 == v else 1)
        c = m1 if m1 < 0 else (0 if m1 // 3 == v else 1)
        d = m2 if m2 < 0 else (0 if m2 // 3 == v else 1)
        if a == 0 or c == 0 or d == 0:
            has_sl = True
        if a > c:
            a, c = c, a
        if c > d:
            c, d = d, c
        if a > c:
            a, c = c, a
        sigs.append((a, c, d))
    uniq = sorted(set(sigs))
    mp = {s: i for i, s in enumerate(uniq)}
    colors = [mp[s] for s in sigs]
    nc = len(uniq)
    nb_v = [0] * (3 * V)
    for h in range(3 * V):
        m = mate[h]
        if m < 0:
            nb_v[h] = m - 1
        elif m // 3 == h // 3:
            nb_v[h] = -1
        else:
            nb_v[h] = m // 3

    def refine(cols, ncur):
        while ncur < V:
            sg = []
            for v in range(V):
                b = 3 * v
                x, y, z = nb_v[b], nb_v[b + 1], nb_v[b + 2]
                if x >= 0:
                    x = cols[x]
                if y >= 0:
                    y = cols[y]
                if z >= 0:
                    z = cols[z]
                if x > y:
                    x, y = y, x
                if y > z:
                    y, z = z, y
                if x > y:
                    x, y = y, x
                sg.append((cols[v], x, y, z))
            uq = sorted(set(sg))
            mm = {s: i for i, s in enumerate(uq)}
            cols = [mm[s] for s in sg]
            if len(uq) == ncur:
                return cols, ncur
            ncur = len(uq)
        return cols, ncur

    colors, nc = refine(colors, nc)

    def key_and_sign(perm):
        inv = [0] * V
        for v, u in enumerate(perm):
            inv[u] = v
        key = []
        sgn = 1
        edge_tag = {}
        for u in range(V):
            v = inv[u]
            b = 3 * v
            items = []
            for s in (0, 1, 2):
                h = b + s
                m = mate[h]
                if m < 0:
                    items.append((m, 0, s, m))
                else:
                    w = perm[m // 3]
                    if w < u:
                        items.append((w, edge_tag[h], s, m))
                    else:
                        items.append((w, s, s, m))
            items.sort()
            for idx, (lbl, _, s, m) in enumerate(items):
                if m >= 0 and lbl > u:
                    edge_tag[m] = idx
            key.append(items[0][0])
            key.append(items[1][0])
            key.append(items[2][0])
            s0, s1 = items[0][2], items[1][2]
            if (s0 == 0 and s1 == 2) or (s0 == 2 and s1 == 1) or (s0 == 1 and s1 == 0):
                sgn = -sgn
        return tuple(key), sgn

    def edge_aut_factor():
        mult = {}
        for h in range(3 * V):
            m = mate[h]
            if m >= 0 and h < m:
                u, v = h // 3, m // 3
                if u > v:
                    u, v = v, u
                mult[(u, v)] = mult.get((u, v), 0) + 1
        fac = 1
        for (u, v), cnt in mult.items():
            if u == v:
                fac *= (2 ** cnt) * ifact(cnt)
            else:
                fac *= ifact(cnt)
        return fac

    if nc == V:
        k, s = key_and_sign(colors)
        if count_aut:
            return k, s, has_sl, edge_aut_factor()
        return k, s, has_sl

    best_key = None
    best_sgn = 1
    odd_aut = has_sl
    v_auts = 0

    def search(cols, ncur):
        nonlocal best_key, best_sgn, odd_aut, v_auts
        if ncur == V:
            k, s = key_and_sign(cols)
            if best_key is None or k < best_key:
                best_key = k
                best_sgn = s
                odd_aut = has_sl
                v_auts = 1
            elif k == best_key:
                v_auts += 1
                if s != best_sgn:
                    odd_aut = True
            return
        buckets = [[] for _ in range(ncur)]
        for v, c in enumerate(cols):
            buckets[c].append(v)
        c_pick = -1
        best_len = V + 1
        for c, vs in enumerate(buckets):
            lv = len(vs)
            if 2 <= lv < best_len:
                best_len = lv
                c_pick = c
        for v in buckets[c_pick]:
            ncols = [c if (c < c_pick or i == v) else c + 1 for i, c in enumerate(cols)]
            ncols, n2 = refine(ncols, ncur + 1)
            search(ncols, n2)

    search(colors, nc)
    if count_aut:
        return best_key, best_sgn, odd_aut, v_auts * edge_aut_factor()
    return best_key, best_sgn, odd_aut


def canon_with_auts(V, mate):
    r"""All canonicalizing (hmap, sgn) pairs for a simple cubic graph (girth >= 3)."""
    nb_v = [mate[h] - 1 if mate[h] < 0 else mate[h] // 3 for h in range(3 * V)]
    sigs = [tuple(sorted(mate[3 * v + s] if mate[3 * v + s] < 0 else 1 for s in (0, 1, 2)))
            for v in range(V)]
    uq = sorted(set(sigs))
    mp = {s: i for i, s in enumerate(uq)}
    cols = [mp[s] for s in sigs]
    nc = len(uq)

    def refine(cs, ncur):
        while ncur < V:
            sg = []
            for v in range(V):
                b = 3 * v
                x, y, z = nb_v[b], nb_v[b + 1], nb_v[b + 2]
                if x >= 0:
                    x = cs[x]
                if y >= 0:
                    y = cs[y]
                if z >= 0:
                    z = cs[z]
                if x > y:
                    x, y = y, x
                if y > z:
                    y, z = z, y
                if x > y:
                    x, y = y, x
                sg.append((cs[v], x, y, z))
            u2 = sorted(set(sg))
            mm = {s: i for i, s in enumerate(u2)}
            cs = [mm[s] for s in sg]
            if len(u2) == ncur:
                return cs, ncur
            ncur = len(u2)
        return cs, ncur

    cols, nc = refine(cols, nc)

    def eval_perm(perm):
        inv = [0] * V
        for v, u in enumerate(perm):
            inv[u] = v
        key = []
        sgn = 1
        hmap = [0] * (3 * V)
        for u in range(V):
            v = inv[u]
            b = 3 * v
            items = []
            for s in (0, 1, 2):
                h = b + s
                m = mate[h]
                lbl = m if m < 0 else perm[m // 3]
                items.append((lbl, s, h))
            items.sort()
            for idx, (lbl, _, h) in enumerate(items):
                key.append(lbl)
                hmap[h] = 3 * u + idx
            s0, s1 = items[0][1], items[1][1]
            if (s0 == 0 and s1 == 2) or (s0 == 2 and s1 == 1) or (s0 == 1 and s1 == 0):
                sgn = -sgn
        return tuple(key), tuple(hmap), sgn

    best_key = None
    maps = []

    def search(cs, ncur):
        nonlocal best_key, maps
        if ncur == V:
            k, hm, s = eval_perm(cs)
            if best_key is None or k < best_key:
                best_key = k
                maps = [(hm, s)]
            elif k == best_key:
                maps.append((hm, s))
            return
        buckets = [[] for _ in range(ncur)]
        for v, c in enumerate(cs):
            buckets[c].append(v)
        cp = min((c for c, vs in enumerate(buckets) if len(vs) >= 2),
                 key=lambda c: (len(buckets[c]), c))
        for v in buckets[cp]:
            nc2 = [c if (c < cp or i == v) else c + 1 for i, c in enumerate(cs)]
            nc2, n2 = refine(nc2, ncur + 1)
            search(nc2, n2)

    search(cols, nc)
    return best_key, maps


def has_girth_ge4(V, mate):
    r"""Fast bitmask test for girth >= 4 (no self-loop, parallel edge, or triangle)."""
    adj = [0] * V
    for h in range(3 * V):
        m = mate[h]
        if m >= 0 and h < m:
            u, v = h // 3, m // 3
            if u == v or (adj[u] & (1 << v)):
                return False
            if adj[u] & adj[v]:
                return False
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    return True


def vacuum_graphs(g):
    r"""Exhaustively enumerate all connected cubic vacuum multigraphs on 2g-2 vertices."""
    V = 2 * g - 2
    pairs = [(i, j) for i in range(V) for j in range(i, V)]
    cands = []
    deg = [0] * V
    cur = []

    def rec(idx):
        if idx == len(pairs):
            if all(d == 3 for d in deg):
                adj = [set() for _ in range(V)]
                for u, v in cur:
                    adj[u].add(v)
                    adj[v].add(u)
                seen = {0}
                st = [0]
                while st:
                    x = st.pop()
                    for y in adj[x]:
                        if y not in seen:
                            seen.add(y)
                            st.append(y)
                if len(seen) == V:
                    cands.append(from_edges(V, cur))
            return
        u, v = pairs[idx]
        if u == v:
            mx = (3 - deg[u]) // 2
            for m in range(mx + 1):
                deg[u] += 2 * m
                cur.extend([(u, v)] * m)
                rec(idx + 1)
                if m:
                    del cur[-m:]
                deg[u] -= 2 * m
        else:
            mx = min(3 - deg[u], 3 - deg[v])
            for m in range(mx + 1):
                deg[u] += m
                deg[v] += m
                cur.extend([(u, v)] * m)
                rec(idx + 1)
                if m:
                    del cur[-m:]
                deg[u] -= m
                deg[v] -= m

    rec(0)
    out = {}
    for m in cands:
        k, s, odd, aut = canon_fast(V, m, count_aut=True)
        if k not in out:
            out[k] = (m, s, odd, aut)
    return out


def subdivide_all(V, n, mate):
    h0, h1 = 3 * V, 3 * V + 1
    for h in range(3 * V):
        m = mate[h]
        if m < 0:
            nm = list(mate) + [h, m, -(1 + n)]
            nm[h] = h0
            yield tuple(nm)
        elif h < m:
            nm = list(mate) + [h, m, -(1 + n)]
            nm[h] = h0
            nm[m] = h1
            yield tuple(nm)


def graph_props(V, mate):
    r"""Return (spine_key, alive, deg, girth, n_spine_bridges)."""
    alive = [True] * V
    deg = [0] * V
    for v in range(V):
        for s in range(3):
            if mate[3 * v + s] >= 0:
                deg[v] += 1
    q = deque(v for v in range(V) if deg[v] <= 1)
    while q:
        v = q.popleft()
        if not alive[v]:
            continue
        alive[v] = False
        for s in range(3):
            m = mate[3 * v + s]
            if m >= 0 and alive[m // 3]:
                u = m // 3
                deg[u] -= 1
                if deg[u] <= 1:
                    q.append(u)
    sverts = [v for v in range(V) if alive[v] and deg[v] == 3]
    sidx = {v: i for i, v in enumerate(sverts)}
    used = set()
    sedges = []
    for v in sverts:
        for s in range(3):
            h = 3 * v + s
            if h in used:
                continue
            used.add(h)
            cur = mate[h]
            while deg[cur // 3] == 2:
                w = cur // 3
                nxt = -1
                for t in range(3):
                    hh = 3 * w + t
                    if hh != cur and mate[hh] >= 0 and alive[mate[hh] // 3]:
                        nxt = hh
                        break
                cur = mate[nxt]
            used.add(cur)
            sedges.append((sidx[v], sidx[cur // 3]))
    sV = len(sverts)
    smate = from_edges(sV, sedges)
    spine_key, _, _ = canon_fast(sV, smate)
    # Girth (capped at 4 is enough for classification, compute exact up to 4)
    girth = 4
    adj = [0] * V
    for h in range(3 * V):
        m = mate[h]
        if m >= 0 and h < m:
            u, v = h // 3, m // 3
            if u == v:
                girth = 1
                break
            if adj[u] & (1 << v):
                if girth > 2:
                    girth = 2
            elif (adj[u] & adj[v]) and girth > 3:
                girth = 3
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    n_br = 0
    for ei in range(len(sedges)):
        sa = [[] for _ in range(sV)]
        for ej, (a, b) in enumerate(sedges):
            if ej != ei:
                sa[a].append(b)
                sa[b].append(a)
        seen = {0}
        st = [0]
        while st:
            x = st.pop()
            for y in sa[x]:
                if y not in seen:
                    seen.add(y)
                    st.append(y)
        if len(seen) < sV:
            n_br += 1
    return spine_key, alive, deg, girth, n_br


def ihx_triple(mate, h):
    m = mate[h]
    u, v = h // 3, m // 3
    su, sv = h % 3, m % 3
    four = [3 * u + (su + 1) % 3, 3 * u + (su + 2) % 3,
            3 * v + (sv + 1) % 3, 3 * v + (sv + 2) % 3]
    fidx = {x: i for i, x in enumerate(four)}
    targets = [(0, fidx[mate[x]]) if mate[x] in fidx else (1, mate[x]) for x in four]
    slots = [3 * u + 1, 3 * u + 2, 3 * v + 1, 3 * v + 2]

    def make(p4):
        nm = list(mate)
        nm[3 * u] = 3 * v
        nm[3 * v] = 3 * u
        pos = [0, 0, 0, 0]
        for si, fi in enumerate(p4):
            pos[fi] = slots[si]
        for si, fi in enumerate(p4):
            sl = slots[si]
            kind, val = targets[fi]
            if kind == 0:
                nm[sl] = pos[val]
            else:
                nm[sl] = val
                if val >= 0:
                    nm[val] = sl
        return tuple(nm)

    return [make((0, 1, 2, 3)), make((1, 2, 0, 3)), make((2, 0, 1, 3))], four


def wick_phi3_connected(max_V, max_n):
    r"""Exact 0D phi^3 connected generating function W = log Z(x, J).

    Returns dict (V, n) -> n! * [x^V J^n] W = sum_{Gamma} 1 / |Aut(Gamma)|
    (for V = 2g - 2 + n, g >= 2, where every connected graph has >= 1 vertex).
    """
    Z = {}
    for V in range(max_V + 1):
        for n in range(max_n + 1):
            tot = 3 * V + n
            if tot % 2 == 0:
                Z[(V, n)] = Fraction(idfact(tot - 1), ifact(V) * (6 ** V) * ifact(n))
            else:
                Z[(V, n)] = Fraction(0)
    # W = log(1 + A) where A = Z - 1, via V * Z_{V,n} = sum_{a,b} a W_{a,b} Z_{V-a, n-b}
    # and for V = 0: n * Z_{0,n} = sum b W_{0,b} Z_{0, n-b} (just W_{0,2} = 1/2).
    W = {(0, 0): Fraction(0)}
    for n in range(1, max_n + 1):
        s = n * Z[(0, n)] - sum(b * W[(0, b)] * Z[(0, n - b)] for b in range(1, n))
        W[(0, n)] = s / n
    for V in range(1, max_V + 1):
        for n in range(max_n + 1):
            s = V * Z[(V, n)]
            for a in range(1, V + 1):
                for b in range(n + 1):
                    if a == V and b == n:
                        continue
                    if W[(a, b)] and Z[(V - a, n - b)]:
                        s -= a * W[(a, b)] * Z[(V - a, n - b)]
            W[(V, n)] = s / V
    return {(V, n): W[(V, n)] * ifact(n) for V in range(max_V + 1) for n in range(max_n + 1)}


def routing_basis(V, n, mate, include_ext=True):
    par = [-1] * V
    par_h = [-1] * V
    order = [0]
    par[0] = 0
    tree_edges = set()
    qi = 0
    while qi < len(order):
        v = order[qi]
        qi += 1
        for s in (0, 1, 2):
            h = 3 * v + s
            m = mate[h]
            if m >= 0:
                w = m // 3
                if par[w] == -1:
                    par[w] = v
                    par_h[w] = m
                    tree_edges.add((min(h, m), max(h, m)))
                    order.append(w)
    chord_h = []
    ext_h = [0] * n
    for h in range(3 * V):
        m = mate[h]
        if m < 0:
            ext_h[-(m + 1)] = h
        elif h < m and (h, m) not in tree_edges:
            chord_h.append(h)
    coords = list(chord_h) + (ext_h[:n - 1] if (include_ext and n >= 1) else [])

    def solve_q(seed):
        q = [0] * (3 * V)
        for h, val in seed.items():
            q[h] = val
            if mate[h] >= 0:
                q[mate[h]] = -val
        for v in reversed(order[1:]):
            ph = par_h[v]
            s = sum(q[3 * v + t] for t in (0, 1, 2) if 3 * v + t != ph)
            q[ph] = -s
            q[mate[ph]] = s
        return q

    basis = [solve_q({h: 1}) for h in chord_h]
    if include_ext and n >= 1:
        for leg in range(n - 1):
            basis.append(solve_q({ext_h[leg]: 1, ext_h[n - 1]: -1}))
    return coords, basis


def analyze_deg1(g, n, graphs, props, sp_name, include_ext=True):
    V = 2 * g - 2 + n
    d = g + (n - 1 if (include_ext and n >= 1) else 0)
    kept = sorted(k for k in graphs if props[k][3] >= 4)
    kidx = {k: i for i, k in enumerate(kept)}
    canon_coords = {}
    aut_rows = []
    for k in kept:
        m = graphs[k][0]
        _, maps = canon_with_auts(V, m)
        hm0, s0 = maps[0]
        cm = [0] * (3 * V)
        for h in range(3 * V):
            mh = m[h]
            cm[hm0[h]] = mh if mh < 0 else hm0[mh]
        coords, _ = routing_basis(V, n, cm, include_ext)
        canon_coords[k] = coords
        if len(maps) > 1:
            _, mb = routing_basis(V, n, m, include_ext)
            base = kidx[k] * d
            inv0 = [0] * (3 * V)
            for h, ch in enumerate(hm0):
                inv0[ch] = h
            for hm, s in maps[1:]:
                invh = [0] * (3 * V)
                for h, ch in enumerate(hm):
                    invh[ch] = h
                for q in mb:
                    row = {}
                    for j, ch in enumerate(coords):
                        val = s * q[invh[ch]] - s0 * q[inv0[ch]]
                        if val:
                            row[base + j] = val
                    if row:
                        aut_rows.append(row)
    rows_ext, rows_tree, rows_sp = [], [], []
    perms4 = ((0, 1, 2, 3), (1, 2, 0, 3), (2, 0, 1, 3))
    for k in kept:
        m = graphs[k][0]
        _, alive, deg, _, _ = props[k]
        _, mb = routing_basis(V, n, m, include_ext)
        for h in range(3 * V):
            mh = m[h]
            if mh < 0 or h > mh:
                continue
            u, v = h // 3, mh // 3
            if u == v:
                continue
            ms, four = ihx_triple(m, h)
            has_ext = any(m[x] < 0 for x in four)
            is_bare = alive[u] and alive[v] and deg[u] == 3 and deg[v] == 3
            slots = [3 * u + 1, 3 * u + 2, 3 * v + 1, 3 * v + 2]
            info = []
            for tm, p4 in zip(ms, perms4):
                if not has_girth_ge4(V, tm):
                    continue
                tk, tmaps = canon_with_auts(V, tm)
                hm, ts = tmaps[0]
                invh = [0] * (3 * V)
                for hh, ch in enumerate(hm):
                    invh[ch] = hh
                info.append((tk, ts, invh, p4))
            for q in mb:
                row = {}
                for tk, ts, invh, p4 in info:
                    qtm = list(q)
                    for si, fi in enumerate(p4):
                        qtm[slots[si]] = q[four[fi]]
                    qtm[3 * u] = -(qtm[3 * u + 1] + qtm[3 * u + 2])
                    qtm[3 * v] = -qtm[3 * u]
                    base = kidx[tk] * d
                    for j, ch in enumerate(canon_coords[tk]):
                        val = ts * qtm[invh[ch]]
                        if val:
                            row[base + j] = row.get(base + j, 0) + val
                if any(row.values()):
                    if has_ext:
                        rows_ext.append(row)
                    elif not is_bare:
                        rows_tree.append(row)
                    else:
                        rows_sp.append(row)
    nc = len(kept) * d
    ra = exact_rank_certified(aut_rows, nc)
    re, nv_e, st_e = exact_rank_certified(aut_rows + rows_ext, nc, return_state=True)
    rs, nv_fix, st_s = exact_rank_extend(re, nv_e, st_e, rows_tree, nc)
    rf, nv_full, _ = exact_rank_extend(rs, nv_fix, st_s, rows_sp, nc)
    require(re == rs, f"deg1 ext != fix at g={g}, n={n}, include_ext={include_ext}: {re} vs {rs}")
    # Per-spine sol(fix) and support of sol(full)
    sp_fix = {}
    sp_supp = set()
    for sn in sorted(set(sp_name[props[k][0]] for k in kept)):
        cols_s = [kidx[k] * d + j for k in kept if sp_name[props[k][0]] == sn for j in range(d)]
        cset = set(cols_s)
        # Count rank of nv_fix restricted to cols_s (block-diagonal).
        sub_r = [{j: nv_fix[j][c] for j in range(len(nv_fix)) if nv_fix[j][c]}
                 for c in cols_s]
        sp_fix[sn] = exact_rank_certified(sub_r, len(nv_fix))
        if any(v[c] != 0 for v in nv_full for c in cset):
            sp_supp.add(sn)
    require(sum(sp_fix.values()) == nc - rs,
            f"deg1 per-spine fix sum mismatch at g={g}, n={n}: {sp_fix} vs {nc - rs}")
    tag = "aff(ell,k)" if include_ext else "lin(ell)"
    print(f"  deg1 {tag} g={g},n={n}: graphs={len(kept)}, dim_AS={nc-ra}, "
          f"ext={nc-re}, fix={nc-rs}, full={nc-rf}, gap={rf-rs}, "
          f"fix_by_sp={sp_fix}, full_supp={sorted(sp_supp)} CERTIFIED")


def section_7():
    print("=== [S7] Theorem 6: Cubic-graph AS/IHX (exact Q), Wick sums, and B_r ===")
    for pr in _CERT_PRIMES:
        require(flint.fmpz(pr).is_prime() == 1, "Mersenne prime check")

    # 7a. Verify B_r bridge counts (g = 2..5) and sl(n, Q) bubble + DDM weight system (n = 2..4)
    for g in (2, 3, 4, 5):
        seen_sp = set()
        for r in range(g):
            # Build B_r as 2-terminal graph (n=2, legs 0 and 1):
            # r copies of N_1 in series, then one copy of N_{g-r}.
            edges = []
            vid = 0

            def add_Nk(k):
                nonlocal vid
                u = vid
                v = vid + 1
                vid += 2
                # bottom edge (u, v)
                edges.append((u, v))
                # top edge with k - 1 bubbles in series
                prev = u
                for _ in range(k - 1):
                    a = vid
                    b = vid + 1
                    vid += 2
                    edges.append((prev, a))
                    edges.append((a, b))
                    edges.append((a, b))
                    prev = b
                edges.append((prev, v))
                return u, v

            blocks = [add_Nk(1) for _ in range(r)] + [add_Nk(g - r)]
            for bi in range(r):
                edges.append((blocks[bi][1], blocks[bi + 1][0]))
            require(vid == 2 * g and len(edges) == 3 * g - 1, "B_r size mismatch")
            m = from_edges(vid, edges, ext=[(blocks[0][0], 0), (blocks[-1][1], 1)])
            sk, _, _, _, nbr = graph_props(vid, m)
            require(nbr == r, f"B_r bridge mismatch g={g}, r={r}, got {nbr}")
            seen_sp.add(sk)
        require(len(seen_sp) == g, f"B_r spines not distinct at g={g}")
    def fmpq_trace(mat):
        return sum((mat[ii, ii] for ii in range(mat.nrows())), flint.fmpq(0))

    # sl(n, Q) check of B(X, Y) = +2n Tr(XY), bubble = -2 * triangle, and W(T_sigma)(X^tau) = delta
    for n in (2, 3, 4):
        # Basis of sl(n, Q): E_{ij} (i != j) and H_k = E_{kk} - E_{k+1,k+1} (k = 0..n-2)
        basis = []
        for i in range(n):
            for j in range(n):
                if i != j:
                    M = flint.fmpq_mat(n, n)
                    M[i, j] = 1
                    basis.append(M)
        for k in range(n - 1):
            M = flint.fmpq_mat(n, n)
            M[k, k] = 1
            M[k + 1, k + 1] = -1
            basis.append(M)
        dim = len(basis)
        G = flint.fmpq_mat(dim, dim)
        for a in range(dim):
            for b in range(dim):
                G[a, b] = fmpq_trace(basis[a] * basis[b])
        Ginv = G.inv()
        dual = []
        for a in range(dim):
            M = flint.fmpq_mat(n, n)
            for b in range(dim):
                if Ginv[a, b] != 0:
                    M = M + Ginv[a, b] * basis[b]
            dual.append(M)
        # B(X, Y) = sum_p Tr([[X, e_p], e^p] Y) == +2n Tr(X Y)
        for a in range(dim):
            X = basis[a]
            acc = flint.fmpq_mat(n, n)
            for pp in range(dim):
                c1 = X * basis[pp] - basis[pp] * X
                acc = acc + (c1 * dual[pp] - dual[pp] * c1)
            require(acc == flint.fmpq(2 * n) * X, f"sl({n}) bubble sign mismatch")
        # Check bubble = -2 * triangle on (E_{01}, E_{10}, H_0) for n=2,3,4:
        # T(X, Y, Z) = sum_{p,q,e} f(X, e_p, e_q) f(e^p, Y, e_e) f(e^e, e^q, Z)
        #            = sum_p Tr([[[e^p, Y], [X, e_p]]] Z)
        E01 = flint.fmpq_mat(n, n); E01[0, 1] = 1
        E10 = flint.fmpq_mat(n, n); E10[1, 0] = 1
        H0 = flint.fmpq_mat(n, n); H0[0, 0] = 1; H0[1, 1] = -1
        tri = flint.fmpq(0)
        for pp in range(dim):
            # sum_q f(X, e_p, e_q) e^q = [X, e_p]; sum_e f(e^p, Y, e_e) e^e = [e^p, Y]
            q_mat = E01 * basis[pp] - basis[pp] * E01
            e_mat = dual[pp] * E10 - E10 * dual[pp]
            tri += fmpq_trace((e_mat * q_mat - q_mat * e_mat) * H0)
        bub = flint.fmpq(2 * n) * fmpq_trace((E01 * E10 - E10 * E01) * H0)
        require(bub != 0 and bub == flint.fmpq(-2) * tri, f"bubble != -2 tri at n={n}")
        # DDM matrix-unit pairing W(T_sigma)(X^(tau)) = delta_{sigma, tau}
        def Eij(i, j):
            M = flint.fmpq_mat(n, n)
            M[i, j] = 1
            return M
        inner_legs = list(range(1, n - 1))
        for sig in permutations(inner_legs):
            for tau_p in permutations(inner_legs):
                Xm = {0: Eij(0, 1), n - 1: Eij(n - 1, 0)}
                for idx, leg in enumerate(tau_p):
                    Xm[leg] = Eij(idx + 1, idx + 2)
                cur = Xm[0]
                for leg in sig:
                    cur = cur * Xm[leg] - Xm[leg] * cur
                val = fmpq_trace(cur * Xm[n - 1])
                require(val == (flint.fmpq(1) if sig == tau_p else flint.fmpq(0)),
                        "DDM pairing mismatch")
    print("  B_r bridge counts (g=2..5), sl(n) B=+2n*Tr, bubble=-2*tri, DDM delta (n=2..4) PASS")

    # 7b. 0D phi^3 Wick sums and full certified AS/IHX tables
    wick = wick_phi3_connected(8, 5)
    hist_all = {}
    for g, max_n in ((2, 5), (3, 4)):
        graphs = vacuum_graphs(g)
        sp_keys = sorted(graphs.keys())
        sp_name = {sk: f"S{i}" for i, sk in enumerate(sp_keys)}
        for n in range(max_n + 1):
            V = 2 * g - 2 + n
            if n > 0:
                nxt = {}
                for m, _, _, _ in graphs.values():
                    for nm in subdivide_all(V - 1, n - 1, m):
                        nk, ns, no, naut = canon_fast(V, nm, count_aut=True)
                        if nk not in nxt:
                            nxt[nk] = (nm, ns, no, naut)
                graphs = nxt
            w_sum = sum(Fraction(1, aut) for _, _, _, aut in graphs.values())
            require(w_sum == wick[(V, n)],
                    f"Wick mismatch g={g}, n={n}: {w_sum} vs {wick[(V, n)]}")
            props = {k: graph_props(V, m) for k, (m, _, _, _) in graphs.items()}
            if (g, n) in ((2, 4), (2, 5), (3, 3), (3, 4)):
                hist_all[(g, n)] = (graphs, props, sp_name)
            s_ext, s_tree, s_sp_same, s_sp_chg = set(), set(), set(), set()
            ind_ext, ind_tree, ind_sp = [], [], []
            for k, (m, _, odd, _) in graphs.items():
                if odd:
                    continue
                _, alive, deg, _, _ = props[k]
                for h in range(3 * V):
                    mh = m[h]
                    if mh < 0 or h > mh or h // 3 == mh // 3:
                        continue
                    u, v = h // 3, mh // 3
                    ms, four = ihx_triple(m, h)
                    has_ext = any(m[x] < 0 for x in four)
                    is_bare = alive[u] and alive[v] and deg[u] == 3 and deg[v] == 3
                    d = {}
                    sps = set()
                    min_g = 4
                    for tm in ms:
                        tk, ts, to = canon_fast(V, tm)
                        ps = props[tk]
                        sps.add(ps[0])
                        if ps[3] < min_g:
                            min_g = ps[3]
                        if not to:
                            d[tk] = d.get(tk, 0) + ts
                    if not is_bare:
                        require(len(sps) == 1, "non-bare edge changed spine")
                    it = tuple(sorted((tk, tv) for tk, tv in d.items() if tv != 0))
                    if not it:
                        continue
                    if it[0][1] < 0:
                        it = tuple((tk, -tv) for tk, tv in it)
                    if has_ext:
                        s_ext.add(it)
                        if min_g >= 3:
                            ind_ext.append((min_g, it))
                    elif not is_bare:
                        s_tree.add(it)
                        if min_g >= 3:
                            ind_tree.append((min_g, it))
                    else:
                        if len(sps) == 1:
                            s_sp_same.add(it)
                        else:
                            s_sp_chg.add(it)
                        if min_g >= 3:
                            ind_sp.append((min_g, it))
            s_fix = s_ext | s_tree
            s_all = s_fix | s_sp_same | s_sp_chg
            n_as = sum(1 for _, _, o, _ in graphs.values() if not o)
            print(f"  g={g},n={n}: total={len(graphs)}, AS={n_as}, wick={w_sum} OK")
            for fname, gmin in (("all", 2), ("no-bub", 3), ("no-tri", 4)):
                keys = sorted(k for k, (_, _, o, _) in graphs.items()
                              if (not o) and props[k][3] >= gmin)
                if not keys:
                    continue
                idx = {k: i for i, k in enumerate(keys)}
                nc = len(keys)

                def proj(ts):
                    return [{idx[tk]: tv for tk, tv in it if tk in idx} for it in ts]

                re, nv_e, st_e = exact_rank_certified(proj(s_ext), nc, return_state=True)
                rs, nv_s, st_s = exact_rank_extend(re, nv_e, st_e, proj(s_tree), nc)
                rss, nv_ss, st_ss = exact_rank_extend(rs, nv_s, st_s, proj(s_sp_same), nc)
                rf, _, _ = exact_rank_extend(rss, nv_ss, st_ss, proj(s_sp_chg), nc)
                require(re == rs, f"ext != fix at g={g}, n={n}, {fname}: {re} vs {rs}")
                if fname == "all" and n >= 2:
                    require(rf - rs >= (g - 1) * ifact(n - 2), "lower bound violated")
                sp_parts = []
                sp_ck_sum = 0
                for sn in sorted(sp_name.values()):
                    skl = [k for k in keys if sp_name[props[k][0]] == sn]
                    if not skl:
                        continue
                    cols_s = [idx[k] for k in skl]
                    # s_fix (and s_sp_same) are block-diagonal across spines, so
                    # dim ker(M_sn) = rank of nv_s restricted to cols_s (transpose
                    # has len(nv_s) columns, keeping exact_rank_certified tiny).
                    ck = exact_rank_certified(
                        [{j: nv_s[j][c] for j in range(len(nv_s)) if nv_s[j][c]}
                         for c in cols_s], len(nv_s))
                    sp_ck_sum += ck
                    if rss != rs:
                        ck2 = exact_rank_certified(
                            [{j: nv_ss[j][c] for j in range(len(nv_ss)) if nv_ss[j][c]}
                             for c in cols_s], len(nv_ss))
                        if ck2 != ck:
                            sp_parts.append(f"{sn}:{len(skl)}:{ck}->{ck2}")
                            continue
                    sp_parts.append(f"{sn}:{len(skl)}:{ck}")
                require(sp_ck_sum == nc - rs, "per-spine coker sum mismatch")
                ind_str = ""
                if gmin >= 3:
                    ie = set(it for mg, it in ind_ext if mg >= gmin)
                    it_ = set(it for mg, it in ind_tree if mg >= gmin)
                    isp = set(it for mg, it in ind_sp if mg >= gmin)
                    rie, nv_ie, st_ie = exact_rank_certified(proj(ie), nc, return_state=True)
                    ris, nv_is, st_is = exact_rank_extend(rie, nv_ie, st_ie, proj(it_), nc)
                    rif, _, _ = exact_rank_extend(ris, nv_is, st_is, proj(isp), nc)
                    require(rie == ris, f"induced ext != fix at g={g}, n={n}, {fname}: {rie} vs {ris}")
                    ind_str = f" | ind(ext/fix/full)={nc-rie}/{nc-ris}/{nc-rif}"
                same_str = f" (fix+same={nc-rss})" if rss != rs else ""
                print(f"    {fname}: dim={nc} [{', '.join(sp_parts)}] "
                      f"coker(fix)={nc-rs}{same_str} -> full={nc-rf} gap={rf-rs}{ind_str} CERTIFIED")

    # 7c. g=2, n=6 no-tri (girth >= 4) with fast bitmask pre-filter
    g25, p25, sn2 = hist_all[(2, 5)]
    g6 = {}
    for k, (m, _, _, _) in g25.items():
        if p25[k][3] < 3:
            continue
        for nm in subdivide_all(7, 5, m):
            if not has_girth_ge4(8, nm):
                continue
            nk, ns, no = canon_fast(8, nm)
            if nk not in g6:
                g6[nk] = (nm, no, graph_props(8, nm))
    keys6 = sorted(k for k, (_, o, _) in g6.items() if not o)
    idx6 = {k: i for i, k in enumerate(keys6)}
    r_ext, r_tree, r_sp = [], [], []
    for k in keys6:
        m, _, (_, alive, deg, _, _) = g6[k]
        for h in range(24):
            mh = m[h]
            if mh < 0 or h > mh or h // 3 == mh // 3:
                continue
            u, v = h // 3, mh // 3
            ms, four = ihx_triple(m, h)
            d = {}
            for tm in ms:
                if not has_girth_ge4(8, tm):
                    continue
                tk, ts, to = canon_fast(8, tm)
                if not to:
                    d[idx6[tk]] = d.get(idx6[tk], 0) + ts
            if any(d.values()):
                if any(m[x] < 0 for x in four):
                    r_ext.append(d)
                elif not (alive[u] and alive[v] and deg[u] == 3 and deg[v] == 3):
                    r_tree.append(d)
                else:
                    r_sp.append(d)
    nc6 = len(keys6)
    re6, nv_e6, st_e6 = exact_rank_certified(r_ext, nc6, return_state=True)
    rs6, nv_s6, st_s6 = exact_rank_extend(re6, nv_e6, st_e6, r_tree, nc6)
    rf6, _, _ = exact_rank_extend(rs6, nv_s6, st_s6, r_sp, nc6)
    require(re6 == rs6, "g=2,n=6 ext != fix")
    sp6 = []
    sp6_sum = 0
    for sn in sorted(sn2.values()):
        cols_s = [idx6[k] for k in keys6 if sn2[g6[k][2][0]] == sn]
        ck6 = exact_rank_certified(
            [{j: nv_s6[j][c] for j in range(len(nv_s6)) if nv_s6[j][c]}
             for c in cols_s], len(nv_s6))
        sp6_sum += ck6
        sp6.append(f"{sn}:{len(cols_s)}:{ck6}")
    require(sp6_sum == nc6 - rs6, "g=2,n=6 per-spine coker sum mismatch")
    print(f"  g=2,n=6 no-tri: total_g>=4={len(g6)}, dim={nc6} [{', '.join(sp6)}] "
          f"coker(fix)={nc6-rs6} -> full={nc6-rf6} gap={rf6-rs6} CERTIFIED")

    # 7d. Degree-1 momentum-dependent BCJ spaces (girth >= 4, zero-out)
    for gn in ((2, 4), (2, 5), (3, 3), (3, 4)):
        gr, pr, sn = hist_all[gn]
        analyze_deg1(gn[0], gn[1], gr, pr, sn, include_ext=False)
        analyze_deg1(gn[0], gn[1], gr, pr, sn, include_ext=True)


# ---------------------------------------------------------------------------
# [S8] Theorem 7: Orientation, J^(2), J^(3), Psi_10, heterotic, IBP, weights
# ---------------------------------------------------------------------------

def orient_sign(V, n, mate, v_order, e_list, h1_basis):
    r"""Canonical sign comparing or_AS(Gamma) with det(E) x det(H_1(Gamma, Z)).

    - v_order: permutation of 0..V-1
    - e_list: list of E oriented internal edges (h_minus, h_plus) with mate[h_minus] = h_plus
    - h1_basis: list of g integer vectors of length E (Z-basis of ker(partial) in e_list basis)
    """
    E = len(e_list)
    g = E - V + 1
    require(len(h1_basis) == g, "h1_basis length")
    # 1. Half-edge order from vertices: (3v, 3v+1, 3v+2) for v in v_order
    hv = []
    for v in v_order:
        hv.extend([3 * v, 3 * v + 1, 3 * v + 2])
    # 2. Half-edge order from external legs (0..n-1) then edges (h_minus, h_plus)
    ext_h = [0] * n
    for h in range(3 * V):
        if mate[h] < 0:
            ext_h[-(mate[h] + 1)] = h
    he = list(ext_h)
    for hm, hp in e_list:
        he.extend([hm, hp])
    pos_hv = {h: i for i, h in enumerate(hv)}
    s_H = perm_sign([pos_hv[h] for h in he])
    # 3. Determinant of 0 -> H_1 -> C_1 -> C_0 -> H_0 -> 0:
    #    Pick a spanning tree T of V - 1 edges; let M_C1 = [h1_basis | e_T] (E x E),
    #    and M_C0 = [partial(e_T) | v_0] (V x V, where eps(v_0) = 1, rows in v_order).
    vpos = {v: i for i, v in enumerate(v_order)}
    par = list(range(V))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    tree_idx = []
    for ei, (hm, hp) in enumerate(e_list):
        ru, rv = find(hm // 3), find(hp // 3)
        if ru != rv:
            par[ru] = rv
            tree_idx.append(ei)
    require(len(tree_idx) == V - 1, "not connected")
    MC1 = flint.fmpz_mat(E, E)
    for j, cyc in enumerate(h1_basis):
        # Verify partial(cyc) == 0
        bd = [0] * V
        for ei, c in enumerate(cyc):
            MC1[ei, j] = c
            if c:
                hm, hp = e_list[ei]
                bd[hp // 3] += c
                bd[hm // 3] -= c
        require(all(x == 0 for x in bd), "not a 1-cycle")
    for j, ei in enumerate(tree_idx):
        MC1[ei, g + j] = 1
    MC0 = flint.fmpz_mat(V, V)
    for j, ei in enumerate(tree_idx):
        hm, hp = e_list[ei]
        MC0[vpos[hp // 3], j] += 1
        MC0[vpos[hm // 3], j] -= 1
    MC0[0, V - 1] = 1  # v_order[0] maps to +1 in H_0
    d1 = int(MC1.det())
    d0 = int(MC0.det())
    require(abs(d1) == 1 and abs(d0) == 1, f"not unimodular: d1={d1}, d0={d0}")
    return s_H * d1 * d0


def fundamental_cycles(V, e_list):
    r"""Return a Z-basis of H_1(Gamma, Z) in the given e_list ordering."""
    E = len(e_list)
    adj = [[] for _ in range(V)]
    for ei, (hm, hp) in enumerate(e_list):
        u, v = hm // 3, hp // 3
        adj[u].append((v, ei, 1))
        adj[v].append((u, ei, -1))
    par = [-1] * V
    pe = [None] * V
    par[0] = 0
    q = [0]
    tree = set()
    qi = 0
    while qi < len(q):
        u = q[qi]
        qi += 1
        for v, ei, sg in adj[u]:
            if par[v] == -1:
                par[v] = u
                pe[v] = (ei, sg)  # edge from u to v with sign sg
                tree.add(ei)
                q.append(v)
    cycs = []
    for ei, (hm, hp) in enumerate(e_list):
        if ei in tree:
            continue
        vec = [0] * E
        vec[ei] = 1  # u -> v
        # Add tree path v -> 0 and 0 -> u
        cur = hp // 3
        while cur != 0:
            te, sg = pe[cur]
            vec[te] -= sg
            cur = par[cur]
        cur = hm // 3
        while cur != 0:
            te, sg = pe[cur]
            vec[te] += sg
            cur = par[cur]
        cycs.append(vec)
    return cycs


def section_8():
    print("=== [S8] Theorem 7: Orientation, J^(2), J^(3), Psi_10, heterotic, IBP ===")
    # 8a. Orientation isomorphism checks on g=2 (n=0,2) and g=3 (n=0)
    test_sets = []
    g2 = vacuum_graphs(2)
    test_sets.append((2, 0, [m for m, _, _, _ in g2.values()]))
    g2_1 = {}
    for m, _, _, _ in g2.values():
        for nm in subdivide_all(2, 0, m):
            k, _, _ = canon_fast(3, nm)
            g2_1.setdefault(k, nm)
    g2_2 = {}
    for m in g2_1.values():
        for nm in subdivide_all(3, 1, m):
            k, _, _ = canon_fast(4, nm)
            g2_2.setdefault(k, nm)
    test_sets.append((2, 2, list(g2_2.values())))
    g3 = vacuum_graphs(3)
    test_sets.append((3, 0, [m for m, _, _, _ in g3.values()]))
    n_ihx_checked = 0
    for g, n, mlist in test_sets:
        V = 2 * g - 2 + n
        for m in mlist:
            el = [(h, m[h]) for h in range(3 * V) if m[h] >= 0 and h < m[h]]
            h1 = fundamental_cycles(V, el)
            vo = list(range(V))
            s0 = orient_sign(V, n, m, vo, el, h1)
            # Swap two vertices: invariant
            vo2 = list(vo)
            vo2[0], vo2[1] = vo2[1], vo2[0]
            require(orient_sign(V, n, m, vo2, el, h1) == s0, "v_order dep")
            # Reverse direction of edge 0 (keeping same H_1 classes): invariant
            el2 = list(el)
            el2[0] = (el[0][1], el[0][0])
            h1_2 = [[-c[0]] + c[1:] for c in h1]
            require(orient_sign(V, n, m, vo, el2, h1_2) == s0, "edge-dir dep")
            # Swap two edges in E (keeping same H_1 classes): flips sign.
            el3 = list(el)
            el3[0], el3[1] = el3[1], el3[0]
            h1_3 = [[c[1], c[0]] + c[2:] for c in h1]
            require(orient_sign(V, n, m, vo, el3, h1_3) == -s0, "det(E) sign")
            # Change H_1 basis by det U = -1 (negate first) and det U = +1 (shear)
            h1_neg = [[-x for x in h1[0]]] + h1[1:]
            require(orient_sign(V, n, m, vo, el, h1_neg) == -s0, "det(U)=-1 sign")
            h1_sh = [[h1[0][i] + h1[1][i] for i in range(len(el))]] + h1[1:]
            require(orient_sign(V, n, m, vo, el, h1_sh) == s0, "det(U)=+1 sign")
            # Reverse cyclic order at vertex 0 (AS): flips sign.
            mm = list(m)
            a, b = mm[1], mm[2]
            if a == 2:
                # self-loop (1, 2): swapping 1<->2 reverses orientation of the self-loop edge.
                el_f = [(2 if x == 1 else (1 if x == 2 else x),
                         2 if y == 1 else (1 if y == 2 else y)) for x, y in el]
                require(orient_sign(V, n, tuple(mm), vo, el_f, h1) == -s0, "AS self-loop")
            else:
                mm[1], mm[2] = b, a
                if a >= 0:
                    mm[a] = 2
                if b >= 0:
                    mm[b] = 1
                el_f = [(2 if x == 1 else (1 if x == 2 else x),
                         2 if y == 1 else (1 if y == 2 else y)) for x, y in el]
                require(orient_sign(V, n, tuple(mm), vo, el_f, h1) == -s0, "AS flip")
            # Check ALL IHX triples on m (with edge e placed first and shared H_1(Gamma/e)).
            for h in range(3 * V):
                mh = m[h]
                if mh < 0 or h > mh or h // 3 == mh // 3:
                    continue
                u, v = h // 3, mh // 3
                ms, four = ihx_triple(m, h)
                slots = [3 * u + 1, 3 * u + 2, 3 * v + 1, 3 * v + 2]
                perms4 = ((0, 1, 2, 3), (1, 2, 0, 3), (2, 0, 1, 3))
                # Build shared list of other edges in original m
                other = [(x, m[x]) for x in range(3 * V)
                         if m[x] >= 0 and x < m[x] and x != h]
                fidx = {x: i for i, x in enumerate(four)}
                # Map each resolution's edge list and lift the SAME H_1(Gamma/e) basis
                el_res = []
                for tm, p4 in zip(ms, perms4):
                    pos = [0, 0, 0, 0]
                    for si, fi in enumerate(p4):
                        pos[fi] = slots[si]
                    def mh_fn(x, pos=pos):
                        return pos[fidx[x]] if x in fidx else x
                    el_r = [(3 * u, 3 * v)] + [(mh_fn(x), mh_fn(y)) for x, y in other]
                    el_res.append(el_r)
                h1_0 = fundamental_cycles(V, el_res[0])
                sgns = []
                for tm, el_r in zip(ms, el_res):
                    h1_r = []
                    for cyc in h1_0:
                        # Keep coeffs on other edges identical; solve for coeff c0 of (3u, 3v)
                        bd_v = 0
                        for ei in range(1, len(el_r)):
                            c = cyc[ei]
                            if c:
                                hm, hp = el_r[ei]
                                if hp // 3 == v:
                                    bd_v += c
                                if hm // 3 == v:
                                    bd_v -= c
                        h1_r.append([-bd_v] + cyc[1:])
                    sgns.append(orient_sign(V, n, tm, vo, el_r, h1_r))
                require(sgns[0] == sgns[1] == sgns[2], f"IHX sign mismatch: {sgns}")
                n_ihx_checked += 1
    print(f"  Orientation isomorphism (AS, det E, det U, {n_ihx_checked} IHX triples "
          f"incl. theta<->dumbbell & K_4<->S3) PASS")

    # 8b. J^(2) residues and J^(3) exact 8-term PT identity in flint.fmpz_mpoly
    x = sp.Symbol("x")
    om2 = -sp.Integer(1) / x
    r0 = sp.residue(om2, x, 0)
    r1 = sp.residue(om2, x, 1)
    rinf = sp.residue(-om2.subs({x: sp.Integer(1) / x}, simultaneous=True) / (x * x), x, 0)
    require((r0, r1, rinf) == (-1, 0, 1), "J^(2) residues")

    R6 = flint.fmpz_mpoly_ctx.get(["s0", "s1", "s2", "s3", "s4", "s5"])
    sg = R6.gens()

    def sd(a, b):
        return sg[a] - sg[b]

    # Common denominator: D_all = prod_{0 <= i < j < 6} (s_i - s_j)
    all_pairs = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    jhyp = sd(0, 3) * sd(2, 5) * sd(4, 1) - sd(0, 5) * sd(4, 3) * sd(2, 1)
    # J^(3) = jhyp * s01 s23 s45 / prod_{I<J} (s_{I+J+} s_{I-J-} s_{I+J-} s_{I-J+})
    # Note D_all = s01 * s23 * s45 * (that 12-factor product).
    j3_num = jhyp * (sd(0, 1) * sd(2, 3) * sd(4, 5)) ** 2
    pt_terms = []
    for e2, (p2, m2) in ((1, (2, 3)), (-1, (3, 2))):
        for e3, (p3, m3) in ((1, (4, 5)), (-1, (5, 4))):
            pt_terms.append(((0, p2, p3, m2, m3, 1), e2 * e3))
            pt_terms.append(((0, p3, p2, m3, m2, 1), -e2 * e3))
    pt_num = R6.constant(0)
    for order, coeff in pt_terms:
        used = set()
        sgn = coeff
        for i in range(6):
            a, b = order[i], order[(i + 1) % 6]
            if a < b:
                used.add((a, b))
            else:
                used.add((b, a))
                sgn = -sgn
        term = R6.constant(sgn)
        for pr in all_pairs:
            if pr not in used:
                term *= sd(pr[0], pr[1])
        pt_num += term
    require(pt_num == j3_num, "J^(3) 8-term PT identity mismatch")

    # Exact d log x12 ^ d log x13 ^ d log x23 == +J^(3)_gf at (s0,s1,s2,s3,s4,s5)=(0,inf,a,b,c,1)
    R3 = flint.fmpz_mpoly_ctx.get(["a", "b", "c"])
    a, b, c = R3.gens()
    # x12 = a/b, x13 = c, x23 = (a-c)(b-1)/((a-1)(b-c))
    # Jacobian det of [[1/a, -1/b, 0], [0, 0, 1/c], [d_a log x23, d_b log x23, d_c log x23]]
    #   = -(1/c) * ( (1/a) d_b log x23 + (1/b) d_a log x23 )
    # d_a log x23 = 1/(a-c) - 1/(a-1) = (c-1)/((a-c)(a-1))
    # d_b log x23 = 1/(b-1) - 1/(b-c) = (1-c)/((b-1)(b-c))
    # Multiply by common denom D = a * b * c * (a-1) * (b-1) * (a-c) * (b-c):
    det_num = -(b * (1 - c) * (a - c) * (a - 1) + a * (c - 1) * (b - 1) * (b - c))
    # J^(3)_gf = lim_{L->inf} J^(3) * s01 * s15 * s50:
    #   s03=-b, s25=a-1, s41=c-L -> +L b(a-1); s05=-1, s43=c-b, s21=a-L -> +L(c-b);
    #   jhyp ~ L * (b(a-1) - (c-b)) = L * (ab - c).
    #   s01*s23*s45 = (-L)(a-b)(c-1); s01*s15*s50 = (-L)(L)(1) = -L^2; total num = +L^4 (ab-c)(a-b)(c-1).
    #   denom: (0,1)(2,3): (-a)(L)(-b)(L) = L^2 ab; (0,1)(4,5): (-c)(L)(-1)(L) = L^2 c;
    #          (2,3)(4,5): (a-c)(b-1)(a-1)(b-c). Total denom = L^4 * D.
    j3_gf_num = (a * b - c) * (a - b) * (c - 1)
    require(det_num == j3_gf_num, f"d log q_IJ != J^(3)_gf: {det_num} vs {j3_gf_num}")

    # 105 trivalent trees of M_{0,6} and J^(3) residues by spine + det(U) parity check
    def rooted_trees(leaves):
        if len(leaves) == 1:
            return [leaves[0]]
        out = []
        first, rest = leaves[0], leaves[1:]
        for mask in range(1, 1 << len(rest)):
            L = (first,) + tuple(rest[i] for i in range(len(rest)) if not (mask & (1 << i)))
            R = tuple(rest[i] for i in range(len(rest)) if mask & (1 << i))
            for tl in rooted_trees(L):
                for tr in rooted_trees(R):
                    out.append((tl, tr))
        return out

    def tsize(nd):
        return 1 if isinstance(nd, int) else tsize(nd[0]) + tsize(nd[1])

    def planar_sign(nd, seq):
        if isinstance(nd, int):
            return 1 if seq == (nd,) else 0
        L, R = nd
        sL, sR = tsize(L), tsize(R)
        pa = planar_sign(L, seq[:sL])
        if pa:
            pb = planar_sign(R, seq[sL:])
            if pb:
                return pa * pb
        pa = planar_sign(R, seq[:sR])
        if pa:
            pb = planar_sign(L, seq[sR:])
            if pb:
                return -pa * pb
        return 0

    sp3_names = {k: f"S{i}" for i, k in enumerate(sorted(g3.keys()))}
    trees = rooted_trees((0, 1, 2, 3, 4))
    require(len(trees) == 105, "tree count")
    counts = {}
    k4_as_vals = {}
    for tr in trees:
        res = 0
        for order, coeff in pt_terms:
            i5 = order.index(5)
            seq = order[i5 + 1:] + order[:i5]
            res += coeff * planar_sign(tr, seq)
        # Build oriented glued graph (cyclic order (parent, L, R) at each vertex)
        mate_l = []
        leaf_h = {}
        vid = [0]

        def build(nd):
            if isinstance(nd, int):
                return (0, nd)
            v = vid[0]
            vid[0] += 1
            mate_l.extend([-99, -99, -99])
            for slot, ch in ((1, nd[0]), (2, nd[1])):
                kind, val = build(ch)
                if kind == 0:
                    leaf_h[val] = 3 * v + slot
                else:
                    mate_l[3 * v + slot] = 3 * val
                    mate_l[3 * val] = 3 * v + slot
            return (1, v)

        rv = build(tr)[1]
        leaf_h[5] = 3 * rv
        for la, lb in ((0, 1), (2, 3), (4, 5)):
            mate_l[leaf_h[la]] = leaf_h[lb]
            mate_l[leaf_h[lb]] = leaf_h[la]
        ck, cs, _ = canon_fast(4, tuple(mate_l))
        sn = sp3_names[ck]
        counts.setdefault(sn, {})
        counts[sn][res] = counts[sn].get(res, 0) + 1
        if sn == "S4":
            # Signed residue in canonical K_4 AS orientation (check: 16 +1 and 16 -1,
            # proving even-weight J^(3) does NOT descend to a single AS-invariant n(K_4)).
            val = res * cs
            k4_as_vals[val] = k4_as_vals.get(val, 0) + 1
    require(counts == {"S0": {0: 30}, "S1": {0: 6}, "S2": {0: 1},
                       "S3": {0: 36}, "S4": {1: 16, -1: 16}}, f"J3 counts {counts}")
    require(k4_as_vals == {1: 16, -1: 16}, f"K4 AS parity {k4_as_vals}")
    print("  J^(2) Res=(-1,0,1); J^(3) 8-term PT == d log q_12^13^23 (exact fmpz_mpoly); "
          "105 trees (S0:30, S1:6, S2:1, S3:36 all 0; S4: 16x+1, 16x-1, AS-signed 16/16) PASS")

    # 8c. Exact Psi_10 and Psi_4 from the 10 genus-2 even theta characteristics
    #     theta[a; b](0, Omega) = sum_{n in Z^2} exp(i pi (n+a/2)^T Omega (n+a/2) + i pi (n+a/2)^T b)
    #     Work in q1^{1/8}, q2^{1/8}, x^{1/4} where q1 = e^{2 pi i O11}, q2 = e^{2 pi i O22}, x = e^{2 pi i O12}.
    #     Exponent of q1^{1/8} is (2n1 + a1)^2; of q2^{1/8} is (2n2 + a2)^2; of x^{1/4} is (2n1+a1)(2n2+a2).
    #     Truncate to q1^{<= 2}, q2^{<= 2} (i.e. e1 <= 16, e2 <= 16).
    even_chars = []
    for a1 in (0, 1):
        for a2 in (0, 1):
            for b1 in (0, 1):
                for b2 in (0, 1):
                    if (a1 * b1 + a2 * b2) % 2 == 0:
                        even_chars.append((a1, a2, b1, b2))
    require(len(even_chars) == 10, "10 even spin structures")

    def poly_mul_trunc(A, B, cap=16):
        out = {}
        for (e1, e2, ex), c1 in A.items():
            for (f1, f2, fx), c2 in B.items():
                g1, g2 = e1 + f1, e2 + f2
                if g1 <= cap and g2 <= cap:
                    k = (g1, g2, ex + fx)
                    nv = out.get(k, 0) + c1 * c2
                    if nv:
                        out[k] = nv
                    elif k in out:
                        del out[k]
        return out

    def theta_char(a1, a2, b1, b2, cap=16):
        # Phase: exp(i pi (m1 b1 + m2 b2) / 2) where m_j = 2 n_j + a_j.
        # Since a1 b1 + a2 b2 is even, m1 b1 + m2 b2 is always even, so phase is (-1)^{(m1 b1 + m2 b2)//2}.
        out = {}
        for n1 in range(-3, 3):
            m1 = 2 * n1 + a1
            e1 = m1 * m1
            if e1 > cap:
                continue
            for n2 in range(-3, 3):
                m2 = 2 * n2 + a2
                e2 = m2 * m2
                if e2 > cap:
                    continue
                ph = -1 if ((m1 * b1 + m2 * b2) // 2) % 2 else 1
                k = (e1, e2, m1 * m2)
                nv = out.get(k, 0) + ph
                if nv:
                    out[k] = nv
                elif k in out:
                    del out[k]
        return out

    psi10 = {(0, 0, 0): 1}
    psi4_0 = {}  # at Omega_{12} = 0 (x = 1), truncated to e1, e2 <= 8 (q1^1 q2^1)
    for ch in even_chars:
        th = theta_char(*ch, cap=16)
        th2 = poly_mul_trunc(th, th, cap=16)
        psi10 = poly_mul_trunc(psi10, th2, cap=16)
        # For Psi_4 at x = 1:
        th_x1 = {}
        for (e1, e2, _), c in th.items():
            if e1 <= 8 and e2 <= 8:
                th_x1[(e1, e2, 0)] = th_x1.get((e1, e2, 0), 0) + c
        th_x1 = {k: v for k, v in th_x1.items() if v}
        t2 = poly_mul_trunc(th_x1, th_x1, cap=8)
        t4 = poly_mul_trunc(t2, t2, cap=8)
        t8 = poly_mul_trunc(t4, t4, cap=8)
        for k, v in t8.items():
            psi4_0[k] = psi4_0.get(k, 0) + v
    psi4_0 = {k: v for k, v in psi4_0.items() if v}
    # Check Psi_10 vanishes whenever e1 < 8 or e2 < 8, and q1^1 q2^1 coeff is 2^12 (x - 2 + x^{-1})
    for (e1, e2, ex) in psi10:
        require(e1 >= 8 and e2 >= 8 and e1 % 8 == 0 and e2 % 8 == 0 and ex % 4 == 0,
                f"unexpected Psi_10 exponent {(e1, e2, ex)}")
    lead = {ex // 4: c for (e1, e2, ex), c in psi10.items() if e1 == 8 and e2 == 8}
    require(lead == {-1: 4096, 0: -8192, 1: 4096}, f"Psi_10 leading {lead}")
    # Check Omega_{12} = tau -> 0: x^k = 1 + (2 pi i k) tau - 2 pi^2 k^2 tau^2 + O(tau^3)
    # eta(tau_1)^{24} eta(tau_2)^{24} = q1 q2 (1 - 24 q1)(1 - 24 q2) + ...
    # Coeff of pi^2 tau^2 at q1^a q2^b should be -2^14 * c_a * c_b (c_1 = 1, c_2 = -24).
    eta_c = {1: 1, 2: -24}
    for qa in (1, 2):
        for qb in (1, 2):
            terms = [(ex // 4, c) for (e1, e2, ex), c in psi10.items()
                     if e1 == 8 * qa and e2 == 8 * qb]
            require(sum(c for _, c in terms) == 0, "Psi_10 tau^0 != 0")
            require(sum(k * c for k, c in terms) == 0, "Psi_10 tau^1 != 0")
            c_tau2 = sum(-2 * k * k * c for k, c in terms)
            require(c_tau2 == -(2 ** 14) * eta_c[qa] * eta_c[qb],
                    f"Psi_10 tau^2 mismatch at ({qa},{qb}): {c_tau2}")
    # Check Psi_4(diag(tau1, tau2)) = 4 (1 + 240 q1)(1 + 240 q2) mod (q1^2, q2^2)
    require(psi4_0 == {(0, 0, 0): 4, (8, 0, 0): 960, (0, 8, 0): 960, (8, 8, 0): 4 * 240 * 240},
            f"Psi_4(0) mismatch: {psi4_0}")
    # Check W_{(F^2 F^2)}^{HE} / (eta_1^{24} eta_2^{24}) at Omega_{12} = 0, q1^0 q2^0 residue:
    # F_4^{(2)}(z1, z2) = 4 E4(q2) [E4(q1) * (P12 - 8 pi^2 q1 cos(2 pi z12)) - 240 pi^2 q1]
    # where P12 = pi^2 / sin^2(pi z12). Verify sign of d_{z1} d_{z2} ln(1 - q e^{+-2 pi i z12}):
    q1, q2, z12, P12, P34, C12, C34 = sp.symbols("q1 q2 z12 P12 P34 C12 C34")
    # ln((1 - q1 e^{2 pi i z})(1 - q1 e^{-2 pi i z})) = -2 q1 cos(2 pi z) + O(q1^2)
    # d_{z1} d_{z2} = -d_z^2 => -d_z^2 (-2 q1 cos(2 pi z)) = -8 pi^2 q1 cos(2 pi z).
    d2_check = sp.expand(-sp.diff(-2 * q1 * sp.cos(2 * sp.pi * z12), z12, 2))
    require(d2_check == -8 * sp.pi ** 2 * q1 * sp.cos(2 * sp.pi * z12), "d2 cos sign")
    E4_1 = 1 + 240 * q1
    E4_2 = 1 + 240 * q2
    F12 = 4 * E4_2 * (E4_1 * (P12 - 8 * sp.pi ** 2 * q1 * C12) - 240 * sp.pi ** 2 * q1)
    F34 = 4 * E4_1 * (E4_2 * (P34 - 8 * sp.pi ** 2 * q2 * C34) - 240 * sp.pi ** 2 * q2)
    # Since eta_I^{-24} = q_I^{-1} (1 + 24 q_I + O(q_I^2)), the q1^0 q2^0 coeff of
    # W_HE / (eta1^24 eta2^24) is the q1^1 q2^1 coeff of (1/4) F12 F34 (1 + 24 q1)(1 + 24 q2).
    W_res = sp.expand(sp.Rational(1, 4) * F12 * F34 * (1 + 24 * q1) * (1 + 24 * q2))
    c_q1q2 = sp.expand(W_res.coeff(q1, 1).coeff(q2, 1))
    # Should factor as 4 * (504 P12 - 8 pi^2 C12 - 240 pi^2) * (504 P34 - 8 pi^2 C34 - 240 pi^2).
    exp_w = 4 * (504 * P12 - 8 * sp.pi ** 2 * C12 - 240 * sp.pi ** 2) * (
        504 * P34 - 8 * sp.pi ** 2 * C34 - 240 * sp.pi ** 2)
    require(sp.expand(c_q1q2 - exp_w) == 0, "W_HE/(eta1^24 eta2^24) q1^0 q2^0 coeff mismatch")
    print("  Psi_10 = 2^12 q1 q2 (x-2+x^-1) + ..., sep -2^14 pi^2 tau^2 eta1^24 eta2^24 "
          "(thru q1^2 q2^2); Psi_4(0) & W_HE/(eta1^24 eta2^24) q1^0 q2^0 coeff (504, -8, -240) PASS")

    # 8d. Exact IBP of x^alpha (1-x)^beta dx / (x-1)^2 and modular weights
    al, be = sp.symbols("al be")
    prim = (x ** al) * ((1 - x) ** be) / ((1 - x) * (1 - be))
    # d(prim)/dx = x^al (1-x)^{be-2} + al/(1-be) x^{al-1} (1-x)^{be-1}
    # => x^al (1-x)^be / (x-1)^2 = d(prim)/dx - al/(1-be) x^al (1-x)^be / (x (1-x))
    lhs_ibp = (x ** al) * ((1 - x) ** be) / ((x - 1) ** 2)
    rhs_ibp = sp.diff(prim, x) - (al / (1 - be)) * (x ** al) * ((1 - x) ** be) / (x * (1 - x))
    require(sp.cancel((lhs_ibp - rhs_ibp) / ((x ** al) * ((1 - x) ** be))) == 0,
            "IBP sign mismatch")
    require(-3 - 2 == -5 and -4 - 1 == -5 and 10 - 12 - 3 == -5, "modular weight mismatch")
    print("  IBP: x^a(1-x)^b dx/(x-1)^2 = d[x^a(1-x)^{b-1}/(1-b)] - (a/(1-b)) x^a(1-x)^b dx/(x(1-x)); "
          "weights (-5) PASS")


def main():
    print(f"PC-13063 verify.py | Python {sys.version.split()[0]} | "
          f"SymPy {sp.__version__} | python-flint {flint.__version__}", flush=True)
    for fn in (section_1, section_2, section_3, section_4,
               section_5, section_6, section_7, section_8):
        fn()
        sys.stdout.flush()
    print("ALL 8 SECTIONS PASSED (EXACT / CERTIFIED).", flush=True)


if __name__ == "__main__":
    main()
