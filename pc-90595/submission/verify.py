#!/usr/bin/env python3
"""
Exact verification of a certificate for   p_c >= P/Q   (oriented bond percolation on Z^2).

    python3 verify.py cert.json.gz [processes]          needs numpy and python-flint

WHAT IS CHECKED (notation of PROOF.md)
Window sites are numbered from the rightmost occupied site: x_1 = 1 is the edge, x_2..x_n are the sites behind it, and every site
beyond the window counts as occupied (x_i = 1 for i > n).  In one time step the sites of the next row are independent,
    z_m = 1 with probability h(x_m + x_{m+1}),  m = 0..n   (x_0 = 0),     h(0) = 0, h(1) = p, h(2) = p (2 - p),
and z_m = 1 for m > n.  If j is the first index with z_j = 1, the edge moves by 1 - 2j and the new window is x'_i = z_{j+i-1}.
The certificate consists of two functions given by integer matrices,
    f(x) = A_2(x_2) ... A_n(x_n),   g(z) = B_0(z_0) ... B_n(z_n),       A_i(b) = a_i(b) / 2^q,  B_m(b) = b_m(b) / 2^q.
The program proves, with eps = 2^(-MB), p = P/Q and a number c = (integer) / 2^SB from the certificate,
    (a)   1 - 2 j(z) + f(z_{j+1}, ..., z_{j+n-1})  <  g(z) + c - eps      for all 2^(n+1) words z = (z_0, ..., z_n),
    (b)   E[ g(z) | x ]  <  f(x) - c - eps                                  for all 2^(n-1) windows x.
Together:  E[ 1 - 2j + f(x') | x ] - f(x) < -2 eps  for every window x: the edge has negative drift.

HOW
For fixed j in (a), and in (b), the difference (left side - right side) is  const + u . R(y),  where u is an explicit row vector
that depends on a prefix, and R(y) is a product of matrices and a column vector that depends on the rest y of the word.  Sets
    E(c, S) = { c + v : v v^T <= S }        (<= in the sense of symmetric matrices)
containing R(y) for all y are built from the far end towards the edge.  Floating point only PROPOSES the pairs (c, S).  Every inclusion
B E(c', S') in E(c, S)  is then proved in integer arithmetic by checking that, with d = B c' - c and some t > 0, the matrix
    T = S - (1 + 1/t) B S' B^T - (1 + t) d d^T          is positive semidefinite          (see certify_psd).
Finally   const + u . c + sqrt(u S u^T) + (bound for rounding u)  <  -eps   is checked in integers for all prefixes of some length.
A prefix that fails is replaced by its two extensions by one site, and so on; from time to time new sets, adapted to the prefixes that are
left, are built (and proved) for the rest of the word.  Complete words are evaluated exactly.
All decisions that matter are comparisons of Python/flint integers.
"""
import os
for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_name, '1')
import gzip
import hashlib
import json
import sys
import time
from math import isqrt, ldexp
from multiprocessing import Pool

import numpy as np
from flint import fmpz, fmpz_mat, nmod_mat

# Fixed-point formats: c = integer / 2^CB, S = integer / 2^(2 CB), rounded left vectors = integer / 2^UB, t = integer / 2^TB.
CB, UB, TB = 64, 84, 20

MB = 14                     # eps = 2^(-MB)
SB = 32                     # the constants of the two inequalities are integers / 2^SB

# Search parameters.  They decide whether the proof goes through, never whether it is valid.
AHEAD = 5                   # the first prefixes have this many free sites
HIDDEN = (0.75, 0.1), ((0.93, 0.07), (0.07, 0.93))      # first weights: sites drawn with one of two densities that alternate like a Markov chain
SWEEPS, MIX = 24, 0.06      # improvement of the weight matrices, see Chain.weights
KEEP, DEPTH = 4000, 8       # new sets are built for the remaining prefixes if there are more than KEEP of them or after DEPTH further sites
DIRECT = 9                  # classes with at most this many free sites are enumerated completely
MAXFAIL = 300000            # give up if more prefixes than this have to be extended at one level
REGS = (1e-12, 1e-10, 1e-8) # relative regularisation of the weight matrices, see cover; larger values are tried if a check fails
SPREAD = 0.05               # sets the absolute regularisation of the weight matrices, see Chain.floors
INFLATE = (1e-9, 1e-8, 1e-7, 1e-6)                      # relative inflation of S, room for rounding; first success counts
TINY = 1e-15                # absolute inflation of S
SHIFT = 1e-12               # diagonal shift of the Cholesky factorisation in certify_psd
HB, PB = 40, 100            # precision (bits after the binary point) of H and of the scaled matrix in certify_psd

PRIME = 2 ** 61 - 1         # used to prove that an integer matrix is invertible


# ---------------------------------------------------------------- integer matrices and conversions
def imat(M):
    M = np.asarray(M)
    return fmpz_mat(M.shape[0], M.shape[1], M.ravel().tolist())


def stack(blocks):
    rows = sum(M.nrows() for M in blocks)
    return fmpz_mat(rows, blocks[0].ncols(), [x for M in blocks for x in M.entries()])


def block_diagonal(X, Y):
    """the matrix with diagonal blocks X, Y"""
    r, c, s, d = X.nrows(), X.ncols(), Y.nrows(), Y.ncols()
    x, y, out = X.entries(), Y.entries(), []
    for i in range(r):
        out += x[i * c:(i + 1) * c] + [0] * d
    for i in range(s):
        out += [0] * c + y[i * d:(i + 1) * d]
    return fmpz_mat(r + s, c + d, out)


def to_float(M, scale):
    """approximate M / scale (used for proposals only)"""
    k = int(scale).bit_length() - 1
    rest = float(fmpz(1 << (k + 60)) // scale) * 2.0 ** -60
    vals = []
    for x in M.entries():
        x = int(x)
        cut = max(0, x.bit_length() - 64)
        vals.append(ldexp(float(x >> cut), cut - k))
    return np.array(vals).reshape(M.nrows(), M.ncols()) * rest


def from_float(X, shift):
    """integer matrix close to X * 2^shift"""
    m, e = np.frexp(X)
    m = np.rint(m * 2.0 ** 53).astype(np.int64).ravel().tolist()
    e = (e.astype(int) - 53 + shift).ravel().tolist()
    return fmpz_mat(X.shape[0], X.shape[1], [a << b if b >= 0 else a >> min(-b, 200) for a, b in zip(m, e)])


# ---------------------------------------------------------------- exact proof of positive semidefiniteness
def scaling(z, h):
    """integers e_j with 2^(e_j) close to z_j, and the integer matrix H close to 2^HB h diag(z_j / 2^(e_j)); H is None if it cannot be
    shown to be invertible"""
    e = [int(x) for x in np.rint(np.log2(z))]
    H = from_float(h * (z * np.exp2(-np.array(e, dtype=float)))[None, :], HB)
    return e, (H if int(nmod_mat(H, PRIME).det()) != 0 else None)


def certify_psd(T, e, H, shift):
    """True only if the integer matrix T is symmetric and positive semidefinite.  2^shift is the approximate scale of T.

    1. T' = D T D with D = diag(2^(e_j - min e)); D is invertible, so T >= 0 if and only if T' >= 0.
    2. T' = 2^cut T'' + R with T'' = floor(T' / 2^cut), hence R symmetric with entries in [0, 2^cut) and R >= -m 2^cut I (m = size).
       So T' >= 0 follows from T'' - m I >= 0.
    3. H is an invertible integer matrix (det H != 0 mod PRIME), so T'' - m I >= 0 if and only if X = H (T'' - m I) H^T >= 0.
    4. X * 2^j = L L^T + E with an integer matrix L (a rounded floating-point Cholesky factor).  E is shown to satisfy
       E_ii g_i >= sum_{j != i} |E_ij| g_j for positive integers g_i, i.e. diag(g) E diag(g) is symmetric and diagonally dominant with
       nonnegative diagonal, so E >= 0 and X >= 0."""
    m, low = T.nrows(), min(e)
    if H is None:
        return False
    cut = max(0, shift - 2 * low - PB)
    t = T.entries()
    if any(t[i * m + j] != t[j * m + i] for i in range(m) for j in range(i)):
        return False
    T2 = fmpz_mat(m, m, [((t[i * m + j] << (e[i] + e[j] - 2 * low)) >> cut) - (m if i == j else 0) for i in range(m) for j in range(m)])
    X = H * T2 * H.transpose()
    scale = shift - 2 * low - cut + 2 * HB                                      # X / 2^scale is of moderate size
    Xf = to_float(X, fmpz(1) << scale)
    diag = np.diag(Xf).copy()
    if not (diag > 0).all():
        return False
    s = 1 / np.sqrt(diag)
    try:
        L = np.linalg.cholesky(Xf * s[:, None] * s[None, :] - np.eye(m) * SHIFT)
    except np.linalg.LinAlgError:
        return False
    half = (scale + 1) // 2 + 20
    L = from_float(L / s[:, None], half)
    E = X * (fmpz(1) << (2 * half - scale)) - L * L.transpose()
    E = np.array([int(x) for x in E.entries()], dtype=object).reshape(m, m)
    g = np.array([int(x) for x in np.rint(s / s.min() * 2.0 ** 20)], dtype=object)
    if not (E == E.T).all():
        return False
    off = np.abs(E).dot(g)                                                      # includes |E_ii| g_i
    return all(g[i] > 0 and E[i, i] >= 0 and 2 * E[i, i] * g[i] >= off[i] for i in range(m))


def image_contained(c, S, cb, Sb, t, e, H, K):
    """Proves  (M/K) E(c', S') in E(c, S)  for  cb = M c' (scale K 2^CB),  Sb = M S' M^T (scale K^2 2^(2 CB)),  t = integer / 2^TB.
    T = t w K^2 S  -  w (t + w) Sb  -  t (t + w) d d^T  must be positive semidefinite, w = 2^TB, d = cb - K c."""
    w = 1 << TB
    d = cb - c * K
    T = S * (K * K * t * w) - Sb * (w * (t + w)) - d * d.transpose() * (t * (t + w))
    return certify_psd(T, e, H, 2 * CB + (K * K * t * w).bit_length() - 1)


# ---------------------------------------------------------------- floating-point proposals (nothing here is trusted)
def whiten(W, floor, reg):
    """h, z, F with  (h diag(z))^T (h diag(z)) = W + regularisation  and  F = (h diag(z))^(-1)"""
    z = np.sqrt(np.diag(W) + floor)                      # work in coordinates in which W has (about) unit diagonal
    w, V = np.linalg.eigh(W / z[:, None] / z[None, :] + np.eye(len(W)) * reg)
    w = np.maximum(w, reg / 2)
    return (V * np.sqrt(w)) @ V.T, z, (V / np.sqrt(w)) @ V.T / z[:, None]


def cover(W, cs, Gs, floor, reg):
    """Proposal of a set E(c, S) that contains the two sets E(cs[b], G Y' G^T), (G, Y') = Gs[b], b = 0, 1, with trace(W S) small.
    Shapes are handled in factored form, S = F Y F^T.  floor = absolute regularisation of diag(W), reg = relative regularisation.
    Returns c, F, Y, the two parameters t, and h, z with F^(-1) = h diag(z)."""
    h, z, F = whiten(W, floor, reg)
    H = h * z[None, :]
    Ys = [(H @ G) @ Y @ (H @ G).T for G, Y in Gs]        # the two shapes in whitened coordinates
    rad = [np.sqrt(max(np.trace(Y), 0)) for Y in Ys]
    gap = H @ (cs[1] - cs[0])
    dist = np.sqrt(max(gap @ gap, 1e-60))
    c = cs[0] + min(1., max(0., .5 * (1 + (rad[1] - rad[0]) / dist))) * (cs[1] - cs[0])
    X, ts = [], []
    for b in (0, 1):
        d = H @ (cs[b] - c)
        t = np.sqrt(max(np.trace(Ys[b]), 1e-30) / max(d @ d, 1e-30))
        t = max(1, round(min(max(t, 1e-5), 1e5) * 2 ** TB)) / 2 ** TB
        ts.append(t)
        X.append((1 + t) * np.outer(d, d) + (1 + 1 / t) * Ys[b])
    ew, ev = np.linalg.eigh(X[0] - X[1])
    Y = .5 * (X[0] + X[1] + (ev * np.abs(ew)) @ ev.T)    # smallest trace among all Y >= X[0], X[1]
    return c, F, .5 * (Y + Y.T), ts, h, z


def inflated(Y, eps):
    return Y + np.eye(len(Y)) * (np.trace(Y) / len(Y) * eps + TINY)


# ---------------------------------------------------------------- the generic proof of an inequality for all words
class Chain:
    """Proves  const / 2^SB + u_l . R_l(y) < -eps  for all words.  A word is read site by site; after l sites the state is a symbol a, and
        u_{l+1} = u_l M(l+1, a, b) / K                     when the next site has the value b; the new symbol is target(b),
        R_l(y) = M(l+1, a, b)/K ... M(last, ., .)/K e_a'   (e_a' = end column).
    Subclasses define: first, last (bonds), K, const, symbols(l), target(b), matrix(l, a, b), end(a) -> (integer column, scale),
    start() -> ({symbol: integer rows}, scale)."""

    def prove(self):
        """returns (proved, number of tested prefixes, upper bound, number of matrix checks, last bond used)"""
        n, K = self.last, self.K
        left, scale = self.start()
        level = self.first
        l0 = n if n - level <= DIRECT else min(level + AHEAD, n - 1)
        while level < l0:
            left = self.extend(left, level)
            level, scale = level + 1, scale * K
        if level == n:
            good, top, count = self.complete(left, scale)
            return good, count, top, 0, n
        # Exact test of the prefixes with sets E(c, S) at their last site.  A prefix that fails is extended by one site.  From time to time new
        # sets are built that are adapted to the prefixes that are left.
        top, tested, checks, start = None, 0, 0, None
        while left:
            if level == n:
                good, value, count = self.complete(left, scale)
                return good, tested + count, value if top is None else max(value, top), checks, level
            if start is None:
                if n - level <= DIRECT:                                         # few free sites are left: go through all words
                    left = self.extend(left, level)
                    level, scale = level + 1, scale * K
                    continue
                proved, sets, more, l = self.build(left, scale, level)
                checks += more
                if not proved:
                    return False, tested, float('nan'), checks, l
                start = level
            failed = {}
            for a, rows in left.items():
                passed, bounds = self.test(rows, scale, *sets[(level, a)])
                tested += rows.nrows()
                for i, ok in enumerate(passed):
                    if ok:
                        top = bounds[i] if top is None else max(top, bounds[i])
                keep = [i for i, ok in enumerate(passed) if not ok]
                if keep:
                    m, e = rows.ncols(), rows.entries()
                    failed[a] = fmpz_mat(len(keep), m, [x for i in keep for x in e[i * m:(i + 1) * m]])
            count = sum(M.nrows() for M in failed.values())
            if count > MAXFAIL:
                return False, tested, float('nan'), checks, level
            if level > start and count and (2 * count > KEEP or level - start >= DEPTH):
                left, start = failed, None                                      # same prefixes, new sets
                continue
            left = self.extend(failed, level)
            level, scale = level + 1, scale * K
        return True, tested, top, checks, level - 1

    def extend(self, left, level):
        """left[a] = exact left vectors at bond `level` with symbol a; returns those of all extensions by one site"""
        new = {}
        for a, rows in left.items():
            for b in (0, 1):
                new.setdefault(self.target(b), []).append(rows * self.matrix(level + 1, a, b))
        return {a: stack(parts) for a, parts in new.items()}

    def complete(self, left, scale):
        """exact decision for complete words; also returns the largest value (rounded) and the number of words"""
        good, top, count = True, None, 0
        for a, rows in left.items():
            col, s = self.end(a)
            values = [int(x) for x in (rows * col).entries()]
            full = scale * s                                                    # value = integer / full
            worst = (max(values) << SB) + self.const * full                     # scale full * 2^SB
            good = good and worst * 2 ** MB < -(full << SB)
            value = float(fmpz(worst << 60) // (full << SB)) * 2.0 ** -60
            top, count = value if top is None else max(top, value), count + len(values)
        return good, top, count

    def test(self, rows, scale, c, S):
        """For every row u (exact, given scale) decides  const + u.c + sqrt(u S u^T) + rounding < -eps  with integers; also returns the
        left-hand sides (rounded, as floats)."""
        m = rows.ncols()
        U = fmpz_mat(rows.nrows(), m, [(x << UB) // scale for x in rows.entries()])                 # error in [0, 1) unit per entry
        # |R_j| <= |c_j| + sqrt(S_jj) for R in E(c, S), so the rounding of u changes u.R by less than err units
        err = sum(abs(int(c[j, 0])) + isqrt(int(S[j, j])) + 1 for j in range(m))
        lin, u, us, one = (U * c).entries(), U.entries(), (U * S).entries(), 1 << (UB + CB)
        passed, bounds = [], []
        for i in range(rows.nrows()):
            quad = sum(int(x) * int(y) for x, y in zip(u[i * m:(i + 1) * m], us[i * m:(i + 1) * m]))
            room = -self.const * (one >> SB) - int(lin[i]) - err                                    # quad has the square of this scale
            gap = one >> MB
            passed.append(quad >= 0 and room > gap and quad < (room - gap) ** 2)
            bounds.append((isqrt(max(quad, 0)) + 1 - room) / one)
        return passed, bounds

    def floors(self, l0, B, end):
        """Absolute regularisation of the weights: component j of the left vector gets at least the weight at which the spread of
        component j of R(y), estimated from sample completions y, contributes an error of about SPREAD."""
        n, rng = self.last, np.random.default_rng(0)
        x = np.array([rng.random(n + 1) < d for d in (0, 0, .02, .05, .1, .2, .3, .5, .7, .9, 1) for _ in range(8)], dtype=int)
        R, out = {a: np.repeat(end[a][:, None], len(x), 1) for a in end}, {}
        for l in range(n - 1, l0 - 1, -1):
            new = {}
            for a in self.symbols(l):
                new[a] = np.where(x[:, l + 1] == 1, B[(l + 1, a, 1)] @ R[self.target(1)], B[(l + 1, a, 0)] @ R[self.target(0)])
                spread = new[a].max(1) - new[a].min(1)
                out[(l, a)] = (SPREAD / np.maximum(spread, 1e-12 * spread.max() + 1e-300)) ** 2 / len(spread)
            R = new
        return out

    def weights(self, U, B, ends, floor, l0):
        """Floating-point weight matrices W for cover.  Start: W = mean of u^T u over left vectors u whose further sites are random (HIDDEN).
        Improvement: trace(W_l S) for the smallest S that contains two sets with shapes X_0, X_1 equals trace(L_0 X_0) + trace(L_1 X_1) with
        L_0 + L_1 = W_l, where L_0 belongs to the directions in which X_0 is larger, and X_b = (1 + 1/t_b) M_b S' M_b^T + (term of the centre).
        So W_(l+1) = sum_b (1 + 1/t_b) M_b^T L_b M_b is the weight with which errors at l+1 really enter (the dual variable of the problem to
        minimise trace(W_l0 S)).  W is moved towards this value in damped steps until all prefixes pass or SWEEPS is reached."""
        n = self.last
        (dense, sparse), move = HIDDEN
        size = B[(l0 + 1, self.symbols(l0)[0], 0)].shape[0]
        total = sum(len(u) for u in U.values())
        part = {(l0, a, h): .5 * U[a].T @ U[a] / total if a in U else np.zeros((size, size)) for a in self.symbols(l0) for h in (0, 1)}
        for l in range(l0, n - 1):
            for a in self.symbols(l + 1):
                part[(l + 1, a, 0)] = part[(l + 1, a, 1)] = 0
            for a in self.symbols(l):
                for h, rho in ((0, dense), (1, sparse)):
                    G = move[0][h] * part[(l, a, 0)] + move[1][h] * part[(l, a, 1)]
                    for b, p in ((0, 1 - rho), (1, rho)):
                        M, key = B[(l + 1, a, b)], (l + 1, self.target(b), h)
                        part[key] = part[key] + p * (M.T @ G @ M)
        W = {(l, a): part[(l, a, 0)] + part[(l, a, 1)] for l in range(l0, n) for a in self.symbols(l)}
        W = {key: .5 * (X + X.T) for key, X in W.items()}
        best, const = None, float(self.const) / 2.0 ** SB
        for sweep in range(SWEEPS + 1):
            sets = {(n, a): (ends[a], np.zeros((len(ends[a]), 1))) for a in ends}             # centre, factor R of the shape R R^T
            shapes = {}
            for l in range(n - 1, l0 - 1, -1):
                for a in self.symbols(l):
                    kids = [(B[(l + 1, a, b)], *sets[(l + 1, self.target(b))]) for b in (0, 1)]
                    cs, Rs = [M @ c for M, c, _ in kids], [M @ R for M, _, R in kids]
                    c, F, Y, ts, _, _ = cover(W[(l, a)], cs, [(R, np.eye(R.shape[1])) for R in Rs], floor[(l, a)], REGS[0])
                    w, V = np.linalg.eigh(Y)
                    sets[(l, a)] = c, F @ (V * np.sqrt(np.maximum(w, 0)))
                    shapes[(l, a)] = [(np.concatenate([np.sqrt(1 + t) * (d - c)[:, None], np.sqrt(1 + 1 / t) * R], 1), 1 + 1 / t) for d, R, t in zip(cs, Rs, ts)]
            bounds = np.concatenate([const + u @ sets[(l0, a)][0] + np.linalg.norm(u @ sets[(l0, a)][1], axis=1) for a, u in U.items()])
            if best is None or bounds.mean() < best[0]:
                best = bounds.mean(), W
            if sweep == SWEEPS or bounds.max() < -1.5 * 2.0 ** -MB:
                break
            new = {(l0, a): W[(l0, a)] for a in self.symbols(l0)}
            for l in range(l0, n - 1):
                for a in self.symbols(l + 1):
                    new[(l + 1, a)] = 0
                for a in self.symbols(l):
                    h, z, _ = whiten(new[(l, a)], floor[(l, a)], REGS[0])
                    H = h * z[None, :]
                    (X0, f0), (X1, f1) = shapes[(l, a)]
                    X0, X1 = H @ X0, H @ X1
                    ew, ev = np.linalg.eigh(X0 @ X0.T - X1 @ X1.T)
                    for b, mask, factor in ((0, ew > 0, f0), (1, ew <= 0, f1)):
                        half = (ev[:, mask].T @ H) @ B[(l + 1, a, b)]
                        new[(l + 1, self.target(b))] = new[(l + 1, self.target(b))] + factor * (half.T @ half)
            W = {key: (1 - MIX) * W[key] + MIX * .5 * (new[key] + new[key].T) for key in W}
        return W if bounds.max() < -1.5 * 2.0 ** -MB else best[1]

    def build(self, left, scale, l0):
        """the chain of sets: for l = last-1, ..., l0 and all symbols a choose integers c, S and prove
           M(l+1, a, b)/K E(c_{l+1,a'}, S_{l+1,a'})  in  E(c_{l,a}, S_{l,a})   for b = 0, 1,  a' = target(b)"""
        n, K = self.last, self.K
        sets, ends = {}, {}
        for a in self.symbols(n):
            col, s = self.end(a)
            c = fmpz_mat(col.nrows(), 1, [(x << CB) // s for x in col.entries()])                  # error in [0, 1) unit per entry
            S = fmpz_mat(col.nrows(), col.nrows())
            for j in range(col.nrows()):
                S[j, j] = col.nrows()                                                              # v v^T <= |v|^2 I
            sets[(n, a)], ends[a] = (c, S), to_float(c, fmpz(1) << CB)[:, 0]
        step = {(l, a, b): self.matrix(l, a, b) for l in range(l0 + 1, n + 1) for a in self.symbols(l - 1) for b in (0, 1)}
        B = {key: to_float(M, K) for key, M in step.items()}
        floor = self.floors(l0, B, ends)
        W = self.weights({a: to_float(rows, scale) for a, rows in left.items()}, B, ends, floor, l0)
        factors = {(n, a): (np.eye(len(ends[a])), np.zeros((len(ends[a]), len(ends[a])))) for a in ends}
        checks = 0
        for l in range(n - 1, l0 - 1, -1):
            for a in self.symbols(l):
                old = [(l + 1, self.target(b)) for b in (0, 1)]
                M = [step[(l + 1, a, b)] for b in (0, 1)]
                cb = [M[b] * sets[old[b]][0] for b in (0, 1)]
                Sb = [M[b] * sets[old[b]][1] * M[b].transpose() for b in (0, 1)]
                Gs = [(B[(l + 1, a, b)] @ factors[old[b]][0], factors[old[b]][1]) for b in (0, 1)]
                for reg, inflate in ((r, i) for r in REGS for i in INFLATE):
                    if inflate == INFLATE[0]:
                        cf, F, Y, ts, h, z = cover(W[(l, a)], [to_float(x, K << CB)[:, 0] for x in cb], Gs, floor[(l, a)], reg)
                        m, c, Fi, (e, H) = len(cf), from_float(cf[:, None], CB), from_float(F, CB), scaling(z, h)
                        ts = [max(1, int(round(t * 2 ** TB))) for t in ts]
                    Yi = inflated(Y, inflate)
                    S = Fi * from_float(Yi, CB) * Fi.transpose()                                   # scale 2^(3 CB)
                    S = fmpz_mat(m, m, [S[min(i, j), max(i, j)] >> CB for i in range(m) for j in range(m)])
                    if all(image_contained(c, S, cb[b], Sb[b], ts[b], e, H, K) for b in (0, 1)):
                        break
                else:
                    return False, None, checks, l
                sets[(l, a)], factors[(l, a)] = (c, S), (F, Yi)
                checks += 2
        return True, sets, checks, l0


# ---------------------------------------------------------------- the certificate and the two families of inequalities
class Certificate:
    def __init__(self, path):
        z = json.load(gzip.open(path, 'rt') if path.endswith('.gz') else open(path))
        self.n, self.P, self.Q, self.q = z['n'], z['P'], z['Q'], z['q']
        n = self.n
        self.c = z['c']
        assert n >= 3 and 0 < self.P < self.Q and self.q > 0 and len(z['f']) == n - 1 and len(z['g']) == n + 1
        self.a = {i: self.pair(z['f'][i - 2]) for i in range(2, n + 1)}
        self.b = {m: self.pair(z['g'][m]) for m in range(n + 1)}
        for mats, lo in ((self.a, 2), (self.b, 0)):
            r = 1
            for i in range(lo, n + 1):
                assert mats[i][0].nrows() == mats[i][1].nrows() == r and mats[i][0].ncols() == mats[i][1].ncols()
                r = mats[i][0].ncols()
            assert r == 1

    @staticmethod
    def pair(entry):
        rows, cols = entry['shape']
        assert len(entry['0']) == len(entry['1']) == rows * cols
        return [fmpz_mat(rows, cols, [int(x) for x in entry[b]]) for b in ('0', '1')]

    def probability(self, s):
        """h(s) as an integer multiple of 1/Q^2"""
        return [0, self.P * self.Q, 2 * self.P * self.Q - self.P ** 2][s]

    def mixed(self, m, s):
        """Q^2 2^q ( (1 - h(s)) B_m(0) + h(s) B_m(1) )"""
        h = self.probability(s)
        return self.b[m][0] * (self.Q ** 2 - h) + self.b[m][1] * h


class InequalityA(Chain):
    """(a) for the words z = (0, ..., 0, 1, z_{j+1}, ..., z_n) with first occupied index j.  Left vector at bond m (after z_m):
    ( A_2(z_{j+1}) ... A_{m-j+1}(z_m) | B_0(z_0) ... B_m(z_m) );  value 1 - 2j - c + (first part) A_{n-j+2}(1) ... A_n(1) - (second part)."""

    def __init__(self, C, j):
        self.C, self.j, self.first, self.last, self.K, self.const = C, j, j, C.n, fmpz(1) << C.q, ((1 - 2 * j) << SB) - C.c

    def symbols(self, l):
        return (0,)

    def target(self, b):
        return 0

    def matrix(self, m, a, b):
        i = m - self.j + 1                               # z_m is the entry x'_i of the new window; for j = 0 the last site z_n is dropped
        return block_diagonal(self.C.a[i][b] if i <= self.C.n else fmpz_mat([[self.K]]), self.C.b[m][b])

    def start(self):
        C, j = self.C, self.j
        v = C.b[0][1 if j == 0 else 0]
        for m in range(1, j + 1):
            v = v * C.b[m][1 if m == j else 0]
        scale = self.K ** (j + 1)
        return {0: fmpz_mat(1, 1 + v.ncols(), [scale] + v.entries())}, scale

    def end(self, a):
        C, v, scale = self.C, fmpz_mat([[1]]), fmpz(1)
        for i in range(C.n, C.n - self.j + 1, -1):       # the sites beyond z_n are occupied: i = n, ..., n - j + 2
            v, scale = C.a[i][1] * v, scale * self.K
        return fmpz_mat(v.nrows() + 1, 1, v.entries() + [-scale]), scale


class InequalityB(Chain):
    """(b).  Left vector at bond l (after x_l, symbol x_l):  ( G_0(0, x_1) G_1(x_1, x_2) ... G_{l-1}(x_{l-1}, x_l) | A_2(x_2) ... A_l(x_l) )
    with G_m(a, b) = (1 - h(a+b)) B_m(0) + h(a+b) B_m(1) = E[ B_m(z_m) | x_m = a, x_{m+1} = b ]."""

    def __init__(self, C):
        self.C, self.first, self.last, self.K, self.const = C, 1, C.n, fmpz(C.Q ** 2) << C.q, C.c

    def symbols(self, l):
        return (0, 1) if l > 1 else (1,)

    def target(self, b):
        return b

    def matrix(self, l, a, b):
        return block_diagonal(self.C.mixed(l - 1, a + b), self.C.a[l][b] * (self.C.Q ** 2))

    def start(self):
        v = self.C.mixed(0, 1)                           # z_0 has the parents x_0 = 0 and x_1 = 1
        return {1: fmpz_mat(1, v.ncols() + 1, v.entries() + [self.K])}, self.K

    def end(self, a):
        v = self.C.mixed(self.C.n, a + 1)                # z_n has the parents x_n and x_{n+1} = 1
        return fmpz_mat(v.nrows() + 1, 1, v.entries() + [-self.K]), self.K


def empty_word(C):
    """(a) for z = 0: j = n + 1, new window (1, ..., 1); exact"""
    f, g = fmpz_mat([[1]]), fmpz_mat([[1]])
    for i in range(2, C.n + 1):
        f = f * C.a[i][1]
    for m in range(C.n + 1):
        g = g * C.b[m][0]
    full = fmpz(1) << (C.q * (C.n + 1) + SB)
    value = (((1 - 2 * (C.n + 1)) << SB) - C.c) * (full >> SB) + (((f[0, 0] << (2 * C.q)) - g[0, 0]) << SB)
    return value * 2 ** MB < -full, float((value << 60) // full) * 2.0 ** -60


def job(args):
    path, j = args
    clock, C = time.time(), Certificate(path)
    result = (InequalityB(C) if j < 0 else InequalityA(C, j)).prove()
    return j, result, time.time() - clock


def main():
    path = sys.argv[1]
    procs = int(sys.argv[2]) if len(sys.argv) > 2 else max(1, (os.cpu_count() or 2) // 2)
    clock, C = time.time(), Certificate(path)
    n = C.n
    size = max(M[0].ncols() for M in list(C.a.values()) + list(C.b.values()))
    print(f'certificate {os.path.basename(path)}  sha256 {hashlib.sha256(open(path, "rb").read()).hexdigest()}')
    print(f'claim: p_c >= {C.P}/{C.Q}; window n = {n}, 2^{n - 1} windows, 2^{n + 1} words, largest matrix size {size}', flush=True)
    proved, value = empty_word(C)
    top = {'a': value, 'b': None}
    checks, words = 0, 1
    print(f'(a) empty word: {value:.6f}  {"ok" if proved else "FAILED"}', flush=True)
    with Pool(procs) as pool:
        for j, (good, count, bound, m, last), sec in pool.imap_unordered(job, [(path, -1)] + [(path, j) for j in range(n + 1)]):
            proved, checks = proved and good, checks + m
            kind = 'b' if j < 0 else 'a'
            top[kind] = bound if top[kind] is None else max(top[kind], bound)
            if j >= 0:
                words += 2 ** (n - j)
            what = f'(b) 2^{n - 1} windows' if j < 0 else f'(a) j = {j:2d}: 2^{n - j} words'
            print(f'{what}, {count} prefixes (up to site {last}), {m} matrix checks, difference <= {bound:.6f}  {"ok" if good else "FAILED"}  ({sec:.0f} s)', flush=True)
    assert words == 2 ** (n + 1)
    print(f'{checks} exact matrix checks; largest upper bounds: (a) {top["a"]:.6f}, (b) {top["b"]:.6f}; {time.time() - clock:.0f} s')
    print(f'VERIFIED: the edge has drift < -1/{2 ** (MB - 1)} in all 2^{n - 1} windows, hence p_c >= {C.P}/{C.Q}' if proved else 'NOT VERIFIED')
    return 0 if proved else 1


if __name__ == '__main__':
    sys.exit(main())
