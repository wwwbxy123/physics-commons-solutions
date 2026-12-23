#!/usr/bin/env python3
"""
Exact verification of a certificate for   lambda_c >= P/Q
(contact process on Z, recovery rate 1, rate lambda per occupied neighbour).

    python3 verify.py cert.json [processes]             needs numpy and python-flint

WHAT IS CHECKED (notation of PROOF.md)
The process is followed from its rightmost occupied site.  Window sites are numbered 1..n from
right to left; site 1 is the edge (always occupied); all sites beyond n count as occupied.
A state is x = (x_2,...,x_n) in {0,1}^(n-1).  The certificate consists of integer matrices
a_i(0), a_i(1), i = 2..n, and defines

    f(x) = A_2(x_2) A_3(x_3) ... A_n(x_n),        A_i(b) = a_i(b) / 2^q.

Put lam = P/Q, x_1 = x_{n+1} = 1 and k(x) = min{ j >= 1 : x_{j+1} = 1 }.  The program proves
G(x) < -1/1024 for every one of the 2^(n-1) states, where

    G(x) =   lam (1 + f(adv x) - f(x))                                  edge advances by 1
           + (f(rec x) - f(x) - k(x))                                   edge recovers, retreats by k
           + sum_{2<=i<=n, x_i=1} (f(x^i) - f(x))                       site i recovers
           + lam sum_{2<=i<=n, x_i=0} (x_{i-1}+x_{i+1}) (f(x^i) - f(x)) site i is filled

    adv x = (1, x_2, ..., x_{n-1}),   rec x = (x_{k+2}, ..., x_n, 1, ..., 1)  (k ones at the end),
    x^i = x with entry i flipped.

HOW
States are split into classes by k = k(x).  For fixed k,  Q*G(x) = P - Q k + (row vector)
(matrix) ... (matrix) (column vector)  with explicit integer matrices, see Certificate.step.
For a prefix (x_2..x_l) with exact left vector u and an arbitrary completion y = (x_{l+1}..x_n)
this reads  Q*G(x) = P - Q k + u . R(y).  Sets

    E(c, S) = { c + v : v v^T <= S }        (<= in the sense of symmetric matrices)

containing R(y) for all y are built for every bond, from site n downwards.  Floating point only
PROPOSES the pairs (c, S).  Every inclusion  B E(c', S') in E(c, S)  is then proved in integer
arithmetic by checking that, with d = B c' - c and some t > 0, the matrix

    T = S - (1 + 1/t) B S' B^T - (1 + t) d d^T          is positive semidefinite.

(certify_psd: H T H^T for an invertible integer matrix H is, up to a remainder that is bounded
explicitly, written as L L^T + E with integer L and a diagonally dominant matrix E.)  Finally, for the prefixes of a class,

    P - Q k + u . c + sqrt(u S u^T) + (bound for rounding u)  <  -Q/1024

is checked in integers.  A prefix that fails this test is replaced by its two extensions by one
site, which are tested with the sets of the next bond, and so on; complete states are evaluated
exactly.  Classes with few free sites are enumerated completely.
All decisions that matter are comparisons of Python/flint integers.
"""
import os
for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_name, '1')
import hashlib
import json
import sys
import time
from math import isqrt
from multiprocessing import Pool

import numpy as np
from flint import fmpz, fmpz_mat, nmod_mat

# Fixed-point formats: c = integer / 2^CB, S = integer / 2^(2 CB), u = integer / 2^UB, t = integer / 2^TB.
CB, UB, TB = 60, 80, 20

MB = 10                     # the program proves G(x) < -2^(-MB) for all states x

# Search parameters.  They decide whether the proof goes through, never whether it is valid.
DEPTH, OFFSET = 8, 6        # prefixes are enumerated up to site max(DEPTH, k + OFFSET)
DIRECT = 9                  # classes with at most this many free sites are enumerated completely
MAXFAIL = 200000            # give up if more prefixes than this have to be extended at one level
REGS = (1e-12, 1e-10, 1e-8) # relative regularisation of the weight matrices, see cover; larger values are tried if a check fails
EPS = 0.1                   # sets the absolute regularisation of the weight matrices, see floors
INFLATE = (1e-9, 1e-8, 1e-7, 1e-6)                      # relative inflation of S, room for rounding; first success counts
TINY = 1e-13                # absolute inflation of S
SHIFT = 1e-12               # diagonal shift of the Cholesky factorisation in certify_psd
HB, PB = 40, 90             # precision (bits after the binary point) of H and of the scaled matrix in certify_psd

PRIME = 2 ** 61 - 1         # used to prove that an integer matrix is invertible


# ---------------------------------------------------------------- integer matrices and conversions
def imat(M):
    M = np.asarray(M)
    return fmpz_mat(M.shape[0], M.shape[1], M.ravel().tolist())


def stack(blocks):
    rows = sum(M.nrows() for M in blocks)
    return fmpz_mat(rows, blocks[0].ncols(), [x for M in blocks for x in M.entries()])


def to_float(M, shift):
    """approximate M / 2^shift (used for proposals only)"""
    vals = [float(int(x) >> 200) * 2.0 ** (200 - shift) if abs(int(x)) >> 900 else float(int(x)) * 2.0 ** -shift
            for x in M.entries()]
    return np.array(vals).reshape(M.nrows(), M.ncols())


def from_float(X, shift):
    """integer matrix close to X * 2^shift"""
    m, e = np.frexp(X)
    m = np.rint(m * 2.0 ** 53).astype(np.int64).ravel().tolist()
    e = (e.astype(int) - 53 + shift).ravel().tolist()
    return fmpz_mat(X.shape[0], X.shape[1], [a << b if b >= 0 else a >> min(-b, 200) for a, b in zip(m, e)])


# ---------------------------------------------------------------- the certificate and its transfer form
class Certificate:
    """For fixed k the left vector at bond l (between sites l and l+1) has the blocks
         s   sum of all finished terms of the two sums in Q*G
         p   A_2(x_2) ... A_l(x_l)                                   (running product for f(x))
         t   A_2(x_2) ... A_{l-1}(x_{l-1}) (A_l(1) - A_l(0))         (only if x_l = 0: site l filled, still
                                                                     waiting for an occupied right neighbour)
         v   A_2(1) A_3(x_2) ... A_{l+1}(x_l)                        (running product for f(adv x))
         w   A_2(x_{k+2}) ... A_{l-k}(x_l)                           (running product for f(rec x))
    """

    def __init__(self, path):
        z = json.load(open(path))
        self.n, self.P, self.Q, self.q = n, P, Q, q = z['n'], z['P'], z['Q'], z['q']
        assert n >= 3 and P > 0 and Q > 0 and q > 0 and len(z['cores']) == len(z['shapes']) == n - 1
        self.a = {i: np.array(z['cores'][i - 2], dtype=np.int64).reshape(z['shapes'][i - 2]) for i in range(2, n + 1)}
        self.r = {1: 1, n + 1: 1}
        self.r.update({i: self.a[i].shape[2] for i in range(2, n + 1)})
        assert self.r[n] == 1 and all(self.a[i].shape[:2] == (self.r[i - 1], 2) for i in range(2, n + 1))
        # step() works with 64-bit integers; this excludes any overflow there
        assert max(int(np.abs(c).max()) for c in self.a.values()) * 4 * (P + Q) < 2 ** 62

    def sizes(self, l, k, a):
        """block sizes at bond l when x_l = a"""
        r = self.r
        return [r[l], r[l], r[l] if a == 0 else 0, r[l + 1], r[l - k]]

    def step(self, i, a, b, k):
        """integer matrix (scale 2^q): left vector at bond i-1 -> bond i, when x_{i-1} = a and x_i = b"""
        n, P, Q = self.n, self.P, self.Q
        X = self.a[i][:, b]                              # A_i(b)
        D = self.a[i][:, 1] - self.a[i][:, 0]            # A_i(1) - A_i(0)
        row = np.cumsum([0] + self.sizes(i - 1, k, a))
        col = np.cumsum([0] + self.sizes(i, k, b))
        M = np.zeros((row[-1], col[-1]), dtype=np.int64)
        s, p, t, v, w = range(5)

        def put(u, z, Y):
            M[row[u]:row[u + 1], col[z]:col[z + 1]] = Y

        put(s, s, X)
        put(p, p, X)
        if b == 1:
            put(p, s, -Q * D)                            # site i recovers
            if a == 0:
                put(t, s, P * X)                         # site i-1 is filled from site i
        else:
            put(p, s, P * (a + (i == n)) * D)            # site i is filled from site i-1 (and, if i = n, from outside)
            put(p, t, D)                                 # ... and possibly later from site i+1
        put(v, v, self.a[i + 1][:, b] if i < n else [[1 << self.q]])
        put(w, w, self.a[i - k][:, b])
        return M

    def start(self, k):
        """exact left vector (scale 2^(q(k+1))) at bond k+1 for x_2 = ... = x_k = 0, x_{k+1} = 1"""
        n, P, Q, q = self.n, self.P, self.Q, self.q
        s, p, t = fmpz_mat(1, 1, [0]), fmpz_mat(1, 1, [1]), fmpz_mat(1, 1, [0])
        v = imat(self.a[2][:, 1])
        left = 1
        for i in range(2, k + 2):
            b = 1 if i == k + 1 else 0
            X, D = imat(self.a[i][:, b]), imat(self.a[i][:, 1] - self.a[i][:, 0])
            if b == 1:
                s, t = s * X + p * D * (-Q) + t * X * P, fmpz_mat(1, X.ncols())
            else:
                s, t = s * X + p * D * (P * (left + (i == n))), p * D
            p = p * X
            v = v * (imat(self.a[i + 1][:, b]) if i < n else fmpz_mat([[1 << q]]))
            left = b
        e = [x << q for x in s.entries() + p.entries()] + v.entries() + [fmpz(1) << (q * (k + 1))]           # x_{k+1} = 1: no block t
        return fmpz_mat(1, len(e), e)

    def end(self, one, tail, b):
        """column vector at bond n when x_n = b (one = 1 and tail = Q * A_{n-k+1}(1)...A_n(1) in the same fixed-point format)"""
        return [one, -(self.P + self.Q) * one] + ([0] if b == 0 else []) + [self.P * one] + tail

    def tail(self, k):
        """integer column (scale 2^(q k)): A_{n-k+1}(1) ... A_n(1), the ones at the end of rec x"""
        v = fmpz_mat([[1]])
        for i in range(self.n, self.n - k, -1):
            v = imat(self.a[i][:, 1]) * v
        return v.entries()

    def value(self, x):
        """integer f(x) * 2^(q(n-1))"""
        v = fmpz_mat([[1]])
        for i, b in enumerate(x):
            v = v * imat(self.a[i + 2][:, b])
        return int(v[0, 0])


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
    Xf = to_float(X, scale)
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


# ---------------------------------------------------------------- floating-point proposals (nothing here is trusted)
def cover(W, cs, Gs, floor, reg):
    """Proposal of a set E(c, S) that contains the two sets E(cs[b], G Y' G^T), (G, Y') = Gs[b], b = 0, 1, with trace(W S) small.
    Shapes are handled in factored form, S = F Y F^T.  floor = absolute regularisation of diag(W), reg = relative regularisation.
    Returns c, F, Y, the two parameters t, and h, z with F^(-1) = h diag(z)."""
    m = len(W)
    z = np.sqrt(np.diag(W) + floor)                      # work in coordinates in which W has (about) unit diagonal
    w, V = np.linalg.eigh(W / z[:, None] / z[None, :] + np.eye(m) * reg)
    w = np.maximum(w, reg / 2)
    h, F = (V * np.sqrt(w)) @ V.T, (V / np.sqrt(w)) @ V.T / z[:, None]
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


def floors(n, l0, B, end):
    """Absolute regularisation of the weights: component j of the left vector gets at least the weight at which the spread of
    component j of R(y), estimated from sample completions y, contributes an error of about EPS."""
    rng = np.random.default_rng(0)
    x = np.array([rng.random(n + 1) < d for d in (0, 0, .02, .05, .1, .2, .3, .5, .7, .9, 1) for _ in range(8)], dtype=int)
    R, out = {b: np.repeat(end[b][:, None], len(x), 1) for b in (0, 1)}, {}
    for l in range(n - 1, l0 - 1, -1):
        new = {}
        for a in (0, 1):
            new[a] = np.where(x[:, l + 1] == 1, B[(l + 1, a, 1)] @ R[1], B[(l + 1, a, 0)] @ R[0])
            spread = new[a].max(1) - new[a].min(1)
            out[(l, a)] = (EPS / np.maximum(spread, 1e-12 * spread.max() + 1e-300)) ** 2 / len(spread)
        R = new
    return out


def weights(n, l0, B, U):
    """W[(l, a)] = mean of u^T u over the left vectors u at bond l of the prefixes with last symbol a (up to a factor);
    U[a] = left vectors at bond l0, B[(i, a, b)] = step matrices"""
    W = {(l0, a): U[a].T @ U[a] / len(U[a]) for a in (0, 1)}
    for l in range(l0, n - 1):
        for b in (0, 1):
            X = sum(.5 * B[(l + 1, a, b)].T @ W[(l, a)] @ B[(l + 1, a, b)] for a in (0, 1))
            W[(l + 1, b)] = .5 * (X + X.T)
    return W


# ---------------------------------------------------------------- exact proof of one inclusion
def image_contained(c, S, cb, Sb, t, e, H, q):
    """Proves  B E(c', S') in E(c, S)  for  cb = B c' (scale 2^(q+CB)),  Sb = B S' B^T (scale 2^(2q+2CB)),  t = integer / 2^TB.
    T = t w 2^(2q) S  -  w (t + w) Sb  -  t (t + w) d d^T  must be positive semidefinite, w = 2^TB, d = cb - 2^q c."""
    w = 1 << TB
    d = cb - c * (1 << q)
    T = S * (fmpz(t * w) << (2 * q)) - Sb * (w * (t + w)) - d * d.transpose() * (t * (t + w))
    return certify_psd(T, e, H, 2 * CB + 2 * q + (t * w).bit_length())


# ---------------------------------------------------------------- prefixes
def extend(C, left, level, k):
    """left[a] = exact left vectors at bond `level` of prefixes with last symbol a; returns those of all extensions by one site"""
    new = {}
    for b in (0, 1):
        parts = [left[a] * imat(C.step(level + 1, a, b, k)) for a in left]
        if parts:
            new[b] = stack(parts)
    return new


def exact_values(C, left, tail, k, shift):
    """For complete states with exact left vectors `left` at bond n (scale 2^shift): decides with integers whether G < -2^(-MB) holds for all
    of them; also returns the largest value of G (rounded)."""
    q, P, Q = C.q, C.P, C.Q
    values = []
    for b, U in left.items():
        end = C.end(fmpz(1) << (q * k), [Q * x for x in tail], b)
        values += [int(x) for x in (U * fmpz_mat(len(end), 1, end)).entries()]
    scale = shift + q * k
    top = max(values) + ((P - Q * k) << scale)                                          # largest Q*G, scale 2^scale
    return top < -(Q << (scale - MB)), float(fmpz(top) >> (scale - 60)) * 2.0 ** -60 / Q


def test_prefixes(rows, shift, c, S, const, Q):
    """For every row u (exact, scale 2^shift) decides  const + u.c + sqrt(u S u^T) + rounding < -Q 2^(-MB)  with integers.
    Returns the decisions and the left-hand sides, rounded up, as integers of scale 2^(UB+CB)."""
    m = rows.ncols()
    U = fmpz_mat(rows.nrows(), m, [x >> (shift - UB) for x in rows.entries()])         # error in [0, 1) unit per entry
    # |R_j| <= |c_j| + sqrt(S_jj) for R in E(c, S), so the rounding of u changes u.R by less than err units
    err = sum(abs(int(c[j, 0])) + isqrt(int(S[j, j])) + 1 for j in range(m))
    lin, u, us, gap = (U * c).entries(), U.entries(), (U * S).entries(), Q << (UB + CB - MB)
    passed, bounds = [], []
    for i in range(rows.nrows()):
        quad = sum(int(x) * int(y) for x, y in zip(u[i * m:(i + 1) * m], us[i * m:(i + 1) * m]))
        room = -(const << (UB + CB)) - int(lin[i]) - err                               # quad has the square of this scale
        passed.append(quad >= 0 and room > gap and quad < (room - gap) ** 2)
        bounds.append(isqrt(max(quad, 0)) + 1 - room)
    return passed, bounds


# ---------------------------------------------------------------- one class k(x) = k, 1 <= k <= n-1
def check_class(job):
    """returns (k, proved, number of tested prefixes, upper bound for G, number of exact matrix checks, last bond used, seconds)"""
    path, k = job
    clock = time.time()
    C = Certificate(path)
    n, q, P, Q = C.n, C.q, C.P, C.Q
    tail, const = C.tail(k), P - Q * k

    # 1. exact left vectors of all prefixes (x_2..x_l0) of the class, common scale 2^shift
    level, shift, left = k + 1, q * (k + 1), {1: C.start(k)}
    direct = n - level <= DIRECT
    l0 = n if direct else min(max(DEPTH, k + OFFSET), n - 1)
    while level < l0:
        left = extend(C, left, level, k)
        level, shift = level + 1, shift + q
    count = sum(U.nrows() for U in left.values())
    assert count == 2 ** (l0 - k - 1)
    if direct:                                           # these are complete states
        good, top = exact_values(C, left, tail, k, shift)
        return k, good, count, top, 0, n, time.time() - clock

    # 2. end vectors at bond n; the tail block is rounded, error in [0, 1) unit per entry, covered by S_n
    conv = (lambda x: x >> (q * k - CB)) if q * k >= CB else (lambda x: x << (CB - q * k))
    end = {b: C.end(1 << CB, [int(conv(Q * x)) for x in tail], b) for b in (0, 1)}
    c = {(n, b): fmpz_mat(len(end[b]), 1, end[b]) for b in (0, 1)}
    S = {(n, b): fmpz_mat(len(end[b]), len(end[b])) for b in (0, 1)}
    for b in (0, 1):
        for j in range(len(end[b]) - len(tail), len(end[b])):
            S[(n, b)][j, j] = len(tail)

    # 3. weight matrices for the proposals, in floating point
    step = {(i, a, b): C.step(i, a, b, k) for i in range(l0 + 1, n + 1) for a in (0, 1) for b in (0, 1)}
    Bf, ef = {z: M.astype(float) * 2.0 ** -q for z, M in step.items()}, {b: np.array([x / 2 ** CB for x in end[b]]) for b in (0, 1)}
    U = {a: to_float(fmpz_mat(M.nrows(), M.ncols(), [x >> (shift - UB) for x in M.entries()]), UB) for a, M in left.items()}
    W, floor = weights(n, l0, Bf, U), floors(n, l0, Bf, ef)

    # 4. the chain: for l = n-1, ..., l0 and a = 0, 1 choose integers c, S and prove
    #    step(l+1, a, b) E(c_{l+1,b}, S_{l+1,b})  in  E(c_{l,a}, S_{l,a})   for b = 0, 1
    checks = 0
    factors = {(n, b): (np.eye(len(end[b])), np.zeros((len(end[b]), len(end[b])))) for b in (0, 1)}
    for l in range(n - 1, l0 - 1, -1):
        for a in (0, 1):
            M = [imat(step[(l + 1, a, b)]) for b in (0, 1)]
            cb = [M[b] * c[(l + 1, b)] for b in (0, 1)]
            Sb = [M[b] * S[(l + 1, b)] * M[b].transpose() for b in (0, 1)]
            Gs = [(Bf[(l + 1, a, b)] @ factors[(l + 1, b)][0], factors[(l + 1, b)][1]) for b in (0, 1)]
            for reg, inflate in ((r, i) for r in REGS for i in INFLATE):
                if inflate == INFLATE[0]:
                    cf, F, Y, ts, h, z = cover(W[(l, a)], [to_float(x, q + CB)[:, 0] for x in cb], Gs, floor[(l, a)], reg)
                    m, ci, Fi, (e, H) = len(cf), from_float(cf[:, None], CB), from_float(F, CB), scaling(z, h)
                    ts = [max(1, int(round(t * 2 ** TB))) for t in ts]
                Yi = inflated(Y, inflate)
                Si = Fi * from_float(Yi, CB) * Fi.transpose()                                    # scale 2^(3 CB)
                Si = fmpz_mat(m, m, [Si[min(i, j), max(i, j)] >> CB for i in range(m) for j in range(m)])
                if all(image_contained(ci, Si, cb[b], Sb[b], ts[b], e, H, q) for b in (0, 1)):
                    break
            else:
                return k, False, count, float('nan'), checks, l, time.time() - clock
            c[(l, a)], S[(l, a)], factors[(l, a)] = ci, Si, (F, Yi)
            checks += 2

    # 5. exact test  P - Q k + u.c + sqrt(u S u^T) + rounding < -Q 2^(-MB).  A prefix that fails is extended by one site and its two
    #    extensions are tested with the sets of the next bond, and so on; at bond n the states are complete and evaluated exactly.
    top, tested = None, 0
    while left:
        if level == n:
            good, value = exact_values(C, left, tail, k, shift)
            top = value if top is None else max(value, top * 2.0 ** -(UB + CB) / Q)
            return k, good, tested + sum(M.nrows() for M in left.values()), top, checks, level, time.time() - clock
        failed = {}
        for a, rows in left.items():
            passed, bounds = test_prefixes(rows, shift, c[(level, a)], S[(level, a)], const, Q)
            tested += rows.nrows()
            good = [x for x, ok in zip(bounds, passed) if ok]
            if good:
                top = max(good) if top is None else max(top, max(good))
            keep = [i for i, ok in enumerate(passed) if not ok]
            if keep:
                m, e = rows.ncols(), rows.entries()
                failed[a] = fmpz_mat(len(keep), m, [x for i in keep for x in e[i * m:(i + 1) * m]])
        if sum(M.nrows() for M in failed.values()) > MAXFAIL:
            return k, False, tested, float('nan'), checks, level, time.time() - clock
        left = extend(C, failed, level, k)
        level, shift = level + 1, shift + q
    return k, True, tested, top * 2.0 ** -(UB + CB) / Q, checks, level - 1, time.time() - clock


def check_empty(C):
    """the single state x = 0: k = n, rec x = (1,...,1), adv x = (1,0,...,0); returns the exact integer Q*G*2^(q(n-1))"""
    n, P, Q, q = C.n, C.P, C.Q, C.q
    zero, first, last = [0] * (n - 1), [1] + [0] * (n - 2), [0] * (n - 2) + [1]
    f0 = C.value(zero)
    return (P * (C.value(first) - f0) + Q * (C.value([1] * (n - 1)) - f0)      # edge advances, edge recovers
            + P * (C.value(first) - f0) + P * (C.value(last) - f0)             # site 2 filled by the edge, site n from outside
            + ((P - Q * n) << (q * (n - 1))))


def main():
    path = sys.argv[1]
    procs = int(sys.argv[2]) if len(sys.argv) > 2 else max(1, (os.cpu_count() or 2) // 2)
    clock, C = time.time(), Certificate(path)
    n, P, Q, q = C.n, C.P, C.Q, C.q
    print(f'certificate {os.path.basename(path)}  sha256 {hashlib.sha256(open(path, "rb").read()).hexdigest()}')
    print(f'claim: lambda_c >= {P}/{Q}; window n = {n}, {2 ** (n - 1)} states, largest matrix size {max(C.r.values())}', flush=True)
    g = check_empty(C)
    top = float(fmpz(g) >> (q * (n - 1) - 60)) * 2.0 ** -60 / Q
    proved, checks, states = g < -(Q << (q * (n - 1) - MB)), 0, 1
    print(f'empty state: G = {top:.6f}  {"ok" if proved else "FAILED"}', flush=True)
    with Pool(procs) as pool:
        for k, good, count, bound, m, last, sec in pool.imap_unordered(check_class, [(path, k) for k in range(1, n)]):
            proved = proved and good
            checks, states, top = checks + m, states + 2 ** (n - 1 - k), max(top, bound)
            print(f'k = {k:2d}: 2^{n - 1 - k} states, {count} prefixes (up to site {last}), {m} matrix checks, G <= {bound:.6f}  '
                  f'{"ok" if good else "FAILED"}  ({sec:.0f} s)', flush=True)
    assert states == 2 ** (n - 1)
    print(f'{checks} exact matrix checks, largest upper bound for G: {top:.6f}, {time.time() - clock:.0f} s')
    print(f'VERIFIED: G(x) < -1/{2 ** MB} for all {states} states, hence lambda_c >= {P}/{Q}' if proved else 'NOT VERIFIED')
    return 0 if proved else 1


if __name__ == '__main__':
    sys.exit(main())
