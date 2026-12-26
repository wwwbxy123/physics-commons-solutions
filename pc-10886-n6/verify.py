#!/usr/bin/env python3
"""Standalone offline verifier for PC-10886, 3D Ising collection block N6.

Certifies signed two-sided bounds on lambda_{eps,eps,eps}, the OPE ratio
r = lambda_{eps,eps,eps} / lambda_{sigma,sigma,eps}, and tighter two-sided
bounds on lambda_{sigma,sigma,eps} in 3D unitary, parity- and Z_2-invariant
conformal field theories, using:
  - Stage 0: SHA-256 and strict float-free JSON schema check of certificates.json.
  - Stage 1: Exact rational (fractions.Fraction) algebraic verification of the
             HOR (2013) d=3 Volterra operator identity, the (-delta, delta)
             symmetry, the 2D Dolan-Osborn Casimir (a, b) recursion, the
             generating function, the scalar-strip w_2 and n=1 identities,
             the compactified monomial identities, the induction polynomials
             P_3(m) and P_4(m), and the Todorov tau=1 decoupling identity.
  - Stage 2: Independent rigorous ball-arithmetic (flint.arb) calibration checks
             (3D free scalar, two decoupled 3D GFFs in mixed crossing eqs. 3-5,
             free-scalar limit g_{1/2,0}^{+-1/2,-1/2} = u^{1/4}, tau -> 1
             fake-primary limit, pole-cleared vs uncleared isolated block jets,
             weighted-degree vanishing, Ck_tail vs Ck_fixed_L, and Bernstein
             determinant consistency).
  - Stage 3: Rigorous flint.arb certification of all integer-functional tiles
             (eeee, ssss_excl, ssss_sse, mixed_reeh, bench_sse, bench_mixed,
             and the 61 converted localization tiles n2_6652 from accepted
             submission #6652, Bo Chen, 2026-12-24, treated as untrusted
             integer witnesses; all verifier code is written independently).
  - Stage 4: Exact rational stratified coverage (open cells, open edges, and
             vertices) and exact-Fraction verification of all claimed rational
             bounds, outward-rounded decimal bounds, and width-reduction ratios
             (with 120-bit flint.arb for square-root width ratios).
  - Stage 5: Fail-closed negative-control and tamper tests (each must report
             REJECTED).

Dependencies: Python 3 standard library (fractions, hashlib, json) and
python-flint (flint.arb, arb_poly, arb_series, arb_mat, ctx).
Contains zero float literals, zero float() calls, zero assert statements, and
zero floating-point math imports. Output is deterministic and contains no
timestamps or local filesystem paths.
"""
from fractions import Fraction
import hashlib
import json
import flint
from flint import arb, arb_poly, arb_series, arb_mat, ctx

EXPECTED_CERT_SHA256 = "4a7c734cee228e76488aec942062b96f35189e5a75a9704f197d876ab21c2d2a"
CERT_FILENAME = "certificates.json"

def require(cond, msg):
    if cond:
        return
    raise RuntimeError(msg)


def is_pos(x):
    return True if (x > 0) else False


def is_neg(x):
    return True if (x < 0) else False


def ball_width(x):
    return x.upper() - x.lower()


def binom(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    r = 1
    for i in range(1, k + 1):
        r = (r * (n - k + i)) // i
    return r


def arb_q(q):
    if isinstance(q, int):
        return arb(q)
    q = Fraction(q)
    return arb(q.numerator) / arb(q.denominator)


def arb_iv(lo, hi):
    lo = Fraction(lo)
    hi = Fraction(hi)
    require(lo <= hi, "invalid interval")
    if lo == hi:
        return arb_q(lo)
    return arb_q(lo).union(arb_q(hi))


def arb_sym(rad):
    require(rad >= 0, "negative radius")
    return (-rad).union(rad)


def tail_bound_fk(N, k, p, rstar):
    """Rigorous upper bound on sum_{n=N+1}^inf (n+1)^p * C(n, k) * r_*^{n-k}."""
    require(N >= k, "N < k")
    n1 = N + 1
    a1 = arb((n1 + 1) ** p) * arb(binom(n1, k)) * (rstar ** (n1 - k))
    q = rstar * ((arb(n1 + 2) / arb(n1 + 1)) ** p) * (arb(n1 + 1) / arb(n1 + 1 - k))
    require(q < arb(1), "tail ratio >= 1")
    return a1 / (arb(1) - q)


def shift_mat(d, a0, h):
    """(d+1)x(d+1) matrix S: P(a0 + h y) = sum_i (S c)_i y^i."""
    ap = [arb(1)]
    hp = [arb(1)]
    for _ in range(d):
        ap.append(ap[-1] * a0)
        hp.append(hp[-1] * h)
    z = arb(0)
    flat = []
    for i in range(d + 1):
        hi = hp[i]
        for j in range(d + 1):
            flat.append(z if j < i else arb(binom(j, i)) * ap[j - i] * hi)
    return arb_mat(d + 1, d + 1, flat)


def bern_mat(d):
    """(d+1)x(d+1) matrix B mapping monomial coeffs on [0,1] to Bernstein coeffs."""
    z = arb(0)
    flat = []
    for i in range(d + 1):
        for j in range(d + 1):
            flat.append(arb(binom(i, j)) / arb(binom(d, j)) if j <= i else z)
    return arb_mat(d + 1, d + 1, flat)


def de_casteljau_mats(d):
    """(L, R) splitting Bernstein coeffs on [0,1] to [0,1/2] and [1/2,1]."""
    z = arb(0)
    fl = []
    fr = []
    for i in range(d + 1):
        inv_l = arb(1) / arb(1 << i)
        inv_r = arb(1) / arb(1 << (d - i))
        for j in range(d + 1):
            fl.append(arb(binom(i, j)) * inv_l if j <= i else z)
            fr.append(arb(binom(d - i, j - i)) * inv_r if j >= i else z)
    return arb_mat(d + 1, d + 1, fl), arb_mat(d + 1, d + 1, fr)


def mat_all_pos(M):
    nr = M.nrows()
    nc = M.ncols()
    for i in range(nr):
        for j in range(nc):
            if M[i, j] > 0:
                continue
            return False
    return True


def mat_u01(M):
    """Entrywise enclosure of t * M[i, j] for t in [0, 1]."""
    nr, nc = M.nrows(), M.ncols()
    z = arb(0)
    return arb_mat(nr, nc, [M[i, j].union(z) for i in range(nr) for j in range(nc)])


def mat_pm1(M):
    """Entrywise enclosure of t * M[i, j] for t in [-1, 1]."""
    nr, nc = M.nrows(), M.ncols()
    return arb_mat(nr, nc, [M[i, j].union(-M[i, j]) for i in range(nr) for j in range(nc)])


def poly2_mul_mat(A, B):
    """Multiply two bivariate arb polynomials (arb_mat) via Kronecker packing."""
    ra, ca = A.nrows(), A.ncols()
    rb, cb = B.nrows(), B.ncols()
    rc = ra + rb - 1
    cc = ca + cb - 1
    z = arb(0)
    pa = [z] * (ra * cc)
    for i in range(ra):
        o = i * cc
        for j in range(ca):
            pa[o + j] = A[i, j]
    pb = [z] * (rb * cc)
    for i in range(rb):
        o = i * cc
        for j in range(cb):
            pb[o + j] = B[i, j]
    pc = arb_poly(pa) * arb_poly(pb)
    return arb_mat(rc, cc, [pc[i * cc + j] for i in range(rc) for j in range(cc)])


def poly2_mul_lin(P, c0, cy, cz):
    """Multiply bivariate arb_mat P(y, z) (r x c) by (c0 + cy*y + cz*z) -> (r+1)x(c+1)."""
    r, c = P.nrows(), P.ncols()
    z = arb(0)
    w = c + 1
    out = [z] * ((r + 1) * w)
    for i in range(r):
        iw = i * w
        i1w = iw + w
        for j in range(c):
            v = P[i, j]
            out[iw + j] += c0 * v
            out[i1w + j] += cy * v
            out[iw + j + 1] += cz * v
    return arb_mat(r + 1, w, out)


def pad_mat_1(P):
    """Pad (r x c) arb_mat with one zero row and one zero col -> (r+1)x(c+1)."""
    r, c = P.nrows(), P.ncols()
    z = arb(0)
    return arb_mat(r + 1, c + 1, [P[i, j] if (i < r and j < c) else z
                                  for i in range(r + 1) for j in range(c + 1)])


def split_box_2d(bk):
    ds0, ds1, de0, de1 = bk
    if (ds1 - ds0) >= (de1 - de0):
        m = (ds0 + ds1) / 2
        return (ds0, m, de0, de1), (m, ds1, de0, de1)
    m = (de0 + de1) / 2
    return (ds0, ds1, de0, m), (ds0, ds1, m, de1)


def _j_mul_ss(A, B, order, zser):
    out = [zser] * (order + 1)
    for p in range(order + 1):
        acc = zser
        for q in range(p + 1):
            acc = acc + A[q] * B[p - q]
        out[p] = acc
    return out


class CertContext:
    def __init__(self, Lambda, prec=200, N_rad=44):
        require(Lambda >= 1 and Lambda % 2 == 1, "Lambda must be odd >= 1")
        require(N_rad >= max(Lambda, 2), "N_rad too small")
        self.Lambda = Lambda
        self.prec = prec
        self.N_rad = N_rad
        self.cap = Lambda + 1
        self.nmax = Lambda // 2
        ctx.prec = prec
        ctx.cap = self.cap
        half = arb(1) / 2
        q4 = arb(1) / 4
        a = arb_series([arb(0), arb(1)], self.cap)
        one = arb_series([arb(1)], self.cap)
        self.zser = arb_series([arb(0)], self.cap)
        z = (one + a) * half
        omz = (one - a) * half
        den = one + omz.sqrt()
        self.rho_p = z / (den * den)
        self.rstar = arb(3) - arb(2) * arb(2).sqrt()
        require(self.rho_p[0].overlaps(self.rstar), "rstar mismatch")
        self.four_rstar = arb(4) * self.rstar
        self.log_4r = self.four_rstar.log()
        self.lrr = (self.rho_p * (arb(1) / self.rstar)).log()
        self.lrr_pow = [one]
        for i in range(1, self.cap):
            self.lrr_pow.append(self.lrr_pow[-1] * self.lrr * (arb(1) / i))
        require(self.lrr[0].contains(0), "lrr(0) != 0")
        dr = self.rho_p - arb_series([self.rstar], self.cap)
        require(dr[0].contains(0), "dr(0) != 0")
        self.dr_pow = [one]
        for _ in range(Lambda):
            self.dr_pow.append(self.dr_pow[-1] * dr)
        self.omr2_inv = (one - self.rho_p * self.rho_p).inv()
        self.log_1ma = arb_series([arb(1), -arb(1)], self.cap).log()
        # log((1-a)^2 - b^2) = 2 log(1-a) - sum_{n>=1} b^{2n} / (n (1-a)^{2n})
        inv_1ma2 = (arb_series([arb(1), -arb(2), arb(1)], self.cap)).inv()
        self.log_v = [self.log_1ma * 2]
        pw = inv_1ma2
        for n in range(1, self.nmax + 1):
            self.log_v.append(pw * (-arb(1) / n))
            pw = pw * inv_1ma2

        self.P0 = arb_series([q4, q4, -q4, -q4], self.cap)
        self.P0_inv = self.P0.inv()
        self.P2 = arb_series([-q4, -3 * q4], self.cap)
        self.Q1 = arb_series([half, -arb(1), -3 * half], self.cap)
        self.Q3 = -half
        self.one_pa = arb_series([arb(1), arb(1)], self.cap)
        self.one_pa2 = arb_series([arb(1), arb(2), arb(1)], self.cap)
        self.basis_odd = [(m, n) for n in range(self.nmax + 1)
                          for m in range(1, Lambda - 2 * n + 1, 2)]
        self.basis_even = [(m, n) for n in range(self.nmax + 1)
                           for m in range(0, Lambda - 2 * n + 1, 2)]
        self.no = len(self.basis_odd)
        self.ne = len(self.basis_even)
        self.mon_idx = [
            [(i, j) for i in range(Lambda - k + 1) for j in range((Lambda - k - i) // 2 + 1)]
            for k in range(self.cap)
        ]
        self.csr = [
            [arb(binom(n, k)) * (self.rstar ** (n - k)) for k in range(min(n, Lambda) + 1)]
            for n in range(N_rad + 1)
        ]
        za = arb(0)
        self.csr_mat = arb_mat(
            N_rad + 1, self.cap,
            [self.csr[n][k] if k <= n else za for n in range(N_rad + 1) for k in range(self.cap)],
        )
        self.csr_alt_mat = arb_mat(
            N_rad + 1, self.cap,
            [(self.csr[n][k] if n % 2 == 0 else -self.csr[n][k]) if k <= n else za
             for n in range(N_rad + 1) for k in range(self.cap)],
        )
        self.inv_n = [za] + [arb(1) / arb(n) for n in range(1, N_rad + 2)]
        self.rat_n = [za] + [arb(n - 1) / arb(n) for n in range(1, N_rad + 2)]
        Bc = bern_mat(self.cap)
        self.By0 = arb_mat(self.cap + 1, self.cap,
                           [Bc[i, j] for i in range(self.cap + 1) for j in range(self.cap)])
        self.By1 = arb_mat(self.cap + 1, self.cap,
                           [Bc[i, j + 1] for i in range(self.cap + 1) for j in range(self.cap)])
        self.Bz0T = self.By0.transpose()
        self.Bz1T = self.By1.transpose()
        # Uniform radial tail enclosures:
        self.tails_eq = [arb(0).union(tail_bound_fk(N_rad, k, 0, self.rstar)) for k in range(self.cap)]
        self.tails_un_p = [arb(0).union(tail_bound_fk(N_rad, k, 3, self.rstar)) for k in range(self.cap)]
        self.tails_un_m = [arb_sym(tail_bound_fk(N_rad, k, 3, self.rstar)) for k in range(self.cap)]
        self.tails_strip = [arb_sym(tail_bound_fk(N_rad, k, 4, self.rstar)) for k in range(self.cap)]

        self.B_cache = {}
        self.BT_cache = {}
        self.DC_cache = {}
        self.cb_cache = {}
        self.icb_cache = {}
        self.fk_eq_1d_cache = {}
        self.fk_eq_2d_cache = {}
        self.fk_eq_strip_cache = {}
        self.fk_un_1d_cache = {}
        self.fk_un_2d_cache = {}
        self.cas_un_cache = {}
        self.tail_mon_cache = {}
        self.fixed_mon_cache = {}
        self.strip_mon_cache = None
        self.G_eq = self._casimir_basis_jet([arb(0)], [arb(0)], 0)
        self.B_eq = [[[self.omr2_inv * self.dr_pow[k] * self.lrr_pow[i]]
                      for i in range(self.cap - k)] for k in range(self.cap)]

    # ---- Bernstein helpers ----
    def _get_B(self, d):
        if d not in self.B_cache:
            ctx.prec = self.prec
            B = bern_mat(d)
            self.B_cache[d] = B
            self.BT_cache[d] = B.transpose()
        return self.B_cache[d], self.BT_cache[d]

    def _get_DC(self, d):
        if d not in self.DC_cache:
            ctx.prec = self.prec
            L, R = de_casteljau_mats(d)
            self.DC_cache[d] = (L, R, L.transpose(), R.transpose())
        return self.DC_cache[d]

    def _get_cb(self, d):
        if d not in self.cb_cache:
            ctx.prec = self.prec
            self.cb_cache[d] = [arb(binom(d, i)) for i in range(d + 1)]
            self.icb_cache[d] = [arb(1) / arb(binom(d, i)) for i in range(d + 1)]
        return self.cb_cache[d], self.icb_cache[d]

    def to_bern1(self, coeffs):
        d = len(coeffs) - 1
        B, _ = self._get_B(d)
        return B * arb_mat(d + 1, 1, coeffs)

    def to_bern2(self, P):
        By, _ = self._get_B(P.nrows() - 1)
        _, BzT = self._get_B(P.ncols() - 1)
        return By * P * BzT

    def bern1_det(self, b1, b2, b45):
        """Return Bernstein (2d+1, 1) mat of 4*b1*b2 - b45^2."""
        d = b1.nrows() - 1
        cb, _ = self._get_cb(d)
        _, icb2 = self._get_cb(2 * d)
        p1 = arb_poly([b1[i, 0] * cb[i] for i in range(d + 1)])
        p2 = arb_poly([b2[i, 0] * cb[i] for i in range(d + 1)])
        pc = arb_poly([b45[i, 0] * cb[i] for i in range(d + 1)])
        pd = (p1 * p2) * arb(4) - pc * pc
        return arb_mat(2 * d + 1, 1, [pd[k] * icb2[k] for k in range(2 * d + 1)])

    def bern2_det(self, B1, B2, B45):
        """Return Bernstein (2dy+1, 2dz+1) mat of 4*B1*B2 - B45^2."""
        dy = B1.nrows() - 1
        dz = B1.ncols() - 1
        cby, _ = self._get_cb(dy)
        cbz, _ = self._get_cb(dz)
        _, icby = self._get_cb(2 * dy)
        _, icbz = self._get_cb(2 * dz)
        ry, rz = dy + 1, dz + 1
        cc = 2 * dz + 1
        rc = 2 * dy + 1
        z = arb(0)
        def pack(M):
            pa = [z] * (ry * cc)
            for i in range(ry):
                ci = cby[i]
                o = i * cc
                for j in range(rz):
                    pa[o + j] = M[i, j] * (ci * cbz[j])
            return arb_poly(pa)
        p1 = pack(B1)
        p2 = pack(B2)
        pc = pack(B45)
        pd = (p1 * p2) * arb(4) - pc * pc
        flat = []
        for i in range(rc):
            ii = icby[i]
            o = i * cc
            for j in range(cc):
                flat.append(pd[o + j] * (ii * icbz[j]))
        return arb_mat(rc, cc, flat)

    def bern1_pos(self, b0, max_splits=32):
        """Return 1 if certified > 0, -1 if an endpoint is < 0, 0 if undecided."""
        d = b0.nrows() - 1
        if is_neg(b0[0, 0]) or is_neg(b0[d, 0]):
            return -1
        if not (is_pos(b0[0, 0]) and is_pos(b0[d, 0])):
            return 0
        Lm, Rm, _, _ = self._get_DC(d)
        stack = [b0]
        splits = 0
        leaves = 0
        while stack:
            b = stack.pop()
            if mat_all_pos(b):
                leaves += 1
                continue
            if is_neg(b[0, 0]) or is_neg(b[d, 0]):
                return -1
            if not (is_pos(b[0, 0]) and is_pos(b[d, 0])):
                return 0
            if splits >= max_splits:
                return 0
            stack.append(Lm * b)
            stack.append(Rm * b)
            splits += 1
        require(leaves == splits + 1, "1D Bernstein tree invariant")
        return 1

    def bern2_pos(self, b0, max_splits=32):
        """Return 1 if certified > 0, -1 if a corner is < 0, 0 if undecided."""
        dy = b0.nrows() - 1
        dz = b0.ncols() - 1
        for v in (b0[0, 0], b0[dy, 0], b0[0, dz], b0[dy, dz]):
            if is_neg(v):
                return -1
            if not is_pos(v):
                return 0
        Ly, Ry, _, _ = self._get_DC(dy)
        _, _, LzT, RzT = self._get_DC(dz)
        stack = [(b0, 0)]
        splits = 0
        leaves = 0
        while stack:
            b, ax = stack.pop()
            if mat_all_pos(b):
                leaves += 1
                continue
            for v in (b[0, 0], b[dy, 0], b[0, dz], b[dy, dz]):
                if is_neg(v):
                    return -1
                if not is_pos(v):
                    return 0
            if splits >= max_splits:
                return 0
            if ax == 0:
                stack.append((Ly * b, 1))
                stack.append((Ry * b, 1))
            else:
                stack.append((b * LzT, 0))
                stack.append((b * RzT, 0))
            splits += 1
        require(leaves == splits + 1, "2D Bernstein tree invariant")
        return 1

    # ---- Casimir & leg Taylor jets in t (order >= 0) ----
    def _casimir_basis_jet(self, S_j, P_j, order):
        """G[r][n][j][p] = [t^p] [c2^j] g_n(a) for g_0 = a^r, S_ext=sum S_j[p] t^p, P_ext=sum P_j[p] t^p."""
        ctx.prec = self.prec
        ctx.cap = self.cap
        half = arb(1) / 2
        q4 = arb(1) / 4
        zser = self.zser
        R0_j = [self.one_pa2 * (-(S_j[p] * half + (3 * q4 if p == 0 else arb(0)))) for p in range(order + 1)]
        R2_j = [-(S_j[p] * half + (q4 if p == 0 else arb(0))) for p in range(order + 1)]
        S2_j = [arb_series([-(S_j[p] + (5 * q4 if p == 0 else arb(0))),
                            -(S_j[p] + (3 * q4 if p == 0 else arb(0)))], self.cap)
                for p in range(order + 1)]
        C0_j = [self.one_pa * (-P_j[p]) for p in range(order + 1)]
        G = []
        for r in range(self.cap):
            g0 = [arb_series([arb(0)] * r + [arb(1)], self.cap)] + [zser] * order
            gs = [[g0]]
            for n in range(self.nmax):
                inv_c = arb(1) / (4 * (n + 1) * (n + 1))
                gn_list = gs[n]
                nxt = [[zser] * (order + 1) for _ in range(n + 2)]
                q1n = self.Q1 * (2 * n)
                p2n = self.P2 * (2 * n * (2 * n - 1))
                c_gn1 = [R0_j[p] + (q1n if p == 0 else zser) for p in range(order + 1)]
                c_gn0 = [S2_j[p] * (2 * n) + C0_j[p] + (p2n if p == 0 else zser) for p in range(order + 1)]
                if n >= 1:
                    q3n = 2 * (n - 1) * self.Q3
                    c_gm1 = [R2_j[p] + (q3n if p == 0 else arb(0)) for p in range(order + 1)]
                for j in range(n + 1):
                    gn = gn_list[j]
                    gn1 = [s.derivative() for s in gn]
                    gn2 = [s.derivative() for s in gn1]
                    t1 = _j_mul_ss(c_gn1, gn1, order, zser)
                    t0 = _j_mul_ss(c_gn0, gn, order, zser)
                    rhs = [self.P0 * gn2[p] + t1[p] + t0[p] for p in range(order + 1)]
                    if n >= 1 and j <= n - 1:
                        gm = gs[n - 1][j]
                        gm1 = [s.derivative() for s in gm]
                        gm2 = [s.derivative() for s in gm1]
                        for p in range(order + 1):
                            acc = rhs[p] + self.P2 * gm2[p]
                            for q in range(p + 1):
                                acc = acc + gm1[p - q] * c_gm1[q]
                            rhs[p] = acc
                    for p in range(order + 1):
                        nxt[j][p] = nxt[j][p] + (-rhs[p]) * self.P0_inv * inv_c
                        nxt[j + 1][p] = nxt[j + 1][p] + gn[p] * self.P0_inv * inv_c
                gs.append(nxt)
            G.append(gs)
        return G

    def _casimir_pair_unit_jet(self, d0, order):
        """Unit-slope (delta = d0 + t) jets for dd and mdd up to order >= 0."""
        ctx.prec = self.prec
        z = arb(0)
        one = arb(1)
        q4 = one / 4
        if order == 0:
            Sd, Pd = [z], [-d0 * d0 * q4]
            Sm, Pm = [d0], [d0 * d0 * q4]
        elif order == 1:
            Sd, Pd = [z, z], [-d0 * d0 * q4, -d0 / 2]
            Sm, Pm = [d0, one], [d0 * d0 * q4, d0 / 2]
        else:
            pad = [z] * (order - 2)
            Sd, Pd = [z, z, z] + pad, [-d0 * d0 * q4, -d0 / 2, -q4] + pad
            Sm, Pm = [d0, one, z] + pad, [d0 * d0 * q4, d0 / 2, q4] + pad
        return self._casimir_basis_jet(Sd, Pd, order), self._casimir_basis_jet(Sm, Pm, order)

    def _mul_log_v(self, leg):
        ctx.prec = self.prec
        ctx.cap = self.cap
        out = []
        for n in range(self.nmax + 1):
            acc = self.zser
            for j in range(n + 1):
                acc = acc + leg[j] * self.log_v[n - j]
            out.append(acc)
        return out

    def leg_polys(self, leg_exp):
        ctx.prec = self.prec
        ctx.cap = self.cap
        leg = []
        cn = arb(1)
        for n in range(self.nmax + 1):
            leg.append((self.log_1ma * (2 * (leg_exp - n))).exp() * cn)
            cn = cn * (-(leg_exp - n)) / (n + 1)
        return leg

    def leg_unit_jet(self, leg_exp, order):
        """Return [leg^{(p)} / p! for p = 0..order] (unit slope in leg_exp)."""
        out = [self.leg_polys(leg_exp)]
        for p in range(1, order + 1):
            invp = arb(1) / p
            out.append([s * invp for s in self._mul_log_v(out[-1])])
        return out

    def _B_unit_jet(self, d0, order):
        """Unit-slope (delta = d0 + t) jet for omr2_inv * (1-a)^{-delta} * dr^k * lrr^i/i!."""
        ctx.prec = self.prec
        ctx.cap = self.cap
        b0 = self.omr2_inv * (self.log_1ma * (-d0)).exp()
        bases = [b0]
        for p in range(1, order + 1):
            bases.append(bases[-1] * self.log_1ma * (-arb(1) / p))
        return [[[bases[p] * self.dr_pow[k] * self.lrr_pow[i] for p in range(order + 1)]
                 for i in range(self.cap - k)] for k in range(self.cap)]

    def build_Ck_from_unit(self, G_u, B_u, leg_u, h_del, h_leg, alpha_odd, alpha_even, target_p):
        """Compute ONLY the [t^{target_p}] coefficient of C_k when delta = d0 + h_del*t,
        leg_exp = l0 + h_leg*t, given unit-slope jets G_u, B_u, leg_u of order >= target_p.
        Returns C[k] = list of arb aligned with self.mon_idx[k].
        """
        ctx.prec = self.prec
        ctx.cap = self.cap
        Lam = self.Lambda
        z = arb(0)
        # Scale leg_u by h_leg^p, compute wt_g[p][n][m]
        hl_pow = [arb(1)]
        hd_pow = [arb(1)]
        for _ in range(target_p):
            hl_pow.append(hl_pow[-1] * h_leg)
            hd_pow.append(hd_pow[-1] * h_del)
        wt_g = []
        for p in range(target_p + 1):
            hp = hl_pow[p]
            wg = [[z] * (Lam - 2 * n + 1) for n in range(self.nmax + 1)]
            if hp.is_zero():
                wt_g.append(wg)
                continue
            leg = leg_u[p]
            if alpha_odd is not None:
                for (m, n), al in zip(self.basis_odd, alpha_odd):
                    if al == 0:
                        continue
                    ah = al * hp
                    for jn in range(n + 1):
                        lj = leg[jn]
                        wr = wg[n - jn]
                        for jm in range(m + 1):
                            wr[m - jm] += ah * lj[jm]
            if alpha_even is not None:
                for (m, n), al in zip(self.basis_even, alpha_even):
                    if al == 0:
                        continue
                    ah = al * hp
                    for jn in range(n + 1):
                        lj = leg[jn]
                        wr = wg[n - jn]
                        for jm in range(m + 1):
                            wr[m - jm] += ah * lj[jm]
            wt_g.append(wg)
        # h_rc[q][r][j] = [t^q] of (wt_g . G) for q = 0..target_p
        g_ord = len(G_u[0][0][0]) - 1
        b_ord = len(B_u[0][0]) - 1
        h_rc = []
        for q in range(target_p + 1):
            hq = []
            for r in range(self.cap):
                gs = G_u[r]
                jmax = (Lam - r) // 2
                hr = [z] * (jmax + 1)
                for pg in range(min(q, g_ord) + 1):
                    pl = q - pg
                    hdp = hd_pow[pg]
                    if hdp == 0 or hl_pow[pl] == 0:
                        continue
                    wg = wt_g[pl]
                    for n in range(self.nmax + 1):
                        wn = wg[n]
                        gn = gs[n]
                        jm_n = min(n, jmax)
                        for m in range(Lam - 2 * n + 1):
                            w = wn[m]
                            if w == 0:
                                continue
                            wh = w * hdp
                            for j in range(jm_n + 1):
                                hr[j] += wh * gn[j][pg][m]
                hq.append(hr)
            h_rc.append(hq)
        C = []
        for k in range(self.cap):
            ck = []
            for (i, j) in self.mon_idx[k]:
                acc = z
                for pb in range(min(target_p, b_ord) + 1):
                    hdp = hd_pow[pb]
                    if hdp == 0:
                        continue
                    ser = B_u[k][i][pb]
                    hq = h_rc[target_p - pb]
                    sub = z
                    for r in range(i + k, Lam - 2 * j + 1):
                        sub += ser[r] * hq[r][j]
                    acc += sub * hdp
                ck.append(acc)
            C.append(ck)
        return C

    def build_Ck_eq(self, leg, alpha_odd, alpha_even):
        return self.build_Ck_from_unit(self.G_eq, self.B_eq, [leg], arb(0), arb(0),
                                       alpha_odd, alpha_even, 0)

    def _C_scale(self, C, sc):
        return [[v * sc for v in ck] for ck in C]

    def _C_half_diff(self, Ca, Cb):
        half = arb(1) / 2
        return [[(a - b) * half for a, b in zip(cka, ckb)] for cka, ckb in zip(Ca, Cb)]

    # ---- Monomial bases in s (fixed L), D (strip), and (s, xi) (tail) ----
    def _fixed_mons(self, L):
        if L in self.fixed_mon_cache:
            return self.fixed_mon_cache[L]
        ctx.prec = self.prec
        Lam = self.Lambda
        La = arb(L)
        half = arb(1) / 2
        p_s = arb_poly([arb(0), arb(1)])
        p_D = arb_poly([arb(1), La])
        p_c2 = arb_poly([half, (2 * La - 3) * half, La * (La - 1)])
        sp_ = [arb_poly([arb(1)])]
        dp_ = [arb_poly([arb(1)])]
        cp_ = [arb_poly([arb(1)])]
        for _ in range(Lam):
            sp_.append(sp_[-1] * p_s)
            dp_.append(dp_[-1] * p_D)
        for _ in range(self.nmax):
            cp_.append(cp_[-1] * p_c2)
        mons = {}
        for i in range(Lam + 1):
            for j in range((Lam - i) // 2 + 1):
                mons[(i, j)] = sp_[Lam - i - 2 * j] * dp_[i] * cp_[j]
        self.fixed_mon_cache[L] = mons
        return mons

    def _strip_mons(self):
        """D^i * (D(D-3)/2)^j as arb_poly in D (degree <= Lambda)."""
        if self.strip_mon_cache is not None:
            return self.strip_mon_cache
        ctx.prec = self.prec
        Lam = self.Lambda
        half = arb(1) / 2
        p_D = arb_poly([arb(0), arb(1)])
        p_c2 = arb_poly([arb(0), -3 * half, half])
        dp_ = [arb_poly([arb(1)])]
        cp_ = [arb_poly([arb(1)])]
        for _ in range(Lam):
            dp_.append(dp_[-1] * p_D)
        for _ in range(self.nmax):
            cp_.append(cp_[-1] * p_c2)
        mons = {(i, j): dp_[i] * cp_[j]
                for i in range(Lam + 1) for j in range((Lam - i) // 2 + 1)}
        self.strip_mon_cache = mons
        return mons

    def Ck_fixed_L(self, C, L):
        ctx.prec = self.prec
        mons = self._fixed_mons(L)
        cap = self.cap
        cols = []
        for k, ck in enumerate(C):
            acc = arb_poly([arb(0)])
            for ij, coef in zip(self.mon_idx[k], ck):
                if coef == 0:
                    continue
                acc = acc + mons[ij] * coef
            cols.append(acc)
        return arb_mat(cap, cap, [cols[k][m] for m in range(cap) for k in range(cap)])

    def Ck_strip(self, C):
        ctx.prec = self.prec
        mons = self._strip_mons()
        cap = self.cap
        cols = []
        for k, ck in enumerate(C):
            acc = arb_poly([arb(0)])
            for ij, coef in zip(self.mon_idx[k], ck):
                if coef == 0:
                    continue
                acc = acc + mons[ij] * coef
            cols.append(acc)
        return arb_mat(cap, cap, [cols[k][m] for m in range(cap) for k in range(cap)])

    def _tail_mons(self, L_star):
        if L_star in self.tail_mon_cache:
            return self.tail_mon_cache[L_star]
        ctx.prec = self.prec
        Lam = self.Lambda
        Ls = arb(L_star)
        z = arb(0)
        one = arb(1)
        half = one / 2
        p_u = arb_mat(2, 2, [z, z, z, one])
        p_q = arb_mat(2, 1, [one, Ls])
        q_m_3u = arb_mat(2, 2, [one, z, Ls, -arb(3)])
        q_m_x = arb_mat(2, 2, [one, -one, Ls, z])
        q_m_x_pu = arb_mat(2, 2, [one, -one, Ls, one])
        t1 = poly2_mul_mat(p_q, q_m_3u)
        t2 = poly2_mul_mat(q_m_x, q_m_x_pu)
        p_c2 = arb_mat(3, 3, [((t1[i, j] if j < 2 else z) + t2[i, j]) * half
                              for i in range(3) for j in range(3)])
        up = [arb_mat(1, 1, [one])]
        qp = [arb_mat(1, 1, [one])]
        cp = [arb_mat(1, 1, [one])]
        for _ in range(Lam):
            up.append(poly2_mul_mat(up[-1], p_u))
            qp.append(poly2_mul_mat(qp[-1], p_q))
        for _ in range(self.nmax):
            cp.append(poly2_mul_mat(cp[-1], p_c2))
        mons = {}
        cap = self.cap
        for i in range(Lam + 1):
            for j in range((Lam - i) // 2 + 1):
                m = poly2_mul_mat(poly2_mul_mat(up[Lam - i - 2 * j], qp[i]), cp[j])
                nr, nc = m.nrows(), m.ncols()
                require(nr <= cap and nc <= cap, "tail mon deg overflow")
                mons[(i, j)] = arb_mat(cap, cap, [m[a, b] if (a < nr and b < nc) else z
                                                  for a in range(cap) for b in range(cap)])
        self.tail_mon_cache[L_star] = mons
        return mons

    def Ck_tail(self, C, L_star):
        ctx.prec = self.prec
        mons = self._tail_mons(L_star)
        cap = self.cap
        out = []
        for k, ck in enumerate(C):
            acc = arb_mat(cap, cap)
            for ij, coef in zip(self.mon_idx[k], ck):
                if coef == 0:
                    continue
                acc = acc + mons[ij] * coef
            out.append(acc)
        return out

    # ---- Volterra radial series ----
    def _volterra_series(self, s_s, t_s, u_s, d2, clear_tau1, is_eq, tcap):
        """d2 may be an arb or an arb_series of length tcap.
        Returns fp (or (fp, fm)) indexed as fp[k][p] for 0 <= k < cap, 0 <= p < tcap.
        """
        ctx.prec = self.prec
        ctx.cap = tcap
        N = self.N_rad
        cap = self.cap
        two = arb(2)
        rat_n = self.rat_n
        inv_n = self.inv_n
        if tcap == 1:
            one = arb(1)
            s = s_s[0]
            t = t_s[0]
            u = u_s[0]
            if is_eq:
                vs = [arb(0)] * (N + 1)
                v = one
                for n in range(0, N + 1, 2):
                    vs[n] = v
                    if n + 2 <= N:
                        n2 = n + 2
                        d1 = two + u * (n2 - 3)
                        d2f = one + s * (n2 - 2)
                        d3 = two - t + u * (n2 - 1)
                        if not (is_pos(d1) and is_pos(d2f) and is_pos(d3)):
                            return None
                        v = v * (one - u / d1) * (one - s / d2f) * (one - u / d3) * rat_n[n2]
                Fp = arb_mat(1, N + 1, vs) * self.csr_mat
                return [[Fp[0, k]] for k in range(cap)]
            d2v = d2[0] if isinstance(d2, arb_series) else d2
            d2_4 = d2v * 4
            d2_2 = d2v * 2
            if clear_tau1:
                den0 = two - t
                if not is_pos(den0):
                    return None
                v0 = one - s
                v1 = (s * (one - u) * d2_2) / den0
            else:
                v0 = one
                v1 = u * d2_2
            vs = [v0, v1]
            Tp = (one - u) * v0
            vm2, vm1 = v0, v1
            for n in range(2, N + 1):
                d1 = two + u * (n - 3)
                d2f = one + s * (n - 2)
                d3 = two - t + u * (n - 1)
                if not (is_pos(d1) and is_pos(d2f) and is_pos(d3)):
                    return None
                rat = (one - u / d1) * (one - s / d2f) * (one - u / d3) * rat_n[n]
                dm = one + u * (n - 2)
                vn = rat * vm2 + ((s / d2f) * (dm / d1) * ((dm * vm1 + Tp * 2) / d3)) * (d2_4 * inv_n[n])
                vs.append(vn)
                Tp = Tp + dm * vm1
                vm2, vm1 = vm1, vn
            Vm = arb_mat(1, N + 1, vs)
            Fp = Vm * self.csr_mat
            Fm = Vm * self.csr_alt_mat
            return [[Fp[0, k]] for k in range(cap)], [[Fm[0, k]] for k in range(cap)]

        one = arb_series([arb(1)], tcap)
        if is_eq:
            za = arb(0)
            flat = [za] * (tcap * (N + 1))
            v = one
            for n in range(0, N + 1, 2):
                for p in range(tcap):
                    flat[p * (N + 1) + n] = v[p]
                if n + 2 <= N:
                    n2 = n + 2
                    d1 = two + u_s * (n2 - 3)
                    d2f = one + s_s * (n2 - 2)
                    d3 = two - t_s + u_s * (n2 - 1)
                    if not (is_pos(d1[0]) and is_pos(d2f[0]) and is_pos(d3[0])):
                        return None
                    v = v * (one - u_s / d1) * (one - s_s / d2f) * (one - u_s / d3) * rat_n[n2]
            Fp = arb_mat(tcap, N + 1, flat) * self.csr_mat
            return [[Fp[p, k] for p in range(tcap)] for k in range(cap)]
        d2_4 = d2 * 4
        d2_2 = d2 * 2
        if clear_tau1:
            den0 = two - t_s
            if not is_pos(den0[0]):
                return None
            v0 = one - s_s
            v1 = (s_s * (one - u_s) * d2_2) / den0
        else:
            v0 = one
            v1 = u_s * d2_2
        vs = [v0, v1]
        Tp = (one - u_s) * v0
        vm2, vm1 = v0, v1
        for n in range(2, N + 1):
            d1 = two + u_s * (n - 3)
            d2f = one + s_s * (n - 2)
            d3 = two - t_s + u_s * (n - 1)
            if not (is_pos(d1[0]) and is_pos(d2f[0]) and is_pos(d3[0])):
                return None
            rat = (one - u_s / d1) * (one - s_s / d2f) * (one - u_s / d3) * rat_n[n]
            dm = one + u_s * (n - 2)
            term2 = ((s_s / d2f) * (dm / d1) * ((dm * vm1 + Tp * 2) / d3)) * (d2_4 * inv_n[n])
            vn = rat * vm2 + term2
            vs.append(vn)
            Tp = Tp + dm * vm1
            vm2, vm1 = vm1, vn
        Vm = arb_mat(tcap, N + 1, [vs[n][p] for p in range(tcap) for n in range(N + 1)])
        Fp = Vm * self.csr_mat
        Fm = Vm * self.csr_alt_mat
        return ([[Fp[p, k] for p in range(tcap)] for k in range(cap)],
                [[Fm[p, k] for p in range(tcap)] for k in range(cap)])

    def fk_eq_1d(self, s0_q, s1_q, L, order=2):
        key = (L, s0_q, s1_q, order)
        if key in self.fk_eq_1d_cache:
            return self.fk_eq_1d_cache[key]
        ctx.prec = self.prec
        s0, s1 = arb_q(s0_q), arb_q(s1_q)
        h = s1 - s0
        sb = s0.union(s1)
        La = arb(L)
        def mk(base, tc):
            ctx.cap = tc
            ss = arb_series([base, h], tc)
            if L == 0:
                return ss, arb_series([arb(1)], tc), ss
            ts = (arb_series([arb(1)], tc) + ss * La).inv()
            return ss, ts, (arb_series([arb(1)], tc) - ts) * (arb(1) / La)
        if s0_q == s1_q:
            f0 = self._volterra_series(*mk(s0, 1), None, False, True, 1)
            require(f0 is not None, "fk_eq_1d point denom")
            out = [arb_poly([f0[k][0] + self.tails_eq[k]]) for k in range(self.cap)]
            self.fk_eq_1d_cache[key] = out
            return out
        f0 = self._volterra_series(*mk(s0, order), None, False, True, order)
        fb = self._volterra_series(*mk(sb, order + 1), None, False, True, order + 1)
        if f0 is None or fb is None:
            return None
        out = []
        for k in range(self.cap):
            cs = [f0[k][j] for j in range(order)] + [fb[k][order]]
            cs[0] = cs[0] + self.tails_eq[k]
            out.append(arb_poly(cs))
        self.fk_eq_1d_cache[key] = out
        return out

    def fk_eq_strip_1d(self, d0_q, d1_q, order=2):
        """Cleared (2D-1) f_k(D) for delta=0, L=0, D in [d0, d1] subset [1/2, 1].
        0 <= w_n <= 1 for all n >= 0 (w_0=2D-1, w_2=(1-D)^2/(D+1), w_{2s}/w_{2s-2} in (0,1)).
        """
        require(d0_q >= Fraction(1, 2) and d1_q <= Fraction(1), "strip out of [1/2, 1]")
        key = (d0_q, d1_q, order)
        if key in self.fk_eq_strip_cache:
            return self.fk_eq_strip_cache[key]
        ctx.prec = self.prec
        d0, d1 = arb_q(d0_q), arb_q(d1_q)
        h = d1 - d0
        db = d0.union(d1)
        def run(base, tc):
            ctx.cap = tc
            Ds = arb_series([base, h], tc)
            one = arb_series([arb(1)], tc)
            w0 = Ds * 2 - one
            w2 = ((one - Ds) * (one - Ds)) / (Ds + one)
            fp = [arb_series([arb(0)], tc) for _ in range(self.cap)]
            fp[0] = w0
            w = w2
            for n in range(2, self.N_rad + 1, 2):
                row = self.csr[n]
                for k in range(len(row)):
                    fp[k] = fp[k] + w * row[k]
                if n + 2 <= self.N_rad:
                    n1 = n + 1
                    n2 = n + 2
                    # (n1/n2) * (2D+n1-3)/(2D+n2-3) * (D+n1-2)/(D+n2-1)
                    # since (D+n1-1) == (D+n2-2) cancels.
                    den1 = Ds * 2 + arb(n2 - 3)
                    den2 = Ds + arb(n2 - 1)
                    w = w * (one - one / den1) * (one - (one * 2) / den2) * (arb(n1) / arb(n2))
            return fp
        f0 = run(d0, order)
        fb = run(db, order + 1)
        out = []
        for k in range(self.cap):
            cs = [f0[k][j] for j in range(order)] + [fb[k][order]]
            cs[0] = cs[0] + self.tails_eq[k]
            out.append(arb_poly(cs))
        self.fk_eq_strip_cache[key] = out
        return out

    def fk_eq_2d(self, s0_q, s1_q, x0_q, x1_q, L_star):
        key = (L_star, s0_q, s1_q, x0_q, x1_q)
        if key in self.fk_eq_2d_cache:
            return self.fk_eq_2d_cache[key]
        ctx.prec = self.prec
        s0, s1 = arb_q(s0_q), arb_q(s1_q)
        x0, x1 = arb_q(x0_q), arb_q(x1_q)
        hs, hx = s1 - s0, x1 - x0
        sb, xb = s0.union(s1), x0.union(x1)
        Ls = arb(L_star)
        def mk(s_ser, x_ser, tc):
            ctx.cap = tc
            invq = (arb_series([arb(1)], tc) + s_ser * Ls).inv()
            ts = x_ser * invq
            us = x_ser * (arb_series([arb(1)], tc) - invq) * (arb(1) / Ls)
            return s_ser, ts, us
        ctx.cap = 1
        f0 = self._volterra_series(*mk(arb_series([s0], 1), arb_series([x0], 1), 1), None, False, True, 1)
        ctx.cap = 2
        fs = self._volterra_series(*mk(arb_series([sb, hs], 2), arb_series([xb], 2), 2), None, False, True, 2)
        fx = self._volterra_series(*mk(arb_series([sb], 2), arb_series([xb, hx], 2), 2), None, False, True, 2)
        if f0 is None or fs is None or fx is None:
            return None
        out = [(f0[k][0] + self.tails_eq[k], fs[k][1], fx[k][1]) for k in range(self.cap)]
        self.fk_eq_2d_cache[key] = out
        return out

    def fk_un_1d(self, s0_q, s1_q, L, d2_m, d2_B, is_pt, clear_tau1, order=2):
        """Return (fp0, fm0, gp, gm) where f_k(s0+h*y; d2) = f0_k(y) + (d2 - d2_m)*g_k."""
        ctx.prec = self.prec
        s0, s1 = arb_q(s0_q), arb_q(s1_q)
        h = s1 - s0
        sb = s0.union(s1)
        La = arb(L)
        def mk(base, slope, tc):
            ctx.cap = tc
            ss = arb_series([base, slope], tc) if tc > 1 else arb_series([base], 1)
            if L == 0:
                return ss, arb_series([arb(1)], tc), ss
            ts = (arb_series([arb(1)], tc) + ss * La).inv()
            return ss, ts, (arb_series([arb(1)], tc) - ts) * (arb(1) / La)
        if is_pt:
            r0 = self._volterra_series(*mk(s0, h, order), d2_m, clear_tau1, False, order)
            rb = self._volterra_series(*mk(sb, h, order + 1), d2_m, clear_tau1, False, order + 1)
            if r0 is None or rb is None:
                return None
            fp0, fm0 = r0
            fpb, fmb = rb
            outp, outm = [], []
            for k in range(self.cap):
                cp = [fp0[k][j] for j in range(order)] + [fpb[k][order]]
                cm = [fm0[k][j] for j in range(order)] + [fmb[k][order]]
                cp[0] = cp[0] + self.tails_un_p[k]
                cm[0] = cm[0] + self.tails_un_m[k]
                outp.append(arb_poly(cp))
                outm.append(arb_poly(cm))
            return outp, outm, None, None
        rm = self._volterra_series(*mk(s0, arb(0), 1), d2_m, clear_tau1, False, 1)
        ctx.cap = 2
        d2_ser = arb_series([d2_B, arb(1)], 2)
        rg = self._volterra_series(*mk(s0, arb(0), 2), d2_ser, clear_tau1, False, 2)
        r0 = self._volterra_series(*mk(s0, h, order), d2_B, clear_tau1, False, order) if order > 1 else None
        rb = self._volterra_series(*mk(sb, h, order + 1), d2_B, clear_tau1, False, order + 1)
        if rm is None or rg is None or rb is None or (order > 1 and r0 is None):
            return None
        fpm, fmm = rm
        fpg, fmg = rg
        fpb, fmb = rb
        outp, outm, gp, gm = [], [], [], []
        for k in range(self.cap):
            cp = [fpm[k][0] + self.tails_un_p[k]]
            cm = [fmm[k][0] + self.tails_un_m[k]]
            for j in range(1, order):
                cp.append(r0[0][k][j])
                cm.append(r0[1][k][j])
            cp.append(fpb[k][order])
            cm.append(fmb[k][order])
            outp.append(arb_poly(cp))
            outm.append(arb_poly(cm))
            gp.append(fpg[k][1])
            gm.append(fmg[k][1])
        return outp, outm, gp, gm

    def fk_un_2d(self, s0_q, s1_q, x0_q, x1_q, L_star, d2_m, d2_B, is_pt):
        """Return (fp0, fm0, gp, gm) where f_k(s0+hs*y, x0+hx*z; d2) = (c0+cy*y+cz*z) + (d2-d2_m)*g_k."""
        ctx.prec = self.prec
        s0, s1 = arb_q(s0_q), arb_q(s1_q)
        x0, x1 = arb_q(x0_q), arb_q(x1_q)
        hs, hx = s1 - s0, x1 - x0
        sb, xb = s0.union(s1), x0.union(x1)
        Ls = arb(L_star)
        def mk(s_ser, x_ser, tc):
            ctx.cap = tc
            invq = (arb_series([arb(1)], tc) + s_ser * Ls).inv()
            ts = x_ser * invq
            us = x_ser * (arb_series([arb(1)], tc) - invq) * (arb(1) / Ls)
            return s_ser, ts, us
        ctx.cap = 1
        rm = self._volterra_series(*mk(arb_series([s0], 1), arb_series([x0], 1), 1), d2_m, True, False, 1)
        ctx.cap = 2
        d2_use = d2_m if is_pt else d2_B
        rs = self._volterra_series(*mk(arb_series([sb, hs], 2), arb_series([xb], 2), 2), d2_use, True, False, 2)
        rx = self._volterra_series(*mk(arb_series([sb], 2), arb_series([xb, hx], 2), 2), d2_use, True, False, 2)
        if rm is None or rs is None or rx is None:
            return None
        outp = [(rm[0][k][0] + self.tails_un_p[k], rs[0][k][1], rx[0][k][1]) for k in range(self.cap)]
        outm = [(rm[1][k][0] + self.tails_un_m[k], rs[1][k][1], rx[1][k][1]) for k in range(self.cap)]
        if is_pt:
            return outp, outm, None, None
        ctx.cap = 2
        d2_ser = arb_series([d2_B, arb(1)], 2)
        rg = self._volterra_series(*mk(arb_series([s0], 2), arb_series([x0], 2), 2), d2_ser, True, False, 2)
        if rg is None:
            return None
        return outp, outm, [rg[0][k][1] for k in range(self.cap)], [rg[1][k][1] for k in range(self.cap)]

    # ---- Assembly helpers (shift exact P_k FIRST, then C-speed arb_mat sum.) ----
    def _asm_1d_p(self, P_mat, Sm, fk_polys, d, order):
        """Shift P_mat (cap x cap, col k = P_k) first, then contract with fk in C."""
        cap = self.cap
        Q = Sm * P_mat
        Fm = arb_mat(cap, order + 1, [fk_polys[k][j] for k in range(cap) for j in range(order + 1)])
        A = Q * Fm
        coeffs = [arb(0)] * (d + 1)
        for j in range(order + 1):
            for i in range(cap):
                coeffs[i + j] += A[i, j]
        return self.to_bern1(coeffs)

    def _asm_1d_both(self, P_mat, Sm, Fm, gm, d, order):
        cap = self.cap
        Q = Sm * P_mat
        A = Q * Fm
        coeffs = [arb(0)] * (d + 1)
        for j in range(order + 1):
            for i in range(cap):
                coeffs[i + j] += A[i, j]
        ag = Q * gm
        return (self.to_bern1(coeffs),
                self.to_bern1([ag[i, 0] if i < cap else arb(0) for i in range(d + 1)]))

    def _asm_1d_sc_p(self, P_mat, Sm, gk, d):
        cap = self.cap
        acc = (Sm * P_mat) * arb_mat(cap, 1, gk)
        return self.to_bern1([acc[i, 0] if i < cap else arb(0) for i in range(d + 1)])

    def _asm_2d_p(self, Pk_list, Sy, SzT, fk_lin):
        """Shift each P_k first to avoid ball blowup, then sum and convert to Bernstein."""
        cap = self.cap
        Q0 = arb_mat(cap, cap)
        Qy = arb_mat(cap, cap)
        Qz = arb_mat(cap, cap)
        for k in range(cap):
            c0, cy, cz = fk_lin[k]
            Qk = Sy * Pk_list[k] * SzT
            Q0 = Q0 + Qk * c0
            Qy = Qy + Qk * cy
            Qz = Qz + Qk * cz
        return (self.By0 * Q0 + self.By1 * Qy) * self.Bz0T + (self.By0 * Qz) * self.Bz1T

    def _asm_2d_both(self, Pk_list, Sy, SzT, fk_lin, gk):
        cap = self.cap
        Q0 = arb_mat(cap, cap)
        Qy = arb_mat(cap, cap)
        Qz = arb_mat(cap, cap)
        Qg = arb_mat(cap, cap)
        for k in range(cap):
            c0, cy, cz = fk_lin[k]
            Qk = Sy * Pk_list[k] * SzT
            Q0 = Q0 + Qk * c0
            Qy = Qy + Qk * cy
            Qz = Qz + Qk * cz
            Qg = Qg + Qk * gk[k]
        return ((self.By0 * Q0 + self.By1 * Qy) * self.Bz0T + (self.By0 * Qz) * self.Bz1T,
                (self.By0 * Qg) * self.Bz0T)

    def _asm_2d_sc_p(self, Pk_list, Sy, SzT, gk):
        cap = self.cap
        acc = arb_mat(cap, cap)
        for k in range(cap):
            acc = acc + (Sy * Pk_list[k] * SzT) * gk[k]
        return (self.By0 * acc) * self.Bz0T

    # ---- Scalar isolated blocks (finite N-term, supports arb_series) ----
    def _fk_scalar_eq_N(self, de_s, tcap):
        ctx.prec = self.prec
        ctx.cap = tcap
        one = arb_series([arb(1)], tcap)
        fp = [arb_series([arb(0)], tcap) for _ in range(self.cap)]
        v = one
        for n in range(0, self.N_rad + 1, 2):
            row = self.csr[n]
            for k in range(len(row)):
                fp[k] = fp[k] + v * row[k]
            if n + 2 <= self.N_rad:
                n1 = n + 1
                n2 = n + 2
                num = (de_s * 2 + arb(n1 - 3)) * (de_s + arb(n1 - 2)) * (arb(n1) / arb(n2))
                den = (de_s * 2 + arb(n2 - 3)) * (de_s + arb(n2 - 1))
                require(is_pos(den[0]), "fk_scalar_eq_N denom")
                v = v * (num / den)
        return fp

    def _fk_scalar_sigma_N(self, ds_s, d2_s, tcap, cleared=False):
        """If cleared=True, returns (2*ds - 1) * f_k^{(N)} (no pole at ds = 1/2.)."""
        ctx.prec = self.prec
        ctx.cap = tcap
        one = arb_series([arb(1)], tcap)
        two_dm1 = ds_s * 2 - one
        require(is_pos(two_dm1[0]), "2*ds - 1 not > 0")
        d2_4 = d2_s * 4
        w0 = two_dm1
        w1 = (two_dm1 * (d2_s * 2)) / ds_s
        tmp = ds_s + d2_s * 2 - one
        w2 = (tmp * tmp) / (ds_s + one)
        fp = [arb_series([arb(0)], tcap) for _ in range(self.cap)]
        fm = [arb_series([arb(0)], tcap) for _ in range(self.cap)]
        def add_w(n, wn):
            row = self.csr[n]
            if n % 2 == 0:
                for k in range(len(row)):
                    c = wn * row[k]
                    fp[k] = fp[k] + c
                    fm[k] = fm[k] + c
            else:
                for k in range(len(row)):
                    c = wn * row[k]
                    fp[k] = fp[k] + c
                    fm[k] = fm[k] - c
        add_w(0, w0)
        add_w(1, w1)
        add_w(2, w2)
        Tp = (ds_s - one) * w0 + ds_s * w1
        wm2, wm1 = w1, w2
        for n in range(3, self.N_rad + 1):
            # A(D+n) = n (2D+n-3)(D+n-2)(D+n-1); (D+n-2) cancels in BOTH terms.
            den1 = ds_s * 2 + arb(n - 3)
            den2 = ds_s + arb(n - 1)
            require(is_pos(den1[0]) and is_pos(den2[0]), "fk_scalar_sigma_N denom")
            dm = ds_s + arb(n - 2)
            rat = (one - one / den1) * (one - (one * 2) / den2) * (arb(n - 1) / arb(n))
            term2 = ((dm * wm1 + Tp * 2) / den1) / den2 * (d2_4 * (arb(1) / arb(n)))
            wn = rat * wm2 + term2
            add_w(n, wn)
            Tp = Tp + dm * wm1
            wm2, wm1 = wm1, wn
        if cleared:
            return fp, fm
        inv = two_dm1.inv()
        return [x * inv for x in fp], [x * inv for x in fm]

    def _eval_Ck_scalar_jet(self, C_list, D_s, fk_s, tcap):
        """Evaluate sum_k fk_s[k] * sum C(t) D_s^i (D_s(D_s-3)/2)^j as arb_series(tcap)."""
        ctx.prec = self.prec
        ctx.cap = tcap
        one = arb_series([arb(1)], tcap)
        c2 = D_s * (D_s - arb(3)) * (arb(1) / 2)
        dp = [one]
        cp = [one]
        for _ in range(self.Lambda):
            dp.append(dp[-1] * D_s)
        for _ in range(self.nmax):
            cp.append(cp[-1] * c2)
        tot = arb_series([arb(0)], tcap)
        for k in range(self.cap):
            acc = arb_series([arb(0)], tcap)
            for idx, (i, j) in enumerate(self.mon_idx[k]):
                cs = arb_series([C_list[p][k][idx] for p in range(tcap)], tcap)
                acc = acc + cs * (dp[i] * cp[j])
            tot = tot + fk_s[k] * acc
        return tot

    def _eval_Ck_scalar_arb(self, C, D, fk):
        ctx.prec = self.prec
        c2 = D * (D - 3) / 2
        dp = [arb(1)]
        cp = [arb(1)]
        for _ in range(self.Lambda):
            dp.append(dp[-1] * D)
        for _ in range(self.nmax):
            cp.append(cp[-1] * c2)
        tot = arb(0)
        for k in range(self.cap):
            acc = arb(0)
            for (i, j), coef in zip(self.mon_idx[k], C[k]):
                acc += coef * dp[i] * cp[j]
            tot += fk[k] * acc
        return tot

    def _check_quad(self, q0, q1, q2, r_spec):
        kind = r_spec[0]
        if kind == "interval":
            r0 = arb_q(r_spec[1])
            r1 = arb_q(r_spec[2])
            require(r0 <= r1, "bad r interval")
            # Exact quadratic Bernstein (blossom) coefficients on [r0, r1]:
            # b0 = q(r0), b1 = q0 + q1*(r0+r1)/2 + q2*r0*r1, b2 = q(r1).
            # (1-y)^2 b0 + 2 y(1-y) b1 + y^2 b2 > 0 for all y in [0, 1]
            # iff b0 > 0, b2 > 0, and (b1 >= 0 or b0*b2 > b1^2).
            b0 = q0 + q1 * r0 + q2 * (r0 * r0)
            b1 = q0 + q1 * ((r0 + r1) / 2) + q2 * (r0 * r1)
            b2 = q0 + q1 * r1 + q2 * (r1 * r1)
            return is_pos(b0) and is_pos(b2) and ((b1 >= 0) or is_pos(b0 * b2 - b1 * b1))
        if kind == "ge":
            r0 = arb_q(r_spec[1])
            a = q0 + q1 * r0 + q2 * r0 * r0
            b = q1 + 2 * q2 * r0
            c = q2
            return is_pos(a) and is_pos(c) and ((b >= 0) or is_pos(4 * a * c - b * b))
        if kind == "le":
            r1 = arb_q(r_spec[1])
            a = q0 + q1 * r1 + q2 * r1 * r1
            b = -(q1 + 2 * q2 * r1)
            c = q2
            return is_pos(a) and is_pos(c) and ((b >= 0) or is_pos(4 * a * c - b * b))
        if kind == "psd":
            return is_pos(q0) and is_pos(q2) and is_pos(4 * q0 * q2 - q1 * q1)
        raise RuntimeError("unknown r_spec")

    def _id_from_legs(self, a1, a2, a4, a5, ls, le, lse):
        v = arb(0)
        for i, (m, n) in enumerate(self.basis_odd):
            if a1 is not None:
                v += a1[i] * ls[n][m]
            if a2 is not None:
                v += a2[i] * le[n][m]
            if a4 is not None:
                v += a4[i] * lse[n][m]
        if a5 is not None:
            for i, (m, n) in enumerate(self.basis_even):
                v += a5[i] * lse[n][m]
        return v

    # ---- Mixed box data (lazy, cached per tile) ----
    def _make_mixed_box(self, bk, a1, a2, a3, a4, a5, a5m, need_odd=False):
        ctx.prec = self.prec
        ds0, ds1, de0, de1 = bk
        is_pt = (ds0 == ds1 and de0 == de1)
        ds_m = arb_q((ds0 + ds1) / 2)
        de_m = arb_q((de0 + de1) / 2)
        hs = arb_q((ds1 - ds0) / 2)
        he = arb_q((de1 - de0) / 2)
        hb = (hs + he) / 2
        hdel = hs + he
        ds_B = arb_iv(ds0, ds1)
        de_B = arb_iv(de0, de1)
        db_m = (ds_m + de_m) / 2
        db_B = arb_iv((ds0 + de0) / 2, (ds1 + de1) / 2)
        dl_m = arb_q((ds0 - de1 + ds1 - de0) / 2)
        dl_B = arb_iv(ds0 - de1, ds1 - de0)
        require(is_neg(dl_B) or is_pos(dl_B), "delta must be nonzero")
        d2_m = dl_m * dl_m
        d2_B = dl_B * dl_B
        require(d2_B <= arb(5) / 4, "delta^2 > 5/4")
        d = {
            "bk": bk, "is_pt": is_pt, "ds_m": ds_m, "de_m": de_m,
            "hs": hs, "he": he, "hb": hb, "hdel": hdel,
            "ds_B": ds_B, "de_B": de_B, "db_m": db_m, "db_B": db_B,
            "dl_m": dl_m, "dl_B": dl_B, "d2_m": d2_m, "d2_B": d2_B,
            "d2_diff": d2_B - d2_m,
            "cs": 2 * dl_m * hs, "ce": -2 * dl_m * he,
            "P_even": {}, "P_odd": {}, "has_even": False, "has_odd": False,
        }
        if is_pt:
            d["ls_m"] = [self.leg_polys(ds_m)]
            d["le_m"] = [self.leg_polys(de_m)]
            d["lb_m"] = [self.leg_polys(db_m)]
        else:
            d["ls_m"] = self.leg_unit_jet(ds_m, 1)
            d["le_m"] = self.leg_unit_jet(de_m, 1)
            d["lb_m"] = self.leg_unit_jet(db_m, 1)
            d["ls_B"] = self.leg_unit_jet(ds_B, 2)
            d["le_B"] = self.leg_unit_jet(de_B, 2)
            d["lb_B"] = self.leg_unit_jet(db_B, 2)
        return d

    def _ensure_even(self, d, a1, a2, a4, a5):
        if d["has_even"]:
            return
        d["C1_0"] = self.build_Ck_eq(d["ls_m"][0], a1, None)
        d["C2_0"] = self.build_Ck_eq(d["le_m"][0], a2, None)
        d["C45_0"] = self.build_Ck_eq(d["lb_m"][0], a4, a5)
        if not d["is_pt"]:
            hs, he, hb = d["hs"], d["he"], d["hb"]
            d["C1_s"] = self._C_scale(self.build_Ck_eq(d["ls_m"][1], a1, None), hs)
            d["C1_ss"] = self._C_scale(self.build_Ck_eq(d["ls_B"][2], a1, None), hs * hs)
            d["C2_e"] = self._C_scale(self.build_Ck_eq(d["le_m"][1], a2, None), he)
            d["C2_ee"] = self._C_scale(self.build_Ck_eq(d["le_B"][2], a2, None), he * he)
            c45_1 = self.build_Ck_eq(d["lb_m"][1], a4, a5)
            d["C45_s"] = self._C_scale(c45_1, hs / 2)
            d["C45_e"] = self._C_scale(c45_1, he / 2)
            d["C45_bb"] = self._C_scale(self.build_Ck_eq(d["lb_B"][2], a4, a5), hb * hb)
        d["has_even"] = True

    def _ensure_odd(self, d, a3, a4, a5m):
        if d["has_odd"]:
            return
        z = arb(0)
        if d["is_pt"]:
            Gdd, Gmdd = self._casimir_pair_unit_jet(d["dl_m"], 0)
            Bm = self._B_unit_jet(d["dl_m"], 0)
            d["Cdd_0"] = self.build_Ck_from_unit(Gdd, self.B_eq, d["lb_m"], z, z, a3, None, 0)
            d["Cm_0"] = self.build_Ck_from_unit(Gmdd, Bm, d["ls_m"], z, z, a4, a5m, 0)
        else:
            hs, he, hb, hdel = d["hs"], d["he"], d["hb"], d["hdel"]
            bk = d["bk"]
            ls_m2 = self.leg_unit_jet(d["ds_m"], 2)
            lb_m2 = self.leg_unit_jet(d["db_m"], 2)
            ls_B3 = self.leg_unit_jet(d["ds_B"], 3)
            lb_B3 = self.leg_unit_jet(d["db_B"], 3)
            ck_m = ("m2", bk[0] - bk[3], bk[1] - bk[2])
            if ck_m not in self.cas_un_cache:
                gm_p = self._casimir_pair_unit_jet(d["dl_m"], 2)
                self.cas_un_cache[ck_m] = (gm_p[0], gm_p[1], self._B_unit_jet(d["dl_m"], 2))
            Gdd_m, Gm_m, Bm_m = self.cas_un_cache[ck_m]
            d["Cdd_0"] = self.build_Ck_from_unit(Gdd_m, self.B_eq, lb_m2, z, z, a3, None, 0)
            d["Cdd_s"] = self.build_Ck_from_unit(Gdd_m, self.B_eq, lb_m2, hs, hs / 2, a3, None, 1)
            d["Cdd_e"] = self.build_Ck_from_unit(Gdd_m, self.B_eq, lb_m2, -he, he / 2, a3, None, 1)
            d["Cdd_ss"] = self.build_Ck_from_unit(Gdd_m, self.B_eq, lb_m2, hs, hs / 2, a3, None, 2)
            d["Cdd_ee"] = self.build_Ck_from_unit(Gdd_m, self.B_eq, lb_m2, -he, he / 2, a3, None, 2)
            cpp = self.build_Ck_from_unit(Gdd_m, self.B_eq, lb_m2, hs - he, (hs + he) / 2, a3, None, 2)
            cpm = self.build_Ck_from_unit(Gdd_m, self.B_eq, lb_m2, hs + he, (hs - he) / 2, a3, None, 2)
            d["Cdd_se"] = self._C_half_diff(cpp, cpm)

            d["Cm_0"] = self.build_Ck_from_unit(Gm_m, Bm_m, ls_m2, z, z, a4, a5m, 0)
            d["Cm_s"] = self.build_Ck_from_unit(Gm_m, Bm_m, ls_m2, hs, hs, a4, a5m, 1)
            d["Cm_e"] = self.build_Ck_from_unit(Gm_m, Bm_m, ls_m2, -he, z, a4, a5m, 1)
            d["Cm_ss"] = self.build_Ck_from_unit(Gm_m, Bm_m, ls_m2, hs, hs, a4, a5m, 2)
            d["Cm_ee"] = self.build_Ck_from_unit(Gm_m, Bm_m, ls_m2, -he, z, a4, a5m, 2)
            mpp = self.build_Ck_from_unit(Gm_m, Bm_m, ls_m2, hs - he, hs, a4, a5m, 2)
            mpm = self.build_Ck_from_unit(Gm_m, Bm_m, ls_m2, hs + he, hs, a4, a5m, 2)
            d["Cm_se"] = self._C_half_diff(mpp, mpm)

            # 3rd-order bidegree integral remainder on B': sum_{p=0}^3 u_d^{3-p} u_g^p R_{3-p, p}.
            ck_b = ("b3", bk[0] - bk[3], bk[1] - bk[2])
            if ck_b not in self.cas_un_cache:
                gb_p = self._casimir_pair_unit_jet(d["dl_B"], 3)
                self.cas_un_cache[ck_b] = (gb_p[0], gb_p[1], self._B_unit_jet(d["dl_B"], 3))
            Gdd_B, Gm_B, Bm_B = self.cas_un_cache[ck_b]
            one = arb(1)
            d["Cdd_r3"] = [
                self._C_scale(
                    self.build_Ck_from_unit(Gdd_B, self.B_eq, [lb_B3[p]], hdel, z, a3, None, 3 - p),
                    one if p == 0 else (hb ** p))
                for p in range(4)
            ]
            d["Cm_r3"] = [
                self._C_scale(
                    self.build_Ck_from_unit(Gm_B, Bm_B, [ls_B3[p]], hdel, z, a4, a5m, 3 - p),
                    one if p == 0 else (hs ** p))
                for p in range(4)
            ]
        d["has_odd"] = True

    def _get_P_even(self, d, key, is_tail):
        if key not in d["P_even"]:
            fn = (lambda C: self.Ck_tail(C, key[1])) if is_tail else (lambda C: self.Ck_fixed_L(C, key[1]))
            if d["is_pt"]:
                d["P_even"][key] = (fn(d["C1_0"]), fn(d["C2_0"]), fn(d["C45_0"]))
            else:
                d["P_even"][key] = (
                    fn(d["C1_0"]), fn(d["C1_s"]), fn(d["C1_ss"]),
                    fn(d["C2_0"]), fn(d["C2_e"]), fn(d["C2_ee"]),
                    fn(d["C45_0"]), fn(d["C45_s"]), fn(d["C45_e"]), fn(d["C45_bb"]),
                )
        return d["P_even"][key]

    def _get_P_odd(self, d, key, is_tail):
        if key not in d["P_odd"]:
            fn = (lambda C: self.Ck_tail(C, key[1])) if is_tail else (lambda C: self.Ck_fixed_L(C, key[1]))
            if d["is_pt"]:
                d["P_odd"][key] = (fn(d["Cdd_0"]), fn(d["Cm_0"]))
            else:
                d["P_odd"][key] = (
                    fn(d["Cdd_0"]), fn(d["Cdd_s"]), fn(d["Cdd_e"]),
                    fn(d["Cdd_ss"]), fn(d["Cdd_ee"]), fn(d["Cdd_se"]),
                    tuple(fn(c) for c in d["Cdd_r3"]),
                    fn(d["Cm_0"]), fn(d["Cm_s"]), fn(d["Cm_e"]),
                    fn(d["Cm_ss"]), fn(d["Cm_ee"]), fn(d["Cm_se"]),
                    tuple(fn(c) for c in d["Cm_r3"]),
                )
        return d["P_odd"][key]

    def _check_even_bern(self, b1_0, b1_s, b1_ss, b2_0, b2_e, b2_ee,
                         bc_0, bc_s, bc_e, bc_bb, is_2d, is_pt):
        """Return 'ok', 'cex', 'split_b', or 'split_s'."""
        pos_fn = self.bern2_pos if is_2d else self.bern1_pos
        det_fn = self.bern2_det if is_2d else self.bern1_det
        m1m = b1_0[0, 0]
        m2m = b2_0[0, 0]
        mcm = bc_0[0, 0]
        if is_neg(m1m) or is_neg(m2m) or is_neg(4 * m1m * m2m - mcm * mcm):
            return "cex"
        if is_pt:
            if not (is_pos(m1m) and is_pos(m2m) and is_pos(4 * m1m * m2m - mcm * mcm)):
                return "cex"
            if pos_fn(b1_0, 16) != 1:
                return "split_s"
            bd = det_fn(b1_0, b2_0, bc_0)
            return "ok" if pos_fn(bd, 32) == 1 else "split_s"
        r1 = mat_u01(b1_ss)
        r2 = mat_u01(b2_ee)
        rc = mat_u01(bc_bb)
        b1_base = b1_0 + r1
        b2_base = b2_0 + r2
        bc_base = bc_0 + rc
        b1s = (b1_base - b1_s, b1_base + b1_s)
        b2s = (b2_base - b2_e, b2_base + b2_e)
        dy = b1_0.nrows() - 1
        dz = b1_0.ncols() - 1
        # Check origin (0, 0) for all 4 corners (zero s-width)
        for i1, s1 in ((0, -1), (1, 1)):
            v1 = b1s[i1][0, 0]
            if not is_pos(v1):
                return "split_b"
            for i2, s2 in ((0, -1), (1, 1)):
                v2 = b2s[i2][0, 0]
                vc = bc_base[0, 0] + s1 * bc_s[0, 0] + s2 * bc_e[0, 0]
                if not (is_pos(v2) and is_pos(4 * v1 * v2 - vc * vc)):
                    return "split_b"
        # Also check remaining corners: if failing while box-remainder dominates s-remainder, split_b.
        other_c = ((dy, 0), (0, dz), (dy, dz)) if is_2d else ((dy, 0),)
        for (cy, cz) in other_c:
            for i1, s1 in ((0, -1), (1, 1)):
                v1 = b1s[i1][cy, cz]
                for i2, s2 in ((0, -1), (1, 1)):
                    v2 = b2s[i2][cy, cz]
                    vc = bc_base[cy, cz] + s1 * bc_s[cy, cz] + s2 * bc_e[cy, cz]
                    if not (is_pos(v1) and is_pos(v2) and is_pos(4 * v1 * v2 - vc * vc)):
                        b_rad = ball_width(r1[cy, cz]) + ball_width(r2[cy, cz]) + ball_width(rc[cy, cz])
                        s_rad = ball_width(b1_0[cy, cz]) + ball_width(b2_0[cy, cz]) + ball_width(bc_0[cy, cz])
                        if b_rad >= s_rad:
                            return "split_b"
                        return "split_s"
        for i1 in (0, 1):
            if pos_fn(b1s[i1], 16) != 1:
                return "split_s"
        for i1, s1 in ((0, -1), (1, 1)):
            for i2, s2 in ((0, -1), (1, 1)):
                bc = bc_base + (bc_s if s1 == 1 else -bc_s) + (bc_e if s2 == 1 else -bc_e)
                bd = det_fn(b1s[i1], b2s[i2], bc)
                if pos_fn(bd, 32) != 1:
                    return "split_s"
        return "ok"

    def _odd_parts_bern(self, d, P_tup, sh, f0, g, is_2d, deg, order):
        """Return (B0, Bs, Be, Bss, Bee, Bse, Bsg, Beg, Br30, Br3r) for one odd channel."""
        P0, Ps, Pe, Pss, Pee, Pse, Pr3 = P_tup
        cs, ce, hs, he = d["cs"], d["ce"], d["hs"], d["he"]
        dd = d["d2_diff"]
        if is_2d:
            Sy, SzT = sh
            ff = [(f0[k][0] + dd * g[k], f0[k][1], f0[k][2]) for k in range(self.cap)]
            B0, B0g = self._asm_2d_both(P0, Sy, SzT, f0, g)
            Bsf, Bsg = self._asm_2d_both(Ps, Sy, SzT, f0, g)
            Bef, Beg = self._asm_2d_both(Pe, Sy, SzT, f0, g)
            af = lambda P, f: self._asm_2d_p(P, Sy, SzT, f)
        else:
            Sm = sh
            cap = self.cap
            Fm = arb_mat(cap, order + 1, [f0[k][j] for k in range(cap) for j in range(order + 1)])
            gm = arb_mat(cap, 1, g)
            B0, B0g = self._asm_1d_both(P0, Sm, Fm, gm, deg, order)
            Bsf, Bsg = self._asm_1d_both(Ps, Sm, Fm, gm, deg, order)
            Bef, Beg = self._asm_1d_both(Pe, Sm, Fm, gm, deg, order)
            ff = [f0[k] + arb_poly([dd * g[k]]) for k in range(cap)]
            af = lambda P, f: self._asm_1d_p(P, Sm, f, deg, order)
        Bs = Bsf + B0g * cs
        Be = Bef + B0g * ce
        Bss = af(Pss, ff) + Bsg * cs + B0g * (hs * hs)
        Bee = af(Pee, ff) + Beg * ce + B0g * (he * he)
        Bse = af(Pse, ff) + Bsg * ce + Beg * cs - B0g * (2 * hs * he)
        Br30 = af(Pr3[0], ff)
        Br3r = mat_pm1(af(Pr3[1], ff)) + mat_pm1(af(Pr3[2], ff)) + mat_pm1(af(Pr3[3], ff))
        return B0, Bs, Be, Bss, Bee, Bse, Bsg, Beg, Br30, Br3r

    def _check_odd_bern(self, d, B0, Bs, Be, Bss, Bee, Bse, Bsg, Beg, Br30, Br3r, is_2d):
        pos_fn = self.bern2_pos if is_2d else self.bern1_pos
        if is_neg(B0[0, 0]):
            return "cex"
        hd2 = d["hdel"] * d["hdel"]
        Brem = (mat_u01(Bss) + mat_u01(Bee) + mat_pm1(Bse)
                + (mat_pm1(Bsg) + mat_pm1(Beg)) * hd2 + mat_pm1(Br30) + Br3r)
        base = B0 + Brem
        dy = B0.nrows() - 1
        dz = B0.ncols() - 1
        for s1 in (-1, 1):
            for s2 in (-1, 1):
                if not is_pos(base[0, 0] + s1 * Bs[0, 0] + s2 * Be[0, 0]):
                    return "split_b"
        other_c = ((dy, 0), (0, dz), (dy, dz)) if is_2d else ((dy, 0),)
        for (cy, cz) in other_c:
            if is_neg(B0[cy, cz]):
                return "cex"
            for s1 in (-1, 1):
                for s2 in (-1, 1):
                    if not is_pos(base[cy, cz] + s1 * Bs[cy, cz] + s2 * Be[cy, cz]):
                        if ball_width(Brem[cy, cz]) + ball_width(Bs[0, 0]) + ball_width(Be[0, 0]) >= ball_width(B0[cy, cz]):
                            return "split_b"
                        return "split_s"
        for s1 in (-1, 1):
            t1 = base + (Bs if s1 == 1 else -Bs)
            for s2 in (-1, 1):
                if pos_fn(t1 + (Be if s2 == 1 else -Be), 24) != 1:
                    return "split_s"
        return "ok"

    def _scalar_block_jet(self, D0, D1, S_j, P_j, e0, e1, fk_j, order):
        """Directly compute [t^p] g_n(a) (n=0..nmax, p=0..order) for a SINGLE scalar block (L=0),
        including (4 r_*)^D and (1-a)^{e0 + e1*t}, where D(t) = D0 + D1*t, fk_j[k][p] = [t^p] f_k.
        Much faster than building the full C_k basis.
        """
        ctx.prec = self.prec
        ctx.cap = self.cap
        zser = self.zser
        half = arb(1) / 2
        q4 = arb(1) / 4
        # exp(D(t)*(log_4r + lrr) + e(t)*log_1ma) = exp(A0) * exp(t * A1)
        A0 = self.lrr * D0 + arb(D0 * self.log_4r)
        A1 = self.lrr * D1 + arb(D1 * self.log_4r)
        if not e0.is_zero():
            A0 = A0 + self.log_1ma * e0
        if not e1.is_zero():
            A1 = A1 + self.log_1ma * e1
        pref = [self.omr2_inv * A0.exp()]
        for p in range(1, order + 1):
            pref.append(pref[-1] * A1 * (arb(1) / p))
        fser = []
        for p in range(order + 1):
            acc = zser
            for k in range(self.cap):
                acc = acc + self.dr_pow[k] * fk_j[k][p]
            fser.append(acc)
        g0 = _j_mul_ss(pref, fser, order, zser)
        # c2(t) = D(t)*(D(t)-3)/2
        c2_j = [D0 * (D0 - 3) * half]
        if order >= 1:
            c2_j.append((2 * D0 - 3) * D1 * half)
        if order >= 2:
            c2_j.append(D1 * D1 * half)
        for _ in range(3, order + 1):
            c2_j.append(arb(0))
        R0_j = [self.one_pa2 * (-(S_j[p] * half + (3 * q4 if p == 0 else arb(0)))) for p in range(order + 1)]
        R2_j = [-(S_j[p] * half + (q4 if p == 0 else arb(0))) for p in range(order + 1)]
        S2_j = [arb_series([-(S_j[p] + (5 * q4 if p == 0 else arb(0))),
                            -(S_j[p] + (3 * q4 if p == 0 else arb(0)))], self.cap)
                for p in range(order + 1)]
        C0_j = [self.one_pa * (-P_j[p]) for p in range(order + 1)]
        gs = [g0]
        for n in range(self.nmax):
            inv_c = arb(1) / (4 * (n + 1) * (n + 1))
            gn = gs[n]
            gn1 = [s.derivative() for s in gn]
            gn2 = [s.derivative() for s in gn1]
            q1n = self.Q1 * (2 * n)
            p2n = self.P2 * (2 * n * (2 * n - 1))
            c_gn1 = [R0_j[p] + (q1n if p == 0 else zser) for p in range(order + 1)]
            c_gn0 = [S2_j[p] * (2 * n) + C0_j[p] + (p2n if p == 0 else zser) - c2_j[p] for p in range(order + 1)]
            t1 = _j_mul_ss(c_gn1, gn1, order, zser)
            t0 = _j_mul_ss(c_gn0, gn, order, zser)
            rhs = [self.P0 * gn2[p] + t1[p] + t0[p] for p in range(order + 1)]
            if n >= 1:
                gm = gs[n - 1]
                gm1 = [s.derivative() for s in gm]
                gm2 = [s.derivative() for s in gm1]
                q3n = 2 * (n - 1) * self.Q3
                c_gm1 = [R2_j[p] + (q3n if p == 0 else arb(0)) for p in range(order + 1)]
                for p in range(order + 1):
                    acc = rhs[p] + self.P2 * gm2[p]
                    for q in range(p + 1):
                        acc = acc + gm1[p - q] * c_gm1[q]
                    rhs[p] = acc
            gs.append([(-rhs[p]) * self.P0_inv * inv_c for p in range(order + 1)])
        return gs

    def _dot_block_leg_jet(self, gs, leg_u, h_leg, alpha_odd, alpha_even, target_p):
        """Return [t^{target_p}] of alpha . (leg(l0 + h_leg*t) * gs(t))."""
        ctx.prec = self.prec
        ctx.cap = self.cap
        z = arb(0)
        hl = [arb(1)]
        for _ in range(target_p):
            hl.append(hl[-1] * h_leg)
        # Compute prod[n] = [t^{target_p}] (leg * gs)[n]
        prod = []
        for n in range(self.nmax + 1):
            acc = self.zser
            for pl in range(target_p + 1):
                if hl[pl] == 0:
                    continue
                pg = target_p - pl
                sub = self.zser
                lp = leg_u[pl]
                for jn in range(n + 1):
                    sub = sub + lp[jn] * gs[n - jn][pg]
                acc = acc + sub * hl[pl]
            prod.append(acc)
        tot = z
        if alpha_odd is not None:
            for (m, n), al in zip(self.basis_odd, alpha_odd):
                tot += al * prod[n][m]
        if alpha_even is not None:
            for (m, n), al in zip(self.basis_even, alpha_even):
                tot += al * prod[n][m]
        return tot

    def _iso_dir_jet(self, ds0, ds1, de0, de1, a1, a2, a3, a4, a5, a5m, order, target_p,
                     ls_u, le_u, lb_u, add_tail=False, cleared=True):
        """Return [t^p] of (2*ds - 1)*(q0, q1, q2) (if cleared) along (ds0+ds1*t, de0+de1*t).
        If target_p is an int, returns (q0, q1, q2); if a tuple, returns {p: (q0, q1, q2)}.
        """
        ctx.prec = self.prec
        z = arb(0)
        q4 = arb(1) / 4
        tc = order + 1
        ctx.cap = tc
        de_s = arb_series([de0, de1] if tc > 1 else [de0], tc)
        ds_s = arb_series([ds0, ds1] if tc > 1 else [ds0], tc)
        dl0 = ds0 - de0
        dl1 = ds1 - de1
        d2_c = [dl0 * dl0]
        if order >= 1:
            d2_c.append(2 * dl0 * dl1)
        if order >= 2:
            d2_c.append(dl1 * dl1)
        for _ in range(3, order + 1):
            d2_c.append(z)
        d2_s = arb_series(d2_c, tc)
        fke_s = self._fk_scalar_eq_N(de_s, tc)
        if cleared:
            tdm = ds_s * 2 - arb(1)
            fke_s = [x * tdm for x in fke_s]
        fps_s, fms_s = self._fk_scalar_sigma_N(ds_s, d2_s, tc, cleared=cleared)
        fke = [[fke_s[k][p] for p in range(tc)] for k in range(self.cap)]
        fps = [[fps_s[k][p] for p in range(tc)] for k in range(self.cap)]
        fms = [[fms_s[k][p] for p in range(tc)] for k in range(self.cap)]
        if add_tail:
            require(order == 0 and target_p == 0, "tail only at order 0")
            tdm0 = 2 * ds0 - 1
            for k in range(self.cap):
                if cleared:
                    fke[k][0] += self.tails_eq[k] * tdm0
                    fps[k][0] += self.tails_strip[k]
                    fms[k][0] += self.tails_strip[k]
                else:
                    fke[k][0] += self.tails_eq[k]
                    ts = self.tails_strip[k] / tdm0
                    fps[k][0] += ts
                    fms[k][0] += ts
        zj = [z] * tc
        ge = self._scalar_block_jet(de0, de1, zj, zj, z, z, fke, order)
        Pd = [-c * q4 for c in d2_c]
        Pm = [c * q4 for c in d2_c]
        Sm = [dl0] + ([dl1] if order >= 1 else []) + [z] * max(0, order - 1)
        gdd = self._scalar_block_jet(ds0, ds1, zj, Pd, z, z, fms, order)
        gm = self._scalar_block_jet(ds0, ds1, Sm, Pm, -dl0, -dl1, fps, order)
        hb1 = (ds1 + de1) / 2
        if isinstance(target_p, tuple):
            out = {}
            for tp in target_p:
                q0 = (self._dot_block_leg_jet(ge, ls_u, ds1, a1, None, tp)
                      + self._dot_block_leg_jet(gdd, lb_u, hb1, a3, None, tp)
                      + self._dot_block_leg_jet(gm, ls_u, ds1, a4, a5m, tp))
                q1 = self._dot_block_leg_jet(ge, lb_u, hb1, a4, a5, tp)
                q2 = self._dot_block_leg_jet(ge, le_u, de1, a2, None, tp)
                out[tp] = (q0, q1, q2)
            return out
        q0 = (self._dot_block_leg_jet(ge, ls_u, ds1, a1, None, target_p)
              + self._dot_block_leg_jet(gdd, lb_u, hb1, a3, None, target_p)
              + self._dot_block_leg_jet(gm, ls_u, ds1, a4, a5m, target_p))
        q1 = self._dot_block_leg_jet(ge, lb_u, hb1, a4, a5, target_p)
        q2 = self._dot_block_leg_jet(ge, le_u, de1, a2, None, target_p)
        return q0, q1, q2

    def _certify_id_iso(self, root_bk, get_box, a1, a2, a3, a4, a5, a5m, r_spec,
                        p_mode=None, p_bound=None, max_boxes=1000):
        """Certify id > 0 and q(r) > 0 via 3rd-order Taylor (4th-order remainder) scalar-block jets + 4 corners."""
        z = arb(0)
        q4 = arb(1) / 4
        pb = arb_q(p_bound) if p_bound is not None else None
        stack = [root_bk]
        splits = 0
        leaves = 0
        while stack:
            bk = stack.pop()
            ds0, ds1, de0, de1 = bk
            is_pt = (ds0 == ds1 and de0 == de1)
            ds_m = arb_q((ds0 + ds1) / 2)
            de_m = arb_q((de0 + de1) / 2)
            db_m = (ds_m + de_m) / 2
            ds_B = arb_iv(ds0, ds1)
            de_B = arb_iv(de0, de1)
            require(is_pos(ds_B - arb(1) / 2) and (ds_B <= arb(1)), "ds out of (1/2, 1]")
            require(de_B >= arb(1), "de < 1")
            if is_pt:
                ls_m = [self.leg_polys(ds_m)]
                le_m = [self.leg_polys(de_m)]
                lb_m = [self.leg_polys(db_m)]
                id0 = self._id_from_legs(a1, a2, a4, a5, ls_m[0], le_m[0], lb_m[0])
                q0, q1, q2 = self._iso_dir_jet(ds_m, z, de_m, z, a1, a2, a3, a4, a5, a5m,
                                               0, 0, ls_m, le_m, lb_m, add_tail=True, cleared=(p_mode is None))
                corners = [(id0, q0, q1, q2)]
            else:
                hs = arb_q((ds1 - ds0) / 2)
                he = arb_q((de1 - de0) / 2)
                hb = (hs + he) / 2
                db_B = arb_iv((ds0 + de0) / 2, (ds1 + de1) / 2)
                dl_B = arb_iv(ds0 - de1, ds1 - de0)
                ls_m = self.leg_unit_jet(ds_m, 1)
                le_m = self.leg_unit_jet(de_m, 1)
                lb_m = self.leg_unit_jet(db_m, 1)
                ls_B = self.leg_unit_jet(ds_B, 2)
                le_B = self.leg_unit_jet(de_B, 2)
                lb_B = self.leg_unit_jet(db_B, 2)
                id0 = self._id_from_legs(a1, a2, a4, a5, ls_m[0], le_m[0], lb_m[0])
                if p_mode is None and is_neg(id0):
                    return False, leaves, ("id_cex", bk, str(id0))
                ids = (self._id_from_legs(a1, None, None, None, ls_m[1], None, None) * hs
                       + self._id_from_legs(None, None, a4, a5, None, None, lb_m[1]) * (hs / 2))
                ide = (self._id_from_legs(None, a2, None, None, None, le_m[1], None) * he
                       + self._id_from_legs(None, None, a4, a5, None, None, lb_m[1]) * (he / 2))
                id_rem = ((self._id_from_legs(a1, None, None, None, ls_B[2], None, None) * (hs * hs)).union(z)
                          + (self._id_from_legs(None, a2, None, None, None, le_B[2], None) * (he * he)).union(z)
                          + (self._id_from_legs(None, None, a4, a5, None, None, lb_B[2]) * (hb * hb)).union(z))
                idb = id0 + id_rem
                if p_mode is None and not all(is_pos(idb + s1 * ids + s2 * ide) for s1 in (-1, 1) for s2 in (-1, 1)):
                    if splits >= max_boxes:
                        return False, leaves, ("id_limit", bk, str(id0))
                    b1, b2 = split_box_2d(bk)
                    stack.append(b1); stack.append(b2); splits += 1
                    continue
                clr = (p_mode is None)
                # 3rd-order Taylor at midpoint (4-direction polarization) + 4th-order
                # integral remainder over B with direction in [-hs, hs] x [-he, he].
                ls_m3 = self.leg_unit_jet(ds_m, 3)
                le_m3 = self.leg_unit_jet(de_m, 3)
                lb_m3 = self.leg_unit_jet(db_m, 3)
                ls_B4 = self.leg_unit_jet(ds_B, 4)
                le_B4 = self.leg_unit_jet(de_B, 4)
                lb_B4 = self.leg_unit_jet(db_B, 4)
                js = self._iso_dir_jet(ds_m, hs, de_m, z, a1, a2, a3, a4, a5, a5m, 3, (0, 1, 2, 3), ls_m3, le_m3, lb_m3, cleared=clr)
                je = self._iso_dir_jet(ds_m, z, de_m, he, a1, a2, a3, a4, a5, a5m, 3, (1, 2, 3), ls_m3, le_m3, lb_m3, cleared=clr)
                jpp = self._iso_dir_jet(ds_m, hs, de_m, he, a1, a2, a3, a4, a5, a5m, 3, (2, 3), ls_m3, le_m3, lb_m3, cleared=clr)
                jpm = self._iso_dir_jet(ds_m, hs, de_m, -he, a1, a2, a3, a4, a5, a5m, 3, (2, 3), ls_m3, le_m3, lb_m3, cleared=clr)
                qr4 = self._iso_dir_jet(ds_B, (-hs).union(hs), de_B, (-he).union(he), a1, a2, a3, a4, a5, a5m, 4, 4, ls_B4, le_B4, lb_B4, cleared=clr)
                qm, qs, qe = js[0], js[1], je[1]
                qss, qee, qpp, qpm = js[2], je[2], jpp[2], jpm[2]
                q30, q03, qpp3, qpm3 = js[3], je[3], jpp[3], jpm[3]
                # Tail contribution on B (linear in fk).
                tdm_B = 2 * ds_B - 1
                if clr:
                    te = [[t * tdm_B] for t in self.tails_eq]
                    ts = [[t] for t in self.tails_strip]
                else:
                    inv_s = arb(1) / tdm_B
                    te = [[t] for t in self.tails_eq]
                    ts = [[t * inv_s] for t in self.tails_strip]
                d2_B = dl_B * dl_B
                get_ = self._scalar_block_jet(de_B, z, [z], [z], z, z, te, 0)
                gdt_ = self._scalar_block_jet(ds_B, z, [z], [-d2_B * q4], z, z, ts, 0)
                gmt_ = self._scalar_block_jet(ds_B, z, [dl_B], [d2_B * q4], -dl_B, z, ts, 0)
                qt = (
                    self._dot_block_leg_jet(get_, ls_B, z, a1, None, 0)
                    + self._dot_block_leg_jet(gdt_, lb_B, z, a3, None, 0)
                    + self._dot_block_leg_jet(gmt_, ls_B, z, a4, a5m, 0),
                    self._dot_block_leg_jet(get_, lb_B, z, a4, a5, 0),
                    self._dot_block_leg_jet(get_, le_B, z, a2, None, 0),
                )
                def _pol_rem(c20, c02, cpp2, cpm2, c30, c03, cpp3, cpm3, r4v):
                    c11 = (cpp2 - cpm2) / 2
                    c12 = (cpp3 + cpm3) / 2 - c30
                    c21 = (cpp3 - cpm3) / 2 - c03
                    return (c20.union(z) + c02.union(z) + c11.union(-c11)
                            + c30.union(-c30) + c03.union(-c03)
                            + c12.union(-c12) + c21.union(-c21) + r4v)
                qb = [
                    qm[j] + qt[j] + _pol_rem(qss[j], qee[j], qpp[j], qpm[j],
                                             q30[j], q03[j], qpp3[j], qpm3[j], qr4[j])
                    for j in range(3)
                ]
                # For r_spec == 'interval' and p_mode is None, evaluate blossom
                # before taking .union(0) so q0 + q1*r + q2*r^2 cancels in each jet.
                if p_mode is None and r_spec[0] == "interval":
                    r0 = arb_q(r_spec[1]); r1 = arb_q(r_spec[2])
                    require(r0 <= r1, "bad r interval")
                    rm_ = (r0 + r1) / 2; r00 = r0 * r0; r01 = r0 * r1; r11 = r1 * r1
                    def bl(q):
                        return (q[0] + q[1]*r0 + q[2]*r00,
                                q[0] + q[1]*rm_ + q[2]*r01,
                                q[0] + q[1]*r1 + q[2]*r11)
                    bm = bl(qm); bs = bl(qs); be = bl(qe); bt = bl(qt)
                    bm0, bm1, bm2 = bm[0] + bt[0], bm[1] + bt[1], bm[2] + bt[2]
                    if is_neg(bm0) or is_neg(bm2) or (is_neg(bm1) and is_neg(bm0 * bm2 - bm1 * bm1)):
                        return False, leaves, ("iso_cex", bk)
                    bss = bl(qss); bee = bl(qee); bpp = bl(qpp); bpm = bl(qpm)
                    b30 = bl(q30); b03 = bl(q03); bpp3 = bl(qpp3); bpm3 = bl(qpm3)
                    br4 = bl(qr4)
                    bb = [
                        bm[j] + bt[j] + _pol_rem(bss[j], bee[j], bpp[j], bpm[j],
                                                 b30[j], b03[j], bpp3[j], bpm3[j], br4[j])
                        for j in range(3)
                    ]
                    ok_bl = True
                    for s1 in (-1, 1):
                        for s2 in (-1, 1):
                            b0 = bb[0] + s1*bs[0] + s2*be[0]
                            b1 = bb[1] + s1*bs[1] + s2*be[1]
                            b2 = bb[2] + s1*bs[2] + s2*be[2]
                            if not (is_pos(b0) and is_pos(b2) and ((b1 >= 0) or is_pos(b0*b2 - b1*b1))):
                                ok_bl = False
                                break
                        if not ok_bl:
                            break
                    if ok_bl:
                        leaves += 1
                        continue
                corners = [
                    (idb + s1 * ids + s2 * ide,
                     qb[0] + s1 * qs[0] + s2 * qe[0],
                     qb[1] + s1 * qs[1] + s2 * qe[1],
                     qb[2] + s1 * qs[2] + s2 * qe[2])
                    for s1 in (-1, 1) for s2 in (-1, 1)
                ]
            ok = True
            for (iv, q0, q1, q2) in corners:
                if p_mode is None:
                    if not (is_pos(iv) and self._check_quad(q0, q1, q2, r_spec)):
                        ok = False
                        break
                elif p_mode == "upper":
                    if not (self._check_quad(iv + pb * q0, pb * q1, pb * q2, r_spec)
                            and self._check_quad(q0, q1, q2, r_spec)):
                        ok = False
                        break
                elif p_mode == "lower":
                    if not (self._check_quad(iv + pb * q0, pb * q1, pb * q2, r_spec)
                            and self._check_quad(-q0, -q1, -q2, r_spec)):
                        ok = False
                        break
                else:
                    raise RuntimeError("unknown p_mode")
            if ok:
                leaves += 1
                continue
            if is_pt or (p_mode is None and is_neg(id0)):
                return False, leaves, ("id_iso_cex", bk, str(id0))
            if splits >= max_boxes:
                return False, leaves, ("id_iso_limit", bk, str(id0))
            b1, b2 = split_box_2d(bk)
            stack.append(b1)
            stack.append(b2)
            splits += 1
        require(leaves == splits + 1, "id_iso tree invariant")
        return True, leaves, None

    def certify_mixed_tile(self, alpha_q, ds_lo, ds_hi, de_lo, de_hi, r_spec,
                           L_star=16, spin2_gap=None, order=2, max_boxes=1500,
                           max_depth_s=24, max_depth_b=14, p_mode=None, p_bound=None):
        ctx.prec = self.prec
        no, ne = self.no, self.ne
        require(len(alpha_q) == 4 * no + ne, "bad alpha len")
        require(L_star >= 4 and L_star % 2 == 0, "bad L_star")
        al = [arb_q(x) for x in alpha_q]
        a1, a2, a3, a4, a5 = al[:no], al[no:2*no], al[2*no:3*no], al[3*no:4*no], al[4*no:]
        a5m = [-x for x in a5]
        root_bk = (Fraction(ds_lo), Fraction(ds_hi), Fraction(de_lo), Fraction(de_hi))
        require(root_bk[0] <= root_bk[1] and root_bk[2] <= root_bk[3], "inverted mixed box")
        require(root_bk[0] > Fraction(1, 2) and root_bk[1] < Fraction(1), "ds not in (1/2, 1)")
        require(root_bk[2] >= Fraction(1), "de < 1")
        require(max((root_bk[0] - root_bk[3]) ** 2, (root_bk[1] - root_bk[2]) ** 2) <= Fraction(5, 4), "delta^2 > 5/4")
        box_cache = {}
        def get_box(bk):
            if bk not in box_cache:
                box_cache[bk] = self._make_mixed_box(bk, a1, a2, a3, a4, a5, a5m)
            return box_cache[bk]
        stats = {}

        # 1. Identity + isolated (sigma, eps)
        ok, lv, info = self._certify_id_iso(root_bk, get_box, a1, a2, a3, a4, a5, a5m,
                                            r_spec, p_mode, p_bound, max_boxes)
        if not ok:
            return False, {"fail": "id_iso", "info": info, "leaves": lv}
        stats["iso"] = lv

        # 2. Z2-even fixed spins
        def run_even_1d(L, s_lo, s_hi):
            deg = self.Lambda + order
            stack = [(Fraction(s_lo), Fraction(s_hi), root_bk, 0, 0)]
            splits = 0
            leaves = 0
            while stack:
                a, b, bk, ds_, db_ = stack.pop()
                d = get_box(bk)
                self._ensure_even(d, a1, a2, a4, a5)
                Pt = self._get_P_even(d, ("L", L), False)
                if a == b:
                    fk = self.fk_eq_1d(a, a, L, 1)
                    Sm = shift_mat(self.Lambda, arb_q(a), arb(0))
                    dg = self.Lambda
                else:
                    fk = self.fk_eq_1d(a, b, L, order)
                    if fk is None:
                        if splits >= max_boxes or ds_ >= max_depth_s:
                            return False, leaves, ("denom", a, b, bk)
                        m = (a + b) / 2
                        stack.append((a, m, bk, ds_ + 1, db_))
                        stack.append((m, b, bk, ds_ + 1, db_))
                        splits += 1
                        continue
                    Sm = shift_mat(self.Lambda, arb_q(a), arb_q(b - a))
                    dg = deg
                ord_u = 0 if a == b else order
                af = lambda P: self._asm_1d_p(P, Sm, fk, dg, ord_u)
                if d["is_pt"]:
                    st = self._check_even_bern(af(Pt[0]), None, None, af(Pt[1]), None, None,
                                               af(Pt[2]), None, None, None, False, True)
                else:
                    st = self._check_even_bern(
                        af(Pt[0]), af(Pt[1]), af(Pt[2]),
                        af(Pt[3]), af(Pt[4]), af(Pt[5]),
                        af(Pt[6]), af(Pt[7]), af(Pt[8]), af(Pt[9]), False, False)
                if st == "ok":
                    leaves += 1
                    continue
                if st == "cex":
                    return False, leaves, ("cex", a, b, bk)
                if splits >= max_boxes:
                    return False, leaves, ("limit", a, b, bk)
                if st == "split_b" or a == b:
                    if d["is_pt"] or db_ >= max_depth_b:
                        return False, leaves, ("depth_b", a, b, bk)
                    b1, b2 = split_box_2d(bk)
                    stack.append((a, b, b1, ds_, db_ + 1))
                    stack.append((a, b, b2, ds_, db_ + 1))
                else:
                    if ds_ >= max_depth_s:
                        return False, leaves, ("depth_s", a, b, bk)
                    m = (a + b) / 2
                    stack.append((a, m, bk, ds_ + 1, db_))
                    stack.append((m, b, bk, ds_ + 1, db_))
                splits += 1
            require(leaves == splits + 1, "even_1d tree invariant")
            return True, leaves, None

        even_secs = [("e0", 0, Fraction(0), Fraction(1, 3))]
        if spin2_gap is not None:
            g2 = Fraction(spin2_gap)
            require(g2 > 3, "bad spin2_gap")
            even_secs.append(("eT", 2, Fraction(1), Fraction(1)))
            even_secs.append(("e2", 2, Fraction(0), Fraction(1) / (g2 - 2)))
        else:
            even_secs.append(("e2", 2, Fraction(0), Fraction(1)))
        for L in range(4, L_star, 2):
            even_secs.append((f"e{L}", L, Fraction(0), Fraction(1)))
        for name, L, slo, shi in even_secs:
            ok, lv, info = run_even_1d(L, slo, shi)
            if not ok:
                return False, {"fail": name, "info": info, "leaves": lv}
            stats[name] = lv

        # 3. Z2-even 2D spin tail L >= L_star
        stack = [(Fraction(0), Fraction(1), Fraction(0), Fraction(1), 0, root_bk, 0, 0)]
        splits = 0
        leaves = 0
        while stack:
            s0, s1, x0, x1, ax, bk, ds_, db_ = stack.pop()
            fk = self.fk_eq_2d(s0, s1, x0, x1, L_star)
            if fk is None:
                if splits >= max_boxes or ds_ >= 2 * max_depth_s:
                    return False, {"fail": "e_tail", "info": ("denom", s0, s1, x0, x1, bk), "leaves": leaves}
                sm = (s0 + s1) / 2
                stack.append((s0, sm, x0, x1, 1, bk, ds_ + 1, db_))
                stack.append((sm, s1, x0, x1, 1, bk, ds_ + 1, db_))
                splits += 1
                continue
            d = get_box(bk)
            self._ensure_even(d, a1, a2, a4, a5)
            Pt = self._get_P_even(d, ("T", L_star), True)
            Sy = shift_mat(self.Lambda, arb_q(s0), arb_q(s1 - s0))
            SzT = shift_mat(self.Lambda, arb_q(x0), arb_q(x1 - x0)).transpose()
            af = lambda P: self._asm_2d_p(P, Sy, SzT, fk)
            if d["is_pt"]:
                st = self._check_even_bern(af(Pt[0]), None, None, af(Pt[1]), None, None,
                                           af(Pt[2]), None, None, None, True, True)
            else:
                st = self._check_even_bern(
                    af(Pt[0]), af(Pt[1]), af(Pt[2]),
                    af(Pt[3]), af(Pt[4]), af(Pt[5]),
                    af(Pt[6]), af(Pt[7]), af(Pt[8]), af(Pt[9]), True, False)
            if st == "ok":
                leaves += 1
                continue
            if st == "cex":
                return False, {"fail": "e_tail", "info": ("cex", s0, s1, x0, x1, bk), "leaves": leaves}
            if splits >= max_boxes:
                return False, {"fail": "e_tail", "info": ("limit", s0, s1, x0, x1, bk), "leaves": leaves}
            if st == "split_b":
                if d["is_pt"] or db_ >= max_depth_b:
                    return False, {"fail": "e_tail", "info": ("depth_b", s0, s1, x0, x1, bk), "leaves": leaves}
                b1, b2 = split_box_2d(bk)
                stack.append((s0, s1, x0, x1, ax, b1, ds_, db_ + 1))
                stack.append((s0, s1, x0, x1, ax, b2, ds_, db_ + 1))
            else:
                if ds_ >= 2 * max_depth_s:
                    return False, {"fail": "e_tail", "info": ("depth_s", s0, s1, x0, x1, bk), "leaves": leaves}
                if ax == 0:
                    sm = (s0 + s1) / 2
                    stack.append((s0, sm, x0, x1, 1, bk, ds_ + 1, db_))
                    stack.append((sm, s1, x0, x1, 1, bk, ds_ + 1, db_))
                else:
                    xm = (x0 + x1) / 2
                    stack.append((s0, s1, x0, xm, 0, bk, ds_ + 1, db_))
                    stack.append((s0, s1, xm, x1, 0, bk, ds_ + 1, db_))
            splits += 1
        require(leaves == splits + 1, "e_tail tree invariant")
        stats["e_tail"] = leaves

        # 4. Z2-odd fixed spins
        def run_odd_1d(L, s_lo, s_hi, clear_tau1):
            deg = self.Lambda + order
            sgn = 1 if L % 2 == 0 else -1
            stack = [(Fraction(s_lo), Fraction(s_hi), root_bk, 0, 0)]
            splits = 0
            leaves = 0
            while stack:
                a, b, bk, ds_, db_ = stack.pop()
                d = get_box(bk)
                ukey = (L, a, b, bk[0] - bk[3], bk[1] - bk[2], clear_tau1, order)
                if ukey in self.fk_un_1d_cache:
                    res = self.fk_un_1d_cache[ukey]
                else:
                    res = self.fk_un_1d(a, b, L, d["d2_m"], d["d2_B"], d["is_pt"], clear_tau1, order)
                    self.fk_un_1d_cache[ukey] = res
                if res is None:
                    if splits >= max_boxes or ds_ >= max_depth_s:
                        return False, leaves, ("denom", a, b, bk)
                    m = (a + b) / 2
                    stack.append((a, m, bk, ds_ + 1, db_))
                    stack.append((m, b, bk, ds_ + 1, db_))
                    splits += 1
                    continue
                fp0, fm0, gp, gm = res
                self._ensure_odd(d, a3, a4, a5m)
                Pt = self._get_P_odd(d, ("L", L), False)
                Sm = shift_mat(self.Lambda, arb_q(a), arb_q(b - a))
                if d["is_pt"]:
                    bdd = self._asm_1d_p(Pt[0], Sm, fm0, deg, order)
                    bm = self._asm_1d_p(Pt[1], Sm, fp0, deg, order)
                    bt = bm + (bdd if sgn == 1 else -bdd)
                    if is_neg(bt[0, 0]) or not is_pos(bt[0, 0]):
                        st = "cex"
                    else:
                        st = "ok" if self.bern1_pos(bt, 24) == 1 else "split_s"
                else:
                    pdd = self._odd_parts_bern(d, Pt[:7], Sm, fm0, gm, False, deg, order)
                    pm = self._odd_parts_bern(d, Pt[7:], Sm, fp0, gp, False, deg, order)
                    comb = tuple(pm[i] + (pdd[i] if sgn == 1 else -pdd[i]) for i in range(10))
                    st = self._check_odd_bern(d, *comb, False)
                if st == "ok":
                    leaves += 1
                    continue
                if st == "cex":
                    return False, leaves, ("cex", a, b, bk)
                if splits >= max_boxes:
                    return False, leaves, ("limit", a, b, bk)
                if st == "split_b":
                    if d["is_pt"] or db_ >= max_depth_b:
                        return False, leaves, ("depth_b", a, b, bk)
                    b1, b2 = split_box_2d(bk)
                    stack.append((a, b, b1, ds_, db_ + 1))
                    stack.append((a, b, b2, ds_, db_ + 1))
                else:
                    if ds_ >= max_depth_s:
                        return False, leaves, ("depth_s", a, b, bk)
                    m = (a + b) / 2
                    stack.append((a, m, bk, ds_ + 1, db_))
                    stack.append((m, b, bk, ds_ + 1, db_))
                splits += 1
            require(leaves == splits + 1, "odd_1d tree invariant")
            return True, leaves, None

        ok, lv, info = run_odd_1d(0, Fraction(0), Fraction(1, 3), False)
        if not ok:
            return False, {"fail": "o0", "info": info, "leaves": lv}
        stats["o0"] = lv
        for L in range(1, L_star):
            ok, lv, info = run_odd_1d(L, Fraction(0), Fraction(1), True)
            if not ok:
                return False, {"fail": f"o{L}", "info": info, "leaves": lv}
            stats[f"o{L}"] = lv

        # 5. Z2-odd 2D spin tail L >= L_star (both parities)
        stack = [(Fraction(0), Fraction(1), Fraction(0), Fraction(1), 0, root_bk, 0, 0, True, True)]
        splits = 0
        leaves = 0
        while stack:
            s0, s1, x0, x1, ax, bk, ds_, db_, np_, nm_ = stack.pop()
            d = get_box(bk)
            ukey = (L_star, s0, s1, x0, x1, bk[0] - bk[3], bk[1] - bk[2])
            if ukey in self.fk_un_2d_cache:
                res = self.fk_un_2d_cache[ukey]
            else:
                res = self.fk_un_2d(s0, s1, x0, x1, L_star, d["d2_m"], d["d2_B"], d["is_pt"])
                self.fk_un_2d_cache[ukey] = res
            if res is None:
                if splits >= max_boxes or ds_ >= 2 * max_depth_s:
                    return False, {"fail": "o_tail", "info": ("denom", s0, s1, x0, x1, bk), "leaves": leaves}
                sm = (s0 + s1) / 2
                stack.append((s0, sm, x0, x1, 1, bk, ds_ + 1, db_, np_, nm_))
                stack.append((sm, s1, x0, x1, 1, bk, ds_ + 1, db_, np_, nm_))
                splits += 1
                continue
            fp0, fm0, gp, gm = res
            self._ensure_odd(d, a3, a4, a5m)
            Pt = self._get_P_odd(d, ("T", L_star), True)
            Sy = shift_mat(self.Lambda, arb_q(s0), arb_q(s1 - s0))
            SzT = shift_mat(self.Lambda, arb_q(x0), arb_q(x1 - x0)).transpose()
            want_b = False
            if d["is_pt"]:
                bdd = self._asm_2d_p(Pt[0], Sy, SzT, fm0)
                bm = self._asm_2d_p(Pt[1], Sy, SzT, fp0)
                for par in (1, -1):
                    if (par == 1 and not np_) or (par == -1 and not nm_):
                        continue
                    bt = bm + (bdd if par == 1 else -bdd)
                    if not is_pos(bt[0, 0]):
                        return False, {"fail": "o_tail", "info": ("cex", par, s0, s1, x0, x1, bk), "leaves": leaves}
                    if self.bern2_pos(bt, 24) == 1:
                        if par == 1:
                            np_ = False
                        else:
                            nm_ = False
            else:
                pdd = self._odd_parts_bern(d, Pt[:7], (Sy, SzT), fm0, gm, True, 0, 1)
                pm = self._odd_parts_bern(d, Pt[7:], (Sy, SzT), fp0, gp, True, 0, 1)
                for par in (1, -1):
                    if (par == 1 and not np_) or (par == -1 and not nm_):
                        continue
                    comb = tuple(pm[i] + (pdd[i] if par == 1 else -pdd[i]) for i in range(10))
                    st = self._check_odd_bern(d, *comb, True)
                    if st == "ok":
                        if par == 1:
                            np_ = False
                        else:
                            nm_ = False
                    elif st == "cex":
                        return False, {"fail": "o_tail", "info": ("cex", par, s0, s1, x0, x1, bk), "leaves": leaves}
                    elif st == "split_b":
                        want_b = True
            if not np_ and not nm_:
                leaves += 1
                continue
            if splits >= max_boxes:
                return False, {"fail": "o_tail", "info": ("limit", s0, s1, x0, x1, bk, np_, nm_), "leaves": leaves}
            if want_b:
                if d["is_pt"] or db_ >= max_depth_b:
                    return False, {"fail": "o_tail", "info": ("depth_b", s0, s1, x0, x1, bk, np_, nm_), "leaves": leaves}
                b1, b2 = split_box_2d(bk)
                stack.append((s0, s1, x0, x1, ax, b1, ds_, db_ + 1, np_, nm_))
                stack.append((s0, s1, x0, x1, ax, b2, ds_, db_ + 1, np_, nm_))
            else:
                if ds_ >= 2 * max_depth_s:
                    return False, {"fail": "o_tail", "info": ("depth_s", s0, s1, x0, x1, bk, np_, nm_), "leaves": leaves}
                if ax == 0:
                    sm = (s0 + s1) / 2
                    stack.append((s0, sm, x0, x1, 1, bk, ds_ + 1, db_, np_, nm_))
                    stack.append((sm, s1, x0, x1, 1, bk, ds_ + 1, db_, np_, nm_))
                else:
                    xm = (x0 + x1) / 2
                    stack.append((s0, s1, x0, xm, 0, bk, ds_ + 1, db_, np_, nm_))
                    stack.append((s0, s1, xm, x1, 0, bk, ds_ + 1, db_, np_, nm_))
            splits += 1
        require(leaves == splits + 1, "o_tail tree invariant")
        stats["o_tail"] = leaves
        stats["n_boxes"] = len(box_cache)
        return True, stats

    # ---- Single-correlator mode (<ssss> and <eeee>) ----
    def certify_single_tile(self, alpha_q, ds_lo, ds_hi, mode="exclude",
                            de_lo=None, de_hi=None, p_bound=None, same_ext=False,
                            L_star=16, spin2_gap=None, scalar_gap=Fraction(3),
                            order=2, max_boxes=1500, max_depth_s=24, max_depth_b=14):
        """Certify a single-correlator <phi phi phi phi> functional (Delta_phi in [ds_lo, ds_hi]).
        mode:
          'exclude': id > 0, and if de_lo is not None, V_eps(D) > 0 for D in [de_lo, de_hi]
                     (supports de_lo >= 1/2, using cleared (2D-1)V on [1/2, 1] and s=1/D on [1, inf)).
          'upper':   proves lambda^2 < p_bound (id + M*V_eps > 0 and V_eps > 0).
          'lower':   proves lambda^2 > p_bound (id + M*V_eps > 0 and -V_eps > 0).
        If same_ext=True (<eeee>), Delta_eps = Delta_phi on [ds_lo, ds_hi] (requires ds_lo >= 1).
        """
        ctx.prec = self.prec
        require(len(alpha_q) == self.no, "bad single alpha len")
        require(L_star >= 4 and L_star % 2 == 0, "bad L_star")
        al = [arb_q(x) for x in alpha_q]
        z = arb(0)
        root_s = (Fraction(ds_lo), Fraction(ds_hi))
        require(root_s[0] <= root_s[1] and root_s[0] >= Fraction(1, 2), "invalid single ds")
        require(Fraction(scalar_gap) >= Fraction(1), "scalar_gap < 1")
        s_cache = {}
        def get_s(sk):
            if sk not in s_cache:
                s0, s1 = sk
                is_pt = (s0 == s1)
                sm = arb_q((s0 + s1) / 2)
                hs = arb_q((s1 - s0) / 2)
                sB = arb_iv(s0, s1)
                if is_pt:
                    lm = [self.leg_polys(sm)]
                    s_cache[sk] = {"is_pt": True, "sm": sm, "hs": hs, "sB": sB, "lm": lm,
                                   "C0": self.build_Ck_eq(lm[0], al, None), "P": {}}
                else:
                    lm = self.leg_unit_jet(sm, 1)
                    lB = self.leg_unit_jet(sB, 2)
                    s_cache[sk] = {
                        "is_pt": False, "sm": sm, "hs": hs, "sB": sB, "lm": lm, "lB": lB,
                        "C0": self.build_Ck_eq(lm[0], al, None),
                        "Cs": self._C_scale(self.build_Ck_eq(lm[1], al, None), hs),
                        "Css": self._C_scale(self.build_Ck_eq(lB[2], al, None), hs * hs),
                        "P": {},
                    }
            return s_cache[sk]

        def get_P(sd, key, kind):
            if key not in sd["P"]:
                if kind == "L":
                    fn = lambda C: self.Ck_fixed_L(C, key[1])
                elif kind == "T":
                    fn = lambda C: self.Ck_tail(C, key[1])
                else:
                    fn = self.Ck_strip
                sd["P"][key] = (fn(sd["C0"]),) if sd["is_pt"] else (fn(sd["C0"]), fn(sd["Cs"]), fn(sd["Css"]))
            return sd["P"][key]

        def check_1s_bern(b0, bs, bss, is_2d, is_pt):
            pos_fn = self.bern2_pos if is_2d else self.bern1_pos
            if is_neg(b0[0, 0]):
                return "cex"
            if is_pt:
                if not is_pos(b0[0, 0]):
                    return "cex"
                return "ok" if pos_fn(b0, 32) == 1 else "split_s"
            rem = mat_u01(bss)
            base = b0 + rem
            if not (is_pos(base[0, 0] - bs[0, 0]) and is_pos(base[0, 0] + bs[0, 0])):
                return "split_b"
            dy = b0.nrows() - 1
            dz = b0.ncols() - 1
            other_c = ((dy, 0), (0, dz), (dy, dz)) if is_2d else ((dy, 0),)
            for (cy, cz) in other_c:
                if not (is_pos(base[cy, cz] - bs[cy, cz]) and is_pos(base[cy, cz] + bs[cy, cz])):
                    if ball_width(rem[cy, cz]) >= ball_width(b0[cy, cz]):
                        return "split_b"
                    return "split_s"
            if pos_fn(base - bs, 32) == 1 and pos_fn(base + bs, 32) == 1:
                return "ok"
            return "split_s"

        stats = {}
        # 1. Identity / OPE isolated check
        if mode == "exclude":
            stack = [root_s]
            splits = 0
            leaves = 0
            while stack:
                sk = stack.pop()
                sd = get_s(sk)
                id0 = self._id_from_legs(al, None, None, None, sd["lm"][0], None, None)
                if sd["is_pt"]:
                    ok = is_pos(id0)
                else:
                    ids = self._id_from_legs(al, None, None, None, sd["lm"][1], None, None) * sd["hs"]
                    idr = (self._id_from_legs(al, None, None, None, sd["lB"][2], None, None) * (sd["hs"] * sd["hs"])).union(z)
                    ok = is_pos(id0 + idr - ids) and is_pos(id0 + idr + ids)
                if ok:
                    leaves += 1
                    continue
                if sd["is_pt"] or is_neg(id0) or splits >= max_boxes:
                    return False, {"fail": "id", "info": (sk, str(id0))}
                m = (sk[0] + sk[1]) / 2
                stack.append((sk[0], m))
                stack.append((m, sk[1]))
                splits += 1
            require(leaves == splits + 1, "single id tree invariant")
            stats["id"] = leaves
        else:
            require(mode in ("upper", "lower") and p_bound is not None, "bad single mode")
            pb = arb_q(p_bound)
            sgn = 1 if mode == "upper" else -1
            Cz = [[z] * len(self.mon_idx[k]) for k in range(self.cap)]
            if same_ext:
                require(root_s[0] >= Fraction(1), "same_ext needs ds >= 1")
                stack = [root_s]
                splits = 0
                leaves = 0
                while stack:
                    sk = stack.pop()
                    sd = get_s(sk)
                    sm, hs, sB = sd["sm"], sd["hs"], sd["sB"]
                    id0 = self._id_from_legs(al, None, None, None, sd["lm"][0], None, None)
                    ctx.cap = 1
                    fm = (self.log_4r * sm).exp()
                    fkm = [x[0] for x in self._fk_scalar_eq_N(arb_series([sm], 1), 1)]
                    vm = fm * self._eval_Ck_scalar_arb(sd["C0"], sm, fkm)
                    if sd["is_pt"]:
                        vt = fm * self._eval_Ck_scalar_arb(sd["C0"], sm, self.tails_eq)
                        cs = [(id0, vm + vt)]
                    else:
                        ids = self._id_from_legs(al, None, None, None, sd["lm"][1], None, None) * hs
                        idr = (self._id_from_legs(al, None, None, None, sd["lB"][2], None, None) * (hs * hs)).union(z)
                        CB0 = self.build_Ck_eq(sd["lB"][0], al, None)
                        CB1 = self._C_scale(self.build_Ck_eq(sd["lB"][1], al, None), hs)
                        fB = (self.log_4r * sB).exp()
                        vt = fB * self._eval_Ck_scalar_arb(CB0, sB, self.tails_eq)
                        ctx.cap = 2
                        ds1 = arb_series([sB, hs], 2)
                        fks = self._fk_scalar_eq_N(ds1, 2)
                        fs1 = (ds1 * self.log_4r).exp()
                        vs = (fs1 * self._eval_Ck_scalar_jet([CB0, CB1], ds1, fks, 2))[1]
                        cs = [(id0 + idr - ids, vm + vt - vs), (id0 + idr + ids, vm + vt + vs)]
                    if all(is_pos(iv + pb * vv) and is_pos(vv * sgn) for iv, vv in cs):
                        leaves += 1
                        continue
                    if sd["is_pt"] or is_neg(id0 + pb * vm) or splits >= max_boxes:
                        return False, {"fail": "ope_iso", "info": (sk, str(id0 + pb * vm), str(vm))}
                    m = (sk[0] + sk[1]) / 2
                    stack.append((sk[0], m))
                    stack.append((m, sk[1]))
                    splits += 1
                require(leaves == splits + 1, "single same_ext tree invariant")
                stats["iso"] = leaves
            else:
                e0q, e1q = Fraction(de_lo), Fraction(de_hi)
                require(e0q >= Fraction(1) and e0q <= e1q, "OPE de must be >= 1")
                stack = [(root_s[0], root_s[1], e0q, e1q)]
                splits = 0
                leaves = 0
                while stack:
                    bk = stack.pop()
                    s0, s1, e0, e1 = bk
                    sd = get_s((s0, s1))
                    em = arb_q((e0 + e1) / 2)
                    he = arb_q((e1 - e0) / 2)
                    eB = arb_iv(e0, e1)
                    id0 = self._id_from_legs(al, None, None, None, sd["lm"][0], None, None)
                    ctx.cap = 1
                    fm = (self.log_4r * em).exp()
                    fkm = [x[0] for x in self._fk_scalar_eq_N(arb_series([em], 1), 1)]
                    vm = fm * self._eval_Ck_scalar_arb(sd["C0"], em, fkm)
                    if s0 == s1 and e0 == e1:
                        vt = fm * self._eval_Ck_scalar_arb(sd["C0"], em, self.tails_eq)
                        cs = [(id0, vm + vt)]
                    else:
                        hs = sd["hs"]
                        if sd["is_pt"]:
                            ids, idr = z, z
                            CB0, CB1 = sd["C0"], Cz
                        else:
                            ids = self._id_from_legs(al, None, None, None, sd["lm"][1], None, None) * hs
                            idr = (self._id_from_legs(al, None, None, None, sd["lB"][2], None, None) * (hs * hs)).union(z)
                            if "CB0" not in sd:
                                sd["CB0"] = self.build_Ck_eq(sd["lB"][0], al, None)
                                sd["CB1"] = self._C_scale(self.build_Ck_eq(sd["lB"][1], al, None), hs)
                            CB0, CB1 = sd["CB0"], sd["CB1"]
                        fB = (self.log_4r * eB).exp()
                        vt = fB * self._eval_Ck_scalar_arb(CB0, eB, self.tails_eq)
                        ctx.cap = 2
                        de1 = arb_series([eB, he], 2)
                        fke = self._fk_scalar_eq_N(de1, 2)
                        fe1 = (de1 * self.log_4r).exp()
                        ve = (fe1 * self._eval_Ck_scalar_jet([CB0, Cz], de1, fke, 2))[1] if e0 != e1 else z
                        vs = (fB * self._eval_Ck_scalar_arb(CB1, eB, [x[0] for x in fke])) if s0 != s1 else z
                        cs = [(id0 + idr + u1 * ids, vm + vt + u1 * vs + u2 * ve)
                              for u1 in (-1, 1) for u2 in (-1, 1)]
                    if all(is_pos(iv + pb * vv) and is_pos(vv * sgn) for iv, vv in cs):
                        leaves += 1
                        continue
                    if (s0 == s1 and e0 == e1) or is_neg(id0 + pb * vm) or splits >= max_boxes:
                        return False, {"fail": "ope_iso", "info": (bk, str(id0 + pb * vm), str(vm))}
                    b1, b2 = split_box_2d(bk)
                    stack.append(b1)
                    stack.append(b2)
                    splits += 1
                require(leaves == splits + 1, "single ope_iso tree invariant")
                stats["iso"] = leaves

        # 2. 1D sectors
        def run_1d(kind, L, lo, hi):
            deg = self.Lambda + order
            stack = [(Fraction(lo), Fraction(hi), root_s, 0, 0)]
            splits = 0
            leaves = 0
            while stack:
                a, b, sk, ds_, db_ = stack.pop()
                if kind == "S":
                    fk = self.fk_eq_strip_1d(a, b, order)
                    dg = deg
                elif a == b:
                    fk = self.fk_eq_1d(a, a, L, 1)
                    dg = self.Lambda
                else:
                    fk = self.fk_eq_1d(a, b, L, order)
                    dg = deg
                if fk is None:
                    if splits >= max_boxes or ds_ >= max_depth_s:
                        return False, leaves, ("denom", a, b, sk)
                    m = (a + b) / 2
                    stack.append((a, m, sk, ds_ + 1, db_))
                    stack.append((m, b, sk, ds_ + 1, db_))
                    splits += 1
                    continue
                sd = get_s(sk)
                Pt = get_P(sd, (kind, L), kind)
                Sm = shift_mat(self.Lambda, arb_q(a), arb_q(b - a))
                ord_u = 0 if (a == b and kind != "S") else order
                af = lambda P: self._asm_1d_p(P, Sm, fk, dg, ord_u)
                if sd["is_pt"]:
                    st = check_1s_bern(af(Pt[0]), None, None, False, True)
                else:
                    st = check_1s_bern(af(Pt[0]), af(Pt[1]), af(Pt[2]), False, False)
                if st == "ok":
                    leaves += 1
                    continue
                if st == "cex":
                    return False, leaves, ("cex", a, b, sk)
                if splits >= max_boxes:
                    return False, leaves, ("limit", a, b, sk)
                if st == "split_b" or a == b:
                    if sd["is_pt"] or db_ >= max_depth_b:
                        return False, leaves, ("depth_b", a, b, sk)
                    m = (sk[0] + sk[1]) / 2
                    stack.append((a, b, (sk[0], m), ds_, db_ + 1))
                    stack.append((a, b, (m, sk[1]), ds_, db_ + 1))
                else:
                    if ds_ >= max_depth_s:
                        return False, leaves, ("depth_s", a, b, sk)
                    m = (a + b) / 2
                    stack.append((a, m, sk, ds_ + 1, db_))
                    stack.append((m, b, sk, ds_ + 1, db_))
                splits += 1
            require(leaves == splits + 1, "single 1d tree invariant")
            return True, leaves, None

        secs = [("s0", "L", 0, Fraction(0), Fraction(1) / Fraction(scalar_gap))]
        if mode == "exclude" and de_lo is not None:
            e0q, e1q = Fraction(de_lo), Fraction(de_hi)
            require(e0q >= Fraction(1, 2) and e0q <= e1q, "bad exclude de range")
            if e0q < Fraction(1):
                secs.append(("eps_strip", "S", 0, e0q, min(e1q, Fraction(1))))
            if e1q > Fraction(1) or e0q == Fraction(1):
                lo_e = max(e0q, Fraction(1))
                secs.append(("eps", "L", 0, Fraction(1) / e1q, Fraction(1) / lo_e))
        if spin2_gap is not None:
            g2 = Fraction(spin2_gap)
            require(g2 > 3, "bad spin2_gap")
            secs.append(("sT", "L", 2, Fraction(1), Fraction(1)))
            secs.append(("s2", "L", 2, Fraction(0), Fraction(1) / (g2 - 2)))
        else:
            secs.append(("s2", "L", 2, Fraction(0), Fraction(1)))
        for L in range(4, L_star, 2):
            secs.append((f"s{L}", "L", L, Fraction(0), Fraction(1)))
        for name, kind, L, lo, hi in secs:
            ok, lv, info = run_1d(kind, L, lo, hi)
            if not ok:
                return False, {"fail": name, "info": info, "leaves": lv}
            stats[name] = lv

        # 3. 2D spin tail L >= L_star
        stack = [(Fraction(0), Fraction(1), Fraction(0), Fraction(1), 0, root_s, 0, 0)]
        splits = 0
        leaves = 0
        while stack:
            s0, s1, x0, x1, ax, sk, ds_, db_ = stack.pop()
            fk = self.fk_eq_2d(s0, s1, x0, x1, L_star)
            if fk is None:
                if splits >= max_boxes or ds_ >= 2 * max_depth_s:
                    return False, {"fail": "tail", "info": ("denom", s0, s1, x0, x1, sk), "leaves": leaves}
                sm = (s0 + s1) / 2
                stack.append((s0, sm, x0, x1, 1, sk, ds_ + 1, db_))
                stack.append((sm, s1, x0, x1, 1, sk, ds_ + 1, db_))
                splits += 1
                continue
            sd = get_s(sk)
            Pt = get_P(sd, ("T", L_star), "T")
            Sy = shift_mat(self.Lambda, arb_q(s0), arb_q(s1 - s0))
            SzT = shift_mat(self.Lambda, arb_q(x0), arb_q(x1 - x0)).transpose()
            af = lambda P: self._asm_2d_p(P, Sy, SzT, fk)
            if sd["is_pt"]:
                st = check_1s_bern(af(Pt[0]), None, None, True, True)
            else:
                st = check_1s_bern(af(Pt[0]), af(Pt[1]), af(Pt[2]), True, False)
            if st == "ok":
                leaves += 1
                continue
            if st == "cex":
                return False, {"fail": "tail", "info": ("cex", s0, s1, x0, x1, sk), "leaves": leaves}
            if splits >= max_boxes:
                return False, {"fail": "tail", "info": ("limit", s0, s1, x0, x1, sk), "leaves": leaves}
            if st == "split_b":
                if sd["is_pt"] or db_ >= max_depth_b:
                    return False, {"fail": "tail", "info": ("depth_b", s0, s1, x0, x1, sk), "leaves": leaves}
                m = (sk[0] + sk[1]) / 2
                stack.append((s0, s1, x0, x1, ax, (sk[0], m), ds_, db_ + 1))
                stack.append((s0, s1, x0, x1, ax, (m, sk[1]), ds_, db_ + 1))
            else:
                if ds_ >= 2 * max_depth_s:
                    return False, {"fail": "tail", "info": ("depth_s", s0, s1, x0, x1, sk), "leaves": leaves}
                if ax == 0:
                    sm = (s0 + s1) / 2
                    stack.append((s0, sm, x0, x1, 1, sk, ds_ + 1, db_))
                    stack.append((sm, s1, x0, x1, 1, sk, ds_ + 1, db_))
                else:
                    xm = (x0 + x1) / 2
                    stack.append((s0, s1, x0, xm, 0, sk, ds_ + 1, db_))
                    stack.append((s0, s1, xm, x1, 0, sk, ds_ + 1, db_))
            splits += 1
        require(leaves == splits + 1, "single tail tree invariant")
        stats["tail"] = leaves
        return True, stats


# ============================================================================
# Stage 0: Strict JSON loading and SHA-256 / schema verification
# ============================================================================

def _reject_json_float(tok):
    raise RuntimeError(f"floating-point token forbidden in certificate JSON: {tok}")


def _reject_json_const(tok):
    raise RuntimeError(f"non-finite JSON constant forbidden: {tok}")


def _parse_q(s):
    require(isinstance(s, str) and len(s) > 0, f"expected rational string, got {type(s).__name__}")
    for ch in s:
        require(ch in "0123456789/-", f"invalid character in rational string: {s}")
    return Fraction(s)


def _parse_dec(s):
    require(isinstance(s, str) and len(s) > 0, f"expected decimal string, got {type(s).__name__}")
    for ch in s:
        require(ch in "0123456789.-", f"invalid character in decimal string: {s}")
    return Fraction(s)


def _check_int_list(xs, name):
    require(isinstance(xs, list) and len(xs) > 0, f"{name}: expected non-empty int list")
    for x in xs:
        require(type(x) is int, f"{name}: non-integer entry {x!r}")


def _check_strict_int(x, name):
    require(type(x) is int, f"{name}: expected int, got {type(x).__name__}")
    return x


def _reject_dup_keys(pairs):
    out = {}
    for k, v in pairs:
        require(k not in out, f"duplicate JSON key forbidden: {k}")
        out[k] = v
    return out


def load_certificates_bytes(raw, expected_sha):
    digest = hashlib.sha256(raw).hexdigest()
    require(digest == expected_sha, f"SHA-256 mismatch: got {digest}, expected {expected_sha}")
    text = raw.decode("utf-8")
    data = json.loads(text, parse_float=_reject_json_float,
                      parse_constant=_reject_json_const,
                      object_pairs_hook=_reject_dup_keys)
    require(isinstance(data, dict), "certificate root must be object")
    req_keys = ("schema_version", "problem", "block", "claims", "eeee",
                "ssss_excl", "ssss_sse", "mixed_reeh", "bench_sse",
                "bench_mixed", "n2_6652")
    for k in req_keys:
        require(k in data, f"missing key in certificates: {k}")
    require(_check_strict_int(data["schema_version"], "schema_version") == 1, "bad schema_version")
    require(data["problem"] == "PC-10886" and data["block"] == "N6", "unexpected problem/block")
    seen_ids = set()
    for sec in ("eeee", "ssss_excl", "ssss_sse", "mixed_reeh", "bench_sse", "bench_mixed", "n2_6652"):
        require(isinstance(data[sec], list), f"{sec} must be a list")
        for t in data[sec]:
            require(isinstance(t, dict), f"{sec} tile must be object")
            require(isinstance(t.get("id"), str) and t["id"] not in seen_ids, f"{sec}.id duplicate/missing")
            seen_ids.add(t["id"])
            require(_check_strict_int(t["lam"], f"{sec}.lam") in (7, 9, 11, 13), f"{sec}.lam unsupported")
            _check_strict_int(t["L_star"], f"{sec}.L_star")
            _check_int_list(t["alpha"], f"{sec}.alpha")
            require(isinstance(t["ds"], list) and len(t["ds"]) == 2, f"{sec}.ds")
            a, b = _parse_q(t["ds"][0]), _parse_q(t["ds"][1])
            require(a <= b, f"{sec}.ds inverted")
            if "de" in t:
                require(isinstance(t["de"], list) and len(t["de"]) == 2, f"{sec}.de")
                c, d = _parse_q(t["de"][0]), _parse_q(t["de"][1])
                require(c <= d, f"{sec}.de inverted")
            if sec == "eeee":
                require(t.get("mode") == "upper" and t.get("same_ext") is True
                        and "de" not in t and "p_bound" in t, "eeee schema")
            elif sec in ("ssss_excl", "n2_6652"):
                require(t.get("mode") == "exclude" and not t.get("same_ext", False) and "de" in t, f"{sec} schema")
            elif sec in ("ssss_sse", "bench_sse"):
                require(t.get("mode") in ("lower", "upper") and not t.get("same_ext", False)
                        and "de" in t and "p_bound" in t, f"{sec} schema")
            else:
                require("de" in t and "r_spec" in t, f"{sec} schema")
    return data, digest


# ============================================================================
# Stage 1: Exact-Fraction algebraic identities
# ============================================================================

def _poly_add(a, b):
    n = max(len(a), len(b))
    z = Fraction(0)
    return [(a[i] if i < len(a) else z) + (b[i] if i < len(b) else z) for i in range(n)]


def _poly_sub(a, b):
    n = max(len(a), len(b))
    z = Fraction(0)
    return [(a[i] if i < len(a) else z) - (b[i] if i < len(b) else z) for i in range(n)]


def _poly_mul(a, b):
    if not a or not b:
        return [Fraction(0)]
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] += ai * bj
    return out


def _poly_pow(a, k):
    r = [Fraction(1)]
    for _ in range(k):
        r = _poly_mul(r, a)
    return r


def _poly_scale(a, c):
    return [x * c for x in a]


def _poly_trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def _poly_eval(a, x):
    acc = Fraction(0)
    for c in reversed(a):
        acc = acc * x + c
    return acc


def _hor_ps(z, c2, c4, S, P):
    """HOR (arXiv:1305.1321v3) eq. (2.16) at eps = 1/2 (d = 3), S = a+b, P = 2*a*b."""
    eps = Fraction(1, 2)
    p3 = (4 * S - 2 * eps + 7) * z + 4 * eps - 2
    p2 = ((2 * P + (S - eps + 2) * (5 * S - eps + 5)) * z * z
          + 2 * (c2 - P + (3 * S - eps + 3) * (2 * eps - 1)) * z
          + 4 * eps * eps - 2 * eps - 2 * c2)
    p1 = ((4 * P + (2 * S + 1) * (S - eps + 2)) * (S - eps + 1) * z * z * z
          + (c2 * (4 * S - 2 * eps + 1) + 2 * (2 * S + 1) * (S - eps + 1) * (2 * eps - 1)
             + P * (-4 * S + 10 * eps - 5)) * z * z
          + (-6 * eps * P + P + 2 * (2 * S + 1) * eps * (2 * eps - 1)
             + c2 * (-4 * S + 6 * eps + 1)) * z
          - 2 * c2 * (2 * eps + 1))
    p0 = (2 * P * (S - eps) * (S - eps + 1) * z * z * z
          + (S - eps) * (c2 * (2 * S - 1) + P * (6 * eps - 1)) * z * z
          + (c4 + 2 * (2 * eps + 1) * (c2 * (S - 1) + P * eps)) * z
          - c4 + 2 * c2 * (2 * eps + 1))
    return p0, p1, p2, p3


def _hor_jet_eval(r_val, x, c2, c4, S, P, shift_dl):
    """Evaluate r^{-x} (1-z)^{shift_dl} D_z^{(4,3)}[(1-z)^{-shift_dl} r^x / (1-r^2)]
    at exact rational r_val != +-1 via a length-5 Taylor jet in r."""
    def jmul(a, b, m):
        return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(m)]

    def jinv(a, m):
        out = [Fraction(1) / a[0]]
        for k in range(1, m):
            out.append(-sum(a[i] * out[k - i] for i in range(1, k + 1)) / a[0])
        return out

    z, one = Fraction(0), Fraction(1)
    rj = [r_val, one, z, z, z]
    op = [one + r_val, one, z, z, z]
    om = [one - r_val, -one, z, z, z]
    omi = jinv(om, 5)
    fac = jmul(op, omi, 5)
    sh = jmul([4 * shift_dl * r_val, 4 * shift_dl, z, z, z], jmul(omi, omi, 5), 5) if shift_dl != 0 else None
    cur = jinv([one - r_val * r_val, -2 * r_val, -one, z, z], 5)
    ts = [cur[0]]
    for _ in range(4):
        m = len(cur) - 1
        dc = [cur[i + 1] * (i + 1) for i in range(m)]
        rdc = jmul(rj, dc, m)
        nxt = jmul(fac, [rdc[k] + x * cur[k] for k in range(m)], m)
        if sh is not None:
            p2 = jmul(sh, cur, m)
            nxt = [nxt[k] + p2[k] for k in range(m)]
        cur = nxt
        ts.append(cur[0])
    t0, t1, t2, t3, t4 = ts
    zf1 = t1
    zf2 = t2 - t1
    zf3 = t3 - 3 * t2 + 2 * t1
    zf4 = t4 - 6 * t3 + 11 * t2 - 6 * t1
    zr = 4 * r_val / ((one + r_val) ** 2)
    zm1 = zr - one
    p0, p1, p2, p3 = _hor_ps(zr, c2, c4, S, P)
    return (zm1 ** 3) * zf4 + (zm1 ** 2) * p3 * zf3 + zm1 * p2 * zf2 + p1 * zf1 + p0 * t0


def _mp_add(a, b, sc=Fraction(1)):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fraction(0)) + sc * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def _mp_mul(a, b):
    out = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = tuple(k1[i] + k2[i] for i in range(6))
            nv = out.get(k, Fraction(0)) + v1 * v2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def _mp_diff(a, idx):
    out = {}
    for k, v in a.items():
        e = k[idx]
        if e > 0:
            nk = k[:idx] + (e - 1,) + k[idx + 1:]
            out[nk] = v * e
    return out


def _mp_pow(a, p):
    r = {(0, 0, 0, 0, 0, 0): Fraction(1)}
    for _ in range(p):
        r = _mp_mul(r, a)
    return r


def verify_stage1():
    one = Fraction(1)
    zero = Fraction(0)
    half = Fraction(1, 2)

    # 1a. Indicial polynomial A(x) = u^2 - (2*c2 + 2)*u + c4, u = (x-1)(x-2).
    #     Degrees: deg_x = 4, deg_D = 2, deg_L = 2 -> 5 x 3 x 3 = 45 points.
    for xv in range(-2, 3):
        for Dv in range(-1, 2):
            for Lv in range(-1, 2):
                x, D, L = Fraction(xv), Fraction(Dv), Fraction(Lv)
                c2 = (D * (D - 3) + L * (L + 1)) * half
                c4 = L * (L + 1) * (D - 1) * (D - 2)
                u = (x - 1) * (x - 2)
                require((x - D) * (x + D - 3) * (x - L - 2) * (x + L - 1)
                        == u * u - (2 * c2 + 2) * u + c4, "A(x) Casimir identity")

    # 1b. HOR (2.13a)/(2.16) Volterra operator identity at d = 3, S = 0:
    #     -(1+r)^6 r^{-x} D_z^{(4,3)}[r^x / (1-r^2)]
    #       = (1+r)^2 (A(x) - A(x+1) r^2) + 8 P (x-1) r [-(x-1) + 2r + (x-1) r^2].
    #     After multiplying by (1-r)^3 (1+r), both sides are polynomials with
    #     deg_r <= 8, deg_x <= 4, deg_c2 <= 1, deg_c4 <= 1, deg_P <= 1.
    #     Checked on 15 x 5 x 2 x 2 x 2 = 600 points (r in (-1, 1)).
    r_grid = [Fraction(k, 8) for k in range(-7, 8)]
    x_grid = [Fraction(k) for k in (-1, 0, 1, 2, 3)]
    for rv in r_grid:
        for xv in x_grid:
            u0 = (xv - 1) * (xv - 2)
            u1 = xv * (xv - 1)
            for c2v in (zero, Fraction(3, 2)):
                for c4v in (zero, Fraction(5)):
                    Ax = u0 * u0 - (2 * c2v + 2) * u0 + c4v
                    Ax1 = u1 * u1 - (2 * c2v + 2) * u1 + c4v
                    for Pv in (zero, Fraction(-1, 2)):
                        lhs = -((one + rv) ** 6) * _hor_jet_eval(rv, xv, c2v, c4v, zero, Pv, zero)
                        rhs = (((1 + rv) ** 2) * (Ax - Ax1 * rv * rv)
                               + 8 * Pv * (xv - 1) * rv * (-(xv - 1) + 2 * rv + (xv - 1) * rv * rv))
                        require(lhs == rhs, f"HOR S=0 mismatch at r={rv}, x={xv}")

    # 1c. HOR (2.18) (-delta, delta) identity (S = delta, P = delta^2 / 2):
    #     After multiplying by (1+r)^3 (1-r), both sides are polynomials with
    #     deg_r <= 8, deg_x <= 4, deg_c2 <= 1, deg_c4 <= 1, deg_delta <= 4.
    #     Checked on 15 x 5 x 2 x 2 x 5 = 1500 points.
    for rv in r_grid:
        mr = -rv
        for xv in x_grid:
            u0 = (xv - 1) * (xv - 2)
            u1 = xv * (xv - 1)
            for c2v in (zero, Fraction(3, 2)):
                for c4v in (zero, Fraction(5)):
                    Ax = u0 * u0 - (2 * c2v + 2) * u0 + c4v
                    Ax1 = u1 * u1 - (2 * c2v + 2) * u1 + c4v
                    for dl in (Fraction(-1), Fraction(-1, 2), zero, half, one):
                        ode = _hor_jet_eval(rv, xv, c2v, c4v, dl, dl * dl * half, dl)
                        lhs = -((one + rv) ** 4) * ((one - rv) ** 2) * ode
                        Pv = -dl * dl * half
                        rhs = (((1 + mr) ** 2) * (Ax - Ax1 * mr * mr)
                               + 8 * Pv * (xv - 1) * mr * (-(xv - 1) + 2 * mr + (xv - 1) * mr * mr))
                        require(lhs == rhs, f"HOR (2.18) mismatch at r={rv}, dl={dl}")

    # 1d. 2D Dolan-Osborn Casimir (hep-th/0309180v2 eq. (2.3), d = 3) -> (a, b) recursion.
    #     Degrees: deg_a <= 3, deg_b <= 3, deg_S <= 1, deg_P <= 1 -> 4 x 4 x 2 x 2 = 64 points.
    for av in (Fraction(-1), zero, Fraction(1, 3), one):
        for bv in (Fraction(-1), Fraction(-1, 2), half, one):
            zv = (1 + av + bv) * half
            zb = (1 + av - bv) * half
            P0 = Fraction(1, 4) * (1 + av - av * av - av * av * av)
            P2 = Fraction(-1, 4) * (1 + 3 * av)
            Q1 = half - av - Fraction(3, 2) * av * av
            Q3 = -half
            for Sv in (zero, Fraction(7, 5)):
                for Pv in (zero, Fraction(-3, 4)):
                    R0 = -(Sv * half + Fraction(3, 4)) * (1 + av) ** 2
                    R2 = -(Sv * half + Fraction(1, 4))
                    S2 = -(Sv + Fraction(5, 4)) - (Sv + Fraction(3, 4)) * av
                    C0 = -Pv * (1 + av)
                    c_aa = zv * zv * (1 - zv) + zb * zb * (1 - zb)
                    c_ab = 2 * (zv * zv * (1 - zv) - zb * zb * (1 - zb))
                    c_a = -(Sv + 1) * (zv * zv + zb * zb) + (zv * zb / bv) * (zb - zv)
                    bc_b = -(Sv + 1) * bv * (zv * zv - zb * zb) + zv * zb * (2 - zv - zb)
                    c_0 = -Pv * (zv + zb)
                    require(c_aa == P0 + P2 * bv * bv, "Casimir c_aa")
                    require(c_ab == Q1 * bv + Q3 * bv * bv * bv, "Casimir c_ab")
                    require(c_a == R0 + R2 * bv * bv, "Casimir c_a")
                    require(bc_b == P0 + S2 * bv * bv, "Casimir b*c_b")
                    require(c_0 == C0, "Casimir c_0")

    # 1e. Generating function r[-(x-1) + 2r + (x-1)r^2] / (1+r)^2.
    for xv in (zero, one):
        def cj(j):
            if j <= 0:
                return zero
            if j == 1:
                return -(xv - 1)
            return 2 * (1 if j % 2 == 0 else -1) * (xv + j - 2)
        require(cj(1) == -(xv - 1), "gf r^1")
        require(cj(2) + 2 * cj(1) == 2, "gf r^2")
        require(cj(3) + 2 * cj(2) + cj(1) == xv - 1, "gf r^3")
        for jv in (4, 5, 6, 7):
            require(cj(jv) + 2 * cj(jv - 1) + cj(jv - 2) == 0, f"gf r^{jv}")

    # 1f. Scalar-strip w_1, w_2, L=0 cancellation, and compactified A_hat_n, c2 identities.
    for Dv in (Fraction(3, 5), Fraction(3, 4), Fraction(6, 5), Fraction(2), Fraction(3)):
        for d2v in (zero, Fraction(1, 4), Fraction(3, 2)):
            w0 = 2 * Dv - 1
            w1 = w0 * 2 * d2v / Dv
            A1 = 1 * (2 * Dv - 2) * (Dv - 1) * Dv
            A2 = 2 * (2 * Dv - 1) * Dv * (Dv + 1)
            require(A1 * w1 == 4 * d2v * (Dv - 1) * (Dv - 1) * w0, "w_1 identity")
            rhs2 = A1 * w0 + 4 * d2v * Dv * (Dv * w1 + 2 * (Dv - 1) * w0)
            w2 = (Dv + 2 * d2v - 1) ** 2 / (Dv + 1)
            require(A2 * w2 == rhs2, "w_2 identity")
    #     (tau, L, Ls, n) grid covers all cleared polynomial degrees:
    #     s^2 c2: deg (2, 2); tail chart: deg (4, 4, 2); u^2 s A_n: deg (3, 2, -, 4).
    for tau in (Fraction(3, 2), Fraction(2), Fraction(7, 3), Fraction(4), Fraction(5)):
        for L in (Fraction(1), Fraction(2), Fraction(4), Fraction(18), Fraction(25)):
            D = tau + L
            s = one / tau
            t = tau / D
            u = one / D
            c2 = (D * (D - 3) + L * (L + 1)) * half
            require(s * s * c2 == half + (2 * L - 3) * half * s + L * (L - 1) * s * s, "s^2 c2")
            for Ls in (Fraction(4), Fraction(12), Fraction(18)):
                xi = (tau + Ls) / D
                q = 1 + Ls * s
                require(t == xi / q and u == s * xi / q, "tail chart t, u")
                c2h_q2 = (q * (q - 3 * s * xi) + (q - xi) * (q - xi + s * xi)) * half
                require(c2h_q2 == (s * xi) ** 2 * c2, "tail chart q^2 c2h")
            for nv in (1, 2, 3, 4, 5):
                n = Fraction(nv)
                An = n * (2 * D + n - 3) * (tau + n - 2) * (D + L + n - 1)
                Ahat = n * (2 + (n - 3) * u) * (1 + (n - 2) * s) * (2 - t + (n - 1) * u)
                require(u * u * s * An == Ahat, "A_hat_n identity")

    # 1g. Induction polynomials P_3(m) (delta^2 <= 5/4, n = m + 2 >= 2)
    #     and P_4(m) (delta^2 <= 3/2, n = m + 3 >= 3).
    n_p = [Fraction(2), one]
    nm1 = [one, one]
    np1 = [Fraction(3), one]
    S3 = _poly_scale(_poly_mul(_poly_pow(nm1, 2), _poly_pow(n_p, 2)), Fraction(1, 4))
    for mv in range(5):
        require(_poly_eval(S3, Fraction(mv)) == sum(k ** 3 for k in range(1, mv + 2)), "S3 formula")
    P3 = _poly_trim(_poly_sub(
        _poly_mul(_poly_mul(n_p, nm1), _poly_pow(np1, 3)),
        _poly_add(
            _poly_pow(nm1, 5),
            _poly_scale(_poly_add(_poly_pow(n_p, 3), _poly_scale(S3, Fraction(2))), Fraction(5)),
        ),
    ))
    require(P3 == [Fraction(3), Fraction(40), Fraction(107, 2), Fraction(26), Fraction(9, 2)], "P3 exact")
    require(all(c > 0 for c in P3), "P3 positivity")

    n4 = [Fraction(3), one]
    K = [Fraction(2), one]
    nm2 = [one, one]
    np1_4 = [Fraction(4), one]
    twoK1 = [Fraction(5), Fraction(2)]
    qK = _poly_add(_poly_scale(_poly_pow(K, 2), Fraction(3)),
                   _poly_add(_poly_scale(K, Fraction(3)), [Fraction(-1)]))
    S4 = _poly_scale(_poly_mul(_poly_mul(K, n4), _poly_mul(twoK1, qK)), Fraction(1, 30))
    for mv in range(6):
        require(_poly_eval(S4, Fraction(mv)) == sum(k ** 4 for k in range(1, mv + 3)), "S4 formula")
    P4 = _poly_trim(_poly_sub(
        _poly_mul(_poly_mul(n4, nm2), _poly_pow(np1_4, 4)),
        _poly_add(
            _poly_mul(nm2, _poly_pow(K, 5)),
            _poly_scale(_poly_add(_poly_pow(n4, 4), _poly_scale(S4, Fraction(2))), Fraction(6)),
        ),
    ))
    require(P4 == [Fraction(46), Fraction(3002, 5), Fraction(724), Fraction(348), Fraction(77), Fraction(33, 5)], "P4 exact")
    require(all(c > 0 for c in P4), "P4 positivity")

    # 1h. Todorov tau = 1 decoupling identity:
    #     (i) General-(d, L, Delta, delta) polynomial factorization (deg <= 2, 3, 1, 1).
    for dv in (Fraction(2), Fraction(3), Fraction(4)):
        for Lv in (one, Fraction(2), Fraction(3), Fraction(4)):
            for Dv in (Fraction(2), Fraction(5)):
                for dlv in (zero, Fraction(-9, 10)):
                    al = (Dv + Lv + dlv) * half
                    lhs = Lv * ((Lv + dv * half - 2) * (dv + Lv - 1 - 2 * al) - (Lv - 1) * (1 - al))
                    rhs = half * Lv * (Lv + dv - 3) * (Lv + dv - 2 - Dv - dlv)
                    require(lhs == rhs, "Todorov general factorization")
    #     (ii) Explicit 3D Cartesian polynomial check on Q[x1,x2,x3,z1,z2,z3] for L = 1..4:
    #          (x^2)^{alpha+1} (d_x . D_z)[(z.x)^L (x^2)^{-alpha}]
    #          = c_L * x^2 * (z.x)^{L-1} - (1/2) L(L-1)(L-2) * z^2 * (x^2)^2 * (z.x)^{L-3}.
    xs = [{tuple(1 if j == i else 0 for j in range(6)): one} for i in range(3)]
    zs = [{tuple(1 if j == i + 3 else 0 for j in range(6)): one} for i in range(3)]
    x2 = _mp_add(_mp_add(_mp_mul(xs[0], xs[0]), _mp_mul(xs[1], xs[1])), _mp_mul(xs[2], xs[2]))
    z2 = _mp_add(_mp_add(_mp_mul(zs[0], zs[0]), _mp_mul(zs[1], zs[1])), _mp_mul(zs[2], zs[2]))
    zx = _mp_add(_mp_add(_mp_mul(xs[0], zs[0]), _mp_mul(xs[1], zs[1])), _mp_mul(xs[2], zs[2]))
    for L in (1, 2, 3, 4):
        zxL = _mp_pow(zx, L)
        lap_z = {}
        for nu in range(3):
            lap_z = _mp_add(lap_z, _mp_diff(_mp_diff(zxL, 3 + nu), 3 + nu))
        for dlv in (zero, Fraction(-9, 10)):
            al = (Fraction(2 * L + 1) + dlv) * half  # Delta = L + 1
            tot = {}
            for mu in range(3):
                dz = _mp_diff(zxL, 3 + mu)
                # (1/2 + z . d_z) dz - (1/2) z_mu lap_z
                edz = _mp_add({}, dz, half)
                for nu in range(3):
                    edz = _mp_add(edz, _mp_mul(zs[nu], _mp_diff(dz, 3 + nu)))
                Pmu = _mp_add(edz, _mp_mul(zs[mu], lap_z), -half)
                # (x^2)^{al+1} d_{x_mu}[Pmu (x^2)^{-al}] = x^2 d_{x_mu} Pmu - 2 al x_mu Pmu
                tot = _mp_add(tot, _mp_mul(x2, _mp_diff(Pmu, mu)))
                tot = _mp_add(tot, _mp_mul(xs[mu], Pmu), -2 * al)
            cL = -half * Fraction(L * L) * dlv
            exp = _mp_add({}, _mp_mul(x2, _mp_pow(zx, L - 1)), cL)
            if L >= 3:
                exp = _mp_add(exp, _mp_mul(_mp_mul(z2, _mp_mul(x2, x2)), _mp_pow(zx, L - 3)),
                              -half * Fraction(L * (L - 1) * (L - 2)))
            require(tot == exp, f"Todorov 3D Cartesian L={L}")
    #     (iii) D_z^mu(z^2 g) = z^2 [(3/2 + k) d_{z_mu} g - (1/2) z_mu d_z^2 g] for g = (z.x)^k.
    for k in (0, 1, 2):
        g = _mp_pow(zx, k)
        h = _mp_mul(z2, g)
        lap_h = {}
        lap_g = {}
        for nu in range(3):
            lap_h = _mp_add(lap_h, _mp_diff(_mp_diff(h, 3 + nu), 3 + nu))
            lap_g = _mp_add(lap_g, _mp_diff(_mp_diff(g, 3 + nu), 3 + nu))
        for mu in range(3):
            dh = _mp_diff(h, 3 + mu)
            lhs = _mp_add({}, dh, half)
            for nu in range(3):
                lhs = _mp_add(lhs, _mp_mul(zs[nu], _mp_diff(dh, 3 + nu)))
            lhs = _mp_add(lhs, _mp_mul(zs[mu], lap_h), -half)
            rhs = _mp_mul(z2, _mp_add(_mp_add({}, _mp_diff(g, 3 + mu), half + k + 1),
                                      _mp_mul(zs[mu], lap_g), -half))
            require(lhs == rhs, f"Todorov z^2 invariance k={k}")
    #     (iv) Scalar L = 0, Delta = 1/2 Laplacian: p(p+1) = -1/4.
    p = Fraction(-1, 2)
    require(p * (p + 1) == Fraction(-1, 4), "scalar Laplacian")
    # 1i. 4-direction polarization identities for homogeneous degree-2 and degree-3 forms.
    for c20, c11, c02 in ((one, zero, zero), (zero, one, zero), (zero, zero, one)):
        pp = c20 + c11 + c02
        pm = c20 - c11 + c02
        require((pp - pm) * half == c11, "deg-2 polarization")
    for c30, c21, c12, c03 in ((one, zero, zero, zero), (zero, one, zero, zero),
                               (zero, zero, one, zero), (zero, zero, zero, one)):
        pp = c30 + c21 + c12 + c03
        pm = c30 - c21 + c12 - c03
        require((pp + pm) * half - c30 == c12, "deg-3 polarization c12")
        require((pp - pm) * half - c03 == c21, "deg-3 polarization c21")
    return P3, P4


# ============================================================================
# Stage 2: Independent arb calibration checks
# ============================================================================

def _eval_block_from_Ck(cc, C, D, L, fk):
    ctx.prec = cc.prec
    c2 = (D * (D - 3) + L * (L + 1)) / 2
    dp = [arb(1)]
    cp = [arb(1)]
    for _ in range(cc.Lambda):
        dp.append(dp[-1] * D)
    for _ in range(cc.nmax):
        cp.append(cp[-1] * c2)
    tot = arb(0)
    for k in range(cc.cap):
        acc = arb(0)
        for (i, j), coef in zip(cc.mon_idx[k], C[k]):
            acc += coef * dp[i] * cp[j]
        tot += fk[k] * acc
    return tot


def _fact_int(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def _poch(x, k):
    r = arb(1)
    for i in range(k):
        r = r * (x + i)
    return r


def verify_stage2(cc7):
    ctx.prec = cc7.prec
    z = arb(0)
    one = arb(1)
    no, ne = cc7.no, cc7.ne

    # 2a. Weighted-degree vanishing: [a^m] G[r][n][j][0] == 0 for j > (Lam-r)//2, m+2n <= Lam.
    dl_t = arb_q(Fraction(-9, 10))
    Gdd_t, Gm_t = cc7._casimir_pair_unit_jet(dl_t, 0)
    for G in (cc7.G_eq, Gdd_t, Gm_t):
        for r in range(cc7.cap):
            jmax = (cc7.Lambda - r) // 2
            for n in range(cc7.nmax + 1):
                for j in range(jmax + 1, n + 1):
                    ser = G[r][n][j][0]
                    for m in range(cc7.Lambda - 2 * n + 1):
                        require(ser[m].is_zero(), f"weighted degree nonzero r={r} n={n} j={j} m={m}")

    # 2b. 3D free massless scalar <phi phi phi phi> (Delta_phi = 1/2):
    #     p_{1,0} = 2 (lambda_{phi,phi,phi^2} = sqrt(2)), p_{2k+1,2k} = 4^{1-2k}.
    #     Check all 10 odd-a crossing equations at Lambda = 7 (k = 0..30).
    leg_h = cc7.leg_polys(arb(1) / 2)
    C_basis = [cc7.build_Ck_eq(leg_h, [one if q == p else z for q in range(no)], None)
               for p in range(no)]
    fk_tw1 = [one] + [z] * cc7.Lambda  # exact v_0 = 1, v_n = 0 for n >= 1 at tau = 1
    # Verify Volterra produces fk_tw1 at tau = 1 (s = 1) for L = 0, 2, 4
    for L in (0, 2, 4):
        fkv = cc7.fk_eq_1d(Fraction(1), Fraction(1), L, 1)
        for k in range(cc7.cap):
            require(fkv[k][0].contains(fk_tw1[k]), f"tau=1 free block mismatch L={L} k={k}")
    tol_fs = arb(1) / (arb(10) ** 30)
    for p, (m, n) in enumerate(cc7.basis_odd):
        acc = leg_h[n][m]  # identity
        for k in range(31):
            L = 2 * k
            D = arb(L + 1)
            pk = arb(2) if k == 0 else (arb(4) / arb(1 << (4 * k)))
            w = pk * (cc7.four_rstar ** (L + 1))
            acc += w * _eval_block_from_Ck(cc7, C_basis[p], D, arb(L), fk_tw1)
        require(abs(acc) < tol_fs, f"free scalar crossing residual p={p}: {acc}")

    # 2c. Two decoupled 3D GFFs at (D1, D2) = (13/25, 141/100):
    #     Verifies (-1)^L sign on eq. 3, 2^delta cancellation, + on eq. 4, - on eq. 5,
    #     and all leg exponents across all 30 components of eqs. 3, 4, 5 at Lambda = 7.
    D1 = arb_q(Fraction(13, 25))
    D2 = arb_q(Fraction(141, 100))
    dl = D1 - D2
    d2 = dl * dl
    db = (D1 + D2) / 2
    h = arb(3) / 2
    ls = cc7.leg_polys(D1)
    lb = cc7.leg_polys(db)
    Gdd, Gm = cc7._casimir_pair_unit_jet(dl, 0)
    Bm = cc7._B_unit_jet(dl, 0)
    C3 = [cc7.build_Ck_from_unit(Gdd, cc7.B_eq, [lb], z, z, [one if q == p else z for q in range(no)], None, 0)
          for p in range(no)]
    C4 = [cc7.build_Ck_from_unit(Gm, Bm, [ls], z, z, [one if q == p else z for q in range(no)], None, 0)
          for p in range(no)]
    C5m = [cc7.build_Ck_from_unit(Gm, Bm, [ls], z, z, None, [-one if q == p else z for q in range(ne)], 0)
           for p in range(ne)]
    r3 = [z] * no
    r4 = [lb[n][m] for (m, n) in cc7.basis_odd]
    r5 = [lb[n][m] for (m, n) in cc7.basis_even]
    for nn in range(10):
        for ll in range(20 - 2 * nn):
            D = D1 + D2 + 2 * nn + ll
            tau = D - ll
            num = _poch(D1 - h + 1, nn) * _poch(D2 - h + 1, nn) * _poch(D1, ll + nn) * _poch(D2, ll + nn)
            den = (arb(_fact_int(nn)) * _poch(arb(ll) + h, nn)
                   * _poch(D1 + D2 + nn - 2 * h + 1, nn) * _poch(D1 + D2 + 2 * nn + ll - 1, ll)
                   * _poch(D1 + D2 + nn + ll - h, nn) * _poch(arb(1) / 2, ll))
            pg = num / den
            w = pg * (cc7.log_4r * D).exp()
            ctx.cap = 1
            sv = one / tau
            tv = tau / D
            uv = one / D
            cl = (ll >= 1)
            fp, fm = cc7._volterra_series(arb_series([sv], 1), arb_series([tv], 1),
                                          arb_series([uv], 1), d2, cl, False, 1)
            sc = (one / (one - sv)) if cl else one
            fkp = [x[0] * sc for x in fp]
            fkm = [x[0] * sc for x in fm]
            sgn = one if ll % 2 == 0 else -one
            La = arb(ll)
            for p in range(no):
                r3[p] += (w * sgn) * _eval_block_from_Ck(cc7, C3[p], D, La, fkm)
                r4[p] += w * _eval_block_from_Ck(cc7, C4[p], D, La, fkp)
            for p in range(ne):
                r5[p] += w * _eval_block_from_Ck(cc7, C5m[p], D, La, fkp)
    tol_gff = arb(1) / (arb(10) ** 6)
    for p in range(no):
        require(abs(r3[p]) < tol_gff, f"GFF eq3 p={p}: {r3[p]}")
        require(abs(r4[p]) < tol_gff, f"GFF eq4 p={p}: {r4[p]}")
    for p in range(ne):
        require(abs(r5[p]) < tol_gff, f"GFF eq5 p={p}: {r5[p]}")

    # 2d. Free-scalar unequal-external block g_{1/2, 0}^{+-1/2, -1/2}(a, b) = u^{1/4}
    #     (v_0 = 1, v_1 = 1, v_n = 0 for n >= 2; g_tilde^{+1/2,-1/2} = 2^{1/2} u^{1/4}).
    ctx.cap = cc7.cap
    fkp_fs = [[one + cc7.rstar], [one]] + [[z] for _ in range(cc7.cap - 2)]
    fkm_fs = [[one - cc7.rstar], [-one]] + [[z] for _ in range(cc7.cap - 2)]
    q16 = arb(1) / 16
    gdd_fs = cc7._scalar_block_jet(arb(1) / 2, z, [z], [-q16], z, z, fkm_fs, 0)
    gm_fs = cc7._scalar_block_jet(arb(1) / 2, z, [-arb(1) / 2], [q16], arb(1) / 2, z, fkp_fs, 0)
    # u^{1/4} = 2^{-1/2} ((1+a)^2 - b^2)^{1/4}; obtain from leg_polys(1/4) with a -> -a.
    leg_q = cc7.leg_polys(arb(1) / 4)
    inv_s2 = one / arb(2).sqrt()
    tol_ex = arb(1) / (arb(10) ** 45)
    for n in range(cc7.nmax + 1):
        for m in range(cc7.Lambda - 2 * n + 1):
            ex_m = leg_q[n][m] * (one if m % 2 == 0 else -one)
            require(abs(gdd_fs[n][0][m] - ex_m * inv_s2) < tol_ex, f"free gdd ({m},{n})")
            require(abs(gm_fs[n][0][m] - ex_m) < tol_ex, f"free gmdd ({m},{n})")

    # 2e. Fake-primary tau -> 1 limit for L = 1, 2, 3 at delta = -9/10:
    #     lim_{s->1} (1-s) g_{L+1/s, L} = +- (d^2 L / (2(2L+1))) g_{L+2, L-1}
    #     (in unstripped blocks; + for (-delta, delta), - for (delta, delta)).
    d2_t = dl_t * dl_t
    Bm_t = cc7._B_unit_jet(dl_t, 0)
    al_t = [arb(p + 1) * (one if p % 2 == 0 else -one) for p in range(no)]
    ae_t = [arb(p + 2) for p in range(ne)]
    Cdd_t = cc7.build_Ck_from_unit(Gdd_t, cc7.B_eq, [lb], z, z, al_t, None, 0)
    Cm_t = cc7.build_Ck_from_unit(Gm_t, Bm_t, [ls], z, z, al_t, ae_t, 0)
    tol_fp = arb(1) / (arb(10) ** 18)
    for L in (1, 2, 3):
        ctx.cap = 1
        tv = one / arb(L + 1)
        fp1, fm1 = cc7._volterra_series(arb_series([one], 1), arb_series([tv], 1),
                                        arb_series([tv], 1), d2_t, True, False, 1)
        # Descendant (D' = L + 2, L' = L - 1, tau' = 3)
        Lp = L - 1
        Dp = arb(L + 2)
        sp = one / arb(3)
        tp = arb(3) / Dp
        up = one / Dp
        cl_p = (Lp >= 1)
        fp2, fm2 = cc7._volterra_series(arb_series([sp], 1), arb_series([tp], 1),
                                        arb_series([up], 1), d2_t, cl_p, False, 1)
        scp = (one / (one - sp)) if cl_p else one
        coef = (2 * d2_t * arb(L) / arb(2 * L + 1)) * cc7.rstar
        v1_dd = _eval_block_from_Ck(cc7, Cdd_t, arb(L + 1), arb(L), [x[0] for x in fm1])
        v2_dd = _eval_block_from_Ck(cc7, Cdd_t, Dp, arb(Lp), [x[0] * scp for x in fm2])
        v1_m = _eval_block_from_Ck(cc7, Cm_t, arb(L + 1), arb(L), [x[0] for x in fp1])
        v2_m = _eval_block_from_Ck(cc7, Cm_t, Dp, arb(Lp), [x[0] * scp for x in fp2])
        require(abs(v1_dd + coef * v2_dd) < tol_fp, f"fake-primary dd L={L}")
        require(abs(v1_m - coef * v2_m) < tol_fp, f"fake-primary mdd L={L}")

    # 2f. Pole-cleared vs uncleared _iso_dir_jet, and _iso_dir_jet vs _eval_Ck_scalar_arb.
    ds_t = arb_q(Fraction(518, 1000))
    de_t = arb_q(Fraction(1413, 1000))
    db_t = (ds_t + de_t) / 2
    ls_t = [cc7.leg_polys(ds_t)]
    le_t = [cc7.leg_polys(de_t)]
    lb_t = [cc7.leg_polys(db_t)]
    a1 = [arb(i + 1) for i in range(no)]
    a2 = [arb(2 * i - 3) for i in range(no)]
    a3 = [arb(i - 4) for i in range(no)]
    a4 = [arb(3 - i) for i in range(no)]
    a5 = [arb(i + 2) for i in range(ne)]
    a5m = [-x for x in a5]
    qc = cc7._iso_dir_jet(ds_t, z, de_t, z, a1, a2, a3, a4, a5, a5m, 0, 0, ls_t, le_t, lb_t,
                          add_tail=False, cleared=True)
    qu = cc7._iso_dir_jet(ds_t, z, de_t, z, a1, a2, a3, a4, a5, a5m, 0, 0, ls_t, le_t, lb_t,
                          add_tail=False, cleared=False)
    tdm = 2 * ds_t - 1
    tol_iso = arb(1) / (arb(10) ** 40)
    for j in range(3):
        require(abs(qc[j] - qu[j] * tdm) < tol_iso, f"cleared vs uncleared q[{j}]")
    ctx.cap = 1
    dlt = ds_t - de_t
    fke = [x[0] for x in cc7._fk_scalar_eq_N(arb_series([de_t], 1), 1)]
    fps, fms = cc7._fk_scalar_sigma_N(arb_series([ds_t], 1), arb_series([dlt * dlt], 1), 1, cleared=False)
    fe = (cc7.log_4r * de_t).exp()
    fs = (cc7.log_4r * ds_t).exp()
    Gdd_i, Gm_i = cc7._casimir_pair_unit_jet(dlt, 0)
    Bm_i = cc7._B_unit_jet(dlt, 0)
    q0_ref = (fe * cc7._eval_Ck_scalar_arb(cc7.build_Ck_eq(ls_t[0], a1, None), de_t, fke)
              + fs * cc7._eval_Ck_scalar_arb(cc7.build_Ck_from_unit(Gdd_i, cc7.B_eq, lb_t, z, z, a3, None, 0), ds_t, [x[0] for x in fms])
              + fs * cc7._eval_Ck_scalar_arb(cc7.build_Ck_from_unit(Gm_i, Bm_i, ls_t, z, z, a4, a5m, 0), ds_t, [x[0] for x in fps]))
    q1_ref = fe * cc7._eval_Ck_scalar_arb(cc7.build_Ck_eq(lb_t[0], a4, a5), de_t, fke)
    q2_ref = fe * cc7._eval_Ck_scalar_arb(cc7.build_Ck_eq(le_t[0], a2, None), de_t, fke)
    for j, qr in enumerate((q0_ref, q1_ref, q2_ref)):
        require(abs(qu[j] - qr) < tol_iso, f"iso_dir_jet vs Ck q[{j}]")

    # 2g. Ck_tail vs Ck_fixed_L at L = 20, L_star = 12, tau = 7/3.
    Ls = 12
    Lt = 20
    sq = Fraction(3, 7)
    xiq = (Fraction(7, 3) + Ls) / (Fraction(7, 3) + Lt)
    sa = arb_q(sq)
    xia = arb_q(xiq)
    Pf = cc7.Ck_fixed_L(Cdd_t, Lt)
    Pt = cc7.Ck_tail(Cdd_t, Ls)
    xiL = xia ** cc7.Lambda
    for k in range(cc7.cap):
        vf = sum((Pf[i, k] * (sa ** i) for i in range(cc7.cap)), z)
        vt = sum((Pt[k][i, j] * (sa ** i) * (xia ** j) for i in range(cc7.cap) for j in range(cc7.cap)), z)
        require(abs(vt - vf * xiL) < tol_iso, f"Ck_tail vs Ck_fixed_L k={k}")

    # 2h. bern1_det and bern2_det vs direct pointwise evaluation.
    b1 = cc7.to_bern1([arb(2), arb(1), arb(-1)])
    b2 = cc7.to_bern1([arb(3), arb(-2), arb(4)])
    bc = cc7.to_bern1([arb(1), arb(2), arb(1)])
    bd = cc7.bern1_det(b1, b2, bc)
    y = arb_q(Fraction(3, 10))
    def eval_b1(b, yv):
        d = b.nrows() - 1
        return sum((b[i, 0] * arb(binom(d, i)) * (yv ** i) * ((one - yv) ** (d - i)) for i in range(d + 1)), z)
    require(abs(eval_b1(bd, y) - (4 * eval_b1(b1, y) * eval_b1(b2, y) - eval_b1(bc, y) ** 2)) < tol_ex, "bern1_det")
    B1 = cc7.to_bern2(arb_mat(2, 2, [arb(2), arb(1), arb(-1), arb(3)]))
    B2 = cc7.to_bern2(arb_mat(2, 2, [arb(4), arb(-1), arb(2), arb(1)]))
    Bc = cc7.to_bern2(arb_mat(2, 2, [arb(1), arb(2), arb(1), arb(-1)]))
    Bd = cc7.bern2_det(B1, B2, Bc)
    zv = arb_q(Fraction(7, 10))
    def eval_b2(B, yv, wv):
        dy, dz = B.nrows() - 1, B.ncols() - 1
        acc = z
        for i in range(dy + 1):
            by = arb(binom(dy, i)) * (yv ** i) * ((one - yv) ** (dy - i))
            for j in range(dz + 1):
                acc += B[i, j] * by * arb(binom(dz, j)) * (wv ** j) * ((one - wv) ** (dz - j))
        return acc
    require(abs(eval_b2(Bd, y, zv) - (4 * eval_b2(B1, y, zv) * eval_b2(B2, y, zv) - eval_b2(Bc, y, zv) ** 2)) < tol_ex, "bern2_det")

    # 2i. Order-4 _iso_dir_jet Taylor enclosure containment check on [0.511, 0.514] x [1.31, 1.33].
    s0q, s1q, e0q, e1q = Fraction(511, 1000), Fraction(257, 500), Fraction(131, 100), Fraction(133, 100)
    dsm, dem = arb_q((s0q + s1q) / 2), arb_q((e0q + e1q) / 2)
    hsa, hea = arb_q((s1q - s0q) / 2), arb_q((e1q - e0q) / 2)
    dsB, deB = arb_iv(s0q, s1q), arb_iv(e0q, e1q)
    dbm, dbB = (dsm + dem) / 2, arb_iv((s0q + e0q) / 2, (s1q + e1q) / 2)
    lsm3, lem3, lbm3 = cc7.leg_unit_jet(dsm, 3), cc7.leg_unit_jet(dem, 3), cc7.leg_unit_jet(dbm, 3)
    lsB4, leB4, lbB4 = cc7.leg_unit_jet(dsB, 4), cc7.leg_unit_jet(deB, 4), cc7.leg_unit_jet(dbB, 4)
    js = cc7._iso_dir_jet(dsm, hsa, dem, z, a1, a2, a3, a4, a5, a5m, 3, (0, 1, 2, 3), lsm3, lem3, lbm3, cleared=True)
    je = cc7._iso_dir_jet(dsm, z, dem, hea, a1, a2, a3, a4, a5, a5m, 3, (1, 2, 3), lsm3, lem3, lbm3, cleared=True)
    jpp = cc7._iso_dir_jet(dsm, hsa, dem, hea, a1, a2, a3, a4, a5, a5m, 3, (2, 3), lsm3, lem3, lbm3, cleared=True)
    jpm = cc7._iso_dir_jet(dsm, hsa, dem, -hea, a1, a2, a3, a4, a5, a5m, 3, (2, 3), lsm3, lem3, lbm3, cleared=True)
    qr4 = cc7._iso_dir_jet(dsB, (-hsa).union(hsa), deB, (-hea).union(hea), a1, a2, a3, a4, a5, a5m, 4, 4, lsB4, leB4, lbB4, cleared=True)
    for usq, ueq in ((Fraction(1), Fraction(-1)), (Fraction(-3, 5), Fraction(4, 5)), (Fraction(1, 2), Fraction(1, 3))):
        us, ue = arb_q(usq), arb_q(ueq)
        dsp, dep = dsm + hsa * us, dem + hea * ue
        qp = cc7._iso_dir_jet(dsp, z, dep, z, a1, a2, a3, a4, a5, a5m, 0, 0,
                              [cc7.leg_polys(dsp)], [cc7.leg_polys(dep)], [cc7.leg_polys((dsp + dep) / 2)], cleared=True)
        for j in range(3):
            c11 = (jpp[2][j] - jpm[2][j]) / 2
            c12 = (jpp[3][j] + jpm[3][j]) / 2 - js[3][j]
            c21 = (jpp[3][j] - jpm[3][j]) / 2 - je[3][j]
            enc = (js[0][j] + us * js[1][j] + ue * je[1][j]
                   + us * us * js[2][j] + us * ue * c11 + ue * ue * je[2][j]
                   + (us ** 3) * js[3][j] + us * us * ue * c21 + us * ue * ue * c12 + (ue ** 3) * je[3][j]
                   + qr4[j])
            require(enc.contains(qp[j]), f"order-4 iso containment j={j} ({usq},{ueq})")
    # Also check order-3 bidegree odd-sector C_k Taylor enclosure on the same box.
    dbx = cc7._make_mixed_box((s0q, s1q, e0q, e1q), a1, a2, a3, a4, a5, a5m)
    cc7._ensure_odd(dbx, a3, a4, a5m)
    for usq, ueq in ((Fraction(1), Fraction(-1)), (Fraction(-3, 5), Fraction(4, 5)), (Fraction(1, 2), Fraction(1, 3))):
        us, ue = arb_q(usq), arb_q(ueq)
        dsp, dep = dbx["ds_m"] + dbx["hs"] * us, dbx["de_m"] + dbx["he"] * ue
        dlp, dbp = dsp - dep, (dsp + dep) / 2
        Gdd_p, Gm_p = cc7._casimir_pair_unit_jet(dlp, 0)
        Bm_p = cc7._B_unit_jet(dlp, 0)
        cdd_ex = cc7.build_Ck_from_unit(Gdd_p, cc7.B_eq, [cc7.leg_polys(dbp)], z, z, a3, None, 0)
        cm_ex = cc7.build_Ck_from_unit(Gm_p, Bm_p, [cc7.leg_polys(dsp)], z, z, a4, a5m, 0)
        ud = (dbx["hs"] * us - dbx["he"] * ue) / dbx["hdel"]
        ub = (dbx["hs"] * us + dbx["he"] * ue) / (2 * dbx["hb"])
        for tag, ex, ug in (("Cdd", cdd_ex, ub), ("Cm", cm_ex, us)):
            for k in range(cc7.cap):
                for idx in range(len(ex[k])):
                    enc = (dbx[tag + "_0"][k][idx] + us * dbx[tag + "_s"][k][idx]
                           + ue * dbx[tag + "_e"][k][idx]
                           + us * us * dbx[tag + "_ss"][k][idx]
                           + ue * ue * dbx[tag + "_ee"][k][idx]
                           + us * ue * dbx[tag + "_se"][k][idx])
                    for p in range(4):
                        enc = enc + (ud ** (3 - p)) * (ug ** p) * dbx[tag + "_r3"][p][k][idx]
                    require(enc.overlaps(ex[k][idx]) and ball_width(ex[k][idx]) < tol_iso,
                            f"order-3 odd containment {tag} k={k} idx={idx}")


# ============================================================================
# Stage 4: Exact rational stratified coverage & claim verification
# ============================================================================

def _strat_pts(coords, lo, hi, open_lo=False, open_hi=False):
    """Return one exact representative per 0D vertex and 1D open interval
    of the partition of [lo, hi] (or (lo, hi], etc.) induced by coords."""
    cs = sorted({lo, hi} | {c for c in coords if lo <= c <= hi})
    pts = []
    if not open_lo:
        pts.append(cs[0])
    for i in range(len(cs) - 1):
        pts.append((cs[i] + cs[i + 1]) / 2)
        if i + 1 < len(cs) - 1 or not open_hi:
            pts.append(cs[i + 1])
    return pts


def _merge_closed(ivs):
    if not ivs:
        return []
    s = sorted(ivs)
    out = [list(s[0])]
    for a, b in s[1:]:
        if a <= out[-1][1]:
            if b > out[-1][1]:
                out[-1][1] = b
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def _check_n2_coverage(n2_tiles):
    S0, S1 = Fraction(1001, 2000), Fraction(11, 10)
    E0, E1 = Fraction(1, 2), Fraction(3)
    IS0, IS1 = Fraction(1019, 2000), Fraction(263, 500)
    IE0, IE1 = Fraction(63, 50), Fraction(37, 25)
    rects = [(_parse_q(t["ds"][0]), _parse_q(t["ds"][1]),
              _parse_q(t["de"][0]), _parse_q(t["de"][1])) for t in n2_tiles]
    xs = _strat_pts([IS0, IS1] + [r[0] for r in rects] + [r[1] for r in rects], S0, S1)
    ys = _strat_pts([IE0, IE1] + [r[2] for r in rects] + [r[3] for r in rects], E0, E1, open_lo=True)
    checked = 0
    for x in xs:
        require(any(a <= x <= b and d == E1 for (a, b, c, d) in rects),
                f"n2 missing gap tile at ds={x}")
        for y in ys:
            if IS0 < x < IS1 and IE0 < y < IE1:
                continue
            require(any(a <= x <= b and c <= y <= d for (a, b, c, d) in rects),
                    f"n2 uncovered stratum ({x}, {y})")
            checked += 1
    return checked, len(xs)


def _check_eeee_coverage(eeee_tiles, lo, hi, u_max):
    ivs = [(_parse_q(t["ds"][0]), _parse_q(t["ds"][1]))
           for t in eeee_tiles if _parse_q(t["p_bound"]) <= u_max]
    pts = _strat_pts([a for a, _ in ivs] + [b for _, b in ivs], lo, hi)
    for x in pts:
        require(any(a <= x <= b for a, b in ivs), f"eeee uncovered de={x} for U<={u_max}")
    return len(pts)


def _check_box_ope_coverage(box, eeee_tiles, excl_tiles, sse_tiles, mixed_tiles, claim):
    """Exact stratified coverage on closed rectangle box = (S0, S1, E0, E1).
    Every open cell, open edge, and vertex is checked in exact Fraction.
    """
    S0, S1, E0, E1 = box
    ee = [(_parse_q(t["ds"][0]), _parse_q(t["ds"][1]), _parse_q(t["p_bound"])) for t in eeee_tiles]
    ex = [(_parse_q(t["ds"][0]), _parse_q(t["ds"][1]),
           _parse_q(t["de"][0]), _parse_q(t["de"][1])) for t in excl_tiles]
    slo = [(_parse_q(t["ds"][0]), _parse_q(t["ds"][1]),
            _parse_q(t["de"][0]), _parse_q(t["de"][1]), _parse_q(t["p_bound"]))
           for t in sse_tiles if t["mode"] == "lower"]
    shi = [(_parse_q(t["ds"][0]), _parse_q(t["ds"][1]),
            _parse_q(t["de"][0]), _parse_q(t["de"][1]), _parse_q(t["p_bound"]))
           for t in sse_tiles if t["mode"] == "upper"]
    mx = []
    for t in mixed_tiles:
        rs = t["r_spec"]
        require(rs[0] == "interval", f"unexpected r_spec {rs[0]}")
        mx.append((_parse_q(t["ds"][0]), _parse_q(t["ds"][1]),
                   _parse_q(t["de"][0]), _parse_q(t["de"][1]),
                   _parse_q(rs[1]), _parse_q(rs[2])))
    xc, yc = [], []
    for a, b, _ in ee:
        yc.extend((a, b))
    for r in ex:
        xc.extend((r[0], r[1])); yc.extend((r[2], r[3]))
    for r in slo + shi:
        xc.extend((r[0], r[1])); yc.extend((r[2], r[3]))
    for r in mx:
        xc.extend((r[0], r[1])); yc.extend((r[2], r[3]))
    xs = _strat_pts(xc, S0, S1)
    ys = _strat_pts(yc, E0, E1)

    P_LO = _parse_q(claim["p_sse_lo"])
    P_HI = _parse_q(claim["p_sse_hi"])
    R_LO = _parse_q(claim["r_lo"])
    R_HI = _parse_q(claim["r_hi"])
    E_LO_SQ = _parse_q(claim["p_eee_lo"])
    E_HI_SQ = _parse_q(claim["p_eee_hi"])
    require(P_LO > 0 and P_LO < P_HI and R_LO > 0 and R_LO < R_HI and E_LO_SQ > 0 and E_LO_SQ < E_HI_SQ,
            "invalid claim ordering")

    n_tot = 0
    n_ex_s = 0
    n_ex_m = 0
    n_surv = 0
    for x in xs:
        ex_x = [(c, d) for (a, b, c, d) in ex if a <= x <= b]
        slo_x = [(c, d, p) for (a, b, c, d, p) in slo if a <= x <= b]
        shi_x = [(c, d, p) for (a, b, c, d, p) in shi if a <= x <= b]
        mx_x = [(c, d, r0, r1) for (a, b, c, d, r0, r1) in mx if a <= x <= b]
        for y in ys:
            n_tot += 1
            if any(c <= y <= d for (c, d) in ex_x):
                n_ex_s += 1
                continue
            u_list = [u for (c, d, u) in ee if c <= y <= d]
            l_list = [p for (c, d, p) in slo_x if c <= y <= d]
            require(len(u_list) > 0, f"missing eeee at ({x}, {y})")
            require(len(l_list) > 0, f"missing sse lower at ({x}, {y})")
            U = min(u_list)
            p_lo = max(l_list)
            require(p_lo > 0, f"non-positive sse lower at ({x}, {y})")
            # Choose exact rational R_cap with U <= R_cap^2 * p_lo (so |r| < R_cap).
            R_cap = Fraction(20) if U <= Fraction(400) * p_lo else Fraction(25)
            require(U <= R_cap * R_cap * p_lo, f"R_cap violated at ({x}, {y}): U={U}, p_lo={p_lo}")
            merged = _merge_closed([(r0, r1) for (c, d, r0, r1) in mx_x if c <= y <= d])
            # Check if [-R_cap, R_cap] is wholly covered by one merged interval.
            if any(a <= -R_cap and R_cap <= b for (a, b) in merged):
                n_ex_m += 1
                continue
            # Otherwise find the merged interval covering -R_cap and the one covering +R_cap.
            left = [b for (a, b) in merged if a <= -R_cap and b >= -R_cap]
            right = [a for (a, b) in merged if a <= R_cap and b >= R_cap]
            require(len(left) == 1 and len(right) == 1,
                    f"uncovered r-wing at ({x}, {y}): R_cap={R_cap}, merged={merged}")
            r_lo = left[0]
            r_hi = right[0]
            require(r_lo > 0 and r_lo < r_hi, f"invalid surviving r at ({x}, {y}): ({r_lo}, {r_hi})")
            h_list = [p for (c, d, p) in shi_x if c <= y <= d]
            require(len(h_list) > 0, f"missing sse upper at ({x}, {y})")
            p_hi = min(h_list)
            require(p_lo >= P_LO, f"p_lo {p_lo} < {P_LO} at ({x}, {y})")
            require(p_hi <= P_HI, f"p_hi {p_hi} > {P_HI} at ({x}, {y})")
            require(r_lo >= R_LO, f"r_lo {r_lo} < {R_LO} at ({x}, {y})")
            require(r_hi <= R_HI, f"r_hi {r_hi} > {R_HI} at ({x}, {y})")
            require(r_lo * r_lo * p_lo >= E_LO_SQ, f"p_eee_lo gap at ({x}, {y})")
            require(r_hi * r_hi * p_hi <= E_HI_SQ, f"p_eee_hi gap at ({x}, {y})")
            n_surv += 1

    # Verify outward-rounded decimal bounds by exact rational squaring (strict or equal,
    # preserving strictness of the underlying open interval).
    s_dlo = _parse_dec(claim["lam_sse_dec_lo"])
    s_dhi = _parse_dec(claim["lam_sse_dec_hi"])
    e_dlo = _parse_dec(claim["lam_eee_dec_lo"])
    e_dhi = _parse_dec(claim["lam_eee_dec_hi"])
    require(s_dlo > 0 and s_dlo * s_dlo <= P_LO, "lam_sse_dec_lo not outward")
    require(s_dhi > 0 and s_dhi * s_dhi >= P_HI, "lam_sse_dec_hi not outward")
    require(e_dlo > 0 and e_dlo * e_dlo <= E_LO_SQ, "lam_eee_dec_lo not outward")
    require(e_dhi > 0 and e_dhi * e_dhi >= E_HI_SQ, "lam_eee_dec_hi not outward")
    # Sanity: Chang et al. (2025) Table 1 central values lie strictly inside.
    c_sse = Fraction("1.05185373")
    c_eee = Fraction("1.53244304")
    require(P_LO < c_sse * c_sse < P_HI, "Chang 2025 lam_sse outside claim")
    require(E_LO_SQ < c_eee * c_eee < E_HI_SQ, "Chang 2025 lam_eee outside claim")
    require(R_LO < c_eee / c_sse < R_HI, "Chang 2025 r outside claim")
    return n_tot, n_ex_s, n_ex_m, n_surv


def _check_width_ratios(claims):
    """Verify every quoted width-reduction ratio in exact Fraction (and 120-bit arb for sqrt)."""
    expected = {
        "R_Reeh_p_sse_vs_4312_T0": ("linear", "R_Reeh", Fraction(43, 50), Fraction(79, 50)),
        "R_Reeh_lam_sse_vs_4312_T0": ("sqrt", "R_Reeh", Fraction(43, 50), Fraction(79, 50)),
        "R_6652_p_sse_vs_4312_T1": ("linear", "R_6652", Fraction(43, 50), Fraction(36, 25)),
        "R_6652_lam_sse_vs_4312_T1": ("sqrt", "R_6652", Fraction(43, 50), Fraction(36, 25)),
        "R_bench_p_sse_vs_4312_T1": ("linear", "R_bench", Fraction(49, 50), Fraction(113, 100)),
        "R_bench_lam_sse_vs_4312_T1": ("sqrt", "R_bench", Fraction(49, 50), Fraction(113, 100)),
        "R_bench_p_sse_vs_CP_L11": ("linear", "R_bench", Fraction(109451, 100000), Fraction(111457, 100000)),
    }
    entries = claims.get("width_ratios", [])
    seen = set()
    ctx.prec = 120
    for entry in entries:
        name = entry["name"]
        require(name in expected and name not in seen, f"unexpected/duplicate ratio: {name}")
        seen.add(name)
        exp_kind, box_name, exp_oa, exp_ob = expected[name]
        kind = entry["kind"]
        require(kind == exp_kind, f"ratio {name} kind mismatch")
        oa, ob = _parse_q(entry["old"][0]), _parse_q(entry["old"][1])
        na, nb = _parse_q(entry["new"][0]), _parse_q(entry["new"][1])
        require(oa == exp_oa and ob == exp_ob, f"ratio {name} old mismatch")
        require(na == _parse_q(claims[box_name]["p_sse_lo"])
                and nb == _parse_q(claims[box_name]["p_sse_hi"]),
                f"ratio {name} new mismatch vs {box_name}")
        require(0 < oa < ob and 0 < na < nb, f"ratio {name} bad ordering")
        lo_q, hi_q = _parse_dec(entry["lo"]), _parse_dec(entry["hi"])
        if kind == "linear":
            rat_q = (ob - oa) / (nb - na)
            require(lo_q <= rat_q <= hi_q,
                    f"ratio {name} out of [{entry['lo']}, {entry['hi']}]: {rat_q}")
        elif kind == "sqrt":
            ow = arb_q(ob).sqrt() - arb_q(oa).sqrt()
            nw = arb_q(nb).sqrt() - arb_q(na).sqrt()
            rat = ow / nw
            require(rat >= arb_q(lo_q) and rat <= arb_q(hi_q),
                    f"ratio {name} out of [{entry['lo']}, {entry['hi']}]: {rat}")
        else:
            raise RuntimeError(f"unknown ratio kind: {kind}")
    require(seen == set(expected.keys()), "missing expected width ratio")
    return len(entries)


# ============================================================================
# Stage 3 & Stage 5: Driver
# ============================================================================

def _parse_rspec(rs):
    require(isinstance(rs, list) and len(rs) == 3 and rs[0] == "interval", f"bad r_spec: {rs}")
    r0, r1 = _parse_q(rs[1]), _parse_q(rs[2])
    require(r0 <= r1, f"inverted r_spec: {rs}")
    return ("interval", r0, r1)


def _expect_rejected(label, fn):
    rejected = False
    try:
        res = fn()
        if res is False:
            rejected = True
    except RuntimeError:
        rejected = True
    require(rejected, f"negative control was NOT rejected: {label}")
    print(f"  [neg] {label}: REJECTED")


def main():
    with open(CERT_FILENAME, "rb") as fh:
        raw = fh.read()
    data, digest = load_certificates_bytes(raw, EXPECTED_CERT_SHA256)
    print(f"PC-10886 Block N6 Offline Verifier (python-flint {flint.__version__})")
    print(f"Stage 0: {CERT_FILENAME} bytes={len(raw)} sha256={digest} PASS")

    P3, P4 = verify_stage1()
    print(f"Stage 1: exact-Fraction algebra PASS | P3={[str(c) for c in P3]} | P4={[str(c) for c in P4]}")

    ctxs = {
        7: CertContext(7, prec=180, N_rad=36),
        9: CertContext(9, prec=200, N_rad=44),
        11: CertContext(11, prec=260, N_rad=52),
        13: CertContext(13, prec=280, N_rad=56),
    }

    verify_stage2(ctxs[7])
    print("Stage 2: independent arb calibrations (2a-2i) PASS")

    print("Stage 3: certifying integer-functional tiles")
    sec_counts = {}
    sec_leaves = {}

    def run_single_sec(sec, spin2_gap=None):
        tiles = data[sec]
        tot_lv = 0
        for t in tiles:
            cc = ctxs[t["lam"]]
            mode = t["mode"]
            same_ext = bool(t.get("same_ext", False))
            ds0, ds1 = _parse_q(t["ds"][0]), _parse_q(t["ds"][1])
            de0 = _parse_q(t["de"][0]) if "de" in t else None
            de1 = _parse_q(t["de"][1]) if "de" in t else None
            pb = _parse_q(t["p_bound"]) if "p_bound" in t else None
            ok, st = cc.certify_single_tile(
                t["alpha"], ds0, ds1, mode=mode, de_lo=de0, de_hi=de1,
                p_bound=pb, same_ext=same_ext, L_star=t["L_star"],
                spin2_gap=spin2_gap, scalar_gap=Fraction(3),
                order=2, max_boxes=2000)
            require(ok, f"tile {t['id']} ({sec}) not certified: {st}")
            lv = sum(st.values())
            tot_lv += lv
            print(f"  [{sec}] {t['id']} L={t['lam']} Ls={t['L_star']} mode={mode} leaves={lv} PASS", flush=True)
        sec_counts[sec] = len(tiles)
        sec_leaves[sec] = tot_lv
        print(f"  Summary {sec}: {len(tiles)} tiles, {tot_lv} leaves PASS", flush=True)

    def run_mixed_sec(sec):
        tiles = data[sec]
        tot_lv = 0
        for t in tiles:
            cc = ctxs[t["lam"]]
            ds0, ds1 = _parse_q(t["ds"][0]), _parse_q(t["ds"][1])
            de0, de1 = _parse_q(t["de"][0]), _parse_q(t["de"][1])
            rspec = _parse_rspec(t["r_spec"])
            ok, st = cc.certify_mixed_tile(
                t["alpha"], ds0, ds1, de0, de1, rspec,
                L_star=t["L_star"], spin2_gap=None,
                order=2, max_boxes=2000)
            require(ok, f"tile {t['id']} ({sec}) not certified: {st}")
            lv = sum(v for k, v in st.items() if k != "n_boxes")
            tot_lv += lv
            print(f"  [{sec}] {t['id']} L={t['lam']} Ls={t['L_star']} r=[{t['r_spec'][1]},{t['r_spec'][2]}] leaves={lv} PASS", flush=True)
        sec_counts[sec] = len(tiles)
        sec_leaves[sec] = tot_lv
        print(f"  Summary {sec}: {len(tiles)} tiles, {tot_lv} leaves PASS", flush=True)

    run_single_sec("eeee", spin2_gap=None)
    run_single_sec("ssss_excl", spin2_gap=None)
    run_single_sec("ssss_sse", spin2_gap=None)
    run_mixed_sec("mixed_reeh")
    run_single_sec("bench_sse", spin2_gap=None)
    run_mixed_sec("bench_mixed")
    run_single_sec("n2_6652", spin2_gap=Fraction(11, 2))

    # Stage 4: exact stratified coverage and claim checks
    print("Stage 4: exact rational stratified coverage and claims")
    claims = data["claims"]
    ne1 = _check_eeee_coverage(data["eeee"], Fraction(123, 100), Fraction(3, 2), Fraction(400))
    ne2 = _check_eeee_coverage(data["eeee"], Fraction(3, 2), Fraction(31, 20), Fraction(625))
    print(f"  eeee [123/100, 3/2] (<400): {ne1} strata; [3/2, 31/20] (<625): {ne2} strata PASS")

    n2_chk, n2_gap = _check_n2_coverage(data["n2_6652"])
    print(f"  n2_6652 [1001/2000, 11/10] x (1/2, 3] \\ R_6652^o: {n2_chk} strata, {n2_gap} gap strata PASS")

    boxes = [
        ("R_Reeh", (Fraction(1011, 2000), Fraction(27, 50), Fraction(123, 100), Fraction(31, 20)),
         data["ssss_sse"], data["mixed_reeh"]),
        ("R_6652", (Fraction(1019, 2000), Fraction(263, 500), Fraction(63, 50), Fraction(37, 25)),
         data["ssss_sse"], data["mixed_reeh"]),
        ("R_bench", (Fraction(259, 500), Fraction(5183, 10000), Fraction(353, 250), Fraction(14133, 10000)),
         data["bench_sse"], data["bench_mixed"]),
    ]
    cov_stats = {}
    for name, bx, sse_t, mx_t in boxes:
        cl = claims[name]
        nt, nes, nem, ns = _check_box_ope_coverage(bx, data["eeee"], data["ssss_excl"], sse_t, mx_t, cl)
        cov_stats[name] = {"total": nt, "excl_single": nes, "excl_mixed": nem, "surviving": ns}
        print(f"  {name}: strata={nt} (excl_single={nes}, excl_mixed={nem}, surviving={ns}) "
              f"p_sse=({cl['p_sse_lo']},{cl['p_sse_hi']}) r=({cl['r_lo']},{cl['r_hi']}) "
              f"p_eee=({cl['p_eee_lo']},{cl['p_eee_hi']}) "
              f"lam_sse=({cl['lam_sse_dec_lo']},{cl['lam_sse_dec_hi']}) "
              f"lam_eee=({cl['lam_eee_dec_lo']},{cl['lam_eee_dec_hi']}) PASS")

    nr = _check_width_ratios(claims)
    print(f"  width_ratios: {nr} checked PASS")

    # Stage 5: fail-closed negative controls
    print("Stage 5: negative-control and tamper checks")
    bm0 = data["bench_mixed"][0]
    bs0 = data["bench_sse"][0]
    rb_s0, rb_s1 = Fraction(259, 500), Fraction(5183, 10000)
    rb_e0, rb_e1 = Fraction(353, 250), Fraction(14133, 10000)
    _expect_rejected("tampered_sha256", lambda: load_certificates_bytes(raw + b" ", EXPECTED_CERT_SHA256))
    _expect_rejected("json_float_token", lambda: json.loads(
        '{"x": 1.5}', parse_float=_reject_json_float, parse_constant=_reject_json_const))
    _expect_rejected("sign_flipped_mixed_alpha", lambda: ctxs[bm0["lam"]].certify_mixed_tile(
        [-x for x in bm0["alpha"]], rb_s0, rb_s1, rb_e0, rb_e1, _parse_rspec(bm0["r_spec"]),
        L_star=bm0["L_star"], max_boxes=16)[0])
    _expect_rejected("ising_ratio_r_14569_10000_on_R_bench", lambda: ctxs[bm0["lam"]].certify_mixed_tile(
        bm0["alpha"], rb_s0, rb_s1, rb_e0, rb_e1,
        ("interval", Fraction(14569, 10000), Fraction(14569, 10000)),
        L_star=bm0["L_star"], max_boxes=16)[0])
    _expect_rejected("sign_flipped_single_alpha", lambda: ctxs[bs0["lam"]].certify_single_tile(
        [-x for x in bs0["alpha"]], rb_s0, rb_s1, mode=bs0["mode"],
        de_lo=rb_e0, de_hi=rb_e1, p_bound=_parse_q(bs0["p_bound"]),
        L_star=bs0["L_star"], max_boxes=16)[0])
    _expect_rejected("ising_p_sse_11064_10000_on_R_bench", lambda: ctxs[bs0["lam"]].certify_single_tile(
        bs0["alpha"], rb_s0, rb_s1, mode=bs0["mode"],
        de_lo=rb_e0, de_hi=rb_e1, p_bound=Fraction(11064, 10000),
        L_star=bs0["L_star"], max_boxes=16)[0])
    _expect_rejected("missing_eeee_tile_gap", lambda: _check_eeee_coverage(
        data["eeee"][1:], Fraction(123, 100), Fraction(3, 2), Fraction(400)))
    _expect_rejected("missing_n2_tile_gap", lambda: _check_n2_coverage(data["n2_6652"][1:]))
    _expect_rejected("missing_bench_mixed_tile_gap", lambda: _check_box_ope_coverage(
        (rb_s0, rb_s1, rb_e0, rb_e1), data["eeee"], data["ssss_excl"],
        data["bench_sse"], data["bench_mixed"][1:], claims["R_bench"]))

    tot_tiles = sum(sec_counts.values())
    tot_leaves = sum(sec_leaves.values())
    print("VERDICT: ALL CHECKS PASSED")
    summary = {
        "status": "PASS",
        "problem": "PC-10886",
        "block": "N6",
        "cert_sha256": digest,
        "total_tiles": tot_tiles,
        "total_leaves": tot_leaves,
        "tiles_by_section": sec_counts,
        "leaves_by_section": sec_leaves,
        "coverage": cov_stats,
        "n2_strata": n2_chk,
        "width_ratios_checked": nr,
        "negative_controls_rejected": 9,
    }
    print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
