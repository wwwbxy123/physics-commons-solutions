#!/usr/bin/env python3
"""Standalone exact verifier for PC-6348 (pure Python 3.10+ standard library).

Verifies, using only exact integer and rational arithmetic (fractions.Fraction)
plus rigorously bounded rational intervals for ln and sqrt (zero floats, zero
external packages, zero randomness, zero I/O or network calls):

  Part 1: Exact rational Stinespring isometry V (72 x 6), six Kraus operators
          K_0..K_4, K_e (12 x 6), 72 x 72 Choi matrix J_Phi, exact action of
          Phi and Phi^c on all 36 matrix units, injectivity of Phi, and the
          Remark 2 anti-degrading identity A o E^c = E on all 25 matrix units
          of H_0 for the Corollary 2 channel Phi_{5, delta, r}.
  Part 2: All exact rational and integer inequalities in Theorem 1 and
          Corollary 2 (conditions (3)-(4), Lemma 4 Markov/union bounds,
          49^7 > 2^16 * 10^7, 13/700 > 1/60, n >= 360 threshold, and the
          binomial bound 2 * 2^m >= m^2 + m + 2), plus certified rational
          interval enclosures for I_c(Phi, rho_1), 1 + 2*delta*log_2(5), and
          h_2(49/100).
  Part 3: Exact matrix-level consistency checks of:
          - Lemma 3(1) sector-pinching identity on n = 2 for d = 2 and d = 5;
          - Lemma 5(a) 4-step resolvent identity on noncommuting 3 x 3 matrices
            and Lemma 5(b) parallelogram identity on non-Hermitian matrices;
          - Lemma 5(c)-(d) scalar c_BKM bounds and Lemma 1(f) scalar entropy
            bounds on a deterministic grid of rational inputs;
          - Lemma 6 Schmidt-rank RLD bound, 2 x 2 Schur complement,
            Omega |v_0> = |v_0>, and Tr(Omega) <= (1 - delta + delta*d^2)^k
            on product, GHZ, W, maximally entangled, and asymmetric entangled
            exact rational states for (d, k) in {(2,1),(2,2),(2,3),(3,2),(5,1),(5,2)};
          - Section 8 environment test operator W_1 orthogonality and
            Tr(W_1^dag Z_E) = (1 - delta)^k on d = 5, n = 2 for s = (0, 0)
            and s = (0, 1).
  Part 4: Certified m = 1 vs m = 2 BKM curvature reversal and strict
          two-copy coherent-information gain I_c(Phi^{otimes 2}, rho_0^{otimes 2}
          + t (Z^{otimes 2} + (Z^dag)^{otimes 2})) > 2 I_c(Phi, rho_0) for the
          illustrative family member Phi_{2, 1/5, 3/5} at an explicit rational
          diagonal anchor rho_0, plus boundary/negative-control checks.

Usage:
  python3 -I -B verify.py
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product


def require(cond: bool, msg: str) -> None:
    """Raise RuntimeError if a verification condition does not hold."""
    if cond is not True:
        raise RuntimeError(f"Verification error: {msg}")


# ---------------------------------------------------------------------------
# Rigorous rational interval helpers (ln, log2, sqrt)
# ---------------------------------------------------------------------------

def _atanh_bounds(z: Fraction, terms: int) -> tuple[Fraction, Fraction]:
    """Return (lo, hi) with lo <= atanh(z) <= hi for |z| < 1 (exact Fraction).

    Uses atanh(z) = sum_{k=0}^{terms-1} z^{2k+1}/(2k+1) + R, where for
    |z| < 1, |R| <= |z|^{2*terms+1} / ((2*terms+1) * (1 - z^2)).
    """
    require(terms >= 1, "terms must be >= 1")
    az = -z if z < 0 else z
    require(az < 1, "atanh requires |z| < 1")
    z2 = z * z
    p = z
    s = Fraction(0)
    for k in range(terms):
        s += p / (2 * k + 1)
        p *= z2
    ap = -p if p < 0 else p
    rem = ap / ((2 * terms + 1) * (Fraction(1) - z2))
    return s - rem, s + rem


def _round_down(q: Fraction, bits: int) -> Fraction:
    scale = 1 << bits
    return Fraction((q.numerator * scale) // q.denominator, scale)


def _round_up(q: Fraction, bits: int) -> Fraction:
    scale = 1 << bits
    return Fraction(-((-q.numerator * scale) // q.denominator), scale)


def _ln2_bounds(bits: int = 120) -> tuple[Fraction, Fraction]:
    # ln(2) = 2 * atanh(1/3); |z|^2 = 1/9, 45 terms gives error < 9^{-45} < 2^{-142}.
    terms = (bits // 3) + 8
    lo, hi = _atanh_bounds(Fraction(1, 3), terms)
    return _round_down(2 * lo, bits), _round_up(2 * hi, bits)


LN2_LO, LN2_HI = _ln2_bounds(128)


def ln_bounds(x: Fraction, bits: int = 100) -> tuple[Fraction, Fraction]:
    """Return (lo, hi) with lo <= ln(x) <= hi for any rational x > 0."""
    require(x > 0, "ln requires x > 0")
    # Factor x = 2^e * y with 1 <= y < 2, so z = (y - 1)/(y + 1) in [0, 1/3).
    e = x.numerator.bit_length() - x.denominator.bit_length()
    if e >= 0:
        y = x / (1 << e)
    else:
        y = x * (1 << (-e))
    while y < 1:
        y *= 2
        e -= 1
    while y >= 2:
        y = y / 2
        e += 1
    require(Fraction(1) <= y < Fraction(2), "range reduction invariant")
    z = (y - 1) / (y + 1)
    # 0 <= z < 1/3, so z^2 < 1/9 < 2^{-3}.
    # Round z to a narrow dyadic box to keep denominators small.
    zlo = _round_down(z, bits + 16)
    zhi = _round_up(z, bits + 16)
    if zlo < 0:
        zlo = Fraction(0)
    require(zhi < Fraction(1, 2), "zhi < 1/2")
    terms = (bits // 3) + 10
    alo, _ = _atanh_bounds(zlo, terms)
    _, ahi = _atanh_bounds(zhi, terms)
    ylo = 2 * alo
    yhi = 2 * ahi
    if e >= 0:
        lo = e * LN2_LO + ylo
        hi = e * LN2_HI + yhi
    else:
        lo = e * LN2_HI + ylo
        hi = e * LN2_LO + yhi
    return _round_down(lo, bits), _round_up(hi, bits)


def _isqrt_floor(n: int) -> int:
    """Exact integer floor(sqrt(n)) for n >= 0 (pure int, no math import)."""
    require(n >= 0, "isqrt requires n >= 0")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            require(x * x <= n < (x + 1) * (x + 1), "isqrt invariant")
            return x
        x = y


def sqrt_bounds(x: Fraction, bits: int = 100) -> tuple[Fraction, Fraction]:
    """Return (lo, hi) with 0 <= lo <= sqrt(x) <= hi for rational x >= 0."""
    require(x >= 0, "sqrt requires x >= 0")
    if x == 0:
        return Fraction(0), Fraction(0)
    scale = 1 << bits
    scale2 = scale * scale
    n_lo = (x.numerator * scale2) // x.denominator
    n_hi = -((-x.numerator * scale2) // x.denominator)
    r_lo = _isqrt_floor(n_lo)
    r_hi = _isqrt_floor(n_hi)
    if r_hi * r_hi < n_hi:
        r_hi += 1
    lo = Fraction(r_lo, scale)
    hi = Fraction(r_hi, scale)
    require(lo * lo <= x <= hi * hi, "sqrt enclosure invariant")
    return lo, hi


def iv_mul(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    prods = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(prods), max(prods)


def iv_div_pos(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    require(b[0] > 0, "iv_div_pos requires strictly positive denominator")
    return iv_mul(a, (Fraction(1) / b[1], Fraction(1) / b[0]))


def log2_bounds(x: Fraction, bits: int = 100) -> tuple[Fraction, Fraction]:
    lo, hi = iv_div_pos(ln_bounds(x, bits), (LN2_LO, LN2_HI))
    return _round_down(lo, bits), _round_up(hi, bits)


def eta_bounds(x: Fraction, bits: int = 100) -> tuple[Fraction, Fraction]:
    """Return (lo, hi) enclosing eta(x) = -x * log_2(x) for x >= 0."""
    require(x >= 0, "eta requires x >= 0")
    if x == 0:
        return Fraction(0), Fraction(0)
    llo, lhi = log2_bounds(x, bits)
    return _round_down(-x * lhi, bits), _round_up(-x * llo, bits)


def eta_iv_bounds(xlo: Fraction, xhi: Fraction, bits: int = 100) -> tuple[Fraction, Fraction]:
    """Return (lo, hi) enclosing eta(x) for all x in [xlo, xhi] with xlo > 0."""
    require(Fraction(0) < xlo <= xhi, "eta_iv requires 0 < xlo <= xhi")
    # ln is strictly increasing, so log2(x) in [log2_lo(xlo), log2_hi(xhi)].
    llo, _ = log2_bounds(xlo, bits)
    _, lhi = log2_bounds(xhi, bits)
    lo, hi = iv_mul((xlo, xhi), (-lhi, -llo))
    return _round_down(lo, bits), _round_up(hi, bits)


def h2_bounds(x: Fraction, bits: int = 100) -> tuple[Fraction, Fraction]:
    require(Fraction(0) <= x <= Fraction(1), "h2 requires x in [0, 1]")
    a0, a1 = eta_bounds(x, bits)
    b0, b1 = eta_bounds(Fraction(1) - x, bits)
    return a0 + b0, a1 + b1


def fmt_dec(q: Fraction, digits: int, up: bool) -> str:
    """Format a nonnegative rational as a directed-rounded decimal string."""
    require(q >= 0, "fmt_dec expects q >= 0")
    scale = 10 ** digits
    if up:
        n = -((-q.numerator * scale) // q.denominator)
    else:
        n = (q.numerator * scale) // q.denominator
    whole, frac = divmod(n, scale)
    return f"{whole}.{frac:0{digits}d}"


# ---------------------------------------------------------------------------
# Exact rational matrix helpers
# ---------------------------------------------------------------------------

Mat = list[list[Fraction]]


def mat_zeros(r: int, c: int) -> Mat:
    z = Fraction(0)
    return [[z] * c for _ in range(r)]


def mat_eye(n: int) -> Mat:
    m = mat_zeros(n, n)
    for i in range(n):
        m[i][i] = Fraction(1)
    return m


def mat_T(a: Mat) -> Mat:
    r, c = len(a), len(a[0])
    return [[a[i][j] for i in range(r)] for j in range(c)]


def mat_add(a: Mat, b: Mat, sb: Fraction = Fraction(1)) -> Mat:
    r, c = len(a), len(a[0])
    return [[a[i][j] + sb * b[i][j] for j in range(c)] for i in range(r)]


def mat_scale(a: Mat, s: Fraction) -> Mat:
    return [[s * x for x in row] for row in a]


def mat_mul(a: Mat, b: Mat) -> Mat:
    r, k, c = len(a), len(a[0]), len(b[0])
    require(len(b) == k, "mat_mul shape mismatch")
    out = mat_zeros(r, c)
    for i in range(r):
        ai = a[i]
        oi = out[i]
        for t in range(k):
            v = ai[t]
            if v:
                bt = b[t]
                for j in range(c):
                    if bt[j]:
                        oi[j] += v * bt[j]
    return out


def mat_tr(a: Mat) -> Fraction:
    return sum((a[i][i] for i in range(len(a))), Fraction(0))


def mat_inv(a: Mat) -> Mat:
    """Exact Gauss-Jordan inverse of a square rational matrix."""
    n = len(a)
    aug = [list(a[i]) + [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = -1
        for row in range(col, n):
            if aug[row][col] != 0:
                piv = row
                break
        require(piv >= 0, "singular matrix in mat_inv")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for row in range(n):
            if row != col and aug[row][col] != 0:
                fac = aug[row][col]
                ar = aug[row]
                ac = aug[col]
                for j in range(col, 2 * n):
                    ar[j] -= fac * ac[j]
    return [row[n:] for row in aug]


def mat_is_psd(a: Mat) -> bool:
    """Exact PSD test for a real symmetric rational matrix via LDL^T pivoting."""
    n = len(a)
    m = [list(row) for row in a]
    for i in range(n):
        for j in range(i + 1, n):
            if m[i][j] != m[j][i]:
                return False
    for k in range(n):
        piv = -1
        for i in range(k, n):
            if m[i][i] < 0:
                return False
            if m[i][i] > 0 and piv < 0:
                piv = i
        if piv < 0:
            # All remaining diagonal entries are 0; PSD iff all off-diagonals are 0.
            for i in range(k, n):
                for j in range(i + 1, n):
                    if m[i][j] != 0:
                        return False
            return True
        if piv != k:
            m[k], m[piv] = m[piv], m[k]
            for i in range(k, n):
                m[i][k], m[i][piv] = m[i][piv], m[i][k]
        dk = m[k][k]
        for i in range(k + 1, n):
            fac = m[i][k] / dk
            if fac:
                for j in range(i, n):
                    m[i][j] -= fac * m[k][j]
                    m[j][i] = m[i][j]
    return True


def orth_proj_rowspace(rows: list[list[Fraction]]) -> tuple[Mat, int]:
    """Exact orthogonal projector onto span(rows) in Q^m, plus its rank.

    Uses unnormalized Gram-Schmidt: P = sum_u |u><u| / <u|u>, which stays in Q.
    """
    m = len(rows[0])
    basis: list[list[Fraction]] = []
    norms: list[Fraction] = []
    for r in rows:
        v = list(r)
        for u, nu in zip(basis, norms):
            dot = sum((u[j] * v[j] for j in range(m)), Fraction(0))
            if dot:
                c = dot / nu
                for j in range(m):
                    v[j] -= c * u[j]
        nv = sum((x * x for x in v), Fraction(0))
        if nv > 0:
            basis.append(v)
            norms.append(nv)
    proj = mat_zeros(m, m)
    for u, nu in zip(basis, norms):
        for i in range(m):
            if u[i]:
                ui = u[i] / nu
                for j in range(m):
                    if u[j]:
                        proj[i][j] += ui * u[j]
    return proj, len(basis)


# ---------------------------------------------------------------------------
# Channel construction (exact rational Stinespring isometry)
# ---------------------------------------------------------------------------

def build_channel(
    d: int, sd: Fraction, s1d: Fraction, sr0: Fraction, srj: Fraction
) -> tuple[Mat, list[Mat], int, int, int]:
    """Build V (dB*dE x dA) and Kraus operators K_0..K_{d-1}, K_e (dB x dA).

    Basis order:
      A: 0..d-1 are |0>..|d-1>; d is |*>.
      B: 0 is |e_B>; 1..d are |b_0>..|b_{d-1}>; d+1..2d are |c_0>..|c_{d-1}>;
         2d+1 is |c_e>.
      E: 0..d-1 are |0>_E..|d-1>_E; d is |e>_E.
    """
    dA = d + 1
    dB = 2 * d + 2
    dE = d + 1
    V = mat_zeros(dB * dE, dA)
    for j in range(d):
        V[0 * dE + j][j] = s1d
        V[(1 + j) * dE + d][j] = sd
    V[(d + 1) * dE + 0][d] = sr0
    for j in range(1, d + 1):
        V[(d + 1 + j) * dE + j][d] = srj
    kraus: list[Mat] = []
    for e in range(dE):
        K = mat_zeros(dB, dA)
        for b in range(dB):
            for a in range(dA):
                K[b][a] = V[b * dE + e][a]
        kraus.append(K)
    return V, kraus, dA, dB, dE


def sparse_superops(
    V: Mat, dA: int, dB: int, dE: int
) -> tuple[
    dict[tuple[int, int], list[tuple[int, int, Fraction]]],
    dict[tuple[int, int], list[tuple[int, int, Fraction]]],
]:
    """Return exact sparse maps (a, ap) -> [(out, outp, val)] for Phi and Phi^c."""
    by_a: list[list[tuple[int, int, Fraction]]] = [[] for _ in range(dA)]
    for b in range(dB):
        for e in range(dE):
            row = V[b * dE + e]
            for a in range(dA):
                if row[a]:
                    by_a[a].append((b, e, row[a]))
    phi_map: dict[tuple[int, int], list[tuple[int, int, Fraction]]] = {}
    phic_map: dict[tuple[int, int], list[tuple[int, int, Fraction]]] = {}
    for a in range(dA):
        for ap in range(dA):
            acc_b: dict[tuple[int, int], Fraction] = {}
            acc_e: dict[tuple[int, int], Fraction] = {}
            for b, e, v in by_a[a]:
                for bp, ep, vp in by_a[ap]:
                    if e == ep:
                        acc_b[(b, bp)] = acc_b.get((b, bp), Fraction(0)) + v * vp
                    if b == bp:
                        acc_e[(e, ep)] = acc_e.get((e, ep), Fraction(0)) + v * vp
            phi_map[(a, ap)] = [(k[0], k[1], val) for k, val in sorted(acc_b.items()) if val]
            phic_map[(a, ap)] = [(k[0], k[1], val) for k, val in sorted(acc_e.items()) if val]
    return phi_map, phic_map


def apply_sparse_2(
    smap: dict[tuple[int, int], list[tuple[int, int, Fraction]]],
    d_in: int,
    d_out: int,
    X: Mat,
) -> Mat:
    """Apply M^{otimes 2} to a (d_in^2 x d_in^2) rational matrix X."""
    out = mat_zeros(d_out * d_out, d_out * d_out)
    for r in range(d_in * d_in):
        a1, a2 = divmod(r, d_in)
        xr = X[r]
        for c in range(d_in * d_in):
            val = xr[c]
            if not val:
                continue
            ap1, ap2 = divmod(c, d_in)
            l1 = smap[(a1, ap1)]
            if not l1:
                continue
            l2 = smap[(a2, ap2)]
            if not l2:
                continue
            for b1, bp1, v1 in l1:
                vv = val * v1
                for b2, bp2, v2 in l2:
                    out[b1 * d_out + b2][bp1 * d_out + bp2] += vv * v2
    return out


# ---------------------------------------------------------------------------
# Part 1: Exact Corollary 2 channel checks
# ---------------------------------------------------------------------------

def verify_part1() -> tuple[Fraction, Fraction, Mat]:
    d = 5
    sd = Fraction(2000, 1000001)
    s1d = Fraction(999999, 1000001)
    sr0 = Fraction(199999, 200001)
    srj = Fraction(400, 200001)
    require(999999 * 999999 + 2000 * 2000 == 1000001 * 1000001, "Pythagorean identity for delta")
    require(199999 * 199999 + 5 * 400 * 400 == 200001 * 200001, "sum-of-squares identity for r")
    delta = sd * sd
    r0 = sr0 * sr0
    rj = srj * srj
    r = 5 * rj
    require(delta == Fraction(4000000, 1000002000001), "exact delta")
    require(delta + s1d * s1d == 1, "delta + (1-delta) = 1")
    require(r == Fraction(800000, 40000400001), "exact r")
    require(r0 + r == 1, "r0 + r = 1")
    require(Fraction(0) < delta < Fraction(1), "delta in (0, 1)")
    require(Fraction(0) < r < Fraction(1), "r in (0, 1)")

    V, kraus, dA, dB, dE = build_channel(d, sd, s1d, sr0, srj)
    require((dA, dB, dE) == (6, 12, 6), "dimensions (6, 12, 6)")
    require(mat_mul(mat_T(V), V) == mat_eye(dA), "V^dag V == I_6")

    # Kraus completeness and exact Hilbert-Schmidt orthogonality (Gram matrix).
    comp = mat_zeros(dA, dA)
    for K in kraus:
        comp = mat_add(comp, mat_mul(mat_T(K), K))
    require(comp == mat_eye(dA), "sum K_alpha^dag K_alpha == I_6")

    r_list = [r0, rj, rj, rj, rj, rj]
    gram = mat_zeros(dE, dE)
    for i in range(dE):
        for j in range(dE):
            gram[i][j] = mat_tr(mat_mul(mat_T(kraus[i]), kraus[j]))
            if i != j:
                require(gram[i][j] == 0, "Kraus operators pairwise orthogonal")
            elif i < d:
                require(gram[i][i] == (1 - delta) + r_list[i], "Gram diag j")
                require(gram[i][i] > 0, "Gram diag j > 0")
            else:
                require(gram[i][i] == d * delta + r_list[d], "Gram diag e")
                require(gram[i][i] > 0, "Gram diag e > 0")

    # Exact 72 x 72 Choi matrix J_Phi = sum_alpha |k_alpha><k_alpha| and Tr_B(J_Phi) = I_6.
    phi_map, phic_map = sparse_superops(V, dA, dB, dE)
    dim_J = dA * dB
    J_kraus = mat_zeros(dim_J, dim_J)
    k_vecs: list[list[Fraction]] = []
    for K in kraus:
        kv = [K[b][a] for a in range(dA) for b in range(dB)]
        k_vecs.append(kv)
        nz = [(idx, val) for idx, val in enumerate(kv) if val]
        for i1, v1 in nz:
            for i2, v2 in nz:
                J_kraus[i1][i2] += v1 * v2
    J_phi = mat_zeros(dim_J, dim_J)
    for a in range(dA):
        for ap in range(dA):
            for b, bp, val in phi_map[(a, ap)]:
                J_phi[a * dB + b][ap * dB + bp] += val
    require(J_kraus == J_phi, "Choi matrix matches sum |k_alpha><k_alpha|")
    require(J_phi == mat_T(J_phi), "Choi matrix symmetric")
    _, j_rank = orth_proj_rowspace(k_vecs)
    require(j_rank == d + 1, "Choi rank == 6")
    trB_J = mat_zeros(dA, dA)
    for a in range(dA):
        for ap in range(dA):
            trB_J[a][ap] = sum((J_phi[a * dB + b][ap * dB + b] for b in range(dB)), Fraction(0))
    require(trB_J == mat_eye(dA), "Tr_B(J_Phi) == I_6")

    # Exact action of Phi and Phi^c on all 36 matrix units |a><ap| (Lemma 2).
    sr_list = [sr0, srj, srj, srj, srj, srj]
    for a in range(dA):
        for ap in range(dA):
            got_b = {(b, bp): v for b, bp, v in phi_map[(a, ap)]}
            got_e = {(e, ep): v for e, ep, v in phic_map[(a, ap)]}
            exp_b: dict[tuple[int, int], Fraction] = {}
            exp_e: dict[tuple[int, int], Fraction] = {}
            if a < d and ap < d:
                if a == ap:
                    exp_b[(0, 0)] = 1 - delta
                    exp_e[(d, d)] = delta
                exp_b[(1 + a, 1 + ap)] = delta
                exp_e[(a, ap)] = 1 - delta
            elif a == d and ap == d:
                for j in range(d + 1):
                    exp_b[(d + 1 + j, d + 1 + j)] = r_list[j]
                    exp_e[(j, j)] = r_list[j]
            elif a < d and ap == d:
                exp_b[(0, d + 1 + a)] = s1d * sr_list[a]
                exp_b[(1 + a, 2 * d + 1)] = sd * srj
            else:
                exp_b[(d + 1 + ap, 0)] = s1d * sr_list[ap]
                exp_b[(2 * d + 1, 1 + ap)] = sd * srj
            require(got_b == exp_b, f"Phi(|{a}><{ap}|) mismatch")
            require(got_e == exp_e, f"Phi^c(|{a}><{ap}|) mismatch")
            tr_b = sum((v for (b, bp), v in got_b.items() if b == bp), Fraction(0))
            tr_e = sum((v for (e, ep), v in got_e.items() if e == ep), Fraction(0))
            want_tr = Fraction(1 if a == ap else 0)
            require(tr_b == want_tr and tr_e == want_tr, "trace preservation")

    # Injectivity of Phi: 36 distinct readout entries form a nonzero diagonal 36 x 36 minor.
    readouts: list[tuple[int, int]] = []
    units: list[tuple[int, int]] = []
    for j in range(d):
        for l in range(d):
            units.append((j, l))
            readouts.append((1 + j, 1 + l))
    units.append((d, d))
    readouts.append((d + 1, d + 1))
    for j in range(d):
        units.append((j, d))
        readouts.append((1 + j, 2 * d + 1))
        units.append((d, j))
        readouts.append((2 * d + 1, 1 + j))
    require(len(units) == 36 and len(readouts) == 36, "36 readout pairs")
    for idx_r, ro in enumerate(readouts):
        for idx_u, un in enumerate(units):
            val = dict(((b, bp), v) for b, bp, v in phi_map[un]).get(ro, Fraction(0))
            if idx_r == idx_u:
                require(val > 0, "injectivity minor diagonal > 0")
            else:
                require(val == 0, "injectivity minor off-diagonal == 0")

    # Remark 2: anti-degrading map A : L(H_E) -> L(B_0) is CPTP and satisfies
    # A o E^c = E on all 25 matrix units of H_0 (not used in Theorem 1).
    w_keep = delta / (1 - delta)
    w_erase = (1 - 2 * delta) / (1 - delta)
    require(w_keep > 0 and w_erase >= 0 and w_keep + w_erase == 1, "Remark 2 CP/TP weights")

    def apply_anti_deg(y_sparse: list[tuple[int, int, Fraction]]) -> dict[tuple[int, int], Fraction]:
        acc: dict[tuple[int, int], Fraction] = {}
        for e, ep, val in y_sparse:
            if e < d and ep < d:
                acc[(1 + e, 1 + ep)] = acc.get((1 + e, 1 + ep), Fraction(0)) + w_keep * val
                if e == ep:
                    acc[(0, 0)] = acc.get((0, 0), Fraction(0)) + w_erase * val
            elif e == d and ep == d:
                acc[(0, 0)] = acc.get((0, 0), Fraction(0)) + val
        return {k: v for k, v in acc.items() if v}

    for e in range(dE):
        for ep in range(dE):
            out_y = apply_anti_deg([(e, ep, Fraction(1))])
            tr_y = sum((v for (b, bp), v in out_y.items() if b == bp), Fraction(0))
            require(tr_y == Fraction(1 if e == ep else 0), "Remark 2 A trace-preserving")
    for j in range(d):
        for l in range(d):
            got_a = apply_anti_deg(phic_map[(j, l)])
            exp_a = {(b, bp): v for b, bp, v in phi_map[(j, l)]}
            require(got_a == exp_a, f"Remark 2 A(E^c(|{j}><{l}|)) == E(|{j}><{l}|)")

    print(
        f"[OK] Part 1: Phi_{{5, delta, r}} (dA={dA}, dB={dB}, dE={dE}), "
        f"delta={delta}, r={r}, V^dag V = I_6, Kraus/Choi rank = {j_rank}, "
        f"Tr_B(J_Phi) = I_6, 36/36 matrix units exact, 36x36 injectivity minor diagonal > 0, "
        f"Remark 2 A o E^c = E (25/25)."
    )
    return delta, r, V


# ---------------------------------------------------------------------------
# Part 2: Exact inequalities and certified entropy enclosures
# ---------------------------------------------------------------------------

def verify_part2(delta: Fraction, r: Fraction) -> None:
    d = 5
    # Verify LN2 bounds: 1/2 < ln(2) < 1 (used in Lemma 1(f) and Lemma 3(2)).
    require(Fraction(1, 2) < LN2_LO < LN2_HI < Fraction(1), "1/2 < ln(2) < 1")

    # Condition (3) via log_2(5) < 3 (since 5 < 8 = 2^3).
    require(d < 2 ** 3, "5 < 2^3")
    require(delta < Fraction(4, 10 ** 6), "delta < 4e-6")
    require(r < Fraction(2, 10 ** 5), "r < 2e-5")
    require(40000400001 < 5 * (10 ** 10), "r denominator < 5e10")
    require(delta < Fraction(16, 10 ** 6) < r, "max(delta, r) == r via 16/10^6")
    c3_upper = r + 6 * delta
    require(c3_upper < Fraction(44, 10 ** 6) < Fraction(1, 10000), "condition (3)")

    # Condition (4) and hand-checkable intermediate inequality.
    gamma = (1 - delta + delta * d * d) / (d * (1 - delta) * (1 - delta))
    require(1 + 24 * delta < 1 + Fraction(96, 10 ** 6) < Fraction(10001, 10000), "1 + 24*delta < 1 + 1e-4")
    require((1 - delta) * (1 - delta) > 1 - 2 * delta > 1 - Fraction(8, 10 ** 6) > Fraction(9999, 10000), "(1 - delta)^2 > 1 - 1e-4")
    require(gamma < Fraction(10001, 49995) < Fraction(10, 49), "condition (4)")
    require(49 * 10001 == 490049 and 10 * 49995 == 499950 and 490049 < 499950, "cross-multiply (4)")
    require(1 - delta + delta * d * d < d, "1 - delta + delta*d^2 < d")

    # Lemma 4 exact rational inequalities.
    require(2 * Fraction(1, 100) ** 2 == Fraction(2, 10000) > Fraction(1, 10000), "q_bar > 49/100")
    p_bad1 = Fraction(51, 100) / Fraction(11, 20)
    require(p_bad1 == Fraction(51, 55), "p_bad1 == 51/55")
    p_bad2 = Fraction(1, 10000) / Fraction(1, 100)
    require(p_bad2 == Fraction(1, 100), "p_bad2 == 1/100")
    p_good = Fraction(1) - p_bad1 - p_bad2
    require(p_good == Fraction(69, 1100) > Fraction(1, 20), "p_good == 69/1100 > 1/20")

    # Section 8 exact integer/rational growth inequalities.
    lhs_pow = 49 ** 7
    rhs_pow = (2 ** 16) * (10 ** 7)
    require(49 ** 2 == 2401 and 49 ** 3 == 117649 and 49 ** 4 == 5764801, "49^2, 49^3, 49^4")
    require(lhs_pow == 678223072849 and rhs_pow == 655360000000 and lhs_pow > rhs_pow, "49^7 > 2^16 * 10^7")
    exp_diff = Fraction(16, 7) * Fraction(9, 20) - Fraction(101, 100)
    require(Fraction(16, 7) * Fraction(9, 20) == Fraction(36, 35), "144/140 == 36/35")
    require(exp_diff == Fraction(13, 700), "36/35 - 101/100 == 13/700")
    require(13 * 60 == 780 > 700 and exp_diff > Fraction(1, 60), "13/700 > 1/60")
    require(Fraction(20, 2 ** 6) == Fraction(5, 16) < Fraction(1, 2), "20 * 2^{-6} = 5/16 < 1/2")
    # Also verify directly at n = 360: 20 * 2^{360*101/100} * (10/49)^{360*9/20} < 1/2
    # Raise to 5th power: (20 * 2)^5 * 2^{1818} * 10^{810} < 49^{810}.
    require((40 ** 5) * (2 ** 1818) * (10 ** 810) < 49 ** 810, "direct n=360 exact power check")
    # Also check 2 * 2^m >= m^2 + m + 2 for m = 2..100 (proved for all m >= 2 via binomial theorem).
    for m in range(2, 101):
        require(2 * (2 ** m) >= m * m + m + 2, f"binomial bound at m={m}")

    # Corollary 2 capacity bracket endpoints.
    require(Fraction(49999, 50000) < 1 - r, "49999/50000 < 1 - r")
    require(6 * delta < Fraction(3, 125000), "6*delta < 3/125000")

    # Certified interval enclosures for I_c(Phi, rho_1), 1 + 2*delta*log_2(5), and h_2(49/100).
    rj = r / 5
    b_eigs = [
        (1 - delta) / 2,
        delta / 2,
        (1 - r) / 2,
        rj / 2, rj / 2, rj / 2, rj / 2, rj / 2,
    ]
    e_eigs = [
        (1 - delta + 1 - r) / 2,
        rj / 2, rj / 2, rj / 2, rj / 2,
        (delta + rj) / 2,
    ]
    require(sum(b_eigs, Fraction(0)) == 1, "sum b_eigs == 1")
    require(sum(e_eigs, Fraction(0)) == 1, "sum e_eigs == 1")
    sb_lo = sb_hi = Fraction(0)
    for x in b_eigs:
        lo, hi = eta_bounds(x, 100)
        sb_lo += lo
        sb_hi += hi
    se_lo = se_hi = Fraction(0)
    for x in e_eigs:
        lo, hi = eta_bounds(x, 100)
        se_lo += lo
        se_hi += hi
    ic1_lo = sb_lo - se_hi
    ic1_hi = sb_hi - se_lo
    require(1 - r < ic1_lo <= ic1_hi < 1, "1 - r < I_c(Phi, rho_1) < 1")
    # Remark 3 gap upper bounds.
    require((1 + 6 * delta) - (1 - r) < Fraction(44, 10 ** 6), "Q - q_1 < 4.4e-5")
    require(1 - ic1_lo < Fraction(8, 10 ** 6), "1 - I_c(Phi, rho_1) < 8e-6")

    l25_lo, l25_hi = log2_bounds(Fraction(5), 100)
    require(l25_hi < 3, "log_2(5) < 3")
    q_ub_lo = 1 + 2 * delta * l25_lo
    q_ub_hi = 1 + 2 * delta * l25_hi
    require(q_ub_hi < 1 + Fraction(3, 125000), "1 + 2*delta*log_2(5) < 1 + 3/125000")

    h49_lo, h49_hi = h2_bounds(Fraction(49, 100), 100)
    require(h49_hi < 1 - Fraction(2, 10000) < 1 - Fraction(1, 10000), "h_2(49/100) < 1 - 2e-4")

    print(
        f"[OK] Part 2a: (3) r + 6*delta < 44/10^6 < 1/10000; "
        f"(4) gamma < 10001/49995 < 10/49 (490049 < 499950); "
        f"p_good = 69/1100 > 1/20; 49^7 = {lhs_pow} > {rhs_pow} = 2^16*10^7; "
        f"36/35 - 101/100 = 13/700 > 1/60; 20/64 = 5/16 < 1/2; n=360 exact power check OK."
    )
    print(
        f"[OK] Part 2b: I_c(Phi, rho_1) in [{fmt_dec(ic1_lo, 12, False)}, {fmt_dec(ic1_hi, 12, True)}] "
        f"(> 1 - r > 49999/50000); "
        f"1 + 2*delta*log_2(5) in [{fmt_dec(q_ub_lo, 12, False)}, {fmt_dec(q_ub_hi, 12, True)}] "
        f"(< 1 + 3/125000); "
        f"h_2(49/100) in [{fmt_dec(h49_lo, 12, False)}, {fmt_dec(h49_hi, 12, True)}]."
    )


# ---------------------------------------------------------------------------
# Part 3: Exact matrix-level consistency checks of Lemmas 1, 3, 5, 6 and Sec. 8
# ---------------------------------------------------------------------------

def _check_pinching_n2(d: int, V: Mat) -> None:
    dA, dB, dE = d + 1, 2 * d + 2, d + 1
    phi_map, phic_map = sparse_superops(V, dA, dB, dE)
    # Build a deterministic non-sector-diagonal rational density matrix on A^{otimes 2}.
    nA = dA * dA
    v1 = [Fraction((i % 5) - 2) for i in range(nA)]
    v2 = [Fraction(((3 * i + 1) % 7) - 3) for i in range(nA)]
    rho = mat_zeros(nA, nA)
    for i in range(nA):
        for j in range(nA):
            rho[i][j] = v1[i] * v1[j] + v2[i] * v2[j] + (Fraction(1) if i == j else Fraction(0))
    tr = mat_tr(rho)
    rho = mat_scale(rho, Fraction(1) / tr)

    def sec_a(idx: int) -> tuple[int, int]:
        a1, a2 = divmod(idx, dA)
        return (1 if a1 == d else 0, 1 if a2 == d else 0)

    def sec_b(idx: int) -> tuple[int, int]:
        b1, b2 = divmod(idx, dB)
        return (1 if b1 >= d + 1 else 0, 1 if b2 >= d + 1 else 0)

    rho_pin = [[rho[i][j] if sec_a(i) == sec_a(j) else Fraction(0) for j in range(nA)] for i in range(nA)]
    require(rho_pin != rho, "test rho must have nonzero off-sector blocks")

    rB = apply_sparse_2(phi_map, dA, dB, rho)
    rB_pin_in = apply_sparse_2(phi_map, dA, dB, rho_pin)
    nB = dB * dB
    rB_pin_out = [[rB[i][j] if sec_b(i) == sec_b(j) else Fraction(0) for j in range(nB)] for i in range(nB)]
    require(rB_pin_in == rB_pin_out, f"pinching B identity (d={d})")
    require(rB_pin_out != rB, f"strict off-sector preservation by Phi^{{otimes 2}} (d={d})")

    rE = apply_sparse_2(phic_map, dA, dE, rho)
    rE_pin_in = apply_sparse_2(phic_map, dA, dE, rho_pin)
    require(rE == rE_pin_in, f"pinching E invariance (d={d})")


def _check_resolvent_and_scalar_bounds() -> tuple[int, int]:
    # Lemma 5(a): exact 4-step resolvent identity on noncommuting 3 x 3 rational matrices.
    sigma: Mat = [
        [Fraction(3, 5), Fraction(1, 10), Fraction(-1, 20)],
        [Fraction(1, 10), Fraction(1, 4), Fraction(1, 20)],
        [Fraction(-1, 20), Fraction(1, 20), Fraction(3, 20)],
    ]
    X: Mat = [
        [Fraction(1, 2), Fraction(1, 3), Fraction(-1, 4)],
        [Fraction(1, 3), Fraction(-1, 5), Fraction(2, 5)],
        [Fraction(-1, 4), Fraction(2, 5), Fraction(-3, 10)],
    ]
    require(mat_tr(sigma) == 1 and mat_tr(X) == 0, "sigma/X traces")
    require(mat_mul(sigma, X) != mat_mul(X, sigma), "sigma and X noncommuting")
    I3 = mat_eye(3)
    t = Fraction(1, 100)
    require(mat_is_psd(mat_add(sigma, I3, Fraction(-1, 20))), "sigma >= (1/20) I")
    require(mat_is_psd(mat_add(mat_add(sigma, X, t), I3, Fraction(-1, 40))), "sigma + tX >= (1/40) I")
    require(mat_is_psd(mat_add(mat_add(sigma, X, -t), I3, Fraction(-1, 40))), "sigma - tX >= (1/40) I")
    for u in (Fraction(0), Fraction(1, 7), Fraction(3, 2), Fraction(11)):
        Ru = mat_inv(mat_add(sigma, I3, u))
        Rp = mat_inv(mat_add(mat_add(sigma, I3, u), X, t))
        Rm = mat_inv(mat_add(mat_add(sigma, I3, u), X, -t))
        lhs = mat_add(mat_add(Rp, Rm), Ru, Fraction(-2))
        RuX = mat_mul(Ru, X)
        RuX2 = mat_mul(RuX, RuX)
        RuX4 = mat_mul(RuX2, RuX2)
        term2 = mat_scale(mat_mul(RuX2, Ru), 2 * t * t)
        term4 = mat_scale(mat_mul(RuX4, mat_add(Rp, Rm)), t ** 4)
        require(lhs == mat_add(term2, term4), f"resolvent identity at u={u}")

    # Lemma 5(b): exact parallelogram identity on a complex-rational 3 x 3 matrix Y = Yr + i*Yi
    # with any symmetric positive weight matrix c_{j,l}.
    Yr = [[Fraction(1), Fraction(-2), Fraction(3)],
          [Fraction(0), Fraction(4), Fraction(-1)],
          [Fraction(5), Fraction(2), Fraction(-3)]]
    Yi = [[Fraction(2), Fraction(1), Fraction(-4)],
          [Fraction(3), Fraction(-2), Fraction(1)],
          [Fraction(-1), Fraction(0), Fraction(2)]]
    cw = [[Fraction(1, 1 + i + j + (i - j) * (i - j)) for j in range(3)] for i in range(3)]
    j1 = j2 = jy = Fraction(0)
    for i in range(3):
        for j in range(3):
            # X1 = Y + Y^dag, X2 = i*Y - i*Y^dag
            x1r = Yr[i][j] + Yr[j][i]
            x1i = Yi[i][j] - Yi[j][i]
            x2r = -Yi[i][j] - Yi[j][i]
            x2i = Yr[i][j] - Yr[j][i]
            j1 += (x1r * x1r + x1i * x1i) * cw[i][j]
            j2 += (x2r * x2r + x2i * x2i) * cw[i][j]
            jy += (Yr[i][j] * Yr[i][j] + Yi[i][j] * Yi[i][j]) * cw[i][j]
    require(j1 + j2 == 4 * jy, "parallelogram identity")

    # Lemma 5(c)-(d) scalar c_BKM bounds on rational grid.
    vals = [
        Fraction(1, 10 ** 12), Fraction(1, 1000), Fraction(1, 7),
        Fraction(1, 2), Fraction(3, 4), Fraction(1), Fraction(7, 3), Fraction(100),
    ]
    bkm_count = 0
    for x in vals:
        for y in vals:
            bkm_count += 1
            if x == y:
                clo = chi = Fraction(1) / x
                require(clo == Fraction(2) / (x + y), "c_BKM diag")
                continue
            lx0, lx1 = ln_bounds(x, 80)
            ly0, ly1 = ln_bounds(y, 80)
            if x > y:
                clo = (lx0 - ly1) / (x - y)
                chi = (lx1 - ly0) / (x - y)
                lk0, _ = ln_bounds(x / y, 80)
                ub_lo = (1 + lk0) / x
            else:
                clo = (ly0 - lx1) / (y - x)
                chi = (ly1 - lx0) / (y - x)
                ub_lo = Fraction(1) / x
            require(Fraction(2) / (x + y) < clo, "c_BKM > 2/(x+y)")
            require(chi < ub_lo, "c_BKM < (1/x)*(1 + max(0, ln(x/y)))")

    # Lemma 1(f) scalar entropy bounds on rational grid.
    ent_count = 0
    for num in range(0, 21):
        q = Fraction(num, 20)
        hlo, hhi = h2_bounds(q, 80)
        if q != Fraction(1, 2):
            require(1 - hhi > 2 * (q - Fraction(1, 2)) ** 2, "1 - h2(q) > 2*(q-1/2)^2")
        else:
            require(hlo <= 1 <= hhi, "h2(1/2) == 1 enclosure")
        ent_count += 1
    for num in range(0, 20):
        x = Fraction(num, 20)
        elo, ehi = eta_bounds(Fraction(1) - x, 80)
        if x == 0:
            require(elo <= 0 <= ehi, "eta(1) == 0 enclosure")
        else:
            require(ehi < 2 * x, "eta(1 - x) < 2*x")
        ent_count += 1
    for a in (Fraction(0), Fraction(1, 10000), Fraction(1, 10), Fraction(1, 3), Fraction(4, 5)):
        for b in (Fraction(0), Fraction(1, 10000), Fraction(1, 10), Fraction(1, 3), Fraction(4, 5)):
            if a == b:
                continue
            _, mhi = eta_bounds((a + b) / 2, 80)
            alo, _ = eta_bounds(a, 80)
            blo, _ = eta_bounds(b, 80)
            diff = a - b if a > b else b - a
            if a > 0 and b > 0:
                require(mhi - (alo + blo) / 2 < diff / 2, "JS scalar bound strict")
            else:
                # Exact equality at a = 0 or b = 0: check enclosure contains diff/2.
                mlo, _ = eta_bounds((a + b) / 2, 80)
                _, ahi = eta_bounds(a, 80)
                _, bhi = eta_bounds(b, 80)
                require(mlo - (ahi + bhi) / 2 <= diff / 2 <= mhi - (alo + blo) / 2, "JS scalar boundary")
            ent_count += 1
    return bkm_count, ent_count


def _decode_idx(idx: int, d: int, k: int) -> list[int]:
    digits = [0] * k
    for pos in range(k - 1, -1, -1):
        idx, digits[pos] = divmod(idx, d)
    return digits


def _encode_sub(digits: list[int], subset: list[int], d: int) -> int:
    acc = 0
    for pos in subset:
        acc = acc * d + digits[pos]
    return acc


def _check_lemma6_case(d: int, k: int, delta: Fraction, v_raw: list[int]) -> None:
    """Verify Lemma 6 in exact Fraction arithmetic for unnormalized rational v_raw.

    Let nv = <v_raw|v_raw> > 0, so |v_0><v_0| = |v_raw><v_raw| / nv (exact in Q,
    no square root needed). Similarly for any nonzero w_raw orthogonal to v_raw
    with nw = <w_raw|w_raw>, |v_0><w| = |v_raw><w_raw| / sqrt(nv * nw), and
    Tr(A_T^dag rho_{s,T}^{-1} A_T) = Tr(A_raw^dag rho_{s,T}^{-1} A_raw) / (nv * nw).
    """
    dim = d ** k
    require(len(v_raw) == dim, "v_raw length")
    v = [Fraction(x) for x in v_raw]
    nv = sum((x * x for x in v), Fraction(0))
    require(nv > 0, "v_raw nonzero")
    require(1 - delta + delta * d * d <= d, "Lemma 6 parameter condition")

    # Build a strictly positive definite rational rho_s with rho_s >= lam0 |v_0><v_0|
    # (in fact |v_0> is an exact eigenvector of eigenvalue lam0, with nontrivial
    # non-diagonal PSD remainder on |v_0>^perp).
    P0 = [[v[i] * v[j] / nv for j in range(dim)] for i in range(dim)]
    Pperp = mat_add(mat_eye(dim), P0, Fraction(-1))
    # Construct a deterministic vector g projected to |v_0>^perp.
    g = [Fraction(((7 * i + 3) % 11) - 5) for i in range(dim)]
    gp = [sum((Pperp[i][j] * g[j] for j in range(dim)), Fraction(0)) for i in range(dim)]
    rest = [[Pperp[i][j] + gp[i] * gp[j] for j in range(dim)] for i in range(dim)]
    tr_rest = mat_tr(rest)
    require(tr_rest > 0, "tr_rest > 0")
    lam0 = Fraction(3, 5)
    rho_s = mat_add(mat_scale(P0, lam0), mat_scale(rest, (1 - lam0) / tr_rest))
    require(mat_tr(rho_s) == 1, "Tr(rho_s) == 1")
    require(mat_is_psd(mat_add(rho_s, P0, -lam0)), "rho_s >= lam0 |v_0><v_0|")

    digits_all = [_decode_idx(i, d, k) for i in range(dim)]
    Omega = mat_zeros(dim, dim)
    sub_data = []
    for mask in product((0, 1), repeat=k):
        T = [i for i in range(k) if mask[i] == 1]
        Tc = [i for i in range(k) if mask[i] == 0]
        qT = (delta ** len(T)) * ((1 - delta) ** len(Tc))
        dT = d ** len(T)
        dTc = d ** len(Tc)
        iT = [_encode_sub(digits_all[i], T, d) for i in range(dim)]
        iTc = [_encode_sub(digits_all[i], Tc, d) for i in range(dim)]
        # Matrix M_v[a, b] = v[i] with (iT[i], iTc[i]) = (a, b).
        Mv = mat_zeros(dT, dTc)
        for i in range(dim):
            Mv[iT[i]][iTc[i]] = v[i]
        # Row space of Mv equals supp(Tr_T(|v_0><v_0|)).
        PTc, rT = orth_proj_rowspace(Mv)
        require(rT <= dT and rT <= dTc, "Schmidt rank bound")
        # Omega_T[i, j] = delta_{iT[i], iT[j]} * PTc[iTc[i], iTc[j]].
        OmT = mat_zeros(dim, dim)
        for i in range(dim):
            for j in range(dim):
                if iT[i] == iT[j]:
                    OmT[i][j] = PTc[iTc[i]][iTc[j]]
        require(mat_tr(OmT) == dT * rT <= dT * dT, "Tr(Omega_T) <= d^{2|T|}")
        Omega = mat_add(Omega, OmT, qT)
        # Compute rho_{s, T}.
        rhoT = mat_zeros(dT, dT)
        for i in range(dim):
            for j in range(dim):
                if iTc[i] == iTc[j]:
                    rhoT[iT[i]][iT[j]] += rho_s[i][j]
        sub_data.append((qT, dT, dTc, iT, iTc, Mv, PTc, OmT, rhoT))

    # Check Omega |v_raw> == |v_raw> and Tr(Omega) <= (1 - delta + delta*d^2)^k.
    Ov = [sum((Omega[i][j] * v[j] for j in range(dim)), Fraction(0)) for i in range(dim)]
    require(Ov == v, "Omega |v_0> == |v_0>")
    A_val = (1 - delta + delta * d * d) ** k
    B_val = Fraction(dim)
    require(mat_tr(Omega) <= A_val, "Tr(Omega) <= A")
    tr_perp = mat_tr(Omega) - 1
    require(tr_perp <= A_val - 1, "Tr(Pi_perp Omega Pi_perp) <= A - 1")
    ub_w = (A_val - 1) / (B_val - 1)
    ub_pow = ((1 - delta + delta * d * d) / d) ** k
    require(ub_w <= ub_pow, "(A-1)/(B-1) <= A/B")

    # Build an exact orthogonal basis of |v_0>^perp (via Gram-Schmidt starting from v)
    # and check the average of <w|Omega|w> equals tr_perp / (dim - 1), so at least
    # one basis vector w_raw achieves <w|Omega|w> <= ub_w <= ub_pow.
    basis: list[list[Fraction]] = [v]
    norms: list[Fraction] = [nv]
    for e_idx in range(dim):
        u = [Fraction(1 if i == e_idx else 0) for i in range(dim)]
        for b, nb in zip(basis, norms):
            dot = sum((b[i] * u[i] for i in range(dim)), Fraction(0))
            if dot:
                c = dot / nb
                for i in range(dim):
                    u[i] -= c * b[i]
        nu = sum((x * x for x in u), Fraction(0))
        if nu > 0:
            basis.append(u)
            norms.append(nu)
    require(len(basis) == dim, "full orthogonal basis")

    best_w = basis[1]
    best_nw = norms[1]
    best_val = Fraction(10 ** 9)
    sum_val = Fraction(0)
    for w, nw in zip(basis[1:], norms[1:]):
        require(sum((v[i] * w[i] for i in range(dim)), Fraction(0)) == 0, "<v_0|w> == 0")
        q = sum((w[i] * Omega[i][j] * w[j] for i in range(dim) for j in range(dim) if w[i] and w[j]), Fraction(0)) / nw
        sum_val += q
        if q < best_val:
            best_val = q
            best_w = w
            best_nw = nw
    require(sum_val == tr_perp, "trace on |v_0>^perp matches")
    require(best_val <= ub_w <= ub_pow, "exists w with <w|Omega|w> <= ub_pow")

    # Verify the exact 2 x 2 Schur complement and RLD inequality on best_w (and basis[1]).
    for w, nw in ((best_w, best_nw), (basis[1], norms[1])):
        irld = Fraction(0)
        wOw = Fraction(0)
        for qT, dT, dTc, iT, iTc, Mv, PTc, OmT, rhoT in sub_data:
            Mw = mat_zeros(dT, dTc)
            for i in range(dim):
                Mw[iT[i]][iTc[i]] = w[i]
            A_raw = mat_mul(Mv, mat_T(Mw))  # dT x dT
            rhoT_inv = mat_inv(rhoT)
            lhs_mat = mat_scale(mat_mul(mat_mul(mat_T(A_raw), rhoT_inv), A_raw), Fraction(1) / (nv * nw))
            # C_T = (1/lam0) * sum_a |w_a><w_a| = (1/(lam0 * nw)) * Mw * PTc * Mw^T
            C_T = mat_scale(mat_mul(mat_mul(Mw, PTc), mat_T(Mw)), Fraction(1) / (lam0 * nw))
            require(mat_is_psd(mat_add(C_T, lhs_mat, Fraction(-1))), "Schur complement C_T - A_T^dag rho_T^{-1} A_T >= 0")
            term_lhs = mat_tr(lhs_mat)
            term_om = sum((w[i] * OmT[i][j] * w[j] for i in range(dim) for j in range(dim) if w[i] and w[j]), Fraction(0)) / nw
            require(mat_tr(C_T) == term_om / lam0, "Tr(C_T) == <w|Omega_T|w>/lam0")
            require(term_lhs <= term_om / lam0, "per-T RLD bound")
            irld += qT * term_lhs
            wOw += qT * term_om
        require(irld <= wOw / lam0, "total RLD <= <w|Omega|w>/lam0")
        if w is best_w:
            require(irld <= ub_pow / lam0, "total RLD <= ub_pow/lam0")


def _check_w1_d5_n2(V: Mat, delta: Fraction) -> None:
    d = 5
    dA, dB, dE = 6, 12, 6
    _, phic_map = sparse_superops(V, dA, dB, dE)
    nA = dA * dA
    nE = dE * dE
    # Case 1: s = (0, 0), k = 2, unit vectors |v_0> = (3/5)|0,0> + (4/5)|1,2>,
    # |w> = (4/5)|0,0> - (3/5)|1,2> (orthogonal, exact rational).
    v0 = [(0, 0, Fraction(3, 5)), (1, 2, Fraction(4, 5))]
    w0 = [(0, 0, Fraction(4, 5)), (1, 2, Fraction(-3, 5))]
    Z = mat_zeros(nA, nA)
    W1 = mat_zeros(nE, nE)
    for i1, i2, cv in v0:
        for j1, j2, cw in w0:
            Z[i1 * dA + i2][j1 * dA + j2] = cv * cw
            W1[i1 * dE + i2][j1 * dE + j2] = cv * cw
    ZE = apply_sparse_2(phic_map, dA, dE, Z)
    require(mat_tr(mat_mul(mat_T(W1), ZE)) == (1 - delta) ** 2, "Tr(W1^dag Z_E) for s=(0,0)")
    P1 = mat_mul(W1, mat_T(W1))
    P2 = mat_mul(mat_T(W1), W1)
    Psum = mat_add(P1, P2)
    require(mat_mul(P1, P2) == mat_zeros(nE, nE), "P1 P2 == 0 for s=(0,0)")
    require(mat_mul(Psum, Psum) == Psum and mat_is_psd(mat_add(mat_eye(nE), Psum, Fraction(-1))), "Psum <= I for s=(0,0)")

    # Case 2: s = (0, 1), k = 1, |v_0> = (5/13)|0> + (12/13)|3>, |w> = (12/13)|0> - (5/13)|3>.
    v1 = [(0, Fraction(5, 13)), (3, Fraction(12, 13))]
    w1 = [(0, Fraction(12, 13)), (3, Fraction(-5, 13))]
    Z2 = mat_zeros(nA, nA)
    W2 = mat_zeros(nE, nE)
    for i1, cv in v1:
        for j1, cw in w1:
            Z2[i1 * dA + d][j1 * dA + d] = cv * cw
            for e2 in range(dE):
                W2[i1 * dE + e2][j1 * dE + e2] = cv * cw
    ZE2 = apply_sparse_2(phic_map, dA, dE, Z2)
    require(mat_tr(mat_mul(mat_T(W2), ZE2)) == 1 - delta, "Tr(W1^dag Z_E) for s=(0,1)")
    Q1 = mat_mul(W2, mat_T(W2))
    Q2 = mat_mul(mat_T(W2), W2)
    Qsum = mat_add(Q1, Q2)
    require(mat_mul(Q1, Q2) == mat_zeros(nE, nE), "Q1 Q2 == 0 for s=(0,1)")
    require(mat_mul(Qsum, Qsum) == Qsum and mat_is_psd(mat_add(mat_eye(nE), Qsum, Fraction(-1))), "Qsum <= I for s=(0,1)")


def verify_part3(V5: Mat, delta5: Fraction) -> None:
    # Exact rational d = 2 channel: sd = 3/5, s1d = 4/5, sr0 = 7/9, srj = 4/9 (49 + 2*16 = 81).
    V2, _, _, _, _ = build_channel(2, Fraction(3, 5), Fraction(4, 5), Fraction(7, 9), Fraction(4, 9))
    require(mat_mul(mat_T(V2), V2) == mat_eye(3), "V2 isometry")
    _check_pinching_n2(2, V2)
    _check_pinching_n2(5, V5)

    bkm_count, ent_count = _check_resolvent_and_scalar_bounds()

    # Lemma 6 cases across (d, k) in {(2,1), (2,2), (2,3), (3,2), (5,1), (5,2)}.
    cases = 0
    for d, k, dl in (
        (2, 1, Fraction(1, 10)),
        (2, 2, Fraction(1, 10)),
        (2, 3, Fraction(1, 20)),
        (3, 2, Fraction(1, 25)),
        (5, 1, Fraction(1, 100)),
        (5, 2, Fraction(1, 100)),
    ):
        dim = d ** k
        # product
        vp = [1] + [0] * (dim - 1)
        # GHZ-like (skewed)
        vg = [0] * dim
        for j in range(d):
            idx = sum(j * (d ** i) for i in range(k))
            vg[idx] = 10 if j == 0 else 1
        # maximally entangled / uniform GHZ
        vm = [0] * dim
        for j in range(d):
            idx = sum(j * (d ** i) for i in range(k))
            vm[idx] = 1
        # W-like
        vw = [0] * dim
        vw[0] = 5
        for i in range(k):
            vw[d ** i] = 1
        # asymmetric generic
        va = [((5 * i + 2) % 7) - 3 for i in range(dim)]
        for vr in (vp, vg, vm, vw, va):
            _check_lemma6_case(d, k, dl, vr)
            cases += 1

    _check_w1_d5_n2(V5, delta5)
    print(
        f"[OK] Part 3: pinching exact (d=2, 5 at n=2); 4-step resolvent exact (4 u-values); "
        f"parallelogram exact; {bkm_count} c_BKM and {ent_count} scalar-entropy grid checks; "
        f"{cases} exact Lemma 6 Schur/RLD cases (incl. d=5, k=2); W_1 exact for s=(0,0), (0,1)."
    )


# ---------------------------------------------------------------------------
# Part 4: Certified m = 1 vs m = 2 witness on Phi_{2, 1/5, 3/5} & negative controls
# ---------------------------------------------------------------------------

def _c_bkm_iv(x: Fraction, y: Fraction, bits: int = 100) -> tuple[Fraction, Fraction]:
    require(x > y > 0, "_c_bkm_iv expects x > y > 0")
    lx0, lx1 = ln_bounds(x, bits)
    ly0, ly1 = ln_bounds(y, bits)
    return (lx0 - ly1) / (x - y), (lx1 - ly0) / (x - y)


def _block2_entropy_drop(x: Fraction, y: Fraction, g: Fraction, bits: int = 100) -> tuple[Fraction, Fraction]:
    """Enclose [eta(x) + eta(y)] - [eta(l_+) + eta(l_-)] for [[x, g], [g, y]].

    Here x > y > 0 and 0 < g^2 < x*y, so l_pm = (x + y)/2 +- sqrt(((x - y)/2)^2 + g^2).
    """
    require(x > y > 0 and g > 0 and g * g < x * y, "2x2 block must be strictly PD")
    half_sum = (x + y) / 2
    half_diff = (x - y) / 2
    s_lo, s_hi = sqrt_bounds(half_diff * half_diff + g * g, bits)
    lp_lo, lp_hi = half_sum + s_lo, half_sum + s_hi
    lm_lo, lm_hi = half_sum - s_hi, half_sum - s_lo
    require(lm_lo > 0, "l_- lower bound > 0")
    ex0, ex1 = eta_bounds(x, bits)
    ey0, ey1 = eta_bounds(y, bits)
    ep0, ep1 = eta_iv_bounds(lp_lo, lp_hi, bits)
    em0, em1 = eta_iv_bounds(lm_lo, lm_hi, bits)
    return (ex0 + ey0) - (ep1 + em1), (ex1 + ey1) - (ep0 + em0)


def verify_part4(delta5: Fraction, r5: Fraction) -> None:
    # Illustrative member Phi_{2, 1/5, 3/5} at rational diagonal anchor rho_0 = diag(a, c, b)
    # (near the 1-copy maximizer, not certified to be the exact global maximizer), with Z = |0><1|.
    dl = Fraction(1, 5)
    r = Fraction(3, 5)
    r0 = 1 - r          # 2/5
    rj = r / 2          # 3/10
    a = Fraction(468642, 1000000)
    c = Fraction(2645, 1000000)
    b = 1 - a - c
    require(a > 0 and c > 0 and b > 0 and a + c + b == 1, "valid rho_0")
    b_diag = [(1 - dl) * (a + c), dl * a, dl * c, b * r0, b * rj, b * rj]
    require(sum(b_diag, Fraction(0)) == 1 and all(x > 0 for x in b_diag), "valid rho_B diag")
    e0 = (1 - dl) * a + b * r0
    e1 = (1 - dl) * c + b * rj
    ee = dl * (a + c) + b * rj
    require(e0 > 0 and e1 > 0 and ee > 0 and e0 + e1 + ee == 1, "valid rho_E diag")

    # At m = 1: J_B = dl * c_BKM(a, c), J_E = (1 - dl)^2 * c_BKM(e0, e1).
    cb1_lo, cb1_hi = _c_bkm_iv(a, c, 100)
    ce1_lo, ce1_hi = _c_bkm_iv(e0, e1, 100)
    jb1_lo, jb1_hi = dl * cb1_lo, dl * cb1_hi
    je1_lo, je1_hi = (1 - dl) ** 2 * ce1_lo, (1 - dl) ** 2 * ce1_hi
    require(je1_hi < jb1_lo, "m = 1: J_E < J_B")

    # At m = 2: J_B = dl^2 * c_BKM(a^2, c^2), J_E = (1 - dl)^4 * c_BKM(e0^2, e1^2).
    cb2_lo, cb2_hi = _c_bkm_iv(a * a, c * c, 100)
    ce2_lo, ce2_hi = _c_bkm_iv(e0 * e0, e1 * e1, 100)
    jb2_lo, jb2_hi = (dl ** 2) * cb2_lo, (dl ** 2) * cb2_hi
    je2_lo, je2_hi = ((1 - dl) ** 4) * ce2_lo, ((1 - dl) ** 4) * ce2_hi
    require(jb2_hi < je2_lo, "m = 2: J_B < J_E")

    # Exact two-copy perturbation rho_2(t) = rho_0^{otimes 2} + t (|00><11| + |11><00|).
    # Because Phi(|0><1|) = dl |b_0><b_1| and Phi^c(|0><1|) = (1 - dl) |0><1|_E,
    # only the single 2 x 2 block {|b_0 b_0>, |b_1 b_1>} of rho_B^{otimes 2} and
    # the single 2 x 2 block {|00>_E, |11>_E} of rho_E^{otimes 2} change.
    t = Fraction(1, 2000)
    require(t * t < (a * a) * (c * c), "rho_2(t) strictly PD")
    drop_b_lo, drop_b_hi = _block2_entropy_drop((dl * a) ** 2, (dl * c) ** 2, t * dl * dl, 100)
    drop_e_lo, drop_e_hi = _block2_entropy_drop(e0 * e0, e1 * e1, t * (1 - dl) ** 2, 100)
    # I_c(rho_2(t)) - 2 I_c(rho_0) = (-drop_B) - (-drop_E) = drop_E - drop_B.
    gain_lo = drop_e_lo - drop_b_hi
    gain_hi = drop_e_hi - drop_b_lo
    require(gain_lo > Fraction(5, 10 ** 7), "strict positive 2-copy gain > 5e-7")

    # Also check m = 1 perturbation at t = 1/2000 strictly decreases I_c.
    require(t * t < a * c, "rho_0(t) strictly PD")
    d1b_lo, _ = _block2_entropy_drop(dl * a, dl * c, t * dl, 100)
    _, d1e_hi = _block2_entropy_drop(e0, e1, t * (1 - dl), 100)
    require(d1e_hi - d1b_lo < 0, "m = 1 perturbation decreases I_c")

    # Negative controls: Theorem 1 hypotheses must accept Corollary 2 and reject
    # boundary, degradable, and out-of-range cases.
    def satisfies_thm1_c4(d_val: int, dl_val: Fraction) -> bool:
        if d_val < 5 or dl_val <= 0 or dl_val >= 1:
            return False
        g = (1 - dl_val + dl_val * d_val * d_val) / (d_val * (1 - dl_val) ** 2)
        return g <= Fraction(10, 49)

    def check_thm1_status(d_val: int, dl_val: Fraction, r_val: Fraction) -> str:
        """Return 'ACCEPT' or 'REJECT' when Theorem 1 hypotheses are strictly decided."""
        if d_val < 5 or dl_val <= 0 or dl_val >= 1 or r_val <= 0 or r_val >= 1:
            return "REJECT"
        if satisfies_thm1_c4(d_val, dl_val) is False:
            return "REJECT"
        l2_lo, l2_hi = log2_bounds(Fraction(d_val), 80)
        m_dr = dl_val if dl_val >= r_val else r_val
        if m_dr + 2 * dl_val * l2_hi <= Fraction(1, 10000):
            return "ACCEPT"
        if m_dr + 2 * dl_val * l2_lo > Fraction(1, 10000):
            return "REJECT"
        raise RuntimeError("undecided condition (3) enclosure")

    require(check_thm1_status(5, delta5, r5) == "ACCEPT", "accept Corollary 2")
    for d_val in (5, 16, 64):
        require(satisfies_thm1_c4(d_val, Fraction(1, 2)) is False, f"reject degradable d={d_val}")
        require(check_thm1_status(d_val, Fraction(1, 2), r5) == "REJECT", f"reject thm1 d={d_val}")
        g_half = (Fraction(1, 2) + Fraction(d_val * d_val, 2)) / (d_val * Fraction(1, 4))
        require(g_half > 1 > Fraction(10, 49), "gamma > 1 at delta = 1/2")
    g_d4 = (1 - Fraction(1, 10 ** 12) + 16 * Fraction(1, 10 ** 12)) / (4 * (1 - Fraction(1, 10 ** 12)) ** 2)
    require(g_d4 > Fraction(1, 4) > Fraction(10, 49), "d = 4 violates (4)")
    require(check_thm1_status(4, Fraction(1, 10 ** 12), Fraction(1, 10 ** 12)) == "REJECT", "reject d = 4")
    require(check_thm1_status(5, Fraction(0), r5) == "REJECT", "reject delta = 0")
    require(check_thm1_status(5, Fraction(1), r5) == "REJECT", "reject delta = 1")
    require(check_thm1_status(5, delta5, Fraction(0)) == "REJECT", "reject r = 0")
    require(check_thm1_status(5, delta5, Fraction(1)) == "REJECT", "reject r = 1")
    # Condition (3) violated while (4) holds:
    require(satisfies_thm1_c4(5, Fraction(1, 10 ** 6)) is True, "(4) holds at d=5, delta=1e-6")
    require(check_thm1_status(5, Fraction(1, 10 ** 6), Fraction(1, 1000)) == "REJECT", "reject (3) violation")
    # Condition (4) violated while (3) holds (d = 10^6, delta = r = 10^{-6}):
    _, l2_1m_hi = log2_bounds(Fraction(10 ** 6), 80)
    require(Fraction(1, 10 ** 6) + 2 * Fraction(1, 10 ** 6) * l2_1m_hi < Fraction(1, 10000), "(3) holds at d=1e6")
    require(check_thm1_status(10 ** 6, Fraction(1, 10 ** 6), Fraction(1, 10 ** 6)) == "REJECT", "reject (4) violation")
    # Also check n = 1 does not satisfy 20 * 2^{-n/60} < 1/2 (since 40^60 > 2).
    require((40 ** 60) > 2, "n = 1 rejected by n >= 360 bound")

    print(
        f"[OK] Part 4a: Phi_{{2, 1/5, 3/5}} anchor rho_0 (a={a}, c={c}, b={b}): "
        f"m=1 J_E <= {fmt_dec(je1_hi, 6, True)} < {fmt_dec(jb1_lo, 6, False)} <= J_B; "
        f"m=2 J_B <= {fmt_dec(jb2_hi, 6, True)} < {fmt_dec(je2_lo, 6, False)} <= J_E; "
        f"at t=1/2000, I_c(rho_2(t)) - 2*I_c(rho_0) in "
        f"[{fmt_dec(gain_lo, 10, False)}, {fmt_dec(gain_hi, 10, True)}] > 0."
    )
    print(
        "[OK] Part 4b: negative controls REJECTED (as expected): "
        "delta=1/2 (d=5,16,64), d=4 (gamma > 1/4 > 10/49), delta in {0,1}, r in {0,1}, "
        "(3)-only and (4)-only violations, n=1 threshold, m=1 gain."
    )


def main() -> None:
    delta, r, V5 = verify_part1()
    verify_part2(delta, r)
    verify_part3(V5, delta)
    verify_part4(delta, r)
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
