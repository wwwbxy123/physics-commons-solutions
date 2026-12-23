#!/usr/bin/env python3
"""Standalone, zero-float, certified ball-arithmetic verifier for PC-90638.

Proves that for the N = 3 Moser-Seiringer relative-coordinate quadratic form at
    m_0 = 20/267  (mass ratio 1/m_0 = 267/20 = 13.35,  a_0 = 267/287),
the zero-shift charge form satisfies Gamma_{a_0, 0}(xi) >= 0 for all
xi in H^{1/2}_{as}(R^6), across all angular-momentum and parity sectors (L, P)
and all Mellin frequencies S in R. By joint concavity of Gamma_{a, mu} in
(a, mu) (proof.md, Lemma 2 and Theorem 1), this implies strict coercivity,
closedness, and semiboundedness of F_alpha for every m > 20/267 (in particular
every m >= 0.0750, m = 0.08, and m = 0.1) and every alpha in R.

Dependencies: Python 3.10+ standard library (fractions, json, pathlib, sys, time)
and python-flint (arb, arb_mat, arb_poly, ctx, fmpq).
Zero Python floating-point literals, conversions, or arithmetic are used.
cert.json contains only integers (parse_float rejects any float token).
All checks raise RuntimeError on failure (never bypassed by `python -O`).
"""

from fractions import Fraction
import json
from pathlib import Path
import sys
import time

from flint import arb, arb_mat, arb_poly, ctx, fmpq


# ---------------------------------------------------------------------------
# Basic rigorous helpers (zero floats)
# ---------------------------------------------------------------------------

def check(cond, msg):
    if cond is not True:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def reject_float(tok):
    raise RuntimeError(f"Unexpected non-integer float token in cert.json: {tok}")


def Q(p, q=1):
    """Exact rational p/q converted to an enclosing arb ball at current prec."""
    if q == 1:
        return arb(p)
    return arb(fmpq(p, q))


def arb_from_frac(fr):
    return arb(fmpq(fr.numerator, fr.denominator))


def ub(x):
    """Exact (zero-radius) rigorous upper bound of a finite arb ball."""
    check(x.is_finite(), "non-finite arb in ub()")
    return x.upper()


def lb(x):
    """Exact (zero-radius) rigorous lower bound of a finite arb ball."""
    check(x.is_finite(), "non-finite arb in lb()")
    return x.lower()


def add_err(x, r):
    """Return an arb ball containing [x - r, x + r] for r >= 0."""
    ru = ub(r)
    check(ru >= 0, "negative error radius in add_err")
    return x + arb(0, ru)


def ball_iv(a_lo, b_hi):
    """Return an arb ball containing the interval [a_lo, b_hi]."""
    lo = lb(a_lo)
    hi = ub(b_hi)
    check(lo <= hi, "inverted interval in ball_iv")
    return lo.union(hi)


def arb_max(a, b):
    return a.max(b)


def arb_min(a, b):
    return a.min(b)


def arb_list_max(xs):
    m = xs[0]
    for v in xs[1:]:
        m = m.max(v)
    return m


def arb_ceil_int(x):
    """Rigorous integer >= x."""
    u = ub(x)
    old = ctx.prec
    ctx.prec = max(old, 256)
    try:
        c = u.ceil()
        z = c.unique_fmpz()
        if z is None:
            z = c.upper().ceil().unique_fmpz()
        check(z is not None, "arb_ceil_int failed")
        iz = int(z)
        check(u <= arb(iz), "arb_ceil_int soundness")
        return iz
    finally:
        ctx.prec = old


def arb_floor_int(x):
    """Rigorous integer <= x."""
    return -arb_ceil_int(-x)


def fmt_up(x, digits=6):
    """Deterministic decimal string >= x (rounded up at 10^{-digits})."""
    scale = 10 ** digits
    old = ctx.prec
    ctx.prec = max(old, 256)
    try:
        n = arb_ceil_int(x * scale)
    finally:
        ctx.prec = old
    neg = n < 0
    an = -n if neg else n
    ip, fp = divmod(an, scale)
    s = f"{ip}.{fp:0{digits}d}"
    return ("-" + s) if neg else s


def fmt_dn(x, digits=6):
    """Deterministic decimal string <= x (rounded down at 10^{-digits})."""
    scale = 10 ** digits
    old = ctx.prec
    ctx.prec = max(old, 256)
    try:
        n = arb_floor_int(x * scale)
    finally:
        ctx.prec = old
    neg = n < 0
    an = -n if neg else n
    ip, fp = divmod(an, scale)
    s = f"{ip}.{fp:0{digits}d}"
    return ("-" + s) if neg else s


def fmt_sci_up(x, sig=3):
    """Deterministic scientific-notation decimal string >= x for x >= 0."""
    u = ub(x)
    check(u >= 0, "fmt_sci_up expects x >= 0")
    if u == 0:
        return "0"
    old = ctx.prec
    ctx.prec = max(old, 256)
    try:
        e = 0
        ten = arb(10)
        one = arb(1)
        while u >= ten:
            u = u / ten
            e += 1
        while u < one and e > -300:
            u = u * ten
            e -= 1
        scale = 10 ** sig
        m = arb_ceil_int(u * scale)
        if m >= 10 * scale:
            m = (m + 9) // 10
            e += 1
        ip, fp = divmod(m, scale)
        return f"{ip}.{fp:0{sig}d}e{e:+03d}"
    finally:
        ctx.prec = old


def ifact(n):
    r = 1
    for k in range(2, n + 1):
        r *= k
    return r


def mat_sym_mid_and_rad_inf(M):
    """Given arb_mat M enclosing a real symmetric matrix, return (S_mid, eps)
    such that S_mid is exact symmetric and ||M_true - S_mid||_2 <= eps."""
    n = M.nrows()
    check(n == M.ncols(), "non-square")
    ents = M.entries()
    mids = [arb(0)] * (n * n)
    rads = [arb(0)] * (n * n)
    half = Q(1, 2)
    for i in range(n):
        v = ents[i * n + i]
        m = v.mid()
        mids[i * n + i] = m
        rads[i * n + i] = v.rad()
        for j in range(i + 1, n):
            # M_true[i,j] lies in both M[i,j] and M[j,i], hence in 0.5*(M[i,j]+M[j,i]).
            s = (ents[i * n + j] + ents[j * n + i]) * half
            m = s.mid()
            r = s.rad()
            mids[i * n + j] = m
            mids[j * n + i] = m
            rads[i * n + j] = r
            rads[j * n + i] = r
    rmax = arb(0)
    for i in range(n):
        rs = arb(0)
        base = i * n
        for j in range(n):
            rs += rads[base + j]
        rmax = arb_max(rmax, rs)
    return arb_mat(n, n, mids), ub(rmax)


def cholesky_lower(S):
    """Rigorous Cholesky factorization L (lower triangular) of symmetric arb_mat S.
    Returns L if every pivot is strictly > 0; otherwise raises RuntimeError."""
    n = S.nrows()
    ents = S.entries()
    L = [[arb(0)] * n for _ in range(n)]
    for i in range(n):
        Li = L[i]
        base = i * n
        for j in range(i):
            Lj = L[j]
            s = ents[base + j]
            for k in range(j):
                s -= Li[k] * Lj[k]
            Li[j] = s / Lj[j]
        d = ents[base + i]
        for k in range(i):
            d -= Li[k] * Li[k]
        check(d > 0, f"Cholesky pivot {i} not strictly positive: {d}")
        Li[i] = d.sqrt()
    flat = []
    for row in L:
        flat.extend(row)
    return arb_mat(n, n, flat)


def try_is_spd_real(S):
    """Return True iff symmetric arb_mat S is rigorously certified SPD via
    midpoint shift S_mid - ||E||_inf I and interval LDL^T."""
    n = S.nrows()
    Sm, eps = mat_sym_mid_and_rad_inf(S)
    ents = Sm.entries()
    # Subtract eps on diagonal (exact midpoint matrix shifted down)
    L = [[arb(0)] * n for _ in range(n)]
    D = [arb(0)] * n
    for i in range(n):
        Li = L[i]
        base = i * n
        for j in range(i):
            Lj = L[j]
            s = ents[base + j]
            for k in range(j):
                s -= Li[k] * D[k] * Lj[k]
            Li[j] = s / D[j]
        dv = ents[base + i] - eps
        for k in range(i):
            dv -= Li[k] * Li[k] * D[k]
        if (dv > 0) is not True:
            return False
        D[i] = dv
    return True


def is_spd_hermitian(A, B):
    """Certify Hermitian matrix H = A + i B (A real sym, B real skew-sym) is SPD.
    Uses H_mid - (||E_A||_inf + ||E_B||_inf) I and rigorous Hermitian LDL^*."""
    n = A.nrows()
    Am, eps_a = mat_sym_mid_and_rad_inf(A)
    bents = B.entries()
    bmids = [arb(0)] * (n * n)
    brads = [arb(0)] * (n * n)
    half = Q(1, 2)
    for i in range(n):
        brads[i * n + i] = abs(bents[i * n + i]).upper()
        for j in range(i + 1, n):
            s = (bents[i * n + j] - bents[j * n + i]) * half
            m = s.mid()
            r = s.rad()
            bmids[i * n + j] = m
            bmids[j * n + i] = -m
            brads[i * n + j] = r
            brads[j * n + i] = r
    eps_b = arb(0)
    for i in range(n):
        rs = arb(0)
        base = i * n
        for j in range(n):
            rs += brads[base + j]
        eps_b = arb_max(eps_b, rs)
    eps = ub(eps_a + eps_b)
    aents = Am.entries()
    Lr = [[arb(0)] * n for _ in range(n)]
    Li = [[arb(0)] * n for _ in range(n)]
    D = [arb(0)] * n
    for i in range(n):
        Lri = Lr[i]
        Lii = Li[i]
        base = i * n
        for j in range(i):
            Lrj = Lr[j]
            Lij = Li[j]
            sr = aents[base + j]
            si = bmids[base + j]
            for k in range(j):
                dk = D[k]
                # L[i,k] * conj(L[j,k]) * D[k]
                ar, ai = Lri[k], Lii[k]
                br, bi = Lrj[k], Lij[k]
                sr -= (ar * br + ai * bi) * dk
                si -= (ai * br - ar * bi) * dk
            invd = D[j]
            Lri[j] = sr / invd
            Lii[j] = si / invd
        dv = aents[base + i] - eps
        for k in range(i):
            dv -= (Lri[k] * Lri[k] + Lii[k] * Lii[k]) * D[k]
        if (dv > 0) is not True:
            return False
        D[i] = dv
    return True


def exact_inv_chol_and_eps(G):
    """Given arb_mat G enclosing a real SPD matrix, return (W, eps) where W is
    an exact (zero-radius) lower-triangular matrix approximating L^{-1} and
        (1 - eps) I <= W G W^T <= (1 + eps) I,   0 <= eps < 1.
    Hence G is SPD and (1 + eps)^{-1} W^T W <= G^{-1} <= (1 - eps)^{-1} W^T W."""
    n = G.nrows()
    Gm, _ = mat_sym_mid_and_rad_inf(G)
    L = cholesky_lower(Gm)
    Winv = L.inv()
    # Zero out radii and strictly upper entries so W is exact lower-triangular.
    wents = Winv.entries()
    wf = [arb(0)] * (n * n)
    for i in range(n):
        for j in range(i + 1):
            wf[i * n + j] = wents[i * n + j].mid()
        check(wf[i * n + i] > 0, "W diagonal not positive")
    W = arb_mat(n, n, wf)
    R = W * G * W.transpose()
    rents = R.entries()
    eps = arb(0)
    one = arb(1)
    for i in range(n):
        rs = arb(0)
        base = i * n
        for j in range(n):
            v = rents[base + j] - (one if i == j else arb(0))
            rs += v.abs_upper()
        eps = arb_max(eps, rs)
    eps = ub(eps)
    check(eps < one, f"exact_inv_chol_and_eps: eps >= 1 ({eps})")
    return W, eps


def mat_frob_sq(M):
    s = arb(0)
    for v in M.entries():
        s += v * v
    return s


def mat_frob_ub(M):
    s = arb(0)
    for v in M.entries():
        u = v.abs_upper()
        s += u * u
    return ub(s.sqrt())


def mat_scale_rows(M, vec):
    nr, nc = M.nrows(), M.ncols()
    ents = M.entries()
    out = [None] * (nr * nc)
    for i in range(nr):
        vi = vec[i]
        base = i * nc
        for j in range(nc):
            out[base + j] = ents[base + j] * vi
    return arb_mat(nr, nc, out)


def mat_scale_cols(M, vec):
    nr, nc = M.nrows(), M.ncols()
    ents = M.entries()
    out = [None] * (nr * nc)
    for i in range(nr):
        base = i * nc
        for j in range(nc):
            out[base + j] = ents[base + j] * vec[j]
    return arb_mat(nr, nc, out)


def mat_sub_cols(M, c0, c1):
    nr, nc = M.nrows(), M.ncols()
    ents = M.entries()
    out = []
    for i in range(nr):
        base = i * nc
        out.extend(ents[base + c0 : base + c1])
    return arb_mat(nr, c1 - c0, out)


def mat_sub_rows(M, r0, r1):
    nc = M.ncols()
    ents = M.entries()
    return arb_mat(r1 - r0, nc, ents[r0 * nc : r1 * nc])


def mat_eye(n, val=None):
    v = arb(1) if val is None else val
    z = arb(0)
    out = [z] * (n * n)
    for i in range(n):
        out[i * n + i] = v
    return arb_mat(n, n, out)


# ---------------------------------------------------------------------------
# Kernel functions Phi_l(u) and Psi_1(S)
# ---------------------------------------------------------------------------

def build_phi_series_coeffs(l_max, k_terms):
    """Exact rational coefficients c_{l, k} of
        Phi_l(u) = int_{-1}^1 (1 - t^2)^l / (1 - u t)^{l+1} dt
                 = sum_{k=0}^inf c_{l, k} u^{2k}.
    c_{l, 0} = 2^{2l+1} (l!)^2 / (2l+1)!,
    c_{l, k+1} / c_{l, k} = (l + 2k + 1)(l + 2k + 2) / (2(k + 1)(2l + 2k + 3)).
    Also verifies that for k >= k_terms, c_{l, k+1} / c_{l, k} <= r_max[l]
    so for u <= 1/2, the geometric tail ratio is <= r_max[l] / 4 < 1.
    """
    coeffs = {}
    rmax = {}
    for l in range(1, l_max + 1):
        c = Fraction((1 << (2 * l + 1)) * ifact(l) ** 2, ifact(2 * l + 1))
        arr = [c]
        for k in range(k_terms):
            c = c * Fraction((l + 2 * k + 1) * (l + 2 * k + 2),
                             2 * (k + 1) * (2 * l + 2 * k + 3))
            arr.append(c)
        # For k >= k_terms: (l+2k+1)/(2k+2) = 1 + (l-1)/(2k+2) is decreasing in k,
        # and (l+2k+2)/(2l+2k+3) < 1. So ratio <= 1 + (l-1)/(2*k_terms+2).
        rm = Fraction(l + 2 * k_terms + 1, 2 * k_terms + 2)
        check(rm < 4, "series tail ratio >= 1 at u = 1/2")
        coeffs[l] = arr  # length k_terms + 1 (includes c_{l, k_terms})
        rmax[l] = rm
    return coeffs, rmax


# Precomputed exact fractions for Phi_1 (c_{1, k} = 4 / (2k + 3), strictly decreasing)
PHI1_K = 16
PHI1_FRACS = [Fraction(4, 2 * k + 3) for k in range(PHI1_K + 1)]


def make_phi1_eval():
    """Return a fast rigorous evaluator for Phi_1(u) on |u| < 1 at current prec.
    Uses adaptive power-series truncation for u^2 < 1/16 (c_{1,k} = 4/(2k+3) decreasing)."""
    cs = [arb_from_frac(f) for f in PHI1_FRACS]
    t2_4096 = Q(1, 4096 * 4096)
    t2_256 = Q(1, 256 * 256)
    t2_16 = Q(1, 256)
    t2_4 = Q(1, 16)
    four = arb(4)
    one = arb(1)
    zero = arb(0)

    def phi1(u):
        u2 = u * u
        if u2 < t2_4:
            if u2 < t2_4096:
                kt = 4
            elif u2 < t2_256:
                kt = 6
            elif u2 < t2_16:
                kt = 12
            else:
                kt = PHI1_K
            acc = cs[kt - 1]
            for k in range(kt - 2, -1, -1):
                acc = acc * u2 + cs[k]
            # Tail: 0 <= sum_{k >= kt} c_k u^{2k} <= c_{kt} u^{2*kt} / (1 - u^2)
            t_hi = (cs[kt] * (u2 ** kt) / (one - u2)).upper()
            return acc + zero.union(t_hi)
        return four * (u.atanh() - u) / (u * u2)

    return phi1


def make_phi_all_eval(l_list, l_max=19, k_terms=55):
    """Return evaluator returning list of Phi_l(u) for l in l_list, valid for
    u in [0, 1). Uses adaptive truncation for u < 1/2 and forward Q_l recurrence
    for u >= 1/2. Call at prec >= 192."""
    c_fr, _ = build_phi_series_coeffs(l_max, k_terms)
    cs = {l: [arb_from_frac(f) for f in c_fr[l]] for l in l_list}
    # For each tier (u_bound, kt), verify r_max(l, kt) * u_bound^2 < 1.
    tiers = [(Fraction(1, 1024), 6), (Fraction(1, 64), 10),
             (Fraction(1, 16), 16), (Fraction(1, 4), 28), (Fraction(1, 2), k_terms)]
    rm_tier = {}
    for ub_f, kt in tiers:
        check(kt <= k_terms, "tier kt > k_terms")
        for l in l_list:
            rm_f = Fraction(l + 2 * kt + 1, 2 * kt + 2)
            check(rm_f * ub_f * ub_f < 1, "tier tail ratio >= 1")
            rm_tier[(kt, l)] = arb_from_frac(rm_f)
    t2_1024 = Q(1, 1024 * 1024)
    t2_64 = Q(1, 64 * 64)
    t2_16 = Q(1, 256)
    t2_4 = Q(1, 16)
    t2_2 = Q(1, 4)
    one = arb(1)
    zero = arb(0)
    l_set = set(l_list)
    max_need = max(l_list)
    rec_a = [Q(2 * l + 1, l + 1) for l in range(max_need)]
    rec_b = [Q(l, l + 1) for l in range(max_need)]

    def phi_all(u):
        # Returns list of Phi_l(u) in the order of l_list.
        u2 = u * u
        if u2 < t2_2:
            if u2 < t2_1024:
                kt = 6
            elif u2 < t2_64:
                kt = 10
            elif u2 < t2_16:
                kt = 16
            elif u2 < t2_4:
                kt = 28
            else:
                kt = k_terms
            uk = u2 ** kt
            out = []
            for l in l_list:
                cl = cs[l]
                acc = cl[kt - 1]
                for k in range(kt - 2, -1, -1):
                    acc = acc * u2 + cl[k]
                t_hi = (cl[kt] * uk / (one - rm_tier[(kt, l)] * u2)).upper()
                out.append(acc + zero.union(t_hi))
            return out
        # Forward recurrence for Q_l(z), z = 1/u > 1; Phi_l(u) = (2*z)^{l+1} Q_l(z).
        z = one / u
        q_prev = u.atanh()      # Q_0(z)
        q_curr = z * q_prev - one  # Q_1(z)
        qs = {1: q_curr} if 1 in l_set else {}
        for l in range(1, max_need):
            q_next = rec_a[l] * z * q_curr - rec_b[l] * q_prev
            q_prev, q_curr = q_curr, q_next
            if (l + 1) in l_set:
                qs[l + 1] = q_curr
        tz = z + z
        # Build powers of 2*z
        p = tz
        pows = {}
        for l in range(1, max_need + 1):
            p = p * tz
            if l in l_set:
                pows[l] = p
        return [pows[l] * qs[l] for l in l_list]

    return phi_all


# ---------------------------------------------------------------------------
# Exact algebraic checks: Laplace identity, Legendre, Wigner d^L
# ---------------------------------------------------------------------------

def verify_laplace_identity(l_list, m_max=3):
    """Verify in exact Fraction arithmetic that for every l in l_list and
    0 <= m <= min(l, m_max), as polynomials in t (with s^2 = 1 - t^2):
        (1/(2pi)) int_0^{2pi} (t + i s cos phi)^l cos(m phi) dphi
            = i^m * (l! / (l+m)!) * P_l^m(t),
    where P_l^m(t) = s^m * (d/dt)^m P_l(t) (no Condon-Shortley phase)."""
    # Exact Legendre polynomial P_l(t) coefficients (index = power of t)
    def poly_mul(p, q):
        r = [Fraction(0)] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                r[i + j] += a * b
        return r

    def poly_diff(p):
        return [p[k] * k for k in range(1, len(p))] if len(p) > 1 else [Fraction(0)]

    def binom(n, k):
        if k < 0 or k > n:
            return 0
        return ifact(n) // (ifact(k) * ifact(n - k))

    # (1/(2pi)) int_0^{2pi} cos^j(phi) cos(m phi) dphi
    # = 2^{-j} * binom(j, (j - m)/2) if j >= m and (j - m) even, else 0.
    def cos_mom(j, m):
        if j < m or (j - m) % 2 != 0:
            return Fraction(0)
        return Fraction(binom(j, (j - m) // 2), 1 << j)

    l_max = max(l_list)
    P = [[Fraction(1)], [Fraction(0), Fraction(1)]]
    for l in range(1, l_max):
        tP = [Fraction(0)] + P[l]
        p_prev = P[l - 1] + [Fraction(0)] * (len(tP) - len(P[l - 1]))
        P.append([(Fraction(2 * l + 1) * tP[k] - Fraction(l) * p_prev[k]) / (l + 1)
                  for k in range(len(tP))])

    one_minus_t2 = [Fraction(1), Fraction(0), Fraction(-1)]
    for l in l_list:
        dp = P[l]
        for m in range(min(l, m_max) + 1):
            # RHS / (i^m s^m) = (l! / (l+m)!) * (d/dt)^m P_l(t)
            fac = Fraction(ifact(l), ifact(l + m))
            rhs = [c * fac for c in dp]
            # LHS / (i^m s^m): sum over j = m + 2r <= l of
            # binom(l, j) * (-1)^r * cos_mom(j, m) * t^{l-j} * (1 - t^2)^r
            lhs = [Fraction(0)] * (l - m + 1)
            s2r = [Fraction(1)]
            r = 0
            while m + 2 * r <= l:
                j = m + 2 * r
                coef = Fraction(binom(l, j)) * (1 if r % 2 == 0 else -1) * cos_mom(j, m)
                shift = l - j
                for idx, v in enumerate(s2r):
                    lhs[shift + idx] += coef * v
                s2r = poly_mul(s2r, one_minus_t2)
                r += 1
            while len(rhs) < len(lhs):
                rhs.append(Fraction(0))
            while len(lhs) < len(rhs):
                lhs.append(Fraction(0))
            check(lhs == rhs, f"Laplace identity failed at l={l}, m={m}")
            dp = poly_diff(dp)


def unnorm_plm_all(l_max, m_max, t, s):
    """Compute unnormalized associated Legendre functions (no Condon-Shortley phase)
        P_l^m(t) = s^m * P_l^{(m)}(t)
    for 0 <= m <= m_max, m <= l <= l_max, given t = cos(th_u), s = sin(th_u).
    Multiply by make_plm_norm_factors() to obtain P_tilde_l^m(t).
    Returns dict (l, m) -> arb."""
    out = {}
    # P_m^m(t) = (2m-1)!! s^m (no CS phase)
    pmm = arb(1)
    for m in range(m_max + 1):
        if m > 0:
            pmm = pmm * (2 * m - 1) * s
        p_prev = pmm
        out[(m, m)] = p_prev
        if m + 1 <= l_max:
            p_curr = t * (2 * m + 1) * pmm
            out[(m + 1, m)] = p_curr
            for l in range(m + 2, l_max + 1):
                p_next = ((2 * l - 1) * t * p_curr - (l + m - 1) * p_prev) / (l - m)
                p_prev, p_curr = p_curr, p_next
                out[(l, m)] = p_curr
    return out


def make_plm_norm_factors(l_max, m_max):
    facs = {}
    for m in range(m_max + 1):
        for l in range(m, l_max + 1):
            facs[(l, m)] = arb_from_frac(
                Fraction((2 * l + 1) * ifact(l - m), 2 * ifact(l + m))
            ).sqrt()
    return facs


def wigner_G(L):
    """Real skew-symmetric generator G = -i J_y in the |L, m> basis (m = -L..L)."""
    dim = 2 * L + 1
    ents = [arb(0)] * (dim * dim)
    half = Q(1, 2)
    for i, m in enumerate(range(-L, L)):
        val = half * arb(L * (L + 1) - m * (m + 1)).sqrt()
        ents[(i + 1) * dim + i] = -val
        ents[i * dim + (i + 1)] = val
    return arb_mat(dim, dim, ents)


def swap_matrices_for_sector(L, natural, theta_list):
    """Compute S^{(L, P)}(cos theta) = Q^T exp(theta G) R_z(pi) Q using
    rigorous arb_mat.exp, and verify symmetry, S^2 = I, and parity eigenspace."""
    dim = 2 * L + 1
    G = wigner_G(L)
    inv_sq2 = Q(1, 2).sqrt()
    ms = []
    cols = []
    if natural:
        v = [arb(0)] * dim
        v[L] = arb(1)
        cols.append(v)
        ms.append(0)
        for m in range(1, L + 1):
            v = [arb(0)] * dim
            v[L + m] = inv_sq2
            v[L - m] = inv_sq2 if m % 2 == 0 else -inv_sq2
            cols.append(v)
            ms.append(m)
    else:
        for m in range(1, L + 1):
            v = [arb(0)] * dim
            v[L + m] = inv_sq2
            v[L - m] = -inv_sq2 if m % 2 == 0 else inv_sq2
            cols.append(v)
            ms.append(m)
    dm = len(ms)
    q_ents = [cols[j][i] for i in range(dim) for j in range(dm)]
    Qm = arb_mat(dim, dm, q_ents)
    Qt = Qm.transpose()
    # Verify parity: exp(pi G) Q = P_sgn * Q where P_sgn = (-1)^L (nat) or (-1)^{L+1} (unnat)
    Rpi = (G * arb.pi()).exp()
    psgn = 1 if (natural == (L % 2 == 0)) else -1
    diff_p = Rpi * Qm - Qm * arb(psgn)
    check(mat_frob_ub(diff_p) < Q(1, 10 ** 20), f"parity check failed L={L}, nat={natural}")
    # Verify Q^T Q = I
    check(mat_frob_ub(Qt * Qm - mat_eye(dm)) < Q(1, 10 ** 20), "Q orthonormality failed")
    # Also verify R_swap leaves span(Q) invariant and S = S^T, S^2 = I at each theta
    sgn = [arb(1 if m % 2 == 0 else -1) for m in ms]
    out = []
    eye_dm = mat_eye(dm)
    for th in theta_list:
        R = (G * th).exp()
        # Apply R_z(pi) = diag((-1)^m) on the right (note (-1)^{-m} = (-1)^m, so commutes with Q)
        S = mat_scale_cols(Qt * R * Qm, sgn)
        check(mat_frob_ub(S - S.transpose()) < Q(1, 10 ** 20), "S not symmetric")
        check(mat_frob_ub(S * S - eye_dm) < Q(1, 10 ** 20), "S^2 != I")
        out.append(S.entries())
    return out, ms


def fejer1_rule(N):
    """Fejer's first quadrature rule on [-1, 1]:
        theta_j = (2j + 1) pi / (2N),  c_j = cos(theta_j),
        w_j = (2/N) * (1 - 2 sum_{m=1}^{floor((N-1)/2)} cos(2 m theta_j) / (4 m^2 - 1)).
    Exact for all polynomials of degree <= N - 1; verifies w_j > 0 and sum w_j = 2."""
    pi = arb.pi()
    thetas = []
    cs = []
    ss = []
    ws = []
    m_max = (N - 1) // 2
    two_over_n = Q(2, N)
    wsum = arb(0)
    for j in range(N):
        th = pi * Q(2 * j + 1, 2 * N)
        acc = arb(1)
        for m in range(1, m_max + 1):
            acc -= Q(2, 4 * m * m - 1) * (th * (2 * m)).cos()
        w = two_over_n * acc
        check(w > 0, "Fejer-1 weight not positive")
        thetas.append(th)
        cs.append(th.cos())
        ss.append(th.sin())
        ws.append(w)
        wsum += w
    check((wsum - arb(2)).abs_upper() < Q(1, 10 ** 20), "Fejer-1 weights sum != 2")
    return thetas, cs, ss, ws


def cheb1_dct_matrix(Np):
    """Return Np x Np matrix D mapping values [f(cos theta_j)]_{j=0}^{Np-1}
    at first-kind Chebyshev nodes theta_j = (2j+1)pi/(2 Np) to Chebyshev
    coefficients [c_0, ..., c_{Np-1}] of the degree-(Np-1) interpolant."""
    pi = arb.pi()
    ents = []
    for m in range(Np):
        fac = Q(1, Np) if m == 0 else Q(2, Np)
        for j in range(Np):
            th = pi * Q(2 * j + 1, 2 * Np)
            ents.append(fac * (th * m).cos())
    return arb_mat(Np, Np, ents)


def cheb_T_row(t, Np):
    """Return [T_0(t), T_1(t), ..., T_{Np-1}(t)] for arb t."""
    row = [arb(1), t]
    tt = t + t
    for _ in range(2, Np):
        row.append(tt * row[-1] - row[-2])
    return row


def cheb_T_row_clamped(t0, t1, Np):
    """Rigorous enclosure of [T_0(t), ..., T_{Np-1}(t)] for t in [t0, t1] subset [-1, 1],
    using |T_m'(t)| <= m^2 (since T_m'(cos th) = m sin(m th)/sin(th) and
    |sin(m th)| <= m |sin(th)|) and |T_m(t)| <= 1."""
    one = arb(1)
    check(t0 >= -one and t1 <= one and t0 <= t1, "cheb_T_row_clamped out of [-1,1]")
    tm = ((t0 + t1) * Q(1, 2)).mid()
    check(tm >= -one and tm <= one, "tm out of [-1,1]")
    tr = ub(arb_max(tm - t0, t1 - tm))
    row_m = cheb_T_row(tm, Np)
    out = [one]
    for m in range(1, Np):
        rad = tr * (m * m)
        v = add_err(row_m[m], rad)
        lo = arb_max(v.lower(), -one)
        hi = arb_min(v.upper(), one)
        out.append(lo.union(hi))
    return out


# ---------------------------------------------------------------------------
# Main verification
# ---------------------------------------------------------------------------

def main():
    show_timing = "--timing" in sys.argv[1:]
    t_start = time.process_time_ns()

    def tlog(msg):
        if show_timing:
            ms = (time.process_time_ns() - t_start) // 1000000
            sec, rem = divmod(ms, 1000)
            print(f"[timing {sec}.{rem:03d}s] {msg}", file=sys.stderr, flush=True)

    # -----------------------------------------------------------------------
    # Section 0: Exact parameters, 2+1 consistency, Laplace identity, cert load
    # -----------------------------------------------------------------------
    ctx.prec = 128
    m0_f = Fraction(20, 267)
    a_f = Fraction(1, 1) / (m0_f + 1)
    d_f = 1 - a_f * a_f
    A_f = a_f / (1 + a_f)
    C_f = (1 - a_f) * (1 + 2 * a_f) / (1 + a_f)
    B_f = C_f / d_f
    check(a_f == Fraction(267, 287), "a_0 mismatch")
    check(d_f == Fraction(11080, 82369), "d mismatch")
    check(A_f == Fraction(267, 554), "A mismatch")
    check(C_f == Fraction(8210, 79499), "C mismatch")
    check(B_f == Fraction(235627, 306916), "B mismatch")
    check(m0_f < Fraction(3, 40) < Fraction(2, 25) < Fraction(1, 10), "milestone order")
    check(Fraction(1, 1) - (1 + m0_f) / (1 + Fraction(3, 40)) == Fraction(1, 11481),
          "1 - theta at m = 0.075 mismatch")
    # 1 + (r - A)^2 >= (3/4)(r^2 + A^2) iff 1 - (15/4) A^2 >= 0
    check(1 - Fraction(15, 4) * A_f * A_f > 0, "3/4 weight inequality failed")

    a = arb_from_frac(a_f)
    d = arb_from_frac(d_f)
    A = arb_from_frac(A_f)
    C = arb_from_frac(C_f)
    pi = arb.pi()
    sq_d = d.sqrt()
    qa = a / (arb(1) + sq_d)
    qa2 = qa * qa

    def lambda1_of_m(mf):
        am = arb_from_frac(Fraction(1, 1) / (mf + 1))
        dm = arb(1) - am * am
        return (arb(2) / (pi * am * am)) * (am / dm.sqrt() - am.asin())

    lam1 = lambda1_of_m(m0_f)
    lam1_0735 = lambda1_of_m(Fraction(735, 10000))
    lam1_07349 = lambda1_of_m(Fraction(7349, 100000))
    check(lam1 < arb(1), "lambda_1(m_0) >= 1")
    check(lam1_0735 < arb(1), "lambda_1(0.0735) >= 1")
    check(lam1_07349 > arb(1), "lambda_1(0.07349) <= 1")

    # Closed-form lambda_3 = (2 / (pi sqrt(d))) * ((5/2) I_3 / a^4 - (3/2) I_1 / a^2)
    th0 = a.asin()
    I1 = th0.sin() - th0 * th0.cos()
    I3 = Q(3, 4) * I1 - Q(1, 36) * ((th0 * 3).sin() - th0 * 3 * (th0 * 3).cos())
    lam3 = (arb(2) / (pi * sq_d)) * (Q(5, 2) * I3 / (a ** 4) - Q(3, 2) * I1 / (a * a))
    check(lam3 > 0 and lam3 < Q(1, 2), "lambda_3 out of range")
    lam5_ub = ub(qa2 * lam3)
    inv_gap = ub(arb(1) / (arb(1) - lam1))
    c3 = ub(arb(1) / (arb(1) - arb(2) * lam3))
    t3 = ub(lam3 / (arb(1) - lam3))

    # Weight constants from 1 + |u - A e_3|^2 >= (3/4)(r^2 + A^2)
    Cw2 = ub(arb(2) * arb(2).sqrt() * (Q(4, 3) ** Q(3, 4)))
    Cw3 = ub(Q(4, 3) ** Q(5, 4))

    # Exact Laplace integral identity for all used (l, m)
    odd_ls = [1, 3, 5, 7, 9, 11, 13, 15, 17]
    all_ls = [1, 2, 3, 4, 5, 7, 9, 11, 13, 15, 17]
    verify_laplace_identity(all_ls, m_max=3)

    # Load cert.json (strictly integers)
    cert_path = Path(__file__).resolve().parent / "cert.json"
    with cert_path.open("r", encoding="utf-8") as fh:
        cert = json.load(fh, parse_float=reject_float, parse_constant=reject_float)
    check(cert["m0_num"] == 20 and cert["m0_den"] == 267, "cert m0 mismatch")
    check(cert["scale_exp10"] == 12, "cert scale mismatch")
    check(cert["k0_num"] == 221923 and cert["k0_den"] == 1000000, "cert k0 mismatch")
    check(cert["y0_tail"] == 10, "cert y0_tail mismatch")
    SCALE = 10 ** 12
    inv_scale = Q(1, SCALE)
    k0_f = Fraction(221923, 1000000)
    k0 = arb_from_frac(k0_f)
    y0_tail = 10

    def load_int_mat(rows, nr, nc):
        check(len(rows) == nr, f"mat rows {len(rows)} != {nr}")
        flat = []
        for r in rows:
            check(len(r) == nc, f"mat cols {len(r)} != {nc}")
            for v in r:
                check(type(v) is int, "non-int entry in cert.json")
                flat.append(arb(v) * inv_scale)
        return arb_mat(nr, nc, flat)

    Ng = 141 + 26 + 1  # 168
    M_A = 35
    Nz = 121
    M_spec = {1: 45, 3: 35, 5: 35, 7: 30, 9: 30, 11: 25, 13: 25, 15: 25, 17: 25}
    Cq_raw = cert["Cq"]
    Cq = load_int_mat(Cq_raw, Ng, M_A)
    Ck_raw = cert["Ck"]
    ce2_raw = cert["ce2"]
    ce4_raw = cert["ce4"]
    check(len(ce2_raw) == Nz and len(ce4_raw) == Nz, "ce length mismatch")
    for v in ce2_raw + ce4_raw:
        check(type(v) is int, "non-int in ce")

    print("PC-90638 certified ball-arithmetic verifier (python-flint arb, zero floats)")
    print("Target: m_0 = 20/267 (1/m_0 = 13.35, a_0 = 267/287); proves stability for all m > 20/267")
    print(f"2+1 check: lambda_1(0.0735) <= {fmt_up(lam1_0735, 8)} < 1, "
          f"lambda_1(0.07349) >= {fmt_dn(lam1_07349, 8)} > 1")
    print(f"At m_0: lambda_1 in [{fmt_dn(lam1, 8)}, {fmt_up(lam1, 8)}], "
          f"1/(1-lambda_1) <= {fmt_up(inv_gap, 4)}, "
          f"lambda_3 in [{fmt_dn(lam3, 8)}, {fmt_up(lam3, 8)}], "
          f"q_a^2 <= {fmt_up(qa2, 6)}, lambda_5 <= {fmt_up(lam5_ub, 6)}, c_3 <= {fmt_up(c3, 5)}")
    print("Exact Laplace polynomial identity verified for l in {1,2,3,4,5,7,9,11,13,15,17}, m <= 3.")
    tlog("Section 0 done")

    # -----------------------------------------------------------------------
    # Section 1: Elementary K_1 bounds and 1D Loewner bound on (I - K_1)^{-1}
    # -----------------------------------------------------------------------
    ctx.prec = 128
    phi1_128 = make_phi1_eval()
    phi1_a = ub(phi1_128(a))
    # K_1(y, y') <= (a * Phi_1(a) / (pi * sqrt(d))) * S^{-2}
    # Since S >= 2: M_K1 = a * Phi_1(a) / (4 * pi * sqrt(d))
    # Since S >= e^{|y-y'|}: K_1(y, y') <= C_K1_dec * e^{-2|y-y'|}
    C_K1_dec = ub(a * phi1_a / (pi * sq_d))
    M_K1 = ub(C_K1_dec / 4)
    # For y -> -inf: S >= 2 sqrt(C) e^{-y}, (d + C e^{-2y})^{-1/4} <= C^{-1/4} e^{y/2}
    C_K1_left = ub(a * phi1_a / (arb(4) * pi * (C ** Q(5, 4)) * (d ** Q(1, 4))))
    # Diagonal y -> -inf: K_1(y, y) <= (a * Phi_1(a) / (pi * C^{5/2})) * e^{5y}
    C_K1_diag_left = ub(a * phi1_a / (pi * (C ** Q(5, 2))))
    # |Psi_1'(S)| <= 1 / (2 d) for S >= 2 (where Psi_1(S) = (a / S^2) Phi_1(2a/S))
    # Wait: K_1 = (1/pi) inv_d(y) inv_d(z) Psi_1(S), so |d/dS (Psi_1/pi)| <= 1/(2 pi d).
    C_psi_lip = ub(arb(1) / (arb(2) * pi * d))

    # Strip constants for K_1(y, u +- i delta_y) at delta_y = 32/100
    hy = Q(1, 20)
    dy_s = Q(32, 100)
    cdy = dy_s.cos()
    c2dy = (dy_s * 2).cos()
    check(cdy > a and c2dy > 0, "delta_y strip condition failed")
    c2dy_q = c2dy ** Q(1, 4)
    M_K1_s = ub(arb(1) / (pi * sq_d * c2dy_q * (cdy - a)))
    L_K1_s = ub(arb(2) / (sq_d * c2dy_q * (cdy * cdy - a * a).sqrt()))
    # Trapezoidal factor 2 / (exp(2 pi delta_y / h_y) - 1)
    eps_ty = ub(arb(2) / ((arb(2) * pi * dy_s / hy).exp() - arb(1)))
    # Also for <q_j, q_k>, use delta_q = 1/2 (q_j holomorphic in |Im y| < pi/2)
    dq_s = Q(1, 2)
    eps_tq = ub(arb(2) / ((arb(2) * pi * dq_s / hy).exp() - arb(1)))
    # Also for K_l(y, y) and w^2 R_l on h_w = 1/40, use delta_2 = 16/100
    hw = Q(1, 40)
    d2_s = Q(16, 100)
    c2d2 = (d2_s * 2).cos()
    check(c2d2 > a, "delta_2 strip condition failed")
    qs_d2 = ub(a / (c2d2 + (c2d2 * c2d2 - a * a).sqrt()))
    check(qs_d2 < arb(1), "qs_d2 >= 1")
    eps_tw = ub(arb(2) / ((arb(2) * pi * d2_s / hw).exp() - arb(1)))

    # Basis parameters for q_j: 141 Gaussians on [-4, 10] step 1/10 (sig=9/50),
    # 26 Gaussians on [9.5, 22] step 1/2 (sig=3/5), 1 tail at y0=10.
    g_centers = [Q(-4) + Q(i, 10) for i in range(141)] + [Q(19, 2) + Q(i, 2) for i in range(26)]
    g_sigs = [Q(9, 50)] * 141 + [Q(3, 5)] * 26
    check(len(g_centers) == Ng - 1, "Ng mismatch")

    # Compute L1, Linf, and tail bounds for each q_j (real, |Im|=dy_s, |Im|=dq_s)
    sq_2pi = (arb(2) * pi).sqrt()
    def col_bounds(delta):
        l1s = []
        linfs = []
        for sg in g_sigs:
            fac = (delta * delta / (arb(2) * sg * sg)).exp()
            l1s.append(ub(sq_2pi * sg * fac))
            linfs.append(ub(fac))
        # Tail: |e^{k0(t+id)} + e^{-(t+id)}| >= Re = e^{k0 t} cos(k0 d) + e^{-t} cos(d)
        # Since 0 < k0 < 1 and 0 <= d < pi/2, cos(k0 d) >= cos(d) > 0.
        cd = delta.cos()
        check(cd > 0, "cos(delta) <= 0")
        l1s.append(ub((arb(1) / k0 + arb(1)) / cd))
        linfs.append(ub(arb(1) / cd))
        return l1s, linfs

    col_l1_0, col_li_0 = col_bounds(arb(0))
    col_l1_y, _ = col_bounds(dy_s)
    col_l1_q, col_li_q = col_bounds(dq_s)
    cq_ents = Cq.entries()
    q_l1_0 = [arb(0)] * M_A
    q_li_0 = [arb(0)] * M_A
    q_l1_y = [arb(0)] * M_A
    q_l1_q = [arb(0)] * M_A
    q_li_q = [arb(0)] * M_A
    q_ctail = [arb(0)] * M_A
    for j in range(M_A):
        s0 = si0 = sy = sq = siq = arb(0)
        for m in range(Ng):
            ac = cq_ents[m * M_A + j].abs_upper()
            s0 += ac * col_l1_0[m]
            si0 += ac * col_li_0[m]
            sy += ac * col_l1_y[m]
            sq += ac * col_l1_q[m]
            siq += ac * col_li_q[m]
        q_l1_0[j] = ub(s0)
        q_li_0[j] = ub(si0)
        q_l1_y[j] = ub(sy)
        q_l1_q[j] = ub(sq)
        q_li_q[j] = ub(siq)
        q_ctail[j] = cq_ents[(Ng - 1) * M_A + j].abs_upper()

    # Discrete Gaussian tail bound: for y <= y_lo < c - 2, or y >= y_hi > c + 2:
    # exp(-(y-c)^2/(2 s^2)) <= exp(-D^2/(2 s^2)) * exp(-D*(|y-c|-D)/s^2)
    def q_tail_l1_and_linf(j, y_cut, right):
        """Upper bound on (h_y * sum_{strictly beyond y_cut} |q_j(n h_y)|,
                           sup_{beyond y_cut} |q_j(y)|)."""
        sl1 = arb(0)
        sli = arb(0)
        for m in range(Ng - 1):
            ac = cq_ents[m * M_A + j].abs_upper()
            cm, sm = g_centers[m], g_sigs[m]
            dist = (y_cut - cm) if right else (cm - y_cut)
            check(dist > 0, "Gaussian tail cut inside center")
            e0 = (-(dist * dist) / (arb(2) * sm * sm)).exp()
            rate = dist / (sm * sm)
            # h_y sum_{k>=1} e^{-rate * k * h_y} <= int_0^inf e^{-rate t} dt = 1/rate
            sl1 += ac * e0 / rate
            sli += ac * e0
        ct = q_ctail[j]
        if right:
            check(y_cut > y0_tail, "right tail cut <= y0")
            e0 = (-k0 * (y_cut - y0_tail)).exp()
            sl1 += ct * e0 / k0
            sli += ct * e0
        else:
            check(y_cut < y0_tail, "left tail cut >= y0")
            e0 = (y_cut - y0_tail).exp()
            sl1 += ct * e0
            sli += ct * e0
        return ub(sl1), ub(sli)

    # y-grid: n in [-240, 3000] -> y in [-12, 150], N_y = 3241.
    n_y_min = -240   # y = -12
    n_y_max = 3000   # y = 150
    Ny = n_y_max - n_y_min + 1
    y_min = Q(-12)
    y_max = Q(150)

    # Evaluate Q_mat (Ny x M_A) at prec = 96 (plenty for 1e-25 accuracy)
    ctx.prec = 96
    ys = [hy * (n_y_min + i) for i in range(Ny)]
    # Only fill Gaussians with |y - c| <= 12 * sig (else bound by exp(-72) < 1e-31)
    phi_ents = [arb(0)] * (Ny * Ng)
    g_cut_err = ub(arb(-72).exp())
    inv_2s2 = [arb(1) / (arb(2) * sg * sg) for sg in g_sigs]
    for m in range(Ng - 1):
        cm = g_centers[m]
        rad_m = g_sigs[m] * 12
        c2 = inv_2s2[m]
        i0 = max(0, arb_floor_int((cm - rad_m - y_min) / hy))
        i1 = min(Ny - 1, arb_ceil_int((cm + rad_m - y_min) / hy))
        for i in range(i0, i1 + 1):
            dy = ys[i] - cm
            phi_ents[i * Ng + m] = (-(dy * dy) * c2).exp()
    for i in range(Ny):
        t = ys[i] - y0_tail
        phi_ents[i * Ng + (Ng - 1)] = arb(1) / ((k0 * t).exp() + (-t).exp())
    Phi_mat = arb_mat(Ny, Ng, phi_ents)
    Q_mat = Phi_mat * Cq
    # Add tiny Gaussian-cutoff error ball to Q_mat (at most g_cut_err * sum_m |C_{m,j}|)
    q_cut_max = ub(g_cut_err * arb_list_max(q_li_0))
    check(q_cut_max < Q(1, 10 ** 25), "q_cut_max too large")
    q_ents = Q_mat.entries()
    q_cut_b = arb(0, q_cut_max)
    Q_mat = arb_mat(Ny, M_A, [v + q_cut_b for v in q_ents])

    # Discrete L1 norm of q_j on [-12, 150] (much tighter than triangle ineq!)
    q_ents = Q_mat.entries()
    q_dl1 = [arb(0)] * M_A
    for j in range(M_A):
        s = arb(0)
        for i in range(Ny):
            s += q_ents[i * M_A + j].abs_upper()
        q_dl1[j] = ub(s * hy)

    # Compute Q_gram = <q_j, q_k> on [-12, 150] with analytic tails outside [-12, 150].
    Q_gram = (Q_mat.transpose() * Q_mat) * hy
    qt_l = [q_tail_l1_and_linf(j, y_min, False) for j in range(M_A)]
    qt_r = [q_tail_l1_and_linf(j, y_max, True) for j in range(M_A)]
    qg_ents = Q_gram.entries()
    for j in range(M_A):
        for k in range(M_A):
            err = (eps_tq * q_li_q[j] * q_l1_q[k]
                   + qt_l[j][0] * qt_l[k][1] + qt_r[j][0] * qt_r[k][1])
            qg_ents[j * M_A + k] = add_err(qg_ents[j * M_A + k], err)
    Q_gram = arb_mat(M_A, M_A, qg_ents)
    q_l2 = [ub(Q_gram[j, j].sqrt()) for j in range(M_A)]
    tlog("Q_mat and Q_gram done")

    # Build K_1 operator on [-12, 150]:
    # K_1(y, z) = inv_d(y) * (psi0(|y-z|) - delta(y, z)) * inv_d(z)
    # where psi0(t) = (a / (pi * S0^2)) * Phi_1(2a / S0), S0 = 2 cosh(t).
    # Bandwidth B_y = 16 (nb = 320), Toeplitz cutoff y + z >= 30.
    phi1_96 = make_phi1_eval()
    a_over_pi = a / pi
    two_a = a + a
    two = arb(2)
    nb = 320  # 16 / 0.05
    By = Q(16)
    psi0 = [None] * (nb + 1)
    for k in range(nb + 1):
        S0 = two * (hy * k).cosh()
        psi0[k] = a_over_pi * phi1_96(two_a / S0) / (S0 * S0)
    # Symmetric Toeplitz polynomial of length 2*nb + 1: coeff[nb + d] = psi0[|d|]
    toe_poly = arb_poly([psi0[abs(k - nb)] for k in range(2 * nb + 1)])

    inv_d = [(d + C * (-(ys[i] * 2)).exp()) ** Q(-1, 4) for i in range(Ny)]
    # Near-field region: y + z < 30 and |y - z| <= 16.
    # Since y >= -12, if y + z < 30 and z - y <= 16, then 2z < 46 => z < 23 (n < 460, i < 700).
    # Also for i, j with y_i + y_j < 30: n_i + n_j < 600, i.e. (i - 240) + (j - 240) < 600 => i + j < 1080.
    n_near = 700  # covers i in 0..699, i.e. y in [-12, 22.95]
    check(2 * (n_y_min + n_near) >= 600 + nb, "n_near too small")
    # Precompute C * exp(-(y_i + y_j)) by sum index s = i + j in 0..1079
    c_exp_sum = [C * (-(hy * (2 * n_y_min + s))).exp() for s in range(1080)]
    s0_arr = [two * (hy * k).cosh() for k in range(nb + 1)]
    # Store near-field correction delta_mat (n_near x n_near) (also reused for ||w K_1||_F^2).
    delta_ents = [arb(0)] * (n_near * n_near)
    for i in range(n_near):
        j_hi = min(n_near - 1, i + nb, 1079 - i)
        for j in range(i, j_hi + 1):
            kd = j - i
            S = s0_arr[kd] + c_exp_sum[i + j]
            pv = a_over_pi * phi1_96(two_a / S) / (S * S)
            dv = psi0[kd] - pv
            delta_ents[i * n_near + j] = dv
            if j != i:
                delta_ents[j * n_near + i] = dv
    Delta_mat = arb_mat(n_near, n_near, delta_ents)
    # Pointwise kernel error on [-12, 150] from |y-z| > 16 and y+z >= 30:
    # - |y - z| > 16: K_1(y, z) <= C_K1_dec * exp(-32)
    # - y + z >= 30: inv_d(y)*inv_d(z)*|psi0 - psi| <= (1/sqrt(d)) * C_psi_lip * C * exp(-30)
    err_k1_bw = ub(C_K1_dec * (-(two * By)).exp())
    err_k1_toe = ub(C_psi_lip * C * arb(-30).exp() / sq_d)
    err_k1_pt = ub(arb_max(err_k1_bw, err_k1_toe))
    tlog(f"Delta_mat built (err_k1_pt <= {fmt_sci_up(err_k1_pt)})")

    def apply_K1_grid(V_mat, v_dl1):
        """Compute h_y * sum_{j=0}^{Ny-1} K_1(y_i, y_j) V[j, c] for all i in 0..Ny-1,
        including rigorous error ball from bandwidth and Toeplitz truncation."""
        nc = V_mat.ncols()
        # Scale rows by inv_d
        SV = mat_scale_rows(V_mat, inv_d)
        sv_ents = SV.entries()
        # Toeplitz convolution per column via arb_poly
        out = [None] * (Ny * nc)
        for c in range(nc):
            col_p = arb_poly([sv_ents[i * nc + c] for i in range(Ny)])
            prod = col_p * toe_poly
            for i in range(Ny):
                out[i * nc + c] = prod[i + nb]
        # Subtract Delta_mat * SV[:n_near, :]
        SV_near = mat_sub_rows(SV, 0, n_near)
        corr = Delta_mat * SV_near
        c_ents = corr.entries()
        for i in range(n_near):
            base = i * nc
            for c in range(nc):
                out[base + c] -= c_ents[base + c]
        # Scale by hy * inv_d[i] and add err_k1_pt * v_dl1[c]
        col_err = [arb(0, ub(err_k1_pt * v_dl1[c])) for c in range(nc)]
        for i in range(Ny):
            fi = hy * inv_d[i]
            base = i * nc
            for c in range(nc):
                out[base + c] = out[base + c] * fi + col_err[c]
        return arb_mat(Ny, nc, out)

    # Compute g_j = K_1 q_j on [-12, 150]
    G_mat = apply_K1_grid(Q_mat, q_dl1)
    g_ents = G_mat.entries()
    k1_left_12 = ub(C_K1_left * (Q(5, 2) * y_min).exp())
    g_pt_err = []
    for j in range(M_A):
        # Trap error + left tail z < -12 + right tail z > 150
        ej = ub(eps_ty * M_K1_s * q_l1_y[j]
                + k1_left_12 * qt_l[j][0]
                + M_K1 * qt_r[j][0])
        g_pt_err.append(ej)
    g_err_balls = [arb(0, ej) for ej in g_pt_err]
    for i in range(Ny):
        base = i * M_A
        for j in range(M_A):
            g_ents[base + j] += g_err_balls[j]
    G_mat = arb_mat(Ny, M_A, g_ents)

    # Tail bounds on g_j for y < -12 and y > 150:
    # - y < -12: |g_j(y)| <= C_K1_left * e^{5y/2} * ||q_j||_1
    # - y > 150: split z <= 130 and z > 130:
    #   |g_j(y)| <= C_K1_dec * e^{-2(y-130)} * ||q_j||_1
    #               + C_K1_dec * (4 / (4 - k0^2)) * c_tail * e^{-k0(y-10)}
    #               + M_K1 * (Gaussian tail beyond 130)
    gt_l = []
    gt_r = []
    y_split = Q(130)
    conv_fac = ub(arb(4) / (arb(4) - k0 * k0))
    for j in range(M_A):
        gli_l = ub(k1_left_12 * q_l1_0[j])
        gl1_l = ub(gli_l * Q(2, 5))
        gt_l.append((gl1_l, gli_l))
        # For z > 130, |q_j(z)| <= c_tail_eff * e^{-k0(z-10)} where we add
        # Gaussian sup at 130 * e^{k0*120} (since Gaussians decay faster than e^{-k0 z}).
        g_sup_130 = arb(0)
        for m in range(Ng - 1):
            ac = cq_ents[m * M_A + j].abs_upper()
            dist = y_split - g_centers[m]
            sm = g_sigs[m]
            check(dist / (sm * sm) > k0, "Gaussian rate <= k0")
            g_sup_130 += ac * (-(dist * dist) / (arb(2) * sm * sm)).exp()
        ct_eff = ub(q_ctail[j] + g_sup_130 * (k0 * (y_split - y0_tail)).exp())
        t1 = C_K1_dec * (-(two * (y_max - y_split))).exp() * q_l1_0[j]
        t2 = C_K1_dec * conv_fac * ct_eff * (-k0 * (y_max - y0_tail)).exp()
        gli_r = ub(t1 + t2)
        gl1_r = ub(t1 / two + t2 / k0)
        gt_r.append((gl1_r, gli_r))

    # Compute QG = <q_j, g_k> and GG = <g_j, g_k>
    QG = (Q_mat.transpose() * G_mat) * hy
    GG = (G_mat.transpose() * G_mat) * hy
    qg2_ents = QG.entries()
    gg_ents = GG.entries()
    sq_ML = ub((M_K1_s * L_K1_s).sqrt())
    for j in range(M_A):
        for k in range(M_A):
            # |g_k(u+i dy_s)| <= sqrt(M_K1_s * L_K1_s) * ||q_k||_2
            e_qg = (eps_ty * q_l1_y[j] * sq_ML * q_l2[k]
                    + qt_l[j][0] * gt_l[k][1] + qt_r[j][0] * gt_r[k][1])
            qg2_ents[j * M_A + k] = add_err(qg2_ents[j * M_A + k], e_qg)
            # int |g_j(u+i dy_s) g_k(u+i dy_s)| <= L_K1_s^2 * ||q_j||_2 * ||q_k||_2
            e_gg = (eps_ty * L_K1_s * L_K1_s * q_l2[j] * q_l2[k]
                    + gt_l[j][0] * gt_l[k][1] + gt_r[j][0] * gt_r[k][1])
            gg_ents[j * M_A + k] = add_err(gg_ents[j * M_A + k], e_gg)
    QG = arb_mat(M_A, M_A, qg2_ents)
    GG = arb_mat(M_A, M_A, gg_ents)
    # H = <q, (I - K_1) q> = Q_gram - QG; F = <f, f> = Q_gram - QG - QG^T + GG
    H_gram = Q_gram - QG
    F_gram = Q_gram - QG - QG.transpose() + GG
    f_l2 = [ub(F_gram[j, j].sqrt()) for j in range(M_A)]

    # Compute h_j = K_1 f_j on [-12, 16] (i in 0..560) and M_w = <w h_j, w h_k>
    F_mat = Q_mat - G_mat
    f_ents = F_mat.entries()
    f_dl1 = [arb(0)] * M_A
    for j in range(M_A):
        s = arb(0)
        for i in range(Ny):
            s += f_ents[i * M_A + j].abs_upper()
        f_dl1[j] = ub(s * hy)
    KF_mat = apply_K1_grid(F_mat, f_dl1)
    n_w_end = 561  # i = 0..560 -> y in [-12, 16]
    y_w_max = Q(16)
    kf_ents = KF_mat.entries()
    # Trap error of K_1 f_j = K_1 q_j - K_1 g_j:
    # For K_1 g_j: int |K_1(y, u+i dy_s) g_j(u+i dy_s)| <= sqrt(M_K1_s * L_K1_s) * L_K1_s * ||q_j||_2
    kf_pt_err = []
    for j in range(M_A):
        ej = ub(eps_ty * (M_K1_s * q_l1_y[j] + sq_ML * L_K1_s * q_l2[j])
                + k1_left_12 * (qt_l[j][0] + gt_l[j][0])
                + M_K1 * (qt_r[j][0] + gt_r[j][0]))
        kf_pt_err.append(arb(0, ej))
    A2 = A * A
    w_arr = [((ys[i] * 2).exp() + A2) ** Q(-5, 8) for i in range(n_w_end)]
    wkf_ents = [None] * (n_w_end * M_A)
    for i in range(n_w_end):
        wi = w_arr[i]
        base = i * M_A
        for j in range(M_A):
            wkf_ents[base + j] = wi * (kf_ents[base + j] + kf_pt_err[j])
    wKF = arb_mat(n_w_end, M_A, wkf_ents)
    Mw = (wKF.transpose() * wKF) * hy
    # Trap & tail error of M_w[j, k] = int w(y)^2 h_j(y) h_k(y) dy:
    # |w(u + i dy_s)^2| <= c2dy^{-5/4} * A^{-5/2}
    # ||h_j(. + i dy_s)||_2 <= L_K1_s * ||f_j||_2
    w2_max = ub(A ** Q(-5, 2))
    w2_strip_max = ub(w2_max * (c2dy ** Q(-5, 4)))
    # On y < -12: |h_j(y)| <= C_K1_left * e^{5y/2} * 2 ||q_j||_1
    # On y > 16: |h_j(y)| <= sqrt(M_K1 * lam1) * ||f_j||_2, w(y)^2 <= e^{-5y/2}
    sq_Mlam = ub((M_K1 * lam1).sqrt())
    w2_tail_16 = ub(Q(2, 5) * (Q(-5, 2) * y_w_max).exp())
    mw_ents = Mw.entries()
    for j in range(M_A):
        for k in range(M_A):
            e_tr = eps_ty * w2_strip_max * L_K1_s * L_K1_s * f_l2[j] * f_l2[k]
            e_l = w2_max * (arb(4) * k1_left_12 * k1_left_12 * q_l1_0[j] * q_l1_0[k]) / 5
            e_r = w2_tail_16 * sq_Mlam * sq_Mlam * f_l2[j] * f_l2[k]
            mw_ents[j * M_A + k] = add_err(mw_ents[j * M_A + k], e_tr + e_l + e_r)
    Mw = arb_mat(M_A, M_A, mw_ents)

    # Compute ||w K_1||_F^2 = int w(y)^2 (int K_1(y, z)^2 dz) dy
    # For each i in 0..n_w_end-1 (y in [-12, 16]), sum j in [max(0, i-nb), i+nb] (z in [-12, 32]).
    inv_d2 = [v * v for v in inv_d]
    wK_sum = arb(0)
    w2_sum_hy = arb(0)
    for i in range(n_w_end):
        j0 = max(0, i - nb)
        j1 = i + nb  # <= 560 + 320 = 880 < Ny
        rs = arb(0)
        for j in range(j0, j1 + 1):
            kd = abs(j - i)
            if i < n_near and j < n_near and i + j < 1080:
                pv = psi0[kd] - delta_ents[i * n_near + j]
            else:
                pv = psi0[kd]  # Note 0 <= psi <= psi0, so psi0 is an UPPER bound!
            rs += pv * pv * inv_d2[j]
        w2i = w_arr[i] * w_arr[i]
        w2_sum_hy += w2i * hy
        wK_sum += w2i * inv_d2[i] * rs * (hy * hy)
    # Upper-bound errors for ||w K_1||_F^2:
    # 1) For each y_i, z-tail |z - y_i| > 16: 2 * C_K1_dec^2 * int_16^inf e^{-4t} dt = C_K1_dec^2 e^{-64}/2
    #    z-tail z < -12: C_K1_left^2 * e^{-60} / 5
    #    z-trap error: eps_ty * M_K1_s * L_K1_s
    err_z_k2 = ub(eps_ty * M_K1_s * L_K1_s
                  + C_K1_dec * C_K1_dec * arb(-64).exp() / two
                  + C_K1_left * C_K1_left * arb(-60).exp() / 5)
    # 2) y-tail: y < -12: w^2 <= w2_max, K_1^2(y,y) <= lam1 * K_1(y,y) <= C_K1_diag_left * e^{5y}
    #    y > 16: K_1^2(y,y) <= lam1 * M_K1, w^2 <= e^{-5y/2}
    err_y_tail = ub(w2_max * C_K1_diag_left * (arb(5) * y_min).exp() / 5
                    + w2_tail_16 * lam1 * M_K1)
    # 3) y-trap error of int w(y)^2 (int K_1(y, z)^2 dz) dy at delta_y = 0.32:
    #    For y = u + i dy_s, z real: int |K_1(u+i dy_s, z)|^2 dz <= M_K1_s * L_K1_s (for u >= 0),
    #    and for u < 0: |d + C e^{-2y}| >= C c2dy e^{-2u}, so |K_1(y, z)| <= (d/(C c2dy))^{1/4} e^{u/2} * ...
    #    Specifically: inv_d(y) <= (C c2dy)^{-1/4} e^{u/2} instead of d^{-1/4}, so factor (d/C)^{1/2} e^u!
    #    int_0^inf w(u)^2 du <= int_0^inf e^{-5u/2} du = 2/5; int_{-inf}^0 w(u)^2 e^u du <= A^{-5/2}.
    int_w2_k2_strip = ub((c2dy ** Q(-5, 4)) * M_K1_s * L_K1_s
                         * (Q(2, 5) + w2_max * (d / C).sqrt()))
    wK_norm2_ub = ub(wK_sum + w2_sum_hy * err_z_k2 + err_y_tail + eps_ty * int_w2_k2_strip)

    # Exact-midpoint inverse Cholesky for F_gram and H_gram (at prec = 128)
    ctx.prec = 128
    W_F, eps_F = exact_inv_chol_and_eps(F_gram)
    W_H, eps_H = exact_inv_chol_and_eps(H_gram)
    # Tr(F^{-1} M_w) >= (1 + eps_F)^{-1} Tr(W_F M_w W_F^T)
    tr_FMw_lb = lb((W_F * Mw * W_F.transpose()).trace() / (arb(1) + eps_F))
    rem_A_raw = ub(inv_gap * (wK_norm2_ub - tr_FMw_lb))
    check(rem_A_raw >= 0, "rem_A_raw negative (impossible)")
    # Define J_A = (1 + eps_H)^{-1/2} G W_H^T (so J_A J_A^* <= K_1 A_lo K_1 <= T_1 - K_1).
    # Then K_1 A_lo K_1 - J_A J_A^* <= ((1-eps_H)^{-1} - (1+eps_H)^{-1}) G W_H^T W_H G^T
    #   = (2 eps_H / (1 - eps_H)) J_A J_A^* <= (2 eps_H / (1 - eps_H)) * inv_gap * K_1^2!
    # So Tr(w (T_1 - K_1 - J_A J_A^*) w) <= rem_A_raw + (2 eps_H / (1 - eps_H)) * inv_gap * ||w K_1||_F^2.
    rem_A_H = ub((arb(2) * eps_H / (arb(1) - eps_H)) * inv_gap * wK_norm2_ub)
    tr_wRA = ub(rem_A_raw + rem_A_H)
    scale_H = (arb(1) + eps_H).rsqrt()
    W_H_scaled = W_H * scale_H  # J_A = G * W_H_scaled^T

    print(f"Part 1 (T_1 Loewner, M_A={M_A}): eps_F <= {fmt_sci_up(eps_F)}, "
          f"eps_H <= {fmt_sci_up(eps_H)}, ||w K_1||_F^2 <= {fmt_up(wK_norm2_ub, 6)}, "
          f"Tr(w R_A w) <= {fmt_sci_up(tr_wRA)}")
    tlog("Section 1 done")

    # -----------------------------------------------------------------------
    # Section 2: Nystrom K_{l, lo} (l in odd_ls), even vector psi_e,
    #            and 1D Chebyshev panels in s = (1/2) ln(r^2 + C/8)
    # -----------------------------------------------------------------------
    # Nodes z_n = -7/2 + n/10, n = 0..120
    ctx.prec = 192
    a_192 = arb_from_frac(a_f)
    d_192 = arb_from_frac(d_f)
    C_192 = arb_from_frac(C_f)
    A_192 = arb_from_frac(A_f)
    pi_192 = arb.pi()
    two_a_192 = a_192 + a_192
    a_pows_192 = {l: (a_192 ** l) / pi_192 for l in all_ls + [19]}
    phi_all_192 = make_phi_all_eval(all_ls, l_max=17, k_terms=55)
    phi_19_192 = make_phi_all_eval([19], l_max=19, k_terms=55)

    zn = [Q(-7, 2) + Q(n, 10) for n in range(Nz)]
    rz = [z.exp() for z in zn]
    rz2 = [r * r for r in rz]
    inv_dz = [(d_192 * r2 + C_192) ** Q(-1, 4) for r2 in rz2]
    # r_z^{l + 3/2} * (d r_z^2 + C)^{-1/4}
    rz_fac = {l: [(rz[n] ** l) * rz[n] * rz[n].sqrt() * inv_dz[n] for n in range(Nz)]
              for l in all_ls}

    # Build K_{l, zz} (Nz x Nz) for all l in all_ls in one pass
    Kzz_ents = {l: [arb(0)] * (Nz * Nz) for l in all_ls}
    for i in range(Nz):
        ri, ri2 = rz[i], rz2[i]
        for j in range(i, Nz):
            X = ri2 + rz2[j] + C_192
            invX = arb(1) / X
            u = two_a_192 * ri * rz[j] * invX
            phis = phi_all_192(u)
            # invX^{l+1}
            xp = invX
            xp_map = {}
            for l in range(1, 18):
                xp = xp * invX
                xp_map[l] = xp
            for idx, l in enumerate(all_ls):
                val = a_pows_192[l] * rz_fac[l][i] * rz_fac[l][j] * xp_map[l] * phis[idx]
                Kzz_ents[l][i * Nz + j] = val
                if j != i:
                    Kzz_ents[l][j * Nz + i] = val

    # Certify G_l = C_l^T K_{l, zz} C_l and build orthonormalized C_l_orth (Nz x M_l)
    # so J_l = K_l(., z) * C_l_orth satisfies J_l J_l^* <= K_l strictly!
    ctx.prec = 128
    Ck_orth = {}
    eps_G_max = arb(0)
    for l in odd_ls:
        Mk = M_spec[l]
        Cl = load_int_mat(Ck_raw[str(l)], Nz, Mk)
        Kzz = arb_mat(Nz, Nz, Kzz_ents[l])
        Gl = Cl.transpose() * Kzz * Cl
        Wl, eps_l = exact_inv_chol_and_eps(Gl)
        eps_G_max = arb_max(eps_G_max, eps_l)
        sc = (arb(1) + eps_l).rsqrt()
        Ck_orth[l] = Cl * Wl.transpose() * sc
    # Even vector psi_e = psi_2 + psi_4: compute q_e = c_e2^T K_2 c_e2 + c_e4^T K_4 c_e4
    ce2_m = arb_mat(Nz, 1, [arb(v) * inv_scale for v in ce2_raw])
    ce4_m = arb_mat(Nz, 1, [arb(v) * inv_scale for v in ce4_raw])
    qe2 = (ce2_m.transpose() * arb_mat(Nz, Nz, Kzz_ents[2]) * ce2_m)[0, 0]
    qe4 = (ce4_m.transpose() * arb_mat(Nz, Nz, Kzz_ents[4]) * ce4_m)[0, 0]
    qe = qe2 + qe4
    check(qe2 > 0 and qe4 > 0, "qe2/qe4 not positive")
    tlog(f"Kzz and Ck_orth done (eps_G_max <= {fmt_sci_up(eps_G_max)})")

    # Chebyshev panels in s = (1/2) ln(r^2 + C/8):
    # 21 panels of width 1/2 (half-width 1/4), N_p = 40 nodes per panel.
    # s_0 = (1/2) ln(C/8), s_1 = s_0 + 21/2.
    ctx.prec = 192
    C8_192 = C_192 / 8
    s0_192 = C8_192.log() / 2
    n_pan = 21
    h_pan = Q(1, 2)
    hh_pan = Q(1, 4)
    s1_192 = s0_192 + n_pan * h_pan
    Np = 40
    n_snodes = n_pan * Np
    cheb_th = [pi_192 * Q(2 * j + 1, 2 * Np) for j in range(Np)]
    cheb_t = [th.cos() for th in cheb_th]
    s_nodes = []
    es_nodes = []
    rm_nodes = []
    rm2_nodes = []
    inv_dm = []
    for p in range(n_pan):
        smid = s0_192 + h_pan * p + hh_pan
        for j in range(Np):
            sv = smid + hh_pan * cheb_t[j]
            es = sv.exp()
            r2 = es * es - C8_192
            check(r2 > 0, "s-node r^2 <= 0")
            s_nodes.append(sv)
            es_nodes.append(es)
            rm2_nodes.append(r2)
            rm_nodes.append(r2.sqrt())
            inv_dm.append((d_192 * r2 + C_192) ** Q(-1, 4))

    # Evaluate e^{(l+3/2) s_m} r_z^{l+3/2} g_l(r_m^2, r_z^2) for all l in all_ls
    # at (n_snodes x Nz) = 840 x 121 (in 192-bit arb, then store at 96-bit).
    es_fac = {l: [(es_nodes[i] ** l) * es_nodes[i] * es_nodes[i].sqrt() * inv_dm[i]
                  for i in range(n_snodes)] for l in all_ls}
    Ksz_ents = {l: [None] * (n_snodes * Nz) for l in all_ls}
    for i in range(n_snodes):
        ri, ri2 = rm_nodes[i], rm2_nodes[i]
        base = i * Nz
        for j in range(Nz):
            X = ri2 + rz2[j] + C_192
            invX = arb(1) / X
            u = two_a_192 * ri * rz[j] * invX
            phis = phi_all_192(u)
            xp = invX
            xp_map = {}
            for l in range(1, 18):
                xp = xp * invX
                xp_map[l] = xp
            for idx, l in enumerate(all_ls):
                Ksz_ents[l][base + j] = (
                    a_pows_192[l] * es_fac[l][i] * rz_fac[l][j] * xp_map[l] * phis[idx]
                )
    tlog("Ksz (840 x 121, all l) done")

    # Compute Chebyshev coefficients (per panel: Np x M_l) for each l in odd_ls
    # and for psi_2, psi_4 (Np x 1)
    ctx.prec = 96
    D_cheb = cheb1_dct_matrix(Np)
    cheb_K = {}
    for l in odd_ls:
        Ksz = arb_mat(n_snodes, Nz, Ksz_ents[l])
        U_hat = Ksz * Ck_orth[l]  # (n_snodes x M_l)
        cheb_K[l] = [D_cheb * mat_sub_rows(U_hat, p * Np, (p + 1) * Np) for p in range(n_pan)]
    psi2_hat = arb_mat(n_snodes, Nz, Ksz_ents[2]) * ce2_m
    psi4_hat = arb_mat(n_snodes, Nz, Ksz_ents[4]) * ce4_m
    cheb_e2 = [D_cheb * mat_sub_rows(psi2_hat, p * Np, (p + 1) * Np) for p in range(n_pan)]
    cheb_e4 = [D_cheb * mat_sub_rows(psi4_hat, p * Np, (p + 1) * Np) for p in range(n_pan)]
    del Ksz_ents

    # Also evaluate hat_g_j(s_m) = e^{5 s_m / 2} int r_z^{5/2} g_1(r_m^2, r_z^2) q_j(z) dz
    # on z in [-12, 26] (i in 0..760, 761 pts, h_y = 1/20) at prec = 64.
    ctx.prec = 64
    phi1_64 = make_phi1_eval()
    a64 = arb_from_frac(a_f)
    d64 = arb_from_frac(d_f)
    C64 = arb_from_frac(C_f)
    two_a64 = a64 + a64
    a_pi64 = a64 / arb.pi()
    n_zg = 761  # y in [-12, 26]
    y_zg_max = Q(26)
    rz_g = [ys[j].exp() for j in range(n_zg)]
    rz2_g = [r * r for r in rz_g]
    rz_f_g = [rz_g[j] * rz_g[j] * rz_g[j].sqrt() * ((d64 * rz2_g[j] + C64) ** Q(-1, 4)) * hy
              for j in range(n_zg)]
    es_f1 = [es_nodes[i] * es_nodes[i] * es_nodes[i].sqrt() * inv_dm[i] * a_pi64
             for i in range(n_snodes)]
    Ksg_ents = [None] * (n_snodes * n_zg)
    for i in range(n_snodes):
        ri = rm_nodes[i]
        ri2 = rm2_nodes[i]
        fi = es_f1[i]
        base = i * n_zg
        for j in range(n_zg):
            X = ri2 + rz2_g[j] + C64
            u = two_a64 * ri * rz_g[j] / X
            Ksg_ents[base + j] = fi * rz_f_g[j] * phi1_64(u) / (X * X)
    Ksg = arb_mat(n_snodes, n_zg, Ksg_ents)
    del Ksg_ents
    G_hat = Ksg * mat_sub_rows(Q_mat, 0, n_zg)
    del Ksg
    # Add rigorous trap + tail error to G_hat[i, j]:
    ctx.prec = 128
    # Strip bound on e^{5s/2} e^{5u/2} |g_1(r_m^2, e^{2(u+i dy_s)})| for all r_m >= 0, u in R:
    M_sg_s = ub(a / (arb(3) * pi * sq_d * c2dy_q * (cdy - a) * (cdy - a)))
    # Tail z < -12: e^{5s/2} r_z^{5/2} g_1 <= (a Phi_1(a) / (pi d^{1/4} C^{1/4})) * e^{5s/2} e^{5z/2} / (r_m^2 + C)^2
    #   Wait: e^{5s/2} / ((d r_m^2 + C)^{1/4} (r_m^2 + C)^2) <= d^{-1/4} C^{-1}!
    C_sg_left = ub(a * phi1_a / (pi * (d ** Q(1, 4)) * (C ** Q(5, 4))))
    # Tail z > 26: e^{5s/2} / (d r_m^2 + C)^{1/4} <= d^{-1/4} e^{2 s_1},
    #   r_z^{5/2} / ((d r_z^2 + C)^{1/4} r_z^4) <= d^{-1/4} e^{-2 z}.
    C_sg_right = ub(C_K1_dec * (arb(2) * (s1_192 - y_zg_max)).exp())
    gh_ents = G_hat.entries()
    gh_errs = []
    for j in range(M_A):
        ej = ub(eps_ty * M_sg_s * q_l1_y[j]
                + C_sg_left * (Q(5, 2) * y_min).exp() * qt_l[j][0]
                + C_sg_right * (q_dl1[j] + qt_r[j][0]))
        gh_errs.append(arb(0, ej))
    for i in range(n_snodes):
        base = i * M_A
        for j in range(M_A):
            gh_ents[base + j] += gh_errs[j]
    ctx.prec = 96
    H_hat = arb_mat(n_snodes, M_A, gh_ents) * W_H_scaled.transpose()
    cheb_A = [D_cheb * mat_sub_rows(H_hat, p * Np, (p + 1) * Np) for p in range(n_pan)]
    tlog("Ksg and cheb_A done")

    # Rigorous Chebyshev interpolation error (in l^2 norm over columns j!)
    # On |Im s| <= v_s = 16/100: rho_s = asinh(v_s / hh_pan) = asinh(16/25).
    # sum_j |hat_u_j(s)|^2 <= M_s_base * q_s^l, where
    #   M_s_base = 1 / (pi * sqrt(d * cos(2 v_s)) * (cos(2 v_s) - a)).
    # (For J_A: multiply by lam1 / (1 - lam1) <= inv_gap; for psi_2, psi_4: by qe2, qe4.)
    ctx.prec = 128
    rho_s = (d2_s / hh_pan).asinh()
    cheb_fac = ub(arb(4) * (-(rho_s * Np)).exp() / (arb(1) - (-rho_s).exp()))
    M_s_base = ub(arb(1) / (pi * (d * c2d2).sqrt() * (c2d2 - a)))
    # Also include the coefficient-ball radius when we strip cheb_* to exact midpoints!
    def strip_cheb_and_err(panels, m_bound_sq):
        """Return (mid_panels, eps_l2) such that for all s in [s_0, s_1],
        ||hat_f_true(s) - p_mid(s)||_2 <= eps_l2."""
        err_interp = ub(cheb_fac * m_bound_sq.sqrt())
        mids = []
        rad_max = arb(0)
        for P in panels:
            nr, nc = P.nrows(), P.ncols()
            ents = P.entries()
            mids.append(arb_mat(nr, nc, [v.mid() for v in ents]))
            # For each col j, |sum_m (c_m - c_m_mid) T_m(t)| <= sum_m rad(c_m)
            sq = arb(0)
            for j in range(nc):
                cs_r = arb(0)
                for m in range(nr):
                    cs_r += ents[m * nc + j].rad()
                sq += cs_r * cs_r
            rad_max = arb_max(rad_max, sq.sqrt())
        return mids, ub(err_interp + rad_max)

    cheb_K_mid = {}
    cheb_K_err = {}
    for l in odd_ls:
        cheb_K_mid[l], cheb_K_err[l] = strip_cheb_and_err(cheb_K[l], M_s_base * (qs_d2 ** l))
    cheb_A_mid, cheb_A_err = strip_cheb_and_err(cheb_A, inv_gap * M_s_base * qs_d2)
    cheb_e2_mid, cheb_e2_err = strip_cheb_and_err(cheb_e2, ub(qe2) * M_s_base * (qs_d2 ** 2))
    cheb_e4_mid, cheb_e4_err = strip_cheb_and_err(cheb_e4, ub(qe4) * M_s_base * (qs_d2 ** 4))
    del cheb_K, cheb_A, cheb_e2, cheb_e4

    s0 = s0_192
    C8 = C8_192

    def eval_cheb_batch(s_list, panels_list, prec_eval=53):
        """Given a list of arb points s_list in [s_0, s_1] and a list of
        mid_panels (each a list of n_pan matrices Np x M_k), return a list of
        arb_mat (len(s_list) x M_k) evaluating the Chebyshev polynomials.
        Groups points by panel for fast arb_mat multiplication."""
        old = ctx.prec
        ctx.prec = max(prec_eval, 96)
        try:
            n = len(s_list)
            buckets = [[] for _ in range(n_pan)]
            t_vals = [[] for _ in range(n_pan)]
            s0_e = s0
            hp = Q(1, 2)
            hhp = Q(1, 4)
            inv_hhp = arb(4)
            one = arb(1)
            for idx, sv in enumerate(s_list):
                p = arb_floor_int((sv.mid() - s0_e.mid()) * 2)
                if p < 0:
                    p = 0
                elif p >= n_pan:
                    p = n_pan - 1
                smid = s0_e + hp * p + hhp
                tv = (sv - smid) * inv_hhp
                # Note: if sv sits strictly on a panel boundary (tiny ball), check |tv| <= 1
                # (we allow switching to neighbor if needed)
                if (tv >= -one and tv <= one) is not True:
                    if p + 1 < n_pan:
                        tv2 = (sv - (s0_e + hp * (p + 1) + hhp)) * inv_hhp
                        if (tv2 >= -one and tv2 <= one) is True:
                            p, tv = p + 1, tv2
                    if (tv >= -one and tv <= one) is not True and p > 0:
                        tv2 = (sv - (s0_e + hp * (p - 1) + hhp)) * inv_hhp
                        if (tv2 >= -one and tv2 <= one) is True:
                            p, tv = p - 1, tv2
                check(tv >= -one and tv <= one, f"s={sv} not inside panel {p}")
                buckets[p].append(idx)
                t_vals[p].append(tv)
            outs = []
            for panels in panels_list:
                mc = panels[0].ncols()
                outs.append([None] * (n * mc))
            for p in range(n_pan):
                idxs = buckets[p]
                if not idxs:
                    continue
                nb_p = len(idxs)
                t_ents = []
                ctx.prec = max(prec_eval, 96)
                for tv in t_vals[p]:
                    t_ents.extend(cheb_T_row(tv, Np))
                ctx.prec = prec_eval
                Tm = arb_mat(nb_p, Np, t_ents)
                for k, panels in enumerate(panels_list):
                    mc = panels[p].ncols()
                    res = (Tm * panels[p]).entries()
                    out_k = outs[k]
                    for r_i, orig in enumerate(idxs):
                        out_k[orig * mc : (orig + 1) * mc] = res[r_i * mc : (r_i + 1) * mc]
            return [arb_mat(n, panels_list[k][0].ncols(), outs[k])
                    for k in range(len(panels_list))]
        finally:
            ctx.prec = old

    # Certify Tr(w^2 R_l) for all l in odd_ls (plus small-rank slices and J_A slice!)
    # and Tr(w^2 K_19), using h_w = 1/40 on y in [-6, 8] (561 points).
    ctx.prec = 192
    n_hw = 561  # y = -6 + k/40, k = 0..560
    yw_min = Q(-6)
    yw_max = Q(8)
    yw = [yw_min + Q(k, 40) for k in range(n_hw)]
    rw = [y.exp() for y in yw]
    rw2 = [r * r for r in rw]
    sw = [(r2 + C8_192).log() / 2 for r2 in rw2]
    esw = [s.exp() for s in sw]
    # Exact diagonal K_l(y, y) for odd_ls + [19]
    odd_plus_19 = odd_ls + [19]
    phi_odd19 = make_phi_all_eval(odd_plus_19, l_max=19, k_terms=55)
    tr_wKl_sum = {l: arb(0) for l in odd_plus_19}
    w2_hw = [(r2 + A_192 * A_192) ** Q(-5, 4) for r2 in rw2]
    for i in range(n_hw):
        r2 = rw2[i]
        X = r2 + r2 + C_192
        invX = arb(1) / X
        u = two_a_192 * r2 * invX
        phis = phi_odd19(u)
        invD = (d_192 * r2 + C_192).rsqrt()
        r3 = r2 * rw[i]
        for idx, l in enumerate(odd_plus_19):
            kl = a_pows_192[l] * invD * r3 * ((r2 * invX) ** l) * invX * phis[idx]
            tr_wKl_sum[l] += w2_hw[i] * kl * Q(1, 40)

    # Evaluate J_l and J_A at sw via Chebyshev panels (at prec = 64)
    p_list = [cheb_K_mid[l] for l in odd_ls] + [cheb_A_mid]
    evals_w = eval_cheb_batch(sw, p_list, prec_eval=64)
    ctx.prec = 128
    # Strip bound for int w(y)^2 (K_l(y,y) - sum u_j(y)^2) dy at |Im y| = d2_s = 0.16:
    # Both |K_l(y,y)| and sum |u_j(y)|^2 <= K_l(y, bar y) = e^{(2l+3)u} g_l(e^{2y}, e^{2 bar y})
    # <= M_s_base * q_s^l (for u >= 0), and for u < 0: <= (d/C)^{1/2} e^u * M_s_base * q_s^l
    # (since |d e^{2y} + C| >= C * c2d2 for u < 0, vs d * c2d2 * e^{2u}).
    int_w2_d2 = ub((c2d2 ** Q(-5, 4)) * (Q(2, 5) + w2_max * (d / C).sqrt()))
    # Tails outside [-6, 8]:
    tail_w_left = ub(w2_max * C_K1_diag_left * (arb(5) * yw_min).exp() / 5)
    tail_w_right = ub(M_K1 * Q(2, 5) * (Q(-5, 2) * yw_max).exp())

    tr_wRK = {}
    tr_wRK_sm = {}
    M_sm_spec = {1: 25, 3: 25, 5: 25, 7: 25}
    M_A_sm = 25
    for idx, l in enumerate(odd_ls):
        Mk = M_spec[l]
        Um = evals_w[idx].entries()
        eps_c = cheb_K_err[l]
        col_sq = [arb(0)] * Mk
        err_c_sum = arb(0)
        for i in range(n_hw):
            rat = rw[i] / esw[i]
            fac = (rat ** (2 * l + 3)) * w2_hw[i] * hw
            base = i * Mk
            rsq = arb(0)
            for j in range(Mk):
                v = Um[base + j]
                v2 = v * v
                col_sq[j] += fac * v2
                rsq += v2
            # | ||u_true||^2 - ||u_mid||^2 | <= 2 ||u_mid|| eps_c + eps_c^2
            err_c_sum += fac * (arb(2) * rsq.sqrt() * eps_c + eps_c * eps_c)
        ql = qa ** (l - 1)
        err_tr = ub(eps_tw * arb(2) * M_s_base * (qs_d2 ** l) * int_w2_d2
                    + ql * (tail_w_left + tail_w_right) + err_c_sum)
        tot_u = sum(col_sq, arb(0))
        tr_wRK[l] = ub(tr_wKl_sum[l] - tot_u + err_tr)
        check(tr_wRK[l] >= 0, f"tr_wRK[{l}] negative")
        if l in M_sm_spec:
            ms = M_sm_spec[l]
            tot_sm = sum(col_sq[:ms], arb(0))
            tr_wRK_sm[l] = ub(tr_wKl_sum[l] - tot_sm + err_tr)

    # Tr(w^2 K_19) upper bound
    tr_wK19 = ub(tr_wKl_sum[19]
                 + eps_tw * M_s_base * (qs_d2 ** 19) * int_w2_d2
                 + (qa ** 18) * (tail_w_left + tail_w_right))

    # Small-rank J_A tail: Tr(w (J_A J_A^* - J_{A, :25} J_{A, :25}^*) w)
    Am_w = evals_w[-1].entries()
    tail_A_sum = arb(0)
    for i in range(n_hw):
        rat = rw[i] / esw[i]
        fac = (rat ** 5) * w2_hw[i] * hw
        base = i * M_A
        rsq = arb(0)
        for j in range(M_A_sm, M_A):
            v = Am_w[base + j]
            rsq += v * v
        tail_A_sum += fac * (rsq + arb(2) * rsq.sqrt() * cheb_A_err + cheb_A_err * cheb_A_err)
    tr_wRA_sm = ub(tr_wRA + tail_A_sum
                   + eps_tw * inv_gap * M_s_base * qs_d2 * int_w2_d2
                   + inv_gap * (tail_w_left + tail_w_right))
    tr_wR1 = ub(tr_wRA + tr_wRK[1])
    tr_wR1_sm = ub(tr_wRA_sm + tr_wRK_sm[1])

    # Also compute ||psi_2||_2^2 + ||psi_4||_2^2 on y in [-8, 18], h_y = 1/20 (521 pts)
    ctx.prec = 192
    phi_24 = make_phi_all_eval([2, 4], l_max=4, k_terms=55)
    ce2_list = [arb(v) * Q(1, SCALE) for v in ce2_raw]
    ce4_list = [arb(v) * Q(1, SCALE) for v in ce4_raw]
    ce2_l1 = ub(sum((v.abs_upper() for v in ce2_list), arb(0)))
    ce4_l1 = ub(sum((v.abs_upper() for v in ce4_list), arb(0)))
    psi_norm2_sum = arb(0)
    for k in range(521):
        yk = Q(-8) + Q(k, 20)
        rk = yk.exp()
        rk2 = rk * rk
        idk = (d_192 * rk2 + C_192) ** Q(-1, 4)
        f2 = rk2 * rk * rk.sqrt() * idk * a_pows_192[2]
        f4 = rk2 * rk2 * rk * rk.sqrt() * idk * a_pows_192[4]
        s2 = arb(0)
        s4 = arb(0)
        for j in range(Nz):
            X = rk2 + rz2[j] + C_192
            invX = arb(1) / X
            u = two_a_192 * rk * rz[j] * invX
            p2, p4 = phi_24(u)
            ix3 = invX * invX * invX
            s2 += ce2_list[j] * rz_fac[2][j] * ix3 * p2
            s4 += ce4_list[j] * rz_fac[4][j] * ix3 * invX * invX * p4
        v2 = f2 * s2
        v4 = f4 * s4
        psi_norm2_sum += (v2 * v2 + v4 * v4) * Q(1, 20)
    ctx.prec = 128
    # Strip bound for K_l(u + i dy_s, z_n): |P_l(t)| <= 1, so same M_K1_s and L_K1_s as K_1!
    # Tail: K_l(y, z_n) <= K_1(y, z_n) <= C_K1_dec * e^{-2|y - z_n|}, and z_n in [-3.5, 8.5].
    # For y < -8: |y - z_n| >= 4.5 (and K_1 <= C_K1_left e^{5y/2}, e^{-40}!).
    # For y > 18: |y - z_n| >= 9.5 -> e^{-38}!
    ce_sq = ce2_l1 * ce2_l1 + ce4_l1 * ce4_l1
    psi_norm2_err = ub(ce_sq * (eps_ty * M_K1_s * L_K1_s
                                + C_K1_left * C_K1_left * arb(-40).exp() / 5
                                + C_K1_dec * C_K1_dec * arb(-38).exp() / 4))
    psi_norm2 = add_err(psi_norm2_sum, psi_norm2_err)

    print(f"Part 2 (Nystrom & Chebyshev, {n_pan}x{Np} nodes): "
          f"eps_G <= {fmt_sci_up(eps_G_max)}, cheb_A_err <= {fmt_sci_up(cheb_A_err)}, "
          f"cheb_K1_err <= {fmt_sci_up(cheb_K_err[1])}")
    print(f"  Tr(w R_1 w) <= {fmt_sci_up(tr_wR1)} (sm: {fmt_sci_up(tr_wR1_sm)}, "
          f"R_A_sm: {fmt_sci_up(tr_wRA_sm)}), "
          f"Tr(w K_19 w) <= {fmt_sci_up(tr_wK19)}")
    print("  Tr(w R_l w): " + ", ".join(f"l={l}:{fmt_sci_up(tr_wRK[l], 2)}" for l in odd_ls))
    tlog("Section 2 done")

    # -----------------------------------------------------------------------
    # Section 3: Piecewise upper bound on T_{1,A}(y,y), CS2 constants,
    #            and all complex-strip quadrature-error constants
    # -----------------------------------------------------------------------
    # Build 1050-bin (50 per panel) upper bound on sum_j hat_h_j(s)^2 (for J_A)
    # and on hat_psi2(s)^2, hat_psi4(s)^2.
    ctx.prec = 64
    sub_per_pan = 50
    n_sbins = n_pan * sub_per_pan
    tA_hat_ub = [arb(0)] * n_sbins
    e2_hat_ub = [arb(0)] * n_sbins
    e4_hat_ub = [arb(0)] * n_sbins
    for p in range(n_pan):
        Pa = cheb_A_mid[p]
        Pe2 = cheb_e2_mid[p]
        Pe4 = cheb_e4_mid[p]
        for b in range(sub_per_pan):
            t0_b = -arb(1) if b == 0 else (Q(-1) + Q(2 * b, sub_per_pan)).lower()
            t1_b = arb(1) if b + 1 == sub_per_pan else (Q(-1) + Q(2 * (b + 1), sub_per_pan)).upper()
            tr_row = cheb_T_row_clamped(t0_b, t1_b, Np)
            Tm = arb_mat(1, Np, tr_row)
            vals = (Tm * Pa).entries()
            sq = arb(0)
            for v in vals:
                u = v.abs_upper()
                sq += u * u
            nrm = sq.sqrt() + cheb_A_err
            idx_b = p * sub_per_pan + b
            tA_hat_ub[idx_b] = ub(nrm * nrm)
            v2 = (Tm * Pe2)[0, 0].abs_upper() + cheb_e2_err
            v4 = (Tm * Pe4)[0, 0].abs_upper() + cheb_e4_err
            e2_hat_ub[idx_b] = ub(v2 * v2)
            e4_hat_ub[idx_b] = ub(v4 * v4)
    ctx.prec = 128
    # Note: for r >= 0, r^{-3} T_{1,A}(ln r, ln r) = r^2 e^{-5s} sum_j hat_h_j(s)^2
    #   <= e^{-3s} * tA_hat_ub[bin(s)] (for s <= s1), and for s > s1: <= inv_gap * M_K1 * r^{-3}.
    # Also r^{-3} K_1(ln r, ln r) = (a / pi) * r^2 * Phi_1(2 a r^2 / (2 r^2 + C)) / (sqrt(d r^2 + C) (2 r^2 + C)^2)
    #   <= (a * Phi_1(a) / pi) * r^2 / (sqrt(d r^2 + C) (2 r^2 + C)^2).
    M_T1_crude = ub(inv_gap * M_K1)
    # Also r^{-3} K_1(ln r, ln r) <= M_K1_r3 for all r >= 0:
    def k1_r3_ub(r_lo, r_hi):
        """Upper bound on r^{-3} K_1(ln r, ln r) for r in [r_lo, r_hi]."""
        # u = 2 a r^2 / (2 r^2 + C) <= u_hi at r_hi; r^2 / (2 r^2 + C) <= r_hi^2 / (2 r_hi^2 + C)
        r2_lo = r_lo * r_lo
        r2_hi = r_hi * r_hi
        u_hi = arb_min(two_a * r2_hi / (two * r2_hi + C), a)
        den_lo = pi * (d * r2_lo + C).sqrt() * (two * r2_lo + C)
        return ub(Q(1, 2) * u_hi * phi1_128(u_hi) / den_lo)

    def sbin_r3_ub(r_lo, r_hi, table, l_pow, inf_hat):
        """Upper bound on (r/e^s)^{2 l_pow} e^{-3s} table(s) for r in [r_lo, r_hi]."""
        r2_lo = r_lo * r_lo
        r2_hi = r_hi * r_hi
        s_lo = (r2_lo + C8).log() / 2
        s_hi = (r2_hi + C8).log() / 2
        b0 = max(0, arb_floor_int((s_lo - s0) * (2 * sub_per_pan)))
        b1 = arb_ceil_int((s_hi - s0) * (2 * sub_per_pan)) - 1
        if b1 < b0:
            b1 = b0
        mx = arb(0)
        for b in range(b0, min(b1, n_sbins - 1) + 1):
            mx = arb_max(mx, table[b])
        if b1 >= n_sbins:
            mx = arb_max(mx, inf_hat)
        rat2 = r2_hi / (r2_hi + C8)
        return ub((rat2 ** l_pow) * ((r2_lo + C8) ** Q(-3, 2)) * mx)

    tA_inf_hat = ub(inv_gap * M_s_base * qs_d2)
    e2_inf_hat = ub(ub(qe2) * M_s_base * (qs_d2 ** 2))
    e4_inf_hat = ub(ub(qe4) * M_s_base * (qs_d2 ** 4))

    def tA_r3_ub(r_lo, r_hi):
        """Upper bound on r^{-3} T_{1,A}(ln r, ln r) for r in [r_lo, r_hi]."""
        return sbin_r3_ub(r_lo, r_hi, tA_hat_ub, 1, tA_inf_hat)

    def tmid_r3_ub(r_lo, r_hi):
        return ub(k1_r3_ub(r_lo, r_hi) + tA_r3_ub(r_lo, r_hi))

    def ko_diag_ub(r_lo, r_hi):
        """Upper bound on K_o(v, v) = (1/(4 pi^2 D)) * (1/(2(1-a)r^2+C) - 1/(2(1+a)r^2+C))."""
        r2_lo = r_lo * r_lo
        return ub(arb(1) / (arb(4) * pi * pi * (d * r2_lo + C).sqrt()
                            * (two * (arb(1) - a) * r2_lo + C)))

    # CS2 constants: sup_{c in [-1, 1]} int_R (1 + rho^2)^{3/4} rho^{1/2} f(r_v) dx
    # (rho = e^x, r_v = sqrt(rho^2 + 2 A c rho + A^2)).
    # Compute on x in [-12, 8] (400 bins) x c in [-1, 1] (60 bins) + analytic tails.
    def cs2_sup_c(f_ub, f_at_A_ub, f_inf_coef):
        """f_at_A_ub >= sup_{r in [A - e^{-12}, A + e^{-12}]} f(r),
        f_inf_coef: f(r) <= f_inf_coef * r^{-3} for r >= e^8 - A."""
        nx_b = 400
        nc_b = 60
        hx_b = Q(20, nx_b)
        hc_b = Q(2, nc_b)
        best = arb(0)
        for ic in range(nc_b):
            ca = Q(-1) + hc_b * ic
            cb = ca + hc_b
            tot = arb(0)
            for ix in range(nx_b):
                xa = Q(-12) + hx_b * ix
                xb = xa + hx_b
                ra, rb = xa.exp(), xb.exp()
                # r^2 = rho^2 + 2 A c rho + A^2: min at c = ca, max at c = cb
                # As fn of rho, (rho + A ca)^2 + A^2 (1 - ca^2)
                if ra >= -A * ca:
                    r2_lo = ra * ra + two * A * ca * ra + A2
                elif rb <= -A * ca:
                    r2_lo = rb * rb + two * A * ca * rb + A2
                else:
                    r2_lo = A2 * (arb(1) - ca * ca)
                r2_lo = arb_max(r2_lo.lower(), arb(0))
                r2_hi = arb_max(ra * ra + two * A * cb * ra + A2,
                                rb * rb + two * A * cb * rb + A2)
                fac_hi = ((arb(1) + rb * rb) ** Q(3, 4)) * rb.sqrt()
                tot += fac_hi * f_ub(r2_lo.sqrt(), r2_hi.sqrt())
            best = arb_max(best, tot * hx_b)
        # Left tail x < -12: (1 + e^{-24})^{3/4} * int_{-inf}^{-12} e^{x/2} dx = 2 e^{-6}
        tl = ((arb(1) + arb(-24).exp()) ** Q(3, 4)) * two * arb(-6).exp() * f_at_A_ub
        # Right tail x > 8: (1 + rho^2)^{3/4} rho^{1/2} <= (1 + e^{-16})^{3/4} rho^2,
        # r >= rho * (1 - A e^{-8}), int_8^inf e^{-x} dx = e^{-8}.
        rf8 = arb(1) - A * arb(-8).exp()
        tr = (((arb(1) + arb(-16).exp()) ** Q(3, 4))
              / (rf8 * rf8 * rf8) * arb(-8).exp() * f_inf_coef)
        return ub(best + tl + tr)

    e_m12 = arb(-12).exp()
    rA_lo, rA_hi = lb(A - e_m12), ub(A + e_m12)
    CS2_Tmid = cs2_sup_c(tmid_r3_ub, tmid_r3_ub(rA_lo, rA_hi), M_T1_crude)
    CS2_K1 = cs2_sup_c(k1_r3_ub, k1_r3_ub(rA_lo, rA_hi), M_K1)
    CS2_T1_crude = ub(inv_gap * CS2_K1)
    ko_inf = ub(arb(1) / (arb(8) * pi * pi * sq_d * (arb(1) - a)))
    CS2_Ko = cs2_sup_c(ko_diag_ub, ko_diag_ub(rA_lo, rA_hi), ko_inf)

    # L = 1+ split-CS integrals at X0 = 3/2:
    # I_le = int_{-1}^1 dc int_{-inf}^{X0} rho^{1/2} (1+rho^2)^{5/4} a0(x, c) dx
    # I_gt = int_{-1}^1 dc int_{X0}^{inf} rho^{1/2} (1+rho^2)^{3/4} a0(x, c) dx
    # J_gt = int_{-1}^1 dc int_{X0}^{inf} sqrt(a0(x, c)) dx
    # where a0(x, c) = r^{-3} [ (3/4) s_u^2 T_{1,mid} + (P_tilde_3^1(t_u))^2 K_3 / (1 - lam3) ].
    # Note (P_tilde_3^1(t))^2 = (21/32) (1 - t^2) (5 t^2 - 1)^2, and K_3 <= q_a^2 K_1!
    # Also compute the same for a_e(x, c) = r^{-3} [ (P_tilde_2^1)^2 K_2 + (P_tilde_4^1)^2 K_4 ]
    # (actually (5/4 + 9/4) * q_a * K_1, since |psi_e><psi_e|/D_e <= K_2 + K_4!).
    X0 = Q(3, 2)
    def compute_l1p_cs():
        nc_b = 80
        hc_b = Q(2, nc_b)
        I_le = arb(0)
        I_gt = arb(0)
        J_gt = arb(0)
        Ie_le = arb(0)
        Ie_gt = arb(0)
        Je_gt = arb(0)
        # x in [-12, 1.5] (540 bins of 1/40) and [1.5, 8.0] (260 bins of 1/40)
        hx_b = Q(1, 40)
        c_k3 = ub(qa2 / (arb(1) - lam3))
        c_ke = ub(Q(7, 2) * qa)  # tail fallback: (5/4 + 9/4) * q_a
        inv_qe_lo = ub(arb(1) / lb(qe))
        # Precompute exp(x) for speed
        x_exps = [(Q(-12) + hx_b * ix).exp() for ix in range(801)]
        for ic in range(nc_b):
            ca = Q(-1) + hc_b * ic
            cb = ca + hc_b
            c_iv = ball_iv(ca, cb)
            s2_hi = ub(arb(1) - arb_min(ca * ca, cb * cb) if (ca >= 0 or cb <= 0) else arb(1))
            for ix in range(800):
                ra, rb = x_exps[ix], x_exps[ix + 1]
                if ra >= -A * ca:
                    r2_lo = ra * ra + two * A * ca * ra + A2
                elif rb <= -A * ca:
                    r2_lo = rb * rb + two * A * ca * rb + A2
                else:
                    r2_lo = A2 * (arb(1) - ca * ca)
                r2_lo = arb_max(r2_lo.lower(), arb(0))
                r2_hi = arb_max(ra * ra + two * A * cb * ra + A2,
                                rb * rb + two * A * cb * rb + A2)
                r_lo, r_hi = r2_lo.sqrt(), r2_hi.sqrt()
                if r2_lo > 0:
                    su2_hi = arb_min(arb(1), rb * rb * s2_hi / r2_lo)
                    uz_iv = ball_iv(ra, rb) * c_iv + A
                    uz_lo, uz_hi = uz_iv.lower(), uz_iv.upper()
                    tu_iv = ball_iv(
                        arb_max(-arb(1), uz_lo / r_hi if uz_lo >= 0 else uz_lo / r_lo),
                        arb_min(arb(1), uz_hi / r_lo if uz_hi >= 0 else uz_hi / r_hi),
                    )
                    p31_hi = arb_min(Q(7, 4), Q(21, 32) * su2_hi * ((arb(5) * tu_iv * tu_iv - arb(1)) ** 2).upper())
                else:
                    su2_hi = arb(1)
                    p31_hi = Q(7, 4)
                k1u = k1_r3_ub(r_lo, r_hi)
                tmu = k1u + tA_r3_ub(r_lo, r_hi)
                a0u = Q(3, 4) * su2_hi * tmu + p31_hi * c_k3 * k1u
                # |psi_e|^2 / D_e <= |psi_e|^2 / q_e <= (2/q_e) * (p21 * psi2^2 + p41 * psi4^2)
                p21_hi = arb_min(Q(5, 4), Q(15, 4) * su2_hi)
                p41_hi = arb_min(Q(9, 4), Q(45, 2) * su2_hi)
                e2u = sbin_r3_ub(r_lo, r_hi, e2_hat_ub, 2, e2_inf_hat)
                e4u = sbin_r3_ub(r_lo, r_hi, e4_hat_ub, 4, e4_inf_hat)
                aeu = two * inv_qe_lo * (p21_hi * e2u + p41_hi * e4u)
                wt = hx_b * hc_b
                if ix < 540:  # xb <= 1.5
                    f_le = rb.sqrt() * ((arb(1) + rb * rb) ** Q(5, 4))
                    I_le += wt * f_le * a0u
                    Ie_le += wt * f_le * aeu
                else:
                    f_gt = rb.sqrt() * ((arb(1) + rb * rb) ** Q(3, 4))
                    I_gt += wt * f_gt * a0u
                    J_gt += wt * a0u.sqrt()
                    Ie_gt += wt * f_gt * aeu
                    Je_gt += wt * aeu.sqrt()
        # Left tail x < -12 (int dc = 2):
        k1A = k1_r3_ub(rA_lo, rA_hi)
        a0A = Q(3, 4) * tmid_r3_ub(rA_lo, rA_hi) + Q(7, 4) * c_k3 * k1A
        aeA = c_ke * k1A
        fl_t = two * ((arb(1) + arb(-24).exp()) ** Q(5, 4)) * two * arb(-6).exp()
        I_le += fl_t * a0A
        Ie_le += fl_t * aeA
        # Right tail x > 8 (int dc = 2):
        a0_inf = Q(3, 4) * M_T1_crude + Q(7, 4) * c_k3 * M_K1
        ae_inf = c_ke * M_K1
        rf = arb(1) - A * arb(-8).exp()
        fr_t = two * ((arb(1) + arb(-16).exp()) ** Q(3, 4)) / (rf * rf * rf) * arb(-8).exp()
        I_gt += fr_t * a0_inf
        Ie_gt += fr_t * ae_inf
        # J_gt tail: 2 * sqrt(a0_inf) * rf^{-3/2} * int_8^inf e^{-3x/2} dx = (4/3) e^{-12}
        fj_t = Q(4, 3) * (rf ** Q(-3, 2)) * arb(-12).exp()
        J_gt += fj_t * a0_inf.sqrt()
        Je_gt += fj_t * ae_inf.sqrt()
        return ub(I_le), ub(I_gt), ub(J_gt), ub(Ie_le), ub(Ie_gt), ub(Je_gt)

    I_le, I_gt, J_gt, Ie_le, Ie_gt, Je_gt = compute_l1p_cs()

    # Bound b_gt_max = sup_{r in [0, A + e^{-X0}]} sum_{l >= 19 odd} ((2l+1)/4) r^{-3} K_l(ln r, ln r)
    ctx.prec = 192
    rv_max = ub(A_192 + (-Q(3, 2)).exp())
    rv2_m = rv_max * rv_max
    q_gt = ub(two_a_192 * rv2_m / (arb(2) * rv2_m + C_192
              + ((arb(2) * rv2_m + C_192) ** 2 - (two_a_192 * rv2_m) ** 2).sqrt()))
    k19_rv_max = arb(0)
    for k in range(50):
        ra = rv_max * Q(k, 50)
        rb = rv_max * Q(k + 1, 50)
        u_hi = two_a_192 * rb * rb / (arb(2) * rb * rb + C_192)
        p19 = phi_19_192(u_hi)[0]
        den_lo = pi_192 * (d_192 * ra * ra + C_192).sqrt() * (arb(2) * ra * ra + C_192)
        val = ((u_hi / 2) ** 19) * p19 / den_lo
        k19_rv_max = arb_max(k19_rv_max, val)
    q2g = q_gt * q_gt
    s_gt = Q(1, 4) * (arb(39) / (arb(1) - q2g) + arb(4) * q2g / ((arb(1) - q2g) ** 2))
    b_gt_max = ub(k19_rv_max * s_gt)
    ctx.prec = 128

    # Helper for 1D RKHS strip integral at a lower bound c_lo on cos(theta):
    # r^2 = (scale * rho)^2 + 2 (scale * rho) shift c + shift^2 >= min at c = c_lo.
    def r2_min_c(u_lo, u_hi, shift, c_lo):
        sc = -shift * c_lo
        if u_lo >= sc:
            v = u_lo * u_lo + two * shift * c_lo * u_lo + shift * shift
        elif u_hi <= sc:
            v = u_hi * u_hi + two * shift * c_lo * u_hi + shift * shift
        else:
            v = shift * shift * (arb(1) - c_lo * c_lo)
        return arb_max(v.lower(), arb(0))

    def rkhs_strip_at_c(pr, qr, c0, scale, shift, c_lo_list):
        """Return list of upper bounds on int_R psi(e^x, c) psi(e^{-x}, c) dx
        for each c >= c_lo in c_lo_list."""
        check(pr > qr and c0 > 0, "rkhs_strip_at_c invalid")
        d0 = C - (d / 2) * (C - c0)
        check(d0 > 0, "d0 <= 0")
        L0 = (pr / qr) * (pr / (pr - qr)).log()
        pref = two * L0 / pi
        Xc = Q(8)
        nb_x = 160
        hxb = (two * Xc) / nb_x
        exps = [(-Xc + hxb * i).exp() for i in range(nb_x + 1)]
        sc_eff = scale - shift * (-Xc).exp()
        check(sc_eff > 0, "sc_eff <= 0")
        psi_0 = (pref / (d0.sqrt() * c0)).sqrt()
        psi_inf = (pref / ((d * pr).sqrt() * two * pr)).sqrt() * (sc_eff ** Q(-3, 2))
        tail = two * psi_0 * psi_inf * Q(2, 3) * (Q(-3, 2) * Xc).exp()
        out = []
        for c_lo in c_lo_list:
            tot = arb(0)
            for i in range(nb_x):
                ra, rb = exps[i], exps[i + 1]
                r1s = r2_min_c(scale * ra, scale * rb, shift, c_lo)
                r2s = r2_min_c(scale / rb, scale / ra, shift, c_lo)
                p1 = pref / ((d * pr * r1s + d0).sqrt() * (two * pr * r1s + c0))
                p2 = pref / ((d * pr * r2s + d0).sqrt() * (two * pr * r2s + c0))
                tot += (p1 * p2).sqrt()
            out.append(ub(tot * hxb + tail))
        return out

    def rkhs_theta_avg(pr, qr, c0, scale, shift, n_th=80):
        """Return (avg, avg_sq) of I(cos(th_0)) over th_0 in [0, pi]."""
        c_los = [(pi * Q(k + 1, n_th)).cos().lower() for k in range(n_th)]
        vals = rkhs_strip_at_c(pr, qr, c0, scale, shift, c_los)
        m1 = sum(vals, arb(0)) / n_th
        m2 = sum((v * v for v in vals), arb(0)) / n_th
        return ub(m1), ub(m2)

    # Shared Fejer-1 grid size Nc = 88 for L = 1+, 3D PW, and L = 0..3
    Nc_shared = 88
    th_sh, c_sh, s_sh, w_sh = fejer1_rule(Nc_shared)

    # x-strip RKHS constants (v_x = 14/100, gamma = 7/20), weighted over Fejer-1 nodes c_sh
    vx_r = Q(14, 100)
    tv = vx_r.tan()
    tv2 = tv * tv
    gam_x = Q(7, 20)
    pr_x = arb(1) - tv2 * (arb(1) + gam_x)
    qr_x = a * (arb(1) + tv2 * (arb(1) + gam_x))
    c0_x = C - two * (arb(1) + a) * tv2 * (arb(1) + arb(1) / gam_x) * A2
    den_x = pr_x + (pr_x * pr_x - qr_x * qr_x).sqrt()
    ux = ((arb(1) + tv) ** 2) / den_x
    vx_c = A2 * tv2 / c0_x
    R_x = ub(a * (ux + vx_c))
    hx = Q(1, 20)
    Ix_at_c = rkhs_strip_at_c(pr_x, qr_x, c0_x, vx_r.cos(), A, [c.lower() for c in c_sh])
    # Ix_int = (1/2) * sum_j w_j I_x(c_j) (so 2 * Ix_int = sum_j w_j I_x(c_j))
    Ix_int = ub(sum((w_sh[j] * Ix_at_c[j] for j in range(Nc_shared)), arb(0)) / 2)
    # Also real-line I0_tk = sup_c max(int, hx*sum) sqrt(tmid_r3(u) * k1_r3(v)) (for Mx_357)
    def real_tk_int_sum_sup():
        Xc = Q(8); nb_x = 160; hxb = (two * Xc) / nb_x
        exps = [(-Xc + hxb * i).exp() for i in range(nb_x + 1)]
        em8_ = (-Xc).exp(); rf_ = arb(1) - A * em8_
        tmA_ = tmid_r3_ub(A - em8_, A + em8_); k1A_ = k1_r3_ub(A - em8_, A + em8_)
        tz_ = (M_T1_crude.sqrt() * k1A_.sqrt() + tmA_.sqrt() * M_K1.sqrt()) * (rf_ ** Q(-3, 2))
        tail_ = tz_ * (Q(2, 3) + hx) * (Q(-3, 2) * Xc).exp()
        best = arb(0)
        for j in range(Nc_shared):
            cl = c_sh[j].lower(); ch_ = c_sh[j].upper()
            tot = arb(0)
            for i in range(nb_x):
                ra, rb = exps[i], exps[i + 1]
                r1l = r2_min_c(ra, rb, A, cl).sqrt()
                r1h = arb_max(ra*ra + two*A*ch_*ra + A2, rb*rb + two*A*ch_*rb + A2).sqrt()
                r2l = r2_min_c(arb(1)/rb, arb(1)/ra, A, cl).sqrt()
                r2h = arb_max(arb(1)/(ra*ra) + two*A*ch_/ra + A2, arb(1)/(rb*rb) + two*A*ch_/rb + A2).sqrt()
                tot += (tmid_r3_ub(r1l, r1h) * k1_r3_ub(r2l, r2h)).sqrt()
            best = arb_max(best, tot * hxb + tail_)
        return ub(best)
    I0_tk_sup = real_tk_int_sum_sup()

    # theta-strip RKHS constants (v_t = 1/4 = 0.25), L1-averaged over theta_0 in [0, pi]
    vt_r = Q(1, 4)
    sv_t = vt_r.sinh()
    cv_t = vt_r.cosh()
    ev_t = vt_r.exp()
    c0_t = C - two * (arb(1) + a) * A2 * sv_t * sv_t
    den_t = arb(1) + sq_d
    R_t = ub(a * (ev_t * ev_t / den_t + ((A * sv_t * ev_t) ** 2) / c0_t))
    It_int, _ = rkhs_theta_avg(arb(1), a, c0_t, arb(1), A * cv_t, n_th=80)

    # v_t = 28/100 for 3D PW trace, L1-averaged over theta_0 in [0, pi]
    vt_pw = Q(28, 100)
    sv_pw = vt_pw.sinh()
    cv_pw = vt_pw.cosh()
    c0_pw = C - two * (arb(1) + a) * A2 * sv_pw * sv_pw
    R_t_pw28 = ub(a * (arb(1) / den_t + (A2 * sv_pw * sv_pw) / c0_pw))
    _, It_pw_sq_avg = rkhs_theta_avg(arb(1), a, c0_pw, arb(1), A * cv_pw, n_th=80)
    # K_o integral squared averaged over theta_0 in [0, pi] at v_t = 28/100:
    d0_pw = C - (d / 2) * (C - c0_pw)
    L0_pw = (arb(1) / a) * (arb(1) / (arb(1) - a)).log()
    def pw_theta_ko_sq_avg(n_th=80):
        pref = two * L0_pw / pi
        Xc = Q(8); nb_x = 160; hxb = (two * Xc) / nb_x
        exps = [(-Xc + hxb * i).exp() for i in range(nb_x + 1)]
        sh_ = A * cv_pw
        sc = arb(1) - sh_ * (-Xc).exp()
        check(sc > 0, "pw_theta_ko sc <= 0")
        psi0_ = (pref / (d0_pw.sqrt() * c0_pw)).sqrt()
        phik0_ = (d0_pw ** Q(-1, 4)) * (c0_pw / 2).rsqrt()
        t_r = (pref / (sq_d * two)).sqrt() * (sc ** Q(-3, 2)) * phik0_
        t_l = psi0_ * (d ** Q(-1, 4)) * (arb(1) - a).rsqrt() * (sc ** Q(-3, 2))
        tail = (t_r + t_l) * Q(2, 3) * (Q(-3, 2) * Xc).exp()
        sq_sum = arb(0)
        for k in range(n_th):
            cl = (pi * Q(k + 1, n_th)).cos().lower()
            tot = arb(0)
            for i in range(nb_x):
                ra, rb = exps[i], exps[i + 1]
                r1s = r2_min_c(ra, rb, sh_, cl)
                r2s = r2_min_c(arb(1) / rb, arb(1) / ra, sh_, cl)
                pt = (pref / ((d * r1s + d0_pw).sqrt() * (two * r1s + c0_pw))).sqrt()
                pk = ((d * r2s + d0_pw) ** Q(-1, 4)) * ((arb(1) - a) * r2s + c0_pw / 2).rsqrt()
                tot += pt * pk
            v = tot * hxb + tail
            sq_sum += v * v
        return ub(sq_sum / n_th)
    It_pw_ko_sq_avg = pw_theta_ko_sq_avg()

    # Wide x-strip (v_x = 1/4 = 0.25, gamma = 7/10) for 3D PW trace (x shifted, x' real)
    vx_w = Q(1, 4)
    ch = (vx_w / 2).cos()
    sh = (vx_w / 2).sin()
    cvx = vx_w.cos()
    gam_w = Q(7, 10)
    p0_w = ch * ch - (arb(1) + gam_w) * sh * sh
    q0_w = a * (ch * ch + (arb(1) + gam_w) * sh * sh)
    c0P_w = C * cvx - (arb(1) + arb(1) / gam_w) * arb(4) * A2 * sh * sh
    c0Q_w = a * (arb(1) + arb(1) / gam_w) * arb(4) * A2 * sh * sh
    cr0_w = p0_w - q0_w
    crn_w = cvx - a
    c0_w = c0P_w - c0Q_w
    check(cr0_w > 0 and crn_w > 0 and c0_w > 0, "wide x-strip condition failed")
    u_max_w = arb_max(arb_max(q0_w / p0_w, a / cvx), c0Q_w / c0P_w)
    check(u_max_w < arb(1), "u_max_w >= 1")
    Lx_w = (-(arb(1) - u_max_w).log()) / u_max_w
    # Re(e^{-i vx}(d r_u^2 + C)) >= d_r r_0^2 + d_0 (using gamma = 1: |w_I|^2 <= sh^2(2 r_0^2 + 8 A^2))
    dr_w = d * (ch * ch - two * sh * sh)
    d0_w = C * cvx - arb(8) * d * A2 * sh * sh
    check(dr_w > 0 and d0_w > 0, "wide x-strip d condition failed")
    c_g1_w = ub(arb(4) * a * Lx_w / pi)
    # Factored majorants for |T_{1,mid}(u(x+i vx), u(x'))| <= (3/4pi) * (alpha_k(r0)*beta_k(r0') + alpha_A(r0)*beta_A(r0'))
    # Using P_0 = p0_w r0^2 + cvx r0'^2 + c0P_w >= 2 sqrt(p0_w r0^2 + c0P_w/2) sqrt(cvx r0'^2 + c0P_w/2):
    #   P_0^2 >= 4 (p0_w r0^2 + c0P_w/2) (cvx r0'^2 + c0P_w/2).
    # And |u_z| <= (ch + sh) r0 + 2 A sh.
    c_A_w = ub(c_g1_w * (inv_gap / (arb(12) * sq_d * cvx * cvx)).sqrt())

    def compute_wide_strip_M():
        # Compute 8 pi^2 int_{-1}^1 dc (I_z(c) * I_r(c)) and also discrete sum version!
        nc_b = 20
        hc_b = Q(2, nc_b)
        nx_b = 160
        Xc = Q(8)
        hx_b = (two * Xc) / nx_b

        def r_bounds(xa, xb, ca, cb):
            ra, rb = xa.exp(), xb.exp()
            if ra >= -A * ca:
                r2_lo = ra * ra + two * A * ca * ra + A2
            elif rb <= -A * ca:
                r2_lo = rb * rb + two * A * ca * rb + A2
            else:
                r2_lo = A2 * (arb(1) - ca * ca)
            r2_lo = arb_max(r2_lo.lower(), arb(0))
            r2_hi = arb_max(ra * ra + two * A * cb * ra + A2,
                            rb * rb + two * A * cb * rb + A2)
            return r2_lo.sqrt(), r2_hi.sqrt()

        def uz_hi(r_hi):
            return (ch + sh) * r_hi + two * A * sh

        def ak(r_lo, r_hi):
            return (c_g1_w / 2) * uz_hi(r_hi) / (((dr_w * r_lo * r_lo + d0_w) ** Q(1, 4))
                                                 * (p0_w * r_lo * r_lo + c0P_w / 2))
        def bk(r_lo, r_hi):
            return (r_hi / 2) / (((d * r_lo * r_lo + C) ** Q(1, 4))
                                 * (cvx * r_lo * r_lo + c0P_w / 2))
        def aA(r_lo, r_hi):
            return c_A_w * uz_hi(r_hi) / (((dr_w * r_lo * r_lo + d0_w) ** Q(1, 4))
                                          * (p0_w * r_lo * r_lo + c0P_w))
        def bA(r_lo, r_hi):
            return tA_r3_ub(r_lo, r_hi).sqrt()

        # Combine: |T_{1,mid}| <= (3/4pi) * aT(r0) * bT(r0') where aT = max(ak, aA)?
        # Better: ak*bk + aA*bA <= (ak + aA) * max(bk, bA) or keep 2 terms:
        # Actually |T_{1,mid}| <= (3/4pi) * (ak/s * (s*bk) + aA * bA); use s=1 and 2x2 sum!
        def ako(r_lo):
            return ((dr_w * r_lo * r_lo + d0_w) ** Q(-1, 4)) * (cr0_w * r_lo * r_lo + c0_w / 2).rsqrt()
        def bko(r_lo):
            return ((d * r_lo * r_lo + C) ** Q(-1, 4)) * (crn_w * r_lo * r_lo + c0_w / 2).rsqrt()

        # Tail constants for |x| > 8 (r >= (1 - A e^{-8}) e^{|x|}, r_other in [A - e^{-8}, A + e^{-8}])
        em8 = (-Xc).exp()
        rf = arb(1) - A * em8
        rf_hi = arb(1) + A * em8
        ro_lo, ro_hi = lb(A - em8), ub(A + em8)
        uz_inf = (ch + sh) * rf_hi + two * A * sh * em8
        ak_inf = (c_g1_w / 2) * uz_inf / ((dr_w ** Q(1, 4)) * p0_w * (rf ** Q(5, 2)))
        bk_inf = (rf_hi / 2) / ((d ** Q(1, 4)) * cvx * (rf ** Q(5, 2)))
        aA_inf = c_A_w * uz_inf / ((dr_w ** Q(1, 4)) * p0_w * (rf ** Q(5, 2)))
        bA_inf = M_T1_crude.sqrt() * (rf ** Q(-3, 2))
        ako_inf = (dr_w ** Q(-1, 4)) * cr0_w.rsqrt() * (rf ** Q(-3, 2))
        bko_inf = (d ** Q(-1, 4)) * crn_w.rsqrt() * (rf ** Q(-3, 2))
        tf = Q(2, 3) * (Q(-3, 2) * Xc).exp()

        # Each half-open bin [xa, xb) of width 1/10 = 2 * hx contains exactly 2 grid
        # points of step hx = 1/20; x = +8 is absorbed in tf_d below.
        M11_int = arb(0)
        M13_int = arb(0)
        M11_sup = arb(0)
        M13_sup = arb(0)
        c_T = Q(3, 4) / pi
        # |K_o| <= (1/(4 pi^2)) * (1/(P0-Q0) + 1/P0) <= 1/(2 pi^2 (P0-Q0))
        #   <= 1/(4 pi^2) * ako(r0) * bko(r0') (from AM-GM factor 2).
        c_ko = arb(1) / (arb(4) * pi * pi)
        for ic in range(nc_b):
            ca = Q(-1) + hc_b * ic
            cb = ca + hc_b
            # 4 pairs (u in {k, A}, v in {k, A}) + 2 pairs (u in {k, A}, v = ko)
            iz = [arb(0)] * 6
            ir = [arb(0)] * 6
            for ix in range(nx_b):
                xa = -Xc + hx_b * ix
                xb = xa + hx_b
                u_lo, u_hi = r_bounds(xa, xb, ca, cb)
                v_lo, v_hi = r_bounds(-xb, -xa, ca, cb)
                aku, aAu = ak(u_lo, u_hi), aA(u_lo, u_hi)
                bku, bAu = bk(u_lo, u_hi), bA(u_lo, u_hi)
                akv, aAv = ak(v_lo, v_hi), aA(v_lo, v_hi)
                bkv, bAv = bk(v_lo, v_hi), bA(v_lo, v_hi)
                akov, bkov = ako(v_lo), bko(v_lo)
                iz[0] += aku * akv; ir[0] += bku * bkv
                iz[1] += aku * aAv; ir[1] += bku * bAv
                iz[2] += aAu * akv; ir[2] += bAu * bkv
                iz[3] += aAu * aAv; ir[3] += bAu * bAv
                iz[4] += aku * akov; ir[4] += bku * bkov
                iz[5] += aAu * akov; ir[5] += bAu * bkov
            # Add tails (x > 8 and x < -8)
            ako_o, bko_o = ako(ro_lo), bko(ro_lo)
            ak_o, bk_o = ak(ro_lo, ro_hi), bk(ro_lo, ro_hi)
            aA_o, bA_o = aA(ro_lo, ro_hi), bA(ro_lo, ro_hi)
            tz = [
                two * ak_inf * ak_o,
                ak_inf * aA_o + ak_o * aA_inf,
                aA_inf * ak_o + aA_o * ak_inf,
                two * aA_inf * aA_o,
                ak_inf * ako_o + ak_o * ako_inf,
                aA_inf * ako_o + aA_o * ako_inf,
            ]
            tr_ = [
                two * bk_inf * bk_o,
                bk_inf * bA_o + bk_o * bA_inf,
                bA_inf * bk_o + bA_o * bk_inf,
                two * bA_inf * bA_o,
                bk_inf * bko_o + bk_o * bko_inf,
                bA_inf * bko_o + bA_o * bko_inf,
            ]
            # Note each bin [xa, xb) contains EXACTLY 2 grid points of step hx = 0.05
            # (since hx_b = 0.1 = 2 * hx), and x = +8 is bounded by hx * tz * e^{-3 Xc / 2}.
            tf_d = tf + hx * (Q(-3, 2) * Xc).exp()
            iz_f = [iz[m] * hx_b + tz[m] * tf_d for m in range(6)]
            ir_f = [ir[m] * hx_b + tr_[m] * tf_d for m in range(6)]
            m11_c = (c_T * c_T) * sum((iz_f[m] * ir_f[m] for m in range(4)), arb(0))
            m13_c = (c_T * c_ko * (iz_f[4] * ir_f[4] + iz_f[5] * ir_f[5])
                     + c_T * c_T * (iz_f[0] * ir_f[0] + iz_f[2] * ir_f[2]))
            M11_int += hc_b * m11_c
            M13_int += hc_b * m13_c
            M11_sup = arb_max(M11_sup, m11_c)
            M13_sup = arb_max(M13_sup, m13_c)
        ep2 = arb(8) * pi * pi
        return ub(ep2 * M11_int), ub(ep2 * M13_int), ub(ep2 * two * M11_sup), ub(ep2 * two * M13_sup)

    M11_w, M13_w, M11_w_sup, M13_w_sup = compute_wide_strip_M()

    # Check Laplace C_{l, m} constants (for (1, 1), r P_tilde_1^1 = sqrt(3/4) u_perp directly)
    def C_lm(l, m):
        if l == 1 and m == 1:
            return ub(Q(3, 4).sqrt())
        return ub(arb_from_frac(
            Fraction((2 * l + 1) * ifact(l + m) * ifact(l - m), 2 * ifact(l) * ifact(l))
        ).sqrt())

    # Real-line tail bound for hx * sum_{|n*hx| > X} r_u^{-3/2} sqrt(A(y_u)) r_v^{-3/2} sqrt(B(y_v))
    # For x > X (with X >= 5): r_u >= (1 - A e^{-X}) e^x, r_v in [A - e^{-X}, A + e^{-X}].
    def real_x_tail(X_cut, a_inf, a_at_A, b_inf, b_at_A):
        emX = (-X_cut).exp()
        rf = arb(1) - A * emX
        check(rf > 0, "X_cut too small")
        tf = Q(2, 3) * (Q(-3, 2) * X_cut).exp() * (rf ** Q(-3, 2))
        return ub(tf * (a_inf.sqrt() * b_at_A.sqrt() + a_at_A.sqrt() * b_inf.sqrt()))

    # Also compute S_max for 3D PW trace: pick S_max = 44 (or 48 if needed)
    # First check PW-CS remainder from R_A and R_1!
    # sum_{L,P} (2L+1) Tr(A_l S B S) <= 8 pi^2 * ((2l+1)/(4pi)) * Cw2 * Tr(w A_l w) * CS2_B
    # For B = T_{1,mid} (l=1): 8 pi^2 * ((2l+1)/(4pi)) * (3/(4pi)) = (3/2) * (2l+1).
    def pw_cs_l_T(l, tr_w, cs2_t):
        return ub(Q(3 * (2 * l + 1), 2) * Cw2 * tr_w * cs2_t)

    def pw_cs_l_K(l, tr_w, cs2_k):
        return ub(two * pi * (2 * l + 1) * Cw2 * tr_w * cs2_k)

    tr_RA_Tmid = pw_cs_l_T(1, tr_wRA, CS2_Tmid)
    tr_RA_RA = pw_cs_l_T(1, tr_wRA, CS2_T1_crude)  # since R_A <= T_1 <= inv_gap * K_1
    tr_RA_Ko = pw_cs_l_K(1, tr_wRA, CS2_Ko)
    err_pw11_RA = ub(two * tr_RA_Tmid + tr_RA_RA)
    err_pw13_RA = tr_RA_Ko

    S_max = 40
    while S_max <= 60:
        dec = (-vx_w * S_max).exp()
        ub_s = (M11_w * dec + err_pw11_RA).sqrt() + c3 * (M13_w * dec + err_pw13_RA)
        if (ub_s < Q(9, 10)) is True:
            break
        S_max += 2
    check(S_max <= 60, f"S_max > 60 needed: M11_w={fmt_sci_up(M11_w)}, M13_w={fmt_sci_up(M13_w)}")
    ub_S_inf = ub((M11_w * (-vx_w * S_max).exp() + err_pw11_RA).sqrt()
                  + c3 * (M13_w * (-vx_w * S_max).exp() + err_pw13_RA))
    check(ub_S_inf < arb(1), "high-S bound >= 1")

    print(f"Part 3 (CS2 & strips): CS2_Tmid <= {fmt_up(CS2_Tmid, 3)}, "
          f"CS2_Ko <= {fmt_up(CS2_Ko, 3)}, I_le <= {fmt_up(I_le, 3)}, "
          f"I_gt <= {fmt_up(I_gt, 3)}, J_gt <= {fmt_up(J_gt, 3)}")
    print(f"  RKHS: R_x <= {fmt_up(R_x, 4)}, Ix <= {fmt_up(Ix_int, 2)}, "
          f"R_t <= {fmt_up(R_t, 4)}, It <= {fmt_up(It_int, 2)}")
    print(f"  Wide x-strip (v_x=1/4): M11 <= {fmt_sci_up(M11_w)}, M13 <= {fmt_sci_up(M13_w)}, "
          f"err_pw11_RA <= {fmt_sci_up(err_pw11_RA)}, err_pw13_RA <= {fmt_sci_up(err_pw13_RA)}")
    print(f"  High-S (all L, P, |S| >= {S_max}): bound <= {fmt_up(ub_S_inf, 6)} < 1")
    tlog("Section 3 done")

    # -----------------------------------------------------------------------
    # Section 4: Sector L = 1^+, S = 0 (dominates all S in R)
    # -----------------------------------------------------------------------
    # Grid: h_x = 1/20, x in [-8, 8] (nx = 321), N_c = 88 (shared Fejer-1).
    # (For l = 5..17, use x in [-6, 6] subset, nx5 = 241, same N_c = 88.)
    ctx.prec = 128
    Nc_1p = Nc_shared
    c_1p, s_1p, w_1p = c_sh, s_sh, w_sh
    X_1p = Q(8)
    n_half_1p = 160
    nx_1p = 2 * n_half_1p + 1  # 321
    n_half_5 = 120             # x in [-6, 6]
    X_5 = Q(6)
    plm_fac = make_plm_norm_factors(17, 3)

    # Precompute (x, c) geometry for L = 1+ (at prec = 64)
    ctx.prec = 64
    Nxc_1p = nx_1p * Nc_1p
    s_grid = [None] * Nxc_1p
    es_inv32 = [None] * Nxc_1p
    rat_grid = [None] * Nxc_1p
    tu_grid = [None] * Nxc_1p
    su_grid = [None] * Nxc_1p
    swt_c = [(w_1p[ic] * hx).sqrt() for ic in range(Nc_1p)]
    A64 = arb_from_frac(A_f)
    A2_64 = A64 * A64
    C8_64 = arb_from_frac(C_f) / 8
    for ix in range(nx_1p):
        rho = (hx * (ix - n_half_1p)).exp()
        rho2 = rho * rho
        two_A_rho = (A64 + A64) * rho
        base = ix * Nc_1p
        for ic in range(Nc_1p):
            r2 = rho2 + two_A_rho * c_1p[ic] + A2_64
            # Note c_1p[ic] > -1 strictly, so r2 > 0 strictly
            r = r2.sqrt()
            es2 = r2 + C8_64
            es = es2.sqrt()
            s_grid[base + ic] = es2.log() / 2
            es_inv32[base + ic] = arb(1) / (es2 * es).sqrt()
            rat_grid[base + ic] = r / es
            tu_grid[base + ic] = (rho * c_1p[ic] + A64) / r
            su_grid[base + ic] = rho * s_1p[ic] / r

    # Evaluate Chebyshev panels on s_grid for J_0 = (1K, 1A, 3K) and (e2, e4)
    ev_1K, ev_1A, ev_3K, ev_e2, ev_e4 = eval_cheb_batch(
        s_grid,
        [cheb_K_mid[1], cheb_A_mid, cheb_K_mid[3], cheb_e2_mid, cheb_e4_mid],
        prec_eval=53,
    )
    tlog("L=1+ cheb eval (J_0, e) done")

    # Compute P_tilde_l^1(t_u) * (r/es)^l * es^{-3/2} * sqrt(w_c * hx)
    ctx.prec = 53
    f_11 = plm_fac[(1, 1)]
    f_21 = plm_fac[(2, 1)]
    f_31 = plm_fac[(3, 1)]
    f_41 = plm_fac[(4, 1)]
    inv_sq_1ml3 = (arb(1) - lam3).rsqrt()

    # Build P0_1 (dim0 x Nxc_1p) and Pe_1 (1 x Nxc_1p), plus Chebyshev-error l2 sums!
    M1K, M3K = M_spec[1], M_spec[3]
    dim0 = M1K + M_A + M3K  # 115
    e1K = ev_1K.entries()
    e1A = ev_1A.entries()
    e3K = ev_3K.entries()
    ee2 = ev_e2.entries()
    ee4 = ev_e4.entries()

    # Precompute scalar weights per point
    w_l1 = [None] * Nxc_1p
    w_l3 = [None] * Nxc_1p
    pe_vec = [None] * Nxc_1p
    # For Chebyshev error: ||dP_l||_F^2 <= sum_p (w_l[p] * eps_c)^2
    # Wait: P_1 and P_2 are evaluated at p and flip(p), so
    # ||P1_true P2_true^T - P1 P2^T||_F <= ||dP1||_F ||P2||_F + ||P1||_F ||dP2||_F + ||dP1||_F ||dP2||_F!
    # Check: ||P1||_F^2 = sum_p w_c hx e^{-3s} ||u||^2 (finite, ~ 10!).
    # Wait: at x -> -inf, e^{-3s} -> A^{-3}, sum over x in [-8, 8] is bounded (~ 8 * A^{-3} ~ 70)!
    # Even tighter: use point-by-point sum_p |w_l[p]| * |w_l'[flip(p)]| * (||u1|| eps2 + eps1 ||u2|| + eps1 eps2)!
    # Here ||P1||_F is only ~ 10 and eps_c ~ 1e-8, so ||dP1||_F ||P2||_F ~ 1e-6! Super simple!
    sum_wl1_sq = arb(0)
    sum_wl3_sq = arb(0)
    sum_we_sq = arb(0)
    c_e2_e = cheb_e2_err
    c_e4_e = cheb_e4_err
    for p in range(Nxc_1p):
        ic = p % Nc_1p
        t = tu_grid[p]
        s = su_grid[p]
        rt = rat_grid[p]
        rt2 = rt * rt
        base_w = es_inv32[p] * swt_c[ic]
        # P_1^1 = s, P_2^1 = 3 t s, P_3^1 = (3/2)(5 t^2 - 1) s, P_4^1 = (5/2)(7 t^3 - 3 t) s
        t2 = t * t
        wl1 = base_w * rt * f_11 * s
        wl2 = base_w * rt2 * f_21 * (arb(3) * t * s)
        wl3 = base_w * rt2 * rt * f_31 * (Q(3, 2) * (arb(5) * t2 - arb(1)) * s) * inv_sq_1ml3
        wl4 = base_w * rt2 * rt2 * f_41 * (Q(5, 2) * (arb(7) * t2 - arb(3)) * t * s)
        w_l1[p] = wl1
        w_l3[p] = wl3
        pe_vec[p] = wl2 * ee2[p] + wl4 * ee4[p]
        sum_wl1_sq += wl1 * wl1
        sum_wl3_sq += wl3 * wl3
        de = wl2.abs_upper() * c_e2_e + wl4.abs_upper() * c_e4_e
        sum_we_sq += de * de

    def build_P0_slice(ix_list):
        """Return (dim0 x (len(ix_list)*Nc_1p)) arb_mat for P0 on given ix_list."""
        cols = len(ix_list) * Nc_1p
        out = [None] * (dim0 * cols)
        c_pos = 0
        for ix in ix_list:
            b = ix * Nc_1p
            for ic in range(Nc_1p):
                p = b + ic
                wl1 = w_l1[p]
                wl3 = w_l3[p]
                b1 = p * M1K
                for j in range(M1K):
                    out[j * cols + c_pos] = e1K[b1 + j] * wl1
                ba = p * M_A
                for j in range(M_A):
                    out[(M1K + j) * cols + c_pos] = e1A[ba + j] * wl1
                b3 = p * M3K
                off = M1K + M_A
                for j in range(M3K):
                    out[(off + j) * cols + c_pos] = e3K[b3 + j] * wl3
                c_pos += 1
        return arb_mat(dim0, cols, out)

    # Use x <-> -x symmetry for H00: H00 = H_pos + H_pos^T + H_zero!
    ix_pos = list(range(n_half_1p + 1, nx_1p))
    ix_neg_rev = [nx_1p - 1 - ix for ix in ix_pos]
    P0_pos = build_P0_slice(ix_pos)
    P0_neg = build_P0_slice(ix_neg_rev)
    P0_z = build_P0_slice([n_half_1p])
    H_pos = P0_pos * P0_neg.transpose()
    H00 = H_pos + H_pos.transpose() + P0_z * P0_z.transpose()

    # Also compute b_0e = <J_0, S psi_e> and s_ee = <psi_e, S psi_e>
    def build_pe_slice(ix_list):
        vals = []
        for ix in ix_list:
            b = ix * Nc_1p
            vals.extend(pe_vec[b : b + Nc_1p])
        return arb_mat(len(vals), 1, vals)

    pe_pos = build_pe_slice(ix_pos)
    pe_neg = build_pe_slice(ix_neg_rev)
    pe_z = build_pe_slice([n_half_1p])
    b_0e = P0_pos * pe_neg + P0_neg * pe_pos + P0_z * pe_z
    s_ee = (pe_pos.transpose() * pe_neg)[0, 0] * 2 + (pe_z.transpose() * pe_z)[0, 0]

    # Frobenius norms for Chebyshev error propagation
    P0_frob = ub((mat_frob_sq(P0_pos) + mat_frob_sq(P0_neg) + mat_frob_sq(P0_z)).sqrt())
    dP0_frob = ub((sum_wl1_sq * (cheb_K_err[1] ** 2 + cheb_A_err ** 2)
                   + sum_wl3_sq * (cheb_K_err[3] ** 2)).sqrt())
    pe_frob = ub((mat_frob_sq(pe_pos) + mat_frob_sq(pe_neg) + mat_frob_sq(pe_z)).sqrt())
    dpe_frob = ub(sum_we_sq.sqrt())
    del P0_pos, P0_neg, P0_z, pe_pos, pe_neg, pe_z
    tlog("L=1+ H00 and b_0e done")

    # Compute V5 = sum_{l in 5..17} H_{0,l} H_{0,l}^T and w5_sq on x in [-6, 6]
    ls_5 = [5, 7, 9, 11, 13, 15, 17]
    ix_5 = list(range(n_half_1p - n_half_5, n_half_1p + n_half_5 + 1))  # 241
    ix_5_rev = list(reversed(ix_5))
    s_grid_5 = []
    for ix in ix_5_rev:
        b = ix * Nc_1p
        s_grid_5.extend(s_grid[b : b + Nc_1p])
    ev_5 = eval_cheb_batch(s_grid_5, [cheb_K_mid[l] for l in ls_5], prec_eval=53)
    P0_5 = build_P0_slice(ix_5)
    pe_5 = build_pe_slice(ix_5).transpose()  # 1 x cols5
    cols5 = len(ix_5) * Nc_1p
    # Stack all l in 5..17 into P5_2 (cols5 x dim5) for ONE matmul!
    dim5 = sum(M_spec[l] for l in ls_5)
    p5_ents = [None] * (cols5 * dim5)
    ev5_ents = [m.entries() for m in ev_5]
    dP5_sq = arb(0)
    f_l1_map = {l: plm_fac[(l, 1)] for l in ls_5}
    ls5_set = set(ls_5)
    for c_pos in range(cols5):
        ix = ix_5_rev[c_pos // Nc_1p]
        ic = c_pos % Nc_1p
        p = ix * Nc_1p + ic
        t = tu_grid[p]
        s = su_grid[p]
        rt = rat_grid[p]
        base_w = es_inv32[p] * swt_c[ic]
        # Recurrence for P_l^1(t) (no CS phase): P_1^1 = s, P_2^1 = 3 t s
        p_prev = s
        p_curr = arb(3) * t * s
        rtp = rt * rt
        col_off = 0
        row_base = c_pos * dim5
        l_idx = 0
        for l in range(3, 18):
            p_next = ((2 * l - 1) * t * p_curr - l * p_prev) / (l - 1)
            p_prev, p_curr = p_curr, p_next
            rtp = rtp * rt
            if l in ls5_set:
                wl = base_w * rtp * f_l1_map[l] * p_curr
                ec = cheb_K_err[l]
                dP5_sq += (wl * ec) ** 2
                ml = M_spec[l]
                src = ev5_ents[l_idx]
                sb = c_pos * ml
                for j in range(ml):
                    p5_ents[row_base + col_off + j] = src[sb + j] * wl
                col_off += ml
                l_idx += 1
    P5_2 = arb_mat(cols5, dim5, p5_ents)
    del p5_ents, ev_5, ev5_ents
    H05 = P0_5 * P5_2
    he5 = pe_5 * P5_2
    V5 = H05 * H05.transpose()
    P5_frob = mat_frob_ub(P5_2)
    dP5_frob = ub(dP5_sq.sqrt())
    H05_frob = mat_frob_ub(H05)
    he5_frob = mat_frob_ub(he5)
    del P0_5, P5_2, H05, pe_5, ev_1K, ev_1A, ev_3K, ev_e2, ev_e4
    tlog("L=1+ V5 done")

    # Rigorous quadrature + truncation + Chebyshev errors for L = 1+ (at prec = 128)
    ctx.prec = 128
    def quad_err_block(fac_a_x, fac_b_x, fac_a_t, fac_b_t, Nc, S_val, L_val):
        """Frobenius error of (Fejer-1 in c) + (trap in x) for a block H_{ab}.
        First apply Fejer-1 in c (for each real x, integrated over x):
          <= (8 / (1 - e^{-v_t})) * e^{-Nc v_t} * e^{L v_t} * fac_a_t * fac_b_t * It_int.
        Then apply trap in x at each Fejer node c_j (sum w_j = 2, |S_{mm'}| <= 1):
          <= 2 * (2 cosh(S v_x) / (e^{2 pi v_x / hx} - 1)) * fac_a_x * fac_b_x * Ix_int."""
        check(Nc == Nc_shared, "quad_err_block requires Nc == Nc_shared for Ix_int")
        et = (arb(8) * (-(vt_r * Nc)).exp() / (arb(1) - (-vt_r).exp())
              * (vt_r * L_val).exp() * fac_a_t * fac_b_t * It_int)
        ex = (arb(4) * (vx_r * S_val).cosh() / ((two * pi * vx_r / hx).exp() - arb(1))
              * fac_a_x * fac_b_x * Ix_int)
        return ub(et + ex)

    # Strip factors sqrt(sum_j |u_j|^2 / psi^2) for each component:
    def fac_J0(R):
        f1 = inv_gap * (C_lm(1, 1) ** 2) * R
        f3 = (arb(1) / (arb(1) - lam3)) * (C_lm(3, 1) ** 2) * (R ** 3)
        return ub((f1 + f3).sqrt())

    def fac_e(R):
        f2 = ub(qe2).sqrt() * C_lm(2, 1) * R
        f4 = ub(qe4).sqrt() * C_lm(4, 1) * (R ** 2)
        return ub(f2 + f4)

    def fac_5(R):
        s = arb(0)
        for l in ls_5:
            s += (C_lm(l, 1) ** 2) * (R ** l)
        return ub(s.sqrt())

    # Real-line tail constants for |x| > X_1p = 8 and |x| > X_5 = 6.
    # For m = 1, (P_tilde_l^1(t))^2 <= min((2l+1)/4, (2l+1)*l*(l+1)/8 * s_u^2)
    # since |P_l'(t)| <= l(l+1)/2; and for rho' <= e^{-X}, s_u <= e^{-X} / (A - e^{-X}).
    def pl1_sq_cap(l, s2_max):
        return arb_min(Q(2 * l + 1, 4), Q((2 * l + 1) * l * (l + 1), 8) * s2_max)

    em8 = (-X_1p).exp()
    em6 = (-X_5).exp()
    s2_8 = ub((em8 / (A - em8)) ** 2)
    s2_6 = ub((em6 / (A - em6)) ** 2)
    c_k3 = ub(qa2 / (arb(1) - lam3))
    a0_inf = ub(Q(3, 4) * M_T1_crude + Q(7, 4) * c_k3 * M_K1)
    a0_A8 = ub(pl1_sq_cap(1, s2_8) * tmid_r3_ub(A - em8, A + em8)
               + pl1_sq_cap(3, s2_8) * c_k3 * k1_r3_ub(A - em8, A + em8))
    a0_A6 = ub(pl1_sq_cap(1, s2_6) * tmid_r3_ub(A - em6, A + em6)
               + pl1_sq_cap(3, s2_6) * c_k3 * k1_r3_ub(A - em6, A + em6))
    ce_fac = ub(two * (ub(qe2) * Q(5, 4) + ub(qe4) * Q(9, 4)) * qa)
    ae_inf = ub(ce_fac * M_K1)
    ae_A8 = ub(two * (ub(qe2) * pl1_sq_cap(2, s2_8) + ub(qe4) * pl1_sq_cap(4, s2_8))
               * qa * k1_r3_ub(A - em8, A + em8))
    ae_A6 = ub(two * (ub(qe2) * pl1_sq_cap(2, s2_6) + ub(qe4) * pl1_sq_cap(4, s2_6))
               * qa * k1_r3_ub(A - em6, A + em6))
    c5_fac = ub(sum((Q(2 * l + 1, 4) * (qa ** (l - 1)) for l in ls_5), arb(0)))
    c5_fac_6 = ub(sum((pl1_sq_cap(l, s2_6) * (qa ** (l - 1)) for l in ls_5), arb(0)))
    a5_inf = ub(c5_fac * M_K1)
    a5_A6 = ub(c5_fac_6 * k1_r3_ub(A - em6, A + em6))

    # Note: in L=1+, S^{(1,+)}(c) = -1 is constant, so L_val = 0 for |S| bound!
    err_H00 = ub(quad_err_block(fac_J0(R_x), fac_J0(R_x), fac_J0(R_t), fac_J0(R_t), Nc_1p, arb(0), 0)
                 + two * real_x_tail(X_1p, a0_inf, a0_A8, a0_inf, a0_A8)
                 + two * P0_frob * dP0_frob + dP0_frob * dP0_frob)
    err_b0e = ub(quad_err_block(fac_J0(R_x), fac_e(R_x), fac_J0(R_t), fac_e(R_t), Nc_1p, arb(0), 0)
                 + two * real_x_tail(X_1p, a0_inf, a0_A8, ae_inf, ae_A8)
                 + P0_frob * dpe_frob + dP0_frob * pe_frob + dP0_frob * dpe_frob)
    err_see = ub(quad_err_block(fac_e(R_x), fac_e(R_x), fac_e(R_t), fac_e(R_t), Nc_1p, arb(0), 0)
                 + two * real_x_tail(X_1p, ae_inf, ae_A8, ae_inf, ae_A8)
                 + two * pe_frob * dpe_frob + dpe_frob * dpe_frob)
    err_H05 = ub(quad_err_block(fac_J0(R_x), fac_5(R_x), fac_J0(R_t), fac_5(R_t), Nc_1p, arb(0), 0)
                 + two * real_x_tail(X_5, a0_inf, a0_A6, a5_inf, a5_A6)
                 + P0_frob * dP5_frob + dP0_frob * P5_frob + dP0_frob * dP5_frob)
    err_he5 = ub(quad_err_block(fac_e(R_x), fac_5(R_x), fac_e(R_t), fac_5(R_t), Nc_1p, arb(0), 0)
                 + two * real_x_tail(X_5, ae_inf, ae_A6, a5_inf, a5_A6)
                 + pe_frob * dP5_frob + dpe_frob * P5_frob + dpe_frob * dP5_frob)
    err_V5 = ub(two * H05_frob * err_H05 + err_H05 * err_H05)

    # D_e = q_e + ||psi_e||_2^2 + <psi_e, S psi_e>
    De = qe + psi_norm2 + add_err(s_ee, err_see)
    check(De > 0, "D_e not positive")
    De_lo, De_hi = lb(De), ub(De)
    # D_e = q_e + 2 ||P psi_e||^2 >= q_e analytically; also verify numerically.
    check(De_lo >= lb(qe), "D_e sanity")

    # Remainder bounds in L = 1+ (using split-CS at X0 = 3/2)
    def l1p_bnd(l, tr_w, ile, igt):
        return ub(((ile * Cw3 * tr_w).sqrt() + (igt * Cw2 * Q(2 * l + 1, 4) * tr_w).sqrt()) ** 2)

    tr_0_R1 = l1p_bnd(1, tr_wR1, I_le, I_gt)
    tr_0_R3 = ub(l1p_bnd(3, tr_wRK[3], I_le, I_gt) / (arb(1) - lam3))
    tr_0_R5 = ub(sum((l1p_bnd(l, tr_wRK[l], I_le, I_gt) for l in ls_5), arb(0)) / (arb(1) - lam5_ub))
    tr_0_K19 = ub((((I_le * Cw3 * tr_wK19 / (arb(1) - qa2)).sqrt()
                    + J_gt * b_gt_max.sqrt()) ** 2) / (arb(1) - lam5_ub))
    tr_0_R_tot = ub(tr_0_R1 + tr_0_R3 + tr_0_R5 + tr_0_K19)

    # ||w_R||^2 = <z, R z> (using |psi_e><psi_e| / D_e <= K_2 + K_4 for R_1, R_3, R_5..17, K_{>=19})
    wR_R1 = l1p_bnd(1, tr_wR1, Ie_le, Ie_gt)
    wR_R3 = ub(l1p_bnd(3, tr_wRK[3], Ie_le, Ie_gt) / (arb(1) - lam3))
    wR_R5 = ub(sum((l1p_bnd(l, tr_wRK[l], Ie_le, Ie_gt) for l in ls_5), arb(0)) / (arb(1) - lam5_ub))
    wR_K19 = ub((((Ie_le * Cw3 * tr_wK19 / (arb(1) - qa2)).sqrt()
                  + Je_gt * b_gt_max.sqrt()) ** 2) / (arb(1) - lam5_ub))
    wR_5lo = ub(((he5_frob + err_he5) ** 2) / (De_lo * (arb(1) - lam5_ub)))
    wR_sq = ub(wR_R1 + wR_R3 + wR_R5 + wR_K19 + wR_5lo)

    # h_RR = ||H_{RR}||_2 in L = 1+ (3x3 block: R_1, R_3/(1-l3), K_{>=5}/(1-l5)):
    t5 = ub(lam5_ub / (arb(1) - lam5_ub))
    tr_r1_ko_3 = pw_cs_l_K(1, tr_wR1, CS2_Ko) / 3
    tr_r3_ko_3 = pw_cs_l_K(3, tr_wRK[3], CS2_Ko) / 3
    h_11 = ub((pw_cs_l_T(1, tr_wR1, CS2_T1_crude) / 3).sqrt())
    h_13 = ub((tr_r1_ko_3 / (arb(1) - lam3)).sqrt())
    h_15 = ub((tr_r1_ko_3 / (arb(1) - lam5_ub)).sqrt())
    h_33 = ub((tr_r3_ko_3 / ((arb(1) - lam3) ** 2)).sqrt())
    h_35 = ub((tr_r3_ko_3 / ((arb(1) - lam3) * (arb(1) - lam5_ub))).sqrt())
    h_RR = ub(arb_list_max([h_11 + h_13 + h_15, h_13 + h_33 + h_35, h_15 + h_35 + t5]))
    check(h_RR < arb(1), f"h_RR >= 1: {h_RR}")

    eta = Q(1, 10)  # 0.10
    c_R = ub((arb(1) + eta) / (arb(1) - h_RR))
    c5_eff = ub(c_R / (arb(1) - lam5_ub))
    gam_e = lb(arb(1) - (arb(1) + arb(1) / eta) * wR_sq / (arb(1) - h_RR))
    check(gam_e > 0, f"gam_e <= 0: {gam_e}")

    # Error in -gam_e * (b_0e b_0e^T) / D_e:
    # Since b_0e b_0e^T >= 0 and gam_e > 0, dividing by De_hi is a valid upper bound on H_eff!
    b0e_nrm = mat_frob_ub(b_0e)
    err_ww = ub((gam_e / De_hi) * (two * b0e_nrm * err_b0e + err_b0e * err_b0e))
    # Total scalar shift added to H_eff_mat = H00 + c5_eff * V5 - (gam_e / De_hi) * b_0e b_0e^T
    shift_1p = ub(err_H00 + c5_eff * err_V5 + err_ww + c_R * tr_0_R_tot)
    Heff_mat = H00 + V5 * c5_eff - (b_0e * b_0e.transpose()) * (gam_e / De_hi)

    # Certify H_eff_mat + shift_1p * I < mu_1p * I < I (find tight mu_1p in [0.99, 1.0])
    ctx.prec = 96
    # Sanity check (not used in the proof): I - H00 is not certified SPD without K_e.
    check(try_is_spd_real(mat_eye(dim0) - H00) is False, "expected I - H00 not certified SPD")
    # Also print Part 4 diagnostics before checking SPD
    print(f"Part 4 (L=1+, S=0 -> all S in R): D_e in [{fmt_dn(De, 5)}, {fmt_up(De, 5)}], "
          f"h_RR <= {fmt_up(h_RR, 4)}, w_R^2 <= {fmt_sci_up(wR_sq)}, gam_e >= {fmt_dn(gam_e, 5)}")
    print(f"  errors: err_H00 <= {fmt_sci_up(err_H00)}, err_V5 <= {fmt_sci_up(err_V5)}, "
          f"err_ww <= {fmt_sci_up(err_ww)}, tr_0_R <= {fmt_sci_up(tr_0_R_tot)} "
          f"(R1:{fmt_sci_up(tr_0_R1,2)}, R3:{fmt_sci_up(tr_0_R3,2)}, "
          f"R5:{fmt_sci_up(tr_0_R5,2)}, K19:{fmt_sci_up(tr_0_K19,2)}), "
          f"shift <= {fmt_sci_up(shift_1p)}")
    # Bisect a certified rational upper bound mu_1p (10 steps on [0.99, 1.0])
    mu_hi = Fraction(1, 1)
    check(try_is_spd_real(mat_eye(dim0, arb(1) - shift_1p) - Heff_mat),
          f"L=1+ FAILED! shift_1p={fmt_sci_up(shift_1p)}")
    mu_lo = Fraction(99, 100)
    for _ in range(10):
        mid = (mu_lo + mu_hi) / 2
        if try_is_spd_real(mat_eye(dim0, arb_from_frac(mid) - shift_1p) - Heff_mat):
            mu_hi = mid
        else:
            mu_lo = mid
    mu_1p = arb_from_frac(mu_hi)
    check(mu_1p < arb(1), "mu_1p >= 1")
    print(f"  CERTIFIED: lambda_max(H_eff, L=1+) <= {mu_hi.numerator}/{mu_hi.denominator} "
          f"<= {fmt_up(mu_1p, 6)} < 1")
    tlog("Section 4 (L=1+) done")

    # -----------------------------------------------------------------------
    # Section 5: 3D Peter-Weyl traces Tr11(S), Tr13(S), Tr1_357(S) on [0, S_max]
    # -----------------------------------------------------------------------
    # Grid: h_x = 1/20, x in [-7, 7] (nx = 281), N_c = 88 (shared Fejer-1).
    ctx.prec = 128
    Nc_pw = Nc_shared
    th_pw, c_pw, s_pw, w_pw = th_sh, c_sh, s_sh, w_sh
    n_half_pw = 140
    X_pw = Q(7)
    nx_pw = 2 * n_half_pw + 1  # 281

    # Shared (x, c) geometry for 3D trace and L = 0..3
    ctx.prec = 64
    Nxc_pw = nx_pw * Nc_pw
    s_pw_g = [None] * Nxc_pw
    r_pw_g = [None] * Nxc_pw
    r2_pw_g = [None] * Nxc_pw
    uz_pw_g = [None] * Nxc_pw
    up_pw_g = [None] * Nxc_pw
    es_inv32_pw = [None] * Nxc_pw
    rat_pw_g = [None] * Nxc_pw
    tu_pw_g = [None] * Nxc_pw
    su_pw_g = [None] * Nxc_pw
    invD_pw_g = [None] * Nxc_pw
    for ix in range(nx_pw):
        rho = (hx * (ix - n_half_pw)).exp()
        rho2 = rho * rho
        base = ix * Nc_pw
        for ic in range(Nc_pw):
            uz = rho * c_pw[ic] + A64
            up = rho * s_pw[ic]
            r2 = uz * uz + up * up
            r = r2.sqrt()
            es2 = r2 + C8_64
            es = es2.sqrt()
            p = base + ic
            s_pw_g[p] = es2.log() / 2
            r_pw_g[p] = r
            r2_pw_g[p] = r2
            uz_pw_g[p] = uz
            up_pw_g[p] = up
            es_inv32_pw[p] = arb(1) / (es2 * es).sqrt()
            rat_pw_g[p] = r / es
            tu_pw_g[p] = uz / r
            su_pw_g[p] = up / r
            invD_pw_g[p] = (d64 * r2 + C64) ** Q(-1, 4)

    # Slice small-rank Chebyshev panels for K_1 (25), K_3, K_5, K_7 (20), and full A (35)
    cheb_K1_sm = [mat_sub_cols(P, 0, M_sm_spec[1]) for P in cheb_K_mid[1]]
    cheb_K3_sm = [mat_sub_cols(P, 0, M_sm_spec[3]) for P in cheb_K_mid[3]]
    cheb_K5_sm = [mat_sub_cols(P, 0, M_sm_spec[5]) for P in cheb_K_mid[5]]
    cheb_K7_sm = [mat_sub_cols(P, 0, M_sm_spec[7]) for P in cheb_K_mid[7]]
    ev_pw_A, ev_pw_K1, ev_pw_K3, ev_pw_K5, ev_pw_K7 = eval_cheb_batch(
        s_pw_g,
        [cheb_A_mid, cheb_K1_sm, cheb_K3_sm, cheb_K5_sm, cheb_K7_sm],
        prec_eval=53,
    )
    tlog("PW/L0..3 cheb eval done")

    # Accumulate diagonal sums d11[k], d13[k], d1_357[k] for k = 0..nx_pw-1
    # where Tr(S) = d[0] + 2 * sum_{k=1}^{nx_pw-1} d[k] * cos(S * k * hx).
    # Note: for fixed c, F(i, j) = Tu(i, j) * Bv(i, j) is symmetric in (i, j),
    # and v(x_i) = u(x_{nx_pw - 1 - i})!
    ctx.prec = 53
    phi1_53 = make_phi1_eval()
    a53 = arb_from_frac(a_f)
    C53 = arb_from_frac(C_f)
    pi53 = arb.pi()
    two_a53 = a53 + a53
    c_3_4pi = Q(3, 4) / pi53
    c_7_4pi = Q(7, 4) / pi53
    c_11_4pi = Q(11, 4) / pi53
    c_15_4pi = Q(15, 4) / pi53
    c_k1_53 = c_3_4pi * a53 / pi53
    c_ko_53 = arb(1) / (arb(4) * pi53 * pi53)
    ep2_hx2 = arb(8) * pi53 * pi53 * hx * hx

    d11 = [arb(0)] * nx_pw
    d13 = [arb(0)] * nx_pw
    d1_357 = [arb(0)] * nx_pw
    eA_pw = ev_pw_A.entries()
    eK3_pw = ev_pw_K3.entries()
    eK5_pw = ev_pw_K5.entries()
    eK7_pw = ev_pw_K7.entries()
    M3s, M5s, M7s = M_sm_spec[3], M_sm_spec[5], M_sm_spec[7]

    # Also track Chebyshev error in TA and K357 via simple interval inflation on TA_mat!
    err_A_c = cheb_A_err
    err_3_c = cheb_K_err[3]
    err_5_c = cheb_K_err[5]
    err_7_c = cheb_K_err[7]
    # Note: for all s in R, ||hat_u_true(s)||_2 <= sqrt(M_s_base * q_s^l)
    # and ||hat_h_true(s)||_2 <= sqrt(inv_gap * M_s_base * q_s).
    dTA_hat = ub(arb(2) * (inv_gap * M_s_base * qs_d2).sqrt() * err_A_c + err_A_c * err_A_c)
    dK3_hat = ub(arb(2) * (M_s_base * (qs_d2 ** 3)).sqrt() * err_3_c + err_3_c * err_3_c)
    dK5_hat = ub(arb(2) * (M_s_base * (qs_d2 ** 5)).sqrt() * err_5_c + err_5_c * err_5_c)
    dK7_hat = ub(arb(2) * (M_s_base * (qs_d2 ** 7)).sqrt() * err_7_c + err_7_c * err_7_c)
    b_dTA = arb(0, dTA_hat)
    b_dK3 = arb(0, dK3_hat)
    b_dK5 = arb(0, dK5_hat)
    b_dK7 = arb(0, dK7_hat)

    # Legendre P_3, P_5, P_7 constants
    q_1_2 = Q(1, 2); q_1_8 = Q(1, 8); q_1_16 = Q(1, 16)
    one53 = arb(1)
    for ic in range(Nc_pw):
        wc = w_pw[ic] * ep2_hx2
        # Extract (nx_pw x M) matrices for this c
        HA = [None] * (nx_pw * M_A)
        H3 = [None] * (nx_pw * M3s)
        H5 = [None] * (nx_pw * M5s)
        H7 = [None] * (nx_pw * M7s)
        rc = [None] * nx_pw
        r2c = [None] * nx_pw
        uzc = [None] * nx_pw
        upc = [None] * nx_pw
        tuc = [None] * nx_pw
        suc = [None] * nx_pw
        idc = [None] * nx_pw
        f1c = [None] * nx_pw
        f3c = [None] * nx_pw
        f5c = [None] * nx_pw
        f7c = [None] * nx_pw
        for ix in range(nx_pw):
            p = ix * Nc_pw + ic
            rc[ix] = r_pw_g[p]; r2c[ix] = r2_pw_g[p]
            uzc[ix] = uz_pw_g[p]; upc[ix] = up_pw_g[p]
            tuc[ix] = tu_pw_g[p]; suc[ix] = su_pw_g[p]
            idc[ix] = invD_pw_g[p]
            rt = rat_pw_g[p]; rt2 = rt * rt; ei = es_inv32_pw[p]
            f1 = ei * rt
            f3 = f1 * rt2
            f5 = f3 * rt2
            f7 = f5 * rt2
            f1c[ix] = f1; f3c[ix] = f3; f5c[ix] = f5; f7c[ix] = f7
            HA[ix * M_A : (ix + 1) * M_A] = eA_pw[p * M_A : (p + 1) * M_A]
            H3[ix * M3s : (ix + 1) * M3s] = eK3_pw[p * M3s : (p + 1) * M3s]
            H5[ix * M5s : (ix + 1) * M5s] = eK5_pw[p * M5s : (p + 1) * M5s]
            H7[ix * M7s : (ix + 1) * M7s] = eK7_pw[p * M7s : (p + 1) * M7s]
        mA = arb_mat(nx_pw, M_A, HA); TA = (mA * mA.transpose()).entries()
        m3 = arb_mat(nx_pw, M3s, H3); K3m = (m3 * m3.transpose()).entries()
        m5 = arb_mat(nx_pw, M5s, H5); K5m = (m5 * m5.transpose()).entries()
        m7 = arb_mat(nx_pw, M7s, H7); K7m = (m7 * m7.transpose()).entries()

        # Compute upper triangle (i <= j) of Tu and Kge3 and K357
        # Wait: note v(i, j) = u(N-1-j, N-1-i) which ALSO has N-1-j <= N-1-i!
        # Store Tu, Kge3, K357 in flat upper-triangle array indexed by i*nx + j (only i <= j)
        Tu = [None] * (nx_pw * nx_pw)
        Kg3 = [None] * (nx_pw * nx_pw)
        K357 = [None] * (nx_pw * nx_pw)
        for i in range(nx_pw):
            ri = rc[i]; r2i = r2c[i]; uzi = uzc[i]; upi = upc[i]
            tui = tuc[i]; sui = suc[i]; idi = idc[i]
            f1i = f1c[i]; f3i = f3c[i]; f5i = f5c[i]; f7i = f7c[i]
            bi = i * nx_pw
            for j in range(i, nx_pw):
                idx = bi + j
                X = r2i + r2c[j] + C53
                uv = uzi * uzc[j] + upi * upc[j]
                idij = idi * idc[j]
                u = two_a53 * ri * rc[j] / X
                k1v = c_k1_53 * uv * idij * phi1_53(u) / (X * X)
                t = tui * tuc[j] + sui * suc[j]
                tav = c_3_4pi * t * f1i * f1c[j] * (TA[idx] + b_dTA)
                Tu[idx] = k1v + tav
                tauv = two_a53 * uv
                kov = c_ko_53 * idij * (one53 / (X - tauv) - one53 / (X + tauv))
                Kg3[idx] = kov - k1v
                t2 = t * t
                p3 = q_1_2 * t * (5 * t2 - 3)
                p5 = q_1_8 * t * ((63 * t2 - 70) * t2 + 15)
                p7 = q_1_16 * t * (((429 * t2 - 693) * t2 + 315) * t2 - 35)
                K357[idx] = (c_7_4pi * p3 * f3i * f3c[j] * (K3m[idx] + b_dK3)
                             + c_11_4pi * p5 * f5i * f5c[j] * (K5m[idx] + b_dK5)
                             + c_15_4pi * p7 * f7i * f7c[j] * (K7m[idx] + b_dK7))
        nm1 = nx_pw - 1
        for k in range(nx_pw):
            s11 = arb(0); s13 = arb(0); s357 = arb(0)
            for i in range(nx_pw - k):
                j = i + k
                tu_ij = Tu[i * nx_pw + j]
                iv = nm1 - j
                jv = nm1 - i
                v_idx = iv * nx_pw + jv
                s11 += tu_ij * Tu[v_idx]
                s13 += tu_ij * Kg3[v_idx]
                s357 += tu_ij * K357[v_idx]
            d11[k] += wc * s11
            d13[k] += wc * s13
            d1_357[k] += wc * s357
    tlog("3D PW trace loop done")

    # Rigorous quadrature + truncation errors for Tr11, Tr13 (on [0, S_max]) and Tr1_357 (on [0, 10])
    ctx.prec = 128
    # 1) Fejer-1 error in c (v_t = 28/100, N_c = 88, L1-averaged over theta_0 in [0, pi]):
    fej_pw = ub(arb(8) * (-(vt_pw * Nc_pw)).exp() / (arb(1) - (-vt_pw).exp()))
    Mt_11 = ub(Q(9, 2) * ((inv_gap * R_t_pw28) ** 2) * It_pw_sq_avg)
    Mt_13 = ub(arb(8) * pi * pi * (Q(3, 4) / pi) * (arb(1) / (arb(4) * pi * pi))
               * inv_gap * R_t_pw28 * It_pw_ko_sq_avg
               + Q(9, 2) * inv_gap * (R_t_pw28 ** 2) * It_pw_sq_avg)
    Mt_357 = ub(sum((Q(3 * (2 * l + 1), 2) * inv_gap * (R_t_pw28 ** (1 + l))
                     for l in (3, 5, 7)), arb(0)) * It_pw_sq_avg)
    err_pw11_c = ub(fej_pw * Mt_11)
    err_pw13_c = ub(fej_pw * Mt_13)
    err_pw357_c = ub(fej_pw * Mt_357)

    # 2) Trapezoidal error in (x, x') at each c_j (sum w_j = 2):
    def err_pw_x(M_sup, S_hi):
        return ub(arb(4) * (vx_w * S_hi).cosh() / ((two * pi * vx_w / hx).exp() - arb(1)) * M_sup)
    err_pw11_x = err_pw_x(M11_w_sup, arb(S_max))
    err_pw13_x = err_pw_x(M13_w_sup, arb(S_max))
    #    For Tr1_357 (only needed on S in [0, 10]): x shifted (v_x = 14/100, c-averaged),
    #    x' real (bounded directly by sqrt(tmid_r3(u') * q_a^{l-1} k1_r3(v'))).
    Mx_357 = ub(two * sum((Q(3 * (2 * l + 1), 2) * inv_gap.sqrt()
                           * (R_x ** Q(1 + l, 2)) * (qa ** Q(l - 1, 2))
                           for l in (3, 5, 7)), arb(0)) * Ix_int * (two * I0_tk_sup))
    err_pw357_x = ub(two * (vx_r * 10).cosh() / ((two * pi * vx_r / hx).exp() - arb(1)) * Mx_357)

    # 3) Discrete x-truncation tail outside [-X_pw, X_pw]^2:
    #    For each c_j, |sum_{Z^2 \ [-N,N]^2} F| <= 2 * I_in * I_tail + I_tail^2
    #    where I_in = hx * sum_{|n|<=N} sqrt(a(x) b(-x)) (using |A(x,x')| <= sqrt(a(x) a(x'))).
    em_pw = (-X_pw).exp()
    tm_A = tmid_r3_ub(A - em_pw, A + em_pw)
    ko_A = ko_diag_ub(A - em_pw, A + em_pw)
    it_11 = real_x_tail(X_pw, M_T1_crude, tm_A, M_T1_crude, tm_A)
    it_13 = real_x_tail(X_pw, M_T1_crude, tm_A, ko_inf, ko_A)
    # Compute I_in_11 and I_in_13 upper bounds over c_j
    I_in_11_max = arb(0)
    I_in_13_max = arb(0)
    for ic in range(Nc_pw):
        acc1 = arb(0); acc2 = arb(0)
        for ix in range(nx_pw):
            ru = r_pw_g[ix * Nc_pw + ic]
            rv = r_pw_g[(nx_pw - 1 - ix) * Nc_pw + ic]
            tu_d = tmid_r3_ub(ru.lower(), ru.upper()).sqrt()
            tv_d = tmid_r3_ub(rv.lower(), rv.upper()).sqrt()
            kv_d = ko_diag_ub(rv.lower(), rv.upper()).sqrt()
            acc1 += tu_d * tv_d
            acc2 += tu_d * kv_d
        I_in_11_max = arb_max(I_in_11_max, acc1 * hx)
        I_in_13_max = arb_max(I_in_13_max, acc2 * hx)
    err_pw11_tail = ub(two * Q(9, 2) * (two * I_in_11_max * it_11 + it_11 * it_11))
    err_pw13_tail = ub(two * (arb(6) * pi) * (two * I_in_13_max * it_13 + it_13 * it_13))
    # Note K_{3,lo}+K_{5,lo}+K_{7,lo} <= K_o, so its tail is also <= err_pw13_tail!
    err_pw11_tot = ub(err_pw11_c + err_pw11_x + err_pw11_tail + err_pw11_RA)
    err_pw13_tot = ub(err_pw13_c + err_pw13_x + err_pw13_tail + err_pw13_RA)
    err_pw357_tot = ub(err_pw357_c + err_pw357_x + err_pw13_tail)

    # Second-derivative bounds for fast Taylor enclosure of Tr(S) on [S0 - ds, S0 + ds]:
    # Tr(S) = d[0] + 2 sum_{k>=1} d[k] cos(S k hx)
    # |Tr''(S)| <= 2 sum_{k>=1} (k hx)^2 |d[k]|
    def make_trig_eval(d_arr):
        n_d = len(d_arr)
        d0 = d_arr[0]
        two_d = [two * d_arr[k] for k in range(n_d)]
        two_kh_d = [two * (hx * k) * d_arr[k] for k in range(n_d)]
        m2 = arb(0)
        for k in range(1, n_d):
            kh = hx * k
            m2 += kh * kh * d_arr[k].abs_upper()
        m2 = ub(two * m2)
        half_m2 = ub(Q(1, 2) * m2)
        def eval_iv(s_mid, ds):
            """Return (lo, hi) enclosing Tr(S) for all S in [s_mid - ds, s_mid + ds]."""
            # Evaluate sin_cos(k * th) directly to avoid interval-recurrence wrapping.
            th = s_mid * hx
            val = d0
            der = arb(0)
            for k in range(1, n_d):
                sk, ck = (th * k).sin_cos()
                val += two_d[k] * ck
                der -= two_kh_d[k] * sk
            rad = ds * der.abs_upper() + ds * ds * half_m2
            return lb(val - rad), ub(val + rad)
        return eval_iv

    ev_tr11 = make_trig_eval(d11)
    ev_tr13 = make_trig_eval(d13)
    ev_tr_rem = make_trig_eval([d13[k] - d1_357[k] for k in range(nx_pw)])

    # Verify 3D PW trace bounds on S in [0, S_max] with step 2*ds = 1/20 (ds = 1/40):
    # - [10, S_max]: kills ALL L >= 0 (2L+1 >= 1)
    # - [6, 10]: kills ALL L >= 1 (2L+1 >= 3)
    # - [5, 6]: kills ALL L >= 2 (2L+1 >= 5)
    # - [4, 5]: kills ALL L >= 3 (2L+1 >= 7)
    ds_pw = Q(1, 40)
    step_pw = Q(1, 20)
    def check_pw_range(s_a, s_b, L_min):
        mult = arb(2 * L_min + 1)
        n_iv = (s_b - s_a) * 20
        mx = arb(0)
        for i in range(n_iv):
            sm = Q(s_a) + step_pw * i + ds_pw
            _, t11_hi = ev_tr11(sm, ds_pw)
            _, t13_hi = ev_tr13(sm, ds_pw)
            t11 = arb_max(arb(0), t11_hi + err_pw11_tot)
            t13 = arb_max(arb(0), t13_hi + err_pw13_tot)
            b = (t11 / mult).sqrt() + c3 * (t13 / mult)
            check(b < arb(1), f"PW failed at L>={L_min}, S~{fmt_up(sm,3)}: {fmt_up(b,4)}")
            mx = arb_max(mx, b)
        return ub(mx)

    print(f"Part 5 (3D Peter-Weyl, nx={nx_pw}, Nc={Nc_pw}): "
          f"err11 <= {fmt_sci_up(err_pw11_tot)} (c:{fmt_sci_up(err_pw11_c,2)}, "
          f"x:{fmt_sci_up(err_pw11_x,2)}, tail:{fmt_sci_up(err_pw11_tail,2)}), "
          f"err13 <= {fmt_sci_up(err_pw13_tot)}, err357 <= {fmt_sci_up(err_pw357_tot)}")
    tr11_0_lo, tr11_0_hi = ev_tr11(arb(0), arb(0))
    tr13_0_lo, tr13_0_hi = ev_tr13(arb(0), arb(0))
    trrem_0_lo, trrem_0_hi = ev_tr_rem(arb(0), arb(0))
    print(f"  S=0 quad: Tr11 in [{fmt_dn(tr11_0_lo, 4)}, {fmt_up(tr11_0_hi, 4)}], "
          f"Tr13 in [{fmt_dn(tr13_0_lo, 4)}, {fmt_up(tr13_0_hi, 4)}], "
          f"Tr13-Tr357 in [{fmt_dn(trrem_0_lo, 4)}, {fmt_up(trrem_0_hi, 4)}]")
    ctx.prec = 64
    ub_pw_L0 = check_pw_range(10, S_max, 0)
    ub_pw_L1 = check_pw_range(6, 10, 1)
    ub_pw_L2 = check_pw_range(5, 6, 2)
    ub_pw_L3 = check_pw_range(4, 5, 3)
    ctx.prec = 128
    print(f"  CERTIFIED PW: L>=0 S in [10,{S_max}] <= {fmt_up(ub_pw_L0, 5)}, "
          f"L>=1 [6,10] <= {fmt_up(ub_pw_L1, 5)}, "
          f"L>=2 [5,6] <= {fmt_up(ub_pw_L2, 5)}, "
          f"L>=3 [4,5] <= {fmt_up(ub_pw_L3, 5)}")
    tlog("Section 5 (3D PW) done")

    # -----------------------------------------------------------------------
    # Section 6: Sectors L = 0, 1, 2, 3 (finite S) and L >= 4 (S in [0, 4])
    # -----------------------------------------------------------------------
    # Small-rank J_1_sm = [J_{1K, :25}, J_{1A, :25}] (M1s = 50),
    # and J_{l, sm} = J_{l, :25} for l in {3, 5, 7}.
    # Note: K_{>=3} - (K_{3,sm} + K_{5,sm} + K_{7,sm}) = R_{3,sm} + R_{5,sm} + R_{7,sm} + K_{>=9} >= 0!
    # So Tr_PW(T_1 S (K_{>=3} - K_{357,sm}) S) = Tr_PW(T_1 S K_{>=3} S) - Tr_PW(T_1 S K_{357,sm} S)
    #   <= Tr13_hi(S) - Tr357_lo(S)  (automatically includes R_{3,5,7,sm} AND K_{>=9}!!)!
    M1Ks = M_sm_spec[1]  # 25
    M1s = M1Ks + M_A_sm  # 50
    eK1_pw = ev_pw_K1.entries()

    # Precompute per-x matrices (for each ix in 0..nx_pw-1):
    # B1_x[ix]: (M1s x Nc_pw) of r^{-3/2} u_j(r_1(x, c)) * sqrt(w_c * hx)
    # and Y_{l, m}[ix][ic] for l in {1, 3, 5, 7}, m in 0..min(l, 3)
    ctx.prec = 53
    swt_pw = [(w_pw[ic] * hx).sqrt() for ic in range(Nc_pw)]
    B1_x = [None] * nx_pw
    B3_x = [None] * nx_pw
    B5_x = [None] * nx_pw
    B7_x = [None] * nx_pw
    Y_pw = {(l, m): [None] * Nxc_pw for l in (1, 3, 5, 7) for m in range(min(l, 3) + 1)}
    # Also track Chebyshev error norms for J_1_sm and J_{3,5,7,sm}
    B1_frob_sq = arb(0); dB1_frob_sq = arb(0)
    B357_frob_sq = {3: arb(0), 5: arb(0), 7: arb(0)}
    dB357_frob_sq = {3: arb(0), 5: arb(0), 7: arb(0)}
    eps_1s_sq = cheb_K_err[1] ** 2 + cheb_A_err ** 2
    for ix in range(nx_pw):
        b1 = [None] * (M1s * Nc_pw)
        b3 = [None] * (M3s * Nc_pw)
        b5 = [None] * (M5s * Nc_pw)
        b7 = [None] * (M7s * Nc_pw)
        base = ix * Nc_pw
        for ic in range(Nc_pw):
            p = base + ic
            rt = rat_pw_g[p]; rt2 = rt * rt
            bw = es_inv32_pw[p] * swt_pw[ic]
            f1 = bw * rt; f3 = f1 * rt2; f5 = f3 * rt2; f7 = f5 * rt2
            dB1_frob_sq += f1 * f1 * eps_1s_sq
            dB357_frob_sq[3] += (f3 * err_3_c) ** 2
            dB357_frob_sq[5] += (f5 * err_5_c) ** 2
            dB357_frob_sq[7] += (f7 * err_7_c) ** 2
            pk = p * M1Ks
            for j in range(M1Ks):
                v = eK1_pw[pk + j] * f1
                b1[j * Nc_pw + ic] = v
                B1_frob_sq += v * v
            pa = p * M_A
            for j in range(M_A_sm):
                v = eA_pw[pa + j] * f1
                b1[(M1Ks + j) * Nc_pw + ic] = v
                B1_frob_sq += v * v
            for (l, ml, src, dst, fl) in (
                (3, M3s, eK3_pw, b3, f3),
                (5, M5s, eK5_pw, b5, f5),
                (7, M7s, eK7_pw, b7, f7),
            ):
                ps = p * ml
                for j in range(ml):
                    v = src[ps + j] * fl
                    dst[j * Nc_pw + ic] = v
                    B357_frob_sq[l] += v * v
            plms = unnorm_plm_all(7, 3, tu_pw_g[p], su_pw_g[p])
            for l in (1, 3, 5, 7):
                for m in range(min(l, 3) + 1):
                    Y_pw[(l, m)][p] = plms[(l, m)] * plm_fac[(l, m)]
        B1_x[ix] = arb_mat(M1s, Nc_pw, b1)
        B3_x[ix] = arb_mat(M3s, Nc_pw, b3)
        B5_x[ix] = arb_mat(M5s, Nc_pw, b5)
        B7_x[ix] = arb_mat(M7s, Nc_pw, b7)
    Bl_x = {3: B3_x, 5: B5_x, 7: B7_x}

    ctx.prec = 128
    # Note |P_tilde_l^m(t)|^2 <= (2l+1)/2 for all t in [-1, 1] and |S_{mm'}| <= 1.
    B1_f = ub(B1_frob_sq.sqrt()); dB1_f = ub(dB1_frob_sq.sqrt())
    Bl_f = {l: ub(B357_frob_sq[l].sqrt()) for l in (3, 5, 7)}
    dBl_f = {l: ub(dB357_frob_sq[l].sqrt()) for l in (3, 5, 7)}
    k1_A_pw = k1_r3_ub(A - em_pw, A + em_pw)

    # PW-CS remainder bounds for R_{1, sm} = R_{1A, sm} + R_{1K, sm} (summed over all L, P).
    # Since R_{1K, sm} <= K_1 and R_{1, sm} <= T_1 <= inv_gap * K_1:
    #   Tr(R_{1,sm} S R_{1,sm} S) = Tr(R_{1,sm} S R_{1K,sm} S) + Tr(R_{1A,sm} S R_{1,sm} S)
    #     <= Tr(R_{1,sm} S K_1 S) + inv_gap * Tr(R_{1A,sm} S K_1 S).
    tr_R1s_Tmid = pw_cs_l_T(1, tr_wR1_sm, CS2_Tmid)
    tr_R1s_R1s = ub(pw_cs_l_T(1, tr_wR1_sm, CS2_K1)
                    + pw_cs_l_T(1, tr_wRA_sm, CS2_T1_crude))
    tr_R1s_Ko = pw_cs_l_K(1, tr_wR1_sm, CS2_Ko)

    # S-grid for each sector:
    # For L >= 4 on [0, 4], we use 80 intervals of width 1/20 (matching step_pw = 1/20, ds = 1/40)
    # and accumulate lower bounds on sum_{L<=3} (2L+1) ||H_{11}||_F^2 and ||H_{1,357}||_F^2!
    n_s4 = 80
    sum_f11_lo = [arb(0)] * n_s4
    sum_f13_lo = [arb(0)] * n_s4

    # Precompute cos/sin matrix for S_mid = (i + 1/2) / 20, i = 0..199 (covers [0, 10])
    sectors = [
        (0, True, 10, "L=0+"),
        (1, True, 6, "L=1-"),
        (1, False, 4, "L=1+"),  # only for subtracting from L >= 4 on [0, 4]!
        (2, True, 5, "L=2+"),
        (2, False, 5, "L=2-"),
        (3, True, 4, "L=3-"),
        (3, False, 4, "L=3+"),
    ]

    for L, nat, s_end, tag in sectors:
        ctx.prec = 128
        Sm_list, ms = swap_matrices_for_sector(L, nat, th_pw)
        dm = len(ms)
        if L == 1 and not nat:
            # Verify S^{(1,+)}(c) = -1 explicitly!
            for se in Sm_list:
                check((se[0] + arb(1)).abs_upper() < Q(1, 10 ** 20), "S^{(1,+)} != -1")
        ms1 = [m for m in ms if m <= 1]
        dm1 = len(ms1)
        mult = arb(2 * L + 1)

        # Build per-x H11(x_i) (only store as (D11 x nx_pw) matrix for fast S-transform!)
        # Actually by x <-> -x symmetry, H11(-x) = H11(x)^T, so H11(S) is Hermitian!
        ctx.prec = 53
        dim1 = dm1 * M1s
        D11 = dim1 * dim1
        # Store H11_x as (nx_pw x D11)
        H11_x_ents = [None] * (nx_pw * D11)
        lip_11 = arb(0)
        for ix in range(nx_pw):
            ixr = nx_pw - 1 - ix
            b1_l = B1_x[ix]
            b1_r_t = B1_x[ixr].transpose()
            p_l = ix * Nc_pw
            p_r = ixr * Nc_pw
            row_base = ix * D11
            fsq = arb(0)
            for ia, ma in enumerate(ms1):
                yl = Y_pw[(1, ma)]
                for ib, mb in enumerate(ms1):
                    yr = Y_pw[(1, mb)]
                    w_vec = [-yl[p_l + ic] * yr[p_r + ic] * Sm_list[ic][ia * dm + ib]
                             for ic in range(Nc_pw)]
                    blk = (mat_scale_cols(b1_l, w_vec) * b1_r_t).entries()
                    r0 = ia * M1s
                    c0 = ib * M1s
                    for r in range(M1s):
                        rb = r * M1s
                        dst = row_base + (r0 + r) * dim1 + c0
                        H11_x_ents[dst : dst + M1s] = blk[rb : rb + M1s]
                    for v in blk:
                        u = v.abs_upper()
                        fsq += u * u
            lip_11 += abs(ix - n_half_pw) * hx * fsq.sqrt()
        H11_x = arb_mat(nx_pw, D11, H11_x_ents)
        del H11_x_ents
        lip_11 = ub(lip_11)

        # For H_{1, 357}(S), we ONLY need ||H_{1, 357}(S)||_F^2 = sum_{i,j} cos(S(x_i-x_j)) <H(x_i), H(x_j)>!
        # Compute G_x = H13_x * H13_x^T (nx_pw x nx_pw) -> 1D trig polynomial d_13_sec[k]!
        Gx = arb_mat(nx_pw, nx_pw, [arb(0)] * (nx_pw * nx_pw))
        for l in (3, 5, 7):
            ml = M_sm_spec[l]
            Bl = Bl_x[l]
            for ia, ma in enumerate(ms1):
                yl = Y_pw[(1, ma)]
                for ib, mb in enumerate(ms):
                    if mb > l:
                        continue
                    yr = Y_pw[(l, mb)]
                    rows = []
                    for ix in range(nx_pw):
                        ixr = nx_pw - 1 - ix
                        p_l = ix * Nc_pw
                        p_r = ixr * Nc_pw
                        w_vec = [-yl[p_l + ic] * yr[p_r + ic] * Sm_list[ic][ia * dm + ib]
                                 for ic in range(Nc_pw)]
                        blk = mat_scale_cols(B1_x[ix], w_vec) * Bl[ixr].transpose()
                        rows.extend(blk.entries())
                    Hm = arb_mat(nx_pw, M1s * ml, rows)
                    Gx = Gx + Hm * Hm.transpose()
        gx_ents = Gx.entries()
        d13_sec = [arb(0)] * nx_pw
        for k in range(nx_pw):
            s = arb(0)
            for i in range(nx_pw - k):
                s += gx_ents[i * nx_pw + (i + k)]
            d13_sec[k] = s
        ev_13_sec = make_trig_eval(d13_sec)

        # Also compute 1D trig polynomial for ||H11(S)||_F^2!
        G11 = H11_x * H11_x.transpose()
        g11_ents = G11.entries()
        d11_sec = [arb(0)] * nx_pw
        for k in range(nx_pw):
            s = arb(0)
            for i in range(nx_pw - k):
                s += g11_ents[i * nx_pw + (i + k)]
            d11_sec[k] = s
        ev_11_sec = make_trig_eval(d11_sec)

        # Rigorous Frobenius errors on H11(S) and H_{1, 357}(S) for S in [0, s_end]
        ctx.prec = 128
        err_11_sq = arb(0)
        for ma in ms1:
            fa_x = inv_gap.sqrt() * C_lm(1, ma) * R_x.sqrt()
            fa_t = inv_gap.sqrt() * C_lm(1, ma) * R_t.sqrt()
            for mb in ms1:
                fb_x = inv_gap.sqrt() * C_lm(1, mb) * R_x.sqrt()
                fb_t = inv_gap.sqrt() * C_lm(1, mb) * R_t.sqrt()
                eq = quad_err_block(fa_x, fb_x, fa_t, fb_t, Nc_pw, arb(s_end), L)
                et = two * Q(3, 2) * real_x_tail(X_pw, M_T1_crude, tm_A, M_T1_crude, tm_A)
                ec = Q(3, 2) * (two * B1_f * dB1_f + dB1_f * dB1_f)
                err_11_sq += (eq + et + ec) ** 2
        err_11 = ub(err_11_sq.sqrt())

        err_13_sq = arb(0)
        for l in (3, 5, 7):
            yl_max = Q(2 * l + 1, 2).sqrt()
            y1_max = Q(3, 2).sqrt()
            ql = qa ** (l - 1)
            for ma in ms1:
                fa_x = inv_gap.sqrt() * C_lm(1, ma) * R_x.sqrt()
                fa_t = inv_gap.sqrt() * C_lm(1, ma) * R_t.sqrt()
                for mb in ms:
                    if mb > l:
                        continue
                    fb_x = C_lm(l, mb) * (R_x ** Q(l, 2))
                    fb_t = C_lm(l, mb) * (R_t ** Q(l, 2))
                    eq = quad_err_block(fa_x, fb_x, fa_t, fb_t, Nc_pw, arb(s_end), L)
                    et = two * y1_max * yl_max * real_x_tail(
                        X_pw, M_T1_crude, tm_A, ql * M_K1, ql * k1_A_pw)
                    ec = y1_max * yl_max * (B1_f * dBl_f[l] + dB1_f * Bl_f[l] + dB1_f * dBl_f[l])
                    err_13_sq += (eq + et + ec) ** 2
        err_13 = ub(err_13_sq.sqrt())

        # Accumulate lower bounds for L >= 4 on [0, 4] (i = 0..79)
        ctx.prec = 64
        for i in range(n_s4):
            sm = step_pw * i + ds_pw
            f11_lo, _ = ev_11_sec(sm, ds_pw)
            f13_lo, _ = ev_13_sec(sm, ds_pw)
            n11_lo = arb_max(arb(0), arb_max(arb(0), f11_lo).sqrt() - err_11)
            n13_lo = arb_max(arb(0), arb_max(arb(0), f13_lo).sqrt() - err_13)
            sum_f11_lo[i] = lb(sum_f11_lo[i] + mult * n11_lo * n11_lo)
            sum_f13_lo[i] = lb(sum_f13_lo[i] + mult * n13_lo * n13_lo)

        if L == 1 and not nat:
            tlog(f"Sector {tag} (subtraction only) done")
            continue

        # Certify sector (L, P) on S in [0, s_end] using J = [J_{1,sm}, R_{1,sm}, K_{>=3}/(1-l3)]!
        ctx.prec = 128
        hr1 = ub((tr_R1s_R1s / mult).sqrt())
        hrp = ub((tr_R1s_Ko / (mult * (arb(1) - lam3))).sqrt())
        # Exact spectral norm of the 2x2 symmetric matrix [[hr1, hrp], [hrp, t3]].
        h_rr_s = ub((hr1 + t3 + ((hr1 - t3) ** 2 + arb(4) * hrp * hrp).sqrt()) / 2)
        check(h_rr_s < arb(1), f"{tag}: h_rr_s >= 1")
        c_r_s = ub(arb(1) / (arb(1) - h_rr_s))
        c_3_s = ub(c_r_s / (arb(1) - lam3))
        r1_term = ub(c_r_s * tr_R1s_Tmid / mult)

        n_iv = s_end * 20
        n_ldl = 0
        max_ub = arb(0)
        # First collect intervals where Frobenius alone doesn't beat 1; run LDL^* on those!
        need_ldl = []
        ctx.prec = 64
        for i in range(n_iv):
            sm = step_pw * i + ds_pw
            _, f11_hi = ev_11_sec(sm, ds_pw)
            _, f13_hi = ev_13_sec(sm, ds_pw)
            _, trem_pw_hi = ev_tr_rem(sm, ds_pw)
            rem_k_pw = arb_max(arb(0), trem_pw_hi + err_pw13_tot + err_pw357_tot)
            tr13_sec_hi = (arb_max(arb(0), f13_hi).sqrt() + err_13) ** 2 + rem_k_pw / mult
            add_term = ub(r1_term + c_3_s * tr13_sec_hi)
            f11_nrm = arb_max(arb(0), f11_hi).sqrt() + err_11
            if (f11_nrm + add_term < Q(99, 100)) is True:
                max_ub = arb_max(max_ub, f11_nrm + add_term)
            else:
                need_ldl.append((i, sm, add_term))

        if need_ldl:
            # Batch-evaluate H11(sm) = sum_ix (cos(sm x_ix) + i sin(sm x_ix)) H11_x[ix]
            # with exact-rational bisection fallback (up to depth 5) if ds * lip_11 is large.
            caps = (Fraction(90, 100), Fraction(95, 100), Fraction(98, 100),
                    Fraction(99, 100), Fraction(999, 1000))
            pending = [(Fraction(2 * i + 1, 40), Fraction(1, 40), add_term)
                       for i, _, add_term in need_ldl]
            for depth in range(6):
                if not pending:
                    break
                ctx.prec = 53
                nl = len(pending)
                c_ents = []
                s_ents = []
                for sm_f, _, _ in pending:
                    sm_a = arb_from_frac(sm_f)
                    for ix in range(nx_pw):
                        sk, ck = (sm_a * (hx * (ix - n_half_pw))).sin_cos()
                        c_ents.append(ck)
                        s_ents.append(sk)
                Hr_all = (arb_mat(nl, nx_pw, c_ents) * H11_x).entries()
                Hi_all = (arb_mat(nl, nx_pw, s_ents) * H11_x).entries()
                ctx.prec = 96
                next_pending = []
                for k_idx, (sm_f, ds_f, add_term) in enumerate(pending):
                    Hr = arb_mat(dim1, dim1, Hr_all[k_idx * D11 : (k_idx + 1) * D11])
                    Hi = arb_mat(dim1, dim1, Hi_all[k_idx * D11 : (k_idx + 1) * D11])
                    ds_a = arb_from_frac(ds_f)
                    # On [sm - ds, sm + ds], ||H11(S) - H11(sm)||_2 <= ds * lip_11
                    margin_shift = ub(add_term + err_11 + ds_a * lip_11)
                    ok = False
                    for cap_f in caps:
                        cap = arb_from_frac(cap_f)
                        if is_spd_hermitian(mat_eye(dim1, cap - margin_shift) - Hr, -Hi):
                            max_ub = arb_max(max_ub, cap)
                            ok = True
                            break
                    if ok:
                        n_ldl += 1
                    elif depth < 5:
                        hds = ds_f / 2
                        next_pending.append((sm_f - hds, hds, add_term))
                        next_pending.append((sm_f + hds, hds, add_term))
                    else:
                        check(False, f"{tag} FAILED at S~{fmt_up(arb_from_frac(sm_f), 4)}, "
                                     f"shift={fmt_up(margin_shift, 4)}, add={fmt_up(add_term, 4)}")
                pending = next_pending
            check(len(pending) == 0, f"{tag} pending LDL* intervals left")

        check(max_ub < arb(1), f"{tag} max_ub >= 1")
        print(f"  CERTIFIED {tag} S in [0,{s_end}]: bound <= {fmt_up(max_ub, 4)} < 1 "
              f"(err11<={fmt_sci_up(err_11,2)}, err13<={fmt_sci_up(err_13,2)}, "
              f"h_RR<={fmt_up(h_rr_s,3)}, LDL*={len(need_ldl)}/{n_iv} [{n_ldl} sub])")
        tlog(f"Sector {tag} done")

    # Finally, certify ALL L >= 4, both parities, S in [0, 4] by subtracting L <= 3!
    ctx.prec = 128
    max_Lge4 = arb(0)
    nine = arb(9)
    for i in range(n_s4):
        sm = step_pw * i + ds_pw
        _, t11_hi = ev_tr11(sm, ds_pw)
        _, t13_hi = ev_tr13(sm, ds_pw)
        rem11 = arb_max(arb(0), (t11_hi + err_pw11_tot) - sum_f11_lo[i])
        rem13 = arb_max(arb(0), (t13_hi + err_pw13_tot) - sum_f13_lo[i])
        b = (rem11 / nine).sqrt() + c3 * (rem13 / nine)
        check(b < arb(1), f"L>=4 FAILED at S~{fmt_up(sm, 3)}: {fmt_up(b, 4)}")
        max_Lge4 = arb_max(max_Lge4, b)
    print(f"  CERTIFIED L>=4 (both parities) S in [0,4]: bound <= {fmt_up(max_Lge4, 5)} < 1")
    print(f"RESULT: PASS -- Gamma_{{267/287, 0}}(xi) >= 0 on all (L, P, S); "
          f"3+1 system is stable for all m > 20/267 (incl. all m >= 0.0750, 0.08, 0.1).")
    tlog("ALL DONE")


if __name__ == "__main__":
    main()
