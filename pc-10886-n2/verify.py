#!/usr/bin/env python3
"""Standalone exact Z[sqrt(2)] verifier for 3D Ising single-correlator block N2 (PC-10886).

Pure Python 3 standard library only (zero external dependencies, zero float literals,
zero float() conversions, zero assert statements, zero math-module imports, single-threaded).

Attribution:
    Builds on Bo Chen's accepted Physics Commons submission #6652
    (https://github.com/OpenRSI-Foundation/physics-commons/issues/6652,
    bochencs/pc10886-3d-ising-bootstrap-wider-window-n2, commit
    05927cfa4ac309f3e62061de8c3c47c4a863c18a; submitted under Physics Commons default
    Apache-2.0 code terms, with no standalone LICENSE file in that repository).
    Adapted from #6652's verify_pc10886.py are:
      (i) Q(sqrt(2)) and polynomial helpers W, wadd, wsub, wmul, wdiv, wp_zero, wp_add,
          wp_mul_w, wp_mul_p, lin2, poly1_mul, poly2_add, and z2_sign (extended here with
          bit-length fast-paths), while poly2_mul and main share names and are rewritten
          here (and _poch_q is a standard 5-line rising-Pochhammer loop analogous to poch_q);
      (ii) compute_adc_exact (including its truncated Q(sqrt(2)) power-series multiply and
           invert closures sm and si, also reused with the rho-series sq/u/zc setup in
           build_radial_elem_zz; with sq^2 and z(1+r)^2 = 4r self-checks added here),
           run_casimir_zz (including the inner 3D transverse Casimir closure CR, adapted
           from run_CR_ZZ), exact_geom_poly_sum (scalarized from the finite-difference loop
           in build_ad_hat), odd_pairs, and the D_full/num_D/cm_clr (with D_strip_rest_0,
           D_facs checks, and diff_clr added here), Dk/Dk_fp/ad/assemble_ad, fp_LT, and
           poch_sg/ccS_map/idS_poly leg-factor blocks of build_tables (adapted from
           build_master_fast);
      (iii) the 1D Pascal-triangle Bernstein transforms (_get_lcm_binom, _get_tail_weights,
            mono_to_bern_1d_affine, mono_to_bern_1d_tail, adapted from LCM_BINOM,
            pascal_aff_1d_packed, and pascal_tail_mode0_packed), _de_casteljau_split
            (adapted from de_casteljau_axis), and the 4-line flat-tensor axis-stride loop
            boilerplate reused in _strip_tensor_tail_lo and _apply_axis_transform;
      (iv) the overall D_full denominator-clearing, two-cone diagonal-split,
           binary-tree-completeness Bernstein subdivision, and stratified 2D rational plus
           gap-tile coverage design.
    Newly written or rewritten here are stage0_first_principles, exact_tw1_dk,
    build_exact_free_kernel, _contract_3d, certify_free_tile, zz_omega,
    build_radial_elem_zz (apart from reusing sm/si and the rho-series sq/u/zc setup), the
    radial-tail branch of certify_regular_tile, rewritten poly2_mul, eval_poly2_at_L, and
    main, certify_bernstein_box (with trailing power-of-2 stripping _strip_pow2_pair and
    depth-balanced axis selection), certify_poly, certify_quadrant_diagsplit,
    certify_regular_tile, stage4_coverage (extended to half-open (1/2, 5/4] and strict
    non-coverage of R_inner and (1/2, 1)), the strict fail-closed JSON/TCB guards, and the
    remaining small integer/polynomial helper functions.

Usage:
    python3 -I -B verify.py
"""

from fractions import Fraction
import json
from pathlib import Path
import sys
import time


# ---------------------------------------------------------------------------
# Basic fail-closed guard and pure-integer arithmetic helpers
# ---------------------------------------------------------------------------

def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _forbid_float(token: str):
    raise RuntimeError(f"Floating-point literal rejected in certificate: {token!r}")


def _forbid_const(token: str):
    raise RuntimeError(f"Non-finite JSON constant rejected in certificate: {token!r}")


def _no_dup_keys(pairs):
    obj = {}
    for k, v in pairs:
        require(k not in obj, f"Duplicate JSON key rejected in certificate: {k!r}")
        obj[k] = v
    return obj


def _fmt_ms(ns_start: int) -> str:
    ms = (time.monotonic_ns() - ns_start) // 1000000
    return f"{ms // 1000}.{ms % 1000:03d}s"


def _igcd(a: int, b: int) -> int:
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b != 0:
        a, b = b, a % b
    return a


def _ilcm(a: int, b: int) -> int:
    if a == 0 or b == 0:
        return 0
    g = _igcd(a, b)
    res = (a // g) * b
    return -res if res < 0 else res


_FACT_CACHE = [1, 1]


def _ifact(n: int) -> int:
    require(n >= 0, f"Negative factorial: {n}")
    while len(_FACT_CACHE) <= n:
        _FACT_CACHE.append(_FACT_CACHE[-1] * len(_FACT_CACHE))
    return _FACT_CACHE[n]


def _icomb(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def _poch_q(a: Fraction, n: int) -> Fraction:
    v = Fraction(1)
    for k in range(n):
        v *= a + k
    return v


# ---------------------------------------------------------------------------
# Exact Z[sqrt(2)] and Q(sqrt(2)) arithmetic
# ---------------------------------------------------------------------------

def z2_sign(a: int, b: int) -> int:
    """Exact sign in {-1, 0, +1} of a + b * sqrt(2) for integers a, b."""
    if a == 0:
        return 1 if b > 0 else (-1 if b < 0 else 0)
    if b == 0:
        return 1 if a > 0 else -1
    if a > 0 and b > 0:
        return 1
    if a < 0 and b < 0:
        return -1
    aa = a if a > 0 else -a
    bb = b if b > 0 else -b
    la = aa.bit_length()
    lb = bb.bit_length()
    if la >= lb + 2:
        return 1 if a > 0 else -1
    if lb >= la + 1:
        return -1 if a > 0 else 1
    a2 = aa * aa
    b2 = 2 * bb * bb
    if a > 0:
        return 1 if a2 > b2 else (-1 if a2 < b2 else 0)
    return 1 if b2 > a2 else (-1 if b2 < a2 else 0)


def W(a=0, b=0):
    return (Fraction(a), Fraction(b))


def wadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def wsub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def wmul(x, y):
    return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def wdiv(x, y):
    norm = y[0] * y[0] - 2 * y[1] * y[1]
    require(norm != 0, "Division by zero in Q(sqrt(2))")
    return ((x[0] * y[0] - 2 * y[1] * x[1]) / norm, (x[1] * y[0] - x[0] * y[1]) / norm)


def wscale_q(x, q: Fraction):
    return (x[0] * q, x[1] * q)


# ---------------------------------------------------------------------------
# Exact 1D and 2D polynomial arithmetic over Z and Q(sqrt(2))
# ---------------------------------------------------------------------------

def poly1_mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] += x * y
    return c


def poly1_shift_q(coeffs, shift: Fraction):
    """Exact coefficients of P(shift + t) in Q[t]."""
    d = len(coeffs) - 1
    out = [Fraction(0)] * (d + 1)
    for k, ck in enumerate(coeffs):
        if ck:
            for j in range(k + 1):
                out[j] += Fraction(ck) * _icomb(k, j) * (shift ** (k - j))
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly2_trim(A):
    end_i = len(A)
    while end_i > 1 and all(v == 0 for v in A[end_i - 1]):
        end_i -= 1
    max_j = 0
    for i in range(end_i):
        row = A[i]
        for j in range(len(row) - 1, max_j, -1):
            if row[j] != 0:
                max_j = j
                break
    return [A[i][:max_j + 1] for i in range(end_i)]


def poly2_add(A, B, sA: int = 1, sB: int = 1):
    d0 = len(A) if len(A) >= len(B) else len(B)
    d1 = len(A[0]) if len(A[0]) >= len(B[0]) else len(B[0])
    C = [[0] * d1 for _ in range(d0)]
    if sA:
        for i, rA in enumerate(A):
            rC = C[i]
            for j, v in enumerate(rA):
                if v:
                    rC[j] += v * sA
    if sB:
        for i, rB in enumerate(B):
            rC = C[i]
            for j, v in enumerate(rB):
                if v:
                    rC[j] += v * sB
    return C


def poly2_mul(A, B):
    dA0, dA1 = len(A) - 1, len(A[0]) - 1
    dB0, dB1 = len(B) - 1, len(B[0]) - 1
    if (dA0 + 1) * (dA1 + 1) < (dB0 + 1) * (dB1 + 1):
        A, B = B, A
        dA0, dA1, dB0, dB1 = dB0, dB1, dA0, dA1
    nzB = [(i, j, B[i][j]) for i in range(dB0 + 1) for j in range(dB1 + 1) if B[i][j] != 0]
    if not nzB:
        return [[0]]
    C = [[0] * (dA1 + dB1 + 1) for _ in range(dA0 + dB0 + 1)]
    if len(nzB) <= 24:
        for bi, bj, bv in nzB:
            if bv == 1:
                for ai in range(dA0 + 1):
                    rA = A[ai]
                    rC = C[ai + bi]
                    for aj, av in enumerate(rA):
                        if av:
                            rC[aj + bj] += av
            elif bv == -1:
                for ai in range(dA0 + 1):
                    rA = A[ai]
                    rC = C[ai + bi]
                    for aj, av in enumerate(rA):
                        if av:
                            rC[aj + bj] -= av
            else:
                for ai in range(dA0 + 1):
                    rA = A[ai]
                    rC = C[ai + bi]
                    for aj, av in enumerate(rA):
                        if av:
                            rC[aj + bj] += av * bv
        return C
    for ai in range(dA0 + 1):
        rA = A[ai]
        for bi, bj, bv in nzB:
            rC = C[ai + bi]
            for aj, av in enumerate(rA):
                if av:
                    rC[aj + bj] += av * bv
    return C


def lin2(c0: int, cL: int, cT: int):
    return [[c0, cT], [cL, 0]]


def eval_poly2_at_L(P, Lv: int):
    d0 = len(P) - 1
    d1 = len(P[0]) - 1
    out = [0] * (d1 + 1)
    for i in range(d0, -1, -1):
        row = P[i]
        for j in range(d1 + 1):
            out[j] = out[j] * Lv + row[j]
    return out


def shift_poly2_tau_plus_1(P):
    """Exact substitution tau = 1 + u into Z[L, tau]."""
    d0 = len(P)
    d1 = len(P[0])
    out = [[0] * d1 for _ in range(d0)]
    for i in range(d0):
        row = P[i]
        orow = out[i]
        for k in range(d1):
            ck = row[k]
            if ck:
                for j in range(k + 1):
                    orow[j] += ck * _icomb(k, j)
    return out


def poly2_eq(A, B) -> bool:
    d0 = len(A) if len(A) >= len(B) else len(B)
    d1A = len(A[0]) if A else 0
    d1B = len(B[0]) if B else 0
    d1 = d1A if d1A >= d1B else d1B
    for i in range(d0):
        for j in range(d1):
            v1 = A[i][j] if i < len(A) and j < len(A[i]) else 0
            v2 = B[i][j] if i < len(B) and j < len(B[i]) else 0
            if v1 != v2:
                return False
    return True


def wp_zero():
    return ([[0]], [[0]], 1)


def wp_is_zero(X) -> bool:
    return X[0] == [[0]] and X[1] == [[0]]


def wp_reduce(X):
    A, B, d = X
    g = d
    for r in A:
        for v in r:
            if v:
                g = _igcd(g, v)
                if g == 1:
                    return (A, B, d)
    for r in B:
        for v in r:
            if v:
                g = _igcd(g, v)
                if g == 1:
                    return (A, B, d)
    if g > 1:
        return ([[v // g for v in r] for r in A], [[v // g for v in r] for r in B], d // g)
    return (A, B, d)


def wp_add(X, Y):
    if wp_is_zero(X):
        return Y
    if wp_is_zero(Y):
        return X
    l = _ilcm(X[2], Y[2])
    mX, mY = l // X[2], l // Y[2]
    return (poly2_add(X[0], Y[0], mX, mY), poly2_add(X[1], Y[1], mX, mY), l)


def wp_mul_w(X, w):
    a, b = w[0], w[1]
    if (a == 0 and b == 0) or wp_is_zero(X):
        return wp_zero()
    l = _ilcm(a.denominator, b.denominator)
    ia, ib = int(a * l), int(b * l)
    return (poly2_add(X[0], X[1], ia, 2 * ib), poly2_add(X[0], X[1], ib, ia), X[2] * l)


def wp_mul_p(X, P):
    if wp_is_zero(X):
        return wp_zero()
    return (poly2_mul(X[0], P), poly2_mul(X[1], P), X[2])


# ---------------------------------------------------------------------------
# Exact Z[sqrt(2)] multivariate Bernstein positivity certifier
# ---------------------------------------------------------------------------

_LCM_BINOM_CACHE = {}
_TAIL_CACHE = {}


def _get_lcm_binom(d: int):
    r = _LCM_BINOM_CACHE.get(d)
    if r is None:
        bs = [_icomb(d, j) for j in range(d + 1)]
        l = 1
        for x in bs:
            l = _ilcm(l, x)
        r = [l // x for x in bs]
        _LCM_BINOM_CACHE[d] = r
    return r


def _get_tail_weights(d: int, strip_lo: int, p: int, q: int):
    key = (d, strip_lo, p, q)
    r = _TAIL_CACHE.get(key)
    if r is None:
        d2 = d - strip_lo
        pp = [1] * (d + 1)
        qp = [1] * (d + 1)
        for k in range(1, d + 1):
            pp[k] = pp[k - 1] * p
            qp[k] = qp[k - 1] * q
        bscale = _get_lcm_binom(d2)
        r = [pp[d - (strip_lo + j)] * qp[strip_lo + j] * bscale[j] for j in range(d2 + 1)]
        _TAIL_CACHE[key] = r
    return r


def mono_to_bern_1d_affine(coeffs, a: Fraction, b: Fraction):
    require(b > a, f"Invalid affine interval [{a}, {b}]")
    h = b - a
    d = len(coeffs) - 1
    if d < 0:
        return []
    q = _ilcm(a.denominator, h.denominator)
    pa = int(a * q)
    ph = int(h * q)
    qh = [1] * (d + 1)
    for k in range(1, d + 1):
        qh[k] = qh[k - 1] * q
    u = [coeffs[k] * qh[d - k] for k in range(d + 1)]
    if pa != 0:
        for s in range(d):
            for j in range(d - 1, s - 1, -1):
                u[j] += pa * u[j + 1]
    bscale = _get_lcm_binom(d)
    php = 1
    for j in range(d + 1):
        u[j] *= php * bscale[j]
        php *= ph
    for s in range(d):
        for i in range(d, s, -1):
            u[i] += u[i - 1]
    return u


def mono_to_bern_1d_tail(coeffs, c: Fraction, strip_lo: int = 0):
    require(c > 0, f"Tail lower bound must be > 0, got {c}")
    d = len(coeffs) - 1
    for j in range(strip_lo):
        require(coeffs[d - j] == 0, "Nonzero coefficient stripped in tail compactification")
    d2 = d - strip_lo
    wts = _get_tail_weights(d, strip_lo, c.numerator, c.denominator)
    u = [coeffs[d - (strip_lo + j)] * wts[j] for j in range(d2 + 1)]
    for s in range(d2):
        for i in range(d2, s, -1):
            u[i] += u[i - 1]
    return u


def _strip_tensor_tail_lo(T1, T2, dims, axis: int) -> int:
    nvar = len(dims)
    d_len = dims[axis]
    stride = 1
    for a in range(nvar - 1, axis, -1):
        stride *= dims[a]
    outer = 1
    for a in range(axis):
        outer *= dims[a]
    block = d_len * stride
    strip = 0
    while strip < d_len - 1:
        idx = d_len - 1 - strip
        zero = True
        for o in range(outer):
            base = o * block + idx * stride
            for s in range(stride):
                if T1[base + s] != 0 or T2[base + s] != 0:
                    zero = False
                    break
            if not zero:
                break
        if zero:
            strip += 1
        else:
            break
    return strip


def _apply_axis_transform(T, dims, axis: int, spec, strip_lo: int = 0):
    kind = spec[0]
    require(kind in ("aff", "tail"), f"Unknown axis transform kind: {kind!r}")
    nvar = len(dims)
    d_len = dims[axis]
    stride = 1
    for a in range(nvar - 1, axis, -1):
        stride *= dims[a]
    outer = 1
    for a in range(axis):
        outer *= dims[a]
    block = d_len * stride
    new_len = d_len if kind == "aff" else (d_len - strip_lo)
    out = [0] * (outer * new_len * stride)
    new_block = new_len * stride
    for o in range(outer):
        ob = o * block
        nb = o * new_block
        for s in range(stride):
            fiber = [T[ob + k * stride + s] for k in range(d_len)]
            if not any(fiber):
                continue
            if kind == "aff":
                nf = mono_to_bern_1d_affine(fiber, spec[1], spec[2])
            else:
                nf = mono_to_bern_1d_tail(fiber, spec[1], strip_lo)
            for k in range(new_len):
                out[nb + k * stride + s] = nf[k]
    return out, new_len


def _de_casteljau_split(B, dims, axis: int):
    nvar = len(dims)
    d_len = dims[axis]
    d = d_len - 1
    stride = 1
    for a in range(nvar - 1, axis, -1):
        stride *= dims[a]
    outer = 1
    for a in range(axis):
        outer *= dims[a]
    block = d_len * stride
    Lh = [0] * len(B)
    Rh = [0] * len(B)
    for o in range(outer):
        ob = o * block
        for s in range(stride):
            cur = [B[ob + k * stride + s] for k in range(d_len)]
            if not any(cur):
                continue
            Lh[ob + s] = cur[0] << d
            Rh[ob + d * stride + s] = cur[d] << d
            for r in range(1, d_len):
                nxt = [cur[j] + cur[j + 1] for j in range(d_len - r)]
                sh = d - r
                Lh[ob + r * stride + s] = nxt[0] << sh
                Rh[ob + (d - r) * stride + s] = nxt[d - r] << sh
                cur = nxt
    return Lh, Rh


def _strip_pow2_pair(A, B):
    orb = 0
    for v in A:
        if v:
            orb |= v if v > 0 else -v
            if orb & 1:
                return A, B
    for v in B:
        if v:
            orb |= v if v > 0 else -v
            if orb & 1:
                return A, B
    if orb == 0:
        return A, B
    sh = (orb & -orb).bit_length() - 1
    if sh > 0:
        return [v >> sh for v in A], [v >> sh for v in B]
    return A, B


def _corner_indices(dims):
    res = [0]
    for d_len in dims:
        if d_len > 1:
            res = [x * d_len for x in res] + [x * d_len + (d_len - 1) for x in res]
    return res


def _z2_neg_score(a: int, b: int) -> int:
    # Heuristic proxy only (never affects soundness).
    v = a * 1024 + b * 1448
    return -v if v < 0 else v


def certify_bernstein_box(B1, B2, dims, strict: bool = False, max_boxes: int = 20000):
    nvar = len(dims)
    require(nvar >= 1, "Empty Bernstein tensor dimensions")
    n_tot = 1
    for d_len in dims:
        require(isinstance(d_len, int) and not isinstance(d_len, bool) and d_len >= 1, f"Invalid Bernstein dim: {d_len!r}")
        n_tot *= d_len
    require(len(B1) == n_tot and len(B2) == n_tot, f"Bernstein tensor length mismatch: {len(B1)}, {len(B2)} vs {n_tot}")
    corners = _corner_indices(dims)
    strides = [1] * nvar
    for a in range(nvar - 2, -1, -1):
        strides[a] = strides[a + 1] * dims[a + 1]
    B1, B2 = _strip_pow2_pair(B1, B2)
    init_box = tuple((Fraction(0), Fraction(1)) for _ in range(nvar))
    stack = [(B1, B2, init_box, (0,) * nvar)]
    processed = 0
    leaves = 0
    splits = 0
    while stack:
        c1, c2, box, depths = stack.pop()
        processed += 1
        for ci in corners:
            sg = z2_sign(c1[ci], c2[ci])
            if sg < 0 or (strict and sg == 0):
                pt = tuple(box[a][0] if ((ci // strides[a]) % dims[a]) == 0 else box[a][1] for a in range(nvar))
                return False, {"reason": "corner_counterexample", "processed": processed, "t_pt": pt}
        all_ok = True
        worst_idx = -1
        worst_score = -1
        for idx in range(len(c1)):
            sg = z2_sign(c1[idx], c2[idx])
            if sg < 0 or (strict and sg == 0):
                all_ok = False
                sc = _z2_neg_score(c1[idx], c2[idx])
                if sc > worst_score:
                    worst_score = sc
                    worst_idx = idx
        if all_ok:
            leaves += 1
            continue
        if processed >= max_boxes:
            return False, {"reason": "max_boxes", "processed": processed}
        best_ax = -1
        best_pri = None
        for a in range(nvar):
            if dims[a] <= 1:
                continue
            coord = (worst_idx // strides[a]) % dims[a]
            is_int = 1 if (coord > 0 and coord < dims[a] - 1) else 0
            pri = (is_int, -depths[a], dims[a])
            if best_pri is None or pri > best_pri:
                best_pri = pri
                best_ax = a
        if best_ax < 0:
            return False, {"reason": "constant_nonpos", "processed": processed}
        L1, R1 = _de_casteljau_split(c1, dims, best_ax)
        L2, R2 = _de_casteljau_split(c2, dims, best_ax)
        L1, L2 = _strip_pow2_pair(L1, L2)
        R1, R2 = _strip_pow2_pair(R1, R2)
        mid_pt = (box[best_ax][0] + box[best_ax][1]) * Fraction(1, 2)
        boxL = box[:best_ax] + ((box[best_ax][0], mid_pt),) + box[best_ax + 1:]
        boxR = box[:best_ax] + ((mid_pt, box[best_ax][1]),) + box[best_ax + 1:]
        nd = depths[:best_ax] + (depths[best_ax] + 1,) + depths[best_ax + 1:]
        splits += 1
        stack.append((R1, R2, boxR, nd))
        stack.append((L1, L2, boxL, nd))
    require(len(stack) == 0 and leaves == splits + 1 and processed == leaves + splits,
            "Bernstein binary-tree completeness invariant failed")
    return True, {"leaves": leaves, "splits": splits, "processed": processed}


def certify_poly(T1, T2, dims, specs, strict: bool = False, max_boxes: int = 20000):
    cur1, cur2 = list(T1), list(T2)
    cur_dims = list(dims)
    for ax, sp in enumerate(specs):
        if sp[0] == "tail":
            sl = _strip_tensor_tail_lo(cur1, cur2, cur_dims, ax)
            cur1, nl1 = _apply_axis_transform(cur1, cur_dims, ax, sp, sl)
            cur2, nl2 = _apply_axis_transform(cur2, cur_dims, ax, sp, sl)
        else:
            cur1, nl1 = _apply_axis_transform(cur1, cur_dims, ax, sp)
            cur2, nl2 = _apply_axis_transform(cur2, cur_dims, ax, sp)
        require(nl1 == nl2, "Bernstein dimension mismatch")
        cur_dims[ax] = nl1
    return certify_bernstein_box(cur1, cur2, cur_dims, strict=strict, max_boxes=max_boxes)


def certify_quadrant_diagsplit(P1, P2, dL: int, dV: int, dS: int, L_cut: Fraction, V_min: Fraction, s_spec, max_boxes: int = 20000):
    """Certify P(L, V, s) >= 0 on {L >= L_cut, V >= V_min, s in s_spec} via two cones."""
    require(L_cut > 0 and V_min > 0, "Need positive L_cut, V_min")
    pL, qL = L_cut.numerator, L_cut.denominator
    pV, qV = V_min.numerator, V_min.denominator
    sL = [(pL ** i) * (qL ** (dL - i)) for i in range(dL + 1)]
    sV = [(pV ** j) * (qV ** (dV - j)) for j in range(dV + 1)]
    nS = dS + 1
    dTot = 0
    for i in range(dL + 1):
        for j in range(dV + 1):
            base = (i * (dV + 1) + j) * nS
            if any(P1[base + k] != 0 or P2[base + k] != 0 for k in range(nS)):
                if i + j > dTot:
                    dTot = i + j
    C1_1 = [0] * ((dTot + 1) * (dV + 1) * nS)
    C1_2 = [0] * ((dTot + 1) * (dV + 1) * nS)
    C2_1 = [0] * ((dL + 1) * (dTot + 1) * nS)
    C2_2 = [0] * ((dL + 1) * (dTot + 1) * nS)
    for i in range(dL + 1):
        for j in range(dV + 1):
            sc = sL[i] * sV[j]
            sb = (i * (dV + 1) + j) * nS
            b1 = ((i + j) * (dV + 1) + j) * nS
            b2 = (i * (dTot + 1) + (i + j)) * nS
            for k in range(nS):
                v1 = P1[sb + k]
                v2 = P2[sb + k]
                if v1:
                    u1 = v1 * sc
                    C1_1[b1 + k] += u1
                    C2_1[b2 + k] += u1
                if v2:
                    u2 = v2 * sc
                    C1_2[b1 + k] += u2
                    C2_2[b2 + k] += u2
    ok1, st1 = certify_poly(C1_1, C1_2, (dTot + 1, dV + 1, nS), (("tail", Fraction(1)), ("tail", Fraction(1)), s_spec), False, max_boxes)
    if not ok1:
        return False, {"cone": 1, "st": st1}
    ok2, st2 = certify_poly(C2_1, C2_2, (dL + 1, dTot + 1, nS), (("tail", Fraction(1)), ("tail", Fraction(1)), s_spec), False, max_boxes)
    if not ok2:
        return False, {"cone": 2, "st": st2}
    return True, {"leaves": st1["leaves"] + st2["leaves"], "cone1": st1["leaves"], "cone2": st2["leaves"]}


# ---------------------------------------------------------------------------
# Exact conformal-block engine (Q(sqrt(2))[L, tau])
# ---------------------------------------------------------------------------

def odd_pairs(LAM: int):
    return [(m, n) for m in range(1, LAM + 1) for n in range(m) if (m + n) % 2 == 1 and m + n <= LAM]


def compute_adc_exact(M2: int):
    """Exact Q(sqrt(2)) map from radial derivatives d_r^k to a-derivatives d_a^n at a = 1 (z = 1/2)."""
    r0 = W(3, -2)
    r0inv = W(3, 2)
    require(wmul(r0, r0inv) == W(1, 0), "r0 * r0inv != 1")
    NS = M2

    def sm(A, B):
        C = [W(0, 0)] * (NS + 1)
        for i in range(NS + 1):
            for j in range(NS + 1 - i):
                C[i + j] = wadd(C[i + j], wmul(A[i], B[j]))
        return C

    def si(A):
        C = [W(0, 0)] * (NS + 1)
        C[0] = wdiv(W(1, 0), A[0])
        for k in range(1, NS + 1):
            s = W(0, 0)
            for j in range(1, k + 1):
                s = wadd(s, wmul(A[j], C[k - j]))
            C[k] = wdiv((-s[0], -s[1]), A[0])
        return C

    sq = [W(0, 0)] * (NS + 1)
    b = Fraction(1)
    for k in range(NS + 1):
        sq[k] = W(b, 0)
        b = b * (Fraction(1, 2) - k) * Fraction(-2, k + 1)
    # Check sq^2 == 1 - 2w mod w^{NS+1}
    sq2 = sm(sq, sq)
    require(sq2[0] == W(1, 0) and (NS < 1 or sq2[1] == W(-2, 0)), "sqrt series mismatch")
    for k in range(2, NS + 1):
        require(sq2[k] == W(0, 0), "sqrt series higher mismatch")
    u = [wmul(W(0, Fraction(1, 2)), sq[k]) for k in range(NS + 1)]
    u[0] = wadd(u[0], W(1, 0))
    zc = [W(0, 0)] * (NS + 1)
    zc[0] = W(Fraction(1, 2), 0)
    zc[1] = W(1, 0)
    r_ser = sm(zc, si(sm(u, u)))
    # Check z (1 + r)^2 == 4 r mod w^{NS+1}
    opr = [wadd(r_ser[k], W(1, 0) if k == 0 else W(0, 0)) for k in range(NS + 1)]
    lhs = sm(zc, sm(opr, opr))
    for k in range(NS + 1):
        require(lhs[k] == wscale_q(r_ser[k], Fraction(4)), f"z(1+r)^2 != 4r at w^{k}")
    Pj = [wmul(c, r0inv) for c in r_ser]
    aAB = [[W(0, 0)] * (NS + 1) for _ in range(NS + 1)]
    pw = [W(0, 0)] * (NS + 1)
    pw[0] = W(1, 0)
    for j in range(NS + 1):
        for n in range(NS + 1):
            fn = _ifact(n)
            aAB[n][j] = (pw[n][0] * fn, pw[n][1] * fn)
        if j < NS:
            pw = sm(pw, Pj)
    adc = []
    for n in range(NS + 1):
        tw = Fraction(1, 1 << n)
        r0k = W(1, 0)
        row = []
        for k in range(n + 1):
            s = W(0, 0)
            for j in range(k + 1):
                c = _icomb(k, j)
                t = (aAB[n][j][0] * c, aAB[n][j][1] * c)
                s = wsub(s, t) if (k - j) % 2 == 1 else wadd(s, t)
            sc = tw / Fraction(_ifact(k))
            row.append(wmul((r0k[0] * sc, r0k[1] * sc), s))
            r0k = wmul(r0k, r0)
        adc.append(row)
    return r0, r0inv, adc


def exact_tw1_dk(M2: int, r0):
    """Exact d^k/dr^k (1 / (1 - r^2))|_{r=r0} in Q(sqrt(2))."""
    c0 = wsub(W(1, 0), wmul(r0, r0))
    c1 = (-2 * r0[0], -2 * r0[1])
    c2 = W(-1, 0)
    a = [W(0, 0)] * (M2 + 1)
    a[0] = wdiv(W(1, 0), c0)
    for k in range(1, M2 + 1):
        s = wmul(c1, a[k - 1])
        if k >= 2:
            s = wadd(s, wmul(c2, a[k - 2]))
        a[k] = wdiv((-s[0], -s[1]), c0)
    return [(a[k][0] * _ifact(k), a[k][1] * _ifact(k)) for k in range(M2 + 1)]


def exact_geom_poly_sum(s0: int, d: int, Qs_fn, q_w):
    """Exact sum_{s >= s0} Qs_fn(s) * q_w^s in Q(sqrt(2)) for deg(Q) <= d."""
    chk = Fraction(0)
    for i in range(d + 2):
        chk += ((-1) ** i) * _icomb(d + 1, i) * Fraction(Qs_fn(s0 + i))
    require(chk == 0, f"Finite-difference annihilation failed for d={d}")
    omq = wsub(W(1, 0), q_w)
    qs0 = W(1, 0)
    for _ in range(s0):
        qs0 = wmul(qs0, q_w)
    acc = W(0, 0)
    qk = W(1, 0)
    for k in range(d + 1):
        ck = Fraction(0)
        for i in range(k + 1):
            ck += ((-1) ** i) * _icomb(d + 1, i) * Fraction(Qs_fn(s0 + k - i))
        acc = wadd(acc, wscale_q(qk, ck))
        qk = wmul(qk, q_w)
    den = W(1, 0)
    for _ in range(d + 1):
        den = wmul(den, omq)
    return wmul(acc, wdiv(qs0, den))


def run_casimir_zz(ad_in, NMAX: int):
    """Exact signed d=3 transverse Casimir recursion + (a, b) -> (z, zb) derivative conversion."""
    # two_lam = 2 * (L(L+1) + D(D-3)) = 4*C_2 with D = L + tau:
    # = 4 L^2 + 4 L tau - 4 L + 2 tau^2 - 6 tau.
    two_lam = [[0, -6, 2], [-4, 4, 0], [4, 0, 0]]
    res = [[wp_zero() for _ in range(2 * (NMAX - n))] for n in range(NMAX)]

    def CR(n: int, m: int):
        if n < 0 or m < 0 or n >= NMAX or m >= 2 * (NMAX - n):
            return wp_zero()
        return res[n][m]

    for n in range(NMAX):
        for m in range(2 * (NMAX - n)):
            if n == 0:
                res[0][m] = ad_in[m]
                continue
            c1 = m * (2 - 3 * m + m * m)
            c2 = (m - 1) * m
            c3 = -m
            c4 = m * (20 + m * m + 3 * (1 + m - 2 * n) - 30 * n + 12 * n * n + m * (-15 + 12 * n))
            c5c = 2 + m * m - 6 * n + 4 * n * n + 6 * (-1 + m + n) + m * (-9 + 8 * n)
            c6 = (n - 1) * (-7 + 3 * m + 4 * n)
            c7 = 7 - m - 4 * n
            c8 = n - 1
            c9 = -1
            ss = wp_zero()
            if c1:
                ss = wp_add(ss, wp_mul_w(CR(n, m - 3), W(c1)))
            if c2:
                ss = wp_add(ss, wp_mul_w(CR(n, m - 2), W(c2)))
            if c3:
                ss = wp_add(ss, wp_mul_w(CR(n, m - 1), W(c3)))
            sl = wp_zero()
            if c4:
                sl = wp_add(sl, wp_mul_w(CR(n - 1, m - 1), W(c4)))
            p5 = [row[:] for row in two_lam]
            p5[0][0] += c5c
            sl = wp_add(sl, wp_mul_p(CR(n - 1, m), p5))
            if c6:
                sl = wp_add(sl, wp_mul_w(CR(n - 2, m + 1), W(c6)))
            if c7:
                sl = wp_add(sl, wp_mul_w(CR(n - 1, m + 1), W(c7)))
            if c8:
                sl = wp_add(sl, wp_mul_w(CR(n - 2, m + 2), W(c8)))
            if c9:
                sl = wp_add(sl, wp_mul_w(CR(n - 1, m + 2), W(c9)))
            res[n][m] = wp_add(ss, wp_mul_w(sl, W(Fraction(1, 4 * n))))
    zz = {}
    for j in range(2 * NMAX):
        lim_k = 2 * NMAX - j if (2 * NMAX - j) <= (j + 1) else (j + 1)
        for k in range(lim_k):
            acc = wp_zero()
            for n in range((j + k) // 2 + 1):
                mm = j + k - 2 * n
                if mm < 0 or n >= NMAX or mm >= 2 * (NMAX - n):
                    continue
                c_tot = 0
                for m in range(mm + 1):
                    if j >= m and j + k >= m + 2 * n and j <= m + 2 * n:
                        num = _ifact(j) * _ifact(k) * _ifact(2 * n)
                        den = _ifact(j - m) * _ifact(m) * _ifact(j + k - m - 2 * n) * _ifact(n) * _ifact(-j + m + 2 * n)
                        coef = num // den
                        if (j - m) % 2 == 1:
                            coef = -coef
                        c_tot += coef
                if c_tot:
                    acc = wp_add(acc, wp_mul_w(res[n][mm], W(c_tot)))
            zz[(j, k)] = wp_reduce(acc)
    return zz


def build_tables(KAP: int, LAM: int, need_tw1: bool = False):
    """Build exact Q(sqrt(2))[L, tau] cleared block tables and sharp omega^{(a)} majorant tables."""
    require(isinstance(KAP, int) and not isinstance(KAP, bool) and isinstance(LAM, int) and not isinstance(LAM, bool),
            "KAP and LAM must be integers")
    require(KAP >= 2 and LAM >= 1 and KAP % 2 == 0 and LAM % 2 == 1 and KAP + 2 >= LAM,
            "Need even KAP >= 2, odd LAM >= 1, and KAP + 2 >= LAM")
    NMAX = (LAM + 1) // 2
    M2 = 2 * NMAX - 1
    S = KAP // 2
    oddP = odd_pairs(LAM)

    pole_strip = lin2(-1, 2, 2)
    B0_rest = poly2_mul(lin2(0, 0, 1), lin2(1, 2, 1))
    B_den = [poly2_mul(B0_rest, pole_strip)]
    int_den = [1]
    for i in range(S - 1):
        Bi = poly2_mul(poly2_mul(lin2(2 * i + 1, 2, 2), lin2(2 * i + 2, 0, 1)), lin2(2 * i + 3, 2, 1))
        B_den.append(Bi)
        int_den.append(i + 2)
    suf_poly = [None] * (S + 1)
    suf_poly[S] = [[1]]
    for r in range(S - 1, -1, -1):
        sc = int_den[r]
        suf_poly[r] = poly2_mul(suf_poly[r + 1], [[x * sc for x in row] for row in B_den[r]])
    D_full = suf_poly[0]
    D_strip_rest_0 = poly2_mul(suf_poly[1], B0_rest)[0]
    # Verify D_full(0, tau) == (2*tau - 1) * D_strip_rest_0(tau) and every coeff of D_strip_rest_0 >= 0 (constant term 0, at least one > 0)
    chk_strip = poly1_mul([-1, 2], D_strip_rest_0)
    D0_full = D_full[0]
    for j in range(max(len(chk_strip), len(D0_full))):
        v1 = chk_strip[j] if j < len(chk_strip) else 0
        v2 = D0_full[j] if j < len(D0_full) else 0
        require(v1 == v2, "D_strip_rest_0 factorization mismatch")
    require(all(c >= 0 for c in D_strip_rest_0) and any(c > 0 for c in D_strip_rest_0), "D_strip_rest_0 not manifest positive")

    D_facs = [(1, lin2(0, 0, 1)), (1, lin2(-1, 2, 2)), (1, lin2(1, 2, 1))]
    for i in range(S - 1):
        D_facs.append((i + 2, lin2(2 * i + 1, 2, 2)))
        D_facs.append((1, lin2(2 * i + 2, 0, 1)))
        D_facs.append((1, lin2(2 * i + 3, 2, 1)))
    chk_D = [[1]]
    for sc, lf in D_facs:
        chk_D = poly2_mul(chk_D, [[sc * x for x in row] for row in lf])
    require(poly2_eq(D_full, chk_D), "D_full linear-factor product mismatch")

    num_D = []
    cur = poly2_mul(poly2_mul(lin2(-1, 0, 1), lin2(-1, 1, 1)), lin2(0, 2, 1))
    num_D.append(cur)
    for i in range(S - 1):
        sn = poly2_mul(poly2_mul(lin2(i, 1, 1), lin2(2 * i + 1, 0, 1)), lin2(2 * i + 2, 2, 1))
        cur = poly2_mul(cur, [[(2 * i + 3) * x for x in row] for row in sn])
        num_D.append(cur)

    diff_clr = {0: [[0]]}
    d_cur = [[0]]
    for s in range(S):
        d_cur = poly2_add(d_cur, poly2_mul(num_D[s], suf_poly[s + 1]))
        diff_clr[2 * (s + 1)] = d_cur
    cm_clr = {lev: poly2_add(D_full, diff_clr[lev]) for lev in range(0, KAP + 1, 2)}

    r0, r0inv, adc = compute_adc_exact(M2)
    r0_p = [W(1, 0)]
    r0i_p = [W(1, 0)]
    for _ in range(KAP + 2):
        r0_p.append(wmul(r0_p[-1], r0))
        r0i_p.append(wmul(r0i_p[-1], r0inv))
    ad_w = []
    for n in range(M2 + 1):
        w = {}
        for M in range(n + 1):
            wa = adc[n][M]
            for k in range(M + 1):
                d = M - k
                bc = _icomb(M, k)
                wt = wmul(wa, (r0i_p[d][0] * bc, r0i_p[d][1] * bc))
                w[(k, d)] = wadd(w.get((k, d), W(0, 0)), wt)
        ad_w.append(list(w.items()))

    def assemble_ad(cm_dict):
        d0m = max(len(g) for g in cm_dict.values())
        d1m = max(len(g[0]) for g in cm_dict.values())
        Dk = []
        for k in range(M2 + 1):
            G1 = [[0] * d1m for _ in range(d0m)]
            G2 = [[0] * d1m for _ in range(d0m)]
            for lev, cg in cm_dict.items():
                if lev < k:
                    continue
                fp = 1
                for i in range(k):
                    fp *= lev - i
                w = r0_p[lev - k]
                require(w[0].denominator == 1 and w[1].denominator == 1, "r0^m must lie in Z[sqrt(2)]")
                w1, w2 = int(w[0]) * fp, int(w[1]) * fp
                for i, row in enumerate(cg):
                    g1i, g2i = G1[i], G2[i]
                    for j, v in enumerate(row):
                        if v:
                            g1i[j] += v * w1
                            g2i[j] += v * w2
            Dk.append((poly2_trim(G1), poly2_trim(G2), 1))
        Dk_fp = {}
        for k in range(M2 + 1):
            Dk_fp[(k, 0)] = Dk[k]
            for d in range(1, M2 + 1 - k):
                prev = Dk_fp[(k, d - 1)]
                lf = lin2(-(d - 1), 1, 1)
                Dk_fp[(k, d)] = (poly2_mul(prev[0], lf), poly2_mul(prev[1], lf), 1)
        ad = []
        for n in range(M2 + 1):
            acc = wp_zero()
            for (k, d), wt in ad_w[n]:
                acc = wp_add(acc, wp_mul_w(Dk_fp[(k, d)], wt))
            ad.append(wp_reduce(acc))
        return ad

    zz_clr = {ab: (poly2_trim(A), poly2_trim(B), d) for ab, (A, B, d) in run_casimir_zz(assemble_ad(cm_clr), NMAX).items()}

    # Cancellation-preserving omega^{(a)} tables
    P_ra = [[[[1]]]]
    for r in range(1, M2 + 1):
        prev = P_ra[-1]
        cur_p = [[[0]] for _ in range(r + 1)]
        lf = lin2(-(r - 1), 1, 1)
        for a in range(r):
            cur_p[a] = poly2_add(cur_p[a], poly2_mul(prev[a], lf))
            cur_p[a + 1] = poly2_add(cur_p[a + 1], prev[a])
        P_ra.append(cur_p)
    zz_omega = []
    for a in range(LAM + 1):
        ad_a = []
        for n in range(M2 + 1):
            acc = wp_zero()
            for r in range(a, n + 1):
                acc = wp_add(acc, wp_mul_w((P_ra[r][a], [[0]], 1), wmul(adc[n][r], r0i_p[r])))
            ad_a.append(wp_reduce(acc))
        zz_omega.append(run_casimir_zz(ad_a, NMAX))

    q_w = wmul(r0, r0)
    S_unif = [exact_geom_poly_sum(S + 1, a + 1, lambda s, a=a: (Fraction(1) + Fraction(s, 2)) * ((2 * s) ** a), q_w) for a in range(LAM + 1)]
    S_const = [exact_geom_poly_sum(S + 1, a, lambda s, a=a: (2 * s) ** a, q_w) for a in range(LAM + 1)]

    poch_sg = [[1]]
    for i in range(1, LAM + 1):
        p = [1]
        for k in range(i):
            p = poly1_mul(p, [1 - i + k, 1])
        poch_sg.append(p)
    ccS_map = []
    idS_poly = []
    for (m, n) in oddP:
        mp_s = {}
        for i in range(m + 1):
            for j in range(n + 1):
                ab = (m - i, n - j) if (m - i) >= (n - j) else (n - j, m - i)
                wt = 2 * ((-1) ** (i + j)) * _icomb(m, i) * _icomb(n, j) * (1 << (i + j))
                p_s = [wt * c for c in poly1_mul(poch_sg[i], poch_sg[j])]
                if ab not in mp_s:
                    mp_s[ab] = p_s
                else:
                    Lm = len(mp_s[ab]) if len(mp_s[ab]) >= len(p_s) else len(p_s)
                    mp_s[ab] = [(mp_s[ab][z] if z < len(mp_s[ab]) else 0) + (p_s[z] if z < len(p_s) else 0) for z in range(Lm)]
                if i == m and j == n:
                    idS_poly.append(p_s)
        ccS_map.append(mp_s)

    tab = {
        "KAP": KAP, "LAM": LAM, "oddP": oddP, "D_full": D_full, "D_facs": D_facs,
        "D_strip_rest_0": D_strip_rest_0, "zz_clr": zz_clr, "zz_omega": zz_omega,
        "S_unif": S_unif, "S_const": S_const, "ccS_map": ccS_map, "idS_poly": idS_poly,
        "slice_cache": {}, "r0": r0,
    }
    if need_tw1:
        fp_LT = [[[1]]]
        for d in range(M2):
            fp_LT.append(poly2_mul(fp_LT[-1], lin2(-d, 1, 1)))
        dk_tw1 = exact_tw1_dk(M2, r0)
        ad_tw1 = []
        for n in range(M2 + 1):
            wd = {}
            for (k, d), wt in ad_w[n]:
                wd[d] = wadd(wd.get(d, W(0, 0)), wmul(wt, dk_tw1[k]))
            acc = wp_zero()
            for d, wt in wd.items():
                acc = wp_add(acc, wp_mul_w((fp_LT[d], [[0]], 1), wt))
            ad_tw1.append(wp_reduce(acc))
        zz_tw1 = run_casimir_zz(ad_tw1, NMAX)
        zz_diff_clr = run_casimir_zz(assemble_ad(diff_clr), NMAX)
        zz_comb = {ab: wp_reduce(wp_add(wp_mul_p(zz_tw1[ab], D_full), zz_diff_clr[ab])) for ab in zz_tw1}
        tab["zz_tw1"] = zz_tw1
        tab["zz_tw1_plus_diff_clr"] = zz_comb
        tab["S_lin"] = [exact_geom_poly_sum(S + 1, a + 1, lambda s, a=a: s * ((2 * s) ** a), q_w) for a in range(LAM + 1)]
        # Verify exact u=0 slice identity: zz_comb|_{tau=1} == D_full(L, 1) * zz_tw1|_{tau=1}
        D_u = shift_poly2_tau_plus_1(D_full)
        D_at_1 = [[row[0]] for row in D_u]
        for ab in zz_tw1:
            A1, B1, d1 = zz_tw1[ab]
            A2, B2, d2 = zz_comb[ab]
            A1u = shift_poly2_tau_plus_1(A1)
            B1u = shift_poly2_tau_plus_1(B1)
            A2u = shift_poly2_tau_plus_1(A2)
            B2u = shift_poly2_tau_plus_1(B2)
            mA = poly2_mul([[row[0]] for row in A1u], D_at_1)
            mB = poly2_mul([[row[0]] for row in B1u], D_at_1)
            require(poly2_eq([[v * d2 for v in r] for r in mA], [[r[0] * d1] for r in A2u]), f"u=0 slice A mismatch {ab}")
            require(poly2_eq([[v * d2 for v in r] for r in mB], [[r[0] * d1] for r in B2u]), f"u=0 slice B mismatch {ab}")
        tab["D_u"] = D_u
        D_u_facs = [(1, lin2(1, 0, 1)), (1, lin2(1, 2, 2)), (1, lin2(2, 2, 1))]
        for i in range(S - 1):
            D_u_facs.append((i + 2, lin2(2 * i + 3, 2, 2)))
            D_u_facs.append((1, lin2(2 * i + 3, 0, 1)))
            D_u_facs.append((1, lin2(2 * i + 4, 2, 1)))
        chk_Du = [[1]]
        for sc, lf in D_u_facs:
            chk_Du = poly2_mul(chk_Du, [[sc * x for x in row] for row in lf])
        require(poly2_eq(D_u, chk_Du), "D_u shifted factor mismatch")
        tab["D_u_facs"] = D_u_facs
        tab["zz_tw1_u"] = {ab: (shift_poly2_tau_plus_1(A), shift_poly2_tau_plus_1(B), d) for ab, (A, B, d) in zz_tw1.items()}
        tab["zz_comb_u"] = {ab: (shift_poly2_tau_plus_1(A), shift_poly2_tau_plus_1(B), d) for ab, (A, B, d) in zz_comb.items()}
        tab["zz_omega_u"] = [{ab: (shift_poly2_tau_plus_1(A), shift_poly2_tau_plus_1(B), d) for ab, (A, B, d) in zm.items()} for zm in zz_omega]
    return tab


# ---------------------------------------------------------------------------
# Stage 0: First-principles analytic identity verification
# ---------------------------------------------------------------------------

def _mv_add(A, B, s=Fraction(1)):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, Fraction(0)) + v * s
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def _mv_mul(A, B):
    out = {}
    for k1, v1 in A.items():
        for k2, v2 in B.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            nv = out.get(k, Fraction(0)) + v1 * v2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def _mv_eval(P, vals):
    acc = Fraction(0)
    for k, v in P.items():
        t = v
        for e, x in zip(k, vals):
            if e:
                t *= x ** e
        acc += t
    return acc


def stage0_first_principles(LAM_max: int) -> None:
    t0 = time.monotonic_ns()
    # 0A. d=3 2D quadratic conformal Casimir PDE D_2 g = C_2 g -> 9-coeff transverse recursion
    # Variables (u, w): z = (1+u+w)/2, zb = (1+u-w)/2, b = w^2, d = 3, C_2 = lam = (D(D-3)+L(L+1))/2.
    one = {(0, 0): Fraction(1)}
    pu = {(1, 0): Fraction(1)}
    pw = {(0, 1): Fraction(1)}
    half = Fraction(1, 2)
    z = _mv_add(_mv_add(one, pu), pw)
    z = {k: v * half for k, v in z.items()}
    zb = _mv_add(_mv_add(one, pu), pw, Fraction(-1))
    zb = {k: v * half for k, v in zb.items()}
    omz = _mv_add(one, z, Fraction(-1))
    omzb = _mv_add(one, zb, Fraction(-1))
    z2omz = _mv_mul(_mv_mul(z, z), omz)
    zb2omzb = _mv_mul(_mv_mul(zb, zb), omzb)
    zzb = _mv_mul(z, zb)
    # Note z - zb = w, so (d-2)*z*zb/(z-zb) * ((1-z)-(1-zb)) = -z*zb, and * (2w(1-z)+2w(1-zb)) = 2*z*zb*(2-z-zb).
    def to_ub(P):
        out = {}
        for (eu, ew), v in P.items():
            require(ew % 2 == 0, "Odd power of w in Casimir PDE")
            out[(eu, ew // 2)] = v
        return out
    A_uu = to_ub(_mv_add(z2omz, zb2omzb))
    A_ub = to_ub(_mv_mul({(0, 1): Fraction(4)}, _mv_add(z2omz, zb2omzb, Fraction(-1))))
    A_bb = to_ub(_mv_mul({(0, 2): Fraction(4)}, _mv_add(z2omz, zb2omzb)))
    A_u = to_ub(_mv_add(_mv_add(_mv_mul(z, z), _mv_mul(zb, zb)), zzb, Fraction(1)))
    A_u = {k: -v for k, v in A_u.items()}
    A_b = to_ub(_mv_add(
        _mv_add({k: v * 2 for k, v in _mv_add(z2omz, zb2omzb).items()},
                _mv_mul({(0, 1): Fraction(2)}, _mv_add(_mv_mul(zb, zb), _mv_mul(z, z), Fraction(-1)))),
        {k: v * 2 for k, v in _mv_mul(zzb, _mv_add(omz, omzb)).items()}
    ))
    ops = [(A_uu, 2, 0), (A_ub, 1, 1), (A_bb, 0, 2), (A_u, 1, 0), (A_b, 0, 1)]
    # Check exact identity on 5 x 5 x 3 grid of (n, m, C_2) (degrees <= (2, 3, 1) -> unique)
    for nv in range(1, 6):
        nf = Fraction(nv)
        for mv in range(0, 5):
            mf = Fraction(mv)
            for lv in (Fraction(-3, 2), Fraction(0), Fraction(5)):
                terms = {}
                for coeff, r, s in ops:
                    for (eu, eb), cf in coeff.items():
                        dn = s - 1 - eb
                        dm = r - eu
                        fac = Fraction(1)
                        for k in range(eu):
                            fac *= mf - k
                        for k in range(eb):
                            fac *= nf - 1 - k
                        terms[(dn, dm)] = terms.get((dn, dm), Fraction(0)) + cf * fac
                terms[(-1, 0)] = terms.get((-1, 0), Fraction(0)) - lv
                c00 = terms.pop((0, 0))
                require(c00 == Fraction(nv), f"Unexpected Casimir leading coeff {c00}")
                expected = {
                    (0, -3): mf * (2 - 3 * mf + mf * mf),
                    (0, -2): (mf - 1) * mf,
                    (0, -1): -mf,
                    (-1, -1): mf * (20 + mf * mf + 3 * (1 + mf - 2 * nf) - 30 * nf + 12 * nf * nf + mf * (-15 + 12 * nf)) / (4 * nf),
                    (-1, 0): (2 + mf * mf - 6 * nf + 4 * nf * nf + 6 * (-1 + mf + nf) + mf * (-9 + 8 * nf) + 4 * lv) / (4 * nf),
                    (-2, 1): (nf - 1) * (-7 + 3 * mf + 4 * nf) / (4 * nf),
                    (-1, 1): (7 - mf - 4 * nf) / (4 * nf),
                    (-2, 2): (nf - 1) / (4 * nf),
                    (-1, 2): Fraction(-1, 4 * nv),
                }
                for key, val in terms.items():
                    if val != 0:
                        require(key in expected and -val / c00 == expected[key], f"Casimir PDE mismatch at {key}")
                for key, ev in expected.items():
                    got = -terms.get(key, Fraction(0)) / c00
                    require(got == ev, f"Casimir PDE expected mismatch at {key}")

    # 0B. (a, b) -> (z, zb) derivative map check: u = p + q, b = (p - q)^2 => check e^{u x + b y}
    # For each (n, mm) with n >= 0, mm >= 0, mm + 2n <= LAM_max, compare (p+q)^mm (p-q)^{2n} / (mm! n!) * j! k!
    NMAX = (LAM_max + 1) // 2
    for n in range(NMAX):
        for mm in range(2 * (NMAX - n)):
            poly_pq = {(0, 0): 1}
            for _ in range(mm):
                nxt = {}
                for (a, b), v in poly_pq.items():
                    nxt[(a + 1, b)] = nxt.get((a + 1, b), 0) + v
                    nxt[(a, b + 1)] = nxt.get((a, b + 1), 0) + v
                poly_pq = nxt
            for _ in range(2 * n):
                nxt = {}
                for (a, b), v in poly_pq.items():
                    nxt[(a + 1, b)] = nxt.get((a + 1, b), 0) + v
                    nxt[(a, b + 1)] = nxt.get((a, b + 1), 0) - v
                poly_pq = nxt
            for j in range(mm + 2 * n + 1):
                k = mm + 2 * n - j
                if k > j:
                    continue
                direct = Fraction(poly_pq.get((j, k), 0) * _ifact(j) * _ifact(k), _ifact(mm) * _ifact(n))
                c_tot = 0
                for m in range(mm + 1):
                    if j >= m and j + k >= m + 2 * n and j <= m + 2 * n:
                        num = _ifact(j) * _ifact(k) * _ifact(2 * n)
                        den = _ifact(j - m) * _ifact(m) * _ifact(j + k - m - 2 * n) * _ifact(n) * _ifact(-j + m + 2 * n)
                        coef = num // den
                        if (j - m) % 2 == 1:
                            coef = -coef
                        c_tot += coef
                require(direct == Fraction(c_tot), f"(a,b)->(z,zb) map mismatch n={n} mm={mm} j={j} k={k}")

    # 0C. Rychkov-Yvernay (2016) eq. (3.9) -> exact 4F3 ratio (polynomial degrees (4, 2, 3) in (k, L, tau) on 5x5x5)
    def ry_indicial(pw: Fraction, Lv: Fraction, tv: Fraction):
        Dv = Lv + tv
        fp4 = pw * (pw - 1) * (pw - 2) * (pw - 3)
        fp3 = pw * (pw - 1) * (pw - 2)
        fp2 = pw * (pw - 1)
        c0 = (8 * fp4 + 8 * (2 * Dv + 5) * fp3
              + 2 * (4 * Dv * Dv + 2 * Dv * (tv + 10) - tv * tv + tv + 15) * fp2
              + (2 * Dv + 1) * (2 * Dv * (tv + 2) + (1 - tv) * tv) * pw
              + (Dv - 1) * (tv - 1) * (2 * Dv - tv))
        cm1 = (-8 * fp4 + 8 * (-2 * Dv - 3) * fp3
               + 2 * (-4 * Dv * Dv - 2 * Dv * (tv + 4) + tv * tv - tv - 3) * fp2
               + tv * (-4 * Dv * Dv + 2 * Dv * tv - tv + 1) * pw)
        return c0, cm1

    for kv in range(5):
        kf = Fraction(kv)
        for Lv in range(5):
            Lf = Fraction(Lv)
            for tv_i in range(1, 6):
                tf = Fraction(tv_i, 3) + Fraction(1)
                c0_k, _ = ry_indicial(kf, Lf, tf)
                _, cm1_kp1 = ry_indicial(kf + 1, Lf, tf)
                num = (2 * kf + 1) * (2 * Lf + 2 * kf + tf) * (2 * kf + tf - 1) * (Lf + kf + tf - 1)
                den = (kf + 1) * (2 * kf + tf) * (2 * Lf + 2 * kf + tf + 1) * (2 * Lf + 2 * kf + 2 * tf - 1)
                require(c0_k == num and cm1_kp1 == -den, f"RY (3.9) indicial mismatch k={kv} L={Lv}")

    # 0D. HOR (2013) eq. (2.13a) 4th-order diagonal ODE check on f(z) = (4r)^D / (1-r^2) * 4F3(r^2)
    Nps = 14
    def ps_add(a, b, sa=Fraction(1), sb=Fraction(1)):
        return [a[i] * sa + b[i] * sb for i in range(Nps)]
    def ps_mul(a, b):
        c = [Fraction(0)] * Nps
        for i in range(Nps):
            if a[i]:
                for j in range(Nps - i):
                    c[i + j] += a[i] * b[j]
        return c
    def ps_inv(a):
        c = [Fraction(0)] * Nps
        c[0] = Fraction(1) / a[0]
        for k in range(1, Nps):
            c[k] = -sum((a[j] * c[k - j] for j in range(1, k + 1)), Fraction(0)) / a[0]
        return c
    ipr = [Fraction(0)] * Nps
    ipr[0] = Fraction(1); ipr[1] = Fraction(1)
    imr = [Fraction(0)] * Nps
    imr[0] = Fraction(1); imr[1] = Fraction(-1)
    fac_th = ps_mul(ipr, ps_inv(imr))
    z_ps = ps_mul([Fraction(0), Fraction(4)] + [Fraction(0)] * (Nps - 2), ps_inv(ps_mul(ipr, ipr)))
    z2 = ps_mul(z_ps, z_ps)
    z3 = ps_mul(z2, z_ps)
    one_ps = [Fraction(1)] + [Fraction(0)] * (Nps - 1)
    zm1 = ps_add(z_ps, one_ps, Fraction(1), Fraction(-1))
    zm1_2 = ps_mul(zm1, zm1)
    zm1_3 = ps_mul(zm1_2, zm1)
    omr2_inv = ps_inv([Fraction(1), Fraction(0), Fraction(-1)] + [Fraction(0)] * (Nps - 3))
    def z_d_pow(sf, D, k):
        cur = sf[:]
        for j in range(k):
            th = ps_mul(fac_th, [cur[m] * (D + m) for m in range(Nps)])
            cur = ps_add(th, cur, Fraction(1), Fraction(-j))
        return cur
    for Lf in (Fraction(0), Fraction(2), Fraction(4), Fraction(7)):
        for tf in (Fraction(3, 4), Fraction(1), Fraction(7, 5), Fraction(11, 3)):
            Df = Lf + tf
            c2 = (Df * (Df - 3) + Lf * (Lf + 1)) * Fraction(1, 2)
            c4 = Lf * (Lf + 1) * (Df - 1) * (Df - 2)
            h = [Fraction(1)]
            for k in range(Nps // 2 + 1):
                h.append(h[-1] * (2 * k + 1) * (2 * Lf + 2 * k + tf) * (2 * k + tf - 1) * (Lf + k + tf - 1)
                         / ((k + 1) * (2 * k + tf) * (2 * Lf + 2 * k + tf + 1) * (2 * Lf + 2 * k + 2 * tf - 1)))
            sf = ps_mul([h[i // 2] if i % 2 == 0 else Fraction(0) for i in range(Nps)], omr2_inv)
            p3 = ps_add(z_ps, one_ps, Fraction(6), Fraction(0))
            p2 = ps_add(ps_add(z2, z_ps, Fraction(27, 4), 2 * c2), one_ps, Fraction(1), -2 * c2)
            p1 = ps_add(ps_add(z3, z_ps, Fraction(3, 4), 4 * c2), one_ps, Fraction(1), -4 * c2)
            p0 = ps_add(ps_add(z2, z_ps, Fraction(1, 2) * c2, c4 - 4 * c2), one_ps, Fraction(1), -c4 + 4 * c2)
            res = ps_mul(zm1_3, z_d_pow(sf, Df, 4))
            res = ps_add(res, ps_mul(zm1_2, ps_mul(p3, z_d_pow(sf, Df, 3))))
            res = ps_add(res, ps_mul(zm1, ps_mul(p2, z_d_pow(sf, Df, 2))))
            res = ps_add(res, ps_mul(p1, z_d_pow(sf, Df, 1)))
            res = ps_add(res, ps_mul(p0, sf))
            require(all(v == 0 for v in res), f"HOR (2.13a) ODE residual nonzero at L={Lf} tau={tf}")

    # 0E. Exact coefficient-bound polynomial identities (Prop. 3(a)--(c))
    for j in range(5):
        jf = Fraction(j)
        for ei in range(4):
            ef = Fraction(ei, 7)
            tf = Fraction(1) - ef
            lhs = (2 * jf + 1 + 2 * tf) * (2 * jf + 3 + tf) * ((jf + 1) ** 2) - (jf + tf) * (2 * jf + 1 + tf) * (2 * jf + 3) * (jf + 2)
            rhs = 4 * ef * jf * jf + ef * (11 - 3 * ef) * jf + ef * (7 - 4 * ef)
            require(lhs == rhs, "Prop. 3(c) polynomial identity mismatch")
    require(Fraction(9, 10) * Fraction(39, 20) > Fraction(1), "Free-scalar scalar-window denominator bound failed")
    # 0F. GFF obstruction check (Fitzpatrick-Kaplan 2012 eq. (43)) on diagonal at ds = 2 and positivity at ds >= 7/4
    for ds_q in (Fraction(7, 4), Fraction(2), Fraction(5, 2)):
        for n in range(5):
            for l in (0, 2, 4, 6):
                h_d = Fraction(3, 2)
                c2_fk = (2 * (_poch_q(ds_q - h_d + 1, n) ** 2) * (_poch_q(ds_q, l + n) ** 2)
                         / (Fraction(_ifact(l) * _ifact(n)) * _poch_q(l + h_d, n)
                            * _poch_q(2 * ds_q + n - 2 * h_d + 1, n)
                            * _poch_q(2 * ds_q + 2 * n + l - 1, l)
                            * _poch_q(2 * ds_q + n + l - h_d, n)))
                p_nl = c2_fk * Fraction(_ifact(l)) / _poch_q(Fraction(1, 2), l)
                require(p_nl > 0, f"GFF p_nl not positive at ds={ds_q} n={n} l={l}")
    # Verify exact diagonal match at ds = 2 mod r^14
    zp4 = ps_mul(z2, z2)
    inv_omz = ps_inv(ps_add(one_ps, z_ps, Fraction(1), Fraction(-1)))
    inv_omz4 = ps_mul(ps_mul(inv_omz, inv_omz), ps_mul(inv_omz, inv_omz))
    G_gff = ps_add(zp4, ps_mul(zp4, inv_omz4))
    acc_g = [Fraction(0)] * Nps
    for n in range(6):
        for l in (0, 2, 4, 6, 8):
            Dv = 4 + 2 * n + l
            if Dv >= Nps:
                continue
            tv = Fraction(Dv - l)
            Lf = Fraction(l)
            h_d = Fraction(3, 2)
            p_nl = (2 * (_poch_q(Fraction(3, 2), n) ** 2) * (_poch_q(Fraction(2), l + n) ** 2)
                    / (Fraction(_ifact(n)) * _poch_q(Fraction(1, 2), l) * _poch_q(l + h_d, n)
                       * _poch_q(2 + n, n) * _poch_q(3 + 2 * n + l, l) * _poch_q(Fraction(5, 2) + n + l, n)))
            h = [Fraction(1)]
            for k in range(Nps // 2 + 1):
                h.append(h[-1] * (2 * k + 1) * (2 * Lf + 2 * k + tv) * (2 * k + tv - 1) * (Lf + k + tv - 1)
                         / ((k + 1) * (2 * k + tv) * (2 * Lf + 2 * k + tv + 1) * (2 * Lf + 2 * k + 2 * tv - 1)))
            sf = ps_mul([h[i // 2] if i % 2 == 0 else Fraction(0) for i in range(Nps)], omr2_inv)
            p4 = Fraction(4) ** Dv
            for i in range(Nps - Dv):
                acc_g[i + Dv] += p_nl * p4 * sf[i]
    require(all(G_gff[i] == acc_g[i] for i in range(Nps)), "GFF diagonal block decomposition mismatch at ds=2")

    # 0G. 3D free Majorana fermion pseudoscalar sigma = (1/2) psi^T C psi (ds = 2) 2D crossing & spectrum check
    # G_maj(u, v) = 1 + u^2 + (u/v)^2 - sqrt(u)(1+u-v) - u^2 v^{-3/2}(1-u+v) + sqrt(u) v^{-3/2}(1-u-v)
    # Exact symbolic polynomial check of sv^4 G_maj(su^2, sv^2) == su^4 G_maj(sv^2, su^2) in Q[su, sv]:
    def _maj_cleared(sa_p, sb_p):
        one_p = {(0, 0): Fraction(1)}
        u_p = _mv_mul(sa_p, sa_p)
        v_p = _mv_mul(sb_p, sb_p)
        u2_p = _mv_mul(u_p, u_p)
        v2_p = _mv_mul(v_p, v_p)
        res_p = _mv_add(_mv_add(v2_p, _mv_mul(u2_p, v2_p)), u2_p)
        t1_p = _mv_mul(_mv_mul(sa_p, v2_p), _mv_add(_mv_add(one_p, u_p), v_p, Fraction(-1)))
        t2_p = _mv_mul(_mv_mul(u2_p, sb_p), _mv_add(_mv_add(one_p, u_p, Fraction(-1)), v_p))
        t3_p = _mv_mul(_mv_mul(sa_p, sb_p), _mv_add(_mv_add(one_p, u_p, Fraction(-1)), v_p, Fraction(-1)))
        res_p = _mv_add(res_p, t1_p, Fraction(-1))
        res_p = _mv_add(res_p, t2_p, Fraction(-1))
        res_p = _mv_add(res_p, t3_p)
        return {k: val for k, val in res_p.items() if val != 0}
    su_p = {(1, 0): Fraction(1)}
    sv_p = {(0, 1): Fraction(1)}
    require(_maj_cleared(su_p, sv_p) == _maj_cleared(sv_p, su_p), "G_maj symbolic crossing mismatch")
    # Exact 2D (r, t) radial expansion check through r^6 (rho = r*t, rhob = r/t, eta = (t + 1/t)/2):
    # verify g_{3,2} Casimir eigenfunction through r^6 and
    # G_maj = 1 + 4*g_{3,2} + g_{5,4} + 2*g_{6,0} + 2*g_{6,2} (mod r^7).
    def _rt_add(A, B, sc=Fraction(1)):
        R = dict(A)
        for k, val in B.items():
            nv = R.get(k, Fraction(0)) + sc * val
            if nv == 0:
                R.pop(k, None)
            else:
                R[k] = nv
        return R
    def _rt_mul(A, B, rmax):
        R = {}
        for (r1, t1), v1 in A.items():
            for (r2, t2), v2 in B.items():
                if r1 + r2 <= rmax:
                    k = (r1 + r2, t1 + t2)
                    R[k] = R.get(k, Fraction(0)) + v1 * v2
        return {k: val for k, val in R.items() if val != 0}
    def _rt_inv1m(term, rmax):
        R = {(0, 0): Fraction(1)}
        cur = {(0, 0): Fraction(1)}
        while cur:
            cur = _rt_mul(cur, term, rmax)
            R = _rt_add(R, cur)
        return R
    def _rt_P(j):
        cc = [Fraction(1)]
        for k in range(1, j + 1):
            cc.append(cc[-1] * Fraction(2 * k - 1, 2 * k))
        return {(0, j - 2 * k): cc[k] * cc[j - k] for k in range(j + 1)}
    def _rt_shift(A, kr):
        return {(er + kr, et): val for (er, et), val in A.items()}
    def _rt_div_rho_diff(A):
        by_r = {}
        for (er, et), val in A.items():
            by_r.setdefault(er, {})[et] = val
        R = {}
        for er, dt in by_r.items():
            require(all(dt.get(-et, Fraction(0)) == -val for et, val in dt.items()),
                    "Non-antisymmetric Casimir cross term")
            dt = dict(dt)
            while dt:
                mx = max(dt)
                mn = min(dt)
                require(mx >= mn + 2, "Non-divisible Casimir cross term")
                val = dt.pop(mx)
                R[(er - 1, mx - 1)] = R.get((er - 1, mx - 1), Fraction(0)) + val
                nv = dt.get(mx - 2, Fraction(0)) + val
                if nv == 0:
                    dt.pop(mx - 2, None)
                else:
                    dt[mx - 2] = nv
        res_q = {k: val for k, val in R.items() if val != 0}
        rm_chk = max((er for er, _ in A), default=0)
        require(_rt_mul(res_q, {(1, 1): Fraction(1), (1, -1): Fraction(-1)}, rm_chk) == {k: val for k, val in A.items() if val != 0},
                "Casimir cross-term exact division check failed")
        return res_q
    def _rt_casimir(A, rmax):
        rm = rmax + 2
        t1 = lambda X: {k: val * Fraction(k[0] + k[1], 2) for k, val in X.items() if k[0] + k[1] != 0}
        t2 = lambda X: {k: val * Fraction(k[0] - k[1], 2) for k, val in X.items() if k[0] - k[1] != 0}
        c1 = _rt_add({(0, 0): Fraction(1)}, _rt_mul({(2, 2): Fraction(2)}, _rt_inv1m({(2, 2): Fraction(1)}, rm), rm))
        c2 = _rt_add({(0, 0): Fraction(1)}, _rt_mul({(2, -2): Fraction(2)}, _rt_inv1m({(2, -2): Fraction(1)}, rm), rm))
        out = _rt_add(t1(t1(A)), t2(t2(A)))
        out = _rt_add(out, _rt_mul(c1, t1(A), rm), Fraction(-1))
        out = _rt_add(out, _rt_mul(c2, t2(A), rm), Fraction(-1))
        num = _rt_add(
            _rt_mul(_rt_mul({(1, -1): Fraction(1)}, {(0, 0): Fraction(1), (2, 2): Fraction(-1)}, rm), t1(A), rm),
            _rt_mul(_rt_mul({(1, 1): Fraction(1)}, {(0, 0): Fraction(1), (2, -2): Fraction(-1)}, rm), t2(A), rm),
            Fraction(-1),
        )
        cross = _rt_mul(_rt_div_rho_diff(num), _rt_inv1m({(2, 0): Fraction(1)}, rm), rm)
        out = _rt_add(out, cross)
        return {k: val for k, val in out.items() if k[0] <= rmax}
    g32_rt = _rt_add(
        _rt_shift(_rt_P(2), 3),
        _rt_add({k: val * Fraction(3, 7) for k, val in _rt_shift(_rt_P(2), 5).items()},
                {k: val * Fraction(4, 7) for k, val in _rt_shift(_rt_P(4), 5).items()}),
    )
    require(_rt_add(_rt_casimir(g32_rt, 6), g32_rt, Fraction(-3)) == {}, "g_{3,2} 2D Casimir residual nonzero")
    for dv_m, lv_m in ((5, 4), (6, 0), (6, 2)):
        eig_m = Fraction(dv_m * (dv_m - 3) + lv_m * (lv_m + 1), 2)
        fg_m = _rt_shift(_rt_P(lv_m), dv_m)
        require(_rt_add(_rt_casimir(fg_m, dv_m), fg_m, -eig_m) == {}, f"g_{{{dv_m},{lv_m}}} leading Casimir mismatch")
    rm6 = 6
    inv1_rt = _rt_mul(_rt_inv1m({(1, 1): Fraction(-1)}, rm6), _rt_inv1m({(1, -1): Fraction(-1)}, rm6), rm6)
    inv2_rt = _rt_mul(_rt_inv1m({(1, 1): Fraction(1)}, rm6), _rt_inv1m({(1, -1): Fraction(1)}, rm6), rm6)
    d1_rt = _rt_mul({(0, 0): Fraction(1), (1, 1): Fraction(1)}, {(0, 0): Fraction(1), (1, -1): Fraction(1)}, rm6)
    d2_rt = _rt_mul({(0, 0): Fraction(1), (1, 1): Fraction(-1)}, {(0, 0): Fraction(1), (1, -1): Fraction(-1)}, rm6)
    su_rt = _rt_mul({(1, 0): Fraction(4)}, inv1_rt, rm6)
    sv_rt = _rt_mul(d2_rt, inv1_rt, rm6)
    u_rt = _rt_mul(su_rt, su_rt, rm6)
    v_rt = _rt_mul(sv_rt, sv_rt, rm6)
    u2_rt = _rt_mul(u_rt, u_rt, rm6)
    isv_rt = _rt_mul(d1_rt, inv2_rt, rm6)
    iv_rt = _rt_mul(isv_rt, isv_rt, rm6)
    iv2_rt = _rt_mul(iv_rt, iv_rt, rm6)
    iv32_rt = _rt_mul(iv_rt, isv_rt, rm6)
    one_rt = {(0, 0): Fraction(1)}
    gmaj_rt = _rt_add(_rt_add(one_rt, u2_rt), _rt_mul(u2_rt, iv2_rt, rm6))
    gmaj_rt = _rt_add(gmaj_rt, _rt_mul(su_rt, _rt_add(_rt_add(one_rt, u_rt), v_rt, Fraction(-1)), rm6), Fraction(-1))
    gmaj_rt = _rt_add(gmaj_rt, _rt_mul(_rt_mul(u2_rt, iv32_rt, rm6), _rt_add(_rt_add(one_rt, u_rt, Fraction(-1)), v_rt), rm6), Fraction(-1))
    gmaj_rt = _rt_add(gmaj_rt, _rt_mul(_rt_mul(su_rt, iv32_rt, rm6), _rt_add(_rt_add(one_rt, u_rt, Fraction(-1)), v_rt, Fraction(-1)), rm6))
    model_rt = _rt_add(one_rt, g32_rt, Fraction(4 * (4 ** 3)))
    model_rt = _rt_add(model_rt, _rt_shift(_rt_P(4), 5), Fraction(4 ** 5))
    model_rt = _rt_add(model_rt, _rt_shift(_rt_P(0), 6), Fraction(2 * (4 ** 6)))
    model_rt = _rt_add(model_rt, _rt_shift(_rt_P(2), 6), Fraction(2 * (4 ** 6)))
    require(gmaj_rt == model_rt, "G_maj 2D radial block expansion mismatch mod r^7")
    # Also check exact diagonal r-series of G_maj(z^2, (1-z)^2) mod r^6: equals 1 + 4*g_{3,2} + g_{5,4} (zero at Delta=1,2,4)
    v_ps = ps_mul(ps_add(one_ps, z_ps, Fraction(1), Fraction(-1)), ps_add(one_ps, z_ps, Fraction(1), Fraction(-1)))
    inv_omz3 = ps_mul(ps_mul(inv_omz, inv_omz), inv_omz)
    mt1 = ps_add(ps_add(one_ps, z2), v_ps, Fraction(1), Fraction(-1))
    mt2 = ps_add(ps_add(one_ps, z2, Fraction(1), Fraction(-1)), v_ps)
    mt3 = ps_add(ps_add(one_ps, z2, Fraction(1), Fraction(-1)), v_ps, Fraction(1), Fraction(-1))
    G_maj_r = ps_add(ps_add(one_ps, zp4), ps_mul(zp4, inv_omz4))
    G_maj_r = ps_add(G_maj_r, ps_mul(z_ps, mt1), Fraction(1), Fraction(-1))
    G_maj_r = ps_add(G_maj_r, ps_mul(ps_mul(zp4, inv_omz3), mt2), Fraction(1), Fraction(-1))
    G_maj_r = ps_add(G_maj_r, ps_mul(ps_mul(z_ps, inv_omz3), mt3))
    require(G_maj_r[:6] == [Fraction(1), Fraction(0), Fraction(0), Fraction(256), Fraction(0), Fraction(1280)],
            f"G_maj diagonal r-series mismatch: {G_maj_r[:6]}")

    # 0H. Radial elementary-block table sanity check (LAM=5): P_j(1+s) satisfies Legendre ODE
    # (1 - (1+s)^2) P'' - 2(1+s) P' + J P = 0, and zz_ej at (E=0, J=6) matches d_z^a d_zb^b P_2(eta)|_{1/2,1/2}
    # while zz_ej at (E=2, J=0) matches R(p)*R(q) = (r/r0)^2 directly.
    zz5 = build_radial_elem_zz(5)
    def eval_ej5(ab, Ev: int, Jv: int):
        A, B, den = zz5[ab]
        aa = 0
        for i in range(len(A) - 1, -1, -1):
            r = 0
            for j in range(len(A[i]) - 1, -1, -1):
                r = r * Jv + A[i][j]
            aa = aa * Ev + r
        bb = 0
        for i in range(len(B) - 1, -1, -1):
            r = 0
            for j in range(len(B[i]) - 1, -1, -1):
                r = r * Jv + B[i][j]
            bb = bb * Ev + r
        return W(Fraction(aa, den), Fraction(bb, den))
    require(eval_ej5((0, 0), 7, 12) == W(1, 0), "zz_ej(0,0) != 1")
    # At E=0, J=6: P_2(eta) = (3/8)*(R(p)/R(q) + R(q)/R(p)) + 1/4, so d_z^a P_2(eta)|_{q=0} = (3/8)*a!*(R_a + (1/R)_a)
    # Check symmetry and exact (1, 0) value: R'(0) = 2*sqrt(2), (1/R)'(0) = -2*sqrt(2) -> d_z P_2 = 0, d_z (r/r0)^E = E*sqrt(2)
    require(eval_ej5((1, 0), 0, 6) == W(0, 0), "zz_ej(1,0) nonzero at E=0")
    require(eval_ej5((1, 0), 5, 6) == W(0, 5), "zz_ej(1,0) mismatch at E=5")
    # At E=0, J=6, (1, 1): d_z d_zb (3/8)*(R(p)/R(q) + R(q)/R(p)) = (3/4)*R'(0)*(1/R)'(0) = (3/4)*(2s2)*(-2s2) = -6
    require(eval_ej5((1, 1), 0, 6) == W(-6, 0), "zz_ej(1,1) mismatch at (0,6)")
    # Check (r/r0)^2 * P_2(eta) = (3/8)*(R(p)^2 + R(q)^2) + (1/4)*R(p)*R(q) at (2, 1):
    # (1/4) * R''(0) * R'(0); R(p) = 1 + 2*sqrt(2)*p + (4 - sqrt(2))*p^2 + ..., R'(0)=2*sqrt(2), R''(0)=8 - 2*sqrt(2):
    r_d1 = eval_ej5((1, 0), 2, 0)  # R'(0) = 2*sqrt(2)
    r_d2 = eval_ej5((2, 0), 2, 0)  # R''(0)
    r_d3 = eval_ej5((3, 0), 2, 0)  # R'''(0)
    require(eval_ej5((2, 1), 2, 6) == wscale_q(wmul(r_d2, r_d1), Fraction(1, 4)), "zz_ej(2,1) mismatch at (2,6)")
    require(eval_ej5((3, 2), 2, 6) == wscale_q(wmul(r_d3, r_d2), Fraction(1, 4)), "zz_ej(3,2) mismatch at (2,6)")
    require(eval_ej5((2, 2), 2, 6) == wscale_q(wmul(r_d2, r_d2), Fraction(1, 4)), "zz_ej(2,2) mismatch at (2,6)")
    # Also check diagonal (r/r0)^2 = R(p)^2 has d_z^a = d_p^a R(p)^2 at E=4, J=0
    require(eval_ej5((2, 0), 4, 0) == wadd(wscale_q(r_d2, Fraction(2)), wscale_q(wmul(r_d1, r_d1), Fraction(2))), "zz_ej(2,0) mismatch at (4,0)")
    # Check Legendre ODE coefficients for P_j(1+s) for jv in {0, 2, 4, 6}, k <= jv + 1
    for jv in (0, 2, 4, 6):
        Jv = Fraction(jv * (jv + 1))
        cs = [Fraction(1)]
        for k in range(1, jv + 3):
            cs.append(cs[-1] * (Jv - Fraction((k - 1) * k)) / Fraction(2 * k * k))
        for k in range(jv + 2):
            c_kp1 = cs[k + 1] if k + 1 < len(cs) else Fraction(0)
            # (1 - (1+s)^2) P'' - 2(1+s) P' + J P = (-2s - s^2) P'' + (-2 - 2s) P' + J P
            ode_k = -2 * (k + 1) * k * c_kp1 - k * (k - 1) * cs[k] - 2 * (k + 1) * c_kp1 - 2 * k * cs[k] + Jv * cs[k]
            require(ode_k == 0, f"Legendre ODE mismatch j={jv} k={k}")

    print(f"[Stage 0] PASS first-principles Casimir PDE, (a,b)->(z,zb), RY (3.9), HOR (2.13a), Prop 3(a)-(c), GFF, 2D Majorana, radial (E,J) ({_fmt_ms(t0)})", flush=True)


# ---------------------------------------------------------------------------
# Stage 2: Exact affine free-scalar endpoint functional
# ---------------------------------------------------------------------------

def build_exact_free_kernel(tab):
    """Exact Q(sqrt(2)) RREF kernel K of V^{tw1}(1/2; 1, L) (all L) and d_tau V^{tw1}(1/2; 1, 0)."""
    LAM = tab["LAM"]
    nC = len(tab["oddP"])
    dL_max = LAM
    # Evaluate ccS_map at dsig = 1/2
    cc_half = []
    for mi in range(nC):
        mp = {}
        for ab, pc in tab["ccS_map"][mi].items():
            val = Fraction(0)
            for c in reversed(pc):
                val = val * Fraction(1, 2) + Fraction(c)
            if val != 0:
                mp[ab] = val
        cc_half.append(mp)
    # Build equations: coeff of L^p in V^{tw1}_mi(1/2; 1, L) == 0 (p = 0..LAM),
    # plus coeff of L^0 * u^1 in V^{tw1}_mi(1/2; 1+u, L) == 0.
    eqs = [[W(0, 0) for _ in range(nC)] for _ in range(dL_max + 2)]
    for mi in range(nC):
        for ab, cv in cc_half[mi].items():
            require(ab in tab["zz_tw1_u"], f"Missing derivative {ab} in zz_tw1_u")
            A, B, den = tab["zz_tw1_u"][ab]
            for p in range(dL_max + 1, max(len(A), len(B))):
                require((p >= len(A) or A[p][0] == 0) and (p >= len(B) or B[p][0] == 0),
                        f"zz_tw1_u nonzero L^{p} coeff at u=0 for {ab}")
            sc = cv / Fraction(den)
            for p in range(dL_max + 1):
                va = A[p][0] if p < len(A) else 0
                vb = B[p][0] if p < len(B) else 0
                if va or vb:
                    eqs[p][mi] = wadd(eqs[p][mi], (sc * va, sc * vb))
            # u^1 at L = 0
            ua = A[0][1] if len(A[0]) > 1 else 0
            ub = B[0][1] if len(B[0]) > 1 else 0
            if ua or ub:
                eqs[dL_max + 1][mi] = wadd(eqs[dL_max + 1][mi], (sc * ua, sc * ub))
    # Match exact column-by-column RREF pivoting used during kernel generation.
    def _rref_rank(rows):
        Rm = [row[:] for row in rows]
        rr = 0
        for cc in range(nC):
            pv = -1
            for ii in range(rr, len(Rm)):
                if Rm[ii][cc] != (0, 0):
                    pv = ii
                    break
            if pv < 0:
                continue
            Rm[rr], Rm[pv] = Rm[pv], Rm[rr]
            ip = wdiv(W(1, 0), Rm[rr][cc])
            Rm[rr] = [wmul(x, ip) for x in Rm[rr]]
            for ii in range(len(Rm)):
                if ii != rr and Rm[ii][cc] != (0, 0):
                    fc_ = Rm[ii][cc]
                    Rm[ii] = [wsub(Rm[ii][jj], wmul(fc_, Rm[rr][jj])) for jj in range(nC)]
            rr += 1
        return rr

    m_rows = len(eqs)
    M = [row[:] for row in eqs]
    piv_cols = []
    r = 0
    for c in range(nC):
        piv = -1
        for i in range(r, m_rows):
            if M[i][c] != (0, 0):
                piv = i
                break
        if piv < 0:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv_p = wdiv(W(1, 0), M[r][c])
        M[r] = [wmul(x, inv_p) for x in M[r]]
        for i in range(m_rows):
            if i != r and M[i][c] != (0, 0):
                fac = M[i][c]
                M[i] = [wsub(M[i][j], wmul(fac, M[r][j])) for j in range(nC)]
        piv_cols.append(c)
        r += 1
    free_cols = [c for c in range(nC) if c not in piv_cols]
    K = []
    for fc in free_cols:
        vec = [W(0, 0)] * nC
        vec[fc] = W(1, 0)
        for idx, pc in enumerate(piv_cols):
            vec[pc] = (-M[idx][fc][0], -M[idx][fc][1])
        K.append(vec)
    # Verify K annihilates all equations AND Id(1/2)
    id_half = []
    for mi in range(nC):
        val = Fraction(0)
        for c in reversed(tab["idS_poly"][mi]):
            val = val * Fraction(1, 2) + Fraction(c)
        id_half.append(val)
    for vec in K:
        for row in eqs:
            s = W(0, 0)
            for mi in range(nC):
                if vec[mi] != (0, 0) and row[mi] != (0, 0):
                    s = wadd(s, wmul(vec[mi], row[mi]))
            require(s == (0, 0), "Kernel vector fails equation")
        sid = W(0, 0)
        for mi in range(nC):
            sid = wadd(sid, wscale_q(vec[mi], id_half[mi]))
        require(sid == (0, 0), "Kernel vector does not annihilate Id(1/2)")
    if LAM == 11:
        rank_tw1 = _rref_rank(eqs[:dL_max + 1])
        require(rank_tw1 == 6, f"Expected twist-1 rank 6 at LAM=11, got {rank_tw1}")
        require(len(piv_cols) == 7 and len(K) == 14, f"Expected total rank 7 / 14D kernel at LAM=11, got {len(piv_cols)} / {len(K)}")
    return K


def _contract_3d(coeff_map, zz_u_map):
    terms = []
    for ab, wlist in coeff_map.items():
        require(ab in zz_u_map, f"Missing derivative {ab} in zz_u_map")
        As, Bs, den_zz = zz_u_map[ab]
        lw = 1
        for w in wlist:
            lw = _ilcm(lw, _ilcm(w[0].denominator, w[1].denominator))
        wi = [(int(w[0] * lw), int(w[1] * lw)) for w in wlist]
        terms.append((As, Bs, wi, den_zz * lw))
    Lden = 1
    dL = 0
    dU = 0
    dD = 0
    for As, Bs, wi, dt in terms:
        Lden = _ilcm(Lden, dt)
        dL = max(dL, len(As) - 1, len(Bs) - 1)
        dU = max(dU, len(As[0]) - 1, len(Bs[0]) - 1)
        dD = max(dD, len(wi) - 1)
    nU = dU + 1
    nD = dD + 1
    T1 = [0] * ((dL + 1) * nU * nD)
    T2 = [0] * ((dL + 1) * nU * nD)
    for As, Bs, wi, dt in terms:
        sc = Lden // dt
        for i in range(max(len(As), len(Bs))):
            rA = As[i] if i < len(As) else []
            rB = Bs[i] if i < len(Bs) else []
            for j in range(max(len(rA), len(rB))):
                a = (rA[j] if j < len(rA) else 0) * sc
                b = (rB[j] if j < len(rB) else 0) * sc
                if a == 0 and b == 0:
                    continue
                base = (i * nU + j) * nD
                for k, (w1, w2) in enumerate(wi):
                    if w1 or w2:
                        T1[base + k] += a * w1 + 2 * b * w2
                        T2[base + k] += a * w2 + b * w1
    return T1, T2, dL, dU, dD, Lden


def certify_free_tile(tab, c_int, a1_int, delta0_q: Fraction, y0_q: Fraction, L_cut: int = 14) -> int:
    """Certify affine free-scalar endpoint functional on (1/2, 1/2 + delta0] x [1 - y0, 1 + y0]."""
    require(delta0_q > 0 and y0_q > 0 and y0_q <= Fraction(1, 20), "Invalid free-tile parameters")
    require(isinstance(L_cut, int) and not isinstance(L_cut, bool) and L_cut >= 4 and L_cut % 2 == 0,
            f"Invalid L_cut={L_cut!r}")
    K_exact = build_exact_free_kernel(tab)
    LAM = tab["LAM"]
    nC = len(tab["oddP"])
    d0k = len(K_exact)
    require(len(c_int) == d0k and len(a1_int) == nC, "Free certificate length mismatch")
    require(all(isinstance(v, int) and not isinstance(v, bool) for v in c_int), "Non-integer c_int in free tile")
    require(all(isinstance(v, int) and not isinstance(v, bool) for v in a1_int), "Non-integer a1_int in free tile")
    a0 = [W(0, 0)] * nC
    for p in range(d0k):
        cp = c_int[p]
        if cp:
            for mi in range(nC):
                a0[mi] = wadd(a0[mi], (K_exact[p][mi][0] * cp, K_exact[p][mi][1] * cp))
    den_a = 1
    for x in a0:
        den_a = _ilcm(den_a, _ilcm(x[0].denominator, x[1].denominator))
    a0_z = [(int(x[0] * den_a), int(x[1] * den_a)) for x in a0]
    a1_z = [a1_int[mi] * den_a for mi in range(nC)]

    alpha_zz_tot = {}
    for mi in range(nC):
        a0w = W(a0_z[mi][0], a0_z[mi][1])
        a1w = W(a1_z[mi], 0)
        for ab, pc in tab["ccS_map"][mi].items():
            ps = poly1_shift_q(pc, Fraction(1, 2))
            cur = alpha_zz_tot.get(ab, [])
            if len(cur) < len(ps) + 1:
                cur += [W(0, 0)] * (len(ps) + 1 - len(cur))
            for k, qv in enumerate(ps):
                if qv:
                    cur[k] = wadd(cur[k], wscale_q(a0w, qv))
                    cur[k + 1] = wadd(cur[k + 1], wscale_q(a1w, qv))
            alpha_zz_tot[ab] = cur

    def sub_scaled(T1, T2, dL, dU, dD, Lden, U1, U2, uL, uU, uD, Uden, u_shift, u_fac: Fraction):
        rL = max(dL, uL)
        rU = max(dU, uU + u_shift)
        rD = max(dD, uD)
        Rden = _ilcm(Lden, Uden * u_fac.denominator)
        sT = Rden // Lden
        sU = (Rden // (Uden * u_fac.denominator)) * u_fac.numerator
        nU = rU + 1
        nD = rD + 1
        R1 = [0] * ((rL + 1) * nU * nD)
        R2 = [0] * ((rL + 1) * nU * nD)
        for i in range(dL + 1):
            for j in range(dU + 1):
                sb = (i * (dU + 1) + j) * (dD + 1)
                db = (i * nU + j) * nD
                for k in range(dD + 1):
                    v1 = T1[sb + k]
                    v2 = T2[sb + k]
                    if v1:
                        R1[db + k] += v1 * sT
                    if v2:
                        R2[db + k] += v2 * sT
        for i in range(uL + 1):
            for j in range(uU + 1):
                sb = (i * (uU + 1) + j) * (uD + 1)
                db = (i * nU + (j + u_shift)) * nD
                for k in range(uD + 1):
                    v1 = U1[sb + k]
                    v2 = U2[sb + k]
                    if v1:
                        R1[db + k] -= v1 * sU
                    if v2:
                        R2[db + k] -= v2 * sU
        return R1, R2, rL, rU, rD, Rden

    def slice_L(T1, T2, dL, dU, dD, Lv: int):
        nU = dU + 1
        nD = dD + 1
        S1 = [0] * (nU * nD)
        S2 = [0] * (nU * nD)
        for i in range(dL, -1, -1):
            for idx in range(nU * nD):
                S1[idx] = S1[idx] * Lv + T1[i * nU * nD + idx]
                S2[idx] = S2[idx] * Lv + T2[i * nU * nD + idx]
        return S1, S2

    def mul_u_plus_1(T1, T2, dL, dU, dD):
        nUi = dU + 1
        nUo = dU + 2
        nD = dD + 1
        R1 = [0] * ((dL + 1) * nUo * nD)
        R2 = [0] * ((dL + 1) * nUo * nD)
        for i in range(dL + 1):
            for j in range(nUi):
                sb = (i * nUi + j) * nD
                db0 = (i * nUo + j) * nD
                db1 = (i * nUo + j + 1) * nD
                for k in range(nD):
                    v1 = T1[sb + k]
                    v2 = T2[sb + k]
                    if v1:
                        R1[db0 + k] += v1
                        R1[db1 + k] += v1
                    if v2:
                        R2[db0 + k] += v2
                        R2[db1 + k] += v2
        return R1, R2, dU + 1

    tot_leaves = 0
    # 1. Identity: delta * Q_Id(delta) with Q_Id > 0 on [0, delta0]
    id_poly = []
    for mi in range(nC):
        a0w = W(a0_z[mi][0], a0_z[mi][1])
        a1w = W(a1_z[mi], 0)
        ps = poly1_shift_q(tab["idS_poly"][mi], Fraction(1, 2))
        if len(id_poly) < len(ps) + 1:
            id_poly += [W(0, 0)] * (len(ps) + 1 - len(id_poly))
        for k, qv in enumerate(ps):
            if qv:
                id_poly[k] = wadd(id_poly[k], wscale_q(a0w, qv))
                id_poly[k + 1] = wadd(id_poly[k + 1], wscale_q(a1w, qv))
    require(id_poly[0] == (0, 0), "Free cert Id(1/2) != 0")
    qid = id_poly[1:]
    ld = 1
    for x in qid:
        ld = _ilcm(ld, _ilcm(x[0].denominator, x[1].denominator))
    ok, st = certify_poly([int(x[0] * ld) for x in qid], [int(x[1] * ld) for x in qid], (len(qid),), (("aff", Fraction(0), delta0_q),), True)
    require(ok, f"Free cert Id failed: {st}")
    tot_leaves += st["leaves"]

    # 2. A_raw(delta, L) = [alpha(delta) . V^{tw1}(1/2 + delta; 1, L)] / delta >= 0
    W1, W2, wL, wU, wD, _ = _contract_3d(alpha_zz_tot, tab["zz_tw1_u"])
    for i in range(wL + 1):
        idx0 = (i * (wU + 1)) * (wD + 1)
        require(W1[idx0] == 0 and W2[idx0] == 0, f"A_raw nonzero at delta=0, L^{i}")
    A1 = [W1[(i * (wU + 1)) * (wD + 1) + k + 1] for i in range(wL + 1) for k in range(wD)]
    A2 = [W2[(i * (wU + 1)) * (wD + 1) + k + 1] for i in range(wL + 1) for k in range(wD)]
    for Lv in [0, 2] + list(range(4, L_cut, 2)):
        S1, S2 = slice_L(A1, A2, wL, 0, wD - 1, Lv)
        ok, st = certify_poly(S1, S2, (wD,), (("aff", Fraction(0), delta0_q),), False)
        require(ok, f"Free cert A_L{Lv} failed: {st}")
        tot_leaves += st["leaves"]
    ok, st = certify_poly(A1, A2, (wL + 1, wD), (("tail", Fraction(L_cut)), ("aff", Fraction(0), delta0_q)), False)
    require(ok, f"Free cert A_tail failed: {st}")
    tot_leaves += st["leaves"]

    # 3. Sharp cancellation-preserving omega^{(a)} majorant
    P1, P2, pL, pU, pD, Pden = _contract_3d(alpha_zz_tot, tab["zz_comb_u"])
    U_dict = {}
    for a in range(LAM + 1):
        M1, M2, mL, mU, mD, Mden = _contract_3d(alpha_zz_tot, tab["zz_omega_u"][a])
        sa = tab["S_lin"][a]
        nUm = mU + 1
        nDm = mD + 1
        for i in range(mL + 1):
            for j in range(nUm):
                base = (i * nUm + j) * nDm
                for k in range(nDm):
                    v1 = M1[base + k]
                    v2 = M2[base + k]
                    if v1 == 0 and v2 == 0:
                        continue
                    if z2_sign(v1, v2) < 0:
                        v1, v2 = -v1, -v2
                    cw = wmul(sa, (Fraction(v1, Mden), Fraction(v2, Mden)))
                    key = (i, j, k)
                    U_dict[key] = wadd(U_dict.get(key, W(0, 0)), cw)
    U_dict = {k: v for k, v in U_dict.items() if v != (0, 0)}
    uL0 = max(k[0] for k in U_dict)
    uU0 = max(k[1] for k in U_dict)
    uD = max(k[2] for k in U_dict)
    Uden = 1
    for v in U_dict.values():
        Uden = _ilcm(Uden, _ilcm(v[0].denominator, v[1].denominator))
    slices1 = []
    slices2 = []
    for k in range(uD + 1):
        S1 = [[0] * (uU0 + 1) for _ in range(uL0 + 1)]
        S2 = [[0] * (uU0 + 1) for _ in range(uL0 + 1)]
        for (i, j, kk), (wa, wb) in U_dict.items():
            if kk == k:
                S1[i][j] = int(wa * Uden)
                S2[i][j] = int(wb * Uden)
        for sc, lf in tab["D_u_facs"]:
            lfm = [[sc * x for x in row] for row in lf]
            S1 = poly2_mul(S1, lfm)
            S2 = poly2_mul(S2, lfm)
        slices1.append(S1)
        slices2.append(S2)
    uL = max(max(len(s) - 1 for s in slices1), max(len(s) - 1 for s in slices2))
    uU = max(max(len(r) - 1 for s in slices1 for r in s), max(len(r) - 1 for s in slices2 for r in s))
    nUu = uU + 1
    nDu = uD + 1
    require(len(slices1) == nDu and len(slices2) == nDu, "U slice count mismatch")
    U1 = [0] * ((uL + 1) * nUu * nDu)
    U2 = [0] * ((uL + 1) * nUu * nDu)
    for k in range(nDu):
        S1, S2 = slices1[k], slices2[k]
        for i, row in enumerate(S1):
            for j, val in enumerate(row):
                if val:
                    U1[(i * nUu + j) * nDu + k] = val
        for i, row in enumerate(S2):
            for j, val in enumerate(row):
                if val:
                    U2[(i * nUu + j) * nDu + k] = val

    # 4. Scalar window L = 0, tau = 1 + y, y in [-y0, y0]
    U0_c = W(0, 0)
    for (i, j, k), cw in U_dict.items():
        if i == 0:
            U0_c = wadd(U0_c, wscale_q(cw, (y0_q ** j) * (delta0_q ** k)))
    D0_y = tab["D_u"][0]
    l0 = _ilcm(U0_c[0].denominator, U0_c[1].denominator)
    u0a, u0b = int(U0_c[0] * l0), int(U0_c[1] * l0)
    P0_1, P0_2 = slice_L(P1, P2, pL, pU, pD, 0)
    F0_1, F0_2, _, f0U, f0D, _ = sub_scaled(P0_1, P0_2, 0, pU, pD, Pden, [c * u0a for c in D0_y], [c * u0b for c in D0_y], 0, len(D0_y) - 1, 0, l0, 2, Fraction(1))
    require(F0_1[0] == 0 and F0_2[0] == 0 and F0_1[f0D + 1] == 0 and F0_2[f0D + 1] == 0, "Free cert F0 double zero failed")
    ok, st = certify_poly([F0_1[j * (f0D + 1)] for j in range(2, f0U + 1)], [F0_2[j * (f0D + 1)] for j in range(2, f0U + 1)], (f0U - 1,), (("aff", -y0_q, y0_q),), False)
    require(ok, f"Free cert B0 failed: {st}")
    tot_leaves += st["leaves"]
    ok, st = certify_poly([F0_1[j * (f0D + 1) + k] for j in range(f0U + 1) for k in range(1, f0D + 1)],
                          [F0_2[j * (f0D + 1) + k] for j in range(f0U + 1) for k in range(1, f0D + 1)],
                          (f0U + 1, f0D), (("aff", -y0_q, y0_q), ("aff", Fraction(0), delta0_q)), False)
    require(ok, f"Free cert A0 failed: {st}")
    tot_leaves += st["leaves"]

    # 5. Scalar continuum L = 0, u >= 2 (tau >= 3)
    U0_1, U0_2 = slice_L(U1, U2, uL, uU, uD, 0)
    Fc0_1, Fc0_2, _, fc0U, fc0D, _ = sub_scaled(P0_1, P0_2, 0, pU, pD, Pden, U0_1, U0_2, 0, uU, uD, Uden, 0, Fraction(1, 2))
    ok, st = certify_poly(Fc0_1, Fc0_2, (fc0U + 1, fc0D + 1), (("tail", Fraction(2)), ("aff", Fraction(0), delta0_q)), False)
    require(ok, f"Free cert sc3 failed: {st}")
    tot_leaves += st["leaves"]

    # 6. Spin 2 continuum L = 2, u >= 5/2 (Delta >= 11/2)
    P2_1, P2_2 = slice_L(P1, P2, pL, pU, pD, 2)
    U2_1, U2_2 = slice_L(U1, U2, uL, uU, uD, 2)
    Fc2_1, Fc2_2, _, fc2U, fc2D, _ = sub_scaled(P2_1, P2_2, 0, pU, pD, Pden, U2_1, U2_2, 0, uU, uD, Uden, 0, Fraction(1, 2))
    ok, st = certify_poly(Fc2_1, Fc2_2, (fc2U + 1, fc2D + 1), (("tail", Fraction(5, 2)), ("aff", Fraction(0), delta0_q)), False)
    require(ok, f"Free cert L2 failed: {st}")
    tot_leaves += st["leaves"]

    # 7. Higher spins L = 4..L_cut-2 and real tail L >= L_cut
    for Lv in range(4, L_cut, 2):
        PL1, PL2 = slice_L(P1, P2, pL, pU, pD, Lv)
        PL1m, PL2m, pUm = mul_u_plus_1(PL1, PL2, 0, pU, pD)
        UL1, UL2 = slice_L(U1, U2, uL, uU, uD, Lv)
        FL1, FL2, _, fLU, fLD, _ = sub_scaled(PL1m, PL2m, 0, pUm, pD, Pden, UL1, UL2, 0, uU, uD, Uden, 1, Fraction(1, 2))
        require(FL1[0] == 0 and FL2[0] == 0, f"Free cert F_ext(0,0,{Lv}) != 0")
        BL1, BL2 = FL1[(fLD + 1):], FL2[(fLD + 1):]
        ok1, st1 = certify_poly(BL1, BL2, (fLU, fLD + 1), (("aff", Fraction(0), Fraction(1)), ("aff", Fraction(0), delta0_q)), False)
        ok2, st2 = certify_poly(BL1, BL2, (fLU, fLD + 1), (("tail", Fraction(1)), ("aff", Fraction(0), delta0_q)), False)
        require(ok1 and ok2, f"Free cert B_L{Lv} failed")
        tot_leaves += st1["leaves"] + st2["leaves"]

    P1m, P2m, pUm = mul_u_plus_1(P1, P2, pL, pU, pD)
    F1, F2, fL, fU, fD, _ = sub_scaled(P1m, P2m, pL, pUm, pD, Pden, U1, U2, uL, uU, uD, Uden, 1, Fraction(1, 2))
    nU = fU + 1
    nD = fD + 1
    for i in range(fL + 1):
        require(F1[i * nU * nD] == 0 and F2[i * nU * nD] == 0, f"Free cert F_ext tail nonzero at L^{i}")
    B1 = [0] * ((fL + 1) * fU * nD)
    B2 = [0] * ((fL + 1) * fU * nD)
    for i in range(fL + 1):
        for j in range(1, nU):
            sb = (i * nU + j) * nD
            db = (i * fU + (j - 1)) * nD
            B1[db:db + nD] = F1[sb:sb + nD]
            B2[db:db + nD] = F2[sb:sb + nD]
    ok_a, st_a = certify_poly(B1, B2, (fL + 1, fU, nD), (("tail", Fraction(L_cut)), ("aff", Fraction(0), Fraction(1)), ("aff", Fraction(0), delta0_q)), False)
    require(ok_a, f"Free cert TailA failed: {st_a}")
    ok_b, st_b = certify_quadrant_diagsplit(B1, B2, fL, fU - 1, fD, Fraction(L_cut), Fraction(1), ("aff", Fraction(0), delta0_q))
    require(ok_b, f"Free cert TailB failed: {st_b}")
    tot_leaves += st_a["leaves"] + st_b["leaves"]
    return tot_leaves


# ---------------------------------------------------------------------------
# Stage 3: Exact regular tile certifier
# ---------------------------------------------------------------------------

def build_radial_elem_zz(LAM: int):
    """Exact Q(sqrt(2))[E, J] table of d_z^a d_zb^b [(r/r0)^E * P_j(eta)]|_{z=zb=1/2},
    where rho(z) = z / (1 + sqrt(1 - z))^2, r = sqrt(rho(z) rho(zb)), eta = (rho(z)+rho(zb))/(2r).
    """
    r0 = W(3, -2)
    r0inv = W(3, 2)

    def sm(A, B):
        C = [W(0, 0)] * (LAM + 1)
        for i in range(LAM + 1):
            if A[i] != (0, 0):
                for j in range(LAM + 1 - i):
                    if B[j] != (0, 0):
                        C[i + j] = wadd(C[i + j], wmul(A[i], B[j]))
        return C

    def si(A):
        C = [W(0, 0)] * (LAM + 1)
        C[0] = wdiv(W(1, 0), A[0])
        for k in range(1, LAM + 1):
            s = W(0, 0)
            for j in range(1, k + 1):
                if A[j] != (0, 0) and C[k - j] != (0, 0):
                    s = wadd(s, wmul(A[j], C[k - j]))
            C[k] = wdiv((-s[0], -s[1]), A[0])
        return C

    def spow(A, alpha: Fraction):
        C = [W(0, 0)] * (LAM + 1)
        C[0] = W(1, 0)
        for k in range(1, LAM + 1):
            s = W(0, 0)
            for j in range(1, k + 1):
                if A[j] != (0, 0) and C[k - j] != (0, 0):
                    s = wadd(s, wscale_q(wmul(A[j], C[k - j]), alpha * j - (k - j)))
            C[k] = wscale_q(s, Fraction(1, k))
        return C

    sq = [W(0, 0)] * (LAM + 1)
    bv = Fraction(1)
    for k in range(LAM + 1):
        sq[k] = W(bv, 0)
        bv = bv * (Fraction(1, 2) - k) * Fraction(-2, k + 1)
    u = [wmul(W(0, Fraction(1, 2)), sq[k]) for k in range(LAM + 1)]
    u[0] = wadd(u[0], W(1, 0))
    zc = [W(0, 0)] * (LAM + 1)
    zc[0] = W(Fraction(1, 2), 0)
    zc[1] = W(1, 0)
    R = [wmul(c, r0inv) for c in sm(zc, si(sm(u, u)))]
    require(R[0] == W(1, 0), "R(0) != 1")
    Rhp = spow(R, Fraction(1, 2))
    Rhm = spow(R, Fraction(-1, 2))
    # Verify Rhp^2 == R and Rhp * Rhm == 1 mod p^{LAM+1}
    rh2 = sm(Rhp, Rhp)
    rhm_chk = sm(Rhp, Rhm)
    for k in range(LAM + 1):
        require(rh2[k] == R[k], "R^{1/2} square mismatch")
        require(rhm_chk[k] == (W(1, 0) if k == 0 else W(0, 0)), "R^{1/2}*R^{-1/2} != 1")
    s_pq = {}
    for i in range(LAM + 1):
        for j in range(LAM + 1 - i):
            v = wadd(wmul(Rhp[i], Rhm[j]), wmul(Rhm[i], Rhp[j]))
            if i == 0 and j == 0:
                v = wsub(v, W(2, 0))
            v = wscale_q(v, Fraction(1, 2))
            if v != (0, 0):
                require(i + j >= 2, "eta - 1 failed to vanish to order 2")
                s_pq[(i, j)] = v
    Kmax = LAM // 2
    s_pows = [{(0, 0): W(1, 0)}]
    for _ in range(Kmax):
        prev = s_pows[-1]
        cur = {}
        for (i1, j1), v1 in prev.items():
            for (i2, j2), v2 in s_pq.items():
                if i1 + j1 + i2 + j2 <= LAM:
                    key = (i1 + i2, j1 + j2)
                    cur[key] = wadd(cur.get(key, W(0, 0)), wmul(v1, v2))
        s_pows.append({k_: v_ for k_, v_ in cur.items() if v_ != (0, 0)})
    Rp = [wscale_q(R[k + 1], Fraction(k + 1)) for k in range(LAM)] + [W(0, 0)]
    Lp = sm(Rp, si(R))
    L_ser = [W(0, 0)] + [wscale_q(Lp[k - 1], Fraction(1, k)) for k in range(1, LAM + 1)]
    L_pow = [W(0, 0)] * (LAM + 1)
    L_pow[0] = W(1, 0)
    E_ser = []
    for t in range(LAM + 1):
        sc = Fraction(1, (1 << t) * _ifact(t))
        E_ser.append([wscale_q(c, sc) for c in L_pow])
        if t < LAM:
            L_pow = sm(L_pow, L_ser)
    RE_pq = {}
    for i in range(LAM + 1):
        for j in range(LAM + 1 - i):
            polyE = [W(0, 0)] * (i + j + 1)
            for t1 in range(i + 1):
                c1 = E_ser[t1][i]
                if c1 == (0, 0):
                    continue
                for t2 in range(j + 1):
                    c2 = E_ser[t2][j]
                    if c2 != (0, 0):
                        polyE[t1 + t2] = wadd(polyE[t1 + t2], wmul(c1, c2))
            if any(x != (0, 0) for x in polyE):
                RE_pq[(i, j)] = polyE

    def polyJ_k(k: int):
        p = [1]
        for m in range(k):
            p = poly1_mul(p, [-m * (m + 1), 1])
        den = (1 << k) * (_ifact(k) ** 2)
        return [Fraction(v, den) for v in p]

    zz_ej = {}
    for a in range(LAM + 1):
        lim_b = a + 1 if (a + 1) <= (LAM + 1 - a) else (LAM + 1 - a)
        for b in range(lim_b):
            fac = Fraction(_ifact(a) * _ifact(b))
            grid = [[W(0, 0)] * (Kmax + 1) for _ in range(a + b + 1)]
            for k in range((a + b) // 2 + 1):
                pj = polyJ_k(k)
                for (is_, js_), sv in s_pows[k].items():
                    ir, jr = a - is_, b - js_
                    if ir < 0 or jr < 0:
                        continue
                    pe = RE_pq.get((ir, jr))
                    if pe is None:
                        continue
                    for t, ev in enumerate(pe):
                        if ev == (0, 0):
                            continue
                        prod = wmul(ev, sv)
                        for rj, jc in enumerate(pj):
                            if jc:
                                grid[t][rj] = wadd(grid[t][rj], wscale_q(prod, jc * fac))
            den = 1
            for row in grid:
                for wa, wb in row:
                    den = _ilcm(den, _ilcm(wa.denominator, wb.denominator))
            A = [[int(wa * den) for wa, _ in row] for row in grid]
            B = [[int(wb * den) for _, wb in row] for row in grid]
            zz_ej[(a, b)] = wp_reduce((poly2_trim(A), poly2_trim(B), den))
    return zz_ej


def certify_regular_tile(tab, alpha_int, sig_lo: Fraction, sig_hi: Fraction, eps_lo: Fraction, eps_hi: Fraction,
                         L_cut: int = 14, X0: int = 0, dT_gap: Fraction = Fraction(11, 2)):
    LAM = tab["LAM"]
    nC = len(tab["oddP"])
    require(len(alpha_int) == nC, f"alpha length mismatch: {len(alpha_int)} vs {nC}")
    require(sig_lo >= Fraction(1, 2) and sig_hi > sig_lo, "Invalid sig interval")
    require(eps_lo >= Fraction(1, 2) and eps_hi > eps_lo and eps_hi <= Fraction(3), "Invalid eps interval")
    require(isinstance(L_cut, int) and not isinstance(L_cut, bool) and L_cut >= 4 and L_cut % 2 == 0,
            f"Invalid L_cut={L_cut!r}")
    require(isinstance(X0, int) and not isinstance(X0, bool) and X0 >= 0, f"Invalid X0={X0!r}")
    s_spec = ("aff", sig_lo, sig_hi)

    id_p = [0] * (LAM + 1)
    for mi, ai in enumerate(alpha_int):
        if ai:
            for k, c in enumerate(tab["idS_poly"][mi]):
                id_p[k] += ai * c
    while len(id_p) > 1 and id_p[-1] == 0:
        id_p.pop()
    ok, st = certify_poly(id_p, [0] * len(id_p), (len(id_p),), (s_spec,), True)
    if not ok:
        return False, "Id", 0
    tot_leaves = st["leaves"]

    alpha_zz = {}
    dS = 0
    for mi, ai in enumerate(alpha_int):
        if ai == 0:
            continue
        for ab, pc in tab["ccS_map"][mi].items():
            cur = alpha_zz.get(ab)
            if cur is None:
                alpha_zz[ab] = [ai * c for c in pc]
            else:
                if len(pc) > len(cur):
                    cur += [0] * (len(pc) - len(cur))
                for k, c in enumerate(pc):
                    cur[k] += ai * c
    for ab in list(alpha_zz):
        p = alpha_zz[ab]
        while len(p) > 1 and p[-1] == 0:
            p.pop()
        if len(p) == 1 and p[0] == 0:
            del alpha_zz[ab]
        else:
            dS = max(dS, len(p) - 1)
    nS = dS + 1

    U_unif_raw = {}
    U_const_0_val = W(0, 0)
    is_strip = eps_lo < Fraction(1)
    eps_strip_hi = eps_hi if eps_hi < Fraction(1) else Fraction(1)
    sig_hi_p = [sig_hi ** k for k in range(nS)]
    for a in range(LAM + 1):
        zm = tab["zz_omega"][a]
        Lden = 1
        terms = []
        for ab, pS in alpha_zz.items():
            require(ab in zm, f"Missing derivative {ab} in zz_omega[{a}]")
            A, B, den = zm[ab]
            Lden = _ilcm(Lden, den)
            terms.append((A, B, pS, den))
        acc = {}
        for A, B, pS, den in terms:
            sc = Lden // den
            for i in range(max(len(A), len(B))):
                rA = A[i] if i < len(A) else []
                rB = B[i] if i < len(B) else []
                for j in range(max(len(rA), len(rB))):
                    va = (rA[j] if j < len(rA) else 0) * sc
                    vb = (rB[j] if j < len(rB) else 0) * sc
                    if va == 0 and vb == 0:
                        continue
                    for k, ck in enumerate(pS):
                        if ck:
                            key = (i, j, k)
                            prev = acc.get(key)
                            if prev is None:
                                acc[key] = [va * ck, vb * ck]
                            else:
                                prev[0] += va * ck
                                prev[1] += vb * ck
        su = tab["S_unif"][a]
        sc_w = tab["S_const"][a]
        for (i, j, k), (va, vb) in acc.items():
            if va == 0 and vb == 0:
                continue
            if z2_sign(va, vb) < 0:
                va, vb = -va, -vb
            cw = (Fraction(va, Lden) * sig_hi_p[k], Fraction(vb, Lden) * sig_hi_p[k])
            U_unif_raw[(i, j)] = wadd(U_unif_raw.get((i, j), W(0, 0)), wmul(su, cw))
            if is_strip and i == 0:
                U_const_0_val = wadd(U_const_0_val, wmul(sc_w, wscale_q(cw, eps_strip_hi ** j)))

    uL = max(k[0] for k in U_unif_raw)
    uT = max(k[1] for k in U_unif_raw)
    Uden = 1
    for v in U_unif_raw.values():
        Uden = _ilcm(Uden, _ilcm(v[0].denominator, v[1].denominator))
    Up1 = [[0] * (uT + 1) for _ in range(uL + 1)]
    Up2 = [[0] * (uT + 1) for _ in range(uL + 1)]
    for (i, j), (wa, wb) in U_unif_raw.items():
        Up1[i][j] = int(wa * Uden)
        Up2[i][j] = int(wb * Uden)

    def get_zz_slice(Lv: int):
        sc = tab["slice_cache"].get(Lv)
        if sc is not None:
            return sc
        res = {ab: (eval_poly2_at_L(A, Lv), eval_poly2_at_L(B, Lv), den) for ab, (A, B, den) in tab["zz_clr"].items()}
        tab["slice_cache"][Lv] = res
        return res

    def contract_slice_L(Lv: int):
        zs = get_zz_slice(Lv)
        Lden = 1
        dT = 0
        terms = []
        for ab, pS in alpha_zz.items():
            require(ab in zs, f"Missing derivative {ab} in zz_clr slice L={Lv}")
            pA, pB, den = zs[ab]
            Lden = _ilcm(Lden, den)
            dT = max(dT, len(pA) - 1, len(pB) - 1)
            terms.append((pA, pB, pS, den))
        P1 = [0] * ((dT + 1) * nS)
        P2 = [0] * ((dT + 1) * nS)
        for pA, pB, pS, den in terms:
            sc = Lden // den
            for j in range(max(len(pA), len(pB))):
                va = (pA[j] if j < len(pA) else 0) * sc
                vb = (pB[j] if j < len(pB) else 0) * sc
                if va == 0 and vb == 0:
                    continue
                base = j * nS
                for k, ck in enumerate(pS):
                    if ck:
                        P1[base + k] += va * ck
                        P2[base + k] += vb * ck
        return P1, P2, dT, Lden

    def D_full_at_L(Lv: int):
        dc = tab.setdefault("D_L_cache", {})
        if Lv in dc:
            return dc[Lv]
        p = [1]
        for sc, lf in tab["D_facs"]:
            c0 = sc * (lf[0][0] + lf[1][0] * Lv)
            c1 = sc * lf[0][1]
            np_ = [0] * (len(p) + 1)
            for j, v in enumerate(p):
                if v:
                    np_[j] += v * c0
                    np_[j + 1] += v * c1
            p = np_
        dc[Lv] = p
        return p

    def sub_u(P1, P2, dT, Pden, u1, u2, uden):
        rT = max(dT, len(u1) - 1, len(u2) - 1)
        Rden = _ilcm(Pden, uden)
        sP = Rden // Pden
        sU = Rden // uden
        R1 = [0] * ((rT + 1) * nS)
        R2 = [0] * ((rT + 1) * nS)
        for j in range(dT + 1):
            for k in range(nS):
                R1[j * nS + k] = P1[j * nS + k] * sP
                R2[j * nS + k] = P2[j * nS + k] * sP
        for j, v in enumerate(u1):
            R1[j * nS] -= v * sU
        for j, v in enumerate(u2):
            R2[j * nS] -= v * sU
        return R1, R2, rT

    # Scalar L = 0
    use_radial = X0 > 0
    if use_radial:
        require(X0 % 2 == 0 and X0 >= 6, f"Invalid X0={X0}")
        if "zz_ej" not in tab:
            tab["zz_ej"] = build_radial_elem_zz(LAM)
        Kmax = LAM // 2
        Lden_ej = 1
        terms_ej = []
        for ab, pS in alpha_zz.items():
            require(ab in tab["zz_ej"], f"Missing derivative {ab} in zz_ej")
            A, B, den = tab["zz_ej"][ab]
            Lden_ej = _ilcm(Lden_ej, den)
            terms_ej.append((A, B, pS, den))
        nU = Kmax + 1
        nW = LAM + 1
        Q1 = [0] * (nW * nU * nS)
        Q2 = [0] * (nW * nU * nS)
        X0_p = [X0 ** p for p in range(LAM + 1)]
        for A, B, pS, den in terms_ej:
            sc = Lden_ej // den
            for t in range(max(len(A), len(B))):
                rA = A[t] if t < len(A) else []
                rB = B[t] if t < len(B) else []
                for rj in range(max(len(rA), len(rB))):
                    va = (rA[rj] if rj < len(rA) else 0) * sc
                    vb = (rB[rj] if rj < len(rB) else 0) * sc
                    if va == 0 and vb == 0:
                        continue
                    require(t + 2 * rj <= LAM, "Radial (E, J) degree overflow")
                    w_base = LAM - t - 2 * rj
                    for m in range(rj + 1):
                        wt = X0_p[t + 2 * rj - m] * _icomb(rj, m) * ((-1) ** m)
                        c1 = va * wt
                        c2 = vb * wt
                        base = ((w_base + m) * nU + rj) * nS
                        for k, ck in enumerate(pS):
                            if ck:
                                Q1[base + k] += c1 * ck
                                Q2[base + k] += c2 * ck
        ok_ej, st_ej = certify_poly(Q1, Q2, (nW, nU, nS), (("aff", Fraction(0), Fraction(1)), ("aff", Fraction(0), Fraction(1)), s_spec), False)
        if not ok_ej:
            return False, "EJ", 0
        tot_leaves += st_ej["leaves"]

    P0_1, P0_2, dT0, Pden0 = contract_slice_L(0)
    DL0 = D_full_at_L(0)
    F0_1, F0_2, rT0 = sub_u(P0_1, P0_2, dT0, Pden0, poly1_mul(eval_poly2_at_L(Up1, 0), DL0), poly1_mul(eval_poly2_at_L(Up2, 0), DL0), Uden)
    if is_strip:
        lc = _ilcm(U_const_0_val[0].denominator, U_const_0_val[1].denominator)
        ua, ub = int(U_const_0_val[0] * lc), int(U_const_0_val[1] * lc)
        Dr = tab["D_strip_rest_0"]
        Fs1, Fs2, rTs = sub_u(P0_1, P0_2, dT0, Pden0, [c * ua for c in Dr], [c * ub for c in Dr], lc)
        ok, st = certify_poly(Fs1, Fs2, (rTs + 1, nS), (("aff", eps_lo, eps_strip_hi), s_spec), False)
        if not ok:
            return False, "sc_strip", 0
        tot_leaves += st["leaves"]
    if eps_hi == Fraction(3):
        lo_m = eps_lo if eps_lo > Fraction(1) else Fraction(1)
        sp0 = ("aff", lo_m, Fraction(X0)) if use_radial else ("tail", lo_m)
        ok, st = certify_poly(F0_1, F0_2, (rT0 + 1, nS), (sp0, s_spec), False)
        if not ok:
            return False, "sc_gap", 0
        tot_leaves += st["leaves"]
    else:
        if eps_hi > Fraction(1):
            lo_w = eps_lo if eps_lo > Fraction(1) else Fraction(1)
            ok, st = certify_poly(F0_1, F0_2, (rT0 + 1, nS), (("aff", lo_w, eps_hi), s_spec), False)
            if not ok:
                return False, "sc_win", 0
            tot_leaves += st["leaves"]
        sp0 = ("aff", Fraction(3), Fraction(X0)) if use_radial else ("tail", Fraction(3))
        ok, st = certify_poly(F0_1, F0_2, (rT0 + 1, nS), (sp0, s_spec), False)
        if not ok:
            return False, "sc3", 0
        tot_leaves += st["leaves"]

    # Spin 2: T at tau = 1 and continuum tau >= dT_gap - 2
    P2_1, P2_2, dT2, Pden2 = contract_slice_L(2)
    DL2 = D_full_at_L(2)
    F2_1, F2_2, rT2 = sub_u(P2_1, P2_2, dT2, Pden2, poly1_mul(eval_poly2_at_L(Up1, 2), DL2), poly1_mul(eval_poly2_at_L(Up2, 2), DL2), Uden)
    T1 = [sum(F2_1[j * nS + k] for j in range(rT2 + 1)) for k in range(nS)]
    T2 = [sum(F2_2[j * nS + k] for j in range(rT2 + 1)) for k in range(nS)]
    ok, st = certify_poly(T1, T2, (nS,), (s_spec,), False)
    if not ok:
        return False, "T", 0
    tot_leaves += st["leaves"]
    sp2 = ("aff", dT_gap - 2, Fraction(X0 - 2)) if use_radial else ("tail", dT_gap - 2)
    ok, st = certify_poly(F2_1, F2_2, (rT2 + 1, nS), (sp2, s_spec), False)
    if not ok:
        return False, "L2", 0
    tot_leaves += st["leaves"]

    # Spins L = 4..lim-2
    spin_lim = X0 if use_radial else L_cut
    for Lv in range(4, spin_lim, 2):
        PL1, PL2, dTL, PdenL = contract_slice_L(Lv)
        DLL = D_full_at_L(Lv)
        FL1, FL2, rTL = sub_u(PL1, PL2, dTL, PdenL, poly1_mul(eval_poly2_at_L(Up1, Lv), DLL), poly1_mul(eval_poly2_at_L(Up2, Lv), DLL), Uden)
        spL = ("aff", Fraction(1), Fraction(X0 - Lv)) if use_radial else ("tail", Fraction(1))
        ok, st = certify_poly(FL1, FL2, (rTL + 1, nS), (spL, s_spec), False)
        if not ok:
            return False, f"L{Lv}", 0
        tot_leaves += st["leaves"]

    if use_radial:
        return True, "OK", tot_leaves

    # Real-spin tail L >= L_cut, tau >= 1
    Lden = 1
    dL = 0
    dT = 0
    terms = []
    for ab, pS in alpha_zz.items():
        require(ab in tab["zz_clr"], f"Missing derivative {ab} in zz_clr")
        A, B, den = tab["zz_clr"][ab]
        Lden = _ilcm(Lden, den)
        dL = max(dL, len(A) - 1, len(B) - 1)
        dT = max(dT, len(A[0]) - 1, len(B[0]) - 1)
        terms.append((A, B, pS, den))
    Uf1, Uf2 = Up1, Up2
    for sc, lf in tab["D_facs"]:
        lfm = [[sc * x for x in row] for row in lf]
        Uf1 = poly2_mul(Uf1, lfm)
        Uf2 = poly2_mul(Uf2, lfm)
    rL = max(dL, len(Uf1) - 1, len(Uf2) - 1)
    rT = max(dT, len(Uf1[0]) - 1, len(Uf2[0]) - 1)
    Rden = _ilcm(Lden, Uden)
    sP_base = Rden // Lden
    sU = Rden // Uden
    nT = rT + 1
    F1 = [0] * ((rL + 1) * nT * nS)
    F2 = [0] * ((rL + 1) * nT * nS)
    for A, B, pS, den in terms:
        sc = sP_base * (Lden // den)
        for i in range(max(len(A), len(B))):
            rA = A[i] if i < len(A) else []
            rB = B[i] if i < len(B) else []
            for j in range(max(len(rA), len(rB))):
                va = (rA[j] if j < len(rA) else 0) * sc
                vb = (rB[j] if j < len(rB) else 0) * sc
                if va == 0 and vb == 0:
                    continue
                base = (i * nT + j) * nS
                for k, ck in enumerate(pS):
                    if ck:
                        F1[base + k] += va * ck
                        F2[base + k] += vb * ck
    for i, row in enumerate(Uf1):
        for j, v1 in enumerate(row):
            if v1:
                F1[(i * nT + j) * nS] -= v1 * sU
    for i, row in enumerate(Uf2):
        for j, v2 in enumerate(row):
            if v2:
                F2[(i * nT + j) * nS] -= v2 * sU
    ok, st = certify_quadrant_diagsplit(F1, F2, rL, rT, dS, Fraction(L_cut), Fraction(1), s_spec)
    if not ok:
        return False, "Tail", 0
    tot_leaves += st["leaves"]
    return True, "OK", tot_leaves


# ---------------------------------------------------------------------------
# Stage 4: Exact stratified 2D rational coverage and critical exponents
# ---------------------------------------------------------------------------

def _p2q(pair) -> Fraction:
    require(isinstance(pair, list) and len(pair) == 2
            and isinstance(pair[0], int) and not isinstance(pair[0], bool)
            and isinstance(pair[1], int) and not isinstance(pair[1], bool)
            and pair[1] > 0,
            f"Invalid rational encoding: {pair!r}")
    return Fraction(pair[0], pair[1])


def stage4_coverage(data, verified_boxes):
    t0 = time.monotonic_ns()
    sig_min = _p2q(data["sig_min"])
    dT_gap = _p2q(data["dT_gap"])
    sig_max = _p2q(data["sig_max"])
    in_sl = _p2q(data["inner_box"]["sig_lo"])
    in_sh = _p2q(data["inner_box"]["sig_hi"])
    in_el = _p2q(data["inner_box"]["eps_lo"])
    in_eh = _p2q(data["inner_box"]["eps_hi"])
    require(sig_min == Fraction(1, 2), f"Unexpected sig_min={sig_min}")
    require(dT_gap == Fraction(11, 2), f"Unexpected dT_gap={dT_gap}")
    require(sig_max == Fraction(5, 4), f"Unexpected sig_max={sig_max}")
    require((in_sl, in_sh, in_el, in_eh) == (Fraction(513, 1000), Fraction(521, 1000), Fraction(133, 100), Fraction(29, 20)),
            f"Unexpected inner_box: ({in_sl}, {in_sh}) x ({in_el}, {in_eh})")
    require(sig_min < in_sl and in_sl < in_sh and in_sh < sig_max, "Invalid inner sig box")
    require(Fraction(1, 2) < in_el and in_el < in_eh and in_eh < Fraction(3), "Invalid inner eps box")

    # Known 3D Ising numerical point must remain strictly inside R_inner (sanity check)
    ising_s = Fraction(5181488023, 10000000000)
    ising_e = Fraction(1412625255, 1000000000)
    require(in_sl < ising_s and ising_s < in_sh and in_el < ising_e and ising_e < in_eh, "Ising point outside R_inner")

    xs = {sig_min, sig_max, in_sl, in_sh}
    ys = {Fraction(1, 2), Fraction(1), Fraction(3), in_el, in_eh}
    for (sl, sh, el, eh, open_left) in verified_boxes:
        xs.add(sl); xs.add(sh); ys.add(el); ys.add(eh)
    xs = sorted(xs)
    ys = sorted(ys)

    def in_inner(x: Fraction, y: Fraction) -> bool:
        return x > in_sl and x < in_sh and y > in_el and y < in_eh

    def covered(x: Fraction, y: Fraction) -> bool:
        for (sl, sh, el, eh, open_left) in verified_boxes:
            if open_left:
                if x <= sl or x > sh:
                    continue
            else:
                if x < sl or x > sh:
                    continue
            if el == Fraction(1, 2):
                if y <= el or y > eh:
                    continue
            else:
                if y < el or y > eh:
                    continue
            return True
        return False

    # Confirm free-scalar point (1/2, 1) and Ising point are NOT claimed covered by any tile
    require(not covered(Fraction(1, 2), Fraction(1)), "Free-scalar point (1/2, 1) falsely covered")
    require(not covered(ising_s, ising_e), "Ising point falsely covered")

    # Build exact representative points for EVERY cell interior, open edge, and vertex
    # of (1/2, sig_max] x (1/2, 3] \ R_inner.
    x_reps = []
    for i in range(len(xs)):
        if xs[i] > sig_min and xs[i] <= sig_max:
            x_reps.append(xs[i])
        if i + 1 < len(xs):
            xm = (xs[i] + xs[i + 1]) * Fraction(1, 2)
            if xm > sig_min and xm < sig_max:
                x_reps.append(xm)
    y_reps = []
    for j in range(len(ys)):
        if ys[j] > Fraction(1, 2) and ys[j] <= Fraction(3):
            y_reps.append(ys[j])
        if j + 1 < len(ys):
            ym = (ys[j] + ys[j + 1]) * Fraction(1, 2)
            if ym > Fraction(1, 2) and ym < Fraction(3):
                y_reps.append(ym)

    checked_strata = 0
    for xr in x_reps:
        for yr in y_reps:
            if in_inner(xr, yr):
                require(not covered(xr, yr), f"Inner stratum ({xr}, {yr}) falsely covered")
                continue
            require(covered(xr, yr), f"Uncovered stratum ({xr}, {yr}) in (1/2, {sig_max}] x (1/2, 3] \\ R_inner")
            checked_strata += 1

    # Also confirm end-to-end gap-tile (eh == 3) chaining across ALL of [1/2, sig_max] (closed)
    gap_intervals = [(sl, sh) for (sl, sh, el, eh, open_left) in verified_boxes if eh == Fraction(3) and not open_left]
    for i in range(len(xs)):
        if xs[i] >= sig_min and xs[i] <= sig_max:
            require(any(a <= xs[i] and xs[i] <= b for a, b in gap_intervals), f"Gap-tile vertex missing at {xs[i]}")
        if i + 1 < len(xs):
            xm = (xs[i] + xs[i + 1]) * Fraction(1, 2)
            if xm > sig_min and xm < sig_max:
                require(any(a <= xm and xm <= b for a, b in gap_intervals), f"Gap-tile interval missing at {xm}")

    # Exact critical exponents
    eta_lo = 2 * in_sl - 1
    eta_hi = 2 * in_sh - 1
    nu_lo = Fraction(1) / (Fraction(3) - in_el)
    nu_hi = Fraction(1) / (Fraction(3) - in_eh)
    print(f"[Stage 4] PASS stratified coverage ({checked_strata} strata on {len(xs)}x{len(ys)} grid) + closed [1/2, {sig_max}] gap-tile chain ({_fmt_ms(t0)})", flush=True)
    print(f"          R_inner = ({in_sl}, {in_sh}) x ({in_el}, {in_eh})", flush=True)
    print(f"          eta in ({eta_lo}, {eta_hi}), nu in ({nu_lo}, {nu_hi})", flush=True)


def main() -> int:
    t_all = time.monotonic_ns()
    cert_path = Path(__file__).resolve().with_name("certificates.json")
    data = json.loads(cert_path.read_text(encoding="utf-8"),
                      parse_float=_forbid_float, parse_constant=_forbid_const,
                      object_pairs_hook=_no_dup_keys)
    free_c = data["free_tile"]
    reg_tiles = data["regular_tiles"]
    require(isinstance(reg_tiles, list) and len(reg_tiles) > 0, "No regular tiles in certificate")
    for rec in [free_c] + reg_tiles:
        require(isinstance(rec["LAM"], int) and not isinstance(rec["LAM"], bool), f"Invalid LAM={rec['LAM']!r}")
        require(isinstance(rec["KAP"], int) and not isinstance(rec["KAP"], bool), f"Invalid KAP={rec['KAP']!r}")
    lam_max = max([free_c["LAM"]] + [t["LAM"] for t in reg_tiles])

    print(f"Loaded {cert_path.name}: 1 affine free-scalar tile + {len(reg_tiles)} regular tiles (max Lambda={lam_max})", flush=True)
    stage0_first_principles(lam_max)

    # Stage 1: Negative-control fail-closed Bernstein checks
    t1 = time.monotonic_ns()
    ok_neg, st_neg = certify_poly([-1, 0, 1], [0, 0, 0], (3,), (("aff", Fraction(-1), Fraction(1)),), False)
    require((not ok_neg) and st_neg.get("reason") == "corner_counterexample", "Negative control x^2 - 1 failed to reject")
    ok_str, _ = certify_poly([0, 1], [0, 0], (2,), (("aff", Fraction(0), Fraction(1)),), True)
    require(not ok_str, "Strict-positivity negative control failed to reject")
    print(f"[Stage 1] PASS Bernstein negative controls ({_fmt_ms(t1)})", flush=True)

    # Group regular tiles by (LAM, KAP)
    groups = {}
    for idx, t in enumerate(reg_tiles):
        groups.setdefault((t["LAM"], t["KAP"]), []).append((idx, t))

    tables = {}
    free_key = (free_c["LAM"], free_c["KAP"])
    tf = time.monotonic_ns()
    tab_free = build_tables(free_c["KAP"], free_c["LAM"], need_tw1=True)
    tables[free_key] = tab_free
    d0_q = _p2q(free_c["delta0"])
    y0_q = _p2q(free_c["y0"])
    free_leaves = certify_free_tile(tab_free, free_c["c_int"], free_c["a1_int"], d0_q, y0_q, L_cut=free_c.get("L_cut", 14))
    print(f"[Stage 2] PASS affine free-scalar endpoint (1/2, {Fraction(1, 2) + d0_q}] x [{1 - y0_q}, {1 + y0_q}] (Lambda={free_c['LAM']}, kappa={free_c['KAP']}, leaves={free_leaves}, {_fmt_ms(tf)})", flush=True)

    # Negative control: sign-flipped first regular tile must fail on Id
    t0_rec = reg_tiles[0]
    require(isinstance(t0_rec["alpha"], list) and all(isinstance(v, int) and not isinstance(v, bool) for v in t0_rec["alpha"]),
            "Non-integer coeff in first regular tile")
    k0 = (t0_rec["LAM"], t0_rec["KAP"])
    if k0 not in tables:
        tables[k0] = build_tables(k0[1], k0[0], need_tw1=False)
    ok_flip, sec_flip, _ = certify_regular_tile(tables[k0], [-v for v in t0_rec["alpha"]],
                                                _p2q(t0_rec["sl"]), _p2q(t0_rec["sh"]),
                                                _p2q(t0_rec["el"]), _p2q(t0_rec["eh"]),
                                                L_cut=t0_rec.get("L_cut", 14), X0=t0_rec.get("X0", 0))
    require((not ok_flip) and sec_flip == "Id", f"Sign-flipped functional negative control failed: {sec_flip}")

    verified_boxes = [(Fraction(1, 2), Fraction(1, 2) + d0_q, Fraction(1) - y0_q, Fraction(1) + y0_q, True)]
    total_leaves = free_leaves
    for (LAM, KAP) in sorted(groups):
        tg = time.monotonic_ns()
        if (LAM, KAP) not in tables:
            tables[(LAM, KAP)] = build_tables(KAP, LAM, need_tw1=False)
        tab = tables[(LAM, KAP)]
        grp = groups[(LAM, KAP)]
        grp_leaves = 0
        max_bits = 0
        for (idx, t) in grp:
            sl, sh, el, eh = _p2q(t["sl"]), _p2q(t["sh"]), _p2q(t["el"]), _p2q(t["eh"])
            ai = t["alpha"]
            require(all(isinstance(v, int) and not isinstance(v, bool) for v in ai), f"Non-integer coeff in tile {idx}")
            mb = max(v.bit_length() for v in ai)
            if mb > max_bits:
                max_bits = mb
            ok, sec, lvs = certify_regular_tile(tab, ai, sl, sh, el, eh, L_cut=t.get("L_cut", 14), X0=t.get("X0", 0))
            require(ok, f"Regular tile #{idx} [{sl},{sh}]x[{el},{eh}] FAILED on {sec}")
            grp_leaves += lvs
            verified_boxes.append((sl, sh, el, eh, False))
        total_leaves += grp_leaves
        # Free completed table to keep peak RSS low
        if (LAM, KAP) != free_key:
            del tables[(LAM, KAP)]
        print(f"[Stage 3] PASS Lambda={LAM} kappa={KAP}: {len(grp)} tiles, {grp_leaves} leaves, max_bits={max_bits} ({_fmt_ms(tg)})", flush=True)

    stage4_coverage(data, verified_boxes)
    print(f"ALL CHECKS PASSED: {1 + len(reg_tiles)} certificates, {total_leaves} total Bernstein leaves, elapsed {_fmt_ms(t_all)}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
