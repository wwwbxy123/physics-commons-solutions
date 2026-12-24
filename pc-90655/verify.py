#!/usr/bin/env python3
"""Certified verifier for PC-90655: volume-uniform charge gap of the half-filled
square-lattice Hubbard model at U >= 12 t (uniform real hopping t_ij = t > 0,
all even L >= L_0).

Uses exclusively:
  - exact integer arithmetic (Python int, flint.fmpz_poly) and certified
    arbitrary-precision ball arithmetic (flint.arb) in Python (zero IEEE-754
    floating-point operations in this script);
  - a standalone C++17 FE_UPWARD directed-rounding interval verifier
    (verify_box.cpp + iv.hpp + schur_cert.hpp), compiled into a temporary
    directory (zero writes inside the package directory), for the 3x3 subpath
    box PSD checks.

Usage:
    python3 verify.py [--jobs N] [--prec BITS] [certificate.json]
"""

import argparse
from collections import defaultdict
import json
import os
import re
import subprocess
import sys
import tempfile
import time

from flint import arb, ctx, fmpz_poly

MAX_I53 = (1 << 53) - 1
POS_INT_RE = re.compile(r"[1-9][0-9]*\Z")
CANON_INT_RE = re.compile(r"(?:0|-?[1-9][0-9]*)\Z")
HEX16_RE = re.compile(r"[0-9a-f]{16}\Z")
SELFTEST_RE = re.compile(
    r"SELFTEST OK ([0-9a-f]{16}) ([0-9a-f]{16}) ([0-9a-f]{16}) ([0-9a-f]{16})\Z"
)
BOX_OK_RE = re.compile(
    r"BOX (0|[1-9][0-9]*) OK ([0-9a-f]{16}) ([0-9a-f]{16}) ([0-9a-f]{16}) "
    r"(0|[1-9][0-9]*) (0|[1-9][0-9]*) (0|[1-9][0-9]*) ([0-3])\Z"
)

RC = tuple((u // 3, u % 3) for u in range(9))
NON4 = (0, 1, 2, 3, 5, 6, 7, 8)
C_PTS = tuple((r, c) for r in range(3) for c in range(3))
NEAR3_PTS = tuple(
    (r, c) for r in range(-3, 6) for c in range(-3, 6)
    if not (0 <= r <= 2 and 0 <= c <= 2)
)
E3_PTS = C_PTS + NEAR3_PTS  # 81 sites = [-3, 5]^2
ORBS3 = (
    (-1, 0), (-1, 1), (-1, -1),
    (-2, 0), (-2, 1), (-2, -1), (-2, -2),
    (-3, 0), (-3, 1), (-3, -1), (-3, -2), (-3, -3),
)
U_ORB = (0, 1, 0, 1, 2, 1, 0, 1, 0)
U_MULT = (4, 4, 1)
IN_KEYS = ((1, 0), (1, 1), (2, 0), (2, 1), (2, 2))
DS_KEYS = ((1, 1), (2, 0), (2, 1))
KA = 36
KB = 26
KD = 24

REQUIRED_KEYS = frozenset((
    "schema",
    "U_num", "U_den",
    "L0", "R", "R0", "scale_bits",
    "eps_num", "eps_den",
    "v_dim_num", "v_dim_den",
    "th0_num", "th0_den", "ph_num", "ph_den", "al_num", "al_den",
    "gap_claim_num", "gap_claim_den",
    "slope_claim_num", "slope_claim_den",
    "z_den",
    "eta", "ds", "pen", "pq", "pqs", "p_nn", "pin",
    "lam", "lam_s", "mu", "mu_s", "za", "zb", "zl",
    "poly_denom", "poly_delta", "n_seed_v", "v_ints",
    "poly_w_den", "poly_weights",
    "box_hints",
    "h0_octant",
))


class VerifyError(RuntimeError):
    """Raised on any failed verification check or malformed input."""


class StrictArgumentParser(argparse.ArgumentParser):
    """ArgumentParser that always prints NOT VERIFIED and exits 2 on CLI errors."""

    def error(self, message: str):
        sys.stderr.write(f"CLI error: {message}\n")
        print("NOT VERIFIED")
        raise SystemExit(2)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise VerifyError(msg)


def aq(p: int, q: int = 1) -> arb:
    if q == 1:
        return arb(p)
    return arb(p) / arb(q)


def req_fin(x: arb, msg: str) -> arb:
    if not x.is_finite():
        raise VerifyError(f"non-finite arb: {msg}")
    return x


def req_gt(a: arb, b: arb, msg: str) -> None:
    if not (a.is_finite() and b.is_finite() and (a > b)):
        raise VerifyError(msg)


def req_ge(a: arb, b: arb, msg: str) -> None:
    if not (a.is_finite() and b.is_finite() and (a >= b)):
        raise VerifyError(msg)


def req_le(a: arb, b: arb, msg: str) -> None:
    if not (a.is_finite() and b.is_finite() and (a <= b)):
        raise VerifyError(msg)


def fmt_ns(ns: int) -> str:
    ms = (ns + 500000) // 1000000
    return f"{ms // 1000}.{ms % 1000:03d} s"


def arb_floor_int(x: arb) -> int:
    """Return an exact integer k rigorously satisfying arb(k) <= x."""
    req_fin(x, "arb_floor_int")
    lo = x.lower()
    req_fin(lo, "arb_floor_int.lower")
    c = lo.floor().unique_fmpz()
    if c is None:
        c = (lo - aq(1, 2)).floor().unique_fmpz()
    if c is None:
        raise VerifyError(f"ball too wide for integer floor: {x}")
    k = int(c)
    while not (arb(k) <= x):
        k -= 1
    while arb(k + 1) <= x:
        k += 1
    require(arb(k).is_exact() and arb(k) <= x, "arb_floor_int postcondition")
    return k


def arb_ceil_int(x: arb) -> int:
    """Return an exact integer k rigorously satisfying arb(k) >= x."""
    req_fin(x, "arb_ceil_int")
    hi = x.upper()
    req_fin(hi, "arb_ceil_int.upper")
    c = hi.ceil().unique_fmpz()
    if c is None:
        c = (hi + aq(1, 2)).ceil().unique_fmpz()
    if c is None:
        raise VerifyError(f"ball too wide for integer ceil: {x}")
    k = int(c)
    while not (arb(k) >= x):
        k += 1
    while arb(k - 1) >= x:
        k -= 1
    require(arb(k).is_exact() and arb(k) >= x, "arb_ceil_int postcondition")
    return k


def choose_shift_arb(vals) -> int:
    """Pick shift in [0, 180] so max |v| * 2^shift <= 2^51 (safely inside int53)."""
    mx = arb(0)
    for v in vals:
        req_fin(v, "choose_shift_arb")
        mx = mx.max(abs(v))
    if mx <= arb(0):
        return 50
    limit = arb(1 << 51)
    # Find largest shift in [0, 180] with mx * 2^shift <= 2^51.
    sh = 0
    while sh < 180 and (mx * arb(1 << (sh + 1)) <= limit):
        sh += 1
    require(mx * arb(1 << sh) <= limit, "value too large for int53 scaling")
    return sh


def enc_iv_arb(x: arb, shift: int) -> tuple[int, int]:
    """Return exact int53 pair (lo, hi) with lo * 2^-shift <= x <= hi * 2^-shift."""
    sc = arb(1 << shift)
    require(sc.is_exact(), "scale not exact")
    xs = x * sc
    lo = arb_floor_int(xs)
    hi = arb_ceil_int(xs)
    require(-MAX_I53 <= lo <= hi <= MAX_I53, "scaled interval outside int53")
    require(arb(lo) <= xs and xs <= arb(hi), "scaled interval enclosure failed")
    return lo, hi


def hex_to_arb(tok: str) -> arb:
    """Decode a 16-hex-digit big-endian IEEE-754 binary64 finite number to exact arb."""
    require(HEX16_RE.fullmatch(tok) is not None, f"invalid hex64 token: {tok}")
    bits = int(tok, 16)
    sgn = -1 if ((bits >> 63) & 1) else 1
    exp = (bits >> 52) & 0x7FF
    frac = bits & ((1 << 52) - 1)
    require(exp != 0x7FF, f"non-finite IEEE-754 hex64: {tok}")
    if exp == 0:
        if frac == 0:
            return arb(0)
        mant = sgn * frac
        e2 = -1074
    else:
        mant = sgn * ((1 << 52) | frac)
        e2 = exp - 1075
    if e2 >= 0:
        val = arb(mant) * arb(1 << e2)
    else:
        val = arb(mant) / arb(1 << (-e2))
    require(val.is_finite() and val.is_exact(), "hex_to_arb not exact")
    return val


def load_strict_json(path: str) -> dict:
    def reject_num(s: str):
        raise VerifyError(f"non-integer JSON number rejected: {s}")

    def parse_int_strict(s: str) -> int:
        if CANON_INT_RE.fullmatch(s) is None:
            raise VerifyError(f"non-canonical JSON integer: {s}")
        v = int(s, 10)
        if v < -MAX_I53 or v > MAX_I53:
            raise VerifyError(f"JSON integer outside int53: {s}")
        return v

    def no_dup_pairs(pairs):
        out = {}
        for k, v in pairs:
            if k in out:
                raise VerifyError(f"duplicate JSON key: {k}")
            out[k] = v
        return out

    with open(path, "r", encoding="utf-8") as fh:
        raw = fh.read()
    data = json.loads(
        raw,
        parse_float=reject_num,
        parse_constant=reject_num,
        parse_int=parse_int_strict,
        object_pairs_hook=no_dup_pairs,
    )
    require(isinstance(data, dict), "certificate root must be a JSON object")
    require(frozenset(data.keys()) == REQUIRED_KEYS, "certificate key set mismatch")
    return data


def is_i53(v) -> bool:
    return type(v) is int and -MAX_I53 <= v <= MAX_I53


def req_int(data: dict, key: str) -> int:
    v = data[key]
    require(is_i53(v), f"field {key} must be an exact int53")
    return v


def req_int_list(data: dict, key: str, length: int, nonneg: bool = False) -> list[int]:
    arr = data[key]
    require(isinstance(arr, list) and len(arr) == length, f"field {key} must have length {length}")
    for i, v in enumerate(arr):
        require(is_i53(v), f"{key}[{i}] must be an exact int53")
        if nonneg:
            require(v >= 0, f"{key}[{i}] must be nonnegative")
    return arr


def build_d4():
    out = []
    for sx in (1, -1):
        for sy in (1, -1):
            for sw in (False, True):
                def tf(p, sx=sx, sy=sy, sw=sw):
                    a = p[0] - 1
                    b = p[1] - 1
                    if sw:
                        a, b = b, a
                    return (1 + sx * a, 1 + sy * b)
                perm = tuple(tf(RC[u])[0] * 3 + tf(RC[u])[1] for u in range(9))
                out.append((tf, perm))
    return tuple(out)


D4 = build_d4()


def build_geometry():
    # Stabilizer-symmetric (p, u) orbits for p in NEAR3_PTS, u in C
    canon = {}
    pmap = {}
    for p in NEAR3_PTS:
        row = []
        for u in range(9):
            key = min((tf(p), perm[u]) for tf, perm in D4)
            if key not in canon:
                canon[key] = len(canon)
            row.append(canon[key])
        pmap[p] = tuple(row)
    n_pen = len(canon)

    # 12 D4 orbits of NEAR3_PTS
    orb3_lk = {}
    orb3_mult = [0] * len(ORBS3)
    for oi, xp in enumerate(ORBS3):
        for tf, _ in D4:
            np_ = tf(xp)
            if np_ not in orb3_lk:
                orb3_lk[np_] = oi
                orb3_mult[oi] += 1
    require(len(orb3_lk) == 72 and sum(orb3_mult) == 72, "ORBS3 partition mismatch")

    # (u, j) orbits on C x C
    def uj_orbs(sym_swap: bool):
        cm = {}
        om = [[0] * 9 for _ in range(9)]
        for u in range(9):
            for j in range(9):
                if sym_swap:
                    k = min(min((perm[u], perm[j]), (perm[j], perm[u])) for _, perm in D4)
                else:
                    k = min((perm[u], perm[j]) for _, perm in D4)
                if k not in cm:
                    cm[k] = len(cm)
                om[u][j] = cm[k]
        return len(cm), om

    n_lam, lam_map = uj_orbs(False)
    n_mu, mu_map = uj_orbs(True)

    # D4 x swap orbits of NEAR3_PTS x NEAR3_PTS (x != y): 348 orbits, 72 * 71 = 5112 pairs.
    nn_map = {}
    for x in NEAR3_PTS:
        for y in NEAR3_PTS:
            if x == y:
                continue
            k = min(min((tf(x), tf(y)), (tf(y), tf(x))) for tf, _ in D4)
            nn_map[k] = nn_map.get(k, 0) + 1
    nn_list = sorted(nn_map.keys())
    nn_mult = [nn_map[k] for k in nn_list]
    require(len(nn_list) == 348 and sum(nn_mult) == 72 * 71, "NEAR3 pair multiplicity mismatch")

    return {
        "n_pen": n_pen, "pmap": pmap,
        "orb3_lk": orb3_lk, "orb3_mult": orb3_mult,
        "n_lam": n_lam, "lam_map": lam_map,
        "n_mu": n_mu, "mu_map": mu_map,
        "nn_list": nn_list, "nn_mult": nn_mult,
    }


def check_dimer_2site_exact_int() -> int:
    """Verify all 2-site Fock-space identities for |g> = cos(th)|s> + sin(th)|dh>
    and |chi> = cos(ph)|s> + sin(ph)|dh> in EXACT integer arithmetic, using
    unnormalized |S> = sqrt(2)|s>, |D> = sqrt(2)|dh> (<S|S> = <D|D> = 2),
    so every identity holds identically for ALL real th, ph, U."""
    # Modes: 0 = a_up, 1 = b_up, 2 = a_dn, 3 = b_dn
    def apply_c(vec, m):
        out = [0] * 16
        for s in range(16):
            if (s >> m) & 1:
                sg = -1 if ((s & ((1 << m) - 1)).bit_count() & 1) else 1
                out[s ^ (1 << m)] += sg * vec[s]
        return out

    def apply_cd(vec, m):
        out = [0] * 16
        for s in range(16):
            if not ((s >> m) & 1):
                sg = -1 if ((s & ((1 << m) - 1)).bit_count() & 1) else 1
                out[s | (1 << m)] += sg * vec[s]
        return out

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))

    def apply_2D(vec):
        # (n_a - 1)^2 + (n_b - 1)^2 = 2 * D_ab / U
        out = [0] * 16
        for s in range(16):
            na = ((s >> 0) & 1) + ((s >> 2) & 1)
            nb = ((s >> 1) & 1) + ((s >> 3) & 1)
            out[s] = ((na - 1) * (na - 1) + (nb - 1) * (nb - 1)) * vec[s]
        return out

    def apply_mT(vec):
        # -T_ab
        out = [0] * 16
        for x, y in ((0, 1), (1, 0), (2, 3), (3, 2)):
            t = apply_cd(apply_c(vec, y), x)
            for s in range(16):
                out[s] -= t[s]
        return out

    vac = [0] * 16
    vac[0] = 1
    v1 = apply_cd(apply_cd(vac, 3), 0)  # c_{au}^d c_{bd}^d
    v2 = apply_cd(apply_cd(vac, 1), 2)  # c_{ad}^d c_{bu}^d
    vs = [v1[i] - v2[i] for i in range(16)]
    w1 = apply_cd(apply_cd(vac, 2), 0)  # c_{au}^d c_{ad}^d
    w2 = apply_cd(apply_cd(vac, 3), 1)  # c_{bu}^d c_{bd}^d
    vd = [w1[i] + w2[i] for i in range(16)]
    basis = (vs, vd)

    def mat2(fn_l, fn_r):
        return tuple(tuple(dot(fn_l(u), fn_r(v)) for v in basis) for u in basis)

    cnt = 0
    def eq(got, exp, lbl):
        nonlocal cnt
        require(got == exp, f"2-site dimer identity failed ({lbl}): {got} != {exp}")
        cnt += 1

    # Orthonormality and <g| H_ab |g> = U sin^2(th) - 2 sin(2 th)
    eq(mat2(lambda v: v, lambda v: v), ((2, 0), (0, 2)), "gram")
    eq(mat2(lambda v: v, apply_2D), ((0, 0), (0, 4)), "2D_ab")
    eq(mat2(lambda v: v, apply_mT), ((0, -4), (-4, 0)), "mT_ab")

    # For each spin tau and both (a, b) and (b, a):
    for tau, (ma, mb) in ((0, (0, 1)), (1, (2, 3))):
        for p, q, nm in ((ma, mb, "ab"), (mb, ma, "ba")):
            # <g| c_p^d c_p |chi> = <g| c_p c_p^d |chi> = (1/2) cos(th - ph)
            eq(mat2(lambda v, p=p: apply_c(v, p), lambda v, p=p: apply_c(v, p)),
               ((1, 0), (0, 1)), f"cd_c_{nm[0]}_{tau}")
            eq(mat2(lambda v, p=p: apply_cd(v, p), lambda v, p=p: apply_cd(v, p)),
               ((1, 0), (0, 1)), f"c_cd_{nm[0]}_{tau}")
            # <g| c_p^d c_q |chi> = (1/2) sin(th + ph), <g| c_p c_q^d |chi> = -(1/2) sin(th + ph)
            eq(mat2(lambda v, p=p: apply_c(v, p), lambda v, q=q: apply_c(v, q)),
               ((0, 1), (1, 0)), f"cd_c_{nm}_{tau}")
            eq(mat2(lambda v, p=p: apply_cd(v, p), lambda v, q=q: apply_cd(v, q)),
               ((0, -1), (-1, 0)), f"c_cd_{nm}_{tau}")
            # On n_ab in {1, 3}, 2*D_ab/U = 1 identically; check explicitly.
            eq(mat2(lambda v, p=p: apply_c(v, p), lambda v, p=p: apply_2D(apply_c(v, p))),
               ((1, 0), (0, 1)), f"2D_cd_c_{nm[0]}_{tau}")
            eq(mat2(lambda v, p=p: apply_cd(v, p), lambda v, p=p: apply_2D(apply_cd(v, p))),
               ((1, 0), (0, 1)), f"2D_c_cd_{nm[0]}_{tau}")
            eq(mat2(lambda v, p=p: apply_c(v, p), lambda v, q=q: apply_2D(apply_c(v, q))),
               ((0, 1), (1, 0)), f"2D_cd_c_{nm}_{tau}")
            eq(mat2(lambda v, p=p: apply_cd(v, p), lambda v, q=q: apply_2D(apply_cd(v, q))),
               ((0, -1), (-1, 0)), f"2D_c_cd_{nm}_{tau}")
            # -T_ab: <chi| c_p^d (-T_ab) c_p |chi> = -(1/2) sin(2 ph)
            eq(mat2(lambda v, p=p: apply_c(v, p), lambda v, p=p: apply_mT(apply_c(v, p))),
               ((0, -1), (-1, 0)), f"mT_cd_c_{nm[0]}_{tau}")
            eq(mat2(lambda v, p=p: apply_cd(v, p), lambda v, p=p: apply_mT(apply_cd(v, p))),
               ((0, -1), (-1, 0)), f"mT_c_cd_{nm[0]}_{tau}")
            # <chi| c_p^d (-T_ab) c_q |chi> = -1/2, <chi| c_p (-T_ab) c_q^d |chi> = +1/2
            eq(mat2(lambda v, p=p: apply_c(v, p), lambda v, q=q: apply_mT(apply_c(v, q))),
               ((-1, 0), (0, -1)), f"mT_cd_c_{nm}_{tau}")
            eq(mat2(lambda v, p=p: apply_cd(v, p), lambda v, q=q: apply_mT(apply_cd(v, q))),
               ((1, 0), (0, 1)), f"mT_c_cd_{nm}_{tau}")
    # Spin-off-diagonal elements vanish (S_z conservation).
    for p in (0, 1):
        for q in (2, 3):
            eq(mat2(lambda v, p=p: apply_c(v, p), lambda v, q=q: apply_c(v, q)),
               ((0, 0), (0, 0)), f"spin_c_{p}_{q}")
            eq(mat2(lambda v, p=p: apply_cd(v, p), lambda v, q=q: apply_cd(v, q)),
               ((0, 0), (0, 0)), f"spin_cd_{p}_{q}")
            eq(mat2(lambda v, p=p: apply_c(v, p), lambda v, q=q: apply_mT(apply_c(v, q))),
               ((0, 0), (0, 0)), f"spin_mT_c_{p}_{q}")
            eq(mat2(lambda v, p=p: apply_cd(v, p), lambda v, q=q: apply_mT(apply_cd(v, q))),
               ((0, 0), (0, 0)), f"spin_mT_cd_{p}_{q}")
    return cnt


def c_star_arb(U: arb) -> arb:
    A = U + aq(5) / U
    return aq(2) / (A + (A * A + aq(16)).sqrt())


def check_dimer_v3(U: arb, th: arb, ph: arb, al: arb, v_need: arb) -> arb:
    """Certify E_0(R) - E_0(R u {a, b}) >= c_*(U)*(d_a + d_b + 1) + v_need for all
    0 <= d_b <= d_a <= 3 and 0 <= e_R <= min(2, d_a, d_b) (even L >= 6).
    Returns minimum certified slack (-ub > 0)."""
    req_gt(al, arb(0), "dimer alpha must be positive")
    cs = c_star_arb(U)
    st = th.sin()
    eg = U * st * st - aq(2) * (aq(2) * th).sin()
    s2p = (aq(2) * ph).sin()
    cm = (th - ph).cos()
    sp = (th + ph).sin()
    w2_tab = (0, 3, 8, 13)
    min_sl = None
    for da in range(4):
        for db in range(da + 1):
            d = da + db
            E = cs * aq(d + 1) + v_need
            if d == 0:
                val = eg + E
                req_gt(arb(0), val, f"dimer_v3 failed at (0,0,0): {val}")
                sl = -val
                min_sl = sl if min_sl is None else min_sl.min(sl)
                continue
            wa2 = aq(w2_tab[da])
            wb2 = aq(w2_tab[db])
            for er in range(min(2, da, db) + 1):
                if db == 0:
                    q_cs = (wa2 + wb2) / U
                else:
                    cX = aq(2) * sp / al + (aq(1) - (U / aq(2) + E) * s2p)
                    ca = aq(2) * cX * aq(da) / aq(d)
                    cb = aq(2) * cX * aq(db) / aq(d)
                    q_cs = (wa2 + wb2 + aq(4) * cX * aq(er) + ca * ca * aq(db) + cb * cb * aq(da)) / U
                val = (
                    (eg + E)
                    - aq(2) * al * aq(d) * cm
                    + al * al * ((U + E - s2p) * aq(d) + q_cs - aq(2) * s2p * aq(er))
                )
                req_gt(arb(0), val, f"dimer_v3 failed at ({da},{db},{er}): {val}")
                sl = -val
                min_sl = sl if min_sl is None else min_sl.min(sl)
    return req_fin(min_sl, "dimer_v3 min_sl")


def mu_tail_arb(alpha: arb) -> arb:
    return (alpha + (alpha * alpha + aq(4)).sqrt()) / aq(2)


def lam_tail_arb(r2: int, R0: int) -> arb:
    m = mu_tail_arb(aq(r2).sqrt() / aq(R0))
    return m * m * m * m


def conv2d_self_exact(A: list[int], W: int) -> tuple[list[int], int]:
    """Exact 2D self-convolution of a W x W integer grid via Kronecker substitution."""
    wc = 2 * W - 1
    pa = [0] * (W * wc)
    for ix in range(W):
        bi = ix * W
        bo = ix * wc
        pa[bo : bo + W] = A[bi : bi + W]
    p = fmpz_poly(pa)
    prod = p * p
    coeffs = [int(c) for c in prod.coeffs()]
    need = wc * wc
    if len(coeffs) < need:
        coeffs.extend([0] * (need - len(coeffs)))
    return coeffs, wc


def selftest_conv2d() -> None:
    W = 4
    A = [(i * 17 + 3) % 29 for i in range(W * W)]
    C, wc = conv2d_self_exact(A, W)
    for x in range(wc):
        for y in range(wc):
            s = 0
            for xa in range(W):
                xb = x - xa
                if 0 <= xb < W:
                    for ya in range(W):
                        yb = y - ya
                        if 0 <= yb < W:
                            s += A[xa * W + ya] * A[xb * W + yb]
            require(C[x * wc + y] == s, "conv2d_self_exact self-test failed")


def d4_orbit_vec(ax: int, ay: int):
    pts = set()
    for sx in (1, -1):
        for sy in (1, -1):
            pts.add((sx * ax, sy * ay))
            pts.add((sx * ay, sy * ax))
    return pts


def verify_analytic(data: dict, geom: dict) -> dict:
    """Run all exact-int / arb checks (vacancy, dimer, Riccati, tail, delta_L, polytope, orbits)."""
    selftest_conv2d()
    require(data["schema"] == "PC-90655-v2", "unexpected certificate schema")

    U_num = req_int(data, "U_num")
    U_den = req_int(data, "U_den")
    L0 = req_int(data, "L0")
    R = req_int(data, "R")
    R0 = req_int(data, "R0")
    scale_bits = req_int(data, "scale_bits")
    eps_num = req_int(data, "eps_num")
    eps_den = req_int(data, "eps_den")
    v_dim_num = req_int(data, "v_dim_num")
    v_dim_den = req_int(data, "v_dim_den")
    th0_num = req_int(data, "th0_num")
    th0_den = req_int(data, "th0_den")
    ph_num = req_int(data, "ph_num")
    ph_den = req_int(data, "ph_den")
    al_num = req_int(data, "al_num")
    al_den = req_int(data, "al_den")
    gap_num = req_int(data, "gap_claim_num")
    gap_den = req_int(data, "gap_claim_den")
    slope_num = req_int(data, "slope_claim_num")
    slope_den = req_int(data, "slope_claim_den")
    z_den = req_int(data, "z_den")

    require(U_num == 12 and U_den == 1, "expected U0 = 12/1")
    require(R >= 6 and R <= 300 and R0 >= 10, "invalid R or R0")
    require(L0 % 2 == 0 and L0 >= max(20, R + 10), "invalid L0 (must be even >= max(20, R+10))")
    require(32 <= scale_bits <= 80, "invalid scale_bits")
    require(eps_num > 0 and eps_den > 0, "invalid eps")
    require(v_dim_num >= 0 and v_dim_den > 0, "invalid v_dim")
    require(th0_den > 0 and ph_den > 0 and al_num > 0 and al_den > 0, "invalid dimer params")
    require(gap_num > 0 and gap_den > 0 and slope_num > 0 and slope_den > 0, "invalid claims")
    require(z_den > 0, "invalid z_den")

    n_pen = geom["n_pen"]
    n_lam = geom["n_lam"]
    n_mu = geom["n_mu"]
    nn_list = geom["nn_list"]
    pmap = geom["pmap"]
    lam_map = geom["lam_map"]
    mu_map = geom["mu_map"]

    eta = req_int_list(data, "eta", 88)
    ds = req_int_list(data, "ds", 9)
    pen = req_int_list(data, "pen", n_pen)
    pq = req_int_list(data, "pq", n_pen)
    pqs = req_int_list(data, "pqs", 12, nonneg=True)
    p_nn = req_int_list(data, "p_nn", len(nn_list))
    pin = req_int_list(data, "pin", 5)
    lam = req_int_list(data, "lam", n_lam)
    lam_s = req_int_list(data, "lam_s", 3)
    mu = req_int_list(data, "mu", n_mu, nonneg=True)
    mu_s = req_int_list(data, "mu_s", 3, nonneg=True)
    za = req_int_list(data, "za", KA)
    zb = req_int_list(data, "zb", KB)
    zl = req_int_list(data, "zl", KD)

    # Enforce d_inf >= 4 coordinate-independence (poly_clean) constraints.
    require(eta[7] == 0 and eta[13] == 0, "eta[7] and eta[13] must be 0")
    require(eta[8] == eta[9] and eta[14] == eta[53], "eta[8]==eta[9] and eta[14]==eta[53] required")
    require(ds[6] == 0, "ds[6] must be 0")

    octant = data["h0_octant"]
    require(isinstance(octant, list) and len(octant) == R + 1, "invalid h0_octant length")
    for x in range(R + 1):
        row = octant[x]
        require(isinstance(row, list) and len(row) == x + 1, f"invalid h0_octant row {x}")
        for y in range(x + 1):
            require(is_i53(row[y]) and row[y] >= 0, f"invalid h0_octant[{x}][{y}]")
    require(octant[0][0] == 0, "h0_octant[0][0] must be 0")

    def H0_at(x: int, y: int) -> int:
        ax = -x if x < 0 else x
        ay = -y if y < 0 else y
        if ax > R or ay > R:
            return 0
        if ay > ax:
            ax, ay = ay, ax
        return octant[ax][ay]

    S_arb = arb(1 << scale_bits)
    S2_arb = arb(1 << (2 * scale_bits))
    Z_arb = arb(z_den)
    require(S_arb.is_exact() and S2_arb.is_exact() and Z_arb.is_exact(), "scales not exact in arb")

    U0 = aq(U_num, U_den)
    eps = aq(eps_num, eps_den)
    v0 = aq(v_dim_num, v_dim_den)
    th0 = aq(th0_num, th0_den)
    ph0 = aq(ph_num, ph_den)
    al0 = aq(al_num, al_den)
    gap_claim = aq(gap_num, gap_den)
    slope_claim = aq(slope_num, slope_den)
    R0_sq = R0 * R0

    def psi_tilde(x: int, y: int) -> arb:
        q = aq(R0_sq) / aq(R0_sq + x * x + y * y)
        return q * q

    def h_at(x: int, y: int) -> arb:
        if x == 0 and y == 0:
            return arb(0)
        return arb(H0_at(x, y)) / S_arb + eps * psi_tilde(x, y)

    # 1. Vacancy c_*(12), exact 2-site dimer identities, dimer_v3, and U >= 12 monotonicity.
    n_dim_ids = check_dimer_2site_exact_int()
    A12 = U0 + aq(5) / U0
    req_gt(U0 * U0, aq(5), "A'(U0) > 0")
    c_star = c_star_arb(U0)
    req_gt(c_star, arb(0), "c_star > 0")
    req_gt(arb(1), c_star, "c_star < 1")
    U_tot = U0 + aq(8) * c_star
    slope_lb = aq(1, 2) - aq(4) / (A12 * A12)
    slope2_lb = aq(1) - aq(8) / (A12 * A12)
    req_gt(slope2_lb, arb(0), "slope2_lb > 0")
    req_ge(slope_lb, slope_claim, f"slope_lb {slope_lb} < claimed {slope_claim}")

    dim_marg_12 = check_dimer_v3(U0, th0, ph0, al0, v0)
    n_mono_sub = 200
    dim_marg_mono = dim_marg_12
    for k in range(n_mono_sub):
        lo = U0 + aq(k, 1000)
        hi = U0 + aq(k + 1, 1000)
        v_need = v0 - slope2_lb * (lo - U0)
        if v_need <= arb(0):
            continue
        sl_k = check_dimer_v3(lo.union(hi), th0, ph0, al0, v_need)
        dim_marg_mono = dim_marg_mono.min(sl_k)
    req_ge(slope2_lb * aq(n_mono_sub, 1000), v0, "U >= 12.2 dimer monotonicity tail failed")

    # 2. Tail constants and periodization bound delta_L for |u|_inf <= 5, all even L >= L0.
    Lam1 = lam_tail_arb(1, R0)
    Lam_sqrt2 = lam_tail_arb(2, R0)
    mu_half = mu_tail_arb(aq(1) / (aq(2).sqrt() * aq(R0)))
    B1 = arb.pi() * aq(R0_sq) * (mu_half * mu_half * mu_half * mu_half)
    # For k != 0 with m = |k|_inf >= 1 and |u|_inf <= 5, |u + k L|_2 >= |u + k L|_inf
    # >= m L0 - 5 >= m (L0 - 5), so psi_tilde(u + k L) <= (R0 / (L0 - 5))^4 / m^4.
    # Each shell |k|_inf = m has 8 m points, and sum_{m>=1} 8 / m^3 <= 8*(1 + 1/2) = 12.
    require(L0 > 5, "delta_L geometry check")
    R_eff = aq(R0, L0 - 5)
    R_eff2 = R_eff * R_eff
    delta_L = req_fin(aq(12) * eps * R_eff2 * R_eff2, "delta_L")
    req_gt(delta_L, arb(0), "delta_L > 0")

    # 3. Build exact integer Riccati kernels (scaled by z_den).
    bm_int = defaultdict(int)
    for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        bm_int[(dx, dy)] += z_den
    for ki, (ax, ay) in enumerate(DS_KEYS):
        if ds[ki] != 0:
            for pt in d4_orbit_vec(ax, ay):
                bm_int[pt] += ds[ki]
    for ki, (ax, ay) in enumerate(IN_KEYS):
        if pin[ki] != 0:
            for pt in d4_orbit_vec(ax, ay):
                bm_int[pt] += pin[ki]
    for p in NEAR3_PTS:
        for u in range(9):
            v = pen[pmap[p][u]]
            if v != 0:
                bm_int[(p[0] - RC[u][0], p[1] - RC[u][1])] += 2 * v
    for ni, (xp, yp) in enumerate(nn_list):
        v = p_nn[ni]
        if v != 0:
            ops = set()
            for tf, _ in D4:
                ops.add((tf(xp), tf(yp)))
                ops.add((tf(yp), tf(xp)))
            for a, b in ops:
                bm_int[(b[0] - a[0], b[1] - a[1])] += v
    require(bm_int.get((0, 0), 0) == 0, "bm(0,0) must vanish")

    q_int = defaultdict(int)       # (sx, sy) -> sum of pq, lam (scaled by z_den)
    qin_int = defaultdict(int)     # (vx, vy) -> sum of 2 * c * H0(d) (scaled by z_den * S)
    qneg_int = defaultdict(int)    # (vx, vy) -> sum of 2 * max(0, -c) on E3 (scaled by z_den)
    for p in NEAR3_PTS:
        px, py = p
        for u in range(9):
            vq = pq[pmap[p][u]]
            if vq == 0:
                continue
            ux, uy = RC[u]
            q_int[(ux - px, uy - py)] += vq
            for yx, yy in E3_PTS:
                if yx == px and yy == py:
                    continue
                if vq < 0:
                    qneg_int[(yx - px, yy - py)] += 2 * (-vq)
                if yx != ux or yy != uy:
                    qin_int[(yx - px, yy - py)] += 2 * vq * H0_at(ux - yx, uy - yy)
    for u in range(9):
        ux, uy = RC[u]
        for j in range(9):
            vl = lam[lam_map[u][j]]
            if vl == 0:
                continue
            jx, jy = RC[j]
            q_int[(ux - jx, uy - jy)] += vl
            for xx, xy in E3_PTS:
                if xx == ux and xy == uy:
                    continue
                if vl < 0:
                    qneg_int[(ux - xx, uy - xy)] += 2 * (-vl)
                if xx != jx or xy != jy:
                    qin_int[(ux - xx, uy - xy)] += 2 * vl * H0_at(jx - xx, jy - xy)
    q_items = [(sx, sy, 2 * c) for (sx, sy), c in q_int.items() if c != 0]

    # Single exact 2D self-convolution of H_0 (W = 2R + 1, wc = 4R + 1).
    W = 2 * R + 1
    H_grid = [0] * (W * W)
    sum_h0_int = 0
    sum_h0_lam = arb(0)
    for x in range(R + 1):
        for y in range(x + 1):
            hv = octant[x][y]
            if hv == 0:
                continue
            mult = 4 if (y == 0 or y == x) else 8
            sum_h0_int += mult * hv
            sum_h0_lam += (arb(mult * hv) / S_arb) * lam_tail_arb(x * x + y * y, R0)
            for gx, gy in d4_orbit_vec(x, y):
                H_grid[(gx + R) * W + (gy + R)] = hv
    sum_h0 = arb(sum_h0_int) / S_arb
    HH, wc = conv2d_self_exact(H_grid, W)
    require(wc == 4 * R + 1, "unexpected HH width")

    # 81-point exclusion identity for M_mu(v; H_0) (scaled by z_den * S^2):
    #   sum_d w_d HH(v + d) - 2 sum_t alpha_t H_0(v - t) + mu_t4[v]
    w_d = defaultdict(int)
    for j in range(9):
        jx, jy = RC[j]
        for i in range(9):
            mv = mu[mu_map[j][i]]
            if mv != 0:
                w_d[(RC[i][0] - jx, RC[i][1] - jy)] += mv
    wd_items = [(dx, dy, c) for (dx, dy), c in w_d.items() if c != 0]

    alpha_int = defaultdict(int)
    for j in range(9):
        jx, jy = RC[j]
        for cx, cy in E3_PTS:
            hcj = H0_at(cx - jx, cy - jy)
            if hcj == 0:
                continue
            for i in range(9):
                mv = mu[mu_map[j][i]]
                if mv != 0:
                    alpha_int[(RC[i][0] - cx, RC[i][1] - cy)] += mv * hcj
    alpha_items = [(tx, ty, 2 * c) for (tx, ty), c in alpha_int.items() if c != 0]

    hc_e3 = [[H0_at(cx - RC[j][0], cy - RC[j][1]) for j in range(9)] for cx, cy in E3_PTS]
    gc_e3 = [
        [sum(mu[mu_map[j][i]] * hc_e3[ci][j] for j in range(9)) for i in range(9)]
        for ci in range(len(E3_PTS))
    ]
    mu_t4 = defaultdict(int)
    for ci, (cx, cy) in enumerate(E3_PTS):
        gc = gc_e3[ci]
        for cj, (cpx, cpy) in enumerate(E3_PTS):
            hj = hc_e3[cj]
            s = sum(gc[i] * hj[i] for i in range(9))
            if s != 0:
                mu_t4[(cpx - cx, cpy - cy)] += s

    # Verify D4 symmetry and l_inf support radii of all Riccati kernels.
    for tbl, nm, rmax in ((bm_int, "bm", 8), (q_int, "q", 5), (qin_int, "qin", 8),
                          (qneg_int, "qneg", 8), (w_d, "w_d", 2),
                          (alpha_int, "alpha", 5), (mu_t4, "mu_t4", 8)):
        for (vx, vy), val in list(tbl.items()):
            require(abs(vx) <= rmax and abs(vy) <= rmax, f"support overflow in {nm} at ({vx},{vy})")
            for gx, gy in d4_orbit_vec(abs(vx), abs(vy)):
                require(tbl.get((gx, gy), 0) == val, f"D4 asymmetry in {nm} at ({vx},{vy})")
    max_qneg = arb(max(qneg_int.values(), default=0)) / Z_arb

    # 4. Tail contraction constants C_lin, C_quad, eta.
    s_out_lam = []
    s_out_int = []
    for j in range(9):
        jx, jy = RC[j]
        ex_i = 0
        ex_l = arb(0)
        for cx, cy in E3_PTS:
            ax = cx - jx
            ay = cy - jy
            hv = H0_at(ax, ay)
            if hv != 0:
                ex_i += hv
                ex_l += (arb(hv) / S_arb) * lam_tail_arb(ax * ax + ay * ay, R0)
        s_out_int.append(sum_h0_int - ex_i)
        s_out_lam.append(sum_h0_lam - ex_l)

    c_q_lam = arb(0)
    for (sx, sy), c in q_int.items():
        if c > 0:
            c_q_lam += (arb(2 * c) / Z_arb) * lam_tail_arb(sx * sx + sy * sy, R0)
        elif c < 0:
            c_q_lam += (arb(2 * c) / Z_arb) / lam_tail_arb(sx * sx + sy * sy, R0)
    c_mu_lin = arb(0)
    c_mu_lam = arb(0)
    for j in range(9):
        jx, jy = RC[j]
        for i in range(9):
            mv = mu[mu_map[j][i]]
            if mv == 0:
                continue
            dx = RC[i][0] - jx
            dy = RC[i][1] - jy
            ld = lam_tail_arb(dx * dx + dy * dy, R0)
            ma = arb(mv) / Z_arb
            c_mu_lin += aq(2) * ma * ld * s_out_lam[j]
            c_mu_lam += ma * ld
    C_lin = req_fin(aq(8) * Lam1 + c_q_lam + c_mu_lin, "C_lin")
    C_quad = req_fin(aq(32) * B1 * c_mu_lam, "C_quad")
    eta_tail = req_fin(U_tot - C_lin - eps * C_quad, "eta_tail")
    req_gt(eta_tail, arb(0), f"tail margin eta <= 0: {eta_tail}")

    # 5. Pointwise Riccati inequality on 0 <= uy <= ux <= 2R + 2, u != (0, 0).
    OM = 2 * R + 2
    require(OM >= R + 5 and OM >= 8, "OM support check")
    ZS_arb = Z_arb * S_arb
    ZS2_arb = Z_arb * S2_arb
    eps_plus_dl = eps + delta_L
    min_sl = None
    min_sl_u = None
    min_rel = None
    min_rel_u = None
    n_ric = 0
    two_R = 2 * R
    for ux in range(1, OM + 1):
        for uy in range(0, ux + 1):
            n_ric += 1
            kh_i = H0_at(ux - 1, uy) + H0_at(ux + 1, uy) + H0_at(ux, uy - 1) + H0_at(ux, uy + 1)
            lin_i = -qin_int.get((ux, uy), 0)
            if ux <= R + 5:
                for sx, sy, c2 in q_items:
                    nx = ux - sx
                    ny = uy - sy
                    if -R <= nx <= R and -R <= ny <= R:
                        lin_i += c2 * H_grid[(nx + R) * W + (ny + R)]
            mq_i = mu_t4.get((ux, uy), 0)
            for dx, dy, cw in wd_items:
                nx = ux + dx
                ny = uy + dy
                if -two_R <= nx <= two_R and -two_R <= ny <= two_R:
                    mq_i += cw * HH[(nx + two_R) * wc + (ny + two_R)]
            if ux <= R + 5:
                for tx, ty, a2 in alpha_items:
                    nx = ux - tx
                    ny = uy - ty
                    if -R <= nx <= R and -R <= ny <= R:
                        mq_i -= a2 * H_grid[(nx + R) * W + (ny + R)]
            require(mq_i >= 0, f"negative M_mu term at ({ux},{uy})")
            bm_i = bm_int.get((ux, uy), 0)
            lhs = (
                arb(2 * kh_i) / S_arb
                + arb(bm_i) / Z_arb
                + arb(lin_i) / ZS_arb
                + arb(mq_i) / ZS2_arb
            )
            qn_i = qneg_int.get((ux, uy), 0)
            if qn_i != 0:
                lhs += (arb(qn_i) / Z_arb) * eps_plus_dl
            tb = eta_tail * eps * psi_tilde(ux, uy)
            rhs = U_tot * (arb(H0_at(ux, uy)) / S_arb) + tb
            sl = rhs - lhs
            req_gt(sl, arb(0), f"Riccati failed at ({ux},{uy}): slack={sl}")
            rel = sl / tb
            req_fin(rel, "Riccati rel slack")
            if min_sl is None or sl.lower() < min_sl.lower():
                min_sl_u = (ux, uy)
            min_sl = sl if min_sl is None else min_sl.min(sl)
            if min_rel is None or rel.lower() < min_rel.lower():
                min_rel_u = (ux, uy)
            min_rel = rel if min_rel is None else min_rel.min(rel)

    # 6. Certified gap lower bound Delta_0 = U_tot / 2 - 4 - S_L_ub.
    s_base_int = (
        sum(geom["orb3_mult"][i] * pqs[i] for i in range(12))
        + sum(U_MULT[i] * lam_s[i] for i in range(3))
    )
    s_mus_0_int = sum(mu_s[U_ORB[j]] * s_out_int[j] for j in range(9))
    s_mus_sum_int = sum(mu_s[U_ORB[j]] for j in range(9))
    S_L_ub = req_fin(
        arb(s_base_int) / Z_arb
        + arb(s_mus_0_int) / ZS_arb
        + (arb(s_mus_sum_int) / Z_arb) * eps * B1,
        "S_L_ub",
    )
    Delta0 = req_fin(U_tot / aq(2) - aq(4) - S_L_ub, "Delta0")
    req_ge(Delta0, gap_claim, f"Delta0 {Delta0} < claimed {gap_claim}")

    # 7. Polytope D4 closure and exact containment for all d_inf(z, C) >= 4.
    p_den = req_int(data, "poly_denom")
    p_dl = req_int(data, "poly_delta")
    n_seed_v = req_int(data, "n_seed_v")
    w_den = req_int(data, "poly_w_den")
    require(p_den > 0 and 0 < p_dl < p_den and n_seed_v >= 1 and w_den > 0, "invalid poly params")
    v_raw = data["v_ints"]
    require(isinstance(v_raw, list) and len(v_raw) == n_seed_v + 16, "invalid v_ints length")
    v_ints = []
    v_map = {}
    for i, row in enumerate(v_raw):
        require(isinstance(row, list) and len(row) == 9, f"invalid v_ints[{i}]")
        for u in range(9):
            require(is_i53(row[u]) and row[u] > 0, f"v_ints[{i}][{u}] must be positive int53")
        require(row[4] == p_den, f"v_ints[{i}][4] must equal poly_denom")
        t = tuple(row)
        require(t not in v_map, f"duplicate polytope vertex {i}")
        v_map[t] = i
        v_ints.append(t)
    # Check last 16 vertices are precisely {e +- dl * e_u : u != 4}.
    exp_cp = set()
    for u in NON4:
        for sg in (1, -1):
            e = [p_den] * 9
            e[u] += sg * p_dl
            exp_cp.add(tuple(e))
    require(set(v_ints[n_seed_v:]) == exp_cp, "cross-polytope vertices mismatch")

    def act_v(t, perm):
        out = [0] * 9
        for u in range(9):
            out[perm[u]] = t[u]
        return tuple(out)

    Kv = len(v_ints)
    vperm = []
    for _, perm in D4:
        vp = []
        for i in range(Kv):
            tv = act_v(v_ints[i], perm)
            require(tv in v_map, f"polytope not D4-closed at vertex {i}")
            vp.append(v_map[tv])
        vperm.append(tuple(vp))

    dl_arb = aq(p_dl, p_den)
    tail_l1 = aq(8) * (Lam_sqrt2 - aq(1))
    req_gt(dl_arb, tail_l1, f"polytope tail failed: {tail_l1} >= {dl_arb}")

    p_weights = data["poly_weights"]
    exp_n_pts = sum(dx + 1 for dx in range(5, R + 2))
    require(isinstance(p_weights, list) and len(p_weights) == exp_n_pts, "poly_weights length mismatch")
    pw_den_arb = arb(p_den * w_den)
    w_den_arb = arb(w_den)
    min_poly_sl = dl_arb - tail_l1
    idx_pw = 0
    for dx in range(5, R + 2):
        for dy in range(0, dx + 1):
            flat = p_weights[idx_pw]
            idx_pw += 1
            require(isinstance(flat, list) and len(flat) % 2 == 0, "invalid poly_weights entry")
            sw = 0
            rec_i = [0] * 9
            prev_k = -1
            for j in range(0, len(flat), 2):
                kv = flat[j]
                wv = flat[j + 1]
                require(is_i53(kv) and prev_k < kv < n_seed_v, "invalid poly weight index")
                require(is_i53(wv) and wv > 0, "invalid poly weight value")
                prev_k = kv
                sw += wv
                vk = v_ints[kv]
                for u in NON4:
                    rec_i[u] += wv * vk[u]
            require(sw <= w_den, "poly weight sum exceeds poly_w_den")
            ti = w_den - sw
            zx = 1 + dx
            zy = 1 + dy
            hc = h_at(zx - 1, zy - 1)
            req_gt(hc, arb(0), "poly center h <= 0")
            l1 = arb(0)
            for u in NON4:
                pu = h_at(zx - RC[u][0], zy - RC[u][1]) / hc
                ru = arb(rec_i[u] + ti * p_den) / pw_den_arb
                l1 += abs(pu - ru)
            psl = dl_arb * (arb(ti) / w_den_arb) - l1
            req_gt(psl, arb(0), f"polytope containment failed at z=({zx},{zy}): {psl}")
            min_poly_sl = min_poly_sl.min(psl)

    # 8. Enumerate all D4 x swap box orbits and verify exact multiplicity sums.
    nf_map = {}
    for x in NEAR3_PTS:
        for vi in range(Kv):
            k = min((D4[g][0](x), vperm[g][vi]) for g in range(8))
            nf_map[k] = nf_map.get(k, 0) + 1
    nf_orbs = sorted(nf_map.keys())
    require(sum(nf_map.values()) == 72 * Kv, "nf multiplicity mismatch")

    ff_map = {}
    for vi in range(Kv):
        for vj in range(Kv):
            k = min(min((vperm[g][vi], vperm[g][vj]), (vperm[g][vj], vperm[g][vi])) for g in range(8))
            ff_map[k] = ff_map.get(k, 0) + 1
    ff_orbs = sorted(ff_map.keys())
    require(sum(ff_map.values()) == Kv * Kv, "ff multiplicity mismatch")

    fs_map = {}
    for vi in range(Kv):
        k = min(vperm[g][vi] for g in range(8))
        fs_map[k] = fs_map.get(k, 0) + 1
    fs_orbs = sorted(fs_map.keys())
    require(sum(fs_map.values()) == Kv, "fs multiplicity mismatch")

    n_boxes = 2 * (len(nn_list) + len(nf_orbs) + len(ff_orbs) + len(ORBS3) + len(fs_orbs)) + 1
    box_hints = req_int_list(data, "box_hints", n_boxes, nonneg=True)
    for i, hv in enumerate(box_hints):
        require(hv <= 3, f"box_hints[{i}] must be in [0, 3]")

    # Precompute strictly D4-symmetric h_L(u) intervals [h(u), h(u) + delta_L] for 0 < |u|_inf <= 5.
    h_near = {}
    for ax in range(6):
        for ay in range(ax + 1):
            if ax == 0 and ay == 0:
                continue
            hv = h_at(ax, ay)
            iv = hv.union(hv + delta_L)
            req_gt(iv, arb(0), f"h_near({ax},{ay}) <= 0")
            h_near[(ax, ay)] = iv

    return {
        "L0": L0, "R": R, "R0": R0, "scale_bits": scale_bits,
        "eps_num": eps_num, "eps_den": eps_den,
        "v_dim_num": v_dim_num, "v_dim_den": v_dim_den,
        "gap_num": gap_num, "gap_den": gap_den,
        "slope_num": slope_num, "slope_den": slope_den,
        "z_den": z_den,
        "eta": eta, "ds": ds, "pen": pen, "pq": pq, "pqs": pqs, "p_nn": p_nn,
        "pin": pin, "lam": lam, "lam_s": lam_s, "mu": mu, "mu_s": mu_s,
        "za": za, "zb": zb, "zl": zl,
        "c_star": c_star, "v0": v0, "U_tot": U_tot,
        "slope_lb": slope_lb, "n_dim_ids": n_dim_ids,
        "dim_marg_12": dim_marg_12, "dim_marg_mono": dim_marg_mono,
        "n_mono_sub": n_mono_sub,
        "Lam1": Lam1, "B1": B1, "delta_L": delta_L,
        "sum_h0": sum_h0, "h1": h_at(1, 0),
        "C_lin": C_lin, "eps_C_quad": eps * C_quad, "eta_tail": eta_tail,
        "max_qneg": max_qneg,
        "OM": OM, "n_ric": n_ric,
        "min_sl": min_sl, "min_sl_u": min_sl_u,
        "min_rel": min_rel, "min_rel_u": min_rel_u,
        "S_L_ub": S_L_ub, "Delta0": Delta0,
        "p_den": p_den, "p_dl": p_dl, "n_seed_v": n_seed_v, "Kv": Kv,
        "v_ints": v_ints, "n_poly_pts": exp_n_pts, "min_poly_sl": min_poly_sl,
        "tail_l1": tail_l1,
        "nf_orbs": nf_orbs, "ff_orbs": ff_orbs, "fs_orbs": fs_orbs,
        "box_hints": box_hints,
        "h_near": h_near,
    }


def build_box_inputs(geom: dict, info: dict):
    """Encode the exact integer-scaled header builder and Q0/Q1 box lines for verify_box."""
    z_den = info["z_den"]
    Z_arb = arb(z_den)
    p_den = info["p_den"]
    P_arb = arb(p_den)
    pmap = geom["pmap"]
    orb3_lk = geom["orb3_lk"]
    lam_map = geom["lam_map"]
    mu_map = geom["mu_map"]
    h_near = info["h_near"]
    v_ints = info["v_ints"]
    pen = info["pen"]
    pq = info["pq"]
    pqs = info["pqs"]
    p_nn = info["p_nn"]
    lam = info["lam"]
    lam_s = info["lam_s"]
    mu = info["mu"]
    mu_s = info["mu_s"]

    def hn_at(dx: int, dy: int) -> arb:
        ax = -dx if dx < 0 else dx
        ay = -dy if dy < 0 else dy
        return h_near[(ax, ay) if ax >= ay else (ay, ax)]

    # Pre-encode endpoint (p9_arb, p_shift, p_toks, ex_shift, ex_toks) so D4-rotated
    # near endpoints get identical shifts and bit-exact interval pairs for SpanCache.
    near_ep = {}
    for pt in NEAR3_PTS:
        p9 = [hn_at(pt[0] - RC[u][0], pt[1] - RC[u][1]) for u in range(9)]
        ps = choose_shift_arb(p9)
        ptoks = []
        for v in p9:
            lo, hi = enc_iv_arb(v, ps)
            ptoks.append(f"{lo} {hi}")
        ex9 = [arb(pen[pmap[pt][u]]) / Z_arb for u in range(9)]
        exs = choose_shift_arb(ex9)
        etoks = []
        for v in ex9:
            lo, hi = enc_iv_arb(v, exs)
            etoks.append(f"{lo} {hi}")
        near_ep[pt] = (p9, ps, " ".join(ptoks), exs, " ".join(etoks))

    far_ep = []
    for vi, row in enumerate(v_ints):
        p9 = [arb(row[u]) / P_arb for u in range(9)]
        ps = choose_shift_arb(p9)
        ptoks = []
        for v in p9:
            lo, hi = enc_iv_arb(v, ps)
            ptoks.append(f"{lo} {hi}")
        ex9 = [
            arb(sum(lam[lam_map[u][j]] * row[j] for j in range(9))) / (Z_arb * P_arb)
            for u in range(9)
        ]
        exs = choose_shift_arb(ex9)
        etoks = []
        for v in ex9:
            lo, hi = enc_iv_arb(v, exs)
            etoks.append(f"{lo} {hi}")
        far_ep.append((p9, ps, " ".join(ptoks), exs, " ".join(etoks)))

    star_ex9 = [arb(lam_s[U_ORB[u]]) / Z_arb for u in range(9)]
    star_exs = choose_shift_arb(star_ex9)
    star_etoks = " ".join(f"{lo} {hi}" for lo, hi in (enc_iv_arb(v, star_exs) for v in star_ex9))
    star_ep = ([arb(1)] * 9, 0, " ".join(["1 1"] * 9), star_exs, star_etoks)

    def get_ep(pt, vi):
        if pt is not None:
            return pt[0], pt[1], near_ep[pt]
        if vi == -2:
            return 127, 0, star_ep
        return 127, 1, far_ep[vi]

    box_hints = info["box_hints"]

    def fmt_one(bid, qs, xc, yc, xvi, yvi, ni):
        xpr, xpc, (p9, ps, pstr, exs, exstr) = get_ep(xc, xvi)
        ypr, ypc, (q9, qsh, qstr, eys, eystr) = get_ep(yc, yvi)
        r0 = arb(0)
        if qs == 0:
            xs_ = xvi == -2
            ys_ = yvi == -2
            xp_ = xc is not None
            yp_ = yc is not None
            require(not (xs_ and ys_), "Q0(*,*) is forbidden")
            if xp_ and yp_:
                require(ni >= 0, "missing p_nn index for near-near pair")
                r0 = arb(p_nn[ni]) / Z_arb
            elif xp_ and ys_:
                r0 = arb(pqs[orb3_lk[xc]]) / Z_arb
            elif yp_ and xs_:
                r0 = arb(pqs[orb3_lk[yc]]) / Z_arb
            elif xp_:
                for u in range(9):
                    qv = pq[pmap[xc][u]]
                    if qv != 0:
                        r0 += (arb(qv) / Z_arb) * q9[u]
            elif yp_:
                for u in range(9):
                    qv = pq[pmap[yc][u]]
                    if qv != 0:
                        r0 += (arb(qv) / Z_arb) * p9[u]
            elif ys_:
                for j in range(9):
                    mv = mu_s[U_ORB[j]]
                    if mv != 0:
                        r0 += (arb(mv) / Z_arb) * p9[j]
            elif xs_:
                for j in range(9):
                    mv = mu_s[U_ORB[j]]
                    if mv != 0:
                        r0 += (arb(mv) / Z_arb) * q9[j]
            else:
                for j in range(9):
                    for i in range(9):
                        mv = mu[mu_map[j][i]]
                        if mv != 0:
                            r0 += (arb(mv) / Z_arb) * p9[j] * q9[i]
        r0s = choose_shift_arb((r0,))
        r0_lo, r0_hi = enc_iv_arb(r0, r0s)
        hint = box_hints[bid]
        return (
            f"{bid} {qs} {xpr} {xpc} {ypr} {ypc} {ps} {qsh} {exs} {eys} {r0s} {hint} "
            f"{pstr} {qstr} {exstr} {eystr} {r0_lo} {r0_hi}\n"
        )

    lines_q0 = []
    lines_q1 = []
    bid = 0

    def add_pair_spec(xc, yc, xvi, yvi, ni, both_q=True):
        nonlocal bid
        lines_q1.append(fmt_one(bid, 1, xc, yc, xvi, yvi, ni))
        bid += 1
        if both_q:
            lines_q0.append(fmt_one(bid, 0, xc, yc, xvi, yvi, ni))
            bid += 1

    for ni, (x, y) in enumerate(geom["nn_list"]):
        add_pair_spec(x, y, -1, -1, ni)
    for x, vi in info["nf_orbs"]:
        add_pair_spec(x, None, -1, vi, -1)
    for vi, vj in info["ff_orbs"]:
        add_pair_spec(None, None, vi, vj, -1)
    for x in ORBS3:
        add_pair_spec(x, None, -1, -2, -1)
    for vi in info["fs_orbs"]:
        add_pair_spec(None, None, vi, -2, -1)
    add_pair_spec(None, None, -2, -2, -1, both_q=False)
    n_total = bid
    require(n_total == len(box_hints), "box_hints count mismatch")

    h_in = [h_near[k] for k in IN_KEYS]
    h_shift = choose_shift_arb([info["c_star"], info["v0"]] + h_in)
    hdr_tail = []
    for v in [info["c_star"], info["v0"]] + h_in:
        lo, hi = enc_iv_arb(v, h_shift)
        hdr_tail.append(f"{lo} {hi}")
    for key in ("eta", "ds", "pin", "za", "zb", "zl"):
        hdr_tail.extend(str(v) for v in info[key])
    hdr_tail_str = " ".join(hdr_tail)

    def make_header(cnt: int) -> str:
        return f"PC90655_V2 {z_den} {h_shift} {cnt} {hdr_tail_str}\n"

    return make_header, lines_q0, lines_q1, n_total


def verify_boxes(pkg_dir: str, geom: dict, info: dict, jobs: int) -> dict:
    """Compile verify_box.cpp in a temp dir, run --selftest, and certify all box orbits."""
    make_header, lines_q0, lines_q1, n_total = build_box_inputs(geom, info)

    # Balance Q0 (mostly r=6, heavier) and Q1 across workers while keeping Q-sectors grouped
    # so SpanCache is built at most once per sector per worker.
    if jobs == 1:
        shards = [lines_q0 + lines_q1]
    elif jobs == 2:
        split = (4 * len(lines_q0)) // 5
        shards = [lines_q0[:split], lines_q1 + lines_q0[split:]]
    else:
        j0 = max(1, min(jobs - 1, (2 * jobs) // 3))
        j1 = jobs - j0
        shards = [lines_q0[i::j0] for i in range(j0)] + [lines_q1[i::j1] for i in range(j1)]
        shards = [s for s in shards if s]

    cpp_src = os.path.join(pkg_dir, "verify_box.cpp")
    with tempfile.TemporaryDirectory(prefix="pc90655_verify_") as tmpd:
        exe = os.path.join(tmpd, "verify_box")
        cmd = [
            "g++", "-O2", "-std=c++17", "-Wall", "-Wextra", "-Werror",
            "-frounding-math", "-ffp-contract=off", "-mno-fma",
            "-mfpmath=sse", "-msse2", "-fno-tree-vectorize",
            f"-I{pkg_dir}", cpp_src, "-o", exe,
        ]
        comp = subprocess.run(cmd, capture_output=True, text=True)
        require(comp.returncode == 0, f"g++ compilation failed: {comp.stderr.strip()}")

        st = subprocess.run([exe, "--selftest"], capture_output=True, text=True)
        require(st.returncode == 0 and st.stderr == "", f"verify_box --selftest failed (rc={st.returncode})")
        st_lines = st.stdout.splitlines()
        require(len(st_lines) == 1, "unexpected selftest line count")
        st_line = st_lines[0]
        stm = SELFTEST_RE.fullmatch(st_line)
        require(stm is not None, f"bad selftest output: {st_line}")
        req_gt(aq(1, 3), hex_to_arb(stm.group(1)), "selftest 1/3 lo")
        req_gt(hex_to_arb(stm.group(2)), aq(1, 3), "selftest 1/3 hi")
        req_gt(hex_to_arb(stm.group(3)), arb(0), "selftest margin <= 0")
        req_ge(hex_to_arb(stm.group(4)), arb(0), "selftest err < 0")

        procs = []
        out_paths = []
        err_paths = []
        handles = []
        try:
            for si, sh in enumerate(shards):
                in_p = os.path.join(tmpd, f"in_{si}.txt")
                out_p = os.path.join(tmpd, f"out_{si}.txt")
                err_p = os.path.join(tmpd, f"err_{si}.txt")
                with open(in_p, "w", encoding="ascii") as fh:
                    fh.write(make_header(len(sh)))
                    fh.writelines(sh)
                fin = open(in_p, "rb")
                fout = open(out_p, "wb")
                ferr = open(err_p, "wb")
                handles.extend((fin, fout, ferr))
                procs.append(subprocess.Popen([exe], stdin=fin, stdout=fout, stderr=ferr))
                out_paths.append(out_p)
                err_paths.append(err_p)
            rcs = [p.wait() for p in procs]
        finally:
            for p in procs:
                if p.poll() is None:
                    p.terminate()
            for p in procs:
                try:
                    p.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    p.kill()
                    p.wait()
            for h in handles:
                h.close()

        results = {}
        for si, (rc, out_p, err_p) in enumerate(zip(rcs, out_paths, err_paths)):
            with open(err_p, "r", encoding="utf-8", errors="replace") as fh:
                et = fh.read()
            with open(out_p, "r", encoding="ascii") as fh:
                lines = fh.read().splitlines()
            if rc != 0:
                bad = [ln for ln in lines if "FAIL" in ln][:5]
                raise VerifyError(f"worker {si} exited {rc}; fails={bad}; stderr={et}")
            require(et == "", f"worker {si} unexpected stderr: {et}")
            for ln in lines:
                m = BOX_OK_RE.fullmatch(ln)
                require(m is not None, f"malformed worker output line: {ln}")
                rid = int(m.group(1), 10)
                require(0 <= rid < n_total and rid not in results, f"bad/duplicate box id {rid}")
                results[rid] = (
                    m.group(2), m.group(3), m.group(4),
                    int(m.group(5), 10), int(m.group(6), 10), int(m.group(7), 10),
                    int(m.group(8), 10),
                )

    require(len(results) == n_total, f"expected {n_total} boxes, got {len(results)}")
    min_marg = None
    min_marg_id = -1
    max_err = arb(0)
    min_brat = None
    max_n0 = 0
    tot_pit = 0
    n_split = 0
    n_r6 = 0
    for rid in range(n_total):
        mh, eh, bh, n0, _n1, pit, kind = results[rid]
        if kind & 1:
            n_split += 1
        if kind & 2:
            require(rid % 2 == 1, f"unexpected Q0_r6 flag on Q1 box {rid}")
            n_r6 += 1
        mv = hex_to_arb(mh)
        ev = hex_to_arb(eh)
        bv = hex_to_arb(bh)
        req_gt(mv, arb(0), f"box {rid} margin <= 0")
        req_ge(ev, arb(0), f"box {rid} err < 0")
        req_gt(bv, arb(0), f"box {rid} barta ratio <= 0")
        if min_marg is None or mv < min_marg:
            min_marg = mv
            min_marg_id = rid
        if ev > max_err:
            max_err = ev
        if min_brat is None or bv < min_brat:
            min_brat = bv
        if n0 > max_n0:
            max_n0 = n0
        tot_pit += pit

    return {
        "selftest": st_line,
        "n_total": n_total,
        "n_q0": len(lines_q0),
        "n_q1": len(lines_q1),
        "min_marg": min_marg,
        "min_marg_id": min_marg_id,
        "max_err": max_err,
        "min_brat": min_brat,
        "max_n0": max_n0,
        "tot_pit": tot_pit,
        "n_split": n_split,
        "n_r6": n_r6,
    }


def parse_pos_int(name: str, lo: int, hi: int):
    def _fn(s: str) -> int:
        if POS_INT_RE.fullmatch(s) is None:
            raise argparse.ArgumentTypeError(f"{name} must be a canonical positive ASCII integer")
        v = int(s, 10)
        if not (lo <= v <= hi):
            raise argparse.ArgumentTypeError(f"{name} must be in [{lo}, {hi}]")
        return v
    return _fn


def main() -> int:
    pkg_dir = os.path.dirname(os.path.abspath(__file__))
    parser = StrictArgumentParser(
        description="Certified verifier for PC-90655 (U >= 12 t, even L >= L_0).",
        allow_abbrev=False,
    )
    parser.add_argument("--jobs", type=parse_pos_int("--jobs", 1, 64), default=2)
    parser.add_argument("--prec", type=parse_pos_int("--prec", 128, 1024), default=192)
    parser.add_argument(
        "certificate",
        nargs="?",
        default=os.path.join(pkg_dir, "certificate.json"),
    )
    args = parser.parse_args()

    t0 = time.monotonic_ns()
    try:
        ctx.threads = 1
        ctx.prec = args.prec
        data = load_strict_json(args.certificate)
        geom = build_geometry()
        info = verify_analytic(data, geom)
        t1 = time.monotonic_ns()
        binfo = verify_boxes(pkg_dir, geom, info, args.jobs)
        t2 = time.monotonic_ns()
    except Exception as exc:
        print(f"FAIL: {exc}")
        print("NOT VERIFIED")
        return 1

    print(f"Certificate: {os.path.basename(args.certificate)}")
    print(
        f"Parameters: U0 = 12/1, L0 = {info['L0']}, R = {info['R']}, R0 = {info['R0']}, "
        f"scale_bits = {info['scale_bits']}, eps = {info['eps_num']}/{info['eps_den']}, "
        f"v_dim = {info['v_dim_num']}/{info['v_dim_den']}, prec = {args.prec} bits"
    )
    print(f"c_*(12)          = {info['c_star'].str(15)}")
    print(f"U_tot(12)        = {info['U_tot'].str(15)}")
    print(
        f"Dimer 2-site IDs = {info['n_dim_ids']} exact; "
        f"marg@12 >= {info['dim_marg_12'].str(10)}; "
        f"mono({info['n_mono_sub']} sub, [12, 12.2]) >= {info['dim_marg_mono'].str(10)}"
    )
    print(f"h_1 = h(1,0)     = {info['h1'].str(15)}")
    print(f"||h_0||_1        = {info['sum_h0'].str(15)}")
    print(f"Lambda_1         = {info['Lam1'].str(15)}")
    print(f"B_1              = {info['B1'].str(15)}")
    print(f"delta_L (L>=L0)  = {info['delta_L'].str(12)}")
    print(f"C_lin            = {info['C_lin'].str(15)}")
    print(f"eps * C_quad     = {info['eps_C_quad'].str(12)}")
    print(f"eta (tail)       = {info['eta_tail'].str(15)}")
    print(f"max q_neg        = {info['max_qneg'].str(12)}")
    print(
        f"Riccati octant   = {info['n_ric']} sites (0 < |u|_inf <= {info['OM']}); "
        f"min_slack = {info['min_sl'].str(10)} at {info['min_sl_u']}; "
        f"min_rel = {info['min_rel'].str(10)} at {info['min_rel_u']}"
    )
    print(
        f"Polytope         = Kv={info['Kv']} ({info['n_seed_v']}+16), "
        f"delta={info['p_dl']}/{info['p_den']}, {info['n_poly_pts']} octant pts; "
        f"tail_l1 = {info['tail_l1'].str(10)}; min_slack = {info['min_poly_sl'].str(10)}"
    )
    print(f"S_L upper bound  = {info['S_L_ub'].str(15)}")
    print(
        f"Delta_0          = {info['Delta0'].str(15)} "
        f"(claimed >= {info['gap_num']}/{info['gap_den']}: True)"
    )
    print(
        f"Slope lb         = {info['slope_lb'].str(12)} "
        f"(claimed >= {info['slope_num']}/{info['slope_den']}: True)"
    )
    print(f"C++ selftest     = {binfo['selftest']}")
    print(
        f"Boxes certified  = {binfo['n_total']} (Q1={binfo['n_q1']}, Q0={binfo['n_q0']}, "
        f"B_split={binfo['n_split']}, Q0_r6={binfo['n_r6']}); "
        f"min_marg = {binfo['min_marg'].str(10)} (id={binfo['min_marg_id']}); "
        f"max_err = {binfo['max_err'].str(10)}; min_brat = {binfo['min_brat'].str(10)}; "
        f"max_n0 = {binfo['max_n0']}; total_pcg_it = {binfo['tot_pit']}"
    )
    print(f"Elapsed time     = {fmt_ns(t2 - t0)} (analytic {fmt_ns(t1 - t0)}, boxes {fmt_ns(t2 - t1)})")
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
