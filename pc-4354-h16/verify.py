#!/usr/bin/env python3
"""Certified verifier for the volume-uniform charge gap and incompressibility of
the half-filled 2D square-lattice Fermi-Hubbard model (uniform real hopping
t_ij = t > 0, B = 0, mu = U/2, L >= 4, all |q| <= L^2).

Uses exclusively:
  - exact integer arithmetic (Python int, flint.fmpz_poly) and certified
    arbitrary-precision ball arithmetic (flint.arb) in Python (zero IEEE-754
    floating-point operations in this script);
  - standalone C++17 FE_UPWARD directed-rounding interval verifiers
    (verify_box.cpp and verify_car.cpp, with iv.hpp and schur_cert.hpp),
    paired with an exact pure-integer 2-limb Gram kernel (gram_i64.cpp) and
    strictly untrusted PCG/Cholesky hint routines (hint_fast.cpp), compiled
    into a temporary directory outside the package directory (zero writes
    inside the package directory), for the 3x3 subpath box PSD checks and the
    exact CAR-bath K_{1,4}(lambda) vacancy checks.

Usage:
    python3 verify.py [--jobs N] [--prec BITS] [cert.json ...]
"""

import argparse
from collections import defaultdict
import json
import os
import re
import stat
import subprocess
import sys
import tempfile

from flint import arb, ctx, fmpz_poly

MAX_I53 = (1 << 53) - 1
MAX_CERT_BYTES = 64 * 1024 * 1024
POS_INT_RE = re.compile(r"[1-9][0-9]*\Z")
CANON_INT_RE = re.compile(r"(?:0|-?[1-9][0-9]*)\Z")
NAME_RE = re.compile(r"[A-Za-z0-9_]{1,32}\Z")
HEX16_RE = re.compile(r"[0-9a-f]{16}\Z")
SELFTEST_RE = re.compile(
    r"SELFTEST OK ([0-9a-f]{16}) ([0-9a-f]{16}) ([0-9a-f]{16}) ([0-9a-f]{16})\Z"
)
CAR_SELFTEST_RE = re.compile(
    r"CAR_SELFTEST OK ([0-9a-f]{16}) ([0-9a-f]{16})\Z"
)
BOX_OK_RE = re.compile(
    r"BOX (0|[1-9][0-9]*) OK ([0-9a-f]{16}) ([0-9a-f]{16}) ([0-9a-f]{16}) "
    r"(0|[1-9][0-9]*) (0|[1-9][0-9]*) (0|[1-9][0-9]*) ([0-46])\Z"
)
CAR_OK_RE = re.compile(
    r"CAR (0|[1-9][0-9]*) OK ([0-9a-f]{16}) ([0-9a-f]{16}) "
    r"([0-4]) (0|[1-9][0-9]*) (0|[1-9][0-9]*)\Z"
)
D4_CYC = (
    (0, 1, 2, 3), (1, 2, 3, 0), (2, 3, 0, 1), (3, 0, 1, 2),
    (0, 3, 2, 1), (3, 2, 1, 0), (2, 1, 0, 3), (1, 0, 3, 2),
)

# Hardcoded headline theorem claims: tuple of
# (name, even_only, U_num, U_den, gap_num, gap_den, slope_num, slope_den).
# Populated when freezing the release certificate; enforced unless --allow-custom-claims.
EXPECTED_L0 = 4
EXPECTED_CLAIMS = (
    ("T1", 1, 119, 10, 25, 100, 463, 1000),
    ("T2", 1, 12, 1, 51, 100, 460, 1000),
    ("T3", 0, 12, 1, 21, 100, 474, 1000),
)
DEFAULT_CERTS = ("cert_t1.json", "cert_t2.json", "cert_t3.json")
K2_KEYS = ((1, 1), (2, 0), (2, 1), (2, 2))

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
    "L0",
    "U_box_num", "U_box_den",
    "v_dim_num", "v_dim_den",
    "theta_num", "theta_den",
    "theta0_num", "theta0_den",
    "d2_num", "d2_den",
    "dv2_cap_num", "dv2_cap_den",
    "lam_cap_num", "lam_cap_den",
    "R0", "scale_bits",
    "eps_num", "eps_den",
    "z_den",
    "eta", "ds", "pen", "pq", "pqs", "p_nn", "pin",
    "lam", "lam_s", "mu", "mu_s", "za", "zb", "zl",
    "poly_denom", "poly_delta", "n_seed_v", "v_ints",
    "poly_w_den",
    "box_hints",
    "profiles",
    "theorems",
))
PROFILE_KEYS = frozenset(("R", "h0_octant", "poly_weights"))
THEOREM_KEYS = frozenset((
    "name", "profile_idx", "even_only",
    "U_num", "U_den",
    "th0_num", "th0_den", "ph_num", "ph_den", "al_num", "al_den",
    "gap_claim_num", "gap_claim_den",
    "slope_claim_num", "slope_claim_den",
    "car",
))
CAR_KEYS = frozenset((
    "w_den", "w",
    "cu_num", "cu_den", "ku_num", "ku_den", "cj_num", "cj_den",
    "lam_den", "lam_max_num",
    "delta1_num", "delta1_den",
    "star_tier", "tail_tier", "tiers",
    "near",
))
CAR_NEAR_KEYS = frozenset((
    "w_den", "w",
    "cu_num", "cu_den", "ku_num", "ku_den", "cj_num", "cj_den",
    "lam_den", "lam_max_num",
    "star_tier", "tail_tier", "tiers",
))
TIER_KEYS = frozenset(("lam", "kap_num", "kap_den", "v_num", "v_den"))


class VerifyError(RuntimeError):
    """Raised on any failed verification check or malformed input."""


class StrictArgumentParser(argparse.ArgumentParser):
    """ArgumentParser that always prints NOT VERIFIED and exits 2 on CLI errors."""

    def error(self, message: str):
        sys.stderr.write(f"CLI error: {_safe_ascii(message)}\n")
        print("NOT VERIFIED")
        raise SystemExit(2)


def _safe_ascii(s: str, limit: int = 512) -> str:
    """Escape control, newline, and non-ASCII characters onto one printable line."""
    esc = ascii(s)[1:-1]
    if len(esc) > limit:
        return esc[:limit] + "..."
    return esc


class StoreOnceAction(argparse.Action):
    """Reject duplicate occurrences of the same CLI option (exit 2)."""

    def __call__(self, parser, namespace, values, option_string=None):
        flag = f"_seen_{self.dest}"
        if getattr(namespace, flag, False):
            parser.error(f"duplicate option {option_string}")
        setattr(namespace, flag, True)
        setattr(namespace, self.dest, values)


class StoreTrueOnceAction(argparse.Action):
    """Reject duplicate occurrences of a boolean CLI flag (exit 2)."""

    def __init__(self, option_strings, dest, **kwargs):
        super().__init__(option_strings, dest, nargs=0, default=False, **kwargs)

    def __call__(self, parser, namespace, values, option_string=None):
        flag = f"_seen_{self.dest}"
        if getattr(namespace, flag, False):
            parser.error(f"duplicate option {option_string}")
        setattr(namespace, flag, True)
        setattr(namespace, self.dest, True)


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
        if len(s) > 20 or CANON_INT_RE.fullmatch(s) is None:
            raise VerifyError(f"non-canonical or oversized JSON integer: {s[:32]}")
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

    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    fd = os.open(path, flags)
    try:
        st_info = os.fstat(fd)
        require(stat.S_ISREG(st_info.st_mode), "certificate must be a regular file")
        require(st_info.st_size <= MAX_CERT_BYTES, "certificate exceeds 64 MiB limit")
    except BaseException:
        os.close(fd)
        raise
    with os.fdopen(fd, "rb") as fh:
        raw_b = fh.read(MAX_CERT_BYTES + 1)
    require(len(raw_b) <= MAX_CERT_BYTES, "certificate exceeds 64 MiB limit")
    require(b"\x00" not in raw_b, "NUL byte in certificate")
    raw = raw_b.decode("ascii", errors="strict")
    try:
        data = json.loads(
            raw,
            parse_float=reject_num,
            parse_constant=reject_num,
            parse_int=parse_int_strict,
            object_pairs_hook=no_dup_pairs,
        )
    except RecursionError as exc:
        raise VerifyError("excessive JSON nesting") from exc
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


def A4_arb(U: arb) -> arb:
    """Second-moment vacancy denominator A_4(U) = U/2 + sqrt(U^2/4 + 6), valid for all L >= 4."""
    return U / aq(2) + (U * U / aq(4) + aq(6)).sqrt()


def c_star_arb(U: arb) -> arb:
    A = A4_arb(U)
    return aq(2) / (A + (A * A + aq(16)).sqrt())


def check_dimer_v3(U: arb, th: arb, ph: arb, al: arb, v_need: arb) -> arb:
    """Certify E_0(R) - E_0(R u {a, b}) >= c_*(U)*(d_a + d_b + 1) + v_need for all
    0 <= d_b <= d_a <= 3 and 0 <= e_R <= min(3, d_a, d_b) (all integers L >= 4, even and odd).
    Returns minimum certified slack (-ub > 0)."""
    req_gt(al, arb(0), "dimer alpha must be positive")
    cs = c_star_arb(U)
    st = th.sin()
    eg = U * st * st - aq(2) * (aq(2) * th).sin()
    s2p = (aq(2) * ph).sin()
    cm = (th - ph).cos()
    sp = (th + ph).sin()
    w2_tab = (0, 3, 8, 15)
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
            for er in range(min(3, da, db) + 1):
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


def _verify_profile(
    prof: dict,
    pidx: int,
    core_oct,
    geom: dict,
    shared: dict,
) -> dict:
    """Validate one h_0 profile, its exact 2D self-convolution, tail sums, and polytope containment."""
    require(isinstance(prof, dict) and frozenset(prof.keys()) == PROFILE_KEYS,
            f"profile[{pidx}] key set mismatch")
    R = req_int(prof, "R")
    require(6 <= R <= 300, f"profile[{pidx}] invalid R")
    octant = prof["h0_octant"]
    require(isinstance(octant, list) and len(octant) == R + 1,
            f"profile[{pidx}] invalid h0_octant length")
    for x in range(R + 1):
        row = octant[x]
        require(isinstance(row, list) and len(row) == x + 1,
                f"profile[{pidx}] invalid h0_octant row {x}")
        for y in range(x + 1):
            require(is_i53(row[y]) and row[y] >= 0,
                    f"profile[{pidx}] invalid h0_octant[{x}][{y}]")
    require(octant[0][0] == 0, f"profile[{pidx}] h0_octant[0][0] must be 0")
    if core_oct is not None:
        for x in range(6):
            require(octant[x] == core_oct[x],
                    f"profile[{pidx}] differs from profile[0] on pinned core |u|_inf <= 5 (row {x})")

    def H0_at(x: int, y: int) -> int:
        ax = -x if x < 0 else x
        ay = -y if y < 0 else y
        if ax > R or ay > R:
            return 0
        if ay > ax:
            ax, ay = ay, ax
        return octant[ax][ay]

    S_arb = shared["S_arb"]
    Z_arb = shared["Z_arb"]
    ZS_arb = shared["ZS_arb"]
    R0 = shared["R0"]
    eps = shared["eps"]
    psi_tilde = shared["psi_tilde"]
    B1 = shared["B1"]
    Lam1 = shared["Lam1"]
    pmap = geom["pmap"]
    lam_map = geom["lam_map"]
    mu_map = geom["mu_map"]
    pq = shared["pq"]
    lam = shared["lam"]
    mu = shared["mu"]
    mu_s = shared["mu_s"]

    def h_at(x: int, y: int) -> arb:
        if x == 0 and y == 0:
            return arb(0)
        return arb(H0_at(x, y)) / S_arb + eps * psi_tilde(x, y)

    qin_int = defaultdict(int)
    for p in NEAR3_PTS:
        px, py = p
        for u in range(9):
            vq = pq[pmap[p][u]]
            if vq == 0:
                continue
            ux, uy = RC[u]
            for yx, yy in E3_PTS:
                if (yx == px and yy == py) or (yx == ux and yy == uy):
                    continue
                qin_int[(yx - px, yy - py)] += 2 * vq * H0_at(ux - yx, uy - yy)
    for u in range(9):
        ux, uy = RC[u]
        for j in range(9):
            vl = lam[lam_map[u][j]]
            if vl == 0:
                continue
            jx, jy = RC[j]
            for xx, xy in E3_PTS:
                if (xx == ux and xy == uy) or (xx == jx and xy == jy):
                    continue
                qin_int[(ux - xx, uy - xy)] += 2 * vl * H0_at(jx - xx, jy - xy)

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

    for tbl, nm, rmax in ((qin_int, "qin", 8), (alpha_int, "alpha", 5), (mu_t4, "mu_t4", 8)):
        for (vx, vy), val in list(tbl.items()):
            require(abs(vx) <= rmax and abs(vy) <= rmax, f"support overflow in {nm} at ({vx},{vy})")
            for gx, gy in d4_orbit_vec(abs(vx), abs(vy)):
                require(tbl.get((gx, gy), 0) == val, f"D4 asymmetry in {nm} at ({vx},{vy})")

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

    c_mu_lin = arb(0)
    for j in range(9):
        jx, jy = RC[j]
        for i in range(9):
            mv = mu[mu_map[j][i]]
            if mv == 0:
                continue
            dx = RC[i][0] - jx
            dy = RC[i][1] - jy
            ld = lam_tail_arb(dx * dx + dy * dy, R0)
            c_mu_lin += aq(2) * (arb(mv) / Z_arb) * ld * s_out_lam[j]
    C_lin = req_fin(aq(8) * Lam1 + shared["c_q_lam"] + c_mu_lin, "C_lin")

    s_mus_0_int = sum(mu_s[U_ORB[j]] * s_out_int[j] for j in range(9))
    S_L_ub = req_fin(
        arb(shared["s_base_int"]) / Z_arb
        + arb(s_mus_0_int) / ZS_arb
        + (arb(shared["s_mus_sum_int"]) / Z_arb) * eps * B1,
        "S_L_ub",
    )

    # Exact polytope containment for all d_inf(z, C_0) >= 4.
    p_den = shared["p_den"]
    w_den = shared["w_den"]
    n_seed_v = shared["n_seed_v"]
    v_ints = shared["v_ints"]
    dl_arb = shared["dl_arb"]
    pw_den_arb = arb(p_den * w_den)
    w_den_arb = arb(w_den)
    p_weights = prof["poly_weights"]
    exp_n_pts = sum(dx + 1 for dx in range(5, R + 2))
    require(isinstance(p_weights, list) and len(p_weights) == exp_n_pts,
            f"profile[{pidx}] poly_weights length mismatch")
    min_poly_sl = dl_arb - shared["tail_l1"]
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
            req_gt(psl, arb(0), f"profile[{pidx}] polytope failed at z=({zx},{zy}): {psl}")
            min_poly_sl = min_poly_sl.min(psl)

    return {
        "R": R, "W": W, "wc": wc, "octant": octant, "H0_at": H0_at, "h_at": h_at,
        "H_grid": H_grid, "HH": HH, "qin_int": qin_int,
        "alpha_items": alpha_items, "mu_t4": mu_t4,
        "sum_h0": sum_h0, "C_lin": C_lin, "S_L_ub": S_L_ub,
        "n_poly_pts": exp_n_pts, "min_poly_sl": min_poly_sl,
    }


def _verify_theorem(
    th: dict,
    tidx: int,
    profs: list,
    shared: dict,
    car_lines: list,
) -> dict:
    """Verify vacancy, dimer monotonicity, CAR tier dominance, Riccati, and gap for one theorem."""
    require(isinstance(th, dict) and frozenset(th.keys()) == THEOREM_KEYS,
            f"theorem[{tidx}] key set mismatch")
    name = th["name"]
    require(isinstance(name, str) and NAME_RE.fullmatch(name) is not None,
            f"theorem[{tidx}] invalid name")
    pidx = req_int(th, "profile_idx")
    require(0 <= pidx < len(profs), f"theorem[{tidx}] invalid profile_idx")
    even_only = req_int(th, "even_only")
    require(even_only in (0, 1), f"theorem[{tidx}] even_only must be 0 or 1")

    U_num = req_int(th, "U_num")
    U_den = req_int(th, "U_den")
    th0_num = req_int(th, "th0_num")
    th0_den = req_int(th, "th0_den")
    ph_num = req_int(th, "ph_num")
    ph_den = req_int(th, "ph_den")
    al_num = req_int(th, "al_num")
    al_den = req_int(th, "al_den")
    gap_num = req_int(th, "gap_claim_num")
    gap_den = req_int(th, "gap_claim_den")
    slope_num = req_int(th, "slope_claim_num")
    slope_den = req_int(th, "slope_claim_den")
    require(U_num > 0 and U_den > 0, f"{name}: U must be positive")
    require(U_num * shared["U_box_den"] >= shared["U_box_num"] * U_den,
            f"{name}: U < U_box")
    require(th0_den > 0 and ph_den > 0 and al_num > 0 and al_den > 0,
            f"{name}: invalid dimer params")
    require(gap_num > 0 and gap_den > 0 and slope_num > 0 and slope_den > 0,
            f"{name}: invalid claims")

    U0 = aq(U_num, U_den)
    v0 = shared["v0"]
    c_box = shared["c_box"]
    half_c_box = c_box / aq(2)
    th0 = aq(th0_num, th0_den)
    ph0 = aq(ph_num, ph_den)
    al0 = aq(al_num, al_den)
    gap_claim = aq(gap_num, gap_den)
    slope_claim = aq(slope_num, slope_den)

    A0 = A4_arb(U0)
    c_star = c_star_arb(U0)
    req_gt(c_star, arb(0), f"{name}: c_star > 0")
    req_gt(arb(1), c_star, f"{name}: c_star < 1")
    # Note: c_*(U) is strictly decreasing in U, so U0 >= U_box implies c_*(U0) <= c_*(U_box);
    # check explicitly when U0 > U_box (at U0 == U_box, c_star and c_box are the same exact value).
    if U_num * shared["U_box_den"] > shared["U_box_num"] * U_den:
        req_le(c_star, c_box, f"{name}: c_star(U0) > c_box")
    U_base = U0 + aq(8) * c_star
    four_c = aq(4) * c_star
    slope0_lb = aq(1, 2) - aq(4) / (A0 * A0)
    slope2_lb = aq(1) - aq(8) / (A0 * A0)
    req_gt(slope2_lb, arb(0), f"{name}: slope2_lb > 0")
    req_ge(slope0_lb, slope_claim, f"{name}: slope0_lb < slope_claim")

    dim_marg_0 = check_dimer_v3(U0, th0, ph0, al0, v0)
    n_mono_sub = 200
    dim_marg_mono = dim_marg_0
    for k in range(n_mono_sub):
        lo = U0 + aq(k, 1000)
        hi = U0 + aq(k + 1, 1000)
        v_need = v0 - slope2_lb * (lo - U0)
        if v_need <= arb(0):
            continue
        sl_k = check_dimer_v3(lo.union(hi), th0, ph0, al0, v_need)
        dim_marg_mono = dim_marg_mono.min(sl_k)
    req_ge(slope2_lb * aq(n_mono_sub, 1000), v0, f"{name}: dimer monotonicity tail failed")

    pf = profs[pidx]
    R = pf["R"]
    h_at = pf["h_at"]
    theta_num = shared["theta_num"]
    theta = shared["theta"]
    theta0_num = shared["theta0_num"]
    theta0 = shared["theta0"]
    dv2_cap = shared["dv2_cap"]
    lam_cap = shared["lam_cap"]
    Lam1 = shared["Lam1"]
    th_tail = theta / Lam1
    th0_tail = theta0 / Lam1

    car = th["car"]
    require(isinstance(car, dict), f"{name}: car must be a JSON object")
    dv_tbl = None
    has_near = False
    dv_star = arb(0)
    dv_tail = arb(0)
    dv_max = arb(0)
    n_tiers = 0
    n_tiers2 = 0
    gap_12 = arb(0)
    gap_drop = arb(0)
    dv_k2 = None
    min_drop_sl = None
    slope_eff_lb = slope0_lb

    def upd_drop(sl_d: arb) -> None:
        nonlocal min_drop_sl
        min_drop_sl = sl_d if min_drop_sl is None else min_drop_sl.min(sl_d)

    # Whenever theta0 > 0, verify min(theta0 * r(v, e), lam_cap) >= 0.5 * c_box
    # for all v in (Z^2 \ {0}) U {*} and all unit e with v + e != 0 (covering
    # S_pe2 blocked hops into B_p even when car is empty; S_nn uses 0.5 * c_box directly).
    if theta0_num > 0:
        req_ge(lam_cap - half_c_box, arb(0), f"{name}: lam_cap < c_box/2")
        req_ge(theta0 - half_c_box, arb(0), f"{name}: theta0 < c_box/2")
        sl_t0 = th0_tail - half_c_box
        req_ge(sl_t0, arb(0), f"{name}: theta0/Lam1 < c_box/2")
        upd_drop(sl_t0)
        for ux in range(1, R + 2):
            for uy in range(0, ux + 1):
                hc = h_at(ux, uy)
                req_gt(hc, arb(0), f"{name}: h <= 0 at ({ux},{uy})")
                for nx, ny in ((ux + 1, uy), (ux, uy + 1), (ux - 1, uy), (ux, uy - 1)):
                    if nx == 0 and ny == 0:
                        continue
                    sl_d = theta0 * (h_at(nx, ny) / hc) - half_c_box
                    req_ge(sl_d, arb(0), f"{name}: theta0 c_box/2 cover failed at ({ux},{uy})->({nx},{ny})")
                    upd_drop(sl_d)

    def parse_car_block(blk: dict, lbl: str, d1_num: int, d1_den: int):
        w_den = req_int(blk, "w_den")
        w_vec = req_int_list(blk, "w", 6)
        cu_num = req_int(blk, "cu_num"); cu_den = req_int(blk, "cu_den")
        ku_num = req_int(blk, "ku_num"); ku_den = req_int(blk, "ku_den")
        cj_num = req_int(blk, "cj_num"); cj_den = req_int(blk, "cj_den")
        lam_den = req_int(blk, "lam_den")
        lam_max_num = req_int(blk, "lam_max_num")
        star_ti = req_int(blk, "star_tier")
        tail_ti = req_int(blk, "tail_tier")
        require(w_den > 0 and cu_num >= 0 and cu_den > 0 and ku_num >= 0 and ku_den > 0,
                f"{name}: invalid {lbl} w/cu/ku")
        require(cj_num >= 0 and cj_den > 0 and lam_den > 0 and lam_max_num >= 0,
                f"{name}: invalid {lbl} cj/lam")
        tiers_raw = blk["tiers"]
        require(isinstance(tiers_raw, list) and 1 <= len(tiers_raw) <= 32,
                f"{name}: invalid {lbl} tiers count")
        nt = len(tiers_raw)
        require(0 <= star_ti < nt and 0 <= tail_ti < nt,
                f"{name}: invalid {lbl} star_tier or tail_tier")
        out_tiers = []
        star_lv_i = None
        prev_vp = None
        prev_vq = None
        w_str = " ".join(str(x) for x in w_vec)
        for ti, tr in enumerate(tiers_raw):
            require(isinstance(tr, dict) and frozenset(tr.keys()) == TIER_KEYS,
                    f"{name}: {lbl}.tier[{ti}] key set mismatch")
            lv_i = req_int_list(tr, "lam", 4, nonneg=True)
            for lj in lv_i:
                require(lj <= lam_max_num, f"{name}: {lbl}.tier[{ti}] lam exceeds lam_max")
            kn = req_int(tr, "kap_num"); kd = req_int(tr, "kap_den")
            vn = req_int(tr, "v_num"); vd = req_int(tr, "v_den")
            require(kn >= 0 and kd > 0 and vn > 0 and vd > 0, f"{name}: invalid {lbl}.tier[{ti}] kap/v")
            if prev_vp is not None:
                require(vn * prev_vq <= prev_vp * vd, f"{name}: {lbl} tiers must be non-increasing in v")
            prev_vp, prev_vq = vn, vd
            # Exact integer check: kap_a - ku * delta1 >= 0 (shared delta1).
            require(kn * ku_den * d1_den >= kd * ku_num * d1_num,
                    f"{name}: {lbl}.tier[{ti}] kap - ku * delta1 < 0")
            dv_a = req_fin(aq(vn, vd) - four_c, f"{name}: {lbl} dv_a")
            req_ge(dv_a, arb(0), f"{name}: {lbl}.tier[{ti}] v < 4 * c_star(U0)")
            lv_a = tuple(aq(lj, lam_den) for lj in lv_i)
            if ti == star_ti:
                star_lv_i = tuple(lv_i)
            out_tiers.append((lv_a, dv_a))
            cid = len(car_lines)
            car_lines.append(
                f"{cid} {U_num} {U_den} {w_den} {w_str} "
                f"{lam_den} {lv_i[0]} {lv_i[1]} {lv_i[2]} {lv_i[3]} "
                f"{kn} {kd} {vn} {vd} {cu_num} {cu_den} {ku_num} {ku_den} "
                f"{cj_num} {cj_den} 2\n"
            )
        require(star_lv_i is not None, f"{name}: missing {lbl} star_tier")
        return (out_tiers, star_ti, tail_ti, star_lv_i,
                aq(cu_num, cu_den), (cj_num, cj_den), (lam_max_num, lam_den))

    def match_tier(tlist, trv, mn_drop=None):
        for lv_a, dv_a in tlist:
            dsl = None
            if mn_drop is not None:
                dsl = mn_drop - (dv_a + half_c_box)
                if not (dsl >= arb(0)):
                    continue
            for pm in D4_CYC:
                if (trv[0] >= lv_a[pm[0]] and trv[1] >= lv_a[pm[1]]
                        and trv[2] >= lv_a[pm[2]] and trv[3] >= lv_a[pm[3]]):
                    return dv_a, dsl
        return None

    if len(car) == 0:
        # Unboosted theorem (dv = 0 everywhere; valid for even and odd L >= 4).
        # If boxes were certified with theta > 0 (and theta0 == 0), eligible r=1 blocked hops
        # to B_p still cover 0.5 * c_box whenever theta * min_e r(v, e) >= 0.5 * c_box.
        if theta_num > 0 and theta0_num == 0:
            req_ge(theta, half_c_box, f"{name}: theta < c_box/2")
            req_ge(th_tail, half_c_box, f"{name}: theta/Lam1 < c_box/2")
            upd_drop(th_tail - half_c_box)
            for ux in range(3, R + 2):
                for uy in range(0, ux + 1):
                    hc = h_at(ux, uy)
                    req_gt(hc, arb(0), f"{name}: h <= 0")
                    for nx, ny in ((ux + 1, uy), (ux, uy + 1), (ux - 1, uy), (ux, uy - 1)):
                        sl_d = theta * (h_at(nx, ny) / hc) - half_c_box
                        req_ge(sl_d, arb(0), f"{name}: d1=1 drop failed at ({ux},{uy})")
                        upd_drop(sl_d)
    else:
        require(even_only == 1, f"{name}: CAR/SQT boost requires even_only == 1")
        require(theta_num > 0, f"{name}: CAR boost requires theta > 0")
        require(frozenset(car.keys()) == CAR_KEYS, f"{name}: car key set mismatch")
        d1_num = req_int(car, "delta1_num"); d1_den = req_int(car, "delta1_den")
        require(d1_num > 0 and d1_den > 0, f"{name}: invalid car delta1")
        delta1 = aq(d1_num, d1_den)

        tiers, star_ti, tail_ti, star_lv_i1, cu1, cj1, lm1 = parse_car_block(car, "car", d1_num, d1_den)
        n_tiers = len(tiers)
        slope_car = aq(1, 2) - cu1
        req_ge(slope_car, slope_claim, f"{name}: 1/2 - C_U < slope_claim")
        slope_eff_lb = slope0_lb.min(slope_car)
        cj_list = [cj1]
        lm_list = [lm1]
        dv_max = tiers[0][1]

        near = car["near"]
        require(isinstance(near, dict), f"{name}: car.near must be a JSON object")
        tiers2 = None
        dv_star2 = arb(0)
        dv_tail2 = arb(0)
        if len(near) > 0:
            require(theta0_num > 0, f"{name}: car.near requires theta0 > 0")
            require(frozenset(near.keys()) == CAR_NEAR_KEYS, f"{name}: car.near key set mismatch")
            has_near = True
            tiers2, star_ti2, tail_ti2, star_lv_i2, cu2, cj2, lm2 = parse_car_block(near, "car.near", d1_num, d1_den)
            n_tiers2 = len(tiers2)
            slope_car2 = aq(1, 2) - cu2
            req_ge(slope_car2, slope_claim, f"{name}: 1/2 - C_U2 < slope_claim")
            slope_eff_lb = slope_eff_lb.min(slope_car2)
            cj_list.append(cj2)
            lm_list.append(lm2)
            # Exact integer check: lam_cap >= car.near.lam_max; and dv2_cap >= max car.near dv.
            require(
                shared["lam_cap_num"] * lm2[1] >= shared["lam_cap_den"] * lm2[0],
                f"{name}: box lam_cap < car.near lam_max",
            )
            req_ge(dv2_cap, tiers2[0][1], f"{name}: box dv2_cap < max car.near dv")
            dv_max = dv_max.max(tiers2[0][1])
            _lv_star2, dv_star2 = tiers2[star_ti2]
            for lj_i in star_lv_i2:
                require(lj_i * shared["theta0_den"] <= theta0_num * lm2[1],
                        f"{name}: car.near star_tier lam > theta0")
            lv_tail2, dv_tail2 = tiers2[tail_ti2]
            for lj in lv_tail2:
                req_le(lj, th0_tail, f"{name}: car.near tail_tier lam > theta0/Lam1")

        # Exact integer check: d2 >= 0.5 * max(C_j) * max(lam_max) (all pairs, any fill order).
        for cjn, cjd in cj_list:
            for lmn, lmd in lm_list:
                require(
                    2 * shared["d2_num"] * cjd * lmd >= shared["d2_den"] * cjn * lmn,
                    f"{name}: box d2 < 0.5 * C_j * lam_max",
                )

        req_ge((slope0_lb - slope_claim) * delta1, dv_max,
               f"{name}: (slope0 - slope_claim) * delta1 < dv_max")
        req_ge(aq(2) * slope0_lb * delta1, v0,
               f"{name}: 2 * slope0 * delta1 < v0")
        slope_eff_lb = req_fin(slope_eff_lb.min(slope0_lb - dv_max / delta1),
                               f"{name}: slope_eff_lb")

        # Boundary edge v = * (r(*, e) = 1) and tail |v|_inf >= R + 2 (r(v, e) >= 1 / Lam1).
        _lv_star, dv_star = tiers[star_ti]
        for lj_i in star_lv_i1:
            require(lj_i * shared["theta_den"] <= theta_num * lm1[1],
                    f"{name}: star_tier lam > theta")
        sl_st = theta - (dv_star + half_c_box)
        req_ge(sl_st, arb(0), f"{name}: star_tier d1=1 drop failed")
        upd_drop(sl_st)

        lv_tail, dv_tail = tiers[tail_ti]
        for lj in lv_tail:
            req_le(lj, th_tail, f"{name}: tail_tier lam > theta/Lam1")
        sl_tl = th_tail - (dv_tail + half_c_box)
        req_ge(sl_tl, arb(0), f"{name}: tail_tier d1=1 drop failed")
        upd_drop(sl_tl)

        if has_near:
            gap_12 = arb(0).max(dv_star - dv_star2).max(dv_tail - dv_tail2)
            gap_drop = (
                arb(0)
                .max(dv_star - (theta0.min(lam_cap) - half_c_box))
                .max(dv_tail - (th0_tail.min(lam_cap) - half_c_box))
            )

        # Assign highest-v_a matching tier (up to D_4 on cyclic neighbors) for 3 <= ux <= R + 1.
        dv_tbl = {}
        for ux in range(3, R + 2):
            for uy in range(0, ux + 1):
                hc = h_at(ux, uy)
                req_gt(hc, arb(0), f"{name}: h <= 0 at ({ux},{uy})")
                rv = (
                    h_at(ux + 1, uy) / hc,
                    h_at(ux, uy + 1) / hc,
                    h_at(ux - 1, uy) / hc,
                    h_at(ux, uy - 1) / hc,
                )
                mn_r = rv[0].min(rv[1]).min(rv[2]).min(rv[3])
                trv = (theta * rv[0], theta * rv[1], theta * rv[2], theta * rv[3])
                picked = match_tier(tiers, trv, theta * mn_r)
                require(picked is not None, f"{name}: no CAR tier matches ({ux},{uy})")
                dv1, dsl1 = picked
                dv_tbl[(ux, uy)] = dv1
                upd_drop(dsl1)
                if has_near:
                    trv2 = (theta0 * rv[0], theta0 * rv[1], theta0 * rv[2], theta0 * rv[3])
                    p2 = match_tier(tiers2, trv2)
                    require(p2 is not None, f"{name}: no car.near tier matches ({ux},{uy})")
                    dv2 = p2[0]
                    gap_12 = gap_12.max(dv1 - dv2)
                    gap_drop = gap_drop.max(dv1 - ((theta0 * mn_r).min(lam_cap) - half_c_box))

        if has_near:
            req_fin(gap_12, f"{name}: gap_12")
            req_fin(gap_drop, f"{name}: gap_drop")
            dv_k2 = {}
            for ux, uy in K2_KEYS:
                hc = h_at(ux, uy)
                req_gt(hc, arb(0), f"{name}: h <= 0 at ({ux},{uy})")
                rv = (
                    h_at(ux + 1, uy) / hc,
                    h_at(ux, uy + 1) / hc,
                    h_at(ux - 1, uy) / hc,
                    h_at(ux, uy - 1) / hc,
                )
                mn_r = rv[0].min(rv[1]).min(rv[2]).min(rv[3])
                trv2 = (theta0 * rv[0], theta0 * rv[1], theta0 * rv[2], theta0 * rv[3])
                p2 = match_tier(tiers2, trv2)
                require(p2 is not None, f"{name}: no car.near tier matches ({ux},{uy})")
                dv_k = req_fin(
                    (p2[0] - gap_12).min((theta0 * mn_r).min(lam_cap) - half_c_box - gap_drop),
                    f"{name}: dv_k2({ux},{uy})",
                )
                req_ge(dv_k, arb(0), f"{name}: car.near dv < 0 at ({ux},{uy}): {dv_k}")
                dv_tbl[(ux, uy)] = dv_k
                dv_k2[(ux, uy)] = dv_k

    # Tail contraction margin and pointwise Riccati on 0 <= uy <= ux <= 2R + 2, u != (0, 0).
    eps = shared["eps"]
    C_quad = shared["C_quad"]
    eta_tail = req_fin(U_base + aq(2) * dv_tail - pf["C_lin"] - eps * C_quad, f"{name}: eta_tail")
    req_gt(eta_tail, arb(0), f"{name}: tail margin eta <= 0: {eta_tail}")

    OM = 2 * R + 2
    require(OM >= R + 5 and OM >= 8, "OM support check")
    W = pf["W"]; wc = pf["wc"]; two_R = 2 * R
    H_grid = pf["H_grid"]; HH = pf["HH"]; H0_at = pf["H0_at"]
    qin_int = pf["qin_int"]; alpha_items = pf["alpha_items"]; mu_t4 = pf["mu_t4"]
    q_items = shared["q_items"]; wd_items = shared["wd_items"]
    bm_int = shared["bm_int"]; qneg_int = shared["qneg_int"]
    S_arb = shared["S_arb"]; Z_arb = shared["Z_arb"]
    ZS_arb = shared["ZS_arb"]; ZS2_arb = shared["ZS2_arb"]
    psi_tilde = shared["psi_tilde"]
    neg_dv_max = -dv_max
    U_tail = U_base + aq(2) * dv_tail

    min_sl = None; min_sl_u = None
    min_rel = None; min_rel_u = None
    n_ric = 0
    for ux in range(1, OM + 1):
        for uy in range(0, ux + 1):
            n_ric += 1
            kh_i = H0_at(ux - 1, uy) + H0_at(ux + 1, uy) + H0_at(ux, uy - 1) + H0_at(ux, uy + 1)
            lin_i = -qin_int.get((ux, uy), 0)
            if ux <= R + 5:
                for sx, sy, c2 in q_items:
                    nx = ux - sx; ny = uy - sy
                    if -R <= nx <= R and -R <= ny <= R:
                        lin_i += c2 * H_grid[(nx + R) * W + (ny + R)]
            mq_i = mu_t4.get((ux, uy), 0)
            for dx, dy, cw in wd_items:
                nx = ux + dx; ny = uy + dy
                if -two_R <= nx <= two_R and -two_R <= ny <= two_R:
                    mq_i += cw * HH[(nx + two_R) * wc + (ny + two_R)]
            if ux <= R + 5:
                for tx, ty, a2 in alpha_items:
                    nx = ux - tx; ny = uy - ty
                    if -R <= nx <= R and -R <= ny <= R:
                        mq_i -= a2 * H_grid[(nx + R) * W + (ny + R)]
            require(mq_i >= 0, f"{name}: negative M_mu term at ({ux},{uy})")
            bm_i = bm_int.get((ux, uy), 0)
            lhs = (
                arb(2 * kh_i) / S_arb
                + arb(bm_i) / Z_arb
                + arb(lin_i) / ZS_arb
                + arb(mq_i) / ZS2_arb
            )
            qn_i = qneg_int.get((ux, uy), 0)
            if qn_i != 0:
                lhs += (arb(qn_i) / Z_arb) * eps
            ep_psi = eps * psi_tilde(ux, uy)
            tb_pos = eta_tail * ep_psi
            if dv_tbl is None or ux > R + 1:
                rhs = U_tail * (arb(H0_at(ux, uy)) / S_arb) + tb_pos
            else:
                if (ux == 1 and uy == 0) or (ux <= 2 and not has_near):
                    dvu = neg_dv_max
                else:
                    dvu = dv_tbl[(ux, uy)]
                rhs = (
                    (U_base + aq(2) * dvu) * (arb(H0_at(ux, uy)) / S_arb)
                    + (eta_tail + aq(2) * (dvu - dv_tail)) * ep_psi
                )
            sl = rhs - lhs
            req_gt(sl, arb(0), f"{name}: Riccati failed at ({ux},{uy}): slack={sl}")
            rel = sl / tb_pos
            req_fin(rel, f"{name}: Riccati rel slack")
            if min_sl is None or sl.lower() < min_sl.lower():
                min_sl_u = (ux, uy)
            min_sl = sl if min_sl is None else min_sl.min(sl)
            if min_rel is None or rel.lower() < min_rel.lower():
                min_rel_u = (ux, uy)
            min_rel = rel if min_rel is None else min_rel.min(rel)

    Delta0 = req_fin(U_base / aq(2) + dv_star - aq(4) - pf["S_L_ub"], f"{name}: Delta0")
    req_ge(Delta0, gap_claim, f"{name}: Delta0 {Delta0} < claimed {gap_claim}")

    return {
        "name": name, "profile_idx": pidx, "even_only": even_only,
        "U_num": U_num, "U_den": U_den,
        "gap_num": gap_num, "gap_den": gap_den,
        "slope_num": slope_num, "slope_den": slope_den,
        "c_star": c_star, "U_base": U_base,
        "dim_marg_0": dim_marg_0, "dim_marg_mono": dim_marg_mono, "n_mono_sub": n_mono_sub,
        "n_tiers": n_tiers, "n_tiers2": n_tiers2,
        "gap_12": gap_12, "gap_drop": gap_drop, "dv_k2": dv_k2,
        "dv_star": dv_star, "dv_tail": dv_tail, "dv_max": dv_max,
        "min_drop_sl": min_drop_sl, "eta_tail": eta_tail,
        "OM": OM, "n_ric": n_ric,
        "min_sl": min_sl, "min_sl_u": min_sl_u,
        "min_rel": min_rel, "min_rel_u": min_rel_u,
        "Delta0": Delta0, "slope_eff_lb": slope_eff_lb,
    }


def verify_analytic(data: dict, geom: dict, allow_custom_claims: bool = False) -> dict:
    """Run all exact-int / arb checks across all profiles and theorems."""
    selftest_conv2d()
    require(data["schema"] == "MOTT-v3", "unexpected certificate schema")

    L0 = req_int(data, "L0")
    U_box_num = req_int(data, "U_box_num")
    U_box_den = req_int(data, "U_box_den")
    v_dim_num = req_int(data, "v_dim_num")
    v_dim_den = req_int(data, "v_dim_den")
    theta_num = req_int(data, "theta_num")
    theta_den = req_int(data, "theta_den")
    theta0_num = req_int(data, "theta0_num")
    theta0_den = req_int(data, "theta0_den")
    d2_num = req_int(data, "d2_num")
    d2_den = req_int(data, "d2_den")
    dv2_cap_num = req_int(data, "dv2_cap_num")
    dv2_cap_den = req_int(data, "dv2_cap_den")
    lam_cap_num = req_int(data, "lam_cap_num")
    lam_cap_den = req_int(data, "lam_cap_den")
    R0 = req_int(data, "R0")
    scale_bits = req_int(data, "scale_bits")
    eps_num = req_int(data, "eps_num")
    eps_den = req_int(data, "eps_den")
    z_den = req_int(data, "z_den")

    require(L0 >= 4, "invalid L0 (must be integer >= 4)")
    require(U_box_num > 0 and U_box_den > 0, "expected positive U_box")
    require(v_dim_num >= 0 and v_dim_den > 0, "invalid v_dim")
    require(theta_den > 0 and 0 <= theta_num <= theta_den, "invalid theta")
    require(theta0_den > 0 and 0 <= theta0_num <= theta0_den, "invalid theta0")
    require(theta0_num * theta_den <= theta_num * theta0_den, "theta0 > theta")
    require(d2_den > 0 and d2_num >= 0 and (theta_num > 0 or d2_num == 0), "invalid d2")
    require(dv2_cap_den > 0 and dv2_cap_num >= 0 and (theta0_num > 0 or dv2_cap_num == 0),
            "invalid dv2_cap")
    require(lam_cap_den > 0 and lam_cap_num >= 0 and (theta0_num > 0 or lam_cap_num == 0),
            "invalid lam_cap")
    if theta0_num > 0:
        require(lam_cap_num * theta0_den >= theta0_num * lam_cap_den, "lam_cap < theta0")
    require(R0 >= 10, "invalid R0")
    require(32 <= scale_bits <= 80, "invalid scale_bits")
    require(eps_num > 0 and eps_den > 0, "invalid eps")
    require(z_den > 0, "invalid z_den")

    n_pen = geom["n_pen"]; n_lam = geom["n_lam"]; n_mu = geom["n_mu"]
    nn_list = geom["nn_list"]; pmap = geom["pmap"]
    lam_map = geom["lam_map"]; mu_map = geom["mu_map"]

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

    require(eta[7] == 0 and eta[13] == 0, "eta[7] and eta[13] must be 0")
    require(eta[8] == eta[9] and eta[14] == eta[53], "eta[8]==eta[9] and eta[14]==eta[53] required")
    require(ds[6] == 0, "ds[6] must be 0")

    S_arb = arb(1 << scale_bits)
    S2_arb = arb(1 << (2 * scale_bits))
    Z_arb = arb(z_den)
    require(S_arb.is_exact() and S2_arb.is_exact() and Z_arb.is_exact(), "scales not exact in arb")
    ZS_arb = Z_arb * S_arb
    ZS2_arb = Z_arb * S2_arb

    U_box = aq(U_box_num, U_box_den)
    c_box = c_star_arb(U_box)
    req_gt(c_box, arb(0), "c_box > 0")
    req_gt(arb(1), c_box, "c_box < 1")
    v0 = aq(v_dim_num, v_dim_den)
    theta = aq(theta_num, theta_den)
    theta0 = aq(theta0_num, theta0_den)
    dv2_cap = aq(dv2_cap_num, dv2_cap_den)
    lam_cap = aq(lam_cap_num, lam_cap_den)
    eps = aq(eps_num, eps_den)
    R0_sq = R0 * R0
    n_dim_ids = check_dimer_2site_exact_int()

    def psi_tilde(x: int, y: int) -> arb:
        q = aq(R0_sq) / aq(R0_sq + x * x + y * y)
        return q * q

    # Tail constants (lifted-edge Z^2 quotient gives exact delta_L = 0 for all L >= 4).
    Lam1 = lam_tail_arb(1, R0)
    Lam_sqrt2 = lam_tail_arb(2, R0)
    mu_half = mu_tail_arb(aq(1) / (aq(2).sqrt() * aq(R0)))
    B1 = arb.pi() * aq(R0_sq) * (mu_half * mu_half * mu_half * mu_half)

    # Shared exact integer Riccati kernels (independent of h_0).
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

    q_int = defaultdict(int)
    qneg_int = defaultdict(int)
    for p in NEAR3_PTS:
        px, py = p
        for u in range(9):
            vq = pq[pmap[p][u]]
            if vq == 0:
                continue
            ux, uy = RC[u]
            q_int[(ux - px, uy - py)] += vq
            if vq < 0:
                for yx, yy in E3_PTS:
                    if yx != px or yy != py:
                        qneg_int[(yx - px, yy - py)] += 2 * (-vq)
    for u in range(9):
        ux, uy = RC[u]
        for j in range(9):
            vl = lam[lam_map[u][j]]
            if vl == 0:
                continue
            jx, jy = RC[j]
            q_int[(ux - jx, uy - jy)] += vl
            if vl < 0:
                for xx, xy in E3_PTS:
                    if xx != ux or xy != uy:
                        qneg_int[(ux - xx, uy - xy)] += 2 * (-vl)
    q_items = [(sx, sy, 2 * c) for (sx, sy), c in q_int.items() if c != 0]

    w_d = defaultdict(int)
    c_mu_lam = arb(0)
    for j in range(9):
        jx, jy = RC[j]
        for i in range(9):
            mv = mu[mu_map[j][i]]
            if mv != 0:
                dx = RC[i][0] - jx; dy = RC[i][1] - jy
                w_d[(dx, dy)] += mv
                c_mu_lam += (arb(mv) / Z_arb) * lam_tail_arb(dx * dx + dy * dy, R0)
    wd_items = [(dx, dy, c) for (dx, dy), c in w_d.items() if c != 0]

    for tbl, nm, rmax in ((bm_int, "bm", 8), (q_int, "q", 5), (qneg_int, "qneg", 8), (w_d, "w_d", 2)):
        for (vx, vy), val in list(tbl.items()):
            require(abs(vx) <= rmax and abs(vy) <= rmax, f"support overflow in {nm} at ({vx},{vy})")
            for gx, gy in d4_orbit_vec(abs(vx), abs(vy)):
                require(tbl.get((gx, gy), 0) == val, f"D4 asymmetry in {nm} at ({vx},{vy})")
    max_qneg = arb(max(qneg_int.values(), default=0)) / Z_arb

    c_q_lam = arb(0)
    for (sx, sy), c in q_int.items():
        if c > 0:
            c_q_lam += (arb(2 * c) / Z_arb) * lam_tail_arb(sx * sx + sy * sy, R0)
        elif c < 0:
            c_q_lam += (arb(2 * c) / Z_arb) / lam_tail_arb(sx * sx + sy * sy, R0)
    C_quad = req_fin(aq(32) * B1 * c_mu_lam, "C_quad")

    s_base_int = (
        sum(geom["orb3_mult"][i] * pqs[i] for i in range(12))
        + sum(U_MULT[i] * lam_s[i] for i in range(3))
    )
    s_mus_sum_int = sum(mu_s[U_ORB[j]] for j in range(9))

    # Polytope D4 closure and cross-polytope tail check.
    p_den = req_int(data, "poly_denom")
    p_dl = req_int(data, "poly_delta")
    n_seed_v = req_int(data, "n_seed_v")
    w_den = req_int(data, "poly_w_den")
    require(p_den > 0 and 0 < p_dl < p_den and 1 <= n_seed_v <= 512 and w_den > 0,
            "invalid poly params")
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

    shared = {
        "U_box_num": U_box_num, "U_box_den": U_box_den, "c_box": c_box, "v0": v0,
        "theta_num": theta_num, "theta_den": theta_den, "theta": theta,
        "theta0_num": theta0_num, "theta0_den": theta0_den, "theta0": theta0,
        "d2_num": d2_num, "d2_den": d2_den,
        "dv2_cap_num": dv2_cap_num, "dv2_cap_den": dv2_cap_den, "dv2_cap": dv2_cap,
        "lam_cap_num": lam_cap_num, "lam_cap_den": lam_cap_den, "lam_cap": lam_cap,
        "R0": R0, "eps": eps, "psi_tilde": psi_tilde,
        "S_arb": S_arb, "Z_arb": Z_arb, "ZS_arb": ZS_arb, "ZS2_arb": ZS2_arb,
        "Lam1": Lam1, "B1": B1, "c_q_lam": c_q_lam, "C_quad": C_quad,
        "bm_int": bm_int, "q_items": q_items, "qneg_int": qneg_int, "wd_items": wd_items,
        "pq": pq, "lam": lam, "mu": mu, "mu_s": mu_s,
        "s_base_int": s_base_int, "s_mus_sum_int": s_mus_sum_int,
        "p_den": p_den, "w_den": w_den, "n_seed_v": n_seed_v,
        "v_ints": v_ints, "dl_arb": dl_arb, "tail_l1": tail_l1,
    }

    profs_raw = data["profiles"]
    require(isinstance(profs_raw, list) and 1 <= len(profs_raw) <= 4, "invalid profiles count")
    profs = []
    for pidx, pr in enumerate(profs_raw):
        core = profs[0]["octant"] if pidx > 0 else None
        profs.append(_verify_profile(pr, pidx, core, geom, shared))

    ths_raw = data["theorems"]
    require(isinstance(ths_raw, list) and 1 <= len(ths_raw) <= 6, "invalid theorems count")
    car_lines = []
    th_infos = []
    seen_names = set()
    for tidx, tr in enumerate(ths_raw):
        ti = _verify_theorem(tr, tidx, profs, shared, car_lines)
        require(ti["name"] not in seen_names, f"duplicate theorem name: {ti['name']}")
        seen_names.add(ti["name"])
        th_infos.append(ti)
    require(len(car_lines) <= 200, "too many CAR cases")

    if not allow_custom_claims:
        require(L0 == EXPECTED_L0, f"L0={L0} does not match expected {EXPECTED_L0}")

    # Enumerate all D4 x swap box orbits and verify exact multiplicity sums.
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

    h_at0 = profs[0]["h_at"]
    h_near = {}
    for ax in range(6):
        for ay in range(ax + 1):
            if ax == 0 and ay == 0:
                continue
            hv = h_at0(ax, ay)
            req_gt(hv, arb(0), f"h_near({ax},{ay}) <= 0")
            h_near[(ax, ay)] = hv

    prof_summ = [
        {
            "R": p["R"], "sum_h0": p["sum_h0"], "C_lin": p["C_lin"],
            "S_L_ub": p["S_L_ub"], "n_poly_pts": p["n_poly_pts"],
            "min_poly_sl": p["min_poly_sl"],
        }
        for p in profs
    ]
    return {
        "L0": L0, "U_box_num": U_box_num, "U_box_den": U_box_den,
        "v_dim_num": v_dim_num, "v_dim_den": v_dim_den,
        "theta_num": theta_num, "theta_den": theta_den,
        "theta0_num": theta0_num, "theta0_den": theta0_den,
        "d2_num": d2_num, "d2_den": d2_den,
        "dv2_cap_num": dv2_cap_num, "dv2_cap_den": dv2_cap_den,
        "lam_cap_num": lam_cap_num, "lam_cap_den": lam_cap_den,
        "R0": R0, "scale_bits": scale_bits,
        "eps_num": eps_num, "eps_den": eps_den,
        "z_den": z_den,
        "eta": eta, "ds": ds, "pen": pen, "pq": pq, "pqs": pqs, "p_nn": p_nn,
        "pin": pin, "lam": lam, "lam_s": lam_s, "mu": mu, "mu_s": mu_s,
        "za": za, "zb": zb, "zl": zl,
        "c_box": c_box, "v0": v0, "n_dim_ids": n_dim_ids,
        "Lam1": Lam1, "B1": B1, "eps_C_quad": eps * C_quad, "max_qneg": max_qneg,
        "h1": h_near[(1, 0)],
        "p_den": p_den, "p_dl": p_dl, "n_seed_v": n_seed_v, "Kv": Kv,
        "v_ints": v_ints, "tail_l1": tail_l1,
        "nf_orbs": nf_orbs, "ff_orbs": ff_orbs, "fs_orbs": fs_orbs,
        "box_hints": box_hints, "h_near": h_near,
        "profiles": prof_summ, "theorems": th_infos, "car_lines": car_lines,
    }


def _is_q1_elig(xc, yc) -> bool:
    for r, c in RC:
        ex = xc is None or max(abs(r - xc[0]), abs(c - xc[1])) >= 3
        ey = yc is None or max(abs(r - yc[0]), abs(c - yc[1])) >= 3
        if ex and ey:
            return True
    return False


def build_box_inputs(geom: dict, info: dict):
    """Encode the exact integer-scaled header builder and Q0/Q1 box lines for verify_box."""
    z_den = info["z_den"]; Z_arb = arb(z_den)
    p_den = info["p_den"]; P_arb = arb(p_den)
    pmap = geom["pmap"]; orb3_lk = geom["orb3_lk"]
    lam_map = geom["lam_map"]; mu_map = geom["mu_map"]
    h_near = info["h_near"]; v_ints = info["v_ints"]
    pen = info["pen"]; pq = info["pq"]; pqs = info["pqs"]; p_nn = info["p_nn"]
    lam = info["lam"]; lam_s = info["lam_s"]; mu = info["mu"]; mu_s = info["mu_s"]

    def hn_at(dx: int, dy: int) -> arb:
        ax = -dx if dx < 0 else dx
        ay = -dy if dy < 0 else dy
        return h_near[(ax, ay) if ax >= ay else (ay, ax)]

    near_ep = {}
    for pt in NEAR3_PTS:
        p9 = [hn_at(pt[0] - RC[u][0], pt[1] - RC[u][1]) for u in range(9)]
        ps = choose_shift_arb(p9)
        ptoks = [f"{lo} {hi}" for lo, hi in (enc_iv_arb(v, ps) for v in p9)]
        ex9 = [arb(pen[pmap[pt][u]]) / Z_arb for u in range(9)]
        exs = choose_shift_arb(ex9)
        etoks = [f"{lo} {hi}" for lo, hi in (enc_iv_arb(v, exs) for v in ex9)]
        near_ep[pt] = (p9, ps, " ".join(ptoks), exs, " ".join(etoks))

    far_ep = []
    for row in v_ints:
        p9 = [arb(row[u]) / P_arb for u in range(9)]
        ps = choose_shift_arb(p9)
        ptoks = [f"{lo} {hi}" for lo, hi in (enc_iv_arb(v, ps) for v in p9)]
        ex9 = [
            arb(sum(lam[lam_map[u][j]] * row[j] for j in range(9))) / (Z_arb * P_arb)
            for u in range(9)
        ]
        exs = choose_shift_arb(ex9)
        etoks = [f"{lo} {hi}" for lo, hi in (enc_iv_arb(v, exs) for v in ex9)]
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
            xs_ = xvi == -2; ys_ = yvi == -2
            xp_ = xc is not None; yp_ = yc is not None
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
    elig_q1 = set()
    bid = 0
    has_th = info["theta_num"] > 0
    has_th0 = info["theta0_num"] > 0

    def add_pair_spec(xc, yc, xvi, yvi, ni, both_q=True):
        nonlocal bid
        lines_q1.append(fmt_one(bid, 1, xc, yc, xvi, yvi, ni))
        if has_th0 or (has_th and _is_q1_elig(xc, yc)):
            elig_q1.add(bid)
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
    h_shift = choose_shift_arb([info["c_box"], info["v0"]] + h_in)
    hdr_tail = [f"{lo} {hi}" for lo, hi in (enc_iv_arb(v, h_shift) for v in [info["c_box"], info["v0"]] + h_in)]
    hdr_tail.extend((
        str(info["theta_num"]), str(info["theta_den"]),
        str(info["theta0_num"]), str(info["theta0_den"]),
        str(info["d2_num"]), str(info["d2_den"]),
        str(info["dv2_cap_num"]), str(info["dv2_cap_den"]),
        str(info["lam_cap_num"]), str(info["lam_cap_den"]),
    ))
    for key in ("eta", "ds", "pin", "za", "zb", "zl"):
        hdr_tail.extend(str(v) for v in info[key])
    hdr_tail_str = " ".join(hdr_tail)

    def make_header(cnt: int) -> str:
        return f"MOTT_V3 {z_den} {h_shift} {cnt} {hdr_tail_str}\n"

    return make_header, lines_q0, lines_q1, n_total, elig_q1


def _check_tmp_outside_pkg(pkg_dir: str) -> None:
    pkg_real = os.path.realpath(pkg_dir)
    def _reject_inside(cand: str) -> None:
        cand_real = os.path.realpath(cand)
        try:
            common = os.path.commonpath((pkg_real, cand_real))
        except ValueError:
            return
        require(common != pkg_real,
                f"temporary directory {cand_real} must not lie inside package directory")
    # Inspect environment variables before tempfile.gettempdir() so Python never
    # writes a writability-probe file inside a writable copy of the package dir.
    for env_k in ("TMPDIR", "TEMP", "TMP"):
        env_v = os.environ.get(env_k)
        if env_v:
            _reject_inside(env_v)
    _reject_inside(tempfile.gettempdir())


def _compile_and_selftest(pkg_dir: str, tmpd: str) -> tuple[str, str, str, str]:
    cert_flags = [
        "g++", "-O2", "-std=c++17", "-fno-lto", "-Wall", "-Wextra", "-Werror",
        "-frounding-math", "-ffp-contract=off", "-mno-fma",
        "-mfpmath=sse", "-msse2", "-fno-tree-vectorize",
        f"-I{pkg_dir}",
    ]
    obj_v = os.path.join(tmpd, "verify_box.o")
    obj_c = os.path.join(tmpd, "verify_car.o")
    obj_h = os.path.join(tmpd, "hint_fast.o")
    obj_g = os.path.join(tmpd, "gram_i64.o")
    exe_box = os.path.join(tmpd, "verify_box")
    exe_car = os.path.join(tmpd, "verify_car")
    cmds = [
        cert_flags + ["-c", os.path.join(pkg_dir, "verify_box.cpp"), "-o", obj_v],
        cert_flags + ["-c", os.path.join(pkg_dir, "verify_car.cpp"), "-o", obj_c],
        [
            "g++", "-O3", "-march=native", "-std=c++17", "-fno-lto",
            "-Wall", "-Wextra", "-Werror",
            "-c", os.path.join(pkg_dir, "hint_fast.cpp"), "-o", obj_h,
        ],
        [
            "g++", "-O3", "-march=native", "-std=c++17", "-fno-lto", "-fwrapv",
            "-Wall", "-Wextra", "-Werror",
            "-c", os.path.join(pkg_dir, "gram_i64.cpp"), "-o", obj_g,
        ],
        ["g++", "-fno-lto", obj_v, obj_h, obj_g, "-o", exe_box],
        ["g++", "-fno-lto", obj_c, obj_h, obj_g, "-o", exe_car],
    ]
    comp_env = dict(os.environ)
    comp_env["TMPDIR"] = tmpd
    comp_env["TEMP"] = tmpd
    comp_env["TMP"] = tmpd
    for cmd in cmds:
        comp = subprocess.run(cmd, capture_output=True, text=True, env=comp_env, cwd=tmpd)
        require(comp.returncode == 0, f"g++ compilation failed: {comp.stderr.strip()}")

    st = subprocess.run([exe_box, "--selftest"], capture_output=True, text=True, env=comp_env, cwd=tmpd)
    require(st.returncode == 0 and st.stderr == "", f"verify_box --selftest failed (rc={st.returncode})")
    st_lines = st.stdout.splitlines()
    require(len(st_lines) == 1, "unexpected verify_box selftest line count")
    stm = SELFTEST_RE.fullmatch(st_lines[0])
    require(stm is not None, f"bad verify_box selftest output: {st_lines[0]}")
    req_gt(aq(1, 3), hex_to_arb(stm.group(1)), "selftest 1/3 lo")
    req_gt(hex_to_arb(stm.group(2)), aq(1, 3), "selftest 1/3 hi")
    req_gt(hex_to_arb(stm.group(3)), arb(0), "selftest margin <= 0")
    req_ge(hex_to_arb(stm.group(4)), arb(0), "selftest err < 0")

    cs = subprocess.run([exe_car, "--selftest"], capture_output=True, text=True, env=comp_env, cwd=tmpd)
    require(cs.returncode == 0 and cs.stderr == "", f"verify_car --selftest failed (rc={cs.returncode})")
    cs_lines = cs.stdout.splitlines()
    require(len(cs_lines) == 1, "unexpected verify_car selftest line count")
    csm = CAR_SELFTEST_RE.fullmatch(cs_lines[0])
    require(csm is not None, f"bad verify_car selftest output: {cs_lines[0]}")
    s54 = aq(5, 4).sqrt()
    req_gt(s54, hex_to_arb(csm.group(1)), "car selftest sqrt(5/4) lo")
    req_gt(hex_to_arb(csm.group(2)), s54, "car selftest sqrt(5/4) hi")
    return exe_box, exe_car, st_lines[0], cs_lines[0]


def _run_shards(tmpd: str, prefix: str, argv: list[str], shards: list[list[str]], mk_hdr) -> list[str]:
    run_env = dict(os.environ)
    run_env["TMPDIR"] = tmpd
    run_env["TEMP"] = tmpd
    run_env["TMP"] = tmpd
    procs = []; out_paths = []; err_paths = []; handles = []
    try:
        for si, sh in enumerate(shards):
            in_p = os.path.join(tmpd, f"{prefix}_in_{si}.txt")
            out_p = os.path.join(tmpd, f"{prefix}_out_{si}.txt")
            err_p = os.path.join(tmpd, f"{prefix}_err_{si}.txt")
            with open(in_p, "w", encoding="ascii") as fh:
                fh.write(mk_hdr(len(sh)))
                fh.writelines(sh)
            fin = open(in_p, "rb")
            handles.append(fin)
            fout = open(out_p, "wb")
            handles.append(fout)
            ferr = open(err_p, "wb")
            handles.append(ferr)
            procs.append(subprocess.Popen(argv, stdin=fin, stdout=fout, stderr=ferr,
                                          env=run_env, cwd=tmpd))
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
    all_lines = []
    for si, (rc, out_p, err_p) in enumerate(zip(rcs, out_paths, err_paths)):
        with open(err_p, "r", encoding="utf-8", errors="replace") as fh:
            et = fh.read()
        with open(out_p, "r", encoding="ascii") as fh:
            lines = fh.read().splitlines()
        if rc != 0:
            bad = [ln for ln in lines if "FAIL" in ln][:8]
            raise VerifyError(f"{prefix} worker {si} exited {rc}; fails={bad}; stderr={et}")
        require(et == "", f"{prefix} worker {si} unexpected stderr: {et}")
        all_lines.extend(lines)
    return all_lines


def verify_cpp_one(tmpd: str, prefix: str, exe_box: str, exe_car: str,
                   geom: dict, info: dict, jobs: int) -> tuple[dict, dict]:
    """Certify CAR tiers and 3x3 boxes for one certificate using pre-compiled binaries."""
    make_header, lines_q0, lines_q1, n_total, elig_q1 = build_box_inputs(geom, info)
    car_lines = info["car_lines"]
    has_th0 = info["theta0_num"] > 0

    if jobs == 1:
        shards = [lines_q0 + lines_q1]
    elif jobs == 2:
        if has_th0:
            # Boosted Q1 BFS takes ~1.5x Q0; shift 1/6 of Q1 onto shard 0 to balance wall time.
            q1_a = lines_q1[0::6]
            q1_b = [ln for i, ln in enumerate(lines_q1) if i % 6 != 0]
            shards = [lines_q0 + q1_a, q1_b]
        else:
            shards = [lines_q0, lines_q1]
    else:
        j0 = max(1, min(jobs - 1, jobs // 2))
        j1 = jobs - j0
        shards = [lines_q0[i::j0] for i in range(j0)] + [lines_q1[i::j1] for i in range(j1)]
        shards = [s for s in shards if s]

    # 1. Certify all K_{1,4}(lambda) CAR-bath tiers (both G_L5 and G_L4, all N = 0..16).
    c_res = {}
    if car_lines:
        c_shards = [car_lines[i::jobs] for i in range(jobs)]
        c_shards = [s for s in c_shards if s]
        c_out = _run_shards(tmpd, f"{prefix}car", [exe_car, "--all-n"], c_shards,
                            lambda n: f"MOTT_CAR_V1 {n}\n")
        for ln in c_out:
            m = CAR_OK_RE.fullmatch(ln)
            require(m is not None, f"malformed verify_car output: {ln}")
            cid = int(m.group(1), 10)
            require(0 <= cid < len(car_lines) and cid not in c_res, f"bad/duplicate car id {cid}")
            c_res[cid] = (m.group(2), m.group(3), int(m.group(4), 10),
                          int(m.group(5), 10), int(m.group(6), 10))
    require(len(c_res) == len(car_lines), f"expected {len(car_lines)} CAR cases, got {len(c_res)}")

    # 2. Certify all 3x3 subpath box orbits.
    b_out = _run_shards(tmpd, f"{prefix}box", [exe_box], shards, make_header)
    results = {}
    for ln in b_out:
        m = BOX_OK_RE.fullmatch(ln)
        require(m is not None, f"malformed verify_box output: {ln}")
        rid = int(m.group(1), 10)
        require(0 <= rid < n_total and rid not in results, f"bad/duplicate box id {rid}")
        results[rid] = (
            m.group(2), m.group(3), m.group(4),
            int(m.group(5), 10), int(m.group(6), 10), int(m.group(7), 10),
            int(m.group(8), 10),
        )

    c_min_mg = None; c_max_er = arb(0); c_max_rc = 0; c_max_n0 = 0; c_pit = 0
    for cid in range(len(car_lines)):
        mh, eh, rc_, n0_, pit_ = c_res[cid]
        mv = hex_to_arb(mh); ev = hex_to_arb(eh)
        req_gt(mv, arb(0), f"car {cid} margin <= 0")
        req_ge(ev, arb(0), f"car {cid} err < 0")
        if c_min_mg is None or mv < c_min_mg:
            c_min_mg = mv
        if ev > c_max_er:
            c_max_er = ev
        if rc_ > c_max_rc:
            c_max_rc = rc_
        if n0_ > c_max_n0:
            c_max_n0 = n0_
        c_pit += pit_
    cinfo = {
        "n_car": len(car_lines),
        "min_marg": c_min_mg, "max_err": c_max_er,
        "max_rc": c_max_rc, "max_n0": c_max_n0, "tot_pit": c_pit,
    }

    require(len(results) == n_total, f"expected {n_total} boxes, got {len(results)}")
    min_marg = None; min_marg_id = -1; max_err = arb(0); min_brat = None
    max_n0 = 0; tot_pit = 0; n_split = 0; n_r6 = 0; n_theta = 0; n_theta0 = 0
    for rid in range(n_total):
        mh, eh, bh, n0, _n1, pit, kind = results[rid]
        if rid in elig_q1:
            require(kind == 4, f"eligible Q1 box {rid} did not run theta-BFS (kind={kind})")
            n_theta += 1
        elif has_th0:
            require(rid % 2 == 1 and kind in (4, 6),
                    f"Q0 box {rid} did not run theta0-BFS (kind={kind})")
            n_theta0 += 1
            if kind == 6:
                n_r6 += 1
        else:
            require(kind in (0, 1, 2, 3), f"unexpected theta-BFS kind on box {rid}")
            if kind & 1:
                n_split += 1
            if kind & 2:
                require(rid % 2 == 1, f"unexpected Q0_r6 flag on Q1 box {rid}")
                n_r6 += 1
        mv = hex_to_arb(mh); ev = hex_to_arb(eh); bv = hex_to_arb(bh)
        req_gt(mv, arb(0), f"box {rid} margin <= 0")
        req_ge(ev, arb(0), f"box {rid} err < 0")
        req_gt(bv, arb(0), f"box {rid} barta ratio <= 0")
        if min_marg is None or mv < min_marg:
            min_marg = mv; min_marg_id = rid
        if ev > max_err:
            max_err = ev
        if min_brat is None or bv < min_brat:
            min_brat = bv
        if n0 > max_n0:
            max_n0 = n0
        tot_pit += pit
    binfo = {
        "n_total": n_total,
        "n_q0": len(lines_q0), "n_q1": len(lines_q1),
        "min_marg": min_marg, "min_marg_id": min_marg_id,
        "max_err": max_err, "min_brat": min_brat,
        "max_n0": max_n0, "tot_pit": tot_pit,
        "n_split": n_split, "n_r6": n_r6,
        "n_theta": n_theta, "n_theta0": n_theta0,
    }
    return cinfo, binfo


def parse_pos_int(name: str, lo: int, hi: int):
    def _fn(s: str) -> int:
        if len(s) > 10 or POS_INT_RE.fullmatch(s) is None:
            raise argparse.ArgumentTypeError(f"{name} must be a canonical positive ASCII integer")
        v = int(s, 10)
        if not (lo <= v <= hi):
            raise argparse.ArgumentTypeError(f"{name} must be in [{lo}, {hi}]")
        return v
    return _fn


def main() -> int:
    pkg_dir = os.path.dirname(os.path.realpath(__file__))
    parser = StrictArgumentParser(
        description="Certified verifier for half-filled 2D Hubbard Mott gap and incompressibility (L >= 4).",
        allow_abbrev=False,
    )
    parser.add_argument("--jobs", action=StoreOnceAction, type=parse_pos_int("--jobs", 1, 64), default=2)
    parser.add_argument("--prec", action=StoreOnceAction, type=parse_pos_int("--prec", 128, 1024), default=192)
    parser.add_argument("--selftest-only", action=StoreTrueOnceAction,
                        help="Run Python and C++ selftests only (does not certify a certificate).")
    parser.add_argument("--analytic-only", action=StoreTrueOnceAction,
                        help="Run exact-int/arb analytic checks only (does not certify C++ boxes/CAR).")
    parser.add_argument("--allow-custom-claims", action=StoreTrueOnceAction,
                        help="Skip exact-match check against hardcoded release headline claims.")
    parser.add_argument(
        "certificates",
        nargs="*",
        help="Certificate JSON file(s); defaults to cert_t1.json cert_t2.json cert_t3.json.",
    )
    args = parser.parse_args()
    if args.selftest_only and args.analytic_only:
        parser.error("--selftest-only and --analytic-only are mutually exclusive")
    if args.selftest_only and args.certificates:
        parser.error("--selftest-only does not accept certificate arguments")
    if len(args.certificates) > 8:
        parser.error("at most 8 certificate files may be passed")
    cert_paths = args.certificates or [os.path.join(pkg_dir, c) for c in DEFAULT_CERTS]

    try:
        ctx.threads = 1
        ctx.prec = args.prec
        if args.selftest_only:
            selftest_conv2d()
            n_ids = check_dimer_2site_exact_int()
            _check_tmp_outside_pkg(pkg_dir)
            with tempfile.TemporaryDirectory(prefix="mott_verify_") as tmpd:
                _, _, st_box, st_car = _compile_and_selftest(pkg_dir, tmpd)
            print(f"Dimer 2-site IDs = {n_ids} exact")
            print(f"Box selftest     = {st_box}")
            print(f"CAR selftest     = {st_car}")
            print("SELFTEST ONLY PASSED")
            return 0
        geom = build_geometry()
        infos = []
        all_claims = []
        seen_all = set()
        for cp in cert_paths:
            data = load_strict_json(cp)
            info = verify_analytic(data, geom, allow_custom_claims=args.allow_custom_claims)
            for t in info["theorems"]:
                require(t["name"] not in seen_all, f"duplicate theorem name across certs: {t['name']}")
                seen_all.add(t["name"])
                all_claims.append((
                    t["name"], t["even_only"], t["U_num"], t["U_den"],
                    t["gap_num"], t["gap_den"], t["slope_num"], t["slope_den"],
                ))
            infos.append((cp, info))
        if not args.allow_custom_claims:
            require(EXPECTED_CLAIMS is not None,
                    "EXPECTED_CLAIMS not configured (pass --allow-custom-claims)")
            require(tuple(all_claims) == EXPECTED_CLAIMS,
                    f"theorem claims do not match hardcoded release claims: {tuple(all_claims)}")
        st_box = None
        st_car = None
        cpp_res = []
        if not args.analytic_only:
            _check_tmp_outside_pkg(pkg_dir)
            with tempfile.TemporaryDirectory(prefix="mott_verify_") as tmpd:
                exe_box, exe_car, st_box, st_car = _compile_and_selftest(pkg_dir, tmpd)
                for ci, (_cp, info) in enumerate(infos):
                    cpp_res.append(verify_cpp_one(tmpd, f"c{ci}_", exe_box, exe_car, geom, info, args.jobs))
    except Exception as exc:
        msg = str(exc) or type(exc).__name__
        print(f"FAIL: {_safe_ascii(msg)}")
        print("NOT VERIFIED")
        return 1

    if args.allow_custom_claims:
        print("Claims mode: custom (--allow-custom-claims)")
    if not args.analytic_only:
        print(f"Box selftest       = {st_box}")
        print(f"CAR selftest       = {st_car}")
    for ci, (cp, info) in enumerate(infos):
        print(f"Certificate[{ci}]: {_safe_ascii(os.path.basename(cp), 256)}")
        print(
            f"Shared: L0 = {info['L0']}, U_box = {info['U_box_num']}/{info['U_box_den']}, "
            f"v_dim = {info['v_dim_num']}/{info['v_dim_den']}, "
            f"theta = {info['theta_num']}/{info['theta_den']}, "
            f"theta0 = {info['theta0_num']}/{info['theta0_den']}, "
            f"d2 = {info['d2_num']}/{info['d2_den']}, "
            f"dv2_cap = {info['dv2_cap_num']}/{info['dv2_cap_den']}, "
            f"lam_cap = {info['lam_cap_num']}/{info['lam_cap_den']}, "
            f"R0 = {info['R0']}, scale_bits = {info['scale_bits']}, "
            f"eps = {info['eps_num']}/{info['eps_den']}, prec = {args.prec} bits"
        )
        print(f"c_box = c_4(U_box) = {info['c_box'].str(15, more=True)}")
        print(f"Dimer 2-site IDs   = {info['n_dim_ids']} exact")
        print(f"h_1 = h(1,0)       = {info['h1'].str(15, more=True)}")
        print(
            f"Tail: Lambda_1 = {info['Lam1'].str(15, more=True)}; "
            f"B_1 = {info['B1'].str(15, more=True)}; "
            f"eps*C_quad = {info['eps_C_quad'].str(12, more=True)}; "
            f"max_q_neg = {info['max_qneg'].str(12, more=True)}"
        )
        print(
            f"Polytope: Kv = {info['Kv']} ({info['n_seed_v']}+16), "
            f"delta = {info['p_dl']}/{info['p_den']}, "
            f"tail_l1 = {info['tail_l1'].str(10, more=True)}"
        )
        for pi, p in enumerate(info["profiles"]):
            print(
                f"Profile[{pi}]: R = {p['R']}, ||h_0||_1 = {p['sum_h0'].str(15, more=True)}, "
                f"C_lin = {p['C_lin'].str(15, more=True)}, S_ub = {p['S_L_ub'].str(15, more=True)}, "
                f"poly_pts = {p['n_poly_pts']}, poly_min_sl = {p['min_poly_sl'].str(10, more=True)}"
            )
        for t in info["theorems"]:
            scope = "even" if t["even_only"] == 1 else "all"
            t_str = f"{t['n_tiers']}+{t['n_tiers2']}" if t["n_tiers2"] > 0 else f"{t['n_tiers']}"
            print(
                f"Theorem {t['name']} ({scope} L>={info['L0']}, all |q|<=L^2, prof={t['profile_idx']}): "
                f"U >= {t['U_num']}/{t['U_den']}, "
                f"gap >= {t['gap_num']}/{t['gap_den']} (Delta_0 = {t['Delta0'].str(15, more=True)}), "
                f"slope >= {t['slope_num']}/{t['slope_den']} (lb = {t['slope_eff_lb'].str(12, more=True)})"
            )
            print(
                f"  c_4 = {t['c_star'].str(15, more=True)}, "
                f"dim_marg@U0 >= {t['dim_marg_0'].str(10, more=True)}, "
                f"dim_mono({t['n_mono_sub']}) >= {t['dim_marg_mono'].str(10, more=True)}, "
                f"tiers = {t_str}, dv_star = {t['dv_star'].str(10, more=True)}, "
                f"dv_tail = {t['dv_tail'].str(10, more=True)}, "
                f"min_drop_sl = {'n/a' if t['min_drop_sl'] is None else t['min_drop_sl'].str(10, more=True)}"
            )
            if t["dv_k2"] is not None:
                k2s = ", ".join(f"{k}={t['dv_k2'][k].str(8, more=True)}" for k in K2_KEYS)
                print(
                    f"  near: gap_12 = {t['gap_12'].str(8, more=True)}, "
                    f"gap_drop = {t['gap_drop'].str(8, more=True)}, dv_k2 = {{{k2s}}}"
                )
            print(
                f"  eta_tail = {t['eta_tail'].str(15, more=True)}, "
                f"ric_pts = {t['n_ric']} (<= {t['OM']}), "
                f"min_sl = {t['min_sl'].str(10, more=True)} at {t['min_sl_u']}, "
                f"min_rel = {t['min_rel'].str(10, more=True)} at {t['min_rel_u']}"
            )
        if not args.analytic_only:
            cinfo, binfo = cpp_res[ci]
            if cinfo["n_car"] > 0:
                print(
                    f"CAR certified      = {cinfo['n_car']} (G_L5+G_L4, N=0..16); "
                    f"min_marg = {cinfo['min_marg'].str(10, more=True)}; "
                    f"max_err = {cinfo['max_err'].str(10, more=True)}; "
                    f"max_rc = {cinfo['max_rc']}; max_n0 = {cinfo['max_n0']}; total_pcg_it = {cinfo['tot_pit']}"
                )
            print(
                f"Boxes certified    = {binfo['n_total']} (Q1={binfo['n_q1']}, Q0={binfo['n_q0']}, "
                f"Q1_theta={binfo['n_theta']}, Q0_theta={binfo['n_theta0']}, "
                f"B_split={binfo['n_split']}, Q0_r6={binfo['n_r6']}); "
                f"min_marg = {binfo['min_marg'].str(10, more=True)} (id={binfo['min_marg_id']}); "
                f"max_err = {binfo['max_err'].str(10, more=True)}; min_brat = {binfo['min_brat'].str(10, more=True)}; "
                f"max_n0 = {binfo['max_n0']}; total_pcg_it = {binfo['tot_pit']}"
            )
    if args.analytic_only:
        print("ANALYTIC ONLY PASSED")
        return 0
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
