#!/usr/bin/env python3
"""Standalone offline verifier for PC-5344 (massless N_f = 4 chiral LGW theory
with quartic axial-anomaly coupling Re det Phi).

Uses strictly exact integer/rational arithmetic (int, fractions.Fraction,
sympy, flint.fmpq) and certified ball arithmetic (flint.arb, flint.acb).
Zero floating-point literals, zero float() calls, zero assert statements,
zero network or filesystem access.

Licensing (split-license notice):
  Original source code in this file is licensed under the Apache License,
  Version 2.0 (Apache-2.0); accompanying original text and original derived
  data in this submission are licensed under CC BY 4.0.
  EXCEPTION: The embedded reformatted extracts KP6_DATA, KP_O32_DATA, and
  KP_O8_DATA below contain information from E. Panzer and M. V. Kompaniets,
  "6loop phi^4 theory" (University of Oxford, copyright 2017, DOI
  10.5287/bodleian:pvx4nMyQr, https://doi.org/10.5287/bodleian:pvx4nMyQr),
  which is made available under the Open Data Commons Attribution License
  (ODC-By) v1.0 (https://opendatacommons.org/licenses/by/1-0/). Those three
  embedded extracts remain conveyed strictly under the terms of ODC-By 1.0
  and are NOT sublicensed or relicensed under Apache-2.0 or CC BY 4.0.

Embedded counterterm and reference data:
  KP6_DATA encodes all 67 Z2 and 788 Z4 1PI graph counterterms (all poles
  1/eps_KP^1 .. 1/eps_KP^6, with eps_KP = (4 - d)/2) from Z.mpl in the
  published dataset of E. Panzer and M. V. Kompaniets, "6loop phi^4 theory"
  (University of Oxford, copyright 2017, DOI 10.5287/bodleian:pvx4nMyQr,
  ODC-By 1.0, https://opendatacommons.org/licenses/by/1-0/; accompanying
  Phys. Rev. D 96, 036016 (2017), arXiv:1705.06483v2), with
  Pi^4 = 90 z4, Pi^6 = 945 z6, Pi^8 = 9450 z8, mzv(3,5) = z35.
  Z1 is derived directly from Z4 via the exact dummy-field method.

  KP_O32_DATA (17 lines) and KP_O8_DATA (6 lines) encode the O(32) RG
  functions and O(8) beta function from expanded.mpl of the same dataset
  (ODC-By 1.0, https://opendatacommons.org/licenses/by/1-0/; Eqs. (16), (18),
  (19) of arXiv:1705.06483v2), rescaled by g = 6 u1.

  ON_T4_DATA encodes 7 exact mathematical coefficients of
  DeltaE[Op[Tm[4],0,1]] at n = 32 through O(eps^6) from ONdata.m
  (https://github.com/johhen1/ON-model, commit
  57cc41dd59525b9f75e5f9587316c56043d777bb, no repository license file;
  accompanying J. Henriksson, Phys. Rept. 1002 (2023) 1-72,
  arXiv:2201.09520v4).

  BPV_T3_DATA encodes the exact printed mathematical coefficients (100 rows:
  153 nonzero decimal entries and 4 exact zeros) of Table 3 of A. Butti,
  A. Pelissetto, and E. Vicari, JHEP 08 (2003) 029 (arXiv:hep-ph/0307036v2).
"""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import hashlib
import itertools
import re
import sys

import flint
import sympy as sp

F = Fraction
R = sp.Rational

TKEYS = (
    "1", "z3", "z4", "z5", "z6", "z3**2", "z7",
    "z3*z4", "z8", "z3*z5", "z35", "z9", "z3**3",
)
TIDX = {k: i for i, k in enumerate(TKEYS)}
FACT = (1, 1, 2, 6, 24)

_CHECK_COUNT = 0


def require(cond, msg: str) -> None:
    global _CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")
    _CHECK_COUNT += 1


def fq(x: Fraction) -> flint.fmpq:
    return flint.fmpq(x.numerator, x.denominator)


def fa(x: Fraction | int) -> flint.arb:
    if isinstance(x, int):
        return flint.arb(x)
    return flint.arb(flint.fmpq(x.numerator, x.denominator))


def sp_to_frac(x) -> Fraction:
    rx = sp.Rational(x)
    return F(int(rx.p), int(rx.q))


def sp_to_arb(x) -> flint.arb:
    return fa(sp_to_frac(x))


def arb_iv(lo: Fraction, hi: Fraction) -> flint.arb:
    require(lo <= hi, "arb_iv inverted")
    return fa(lo).union(fa(hi))


def arb_ball_err(center: flint.arb, err: flint.arb) -> flint.arb:
    require(center.is_finite() and err.is_finite() and err >= 0, "arb_ball_err invalid")
    return (center - err).union(center + err)


def require_zero_ball(x, tol: flint.arb, msg: str) -> None:
    """Require a finite, tightly bounded arb/acb ball containing 0 (rejects NaN)."""
    require(x.is_finite() and x.contains(0) and abs(x) < tol, msg)


def ipow(x, e: int):
    """Non-negative integer power by multiplication (avoids arb(0, r)**e -> nan)."""
    if e == 0:
        return 1
    res = x
    for _ in range(e - 1):
        res = res * x
    return res


def arb_sort_key(x: flint.arb) -> Fraction:
    """Deterministic exact-rational key from certified lower endpoint (for printing only)."""
    return F(x.lower().str(30, radius=False))


def fmt_a(x: flint.arb, digits: int = 10) -> str:
    return x.str(digits)


def fmt_c(z: flint.acb, digits: int = 8) -> str:
    return f"({z.real.str(digits)}) + ({z.imag.str(digits)})*i"


def binom(a: int, b: int) -> int:
    if b < 0 or b > a:
        return 0
    r = 1
    for i in range(b):
        r = r * (a - i) // (i + 1)
    return r


def ifact(n: int) -> int:
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


# Precompute Krawtchouk matrices and popcounts
KRAW = {}
for _k in range(9):
    _mat = []
    for _r in range(_k + 1):
        _row = []
        for _w in range(_k + 1):
            _val = 0
            for _j in range(max(0, _r - (_k - _w)), min(_r, _w) + 1):
                _term = binom(_w, _j) * binom(_k - _w, _r - _j)
                _val += -_term if (_j & 1) else _term
            _row.append(_val)
        _mat.append(_row)
    KRAW[_k] = _mat

POPCNT = [i.bit_count() for i in range(256)]

SUBSETS = {}
for _mask in range(16):
    _bits = [c for c in range(4) if _mask & (1 << c)]
    for _m in range(1, 5):
        _lst = []
        for _comb in itertools.combinations(_bits, _m):
            _cm = 0
            for _c in _comb:
                _cm |= 1 << _c
            _lst.append((_cm, _comb))
        SUBSETS[(_mask, _m)] = _lst

PERM4_SGN = {}
for _p in itertools.permutations(range(4)):
    _inv = 0
    for _i in range(4):
        for _j in range(_i + 1, 4):
            if _p[_i] > _p[_j]:
                _inv ^= 1
    PERM4_SGN[_p] = -1 if _inv else 1

# Exact multiplication table on TKEYS (by index)
_ZORDER = ("z3", "z4", "z5", "z6", "z7", "z8", "z9", "z35")


def _tkey_mul_str(k1: str, k2: str) -> str:
    if k1 == "1":
        return k2
    if k2 == "1":
        return k1
    cnt = defaultdict(int)
    for k in (k1, k2):
        for tok in re.split(r"(?<!\*)\*(?!\*)", k):
            if "**" in tok:
                nm, pw = tok.split("**")
                cnt[nm] += int(pw)
            else:
                cnt[tok] += 1
    return "*".join(
        (nm if cnt[nm] == 1 else f"{nm}**{cnt[nm]}")
        for nm in _ZORDER if cnt[nm]
    ) or "1"


TMUL = {}
for _i, _k1 in enumerate(TKEYS):
    for _j, _k2 in enumerate(TKEYS):
        _km = _tkey_mul_str(_k1, _k2)
        if _km in TIDX:
            TMUL[(_i, _j)] = TIDX[_km]


# ---------- Sparse transcendental-vector and polynomial helpers ----------
def parse_tvec(s: str) -> dict[int, Fraction]:
    out: dict[int, Fraction] = {}
    if not s:
        return out
    for item in s.split(","):
        ks, vs = item.split("=")
        out[int(ks)] = F(vs)
    return out


def tadd(dst: dict[int, Fraction], src: dict[int, Fraction], scale: Fraction) -> None:
    if not scale:
        return
    for tk, v in src.items():
        nv = dst.get(tk, F(0)) + v * scale
        if nv:
            dst[tk] = nv
        elif tk in dst:
            del dst[tk]


def tmul(a: dict[int, Fraction], b: dict[int, Fraction]) -> dict[int, Fraction]:
    out: dict[int, Fraction] = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            tk = TMUL.get((k1, k2))
            require(tk is not None, f"unexpected zeta product {TKEYS[k1]}*{TKEYS[k2]}")
            nv = out.get(tk, F(0)) + v1 * v2
            if nv:
                out[tk] = nv
            elif tk in out:
                del out[tk]
    return out


def padd_mon(dst: dict, mon: tuple, src: dict[int, Fraction], scale: Fraction) -> None:
    if not scale or not src:
        return
    d = dst.get(mon)
    if d is None:
        d = {}
        dst[mon] = d
    tadd(d, src, scale)
    if not d:
        del dst[mon]


def padd(p1: dict, p2: dict, scale: Fraction = F(1)) -> dict:
    out = {m: dict(t) for m, t in p1.items() if t}
    for m, t in p2.items():
        padd_mon(out, m, t, scale)
    return out


def pmul(p1: dict, p2: dict, scale: Fraction = F(1)) -> dict:
    out: dict = {}
    for (a1, b1, c1), t1 in p1.items():
        for (a2, b2, c2), t2 in p2.items():
            mon = (a1 + a2, b1 + b2, c1 + c2)
            d = out.get(mon)
            if d is None:
                d = {}
                out[mon] = d
            for k1, v1 in t1.items():
                for k2, v2 in t2.items():
                    tk = TMUL.get((k1, k2))
                    require(tk is not None, f"unexpected zeta product {TKEYS[k1]}*{TKEYS[k2]}")
                    nv = d.get(tk, F(0)) + scale * v1 * v2
                    if nv:
                        d[tk] = nv
                    elif tk in d:
                        del d[tk]
            if not d:
                del out[mon]
    return out


def pdiff(p: dict, idx: int) -> dict:
    out: dict = {}
    for mon, t in p.items():
        e = mon[idx]
        if e:
            nm = list(mon)
            nm[idx] -= 1
            out[tuple(nm)] = {k: v * e for k, v in t.items()}
    return out


def tvec_fmt(tv: dict[int, Fraction]) -> str:
    if not tv:
        return "0"
    parts = []
    for i in sorted(tv.keys()):
        v = tv[i]
        if i == 0:
            parts.append(str(v))
        else:
            sgn = "+" if v > 0 else "-"
            av = -v if v < 0 else v
            term = TKEYS[i] if av == 1 else f"{av}*{TKEYS[i]}"
            if not parts:
                parts.append(term if v > 0 else f"-{term}")
            else:
                parts.append(f"{sgn} {term}")
    return " ".join(parts)


# ---------- Exact 32-real-scalar sparse tensor ----------
def build_lam32_basis():
    """Return (T0, T1, T2) as exact integer sparse dicts encoding 4 * lambda^{(r)}_{ijkl}
    for I1^2, tr((Phi^dag Phi)^2), and det Phi + det Phi^dag in real coordinates
    Phi_{a,r} = (phi_{4a+r} + i phi_{16+4a+r}) / sqrt(2).
    """
    t0: dict[tuple[int, int, int, int], int] = defaultdict(int)
    t1: dict[tuple[int, int, int, int], int] = defaultdict(int)
    t2: dict[tuple[int, int, int, int], int] = defaultdict(int)
    for i in range(32):
        for j in range(32):
            t0[(i, i, j, j)] += 8
            t0[(i, j, i, j)] += 8
            t0[(i, j, j, i)] += 8
    perms24 = list(itertools.permutations(range(4)))

    def add_mon(td, i0, i1, i2, i3, val):
        ii = (i0, i1, i2, i3)
        for p0, p1, p2, p3 in perms24:
            td[(ii[p0], ii[p1], ii[p2], ii[p3])] += val

    for a in range(4):
        for b in range(4):
            for r in range(4):
                for s in range(4):
                    b0, b1, b2, b3 = 4 * a + r, 4 * a + s, 4 * b + s, 4 * b + r
                    for s0 in (0, 1):
                        for s1 in (0, 1):
                            for s2 in (0, 1):
                                for s3 in (0, 1):
                                    pw = (-s0 + s1 - s2 + s3) % 4
                                    if pw == 0:
                                        add_mon(t1, b0 + 16 * s0, b1 + 16 * s1, b2 + 16 * s2, b3 + 16 * s3, 1)
                                    elif pw == 2:
                                        add_mon(t1, b0 + 16 * s0, b1 + 16 * s1, b2 + 16 * s2, b3 + 16 * s3, -1)
    for p, sgn in PERM4_SGN.items():
        bs = [4 * a + p[a] for a in range(4)]
        for s0 in (0, 1):
            for s1 in (0, 1):
                for s2 in (0, 1):
                    for s3 in (0, 1):
                        pw = (s0 + s1 + s2 + s3) % 4
                        if pw == 0:
                            add_mon(t2, bs[0] + 16 * s0, bs[1] + 16 * s1, bs[2] + 16 * s2, bs[3] + 16 * s3, 2 * sgn)
                        elif pw == 2:
                            add_mon(t2, bs[0] + 16 * s0, bs[1] + 16 * s1, bs[2] + 16 * s2, bs[3] + 16 * s3, -2 * sgn)
    return (
        {k: v for k, v in t0.items() if v},
        {k: v for k, v in t1.items() if v},
        {k: v for k, v in t2.items() if v},
    )


def make_sparse_slices(basis, u1v: int, u2v: int, xv: int):
    s0: dict[tuple, int] = defaultdict(int)
    for td, c in zip(basis, (u1v, u2v, xv)):
        if c:
            for k, v in td.items():
                s0[k] += c * v
    s0 = {k: v for k, v in s0.items() if v}
    s1: dict[tuple, dict] = defaultdict(dict)
    s2: dict[tuple, dict] = defaultdict(dict)
    for (i, j, k, l), v in s0.items():
        s1[(i,)][(j, k, l)] = v
        if i <= j:
            s2[(i, j)][(k, l)] = v
    return {0: {(): s0}, 1: s1, 2: s2}


def _contract_two(axes_a, da, axes_b, db):
    common = [a for a in axes_a if a in axes_b]
    keep_a = [i for i, a in enumerate(axes_a) if a not in common]
    keep_b = [i for i, a in enumerate(axes_b) if a not in common]
    pos_a = [axes_a.index(a) for a in common]
    pos_b = [axes_b.index(a) for a in common]
    if len(da) > len(db):
        axes_a, da, axes_b, db = axes_b, db, axes_a, da
        keep_a, keep_b, pos_a, pos_b = keep_b, keep_a, pos_b, pos_a
    idx = defaultdict(list)
    for k, v in da.items():
        idx[tuple(k[p] for p in pos_a)].append((tuple(k[p] for p in keep_a), v))
    out: dict[tuple, int] = defaultdict(int)
    for k, vb in db.items():
        lst = idx.get(tuple(k[p] for p in pos_b))
        if not lst:
            continue
        kkb = tuple(k[p] for p in keep_b)
        for kka, va in lst:
            out[kka + kkb] += va * vb
    return (
        [axes_a[i] for i in keep_a] + [axes_b[i] for i in keep_b],
        {k: v for k, v in out.items() if v},
    )


def contract_real_probe(spt, ni: str, probe: tuple[int, int, int, int]) -> Fraction:
    n, ext, edges = parse_nickel(ni)
    ev = [v for v, c in enumerate(ext) for _ in range(c)]
    v_int = [[] for _ in range(n)]
    for ei, (u, v) in enumerate(edges):
        v_int[u].append(ei)
        v_int[v].append(ei)
    pw: dict[tuple, int] = defaultdict(int)
    for perm in itertools.permutations(probe):
        pv = [[] for _ in range(n)]
        for s_i, val in enumerate(perm):
            pv[ev[s_i]].append(val)
        pw[tuple(tuple(sorted(lst)) for lst in pv)] += 1
    tot = 0
    for pv, w in pw.items():
        tensors = [(list(v_int[v]), spt[len(pv[v])].get(pv[v], {})) for v in range(n)]
        while len(tensors) > 1:
            best = None
            for i in range(len(tensors)):
                for j in range(i + 1, len(tensors)):
                    aa, da = tensors[i]
                    ab, db = tensors[j]
                    nc = len(set(aa) & set(ab))
                    if nc == 0:
                        continue
                    sc = (len(aa) + len(ab) - 2 * nc, len(da) * len(db))
                    if best is None or sc < best[0]:
                        best = (sc, i, j)
            _, i, j = best
            ab, db = tensors.pop(j)
            aa, da = tensors.pop(i)
            tensors.append(_contract_two(aa, da, ab, db))
        tot += w * tensors[0][1].get((), 0)
    return F(tot, 24 * (4 ** n))


# ---------- Exact 2-jets of G_P invariants on complex diagonal backgrounds ----------
def jet_b_exact(d):
    """Exact (val, grad_B, hess_B) at Phi0 = diag(d_re + i d_im) in basis
    dPhi = sum c_a B_a (B_a = E_{ij} or i E_{ij}); physical Hessian is hess_B / 2.
    """
    def cmul(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    p = [d[i][0] ** 2 + d[i][1] ** 2 for i in range(4)]

    def mk_tr(k: int):
        v0 = sum((pi ** k for pi in p), F(0))
        g = [F(0)] * 32
        h = [[F(0)] * 32 for _ in range(32)]
        for i in range(4):
            c = k * (p[i] ** (k - 1))
            g[4 * i + i] += 2 * c * d[i][0]
            g[16 + 4 * i + i] += 2 * c * d[i][1]
            for m in range(4):
                h[4 * m + i][4 * m + i] += 2 * c
                h[16 + 4 * m + i][16 + 4 * m + i] += 2 * c
        if k >= 2:
            for i in range(4):
                for j in range(4):
                    w = F(k, 2) * sum(((p[i] ** r) * (p[j] ** (k - 2 - r)) for r in range(k - 1)), F(0))
                    if not w:
                        continue
                    rt = [(4 * i + j, d[i][0]), (16 + 4 * i + j, d[i][1]),
                          (4 * j + i, d[j][0]), (16 + 4 * j + i, d[j][1])]
                    it = [(4 * i + j, -d[i][1]), (16 + 4 * i + j, d[i][0]),
                          (4 * j + i, d[j][1]), (16 + 4 * j + i, -d[j][0])]
                    for a, ca in rt:
                        if ca:
                            for b, cb in rt:
                                if cb:
                                    h[a][b] += 2 * w * ca * cb
                    for a, ca in it:
                        if ca:
                            for b, cb in it:
                                if cb:
                                    h[a][b] += 2 * w * ca * cb
        return (v0, g, h)

    pa = (F(1), F(0))
    for i in range(4):
        pa = cmul(pa, d[i])
    vd = 2 * pa[0]
    gd = [F(0)] * 32
    hd = [[F(0)] * 32 for _ in range(32)]
    for i in range(4):
        pr = (F(1), F(0))
        for k in range(4):
            if k != i:
                pr = cmul(pr, d[k])
        gd[4 * i + i] = 2 * pr[0]
        gd[16 + 4 * i + i] = -2 * pr[1]
    for i in range(4):
        for j in range(i + 1, 4):
            pr = (F(1), F(0))
            for k in range(4):
                if k != i and k != j:
                    pr = cmul(pr, d[k])
            for a, b, sgn in ((4 * i + i, 4 * j + j, 1), (4 * i + j, 4 * j + i, -1)):
                cr = 2 * sgn * pr[0]
                ci = -2 * sgn * pr[1]
                hd[a][b] += cr
                hd[b][a] += cr
                hd[16 + a][16 + b] -= cr
                hd[16 + b][16 + a] -= cr
                hd[a][16 + b] += ci
                hd[16 + b][a] += ci
                hd[16 + a][b] += ci
                hd[b][16 + a] += ci
    return mk_tr(1), mk_tr(2), mk_tr(3), mk_tr(4), (vd, gd, hd)


def _jadd(ja, jb, s: Fraction = F(1)):
    return (
        ja[0] + s * jb[0],
        [ja[1][i] + s * jb[1][i] for i in range(32)],
        [[ja[2][i][j] + s * jb[2][i][j] for j in range(32)] for i in range(32)],
    )


def _jmul(ja, jb):
    va, ga, ha = ja
    vb, gb, hb = jb
    return (
        va * vb,
        [va * gb[i] + vb * ga[i] for i in range(32)],
        [[va * hb[i][j] + vb * ha[i][j] + ga[i] * gb[j] + gb[i] * ga[j] for j in range(32)] for i in range(32)],
    )


def basis_jets(d):
    i1, ti2, ti3, ti4, idet = jet_b_exact(d)
    i1_2 = _jmul(i1, i1)
    i1_3 = _jmul(i1_2, i1)
    i1_4 = _jmul(i1_2, i1_2)
    i2 = _jadd(ti2, i1_2, F(-1, 4))
    i3 = _jadd(_jadd(ti3, _jmul(i1, ti2), F(-3, 4)), i1_3, F(1, 8))
    d4 = [i1_2, i2, idet]
    d6 = [i1_3, _jmul(i1, i2), i3, _jmul(i1, idet)]
    d8 = [i1_4, _jmul(i1_2, i2), _jmul(i2, i2), _jmul(i1, i3),
          ti4, _jmul(i1_2, idet), _jmul(i2, idet), _jmul(idet, idet)]
    return i1, d4, d6, d8


def to_fmpq_mat(h, scale: Fraction = F(1, 2)) -> flint.fmpq_mat:
    return flint.fmpq_mat([[fq(h[i][j] * scale) for j in range(32)] for i in range(32)])


def tr_fmpq(m: flint.fmpq_mat) -> Fraction:
    s = flint.fmpq(0)
    for i in range(32):
        s += m[i, i]
    return F(int(s.p), int(s.q))


# ---------- Exact Wirtinger + Levi-Civita + FWHT/Krawtchouk contractor ----------
def fwht_inplace(a: list[int], k: int) -> None:
    n = 1 << k
    h = 1
    while h < n:
        step = h << 1
        for i in range(0, n, step):
            for j in range(i, i + h):
                x = a[j]
                y = a[j + h]
                a[j] = x + y
                a[j + h] = x - y
        h = step


@lru_cache(maxsize=None)
def eps_bipartite(n_ep: int, n_em: int, mat_flat: tuple, ep_ext: tuple, em_ext: tuple) -> int:
    ep_rem = []
    for i in range(n_ep):
        mask = 0
        for c in ep_ext[i]:
            if mask & (1 << c):
                return 0
            mask |= 1 << c
        ep_rem.append(15 ^ mask)
    em_rem = []
    for j in range(n_em):
        mask = 0
        for c in em_ext[j]:
            if mask & (1 << c):
                return 0
            mask |= 1 << c
        em_rem.append(15 ^ mask)
    mat = [mat_flat[i * n_em:(i + 1) * n_em] for i in range(n_ep)]
    pairs = [(i, j, mat[i][j]) for i in range(n_ep) for j in range(n_em) if mat[i][j] > 0]
    fact_mult = 1
    for _, _, m in pairs:
        fact_mult *= FACT[m]
    pairs.sort(key=lambda t: (-t[2], t[0], t[1]))
    npairs = len(pairs)
    chosen = [None] * (n_ep * n_em)
    ep_js = [[j for j in range(n_em) if mat[i][j]] for i in range(n_ep)]
    em_is = [[i for i in range(n_ep) if mat[i][j]] for j in range(n_em)]

    def dfs(idx: int) -> int:
        if idx == npairs:
            sgn = 1
            for i in range(n_ep):
                seq = ()
                base = i * n_em
                for j in ep_js[i]:
                    seq += chosen[base + j]
                seq += ep_ext[i]
                sgn *= PERM4_SGN[seq]
            for j in range(n_em):
                seq = ()
                for i in em_is[j]:
                    seq += chosen[i * n_em + j]
                seq += em_ext[j]
                sgn *= PERM4_SGN[seq]
            return sgn
        i, j, m = pairs[idx]
        subs = SUBSETS[(ep_rem[i] & em_rem[j], m)]
        if not subs:
            return 0
        tot = 0
        pos = i * n_em + j
        for cm, comb in subs:
            ep_rem[i] ^= cm
            em_rem[j] ^= cm
            chosen[pos] = comb
            tot += dfs(idx + 1)
            ep_rem[i] ^= cm
            em_rem[j] ^= cm
        return tot

    return fact_mult * dfs(0)


def _canon_eps(n_ep: int, n_em: int, src_to_dst: list[int], ext_m_cols: tuple, ext_p_cols: tuple) -> int:
    off_p = 4 * n_ep
    off_m = 4 * n_em
    em_from_ext = [[] for _ in range(n_em)]
    for k, cm in enumerate(ext_m_cols):
        d = src_to_dst[off_p + k]
        if d >= off_m:
            if cm != ext_p_cols[d - off_m]:
                return 0
        else:
            em_from_ext[d >> 2].append((d & 3, cm))
    ep_to_em = [[[] for _ in range(n_em)] for _ in range(n_ep)]
    ep_to_ext = [[] for _ in range(n_ep)]
    for i in range(n_ep):
        base = i << 2
        row = ep_to_em[i]
        ext_i = ep_to_ext[i]
        for sl in range(4):
            d = src_to_dst[base + sl]
            if d >= off_m:
                ext_i.append((sl, ext_p_cols[d - off_m]))
            else:
                row[d >> 2].append((sl, d & 3))
    sgn = 1
    ep_ext = []
    for i in range(n_ep):
        order = []
        for j in range(n_em):
            for es, _ in ep_to_em[i][j]:
                order.append(es)
        cols = []
        for es, c in ep_to_ext[i]:
            order.append(es)
            cols.append(c)
        sgn *= PERM4_SGN[(order[0], order[1], order[2], order[3])]
        if len(cols) > 1:
            inv = 0
            for a in range(len(cols)):
                for b in range(a + 1, len(cols)):
                    if cols[a] == cols[b]:
                        return 0
                    if cols[a] > cols[b]:
                        inv ^= 1
            if inv:
                sgn = -sgn
            cols.sort()
        ep_ext.append(tuple(cols))
    em_ext = []
    for j in range(n_em):
        order = []
        for i in range(n_ep):
            for _, ms in ep_to_em[i][j]:
                order.append(ms)
        cols = []
        for ms, c in em_from_ext[j]:
            order.append(ms)
            cols.append(c)
        sgn *= PERM4_SGN[(order[0], order[1], order[2], order[3])]
        if len(cols) > 1:
            inv = 0
            for a in range(len(cols)):
                for b in range(a + 1, len(cols)):
                    if cols[a] == cols[b]:
                        return 0
                    if cols[a] > cols[b]:
                        inv ^= 1
            if inv:
                sgn = -sgn
            cols.sort()
        em_ext.append(tuple(cols))
    mat_flat = tuple(len(ep_to_em[i][j]) for i in range(n_ep) for j in range(n_em))
    return sgn * eps_bipartite(n_ep, n_em, mat_flat, tuple(ep_ext), tuple(em_ext))


def _eps_22_pair(n_ep: int, n_em: int, src_to_dst: list[int]) -> tuple[int, int]:
    off_p = 4 * n_ep
    off_m = 4 * n_em
    d0 = src_to_dst[off_p]
    d1 = src_to_dst[off_p + 1]
    if d0 >= off_m:
        if d0 == off_m:
            return (_canon_eps(n_ep, n_em, src_to_dst, (0, 1), (0, 1)), 0)
        return (0, _canon_eps(n_ep, n_em, src_to_dst, (1, 0), (0, 1)))
    if d1 >= off_m:
        if d1 == off_m + 1:
            return (_canon_eps(n_ep, n_em, src_to_dst, (0, 1), (0, 1)), 0)
        return (0, _canon_eps(n_ep, n_em, src_to_dst, (1, 0), (0, 1)))
    if (d0 >> 2) == (d1 >> 2):
        v = _canon_eps(n_ep, n_em, src_to_dst, (0, 1), (0, 1))
        return (v, -v)
    return (
        _canon_eps(n_ep, n_em, src_to_dst, (0, 1), (0, 1)),
        _canon_eps(n_ep, n_em, src_to_dst, (1, 0), (0, 1)),
    )


def parse_nickel(ni: str):
    parts = ni.split("|")
    require(parts[-1] == "", f"bad Nickel index {ni}")
    parts = parts[:-1]
    n = len(parts)
    ext = [0] * n
    edges = []
    for u, p in enumerate(parts):
        for ch in p:
            if ch == "e":
                ext[u] += 1
            else:
                edges.append((u, int(ch)))
    return n, tuple(ext), edges


def contract_deg2(n: int, ext: tuple[int, ...], edges: list[tuple[int, int]]):
    deg = list(ext)
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    d2 = [v for v in range(n) if deg[v] == 2]
    require(len(d2) == 1 and ext[d2[0]] == 0, "expected unique internal deg-2 vertex")
    vm = d2[0]
    nbrs = []
    new_edges = []
    for u, v in edges:
        if u == vm:
            nbrs.append(v)
        elif v == vm:
            nbrs.append(u)
        else:
            new_edges.append((u, v))
    require(len(nbrs) == 2, "bad deg-2 neighbors")
    new_edges.append((nbrs[0], nbrs[1]))
    remap = {v: (v if v < vm else v - 1) for v in range(n) if v != vm}
    return n - 1, tuple(ext[v] for v in range(n) if v != vm), [(remap[u], remap[v]) for u, v in new_edges]


def graph_sym(ni: str) -> Fraction:
    n, ext, edges = parse_nickel(ni)
    adj = [[0] * n for _ in range(n)]
    for u, v in edges:
        require(u != v, f"unexpected self-loop in {ni}")
        adj[u][v] += 1
        adj[v][u] += 1
    mult = 1
    for i in range(n):
        mult *= FACT[ext[i]]
        for j in range(i + 1, n):
            mult *= FACT[adj[i][j]]
    inv = [(ext[i], tuple(sorted(adj[i]))) for i in range(n)]
    cands = [[j for j in range(n) if inv[j] == inv[i]] for i in range(n)]
    used = [False] * n
    mp_v = [-1] * n
    cnt = 0

    def dfs(i: int) -> None:
        nonlocal cnt
        if i == n:
            cnt += 1
            return
        for j in cands[i]:
            if used[j]:
                continue
            ok = True
            for k in range(i):
                if adj[i][k] != adj[j][mp_v[k]]:
                    ok = False
                    break
            if ok:
                used[j] = True
                mp_v[i] = j
                dfs(i + 1)
                used[j] = False

    dfs(0)
    return F(FACT[sum(ext)], cnt * mult)


def is_2pt_sym(ni: str) -> bool:
    n, ext, edges = parse_nickel(ni)
    ev = [v for v, c in enumerate(ext) for _ in range(c)]
    if ev[0] == ev[1]:
        return True
    adj = [[0] * n for _ in range(n)]
    for u, v in edges:
        adj[u][v] += 1
        adj[v][u] += 1
    u0, v0 = ev[0], ev[1]
    others = [v for v in range(n) if v != u0 and v != v0]
    for perm in itertools.permutations(others):
        mp_v = {u0: v0, v0: u0}
        for a, b in zip(others, perm):
            mp_v[a] = b
        ok = True
        for i in range(n):
            mi = mp_v[i]
            for j in range(i, n):
                if adj[i][j] != adj[mi][mp_v[j]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return True
    return False


def is_bipartite(n: int, edges: list[tuple[int, int]]):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    col = [-1] * n
    for s in range(n):
        if col[s] != -1:
            continue
        col[s] = 0
        q = [s]
        while q:
            u = q.pop()
            for v in adj[u]:
                if col[v] == -1:
                    col[v] = 1 - col[u]
                    q.append(v)
                elif col[v] == col[u]:
                    return None
    return col


def contract_graph_su4(n: int, ext_cnt: tuple[int, ...], edges: list[tuple[int, int]],
                       mode: str, extra_nl: tuple[int, ...] = ()):
    """Exact SU(4)_L x SU(4)_R contraction; if extra_nl is given (for 4pt_22 or 2pt),
    simultaneously returns U(n_L) x U(4) (x=0) contractions for each n_L in extra_nl
    in the same single pass over dx == 0 orientations.
    """
    ext_verts = [v for v, c in enumerate(ext_cnt) for _ in range(c)]
    if mode == "4pt_22":
        raw_cw: dict[tuple, int] = defaultdict(int)
        for pc in itertools.combinations(range(4), 2):
            epv = [0] * n
            for s in pc:
                epv[ext_verts[s]] += 1
            raw_cw[tuple(epv)] += 1
        choice_weights: dict[tuple, int] = defaultdict(int)
        for epv, w in raw_cw.items():
            conj = tuple(ext_cnt[v] - epv[v] for v in range(n))
            choice_weights[epv if epv <= conj else conj] += w
        acc_u1: dict[tuple, int] = defaultdict(int)
        acc_u2: dict[tuple, int] = defaultdict(int)
        ex_u1 = {nl: [0] * (n + 1) for nl in extra_nl}
        ex_u2 = {nl: [0] * (n + 1) for nl in extra_nl}
    elif mode == "4pt_40":
        choice_weights = {tuple(ext_cnt): 1}
        acc_x: dict[tuple, int] = defaultdict(int)
    else:
        epv = [0] * n
        epv[ext_verts[0]] += 1
        choice_weights = {tuple(epv): 2}
        acc_g: dict[tuple, int] = defaultdict(int)
        ex_g = {nl: [0] * (n + 1) for nl in extra_nl}

    self_loops = [0] * n
    edge_groups: dict[tuple[int, int], int] = defaultdict(int)
    for u, v in edges:
        if u == v:
            self_loops[u] += 1
        else:
            edge_groups[(u, v) if u < v else (v, u)] += 1
    sl_mult = 1
    for m in self_loops:
        if m:
            sl_mult <<= m

    rem_edges = sorted(edge_groups.items())
    eg_list = []
    deg = [0] * n
    for (u, v), _ in rem_edges:
        deg[u] += 1
        deg[v] += 1
    while rem_edges:
        bi = min(range(len(rem_edges)),
                 key=lambda i: (min(deg[rem_edges[i][0][0]], deg[rem_edges[i][0][1]]),
                                max(deg[rem_edges[i][0][0]], deg[rem_edges[i][0][1]])))
        item = rem_edges.pop(bi)
        eg_list.append(item)
        deg[item[0][0]] -= 1
        deg[item[0][1]] -= 1

    neg = len(eg_list)
    eg_u = [u for (u, _), _ in eg_list]
    eg_v = [v for (_, v), _ in eg_list]
    eg_m = [m for _, m in eg_list]
    eg_opts = [[(r, binom(m, r)) for r in range(m + 1)] for m in eg_m]
    last_idx = [-1] * n
    for idx, ((u, v), _) in enumerate(eg_list):
        last_idx[u] = idx
        last_idx[v] = idx
    is_last_u = [last_idx[eg_u[i]] == i for i in range(neg)]
    is_last_v = [last_idx[eg_v[i]] == i for i in range(neg)]
    pow4 = [4 ** i for i in range(2 * n + 2)]
    pow_ex = {nl: [nl ** i for i in range(2 * n + 2)] for nl in extra_nl}
    max_nl_seen = 0

    for epv, cw in sorted(choice_weights.items()):
        base_out = [epv[v] + self_loops[v] for v in range(n)]
        if any(last_idx[v] == -1 and (base_out[v] & 1) for v in range(n)):
            continue
        orients = []
        cur_r = [0] * neg
        out_deg = list(base_out)

        def dfs_o(idx: int, ow: int) -> None:
            if idx == neg:
                orients.append((tuple(cur_r), tuple(out_deg), ow))
                return
            u = eg_u[idx]
            v = eg_v[idx]
            m = eg_m[idx]
            lu = is_last_u[idx]
            lv = is_last_v[idx]
            ou0 = out_deg[u]
            ov0 = out_deg[v]
            for r, bw in eg_opts[idx]:
                ou = ou0 + r
                ov = ov0 + m - r
                if (lu and (ou & 1)) or (lv and (ov & 1)):
                    continue
                out_deg[u] = ou
                out_deg[v] = ov
                cur_r[idx] = r
                dfs_o(idx + 1, ow * bw)
            out_deg[u] = ou0
            out_deg[v] = ov0

        dfs_o(0, cw * sl_mult)
        if mode != "4pt_40" and all(epv[v] * 2 == ext_cnt[v] for v in range(n)):
            folded = []
            for rt, od, ow in orients:
                rev = tuple(eg_m[i] - rt[i] for i in range(neg))
                if rt < rev:
                    folded.append((rt, od, ow * 2))
                elif rt == rev:
                    folded.append((rt, od, ow))
            orients = folded

        if mode == "4pt_22":
            kb1 = {}
            kb2 = {}
        else:
            kb = {}

        for rt, od, ow in orients:
            v2 = []
            vep = []
            vem = []
            for v in range(n):
                dv = od[v]
                if dv == 2:
                    v2.append(v)
                elif dv == 4:
                    vep.append(v)
                else:
                    vem.append(v)
            k = len(v2)
            n_ep = len(vep)
            n_em = len(vem)
            dx = n_ep + n_em
            off_p = n_ep << 2
            off_m = n_em << 2
            p_cur = [0] * n
            m_cur = [0] * n
            for i, v in enumerate(vep):
                p_cur[v] = i << 2
            for i, v in enumerate(vem):
                m_cur[v] = i << 2
            for i, v in enumerate(v2):
                p_cur[v] = off_p + (i << 1)
                m_cur[v] = off_m + (i << 1)
            p_to_m = [0] * (off_p + (k << 1))
            ext_m_to_m = []
            ep_idx = 0
            for v in range(n):
                for _ in range(epv[v]):
                    ph = p_cur[v]
                    p_cur[v] = ph + 1
                    p_to_m[ph] = -(1 + ep_idx)
                    ep_idx += 1
                for _ in range(ext_cnt[v] - epv[v]):
                    mh = m_cur[v]
                    m_cur[v] = mh + 1
                    ext_m_to_m.append(mh)
                for _ in range(self_loops[v]):
                    ph = p_cur[v]
                    p_cur[v] = ph + 1
                    mh = m_cur[v]
                    m_cur[v] = mh + 1
                    p_to_m[ph] = mh
            for idx in range(neg):
                u = eg_u[idx]
                v = eg_v[idx]
                m = eg_m[idx]
                r = rt[idx]
                for _ in range(r):
                    ph = p_cur[u]
                    p_cur[u] = ph + 1
                    mh = m_cur[v]
                    m_cur[v] = mh + 1
                    p_to_m[ph] = mh
                for _ in range(m - r):
                    ph = p_cur[v]
                    p_cur[v] = ph + 1
                    mh = m_cur[u]
                    m_cur[u] = mh + 1
                    p_to_m[ph] = mh

            nk = 1 << k
            full_mask = (1 << (k << 1)) - 1
            if dx == 0:
                if mode == "4pt_22":
                    em0, em1 = ext_m_to_m[0], ext_m_to_m[1]
                    fid = [0] * nk
                    fsw = [0] * nk
                    nl_arr = [0] * nk if extra_nl else None
                    for sig in range(nk):
                        vis = 0
                        mh = em0
                        while mh >= 0:
                            vis |= 1 << mh
                            mh = p_to_m[mh ^ ((sig >> (mh >> 1)) & 1)]
                        is_id = (mh == -1)
                        mh = em1
                        while mh >= 0:
                            vis |= 1 << mh
                            mh = p_to_m[mh ^ ((sig >> (mh >> 1)) & 1)]
                        rem = full_mask ^ vis
                        nl = 0
                        while rem:
                            nl += 1
                            idx = (rem & -rem).bit_length() - 1
                            while rem & (1 << idx):
                                rem ^= 1 << idx
                                idx = p_to_m[idx ^ ((sig >> (idx >> 1)) & 1)]
                        if is_id:
                            fid[sig] = pow4[nl]
                            if nl_arr is not None:
                                nl_arr[sig] = nl
                                if nl > max_nl_seen:
                                    max_nl_seen = nl
                        else:
                            fsw[sig] = pow4[nl]
                            if nl_arr is not None:
                                nl_arr[sig] = -1 - nl
                                if nl > max_nl_seen:
                                    max_nl_seen = nl
                    fwht_inplace(fid, k)
                    fwht_inplace(fsw, k)
                    b1 = kb1.get((k, 0))
                    if b1 is None:
                        b1 = [0] * (k + 1)
                        b2 = [0] * (k + 1)
                        kb1[(k, 0)] = b1
                        kb2[(k, 0)] = b2
                    else:
                        b2 = kb2[(k, 0)]
                    for t in range(nk):
                        w = POPCNT[t]
                        a = fid[t]
                        b = fsw[t]
                        b1[w] += ow * (a * a + b * b)
                        b2[w] += ow * (2 * a * b)
                    if extra_nl:
                        for nlv in extra_nl:
                            pe = pow_ex[nlv]
                            eid = [pe[v] if v >= 0 else 0 for v in nl_arr]
                            esw = [0 if v >= 0 else pe[-1 - v] for v in nl_arr]
                            fwht_inplace(eid, k)
                            fwht_inplace(esw, k)
                            eu1 = ex_u1[nlv]
                            eu2 = ex_u2[nlv]
                            for t in range(nk):
                                w = POPCNT[t]
                                eu1[w] += ow * (eid[t] * fid[t] + esw[t] * fsw[t])
                                eu2[w] += ow * (eid[t] * fsw[t] + esw[t] * fid[t])
                else:
                    em0 = ext_m_to_m[0]
                    fl = [0] * nk
                    nl_arr = [0] * nk if extra_nl else None
                    for sig in range(nk):
                        vis = 0
                        mh = em0
                        while mh >= 0:
                            vis |= 1 << mh
                            mh = p_to_m[mh ^ ((sig >> (mh >> 1)) & 1)]
                        rem = full_mask ^ vis
                        nl = 0
                        while rem:
                            nl += 1
                            idx = (rem & -rem).bit_length() - 1
                            while rem & (1 << idx):
                                rem ^= 1 << idx
                                idx = p_to_m[idx ^ ((sig >> (idx >> 1)) & 1)]
                        fl[sig] = pow4[nl]
                        if nl_arr is not None:
                            nl_arr[sig] = nl
                            if nl > max_nl_seen:
                                max_nl_seen = nl
                    fwht_inplace(fl, k)
                    bk = kb.get((k, 0))
                    if bk is None:
                        bk = [0] * (k + 1)
                        kb[(k, 0)] = bk
                    for t in range(nk):
                        a = fl[t]
                        bk[POPCNT[t]] += ow * a * a
                    if extra_nl:
                        for nlv in extra_nl:
                            pe = pow_ex[nlv]
                            el = [pe[v] for v in nl_arr]
                            fwht_inplace(el, k)
                            eg = ex_g[nlv]
                            for t in range(nk):
                                eg[POPCNT[t]] += ow * el[t] * fl[t]
            else:
                n_ext_m = len(ext_m_to_m)
                src_to_dst = [0] * (off_p + n_ext_m)
                if mode == "4pt_22":
                    fid = [0] * nk
                    fsw = [0] * nk
                else:
                    fl = [0] * nk
                for sig in range(nk):
                    vis = 0
                    for s in range(off_p):
                        mh = p_to_m[s]
                        while mh >= off_m:
                            idx = mh - off_m
                            vis |= 1 << idx
                            mh = p_to_m[off_p + (idx ^ ((sig >> (idx >> 1)) & 1))]
                        src_to_dst[s] = mh if mh >= 0 else (off_m - mh - 1)
                    for j in range(n_ext_m):
                        mh = ext_m_to_m[j]
                        while mh >= off_m:
                            idx = mh - off_m
                            vis |= 1 << idx
                            mh = p_to_m[off_p + (idx ^ ((sig >> (idx >> 1)) & 1))]
                        src_to_dst[off_p + j] = mh if mh >= 0 else (off_m - mh - 1)
                    rem = full_mask ^ vis
                    nl = 0
                    while rem:
                        nl += 1
                        idx = (rem & -rem).bit_length() - 1
                        while rem & (1 << idx):
                            rem ^= 1 << idx
                            idx = p_to_m[off_p + (idx ^ ((sig >> (idx >> 1)) & 1))] - off_m
                    p4 = pow4[nl]
                    if mode == "4pt_22":
                        cid, csw = _eps_22_pair(n_ep, n_em, src_to_dst)
                        fid[sig] = cid * p4
                        fsw[sig] = csw * p4
                    elif mode == "4pt_40":
                        fl[sig] = _canon_eps(n_ep, n_em, src_to_dst, (), (0, 1, 2, 3)) * p4
                    else:
                        fl[sig] = _canon_eps(n_ep, n_em, src_to_dst, (0,), (0,)) * p4
                key = (k, dx)
                if mode == "4pt_22":
                    b1 = kb1.get(key)
                    if b1 is None:
                        b1 = [0] * (k + 1)
                        b2 = [0] * (k + 1)
                        kb1[key] = b1
                        kb2[key] = b2
                    else:
                        b2 = kb2[key]
                    fwht_inplace(fid, k)
                    fwht_inplace(fsw, k)
                    for t in range(nk):
                        w = POPCNT[t]
                        a = fid[t]
                        b = fsw[t]
                        b1[w] += ow * (a * a + b * b)
                        b2[w] += ow * (2 * a * b)
                else:
                    bk = kb.get(key)
                    if bk is None:
                        bk = [0] * (k + 1)
                        kb[key] = bk
                    fwht_inplace(fl, k)
                    for t in range(nk):
                        a = fl[t]
                        bk[POPCNT[t]] += ow * a * a

        if mode == "4pt_22":
            for (k, dx), b1 in kb1.items():
                b2 = kb2[(k, dx)]
                km = KRAW[k]
                for r in range(k + 1):
                    row = km[r]
                    v1 = sum(row[w] * b1[w] for w in range(k + 1))
                    v2 = sum(row[w] * b2[w] for w in range(k + 1))
                    if v1:
                        acc_u1[(k - r, r, dx)] += v1
                    if v2:
                        acc_u2[(k - r, r, dx)] += v2
        elif mode == "4pt_40":
            for (k, dx), bk in kb.items():
                km = KRAW[k]
                for r in range(k + 1):
                    v = sum(km[r][w] * bk[w] for w in range(k + 1))
                    if v:
                        acc_x[(k - r, r, dx)] += v
        else:
            for (k, dx), bk in kb.items():
                km = KRAW[k]
                for r in range(k + 1):
                    v = sum(km[r][w] * bk[w] for w in range(k + 1))
                    if v:
                        acc_g[(k - r, r, dx)] += v

    if mode == "4pt_22":
        r1 = {m: F(v, 24) for m, v in acc_u1.items() if v}
        r2 = {m: F(v, 24) for m, v in acc_u2.items() if v}
        if not extra_nl:
            return r1, r2
        require(max_nl_seen <= n - 1, f"4pt_22 closed left loops {max_nl_seen} > {n - 1}")
        km = KRAW[n]
        ex_out = {}
        for nlv in extra_nl:
            eu1 = ex_u1[nlv]
            eu2 = ex_u2[nlv]
            ex_out[nlv] = (
                [F(sum(km[r][w] * eu1[w] for w in range(n + 1)), 24) for r in range(n + 1)],
                [F(sum(km[r][w] * eu2[w] for w in range(n + 1)), 24) for r in range(n + 1)],
            )
        return r1, r2, ex_out
    if mode == "4pt_40":
        return {m: F(v, 1) for m, v in acc_x.items() if v}
    rg = {m: F(v, 2) for m, v in acc_g.items() if v}
    if not extra_nl:
        return rg
    require(max_nl_seen <= n, f"2pt closed left loops {max_nl_seen} > {n}")
    km = KRAW[n]
    ex_out = {
        nlv: [F(sum(km[r][w] * ex_g[nlv][w] for w in range(n + 1)), 2) for r in range(n + 1)]
        for nlv in extra_nl
    }
    return rg, ex_out


# ---------- Certified arb/acb utilities ----------
def compute_z35_arb() -> flint.arb:
    """Rigorous enclosure of zeta_{3,5} = sum_{1 <= m < n} m^{-3} n^{-5}.
    Uses zeta(5, m+1) = 1/(4 m^4) - 1/(2 m^5) + sum_{k=1}^K c_k m^{-4-2k} + R_K(m),
    with c_k = B_{2k} (2k+3)! / ((2k)! 24) and |R_K(m)| <= 2 |c_K| m^{-4-2K}
    (from |B_{2K}(x - floor(x))| <= |B_{2K}| and f^{(2K)}(x) > 0 on [m, inf)).
    """
    m_cut = 160
    k_max = 18
    s = flint.arb(0)
    five = flint.arb(5)
    for m in range(1, m_cut + 1):
        s += five.zeta(flint.arb(m + 1)) / (flint.arb(m) ** 3)
    mp1 = flint.arb(m_cut + 1)
    s += flint.arb(7).zeta(mp1) / 4 - flint.arb(8).zeta(mp1) / 2
    last_ck = flint.arb(0)
    for k in range(1, k_max + 1):
        b2k = flint.arb(flint.fmpq.bernoulli(2 * k))
        ck = b2k * fa(F(ifact(2 * k + 3), ifact(2 * k) * 24))
        s += ck * flint.arb(7 + 2 * k).zeta(mp1)
        last_ck = ck
    # Exact Euler-Maclaurin remainder: |int_m^inf B_{2K}({x})/(2K)! f^{(2K)}(x) dx|
    # <= |B_{2K}|/(2K)! * (-f^{(2K-1)}(m)) = |c_K| m^{-4-2K}; use 2*|c_K| for margin.
    err = 2 * abs(last_ck) * flint.arb(7 + 2 * k_max).zeta(mp1)
    return arb_ball_err(s, err)


def build_zvals_arb() -> list[flint.arb]:
    z = {k: flint.arb(k).zeta() for k in (3, 4, 5, 6, 7, 8, 9)}
    z35 = compute_z35_arb()
    return [
        flint.arb(1), z[3], z[4], z[5], z[6], z[3] ** 2, z[7],
        z[3] * z[4], z[8], z[3] * z[5], z35, z[9], z[3] ** 3,
    ]


def tv_arb(tv: dict[int, Fraction], zv: list[flint.arb]) -> flint.arb:
    s = flint.arb(0)
    for i, v in tv.items():
        s += fa(v) * zv[i]
    return s


def refine_real_roots_arb(poly_qq: sp.Poly, bits: int = 120) -> list[flint.arb]:
    """Exact Sturm/Vincent isolation of all real roots of a squarefree/general QQ poly,
    refined to width <= 2^{-bits} and returned as sorted certified arb balls.
    """
    tol = R(1, 1 << bits)
    ivs = poly_qq.intervals(eps=tol)
    out = []
    for (a, b), mult in ivs:
        require(mult == 1, f"expected simple root, got mult={mult}")
        out.append(arb_iv(sp_to_frac(a), sp_to_frac(b)))
    return out


def certified_mat_eigs(mat: flint.arb_mat, tol_bits: int = 80) -> list[flint.acb]:
    cp = mat.charpoly()
    deg = cp.degree()
    acp = flint.acb_poly([flint.acb(cp[i]) for i in range(deg + 1)])
    tol = flint.arb(1) / (flint.arb(2) ** tol_bits)
    rts = acp.roots(tol=tol)
    require(len(rts) == deg and all(rt.is_finite() for rt in rts), "acb_poly.roots invalid")
    rts.sort(key=lambda z: (arb_sort_key(z.real), arb_sort_key(z.imag)))
    return rts


def sp_expr_to_arb(expr, subs_arb: dict) -> flint.arb:
    """Evaluate a rational-coefficient polynomial/rational SymPy expr in arb."""
    num, den = sp.fraction(sp.together(expr))
    syms = sorted(subs_arb.keys(), key=lambda s: s.name)

    def eval_p(p):
        if p.is_number:
            return sp_to_arb(p)
        pp = sp.Poly(p, *syms, domain="QQ")
        tot = flint.arb(0)
        for exps, c in pp.terms():
            tm = fa(F(int(c.numerator), int(c.denominator)))
            for sy, e in zip(syms, exps):
                if e:
                    tm *= ipow(subs_arb[sy], e)
            tot += tm
        return tot

    dv = eval_p(den)
    require(dv.is_finite() and abs(dv) > 0, "zero/non-finite denominator in sp_expr_to_arb")
    out = eval_p(num) / dv
    require(out.is_finite(), "non-finite result in sp_expr_to_arb")
    return out


def lpa6_formula(g1, g2, a, l1, l2, g3, b, rat=F):
    m2_d2 = -34 * g1 - rat(15, 2) * g2
    g_d3 = (
        rat(3, 2) * a ** 2 + 80 * g1 ** 2 + 30 * g1 * g2 + rat(15, 2) * g2 ** 2,
        -2 * a ** 2 + 24 * g1 * g2 + 26 * g2 ** 2,
        24 * a * g1 - 30 * a * g2,
    )
    g_d2 = (-54 * l1 - rat(15, 2) * l2, -9 * g3 - 20 * l2, -20 * b)
    l_d3 = (
        rat(15, 4) * a * b + 276 * g1 * l1 + 30 * g1 * l2 + 45 * g2 * l1 + 15 * g2 * l2,
        -7 * a * b + 36 * g1 * g3 + 140 * g1 * l2 + 45 * g2 * g3 + 72 * g2 * l1 + 79 * g2 * l2,
        4 * a * b + 60 * g1 * g3 + 45 * g2 * g3 + 48 * g2 * l2,
        72 * a * l1 - 30 * a * l2 + 140 * b * g1 - 15 * b * g2,
    )
    l_d4 = (
        -rat(99, 8) * a ** 2 * g1 - rat(45, 32) * a ** 2 * g2 - 232 * g1 ** 3
        - 90 * g1 ** 2 * g2 - 45 * g1 * g2 ** 2 - rat(15, 2) * g2 ** 3,
        rat(51, 2) * a ** 2 * g1 + rat(93, 8) * a ** 2 * g2 - 288 * g1 ** 2 * g2
        - 210 * g1 * g2 ** 2 - rat(147, 2) * g2 ** 3,
        -18 * a ** 2 * g1 - rat(39, 2) * a ** 2 * g2 - 216 * g1 * g2 ** 2 - 10 * g2 ** 3,
        -288 * a * g1 ** 2 + 180 * a * g1 * g2 + 45 * a * g2 ** 2,
    )
    return m2_d2, g_d2, g_d3, l_d3, l_d4


# ---------- Truncated power series (length N) ----------
def ps_add(a, b):
    return [a[i] + b[i] for i in range(len(a))]


def ps_sub(a, b):
    return [a[i] - b[i] for i in range(len(a))]


def ps_mul(a, b):
    n = len(a)
    out = []
    for i in range(n):
        s = a[0] * b[i]
        for j in range(1, i + 1):
            s += a[j] * b[i - j]
        out.append(s)
    return out


def ps_shift(a, sh, zero):
    n = len(a)
    return [zero] * sh + a[:n - sh]


def ps_pows(a, max_k, one, zero):
    n = len(a)
    res = [[one] + [zero] * (n - 1)]
    for _ in range(max_k):
        res.append(ps_mul(res[-1], a))
    return res


# ---------- Conformal-Borel-Leroy in certified arb ----------
def gamma_upper_int(b: int, t_cut: int) -> flint.arb:
    """Exact int_{t_cut}^inf t^b e^{-t} dt = b! e^{-t_cut} sum_{j=0}^b t_cut^j / j!."""
    s = F(0)
    for j in range(b + 1):
        s += F(t_cut ** j, ifact(j))
    return fa(ifact(b) * s) * (-flint.arb(t_cut)).exp()


def _cbl_moments_pt(ag: flint.arb, b: int, alpha: int, k_max: int) -> list[flint.arb]:
    t_cut = 160 + 4 * b
    if alpha == 0:
        tail = gamma_upper_int(b, t_cut)
    else:
        tail = gamma_upper_int(b, t_cut) + ag * gamma_upper_int(b + 1, t_cut)
    agc = flint.acb(ag)
    tol = flint.arb(1) / (flint.arb(2) ** 55)
    moms = []
    for m in range(k_max + 1):
        if m == 0 and alpha == 0:
            moms.append(fa(ifact(b)))
            continue

        def integrand(t, analytic, _m=m):
            sq = (1 + agc * t).sqrt(analytic=analytic)
            w = (sq - 1) / (sq + 1)
            val = ipow(t, b) * (-t).exp() * ipow(w, _m)
            if alpha == 1:
                hp = (sq + 1) / 2
                val = val * (hp * hp)
            return val

        iv = flint.acb.integral(integrand, 0, t_cut, rel_tol=tol, eval_limit=20000).real
        require(iv.is_finite() and tail.is_finite(), "non-finite cbl moment")
        # Tail is in [0, tail]
        moms.append(iv.union(iv + tail))
    return moms


def cbl_moments(ag: flint.arb, b: int, alpha: int, k_max: int) -> list[flint.arb]:
    """Certified moments M_m = int_0^inf t^b e^{-t} w(ag*t)^m (1-w)^{-2*alpha} dt
    for m = 0..k_max, where w(z) = (sqrt(1+z)-1)/(sqrt(1+z)+1), alpha in {0, 1}.
    Note (1-w)^{-2} = ((sqrt(1+z)+1)/2)^2 <= 1 + z for all z >= 0 (since sqrt(1+z) <= 1 + z/2
    and (1 + z + 2 sqrt(1+z) + 1)/4 <= (2 + z + 2 + z)/4 = 1 + z/2 <= 1 + z).
    For wide ag balls, uses monotonicity of w(ag*t) and (1-w)^{-2} in ag > 0.
    """
    require(ag > 0 and alpha in (0, 1) and b >= 0, "bad cbl_moments args")
    ag_lo = ag.lower()
    ag_hi = ag.upper()
    if ag_hi - ag_lo > ag_lo / (flint.arb(2) ** 70):
        mlo = _cbl_moments_pt(ag_lo, b, alpha, k_max)
        mhi = _cbl_moments_pt(ag_hi, b, alpha, k_max)
        return [mlo[m].union(mhi[m]) for m in range(k_max + 1)]
    return _cbl_moments_pt(ag, b, alpha, k_max)


def cbl_matrix(b: int, alpha: int, k_max: int) -> list[list[Fraction]]:
    mat = [[F(0)] * (k_max + 1) for _ in range(k_max + 1)]
    for k in range(k_max + 1):
        gk = ifact(k + b)
        p = 2 * k - 2 * alpha
        for m in range(k, k_max + 1):
            r = m - k
            cf = F(1)
            for j in range(r):
                cf *= F(p + j, j + 1)
            mat[m][k] = F(4 ** k, gk) * cf
    return mat


def cbl_apply(coeffs: list[flint.arb], a_lip: flint.arb, mat, moms, k_max: int) -> flint.arb:
    ca = [coeffs[k] / (a_lip ** k) for k in range(k_max + 1)]
    tot = flint.arb(0)
    for m in range(k_max + 1):
        um = flint.arb(0)
        for k in range(m + 1):
            if mat[m][k]:
                um += fa(mat[m][k]) * ca[k]
        tot += um * moms[m]
    require(tot.is_finite(), "non-finite cbl_apply")
    return tot


# ==============================================================================
# MAIN VERIFICATION SECTIONS
# ==============================================================================
def check_1_symmetry(basis, cplx_bgs, cplx_jets):
    print("=== [1] Proposition 1: Symmetry, invariant ring, O(32) branching ===")
    t = sp.Symbol("t")
    hs = sp.series(1 / ((1 - t ** 2) * (1 - t ** 4) ** 2 * (1 - t ** 6) * (1 - t ** 8)), t, 0, 11).removeO()
    expected_hs = [1, 0, 1, 0, 3, 0, 4, 0, 8, 0, 10]
    for k, ev in enumerate(expected_hs):
        require(sp.expand(hs).coeff(t, k) == ev, f"Hilbert series t^{k}")
    print(f"  Hilbert series [t^0..t^10] = {expected_hs}: PASS")

    # Traces and Gram matrix of 32-real-scalar quartic tensors (basis holds 4*lambda)
    exp_tr = (68, 32, 0)
    for r_i, td in enumerate(basis):
        tr_mat: dict[tuple[int, int], int] = defaultdict(int)
        for (i, j, k, l), v in td.items():
            # Verify full S_4 symmetry via adjacent transpositions
            require(td.get((j, i, k, l), 0) == v and td.get((i, k, j, l), 0) == v
                    and td.get((i, j, l, k), 0) == v, f"S4 symmetry r={r_i}")
            if k == l:
                tr_mat[(i, j)] += v
        for i in range(32):
            for j in range(32):
                want = 4 * exp_tr[r_i] if i == j else 0
                require(tr_mat.get((i, j), 0) == want, f"trace r={r_i} ({i},{j})")
    exp_g = ((34, 16, 0), (16, 34, 0), (0, 0, 3))
    for r_i in range(3):
        for s_i in range(3):
            dot = sum(v * basis[s_i].get(k, 0) for k, v in basis[r_i].items())
            require(F(dot, 16) == 384 * exp_g[r_i][s_i], f"Gram ({r_i},{s_i})")
    # Check Q1 = tI2 - (8/17) I1^2 orthogonality and norm
    require(F(16) - F(8, 17) * 34 == 0, "Q1 . I1^2")
    require(F(34) - 2 * F(8, 17) * 16 + F(8, 17) ** 2 * 34 == F(450, 17), "Q1 . Q1")
    print("  Traces = (68, 32, 0), Gram = 384*[[34,16,0],[16,34,0],[0,0,3]], ||Q1||^2/384 = 450/17: PASS")

    # Cross-check jet_b_exact quartic Hessians against 32-real-scalar basis on cplx_bgs[0]
    d0 = cplx_bgs[0]
    cv = [F(0)] * 32
    for i in range(4):
        cv[4 * i + i] = d0[i][0]
        cv[16 + 4 * i + i] = d0[i][1]
    j_i1, j_ti2, _, _, j_idet = jet_b_exact(d0)
    for r_i, (td, jh) in enumerate(zip(basis, (_jmul(j_i1, j_i1)[2], j_ti2[2], j_idet[2]))):
        hm = [[F(0)] * 32 for _ in range(32)]
        for (i, j, k, l), v in td.items():
            if cv[k] and cv[l]:
                hm[i][j] += F(v, 4) * cv[k] * cv[l]
        for i in range(32):
            for j in range(32):
                require(hm[i][j] == jh[i][j] * F(1, 2), f"jet vs basis r={r_i} ({i},{j})")

    # Check rank of 8 deg-8 invariants on 8 complex vs 8 real diagonal backgrounds
    v8_c = flint.fmpq_mat([[fq(j[0]) for j in jt[3]] for jt in cplx_jets])
    require(v8_c.det() != 0, "deg-8 rank 8 on complex diagonal backgrounds")
    real_bgs = [
        [(F(1), F(0)), (F(1), F(0)), (F(1), F(0)), (F(1), F(0))],
        [(F(1), F(0)), (F(1), F(0)), (F(1), F(0)), (F(-1), F(0))],
        [(F(1), F(0)), (F(0), F(0)), (F(0), F(0)), (F(0), F(0))],
        [(F(1), F(0)), (F(1), F(0)), (F(0), F(0)), (F(0), F(0))],
        [(F(1), F(0)), (F(1), F(0)), (F(1), F(0)), (F(0), F(0))],
        [(F(1), F(0)), (F(2), F(0)), (F(3), F(0)), (F(4), F(0))],
        [(F(1), F(0)), (F(2), F(0)), (F(3), F(0)), (F(-5), F(0))],
        [(F(1), F(0)), (F(3), F(0)), (F(2), F(0)), (F(2), F(0))],
    ]
    v8_r = flint.fmpq_mat([[fq(j[0]) for j in basis_jets(d)[3]] for d in real_bgs])
    require(v8_r.rank() == 7, f"expected real deg-8 rank 7, got {v8_r.rank()}")
    # Newton identity for e_4(p)
    p1, p2, p3, p4 = sp.symbols("p1 p2 p3 p4")
    s1 = p1 + p2 + p3 + p4
    s2 = p1 ** 2 + p2 ** 2 + p3 ** 2 + p4 ** 2
    s3 = p1 ** 3 + p2 ** 3 + p3 ** 3 + p4 ** 3
    s4 = p1 ** 4 + p2 ** 4 + p3 ** 4 + p4 ** 4
    e4_newt = (s1 ** 4 - 6 * s1 ** 2 * s2 + 8 * s1 * s3 + 3 * s2 ** 2 - 6 * s4) * R(1, 24)
    require(sp.expand(e4_newt - p1 * p2 * p3 * p4) == 0, "Newton e4 identity")
    print("  deg-8 rank: 8 (complex diagonal), 7 (real diagonal), Newton e4: PASS")

    # Harmonic sextic H6 = -(5/36) I1^3 + I1 I2 - (20/9) I3
    v4_3 = flint.fmpq_mat([[fq(j[0]) for j in cplx_jets[k][1]] for k in range(3)])
    require(v4_3.det() != 0, "V4 3x3 invertible")
    for jt in cplx_jets:
        d6 = jt[2]
        lap = F(0)
        for ci, j in zip((F(-5, 36), F(1), F(-20, 9)), d6[:3]):
            lap += ci * sum((j[2][a][a] for a in range(32)), F(0)) * F(1, 2)
        require(lap == 0, "Delta H6 != 0")
    h6_iso = F(-5, 36)
    h6_r2 = F(-5, 36) + F(1, 4)  # p=(1/2,1/2,0,0): I1=1, I2=1/4, I3=0
    require(h6_iso < 0 and h6_r2 == F(1, 9) and h6_r2 > 0, "H6 sign change")
    print(f"  Harmonic sextic H6: Delta H6 == 0, H6(iso)={h6_iso}, H6(r2)={h6_r2}: PASS")

    # Henriksson (2023) Eq. (2.57) large-N series at N = 32
    pi = flint.arb.pi()
    n32 = flint.arb(32)
    dt4_ln = 2 + fa(F(160, 3)) / (pi ** 2 * n32) - (-128 / pi ** 2 + fa(F(42496, 27)) / pi ** 4) / (n32 ** 2)
    print(f"  O(32) large-N Eq.(2.57) Delta_T4 = {fmt_a(dt4_ln, 10)}, y_44 = {fmt_a(3 - dt4_ln, 10)}")


def check_2_and_3_cone_and_1loop():
    print("\n=== [2] Theorem 1 & Theorem 2: Stability cone, vacua, Hessians, 1-loop RG ===")
    u1, u2, x, q, z, lam = sp.symbols("u1 u2 x q z lam")
    # Facet matrix and extreme rays
    fm = sp.Matrix([[1, 1, 0], [1, R(1, 4), R(-1, 8)], [1, R(1, 4), R(1, 8)]])
    require(fm.det() == R(-3, 16), "facet matrix det")
    rays = [(1, -1, 6), (1, -1, -6), (-1, 4, 0)]
    for idx, (ry, want) in enumerate(zip(rays, [(0, 0, R(3, 2)), (0, R(3, 2), 0), (3, 0, 0)])):
        got = tuple((fm * sp.Matrix(ry)))
        require(got == want, f"extreme ray {idx}")
    f1, f2, f3 = u1 + u2, u1 + u2 * R(1, 4) - x * R(1, 8), u1 + u2 * R(1, 4) + x * R(1, 8)
    v0 = u1 + R(8, 17) * u2
    require(sp.expand(R(5, 17) * f1 + R(6, 17) * f2 + R(6, 17) * f3 - v0) == 0, "v0 in facet basis")
    # Check 16 y0^2 - R^2 >= 0 on dC (x >= 0):
    # On f2 = 0 (q >= -1/6): y0/x = sqrt(34)*(1/8 + 15/68 q), R^2/x^2 = 450/17 q^2 + 3
    diff_iso = sp.expand(16 * 34 * (R(1, 8) + R(15, 68) * q) ** 2 - (R(450, 17) * q ** 2 + 3))
    require(sp.expand(diff_iso - (30 * q + R(11, 2))) == 0, "16 y0^2 - R^2 on iso facet")
    require(diff_iso.subs(q, R(-1, 6)) == R(1, 2), "ridge value of 16 y0^2 - R^2")
    # On f1 = 0 (q <= -1/6): y0/x = sqrt(34)*(-9/17 q)
    diff_r1 = sp.expand(16 * 34 * (R(-9, 17) * q) ** 2 - (R(450, 17) * q ** 2 + 3))
    require(sp.expand(diff_r1 - (126 * q ** 2 - 3)) == 0, "16 y0^2 - R^2 on r1 facet")
    require(diff_r1.subs(q, R(-1, 6)) == R(1, 2), "ridge value r1")
    # Exact extrema of w^2 = v0^2 / R^2 on dC
    w2_iso = (R(1, 8) + R(15, 68) * q) ** 2 / (R(450, 17) * q ** 2 + 3)
    w2_r1 = (R(-9, 17) * q) ** 2 / (R(450, 17) * q ** 2 + 3)
    require(w2_iso.subs(q, R(-1, 6)) == R(9, 4318) and w2_r1.subs(q, R(-1, 6)) == R(9, 4318), "w2 ridge")
    require(sp.solve(sp.numer(sp.factor(sp.diff(w2_iso, q))), q) == [R(-17, 30), R(1, 5)], "w2_iso crit")
    require(w2_iso.subs(q, R(1, 5)) == R(23, 3264) and F(23, 3264) < F(9, 850), "w2 max iso")
    require(sp.solve(sp.numer(sp.factor(sp.diff(w2_r1, q))), q) == [0], "w2_r1 crit")
    require(sp.limit(w2_iso, q, sp.oo) == R(1, 544) and sp.limit(w2_r1, q, -sp.oo) == R(9, 850), "w2 limits")
    require(R(1, 544) * 34 == R(1, 16) and R(9, 850) * 34 == R(9, 25), "w_hat bounds 1/4 and 3/5")
    print("  Simplicial cone, 3 extreme rays, 16*y0^2 - R^2 = 30q+11/2 (iso) & 126q^2-3 (r1), w_hat in [1/4, 3/5]: PASS")

    # 32-mode exact Hessians via jet_b_exact at I1 = 1
    def sym_hess(d):
        i1, ti2, _, _, idet = jet_b_exact(d)
        i1_2 = _jmul(i1, i1)
        require(i1[0] == 1, "I1 != 1")
        return sp.Matrix(32, 32, lambda a, b: (
            R(i1_2[2][a][b].numerator, 2 * i1_2[2][a][b].denominator) * u1
            + R(ti2[2][a][b].numerator, 2 * ti2[2][a][b].denominator) * u2
            + R(idet[2][a][b].numerator, 2 * idet[2][a][b].denominator) * x
        ))

    def check_spec(hmat, expected_list, label):
        # Verify H is symmetric and factor each connected-component block charpoly over QQ[u1,u2,x]
        require(hmat == hmat.T, f"{label} symmetric")
        seen = [False] * 32
        got_m = [0] * len(expected_list)
        for s0 in range(32):
            if seen[s0]:
                continue
            comp = []
            stk = [s0]
            seen[s0] = True
            while stk:
                u = stk.pop()
                comp.append(u)
                for v in range(32):
                    if not seen[v] and hmat[u, v] != 0:
                        seen[v] = True
                        stk.append(v)
            comp.sort()
            bcp = hmat.extract(comp, comp).charpoly(lam).as_expr()
            for idx, (ev, _) in enumerate(expected_list):
                while sp.expand(bcp.subs(lam, ev)) == 0:
                    quo, rem = sp.div(bcp, lam - ev, lam)
                    require(sp.expand(rem) == 0, f"{label} rem")
                    bcp = sp.expand(quo)
                    got_m[idx] += 1
            require(sp.expand(bcp - 1) == 0, f"{label} leftover {bcp}")
        require(got_m == [m for _, m in expected_list] and sum(got_m) == 32, f"{label} mults {got_m}")

    h_im = sym_hess([(F(1, 2), F(0))] * 4)
    check_spec(h_im, [
        (6 * u1 + R(3, 2) * u2 + R(3, 4) * x, 1),
        (2 * u1 + R(3, 2) * u2 - R(1, 4) * x, 15),
        (2 * u1 + R(1, 2) * u2 + R(1, 4) * x, 15),
        (2 * u1 + R(1, 2) * u2 - R(3, 4) * x, 1),
    ], "SU(4)_V I/2")
    h_ip = sym_hess([(F(1, 2), F(0)), (F(1, 2), F(0)), (F(1, 2), F(0)), (F(-1, 2), F(0))])
    check_spec(h_ip, [
        (6 * u1 + R(3, 2) * u2 - R(3, 4) * x, 1),
        (2 * u1 + R(3, 2) * u2 + R(1, 4) * x, 15),
        (2 * u1 + R(1, 2) * u2 - R(1, 4) * x, 15),
        (2 * u1 + R(1, 2) * u2 + R(3, 4) * x, 1),
    ], "SU(4)_V diag(1,1,1,-1)/2")
    h_r1 = sym_hess([(F(1), F(0)), (F(0), F(0)), (F(0), F(0)), (F(0), F(0))])
    check_spec(h_r1, [(6 * (u1 + u2), 1), (2 * (u1 + u2), 13), (2 * u1, 18)], "rank-1")

    # 1-loop beta & Gildener-Weinberg identity on facets
    b1_1 = 80 * u1 ** 2 + 64 * u1 * u2 + 12 * u2 ** 2 + 2 * x ** 2
    b2_1 = 24 * u1 * u2 + 32 * u2 ** 2 - 2 * x ** 2
    bx_1 = 24 * x * (u1 - u2)
    h_ip_f = h_ip.subs(u1, -u2 * R(1, 4) + x * R(1, 8))
    tr2_ip = sp.expand((h_ip_f * h_ip_f).trace())
    require(sp.expand(tr2_ip - (15 * (u2 + x * R(1, 2)) ** 2 + x ** 2)) == 0, "tr(H^2) iso")
    require(sp.expand(tr2_ip - (60 * u2 ** 2 + 60 * u2 * x + 19 * x ** 2) * R(1, 4)) == 0, "tr(H^2) iso form")
    bf2 = sp.expand((b1_1 + b2_1 * R(1, 4) - bx_1 * R(1, 8)).subs(u1, -u2 * R(1, 4) + x * R(1, 8)))
    require(sp.expand(bf2 - tr2_ip * R(1, 2)) == 0, "GW iso")
    h_r1_f = h_r1.subs(u1, -u2)
    tr2_r1 = sp.expand((h_r1_f * h_r1_f).trace())
    require(sp.expand(tr2_r1 - 72 * u2 ** 2) == 0, "tr(H^2) r1")
    bf1 = sp.expand((b1_1 + b2_1).subs(u1, -u2))
    require(sp.expand(bf1 - 36 * u2 ** 2) == 0, "GW r1")
    # Ridge values at u2 = -x/6
    require(sp.expand(bf1.subs(u2, -x * R(1, 6)) - x ** 2) == 0, "ridge bf1")
    require(sp.expand(bf2.subs(u2, -x * R(1, 6)) - R(4, 3) * x ** 2) == 0, "ridge bf2")
    # Fubini-Lipatov d=4 action S_1[rho_*] = 16 pi^2
    rr = sp.Symbol("rr", positive=True)
    rho = 4 * sp.sqrt(3) / (1 + rr ** 2)
    lap_rho = sp.diff(rho, rr, 2) + 3 * sp.diff(rho, rr) / rr
    require(sp.simplify(lap_rho + rho ** 3 * R(1, 6)) == 0, "Fubini-Lipatov EL")
    s1_fl = 2 * sp.pi ** 2 * sp.integrate((R(1, 2) * sp.diff(rho, rr) ** 2 - R(1, 24) * rho ** 4) * rr ** 3, (rr, 0, sp.oo))
    require(sp.simplify(s1_fl - 16 * sp.pi ** 2) == 0, "Fubini-Lipatov action 16 pi^2")
    print("  32-mode Hessians, GW beta(f)=tr(H^2)/2, ridge (x^2, 4x^2/3), Fubini-Lipatov 16*pi^2: PASS")

    # CP (2004) Eq. (A2): u = 4 u1, v = 4 u2, w = x
    uc, vc, wc = sp.symbols("uc vc wc")
    sub_cp = {u1: uc * R(1, 4), u2: vc * R(1, 4), x: wc}
    require(sp.expand(4 * b1_1.subs(sub_cp, simultaneous=True) - (20 * uc ** 2 + 16 * uc * vc + 3 * vc ** 2 + 8 * wc ** 2)) == 0, "CP A2 u")
    require(sp.expand(4 * b2_1.subs(sub_cp, simultaneous=True) - (8 * vc ** 2 + 6 * uc * vc - 8 * wc ** 2)) == 0, "CP A2 v")
    require(sp.expand(bx_1.subs(sub_cp, simultaneous=True) - (6 * uc * wc - 6 * vc * wc)) == 0, "CP A2 w")

    # All 8 complex 1-loop FPs (rescaled by eps)
    b1, b2, bx = -u1 + b1_1, -u2 + b2_1, -x + bx_1
    jac = sp.Matrix([b1, b2, bx]).jacobian([u1, u2, x])
    fps = [
        ("Gaussian", (0, 0, 0), (-1, -1, -1)),
        ("O(32)", (R(1, 80), 0, 0), (1, R(-7, 10), R(-7, 10))),
    ]
    for sg in (1, -1):
        s26 = sg * sp.I * sp.sqrt(26)
        fps.append((f"U4({sg:+d})", (R(-7, 1240) + s26 * R(1, 310), R(11, 310) - s26 * R(3, 1240), 0),
                    (1, R(78, 155) + s26 * R(44, 155), R(-308, 155) + s26 * R(21, 155))))
    for sg in (1, -1):
        s13 = sg * sp.I * sp.sqrt(13)
        u2s = R(-25, 1272) + s13 * R(1, 424)
        for sx in (1, -1):
            fps.append((f"SU4({sg:+d},{sx:+d})", (R(7, 318) + s13 * R(1, 424), u2s, sx * 2 * sp.sqrt(7) * u2s),
                        (1, R(39, 53) + s13 * R(25, 53), R(-350, 159) + s13 * R(14, 53))))
    for nm, (p1, p2, p3), (e1, e2, e3) in fps:
        pt = {u1: p1, u2: p2, x: p3}
        for be in (b1, b2, bx):
            require(sp.expand(be.subs(pt, simultaneous=True)) == 0, f"1L FP res {nm}")
        cp = jac.subs(pt, simultaneous=True).charpoly(lam).as_expr()
        require(sp.expand(cp - (lam - e1) * (lam - e2) * (lam - e3)) == 0, f"1L FP charpoly {nm}")
    # Verify exact elimination polynomials (so no 9th root; also Bezout 2^3 = 8)
    require(sp.expand(72 * b1.subs({u1: (1 - 32 * u2) * R(1, 24), x: 0}, simultaneous=True)
                      - (4960 * u2 ** 2 - 352 * u2 + 7)) == 0, "U4 quad")
    require(sp.expand(b2.subs(u1, u2 + R(1, 24)) - (56 * u2 ** 2 - 2 * x ** 2)) == 0, "SU4 plane")
    require(sp.expand(72 * b1.subs({u1: u2 + R(1, 24), x: 2 * sp.sqrt(7) * u2}, simultaneous=True)
                      - (15264 * u2 ** 2 + 600 * u2 + 7)) == 0, "SU4 quad")
    # Rychkov-Stergiou bound S <= N/8 = 4 at O(32)
    require(F(384 * 34, 80 ** 2) == F(51, 25) and F(51, 25) < 4, "RS bound O(32)")
    print("  CP (2004) Eq.(A2), all 8 complex 1-loop FPs & exact eigenvalues, S_O(32)=51/25<4: PASS")

    # O(32)-orthogonal basis & Lyapunov gap
    v0s, v1s, v2s = sp.symbols("v0s v1s v2s")
    sv = {u1: v0s - R(8, 17) * v1s, u2: v1s, x: v2s}
    r2 = R(450, 17) * v1s ** 2 + 3 * v2s ** 2
    bv0 = sp.expand((b1_1 + R(8, 17) * b2_1).subs(sv, simultaneous=True))
    bv1 = sp.expand(b2_1.subs(sv, simultaneous=True))
    bv2 = sp.expand(bx_1.subs(sv, simultaneous=True))
    require(sp.expand(bv0 - (80 * v0s ** 2 + R(6, 17) * r2)) == 0, "bv0")
    require(sp.expand(bv1 - (24 * v0s * v1s + R(352, 17) * v1s ** 2 - 2 * v2s ** 2)) == 0, "bv1")
    require(sp.expand(bv2 - (24 * v0s * v2s - R(600, 17) * v1s * v2s)) == 0, "bv2")
    c3 = sp.expand(R(450, 17) * v1s * bv1 + 3 * v2s * bv2 - 24 * v0s * r2)
    require(sp.expand(c3 - (R(158400, 289) * v1s ** 3 - R(2700, 17) * v1s * v2s ** 2)) == 0, "C3")
    # phi(z) = C3^2 / R^6 for z = v2^2 / v1^2 >= 0
    phi_z = sp.cancel((R(158400, 289) - R(2700, 17) * z) ** 2 / (R(450, 17) + 3 * z) ** 3)
    dphi = sp.factor(sp.diff(phi_z, z))
    require(sp.solve(sp.numer(dphi), z) == [R(176, 51), 28], f"dphi roots {dphi}")
    require(phi_z.subs(z, 0) == R(61952, 3825), "phi(0)")
    require(phi_z.subs(z, R(176, 51)) == 0, "phi(176/51)")
    require(phi_z.subs(z, 28) == R(60000, 5321), "phi(28)")
    require(F(61952, 3825) > F(60000, 5321), "phi(0) > phi(28)")
    require(R(61952, 3825) - 4 * 56 * R(6, 17) == R(-14144, 225), "disc gap z=0")
    require(R(60000, 5321) - 4 * 56 * R(6, 17) == R(-21216, 313), "disc gap z=28")
    # Angular ODE dq/dt = -(b2*x - u2*bx)/x^2
    dq = sp.expand((-(b2_1 * x - u2 * bx_1)).subs(u2, q * x) / x ** 2)
    require(sp.expand(dq - (-2 * x * (28 * q ** 2 - 1))) == 0, "dq/dt")
    require(sp.expand(dq.subs(q, R(-1, 6)) - R(4, 9) * x) == 0, "dq/dt at ridge")
    # Exact q_* in arb
    s34 = flint.arb(34).sqrt()
    a_q = 56 / s34
    b_q = 12 / s34
    c_q = fa(F(61952, 3825)).sqrt()
    q_star = (a_q + b_q - ((a_q - b_q) ** 2 + c_q ** 2).sqrt()) / 2
    # Check exact algebraic identity: q_* = (34 - sqrt(484 + 34*61952/(4*3825)))/sqrt(34)
    # (a-b)^2 + c^2 = 44^2/34 + 61952/3825 = 968/17 + 61952/3825 = 279752/3825
    require(F(44 ** 2, 34) + F(61952, 3825) == F(279752, 3825), "q_star radicand")
    require(q_star > fa(F(15549, 10000)) and q_star < fa(F(15550, 10000)), "q_star enclosure")
    print(f"  C3^2/R^6 max = 61952/3825 < 1344/17, q_* = {fmt_a(q_star, 12)}: PASS")
    return q_star, b_q


def check_4_six_loop(basis, zv):
    print("\n=== [3] Theorem 3 & Proposition 2: Exact 1- to 6-loop MS-bar RG ===")
    raw = KP6_DATA.strip()
    sha = hashlib.sha256(raw.encode("ascii")).hexdigest()
    require(sha == KP6_SHA256, "KP6_DATA SHA-256 mismatch")

    z2_recs = []
    z4_recs = []
    for line in raw.split("\n"):
        kind, ls, js, ni, syms, cg32s, ps = line.split(" ")
        poles = {}
        for part in ps.split(";"):
            pks, tvs = part.split(":")
            poles[int(pks)] = parse_tvec(tvs)
        rec = (int(ls), int(js), ni, F(syms), F(cg32s), poles)
        if kind == "Z2":
            z2_recs.append(rec)
        else:
            z4_recs.append(rec)
    require(len(z2_recs) == 67 and len(z4_recs) == 788, "KP6 graph counts")

    # Verify Sym(G) = E_G! / |Aut(G)| on all 855 graphs and BP n_l counts
    z4_nz = [0] * 7
    z2_leg = [0] * 7
    z2_asym = [0] * 7
    for l_ord, _, ni, sym, _, poles in z2_recs:
        require(graph_sym(ni) == sym, f"Sym(G) Z2 {ni}")
        if 1 in poles:
            if is_2pt_sym(ni):
                z2_leg[l_ord] += 1
            else:
                z2_leg[l_ord] += 2
                z2_asym[l_ord] += 1
    for l_ord, _, ni, sym, _, poles in z4_recs:
        require(graph_sym(ni) == sym, f"Sym(G) Z4 {ni}")
        if 1 in poles:
            z4_nz[l_ord] += 1
    nl_tot = [z4_nz[l_ord] + z2_leg[l_ord] for l_ord in range(1, 7)]
    require(z4_nz[1:] == [1, 1, 6, 19, 95, 502], "Z4 nonzero 1/eps counts")
    require(z2_asym[1:] == [0, 0, 0, 0, 4, 19], "Z2 asymmetric counts")
    require(nl_tot == [1, 2, 7, 23, 110, 571], "BP n_l counts")
    print(f"  855/855 Sym(G) verified; n_l = {nl_tot}; asym 2-pt = {z2_asym[1:]}: PASS")

    # Contract all Z4, Z2, and dummy-field Z1 (plus U(n)xU(4) for n in (1,2,3,5,6,7) on 1/eps!=0!)
    extra_nl = (1, 2, 3, 5, 6, 7)
    f_poles = [{(l_ord, k): {} for l_ord in range(1, 7) for k in range(1, l_ord + 1)} for _ in range(3)]
    f_prim = [{l_ord: {} for l_ord in range(1, 7)} for _ in range(3)]
    c_poles = {(l_ord, k): {} for l_ord in range(1, 7) for k in range(1, l_ord + 1)}
    d_poles = {(l_ord, k): {} for l_ord in range(1, 7) for k in range(1, l_ord + 1)}
    un_b1 = {nv: {l_ord: [flint.arb(0)] * (l_ord + 2) for l_ord in range(1, 7)} for nv in range(1, 8)}
    un_b2 = {nv: {l_ord: [flint.arb(0)] * (l_ord + 2) for l_ord in range(1, 7)} for nv in range(1, 8)}
    un_g = {nv: {l_ord: [flint.arb(0)] * (l_ord + 1) for l_ord in range(1, 7)} for nv in range(1, 8)}

    prim_cnt = [0] * 7
    bip_prims = []
    bip_nz = [0] * 7
    k34_contrib = {}
    z1_cache = {}
    z4_factors_small = {}

    for l_ord, j_idx, ni, sym, cg32, poles in z4_recs:
        n, ext, edges = parse_nickel(ni)
        # Verify graph-theoretic primitivity <=> single 1/eps pole on ALL 788 Z4 graphs
        require(max(ext) <= 2 and all(u != v for u, v in edges), f"bad Z4[{l_ord},{j_idx}]")
        is_prim = True
        for mask in range(1, (1 << n) - 1):
            sz = mask.bit_count()
            if sz >= 2:
                ein = sum(1 for u, v in edges if (mask & (1 << u)) and (mask & (1 << v)))
                if 4 * sz - 2 * ein < 6:
                    is_prim = False
                    break
        require(is_prim == (list(poles.keys()) == [1]), f"prim iff single-pole Z4[{l_ord},{j_idx}]")
        has_p1 = (1 in poles)
        if has_p1:
            p1, p2, ex_out = contract_graph_su4(n, ext, edges, "4pt_22", extra_nl)
        else:
            p1, p2 = contract_graph_su4(n, ext, edges, "4pt_22")
        px = contract_graph_su4(n, ext, edges, "4pt_40")
        require(p1.get((l_ord + 1, 0, 0), F(0)) == cg32 * (6 ** l_ord), f"CG Z4[{l_ord},{j_idx}]")
        require(p2.get((l_ord + 1, 0, 0), F(0)) == 0, f"CG u2 Z4[{l_ord},{j_idx}]")
        if l_ord <= 4 and has_p1:
            z4_factors_small[ni] = (p1, p2, px)
        ss = (1 if (l_ord & 1) else -1) * sym
        for pk, zd in poles.items():
            for mon, fv in p1.items():
                padd_mon(f_poles[0][(l_ord, pk)], mon, zd, ss * fv)
            for mon, fv in p2.items():
                padd_mon(f_poles[1][(l_ord, pk)], mon, zd, ss * fv)
            for mon, fv in px.items():
                padd_mon(f_poles[2][(l_ord, pk)], mon, zd, ss * fv)
        if has_p1:
            ca = fa(2 * l_ord * ss) * tv_arb(poles[1], zv)
            for r in range(l_ord + 2):
                un_b1[4][l_ord][r] += ca * fa(p1.get((l_ord + 1 - r, r, 0), F(0)))
                un_b2[4][l_ord][r] += ca * fa(p2.get((l_ord + 1 - r, r, 0), F(0)))
            for nlv in extra_nl:
                e1, e2 = ex_out[nlv]
                for r in range(l_ord + 2):
                    if e1[r]:
                        un_b1[nlv][l_ord][r] += ca * fa(e1[r])
                    if e2[r]:
                        un_b2[nlv][l_ord][r] += ca * fa(e2[r])
            col = is_bipartite(n, edges)
            if col is not None:
                bip_nz[l_ord] += 1
            if is_prim:
                prim_cnt[l_ord] += 1
                zd = poles[1]
                for mon, fv in p1.items():
                    padd_mon(f_prim[0][l_ord], mon, zd, 2 * l_ord * ss * fv)
                for mon, fv in p2.items():
                    padd_mon(f_prim[1][l_ord], mon, zd, 2 * l_ord * ss * fv)
                for mon, fv in px.items():
                    padd_mon(f_prim[2][l_ord], mon, zd, 2 * l_ord * ss * fv)
                if col is not None:
                    bip_prims.append((l_ord, j_idx, ni))
                    if l_ord == 6:
                        require(px.get((0, 0, 7), F(0)) == 576, "K_{3,4} group factor")
                        k34_contrib = {k: v * (2 * l_ord * ss * 576) for k, v in zd.items()}
        # Dummy-field Z1 (all poles)
        for vm in range(n):
            if ext[vm] == 2:
                ext2 = list(ext)
                ext2[vm] = 0
                nc, extc, edgesc = contract_deg2(n, tuple(ext2), edges)
                gk = (nc, extc, tuple(sorted((min(u, v), max(u, v)) for u, v in edgesc)))
                pg = z1_cache.get(gk)
                if pg is None:
                    pg = contract_graph_su4(nc, extc, edgesc, "2pt")
                    z1_cache[gk] = pg
                for pk, zd in poles.items():
                    for mon, fv in pg.items():
                        padd_mon(d_poles[(l_ord, pk)], mon, zd, ss * F(1, 6) * fv)

    for l_ord, j_idx, ni, sym, cg32, poles in z2_recs:
        n, ext, edges = parse_nickel(ni)
        pg, ex_out = contract_graph_su4(n, ext, edges, "2pt", extra_nl)
        require(pg.get((l_ord, 0, 0), F(0)) == cg32 * (6 ** l_ord), f"CG Z2[{l_ord},{j_idx}]")
        ss = (-1 if (l_ord & 1) else 1) * sym
        for pk, zd in poles.items():
            for mon, fv in pg.items():
                padd_mon(c_poles[(l_ord, pk)], mon, zd, ss * fv)
        if 1 in poles:
            ca = fa(-l_ord * ss) * tv_arb(poles[1], zv)
            for r in range(l_ord + 1):
                un_g[4][l_ord][r] += ca * fa(pg.get((l_ord - r, r, 0), F(0)))
            for nlv in extra_nl:
                eg = ex_out[nlv]
                for r in range(l_ord + 1):
                    if eg[r]:
                        un_g[nlv][l_ord][r] += ca * fa(eg[r])
    print("  855/855 per-graph O(32) C_G(32) verified: PASS")

    # Assemble RG functions
    gam = {}
    gam1 = {}
    gam_m2 = {}
    beta = [{}, {}, {}]
    gvars = [{(1, 0, 0): {0: F(1)}}, {(0, 1, 0): {0: F(1)}}, {(0, 0, 1): {0: F(1)}}]
    for l_ord in range(1, 7):
        gam[l_ord] = padd({}, c_poles[(l_ord, 1)], F(-l_ord))
        gam1[l_ord] = padd({}, d_poles[(l_ord, 1)], F(-2 * l_ord))
        gam_m2[l_ord] = padd(padd({}, gam1[l_ord], F(-1)), gam[l_ord], F(2))
        for i in range(3):
            beta[i][l_ord] = padd(padd({}, f_poles[i][(l_ord, 1)], F(2 * l_ord)),
                                  pmul(gam[l_ord], gvars[i], F(4)))

    # All 75 't Hooft pole equations
    th_cnt = 0
    for l_ord in range(2, 7):
        for k in range(1, l_ord):
            for i in range(3):
                lhs = padd({}, f_poles[i][(l_ord, k + 1)], F(2 * l_ord))
                rhs = {}
                for ll in range(1, l_ord - k + 1):
                    fk = f_poles[i][(l_ord - ll, k)]
                    if not fk:
                        continue
                    for m in range(3):
                        rhs = padd(rhs, pmul(beta[m][ll], pdiff(fk, m)))
                    if gam[ll]:
                        rhs = padd(rhs, pmul(gam[ll], fk, F(-4)))
                require(padd(lhs, rhs, F(-1)) == {}, f"'t Hooft Z4[{i}] L={l_ord} k={k+1}")
                th_cnt += 1
            lhs = padd({}, c_poles[(l_ord, k + 1)], F(2 * l_ord))
            rhs = {}
            for ll in range(1, l_ord - k + 1):
                ck = c_poles[(l_ord - ll, k)]
                if not ck:
                    continue
                for m in range(3):
                    rhs = padd(rhs, pmul(beta[m][ll], pdiff(ck, m)))
                if gam[ll]:
                    rhs = padd(rhs, pmul(gam[ll], ck, F(-2)))
            require(padd(lhs, rhs, F(-1)) == {}, f"'t Hooft Z2 L={l_ord} k={k+1}")
            th_cnt += 1
            lhs = padd({}, d_poles[(l_ord, k + 1)], F(2 * l_ord))
            rhs = {}
            for ll in range(1, l_ord - k + 1):
                dk = d_poles[(l_ord - ll, k)]
                if not dk:
                    continue
                for m in range(3):
                    rhs = padd(rhs, pmul(beta[m][ll], pdiff(dk, m)))
                if gam1[ll]:
                    rhs = padd(rhs, pmul(gam1[ll], dk, F(-1)))
            require(padd(lhs, rhs, F(-1)) == {}, f"'t Hooft Z1 L={l_ord} k={k+1}")
            th_cnt += 1
    require(th_cnt == 75, "expected 75 't Hooft equations")
    print("  75/75 't Hooft pole equations (L=2..6, 1/eps^2..1/eps^6, Z4[0..2]/Z2/Z1): PASS")

    # O(32) T_4 degeneracy, 8/17 shift identities, and x-parity
    for l_ord in range(1, 7):
        require(beta[1][l_ord].get((l_ord, 1, 0), {}) == beta[2][l_ord].get((l_ord, 0, 1), {}), f"T4 L={l_ord}")
        require(padd({}, {(0, 0, 0): gam[l_ord].get((l_ord - 1, 1, 0), {})})
                == padd({}, {(0, 0, 0): gam[l_ord].get((l_ord, 0, 0), {})}, F(8 * l_ord, 17)), f"gam shift L={l_ord}")
        require(padd({}, {(0, 0, 0): gam_m2[l_ord].get((l_ord - 1, 1, 0), {})})
                == padd({}, {(0, 0, 0): gam_m2[l_ord].get((l_ord, 0, 0), {})}, F(8 * l_ord, 17)), f"gm2 shift L={l_ord}")
        bv0 = padd({(0, 0, 0): beta[0][l_ord].get((l_ord, 1, 0), {})},
                   {(0, 0, 0): beta[1][l_ord].get((l_ord, 1, 0), {})}, F(8, 17))
        require(bv0 == padd({}, {(0, 0, 0): beta[0][l_ord].get((l_ord + 1, 0, 0), {})}, F(8 * (l_ord + 1), 17)),
                f"bv0 shift L={l_ord}")
        for (a, b, c) in list(beta[0][l_ord]) + list(beta[1][l_ord]) + list(gam[l_ord]) + list(gam_m2[l_ord]):
            require(c % 2 == 0, "even x parity")
        for (a, b, c) in beta[2][l_ord]:
            require(c % 2 == 1, "odd x parity")
    print("  O(32) T_4 degeneracy, 8/17 shift identities, and x-parity (L=1..6): PASS")

    # KP (2017) O(32) exact check
    arr_map = {"bu1": beta[0], "gam": gam, "gam_m2": gam_m2}
    for line in KP_O32_DATA.strip().split("\n"):
        key, ls, tvs = line.split(" ")
        l_ord = int(ls)
        deg = l_ord + 1 if key == "bu1" else l_ord
        require(arr_map[key][l_ord][(deg, 0, 0)] == parse_tvec(tvs), f"KP O(32) {key} L={l_ord}")

    # ONdata.m exact 6-loop Delta_T4(32) check (using exact tvec series mod eps^7)
    def tser_mul(a, b, deg):
        out = [{} for _ in range(deg + 1)]
        for i in range(deg + 1):
            if not a[i]:
                continue
            for j in range(deg + 1 - i):
                if b[j]:
                    tadd(out[i + j], tmul(a[i], b[j]), F(1))
        return out

    b_o = [None] + [beta[0][l_ord][(l_ord + 1, 0, 0)] for l_ord in range(1, 7)]
    b_t4 = [None] + [beta[2][l_ord][(l_ord, 0, 1)] for l_ord in range(1, 7)]
    u_c = [{} for _ in range(7)]
    for k in range(1, 7):
        rhs = {0: F(1)} if k == 1 else {}
        up = [dict(d) for d in u_c]
        for l_ord in range(2, k + 1):
            up = tser_mul(up, u_c, k)
            if up[k]:
                tadd(rhs, tmul(b_o[l_ord], up[k]), F(-1))
        u_c[k] = {tk: v * F(1, 80) for tk, v in rhs.items()}
    dt4 = [{0: F(4)}, {0: F(-2)}, {}, {}, {}, {}, {}]
    up = [{0: F(1)}] + [{} for _ in range(6)]
    for l_ord in range(1, 7):
        up = tser_mul(up, u_c, 6)
        for k in range(l_ord, 7):
            if up[k]:
                tadd(dt4[k], tmul(b_t4[l_ord], up[k]), F(1))
    for line in ON_T4_DATA.strip().split("\n"):
        ks, tvs = line.split(" ")
        require(dt4[int(ks)] == parse_tvec(tvs), f"ONdata Delta_T4(32) eps^{ks}")
    print("  KP (2017) O(32) (L=1..6) & ONdata.m Delta_T4(32) (eps^0..eps^6): PASS")

    # CP (2004) Eqs. (9)-(10) at n=m=4 (3-loop U(4)xU(4), u=4 u1, v=4 u2 => multiply by 4^3=64 at L=3)
    cp_u3 = {
        (4, 0, 0): {0: F(740 + 461 * 16 + 33 * 256, 16) * 64, 1: F(33 + 15 * 16) * 64},
        (3, 1, 0): {0: F(2 * (659 * 4 + 79 * 64), 8) * 64, 1: F(48 * 8) * 64},
        (2, 2, 0): {0: F(2619 + 1210 * 16 + 460 * 16 + 3 * 256, 16) * 64, 1: F(18 * (7 + 16)) * 64},
        (1, 3, 0): {0: F(15 * 2 * (20 * 4 + 64), 4) * 64, 1: F(36 * 8) * 64},
        (0, 4, 0): {0: F(425 + 40 * 16 + 153 * 16, 16) * 64, 1: F(6 * (4 + 16)) * 64},
    }
    cp_v3 = {
        (3, 1, 0): {0: F(821 + 184 * 16 - 13 * 256, 8) * 64, 1: F(12 * (7 + 16)) * 64},
        (2, 2, 0): {0: F(2 * (1591 * 4 - 35 * 64), 16) * 64, 1: F(72 * 8) * 64},
        (1, 3, 0): {0: F(211 + 18 * 16 + 73 * 16, 2) * 64, 1: F(24 * (4 + 16)) * 64},
        (0, 4, 0): {0: F(2 * (295 * 4 + 13 * 64), 16) * 64, 1: F(9 * 8) * 64},
    }
    for mon, tv in cp_u3.items():
        require(beta[0][3][mon] == tv, f"CP Eq.(9) {mon}")
    for mon, tv in cp_v3.items():
        require(beta[1][3][mon] == tv, f"CP Eq.(10) {mon}")
    # Steudtner (2020) Eqs. (4.8) & (4.12) at n=4 (alpha_u = 4 u2, alpha_v = 16 u1)
    nn = 4
    au, av = 4, 16
    st_g3 = {
        (0, 3, 0): {0: -4 * (1 + F(4, nn ** 2)) * au ** 3},
        (1, 2, 0): {0: -F(6, nn ** 2) * (7 + F(3, nn ** 2)) * au ** 2 * av},
        (2, 1, 0): {0: -F(12, nn ** 2) * (1 + F(4, nn ** 2)) * au * av ** 2},
        (3, 0, 0): {0: -F(2, nn ** 2) * (1 + F(5, nn ** 2) + F(4, nn ** 4)) * av ** 3},
    }
    st_gam4 = {
        (0, 4, 0): {0: 10 * (1 + F(45, nn ** 2) + F(20, nn ** 4)) * au ** 4},
        (1, 3, 0): {0: F(80, nn ** 2) * (7 + F(26, nn ** 2)) * au ** 3 * av},
        (2, 2, 0): {0: -F(60, nn ** 2) * (2 - F(51, nn ** 2) - F(17, nn ** 4)) * au ** 2 * av ** 2},
        (3, 1, 0): {0: -F(80, nn ** 2) * (1 - F(9, nn ** 2) - F(25, nn ** 4)) * au * av ** 3},
        (4, 0, 0): {0: -F(10, nn ** 2) * (1 - F(8, nn ** 2) - F(34, nn ** 4) - F(25, nn ** 6)) * av ** 4},
    }
    for mon, tv in st_g3.items():
        require(gam[3][mon] == tv, f"Steudtner Eq.(4.8) {mon}")
    for mon, tv in st_gam4.items():
        require(gam[4][mon] == tv, f"Steudtner Eq.(4.12) {mon}")
    # BPV (2003) Eqs. (4.5)-(4.7) exact 2-loop 3D MZM (c_V = 2/3, c_G = 16/27; u1=ub/80, u2=vb/80, x=wb/20)
    bpv2 = [
        {(3, 0, 0): F(-751, 5400), (2, 1, 0): F(-4, 27), (1, 2, 0): F(-553, 5400),
         (1, 0, 2): F(-41, 225), (0, 3, 0): F(-1, 25), (0, 1, 2): F(-2, 75)},
        {(2, 1, 0): F(-553, 5400), (1, 2, 0): F(-4, 27), (1, 0, 2): F(2, 25),
         (0, 3, 0): F(-73, 1350), (0, 1, 2): F(2, 45)},
        {(2, 0, 1): F(-553, 5400), (1, 1, 1): F(-11, 1350), (0, 2, 1): F(61, 2700),
         (0, 0, 3): F(4, 225)},
    ]
    sc_g = (80, 80, 20)
    for i in range(3):
        b2v = padd({}, f_poles[i][(2, 1)], F(4))
        b2m = padd(padd({}, b2v, F(2, 3)), pmul(gam[2], gvars[i], F(64, 27)))
        require(set(b2m.keys()) == set(bpv2[i].keys()), f"BPV 2L keys {i}")
        for (a, b, c), tv in b2m.items():
            got = tv[0] * F(sc_g[i], (80 ** a) * (80 ** b) * (20 ** c))
            require(got == bpv2[i][(a, b, c)], f"BPV 2L {i} {(a,b,c)}")
    print("  CP Eqs.(9)-(10), Steudtner Eqs.(4.8)&(4.12), BPV Eqs.(4.5)-(4.7) (15/15): PASS")

    # Flat-metric gradient checks
    gmat = ((34, 16, 0), (16, 34, 0), (0, 0, 3))

    def is_grad(vec) -> bool:
        w = []
        for i in range(3):
            wi = {}
            for j in range(3):
                if gmat[i][j]:
                    wi = padd(wi, vec[j], F(gmat[i][j]))
            w.append(wi)
        for i in range(3):
            for j in range(i + 1, 3):
                if padd(pdiff(w[i], j), pdiff(w[j], i), F(-1)):
                    return False
        return True

    for l_ord in (1, 2):
        require(is_grad([beta[i][l_ord] for i in range(3)]), f"full grad L={l_ord}")
    for l_ord in range(1, 7):
        require(is_grad([f_prim[i][l_ord] for i in range(3)]), f"prim grad L={l_ord}")
    for l_ord, tnm in ((3, "z3"), (4, "z5"), (5, "z7"), (6, "z9"), (6, "z3**3")):
        ti = TIDX[tnm]
        sub = [{m: {ti: tv[ti]} for m, tv in beta[i][l_ord].items() if ti in tv} for i in range(3)]
        require(is_grad(sub), f"grad L={l_ord} {tnm}")
    print("  Flat-metric gradient: full L=1,2; prim L=1..6; z3(3),z5(4),z7(5),z9&z3^3(6): PASS")

    # 2-loop breaking of x = +- 2 sqrt(7) u2
    u1, u2, x = sp.symbols("u1 u2 x")
    b2_2 = sum(R(tv[0].numerator, tv[0].denominator) * u1 ** a * u2 ** b * x ** c for (a, b, c), tv in beta[1][2].items())
    bx_2 = sum(R(tv[0].numerator, tv[0].denominator) * u1 ** a * u2 ** b * x ** c for (a, b, c), tv in beta[2][2].items())
    require(sp.expand((bx_2 - 2 * sp.sqrt(7) * b2_2).subs(x, 2 * sp.sqrt(7) * u2) - 576 * sp.sqrt(7) * u2 ** 3) == 0,
            "2L breaking of invariant plane")
    print("  2-loop invariant-plane breaking: (bx^(2) - 2*sqrt(7)*bu2^(2))|_{x=2*sqrt(7)*u2} = 576*sqrt(7)*u2^3: PASS")

    # Primitive bipartiteness, K_{3,4}, and brute-force 4x4 Latin squares
    require(prim_cnt[1:] == [1, 0, 1, 1, 3, 10], "primitive counts")
    require(bip_prims == [(1, 1, "ee11|ee|"), (6, 153, "e123|456|456|456|e|e|e|")], "bipartite primitives")
    require(bip_nz[1:] == [1, 0, 3, 2, 20, 21], "bipartite Z4 counts")
    perms = list(itertools.permutations(range(4)))
    ls_tot = 0
    ls_even = 0
    for c0 in perms:
        if any(c0[i] == i for i in range(4)):
            continue
        for c1 in perms:
            if any(c1[i] == i or c1[i] == c0[i] for i in range(4)):
                continue
            c2 = tuple(({0, 1, 2, 3} - {c0[i], c1[i], i}).pop() for i in range(4))
            if len(set(c2)) != 4:
                continue
            ls_tot += 1
            sg = PERM4_SGN[c0] * PERM4_SGN[c1] * PERM4_SGN[c2]
            for i in range(4):
                sg *= PERM4_SGN[(c0[i], c1[i], c2[i], i)]
            if sg == 1:
                ls_even += 1
    require(ls_tot == 24 and ls_even == 24 and ls_even ** 2 == 576, "Latin squares")
    bx6_x7 = beta[2][6][(0, 0, 7)]
    for tnm in ("z9", "z3**3", "z3*z4"):
        require(TIDX[tnm] not in bx6_x7, f"unexpected {tnm} in bx6[x^7]")
    for tnm in ("z8", "z3*z5", "z35"):
        ti = TIDX[tnm]
        require(bx6_x7[ti] == k34_contrib[ti], f"K34 weight-8 {tnm}")
    # Also verify absent primitive transcendentals in pure-x / u_i x^L at L=3,4,5
    require(TIDX["z3"] not in beta[0][3][(0, 0, 4)] and TIDX["z3"] not in beta[1][3][(0, 0, 4)], "L3 x^4 no z3")
    require(TIDX["z3"] not in beta[2][3][(1, 0, 3)] and TIDX["z3"] not in beta[2][3][(0, 1, 3)], "L3 u x^3 no z3")
    require(TIDX["z5"] not in beta[2][4][(0, 0, 5)] and TIDX["z4"] not in beta[2][4][(0, 0, 5)], "L4 x^5 no z4,z5")
    require(TIDX["z7"] not in beta[0][5][(0, 0, 6)] and TIDX["z7"] not in beta[1][5][(0, 0, 6)], "L5 x^6 no z7")
    require(TIDX["z7"] not in beta[2][5][(1, 0, 5)] and TIDX["z7"] not in beta[2][5][(0, 1, 5)], "L5 u x^5 no z7")
    print(f"  Primitives {prim_cnt[1:]} (788/788 prim<=>single-pole), bipartite {bip_nz[1:]}, unique L>=2 bip prim Z4[6,153] (K_{{3,4}}), "
          "24/24 even Latin squares (576), weight-8 exact match: PASS")
    print(f"  K_{{3,4}} contrib to bx^(6)[x^7] = {tvec_fmt(k34_contrib)}")

    # Independent exact-integer 32-real-scalar sparse contraction (L=1..3 all + W4 + all 19 L=4 pure-x)
    nis_123 = [ni for l_ord, _, ni, _, _, pl in z4_recs if l_ord <= 3 and 1 in pl]
    nis_w4 = [ni for l_ord, _, ni, _, _, pl in z4_recs if l_ord == 4 and 1 in pl and TIDX["z5"] in pl[1]]
    require(len(nis_123) == 8 and len(nis_w4) == 1, "expected 8 L<=3 + 1 W4")
    for (u1v, u2v, xv), nis in (((1, -2, 3), nis_123 + nis_w4), ((2, 3, -1), nis_123)):
        spt = make_sparse_slices(basis, u1v, u2v, xv)
        for ni in nis:
            p1, p2, px = z4_factors_small[ni]
            eu1 = sum((v * (u1v ** a) * (u2v ** b) * (xv ** c) for (a, b, c), v in p1.items()), F(0))
            eu2 = sum((v * (u1v ** a) * (u2v ** b) * (xv ** c) for (a, b, c), v in p2.items()), F(0))
            ex = sum((v * (u1v ** a) * (u2v ** b) * (xv ** c) for (a, b, c), v in px.items()), F(0))
            for pr, want in (((0, 0, 0, 0), 6 * (eu1 + eu2)), ((0, 0, 5, 5), 2 * eu1),
                             ((0, 5, 10, 15), ex * F(1, 2)), ((0, 5, 26, 31), -ex * F(1, 2)),
                             ((0, 1, 4, 5), eu2)):
                require(contract_real_probe(spt, ni, pr) == want, f"real32 {ni} {pr}")
    spt_x = make_sparse_slices(basis, 0, 0, 1)
    nis_4 = [ni for l_ord, _, ni, _, _, pl in z4_recs if l_ord == 4 and 1 in pl]
    require(len(nis_4) == 19, "expected 19 L=4 Z4 graphs")
    for ni in nis_4:
        p1, p2, px = z4_factors_small[ni]
        eu1 = p1.get((0, 0, 5), F(0))
        eu2 = p2.get((0, 0, 5), F(0))
        ex = px.get((0, 0, 5), F(0))
        for pr, want in (((0, 0, 0, 0), 6 * (eu1 + eu2)), ((0, 0, 5, 5), 2 * eu1),
                         ((0, 5, 10, 15), ex * F(1, 2)), ((0, 5, 26, 31), -ex * F(1, 2)),
                         ((0, 1, 4, 5), eu2)):
            require(contract_real_probe(spt_x, ni, pr) == want, f"real32 pure-x {ni} {pr}")
    print("  Independent 32-real-scalar exact-int check ((8 L<=3 x2 + W4 + 19 L=4 pure-x) x5 probes): PASS")

    # U(1)xU(4) = O(8) and 6-loop n_+(4, 4-eps) in certified arb
    tol30 = flint.arb(1) / (flint.arb(10) ** 30)
    kp_o8 = {}
    for line in KP_O8_DATA.strip().split("\n"):
        key, ls, tvs = line.split(" ")
        require(key == "bu1", "KP_O8_DATA key")
        kp_o8[int(ls)] = tv_arb(parse_tvec(tvs), zv)
    require(len(kp_o8) == 6, "KP_O8_DATA count")
    for nv in range(1, 8):
        for l_ord in range(2, 7):
            for r in range(l_ord + 1):
                un_b1[nv][l_ord][r] += 4 * un_g[nv][l_ord][r]
                un_b2[nv][l_ord][r + 1] += 4 * un_g[nv][l_ord][r]
    for l_ord in range(1, 7):
        c0 = un_b1[1][l_ord][0]
        require_zero_ball(c0 - kp_o8[l_ord], tol30, f"U(1)xU(4) O(8) c0 L={l_ord}")
        require_zero_ball(un_b2[1][l_ord][0], tol30, f"U(1)xU(4) b2[0] L={l_ord}")
        for r in range(l_ord + 2):
            diff = (un_b1[1][l_ord][r] + un_b2[1][l_ord][r]) - c0 * binom(l_ord + 1, r)
            require_zero_ball(diff, tol30, f"U(1)xU(4) L={l_ord} r={r}")

    # Exact Vandermonde inverse over Q for n = 1..7
    vm = flint.fmpq_mat([[flint.fmpq(i ** j) for j in range(7)] for i in range(1, 8)])
    vminv = vm.inv()

    def fit_n(arr, l_ord, r):
        return [sum((flint.arb(vminv[j, i]) * arr[i + 1][l_ord][r] for i in range(7)), flint.arb(0))
                for j in range(7)]

    p1c = {l_ord: [fit_n(un_b1, l_ord, r) for r in range(l_ord + 2)] for l_ord in range(1, 7)}
    p2c = {l_ord: [fit_n(un_b2, l_ord, r) for r in range(1, l_ord + 2)] for l_ord in range(1, 7)}
    z0 = flint.arb(0)
    o1 = flint.arb(1)

    def ac(v):
        return [v, z0, z0, z0, z0, z0]

    def eval_np(cs, ns):
        res = ac(z0)
        for c in reversed(cs):
            res = ps_add(ps_mul(res, ns), ac(c))
        return res

    def eval_f_un(us, vs, ns):
        f1 = [-v for v in us]
        f2 = ac(-o1)
        f1u = ac(-o1)
        f1v = ac(z0)
        f2u = ac(z0)
        f2v = ac(z0)
        up = ps_pows(us, 7, o1, z0)
        vp = ps_pows(vs, 7, o1, z0)
        for l_ord in range(1, 7):
            sh = l_ord - 1
            for b in range(l_ord + 2):
                a = l_ord + 1 - b
                cn = eval_np(p1c[l_ord][b], ns)
                f1 = ps_add(f1, ps_shift(ps_mul(cn, ps_mul(up[a], vp[b])), sh, z0))
                if a:
                    f1u = ps_add(f1u, ps_shift(ps_mul([a * w for w in cn], ps_mul(up[a - 1], vp[b])), sh, z0))
                if b:
                    f1v = ps_add(f1v, ps_shift(ps_mul([b * w for w in cn], ps_mul(up[a], vp[b - 1])), sh, z0))
            for bm in range(l_ord + 1):
                a = l_ord - bm
                cn = eval_np(p2c[l_ord][bm], ns)
                f2 = ps_add(f2, ps_shift(ps_mul(cn, ps_mul(up[a], vp[bm])), sh, z0))
                if a:
                    f2u = ps_add(f2u, ps_shift(ps_mul([a * w for w in cn], ps_mul(up[a - 1], vp[bm])), sh, z0))
                if bm:
                    f2v = ps_add(f2v, ps_shift(ps_mul([bm * w for w in cn], ps_mul(up[a], vp[bm - 1])), sh, z0))
        return f1, f2, ps_sub(ps_mul(f1u, f2v), ps_mul(f1v, f2u))

    # Exact 1-loop U(n)xU(4) saddle-node at n0 = 20 + 6*sqrt(10)
    # f1 = -u + 4(4n+4) u^2 + 8(n+4) u v + 12 v^2, f2 = -1 + 24 u + 4(n+4) v
    # Substitute u = (1 - 4(n+4)v)/24 into f1; quadratic A v^2 + B v + C = 0, v0 = -B/(2A)
    n0 = 20 + 6 * flint.arb(10).sqrt()
    s_np = n0 + 4
    a_un = 4 * (4 * n0 + 4) * (s_np / 6) ** 2 - 8 * s_np * (s_np / 6) + 12
    b_un = s_np / 6 - 8 * (4 * n0 + 4) * (s_np / 144) + 8 * s_np / 24
    v0_un = -b_un / (2 * a_un)
    u0_un = (1 - 4 * s_np * v0_un) / 24
    # Exact analytic Jacobian of (f1, f2, f3) at eps=0 wrt (u, v, n) via SymPy
    us_s, vs_s, ns_s = sp.symbols("us_s vs_s ns_s")
    f1s = -us_s + 4 * (4 * ns_s + 4) * us_s ** 2 + 8 * (ns_s + 4) * us_s * vs_s + 12 * vs_s ** 2
    f2s = -1 + 24 * us_s + 4 * (ns_s + 4) * vs_s
    f3s = sp.diff(f1s, us_s) * sp.diff(f2s, vs_s) - sp.diff(f1s, vs_s) * sp.diff(f2s, us_s)
    j0s = sp.Matrix([f1s, f2s, f3s]).jacobian([us_s, vs_s, ns_s])
    sub_un = {us_s: u0_un, vs_s: v0_un, ns_s: n0}
    j0m = flint.arb_mat([[sp_expr_to_arb(j0s[i, j], sub_un) for j in range(3)] for i in range(3)])
    us, vs, ns = ac(u0_un), ac(v0_un), ac(n0)
    for k in range(1, 6):
        r1, r2, r3 = eval_f_un(us, vs, ns)
        sol = j0m.solve(flint.arb_mat([[-r1[k]], [-r2[k]], [-r3[k]]]))
        us[k], vs[k], ns[k] = sol[0, 0], sol[1, 0], sol[2, 0]
    r1, r2, r3 = eval_f_un(us, vs, ns)
    for rr in (r1, r2, r3):
        for k in range(6):
            require_zero_ball(rr[k], tol30, f"n+(4) residual k={k}")
    require(all(c.is_finite() for c in ns), "n+(4) finite")
    print("  U(1)xU(4)=O(8) (L=1..6, binomial collapse + KP O(8) beta, arb |diff|<1e-30): PASS")
    print("  n_+(4, 4-eps) [eps^0..eps^5]: " + ", ".join(fmt_a(c, 10) for c in ns))
    psums = [sum(ns[:k + 1], z0) for k in range(6)]
    print("  n_+(4, 3) partial sums M=0..5: " + ", ".join(fmt_a(c, 8) for c in psums))

    # 6-loop formal eps-expansions of O(32), U4xU4(+), SU4xSU4(+,+) in certified acb
    ba = [{l_ord: {m: tv_arb(tv, zv) for m, tv in beta[i][l_ord].items()} for l_ord in range(1, 7)} for i in range(3)]
    ga = {l_ord: {m: tv_arb(tv, zv) for m, tv in gam[l_ord].items()} for l_ord in range(2, 7)}
    gma = {l_ord: {m: tv_arb(tv, zv) for m, tv in gam_m2[l_ord].items()} for l_ord in range(1, 7)}
    cz = flint.acb(0)
    co = flint.acb(1)

    def cc(v):
        return [flint.acb(v), cz, cz, cz, cz, cz]

    def eval_ps(d, gp):
        res = cc(0)
        for (a, b, c), v in d.items():
            vc = flint.acb(v)
            tm = ps_mul(gp[0][a], ps_mul(gp[1][b], gp[2][c]))
            res = [res[k] + vc * tm[k] for k in range(6)]
        return res

    def fp_series(name, g0, eig0_list):
        gs = [cc(g0[i]) for i in range(3)]

        def res_fn(gs_):
            gp = [ps_pows(gs_[i], 7, co, cz) for i in range(3)]
            out = []
            for i in range(3):
                r = [-w for w in gs_[i]]
                for l_ord in range(1, 7):
                    r = ps_add(r, ps_shift(eval_ps(ba[i][l_ord], gp), l_ord - 1, cz))
                out.append(r)
            return out

        def jac_fn(gs_):
            gp = [ps_pows(gs_[i], 7, co, cz) for i in range(3)]
            jm = [[cc(-1 if i == j else 0) for j in range(3)] for i in range(3)]
            for i in range(3):
                for l_ord in range(1, 7):
                    sh = l_ord - 1
                    for (a, b, c), v in ba[i][l_ord].items():
                        if a:
                            tm = ps_mul(gp[0][a - 1], ps_mul(gp[1][b], gp[2][c]))
                            jm[i][0] = ps_add(jm[i][0], ps_shift([flint.acb(v * a) * w for w in tm], sh, cz))
                        if b:
                            tm = ps_mul(gp[0][a], ps_mul(gp[1][b - 1], gp[2][c]))
                            jm[i][1] = ps_add(jm[i][1], ps_shift([flint.acb(v * b) * w for w in tm], sh, cz))
                        if c:
                            tm = ps_mul(gp[0][a], ps_mul(gp[1][b], gp[2][c - 1]))
                            jm[i][2] = ps_add(jm[i][2], ps_shift([flint.acb(v * c) * w for w in tm], sh, cz))
            return jm

        jm0 = jac_fn(gs)
        m0 = flint.acb_mat([[jm0[i][j][0] for j in range(3)] for i in range(3)])
        for k in range(1, 6):
            rs = res_fn(gs)
            sol = m0.solve(flint.acb_mat([[-rs[0][k]], [-rs[1][k]], [-rs[2][k]]]))
            for i in range(3):
                gs[i][k] = sol[i, 0]
        for r in res_fn(gs):
            for k in range(6):
                require_zero_ball(r[k], tol30, f"fp_series {name} res k={k}")
        jm = jac_fn(gs)
        print(f"  FP series {name}:")
        if name == "O(32)":
            print("    u1*/e   : " + ", ".join(fmt_a(w.real, 10) for w in gs[0]))
            print("    om_S/e  : " + ", ".join(fmt_a(w.real, 10) for w in jm[0][0]))
            print("    om_T4/e : " + ", ".join(fmt_a(w.real, 10) for w in jm[2][2]))
            om_out = [w.real for w in jm[2][2]]
        else:
            for nm, s in zip(("u1*/e", "u2*/e", "x*/e"), gs):
                print(f"    {nm:8s}: " + ", ".join(fmt_c(w, 7) for w in s))
            # Solve charpoly(jm)(lam(eps)) = 0 order by order for each exact simple l0!
            # det(lam I - jm) = lam^3 - tr lam^2 + c2 lam - det
            tr_s = ps_add(ps_add(jm[0][0], jm[1][1]), jm[2][2])
            c2_s = ps_add(
                ps_add(ps_sub(ps_mul(jm[0][0], jm[1][1]), ps_mul(jm[0][1], jm[1][0])),
                       ps_sub(ps_mul(jm[0][0], jm[2][2]), ps_mul(jm[0][2], jm[2][0]))),
                ps_sub(ps_mul(jm[1][1], jm[2][2]), ps_mul(jm[1][2], jm[2][1])),
            )
            det_s = ps_add(
                ps_sub(
                    ps_mul(jm[0][0], ps_sub(ps_mul(jm[1][1], jm[2][2]), ps_mul(jm[1][2], jm[2][1]))),
                    ps_mul(jm[0][1], ps_sub(ps_mul(jm[1][0], jm[2][2]), ps_mul(jm[1][2], jm[2][0]))),
                ),
                ps_mul(jm[0][2], ps_sub(ps_mul(jm[1][0], jm[2][1]), ps_mul(jm[1][1], jm[2][0]))),
            )
            for lbl, l0 in eig0_list:
                ls = cc(l0)
                dp0 = 3 * l0 ** 2 - 2 * tr_s[0] * l0 + c2_s[0]
                require(abs(dp0) > 0, f"simple eig {name} {lbl}")
                for k in range(1, 6):
                    l2 = ps_mul(ls, ls)
                    l3 = ps_mul(l2, ls)
                    pv = ps_sub(ps_add(ps_sub(l3, ps_mul(tr_s, l2)), ps_mul(c2_s, ls)), det_s)
                    ls[k] = -pv[k] / dp0
                l2 = ps_mul(ls, ls)
                l3 = ps_mul(l2, ls)
                pv = ps_sub(ps_add(ps_sub(l3, ps_mul(tr_s, l2)), ps_mul(c2_s, ls)), det_s)
                for k in range(6):
                    require_zero_ball(pv[k], tol30, f"eig res {name} {lbl} k={k}")
                print(f"    {lbl:8s}: " + ", ".join(fmt_c(w, 7) for w in ls))
            om_out = None
        gp = [ps_pows(gs[i], 7, co, cz) for i in range(3)]
        eta = [cz] * 7
        for l_ord in range(2, 7):
            es = eval_ps(ga[l_ord], gp)
            for j in range(7 - l_ord):
                eta[l_ord + j] += 2 * es[j]
        nuinv = [flint.acb(2)] + [cz] * 6
        for l_ord in range(1, 7):
            ms = eval_ps(gma[l_ord], gp)
            for j in range(7 - l_ord):
                nuinv[l_ord + j] -= ms[j]
        if name == "O(32)":
            print("    eta[2..6]: " + ", ".join(fmt_a(w.real, 8) for w in eta[2:]))
            print("    1/nu[0..6]: " + ", ".join(fmt_a(w.real, 8) for w in nuinv))
        else:
            print("    eta[2..6]: " + ", ".join(fmt_c(w, 6) for w in eta[2:]))
            print("    1/nu[0..6]: " + ", ".join(fmt_c(w, 6) for w in nuinv))
        return om_out

    om_t4_o32 = fp_series("O(32)", (fa(F(1, 80)), 0, 0), [])
    i26 = flint.acb(0, flint.arb(26).sqrt())
    fp_series(
        "U4xU4(+)",
        (flint.acb(fa(F(-7, 1240))) + i26 / 310, flint.acb(fa(F(11, 310))) - 3 * i26 / 1240, 0),
        [("om_1/e", co),
         ("om_2/e", flint.acb(fa(F(78, 155))) + 44 * i26 / 155),
         ("om_x/e", flint.acb(fa(F(-308, 155))) + 21 * i26 / 155)],
    )
    i13 = flint.acb(0, flint.arb(13).sqrt())
    u2s = flint.acb(fa(F(-25, 1272))) + i13 / 424
    fp_series(
        "SU4xSU4(+,+)",
        (flint.acb(fa(F(7, 318))) + i13 / 424, u2s, 2 * flint.acb(flint.arb(7).sqrt()) * u2s),
        [("om_1/e", co),
         ("om_2/e", flint.acb(fa(F(39, 53))) + 25 * i13 / 53),
         ("om_tr/e", flint.acb(fa(F(-350, 159))) + 14 * i13 / 53)],
    )

    return beta, gam, gam_m2, ba, ga, gma, om_t4_o32


def check_5_twoloop_and_persistence(beta, ba, q_star, b_q):
    print("\n=== [4] Theorem 4: 2-loop all-eps>=0 stability check & L=2..6 persistence ===")
    u1, u2, s, ep, x = sp.symbols("u1 u2 s ep x")
    b1 = (-ep * u1 + 80 * u1 ** 2 + 64 * u1 * u2 + 12 * u2 ** 2 + 2 * s
          - 1320 * u1 ** 3 - 1408 * u1 ** 2 * u2 - 968 * u1 * u2 ** 2
          - 108 * u1 * s - 384 * u2 ** 3 - 16 * u2 * s)
    b2 = (-ep * u2 + 24 * u1 * u2 + 32 * u2 ** 2 - 2 * s
          - 968 * u1 ** 2 * u2 - 1408 * u1 * u2 ** 2 + 48 * u1 * s
          - 504 * u2 ** 3 + 28 * u2 * s)
    bx_s = -ep + 24 * (u1 - u2) - 968 * u1 ** 2 - 64 * u1 * u2 + 232 * u2 ** 2 + 12 * s
    bvec = sp.Matrix([b1.subs(s, x ** 2), b2.subs(s, x ** 2), x * bx_s.subs(s, x ** 2)])
    for i in range(3):
        ref_i = sum(
            R(tv[0].numerator, tv[0].denominator) * u1 ** a * u2 ** b * x ** c
            for l_ord in (1, 2) for (a, b, c), tv in beta[i][l_ord].items()
        )
        require(all(list(tv.keys()) == [0] for l_ord in (1, 2) for tv in beta[i][l_ord].values()), "2L rational")
        require(sp.expand(bvec[i].subs(ep, 0) - ref_i) == 0, f"2L beta[{i}] matches [3]")
    gmat = sp.Matrix([[34, 16, 0], [16, 34, 0], [0, 0, 3]])
    jac = bvec.jacobian([u1, u2, x])
    require(sp.expand(gmat * jac - (gmat * jac).T) == sp.zeros(3, 3), "2L G*J symmetric")
    # Explicit A_2 via Euler's theorem: A_2 = sum_d (1/d) g^T G b_d
    gvec = sp.Matrix([u1, u2, x])
    gb = sp.expand((gvec.T * gmat * bvec)[0, 0])
    a2 = sp.Integer(0)
    for (e1_, e2_, e3_), cf in sp.Poly(gb, u1, u2, x).terms():
        a2 += cf * R(1, e1_ + e2_ + e3_) * u1 ** e1_ * u2 ** e2_ * x ** e3_
    for i, vr in enumerate((u1, u2, x)):
        require(sp.expand(sp.diff(a2, vr) - (gmat * bvec)[i]) == 0, f"A2 grad {i}")
    print("  2-loop A_2 =", sp.expand(a2))

    # O(32) axis: om_S = u1*(80 - 2640 u1), om_T4 = u1*(-56 + 352 u1)
    ep_o = 80 * u1 - 1320 * u1 ** 2
    require(sp.expand(jac[0, 0].subs({u2: 0, x: 0, ep: ep_o}, simultaneous=True) - u1 * (80 - 2640 * u1)) == 0, "2L O32 omS")
    require(sp.expand(jac[2, 2].subs({u2: 0, x: 0, ep: ep_o}, simultaneous=True) - u1 * (-56 + 352 * u1)) == 0, "2L O32 omT4")
    require(ep_o.subs(u1, R(7, 44)) == R(-455, 22), "2L O32 crossing")

    # s = 0 crossings (u2 != 0)
    ep_s0 = 24 * (u1 - u2) - 968 * u1 ** 2 - 64 * u1 * u2 + 232 * u2 ** 2
    e10 = b1.subs(s, 0)
    e20 = sp.cancel(b2.subs(s, 0) / u2)
    c2 = sp.expand(e20.subs(ep, ep_s0))
    require(sp.expand(c2 - (-8 * u2 * (168 * u1 + 92 * u2 - 7))) == 0, "s=0 c2")
    u1_s0 = (7 - 92 * u2) * R(1, 168)
    c1_sub = sp.Poly(sp.expand(e10.subs(ep, ep_s0).subs(u1, u1_s0)), u2, domain="QQ").primitive()[1]
    require(c1_sub.as_expr() in (10683200 * u2 ** 3 + 3150000 * u2 ** 2 + 32340 * u2 - 10633,
                                 -(10683200 * u2 ** 3 + 3150000 * u2 ** 2 + 32340 * u2 - 10633)), "s=0 cubic")
    c1_rts = refine_real_roots_arb(c1_sub, 80)
    require(len(c1_rts) == 3, f"expected 3 s=0 roots, got {len(c1_rts)}")
    for r2a in c1_rts:
        u1a = (7 - 92 * r2a) / 168
        epa = sp_expr_to_arb(ep_s0, {u1: u1a, u2: r2a})
        require(epa < fa(F(-1, 2)), f"s=0 crossing not < -1/2: {epa}")
    print("  2-loop s=0 crossings: u2=0 gives ep=-455/22; 3 u2!=0 roots all have ep < -1/2: PASS")

    # Resultants and discriminants
    s_sol = (ep - 24 * (u1 - u2) + 968 * u1 ** 2 + 64 * u1 * u2 - 232 * u2 ** 2) * R(1, 12)
    require(sp.expand(bx_s.subs(s, s_sol)) == 0, "s_sol")
    e1 = sp.expand(6 * b1.subs(s, s_sol))
    e2 = sp.expand(6 * b2.subs(s, s_sol))
    require(sp.Poly(e1, u1).LC() == -60192 and sp.Poly(e2, u1).LC() == 23232, "lc_u1(e1,e2)")
    # Verify exact det(J) = (2/3) x^2 det d(e1,e2)/d(u1,u2) on bx_s = 0
    det_j_exp = sp.expand(jac.det())
    det_j_on = sp.expand(det_j_exp.subs(x ** 2, s_sol))
    det_e = sp.expand(sp.Matrix([e1, e2]).jacobian([u1, u2]).det())
    require(sp.expand(det_j_on - R(2, 3) * s_sol * det_e) == 0, "det J Schur identity")
    det_e0 = sp.expand(sp.Matrix([e10, e20]).jacobian([u1, u2]).det())
    require(sp.expand(det_j_exp.subs(x, 0) - bx_s.subs(s, 0) * (u2 * det_e0 + e20 * sp.diff(e10, u1))) == 0,
            "det J x=0 identity")

    r_poly = sp.Poly(sp.resultant(e1, e2, u1), u2, ep, domain="ZZ").primitive()[1]
    require(sp.Poly(r_poly.as_expr(), u2).degree() == 9, "deg R")
    require(sp.Poly(r_poly.as_expr(), u2).LC().is_integer and sp.Poly(r_poly.as_expr(), u2).LC() != 0, "lc R const")
    dr = sp.discriminant(r_poly.as_expr(), u2)
    require(dr != 0, "disc(R) nonzero")
    cuts_xp = []
    for fac, _ in sp.sqf_list(dr, ep)[1]:
        for (a, b), _ in sp.Poly(fac, ep, domain="ZZ").intervals(inf=0, eps=R(1, 10 ** 6)):
            if b > 0:
                cuts_xp.append((sp_to_frac(a), sp_to_frac(b)))
    cuts_xp.sort()
    require(len(cuts_xp) == 5, f"expected 5 pos roots of disc(R), got {len(cuts_xp)}")

    require(sp.Poly(e10, u1).LC() == -1320 and sp.Poly(e20, u1).LC() == -968, "lc_u1(e10,e20)")
    r0_poly = sp.Poly(sp.resultant(e10, e20, u1), u2, ep, domain="ZZ").primitive()[1]
    require(sp.Poly(r0_poly.as_expr(), u2).degree() == 6, "deg R0")
    require(sp.Poly(r0_poly.as_expr(), u2).LC().is_integer and sp.Poly(r0_poly.as_expr(), u2).LC() != 0, "lc R0 const")
    r0_u2z = sp.Poly(r0_poly.as_expr().subs(u2, 0), ep, domain="QQ")
    require(sp.solve(r0_u2z.as_expr(), ep) == [R(-455, 22), 0], "R0(u2=0) roots")
    dr0 = sp.discriminant(r0_poly.as_expr(), u2)
    require(dr0 != 0, "disc(R0) nonzero")
    cuts_x0 = []
    for fac, _ in sp.sqf_list(dr0, ep)[1]:
        for (a, b), _ in sp.Poly(fac, ep, domain="ZZ").intervals(inf=0, eps=R(1, 10 ** 6)):
            if b > 0:
                cuts_x0.append((sp_to_frac(a), sp_to_frac(b)))
    cuts_x0.sort()
    require(len(cuts_x0) == 2, f"expected 2 pos roots of disc(R0), got {len(cuts_x0)}")

    all_cuts = sorted(cuts_xp + cuts_x0)
    samples = [F(1, 10), F(1, 4), F(51, 100), F(1), F(3), F(10), F(100), F(200)]
    require(len(samples) == len(all_cuts) + 1, "sample count")
    for i, (ca, cb) in enumerate(all_cuts):
        require(samples[i] < ca and cb < samples[i + 1], f"sample separation {i}")
    print("  disc(R) pos roots (5):", [fmt_a(arb_iv(a, b), 7) for a, b in cuts_xp])
    print("  disc(R0) pos roots (2):", [fmt_a(arb_iv(a, b), 7) for a, b in cuts_x0])

    tol12 = flint.arb(1) / (flint.arb(10) ** 12)
    tol15 = flint.arb(1) / (flint.arb(10) ** 15)

    def find_common_u1(p1_expr, p2_expr, u2a: flint.arb, extra_sub: dict) -> flint.arb:
        """Given simple real root u2a of Res_{u1}(p1, p2), isolate all complex roots of
        p1(., u2a) in acb and verify EXACTLY ONE can satisfy p2(., u2a) == 0 (hence real!).
        """
        pp = sp.Poly(p1_expr, u1)
        deg = pp.degree()
        cs = [flint.acb(sp_expr_to_arb(pp.nth(k), {u2: u2a, **extra_sub})) for k in range(deg + 1)]
        rts = flint.acb_poly(cs).roots(tol=flint.arb(1) / (flint.arb(2) ** 80))
        require(len(rts) == deg, "find_common_u1 root count")
        pp2 = sp.Poly(p2_expr, u1)
        cs2 = [flint.acb(sp_expr_to_arb(pp2.nth(k), {u2: u2a, **extra_sub})) for k in range(pp2.degree() + 1)]
        hits = []
        for rt in rts:
            require(rt.is_finite(), "find_common_u1 non-finite root")
            val = flint.acb(0)
            for c in reversed(cs2):
                val = val * rt + c
            require(val.is_finite(), "find_common_u1 non-finite val")
            if val.contains(0):
                hits.append((rt, val))
        require(len(hits) == 1, f"expected unique common u1, got {len(hits)}")
        require_zero_ball(hits[0][0].imag, tol15, "unique common u1 must be real")
        require_zero_ball(hits[0][1], tol12, "unique common u1 p2 residual")
        return hits[0][0].real

    for ev in samples:
        ev_r = R(ev.numerator, ev.denominator)
        ev_a = fa(ev)
        rp = sp.Poly(r_poly.as_expr().subs(ep, ev_r), u2, domain="QQ")
        xp_info = []
        for u2a in refine_real_roots_arb(rp, 140):
            u1a = find_common_u1(e1, e2, u2a, {ep: ev_a})
            sa = sp_expr_to_arb(s_sol, {u1: u1a, u2: u2a, ep: ev_a})
            require(sa > 0 or sa < 0, "s sign undecided")
            if sa > 0:
                xa = sa.sqrt()
                jm = flint.arb_mat([[sp_expr_to_arb(jac[i, j], {u1: u1a, u2: u2a, x: xa, ep: ev_a})
                                     for j in range(3)] for i in range(3)])
                eigs = certified_mat_eigs(jm, 60)
                n_neg = 0
                for eg in eigs:
                    require(eg.real < 0 or eg.real > 0, "2L eig sign undecided")
                    if eg.real < 0:
                        n_neg += 1
                require(n_neg >= 1, f"found IR-stable 2L FP at ep={ev}")
                xp_info.append(n_neg)
                if ev == F(1):
                    f1a = u1a + u2a
                    f2a = u1a + u2a / 4 - xa / 8
                    print(f"    2L MS ep=1 x>0: ({fmt_a(u1a, 6)}, {fmt_a(u2a, 6)}, {fmt_a(xa, 6)}), "
                          f"f1={fmt_a(f1a, 6)}, f2={fmt_a(f2a, 6)}, n_neg={n_neg}")
        rp0 = sp.Poly(r0_poly.as_expr().subs(ep, ev_r), u2, domain="QQ")
        x0_info = []
        for u2a in refine_real_roots_arb(rp0, 140):
            require(abs(u2a) > 0, "u2=0 on x=0 branch")
            u1a = find_common_u1(e20, e10, u2a, {ep: ev_a})
            jm = flint.arb_mat([[sp_expr_to_arb(jac[i, j], {u1: u1a, u2: u2a, x: flint.arb(0), ep: ev_a})
                                 for j in range(3)] for i in range(3)])
            eigs = certified_mat_eigs(jm, 60)
            n_neg = 0
            for eg in eigs:
                require(eg.real < 0 or eg.real > 0, "2L x=0 eig sign undecided")
                if eg.real < 0:
                    n_neg += 1
            require(n_neg >= 1, f"found IR-stable 2L x=0 FP at ep={ev}")
            x0_info.append(n_neg)
        print(f"  2L MS sample ep={str(ev):>6s}: x>0 n_neg={xp_info}, x=0(u2!=0) n_neg={x0_info}: PASS")

    # 2-loop 3D MZM at eps = 1 (BPV Eqs. 4.5-4.7)
    bu = (-u1 + u1 ** 2 + R(4, 5) * u1 * u2 + R(3, 20) * u2 ** 2 + R(2, 5) * s
          - R(751, 5400) * u1 ** 3 - R(4, 27) * u1 ** 2 * u2 - R(553, 5400) * u1 * u2 ** 2
          - R(41, 225) * u1 * s - R(1, 25) * u2 ** 3 - R(2, 75) * u2 * s)
    bv = (-u2 + R(3, 10) * u1 * u2 + R(2, 5) * u2 ** 2 - R(2, 5) * s
          - R(553, 5400) * u1 ** 2 * u2 - R(4, 27) * u1 * u2 ** 2 + R(2, 25) * u1 * s
          - R(73, 1350) * u2 ** 3 + R(2, 45) * u2 * s)
    bws = -1 + R(3, 10) * (u1 - u2) - R(553, 5400) * u1 ** 2 - R(11, 1350) * u1 * u2 + R(61, 2700) * u2 ** 2 + R(4, 225) * s
    jm_s = sp.Matrix([bu.subs(s, x ** 2), bv.subs(s, x ** 2), x * bws.subs(s, x ** 2)]).jacobian([u1, u2, x])
    g_mzm = sp.Matrix([[34, 16, 0], [16, 34, 0], [0, 0, 48]])
    require(sp.expand(g_mzm * jm_s - (g_mzm * jm_s).T) == sp.zeros(3, 3), "2L MZM G*J symmetric")
    for ii, jj in ((1, 0), (2, 0), (2, 1)):
        require(sp.expand(jm_s[ii, jj].subs({u2: 0, x: 0}, simultaneous=True)) == 0, "MZM O32 sym tri")
    mzm_neg = []
    # O(32)
    for u1a in refine_real_roots_arb(sp.Poly(sp.cancel(bu.subs({u2: 0, s: 0}, simultaneous=True) / u1), u1, domain="QQ"), 120):
        jm = flint.arb_mat([[sp_expr_to_arb(jm_s[i, j], {u1: u1a, u2: flint.arb(0), x: flint.arb(0)})
                             for j in range(3)] for i in range(3)])
        for k in range(3):
            require(jm[k, k] < 0 or jm[k, k] > 0, "MZM O32 eig sign")
        nn = sum(1 for k in range(3) if jm[k, k] < 0)
        require(nn >= 2, "MZM O32 neg")
        mzm_neg.append(("O32", nn))
    # x = 0, u2 != 0
    me10 = bu.subs(s, 0)
    me20 = sp.cancel(bv.subs(s, 0) / u2)
    require(sp.Poly(me10, u1).LC().is_rational and sp.Poly(me10, u1).LC() != 0, "MZM lc me10")
    require(sp.Poly(me20, u1).LC().is_rational and sp.Poly(me20, u1).LC() != 0, "MZM lc me20")
    for u2a in refine_real_roots_arb(sp.Poly(sp.resultant(me10, me20, u1), u2, domain="QQ"), 140):
        require(abs(u2a) > 0, "MZM u2 != 0")
        u1a = find_common_u1(me20, me10, u2a, {})
        jm = flint.arb_mat([[sp_expr_to_arb(jm_s[i, j], {u1: u1a, u2: u2a, x: flint.arb(0)})
                             for j in range(3)] for i in range(3)])
        eigs = certified_mat_eigs(jm, 60)
        for eg in eigs:
            require(eg.real < 0 or eg.real > 0, "MZM x=0 eig sign")
        nn = sum(1 for eg in eigs if eg.real < 0)
        require(nn >= 2, "MZM x=0 neg")
        mzm_neg.append(("x=0", nn))
    # x > 0
    sm = sp.expand(R(225, 4) * (R(4, 225) * s - bws))
    require(sp.expand(bws.subs(s, sm)) == 0, "MZM sm")
    me1 = sp.expand(bu.subs(s, sm))
    me2 = sp.expand(bv.subs(s, sm))
    require(sp.Poly(me1, u1).LC().is_rational and sp.Poly(me1, u1).LC() != 0, "MZM lc me1")
    require(sp.Poly(me2, u1).LC().is_rational and sp.Poly(me2, u1).LC() != 0, "MZM lc me2")
    for u2a in refine_real_roots_arb(sp.Poly(sp.resultant(me1, me2, u1), u2, domain="QQ"), 140):
        u1a = find_common_u1(me1, me2, u2a, {})
        sa = sp_expr_to_arb(sm, {u1: u1a, u2: u2a})
        require(sa > 0 or sa < 0, "MZM s sign")
        if sa > 0:
            xa = sa.sqrt()
            jm = flint.arb_mat([[sp_expr_to_arb(jm_s[i, j], {u1: u1a, u2: u2a, x: xa})
                                 for j in range(3)] for i in range(3)])
            eigs = certified_mat_eigs(jm, 60)
            for eg in eigs:
                require(eg.real < 0 or eg.real > 0, "MZM x>0 eig sign")
            nn = sum(1 for eg in eigs if eg.real < 0)
            require(nn >= 2 and u1a + u2a < 0, "MZM x>0 neg & outside C")
            print(f"    2L MZM w>0: ({fmt_a(u1a, 6)}, {fmt_a(u2a, 6)}, {fmt_a(xa, 6)}), "
                  f"u+v={fmt_a(u1a + u2a, 6)}, n_neg={nn}")
            mzm_neg.append(("x>0", nn))
    print(f"  2L 3D MZM (eps=1) nontrivial real FP orbits (n_neg): {mzm_neg}: PASS")

    # Certified L=2..6 persistence bounds in arb
    sy0 = flint.arb(34).sqrt()
    sy1 = fa(F(450, 17)).sqrt()
    sy2 = flint.arb(3).sqrt()

    def amgm_arb(a: int, b: int, c: int) -> flint.arb:
        nt = a + b + c
        if nt == 0:
            return flint.arb(1)
        num = (a ** a if a else 1) * (b ** b if b else 1) * (c ** c if c else 1)
        return fa(F(num, nt ** nt)).sqrt()

    mn = {}
    m0 = {}
    mr = {}
    for l_ord in range(2, 7):
        def exp_v(idx):
            acc: dict[tuple, flint.arb] = defaultdict(lambda: flint.arb(0))
            for (a, b, c), val in ba[idx][l_ord].items():
                for j in range(a + 1):
                    acc[(a - j, b + j, c)] += val * fa(binom(a, j) * (F(-8, 17) ** j))
            return acc

        bv0 = exp_v(0)
        bv1 = exp_v(1)
        for k, v in bv1.items():
            bv0[k] += fa(F(8, 17)) * v
        bv2 = exp_v(2)
        nd: dict[tuple, flint.arb] = defaultdict(lambda: flint.arb(0))
        rd: dict[tuple, flint.arb] = defaultdict(lambda: flint.arb(0))
        m0v = flint.arb(0)
        for (a, b, c), v in bv0.items():
            cy = sy0 * v / ((sy0 ** a) * (sy1 ** b) * (sy2 ** c))
            m0v += abs(cy) * amgm_arb(a, b, c)
            nd[(a, b + 2, c)] += cy
            nd[(a, b, c + 2)] += cy
        for (a, b, c), v in bv1.items():
            cy = sy1 * v / ((sy0 ** a) * (sy1 ** b) * (sy2 ** c))
            nd[(a + 1, b + 1, c)] -= cy
            rd[(a, b + 1, c)] += cy
        for (a, b, c), v in bv2.items():
            cy = sy2 * v / ((sy0 ** a) * (sy1 ** b) * (sy2 ** c))
            nd[(a + 1, b, c + 1)] -= cy
            rd[(a, b, c + 1)] += cy
        mnv = flint.arb(0)
        for (a, b, c), cy in nd.items():
            require(b + c >= 2, "O(32) axis preservation in N")
            mnv += abs(cy) * amgm_arb(b, c, 0) * amgm_arb(a, b + c - 2, 0)
        mrv = flint.arb(0)
        for (a, b, c), cy in rd.items():
            require(b + c >= 2, "O(32) axis preservation in R")
            mrv += abs(cy) * amgm_arb(b, c, 0) * amgm_arb(a, b + c - 2, 0)
        mn[l_ord], m0[l_ord], mr[l_ord] = mnv, m0v, mrv
        print(f"  L={l_ord}: M_N={fmt_a(mnv, 8)}, M_0={fmt_a(m0v, 8)}, M_R={fmt_a(mrv, 8)}")

    for l_max, rho_f, eps_f in (
        (2, F(1, 50), F(59, 1000)),
        (2, F(3, 200), F(9, 200)),
        (3, F(3, 200), F(9, 200)),
        (4, F(3, 200), F(9, 200)),
        (5, F(3, 200), F(9, 200)),
        (6, F(3, 200), F(9, 200)),
    ):
        rho = fa(rho_f)
        en = sum((mn[l] * (rho ** (l - 1)) for l in range(2, l_max + 1)), flint.arb(0))
        e0 = sum((m0[l] * (rho ** (l - 1)) for l in range(2, l_max + 1)), flint.arb(0))
        er = sum((mr[l] * (rho ** (l - 1)) for l in range(2, l_max + 1)), flint.arb(0))
        y0s = rho / flint.arb(17).sqrt()
        eps_s = (80 / sy0 - e0) * y0s
        # Also verify strict monotonicity of beta_y0(y0,0,0)/y0 on [0, y0s]
        d_lb = 80 / sy0 - sum((l * abs(ba[0][l][(l + 1, 0, 0)]) / (sy0 ** l) * (y0s ** (l - 1))
                               for l in range(2, l_max + 1)), flint.arb(0))
        require(en < q_star and e0 < b_q and eps_s > fa(eps_f) and d_lb > 0,
                f"persistence L={l_max} rho={rho_f}")
        print(f"  L<={l_max} rho={rho_f}: eta_N={fmt_a(en, 6)}, eta_0={fmt_a(e0, 6)}, "
              f"eta_R={fmt_a(er, 6)}, eps_*={fmt_a(eps_s, 7)} > {eps_f}: PASS")


def check_6_lpa(cplx_jets):
    print("\n=== [5] Theorem 5: Exact d=3 LPA O(phi^6) (Litim, WH, CS) ===")
    # Prove ALL 8 LPA6 beta functions identically (every coupling monomial, invertible V1, V4, V6!)
    v1_m = flint.fmpq_mat([[fq(cplx_jets[0][0][0])]])
    v4_m = flint.fmpq_mat([[fq(j[0]) for j in cplx_jets[k][1]] for k in range(3)])
    v6_m = flint.fmpq_mat([[fq(j[0]) for j in cplx_jets[k][2]] for k in range(4)])
    require(v1_m.det() != 0 and v4_m.det() != 0 and v6_m.det() != 0, "V1,V4,V6 invertible")

    g1, g2, a, l1, l2, g3, b = sp.symbols("g1 g2 a l1 l2 g3 b")
    gs = (g1, g2, a)
    ls = (l1, l2, g3, b)
    md2, gd2, gd3, ld3, ld4 = lpa6_formula(g1, g2, a, l1, l2, g3, b, R)
    for jt in cplx_jets:
        v1 = jt[0][0]
        v4 = [j[0] for j in jt[1]]
        v6 = [j[0] for j in jt[2]]
        h4 = [to_fmpq_mat(j[2]) for j in jt[1]]
        h6 = [to_fmpq_mat(j[2]) for j in jt[2]]
        # 3 linear in g: -1/2 tr(h4[i])
        for i in range(3):
            want = sp_to_frac(sp.expand(md2).coeff(gs[i])) * v1
            require(-F(1, 2) * tr_fmpq(h4[i]) == want, f"LPA6 m2 g[{i}]")
        # 4 linear in l: -1/2 tr(h6[j])
        for j in range(4):
            want = sum((sp_to_frac(sp.expand(gd2[k]).coeff(ls[j])) * v4[k] for k in range(3)), F(0))
            require(-F(1, 2) * tr_fmpq(h6[j]) == want, f"LPA6 gd2 l[{j}]")
        # 6 quadratic in g: 1/2 tr(H2^2)
        h4p = [[h4[i] * h4[j] for j in range(3)] for i in range(3)]
        for i in range(3):
            for j in range(i, 3):
                got = (F(1, 2) if i == j else F(1)) * tr_fmpq(h4p[i][j])
                ex = [0, 0, 0]
                ex[i] += 1
                ex[j] += 1
                want = sum((sp_to_frac(sp.Poly(gd3[k], *gs).coeff_monomial(tuple(ex))) * v4[k] for k in range(3)), F(0))
                require(got == want, f"LPA6 gd3 ({i},{j})")
        # 12 bilinear in (g, l): tr(H2 H4)
        for i in range(3):
            for j in range(4):
                got = tr_fmpq(h4[i] * h6[j])
                want = sum((sp_to_frac(sp.Poly(ld3[k], gs[i], ls[j]).coeff_monomial((1, 1))) * v6[k] for k in range(4)), F(0))
                require(got == want, f"LPA6 ld3 ({i},{j})")
        # 10 cubic in g: -1/2 tr(H2^3) (symmetric matrices => tr(ABC) = tr(ACB))
        for i in range(3):
            for j in range(i, 3):
                for m in range(j, 3):
                    mult = 1 if (i == j == m) else (3 if (i == j or j == m) else 6)
                    got = -F(mult, 2) * tr_fmpq(h4p[i][j] * h4[m])
                    ex = [0, 0, 0]
                    ex[i] += 1
                    ex[j] += 1
                    ex[m] += 1
                    want = sum((sp_to_frac(sp.Poly(ld4[k], *gs).coeff_monomial(tuple(ex))) * v6[k] for k in range(4)), F(0))
                    require(got == want, f"LPA6 ld4 ({i},{j},{m})")
    # Also verify exact match with FH (2024) Eq. (17a)-(17f) at N_f = 4, a = b = 0
    nf = 4
    fh_m2_2 = -R(2, nf) * (g1 * nf * (nf ** 2 + 1) + g2 * (nf ** 2 - 1))
    fh_g1_3 = R(4, nf ** 2) * (g1 ** 2 * nf ** 2 * (nf ** 2 + 4) + 2 * g1 * g2 * nf * (nf ** 2 - 1) + 2 * g2 ** 2 * (nf ** 2 - 1))
    fh_g1_2 = -R(1, nf) * (3 * l1 * nf * (nf ** 2 + 2) + 2 * l2 * (nf ** 2 - 1))
    fh_g2_3 = R(8, nf) * (3 * g1 * g2 * nf + g2 ** 2 * (nf ** 2 - 3))
    fh_g2_2 = -R(1, nf) * (3 * g3 * (nf ** 2 - 4) + l2 * nf * (nf ** 2 + 4))
    fh_l1_3 = R(4, nf ** 3) * (g1 * nf ** 2 * (3 * l1 * nf * (nf ** 2 + 7) + 2 * l2 * (nf ** 2 - 1))
                               + g2 * nf * (nf ** 2 - 1) * (3 * nf * l1 + 4 * l2))
    fh_l1_4 = -R(4, nf ** 3) * (2 * g1 ** 3 * nf ** 3 * (nf ** 2 + 13) + 6 * g1 ** 2 * g2 * nf ** 2 * (nf ** 2 - 1)
                                + 12 * g1 * g2 ** 2 * nf * (nf ** 2 - 1) + 8 * g2 ** 3 * (nf ** 2 - 1))
    fh_l2_3 = R(4, nf ** 2) * (g1 * nf * (l2 * nf * (nf ** 2 + 19) + 3 * g3 * (nf ** 2 - 4))
                               + g2 * (15 * g3 * (nf ** 2 - 4) + nf * (18 * l1 * nf + l2 * (5 * nf ** 2 - 1))))
    fh_l2_4 = -R(4, nf ** 2) * (72 * nf ** 2 * g1 ** 2 * g2 + 6 * g1 * g2 ** 2 * nf * (2 * nf ** 2 + 3)
                                + g2 ** 3 * (24 * nf ** 2 - 90))
    fh_g3_3 = R(12, nf) * (5 * nf * g1 * g3 + 4 * nf * g2 * l2 + (2 * nf ** 2 - 17) * g2 * g3)
    fh_g3_4 = -R(4, nf) * (54 * g1 * g2 ** 2 * nf + g2 ** 3 * (4 * nf ** 2 - 54))
    z_ab = {a: 0, b: 0}
    for got_e, ref_e, nm in (
        (md2, fh_m2_2, "17a"),
        (gd3[0], fh_g1_3, "17b3"), (gd2[0], fh_g1_2, "17b2"),
        (gd3[1], fh_g2_3, "17c3"), (gd2[1], fh_g2_2, "17c2"),
        (ld3[0], fh_l1_3, "17d3"), (ld4[0], fh_l1_4, "17d4"),
        (ld3[1], fh_l2_3, "17e3"), (ld4[1], fh_l2_4, "17e4"),
        (ld3[2], fh_g3_3, "17f3"), (ld4[2], fh_g3_4, "17f4"),
    ):
        require(sp.expand(got_e.subs(z_ab, simultaneous=True) - ref_e) == 0, f"FH {nm}")
    print("  All 35 LPA6 coupling monomials exact on 8 complex bgs + FH Eq.(17a-f) match: PASS")

    # T_6 Gaussian line for ANY regulator (I2(0), I3(0) > 0): v = I2(0)*I3(0)*l2
    m2, i2s, i3s, i4s, lam = sp.symbols("m2 i2s i3s i4s lam")
    # At g1=g2=a=0, d(I_n)/dm2 multiplies 0 in all beta equations, so J8 uses constant I_n(0)!
    bets_0 = [
        -2 * m2 + i2s * md2,
        -g1 + i3s * gd3[0] + i2s * gd2[0],
        -g2 + i3s * gd3[1] + i2s * gd2[1],
        -a + i3s * gd3[2] + i2s * gd2[2],
        i3s * ld3[0] + i4s * ld4[0], i3s * ld3[1] + i4s * ld4[1],
        i3s * ld3[2] + i4s * ld4[2], i3s * ld3[3] + i4s * ld4[3],
    ]
    lpt = {m2: 0, g1: 0, g2: 0, a: 0, l1: R(-5, 36) * l2, g3: R(-20, 9) * l2, b: 0}
    for be in bets_0:
        require(sp.expand(be.subs(lpt, simultaneous=True)) == 0, "T6 line res")
    cp_t6 = sp.Matrix(bets_0).jacobian([m2, g1, g2, a, l1, l2, g3, b]).subs(lpt, simultaneous=True).charpoly(lam).as_expr()
    vv = i2s * i3s * l2
    want_t6 = lam ** 2 * (lam + 1) * (lam + 2) * (lam ** 2 + lam - 800 * vv) * (lam ** 2 + lam - 1088 * vv)
    require(sp.expand(cp_t6 - want_t6) == 0, "T6 line charpoly")
    require(F(80) / F(54 * 232, 276) == F(460, 261), "O(32) kappa_c")
    print("  T6 Gaussian line charpoly (all regulators) & O(32) kappa_c = 460/261: PASS")

    # Exhaustive classification for Litim (kappa=1), WH (kappa=4/3), CS (kappa=2)
    r, s, sa = sp.symbols("r s sa")
    lh = sp.symbols("lh1 lh2 lh3 bh")
    k_lit = 3 * flint.arb.pi() ** 2
    tol12 = flint.arb(1) / (flint.arb(10) ** 12)
    tol15 = flint.arb(1) / (flint.arb(10) ** 15)
    for reg, p0, c2, c3, c4 in (
        ("Litim", R(2), R(1), R(1), R(1)),
        ("WH", R(1), R(1), R(1, 2), R(1, 3)),
        ("CS", R(1, 2), R(1), R(1, 4), R(1, 8)),
    ):
        kv = c2 * c4 / (c3 ** 2)
        # G1=0, G2=0, A!=0: ld3_0 = 15/4 a b = 0 => b = 0 => beta_a = -a = 0 (impossible)
        _, gd2z, gd3z, ld3z, ld4z = lpa6_formula(0, 0, 1, lh[0], lh[1], lh[2], lh[3], R)
        require(ld3z[0] + kv * ld4z[0] == R(15, 4) * lh[3] and (gd3z[2] + gd2z[2]).subs(lh[3], 0) == 0, "G1=G2=0")
        # G1=0, G2=1, A=0
        _, gd2y, gd3y, ld3y, ld4y = lpa6_formula(0, 1, 0, lh[0], lh[1], lh[2], 0, R)
        ay, by = sp.linear_eq_to_matrix([ld3y[i] + kv * ld4y[i] for i in range(3)] + [gd3y[0] + gd2y[0]], lh[:3])
        require(ay.row_join(by).det() != 0, f"{reg} G1=0,G2=1,A=0")
        # G1=0, G2=1, A=sa
        _, gd2w, gd3w, ld3w, ld4w = lpa6_formula(0, 1, sa, lh[0], lh[1], lh[2], sa * lh[3], R)
        eqw = [sp.expand(ld3w[i] + kv * ld4w[i]).subs(sa ** 2, s) for i in range(3)] + [
            sp.expand(sp.cancel((ld3w[3] + kv * ld4w[3]) / sa)).subs(sa ** 2, s),
            sp.expand(gd3w[0] + gd2w[0]).subs(sa ** 2, s),
            sp.expand(gd3w[1] + gd2w[1] - sp.cancel((gd3w[2] + gd2w[2]) / sa)).subs(sa ** 2, s),
        ]
        aw, bw = sp.linear_eq_to_matrix(eqw, lh)
        augw = aw.row_join(bw)
        gw = sp.gcd(sp.Poly(augw.extract([0, 1, 2, 3, 4], [0, 1, 2, 3, 4]).det(), s, domain="QQ"),
                    sp.Poly(augw.extract([0, 1, 2, 3, 5], [0, 1, 2, 3, 4]).det(), s, domain="QQ"))
        require(gw.degree() == 0, f"{reg} G1=0,G2=1,A!=0")

        # G1=1, A=0 (note beta_a = -20 I2 b = 0 => b = 0)
        _, gd20, gd30, ld30, ld40 = lpa6_formula(1, r, 0, lh[0], lh[1], lh[2], 0, R)
        a0, b0 = sp.linear_eq_to_matrix(
            [ld30[i] + kv * ld40[i] for i in range(3)] + [gd30[1] + gd20[1] - r * (gd30[0] + gd20[0])], lh[:3]
        )
        det0 = sp.Poly(a0.row_join(b0).det(), r, domain="QQ")
        require(det0.subs(r, 0) == 0, f"{reg} det0(0)=0")
        f5 = sp.Poly(sp.cancel(det0.as_expr() / r), r, domain="QQ").primitive()[1]
        dm3 = sp.Poly(a0.extract([0, 1, 2], [0, 1, 2]).det(), r, domain="QQ")
        require(f5.degree() == 5 and sp.gcd(f5, dm3).degree() == 0 and dm3.subs(r, 0) != 0, f"{reg} f5")
        f5_rts = refine_real_roots_arb(f5, 140)
        require(len(f5_rts) == 1, f"{reg} f5 real count")

        # G1=1, A=sa != 0
        _, gd2s, gd3s, ld3s, ld4s = lpa6_formula(1, r, sa, lh[0], lh[1], lh[2], sa * lh[3], R)
        eql = [sp.expand(ld3s[i] + kv * ld4s[i]).subs(sa ** 2, s) for i in range(3)] + [
            sp.expand(sp.cancel((ld3s[3] + kv * ld4s[3]) / sa)).subs(sa ** 2, s)
        ]
        mk, rhsk = sp.linear_eq_to_matrix(eql, lh)
        q0 = sp.expand(gd3s[0] + gd2s[0]).subs(sa ** 2, s)
        q1 = sp.expand(gd3s[1] + gd2s[1]).subs(sa ** 2, s)
        q2 = sp.expand(sp.cancel((gd3s[2] + gd2s[2]) / sa)).subs(sa ** 2, s)
        a6, b6 = sp.linear_eq_to_matrix(eql + [q1 - r * q0, q2 - q0], lh)
        aug = a6.row_join(b6)
        p1e = sp.Poly(sp.expand(aug.extract([0, 1, 2, 3, 4], [0, 1, 2, 3, 4]).det()), r, s, domain="QQ").primitive()[1].as_expr()
        p2e = sp.Poly(sp.expand(aug.extract([0, 1, 2, 3, 5], [0, 1, 2, 3, 4]).det()), r, s, domain="QQ").primitive()[1].as_expr()
        p3e = sp.Poly(sp.expand(aug.extract([0, 1, 2, 4, 5], [0, 1, 2, 3, 4]).det()), r, s, domain="QQ").primitive()[1].as_expr()
        p1s, p2s, p3s = sp.Poly(p1e, s), sp.Poly(p2e, s), sp.Poly(p3e, s)
        require(p1s.degree() == 2 and p2s.degree() == 2, f"{reg} deg_s P1,P2")
        require(sp.gcd(sp.Poly(p1s.LC(), r, domain="QQ"), sp.Poly(p2s.LC(), r, domain="QQ")).degree() == 0, f"{reg} lc12")
        require(sp.gcd(sp.Poly(p1s.LC(), r, domain="QQ"), sp.Poly(p3s.LC(), r, domain="QQ")).degree() == 0, f"{reg} lc13")
        res12 = sp.Poly(sp.resultant(p1e, p2e, s), r, domain="QQ")
        res13 = sp.Poly(sp.resultant(p1e, p3e, s), r, domain="QQ")
        f9 = sp.gcd(res12, res13).primitive()[1]
        require(f9.degree() == 9, f"{reg} f9 deg")
        if reg == "Litim":
            print(f"  Litim f5 = {f5.as_expr()}")
            print(f"  Litim f9 = {f9.as_expr()}")
        f9_rts = refine_real_roots_arb(f9, 140)
        require(len(f9_rts) == 3, f"{reg} f9 real count")

        orbits = [("O(32)", flint.arb(0), flint.arb(0)), ("C2_tilde", f5_rts[0], flint.arb(0))]
        for ra in f9_rts:
            # Quadratic P1(ra, s) = 0, P2(ra, s) = 0: eliminate s^2 to get unique linear s!
            c1 = [sp_expr_to_arb(p1s.nth(k), {r: ra}) for k in range(3)]
            c2_ = [sp_expr_to_arb(p2s.nth(k), {r: ra}) for k in range(3)]
            require(abs(c1[2]) > 0 and abs(c2_[2]) > 0, f"{reg} lc_s nonzero")
            lin_a = c2_[2] * c1[1] - c1[2] * c2_[1]
            lin_b = c2_[2] * c1[0] - c1[2] * c2_[0]
            require(abs(lin_a) > 0, f"{reg} unique s")
            sv = -lin_b / lin_a
            require(sv.is_finite(), f"{reg} s finite")
            require_zero_ball(c1[2] * sv * sv + c1[1] * sv + c1[0], tol12, f"{reg} P1(r,s)=0")
            require_zero_ball(c2_[2] * sv * sv + c2_[1] * sv + c2_[0], tol12, f"{reg} P2(r,s)=0")
            require(sv > 0 or sv < 0, f"{reg} s sign")
            if sv > 0:
                lbl = "A2" if ra < 0 else "A2_tilde"
                orbits.append((lbl, ra, sv))
            else:
                print(f"  {reg} (kappa={kv}) rejected f9 root: r={fmt_a(ra, 8)}, s={fmt_a(sv, 8)} < 0")
        require(len(orbits) == 4, f"{reg} 4 orbits")

        # Build symbolic Jacobian (using D = 1 + m2 for integer p0; CS has D < 0 so no Jacobian needed)
        if p0.is_integer:
            ds = 1 + m2
            i2e, i3e, i4e = c2 * ds ** (-p0), c3 * ds ** (-p0 - 1), c4 * ds ** (-p0 - 2)
            bets = [
                -2 * m2 + i2e * md2,
                -g1 + i3e * gd3[0] + i2e * gd2[0],
                -g2 + i3e * gd3[1] + i2e * gd2[1],
                -a + i3e * gd3[2] + i2e * gd2[2],
                i3e * ld3[0] + i4e * ld4[0], i3e * ld3[1] + i4e * ld4[1],
                i3e * ld3[2] + i4e * ld4[2], i3e * ld3[3] + i4e * ld4[3],
            ]
            j8_s = sp.Matrix(bets).jacobian([m2, g1, g2, a, l1, l2, g3, b])

        for lbl, ra, sv in orbits:
            is_a0 = (lbl in ("O(32)", "C2_tilde"))
            sav = flint.arb(0) if is_a0 else -sv.sqrt()
            if is_a0:
                mm = flint.arb_mat([[sp_expr_to_arb(mk[i, j], {r: ra, s: sv}) for j in range(3)] for i in range(3)])
                rv = flint.arb_mat([[sp_expr_to_arb(rhsk[i, 0], {r: ra, s: sv})] for i in range(3)])
                require(abs(mm.det()) > 0, f"{reg} {lbl} detM3")
                sol = mm.solve(rv)
                lhv = [sol[0, 0], sol[1, 0], sol[2, 0], flint.arb(0)]
            else:
                mm = flint.arb_mat([[sp_expr_to_arb(mk[i, j], {r: ra, s: sv}) for j in range(4)] for i in range(4)])
                rv = flint.arb_mat([[sp_expr_to_arb(rhsk[i, 0], {r: ra, s: sv})] for i in range(4)])
                require(abs(mm.det()) > 0, f"{reg} {lbl} detM4")
                sol = mm.solve(rv)
                lhv = [sol[i, 0] for i in range(4)]
            q0v = sp_expr_to_arb(q0, {r: ra, s: sv, lh[0]: lhv[0], lh[1]: lhv[1], lh[2]: lhv[2], lh[3]: lhv[3]})
            require(abs(q0v) > 0, f"{reg} {lbl} q0 != 0")
            tv = 1 / q0v
            g1h, g2h, ah = tv, tv * ra, tv * sav
            cm = sp_to_arb(c2 / c3) * (34 * g1h + fa(F(15, 2)) * g2h)
            require(abs(2 + cm) > 0, f"{reg} {lbl} 2+cm != 0")
            m2v = -cm / (2 + cm)
            dv = 1 + m2v
            if reg == "CS":
                require(tv < 0 and dv < 0, f"CS {lbl} unphysical")
                print(f"  CS {lbl:8s}: r={fmt_a(ra, 7)}, s={fmt_a(sv, 7)}, t={fmt_a(tv, 7)}<0, D={fmt_a(dv, 7)}<0: PASS")
                continue
            require(dv > 0, f"{reg} {lbl} D > 0")
            i2v = sp_to_arb(c2) * (dv ** (-int(p0)))
            i3v = sp_to_arb(c3) * (dv ** (-int(p0) - 1))
            # Note: scaling K = 3 pi^2 out is a diagonal similarity, preserving all eigenvalues!
            g1v, g2v, av = g1h / i3v, g2h / i3v, ah / i3v
            l1v, l2v, g3v, bv = [w * (tv * tv) / (i2v * i3v) for w in (lhv[0], lhv[1], lhv[2], sav * lhv[3])]
            sub = {m2: m2v, g1: g1v, g2: g2v, a: av, l1: l1v, l2: l2v, g3: g3v, b: bv}
            for be in bets:
                require_zero_ball(sp_expr_to_arb(be, sub), tol15, f"{reg} {lbl} beta=0")
            j8 = flint.arb_mat([[sp_expr_to_arb(j8_s[i, j], sub) for j in range(8)] for i in range(8)])
            jrr = flint.arb_mat([[j8[i, j] for j in range(4)] for i in range(4)])
            jrm = flint.arb_mat([[j8[i, j + 4] for j in range(4)] for i in range(4)])
            jmr = flint.arb_mat([[j8[i + 4, j] for j in range(4)] for i in range(4)])
            jmm = flint.arb_mat([[j8[i + 4, j + 4] for j in range(4)] for i in range(4)])
            j4 = jrr - jrm * jmm.solve(jmr)

            def count_eigs(mat):
                es = certified_mat_eigs(mat, 60)
                neg = 0
                ncplx = 0
                for ii, eg in enumerate(es):
                    require(eg.is_finite() and (eg.real < 0 or eg.real > 0), f"{reg} {lbl} eig real sign")
                    if eg.real < 0:
                        neg += 1
                    if abs(eg.imag) > 0:
                        ncplx += 1
                    else:
                        # Real polynomial: isolated real-part ball implies strictly real root
                        require_zero_ball(eg.imag, tol15, f"{reg} {lbl} eig imag")
                        for jj, other in enumerate(es):
                            if jj != ii:
                                require(eg.real < other.real or eg.real > other.real,
                                        f"{reg} {lbl} real eig isolation")
                require(ncplx % 2 == 0, f"{reg} {lbl} even ncplx")
                return neg, ncplx, es

            if is_a0:
                # Split into exact decoupled 6x6 (U4xU4) and 2x2 (anom) blocks (avoids double roots at O(32))
                idx6 = (0, 1, 2, 4, 5, 6)
                idx2 = (3, 7)
                for i in idx6:
                    for j in idx2:
                        require(sp.expand(j8_s[i, j].subs(z_ab, simultaneous=True)) == 0
                                and sp.expand(j8_s[j, i].subs(z_ab, simultaneous=True)) == 0,
                                "a=0 block decouple")
                j6 = flint.arb_mat([[j8[i, j] for j in idx6] for i in idx6])
                j2 = flint.arb_mat([[j8[i, j] for j in idx2] for i in idx2])
                rd6, nc6, e6 = count_eigs(j6)
                rd2, nc2, e2 = count_eigs(j2)
                rd8, nc8 = rd6 + rd2, nc6 + nc2
                e8 = sorted(e6 + e2, key=lambda z: (arb_sort_key(z.real), arb_sort_key(z.imag)))
                j3 = flint.arb_mat([[j4[i, j] for j in range(3)] for i in range(3)])
                rd3, _, e3 = count_eigs(j3)
                require(j4[3, 3] < 0 or j4[3, 3] > 0, "j4[3,3] sign")
                rd4 = rd3 + (1 if j4[3, 3] < 0 else 0)
                e4 = e3 + [flint.acb(j4[3, 3])]
                jmm3 = flint.arb_mat([[jmm[i, j] for j in range(3)] for i in range(3)])
                mm_neg3, _, emm3 = count_eigs(jmm3)
                require(jmm[3, 3] < 0 or jmm[3, 3] > 0, "jmm[3,3] sign")
                mm_neg = mm_neg3 + (1 if jmm[3, 3] < 0 else 0)
                emm = emm3 + [flint.acb(jmm[3, 3])]
            else:
                rd8, nc8, e8 = count_eigs(j8)
                rd4, _, e4 = count_eigs(j4)
                mm_neg, _, emm = count_eigs(jmm)
                rd6 = rd3 = None
            require(rd8 >= 2 and rd4 >= 2, f"{reg} {lbl} RD >= 2")
            if reg == "Litim":
                pg = (g1v * k_lit, g2v * k_lit, av * k_lit)
                pl = (l1v * k_lit ** 2, l2v * k_lit ** 2, g3v * k_lit ** 2, bv * k_lit ** 2)
                print(f"  Litim {lbl:8s}: r={fmt_a(ra, 8)}, s={fmt_a(sv, 8)}, m2={fmt_a(m2v, 8)}, g1={fmt_a(pg[0], 8)}, g2={fmt_a(pg[1], 8)}, a={fmt_a(pg[2], 8)}")
                print(f"    l1={fmt_a(pl[0], 8)}, l2={fmt_a(pl[1], 8)}, g3={fmt_a(pl[2], 8)}, b={fmt_a(pl[3], 8)}")
                print(f"    RD8={rd8} (U4={rd6}, ncplx={nc8}), RD4={rd4} (U4={rd3}), Jmm_neg={mm_neg}")
                print("    e8 = " + ", ".join(fmt_c(w, 7) for w in e8))
                print("    e4 = " + ", ".join(fmt_c(w, 7) for w in e4))
                print("    emm = " + ", ".join(fmt_c(w, 7) for w in emm))
                # Exact V_6 boundedness check on Delta_3
                if lbl == "A2":
                    v6_iso = pl[0] - abs(pl[3]) / 8
                    v4_r1 = pg[0] + fa(F(3, 4)) * pg[1]
                    require(v6_iso < -2 and v4_r1 < 0, "A2 unbounded")
                    v4_iso = pg[0] - abs(pg[2]) / 8
                    print(f"    V6(iso)={fmt_a(v6_iso, 8)} < 0, V4(r1)={fmt_a(v4_r1, 8)} < 0, V4(iso)={fmt_a(v4_iso, 7)}: PASS")
                elif lbl in ("C2_tilde", "A2_tilde"):
                    c0_v = pl[0] - abs(pl[3]) / 8
                    al_v = pl[1] + abs(pl[3]) / 6
                    be_v = pl[2]
                    require(al_v < 0 and be_v > 0, "V6 cubic signs")
                    h_end = al_v / 16 - be_v / 64
                    h_loc = 4 * (al_v * al_v * al_v) / (27 * (be_v * be_v))
                    require(h_end < h_loc, "h_end < h_loc")
                    v6_lb = c0_v + 4 * h_end
                    require(v6_lb > 0, f"{lbl} V6 > 0")
                    print(f"    V6 >= {fmt_a(v6_lb, 8)} > 0 (V4_iso={fmt_a(pg[0]-abs(pg[2])/8, 7)}, "
                          f"V4_r1={fmt_a(pg[0]+fa(F(3,4))*pg[1], 7)}): PASS")
                else:
                    require(pl[0] > 0, "O(32) V6 > 0")
            else:
                print(f"  WH {lbl:8s}: r={fmt_a(ra, 7)}, s={fmt_a(sv, 7)}, m2={fmt_a(m2v, 7)}, "
                      f"RD8={rd8} (U4={rd6}, ncplx={nc8}), RD4={rd4} (U4={rd3}), Jmm_neg={mm_neg}: PASS")
                print("    e8 = " + ", ".join(fmt_c(w, 6) for w in e8))


def check_7_cbl_heuristic(ba, ga, gma, om_t4_o32):
    print("\n=== [6] Section 8: Certified CBL approximants (heuristic, NOT a d=3 proof) ===")
    old_prec = flint.ctx.prec
    flint.ctx.prec = 128

    # O(32) eps-expansion y_{4,4} = -om_T4 at eps = 1: partial sums and Pade [3/2], [2/3], [3/3], [4/2], [2/4]
    y_c = [flint.arb(0)] + [-w for w in om_t4_o32]  # y_c[0..6]
    print("  O(32) y_44 eps-exp partial sums (L=1..6): "
          + ", ".join(fmt_a(sum(y_c[:k + 1], flint.arb(0)), 7) for k in range(1, 7)))

    tol10 = flint.arb(1) / (flint.arb(10) ** 10)
    tol20 = flint.arb(1) / (flint.arb(10) ** 20)

    def pade_at_1(cs, m_deg, n_deg):
        # Solve sum_{j=1}^n q_j cs[m+i-j] = -cs[m+i] for i=1..n, with cs[idx] = 0 for idx < 0
        require(len(cs) >= m_deg + n_deg + 1, "pade_at_1 short series")
        am = flint.arb_mat([
            [cs[m_deg + i - j] if m_deg + i - j >= 0 else flint.arb(0) for j in range(1, n_deg + 1)]
            for i in range(1, n_deg + 1)
        ])
        bm = flint.arb_mat([[-cs[m_deg + i]] for i in range(1, n_deg + 1)])
        qsol = am.solve(bm)
        qs = [flint.arb(1)] + [qsol[j, 0] for j in range(n_deg)]
        ps = [sum((qs[j] * cs[k - j] for j in range(min(k, n_deg) + 1)), flint.arb(0)) for k in range(m_deg + 1)]
        require(all(w.is_finite() for w in qs + ps), f"pade [{m_deg}/{n_deg}] finite coeffs")
        require(abs(qs[-1]) > 0, f"pade [{m_deg}/{n_deg}] full denom degree")
        # Certify Q * C - P == 0 through order m_deg + n_deg
        for k in range(m_deg + n_deg + 1):
            qc_k = sum((qs[j] * cs[k - j] for j in range(min(k, n_deg) + 1)), flint.arb(0))
            p_k = ps[k] if k <= m_deg else flint.arb(0)
            require_zero_ball(qc_k - p_k, tol20, f"pade [{m_deg}/{n_deg}] Q*C-P k={k}")
        # Strictly classify every denominator root for real poles in [0, 1]
        qp = flint.acb_poly([flint.acb(w) for w in qs])
        qrts = qp.roots(tol=flint.arb(1) / (flint.arb(2) ** 40))
        require(len(qrts) == n_deg and all(rt.is_finite() for rt in qrts), f"pade [{m_deg}/{n_deg}] roots")
        poles_01 = []
        for ii, rt in enumerate(qrts):
            if abs(rt.imag) > 0 or rt.real < 0 or rt.real > 1:
                continue
            require_zero_ball(rt.imag, tol10, f"pade [{m_deg}/{n_deg}] pole imag")
            require(rt.real > 0 and rt.real < 1, f"pade [{m_deg}/{n_deg}] pole in (0,1)")
            for jj, other in enumerate(qrts):
                if jj != ii:
                    require(rt.real < other.real or rt.real > other.real,
                            f"pade [{m_deg}/{n_deg}] real pole isolation")
            p_at = flint.arb(0)
            for c in reversed(ps):
                p_at = p_at * rt.real + c
            require(p_at.is_finite() and abs(p_at) > 0, f"pade [{m_deg}/{n_deg}] uncancelled pole")
            poles_01.append((rt.real, p_at))
        q1 = sum(qs, flint.arb(0))
        require(q1.is_finite() and abs(q1) > 0, f"pade [{m_deg}/{n_deg}] Q(1) != 0")
        val = sum(ps, flint.arb(0)) / q1
        require(val.is_finite(), f"pade [{m_deg}/{n_deg}] finite val")
        return val, poles_01

    for md, nd in ((3, 2), (2, 3), (3, 3), (4, 2), (2, 4)):
        pv, pls = pade_at_1(y_c, md, nd)
        if pls:
            p_info = ", ".join(f"pole={fmt_a(pr, 7)}, P(pole)={fmt_a(pp, 5)}" for pr, pp in pls)
            print(f"  O(32) y_44 Pade [{md}/{nd}](1) = {fmt_a(pv, 7)} (pole_in_[0,1]=True; {p_info})")
        else:
            print(f"  O(32) y_44 Pade [{md}/{nd}](1) = {fmt_a(pv, 7)} (pole_in_[0,1]=False)")

    # 3D MS-bar (eps=1) O(32) CBL via exact bisection bracket
    a6 = flint.arb(6)
    c_o = [flint.arb(-1)] + [ba[0][l][(l + 1, 0, 0)] for l in range(1, 7)]
    c_t4 = [flint.arb(-1)] + [ba[2][l][(l, 0, 1)] for l in range(1, 7)]
    c_eta_o = [2 * ga[l][(l, 0, 0)] for l in range(2, 7)]
    c_nu_o = [flint.arb(2)] + [-gma[l][(l, 0, 0)] for l in range(1, 7)]
    for l_max, bv, al in ((5, 15, 0), (5, 20, 0), (6, 10, 0), (6, 15, 0), (6, 20, 0), (6, 25, 0), (6, 20, 1)):
        mat = cbl_matrix(bv, al, l_max)
        lo, hi = F(14, 1000), F(15, 1000)
        flo = cbl_apply(c_o[:l_max + 1], a6, mat, cbl_moments(a6 * fa(lo), bv, al, l_max), l_max)
        fhi = cbl_apply(c_o[:l_max + 1], a6, mat, cbl_moments(a6 * fa(hi), bv, al, l_max), l_max)
        require(flo < 0 and fhi > 0, f"O(32) CBL bracket L={l_max} b={bv} al={al}")
        for _ in range(16):
            md = (lo + hi) * F(1, 2)
            fm = cbl_apply(c_o[:l_max + 1], a6, mat, cbl_moments(a6 * fa(md), bv, al, l_max), l_max)
            if fm < 0:
                lo = md
            elif fm > 0:
                hi = md
            else:
                break
        u_iv = arb_iv(lo, hi)
        moms_lo = cbl_moments(a6 * fa(lo), bv, al, l_max)
        moms_hi = cbl_moments(a6 * fa(hi), bv, al, l_max)
        # Note: w(ag*t) and (1-w)^{-2} are strictly increasing in g, so M_m(u_iv) in [M_m(lo), M_m(hi)]!
        moms_iv = [moms_lo[m].union(moms_hi[m]) for m in range(l_max + 1)]
        yt4 = -cbl_apply(c_t4[:l_max + 1], a6, mat, moms_iv, l_max)
        nuv = cbl_apply(c_nu_o[:l_max + 1], a6, mat, moms_iv, l_max)
        mat_e = cbl_matrix(bv, al, l_max - 2)
        etav = (u_iv * u_iv) * cbl_apply(c_eta_o[:l_max - 1], a6, mat_e, moms_iv[:l_max - 1], l_max - 2)
        print(f"  3D MS O(32) L={l_max} b={bv:2d} al={al}: u1*={fmt_a(u_iv, 6)}, "
              f"y_44={fmt_a(yt4, 5)}, eta={fmt_a(etav, 5)}, 1/nu={fmt_a(nuv, 6)}")

    # 3D MS-bar (eps=1) diagnostic at strong-coupling candidate points
    def ms_ray(pf):
        u1f, u2f, xf = pf
        qm = max(u1f + u2f, u1f + u2f * F(1, 4) + abs(xf) * F(1, 8))
        d = [fa(u1f / qm), fa(u2f / qm), fa(xf / qm)]
        cs = [[-d[i]] + [sum((v * ipow(d[0], a) * ipow(d[1], b) * ipow(d[2], c)
                              for (a, b, c), v in ba[i][l].items()), flint.arb(0))
                         for l in range(1, 7)] for i in range(3)]
        ce = [2 * sum((v * ipow(d[0], a) * ipow(d[1], b) * ipow(d[2], c)
                       for (a, b, c), v in ga[l].items()), flint.arb(0)) for l in range(2, 7)]
        cm = [flint.arb(2)] + [-sum((v * ipow(d[0], a) * ipow(d[1], b) * ipow(d[2], c)
                                     for (a, b, c), v in gma[l].items()), flint.arb(0)) for l in range(1, 7)]
        return fa(qm), cs, ce, cm

    for lbl, pf in (
        ("cand_A", (F(4406, 100000), F(5611, 100000), F(34613, 100000))),
        ("cand_U4", (F(12115, 100000), F(-11480, 100000), F(0))),
    ):
        qm, cs, ce, cm = ms_ray(pf)
        parts = []
        for l_max, bv, al in ((5, 20, 0), (6, 20, 0), (6, 12, 0), (6, 20, 1)):
            mat = cbl_matrix(bv, al, l_max)
            moms = cbl_moments(a6 * qm, bv, al, l_max)
            vs = [fmt_a(cbl_apply(cs[i][:l_max + 1], a6, mat, moms, l_max), 4) for i in range(3)]
            parts.append(f"L{l_max}b{bv}a{al}=[{','.join(vs)}]")
        print(f"  3D MS {lbl} (qm={fmt_a(qm, 5)}): " + " ".join(parts))
        for bv in (12, 20):
            moms = cbl_moments(a6 * qm, bv, 0, 6)
            et6 = (qm * qm) * cbl_apply(ce, a6, cbl_matrix(bv, 0, 4), moms[:5], 4)
            nu6 = cbl_apply(cm, a6, cbl_matrix(bv, 0, 6), moms, 6)
            print(f"    L=6 b={bv} al=0: eta={fmt_a(et6, 5)}, 1/nu={fmt_a(nu6, 5)}")

    # 3D MS-bar (eps=1) 171-distinct-ray x 4-radius moderate-coupling grid (q_max <= 6/100)
    rays = []
    for i3 in range(11):
        f3 = F(i3, 10)
        for i2 in range(6):
            rays.append((F(1), f3 * F(i2, 5), f3))
    for i1 in range(10):
        for i2 in range(11):
            rays.append((F(i1, 10), F(i2, 10), F(1)))
    rays = sorted(set(rays))
    require(len(rays) == 171, "171 distinct rays")
    # Precompute ray coeffs once
    ray_data = []
    for f1, f2, f3 in rays:
        d3 = 4 * (f3 - f2)
        d2 = F(4, 3) * f1 - F(2, 3) * (f2 + f3)
        d1 = f1 - d2
        if d2 == 0 and d3 == 0:
            continue  # skip O(32) ray
        da = (fa(d1), fa(d2), fa(d3))
        cs = [[-da[i]] + [sum((v * ipow(da[0], a) * ipow(da[1], b) * ipow(da[2], c)
                               for (a, b, c), v in ba[i][l].items()), flint.arb(0))
                          for l in range(1, 7)] for i in range(3)]
        dn = (da[0] * da[0] + da[1] * da[1] + da[2] * da[2]).sqrt()
        require(dn.is_finite() and dn > 0, "grid ray norm invalid")
        # Distance from O(32) ray: |d2| + |d3| >= 1/2
        ray_data.append((abs(d2) + abs(d3), dn, cs))
    n_used = sum(1 for dist, _, _ in ray_data if dist >= F(1, 2))
    for bv in (15, 20):
        mat = cbl_matrix(bv, 0, 6)
        min_lo = flint.arb(100)
        min_hi = flint.arb(100)
        for gf in (F(8, 1000), F(15, 1000), F(3, 100), F(6, 100)):
            moms = cbl_moments(a6 * fa(gf), bv, 0, 6)
            for dist, dn, cs in ray_data:
                if dist < F(1, 2):
                    continue
                rv = [cbl_apply(cs[i], a6, mat, moms, 6) for i in range(3)]
                rel = (rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2]).sqrt() / dn
                require(rel.is_finite(), "grid rel non-finite")
                if rel.lower() < min_lo:
                    min_lo = rel.lower()
                if rel.upper() < min_hi:
                    min_hi = rel.upper()
        min_rel = min_lo.union(min_hi)
        require(min_rel.is_finite(), "grid min_rel non-finite")
        print(f"  3D MS grid ({n_used}/171 rays, L=6, b={bv}, al=0, qm in {{0.008,0.015,0.03,0.06}}, |d2|+|d3|>=1/2): "
              f"min ||beta||/||g|| = {fmt_a(min_rel, 5)}")

    # BPV (2003) Table 3 (6-loop 3D MZM)
    bm = [{l: {} for l in range(1, 7)} for _ in range(3)]
    bm[0][1] = {(2, 0, 0): F(1), (1, 1, 0): F(4, 5), (0, 2, 0): F(3, 20), (0, 0, 2): F(2, 5)}
    bm[1][1] = {(1, 1, 0): F(3, 10), (0, 2, 0): F(2, 5), (0, 0, 2): F(-2, 5)}
    bm[2][1] = {(1, 0, 1): F(3, 10), (0, 1, 1): F(-3, 10)}
    bm[0][2] = {(3, 0, 0): F(-751, 5400), (2, 1, 0): F(-4, 27), (1, 2, 0): F(-553, 5400),
                (1, 0, 2): F(-41, 225), (0, 3, 0): F(-1, 25), (0, 1, 2): F(-2, 75)}
    bm[1][2] = {(2, 1, 0): F(-553, 5400), (1, 2, 0): F(-4, 27), (1, 0, 2): F(2, 25),
                (0, 3, 0): F(-73, 1350), (0, 1, 2): F(2, 45)}
    bm[2][2] = {(2, 0, 1): F(-553, 5400), (1, 1, 1): F(-11, 1350), (0, 2, 1): F(61, 2700),
                (0, 0, 3): F(4, 225)}
    for line in BPV_T3_DATA.strip().split("\n"):
        toks = line.split(" ")
        ijk = tuple(int(z) for z in toks[1].split(","))
        l_ord = sum(ijk) - 1
        if toks[0] == "UV":
            bm[0][l_ord][ijk] = F(toks[2])
            bm[1][l_ord][ijk] = F(toks[3])
        else:
            bm[2][l_ord][ijk] = F(toks[2])
    for l_ord in range(1, 7):
        require(bm[1][l_ord][(l_ord, 1, 0)] == bm[2][l_ord][(l_ord, 0, 1)], f"BPV T4 L={l_ord}")
        sh = abs(bm[0][l_ord][(l_ord, 1, 0)] + F(8, 17) * bm[1][l_ord][(l_ord, 1, 0)]
                 - (l_ord + 1) * F(8, 17) * bm[0][l_ord][(l_ord + 1, 0, 0)])
        require(sh < F(1, 10 ** 10), f"BPV shift L={l_ord}")
    a_bpv = arb_iv(F(881961, 10 ** 8), F(881963, 10 ** 8))
    a0_mzm = fa(F(6, 5)) * flint.arb.pi() * a_bpv
    # BPV O(32) bracket (L=6, b=10,15,20)
    co_m = [flint.arb(-1)] + [fa(bm[0][l][(l + 1, 0, 0)]) for l in range(1, 7)]
    ct_m = [flint.arb(-1)] + [fa(bm[2][l][(l, 0, 1)]) for l in range(1, 7)]
    for bv in (10, 15, 20):
        mat = cbl_matrix(bv, 0, 6)
        lo, hi = F(111, 100), F(113, 100)
        for _ in range(14):
            md = (lo + hi) * F(1, 2)
            fm = cbl_apply(co_m, a0_mzm, mat, cbl_moments(a0_mzm * fa(md), bv, 0, 6), 6)
            if fm < 0:
                lo = md
            elif fm > 0:
                hi = md
            else:
                break
        mlo = cbl_moments(a0_mzm * fa(lo), bv, 0, 6)
        mhi = cbl_moments(a0_mzm * fa(hi), bv, 0, 6)
        require(cbl_apply(co_m, a0_mzm, mat, mlo, 6) < 0 and cbl_apply(co_m, a0_mzm, mat, mhi, 6) > 0, "BPV O32")
        miv = [mlo[m].union(mhi[m]) for m in range(7)]
        yt4 = -cbl_apply(ct_m, a0_mzm, mat, miv, 6)
        print(f"  BPV MZM O(32) L=6 b={bv}: u_bar*={fmt_a(arb_iv(lo, hi), 6)}, y_44={fmt_a(yt4, 5)}")
    # BPV sign change of beta_{w_bar} along (2, -9/5, 1) -> (13/6, -2, 5/6) -> (5/2, -12/5, 1/2), plus cand_A/cand_U4
    p_v1 = (F(2), F(-9, 5), F(1))
    p_vb = (F(13, 6), F(-2), F(5, 6))
    p_v2 = (F(5, 2), F(-12, 5), F(1, 2))
    require(all(F(2, 3) * p_v1[i] + F(1, 3) * p_v2[i] == p_vb[i] for i in range(3)), "neg_v_bd collinear")
    for lbl, pb in (
        ("neg_v1", p_v1),
        ("neg_v_bd", p_vb),
        ("neg_v2", p_v2),
        ("cand_A", (F(352, 100), F(449, 100), F(692, 100))),
        ("cand_U4", (F(969, 100), F(-918, 100), F(0))),
    ):
        qm = max(pb[0] + pb[1], pb[0] + pb[1] * F(1, 4) + abs(pb[2]) * F(1, 2))
        require(pb[0] + pb[1] > 0 and pb[0] + pb[1] * F(1, 4) - abs(pb[2]) * F(1, 2) > 0, f"{lbl} in int C")
        d = [fa(w / qm) for w in pb]
        cs = [[-d[i]] + [sum((fa(v) * ipow(d[0], a) * ipow(d[1], b) * ipow(d[2], c)
                              for (a, b, c), v in bm[i][l].items()), flint.arb(0))
                         for l in range(1, 7)] for i in range(3)]
        parts = []
        for l_max, bv in ((4, 15), (5, 15), (6, 10), (6, 15), (6, 20)):
            mat = cbl_matrix(bv, 0, l_max)
            moms = cbl_moments(a0_mzm * fa(qm), bv, 0, l_max)
            rv = [fa(qm) * cbl_apply(cs[i][:l_max + 1], a0_mzm, mat, moms, l_max) for i in range(3)]
            require(all(w.is_finite() for w in rv), f"BPV {lbl} finite")
            if lbl == "neg_v1":
                require(rv[2] < 0 and rv[0] < fa(F(-1, 2)) and rv[1] > fa(F(17, 10)), "BPV neg_v1")
            elif lbl == "neg_v_bd":
                require(rv[2] > 0 and rv[0] < fa(F(-1, 2)) and rv[1] > fa(F(2)), "BPV neg_v_bd")
            elif lbl == "neg_v2":
                require(rv[2] > 0 and rv[0] < fa(F(-7, 10)) and rv[1] > fa(F(28, 10)), "BPV neg_v2")
            parts.append(f"L{l_max}b{bv}=[{','.join(fmt_a(w, 4) for w in rv)}]")
        print(f"  BPV MZM {lbl} {tuple(str(w) for w in pb)}: " + " ".join(parts))

    flint.ctx.prec = old_prec


def print_exact_6loop_table(beta, gam, gam_m2):
    print("\n=== [7] Complete exact 1- to 6-loop MS-bar RG coefficients ===")
    print("  Convention: (u1, u2, x) = (u1_ren, u2_ren, x_ren)/(16*pi^2), d = 4 - eps.")
    print("  beta_i = -eps*g_i + sum_{L=1}^6 beta_i^(L); eta = 2*gam; 1/nu = 2 - gam_m2.")
    lines = []
    for name, arr, l_start in (
        ("bu1", beta[0], 1),
        ("bu2", beta[1], 1),
        ("bx", beta[2], 1),
        ("gam", gam, 2),
        ("gam_m2", gam_m2, 1),
    ):
        for l_ord in range(l_start, 7):
            for (a, b, c) in sorted(arr[l_ord].keys(), key=lambda m: (-m[0], -m[1], m[2])):
                ln = f"  {name} L={l_ord} ({a},{b},{c}): {tvec_fmt(arr[l_ord][(a, b, c)])}"
                lines.append(ln)
                print(ln)
    digest = hashlib.sha256("\n".join(lines).encode("ascii")).hexdigest()
    per_l = [
        (len(beta[0][l]), len(beta[1][l]), len(beta[2][l]), len(gam[l]) if l >= 2 else 0, len(gam_m2[l]))
        for l in range(1, 7)
    ]
    print(f"  Monomial counts per loop (bu1,bu2,bx,gam,gam_m2): {per_l}")
    print(f"  Total nonzero monomials = {len(lines)}, SHA-256 = {digest}")


def main() -> None:
    flint.ctx.prec = 256
    print("PC-5344 standalone offline verification")
    print(f"Python {sys.version.split()[0]}, SymPy {sp.__version__}, python-flint {flint.__version__}")
    zv = build_zvals_arb()
    print(f"Certified zeta_{{3,5}} = {fmt_a(zv[TIDX['z35']], 30)}")

    basis = build_lam32_basis()
    cplx_bgs = [
        [(F(1), F(1)), (F(2), F(-1)), (F(0), F(1)), (F(1), F(2))],
        [(F(1), F(2)), (F(-1), F(1)), (F(2), F(0)), (F(3), F(-1))],
        [(F(1), F(0)), (F(1), F(0)), (F(1), F(0)), (F(0), F(1))],
        [(F(2), F(1)), (F(1), F(-2)), (F(3), F(1)), (F(1), F(0))],
        [(F(1), F(0)), (F(2), F(0)), (F(3), F(0)), (F(0), F(0))],
        [(F(1), F(1)), (F(1), F(-1)), (F(2), F(2)), (F(3), F(0))],
        [(F(1), F(0)), (F(1), F(0)), (F(2), F(0)), (F(-1), F(1))],
        [(F(3), F(0)), (F(1), F(1)), (F(1), F(2)), (F(2), F(-1))],
    ]
    cplx_jets = [basis_jets(d) for d in cplx_bgs]

    check_1_symmetry(basis, cplx_bgs, cplx_jets)
    q_star, b_q = check_2_and_3_cone_and_1loop()
    beta, gam, gam_m2, ba, ga, gma, om_t4_o32 = check_4_six_loop(basis, zv)
    check_5_twoloop_and_persistence(beta, ba, q_star, b_q)
    check_6_lpa(cplx_jets)
    check_7_cbl_heuristic(ba, ga, gma, om_t4_o32)
    print_exact_6loop_table(beta, gam, gam_m2)
    print(f"\nALL CHECKS PASSED ({_CHECK_COUNT} require() checks).")


# ==============================================================================
# EMBEDDED EXACT REFERENCE DATA
# KP_O32_DATA, KP_O8_DATA, and KP6_DATA are reformatted extracts from
# E. Panzer and M. V. Kompaniets, "6loop phi^4 theory" (University of Oxford,
# copyright 2017, https://doi.org/10.5287/bodleian:pvx4nMyQr), conveyed strictly
# under ODC-By 1.0 (https://opendatacommons.org/licenses/by/1-0/); see the
# split-license notice in the module docstring above.
# ==============================================================================
KP6_SHA256 = "c1c46c485ba899c0b6e705fc6d7e7486949844942d589dd0b0607f5292f0e689"

KP_O32_DATA = """bu1 1 0=80
bu1 2 0=-1320
bu1 3 0=66256,1=17472
bu1 4 0=-3026360,1=-2921344,2=698880,3=-2556160
bu1 5 0=184943424,1=239415872,2=-137226240,3=638337920,4=-191712000,5=-22990848,6=295081920
bu1 6 0=-9480291704,1=-19063698560,2=12938027136,3=-77115493120,4=52057657600,5=1946704384,6=-93884390912,7=-2207121408,8=231053755392/5,9=-4342824960,10=-27230846976/5,11=-390676787200/9,12=-1976532992
gam 2 0=34
gam 3 0=-680
gam 4 0=-14790
gam 5 0=-3380416,1=1962208,2=-297024
gam 6 0=-13889442,1=2320704,2=163890336,3=-73265920,4=54318400,5=-4345472
gam_m2 1 0=68
gam_m2 2 0=-340
gam_m2 3 0=40188
gam_m2 4 0=-1544348,1=-941120,2=-297024
gam_m2 5 0=119938672,1=123360160,2=-16249824,3=-5004800,4=54318400,5=-7909760
gam_m2 6 0=-4945542012,1=-53947619392/5,2=24960907968/5,3=-10105679104,4=-10469693440,5=-10666821632/5,6=38674386368/5,7=-2400789504/5,8=-42240073536/5,9=3717199872,10=2948410368/5"""

KP_O8_DATA = """bu1 1 0=32
bu1 2 0=-456
bu1 3 0=12448,1=5952
bu1 4 0=-414072,1=-399232,2=95232,3=-482560
bu1 5 0=15573120,1=21327296,2=-7864704,3=42718592,4=-14476800,5=-1536,6=41404608
bu1 6 0=-3102259576/5,1=-5930992768/5,2=2388763776/5,3=-12078910208/5,4=1480145152,5=-1823477248/5,6=-22436075008/5,7=-294912/5,8=76437153792/25,9=-833667072,10=-12440272896/25,11=-33896820736/9,12=-182288384"""

ON_T4_DATA = """0 0=4
1 0=-17/10
2 0=-143/1600
3 0=-44071/640000,1=1941/80000
4 0=-8948939/204800000,1=330153/12800000,2=5823/320000,3=-6819/320000
5 0=-2319794513/81920000000,1=1519861/10240000000,2=990459/51200000,3=295621/51200000,4=-6819/256000,5=-1815009/640000000,6=4520691/102400000
6 0=-258159740491/13107200000000,1=-2432009737/204800000000,2=4559583/40960000000,3=2398035657/40960000000,4=-14939/40960000,5=17323459/25600000000,6=-5898563883/81920000000,7=-5445027/1280000000,8=5603914629/51200000000,9=-18200121/2560000000,10=-42628707/3200000000,11=-11476027/192000000,12=-60447/20000000"""

BPV_T3_DATA = """UV 4,0,0 0.0521726542 0
UV 3,1,0 0.0943284891 0.0082425774
UV 2,2,0 0.101307937 0.0352787747
UV 2,0,2 0.10529853 -0.0365379374
UV 1,3,0 0.0612944404 0.0485646592
UV 1,1,2 0.0096560684 -0.00856024106
UV 0,4,0 0.013934483 0.0127746747
UV 0,2,2 -0.033458354 0.016749908
UV 0,0,4 -0.0158081156 0.00800526372
UV 5,0,0 -0.0205830351 0
UV 4,1,0 -0.0406573999 -0.0165182006
UV 3,2,0 -0.0555154064 -0.0379950888
UV 3,0,2 -0.0554550413 0.0106667354
UV 2,3,0 -0.0529488118 -0.0441328387
UV 2,1,2 -0.0101562476 -0.00163844246
UV 1,4,0 -0.0250493063 -0.0264689428
UV 1,2,2 0.0285562806 -0.00933100358
UV 1,0,4 0.00460313911 0.00264466761
UV 0,5,0 -0.00403223074 -0.0054784239
UV 0,3,2 0.00827027644 -0.00421798495
UV 0,1,4 -0.00074739545 0.000751462171
UV 6,0,0 0.0108927701 0
UV 5,1,0 0.0305113637 0.000519972577
UV 4,2,0 0.05054934 0.00682824039
UV 4,0,2 0.0359528478 -0.00866192578
UV 3,3,0 0.055702591 0.0198339892
UV 3,1,2 0.019505026 -0.00500471528
UV 2,4,0 0.0376289338 0.0239681302
UV 2,2,2 -0.00918437911 -0.00049757924
UV 2,0,4 0.00649735532 -0.00478632298
UV 1,5,0 0.0135430912 0.0121143686
UV 1,3,2 -0.00520588781 -0.00015566449
UV 1,1,4 0.00892272331 -0.00644936705
UV 0,6,0 0.00195283172 0.00210345121
UV 0,4,2 -0.000042403606 0.0000232000102
UV 0,2,4 0.00248127669 -0.000949407795
UV 0,0,6 -0.0000138859841 0.000230911869
UV 7,0,0 -0.00578599786 0
UV 6,1,0 -0.0167118671 -0.00498926754
UV 5,2,0 -0.0309210056 -0.0159991843
UV 5,0,2 -0.0223201773 0.00295466283
UV 4,3,0 -0.0426110785 -0.0268087818
UV 4,1,2 -0.0163196391 -0.00135070461
UV 3,4,0 -0.0402292054 -0.029458448
UV 3,2,2 0.00311298454 -0.00383770188
UV 3,0,4 -0.0115432383 0.00461784073
UV 2,5,0 -0.0234111131 -0.0203943972
UV 2,3,2 0.00452594729 -0.00157893132
UV 2,1,4 -0.0109265899 0.00435906825
UV 1,6,0 -0.00733233759 -0.00750892782
UV 1,4,2 0.00109452357 -0.000546285499
UV 1,2,4 -0.00117934744 0.000393239856
UV 1,0,6 0.00103714759 -0.000591465198
UV 0,7,0 -0.000934334786 -0.00108103783
UV 0,5,2 0.000134905627 -0.000206454834
UV 0,3,4 0.0006868813 -0.000537767236
UV 0,1,6 0.000550816481 -0.00046918919
W 3,0,1 0.0082425774
W 2,1,1 -0.0286626158
W 1,2,1 -0.018209011
W 1,0,3 0.0221761335
W 0,3,1 -0.000434920883
W 0,1,3 0.0230423535
W 4,0,1 -0.0165182006
W 3,1,1 -0.0193283018
W 2,2,1 -0.01454706
W 2,0,3 -0.0155117024
W 1,3,1 -0.00480590003
W 1,1,3 -0.00990890441
W 0,4,1 -0.000312387727
W 0,2,3 0.00104252159
W 0,0,5 0.000775960184
W 5,0,1 0.000519972577
W 4,1,1 -0.00833012972
W 3,2,1 -0.0106000754
W 3,0,3 0.0107231224
W 2,3,1 -0.00602064077
W 2,1,3 0.00390222416
W 1,4,1 -0.00229637061
W 1,2,3 -0.00572268276
W 1,0,5 -0.00169793557
W 0,5,1 -0.000366214748
W 0,3,3 -0.00241486655
W 0,1,5 -0.000885328883
W 6,0,1 -0.00498926754
W 5,1,1 -0.0108285244
W 4,2,1 -0.0134843143
W 4,0,3 -0.00802619344
W 3,3,1 -0.00957047769
W 3,1,3 -0.00427874015
W 2,4,1 -0.00339634035
W 2,2,3 0.00207216147
W 2,0,5 -0.000429888812
W 1,5,1 -0.000558386825
W 1,3,3 0.000859221454
W 1,1,5 -0.00118266259
W 0,6,1 -0.000033642391
W 0,4,3 -0.000144490092
W 0,2,5 -0.000337875244
W 0,0,7 -0.0000195695397"""

KP6_DATA = """Z2 2 1 e111|e| 1/6 34/3 1:0=-1/4
Z2 3 1 e112|22|e| 1/4 1360/27 1:0=-1/12;2:0=1/6
Z2 4 1 e112|23|33|e| 1/4 6188/81 1:0=-1/3;2:0=1/6;3:0=-1/12
Z2 4 2 e112|33|e33|| 1/8 14008/27 1:0=5/32;2:0=1/16;3:0=-1/8
Z2 4 3 e112|e3|333|| 1/12 1156/9 1:0=5/32;2:0=-1/32
Z2 4 4 e123|e23|33|| 1/4 6188/81 1:0=-13/96;2:0=7/48;3:0=-1/24
Z2 5 1 e112|23|34|44|e| 1/4 58616/243 1:0=-7/15;2:0=11/30;3:0=-2/15;4:0=1/30
Z2 5 2 e112|23|44|e44|| 1/4 130288/243 1:0=137/960,1=-3/20;2:0=11/160;3:0=-9/80;4:0=7/120
Z2 5 3 e112|23|e4|444|| 1/6 46240/81 1:0=7/128;2:0=-23/240;3:0=11/480
Z2 5 4 e112|33|444|e4|| 1/24 46240/81 1:0=-149/960;2:0=-17/240;3:0=7/240
Z2 5 5 e112|33|e44|44|| 1/16 1420384/243 1:0=-13/80,1=1/5;2:0=-1/8;3:0=-1/20;4:0=1/10
Z2 5 6 e112|34|334|4|e| 1/2 58616/243 1:0=-331/960,1=3/10;2:0=77/480;3:0=-23/240;4:0=1/40
Z2 5 7 e112|34|e34|44|| 1/4 130288/243 1:0=13/160,1=-1/20;2:0=19/240;3:0=-13/120;4:0=1/30
Z2 5 8 e112|e3|344|44|| 1/8 46240/81 1:0=209/960;2:0=-3/40;3:0=1/80
Z2 5 9 e123|234|34|4|e| 1/6 6188/81 1:1=-3/10,2=-3/5;2:1=3/5
Z2 5 10 e123|e23|44|44|| 1/8 130288/243 1:0=277/480,1=-3/5;2:0=-11/240;3:0=-7/120;4:0=1/60
Z2 5 11 e123|e24|34|44|| 1/2 58616/243 1:0=-347/960,1=1/10;2:0=39/160;3:0=-1/16;4:0=1/120
Z2 6 1 e112|23|34|45|55|e| 1/4 109208/243 1:0=-4/3;2:0=133/180;3:0=-13/45;4:0=13/180;5:0=-1/90
Z2 6 2 e112|23|34|55|e55|| 1/4 1689392/729 1:0=5809/11520,1=-53/240,2=-1/40;2:0=289/5760,1=13/120;3:0=-11/64;4:0=121/1440;5:0=-1/48
Z2 6 3 e112|23|34|e5|555|| 1/6 210392/243 1:0=1675/4608;2:0=-47/256;3:0=191/2880;4:0=-31/2880
Z2 6 4 e112|23|44|455|5|e| 1/8 470968/729 1:0=-49/640,1=-43/120,2=3/40;2:0=29/960,1=1/20;3:0=-67/480;4:0=7/80;5:0=-1/40
Z2 6 5 e112|23|44|555|e5|| 1/12 210392/243 1:0=707/7680,1=1/30;2:0=-19/3840;3:0=3/64;4:0=-1/64
Z2 6 6 e112|23|44|e55|55|| 1/8 4269584/729 1:0=-187/768,1=1/48,2=1/8;2:0=-11/384,1=-1/24;3:0=-23/960;4:0=41/480;5:0=-11/240
Z2 6 7 e112|23|45|445|5|e| 1/2 109208/243 1:0=-497/3840,1=9/40,2=1/20;2:0=2269/5760,1=-13/60;3:0=-563/2880;4:0=17/288;5:0=-7/720
Z2 6 8 e112|23|45|e45|55|| 1/4 470968/729 1:0=2843/11520,1=-3/10,2=-3/40;2:0=31/1152,1=1/5;3:0=-127/960;4:0=103/1440;5:0=-11/720
Z2 6 9 e112|23|e4|455|55|| 1/4 1849600/729 1:0=-1/240,1=1/120;2:0=-307/2880;3:0=37/720;4:0=-7/720
Z2 6 10 e112|33|344|5|55|e| 1/16 610912/243 1:0=959/2880,1=-1/20,2=3/20;2:0=-59/480,1=1/10;3:0=7/720;4:0=3/40;5:0=-7/180
Z2 6 11 e112|33|444|55|5|e| 1/48 476272/81 1:0=221/1280,1=-7/80;2:0=29/320;3:0=13/320;4:0=-1/40
Z2 6 12 e112|33|445|45|5|e| 1/4 1689392/729 1:0=703/1280,1=-1/48,2=-1/20;2:0=155/1152,1=-19/120;3:0=-377/2880;4:0=103/1440;5:0=-13/720
Z2 6 13 e112|33|445|e5|55|| 1/16 1849600/729 1:0=-11/24;2:0=-7/288;3:0=1/18;4:0=-1/72
Z2 6 14 e112|33|e34|5|555|| 1/12 476272/81 1:0=-223/2304,1=-1/48;2:0=-1/48;3:0=197/2880;4:0=-13/720
Z2 6 15 e112|33|e44|55|55|| 1/32 16092064/243 1:0=29/192,1=1/12,2=-1/4;2:0=13/96,1=-1/6;3:0=5/48;4:0=1/24;5:0=-1/12
Z2 6 16 e112|33|e45|45|55|| 1/8 4269584/729 1:0=-511/2880,1=23/120,2=-1/40;2:0=-11/288,1=-1/60;3:0=-13/240;4:0=31/360;5:0=-1/36
Z2 6 17 e112|34|334|5|55|e| 1/8 109208/243 1:0=-341/5760,1=7/60,2=-3/20;2:0=5/192,1=-1/10;3:0=-17/288;4:0=13/240;5:0=-1/72
Z2 6 18 e112|34|335|4|55|e| 1/8 1546048/729 1:0=-341/5760,1=9/20,2=-11/40;2:0=5/192,1=1/15;3:0=-17/288;4:0=13/240;5:0=-1/72
Z2 6 19 e112|34|335|5|e55|| 1/4 470968/729 1:0=553/2880,1=-19/120,2=-1/40;2:0=-17/480,1=-1/60;3:0=-37/720;4:0=1/15;5:0=-7/360
Z2 6 20 e112|34|335|e|555|| 1/24 210392/243 1:0=3/256;2:0=7/384;3:0=11/240;4:0=-7/480
Z2 6 21 e112|34|345|45|5|e| 1/2 247520/729 1:1=-13/10,2=-17/40,3=21/20;2:1=19/30,2=1/10;3:1=-4/15
Z2 6 22 e112|34|345|e5|55|| 1/2 109208/243 1:0=-1903/1920,1=3/5,2=1/40;2:0=1019/2880,1=-7/30;3:0=-217/1440;4:0=29/720;5:0=-1/180
Z2 6 23 e112|34|355|45|e5|| 1/2 109208/243 1:0=-1903/1920,1=3/5,2=-1/10;2:0=1019/2880,1=-1/15;3:0=-217/1440;4:0=29/720;5:0=-1/180
Z2 6 24 e112|34|355|e4|55|| 1/4 1689392/729 1:0=-1769/2880,1=7/20;2:0=-11/480;3:0=-13/720;4:0=1/24;5:0=-1/90
Z2 6 25 e112|34|e33|5|555|| 1/24 476272/81 1:0=-223/2304,1=-1/48;2:0=-1/48;3:0=197/2880;4:0=-13/720
Z2 6 26 e112|34|e34|55|55|| 1/8 610912/243 1:0=157/5760,1=-7/40,2=1/20;2:0=-61/192,1=17/60;3:0=53/1440;4:0=11/240;5:0=-1/72
Z2 6 27 e112|34|e35|45|55|| 1/2 1689392/729 1:0=29/3840,1=11/240,2=1/20;2:0=1319/5760,1=-11/120;3:0=-101/576;4:0=71/1440;5:0=-1/144
Z2 6 28 e112|34|e55|445|5|| 1/16 4269584/729 1:0=-511/2880,1=23/120,2=-1/40;2:0=-11/288,1=-1/60;3:0=-13/240;4:0=31/360;5:0=-1/36
Z2 6 29 e112|e3|334|5|555|| 1/24 39304/27 1:0=-7/32;2:0=5/128;3:0=-1/384
Z2 6 30 e112|e3|344|55|55|| 1/16 476272/81 1:0=59/1280,1=7/80;2:0=-53/640;3:0=3/80;4:0=-1/160
Z2 6 31 e112|e3|345|45|55|| 1/8 210392/243 1:0=293/1280,1=7/40;2:0=-71/640;3:0=11/480;4:0=-1/480
Z2 6 32 e112|e3|444|555|5|| 1/72 39304/27 1:0=-11/384;2:0=5/192;3:0=-1/192
Z2 6 33 e112|e3|445|455|5|| 1/8 210392/243 1:0=1249/1920,1=-3/20;2:0=-173/960;3:0=17/480;4:0=-1/240
Z2 6 34 e123|224|4|555|e5|| 1/24 210392/243 1:0=401/3840,1=-7/40;2:0=-3/80;3:0=11/320;4:0=-1/120
Z2 6 35 e123|224|5|445|5|e| 1/4 109208/243 1:0=261/640,1=7/60,2=-3/20;2:0=47/960,1=-1/10;3:0=-49/480;4:0=11/240;5:0=-1/120
Z2 6 36 e123|234|45|45|5|e| 1/2 135796/729 1:4=-25/12,5=1/6;2:3=5/3
Z2 6 37 e123|234|45|55|e5|| 1/2 247520/729 1:1=-7/40,2=-3/10,3=-1/30;2:1=11/20,2=-3/20;3:1=-1/10
Z2 6 38 e123|245|45|445||e| 1/4 247520/729 1:1=-7/40,2=-3/10,3=23/60;2:1=11/20,2=-3/20;3:1=-1/10
Z2 6 39 e123|e23|34|5|555|| 1/12 210392/243 1:0=583/1152,1=1/24;2:0=-91/384;3:0=25/576;4:0=-1/288
Z2 6 40 e123|e23|44|55|55|| 1/16 4269584/729 1:0=443/1920,1=-43/60,2=23/40;2:0=-197/960,1=2/15;3:0=11/480;4:0=7/240;5:0=-1/120
Z2 6 41 e123|e23|45|45|55|| 1/8 470968/729 1:0=10453/5760,1=-101/60,2=-1/10;2:0=-587/2880,1=13/30;3:0=-11/160;4:0=17/720;5:0=-1/360
Z2 6 42 e123|e24|33|5|555|| 1/6 210392/243 1:0=-73/512,1=1/24;2:0=-11/768;3:0=1/30;4:0=-7/960
Z2 6 43 e123|e24|34|55|55|| 1/4 1689392/729 1:0=2243/5760,1=-1/4,2=-7/40;2:0=-31/960,1=2/15;3:0=-77/1440;4:0=1/48;5:0=-1/360
Z2 6 44 e123|e24|35|45|55|| 1 109208/243 1:0=-1323/1280,1=13/24,2=1/10;2:0=3037/5760,1=-11/60;3:0=-347/2880;4:0=5/288;5:0=-1/720
Z2 6 45 e123|e24|55|445|5|| 1/4 470968/729 1:0=1211/1280,1=-97/120,2=1/8;2:0=-239/1920,1=1/12;3:0=-11/192;4:0=13/480;5:0=-1/240
Z2 6 46 e123|e45|334|5|55|| 1/8 470968/729 1:0=-49/1440,1=-3/40,2=1/40;2:0=-19/240,1=1/60;3:0=-17/360;4:0=1/20;5:0=-1/90
Z2 6 47 e123|e45|344|55|5|| 1/8 1546048/729 1:0=2243/5760,1=-1/4,2=-7/40;2:0=-31/960,1=2/15;3:0=-77/1440;4:0=1/48;5:0=-1/360
Z2 6 48 e123|e45|345|45|5|| 1/4 247520/729 1:1=-5/8,2=-1/2,3=2/3;2:1=7/12,2=1/4;3:1=-1/6
Z2 6 49 e123|e45|444|555||| 1/72 39304/27 1:0=-11/384;2:0=5/192;3:0=-1/192
Z2 6 50 e123|e45|445|455||| 1/8 109208/243 1:0=2243/5760,1=-1/4,2=-1/20;2:0=-31/960,1=-1/30;3:0=-77/1440;4:0=1/48;5:0=-1/360
Z4 1 1 ee11|ee| 3/2 40/9 1:0=1
Z4 2 1 ee11|22|ee| 3/4 412/9 2:0=-1
Z4 2 2 ee12|e22|e| 3 182/27 1:0=1/2;2:0=-1/2
Z4 3 1 e112|e3|e33|e| 3/2 1724/81 1:0=-1/3;2:0=-1/3;3:0=1/3
Z4 3 2 e123|e23|e3|e| 1 182/27 1:1=2
Z4 3 3 ee11|22|33|ee| 3/8 41776/81 3:0=1
Z4 3 4 ee11|23|e33|e| 3/2 3832/81 2:0=-1/2;3:0=1/2
Z4 3 5 ee12|223|3|ee| 3/4 3832/81 1:0=1/3;2:0=-2/3;3:0=1/3
Z4 3 6 ee12|e23|33|e| 6 1724/81 1:0=2/3;2:0=-1/2;3:0=1/6
Z4 3 7 ee12|e33|e33|| 3/2 3832/81 1:0=-1/3;2:0=-1/3;3:0=1/3
Z4 3 8 ee12|ee3|333|| 1/2 1360/27 1:0=-3/8;2:0=1/6
Z4 4 1 e112|34|e34|e4|e| 6 7280/243 1:1=3/2,2=-3/4;2:1=-1/2
Z4 4 2 e112|e2|34|e44|e| 3/4 13852/243 2:0=-1/4;3:0=1/2;4:0=-1/4
Z4 4 3 e112|e3|e34|44|e| 6 3212/81 1:0=-1/3;2:0=-5/24;3:0=1/3;4:0=-1/8
Z4 4 4 e112|e3|e44|e44|| 3/2 49688/243 1:0=1/4,1=-1/2;2:0=1/4;3:0=1/4;4:0=-1/4
Z4 4 5 e123|e24|34|e4|e| 3 3994/243 1:3=5
Z4 4 6 ee11|22|33|44|ee| 3/16 473296/81 4:0=-1
Z4 4 7 ee11|22|34|e44|e| 3/4 125576/243 3:0=1/2;4:0=-1/2
Z4 4 8 ee11|23|334|4|ee| 3/4 125576/243 2:0=-1/3;3:0=2/3;4:0=-1/3
Z4 4 9 ee11|23|e34|44|e| 3 49688/243 2:0=-2/3;3:0=1/2;4:0=-1/6
Z4 4 10 ee11|23|e44|e44|| 3/4 17968/81 2:0=1/3;3:0=1/3;4:0=-1/3
Z4 4 11 ee11|23|ee4|444|| 1/2 14008/27 2:0=3/8;3:0=-1/6
Z4 4 12 ee12|223|4|e44|e| 3/2 13852/243 1:0=-1/4;2:0=1/24;3:0=5/12;4:0=-5/24
Z4 4 13 ee12|233|34|4|ee| 3/2 49688/243 1:0=11/12,1=-1/2;2:0=-13/12;3:0=5/12;4:0=-1/12
Z4 4 14 ee12|233|44|e4|e| 3/2 45472/243 1:0=-5/12,1=1/2;2:0=-1/12;3:0=1/4;4:0=-1/12
Z4 4 15 ee12|234|34|e4|e| 3 7280/243 1:1=3/2,2=3/4;2:1=-3/2
Z4 4 16 ee12|334|334||ee| 3/8 17968/81 1:0=-1,1=1;2:0=1/3;3:0=1/3;4:0=-1/6
Z4 4 17 ee12|334|344|e|e| 3/2 3212/81 1:0=-5/12;2:0=-1/12;3:0=1/4;4:0=-1/12
Z4 4 18 ee12|e23|34|44|e| 6 3212/81 1:0=5/4;2:0=-19/24;3:0=1/4;4:0=-1/24
Z4 4 19 ee12|e23|44|e44|| 3 49688/243 1:0=-5/12,1=1/2;2:0=-1/12;3:0=1/4;4:0=-1/12
Z4 4 20 ee12|e23|e4|444|| 1 6188/81 1:0=-121/192;2:0=11/32;3:0=-1/16
Z4 4 21 ee12|e33|344|4|e| 3 13852/243 1:0=-1/3;2:0=-5/24;3:0=1/3;4:0=-1/8
Z4 4 22 ee12|e33|444|e4|| 1 6188/81 1:0=37/192;2:0=5/32;3:0=-5/48
Z4 4 23 ee12|e33|e44|44|| 3/4 125576/243 1:0=1/4,1=-1/2;2:0=1/4;3:0=1/4;4:0=-1/4
Z4 4 24 ee12|e34|334|4|e| 6 3212/81 1:0=5/4,1=-1;2:0=-19/24;3:0=1/4;4:0=-1/24
Z4 4 25 ee12|e34|e34|44|| 3/2 13852/243 1:0=-1/2,1=1;2:0=-5/12;3:0=1/3;4:0=-1/12
Z4 4 26 ee12|ee3|344|44|| 3/4 54400/243 1:0=-7/24;2:0=1/4;3:0=-1/12
Z4 5 1 e112|23|45|e45|e5|e| 6 33124/729 1:1=31/10,2=-21/20,3=7/10;2:1=-7/10,2=3/20;3:1=1/10
Z4 5 2 e112|23|e4|455|e5|e| 3 77888/729 1:0=4/15;2:0=-2/15;3:0=17/60;4:0=-1/5;5:0=1/20
Z4 5 3 e112|23|e4|e45|55|e| 3 77888/729 1:0=4/15;2:0=-2/15;3:0=17/60;4:0=-1/5;5:0=1/20
Z4 5 4 e112|23|e4|e55|e55|| 3 229664/729 1:0=3/10,1=-1/2,2=3/20;2:0=3/20,1=1/10;3:0=1/10;4:0=-1/4;5:0=1/10
Z4 5 5 e112|33|e44|e5|55|e| 3/8 1528192/729 1:0=-1/5,1=-2/5,2=3/5;2:0=-1/5,1=2/5;3:0=-1/5;4:0=-1/5;5:0=1/5
Z4 5 6 e112|33|e45|45|e5|e| 3 74984/243 1:1=1/5,2=-9/10,3=7/5;2:1=-3/5,2=3/10;3:1=1/5
Z4 5 7 e112|34|345|e5|e5|e| 6 26552/729 1:3=5,4=-5/2,5=-1;2:3=-1
Z4 5 8 e112|34|e34|e5|55|e| 3 24392/243 1:1=1/5,2=-9/10,3=-8/5;2:1=-3/5,2=3/10;3:1=1/5
Z4 5 9 e112|34|e35|45|e5|e| 12 66604/729 1:3=5,4=-5/2,5=1/5;2:3=-1
Z4 5 10 e112|34|e35|e4|55|e| 3 144848/729 1:1=1/5,2=-9/10,3=-3/5;2:1=-3/5,2=3/10;3:1=1/5
Z4 5 11 e112|34|e35|e5|e55|| 6 24392/243 1:1=1/5,2=-9/10,3=-3/5;2:1=-3/5,2=3/10;3:1=1/5
Z4 5 12 e112|34|e55|e45|e5|| 3/2 144848/729 1:1=1/5,2=-9/10,3=7/5;2:1=-3/5,2=3/10;3:1=1/5
Z4 5 13 e112|e2|33|45|e55|e| 3/8 381440/729 3:0=1/4;4:0=-1/2;5:0=1/4
Z4 5 14 e112|e2|34|e45|55|e| 3 52664/243 2:0=-1/3;3:0=7/12;4:0=-1/3;5:0=1/12
Z4 5 15 e112|e2|34|e55|e55|| 3/4 238096/729 2:0=1/6;4:0=-1/3;5:0=1/6
Z4 5 16 e112|e3|334|5|e55|e| 3/4 86320/729 1:0=4/15;2:0=3/10;3:0=-1/6;4:0=-4/15;5:0=2/15
Z4 5 17 e112|e3|344|55|e5|e| 3/2 149560/729 1:1=-1/10,2=-3/20;2:0=19/60,1=-1/10;4:0=-11/60;5:0=1/15
Z4 5 18 e112|e3|345|45|e5|e| 3 33124/729 1:1=-13/10,2=3/20,3=-7/10;2:1=-9/10,2=-3/20;3:1=9/10
Z4 5 19 e112|e3|445|455|e|e| 3/2 77888/729 2:0=19/60;4:0=-11/60;5:0=1/15
Z4 5 20 e112|e3|e34|45|55|e| 6 77888/729 1:0=-14/15;2:0=-19/60;3:0=7/15;4:0=-11/60;5:0=1/30
Z4 5 21 e112|e3|e34|55|e55|| 3 229664/729 1:1=-1/10,2=-3/20;2:0=19/60,1=-1/10;4:0=-11/60;5:0=1/15
Z4 5 22 e112|e3|e34|e5|555|| 1 58616/243 1:0=151/384;2:0=197/960;3:0=-103/480;4:0=11/240
Z4 5 23 e112|e3|e44|455|5|e| 3 52664/243 1:0=3/10,1=-1/2,2=3/20;2:0=3/20,1=1/10;3:0=1/10;4:0=-1/4;5:0=1/10
Z4 5 24 e112|e3|e44|555|e5|| 1/2 58616/243 1:0=-151/960,1=1/5;2:0=-53/480;3:0=-23/240;4:0=3/40
Z4 5 25 e112|e3|e44|e55|55|| 3/4 1671536/729 1:0=-1/5,1=-2/5,2=3/5;2:0=-1/5,1=2/5;3:0=-1/5;4:0=-1/5;5:0=1/5
Z4 5 26 e112|e3|e45|445|5|e| 6 77888/729 1:0=-14/15,1=-1/5,2=3/10;2:0=-19/60,1=1/5;3:0=7/15;4:0=-11/60;5:0=1/30
Z4 5 27 e112|e3|e45|e45|55|| 3/2 52664/243 1:0=29/30,1=-1/2,2=-3/20;2:0=1/12,1=-1/10;3:0=4/15;4:0=-1/4;5:0=1/15
Z4 5 28 e123|e23|45|45|e5|e| 3/2 7280/243 1:5=36/5
Z4 5 29 e123|e23|e4|e5|555|| 1 6188/81 1:1=-27/20,2=3/10;2:1=1/5
Z4 5 30 e123|e24|35|45|e5|e| 12 6970/243 1:6=441/40
Z4 5 31 e123|e24|55|e45|e5|| 3 66604/729 1:3=5,4=-5/2,5=-11/5;2:3=-1
Z4 5 32 e123|e24|e5|e45|55|| 6 33124/729 1:1=31/10,2=-21/20,3=-23/10;2:1=-7/10,2=3/20;3:1=1/10
Z4 5 33 e123|e45|e45|445||e| 3/2 26552/729 1:3=5,4=-5/2,5=-17/5;2:3=-1
Z4 5 34 e123|e45|e45|e45|5|| 2 7280/243 1:5=36/5
Z4 5 35 ee11|22|33|44|55|ee| 3/32 48275200/729 5:0=1
Z4 5 36 ee11|22|33|45|e55|e| 3/8 4260160/729 4:0=-1/2;5:0=1/2
Z4 5 37 ee11|22|34|445|5|ee| 3/8 4260160/729 3:0=1/3;4:0=-2/3;5:0=1/3
Z4 5 38 ee11|22|34|e45|55|e| 3/2 1671536/729 3:0=2/3;4:0=-1/2;5:0=1/6
Z4 5 39 ee11|22|34|e55|e55|| 3/8 1679968/729 3:0=-1/3;4:0=-1/3;5:0=1/3
Z4 5 40 ee11|22|34|ee5|555|| 1/4 1420384/243 3:0=-3/8;4:0=1/6
Z4 5 41 ee11|23|334|4|55|ee| 3/16 4260160/729 3:0=1/3;4:0=-2/3;5:0=1/3
Z4 5 42 ee11|23|334|5|e55|e| 3/4 381440/729 2:0=1/4;3:0=-1/24;4:0=-5/12;5:0=5/24
Z4 5 43 ee11|23|344|45|5|ee| 3/2 1671536/729 2:0=-11/12,1=1/2;3:0=13/12;4:0=-5/12;5:0=1/12
Z4 5 44 ee11|23|344|55|e5|e| 3/4 1519760/729 2:0=5/12,1=-1/2;3:0=1/12;4:0=-1/4;5:0=1/12
Z4 5 45 ee11|23|345|45|e5|e| 3/2 74984/243 2:1=-3/2,2=-3/4;3:1=3/2
Z4 5 46 ee11|23|444|455||ee| 1/8 1420384/243 3:0=-3/8;4:0=1/6
Z4 5 47 ee11|23|445|445||ee| 3/8 1679968/729 2:0=1,1=-1;3:0=-1/3;4:0=-1/3;5:0=1/6
Z4 5 48 ee11|23|445|455|e|e| 3/4 229664/729 2:0=5/12;3:0=1/12;4:0=-1/4;5:0=1/12
Z4 5 49 ee11|23|e34|45|55|e| 3 229664/729 2:0=-5/4;3:0=19/24;4:0=-1/4;5:0=1/24
Z4 5 50 ee11|23|e34|55|e55|| 3/2 1528192/729 2:0=5/12,1=-1/2;3:0=1/12;4:0=-1/4;5:0=1/12
Z4 5 51 ee11|23|e34|e5|555|| 1/2 130288/243 2:0=121/192;3:0=-11/32;4:0=1/16
Z4 5 52 ee11|23|e44|455|5|e| 3/2 238096/729 2:0=1/3;3:0=5/24;4:0=-1/3;5:0=1/8
Z4 5 53 ee11|23|e44|555|e5|| 1/2 130288/243 2:0=-37/192;3:0=-5/32;4:0=5/48
Z4 5 54 ee11|23|e44|e55|55|| 3/8 1679968/729 2:0=-1/4,1=1/2;3:0=-1/4;4:0=-1/4;5:0=1/4
Z4 5 55 ee11|23|e45|445|5|e| 3 229664/729 2:0=-5/4,1=1;3:0=19/24;4:0=-1/4;5:0=1/24
Z4 5 56 ee11|23|e45|e45|55|| 3/4 238096/729 2:0=1/2,1=-1;3:0=5/12;4:0=-1/3;5:0=1/12
Z4 5 57 ee11|23|ee4|455|55|| 3/4 560320/243 2:0=7/24;3:0=-1/4;4:0=1/12
Z4 5 58 ee12|223|3|45|e55|e| 3/4 381440/729 2:0=-1/6;3:0=1/2;4:0=-1/2;5:0=1/6
Z4 5 59 ee12|223|4|445|5|ee| 3/8 381440/729 1:0=-1/15;2:0=4/15;3:0=1/5;4:0=-2/5;5:0=2/15
Z4 5 60 ee12|223|4|e45|55|e| 3 52664/243 1:0=-8/15;2:0=7/60;3:0=43/120;4:0=-17/60;5:0=3/40
Z4 5 61 ee12|223|4|e55|e55|| 3/4 238096/729 1:0=1/6,1=-3/10,2=-3/20;2:0=-1/30,1=2/5;3:0=-1/60;4:0=-3/10;5:0=3/20
Z4 5 62 ee12|223|4|ee5|555|| 1/2 130288/243 1:0=157/640;2:0=-11/240;3:0=-7/40;4:0=1/15
Z4 5 63 ee12|233|34|5|e55|e| 3 52664/243 1:0=-11/30,1=-1/10,2=3/20;2:0=-1/15,1=1/10;3:0=61/120;4:0=-4/15;5:0=7/120
Z4 5 64 ee12|233|44|45|5|ee| 3/8 1519760/729 1:0=-8/15,2=3/5;2:0=3/10,1=-3/5;3:0=7/30;4:0=-1/6;5:0=1/30
Z4 5 65 ee12|233|44|e5|55|e| 3/2 1519760/729 1:0=3/10,1=1/5,2=-3/5;2:0=1/20,1=1/10;3:0=1/20;4:0=-3/20;5:0=1/20
Z4 5 66 ee12|233|45|44|5|ee| 3/4 1528192/729 1:0=-8/15,2=3/5;2:0=3/10,1=-3/5;3:0=7/30;4:0=-1/6;5:0=1/30
Z4 5 67 ee12|233|45|45|e5|e| 3 144848/729 1:1=8/5,3=-7/5;2:1=-3/2,2=9/20;3:1=3/10
Z4 5 68 ee12|233|45|e4|55|e| 3 149560/729 1:0=-2/3,1=7/10,2=-3/20;2:0=-1/30,1=-1/10;3:0=11/40;4:0=-2/15;5:0=1/40
Z4 5 69 ee12|234|34|45|5|ee| 3/4 74984/243 1:1=7/5,2=9/10,3=-8/5;2:1=-12/5,2=-6/5;3:1=6/5
Z4 5 70 ee12|234|34|e5|55|e| 3 144848/729 1:1=8/5,3=8/5;2:1=-3/2,2=9/20;3:1=3/10
Z4 5 71 ee12|234|35|44|5|ee| 3 229664/729 1:0=73/30,1=-3/2,2=-3/20;2:0=-9/4,1=9/10;3:0=3/4;4:0=-3/20;5:0=1/60
Z4 5 72 ee12|234|35|45|e5|e| 6 66604/729 1:3=3,4=5/2,5=-1/5;2:3=-4
Z4 5 73 ee12|234|35|e4|55|e| 6 24392/243 1:1=8/5,3=3/5;2:1=-3/2,2=9/20;3:1=3/10
Z4 5 74 ee12|234|35|ee|555|| 1/4 130288/243 1:0=-215/192;2:0=25/24;3:0=-7/24;4:0=1/30
Z4 5 75 ee12|333|345||e55|e| 1/2 130288/243 2:0=3/16;3:0=-13/48;4:0=1/12
Z4 5 76 ee12|333|444|5|5|ee| 1/24 46240/81 1:0=-5/192;2:0=-3/40;3:0=1/30
Z4 5 77 ee12|333|445|5|e5|e| 1 58616/243 1:0=-11/384;2:0=33/320;3:0=-11/96;4:0=3/80
Z4 5 78 ee12|334|335||e55|e| 3/4 238096/729 1:0=11/15,1=1/10,2=-9/20;2:0=1/5,1=1/5;3:0=-11/60;4:0=-7/30;5:0=7/60
Z4 5 79 ee12|334|344|5|5|ee| 3/8 229664/729 1:0=-8/15,1=1/5,2=3/10;2:0=3/10,1=1/5;3:0=7/30;4:0=-1/6;5:0=1/30
Z4 5 80 ee12|334|345|5|e5|e| 6 24392/243 1:1=8/5,3=-12/5;2:1=-3/2,2=9/20;3:1=3/10
Z4 5 81 ee12|334|345|e|55|e| 3 77888/729 1:0=-2/3;2:0=-1/30;3:0=11/40;4:0=-2/15;5:0=1/40
Z4 5 82 ee12|334|355|4|e5|e| 3 149560/729 1:0=-2/3,1=-3/10,2=3/20;2:0=-1/30,1=1/10;3:0=11/40;4:0=-2/15;5:0=1/40
Z4 5 83 ee12|334|355|5|ee5|| 3/4 238096/729 1:0=-7/5,1=11/10,2=-3/20;2:0=29/60,1=-1/10;3:0=17/60;4:0=-13/60;5:0=1/20
Z4 5 84 ee12|334|355|e|e55|| 3/2 229664/729 1:0=3/10,1=-2/5,2=-3/10;2:0=1/20,1=3/10;3:0=1/20;4:0=-3/20;5:0=1/20
Z4 5 85 ee12|334|455|55|ee|| 3/16 1679968/729 1:0=7/10,1=3/5,2=-6/5;2:0=1/5,1=1/5;3:0=-1/5;4:0=-1/5;5:0=1/10
Z4 5 86 ee12|334|455|e4|5|e| 3/2 86320/729 1:0=4/15;2:0=-2/15;3:0=17/60;4:0=-1/5;5:0=1/20
Z4 5 87 ee12|334|455|e5|e5|| 3 77888/729 1:0=-2/3,1=1/5,2=3/10;2:0=-1/30,1=1/5;3:0=11/40;4:0=-2/15;5:0=1/40
Z4 5 88 ee12|345|345|e4|5|e| 3 26552/729 1:3=3,4=5/2,5=-7/5;2:3=-4
Z4 5 89 ee12|345|345|ee|55|| 3/8 238096/729 1:0=-101/30,1=14/5,2=3/10;2:0=13/15,1=-9/5;3:0=2/5;4:0=-1/5;5:0=1/30
Z4 5 90 ee12|e23|34|45|55|e| 6 77888/729 1:0=14/5;2:0=-19/12;3:0=11/24;4:0=-1/12;5:0=1/120
Z4 5 91 ee12|e23|34|55|e55|| 3 229664/729 1:0=-1/5,1=9/10,2=3/20;2:0=-1/15,1=-2/5;3:0=13/60;4:0=-1/10;5:0=1/60
Z4 5 92 ee12|e23|34|e5|555|| 2 58616/243 1:0=-2387/1920;2:0=41/60;3:0=-13/80;4:0=1/60
Z4 5 93 ee12|e23|44|455|5|e| 3 52664/243 1:0=-2/3,1=7/10,2=-3/20;2:0=-1/30,1=-1/10;3:0=11/40;4:0=-2/15;5:0=1/40
Z4 5 94 ee12|e23|44|555|e5|| 1 58616/243 1:0=103/320,1=-1/5;2:0=37/960;3:0=-19/160;4:0=7/240
Z4 5 95 ee12|e23|44|e55|55|| 3/2 1671536/729 1:0=3/10,1=1/5,2=-3/5;2:0=1/20,1=1/10;3:0=1/20;4:0=-3/20;5:0=1/20
Z4 5 96 ee12|e23|45|445|5|e| 6 77888/729 1:0=14/5,1=-7/5,2=-3/10;2:0=-19/12,1=4/5;3:0=11/24;4:0=-1/12;5:0=1/120
Z4 5 97 ee12|e23|45|e45|55|| 3 52664/243 1:0=-9/5,1=23/10,2=3/20;2:0=7/60,1=-9/10;3:0=19/60;4:0=-7/60;5:0=1/60
Z4 5 98 ee12|e23|e4|455|55|| 3/2 247520/729 1:0=-841/960,1=-1/10;2:0=49/96;3:0=-13/80;4:0=1/40
Z4 5 99 ee12|e33|344|5|55|e| 3/2 238096/729 1:1=-1/10,2=-3/20;2:0=19/60,1=-1/10;4:0=-11/60;5:0=1/15
Z4 5 100 ee12|e33|345|4|55|e| 3 52664/243 1:0=-14/15;2:0=-19/60;3:0=7/15;4:0=-11/60;5:0=1/30
Z4 5 101 ee12|e33|444|55|5|e| 1/2 130288/243 1:0=-151/960,1=1/5;2:0=-53/480;3:0=-23/240;4:0=3/40
Z4 5 102 ee12|e33|445|45|5|e| 3 52664/243 1:0=-14/15,1=-1/5,2=3/10;2:0=-19/60,1=1/5;3:0=7/15;4:0=-11/60;5:0=1/30
Z4 5 103 ee12|e33|445|55|e5|| 3/2 381440/729 1:0=3/10,1=-1/2,2=3/20;2:0=3/20,1=1/10;3:0=1/10;4:0=-1/4;5:0=1/10
Z4 5 104 ee12|e33|445|e5|55|| 3/2 247520/729 1:0=293/960,1=1/10;2:0=1/160;3:0=-11/80;4:0=7/120
Z4 5 105 ee12|e33|e34|5|555|| 1 130288/243 1:0=151/384;2:0=197/960;3:0=-103/480;4:0=11/240
Z4 5 106 ee12|e33|e44|55|55|| 3/8 4260160/729 1:0=-1/5,1=-2/5,2=3/5;2:0=-1/5,1=2/5;3:0=-1/5;4:0=-1/5;5:0=1/5
Z4 5 107 ee12|e33|e45|45|55|| 3/2 381440/729 1:0=29/30,1=-1/2,2=-3/20;2:0=1/12,1=-1/10;3:0=4/15;4:0=-1/4;5:0=1/15
Z4 5 108 ee12|e34|334|5|55|e| 3 77888/729 1:0=-1/5,1=-3/5,2=3/10;2:0=-1/15,1=1/5;3:0=13/60;4:0=-1/10;5:0=1/60
Z4 5 109 ee12|e34|335|4|55|e| 3 149560/729 1:0=-1/5,1=-9/10,2=9/20;2:0=-1/15,1=-1/5;3:0=13/60;4:0=-1/10;5:0=1/60
Z4 5 110 ee12|e34|335|5|e55|| 3 52664/243 1:0=-2/3,1=-3/10,2=3/20;2:0=-1/30,1=1/10;3:0=11/40;4:0=-2/15;5:0=1/40
Z4 5 111 ee12|e34|335|e|555|| 1 58616/243 1:0=103/320;2:0=37/960;3:0=-19/160;4:0=7/240
Z4 5 112 ee12|e34|345|45|5|e| 6 33124/729 1:1=5/2,2=21/20,3=-23/10;2:1=-9/5,2=-3/5;3:1=3/5
Z4 5 113 ee12|e34|345|e5|55|| 6 77888/729 1:0=14/5,1=-8/5;2:0=-19/12,1=1;3:0=11/24;4:0=-1/12;5:0=1/120
Z4 5 114 ee12|e34|355|44|5|e| 3 86320/729 1:0=-1/3,1=4/5,2=-3/10;2:0=1/3,1=-1/5;3:0=1/8;4:0=-1/6;5:0=1/24
Z4 5 115 ee12|e34|355|45|e5|| 6 77888/729 1:0=14/5,1=-13/5,2=3/10;2:0=-19/12,1=1/5;3:0=11/24;4:0=-1/12;5:0=1/120
Z4 5 116 ee12|e34|355|e4|55|| 3 229664/729 1:0=-1/5,1=-3/10,2=3/4;2:0=-1/15;3:0=13/60;4:0=-1/10;5:0=1/60
Z4 5 117 ee12|e34|555|e44|5|| 1 58616/243 1:0=-11/384;2:0=33/320;3:0=-11/96;4:0=3/80
Z4 5 118 ee12|e34|e34|55|55|| 3/4 238096/729 1:0=-17/6,1=14/5,2=-3/10;2:0=6/5,1=-6/5;3:0=-1/30;4:0=-2/15;5:0=1/30
Z4 5 119 ee12|e34|e35|45|55|| 3 52664/243 1:0=-13/30,1=9/10,2=-9/20;2:0=-29/30,1=1/5;3:0=11/20;4:0=-2/15;5:0=1/60
Z4 5 120 ee12|ee3|334|5|555|| 1/4 46240/81 1:0=857/1920;2:0=-13/80;3:0=1/60
Z4 5 121 ee12|ee3|344|55|55|| 3/8 560320/243 1:0=81/320,1=-3/20;2:0=1/20;3:0=-3/20;4:0=1/20
Z4 5 122 ee12|ee3|345|45|55|| 3/4 247520/729 1:0=-193/960,1=-2/5;2:0=19/60;3:0=-7/60;4:0=1/60
Z4 5 123 ee12|ee3|444|555|5|| 1/12 46240/81 1:0=-5/192;2:0=-3/40;3:0=1/30
Z4 5 124 ee12|ee3|445|455|5|| 3/4 247520/729 1:0=-25/24,1=2/5;2:0=8/15;3:0=-1/6;4:0=1/30
Z4 6 1 e112|23|34|56|e56|e6|e| 6 313768/2187 1:1=34/5,2=-43/20,3=7/5,4=-1/4,5=-1/20;2:1=-43/30,2=3/10,3=-7/60;3:1=1/5,2=-1/40;4:1=-1/60
Z4 6 2 e112|23|34|e5|e66|e66|| 3 716240/729 1:0=221/180,1=-11/10,2=1/4,3=-7/60;2:0=119/360,1=1/6,2=-1/40;3:0=3/20,1=-1/60;4:0=-13/40;5:0=13/90;6:0=-1/36
Z4 6 3 e112|23|44|e55|e6|66|e| 3/2 4745776/2187 1:0=-23/60,1=-1/15,2=3/5,3=-3/20;2:0=-19/120,1=2/5,2=-7/40;3:0=-1/12,1=-7/60;4:0=-7/120;5:0=1/5;6:0=-1/12
Z4 6 4 e112|23|44|e56|56|e6|e| 3 697424/2187 1:1=1/10,2=-6/5,3=21/10,4=-3/4,5=13/20;2:1=-4/5,2=9/20,3=-7/20;3:1=3/10,2=-3/40;4:1=-1/20
Z4 6 5 e112|23|45|456|e6|e6|e| 6 188900/2187 1:3=31/3,4=-25/6,5=-5/3,6=19/6,7=1/2;2:3=-5/3,4=5/12,5=1/6;3:3=1/6
Z4 6 6 e112|23|45|466|e5|e6|e| 6 393872/2187 1:1=1/10,2=-6/5,3=-17/30,4=1/12,5=11/60;2:1=-4/5,2=9/20,3=-1/60;3:1=3/10,2=-3/40;4:1=-1/20
Z4 6 7 e112|23|45|e45|e6|66|e| 6 393872/2187 1:1=1/10,2=-6/5,3=-19/10,4=1/2,5=3/20;2:1=-4/5,2=9/20,3=3/20;3:1=3/10,2=-3/40;4:1=-1/20
Z4 6 8 e112|23|45|e46|56|e6|e| 12 89668/729 1:3=31/3,4=-25/6,5=1/3,6=359/120,7=-1/10;2:3=-5/3,4=5/12,5=-1/30;3:3=1/6
Z4 6 9 e112|23|45|e46|e5|66|e| 6 179072/729 1:1=1/10,2=-6/5,3=-17/30,4=1/12,5=11/60;2:1=-4/5,2=9/20,3=-1/60;3:1=3/10,2=-3/40;4:1=-1/20
Z4 6 10 e112|23|45|e46|e6|e66|| 6 393872/2187 1:1=1/10,2=-6/5,3=-17/30,4=1/12,5=11/60;2:1=-4/5,2=9/20,3=-1/60;3:1=3/10,2=-3/40;4:1=-1/20
Z4 6 11 e112|23|45|e66|e56|e6|| 3 179072/729 1:1=1/10,2=-6/5,3=21/10,4=-3/4,5=13/20;2:1=-4/5,2=9/20,3=-7/20;3:1=3/10,2=-3/40;4:1=-1/20
Z4 6 12 e112|23|e3|45|e56|66|e| 3 2005376/2187 2:0=-4/9;3:0=2/3;4:0=-17/36;5:0=1/6;6:0=-1/36
Z4 6 13 e112|23|e3|45|e66|e66|| 3/2 2308928/2187 2:0=2/9;3:0=1/18;4:0=-1/3;5:0=2/9;6:0=-1/18
Z4 6 14 e112|23|e4|455|66|e6|e| 3 615056/729 1:0=-1/90,1=1/2,2=-1/10,3=7/60;2:0=11/120,1=-1/15,2=1/40;3:0=-7/90,1=1/60;4:0=-13/120;5:0=1/9;6:0=-1/36
Z4 6 15 e112|23|e4|455|e6|66|e| 3 716240/729 1:0=-1/90,1=1/2,2=-1/10,3=7/60;2:0=11/120,1=-1/15,2=1/40;3:0=-7/90,1=1/60;4:0=-13/120;5:0=1/9;6:0=-1/36
Z4 6 16 e112|23|e4|456|56|e6|e| 6 313768/2187 1:1=-7/5,2=19/20,3=-7/10,4=1/4,5=1/20;2:1=-7/10,2=-3/20,3=7/60;3:1=9/10,2=1/40;4:1=-19/60
Z4 6 17 e112|23|e4|456|e5|66|e| 6 483400/2187 1:0=13/30;2:0=-19/72;3:0=49/120;4:0=-5/18;5:0=11/120;6:0=-1/72
Z4 6 18 e112|23|e4|556|566|e|e| 3 483400/2187 1:0=-1/90;2:0=11/120;3:0=-7/90;4:0=-13/120;5:0=1/9;6:0=-1/36
Z4 6 19 e112|23|e4|556|e56|6|e| 6 483400/2187 1:0=13/30,1=-16/15,2=3/10,3=-17/30;2:0=-19/72,1=1/5,2=-1/20;3:0=49/120,1=-1/30;4:0=-5/18;5:0=11/120;6:0=-1/72
Z4 6 20 e112|23|e4|556|e66|e6|| 3 786952/2187 1:0=-1/3,1=-1/30,2=1/4,3=1/10;2:0=-1/30,1=1/6,2=-1/20;3:0=1/24,1=-1/30;4:0=-23/120;5:0=19/120;6:0=-1/24
Z4 6 21 e112|23|e4|e45|56|66|e| 6 483400/2187 1:0=13/30;2:0=-19/72;3:0=49/120;4:0=-5/18;5:0=11/120;6:0=-1/72
Z4 6 22 e112|23|e4|e45|66|e66|| 3 716240/729 1:0=-1/90,1=1/2,2=-1/10,3=7/60;2:0=11/120,1=-1/15,2=1/40;3:0=-7/90,1=1/60;4:0=-13/120;5:0=1/9;6:0=-1/36
Z4 6 23 e112|23|e4|e45|e6|666|| 2 109208/243 1:0=-4267/23040;2:0=35/256;3:0=-389/1920;4:0=101/960;5:0=-13/720
Z4 6 24 e112|23|e4|e55|566|6|e| 3 786952/2187 1:0=-1/3,1=-1/30,2=1/4,3=1/10;2:0=-1/30,1=1/6,2=-1/20;3:0=1/24,1=-1/30;4:0=-23/120;5:0=19/120;6:0=-1/24
Z4 6 25 e112|23|e4|e55|e66|66|| 3/2 2537552/729 1:0=-23/60,1=-1/15,2=3/5,3=-3/20;2:0=-19/120,1=2/5,2=-7/40;3:0=-1/12,1=-7/60;4:0=-7/120;5:0=1/5;6:0=-1/12
Z4 6 26 e112|23|e4|e56|556|6|e| 6 483400/2187 1:0=13/30,1=-16/15,2=3/10,3=-17/30;2:0=-19/72,1=1/5,2=-1/20;3:0=49/120,1=-1/30;4:0=-5/18;5:0=11/120;6:0=-1/72
Z4 6 27 e112|23|e4|e56|e56|66|| 3 786952/2187 1:0=-34/45,1=1,3=1;2:0=-23/180;3:0=11/60;4:0=-23/90;5:0=5/36;6:0=-1/36
Z4 6 28 e112|33|345|6|e56|e6|e| 3 697424/2187 1:1=23/30,2=-21/20,3=49/30,4=-1/2,5=19/10;2:1=-7/10,2=7/20,3=-7/30;3:1=7/30,2=-1/20;4:1=-1/30
Z4 6 29 e112|33|345|e|e66|e66|| 3/16 1635328/729 2:0=-1/9;3:0=-2/9;4:0=1/9;5:0=2/9;6:0=-1/9
Z4 6 30 e112|33|445|56|e6|e6|e| 3 2139296/2187 1:1=-1/10,2=-3/20,3=1/10,4=1/6,5=-5/6;2:1=-1/10,2=9/20,3=-1/30;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 31 e112|33|445|e5|e6|66|e| 3/4 2292064/2187 1:0=11/30,1=-1/5,2=3/10;2:0=-7/45,1=1/5;3:0=-19/90;4:0=1/45;5:0=13/90;6:0=-1/18
Z4 6 32 e112|33|445|e6|e6|e66|| 3/4 716240/729 1:0=11/30,1=-11/30,2=1/4,3=-7/30;2:0=-7/45,1=1/6,2=-1/20;3:0=-19/90,1=-1/30;4:0=1/45;5:0=13/90;6:0=-1/18
Z4 6 33 e112|33|456|45|e6|e6|e| 3 684280/2187 1:3=7/3,4=-25/6,5=-5/3,6=19/3,7=1;2:3=-5/3,4=5/6,5=1/3;3:3=1/3
Z4 6 34 e112|33|456|e4|56|e6|e| 3/2 697424/2187 1:1=31/30,2=3/20,3=-7/30,4=1/2,5=-19/10;2:1=23/30,2=-1/20,3=7/30;3:1=19/30,2=1/20;4:1=-19/30
Z4 6 35 e112|33|e34|5|e66|e66|| 3/2 4889120/2187 1:0=11/30,1=-1/5,2=3/10;2:0=-7/45,1=1/5;3:0=-19/90;4:0=1/45;5:0=13/90;6:0=-1/18
Z4 6 36 e112|33|e44|56|56|e6|e| 3/2 4719488/2187 1:1=-1/10,2=-3/20,3=21/10,4=-3/2,5=1/10;2:1=-1/10,2=9/20,3=-7/10;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 37 e112|33|e44|e5|66|e66|| 3/8 51636128/2187 1:0=1/6,1=1/3,2=1/2,3=-1;2:0=1/6,1=1/3,2=-1/2;3:0=1/6,1=-1/3;4:0=1/6;5:0=1/6;6:0=-1/6
Z4 6 38 e112|33|e45|45|e6|66|e| 3 2139296/2187 1:1=-1/10,2=-3/20,3=-9/10,4=1,5=-9/10;2:1=-1/10,2=9/20,3=3/10;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 39 e112|33|e45|46|56|e6|e| 6 2126152/2187 1:3=7/3,4=-25/6,5=1/3,6=359/60,7=-1/5;2:3=-5/3,4=5/6,5=-1/15;3:3=1/3
Z4 6 40 e112|33|e45|46|e5|66|e| 3 2139296/2187 1:1=-1/10,2=-3/20,3=1/10,4=1/6,5=-5/6;2:1=-1/10,2=9/20,3=-1/30;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 41 e112|33|e45|46|e6|e66|| 3 4719488/2187 1:1=-1/10,2=-3/20,3=1/10,4=1/6,5=-5/6;2:1=-1/10,2=9/20,3=-1/30;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 42 e112|33|e45|66|e56|e6|| 3/2 7603232/2187 1:1=-1/10,2=-3/20,3=21/10,4=-3/2,5=1/10;2:1=-1/10,2=9/20,3=-7/10;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 43 e112|33|e45|e4|e6|666|| 1/2 1689392/729 1:0=-553/1280,1=5/12,2=-1/16;2:0=-199/1152,1=-1/24;3:0=-317/2880;4:0=223/1440;5:0=-13/360
Z4 6 44 e112|33|e45|e6|556|6|e| 3/4 4745776/2187 1:0=-163/90,1=-1/15,2=3/5,3=53/30;2:0=-19/60,1=2/5,2=-1/20;3:0=-1/45,1=-1/30;4:0=-7/36;5:0=1/5;6:0=-1/18
Z4 6 45 e112|33|e45|e6|e56|66|| 3 716240/729 1:0=221/180,1=-9/10,2=7/20,3=-5/4;2:0=119/360,1=7/30,2=-1/8;3:0=3/20,1=-1/12;4:0=-13/40;5:0=13/90;6:0=-1/36
Z4 6 46 e112|34|335|6|e56|e6|e| 6 313768/2187 1:1=23/30,2=-21/20,3=-28/15,4=3/4;2:1=-7/10,2=7/20,3=4/15;3:1=7/30,2=-1/20;4:1=-1/30
Z4 6 47 e112|34|345|e6|56|e6|e| 12 177616/2187 1:6=1029/80,8=-6189/800,9=-3,10=27/50;2:6=-147/80
Z4 6 48 e112|34|345|e6|e6|e66|| 3/2 100208/729 1:3=7/3,4=-25/6,5=-5/3,6=-3,7=1;2:3=-5/3,4=5/6,5=1/3;3:3=1/3
Z4 6 49 e112|34|355|e6|e56|6|e| 6 380728/2187 1:3=7/3,4=-25/6,5=-8/3,6=239/240,7=8/5;2:3=-5/3,4=5/6,5=8/15;3:3=1/3
Z4 6 50 e112|34|355|e6|e66|e6|| 1 52664/243 1:1=-1/10,2=-3/20,3=-9/10,4=1,5=-13/10;2:1=-1/10,2=9/20,3=3/10;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 51 e112|34|356|45|e6|e6|e| 12 289340/2187 1:6=1029/80,8=-6189/800,9=-3/2,10=27/50;2:6=-147/80
Z4 6 52 e112|34|356|56|e56|e|e| 6 179476/2187 1:5=36/5,6=-63/20,7=-18/5;2:5=-6/5
Z4 6 53 e112|34|356|e4|56|e6|e| 6 291200/2187 1:5=6,7=-18/5;2:5=-6/5
Z4 6 54 e112|34|356|e5|566|e|e| 3 100208/729 1:3=7/3,4=-25/6,5=-5/3,6=-2/3,7=1;2:3=-5/3,4=5/6,5=1/3;3:3=1/3
Z4 6 55 e112|34|356|e5|e56|6|e| 12 177616/2187 1:6=1029/80,8=-6189/800,10=27/50;2:6=-147/80
Z4 6 56 e112|34|356|e5|e66|e6|| 6 380728/2187 1:3=7/3,4=-25/6,5=-2/3,6=323/240,7=2/5;2:3=-5/3,4=5/6,5=2/15;3:3=1/3
Z4 6 57 e112|34|555|e46|e6|6|e| 1 247520/729 1:1=-9/80,2=21/40,3=-21/40;2:1=7/20,2=-9/80;3:1=-3/40
Z4 6 58 e112|34|556|e45|e6|6|e| 6 393872/2187 1:1=1/10,2=-6/5,3=-47/30,4=4/3,5=77/60;2:1=-4/5,2=9/20,3=29/60;3:1=3/10,2=-3/40;4:1=-1/20
Z4 6 59 e112|34|556|e56|e56||e| 3 100208/729 1:3=7/3,4=-25/6,5=-11/3,6=5/3,7=11/5;2:3=-5/3,4=5/6,5=11/15;3:3=1/3
Z4 6 60 e112|34|e34|55|66|e6|e| 3/2 1835744/2187 1:1=-1/10,2=-3/20,3=-9/10,4=1,5=-9/10;2:1=-1/10,2=9/20,3=3/10;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 61 e112|34|e34|56|56|e6|e| 3 291200/2187 1:5=6,7=-18/5;2:5=-6/5
Z4 6 62 e112|34|e34|e5|e6|666|| 1 247520/729 1:1=-9/80,2=21/40,3=29/40;2:1=7/20,2=-9/80;3:1=-3/40
Z4 6 63 e112|34|e35|45|66|e6|e| 3 1822600/2187 1:3=7/3,4=-25/6,5=1/3,6=-67/20,7=-1/5;2:3=-5/3,4=5/6,5=-1/15;3:3=1/3
Z4 6 64 e112|34|e35|45|e6|66|e| 3 186584/243 1:3=7/3,4=-25/6,5=1/3,6=-67/20,7=-1/5;2:3=-5/3,4=5/6,5=-1/15;3:3=1/3
Z4 6 65 e112|34|e35|46|56|e6|e| 12 123148/729 1:6=1029/80,8=-6189/800,9=3/2,10=27/50;2:6=-147/80
Z4 6 66 e112|34|e35|46|e5|66|e| 6 380728/2187 1:3=7/3,4=-25/6,5=-2/3,6=-797/240,7=2/5;2:3=-5/3,4=5/6,5=2/15;3:3=1/3
Z4 6 67 e112|34|e35|46|e6|e66|| 3 201392/729 1:3=7/3,4=-25/6,5=1/3,6=-61/60,7=-1/5;2:3=-5/3,4=5/6,5=-1/15;3:3=1/3
Z4 6 68 e112|34|e35|56|566|e|e| 6 380728/2187 1:3=7/3,4=-25/6,5=-2/3,6=-797/240,7=2/5;2:3=-5/3,4=5/6,5=2/15;3:3=1/3
Z4 6 69 e112|34|e35|56|e56|6|e| 12 289340/2187 1:6=1029/80,8=-6189/800,9=3/2,10=27/50;2:6=-147/80
Z4 6 70 e112|34|e35|56|e66|e6|| 6 460832/2187 1:3=7/3,4=-25/6,5=1/3,6=-61/60,7=-1/5;2:3=-5/3,4=5/6,5=-1/15;3:3=1/3
Z4 6 71 e112|34|e35|66|556|e|e| 3 617320/2187 1:1=-1/10,2=-3/20,3=-7/5,4=17/12,5=-1/3;2:1=-1/10,2=9/20,3=7/15;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 72 e112|34|e35|66|e55|6|e| 3 52664/243 1:1=-1/10,2=-3/20,3=-7/5,4=17/12,5=-1/3;2:1=-1/10,2=9/20,3=7/15;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 73 e112|34|e35|66|e56|e6|| 6 460832/2187 1:3=7/3,4=-25/6,5=-5/3,6=-39/20,7=1;2:3=-5/3,4=5/6,5=1/3;3:3=1/3
Z4 6 74 e112|34|e35|e4|e6|666|| 2 247520/729 1:1=-9/80,2=21/40,3=37/120;2:1=7/20,2=-9/80;3:1=-3/40
Z4 6 75 e112|34|e35|e5|666|e6|| 2 247520/729 1:1=-9/80,2=21/40,3=37/120;2:1=7/20,2=-9/80;3:1=-3/40
Z4 6 76 e112|34|e35|e6|556|6|e| 6 393872/2187 1:1=1/10,2=-6/5,3=-29/10,4=7/4,5=5/4;2:1=-4/5,2=9/20,3=13/20;3:1=3/10,2=-3/40;4:1=-1/20
Z4 6 77 e112|34|e35|e6|566|e6|| 6 179072/729 1:1=1/10,2=-6/5,3=-47/30,4=4/3,5=-43/60;2:1=-4/5,2=9/20,3=29/60;3:1=3/10,2=-3/40;4:1=-1/20
Z4 6 78 e112|34|e35|e6|e56|66|| 6 393872/2187 1:1=1/10,2=-6/5,3=-47/30,4=4/3,5=-43/60;2:1=-4/5,2=9/20,3=29/60;3:1=3/10,2=-3/40;4:1=-1/20
Z4 6 79 e112|34|e55|e45|66|6|e| 3 659696/729 1:1=-1/10,2=-3/20,3=1/10,4=1/6,5=-5/6;2:1=-1/10,2=9/20,3=-1/30;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 80 e112|34|e55|e46|56|6|e| 3 1822600/2187 1:3=7/3,4=-25/6,5=1/3,6=359/60,7=-1/5;2:3=-5/3,4=5/6,5=-1/15;3:3=1/3
Z4 6 81 e112|34|e56|445|6|e6|e| 3 697424/2187 1:1=1/10,2=-6/5,3=11/10,4=1/2,5=-9/4;2:1=-4/5,2=9/20,3=3/20;3:1=3/10,2=-3/40;4:1=-1/20
Z4 6 82 e112|34|e56|455|66|e|e| 1/2 1519760/729 1:1=-1/10,2=-3/20,3=-9/10,4=1,5=7/10;2:1=-1/10,2=9/20,3=3/10;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 83 e112|34|e56|456|56|e|e| 3 514648/2187 1:5=6/5,6=63/5,7=-18/5;2:5=-6/5
Z4 6 84 e112|34|e56|e45|56|6|e| 12 123148/729 1:6=1029/80,8=-6189/800,9=9/2,10=27/50;2:6=-147/80
Z4 6 85 e112|34|e56|e45|66|e6|| 6 1822600/2187 1:3=7/3,4=-25/6,5=-5/3,6=23/60,7=1;2:3=-5/3,4=5/6,5=1/3;3:3=1/3
Z4 6 86 e112|34|e56|e45|e6|66|| 3 179072/729 1:1=1/10,2=-6/5,3=11/10,4=1/2,5=-9/4;2:1=-4/5,2=9/20,3=3/20;3:1=3/10,2=-3/40;4:1=-1/20
Z4 6 87 e112|34|e56|e55|e66|6|| 3/2 1835744/2187 1:1=-1/10,2=-3/20,3=-9/10,4=1,5=7/10;2:1=-1/10,2=9/20,3=3/10;3:1=3/10,2=-3/20;4:1=-1/10
Z4 6 88 e112|34|e56|e56|556||e| 6 380728/2187 1:3=7/3,4=-25/6,5=-8/3,6=-377/240,7=8/5;2:3=-5/3,4=5/6,5=8/15;3:3=1/3
Z4 6 89 e112|34|e56|e56|e56|6|| 3 291200/2187 1:5=6/5,6=63/5,7=-18/5;2:5=-6/5
Z4 6 90 e112|e2|33|44|56|e66|e| 3/16 12789904/2187 4:0=-1/4;5:0=1/2;6:0=-1/4
Z4 6 91 e112|e2|33|45|e56|66|e| 3/2 1677488/729 3:0=1/3;4:0=-7/12;5:0=1/3;6:0=-1/12
Z4 6 92 e112|e2|33|45|e66|e66|| 3/8 5192672/2187 3:0=-1/6;5:0=1/3;6:0=-1/6
Z4 6 93 e112|e2|34|445|6|e66|e| 3/4 1233848/2187 2:0=1/8;3:0=-7/48;4:0=-3/16;5:0=5/16;6:0=-5/48
Z4 6 94 e112|e2|34|455|66|e6|e| 3/4 4585568/2187 2:0=5/24,1=-1/4;3:0=-1/6,1=1/4;4:0=-1/6;5:0=1/6;6:0=-1/24
Z4 6 95 e112|e2|34|456|56|e6|e| 3/2 697424/2187 2:1=-3/4,2=-3/8;3:1=3/2,2=3/8;4:1=-3/4
Z4 6 96 e112|e2|34|556|566|e|e| 3/4 786952/2187 2:0=5/24;3:0=-1/6;4:0=-1/6;5:0=1/6;6:0=-1/24
Z4 6 97 e112|e2|34|e45|56|66|e| 3 786952/2187 2:0=-5/8;3:0=49/48;4:0=-25/48;5:0=7/48;6:0=-1/48
Z4 6 98 e112|e2|34|e45|66|e66|| 3/2 4745776/2187 2:0=5/24,1=-1/4;3:0=-1/6,1=1/4;4:0=-1/6;5:0=1/6;6:0=-1/24
Z4 6 99 e112|e2|34|e45|e6|666|| 1/2 470968/729 2:0=121/384;3:0=-187/384;4:0=13/64;5:0=-1/32
Z4 6 100 e112|e2|34|e55|566|6|e| 3/2 35080/81 2:0=1/6;3:0=-1/16;4:0=-13/48;5:0=11/48;6:0=-1/16
Z4 6 101 e112|e2|34|e55|666|e6|| 1/2 470968/729 2:0=-37/384;3:0=7/384;4:0=25/192;5:0=-5/96
Z4 6 102 e112|e2|34|e55|e66|66|| 3/8 7629520/2187 2:0=-1/8,1=1/4;3:1=-1/4;5:0=1/4;6:0=-1/8
Z4 6 103 e112|e2|34|e56|556|6|e| 3 786952/2187 2:0=-5/8,1=1/2;3:0=49/48,1=-1/2;4:0=-25/48;5:0=7/48;6:0=-1/48
Z4 6 104 e112|e2|34|e56|e56|66|| 3/4 35080/81 2:0=1/4,1=-1/2;3:0=-1/24,1=1/2;4:0=-3/8;5:0=5/24;6:0=-1/24
Z4 6 105 e112|e3|334|5|e56|66|e| 3 71512/243 1:0=29/90;2:0=37/120;3:0=-31/144;4:0=-41/240;5:0=131/720;6:0=-7/144
Z4 6 106 e112|e3|334|5|e66|e66|| 3/4 2165584/2187 1:0=-1/4,1=13/30,2=-1/20,3=7/60;2:0=-23/90,1=13/60,2=1/40;3:0=-17/180,1=-7/30;4:0=41/360;5:0=7/36;6:0=-7/72
Z4 6 107 e112|e3|344|45|6|e66|e| 3/2 71512/243 1:0=4/15,1=7/30,2=1/20,3=1/10;2:0=3/10,1=1/30,2=-1/20;3:0=-5/24,1=-1/30;4:0=-9/40;5:0=7/40;6:0=-1/24
Z4 6 108 e112|e3|344|55|e6|66|e| 3/2 1576304/729 1:0=-1/12,1=-4/15,2=-1/10,3=3/20;2:0=-2/15,1=11/60,2=7/40;3:0=-1/12,1=-2/15;4:0=-1/120;5:0=7/60;6:0=-1/24
Z4 6 109 e112|e3|344|56|56|e6|e| 3 179072/729 1:1=-11/10,2=3/10,3=-7/10,4=3/4,5=-13/20;2:1=-11/20,2=9/40,3=7/20;3:1=9/10,2=-3/10;4:1=-1/5
Z4 6 110 e112|e3|344|56|e5|66|e| 3 626744/2187 1:0=4/15,1=-17/30,2=-3/20,3=-1/10;2:0=13/30,1=-1/10,2=1/20;3:0=-17/240,1=1/30;4:0=-43/240;5:0=5/48;6:0=-1/48
Z4 6 111 e112|e3|345|45|e6|66|e| 3 179072/729 1:1=-11/10,2=3/10,3=-7/10,4=-1/2,5=-3/20;2:1=-11/20,2=9/40,3=-3/20;3:1=9/10,2=-3/10;4:1=-1/5
Z4 6 112 e112|e3|345|46|56|e6|e| 6 89668/729 1:3=-11/3,4=5/6,5=-1/15,6=-359/120,7=1/10;2:3=-13/6,4=-5/12,5=1/30;3:3=7/3
Z4 6 113 e112|e3|345|46|e5|66|e| 6 393872/2187 1:1=-11/10,2=3/10,3=-7/10,4=-1/12,5=-11/60;2:1=-11/20,2=9/40,3=1/60;3:1=9/10,2=-3/10;4:1=-1/5
Z4 6 114 e112|e3|444|556|6|e6|e| 1 109208/243 1:0=81/2560,1=7/60,2=-1/20;2:0=-37/1280,1=-1/30;3:0=-27/640;4:0=77/960;5:0=-7/240
Z4 6 115 e112|e3|445|446||e66|e| 3/8 2165584/2187 1:0=-3/10,1=1/5,2=-3/10,3=7/10;2:0=-1/2,1=3/10,2=3/20;3:1=-2/5;4:0=7/60;5:0=1/6;6:0=-1/12
Z4 6 116 e112|e3|445|456|6|e6|e| 6 393872/2187 1:1=-11/10,2=3/10,3=-7/10,4=7/6,5=-17/60;2:1=-11/20,2=9/40,3=31/60;3:1=9/10,2=-3/10;4:1=-1/5
Z4 6 117 e112|e3|445|456|e|66|e| 3 483400/2187 1:0=4/15;2:0=13/30;3:0=-17/240;4:0=-43/240;5:0=5/48;6:0=-1/48
Z4 6 118 e112|e3|445|466|5|e6|e| 3 626744/2187 1:0=4/15,1=1/6,2=3/20,3=-7/30;2:0=13/30,1=1/10,2=-1/20;3:0=-17/240,1=-1/30;4:0=-43/240;5:0=5/48;6:0=-1/48
Z4 6 119 e112|e3|445|466|e|e66|| 3/2 716240/729 1:0=-1/12,1=1/5,3=7/20;2:0=-2/15,1=1/4,2=3/40;3:0=-1/12,1=-1/5;4:0=-1/120;5:0=7/60;6:0=-1/24
Z4 6 120 e112|e3|445|566|e5|6|e| 3/2 71512/243 1:0=-1/3,1=-1/30,2=1/4,3=1/10;2:0=-1/30,1=1/6,2=-1/20;3:0=1/24,1=-1/30;4:0=-23/120;5:0=19/120;6:0=-1/24
Z4 6 121 e112|e3|445|566|e6|e6|| 3 483400/2187 1:0=4/15,1=-4/15,3=1/5;2:0=13/30,2=-1/10;3:0=-17/240,1=-1/15;4:0=-43/240;5:0=5/48;6:0=-1/48
Z4 6 122 e112|e3|456|456|e5|6|e| 3 188900/2187 1:3=-11/3,4=5/6,5=-7/15,6=-127/60,7=7/10;2:3=-13/6,4=-5/12,5=7/30;3:3=7/3
Z4 6 123 e112|e3|e34|45|56|66|e| 6 483400/2187 1:0=-227/90;2:0=-101/180;3:0=211/240;4:0=-77/240;5:0=47/720;6:0=-1/144
Z4 6 124 e112|e3|e34|45|66|e66|| 3 716240/729 1:0=-17/30,1=-19/30,2=-1/10,3=-7/60;2:0=77/180,1=-19/60,2=-1/40;3:0=-7/90,1=7/30;4:0=-49/360;5:0=7/90;6:0=-1/72
Z4 6 125 e112|e3|e34|45|e6|666|| 2 109208/243 1:0=7369/7680;2:0=3767/11520;3:0=-1163/2880;4:0=169/1440;5:0=-19/1440
Z4 6 126 e112|e3|e34|55|566|6|e| 3 786952/2187 1:0=4/15,1=-17/30,2=-3/20,3=-1/10;2:0=13/30,1=-1/10,2=1/20;3:0=-17/240,1=1/30;4:0=-43/240;5:0=5/48;6:0=-1/48
Z4 6 127 e112|e3|e34|55|666|e6|| 1 109208/243 1:0=-249/2560,1=3/20,2=1/20;2:0=-811/3840,1=1/30;3:0=1/160;4:0=1/12;5:0=-11/480
Z4 6 128 e112|e3|e34|55|e66|66|| 3/2 2537552/729 1:0=-1/12,1=-4/15,2=-1/10,3=3/20;2:0=-2/15,1=11/60,2=7/40;3:0=-1/12,1=-2/15;4:0=-1/120;5:0=7/60;6:0=-1/24
Z4 6 129 e112|e3|e34|56|556|6|e| 6 483400/2187 1:0=-227/90,1=4/5,2=1/10,3=17/30;2:0=-101/180,1=17/30,2=1/20;3:0=211/240,1=-7/15;4:0=-77/240;5:0=47/720;6:0=-1/144
Z4 6 130 e112|e3|e34|56|e56|66|| 3 786952/2187 1:0=79/45,1=-8/5,2=-3/10,3=-1;2:0=19/30,1=-7/10;3:0=-41/360,1=1/2;4:0=-79/360;5:0=11/120;6:0=-1/72
Z4 6 131 e112|e3|e34|e5|566|66|| 3/2 2344640/2187 1:0=5509/5760,1=1/10,2=1/40;2:0=283/2880,1=1/60;3:0=-127/480;4:0=9/80;5:0=-7/360
Z4 6 132 e112|e3|e44|455|6|66|e| 3/2 2308928/2187 1:0=11/30,1=-1/5,2=3/10;2:0=-7/45,1=1/5;3:0=-19/90;4:0=1/45;5:0=13/90;6:0=-1/18
Z4 6 133 e112|e3|e44|456|5|66|e| 3 2005376/2187 1:0=221/180,1=-11/10,2=1/4,3=-7/60;2:0=119/360,1=1/6,2=-1/40;3:0=3/20,1=-1/60;4:0=-13/40;5:0=13/90;6:0=-1/36
Z4 6 134 e112|e3|e44|555|66|6|e| 1/2 1689392/729 1:0=661/3840,1=1/10,2=-17/80;2:0=191/1920,1=-17/120;3:0=73/960;4:0=11/160;5:0=-7/120
Z4 6 135 e112|e3|e44|556|56|6|e| 3 2005376/2187 1:0=221/180,1=-9/10,2=7/20,3=-5/4;2:0=119/360,1=7/30,2=-1/8;3:0=3/20,1=-1/12;4:0=-13/40;5:0=13/90;6:0=-1/36
Z4 6 136 e112|e3|e44|556|66|e6|| 3/2 1677488/729 1:0=-23/60,1=-1/15,2=3/5,3=-3/20;2:0=-19/120,1=2/5,2=-7/40;3:0=-1/12,1=-7/60;4:0=-7/120;5:0=1/5;6:0=-1/12
Z4 6 137 e112|e3|e44|556|e6|66|| 3/4 2344640/2187 1:0=-1393/2880,1=3/10,2=-3/20;2:0=-91/1440,1=-1/10;3:0=1/48;4:0=11/120;5:0=-2/45
Z4 6 138 e112|e3|e44|e45|6|666|| 1 1689392/729 1:0=-553/1280,1=5/12,2=-1/16;2:0=-199/1152,1=-1/24;3:0=-317/2880;4:0=223/1440;5:0=-13/360
Z4 6 139 e112|e3|e44|e55|66|66|| 3/8 56796512/2187 1:0=1/6,1=1/3,2=1/2,3=-1;2:0=1/6,1=1/3,2=-1/2;3:0=1/6,1=-1/3;4:0=1/6;5:0=1/6;6:0=-1/6
Z4 6 140 e112|e3|e44|e56|56|66|| 3/2 1677488/729 1:0=-163/90,1=-1/15,2=3/5,3=53/30;2:0=-19/60,1=2/5,2=-1/20;3:0=-1/45,1=-1/30;4:0=-7/36;5:0=1/5;6:0=-1/18
Z4 6 141 e112|e3|e45|445|6|66|e| 3 483400/2187 1:0=-17/30,1=1/15,2=1/5,3=31/30;2:0=77/180,1=2/15,2=-1/10;3:0=-7/90,1=-1/15;4:0=-49/360;5:0=7/90;6:0=-1/72
Z4 6 142 e112|e3|e45|446|5|66|e| 3 615056/729 1:0=-17/30,1=19/30,2=2/5,3=-7/12;2:0=77/180,1=1/60,2=-1/8;3:0=-7/90,1=1/6;4:0=-49/360;5:0=7/90;6:0=-1/72
Z4 6 143 e112|e3|e45|446|6|e66|| 3 786952/2187 1:0=4/15,1=1/6,2=3/20,3=-7/30;2:0=13/30,1=1/10,2=-1/20;3:0=-17/240,1=-1/30;4:0=-43/240;5:0=5/48;6:0=-1/48
Z4 6 144 e112|e3|e45|446|e|666|| 1 109208/243 1:0=-249/2560;2:0=-811/3840;3:0=1/160;4:0=1/12;5:0=-11/480
Z4 6 145 e112|e3|e45|456|56|6|e| 6 313768/2187 1:1=-5/3,2=-3/4,3=23/30,4=1,5=-27/20;2:1=-7/12,2=-17/40,3=23/60;3:1=17/15,2=7/20;4:1=-13/30
Z4 6 146 e112|e3|e45|456|e6|66|| 6 483400/2187 1:0=-227/90,1=-1/5,2=1/5,3=83/30;2:0=-101/180,1=19/30,2=-1/20;3:0=211/240,1=-8/15;4:0=-77/240;5:0=47/720;6:0=-1/144
Z4 6 147 e112|e3|e45|466|55|6|e| 3 71512/243 1:0=19/30,1=-19/30,2=1/20,3=7/30;2:0=-13/180,1=1/30,2=1/20;3:0=-143/720,1=1/30;4:0=-59/720;5:0=19/144;6:0=-5/144
Z4 6 148 e112|e3|e45|466|56|e6|| 6 483400/2187 1:0=-227/90,1=9/5,2=7/10,3=-32/15;2:0=-101/180,1=7/15,2=-1/10;3:0=211/240,1=-1/15;4:0=-77/240;5:0=47/720;6:0=-1/144
Z4 6 149 e112|e3|e45|466|e5|66|| 3 716240/729 1:0=-17/30,1=-1/2,2=3/10,3=19/20;2:0=77/180,1=-1/20,2=-9/40;3:0=-7/90,1=1/10;4:0=-49/360;5:0=7/90;6:0=-1/72
Z4 6 150 e112|e3|e45|666|e55|6|| 1 109208/243 1:0=81/2560,1=7/60,2=-1/20;2:0=-37/1280,1=-1/30;3:0=-27/640;4:0=77/960;5:0=-7/240
Z4 6 151 e112|e3|e45|e45|66|66|| 3/4 2308928/2187 1:0=241/60,1=-53/30,2=-1/5,3=-38/15;2:0=67/180,1=-19/30,2=1/10;3:0=-121/180,1=17/30;4:0=1/36;5:0=19/180;6:0=-1/36
Z4 6 152 e112|e3|e45|e46|56|66|| 3 2005376/2187 1:0=239/90,1=-8/5,2=-1/10,3=-23/15;2:0=-77/360,1=11/60,2=1/10;3:0=19/30,1=-11/60;4:0=-2/5;5:0=19/180;6:0=-1/72
Z4 6 153 e123|456|456|456|e|e|e| 1/6 7280/243 1:8=2784/5,9=-432,10=-1152/5
Z4 6 154 e123|e23|44|56|56|e6|e| 3/2 514648/2187 1:5=6,7=-18/5;2:5=-6/5
Z4 6 155 e123|e23|45|46|56|e6|e| 6 66604/729 1:9=20
Z4 6 156 e123|e23|e4|45|e6|666|| 2 247520/729 1:1=-45/16,2=3/4,3=-7/24;2:1=1/2,2=-1/16;3:1=-1/24
Z4 6 157 e123|e23|e4|56|556|6|e| 6 313768/2187 1:1=34/5,2=-43/20,3=7/5,4=-1/4,5=-81/20;2:1=-43/30,2=3/10,3=-7/60;3:1=1/5,2=-1/40;4:1=-1/60
Z4 6 158 e123|e23|e4|56|e56|66|| 3 697424/2187 1:1=-6/5,2=-13/10,3=28/15,4=-1/2,5=47/10;2:1=-13/15,2=2/5,3=-7/30;3:1=4/15,2=-1/20;4:1=-1/30
Z4 6 159 e123|e23|e4|e5|566|66|| 3/2 247520/729 1:1=-47/20,2=4/5,3=-7/15;2:1=8/15,2=-1/10;3:1=-1/15
Z4 6 160 e123|e24|34|e5|e6|666|| 2 135796/729 1:3=-25/6,4=25/24,5=-1/12;2:3=5/12
Z4 6 161 e123|e24|35|46|56|e6|e| 12 120638/2187 1:11=1063/54,12=4/3
Z4 6 162 e123|e24|35|56|e56|6|e| 12 2042/27 1:11=28
Z4 6 163 e123|e24|35|66|e56|e6|| 12 123148/729 1:6=1029/80,8=-6189/800,9=-9/2,10=27/50;2:6=-147/80
Z4 6 164 e123|e24|35|e4|e6|666|| 2 135796/729 1:3=-25/6,4=25/24,5=5/12;2:3=5/12
Z4 6 165 e123|e24|35|e6|566|e6|| 6 188900/2187 1:3=31/3,4=-25/6,5=-5/3,6=-3/2,7=1/2;2:3=-5/3,4=5/12,5=1/6;3:3=1/6
Z4 6 166 e123|e24|35|e6|e56|66|| 12 89668/729 1:3=31/3,4=-25/6,5=1/3,6=-761/120,7=-1/10;2:3=-5/3,4=5/12,5=-1/30;3:3=1/6
Z4 6 167 e123|e24|55|e46|e6|66|| 3/2 2126152/2187 1:3=7/3,4=-25/6,5=-11/3,6=317/60,7=11/5;2:3=-5/3,4=5/6,5=11/15;3:3=1/3
Z4 6 168 e123|e24|56|445|6|e6|e| 3 179476/2187 1:5=12,6=-63/4,7=-18/5;2:5=-6/5
Z4 6 169 e123|e24|56|456|56|e|e| 6 74944/2187 1:8=-174/5,9=42,10=72/5
Z4 6 170 e123|e24|56|e45|56|6|e| 24 120638/2187 1:11=1063/54,12=4/3
Z4 6 171 e123|e24|56|e45|66|e6|| 12 289340/2187 1:6=1029/80,8=-6189/800,9=-15/2,10=27/50;2:6=-147/80
Z4 6 172 e123|e24|56|e45|e6|66|| 6 89668/729 1:3=31/3,4=-25/6,5=-11/3,6=-81/40,7=11/10;2:3=-5/3,4=5/12,5=11/30;3:3=1/6
Z4 6 173 e123|e24|56|e56|556||e| 12 177616/2187 1:6=1029/80,8=-6189/800,9=-9,10=27/50;2:6=-147/80
Z4 6 174 e123|e24|56|e56|e56|6|| 6 66604/729 1:9=20
Z4 6 175 e123|e24|e5|456|56|6|e| 4 33124/729 1:5=12,6=-63/4;2:5=-2
Z4 6 176 e123|e24|e5|e45|66|66|| 3 697424/2187 1:1=23/30,2=-21/20,3=-161/30,4=2,5=41/10;2:1=-7/10,2=7/20,3=23/30;3:1=7/30,2=-1/20;4:1=-1/30
Z4 6 177 e123|e24|e5|e46|56|66|| 12 313768/2187 1:1=34/5,2=-43/20,3=-23/5,4=1,5=-19/20;2:1=-43/30,2=3/10,3=23/60;3:1=1/5,2=-1/40;4:1=-1/60
Z4 6 178 e123|e45|e45|456|6|6|e| 6 74944/2187 1:8=-174/5,9=42,10=72/5
Z4 6 179 e123|e45|e45|466|6|e6|| 3 188900/2187 1:3=31/3,4=-25/6,5=-17/3,6=17/12,7=17/10;2:3=-5/3,4=5/12,5=17/30;3:3=1/6
Z4 6 180 e123|e45|e45|466|e|66|| 3/4 684280/2187 1:3=7/3,4=-25/6,5=-17/3,6=15/2,7=17/5;2:3=-5/3,4=5/6,5=17/15;3:3=1/3
Z4 6 181 e123|e45|e45|e46|6|66|| 6 291200/2187 1:5=66/5,6=-189/10,7=-18/5;2:5=-6/5
Z4 6 182 e123|e45|e46|456|5|6|e| 12 120638/2187 1:11=1063/54,12=4/3
Z4 6 183 e123|e45|e46|e56|56|6|| 4 66604/729 1:9=20
Z4 6 184 ee11|22|33|44|55|66|ee| 3/64 547118272/729 6:0=-1
Z4 6 185 ee11|22|33|44|56|e66|e| 3/16 144826592/2187 5:0=1/2;6:0=-1/2
Z4 6 186 ee11|22|33|45|556|6|ee| 3/16 144826592/2187 4:0=-1/3;5:0=2/3;6:0=-1/3
Z4 6 187 ee11|22|33|45|e56|66|e| 3/4 56796512/2187 4:0=-2/3;5:0=1/2;6:0=-1/6
Z4 6 188 ee11|22|33|45|e66|e66|| 3/16 18937792/729 4:0=1/3;5:0=1/3;6:0=-1/3
Z4 6 189 ee11|22|33|45|ee6|666|| 1/8 16092064/243 4:0=3/8;5:0=-1/6
Z4 6 190 ee11|22|34|445|5|66|ee| 3/16 144826592/2187 4:0=-1/3;5:0=2/3;6:0=-1/3
Z4 6 191 ee11|22|34|445|6|e66|e| 3/8 12789904/2187 3:0=-1/4;4:0=1/24;5:0=5/12;6:0=-5/24
Z4 6 192 ee11|22|34|455|56|6|ee| 3/4 56796512/2187 3:0=11/12,1=-1/2;4:0=-13/12;5:0=5/12;6:0=-1/12
Z4 6 193 ee11|22|34|455|66|e6|e| 3/8 51619264/2187 3:0=-5/12,1=1/2;4:0=-1/12;5:0=1/4;6:0=-1/12
Z4 6 194 ee11|22|34|456|56|e6|e| 3/4 7603232/2187 3:1=3/2,2=3/4;4:1=-3/2
Z4 6 195 ee11|22|34|555|566||ee| 1/8 16092064/243 4:0=3/8;5:0=-1/6
Z4 6 196 ee11|22|34|556|556||ee| 3/16 18937792/729 3:0=-1,1=1;4:0=1/3;5:0=1/3;6:0=-1/6
Z4 6 197 ee11|22|34|556|566|e|e| 3/8 2537552/729 3:0=-5/12;4:0=-1/12;5:0=1/4;6:0=-1/12
Z4 6 198 ee11|22|34|e45|56|66|e| 3/2 2537552/729 3:0=5/4;4:0=-19/24;5:0=1/4;6:0=-1/24
Z4 6 199 ee11|22|34|e45|66|e66|| 3/4 51636128/2187 3:0=-5/12,1=1/2;4:0=-1/12;5:0=1/4;6:0=-1/12
Z4 6 200 ee11|22|34|e45|e6|666|| 1/4 4269584/729 3:0=-121/192;4:0=11/32;5:0=-1/16
Z4 6 201 ee11|22|34|e55|566|6|e| 3/4 7629520/2187 3:0=-1/3;4:0=-5/24;5:0=1/3;6:0=-1/8
Z4 6 202 ee11|22|34|e55|666|e6|| 1/4 4269584/729 3:0=37/192;4:0=5/32;5:0=-5/48
Z4 6 203 ee11|22|34|e55|e66|66|| 3/16 51939680/2187 3:0=1/4,1=-1/2;4:0=1/4;5:0=1/4;6:0=-1/4
Z4 6 204 ee11|22|34|e56|556|6|e| 3/2 2537552/729 3:0=5/4,1=-1;4:0=-19/24;5:0=1/4;6:0=-1/24
Z4 6 205 ee11|22|34|e56|e56|66|| 3/8 7629520/2187 3:0=-1/2,1=1;4:0=-5/12;5:0=1/3;6:0=-1/12
Z4 6 206 ee11|22|34|ee5|566|66|| 3/8 56815360/2187 3:0=-7/24;4:0=1/4;5:0=-1/12
Z4 6 207 ee11|23|334|4|56|e66|e| 3/8 12789904/2187 3:0=1/6;4:0=-1/2;5:0=1/2;6:0=-1/6
Z4 6 208 ee11|23|334|5|556|6|ee| 3/8 12789904/2187 2:0=1/15;3:0=-4/15;4:0=-1/5;5:0=2/5;6:0=-2/15
Z4 6 209 ee11|23|334|5|e56|66|e| 3/2 1677488/729 2:0=8/15;3:0=-7/60;4:0=-43/120;5:0=17/60;6:0=-3/40
Z4 6 210 ee11|23|334|5|e66|e66|| 3/8 5192672/2187 2:0=-1/6,1=3/10,2=3/20;3:0=1/30,1=-2/5;4:0=1/60;5:0=3/10;6:0=-3/20
Z4 6 211 ee11|23|334|5|ee6|666|| 1/4 4269584/729 2:0=-157/640;3:0=11/240;4:0=7/40;5:0=-1/15
Z4 6 212 ee11|23|344|45|5|66|ee| 3/8 56796512/2187 3:0=11/12,1=-1/2;4:0=-13/12;5:0=5/12;6:0=-1/12
Z4 6 213 ee11|23|344|45|6|e66|e| 3/2 1677488/729 2:0=11/30,1=1/10,2=-3/20;3:0=1/15,1=-1/10;4:0=-61/120;5:0=4/15;6:0=-7/120
Z4 6 214 ee11|23|344|55|56|6|ee| 3/8 51619264/2187 2:0=8/15,2=-3/5;3:0=-3/10,1=3/5;4:0=-7/30;5:0=1/6;6:0=-1/30
Z4 6 215 ee11|23|344|55|e6|66|e| 3/4 51332576/2187 2:0=-3/10,1=-1/5,2=3/5;3:0=-1/20,1=-1/10;4:0=-1/20;5:0=3/20;6:0=-1/20
Z4 6 216 ee11|23|344|56|55|6|ee| 3/4 51636128/2187 2:0=8/15,2=-3/5;3:0=-3/10,1=3/5;4:0=-7/30;5:0=1/6;6:0=-1/30
Z4 6 217 ee11|23|344|56|56|e6|e| 3/2 4719488/2187 2:1=-8/5,3=7/5;3:1=3/2,2=-9/20;4:1=-3/10
Z4 6 218 ee11|23|344|56|e5|66|e| 3/2 1576304/729 2:0=2/3,1=-7/10,2=3/20;3:0=1/30,1=1/10;4:0=-11/40;5:0=2/15;6:0=-1/40
Z4 6 219 ee11|23|345|45|56|6|ee| 3/4 7603232/2187 2:1=-7/5,2=-9/10,3=8/5;3:1=12/5,2=6/5;4:1=-6/5
Z4 6 220 ee11|23|345|45|e6|66|e| 3/2 4719488/2187 2:1=-8/5,3=-8/5;3:1=3/2,2=-9/20;4:1=-3/10
Z4 6 221 ee11|23|345|46|55|6|ee| 3/2 2537552/729 2:0=-73/30,1=3/2,2=3/20;3:0=9/4,1=-9/10;4:0=-3/4;5:0=3/20;6:0=-1/60
Z4 6 222 ee11|23|345|46|56|e6|e| 3 2126152/2187 2:3=-3,4=-5/2,5=1/5;3:3=4
Z4 6 223 ee11|23|345|46|e5|66|e| 3 2139296/2187 2:1=-8/5,3=-3/5;3:1=3/2,2=-9/20;4:1=-3/10
Z4 6 224 ee11|23|345|46|ee|666|| 1/4 4269584/729 2:0=215/192;3:0=-25/24;4:0=7/24;5:0=-1/30
Z4 6 225 ee11|23|444|456||e66|e| 1/4 4269584/729 3:0=-3/16;4:0=13/48;5:0=-1/12
Z4 6 226 ee11|23|444|555|6|6|ee| 1/24 476272/81 2:0=5/192;3:0=3/40;4:0=-1/30
Z4 6 227 ee11|23|444|556|5|6|ee| 1/4 4269584/729 2:0=-157/640;3:0=11/240;4:0=7/40;5:0=-1/15
Z4 6 228 ee11|23|444|556|6|e6|e| 1/2 1689392/729 2:0=11/384;3:0=-33/320;4:0=11/96;5:0=-3/80
Z4 6 229 ee11|23|445|445||66|ee| 3/32 18937792/729 3:0=-1,1=1;4:0=1/3;5:0=1/3;6:0=-1/6
Z4 6 230 ee11|23|445|446||e66|e| 3/8 5192672/2187 2:0=-11/15,1=-1/10,2=9/20;3:0=-1/5,1=-1/5;4:0=11/60;5:0=7/30;6:0=-7/60
Z4 6 231 ee11|23|445|455|6|6|ee| 3/8 2537552/729 2:0=8/15,1=-1/5,2=-3/10;3:0=-3/10,1=-1/5;4:0=-7/30;5:0=1/6;6:0=-1/30
Z4 6 232 ee11|23|445|456|5|6|ee| 3/2 2537552/729 2:0=-73/30,1=3/2,2=3/20;3:0=9/4,1=-9/10;4:0=-3/4;5:0=3/20;6:0=-1/60
Z4 6 233 ee11|23|445|456|6|e6|e| 3 2139296/2187 2:1=-8/5,3=12/5;3:1=3/2,2=-9/20;4:1=-3/10
Z4 6 234 ee11|23|445|456|e|66|e| 3/2 716240/729 2:0=2/3;3:0=1/30;4:0=-11/40;5:0=2/15;6:0=-1/40
Z4 6 235 ee11|23|445|466|5|e6|e| 3/2 1576304/729 2:0=2/3,1=3/10,2=-3/20;3:0=1/30,1=-1/10;4:0=-11/40;5:0=2/15;6:0=-1/40
Z4 6 236 ee11|23|445|466|6|ee6|| 3/4 7629520/2187 2:0=7/5,1=-11/10,2=3/20;3:0=-29/60,1=1/10;4:0=-17/60;5:0=13/60;6:0=-1/20
Z4 6 237 ee11|23|445|466|e|e66|| 3/4 4889120/2187 2:0=-3/10,1=2/5,2=3/10;3:0=-1/20,1=-3/10;4:0=-1/20;5:0=3/20;6:0=-1/20
Z4 6 238 ee11|23|445|566|66|ee|| 3/16 51939680/2187 2:0=-7/10,1=-3/5,2=6/5;3:0=-1/5,1=-1/5;4:0=1/5;5:0=1/5;6:0=-1/10
Z4 6 239 ee11|23|445|566|e5|6|e| 3/4 2165584/2187 2:0=-4/15;3:0=2/15;4:0=-17/60;5:0=1/5;6:0=-1/20
Z4 6 240 ee11|23|445|566|e6|e6|| 3/2 716240/729 2:0=2/3,1=-1/5,2=-3/10;3:0=1/30,1=-1/5;4:0=-11/40;5:0=2/15;6:0=-1/40
Z4 6 241 ee11|23|445|566|ee|66|| 3/16 56815360/2187 3:0=-7/24;4:0=1/4;5:0=-1/12
Z4 6 242 ee11|23|456|456|e5|6|e| 3/2 684280/2187 2:3=-3,4=-5/2,5=7/5;3:3=4
Z4 6 243 ee11|23|456|456|ee|66|| 3/8 7629520/2187 2:0=101/30,1=-14/5,2=-3/10;3:0=-13/15,1=9/5;4:0=-2/5;5:0=1/5;6:0=-1/30
Z4 6 244 ee11|23|e34|45|56|66|e| 3 716240/729 2:0=-14/5;3:0=19/12;4:0=-11/24;5:0=1/12;6:0=-1/120
Z4 6 245 ee11|23|e34|45|66|e66|| 3/2 4889120/2187 2:0=1/5,1=-9/10,2=-3/20;3:0=1/15,1=2/5;4:0=-13/60;5:0=1/10;6:0=-1/60
Z4 6 246 ee11|23|e34|45|e6|666|| 1 1689392/729 2:0=2387/1920;3:0=-41/60;4:0=13/80;5:0=-1/60
Z4 6 247 ee11|23|e34|55|566|6|e| 3/2 4745776/2187 2:0=2/3,1=-7/10,2=3/20;3:0=1/30,1=1/10;4:0=-11/40;5:0=2/15;6:0=-1/40
Z4 6 248 ee11|23|e34|55|666|e6|| 1/2 1689392/729 2:0=-103/320,1=1/5;3:0=-37/960;4:0=19/160;5:0=-7/240
Z4 6 249 ee11|23|e34|55|e66|66|| 3/4 51636128/2187 2:0=-3/10,1=-1/5,2=3/5;3:0=-1/20,1=-1/10;4:0=-1/20;5:0=3/20;6:0=-1/20
Z4 6 250 ee11|23|e34|56|556|6|e| 3 716240/729 2:0=-14/5,1=7/5,2=3/10;3:0=19/12,1=-4/5;4:0=-11/24;5:0=1/12;6:0=-1/120
Z4 6 251 ee11|23|e34|56|e56|66|| 3/2 4745776/2187 2:0=9/5,1=-23/10,2=-3/20;3:0=-7/60,1=9/10;4:0=-19/60;5:0=7/60;6:0=-1/60
Z4 6 252 ee11|23|e34|e5|566|66|| 3/4 5211520/2187 2:0=841/960,1=1/10;3:0=-49/96;4:0=13/80;5:0=-1/40
Z4 6 253 ee11|23|e44|455|6|66|e| 3/4 1635328/729 2:1=1/10,2=3/20;3:0=-19/60,1=1/10;5:0=11/60;6:0=-1/15
Z4 6 254 ee11|23|e44|456|5|66|e| 3/2 2308928/2187 2:0=14/15;3:0=19/60;4:0=-7/15;5:0=11/60;6:0=-1/30
Z4 6 255 ee11|23|e44|555|66|6|e| 1/4 610912/243 2:0=151/960,1=-1/5;3:0=53/480;4:0=23/240;5:0=-3/40
Z4 6 256 ee11|23|e44|556|56|6|e| 3/2 2308928/2187 2:0=14/15,1=1/5,2=-3/10;3:0=19/60,1=-1/5;4:0=-7/15;5:0=11/60;6:0=-1/30
Z4 6 257 ee11|23|e44|556|66|e6|| 3/4 5192672/2187 2:0=-3/10,1=1/2,2=-3/20;3:0=-3/20,1=-1/10;4:0=-1/10;5:0=1/4;6:0=-1/10
Z4 6 258 ee11|23|e44|556|e6|66|| 3/4 5211520/2187 2:0=-293/960,1=-1/10;3:0=-1/160;4:0=11/80;5:0=-7/120
Z4 6 259 ee11|23|e44|e45|6|666|| 1/2 610912/243 2:0=-151/384;3:0=-197/960;4:0=103/480;5:0=-11/240
Z4 6 260 ee11|23|e44|e55|66|66|| 3/16 18937792/729 2:0=1/5,1=2/5,2=-3/5;3:0=1/5,1=-2/5;4:0=1/5;5:0=1/5;6:0=-1/5
Z4 6 261 ee11|23|e44|e56|56|66|| 3/4 5192672/2187 2:0=-29/30,1=1/2,2=3/20;3:0=-1/12,1=1/10;4:0=-4/15;5:0=1/4;6:0=-1/15
Z4 6 262 ee11|23|e45|445|6|66|e| 3/2 716240/729 2:0=1/5,1=3/5,2=-3/10;3:0=1/15,1=-1/5;4:0=-13/60;5:0=1/10;6:0=-1/60
Z4 6 263 ee11|23|e45|446|5|66|e| 3/2 2292064/2187 2:0=1/5,1=9/10,2=-9/20;3:0=1/15,1=1/5;4:0=-13/60;5:0=1/10;6:0=-1/60
Z4 6 264 ee11|23|e45|446|6|e66|| 3/2 4745776/2187 2:0=2/3,1=3/10,2=-3/20;3:0=1/30,1=-1/10;4:0=-11/40;5:0=2/15;6:0=-1/40
Z4 6 265 ee11|23|e45|446|e|666|| 1/2 1689392/729 2:0=-103/320;3:0=-37/960;4:0=19/160;5:0=-7/240
Z4 6 266 ee11|23|e45|456|56|6|e| 3 697424/2187 2:1=-5/2,2=-21/20,3=23/10;3:1=9/5,2=3/5;4:1=-3/5
Z4 6 267 ee11|23|e45|456|e6|66|| 3 716240/729 2:0=-14/5,1=8/5;3:0=19/12,1=-1;4:0=-11/24;5:0=1/12;6:0=-1/120
Z4 6 268 ee11|23|e45|466|55|6|e| 3/2 2165584/2187 2:0=1/3,1=-4/5,2=3/10;3:0=-1/3,1=1/5;4:0=-1/8;5:0=1/6;6:0=-1/24
Z4 6 269 ee11|23|e45|466|56|e6|| 3 716240/729 2:0=-14/5,1=13/5,2=-3/10;3:0=19/12,1=-1/5;4:0=-11/24;5:0=1/12;6:0=-1/120
Z4 6 270 ee11|23|e45|466|e5|66|| 3/2 4889120/2187 2:0=1/5,1=3/10,2=-3/4;3:0=1/15;4:0=-13/60;5:0=1/10;6:0=-1/60
Z4 6 271 ee11|23|e45|666|e55|6|| 1/2 1689392/729 2:0=11/384;3:0=-33/320;4:0=11/96;5:0=-3/80
Z4 6 272 ee11|23|e45|e45|66|66|| 3/8 1635328/729 2:0=17/6,1=-14/5,2=3/10;3:0=-6/5,1=6/5;4:0=1/30;5:0=2/15;6:0=-1/30
Z4 6 273 ee11|23|e45|e46|56|66|| 3/2 2308928/2187 2:0=13/30,1=-9/10,2=9/20;3:0=29/30,1=-1/5;4:0=-11/20;5:0=2/15;6:0=-1/60
Z4 6 274 ee11|23|ee4|445|6|666|| 1/4 476272/81 2:0=-857/1920;3:0=13/80;4:0=-1/60
Z4 6 275 ee11|23|ee4|455|66|66|| 3/8 5771296/243 2:0=-81/320,1=3/20;3:0=-1/20;4:0=3/20;5:0=-1/20
Z4 6 276 ee11|23|ee4|456|56|66|| 3/4 2549456/729 2:0=193/960,1=2/5;3:0=-19/60;4:0=7/60;5:0=-1/60
Z4 6 277 ee11|23|ee4|555|666|6|| 1/12 476272/81 2:0=5/192;3:0=3/40;4:0=-1/30
Z4 6 278 ee11|23|ee4|556|566|6|| 3/4 2549456/729 2:0=25/24,1=-2/5;3:0=-8/15;4:0=1/6;5:0=-1/30
Z4 6 279 ee12|223|3|44|56|e66|e| 3/8 12789904/2187 3:0=1/6;4:0=-1/2;5:0=1/2;6:0=-1/6
Z4 6 280 ee12|223|3|45|556|6|ee| 3/16 12789904/2187 2:0=-1/9;3:0=4/9;4:0=-2/3;5:0=4/9;6:0=-1/9
Z4 6 281 ee12|223|3|45|e56|66|e| 3/2 1677488/729 2:0=-2/9;3:0=11/18;4:0=-11/18;5:0=5/18;6:0=-1/18
Z4 6 282 ee12|223|3|45|e66|e66|| 3/8 5192672/2187 2:0=1/9;3:0=-1/9;4:0=-2/9;5:0=1/3;6:0=-1/9
Z4 6 283 ee12|223|3|45|ee6|666|| 1/4 4269584/729 2:0=1/8;3:0=-11/36;4:0=17/72;5:0=-1/18
Z4 6 284 ee12|223|4|445|6|e66|e| 3/4 1233848/2187 1:0=11/45;2:0=-11/360;3:0=-247/720;4:0=-29/720;5:0=61/240;6:0=-61/720
Z4 6 285 ee12|223|4|455|56|6|ee| 3/2 1677488/729 1:0=-83/180,1=2/15,2=1/10,3=7/60;2:0=179/360,1=1/6,2=-1/8;3:0=31/90,1=-1/12;4:0=-91/180;5:0=37/180;6:0=-13/360
Z4 6 286 ee12|223|4|455|66|e6|e| 3/4 4585568/2187 1:0=-2/9,1=-1/3,2=-3/20,3=-7/60;2:0=109/360,2=1/8;3:0=-37/180,1=1/12;4:0=-43/360;5:0=3/20;6:0=-7/180
Z4 6 287 ee12|223|4|456|56|e6|e| 3/2 697424/2187 1:1=-11/10,2=-1/5,3=-7/15,4=-1/4,5=-1/20;2:1=1/2,2=-1/4,3=7/12;3:1=7/6,2=1/8;4:1=-7/12
Z4 6 288 ee12|223|4|556|556||ee| 3/8 5192672/2187 1:0=31/36,1=-1/30,2=-3/10,3=-7/15;2:0=-91/180,2=1/2;3:0=-23/90,1=-1/6;4:0=-1/90;5:0=13/60;6:0=-13/180
Z4 6 289 ee12|223|4|556|566|e|e| 3/4 786952/2187 1:0=-2/9;2:0=109/360;3:0=-37/180;4:0=-43/360;5:0=3/20;6:0=-7/180
Z4 6 290 ee12|223|4|e45|56|66|e| 3 786952/2187 1:0=-71/45;2:0=53/90;3:0=193/360;4:0=-149/360;5:0=47/360;6:0=-7/360
Z4 6 291 ee12|223|4|e45|66|e66|| 3/2 4745776/2187 1:0=-2/9,1=-1/3,2=-3/20,3=-7/60;2:0=109/360,2=1/8;3:0=-37/180,1=1/12;4:0=-43/360;5:0=3/20;6:0=-7/180
Z4 6 292 ee12|223|4|e45|e6|666|| 1/2 470968/729 1:0=14167/23040;2:0=-139/768;3:0=-109/384;4:0=95/576;5:0=-1/36
Z4 6 293 ee12|223|4|e55|566|6|e| 3/2 35080/81 1:0=8/15,1=-19/30,2=-1/20,3=-1/10;2:0=-11/120,1=7/15,2=-1/10;3:0=-1/24,1=-1/15;4:0=-13/60;5:0=5/24;6:0=-7/120
Z4 6 294 ee12|223|4|e55|666|e6|| 1/2 470968/729 1:0=-541/2560,1=13/60,2=1/20;2:0=143/3840,1=-1/6;3:0=11/640;4:0=103/960;5:0=-11/240
Z4 6 295 ee12|223|4|e55|e66|66|| 3/8 7629520/2187 1:0=-1/12,1=-13/30,2=1/4,3=3/20;2:0=1/24,1=17/30,2=-17/40;3:0=1/60,1=-17/60;4:0=1/120;5:0=7/30;6:0=-7/60
Z4 6 296 ee12|223|4|e56|556|6|e| 3 786952/2187 1:0=-71/45,1=1/15,2=1/5,3=17/30;2:0=53/90,1=1/3,2=-1/4;3:0=193/360,1=-1/6;4:0=-149/360;5:0=47/360;6:0=-7/360
Z4 6 297 ee12|223|4|e56|e56|66|| 3/4 35080/81 1:0=29/15,1=-1,2=-3/10,3=-1;2:0=-13/18,1=3/10,2=3/20;3:0=4/45,1=1/10;4:0=-19/60;5:0=17/90;6:0=-7/180
Z4 6 298 ee12|223|4|ee5|566|66|| 3/4 5211520/2187 1:0=685/1152,1=2/15,2=1/40;2:0=-197/720,1=-1/12;3:0=-37/360;4:0=23/180;5:0=-13/360
Z4 6 299 ee12|233|34|4|56|e66|e| 3/2 1677488/729 2:0=-11/24,1=1/4;3:0=1,1=-1/4;4:0=-3/4;5:0=1/4;6:0=-1/24
Z4 6 300 ee12|233|34|5|566|e6|e| 3 2005376/2187 1:0=17/60,1=-19/30,2=3/20,3=-7/60;2:0=-161/360,1=1/10,2=-1/40;3:0=9/20,1=-1/60;4:0=-127/360;5:0=2/15;6:0=-1/45
Z4 6 301 ee12|233|34|5|666|ee6|| 1/2 1689392/729 1:0=-757/11520,1=1/4,2=-1/16;2:0=59/320,1=-1/24;3:0=-289/1440;4:0=11/120;5:0=-13/720
Z4 6 302 ee12|233|34|5|e56|66|e| 3 2005376/2187 1:0=17/60,1=-19/30,2=3/20,3=-7/60;2:0=-161/360,1=1/10,2=-1/40;3:0=9/20,1=-1/60;4:0=-127/360;5:0=2/15;6:0=-1/45
Z4 6 303 ee12|233|34|5|e66|e66|| 3/2 2308928/2187 1:0=13/90,1=-2/5;2:0=-2/45,1=1/2,2=-3/20;3:0=1/12,1=-1/10;4:0=-1/3;5:0=7/36;6:0=-2/45
Z4 6 304 ee12|233|34|5|ee6|666|| 1/2 1689392/729 1:0=-757/11520,1=1/4,2=-1/16;2:0=59/320,1=-1/24;3:0=-289/1440;4:0=11/120;5:0=-13/720
Z4 6 305 ee12|233|44|45|6|e66|e| 3/4 4585568/2187 1:0=1/15,1=-1/15,2=3/20,3=-3/20;2:0=7/20,1=-1/20,2=-1/40;3:0=-1/4,1=7/30;4:0=-1/8;5:0=7/60;6:0=-1/40
Z4 6 306 ee12|233|44|55|56|6|ee| 3/8 51332576/2187 1:0=11/30,1=7/15,2=1/10,3=-1;2:0=-7/30,1=-1/3,2=7/10;3:0=1/60,1=-1/30;4:0=-7/60;5:0=1/12;6:0=-1/60
Z4 6 307 ee12|233|44|55|66|e6|e| 3/8 51332576/2187 1:0=-7/30,1=-7/15,2=-3/10,3=1;2:0=-1/30,1=1/5,2=-1/10;3:0=-1/30,1=-1/15;4:0=-1/30;5:0=1/10;6:0=-1/30
Z4 6 308 ee12|233|44|56|56|e6|e| 3/4 1519760/729 1:1=3/10,2=-3/4,3=-7/10,4=3/2,5=-1/10;2:1=-7/10,2=3/4,3=-7/10;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 309 ee12|233|44|e5|56|66|e| 3/2 4585568/2187 1:0=2/3,1=-2/15,2=-13/20,3=3/20;2:0=-1/120,1=1/15,2=1/40;3:0=1/60,1=1/60;4:0=-17/120;5:0=1/12;6:0=-1/60
Z4 6 310 ee12|233|44|e5|66|e66|| 3/4 51619264/2187 1:0=-7/30,1=-7/15,2=-3/10,3=1;2:0=-1/30,1=1/5,2=-1/10;3:0=-1/30,1=-1/15;4:0=-1/30;5:0=1/10;6:0=-1/30
Z4 6 311 ee12|233|44|e5|e6|666|| 1/4 1546048/729 1:0=-221/768,1=1/60,2=17/80;2:0=-7/640,1=-7/120;3:0=-19/960;4:0=29/480;5:0=-1/60
Z4 6 312 ee12|233|45|44|6|e66|e| 3/2 4745776/2187 1:0=1/15,1=-1/15,2=3/20,3=-3/20;2:0=7/20,1=-1/20,2=-1/40;3:0=-1/4,1=7/30;4:0=-1/8;5:0=7/60;6:0=-1/40
Z4 6 313 ee12|233|45|45|56|6|ee| 3/2 4719488/2187 1:1=19/10,2=9/20,3=-17/10,4=1,5=-9/10;2:1=-29/10,2=-3/20,3=1/10;3:1=7/5,2=-3/10;4:1=-1/5
Z4 6 314 ee12|233|45|45|e6|66|e| 3 659696/729 1:1=3/10,2=-3/4,3=-17/10,4=-1,5=9/10;2:1=-7/10,2=3/4,3=13/10;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 315 ee12|233|45|46|55|6|ee| 3/2 1576304/729 1:0=-17/12,1=-3/5,2=3/5,3=33/20;2:0=77/120,2=-3/40;3:0=17/60,1=-1/20;4:0=-7/30;5:0=1/15;6:0=-1/120
Z4 6 316 ee12|233|45|46|56|e6|e| 6 1822600/2187 1:3=13/3,4=5/6,5=-1/15,6=-359/60,7=1/5;2:3=-14/3,4=5/3,5=-2/15;3:3=2/3
Z4 6 317 ee12|233|45|46|66|ee6|| 3/2 4745776/2187 1:0=-17/12,1=-3/5,2=3/5,3=33/20;2:0=77/120,2=-3/40;3:0=17/60,1=-1/20;4:0=-7/30;5:0=1/15;6:0=-1/120
Z4 6 318 ee12|233|45|46|e5|66|e| 3 1835744/2187 1:1=3/10,2=-3/4,3=-41/30,4=-1/6,5=5/6;2:1=-7/10,2=3/4,3=19/30;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 319 ee12|233|45|46|e6|e66|| 3 659696/729 1:1=3/10,2=-3/4,3=-41/30,4=-1/6,5=5/6;2:1=-7/10,2=3/4,3=19/30;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 320 ee12|233|45|46|ee|666|| 1/2 1689392/729 1:0=457/768,1=1/10,2=-9/80;2:0=-35/128,1=1/8;3:0=-13/96;4:0=1/12;5:0=-1/80
Z4 6 321 ee12|233|45|66|e55|6|e| 3/2 1576304/729 1:0=2/3,1=-2/15,2=-13/20,3=3/20;2:0=-1/120,1=1/15,2=1/40;3:0=1/60,1=1/60;4:0=-17/120;5:0=1/12;6:0=-1/60
Z4 6 322 ee12|233|45|66|e56|e6|| 3/2 4719488/2187 1:1=3/10,2=-3/4,3=-7/10,4=3/2,5=-1/10;2:1=-7/10,2=3/4,3=-7/10;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 323 ee12|233|45|66|ee5|66|| 3/8 51636128/2187 1:0=11/30,1=7/15,2=1/10,3=-1;2:0=-7/30,1=-1/3,2=7/10;3:0=1/60,1=-1/30;4:0=-7/60;5:0=1/12;6:0=-1/60
Z4 6 324 ee12|233|45|e4|56|66|e| 3 615056/729 1:0=-73/30,1=43/30,2=-3/10,3=7/60;2:0=97/360,1=-1/5,2=1/40;3:0=9/20,1=1/60;4:0=-79/360;5:0=1/20;6:0=-1/180
Z4 6 325 ee12|233|45|e4|66|e66|| 3/2 2292064/2187 1:0=-61/90,1=2/5,2=-3/5;2:0=11/30,1=-3/10,2=3/20;3:0=-11/180,1=1/10;4:0=-1/10;5:0=11/180;6:0=-1/90
Z4 6 326 ee12|233|45|e4|e6|666|| 1 1546048/729 1:0=10057/11520,1=-1/2,2=1/16;2:0=-29/960,1=1/24;3:0=-103/480;4:0=19/240;5:0=-7/720
Z4 6 327 ee12|233|45|e6|556|6|e| 3/2 4585568/2187 1:0=28/9,1=-2/15,2=-1,3=-53/30;2:0=-19/36,1=-1/6,2=1/5;3:0=1/12,1=2/15;4:0=-31/180;5:0=13/180;6:0=-1/90
Z4 6 328 ee12|233|45|e6|e56|66|| 3 615056/729 1:0=-73/30,1=29/30,3=5/4;2:0=97/360,1=1/5,2=-7/40;3:0=9/20,1=-7/60;4:0=-79/360;5:0=1/20;6:0=-1/180
Z4 6 329 ee12|234|34|45|6|e66|e| 3/2 697424/2187 1:1=-11/10,2=-3/10,3=-1,4=1/2,5=3/20;2:1=7/20,2=-21/40,3=17/20;3:1=7/5,2=9/20;4:1=-7/10
Z4 6 330 ee12|234|34|55|66|e6|e| 3/4 1519760/729 1:1=3/10,2=-3/4,3=43/10,4=-1,5=9/10;2:1=-7/10,2=3/4,3=-17/10;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 331 ee12|234|34|56|56|e6|e| 3/2 514648/2187 1:5=6,7=18/5;2:5=-6
Z4 6 332 ee12|234|34|e5|56|66|e| 3 179072/729 1:1=9/2,3=18/5,4=-1/2,5=-3/20;2:1=-31/10,2=3/4,3=-17/20;3:1=1/2,2=-3/40;4:1=-1/20
Z4 6 333 ee12|234|34|e5|66|e66|| 3/2 4719488/2187 1:1=3/10,2=-3/4,3=43/10,4=-1,5=9/10;2:1=-7/10,2=3/4,3=-17/10;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 334 ee12|234|34|e5|e6|666|| 1/2 247520/729 1:1=-151/80,2=-3/20,3=-29/40;2:1=5/4,2=-3/16;3:1=-1/8
Z4 6 335 ee12|234|35|44|6|e66|e| 3 786952/2187 1:0=-8/5,1=-11/30,2=7/20,3=7/30;2:0=7/120,1=13/30,2=-1/4;3:0=77/80,1=-1/6;4:0=-107/240;5:0=5/48;6:0=-1/80
Z4 6 336 ee12|234|35|45|56|6|ee| 3/2 2126152/2187 1:3=7/3,4=5/2,5=-1/5,6=-67/20,7=-1/5;2:3=-5,4=-25/6,5=1/3;3:3=10/3
Z4 6 337 ee12|234|35|45|e6|66|e| 6 1822600/2187 1:3=13/3,4=5/6,5=-1/15,6=67/20,7=1/5;2:3=-14/3,4=5/3,5=-2/15;3:3=2/3
Z4 6 338 ee12|234|35|46|55|6|ee| 3 2139296/2187 1:1=19/10,2=9/20,3=-101/30,4=1/6,5=23/30;2:1=-29/10,2=-3/20,3=53/30;3:1=7/5,2=-3/10;4:1=-1/5
Z4 6 339 ee12|234|35|46|56|e6|e| 12 123148/729 1:6=441/80,8=6189/800,9=-3/2,10=-27/50;2:6=-147/16
Z4 6 340 ee12|234|35|46|66|ee6|| 3 716240/729 1:0=1207/180,1=-11/2,2=-3/20,3=-19/60;2:0=-1921/360,1=5/2,2=-9/40;3:0=29/18,1=-3/20;4:0=-11/36;5:0=7/180;6:0=-1/360
Z4 6 341 ee12|234|35|46|e5|66|e| 6 380728/2187 1:3=13/3,4=5/6,5=-16/15,6=797/240,7=-2/5;2:3=-14/3,4=5/3,5=13/15;3:3=2/3
Z4 6 342 ee12|234|35|46|e6|e66|| 6 460832/2187 1:3=13/3,4=5/6,5=-1/15,6=61/60,7=1/5;2:3=-14/3,4=5/3,5=-2/15;3:3=2/3
Z4 6 343 ee12|234|35|46|ee|666|| 1/2 1689392/729 1:0=-30337/11520,1=7/12,2=-1/16;2:0=283/128,1=-1/24;3:0=-61/96;4:0=7/72;5:0=-1/144
Z4 6 344 ee12|234|35|66|e55|6|e| 3 617320/2187 1:1=3/10,2=-3/4,3=17/15,4=-17/12,5=1/3;2:1=-7/10,2=3/4,3=2/15;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 345 ee12|234|35|66|e56|e6|| 3 201392/729 1:3=13/3,4=5/6,5=-31/15,6=39/20,7=-1;2:3=-14/3,4=5/3,5=28/15;3:3=2/3
Z4 6 346 ee12|234|35|66|ee5|66|| 3/2 4889120/2187 1:0=91/90,1=1/15,2=9/10,3=-31/15;2:0=-19/45,2=-7/10;3:0=13/36,1=1/30;4:0=-7/36;5:0=1/20;6:0=-1/180
Z4 6 347 ee12|234|35|e4|56|66|e| 6 393872/2187 1:1=9/2,3=29/15,4=-1/12,5=-11/60;2:1=-31/10,2=3/4,3=-41/60;3:1=1/2,2=-3/40;4:1=-1/20
Z4 6 348 ee12|234|35|e4|66|e66|| 3 2139296/2187 1:1=3/10,2=-3/4,3=79/30,4=-1/6,5=5/6;2:1=-7/10,2=3/4,3=-41/30;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 349 ee12|234|35|e4|e6|666|| 2 247520/729 1:1=-151/80,2=-3/20,3=-37/120;2:1=5/4,2=-3/16;3:1=-1/8
Z4 6 350 ee12|234|35|e6|556|6|e| 3 179072/729 1:1=9/2,3=-2/5,4=-7/4,5=-5/4;2:1=-31/10,2=3/4,3=33/20;3:1=1/2,2=-3/40;4:1=-1/20
Z4 6 351 ee12|234|35|e6|e56|66|| 6 393872/2187 1:1=9/2,3=-31/15,4=-4/3,5=43/60;2:1=-31/10,2=3/4,3=109/60;3:1=1/2,2=-3/40;4:1=-1/20
Z4 6 352 ee12|234|35|ee|566|66|| 3/8 5211520/2187 1:0=-7157/2880,1=-11/30,2=-1/20;2:0=133/72,1=1/6;3:0=-41/72;4:0=1/9;5:0=-1/90
Z4 6 353 ee12|234|56|e44|5|66|e| 3/2 626744/2187 1:0=4/5,1=11/30,2=-7/20,3=-1/10;2:0=-5/12,1=-7/30,2=1/20;3:0=11/40,1=1/30;4:0=-7/40;5:0=7/120;6:0=-1/120
Z4 6 354 ee12|234|56|e45|56|6|e| 6 289340/2187 1:6=441/80,8=6189/800,9=-9/2,10=-27/50;2:6=-147/16
Z4 6 355 ee12|234|56|e45|66|e6|| 3 186584/243 1:3=13/3,4=5/6,5=-31/15,6=-23/60,7=-1;2:3=-14/3,4=5/3,5=28/15;3:3=2/3
Z4 6 356 ee12|234|56|e45|e6|66|| 3 179072/729 1:1=9/2,3=-27/5,4=-1/2,5=9/4;2:1=-31/10,2=3/4,3=43/20;3:1=1/2,2=-3/40;4:1=-1/20
Z4 6 357 ee12|234|56|e55|566||e| 3/2 52664/243 1:1=3/10,2=-3/4,3=-13/15,4=-17/12,5=1/3;2:1=-7/10,2=3/4,3=17/15;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 358 ee12|234|56|e55|666|e|| 1/2 470968/729 1:0=5023/7680;2:0=37/768;3:0=-91/192;4:0=17/96;5:0=-11/480
Z4 6 359 ee12|234|56|e55|e66|6|| 3/2 1835744/2187 1:1=3/10,2=-3/4,3=3/10,4=-1,5=-7/10;2:1=-7/10,2=3/4,3=3/10;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 360 ee12|234|56|e56|556||e| 3 380728/2187 1:3=13/3,4=5/6,5=-46/15,6=377/240,7=-8/5;2:3=-14/3,4=5/3,5=43/15;3:3=2/3
Z4 6 361 ee12|234|56|e56|e56|6|| 3 291200/2187 1:5=54/5,6=-63/5,7=18/5;2:5=-6
Z4 6 362 ee12|234|56|ee4|56|66|| 3/4 4745776/2187 1:0=-35/6,1=17/5,2=7/5,3=53/30;2:0=491/180,1=-11/3,2=-7/20;3:0=4/45,1=23/30;4:0=-7/30;5:0=1/18;6:0=-1/180
Z4 6 363 ee12|234|56|ee5|566|6|| 3 716240/729 1:0=1207/180,1=-79/30,2=-1/4,3=-127/60;2:0=-1921/360,1=17/6,2=11/40;3:0=29/18,1=-49/60;4:0=-11/36;5:0=7/180;6:0=-1/360
Z4 6 364 ee12|333|344||56|e66|e| 1/4 4269584/729 3:0=-3/16;4:0=13/48;5:0=-1/12
Z4 6 365 ee12|333|345||e56|66|e| 1 1689392/729 2:0=1/4;3:0=-43/144;4:0=7/48;5:0=-1/36
Z4 6 366 ee12|333|345||e66|e66|| 1/4 610912/243 2:0=-1/8;3:0=-5/72;4:0=13/72;5:0=-1/18
Z4 6 367 ee12|333|345||ee6|666|| 1/12 476272/81 2:0=-9/64;3:0=1/8;4:0=-1/36
Z4 6 368 ee12|333|444|5|6|e66|e| 1/12 210392/243 1:0=7/256,1=-1/12;2:0=7/192;3:0=37/960;4:0=-11/480
Z4 6 369 ee12|333|445|4|6|e66|e| 1/2 470968/729 1:0=-1429/7680;2:0=-2171/11520;3:0=23/320;4:0=157/1440;5:0=-61/1440
Z4 6 370 ee12|333|445|5|66|e6|e| 1/2 1689392/729 1:0=319/3840,1=-1/6,2=1/16;2:0=-101/1152,1=1/24;3:0=-13/960;4:0=17/288;5:0=-7/360
Z4 6 371 ee12|333|445|5|e6|66|e| 1/2 1546048/729 1:0=319/3840,1=-1/6,2=1/16;2:0=-101/1152,1=1/24;3:0=-13/960;4:0=17/288;5:0=-7/360
Z4 6 372 ee12|333|445|6|55|6|ee| 1/8 1849600/729 1:0=-5/144,1=-1/24;2:0=-1/32;3:0=19/360;4:0=-13/720
Z4 6 373 ee12|333|445|6|56|e6|e| 1 109208/243 1:0=2767/23040,1=1/2,2=-1/8;2:0=155/768,1=-1/12;3:0=-949/5760;4:0=11/192;5:0=-7/720
Z4 6 374 ee12|333|445|6|66|ee6|| 1/4 610912/243 1:0=-201/640,1=-11/30,2=7/40;2:0=-139/1440,1=-1/12;3:0=17/240;4:0=31/360;5:0=-13/360
Z4 6 375 ee12|333|445|6|e5|66|e| 1/2 470968/729 1:0=81/2560,1=7/60,2=-1/20;2:0=-37/1280,1=-1/30;3:0=-27/640;4:0=77/960;5:0=-7/240
Z4 6 376 ee12|333|445|6|e6|e66|| 1/2 109208/243 1:0=319/3840;2:0=-101/1152;3:0=-13/960;4:0=17/288;5:0=-7/360
Z4 6 377 ee12|333|456|4|56|e6|e| 1 247520/729 1:1=13/16,2=-3/8,3=7/24;2:1=1/2,2=1/16;3:1=-7/24
Z4 6 378 ee12|333|456|4|e5|66|e| 1 109208/243 1:0=2767/23040;2:0=155/768;3:0=-949/5760;4:0=11/192;5:0=-7/720
Z4 6 379 ee12|334|334||56|e66|e| 3/8 5192672/2187 2:0=1/2,1=-1/2;3:0=-2/3,1=1/2;5:0=1/4;6:0=-1/12
Z4 6 380 ee12|334|335||e56|66|e| 3/2 2308928/2187 1:0=67/180,1=7/10,2=-2/5,3=7/15;2:0=1/12,1=7/30,2=-1/20;3:0=-19/90,1=-1/30;4:0=-7/60;5:0=29/180;6:0=-2/45
Z4 6 381 ee12|334|335||e66|e66|| 3/8 1635328/729 1:0=-4/5,3=7/5;2:0=-17/90,1=2/5,2=-3/10;3:0=-1/9,1=-1/5;4:0=11/90;5:0=8/45;6:0=-4/45
Z4 6 382 ee12|334|344|5|6|e66|e| 3/4 786952/2187 1:0=1/15,1=-1/15,3=11/30;2:0=7/20,2=-1/10;3:0=-1/4,1=-1/15;4:0=-1/8;5:0=7/60;6:0=-1/40
Z4 6 383 ee12|334|345|4|6|e66|e| 3 786952/2187 1:0=-8/5,1=9/10,2=3/20,3=1;2:0=7/120,1=3/5;3:0=77/80,1=-1/2;4:0=-107/240;5:0=5/48;6:0=-1/80
Z4 6 384 ee12|334|345|5|66|e6|e| 3 1835744/2187 1:1=3/10,2=-3/4,3=-41/30,4=-1/6,5=-23/30;2:1=-7/10,2=3/4,3=19/30;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 385 ee12|334|345|5|e6|66|e| 3 659696/729 1:1=3/10,2=-3/4,3=-41/30,4=-1/6,5=-23/30;2:1=-7/10,2=3/4,3=19/30;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 386 ee12|334|345|6|55|6|ee| 3/2 716240/729 1:0=-17/12,1=14/15,2=1/2,3=-13/60;2:0=77/120,1=2/15,2=-11/40;3:0=17/60,1=-11/60;4:0=-7/30;5:0=1/15;6:0=-1/120
Z4 6 387 ee12|334|345|6|56|e6|e| 6 380728/2187 1:3=13/3,4=5/6,5=-16/15,6=-481/80,7=-2/5;2:3=-14/3,4=5/3,5=13/15;3:3=2/3
Z4 6 388 ee12|334|345|6|66|ee6|| 3/4 716240/729 1:0=91/90,1=-17/10,2=9/20,3=31/30;2:0=-19/45,1=3/2,2=-9/20;3:0=13/36,1=-3/10;4:0=-7/36;5:0=1/20;6:0=-1/180
Z4 6 389 ee12|334|345|6|e5|66|e| 3 52664/243 1:1=3/10,2=-3/4,3=-11/5,4=1/4,5=1/5;2:1=-7/10,2=3/4,3=4/5;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 390 ee12|334|345|6|e6|e66|| 3 52664/243 1:1=3/10,2=-3/4,3=-101/30,4=-1/6,5=37/30;2:1=-7/10,2=3/4,3=49/30;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 391 ee12|334|345|6|ee|666|| 1/4 610912/243 1:0=9709/5760,1=-11/12,2=1/8;2:0=-47/96,1=1/12;3:0=-13/48;4:0=5/36;5:0=-7/360
Z4 6 392 ee12|334|345|e|56|66|e| 3 483400/2187 1:0=-73/30;2:0=97/360;3:0=9/20;4:0=-79/360;5:0=1/20;6:0=-1/180
Z4 6 393 ee12|334|345|e|66|e66|| 3/2 716240/729 1:0=-61/90,1=-3/10,2=-1/4,3=-7/30;2:0=11/30,1=-1/15,2=1/10;3:0=-11/180,1=1/15;4:0=-1/10;5:0=11/180;6:0=-1/90
Z4 6 394 ee12|334|345|e|e6|666|| 1 109208/243 1:0=10057/11520;2:0=-29/960;3:0=-103/480;4:0=19/240;5:0=-7/720
Z4 6 395 ee12|334|355|4|66|e6|e| 3/2 4585568/2187 1:0=2/3,1=-1/5,2=-3/20,3=-33/20;2:0=-1/120,1=2/5,2=-3/40;3:0=1/60,1=-1/20;4:0=-17/120;5:0=1/12;6:0=-1/60
Z4 6 396 ee12|334|355|4|e6|66|e| 3/2 1576304/729 1:0=2/3,1=-1/5,2=-3/20,3=-33/20;2:0=-1/120,1=2/5,2=-3/40;3:0=1/60,1=-1/20;4:0=-17/120;5:0=1/12;6:0=-1/60
Z4 6 397 ee12|334|355|5|e66|6|e| 3/2 35080/81 1:0=4/3,1=-14/15,2=-2/5,3=2/15;2:0=3/40,1=7/30,2=-1/20;3:0=-53/240,1=-1/30;4:0=-41/240;5:0=37/240;6:0=-3/80
Z4 6 398 ee12|334|355|6|556||ee| 3/8 4889120/2187 1:0=11/30,1=1/5,2=-3/10,3=-2/5;2:0=-7/30,1=3/5,2=3/10;3:0=1/60,1=-3/10;4:0=-7/60;5:0=1/12;6:0=-1/60
Z4 6 399 ee12|334|355|6|566|e|e| 3/2 626744/2187 1:0=-61/90,1=3/10,2=1/20,3=-7/30;2:0=11/30,1=1/30,2=-1/20;3:0=-11/180,1=-1/30;4:0=-1/10;5:0=11/180;6:0=-1/90
Z4 6 400 ee12|334|355|6|e56|6|e| 3 617320/2187 1:1=3/10,2=-3/4,3=-58/15,4=13/12,5=26/15;2:1=-7/10,2=3/4,3=17/15;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 401 ee12|334|355|6|e66|e6|| 3/2 256696/729 1:0=-61/90,1=1/5,2=1/10,3=-2/15;2:0=11/30,1=1/6,2=1/20;3:0=-11/180,1=1/30;4:0=-1/10;5:0=11/180;6:0=-1/90
Z4 6 402 ee12|334|355|6|ee6|66|| 3/8 1635328/729 1:0=-28/45,1=-2/15,2=-3/5,3=23/15;2:0=11/18,1=-1/5,2=1/5;3:0=-29/90,1=2/15;4:0=-7/90;5:0=1/10;6:0=-1/45
Z4 6 403 ee12|334|355|e|566|6|e| 3/2 786952/2187 1:0=2/3,1=-14/15,2=-1/5,3=-1/5;2:0=-1/120,1=11/30,2=-1/20;3:0=1/60,1=-1/30;4:0=-17/120;5:0=1/12;6:0=-1/60
Z4 6 404 ee12|334|355|e|666|e6|| 1/2 109208/243 1:0=-221/768,1=11/30,2=1/10;2:0=-7/640,1=-2/15;3:0=-19/960;4:0=29/480;5:0=-1/60
Z4 6 405 ee12|334|355|e|e66|66|| 3/4 2537552/729 1:0=-7/30,1=-17/30,2=3/20,3=3/10;2:0=-1/30,1=1/2,2=-1/4;3:0=-1/30,1=-1/6;4:0=-1/30;5:0=1/10;6:0=-1/30
Z4 6 406 ee12|334|356|4|56|e6|e| 3 179072/729 1:1=9/2,3=-7/5,4=3/4,5=-93/20;2:1=-31/10,2=3/4,3=-7/20;3:1=1/2,2=-3/40;4:1=-1/20
Z4 6 407 ee12|334|356|4|e5|66|e| 3 626744/2187 1:0=4/5,1=-3/2,2=3/20,3=-1;2:0=-5/12,1=1/10;3:0=11/40;4:0=-7/40;5:0=7/120;6:0=-1/120
Z4 6 408 ee12|334|356|5|556||ee| 3/4 2292064/2187 1:0=91/90,1=-13/3,2=3/10,3=64/15;2:0=-19/45,1=2,2=-7/10;3:0=13/36,1=1/30;4:0=-7/36;5:0=1/20;6:0=-1/180
Z4 6 409 ee12|334|356|5|566|e|e| 3 52664/243 1:1=3/10,2=-3/4,3=-11/5,4=1/4,5=1/5;2:1=-7/10,2=3/4,3=4/5;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 410 ee12|334|356|5|e56|6|e| 6 460832/2187 1:3=13/3,4=5/6,5=-1/15,6=-499/60,7=1/5;2:3=-14/3,4=5/3,5=-2/15;3:3=2/3
Z4 6 411 ee12|334|356|5|e66|e6|| 3 617320/2187 1:1=3/10,2=-3/4,3=2/15,4=13/12,5=-34/15;2:1=-7/10,2=3/4,3=-13/15;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 412 ee12|334|356|5|ee6|66|| 3/2 2308928/2187 1:0=-779/180,1=73/30,2=-1/5,3=9/5;2:0=259/180,1=1/15,2=-1/5;3:0=83/180,1=-2/15;4:0=-61/180;5:0=4/45;6:0=-1/90
Z4 6 413 ee12|334|356|e|556|6|e| 3 483400/2187 1:0=-73/30,1=-7/15,2=3/10,3=17/15;2:0=97/360,1=2/5,2=-1/5;3:0=9/20,1=-2/15;4:0=-79/360;5:0=1/20;6:0=-1/180
Z4 6 414 ee12|334|356|e|e56|66|| 3/2 786952/2187 1:0=28/9,1=-1,2=-3/5,3=-2;2:0=-19/36,1=1/10,2=3/20;3:0=1/12,1=1/10;4:0=-31/180;5:0=13/180;6:0=-1/90
Z4 6 415 ee12|334|455|46|5|6|ee| 3/8 2165584/2187 1:0=23/30,1=-5/3,2=-3/10,3=9/10;2:0=-17/60,1=-1/5,2=1/20;3:0=1/5,1=1/30;4:0=-7/30;5:0=1/10;6:0=-1/60
Z4 6 416 ee12|334|455|46|e|66|e| 3/2 716240/729 1:0=2/3,1=-4/15,2=-1/4,3=-7/60;2:0=-1/120,1=1/3,2=-7/40;3:0=1/60,1=-7/60;4:0=-17/120;5:0=1/12;6:0=-1/60
Z4 6 417 ee12|334|455|56|e6|6|e| 3/2 1835744/2187 1:1=3/10,2=-3/4,3=-47/10,4=3/2,5=31/10;2:1=-7/10,2=3/4,3=13/10;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 418 ee12|334|455|66|ee|66|| 3/32 18937792/729 1:0=-8/15,1=-8/15,2=-4/5,3=2;2:0=-2/15,1=4/15,2=-1/5;3:0=-2/15,1=-2/15;4:0=2/15;5:0=2/15;6:0=-1/15
Z4 6 419 ee12|334|455|e4|6|66|e| 3/2 2165584/2187 1:0=-1/90,1=1/2,2=-1/10,3=7/60;2:0=11/120,1=-1/15,2=1/40;3:0=-7/90,1=1/60;4:0=-13/120;5:0=1/9;6:0=-1/36
Z4 6 420 ee12|334|455|e5|66|6|e| 3/2 1701824/2187 1:0=-61/90,1=3/5,2=1/10,3=8/15;2:0=11/30,1=1/15,2=-1/10;3:0=-11/180,1=-1/15;4:0=-1/10;5:0=11/180;6:0=-1/90
Z4 6 421 ee12|334|455|e6|56|6|e| 3 615056/729 1:0=-73/30,1=11/10,2=3/5,3=19/60;2:0=97/360,1=2/5,2=-3/40;3:0=9/20,1=-1/20;4:0=-79/360;5:0=1/20;6:0=-1/180
Z4 6 422 ee12|334|455|e6|66|e6|| 3/4 572896/729 1:0=44/45,1=-3/5,2=-2/5,3=7/15;2:0=1/15,1=-4/15,2=1/10;3:0=-23/90,1=1/15;4:0=-1/30;5:0=4/45;6:0=-1/45
Z4 6 423 ee12|334|455|e6|e6|66|| 3/2 716240/729 1:0=-61/90,1=9/10,2=-1/20,3=1/6;2:0=11/30,1=1/15,2=-1/10;3:0=-11/180,1=-1/15;4:0=-1/10;5:0=11/180;6:0=-1/90
Z4 6 424 ee12|334|456|44||e66|e| 3/4 5211520/2187 2:0=7/48;3:0=-13/48;4:0=1/6;5:0=-1/24
Z4 6 425 ee12|334|456|45|6|e6|e| 6 393872/2187 1:1=9/2,3=-46/15,4=7/6,5=-137/60;2:1=-31/10,2=3/4,3=-11/60;3:1=1/2,2=-3/40;4:1=-1/20
Z4 6 426 ee12|334|456|45|e|66|e| 3 483400/2187 1:0=4/5,1=-13/15,2=1/5,3=-7/30;2:0=-5/12,1=2/15,2=-1/20;3:0=11/40,1=-1/30;4:0=-7/40;5:0=7/120;6:0=-1/120
Z4 6 427 ee12|334|456|55|66|e|e| 3/2 716240/729 1:0=2/3,1=-1/5,2=-3/20,3=7/20;2:0=-1/120,1=2/5,2=-3/40;3:0=1/60,1=-1/20;4:0=-17/120;5:0=1/12;6:0=-1/60
Z4 6 428 ee12|334|456|55|e6|6|e| 3 2139296/2187 1:1=3/10,2=-3/4,3=-71/30,4=7/3,5=19/30;2:1=-7/10,2=3/4,3=-11/30;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 429 ee12|334|456|56|55||ee| 3/4 2165584/2187 1:0=-277/180,1=109/30,2=-9/20,3=-31/12;2:0=451/360,1=-19/10,2=19/40;3:0=-29/90,1=19/60;4:0=-23/180;5:0=1/12;6:0=-1/72
Z4 6 430 ee12|334|456|56|56|e|e| 3 100208/729 1:3=13/3,4=5/6,5=-37/15,6=-71/30,7=1/5;2:3=-14/3,4=5/3,5=16/15;3:3=2/3
Z4 6 431 ee12|334|456|56|e5|6|e| 6 380728/2187 1:3=13/3,4=5/6,5=-22/15,6=-397/80,7=4/5;2:3=-14/3,4=5/3,5=1/15;3:3=2/3
Z4 6 432 ee12|334|456|56|ee|66|| 3/8 5192672/2187 1:0=31/6,1=-3/5,2=-8/5,3=-53/15;2:0=-8/9,1=-1/15,2=2/5;3:0=-8/45,1=4/15;4:0=-1/5;5:0=11/90;6:0=-1/45
Z4 6 433 ee12|334|456|e4|5|66|e| 3 71512/243 1:0=13/30;2:0=-19/72;3:0=49/120;4:0=-5/18;5:0=11/120;6:0=-1/72
Z4 6 434 ee12|334|456|e5|56|6|e| 6 313768/2187 1:1=-21/10,2=1/20,3=-11/5,4=3/4,5=8/5;2:2=-3/10,3=29/30;3:1=4/5,2=1/10;4:1=-4/15
Z4 6 435 ee12|334|456|e5|66|e6|| 3 615056/729 1:0=-73/30,1=-1/6,2=3/10,3=127/60;2:0=97/360,1=2/5,2=-11/40;3:0=9/20,1=-11/60;4:0=-79/360;5:0=1/20;6:0=-1/180
Z4 6 436 ee12|334|456|e5|e6|66|| 3 483400/2187 1:0=-73/30,1=2/5,2=3/10,3=3/2;2:0=97/360,1=2/5,2=-3/10;3:0=9/20,1=-1/5;4:0=-79/360;5:0=1/20;6:0=-1/180
Z4 6 437 ee12|334|556|45|e6|6|e| 3/2 626744/2187 1:0=4/5,1=-101/30,2=13/20,3=21/10;2:0=-5/12,1=13/30,2=-1/20;3:0=11/40,1=-1/30;4:0=-7/40;5:0=7/120;6:0=-1/120
Z4 6 438 ee12|334|556|46|55||ee| 3/8 5192672/2187 1:0=79/60,1=11/10,2=-6/5,3=-8/5;2:0=1/60,1=1/5;3:0=-1/4;4:0=-7/60;5:0=2/15;6:0=-1/30
Z4 6 439 ee12|334|556|46|e5|6|e| 3/2 483400/2187 1:0=4/5,1=-26/15,2=2/5,3=-2/15;2:0=-5/12,1=4/15,2=-1/10;3:0=11/40,1=-1/15;4:0=-7/40;5:0=7/120;6:0=-1/120
Z4 6 440 ee12|334|556|55|e66||e| 3/8 7629520/2187 1:0=-1/4,1=3/10,2=-9/20,3=9/20;2:0=-2/5,1=7/20,2=-3/40;3:0=-1/20,1=-3/10;4:0=1/8;5:0=3/20;6:0=-3/40
Z4 6 441 ee12|334|556|56|e56||e| 3/2 52664/243 1:1=3/10,2=-3/4,3=-88/15,4=13/12,5=62/15;2:1=-7/10,2=3/4,3=32/15;3:1=1/2,2=-3/20;4:1=-1/10
Z4 6 442 ee12|334|556|66|e55||e| 3/8 4889120/2187 1:0=-7/30,1=-3/5,2=3/10,3=7/5;2:0=-1/30,1=3/5,2=-3/10;3:0=-1/30,1=-1/5;4:0=-1/30;5:0=1/10;6:0=-1/30
Z4 6 443 ee12|334|556|e4|56|6|e| 3 71512/243 1:0=13/30,1=-16/15,2=3/10,3=-17/30;2:0=-19/72,1=1/5,2=-1/20;3:0=49/120,1=-1/30;4:0=-5/18;5:0=11/120;6:0=-1/72
Z4 6 444 ee12|334|556|e4|66|e6|| 3/4 1233848/2187 1:0=-1/3,1=-1/30,2=1/4,3=1/10;2:0=-1/30,1=1/6,2=-1/20;3:0=1/24,1=-1/30;4:0=-23/120;5:0=19/120;6:0=-1/24
Z4 6 445 ee12|334|556|e4|e6|66|| 3/2 2344640/2187 1:0=-79/384,1=1/30,2=-1/40;2:0=101/2880,1=-1/60;3:0=-47/480;4:0=59/720;5:0=-1/45
Z4 6 446 ee12|334|556|e5|566||e| 3/2 626744/2187 1:0=-61/90,1=1/2,2=3/20,3=3/10;2:0=11/30,1=1/5;3:0=-11/180;4:0=-1/10;5:0=11/180;6:0=-1/90
Z4 6 447 ee12|334|556|e5|666|e|| 1/4 1546048/729 1:0=-221/768,1=1/20,2=9/80;2:0=-7/640,1=-1/8;3:0=-19/960;4:0=29/480;5:0=-1/60
Z4 6 448 ee12|334|556|e5|e66|6|| 3/2 786952/2187 1:0=2/3,1=-1,3=1/2;2:0=-1/120,1=1/2,2=-3/20;3:0=1/60,1=-1/10;4:0=-17/120;5:0=1/12;6:0=-1/60
Z4 6 449 ee12|334|556|e6|556||e| 3/2 2292064/2187 1:0=-61/90,1=-2/5,2=1/5,3=31/15;2:0=11/30,1=7/30,2=-1/20;3:0=-11/180,1=-1/30;4:0=-1/10;5:0=11/180;6:0=-1/90
Z4 6 450 ee12|334|556|e6|566|e|| 3/4 500264/2187 1:0=44/45,1=2/5,2=-2/5,3=-31/30;2:0=1/15,1=-4/15,2=1/10;3:0=-23/90,1=1/15;4:0=-1/30;5:0=4/45;6:0=-1/45
Z4 6 451 ee12|334|556|e6|e56|6|| 3 483400/2187 1:0=-73/30,1=5/3,2=3/5,3=-29/30;2:0=97/360,1=2/5,2=-1/10;3:0=9/20,1=-1/15;4:0=-79/360;5:0=1/20;6:0=-1/180
Z4 6 452 ee12|345|345|45|6|6|ee| 3/4 684280/2187 1:3=7/3,4=5/2,5=-7/5,6=-13/30,7=-7/5;2:3=-5,4=-25/6,5=7/3;3:3=10/3
Z4 6 453 ee12|345|345|e4|6|66|e| 3 100208/729 1:3=13/3,4=5/6,5=-37/15,6=23/10,7=1/5;2:3=-14/3,4=5/3,5=16/15;3:3=2/3
Z4 6 454 ee12|345|345|e6|56|6|e| 3 291200/2187 1:5=54/5,6=-63/5,7=18/5;2:5=-6
Z4 6 455 ee12|345|345|e6|e6|66|| 3/2 100208/729 1:3=13/3,4=5/6,5=-67/15,6=52/15,7=-1;2:3=-14/3,4=5/3,5=46/15;3:3=2/3
Z4 6 456 ee12|345|345|ee|66|66|| 3/16 1635328/729 1:0=-488/45,1=16/3,3=76/15;2:0=268/45,1=-28/5,2=2/5;3:0=-53/45,1=19/15;4:0=-1/45;5:0=1/15;6:0=-1/90
Z4 6 457 ee12|345|346|44||e66|e| 3/4 35080/81 1:0=19/5,1=-4/5,2=-3/5,3=-3;2:0=-7/60,1=-2/5,2=3/20;3:0=-11/40,1=3/5;4:0=-31/120;5:0=17/120;6:0=-1/40
Z4 6 458 ee12|345|346|45|5|6|ee| 3/2 697424/2187 1:1=9/2,2=7/4,3=-161/30,4=-2,5=7/10;2:1=-9/2,2=-7/4,3=23/6;3:1=5/3,2=1/2;4:1=-1/3
Z4 6 459 ee12|345|346|45|6|e6|e| 6 289340/2187 1:6=441/80,8=6189/800,9=-9/2,10=-27/50;2:6=-147/16
Z4 6 460 ee12|345|346|55|66|e|e| 3/2 483400/2187 1:0=4/5;2:0=-5/12;3:0=11/40;4:0=-7/40;5:0=7/120;6:0=-1/120
Z4 6 461 ee12|345|346|56|56|e|e| 3 179476/2187 1:5=12,6=-63/4,7=18/5;2:5=-6
Z4 6 462 ee12|345|346|e4|5|66|e| 6 380728/2187 1:3=13/3,4=5/6,5=-22/15,6=-71/240,7=4/5;2:3=-14/3,4=5/3,5=1/15;3:3=2/3
Z4 6 463 ee12|345|346|e4|e|666|| 1/2 247520/729 1:1=-151/80,2=-3/20,3=21/40;2:1=5/4,2=-3/16;3:1=-1/8
Z4 6 464 ee12|345|346|e5|56|6|e| 12 177616/2187 1:6=441/80,8=6189/800,9=-6,10=-27/50;2:6=-147/16
Z4 6 465 ee12|345|346|e5|66|e6|| 6 393872/2187 1:1=9/2,3=-106/15,4=-1/12,5=157/60;2:1=-31/10,2=3/4,3=139/60;3:1=1/2,2=-3/40;4:1=-1/20
Z4 6 466 ee12|345|346|e5|e6|66|| 3 380728/2187 1:3=13/3,4=5/6,5=-52/15,6=293/240,7=-2/5;2:3=-14/3,4=5/3,5=31/15;3:3=2/3
Z4 6 467 ee12|345|346|ee|56|66|| 3/4 2308928/2187 1:0=-1429/180,1=163/30,2=-1/2,3=46/15;2:0=221/180,1=-32/15,2=7/10;3:0=77/90,1=-1/30;4:0=-31/90;5:0=11/180;6:0=-1/180
Z4 6 468 ee12|e23|34|45|56|66|e| 6 483400/2187 1:0=7;2:0=-1313/360;3:0=47/48;4:0=-25/144;5:0=1/48;6:0=-1/720
Z4 6 469 ee12|e23|34|45|66|e66|| 3 716240/729 1:0=46/45,1=9/5,2=7/20,3=7/60;2:0=-31/60,1=-11/12,2=-1/8;3:0=11/36,1=1/6;4:0=-1/8;5:0=1/36;6:0=-1/360
Z4 6 470 ee12|e23|34|45|e6|666|| 2 109208/243 1:0=-64327/23040;2:0=1133/768;3:0=-71/192;4:0=5/96;5:0=-1/288
Z4 6 471 ee12|e23|34|55|566|6|e| 3 786952/2187 1:0=-11/15,1=53/30,2=-1/20,3=1/10;2:0=1/40,1=-11/15,2=1/10;3:0=71/240,1=1/15;4:0=-37/240;5:0=3/80;6:0=-1/240
Z4 6 472 ee12|e23|34|55|666|e6|| 1 109208/243 1:0=2447/7680,1=-29/60,2=-1/20;2:0=-27/1280,1=1/6;3:0=-37/320;4:0=23/480;5:0=-1/160
Z4 6 473 ee12|e23|34|55|e66|66|| 3/2 2537552/729 1:0=5/12,1=31/30,2=-3/4,3=-3/20;2:0=-7/30,1=-9/20,2=17/40;3:0=7/60,1=1/30;4:0=-13/120;5:0=1/20;6:0=-1/120
Z4 6 474 ee12|e23|34|56|556|6|e| 6 483400/2187 1:0=7,1=-37/15,2=-3/5,3=-17/30;2:0=-1313/360,1=3/2,2=1/4;3:0=47/48,1=-1/3;4:0=-25/144;5:0=1/48;6:0=-1/720
Z4 6 475 ee12|e23|34|56|e56|66|| 3 786952/2187 1:0=-184/45,1=24/5,2=3/5,3=1;2:0=211/180,1=-12/5,2=-3/20;3:0=23/120,1=2/5;4:0=-53/360;5:0=11/360;6:0=-1/360
Z4 6 476 ee12|e23|34|e5|566|66|| 3 2344640/2187 1:0=-4823/1920,1=-4/15,2=-1/40;2:0=457/360,1=1/12;3:0=-83/240;4:0=11/180;5:0=-1/180
Z4 6 477 ee12|e23|44|455|6|66|e| 3/2 2308928/2187 1:0=-61/90,1=2/5,2=-3/5;2:0=11/30,1=-3/10,2=3/20;3:0=-11/180,1=1/10;4:0=-1/10;5:0=11/180;6:0=-1/90
Z4 6 478 ee12|e23|44|456|5|66|e| 3 2005376/2187 1:0=-73/30,1=43/30,2=-3/10,3=7/60;2:0=97/360,1=-1/5,2=1/40;3:0=9/20,1=1/60;4:0=-79/360;5:0=1/20;6:0=-1/180
Z4 6 479 ee12|e23|44|555|66|6|e| 1/2 1689392/729 1:0=-221/768,1=1/60,2=17/80;2:0=-7/640,1=-7/120;3:0=-19/960;4:0=29/480;5:0=-1/60
Z4 6 480 ee12|e23|44|556|56|6|e| 3 2005376/2187 1:0=-73/30,1=29/30,3=5/4;2:0=97/360,1=1/5,2=-7/40;3:0=9/20,1=-7/60;4:0=-79/360;5:0=1/20;6:0=-1/180
Z4 6 481 ee12|e23|44|556|66|e6|| 3/2 1677488/729 1:0=2/3,1=-2/15,2=-13/20,3=3/20;2:0=-1/120,1=1/15,2=1/40;3:0=1/60,1=1/60;4:0=-17/120;5:0=1/12;6:0=-1/60
Z4 6 482 ee12|e23|44|556|e6|66|| 3/2 2344640/2187 1:0=929/960,1=-3/10,2=3/20;2:0=-541/2880;3:0=-19/160;4:0=53/720;5:0=-1/72
Z4 6 483 ee12|e23|44|e45|6|666|| 1 1689392/729 1:0=10057/11520,1=-1/2,2=1/16;2:0=-29/960,1=1/24;3:0=-103/480;4:0=19/240;5:0=-7/720
Z4 6 484 ee12|e23|44|e55|66|66|| 3/4 56796512/2187 1:0=-7/30,1=-7/15,2=-3/10,3=1;2:0=-1/30,1=1/5,2=-1/10;3:0=-1/30,1=-1/15;4:0=-1/30;5:0=1/10;6:0=-1/30
Z4 6 485 ee12|e23|44|e56|56|66|| 3/2 1677488/729 1:0=28/9,1=-2/15,2=-1,3=-53/30;2:0=-19/36,1=-1/6,2=1/5;3:0=1/12,1=2/15;4:0=-31/180;5:0=13/180;6:0=-1/90
Z4 6 486 ee12|e23|45|445|6|66|e| 3 483400/2187 1:0=46/45,1=-1,2=1/5,3=-31/30;2:0=-31/60,1=11/15,2=-1/5;3:0=11/36,1=-2/15;4:0=-1/8;5:0=1/36;6:0=-1/360
Z4 6 487 ee12|e23|45|446|5|66|e| 3 615056/729 1:0=46/45,1=-12/5,2=1/4,3=7/12;2:0=-31/60,1=49/60,2=-13/40;3:0=11/36,1=1/30;4:0=-1/8;5:0=1/36;6:0=-1/360
Z4 6 488 ee12|e23|45|446|6|e66|| 3 786952/2187 1:0=-11/15,1=-17/30,2=1/20,3=7/30;2:0=1/40,1=1/3,2=-1/10;3:0=71/240,1=-1/15;4:0=-37/240;5:0=3/80;6:0=-1/240
Z4 6 489 ee12|e23|45|446|e|666|| 1 109208/243 1:0=2447/7680;2:0=-27/1280;3:0=-37/320;4:0=23/480;5:0=-1/160
Z4 6 490 ee12|e23|45|456|56|6|e| 6 313768/2187 1:1=11/2,2=2,3=-23/5,4=-1,5=27/20;2:1=-13/4,2=-9/8,3=23/12;3:1=1,2=1/4;4:1=-1/6
Z4 6 491 ee12|e23|45|456|e6|66|| 6 483400/2187 1:0=7,1=-26/15,2=-3/10,3=-83/30;2:0=-1313/360,1=19/10,2=1/20;3:0=47/48,1=-7/15;4:0=-25/144;5:0=1/48;6:0=-1/720
Z4 6 492 ee12|e23|45|466|55|6|e| 3 71512/243 1:0=-13/9,1=23/10,2=-11/20,3=-7/30;2:0=27/40,1=-7/6,2=1/4;3:0=-7/144,1=1/6;4:0=-9/80;5:0=7/144;6:0=-1/144
Z4 6 493 ee12|e23|45|466|56|e6|| 6 483400/2187 1:0=7,1=-91/15,2=-3/10,3=32/15;2:0=-1313/360,1=12/5,2=-1/5;3:0=47/48,1=-2/15;4:0=-25/144;5:0=1/48;6:0=-1/720
Z4 6 494 ee12|e23|45|466|e5|66|| 3 716240/729 1:0=46/45,1=-1/5,2=3/4,3=-19/20;2:0=-31/60,1=11/20,2=-21/40;3:0=11/36,1=-1/10;4:0=-1/8;5:0=1/36;6:0=-1/360
Z4 6 495 ee12|e23|45|666|e55|6|| 1 109208/243 1:0=-1127/7680,1=-11/60,2=1/20;2:0=689/3840,1=1/30;3:0=-83/640;4:0=49/960;5:0=-1/120
Z4 6 496 ee12|e23|45|e44|6|666|| 1 1689392/729 1:0=10057/11520,1=-1/2,2=1/16;2:0=-29/960,1=1/24;3:0=-103/480;4:0=19/240;5:0=-7/720
Z4 6 497 ee12|e23|45|e45|66|66|| 3/2 2308928/2187 1:0=-1609/180,1=61/10,2=-1/5,3=38/15;2:0=211/60,1=-103/30,2=1/5;3:0=-97/180,1=19/30;4:0=-1/20;5:0=7/180;6:0=-1/180
Z4 6 498 ee12|e23|45|e46|56|66|| 6 2005376/2187 1:0=-79/20,1=113/30,2=-3/5,3=23/15;2:0=-7/360,1=-21/20,2=7/20;3:0=19/30,1=-1/60;4:0=-37/180;5:0=1/30;6:0=-1/360
Z4 6 499 ee12|e23|45|e66|556|6|| 3/2 1677488/729 1:0=28/9,1=-2/15,2=-1,3=-53/30;2:0=-19/36,1=-1/6,2=1/5;3:0=1/12,1=2/15;4:0=-31/180;5:0=13/180;6:0=-1/90
Z4 6 500 ee12|e23|e4|445|6|666|| 1/2 210392/243 1:0=2789/2560;2:0=-61/128;3:0=31/384;4:0=-1/192
Z4 6 501 ee12|e23|e4|455|66|66|| 3/4 2549456/729 1:0=-23/640,1=-11/16,2=3/80;2:0=7/40,1=7/40;3:0=-13/64;4:0=13/160;5:0=-1/80
Z4 6 502 ee12|e23|e4|456|56|66|| 3/2 1126216/2187 1:0=-931/1920,1=-49/40,2=-3/40;2:0=91/160,1=7/20;3:0=-47/192;4:0=23/480;5:0=-1/240
Z4 6 503 ee12|e23|e4|555|666|6|| 1/6 210392/243 1:0=-5/768,1=1/12;2:0=-1/12;3:0=11/192;4:0=-1/96
Z4 6 504 ee12|e23|e4|556|566|6|| 3/2 1126216/2187 1:0=-575/192,1=7/12,2=3/20;2:0=237/160,1=-3/10;3:0=-19/48;4:0=3/40;5:0=-1/120
Z4 6 505 ee12|e33|344|5|56|66|e| 3/2 35080/81 1:0=4/15,1=-17/30,2=-3/20,3=-1/10;2:0=13/30,1=-1/10,2=1/20;3:0=-17/240,1=1/30;4:0=-43/240;5:0=5/48;6:0=-1/48
Z4 6 506 ee12|e33|344|5|66|e66|| 3/4 7629520/2187 1:0=-1/12,1=-4/15,2=-1/10,3=3/20;2:0=-2/15,1=11/60,2=7/40;3:0=-1/12,1=-2/15;4:0=-1/120;5:0=7/60;6:0=-1/24
Z4 6 507 ee12|e33|344|5|e6|666|| 1/2 470968/729 1:0=-249/2560,1=3/20,2=1/20;2:0=-811/3840,1=1/30;3:0=1/160;4:0=1/12;5:0=-11/480
Z4 6 508 ee12|e33|345|4|56|66|e| 3 786952/2187 1:0=-227/90;2:0=-101/180;3:0=211/240;4:0=-77/240;5:0=47/720;6:0=-1/144
Z4 6 509 ee12|e33|345|4|66|e66|| 3/2 4745776/2187 1:0=-17/30,1=-19/30,2=-1/10,3=-7/60;2:0=77/180,1=-19/60,2=-1/40;3:0=-7/90,1=7/30;4:0=-49/360;5:0=7/90;6:0=-1/72
Z4 6 510 ee12|e33|345|4|e6|666|| 1 470968/729 1:0=7369/7680;2:0=3767/11520;3:0=-1163/2880;4:0=169/1440;5:0=-19/1440
Z4 6 511 ee12|e33|345|6|556|6|e| 3/2 35080/81 1:0=79/45,1=-8/5,2=-3/10,3=-1;2:0=19/30,1=-7/10;3:0=-41/360,1=1/2;4:0=-79/360;5:0=11/120;6:0=-1/72
Z4 6 512 ee12|e33|345|6|e56|66|| 3 786952/2187 1:0=-227/90,1=4/5,2=1/10,3=17/30;2:0=-101/180,1=17/30,2=1/20;3:0=211/240,1=-7/15;4:0=-77/240;5:0=47/720;6:0=-1/144
Z4 6 513 ee12|e33|444|55|6|66|e| 1/4 4269584/729 1:0=661/3840,1=1/10,2=-17/80;2:0=191/1920,1=-17/120;3:0=73/960;4:0=11/160;5:0=-7/120
Z4 6 514 ee12|e33|444|56|5|66|e| 1/2 470968/729 1:0=81/2560,1=7/60,2=-1/20;2:0=-37/1280,1=-1/30;3:0=-27/640;4:0=77/960;5:0=-7/240
Z4 6 515 ee12|e33|444|e5|6|666|| 1/6 210392/243 1:0=7/256,1=-1/12;2:0=7/192;3:0=37/960;4:0=-11/480
Z4 6 516 ee12|e33|445|45|6|66|e| 3/2 786952/2187 1:0=-17/30,1=1/15,2=1/5,3=31/30;2:0=77/180,1=2/15,2=-1/10;3:0=-7/90,1=-1/15;4:0=-49/360;5:0=7/90;6:0=-1/72
Z4 6 517 ee12|e33|445|46|5|66|e| 3/2 35080/81 1:0=4/15,1=1/6,2=3/20,3=-7/30;2:0=13/30,1=1/10,2=-1/20;3:0=-17/240,1=-1/30;4:0=-43/240;5:0=5/48;6:0=-1/48
Z4 6 518 ee12|e33|445|46|6|e66|| 3/2 4585568/2187 1:0=-17/30,1=19/30,2=2/5,3=-7/12;2:0=77/180,1=1/60,2=-1/8;3:0=-7/90,1=1/6;4:0=-49/360;5:0=7/90;6:0=-1/72
Z4 6 519 ee12|e33|445|46|e|666|| 1/2 470968/729 1:0=-249/2560;2:0=-811/3840;3:0=1/160;4:0=1/12;5:0=-11/480
Z4 6 520 ee12|e33|445|55|66|6|e| 3/4 5192672/2187 1:0=11/30,1=-1/5,2=3/10;2:0=-7/45,1=1/5;3:0=-19/90;4:0=1/45;5:0=13/90;6:0=-1/18
Z4 6 521 ee12|e33|445|56|56|6|e| 3 786952/2187 1:0=-227/90,1=9/5,2=7/10,3=-32/15;2:0=-101/180,1=7/15,2=-1/10;3:0=211/240,1=-1/15;4:0=-77/240;5:0=47/720;6:0=-1/144
Z4 6 522 ee12|e33|445|56|66|e6|| 3/2 4745776/2187 1:0=-17/30,1=-1/2,2=3/10,3=19/20;2:0=77/180,1=-1/20,2=-9/40;3:0=-7/90,1=1/10;4:0=-49/360;5:0=7/90;6:0=-1/72
Z4 6 523 ee12|e33|445|56|e6|66|| 3/2 1233848/2187 1:0=19/30,1=-19/30,2=1/20,3=7/30;2:0=-13/180,1=1/30,2=1/20;3:0=-143/720,1=1/30;4:0=-59/720;5:0=19/144;6:0=-5/144
Z4 6 524 ee12|e33|445|66|55|6|e| 3/4 5211520/2187 1:0=-1393/2880,1=3/10,2=-3/20;2:0=-91/1440,1=-1/10;3:0=1/48;4:0=11/120;5:0=-2/45
Z4 6 525 ee12|e33|445|66|56|e6|| 3/2 1677488/729 1:0=221/180,1=-9/10,2=7/20,3=-5/4;2:0=119/360,1=7/30,2=-1/8;3:0=3/20,1=-1/12;4:0=-13/40;5:0=13/90;6:0=-1/36
Z4 6 526 ee12|e33|445|66|e5|66|| 3/4 12789904/2187 1:0=-23/60,1=-1/15,2=3/5,3=-3/20;2:0=-19/120,1=2/5,2=-7/40;3:0=-1/12,1=-7/60;4:0=-7/120;5:0=1/5;6:0=-1/12
Z4 6 527 ee12|e33|445|e4|6|666|| 1/2 210392/243 1:0=-1069/2560;2:0=-53/480;3:0=59/640;4:0=-11/960
Z4 6 528 ee12|e33|445|e5|66|66|| 3/4 2549456/729 1:0=31/640,1=27/80,2=-3/80;2:0=-79/320,1=-1/40;3:0=13/320;4:0=3/32;5:0=-3/80
Z4 6 529 ee12|e33|445|e6|56|66|| 3/2 1126216/2187 1:0=1103/960,1=1/60,2=-3/20;2:0=19/160,1=-1/10;3:0=-61/240;4:0=13/120;5:0=-1/40
Z4 6 530 ee12|e33|456|44|5|66|e| 3/2 1677488/729 1:0=221/180,1=-11/10,2=1/4,3=-7/60;2:0=119/360,1=1/6,2=-1/40;3:0=3/20,1=-1/60;4:0=-13/40;5:0=13/90;6:0=-1/36
Z4 6 531 ee12|e33|456|45|56|6|e| 3 697424/2187 1:1=-5/3,2=-3/4,3=23/30,4=1,5=-27/20;2:1=-7/12,2=-17/40,3=23/60;3:1=17/15,2=7/20;4:1=-13/30
Z4 6 532 ee12|e33|456|45|e6|66|| 3 786952/2187 1:0=-227/90,1=-1/5,2=1/5,3=83/30;2:0=-101/180,1=19/30,2=-1/20;3:0=211/240,1=-8/15;4:0=-77/240;5:0=47/720;6:0=-1/144
Z4 6 533 ee12|e33|456|e4|56|66|| 3/2 1126216/2187 1:0=19/1920,1=21/40,2=3/40;2:0=-7/192,1=1/20;3:0=-29/192;4:0=37/480;5:0=-1/80
Z4 6 534 ee12|e33|e34|5|566|66|| 3/2 5211520/2187 1:0=5509/5760,1=1/10,2=1/40;2:0=283/2880,1=1/60;3:0=-127/480;4:0=9/80;5:0=-7/360
Z4 6 535 ee12|e33|e44|45|6|666|| 1/4 4269584/729 1:0=-553/1280,1=5/12,2=-1/16;2:0=-199/1152,1=-1/24;3:0=-317/2880;4:0=223/1440;5:0=-13/360
Z4 6 536 ee12|e33|e44|55|66|66|| 3/16 144826592/2187 1:0=1/6,1=1/3,2=1/2,3=-1;2:0=1/6,1=1/3,2=-1/2;3:0=1/6,1=-1/3;4:0=1/6;5:0=1/6;6:0=-1/6
Z4 6 537 ee12|e33|e44|56|56|66|| 3/8 12789904/2187 1:0=-163/90,1=-1/15,2=3/5,3=53/30;2:0=-19/60,1=2/5,2=-1/20;3:0=-1/45,1=-1/30;4:0=-7/36;5:0=1/5;6:0=-1/18
Z4 6 538 ee12|e33|e45|44|6|666|| 1/2 4269584/729 1:0=-553/1280,1=5/12,2=-1/16;2:0=-199/1152,1=-1/24;3:0=-317/2880;4:0=223/1440;5:0=-13/360
Z4 6 539 ee12|e33|e45|45|66|66|| 3/4 5192672/2187 1:0=241/60,1=-53/30,2=-1/5,3=-38/15;2:0=67/180,1=-19/30,2=1/10;3:0=-121/180,1=17/30;4:0=1/36;5:0=19/180;6:0=-1/36
Z4 6 540 ee12|e33|e45|46|56|66|| 3 1677488/729 1:0=239/90,1=-8/5,2=-1/10,3=-23/15;2:0=-77/360,1=11/60,2=1/10;3:0=19/30,1=-11/60;4:0=-2/5;5:0=19/180;6:0=-1/72
Z4 6 541 ee12|e33|e45|66|556|6|| 3/4 12789904/2187 1:0=-163/90,1=-1/15,2=3/5,3=53/30;2:0=-19/60,1=2/5,2=-1/20;3:0=-1/45,1=-1/30;4:0=-7/36;5:0=1/5;6:0=-1/18
Z4 6 542 ee12|e34|334|5|56|66|e| 3 483400/2187 1:0=-11/15,1=-23/15,2=2/5,3=-17/30;2:0=1/40,1=4/15,2=-1/20;3:0=71/240,1=-1/30;4:0=-37/240;5:0=3/80;6:0=-1/240
Z4 6 543 ee12|e34|334|5|66|e66|| 3/2 716240/729 1:0=5/12,1=-17/30,2=-3/20,3=-89/60;2:0=-7/30,1=11/20,2=1/8;3:0=7/60,1=-1/6;4:0=-13/120;5:0=1/20;6:0=-1/120
Z4 6 544 ee12|e34|334|5|e6|666|| 1 109208/243 1:0=2447/7680,1=2/3,2=-1/8;2:0=-27/1280,1=-1/12;3:0=-37/320;4:0=23/480;5:0=-1/160
Z4 6 545 ee12|e34|335|4|56|66|e| 3 626744/2187 1:0=-11/15,1=-47/30,2=13/20,3=-7/15;2:0=1/40,1=-4/15,2=1/20;3:0=71/240,1=1/30;4:0=-37/240;5:0=3/80;6:0=-1/240
Z4 6 546 ee12|e34|335|4|66|e66|| 3/2 1576304/729 1:0=5/12,1=-19/30,2=3/20,3=-77/60;2:0=-7/30,1=3/20,2=13/40;3:0=7/60,1=-1/30;4:0=-13/120;5:0=1/20;6:0=-1/120
Z4 6 547 ee12|e34|335|4|e6|666|| 1 109208/243 1:0=2447/7680,1=41/60,2=-7/40;2:0=-27/1280,1=1/12;3:0=-37/320;4:0=23/480;5:0=-1/160
Z4 6 548 ee12|e34|335|5|566|6|e| 3 71512/243 1:0=4/5,1=-3/2,2=3/20,3=-1;2:0=-5/12,1=1/10;3:0=11/40;4:0=-7/40;5:0=7/120;6:0=-1/120
Z4 6 549 ee12|e34|335|5|666|e6|| 1 109208/243 1:0=-1127/7680,1=13/20,2=-3/40;2:0=689/3840,1=-1/20;3:0=-83/640;4:0=49/960;5:0=-1/120
Z4 6 550 ee12|e34|335|5|e66|66|| 3/2 1677488/729 1:0=2/3,1=-1/5,2=-3/20,3=-33/20;2:0=-1/120,1=2/5,2=-3/40;3:0=1/60,1=-1/20;4:0=-17/120;5:0=1/12;6:0=-1/60
Z4 6 551 ee12|e34|335|6|556|6|e| 3 483400/2187 1:0=-11/15,1=-13/15,2=4/5,3=-13/30;2:0=1/40,1=1/3,2=-1/4;3:0=71/240,1=-1/6;4:0=-37/240;5:0=3/80;6:0=-1/240
Z4 6 552 ee12|e34|335|6|566|e6|| 3 626744/2187 1:0=-11/15,1=-39/10,2=3/4,3=11/3;2:0=1/40,1=4/5,2=-3/20;3:0=71/240,1=-1/10;4:0=-37/240;5:0=3/80;6:0=-1/240
Z4 6 553 ee12|e34|335|6|e56|66|| 3 71512/243 1:0=-13/9,1=11/10,2=-1/20,3=-7/15;2:0=27/40,1=-5/6,2=1/5;3:0=-7/144,1=2/15;4:0=-9/80;5:0=7/144;6:0=-1/144
Z4 6 554 ee12|e34|335|e|566|66|| 3/2 2344640/2187 1:0=929/960,1=7/30,2=1/20;2:0=-541/2880,1=-1/15;3:0=-19/160;4:0=53/720;5:0=-1/72
Z4 6 555 ee12|e34|345|45|6|66|e| 6 393872/2187 1:1=16/5,2=3/20,3=-31/15,4=4/3,5=53/60;2:1=-9/4,2=3/40,3=-7/60;3:1=4/5,2=-3/20;4:1=-1/10
Z4 6 556 ee12|e34|345|46|6|e66|| 3 179072/729 1:1=16/5,2=3/20,3=-2/5,4=7/4,5=-23/20;2:1=-9/4,2=3/40,3=-19/20;3:1=4/5,2=-3/20;4:1=-1/10
Z4 6 557 ee12|e34|345|55|66|6|e| 3 483400/2187 1:0=-11/15,1=6/5,2=3/5,3=-1;2:0=1/40,1=1/5,2=-3/10;3:0=71/240,1=-1/5;4:0=-37/240;5:0=3/80;6:0=-1/240
Z4 6 558 ee12|e34|345|56|56|6|e| 6 188900/2187 1:3=16/3,4=10/3,5=-28/15,6=-51/20,7=-7/10;2:3=-25/6,4=-25/12,5=7/6;3:3=5/3
Z4 6 559 ee12|e34|345|56|66|e6|| 6 393872/2187 1:1=16/5,2=3/20,3=-106/15,4=1/12,5=179/60;2:1=-9/4,2=3/40,3=143/60;3:1=4/5,2=-3/20;4:1=-1/10
Z4 6 560 ee12|e34|345|e4|6|666|| 2 109208/243 1:0=-64327/23040,1=1,2=-1/8;2:0=1133/768,1=-1/12;3:0=-71/192;4:0=5/96;5:0=-1/288
Z4 6 561 ee12|e34|345|e5|66|66|| 3 716240/729 1:0=46/45,1=8/5,2=17/20,3=-41/12;2:0=-31/60,1=37/60,2=-5/8;3:0=11/36,1=-1/6;4:0=-1/8;5:0=1/36;6:0=-1/360
Z4 6 562 ee12|e34|345|e6|56|66|| 6 483400/2187 1:0=7,1=-2,3=-11/3;2:0=-1313/360,1=21/10;3:0=47/48,1=-1/2;4:0=-25/144;5:0=1/48;6:0=-1/720
Z4 6 563 ee12|e34|355|44|6|66|e| 3/2 2165584/2187 1:0=-1/20,1=-1/30,2=-7/10,3=17/15;2:0=-1/24,1=1/12,2=1/4;3:0=-1/15,1=-1/12;4:0=-1/12;5:0=1/10;6:0=-1/40
Z4 6 564 ee12|e34|355|45|66|6|e| 3 626744/2187 1:0=-11/15,1=-7/10,2=21/20,3=13/10;2:0=1/40;3:0=71/240;4:0=-37/240;5:0=3/80;6:0=-1/240
Z4 6 565 ee12|e34|355|46|56|6|e| 6 393872/2187 1:1=16/5,2=3/20,3=-31/15,4=4/3,5=-187/60;2:1=-9/4,2=3/40,3=-7/60;3:1=4/5,2=-3/20;4:1=-1/10
Z4 6 566 ee12|e34|355|46|66|e6|| 3 71512/243 1:0=7/30,1=-7/10,2=-9/20,3=7/10;2:0=17/45,1=-1/5;3:0=47/240;4:0=-161/720;5:0=17/240;6:0=-7/720
Z4 6 567 ee12|e34|355|46|e6|66|| 3 716240/729 1:0=46/45,1=-14/5,2=33/20,3=59/60;2:0=-31/60,1=-1/20,2=-9/40;3:0=11/36,1=1/10;4:0=-1/8;5:0=1/36;6:0=-1/360
Z4 6 568 ee12|e34|355|56|566||e| 3 483400/2187 1:0=-11/15,1=-2/3,2=4/5,3=6/5;2:0=1/40,1=8/15,2=-1/10;3:0=71/240,1=-1/15;4:0=-37/240;5:0=3/80;6:0=-1/240
Z4 6 569 ee12|e34|355|56|666|e|| 1 470968/729 1:0=-4267/23040;2:0=35/256;3:0=-389/1920;4:0=101/960;5:0=-13/720
Z4 6 570 ee12|e34|355|56|e66|6|| 3 2005376/2187 1:0=-73/30,1=11/10,2=3/5,3=19/60;2:0=97/360,1=2/5,2=-3/40;3:0=9/20,1=-1/20;4:0=-79/360;5:0=1/20;6:0=-1/180
Z4 6 571 ee12|e34|355|66|556||e| 3/2 716240/729 1:0=5/12,1=-19/30,2=3/20,3=43/60;2:0=-7/30,1=3/4,2=1/40;3:0=7/60,1=-7/30;4:0=-13/120;5:0=1/20;6:0=-1/120
Z4 6 572 ee12|e34|355|66|566|e|| 3/2 2165584/2187 1:0=301/180,1=1,2=-6/5,3=-33/20;2:1=-13/20,2=21/40;3:0=-14/45,1=1/10;4:0=-1/120;5:0=7/90;6:0=-7/360
Z4 6 573 ee12|e34|355|66|e56|6|| 3 615056/729 1:0=46/45,1=-19/5,2=19/20,3=167/60;2:0=-31/60,1=77/60,2=-17/40;3:0=11/36,1=-1/30;4:0=-1/8;5:0=1/36;6:0=-1/360
Z4 6 574 ee12|e34|355|e4|66|66|| 3/2 2537552/729 1:0=5/12,1=5/6,2=3/20,3=-31/20;2:0=-7/30,1=3/20,2=1/8;3:0=7/60,1=-1/6;4:0=-13/120;5:0=1/20;6:0=-1/120
Z4 6 575 ee12|e34|355|e5|666|6|| 1 109208/243 1:0=-1127/7680,1=1/3,2=-1/8;2:0=689/3840,1=-1/12;3:0=-83/640;4:0=49/960;5:0=-1/120
Z4 6 576 ee12|e34|355|e6|566|6|| 3 786952/2187 1:0=-11/15,1=-47/30,2=13/20,3=28/15;2:0=1/40,1=11/15,2=-1/4;3:0=71/240,1=-1/6;4:0=-37/240;5:0=3/80;6:0=-1/240
Z4 6 577 ee12|e34|356|44|5|66|e| 3 71512/243 1:0=-23/15,1=17/10,2=-9/20,3=17/30;2:0=77/120,1=-3/10,2=1/20;3:0=7/80,1=1/30;4:0=-47/240;5:0=19/240;6:0=-1/80
Z4 6 578 ee12|e34|356|45|56|6|e| 12 89668/729 1:3=16/3,4=10/3,5=-4/15,6=-761/120,7=-1/10;2:3=-25/6,4=-25/12,5=1/6;3:3=5/3
Z4 6 579 ee12|e34|356|45|66|e6|| 6 179072/729 1:1=16/5,2=3/20,3=-27/5,4=1/2,5=27/20;2:1=-9/4,2=3/40,3=31/20;3:1=4/5,2=-3/20;4:1=-1/10
Z4 6 580 ee12|e34|356|45|e6|66|| 6 483400/2187 1:0=7,1=-119/15,2=3/10,3=58/15;2:0=-1313/360,1=21/10,2=1/5;3:0=47/48,1=-11/30;4:0=-25/144;5:0=1/48;6:0=-1/720
Z4 6 581 ee12|e34|356|55|566||e| 3 626744/2187 1:0=-11/15,1=-11/6,2=11/20,3=73/30;2:0=1/40,1=2/3,2=-1/5;3:0=71/240,1=-2/15;4:0=-37/240;5:0=3/80;6:0=-1/240
Z4 6 582 ee12|e34|356|55|666|e|| 1 109208/243 1:0=-1127/7680;2:0=689/3840;3:0=-83/640;4:0=49/960;5:0=-1/120
Z4 6 583 ee12|e34|356|55|e66|6|| 3 2005376/2187 1:0=-73/30,1=-1/6,2=3/10,3=127/60;2:0=97/360,1=2/5,2=-11/40;3:0=9/20,1=-11/60;4:0=-79/360;5:0=1/20;6:0=-1/180
Z4 6 584 ee12|e34|356|56|556||e| 6 393872/2187 1:1=16/5,2=3/20,3=-106/15,4=1/12,5=179/60;2:1=-9/4,2=3/40,3=143/60;3:1=4/5,2=-3/20;4:1=-1/10
Z4 6 585 ee12|e34|356|56|e56|6|| 6 313768/2187 1:1=11/2,2=2,3=-23/5,4=-1,5=-53/20;2:1=-13/4,2=-9/8,3=23/12;3:1=1,2=1/4;4:1=-1/6
Z4 6 586 ee12|e34|356|e4|56|66|| 3 786952/2187 1:0=-184/45,1=46/15,2=7/5,3=8/15;2:0=211/180,1=-28/15,2=-1/4;3:0=23/120,1=1/3;4:0=-53/360;5:0=11/360;6:0=-1/360
Z4 6 587 ee12|e34|356|e5|566|6|| 6 483400/2187 1:0=7,1=-19/3,3=17/30;2:0=-1313/360,1=13/5,2=-1/4;3:0=47/48,1=-1/6;4:0=-25/144;5:0=1/48;6:0=-1/720
Z4 6 588 ee12|e34|555|446|6|6|e| 1/2 470968/729 1:0=-1529/11520,1=-3/10,2=3/40;2:0=-11/640,1=1/20;3:0=-277/2880;4:0=113/1440;5:0=-7/360
Z4 6 589 ee12|e34|555|456|66||e| 1 109208/243 1:0=2767/23040;2:0=155/768;3:0=-949/5760;4:0=11/192;5:0=-7/720
Z4 6 590 ee12|e34|555|e46|66|6|| 1 109208/243 1:0=2767/23040,1=1/2,2=-1/8;2:0=155/768,1=-1/12;3:0=-949/5760;4:0=11/192;5:0=-7/720
Z4 6 591 ee12|e34|555|e56|666||| 1/3 210392/243 1:0=-1/32;2:0=-41/384;3:0=7/96;4:0=-1/72
Z4 6 592 ee12|e34|555|e66|566||| 1/2 1689392/729 1:0=319/3840,1=-1/6,2=1/16;2:0=-101/1152,1=1/24;3:0=-13/960;4:0=17/288;5:0=-7/360
Z4 6 593 ee12|e34|556|445|6|6|e| 3 71512/243 1:0=-23/15,1=13/10,2=-3/20,3=2/3;2:0=77/120,1=-1/10;3:0=7/80;4:0=-47/240;5:0=19/240;6:0=-1/80
Z4 6 594 ee12|e34|556|446|6|e6|| 3/2 1233848/2187 1:0=-34/45,1=1,3=1;2:0=-23/180;3:0=11/60;4:0=-23/90;5:0=5/36;6:0=-1/36
Z4 6 595 ee12|e34|556|455|66||e| 3/2 1576304/729 1:0=5/12,1=-7/10,2=9/20,3=1/4;2:0=-7/30,1=7/20,2=9/40;3:0=7/60,1=-1/10;4:0=-13/120;5:0=1/20;6:0=-1/120
Z4 6 596 ee12|e34|556|456|56||e| 3 179072/729 1:1=16/5,2=3/20,3=-2/5,4=7/4,5=-103/20;2:1=-9/4,2=3/40,3=-19/20;3:1=4/5,2=-3/20;4:1=-1/10
Z4 6 597 ee12|e34|556|456|66|e|| 3 71512/243 1:0=7/30,1=13/10,2=-9/20,3=-23/10;2:0=17/45,1=-1/5;3:0=47/240;4:0=-161/720;5:0=17/240;6:0=-7/720
Z4 6 598 ee12|e34|556|e44|6|66|| 3/2 2344640/2187 1:0=-79/384,1=1/30,2=-1/40;2:0=101/2880,1=-1/60;3:0=-47/480;4:0=59/720;5:0=-1/45
Z4 6 599 ee12|e34|556|e45|66|6|| 3 786952/2187 1:0=-11/15,1=-13/30,2=23/20,3=-4/15;2:0=1/40,1=1/15,2=-1/20;3:0=71/240,1=-1/30;4:0=-37/240;5:0=3/80;6:0=-1/240
Z4 6 600 ee12|e34|556|e46|56|6|| 6 483400/2187 1:0=7,1=-82/15,2=9/10,3=-107/30;2:0=-1313/360,1=3/5,2=-1/20;3:0=47/48,1=-1/30;4:0=-25/144;5:0=1/48;6:0=-1/720
Z4 6 601 ee12|e34|556|e55|666||| 1/2 1689392/729 1:0=-221/768,1=1/20,2=9/80;2:0=-7/640,1=-1/8;3:0=-19/960;4:0=29/480;5:0=-1/60
Z4 6 602 ee12|e34|556|e56|566||| 3 483400/2187 1:0=46/45,1=-12/5,2=9/10,3=7/6;2:0=-31/60,1=6/5,2=-3/10;3:0=11/36,1=-1/5;4:0=-1/8;5:0=1/36;6:0=-1/360
Z4 6 603 ee12|e34|556|e66|556||| 3/2 2308928/2187 1:0=-61/90,1=-2/5,2=1/5,3=31/15;2:0=11/30,1=7/30,2=-1/20;3:0=-11/180,1=-1/30;4:0=-1/10;5:0=11/180;6:0=-1/90
Z4 6 604 ee12|e34|e34|45|6|666|| 1/2 470968/729 1:0=-599/1280,1=-13/12,2=1/8;2:0=1439/1152,1=1/12;3:0=-149/288;4:0=13/144;5:0=-1/144
Z4 6 605 ee12|e34|e34|55|66|66|| 3/8 7629520/2187 1:0=-19/30,1=23/15,2=-11/5,3=11/10;2:0=2/3,1=-47/30,2=23/20;3:0=-13/30,1=4/15;4:0=1/60;5:0=1/15;6:0=-1/60
Z4 6 606 ee12|e34|e34|56|56|66|| 3/4 35080/81 1:0=-386/45,1=16/3,3=37/15;2:0=23/6,1=-19/5,2=-1/5;3:0=-61/180,1=13/15;4:0=-29/180;5:0=1/20;6:0=-1/180
Z4 6 607 ee12|e34|e35|44|6|666|| 1 470968/729 1:0=59/96,1=-3/4,2=1/8;2:0=-13/48,1=1/12;3:0=-119/1920;4:0=71/960;5:0=-7/480
Z4 6 608 ee12|e34|e35|45|66|66|| 3/2 4745776/2187 1:0=-34/15,1=-4/15,2=-1/5,3=19/6;2:0=73/90,1=-19/30,2=-7/20;3:0=-1/90,1=4/15;4:0=-23/180;5:0=2/45;6:0=-1/180
Z4 6 609 ee12|e34|e35|46|56|66|| 6 786952/2187 1:0=14/45,1=3/5,2=-11/10,3=37/30;2:0=-467/180,1=19/15,2=1/5;3:0=47/40,1=-11/30;4:0=-31/120;5:0=13/360;6:0=-1/360
Z4 6 610 ee12|e34|e35|66|556|6|| 3/2 35080/81 1:0=-14/3,1=17/3,2=-9/10,3=-6/5;2:0=121/60,1=-17/10,2=1/4;3:0=-23/120,1=1/6;4:0=-17/120;5:0=7/120;6:0=-1/120
Z4 6 611 ee12|e34|e56|445|6|66|| 3/4 1233848/2187 1:0=1,1=1/30,2=-1/4,3=-1/10;2:0=1/90,1=-1/6,2=1/20;3:0=-1/9,1=1/30;4:0=-13/90;5:0=1/9;6:0=-1/45
Z4 6 612 ee12|e34|e56|455|66|6|| 3/4 4585568/2187 1:0=-34/15,1=56/15,2=-1/5,3=-17/6;2:0=73/90,1=-19/30,2=-7/20;3:0=-1/90,1=4/15;4:0=-23/180;5:0=2/45;6:0=-1/180
Z4 6 613 ee12|e34|e56|456|56|6|| 3/2 697424/2187 1:1=-5/3,2=3/5,3=-32/15,4=-3/4,5=19/5;2:1=-11/6,2=-5/4,3=4/3;3:1=4/3,2=1/2;4:1=-1/3
Z4 6 614 ee12|e34|e56|555|666||| 1/12 210392/243 1:0=-5/768;2:0=-1/12;3:0=11/192;4:0=-1/96
Z4 6 615 ee12|e34|e56|556|566||| 3/4 786952/2187 1:0=-34/15,1=76/15,2=-2/5,3=-97/30;2:0=73/90,1=-7/15,2=-1/10;3:0=-1/90,1=-1/15;4:0=-23/180;5:0=2/45;6:0=-1/180
Z4 6 616 ee12|ee3|334|5|566|66|| 3/8 1849600/729 1:0=677/720,1=1/30;2:0=-83/240;3:0=11/180;4:0=-1/180
Z4 6 617 ee12|ee3|344|45|6|666|| 1/2 1849600/729 1:0=31/160,1=1/24;2:0=-103/480;3:0=19/240;4:0=-7/720
Z4 6 618 ee12|ee3|344|55|66|66|| 3/16 56815360/2187 1:0=-103/480,1=1/10,2=1/5;2:0=-1/30,1=-1/15;3:0=-1/30;4:0=1/10;5:0=-1/30
Z4 6 619 ee12|ee3|344|56|56|66|| 3/4 5211520/2187 1:0=-11/2880,1=-53/120,2=1/8;2:0=1/12,1=2/15;3:0=-31/180;4:0=13/180;5:0=-1/90
Z4 6 620 ee12|ee3|345|45|66|66|| 3/8 5211520/2187 1:0=2293/960,1=-7/3,2=1/20;2:0=-97/180,1=19/30;3:0=-1/20;4:0=7/180;5:0=-1/180
Z4 6 621 ee12|ee3|345|46|56|66|| 3/2 2344640/2187 1:0=-2401/5760,1=-11/20,2=1/8;2:0=19/30,1=-1/60;3:0=-37/180;4:0=1/30;5:0=-1/360
Z4 6 622 ee12|ee3|444|556|6|66|| 1/4 1849600/729 1:0=-5/144,1=-1/24;2:0=-1/32;3:0=19/360;4:0=-13/720
Z4 6 623 ee12|ee3|445|446||666|| 1/8 1849600/729 1:0=-17/60,1=-3/40;2:0=-7/160;3:0=3/40;4:0=-1/80
Z4 6 624 ee12|ee3|445|456|6|66|| 3/2 2344640/2187 1:0=-8369/5760,1=43/60,2=3/40;2:0=109/180,1=-1/4;3:0=-19/90;4:0=11/180;5:0=-1/120
Z4 6 625 ee12|ee3|445|466|5|66|| 3/4 5211520/2187 1:0=-9/128,1=13/120,2=-1/5;2:0=31/180,1=1/60;3:0=-1/5;4:0=17/180;5:0=-7/360
Z4 6 626 ee12|ee3|445|566|56|6|| 3/4 2344640/2187 1:0=-61/36,1=37/30,2=-1/5;2:0=13/12,1=-2/15;3:0=-67/180;4:0=1/12;5:0=-1/90
Z4 6 627 ee12|ee3|456|456|56|6|| 1/2 247520/729 1:1=-19/20,2=-6/5,3=1/5;2:1=1,2=1/2;3:1=-1/3"""


if __name__ == "__main__":
    main()
