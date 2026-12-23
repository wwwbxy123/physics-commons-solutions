#!/usr/bin/env python3
"""Rigorous verifier for PC-90658: upper bound on the 3D Brownian intersection
exponent xi_3(1, 1).

Uses exact Python integer / Fraction arithmetic, python-flint arb ball
arithmetic, and a standalone C++17 FE_UPWARD directed-rounding interval + Jet3
verifier (verify_pde.cpp + iv.hpp) compiled into a temporary directory.

Zero `assert` statements and zero `float` literals or `float()` calls in this
file; safe under `python3 -I -B -O`. Leaves the release directory untouched.
"""

import argparse
from fractions import Fraction
import hashlib
import math
import os
import re
import subprocess
import sys
import tempfile
import time

import flint
from flint import arb, arb_poly, fmpq

INT_RE = re.compile(r"^(?:0|-?[1-9][0-9]*)$")
HEXF_RE = re.compile(r"^([+-]?)0x([0-9a-fA-F]+)(?:\.([0-9a-fA-F]*))?[pP]([+-]?[0-9]+)$")
INT53_LIM = (1 << 53) - 1
R_ND = 256
R_NC = 256
R_LCUT = 60
R_SHIFT = 50
N_Z0_INT = 1024
M_1D = 512
E_MIN = Fraction(2, 1)
E_MAX = Fraction(30, 1)
E_STEPS = 1120  # step = 28 / 1120 = 1/40

Z0_BETAS_BASE = [
    Fraction(0, 1),
    Fraction(1, 4),
    Fraction(1, 2),
    Fraction(1, 1),
    Fraction(2, 1),
    Fraction(4, 1),
    Fraction(8, 1),
    Fraction(15, 1),
    Fraction(25, 1),
    Fraction(40, 1),
    Fraction(65, 1),
    Fraction(100, 1),
    Fraction(160, 1),
    Fraction(250, 1),
    Fraction(400, 1),
]


class VerificationError(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise VerificationError(msg)


def q_to_arb(q):
    return arb(fmpq(q.numerator, q.denominator))


def parse_hex_float_exact(tok):
    """Parse a C99 %a hexadecimal floating-point token into an exact Fraction."""
    m = HEXF_RE.match(tok)
    require(m is not None, f"invalid hex float token: {tok!r}")
    sign_s, int_s, frac_s, exp_s = m.groups()
    frac_s = frac_s or ""
    digits = int_s + frac_s
    mant = int(digits, 16)
    exp2 = int(exp_s, 10) - 4 * len(frac_s)
    if sign_s == "-":
        mant = -mant
    if mant == 0:
        return Fraction(0, 1)
    if exp2 >= 0:
        return Fraction(mant << exp2, 1)
    return Fraction(mant, 1 << (-exp2))


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def arb_ceil_int(x):
    """Return an exact Python int k >= x (for finite arb x), verified by arb(k) >= x."""
    require(x.is_finite(), "non-finite arb in arb_ceil_int")
    xu = x.upper()
    c = xu.ceil()
    u = c.unique_fmpz()
    if u is not None:
        k = int(u)
    else:
        cu = c.upper().ceil().unique_fmpz()
        require(cu is not None, f"cannot extract integer ceiling of {x}")
        k = int(cu)
    while not (arb(k) >= x):
        k += 1
    while arb(k - 1) >= x:
        k -= 1
    return k


def arb_floor_int(x):
    """Return an exact Python int k <= x (for finite arb x), verified by arb(k) <= x."""
    return -arb_ceil_int(-x)


def is_pow2(n):
    return n > 0 and (n & (n - 1)) == 0


def parse_cert(path):
    require(os.path.isfile(path), f"certificate not found: {path}")
    toks = []
    with open(path, "r", encoding="ascii") as f:
        for raw in f:
            line = raw.rstrip("\r\n")
            s = line.lstrip(" \t")
            if not s or s.startswith("#"):
                continue
            toks.extend(line.split())
    pos = 0

    def next_str():
        nonlocal pos
        require(pos < len(toks), "unexpected EOF in certificate")
        t = toks[pos]
        pos += 1
        return t

    def expect(kw):
        t = next_str()
        require(t == kw, f"expected {kw!r}, got {t!r}")

    def next_i53():
        t = next_str()
        require(INT_RE.match(t) is not None, f"invalid integer token {t!r}")
        v = int(t, 10)
        require(-INT53_LIM <= v <= INT53_LIM, f"integer outside int53: {v}")
        return v

    def next_int(lo, hi):
        v = next_i53()
        require(lo <= v <= hi, f"integer {v} outside [{lo}, {hi}]")
        return v

    def next_rat():
        p = next_i53()
        q = next_i53()
        require(q > 0, f"nonpositive denominator {q}")
        return Fraction(p, q), (p, q)

    def read_sol(expect_wh):
        expect("SOL")
        wh = next_str()
        require(wh == expect_wh, f"expected SOL {expect_wh}, got {wh}")
        za, (_, za_q) = next_rat()
        zb, (_, zb_q) = next_rat()
        require(is_pow2(za_q) and za_q <= 1024 and is_pow2(zb_q) and zb_q <= 1024,
                "z0 endpoints must be dyadic with denom <= 1024")
        require(za < zb, f"z0_a >= z0_b: {za} >= {zb}")
        gw, _ = next_rat()
        sg, _ = next_rat()
        require(gw >= 0, "negative g_wkb")
        L_F = next_int(0, 3)
        sh_m = next_int(0, 900)
        sh_l = next_int(0, 900)
        kz_l, f0m, f1m, f0o, f1o = [], [], [], [], []
        for l in range(L_F + 1):
            expect("FL")
            next_int(l, l)
            kz = next_int(0, 12)
            kz_l.append(kz)
            nm = kz + 2
            f0m.append([next_i53() for _ in range(nm)])
            f1m.append([next_i53() for _ in range(nm)])
            if l <= 1:
                f0o.append([next_i53(), next_i53()])
                f1o.append([next_i53(), next_i53()])
            else:
                f0o.append([])
                f1o.append([])
        expect("CUSPS")
        m = next_int(1, 16)
        bs, As, Bs, Cs = [], [], [], []
        for _ in range(m):
            bq, _ = next_rat()
            require(bq > 0, "nonpositive cusp b")
            bs.append(bq)
            As.append([next_i53(), next_i53(), next_i53()])
            Bs.append([next_i53(), next_i53()])
            Cs.append([next_i53(), next_i53()])
        expect("PLUMMER")
        np_ = next_int(0, 32)
        pls = []
        for _ in range(np_):
            kd = next_int(0, 2)
            aq, _ = next_rat()
            require(aq > 0, "nonpositive Plummer a")
            cL = next_i53()
            cR = next_i53()
            require(cL >= 0 and cR >= 0, "negative Plummer coefficient")
            pls.append((kd, aq, cL, cR))
        return {
            "which": wh, "z0_a": za, "z0_b": zb, "g_wkb": gw, "s_g": sg,
            "L_F": L_F, "sh_m": sh_m, "sh_l": sh_l, "kz_l": kz_l,
            "f0m": f0m, "f1m": f1m, "f0o": f0o, "f1o": f1o,
            "b": bs, "A": As, "B": Bs, "C": Cs, "pl": pls,
        }

    expect("PC90658_CERT_V1")
    expect("H")
    H = next_int(2, 2)
    expect("LAM_G")
    lamG, lamG_raw = next_rat()
    require(Fraction(0) < lamG <= Fraction(1, 4), f"lam_G out of (0, 1/4]: {lamG}")
    expect("S_EXP")
    s_exp, _ = next_rat()
    require(s_exp > 2, f"s_exp must be > 2, got {s_exp}")
    expect("XI_CLAIM")
    xi_claim, _ = next_rat()
    require(Fraction(0) < xi_claim < Fraction(1), f"xi_claim out of (0, 1): {xi_claim}")
    expect("GAMMA_MAX")
    gamma_max = next_int(1, 100000)
    expect("NPTS")
    npts = next_int(1, 100)
    pts = []
    for _ in range(npts):
        expect("POINT")
        aq, _ = next_rat()
        bq, _ = next_rat()
        require(aq > 0 and bq >= 0, f"invalid (alpha, beta)=({aq}, {bq})")
        nseg = next_int(1, 128)
        sv, sw = [], []
        for k in range(nseg):
            v = read_sol("v")
            w = read_sol("w")
            require(v["z0_a"] == w["z0_a"] and v["z0_b"] == w["z0_b"], "v/w z0 mismatch")
            if k == 0:
                require(v["z0_a"] == 0, "z0 partition must start at 0")
            else:
                require(v["z0_a"] == sv[-1]["z0_b"], "z0 partition gap or overlap")
            if k == nseg - 1:
                require(v["z0_b"] == 2, "z0 partition must end at 2")
            sv.append(v)
            sw.append(w)
        pts.append({"alpha": aq, "beta": bq, "v": sv, "w": sw})
    expect("END")
    require(pos == len(toks), "trailing tokens after END")
    return {
        "H": H, "lamG": lamG, "lamG_raw": lamG_raw, "s_exp": s_exp,
        "xi_claim": xi_claim, "gamma_max": gamma_max, "pts": pts,
    }


def check_iv_constants(iv_path):
    """Check all hardcoded constants and Taylor remainder bounds in iv.hpp."""
    old_prec = flint.ctx.prec
    flint.ctx.prec = 256
    try:
        with open(iv_path, "r", encoding="ascii") as f:
            src = f.read()
        require("0x1.62e42fefa39efp-1" in src and "0x1.62e42fefa39f0p-1" in src,
                "LN2 hex literals missing from iv.hpp")
        ln2_lo = q_to_arb(parse_hex_float_exact("0x1.62e42fefa39efp-1"))
        ln2_hi = q_to_arb(parse_hex_float_exact("0x1.62e42fefa39f0p-1"))
        ln2 = arb(2).log()
        require(ln2_lo < ln2 and ln2 < ln2_hi, "LN2 enclosure invalid")
        # e^{1/2} < 2 (and cosh(1/2) < e^{1/2} < 2)
        require((arb(1) / 2).exp() < 2, "exp(1/2) < 2 failed")
        # H = 2 < pi / sqrt(2)  <=>  8 < pi^2
        pi = arb.pi()
        require(pi * pi > 8, "pi^2 > 8 failed")
        # Exact integer Taylor-remainder bounds in iv.hpp:
        # exp: r in [0, 3/4], t = r/4 in [0, 3/16], deg 12, exp(3/16) < exp(1/2) < 2:
        #   2 * (3/16)^13 / 13! < 2^-62
        require(2 * (3 ** 13) * (1 << 62) < (1 << 52) * math.factorial(13), "exp remainder bound failed")
        require(2 * (1 << 63) < (1 << 16) * math.factorial(17), "sinh remainder bound failed")
        require((1 << 61) < math.factorial(20), "cos remainder bound failed")
        require((1 << 61) < math.factorial(21), "sin remainder bound failed")
        require((1 << 62) < 296 * (9 ** 17), "asinh remainder bound failed")
        # Verify every hardcoded reciprocal bracket `{lo, hi},  // 1/d` in iv.hpp!
        rec_re = re.compile(r"\{(0x[0-9a-fA-F.pP+-]+),\s*(0x[0-9a-fA-F.pP+-]+)\},\s*//\s*1/([0-9]+)")
        matches = rec_re.findall(src)
        expected_denoms = (
            list(range(1, 13))
            + [2 * j * (2 * j + 1) for j in range(1, 10)]
            + [(2 * j - 1) * 2 * j for j in range(1, 10)]
            + [2 * k + 1 for k in range(18)]
        )
        require(len(matches) == len(expected_denoms),
                f"expected {len(expected_denoms)} reciprocal brackets in iv.hpp, found {len(matches)}")
        for (los, his, ds), exp_d in zip(matches, expected_denoms):
            d = int(ds, 10)
            require(d == exp_d, f"reciprocal table denom mismatch: {d} vs {exp_d}")
            lo_q = parse_hex_float_exact(los)
            hi_q = parse_hex_float_exact(his)
            target = Fraction(1, d)
            require(lo_q <= target <= hi_q, f"reciprocal bracket failed for 1/{d}: [{los}, {his}]")
        # Exact asinh(s)/s series coefficients:
        h_coeffs = [Fraction(math.comb(2 * k, k), (4 ** k) * (2 * k + 1)) for k in range(5)]
        require(h_coeffs == [Fraction(1), Fraction(1, 6), Fraction(3, 40),
                             Fraction(5, 112), Fraction(35, 1152)],
                "asinh(s)/s coefficients mismatch")
        hp_coeffs = [2 * k * h_coeffs[k] for k in range(1, 5)]
        require(hp_coeffs == [Fraction(1, 3), Fraction(3, 10),
                              Fraction(15, 56), Fraction(35, 144)],
                "(asinh(s)/s)' coefficients mismatch")
    finally:
        flint.ctx.prec = old_prec


def check_cpp_selftest(bin_path):
    proc = subprocess.run([bin_path, "--self-test"], capture_output=True, text=True)
    require(proc.returncode == 0, f"verify_pde --self-test failed: {proc.stderr}")
    lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
    require(lines and lines[-1] == "SELFTEST OK", "missing SELFTEST OK")
    old_prec = flint.ctx.prec
    flint.ctx.prec = 256
    n_chk = 0
    try:
        for ln in lines[:-1]:
            parts = ln.split()
            require(len(parts) == 5 and parts[0] == "SELFTEST", f"bad selftest line: {ln}")
            fn, xs, los, his = parts[1], parts[2], parts[3], parts[4]
            x = q_to_arb(parse_hex_float_exact(xs))
            lo = q_to_arb(parse_hex_float_exact(los))
            hi = q_to_arb(parse_hex_float_exact(his))
            if fn == "exp":
                tv = x.exp()
            elif fn == "sinh":
                tv = x.sinh()
            elif fn == "cosh":
                tv = x.cosh()
            elif fn == "asinh":
                tv = (x + (1 + x * x).sqrt()).log() if x >= 0 else -((-x) + (1 + x * x).sqrt()).log()
            elif fn == "cos":
                tv = x.cos()
            elif fn == "sin":
                tv = x.sin()
            else:
                raise VerificationError(f"unknown selftest fn: {fn}")
            require(lo <= tv and tv <= hi, f"selftest enclosure failed for {fn}({xs}): [{los}, {his}] vs {tv}")
            n_chk += 1
    finally:
        flint.ctx.prec = old_prec
    require(n_chk >= 40, f"too few selftest entries: {n_chk}")
    return n_chk


def build_rtab_arb(lamG_q, prec):
    """Build 256x256 exact integer table m[id][ic] with R(d, c) <= m * 2^{-50}."""
    old_prec = flint.ctx.prec
    flint.ctx.prec = max(prec, 160)
    try:
        lamG = q_to_arb(lamG_q)
        wls, w0s, cfs = [], [], []
        for l in range(1, R_LCUT + 1):
            wl = (arb(l * (l + 1)) - lamG).sqrt()
            w0 = arb(2 * l + 1) / 2
            require(wl > 0 and wl < w0, "w_l ordering failed")
            wls.append(wl)
            w0s.append(w0)
            cfs.append((w0 / wl) / (1 - (-4 * wl).exp()))
        kap = lamG + arb(1) / 4
        e2H = arb(-4).exp()
        e2LH = arb(-4 * (R_LCUT + 1)).exp()
        geom_tail = (arb(3) / 2) * e2LH / ((1 - e2LH) * (1 - e2H))

        P_hi = [[None] * R_LCUT for _ in range(R_NC)]
        rad = arb(1) / 256
        for ic in range(R_NC):
            ca = arb(-1) + arb(ic) / 128
            cb = arb(-1) + arb(ic + 1) / 128
            cm = (ca + cb) / 2
            cmax = abs(ca).max(abs(cb)).upper()
            omc_min = (arb(1) - cmax).lower()
            pm2 = arb(1)
            pm1 = cm
            for l in range(1, R_LCUT + 1):
                pl = pm1 if l == 1 else ((2 * l - 1) * cm * pm1 - (l - 1) * pm2) / l
                if l >= 2:
                    pm2, pm1 = pm1, pl
                dmax = arb(l * (l + 1)) / 2
                if omc_min > 0:
                    dmax = dmax.min(arb(l) / omc_min)
                P_hi[ic][l - 1] = (pl + dmax * rad).min(arb(1)).upper()

        scale = arb(1 << R_SHIFT)
        m_tab = [[0] * R_NC for _ in range(R_ND)]
        m_max = None
        for id_ in range(R_ND):
            da = arb(id_) / 64
            db = arb(id_ + 1) / 64
            ahi = [(cfs[l] * (-wls[l] * da).exp() - (-w0s[l] * da).exp()).upper() for l in range(R_LCUT)]
            alo = [(cfs[l] * (-wls[l] * db).exp() - (-w0s[l] * db).exp()).lower().max(arb(0)) for l in range(R_LCUT)]
            x0 = (R_LCUT + 1) * da
            td = (kap / (2 * R_LCUT)) * (1 + x0) * (-x0).exp() + geom_tail
            for ic in range(R_NC):
                s = td
                ph = P_hi[ic]
                for l in range(R_LCUT):
                    p = ph[l]
                    if p > 0:
                        s += ahi[l] * p
                    else:
                        require(p <= 0, "non-point P_hi entry")
                        s += alo[l] * p
                mi = arb_ceil_int(s * scale)
                require(-INT53_LIM <= mi <= INT53_LIM, "rtab entry out of int53")
                m_tab[id_][ic] = mi
                if m_max is None or mi > m_max:
                    m_max = mi
        return m_tab, m_max
    finally:
        flint.ctx.prec = old_prec


def cheb_frac(k):
    """Exact Fraction polynomial T_k(t) as list of coefficients [c_0, ..., c_k]."""
    if k == 0:
        return [Fraction(1)]
    if k == 1:
        return [Fraction(0), Fraction(1)]
    pm2 = [Fraction(1)]
    pm1 = [Fraction(0), Fraction(1)]
    for _ in range(2, k + 1):
        p = [Fraction(0)] * (len(pm1) + 1)
        for i, c in enumerate(pm1):
            p[i + 1] += 2 * c
        for i, c in enumerate(pm2):
            p[i] -= c
        pm2, pm1 = pm1, p
    return pm1


def check_exact_z0_deriv_bc(sol):
    """Verify q_l'(-1) == (l+1/2) q_l(-1) - 2*1_{w,l=0} in exact Fraction arithmetic."""
    is_v = (sol["which"] == "v")
    sm = Fraction(1, 1 << sol["sh_m"])
    sl = Fraction(1, 1 << sol["sh_l"])
    for l in range(sol["L_F"] + 1):
        mu = Fraction(2 * l + 1, 2)
        for d_idx, (cm, co) in enumerate(((sol["f0m"][l], sol["f0o"][l]),
                                          (sol["f1m"][l], sol["f1o"][l]))):
            # Build q(t) as exact Fraction list (z = 1 + t, s2 = (1 + 2t + t^2)/4)
            deg = sol["kz_l"][l] + 2
            q = [Fraction(0)] * (deg + 1)
            c0 = cm[0] * sm
            q[0] += c0 * (1 + mu)
            q[1] += c0 * mu
            if (not is_v) and l == 0 and d_idx == 0:
                q[0] -= 2
                q[1] -= 2
            for k in range(sol["kz_l"][l] + 1):
                ck = cm[1 + k] * sm * Fraction(1, 4)
                if ck == 0:
                    continue
                tk = cheb_frac(k)
                for i, v in enumerate(tk):
                    q[i] += ck * v
                    q[i + 1] += 2 * ck * v
                    q[i + 2] += ck * v
            # Evaluate q(-1) and q'(-1)
            qv = sum(c * ((-1) ** i) for i, c in enumerate(q))
            qpv = sum(i * c * ((-1) ** (i - 1)) for i, c in enumerate(q) if i >= 1)
            rhs = mu * qv - (2 if ((not is_v) and l == 0 and d_idx == 0) else 0)
            require(qpv == rhs, f"exact z=0 derivative BC failed for l={l}, d={d_idx}")
            if l <= 1:
                o0, o1 = co[0] * sl, co[1] * sl
                qov = o0
                qopv = o0 * mu + o1 * 0
                require(qopv == mu * qov, "exact opp z=0 derivative BC failed")


def cheb_arb_poly(k):
    return arb_poly([q_to_arb(c) for c in cheb_frac(k)])


def build_sol_arb(sol, beta_q):
    """Precompute arb polynomials and coefficients for a supersolution."""
    is_v = (sol["which"] == "v")
    za = q_to_arb(sol["z0_a"])
    zb = q_to_arb(sol["z0_b"])
    z0m = (za + zb) / 2
    inv_z0h = 2 / (zb - za)
    gw = q_to_arb(sol["g_wkb"])
    sg = q_to_arb(sol["s_g"])
    ge = gw if is_v else -gw
    go = -ge
    sm = arb(1) / (1 << sol["sh_m"])
    sl = arb(1) / (1 << sol["sh_l"])
    pz = arb_poly([1, 1])
    ps2 = pz * pz * (arb(1) / 4)
    p_pp = arb_poly([1, 0, 0, 0, -1])
    p_ppp = arb_poly([0, 0, 0, -4])
    p_w = p_pp * p_pp
    dbeta = q_to_arb(beta_q) - gw * gw / 2

    def mk(cm, co, l, add_inh):
        mu = arb(2 * l + 1) / 2
        q = (arb(cm[0]) * sm) * (arb_poly([1]) + mu * pz)
        if add_inh:
            q = q - 2 * pz
        for k in range(sol["kz_l"][l] + 1):
            if cm[1 + k] != 0:
                q = q + (arb(cm[1 + k]) * sm) * ps2 * cheb_arb_poly(k)
        qp = q.derivative()
        qpp = qp.derivative()
        ll = arb(l * (l + 1)) / 2 + arb(1) / 8
        M = -qpp * (arb(1) / 2) - ge * p_pp * qp + (dbeta * p_w - (ge / 2) * p_ppp + ll) * q
        opp = None
        if l <= 1:
            qo = (arb(co[0]) * sl) * (arb_poly([1]) + mu * pz) + (arb(co[1]) * sl) * ps2
            qop = qo.derivative()
            qopp = qop.derivative()
            Mo = -qopp * (arb(1) / 2) - go * p_pp * qop + (dbeta * p_w - (go / 2) * p_ppp + ll) * qo
            opp = (qo, qop, qopp, Mo, Mo.derivative(), Mo.derivative().derivative())
        return (q, qp, qpp, M, M.derivative(), M.derivative().derivative(), opp)

    fp = []
    for l in range(sol["L_F"] + 1):
        fp.append((mk(sol["f0m"][l], sol["f0o"][l], l, (not is_v) and l == 0),
                   mk(sol["f1m"][l], sol["f1o"][l], l, False)))
    bs = [q_to_arb(b) for b in sol["b"]]
    As = [[arb(v) * sl for v in r] for r in sol["A"]]
    Bs = [[arb(v) * sl for v in r] for r in sol["B"]]
    Cs = [[arb(v) * sl for v in r] for r in sol["C"]]
    pls = [(kd, q_to_arb(aq) ** 2, arb(cL) * sl, arb(cR) * sl) for (kd, aq, cL, cR) in sol["pl"]]
    return {
        "is_v": is_v, "za": za, "zb": zb, "z0m": z0m, "inv_z0h": inv_z0h,
        "gw": gw, "sg": sg, "ge": ge, "go": go, "L_F": sol["L_F"],
        "fp": fp, "b": bs, "A": As, "B": Bs, "C": Cs, "pl": pls,
    }


def eval_u_at_pole_arb(sa, z0_iv):
    """Return (u(z0, 1; z0), pole_sum(z0)) enclosed in arb for z0 in z0_iv."""
    pH = arb(8) / 5
    t = z0_iv - 1
    # z0 is restricted to [0, 2] (so t in [-1, 1]); arb.union rounds its 30-bit
    # mag_t radius outward, so clamp the endpoints to [-1, 1] before using
    # monotonicity of Phi (Phi'(t) = 1 - t^4 >= 0 on [-1, 1]).
    tl = t.lower().max(arb(-1))
    th = t.upper().min(arb(1))
    require(tl <= th, "z0_iv disjoint from [0, 2] in eval_u_at_pole_arb")
    p_phi = arb_poly([arb(4) / 5, 1, 0, 0, 0, -arb(1) / 5])
    phi = p_phi(tl).union(p_phi(th))
    is_v = sa["is_v"]
    env = (sa["ge"] * (phi - pH) if is_v else sa["ge"] * phi).exp()
    envo = (sa["go"] * phi if is_v else sa["go"] * (phi - pH)).exp()
    dz0 = z0_iv - sa["z0m"]
    zeta = dz0 * sa["inv_z0h"]
    ef = (sa["sg"] * dz0).exp()
    Fe = arb(0)
    Fo = arb(0)
    tm = t.mid()
    dt = t - tm
    def pe(p, dp, ddp):
        return p(tm) + (dp(tm) + ddp(t) * dt) * dt
    for l in range(sa["L_F"] + 1):
        p0, p1 = sa["fp"][l]
        Fe += pe(p0[0], p0[1], p0[2]) + zeta * pe(p1[0], p1[1], p1[2])
        if p0[6] is not None:
            o0, o1 = p0[6], p1[6]
            Fo += pe(o0[0], o0[1], o0[2]) + zeta * pe(o1[0], o1[1], o1[2])
    t2 = (t * t).max(arb(0)).min(arb(1))
    w0 = (1 - t2 * t2) ** 2
    u = Fe * env + Fo * envo
    asum = arb(0)
    psum = arb(0)
    for bj, ar in zip(sa["b"], sa["A"]):
        Aj = ar[0] + zeta * (ar[1] + zeta * ar[2])
        asum += Aj
        psum += Aj * bj
    u += ef * w0 * asum
    wL = (1 - zeta) / 2
    wR = (1 + zeta) / 2
    for (kd, a2, cL, cR) in sa["pl"]:
        gk = cL * wL + cR * wR
        if kd == 1:
            u += ef * gk / a2.sqrt()
        else:
            uc = z0_iv if kd == 0 else (z0_iv - 2)
            euh = (uc / 2).exp()
            eu = euh * euh
            Dc = (eu - 1) ** 2 + a2
            u += ef * gk * euh / Dc.sqrt()
    return u, ef * psum


def check_bc_arb(sa):
    pH = arb(8) / 5
    is_v = sa["is_v"]
    tH = arb(1).exp() if is_v else arb(0)
    L_F = sa["L_F"]
    for zs in (-1, 1):
        for top in (False, True):
            tv = arb(1 if top else -1)
            phi = pH if top else arb(0)
            env = (sa["ge"] * (phi - pH) if is_v else sa["ge"] * phi).exp()
            envo = (sa["go"] * phi if is_v else sa["go"] * (phi - pH)).exp()
            fl = []
            for l in range(L_F + 1):
                p0, p1 = sa["fp"][l]
                v = (p0[0](tv) + zs * p1[0](tv)) * env
                if p0[6] is not None:
                    v += (p0[6][0](tv) + zs * p1[6][0](tv)) * envo
                fl.append(v)
            st = [(arb(-1), arb(1))]
            cnt = 0
            while st:
                ca, cb = st.pop()
                cnt += 1
                require(cnt <= 16384, f"arb BC check failed at z={2 if top else 0}")
                ci = ca.union(cb)
                c2 = (ci * ci).max(arb(0)).min(arb(1))
                val = fl[0]
                if L_F >= 1:
                    val += fl[1] * ci
                if L_F >= 2:
                    val += fl[2] * (3 * c2 - 1) / 2
                if L_F >= 3:
                    val += fl[3] * ci * (5 * c2 - 3) / 2
                if (val >= tH) if top else (val > 0):
                    continue
                cm = (ca + cb) / 2
                st.append((ca, cm))
                st.append((cm, cb))


def integrate_Z_and_check_poles(cert):
    """Independently check exact z=0 derivative BCs, z=0/2 BCs, 1D pole slack,
    and compute certified arb upper bounds on Z(alpha, beta) for all points."""
    Z_ubs = []
    min_pole_rel = None
    for pt in cert["pts"]:
        aq, bq = pt["alpha"], pt["beta"]
        alpha = q_to_arb(aq)
        z_tot = arb(0)
        for sv, sw in zip(pt["v"], pt["w"]):
            check_exact_z0_deriv_bc(sv)
            check_exact_z0_deriv_bc(sw)
            sav = build_sol_arb(sv, bq)
            saw = build_sol_arb(sw, bq)
            check_bc_arb(sav)
            check_bc_arb(saw)
            za_q, zb_q = sv["z0_a"], sv["z0_b"]
            h_q = (zb_q - za_q) / N_Z0_INT
            h = q_to_arb(h_q)
            for i in range(N_Z0_INT):
                a_iv = q_to_arb(za_q + i * h_q)
                b_iv = q_to_arb(za_q + (i + 1) * h_q)
                z0_iv = a_iv.union(b_iv)
                uv, pv = eval_u_at_pole_arb(sav, z0_iv)
                uw, pw = eval_u_at_pole_arb(saw, z0_iv)
                require(uv > 0 and uw > 0, f"u(z0, 1) not positive at ({aq}, {bq})")
                # Check pole slack with adaptive sub-splitting if needed:
                for sa_, u_, p_ in ((sav, uv, pv), (saw, uw, pw)):
                    if p_ > alpha * u_:
                        pr = ((p_ - alpha * u_) / (alpha * u_)).lower()
                        min_pole_rel = pr if min_pole_rel is None else min_pole_rel.min(pr)
                    else:
                        pst = [(a_iv, b_iv)]
                        pc = 0
                        while pst:
                            pa, pb = pst.pop()
                            pc += 1
                            require(pc <= 256, f"pole check failed at ({aq}, {bq})")
                            uu, pp = eval_u_at_pole_arb(sa_, pa.union(pb))
                            if uu > 0 and pp > alpha * uu:
                                pr = ((pp - alpha * uu) / (alpha * uu)).lower()
                                min_pole_rel = pr if min_pole_rel is None else min_pole_rel.min(pr)
                            else:
                                pm = (pa + pb) / 2
                                pst.append((pa, pm))
                                pst.append((pm, pb))
                # Upper bound on w(z0) on [a_iv, b_iv]
                t_iv = z0_iv - 1
                t2 = (t_iv * t_iv).max(arb(0)).min(arb(1))
                w_iv = (1 - t2 * t2) ** 2
                z_tot += (h * w_iv * uv * uw).upper()
        Z_ubs.append((aq, bq, z_tot.upper()))
    return Z_ubs, min_pole_rel


def check_tight_boxes_arb(cert, m_tab, tight_path, r_cut_q):
    """Independently verify every tightest leaf box emitted by verify_pde
    using plain high-precision arb + 1st-order MVT (no C++ code shared)."""
    ZERO = arb(0); ONE = arb(1); TWO = arb(2); HALF = ONE / 2
    QUART = ONE / 4; EIGHTH = ONE / 8
    lamG = q_to_arb(cert["lamG"])
    kk = lamG.sqrt()
    kk_sin = kk * (2 * kk).sin()
    inv_lH = ONE / (2 * lamG)
    pH = arb(8) / 5
    inv_rscale = ONE / (1 << R_SHIFT)
    p_pp = arb_poly([1, 0, 0, 0, -1])
    p_ppp = arb_poly([0, 0, 0, -4])
    p_phi = arb_poly([arb(4) / 5, 1, 0, 0, 0, -arb(1) / 5])
    p_w = p_pp * p_pp
    p_wp = p_w.derivative()
    p_wpp = p_wp.derivative()

    def r_lookup(d_iv, c_iv):
        dl = d_iv.lower().max(ZERO).min(arb(4))
        dh = d_iv.upper().max(ZERO).min(arb(4))
        cl = c_iv.lower().max(arb(-1)).min(ONE)
        ch = c_iv.upper().max(arb(-1)).min(ONE)
        i0 = max(0, min(255, arb_floor_int(dl * 64)))
        i1 = max(0, min(255, arb_ceil_int(dh * 64) - 1))
        if i1 < i0:
            i1 = i0
        while i0 > 0 and not (dl >= arb(i0) / 64):
            i0 -= 1
        while i1 < 255 and not (dh <= arb(i1 + 1) / 64):
            i1 += 1
        j0 = max(0, min(255, arb_floor_int((cl + 1) * 128)))
        j1 = max(0, min(255, arb_ceil_int((ch + 1) * 128) - 1))
        if j1 < j0:
            j1 = j0
        while j0 > 0 and not (cl >= arb(-1) + arb(j0) / 128):
            j0 -= 1
        while j1 < 255 and not (ch <= arb(-1) + arb(j1 + 1) / 128):
            j1 += 1
        mx = m_tab[i0][j0]
        for i in range(i0, i1 + 1):
            row = m_tab[i]
            for j in range(j0, j1 + 1):
                if row[j] > mx:
                    mx = row[j]
        return (arb(mx) * inv_rscale).upper()

    def eval_K_ub(z_iv, c_iv, z0_iv, d1_iv, omc_iv):
        zg = z_iv.max(z0_iv); zl = z_iv.min(z0_iv)
        g0 = -(kk * (TWO - zg)).cos() * (kk * zl).cos() / kk_sin + inv_lH
        d1c = d1_iv.max(ZERO).min(TWO)
        d2c = (z_iv + z0_iv).max(ZERO).min(arb(4))
        d3c = (arb(4) - d2c).max(ZERO).min(arb(4))
        d4c = (arb(4) - d1c).max(TWO).min(arb(4))
        omc = omc_iv.max(ZERO).min(TWO)
        sh4 = (d4c.lower() * HALF).sinh()
        r4_lo = (4 * sh4 * sh4 + 2 * omc.lower()).sqrt().lower()
        ks = (g0 - (-HALF * d1c.upper()).exp() - (-HALF * d2c.upper()).exp()
              - (-HALF * d3c.upper()).exp() - (-HALF * d4c.upper()).exp()
              + ONE / r4_lo
              + r_lookup(d1c, c_iv) + r_lookup(d2c, c_iv)
              + r_lookup(d3c, c_iv) + r_lookup(d4c, c_iv))
        sh2 = (d2c.lower() * HALF).sinh().max(ZERO)
        r2_lo = (4 * sh2 * sh2 + 2 * omc.lower()).sqrt().lower()
        sh3 = (d3c.lower() * HALF).sinh().max(ZERO)
        r3_lo = (4 * sh3 * sh3 + 2 * omc.lower()).sqrt().lower()
        t_iv = z_iv - ONE
        we = ZERO
        if r2_lo > arb(1) / 16:
            ks += ONE / r2_lo
        else:
            fac = z_iv * (TWO - z_iv) ** 2 * (ONE + (t_iv * t_iv).max(ZERO)) ** 2
            rat = (z_iv.upper() / r2_lo).min(ONE) if r2_lo > 0 else ONE
            we += (fac * rat).upper()
        if r3_lo > arb(1) / 16:
            ks += ONE / r3_lo
        else:
            tmz = TWO - z_iv
            fac = z_iv * z_iv * tmz * (ONE + (t_iv * t_iv).max(ZERO)) ** 2
            rat = (tmz.upper() / r3_lo).min(ONE) if r3_lo > 0 else ONE
            we += (fac * rat).upper()
        return ks.upper(), we.upper()

    # Minimal J3 over arb for independent check of every tightest leaf box.
    class J:
        __slots__ = ("v", "d0", "d1", "d2")
        def __init__(self, v, d0=ZERO, d1=ZERO, d2=ZERO):
            self.v = v; self.d0 = d0; self.d1 = d1; self.d2 = d2
        def __add__(self, o):
            return J(self.v+o.v, self.d0+o.d0, self.d1+o.d1, self.d2+o.d2) if isinstance(o, J) else J(self.v+o, self.d0, self.d1, self.d2)
        def __radd__(self, o): return J(o+self.v, self.d0, self.d1, self.d2)
        def __sub__(self, o):
            return J(self.v-o.v, self.d0-o.d0, self.d1-o.d1, self.d2-o.d2) if isinstance(o, J) else J(self.v-o, self.d0, self.d1, self.d2)
        def __rsub__(self, o): return J(o-self.v, -self.d0, -self.d1, -self.d2)
        def __mul__(self, o):
            if isinstance(o, J):
                return J(self.v*o.v, self.d0*o.v+self.v*o.d0, self.d1*o.v+self.v*o.d1, self.d2*o.v+self.v*o.d2)
            return J(self.v*o, self.d0*o, self.d1*o, self.d2*o)
        def __rmul__(self, o): return J(o*self.v, o*self.d0, o*self.d1, o*self.d2)
        def __truediv__(self, o):
            inv = ONE / o.v; q = self.v * inv
            return J(q, (self.d0-q*o.d0)*inv, (self.d1-q*o.d1)*inv, (self.d2-q*o.d2)*inv)
        def sq(self):
            tv = 2 * self.v
            return J((self.v*self.v).max(ZERO), tv*self.d0, tv*self.d1, tv*self.d2)
        def exp(self):
            e = self.v.exp()
            return J(e, e*self.d0, e*self.d1, e*self.d2)
        def sqrt(self):
            s = self.v.sqrt(); f = HALF / s
            return J(s, self.d0*f, self.d1*f, self.d2*f)
        def sinh(self):
            sh = self.v.sinh(); ch = self.v.cosh()
            return J(sh, ch*self.d0, ch*self.d1, ch*self.d2)
        def cosh(self):
            ch = self.v.cosh(); sh = self.v.sinh()
            return J(ch, sh*self.d0, sh*self.d1, sh*self.d2)

    def _asinh(x):
        return (x + (ONE + x * x).sqrt()).log() if x >= 0 else -((-x) + (ONE + x * x).sqrt()).log()

    def jp(p, dp, ddp, t):
        tm = t.v.mid(); dt = t.v - tm
        dpv = dp(tm) + ddp(t.v) * dt
        pv = p(tm) + dpv * dt
        return J(pv, dpv*t.d0, dpv*t.d1, dpv*t.d2)

    def mvt(vm, j, h0, h1, h2):
        rad = (abs(j.d0).upper()*h0 + abs(j.d1).upper()*h1 + abs(j.d2).upper()*h2).upper()
        return vm + (-rad).union(rad)

    cache = {}
    def get_sa(pi, si, wh):
        key = (pi, si, wh)
        if key not in cache:
            pt = cert["pts"][pi]
            cache[key] = build_sol_arb(pt[wh][si], pt["beta"])
        return cache[key]

    n_checked = 0
    seen_keys = set()
    with open(tight_path, "r", encoding="ascii") as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    expected = 4 * sum(len(pt["v"]) for pt in cert["pts"])
    require(len(lines) == expected, f"expected {expected} tight boxes, got {len(lines)}")
    for ln in lines:
        ps = ln.split()
        require(len(ps) == 11, f"bad tight line: {ln}")
        require(INT_RE.match(ps[0]) and INT_RE.match(ps[1]) and INT_RE.match(ps[3]),
                f"bad tight box indices: {ln}")
        pi, si, wh, reg = int(ps[0]), int(ps[1]), ps[2], int(ps[3])
        require(0 <= pi < len(cert["pts"]), f"tight box pi out of range: {ln}")
        pt = cert["pts"][pi]
        require(0 <= si < len(pt["v"]) and wh in ("v", "w") and reg in (0, 1),
                f"tight box key out of range: {ln}")
        key = (pi, si, wh, reg)
        require(key not in seen_keys, f"duplicate tight box key: {key}")
        seen_keys.add(key)
        qs = [parse_hex_float_exact(x) for x in ps[4:10]]
        sl_q = parse_hex_float_exact(ps[10])
        require(sl_q >= 0, f"negative tight box slack: {ln}")
        require(qs[0] <= qs[1] and qs[2] <= qs[3] and qs[4] <= qs[5],
                f"inverted tight box: {ln}")
        sol_q = pt[wh][si]
        require(sol_q["z0_a"] <= qs[4] and qs[5] <= sol_q["z0_b"],
                f"tight box z0 out of segment: {ln}")
        if reg == 0:
            require(Fraction(0) <= qs[0] and qs[1] <= r_cut_q and qs[1] > 0
                    and Fraction(-1) <= qs[2] and qs[3] <= Fraction(1),
                    f"near tight box out of domain: {ln}")
        else:
            require(Fraction(0) <= qs[0] and qs[1] <= Fraction(2)
                    and Fraction(-1) <= qs[2] and qs[3] <= Fraction(1),
                    f"far tight box out of domain: {ln}")
        a0, b0, a1, b1, a2, b2 = [q_to_arb(x) for x in qs]
        alpha = q_to_arb(pt["alpha"]); beta = q_to_arb(pt["beta"])
        sa = get_sa(pi, si, wh)
        is_v = sa["is_v"]; L_F = sa["L_F"]

        def eval_box(x0, x1, x2, ks, we, div_env=True):
            if reg == 0:
                r, xi, z0 = x0, x1, x2
                s = r * xi * HALF
                sv = s.v
                av = _asinh(sv.lower()).union(_asinh(sv.upper()))
                inv = ONE / (ONE + (sv*sv).max(ZERO)).sqrt()
                u = J(av, s.d0*inv, s.d1*inv, s.d2*inv) * TWO
                s2v = (sv*sv).max(ZERO); s4v = s2v*s2v; s6v = s4v*s2v; s8v = s4v*s4v
                hv = ONE - s2v/6 + 3*s4v/40 - 5*s6v/112 + ZERO.union(arb(35)/1152)*s8v
                hpv = sv * (-ONE/3 + 3*s2v/10 - 15*s4v/56 + ZERO.union(arb(35)/144)*s6v)
                hs = J(hv, hpv*s.d0, hpv*s.d1, hpv*s.d2)
                xi2 = xi.sq(); s2 = s.sq()
                omc = r.sq() * (ONE - xi2) * HALF
                omc.v = omc.v.max(ZERO)
                z = z0 + u; c = ONE - omc
            else:
                z, c, z0 = x0, x1, x2
                u = z - z0; omc = ONE - c; omc.v = omc.v.max(ZERO)
                r2 = (u * HALF).sinh().sq() * 4 + omc * TWO
                r = r2.sqrt(); inv_r = J(ONE) / r
            t = z - ONE; dz0 = z0 - sa["z0m"]; zeta = dz0 * sa["inv_z0h"]
            phi = jp(p_phi, p_pp, p_ppp, t)
            w = jp(p_w, p_wp, p_wpp, t); w.v = w.v.max(ZERO)
            wp = jp(p_wp, p_wpp, p_wpp.derivative(), t)
            wpp = jp(p_wpp, p_wpp.derivative(), p_wpp.derivative().derivative(), t)
            log_env = (phi - pH) * sa["ge"] if is_v else phi * sa["ge"]
            log_envo = phi * sa["go"] if is_v else (phi - pH) * sa["go"]
            if reg == 0:
                env_r = (log_env - dz0 * sa["sg"]).exp()
                envo_r = (log_envo - dz0 * sa["sg"]).exp()
                ef_r = J(ONE)
                q_sub = w * (alpha * ks) + alpha * we
                q_eff = w * (beta - alpha * ks) - alpha * we
            else:
                if div_env:
                    env_r = J(ONE)
                    envo_r = (log_envo - log_env).exp()
                    ef_r = (dz0 * sa["sg"] - log_env).exp()
                else:
                    env_r = (log_env - dz0 * sa["sg"]).exp()
                    envo_r = (log_envo - dz0 * sa["sg"]).exp()
                    ef_r = J(ONE)
                aK = (inv_r + ks) * alpha
                q_sub = w * aK + alpha * we
                q_eff = w * (beta - aK) - alpha * we
            c2 = c.sq()
            Ps = [J(ONE), c, (c2 * 3 - ONE) * HALF, c * (c2 * 5 - 3) * HALF]
            Fe = J(ZERO); Me = J(ZERO); Fo = J(ZERO); Mo = J(ZERO)
            for l in range(L_F + 1):
                p0, p1 = sa["fp"][l]
                ql = jp(p0[0], p0[1], p0[2], t) + zeta * jp(p1[0], p1[1], p1[2], t)
                Ml = jp(p0[3], p0[4], p0[5], t) + zeta * jp(p1[3], p1[4], p1[5], t)
                Fe = Fe + ql * Ps[l]; Me = Me + Ml * Ps[l]
                if p0[6] is not None:
                    o0, o1 = p0[6], p1[6]
                    qol = jp(o0[0], o0[1], o0[2], t) + zeta * jp(o1[0], o1[1], o1[2], t)
                    Mol = jp(o0[3], o0[4], o0[5], t) + zeta * jp(o1[3], o1[4], o1[5], t)
                    Fo = Fo + qol * Ps[l]; Mo = Mo + Mol * Ps[l]
            ut = Fe * env_r + Fo * envo_r
            Lt = (Me - q_sub * Fe) * env_r + (Mo - q_sub * Fo) * envo_r
            wL = (ONE - zeta) * HALF; wR = (ONE + zeta) * HALF
            up = J(ZERO); lp = J(ZERO)
            for (kd, a2, cL, cR) in sa["pl"]:
                gk = wL * cL + wR * cR
                if kd == 1:
                    uc = u; r2c = r.sq() if reg == 0 else r2
                else:
                    uc = z if kd == 0 else (z - TWO)
                    r2c = (uc * HALF).sinh().sq() * 4 + omc * TWO
                euh = (uc * HALF).exp(); eu = euh.sq(); Dc = eu * r2c + a2
                gp = gk * (euh / Dc.sqrt())
                up = up + gp
                lp = lp + gp * ((eu.sq() * (a2 * arb(3) / 2)) / Dc.sq() + q_eff)
            ucs = J(ZERO); lcs = J(ZERO); psum = J(ZERO)
            for bj, ar, br, cr in zip(sa["b"], sa["A"], sa["B"], sa["C"]):
                b2j = bj * bj; eb = (r * (-bj)).exp()
                Aj = ar[0] + zeta * (ar[1] + zeta * ar[2])
                Bj = br[0] + zeta * br[1]; Cj = cr[0] + zeta * cr[1]
                pu = Aj + u * (Bj + Cj * u); pup = Bj + Cj * u * TWO
                g = w * pu; gp = wp * pu + w * pup; gpp = wpp * pu + wp * pup * TWO + w * Cj * TWO
                ucs = ucs + g * eb
                if reg == 0:
                    psum = psum + Aj * eb * bj
                    curv = r * (xi2 * 4 - 3) * EIGHTH
                    chpc4 = (TWO + s2 * TWO - omc) * QUART
                    shu_r = xi * (ONE + s2).sqrt()
                    coef = (w * (Bj + Cj * u) * (xi * hs) * bj
                            + g * (curv * bj - chpc4 * b2j + EIGHTH + q_eff)
                            + gp * shu_r * bj - gpp * HALF)
                else:
                    chu = u.cosh(); shu = u.sinh()
                    coef = (g * ((chu + c * 3) * QUART * inv_r * bj - (chu + c) * QUART * b2j + EIGHTH + q_eff)
                            + gp * (shu * inv_r) * bj - gpp * HALF)
                lcs = lcs + coef * eb
            ut = ut + ef_r * (up + ucs)
            Lt = Lt + ef_r * (lp + lcs)
            if reg == 0:
                P = psum - ut * alpha
                return ut, P, Lt, w * P + r * Lt
            return ut, Lt

        # Verify the entire C++ leaf box independently in arb using the simpler
        # constant-Ksm_ub, un-grouped-cusp formulation, with adaptive bisection
        # (up to 16384 sub-boxes) in case C++'s tighter KSpec/ExpSum3/monotone-face
        # MVT accepted a wider box.
        bst = [(a0, b0, a1, b1, a2, b2)]
        bcnt = 0
        while bst:
            sa0, sb0, sa1, sb1, sa2, sb2 = bst.pop()
            bcnt += 1
            require(bcnt <= 16384, f"arb cross-check exceeded 16384 sub-boxes on tight box: {ln}")
            sm0, sm1, sm2 = (sa0 + sb0) * HALF, (sa1 + sb1) * HALF, (sa2 + sb2) * HALF
            sh0 = (sm0 - sa0).max(sb0 - sm0).upper()
            sh1 = (sm1 - sa1).max(sb1 - sm1).upper()
            sh2 = (sm2 - sa2).max(sb2 - sm2).upper()
            si0, si1, si2 = sa0.union(sb0), sa1.union(sb1), sa2.union(sb2)
            ok = False
            if reg == 0:
                ss = si0 * si1 * HALF
                su = (TWO * _asinh(ss.lower())).union(TWO * _asinh(ss.upper()))
                szr = si2 + su
                if szr.upper() <= 0 or szr.lower() >= 2:
                    continue
                szc = szr.lower().max(ZERO).union(szr.upper().min(TWO))
                sx2 = (si1 * si1).max(ZERO).min(ONE)
                somc = (HALF * si0 * si0 * (ONE - sx2)).max(ZERO).min(TWO)
                sks, swe = eval_K_ub(szc, (ONE - somc).max(arb(-1)).min(ONE), si2, abs(su), somc)
                um2, Pm2, Lrm2, rLm2 = eval_box(J(sm0), J(sm1), J(sm2), sks, swe)
                uj2, Pj2, Lrj2, rLj2 = eval_box(J(si0, ONE), J(si1, ZERO, ONE), J(si2, ZERO, ZERO, ONE), sks, swe)
                ue2 = mvt(um2.v, uj2, sh0, sh1, sh2)
                rLe2 = mvt(rLm2.v, rLj2, sh0, sh1, sh2)
                if ue2 > 0 and rLe2 > 0:
                    ok = True
                elif ue2 > 0:
                    Pe2 = mvt(Pm2.v, Pj2, sh0, sh1, sh2)
                    Lre2 = mvt(Lrm2.v, Lrj2, sh0, sh1, sh2)
                    tc = szc - ONE; tc2 = (tc * tc).max(ZERO).min(ONE); wz = (ONE - tc2 * tc2) ** 2
                    if Pe2 >= 0 and (wz.lower().max(ZERO) * Pe2.lower() / sb0 + Lre2.lower()) > 0:
                        ok = True
                    elif Pe2.lower() < 0 and sa0 > 0 and (wz.upper() * Pe2.lower() / sa0 + Lre2.lower()) > 0:
                        ok = True
                gj = rLj2 if ue2 > 0 else uj2
                ws = (abs(gj.d0).upper() * sh0, abs(gj.d1).upper() * sh1, abs(gj.d2).upper() * sh2)
            else:
                somc = (ONE - si1).max(ZERO).min(TWO)
                sks, swe = eval_K_ub(si0, si1, si2, abs(si0 - si2), somc)
                de = (sm0 >= sm2) if is_v else (sm0 <= sm2)
                um2, Lm2 = eval_box(J(sm0), J(sm1), J(sm2), sks, swe, de)
                uj2, Lj2 = eval_box(J(si0, ONE), J(si1, ZERO, ONE), J(si2, ZERO, ZERO, ONE), sks, swe, de)
                ue2 = mvt(um2.v, uj2, sh0, sh1, sh2)
                Le2 = mvt(Lm2.v, Lj2, sh0, sh1, sh2)
                if ue2 > 0 and Le2 > 0:
                    ok = True
                gj = Lj2 if ue2 > 0 else uj2
                ws = (abs(gj.d0).upper() * sh0, abs(gj.d1).upper() * sh1, abs(gj.d2).upper() * sh2)
            if ok:
                continue
            if ws[0].upper() >= ws[1].upper() and ws[0].upper() >= ws[2].upper():
                bst.append((sa0, sm0, sa1, sb1, sa2, sb2)); bst.append((sm0, sb0, sa1, sb1, sa2, sb2))
            elif ws[1].upper() >= ws[2].upper():
                bst.append((sa0, sb0, sa1, sm1, sa2, sb2)); bst.append((sa0, sb0, sm1, sb1, sa2, sb2))
            else:
                bst.append((sa0, sb0, sa1, sb1, sa2, sm2)); bst.append((sa0, sb0, sa1, sb1, sm2, sb2))
        n_checked += 1
    return n_checked


def compute_1d_bounds_arb(betas, gamma_max):
    """Certified 1D piecewise-constant transfer-matrix upper bounds for
    Z(0, beta) and E_0[exp(-gamma_max * T_w)] on H = 2, w(z) = (1 - (z-1)^4)^2."""
    require(M_1D % 2 == 0, "M_1D must be even")
    h = arb(2) / M_1D
    wmin, wmax = [], []
    for k in range(M_1D):
        za = Fraction(2 * k, M_1D)
        zb = Fraction(2 * (k + 1), M_1D)
        # w(z) = (1 - (z-1)^4)^2 is strictly increasing on [0, 1], decreasing on [1, 2].
        if zb <= 1:
            z_lo, z_hi = za, zb
        else:
            require(za >= 1, "subinterval straddles z=1")
            z_lo, z_hi = zb, za
        wmin.append(q_to_arb((1 - (z_lo - 1) ** 4) ** 2))
        wmax.append(q_to_arb((1 - (z_hi - 1) ** 4) ** 2))

    e1 = arb(1).exp()  # e^{H/2} = e^1

    def solve_1d(beta_q):
        beta = q_to_arb(beta_q)
        va = [arb(1)]
        vb = [arb(1) / 2]
        for k in range(M_1D):
            g = (arb(1) / 4 + 2 * beta * wmin[k]).sqrt()
            gh = g * h
            ch, sh = gh.cosh(), gh.sinh()
            a0, b0 = va[-1], vb[-1]
            va.append(a0 * ch + (b0 / g) * sh)
            vb.append(a0 * g * sh + b0 * ch)
        wa = [arb(0)]
        wb = [arb(1)]
        for k in range(M_1D - 1, -1, -1):
            g = (arb(1) / 4 + 2 * beta * wmin[k]).sqrt()
            gh = g * h
            ch, sh = gh.cosh(), gh.sinh()
            a0, b0 = wa[-1], wb[-1]
            wa.append(a0 * ch + (b0 / g) * sh)
            wb.append(a0 * g * sh + b0 * ch)
        wa.reverse()
        wb.reverse()
        require(va[-1] > 0 and wb[0] + wa[0] / 2 > 0, "1D transfer matrix nonpositive")
        e_ub = (e1 / va[-1]).upper()
        nv = e1 / va[-1]
        nw = 2 / (wb[0] + wa[0] / 2)
        tot = arb(0)
        for k in range(M_1D):
            tot += h * wmax[k] * va[k + 1] * wa[k]
        z_ub = (tot * nv * nw).upper()
        return z_ub, e_ub

    z0_list = []
    for bq in betas:
        zu, _ = solve_1d(bq)
        z0_list.append((Fraction(0, 1), bq, zu))
    _, tail_ub = solve_1d(Fraction(gamma_max, 1))
    return z0_list, tail_ub


def compute_final_bound_arb(all_pts, tail_ub, lamG_q, s_q, gamma_max):
    """Compute certified upper bound on P(E > e_i), E[exp(-2 s psi(E))],
    lower bound on Lambda(s), and upper bound on xi_3(1, 1)."""
    # Precompute certified upper bounds L_k >= log Z(alpha_k, beta_k) and exact integer
    # proxies (scaled by 2^40) solely for choosing the lower-convex-hull index chain.
    L_ubs = []
    L_hint = []
    sc_hint = arb(1 << 40)
    for (aq, bq, zub) in all_pts:
        require(zub > 0 and zub.is_finite(), "invalid Z_ub")
        lu = zub.log().upper()
        L_ubs.append(lu)
        L_hint.append(arb_ceil_int(lu * sc_hint))

    gmax_q = Fraction(gamma_max, 1)
    step_q = (E_MAX - E_MIN) / E_STEPS
    es_q = [E_MIN + i * step_q for i in range(E_STEPS + 1)]
    thresh = arb(1) / 1024

    pubs = []
    for ie, eq in enumerate(es_q):
        # Exact rational gamma_k = beta_k - alpha_k * e / 2 (since H = 2).
        gams = [bq - aq * eq / 2 for (aq, bq, _) in all_pts]
        # Heuristic selection of lower convex hull in exact Fraction/int arithmetic:
        order = sorted(range(len(all_pts)), key=lambda k: (gams[k], L_hint[k]))
        chain = []
        for k in order:
            if chain and gams[chain[-1]] == gams[k]:
                continue
            while len(chain) >= 2:
                i1, i2 = chain[-2], chain[-1]
                if (gams[i2] - gams[i1]) * (L_hint[k] - L_hint[i1]) <= (L_hint[i2] - L_hint[i1]) * (gams[k] - gams[i1]):
                    chain.pop()
                else:
                    break
            chain.append(k)
        # Rigorous exact-Fraction verification that the chain covers [0, gamma_max] strictly!
        require(len(chain) >= 2, "hull chain too short")
        require(gams[chain[0]] <= 0 and gams[chain[-1]] >= gmax_q,
                f"hull chain does not cover [0, {gamma_max}] at e={eq}")
        for m in range(len(chain) - 1):
            require(gams[chain[m]] < gams[chain[m + 1]], "hull chain not strictly increasing")

        tot = tail_ub
        for m in range(len(chain) - 1):
            i1, i2 = chain[m], chain[m + 1]
            x1q, x2q = gams[i1], gams[i2]
            if x2q <= 0 or x1q >= gmax_q:
                continue
            y1 = L_ubs[i1]
            y2 = L_ubs[i2]
            cx1q = max(x1q, Fraction(0))
            cx2q = min(x2q, gmax_q)
            th1 = q_to_arb((cx1q - x1q) / (x2q - x1q))
            th2 = q_to_arb((cx2q - x1q) / (x2q - x1q))
            cy1 = ((1 - th1) * y1 + th1 * y2).upper()
            cy2 = ((1 - th2) * y1 + th2 * y2).upper()
            dx = q_to_arb(cx2q - cx1q)
            dy = cy1 - cy2
            if dy > thresh or dy < -thresh:
                seg = ((cy1.exp() - cy2.exp()) / dy) * dx
            else:
                seg = cy1.max(cy2).exp() * dx
            require(seg >= 0 and seg.is_finite(), "invalid secant integral")
            tot += seg.upper()
        pu = tot.min(arb(1)).upper()
        if ie > 0:
            pu = pu.min(pubs[-1]).upper()
        pubs.append(pu)

    lamG = q_to_arb(lamG_q)

    def eval_lambda_lb(sq):
        sa = q_to_arb(sq)
        gs = []
        for eq in es_q:
            ea = q_to_arb(eq)
            if eq * lamG_q >= 1:
                ls = 1 / ea
            else:
                ls = 2 / (1 + (2 - lamG) * ea)
            psi = (arb(1) / 4 + ls).sqrt() - arb(1) / 2
            gs.append((-2 * sa * psi).exp())
        for i in range(E_STEPS):
            require(gs[i + 1] >= gs[i], "g(e) monotonicity check failed")
        require(gs[0] > 0 and gs[-1] <= 1, "g(e) range check failed")
        eg = gs[0].upper()
        for i in range(E_STEPS):
            eg += ((gs[i + 1] - gs[i]) * pubs[i]).upper()
        eg += ((1 - gs[-1]) * pubs[-1]).upper()
        eg_ub = eg.upper()
        require(eg_ub > 0 and eg_ub.is_finite(), "invalid eg_ub")
        lam_lb = (-eg_ub.log() / 2).lower()
        return eg_ub, lam_lb

    eg_ub, lam_lb = eval_lambda_lb(s_q)
    _, lam2_lb = eval_lambda_lb(Fraction(2, 1))
    require(lam_lb > 1, f"Lambda(s) <= 1: {lam_lb}")
    sa = q_to_arb(s_q)
    delta_lb = ((lam_lb - 1) / (sa - 2)).lower()
    xi_ub = (1 - delta_lb).upper()
    return es_q, pubs, eg_ub, lam_lb, delta_lb, xi_ub, lam2_lb


class StrictParser(argparse.ArgumentParser):
    def error(self, message):
        raise VerificationError(f"argument error: {message}")


def parse_frac_arg(s):
    if "/" in s:
        ps = s.split("/")
        require(len(ps) == 2 and INT_RE.match(ps[0]) and INT_RE.match(ps[1]), f"invalid fraction {s!r}")
        p, q = int(ps[0]), int(ps[1])
        require(q > 0, "nonpositive denominator")
        return Fraction(p, q)
    require(INT_RE.match(s) is not None, f"invalid integer {s!r}")
    return Fraction(int(s), 1)


def main():
    t_all = time.monotonic()
    here = os.path.dirname(os.path.abspath(__file__))
    ap = StrictParser(description="Verify PC-90658 upper bound on xi_3(1, 1).")
    ap.add_argument("--cert", default=os.path.join(here, "certificate.txt"))
    ap.add_argument("--threads", default="2")
    ap.add_argument("--prec", default="128")
    ap.add_argument("--target", default=None, help="Optional override P/Q for xi_claim")
    ap.add_argument("--s-exp", default=None, help="Optional override P/Q for s > 2")
    ap.add_argument("--max-boxes", default="50000000")
    ap.add_argument("--r-cut", default="1/2")
    ap.add_argument("--cxx", default="g++")
    args = ap.parse_args()

    require(INT_RE.match(args.threads) is not None, "invalid --threads")
    threads = int(args.threads)
    require(1 <= threads <= 16, "--threads out of [1, 16]")
    require(INT_RE.match(args.prec) is not None, "invalid --prec")
    prec = int(args.prec)
    require(64 <= prec <= 1024, "--prec out of [64, 1024]")
    require(INT_RE.match(args.max_boxes) is not None, "invalid --max-boxes")
    max_boxes = int(args.max_boxes)
    require(max_boxes >= 1, "--max-boxes must be >= 1")
    r_cut = parse_frac_arg(args.r_cut)
    require(Fraction(0) < r_cut <= Fraction(1) and is_pow2(r_cut.denominator) and r_cut.denominator <= 64,
            "invalid --r-cut")

    flint.ctx.prec = prec
    iv_path = os.path.join(here, "iv.hpp")
    cpp_path = os.path.join(here, "verify_pde.cpp")
    cert_path = args.cert

    print(f"[1] Parsing certificate (python-flint {flint.__version__}, prec={prec}, threads={threads})")
    cert = parse_cert(cert_path)
    if args.target is not None:
        tq = parse_frac_arg(args.target)
        require(Fraction(0) < tq < Fraction(1), "--target must be in (0, 1)")
        cert["xi_claim"] = tq
    if args.s_exp is not None:
        sq = parse_frac_arg(args.s_exp)
        require(sq > 2, "--s-exp must be > 2")
        cert["s_exp"] = sq
    nsol = 2 * sum(len(pt["v"]) for pt in cert["pts"])
    print(f"    cert_sha256={sha256_file(cert_path)}")
    print(f"    iv_hpp_sha256={sha256_file(iv_path)}")
    print(f"    verify_pde_cpp_sha256={sha256_file(cpp_path)}")
    print(f"    H={cert['H']} lam_G={cert['lamG']} s={cert['s_exp']} xi_claim={cert['xi_claim']} "
          f"gamma_max={cert['gamma_max']} npts={len(cert['pts'])} nsol={nsol}")

    print("[2] Checking iv.hpp constants and Taylor-remainder bounds (exact int + 256-bit arb)")
    check_iv_constants(iv_path)
    print("    OK (LN2, 48 reciprocal brackets, exp(1/2)<2, pi^2>8, 5 remainder bounds, asinh(s)/s series)")

    with tempfile.TemporaryDirectory(prefix="pc90658_verify_") as tmpdir:
        t0 = time.monotonic()
        print(f"[3] Building certified R(d, c) upper-bound table ({R_ND}x{R_NC}, Lcut={R_LCUT}, {max(prec,160)}-bit arb)")
        m_tab, m_max = build_rtab_arb(cert["lamG"], prec)
        rtab_path = os.path.join(tmpdir, "rtab.txt")
        with open(rtab_path, "w", encoding="ascii") as f:
            f.write(f"PC90658_RTAB_V1 {cert['lamG'].numerator} {cert['lamG'].denominator} "
                    f"{R_ND} {R_NC} {R_LCUT} {R_SHIFT}\n")
            for row in m_tab:
                f.write(" ".join(str(v) for v in row) + "\n")
            f.write("END\n")
        gmax_arb = arb(m_max) / (1 << R_SHIFT)
        print(f"    rtab_sha256={sha256_file(rtab_path)} gmax={gmax_arb.str(12)} ({time.monotonic()-t0:.2f}s)")

        t0 = time.monotonic()
        print("[4] Checking exact z=0 derivative BCs, z=0/2 BCs, 1D pole slack, and integrating Z(alpha, beta) in arb")
        Z_ubs, min_pole_rel = integrate_Z_and_check_poles(cert)
        print(f"    min_pole_rel_slack >= {min_pole_rel.str(10)} ({time.monotonic()-t0:.2f}s)")
        for (aq, bq, zu) in Z_ubs:
            print(f"    Z_ub({aq}, {bq}) <= {zu.str(12)}")

        t0 = time.monotonic()
        bin_path = os.path.join(tmpdir, "verify_pde")
        cmd = [
            args.cxx, "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
            "-frounding-math", "-ffp-contract=off", "-mno-fma",
            "-mfpmath=sse", "-msse2", "-fno-fast-math", "-fno-math-errno",
            "-pthread", "-I", here, cpp_path, "-o", bin_path,
        ]
        print(f"[5] Compiling and running C++17 FE_UPWARD Jet3 3D PDE verifier (r_cut={r_cut}, max_boxes={max_boxes})")
        cp = subprocess.run(cmd, capture_output=True, text=True)
        require(cp.returncode == 0, f"compilation failed:\n{cp.stderr}")
        n_st = check_cpp_selftest(bin_path)
        print(f"    compiled cleanly (-Wall -Wextra -Werror); self-test {n_st}/{n_st} verified in 256-bit arb")

        tight_path = os.path.join(tmpdir, "tight.txt")
        t_pde = time.monotonic()
        rcmd = [
            bin_path, cert_path, "--rtab", rtab_path,
            "--threads", str(threads), "--max-boxes", str(max_boxes),
            "--r-cut-num", str(r_cut.numerator), "--r-cut-den", str(r_cut.denominator),
            "--dump-tight", tight_path,
        ]
        rp = subprocess.run(rcmd, capture_output=True, text=True)
        for ln in rp.stdout.splitlines():
            print(f"    {ln}")
        if rp.returncode != 0:
            if rp.stderr.strip():
                print(f"    stderr: {rp.stderr.strip()}")
            raise VerificationError(f"verify_pde exited with code {rp.returncode}")
        out_lines = [ln.strip() for ln in rp.stdout.splitlines() if ln.strip()]
        require(out_lines and out_lines[-1] == "PDE_VERIFIED", "missing PDE_VERIFIED")
        pt_lines = [ln for ln in out_lines if ln.startswith("POINT ")]
        require(len(pt_lines) == len(cert["pts"]), "POINT line count mismatch")
        tot_lines = [ln for ln in out_lines if ln.startswith(f"TOTAL nsol={nsol} ")]
        require(len(tot_lines) == 1, "TOTAL nsol mismatch")
        print(f"    C++ PDE time: {time.monotonic()-t_pde:.2f}s (compile+run {time.monotonic()-t0:.2f}s)")

        t0 = time.monotonic()
        print(f"[6] Independently re-verifying all {2*nsol} tightest leaf boxes in {prec}-bit arb")
        n_tb = check_tight_boxes_arb(cert, m_tab, tight_path, r_cut)
        print(f"    OK ({n_tb}/{n_tb} tightest leaf boxes verified in arb, {time.monotonic()-t0:.2f}s)")

    t0 = time.monotonic()
    print(f"[7] Computing 1D transfer-matrix bounds for Z(0, beta) and E[exp(-{cert['gamma_max']} T_w)] (M={M_1D})")
    betas0 = sorted(set([b for b in Z0_BETAS_BASE if b <= cert["gamma_max"]] +
                        [Fraction(0, 1), Fraction(cert["gamma_max"], 1)]))
    z0_list, tail_ub = compute_1d_bounds_arb(betas0, cert["gamma_max"])
    print(f"    E[exp(-{cert['gamma_max']} T_w)] <= {tail_ub.str(12)} ({len(z0_list)} Z(0, beta) points, {time.monotonic()-t0:.2f}s)")
    for (_, bq, zu) in z0_list:
        print(f"    Z_ub(0, {bq}) <= {zu.str(12)}")

    t0 = time.monotonic()
    print(f"[8] Computing P(E > e) on [{E_MIN}, {E_MAX}] ({E_STEPS} steps) and final xi_3(1, 1) bound")
    all_pts = z0_list + Z_ubs
    es_q, pubs, eg_ub, lam_lb, delta_lb, xi_ub, lam2_lb = compute_final_bound_arb(
        all_pts, tail_ub, cert["lamG"], cert["s_exp"], cert["gamma_max"]
    )
    for ev in (3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30):
        idx = es_q.index(Fraction(ev, 1))
        print(f"    P(E > {ev:2d}) <= {pubs[idx].str(10)}")
    print(f"    consistency Lambda(2) >= {lam2_lb.str(10)} (must be <= 1)")
    require(lam2_lb <= 1, "consistency check Lambda(2) <= 1 failed")
    print(f"    E[exp(-2*s*psi(E))] <= {eg_ub.str(12)}")
    print(f"    Lambda({cert['s_exp']}) >= {lam_lb.str(12)}")
    print(f"    delta >= {delta_lb.str(12)}")
    print(f"    xi_3(1, 1) <= {xi_ub.str(12)}")
    xi_cl = q_to_arb(cert["xi_claim"])
    margin = (xi_cl - xi_ub).lower()
    print(f"    xi_claim = {cert['xi_claim']} = {xi_cl.str(12)}, margin = xi_claim - xi_ub >= {margin.str(12)} ({time.monotonic()-t0:.2f}s)")
    require(xi_ub <= xi_cl and margin > 0, f"xi_ub exceeds xi_claim ({cert['xi_claim']})")
    print(f"Total time: {time.monotonic()-t_all:.2f}s")
    print("VERIFIED")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        print("NOT VERIFIED")
        sys.exit(1)
