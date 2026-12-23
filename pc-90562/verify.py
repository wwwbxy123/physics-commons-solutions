#!/usr/bin/env python3
"""Rigorous ball-arithmetic verifier for PC-90562.

Certifies the existence of a globally regular, horizonless, asymptotically flat,
stationary and axisymmetric rotating Einstein-Vlasov equilibrium with a nonempty
ergoregion, for the distribution ansatz

    f(x, p) = K_f * (E_0 - E)_+^3 * (L_z - L_0)_+^3,   L_0 = 3/5.

Uses only the Python standard library and python-flint (arb ball arithmetic).
No floating-point arithmetic, external numerical solvers, or assertions are used.
"""

import argparse
import concurrent.futures
import hashlib
import json
import multiprocessing
import os
import re
import sys
import time

from flint import arb, arb_mat, arb_poly, arb_series, ctx

SCHEMA = "pc90562-ev-ergoregion-v1"
_INT_RE = re.compile(r"(?:0|-?[1-9][0-9]*)\Z")
_POS_INT_RE = re.compile(r"[1-9][0-9]*\Z")

# Exact parity table for the 36 nonzero linearized coefficients on [0, pi/2]^2.
# (name, phi_parity in {'c', 's'}, theta_parity in {'ce', 'se', 'so', 'co'})
COEFF_SPECS = (
    ("c_00_0", "c", "ce"), ("c_00_r", "s", "ce"), ("c_00_t", "s", "se"),
    ("c_10_0", "s", "so"), ("c_10_r", "c", "so"), ("c_10_t", "c", "co"),
    ("c_20_0", "c", "ce"),
    ("c_30_0", "c", "ce"), ("c_30_r", "s", "ce"), ("c_30_t", "s", "se"),
    ("c_01_0", "c", "ce"), ("c_01_r", "c", "so"), ("c_01_t", "c", "co"),
    ("c_11_0", "c", "ce"), ("c_11_r", "s", "ce"), ("c_11_t", "s", "se"),
    ("c_21_0", "c", "ce"),
    ("c_31_0", "c", "ce"), ("c_31_r", "c", "so"), ("c_31_t", "c", "co"),
    ("c_02_0", "c", "ce"), ("c_02_r", "s", "ce"), ("c_02_t", "s", "se"),
    ("c_12_0", "s", "so"), ("c_12_r", "c", "so"), ("c_12_t", "c", "co"),
    ("c_22_0", "c", "ce"),
    ("c_32_0", "c", "ce"),
    ("c_03_0", "c", "ce"), ("c_13_0", "c", "ce"),
    ("c_23_0", "c", "ce"), ("c_33_0", "c", "ce"),
    ("c_0E", "c", "ce"), ("c_1E", "c", "ce"),
    ("c_2E", "c", "ce"), ("c_3E", "c", "ce"),
)
COEFF_NAMES = tuple(nm for nm, _, _ in COEFF_SPECS)

CERT_KEYS = frozenset((
    "schema", "k_poly", "l_poly", "L0_num", "L0_den",
    "y_star_num", "y_star_den", "sE_num", "sE_den",
    "scap", "Ku", "Nl", "scale_u_exp", "E0_bar", "K_bar", "coeffs",
    "N_nu", "N_w", "N_b", "N_xi", "Kh", "Mg", "a_g",
    "scale_p_exp", "Mc", "Mt", "lin_poly", "My", "inv_1py",
    "Qc", "Qt", "scale_gl_exp", "gl_c_hint", "gl_t_hint",
    "sig_num", "sig_den", "r0_num", "r0_den",
    "witness_rho_num", "witness_rho_den",
))

# Hardcoded grid/order constants for deterministic certification.
P_RES = 7
P_LIN = 6
NT_COARSE = 64
NTH_COARSE = 32
NT_BOX = 256
NTH_BOX = 128
N_TL_JET = 8
N_TL_BOX = 8
N_JET_T = 4
N_JET_TH = 2
NP_ESUP = 256
NT_ESUP = 128
MAX_SUB = 32

# Module-level state populated before forking read-only worker processes.
_SHARED = {}


class VerifyError(Exception):
    """Raised whenever any schema, finiteness, or mathematical check fails."""


def require(cond, msg):
    if not cond:
        raise VerifyError(msg)


def fin(x, msg="non-finite arb"):
    if not x.is_finite():
        raise VerifyError(msg)
    return x


def ub(x, msg="non-finite upper bound"):
    return fin(x, msg).upper()


def lb(x, msg="non-finite lower bound"):
    return fin(x, msg).lower()


def aub(x, msg="non-finite abs upper bound"):
    return fin(x, msg).abs_upper()


def iv(a, b):
    return fin(a).union(fin(b))


def rat(p, q):
    return arb(p) / arb(q)


def max_ub(a, b):
    return ub(fin(a).max(fin(b)))


def min_lb(a, b):
    return lb(fin(a).min(fin(b)))


def req_lt(a, b, msg):
    fin(a, msg)
    fin(b, msg)
    if not (a < b):
        raise VerifyError(msg)


def req_le(a, b, msg):
    fin(a, msg)
    fin(b, msg)
    if not (a <= b):
        raise VerifyError(msg)


def req_gt(a, b, msg):
    fin(a, msg)
    fin(b, msg)
    if not (a > b):
        raise VerifyError(msg)


def req_ge(a, b, msg):
    fin(a, msg)
    fin(b, msg)
    if not (a >= b):
        raise VerifyError(msg)


def s_fin(s, n, msg="invalid arb_series"):
    if s.prec < n:
        raise VerifyError(f"{msg}: prec {s.prec} < {n}")
    for k in range(n):
        if not s[k].is_finite():
            raise VerifyError(f"{msg}: coeff {k} non-finite")
    return s


def ifact(n):
    r = 1
    for k in range(2, n + 1):
        r *= k
    return r


def _arb_to_exact_pair(x):
    """Serialize an exact finite arb (zero radius) as (mantissa, exp) ints."""
    m, e = x.man_exp()
    return (int(m), int(e))


def _exact_pair_to_arb(m, e):
    if m == 0:
        return arb(0)
    if e >= 0:
        return arb(m) * (arb(2) ** e)
    ne = -e
    return arb(m) / (arb(2) ** ne)


def pack_arb(x):
    fin(x, "pack_arb non-finite")
    ml, el = _arb_to_exact_pair(x.lower())
    mh, eh = _arb_to_exact_pair(x.upper())
    return (ml, el, mh, eh)


def unpack_arb(t):
    return _exact_pair_to_arb(t[0], t[1]).union(_exact_pair_to_arb(t[2], t[3]))


def pack_mat(M):
    nr, nc = M.nrows(), M.ncols()
    out = [pack_arb(v) for v in M.entries()]
    return (nr, nc, out)


def unpack_mat(pkt):
    nr, nc, data = pkt
    return arb_mat(nr, nc, [unpack_arb(t) for t in data])


def _ceil_div(a, b):
    return -((-a) // b)


def _dyadic_to_int_scaled(m, e, dec_exp, round_up):
    """Return ceil (or floor) of (m * 2^e) * 10^dec_exp using exact integers."""
    num = m
    den = 1
    if e >= 0:
        num <<= e
    else:
        den <<= (-e)
    if dec_exp >= 0:
        num *= 10 ** dec_exp
    else:
        nd = -dec_exp
        den *= 10 ** nd
    return _ceil_div(num, den) if round_up else (num // den)


def fmt_fix(x, digits, round_up):
    """Strictly outward-rounded fixed-point decimal string of an arb bound."""
    pt = ub(x) if round_up else lb(x)
    m, e = _arb_to_exact_pair(pt)
    q = _dyadic_to_int_scaled(m, e, digits, round_up)
    sign = "-" if q < 0 else ""
    aq = -q if q < 0 else q
    scale = 10 ** digits
    ip, fp = divmod(aq, scale)
    return f"{sign}{ip}.{fp:0{digits}d}"


def fmt_sci_ub(x, digits=6):
    """Strictly upward-rounded scientific-notation string for nonnegative x."""
    pt = ub(x)
    req_ge(pt, arb(0), "fmt_sci_ub expects nonnegative upper bound")
    m, e = _arb_to_exact_pair(pt)
    if m == 0:
        return "0." + ("0" * digits) + "e+00"
    # Find integer k such that 10^k <= m * 2^e < 10^{k+1}.
    # Start from rough integer estimate of log10(2) ~ 30103 / 100000.
    b = m.bit_length() - 1 + e
    k = (b * 30103) // 100000
    while _dyadic_to_int_scaled(m, e, -k, False) < 1:
        k -= 1
    while _dyadic_to_int_scaled(m, e, -k, False) >= 10:
        k += 1
    q = _dyadic_to_int_scaled(m, e, digits - k, True)
    if q >= 10 ** (digits + 1):
        k += 1
        q = _dyadic_to_int_scaled(m, e, digits - k, True)
    ip, fp = divmod(q, 10 ** digits)
    return f"{ip}.{fp:0{digits}d}e{k:+03d}"


def fmt_elapsed(ns):
    ms = (ns + 500000) // 1000000
    return f"{ms // 1000}.{ms % 1000:03d}"


# ---------------------------------------------------------------------------
# Step [1]: Strict JSON parsing and schema validation
# ---------------------------------------------------------------------------

def _no_dup_pairs(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            raise VerifyError(f"duplicate JSON key: {k!r}")
        d[k] = v
    return d


def _reject_float(s):
    raise VerifyError(f"JSON float forbidden: {s!r}")


def _reject_const(s):
    raise VerifyError(f"JSON constant forbidden: {s!r}")


def _req_int(v, name):
    if type(v) is not int:
        raise VerifyError(f"{name} must be a JSON integer (not bool/str)")
    return v


def _req_int_str(v, name):
    if type(v) is not str or _INT_RE.fullmatch(v) is None:
        raise VerifyError(f"{name} must be a canonical integer string")
    return int(v)


def _parse_pos_int_arg(s):
    if _POS_INT_RE.fullmatch(s) is None:
        raise argparse.ArgumentTypeError(f"invalid positive integer: {s!r}")
    return int(s)


def load_certificate(path):
    try:
        with open(path, "rb") as fh:
            raw = fh.read()
    except OSError as exc:
        raise VerifyError(f"cannot read certificate: {exc}") from exc
    sha = hashlib.sha256(raw).hexdigest()
    try:
        text = raw.decode("utf-8")
        obj = json.loads(
            text,
            object_pairs_hook=_no_dup_pairs,
            parse_float=_reject_float,
            parse_constant=_reject_const,
        )
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise VerifyError(f"invalid JSON: {exc}") from exc

    require(type(obj) is dict, "certificate root must be a JSON object")
    require(frozenset(obj.keys()) == CERT_KEYS, "certificate key set mismatch")
    require(obj["schema"] == SCHEMA, "schema mismatch")
    require(_req_int(obj["k_poly"], "k_poly") == 3, "k_poly must be 3")
    require(_req_int(obj["l_poly"], "l_poly") == 3, "l_poly must be 3")
    require(_req_int(obj["L0_num"], "L0_num") == 3, "L0_num must be 3")
    require(_req_int(obj["L0_den"], "L0_den") == 5, "L0_den must be 5")
    require(_req_int(obj["scap"], "scap") == 2, "scap must be 2")

    ys_n = _req_int(obj["y_star_num"], "y_star_num")
    ys_d = _req_int(obj["y_star_den"], "y_star_den")
    require(0 < ys_n < ys_d, "y_star must lie in (0, 1)")
    sE_n = _req_int(obj["sE_num"], "sE_num")
    sE_d = _req_int(obj["sE_den"], "sE_den")
    require(sE_n > 0 and sE_d > 0, "sE must be positive")
    r0_n = _req_int(obj["r0_num"], "r0_num")
    r0_d = _req_int(obj["r0_den"], "r0_den")
    require(r0_n > 0 and r0_d > 0, "r0 must be positive")
    wr_n = _req_int(obj["witness_rho_num"], "witness_rho_num")
    wr_d = _req_int(obj["witness_rho_den"], "witness_rho_den")
    require(wr_n > 0 and wr_d > 0, "witness_rho must be positive")

    Ku = _req_int(obj["Ku"], "Ku")
    Nl = _req_int(obj["Nl"], "Nl")
    require(12 <= Ku <= 512 and 1 <= Nl <= 256, "Ku/Nl out of range")
    su = _req_int(obj["scale_u_exp"], "scale_u_exp")
    sp = _req_int(obj["scale_p_exp"], "scale_p_exp")
    sg = _req_int(obj["scale_gl_exp"], "scale_gl_exp")
    require(1 <= su <= 40 and 1 <= sp <= 40 and 1 <= sg <= 40, "scale_exp out of range")

    E0_i = _req_int_str(obj["E0_bar"], "E0_bar")
    K_i = _req_int_str(obj["K_bar"], "K_bar")
    require(E0_i > 0 and K_i > 0, "E0_bar and K_bar must be positive")

    coeffs_raw = obj["coeffs"]
    require(type(coeffs_raw) is dict, "coeffs must be an object")
    require(frozenset(coeffs_raw.keys()) == frozenset(("nu", "b", "om", "gam")),
            "coeffs key set mismatch")
    coeffs = {}
    for kind in ("nu", "b", "om", "gam"):
        lst = coeffs_raw[kind]
        require(type(lst) is list and len(lst) == Nl, f"coeffs[{kind}] length mismatch")
        parsed = []
        for idx, row in enumerate(lst):
            l = idx + 1 if kind == "gam" else idx
            lead = 1 if (l == 0 and kind != "gam") else 0
            exp_len = max(12, Ku - l) + lead
            require(type(row) is list and len(row) == exp_len,
                    f"coeffs[{kind}][{idx}] length mismatch")
            parsed.append([_req_int_str(z, f"coeffs[{kind}][{idx}]") for z in row])
        coeffs[kind] = parsed

    N_nu = _req_int(obj["N_nu"], "N_nu")
    N_w = _req_int(obj["N_w"], "N_w")
    N_b = _req_int(obj["N_b"], "N_b")
    N_xi = _req_int(obj["N_xi"], "N_xi")
    for nm, val in (("N_nu", N_nu), ("N_w", N_w), ("N_b", N_b), ("N_xi", N_xi)):
        require(1 <= val <= 128, f"{nm} out of range")

    Kh = _req_int(obj["Kh"], "Kh")
    Mg = _req_int(obj["Mg"], "Mg")
    require(1 <= Mg < Kh <= 128, "require 1 <= Mg < Kh <= 128")
    ag_raw = obj["a_g"]
    require(type(ag_raw) is list and len(ag_raw) == Mg + 1, "a_g length mismatch")
    a_g = [_req_int_str(z, "a_g") for z in ag_raw]

    Mc = _req_int(obj["Mc"], "Mc")
    Mt = _req_int(obj["Mt"], "Mt")
    My = _req_int(obj["My"], "My")
    require(1 <= Mc <= 512 and 1 <= Mt <= 256 and 1 <= My <= 128, "Mc/Mt/My out of range")

    lp_raw = obj["lin_poly"]
    require(type(lp_raw) is dict and frozenset(lp_raw.keys()) == frozenset(COEFF_NAMES),
            "lin_poly key set mismatch")
    lin_poly = {}
    for nm, pc, pt in COEFF_SPECS:
        nr = Mc + 1 if pc == "c" else Mc
        nc = Mt + 1 if pt == "ce" else Mt
        mat = lp_raw[nm]
        require(type(mat) is list and len(mat) == nr, f"lin_poly[{nm}] row mismatch")
        rows = []
        for row in mat:
            require(type(row) is list and len(row) == nc, f"lin_poly[{nm}] col mismatch")
            rows.append([_req_int(z, f"lin_poly[{nm}]") for z in row])
        lin_poly[nm] = rows

    iy_raw = obj["inv_1py"]
    require(type(iy_raw) is list and len(iy_raw) == Kh + Mg, "inv_1py length mismatch")
    inv_1py = []
    for k, row in enumerate(iy_raw):
        require(type(row) is list and len(row) == My + 1, f"inv_1py[{k}] length mismatch")
        inv_1py.append([_req_int(z, f"inv_1py[{k}]") for z in row])

    Qc = _req_int(obj["Qc"], "Qc")
    Qt = _req_int(obj["Qt"], "Qt")
    require(16 <= Qc <= 2048 and 16 <= Qt <= 2048, "Qc/Qt out of range")
    gl_c = obj["gl_c_hint"]
    gl_t = obj["gl_t_hint"]
    require(type(gl_c) is list and len(gl_c) == Qc, "gl_c_hint length mismatch")
    require(type(gl_t) is list and len(gl_t) == Qt, "gl_t_hint length mismatch")
    gl_c = [_req_int(z, "gl_c_hint") for z in gl_c]
    gl_t = [_req_int(z, "gl_t_hint") for z in gl_t]

    sn = obj["sig_num"]
    sd = obj["sig_den"]
    require(type(sn) is list and len(sn) == 5 and type(sd) is list and len(sd) == 5,
            "sig_num/sig_den length mismatch")
    sn = [_req_int(z, "sig_num") for z in sn]
    sd = [_req_int(z, "sig_den") for z in sd]
    for a, b in zip(sn, sd):
        require(a > 0 and b > 0, "sig entries must be positive")

    return {
        "sha256": sha,
        "L0": rat(3, 5),
        "y_star": rat(ys_n, ys_d), "y_star_pair": (ys_n, ys_d),
        "sE": rat(sE_n, sE_d),
        "r0": rat(r0_n, r0_d), "r0_pair": (r0_n, r0_d),
        "witness_rho": rat(wr_n, wr_d), "witness_rho_pair": (wr_n, wr_d),
        "Ku": Ku, "Nl": Nl, "su": su, "sp": sp, "sg": sg,
        "E0_i": E0_i, "K_i": K_i, "coeffs": coeffs,
        "N_nu": N_nu, "N_w": N_w, "N_b": N_b, "N_xi": N_xi,
        "Kh": Kh, "Mg": Mg, "a_g_i": a_g,
        "Mc": Mc, "Mt": Mt, "My": My,
        "lin_poly_i": lin_poly, "inv_1py_i": inv_1py,
        "Qc": Qc, "Qt": Qt, "gl_c": gl_c, "gl_t": gl_t,
        "sig": [rat(a, b) for a, b in zip(sn, sd)],
    }


# ---------------------------------------------------------------------------
# Step [2]: Certified Gauss-Legendre, Chebyshev-Gauss, and basis tables
# ---------------------------------------------------------------------------

def _legendre_cos_eval(terms, th):
    """Evaluate (P_Q(cos th), d/dth P_Q(cos th)) from exact positive cosine series."""
    pv = arb(0)
    dpv = arb(0)
    for r, cr in terms:
        if r == 0:
            pv += cr
        else:
            rt = r * th
            pv += cr * rt.cos()
            dpv -= (r * cr) * rt.sin()
    return pv, dpv


def certify_gl(Q, hints, scale_exp):
    """Certify all Q Gauss-Legendre nodes and weights mapped to [0, pi/2].

    Uses the exact Fourier-cosine expansion P_Q(cos th) = C_Q^{(1/2)}(cos th)
    (all positive coefficients, zero recurrence wrapping) and
    (1 - x^2) P_Q'(x)^2 = (d/dth P_Q(cos th))^2 for x = cos(th), th in (0, pi).
    """
    sc = arb(10 ** scale_exp)
    pi = arb.pi()
    terms = sorted(gegenbauer_cos_coeffs(Q, rat(1, 2)).items())
    tiny = arb(1) / (arb(2) ** max(32, ctx.prec - 24))
    xs = []
    ws = []
    prev_x_hi = arb(-1)
    for q, h in enumerate(hints):
        x0 = (arb(h) / sc).mid()
        req_gt(x0, arb(-1), f"GL hint {q} <= -1")
        req_lt(x0, arb(1), f"GL hint {q} >= 1")
        th = fin(x0.acos(), f"GL hint {q} acos").mid()
        for _ in range(12):
            pv, dpv = _legendre_cos_eval(terms, th)
            require(dpv.is_finite() and not dpv.contains(0), f"GL Newton zero deriv at {q}")
            step = pv / dpv
            th = (th - step).mid()
            if aub(step) < tiny:
                break
        pv, dpv = _legendre_cos_eval(terms, th)
        require(dpv.is_finite() and not dpv.contains(0), f"GL deriv contains 0 at {q}")
        eps = arb(16) * aub(pv / dpv) + tiny
        th_lo = lb(th - eps)
        th_hi = ub(th + eps)
        req_gt(th_lo, arb(0), f"GL angle {q} <= 0")
        req_lt(th_hi, pi, f"GL angle {q} >= pi")
        p_lo, _ = _legendre_cos_eval(terms, th_lo)
        p_hi, _ = _legendre_cos_eval(terms, th_hi)
        req_lt(p_lo * p_hi, arb(0), f"GL IVT bracket failed at {q}")
        th_q = iv(th_lo, th_hi)
        xq = th_q.cos()
        req_gt(lb(xq), prev_x_hi, f"GL roots not strictly ordered at {q}")
        req_lt(ub(xq), arb(1), f"GL root {q} >= 1")
        _, dpq = _legendre_cos_eval(terms, th_q)
        require(dpq.is_finite() and not dpq.contains(0), f"GL interval deriv 0 at {q}")
        wq = arb(2) / (dpq * dpq)
        req_gt(wq, arb(0), f"GL weight non-positive at {q}")
        xs.append(xq)
        ws.append(wq)
        prev_x_hi = ub(xq)
    pi4 = pi / arb(4)
    nodes = [pi4 * (xq + arb(1)) for xq in xs]
    weights = [pi4 * wq for wq in ws]
    wsum = sum(weights, arb(0))
    req_lt(aub(wsum - pi / arb(2)), rat(1, 10 ** 20), "GL weight sum check failed")
    return nodes, weights


def certify_cheb_gauss(p, n_sub=512):
    """Return (nodes on [-1,1], Fejer-1 weights, certified Lambda_p upper bound)."""
    pi = arb.pi()
    nodes = [((2 * k + 1) * pi / arb(2 * p)).cos() for k in range(p)]
    denoms = []
    fejer = []
    for k in range(p):
        d = arb(1)
        poly = arb_poly([arb(1)])
        for j in range(p):
            if j != k:
                d *= nodes[k] - nodes[j]
                poly *= arb_poly([-nodes[j], arb(1)])
        denoms.append(d)
        ip = poly.integral()
        fejer.append(fin((ip(arb(1)) - ip(arb(-1))) / d))
    # By symmetry of Chebyshev-Gauss nodes, max_{[-1,1]} = max_{[0,1]}.
    lam = arb(0)
    for i in range(n_sub):
        x = iv(rat(i, n_sub), rat(i + 1, n_sub))
        s = arb(0)
        for k in range(p):
            num = arb(1)
            for j in range(p):
                if j != k:
                    num *= x - nodes[j]
            s += aub(num / denoms[k])
        lam = max_ub(lam, s)
    return nodes, fejer, lam


def chebder_coeffs(c):
    """Exact Chebyshev derivative coefficients of sum c[k] T_k(x) w.r.t. x."""
    n = len(c)
    d = [arb(0)] * n
    if n <= 1:
        return d
    d[n - 2] = 2 * (n - 1) * c[n - 1]
    for k in range(n - 3, 0, -1):
        d[k] = d[k + 2] + 2 * (k + 1) * c[k + 1]
    d[0] = (d[2] if n > 2 else arb(0)) / arb(2) + c[1]
    return d


def gegenbauer_cos_coeffs(m, a):
    """Return dict r -> coeff such that C_m^{(a)}(cos th) = sum_r coeff * cos(r th)."""
    # (a)_j / j! for j = 0..m
    poch = [arb(1)] * (m + 1)
    for j in range(1, m + 1):
        poch[j] = poch[j - 1] * (a + (j - 1)) / arb(j)
    out = {}
    for j in range(m + 1):
        r = abs(m - 2 * j)
        out[r] = out.get(r, arb(0)) + poch[j] * poch[m - j]
    return out


def build_beta_moments(n_sub):
    """Precompute exact int_{t0}^{t1} t^a (1-t)^b dt for a in 0..3, b in 2..6."""
    # Expand (1-t)^b with exact binomial coefficients.
    subs = []
    for j in range(n_sub):
        t0 = rat(j, n_sub)
        t1 = rat(j + 1, n_sub)
        t_iv = iv(t0, t1)
        w = {}
        for a in range(0, 4):
            for b in range(2, 7):
                # Compute in exact rational integer arithmetic to avoid cancellation:
                # int_{j/N}^{(j+1)/N} t^a (1-t)^b dt.
                num = 0
                den = 1
                binom = 1
                for r in range(b + 1):
                    pw = a + r + 1
                    tn = binom * ((j + 1) ** pw - j ** pw)
                    if r % 2 == 1:
                        tn = -tn
                    td = pw * (n_sub ** pw)
                    num = num * td + tn * den
                    den = den * td
                    binom = binom * (b - r) // (r + 1)
                require(num > 0 and den > 0, "beta moment non-positive")
                s = rat(num, den)
                req_gt(s, arb(0), "beta moment non-positive")
                w[(a, b)] = s
        subs.append((t_iv, w))
    return subs


def phi_of_t_pt(t):
    """Compute phi_c = arccos(cos^2(t/2)) in [0, pi/2] without acos boundary issues."""
    ht = t / arb(2)
    ch = ht.cos()
    sh = ht.sin()
    u = ch * ch
    v = sh * (arb(1) + u).sqrt()
    if u >= v:
        return fin((v / u).atan())
    if v >= u:
        return fin(arb.pi() / arb(2) - (u / v).atan())
    return fin((v / u).atan())


def phi_of_t_iv(ta, tb):
    return iv(phi_of_t_pt(ta), phi_of_t_pt(tb))


def build_model(cert):
    """Precompute arb_mat tables for bar_u, angular bases, and lin_poly."""
    Ku, Nl = cert["Ku"], cert["Nl"]
    sc_u = arb(10 ** cert["su"])
    sc_p = arb(10 ** cert["sp"])
    E0_bar = arb(cert["E0_i"]) / sc_u
    K_bar = arb(cert["K_i"]) / sc_u
    a_g = [arb(z) / sc_u for z in cert["a_g_i"]]
    a_g_l1 = sum((aub(z) for z in a_g), arb(0))

    rad = {}
    for kind in ("nu", "b", "om", "gam"):
        Cq = arb_mat(Ku, Nl)
        Cqx = arb_mat(Ku, Nl)
        Ck2 = arb_mat(Ku, Nl)
        lead0 = arb(0)
        for idx in range(Nl):
            l = idx + 1 if kind == "gam" else idx
            row = cert["coeffs"][kind][idx]
            if l == 0 and kind != "gam":
                lead0 = arb(row[0]) / sc_u
                vals = [arb(z) / sc_u for z in row[1:]]
            else:
                vals = [arb(z) / sc_u for z in row]
            cx = chebder_coeffs(vals)
            for k, vk in enumerate(vals):
                Cq[k, idx] = vk
                Cqx[k, idx] = cx[k]
                Ck2[k, idx] = (k * k) * vk
        rad[kind] = (Cq, Cqx, Ck2, lead0)

    # Angular bases expanded in cos(2*r*th), r = 0..Nl.
    nr_ang = Nl + 1
    ang = {}
    pi = arb.pi()
    for kind in ("nu", "b", "om", "gam"):
        Yc = arb_mat(Nl, nr_ang)
        if kind == "nu":
            for l in range(Nl):
                L = 2 * l
                nm = arb(2 * L + 1).sqrt()
                for r, cv in gegenbauer_cos_coeffs(L, rat(1, 2)).items():
                    Yc[l, r // 2] = nm * cv
        elif kind == "b":
            nm = (arb(4) / pi).sqrt()
            Exc = arb_mat(Nl, nr_ang)  # cos(th) * (dY / sin(th))
            for l in range(Nl):
                L = 2 * l
                for r, cv in gegenbauer_cos_coeffs(L, arb(1)).items():
                    Yc[l, r // 2] = nm * cv
                if L > 0:
                    # dY / sin(th) = -2 * nm * C_{L-1}^{(2)}(cos th)
                    for r, cv in gegenbauer_cos_coeffs(L - 1, arb(2)).items():
                        val = -nm * cv  # 0.5 * (-2 * nm * cv)
                        Exc[l, (r - 1) // 2] += val
                        Exc[l, (r + 1) // 2] += val
            ang["b_ex"] = Exc
        elif kind == "om":
            for l in range(Nl):
                L = 2 * l
                nm = rat(2 * L + 3, (L + 1) * (L + 2)).sqrt()
                for r, cv in gegenbauer_cos_coeffs(L, rat(3, 2)).items():
                    Yc[l, r // 2] = nm * cv
        else:
            for idx in range(Nl):
                l = idx + 1
                Yc[idx, 0] = arb(1)
                Yc[idx, l] = arb(-1)
        ang[kind] = Yc
        if kind != "gam":
            # dY/dth = sum_{r=1..Nl} (-2*r * Yc[l, r]) * sin(2*r*th)
            dYs = arb_mat(Nl, nr_ang)
            for l in range(Nl):
                for r in range(1, nr_ang):
                    dYs[l, r] = (-2 * r) * Yc[l, r]
            ang[kind + "_d"] = dYs

    # Linearized trig polynomials and their l1 norms.
    lp_mat = {}
    lp_l1 = {}
    for nm, pc, pt in COEFF_SPECS:
        rows = cert["lin_poly_i"][nm]
        nr, nc = len(rows), len(rows[0])
        flat = []
        s = 0
        for row in rows:
            for z in row:
                flat.append(arb(z) / sc_p)
                s += abs(z)
        lp_mat[nm] = arb_mat(nr, nc, flat)
        lp_l1[nm] = ub(arb(s) / sc_p)

    # 1D Chebyshev Q_k(y1) ~ (1 + y1)^{-k}
    inv_1py = []
    inv_1py_l1 = []
    for row in cert["inv_1py_i"]:
        inv_1py.append([arb(z) / sc_p for z in row])
        inv_1py_l1.append(ub(arb(sum(abs(z) for z in row)) / sc_p))

    return {
        "cert": cert, "E0_bar": E0_bar, "K_bar": K_bar,
        "a_g": a_g, "a_g_l1": a_g_l1,
        "rad": rad, "ang": ang,
        "lp_mat": lp_mat, "lp_l1": lp_l1,
        "inv_1py": inv_1py, "inv_1py_l1": inv_1py_l1,
        "beta_jet": build_beta_moments(N_TL_JET),
        "beta_box": build_beta_moments(N_TL_BOX),
    }


def _cos_deriv_val(k, x, j, inv_fj):
    """(1/j!) d^j/dx^j cos(k*x) for arb x (point or interval)."""
    if k == 0:
        return arb(1) if j == 0 else arb(0)
    kx = k * x
    r = j & 3
    if r == 0:
        v = kx.cos()
    elif r == 1:
        v = -kx.sin()
    elif r == 2:
        v = -kx.cos()
    else:
        v = kx.sin()
    return v * (arb(k ** j) * inv_fj)


def _sin_deriv_val(k, x, j, inv_fj):
    """(1/j!) d^j/dx^j sin(k*x) for arb x (point or interval)."""
    if k == 0:
        return arb(0)
    kx = k * x
    r = j & 3
    if r == 0:
        v = kx.sin()
    elif r == 1:
        v = kx.cos()
    elif r == 2:
        v = -kx.sin()
    else:
        v = -kx.cos()
    return v * (arb(k ** j) * inv_fj)


def _kind_params(kind):
    if kind == "nu":
        return (3, 1, 3)
    if kind == "b":
        return (4, 2, 4)
    if kind == "om":
        return (5, 3, 4)
    return (2, 2, 2)


def eval_rad_modes_grid(model, ts, need_lap=True):
    """Evaluate radial mode matrices (len(ts), Nl) for each kind at arb list ts."""
    Ku, Nl = model["cert"]["Ku"], model["cert"]["Nl"]
    nt = len(ts)
    T_flat = []
    us = []
    vs = []
    v2s = []
    xs = []
    for t in ts:
        ht = t / arb(2)
        ch = ht.cos()
        sh = ht.sin()
        u = ch * ch
        one_u = arb(1) + u
        v2 = sh * sh * one_u
        v = sh * one_u.sqrt()
        us.append(u)
        vs.append(v)
        v2s.append(v2)
        xs.append(t.cos())
        T_flat.append(arb(1))
        for k in range(1, Ku):
            T_flat.append((k * t).cos())
    Tmat = arb_mat(nt, Ku, T_flat)
    out = {}
    for kind in ("nu", "b", "om", "gam"):
        d, pv, p = _kind_params(kind)
        dp = p - pv
        Cq, Cqx, Ck2, lead0 = model["rad"][kind]
        Q = Tmat * Cq
        need_d = (kind != "gam") or need_lap
        Qx = Tmat * Cqx if need_d else None
        Qk2 = Tmat * Ck2 if need_lap else None
        Fm = arb_mat(nt, Nl)
        Frm = arb_mat(nt, Nl) if kind != "gam" else None
        Ftm = arb_mat(nt, Nl) if kind != "gam" else None
        Lm = arb_mat(nt, Nl) if need_lap else None
        gex = [arb(0)] * nt if (kind == "gam" and need_lap) else None
        for i in range(nt):
            u = us[i]
            v2 = v2s[i]
            x = xs[i]
            u2 = u * u
            udp = arb(1) if dp == 0 else (u if dp == 1 else u2)
            uu1 = u * (arb(1) + u)
            v4 = v2 * v2
            for idx in range(Nl):
                l = idx + 1 if kind == "gam" else idx
                s = l if l < 2 else 2
                vs_ = arb(1) if s == 0 else (v2 if s == 1 else v4)
                vsm1 = arb(0) if s == 0 else (arb(1) if s == 1 else v2)
                q = Q[i, idx]
                fv = vs_ * udp * q
                if kind != "gam":
                    qx = Qx[i, idx]
                    qp = 2 * qx
                    frv = -udp * ((-2 * s) * u2 * vsm1 * q + vs_ * (p * q + u * qp))
                    ftv = vsm1 * udp * q if l >= 1 else arb(0)
                if need_lap:
                    qx = Qx[i, idx]
                    qk2 = Qk2[i, idx]
                    m = 2 * s + p
                    D = d + 4 * s
                    dlam = 2 * l * (2 * l + d - 2) - 2 * s * (2 * s + d - 2)
                    u2v2_qpp = uu1 * (x * qx - qk2)
                    c1 = (2 * m + 3 - D) - (2 * m + 3) * u2
                    c0 = m * ((m + 2 - D) - (m + 2) * u2)
                    lv = vs_ * (u2v2_qpp + u * c1 * (2 * qx) + c0 * q)
                    if dlam != 0:
                        lv -= dlam * vsm1 * q
                    if kind == "gam":
                        gex[i] += (4 * l * l) * vsm1 * q
                if l == 0 and kind != "gam":
                    fv += lead0
                    frv += (-pv) * lead0
                    if need_lap:
                        if kind == "nu":
                            lv += (-3) * lead0
                        elif kind == "b":
                            lv += (-8) * lead0
                        else:
                            lv += (-15) * lead0 * u
                Fm[i, idx] = fv
                if kind != "gam":
                    Frm[i, idx] = frv
                    Ftm[i, idx] = ftv
                if need_lap:
                    Lm[i, idx] = lv
        out[kind] = (Fm, Frm, Ftm, Lm, gex)
    return us, vs, v2s, out


def eval_ang_modes_grid(model, ths, need_bex=True):
    """Evaluate angular mode matrices (Nl, len(ths)) at arb list ths."""
    Nl = model["cert"]["Nl"]
    nr = Nl + 1
    nth = len(ths)
    cf = []
    sf = []
    for r in range(nr):
        if r == 0:
            cf.extend([arb(1)] * nth)
            sf.extend([arb(0)] * nth)
        else:
            k = 2 * r
            for th in ths:
                kt = k * th
                cf.append(kt.cos())
                sf.append(kt.sin())
    Cm = arb_mat(nr, nth, cf)
    Sm = arb_mat(nr, nth, sf)
    ang = model["ang"]
    out = {}
    for kind in ("nu", "b", "om", "gam"):
        Y = ang[kind] * Cm
        dY = ang[kind + "_d"] * Sm if kind != "gam" else None
        ex = ang["b_ex"] * Cm if (kind == "b" and need_bex) else None
        out[kind] = (Y, dY, ex)
    return out


def eval_bar_u_grid(rad_out, ang_out, need_lap=True):
    """Combine radial and angular mode matrices into 2D field arb_mats."""
    out = {}
    for kind in ("nu", "b", "om", "gam"):
        Fm, Frm, Ftm, Lm, gex = rad_out[kind]
        Y, dY, exY = ang_out[kind]
        F = Fm * Y
        Fr = Frm * Y if kind != "gam" else None
        Ft = Ftm * dY if kind != "gam" else None
        Lap = Lm * Y if need_lap else None
        ex = None
        if kind == "b" and need_lap:
            ex = Frm * Y + Ftm * exY
        elif kind == "gam" and need_lap:
            ex = gex
        out[kind] = (F, Fr, Ft, Lap, ex)
    return out


def _eval_rad_modes_tjet_raw(model, t_iv, order):
    """Return (u_s, v_s, v2_s, sin_t_s, dict of (order, Nl) arb_mats) for t-jet."""
    Ku, Nl = model["cert"]["Ku"], model["cert"]["Nl"]
    inv_f = [rat(1, ifact(j)) for j in range(order)]
    T_flat = []
    for j in range(order):
        ifj = inv_f[j]
        for k in range(Ku):
            T_flat.append(_cos_deriv_val(k, t_iv, j, ifj))
    Tmat = arb_mat(order, Ku, T_flat)
    t_s = arb_series([t_iv, arb(1)], order)
    ht_s = t_s / arb(2)
    ch_s = ht_s.cos()
    sh_s = ht_s.sin()
    u_s = ch_s * ch_s
    one_u = u_s + arb(1)
    v2_s = sh_s * sh_s * one_u
    v_s = sh_s * one_u.sqrt()
    x_s = t_s.cos()
    st_s = t_s.sin()
    u2_s = u_s * u_s
    uu1_s = u_s * one_u
    v4_s = v2_s * v2_s
    one_s = arb_series([arb(1)], order)
    zero_s = arb_series([arb(0)], order)

    def _put(M, idx, ser):
        s_fin(ser, order, "rad tjet")
        for j in range(order):
            M[j, idx] = ser[j]

    out = {}
    for kind in ("nu", "b", "om", "gam"):
        d, pv, p = _kind_params(kind)
        dp = p - pv
        udp = one_s if dp == 0 else (u_s if dp == 1 else u2_s)
        Cq, Cqx, Ck2, lead0 = model["rad"][kind]
        Q = Tmat * Cq
        Qx = Tmat * Cqx
        Qk2 = Tmat * Ck2
        Fm = arb_mat(order, Nl)
        Frm = arb_mat(order, Nl) if kind != "gam" else None
        Ftm = arb_mat(order, Nl) if kind != "gam" else None
        Lm = arb_mat(order, Nl)
        gex_s = zero_s if kind == "gam" else None
        for idx in range(Nl):
            l = idx + 1 if kind == "gam" else idx
            s = l if l < 2 else 2
            vs_ = one_s if s == 0 else (v2_s if s == 1 else v4_s)
            vsm1 = zero_s if s == 0 else (one_s if s == 1 else v2_s)
            q = arb_series([Q[j, idx] for j in range(order)], order)
            qx = arb_series([Qx[j, idx] for j in range(order)], order)
            qk2 = arb_series([Qk2[j, idx] for j in range(order)], order)
            qp = qx * arb(2)
            fv = vs_ * udp * q
            if kind != "gam":
                frv = -udp * (u2_s * vsm1 * q * arb(-2 * s) + vs_ * (q * arb(p) + u_s * qp))
                ftv = vsm1 * udp * q if l >= 1 else zero_s
            m = 2 * s + p
            D = d + 4 * s
            dlam = 2 * l * (2 * l + d - 2) - 2 * s * (2 * s + d - 2)
            u2v2_qpp = uu1_s * (x_s * qx - qk2)
            c1 = arb(2 * m + 3 - D) - u2_s * arb(2 * m + 3)
            c0 = arb(m * (m + 2 - D)) - u2_s * arb(m * (m + 2))
            lv = vs_ * (u2v2_qpp + u_s * c1 * qp + c0 * q)
            if dlam != 0:
                lv = lv - vsm1 * q * arb(dlam)
            if kind == "gam":
                gex_s = gex_s + vsm1 * q * arb(4 * l * l)
            if l == 0 and kind != "gam":
                fv = fv + lead0
                frv = frv + lead0 * arb(-pv)
                if kind == "nu":
                    lv = lv + lead0 * arb(-3)
                elif kind == "b":
                    lv = lv + lead0 * arb(-8)
                else:
                    lv = lv + u_s * (lead0 * arb(-15))
            _put(Fm, idx, fv)
            if kind != "gam":
                _put(Frm, idx, frv)
                _put(Ftm, idx, ftv)
            _put(Lm, idx, lv)
        gex = [gex_s[j] for j in range(order)] if kind == "gam" else None
        out[kind] = (Fm, Frm, Ftm, Lm, gex)
    return u_s, v_s, v2_s, st_s, out


def eval_rad_modes_tjet(model, t_iv, order, extra=0):
    """Return t-jet (order) with backward MVT centered-form tightening on intervals."""
    ot = order + extra
    if t_iv.is_exact() or ot < 2:
        return _eval_rad_modes_tjet_raw(model, t_iv, order)
    old_cap = ctx.cap
    if old_cap < ot:
        ctx.cap = ot
    try:
        u_s, v_s, v2_s, st_s, rj = _eval_rad_modes_tjet_raw(model, t_iv, ot)
        tm = t_iv.mid()
        dt = t_iv - tm
        _, _, _, _, rm = _eval_rad_modes_tjet_raw(model, tm, ot - 1)
        Nl = model["cert"]["Nl"]
        out = {}
        for kind in ("nu", "b", "om", "gam"):
            slots = []
            for slot in range(4):
                M = rj[kind][slot]
                if M is None:
                    slots.append(None)
                    continue
                Mm = rm[kind][slot]
                for j in range(ot - 2, -1, -1):
                    jp1 = arb(j + 1)
                    for c in range(Nl):
                        M[j, c] = fin(M[j, c].intersection(
                            Mm[j, c] + jp1 * M[j + 1, c] * dt))
                if extra > 0:
                    M = arb_mat(order, Nl, [
                        M[j, c] for j in range(order) for c in range(Nl)
                    ])
                slots.append(M)
            gex = rj[kind][4]
            if gex is not None:
                gm = rm[kind][4]
                for j in range(ot - 2, -1, -1):
                    gex[j] = fin(gex[j].intersection(
                        gm[j] + arb(j + 1) * gex[j + 1] * dt))
                if extra > 0:
                    gex = gex[:order]
            slots.append(gex)
            out[kind] = tuple(slots)
        if extra > 0:
            u_s = arb_series([u_s[j] for j in range(order)], order)
            v_s = arb_series([v_s[j] for j in range(order)], order)
            v2_s = arb_series([v2_s[j] for j in range(order)], order)
            st_s = arb_series([st_s[j] for j in range(order)], order)
        return u_s, v_s, v2_s, st_s, out
    finally:
        ctx.cap = old_cap


def _pos_sq_iv(x):
    """Tight enclosure of x^2 for an arb x (avoids negative lower bound in ball squaring)."""
    lo = lb(x)
    hi = ub(x)
    if lo >= arb(0):
        return iv(lo * lo, hi * hi)
    if hi <= arb(0):
        return iv(hi * hi, lo * lo)
    m = max_ub(-lo, hi)
    return iv(arb(0), m * m)


def _sq_series_tight(s, order):
    """Return s * s with coeff 0 tightened via _pos_sq_iv(s[0])."""
    p = s * s
    s_fin(p, order, "sq_series")
    return arb_series([_pos_sq_iv(s[0])] + [p[k] for k in range(1, order)], order)


def _inv_pos_series(s, order):
    """Tight reciprocal of a strictly positive arb_series via exact recurrence."""
    s_fin(s, order, "inv_pos_series in")
    lo = lb(s[0])
    hi = ub(s[0])
    req_gt(lo, arb(0), "inv_pos_series: coeff 0 <= 0")
    r0 = iv(arb(1) / hi, arb(1) / lo)
    r = [r0]
    for k in range(1, order):
        acc = arb(0)
        for j in range(1, k + 1):
            acc += s[j] * r[k - j]
        r.append(-acc * r0)
    return s_fin(arb_series(r, order), order, "inv_pos_series out")


def _sqrt_pos_series(s, order, lo_floor=None):
    """Tight square root of a strictly positive arb_series via exact recurrence."""
    s_fin(s, order, "sqrt_pos_series in")
    lo = lb(s[0])
    hi = ub(s[0])
    if lo_floor is not None and lo < lo_floor:
        lo = lo_floor
    req_gt(lo, arb(0), "sqrt_pos_series: coeff 0 <= 0")
    slo = lo.sqrt()
    shi = hi.sqrt()
    r0 = iv(slo, shi)
    inv_2r0 = iv(arb(1) / (arb(2) * shi), arb(1) / (arb(2) * slo))
    r = [r0]
    for k in range(1, order):
        acc = s[k]
        for j in range(1, k):
            acc -= r[j] * r[k - j]
        r.append(acc * inv_2r0)
    return s_fin(arb_series(r, order), order, "sqrt_pos_series out")


def _mul_nn_series(a, b, order, lo_a, hi_a, lo_b, hi_b):
    """Multiply two arb_series with known nonnegative coeff-0 bounds."""
    p = a * b
    return arb_series([iv(lo_a * lo_b, hi_a * hi_b)] + [p[k] for k in range(1, order)], order)


def _eval_ang_modes_thjet_raw(model, th_iv, order):
    """Return dict of (Nl, order) arb_mats for theta-jet on th_iv."""
    Nl = model["cert"]["Nl"]
    nr = Nl + 1
    inv_f = [rat(1, ifact(j)) for j in range(order)]
    cf = []
    sf = []
    for r in range(nr):
        k = 2 * r
        for j in range(order):
            cf.append(_cos_deriv_val(k, th_iv, j, inv_f[j]))
            sf.append(_sin_deriv_val(k, th_iv, j, inv_f[j]))
    Cm = arb_mat(nr, order, cf)
    Sm = arb_mat(nr, order, sf)
    ang = model["ang"]
    out = {}
    for kind in ("nu", "b", "om", "gam"):
        Y = ang[kind] * Cm
        dY = ang[kind + "_d"] * Sm if kind != "gam" else None
        ex = ang["b_ex"] * Cm if kind == "b" else None
        out[kind] = (Y, dY, ex)
    return out


def eval_ang_modes_thjet(model, th_iv, order, extra=0):
    """Return theta-jet (order) with backward MVT centered-form tightening on intervals."""
    ot = order + extra
    if th_iv.is_exact() or ot < 2:
        return _eval_ang_modes_thjet_raw(model, th_iv, order)
    aj = _eval_ang_modes_thjet_raw(model, th_iv, ot)
    thm = th_iv.mid()
    dth = th_iv - thm
    am = _eval_ang_modes_thjet_raw(model, thm, ot - 1)
    Nl = model["cert"]["Nl"]
    out = {}
    for kind in ("nu", "b", "om", "gam"):
        slots = []
        for slot in range(3):
            M = aj[kind][slot]
            if M is None:
                slots.append(None)
                continue
            Mm = am[kind][slot]
            for j in range(ot - 2, -1, -1):
                jp1 = arb(j + 1)
                for r in range(Nl):
                    M[r, j] = fin(M[r, j].intersection(
                        Mm[r, j] + jp1 * M[r, j + 1] * dth))
            if extra > 0:
                M = arb_mat(Nl, order, [
                    M[r, j] for r in range(Nl) for j in range(order)
                ])
            slots.append(M)
        out[kind] = tuple(slots)
    return out


# ---------------------------------------------------------------------------
# Exact matter integrals (k = l = 3): point, interval-box, and arb_series jet
# ---------------------------------------------------------------------------

def _qmul(p, q, v2p1):
    return (p[0] * q[0] + p[1] * q[1] * v2p1, p[0] * q[1] + p[1] * q[0])


def _qmul_u0(p, v2p1):
    return (p[1] * v2p1, p[0])


def _qmul_poly(p, r):
    return (p[0] * r, p[1] * r)


def _qadd(p, q):
    return (p[0] + q[0], p[1] + q[1])


def _qscale(p, c):
    return (p[0] * c, p[1] * c)


def _qint(p, Pm, Sm):
    a, b = p
    s = arb(0)
    for m in range(len(a)):
        s += a[m] * Pm[m]
    for m in range(len(b)):
        s += b[m] * Sm[m]
    return s


def _matter_beta_33(e, bv, v0, beta_subs, level=0):
    """Rigorous enclosure of I (level=0), +d1 (level=1), +d2 (level=2) for k=l=3.

    Requires bv > 0 and v0 > 0. Returns tuples of 4-lists (Ts, pp, pph, jh):
      I, and if level>=1: (Ie, Ib, Iv0), and if level>=2: (Iee, Ieb, Ibb, Iev, Ibv, Ivv).
    """
    z4 = lambda: [arb(0), arb(0), arb(0), arb(0)]
    req_gt(bv, arb(0), "matter_box_33: bv must be strictly positive")
    req_gt(v0, arb(0), "matter_box_33: v0 must be strictly positive")
    u0_0 = (arb(1) + v0 * v0).sqrt()
    if e <= arb(1) or u0_0 + bv * v0 >= e:
        if level == 0:
            return z4()
        if level == 1:
            return z4(), z4(), z4(), z4()
        return z4(), z4(), z4(), z4(), z4(), z4(), z4(), z4(), z4(), z4()
    req_gt(e, arb(1), "matter_box_33: e straddles 1 near support")
    e2 = _pos_sq_iv(e)
    bv2 = _pos_sq_iv(bv)
    disc = (e2 + bv2 - arb(1)).sqrt()
    vp = (e2 - arb(1)) / (e * bv + disc)
    s_raw = vp - v0
    if s_raw <= arb(0):
        if level == 0:
            return z4()
        if level == 1:
            return z4(), z4(), z4(), z4()
        return z4(), z4(), z4(), z4(), z4(), z4(), z4(), z4(), z4(), z4()
    s = s_raw if s_raw >= arb(0) else iv(arb(0), ub(s_raw))
    up = (arb(1) + _pos_sq_iv(vp)).sqrt()
    s_lo = lb(s) if s >= arb(0) else arb(0)
    s_hi = ub(s)
    s6 = iv(s_lo ** 6, s_hi ** 6)
    s7 = iv(s_lo ** 7, s_hi ** 7)
    s8 = iv(s_lo ** 8, s_hi ** 8)
    s9 = iv(s_lo ** 9, s_hi ** 9)
    s10 = iv(s_lo ** 10, s_hi ** 10)

    I = z4()
    Ie = z4(); Ib = z4(); Iv0 = z4()
    Iee = z4(); Ieb = z4(); Ibb = z4(); Iev = z4(); Ibv = z4(); Ivv = z4()
    i4 = rat(1, 4); i20 = rat(1, 20); i10 = rat(1, 10); i60 = rat(1, 60)
    i3 = rat(1, 3); i12 = rat(1, 12); i6 = rat(1, 6); i30 = rat(1, 30)
    i2 = rat(1, 2)

    for t_iv, w in beta_subs:
        v = v0 + s * t_iv
        v2 = _pos_sq_iv(v)
        u0 = (arb(1) + v2).sqrt()
        g = bv + (vp + v) / (up + u0)
        g2 = g * g; g3 = g2 * g; g4 = g3 * g; g5 = g4 * g; g6 = g5 * g
        c_t = arb(1) + 2 * v2

        # k=3, a=3: s^{4+b} * w[(3, b)] * g^b
        j0_33 = s8 * w[(3, 4)] * g4 * i4
        j1_33 = s8 * w[(3, 4)] * (u0 * g4 * i4) + s9 * w[(3, 5)] * (g5 * i20)
        j2_33 = s9 * w[(3, 5)] * (u0 * g5 * i10) + s10 * w[(3, 6)] * (g6 * i60)
        I[0] += c_t * j0_33 + 2 * j2_33
        I[1] += j2_33
        I[2] += v2 * j0_33
        I[3] += v * j1_33

        if level >= 1:
            # k=2, a=3: s^{4+b} * w[(3, b)]
            j0_23 = s7 * w[(3, 3)] * g3 * i3
            j1_23 = s7 * w[(3, 3)] * (u0 * g3 * i3) + s8 * w[(3, 4)] * (g4 * i12)
            j2_23 = s8 * w[(3, 4)] * (u0 * g4 * i6) + s9 * w[(3, 5)] * (g5 * i30)
            k23 = (c_t * j0_23 + 2 * j2_23, j2_23, v2 * j0_23, v * j1_23)
            # k=3, a=2: s^{3+b} * w[(2, b)]
            j0_32 = s7 * w[(2, 4)] * g4 * i4
            j1_32 = s7 * w[(2, 4)] * (u0 * g4 * i4) + s8 * w[(2, 5)] * (g5 * i20)
            j2_32 = s8 * w[(2, 5)] * (u0 * g5 * i10) + s9 * w[(2, 6)] * (g6 * i60)
            k32 = (c_t * j0_32 + 2 * j2_32, j2_32, v2 * j0_32, v * j1_32)
            for idx in range(4):
                Ie[idx] += 3 * k23[idx]
                Ib[idx] -= 3 * v * k23[idx]
                Iv0[idx] -= 3 * k32[idx]

        if level >= 2:
            # k=1, a=3: s^{4+b} * w[(3, b)]
            j0_13 = s6 * w[(3, 2)] * g2 * i2
            j1_13 = s6 * w[(3, 2)] * (u0 * g2 * i2) + s7 * w[(3, 3)] * (g3 * i6)
            j2_13 = s7 * w[(3, 3)] * (u0 * g3 * i3) + s8 * w[(3, 4)] * (g4 * i12)
            k13 = (c_t * j0_13 + 2 * j2_13, j2_13, v2 * j0_13, v * j1_13)
            # k=2, a=2: s^{3+b} * w[(2, b)]
            j0_22 = s6 * w[(2, 3)] * g3 * i3
            j1_22 = s6 * w[(2, 3)] * (u0 * g3 * i3) + s7 * w[(2, 4)] * (g4 * i12)
            j2_22 = s7 * w[(2, 4)] * (u0 * g4 * i6) + s8 * w[(2, 5)] * (g5 * i30)
            k22 = (c_t * j0_22 + 2 * j2_22, j2_22, v2 * j0_22, v * j1_22)
            # k=3, a=1: s^{2+b} * w[(1, b)]
            j0_31 = s6 * w[(1, 4)] * g4 * i4
            j1_31 = s6 * w[(1, 4)] * (u0 * g4 * i4) + s7 * w[(1, 5)] * (g5 * i20)
            j2_31 = s7 * w[(1, 5)] * (u0 * g5 * i10) + s8 * w[(1, 6)] * (g6 * i60)
            k31 = (c_t * j0_31 + 2 * j2_31, j2_31, v2 * j0_31, v * j1_31)
            for idx in range(4):
                Iee[idx] += 6 * k13[idx]
                Ieb[idx] -= 6 * v * k13[idx]
                Ibb[idx] += 6 * v2 * k13[idx]
                Iev[idx] -= 9 * k22[idx]
                Ibv[idx] += 9 * v * k22[idx]
                Ivv[idx] += 6 * k31[idx]

    if level == 0:
        return I
    if level == 1:
        return I, Ie, Ib, Iv0
    return I, Ie, Ib, Iv0, Iee, Ieb, Ibb, Iev, Ibv, Ivv


def matter_exact_33(e, bv, v0, beta_fallback, need_d1=False, need_d2=False):
    """Exact closed-form (I[, d1[, d2]]) at a point node (bv > 0, v0 > 0)."""
    z4 = lambda: [arb(0), arb(0), arb(0), arb(0)]
    if need_d2:
        need_d1 = True

    def _zeros():
        if need_d2:
            return tuple(z4() for _ in range(10))
        if need_d1:
            return (z4(), z4(), z4(), z4())
        return z4()

    req_gt(bv, arb(0), "matter_exact_33: bv <= 0")
    req_gt(v0, arb(0), "matter_exact_33: v0 <= 0")
    u0_0 = (arb(1) + v0 * v0).sqrt()
    if e <= arb(1) or u0_0 + bv * v0 >= e:
        return _zeros()
    old_prec = ctx.prec
    if old_prec < 256:
        ctx.prec = 256
    try:
        req_gt(e, arb(1), "matter_exact_33: e <= 1")
        disc = (e * e + bv * bv - arb(1)).sqrt()
        vp = (e * e - arb(1)) / (e * bv + disc)
        dv = vp - v0
        if dv <= arb(0):
            return _zeros()
        if not (dv > rat(1, 1000)):
            lvl = 2 if need_d2 else (1 if need_d1 else 0)
            return _matter_beta_33(e, bv, v0, beta_fallback, level=lvl)

        vp_p = arb_poly([arb(0), arb(1)])
        v2_p = arb_poly([arb(0), arb(0), arb(1)])
        v2p1 = arb_poly([arb(1), arb(0), arb(1)])
        ct_p = arb_poly([arb(1), arb(0), arb(2)])
        sv = arb_poly([-v0, arb(1)])
        sv2 = sv * sv
        sv3 = sv2 * sv

        du = (arb_poly([e, -bv]), arb_poly([arb(-1)]))
        du2 = _qmul(du, du, v2p1)
        du3 = _qmul(du2, du, v2p1)
        du4 = _qmul(du2, du2, v2p1)
        du5 = _qmul(du4, du, v2p1)
        du6 = _qmul(du3, du3, v2p1)

        # 60 * J^{(3)}
        j0_3 = _qscale(du4, 15)
        j1_3 = _qadd(_qscale(_qmul_u0(du4, v2p1), 15), _qscale(du5, 3))
        j2_3 = _qadd(_qscale(_qmul_u0(du5, v2p1), 6), du6)
        jt_3 = _qadd(_qmul_poly(j0_3, ct_p), _qscale(j2_3, 2))
        ker3 = (jt_3, j2_3, _qmul_poly(j0_3, v2_p), _qmul_poly(j1_3, vp_p))

        # Exact moments P_m, S_m for m = 0..10
        max_m = 10
        p_lo = [arb(1)] * (max_m + 2)
        p_hi = [arb(1)] * (max_m + 2)
        for m in range(1, max_m + 2):
            p_lo[m] = p_lo[m - 1] * v0
            p_hi[m] = p_hi[m - 1] * vp
        Pm = [(p_hi[m + 1] - p_lo[m + 1]) / arb(m + 1) for m in range(max_m + 1)]
        u_lo = (arb(1) + v0 * v0).sqrt()
        u_hi = (arb(1) + vp * vp).sqrt()
        u3_lo = u_lo * (arb(1) + v0 * v0)
        u3_hi = u_hi * (arb(1) + vp * vp)
        Sm = [arb(0)] * (max_m + 1)
        Sm[0] = ((vp * u_hi + (vp + u_hi).log()) - (v0 * u_lo + (v0 + u_lo).log())) / arb(2)
        Sm[1] = (u3_hi - u3_lo) / arb(3)
        for m in range(2, max_m + 1):
            Sm[m] = ((p_hi[m - 1] * u3_hi - p_lo[m - 1] * u3_lo) - (m - 1) * Sm[m - 2]) / arb(m + 2)

        inv60 = rat(1, 60)
        I = [fin(_qint(_qmul_poly(k3, sv3), Pm, Sm) * inv60) for k3 in ker3]
        if not need_d1:
            return I

        # 60 * J^{(2)}
        j0_2 = _qscale(du3, 20)
        j1_2 = _qadd(_qscale(_qmul_u0(du3, v2p1), 20), _qscale(du4, 5))
        j2_2 = _qadd(_qscale(_qmul_u0(du4, v2p1), 10), _qscale(du5, 2))
        jt_2 = _qadd(_qmul_poly(j0_2, ct_p), _qscale(j2_2, 2))
        ker2 = (jt_2, j2_2, _qmul_poly(j0_2, v2_p), _qmul_poly(j1_2, vp_p))
        sv3_v = sv3 * vp_p
        inv20 = rat(1, 20)  # 3 / 60
        Ie = [fin(_qint(_qmul_poly(k2, sv3), Pm, Sm) * inv20) for k2 in ker2]
        Ib = [fin(-_qint(_qmul_poly(k2, sv3_v), Pm, Sm) * inv20) for k2 in ker2]
        Iv0 = [fin(-_qint(_qmul_poly(k3, sv2), Pm, Sm) * inv20) for k3 in ker3]
        if not need_d2:
            return I, Ie, Ib, Iv0

        # 12 * J^{(1)}
        j0_1 = _qscale(du2, 6)
        j1_1 = _qadd(_qscale(_qmul_u0(du2, v2p1), 6), _qscale(du3, 2))
        j2_1 = _qadd(_qscale(_qmul_u0(du3, v2p1), 4), du4)
        jt_1 = _qadd(_qmul_poly(j0_1, ct_p), _qscale(j2_1, 2))
        ker1 = (jt_1, j2_1, _qmul_poly(j0_1, v2_p), _qmul_poly(j1_1, vp_p))
        sv3_v2 = sv3_v * vp_p
        sv2_v = sv2 * vp_p
        inv2 = rat(1, 2)     # 6 / 12
        r3_20 = rat(3, 20)   # 9 / 60
        inv10 = rat(1, 10)   # 6 / 60
        Iee = [fin(_qint(_qmul_poly(k1, sv3), Pm, Sm) * inv2) for k1 in ker1]
        Ieb = [fin(-_qint(_qmul_poly(k1, sv3_v), Pm, Sm) * inv2) for k1 in ker1]
        Ibb = [fin(_qint(_qmul_poly(k1, sv3_v2), Pm, Sm) * inv2) for k1 in ker1]
        Iev = [fin(-_qint(_qmul_poly(k2, sv2), Pm, Sm) * r3_20) for k2 in ker2]
        Ibv = [fin(_qint(_qmul_poly(k2, sv2_v), Pm, Sm) * r3_20) for k2 in ker2]
        Ivv = [fin(_qint(_qmul_poly(k3, sv), Pm, Sm) * inv10) for k3 in ker3]
        return I, Ie, Ib, Iv0, Iee, Ieb, Ibb, Iev, Ibv, Ivv
    finally:
        ctx.prec = old_prec


def matter_box_33(e, bv, v0, beta_subs, level=0):
    """Exact-corner monotone enclosure of I (level=0), +d1 (1), +d2 (2) for k=l=3.

    Each of I, Ie, -Ib, -Iv0, Iee, -Ieb, Ibb, -Iev, Ibv, Ivv is nondecreasing in e
    and nonincreasing in bv and v0 on {e > 0, bv > 0, v0 > 0} (Lemma 2.3), so its
    range on [e_lo, e_hi] x [bv_lo, bv_hi] x [v0_lo, v0_hi] lies between the two
    corner values at (e_lo, bv_hi, v0_hi) and (e_hi, bv_lo, v0_lo).
    """
    z4 = lambda: [arb(0), arb(0), arb(0), arb(0)]
    req_gt(bv, arb(0), "matter_box_33: bv must be strictly positive")
    req_gt(v0, arb(0), "matter_box_33: v0 must be strictly positive")
    e_lo, e_hi = lb(e), ub(e)
    bv_lo, bv_hi = lb(bv), ub(bv)
    v0_lo, v0_hi = lb(v0), ub(v0)
    if e_hi <= arb(1) or (arb(1) + v0_lo * v0_lo).sqrt() + bv_lo * v0_lo >= e_hi:
        if level == 0:
            return z4()
        if level == 1:
            return (z4(), z4(), z4(), z4())
        return tuple(z4() for _ in range(10))
    nd1 = level >= 1
    nd2 = level >= 2
    hi = matter_exact_33(e_hi, bv_lo, v0_lo, beta_subs, need_d1=nd1, need_d2=nd2)
    lo = matter_exact_33(e_lo, bv_hi, v0_hi, beta_subs, need_d1=nd1, need_d2=nd2)
    if level == 0:
        return [iv(a, b) for a, b in zip(lo, hi)]
    return tuple([iv(a, b) for a, b in zip(la, ha)] for la, ha in zip(lo, hi))


def matter_jet_33(e_s, bv_s, v0_s, order, beta_subs, need_d1=False):
    """Rigorous arb_series jet of I (order <= 8) and optionally d1 (order <= 7)."""
    if need_d1:
        require(order <= 7, "matter_jet_33 d1 requires order <= 7 (C^{6,1})")
    else:
        require(order <= 8, "matter_jet_33 requires order <= 8 (C^{7,1})")
    z = arb_series([arb(0)], order)
    z4 = lambda: [z, z, z, z]
    e0, bv0, v00 = e_s[0], bv_s[0], v0_s[0]
    req_gt(bv0, arb(0), "matter_jet_33: bv <= 0")
    req_gt(v00, arb(0), "matter_jet_33: v0 <= 0")
    if e0 <= arb(1) or (arb(1) + v00 * v00).sqrt() + bv0 * v00 >= e0:
        return (z4(), z4(), z4(), z4()) if need_d1 else z4()
    req_gt(e0, arb(1), "matter_jet_33: e straddles 1 near support")
    e2_s = _sq_series_tight(e_s, order)
    bv2_s = _sq_series_tight(bv_s, order)
    disc = _sqrt_pos_series(e2_s + bv2_s - arb(1), order)
    vp_s = (e2_s - arb(1)) * _inv_pos_series(e_s * bv_s + disc, order)
    s_raw = vp_s - v0_s
    s_fin(s_raw, order, "matter_jet s_raw")
    if s_raw[0] <= arb(0):
        return (z4(), z4(), z4(), z4()) if need_d1 else z4()
    crosses = not (s_raw[0] > arb(0))
    if crosses:
        s_lo = arb(0)
        s_hi = ub(s_raw[0])
        s_s = arb_series([iv(s_lo, s_hi)] + [s_raw[k] for k in range(1, order)], order)
    else:
        s_lo = lb(s_raw[0])
        s_hi = ub(s_raw[0])
        s_s = s_raw
    up_s = _sqrt_pos_series(_sq_series_tight(vp_s, order) + arb(1), order, arb(1))
    s2 = _mul_nn_series(s_s, s_s, order, s_lo, s_hi, s_lo, s_hi)
    s4 = _mul_nn_series(s2, s2, order, s_lo ** 2, s_hi ** 2, s_lo ** 2, s_hi ** 2)
    s6 = _mul_nn_series(s4, s2, order, s_lo ** 4, s_hi ** 4, s_lo ** 2, s_hi ** 2)
    s7 = _mul_nn_series(s6, s_s, order, s_lo ** 6, s_hi ** 6, s_lo, s_hi)
    s8 = _mul_nn_series(s4, s4, order, s_lo ** 4, s_hi ** 4, s_lo ** 4, s_hi ** 4)
    s9 = _mul_nn_series(s8, s_s, order, s_lo ** 8, s_hi ** 8, s_lo, s_hi)
    s10 = _mul_nn_series(s8, s2, order, s_lo ** 8, s_hi ** 8, s_lo ** 2, s_hi ** 2)

    I = z4()
    Ie = z4(); Ib = z4(); Iv0 = z4()
    i4 = rat(1, 4); i20 = rat(1, 20); i10 = rat(1, 10); i60 = rat(1, 60)
    i3 = rat(1, 3); i12 = rat(1, 12); i6 = rat(1, 6); i30 = rat(1, 30)

    for t_iv, w in beta_subs:
        v = v0_s + s_s * t_iv
        v2 = _sq_series_tight(v, order)
        u0 = _sqrt_pos_series(v2 + arb(1), order, arb(1))
        g = bv_s + (vp_s + v) * _inv_pos_series(up_s + u0, order)
        g2 = g * g; g3 = g2 * g; g4 = g2 * g2; g5 = g4 * g; g6 = g4 * g2
        c_t = v2 * arb(2) + arb(1)

        j0_33 = s8 * g4 * (w[(3, 4)] * i4)
        j1_33 = s8 * u0 * g4 * (w[(3, 4)] * i4) + s9 * g5 * (w[(3, 5)] * i20)
        j2_33 = s9 * u0 * g5 * (w[(3, 5)] * i10) + s10 * g6 * (w[(3, 6)] * i60)
        I[0] = I[0] + c_t * j0_33 + j2_33 * arb(2)
        I[1] = I[1] + j2_33
        I[2] = I[2] + v2 * j0_33
        I[3] = I[3] + v * j1_33

        if need_d1:
            j0_23 = s7 * g3 * (w[(3, 3)] * i3)
            j1_23 = s7 * u0 * g3 * (w[(3, 3)] * i3) + s8 * g4 * (w[(3, 4)] * i12)
            j2_23 = s8 * u0 * g4 * (w[(3, 4)] * i6) + s9 * g5 * (w[(3, 5)] * i30)
            k23 = (c_t * j0_23 + j2_23 * arb(2), j2_23, v2 * j0_23, v * j1_23)
            j0_32 = s7 * g4 * (w[(2, 4)] * i4)
            j1_32 = s7 * u0 * g4 * (w[(2, 4)] * i4) + s8 * g5 * (w[(2, 5)] * i20)
            j2_32 = s8 * u0 * g5 * (w[(2, 5)] * i10) + s9 * g6 * (w[(2, 6)] * i60)
            k32 = (c_t * j0_32 + j2_32 * arb(2), j2_32, v2 * j0_32, v * j1_32)
            for idx in range(4):
                Ie[idx] = Ie[idx] + k23[idx] * arb(3)
                Ib[idx] = Ib[idx] - v * k23[idx] * arb(3)
                Iv0[idx] = Iv0[idx] - k32[idx] * arb(3)

    def _wrap(arr):
        out = []
        for ser in arr:
            s_fin(ser, order, "matter_jet out")
            if crosses:
                ser = arb_series([ser[k].union(arb(0)) for k in range(order)], order)
            out.append(ser)
        return out

    if not need_d1:
        return _wrap(I)
    return _wrap(I), _wrap(Ie), _wrap(Ib), _wrap(Iv0)


def _is_vacuum_certain(u, v, st, nu, B, w, E0, L0):
    """Return True if E > E0 is rigorously proved for all L_z >= L0 on the box.

    Here w = rho * omega (so b_v = w * B * e^{-2 nu}), and B > 0.
    Works with zero division by zero at rho = 0 and r = infinity (u = 0).
    """
    alp = nu.exp()
    bv = w * B * ((-2) * nu).exp()
    b_lo = lb(bv)
    if not (b_lo > arb(-1)):
        return False
    # Global lower bound over all v >= 0: sqrt(1 + v^2) + b_lo * v >= 1 (if b_lo >= 0)
    # or sqrt(1 - b_lo^2) (if -1 < b_lo < 0).
    if b_lo >= arb(0):
        if alp > E0:
            return True
    else:
        if alp * (arb(1) - b_lo * b_lo).sqrt() > E0:
            return True
    # Lower bound using v >= v0 = L0 * alp / (rho * B) (requires u > 0 for finite rho).
    if not (u > arb(0)):
        return False
    rho_B_hi = ub((v * st / u) * B)
    if rho_B_hi <= arb(0):
        return True
    # Exact: if rho_B = 0 then L_z = 0 < L0; for 0 < rho_B <= rho_B_hi,
    # v0 >= L0 * lb(alp) / rho_B_hi > 0.
    alp_lo = lb(alp)
    v0_lo = lb(L0 * alp_lo / rho_B_hi)
    if not (v0_lo > arb(0)):
        return False
    u0_lo = (arb(1) + v0_lo * v0_lo).sqrt()
    if b_lo >= arb(0) or v0_lo + b_lo * u0_lo >= arb(0):
        # h(v) = sqrt(1+v^2) + b_lo * v is nondecreasing on [v0_lo, inf).
        return bool(alp_lo * (u0_lo + b_lo * v0_lo) > E0)
    return False


def _vacuum_gap_lb(u, v, st, nu, B, w, E0, L0):
    """Return a certified lower bound on inf_{L_z >= L0} (E - E0) on the box."""
    alp = nu.exp()
    alp_lo = lb(alp)
    bv = w * B * ((-2) * nu).exp()
    b_lo = lb(bv)
    req_gt(b_lo, arb(-1), "vacuum check: b_v <= -1")
    if b_lo >= arb(0):
        gap = lb(alp_lo - E0)
    else:
        gap = lb(alp_lo * (arb(1) - b_lo * b_lo).sqrt() - E0)
    if u > arb(0):
        rho_B_hi = ub((v * st / u) * B)
        if rho_B_hi > arb(0):
            v0_lo = lb(L0 * alp_lo / rho_B_hi)
            if v0_lo > arb(0):
                u0_lo = (arb(1) + v0_lo * v0_lo).sqrt()
                if b_lo >= arb(0) or v0_lo + b_lo * u0_lo >= arb(0):
                    gap2 = lb(alp_lo * (u0_lo + b_lo * v0_lo) - E0)
                    if gap2 > gap:
                        gap = gap2
    return gap


def _eval_lin_from_fields(u, v, v2, st, nu_s, nur_s, nut_s, b_s, br_s, bt_s,
                          om_s, omr_s, omt_s, gam_s, E0, K, L0, sE,
                          mat_tuple, is_series=False, order=1):
    """Evaluate all 36 linearized coefficients (for arb or arb_series)."""
    sq2 = arb(2).sqrt()
    pi = arb.pi()
    u2 = u * u
    u3 = u2 * u
    nu = u * nu_s
    B = u2 * b_s + arb(1)
    Binv = B.inv() if is_series else (arb(1) / B)
    Binv2 = Binv * Binv
    B2 = B * B
    em4 = (nu * arb(-4)).exp()
    st2 = st * st
    v3 = v2 * v
    v4 = v2 * v2

    if mat_tuple is None:
        z = arb_series([arb(0)], order) if is_series else arb(0)
        m_nu = (z, z, z, z)
        m_w = (z, z, z, z)
        m_b = (z, z, z, z)
        m_xi = (z, z, z, z)
        m_E = (z, z, z, z)
    else:
        I, Ie, Ib, Iv0, rho, alp, e, bv, v0 = mat_tuple
        xi = u2 * gam_s + B.log()
        e2xi = (xi * arb(2)).exp()
        e2mu = ((xi - nu) * arb(2)).exp()
        alpinv = alp.inv() if is_series else (arb(1) / alp)
        uinv = u.inv() if is_series else (arb(1) / u)
        uinv4 = uinv * uinv * uinv * uinv
        uinv5 = uinv4 * uinv
        uinv6 = uinv5 * uinv
        rB = rho * B
        pref = rB * rB * rB * (arb(2) * pi)
        # f_i * pref (so S_i = fp_i * I_{idx_i})
        fp0 = e2mu * uinv5 * pref * (-pi * K / sq2)
        fp1 = e2xi * Binv * uinv5 * pref * (arb(4) * pi * K / sq2)
        fp2 = B * e2mu * uinv6 * pref * (-pi * K)
        fp3 = e2mu * uinv4 * pref * (arb(-2) * pi * K)
        fps = (fp0, fp1, fp2, fp3)
        idxs = (0, 3, 1, 2)
        p_nu = (-2, 0, -2, -2)
        p_B = (3, 2, 4, 3)
        Om12 = u * sq2
        Om = u2 * arb(2)
        # d(bv)/dw = B * e^{-2 nu} = B * alpinv^2
        dbv_dw = B * alpinv * alpinv
        m_nu = []; m_w = []; m_b = []; m_xi = []; m_E = []
        for i in range(4):
            k = idxs[i]
            fp = fps[i]
            Ik, Iek, Ibk, Ivk = I[k], Ie[k], Ib[k], Iv0[k]
            dI_nu = -e * Iek - bv * Ibk * arb(2) + v0 * Ivk
            m_nu.append(Om12 * fp * (dI_nu + Ik * arb(p_nu[i])))
            m_w.append(Om12 * fp * dbv_dw * Ibk)
            m_b.append(Om * fp * Binv * (Ik * arb(p_B[i]) + bv * Ibk - v0 * Ivk))
            m_xi.append(fp * Ik * arb(2))
            m_E.append(fp * alpinv * Iek * sE)

    om2_s = omr_s * omr_s + omt_s * omt_s
    bnu_s = br_s * nur_s + bt_s * nut_s
    bom_s = br_s * omr_s + bt_s * omt_s
    i2 = rat(1, 2); i4 = rat(1, 4); r34 = rat(3, 4); r32 = rat(3, 2)
    isq2 = arb(1) / sq2
    i4sq2 = arb(1) / (arb(4) * sq2)
    em4B2 = em4 * B2
    em4B = em4 * B
    return (
        m_nu[0] + em4B2 * v4 * u2 * st2 * om2_s * i2 - v2 * br_s * Binv * i4,
        v * u * br_s * Binv * i2,
        v * u * bt_s * Binv * i2,
        m_nu[1] + v3 * st * omr_s,
        v2 * u * st * omr_s * arb(-2),
        v2 * u * st * omt_s * arb(-2),
        m_nu[2],
        m_nu[3] + em4B2 * v4 * u3 * st2 * om2_s * (r34 * sq2) - v2 * nur_s * (i2 * sq2),
        v * u * nur_s * sq2,
        v * u * nut_s * sq2,

        m_w[0],
        em4B2 * v2 * u * st * omr_s * (-i2),
        em4B2 * v2 * u * st * omt_s * (-i2),
        m_w[1],
        v * u * br_s * Binv * r32 - v * nur_s * arb(2),
        v * u * bt_s * Binv * r32 - v * nut_s * arb(2),
        m_w[2],
        m_w[3],
        em4B2 * v2 * u2 * st * omr_s * (-r32 * isq2),
        em4B2 * v2 * u2 * st * omt_s * (-r32 * isq2),

        m_b[0] + (v2 * nur_s * Binv * arb(-4) - v2 * u2 * bnu_s * Binv2 * arb(2)
                  - em4B * v4 * u3 * st2 * om2_s * arb(2)) * i4sq2,
        v * u * nur_s * Binv * isq2,
        v * u * nut_s * Binv * isq2,
        m_b[1] + (v3 * u * st * omr_s * Binv * arb(-12)
                  - v3 * u3 * st * bom_s * Binv2 * arb(6)) * i4sq2,
        v2 * u2 * st * omr_s * Binv * (arb(3) * isq2),
        v2 * u2 * st * omt_s * Binv * (arb(3) * isq2),
        m_b[2],
        m_b[3] - em4B * v4 * u2 * u2 * st2 * om2_s * r34,

        m_xi[0], m_xi[1], m_xi[2], m_xi[3],
        m_E[0], m_E[1], m_E[2], m_E[3],
    )


def _eval_res_from_fields(u, v, v2, st, sin_t,
                          nu_s, nur_s, nut_s, lap_nu,
                          b_s, br_s, bt_s, lap_b, brho_s,
                          omr_s, omt_s, lap_om,
                          gam_s, lap_gam, K, I_mat, rho,
                          is_series=False, order=1):
    """Return (r_nu, r_w, r_b, r_xi, J_dens) for arb or arb_series."""
    pi = arb.pi()
    sq2 = arb(2).sqrt()
    u2 = u * u
    nu = u * nu_s
    B = u2 * b_s + arb(1)
    Binv = B.inv() if is_series else (arb(1) / B)
    Binv2 = Binv * Binv
    B2 = B * B
    em4 = (nu * arb(-4)).exp()
    st2 = st * st
    gB_gnu_5 = v2 * (br_s * nur_s + bt_s * nut_s)
    gnu2_4 = v2 * (nur_s * nur_s + nut_s * nut_s)
    gB2_6 = v2 * (br_s * br_s + bt_s * bt_s)
    rgom2_6 = v2 * v2 * st2 * (omr_s * omr_s + omt_s * omt_s)
    gB_gom_7 = v2 * (br_s * omr_s + bt_s * omt_s)
    gnu_gom_6 = v2 * (nur_s * omr_s + nut_s * omt_s)

    rn = lap_nu + gB_gnu_5 * Binv - em4 * B2 * u * rgom2_6 * rat(1, 2)
    rw = v * st * (lap_om + u * gB_gom_7 * Binv * arb(3) - gnu_gom_6 * arb(4))
    rb = lap_b
    d2lnB_4 = (u2 * lap_b - brho_s * arb(2)) * Binv - u2 * gB2_6 * Binv2
    rx = lap_gam + d2lnB_4 + gnu2_4 - em4 * B2 * u2 * rgom2_6 * rat(3, 4)
    if I_mat is not None:
        xi = u2 * gam_s + B.log()
        e2xi = (xi * arb(2)).exp()
        e2mu = ((xi - nu) * arb(2)).exp()
        uinv = u.inv() if is_series else (arb(1) / u)
        uinv4 = uinv * uinv * uinv * uinv
        uinv5 = uinv4 * uinv
        uinv6 = uinv5 * uinv
        rB = rho * B
        kpref = rB * rB * rB * (arb(2) * pi * K)
        Ts = kpref * I_mat[0]
        pp = kpref * I_mat[1]
        pph = kpref * I_mat[2]
        jh = kpref * I_mat[3]
        rn = rn - e2mu * Ts * uinv5 * (arb(4) * pi)
        rw = rw + e2xi * jh * Binv * uinv5 * (arb(16) * pi)
        rb = rb - B * e2mu * pp * uinv6 * (arb(8) * pi)
        rx = rx - e2mu * pph * uinv4 * (arb(8) * pi)
        jd = v2 * sin_t * st2 * uinv5 * B2 * e2xi * em4 * jh * (arb(2) * pi)
    else:
        jd = arb_series([arb(0)], order) if is_series else arb(0)
    i4sq2 = arb(1) / (arb(4) * sq2)
    return (rn * i4sq2, rw * i4sq2, rb * rat(1, 8), rx * rat(1, 4), jd)


# ---------------------------------------------------------------------------
# Step [3]: 1D fits (g_ax, inv_1py), 2D residual/Komar, and Step [4] |c - P_c|
# ---------------------------------------------------------------------------

def _cheb_eval_t(coeffs, x):
    """Evaluate sum coeffs[m] T_m(x) by Clenshaw (works for arb and arb_series)."""
    n = len(coeffs)
    if n == 1:
        return coeffs[0]
    b1 = x * arb(0)
    b2 = b1
    tx = x * arb(2)
    for m in range(n - 1, 0, -1):
        b0 = tx * b1 - b2 + coeffs[m]
        b2, b1 = b1, b0
    return x * b1 - b2 + coeffs[0]


def certify_1d_fits(model, cg7):
    """Certify g_err on [0, pi], and Q_k error on [y_*, 1] and sup on [0, 1]."""
    nodes7, _, lam7 = cg7
    p = P_RES
    order = p + 1
    fac_p = arb(2 ** (p - 1))  # since arb_series[p] = f^{(p)} / p!
    pi = arb.pi()
    cert = model["cert"]
    a_g = model["a_g"]

    # 1. g_ax(psi) = (1 - cos psi) / B(0, psi), parameterized by t in [0, pi]:
    #    u = cos^2(t/2) = sin(psi/2), cos(psi) = 1 - 2 u^2, 1 - cos(psi) = 2 u^2.
    ang0 = eval_ang_modes_grid(model, [arb(0)], need_bex=False)
    Yb0 = ang0["b"][0]
    n_g = 64
    g_err = arb(0)
    for i in range(n_g):
        ta = pi * rat(i, n_g)
        tb = pi * rat(i + 1, n_g)
        tm = (ta + tb) / arb(2)
        h = (tb - ta) / arb(2)
        u_s, _, _, _, rj = eval_rad_modes_tjet(model, iv(ta, tb), order)
        bs_m = rj["b"][0] * Yb0
        bs_s = arb_series([bs_m[j, 0] for j in range(order)], order)
        u2_s = u_s * u_s
        B_s = u2_s * bs_s + arb(1)
        req_gt(B_s[0], arb(0), "g_ax: B(0, t) <= 0")
        cpsi_s = arb(1) - u2_s * arb(2)
        diff_s = u2_s * arb(2) * B_s.inv() - _cheb_eval_t(a_g, cpsi_s)
        s_fin(diff_s, order, "g_ax jet")
        rem = (h ** p) * aub(diff_s[p]) / fac_p
        ts = [tm + h * xk for xk in nodes7]
        us, _, _, rg = eval_rad_modes_grid(model, ts, need_lap=False)
        bs_g = rg["b"][0] * Yb0
        mx = arb(0)
        for k in range(p):
            u2 = us[k] * us[k]
            Bk = arb(1) + u2 * bs_g[k, 0]
            req_gt(Bk, arb(0), "g_ax node: B <= 0")
            dk = (arb(2) * u2) / Bk - _cheb_eval_t(a_g, arb(1) - arb(2) * u2)
            mx = max_ub(mx, aub(dk))
        g_err = max_ub(g_err, lam7 * mx + rem)

    # 2. Q_k(y1) ~ (1 + y1)^{-k} via y1 = cos(alpha), alpha in [0, pi/2].
    ys = cert["y_star"]
    My = cert["My"]
    n_a = 128
    pi2 = pi / arb(2)
    inv_fp = rat(1, ifact(p))
    err_Q_K = []
    sup_Q_01 = []
    for k, qk in enumerate(model["inv_1py"]):
        # Global bound on |d_alpha^p Q_k(cos alpha)| / p! (also checks k = 0).
        dq_p = sum((aub(qk[j]) * arb(j ** p) for j in range(1, My + 1)), arb(0)) * inv_fp
        ek = arb(0)
        eraw = arb(0)
        for i in range(n_a):
            aa = pi2 * rat(i, n_a)
            ab = pi2 * rat(i + 1, n_a)
            am = (aa + ab) / arb(2)
            h = (ab - aa) / arb(2)
            a_iv = iv(aa, ab)
            a_s = arb_series([a_iv, arb(1)], order)
            y_s = a_s.cos()
            f_s = (y_s + arb(1)).inv() ** k if k > 0 else arb_series([arb(1)], order)
            s_fin(f_s, order, "inv_1py jet")
            rem = (h ** p) * (dq_p + aub(f_s[p])) / fac_p
            mx = arb(0)
            for xk in nodes7:
                al = am + h * xk
                qv = qk[0]
                for j in range(1, My + 1):
                    qv += qk[j] * (j * al).cos()
                fv = arb(1) / ((arb(1) + al.cos()) ** k)
                mx = max_ub(mx, aub(qv - fv))
            bd = lam7 * mx + rem
            eraw = max_ub(eraw, bd)
            if not (aa.cos() < ys):
                # Intersects y1 >= y_star; multiply by sup (1 - y1^2)^{k/2} = sin(ab)^k.
                ek = max_ub(ek, bd * (ub(ab.sin()) ** k))
        err_Q_K.append(ek)
        sup_Q_01.append(ub(arb(1) + eraw))
    return g_err, err_Q_K, sup_Q_01


def _trig_phi_mat(phis, pc, Mc):
    np_ = len(phis)
    flat = []
    if pc == "c":
        for ph in phis:
            flat.append(arb(1))
            for j in range(1, Mc + 1):
                flat.append((j * ph).cos())
        return arb_mat(np_, Mc + 1, flat)
    for ph in phis:
        for j in range(1, Mc + 1):
            flat.append((j * ph).sin())
    return arb_mat(np_, Mc, flat)


def _trig_th_mat_T(ths, pt, Mt):
    """Return (n_modes, len(ths)) matrix for theta trig basis."""
    nt = len(ths)
    flat = []
    if pt == "ce":
        for m in range(Mt + 1):
            k = 2 * m
            if k == 0:
                flat.extend([arb(1)] * nt)
            else:
                flat.extend((k * th).cos() for th in ths)
        return arb_mat(Mt + 1, nt, flat)
    if pt == "se":
        for m in range(1, Mt + 1):
            k = 2 * m
            flat.extend((k * th).sin() for th in ths)
        return arb_mat(Mt, nt, flat)
    if pt == "so":
        for m in range(Mt):
            k = 2 * m + 1
            flat.extend((k * th).sin() for th in ths)
        return arb_mat(Mt, nt, flat)
    for m in range(Mt):
        k = 2 * m + 1
        flat.extend((k * th).cos() for th in ths)
    return arb_mat(Mt, nt, flat)


def _trig_th_deriv_col(th_iv, pt, Mt, p):
    """Return (n_modes, 1) of (1/p!) d_th^p of theta trig basis on th_iv."""
    ifp = rat(1, ifact(p))
    if pt == "ce":
        return arb_mat(Mt + 1, 1, [_cos_deriv_val(2 * m, th_iv, p, ifp) for m in range(Mt + 1)])
    if pt == "se":
        return arb_mat(Mt, 1, [_sin_deriv_val(2 * m, th_iv, p, ifp) for m in range(1, Mt + 1)])
    if pt == "so":
        return arb_mat(Mt, 1, [_sin_deriv_val(2 * m + 1, th_iv, p, ifp) for m in range(Mt)])
    return arb_mat(Mt, 1, [_cos_deriv_val(2 * m + 1, th_iv, p, ifp) for m in range(Mt)])


def _trig_phi_tjet_row(ta, tb, Mc, p):
    """Return dict pc -> (1, n_modes) of (1/p!) d_t^p cos/sin(j * phi_c(t))."""
    order = p + 1
    t_iv = iv(ta, tb)
    t_s = arb_series([t_iv, arb(1)], order)
    ch = (t_s / arb(2)).cos()
    dphi = ch * (ch * ch + arb(1)).rsqrt()
    ph0 = phi_of_t_iv(ta, tb)
    ph_s = dphi.integral() + ph0
    ph_s = arb_series([ph_s[k] for k in range(order)], order)
    s_fin(ph_s, order, "phi_c tjet")
    rc = [arb(0)]
    rs = []
    for j in range(1, Mc + 1):
        jp = ph_s * arb(j)
        sn, cs = jp.sin_cos()
        s_fin(sn, order, "sin(j phi) jet")
        s_fin(cs, order, "cos(j phi) jet")
        rc.append(cs[p])
        rs.append(sn[p])
    return {"c": arb_mat(1, Mc + 1, rc), "s": arb_mat(1, Mc, rs)}


def _choose_sub(h, coeff_p, p, fac_p, tol):
    """Pick smallest s in 1..MAX_SUB with (h/s)^p * coeff_p / fac_p <= tol."""
    s = 1
    base = (h ** p) * coeff_p / fac_p
    while s < MAX_SUB and not (base <= tol * arb(s ** p)):
        s += 1
    return s


def _col_series(M, col, order):
    return arb_series([M[j, col] for j in range(order)], order)


def _row_series(M, row, order):
    return arb_series([M[row, j] for j in range(order)], order)


def _const_series(x, order):
    return arb_series([x], order)


def _trunc_series(s, order):
    return arb_series([s[j] for j in range(order)], order)


def _res_and_lin_worker(it_range):
    """Certify Y_0, r_b norms, J_bar, and |c - P_c| on coarse t-strips it_range."""
    ctx.threads = 1
    ctx.prec = _SHARED["prec"]
    model = _SHARED["model"]
    cert = model["cert"]
    nodes7, fejer7, lam7 = _SHARED["cg7"]
    nodes5, _, lam5 = _SHARED["cg5"]
    ang_c = _SHARED["ang_c"]
    ang_thj = _SHARED["ang_thj"]
    th_ivs = _SHARED["th_ivs"]
    th_bounds = _SHARED["th_bounds"]
    pt_th_0 = _SHARED["pt_th_0"]
    pt_th_d5 = _SHARED["pt_th_d5"]

    pi = arb.pi()
    pi2 = pi / arb(2)
    E0 = model["E0_bar"]
    K = model["K_bar"]
    L0 = cert["L0"]
    sE = cert["sE"]
    ys = cert["y_star"]
    Mc, Mt = cert["Mc"], cert["Mt"]
    beta_j = model["beta_jet"]
    beta_1 = _SHARED["beta_1"]
    lp_mat = model["lp_mat"]

    ord7 = P_RES + 1
    ord5 = P_LIN + 1
    fac7 = arb(2 ** (P_RES - 1))
    fac5 = arb(2 ** (P_LIN - 1))
    lam7_sq = lam7 * lam7
    lam5_sq = lam5 * lam5
    tol_res = (rat(2, 10 ** 10), rat(5, 10 ** 11), rat(2, 10 ** 11),
               rat(1, 10 ** 10), rat(1, 10 ** 6))
    tol_lin = rat(2, 10 ** 5)
    tol_lin_c2 = rat(5, 10 ** 6)

    # Cache angular fine-node evaluations keyed by (ith, s_th, p).
    ang_fine_cache = {}
    pt_fine_cache = {}

    def get_ang_fine(ith, s_th, p, nodes, need_bex):
        key = (ith, s_th, p, need_bex)
        res = ang_fine_cache.get(key)
        if res is None:
            tha, thb = th_bounds[ith]
            dth = (thb - tha) / arb(s_th)
            hth = dth / arb(2)
            ths = []
            for b in range(s_th):
                cm = tha + dth * b + hth
                for xk in nodes:
                    ths.append(cm + hth * xk)
            sts = [th.sin() for th in ths]
            ao = eval_ang_modes_grid(model, ths, need_bex=need_bex)
            res = (ths, sts, ao, dth, hth)
            ang_fine_cache[key] = res
        return res

    def get_pt_fine(ith, s_th):
        key = (ith, s_th)
        res = pt_fine_cache.get(key)
        if res is None:
            ths, _, _, _, _ = get_ang_fine(ith, s_th, P_LIN, nodes5, False)
            res = {pt: _trig_th_mat_T(ths, pt, Mt) for pt in ("ce", "se", "so", "co")}
            pt_fine_cache[key] = res
        return res

    r_l2_sq = [arb(0), arb(0), arb(0), arb(0)]  # nu, w, b(S4), xi
    r_max = [arb(0), arb(0), arb(0), arb(0)]
    rb_l3_cu = arb(0)
    J_bar = arb(0)
    dc = [arb(0)] * 36
    dc2_out = [arb(0)] * 36
    n_fine_res = 0
    n_fine_lin = 0
    n_mat_pts = 0

    for it in it_range:
        ta = pi * rat(it, NT_COARSE)
        tb = pi * rat(it + 1, NT_COARSE)
        t_iv = iv(ta, tb)
        ht_c = (tb - ta) / arb(2)

        # Precompute N_JET_T radial sub-strip jets (order 8) and P_c jet rows
        # against all NTH_COARSE * N_JET_TH angular sub-intervals (no premature union).
        Nl = cert["Nl"]
        dt_j = (tb - ta) / arb(N_JET_T)
        sub_t_data = []
        rad_0_rows = {k: [] for k in ("nu", "b", "om", "gam")}
        for si in range(N_JET_T):
            sa = ta + dt_j * si
            sb = tb if si == N_JET_T - 1 else (sa + dt_j)
            u_ts, v_ts, v2_ts, sint_ts, rad_tj = eval_rad_modes_tjet(
                model, iv(sa, sb), ord7, extra=2)
            ev_tj = eval_bar_u_grid(rad_tj, ang_c, need_lap=True)
            for kind in ("nu", "b", "om", "gam"):
                rad_0_rows[kind].append(rad_tj[kind])
            ph_s = phi_of_t_iv(sa, sb)
            pp_ds = _trig_phi_tjet_row(sa, sb, Mc, P_LIN)
            pp_0s = {pc: _trig_phi_mat([ph_s], pc, Mc) for pc in ("c", "s")}
            pc_d5 = [(pp_ds[pc] * lp_mat[nm]) * pt_th_0[pt] for nm, pc, pt in COEFF_SPECS]
            pc_0A = [pp_0s[pc] * lp_mat[nm] for nm, pc, _ in COEFF_SPECS]
            sub_t_data.append((u_ts, v_ts, v2_ts, sint_ts, ev_tj, pc_d5, pc_0A))

        rad_0 = {}
        for kind in ("nu", "b", "om", "gam"):
            def _stack(slot):
                if rad_0_rows[kind][0][slot] is None:
                    return None
                return arb_mat(N_JET_T, Nl, [
                    rad_0_rows[kind][si][slot][0, c]
                    for si in range(N_JET_T) for c in range(Nl)
                ])
            gex0 = ([rad_0_rows[kind][si][4][0] for si in range(N_JET_T)]
                    if kind == "gam" else None)
            rad_0[kind] = (_stack(0), _stack(1), _stack(2), _stack(3), gex0)

        rad_fine_cache = {}
        pp_fine_cache = {}

        def get_rad_fine(s_t, p, nodes, need_lap):
            key = (s_t, p, need_lap)
            res = rad_fine_cache.get(key)
            if res is None:
                dt = (tb - ta) / arb(s_t)
                ht = dt / arb(2)
                ts = []
                for a in range(s_t):
                    cm = ta + dt * a + ht
                    for xk in nodes:
                        ts.append(cm + ht * xk)
                sints = [t.sin() for t in ts]
                us, vs, v2s, ro = eval_rad_modes_grid(model, ts, need_lap=need_lap)
                res = (ts, us, vs, v2s, sints, ro, dt, ht)
                rad_fine_cache[key] = res
            return res

        def get_pp_fine(s_t):
            res = pp_fine_cache.get(s_t)
            if res is None:
                ts, _, _, _, _, _, _, _ = get_rad_fine(s_t, P_LIN, nodes5, False)
                phis = [phi_of_t_pt(t) for t in ts]
                pm = {pc: _trig_phi_mat(phis, pc, Mc) for pc in ("c", "s")}
                res = [pm[pc] * lp_mat[nm] for nm, pc, _ in COEFF_SPECS]
                pp_fine_cache[s_t] = res
            return res

        for ith in range(NTH_COARSE):
            tha, thb = th_bounds[ith]
            hth_c = (thb - tha) / arb(2)
            Mt_r = [arb(0)] * 5
            Mh_r = [arb(0)] * 5
            Mt_l = [arb(0)] * 36
            Mh_l = [arb(0)] * 36
            is_vac = True
            touches_out = False

            for sj in range(N_JET_TH):
                j_sub = ith * N_JET_TH + sj
                th_iv = th_ivs[j_sub]
                st_iv = th_iv.sin()
                st_cs7 = _const_series(st_iv, ord7)
                st_hs7 = arb_series([th_iv, arb(1)], ord7).sin()
                st_cs5 = _const_series(st_iv, ord5)
                st_hs5 = _trunc_series(st_hs7, ord5)
                ev_thj = eval_bar_u_grid(rad_0, ang_thj[j_sub], need_lap=True)

                for si in range(N_JET_T):
                    u_ts, v_ts, v2_ts, sint_ts, ev_tj, pc_d5, pc_0A = sub_t_data[si]
                    u0_t, v0_t, v20_t, sint0_t = u_ts[0], v_ts[0], v2_ts[0], sint_ts[0]
                    if not (arb(2) * u0_t * v0_t * st_iv > ys):
                        touches_out = True

                    nu_t = _col_series(ev_tj["nu"][0], j_sub, ord7)
                    nur_t = _col_series(ev_tj["nu"][1], j_sub, ord7)
                    nut_t = _col_series(ev_tj["nu"][2], j_sub, ord7)
                    lnu_t = _col_series(ev_tj["nu"][3], j_sub, ord7)
                    b_t = _col_series(ev_tj["b"][0], j_sub, ord7)
                    br_t = _col_series(ev_tj["b"][1], j_sub, ord7)
                    bt_t = _col_series(ev_tj["b"][2], j_sub, ord7)
                    lb_t = _col_series(ev_tj["b"][3], j_sub, ord7)
                    brho_t = _col_series(ev_tj["b"][4], j_sub, ord7)
                    om_t = _col_series(ev_tj["om"][0], j_sub, ord7)
                    omr_t = _col_series(ev_tj["om"][1], j_sub, ord7)
                    omt_t = _col_series(ev_tj["om"][2], j_sub, ord7)
                    lom_t = _col_series(ev_tj["om"][3], j_sub, ord7)
                    gam_t = _col_series(ev_tj["gam"][0], j_sub, ord7)
                    lgam_t = (_col_series(ev_tj["gam"][3], j_sub, ord7)
                              + arb_series(ev_tj["gam"][4], ord7))

                    nu0 = u0_t * nu_t[0]
                    B0 = arb(1) + u0_t * u0_t * b_t[0]
                    req_gt(B0, arb(0), "coarse box: B_bar <= 0")
                    w0 = v0_t * u0_t * u0_t * st_iv * om_t[0]
                    sub_vac = _is_vacuum_certain(u0_t, v0_t, st_iv, nu0, B0, w0, E0, L0)
                    if not sub_vac:
                        is_vac = False

                    nu_h = _row_series(ev_thj["nu"][0], si, ord7)
                    nur_h = _row_series(ev_thj["nu"][1], si, ord7)
                    nut_h = _row_series(ev_thj["nu"][2], si, ord7)
                    lnu_h = _row_series(ev_thj["nu"][3], si, ord7)
                    b_h = _row_series(ev_thj["b"][0], si, ord7)
                    br_h = _row_series(ev_thj["b"][1], si, ord7)
                    bt_h = _row_series(ev_thj["b"][2], si, ord7)
                    lb_h = _row_series(ev_thj["b"][3], si, ord7)
                    brho_h = _row_series(ev_thj["b"][4], si, ord7)
                    om_h = _row_series(ev_thj["om"][0], si, ord7)
                    omr_h = _row_series(ev_thj["om"][1], si, ord7)
                    omt_h = _row_series(ev_thj["om"][2], si, ord7)
                    lom_h = _row_series(ev_thj["om"][3], si, ord7)
                    gam_h = _row_series(ev_thj["gam"][0], si, ord7)
                    lgam_h = _row_series(ev_thj["gam"][3], si, ord7) + ev_thj["gam"][4][si]

                    if sub_vac:
                        I_t = None; rho_t = None; I_h = None; rho_h = None
                        mt_t5 = None; mt_h5 = None
                    else:
                        req_gt(u0_t, arb(0), "matter box: u <= 0")
                        req_gt(v0_t, arb(0), "matter box: v <= 0")
                        req_gt(st_iv, arb(0), "matter box: sin(th) <= 0")
                        rho_t = v_ts * _inv_pos_series(u_ts, ord7) * st_iv
                        nu_ts = u_ts * nu_t
                        alp_t = nu_ts.exp()
                        alpi_t = (-nu_ts).exp()
                        B_ts = u_ts * u_ts * b_t + arb(1)
                        w_ts = v_ts * u_ts * u_ts * om_t * st_iv
                        e_t = alpi_t * E0
                        bv_t = w_ts * B_ts * alpi_t * alpi_t
                        v0_ts = alp_t * _inv_pos_series(rho_t * B_ts, ord7) * L0
                        I_t = matter_jet_33(e_t, bv_t, v0_ts, ord7, beta_j, need_d1=False)
                        e_t5, bv_t5, v0_t5 = (_trunc_series(e_t, ord5),
                                              _trunc_series(bv_t, ord5),
                                              _trunc_series(v0_ts, ord5))
                        I5, Ie5, Ib5, Iv5 = matter_jet_33(e_t5, bv_t5, v0_t5, ord5, beta_j, True)
                        mt_t5 = (I5, Ie5, Ib5, Iv5, _trunc_series(rho_t, ord5),
                                 _trunc_series(alp_t, ord5), e_t5, bv_t5, v0_t5)

                        rho_h = st_hs7 * (v0_t / u0_t)
                        nu_hs = nu_h * u0_t
                        alp_h = nu_hs.exp()
                        alpi_h = (-nu_hs).exp()
                        B_hs = b_h * (u0_t * u0_t) + arb(1)
                        w_hs = om_h * st_hs7 * (v0_t * u0_t * u0_t)
                        e_h = alpi_h * E0
                        bv_h = w_hs * B_hs * alpi_h * alpi_h
                        v0_hs = alp_h * _inv_pos_series(rho_h * B_hs, ord7) * L0
                        I_h = matter_jet_33(e_h, bv_h, v0_hs, ord7, beta_j, need_d1=False)
                        e_h5, bv_h5, v0_h5 = (_trunc_series(e_h, ord5),
                                              _trunc_series(bv_h, ord5),
                                              _trunc_series(v0_hs, ord5))
                        I5h, Ie5h, Ib5h, Iv5h = matter_jet_33(e_h5, bv_h5, v0_h5, ord5, beta_j, True)
                        mt_h5 = (I5h, Ie5h, Ib5h, Iv5h, _trunc_series(rho_h, ord5),
                                 _trunc_series(alp_h, ord5), e_h5, bv_h5, v0_h5)

                    rt = _eval_res_from_fields(
                        u_ts, v_ts, v2_ts, st_cs7, sint_ts,
                        nu_t, nur_t, nut_t, lnu_t, b_t, br_t, bt_t, lb_t, brho_t,
                        omr_t, omt_t, lom_t, gam_t, lgam_t, K, I_t, rho_t, True, ord7)
                    rh = _eval_res_from_fields(
                        _const_series(u0_t, ord7), _const_series(v0_t, ord7),
                        _const_series(v20_t, ord7), st_hs7, _const_series(sint0_t, ord7),
                        nu_h, nur_h, nut_h, lnu_h, b_h, br_h, bt_h, lb_h, brho_h,
                        omr_h, omt_h, lom_h, gam_h, lgam_h, K, I_h, rho_h, True, ord7)
                    for k in range(5):
                        Mt_r[k] = max_ub(Mt_r[k], aub(s_fin(rt[k], ord7)[P_RES]))
                        Mh_r[k] = max_ub(Mh_r[k], aub(s_fin(rh[k], ord7)[P_RES]))

                    ct = _eval_lin_from_fields(
                        _trunc_series(u_ts, ord5), _trunc_series(v_ts, ord5),
                        _trunc_series(v2_ts, ord5), st_cs5,
                        _trunc_series(nu_t, ord5), _trunc_series(nur_t, ord5), _trunc_series(nut_t, ord5),
                        _trunc_series(b_t, ord5), _trunc_series(br_t, ord5), _trunc_series(bt_t, ord5),
                        _trunc_series(om_t, ord5), _trunc_series(omr_t, ord5), _trunc_series(omt_t, ord5),
                        _trunc_series(gam_t, ord5), E0, K, L0, sE, mt_t5, True, ord5)
                    ch = _eval_lin_from_fields(
                        _const_series(u0_t, ord5), _const_series(v0_t, ord5),
                        _const_series(v20_t, ord5), st_hs5,
                        _trunc_series(nu_h, ord5), _trunc_series(nur_h, ord5), _trunc_series(nut_h, ord5),
                        _trunc_series(b_h, ord5), _trunc_series(br_h, ord5), _trunc_series(bt_h, ord5),
                        _trunc_series(om_h, ord5), _trunc_series(omr_h, ord5), _trunc_series(omt_h, ord5),
                        _trunc_series(gam_h, ord5), E0, K, L0, sE, mt_h5, True, ord5)
                    for k, (_, _, pt) in enumerate(COEFF_SPECS):
                        pd_t = pc_d5[k][0, j_sub]
                        pd_h = (pc_0A[k] * pt_th_d5[pt][j_sub])[0, 0]
                        Mt_l[k] = max_ub(Mt_l[k], aub(s_fin(ct[k], ord5)[P_LIN] - pd_t))
                        Mh_l[k] = max_ub(Mh_l[k], aub(s_fin(ch[k], ord5)[P_LIN] - pd_h))

            # --- (A) Residual + Komar J_bar (p = 7) ---
            s_t = 1
            s_th = 1
            for k in range(5):
                st_k = _choose_sub(ht_c, Mt_r[k], P_RES, fac7, tol_res[k])
                sh_k = _choose_sub(hth_c, lam7 * Mh_r[k], P_RES, fac7, tol_res[k])
                if st_k > s_t:
                    s_t = st_k
                if sh_k > s_th:
                    s_th = sh_k

            ts, us, vs, v2s, sints, ro, dt, ht = get_rad_fine(s_t, P_RES, nodes7, True)
            ths, sts, ao, dth, hth = get_ang_fine(ith, s_th, P_RES, nodes7, True)
            ev_f = eval_bar_u_grid(ro, ao, need_lap=True)
            err_r = []
            ht7 = (ht ** P_RES) / fac7
            hth7 = (hth ** P_RES) / fac7
            for k in range(5):
                e1 = ht7 * Mt_r[k] + lam7 * hth7 * Mh_r[k]
                e2 = hth7 * Mh_r[k] + lam7 * ht7 * Mt_r[k]
                err_r.append(ub(e1.min(e2)))

            area = dt * dth
            sq_area = area.sqrt()
            inv_p2 = rat(1, P_RES * P_RES)
            f_nu, fr_nu, ft_nu, fl_nu, _ = ev_f["nu"]
            f_b, fr_b, ft_b, fl_b, fex_b = ev_f["b"]
            f_om, fr_om, ft_om, fl_om, _ = ev_f["om"]
            f_g, _, _, fl_g, fgex = ev_f["gam"]

            for a in range(s_t):
                ta_s = ta + dt * a
                tb_s = ta_s + dt
                t_sub = iv(ta_s, tb_s)
                ht_sub = t_sub / arb(2)
                ch_s = ht_sub.cos()
                sh_s = ht_sub.sin()
                u_sub = (ch_s * ch_s).nonnegative_part()
                v2_sub = (sh_s * sh_s * (arb(1) + u_sub)).nonnegative_part()
                v_sub = (sh_s * (arb(1) + u_sub).sqrt()).nonnegative_part()
                sint_sub = t_sub.sin().nonnegative_part()
                w3_t = ub(arb(16) * pi * u_sub * u_sub * v_sub * sint_sub)
                w4_t = ub(arb(64) * pi * u_sub * u_sub * u_sub * v2_sub * sint_sub)
                r0_idx = a * P_RES
                for b in range(s_th):
                    n_fine_res += 1
                    tha_s = tha + dth * b
                    thb_s = tha_s + dth
                    st_sub_ub = ub(iv(tha_s, thb_s).sin().nonnegative_part())
                    w3_ub = ub(w3_t * st_sub_ub)
                    w4_ub = ub(w4_t * st_sub_ub * st_sub_ub)
                    c0_idx = b * P_RES
                    mx = [arb(0), arb(0), arb(0), arb(0)]
                    ssq = [arb(0), arb(0), arb(0), arb(0)]
                    j_quad = arb(0)
                    for ii in range(P_RES):
                        ri = r0_idx + ii
                        ui, vi, v2i, snti = us[ri], vs[ri], v2s[ri], sints[ri]
                        gexi = fgex[ri]
                        wi = fejer7[ii]
                        for jj in range(P_RES):
                            cj = c0_idx + jj
                            stj = sts[cj]
                            nus = f_nu[ri, cj]
                            bs = f_b[ri, cj]
                            if is_vac:
                                Im = None; rhop = None
                            else:
                                nup = ui * nus
                                Bp = arb(1) + ui * ui * bs
                                omp = ui * ui * ui * f_om[ri, cj]
                                rhop = (vi / ui) * stj
                                alpp = nup.exp()
                                ep = E0 / alpp
                                bvp = omp * rhop * Bp / (alpp * alpp)
                                v0p = L0 * alpp / (rhop * Bp)
                                if not (bvp > arb(0)):
                                    require(_is_vacuum_certain(
                                        ui, vi, stj, nup, Bp, omp * rhop, E0, L0),
                                        "res node: b_v <= 0 and not vacuum")
                                    Im = None
                                elif ep <= arb(1) or (arb(1) + v0p * v0p).sqrt() + bvp * v0p >= ep:
                                    Im = None
                                else:
                                    n_mat_pts += 1
                                    Im = matter_exact_33(ep, bvp, v0p, beta_1, False)
                            rv = _eval_res_from_fields(
                                ui, vi, v2i, stj, snti,
                                nus, fr_nu[ri, cj], ft_nu[ri, cj], fl_nu[ri, cj],
                                bs, fr_b[ri, cj], ft_b[ri, cj], fl_b[ri, cj], fex_b[ri, cj],
                                fr_om[ri, cj], ft_om[ri, cj], fl_om[ri, cj],
                                f_g[ri, cj], fl_g[ri, cj] + gexi, K, Im, rhop, False, 1)
                            for k in range(4):
                                av = aub(rv[k])
                                if av > mx[k]:
                                    mx[k] = av
                                ssq[k] += av * av
                            if not is_vac:
                                j_quad += (wi * fejer7[jj]) * rv[4]
                    for k in range(4):
                        sup_k = ub(lam7_sq * mx[k] + err_r[k])
                        r_max[k] = max_ub(r_max[k], sup_k)
                        rms_k = ub(ssq[k] * inv_p2).sqrt()
                        l2_k = sq_area * (pi2 * rms_k + err_r[k])
                        wk = w4_ub if k == 2 else w3_ub
                        r_l2_sq[k] = ub(r_l2_sq[k] + wk * l2_k * l2_k)
                        if k == 2:
                            rb_l3_cu = ub(rb_l3_cu + w4_ub * area * sup_k * sup_k * sup_k)
                    if not is_vac:
                        j_err = ub(area * err_r[4])
                        j_val = ht * hth * j_quad
                        J_bar = J_bar + iv(j_val - j_err, j_val + j_err)

            # --- (B) Linearized coefficient fits |c - P_c| (p = 6) ---
            sl_t = 1
            sl_th = 1
            for k, (nm, _, _) in enumerate(COEFF_SPECS):
                tol_k = tol_lin_c2 if nm.startswith("c_2") else tol_lin
                st_k = _choose_sub(ht_c, Mt_l[k], P_LIN, fac5, tol_k)
                sh_k = _choose_sub(hth_c, lam5 * Mh_l[k], P_LIN, fac5, tol_k)
                if st_k > sl_t:
                    sl_t = st_k
                if sh_k > sl_th:
                    sl_th = sh_k

            _, us5, vs5, v2s5, _, ro5, _, ht5 = get_rad_fine(sl_t, P_LIN, nodes5, False)
            _, sts5, ao5, _, hth5 = get_ang_fine(ith, sl_th, P_LIN, nodes5, False)
            ev5 = eval_bar_u_grid(ro5, ao5, need_lap=False)
            ppA = get_pp_fine(sl_t)
            ptf = get_pt_fine(ith, sl_th)
            P_vals = [(ppA[k] * ptf[pt]).tolist() for k, (_, _, pt) in enumerate(COEFF_SPECS)]

            ht5p = (ht5 ** P_LIN) / fac5
            hth5p = (hth5 ** P_LIN) / fac5
            mx_l = [arb(0)] * 36
            nr5 = sl_t * P_LIN
            nc5 = sl_th * P_LIN
            n_fine_lin += sl_t * sl_th
            fn5, frn5, ftn5, _, _ = ev5["nu"]
            fb5, frb5, ftb5, _, _ = ev5["b"]
            fo5, fro5, fto5, _, _ = ev5["om"]
            fg5 = ev5["gam"][0]
            for ri in range(nr5):
                ui, vi, v2i = us5[ri], vs5[ri], v2s5[ri]
                for cj in range(nc5):
                    stj = sts5[cj]
                    nus = fn5[ri, cj]; bs = fb5[ri, cj]; oms = fo5[ri, cj]
                    if is_vac:
                        mtp = None
                    else:
                        nup = ui * nus
                        Bp = arb(1) + ui * ui * bs
                        omp = ui * ui * ui * oms
                        rhop = (vi / ui) * stj
                        alpp = nup.exp()
                        ep = E0 / alpp
                        bvp = omp * rhop * Bp / (alpp * alpp)
                        v0p = L0 * alpp / (rhop * Bp)
                        if not (bvp > arb(0)):
                            require(_is_vacuum_certain(
                                ui, vi, stj, nup, Bp, omp * rhop, E0, L0),
                                "lin node: b_v <= 0 and not vacuum")
                            mtp = None
                        elif ep <= arb(1) or (arb(1) + v0p * v0p).sqrt() + bvp * v0p >= ep:
                            mtp = None
                        else:
                            Im, Iem, Ibm, Ivm = matter_exact_33(ep, bvp, v0p, beta_1, True)
                            mtp = (Im, Iem, Ibm, Ivm, rhop, alpp, ep, bvp, v0p)
                    cv = _eval_lin_from_fields(
                        ui, vi, v2i, stj,
                        nus, frn5[ri, cj], ftn5[ri, cj],
                        bs, frb5[ri, cj], ftb5[ri, cj],
                        oms, fro5[ri, cj], fto5[ri, cj],
                        fg5[ri, cj], E0, K, L0, sE, mtp, False, 1)
                    for k in range(36):
                        av = aub(cv[k] - P_vals[k][ri][cj])
                        if av > mx_l[k]:
                            mx_l[k] = av
            for k in range(36):
                e1 = ht5p * Mt_l[k] + lam5 * hth5p * Mh_l[k]
                e2 = hth5p * Mh_l[k] + lam5 * ht5p * Mt_l[k]
                bd = ub(lam5_sq * mx_l[k] + e1.min(e2))
                dc[k] = max_ub(dc[k], bd)
                if touches_out:
                    dc2_out[k] = max_ub(dc2_out[k], bd)

    return (
        [pack_arb(x) for x in r_l2_sq],
        [pack_arb(x) for x in r_max],
        pack_arb(rb_l3_cu),
        pack_arb(J_bar),
        [pack_arb(x) for x in dc],
        [pack_arb(x) for x in dc2_out],
        n_fine_res, n_fine_lin, n_mat_pts,
    )


# ---------------------------------------------------------------------------
# Step [3b]: Fine-box domain, support, E_blk, xih_tail, L_b, Z_2, and dJ_ball
# ---------------------------------------------------------------------------

def _matter_grad_hess_6(u, v, st, sin_t, nu, B, w, xi, kap, E0, K_bar, L0, sE, beta_subs):
    """Return (H_abs[4][6][6], dS_tb[4], dS_xi[4], dJ_abs[6]) on an inflated box."""
    rho = (v / u) * st
    alp = nu.exp()
    alpi = arb(1) / alp
    alpi2 = alpi * alpi
    Binv = arb(1) / B
    Binv2 = Binv * Binv
    e = E0 * alpi
    bv = w * B * alpi2
    v0 = L0 * alp / (rho * B)
    I, Ie, Ib, Iv, Iee, Ieb, Ibb, Iev, Ibv, Ivv = matter_box_33(
        e, bv, v0, beta_subs, level=2)

    sq2 = arb(2).sqrt()
    pi = arb.pi()
    pi2 = pi * pi
    Om12 = sq2 * u
    Om = arb(2) * u * u
    # First and second derivatives of y = (e, bv, v0) w.r.t. z = (tnu, tw, tb, xi, kap, eta).
    # Only indices (0, 1, 2, 5) are nonzero.
    z = arb(0)
    dy = [
        [-Om12 * e, z, z, z, z, sE * alpi],
        [arb(-2) * Om12 * bv, Om12 * B * alpi2, Om * w * alpi2, z, z, z],
        [Om12 * v0, z, -Om * v0 * Binv, z, z, z],
    ]
    # Sparse nonzero d2y[r][(a, b)] for a <= b
    d2y_0 = {
        (0, 0): Om12 * Om12 * e,
        (0, 5): -Om12 * sE * alpi,
    }
    d2y_1 = {
        (0, 0): arb(4) * Om12 * Om12 * bv,
        (0, 1): arb(-2) * Om12 * Om12 * B * alpi2,
        (0, 2): arb(-2) * Om12 * Om * w * alpi2,
        (1, 2): Om12 * Om * alpi2,
    }
    d2y_2 = {
        (0, 0): Om12 * Om12 * v0,
        (0, 2): -Om12 * Om * v0 * Binv,
        (2, 2): arb(2) * Om * Om * v0 * Binv2,
    }
    d2y = (d2y_0, d2y_1, d2y_2)

    u4 = u ** 4; u5 = u4 * u; u6 = u5 * u
    rho3 = rho * rho * rho
    e2xk = (arb(2) * xi + kap).exp()
    em2 = (arb(-2) * nu).exp()
    em4 = em2 * em2
    B2 = B * B; B3 = B2 * B; B4 = B3 * B
    specs = (
        (0, -2, 3, -sq2 * pi2 * K_bar * rho3 / u5 * e2xk * em2 * B3),
        (3, 0, 2, arb(4) * sq2 * pi2 * K_bar * rho3 / u5 * e2xk * B2),
        (1, -2, 4, arb(-2) * pi2 * K_bar * rho3 / u6 * e2xk * em2 * B4),
        (2, -2, 3, arb(-4) * pi2 * K_bar * rho3 / u4 * e2xk * em2 * B3),
    )
    H_abs = []
    dS_tb = []
    dS_xi = []
    for k, p_nu, p_B, P in specs:
        Ik = I[k]
        gI = (Ie[k], Ib[k], Iv[k])
        hI = ((Iee[k], Ieb[k], Iev[k]),
              (Ieb[k], Ibb[k], Ibv[k]),
              (Iev[k], Ibv[k], Ivv[k]))
        Ia = [gI[0] * dy[0][a] + gI[1] * dy[1][a] + gI[2] * dy[2][a] for a in range(6)]
        gP = (arb(p_nu) * Om12, z, arb(p_B) * Om * Binv, arb(2), arb(1), z)
        dS_tb.append(aub(P * (gP[2] * Ik + Ia[2])))
        dS_xi.append(aub(P * arb(2) * Ik))
        mat = [[z] * 6 for _ in range(6)]
        for a in range(6):
            for b in range(a, 6):
                Iab = z
                if a in (0, 1, 2, 5) and b in (0, 1, 2, 5):
                    for r in range(3):
                        dra = dy[r][a]
                        if dra is z:
                            continue
                        for s in range(3):
                            dsb = dy[s][b]
                            if dsb is not z:
                                Iab += hI[r][s] * dra * dsb
                    for r in range(3):
                        v2 = d2y[r].get((a, b))
                        if v2 is not None:
                            Iab += gI[r] * v2
                pab = gP[a] * gP[b]
                if a == 2 and b == 2:
                    pab -= arb(p_B) * Om * Om * Binv2
                val = aub(P * (pab * Ik + gP[a] * Ia[b] + gP[b] * Ia[a] + Iab))
                mat[a][b] = val
                mat[b][a] = val
        H_abs.append(mat)

    # Komar J_dens gradient: P_J = 4 pi^2 K_bar (v^2 sin_t st^2 / u^5) rho^3 e^{2xi+kap-4nu} B^5
    PJ = arb(4) * pi2 * K_bar * (v * v * sin_t * st * st / u5) * rho3 * e2xk * em4 * B4 * B
    gIJ = (Ie[3], Ib[3], Iv[3])
    gPJ = (arb(-4) * Om12, z, arb(5) * Om * Binv, arb(2), arb(1), z)
    dJ_abs = [aub(PJ * (gPJ[a] * I[3] + gIJ[0] * dy[0][a] + gIJ[1] * dy[1][a] + gIJ[2] * dy[2][a]))
              for a in range(6)]
    return H_abs, dS_tb, dS_xi, dJ_abs


def _stack_tight_rad_0(model, t_ivs, extra=3):
    """Evaluate centered-form-tightened order-0 radial modes on t_ivs."""
    Nl = model["cert"]["Nl"]
    nt = len(t_ivs)
    us = []; vs = []; v2s = []
    rjs = []
    for tiv in t_ivs:
        u_s, v_s, v2_s, _, rj = eval_rad_modes_tjet(model, tiv, 1, extra=extra)
        us.append(u_s[0]); vs.append(v_s[0]); v2s.append(v2_s[0])
        rjs.append(rj)
    ro = {}
    for kind in ("nu", "b", "om", "gam"):
        def _st(slot):
            if rjs[0][kind][slot] is None:
                return None
            return arb_mat(nt, Nl, [
                rjs[i][kind][slot][0, c] for i in range(nt) for c in range(Nl)
            ])
        ro[kind] = (_st(0), _st(1), _st(2), None, None)
    return us, vs, v2s, ro


def _stack_ang_col0(ajs, Nl, need_bex=False):
    """Stack column 0 of a list of angular th-jet dicts into an ang_out dict."""
    nth = len(ajs)
    ao = {}
    for kind in ("nu", "b", "om", "gam"):
        def _st(slot):
            if ajs[0][kind][slot] is None:
                return None
            return arb_mat(Nl, nth, [
                ajs[j][kind][slot][r, 0] for r in range(Nl) for j in range(nth)
            ])
        ex = _st(2) if (kind == "b" and need_bex) else None
        ao[kind] = (_st(0), _st(1), ex)
    return ao


def certify_e_sup_from_poly(model, dc):
    """Certify all 24 E_blk suprema via 2D MVT centered form on P_c plus dc."""
    cert = model["cert"]
    Mc, Mt = cert["Mc"], cert["Mt"]
    pi2 = arb.pi() / arb(2)
    np_, nt_ = NP_ESUP, NT_ESUP
    ph_ivs = [iv(pi2 * rat(i, np_), pi2 * rat(i + 1, np_)) for i in range(np_)]
    th_ivs = [iv(pi2 * rat(j, nt_), pi2 * rat(j + 1, nt_)) for j in range(nt_)]
    ph_m = [p.mid() for p in ph_ivs]
    th_m = [t.mid() for t in th_ivs]
    hps = [aub(p - pm) for p, pm in zip(ph_ivs, ph_m)]
    hts = [aub(t - tm) for t, tm in zip(th_ivs, th_m)]

    pp_m = {pc: _trig_phi_mat(ph_m, pc, Mc) for pc in ("c", "s")}
    pt_m = {pt: _trig_th_mat_T(th_m, pt, Mt) for pt in ("ce", "se", "so", "co")}
    pt_i = {pt: _trig_th_mat_T(th_ivs, pt, Mt) for pt in ("ce", "se", "so", "co")}
    dpp_c = []
    dpp_s = []
    for ph in ph_ivs:
        dpp_c.append(arb(0))
        for j in range(1, Mc + 1):
            jp = j * ph
            dpp_c.append((-j) * jp.sin())
            dpp_s.append(j * jp.cos())
    dpp = {"c": arb_mat(np_, Mc + 1, dpp_c), "s": arb_mat(np_, Mc, dpp_s)}
    dpt = {}
    for pt in ("ce", "se", "so", "co"):
        cols = [_trig_th_deriv_col(tiv, pt, Mt, 1) for tiv in th_ivs]
        nr = cols[0].nrows()
        dpt[pt] = arb_mat(nr, nt_, [
            cols[j][r, 0] for r in range(nr) for j in range(nt_)
        ])

    spec_map = {nm: (pc, pt) for nm, pc, pt in COEFF_SPECS}
    lp_mat = model["lp_mat"]

    def _box_mr(nm):
        pc, pt = spec_map[nm]
        A = lp_mat[nm]
        pmA = pp_m[pc] * A
        Pm = (pmA * pt_m[pt]).tolist()
        Pp = ((dpp[pc] * A) * pt_i[pt]).tolist()
        Pt = (pmA * dpt[pt]).tolist()
        return Pm, Pp, Pt, dc[nm]

    def _sup_scalar(nm):
        Pm, Pp, Pt, d = _box_mr(nm)
        mx = arb(0)
        for i in range(np_):
            hp = hps[i]
            rm, rp, rt = Pm[i], Pp[i], Pt[i]
            for j in range(nt_):
                val = aub(rm[j]) + aub(rp[j]) * hp + aub(rt[j]) * hts[j]
                if not (val <= mx):
                    mx = max_ub(mx, val)
        return ub(mx + d)

    def _sup_s2y(nm):
        Pm, Pp, Pt, d = _box_mr(nm)
        mx = arb(0)
        for i in range(np_):
            hp = hps[i]
            sc2 = aub((arb(2) * ph_ivs[i]).sin()) * arb(2)
            rm, rp, rt = Pm[i], Pp[i], Pt[i]
            for j in range(nt_):
                val = aub(rm[j]) + aub(rp[j]) * hp + aub(rt[j]) * hts[j] + d
                s2y_sq = sc2 * st_ubs[j]
                v2 = s2y_sq * val * val
                if not (v2 <= mx):
                    mx = max_ub(mx, v2)
        return ub(mx.sqrt())

    def _sup_grad(nm_r, nm_t):
        Pmr, Ppr, Ptr, dr = _box_mr(nm_r)
        Pmt, Ppt, Ptt, dt_ = _box_mr(nm_t)
        mx = arb(0)
        for i in range(np_):
            hp = hps[i]
            rmr, rpr, rtr = Pmr[i], Ppr[i], Ptr[i]
            rmt, rpt, rtt = Pmt[i], Ppt[i], Ptt[i]
            for j in range(nt_):
                ht = hts[j]
                aa = aub(rmr[j]) + aub(rpr[j]) * hp + aub(rtr[j]) * ht + dr
                bb = aub(rmt[j]) + aub(rpt[j]) * hp + aub(rtt[j]) * ht + dt_
                v2 = aa * aa + bb * bb
                if not (v2 <= mx):
                    mx = max_ub(mx, v2)
        return ub(mx.sqrt())

    def _sup_wgrad(nm_r, nm_t):
        Pmr, Ppr, Ptr, dr = _box_mr(nm_r)
        Pmt, Ppt, Ptt, dt_ = _box_mr(nm_t)
        mx = arb(0)
        for i in range(np_):
            hp = hps[i]
            ov2 = arb(1) + _pos_sq_iv(ph_ivs[i].sin())
            rmr, rpr, rtr = Pmr[i], Ppr[i], Ptr[i]
            rmt, rpt, rtt = Pmt[i], Ppt[i], Ptt[i]
            for j in range(nt_):
                ht = hts[j]
                rr = aub(rpr[j]) * hp + aub(rtr[j]) * ht + dr
                rt_ = aub(rpt[j]) * hp + aub(rtt[j]) * ht + dt_
                ar = iv(rmr[j] - rr, rmr[j] + rr)
                at = iv(rmt[j] - rt_, rmt[j] + rt_)
                aa = aub(ar)
                bb = aub(at)
                cc = aub(ar * (ov2 * sts[j]) + at * cts[j])
                v2 = aa * aa + bb * bb + cc * cc
                if not (v2 <= mx):
                    mx = max_ub(mx, v2)
        return ub(mx.sqrt())

    sts = [t.sin() for t in th_ivs]
    cts = [t.cos() for t in th_ivs]
    st_ubs = [aub(s) for s in sts]
    return {
        "00_0": _sup_scalar("c_00_0"), "00_g": _sup_grad("c_00_r", "c_00_t"),
        "10_0": _sup_scalar("c_10_0"), "10_g": _sup_grad("c_10_r", "c_10_t"),
        "20_0": _sup_s2y("c_20_0"),
        "30_0": _sup_scalar("c_30_0"), "30_g": _sup_grad("c_30_r", "c_30_t"),
        "01_0": _sup_scalar("c_01_0"), "01_g": _sup_wgrad("c_01_r", "c_01_t"),
        "11_0": _sup_scalar("c_11_0"), "11_g": _sup_wgrad("c_11_r", "c_11_t"),
        "21_0": _sup_s2y("c_21_0"),
        "31_0": _sup_scalar("c_31_0"), "31_g": _sup_wgrad("c_31_r", "c_31_t"),
        "02_0": _sup_scalar("c_02_0"), "02_g": _sup_grad("c_02_r", "c_02_t"),
        "12_0": _sup_scalar("c_12_0"), "12_g": _sup_grad("c_12_r", "c_12_t"),
        "22_0": _sup_scalar("c_22_0"), "32_0": _sup_scalar("c_32_0"),
        "03_0": _sup_scalar("c_03_0"), "13_0": _sup_scalar("c_13_0"),
        "23_0": _sup_scalar("c_23_0"), "33_0": _sup_scalar("c_33_0"),
    }


def certify_box_bounds(model, sob, tb_res_inf, gb_res_inf):
    """Step [3b]: global domain, support, geo norms, xih_tail, L_b, Z_2, dJ_ball."""
    cert = model["cert"]
    pi = arb.pi()
    pi2 = pi / arb(2)
    sq2 = arb(2).sqrt()
    ys = cert["y_star"]
    L0 = cert["L0"]
    sE = cert["sE"]
    r0 = cert["r0"]
    sig = cert["sig"]
    E0_bar = model["E0_bar"]
    K_bar = model["K_bar"]
    beta_b = model["beta_box"]
    Kh, Mg = cert["Kh"], cert["Mg"]
    a_g = model["a_g"]

    dt = pi / arb(NT_BOX)
    dth = pi2 / arb(NTH_BOX)
    area = dt * dth
    t_ivs = [iv(dt * i, dt * (i + 1)) for i in range(NT_BOX)]
    th_ivs = [iv(dth * j, dth * (j + 1)) for j in range(NTH_BOX)]
    sints = [t.sin() for t in t_ivs]
    sts = [th.sin() for th in th_ivs]
    cts = [th.cos() for th in th_ivs]

    us, vs, v2s, ro = _stack_tight_rad_0(model, t_ivs, extra=3)
    ajs = [eval_ang_modes_thjet(model, tiv, 1, extra=3) for tiv in th_ivs]
    ao = _stack_ang_col0(ajs, cert["Nl"], need_bex=False)
    ev = eval_bar_u_grid(ro, ao, need_lap=False)
    f_nu, fr_nu, ft_nu, _, _ = ev["nu"]
    f_b, fr_b, ft_b, _, _ = ev["b"]
    f_om, fr_om, ft_om, _, _ = ev["om"]
    f_g = ev["gam"][0]

    # Exact-midpoint values for 2D MVT centered form of (nu, B, om).
    t_mids = [t.mid() for t in t_ivs]
    th_mids = [th.mid() for th in th_ivs]
    dt_ivs = [t - tm for t, tm in zip(t_ivs, t_mids)]
    dth_ivs = [th - thm for th, thm in zip(th_ivs, th_mids)]
    us_m, _, _, ro_m = eval_rad_modes_grid(model, t_mids, need_lap=False)
    ao_m = eval_ang_modes_grid(model, th_mids, need_bex=False)
    ev_m = eval_bar_u_grid(ro_m, ao_m, need_lap=False)
    fm_nu = ev_m["nu"][0]
    fm_b = ev_m["b"][0]
    fm_om = ev_m["om"][0]

    dtnu_r = ub(sob["C_inf"] * r0 / sig[0])
    dtw_r = ub(sob["C_inf"] * r0 / sig[1])
    dtb_r = ub(tb_res_inf + sob["C_b_inf"] * r0 / sig[2])
    dkap_r = ub(r0)
    deta_r = ub(r0)
    E0_inf = iv(E0_bar - sE * deta_r, E0_bar + sE * deta_r)
    req_gt(E0_inf, arb(0), "E0_inf <= 0")
    req_lt(E0_inf, arb(1), "E0_inf >= 1")
    kap_inf = iv(-dkap_r, dkap_r)

    # Pass 1 (acyclic): global B_min, B_max, nu_min, nu_max on inflated ball.
    i2 = rat(1, 2)
    B_min = None
    B_max = None
    nu_min = None
    nu_max = None
    for i in range(NT_BOX):
        u = us[i]; v2 = v2s[i]; um = us_m[i]
        u2 = u * u; um2 = um * um
        hsnt = sints[i] * i2; dti = dt_ivs[i]
        dB_i = arb(2) * u2 * dtb_r
        dnu_i = sq2 * u * dtnu_r
        for j in range(NTH_BOX):
            dthj = dth_ivs[j]
            Bb_cf = (arb(1) + um2 * fm_b[i, j]
                     + (hsnt * u * fr_b[i, j]) * dti
                     + (v2 * u2 * ft_b[i, j]) * dthj)
            Bb = fin((arb(1) + u2 * f_b[i, j]).intersection(Bb_cf))
            Bi = iv(Bb - dB_i, Bb + dB_i)
            B_min = lb(Bi) if B_min is None else min_lb(B_min, Bi)
            B_max = ub(Bi) if B_max is None else max_ub(B_max, Bi)
            nub_cf = (um * fm_nu[i, j]
                      + (hsnt * fr_nu[i, j]) * dti
                      + (v2 * u * ft_nu[i, j]) * dthj)
            nub = fin((u * f_nu[i, j]).intersection(nub_cf))
            nui = iv(nub - dnu_i, nub + dnu_i)
            nu_min = lb(nui) if nu_min is None else min_lb(nu_min, nui)
            nu_max = ub(nui) if nu_max is None else max_ub(nu_max, nui)
    req_gt(B_min, arb(0), "global B_min <= 0")

    # Now dxi_r on D_* is strictly acyclic.
    dB0_r = ub(arb(2) * (tb_res_inf + sob["C_b_0"] * r0 / sig[2]))
    dxi_r = ub(sob["C_xi_inf"] * r0 / sig[3] + dB0_r / B_min)
    dz_ball = (dtnu_r, dtw_r, dtb_r, dxi_r, dkap_r, deta_r)

    # Pass 2: support, omega > 0 on D_*, E_blk suprema, geo norms, xih_tail, H_l2, dJ.
    rD_star = ub(((arb(1) - ys) / (arb(1) + ys)).sqrt())
    # Precompute C_xih_k = sum_{k=Kh}^inf ||phi_k|| * rD(y)^{k - Kh} <= ...
    # For k >= Kh > Mg:
    #   |psi_k(y)| <= rD(y)^{k - Kh} * sum_{m=0}^{Mg} (|a_m|/2) (rD^{Kh-m} + rD^{Kh+m})
    #   ||phi_k|| <= rD_*^{k+1} / (pi sqrt(2 (Kh+1)))
    # Sum over k >= Kh (exact geometric series):
    #   sum_{k=Kh}^inf ||phi_k|| * |psi_k(y)| <= [rD_*^{Kh+1} / (pi sqrt(2(Kh+1)))]
    #       * [1 / (1 - rD_* * rD(y))] * sum_m (|a_m|/2) (rD^{Kh-m} + rD^{Kh+m}).
    xih_pref = ub((rD_star ** (Kh + 1)) / (pi * arb(2 * (Kh + 1)).sqrt()))

    om_min_K = None
    bv_max_out = arb(0)
    E_gap_out = None
    rho_supp_min = None
    rho_supp_max = arb(0)
    r_supp_max = arb(0)
    z_supp_max = arb(0)
    n_supp_boxes = 0

    # Geometric norms (bar_p, bar_q, bar_sB; W on inflated ball)
    p4_4 = arb(0); q4_4 = arb(0); sB4_4 = arb(0)
    p_inf = arb(0); q_inf = arb(0)
    W0_inf = arb(0); W3_inf = arb(0)
    W0_q4_4 = arb(0); W0_q2_2 = arb(0)
    W3_q4_4 = arb(0); W3_q2_2 = arb(0)

    # Matter L2 accumulators (inflated ball; also bounds bar_u since bar_u is in the ball)
    xih_l2_sq = [arb(0)] * 4       # for k >= Kh tail
    dStb_l2_sq = [arb(0)] * 4      # inflated (for L_b)
    dSxi_l2_sq = [arb(0)] * 4      # inflated (for L_b, D^2 Xi, eps_poly, g_err)
    H_l2_sq = [[[arb(0)] * 6 for _ in range(6)] for _ in range(4)]
    dJ_ball = arb(0)

    i2sq2 = arb(1) / (arb(2) * sq2)

    gap_tgt = rat(1, 1000)

    def _check_vac_sub(ta_b, tb_b, tha_b, thb_b, depth, tag):
        """Bisect a boundary box touching y1 <= y_star; return (min_gap_out, all_vac)."""
        tm_b = (ta_b + tb_b) * i2
        thm_b = (tha_b + thb_b) * i2
        ts_b = [iv(ta_b, tm_b), iv(tm_b, tb_b)]
        ths_b = [iv(tha_b, thm_b), iv(thm_b, thb_b)]
        us_b, vs_b, _, ro_b = eval_rad_modes_grid(model, ts_b, need_lap=False)
        ao_b = eval_ang_modes_grid(model, ths_b, need_bex=False)
        ev_b = eval_bar_u_grid(ro_b, ao_b, need_lap=False)
        g_min = None
        all_vac = True
        for a in range(2):
            ua = us_b[a]; va = vs_b[a]; ua2 = ua * ua
            sa = ta_b if a == 0 else tm_b
            sb = tm_b if a == 0 else tb_b
            for b in range(2):
                stb = ths_b[b].sin()
                ha = tha_b if b == 0 else thm_b
                hb = thm_b if b == 0 else thb_b
                y1b = arb(2) * ua * va * stb
                nub_ = ua * ev_b["nu"][0][a, b]
                Bb_ = arb(1) + ua2 * ev_b["b"][0][a, b]
                wb_ = va * ua2 * stb * ev_b["om"][0][a, b]
                nui_ = iv(nub_ - sq2 * ua * dtnu_r, nub_ + sq2 * ua * dtnu_r)
                Bi_ = iv(Bb_ - arb(2) * ua2 * dtb_r, Bb_ + arb(2) * ua2 * dtb_r)
                wi_ = iv(wb_ - sq2 * ua * dtw_r, wb_ + sq2 * ua * dtw_r)
                if not (y1b > ys):
                    gp = _vacuum_gap_lb(ua, va, stb, nui_, Bi_, wi_, E0_inf, L0)
                    if gp > gap_tgt or (depth >= 4 and gp > arb(0)):
                        g_min = gp if g_min is None else min_lb(g_min, gp)
                    else:
                        require(depth < 4, f"support containment failed at box {tag}")
                        gs, av = _check_vac_sub(sa, sb, ha, hb, depth + 1, tag)
                        if gs is not None:
                            g_min = gs if g_min is None else min_lb(g_min, gs)
                        if not av:
                            all_vac = False
                else:
                    if not _is_vacuum_certain(ua, va, stb, nui_, Bi_, wi_, E0_inf, L0):
                        all_vac = False
        return g_min, all_vac

    for i in range(NT_BOX):
        u = us[i]; v = vs[i]; v2 = v2s[i]; snt = sints[i]
        u2 = u * u; u3 = u2 * u
        um = us_m[i]; um2 = um * um; um3 = um2 * um
        hsnt = snt * i2; dti = dt_ivs[i]
        u_pos = bool(u > arb(0))
        Om12 = sq2 * u; Om = arb(2) * u2
        dnu_i = Om12 * dtnu_r
        dw_i = Om12 * dtw_r
        dB_i = Om * dtb_r
        v3_t = ub(arb(16) * pi * u2 * v * snt * area)
        v4_t = ub(arb(64) * pi * u2 * u * v2 * snt * area)
        for j in range(NTH_BOX):
            st = sts[j]; ct = cts[j]; dthj = dth_ivs[j]
            st_ub = ub(st)
            vol3 = ub(v3_t * st_ub)
            vol4 = ub(v4_t * st_ub * st_ub)
            y1 = arb(2) * u * v * st

            nus = f_nu[i, j]; nurs = fr_nu[i, j]; nuts = ft_nu[i, j]
            bs = f_b[i, j]; brs = fr_b[i, j]; bts = ft_b[i, j]
            oms = f_om[i, j]; omrs = fr_om[i, j]; omts = ft_om[i, j]
            gams = f_g[i, j]

            nub = fin((u * nus).intersection(
                um * fm_nu[i, j] + (hsnt * nurs) * dti + (v2 * u * nuts) * dthj))
            Bb = fin((arb(1) + u2 * bs).intersection(
                arb(1) + um2 * fm_b[i, j] + (hsnt * u * brs) * dti + (v2 * u2 * bts) * dthj))
            wb = v * u2 * st * oms
            if u_pos:
                omb = fin((u3 * oms).intersection(
                    um3 * fm_om[i, j] + (hsnt * u2 * omrs) * dti + (v2 * u3 * omts) * dthj))
                wb = fin(wb.intersection(omb * (v / u) * st))
            nui = iv(nub - dnu_i, nub + dnu_i)
            Bi = iv(Bb - dB_i, Bb + dB_i)
            wi = iv(wb - dw_i, wb + dw_i)

            # Support containment on y1 <= y_star, and omega > 0 on y1 >= y_star.
            if not (y1 > ys):
                bvi = wi * Bi * (arb(-2) * nui).exp()
                bv_max_out = max_ub(bv_max_out, aub(bvi))
                gap = _vacuum_gap_lb(u, v, st, nui, Bi, wi, E0_inf, L0)
                if gap > gap_tgt:
                    E_gap_out = gap if E_gap_out is None else min_lb(E_gap_out, gap)
                    vac_inf = True
                else:
                    gs, vac_inf = _check_vac_sub(
                        dt * i, dt * (i + 1), dth * j, dth * (j + 1), 1, (i, j))
                    if gs is not None:
                        E_gap_out = gs if E_gap_out is None else min_lb(E_gap_out, gs)
            else:
                vac_inf = _is_vacuum_certain(u, v, st, nui, Bi, wi, E0_inf, L0)

            if not (y1 < ys):
                req_gt(u, arb(0), "D_* box: u <= 0")
                rho_ij = (v / u) * st
                req_gt(rho_ij, arb(0), "D_* box: rho <= 0")
                omi = wi / rho_ij
                req_gt(omi, arb(0), f"omega <= 0 on D_* at box ({i},{j})")
                om_min_K = lb(omi) if om_min_K is None else min_lb(om_min_K, omi)

            # Geometric norms on this box (use aub before squaring to avoid negative radii).
            def _gn(ar, at):
                aa = aub(ar); bb = aub(at)
                return ub((aa * aa + bb * bb).sqrt())

            pm = ub(i2 * aub(v) * _gn(nurs, nuts))
            qm = ub(i2sq2 * aub(v2) * aub(st) * _gn(omrs, omts))
            sm = ub(i2sq2 * aub(v) * _gn(brs, bts))
            p_inf = max_ub(p_inf, pm)
            q_inf = max_ub(q_inf, qm)
            pm2 = pm * pm; qm2 = qm * qm; sm2 = sm * sm
            p4_4 = ub(p4_4 + vol3 * pm2 * pm2)
            q4_4 = ub(q4_4 + vol3 * qm2 * qm2)
            sB4_4 = ub(sB4_4 + vol3 * sm2 * sm2)
            Wi = (arb(-4) * nui).exp() * Bi * Bi
            w0m = ub(Om12 * Wi)
            w3m = ub(Om * Wi)
            W0_inf = max_ub(W0_inf, w0m)
            W3_inf = max_ub(W3_inf, w3m)
            w0q = w0m * qm; w3q = w3m * qm
            w0q2 = w0q * w0q; w3q2 = w3q * w3q
            W0_q4_4 = ub(W0_q4_4 + vol3 * w0q2 * w0q2)
            W3_q4_4 = ub(W3_q4_4 + vol3 * w3q2 * w3q2)
            t0q = w0m * qm2; t3q = w3m * qm2
            W0_q2_2 = ub(W0_q2_2 + vol3 * t0q * t0q)
            W3_q2_2 = ub(W3_q2_2 + vol3 * t3q * t3q)

            if not vac_inf:
                # Every point of the box with y1 <= y_star is already proved vacuum
                # on the inflated ball (where matter and all its derivatives vanish);
                # on the remaining points y1 > y_star, |xi - xi_bar| <= dxi_r holds.
                n_supp_boxes += 1
                r_ij = v / u
                rho_ij = r_ij * st
                rho_supp_min = lb(rho_ij) if rho_supp_min is None else min_lb(rho_supp_min, rho_ij)
                rho_supp_max = max_ub(rho_supp_max, rho_ij)
                r_supp_max = max_ub(r_supp_max, r_ij)
                z_supp_max = max_ub(z_supp_max, r_ij * ct)

                y1_lo = lb(y1)
                if y1_lo < lb(ys):
                    y1_lo = lb(ys)
                rd_num = ub(arb(1) - y1_lo)
                rD_ub = arb(0) if rd_num <= arb(0) else ub((rd_num / (arb(1) + y1_lo)).sqrt())
                p_sum = arb(0)
                for m in range(Mg + 1):
                    p_sum += i2 * aub(a_g[m]) * (rD_ub ** (Kh - m) + rD_ub ** (Kh + m))
                xih_fac = ub(xih_pref * p_sum / (arb(1) - rD_star * rD_ub))
                vols = (vol3, vol3, vol4, vol3)

                # Inflated matter Hessian, dS_tb, dS_xi, xih_tail, and dJ_ball.
                xib = u2 * gams + Bb.log()
                xii = iv(xib - dxi_r, xib + dxi_r)
                Ha, dtb_a, dxi_a, dJa = _matter_grad_hess_6(
                    u, v, st, snt, nui, Bi, wi, xii, kap_inf, E0_inf,
                    K_bar, L0, sE, beta_b)
                for k in range(4):
                    vk = vols[k]
                    dStb_l2_sq[k] = ub(dStb_l2_sq[k] + vk * dtb_a[k] * dtb_a[k])
                    dSxi_l2_sq[k] = ub(dSxi_l2_sq[k] + vk * dxi_a[k] * dxi_a[k])
                    cxf = dxi_a[k] * xih_fac
                    xih_l2_sq[k] = ub(xih_l2_sq[k] + vk * cxf * cxf)
                    Hk = H_l2_sq[k]
                    Hak = Ha[k]
                    for a in range(6):
                        for b in range(a, 6):
                            hv = Hak[a][b]
                            Hk[a][b] = ub(Hk[a][b] + vk * hv * hv)
                dj_box = sum((dJa[a] * dz_ball[a] for a in range(6)), arb(0))
                dJ_ball = ub(dJ_ball + area * dj_box)

    req_lt(bv_max_out, arb(1), "|b_v| >= 1 outside D_*")
    require(E_gap_out is not None and om_min_K is not None, "missing D_* or exterior boxes")
    req_gt(E_gap_out, arb(0), "E_gap_out <= 0")
    req_gt(om_min_K, arb(0), "om_min_K <= 0")
    require(n_supp_boxes > 0, "no active matter boxes found")

    H_l2 = [[[arb(0)] * 6 for _ in range(6)] for _ in range(4)]
    for k in range(4):
        for a in range(6):
            for b in range(a, 6):
                hv = ub(H_l2_sq[k][a][b].sqrt())
                H_l2[k][a][b] = hv
                H_l2[k][b][a] = hv

    dSxi_l2 = [ub(x.sqrt()) for x in dSxi_l2_sq]
    return {
        "B_min": B_min, "B_max": B_max, "nu_min": nu_min, "nu_max": nu_max,
        "om_min_K": om_min_K, "bv_max_out": bv_max_out, "E_gap_out": E_gap_out,
        "rho_supp_min": rho_supp_min, "rho_supp_max": rho_supp_max,
        "r_supp_max": r_supp_max, "z_supp_max": z_supp_max,
        "n_supp_boxes": n_supp_boxes,
        "p4": ub(p4_4.sqrt().sqrt()), "q4": ub(q4_4.sqrt().sqrt()),
        "sB4": ub(sB4_4.sqrt().sqrt()), "p_inf": p_inf, "q_inf": q_inf,
        "W0_inf": W0_inf, "W3_inf": W3_inf,
        "W0_q4": ub(W0_q4_4.sqrt().sqrt()), "W0_q2": ub(W0_q2_2.sqrt()),
        "W3_q4": ub(W3_q4_4.sqrt().sqrt()), "W3_q2": ub(W3_q2_2.sqrt()),
        "c_xi_l2": dSxi_l2,
        "xih_k_l2": [ub(x.sqrt()) for x in xih_l2_sq],
        "dStb_l2": [ub(x.sqrt()) for x in dStb_l2_sq],
        "dSxi_l2": dSxi_l2,
        "H_l2": H_l2,
        "dJ_ball": dJ_ball,
        "rD_star": rD_star,
    }


# ---------------------------------------------------------------------------
# Step [5]: Separable Gauss-Legendre assembly of V^* U and Gram matrices
# ---------------------------------------------------------------------------

def _gegenbauer_seq(kmax, a, x):
    """Return [C_0^{(a)}(x), ..., C_{kmax}^{(a)}(x)] via 3-term recurrence."""
    if kmax < 0:
        return []
    out = [arb(1)]
    if kmax == 0:
        return out
    out.append(arb(2) * a * x)
    for k in range(2, kmax + 1):
        ck = (arb(2) * (k + a - 1) * x * out[k - 1] - (k + 2 * a - 2) * out[k - 2]) / arb(k)
        out.append(ck)
    return out


def _geg_norm(k, a):
    pi = arb.pi()
    logh = (pi.log() + (arb(1) - arb(2) * a) * arb(2).log()
            + (a * arb(2) + k).lgamma() - arb(k + 1).lgamma()
            - (a + k).log() - arb(2) * a.lgamma())
    return fin((-logh / arb(2)).exp())


def build_hs_groups(kind, Nmax, phis, ths):
    """Build L-grouped orthonormal hyperspherical basis on (phis, ths).

    Modes are ordered by L ascending, then n = L..Nmax ascending.
    For s3_0, index 0 is (n=0, L=0) and index 1 is (n=1, L=0).
    """
    pi = arb.pi()
    if kind == "s3_0":
        dim, L_start, az = 3, 0, arb(4) * pi
    elif kind == "s3_1":
        dim, L_start, az = 3, 1, arb(4) * pi
    elif kind == "s4_0":
        dim, L_start, az = 4, 0, arb(8) * pi
    else:
        dim, L_start, az = 2, 1, arb(2)

    Qc = len(phis)
    Qt = len(ths)
    ccs = [(arb(2) * ph).cos() for ph in phis]
    scs = [(arb(2) * ph).sin() for ph in phis]
    cts = [th.cos() for th in ths]
    sts = [th.sin() for th in ths]

    # Precompute angular Gegenbauer sequences at each th.
    if kind == "s3_0":
        c05 = [_gegenbauer_seq(Nmax, rat(1, 2), ct) for ct in cts]
        c15 = [_gegenbauer_seq(Nmax - 1, rat(3, 2), ct) for ct in cts]
    elif kind == "s3_1":
        c15 = [_gegenbauer_seq(Nmax - 1, rat(3, 2), ct) for ct in cts]
        c25 = [_gegenbauer_seq(Nmax - 2, rat(5, 2), ct) for ct in cts]
    elif kind == "s4_0":
        c10 = [_gegenbauer_seq(Nmax, arb(1), ct) for ct in cts]
        c20 = [_gegenbauer_seq(Nmax - 1, arb(2), ct) for ct in cts]

    groups = []
    lams_all = []
    off = 0
    for L in range(L_start, Nmax + 1, 2):
        kmax = Nmax - L
        ng = kmax + 1
        a = arb(L) + rat(dim - 1, 2)
        nrs = [_geg_norm(k, a) for k in range(ng)]
        lams = [arb((L + k) * (L + k + dim - 1)) + rat(dim * (dim - 2), 4)
                for k in range(ng)]
        lams_all.extend(lams)

        # Radial arrays: R_raw (for V^*), and scaled (R0, R1, R2) for U.
        R_raw = [[arb(0)] * Qc for _ in range(ng)]
        R0 = [[arb(0)] * Qc for _ in range(ng)]
        R1 = [[arb(0)] * Qc for _ in range(ng)] if kind != "s2_1" else None
        R2 = [[arb(0)] * Qc for _ in range(ng)] if (kind != "s2_1" and L >= 1) else None
        scales = [arb(1) / (lm.sqrt() if kind == "s2_1" else lm) for lm in lams]

        for q in range(Qc):
            cc = ccs[q]; sc = scs[q]
            Ck = _gegenbauer_seq(kmax, a, cc)
            dCk = _gegenbauer_seq(kmax - 1, a + arb(1), cc) if (kind != "s2_1" and kmax > 0) else None
            scL = sc ** L
            scLm1 = sc ** (L - 1) if L >= 1 else arb(0)
            scLp1 = scL * sc
            two_a = arb(2) * a
            for k in range(ng):
                nr = nrs[k]
                rv = nr * scL * Ck[k]
                R_raw[k][q] = rv
                inv_l = scales[k]
                R0[k][q] = rv * inv_l
                if kind != "s2_1":
                    dc = two_a * dCk[k - 1] if k > 0 else arb(0)
                    if L == 0:
                        drv = -nr * sc * dc
                    else:
                        drv = nr * (L * scLm1 * cc * Ck[k] - scLp1 * dc)
                    R1[k][q] = drv * inv_l
                    if L >= 1:
                        R2[k][q] = (nr * scLm1 * Ck[k]) * inv_l

        # Angular arrays (length Qt).
        Y = [arb(0)] * Qt
        dY = [arb(0)] * Qt if (kind != "s2_1" and L >= 1) else None
        Yst = [arb(0)] * Qt if kind == "s3_1" else None
        if kind == "s3_0":
            na = (arb(2 * L + 1) / az).sqrt()
            for r in range(Qt):
                Y[r] = na * c05[r][L]
                if L >= 1:
                    dY[r] = -na * sts[r] * c15[r][L - 1]
        elif kind == "s3_1":
            na = (arb(2 * L + 1) / (arb(L * (L + 1)) * az)).sqrt()
            for r in range(Qt):
                cm = c15[r][L - 1]
                Yst[r] = na * cm
                Y[r] = na * sts[r] * cm
                dcm = arb(3) * c25[r][L - 2] if L > 1 else arb(0)
                dY[r] = na * (cts[r] * cm - sts[r] * sts[r] * dcm)
        elif kind == "s4_0":
            na = (arb(4) / (pi * az)).sqrt()
            for r in range(Qt):
                Y[r] = na * c10[r][L]
                if L >= 1:
                    dY[r] = arb(-2) * na * sts[r] * c20[r][L - 1]
        else:
            na = (arb(4) / (pi * az)).sqrt()
            for r in range(Qt):
                Y[r] = na * (L * ths[r]).sin()

        groups.append({
            "L": L, "off": off, "ng": ng, "lams": lams,
            "R_raw": R_raw, "R0": R0, "R1": R1, "R2": R2,
            "Y": Y, "dY": dY, "Yst": Yst,
        })
        off += ng
    return groups, off, lams_all


def _build_psi_phi_gl(model, phis, ths):
    """Evaluate psi_hat_k (Kh) and y1*phi_hat_k (Kh) on the (Qc, Qt) GL grid."""
    cert = model["cert"]
    Kh, Mg = cert["Kh"], cert["Mg"]
    a_g = model["a_g"]
    inv_1py = model["inv_1py"]
    pi = arb.pi()
    c0 = arb(1) / (arb(8) * pi * pi)
    ck = arb(1) / (arb(4) * pi * pi)
    i2 = rat(1, 2)
    Qc, Qt = len(phis), len(ths)
    sts = [th.sin() for th in ths]
    cts = [th.cos() for th in ths]
    # psi_q[q][k][r], yphi_q[q][k][r]
    psi_q = []
    yphi_q = []
    n_hk = Kh + Mg
    My = cert["My"]
    Q_mat = arb_mat(inv_1py)
    for q in range(Qc):
        chi = arb(2) * phis[q]
        sc = chi.sin()
        y4 = -chi.cos()
        y1s = [sc * sts[r] for r in range(Qt)]
        ty1s = [arb(2) * y for y in y1s]
        t_prev2 = [arb(1)] * Qt
        t_prev1 = y1s
        t_flat = list(t_prev2) + list(t_prev1)
        for _ in range(2, My + 1):
            t_cur = [ty * a - b for ty, a, b in zip(ty1s, t_prev1, t_prev2)]
            t_flat.extend(t_cur)
            t_prev2, t_prev1 = t_prev1, t_cur
        Qm = (Q_mat * arb_mat(My + 1, Qt, t_flat)).tolist()
        pq = [[arb(0)] * Qt for _ in range(Kh)]
        fq = [[arb(0)] * Qt for _ in range(Kh)]
        for r in range(Qt):
            y3 = sc * cts[r]
            # Re((y4 + i y3)^m) via real recurrence
            re = arb(1); im = arb(0)
            hk = [arb(0)] * n_hk
            for m in range(n_hk):
                hk[m] = re * Qm[m][r]
                re, im = re * y4 - im * y3, re * y3 + im * y4
            for k in range(Kh):
                s = arb(0)
                for m in range(Mg + 1):
                    s += i2 * a_g[m] * (hk[abs(k - m)] + hk[k + m])
                pq[k][r] = s
                fq[k][r] = (c0 if k == 0 else ck) * hk[k]
        psi_q.append(pq)
        yphi_q.append(fq)
    return psi_q, yphi_q


def _contract_gram(u_groups, H_list, Qc, M_tot):
    """Compute exact symmetric M_tot x M_tot Gram matrix from H_list[q] (Nc x Nc).

    u_groups: list of (off, ng, ch_start, Rs_list) where Rs_list has t in {1,2,3}
    radial arrays of shape (ng, Qc). H_list[q] already includes the radial weight w_c[q].
    """
    Nc = H_list[0].nrows()
    # Transpose H into H_col[a][b] = list of length Qc (for a <= b, or full).
    H_q_rows = [H.tolist() for H in H_list]
    # Precompute B_mat[gi] of shape (t_g * Qc, ng) for each group.
    B_mats = []
    for off, ng, cs, Rs in u_groups:
        tg = len(Rs)
        flat = []
        for t in range(tg):
            Rt = Rs[t]
            for q in range(Qc):
                for j in range(ng):
                    flat.append(Rt[j][q])
        B_mats.append(arb_mat(tg * Qc, ng, flat))

    # Order pairs so the smaller ng is on the left (minimizes Python work).
    G = arb_mat(M_tot, M_tot)
    nG = len(u_groups)
    for gi in range(nG):
        for gj in range(gi, nG):
            ga, gb = (gi, gj) if u_groups[gi][1] <= u_groups[gj][1] else (gj, gi)
            oa, na, csa, Rsa = u_groups[ga]
            ob, nb, csb, Rsb = u_groups[gb]
            ta = len(Rsa); tb = len(Rsb)
            # Extract h[tp][t] of length Qc
            hs = [[ [H_q_rows[q][csa + t][csb + tp] for q in range(Qc)]
                    for t in range(ta) ] for tp in range(tb)]
            flat = []
            if ta == 1:
                R0 = Rsa[0]
                for i in range(na):
                    r0 = R0[i]
                    for tp in range(tb):
                        h0 = hs[tp][0]
                        flat.extend(a * x for a, x in zip(r0, h0))
            elif ta == 2:
                R0, R1 = Rsa[0], Rsa[1]
                for i in range(na):
                    r0, r1 = R0[i], R1[i]
                    for tp in range(tb):
                        h0, h1 = hs[tp][0], hs[tp][1]
                        flat.extend(a * x + b * y for a, b, x, y in zip(r0, r1, h0, h1))
            else:
                R0, R1, R2 = Rsa[0], Rsa[1], Rsa[2]
                for i in range(na):
                    r0, r1, r2 = R0[i], R1[i], R2[i]
                    for tp in range(tb):
                        h0, h1, h2 = hs[tp][0], hs[tp][1], hs[tp][2]
                        flat.extend(a * x + b * y + c * z
                                    for a, b, c, x, y, z in zip(r0, r1, r2, h0, h1, h2))
            blk = arb_mat(na, tb * Qc, flat) * B_mats[gb]
            if ga == gb:
                for i in range(na):
                    G[oa + i, oa + i] = blk[i, i]
                    for j in range(i + 1, na):
                        v = blk[i, j]
                        G[oa + i, oa + j] = v
                        G[oa + j, oa + i] = v
            else:
                for i in range(na):
                    for j in range(nb):
                        v = blk[i, j]
                        G[oa + i, ob + j] = v
                        G[ob + j, oa + i] = v
    return G


def _contract_vu(v_groups, u_groups, K_list, Qc, n_v, M_tot):
    """Compute exact n_v x M_tot matrix V^* U from K_list[q] (Nv_ch x Nc)."""
    K_rows = [K.tolist() for K in K_list]
    B_mats = []
    for off, ng, cs, Rs in u_groups:
        tg = len(Rs)
        flat = []
        for t in range(tg):
            Rt = Rs[t]
            for q in range(Qc):
                for j in range(ng):
                    flat.append(Rt[j][q])
        B_mats.append(arb_mat(tg * Qc, ng, flat))

    out = arb_mat(n_v, M_tot)
    for ov, nv, cv, Rv in v_groups:
        for gj, (ob, nb, csb, Rsb) in enumerate(u_groups):
            tb = len(Rsb)
            hs = [[K_rows[q][cv][csb + tp] for q in range(Qc)] for tp in range(tb)]
            flat = []
            for i in range(nv):
                rv = Rv[i]
                for tp in range(tb):
                    h0 = hs[tp]
                    flat.extend(a * x for a, x in zip(rv, h0))
            blk = arb_mat(nv, tb * Qc, flat) * B_mats[gj]
            for i in range(nv):
                for j in range(nb):
                    out[ov + i, ob + j] = blk[i, j]
    return out


def _gram_job_worker(job_id):
    """Compute one Gram matrix (and associated P_i / V_h^* U_2) via separable GL.

    job_id: 0 -> (G0, P0), 1 -> (G1, P1), 2 -> (G2, P2, VhU),
            3 -> (G3_s3,), 4 -> (G3_s2, P3).
    """
    ctx.threads = 1
    ctx.prec = _SHARED["prec"]
    gl = _SHARED["gl"]
    phis, wphis = gl["phis"], gl["wphis"]
    ths, wths = gl["ths"], gl["wths"]
    Qc, Qt = len(phis), len(ths)
    sts, cts = gl["sts"], gl["cts"]
    scs, v2s = gl["scs"], gl["v2s"]
    hs = gl["hs"]
    offs = gl["offs"]
    M_tot = gl["M_tot"]
    Kh = gl["Kh"]
    P_gl = gl["P_gl"]
    psi_q = gl["psi_q"]
    yphi_q = gl["yphi_q"]
    pi = arb.pi()
    i2 = rat(1, 2)

    row_i = 3 if job_id in (3, 4) else job_id
    # Measure weights (including dchi = 2 dphi and z-symmetry factor 2):
    #   S^3:   8 pi sin^2(chi) dphi * sin(th) dth
    #   S^4:  16 pi sin^3(chi) dphi * sin^2(th) dth
    #   S^2_+: 4    sin(chi)   dphi * dth
    if job_id in (0, 1, 3):
        wc = [arb(8) * pi * scs[q] * scs[q] * wphis[q] for q in range(Qc)]
        wt = [sts[r] * wths[r] for r in range(Qt)]
    elif job_id == 2:
        wc = [arb(16) * pi * (scs[q] ** 3) * wphis[q] for q in range(Qc)]
        wt = [sts[r] * sts[r] * wths[r] for r in range(Qt)]
    else:
        wc = [arb(4) * scs[q] * wphis[q] for q in range(Qc)]
        wt = list(wths)
    swt = [w.sqrt() for w in wt]

    has_nu_g = (row_i != 2)
    has_w_g = (row_i != 2)
    has_b_g = (row_i in (0, 1))

    # Build u_groups = (global_off, ng, ch_start, Rs_list) and channel count.
    u_groups = []
    ch = 0
    for g in hs["s3_0"]:
        Rs = [g["R0"]]
        if has_nu_g:
            Rs.append(g["R1"])
            if g["L"] >= 1:
                Rs.append(g["R2"])
        u_groups.append((offs[0] + g["off"], g["ng"], ch, Rs))
        ch += len(Rs)
    for g in hs["s3_1"]:
        Rs = [g["R0"]]
        if has_w_g:
            Rs.append(g["R1"])
            Rs.append(g["R2"])
        u_groups.append((offs[1] + g["off"], g["ng"], ch, Rs))
        ch += len(Rs)
    for g in hs["s4_0"]:
        Rs = [g["R0"]]
        if has_b_g:
            Rs.append(g["R1"])
            if g["L"] >= 1:
                Rs.append(g["R2"])
        u_groups.append((offs[2] + g["off"], g["ng"], ch, Rs))
        ch += len(Rs)
    for g in hs["s2_1"]:
        u_groups.append((offs[3] + g["off"], g["ng"], ch, [g["R0"]]))
        ch += 1
    ones = [[arb(1)] * Qc]
    ones_rs = [ones]
    for k in range(Kh):
        u_groups.append((offs[4] + k, 1, ch, ones_rs))
        ch += 1
    # kappa and eta columns
    u_groups.append((offs[5], 1, ch, ones_rs)); ch += 1
    u_groups.append((offs[5] + 1, 1, ch, ones_rs)); ch += 1
    Nc = ch

    # V^* angular matrix (for P_i, unweighted by 1/sqrt(lam_xi) so P_3 is orthonormal).
    v_kind = {0: "s3_0", 1: "s3_1", 2: "s4_0", 4: "s2_1"}.get(job_id)
    if v_kind is not None:
        vg_src = hs[v_kind]
        v_groups = [(g["off"], g["ng"], idx, g["R_raw"]) for idx, g in enumerate(vg_src)]
        v_flat = []
        for g in vg_src:
            Yg = g["Y"]
            v_flat.extend(Yg[r] * swt[r] for r in range(Qt))
        V_ang = arb_mat(len(vg_src), Qt, v_flat)
        n_v = sum(g["ng"] for g in vg_src)
    else:
        V_ang = None

    # For job_id == 2, also compute V_h^* U_2:
    # phi_hat_k * dV_4 = (y1 * phi_hat_k) * 16 pi sin^2(chi) dphi * sin(th) dth.
    # Since F_q already carries swt[r] = sin(th) * sqrt(wth), multiply yphi by sqrt(wth).
    if job_id == 2:
        swth = [w.sqrt() for w in wths]
        wc_h = [arb(16) * pi * scs[q] * scs[q] * wphis[q] for q in range(Qc)]
        vh_groups = [(k, 1, k, ones) for k in range(Kh)]
        Kh_list = []

    c00 = P_gl[f"c_{row_i}0_0"]
    c0r = P_gl[f"c_{row_i}0_r"] if has_nu_g else None
    c0t = P_gl[f"c_{row_i}0_t"] if has_nu_g else None
    c10 = P_gl[f"c_{row_i}1_0"]
    c1r = P_gl[f"c_{row_i}1_r"] if has_w_g else None
    c1t = P_gl[f"c_{row_i}1_t"] if has_w_g else None
    c20 = P_gl[f"c_{row_i}2_0"]
    c2r = P_gl[f"c_{row_i}2_r"] if has_b_g else None
    c2t = P_gl[f"c_{row_i}2_t"] if has_b_g else None
    c30 = P_gl[f"c_{row_i}3_0"]
    cE = P_gl[f"c_{row_i}E"]

    H_list = []
    K_list = [] if V_ang is not None else None
    for q in range(Qc):
        # Pre-multiply coefficient rows by swt[r].
        w00 = [a * s for a, s in zip(c00[q], swt)]
        if has_nu_g:
            w0r = [a * s for a, s in zip(c0r[q], swt)]
            w0t = [a * s for a, s in zip(c0t[q], swt)]
        w10 = [a * s for a, s in zip(c10[q], swt)]
        if has_w_g:
            ov2 = arb(1) + v2s[q]
            w1r = [a * s for a, s in zip(c1r[q], swt)]
            w1t = [a * s for a, s in zip(c1t[q], swt)]
            w1p = [w1r[r] * (ov2 * sts[r]) + w1t[r] * cts[r] for r in range(Qt)]
        w20 = [a * s for a, s in zip(c20[q], swt)]
        if has_b_g:
            w2r = [a * s for a, s in zip(c2r[q], swt)]
            w2t = [a * s for a, s in zip(c2t[q], swt)]
        w30 = [a * s for a, s in zip(c30[q], swt)]
        wE = [a * s for a, s in zip(cE[q], swt)]

        flat = []
        for g in hs["s3_0"]:
            Yg = g["Y"]
            flat.extend(a * y for a, y in zip(w00, Yg))
            if has_nu_g:
                flat.extend(a * y for a, y in zip(w0r, Yg))
                if g["L"] >= 1:
                    flat.extend(a * y for a, y in zip(w0t, g["dY"]))
        for g in hs["s3_1"]:
            Yg = g["Y"]
            flat.extend(a * y for a, y in zip(w10, Yg))
            if has_w_g:
                flat.extend(a * y for a, y in zip(w1r, Yg))
                flat.extend(a * dy - b * ys_ for a, dy, b, ys_ in zip(w1t, g["dY"], w1p, g["Yst"]))
        for g in hs["s4_0"]:
            Yg = g["Y"]
            flat.extend(a * y for a, y in zip(w20, Yg))
            if has_b_g:
                flat.extend(a * y for a, y in zip(w2r, Yg))
                if g["L"] >= 1:
                    flat.extend(a * y for a, y in zip(w2t, g["dY"]))
        for g in hs["s2_1"]:
            flat.extend(a * y for a, y in zip(w30, g["Y"]))
        pq = psi_q[q]
        for k in range(Kh):
            flat.extend(a * p for a, p in zip(w30, pq[k]))
        flat.extend(a * i2 for a in w30)
        flat.extend(wE)

        Fq = arb_mat(Nc, Qt, flat)
        FqT = Fq.transpose()
        wcq = wc[q]
        H_list.append((Fq * FqT) * wcq)
        if V_ang is not None:
            K_list.append((V_ang * FqT) * wcq)
        if job_id == 2:
            fq = yphi_q[q]
            hf = []
            for k in range(Kh):
                hf.extend(a * s for a, s in zip(fq[k], swth))
            Vh_ang = arb_mat(Kh, Qt, hf)
            Kh_list.append((Vh_ang * FqT) * wc_h[q])

    G = _contract_gram(u_groups, H_list, Qc, M_tot)
    P_pkt = pack_mat(_contract_vu(v_groups, u_groups, K_list, Qc, n_v, M_tot)) if V_ang is not None else None
    Vh_pkt = pack_mat(_contract_vu(vh_groups, u_groups, Kh_list, Qc, Kh, M_tot)) if job_id == 2 else None
    return (job_id, pack_mat(G), P_pkt, Vh_pkt)


# ---------------------------------------------------------------------------
# Matrix norm helpers, GL error, Sobolev constants, and main verification
# ---------------------------------------------------------------------------

def frob_ub(M):
    s = arb(0)
    for v in M.entries():
        av = aub(v)
        s += av * av
    return ub(s.sqrt())


def sym_op_norm_ub(H, sq_steps=3):
    """Rigorous upper bound on ||H||_2 for a mathematically symmetric matrix H."""
    s = frob_ub(H)
    if s == 0:
        return arb(0)
    X = H * (arb(1) / s)
    for _ in range(sq_steps):
        X = X * X
    r = frob_ub(X)
    for _ in range(sq_steps):
        r = ub(r.sqrt())
    return ub(s * r)


def op_norm_ub(M, sq_steps=3):
    return ub(sym_op_norm_ub(M.transpose() * M, sq_steps).sqrt())


def gl_err_1d(D, Q):
    """(pi/2)^{2Q+1} (Q!)^4 / ((2Q+1) ((2Q)!)^3) * D^{2Q} * sqrt(2D+1)."""
    ln = (arb(2 * Q + 1) * (arb.pi() / arb(2)).log()
          + arb(4) * arb(Q + 1).lgamma()
          - arb(2 * Q + 1).log()
          - arb(3) * arb(2 * Q + 1).lgamma()
          + arb(2 * Q) * arb(D).log()
          + arb(2 * D + 1).log() / arb(2))
    return ub(ln.exp())


def compute_sobolev(ys):
    pi = arb.pi()
    sq2 = arb(2).sqrt()
    C_inf = ub(arb(1) / (arb(2) * sq2))
    # C_4 = (6 / (16 pi)^{1/3})^{3/4} = 6^{3/4} / (2 pi^{1/4})
    C_4 = ub((arb(6) ** 3).sqrt().sqrt() / (arb(2) * pi.sqrt().sqrt()))
    # C_24 = (3 / (4 pi)^{1/3})^{3/4} = 3^{3/4} / (4 pi)^{1/4}
    C_24 = ub((arb(3) ** 3).sqrt().sqrt() / (arb(4) * pi).sqrt().sqrt())
    C_b_inf = max_ub(
        arb(1) / (sq2 * pi * ys),
        (arb(4) / ys).log().sqrt() / (arb(2) * sq2 * pi),
    )
    C_b_0 = ub((arb(2) / ys).log().sqrt() / (arb(2) * sq2 * pi))
    C_xi_inf = ub(arb(3).sqrt() / (pi * (arb(2) * ys).sqrt()))
    inv_half_ys = arb(2) / ys
    cA1 = ((arb(2) * pi).sqrt().sqrt()
           * (inv_half_ys ** 3).sqrt().sqrt()
           * arb(2).sqrt().sqrt() * C_24 / (arb(2) * pi.sqrt()))
    cA2 = ((arb(1) / (arb(2) * sq2 * pi))
           * (arb(2) * pi * pi / arb(3)).sqrt().sqrt()
           * inv_half_ys * inv_half_ys.sqrt())
    cB4 = arb(1) / (arb(2) * pi * pi * ys * ys)
    C_b_4 = ub(((cA1 + cA2) ** 4 + cB4).sqrt().sqrt())
    # ||G_{S^4}||_{L^{3/2}(S^4)} = (3 pi)^{-2/3}
    C_G4_32 = ub(arb(1) / ((arb(3) * pi) ** rat(2, 3)))
    return {
        "C_inf": C_inf, "C_4": C_4, "C_24": C_24,
        "C_b_inf": C_b_inf, "C_b_0": C_b_0, "C_xi_inf": C_xi_inf,
        "C_b_4": C_b_4, "C_G4_32": C_G4_32,
        "Vol3": arb(2) * pi * pi,
        "Vol4": arb(8) * pi * pi / arb(3),
    }


def _uq_worker(i):
    """Compute (u2[i], q2[i]) from shared Gram/projection matrices and C_R."""
    ctx.threads = 1
    ctx.prec = _SHARED["prec"]
    uq = _SHARED["uq"]
    CR = uq["CR"]; CRT = uq["CRT"]
    nCR = uq["nCR"]; id_max = uq["id_max"]; dM = uq["dM"]
    err_GL_G = uq["err_GL_G"]; err_GL_P = uq["err_GL_P"]
    Gu = uq["Gs_u"][i]
    Gq = uq["Gs_q"][i]
    Pi = uq["Ps"][i]

    Hu = CRT * (Gu * CR)
    hu_n = sym_op_norm_ub(Hu, 3) + nCR * nCR * err_GL_G
    # ||U_i D_2^{-1}||_2 <= id_max * sqrt(||G_i||_F + err_GL_G)
    nUi = ub(id_max * (frob_ub(Gu) + err_GL_G).sqrt())
    ui = ub(hu_n.sqrt() + nUi * dM)

    nPi = frob_ub(Pi)
    Dq = Gq - Pi.transpose() * Pi
    Hq = CRT * (Dq * CR)
    err_Dq = err_GL_G + arb(2) * nPi * err_GL_P + err_GL_P * err_GL_P
    hq_n = sym_op_norm_ub(Hq, 3) + nCR * nCR * err_Dq
    nUiq = ub(id_max * (frob_ub(Gq) + err_GL_G).sqrt())
    qi = hq_n.sqrt() + nUiq * dM
    if i == 2:
        qi += uq["ell_2"] * uq["nM"]
    return (pack_arb(ui), pack_arb(ub(qi)))


def _run_parallel(fn, tasks, threads):
    if threads <= 1 or len(tasks) <= 1:
        return [fn(t) for t in tasks]
    mp_ctx = multiprocessing.get_context("fork")
    ex = concurrent.futures.ProcessPoolExecutor(max_workers=threads, mp_context=mp_ctx)
    try:
        futs = [ex.submit(fn, t) for t in tasks]
        results = [f.result() for f in futs]
    except BaseException:
        ex.shutdown(wait=True, cancel_futures=True)
        raise
    ex.shutdown(wait=True)
    return results


def _eval_bar_u_at_u_th(model, u, th):
    """Evaluate (nu, B, om) of bar_u at an exact (u, th) point with u in (0, 1)."""
    req_gt(u, arb(0), "witness u <= 0")
    req_lt(u, arb(1), "witness u >= 1")
    # u = cos^2(t/2) => tan(t/2) = sqrt((1 - u) / u), t in (0, pi).
    t_w = arb(2) * ((arb(1) - u) / u).sqrt().atan()
    us, _, _, ro = eval_rad_modes_grid(model, [t_w], need_lap=False)
    ao = eval_ang_modes_grid(model, [th], need_bex=False)
    ev = eval_bar_u_grid(ro, ao, need_lap=False)
    uw = us[0]
    return (uw * ev["nu"][0][0, 0],
            arb(1) + uw * uw * ev["b"][0][0, 0],
            (uw ** 3) * ev["om"][0][0, 0])


def verify(cert_path, prec=192, threads=1):
    t_start = time.monotonic_ns()
    ctx.threads = 1
    ctx.prec = prec
    pi = arb.pi()
    sq2 = arb(2).sqrt()

    # [1] Schema & model
    cert = load_certificate(cert_path)
    model = build_model(cert)
    ys = cert["y_star"]
    r0 = cert["r0"]
    sE = cert["sE"]
    sig = cert["sig"]
    Kh, Mg = cert["Kh"], cert["Mg"]
    Mc, Mt, My = cert["Mc"], cert["Mt"], cert["My"]
    Qc, Qt = cert["Qc"], cert["Qt"]
    N_nu, N_w, N_b, N_xi = cert["N_nu"], cert["N_w"], cert["N_b"], cert["N_xi"]
    E0_bar, K_bar = model["E0_bar"], model["K_bar"]
    req_gt(E0_bar - sE * r0, arb(0), "E0_bar - sE*r0 <= 0")
    req_lt(E0_bar + sE * r0, arb(1), "E0_bar + sE*r0 >= 1")
    print(f"[1] cert sha256={cert['sha256']} prec={prec} threads={threads} "
          f"Ku={cert['Ku']} Nl={cert['Nl']} N=({N_nu},{N_w},{N_b},{N_xi}) "
          f"Kh={Kh} Mg={Mg} Mc={Mc} Mt={Mt} My={My} Q=({Qc},{Qt}) "
          f"y*={cert['y_star_pair'][0]}/{cert['y_star_pair'][1]} "
          f"r0={cert['r0_pair'][0]}/{cert['r0_pair'][1]}", flush=True)

    # [2] GL nodes, Chebyshev-Gauss Lebesgue constants, Sobolev constants, 1D fits
    phis, wphis = certify_gl(Qc, cert["gl_c"], cert["sg"])
    ths, wths = certify_gl(Qt, cert["gl_t"], cert["sg"])
    cg7 = certify_cheb_gauss(P_RES, 512)
    cg5 = certify_cheb_gauss(P_LIN, 512)
    sob = compute_sobolev(ys)
    g_err, err_Q_K, sup_Q_01 = certify_1d_fits(model, cg7)
    max_eQ = arb(0)
    max_sQ = arb(0)
    for ek, sk in zip(err_Q_K, sup_Q_01):
        max_eQ = max_ub(max_eQ, ek)
        max_sQ = max_ub(max_sQ, sk)
    print(f"[2] GL({Qc},{Qt}) OK  Lam7<={fmt_fix(cg7[2], 6, True)} "
          f"Lam6<={fmt_fix(cg5[2], 6, True)}  g_err<={fmt_sci_ub(g_err)} "
          f"err_Q_K<={fmt_sci_ub(max_eQ)} sup_Q_01<={fmt_fix(max_sQ, 6, True)} "
          f"C_b_inf<={fmt_fix(sob['C_b_inf'], 5, True)} "
          f"C_b_4<={fmt_fix(sob['C_b_4'], 5, True)} "
          f"C_xi_inf<={fmt_fix(sob['C_xi_inf'], 5, True)}", flush=True)

    # [3a] & [4] Residual Y_0, r_b norms, J_bar, and |c - P_c| on [0, pi] x [0, pi/2]
    pi2 = pi / arb(2)
    th_bounds = [(pi2 * rat(j, NTH_COARSE), pi2 * rat(j + 1, NTH_COARSE))
                 for j in range(NTH_COARSE)]
    nth_sub = NTH_COARSE * N_JET_TH
    th_ivs = [iv(pi2 * rat(j, nth_sub), pi2 * rat(j + 1, nth_sub))
              for j in range(nth_sub)]
    ang_thj = [eval_ang_modes_thjet(model, tiv, P_RES + 1, extra=2) for tiv in th_ivs]
    _SHARED.clear()
    _SHARED.update({
        "prec": prec, "model": model, "cg7": cg7, "cg5": cg5,
        "ang_c": _stack_ang_col0(ang_thj, cert["Nl"], need_bex=True),
        "ang_thj": ang_thj,
        "th_ivs": th_ivs, "th_bounds": th_bounds,
        "pt_th_0": {pt: _trig_th_mat_T(th_ivs, pt, Mt) for pt in ("ce", "se", "so", "co")},
        "pt_th_d5": {pt: [_trig_th_deriv_col(tiv, pt, Mt, P_LIN) for tiv in th_ivs]
                     for pt in ("ce", "se", "so", "co")},
        "beta_1": build_beta_moments(1),
    })
    # Fixed 4-chunk partition (independent of --threads) for bit-identical reduction.
    n_chunks = 4
    chunks = [list(range(c, NT_COARSE, n_chunks)) for c in range(n_chunks)]
    parts = _run_parallel(_res_and_lin_worker, chunks, threads)
    _SHARED.clear()

    r_l2_sq = [arb(0)] * 4
    r_max = [arb(0)] * 4
    rb_l3_cu = arb(0)
    J_bar = arb(0)
    dc_arr = [arb(0)] * 36
    dc2_out_arr = [arb(0)] * 36
    n_fine_res = 0; n_fine_lin = 0; n_mat_pts = 0
    for pl2, pmx, pl3, pJ, pdc, pdc2, nfr, nfl, nmp in parts:
        for k in range(4):
            r_l2_sq[k] = ub(r_l2_sq[k] + unpack_arb(pl2[k]))
            r_max[k] = max_ub(r_max[k], unpack_arb(pmx[k]))
        rb_l3_cu = ub(rb_l3_cu + unpack_arb(pl3))
        J_bar = J_bar + unpack_arb(pJ)
        for k in range(36):
            dc_arr[k] = max_ub(dc_arr[k], unpack_arb(pdc[k]))
            dc2_out_arr[k] = max_ub(dc2_out_arr[k], unpack_arb(pdc2[k]))
        n_fine_res += nfr; n_fine_lin += nfl; n_mat_pts += nmp

    r_l2 = [ub(x.sqrt()) for x in r_l2_sq]
    eps_b = r_max[2]
    rb_2 = r_l2[2]
    rb_3_dir = ub(rb_l3_cu ** rat(1, 3))
    rb_3_int = ub((rb_2 ** rat(2, 3)) * (eps_b ** rat(1, 3)))
    rb_3 = ub(rb_3_dir.min(rb_3_int))
    tb_res_inf = ub((eps_b / arb(2)).min(sob["C_G4_32"] * rb_3))
    gb_res_inf = ub(rat(3, 8) * pi * eps_b)
    dc = {nm: dc_arr[k] for k, nm in enumerate(COEFF_NAMES)}
    dc2_out = {nm: dc2_out_arr[k] for k, nm in enumerate(COEFF_NAMES)}
    print(f"[3a] res boxes={n_fine_res} mat_pts={n_mat_pts} "
          f"r_nu_L2<={fmt_sci_ub(r_l2[0])} r_w_L2<={fmt_sci_ub(r_l2[1])} "
          f"r_xi_L2<={fmt_sci_ub(r_l2[3])} r_b_L2<={fmt_sci_ub(rb_2)} "
          f"r_b_L3<={fmt_sci_ub(rb_3)} eps_b<={fmt_sci_ub(eps_b)} "
          f"tb_res_inf<={fmt_sci_ub(tb_res_inf)}", flush=True)

    # [3b] Fine-box bounds on inflated ball (acyclic: uses tb_res_inf, gb_res_inf)
    bx = certify_box_bounds(model, sob, tb_res_inf, gb_res_inf)
    B_min = bx["B_min"]
    rD_star = bx["rD_star"]

    # Full-operator L2 constants (n >= 0 or n >= 1)
    vnu0 = rat(4, 3)
    gnu0 = ub(arb(4) * arb(3).sqrt() / arb(15))
    vw0 = rat(4, 15)
    gw0 = gnu0
    vb40 = rat(1, 2)
    gb40 = rat(1, 3)
    vb30 = ub((rat(1, 2) * vb40 * gb40 + vb40 * vb40).sqrt())
    gb30 = ub((rat(1, 2) * gb40 + gb40 * gb40).sqrt())
    vxi30 = ub(arb(1) / arb(2).sqrt().sqrt())
    vxi40 = ub(sq2 * vxi30)
    V3_14 = ub(sob["Vol3"].sqrt().sqrt())

    # Y_0 = ||F_H(0)||_S (including b_res shift)
    sB_res_2 = ub(sq2 * (gb30 + vb30) * rb_2)
    sB_res_4 = ub(V3_14 * sq2 * (gb_res_inf + tb_res_inf))
    dB_res = ub(arb(2) * tb_res_inf)
    sB4_0 = ub(bx["sB4"] + sB_res_4)
    shift = [arb(0)] * 4
    for i in range(4):
        shift[i] = bx["dStb_l2"][i] * tb_res_inf + bx["dSxi_l2"][i] * (dB_res / B_min)
    shift[0] += ((bx["p_inf"] / B_min) * sB_res_2
                 + (dB_res / (B_min * B_min)) * sB4_0 * bx["p4"]
                 + (dB_res / B_min) * bx["W0_q2"])
    shift[1] += arb(3) * sq2 * ((bx["q_inf"] / B_min) * sB_res_2
                                + (dB_res / (B_min * B_min)) * sB4_0 * bx["q4"])
    shift[3] += (arb(3) * tb_res_inf / B_min) * bx["W3_q2"]
    f0_comp = [
        ub(r_l2[0] + shift[0]),
        ub(r_l2[1] + shift[1]),
        ub(shift[2]),
        ub(r_l2[3] + shift[3]),
    ]
    Y_0 = ub(sum(((sig[i] * f0_comp[i]) ** 2 for i in range(4)), arb(0)).sqrt())

    # Z_2 (unified matter + D^2 Xi + geometric A1/A2/A3 on inflated ball)
    nu_i = ub(sq2 * sob["C_inf"] / sig[0])
    B_i = ub(arb(2) * sob["C_b_inf"] / sig[2])
    dp4 = ub((sq2 * sob["C_4"] + sob["C_inf"] * V3_14 / sq2) / sig[0])
    dq4 = ub(arb(5).sqrt() * sob["C_4"] / sig[1])
    ds4 = ub(sq2 * (sob["C_b_4"] + sob["C_b_inf"] * V3_14) / sig[2])
    p4_b = ub(bx["p4"] + dp4 * r0)
    q4_b = ub(bx["q4"] + dq4 * r0)
    sB4_b = ub(bx["sB4"] + ds4 * r0 + sB_res_4)
    dq_r = ub(dq4 * r0)
    W0 = bx["W0_inf"]; W3 = bx["W3_inf"]
    W0_q4_b = ub(bx["W0_q4"] + W0 * dq_r)
    W0_q2_b = ub(bx["W0_q2"] + arb(2) * bx["W0_q4"] * dq_r + W0 * dq_r * dq_r)
    W3_q4_b = ub(bx["W3_q4"] + W3 * dq_r)
    W3_q2_b = ub(bx["W3_q2"] + arb(2) * bx["W3_q4"] * dq_r + W3 * dq_r * dq_r)

    def _add_A1(M, coeff, X, Y, dX, dY, iX, iY):
        t1 = coeff * dX * dY / B_min
        M[iX, iY] += t1; M[iY, iX] += t1
        t2 = coeff * B_i * dX * Y / (B_min * B_min)
        M[2, iX] += t2; M[iX, 2] += t2
        t3 = coeff * B_i * dY * X / (B_min * B_min)
        M[2, iY] += t3; M[iY, 2] += t3
        M[2, 2] += coeff * arb(2) * B_i * B_i * X * Y / (B_min ** 3)

    def _add_A2(M, coeff, W, Wq4, Wq2):
        M[1, 1] += coeff * arb(2) * W * dq4 * dq4
        a0 = arb(4) * nu_i
        a2 = arb(2) * B_i / B_min
        t01 = coeff * arb(2) * a0 * Wq4 * dq4
        t21 = coeff * arb(2) * a2 * Wq4 * dq4
        M[0, 1] += t01; M[1, 0] += t01
        M[2, 1] += t21; M[1, 2] += t21
        M[0, 0] += coeff * arb(16) * nu_i * nu_i * Wq2
        t02 = coeff * arb(8) * nu_i * B_i / B_min * Wq2
        M[0, 2] += t02; M[2, 0] += t02
        M[2, 2] += coeff * arb(2) * (B_i / B_min) ** 2 * Wq2

    Mz = arb_mat(6, 6)
    Mz[0, 0] = sob["C_inf"] / sig[0]
    Mz[1, 1] = sob["C_inf"] / sig[1]
    Mz[2, 2] = sob["C_b_inf"] / sig[2]
    Mz[3, 3] = sob["C_xi_inf"] / sig[3]
    Mz[3, 2] = arb(2) * sob["C_b_0"] / (B_min * sig[2])
    Mz[4, 4] = arb(1)
    Mz[5, 5] = arb(1)
    MzT = Mz.transpose()
    z2_sq = arb(0)
    for i in range(4):
        Hi = arb_mat(bx["H_l2"][i])
        Mi = MzT * Hi * Mz
        Mi[2, 2] += bx["dSxi_l2"][i] * (arb(2) * sob["C_b_0"] / (B_min * sig[2])) ** 2
        if i == 0:
            _add_A1(Mi, arb(1), sB4_b, p4_b, ds4, dp4, 2, 0)
            _add_A2(Mi, rat(1, 2), W0, W0_q4_b, W0_q2_b)
        elif i == 1:
            _add_A1(Mi, arb(3) * sq2, sB4_b, q4_b, ds4, dq4, 2, 1)
            t = arb(4) * dp4 * dq4
            Mi[0, 1] += t; Mi[1, 0] += t
        elif i == 3:
            _add_A2(Mi, rat(3, 4), W3, W3_q4_b, W3_q2_b)
            Mi[0, 0] += arb(2) * dp4 * dp4
        ni = sig[i] * sym_op_norm_ub(Mi, 4)
        z2_sq += ni * ni
    Z_2 = ub(z2_sq.sqrt())
    rho_b = max_ub(
        max_ub(tb_res_inf / (sob["C_b_inf"] / sig[2]),
               tb_res_inf / (sob["C_b_0"] / sig[2])),
        sB_res_4 / ds4,
    )

    print(f"[3b] B in [{fmt_fix(B_min, 6, False)}, {fmt_fix(bx['B_max'], 6, True)}] "
          f"nu in [{fmt_fix(bx['nu_min'], 6, False)}, {fmt_fix(bx['nu_max'], 6, True)}] "
          f"om_min_D*>={fmt_fix(bx['om_min_K'], 6, False)} "
          f"|b_v|_out<={fmt_fix(bx['bv_max_out'], 6, True)} "
          f"E_gap_out>={fmt_fix(bx['E_gap_out'], 6, False)} "
          f"Y_0<={fmt_sci_ub(Y_0)} Z_2<={fmt_fix(Z_2, 3, True)} "
          f"rho_b<={fmt_sci_ub(rho_b)}", flush=True)

    # [4] eps_poly, xih_tail, V_h^* norms, and S^4 \ D_* leakage ell_2
    xih_tail = [ub(bx["xih_k_l2"][i] + g_err * sob["C_b_0"] * bx["c_xi_l2"][i])
                for i in range(4)]
    # Orthogonal phi_k and phi_hat_k norms on D_* and S^4 \ D_*
    one_m_ys = arb(1) - ys
    dphi_max = arb(0)
    phi_hat_max = arb(0)
    phi_hat_out_max = arb(0)
    for k in range(Kh):
        if k == 0:
            nph = one_m_ys.sqrt() / (arb(2) * sq2 * pi)
            dph = one_m_ys.sqrt() * err_Q_K[0] / (arb(2) * sq2 * pi)
            npo = ys.sqrt() * sup_Q_01[0] / (arb(2) * sq2 * pi)
        else:
            nph = (rD_star ** (k + 1)) / (pi * arb(2 * (k + 1)).sqrt())
            dph = one_m_ys.sqrt() * err_Q_K[k] / (arb(2) * pi)
            npo = ys.sqrt() * sup_Q_01[k] / (arb(2) * pi)
        dphi_max = max_ub(dphi_max, dph)
        phi_hat_max = max_ub(phi_hat_max, nph + dph)
        phi_hat_out_max = max_ub(phi_hat_out_max, npo)

    a_g_l1 = model["a_g_l1"]
    sq_Kh = arb(Kh).sqrt()
    psi_inf = a_g_l1
    dpsi_inf = ub(a_g_l1 * max_eQ)
    psi_hat_inf = ub(a_g_l1 * max_sQ)
    sq_vols = (sob["Vol3"].sqrt(), sob["Vol3"].sqrt(), sob["Vol4"].sqrt(), sob["Vol3"].sqrt())
    sig6 = (sig[0], sig[1], sig[2], sig[3], arb(1), arb(1))

    def _hyp(a, b):
        return (a * a + b * b).sqrt()

    Dp = arb_mat(4, 6)
    for i in range(4):
        if i == 2:
            d0 = sq2 * vnu0 * dc["c_20_0"]
            d1 = sq2 * vw0 * dc["c_21_0"]
            d2 = vb40 * dc["c_22_0"]
            d3 = vxi40 * dc["c_23_0"]
        else:
            d0 = vnu0 * dc[f"c_{i}0_0"] + gnu0 * _hyp(dc[f"c_{i}0_r"], dc[f"c_{i}0_t"])
            d1 = vw0 * dc[f"c_{i}1_0"] + arb(5).sqrt() * gw0 * _hyp(dc[f"c_{i}1_r"], dc[f"c_{i}1_t"])
            d2 = vb30 * dc[f"c_{i}2_0"]
            if i in (0, 1):
                d2 += gb30 * _hyp(dc[f"c_{i}2_r"], dc[f"c_{i}2_t"])
            d3 = vxi30 * dc[f"c_{i}3_0"]
        d2 += xih_tail[i]
        d2 += (bx["c_xi_l2"][i] * sq_Kh * (psi_inf * dphi_max + dpsi_inf * phi_hat_max)
               + dc[f"c_{i}3_0"] * sq_vols[i] * sq_Kh * psi_hat_inf * phi_hat_max)
        d4 = rat(1, 2) * dc[f"c_{i}3_0"] * sq_vols[i]
        d5 = dc[f"c_{i}E"] * sq_vols[i]
        for j, dv in enumerate((d0, d1, d2, d3, d4, d5)):
            Dp[i, j] = ub(sig[i] * dv / sig6[j])
    eps_poly = op_norm_ub(Dp, 4)

    # S^4 \ D_* leakage: ||1_{S^4 \ D_*} U_2^{poly} D_2^{-1}||
    sq_v4_out = (arb(8) * pi * pi * (ys ** 3) / arb(3)).sqrt()
    sq_2ys = (arb(2) * ys).sqrt()
    leak_terms = (
        sq_2ys * vnu0 * dc2_out["c_20_0"] / sig[0],
        sq_2ys * vw0 * dc2_out["c_21_0"] / sig[1],
        vb40 * dc2_out["c_22_0"] / sig[2],
        (arb(2) * pi).sqrt() * ys * dc2_out["c_23_0"] / sig[3],
        dc2_out["c_23_0"] * sq_v4_out * sq_Kh * psi_hat_inf / sig[4],
        rat(1, 2) * dc2_out["c_23_0"] * sq_v4_out,
        dc2_out["c_2E"] * sq_v4_out,
    )
    ell_2 = ub(sum((t * t for t in leak_terms), arb(0)).sqrt())
    max_dc = arb(0)
    for v in dc_arr:
        max_dc = max_ub(max_dc, v)
    max_xih = arb(0)
    for v in xih_tail:
        max_xih = max_ub(max_xih, v)
    print(f"[4] lin boxes={n_fine_lin} max_dc<={fmt_sci_ub(max_dc)} "
          f"xih_tail<={fmt_sci_ub(max_xih)} eps_poly<={fmt_sci_ub(eps_poly)} "
          f"ell_2<={fmt_sci_ub(ell_2)} ||Vh*||<={fmt_fix(phi_hat_max, 6, True)}", flush=True)

    # [5] Tail operator E, GL assembly, bordered Woodbury + Sylvester
    es = certify_e_sup_from_poly(model, dc)
    lnu = arb((N_nu + 2) ** 2) - rat(1, 4)
    vnu_t = arb(1) / lnu; gnu_t = arb((N_nu + 1) * (N_nu + 3)).sqrt() / lnu
    lw = arb((N_w + 2) ** 2) - rat(1, 4)
    vw_t = arb(1) / lw; gw_t = arb((N_w + 1) * (N_w + 3)).sqrt() / lw
    lb_ = arb((N_b + 2) * (N_b + 3))
    vb4_t = arb(1) / lb_; gb4_t = arb((N_b + 1) * (N_b + 4)).sqrt() / lb_
    vb3_t = (rat(1, 2) * vb4_t * gb4_t + vb4_t * vb4_t).sqrt()
    gb3_t = (rat(1, 2) * gb4_t + gb4_t * gb4_t).sqrt()
    lxi = arb((N_xi + 1) * (N_xi + 2))
    vxi3_t = sq2 / (lxi ** 3).sqrt().sqrt()
    vxi4_t = sq2 * vxi3_t
    E_raw = [
        [vnu_t * es["00_0"] + gnu_t * es["00_g"],
         vw_t * es["01_0"] + gw_t * es["01_g"],
         vb3_t * es["02_0"] + gb3_t * es["02_g"],
         vxi3_t * es["03_0"]],
        [vnu_t * es["10_0"] + gnu_t * es["10_g"],
         vw_t * es["11_0"] + gw_t * es["11_g"],
         vb3_t * es["12_0"] + gb3_t * es["12_g"],
         vxi3_t * es["13_0"]],
        [vnu_t * es["20_0"],
         vw_t * es["21_0"],
         vb4_t * es["22_0"],
         vxi4_t * es["23_0"]],
        [vnu_t * es["30_0"] + gnu_t * es["30_g"],
         vw_t * es["31_0"] + gw_t * es["31_g"],
         vb3_t * es["32_0"],
         vxi3_t * es["33_0"]],
    ]
    E_raw = [[ub(E_raw[i][j]) for j in range(4)] for i in range(4)]
    E_xi_s2 = [ub(E_raw[i][3] * ((arb(2) * pi).sqrt() / lxi) / vxi3_t) for i in range(4)]
    Es = arb_mat([[ub(sig[i] * E_raw[i][j] / sig[j]) for j in range(4)] for i in range(4)])
    nEs = op_norm_ub(Es, 4)
    req_lt(nEs, arb(1), f"||E_s||_2 >= 1 ({fmt_fix(nEs, 6, True)})")
    I4 = arb_mat([[arb(1 if i == j else 0) for j in range(4)] for i in range(4)])
    RE_inv = (I4 - Es).inv()
    RE = arb_mat([[ub(RE_inv[i, j]) for j in range(4)] for i in range(4)])
    for i in range(4):
        for j in range(4):
            req_ge(RE_inv[i, j], arb(0), "R_E entry not proved nonnegative")

    # Build hyperspherical basis and P_c on (Qc, Qt) GL grid.
    g_nu, n_nu, _ = build_hs_groups("s3_0", N_nu, phis, ths)
    g_w, n_w, _ = build_hs_groups("s3_1", N_w, phis, ths)
    g_b, n_b, _ = build_hs_groups("s4_0", N_b, phis, ths)
    g_xi, n_xi, lams_xi = build_hs_groups("s2_1", N_xi, phis, ths)
    ns = (n_nu, n_w, n_b, n_xi, Kh)
    offs = [0]
    for nv in ns:
        offs.append(offs[-1] + nv)
    m_dim = offs[5]
    M_tot = m_dim + 2

    pp_gl = {pc: _trig_phi_mat(phis, pc, Mc) for pc in ("c", "s")}
    pt_gl = {pt: _trig_th_mat_T(ths, pt, Mt) for pt in ("ce", "se", "so", "co")}
    P_gl = {nm: ((pp_gl[pc] * model["lp_mat"][nm]) * pt_gl[pt]).tolist()
            for nm, pc, pt in COEFF_SPECS}
    psi_q, yphi_q = _build_psi_phi_gl(model, phis, ths)

    _SHARED.clear()
    _SHARED["prec"] = prec
    _SHARED["gl"] = {
        "phis": phis, "wphis": wphis, "ths": ths, "wths": wths,
        "sts": [th.sin() for th in ths], "cts": [th.cos() for th in ths],
        "scs": [(arb(2) * ph).sin() for ph in phis],
        "v2s": [ph.sin() ** 2 for ph in phis],
        "hs": {"s3_0": g_nu, "s3_1": g_w, "s4_0": g_b, "s2_1": g_xi},
        "offs": offs, "M_tot": M_tot, "Kh": Kh,
        "P_gl": P_gl, "psi_q": psi_q, "yphi_q": yphi_q,
    }
    job_res = _run_parallel(_gram_job_worker, [0, 1, 3, 4, 2], threads)
    _SHARED.clear()
    by_id = {r[0]: r for r in job_res}
    G0 = unpack_mat(by_id[0][1]); P0 = unpack_mat(by_id[0][2])
    G1 = unpack_mat(by_id[1][1]); P1 = unpack_mat(by_id[1][2])
    G2 = unpack_mat(by_id[2][1]); P2 = unpack_mat(by_id[2][2]); VhU = unpack_mat(by_id[2][3])
    G3_s3 = unpack_mat(by_id[3][1])
    G3_s2 = unpack_mat(by_id[4][1]); P3 = unpack_mat(by_id[4][2])

    # Certified 2D GL quadrature error bounds (single grid covering all blocks).
    Nmax = max(N_nu, N_w, N_b, N_xi)
    deg_h_t = (Kh + Mg - 1) + My
    deg_h_c = 2 * deg_h_t
    Dc = 2 * (max(2 * Nmax, deg_h_c) + Mc) + 6
    Dt = 2 * (max(Nmax, deg_h_t) + 2 * Mt) + 2
    egl_2d = ub((pi / arb(2)) * (gl_err_1d(Dc, Qc) + gl_err_1d(Dt, Qt)))
    max_lp_l1 = arb(0)
    for v in model["lp_l1"].values():
        max_lp_l1 = max_ub(max_lp_l1, v)
    max_q_l1 = arb(0)
    for v in model["inv_1py_l1"]:
        max_q_l1 = max_ub(max_q_l1, v)
    # Addition-theorem L^inf([0, 2pi]^2) bounds on basis functions and gradients.
    e3_inf = ub(arb(Nmax + 1) / sob["Vol3"].sqrt())
    ge3_inf = ub(e3_inf * arb(Nmax * (Nmax + 2)).sqrt())
    D4 = arb((N_b + 1) * (N_b + 2) * (2 * N_b + 3) // 6)
    e4_inf = ub((D4 / sob["Vol4"]).sqrt())
    ge4_inf = ub(e4_inf * arb(N_b * (N_b + 3)).sqrt())
    e2_inf = ub((arb(2 * N_xi + 1) / (arb(2) * pi)).sqrt())
    # Note: min(lam_nu)=3/4, min(lam_w)=15/4, min(lam_b)=2, min(sqrt(lam_xi))=sqrt(2).
    u_inf = max_lp_l1 * max_ub(
        max_ub(rat(4, 3) * (e3_inf + arb(2) * ge3_inf),
               rat(4, 15) * (e3_inf + (arb(5).sqrt() + sq2) * ge3_inf)),
        max_ub(max_ub(rat(1, 2) * (e4_inf + arb(2) * ge4_inf), e2_inf / sq2),
               max_ub(a_g_l1 * max_q_l1, arb(1))),
    )
    v_inf = max_ub(max_ub(e3_inf, e4_inf), max_ub(e2_inf, max_q_l1 / (arb(4) * pi * pi)))
    w_max = arb(16) * pi  # >= 8 pi, 16 pi, 4
    err_GL_G = ub(arb(M_tot) * w_max * u_inf * u_inf * egl_2d)
    err_GL_P = ub(arb(M_tot) * w_max * v_inf * u_inf * egl_2d)
    req_lt(err_GL_G, rat(1, 10 ** 18), "GL error on G too large")
    req_lt(err_GL_P, rat(1, 10 ** 18), "GL error on P too large")

    # Assemble scaled bordered matrix A_poly (M_tot x M_tot).
    dvec = []
    for bi in range(5):
        dvec.extend([sig[bi]] * ns[bi])
    dvec2 = dvec + [arb(1), arb(1)]
    inv_d2 = [arb(1) / d for d in dvec2]
    inv_sq_lxi = [arb(1) / lm.sqrt() for lm in lams_xi]

    A_poly = arb_mat(M_tot, M_tot)
    for i in range(m_dim):
        A_poly[i, i] = arb(1)
    row_blocks = (
        (0, P0, None),
        (1, P1, None),
        (2, P2, None),
        (3, P3, inv_sq_lxi),
        (4, VhU, None),
    )
    for bi, Pm, rscale in row_blocks:
        r0_ = offs[bi]
        nr = ns[bi]
        sb = sig[bi]
        for i in range(nr):
            ri = r0_ + i
            fac = sb if rscale is None else (sb * rscale[i])
            for j in range(M_tot):
                A_poly[ri, j] -= fac * Pm[i, j] * inv_d2[j]
    # KE_e01 pinning: <h_nu, e_{0,0}> = 0, <h_nu, e_{1,0}> = 0.
    A_poly[m_dim, 0] = arb(1)
    A_poly[m_dim + 1, 1] = arb(1)

    # Certified inverse of A = A_poly + (S^4 \ D_* leakage) + (GL error).
    R = A_poly.inv().mid()
    for v in R.entries():
        fin(v, "R entry non-finite")
    RA = R * A_poly
    for i in range(M_tot):
        RA[i, i] -= arb(1)
    eta_num = frob_ub(RA)
    nR = op_norm_ub(R, 3)
    d_max = arb(0); id_max = arb(0)
    for d, id_ in zip(dvec2, inv_d2):
        d_max = max_ub(d_max, d)
        id_max = max_ub(id_max, id_)
    err_GL_A = ub(d_max * id_max * err_GL_P)
    err_leak_A = ub((arb(1) + (sig[4] / sig[2] * phi_hat_out_max) ** 2).sqrt() * sig[2] * ell_2)
    eta_A = ub(eta_num + nR * (err_leak_A + err_GL_A))
    req_lt(eta_A, arb(1), f"eta_A >= 1 ({fmt_sci_ub(eta_A)})")
    dM = ub((eta_A / (arb(1) - eta_A)) * nR)
    nM = ub(nR + dM)

    # Build C_R = D_2^{-1} R_{:, :m_dim} (M_tot x m_dim).
    CR = arb_mat(M_tot, m_dim)
    for i in range(M_tot):
        idi = inv_d2[i]
        for j in range(m_dim):
            CR[i, j] = idi * R[i, j]
    CRT = CR.transpose()
    nCR = ub(id_max * nR)

    # Compute u_2[i] and q_2[i] for i = 0..3 (independent of --threads).
    _SHARED.clear()
    _SHARED["prec"] = prec
    _SHARED["uq"] = {
        "CR": CR, "CRT": CRT, "nCR": nCR, "id_max": id_max, "dM": dM,
        "err_GL_G": err_GL_G, "err_GL_P": err_GL_P,
        "ell_2": ell_2, "nM": nM,
        "Gs_u": (G0, G1, G2, G3_s3),
        "Gs_q": (G0, G1, G2, G3_s2),
        "Ps": (P0, P1, P2, P3),
    }
    uq_res = _run_parallel(_uq_worker, [0, 1, 2, 3], threads)
    _SHARED.clear()
    u2 = [ub(unpack_arb(pu)) for pu, _ in uq_res]
    q2 = [ub(unpack_arb(pq)) for _, pq in uq_res]

    # Sylvester theta and sharpened K_inv (using R_E U M = U M + R_E E U M).
    Vns = arb_mat(5, 4)
    Vns[0, 0] = arb(1)
    Vns[1, 1] = arb(1)
    Vns[2, 2] = arb(1)
    Vns[3, 3] = ub(arb(1) / (pi.sqrt() * arb(2).sqrt().sqrt()))
    Vns[4, 2] = ub(sig[4] * phi_hat_max / sig[2])
    VR = Vns * RE

    eu = [ub(sum((E_raw[i][j] * q2[j] for j in range(3)), arb(0)) + E_xi_s2[i] * q2[3])
          for i in range(4)]
    seu = arb_mat(4, 1, [ub(sig[i] * eu[i]) for i in range(4)])
    RE_seu = RE * seu
    theta = frob_ub(Vns * RE_seu)
    req_lt(theta, arb(1), f"Sylvester theta >= 1 ({fmt_fix(theta, 6, True)})")

    nRE = op_norm_ub(RE, 4)
    nVR = op_norm_ub(VR, 4)
    R_lam = arb_mat(2, m_dim, [R[m_dim + r, j] for r in range(2) for j in range(m_dim)])
    nM_lam = ub(op_norm_ub(R_lam.transpose(), 3) + dM)
    um_sq = sum(((sig[i] * u2[i] + RE_seu[i, 0]) ** 2 for i in range(4)), arb(0))
    nUM = ub((um_sq + nM_lam * nM_lam).sqrt())
    K_inv = ub(nRE + nUM * nVR / (arb(1) - theta))

    print(f"[5] m={m_dim} ||E_s||<={fmt_fix(nEs, 6, True)} "
          f"||R||<={fmt_fix(nR, 4, True)} eta_A<={fmt_sci_ub(eta_A)} "
          f"err_GL_G<={fmt_sci_ub(err_GL_G)} err_GL_P<={fmt_sci_ub(err_GL_P)} "
          f"u2=({','.join(fmt_fix(x, 4, True) for x in u2)}) "
          f"q2=({','.join(fmt_fix(x, 5, True) for x in q2)}) "
          f"theta<={fmt_fix(theta, 6, True)} K_inv<={fmt_fix(K_inv, 4, True)}", flush=True)

    # [6] Banach contraction and Theorem 1 physical claims
    kappa = ub(K_inv * (eps_poly + Z_2 * (r0 + rho_b)))
    req_lt(kappa, arb(1), f"Banach kappa >= 1 ({fmt_fix(kappa, 6, True)})")
    rhs_ball = ub(K_inv * Y_0 + kappa * r0)
    req_lt(rhs_ball, r0, f"Banach ball map failed: {fmt_sci_ub(rhs_ball)} >= {fmt_sci_ub(r0)}")
    r_star = ub(K_inv * Y_0 / (arb(1) - kappa))
    req_lt(r_star, r0, "r_star >= r0")

    # Ergoregion witness at (rho_w, z = 0)
    rho_w = cert["witness_rho"]
    u_w = arb(1) / (arb(1) + rho_w * rho_w).sqrt()
    nu_wb, B_wb, om_wb = _eval_bar_u_at_u_th(model, u_w, pi / arb(2))
    dnu_w = sq2 * u_w * sob["C_inf"] * r0 / sig[0]
    dB_w = arb(2) * u_w * u_w * (tb_res_inf + sob["C_b_inf"] * r0 / sig[2])
    dw_w = sq2 * u_w * sob["C_inf"] * r0 / sig[1]
    nu_w = iv(nu_wb - dnu_w, nu_wb + dnu_w)
    B_w = iv(B_wb - dB_w, B_wb + dB_w)
    w_w = iv(rho_w * om_wb - dw_w, rho_w * om_wb + dw_w)
    wb_w = w_w * B_w
    gtt_w = -(arb(2) * nu_w).exp() + (wb_w * wb_w) * (arb(-2) * nu_w).exp()
    req_gt(gtt_w, rat(19, 200), f"g(K,K) witness <= 19/200")

    # ADM mass, ADM angular momentum, J/M^2, E_0, K_f, momentum support
    M_bar = -model["rad"]["nu"][3]
    dM_adm = sq2 * sob["C_inf"] * r0 / sig[0]
    M_adm = iv(M_bar - dM_adm, M_bar + dM_adm)
    req_gt(M_adm, rat(139999, 100000), "M_ADM lower claim failed")
    req_lt(M_adm, rat(140001, 100000), "M_ADM upper claim failed")

    J_adm = iv(J_bar - bx["dJ_ball"], J_bar + bx["dJ_ball"])
    req_gt(J_adm, rat(1965, 1000), "J_ADM lower claim failed")
    req_lt(J_adm, rat(1966, 1000), "J_ADM upper claim failed")
    spin = J_adm / (M_adm * M_adm)
    req_gt(spin, arb(1), "J_ADM / M_ADM^2 <= 1")

    E0_iv = iv(E0_bar - sE * r0, E0_bar + sE * r0)
    Kf_iv = K_bar * iv(-r0, r0).exp()
    req_gt(Kf_iv, arb(0), "K_f <= 0")
    v0_max = ub(E0_iv) / lb(bx["nu_min"].exp())
    v_max = ub((v0_max * v0_max - arb(1)).sqrt())

    print(f"[6] kappa<={fmt_fix(kappa, 6, True)} "
          f"K_inv*Y_0+kappa*r0<={fmt_sci_ub(rhs_ball)} "
          f"r_star<={fmt_sci_ub(r_star)} < r0={cert['r0_pair'][0]}/{cert['r0_pair'][1]}", flush=True)
    print(f"[7] g_tt({cert['witness_rho_pair'][0]}/{cert['witness_rho_pair'][1]},0) in "
          f"[{fmt_fix(gtt_w, 6, False)}, {fmt_fix(gtt_w, 6, True)}] (>19/200)  "
          f"M_ADM in [{fmt_fix(M_adm, 6, False)}, {fmt_fix(M_adm, 6, True)}]  "
          f"J_ADM in [{fmt_fix(J_adm, 6, False)}, {fmt_fix(J_adm, 6, True)}]  "
          f"J/M^2 in [{fmt_fix(spin, 6, False)}, {fmt_fix(spin, 6, True)}]", flush=True)
    print(f"[8] E_0 in [{fmt_fix(E0_iv, 7, False)}, {fmt_fix(E0_iv, 7, True)}]  "
          f"K_f in [{fmt_fix(Kf_iv, 5, False)}, {fmt_fix(Kf_iv, 5, True)}]  "
          f"supp: rho in [{fmt_fix(bx['rho_supp_min'], 4, False)}, {fmt_fix(bx['rho_supp_max'], 4, True)}] "
          f"|z|<={fmt_fix(bx['z_supp_max'], 4, True)} "
          f"r<={fmt_fix(bx['r_supp_max'], 4, True)} "
          f"|v|<={fmt_fix(v_max, 4, True)}", flush=True)
    elapsed = fmt_elapsed(time.monotonic_ns() - t_start)
    print(f"elapsed={elapsed}s", flush=True)
    print("VERIFIED", flush=True)


def main(argv=None):
    default_cert = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificate.json")
    ap = argparse.ArgumentParser(
        description="Rigorous ball-arithmetic verifier for PC-90562.",
        allow_abbrev=False,
    )
    ap.add_argument("--cert", default=default_cert, help="Path to certificate.json")
    ap.add_argument("--prec", type=_parse_pos_int_arg, default=192,
                    help="Working arb precision in bits (128..2048, default 192)")
    ap.add_argument("--threads", type=_parse_pos_int_arg, default=1,
                    help="Number of worker processes (1..8, default 1)")
    args = ap.parse_args(argv)
    if not (128 <= args.prec <= 2048):
        ap.error("--prec must be in 128..2048")
    if not (1 <= args.threads <= 8):
        ap.error("--threads must be in 1..8")
    try:
        verify(args.cert, prec=args.prec, threads=args.threads)
    except (VerifyError, ZeroDivisionError, ValueError, ArithmeticError) as exc:
        print(f"ERROR: {exc}", flush=True)
        print("NOT VERIFIED", flush=True)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
