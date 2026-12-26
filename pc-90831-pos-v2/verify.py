"""Standalone verification suite for the PC-90831 hyperbolic conformal-map rule.

Checks:
  1. Exact byte lengths and SHA-256 digests of rule.py and all bundled datasets,
     plus rule.py AST audit (imports, zero Assert/debug nodes, exact numeric
     literal inventory, and absence of metadata or auxiliary-channel keys).
  2. Exact rational (Fraction), 60-digit Decimal, and numerical checks of
     Lemmas 1-6: dyadic re-expansion matrices T_D and M_Q, all-c Koebe
     convergence-disk identity and branch.txt thresholds, Parseval L2 radius
     bracketing/residuals/bisection bound and rho_2 closed form/overlap,
     log1p(z)/z remainder bound and continuity, exact formal-power-series
     Taylor matching (O(U^9) for d with U-dependent p = p_0 U rho_2, O(U^10)
     for q), independent 60-digit Decimal evaluation, amplitude and
     coupling-scale equivariance, feature isolation, batch-vs-single agreement,
     and degenerate/high-noise input hygiene.
  3. Single-cluster calibration on dev.json, exact permutation invariance,
     strict interiority, 128x128 grid-doubling and tightened-tolerance
     stability, barrier invariance, widened-box [-10, 100] x [0.005, 20]
     multi-start global-minimum check, c_1 = 0 continuity, and 15-subsample
     (18/27) stability across all six official splits.
  4. Official cross-cluster transfer benchmarks (dev.json, fresh.json,
     aniso.json) at U = 6 (clean and 100% direct rule() 100-draw 1% noise
     matching upstream score.py) and U = 4 (clean), plus U = 8 diagnostic on
     fresh.json and aniso.json (via u8_fresh_aniso.json).
  5. Bundled held-out and blind 24-per-cluster benchmarks: exact make.py RNG
     parameter parity, 100% direct rule() clean evaluation at U = 6, U = 4, and
     U = 8 (where present), and 100-draw 1% noise evaluation (vectorized batch
     path verified against direct rule() on all 20,400 official noisy
     evaluations, plus direct rule() re-evaluation on the first 5 draws, every
     non-finite draw, and every draw with |err - 0.2| < 0.01).

Exits 0 ending with VERIFIED on success, 1 ending with NOT VERIFIED on error,
and 2 with empty stdout on unexpected command-line arguments.
"""
import ast
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize

BASE_DIR = Path(__file__).resolve().parent

EXPECTED_FILES = {
    "rule.py": (
        21565,
        "a0eb8507ee291f61c105c246a764b0bcd75c34b7a5d77125e75fc841777864cf",
    ),
    "dev.json": (
        73758,
        "575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620",
    ),
    "fresh.json": (
        32959,
        "0578c162d0b7b38e0cd179400c45b56361db6a3a6c6312aed9c4449d11128c8a",
    ),
    "aniso.json": (
        32969,
        "58937adc2082bcd3139fb41c1bb8cf90f583272cd83d4d17abd3a21d91627c13",
    ),
    "u8_fresh_aniso.json": (
        11584,
        "b8ac84e774b6587015286f4174320482e5206f6a7fb078362e86cac1ac246422",
    ),
    "blind_rand24.json": (
        71012,
        "f98ac58d5aa1115b51f006cc04c2cdb2080a5745c1ec2cee69834b26c33d5817",
    ),
    "blind_aniso24.json": (
        71202,
        "6af3ced34d5a6fdae5f3eef97425149001ab970705f1297f1d02ff6505e21281",
    ),
    "ref_rand24.json": (
        65688,
        "7de2a17e2c5fb4ef3b845313a6a7dd65c15271fcf3e255f33cafc6eff922caf3",
    ),
    "ref_aniso24.json": (
        65849,
        "fe7eb9f4890f40196a3a6fb915be0365200e24436780026a40696d97fb954606",
    ),
    "rand_81223150.json": (
        65762,
        "a79cc09629f99b6ab32b37d9602b25eacb0b6743867f30bd7032219f20079f29",
    ),
    "rand_104729.json": (
        65802,
        "75a67e4e2f9516fe02ddccc9e775c3463866ad565a5768250caa4cc270b0f983",
    ),
    "aniso_104730.json": (
        66020,
        "48a6c92ebf0b81520ee03fd944dd5ba1ac21ea089089a41efd3a97669d4483fa",
    ),
}

# (filename, mode, seed, bar, exp_rt_tuple, exp_tr_tuple)
# where exp tuple is (both, d, q, noise_both_of_2400).
BLIND_SUITES = [
    ("blind_rand24.json", "random", 2026, 22, (24, 24, 24, 2400), (24, 24, 24, 2400)),
    ("blind_aniso24.json", "anisotropic", 2027, 20, (22, 22, 24, 2226), (24, 24, 24, 2400)),
    ("ref_rand24.json", "random", 31415, 22, (24, 24, 24, 2399), (24, 24, 24, 2400)),
    ("ref_aniso24.json", "anisotropic", 27182, 20, (22, 22, 24, 2131), (24, 24, 24, 2400)),
    ("rand_81223150.json", "random", 81223150, 22, (24, 24, 24, 2399), (24, 24, 24, 2400)),
    ("rand_104729.json", "random", 104729, 22, (24, 24, 24, 2388), (24, 24, 24, 2397)),
    ("aniso_104730.json", "anisotropic", 104730, 20, (23, 23, 24, 2328), (24, 24, 24, 2400)),
]

ALLOWED_IMPORTS = {"math", "numpy", "scipy.optimize"}

EXPECTED_NUM_LITERALS = {
    ("float", "0.0"): 34,
    ("float", "1e-10"): 1,
    ("float", "1e-08"): 1,
    ("float", "0.0001"): 1,
    ("float", "0.001"): 2,
    ("float", "0.05"): 2,
    ("float", "0.1"): 1,
    ("float", "0.25"): 1,
    ("float", "0.5"): 5,
    ("float", "1.0"): 24,
    ("float", "2.0"): 2,
    ("float", "3.0"): 1,
    ("float", "4.0"): 4,
    ("float", "6.0"): 4,
    ("float", "10.0"): 1,
    ("float", "100.0"): 1,
    ("float", "500.0"): 1,
    ("int", "0"): 26,
    ("int", "1"): 43,
    ("int", "2"): 8,
    ("int", "3"): 1,
    ("int", "9"): 1,
    ("int", "10"): 2,
    ("int", "53"): 1,
    ("int", "64"): 1,
    ("int", "500"): 1,
}

FORBIDDEN_KEY_STRINGS = {"geom", "tp", "B", "n", "ty", "mu", "s", "rect", "tilt", "density_residual"}


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def _no_dup_pairs(pairs):
    obj = {}
    for key, val in pairs:
        require(key not in obj, f"Duplicate JSON key: {key!r}")
        obj[key] = val
    return obj


def load_json_strict(path, parse_float=None):
    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_float=parse_float,
        object_pairs_hook=_no_dup_pairs,
    )


def load_rule_module():
    spec = importlib.util.spec_from_file_location("pc90831_rule", BASE_DIR / "rule.py")
    require(spec is not None and spec.loader is not None, "Unable to create module spec for rule.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# --- Exact Fraction formal-power-series helpers ---

def fps_add(a, b, n):
    return [a[i] + b[i] for i in range(n)]


def fps_mul(a, b, n):
    out = [Fraction(0)] * n
    for i in range(n):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(n - i):
            out[i + j] += ai * b[j]
    return out


def fps_scale(a, s, n):
    return [a[i] * s for i in range(n)]


def fps_pow_norm(a, gamma, n):
    """a(x)^gamma mod x^n for a[0] == 1 and Fraction gamma."""
    require(a[0] == 1, "fps_pow_norm requires a[0] == 1")
    out = [Fraction(0)] * n
    out[0] = Fraction(1)
    for k in range(1, n):
        acc = Fraction(0)
        for j in range(1, k + 1):
            acc += (j * gamma - (k - j)) * a[j] * out[k - j]
        out[k] = acc / k
    return out


def fps_binom_1_plus_t(nu, n):
    """(1 + t)^nu mod t^n for Fraction nu."""
    out = [Fraction(0)] * n
    out[0] = Fraction(1)
    for m in range(1, n):
        out[m] = out[m - 1] * (nu - (m - 1)) / m
    return out


def fps_compose(f, g, n):
    """f(g(x)) mod x^n for g[0] == 0."""
    require(g[0] == 0, "fps_compose requires g[0] == 0")
    out = [Fraction(0)] * n
    pw = [Fraction(0)] * n
    pw[0] = Fraction(1)
    for k in range(min(len(f), n)):
        if f[k] != 0:
            for i in range(n):
                out[i] += f[k] * pw[i]
        pw = fps_mul(pw, g, n)
    return out


def fps_exact_taylor_d(c_list, p0, rho2, c_map):
    """Exact Fraction series of d_hat(U) mod U^10 with U-dependent p = p0 * rho2 * U."""
    n = 10
    c0 = c_list[0]
    a = [c_list[k] / c0 for k in range(n)]
    inv2 = fps_pow_norm(a, Fraction(-2), n)
    u = [Fraction(0)] + [inv2[k] / 2 for k in range(1, n)]

    # p(U) = (p0 * rho2) * U as a series in U; each g_k(p(U)) is a series in U mod U^10.
    p_ser = [Fraction(0)] * n
    p_ser[1] = p0 * rho2
    g_ser = [[Fraction(0)] * n for _ in range(n)]
    for k in range(1, n):
        acc = [Fraction(0)] * n
        for j in range(1, k):
            if u[j] != 0:
                acc = fps_add(acc, fps_scale(g_ser[k - j], j * u[j], n), n)
        term = fps_scale(fps_mul(p_ser, acc, n), Fraction(1, k), n)
        term[0] += u[k]
        g_ser[k] = term

    # w(U) = (U / c_map) * (1 + U^2 / c_map^2)^(-1/2) mod U^10
    one_p_x2 = [Fraction(0)] * n
    one_p_x2[0] = Fraction(1)
    one_p_x2[2] = Fraction(1) / (c_map * c_map)
    rt_inv = fps_pow_norm(one_p_x2, Fraction(-1, 2), n)
    rt3 = fps_pow_norm(one_p_x2, Fraction(3, 2), n)
    x_ser = [Fraction(0)] * n
    x_ser[1] = Fraction(1) / c_map
    w_ser = fps_mul(x_ser, rt_inv, n)

    # Powers of w(U) and exact T_D
    w_pows = [[Fraction(0)] * n for _ in range(n)]
    w_pows[0][0] = Fraction(1)
    for r in range(1, n):
        w_pows[r] = fps_mul(w_pows[r - 1], w_ser, n)

    h_sum = [Fraction(0)] * n
    for j in range(n):
        nu = Fraction(3 - j, 2)
        cj = c_map ** j
        t_val = Fraction(1)
        for m in range((n - j + 1) // 2):
            if m > 0:
                t_val = t_val * (m - 1 - nu) / m
            r = j + 2 * m
            if t_val != 0:
                contrib = fps_mul(fps_scale(g_ser[j], t_val * cj, n), w_pows[r], n)
                h_sum = fps_add(h_sum, contrib, n)
    v_ser = fps_mul(rt3, h_sum, n)

    # u_hat = V * Lambda(p * V), Lambda(z) = sum_{m>=1} (-1)^{m-1} z^{m-1} / m
    z_ser = fps_mul(p_ser, v_ser, n)
    lam_f = [Fraction((-1) ** k, k + 1) for k in range(n)]
    lam_z = fps_compose(lam_f, z_ser, n)
    u_hat = fps_mul(v_ser, lam_z, n)

    inv_sq = fps_scale(u_hat, Fraction(2), n)
    inv_sq[0] += Fraction(1)
    d_hat = fps_scale(fps_pow_norm(inv_sq, Fraction(-1, 2), n), c0, n)
    return d_hat


def fps_exact_taylor_q(c_list, alpha, c_map):
    """Exact Fraction series of q_hat(U) mod U^11."""
    n = 11
    c0 = c_list[0]
    a = [c_list[k] / c0 for k in range(n)]
    b = fps_pow_norm(a, Fraction(-1), n)

    # b(psi_c(w)) mod w^11 via M_Q
    bw = [Fraction(0)] * n
    for j in range(n):
        nu = Fraction(-j, 2)
        cj = c_map ** j
        t_val = Fraction(1)
        for m in range((n - j + 1) // 2):
            if m > 0:
                t_val = t_val * (m - 1 - nu) / m
            bw[j + 2 * m] += t_val * cj * b[j]
    omw_al_w = [((-1) ** k) * v for k, v in enumerate(fps_binom_1_plus_t(alpha, n))]
    h_w = fps_mul(omw_al_w, bw, n)

    one_p_x2 = [Fraction(0)] * n
    one_p_x2[0] = Fraction(1)
    one_p_x2[2] = Fraction(1) / (c_map * c_map)
    x_ser = [Fraction(0)] * n
    x_ser[1] = Fraction(1) / c_map
    w_ser = fps_mul(x_ser, fps_pow_norm(one_p_x2, Fraction(-1, 2), n), n)

    denom_u = fps_compose(h_w, w_ser, n)
    omw_al_u = fps_compose(omw_al_w, w_ser, n)
    return fps_scale(fps_mul(omw_al_u, fps_pow_norm(denom_u, Fraction(-1), n), n), c0, n)


def dec_parseval_r10(g_dec):
    """Independent 60-digit Decimal bisection for R_10(g) (200 steps)."""
    h = min(
        (Decimal(1) / abs(g_dec[k])) ** (Decimal(1) / Decimal(k))
        for k in range(1, 11)
        if g_dec[k] != 0
    )
    lo = h / Decimal(10).sqrt()
    hi = h
    for _ in range(200):
        md = (lo + hi) / 2
        val = sum((g_dec[k] ** 2) * (md ** (2 * k)) for k in range(1, 11))
        if val > 1:
            hi = md
        else:
            lo = md
    return (lo + hi) / 2


def dec_eval_d(c_vals, p0, f_sc, u_val, td_f):
    with localcontext() as ctx:
        ctx.prec = 60
        c = [Decimal(repr(float(v))) for v in c_vals]
        c0 = c[0]
        a = [v / c0 for v in c]
        inv2 = [Decimal(0)] * 11
        inv2[0] = Decimal(1)
        for k in range(1, 11):
            inv2[k] = sum((j * (-2) - (k - j)) * a[j] * inv2[k - j] for j in range(1, k + 1)) / k
        u = [Decimal(0)] + [inv2[k] / 2 for k in range(1, 11)]
        r10 = dec_parseval_r10(u)
        rho2 = ((u[1] ** 2 + (u[1] ** 4 + 4 * u[2] ** 2).sqrt()) / 2).sqrt()
        ud = Decimal(str(u_val))
        p = Decimal(repr(float(p0))) * ud * rho2
        g = [Decimal(0)] * 10
        for k in range(1, 10):
            g[k] = u[k] + p * sum(j * u[j] * g[k - j] for j in range(1, k)) / k
        cc = Decimal(repr(float(f_sc))) * r10
        x = ud / cc
        rt = (Decimal(1) + x * x).sqrt()
        w = x / rt
        val = Decimal(0)
        for r in range(10):
            hr = sum(
                (Decimal(td_f[r][j].numerator) / Decimal(td_f[r][j].denominator)) * g[j] * (cc ** j)
                for j in range(r + 1)
            )
            val += hr * (w ** r)
        val *= rt ** 3
        z = p * val
        if p == 0:
            uh = val
        else:
            uh = (Decimal(1) + z).ln() / p
        return float(c0 / (Decimal(1) + 2 * uh).sqrt())


def dec_eval_q(c_vals, alpha, f_sc, u_val, mq_f):
    with localcontext() as ctx:
        ctx.prec = 60
        c = [Decimal(repr(float(v))) for v in c_vals]
        c0 = c[0]
        a = [v / c0 for v in c]
        b = [Decimal(0)] * 11
        b[0] = Decimal(1)
        for k in range(1, 11):
            b[k] = -sum(a[j] * b[k - j] for j in range(1, k + 1))
        r10 = dec_parseval_r10(a)
        al = Decimal(repr(float(alpha)))
        cc = Decimal(repr(float(f_sc))) * r10
        bw = [
            sum(
                (Decimal(mq_f[r][j].numerator) / Decimal(mq_f[r][j].denominator)) * b[j] * (cc ** j)
                for j in range(r + 1)
            )
            for r in range(11)
        ]
        pa = [Decimal(1)] * 11
        for k in range(1, 11):
            pa[k] = pa[k - 1] * (Decimal(k - 1) - al) / k
        h = [sum(pa[r - j] * bw[j] for j in range(r + 1)) for r in range(11)]
        ud = Decimal(str(u_val))
        x = ud / cc
        rt = (Decimal(1) + x * x).sqrt()
        w = x / rt
        omw = Decimal(1) / (rt * (rt + x))
        denom = sum(h[r] * (w ** r) for r in range(11))
        return float(c0 * (al * omw.ln()).exp() / denom)


def check_files_and_ast():
    print("[1/5] Verifying file digests and rule.py AST/literal hygiene...")
    for name, (exp_bytes, exp_sha) in EXPECTED_FILES.items():
        path = BASE_DIR / name
        require(path.is_file(), f"Missing file: {name}")
        raw = path.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        require(len(raw) == exp_bytes, f"{name}: size {len(raw)} != {exp_bytes}")
        require(sha == exp_sha, f"{name}: SHA-256 {sha} != {exp_sha}")
        print(f"  OK {name:20s} {len(raw):6d} B  {sha}")

    src = (BASE_DIR / "rule.py").read_text(encoding="utf-8")
    require(len(src.splitlines()) == 531, f"rule.py line count != 531: {len(src.splitlines())}")
    tree = ast.parse(src, filename="rule.py")
    imports = set()
    num_counts = Counter()
    disallowed_dbg = "_" + "_debug_" + "_"
    for node in ast.walk(tree):
        require(not isinstance(node, ast.Assert), "rule.py contains disallowed Assert node")
        if isinstance(node, ast.Name):
            require(node.id != disallowed_dbg, "rule.py references disallowed debug builtin")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                imports.add(alias.name)
        elif isinstance(node, ast.ImportFrom):
            if node.module is not None:
                imports.add(node.module)
        elif isinstance(node, ast.Constant):
            if isinstance(node.value, (int, float)) and not isinstance(node.value, bool):
                num_counts[(type(node.value).__name__, repr(node.value))] += 1
            elif isinstance(node.value, str):
                require(
                    node.value not in FORBIDDEN_KEY_STRINGS,
                    f"rule.py contains forbidden key literal: {node.value!r}",
                )
    require(imports == ALLOWED_IMPORTS, f"Unexpected imports in rule.py: {sorted(imports)}")
    require(dict(num_counts) == EXPECTED_NUM_LITERALS, f"AST numeric literal mismatch: {dict(num_counts)}")
    tot_lits = sum(num_counts.values())
    require(len(num_counts) == 26 and tot_lits == 170, f"Literal count mismatch: {len(num_counts)}, {tot_lits}")
    print(
        f"  OK rule.py AST: 531 lines, 0 Assert, 0 debug refs, imports={sorted(imports)}, "
        f"26 distinct numeric literals ({tot_lits} occurrences), 0 forbidden key literals"
    )


def frac_hyperbolic_matrix(k_deg, n):
    mat = [[Fraction(0)] * n for _ in range(n)]
    for j in range(n):
        nu = Fraction(k_deg - j, 2)
        c = Fraction(1)
        for m in range((n - j + 1) // 2):
            if m > 0:
                c = c * (m - 1 - nu) / m
            mat[j + 2 * m][j] = c
    return mat


def prep_d(mod, grp):
    cs = np.array([x["coeff"]["d"] for x in grp], dtype=float)
    c0 = cs[:, 0]
    a = cs / c0[:, None]
    u = mod._pow_norm_series(a, -2, 11)
    u[:, 0] = 0.0
    u /= 2.0
    r10 = mod._parseval_radius_l2(u, 10)
    rho2 = mod._inv_parseval_r2(u)
    return cs, c0, a, u, r10, rho2


def prep_q(mod, grp):
    cs = np.array([x["coeff"]["q"] for x in grp], dtype=float)
    c0 = cs[:, 0]
    a = cs / c0[:, None]
    b = mod._pow_norm_series(a, -1, 11)
    r10 = mod._parseval_radius_l2(a, 10)
    return cs, c0, a, b, r10


def check_lemmas(mod, dev, fresh, aniso, rule_r, rule_t):
    print("[2/5] Verifying Lemmas 1-6 (exact Fraction, 60-digit Decimal, and numerical hygiene)...")
    all_off = dev + fresh + aniso

    # Lemma 1: exact dyadic T_D and M_Q + independent series-power & inverse composition
    td_f = frac_hyperbolic_matrix(3, 10)
    mq_f = frac_hyperbolic_matrix(0, 11)
    for label, arr, ref, k_deg, n in (("T_D", mod._T_D, td_f, 3, 10), ("M_Q", mod._M_Q, mq_f, 0, 11)):
        one_m_w2 = [Fraction(0)] * n
        one_m_w2[0] = Fraction(1)
        one_m_w2[2] = Fraction(-1)
        for j in range(n):
            ser = fps_pow_norm(one_m_w2, Fraction(k_deg - j, 2), n)
            for r in range(n):
                exp_v = ser[r - j] if r >= j else Fraction(0)
                require(ref[r][j] == exp_v, f"{label}[{r},{j}] series mismatch")
                den = ref[r][j].denominator
                require((den & (den - 1)) == 0, f"{label}[{r},{j}] not dyadic: {ref[r][j]}")
                if r >= j and (r - j) % 2 == 0:
                    m = (r - j) // 2
                    require((1 << (2 * m)) % den == 0, f"{label}[{r},{j}] denom exceeds 2^(2m)")
                require(
                    arr[r, j].item().as_integer_ratio() == (ref[r][j].numerator, den),
                    f"{label}[{r},{j}] binary64 mismatch",
                )
    # psi_c(varphi_c(U)) == U mod U^12 and varphi_c(psi_c(w)) == w mod w^12
    n12 = 12
    cm = Fraction(7, 5)
    omw2 = [Fraction(0)] * n12; omw2[0] = Fraction(1); omw2[2] = Fraction(-1)
    opx2 = [Fraction(0)] * n12; opx2[0] = Fraction(1); opx2[2] = Fraction(1) / (cm * cm)
    id_s = [Fraction(0)] * n12; id_s[1] = Fraction(1)
    psi_s = fps_scale(fps_mul(id_s, fps_pow_norm(omw2, Fraction(-1, 2), n12), n12), cm, n12)
    phi_s = fps_scale(fps_mul(id_s, fps_pow_norm(opx2, Fraction(-1, 2), n12), n12), Fraction(1) / cm, n12)
    require(fps_compose(psi_s, phi_s, n12) == id_s, "psi(phi(U)) != U mod U^12")
    require(fps_compose(phi_s, psi_s, n12) == id_s, "phi(psi(w)) != w mod w^12")
    print("  OK Lemma 1: T_D (10x10) and M_Q (11x11) exact dyadic binary64; psi o phi = id mod U^12")

    # Lemma 2: exact Koebe polynomial identity (degree 4, checked at 6 distinct rationals)
    # and 60-digit Decimal branch.txt thresholds + all-c numerical check
    for s in (Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 3), Fraction(1), Fraction(2)):
        lhs = 4 - (s * s + 2 * s - 1) ** 2
        rhs = (1 - s) * (3 + s) * (1 + s) ** 2
        require(lhs == rhs, f"Koebe polynomial identity mismatch at s={s}")
    # Also exact (d^2 - t^2 - 2tx) = rho^2 and full discriminant polynomial identity
    # (degree <= 6 in rho, <= 4 in x, <= 2 in t; verified identically on a 7x5x3 rational grid)
    for rho in [Fraction(k) for k in range(1, 8)]:
        for x in (Fraction(-2), Fraction(-1), Fraction(0), Fraction(1), Fraction(3)):
            for t in (Fraction(0), Fraction(1), Fraction(2)):
                y2 = rho * rho - x * x
                d2 = (t + x) ** 2 + y2
                require(d2 - t * t - 2 * t * x == rho * rho, "Koebe d^2 identity mismatch")
                diff = 4 * rho ** 4 * d2 - (2 * rho ** 3 + ((rho + x) ** 2 - 2 * rho ** 2) * t) ** 2
                rhs = (
                    4 * rho ** 3 * (rho * rho - x * x) * t
                    + (rho - x) * (3 * rho + x) * (rho + x) ** 2 * t * t
                )
                require(diff == rhs, "Koebe all-c discriminant identity mismatch")
    with localcontext() as ctx:
        ctx.prec = 60
        for lbl, xs, ys, k_lo, k_hi, c_lo, c_hi in (
            ("rect", "0.136340", "2.020749", "3.7952", "3.7953", "2.8512", "2.8513"),
            ("tilt", "-0.146081", "1.031281", "2.4229", "2.4230", "1.4437", "1.4438"),
        ):
            xd, yd = Decimal(xs), Decimal(ys)
            r2 = xd * xd + yd * yd
            ku = 2 * r2 / (r2.sqrt() + xd)
            hc = (2 * (yd * yd - xd * xd)).sqrt()
            require(Decimal(k_lo) < ku < Decimal(k_hi), f"{lbl} Koebe threshold {ku}")
            require(Decimal(c_lo) < hc < Decimal(c_hi), f"{lbl} hyp c_max {hc}")
            for cv in np.geomspace(1e-4, 1e4, 81):
                ub = complex(float(xs), float(ys))
                zb = np.sqrt(1.0 + 4.0 * ub / float(cv))
                wb = (zb - 1.0) / (zb + 1.0)
                z0 = math.sqrt(1.0 + 24.0 / float(cv))
                w0 = (z0 - 1.0) / (z0 + 1.0)
                require(abs(wb) < w0, f"{lbl} Koebe |w(U_b)| >= w(6) at c={cv}")
    print("  OK Lemma 2: exact all-c Koebe identity; branch.txt Koebe (3.7952, 2.4230) & c_max (2.8513, 1.4437)")

    # Lemma 3: exact bisection bound, R_10 bracketing/residual, rho_2 closed form & overlap
    rhs_b = Fraction(1) + Fraction(121 * (1 << 54), 10 ** 18)
    require(Fraction(10) < rhs_b * rhs_b, "Exact bisection bound check failed")
    _, _, _, u_all, r10_d, rho2_d = prep_d(mod, all_off)
    _, _, a_q_all, _, r10_q = prep_q(mod, all_off)
    max_p_res = 0.0
    for g_mat, r_vec in ((u_all, r10_d), (a_q_all, r10_q)):
        for i in range(len(all_off)):
            g = g_mat[i]
            r = float(r_vec[i])
            h_bnd = min(abs(float(g[k])) ** (-1.0 / k) for k in range(1, 11) if g[k] != 0.0)
            require(h_bnd / math.sqrt(10.0) - 1e-13 <= r <= h_bnd + 1e-13, f"R_10 bracket violated at {i}")
            pv = math.fsum((float(g[k]) ** 2) * (r ** (2 * k)) for k in range(1, 11))
            max_p_res = max(max_p_res, abs(pv - 1.0))
    require(max_p_res < 1e-13, f"R_10 residual too large: {max_p_res}")
    for target, tol in ((25.0, 1e-14), (1e-100, 1e-13), (1e100, 1e-13)):
        gs = np.zeros((1, 11), dtype=float)
        gs[0, 1] = 1.0 / target
        got = float(mod._parseval_radius_l2(gs, 10)[0])
        require(abs(got / target - 1.0) < tol, f"Synthetic R_10={target} got {got}")
    r2_bis = mod._parseval_radius_l2(u_all, 2)
    max_rho_err = float(np.max(np.abs(rho2_d * r2_bis - 1.0)))
    require(max_rho_err < 1e-14, f"rho_2 vs 1/R_2 mismatch: {max_rho_err}")
    require(float(mod._inv_parseval_r2(np.zeros((1, 3)))[0]) == 0.0, "rho_2(0, 0) != 0")
    require(abs(float(mod._inv_parseval_r2(np.array([[0.0, -0.37, 0.0]]))[0]) - 0.37) < 1e-15, "rho_2(u1, 0) != |u1|")
    rho_huge = float(mod._inv_parseval_r2(np.array([[0.0, 1e200, 1e300]]))[0])
    require(math.isfinite(rho_huge) and abs(rho_huge / 1e200 - 1.0) < 1e-14, f"rho_2 overflow: {rho_huge}")
    # Overlap on 51 rect vs 51 tilt official instances
    is_r = np.array([x["geom"] == "rect" for x in all_off])
    rr_lo, rr_hi = float(rho2_d[is_r].min()), float(rho2_d[is_r].max())
    rt_lo, rt_hi = float(rho2_d[~is_r].min()), float(rho2_d[~is_r].max())
    require(rt_lo < rr_lo and rr_hi < rt_hi, "Expected strict rho_2(u) containment")
    require(float(r10_d[is_r].min()) < float(r10_d[~is_r].max()), "Expected R_10(u) overlap")
    require(float(r10_q[is_r].min()) < float(r10_q[~is_r].max()), "Expected R_10(a_q) overlap")
    print(
        f"  OK Lemma 3: R_10 max_res={max_p_res:.2e}, rho_2*R_2-1 max={max_rho_err:.2e}, "
        f"rho_2(u) rect=[{rr_lo:.4f},{rr_hi:.4f}] in tilt=[{rt_lo:.4f},{rt_hi:.4f}]"
    )

    # Lemma 4: exact log1p(z)/z remainder bound + continuity across p=0 and |z|=1e-4
    rem_exact = Fraction(1, 10 ** 16) / (5 * (Fraction(1) - Fraction(1, 10 ** 4)))
    require(rem_exact == Fraction(1, 49995 * 10 ** 12), "Exact remainder equality mismatch")
    require(rem_exact < Fraction(20003, 10 ** 21) < Fraction(1, 1 << 53), "Remainder bound mismatch")
    v_test = np.array([3.5, 3.5, 3.5, 3.5, 3.5, -2.0])
    p_test = np.array([0.0, 1e-4 * (1.0 - 1e-12) / 3.5, 1e-4 * (1.0 + 1e-12) / 3.5,
                       -1e-4 * (1.0 - 1e-12) / 3.5, -1e-4 * (1.0 + 1e-12) / 3.5, 0.0])
    res_l, ok_l = mod._log1p_over_p(v_test, p_test)
    require(bool(np.all(ok_l)) and res_l[0] == 3.5 and res_l[5] == -2.0, "log1p_over_p p=0 error")
    require(abs(res_l[1] - res_l[2]) < 1e-14 and abs(res_l[3] - res_l[4]) < 1e-14, "log1p_over_p seam jump")
    print("  OK Lemma 4: exact log1p(z)/z remainder < 2.0003e-17 < 2^-53; p=0 and |z|=1e-4 seamless")

    # Lemma 5: exact Fraction formal-power-series Taylor matching + 60-digit Decimal check
    dev_frac = load_json_strict(BASE_DIR / "dev.json", parse_float=Fraction)
    d_cases = [
        ([Fraction(3, 2), Fraction(-1, 10), Fraction(-1, 5), Fraction(1, 7), Fraction(-1, 11),
          Fraction(2, 13), Fraction(-3, 17), Fraction(1, 19), Fraction(-2, 23), Fraction(1, 29), Fraction(5, 31)],
         Fraction(3, 50), Fraction(2, 5), Fraction(7, 4)),
        ([Fraction(1), Fraction(0), Fraction(1, 60), Fraction(-1, 9), Fraction(2, 15),
          Fraction(-1, 8), Fraction(1, 12), Fraction(-1, 20), Fraction(1, 25), Fraction(-1, 30), Fraction(1, 35)],
         Fraction(7, 100), Fraction(1, 8), Fraction(5, 4)),
        ([Fraction(2), Fraction(0), Fraction(0), Fraction(-1, 4), Fraction(1, 5),
          Fraction(0), Fraction(-1, 7), Fraction(1, 9), Fraction(0), Fraction(1, 11), Fraction(-1, 13)],
         Fraction(1, 10), Fraction(0), Fraction(3, 2)),
        (dev_frac[0]["coeff"]["d"], Fraction(57, 1000), Fraction(1, 5), Fraction(2)),
        (dev_frac[27]["coeff"]["d"], Fraction(57, 1000), Fraction(1, 3), Fraction(13, 10)),
    ]
    for cl, p0f, r2f, cmf in d_cases:
        require(fps_exact_taylor_d(cl, p0f, r2f, cmf) == cl[:10], "Exact d O(U^9) Taylor mismatch")
    q_cases = [
        (d_cases[0][0], Fraction(3, 13), Fraction(7, 4)),
        (d_cases[1][0], Fraction(0), Fraction(5, 4)),
        (dev_frac[0]["coeff"]["q"], Fraction(23, 100), Fraction(5, 2)),
        (dev_frac[27]["coeff"]["q"], Fraction(13, 100), Fraction(3, 2)),
    ]
    for cl, alf, cmf in q_cases:
        require(fps_exact_taylor_q(cl, alf, cmf) == cl[:11], "Exact q O(U^10) Taylor mismatch")

    max_dec_d = 0.0
    max_dec_q = 0.0
    for idx in (0, 8, 13, 26, 27, 35, 40, 49, 53):
        inst = dev[idx]
        rf = rule_r if inst["geom"] == "tilt" else rule_t
        for uv in (4.0, 6.0, 8.0):
            yd = rf(inst["coeff"], "d", uv)
            yd_ref = dec_eval_d(inst["coeff"]["d"], rf.fitted["d"][0], rf.fitted["d"][1], uv, td_f)
            max_dec_d = max(max_dec_d, abs(yd - yd_ref) / abs(yd_ref))
            yq = rf(inst["coeff"], "q", uv)
            yq_ref = dec_eval_q(inst["coeff"]["q"], rf.fitted["q"][0], rf.fitted["q"][1], uv, mq_f)
            max_dec_q = max(max_dec_q, abs(yq - yq_ref) / abs(yq_ref))
    require(max_dec_d < 1e-13 and max_dec_q < 1e-13, f"Decimal mismatch: d={max_dec_d}, q={max_dec_q}")
    # Check q large-U asymptotics on dev[27]
    cq0 = np.array(dev[27]["coeff"]["q"], dtype=float)
    alq, fqq = rule_r.fitted["q"]
    q_u1 = rule_r({"q": cq0}, "q", 1e6)
    q_u2 = rule_r({"q": cq0}, "q", 2e6)
    require(abs((q_u2 / q_u1) / (2.0 ** (-2.0 * alq)) - 1.0) < 1e-10, "q large-U scaling mismatch")
    print(
        f"  OK Lemma 5: exact Fraction Taylor d (mod U^10, 5/5) & q (mod U^11, 4/4); "
        f"60-digit Decimal max_rel d={max_dec_d:.2e}, q={max_dec_q:.2e}"
    )

    # Lemma 6: equivariance, U=0, feature isolation, batch-vs-single, degenerate & sigma=50
    max_eq_d = 0.0
    max_eq_q = 0.0
    max_iso = 0.0
    for inst in all_off:
        rf = rule_r if inst["geom"] == "tilt" else rule_t
        for ch in ("d", "q"):
            c = np.array(inst["coeff"][ch], dtype=float)
            require(rf({ch: c}, ch, 0.0) == c[0], f"{ch}(0) != c_0")
            y0 = rf(inst["coeff"], ch, 6.0)
            other = "q" if ch == "d" else "d"
            yp = rf(
                {ch: c, other: [float("nan")] * 11, "mu": [float("nan")] * 11,
                 "s": [1e300] * 11, "geom": "fake", "tp": 99.0, "B": -1.0, "n": 5.0, "ty": 0.0},
                ch, 6.0,
            )
            max_iso = max(max_iso, abs(y0 - yp))
            for eta, lam in ((0.3, 0.5), (2.7, 2.5), (1e-20, 1e-10), (1e20, 1e10)):
                cs = eta * c * (lam ** (-np.arange(11, dtype=float)))
                ys = rf({ch: cs}, ch, 6.0 * lam)
                rel = abs(ys - eta * y0) / abs(eta * y0)
                if ch == "d":
                    max_eq_d = max(max_eq_d, rel)
                else:
                    max_eq_q = max(max_eq_q, rel)
    # Also c1=c2=0, constant series, and U = -1
    for c_sp, uv in (
        (np.array([1.5, 0.0, 0.0, -0.1, 0.02] + [0.0] * 6), 6.0),
        (np.array([1.5] + [0.0] * 10), 6.0),
        (np.array(dev[0]["coeff"]["d"], dtype=float), -1.0),
    ):
        for ch in ("d", "q"):
            y0 = rule_r({ch: c_sp}, ch, uv)
            cs = 2.7 * c_sp * (2.5 ** (-np.arange(11, dtype=float)))
            ys = rule_r({ch: cs}, ch, 2.5 * uv)
            require(abs(ys - 2.7 * y0) / abs(2.7 * y0) < 1e-13, f"Special equivariance error ({ch}, U={uv})")
    require(max_eq_d < 1e-12 and max_eq_q < 1e-12 and max_iso == 0.0, "Equivariance/isolation error")

    degen = [
        ([1.0] + [0.0] * 10, 6.0),
        ([1.0, 0.0, 0.0, -0.1] + [0.0] * 7, 6.0),
        ([1.0, -0.2, 0.06, -0.05] + [0.0] * 7, 6.0),
        ([1.0] + [0.0] * 9 + [-0.01], 6.0),
        ([1.0, -0.1, -0.1, 0.05, -0.02, 0.01, -0.01, 0.005, -0.002, 0.001, 0.0], 6.0),
        ([0.0] + [1.0] * 10, 6.0),
        ([-1.0] + [0.1] * 10, 6.0),
        ([1.0, float("nan")] + [0.0] * 9, 6.0),
        ([1.0, float("inf")] + [0.0] * 9, 6.0),
        ([1.0, float("-inf")] + [0.0] * 9, 6.0),
        ([1.0] + [1e50] * 10, 6.0),
        ([1.0] + [1e150] * 10, 6.0),
        ([1.0] + [1e300] * 10, 6.0),
        ([1.0] + [1e-300] * 10, 6.0),
        ([1e-200, 1e200] + [0.0] * 9, 6.0),
        ([1e300, -1e299] + [0.0] * 9, 6.0),
        ([1.0, -0.1] + [0.0] * 9, 0.0),
        ([1.0, -0.1] + [0.0] * 9, -1.0),
        ([1.0, -0.1] + [0.0] * 9, -100.0),
        ([1.0, -0.1] + [0.0] * 9, 1e-300),
        ([1.0, -0.1] + [0.0] * 9, 1e100),
        ([1.0, -0.1] + [0.0] * 9, 1e300),
        ([1.0, -0.1] + [0.0] * 9, float("nan")),
        ([1.0, -0.1] + [0.0] * 9, float("inf")),
        ([1.0, 0.1], 6.0),
        ([[1.0] * 11], 6.0),
    ]
    for arr, uv in degen:
        for ch in ("d", "q"):
            out = rule_r({ch: arr}, ch, uv)
            require(isinstance(out, float), f"Non-float return on degenerate input: {type(out)}")
    # Confirm non-finite inputs and c_0 <= 0 return NaN
    for bad_arr in ([0.0] + [1.0] * 10, [-1.0] + [0.1] * 10, [1.0, float("nan")] + [0.0] * 9, [1.0, float("inf")] + [0.0] * 9):
        for ch in ("d", "q"):
            require(math.isnan(rule_r({ch: bad_arr}, ch, 6.0)), f"Expected NaN for {ch}")
    rng = np.random.default_rng(123)
    for sig in (0.01, 0.1, 1.0, 50.0):
        for _ in range(50):
            fac = 1.0 + sig * rng.normal(size=11)
            for inst in dev:
                for ch in ("d", "q"):
                    out = rule_r({ch: np.asarray(inst["coeff"][ch], dtype=float) * fac}, ch, 6.0)
                    require(isinstance(out, float), "Non-float return under noise")
    print(
        f"  OK Lemma 6: equivariance max_rel d={max_eq_d:.2e}, q={max_eq_q:.2e}, "
        f"isolation={max_iso:.1e}, {len(degen)} degenerate + 21,600 noise draws clean"
    )


def check_calibration(mod, dev, fresh, aniso, tr_r, tr_t, rule_r, rule_t):
    print("[3/5] Checking calibration, interiority, global optimality, c_1=0 continuity, and subsamples...")
    dr = [x for x in dev if x["geom"] == "rect"]
    dt = [x for x in dev if x["geom"] == "tilt"]
    fr = [x for x in fresh if x["geom"] == "rect"]
    ft = [x for x in fresh if x["geom"] == "tilt"]
    ar = [x for x in aniso if x["geom"] == "rect"]
    at = [x for x in aniso if x["geom"] == "tilt"]

    for lbl, rf in (("dev_rect", rule_r), ("dev_tilt", rule_t)):
        p0, fd = rf.fitted["d"]
        al, fq = rf.fitted["q"]
        require(0.0 < p0 < 10.0 and 0.05 < fd < math.sqrt(2.0), f"{lbl} d not strictly interior")
        require(0.0 < al < 10.0 and 0.05 < fq < math.sqrt(2.0), f"{lbl} q not strictly interior")
        print(f"  train({lbl}): d=(p0={p0:.12f}, f={fd:.12f}), q=(alpha={al:.12f}, f={fq:.12f})")

    # Permutation invariance (5 random shuffles) and train() metadata/cross-channel isolation
    rng_p = np.random.default_rng(123)
    max_perm = 0.0
    for _ in range(5):
        pr = mod.train([tr_r[int(i)] for i in rng_p.permutation(27)])
        pt = mod.train([tr_t[int(i)] for i in rng_p.permutation(27)])
        for r1, r2 in ((rule_r, pr), (rule_t, pt)):
            for ch in ("d", "q"):
                for a, b in zip(r1.fitted[ch], r2.fitted[ch]):
                    max_perm = max(max_perm, abs(a - b))
    require(max_perm == 0.0, f"Permutation invariance violated: {max_perm}")
    tr_r_pois = [
        {
            "geom": "tilt", "tp": 99.0, "B": -5.0, "n": 0.0, "ty": 3.0,
            "coeff": {"d": x["coeff"]["d"], "q": y["coeff"]["q"], "mu": [float("nan")] * 11, "s": [1e300] * 11},
            "exact": {
                "4": {"d": x["exact"]["4"]["d"], "q": y["exact"]["4"]["q"], "mu": float("nan"), "s": float("inf")},
                "6": {"d": x["exact"]["6"]["d"], "q": y["exact"]["6"]["q"], "mu": float("nan"), "s": float("inf")},
            },
        }
        for x, y in zip(tr_r, tr_t)
    ]
    r_pois = mod.train(tr_r_pois)
    require(r_pois.fitted["d"] == rule_r.fitted["d"], "train() d leaked cross-channel/metadata")
    require(r_pois.fitted["q"] == rule_t.fitted["q"], "train() q leaked cross-channel/metadata")

    # 128x128 grid + tightened tolerances + altered simplex/grid-min, and barrier invariance (5.0, 1e6)
    saved = (
        mod._GRID_N, mod._GRID_P_MIN, mod._NM_XATOL, mod._NM_FATOL, mod._NM_MAXITER,
        mod._NM_STEP_P, mod._NM_STEP_P_MIN, mod._NM_STEP_LF, mod._PENALTY,
    )
    try:
        mod._GRID_N = 128
        mod._GRID_P_MIN = 1e-5
        mod._NM_XATOL = 1e-10
        mod._NM_FATOL = 1e-12
        mod._NM_MAXITER = 1000
        mod._NM_STEP_P = 0.25
        mod._NM_STEP_P_MIN = 1e-4
        mod._NM_STEP_LF = 0.1
        rr2, rt2 = mod.train(tr_r), mod.train(tr_t)
        shift_ref = max(
            abs(a - b)
            for r1, r2 in ((rule_r, rr2), (rule_t, rt2))
            for ch in ("d", "q")
            for a, b in zip(r1.fitted[ch], r2.fitted[ch])
        )
        (
            mod._GRID_N, mod._GRID_P_MIN, mod._NM_XATOL, mod._NM_FATOL, mod._NM_MAXITER,
            mod._NM_STEP_P, mod._NM_STEP_P_MIN, mod._NM_STEP_LF, _,
        ) = saved
        shift_pen = 0.0
        for pen in (5.0, 1e6):
            mod._PENALTY = pen
            rp, tp = mod.train(tr_r), mod.train(tr_t)
            shift_pen = max(
                shift_pen,
                max(
                    abs(a - b)
                    for r1, r2 in ((rule_r, rp), (rule_t, tp))
                    for ch in ("d", "q")
                    for a, b in zip(r1.fitted[ch], r2.fitted[ch])
                ),
            )
    finally:
        (
            mod._GRID_N, mod._GRID_P_MIN, mod._NM_XATOL, mod._NM_FATOL, mod._NM_MAXITER,
            mod._NM_STEP_P, mod._NM_STEP_P_MIN, mod._NM_STEP_LF, mod._PENALTY,
        ) = saved
    require(shift_ref < 1e-5, f"Refined 128x128 shift too large: {shift_ref}")
    require(shift_pen == 0.0, f"Barrier shift nonzero: {shift_pen}")
    print(f"  OK perm_diff={max_perm:.1e}, 128x128+tight_tol shift={shift_ref:.2e}, barrier(5,1e6) shift={shift_pen:.1e}")

    # Widened box [-10, 100] x [0.005, 20] with Nelder-Mead polish of all top-8 local minima
    pg = np.r_[-np.geomspace(10.0, 1e-3, 25), 0.0, np.geomspace(1e-4, 100.0, 50)]
    fg = np.geomspace(0.005, 20.0, 60)
    lf_lo, lf_hi = math.log(0.005), math.log(20.0)

    def check_wide(lbl, lfn, opt_pair, extra_seeds):
        l0 = lfn(opt_pair[0], opt_pair[1])
        grid = np.empty((len(pg), len(fg)), dtype=float)
        for i, pv in enumerate(pg):
            for j, fv in enumerate(fg):
                grid[i, j] = lfn(float(pv), float(fv))
        loc_mins = []
        for i in range(len(pg)):
            for j in range(len(fg)):
                v = grid[i, j]
                nb = grid[max(0, i - 1) : i + 2, max(0, j - 1) : j + 2]
                if v <= float(nb.min()):
                    loc_mins.append((v, float(pg[i]), float(fg[j])))
        loc_mins.sort(key=lambda t: t[0])
        seeds = [(p, f) for _, p, f in loc_mins[:8]] + list(extra_seeds)
        best_other = (math.inf, 0.0, 0.0)
        for ps, fs in seeds:
            def obj(z):
                pc = max(-10.0, min(100.0, float(z[0])))
                lfc = max(lf_lo, min(lf_hi, float(z[1])))
                return lfn(pc, math.exp(lfc)) + 100.0 * ((float(z[0]) - pc) ** 2 + (float(z[1]) - lfc) ** 2)
            res = minimize(obj, [ps, math.log(fs)], method="Nelder-Mead",
                           options={"xatol": 1e-8, "fatol": 1e-10, "maxiter": 600})
            po = max(-10.0, min(100.0, float(res.x[0])))
            fo = math.exp(max(lf_lo, min(lf_hi, float(res.x[1]))))
            lo_v = lfn(po, fo)
            require(lo_v >= l0 - 1e-9, f"{lbl}: widened-box beat opt: {lo_v} @ ({po},{fo}) < {l0}")
            if max(abs(po - opt_pair[0]), abs(fo - opt_pair[1])) > 1e-2 and lo_v < best_other[0]:
                best_other = (lo_v, po, fo)
        return l0, float(grid.min()), best_other

    for lbl, grp, rf in (("rect", dr, rule_r), ("tilt", dt, rule_t)):
        _, c0d, _, u, r10d, rho2 = prep_d(mod, grp)
        le6d = np.log(np.array([x["exact"]["6"]["d"] for x in grp]) / c0d)
        le4d = np.log(np.array([x["exact"]["4"]["d"] for x in grp]) / c0d)
        def ld(p, f):
            lr6 = mod._eval_d_batch_lr(u, rho2, r10d, p, f, 6.0)
            lr4 = mod._eval_d_batch_lr(u, rho2, r10d, p, f, 4.0)
            e6 = np.where(np.isfinite(lr6), np.abs(lr6 - le6d), 100.0)
            e4 = np.where(np.isfinite(lr4), np.abs(lr4 - le4d), 100.0)
            return mod._exact_rms(e6) + mod._exact_rms(e4)
        l0d, gmd, bod = check_wide(f"{lbl} d", ld, rf.fitted["d"], [(0.19, 0.55), (0.20, 0.63)])
        _, c0q, _, bq, r10q = prep_q(mod, grp)
        le6q = np.log(np.array([x["exact"]["6"]["q"] for x in grp]) / c0q)
        le4q = np.log(np.array([x["exact"]["4"]["q"] for x in grp]) / c0q)
        def lq(al, f):
            tm = mod._omw_toeplitz(al, 11) @ mod._M_Q
            lr6 = mod._eval_q_batch_lr(bq, r10q, al, f, 6.0, tm)
            lr4 = mod._eval_q_batch_lr(bq, r10q, al, f, 4.0, tm)
            e6 = np.where(np.isfinite(lr6), np.abs(lr6 - le6q), 100.0)
            e4 = np.where(np.isfinite(lr4), np.abs(lr4 - le4q), 100.0)
            return mod._exact_rms(e6) + mod._exact_rms(e4)
        l0q, gmq, boq = check_wide(f"{lbl} q", lq, rf.fitted["q"], [(0.43, 0.77)])
        def fmt_bo(bo):
            return "none" if math.isinf(bo[0]) else f"{bo[0]:.6f}@({bo[1]:.3f},{bo[2]:.3f})"
        print(
            f"  OK wide {lbl}: d opt={l0d:.8f} (grid_min={gmd:.6f}, 2nd_basin={fmt_bo(bod)}) | "
            f"q opt={l0q:.8f} (grid_min={gmq:.6f}, 2nd_basin={fmt_bo(boq)})"
        )

    # c_1 = 0 continuity on dev_tilt channel d
    base_dt = np.array([rule_r(x["coeff"], "d", 6.0) for x in dt], dtype=float)
    eps_jump = 0.0
    eps_rho = 0.0
    parts = []
    for delta in (-0.05, -0.02, -1e-6, 1e-6, 0.02, 0.05):
        hits = 0
        mx = 0.0
        for i, inst in enumerate(dt):
            cd0 = np.asarray(inst["coeff"]["d"], dtype=float)
            cd = cd0.copy()
            cd[1] = delta * cd[0]
            y = rule_r({"d": cd}, "d", 6.0)
            mx = max(mx, abs(y - base_dt[i]) / abs(base_dt[i]))
            if abs(y / inst["exact"]["6"]["d"] - 1.0) <= 0.2:
                hits += 1
            if abs(delta) == 1e-6:
                u0 = mod._pow_norm_series((cd0 / cd0[0])[None, :], -2, 3); u0[0, 0] = 0.0; u0 /= 2.0
                u1 = mod._pow_norm_series((cd / cd[0])[None, :], -2, 3); u1[0, 0] = 0.0; u1 /= 2.0
                r0 = float(mod._inv_parseval_r2(u0)[0])
                r1 = float(mod._inv_parseval_r2(u1)[0])
                eps_rho = max(eps_rho, abs(r1 - r0) / r0)
        if abs(delta) == 1e-6:
            eps_jump = max(eps_jump, mx)
        else:
            parts.append(f"dc1={delta:+.2f}*c0:{hits}/27(max={mx:.3f})")
    require(eps_jump < 1e-4 and eps_rho < 1e-9, f"c_1=0 continuity issue: {eps_jump}, {eps_rho}")
    print(f"  OK c_1=0 continuity (dc1=+-1e-6*c0: d={eps_jump:.2e}, rho2={eps_rho:.2e}); " + ", ".join(parts))

    # 15-subsample (18/27) stability across all 6 official splits using actual mod.train
    rng_s = np.random.default_rng(2026)
    sub = {k: [] for k in ("dt", "ft", "at", "dr", "fr", "ar")}
    for _ in range(15):
        sr = mod.train([tr_r[int(i)] for i in rng_s.choice(27, 18, replace=False)])
        st = mod.train([tr_t[int(i)] for i in rng_s.choice(27, 18, replace=False)])
        for nm, grp, rf in (("dt", dt, sr), ("ft", ft, sr), ("at", at, sr), ("dr", dr, st), ("fr", fr, st), ("ar", ar, st)):
            cnt = sum(
                abs(rf(x["coeff"], "d", 6.0) / x["exact"]["6"]["d"] - 1.0) <= 0.2
                and abs(rf(x["coeff"], "q", 6.0) / x["exact"]["6"]["q"] - 1.0) <= 0.2
                for x in grp
            )
            sub[nm].append(cnt)
    require(min(sub["dt"]) >= 26 and min(sub["ft"]) == 12 and min(sub["at"]) >= 11, f"Subsample r->t low: {sub}")
    require(min(sub["dr"]) == 27 and min(sub["fr"]) == 12 and min(sub["ar"]) == 12, f"Subsample t->r low: {sub}")
    s_str = ", ".join(f"{k}={min(v)}-{max(v)}(mean {np.mean(v):.2f})" for k, v in sub.items())
    print(f"  OK 15-subsample (18/27) joint pass: {s_str}")


def eval_clean_direct(rule, data, u_key):
    u_val = float(u_key)
    out = np.full((len(data), 2), np.inf, dtype=float)
    for i, inst in enumerate(data):
        coeff = {k: np.array(v) for k, v in inst["coeff"].items()}
        for j, ch in enumerate(("d", "q")):
            y = rule(coeff, ch, u_val)
            if math.isfinite(y):
                out[i, j] = abs(y / inst["exact"][u_key][ch] - 1.0)
    return out


def batch_noise_errors(mod, rule, data, u_key, fac_d, fac_q):
    u_val = float(u_key)
    m = len(data)
    p0, fd = rule.fitted["d"]
    al, fq = rule.fitted["q"]
    tq = mod._omw_toeplitz(al, mod.ORDER_Q + 1) @ mod._M_Q
    cd0 = np.array([x["coeff"]["d"] for x in data], dtype=float)
    cq0 = np.array([x["coeff"]["q"] for x in data], dtype=float)
    exd = np.tile(np.array([x["exact"][u_key]["d"] for x in data], dtype=float), 100)
    exq = np.tile(np.array([x["exact"][u_key]["q"] for x in data], dtype=float), 100)
    cd = (cd0[None, :, :] * fac_d[:, None, :]).reshape(100 * m, 11)
    cq = (cq0[None, :, :] * fac_q[:, None, :]).reshape(100 * m, 11)

    c0d = cd[:, 0]
    ad = cd / c0d[:, None]
    ud = mod._pow_norm_series(ad, -2, 11); ud[:, 0] = 0.0; ud /= 2.0
    lrd = mod._eval_d_batch_lr(ud, mod._inv_parseval_r2(ud), mod._parseval_radius_l2(ud, 10), p0, fd, u_val)
    yd = np.where(np.isfinite(lrd) & (c0d > 0.0), c0d * np.exp(np.where(np.isfinite(lrd), lrd, 0.0)), np.nan)
    ed = np.where(np.isfinite(yd), np.abs(yd / exd - 1.0), np.inf)

    c0q = cq[:, 0]
    aq = cq / c0q[:, None]
    bq = mod._pow_norm_series(aq, -1, 11)
    lrq = mod._eval_q_batch_lr(bq, mod._parseval_radius_l2(aq, 10), al, fq, u_val, tq)
    yq = np.where(np.isfinite(lrq) & (c0q > 0.0), c0q * np.exp(np.where(np.isfinite(lrq), lrq, 0.0)), np.nan)
    eq = np.where(np.isfinite(yq), np.abs(yq / exq - 1.0), np.inf)
    return ed, eq, cd, cq


def score_noise(mod, rule, data, u_key, full_direct):
    u_val = float(u_key)
    m = len(data)
    rng = np.random.default_rng(6)
    fac_d = np.empty((100, 11), dtype=float)
    fac_q = np.empty((100, 11), dtype=float)
    for t in range(100):
        # Advance RNG in the same four-channel order (mu, s, d, q) as upstream score.py.
        rng.normal(size=11)
        rng.normal(size=11)
        fac_d[t] = 1.0 + 0.01 * rng.normal(size=11)
        fac_q[t] = 1.0 + 0.01 * rng.normal(size=11)
    ed_b, eq_b, cd, cq = batch_noise_errors(mod, rule, data, u_key, fac_d, fac_q)
    exd = [x["exact"][u_key]["d"] for x in data]
    exq = [x["exact"][u_key]["q"] for x in data]
    max_diff = 0.0
    for idx in range(100 * m):
        t, i = divmod(idx, m)
        if full_direct or t < 5 or (not math.isfinite(ed_b[idx])) or abs(ed_b[idx] - 0.2) < 0.01:
            ys = rule({"d": cd[idx]}, "d", u_val)
            es = abs(ys / exd[i] - 1.0) if math.isfinite(ys) else math.inf
            if math.isfinite(es) and math.isfinite(ed_b[idx]):
                max_diff = max(max_diff, abs(es - ed_b[idx]))
            else:
                require(math.isfinite(es) == math.isfinite(ed_b[idx]), "Batch/single finiteness mismatch (d)")
            ed_b[idx] = es
        if full_direct or t < 5 or (not math.isfinite(eq_b[idx])) or abs(eq_b[idx] - 0.2) < 0.01:
            ys = rule({"q": cq[idx]}, "q", u_val)
            es = abs(ys / exq[i] - 1.0) if math.isfinite(ys) else math.inf
            if math.isfinite(es) and math.isfinite(eq_b[idx]):
                max_diff = max(max_diff, abs(es - eq_b[idx]))
            else:
                require(math.isfinite(es) == math.isfinite(eq_b[idx]), "Batch/single finiteness mismatch (q)")
            eq_b[idx] = es
    require(max_diff < 1e-12, f"Batch vs direct rule() diff too large: {max_diff}")
    require(bool(np.all(np.isfinite(ed_b))) and bool(np.all(np.isfinite(eq_b))), "Non-finite 1% noise prediction")
    hb = int(np.sum(np.maximum(ed_b, eq_b) <= 0.2))
    hd = int(np.sum(ed_b <= 0.2))
    hq = int(np.sum(eq_b <= 0.2))
    return hb, hd, hq, 100 * m, max_diff


def check_make_rng_parity(data, mode, seed, count=24):
    rng = np.random.default_rng(seed)
    n_dim = 3 if mode == "random" else 4
    lo_bounds = (-0.3, 4.0, 0.8, 0.7)[:n_dim]
    hi_bounds = (-0.1, 8.0, 0.95, 0.9)[:n_dim]
    expected = []
    for _ in range(count):
        for geom in ("rect", "tilt"):
            sample = rng.uniform(lo_bounds, hi_bounds)
            rounded = tuple(float(round(val, 3)) for val in sample)
            expected.append((geom,) + rounded)
    require(len(data) == len(expected), f"seed {seed}: len {len(data)} != {len(expected)}")
    for i, (row, exp) in enumerate(zip(data, expected)):
        got = (row["geom"], row["tp"], row["B"], row["n"]) if n_dim == 3 else (row["geom"], row["tp"], row["B"], row["n"], row["ty"])
        require(got == exp, f"seed {seed} row {i}: {got} != {exp}")
        if n_dim == 3:
            require(row["ty"] == 1.0, f"seed {seed} row {i}: ty != 1.0")


def run_all():
    check_files_and_ast()
    mod = load_rule_module()

    dev = load_json_strict(BASE_DIR / "dev.json")
    fresh = load_json_strict(BASE_DIR / "fresh.json")
    aniso = load_json_strict(BASE_DIR / "aniso.json")
    u8_rows = load_json_strict(BASE_DIR / "u8_fresh_aniso.json")
    u8_map = {(r["geom"], r["tp"], r["B"], r["n"], r["ty"]): r["exact8"] for r in u8_rows}
    for ds in (fresh, aniso):
        for row in ds:
            key = (row["geom"], row["tp"], row["B"], row["n"], row["ty"])
            require(key in u8_map, f"Missing U=8 entry for {key}")
            row["exact"]["8"] = u8_map[key]

    tr_r = [{"coeff": x["coeff"], "exact": x["exact"]} for x in dev if x["geom"] == "rect"]
    tr_t = [{"coeff": x["coeff"], "exact": x["exact"]} for x in dev if x["geom"] == "tilt"]
    rule_r = mod.train(tr_r)
    rule_t = mod.train(tr_t)

    check_lemmas(mod, dev, fresh, aniso, rule_r, rule_t)
    check_calibration(mod, dev, fresh, aniso, tr_r, tr_t, rule_r, rule_t)

    print("[4/5] Running official benchmarks (U=6 clean + 100% direct rule() 1% noise, U=4, U=8)...")
    off_suites = [
        ("dev", dev, (27, 27, 27, 2675), (27, 27, 27, 2685)),
        ("fresh", fresh, (12, 12, 12, 1196), (12, 12, 12, 1200)),
        ("aniso", aniso, (12, 12, 12, 1193), (12, 12, 12, 1200)),
    ]
    max_bs_off = 0.0
    for name, ds, exp_rt, exp_tr in off_suites:
        for lbl, rf, geom, exp in (("rect -> tilt", rule_r, "tilt", exp_rt), ("tilt -> rect", rule_t, "rect", exp_tr)):
            grp = [x for x in ds if x["geom"] == geom]
            e6 = eval_clean_direct(rf, grp, "6")
            e4 = eval_clean_direct(rf, grp, "4")
            em6 = e6.max(axis=1)
            nb, nd, nq = int(np.sum(em6 <= 0.2)), int(np.sum(e6[:, 0] <= 0.2)), int(np.sum(e6[:, 1] <= 0.2))
            n3 = int(np.sum(em6 <= 0.03))
            hb, hd, hq, tot, md = score_noise(mod, rf, grp, "6", full_direct=True)
            max_bs_off = max(max_bs_off, md)
            n4 = int(np.sum(e4.max(axis=1) <= 0.2))
            u8_str = ""
            if "8" in grp[0]["exact"]:
                e8 = eval_clean_direct(rf, grp, "8")
                u8_str = (
                    f" | U=8:{int(np.sum(e8.max(axis=1) <= 0.2)):2d}/{len(grp)}"
                    f"(d{int(np.sum(e8[:, 0] <= 0.2))},q{int(np.sum(e8[:, 1] <= 0.2))})"
                )
            print(
                f"  {name:5s} {lbl} U=6: {nb:2d}/{len(grp)} (d {nd:2d}, q {nq:2d}) <=3%:{n3:2d} "
                f"med={np.median(em6):.4f} worst={em6.max():.4f} "
                f"noise={hb}/{tot}({100.0 * hb / tot:.2f}%,d{hd},q{hq}) | "
                f"U=4:{n4:2d}/{len(grp)}(w={e4.max():.4f}){u8_str}"
            )
            require((nb, nd, nq, hb) == exp, f"{name} {lbl}: got {(nb, nd, nq, hb)} != {exp}")
            require(n4 == len(grp), f"{name} {lbl} U=4: {n4} != {len(grp)}")
    print(f"  OK all 20,400 official noisy evaluations matched batch path (max_diff={max_bs_off:.2e})")

    print("[5/5] Running bundled held-out and blind 24-per-cluster benchmarks (RNG parity, U=6, U=4, U=8)...")
    max_bs_bl = 0.0
    for fn, mode, seed, bar, exp_rt, exp_tr in BLIND_SUITES:
        ds = load_json_strict(BASE_DIR / fn)
        check_make_rng_parity(ds, mode, seed, 24)
        for lbl, rf, geom, exp in (("rect -> tilt", rule_r, "tilt", exp_rt), ("tilt -> rect", rule_t, "rect", exp_tr)):
            grp = [x for x in ds if x["geom"] == geom]
            e6 = eval_clean_direct(rf, grp, "6")
            e4 = eval_clean_direct(rf, grp, "4")
            em6 = e6.max(axis=1)
            nb, nd, nq = int(np.sum(em6 <= 0.2)), int(np.sum(e6[:, 0] <= 0.2)), int(np.sum(e6[:, 1] <= 0.2))
            n3 = int(np.sum(em6 <= 0.03))
            hb, hd, hq, tot, md = score_noise(mod, rf, grp, "6", full_direct=False)
            max_bs_bl = max(max_bs_bl, md)
            n4 = int(np.sum(e4.max(axis=1) <= 0.2))
            u8_str = ""
            if "8" in grp[0]["exact"]:
                e8 = eval_clean_direct(rf, grp, "8")
                u8_str = (
                    f" | U=8:{int(np.sum(e8.max(axis=1) <= 0.2)):2d}/{len(grp)}"
                    f"(d{int(np.sum(e8[:, 0] <= 0.2))},q{int(np.sum(e8[:, 1] <= 0.2))})"
                )
            print(
                f"  {fn:18s} {lbl} U=6: {nb:2d}/24 (d {nd:2d}, q {nq:2d}) <=3%:{n3:2d} "
                f"med={np.median(em6):.4f} worst={em6.max():.4f} "
                f"noise={hb}/{tot}({100.0 * hb / tot:.2f}%,{hb / 100.0:.2f}/24,d{hd},q{hq}) | "
                f"U=4:{n4:2d}/24(w={e4.max():.4f}){u8_str}"
            )
            require((nb, nd, nq, hb) == exp, f"{fn} {lbl}: got {(nb, nd, nq, hb)} != {exp}")
            require(nb >= bar and hb >= 100 * bar, f"{fn} {lbl}: below bar {bar}/24")
    print(f"  OK all {len(BLIND_SUITES)} held-out/blind sets passed RNG parity and bars (recheck max_diff={max_bs_bl:.2e})")
    print("VERIFIED")


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: python3 verify.py (takes no arguments)\n")
        sys.exit(2)
    try:
        run_all()
    except RuntimeError as exc:
        print(f"ERROR: {exc}")
        print("NOT VERIFIED")
        sys.exit(1)


if __name__ == "__main__":
    main()
