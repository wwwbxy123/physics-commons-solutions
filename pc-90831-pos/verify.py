"""Standalone verification suite for the PC-90831 conformal-map resummation rule.

Checks:
  1. Exact byte lengths, SHA-256 digests, and AST/import constraints of all bundled files.
  2. Independent algebraic/analytic checks: Koebe and imaginary-cut matrices, closed-form
     3-term channel-q identity, U=0 and order-2 Taylor matching, Parseval L2 radius
     bracketing and residuals, exact amplitude/coupling equivariance of channel d, and
     analytic noise sensitivity kappa vs central finite differences.
  3. Calibration from single clusters of dev.json only, strict interior optimality,
     grid/tolerance refinement invariance, continuity at c_1 = 0 (no cluster
     fingerprinting), and subsample stability.
  4. Full cross-cluster transfer benchmarks on dev.json, fresh.json, and aniso.json
     at U = 6 (clean, 100-draw 1% coefficient noise, and 3% tolerance diagnostic)
     and at U = 4.

Exits 0 ending with VERIFIED on success, 1 ending with NOT VERIFIED on failure,
and 2 with empty stdout on unexpected command-line arguments.
"""
import ast
import hashlib
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

BASE_DIR = Path(__file__).resolve().parent

EXPECTED_FILES = {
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
    "rule.py": (
        16557,
        "36bc0b4ad238db786287ef34cd29a9b2b2f7cc409f87c4a103175bbdd3f18909",
    ),
}

ALLOWED_IMPORTS = {"math", "numpy", "scipy.optimize"}


def fail(msg):
    print(f"FAIL: {msg}")
    print("NOT VERIFIED")
    sys.exit(1)


def check(cond, msg):
    if not cond:
        fail(msg)


def load_rule_module():
    spec = importlib.util.spec_from_file_location("pc90831_rule", BASE_DIR / "rule.py")
    if spec is None or spec.loader is None:
        fail("Unable to create module spec for rule.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def check_files_and_ast():
    print("[1/4] Verifying file digests and rule.py AST/import hygiene...")
    for name, (exp_bytes, exp_sha) in EXPECTED_FILES.items():
        path = BASE_DIR / name
        check(path.is_file(), f"Missing file: {name}")
        raw = path.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        check(len(raw) == exp_bytes, f"{name}: size {len(raw)} != {exp_bytes}")
        check(sha == exp_sha, f"{name}: SHA-256 {sha} != {exp_sha}")
        print(f"  OK {name:10s} {len(raw):6d} B  {sha}")

    src = (BASE_DIR / "rule.py").read_text(encoding="utf-8")
    tree = ast.parse(src, filename="rule.py")
    imports = set()
    disallowed_dbg = "_" + "_debug_" + "_"
    for node in ast.walk(tree):
        check(not isinstance(node, ast.Assert), "rule.py contains disallowed Assert statement")
        if isinstance(node, ast.Name):
            check(node.id != disallowed_dbg, "rule.py references disallowed debug builtin")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                imports.add(alias.name)
        elif isinstance(node, ast.ImportFrom):
            if node.module is not None:
                imports.add(node.module)
    check(imports <= ALLOWED_IMPORTS, f"Unexpected imports in rule.py: {sorted(imports)}")
    print(f"  OK rule.py AST: 0 Assert nodes, 0 debug refs, imports={sorted(imports)}")


def check_algebraic_identities(mod, dev):
    print("[2/4] Verifying algebraic, conformal, Parseval, equivariance, and kappa identities...")

    # 2a. Independent Koebe matrix check via direct series powers of u(w) = sum_{m>=1} m w^m
    u_koebe = np.arange(11, dtype=float)
    koebe_ref = np.zeros((11, 11), dtype=float)
    pw = np.zeros(11, dtype=float)
    pw[0] = 1.0
    for j in range(11):
        koebe_ref[:, j] = pw
        pw = np.convolve(pw, u_koebe)[:11]
    err_k = float(np.max(np.abs(mod._KOEBE_11 - koebe_ref)))
    check(err_k == 0.0, f"Koebe matrix mismatch: {err_k}")

    # 2b. Independent imaginary-cut matrix check via exact binomial formula
    imag_ref = np.zeros((11, 11), dtype=float)
    imag_ref[0, 0] = 1.0
    for k in range(1, 11):
        for j in range(1, k + 1):
            if (k - j) % 2 == 0:
                imag_ref[k, j] = float((2 ** j) * math.comb((k + j) // 2 - 1, j - 1))
    err_i = float(np.max(np.abs(mod._IMAG_11 - imag_ref)))
    check(err_i == 0.0, f"Imaginary-cut matrix mismatch: {err_i}")
    print(f"  OK conformal re-expansion matrices: Koebe max_err={err_k:.1e}, imag max_err={err_i:.1e}")

    # 2c. Closed-form 3-term channel q identity and exact order-2 Taylor matching
    max_cf_err = 0.0
    max_t0_err = 0.0
    max_t1_err = 0.0
    max_t2_err = 0.0
    for al, a_sc in ((0.44, 1.05), (0.35, 1.25), (0.0, 2.0)):
        for inst in dev:
            cq = np.asarray(inst["coeff"]["q"], dtype=float)
            for u_val in (0.0, 4.0, 6.0, 8.0):
                w = u_val / (a_sc + math.hypot(a_sc, u_val))
                cf = ((1.0 - w) ** al) * (
                    (1.0 + al * w + 0.5 * al * (al + 1.0) * w * w) * cq[0]
                    + 2.0 * a_sc * w * (1.0 + al * w) * cq[1]
                    + 4.0 * (a_sc ** 2) * (w ** 2) * cq[2]
                )
                got = mod._eval_q_single(cq, al, a_sc, 2, u_val)
                max_cf_err = max(max_cf_err, abs(got - cf) / max(1.0, abs(cf)))
            q0 = mod._eval_q_single(cq, al, a_sc, 2, 0.0)
            max_t0_err = max(max_t0_err, abs(q0 - cq[0]) / abs(cq[0]))
            h = 1e-4
            qp = mod._eval_q_single(cq, al, a_sc, 2, h)
            qm = mod._eval_q_single(cq, al, a_sc, 2, -h)
            d1 = (qp - qm) / (2.0 * h)
            d2 = (qp - 2.0 * q0 + qm) / (h * h)
            max_t1_err = max(max_t1_err, abs(d1 - cq[1]) / max(1.0, abs(cq[1])))
            max_t2_err = max(max_t2_err, abs(0.5 * d2 - cq[2]) / max(1.0, abs(cq[2])))
    check(max_cf_err < 1e-13, f"Channel q closed-form mismatch: {max_cf_err}")
    check(max_t0_err < 1e-14, f"Channel q U=0 mismatch: {max_t0_err}")
    check(max_t1_err < 1e-6, f"Channel q order-1 Taylor mismatch: {max_t1_err}")
    check(max_t2_err < 1e-6, f"Channel q order-2 Taylor mismatch: {max_t2_err}")
    print(
        f"  OK channel q 3-term identity (max_rel={max_cf_err:.2e}) "
        f"and Taylor matching (U=0:{max_t0_err:.1e}, d1:{max_t1_err:.1e}, d2:{max_t2_err:.1e})"
    )

    # 2d. Parseval L2 radius bracketing & residual (including synthetic R_6 > 10)
    cs_d = np.array([x["coeff"]["d"] for x in dev], dtype=float)
    max_p_res = 0.0
    max_d0_err = 0.0
    for gam in (-3.5, -1.0, 0.0):
        g_mat = mod._pow_norm_series(cs_d, gam, 11)
        r_vec = mod._parseval_radius_l2(g_mat, 6)
        for idx in range(len(dev)):
            g = g_mat[idx]
            r = float(r_vec[idx])
            h_bnd = min(abs(g[k]) ** (-1.0 / k) for k in range(1, 7) if g[k] != 0.0)
            check(
                h_bnd / math.sqrt(6.0) - 1e-12 <= r <= h_bnd + 1e-12,
                f"Parseval bracket violated at idx={idx}, gam={gam}",
            )
            p_val = sum((g[k] ** 2) * (r ** (2 * k)) for k in range(1, 7))
            max_p_res = max(max_p_res, abs(p_val - 1.0))
            d0 = mod._eval_d_single(cs_d[idx], gam, 2.8, 6, 10, 0.0)
            max_d0_err = max(max_d0_err, abs(d0 - cs_d[idx, 0]) / abs(cs_d[idx, 0]))
    # Synthetic series with R_6 = 25.0 > 10
    g_big = np.zeros((1, 7), dtype=float)
    g_big[0, 1] = 1.0 / 25.0
    r_big = float(mod._parseval_radius_l2(g_big, 6)[0])
    check(abs(r_big - 25.0) < 1e-12, f"Unbounded Parseval radius failed: {r_big} != 25.0")
    check(max_p_res < 1e-12, f"Parseval residual too large: {max_p_res}")
    check(max_d0_err < 1e-14, f"Channel d U=0 mismatch: {max_d0_err}")
    print(
        f"  OK Parseval L2 radius (max_res={max_p_res:.2e}, synthetic R=25.0 exact) "
        f"and d(0)=c_0 (max_rel={max_d0_err:.1e})"
    )

    # 2e. Exact amplitude homogeneity and coupling-scale equivariance of channel d
    max_eq_err = 0.0
    for gam, f_sc in ((-3.25, 2.83), (-3.77, 3.06), (0.0, 2.5)):
        for inst in dev:
            cd = np.asarray(inst["coeff"]["d"], dtype=float)
            base = mod._eval_d_single(cd, gam, f_sc, 6, 10, 6.0)
            for alpha_s, lam_s in ((0.3, 0.5), (2.7, 2.5)):
                scaled = alpha_s * cd * (lam_s ** (-np.arange(11, dtype=float)))
                got = mod._eval_d_single(scaled, gam, f_sc, 6, 10, 6.0 * lam_s)
                max_eq_err = max(max_eq_err, abs(got - alpha_s * base) / abs(alpha_s * base))
    check(max_eq_err < 1e-12, f"Channel d equivariance mismatch: {max_eq_err}")
    print(f"  OK channel d exact amplitude & coupling-scale equivariance (max_rel={max_eq_err:.2e})")

    # 2f. Exact analytic sensitivity kappa vs independent central finite differences
    h_fd = 1e-6
    max_kd_err = 0.0
    for gam, f_sc in ((-3.25, 2.83), (-3.77, 3.06), (0.0, 2.5)):
        g_mat = mod._pow_norm_series(cs_d, gam, 11)
        r_vec = mod._parseval_radius_l2(g_mat, 6)
        for u_val in (4.0, 6.0):
            pred, kap = mod._eval_d_and_kappa(cs_d, g_mat, r_vec, gam, f_sc, 6, 10, u_val)
            for idx in range(len(dev)):
                cd = cs_d[idx]
                sq = 0.0
                for m in range(11):
                    if cd[m] == 0.0:
                        continue
                    cp = cd.copy()
                    cm = cd.copy()
                    cp[m] *= 1.0 + h_fd
                    cm[m] *= 1.0 - h_fd
                    vp = mod._eval_d_single(cp, gam, f_sc, 6, 10, u_val)
                    vm = mod._eval_d_single(cm, gam, f_sc, 6, 10, u_val)
                    deriv = (math.log(vp) - math.log(vm)) / (2.0 * h_fd)
                    sq += deriv * deriv
                max_kd_err = max(max_kd_err, abs(float(kap[idx]) - math.sqrt(sq)))

    cs_q = np.array([x["coeff"]["q"] for x in dev], dtype=float)
    max_kq_err = 0.0
    for al, a_sc in ((0.44, 1.05), (0.35, 1.25)):
        for u_val in (4.0, 6.0):
            pred, kap = mod._eval_q_and_kappa(cs_q, al, a_sc, 2, u_val)
            for idx in range(len(dev)):
                cq = cs_q[idx]
                sq = 0.0
                for m in range(3):
                    if cq[m] == 0.0:
                        continue
                    cp = cq.copy()
                    cm = cq.copy()
                    cp[m] *= 1.0 + h_fd
                    cm[m] *= 1.0 - h_fd
                    vp = mod._eval_q_single(cp, al, a_sc, 2, u_val)
                    vm = mod._eval_q_single(cm, al, a_sc, 2, u_val)
                    deriv = (math.log(vp) - math.log(vm)) / (2.0 * h_fd)
                    sq += deriv * deriv
                max_kq_err = max(max_kq_err, abs(float(kap[idx]) - math.sqrt(sq)))

    check(max_kd_err < 1e-7, f"Channel d analytic kappa FD error too large: {max_kd_err}")
    check(max_kq_err < 1e-7, f"Channel q analytic kappa FD error too large: {max_kq_err}")
    print(
        f"  OK analytic kappa vs central FD (h=1e-6): "
        f"d max_err={max_kd_err:.2e}, q max_err={max_kq_err:.2e}"
    )


def refined_train_d(mod, instances):
    """Independent refined grid (81x64) + tight Nelder-Mead check for channel d."""
    cs = np.array([x["coeff"]["d"] for x in instances], dtype=float)
    ex6 = np.array([x["exact"]["6"]["d"] for x in instances], dtype=float)
    ex4 = np.array([x["exact"]["4"]["d"] for x in instances], dtype=float)
    g_lo, g_hi = -10.0, 0.0
    lf_lo, lf_hi = math.log(0.05), math.log(mod.F_MAX_D)

    def eval_gr(g_2d, r_vec, gam, f_sc):
        p6, k6 = mod._eval_d_and_kappa(cs, g_2d, r_vec, gam, f_sc, 6, 10, 6.0)
        p4, k4 = mod._eval_d_and_kappa(cs, g_2d, r_vec, gam, f_sc, 6, 10, 4.0)
        ok6 = np.isfinite(p6) & (p6 > 0.0)
        ok4 = np.isfinite(p4) & (p4 > 0.0)
        b6 = np.where(ok6, np.abs(np.log(np.where(ok6, p6 / ex6, 1.0))), 5.0)
        b4 = np.where(ok4, np.abs(np.log(np.where(ok4, p4 / ex4, 1.0))), 5.0)
        e6 = np.where(ok6, np.hypot(b6, mod.SIGMA_NOISE * k6), 5.0)
        e4 = np.where(ok4, np.hypot(b4, mod.SIGMA_NOISE * k4), 5.0)
        return float(e6.max() + e4.max())

    lf_grid = np.linspace(lf_lo, lf_hi, 64)
    best = (1e18, 0.0, 0.0)
    for gv in np.linspace(g_lo, g_hi, 81):
        g_2d = mod._pow_norm_series(cs, float(gv), 11)
        r_vec = mod._parseval_radius_l2(g_2d, 6)
        for lf in lf_grid:
            lv = eval_gr(g_2d, r_vec, float(gv), math.exp(float(lf)))
            if lv < best[0]:
                best = (lv, float(gv), float(lf))

    def obj(u):
        gc = max(g_lo, min(g_hi, float(u[0])))
        lfc = max(lf_lo, min(lf_hi, float(u[1])))
        pen = 100.0 * ((float(u[0]) - gc) ** 2 + (float(u[1]) - lfc) ** 2)
        g_2d = mod._pow_norm_series(cs, gc, 11)
        r_vec = mod._parseval_radius_l2(g_2d, 6)
        return eval_gr(g_2d, r_vec, gc, math.exp(lfc)) + pen

    res = minimize(
        obj,
        [best[1], best[2]],
        method="Nelder-Mead",
        options={"xatol": 1e-6, "fatol": 1e-7, "maxiter": 400},
    )
    return float(res.x[0]), math.exp(float(res.x[1]))


def refined_train_q(mod, instances):
    """Independent refined grid (81x81) + tight Nelder-Mead check for channel q."""
    cs = np.array([x["coeff"]["q"] for x in instances], dtype=float)
    ex6 = np.array([x["exact"]["6"]["q"] for x in instances], dtype=float)
    ex4 = np.array([x["exact"]["4"]["q"] for x in instances], dtype=float)
    al_lo, al_hi = 0.0, 10.0
    la_lo, la_hi = math.log(0.05), math.log(100.0)

    def obj_box(al, la):
        a_sc = math.exp(la)
        p6, k6 = mod._eval_q_and_kappa(cs, al, a_sc, 2, 6.0)
        p4, k4 = mod._eval_q_and_kappa(cs, al, a_sc, 2, 4.0)
        ok6 = np.isfinite(p6) & (p6 > 0.0)
        ok4 = np.isfinite(p4) & (p4 > 0.0)
        b6 = np.where(ok6, np.abs(np.log(np.where(ok6, p6 / ex6, 1.0))), 5.0)
        b4 = np.where(ok4, np.abs(np.log(np.where(ok4, p4 / ex4, 1.0))), 5.0)
        e6 = np.where(ok6, np.hypot(b6, mod.SIGMA_NOISE * k6), 5.0)
        e4 = np.where(ok4, np.hypot(b4, mod.SIGMA_NOISE * k4), 5.0)
        return float(e6.max() + e4.max())

    best = (1e18, 0.0, 0.0)
    for al in np.linspace(al_lo, al_hi, 81):
        for la in np.linspace(la_lo, la_hi, 81):
            lv = obj_box(float(al), float(la))
            if lv < best[0]:
                best = (lv, float(al), float(la))

    def obj(u):
        alc = max(al_lo, min(al_hi, float(u[0])))
        lac = max(la_lo, min(la_hi, float(u[1])))
        pen = 100.0 * ((float(u[0]) - alc) ** 2 + (float(u[1]) - lac) ** 2)
        return obj_box(alc, lac) + pen

    res = minimize(
        obj,
        [best[1], best[2]],
        method="Nelder-Mead",
        options={"xatol": 1e-6, "fatol": 1e-7, "maxiter": 400},
    )
    return float(res.x[0]), math.exp(float(res.x[1]))


def eval_errors(rule, data, u_val=6.0, factors=None):
    out = np.full((len(data), 2), np.inf, dtype=float)
    u_key = str(int(u_val))
    for i, inst in enumerate(data):
        if factors is None:
            coeff = {k: np.asarray(v, dtype=float) for k, v in inst["coeff"].items()}
        else:
            coeff = {k: np.asarray(v, dtype=float) * factors[k] for k, v in inst["coeff"].items()}
        for j, ch in enumerate(("d", "q")):
            y = rule(coeff, ch, u_val)
            if math.isfinite(y):
                out[i, j] = abs(y / inst["exact"][u_key][ch] - 1.0)
    return out


def score_direction(rule, data, u_val=6.0, with_noise=True):
    both = eval_errors(rule, data, u_val=u_val)
    emax = both.max(axis=1)
    n_both = int(np.sum(emax <= 0.20))
    n_d = int(np.sum(both[:, 0] <= 0.20))
    n_q = int(np.sum(both[:, 1] <= 0.20))
    n_3pct = int(np.sum(emax <= 0.03))
    med = float(np.median(emax))
    worst = float(np.max(emax))
    noise_pct = None
    if with_noise:
        rng = np.random.default_rng(6)
        hits = []
        for _ in range(100):
            fac = {k: 1.0 + 0.01 * rng.normal(size=11) for k in ("mu", "s", "d", "q")}
            hits.append(eval_errors(rule, data, u_val=u_val, factors=fac).max(axis=1) <= 0.20)
        noise_pct = float(np.mean(hits))
    return dict(
        total=len(data),
        both=n_both,
        d=n_d,
        q=n_q,
        p3=n_3pct,
        med=med,
        worst=worst,
        noise=noise_pct,
    )


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: python3 verify.py (takes no arguments)\n")
        sys.exit(2)

    check_files_and_ast()
    mod = load_rule_module()

    dev = json.loads((BASE_DIR / "dev.json").read_text(encoding="utf-8"))
    fresh = json.loads((BASE_DIR / "fresh.json").read_text(encoding="utf-8"))
    aniso = json.loads((BASE_DIR / "aniso.json").read_text(encoding="utf-8"))

    check_algebraic_identities(mod, dev)

    print("[3/4] Calibrating on single clusters, checking interiority, refinement, and c_1 continuity...")
    dev_rect_raw = [x for x in dev if x["geom"] == "rect"]
    dev_tilt_raw = [x for x in dev if x["geom"] == "tilt"]
    train_rect = [{"coeff": x["coeff"], "exact": x["exact"]} for x in dev_rect_raw]
    train_tilt = [{"coeff": x["coeff"], "exact": x["exact"]} for x in dev_tilt_raw]

    rule_r = mod.train(train_rect)
    rule_t = mod.train(train_tilt)
    gd_r, fd_r = rule_r.fitted["d"]
    aq_r, sq_r = rule_r.fitted["q"]
    gd_t, fd_t = rule_t.fitted["d"]
    aq_t, sq_t = rule_t.fitted["q"]
    print(f"  train(dev_rect): d=(gamma={gd_r:.6f}, f={fd_r:.6f}), q=(alpha={aq_r:.6f}, a={sq_r:.6f})")
    print(f"  train(dev_tilt): d=(gamma={gd_t:.6f}, f={fd_t:.6f}), q=(alpha={aq_t:.6f}, a={sq_t:.6f})")

    for label, gd, fd, aq, sq in (
        ("dev_rect", gd_r, fd_r, aq_r, sq_r),
        ("dev_tilt", gd_t, fd_t, aq_t, sq_t),
    ):
        check(-10.0 < gd < 0.0, f"{label} gamma not strictly interior: {gd}")
        check(0.05 < fd < 4.0, f"{label} f_scale not strictly interior: {fd}")
        check(0.0 < aq < 10.0, f"{label} alpha not strictly interior: {aq}")
        check(0.05 < sq < 100.0, f"{label} a_scale not strictly interior: {sq}")
    print("  OK all learned parameters lie strictly in the interior of the search boxes")

    # Refined optimization grid + tolerance insensitivity check
    rgd_r, rfd_r = refined_train_d(mod, train_rect)
    rgd_t, rfd_t = refined_train_d(mod, train_tilt)
    raq_r, rsq_r = refined_train_q(mod, train_rect)
    raq_t, rsq_t = refined_train_q(mod, train_tilt)
    max_ref_shift = max(
        abs(rgd_r - gd_r),
        abs(rfd_r - fd_r),
        abs(rgd_t - gd_t),
        abs(rfd_t - fd_t),
        abs(raq_r - aq_r),
        abs(rsq_r - sq_r),
        abs(raq_t - aq_t),
        abs(rsq_t - sq_t),
    )
    check(max_ref_shift < 1e-3, f"Refined optimization shifted parameters by {max_ref_shift}")
    print(f"  OK refined-grid/tight-tolerance stability: max parameter shift = {max_ref_shift:.2e}")

    # Continuity at c_1 = 0 (anti-fingerprinting check on dev_tilt channel d)
    base_d_tilt = np.array([rule_r(x["coeff"], "d", 6.0) for x in dev_tilt_raw], dtype=float)
    eps_jump = 0.0
    pert_summary = []
    for delta in (-0.05, -0.02, -1e-6, 1e-6, 0.02, 0.05):
        hits_p = 0
        max_rel_d = 0.0
        for idx, inst in enumerate(dev_tilt_raw):
            cd = np.asarray(inst["coeff"]["d"], dtype=float).copy()
            cd[1] = delta * cd[0]
            y = rule_r({"d": cd}, "d", 6.0)
            rel_diff = abs(y - base_d_tilt[idx]) / abs(base_d_tilt[idx])
            max_rel_d = max(max_rel_d, rel_diff)
            if abs(y / inst["exact"]["6"]["d"] - 1.0) <= 0.20:
                hits_p += 1
        if abs(delta) == 1e-6:
            eps_jump = max(eps_jump, max_rel_d)
        else:
            pert_summary.append(f"dc1={delta:+.2f}*c0:{hits_p}/27(max_shift={max_rel_d:.3f})")
    check(eps_jump < 1e-4, f"Discontinuity detected near c_1 = 0: {eps_jump}")
    print(f"  OK c_1=0 continuity (dc1=+-1e-6*c0 max_rel={eps_jump:.2e}); " + ", ".join(pert_summary))

    # Channel q 15-subsample stability (18/27 random subsets of dev clusters)
    rng_s = np.random.default_rng(2026)
    aniso_tilt_raw = [x for x in aniso if x["geom"] == "tilt"]
    sub_rt, sub_tr, sub_an = [], [], []
    for _ in range(15):
        sr = [train_rect[int(i)] for i in rng_s.choice(27, 18, replace=False)]
        st = [train_tilt[int(i)] for i in rng_s.choice(27, 18, replace=False)]
        al_sr, a_sr = mod._train_q(sr, mod.ORDER_Q)
        al_st, a_st = mod._train_q(st, mod.ORDER_Q)
        sub_rt.append(
            sum(
                abs(mod._eval_q_single(x["coeff"]["q"], al_sr, a_sr, 2, 6.0) / x["exact"]["6"]["q"] - 1.0) <= 0.20
                for x in dev_tilt_raw
            )
        )
        sub_tr.append(
            sum(
                abs(mod._eval_q_single(x["coeff"]["q"], al_st, a_st, 2, 6.0) / x["exact"]["6"]["q"] - 1.0) <= 0.20
                for x in dev_rect_raw
            )
        )
        sub_an.append(
            sum(
                abs(mod._eval_q_single(x["coeff"]["q"], al_sr, a_sr, 2, 6.0) / x["exact"]["6"]["q"] - 1.0) <= 0.20
                for x in aniso_tilt_raw
            )
        )
    check(min(sub_rt) >= 24 and min(sub_tr) >= 25 and min(sub_an) >= 11, "Subsample stability check failed")
    print(
        f"  OK q 15-subsample (18/27) stability: dev r->t min={min(sub_rt)}/27, "
        f"dev t->r min={min(sub_tr)}/27, aniso r->t min={min(sub_an)}/12"
    )

    print("[4/4] Running official cross-cluster transfer benchmarks (U = 6 with 1% noise, and U = 4)...")
    suites = [
        ("dev", dev, (25, 25, 25, 0.85), (27, 27, 27, 0.95)),
        ("fresh", fresh, (12, 12, 12, 0.95), (12, 12, 12, 0.95)),
        ("aniso", aniso, (11, 12, 11, 0.90), (12, 12, 12, 0.95)),
    ]
    for name, dataset, exp_rt, exp_tr in suites:
        grp_t = [x for x in dataset if x["geom"] == "tilt"]
        grp_r = [x for x in dataset if x["geom"] == "rect"]
        for dir_lbl, r_fn, grp, exp in (
            ("rect -> tilt", rule_r, grp_t, exp_rt),
            ("tilt -> rect", rule_t, grp_r, exp_tr),
        ):
            s6 = score_direction(r_fn, grp, u_val=6.0, with_noise=True)
            s4 = score_direction(r_fn, grp, u_val=4.0, with_noise=False)
            print(
                f"  {name:5s} {dir_lbl} U=6: {s6['both']:2d}/{s6['total']} "
                f"(d {s6['d']:2d}, q {s6['q']:2d})  <=3%:{s6['p3']:2d}  "
                f"med={s6['med']:.4f}  worst={s6['worst']:.4f}  1%noise={s6['noise']*100:5.1f}%  | "
                f"U=4: {s4['both']:2d}/{s4['total']} (worst={s4['worst']:.4f})"
            )
            check(s6["both"] == exp[0], f"{name} {dir_lbl}: both={s6['both']} != {exp[0]}")
            check(s6["d"] == exp[1], f"{name} {dir_lbl}: d={s6['d']} != {exp[1]}")
            check(s6["q"] == exp[2], f"{name} {dir_lbl}: q={s6['q']} != {exp[2]}")
            check(s6["noise"] >= exp[3], f"{name} {dir_lbl}: 1%noise={s6['noise']:.4f} < {exp[3]}")
            if name in ("fresh", "aniso"):
                check(s4["both"] == s4["total"], f"{name} {dir_lbl} U=4: {s4['both']}/{s4['total']}")

    print("VERIFIED")


if __name__ == "__main__":
    main()
