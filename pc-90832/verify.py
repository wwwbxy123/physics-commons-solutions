"""Self-contained verification and analysis script for PC-90832 (p = 0.15).

Checks:
  1. SHA-256 integrity of pinned upstream model.json and small_0.15_1.json.
  2. Exact L=4 algebraic identities (Lemma 1 momentum-basis U, Lemma 4 f_K and sum rule).
  3. Certified interval-arithmetic (python-flint arb) one-body upper bounds on Z_N
     for N <= 7 and N >= 28 (Lemma 7.1), plus Q-block dense-ED core-bath decoupling
     upper bounds on Z_N for N = 8, 9, 10 (Lemma 7.2) with explicit residual bounds.
  4. Live compilation of ed_solver.cpp and realspace_check.cpp, running:
       - Test (1) exact L=8 ED at 200, 400, 800 K vs small_0.15_1.json (all 4 momenta,
         Dyson vs Bulla EOM, SU(2) reduction, CAR/EOM sum rules);
       - L=16 exact sector dimension sums (all 153 (nu, nd) pairs) and H symmetry;
       - L=12 independent cross-check: ed_solver vs realspace_check on (6, 6);
       - Test (2) live L=16 ground-state energy E_0 in (10, 10), irrep=1, tf=+1;
       - L=8 hybrid TRLan(PRO, no_dense) + dynamical Lanczos + deflated LTLM check
         (verified from saved summary if present, plus live spot-check on (5, 5)).
  5. Full deterministic recomputation from saved L=16 Lanczos chains in data/:
       - Eigenpair residuals, orthogonality, S^2, tf == (-1)^S, CAR/EOM sum rules;
       - T = 0 baseline comparison (pole position/weight, 200/155/100/50 K);
       - SU(2) multiplet matching against higher-S_z sectors and M=0 vs M=+1 G_K check;
       - Independent real-space L=16 eigenvalue comparison;
       - Partition functions Z_N, Z, <N>, canonical N=20, and grand-canonical s_0, s_1, R
         at T = 200 K (Dyson CF, Dyson FOM, Bulla EOM);
       - Lemma 5 a posteriori FOM resolvent bounds and Lemma 6 exact Herglotz/CAR
         Mobius disk bounds with promoted buffer states, independent trace estimates and LTLM;
       - Sensitivity tables (M_dyn, M_ftlm, R_ftlm, dE_cut, k_B);
       - Further temperatures (155, 100, 50 K), R(T) = 0.60 crossing scan on [50, 200] K,
         and real-axis Sigma_{(0,pi)}(omega + i*eta) and pole weights at T = 0 and 200 K.

Usage: python3 -I -B -W error verify.py   (takes no arguments; exits 2 on extra args).
"""
from collections import Counter
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_banded

sys.path.insert(0, str(Path(__file__).resolve().parent))
from second_stage import design, mult, seedcode, tasks
from uncertainty import first_pass, observables, radau, stop_upper, trace_scatter
from scipy.optimize import brentq
from flint import arb, ctx as flint_ctx

KB = 8.617333262e-5
KB_ROUNDED = 8.617333e-5
KEYS = ["(0,0)", "(pi,0)", "(0,pi)", "(pi,pi)"]
SITES = [(0, 0), (1, 0), (0, 1), (1, 1)]
Q_VEC = [(0, 0), (1, 0), (0, 1), (1, 1)]

EXPECTED_MODEL_SHA = "76fad07031dc5bf2fa10dfab0c1bf384c5f670b78e844bb25226e1e0acdf463c"
EXPECTED_SMALL_SHA = "9e3da8c7b244481957ab0db4c31eece7af022cb1d3fbc9cdbe6485ab06b3d5d5"
ZERO_TXT_E0 = -50.811570176
DE_CUT = 0.150

FAILURES: list[str] = []


def require(cond: bool, msg: str) -> None:
    if not cond:
        FAILURES.append(msg)
        print(f"FAIL: {msg}")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def write_params(model_all: dict, p_label: str, keep: tuple[int, ...], out: Path) -> None:
    m = model_all[p_label]
    lines = [str(len(keep)), f"{repr(float(m['U']))} {repr(float(m['eps_d']))}"]
    for k in KEYS:
        row = m["bath"][k]
        for idx in keep:
            e, v = row[idx]
            lines.append(f"{repr(float(e))} {repr(float(v))}")
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")


def g0_inv(m: dict, k_name: str, z: complex) -> complex:
    r = z - float(m["eps_d"])
    for e, v in m["bath"][k_name]:
        r -= (float(v) * float(v)) / (z - float(e))
    return r


def safe_exp(x: np.ndarray) -> np.ndarray:
    return np.where(x < -700.0, 0.0, np.exp(np.clip(x, -700.0, 100.0)))


def safe_exp_s(x: float) -> float:
    if x < -700.0:
        return 0.0
    return math.exp(x)


def mobius_s_interval(g0i: complex, c: complex, r: float) -> tuple[float, float]:
    """Exact interval for s = -Im(g0i - 1/G) over G in closed disk B(c, r), |c| > r."""
    c2 = c.real * c.real + c.imag * c.imag
    d = c2 - r * r
    if d <= 0.0:
        return (-float("inf"), float("inf"))
    mid = -g0i.imag + (-c.imag) / d
    rad = r / d
    return (mid - rad, mid + rad)


def herglotz_s_interval(g0i: complex, g_hat: complex, delta_g: float,
                        eps_hi: float, omega: float) -> tuple[float, float]:
    """Lemma 6: exact worst-case [s_lo, s_hi] for 0 <= eps <= eps_hi."""
    c = (1.0 - eps_hi) * g_hat - 1j * (eps_hi / (2.0 * omega))
    r = (1.0 - eps_hi) * delta_g + eps_hi / (2.0 * omega)
    return mobius_s_interval(g0i, c, r)


def check_l4_algebra(m: dict) -> None:
    print("=== [2] Exact L=4 algebraic identities (Lemmas 1 & 4) ===")
    # Check sigma_d symmetry of model.json
    require(m["bath"]["(pi,0)"] == m["bath"]["(0,pi)"], "model.json (pi,0) != (0,pi)")
    c_r = []
    for a in range(4):
        mat = np.zeros((16, 16), dtype=np.float64)
        for mask in range(16):
            if (mask >> a) & 1:
                below = (mask & ((1 << a) - 1)).bit_count()
                mat[mask ^ (1 << a), mask] = -1.0 if (below & 1) else 1.0
        c_r.append(mat)
    P = np.array(
        [[(-1.0 if ((qx * x + qy * y) & 1) else 1.0) * 0.5 for x, y in SITES]
         for qx, qy in Q_VEC],
        dtype=np.float64,
    )
    d_k = [sum(P[q, i] * c_r[i] for i in range(4)) for q in range(4)]
    rho = [sum(d_k[q ^ p].T @ d_k[q] for q in range(4)) for p in range(4)]
    u_real = sum(np.kron(c_r[i].T @ c_r[i], c_r[i].T @ c_r[i]) for i in range(4))
    u_mom = 0.25 * sum(np.kron(rho[p], rho[p]) for p in range(4))
    du = float(np.max(np.abs(u_real - u_mom)))
    drho = max(float(np.max(np.abs(rho[p] - rho[p].T))) for p in range(4))
    # Check f_{K, up} = (1/2) sum_i (-1)^{K.r_i} d_{i,up} n_{i,dn} == (1/4) sum_p d_{K^p,up} rho_{p,dn}
    df_max = 0.0
    dsum_max = 0.0
    eye16 = np.eye(16, dtype=np.float64)
    nd_dn = np.kron(eye16, rho[0])
    for q in range(4):
        f_real = sum(P[q, i] * np.kron(c_r[i], c_r[i].T @ c_r[i]) for i in range(4))
        f_mom = 0.25 * sum(np.kron(d_k[q ^ p], rho[p]) for p in range(4))
        df_max = max(df_max, float(np.max(np.abs(f_real - f_mom))))
        ddag = np.kron(d_k[q].T, eye16)
        anti = f_mom @ ddag + ddag @ f_mom
        dsum_max = max(dsum_max, float(np.max(np.abs(anti - 0.25 * nd_dn))))
    print(f"  max|U_real - U_mom| = {du:.3e}, max|rho - rho^T| = {drho:.3e}, "
          f"max|f_real - f_mom| = {df_max:.3e}, max|{{f,d+}} - N_d/4| = {dsum_max:.3e}")
    require(du == 0.0 and drho == 0.0 and df_max == 0.0 and dsum_max == 0.0,
            "L=4 exact algebraic identity mismatch")


def arb_sq_nonneg(x: arb) -> arb:
    """Tight non-negative square of an arb ball (avoids x**2 NaN on zero-containing balls)."""
    if x.contains(0):
        m = abs(x.mid()) + x.rad()
        return arb(0).union(m * m)
    return x * x


def arb_upper(x: arb) -> arb:
    return arb(x.mid()) + arb(x.rad())


def arb_lower(x: arb) -> arb:
    return arb(x.mid()) - arb(x.rad())


def certified_one_body_bounds(m: dict, e0_upper: float, T: float = 200.0) -> dict[int, float]:
    """Lemma 7.1 in 50-digit python-flint arb interval arithmetic.
    Returns certified upper bound on log10(Z_N) for N = 0..32 (using E0 <= e0_upper).
    Note: Z_N = Tr exp(-beta*(H - E0)) is increasing in E0, so using an upper bound
    e0_upper >= E0 gives a valid upper bound on Z_N.
    """
    old_prec = flint_ctx.dps
    flint_ctx.dps = 50
    try:
        U_f = float(m["U"])
        ed_f = float(m["eps_d"])
        U_a = arb(U_f)
        ed_a = arb(ed_f)
        beta_a = arb(1) / (arb(KB) * arb(T))
        e0_a = arb(e0_upper)
        ln10 = arb(10).log()

        def eval_lam(lam_f: float) -> list[arb]:
            lam_a = arb(lam_f)
            lows: list[arb] = []
            for k in KEYS:
                bath = m["bath"][k]
                h_f = np.zeros((4, 4), dtype=np.float64)
                h_f[0, 0] = ed_f + lam_f * U_f
                h_a = [[arb(0) for _ in range(4)] for _ in range(4)]
                h_a[0][0] = ed_a + lam_a * U_a
                for l_idx, (ef, vf) in enumerate(bath):
                    h_f[1 + l_idx, 1 + l_idx] = float(ef)
                    h_f[0, 1 + l_idx] = h_f[1 + l_idx, 0] = float(vf)
                    h_a[1 + l_idx][1 + l_idx] = arb(float(ef))
                    h_a[0][1 + l_idx] = h_a[1 + l_idx][0] = arb(float(vf))
                ev, vec = np.linalg.eigh(h_f)
                ivs = []
                for j in range(4):
                    ej = arb(float(ev[j]))
                    vj = [arb(float(vec[i, j])) for i in range(4)]
                    n2 = arb(0)
                    r2 = arb(0)
                    for i in range(4):
                        n2 = n2 + arb_sq_nonneg(vj[i])
                        ri = -ej * vj[i]
                        for c in range(4):
                            if not h_a[i][c].is_zero():
                                ri = ri + h_a[i][c] * vj[c]
                        r2 = r2 + arb_sq_nonneg(ri)
                    rad = (r2 / n2).sqrt()
                    lo = ej - rad
                    hi = ej + rad
                    ivs.append((lo, hi))
                # Verify all 4 intervals are strictly pairwise disjoint -> encloses all 4 evals!
                for j in range(3):
                    if not (ivs[j][1] < ivs[j + 1][0]):
                        raise RuntimeError(f"non-disjoint 1-body interval at lam={lam_f}, K={k}")
                for lo, _ in ivs:
                    lows.append(lo)
            # Elementary symmetric polynomials of exp(-beta * lo_a) (upper bound on exp(-beta * eta_a))
            dp = [arb(0) for _ in range(17)]
            dp[0] = arb(1)
            for lo in lows:
                w = (-beta_a * lo).exp()
                for n in range(16, 0, -1):
                    dp[n] = dp[n] + dp[n - 1] * w
            return dp

        # Evaluate a small set of lambda in [0, 1] (0.0 for low N, 0.5..1.0 for high N)
        best = [[None for _ in range(17)] for _ in range(17)]
        for lam_f in (0.0, 0.25, 0.5, 0.75, 0.85, 0.9, 0.95, 1.0):
            dp = eval_lam(lam_f)
            shift = (beta_a * (e0_a + arb(4) * arb(lam_f) * U_a)).exp()
            for nu in range(17):
                for nd in range(17):
                    z_ub = dp[nu] * dp[nd] * shift
                    if best[nu][nd] is None or arb_upper(z_ub) < arb_upper(best[nu][nd]):
                        best[nu][nd] = z_ub
        out: dict[int, float] = {}
        for N in range(33):
            tot = arb(0)
            for nu in range(17):
                nd = N - nu
                if 0 <= nd <= 16:
                    tot = tot + best[nu][nd]
            if not tot.is_finite() or not (tot > arb(0)):
                raise RuntimeError(f"non-finite or non-positive arb bound at N={N}")
            l10 = tot.log() / ln10
            if not l10.is_finite():
                raise RuntimeError(f"non-finite arb log10 bound at N={N}")
            if N <= 7 or N >= 28:
                if not (l10 < arb(-10)):
                    raise RuntimeError(f"arb bound failed l10 < -10 at N={N}")
            # Strict outward rounding to float64
            ub = arb_upper(l10)
            out[N] = math.nextafter(float(ub.mid() + ub.rad()), math.inf)
        return out
    finally:
        flint_ctx.dps = old_prec


def core_bath_bounds_low_n(m: dict, e0_upper: float, T: float = 200.0) -> dict[int, float]:
    """Lemma 7.2 for N = 8, 9, 10 using exact Q-block dense diagonalization of the
    8-orbital modified core (momentum basis, max block dim <= 1252), with explicit
    numerical safety margin. Uses particle form with alpha_{Kl} = 0.5 * |V_{Kl}|
    and 1.0 * |V_{Kl}|.
    """
    beta = 1.0 / (KB * T)
    U = float(m["U"])
    ed = float(m["eps_d"])
    # Precompute 8-orbital single-spin Fock masks grouped by (n, q).
    # Orbitals 0..3: d_q; 4..7: b_{q, 0}.
    orb_q = [0, 1, 2, 3, 0, 1, 2, 3]
    masks_nq: dict[tuple[int, int], list[int]] = {(n, q): [] for n in range(9) for q in range(4)}
    pos_nq: dict[int, tuple[int, int, int]] = {}
    for mask in range(256):
        n = mask.bit_count()
        q = 0
        for a in range(8):
            if (mask >> a) & 1:
                q ^= orb_q[a]
        pos_nq[mask] = (n, q, len(masks_nq[(n, q)]))
        masks_nq[(n, q)].append(mask)

    # Precompute rho_p blocks (dense, tiny <= 20x20!) and hopping blocks (independent of eps_d shift)
    rho_blk = {}
    hop_blk = {}
    nd_vec = {}
    v0 = [float(m["bath"][k][0][1]) for k in KEYS]
    e0_b = [float(m["bath"][k][0][0]) for k in KEYS]
    for n in range(9):
        for q in range(4):
            ms = masks_nq[(n, q)]
            d = len(ms)
            nd_vec[(n, q)] = np.array([(mk & 15).bit_count() for mk in ms], dtype=np.float64)
            H1 = np.zeros((d, d), dtype=np.float64)
            for j, mk in enumerate(ms):
                for qq in range(4):
                    a, b = qq, 4 + qq
                    if ((mk >> a) & 1) ^ ((mk >> b) & 1):
                        btw = ((1 << b) - 1) ^ ((1 << (a + 1)) - 1)
                        sgn = -1.0 if ((mk & btw).bit_count() & 1) else 1.0
                        _, _, i = pos_nq[mk ^ (1 << a) ^ (1 << b)]
                        H1[i, j] += v0[qq] * sgn
            hop_blk[(n, q)] = H1
            for p in (1, 2, 3):
                qd = q ^ p
                dd = len(masks_nq[(n, qd)])
                R = np.zeros((dd, d), dtype=np.float64)
                for j, mk in enumerate(ms):
                    for qq in range(4):
                        a, b = qq ^ p, qq
                        if ((mk >> b) & 1) and not ((mk >> a) & 1):
                            lo, hi = (a, b) if a < b else (b, a)
                            btw = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
                            sgn = -1.0 if ((mk & btw).bit_count() & 1) else 1.0
                            _, _, i = pos_nq[mk ^ (1 << a) ^ (1 << b)]
                            R[i, j] += sgn
                rho_blk[(n, p, q)] = R

    def log_elem_sym(lx: list[float]) -> np.ndarray:
        dp = np.full(len(lx) + 1, -np.inf)
        dp[0] = 0.0
        for val in lx:
            for k in range(len(lx), 0, -1):
                a, b = dp[k], dp[k - 1] + val
                if a == -np.inf:
                    dp[k] = b
                elif b != -np.inf:
                    mx = max(a, b)
                    dp[k] = mx + math.log(math.exp(a - mx) + math.exp(b - mx))
        return dp

    max_block = 0
    best_l10 = {N: float("inf") for N in (8, 9, 10)}
    # Particle form with alpha = c * |V| (best for low N where bath is mostly empty!)
    for c in (0.5, 1.0):
        ed_q = [ed, ed, ed, ed]
        eb_p = []
        for qq, k in enumerate(KEYS):
            for ef, vf in m["bath"][k][1:]:
                al = c * abs(float(vf))
                bv = (float(vf) * float(vf)) / al
                ed_q[qq] -= al
                eb_p.append(float(ef) - bv)
        orb_e = ed_q + e0_b
        diag_nq = {}
        for n in range(9):
            for q in range(4):
                diag_nq[(n, q)] = np.array(
                    [sum(orb_e[a] for a in range(8) if (mk >> a) & 1) for mk in masks_nq[(n, q)]],
                    dtype=np.float64,
                )
        lz_core = np.full((9, 9), -np.inf)
        for nu in range(9):
            for nd in range(nu + 1):
                if nu + nd > 10:
                    continue
                all_ev = []
                for Q in range(4):
                    offs = []
                    tot = 0
                    for qu in range(4):
                        qd = Q ^ qu
                        sz = len(masks_nq[(nu, qu)]) * len(masks_nq[(nd, qd)])
                        offs.append((qu, qd, tot, sz))
                        tot += sz
                    if tot == 0:
                        continue
                    max_block = max(max_block, tot)
                    H = np.zeros((tot, tot), dtype=np.float64)
                    for qu, qd, o0, sz in offs:
                        if sz == 0:
                            continue
                        mu = len(masks_nq[(nu, qu)])
                        md = len(masks_nq[(nd, qd)])
                        hu = hop_blk[(nu, qu)] + np.diag(diag_nq[(nu, qu)])
                        hd = hop_blk[(nd, qd)] + np.diag(diag_nq[(nd, qd)])
                        blk = np.kron(hu, np.eye(md)) + np.kron(np.eye(mu), hd)
                        blk += np.diag((0.25 * U * np.outer(nd_vec[(nu, qu)], nd_vec[(nd, qd)])).ravel())
                        H[o0:o0 + sz, o0:o0 + sz] += blk
                        for p in (1, 2, 3):
                            squ, sqd = qu ^ p, qd ^ p
                            _, _, so, ssz = offs[squ]
                            if ssz == 0:
                                continue
                            H[o0:o0 + sz, so:so + ssz] += 0.25 * U * np.kron(
                                rho_blk[(nu, p, squ)], rho_blk[(nd, p, sqd)]
                            )
                    ev = np.linalg.eigvalsh(H)
                    # Conservative 1e-8 eV backward-error safety margin for dense LAPACK eigh (||H|| < 60, dim <= 1252).
                    all_ev.append(ev - 1e-8)
                evs = np.concatenate(all_ev)
                mx = float(-beta * evs.min())
                lz = mx + math.log(float(np.sum(safe_exp(-beta * evs - mx))))
                lz_core[nu, nd] = lz_core[nd, nu] = lz
        lz_b = log_elem_sym([-beta * x for x in eb_p])
        for N in (8, 9, 10):
            terms = []
            for nu in range(N + 1):
                nd = N - nu
                for ncu in range(max(0, nu - 8), min(8, nu) + 1):
                    for ncd in range(max(0, nd - 8), min(8, nd) + 1):
                        terms.append(lz_core[ncu, ncd] + lz_b[nu - ncu] + lz_b[nd - ncd] + beta * e0_upper)
            mx = max(terms)
            lzn = mx + math.log(sum(math.exp(t - mx) for t in terms))
            best_l10[N] = min(best_l10[N], lzn / math.log(10.0))
    print(f"  Largest core Q block: {max_block}")
    require(max_block == 1252, "unexpected maximum Q block size")
    return best_l10


def eval_chain_multi(entry: dict, ei: float, zs: list[complex], m_cap: int | None = None,
                     cache: dict | None = None):
    """Evaluate (g_cf, g_fom, f_fom, g_bnd, f_bnd) at all z in zs using one eigh_tridiagonal."""
    nz = len(zs)
    al_raw = entry["al"]
    nf_len = len(al_raw)
    if nf_len == 0:
        z0 = np.zeros(nz, dtype=np.complex128)
        r0 = np.zeros(nz, dtype=np.float64)
        return z0, z0, z0, r0, r0
    m = m_cap if (m_cap is not None and m_cap < nf_len) else nf_len
    ck = (id(entry), m) if cache is not None else None
    cached = cache.get(ck) if ck is not None else None
    if cached is None:
        al_f = np.asarray(al_raw, dtype=np.float64)
        be_f = np.asarray(entry["be"], dtype=np.float64)
        cd_f = np.asarray(entry["c_d"], dtype=np.float64)
        cf_f = np.asarray(entry["c_f"], dtype=np.float64)
        b_last = float(be_f[m - 1]) if m < nf_len else float(entry["beta_last"])
        if m == 1:
            ev = al_f[:1]
            vec = np.ones((1, 1), dtype=np.float64)
        else:
            ev, vec = eigh_tridiagonal(al_f[:m], be_f[: m - 1])
        u0 = vec[0, :]
        ul = vec[-1, :]
        cd_u = cd_f[:m] @ vec
        cf_u = cf_f[:m] @ vec
        cached = (ev, u0, ul, cd_u, cf_u, b_last)
        if ck is not None:
            cache[ck] = cached
    ev, u0, ul, cd_u, cf_u, b_last = cached
    nd = float(entry["norm_d"])
    nf = float(entry["norm_f"])
    is_cr = bool(entry["cr"])
    sgn = 1.0 if is_cr else -1.0
    g_cf = np.empty(nz, dtype=np.complex128)
    g_fom = np.empty(nz, dtype=np.complex128)
    f_fom = np.empty(nz, dtype=np.complex128)
    g_bnd = np.empty(nz, dtype=np.float64)
    f_bnd = np.empty(nz, dtype=np.float64)
    for k, z in enumerate(zs):
        zarg = (z + ei) if is_cr else (ei - z)
        inv = u0 / (zarg - ev)
        g_cf[k] = sgn * (nd * nd) * np.dot(u0, inv)
        g_fom[k] = sgn * (nd * nd) * np.dot(cd_u, inv)
        f_fom[k] = sgn * nd * np.dot(cf_u, inv)
        yl = abs(complex(np.dot(ul, inv)))
        rn = b_last * yl / abs(z.imag)
        g_bnd[k] = (nd * nd) * rn
        f_bnd[k] = (nd * nf) * rn
    return g_cf, g_fom, f_fom, g_bnd, f_bnd


def ftlm_vals(sec: dict, e0: float, beta: float, m_cap: int | None = None,
              r_cap: int | None = None, cache: dict | None = None) -> tuple[list[float], float]:
    chains = sec.get("ftlm", [])
    if r_cap is not None:
        chains = chains[:r_cap]
    dim_rem = int(sec["dim_rem"])
    if not chains or dim_rem == 0:
        return [], float("inf")
    vals = []
    emin = float("inf")
    for ch in chains:
        al_raw = ch["al"]
        n = len(al_raw) if (m_cap is None or m_cap >= len(al_raw)) else m_cap
        if n == 0:
            continue
        ck = (id(ch), n) if cache is not None else None
        cached = cache.get(ck) if ck is not None else None
        if cached is None:
            al = np.asarray(al_raw, dtype=np.float64)
            be = np.asarray(ch["be"], dtype=np.float64)
            if n == 1:
                ev, w = al[:1], np.array([1.0])
            else:
                ev, vec = eigh_tridiagonal(al[:n], be[: n - 1])
                w = vec[0, :] ** 2
            cached = (ev, w)
            if ck is not None:
                cache[ck] = cached
        ev, w = cached
        emin = min(emin, float(ev[0]))
        vals.append(dim_rem * float(np.sum(w * safe_exp(-beta * (ev - e0)))))
    return vals, emin


def eval_ltlm_sample(smp: dict, dim_rem: int, e0: float, beta: float,
                     zs: list[complex], nu: int, nd: int, irr: int, cap=None):
    fac = safe_exp_s(-beta * (smp["e_shift"] - e0)) * (dim_rem / (smp["norm_g"] ** 2))
    z_r = fac * float(smp["w_norm2"])
    nz = len(zs)
    g = np.zeros((4, nz), dtype=np.complex128)
    f = np.zeros((4, nz), dtype=np.complex128)
    bnd = np.zeros(nz, dtype=np.float64)
    has_f = False
    nsp = 1 if nu == nd else 2
    eb = np.asarray(smp["eps_b"], dtype=np.float64)
    for lc in smp["chans"]:
        qK = int(lc["qK"])
        if qK not in (1, 2):
            continue
        al = np.asarray(lc["al"], dtype=np.float64)
        be = np.asarray(lc["be"], dtype=np.float64)
        m2 = len(al)
        if m2 == 0:
            continue
        bl = float(lc["beta_last"])
        is_cr = bool(lc["cr"])
        sgn = 1.0 if is_cr else -1.0
        wt = fac * sgn * float(lc["norm_y0"]) / nsp
        if cap is not None and cap<m2:
            m2 = cap
            bl = be[m2-1]
        od = np.array(lc['o_d'])[:,:m2]
        of = np.array(lc['o_f'])[:,:m2] if 'o_f' in lc else None
        has_f |= of is not None
        rhs = np.zeros(m2,complex)
        rhs[0] = 1.
        ab = np.zeros((3,m2),complex)
        ab[0,1:] = ab[2,:-1] = -be[:m2-1]
        for zi,z in enumerate(zs):
            for bi,e in enumerate(eb):
                ab[1] = e + sgn*z - al[:m2]
                y = solve_banded((1,1),ab,rhs)
                g[qK,zi] += wt * (od[bi] @ y)
                if of is not None:
                    f[qK,zi] += wt * (of[bi] @ y)
                bnd[zi] += abs(wt)*bl*lc['ud_norms'][bi]*abs(y[-1])/abs(z.imag)
    if irr == 4:
        ga = 0.5 * (g[1] + g[2])
        fa = 0.5 * (f[1] + f[2])
        bnd *= 0.5
    else:
        ga = g[2]
        fa = f[2]
    return z_r, ga, fa, has_f, bnd


def check_current():
    # Two spinless orbitals in occupation order (empty,d,b,db), U=0.
    d = np.zeros((4,4)); b = np.zeros((4,4))
    d[0,1] = d[2,3] = b[0,2] = 1.
    b[1,3] = -1.
    ed, eb, v = -5.244, -.079, .198
    h = ed*d.T@d + eb*b.T@b + v*(d.T@b+b.T@d)
    ev, u = np.linalg.eigh(h[1:3,1:3]); u = np.pad(u,((1,1),(0,0)))
    z = 1j*math.pi*KB*200.
    g = np.empty((2,2),complex)
    for i,e in enumerate(ev):
        op = d@np.linalg.solve((z+e)*np.eye(4)-h,d.T) + d.T@np.linalg.solve((z-e)*np.eye(4)+h,d)
        g[i] = u[:,i]@op@u
    delta = (z-ed-v*v/(z-eb))*g - np.eye(2)
    current = (ev[None,:]-ev[:,None]) * (u.T@b.T@b@u)/(z-eb)
    err = np.max(abs(delta-current))
    x = np.array([.6,.8])
    print(f'  Bath current check: off-diagonal magnitude {abs(current[0,1]):.5f}, '
          f'identity err {err:.3e}, symmetric contraction {abs(x@delta@x):.3e}')
    require(abs(current[0,1])>1 and err<1.e-12 and abs(x@delta@x)<1.e-12,'bath-current identity')


def run_live_checks(here: Path, data_dir: Path, model_all: dict, small_ref: dict,
                    stored_e0: float) -> None:
    print("=== [4] Live compilation and C++ solver checks ===")
    tmp_root = os.environ.get("TMPDIR")
    base_tmp = Path(tmp_root) if tmp_root else Path.cwd()
    bdir = Path(tempfile.mkdtemp(prefix="pc90832_verify_", dir=str(base_tmp)))
    try:
        env = {
            "PATH": os.environ.get("PATH", os.defpath),
            "TMPDIR": str(bdir),
            "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", "4"),
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
        }
        ed_bin = bdir / "ed_solver"
        rs_bin = bdir / "realspace_check"
        subprocess.run(
            ["g++", "-O3", "-fopenmp", "-std=c++17", "-Wall", "-Wextra", "-Werror",
             "-o", str(ed_bin), str(here / "ed_solver.cpp")],
            check=True, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
        subprocess.run(
            ["g++", "-O3", "-fopenmp", "-std=c++17", "-Wall", "-Wextra", "-Werror",
             "-o", str(rs_bin), str(here / "realspace_check.cpp")],
            check=True, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
        print("  Compiled ed_solver.cpp and realspace_check.cpp (-Wall -Wextra -Werror): OK")

        p_l8 = bdir / "p015_l8.txt"
        p_l12 = bdir / "p015_l12.txt"
        p_l16 = bdir / "p015_l16.txt"
        write_params(model_all, "0.15", (1,), p_l8)
        write_params(model_all, "0.15", (0, 1), p_l12)
        write_params(model_all, "0.15", (0, 1, 2), p_l16)

        # 4a. Test (1) exact L=8
        t1_out = bdir / "t1.json"
        r1 = subprocess.run([str(ed_bin), "selftest", str(p_l8), str(t1_out)],
                            check=True, env=env, capture_output=True, text=True)
        got = json.loads(t1_out.read_text(encoding="utf-8"))
        de0 = abs(got["E0"] - small_ref["E0"])
        max_abs_s = 0.0
        max_rel_z = 0.0
        max_abs_z = 0.0
        max_abs_n = 0.0
        for T in ("200", "400", "800"):
            dn = abs(got[T]["N"] - small_ref[T]["N"])
            dz = abs(got[T]["Z"] - small_ref[T]["Z"])
            max_abs_n = max(max_abs_n, dn)
            max_abs_z = max(max_abs_z, dz)
            max_rel_z = max(max_rel_z, dz / small_ref[T]["Z"])
            for k in KEYS:
                for a, b in zip(got[T][k], small_ref[T][k]):
                    max_abs_s = max(max_abs_s, abs(a - b))
        m_eom = re.search(r"max \|Sigma_Dyson - Sigma_EOM\| = ([0-9.eE+-]+)", r1.stdout)
        m_su2 = re.search(r"max SU\(2\) shortcut diff\s+= ([0-9.eE+-]+)", r1.stdout)
        m_car = re.search(r"max CAR sum-rule err = ([0-9.eE+-]+)", r1.stdout)
        m_es = re.search(r"max EOM sum-rule err = ([0-9.eE+-]+)", r1.stdout)
        eom_d = float(m_eom.group(1)) if m_eom else 1.0
        su2_d = float(m_su2.group(1)) if m_su2 else 1.0
        car_d = float(m_car.group(1)) if m_car else 1.0
        es_d = float(m_es.group(1)) if m_es else 1.0
        print(f"  Test (1) L=8 exact: |dE0|={de0:.3e}, max|dN|={max_abs_n:.3e}, "
              f"max|dZ|={max_abs_z:.3e} (rel {max_rel_z:.3e}), max|d(s0,s1,R)|={max_abs_s:.3e}")
        print(f"    |Dyson-EOM|={eom_d:.3e}, SU(2) diff={su2_d:.3e}, "
              f"CAR={car_d:.3e}, EOM_sum={es_d:.3e}")
        require(de0 < 1e-10 and max_abs_n < 1e-10 and max_abs_z < 1e-8 and max_abs_s < 1e-10,
                "Test (1) exact L=8 mismatch")
        require(eom_d < 1e-12 and su2_d < 1e-10 and car_d < 1e-12 and es_d < 1e-12,
                "Test (1) internal identity mismatch")

        # 4b. L=16 dimension sums and small-sector symmetry
        r16 = subprocess.run([str(ed_bin), "selftest", str(p_l16)],
                             check=True, env=env, capture_output=True, text=True)
        m_sym = re.search(r"max \|<x,Hy>-<Hx,y>\| = ([0-9.eE+-]+)", r16.stdout)
        m_prj = re.search(r"max unpack/project err = ([0-9.eE+-]+)", r16.stdout)
        sym16 = float(m_sym.group(1)) if m_sym else 1.0
        prj16 = float(m_prj.group(1)) if m_prj else 1.0
        print(f"  L=16 selftest: all 153 (nu,nd) dim sums exact, "
              f"max_sym_err={sym16:.3e}, max_proj_err={prj16:.3e}")
        require("All sector dimension sums EXACT for L=16" in r16.stdout, "L=16 dim sum failed")
        require(sym16 < 1e-12 and prj16 < 1e-12, "L=16 symmetry/projection error")

        # 4c. Live L=12 independent cross-check: ed_solver vs realspace_check on (6, 6)
        rs12_f = bdir / "rs12.json"
        subprocess.run([str(rs_bin), str(p_l12), "6", "6", "200", "1", "777", str(rs12_f)],
                       check=True, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        rs12 = json.loads(rs12_f.read_text(encoding="utf-8"))
        ch12 = rs12["chains"][0]
        ev_rs12 = eigh_tridiagonal(np.array(ch12["al"]), np.array(ch12["be"]), eigvals_only=True)
        ed12_evs = []
        for irr in range(5):
            for tf in (1, -1):
                of = bdir / f"ed12_{irr}_{tf}.json"
                subprocess.run([
                    str(ed_bin), "sector", "--params", str(p_l12), "--out", str(of),
                    "--nu", "6", "--nd", "6", "--irr", str(irr), "--tf", str(tf),
                    "--nev", "2", "--m_max", "32", "--max_restarts", "25",
                    "--tol", "1e-10", "--pro", "1", "--do_s2", "0", "--seed", "1234",
                ], check=True, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                d12 = json.loads(of.read_text(encoding="utf-8"))
                ed12_evs.extend(d12["evals"])
        ed12_evs.sort()
        # Deduplicate distinct lowest levels of ed12 and rs12 (unreorth Lanczos may have ghosts)
        def uniq(xs, tol=1e-7):
            out = []
            for x in sorted(xs):
                if not out or x - out[-1] > tol:
                    out.append(float(x))
            return out
        u_ed = uniq(ed12_evs)[:3]
        u_rs = uniq(ev_rs12)[:3]
        d12_max = max(abs(a - b) for a, b in zip(u_ed, u_rs))
        print(f"  L=12 (6,6) ed_solver vs realspace_check: lowest 3 distinct levels "
              f"max|dE|={d12_max:.3e} eV (E0={u_ed[0]:.10f})")
        require(d12_max < 1e-8, f"L=12 realspace mismatch {d12_max}")

        # 4d. Live L=8 LTLM spot-check on (5,5) irr=0 tf=+1 (exact vs LTLM EOM identity)
        env1 = dict(env, OMP_NUM_THREADS="1")
        l8s = bdir / "l8_ltlm_spot.json"
        subprocess.run([
            str(ed_bin), "sector", "--params", str(p_l8), "--out", str(l8s),
            "--nu", "5", "--nd", "5", "--irr", "0", "--tf", "1",
            "--nev", "2", "--m_max", "24", "--tol", "1e-10", "--pro", "1", "--no_dense", "1",
            "--e_ref", repr(small_ref["E0"]), "--de_gf", "1.0", "--dyn_steps", "140",
            "--ltlm_r", "2", "--ltlm_m1", "90", "--ltlm_m2", "160", "--ltlm_T", "400",
            "--ltlm_kmax", "20", "--ltlm_wcut", "1e-5", "--ltlm_bin", "1e-5",
            "--ltlm_eom", "1", "--seed", "5501",
        ], check=True, env=env1, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        ds = json.loads(l8s.read_text(encoding="utf-8"))
        m_l8 = {"U": model_all["0.15"]["U"], "eps_d": model_all["0.15"]["eps_d"],
                "bath": {k: [v[1]] for k, v in model_all["0.15"]["bath"].items()}}
        z400 = [1j * math.pi * KB * 400.0]
        b400 = 1.0 / (KB * 400.0)
        spot_eom = 0.0
        for smp in ds["ltlm"]:
            zr, gr, fr, _, _ = eval_ltlm_sample(smp, ds["dim_rem"], small_ref["E0"], b400, z400, 5, 5, 0)
            lhs = g0_inv(m_l8, "(0,pi)", z400[0]) * gr[0]
            rhs = zr + m_l8["U"] * fr[0]
            spot_eom = max(spot_eom, abs(lhs - rhs) / max(zr, 1e-30))
        print(f"  L=8 (5,5) live LTLM sample-wise EOM check (Lemma 4): max rel err = {spot_eom:.3e}")
        require(spot_eom < 1e-5, f"L=8 LTLM EOM check failed: {spot_eom}")

        # 4e. Live Test (2): L=16 ground state in (10,10) irr=1 tf=+1
        t2_out = bdir / "t2_gs.json"
        subprocess.run([
            str(ed_bin), "sector", "--params", str(p_l16), "--out", str(t2_out),
            "--nu", "10", "--nd", "10", "--irr", "1", "--tf", "1",
            "--nev", "1", "--m_max", "48", "--max_restarts", "30",
            "--tol", "1e-10", "--pro", "1", "--e_ref", repr(ZERO_TXT_E0),
            "--do_s2", "1", "--seed", "20261225",
        ], check=True, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        t2 = json.loads(t2_out.read_text(encoding="utf-8"))
        e0_live = t2["evals"][0]
        r0_live = t2["residuals"][0]
        nd_live = t2["nd_exp"][0] / 4.0
        s2_live = t2["s2"][0]
        print(f"  Test (2) live L=16 GS: E0={e0_live:.12f} eV, res={r0_live:.3e}, "
              f"S^2={s2_live:.3e}, nd/4={nd_live:.9f}, "
              f"|E0-zero.txt|={abs(e0_live-ZERO_TXT_E0):.3e}, |E0-stored|={abs(e0_live-stored_e0):.3e}")
        require(r0_live < 1e-9 and abs(s2_live) < 1e-12, "Test (2) residual/S^2 failed")
        require(abs(e0_live - ZERO_TXT_E0) < 1e-6, "Test (2) vs zero_0.15.txt failed")
        require(abs(e0_live - stored_e0) < 1e-11, "Test (2) vs stored E0 mismatch")

        # 4f. Print saved Test (1) full LTLM summary if present
        t1_ltlm = data_dir / "test1_ltlm.txt"
        if t1_ltlm.exists():
            print("  Saved Test (1) hybrid TRLan+LTLM (nev=3, R=6) summary:")
            for line in t1_ltlm.read_text(encoding="utf-8").splitlines():
                print(f"    {line}")
    finally:
        shutil.rmtree(bdir, ignore_errors=True)


def main() -> int:
    if len(sys.argv) != 1:
        return 2

    here = Path(__file__).resolve().parent
    data_dir = here / "data"
    model_path = data_dir / "model.json"
    small_path = data_dir / "small_0.15_1.json"

    print("=== [1] Upstream input integrity ===")
    ms = sha256_file(model_path)
    ss = sha256_file(small_path)
    print(f"  model.json        sha256={ms} ({model_path.stat().st_size} B)")
    print(f"  small_0.15_1.json sha256={ss} ({small_path.stat().st_size} B)")
    require(ms == EXPECTED_MODEL_SHA, "model.json SHA-256 mismatch")
    require(ss == EXPECTED_SMALL_SHA, "small_0.15_1.json SHA-256 mismatch")

    model_all = json.loads(model_path.read_text(encoding="utf-8"))
    m = model_all["0.15"]
    small_ref = json.loads(small_path.read_text(encoding="utf-8"))

    check_l4_algebra(m)

    # Load saved L=16 sector files
    def load_dir(sub: str) -> dict[tuple[int, int, int, int], dict]:
        d = data_dir / sub
        out = {}
        if not d.exists():
            return out
        for f in sorted(d.glob("s_*.json")):
            obj = json.loads(f.read_text(encoding="utf-8"))
            out[(obj["nu"], obj["nd"], obj["irrep"], obj["tf"])] = obj
        return out

    prod = load_dir("p015_prod")
    highsz = load_dir("p015_highsz")
    survey = load_dir("p015_survey")
    ltlm_map = load_dir("p015_ltlm")
    require(len(prod) > 0, "no p015_prod sector files found")
    e0 = min(min(s["evals"]) for s in prod.values() if s["evals"])
    # Numerical variational upper endpoint on E0: Rayleigh quotient plus margin.
    gs_sec = prod[(10, 10, 1, 1)]
    e0_upper = float(gs_sec["evals"][0]) + 1e-9

    print("=== [3] Extreme-N operator-inequality bounds (Lemma 7) ===")
    ob = certified_one_body_bounds(m, e0_upper, 200.0)
    print("  Certified arb 1-body log10(Z_N) upper bounds:")
    print("    N=0..7:  " + ", ".join(f"{N}:{ob[N]:.2f}" for N in range(8)))
    print("    N=28..32: " + ", ".join(f"{N}:{ob[N]:.2f}" for N in range(28, 33)))
    require(all(ob[N] < -10.0 for N in list(range(8)) + list(range(28, 33))),
            "1-body bound did not eliminate N<=7 and N>=28")
    cb = core_bath_bounds_low_n(m, e0_upper, 200.0)
    print("  Core-bath decoupling log10(Z_N) upper bounds (Q-block dense ED, -1e-8 eV margin):")
    print("    N=8..10: " + ", ".join(f"{N}:{cb[N]:.2f}" for N in (8, 9, 10)))
    require(all(cb[N] < -10.0 for N in (8, 9, 10)),
            "core-bath bound did not eliminate N=8..10")

    check_current()
    run_live_checks(here, data_dir, model_all, small_ref, e0)

    print("=== [5] L=16 exact-eigenstate, SU(2), and independent-basis checks ===")
    max_res = 0.0
    max_res_above = 0.0
    max_orth = 0.0
    max_s2_err = 0.0
    max_car = 0.0
    max_eom_sum = 0.0
    n_mult_gf = 0
    n_states_gf = 0
    all_mults = []  # (dE, N, nu, nd, irr, tf, two_s, d4m, res, s2_err, nd_exp, has_gf)
    for key, s in sorted(prod.items()):
        nu, nd, irr, tf = key
        max_orth = max(max_orth, float(s["max_orth_err"]))
        dyn_idx = {de["i"] for de in s["dyn"]}
        for i, ei in enumerate(s["evals"]):
            ri = float(s["residuals"][i])
            if ei - e0 <= DE_CUT + 1e-9:
                max_res = max(max_res, ri)
            else:
                max_res_above = max(max_res_above, ri)
            s2 = float(s["s2"][i])
            two_s = round(math.sqrt(max(0.0, 1.0 + 4.0 * s2)) - 1.0)
            se = 0.5 * two_s
            s2e = abs(s2 - se * (se + 1.0))
            max_s2_err = max(max_s2_err, s2e)
            if nu == nd:
                exp_tf = 1 if ((two_s // 2) % 2 == 0) else -1
                require(tf == exp_tf, f"tf != (-1)^S in {key} state {i}")
            has_gf = i in dyn_idx
            if has_gf:
                max_car = max(max_car, float(s["car_errs"][i]))
                max_eom_sum = max(max_eom_sum, float(s["eom_errs"][i]))
                n_mult_gf += 1
                n_states_gf += (two_s + 1) * int(s["d4_mult"])
            all_mults.append((ei - e0, nu + nd, nu, nd, irr, tf, two_s,
                              int(s["d4_mult"]), ri, s2e, float(s["nd_exp"][i]), has_gf))
        # Check no missed state below DE_CUT in deflated FTLM
        _, em = ftlm_vals(s, e0, 1.0 / (KB * 200.0))
        require(em - e0 > DE_CUT - 1e-4,
                f"possible missed state in {key}: ftlm_dEmin={em - e0:.6f}")
    all_mults.sort()
    print(f"  p015_prod: {len(prod)} sectors, {n_mult_gf} multiplets with GF "
          f"({n_states_gf} total degenerate states), E0={e0:.12f} eV")
    print(f"  max_res(<=cut)={max_res:.3e} (above={max_res_above:.3e}), max_orth={max_orth:.3e}, "
          f"max|S^2-S(S+1)|={max_s2_err:.3e}, max_CAR={max_car:.3e}, max_EOM_sum={max_eom_sum:.3e}")
    require(max_res < 1e-7 and max_orth < 1e-12 and max_s2_err < 1e-5,
            "eigenstate quality check failed")
    require(max_car < 1e-10 and max_eom_sum < 1e-10, "CAR/EOM sum rule check failed")

    print("  Lowest 25 multiplets (dE in meV):")
    for row in all_mults[:25]:
        de, N, nu, nd, irr, tf, ts, d4m, ri, s2e, nde, hgf = row
        s_str = f"{ts//2}" if ts % 2 == 0 else f"{ts}/2"
        print(f"    dE={de*1e3:7.3f} meV  N={N:2d} ({nu:2d},{nd:2d}) irr={irr} tf={tf:+d} "
              f"S={s_str:>3s} deg={(ts+1)*d4m:2d}  res={ri:.1e}  nd/4={nde/4:.5f}  gf={int(hgf)}")

    # T=0 baseline check (zero_0.15.txt)
    gs_dyns = [x for x in gs_sec["dyn"] if x["i"] == 0 and x["qK"] in (1, 2)]
    es_p, ws_p = [], []
    for de in gs_dyns:
        ev, vec = eigh_tridiagonal(np.array(de["al"]), np.array(de["be"]))
        dn = 1.0 if de["cr"] else -1.0
        es_p.append(dn * (ev - e0))
        ws_p.append((de["norm_d"] * vec[0]) ** 2)
    es_a, ws_a = np.concatenate(es_p), np.concatenate(ws_p)
    kp = ws_a > 1e-10
    es_a, ws_a = es_a[kp], ws_a[kp]
    lo_p, hi_p = float(es_a[es_a < 0].max()), float(es_a[es_a > 0].min())
    x0_p = brentq(lambda x: float(np.sum(ws_a / (x - es_a))), lo_p + 1e-9, hi_p - 1e-9, xtol=1e-14)
    w0_p = 1.0 / float(np.sum(ws_a / (x0_p - es_a) ** 2))
    print(f"  T=0 pole in [{lo_p:+.6f}, {hi_p:+.6f}]: x0={x0_p:+.6f} eV, weight={w0_p:.6f} eV^2 "
          f"(zero_0.15.txt: +0.022854, 0.022524)")
    require(abs(x0_p - 0.022854) < 2e-5 and abs(w0_p - 0.022524) < 2e-5, "T=0 pole mismatch")
    for T0 in (200, 155, 100, 50):
        zs0 = [1j * (2 * wn + 1) * math.pi * KB * T0 for wn in (0, 1)]
        gc = np.zeros(2, dtype=np.complex128)
        gf = np.zeros(2, dtype=np.complex128)
        ff = np.zeros(2, dtype=np.complex128)
        gb = np.zeros(2, dtype=np.float64)
        for de in gs_dyns:
            a, b, c, d1, _ = eval_chain_multi(de, e0, zs0)
            gc += a; gf += b; ff += c; gb += d1
        s_cf = [-(g0_inv(m, "(0,pi)", zs0[w]) - 1.0 / gc[w]).imag for w in (0, 1)]
        s_eo = [-(m["U"] * ff[w] / gf[w]).imag for w in (0, 1)]
        print(f"    T=0 @ {T0:3d} K freq: s0={s_cf[0]:.6f} (eom {s_eo[0]:.6f}, gb={gb[0]:.1e}) "
              f"s1={s_cf[1]:.6f} (eom {s_eo[1]:.6f}) R={s_cf[0]/s_cf[1]:.6f}")

    # SU(2) multiplet matching against p015_highsz
    max_su2_de = 0.0
    n_su2_matched = 0
    for (nu, nd, irr, tf), hs in sorted(highsz.items()):
        N = nu + nd
        two_sz = nu - nd
        exp_evs = sorted(
            e0 + row[0] for row in all_mults
            if row[1] == N and row[4] == irr and row[6] >= two_sz and row[0] <= DE_CUT - 1e-6
        )
        got_evs = sorted(e for e in hs["evals"] if e - e0 <= DE_CUT - 1e-6)
        if len(exp_evs) != len(got_evs):
            require(False, f"SU(2) count mismatch in ({nu},{nd}) irr={irr}: "
                           f"expected {len(exp_evs)}, got {len(got_evs)}")
        else:
            for a, b in zip(exp_evs, got_evs):
                max_su2_de = max(max_su2_de, abs(a - b))
                n_su2_matched += 1
        # Check Wigner-Eckart G_K if hs has dyn entries
        if hs["dyn"]:
            zs200 = [1j * (2 * wn + 1) * math.pi * KB * 200.0 for wn in (0, 1)]
            eh = hs["evals"][0]
            gh = np.zeros(2, dtype=np.complex128)
            nq = 2 if irr == 4 else 1
            for de in hs["dyn"]:
                if de["i"] == 0 and de["qK"] in (1, 2):
                    _, b, _, _, _ = eval_chain_multi(de, eh, zs200)
                    gh += b / (2.0 * nq)
            # Find matching M=0 state in prod
            g0_m = None
            for tf0 in (1, -1):
                ps = prod.get((N // 2, N // 2, irr, tf0))
                if not ps:
                    continue
                for i0, ei0 in enumerate(ps["evals"]):
                    if abs(ei0 - eh) < 1e-6:
                        g0_m = np.zeros(2, dtype=np.complex128)
                        for de in ps["dyn"]:
                            if de["i"] == i0 and de["qK"] in (1, 2):
                                _, b, _, _, _ = eval_chain_multi(de, ei0, zs200)
                                g0_m += b / float(nq)
            if g0_m is not None:
                dg_we = float(np.max(np.abs(gh - g0_m)))
                print(f"  SU(2) Wigner-Eckart G check ({nu},{nd}) vs ({N//2},{N//2}) irr={irr} "
                      f"(dE={(eh-e0)*1e3:.3f} meV): max|dG|={dg_we:.3e}")
                require(dg_we < 1e-4, f"Wigner-Eckart G mismatch {dg_we}")
    print(f"  SU(2) eigenvalue matching: {n_su2_matched} higher-S_z states matched, "
          f"max|dE|={max_su2_de:.3e} eV")
    require(max_su2_de < 1e-7, f"SU(2) eigenvalue mismatch {max_su2_de}")

    # Real-space L=16 checks
    rs_dir = data_dir / "realspace"
    if rs_dir.exists():
        for tag, nu, nd in (
            ("l16_10_10", 10, 10), ("l16_10_9", 10, 9), ("l16_9_9", 9, 9),
            ("l16_11_10", 11, 10), ("l16_12_12", 12, 12),
        ):
            rf = rs_dir / f"{tag}.json"
            if not rf.exists():
                continue
            rd = json.loads(rf.read_text(encoding="utf-8"))
            ch = rd["chains"][0]
            ev_rs = eigh_tridiagonal(np.array(ch["al"]), np.array(ch["be"]), eigvals_only=True)
            # Compare lowest eigenvalue against ed_solver (prod or survey)
            ed_min = float("inf")
            tfs = (1, -1) if nu == nd else (0,)
            for irr in range(5):
                for tf in tfs:
                    s = prod.get((nu, nd, irr, tf)) or survey.get((nu, nd, irr, tf))
                    if s:
                        if s["evals"]:
                            ed_min = min(ed_min, min(s["evals"]))
                        _, em = ftlm_vals(s, e0, 1.0 / (KB * 200.0))
                        ed_min = min(ed_min, em)
            print(f"  realspace_check {tag}: E_min_rs={ev_rs[0]:.9f}, "
                  f"E_min_ed={ed_min:.9f}, diff={ev_rs[0]-ed_min:+.3e} eV")
            require(abs(ev_rs[0] - ed_min) < 1e-3, f"realspace {tag} mismatch")

    # FTLM full-reorthogonalization vs unreorthogonalized check (same seed)
    chk_dir = data_dir / "checks"
    ro0_f = chk_dir / "reorth_10_10_0_p1_ro0.json"
    ro1_f = chk_dir / "reorth_10_10_0_p1_ro1.json"
    if ro0_f.exists() and ro1_f.exists():
        b200 = 1.0 / (KB * 200.0)
        v0, _ = ftlm_vals(json.loads(ro0_f.read_text(encoding="utf-8")), e0, b200)
        v1, _ = ftlm_vals(json.loads(ro1_f.read_text(encoding="utf-8")), e0, b200)
        rel_ro = max(abs(a - b) / max(b, 1e-30) for a, b in zip(v0, v1))
        print(f"  FTLM reorth=1 vs reorth=0 on (10,10) irr=0 tf=+1 (M=120, R={len(v0)}): "
              f"max rel |dZ|/Z = {rel_ro:.3e}")
        require(rel_ro < 1e-4, f"FTLM reorth mismatch {rel_ro}")

    # Reconcile the pilot ranking and the fixed second-stage design. All tail
    # estimates below come from independently seeded chains, not the pilot.
    print('=== [6] Pilot, promoted states, independent complement ===')
    def key_of(d):
        return d['nu'], d['nd'], d['irrep'], d['tf']

    pilot = {**survey, **prod, **highsz}
    sectors, weights, selection = design(data_dir)
    selected = [key_of(sectors[n]) for n in selection]
    pilot_z = {key_of(sectors[n]): w for n, w in weights.items()}
    stage = {part: load_dir(part) for part in ('fresh', 'buffer', 'tight', 'control')}
    fresh, buffer = stage['fresh'], stage['buffer']
    tight, controls = stage['tight'], stage['control']
    want = set()
    for part, name, d, args in tasks(data_dir):
        key = key_of(d)
        want.add((part, key))
        a = stage[part][key]
        cfg = dict(zip(args[::2], args[1::2]))
        require(a['seed'] == int(cfg['--seed']), 'incorrect stage seed ' + name)
        require(len(a['evals']) == len(d['evals']) and all(abs(x-y) < 1.e-9 for x,y in zip(a['evals'], d['evals'])),
                'inconsistent locked space ' + name)
        if part == 'fresh':
            require(len(a['ftlm']) == int(cfg['--ftlm_r']) and all(len(c['al']) == 130 for c in a['ftlm']),
                    'fresh draw or step count ' + name)
        if part in ('tight', 'control'):
            require(len(a['ltlm']) == int(cfg['--ltlm_r']) and all(
                len(c['al1']) == int(cfg['--ltlm_m1']) and c['chans'] and all(
                    len(ch['al']) == int(cfg['--ltlm_m2']) and ('o_f' in ch) == bool(int(cfg['--ltlm_eom']))
                    for ch in c['chans']) for c in a['ltlm']), 'LTLM channels ' + name)
    require(want == {(p,k) for p in stage for k in stage[p]}, 'second stage sector inventory')
    require(len(prod) == 40 and len(survey) == 125 and len(highsz) == 140 and len(pilot) == 265 and
            len(selected) == 58 and set(ltlm_map) == set(selected) and len(fresh) == 212 and
            set(selected).isdisjoint(fresh) and set(fresh) | set(selected) == {key_of(d) for d in sectors.values()},
            'incomplete pilot or selected/complement split')
    mixed = {**ltlm_map, **tight}
    for key, d in mixed.items():
        require(d['seed'] == 5026000000 + seedcode(d) and d['dim_rem'] == pilot[key]['dim_rem'] and
                all(abs(x-y) < 1.e-9 for x, y in zip(d['evals'], pilot[key]['evals'])), 'LTLM deflation mismatch')
    all_covered = {**fresh, **mixed}
    spins = {}
    dim_seen = 0
    for (nu, nd, irr, tf), d in all_covered.items():
        spins.setdefault(nu+nd, set()).add(nu-nd)
        dim_seen += mult(d)*d['dim']
    for n, ms in spins.items():
        require(ms == set(range(n%2, max(ms)+1, 2)), 'noncontiguous spin coverage')
        for h in ms:
            a, b = (n+h)//2, (n-h)//2
            require(sum(all_covered[(a,b,j,t)]['dim'] * (1+(j==4)) for j in range(5)
                        for t in ((-1,1) if h==0 else (0,))) == math.comb(16,a)*math.comb(16,b),
                    'incomplete symmetry multiplets')
    dim_ext = sum(math.comb(32,n) for n in range(33) if n <= 10 or n >= 28)
    print(f'  270 sectors: {dim_seen} Fock states; {4**16-dim_seen-dim_ext} bounded by spin; {dim_ext} extreme N')
    print('  Unselected pilot 207: weight (selection diagnostic only) =',
          f'{sum(pilot_z[k] for k in fresh if k in pilot_z):.8e}')

    def infl(k):
        nu, nd, _, _ = k
        n, h = nu+nd, nu-nd
        if h != max(spins[n]):
            return 0.
        return (min(n, 32-n) - h)/(1 if h == 0 else 2)

    require(all(k in fresh and not all_covered[k]['evals'] for k in all_covered if infl(k)),
            'last spin must be included wholly in complement')
    beta = 1./(KB*200.)
    zs = [1j*(2*i+1)*math.pi/beta for i in range(2)]
    om = np.imag(zs)
    gi = np.array([g0_inv(m, '(0,pi)', z) for z in zs])
    z_ext = sum(10.**ob[n] for n in (*range(8), *range(28,33))) + sum(10.**cb[n] for n in (8,9,10))
    # Each record carries precisely the spin and spatial states it represents.
    records = []
    for key, d in sorted(prod.items()):
        for i, e in enumerate(d['evals']):
            if e-e0 > DE_CUT + 1.e-9:
                continue
            ts = round(math.sqrt(1.+4*d['s2'][i])-1.)
            records.append((key, i, d, (ts+1)*d['d4_mult']))
    n_low = len(records)
    require(n_low==76 and sum(r[-1] for r in records)==234, 'low-state inventory')
    require(set(buffer)=={k for k,d in pilot.items() if any(x-e0>DE_CUT+1.e-9 for x in d['evals'])},
            'missing buffer states')
    for key, d in sorted(buffer.items()):
        i = len(d['evals'])-1
        e = d['evals'][i]
        ts = round(math.sqrt(1.+4*d['s2'][i])-1.)
        require(e-e0>DE_CUT and d['evals'][i-1]-e0<DE_CUT and d['residuals'][i]<1.e-7 and
                abs(d['s2'][i] - ts*(ts+2)/4)<1.e-6 and ts>=key[0]-key[1] and
                not (ts-key[0]+key[1])%2 and 0<=d['car_errs'][i]<1.e-10 and 0<=d['eom_errs'][i]<1.e-10,
                f'buffer residual/quantum number {key}')
        records.append((key, i, d, mult(d)))
        print(f'  Promoted {key} #{i}: dE={(e-e0)*1e3:.5f} meV, 2S={ts}, mult={mult(d)}, '
              f'res={d["residuals"][i]:.2e}, CAR={d["car_errs"][i]:.2e}, EOM={d["eom_errs"][i]:.2e}')
    require(len(records)==83 and len(buffer)==7, 'buffer inventory')
    z_chk = sum(mult(d)*sum(math.exp(-beta*(e-e0)) for e in d['evals']) for d in pilot.values())
    res_f = max(float(np.linalg.norm(d['residuals'])) for d in pilot.values())
    orth = max(d['max_orth_err'] for d in pilot.values())
    require(res_f<=2.5e-8 and orth<1.e-12 and all(d['trlan_converged'] for d in pilot.values()),
            'deflation quality')
    print(f'  Deflated sector maxima: Frobenius residual={res_f:.3e}, orthogonality={orth:.3e}')
    def eig_allow(freq, temp):
        return 6.e-8 * (4/(KB*temp*freq) + 5/freq**2)

    def channels(key, i, d):
        return [c for c in d['dyn'] if c['i']==i and c['qK'] in (1,2)]

    dyn_cache, ftlm_cache = {}, {}
    def compute_gf(T, kb=KB, m_dyn=None, de_cap=math.inf, only_N=None):
        zpts = [1j*(2*i+1)*math.pi*kb*T for i in (0,1)]
        ztot = 0.
        vals = np.zeros((5,2), dtype=complex)
        for key, i, d, degree in records:
            nu, nd, irr, _ = key
            ei = d['evals'][i]
            if (only_N is not None and only_N != nu+nd) or ei-e0 > de_cap+1.e-9:
                continue
            w = degree * math.exp(-(ei-e0)/(kb*T))
            ztot += w
            batch = channels(key, i, d)
            if not batch:
                raise ValueError('missing dynamical chain in ' + str(key))
            for de in batch:
                vals += w/mult(d) * np.array(eval_chain_multi(de, ei, zpts, m_dyn, dyn_cache))
        vals /= ztot
        return ztot, vals[0], vals[1], vals[2], vals[3].real, vals[4].real, zpts

    zg, gc, gf, ff, gb, fb, _ = compute_gf(200.)
    require(abs(zg-z_chk)<1.e-10, 'direct vs SU(2) partition weight mismatch')
    print(f'  Z_exact={zg:.9f}, promoted={zg-compute_gf(200.,de_cap=DE_CUT)[0]:.8e}, direct dZ={zg-z_chk:+.2e}')
    print('  M_dyn histogram:', sorted(Counter(len(c['al']) for k,i,d,_ in records for c in channels(k,i,d)).items()))
    print('  Fresh FTLM R histogram at M=130:', sorted(Counter(len(d['ftlm']) for d in fresh.values()).items()))
    effective_seeds = []
    for source, family, base, mul in ((pilot, 'ftlm',1001,0x2545f4914f6cdd1d),
                                      (fresh, 'ftlm',1001,0x2545f4914f6cdd1d),
                                      (mixed, 'ltlm',50001,0x9e3779b97f4a7c15)):
        for d in source.values():
            effective_seeds.extend(d['seed'] ^ (mul*(base+j) % (1<<64)) for j in range(len(d[family])))
    require(len(set(effective_seeds))==len(effective_seeds), 'trace stream reuse')
    print('  Distinct sample seeds (pilot, evaluation and final LT):',len(effective_seeds))
    print('  Final LTLM (M1,M2,R) histogram:', sorted(Counter((len(d['ltlm'][0]['al1']),
          len(d['ltlm'][0]['chans'][0]['al']),len(d['ltlm'])) for d in mixed.values()).items()))
    print('  Lowest deflated Ritz dE (meV), pilot and fresh:',
          f'{(min(min(d["ftlm_emin"]) for d in pilot.values())-e0)*1000:.6f}',
          f'{(min(min(d["ftlm_emin"]) for d in fresh.values())-e0)*1000:.6f}')

    def pilot_lb(k, b):
        if k not in pilot:
            return 0.
        return mult(pilot[k])*math.exp(-b*(min(pilot[k]['ftlm_emin'])-e0))

    def complement(b, mcap=None, rcap=None):
        return {k: mult(d)*np.array(ftlm_vals(d,e0,b,mcap,rcap,ftlm_cache)[0]) for k,d in fresh.items()}

    fresh_z = complement(beta)
    base_mean = sum(float(a.mean()) for k,a in fresh_z.items() if k in pilot)
    lb_total = sum(pilot_lb(k,beta) for k in fresh)
    se_f = math.sqrt(sum(float(a.var(ddof=1))/len(a) for k,a in fresh_z.items() if k in pilot))
    print(f'  Independent 207: mean={base_mean:.8e}, SEM={se_f:.3e}, pilot variational floor={lb_total:.8e}')
    print('  N=15 (9,6) weight:', f'{sum(v.mean() for k,v in fresh_z.items() if k not in pilot):.5e}')
    print('  Left Radau check and one-sided envelope (includes spin replicas):')
    rem_upper = z_ext
    for r, alpha in ((4, .003), (6, .003), (8, .009), (12, .010)):
        keys_r = [k for k,v in fresh_z.items() if len(v)==r]
        y = sum((1+infl(k))*fresh_z[k].mean() for k in keys_r)
        obs = sum((1+infl(k))*np.maximum(fresh_z[k], mult(fresh[k])*radau(fresh[k],e0,beta)).mean()
                  for k in keys_r)
        lower = [(1+infl(k))*pilot_lb(k,beta) for k in keys_r]
        upper = stop_upper(obs,lower,r,alpha)
        rem_upper += upper
        print(f'    R={r:2d} n={len(keys_r):3d}: est={y:.8e}, Radau excess={obs-y:.2e}, '
              f'floor={sum(lower):.5e}, alpha={alpha:.3f}, upper={upper:.8e}')
    require(rem_upper>lb_total, 'complement upper below variational floor')
    eps = rem_upper/(zg+rem_upper)
    print(f'  Complement incl. omitted spins + extreme N: upper={rem_upper:.9e}, eps_hi={eps:.9e}')

    print('=== [7] LTLM controls, grand canonical observables, partition by N ===')
    def evaluate(d, cap=None, first=None):
        results=[]
        for sm in d['ltlm'][:first]:
            if not sm['chans']:
                raise ValueError('skipped LTLM channel')
            z0,g0,f0,has_f,b0 = eval_ltlm_sample(sm,d['dim_rem'],e0,beta,zs,d['nu'],d['nd'],d['irrep'],cap)
            results.append((mult(d)*z0,mult(d)*g0,mult(d)*b0,abs(gi*g0-z0-m['U']*f0)/z0 if has_f else None))
        return tuple(np.array(r) for r in zip(*results))

    lt = {k:evaluate(mixed[k]) for k in selected}
    for group, subset in [('prod',prod),('highsz',highsz),('survey',set(survey)-set(prod))]:
        ks = [k for k in selected if k in subset]
        zpilot = sum(pilot_z[k] for k in ks)
        zlt = sum(lt[k][0].mean() for k in ks)
        print(f'  {group:6s} selected n={len(ks)}: pilot={zpilot:.7e} LT={zlt:.7e} ratio={zlt/zpilot:.5f}')
    ordinary = {k:evaluate(d) for k,d in controls.items()}
    for lab, items in [('default controls',ordinary), ('tight', {k:lt[k] for k in tight})]:
        checked = [(k,t[3]) for k,t in items.items() if t[3][0] is not None]
        diffs = np.vstack([a for _,a in checked])
        print(f'  {lab} EOM: {len(checked)} sectors {len(diffs)} samples; '
              f'median=({np.median(diffs[:,0]):.3e},{np.median(diffs[:,1]):.3e}) '
              f'max=({diffs[:,0].max():.3e},{diffs[:,1].max():.3e})')
        for k,a in sorted(checked):
            print(f'    {k} max=({a[:,0].max():.3e},{a[:,1].max():.3e})')
    max_drop = max_width = zerr = 0.
    ps_diff = np.zeros(2)
    omitted = np.zeros(2)
    for k in selected:
        d = mixed[k]
        for sm, zv in zip(d['ltlm'],lt[k][0]):
            max_drop = max(max_drop,sm['drop_frac'])
            max_width = max(max_width,sm['max_bin_w'])
            zerr = max(zerr,abs(sm['w_norm2']/sm['z_tridiag']-1))
            ldrop, lall = first_pass(sm,beta,1.e-4 if k in tight else 1.e-3)
            omitted += zv/len(d['ltlm'])*(ldrop/om + lall*sm['max_bin_w']/om**2)
        if k in tight:
            z1,g1,_,_ = ordinary[k] if k in ordinary else evaluate(ltlm_map[k],120)
            z2,g2,_,_ = lt[k]
            require(all(abs(a['norm_g']/b['norm_g']-1)<1.e-10 for a,b in zip(
                    (controls.get(k) or ltlm_map[k])['ltlm'],d['ltlm'])), 'mismatched paired random vectors')
            dg = abs(g1/z1[:,None] - g2[:len(z1)]/z2[:len(z1),None]).max(axis=0)
            dz = max(abs(z1/z2[:len(z1)]-1))
            print(f'  Paired {k} r={len(z1)}: max |d(g/z)|={dg[0]:.3e},{dg[1]:.3e}; max |dZ/Z|={dz:.3e}')
            ps_diff = np.maximum(ps_diff,dg)
    require(zerr<1.e-7, 'LTLM norm versus quadrature mismatch')
    print(f'  Reconstruction: norm rel={zerr:.2e}, drop fraction max={max_drop:.3e}, max bin width={max_width:.3e}')
    print(f'  Control shift max: {ps_diff[0]:.5e}, {ps_diff[1]:.5e}')

    def aggregate(table):
        zlt = sum(a[0].mean() for a in table.values())
        glt = sum((a[1].mean(axis=0) for a in table.values()), start=np.zeros(2,complex))
        blt = sum((a[2].mean(axis=0) for a in table.values()), start=np.zeros(2))
        return zlt, (zg*gf+glt)/(zg+zlt), blt

    z_lt_sum, g_comb, blt = aggregate(lt)
    z_comb = zg + z_lt_sum
    print(f'  Z_LT={z_lt_sum:.9e}, Z_E+LT={z_comb:.9f}')
    st_unc = trace_scatter([(lt[k][0],lt[k][1],max(pilot_z[k],pilot_lb(k,beta))) for k in selected],zg,gf,gi)
    # Inflate a common shift scale for the first pass. Not a deterministic
    # guarantee: this uses paired comparisons, not a first-pass residual theorem.
    first_unc = z_lt_sum/zg * np.maximum([.03,.01], 3*ps_diff)
    # A full-G perturbation must not get diluted by the retained fraction.
    eig_unc = eig_allow(om,200.)/(1-eps)
    terms = {'eigenpairs':eig_unc, 'low FOM':gb, 'LT pass 2':blt/zg, 'LT dropped/bin':omitted/zg,
             'LT pass 1 empirical':first_unc,'LT statistical':st_unc}
    delta = sum(terms.values())
    for lab,a in terms.items():
        print(f'  G allowance {lab}: {a[0]:.6e}, {a[1]:.6e}')
    se = observables(gi,gf)
    se_c = observables(gi,gc)
    se_e = -(m['U']*ff/gf).imag
    require(np.max(abs(se[:2]-se_e))<1.e-5, 'eigenstate Dyson/EOM inconsistency')
    for w in (0,1):
        print(f'  w{w}={om[w]:.8f}: G_exact={gf[w]:+.9f}, CF diff={abs(gc[w]-gf[w]):.3e}, '
              f'CF s={se_c[w]:.8f}, FOM s={se[w]:.8f}, EOM s={se_e[w]:.8f}, '
              f'G_comb={g_comb[w]:+.9f}, deltaG={delta[w]:.6e}')
    print(f'  Exact + buffers R={se[2]:.8f}, EOM R={se_e[0]/se_e[1]:.8f}')
    limits = np.array([herglotz_s_interval(gi[i],g_comb[i],float(delta[i]),eps,om[i]) for i in (0,1)])
    limits = np.vstack([limits,[limits[0,0]/limits[1,1],limits[0,1]/limits[1,0]]])
    central = observables(gi,g_comb)
    errors = abs(limits-central[:,None]).max(axis=1)
    for name, val, (lo,hi) in zip(('s0','s1','R'),central,limits):
        print(f'  {name}: {val:.9f} in [{lo:.9f},{hi:.9f}]')
    s0_fin, s1_fin, r_fin = central
    err_s0, err_s1, err_r = errors

    def partition(T, mcap=None, rcap=None):
        b = 1./(KB*T)
        rows = np.zeros((33,6))  # exact-GF, LT, FT, var, unseen spin, stress variance
        for (nu,nd,irr,tf),i,d,deg in records:
            rows[nu+nd,0] += deg*math.exp(-b*(d['evals'][i]-e0))
        for k, a in complement(b,mcap,rcap).items():
            n = k[0]+k[1]
            rows[n,2] += a.mean()
            rows[n,4] += infl(k)*a.mean()
            var = float(a.var(ddof=1))/len(a) if len(a)>1 else 2*float(a.mean())**2
            rows[n,3] += var
            rows[n,5] += max(var,2*max(a.mean(),pilot_lb(k,b))**2/len(a)) * (1+infl(k))**2
        for k in selected:
            d = mixed[k]
            n = k[0]+k[1]
            if T==200. and mcap is None:
                a = lt[k][0][:rcap]
            else:
                sums = []
                for sm in d['ltlm'][:rcap]:
                    n1 = len(sm['al1']) if mcap is None else min(mcap,len(sm['al1']))
                    ev,v = eigh_tridiagonal(sm['al1'][:n1],sm['be1'][:n1-1])
                    sums.append(mult(d)*d['dim_rem']*np.dot(v[0]**2,safe_exp(-b*(ev-e0))))
                a = np.array(sums)
            rows[n,1] += a.mean()
            ref = pilot_z[k] if T==200. else mult(d)*float(np.mean(ftlm_vals(pilot[k],e0,b,cache=ftlm_cache)[0]))
            proxy = 2*max(a.mean(),ref,pilot_lb(k,b))**2/len(a)
            var = float(a.var(ddof=1))/len(a) if len(a)>1 else proxy
            rows[n,3] += var
            rows[n,5] += max(var,proxy)
        return rows

    def totals(tbl):
        zn = tbl[:,:3].sum(axis=1)
        z = float(zn.sum())
        avg = np.dot(np.arange(33),zn)/z
        return z,avg

    table = partition(200.)
    z_est_tot,n_avg = totals(table)
    z_stress = np.sqrt(table[:,5].sum())
    z_unseen = table[:,4].sum()
    dv = abs(np.arange(33)-n_avg)
    ns = float(np.sqrt(np.dot(dv**2,table[:,5])))
    n_err = (3*ns + dv @ table[:,4] + 32*z_ext)/zg + 64*beta*6.e-8
    print('  Partition by N: exact+buffers, LT, fresh, total, SEM, stress SD, extra spin estimate')
    for n in range(11,28):
        ex,lz,fz,v,zu,vs = table[n]
        print(f'    {n}: {ex:.8e} {lz:.8e} {fz:.8e} {ex+lz+fz:.8e} {math.sqrt(v):.3e} {math.sqrt(vs):.3e} {zu:.3e}')
    print(f'  Z={z_est_tot:.9f}, stress SD={z_stress:.6e}, extra spin={z_unseen:.6e}, ext={z_ext:.6e}')
    print(f'  Z exact share={100*zg/z_est_tot:.6f}%; conservative Z error estimate '
          f'{3*z_stress+z_unseen+z_ext+2*beta*6.e-8*z_est_tot:.7e}')
    print(f'  Z17..21 share={100*table[17:22,:3].sum()/z_est_tot:.6f}%; '
          f'16 and 22 SEMs={100*math.sqrt(table[16,3])/table[16,:3].sum():.3f}%, '
          f'{100*math.sqrt(table[22,3])/table[22,:3].sum():.3f}%')
    without = table.copy()
    without[:,1]=0
    z_without, n_without = totals(without)
    print(f'  N={n_avg:.9f}, delta SD={ns/zg:.6e}, no LT={n_without:.9f}, LT shift={n_avg-n_without:+.6e}')

    def disk_row(T, n=None):
        rows = partition(T) if T!=200. else table
        zsum, avg = totals(rows)
        v = rows.sum(axis=0) if n is None else rows[n]
        ze, _, g, f, bd, _, zz = compute_gf(T,only_N=n)
        bare = np.array([g0_inv(m,'(0,pi)',a) for a in zz])
        require(abs(ze-v[0])<1.e-10, 'partition and resolvent subspace mismatch')
        # Ancillary estimates only: stress SD, not the 200 K stop-loss limit.
        hi = v[1]+v[2]+v[4]+3*math.sqrt(v[5])+z_ext
        ep = hi/(ze+hi)
        sg = observables(bare,g)
        f_err = max(abs(sg[:2]+(m['U']*f/g).imag))
        dlt = bd + eig_allow(np.imag(zz),T)/(1-ep)
        iv = [herglotz_s_interval(bare[i],g[i],float(dlt[i]),ep,zz[i].imag) for i in (0,1)]
        print(f'  {"grand" if n is None else "N="+str(n)} T={T:g}: Z={v[:3].sum():.7f} Zex={ze:.7f} '
              f'eps={ep:.3e} N={avg if n is None else n:.6f} EOMdiff={f_err:.2e} '
              f's0={sg[0]:.7f} [{iv[0][0]:.6f},{iv[0][1]:.6f}] '
              f's1={sg[1]:.7f} [{iv[1][0]:.6f},{iv[1][1]:.6f}] '
              f'R={sg[2]:.7f} [{iv[0][0]/iv[1][1]:.6f},{iv[0][1]/iv[1][0]:.6f}]')

    disk_row(200.,20)
    print('=== [8] Sensitivity checks ===')
    for mc in (80,100,120,160,200,None):
        _, _, g, f, bd, _, _ = compute_gf(200.,m_dyn=mc)
        s = observables(gi,g)
        print(f'  Dyn cap={mc}: s0={s[0]:.7f} EOM={-(m["U"]*f[0]/g[0]).imag:.7f} '
              f's1={s[1]:.7f} R={s[2]:.8f} dR={s[2]-se[2]:+.3e} gb0={bd[0]:.2e}')
    for dc in (.04,.06,.08,.10,.12,.14,.15,math.inf):
        z,_,g,*_=compute_gf(200.,de_cap=dc)
        s=observables(gi,g)
        print(f'  E cap={dc:.3f}: Z={z:.7f} ({100*z/z_est_tot:.4f}%) s0={s[0]:.7f} s1={s[1]:.7f} R={s[2]:.8f}')
    for mc, rc in [(80,None),(100,None),(120,None),(None,1),(None,2),(None,4),(None,8),(None,None)]:
        tbl=partition(200.,mc,rc)
        z,n=totals(tbl)
        print(f'  Trace cap M={mc}, r={rc}: LT={tbl[:,1].sum():.8f} fresh={tbl[:,2].sum():.8f} Z={z:.8f} N={n:.7f}')
    for count in (0,10,20,30,40,50,58):
        _,g,_=aggregate({k:lt[k] for k in selected[:count]})
        print(f'  LT count={count}: R={observables(gi,g)[2]:.8f}')
    for mc in (60,80,100,120,160,None):
        _,g,_=aggregate({k:evaluate(mixed[k],mc) for k in selected})
        print(f'  LT M2 cap={mc}: R={observables(gi,g)[2]:.8f}')
    for title, t in [('draw 1',{k:evaluate(mixed[k],first=1) for k in selected}),
                     ('prior accuracy and r',{k:evaluate(ltlm_map[k]) for k in selected}),
                     ('matched default',{k:(ordinary[k] if k in ordinary else evaluate(ltlm_map[k],120,1)) for k in selected})]:
        _,g,_=aggregate(t)
        print(f'  LT {title}: R={observables(gi,g)[2]:.8f}')
    _,_,g,_,_,_,zr=compute_gf(200.,kb=KB_ROUNDED)
    sr=observables(np.array([g0_inv(m,'(0,pi)',zz) for zz in zr]),g)
    print('  k_B rounding (exact+buffers):', ' '.join(f'{a:.3e}' for a in abs(sr-se)))
    # The fresh FT samples enter Z and N, and bound the omitted resolvent;
    # they do not feed the central estimate of R. Separately, impute a
    # normalized channel G for all omitted states (the LT mean, or zero).
    zmiss = table[:,2].sum() + z_unseen
    for label, gimp in [('LT mean', (g_comb*z_comb-zg*gf)/z_lt_sum), ('zero', 0.)]:
        gi_test = (z_comb*g_comb + zmiss*gimp)/(z_comb+zmiss)
        print(f'  Omitted resolvent imputation ({label}), R={observables(gi,gi_test)[2]:.8f}')
    print('=== [9] Ancillary temperatures: exact states+buffers; real axis ===')
    for T in (200.,155.,100.,50.):
        disk_row(T)
    # Scan R(T) on [50, 200] K (step 5 K) for any crossing of 0.60
    ts_scan = np.linspace(50.0, 200.0, 31)
    rs_scan = []
    for Ts in ts_scan:
        _, _, gfs, _, _, _, zss = compute_gf(float(Ts))
        ss_v = [-(g0_inv(m, "(0,pi)", zss[w]) - 1.0 / gfs[w]).imag for w in (0, 1)]
        rs_scan.append(ss_v[0] / ss_v[1])
    crossings = []
    for k in range(len(ts_scan) - 1):
        if (rs_scan[k] - 0.60) * (rs_scan[k + 1] - 0.60) <= 0.0:
            def f_cross(t_val: float) -> float:
                _, _, gfx, _, _, _, zsx = compute_gf(t_val)
                sx = [-(g0_inv(m, "(0,pi)", zsx[w]) - 1.0 / gfx[w]).imag for w in (0, 1)]
                return sx[0] / sx[1] - 0.60
            tc = brentq(f_cross, float(ts_scan[k]), float(ts_scan[k + 1]), xtol=1e-3)
            crossings.append(tc)
            slope = (f_cross(tc+.25)-f_cross(tc-.25))/.5
            print(f'  Crossing slope near {tc:.3f} K: {slope:.6e}/K; '
                  f'200 K error / |slope| = {err_r/abs(slope):.1f} K (sensitivity scale only)')
    print(f"  Exact+buffers R(T) on [50, 200] K (point estimate only): min={min(rs_scan):.4f}, max={max(rs_scan):.4f}, "
          f"R=0.60 crossings={[round(x, 2) for x in crossings]}")

    # Real-axis Sigma_{(0,pi)}(omega + i*eta) at T = 0 and T = 200 K
    for Tr in (0.0, 200.0):
        pe_l, pw_l = [], []
        zr_tot = 0.0
        br_t = 0.0 if Tr == 0.0 else 1.0 / (KB * Tr)
        for key, i, d, degree in records:
            ei = d['evals'][i]
            if Tr==0. and abs(ei-e0)>1.e-9:
                continue
            wb = degree * math.exp(-br_t*(ei-e0))
            zr_tot += wb
            for de in channels(key,i,d):
                ev,vec=eigh_tridiagonal(de['al'],de['be'])
                pe_l.append((1 if de['cr'] else -1)*(ev-ei))
                pw_l.append(wb/mult(d)*(de['norm_d']*vec[0])**2)
        pe = np.concatenate(pe_l)
        pw = np.concatenate(pw_l) / zr_tot
        ws = np.arange(-200,201,dtype=float)/2000.
        for eta in (0.005, 0.010, 0.020):
            ims = np.empty_like(ws)
            for idx, om in enumerate(ws):
                z = om + 1j * eta
                gv = complex(np.sum(pw / (z - pe)))
                ims[idx] = -(g0_inv(m, "(0,pi)", z) - 1.0 / gv).imag
            mk_pk = (ws >= -0.05) & (ws <= 0.08)
            pi_ = int(np.argmax(ims[mk_pk]))
            require(np.count_nonzero((ws>=-0.02-1e-12)&(ws<=0.07+1e-12))==181,"integration grid")
            w_0_50 = float(np.trapezoid(ims[(ws >= 0.0) & (ws <= 0.05)], ws[(ws >= 0.0) & (ws <= 0.05)]) / math.pi)
            w_m20_70 = float(np.trapezoid(ims[(ws >= -0.02-1e-12) & (ws <= 0.07+1e-12)], ws[(ws >= -0.02-1e-12) & (ws <= 0.07+1e-12)]) / math.pi)
            print(f"  Real axis T={Tr:5.1f} K eta={eta*1e3:4.1f} meV: peak={ws[mk_pk][pi_]*1e3:+6.1f} meV "
                  f"(-ImSig={ims[mk_pk][pi_]:.4f} eV), W[0,50]={w_0_50:.5f}, W[-20,70]={w_m20_70:.5f} eV^2")

    print("=== [10] Final tolerance verdict (p = 0.15, T = 200 K) ===")
    rel_s0 = err_s0 / s0_fin
    rel_s1 = err_s1 / s1_fin
    if r_fin - err_r > 0.70:
        regime = "ABOVE 0.70 (R > 0.70)"
    elif r_fin + err_r < 0.50:
        regime = "BELOW 0.50 (R < 0.50)"
    elif r_fin - err_r > 0.50 and r_fin + err_r < 0.70:
        regime = "IN BETWEEN (0.50 < R < 0.70)"
    else:
        regime = "STRADDLES BOUNDARY"
    require(regime != "STRADDLES BOUNDARY", "classification not resolved")
    print(f"  s0  = {s0_fin:.6f} +/- {err_s0:.6f} eV ({100*rel_s0:.3f}%, req <= 3%)")
    print(f"  s1  = {s1_fin:.6f} +/- {err_s1:.6f} eV ({100*rel_s1:.3f}%, req <= 3%)")
    print(f"  R   = {r_fin:.6f} +/- {err_r:.6f} (req <= 0.02)  -> {regime}")
    print(f"  <N> = {n_avg:.6f} +/- {n_err:.6f} (req <= 0.02)")
    require(rel_s0 <= 0.03, f"s0 rel err {rel_s0:.4f} > 0.03")
    require(rel_s1 <= 0.03, f"s1 rel err {rel_s1:.4f} > 0.03")
    require(err_r <= 0.02, f"R err {err_r:.4f} > 0.02")
    require(n_err <= 0.02, f"<N> err {n_err:.4f} > 0.02")

    if FAILURES:
        print(f"NOT VERIFIED ({len(FAILURES)} failures)")
        return 1
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
