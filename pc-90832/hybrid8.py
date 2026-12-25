"""Verify the full TRLan (no_dense, PRO) + dynamical Lanczos + deflated LTLM
pipeline on Test (1) (L=8, p=0.15, bath level 1) at T=200, 400, 800 K against
small_0.15_1.json, with BOTH Dyson and Bulla EOM and explicit error bars."""
import json
import math
import subprocess
import sys
from pathlib import Path
import numpy as np
from scipy.linalg import eigh_tridiagonal

KB = 8.617333262e-5  # eV/K (CODATA 2018)
KB_ROUNDED = 8.617333e-5
KEYS = ["(0,0)", "(pi,0)", "(0,pi)", "(pi,pi)"]


def solve_tridiag_e0(al: np.ndarray, be: np.ndarray, z: complex) -> np.ndarray:
    """Solve (z I - T) y = e_0 via LAPACK symmetric tridiagonal eigendecomposition."""
    n = len(al)
    if n == 0:
        return np.zeros(0, dtype=np.complex128)
    if n == 1:
        return np.array([1.0 / (z - al[0])], dtype=np.complex128)
    ev, vec = eigh_tridiagonal(al, be[: n - 1])
    return vec @ (vec[0, :] / (z - ev))


def eval_chain_gf(entry: dict, ei: float, z: complex, m_cap: int | None = None):
    """Return (g_cf, g_fom, f_fom, g_bnd, f_bnd) for one dynamical Lanczos chain.
    g_cf uses y[0] (continued fraction); g_fom uses c_d . y (exact FOM with bound).
    """
    al_full = np.asarray(entry["al"], dtype=np.float64)
    be_full = np.asarray(entry["be"], dtype=np.float64)
    cd_full = np.asarray(entry["c_d"], dtype=np.float64)
    cf_full = np.asarray(entry["c_f"], dtype=np.float64)
    n_full = len(al_full)
    if n_full == 0:
        return 0j, 0j, 0j, 0.0, 0.0
    if m_cap is not None and m_cap < n_full:
        m = m_cap
        b_last = float(be_full[m - 1])
    else:
        m = n_full
        b_last = float(entry["beta_last"])
    al = al_full[:m]
    be = be_full[: m - 1]
    nd = float(entry["norm_d"])
    nf = float(entry["norm_f"])
    is_cr = bool(entry["cr"])
    # Particle: <d| (z + Ei - H)^-1 |d> ; Hole: <d| (z - Ei + H)^-1 |d> = -<d| (Ei - z - H)^-1 |d>
    zarg = (z + ei) if is_cr else (ei - z)
    sgn = 1.0 if is_cr else -1.0
    y = solve_tridiag_e0(al, be, zarg)
    g_cf = sgn * (nd * nd) * y[0]
    g_fom = sgn * (nd * nd) * np.dot(cd_full[:m], y)
    f_fom = sgn * nd * np.dot(cf_full[:m], y)
    imz = abs(z.imag)
    res_norm = b_last * abs(y[-1])
    g_bnd = (nd * nd) * res_norm / imz
    f_bnd = (nd * nf) * res_norm / imz
    return g_cf, g_fom, f_fom, g_bnd, f_bnd


def g0_inv(model: dict, k_name: str, z: complex) -> complex:
    r = z - model["eps_d"]
    for e, v in model["bath"][k_name]:
        r -= (v * v) / (z - e)
    return r


def eval_ltlm_sample(smp: dict, dim_rem: int, e0: float, beta: float, zs: list[complex],
                     nu: int, nd: int, irr: int, use_sphere: bool = True,
                     m2_cap: int | None = None):
    """Return (z_r, g_by_qK[4][len(zs)], f_by_qK[4][len(zs)], has_f, max_bnd)."""
    scale_e = math.exp(-beta * (smp["e_shift"] - e0))
    if use_sphere and smp["norm_g"] > 0:
        sph = dim_rem / (smp["norm_g"] ** 2)
    else:
        sph = 1.0
    fac = scale_e * sph
    z_r = fac * smp["w_norm2"]
    nz = len(zs)
    g = np.zeros((4, nz), dtype=np.complex128)
    f = np.zeros((4, nz), dtype=np.complex128)
    has_f = False
    nsp = 1 if nu == nd else 2
    eps_b = smp["eps_b"]
    max_bnd = 0.0
    for lc in smp["chans"]:
        qK = lc["qK"]
        is_cr = bool(lc["cr"])
        sgn = 1.0 if is_cr else -1.0
        al_full = np.asarray(lc["al"], dtype=np.float64)
        be_full = np.asarray(lc["be"], dtype=np.float64)
        nf = len(al_full)
        if nf == 0:
            continue
        if m2_cap is not None and m2_cap < nf:
            m2 = m2_cap
            bl = float(be_full[m2 - 1])
        else:
            m2 = nf
            bl = float(lc["beta_last"])
        al, be = al_full[:m2], be_full[: m2 - 1]
        ny0 = float(lc["norm_y0"])
        od = np.asarray([row[:m2] for row in lc["o_d"]], dtype=np.float64)  # (K, m2)
        of_raw = lc.get("o_f")
        of = None
        if of_raw is not None:
            has_f = True
            of = np.asarray([row[:m2] for row in of_raw], dtype=np.float64)
        wt = fac * sgn * ny0 / nsp
        if m2 == 1:
            ev = al
            vec = np.ones((1, 1), dtype=np.float64)
        else:
            ev, vec = eigh_tridiagonal(al, be)
        u0 = vec[0, :]
        ulast = vec[-1, :]
        od_u = od @ vec  # (K, m2)
        of_u = (of @ vec) if of is not None else None
        eb_arr = np.asarray(eps_b, dtype=np.float64)
        udn_arr = np.asarray(lc["ud_norms"], dtype=np.float64)
        for zi, z in enumerate(zs):
            zargs = (z + eb_arr) if is_cr else (eb_arr - z)  # (K,)
            inv = u0[None, :] / (zargs[:, None] - ev[None, :])  # (K, m2)
            g[qK, zi] += wt * np.sum(od_u * inv)
            if of_u is not None:
                f[qK, zi] += wt * np.sum(of_u * inv)
            ylast = inv @ ulast  # (K,)
            max_bnd += abs(wt) * bl * float(np.sum(udn_arr * np.abs(ylast))) / abs(z.imag)
    if irr != 4:
        g[1, :] = g[2, :]
        f[1, :] = f[2, :]
    else:
        ga = 0.5 * (g[1, :] + g[2, :])
        fa = 0.5 * (f[1, :] + f[2, :])
        g[1, :] = g[2, :] = ga
        f[1, :] = f[2, :] = fa
    return z_r, g, f, has_f, max_bnd


def main() -> int:
    if len(sys.argv) < 7:
        sys.stderr.write("usage: hybrid8.py bin params model.json ref.json workdir nev [R] [T_csv]\n")
        return 2
    exe, params, model_path, ref_path, wdir, nev_s = sys.argv[1:7]
    nev = int(nev_s)
    R = int(sys.argv[7]) if len(sys.argv) > 7 else 8
    temps = [int(x) for x in sys.argv[8].split(",")] if len(sys.argv) > 8 else [200, 400, 800]
    wd = Path(wdir)
    wd.mkdir(parents=True, exist_ok=True)
    m = json.loads(Path(model_path).read_text())["0.15"]
    m["bath"] = {k: [v[1]] for k, v in m["bath"].items()}
    ref = json.loads(Path(ref_path).read_text())
    e0_ref = ref["E0"]

    for T in temps:
        beta = 1.0 / (KB * T)
        zs = [1j * (2 * wn + 1) * math.pi * KB * T for wn in (0, 1)]
        # Exact part (deterministic) + per-sector LTLM samples (independent across sectors)
        z_ex = 0.0
        n_ex = 0.0
        g_ex = np.zeros((4, 2), dtype=np.complex128)
        f_ex = np.zeros((4, 2), dtype=np.complex128)
        # Collect (mult, N, z_arr[R], g_arr[R,4,2], f_arr[R,4,2])
        sec_samples = []
        max_w_diff = 0.0
        max_res = 0.0
        max_orth = 0.0
        e0_found = 1e100
        # Auxiliary stochastic check only. The exact live test includes all N.
        for nu in range(9):
            for nd in range(nu + 1):
                if nu + nd < 4 or nu + nd > 13:
                    continue
                tfs = [1, -1] if nu == nd else [0]
                for irr in range(5):
                    for tf in tfs:
                        out = wd / f"t{T}_{nu}_{nd}_{irr}_{tf}.json"
                        seed = 100000 + T * 1000 + nu * 100 + nd * 10 + irr * 2 + (1 if tf < 0 else 0)
                        cmd = [
                            exe, "sector", "--params", params, "--out", str(out),
                            "--nu", str(nu), "--nd", str(nd), "--irr", str(irr), "--tf", str(tf),
                            "--nev", str(nev), "--m_max", str(max(24, nev + 16)),
                            "--max_restarts", "40", "--tol", "1e-10", "--pro", "1", "--no_dense", "1",
                            "--e_ref", repr(e0_ref), "--de_gf", f"{38.0 / beta:.6f}",
                            "--dyn_steps", "180", "--dyn_all_k", "1", "--do_s2", "0",
                            "--ltlm_r", str(R), "--ltlm_m1", "100", "--ltlm_m2", "180",
                            "--ltlm_T", str(T), "--ltlm_kmax", "20", "--ltlm_wcut", "1e-4",
                            "--ltlm_bin", "1e-4", "--ltlm_eom", "1", "--ltlm_skip_z", "1e-12",
                            "--seed", str(seed),
                        ]
                        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
                        d = json.loads(out.read_text())
                        if d["dim"] == 0:
                            continue
                        spm = 1 if nu == nd else 2
                        mult = spm * d["d4_mult"]
                        N = nu + nd
                        max_orth = max(max_orth, d["max_orth_err"])
                        dyn_by_i = {}
                        for de in d["dyn"]:
                            dyn_by_i.setdefault(de["i"], []).append(de)
                        for i, ei in enumerate(d["evals"]):
                            e0_found = min(e0_found, ei)
                            max_res = max(max_res, d["residuals"][i])
                            w = mult * math.exp(-beta * (ei - e0_ref))
                            z_ex += w
                            n_ex += w * N
                            if w < 1e-16:
                                continue
                            nsp = 1 if nu == nd else 2
                            gs = np.zeros((4, 2), dtype=np.complex128)
                            fs = np.zeros((4, 2), dtype=np.complex128)
                            for de in dyn_by_i.get(i, []):
                                qK = de["qK"]
                                for wn in (0, 1):
                                    _, gf, ff, _, _ = eval_chain_gf(de, ei, zs[wn])
                                    gs[qK, wn] += gf / nsp
                                    fs[qK, wn] += ff / nsp
                            if irr != 4:
                                gs[1] = gs[2]; fs[1] = fs[2]
                            else:
                                gs[1] = gs[2] = 0.5 * (gs[1] + gs[2])
                                fs[1] = fs[2] = 0.5 * (fs[1] + fs[2])
                            g_ex += w * gs
                            f_ex += w * fs
                        if d["ltlm"]:
                            za, ga, fa = [], [], []
                            for smp in d["ltlm"]:
                                if smp["z_tridiag"] > 0:
                                    rel = abs(smp["w_norm2"] - smp["z_tridiag"]) / smp["z_tridiag"]
                                    if math.exp(-beta * (smp["e_shift"] - e0_ref)) > 1e-6:
                                        max_w_diff = max(max_w_diff, rel)
                                zr, gr, fr, _, _ = eval_ltlm_sample(
                                    smp, d["dim_rem"], e0_ref, beta, zs, nu, nd, irr, True
                                )
                                za.append(zr); ga.append(gr); fa.append(fr)
                            sec_samples.append((mult, N, np.array(za), np.array(ga), np.array(fa)))

        # Point estimate + bootstrap (400 resamples across independent sectors)
        def summarize(z_t, n_t, g_t, f_t):
            Z = z_ex + z_t
            Nav = (n_ex + n_t) / Z
            G = (g_ex + g_t) / Z
            F = (f_ex + f_t) / Z
            sd = np.zeros((4, 3))
            se = np.zeros((4, 3))
            for qK, kn in enumerate(KEYS):
                for wn in (0, 1):
                    sd[qK, wn] = -(g0_inv(m, kn, zs[wn]) - 1.0 / G[qK, wn]).imag
                    se[qK, wn] = -(m["U"] * F[qK, wn] / G[qK, wn]).imag
                sd[qK, 2] = sd[qK, 0] / sd[qK, 1]
                se[qK, 2] = se[qK, 0] / se[qK, 1]
            return Z, Nav, sd, se

        zt = sum(mult * za.mean() for mult, N, za, ga, fa in sec_samples)
        nt = sum(mult * N * za.mean() for mult, N, za, ga, fa in sec_samples)
        gt = sum(mult * ga.mean(axis=0) for mult, N, za, ga, fa in sec_samples)
        ft = sum(mult * fa.mean(axis=0) for mult, N, za, ga, fa in sec_samples)
        Z, Nav, sd, se = summarize(zt, nt, gt, ft)

        rng = np.random.default_rng(12345)
        B = 400
        bZ, bN, bsd = np.zeros(B), np.zeros(B), np.zeros((B, 4, 3))
        for b in range(B):
            zb = nb_ = 0.0
            gb = np.zeros((4, 2), dtype=np.complex128)
            fb = np.zeros((4, 2), dtype=np.complex128)
            for mult, N, za, ga, fa in sec_samples:
                idx = rng.integers(0, len(za), size=len(za))
                zm = za[idx].mean()
                zb += mult * zm
                nb_ += mult * N * zm
                gb += mult * ga[idx].mean(axis=0)
                fb += mult * fa[idx].mean(axis=0)
            bZ[b], bN[b], bsd[b], _ = summarize(zb, nb_, gb, fb)

        rt = ref[str(T)]
        print(f"=== L=8 LTLM (nev={nev}, R={R}) T={T} K  dE0={abs(e0_found-e0_ref):.2e} "
              f"max_res={max_res:.2e} max_orth={max_orth:.2e} max_wdiff={max_w_diff:.2e} ===")
        print(f"  Z_ex={z_ex:.4f} Z_tail={zt:.4f}  Z={Z:.6f} +/- {bZ.std():.6f} (ref {rt['Z']:.6f}, diff={Z-rt['Z']:+.2e})")
        print(f"  N={Nav:.6f} +/- {bN.std():.6f} (ref {rt['N']:.6f}, diff={Nav-rt['N']:+.2e})")
        for qK, kn in enumerate(KEYS):
            rk = rt[kn]
            err = bsd[:, qK, :].std(axis=0)
            print(f"  {kn:7s} s0={sd[qK,0]:.5f}+/-{err[0]:.5f} (ref {rk[0]:.5f}, d={sd[qK,0]-rk[0]:+.2e}, eom={se[qK,0]-sd[qK,0]:+.1e}) "
                  f"s1={sd[qK,1]:.5f}+/-{err[1]:.5f} (d={sd[qK,1]-rk[1]:+.2e}) "
                  f"R={sd[qK,2]:.5f}+/-{err[2]:.5f} (d={sd[qK,2]-rk[2]:+.2e})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
