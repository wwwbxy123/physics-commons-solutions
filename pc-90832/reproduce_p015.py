"""Portable reproduction driver for PC-90832 (p = 0.15, L = 16).

Compiles ed_solver.cpp and realspace_check.cpp into a build directory and
regenerates the L=16 sector Lanczos-chain JSON files under out_dir
(default: ./repro_data). Idempotent: skips already-completed sector files.

Usage:
  OMP_NUM_THREADS=4 python3 -B reproduce_p015.py [out_dir]
"""
import json
import math
import os
import subprocess
import sys
import struct
import shutil
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import second_stage

import numpy as np
from scipy.linalg import eigh_tridiagonal

HERE = Path(__file__).resolve().parent
KEYS = ["(0,0)", "(pi,0)", "(0,pi)", "(pi,pi)"]
E0_REF = -50.811570181906
KB = 8.617333262e-5
BETA200 = 1.0 / (KB * 200.0)
DE_CUT = 0.150
DE_SURVEY_TRIG = 0.165


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%SZ', time.gmtime())}] {msg}", flush=True)


def write_params(model_all: dict, p_label: str, keep: tuple[int, ...], out: Path) -> None:
    m = model_all[p_label]
    lines = [str(len(keep)), f"{repr(float(m['U']))} {repr(float(m['eps_d']))}"]
    for k in KEYS:
        for idx in keep:
            e, v = m["bath"][k][idx]
            lines.append(f"{repr(float(e))} {repr(float(v))}")
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")


def tf_tag(tf: int) -> str:
    return "p1" if tf == 1 else ("m1" if tf == -1 else "0")


def est_dim(nu: int, nd: int, irr: int, tf: int) -> int:
    d = math.comb(16, nu) * math.comb(16, nd)
    d //= 4 if irr == 4 else 8
    if tf != 0:
        d //= 2
    return max(1, d)


def pick_mmax(dim: int, nev: int, nlock: int = 0) -> int:
    cap = int(8.2e9 // max(8, dim * 8)) - 2 - nlock
    return max(26, max(nev + 10, min(56, cap)))


def ftlm_z_and_emin(d: dict) -> tuple[float, float]:
    if not d.get("ftlm") or d["dim_rem"] == 0:
        return 0.0, float("inf")
    zs = []
    emin = float("inf")
    for ch in d["ftlm"]:
        al = np.asarray(ch["al"], dtype=np.float64)
        be = np.asarray(ch["be"], dtype=np.float64)
        if len(al) == 0:
            continue
        if len(al) == 1:
            ev, w = al, np.array([1.0])
        else:
            ev, vec = eigh_tridiagonal(al, be)
            w = vec[0, :] ** 2
        emin = min(emin, float(ev[0]))
        ex = -BETA200 * (ev - E0_REF)
        ew = np.where(ex < -700.0, 0.0, np.exp(np.clip(ex, -700.0, 100.0)))
        zs.append(d["dim_rem"] * float(np.sum(w * ew)))
    return (float(np.mean(zs)) if zs else 0.0), emin


def merge_sector_jsons(base: dict, ext: dict) -> dict:
    out = dict(ext)
    n_old = len(base["evals"])
    out["dyn"] = [x for x in base["dyn"] if x["i"] < n_old] + [
        x for x in ext["dyn"] if x["i"] >= n_old
    ]
    for key in ("car_errs", "eom_errs", "s2"):
        arr = list(ext[key])
        for i in range(min(n_old, len(arr))):
            if arr[i] < -0.5 and base[key][i] >= -0.5:
                arr[i] = base[key][i]
        out[key] = arr
    out["trlan_matvecs"] = base["trlan_matvecs"] + ext["trlan_matvecs"]
    out["elapsed_sec"] = base["elapsed_sec"] + ext["elapsed_sec"]
    return out


def main() -> int:
    if len(sys.argv) > 2:
        sys.stderr.write("usage: reproduce_p015.py [out_dir]\n")
        return 2
    out_root = Path(sys.argv[1]).resolve() if len(sys.argv) == 2 else (HERE / "repro_data")
    if out_root == HERE / 'data' or HERE / 'data' in out_root.parents:
        raise ValueError('choose a separate output directory')
    bdir = out_root / "build"
    sdir = out_root / "p015_survey"
    pdir = out_root / "p015_prod"
    hdir = out_root / "p015_highsz"
    rdir = out_root / "realspace"
    vdir = out_root / "vecs"
    for d in (bdir, sdir, pdir, hdir, rdir, vdir):
        d.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "4")
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["TMPDIR"] = str(bdir)

    exe = bdir / "ed_solver"
    rs_exe = bdir / "realspace_check"
    subprocess.run(
        ["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", "-Wall", "-Wextra",
         "-Werror", "-o", str(exe), str(HERE / "ed_solver.cpp")],
        check=True, env=env,
    )
    subprocess.run(
        ["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", "-Wall", "-Wextra",
         "-Werror", "-o", str(rs_exe), str(HERE / "realspace_check.cpp")],
        check=True, env=env,
    )
    model_all = json.loads((HERE / "data" / "model.json").read_text(encoding="utf-8"))
    p_l8 = bdir / "p015_l8.txt"
    write_params(model_all, "0.15", (1,), p_l8)
    p_l12 = bdir / "p015_l12.txt"
    p_l16 = bdir / "p015_l16.txt"
    write_params(model_all, "0.15", (0, 1), p_l12)
    write_params(model_all, "0.15", (0, 1, 2), p_l16)

    def run_survey(target: Path, nu: int, nd: int, irr: int, tf: int,
                   r: int, m: int, seed_base: int) -> dict:
        fn = target / f"s_{nu}_{nd}_{irr}_{tf_tag(tf)}.json"
        if fn.exists() and fn.stat().st_size > 100:
            d = json.loads(fn.read_text(encoding="utf-8"))
            if len(d.get("ftlm", [])) >= r:
                return d
        seed = seed_base + nu * 10000 + nd * 100 + irr * 10 + (tf + 2)
        subprocess.run([
            str(exe), "sector", "--params", str(p_l16), "--out", str(fn),
            "--nu", str(nu), "--nd", str(nd), "--irr", str(irr), "--tf", str(tf),
            "--nev", "0", "--e_ref", repr(E0_REF), "--do_s2", "0",
            "--ftlm_r", str(r), "--ftlm_m", str(m), "--seed", str(seed),
        ], check=True, env=env)
        return json.loads(fn.read_text(encoding="utf-8"))

    def run_exact(target: Path, nu: int, nd: int, irr: int, tf: int,
                  de_eig: float, de_gf: float, nev_init: int, ftlm_r: int,
                  tol: float, d_steps: int, d_min: int, d_tol_w: float,
                  do_s2: bool, seed_base: int) -> dict:
        tag = f"s_{nu}_{nd}_{irr}_{tf_tag(tf)}"
        fn = target / f"{tag}.json"
        vf = vdir / f"{tag}.bin"
        if fn.exists() and fn.stat().st_size > 100:
            return json.loads(fn.read_text(encoding="utf-8"))
        m_max = pick_mmax(est_dim(nu, nd, irr, tf), nev_init, 0)
        seed = seed_base + nu * 10000 + nd * 100 + irr * 10 + (tf + 2)
        subprocess.run([
            str(exe), "sector", "--params", str(p_l16), "--out", str(fn),
            "--save_vecs", str(vf),
            "--nu", str(nu), "--nd", str(nd), "--irr", str(irr), "--tf", str(tf),
            "--nev", str(nev_init), "--m_max", str(m_max), "--max_restarts", "35",
            "--tol", repr(tol), "--tol_buf", "1e-3", "--pro", "1",
            "--e_ref", repr(E0_REF), "--de_eig", repr(de_eig), "--de_buf", "1",
            "--de_gf", repr(de_gf), "--dyn_steps", str(d_steps),
            "--dyn_min", str(d_min), "--dyn_tol_w", repr(d_tol_w),
            "--dyn_T", "200.0", "--do_s2", ("1" if do_s2 else "0"),
            "--ftlm_r", str(ftlm_r), "--ftlm_m", "130", "--seed", str(seed),
        ], check=True, env=env)
        d = json.loads(fn.read_text(encoding="utf-8"))
        # These two large sectors had unresolved Ritz pairs at the restart
        # budget. Lock the converged prefix and solve for the remaining states.
        n_old = {"s_10_9_4_0": 4, "s_9_8_4_0": 1}.get(tag)
        if n_old is not None:
            if len(d["evals"]) < n_old or max(d["residuals"][:n_old]) > 1e-7:
                raise RuntimeError(f"wrong converged prefix in {tag}")
            vf_keep = bdir / f"{tag}.keep.bin"
            with vf.open("rb") as f, vf_keep.open("wb") as g:
                nk, dim = struct.unpack("=QQ", f.read(16))
                g.write(struct.pack("=QQ", n_old, dim))
                g.write(f.read(8 * nk)[:8 * n_old])
                for _ in range(n_old):
                    row = f.read(8 * dim)
                    if len(row) != 8 * dim:
                        raise ValueError("short vector file")
                    g.write(row)
                del row
            for field in ("evals", "residuals", "s2", "nd_exp", "car_errs", "eom_errs"):
                d[field] = d[field][:n_old]
            fn_e = bdir / f"{tag}.polish.json"
            subprocess.run([
                str(exe), "sector", "--params", str(p_l16), "--out", str(fn_e),
                "--load_vecs", str(vf_keep), "--save_vecs", str(vf),
                "--nu", str(nu), "--nd", str(nd), "--irr", str(irr), "--tf", str(tf),
                "--nev", "6", "--m_max", str(pick_mmax(dim, 6, n_old)),
                "--max_restarts", "70", "--tol", "1e-8", "--tol_buf", "1e-3",
                "--pro", "1", "--e_ref", repr(E0_REF), "--de_eig", repr(de_eig),
                "--de_buf", "1", "--de_gf", repr(de_gf), "--dyn_from", str(n_old),
                "--dyn_steps", "240", "--dyn_min", "60", "--dyn_tol_w", "1e-5",
                "--dyn_T", "200.0", "--do_s2", "1", "--ftlm_r", "4",
                "--ftlm_m", "130", "--seed", str(seed + 314159),
            ], check=True, env=env)
            d = merge_sector_jsons(d, json.loads(fn_e.read_bytes()))
            vf_keep.unlink()
            fn.write_text(json.dumps(d) + chr(10), encoding="utf-8")
        if not d["trlan_converged"] or max(d["residuals"], default=0) > 1e-7:
            raise RuntimeError("unresolved eigenpairs in " + tag)
        return d

    log("1. Surveying S_z_min for N in [20,19,21,18,22,23,17,16]")
    active = []
    for N in (20, 19, 21, 18, 22, 23, 17, 16):
        nu, nd = (N + 1) // 2, N // 2
        for irr in range(5):
            for tf in ((1, -1) if nu == nd else (0,)):
                d = run_survey(sdir, nu, nd, irr, tf, 2 if N == 16 else 1, 120, 9000000)
                _, em = ftlm_z_and_emin(d)
                if em - E0_REF <= DE_SURVEY_TRIG:
                    active.append((em - E0_REF, nu, nd, irr, tf))
    active.sort()

    log(f"2. Exact TRLan + dynamical Lanczos + deflated FTLM on {len(active)} active sectors")
    for de, nu, nd, irr, tf in active:
        is_gs = (nu == 10 and nd == 10 and irr == 1 and tf == 1)
        run_exact(
            pdir, nu, nd, irr, tf, DE_CUT, DE_CUT,
            8 if de < 0.08 else 5, 4,
            1e-10 if is_gs else 1e-8,
            280 if de < 0.06 else (220 if nu + nd == 16 else 240),
            240 if is_gs else (140 if de < 0.06 else 100),
            1e-6 if is_gs else 1e-5,
            True, 2026000000,
        )

    log("3. Higher-S_z verification and deflated FTLM (N=16..23)")
    expected_s: dict[tuple[int, int], list[tuple[float, int]]] = {}
    for fn in sorted(pdir.glob("s_*.json")):
        d = json.loads(fn.read_text(encoding="utf-8"))
        for e, s2 in zip(d["evals"], d["s2"]):
            if e - E0_REF <= DE_CUT + 1e-6 and s2 >= -0.5:
                ts = round(math.sqrt(max(0.0, 1.0 + 4.0 * s2)) - 1.0)
                expected_s.setdefault((d["nu"] + d["nd"], d["irrep"]), []).append((e, ts))
    for N in (20, 19, 21, 18, 22, 17, 23, 16):
        for tsz in range((N % 2) + 2, 9, 2):
            nu, nd = (N + tsz) // 2, (N - tsz) // 2
            if nu > 16 or nd < 0:
                continue
            for irr in range(5):
                cnt = sum(1 for _, ts in expected_s.get((N, irr), []) if ts >= tsz)
                if cnt > 0:
                    me = min(e for e, ts in expected_s[(N, irr)] if ts >= tsz)
                    dgf = 0.030 if (N == 20 and tsz == 2 and me - E0_REF < 0.030) else -1.0
                    run_exact(hdir, nu, nd, irr, 0, DE_CUT, dgf, cnt + 2, 3,
                              1e-8, 200 if N in (16, 17, 19, 23) else 260,
                              100 if N in (16, 17, 19, 23) else 160, 1e-5, False, 3026000000)
                else:
                    run_survey(hdir, nu, nd, irr, 0, 2, 120, 3026000000)

    log("4. Outer-N survey (N=24..27, 15..11) and inactive N=17..23 (R=3)")
    for N in (24, 25, 26, 27, 15, 14, 13, 12, 11):
        nu, nd = (N + 1) // 2, N // 2
        for irr in range(5):
            for tf in ((1, -1) if nu == nd else (0,)):
                run_survey(sdir, nu, nd, irr, tf, 2, 120, 9000000)
    for N in (20, 19, 21, 18, 22, 23, 17):
        nu, nd = (N + 1) // 2, N // 2
        for irr in range(5):
            for tf in ((1, -1) if nu == nd else (0,)):
                if not (pdir / f"s_{nu}_{nd}_{irr}_{tf_tag(tf)}.json").exists():
                    run_survey(sdir, nu, nd, irr, tf, 3, 130, 9000000)

    log("5. Independent real-space checks")
    for tag, prm, nu, nd, st in (
        ("l12_6_6", p_l12, 6, 6, 180),
        ("l12_6_5", p_l12, 6, 5, 180),
        ("l16_12_12", p_l16, 12, 12, 160),
        ("l16_11_10", p_l16, 11, 10, 160),
        ("l16_10_10", p_l16, 10, 10, 180),
        ("l16_10_9", p_l16, 10, 9, 160),
        ("l16_9_9", p_l16, 9, 9, 160),
    ):
        fn = rdir / f"{tag}.json"
        if not fn.exists():
            subprocess.run([str(rs_exe), str(prm), str(nu), str(nd), str(st),
                            "1", "424242", str(fn)], check=True, env=env)
    log("6. Deflated LTLM tail on top 58 sectors (T=200 K)")
    ldir = out_root / "p015_ltlm"
    ldir.mkdir(parents=True, exist_ok=True)
    cands = []
    for sd in (pdir, hdir, sdir):
        for fn in sorted(sd.glob("s_*.json")):
            if sd == sdir and (pdir / fn.name).exists():
                continue
            d = json.loads(fn.read_text(encoding="utf-8"))
            if not d.get("ftlm"):
                continue
            z_c, _ = ftlm_z_and_emin(d)
            mult = (1 if d["nu"] == d["nd"] else 2) * d["d4_mult"]
            cands.append((mult * z_c, fn.name, d["nu"], d["nd"], d["irrep"], d["tf"],
                          len(d["evals"]), d["dim"]))
    cands.sort(reverse=True)
    for idx, (_, name, nu, nd, irr, tf, nk, dim) in enumerate(cands[:58]):
        out = ldir / name
        if out.exists() and out.stat().st_size > 100:
            continue
        vf = vdir / name.replace(".json", ".bin")
        r_lt = 2 if (idx < 10 and dim <= 18_000_000) or (idx < 25 and dim <= 3_000_000) else 1
        kmax = max(5, min(10, int(2.2e9 // max(8, dim * 8))))
        m1, m2, wcut, bwid = 120, 120, "1e-3", "1e-3"
        do_eom = 1 if name in ("s_10_10_1_p1.json", "s_11_11_4_p1.json") else 0
        if name == "s_10_10_1_p1.json":
            m1, m2, kmax, wcut, bwid = 180, 200, 12, "1e-4", "1e-4"
        elif name == "s_10_9_4_0.json":
            m2 = 200
        cmd = [
            str(exe), "sector", "--params", str(p_l16), "--out", str(out),
            "--nu", str(nu), "--nd", str(nd), "--irr", str(irr), "--tf", str(tf),
            "--nev", "0", "--e_ref", repr(E0_REF), "--do_s2", "0",
            "--ltlm_r", str(r_lt), "--ltlm_m1", str(m1), "--ltlm_m2", str(m2),
            "--ltlm_T", "200.0", "--ltlm_kmax", str(kmax),
            "--ltlm_wcut", wcut, "--ltlm_bin", bwid, "--ltlm_eom", str(do_eom),
            "--ltlm_skip_z", "1e-11",
            "--seed", str(5026000000 + nu * 10000 + nd * 100 + irr * 10 + (tf + 2)),
        ]
        if nk > 0:
            cmd += ["--load_vecs", str(vf)]
        subprocess.run(cmd, check=True, env=env)
    log("7. Fresh complement, extra spin sectors, buffer dynamics, paired LTLM")
    for job in second_stage.tasks(out_root):
        second_stage.run_task(job, out_root, vdir, exe, p_l16, env)
    log("8. Auxiliary checks")
    cdir = out_root / "checks"
    cdir.mkdir(exist_ok=True)
    for ro in (0, 1):
        fn = cdir / f"reorth_10_10_0_p1_ro{ro}.json"
        if not fn.exists():
            subprocess.run([str(exe), "sector", "--params", str(p_l16), "--out", str(fn),
                            "--nu", "10", "--nd", "10", "--irr", "0", "--tf", "1",
                            "--nev", "0", "--e_ref", repr(E0_REF), "--do_s2", "0",
                            "--ftlm_r", "2", "--ftlm_m", "120", "--ftlm_reorth", str(ro),
                            "--seed", "888888"], check=True, env=env)
    for name in ("model.json", "small_0.15_1.json"):
        if not (out_root / name).exists():
            shutil.copyfile(HERE / "data" / name, out_root / name)
    if not (out_root / "test1_ltlm.txt").exists():
        result = subprocess.run([sys.executable, "-I", "-B", str(HERE / "hybrid8.py"),
                                 str(exe), str(p_l8), str(out_root / "model.json"),
                                 str(out_root / "small_0.15_1.json"), str(bdir / "hybrid8"),
                                 "3", "6", "200,400,800"], env=dict(env, OMP_NUM_THREADS="1"),
                                stdout=subprocess.PIPE, check=True)
        (out_root / "test1_ltlm.txt").write_bytes(result.stdout)
    log("Done.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
