#!/usr/bin/env python3
"""End-to-end verification driver for PC-90592:
  rigorous rational upper bound h_top(H|_Lambda) = h_top(F|_Lambda) = h_top(F|_{K_R}) <= U
  for the classical Henon map (a = 7/5, b = 3/10).

Steps:
  1. Print SHA-256 digests of all proof-critical source files and run mandatory
     exact-Fraction / exact-integer elementary checks (conjugacy, F(S) subset
     int(S) cap [-931/500, 231/125]^2, q^-/q^+ brackets, iv.hpp K=18/22 and
     ln(2), and 1/64-grid exterior pruning of [-2, 2]^2 \\ int(S)).
  2. Compile verify_henon.cpp from source into a temporary directory with
     strict IEEE-754 directed-rounding flags, and audit undefined symbols (no
     libm log/exp/pow/fma/trig/hypot/round/floor/ceil/strtod/atof).
  3. Run verify_henon from scratch (no external data files), writing cert.txt
     and state.bin into the temporary directory.
  4. Run mandatory stdlib-only exact checks on cert.txt and state.bin (including
     exact-Fraction discount bounds, exact lam^2 >= L1 + L2*eps_Y on all NY
     nodes, exact-integer F(U_cov) subset U_cov, and exact-integer replay of
     F^{N_0}(S) subset U_cov).
  5. If python-flint and mpmath are installed (and --skip-optional is not set),
     run independent 128-bit arb endpoint-pair recomputation of selected Y- and
     G-node Collatz-Wielandt inequalities and 50-digit mpmath spot checks.

Prints a final line "VERIFIED" (exit 0) or "NOT VERIFIED" (exit 1).
"""

from fractions import Fraction
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

# Default certified target and verifier parameters (Theorem 1.1).
U_NUM, U_DEN = 117, 250
L_Y = 11
L_H = 10
L_D = 6
L_EPS = 10
M_Y = 6
K_MIN = 4
K_MAX = 18
K_FB_MIN = 4
L_STOP = (1, 2)
LAM_CAP = (10, 1)
RSP_FAC = (1, 4)
K1 = 16
T_DROP = 12
MIN_DU_SHIFT = 9
UGEN_FAC = 2
FB_T1_ONLY = False

BANNED_SYMS = (
    "log", "exp", "pow", "fma", "sin", "cos", "tan", "atan", "atan2",
    "hypot", "llround", "lround", "round", "floor", "ceil",
    "strtod", "strtof", "strtold", "atof",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    t0 = time.monotonic()
    here = Path(__file__).resolve().parent
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(here))
    import crosscheck  # noqa: E402
    require = crosscheck.require

    ap = crosscheck.StrictArgumentParser(
        description="Verify PC-90592 rigorous upper bound h_top(H|_Lambda) <= U.",
        allow_abbrev=False,
    )
    ap.add_argument("--threads", type=int, default=2, help="Worker threads (default: 2)")
    ap.add_argument("--cxx", default=os.environ.get("CXX", "g++"), help="C++17 compiler")
    ap.add_argument("--U", type=int, nargs=2, default=[U_NUM, U_DEN], metavar=("NUM", "DEN"),
                    help="Target rational upper bound NUM/DEN")
    ap.add_argument("--prec", type=int, default=128,
                    help="Optional arb cross-check precision in bits (default: 128)")
    ap.add_argument("--skip-optional", action="store_true",
                    help="Skip optional flint/mpmath cross-checks")
    ap.add_argument("--save-cert", default="", help="Optional path to save cert.txt")
    ap.add_argument("--save-state", default="", help="Optional path to save state.bin")
    ap.add_argument("--save-graph", default="", help="Optional path to save graph.bin")

    try:
        args = ap.parse_args()
        require(1 <= args.threads <= 64, "--threads must be in [1, 64]")
        require(64 <= args.prec <= 1024, "--prec must be in [64, 1024]")
        u_n, u_d = args.U
        require(1 <= u_n <= 10**12 and 1 <= u_d <= 10**12 and u_n <= 10 * u_d,
                "--U requires 1 <= NUM, DEN <= 10^12 and NUM/DEN <= 10")
        u = Fraction(u_n, u_d)

        for name in ("iv.hpp", "verify_henon.cpp", "crosscheck.py", "verify.py"):
            print(f"{name} sha256: {sha256_file(here / name)}")

        crosscheck.check_elementary_exact(here, u)
        crosscheck.check_exterior_exact()
        sys.stdout.flush()

        with tempfile.TemporaryDirectory(prefix="pc90592_verify_") as td:
            bin_path = Path(td) / "verify_henon"
            cert_path = Path(td) / "cert.txt"
            state_path = Path(td) / "state.bin"
            graph_path = Path(td) / "graph.bin"

            flags = [
                "-O3", "-std=c++17", "-pthread",
                "-frounding-math", "-ffp-contract=off", "-fno-fast-math",
                "-fsigned-zeros", "-Wall", "-Wextra", "-Werror",
            ]
            cmd_build = [args.cxx, *flags, "verify_henon.cpp", "-o", str(bin_path)]
            print(f"[Build] {args.cxx} {' '.join(flags)} verify_henon.cpp -o <tmp>/verify_henon")
            sys.stdout.flush()
            r_build = subprocess.run(cmd_build, cwd=str(here), capture_output=True, text=True)
            if r_build.returncode != 0:
                if r_build.stdout:
                    print(r_build.stdout, end="")
                if r_build.stderr:
                    print(r_build.stderr, end="", file=sys.stderr)
                print("NOT VERIFIED")
                return 1

            if shutil.which("nm"):
                r_nm = subprocess.run(["nm", "-u", str(bin_path)], capture_output=True, text=True)
                require(r_nm.returncode == 0, "nm -u failed")
                bad = []
                for ln in r_nm.stdout.splitlines():
                    toks = ln.split()
                    if not toks:
                        continue
                    sym = toks[-1].split("@", 1)[0]
                    if sym in BANNED_SYMS:
                        bad.append(ln.strip())
                if bad:
                    print(f"[Audit] Unexpected symbols: {bad}")
                    print("NOT VERIFIED")
                    return 1
                print("[Audit] PASS: no banned libm/strtod symbols linked.")

            run_args = [
                "--threads", str(args.threads),
                "--U", str(u_n), str(u_d),
                "--L-Y", str(L_Y),
                "--L-H", str(L_H),
                "--L-d", str(L_D),
                "--L-eps", str(L_EPS),
                "--m-Y", str(M_Y),
                "--k-min", str(K_MIN),
                "--k-max", str(K_MAX),
                "--k-fb-min", str(K_FB_MIN),
                "--L-stop", str(L_STOP[0]), str(L_STOP[1]),
                "--lam-cap", str(LAM_CAP[0]), str(LAM_CAP[1]),
                "--rsp-fac", str(RSP_FAC[0]), str(RSP_FAC[1]),
                "--K1", str(K1),
                "--t-drop", str(T_DROP),
                "--min-du-shift", str(MIN_DU_SHIFT),
                "--ugen-fac", str(UGEN_FAC),
            ]
            if FB_T1_ONLY:
                run_args.append("--fb-t1-only")
            print(f"[Run] verify_henon {' '.join(run_args)}")
            sys.stdout.flush()

            cmd_run = [
                str(bin_path), *run_args,
                "--dump-cert", str(cert_path),
                "--dump-state", str(state_path),
            ]
            if args.save_graph:
                cmd_run.extend(["--dump-graph", str(graph_path)])
            r_run = subprocess.run(cmd_run, cwd=str(here), capture_output=True, text=True)
            print(r_run.stdout, end="")
            if r_run.stderr:
                print(r_run.stderr, end="", file=sys.stderr)
            expect = f"VERIFIED: h_top(F|_Lambda) <= {u_n}/{u_d}"
            if r_run.returncode != 0 or expect not in r_run.stdout.splitlines():
                print("NOT VERIFIED")
                return 1

            print(f"cert.txt (generated) sha256: {sha256_file(cert_path)}")
            print(f"state.bin (generated) sha256: {sha256_file(state_path)}")
            sys.stdout.flush()

            expected_params = {
                "L_Y": L_Y, "L_H": L_H, "L_d": L_D, "L_eps": L_EPS, "m_Y": M_Y,
                "k_min": K_MIN, "k_max": K_MAX, "k_fb_min": K_FB_MIN,
                "K1": K1, "t_drop": T_DROP, "min_du_shift": MIN_DU_SHIFT,
                "ugen_fac": UGEN_FAC, "fb_t1_only": 1 if FB_T1_ONLY else 0,
                "lstop": L_STOP, "lcap": LAM_CAP, "rsp": RSP_FAC,
            }
            cert = crosscheck.parse_and_check_cert(str(cert_path), u, expected_params)
            state = crosscheck.check_state_and_cover_exact(str(state_path), cert)
            sys.stdout.flush()

            if not args.skip_optional:
                try:
                    import flint  # noqa: F401
                    import mpmath  # noqa: F401
                    has_hp = True
                except ImportError:
                    has_hp = False
                if has_hp:
                    crosscheck.check_nodes_arb(state, cert, prec=args.prec)
                    sys.stdout.flush()
                    crosscheck.spot_check_mp(state, cert)
                else:
                    print("[Optional] SKIPPED: python-flint and/or mpmath not installed "
                          "(all proof-critical checks already passed in C++ and exact arithmetic).")

            if args.save_cert:
                shutil.copyfile(cert_path, args.save_cert)
            if args.save_state:
                shutil.copyfile(state_path, args.save_state)
            if args.save_graph:
                shutil.copyfile(graph_path, args.save_graph)

        print(f"[Total] {time.monotonic() - t0:.2f}s")
        print("VERIFIED")
        return 0
    except SystemExit as exc:
        if exc.code == 0:
            return 0
        print("NOT VERIFIED")
        return 1
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        print("NOT VERIFIED")
        return 1


if __name__ == "__main__":
    sys.exit(main())
