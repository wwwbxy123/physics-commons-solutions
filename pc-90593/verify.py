#!/usr/bin/env python3
"""End-to-end verification driver for PC-90593:
  rigorous two-sided rational enclosure a <= lambda_1(mu) <= b
  of the largest Lyapunov exponent of the classical Lorenz attractor,
  together with the uniform lower bound lambda_1(nu) >= a0.

Steps:
  1. Print SHA-256 digests of all proof-critical source and input files and
     verify exact integer/rational identities (Lemma 2.2, iv.hpp series
     remainder bounds, enclosure width, and lambda_3 = -41/3 - lambda_1).
  2. Compile verify_lorenz.cpp from source into a temporary directory using
     strict IEEE-754 directed-rounding flags (does not modify this folder),
     and audit undefined symbols (no libm log/exp/pow/fma/sin/cos/tan/hypot/llround).
  3. Run verify_lorenz on spec.txt from scratch, writing the generated
     certificate (cert.txt) and 1-step table (table.bin) to the temporary directory.
  4. Independently verify Condition (R), Condition (P), exact [0, 1]^2 leaf
     tiling of all K - 1 regular cells, collapsed-graph consistency, and
     Collatz-Wielandt certificate metadata in exact fractions.Fraction
     arithmetic (Python standard library only).
  5. If python-flint and mpmath are installed, also run the independent
     200-bit arb + 60-digit mpmath.iv saddle-tower check of (T1)-(T6) and
     all tower edges, independent 128-bit arb recomputation of selected
     stopping-time matrix rows (M * V)_r / V_r < 1, and 40-digit mpmath
     direct-ODE spot checks.

Prints a final line "VERIFIED" (exit 0) or "NOT VERIFIED" (exit 1).
"""

import argparse
from fractions import Fraction
import hashlib
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


def require(cond, msg="check failed"):
    if not cond:
        raise RuntimeError(msg)


# Default certified parameters (Theorem 1.1 and Theorem 1.2).
A0_NUM, A0_DEN = 3, 4
TLO_NUM, TLO_DEN = -3, 20
A_NUM, A_DEN = 1803, 2000
THI_NUM, THI_DEN = 3, 20
B_NUM, B_DEN = 1819, 2000

ODE_TOL = "1e-10"
PHI_PT_TOL = "0.00008"
PHI_SUB_TOL = "0.00005"
BLUR_TOL = "5e-7"
BLUR_CAP = "2e-5"
MACRO_M = 6400
L_STOP = "6.0"
K_MAX = 60
SEG_DX = "0.0003"
MAX_BINS = 20000
PSI_STOP = "-16.0"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_elementary_rationals(
    here: Path,
    a0: Fraction, t_lo: Fraction, a: Fraction, t_hi: Fraction, b: Fraction,
) -> None:
    require(a0 > 0 and 0 < a <= b, "require a0 > 0 and 0 < a <= b")
    require(t_lo < 0 and 0 < t_hi <= 1, "require t_lo < 0 and 0 < t_hi <= 1")
    # 1. Origin eigenvalues: 34^2 < 1201 < 35^2 => mu_1 > 23/2 > 8/3, mu_2 < -45/2 < -8/3.
    require(34 * 34 == 1156 < 1201 < 1225 == 35 * 35, "sqrt(1201) bracket")
    require(a0 < Fraction(23, 2) and a < Fraction(23, 2), "a0, a < 23/2")
    require(Fraction(8, 3) < Fraction(23, 2) and Fraction(-45, 2) < Fraction(-8, 3),
            "origin eigenvalue ordering")
    # 2. C^+- characteristic polynomial chi(lam) = lam^3 + (41/3) lam^2 + (304/3) lam + 1440:
    #    chi'(lam) = 3 lam^2 + (82/3) lam + 304/3 has discriminant -4220/9 < 0.
    disc = Fraction(82, 3) ** 2 - 4 * 3 * Fraction(304, 3)
    require(disc == Fraction(-4220, 9) < 0, "C^+- discriminant")
    # 3. Exact Lorenz identities and baseline comparison 9 * 1201 < 104^2.
    sigma, rho, beta = Fraction(10), Fraction(28), Fraction(8, 3)
    require(sigma + 1 + beta == Fraction(41, 3), "divergence")
    require(beta * 27 == 72, "(8/3)*27 == 72")
    require(Fraction(81 - 1201, 400) == Fraction(-14, 5), "k1*k2 == -14/5")
    require(Fraction(1201, 100) == Fraction(1201, 400) * 4, "(k1-k2)^2 == 1201/100")
    require(9 * 1201 == 10809 < 10816 == 104 * 104, "9*1201 < 104^2")
    # 4. Absorbing ellipsoid identity in Lemma 2.1: 160/3 * 28^2 == 125440/3.
    require(Fraction(160, 3) * 28 * 28 == Fraction(125440, 3), "Lemma 2.1 constant")
    require(Fraction(160, 3) * 2 * 28 == Fraction(8960, 3), "Lemma 2.1 linear term")
    # 5. iv.hpp series orders and exact remainder inequalities (matched against iv.hpp).
    iv_src = (here / "iv.hpp").read_text(encoding="utf-8")
    require(re.search(r"constexpr int K = 22;", iv_src) is not None, "iv.hpp atanh K=22")
    require(re.search(r"constexpr int K = 18;", iv_src) is not None, "iv.hpp exp K=18")
    require(Fraction(1, 1) / (1 - Fraction(1, 2) / 19) <= 2, "iv_exp geometric factor")
    require(Fraction(1, 2) ** 18 / math.factorial(18) < Fraction(6, 10 ** 22), "iv_exp rem")
    require(Fraction(1, 3) ** 45 < Fraction(4, 10 ** 22), "iv_two_atanh rem")
    # 6. Enclosure width and third exponent lambda_3 = -41/3 - lambda_1.
    width = b - a
    l3_lo = Fraction(-41, 3) - b
    l3_hi = Fraction(-41, 3) - a
    require(l3_lo <= l3_hi < Fraction(-41, 3), "lambda_3 bounds")
    m_tag = " <= 1/100" if width <= Fraction(1, 100) else (" <= 1/10" if width <= Fraction(1, 10) else "")
    print(
        f"[Elementary] PASS: exact rational checks (C^+- disc -4220/9 < 0, "
        f"a0={a0} < 23/2, width b-a={width} ({float(width):.6f}){m_tag}, "
        f"lambda_3 in [{l3_lo}, {l3_hi}], iv.hpp K=18/22 bounds)."
    )


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Verify PC-90593 rigorous enclosure a <= lambda_1(mu) <= b."
    )
    ap.add_argument("--threads", type=int, default=2, help="Worker threads (default: 2)")
    ap.add_argument("--cxx", default=os.environ.get("CXX", "g++"), help="C++17 compiler")
    ap.add_argument("--a0", type=int, nargs=2, default=[A0_NUM, A0_DEN], metavar=("NUM", "DEN"))
    ap.add_argument("--lower", type=int, nargs=4, default=[TLO_NUM, TLO_DEN, A_NUM, A_DEN],
                    metavar=("T_NUM", "T_DEN", "A_NUM", "A_DEN"))
    ap.add_argument("--upper", type=int, nargs=4, default=[THI_NUM, THI_DEN, B_NUM, B_DEN],
                    metavar=("T_NUM", "T_DEN", "B_NUM", "B_DEN"))
    ap.add_argument("--skip-optional", action="store_true",
                    help="Skip optional flint/mpmath cross-checks")
    ap.add_argument("--save-cert", default="", help="Optional path to save generated cert.txt")
    ap.add_argument("--save-table", default="", help="Optional path to save generated table.bin")
    args = ap.parse_args()

    here = Path(__file__).resolve().parent
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(here))
    import crosscheck  # noqa: E402

    try:
        require(args.threads >= 1, "--threads must be >= 1")
        a0_n, a0_d = args.a0
        tlo_n, tlo_d, a_n, a_d = args.lower
        thi_n, thi_d, b_n, b_d = args.upper
        require(a0_d > 0 and tlo_d > 0 and a_d > 0 and thi_d > 0 and b_d > 0,
                "denominators must be positive")
        a0 = Fraction(a0_n, a0_d)
        t_lo = Fraction(tlo_n, tlo_d)
        a = Fraction(a_n, a_d)
        t_hi = Fraction(thi_n, thi_d)
        b = Fraction(b_n, b_d)

        spec_file = here / "spec.txt"
        for name in ("spec.txt", "iv.hpp", "lorenz_xw.hpp", "verify_lorenz.cpp",
                     "crosscheck.py", "verify.py"):
            print(f"{name} sha256: {sha256_file(here / name)}")

        check_elementary_rationals(here, a0, t_lo, a, t_hi, b)

        with tempfile.TemporaryDirectory(prefix="pc90593_verify_") as td:
            bin_path = Path(td) / "verify_lorenz"
            cert_path = Path(td) / "cert.txt"
            table_path = Path(td) / "table.bin"

            flags = [
                "-O3", "-std=c++17", "-pthread",
                "-frounding-math", "-ffp-contract=off", "-fno-fast-math",
                "-fsigned-zeros", "-Wall", "-Wextra", "-Werror",
            ]
            cmd_build = [args.cxx, *flags, "verify_lorenz.cpp", "-o", str(bin_path)]
            print(f"[Build] {args.cxx} {' '.join(flags)} verify_lorenz.cpp -o <tmp>/verify_lorenz")
            sys.stdout.flush()
            r_build = subprocess.run(cmd_build, cwd=str(here), capture_output=True, text=True)
            if r_build.returncode != 0:
                print(r_build.stdout)
                print(r_build.stderr, file=sys.stderr)
                print("NOT VERIFIED")
                return 1

            if shutil.which("nm"):
                r_nm = subprocess.run(["nm", "-u", str(bin_path)], capture_output=True, text=True)
                banned = ("log", "exp", "pow", "fma", "sin", "cos", "tan", "hypot", "llround")
                bad = [ln.strip() for ln in r_nm.stdout.splitlines()
                       if any(f" {fn}@" in ln for fn in banned)]
                if bad:
                    print(f"[Audit] Unexpected libm symbols: {bad}")
                    print("NOT VERIFIED")
                    return 1
                print("[Audit] PASS: no libm log/exp/pow/fma/sin/cos/tan/hypot/llround symbols linked.")

            run_args = [
                "spec.txt",
                "--threads", str(args.threads),
                "--a0", str(a0_n), str(a0_d),
                "--lower", str(tlo_n), str(tlo_d), str(a_n), str(a_d),
                "--upper", str(thi_n), str(thi_d), str(b_n), str(b_d),
                "--ode-tol", ODE_TOL,
                "--phi-pt-tol", PHI_PT_TOL,
                "--phi-sub-tol", PHI_SUB_TOL,
                "--blur-tol", BLUR_TOL,
                "--blur-cap", BLUR_CAP,
                "--M", str(MACRO_M),
                "--L-stop", L_STOP,
                "--k-max", str(K_MAX),
                "--seg-dx", SEG_DX,
                "--max-bins", str(MAX_BINS),
                "--psi-stop", PSI_STOP,
            ]
            print(f"[Run] verify_lorenz {' '.join(run_args)}")
            sys.stdout.flush()
            cmd_run = [
                str(bin_path), *run_args,
                "--dump-cert", str(cert_path),
                "--save-table", str(table_path),
            ]
            r_run = subprocess.run(cmd_run, cwd=str(here), capture_output=True, text=True)
            print(r_run.stdout, end="")
            if r_run.stderr:
                print(r_run.stderr, end="", file=sys.stderr)
            expect = f"VERIFIED: {a_n}/{a_d} <= lambda_1 <= {b_n}/{b_d}"
            if r_run.returncode != 0 or expect not in r_run.stdout.splitlines():
                print("NOT VERIFIED")
                return 1

            print(f"cert.txt (generated) sha256: {sha256_file(cert_path)}")
            print(f"table.bin (generated) sha256: {sha256_file(table_path)}")
            sys.stdout.flush()
            if args.save_cert:
                shutil.copyfile(cert_path, args.save_cert)
            if args.save_table:
                shutil.copyfile(table_path, args.save_table)

            # Mandatory stdlib exact-Fraction checks.
            spec = crosscheck.parse_spec(str(spec_file))
            rib = crosscheck.check_ribbon_exact(spec)
            cert = crosscheck.check_cert_exact(str(cert_path), spec, rib)
            require(
                cert["a0"] == a0 and cert["t_lo"] == t_lo and cert["a"] == a
                and cert["t_hi"] == t_hi and cert["b"] == b,
                "certificate targets mismatch requested targets",
            )
            table = crosscheck.load_and_check_table_exact(str(table_path), spec, cert)
            sys.stdout.flush()

            # Optional independent high-precision checks (python-flint + mpmath).
            if not args.skip_optional:
                try:
                    import flint  # noqa: F401
                    import mpmath  # noqa: F401
                    has_hp = True
                except ImportError:
                    has_hp = False
                if has_hp:
                    crosscheck.check_tower_arb(spec, cert)
                    sys.stdout.flush()
                    crosscheck.check_matrix_rows_arb(spec, cert, table)
                    sys.stdout.flush()
                    crosscheck.spot_check_ode_mp(spec, table)
                else:
                    print("[Optional] SKIPPED: python-flint and/or mpmath not installed "
                          "(all proof-critical checks already passed in C++ and exact Fraction).")

        print("VERIFIED")
        return 0
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        print("NOT VERIFIED")
        return 1


if __name__ == "__main__":
    sys.exit(main())
