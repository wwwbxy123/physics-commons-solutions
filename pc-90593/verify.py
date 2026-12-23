#!/usr/bin/env python3
"""End-to-end verification driver for PC-90593 (release_v1):
  lambda_1(mu) >= 147/200 = 0.735

Steps:
  1. Compile verify_lorenz.cpp from source into a temporary directory using
     strict IEEE-754 directed-rounding flags (does not modify this folder).
  2. Run verify_lorenz on spec.txt with --target 147 200 --lw-tol 0.15,
     writing the generated edge/potential certificate to the temporary directory.
  3. Independently verify the ribbon geometry and the entire potential-function
     certificate in exact arbitrary-precision rational arithmetic
     (Python standard library fractions.Fraction).
  4. If python-flint and mpmath are installed, also run the independent 200-bit
     arb + 60-digit mpmath.iv saddle-tower check and 40-digit mpmath direct-ODE
     spot checks (including cell corners and extreme cone boundaries).
  5. Verify the exact integer inequality 9 * 1201 < 104^2 (for the baseline
     upper bound (sqrt(1201) - 11)/2 - 8/3 < 55/6) and the discriminant of the
     derivative of the characteristic polynomial of Df(C^+-).

Prints a final line "VERIFIED" (exit 0) or "NOT VERIFIED" (exit 1).
"""

import argparse
from fractions import Fraction
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

def require(cond, msg="check failed"):
    if not cond:
        raise RuntimeError(msg)


TARGET_NUM = 147
TARGET_DEN = 200
LW_TOL = "0.15"
ODE_TOL = "1e-9"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_elementary_rationals(target_num: int, target_den: int) -> None:
    require(target_num > 0 and target_den > 0, 'target_num > 0 and target_den > 0')
    # 1. Baseline upper bound: (sqrt(1201) - 11)/2 - 8/3 = (3*sqrt(1201) - 49)/6 < 55/6
    #    <=> 3*sqrt(1201) < 104 <=> 9*1201 < 104^2.
    require(9 * 1201 == 10809 < 10816 == 104 * 104, '9 * 1201 == 10809 < 10816 == 104 * 104')
    # 2. target < (sqrt(1201) - 11)/2 (since 34^2 = 1156 < 1201 => (sqrt(1201)-11)/2 > 23/2 > 11).
    require(34 * 34 == 1156 < 1201, '34 * 34 == 1156 < 1201')
    require(Fraction(target_num, target_den) < Fraction(23, 2), 'target < 23/2')
    # 3. C^+- characteristic polynomial p(lam) = lam^3 + (41/3)*lam^2 + (304/3)*lam + 1440:
    #    p'(lam) = 3*lam^2 + (82/3)*lam + 304/3 has discriminant (82/3)^2 - 4*3*(304/3) = -4220/9 < 0.
    disc = Fraction(82, 3) ** 2 - 4 * 3 * Fraction(304, 3)
    require(disc == Fraction(-4220, 9) < 0, 'disc == Fraction(-4220, 9) < 0')
    # 4. Leonov et al. Theorem 3(2) condition sigma*rho > (beta + 1)*(beta + sigma):
    sigma, rho, beta = Fraction(10), Fraction(28), Fraction(8, 3)
    require(rho > 1 and sigma > 7 and 0 < beta < 4, 'rho > 1 and sigma > 7 and 0 < beta < 4')
    require(sigma * rho > (beta + 1) * (beta + sigma), 'sigma * rho > (beta + 1) * (beta + sigma)')
    # 5. Exact check (8/3)*27 == 72 and k1 + k2 == 9/10, k1*k2 == -14/5, (k1-k2)^2 == 1201/100.
    require(beta * 27 == 72, 'beta * 27 == 72')
    require(Fraction(81 - 1201, 400) == Fraction(-14, 5), 'Fraction(81 - 1201, 400) == Fraction(-14, 5)')
    require(Fraction(1201, 100) == Fraction(1201, 400) * 4, 'Fraction(1201, 100) == Fraction(1201, 400) * 4')
    print("[Elementary] PASS: exact rational checks (C^+- discriminant -4220/9 < 0, "
          f"9*1201 = 10809 < 10816, {target_num}/{target_den} < 23/2 < lambda_1(0), Leonov hypotheses).")


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify PC-90593 lower bound lambda_1 >= 147/200.")
    ap.add_argument("--threads", type=int, default=2, help="Number of worker threads (default: 2)")
    ap.add_argument("--cxx", default=os.environ.get("CXX", "g++"), help="C++17 compiler (default: g++)")
    ap.add_argument("--target-num", type=int, default=TARGET_NUM)
    ap.add_argument("--target-den", type=int, default=TARGET_DEN)
    ap.add_argument("--skip-optional", action="store_true", help="Skip optional flint/mpmath cross-checks")
    ap.add_argument("--save-cert", default="", help="Optional output path to save generated cert.txt")
    args = ap.parse_args()

    here = Path(__file__).resolve().parent
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(here))
    import crosscheck  # noqa: E402

    try:
        spec_file = here / "spec.txt"
        print(f"spec.txt sha256: {sha256_file(spec_file)}")
        for name in ("iv.hpp", "lorenz_ode.hpp", "verify_lorenz.cpp", "crosscheck.py", "verify.py"):
            print(f"{name} sha256: {sha256_file(here / name)}")

        check_elementary_rationals(args.target_num, args.target_den)

        with tempfile.TemporaryDirectory(prefix="pc90593_verify_") as td:
            bin_path = Path(td) / "verify_lorenz"
            cert_path = Path(td) / "cert.txt"

            cmd_build = [
                args.cxx, "-O3", "-std=c++17", "-pthread",
                "-frounding-math", "-ffp-contract=off", "-fno-fast-math",
                "-fsigned-zeros", "-Wall", "-Wextra", "-Werror",
                "verify_lorenz.cpp", "-o", str(bin_path),
            ]
            print(f"[Build] {args.cxx} -O3 -std=c++17 -pthread -frounding-math "
                  "-ffp-contract=off -fno-fast-math -fsigned-zeros -Wall -Wextra -Werror "
                  "verify_lorenz.cpp -o <tmp>/verify_lorenz")
            sys.stdout.flush()
            r_build = subprocess.run(cmd_build, cwd=str(here), capture_output=True, text=True)
            if r_build.returncode != 0:
                print(r_build.stdout)
                print(r_build.stderr, file=sys.stderr)
                print("NOT VERIFIED")
                return 1

            # Optional binary symbol audit (no libm log/exp/pow/fma/sin/cos).
            if shutil.which("nm"):
                r_nm = subprocess.run(["nm", "-u", str(bin_path)], capture_output=True, text=True)
                bad = [ln.strip() for ln in r_nm.stdout.splitlines()
                       if any(f" {fn}@" in ln for fn in ("log", "exp", "pow", "fma", "sin", "cos"))]
                if bad:
                    print(f"[Audit] Unexpected libm symbols: {bad}")
                    print("NOT VERIFIED")
                    return 1
                print("[Audit] PASS: no libm log/exp/pow/fma/sin/cos symbols linked.")

            cmd_run = [
                str(bin_path), "spec.txt",
                "--threads", str(args.threads),
                "--target", str(args.target_num), str(args.target_den),
                "--lw-tol", LW_TOL,
                "--ode-tol", ODE_TOL,
                "--dump-cert", str(cert_path),
            ]
            print(f"[Run] verify_lorenz spec.txt --threads {args.threads} "
                  f"--target {args.target_num} {args.target_den} "
                  f"--lw-tol {LW_TOL} --ode-tol {ODE_TOL}")
            sys.stdout.flush()
            r_run = subprocess.run(cmd_run, cwd=str(here), capture_output=True, text=True)
            print(r_run.stdout, end="")
            if r_run.stderr:
                print(r_run.stderr, end="", file=sys.stderr)
            if r_run.returncode != 0 or f"VERIFIED: lambda_1 >= {args.target_num}/{args.target_den}" not in r_run.stdout:
                print("NOT VERIFIED")
                return 1

            print(f"cert.txt (generated) sha256: {sha256_file(cert_path)}")
            if args.save_cert:
                shutil.copyfile(cert_path, args.save_cert)

            # Mandatory stdlib exact-Fraction checks.
            spec = crosscheck.parse_spec(str(spec_file))
            crosscheck.check_ribbon_exact(spec)
            a_frac, gm, te, reg = crosscheck.check_cert_exact(str(cert_path), spec)
            require(a_frac == Fraction(args.target_num, args.target_den), 'a_frac == Fraction(args.target_num, args.target_den)')

            # Optional independent high-precision checks (python-flint + mpmath).
            if not args.skip_optional:
                try:
                    import flint  # noqa: F401
                    import mpmath  # noqa: F401
                    has_hp = True
                except ImportError:
                    has_hp = False
                if has_hp:
                    crosscheck.check_tower_arb(spec, a_frac, gm, te)
                    crosscheck.spot_check_ode_mp(spec, reg, a_frac)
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
