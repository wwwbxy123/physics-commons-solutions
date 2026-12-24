#!/usr/bin/env python3
"""End-to-end verification driver for PC-090685 (hard hexagons on T):
  proves the existence of at least three pairwise mutually singular Gibbs
  measures for every activity z >= z_0 (hence a_c(T) <= z_0).

Steps:
  1. Print SHA-256 digests of all proof-critical source files and run mandatory
     exact-Fraction / exact-integer elementary checks (three-base-phase Shift
     Lemma, unit-triangle shielding equivalence, exact 1.0 cut-edge
     factorization, and exhaustive edge-automaton checks on Lx = 9, 12, and 15).
  2. Compile verify_hex.cpp from source into a temporary directory with strict
     IEEE-754 directed-rounding flags, and audit undefined symbols (no libm
     log/exp/pow/fma/trig/hypot/round/floor/ceil/strtod/atof).
  3. Run verify_hex from scratch (no external data files), writing selftest.txt
     and cert.txt into the temporary directory.
  4. Run mandatory stdlib-only exact checks on selftest.txt and cert.txt
     (including exact covering of [z_0, +inf), exact-integer DP verification of
     D_lo <= D(z_b) on every finite interval, exact-Fraction scalar/CW bounds,
     subport completeness, and certified rational-sqrt replay of every SUB row).
  5. If python-flint and mpmath are installed (and --skip-optional is not set),
     run independent arb (at --prec bits) and 50-digit mpmath cross-checks.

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

# Default certified target and interval partition covering [Z0, +inf).
# Each tuple is (h, Lx, za_n, za_d, zb_n, zb_d, L0, M0); (0, 1) denotes +inf.
Z0_NUM, Z0_DEN = 100, 1
DEFAULT_INTERVALS = (
    (9, 12, 100, 1, 130, 1, 2, 3),
    (9, 12, 130, 1, 300, 1, 2, 3),
    (6, 12, 300, 1, 0, 1, 2, 3),
)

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


def build_intervals_for_z0(z0_n: int, z0_d: int) -> list:
    """Return the default partition, or prepend/adjust when a custom --z0 is passed."""
    z0 = Fraction(z0_n, z0_d)
    d0 = Fraction(Z0_NUM, Z0_DEN)
    if z0 == d0:
        return list(DEFAULT_INTERVALS)
    if z0 < d0:
        first = DEFAULT_INTERVALS[0]
        return [(first[0], first[1], z0_n, z0_d, first[2], first[3], first[6], first[7]),
                *DEFAULT_INTERVALS]
    out = []
    for iv in DEFAULT_INTERVALS:
        if iv[4] == 0 or Fraction(iv[4], iv[5]) > z0:
            out.append(iv)
    return out


def main() -> int:
    t0 = time.monotonic()
    here = Path(__file__).resolve().parent
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(here))
    import crosscheck  # noqa: E402
    require = crosscheck.require

    ap = crosscheck.StrictArgumentParser(
        description="Verify PC-090685 non-uniqueness of hard-hexagon Gibbs measures for z >= z_0.",
        allow_abbrev=False,
    )
    ap.add_argument("--threads", type=int, default=2, help="Worker threads (default: 2)")
    ap.add_argument("--cxx", default=os.environ.get("CXX", "g++"), help="C++17 compiler")
    ap.add_argument("--z0", type=int, nargs=2, default=[Z0_NUM, Z0_DEN], metavar=("NUM", "DEN"),
                    help="Target rational lower endpoint NUM/DEN")
    ap.add_argument("--prec", type=int, default=128,
                    help="Optional arb cross-check precision in bits (default: 128)")
    ap.add_argument("--skip-optional", action="store_true",
                    help="Skip optional flint/mpmath cross-checks")
    ap.add_argument("--save-cert", default="", help="Optional path to save cert.txt")

    try:
        args = ap.parse_args()
        require(1 <= args.threads <= 64, "--threads must be in [1, 64]")
        require(64 <= args.prec <= 1024, "--prec must be in [64, 1024]")
        z0_n, z0_d = args.z0
        require(1 <= z0_n <= crosscheck.MAX_Q and 1 <= z0_d <= crosscheck.MAX_Q and z0_n >= z0_d,
                "--z0 requires 1 <= DEN <= NUM <= 10^12")
        z0 = Fraction(z0_n, z0_d)
        ivs = build_intervals_for_z0(z0_n, z0_d)
        require(len(ivs) >= 1, "empty interval partition")

        for name in ("iv.hpp", "verify_hex.cpp", "crosscheck.py", "verify.py"):
            print(f"{name} sha256: {sha256_file(here / name)}")

        crosscheck.check_elementary_exact()
        sys.stdout.flush()

        with tempfile.TemporaryDirectory(prefix="pc90685_verify_") as td:
            bin_path = Path(td) / "verify_hex"
            cert_path = Path(td) / "cert.txt"
            st_path = Path(td) / "selftest.txt"

            flags = [
                "-O3", "-std=c++17", "-pthread",
                "-frounding-math", "-ffp-contract=off", "-fno-fast-math",
                "-fsigned-zeros", "-Wall", "-Wextra", "-Werror",
            ]
            cmd_build = [args.cxx, *flags, "verify_hex.cpp", "-o", str(bin_path)]
            print(f"[Build] {args.cxx} {' '.join(flags)} verify_hex.cpp -o <tmp>/verify_hex")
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

            run_args = ["--threads", str(args.threads), "--z0", str(z0_n), str(z0_d)]
            for iv in ivs:
                run_args.append("--iv")
                run_args.extend(str(v) for v in iv)
            print(f"[Run] verify_hex --threads {args.threads} --z0 {z0_n} {z0_d} "
                  f"({len(ivs)} intervals)")
            sys.stdout.flush()

            cmd_run = [
                str(bin_path), *run_args,
                "--selftest-dump", str(st_path),
                "--dump-cert", str(cert_path),
            ]
            r_run = subprocess.run(cmd_run, cwd=str(here), capture_output=True, text=True)
            print(r_run.stdout, end="")
            if r_run.stderr:
                print(r_run.stderr, end="", file=sys.stderr)
            expect = f"VERIFIED: non-uniqueness for all z >= {z0_n}/{z0_d}"
            if r_run.returncode != 0 or expect not in r_run.stdout.splitlines():
                print("NOT VERIFIED")
                return 1

            print(f"selftest.txt (generated) sha256: {sha256_file(st_path)}")
            print(f"cert.txt (generated) sha256: {sha256_file(cert_path)}")
            sys.stdout.flush()

            crosscheck.check_selftest_dump(str(st_path))
            cert_ivs = crosscheck.parse_and_check_cert(str(cert_path), z0, ivs)
            sys.stdout.flush()

            if not args.skip_optional:
                try:
                    import flint  # noqa: F401
                    import mpmath  # noqa: F401
                    has_hp = True
                except ImportError:
                    has_hp = False
                if has_hp:
                    crosscheck.check_optional_hp(cert_ivs, prec=args.prec)
                else:
                    print("[Optional] SKIPPED: python-flint and/or mpmath not installed "
                          "(all proof-critical checks already passed in C++ and exact arithmetic).")

            if args.save_cert:
                shutil.copyfile(cert_path, args.save_cert)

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
