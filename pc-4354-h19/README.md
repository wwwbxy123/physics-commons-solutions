# Rigorous Upper Bounds on Ground-State Charge Order in the 2D Hubbard Model (H19, PC-4354)

This package proves and certifies improved upper bounds on the zero-temperature ground-state charge weight $W_L(q) = L^{-4} \langle |\sum_x e^{i q \cdot x} n_x|^2 \rangle$ (matching `chargeWeight` and `ChargeCeiling 8 B` in `Hubbard.lean`) for the periodic 2D square-lattice Hubbard model at $t = 1$, $t' = 0$, $U = 8$, $n = 7/8$, across all nonzero wavevectors $q = 2\pi k / L$ (including $q_L \to 0$) as $L \to \infty$.

| Wavevector class (mod $D_4$) | `best` $b$ | `best` $B = b^2$ | `best` $a$ | `acc_exact1` $b$ | `lean_exact` $b$ | Prior baseline $b$ |
|---|---|---|---|---|---|---|
| All nonzero $q$ (incl. $q_L \to 0$) | 0.11723 | 0.0137428729 | — | 0.11791 | 0.11955 | 0.1337 |
| All generic $q$ ($J \ge 3$) | 0.11723 | 0.0137428729 | 0.23446 | 0.11791 | 0.11955 | 0.1337 |
| $J = 2$: $(\pi, \pi)$ (size 1) | 0.06781 | 0.0045981961 | 0.06781 | 0.06781 | 0.07156 | 0.1337 |
| $J = 2$: $(\pi, 0)$ (size 2) | 0.09645 | 0.0093026025 | 0.09645 | 0.09793 | 0.10060 | 0.1337 |
| $J = 3$: $(2\pi/3, 0)$ (size 4) | 0.10372 | 0.0107578384 | 0.20744 | 0.10378 | 0.10617 | 0.1337 |
| $J = 3$: $(2\pi/3, 2\pi/3)$ (size 4) | 0.08632 | 0.0074511424 | 0.17264 | 0.08633 | 0.08815 | 0.1337 |
| $J = 4$: $(\pi/2, 0)$ (size 4) | 0.10535 | 0.0110986225 | 0.21070 | 0.10535 | 0.10738 | 0.1337 |
| $J = 4$: $(\pi/2, \pi/2)$ (size 4) | 0.09417 | 0.0088679889 | 0.18834 | 0.09417 | 0.09604 | 0.1337 |
| $J = 4$: $(\pi, \pi/2)$ (size 4) | 0.08142 | 0.0066292164 | 0.16284 | 0.08142 | 0.08341 | 0.1337 |
| All $J \ge 5$ (incl. $(\pi/4, 0)$, $q_L \to 0$) | 0.11723 | 0.0137428729 | 0.23446 | 0.11791 | 0.11955 | 0.1337 |

In exact rational form, `best` establishes `ChargeCeiling 8 (137428729 / 10000000000)` (verified $B_{\mathrm{all}} \le 0.01373841$, $b_{\mathrm{all}} \le 0.117211$); `acc_exact1` establishes `ChargeCeiling 8 (139027681 / 10000000000)`; `lean_exact` establishes `ChargeCeiling 8 (142922025 / 10000000000)`. This is a written proof with a certified numerical verifier, not a Lean formalization; the generic-$q$ named targets $a < 0.14$ ($b < 0.07$) and $a < 0.10$ ($b < 0.05$) remain open.

All certificates are energy-independent and cover $\mu \in [11/25, 267/100] = [0.44, 2.67]$. They are evaluated against three built-in published/accepted energy-input tables (`best`, `acc_exact1`, `lean_exact`), and any stronger certified rational energy table can be passed via `verify.py --energy-json` without re-solving.

## Method

1. **Finite-torus reduction (`PROOF.md` §2):** A 2D cosine-tent IMS localization on $(C_q, S_q)$ and a supporting-line grand-canonical pinning state reduce any asymptotic charge weight to an approximate ground state of $H_L - \mu_* N$ at $\mu_* \in \partial e(7/8)$ with energy density at most $E_{\mathrm{ub}}(\mu_*) = \min_i (e_{\mathrm{up}, i} - \mu_* (n_i - 7/8))$, with no $\mathbb{Z}^2$ weak-$*$ limit.
2. **Small orders $J = 2, 3, 4$ (`H19P`, `verify_sd_gs.cpp`, `PROOF.md` §4 & §6):** Windowed $J$-periodic plane-wave $(S, D)$ sum-of-squares certificates with windowed ground-state $K_p, K_h \succeq 0$ and stationarity, $\mathrm{SU}(2)$ arrow-diagram reduction, exact 2-limb integer Gram products (`gram_i64.cpp`), and diagonal Gershgorin closure, covering all 7 $D_4$-orbits of orders $2, 3, 4$ (with exact rational $J = 3$ hexagon and $J = 4$ octagon bounds).
3. **All orders $J \ge 5$ (`H19L`, `verify_loc.cpp`, `PROOF.md` §5):** Real-space $D_4$-irrep pointwise piecewise-linear certificates coupled to the translation-invariant average and $\lambda_e h_0$, with per-site $D_y$ residual absorption and a certified $O(1/J^2)$ midpoint-rule bound covering all $J \ge 5$ and all phases $\alpha$ (no external proposer).
4. **$\mu$-interval coverage (`verify.py`, `PROOF.md` §6):** Fixed-$Z$ affine and quadratic Bernstein $\mu$-intervals combined in exact `fractions.Fraction` arithmetic (zero floating-point arithmetic, zero `assert`).

## Contents

- `PROOF.md` — complete self-contained proof and prior-art comparison.
- `verify.py` — standard-library-only exact-rational verification driver.
- `propose_sd_gs.py` — untrusted `numpy`-only candidate factor proposer for `H19P` certificates.
- `verify_sd_gs.cpp`, `verify_loc.cpp`, `h19_common.hpp`, `iv.hpp` — standalone C++17 `FE_UPWARD` verifiers (zero `libm` transcendentals or `sqrt`).
- `gram_i64.cpp` — pure-integer exact 2-limb Gram kernel.
- `manifest.json`, `certs/*.h19p.xz`, `certs/*.h19l.xz` — certificate manifest (with compressed `sha256` and uncompressed `raw_sha256` digests) and XZ-compressed binary certificates.
- `check_output.txt` — full stdout of the clean-environment verification run.
- `log.md` — UTC-timestamped work log.
- `issue_draft.md` — submission issue template.

## Verification

Requirements: x86-64 Linux with `g++` (C++17, SSE2), Python 3 (with `numpy` installed for the untrusted helper `propose_sd_gs.py`; `verify.py` itself uses only the Python standard library). `verify.py` compiles into a temporary directory outside the package and makes zero writes inside the package directory.

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -I -B -W error verify.py
```

(Replace `python3` with the path to a Python 3 interpreter that has `numpy` if the system `python3` does not. Pass `--build-dir <dir>` to select an existing writable directory outside the package for compiled binaries and temporary decompressed certificates. Also works with `-O`.)

On the reference x86-64 Linux run (GCC 15.2.0, Python 3.13.18, NumPy 2.5.5, with the thread-count variables above plus `BLIS_NUM_THREADS=1` and `propose_sd_gs.py` piped to `verify_sd_gs`), full verification of all 19 certificates (46,785,052 bytes compressed, 103,583,898 bytes uncompressed; 47.1 MB total package) completed in 13:56.61 wall time (829.58 s user, 29.93 s sys, 102% CPU) with 343,340 KiB (335.3 MiB) peak RSS, exit code 0, and empty stderr.

To evaluate an additional certified rational energy table (all values as exact `"p/q"` strings, no JSON floats):

```bash
python3 -I -B -W error verify.py --energy-json extra_energies.json
```

Exit codes: `0` (`VERIFIED`), `1` (`NOT VERIFIED`), `2` (invalid CLI arguments).

## Sources and Attribution

- `OpenRSI-Foundation/hubbard-2d-lean`, commit `a1992a2d6795ab26172d34e8d69c8484cf523824` (`H19-charge-ceiling`, `H13-energy-lower`, `H13-energy-upper`, `Hubbard.lean`).
- `wjw12/hubbard-2d-certificates`, commit `c43a1b6b6427d4540026e29dc2217a52161fd24f` (tag `v9`), accepted Physics Commons submissions `#5660`, `#5902`, `#7031`, and `#7079` (energy upper bounds and plane-wave Toeplitz / 3-point $\mu$-interval ideas).
- Accepted Physics Commons submission `#6406` (`iv.hpp` `FE_UPWARD` interval header, adapted and hardened here).
- Open, unaccepted submission `#7971` (labeled `needs-changes` as of 2026-12-26; claiming $b \le 0.12854702$ at $q = (\pi, \pi)$ only) was read solely as an issue summary; its repository and proof were not opened or consulted.
