# PC-90357: Transverse Instability Threshold for the Axial Pulse in the Exponential Square Lattice

This package contains a self-contained computer-assisted proof resolving Physics Commons problem PC-90357 (issue #3302) in the affirmative.

## Result

For the linearized relative Floquet map $M_{\kappa,\ell}$ ($\kappa > 0$, $\ell = 4\sin^2(q/2) \in (0, 4]$) of the axial line pulse $u_{n,m}(t) = \log(1 + \sinh^2\kappa\,\operatorname{sech}^2(\tau - \kappa n))$ on the scalar exponential square lattice $\partial_t^2 u_{n,m} = (\Delta_n + \Delta_m)e^{u_{n,m}}$, there exists a real-analytic function $K : (0, 4) \to (25/2, \infty)$ and a unique $\ell_* \in (0, 4)$ such that:

- $\lim_{\ell \to 0^+} K(\ell) = \lim_{\ell \to 4^-} K(\ell) = +\infty$;
- $K'(\ell) < 0$ on $(0, \ell_*)$, $K'(\ell_*) = 0$, $K'(\ell) > 0$ on $(\ell_*, 4)$, and $K''(\ell) > 0$ on $[3/2, 5/2]$;
- $\ell_* \in (1.99855, 1.99857)$, $K(\ell_*) \in (12.910387, 12.910394)$, and $K(2) \in (12.910, 12.911)$;
- $M_{\kappa,\ell}$ has an eigenvalue $\mu$ with $|\mu| > 1$ on $\ell^2(\mathbb{Z}; \mathbb{C}^2)$ if and only if $0 < \ell < 4$ and $\kappa > K(\ell)$ (in particular, no growth at $\ell = 4$ or at $\kappa = K(\ell)$);
- whenever $0 < \ell < 4$ and $\kappa > K(\ell)$, the eigenvalue in $\{|\mu| > 1\}$ is unique, real, strictly less than $-1$, and algebraically simple on $\ell^2(\mathbb{Z}; \mathbb{C}^2)$.

## Method

The proof partitions $\kappa \in (0, \infty)$ into three regimes. On $\kappa \in (0, 10]$ (Regime I), exterior eigenvalues are ruled out by Riesz continuation from the anchor $(1/8, 4)$ across five exponentially weighted spaces $X_{2, e^{\alpha\kappa}}$ ($\alpha \in \{1, 3/4, 1/2, 5/16, 1/4\}$): a scalar symbol bound covers small-$\kappa$ outer frequencies, an exact dual-pairing splitting identity paired with a Grushin parabolic-ray Cauchy bound covers the singular corner near $(\lambda, \ell) = (0, 0)$, and an adaptive 3D Birman–Schwinger scan in a Legendre-derived orthonormal basis of $L^2(\mathbb{R})$ with first-order linearized operator-norm certificates covers the remaining compact boxes. On $\kappa \in [10, 26]$ (Regime II), a certified five-block supersolution at weight $r = 16$ bounds the difference between the full $2 \times 2$ Schur determinant $f$ and its three-site truncation $f_3$ on complex polydisks, while a validated second-order $(\kappa, \ell)$-jet ODE integrator encloses $f_3$ across $[10, 26] \times [0, 4]$ and at refined bracket points. On $\kappa \in [26, \infty)$ (Regime III), the same five-block supersolution with a monotone scaling bound in $\kappa$ compares $f$ directly with the exact one-site scattering determinant $f_1$. No external certificate file is used; every table and box is generated and checked from scratch.

## Files

- `PROOF.md` — complete mathematical proof, computational verification details, certified output tables, relation to earlier work, scope, and references.
- `verify.py` — top-level driver (Python 3 + `python-flint`): audits `iv.hpp` and `verify_core.cpp`, runs exact `Fraction` and `arb`/`acb` stages [1]–[3], compiles and runs `verify_core.cpp` (stage [4]), and audits all box partitions and Regime II inequalities (stage [5]).
- `iv.hpp` — self-contained IEEE-754 binary64 real and complex interval arithmetic under permanent `FE_UPWARD` with no `libm` transcendental calls.
- `verify_core.cpp` — C++17 directed-rounding kernel for Parts A0, A1, A2, and B (plus `BP` bracket points).
- `check_output.txt` — verbatim stdout of the full verification run ending in `VERIFIED`.
- `README.md` — this file.
- `log.md` — UTC-dated work log, including failed and abandoned attempts.

## How to Run

Requirements: `x86_64` Linux (SSE2, IEEE-754 binary64), Python 3 (tested with Python 3.13.18), `python-flint` (tested with 0.9.0), and a C++17 compiler supporting `-frounding-math` and SSE2 flags (tested with `g++` 15.2.0); `nm` is used when available to verify that no forbidden `libm` symbols are linked.

From this directory, run:

```sh
python3 -u -W error -I -B -O verify.py --threads 2 --prec 256
```

The program compiles `verify_core.cpp` into a temporary directory, runs all five stages, and prints `VERIFIED` (exit code `0`) on success or `NOT VERIFIED` (exit code `1`) on failure. On the test machine (2 threads, `nice -n 10`), the recorded run in `check_output.txt` completed in `1506.091s` (about 25 minutes) with peak RSS `341156` KiB (about 333 MiB, including compilation) and empty stderr. Optional flags:

- `--threads N` — number of C++ worker threads (`1..16`, default `2`). For a fixed `--prec`, output (apart from `config:` and `elapsed:`) and the box dump are deterministic and independent of thread count.
- `--prec P` — `arb`/`acb` working precision in bits (`>= 64`, default `256`; Stage [1] checks the `LN2`/`PI`/`PI2` brackets at `max(P, 128)` bits and Stage [3] uses `max(P, 256)` bits).
- `--cxx PATH` — C++17 compiler executable (default `g++`).
- `--save-dump PATH` — save a copy of the certified box dump for inspection or re-auditing with `--check-dump PATH` (which prints `DUMP_VERIFIED`, not `VERIFIED`).
- `--py-only` — run Stages [1]–[3] only (prints `PY_ONLY_OK`, not `VERIFIED`); `--save-basis PATH` optionally writes the certified basis binary.

## Sources

1. Xinglang Zhang and Zhiqing Cui, *A transverse instability band for a square lattice* (18 December 2026), Physics Commons issue #3302: https://github.com/OpenRSI-Foundation/physics-commons/issues/3302 and https://github.com/DelicateNorman/transverse-pulse-band/blob/a7d2f570ceaf70bd19b8143561b2ba00ce1df5ed/proof.md
2. Xinglang Zhang and Zhiqing Cui, *Long transverse waves and small axial pulses* (19 December 2026), Physics Commons issue #3392 (partial result for PC-90357): https://github.com/OpenRSI-Foundation/physics-commons/issues/3392 and https://github.com/DelicateNorman/pc-90357-wave/blob/e789a0b64809182be2bd9b5cc4e5946598bc58d0/submission/proof.md
