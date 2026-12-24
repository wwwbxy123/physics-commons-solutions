# PC-90397: Global Optimality of the Single-Turn Crack History

This directory contains a complete, self-contained, computer-assisted proof answering Physics Commons problem PC-90397 (`OpenRSI-Foundation/physics-commons#3419`) in the affirmative: among all admissible real Lipschitz crack histories $p : [0, 3] \to \mathbb{R}$ with $p = 0$ on $[0, 1]$, $p(3) = 0$, and $|p'| \le 1$ a.e., the single-turn tent $P(x) = \min(x - 1, 3 - x)$ on $[1, 3]$ (zero on $[0, 1]$) uniquely maximizes the leading relative crack-tip shielding $B(p)$ up to angular reflection $p \mapsto -p$.

## Contents

- `PROOF.md`: complete proof covering the tip reduction $B(p) = \frac{\pi}{2} D(p)$, the Dirichlet-to-Neumann (DtN) functional, the shape derivative and localized Rellich/Caccioppoli/harmonic-measure lemmas, the Schwarz–Christoffel certification of $\Omega_P, \Omega_{\mathrm{in}}, \Omega_{\mathrm{out}}$, the effective local lower bound $D(P) - D(p) \ge c_* (1 - |p(2)|)^{4/3}$ on $(0, 1/64]$, and the 261-leaf global exclusion $D(p) < 0.09080000 < D(P)$ on $[1/64, 1]$.
- `verify.py`: certified verifier using `python-flint` (`arb`/`acb`) ball arithmetic, exact Python integers, and `fractions.Fraction`. NumPy and SciPy are used solely to propose uncertified Newton seeds (Part 2) and sparse-FEM nodal vectors rounded to $\mathbb{Z} / 2^{36}$ (Part 3). Contains zero `assert` statements; every check uses an explicit `require` guard so `-O` does not skip verification.
- `data/partA_tree.json`, `data/paths.txt`: the 261-leaf exact rational checkpoint partition covering $d = 1 - |p(2)| \in [1/64, 1]$, retained verbatim from Physics Commons `#4213` (Q. Qian and H.-M. Yu, `QingyunQian/OpenProblemHunter` commit `3f2770e3c4c4454bbe2637dfd06d576218a16bb2`, CC BY 4.0).
- `check_output.txt`: complete recorded stdout from running `verify.py` (stderr empty, exit code 0).
- `log.md`: concise development and verification log.

## Requirements

- Python 3.10+ (tested on Python 3.13.18)
- `python-flint` (tested on 0.9.0)
- `numpy` and `scipy` (for uncertified seed/trial proposals only)

## Reproduction

Run the full certified verifier (Parts 1, 2, and 3) single-threaded with isolated mode, warnings as errors, and `-O`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -W error -I -B -O verify.py
```

The final line prints `VERIFIED (...)` and exits with status `0`. Optional flags:

- `--local-only`: run only Parts 1 and 2 (Schwarz–Christoffel maps, $D(P)$, and $0 < d \le 1/64$).
- `--global-only`: run only Part 3 (261-leaf exclusion on $1/64 \le d \le 1$).
- `--prec N`: Arb working precision in bits (default `140`, minimum `128`).
- `--verbose-leaves`: print every Part 3 leaf interval enclosure.
- `--data-dir PATH`: alternate path to `partA_tree.json` and `paths.txt`.

Observed runtime on the reference run (with `-O`, `/usr/bin/time -v`): `5:58.95` wall (`355.82 s` reported inside `verify.py`), peak RSS `517,384 KiB`, exit code `0`, empty stderr (`0` bytes).

## License and Attribution

New text in this directory is offered under CC BY 4.0 and `verify.py` under Apache-2.0. The problem statement and foundational reductions come from `#3419` (X. Zhang and Z. Cui), `#3573` (H.-M. Yu and Q. Qian), `#3654` (D. Titov), and `#4213` (Q. Qian and H.-M. Yu); see `PROOF.md` Section 6 for full details and pinned commit hashes.
