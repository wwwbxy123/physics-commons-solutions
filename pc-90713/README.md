# PC-90713: The zero-temperature entropy of the complex SYK model at small charge

This package contains a self-contained, unconditional proof of the full Task (Milestone 2, including Milestone 1 at half filling) for PC-90713 (`OpenRSI-Foundation/physics-commons` issue `#5692`).

## Result and scope

**Theorem 1.1** (`PROOF.md`) proves that for the $q = 4$, $J = 1$ complex SYK model with the exact antisymmetrized Hamiltonian $\hat H$ (including $\hat C_{j_1 j_2, k_1 k_2}$), coupling variance $2/N^3$, and Hermitian Gaussian coupling law specified in the problem statement, there exist $\mathcal{Q}_c \in (0, \frac{1}{2})$ and $\beta_1 \in (0, \infty)$ such that for every $\mathcal{Q} \in (-\mathcal{Q}_c, \mathcal{Q}_c)$ and every sequence $M_N \in \{0, \dots, N\}$ with $M_N / N \to \frac{1}{2} + \mathcal{Q}$:

1. for every $\beta > \beta_1$, the limit $s(\mathcal{Q}, \beta) := \lim_{N\to\infty} N^{-1}\mathbb{E}[S(N, M_N, \beta)]$ exists and depends only on $(\mathcal{Q}, \beta)$;
2. $\lim_{\beta\to\infty} s(\mathcal{Q}, \beta) = \mathcal{S}(\mathcal{Q})$.

In particular, at $\mathcal{Q} = 0$ and $M_N = \lfloor N/2 \rfloor$, the limit is $\mathcal{S}(0) = \frac{G_{\mathrm{Cat}}}{\pi} + \frac{\ln 2}{4}$, where $G_{\mathrm{Cat}}$ is Catalan's constant.

- **Dependencies:** None beyond standard classical analysis and probability. No theorem from any external preprint is invoked as a black box; the three cited works (Gu–Kitaev–Sachdev–Tarnopolsky, `arXiv:1910.14099v3`; He, `arXiv:2607.18998v4`; Peng, `hexagonmath.org 2612.02434v1`) are cited for context and attribution, and every adapted step is proved in full.
- **Computer assistance:** None. The proof in `PROOF.md` is purely analytic; `verify.py` provides independent exact, symbolic, ball-arithmetic, and numerical checks of the identities, signs, and constant inequalities used in the proof.
- **Out of scope:** The optional "Beyond" items (a) and (b) are not treated.

## Method

Maurey–Pisier concentration and a log-convexity Lipschitz bound in particle number reduce the quenched canonical pressure to the annealed grand-canonical pressure wherever the latter is differentiable in the reduced chemical potential $\alpha = \beta\mu$ (Section 2). Auxiliary complex fermions with source averaging yield the approximate complex SYK Schwinger–Dyson (SD) equation and pressure derivatives, while a convexity lower bound on the energy excludes the competing gapped and unstable SD branches at small $|\mu|$. Combining unconditional Herglotz bounds, an exact asymmetry identity, and strict cone monotonicity (Section 3) with symmetric infrared rigidity at $\mu = 0$ (Section 4), an exact finite-$\beta$ local Luttinger identity (Section 5), and a Mellin–Luttinger decay bootstrap plus a $2 \times 2$ Mellin upgrade across $p = 0$ (Section 6), a first-exit blow-up argument (Section 7) establishes uniform cone confinement, uniqueness, the grand-canonical limit, and a zero-temperature line family with a uniform power-law infrared rate. Matching the line to the thermal circle via an exponentially tilted trial function at $\alpha = \beta\mu_0 - 2\pi\mathcal{E}_0(\mu_0)$, Cauchy's theorem, and digamma telescoping yields $P(\beta, \beta\mu_0 - 2\pi\mathcal{E}_0(\mu_0)) = \beta e(\mu_0) + \mathcal{G}_0(\mathcal{E}_0(\mu_0)) + o(1)$ uniformly (Section 8), and a Legendre squeeze with convexity/envelope differentiation gives the canonical entropy limit (Section 9).

## Files

- `PROOF.md` — complete proof of Theorem 1.1 (Sections 1–9 and References).
- `verify.py` — independent verification script (exact finite-$N$ Fock-space checks, SymPy symbolic identities, 200-bit `flint.arb` constant inequalities, `mpmath`/Gauss–Legendre analytic checks, and finite-$\beta$ Schwinger–Dyson consistency checks).
- `check_output.txt` — recorded standard output of `verify.py`.
- `log.md` — research, source-provenance (URLs, byte sizes, SHA-256 digests), and verification log.
- `README.md` — this overview.

## Running the verification script

Requires Python 3 with `numpy`, `scipy`, `sympy`, `mpmath`, and `python-flint` (`flint`). Run from this directory:

```sh
env -i PATH=/usr/bin:/bin python3 -I -B -W error verify.py
```

The script takes no command-line arguments (it exits with code `2` if any are passed), exits `0` and prints `VERIFIED` when all checks pass, and produces output matching `check_output.txt` (both normally and with `-O`).

## Sources

1. Y. Gu, A. Kitaev, S. Sachdev, and G. Tarnopolsky, *Notes on the complex Sachdev-Ye-Kitaev model*, J. High Energy Phys. 2020(2), 157 (2020), doi:10.1007/JHEP02(2020)157, arXiv:1910.14099v3.
2. Y. He, *Free energy and spectral edge of the SYK model*, arXiv:2607.18998v4 (2026) (unrefereed preprint).
3. X. Peng, *The conformal limit, residual entropy, chaos and macroscopic thermalization in Majorana SYK*, hexagonmath.org 2612.02434v1 (2026) (unrefereed preprint).
