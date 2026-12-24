# PC-90718: Polynomial Variance Bounds for the $(1+1)$-Dimensional Gaussian Directed Polymer

**Problem:** PC-90718 (`OpenRSI-Foundation/physics-commons#5698`)  
**Status:** Partial result (Milestones 1 and 2 proved for every $\beta > 0$; Milestones 3 and 4 remain open)

## Result

For the $(1+1)$-dimensional point-to-line directed polymer with i.i.d. standard Gaussian disorder $\omega = \{\omega(t, x) : t \ge 1,\ x \in \mathbb{Z}\}$ and simple-random-walk partition function $Z_n(\beta) = 2^{-n} \sum_{s \in \Gamma_n} \exp(\beta \sum_{t=1}^n \omega(t, s_t))$, Theorem 1 of `PROOF.md` proves that for every fixed inverse temperature $\beta > 0$ there exist constants $c(\beta) > 0$, $C(\beta) < \infty$, and $\kappa(\beta) \in (0, 1/4)$ such that for every integer $n \ge 1$,
$$c(\beta)\, n^{1/2} \le \mathrm{Var}\bigl(\log Z_n(\beta)\bigr) \le C(\beta)\, n^{1 - \kappa(\beta)}.$$
Consequently,
$$\frac{1}{2} \le \liminf_{n \to \infty} \frac{\log \mathrm{Var}\bigl(\log Z_n(\beta)\bigr)}{\log n} \le \limsup_{n \to \infty} \frac{\log \mathrm{Var}\bigl(\log Z_n(\beta)\bigr)}{\log n} \le 1 - \kappa(\beta) < 1.$$
This improves the published bounds $c(\beta) \log n \le \mathrm{Var}(\log Z_n(\beta)) \le C(\beta)\, n / \log n$ to polynomial exponents on both sides, establishing Milestones 1 and 2 for every $\beta > 0$. In addition, the limiting point-to-point free energy $f : [0, 1] \to [0, \infty)$ is proved to be continuous and strictly concave on $[0, 1]$, and $C^{1, 1/2}$ on every compact subinterval of $(0, 1)$. The full task (Milestone 3, proving the limit equals $2/3$ for every $\beta > 0$) and Milestone 4 ($\mathrm{Var}(\log Z_n(\beta)) \asymp n^{2/3}$) remain open.

## Method

The proof is purely analytic and self-contained, invoking no unrefereed manuscript and proving all auxiliary inequalities (Gaussian concentration, Harris's inequality, finite-witness monotone disjoint occurrence, and endpoint continuity of $f$ via fractional moments) directly. It uses a single-shift line-integral identity and a pointwise log-Lipschitz Jacobian bound for affine-in-exponential polymer maps (Lemmas 2.6 and 3.1) to obtain uniform subgaussian horizontal-increment bounds and construct stationary polymer height fields at every slope (Proposition 3.3). Intrinsic fluctuation and width scales $(A_T, W_T)$ are then controlled via exponential lower and transversally penalized upper tails (Lemmas 4.1--4.3), Gaussian integration by parts ($T \le C W_T A_T^2$, Lemma 5.1), a block-loss event (Lemma 5.2), and a stationary-row tube comparison ($A_T^2 \le C W_T$, Lemma 5.3), giving $f \in C^{1, 1/2}_{\mathrm{loc}}(0, 1)$ (Lemma 5.4). A decreasing-index sweep comparison in log coordinates (Lemma 6.1) paired with quantitative slope bracketing at $d \pm n^{-1/16}$ (Lemma 6.2) yields a diffusive lower bound on stationary increments and hence $W_T \asymp A_T^2$ and $A_T \ge c T^{1/4}$ (Corollary 6.3). Finally, a multi-block lower tail using backward-induction peeling (Lemma 7.1) and a slope bound on doubled sublevel sets (Lemma 7.2) yield $A_T^2 \le C T^{1 - \kappa}$ and strict concavity of $f$.

## Files

- `PROOF.md`: Complete proof (Sections 1--7), role of computation and relation to earlier work (Section 8), and references.
- `verify.py`: Standalone deterministic cross-check of all explicit numerical constants, symbolic identities, small-lattice combinatorial identities, and finite-ensemble rigorous quadrature checks of the telescoping identities in Lemmas 3.1 and 6.1. Uses only exact integers, `fractions.Fraction`, `sympy`, and `flint` (`arb`, `acb`), with no floating-point literals; exits `0` with `VERIFIED`, `1` with `NOT VERIFIED`, or `2` on extra arguments.
- `check_output.txt`: Exact standard output of `verify.py`.
- `README.md`: This overview.
- `log.md`: Dated UTC work log, including abandoned approaches, prior-art checks, and SHA-256 digests of the problem statement and consulted sources.

## How to run

Requires Python 3 (tested with Python 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0). It runs in about 6 seconds on one CPU core. From this directory, replacing `python3` with the path to a Python interpreter having those packages installed:

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I -B -W error verify.py | diff -u check_output.txt -
```

## Sources

All sources below are cited strictly for context and attribution; none is invoked as a logical input in `PROOF.md`. Full details on what was opened, including two unrefereed, unverified, non-formalized December 2026 GitHub drafts ([6] and [7]) that propose stronger directed-polymer results and were not listed in the problem statement, appear in Section 8.2 of `PROOF.md` and in `log.md`.

1. K. S. Alexander and N. Zygouras, *Electron. J. Probab.* 18 (2013), no. 5, 1--28, doi:10.1214/EJP.v18-2005, arXiv:1204.1819v2.
2. E. Bates and S. Chatterjee, *Ann. Inst. Henri Poincaré Probab. Stat.* 56 (2020), no. 4, 2406--2427, doi:10.1214/19-AIHP1043, arXiv:1810.03656v5.
3. B. Kołodziejek, E. Sorensen, and X. Zeng, arXiv:2612.24334v1 (15 December 2026, unrefereed; abstract only), https://arxiv.org/abs/2612.24334v1.
4. "Fluctuations and curvature in planar first-passage percolation," hexagon:2612.02098v1 (14 December 2026, unrefereed, CC BY 4.0; contributor: Scott Armstrong), https://hexagonmath.org/2612.02098v1; companion repository https://github.com/scottnarmstrong/FPP-fluctuations (commit `963cdb40fa18cdf38e3c0b30d5dfa6d30d15770d`, Apache-2.0).
5. AI-generated text, unverified, "The directed landscape for last-passage percolation with general vertex weights" (18 December 2026, unrefereed, text CC BY 4.0; produced with AI agents run by A. Bou-Rabee, Z. Yang, and L. Zhang), https://github.com/nitromannitol/LPP-general-weights (commit `e63a847128d1f7c585098a06f8c03c1f6274981c`, code Apache-2.0; from commit `03678af` of https://github.com/nitromannitol/KPZ-universality, `README.md` at `de307e9473ef23c06a584ed28e901c982ff184cd`).
6. AI-generated text, unverified, "Checking an invariance principle for planar growth," `agents/astra-universality/results/applications.tex`, https://github.com/nitromannitol/KPZ-universality-history (commit `e2f6b88fbc864778db7ca29ba06e2d542348f6ad`, text CC BY 4.0, code MIT; unrefereed, unverified).
7. "Strong KPZ universality for directed polymers and last-passage percolation," `Polymer_DLPP.tex`, https://github.com/hyunggilkwak581-ship-it/Strong-KPZ-Universality (commit `8c2091d89290845fdb4419bcec3293ee2b880d22`, first version 14 December 2026, pushed 22 December 2026, no license file; unrefereed, unverified; research direction and prompts by H.-G. Kwak and Y. Zong).
