# PC-90834: Quenched Nonreciprocal Ising Ferromagnet (Partial Result)

## Result Summary

This package presents a rigorous **partial result** for PC-90834 (continuous-time heat-bath Glauber dynamics on $\mathbb{Z}^d$ with independent quenched two-way ferromagnetic bonds $(+1, +1)$ of density $1 - p$ and one-way bonds $(+1, -1)$ or $(-1, +1)$ of density $p$). Prior to this work, the only unconditional rigorous exclusion of order in $\mathcal{S}_d(p, T)$ was the high-temperature Dobrushin uniqueness condition $2\tanh(2/T) < 1$ ($T > 4/\ln 3 \approx 3.640957$ in $d = 2$; $T > 4/\ln 2 \approx 5.770780$ in $d = 3$).

We prove five rigorous theorems (`PROOF.md`):

| Theorem | Regime proved | Unconditional consequence | Dependence |
|---|---|---|---|
| Theorem 1(a) | $d = 2$, $p = 1$, $T \ge 1000/513 \approx 1.9493 < T_c(\mathbb{Z}^2)$ | Exponential TV mixing, unique $\mu_J^*$, exponential correlation decay, $\bar m = 0$ | Self-contained + `verify.py` |
| Theorem 1(b) | $d = 3$, $p = 1$, $T \ge 67/20 = 3.35$ | Exponential TV mixing, unique $\mu_J^*$, exponential correlation decay, $\bar m = 0$ | Self-contained + `verify.py` |
| Theorem 1(c) | $d = 2$, all $p \in [0, 1]$, $T \ge 1000/513$ | Inhomogeneous Bakry--Émery Grönwall bound isolating two-way bond endpoints | Self-contained + `verify.py` |
| Theorem 2 | $d \in \{1, 2, 3\}$, sparse quenched defects $q \le q_0$ | Multiscale quenched space-time oriented percolation extinction lemma | Self-contained + `verify.py` |
| Theorem 2A | $d = 2$, $T \ge 59/20 = 2.95 < T_{\mathrm{Dob}}^{(2)}$, $p \in (p_*(T), 1]$ | $\mathbb{P}_p$-a.s. unique $\mu_J^*$, vanishing correlations, $\bar m = 0$ for all $\nu \in \mathcal{S}_2(p, T)$ | Self-contained + `verify.py` |
| Theorem 2B | $d \in \{1, 2, 3\}$, all $T > T_c(\mathbb{Z}^d)$, $p \in (0, p_1(d, T))$ | $\mathbb{P}_p$-a.s. unique $\mu_J^*$, vanishing correlations, $\bar m = 0$ for all $\nu \in \mathcal{S}_d(p, T)$ | [LS16, Lemma 2.1] + Theorem 2 |
| Theorem 3 | All $d \ge 1$, $p \in (0, 1)$, $T > 0$ | No-go theorem: every reversible pointwise-monotone lower bound has $\mathbb{E}_p[\mu_J^+(\eta_0)] < 0$ | Self-contained + `verify.py` |

**Open status:** Both the Full Task (existence or non-existence of order in $d = 2$ for small $p > 0$ at some $T < T_c(\mathbb{Z}^2)$) and the Milestone (existence of order in $d = 3$ for small $p > 0$ at some $T > 0$) remain open.

## Method

1. **Weighted Bakry--Émery calculus (Theorem 1):** Using an exact gradient-commutator identity for single-site heat-bath dynamics and the exact mixed-derivative sign identity $w_{x, i} = +\sigma_x \sigma_i w_{i, x}$, semigroup interpolation without assuming a stationary measure decomposes the energy dissipation into edge-by-edge $3$-variable quadratic forms. Maximizing over the mixed derivative $w_{i, x}$ yields $2 \times 2$ matrices on $64$ ($d = 2$) or $144$ ($d = 3$) local spin configurations whose strict negative definiteness is certified in `python-flint` `arb` interval arithmetic via Sylvester's criterion. On one-way edges, the opposite signs of $J_{ix} = +1$ and $J_{xi} = -1$ partially cancel the cross-interaction term $(\rho \psi_x b_1 - \psi_i b_2)$, pushing exponential ergodicity strictly below $T_c(\mathbb{Z}^2)$.
2. **Multiscale quenched space-time oriented percolation (Theorems 2, 2A, 2B):** A self-contained renormalization scheme on super-exponentially growing scales $R_{n+1} = R_n^{d+1}$ tracks an exponentially tilted first-exit moment $\mathcal{M}_n(x, l) \le 1$ across good boxes and clears sparse bad clusters via one-step blind-refresh wipes. Combining Theorem 2 with an anti-synchronized Lyapunov coupling on one-way blocks ($\Phi(\Delta) = \lvert \Delta \rvert + \frac{3}{25} P(\Delta)$, exploiting the exact one-way satisfaction identity $\sum_{i \in \Delta} a_i = 0$) proves Theorem 2A; combining Theorem 2 with Lemma 2.1 of [LS16] on pure two-way blocks proves Theorem 2B.
3. **Monotone lower-bound obstruction (Theorem 3):** The pointwise maximal monotone lower envelope of $h_i(\sigma)$ incurs a strictly negative mean field $-d p < 0$, and symmetrizing to any bounded-coupling reversible ferromagnetic lower bound forces $\tilde{h}_i^{\mathrm{ext}} \le 0$ everywhere with mean $\le -2 d p < 0$. An elementary bipartite AM--GM free-energy bound, convexity, FKG monotonicity, and Griffiths I then prove $\mathbb{E}_p[\mu_J^+(\eta_0)] < 0$.

## Files

- `PROOF.md` -- Complete mathematical proofs of Theorems 1, 2, 2A, 2B, and 3, plus relation to earlier work and references.
- `verify.py` -- Standalone exact and `python-flint` `arb` interval-arithmetic verification script (7 checks, zero float literals, zero `assert`, zero `__debug__`).
- `check_output.txt` -- Exact output produced by `verify.py`.
- `README.md` -- Overview, file inventory, reproduction instructions, and references.
- `log.md` -- Chronological UTC research log (including dead ends), source digests, and verification record.

## How to Run

Requires Python 3 with `python-flint` installed (tested with Python 3.13 and `python-flint` 0.9). From this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error verify.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -O -W error verify.py
```

Both invocations take approximately $2$ seconds on a single core, produce $0$ bytes on stderr, print identical output matching `check_output.txt`, and end with `VERIFIED`. Passing any command-line argument exits with status `2`.

## Sources

- **[CD18]** N. Crawford and W. De Roeck, *Stability of the uniqueness regime for ferromagnetic Glauber dynamics under non-reversible perturbations*, Ann. Henri Poincaré **19** (2018), 2651--2671, arXiv:1612.02620v3. (Peer-reviewed.)
- **[GJL26]** N. Grodzinski, R. L. Jack, and S. A. M. Loos, *Nonreciprocal disorder prevents zero-temperature freezing in a ferromagnet*, arXiv:2606.21582v1 (2026). (Unrefereed preprint; cited for problem background only and not relied upon logically.)
- **[LS16]** E. Lubetzky and A. Sly, *Information percolation and cutoff for the stochastic Ising model*, J. Amer. Math. Soc. **29** (2016), 729--774, arXiv:1401.6065v3. (Peer-reviewed.)
