# PC-90748: Short-Time Boltzmann–Grad Derivation of the Nonlinear Inelastic Boltzmann Equation

This package proves the Task of PC-90748 (issue #5781) in the affirmative, establishing both Milestone 1 and Milestone 2 (the spatially homogeneous case on $\mathbb{T}^3$ with conditioned standard Maxwellian initial data). Milestone 3 (spatially inhomogeneous initial data) is not addressed.

## Main Result

Theorem 1.1 in `PROOF.md` shows that with the explicit recursively defined threshold $r_0 = r_{2018} \in (1/2, 1)$ (Theorem 2.2) and $T_0 = 10^{-9}$, for every $r \in (r_0, 1)$:

1. $\lim_{N \to \infty} \mathbb{P}_N(\mathcal{G}_{N, r, T_0}) = 1$, with the quantitative bound $\max_{0 \le N' \le N} \mathbb{P}_{N', \varepsilon}(\mathcal{G}_{N', \varepsilon, r, T_0}^c) \le C(r)\, N^{-1/100} (\log N)^{1515}$ for all sufficiently large $N$ (depending on $r$), where $\varepsilon = N^{-1/2}$.
2. For every $t \in [0, T_0]$ and every bounded continuous (real- or complex-valued) function $\varphi$ on $\mathbb{T}^3 \times \mathbb{R}^3$,
   $$\lim_{N \to \infty} \mathbb{E}_{\mathbb{P}_N}\!\left[\mathbf{1}_{\mathcal{G}_{N, r, T_0}}\, \frac{1}{N}\sum_{i=1}^N \varphi\bigl(x_i(t), v_i(t)\bigr)\right] = \int_{\mathbb{T}^3 \times \mathbb{R}^3} \varphi(x, v)\, f_r(t, v)\, dx\, dv,$$
   where $f_r$ is the unique nonnegative solution in $C([0, T_0]; L^1_2) \cap L^\infty(0, T_0; L^1_3)$ to $\partial_t f = Q_r(f, f)$ with $f_r(0) = M$.

## Method

Section 2 proves a self-contained uniform finite collision bound $M_k$ for $k$ inelastic hard spheres in $\mathbb{R}^3$ for $r \in (r_k, 1]$ (via a complete-block convexity estimate and an outer-interval impact-parameter bound) and a torus burst lemma capping recollisions in a cluster with at most $q_0 = 504$ $\tau_0$-close tree merges and no $\tau_0$-far recollisions at a constant $S_0$ independent of cluster size. Sections 3–7 combine the exact phase-space Jacobian $\det D\Phi_t^{(\rho, I)} = \rho^{2m}$ and time reversal ($\rho \in \{r, 1/r\}$), a Laplace-weighted forward/backward cluster calculus with Galilean-invariant center-of-mass merge estimates, one- and two-recollision bounds on $\tau_1$-separated trees, and a first-failure stopping-time argument on a grid of step $\delta$ to prove Condition 1 uniformly over $0 \le N' \le N$. Section 8 proves Condition 2 via an exact cluster–ghost expansion (avoiding BBGKY trace theorems), passes to the termwise Boltzmann–Grad limit, matches the limiting series to the Poisson-thinned inelastic Kac process (establishing propagation of chaos and the weak Boltzmann equation), derives a pointwise Gaussian bound $0 \le f(t, v) \le 4 e^{-|v|^2/4}$, and identifies $f = f_r$ via [1, Theorem 1.2(i)] and a self-contained $L^1_2$ uniqueness proof.

## Files

- `PROOF.md`: Complete, self-contained proof of Theorem 1.1 (Sections 1–8 and References).
- `verify.py`: Exact rational and symbolic (`fractions.Fraction` and `sympy`) verification of all scaling exponents, $L$-power bounds, numerical constant inequalities, collision-map and phase-space Jacobians, geometric/algebraic identities, weighted Cayley and envelope convolutions, Lemma 2.1 telescoping identities with a 1D three-ball collapse negative control at $r = 1/20$, and the cluster–ghost expansion against a 3-state nonlinear Boltzmann ODE through order $t^3$.
- `check_output.txt`: Exact standard output of `verify.py`.
- `log.md`: Record of sources consulted, downloaded PDFs with SHA-256 checksums, and literature queries.
- `README.md`: This file.

## Running the Verification Script

Requires Python 3 (tested with Python 3.13.18) and `sympy` (tested with `sympy` 1.14.0). Run with no arguments:

```sh
python3 -I -B -W error verify.py
```

The output ends with `VERIFIED` and matches `check_output.txt` identically under both normal execution and `-O`. Passing any extra argument (such as `--extra`) prints `usage: verify.py` to standard error (with empty standard output) and exits with status `2`.

## Sources

- [1] S. Mischler, C. Mouhot, and M. Rodriguez Ricard, *Cooling process for inelastic Boltzmann equations for hard spheres, Part I: The Cauchy problem*, J. Stat. Phys. 124 (2006), 655–702, doi:10.1007/s10955-006-9096-9, `https://arxiv.org/pdf/math/0607535v1` (sole reference cited in `PROOF.md`).
- Problem statement: OpenRSI-Foundation/physics-commons, PC-90748, issue #5781. Additional downloaded (uncited) PDFs and search queries are recorded with SHA-256 checksums in `log.md`.
