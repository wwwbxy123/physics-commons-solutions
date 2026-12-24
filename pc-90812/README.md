# PC-90812: Rigorous Results on Migdal's Theorem for the Three-Dimensional Holstein Model

## Result summary (`partial result`)

This package addresses PC-90812 (GitHub issue `OpenRSI-Foundation/physics-commons#6370`): proving that the imaginary part of the Matsubara self-energy on the Fermi surface of the three-dimensional spin-$1/2$ Holstein model is given by the one-loop Migdal--RPA formula $M_n(k)$ when phonons are slow ($T = \tau\omega$, $\omega \to 0^+$, fixed density $\langle N \rangle_L = \rho_0 L^3$, $\mu_0 \in (-6, -2)$, unbounded dynamical phonons).

We prove four rigorous statements for the exact Hamiltonian $H_L$ without truncated equations, static-phonon approximations, Matsubara ultraviolet cutoffs, or unproved branch assumptions (exact quantifiers and parameter ranges are given in `PROOF.md` Section 1.2):

1. **Theorem A (Adiabatic stability at $\omega$-independent coupling).** For every $\mu_0 \in (-6, -2)$ there is $V_0 = V_0(\mu_0) > 0$ independent of $\omega, \tau, L$, and for every $\tau > 0$ there is $\omega_1 = \omega_1(\mu_0, \tau) \in (0, 1)$, such that for all $\omega \in (0, \omega_1)$ and $V \in (0, V_0)$:
   - the excess grand-canonical pressure above the Hartree-shifted free system is nonnegative for every $L \ge 3$ and at most $\frac{1}{2} C_{\mathrm{FLLS}} V \omega \coth(1/(2\tau))$ in the $\limsup_{L\to\infty}$;
   - the exact fixed-density chemical potential obeys $\limsup_{L\to\infty} |\mu_L - (\mu_0 - V\rho_0)| \le \sqrt{8\Delta_0 / N_-} + C_S \tau^2 \omega^2$ with $\Delta_0 = \frac{1}{2} C_{\mathrm{FLLS}} V \omega \coth(1/(2\tau))$;
   - $\langle b_0 + b_0^* \rangle_L = -\sqrt{2V/\omega}\,\rho_0$ and $\coth(1/(2\tau)) \le \operatorname{Var}_L(b_0 + b_0^*)$ for all $L, V, \omega > 0$, while $\limsup_{L\to\infty} \operatorname{Var}_L(b_0 + b_0^*) \le (1 + 3\sqrt{C_{\mathrm{FLLS}} V})\coth(1/(2\tau))$ on $V \in (0, V_0)$;
   - the exact Mori--Schur self-energy identity holds in the weighted KMS Hilbert space, giving $0 < -\operatorname{Im}\Sigma_L(k, i\omega_n) \le |\Sigma_L(k, i\omega_n) + V\rho_0| \le \frac{V\omega}{2\omega_n}\operatorname{Var}_L(b_0 + b_0^*)$ for all $n \ge 0$, hence an $O(V)$ bound uniformly in $\omega \in (0, \omega_1)$ and $V \in (0, V_0)$.
2. **Theorem B (Multiscale convergence and weak-coupling Migdal bound).** On the disk $|V| < r_1(\omega) = c_1 \omega / \Lambda(\omega)^2$ (with $\Lambda(\omega) := \log_2(2 + 1/\omega)$ and $c_1, \omega_2$ depending only on $\mu_0, \tau$), $\mu_L(V)$, $G_L(k, i\omega_n; V)$, and $\Sigma_L(k, i\omega_n; V)$ are holomorphic for $L \ge L_0(\omega)$ and converge as $L \to \infty$ (with $k_L \to k$) to infinite-volume limits $\mu_\infty, G_\infty, \Sigma_\infty$. For real $V \in (0, r_1(\omega))$, $|\operatorname{Im}\Sigma_\infty(k, i\omega_n; V)| \le K V \omega$ (uniformly in $k \in \mathbb{T}^3, n \in \mathbb{Z}$) and $|\omega^{-1}\operatorname{Im}\Sigma_\infty(k, i\omega_n; V) + M_n(k; V)| \le C_5(n) V (\omega\Lambda(\omega) + V\Lambda(\omega)^2/\omega)$ for $k \in S, n \ge 0$, with explicit Cauchy Taylor remainder (14).
3. **Theorem C (All-orders perturbative Migdal's theorem).** For every integer $m \ge 1$, the $m$-th Taylor coefficients of $\mu_\infty(V)$ and $\Sigma_\infty(k, i\omega_n; V)$ satisfy $|\delta\tilde{\mu}_\infty^{(m)}| \le C_m \omega \Lambda(\omega)^{3m^2}$, all non-RPA contributions obey $|\Sigma_{\mathrm{rem}}^{(m)}(y, i\omega_n)| \le C_{m,M} \omega^2 \Lambda(\omega)^{3m^2 - 1} (1+|y|)^{-3}(1+T|y|)^{-M}$ (and $\sup_{k,n} |\Sigma_{\mathrm{cr}}^{(2)}(k, i\omega_n)| \le C \omega^2 \Lambda(\omega)$ for the second-order crossed diagram), and $\lim_{\omega\to 0^+} \sup_{k\in S} |\omega^{-1}\operatorname{Im}\Sigma_\infty^{(m)}(k, i\omega_n) + M_n^{(m)}(k)| = 0$ for every $n \ge 0$ (rate $O_n(\omega\Lambda(\omega))$ at $m = 1$).
4. **Corollary D (Non-perturbative dominance of finite-$\omega$ RPA).** For every $\epsilon > 0$ and $|V| \le \min(\omega^{1+\epsilon}, r_1(\omega)/4)$, $|\Sigma_\infty(k, i\omega_n; V) + V\rho_0 - \Sigma_{\mathrm{RPA}}(k, i\omega_n; V)| \le C_\epsilon |V|^2 \omega^2 \Lambda(\omega)^{12}$.

**Open scope.** Neither the full Task nor the Milestone at an $\omega$-independent coupling radius $V_0$ is proved (or disproved), and neither Beyond (a) nor Beyond (b) is proved at fixed $V > 0$: Theorem B's radius $r_1(\omega)$ shrinks as $c_1\omega/\Lambda(\omega)^2$, Theorem C's constants grow at least factorially with $m$, and Theorem A yields $O(V)$ rather than $O(V\omega)$ on $|\operatorname{Im}\Sigma_L|$.

**Issue ID check.** GitHub issue `#6370` is accepted as PC-90812; PC-90770 appears only in an automated text-similarity comment (`#8026109704`, Friedel sum rule for the Anderson impurity model, similarity 0.34) and is unrelated.

## Method in brief

1. Exact Weyl displacement, trace-norm Duhamel expansion, and coherent-state integration eliminate the unbounded phonons into a continuous periodic Ornstein--Uhlenbeck field $\varphi_x(s)$ with covariance $V U_1(s - s')$ and nonnegative fermionic weight $[\det(I + U_\varphi(\beta, 0))]^2$.
2. Weyl--Horn majorization reduces the dynamical determinant to a static trace bounded via an $\eta$-regularized discrete-torus positive-density Lieb--Thirring inequality (adapting Frank--Lewin--Lieb--Seiringer, using algebraic strict convexity of $S_\lambda$ and a smoothed uniform bubble estimate, with a finite-$T$ tail split avoiding the half-filling nesting singularity at $\lambda = 0$). Convexity of the pressure and exponential moment of $\int \varphi^2$ plus a Mori--Schur complement prove Theorem A.
3. Smooth energy slicing without a Matsubara UV cutoff, combined with the Pedra--Salmhofer determinant bound, the Salmhofer--Wieczerkowski effective-action bound, a self-contained Plancherel stationary-phase slice-decay proof, exact Hartree tracking on a collision-free discrete-time grid, Cauchy's estimate for the quadratic/non-quadratic split, and Rouché density inversion prove Theorem B.
4. Exact maximal-bridge tadpole cancellation (via $\langle n_x \rangle_L \equiv \rho_0$), submodular decomposition into bridge-free fermion-1PI skeletons, uniqueness of the RPA chain at $c = m_0 - 1$, mixed $(z, i\Omega)$ propagator decay, and a Kruskal scale-tree bound prove Theorem C and Corollary D.

## Files

- `PROOF.md` — full self-contained proof, prior-art comparison table, and verified bibliography.
- `verify.py` — standalone exact symbolic/rational/combinatorial and certified `python-flint` (`arb`/`acb`) checker covering the algebraic, Grassmann/Wick ($m = 1, 2$), constant-closure (including $\rho_{L,0}''$ and Rouché), 1-site exact (including Lang--Firsov Mori--Schur), and exhaustive skeleton ($m_0 = 1, 2, 3$) steps in `PROOF.md` (zero `assert`, zero floating-point literals or `float()`, exits `2` on extra CLI arguments).
- `check_output.txt` — exact captured stdout from running `verify.py` (normal and `-O` outputs match byte-for-byte; empty stderr).
- `README.md` — this summary.
- `log.md` — UTC-timestamped work log recording all opened URLs, PDFs, SHA-256 digests, queries, exploratory checks, and verification runs.

## How to run

Requires Python 3 with `sympy` and `python-flint` (`arb`/`acb`). From this directory, with single-threaded environment:

```bash
env -i PATH=/usr/bin:/bin python3 -I -B -W error verify.py
env -i PATH=/usr/bin:/bin python3 -I -B -O -W error verify.py
```

Both commands print the exact contents of `check_output.txt` ending in `VERIFIED` and exit `0` with empty stderr. Passing any extra argument (e.g. `verify.py --extra`) prints `usage: verify.py` to stderr and exits `2` with empty stdout. (If using a virtual environment, replace `python3` with the environment's interpreter path; note `-I` still enables the environment's site-packages when invoked via its `bin/python`.)

## Sources

See `PROOF.md` Section 7 for full citations with verified DOIs and arXiv versions: [CEAP26] (PRB 114, 185127, 2026), [DMR01] (AHP 2, 733--806, 2001), [FLLS13] (Duke Math. J. 162, 435--495, 2013), [PS08] (CMP 282, 797--818, 2008), [SW00] (J. Stat. Phys. 99, 557--586, 2000), [MR95] (`arXiv:cond-mat/9509025v2`), and context-only unrefereed preprints [FMRT95] (`arXiv:cond-mat/9503047v1`) and [Re26] (`doi:10.5281/zenodo.24415577`, never used as a premise).
