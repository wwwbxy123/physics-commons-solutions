# PC-90833 Partial Result: Uniform Second-Order Ground-State Energy Asymptotic and $O(U^{9/7})$ Spontaneous Magnetization Bound

## Result

This package provides an unconditional rigorous **partial result** toward PC-90833 (`OpenRSI-Foundation/physics-commons#6876`), the two-dimensional repulsive Hubbard model on the square torus $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ ($L \ge 5$) with dispersion $\varepsilon_{\mu,s}(k) = -2(1 - \cos k_x) + \tfrac{1}{2}(1 - \cos k_y)^2 + s(1 - \cos k_y) - \mu$ exhibiting a power-law Van Hove singularity $\lvert E \rvert^{-1/4}$ at $s = \mu = 0$:

- **Theorem A (First-order correlation energy and $O(U^{6/7})$ magnetization bound):** Uniformly for all $U \in (0, 10^{-5}]$, $s \in [-1, 1]$, and particle numbers $(N_\uparrow, N_\downarrow)$, the canonical ground-state energy differs from the uniform free-Fermi-sea Hartree–Fock energy $E_0^{\mathrm{free}}(N_\uparrow, N_\downarrow) + \frac{U}{L^2} N_\uparrow N_\downarrow$ by at most $O(U^2) L^2$ (improving on the $O(U^{4/3}(1+\lvert\ln U\rvert))$ Morse-dispersion bound relative to unrestricted Hartree–Fock). Consequently, $m(U,\mu,s) \le C_{\mathrm{HF}}^* U^{6/7}$ ($C_{\mathrm{HF}}^* < 6\,863$) for all $U \in (0, 10^{-5}]$, $\mu \in \mathbb{R}$, $s \in [-1, 1]$, with $\limsup_{(U,\mu,s)\to(0^+,0,0)} m(U,\mu,s)/U^{6/7} \le 91$.
- **Theorem B (Second-order ground-state energy asymptotic with sharp $O(U^3)$ error):** For $\kappa = U^{8/9}$, uniformly for all $U \in (0, 10^{-7}]$, $s \in [-1, 1]$, and $(N_\uparrow, N_\downarrow)$, both lower and upper bounds match the regularized second-order perturbation energy $E_0^{\mathrm{free}} + \frac{U}{L^2} N_\uparrow N_\downarrow + \widetilde{E}^{(2)}_\kappa(N_\uparrow, N_\downarrow)$ up to an $O(U^3) L^2$ remainder with explicit certified constants and no logarithmic factors.
- **Theorem C (Main partial result — uniform $O(U^{9/7})$ magnetization bound):** For all $U \in (0, 10^{-7}]$, $\mu \in \mathbb{R}$, and $s \in [-1, 1]$,
  $$m(U,\mu,s) \le C_* U^{9/7}, \qquad C_* < 3\,518\,408,$$
  and in the joint limit $(U,\mu,s) \to (0^+, 0, 0)$,
  $$\limsup_{(U,\mu,s)\to(0^+,0,0)} \frac{m(U,\mu,s)}{U^{9/7}} \le 13\,309.$$

This triples the exponent of the elementary $O(U^{3/7})$ bound in the problem statement and crosses the $O(U)$ threshold uniformly over all $\mu \in \mathbb{R}$ and $s \in [-1, 1]$ (including both signs of $s$, every fixed ratio $s/U^2$, and interaction-shifted parameters). The Milestone ($\limsup m/U^3 < \infty$) and the Full Task ($\limsup m/U^3 = 0$) remain open.

## Method

1. **Global strip-measure and kinetic convexity bounds (Lemmas 1–1b):** Direct trigonometric substitution, continuous layer-cake rearrangement, and an exact Beta integral establish a uniform strip-measure bound $\nu_s(E_0, \Delta) \le C_{\mathrm{strip}} \Delta^{3/4}$ ($C_{\mathrm{strip}} = 4\sqrt{2}\Gamma(1/4)^2/\pi^{5/2}$) for all $s, E_0 \in \mathbb{R}$, yielding global $3/4$-Hölder continuity of the integrated density of states, uniform kinetic convexity $T_s(\rho+m/2)+T_s(\rho-m/2)-2 T_s(\rho) \ge c_K m^{7/3}$, discrete-to-continuum quantile error $\le 5\pi/L$, and uniform Laplace-damping sums.
2. **Particle-hole decomposition and weighted anti-commutator bound (Lemma 2):** Rewriting $n_{r\sigma} - \rho_\sigma = d_{r\sigma} + b^*_{r\sigma} + b_{r\sigma}$ relative to canonical nested Fermi seas $F(N_\sigma)$ separates $H_L^{\mathrm{can}}$ into the uniform Hartree–Fock energy, the kinetic excitation operator $\mathbb{T}$, quasiparticle-conserving terms $V_{\mathrm{even}}$, mixed terms $V_{\mathrm{cross}}$, and four-quasiparticle pair creation/annihilation $V_{\mathrm{pair}}$. A weighted three-fermion anti-commutator estimate bounds $R_{p_1} R_{p_1}^* \le \{R_{p_1}, R_{p_1}^*\}$ in terms of shell densities alone.
3. **Geometric-shell double-product, triple-product, and $V_{\mathrm{cross}}$ bounds (Lemmas 3–4):** Partitioning excitation energies into geometric shells $\Lambda_j = 8^{1-j}$ yields a log-free bound $\pm V_{\mathrm{even}} \le C_{\mathrm{even},1} U \mathbb{T}^{(1/2)}_{>\Lambda_K} + C_{\mathrm{even},2} U \Lambda_K^{5/4} L^2$ and a triple-product bound $\sum_r n_{r,1} n_{r,2} n_{r,3} \le C_{\mathrm{tr}} \mathbb{T} + O(L^{-2}) L^2$, which combines with a one-line site-wise Cauchy–Schwarz estimate to bound unconjugated $V_{\mathrm{cross}}$ by $2c\mathbb{T} + O(c^{-5/2} U^{7/2}) L^2 + O(L^{-2}) L^2$.
4. **Laplace-damped unitary Schrieffer–Wolff transformation (Lemmas 5–8):** Conjugating by $e^S$ with generator $S = B^* - B$ and smooth cutoff $\phi_\kappa(E) = \int_0^{\kappa^{-1}} e^{-\tau E}\,d\tau$ ($\kappa = U^{8/9}$) eliminates $W_\kappa = V_{\mathrm{pair}}(0) - V_{\mathrm{pair}}(\kappa^{-1})$ via an exact Duhamel identity and isolates $e^S V_{\mathrm{cross}} e^{-S} = V_{\mathrm{cross}} + \int_0^1 e^{tS}[S, V_{\mathrm{cross}}] e^{-tS}\,dt$. Four uniform Gronwall bounds under $e^{tS}$ (on $\mathbb{T}$, $\mathbb{T}^{(1/2)}_{>\Lambda_K}$, $\mathbb{T}_\kappa$, and $\mathcal{N}$) and exact contraction expansions of $[S, W_\kappa]$ and $[S, V_{\mathrm{cross}}]$ prove Theorem B. Comparing polarized and unpolarized sectors via nested-Fermi-sea telescoping (Lemma 8) and optimizing over $h > 0$ yields Theorem C.

## Files

- `PROOF.md`: Complete, self-contained mathematical proof (Theorems A, B, C and Lemmas 1–8), role of computation, and relation to earlier work.
- `verify.py`: Standalone Python verification script (421 certified checks using `sympy` and `python-flint` `arb`/`acb_mat` ball arithmetic, zero floating-point literals).
- `check_output.txt`: Exact captured stdout of `verify.py` under isolated execution.
- `README.md`: Overview, method summary, file list, usage, and sources.
- `log.md`: Dated UTC work log, opened-source hashes, failed/abandoned attempts, verification record, and sibling file SHA-256 digests.

## How to Run Verification

Requires Python 3 with `sympy` and `python-flint` (`arb`/`acb_mat`). From this directory, run (substituting the path to your Python executable if dependencies are installed in a virtual environment):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error verify.py
```

Running with `-O` produces byte-identical output and zero bytes on stderr; passing any unexpected argument (e.g. `verify.py --extra`) exits with status `2` and zero bytes on stdout. Runtime is approximately 3–5 seconds on a single CPU core with under 120 MB RAM.

## Sources

1. J. Wojtkiewicz and P. H. Chankowski, "Ground state energies of the Hubbard models and the Hartree Fock approximation", arXiv:2209.02361v1 (2022; unrefereed arXiv preprint version of *Rep. Math. Phys.* **92**, 227–241, 2023).
2. H. Isobe and L. Fu, "Supermetal", arXiv:1905.05188v2 (2019; arXiv version of *Phys. Rev. Research* **1**, 033206, 2019).
3. R. Ojajärvi, A. V. Chubukov, Y.-C. Lee, M. Garst, and J. Schmalian, "Pairing at a single Van Hove point", arXiv:2408.05572v1 (2024; arXiv version of *npj Quantum Mater.* **9**, 105, 2024).
4. I. S. Tupitsyn, B. Currie, A. V. Chubukov, B. V. Svistunov, E. Kozik, and N. V. Prokof'ev, "Avoided Stoner instability at a single ordinary Van Hove point", arXiv:2605.28761v1 (2026; arXiv version of *Phys. Rev. Lett.* **137**, 266502, 2026).
