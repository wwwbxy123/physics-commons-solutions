# Onsager Relaxation Slope Bound (Milestone 1) for the Dilute 1:1 Hard-Core Electrolyte of Brownian Ions

## Results

This package contains a complete, self-contained proof of **Milestone 1** of PC-90715 (the Onsager relaxation lower bound on the conductivity reduction of a dilute three-dimensional 1:1 restricted primitive model of Brownian ions on the periodic torus $\Lambda_L = (\mathbb{R}/L\mathbb{Z})^3$ with zero-mean periodic Coulomb potential $G_L$), together with exact finite-volume mobility concavity and the canonical Debye–Hückel free-energy asymptotic on $\Lambda_L$:

- **Theorem 1 (Milestone 1):** For every choice of temperature $k_B T > 0$, dielectric permittivity $\varepsilon > 0$, charge $q > 0$, ionic mobilities $\kappa_+, \kappa_- > 0$, and hard-core diameter $a > 0$, with Bjerrum length $\ell_B = q^2/(4\pi\varepsilon k_B T)$ and $\sigma_+(c) = \limsup_{L\to\infty} \sigma_{L, 2\lfloor c L^3\rfloor}$,
  $$\liminf_{c \to 0^+} \frac{1}{\sqrt{c}}\Bigl(1 - \frac{\sigma_+(c)}{\sigma_0(c)}\Bigr) \ge \mathcal{B}\,\ell_B^{3/2}, \qquad \mathcal{B} = \frac{2\sqrt{\pi}(\sqrt{2} - 1)}{3} = \frac{1}{3}\Bigl(1 - \frac{1}{\sqrt{2}}\Bigr)\sqrt{8\pi} = 0.4894496158\ldots$$
  In particular, the limiting relaxation slope is independent of both $a$ and $(\kappa_+, \kappa_-)$.
- **Proposition 1 (Exact finite-$L, N$ mobility concavity):** For every $L \ge 6a$ and $M \ge 1$ with $\Omega_{L,2M} \ne \emptyset$, the normalized conductivity ratio $\theta \mapsto \sigma_{L,2M}(\kappa_+, \kappa_-)/\sigma_0(M/L^3)$ ($\theta = \kappa_+/(\kappa_+ + \kappa_-) \in (0, 1)$) is concave, symmetric under $\theta \leftrightarrow 1 - \theta$, and attains its global maximum at $\kappa_+ = \kappa_-$.
- **Theorem 2 (Canonical Debye–Hückel free energy and ensemble equivalence on $\Lambda_L$):** Establishes both qualitative low-density equivalence of ensembles on $\Lambda_L$ (for all $c \le c_{\mathrm{eq}}(T, a)$) and the quantitative finite-$L$ canonical Debye–Hückel free-energy expansion to accuracy $O(\ell_B^{-3}\rho^{3/2 + 1/256})$ uniformly in $L \ge L_0(c, T, a)$.
- **Open milestones:** Milestone 2 (the complementary lower bound on $\sigma_-(c)$, i.e., $\limsup_{c\to 0^+} c^{-1/2}(1 - \sigma_-(c)/\sigma_0(c)) \le \mathcal{B}\ell_B^{3/2}$) and Milestone 3 (asymmetric valences $z_+ \ne -z_-$ and hydrodynamic Stokes solvent advection) are not proved here and remain open.

All equilibrium inputs are proved from scratch directly for the canonical ensemble on the periodic torus $\Lambda_L$ at arbitrary fixed $T, a > 0$.

## Method

1. **Exact periodic Newton shell representation, stability, and ensemble equivalence:** Using the Ewald representation of $G_L$ ($\xi_{\mathrm{SC}} = 2.837297\ldots$, $H(0) < 0$, $G_1 > -1/10$) and spherical shell smearing $\omega_{a/2}$ on $\Lambda_L$, neutrality cancels the constant-Laplacian shift $\frac{a^2}{12\varepsilon L^3}$ identically, giving Ruelle stability $\beta U_L \ge -\frac{\ell_B}{a} N$ for all $L \ge 6a$ and grand-canonical $p$-point correlation domination by a Poisson process via Penrose's hard-core tree-graph bound. A finite-range shell splitting $G_L = V_\ell^{\mathrm{cut}} + W_\ell$ together with a Stillinger–Lovett bound and sign-flip Jensen packing yields exact low-density equivalence of ensembles on $\Lambda_L$.
2. **Two-Pauli–Villars splitting and cube-discretized two-well Sine-Gordon free energy:** Splitting $\beta q^2 G_L$ into a 2-PV long-range covariance $C_q$ at scale $\mu = \ell_B^{-1}\rho^{33/80}$ and a short-range kernel $V_s$ keeps $\int |\mathbf{k}|^2 \hat{C}_q < \infty$ while the short-range Mayer gas has exact Yukawa-shell Ruelle stability and converges with parameter $I \asymp \rho^{7/40}$. Charge symmetry converts the $n = 2, 3$ linear terms into a pointwise cosine sandwich, and a cube-discretized two-well Sine-Gordon upper bound on cubes of side $\ell \asymp \ell_B \rho^{-117/320}$ keeps bad cubes strictly massive ($\theta_0 \in (\frac{1}{5}, \frac{1}{4})$), giving both unperturbed and $(t\eta|\hat{\rho}_q|^2 - t V_n|\hat{\rho}_n|^2)$-perturbed Debye–Hückel free energies to accuracy $O(\ell_B^{-3}\rho^{385/256})$. A canonical tilt and neutral-pair addition transfer these bounds to the canonical ensemble on $\Lambda_L$.
3. **Local smoothed-density tail bounds and bounded-density trial function:** Using the exponentially decaying mollifier $K(\mathbf{x}) = e^{-\sqrt{1+|\mathbf{x}|^2}}$ ($|\nabla h_{\ell_0}| \le \ell_0^{-1} h_{\ell_0}$), a complex Cameron–Martin shift and spatially varying free-energy upper bound control the intermediate sub-Gaussian upper tail $\mathbb{P}(n_\pm(0) > (1+\delta_1)c) = O(\rho^{1/2 + 1/512})$, while ensemble equivalence and grand-canonical Poisson domination control the extreme second-moment tail to $O(e^{-N_0})$. An $S$-invariant smooth trial function $\varphi_{\mathrm{mod}}(\mathbf{X}) = \int \Psi(n_+) g_0 \Psi(n_-)$ saturating smoothly over width $O(c)$ cancels $\Psi''$ identically in the linear term, bounds all cutoff derivatives deterministically with zero $\delta_1^{-1}$ loss, and evaluates the Dirichlet functional to yield the exact Onsager relaxation slope $\mathcal{B}\ell_B^{3/2}$.

## Files and reproduction

- `PROOF.md`: Complete, self-contained mathematical proof of Theorem 1, Proposition 1, and Theorem 2, with scope, relation to earlier work, and certified computation index.
- `verify.py`: Certified arithmetic verifier using only Python standard library (`fractions`, `sys`) and `python-flint` (`flint.arb`, 60-digit rigorous ball arithmetic), with zero floating-point operations and zero `assert` statements.
- `check_output.txt`: Exact output of running `verify.py`.
- `README.md`: Summary of results, method, files, reproduction, and sources.
- `log.md`: Dated UTC work log, including abandoned approaches and resolved issues.

To reproduce all seven certified numerical, quadrature, rational-exponent, and algebraic checks (requires Python 3 and `python-flint`; runtime under 1 second):

```bash
python3 -u -W error -I -B -O verify.py
```

The script prints seven `[Check k] OK:` lines and ends with `VERIFIED` (exit status 0). Passing unexpected command-line arguments exits with status 2 and `NOT VERIFIED`.

## Sources

1. V. Démery and D. S. Dean, "The conductivity of strong electrolytes from stochastic density functional theory", J. Stat. Mech. (2016) 023106, doi:10.1088/1742-5468/2016/02/023106, arXiv:1510.05861v1.
2. Y. Avni, R. M. Adar, D. Andelman, and H. Orland, "Conductivity of concentrated electrolytes", Phys. Rev. Lett. 128, 098002 (2022), doi:10.1103/PhysRevLett.128.098002, arXiv:2110.07008v3.
3. D. C. Brydges and Ph. A. Martin, "Coulomb systems at low density: a review", J. Stat. Phys. 96 (1999) 1163–1330, doi:10.1023/A:1004600603161, arXiv:cond-mat/9904122v1.
