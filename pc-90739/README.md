# PC-90739: Solid Phase and Dual-Field Delocalization in the 2D Vector Coulomb Gas of Dislocations

## Results

We resolve **Milestone 1** (Part 1 of the Task) for the exact lattice-regularized two-dimensional vector Coulomb gas of edge dislocations on the triangular torus $\Lambda_L = \mathbb{T}/L\mathbb{T}$ defined in PC-90739, and establish the vector analogue of the Fröhlich–Spencer delocalization theorem for its dual stress field:

1. **Theorem 1 (Solid phase for all $E_c > 0$ and quantitative rigidity).** With explicit certified universal constants $\delta_0 = 1/500$, $B_* = 16\,000\,000$, and $C_0 = 15\,500$, let $\kappa(K, E_c) = \min\bigl(1, \frac{\sqrt{3} E_c}{2\delta_0 K}\bigr)$ and $E_c' = E_c - \frac{\kappa(K, E_c)\delta_0 K}{\sqrt{3}} \ge \frac{E_c}{2}$. For every $K > 0$, every $E_c > 0$, and every $\beta > 0$ with $\kappa(K, E_c)\beta K \ge B_*$ and $\beta E_c' \ge C_0 + 1$, every $L \ge 2$ and every interior dual mode $k \in \Lambda_L^* \setminus \{0\}$ with $|R_k| = 1$ satisfy
   $$0 \;\le\; \chi_L(k) \;\le\; \eta(\beta) := 16\sqrt{3}\, \beta K\, e^{-2(\beta E_c' - C_0)}.$$
   Taking $L \to \infty$ first and then $k_0 \to 0$ yields $K(1 - \eta(\beta)) \le K_R^-(\beta) \le K_R^+(\beta) \le K$. In particular, for every $K > 0$ and every $E_c > 0$:
   - $\beta_m(E_c) \le \beta_0(K, E_c, 1/2) < \infty$ (Part 1 of the Task / Milestone 1, strengthened from large $E_c > E_0(K)$ to all $E_c > 0$), and
   - $\lim_{\beta \to \infty} K_R^-(\beta) = \lim_{\beta \to \infty} K_R^+(\beta) = K$ exponentially fast in $\beta$.
2. **Theorem 2 (Vector Fröhlich–Spencer dual-field delocalization).** In the same parameter regime (where $z = e^{-\beta E_c} < e^{-C_0} < 1/3$, so the dual measure $\langle \cdot \rangle_{\mathrm{dual}, L}$ is a positive probability measure), every $L \ge 2$ and every zero-sum vector field $f : \Lambda_L \to \mathbb{R}^2$ satisfy
   $$\exp\left(\frac{1 - \eta(\beta)}{2} \langle f, G_L f \rangle\right) \;\le\; \left\langle e^{\langle \phi, f \rangle} \right\rangle_{\mathrm{dual}, L} \;\le\; \exp\left(\frac{1}{2} \langle f, G_L f \rangle\right),$$
   and hence $(1 - \eta(\beta)) \langle f, G_L f \rangle \le \langle \langle \phi, f \rangle^2 \rangle_{\mathrm{dual}, L} \le \langle f, G_L f \rangle$.

**Scope note.** This is a complete rigorous proof of Milestone 1 (Part 1 of the Task) and dual-field delocalization. Milestone 2 ($\liminf_{\beta \downarrow \beta_m} \beta K_R^-(\beta) \ge 16\pi$), Part 2 of the Task / Milestone 3 (the $16\pi$ universal jump), and Milestone 4 remain open.

## Method

1. **Exact Parseval core-energy shift and local biharmonic splitting:** On neutral configurations $b \in \Omega_L$, adding $\delta I_2$ to the kernel $M(k)$ shifts $E_c \mapsto E_c - \delta K/\sqrt{3}$ identically. Using the range-$1$ triangular discrete curl $\nabla_d^\perp$ (whose longitudinal error vanishes through fourth order by $D_6$ symmetry) and discrete Laplacian $\Delta_d$, we certify $M_{\mathrm{loc}}(k) = D^\perp(k) D^\perp(k)^T / \lambda_d(k)^2 \preceq M(k) + \delta_0 I_2$ across the entire Brillouin zone (including boundary modes by averaging over $R_k$) with $\delta_0 = 1/500$, plus $M(k) \preceq \lambda_d(k)^{-1} I_2$. This splits the dual field into independent Gaussian components $\phi_\delta = \nabla_d^\perp \psi + \phi_{\mathrm{rem}}$, where $\psi$ has a strictly local lattice biharmonic action $\frac{\sqrt{3}}{4\kappa\beta K}\sum_r (\Delta_d \psi(r))^2$.
2. **Vector multiscale expansion and zero-mode elimination:** Adapting the finite-volume Fröhlich–Spencer combinatorial expansion to $\mathcal{B}_0$-valued vector densities in coordinate $\ell_\infty$ distance $d_\infty$ (bilipschitz equivalent to Euclidean torus distance $d_2$ on $\Lambda_L$), we represent the partition function as a convex combination of ensembles of well-separated neutral densities, eliminating the single non-neutral density via the $\mathbb{R}^2/\mathbb{T}^*$ zero-mode integral.
3. **Decreasing-radius $C^2$ biharmonic spin-wave flattening:** For each separated non-neutral square $s \in S_k^{\mathrm{sep}}(\rho^*)$ ($k \ge 10$), we construct a $C^2$ biharmonic annulus profile using a quintic Hermite cutoff and inductively flatten it to an affine function on every smaller disk $D^{++}(\rho')$ in decreasing radius order. A unique affine-agreement invariant guarantees zero perturbation to previously flattened disks and geometric area contraction ($q = 9/2048 < 1/200$) across nesting depths, yielding $\sum_r (\Delta_d u_{s,\rho^*}(r))^2 \le 8\,650 \gamma^2$ and exact inter- and intra-density biharmonic orthogonality. Complex translation of $\psi$ alone (holding $\phi_{\mathrm{rem}}$ fixed) followed by averaging over $\phi_{\mathrm{rem}}$ preserves joint $(\psi, \phi_{\mathrm{rem}}) \mapsto (-\psi, -\phi_{\mathrm{rem}})$ parity for the cosine-shift Jensen bound, yielding Theorems 2 and 1.

## Files and reproduction

- `PROOF.md`: complete self-contained mathematical proof of Theorems 1 and 2 and all supporting lemmas.
- `verify.py`: deterministic exact-rational (`fractions.Fraction`) and certified ball-arithmetic (`flint.arb`) verification script certifying all algebraic identities, Brillouin-zone matrix inequalities, polynomial derivative bounds, geometric packing/separation constants, final thresholds, and finite-torus checks. Contains no floating-point operations and no `assert` statements.
- `check_output.txt`: exact stdout produced by running `verify.py`.
- `log.md`: dated UTC work log.

To reproduce `check_output.txt` (requires Python 3 with `python-flint >= 0.9`; completes in about 1 second on a single core):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -W error -I -B -O verify.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -W error -I -B verify.py
```

Both commands exit with code `0`, empty stderr, and byte-identical output ending in `VERIFIED` matching `check_output.txt`.

## Sources

All sources below were opened and verified directly:

- D. Carpentier and P. Le Doussal, "Electromagnetic Coulomb gas with vector charges and 'elastic' potentials: renormalization group equations", *Nucl. Phys. B* 795, 491–518 (2008), arXiv:0707.2667v1.
- P. Falco, "Critical exponents of the two dimensional Coulomb gas at the Berezinskii–Kosterlitz–Thouless transition", arXiv:1311.2237v2 (2013).
- V. Kharash and R. Peled, "The Fröhlich–Spencer proof of the Berezinskii–Kosterlitz–Thouless transition", arXiv:1711.04720v1 (2017).
