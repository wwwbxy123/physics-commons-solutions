# PC-90827 (issue #6391) — Partial Result Toward Milestone 1

## Result

This package proves a self-contained **partial result** for the doped square-lattice bilayer fermion model with intralayer nearest-neighbor hopping ($t = 1$) and isotropic antiferromagnetic interlayer exchange $J \sum_i \mathbf{S}_{i1}\cdot\mathbf{S}_{i2}$ (PC-90827, `OpenRSI-Foundation/physics-commons#6391`). It does **not** solve the full Task or close Milestone 1 (fixed finite $J$, $L \to \infty$ at $\delta = 1/2$). No unrefereed preprint is used as a black box.

1. **Theorem 1 (Canonical ground-state structure, all $J > 0$, $0 < M < L^2$):** Every ground state in $\mathcal{H}_{L,M} = \{N_1 = N_2 = M\}$ lies in equal per-layer $\eta$-pairing pseudospin sectors $\boldsymbol{\eta}_1^2 = \boldsymbol{\eta}_2^2 = \eta_r(\eta_r+1)$ ($0 \le r \le \lfloor (M-1)/2\rfloor$, at most one state per $r$), is a total spin singlet ($\mathbf{S}_{\mathrm{tot}} = 0$), and is invariant (eigenvalue $+1$) under translations, $D_4$, and layer exchange. The pairing correlators satisfy $\langle \Phi_i^\dagger \Phi_j\rangle_{L,M,J} > 0$ strictly for all $i, j \in \Lambda_L$. For $M = 1$ (all $J > 0$) or $J \ge 43/\delta$ ($\delta = 1 - M/L^2$), the ground state is unique ($r = 0$) and $E_{L,m+1}(J) < E_{L,m}(J)$ for $0 \le m \le M-1$.
2. **Theorem 2 (Fermionic Lee–Yang theorem and uniform pairing-field gap, all $J \ge 0$, arbitrary real $\mu_i$):** An exact three-term decomposition of $\mathbf{S}_{i1}\cdot\mathbf{S}_{i2}$ yields multivariate zero-freeness of $Z_{L,\beta}(z, w)$ in $\mathrm{Re}\,z_{i\sigma}, \mathrm{Re}\,w_{i\sigma} > 0$ (all zeros in a uniform pairing field $\lambda$ lie on $\mathrm{Re}\,\lambda = 0$), holomorphic extension of $p_\beta$ and $p_\infty$ to $\{\mathrm{Re}\,\lambda > 0\}$, the correlation inequality $\lvert \mathrm{cov}_\beta(X_i(s), X_j)\rvert \le \langle W_i(s) W_j\rangle_\beta$, monotonicity of $m(J,\mu,\lambda)/\lambda$ on $(0,\infty)$, and a nondegenerate ground state with uniform spectral gap $E_1 - E_0 \ge \lambda/8$ for all $\lambda > 0$.
3. **Theorem 3 (Spin-$1/2$ XXZ minimizing states and certified energy ceiling):** Every symmetrized energy-minimizing state $\omega \in \mathcal{M}_\Delta$ ($\Delta > 0$) obeys axial bond-centered reflection positivity, Marshall signs, stationarity, perturbative positivity, the shifted-RP local-source inequality, and the generalized KLS density cap; $E_{0,L}^{\mathrm{XXZ}}(\Delta)$ is attained in $S_{\mathrm{tot}}^z = 0$ on every even torus. An exact rational RP-grafted-bath certificate on a $2\times 2$ patch with coupled $2$-qubit face baths proves $e_*(3/4) \le -0.6258$ (and $e_*(1) \le -0.6621$).
4. **Theorem 4 (Uniform-in-$L$ third-order Schrieffer–Wolff lift at $\delta = 1/2$):** Canonical and grand-canonical ground-state energies match the $\Delta = 3/4$ XXZ effective model ($\tilde t = 8/(3J)$, $\mu_0(J) = -\frac{3}{8}J - \frac{4}{3J}$) to $O(L^2/J^3)$ uniformly in $L$ and $M$ (the $O(L^2/J^2)$ term vanishes by bipartite sublattice parity). Stated in terms of $\gamma_* = \gamma_*(3/4) = \inf_{\omega\in\mathcal{M}_{3/4}} \mu_\omega(\{Q\})$ (assuming $\gamma_* > 0$; not proved unconditionally here): (a) full-torus ODLRO $S_{L,L^2/2}(J) \ge v$ for any $0 < v < 4\gamma_*$ whenever $L \ge L_0$ is even and $J \ge \max(J_0, L/c)$; (b) fixed-$J$, $L_k \to \infty$ canonical mesoscopic order on $b \times b$ boxes with $1 \le b \le c J$ for all $M_k/L_k^2 \to 1/2$, hence $\liminf_{k\to\infty} L_k^2 S_{L_k,M_k}(J) \ge v \lfloor c J\rfloor^2$; (c) fixed-$J$ grand-canonical pairing $m(J,\mu_0(J),\lambda) \ge u$ (for any $0 < u < 2\sqrt{2\gamma_*}$) for all $\lambda \ge C_1/J^3$, and $\lim_{\lambda\downarrow 0} m(J,\mu_0(J),\lambda)/\lambda \ge (u/C_1) J^3$.

Section 6 of `PROOF.md` also documents the structural obstructions preventing a direct closure of Milestone 1 by combining `hexagon:2612.06186v1` and `arXiv:2612.23527v3`.

## Method

- Two-leg Hilbert–Schmidt matrix representation of $\mathcal{H}_{L,M}$, $\eta$-pairing $\mathfrak{sl}_2$ decomposition, irreducibility on $\ker\eta^-$ via single–(holon/doublon) swaps and doublon–holon breaking, and an SVD inequality separating unequal pseudospin sectors via $\lambda_{\max}(N_s)$.
- Anderson pseudospin Bogoliubov rotation on each rung plus an exact three-term nilpotent-pair identity for $\mathbf{S}_{i1}\cdot\mathbf{S}_{i2}$, combined with self-contained proofs of $\Gamma$-contractive BdG zero-freeness, Asano contraction, $U(1)$-rotated quadratic-discriminant covariance bounds, and adaptive-Trotter midpoint-correlator decay.
- Real-matrix Dyson-series reflection-positivity bath grafting with iterative doubling in $x$ and $y$, certified by exact rational $LDL^T$ factorization ($16\times 16$) and exact integer Rayleigh quotients ($2048$ even-parity $12$-qubit states).
- Periodic-spectrum ($8D \in \mathbb{Z}$) three-step local Schrieffer–Wolff rotation, single-rung CPTP defect reset, a sharp Perron–Frobenius XXZ magnetization-step bound, and noisy Gaussian measurement of the commuting staggered $s^x$ operators.

## Files

- `PROOF.md` — complete self-contained statements and proofs of Theorems 1–4, open obstructions, relation to earlier work, and sources.
- `verify.py` — standalone exact-arithmetic verifier (Python 3 standard library only; exact `int`, `Fraction`, and $\mathbb{Q}(\mathrm{i})$; zero floating-point arithmetic).
- `var_cert.json` — exact integer parameters, $\lambda_{BB}$ bounds, and $298$-orbit trial vectors for Theorem 3(2) (`xxz_3_4` and `heis_1`).
- `check_output.txt` — exact stdout of `verify.py` on the final files.
- `log.md` — dated UTC work log (including failed attempts) and byte sizes / SHA-256 digests of all opened sources.
- `README.md` — this file.

## How to Run

From this directory, with Python 3.10+ (tested on Python 3.13; no third-party packages required):

```bash
python3 -I -B -W error verify.py
```

The script accepts no command-line arguments (exits with status `2` if any are given), runs in a few seconds on a single core, and ends with `VERIFIED` on exit status `0`.

## Sources

All six cited external sources are unrefereed preprints that were opened and inspected (exact byte sizes and SHA-256 digests in `log.md`); none is relied upon as a black box:
`arXiv:2609.23942v2`, `arXiv:2607.10765v1`, `hexagon:2612.06186v1`, `arXiv:2611.03241v1`, `arXiv:2612.23527v3`, and `arXiv:2601.13108v1`.
