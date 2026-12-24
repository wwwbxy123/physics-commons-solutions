# PC-3514: Partial Results on Strong Precompactness of Generic Finite-Enstrophy 2D Euler Orbits

- **Problem:** PC-3514 (PC-003514) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-3514
- **Claim:** `partial result` (no milestones; expert verification; no checking program for this problem)

## Summary of Results

We prove three self-contained partial results toward PC-3514 (without using the unrefereed preprints arXiv:2604.14100 or arXiv:2603.13079 as black boxes):

1. **Theorem 1 (Canonical $H^1$-continuous evolution, Baire dichotomy, and $\mathbb{T}^2$ obstruction):** A quantitative $H^1$ weak–strong stability bound gives a canonical dense $G_\delta$ set $\mathcal{G}_{\max}(D) \subset H^1_\sigma(D)$ ($D \in \{\mathbb{T}^2, \mathbb{R}^2\}$) containing $H^3_\sigma(D)$ with unique, energy- and enstrophy-preserving, distribution-preserving global energy-admissible weak solutions and strong $H^1$-continuity of the solution map (no DiPerna–Lions theory or Young measures needed). We prove equivalence with nonzero-mean $\mathbb{T}^2$, an exact Baire dichotomy for residuality of non-precompact orbits, and the bound $\|P_{>1}\omega_t\|_{L^2} \le \sqrt{2}\,\|P_{>1}\omega_0\|_{L^2}$ on $\mathbb{T}^2$, ruling out globally uniform thresholds $\|P_{>N}\omega_t\|_{L^2} > c\|\omega_0\|_{L^2}$ near nonzero first Laplacian eigenfunctions.
2. **Theorem 2 (Baire-generic late-time unboundedness in $H^{1,\phi}_\sigma(D)$):** For nondecreasing polynomially bounded Fourier weights $\phi : [0, \infty) \to [1, \infty)$:
   - On $\mathbb{T}^2$, whenever $\sup_{\Lambda > 1} \limsup_{R \to \infty} \phi(\Lambda R)/\phi(R) = +\infty$ (including all $H^{1+s}_\sigma(\mathbb{T}^2)$, $s > 0$, closing $0 < s \le 1$ below arXiv:2603.13079v2), $\limsup_{t \to +\infty} \|S_t u_0\|_{H^{1,\phi}} = +\infty$ on a dense $G_\delta$ subset $\mathcal{R}_\phi \subset H^{1,\phi}_\sigma(\mathbb{T}^2)$ with $\mathcal{R}_\phi \subset \mathcal{G}_{\max}(\mathbb{T}^2)$.
   - On $\mathbb{R}^2$, whenever $\limsup_{R \to \infty} \phi(R \min(\phi(R)^{1/2}, R))/\phi(R) = +\infty$, the same holds on a dense $G_\delta$ subset $\mathcal{R}_\phi \subset H^{1,\phi}_\sigma(\mathbb{R}^2)$ with $\mathcal{R}_\phi \subset \mathcal{G}_{\max}(\mathbb{R}^2)$. This covers all $H^{1+s}_\sigma(\mathbb{R}^2)$ ($s > 0$) and slowly varying weights such as $\exp((\log(e+r))^\beta)$ for $\beta \in (1/2, 1)$ and $\exp((\log(e+r))^{1/2}\log\log(e^e+r))$, strictly containing $\bigcup_{s>0} H^{1+s}_\sigma(\mathbb{R}^2)$.
3. **Theorem 3 (Exact-$H^1(\mathbb{R}^2)$ non-precompactness in $D_m$-symmetric sectors, $m \ge 1$):** Every global weak solution in $C_w([0, \infty); L^2_\sigma) \cap L^\infty([0, \infty); H^1_{\sigma, \mathrm{odd}}(\mathbb{R}^2))$ satisfies $\limsup_{T\to\infty} \frac{1}{T}\int_0^T \int_{-R}^R u_1(t, x_1, 0)^2\,dx_1\,dt \le \frac{6}{R}\limsup_{t\to\infty}\|u_t\|_{L^2(\mathbb{R}^2\setminus B_R)}^2$ and, for $E_0 > 0$ and $T \ge R_0^3 Z_0 / E_0^2$, the rate $\le 27 E_0^{4/3} Z_0^{1/3} T^{-1/3}$ (no sign, $L^1$, or compact-support assumption). Combined with a logarithmic cutoff on $S_m = \{0 < \theta < \pi/m\}$, whenever $\min(M_+, M_-) < \infty$ and $M_+ \neq M_-$, $\liminf_{T\to\infty} \frac{1}{T}\int_0^T \|\omega_t\|_{L^2(\mathbb{R}^2\setminus B_R)}^2\,dt \ge 2m\,\mathcal{E}_m(\omega_0) > 0$, yielding failure of strong $H^1(\mathbb{R}^2)$ precompactness via spatial escape (and, for $m \ge 2$, failure modulo all rigid motions with lower bound $2(m-1)\mathcal{E}_m(\omega_0) > 0$). Single-signed data on $S_m$ satisfy $\lim_{T\to\infty} \frac{1}{T}\int_0^T \|u_t\|_{H^1(B_R)}^2\,dt = 0$ (no $L^1$ assumption). This gives dense $G_\delta$ non-precompactness in the closed cone $H^1_{\sigma, D_m, +}(\mathbb{R}^2)$ (exact $H^1$ topology) and in $Y_m = H^1_{\sigma, D_m}(\mathbb{R}^2) \cap \{\omega \in L^1\}$, and density in $H^1_{\sigma, D_m}(\mathbb{R}^2)$. An explicit stationary $H^4_\sigma$ vortex array shows $M_+ \neq M_-$ is necessary.

## Exact Scope (What Remains Open)

- Full PC-3514 — residuality of non-precompact orbits in $H^1_\sigma(\mathbb{T}^2)$, in full unsymmetric $H^1_\sigma(\mathbb{R}^2)$, and in full sign-changing $H^1_{\sigma, D_m}(\mathbb{R}^2)$ — remains open.
- In Theorem 2, $H^{1,\phi}_\sigma(D)$ is meager in $H^1_\sigma(D)$, and unboundedness is proved in $H^{1,\phi}$, not in $H^1$. Theorem 2(b) does not reach $\exp((\log(e+r))^\beta)$ for $\beta \le 1/2$ or logarithmic weights.
- In Theorem 3, non-precompactness arises from spatial escape (loss of tightness), not fine-scale frequency mixing, and $H^1_{\sigma, D_m}(\mathbb{R}^2)$ is a closed proper (nowhere dense) subspace of $H^1_\sigma(\mathbb{R}^2)$.

## Method

- **Theorem 1:** Direct relative-energy $L^2$ weak–strong stability, integration by parts in $\langle \omega - \omega^v, \omega^v \rangle$, Radon–Riesz, Baire category on the $F_{\sigma\delta}$ precompact set, and conservation of $\|\omega\|_{L^2}^2 - \|u\|_{L^2}^2$.
- **Theorem 2(a):** Self-contained proof of unbounded Lagrangian deformation on $\mathbb{T}^2$ (following Alazard–Rimah Said, arXiv:2603.13079v2, Section 5, with an elementary Newtonian-potential $C^{1/2}$ Biot–Savart bound), paired with high-frequency divergence-form vorticity perturbations and finite-band $L^2$ weak–strong stability.
- **Theorem 2(b):** A $q$-fold symmetric shielded-annulus vortex with exponential polar Biot–Savart shielding, non-stationary phase for the initial Fourier tail, far-field translation with $O(L^{-2})$ interaction residual, and spatial orthogonality on a finite Fourier band.
- **Theorem 3:** Localized horizontal-impulse identity in the upper half-plane with an explicit quintic $C^2_c$ cutoff, logarithmic-capacity cutoff on $S_m$, equimeasurability via radial mollification, Gaussian heat-flow smoothing for the positive cone, and a radial $(1-r^2)^5$ stationary counterexample.

## Contents

- `proof.md` — complete statements, proofs, scope, obstructions, and references.
- `verify.py` — standalone offline verification script for the symbolic identities, exact rational constants, and negative controls (221 checks).
- `check_output.txt` — exact output of `verify.py` (verified byte-identical across four isolated/optimized clean-directory runs).
- `log.md` — UTC-timestamped work and prior-art log.
- `issue_draft.md` — draft GitHub solution issue (not posted).

## Primary Sources

- L. Galeati (2026), arXiv:2604.14100v1 (unrefereed): https://arxiv.org/abs/2604.14100
- T. Alazard and A. Rimah Said (2026), arXiv:2603.13079v2 (unrefereed): https://arxiv.org/abs/2603.13079
- T. D. Drivas and T. M. Elgindi (2023), EMS Surv. Math. Sci. 10(1), 1–100: https://doi.org/10.4171/emss/66 (https://arxiv.org/abs/2203.17221)
- Y. Brenier, C. De Lellis, and L. Székelyhidi Jr. (2011), Comm. Math. Phys. 305(2), art. 351: https://doi.org/10.1007/s00220-011-1267-0 (https://arxiv.org/abs/0912.1028)
- Full bibliography and inspection disclosures (including [BL15], [CMO24], [ILN03], [MB02], [DL89], [ACJQ26], [CJY24]) are in Section 7 of `proof.md`.

## Offline Reproduction

Requires Python 3 (tested with Python 3.13.18) and SymPy (tested with SymPy 1.14.0); no network access or data files are needed. From a directory containing `verify.py`:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

All four commands produce output byte-identical to `check_output.txt` (1,273 bytes, ending with `ALL 221 CHECKS PASSED.`). Note that `verify.py` contains no user-level floating-point literals, `float()` calls, or `evalf` calls and reduces all quantitative inequalities to exact `fractions.Fraction` comparisons; however, we do not claim zero internal floating-point operations inside SymPy's own general routines (such as `simplify` or `limit`). Also, `verify.py` verifies only the symbolic identities and exact constants, not the functional-analytic/PDE arguments in `proof.md`.
