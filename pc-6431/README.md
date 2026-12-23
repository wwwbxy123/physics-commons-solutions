# PC-6431: Failure of Domain Monotonicity for the Bartnik Mass under the Exterior No-Horizon Condition

- **Problem:** PC-6431 (PC-006431) — Domain monotonicity of Bartnik mass with the exterior no-horizon condition (https://openrsi.foundation/openrsi-physics/#commons/p/PC-6431)
- **Claim:** `full solution` (negative answer: domain monotonicity fails; no milestones; `verification: expert`, no official checking program)
- **Earlier submission built on:** OpenRSI Physics Commons issue `#2882` for sibling problem PC-11052 by Bo Chen (`@bochencs`, accepted 2026-12-19, grade B; https://github.com/OpenRSI-Foundation/physics-commons/issues/2882 — commit `0c61c1243798d3aaa396349573ea01ea52c70c9e`), whose small-neck, tube-restoration, and protruding-sphere construction is adapted and independently proved in Section 5 of `proof.md`. No accepted submission exists for PC-6431. A final pre-freeze check at 2026-12-23T18:59Z (after `proof.md` and `verify.py` were completed) found one concurrent unreviewed open issue, `#5767` by `@QingyunQian` (created 2026-12-23T18:55:23Z, `Claim: partial result`, https://github.com/OpenRSI-Foundation/physics-commons/issues/5767); only its metadata and `Problem`, `Which open part`, `Claim`, and `Checker verdict` fields were inspected, its `Result` and materials/repository were never opened, and this work does not build on it.

## Result Summary

The answer to PC-6431 is **no**: $m_B(\gamma_1, H_1) \le m_B(\gamma_2, H_2)$ does not hold for every inclusion $\Omega_1 \subset \operatorname{int} \Omega_2$ of compact domains with smooth two-sphere boundaries of strictly positive outward mean curvature in a time-symmetric Riemannian three-manifold of nonnegative scalar curvature, when the no-horizon condition is applied to each exterior separately.

1. **Theorem 1 (Strict positivity for round spheres):** For every $\eta \in (0, 2)$, there exists $c(\eta) > 0$ such that every smooth, connected, orientable, complete, one-ended asymptotically flat (AF) three-manifold $(E, g_E)$ (decay order $p > 1/2$, $R_{g_E} \ge 0$, $R_{g_E} \in L^1(E)$) with boundary isometric to $(S^2, d\omega^2)$ and inward mean curvature $H_E \le \eta$ (covering both exact matching $H_E = \eta$ and $H_E \le \eta$) satisfies $m_{\mathrm{ADM}}(E, g_E) \ge c(\eta)$, provided $\operatorname{int}(E)$ contains no finite disjoint union of smooth embedded minimal two-spheres separating $\partial E$ from the AF end. When $b_1(E) = 0$ (in particular $E \cong \mathbb{R}^3 \setminus B^3$), this holds whenever $\operatorname{int}(E)$ contains no single embedded (hence no single immersed) minimal two-sphere separating $\partial E$ from the end. By scaling, for $\gamma_1 = (8/3)^2 d\omega^2$ and $H_1 = 3/8$ ($r_1 H_1 = 1$), $m_B(\gamma_1, H_1) \ge \frac{8}{3} c(1) > 0$.
2. **Theorem 2 (Bag-of-gold counterexample):** With $\varepsilon := \min(\frac{4}{3} c(1), \frac{1}{2})$, in a smooth rotationally symmetric AF manifold $(M_B, g_B) \cong \mathbb{R}^3$ ($R_{g_B} \ge 0$ compactly supported), $\Omega_1 = \{r \le 8/3\} \subset \operatorname{int} \Omega_2$ have round boundaries ($K_1, K_2 > 0$, $H_1, H_2 > 0$), both admissible classes are nonempty, and $E_2 = M_B \setminus \operatorname{int} \Omega_2$ is exact Schwarzschild of mass $\mu \in (0, \varepsilon)$ with no closed immersed minimal surface at all (and $\partial E_2$ strictly outer-minimizing), giving $m_B(\gamma_2, H_2) \le \mu < \frac{8}{3} c(1) \le m_B(\gamma_1, H_1)$. This also refutes monotonicity when all closed immersed minimal surfaces in the exterior are forbidden (Jauregui [1, §5(iii)]).
3. **Theorem 3 (Horizon-free ambient counterexample):** In a smooth capped-off mass-one Schwarzschild manifold $(M_A, g_A) \cong \mathbb{R}^3$ containing no closed immersed minimal surface anywhere, with $\Omega_1 = \{r \le 8/3\}$ strictly outer-minimizing in $M_A$ (and in $\Omega_2$), there is a smooth three-ball $\Omega_2$ with $\Omega_1 \subset \operatorname{int} \Omega_2$ and $H_2 > 0$ admitting a smooth AF exterior $(E_2, G) \cong \mathbb{R}^3 \setminus B^3$ of mass $\mu \in (0, \varepsilon)$ (compactly supported $R_G \ge 0$, exact isometric collar match to $g_A$) containing no closed immersed minimal surface (connected or disconnected) separating $\partial \Omega_2$ from infinity. Thus $m_B(\gamma_2, H_2) \le \mu < \frac{8}{3} c(1) \le m_B(\gamma_1, H_1)$ even when $\Omega_2$ is horizon-free and $\Omega_1$ is strictly outer-minimizing in $\Omega_2$.

**Scope note:** Theorem 1 does not cover the narrow literal reading that allows $b_1(E) > 0$ while forbidding only a *single connected* immersed minimal two-sphere and permitting a *disconnected* union of minimal two-spheres to separate $\partial E$ from infinity; nor does it treat non-orientable, multi-ended, or non-smooth exteriors. See Remark 1.1 and Section 6 of `proof.md`. (Theorem 3 does not exclude non-separating closed minimal surfaces in $E_2$; $c(1) > 0$ is not evaluated numerically.)

## Method

Theorem 1 glues an explicit smooth fill-in ball $(F, g_F)$ (with $R_{g_F} \ge 0$, $H_F(0) = (\eta + 2)/2 > \eta$, and an inner-trapped sphere) to $(E, g_E)$, applies smooth corner mollification and harmonic flattening (with $m_k \to m_{\mathrm{ADM}}(E, g_E)$), and minimizes perimeter to obtain an outer-minimizing horizon $S_k$ of area at most $\epsilon^2/4$ by Bray's Riemannian Penrose inequality [7, Theorem 1]. If $S_k$ stays strictly in $\operatorname{int}(E)$, its limit violates admissibility; otherwise quadratic tangency (inside $F$ or, via one-sided variations and Allard regularity, on $\partial E$) forces the capacity between a parallel sphere in $F$ and $S_k$ to exceed $1/H_*$. (For $b_1(E) > 0$, minimal-sphere cuts via White [9], a finite subtree of the free-group cover, and Mantoulidis--Schoen [8] positive-scalar-curvature caps reduce to $b_1(\Omega) = 0$ and a single minimal boundary sphere.) The core compact theorem (Theorem 2.1) combines Stern--BKKS level-set estimates [5] for the capacitary potential $u$ and for three auxiliary harmonic functions $w_1, w_2, w_3$ (two dipoles and a localization potential with homogeneous Neumann data on $S$), gradient-flow tubes of $u$, and a 1D greedy jump lemma to bound local median oscillations of $\log \max(v_0, M)$ on a finitely colored grid, contradicting the radial 2-capacity lower bound $\frac{\pi}{80000} \log(1/\rho)$ as $\epsilon \to 0$.

## Package Contents

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete, self-contained proof of Theorems 1, 2, 3, Theorem 2.1, and Corollary 1, plus scope and references.
- `verify.py` — standalone offline verifier (exact `fractions.Fraction`, exact `sympy`, and 256-bit `python-flint` `arb`; zero float literals, zero `assert` statements). Checks all algebraic/symbolic identities (from 3D Christoffel symbols), exact rational exponents, explicit barrier/profile constants, and 303 exact instances of Lemma 2.6, plus negative controls. It is **not** a formal proof-assistant verification of the analytic PDE, topological, or GMT arguments in `proof.md`.
- `check_output.txt` — exact stdout of `verify.py` (20,059 checks across Suites 1--7).
- `log.md` — chronological UTC work log (prior-art searches, failed routes, proof checks, and verification runs).
- `issue_draft.md` — draft submission issue with placeholders for materials, tools, trajectory, and contributors, and unchecked consent boxes.

## Reproduction

Requires Python 3.10+ (tested on Python 3.13.18) with `sympy` (1.14.0) and `python-flint` (0.9.0). No network access or external data files are used. From this directory (or a clean copy containing only `verify.py`), run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (and likewise under `-W error -I -B -O`).

## Sources

For [1]--[9], arXiv TeX e-prints and Crossref metadata were inspected; typeset published journal PDFs were not separately opened.

- [1] J. L. Jauregui (2019), *J. Geom. Phys.* 136, 228--243, DOI 10.1016/j.geomphys.2018.11.005, arXiv:1806.08348v2, https://arxiv.org/abs/1806.08348
- [2] M. T. Anderson (2019), *Pure Appl. Math. Q.* 15(3), 851--873, DOI 10.4310/pamq.2019.v15.n3.a4, arXiv:1903.03822v1, https://arxiv.org/abs/1903.03822
- [3] S. McCormick (2024), *Beijing J. Pure Appl. Math.* 1(2), 455--487, DOI 10.4310/bpam.2024.v1.n2.a2, arXiv:2401.05128v1, https://arxiv.org/abs/2401.05128
- [4] M. T. Anderson and J. L. Jauregui (2019), *Ann. Henri Poincaré* 20(5), 1651--1698, DOI 10.1007/s00023-019-00786-3, arXiv:1611.08755v2, https://arxiv.org/abs/1611.08755
- [5] H. L. Bray, D. P. Kazaras, M. A. Khuri, and D. L. Stern (2022), *J. Geom. Anal.* 32(6), 184, DOI 10.1007/s12220-022-00924-0, arXiv:1911.06754v1, https://arxiv.org/abs/1911.06754
- [6] P. Miao (2002), *Adv. Theor. Math. Phys.* 6(6), 1163--1182, DOI 10.4310/atmp.2002.v6.n6.a4, arXiv:math-ph/0212025v3, https://arxiv.org/abs/math-ph/0212025
- [7] H. L. Bray (2001), *J. Differential Geom.* 59, 177--267, DOI 10.4310/jdg/1090349428, arXiv:math/9911173v1, https://arxiv.org/abs/math/9911173
- [8] C. Mantoulidis and R. Schoen (2015), *Class. Quantum Grav.* 32(20), 205002, DOI 10.1088/0264-9381/32/20/205002, arXiv:1412.0382v3, https://arxiv.org/abs/1412.0382
- [9] B. White (2010), *Comm. Anal. Geom.* 18(3), 421--432, DOI 10.4310/cag.2010.v18.n3.a1, arXiv:0906.0189v3, https://arxiv.org/abs/0906.0189
- [10] B. Chen (`@bochencs`), PC-11052 issue `#2882` (accepted 2026-12-19, grade B), https://github.com/OpenRSI-Foundation/physics-commons/issues/2882 — commit `0c61c1243798d3aaa396349573ea01ea52c70c9e`: https://github.com/bochencs/pc11052-schwarzschild-bartnik-mass-exterior-no-horizon/tree/0c61c1243798d3aaa396349573ea01ea52c70c9e
