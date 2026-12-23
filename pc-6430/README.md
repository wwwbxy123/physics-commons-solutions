# PC-6430: Existence and Axisymmetric Obstruction for Asymptotically Flat Extensions of Bartnik Boundary Data

- **Problem:** PC-6430 (`PC-006430`), *Existence of asymptotically flat extensions for Bartnik boundary data* — https://openrsi.foundation/openrsi-physics/#commons/p/PC-6430
- **Claim:** `partial result`
- **Status:** Final submission package (no official checking program; expert verification).

## Summary of results

For smooth Bartnik boundary data $(\gamma, H)$ on $\Sigma \cong S^2$ (with $H = \operatorname{tr}_\gamma A$ the sum of principal curvatures, $H_{\mathrm{in}}$ taken with respect to the unit normal pointing into the exterior $M$ toward the asymptotically flat end, and $H_{\mathrm{out}}$ pointing out of a compact fill-in $\Omega$), `proof.md` proves four theorems:

1. **Theorem 1 (Q1 in the fill-in subclass and exact fill-in equivalence).**
   - *(a)* If $(\Omega, g_\Omega)$ is a compact smooth 3-manifold with $\partial \Omega = \Sigma$, $R_{g_\Omega} \ge 0$, $g_\Omega|_{T\Sigma} = \gamma$, and $H_{\mathrm{out}} > -H$ pointwise (or $H_{\mathrm{out}} \ge -H$ with $R_{g_\Omega} > 0$ near $\Sigma$, or $H_{\mathrm{out}} = -H$ with $R_{g_\Omega}(p) > 0$ at some interior point $p$ of the component $\Omega_0$ containing $\Sigma$), then for every $m_0 > 0$, $M = \Omega_0 \setminus \{p\}$ admits a smooth complete metric $g$ with compactly supported $R_g \ge 0$, exact boundary data $(\gamma, H)$, and an exact isotropic spatial Schwarzschild end of ADM mass $m \in (0, m_0)$ (containing the separating minimal horizon $\{|y| = m/2\}$). When $\Omega_0 \cong \bar B^3$, $M \cong \mathbb{R}^3 \setminus B^3$. In particular, every $(\gamma, H)$ with $H > 0$ in the fill-in subclass satisfies $H_{\mathrm{out}} = H > -H$, resolving Q1 in the fill-in subclass affirmatively.
   - *(b)* For any $H \in C^\infty(\Sigma)$, $(\Sigma, \gamma, H)$ admits a smooth complete single-end NNSC AF exterior of some order $\tau > 0$ if and only if $(\Sigma, \gamma)$ admits a compact connected smooth PSC fill-in with $H_{\mathrm{out}} = -H$, preserving orientability and the equivalence $M \cong \mathbb{R}^3 \setminus B^3 \iff \Omega \cong \bar B^3$.

2. **Theorem 2 (Q1 for involution-symmetric metrics).** If $(\Sigma, \gamma)$ admits an orientation-reversing isometric involution $\tau$, then for every smooth $H > 0$ (not assumed $\tau$-invariant) and every $m_0 > 0$, $(\Sigma, \gamma, H)$ admits a smooth complete orientable NNSC AF exterior with compactly supported $R_g \ge 0$ and an exact spatial Schwarzschild end of ADM mass $m \in (0, m_0)$:
   - *(a)* if $\operatorname{Fix}(\tau) \neq \emptyset$ (reflection across a simple closed geodesic, including all smooth axisymmetric metrics via $\phi \mapsto -\phi$), then $M \cong \mathbb{R}^3 \setminus B^3$;
   - *(b)* if $\operatorname{Fix}(\tau) = \emptyset$ (free involution, e.g., antipodal symmetry), then $M \cong (\mathbb{RP}^3 \setminus B^3) \setminus \{p\} \cong \mathbb{RP}^3 \setminus (B^3 \sqcup \bar B^3)$.

3. **Theorem 3 (Axisymmetric obstruction for Q2 when $\lambda_1(-\Delta_\gamma + K_\gamma) < 0$).** For every smooth axisymmetric $(\Sigma, \gamma)$ with $\lambda_1(-\Delta_\gamma + K_\gamma) = -\mu < 0$, there exists $\varepsilon_0 = \varepsilon_0(\gamma) > 0$ such that for every smooth $H$ with $0 < H \le \varepsilon_0$, every axisymmetric NNSC AF exterior $(M, g)$ of $(\Sigma, \gamma, H)$ with standard half-strip orbit space $Q = M/S^1 \cong [0, L] \times [0, \infty)$ (Definition 1.2; arbitrary twist allowed, no AF-chart alignment, no curvature or $|A_\Sigma|$ bounds) contains a smooth embedded, stable, axisymmetric minimal two-sphere $S \subset \operatorname{int}(M)$ separating $\Sigma$ from infinity.

4. **Theorem 4 (Explicit fill-in-subclass quartic dumbbells).** For $\Omega_a = \{x^2 + y^2 \le (1 - z^2)(a + z^2)\} \subset \mathbb{R}^3$ and $\Sigma_a = \partial \Omega_a$, $\Omega_a \cong \bar B^3$ and the Euclidean outward mean curvature satisfies $H_0(z) \ge \sqrt{a} > 0$ for all $a \in (0, \frac{1}{100}]$ (with $H_0(0) = \sqrt{a}$). For all $a \in (0, \frac{1}{1000}]$, $\lambda_1(-\Delta_{\gamma_a} + K_{\gamma_a}) < 0$ is proved analytically (and 128-bit interval arithmetic certifies $\lambda_1 < -6$ at $a = \frac{1}{100}$ and $\lambda_1 < -350$ at $a = \frac{1}{10000}$). Hence for every $a \in (0, \frac{1}{1000}] \cup \{\frac{1}{100}\}$ and every smooth axisymmetric $H$ with $0 < H < \min\{\sqrt{a}, \varepsilon_0(\gamma_a)\}$, $(\Sigma_a, \gamma_a, H)$ bounds a smooth axisymmetric PSC 3-ball, admits an axisymmetric NNSC AF exterior on $\mathbb{R}^3 \setminus B^3$ with a separating minimal sphere, and admits no horizon-free axisymmetric AF exterior in the sense of Definition 1.2.

## What remains open

- **Q1 (general):** Non-symmetric metrics $\gamma$ with $\lambda_1(-\Delta_\gamma + K_\gamma) < 0$ and small $H > 0$, and whether $M \cong \mathbb{R}^3 \setminus B^3$ can be achieved in Theorem 2(b) (or in Theorem 1(a) when $\Omega_0 \not\cong \bar B^3$).
- **Q2 (general and fill-in subclass):** Unrestricted (non-axisymmetric) NNSC AF exteriors for $\lambda_1(-\Delta_\gamma + K_\gamma) < 0$ (including for the dumbbells of Theorem 4), axisymmetric exteriors with non-standard orbit-space topology, and intermediate $H > \varepsilon_0(\gamma)$.

## Method and external dependencies

- **Theorems 1 and 2, and Theorem 4 (geometry, spectrum, items (1)–(2)):** Self-contained, using an explicit conformal boundary-bending ansatz (Lemma 2.1), a local radial-barrier Schwarzschild puncture via Kelvin inversion (Lemma 2.2), stereographic compactification with an explicit barrier contraction, a thin convex stadium fold (reflection case) and twisted slab (free-involution case), the classical smooth Dirichlet problem for $-\Delta + V$ ($V \ge 0$), the maximum principle and Hopf lemma, and standard low-dimensional topology.
- **Theorem 3 (and hence Theorem 4(3)):** Uses the 2D orbit-space area metric $g_{\mathrm{area}} = \rho^2 g_2$ (whose Gauss curvature satisfies $K_{\mathrm{area}} \ge \frac{R_g}{2\rho^2} + |\nabla_{g_{\mathrm{area}}}\log\rho|_{g_{\mathrm{area}}}^2$ even with twist), an $S^1$-averaged convex outer barrier, a mollified external convexifying collar, a 2D capillary second-variation axis-distance bound (Lemma 4.5), a nearly flat convex quadrilateral lemma via Gauss–Bonnet and Jacobi fields (Lemma 5.1), and a localized outermost $S^1$-invariant $\mu$-bubble. The sole external theorem invoked is Chodosh–Li [14, Proposition 12 and Lemmas 13–14] (*Ann. of Math.*, 2024) for existence, smooth regularity, and first/second variation of $\mu$-bubbles in dimension $n = 3 \le 7$ (alongside standard BV compactness, submodularity of perimeter, and positivity of the first eigenfunction).
- **Preprint and source note:** References [3] (arXiv:2606.21816v3) and [12] (arXiv:2602.12383v1) are unrefereed preprints cited strictly for context and are not used in any proof. Only arXiv materials were inspected directly (TeX sources for [1]–[5] and [8]–[14]; abstract pages only for [6] and [7]); publisher PDFs were not opened.

## Files

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete statements, conventions, proofs of Theorems 1–4, scope table, and full bibliography ([1]–[14]).
- `verify.py` — standalone offline symbolic, exact-rational, and 128-bit `arb` interval verification script (6 suites, 2,868 checks; no floating-point literals, no `assert` statements, no network or file I/O).
- `check_output.txt` — exact stdout of `verify.py` (666 bytes, byte-identical across all four isolated replay modes below).
- `log.md` — UTC-timestamped research, prior-art, derivation, and verification log.
- `issue_draft.md` — formatted draft submission issue for `OpenRSI-Foundation/physics-commons` (with placeholders left for submission-time metadata).

## Reproduction

Tested with Python `3.13.18`, `sympy` `1.14.0`, and `python-flint` `0.9.0` (syntax compatible with Python `>= 3.10`). Run from a directory containing `verify.py`:

```bash
python -I -B verify.py
python -I -B -O verify.py
python -W error -I -B verify.py
python -W error -I -B -O verify.py
```

Each invocation prints `ALL CHECKS PASSED (2868 checks)` and matches `check_output.txt` byte-for-byte with empty stderr.

## Primary sources

Full bibliographic details and DOIs appear in `proof.md` (References [1]–[14]). Key references:

- [1] Anderson and Jauregui (2019), arXiv:1611.08755v2 — https://arxiv.org/abs/1611.08755
- [2] Anderson (2019), arXiv:1903.03822v1 — https://arxiv.org/abs/1903.03822
- [3] Chau and Han (2026, unrefereed preprint, context only), arXiv:2606.21816v3 — https://arxiv.org/abs/2606.21816
- [4] Miao and Xie (2019), arXiv:1907.02039v2 — https://arxiv.org/abs/1907.02039
- [5] Anderson (2016), arXiv:1507.05887v2 — https://arxiv.org/abs/1507.05887
- [6] Mantoulidis and Schoen (2015), arXiv:1412.0382v3 — https://arxiv.org/abs/1412.0382
- [7] An and Huang (2022), arXiv:2103.15887v4 — https://arxiv.org/abs/2103.15887
- [8] Jauregui (2013), arXiv:1106.4339v2 — https://arxiv.org/abs/1106.4339
- [9] Mantoulidis and Miao (2017), arXiv:1604.00927v3 — https://arxiv.org/abs/1604.00927
- [10] Shi, Wang, and Wei (2022), arXiv:2007.06756v3 — https://arxiv.org/abs/2007.06756
- [11] Bär and Hanke (2023), arXiv:2012.09127v5 — https://arxiv.org/abs/2012.09127
- [12] Jauregui (2026, unrefereed preprint, context only), arXiv:2602.12383v1 — https://arxiv.org/abs/2602.12383
- [13] Lee, Lesourd, and Unger (2024), arXiv:2211.06280v1 — https://arxiv.org/abs/2211.06280
- [14] Chodosh and Li (2024), arXiv:2008.11888v4 — https://arxiv.org/abs/2008.11888
