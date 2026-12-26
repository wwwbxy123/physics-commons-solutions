# PC-13161: 3D Ising block C3 (Non-translation-invariant states)

**Partial result for expert review.** Zero-field, unit-coupling nearest-neighbor ferromagnetic Ising model on the simple cubic lattice $\mathbb{Z}^3$ (Hamiltonian $H_\Lambda^\eta = -\sum_{\{x,y\} \subset \Lambda,\, x \sim y} \sigma_x \sigma_y - \sum_{x \in \Lambda,\, y \in \Lambda^c,\, x \sim y} \sigma_x \eta_y$, $q = e^{-2\beta} = 2^{-b}$). No effective height model or anisotropic limit is substituted for the 3D Ising model, and no unrefereed preprint is used as a proof premise.

## Summary of results

1. **Theorem 1 (Rank-2 phase dichotomy and single-interface reduction, $\beta \ge 5 \log 2$).** For every rank-2 sublattice $\Gamma \subset \mathbb{Z}^3$ (with arbitrary primitive normal $n \in \mathbb{Z}^3 \setminus \{0\}$, axial or rational non-axial) and every $\Gamma$-ergodic Gibbs state $\mu \in \mathrm{ex}(\mathcal{G}_\beta^\Gamma)$:
   - The probability that a site at signed height $k$ touches a $*$-connected contour of size at least $r_k = 6 + \lceil \log_2(2 + |k|) \rceil$ is summable over $k \in \mathbb{Z}$, and there exist deterministic signs $S_-, S_+ \in \{+1, -1\}$ such that $\tau_{-x} \mu \to \mu_\beta^{S_\pm}$ locally uniformly in total variation as $x \cdot n \to \pm\infty$.
   - If $S_- = S_+$, then $\mu = \mu_\beta^{S_+}$ (ruling out all rank-2-invariant/periodic matching-phase states other than $\mu_\beta^\pm$ and their convex combinations, including slabs and even-multiplicity stacks, even if joined by bridges, for every rational orientation $n$).
   - If $S_- = -S_+$, then $\mu$-almost surely there is precisely one infinite $*$-connected contour $I(\sigma)$ separating the $S_-$ side from the $S_+$ side (ruling out all non-separating infinite contours and all configurations with multiple distinct, $*$-disconnected infinite contours for every rational orientation $n$; a single multi-sheeted, handle-connected infinite $*$-connected contour is not excluded by Theorem 1(3) alone, though Theorem 2 excludes it for axial $n$ and $\beta \ge 24 \log 2$).

2. **Theorem 2 (Classification of all axial rank-2-invariant Gibbs states, $\beta \ge 24 \log 2$).** For every coordinate axis $i \in \{1, 2, 3\}$ and every finite-index rank-2 sublattice $\Gamma \subset e_i^\perp \cap \mathbb{Z}^3$ (all horizontally invariant and horizontally periodic Gibbs states),
   $$\mathrm{ex}(\mathcal{G}_\beta^\Gamma) = \mathrm{ex}(\mathcal{G}_\beta) \cap \mathcal{G}_\beta^\Gamma = \{\mu_\beta^+, \mu_\beta^-\} \cup \{D_{i, k}^+, D_{i, k}^- : k \in \mathbb{Z}\},$$
   and every $\mu \in \mathcal{G}_\beta^\Gamma$ is a unique countable convex combination of these states. (In particular, this forbids any $\Gamma$-invariant Gibbs state—including any weak limit of spatial $\Gamma$-averages—outside the closed convex hull of this set or placing positive Choquet weight on $\mathrm{ex}(\mathcal{G}_\beta) \setminus \big(\{\mu_\beta^+, \mu_\beta^-\} \cup \{D_{i, k}^+, D_{i, k}^- : k \in \mathbb{Z}\}\big)$, and removes the flat-split proximity assumption $\liminf A_N^\xi \le \frac{1}{48}$ of accepted submission #4600 for all axial rank-2-invariant states.)

3. **Corollary 2.1 (Full-rank 3D-periodic states, $\beta \ge 24 \log 2$).** Specializes Theorem 2 to recover the classical classification of full-rank periodic Gibbs states ($\alpha \mu_\beta^+ + (1 - \alpha) \mu_\beta^-$) for $\beta \ge 24 \log 2$.

4. **Theorem 3 (Sharper quantitative Dobrushin rigidity, $\beta \ge 24 \log 2$).** Refines accepted submission #4600 for arbitrary (not necessarily invariant) pure states $\nu \in \mathrm{ex}(\mathcal{G}_\beta)$: lowers the explicit threshold from $\beta \ge 80 \log 2$ to $\beta \ge 24 \log 2$, widens the normalized surface-deficit gap from $\frac{1}{48}$ to $\frac{1}{33}$ (and the shell gap from $\frac{1}{6}$ to $\frac{6}{25}$), establishes convergence of both split-symmetric and origin-centered cubes for every shifted split $k \in \mathbb{Z}$, retains moving-plane uniformity over $\mathcal{E}$ and linear-in-$n$ lateral-perturbation stability, and spells out #4600 §5's reflected-spin cube identification directly via Lebowitz (1974), van Beijeren (1975, §4), GKS, and FKG (keeping `arXiv:2611.27805v1` strictly non-premise, attribution only).

## Scope and limitations

This does not resolve the full classification of $\mathrm{ex}(\mathcal{G}_\beta)$. It leaves open: (i) non-invariant pure states outside the $\frac{1}{33}$ surface-deficit neighborhood of all flat and constant templates (including states invariant only under a rank-1 subgroup); (ii) non-axial rank-2-ergodic states in the single-interface sector $S_- = -S_+$ (both degenerate slopes and strictly positive slopes); and (iii) inverse temperatures $\beta < 24 \log 2$ (for Theorems 2–3) and $\beta < 5 \log 2$ (for Theorem 1).

## Method

- **Theorem 1:** Peierls exponential-moment + Gibbs variational (Donsker–Varadhan) inequality on connected, hole-free tilted slabs $S_{N, M}$ (giving $r_k$-contour summability), $\mathbb{Z}_2$-2-cycle coboundaries and contour-nesting trichotomy, local stopping-set cutset inequality, and a unified $\Gamma$-covariant contour-flip deletion of non-separating and excess separating infinite contours (zero external contour-bijection inputs).
- **Theorem 3:** Refines #4600 using the exact plaquette $*$-degree $\Delta = 32$ with Euler-tour counting ($2^{7(s - 1)}$), sharper wall excess relations ($|W| \le \lfloor \frac{3}{2} m(W) \rfloor$, $|\rho_V(W)| \le 2 m(W)$), and a preorder wall-tree preimage encoding, cutting the wall-deletion exponent from $b - 88$ to $b - 19$ and the path-bound exponent from $b - 132$ to $b - 36$. Only the deterministic finite-interface standard-wall bijection and excess-area definition of Gheissari and Lubetzky (`arXiv:2010.10486v2`, *J. Stat. Phys.* 2023, §§2.2 and 2.5) are cited externally; cylinder-to-cube identification is proved directly via reflected spins (Lebowitz 1974; van Beijeren 1975, §4; GKS; FKG), extended to origin-centered cubes at shifted splits $k \ne 0$ by an FKG sandwich.
- **Theorem 2:** Defines an intrinsic finite-box bad-column cluster observable $X_q^{(R)}$ on $\Lambda_{N, H}$ (no external template imposed), transfers exponential bad-cluster decay from $D_{3, 0}^+$ to $\mu$ via Donsker–Varadhan + Jensen in a four-marginal monotone coupling, extracts a unique deterministic exterior ceiling height $k_0 \in \mathbb{Z}$ via planar exterior-boundary $*$-connectivity, obtains sub-exponential height decay via $\max_i m(W_i) \ge 4 \sqrt{m_0}$ and the local stopping-set lemma, certifies $A_N^{(k_0)}(\mu) < \frac{1}{1000} < \frac{1}{33}$, and concludes $\mu = D_{3, k_0}^+$ via Fatou's lemma in the extremal decomposition and $\Gamma_{e_3}$-ergodicity.

## Primary sources used (directly opened)

- R. Gheissari and E. Lubetzky, *Approximate domain Markov property for rigid Ising interfaces*, `arXiv:2010.10486v2` (published *J. Stat. Phys.* **190**(5), 99, 2023), §§2.2 and 2.5.
- H. van Beijeren, *Interface sharpness in the Ising system*, *Commun. Math. Phys.* **40**(1), 1–6 (1975), §4, Eqs. (6b), (7a)–(7e).
- J. Bricmont, J. L. Lebowitz, and C. E. Pfister, *On the equivalence of boundary conditions*, *J. Stat. Phys.* **21**(5), 573–582 (1979), Theorem p. 576, Eq. (12).
- J. Bricmont, J. L. Lebowitz, and C. E. Pfister, *Non-translation invariant Gibbs states with coexisting phases: II. Cluster properties and surface tension*, *Commun. Math. Phys.* **66**(1), 21–36 (1979).
- J. Bricmont, J. L. Lebowitz, and C. E. Pfister, *Non-translation invariant Gibbs states with coexisting phases III: Analyticity properties*, *Commun. Math. Phys.* **69**(3), 267–291 (1979), Theorem 1, p. 270.
- J. Bricmont, J. L. Lebowitz, and C. E. Pfister, *Periodic Gibbs states of ferromagnetic spin systems*, *J. Stat. Phys.* **24**(1), 269–277 (1981), Theorem (a) p. 272, Corollary pp. 272–273, Lemma 2 p. 273.
- P. Holický, R. Kotecký, and M. Zahradník, *Phase diagram of horizontally invariant Gibbs states for lattice models*, *Ann. Henri Poincaré* **3**(2), 203–267 (2002), Proposition 1.1.3 pp. 215–216, Corollary 1.1.4, Theorem 1, and Remark 1 p. 217, Basic Lemma p. 219.
- L. Coquille, *Examples of DLR states which are not weak limits of finite volume Gibbs measures with deterministic boundary conditions*, `arXiv:1411.3265v3` (*J. Stat. Phys.* **159**(4), 958–971, 2015), §1.1.2.
- C. Külske, *The Ising model: Highlights and perspectives*, `arXiv:2501.05394v1` (*Math. Phys. Anal. Geom.* **28**(3), 20, 2025), §5.
- Accepted Physics Commons submission #4600 (Huai-Ming Yu, 2026-12-22, Grade B), `https://github.com/hmyuuu/OP/tree/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-13161`.
- Background only (unrefereed preprints, **not** used as proof premises): B. Laslier and E. Lubetzky, `arXiv:2611.16943v2` (20 Dec 2026); J. Jiang and S. Lang, `arXiv:2611.27805v1` (20 Nov 2026).

See `proof.md` Section 1.3 and References (and `issue_draft.md`) for the complete bibliography, including classic papers and monographs cited via bibliography whose full text was not directly opened.

## Files

- `proof.md`: Complete proof, prior-art comparison table, and verbatim bibliography.
- `verify.py`: Standalone Python 3 exact-arithmetic verifier (stdlib only: `fractions` and `sys`; no floats, no `assert`).
- `check_output.txt`: Exact stdout produced by running `verify.py`.
- `log.md`: Sanitized UTC work log.
- `issue_draft.md`: Submission draft for Physics Commons with placeholders left unfilled.

## Exact reproduction command

From a clean directory containing `verify.py` (Python 3, offline, single-threaded; runs in under 1 second):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -I verify.py
```

The same output is produced with `-O` and `-OO` in place of (or in addition to) `-I`.
