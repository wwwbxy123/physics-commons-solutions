# PC-90661: Proof of the Lieb–Wu Formula for the Charge Gap of the 1D Hubbard Chain

## Summary

This package contains a complete, purely analytic proof of the Lieb–Wu formula for the thermodynamic ground-state energy and charge gap of the one-dimensional repulsive Hubbard chain ($U > 0$, unit hopping, periodic boundary conditions, even $N_a$), solving Physics Commons problem **PC-90661** (https://openrsi.foundation/openrsi-physics/#commons/p/PC-90661, proposal issue #5225).

### Milestones achieved in this release

- **Milestone 1 (Below half filling) — proved (Theorem A):** For every $U > 0$ and every $n \in (0, 1)$ (as well as $n = 1$), the thermodynamic ground-state energy per site $e(n) = \lim E_0(N_a, N)/N_a$ exists, is convex and $(2+U)$-Lipschitz on $[0, 2]$, and equals $-2 \int_{-Q}^Q \rho_{Q,\infty}(k)\cos k\,dk$, where $(\rho_{Q,\infty}, \sigma_{Q,\infty})$ is the unique solution of the Lieb–Wu integral equations (Lieb–Wu 2003, Eqs. (22), (23), (25)) with $B = \infty$ and the unique interval $[-Q, Q]$ determined by $\int_{-Q}^Q \rho_{Q,\infty}(k)\,dk = n$. Moreover, the empirical root measures of any sequence of symmetric, strictly ordered finite-ring Lieb–Wu solutions converge narrowly to these densities, proving that the limiting supports are uniquely $[-Q, Q]$ and $\mathbb{R}$.
- **Milestone 2 (The charge gap, success criterion) — proved (Theorem B):** For every $U > 0$, $\mu_+(U) + \mu_-(U) = U$,
  $$\mu_-(U) = 2 - 4 \int_0^\infty \frac{J_1(\omega)}{\omega(1 + e^{\omega U/2})}\,d\omega,$$
  $$\Delta_c(U) = \mu_+(U) - \mu_-(U) = U - 4 + 8 \int_0^\infty \frac{J_1(\omega)}{\omega(1 + e^{\omega U/2})}\,d\omega = \frac{16}{U}\int_1^\infty \frac{\sqrt{y^2 - 1}}{\sinh(2\pi y / U)}\,dy > 0,$$
  with the explicit two-sided weak-coupling bound
  $$\frac{8}{\pi}\sqrt{U}\,e^{-2\pi/U} < \Delta_c(U) \le \frac{8}{\pi}\sqrt{U}\,e^{-2\pi/U}\,\frac{1 + \frac{3U}{16\pi}}{1 - e^{-4\pi/U}},$$
  hence $\Delta_c(U) = \frac{8}{\pi}\sqrt{U}\,e^{-2\pi/U}(1 + o(1))$ as $U \to 0^+$.
- **Milestone 5 (Magnetization) — support uniqueness and fixed-magnetization energy proved (Theorem A):** For all $U > 0$, the map $(Q, B) \mapsto (n(Q, B), m(Q, B))$ is a homeomorphism from $(0, \pi] \times [0, \infty]$ onto $\{(n, m) : 0 < n \le 1,\; 0 \le m \le n/2\}$, the limiting supports of symmetric strictly ordered Lieb–Wu solutions for $0 < m < n/2$ are uniquely the single symmetric intervals $[-Q, Q]$ and $[-B, B]$, and the thermodynamic ground-state energy per site at fixed spin densities is $\mathcal{E}(m, n - m) = -2\int_{-Q}^Q \rho_{Q,B}(k)\cos k\,dk$ (extending to all of $[0, 1]^2$ by spin-flip and particle–hole symmetry, and giving the Zeeman-field energy density by Legendre transform). Note: $C^2$ regularity in the magnetization and the closed-form zero-field (Wiener–Hopf) spin susceptibility formula are not derived in this release.
- **Milestones 3 and 4:** Not addressed in this release.

## Method

1. **Thermodynamic limit & symmetries (Section 1):** Open-chain subadditivity, Fekete's lemma, a sharp one-particle Lipschitz bound ($-2 \le \Delta E_0 \le 2 + U$), $SU(2)$ lowering ($E_0(L, N) = E_0(L; \lfloor N/2 \rfloor, \lceil N/2 \rceil)$), and bipartite particle–hole symmetry.
2. **Integral identities (Section 2):** Direct contour-integral proofs of the half-filled density representation $\rho_0(k) > 0$ (correcting a factor-of-2 typo in Lieb–Wu 2003, Eq. (60)) and of the $J_1 \leftrightarrow \sinh$ charge-gap identity (avoiding the divergent $(y^2 - 1)^{-3/2}$ integral in Lieb–Wu 2003, Eq. (69)), plus the two-sided weak-coupling bound.
3. **Integral equations & support uniqueness (Section 3):** $L^1$-contraction analysis (norm $\le 1/2$) on arbitrary measurable support sets, order-preserving comparison with the half-filled solution $f_0 < 2t$, global injectivity of $(Q, B) \mapsto (n, m)$ via strict monotonicity of $n - 2m = \int_{|\Lambda| > B} \sigma$, and rigorous $O(\delta^2)$ expansion of $n(\pi - \delta, \infty)$ and $e_{\mathrm{LW}}(\pi - \delta, \infty)$ as $\delta \downarrow 0$.
4. **Root-measure limit & finite-ring ground state (Sections 4–6):** Narrow compactness and the identity $F = z$ on the support of the limiting empirical measure force $z_c' > 0$ on $[-\pi, \pi]$ and $z_s' > 0$ on $\mathbb{R}$, hence single symmetric interval supports $[-Q, Q]$ and $[-B, B]$ (closing Goldbaum 2005, Sec. 6, and bypassing the measure-zero boundary claim in Sec. 5). To avoid relying on gaps in Goldbaum's finite-ring argument (the $U = \infty$ spin degeneracy, Sec. 3 boundary invariance, and Sec. 4 Gröbner-basis step), we prove for fixed $0 < n < 1$, $0 < m < n/2$, and all sufficiently large even $N_a$ ($M, M'$ odd, $N < N_a$) that the finite-ring Lieb–Wu Jacobian is invertible uniformly in $w = 4/U \in [0, w_0]$, yielding a single real-analytic branch $w \mapsto (k(w), \lambda(w))$. We anchor it at $w \to 0^+$ via an elementary $O(1/U)$ Schur-complement reduction to the XXX spin-$1/2$ chain, a self-contained XXZ continuation from $\Delta = 0$ to $\Delta = 1$, and the Gaudin–Korepin norm formula for the finite XXX chain (the sole nontrivial external theorem used), then propagate to $w_0$ by Perron–Frobenius simplicity. Continuity as $m \uparrow n/2$ and $n \uparrow 1$ extends the formula to $m = n/2$ ($B = \infty$) and $n = 1$ (Section 7).

## Files

- `proof.md` — Complete mathematical proof.
- `verify.py` — Standalone offline consistency verifier (exact arithmetic and `python-flint` `arb`/`acb` ball arithmetic with explicit analytic tail bounds; no proof-critical numerical steps).
- `check_output.txt` — Exact captured output of `verify.py` run in a clean directory (verified byte-identical under `-I -B` and `-I -B -O`).
- `log.md` — Timestamped work log (UTC).
- `issue_draft.md` — Draft Physics Commons solution issue (with placeholders and unchecked consent boxes).

## Reproduction

Requires Python 3 (tested with Python 3.13) and `python-flint` (tested with 0.9.0); no network access and no other third-party packages are needed. From a directory containing `verify.py`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python -I -B verify.py
```

Compare the output against `check_output.txt`.

## Sources

1. E. H. Lieb and F. Y. Wu, "The one-dimensional Hubbard model: A reminiscence," *Physica A* 321 (2003), 1–27, doi:10.1016/S0378-4371(02)01785-5, https://arxiv.org/abs/cond-mat/0207529 (v2).
2. P. S. Goldbaum, "Existence of Solutions to the Bethe Ansatz Equations for the 1D Hubbard Model: Finite Lattice and Thermodynamic Limit," *Commun. Math. Phys.* 258 (2005), 317–337, doi:10.1007/s00220-005-1357-y, https://arxiv.org/abs/cond-mat/0403736 (v2).
3. N. Kitanine, J. M. Maillet, and V. Terras, "Form factors of the XXZ Heisenberg spin-1/2 finite chain," *Nucl. Phys. B* 554 (1999), 647–678, doi:10.1016/S0550-3213(99)00295-3, https://arxiv.org/abs/math-ph/9807020 (v1; published title: "Form factors of the XXZ Heisenberg finite chain").
4. N. A. Slavnov, "Algebraic Bethe ansatz," https://arxiv.org/abs/1804.07350 (v2, 2019).
5. V. E. Korepin, "Calculation of norms of Bethe wave functions," *Commun. Math. Phys.* 86 (1982), 391–418, doi:10.1007/BF01212176 (not opened directly; metadata verified via Crossref, result verified via [3], [4], and [6]).
6. V. E. Korepin, "Norm of Bethe Wave Function as a Determinant," https://arxiv.org/abs/0911.1881 (v1, 2009).
