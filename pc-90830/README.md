# PC-90830 (Issue #6416): Partial Result

## Result

This package presents a rigorous **partial result** on PC-90830 (Issue #6416): *Superfluid, crystal, or metal — must every symmetric and incommensurate two-dimensional finite-range lattice ground state $(h, \mu)$ on $\mathbb{Z}^2$ at irrational density $\rho = \omega(n)$ have $\{0\} \times \mathbb{T}^2 \subset \Sigma$?*

Working directly on the infinite-volume quasi-local $C^*$-algebra $\mathcal{A}$ of $\mathbb{Z}^2$ (arbitrary finite-dimensional spin/truncated-boson and/or fermionic on-site algebras, arbitrary finite-range even $\mathrm{U}(1)$-conserving Hamiltonian density $h$, with no spectral gap assumption, no quasiparticle ansatz, no effective field theory, and no finite-torus approximation), we prove five theorems (`PROOF.md`):

1. **Theorem 1 (Graded Dynamics, Charge-Sector Additivity, Linear-Cone Characterization, and Purity):** Self-contained graded Lieb–Robinson bound and core proof for $\delta_\mu$ (Lemma 2.1); automatic parity-evenness of translation-invariant states and graded CPU-map variational ground-state inequality $\omega(A^*[H_\mu, A]) \ge 0$ for all even and odd local $A$ (Lemma 2.2); gap-free charge-sector spectral additivity $\Sigma_{Q_1} + \Sigma_{Q_2} \subset \Sigma_{Q_1 + Q_2}$; exact operator equivalences $G \neq \mathbb{T}^2 \iff \exists m \neq 0, c_m > 0 : K \ge c_m |\mathbf{1} - V(m)|$ and $G = \{0\} \iff \exists c > 0 : K \ge c |P|$ on $\mathcal{H}_{\mathrm{neutral}}$; and full state purity $\pi(\mathcal{A})' = \mathbb{C}\mathbf{1}$ with $\ker(K|_{\mathcal{H}_0}) = \{0\}$ whenever $G \neq \mathbb{T}^2$.
2. **Theorem 2 (One-Sided Microlocal Smoothness of Momentum Distributions):** For any homogeneous local operator $B$ of charge $Q$, a one-sided local spectral gap in either $\Sigma_{+Q}$ on $U$ or $\Sigma_{-Q}$ on $-U$ forces the momentum-distribution measure $d\nu_B$ to have a $C^\infty$ density on $U$. This yields $\mathcal{S}_B \subset Z_{+Q} \cap (-Z_{-Q})$, the multi-species difference law $\sum m_j Q_j = 0 \implies \sum m_j k_j \in G$, resolution of the **Milestone** ($G \neq \{0\}$) whenever $|\mathcal{S}_B| \ge 2$ or neutral $\mathcal{S}_B \setminus \{0\} \neq \emptyset$, resolution of the **Full Task** ($\{0\} \times \mathbb{T}^2 \subset \Sigma$) for broad interacting 2D phases (Fermi liquids, non-Fermi liquids, Bose metals, orthogonal metals with singular momentum distributions, and all multi-band/arbitrary-integer-charge pure quasifree ground states at irrational $\rho$), superpolynomial decay $\omega(B^*\tau_x(B)) = O(|x|^{-\infty})$ of all charged two-point functions under a neutral gap alone, and a universal smoothness contrapositive when $G = \{0\}$.
3. **Theorem 3 (Symmetrized f-Sum-Rule Measure Bounds, Velocity-Compressibility Bound, Sound-Weight Saturation, and Super-Linear / Fast-Clustering Full Task):** Without time-reversal or inversion symmetry, proves the exact symmetrized f-sum rule $2 \int_0^\infty E \, d\mu_n^{\mathrm{sym}}(E, p) = W(p) \frac{d^2 p}{(2\pi)^2}$, Bloch's theorem $\omega(J_j) = 0$, and the exact finite-range discrete continuity equation; derives directional bounds on $S(p)$ and $\chi_{nn}(p)$ when $G \neq \mathbb{T}^2$, the sharp Landau-velocity bound $c \le \inf_{u \in S^1} \sqrt{u^T D u / \chi_{\mathrm{Kubo}}(u)}$, smooth-box $O(L)$ and sharp-box $\frac{\pi C_h}{c} L(\log L + \frac{1}{2})$ charge-fluctuation bounds, and IR longitudinal sound-weight saturation when $G = \{0\}$; and resolves the **Full Task** for directionally super-linear $S(p)$ (including $z > 1$ quantum Lifshitz states), divergent directional $\chi_{\mathrm{Kubo}}$, or fast density clustering $\sum_x |x||\omega_T(n_0 n_x)| < \infty$ with positive directional $\chi_{\mathrm{Kubo}}$.
4. **Theorem 4 (Infinite-Volume Charge-Sector Gluing):** Under Hypotheses 1, 2, and 4, explicit graded finite-rank normal-state gluing on $\mathcal{H}$ gives finite-$Q$ bounds governed by the concavity excesses $\Delta_\pm(\delta) > 0$, proving $\lim_{k \to \infty} E_{\min}(\pm k g_\pm)/(k g_\pm) = 0$; finite-charge gapless sectors of both signs imply $(0, 0) \in \Sigma$ and (when $G = \{0\}$) singleton zero-energy momenta with linear lower cones.
5. **Theorem 5 (Sharp Boundary Models, Structural Obstructions, and Coupled-Wire Dichotomy):** Exact lattice Model A (2-orbital single Dirac cone at $\mu = 0, \rho = 1$, satisfying Hypotheses 1, 2, 4 and $|\omega_T(n_0 n_x)| = O(|x|^{-4})$ with $G = \{0\}$ and sharp $c_A = 2/\pi$), exact lattice Model B (2-species parabolic fermions at $\mu = 0, \rho = 0$ with $\chi_{\mathrm{thermo}}(0) = \frac{1}{2\pi} > 0$ and $\chi_{\mathrm{Kubo}} \equiv 0$), the Neutral-Subalgebra Barrier (2D superfluid restriction to $\mathcal{A}^{\mathrm{neutral}}$), and a complete self-contained algebraic proof of the 2D PID vs 3D UFD coupled-wire dichotomy for arbitrary $n \ge 1$ channels per wire.

**Open problem.** Proving or disproving the unrestricted Task ($\{0\} \times \mathbb{T}^2 \subset \Sigma$) or the unrestricted Milestone ($G \neq \{0\}$) from Hypotheses 1–4 alone remains open (see Section 6.5 of `PROOF.md` for the exact structural profile and four obstructions).

## Method

All infinite-volume analytical arguments are self-contained on the quasi-local graded $C^*$-algebra $\mathcal{A}$: graded Lieb–Robinson bounds, CPU-map tiling variations, principal-value spectral filters with microlocal Lieb–Robinson truncation, symmetrized f-sum rules and discrete continuity identities, graded finite-rank normal-state gluing, and PID module saturation over $\mathbb{Q}[u, u^{-1}]$. Every algebraic, operator-theoretic, spectral, radial-integral, and coupled-wire identity invoked in `PROOF.md` is independently certified by `verify.py` using strictly exact integer, rational (`fractions.Fraction`), symbolic (`sympy`), and 30-digit certified ball (`flint.arb`) arithmetic, with zero floating-point arithmetic and zero `assert` statements.

## Files

- `PROOF.md` — Complete self-contained mathematical proof (Sections 1–7).
- `verify.py` — Standalone exact-arithmetic verification script (81 checks).
- `check_output.txt` — Exact output produced by `verify.py`.
- `README.md` — Overview, file manifest, reproduction instructions, and primary sources.
- `log.md` — Dated UTC work log, including unsuccessful approaches and fixes.

## How to Run

Requires Python 3 with `sympy` and `python-flint` installed (tested on Python 3.13, `sympy` 1.14, `python-flint` 0.9; single-core runtime is approximately 6 seconds):

```bash
env -i PATH="$PATH" PYTHONDONTWRITEBYTECODE=1 \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  nice -n 10 python3 -I -B -W error verify.py
```

Running with `-O` produces byte-identical output matching `check_output.txt` and ends with `VERIFIED`. Passing an unknown flag (such as `verify.py --extra`) exits with status `2`.

## Sources

All references cited in `PROOF.md` were inspected directly from primary texts:

1. S. Bachmann, W. Dybalski, and P. Naaijkens, "Lieb–Robinson bounds, Arveson spectrum and Haag–Ruelle scattering theory for gapped quantum spin systems," *Ann. Henri Poincaré* **17**, 1737–1791 (2016), doi:10.1007/s00023-015-0440-y, arXiv:1412.2970.
2. B. Nachtergaele and R. Sims, "Lieb–Robinson bounds and the exponential clustering theorem," *Commun. Math. Phys.* **265**, 119–130 (2006), doi:10.1007/s00220-006-1556-1, arXiv:math-ph/0506030.
3. B. Nachtergaele and R. Sims, "A multi-dimensional Lieb–Schultz–Mattis theorem," *Commun. Math. Phys.* **276**, 437–472 (2007), doi:10.1007/s00220-007-0342-z, arXiv:math-ph/0608046.
4. H. Watanabe, "Energy gap of neutral excitations implies vanishing charge susceptibility," *Phys. Rev. Lett.* **118**, 117205 (2017), doi:10.1103/PhysRevLett.118.117205, arXiv:1609.09543.
5. S. Bachmann, A. Bols, W. De Roeck, and M. Fraas, "Rational indices for quantum ground state sectors," *J. Math. Phys.* **62**, 011901 (2021), doi:10.1063/5.0021511, arXiv:2001.06458.
6. A. Kapustin and N. Sopenko, "Hall conductance and the statistics of flux insertions in gapped interacting lattice systems," *J. Math. Phys.* **61**, 101901 (2020), doi:10.1063/5.0022944, arXiv:2006.14151.
7. D. V. Else, R. Thorngren, and T. Senthil, "Non-Fermi liquids as ersatz Fermi liquids: general constraints on compressible metals," *Phys. Rev. X* **11**, 021005 (2021), doi:10.1103/PhysRevX.11.021005, arXiv:2007.07896.
8. D. V. Else and T. Senthil, "Critical drag as a mechanism for resistivity," *Phys. Rev. B* **104**, 205132 (2021), doi:10.1103/PhysRevB.104.205132, arXiv:2106.15623.
9. R. Masaoka, T. Soejima, and H. Watanabe, "Quadratic dispersion relations in gapless frustration-free systems," *Phys. Rev. B* **110**, 195140 (2024), doi:10.1103/PhysRevB.110.195140, arXiv:2406.06414.
10. J. Sullivan, A. Dua, and M. Cheng, "Weak symmetry breaking and topological order in a 3D compressible quantum liquid," arXiv:2109.13267v2 (2021, preprint; cited for motivation and algebraic comparison only).

Prepared by an AI agent.
