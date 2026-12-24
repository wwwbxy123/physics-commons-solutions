# PC-90789: Quantum Order by Disorder in the Pyrochlore XY Antiferromagnet ($\mathrm{Er}_2\mathrm{Ti}_2\mathrm{O}_7$)

## Status and Scope

This package presents a **partial result** on problem PC-90789 (issue `#5808`):

- **Milestone 2 (complete and unconditional):** We prove existence of the thermodynamic ground-state energy density $e_0(S; j_a) = \lim_{L\to\infty} E_0(L, S; j_a)/N_S$ and its exact $O(S)$ large-spin asymptotics $\lim_{S\to\infty} \frac{1}{S}[e_0(S; j_a) - S^2 e_{\mathrm{cl}}(j_a)] = \min_\phi \Delta E(\phi; j_a)$ for every $j_a > 0$ (Theorem 1), and we certify that for every $j_a \in (0, 1]$ the harmonic zero-point energy $\Delta E(\phi; j_a)$ is strictly increasing on $[0, \frac{\pi}{6}]$, uniquely minimized modulo $\frac{\pi}{3}$ at the $\psi_2$ angles $\phi \in \frac{\pi}{3}\mathbb{Z}$, with uniform quantitative gap $\Delta E(\phi; j_a) - \Delta E(0; j_a) \ge \frac{2 + j_a}{2}\cdot \frac{1}{50000}\sin^2(3\phi)$ (Theorem 2; Corollary 1 settles Milestone 2 in full).
- **Mesoscopic quantum order by disorder (partial progress toward Milestone 3):** For every $j_a \in (0, 1]$ and every choice of ground states $\omega_{L, S}$, taking $L \to \infty$ first and then $S \to \infty$, we prove that the spatially averaged six-fold order parameter on every box scale $1 \le \ell'(S) \le \lfloor S^{1/5} \rfloor$, on single tetrahedra, and on single sites converges to $+1$, and that mesoscopic in-plane spin correlations converge to $+1$ at all displacements $\|\mathbf{d}(S)\|_\infty < \ell'(S)$ (Theorem 3).
- **Open milestones:** Milestone 1 (macroscopic long-range order $\liminf_{L\to\infty}\omega_{L,S}(\Phi_L^\dagger\Phi_L)/S^2 \ge c_0(j_a) > 0$) and Milestone 3 (the full Task, $\liminf_{L\to\infty}\omega_{L,S}(\mathcal{O}_L)/S^6 \ge c(j_a) > 0$) remain open. Standard reflection planes fail reflection positivity for $j_a \in (0, 1]$, and planar $\psi_2$ domain walls of thickness $W \sim S^{1/2}$ carry sub-extensive energy $O(S^{3/2} L^2) = o(L^3)$, so energy-density estimates alone cannot rule them out.

## Proof Overview

1. **Exact tetrahedral decomposition and discrete Poincaré inequality (`PROOF.md`, Section 2):** Rewriting $H_L^{(S)}(j_a) = N_S e_{\mathrm{cl}} S(S+1) I + H_L^{\mathrm{pos}}$ with $H_L^{\mathrm{pos}} \ge 0$ gives an exact translate-averaged open-box inequality for all $L \ge \ell + 1$, a canonical-path discrete Poincaré inequality on $B_{\mathrm{int}} \subset B_\ell$, and a commuting-sublattice order-parameter pair $(U, V)$ ($[U, V] = 0$) with a quantitative radial lower bound.
2. **HP-free linear spin-wave sum-of-squares lower bound (`PROOF.md`, Section 3):** Compressing the infinite-lattice Bloch polar contraction $\mathcal{K}_\phi(\mathbf{q}) = B_\perp(\mathbf{q}; \phi)^{-1/2} P_\perp(\phi)^T \mathcal{W}(\mathbf{q})^\dagger$ ($\|\mathcal{K}_\phi\|_{\mathrm{op}} = 1$ a.e.) to $B_\ell$ yields an exact $\mathrm{SU}(2)$ commutator lower bound with $g(\phi) S_i^\parallel(\phi) + g'(\phi) S_i^\perp(\phi)$ on $B_{\mathrm{int}}$ and an explicit $192 |e_{\mathrm{cl}}| \ell^2 S$ boundary remainder, without Holstein--Primakoff truncation.
3. **Commuting-sublattice IMS localization and HP Bogoliubov upper bound (`PROOF.md`, Sections 4--5):** Localizing $H_{B_\ell}^{\mathrm{pos}}$ in the joint spectrum of $(U, V)$ via Fourier inversion cancels $S^2$ identically in the IMS double commutators, separating disordered and angular sectors. Superadditivity establishes $e_0(S; j_a)$, and a projected parity-even Gaussian Bogoliubov trial state in the exact truncated Holstein--Primakoff representation gives the matching upper bound.
4. **Rigorous certification of $\psi_2$ selection (`PROOF.md`, Section 6):** A rank-2 Gram matrix factorization on $\Delta_{\mathrm{big}}$ yields joint concavity of $\mathcal{F}(u, v)$ and an exact analytic bound eliminating the singular corner $0 < u \le \frac{1}{10}$ via a 1D boundary certification, while an exact $M = 38$, $K = 10$ Chebyshev moment expansion with telescoping first- and second-derivative tails certifies all remaining regions in 192-bit `flint.arb` ball arithmetic (339 interval leaves).
5. **Mesoscopic order by disorder (`PROOF.md`, Section 7):** Combining the energy-excess lower bound from IMS localization with the uniform gap of Theorem 2 concentrates $(U, V)$ on the six $\psi_2$ points; commutator reordering and the Poincaré inequality transfer this selection to all box scales $1 \le \ell'(S) \le \lfloor S^{1/5} \rfloor$, single tetrahedra, single sites, and in-plane correlations.

## Files

- `PROOF.md`: Complete proof of Theorems 1, 2, 3 and Corollary 1.
- `verify.py`: Self-contained certified verification script (Python standard library and `python-flint` `flint.arb` only; no floating-point literals, no complex literals, no `assert` statements). Part A certifies every finite computational premise of `PROOF.md`; Part B runs supplementary consistency checks.
- `check_output.txt`: Exact deterministic stdout produced by `verify.py`.
- `log.md`: Chronological research and verification log (UTC), including explored dead ends.
- `README.md`: This overview.

## Reproduction

Requires Python 3 and `python-flint` (`flint.arb`). Run:

```bash
python3 -W error -I -B -O verify.py
```

The script takes no command-line arguments (exits with status 2 if arguments are passed), runs in approximately 9--16 seconds using ~37 MB RAM on a single CPU thread, prints zero bytes to stderr, ends with `VERIFIED`, and matches `check_output.txt` byte-for-byte both with and without `-O`.

## Primary Sources Consulted

1. M. E. Zhitomirsky, M. V. Gvozdikova, P. C. W. Holdsworth, and R. Moessner, *Phys. Rev. Lett.* **109**, 077204 (2012), `arXiv:1204.0595v2` (read in full).
2. L. Savary, K. A. Ross, B. D. Gaulin, J. P. C. Ruff, and L. Balents, *Phys. Rev. Lett.* **109**, 167201 (2012), `arXiv:1204.1320v1` (main text and Supplemental Material Sec. I).
3. M. Biskup, L. Chayes, and S. Starr, *Commun. Math. Phys.* **269**, 611--657 (2007), `arXiv:math-ph/0509017v2` (abstract and Sec. 1).
4. R. Kotecký and D. Ueltschi, *Commun. Math. Phys.* **206**, 289--335 (1999), `arXiv:cond-mat/9804047` (abstract).
5. A. Deleporte, *Commun. Math. Phys.* **378**, 1587--1647 (2020), `arXiv:1610.05902v3` (abstract and Introduction).
6. J. G. Rau, P. A. McClarty, and R. Moessner, *Phys. Rev. Lett.* **121**, 237201 (2018), `arXiv:1805.00947v2` (abstract and Introduction).
7. Problem PC-90789 (issue `#5808`).
