# PC-10560: Thermal Long-Range Entanglement in the Two-Body 3D Kitaev Model

## Result Summary

**Answer: Yes (full solution).** For the nearest-neighbor two-body spin-$\frac{1}{2}$ Kitaev model on the three-dimensional hyperhoneycomb lattice of Mandal and Surendran ($H = -\sum_{\langle i, j\rangle_\gamma} J_\gamma \sigma_i^\gamma \sigma_j^\gamma$, setting $k_B = 1$), fix $J_z = 1$ and any $0 < J_x = J_y = \varepsilon \le \frac{1}{100}$ (for example, $(J_x, J_y, J_z) = (\frac{1}{100}, \frac{1}{100}, 1)$; by rescaling, any $J_z > 0$ and $J_x = J_y = \varepsilon J_z$).

- **Periodic boundary conditions (Theorem 1 and Corollary 1):** On the $L \times L \times L$ torus ($N = 4L^3$ spins), for every temperature
  $$0 < T < T_0(\varepsilon) := \frac{7 \varepsilon^6}{256 \ln 3}$$
  (at $\varepsilon = \frac{1}{100}$, $T_0(\frac{1}{100}) \in (2.48 \times 10^{-14},\, 2.49 \times 10^{-14})$), the full spin Gibbs state $\rho_{\beta, L} = e^{-\beta H_L}/\operatorname{Tr}(e^{-\beta H_L})$ ($\beta = 1/T$) satisfies
  $$F(\rho_{\beta, L}, \sigma) = O(L^{-\infty}), \qquad \frac{1}{2}\|\rho_{\beta, L} - \sigma\|_1 = 1 - O(L^{-\infty}) \qquad (L \to \infty)$$
  uniformly over $T \in (0, T_1]$ (for every $0 < T_1 < T_0(\varepsilon)$) and over every classical mixture $\sigma$ of pure states prepared from product spin states by geometrically local unitary circuits of depth polynomial in $\ln L$ (equivalently $\ln N$), and more generally with gate range polynomial in $\ln L$ and arbitrary finite-dimensional local bosonic/qudit ancillas initialized in a product state and traced out.
- **Open boundary conditions (Theorem 2):** On the unit-cell box $\{0, \dots, L-1\}^3$ (in the unimodular $\mathbf{x}$-basis, $N = 4L^3$ spins), the same $O(L^{-\infty})$ obstruction holds for every
  $$0 < T < T_0^{\mathrm{open}}(\varepsilon) := \frac{7 \varepsilon^6}{1024 \ln 2}$$
  (at $\varepsilon = \frac{1}{100}$, $T_0^{\mathrm{open}}(\frac{1}{100}) \in (9.86 \times 10^{-15},\, 9.87 \times 10^{-15})$), confirming that the obstruction does not depend on periodic boundary conditions or torus homology.

Explicit finite-$L$ bounds are stated in Theorems 1 and 2 of `proof.md`. (There are no separate sub-milestones or official checking program for PC-10560; verification is by expert review.)

## Method

1. **Lattice collapse and $\mathbb{F}_2$ filling:** An $\mathrm{SL}_3(\mathbb{Z})$ change of primitive basis maps the $z$-contracted hyperhoneycomb lattice to the standard diamond lattice and collapses its four $10$-spin plaquettes per unit cell (and two $4$-plaquette tetrahedron constraints) to the standard cubic lattice with each cube split by an equatorial hexagon, yielding elementary primal and dual box/torus filling lemmas.
2. **Exact Majorana representation and uniform line tension:** In Kitaev's exact Majorana representation (keeping the full physical-subspace projector $P = \prod_j (I + D_j)/2$ and bounding the global fermion-parity ratio by $2 e^{2\beta(1+2\varepsilon)}$ uniformly in $\beta > 0$, $L$, and gauge sector $u$), all four $10$-spin plaquette operators satisfy $W_p = +\prod_{e \in E(p)} \hat{u}_e$ on the physical subspace. Expanding $g_\beta(1 + z) = \sqrt{1 + z} + \frac{1}{\beta}\ln(1 + e^{-2\beta\sqrt{1+z}})$ on $Q(u) = K(u)K(u)^T = I + X(u)$ and summing walk parsings via the Chu–Vandermonde identity recovers the exact leading sixth-order term $-\frac{7}{256}\varepsilon^6 \sum_p W_p$ and proves a uniform line tension $\kappa(\varepsilon) = \frac{7}{256}\varepsilon^6$ for all $0 < \varepsilon \le \frac{1}{100}$ and $\beta \ge 40$ ($L \ge 10$ for PBC, $L \ge 4$ for OBC).
3. **Peierls bound and eight-layer loop cleaning:** Closed flux loops in the $4$-regular dual diamond graph are controlled by a Peierls argument (handling homologically nontrivial torus components in groups of $2$ to $4$, and boundary-attached components in the open-boundary case). An eight-layer channel of disjoint block operations (with explicit unitary Stinespring dilation of light-cone radius at most $32\ell_0$, valid for all $L \ge 4\ell_0$ without divisibility assumptions) deletes every flux-loop component of size less than $\ell_0$.
4. **Two-loop fermionic-exchange obstruction:** A self-contained pure-state Levin–Wen argument using two square-loop stabilizers per patch of side $s = 6R + 1$ proves overlap at most $1 - \frac{1}{3600}$ against any unitary of light-cone radius $R$ acting on a unit-cell product state; exact factorization across $\lfloor L / (8R + 2) \rfloor^3$ disjoint patches and a self-contained two-outcome POVM bound give both the trace-distance and fidelity bounds.

## Files

- `proof.md` — Complete, self-contained proof (all steps and numerical inequalities checkable by hand).
- `verify.py` — Standalone offline verifier using only Python 3.10+ standard-library exact `int` and `fractions.Fraction` arithmetic (no floats, no external packages, no randomness, no network, no `assert` statements).
- `check_output.txt` — Exact captured stdout of `verify.py`.
- `log.md` — Timestamped work log (UTC).
- `issue_draft.md` — Draft Physics Commons solution issue (with placeholder metadata and unchecked consent boxes).

## Reproduction

From this directory, run (requires Python 3.10+ for `int.bit_count()`; takes a few seconds, single-core, offline):

```bash
python3 -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (and likewise under `python3 -I -B -O verify.py`).

## Sources

1. S.-T. Zhou, M. Cheng, T. Rakovszky, C. von Keyserlingk, and T. D. Ellison, *Phys. Rev. Lett.* **135**, 040402 (2025), DOI: `10.1103/n9sq-8cxw`, https://arxiv.org/abs/2503.02928 (v3).
2. S. Mandal and N. Surendran, *Phys. Rev. B* **79**, 024426 (2009), DOI: `10.1103/PhysRevB.79.024426`, https://arxiv.org/abs/0801.0229 (v2).
3. Z. Li, D. Lee, and B. Yoshida, *Phys. Rev. X* **15**, 021090 (2025), DOI: `10.1103/pw12-kdjx`, https://arxiv.org/abs/2405.07970 (v3).
4. A. Kitaev, *Ann. Phys.* **321**, 2–111 (2006), DOI: `10.1016/j.aop.2005.10.005`, https://arxiv.org/abs/cond-mat/0506438 (v3).
5. M. Levin and X.-G. Wen, *Phys. Rev. B* **67**, 245316 (2003), DOI: `10.1103/PhysRevB.67.245316`, https://arxiv.org/abs/cond-mat/0302460 (v2).
6. J. Nasu, T. Kaji, K. Matsuura, M. Udagawa, and Y. Motome, *Phys. Rev. B* **89**, 115125 (2014), DOI: `10.1103/PhysRevB.89.115125`, https://arxiv.org/abs/1309.3068 (v2).
