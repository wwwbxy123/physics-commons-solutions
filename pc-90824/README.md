# PC-90824: Corrector Poisson Equation and High-Damping $O(h^2)$ Bias Limit for PAL-BAOAB

This directory contains a complete, self-contained solution to PC-90824 (`OpenRSI-Foundation/physics-commons#6280`), together with exact/symbolic/interval-certified verification and deterministic numerical illustrations.

## Summary of Results

1. **Part 1 — Exact corrector equation and $h \to 0$ expansion (Theorem 1).** Under (A1)–(A2) on $\mathbb{R}^{2d}$, for every fixed $\beta, \gamma_0 > 0$ and $\alpha \ge 0$, PAL-BAOAB has a unique invariant probability measure $\pi_h$ for small $h > 0$ with uniformly bounded polynomial moments, and $\mathbb{E}_{\mu_h}[\varphi] - \mathbb{E}_\mu[\varphi] = h^2 c_2(\varphi; \gamma_0, \alpha) + O(h^4)$ for all $\varphi \in \mathcal{S}_{\mathrm{poly}}(\mathbb{R}^d)$ (including $C_b^\infty(\mathbb{R}^d)$ and $\varphi(x, y) = x^2$). The corrector source $g_\Gamma$ in $\mathcal{L}_\Gamma^* f_{2,\alpha} = g_\Gamma$ contains **no derivatives of $P(q)$**: the $\nabla_q \Gamma$ terms from $\frac{1}{12}[A^*, [O_\Gamma, B^*]]\mathbf{1}$ and $-\frac{1}{24}[A^*, [A^*, O_\Gamma]]\mathbf{1}$ are $\mp \frac{\beta}{12} p^T ((p \cdot \nabla_q)\Gamma)\nabla U$ and cancel identically. Subtracting $v_2 = \frac{1}{8}(\Delta U - \beta p^T \nabla^2 U p)$ ($\Pi_0 v_2 = 0$) leaves $L_\alpha \hat f_\alpha = F \in \mathcal{W}_3$ with $F = \frac{\beta}{24}\sum_{i,j,k} (\partial_{ijk} U)\,{:}p_i p_j p_k{:}$ independent of $\gamma_0, \alpha, P, \nabla P$. This reduces at $\alpha = 0$ to arXiv:1308.5814v3, Theorem 2.8, eq. (2.27), and for quadratic $U$ gives exact finite-$h$ configurational invariance for any position-dependent $P(q)$ ($h^2 \|H\|_{\mathrm{op}} < 4$).
2. **Universal bounds, vanishing, and $P = I_d$ (Theorem 2).** Unconditionally, $\|\Pi_0 \hat f_\alpha\|_{L^2(\mu)} = O(1 + \alpha^{1/2})$, and $\|L_\alpha^{-1}(I - \Pi_P) F\|_{L^2(\pi)} = O(\alpha^{-1/2})$ (so $c_2 = O(\alpha^{-1/2}) \to 0$ whenever $\nabla^3 U|_{\operatorname{Ran} Q} \equiv 0$). For $P \equiv I_d$, $\|\hat f_\alpha\|_{L^2(\pi)} = O(\alpha^{-1})$ and $\|\Pi_0 \hat f_\alpha\|_{L^2(\mu)} = O(\alpha^{-2})$, extending arXiv:1308.5814v3, Proposition 2.11 to $\mathbb{R}^{2d}$.
3. **Part 2 (negative in full generality) — Divergence and oscillation (Theorem 3).** For every $d \ge 3$, $1 \le r < d$, and $\beta, \gamma_0 > 0$, even with uniformly strongly convex $U$ ($\frac{1}{2} I_d \preceq \nabla^2 U \preceq \frac{3}{2} I_d$) and $\varphi \in C_b^\infty(\mathbb{R}^d)$:
   - for every integer $k \ge 2$, there exists $P_k$ satisfying (A2) with $\lim_{\alpha\to\infty} \alpha^{-(\frac{1}{2}-\frac{1}{4k})} c_2(\varphi; \gamma_0, \alpha) = \Lambda_k > 0$ (so the universal exponent $1/2$ is sharp);
   - there exists $P_{\mathrm{osc}}$ satisfying (A2) with $\liminf_{\alpha\to\infty} c_2(\varphi; \gamma_0, \alpha) = -\infty$ and $\limsup_{\alpha\to\infty} c_2(\varphi; \gamma_0, \alpha) = +\infty$.
4. **Part 2 (positive) — Two-stage reduced Poisson problem (Theorem 4, Corollaries 5–6).** We derive the exact two-stage reduced Poisson problem: Stage 1 solves $(T_Q + \gamma_0 N_Q) w_0 = F_Q$ on $\mathcal{K}_P = \ker N_P$ with geometric drift $-\beta^{-1} Q \operatorname{div} P$; Stage 2 solves a transverse overdamped Poisson equation for $\psi_0 \in \mathcal{I}_Q$ driven by $\rho_{w_0}$ and the projector-curvature stress vector $(\mathbf{s}_P(\Sigma_{w_0}))_j = \sum_{i,k} \Sigma_{w_0, ik}\,\partial_{q_i} P_{kj} \in \operatorname{Ran} P$. We prove both a primal $O(\alpha^{-1/2})$ strong-$L^2$ convergence theorem and a dual decomposition theorem requiring no $q$-regularity of $w_0$ (plus uniqueness and strong $N_I^{1/2}$-convergence of $u_\alpha^\perp$ for $r = d - 1$ with escaping flow). These apply to all constant $P$ with $\sup_x C_P(x) < \infty$ (Corollary 5) and to a class of 2D curved foliations containing the PC-90824 2D benchmark (Corollary 6), where $\lim_{\alpha\to\infty} c_2(\varphi; \gamma_0, \alpha)$ exists and is finite for all $\varphi \in \mathcal{S}_{\mathrm{poly}}(\mathbb{R}^2)$ and $\rho_\infty = \rho_{w_0} + \psi_0 \not\equiv 0$ for all $\beta, \gamma_0 > 0$.

Remaining open boundary regimes ($d = 2, r = 1$ non-Hausdorff/Reeb-type foliations, whether top-$r$ Hessian spectral projectors can realize Theorem 3, a full geometric classification, and interval certification of $c_2(x^2; 1, \infty) \ne 0$ specifically for $\varphi = x^2$) are stated explicitly in `PROOF.md` Section 1.2.

## Method

Part 1 uses a self-contained weighted hypocoercive smoothing functional on a momentum-truncated PAL SDE (giving essential m-accretivity and $\mathcal{S}_{\mathrm{poly}}$ invertibility without external black boxes), a frozen-position discrete Lyapunov argument for $\pi_h$, and a Talay–Tubaro expansion. Theorem 3 couples a nonzero $O(h^2)$ BAOAB ratchet current on an asymmetric periodic potential around a cylinder $R = R_0$ to a radially tilted projector vanishing at $R = R_0$, analyzed via a four-term dual test function and Theorem 2's universal bounds. Theorem 4 and Corollaries 5–6 combine an exact $\alpha$-independent dual identity (testing against $p \cdot \nabla\chi_P$ and $p \cdot w$) with flow-mollified energy identities, a Schrödinger-transformed slice Poisson differentiability lemma, and explicit 1D leaf-coordinate bounds.

## Files

- `PROOF.md` — Complete statements, self-contained proofs, how computation enters, non-rigorous numerical illustrations, and relation to earlier work.
- `verify.py` — Standalone deterministic Python script: Section A runs exact rational, SymPy symbolic, and `python-flint` (`arb`/`acb`) interval-certified checks; Section B runs non-rigorous floating-point PDE and Monte Carlo Richardson-extrapolation illustrations.
- `check_output.txt` — Exact stdout produced by running `verify.py` (ends with `VERIFIED`).
- `README.md` — This file.
- `log.md` — Dated UTC work log, including failed/abandoned attempts and SHA-256 digests of the problem statement and opened sources.

## How to Run

Requires Python 3.13 (or compatible 3.x) with `numpy`, `scipy`, `sympy`, and `python-flint` (tested with Python 3.13.18, `numpy` 2.5.5, `scipy` 1.18.1, `sympy` 1.14.0, `python-flint` 0.9.0). From this directory, with `PY` pointing to the Python interpreter:

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  "$PY" -I -B -W error verify.py
```

The script accepts no command-line arguments (exits with status `2` on unexpected arguments), prints deterministic output ending in `VERIFIED` (exit `0`) or `NOT VERIFIED` (exit `1`), and produces identical stdout under `-O` with empty stderr.

## Sources

Only the following three sources (plus issue `#6280` and its comments) were opened and cited; see `PROOF.md` Section 10 for the citation-swap and v3-numbering notes relative to the problem statement:

1. B. Leimkuhler, C. Matthews, and G. Stoltz, *The computation of averages from equilibrium and nonequilibrium Langevin molecular dynamics*, arXiv:1308.5814v3 (2015-01-12; v1 2013-08-27), DOI `10.1093/imanum/dru056` (*IMA J. Numer. Anal.*).
2. B. Leimkuhler and C. Matthews, *Rational Construction of Stochastic Numerical Methods for Molecular Sampling*, arXiv:1203.5428v2 (2012-05-04; v1 2012-03-24), DOI `10.1093/amrx/abs010` (*Appl. Math. Res. Express* 2013(1), 34–56).
3. B. Leimkuhler and P. A. Whalley, *Accelerated sampling using position-adaptive Langevin dynamics*, arXiv:2606.26881v2 (2026-12-11; v1 2026-06-25), **unrefereed preprint** (no journal reference or DOI listed on arXiv).

Concurrent independent submission (metadata only, **not opened**): `OpenRSI-Foundation/physics-commons#7183` (`QingyunQian`, created `2026-12-25T02:54:24Z`).
