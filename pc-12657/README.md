# PC-12657: Uniform Log-Sobolev Inequality for the 2D Lattice Sinh–Gordon Model

## Summary

This package gives a complete, self-contained affirmative solution (`full solution`) to Physics Commons problem **PC-12657** (`PC-012657`), *Uniform log-Sobolev inequality in the stronger subcritical sinh–Gordon regime* (https://openrsi.foundation/openrsi-physics/#commons/p/PC-12657).

- **Theorem 1.1 (Uniform log-Sobolev inequality):** For every real $b$ with $0 < b^2 < 1$ (in particular, every $1/2 \le b^2 < 1$) and every $\mu > 0$, the massless two-dimensional lattice sinh–Gordon Gibbs measure $\nu$ on $\Lambda_{\varepsilon, L} = (\varepsilon \mathbb{Z} / L \mathbb{Z})^2$ with action $-\frac{1}{4\pi}(\varphi, \Delta_\varepsilon \varphi)_\varepsilon + \frac{\mu \varepsilon^{2b^2}}{4b^2}\sum_x \varepsilon^2 \cosh(2b\varphi_x)$ satisfies
  $$\operatorname{Ent}_\nu(F) \le \frac{2}{\gamma(b, \mu)}\,\mathbb{E}_\nu\!\left[\|\nabla_\varepsilon \sqrt{F}\|_{L^2(\Lambda_{\varepsilon, L})}^2\right]$$
  with an explicit, strictly positive, scale-invariant constant $\gamma(b, \mu) = c(b)\,\mu^{1/(1+b^2)}$ independent of $\varepsilon$ and $L$, for all $L > 0$ (in particular all $L \ge 1$) and all $\varepsilon > 0$ such that $N = L/\varepsilon \in \mathbb{Z}_{\ge 1}$ (including non-dyadic $N$, $\varepsilon \ge 1$, $N = 1$, and both the periodic-shift and simple-graph Laplacian conventions when $N = 2$). The inequality holds for every $F \in C^1(\mathbb{R}^{\Lambda_{\varepsilon, L}}; (0, \infty))$ with $\mathbb{E}_\nu[F] < \infty$ (in particular every positive smooth $F$ for which the terms are defined), and also for every $F \in C^1(\mathbb{R}^{\Lambda_{\varepsilon, L}}; [0, \infty))$ with $\mathbb{E}_\nu[F] < \infty$ with $\nabla_\varepsilon \sqrt{F}$ read as $\frac{\nabla_\varepsilon F}{2\sqrt{F}}\mathbf{1}_{\{F > 0\}}$.
- **Theorem 1.2 (Fractional-power massive susceptibility bound):** For every $0 < b^2 < 1$, every $p \in (1, \min(2, b^{-2}))$, every $\mu > 0$, every $L > 0$, every $\varepsilon > 0$ with $L/\varepsilon \in \mathbb{Z}_{\ge 1}$, and every $t \in [\varepsilon^2, L^2/16]$, the susceptibility $\chi_t$ at external squared mass $1/t$ satisfies $\chi_t \le t[1 - c_1(b)\mu t^{1+b^2} + C_p(b)(\mu t^{1+b^2})^p]$ with explicit $c_1(b), C_p(b) > 0$, confirming the bound anticipated in Remark 2.6, (2.13) of arXiv:2609.28091v2.
- **Scope limits:** The critical and supercritical regimes $b^2 \ge 1$, optimality of the prefactor $c(b)$, and the downstream continuum/infinite-volume Osterwalder–Schrader construction are not addressed. No unrefereed preprint is used as a premise; every ingredient is proved directly in `proof.md`.

## Method

1. **Unit-lattice reduction and isotropic Polchinski flow (Sections 1.4, 2):** Rescale to $\Lambda_N = (\mathbb{Z}/N\mathbb{Z})^2$ with $\kappa = \mu \varepsilon^{2+2b^2}$ and $\rho = \gamma \varepsilon^2$. Prove a self-contained Polchinski log-Sobolev criterion along isotropic Gaussian convolution $S_s = -\log(g_s * e^{-H})$ (equivalent to the Pauli–Villars decomposition without inverting the singular Laplacian) on smooth Hessian-bounded truncations, together with convexity propagation via a quadratic-barrier maximum principle and extension to general $C^1$ nonnegative functions.
2. **FKG and Ding–Song–Sun reduction (Section 3):** Reprove pairwise FKG positivity and the Ding–Song–Sun inequality for smooth convex even GHS potentials with bounded second derivative (following arXiv:2609.08980v2, restricted to $t \in [0, 1]$ with an explicit quadratic barrier and explicit $t \to 0$ continuity), reducing the LSI to $\rho = \kappa$ (Bakry–Émery) or $\rho = (\tau + m^{-2})^{-1}$ whenever $m^2 := \tau^{-1} - \tilde\chi_\tau \tau^{-2} > 0$.
3. **Schwinger–Dyson and Dirichlet-box localization (Section 4):** Constant-mode integration by parts yields $\tau^{-1} - \tilde\chi_\tau \tau^{-2} = \frac{\kappa}{2b\tau}\sum_{x \in \Lambda_N} \langle \varphi_x \sinh(2b\varphi_0)\rangle_\tau$. By the GKS inequalities (proved via Ginibre's cone), dropping sites outside $B_M = \{-M, \dots, M\}^2$ ($2M + 2 \le N$) and cutting edges leaving $B_M$ localizes the expectation to the finite-box Dirichlet measure, where $0 < \mathbb{E}[e^{-V_{B_M}}] < 1$ uniformly in $N$.
4. **Girsanov–Kahane fractional-moment estimate (Section 5):** Spin-flip symmetry and a Girsanov shift by $2b G(\cdot, 0)$, combined with $1 - e^{-W} \le W^q$ ($0 < q < \min(1, b^{-2} - 1)$), a dyadic-annulus partition, and Kahane's concavity inequality for $u \mapsto u^q$ (proved by trigonometric Gaussian interpolation), yield a convergent geometric series with ratio $2^{-2q(1 - b^2(1+q))} < 1$ for all $b^2 < 1$.
5. **Explicit Green's function bounds and three-regime assembly (Sections 6–7):** Prove explicit 2D lattice Dirichlet-box ($K_+ = 6, K_- = 10$) and torus ($K_+ = 18, K_- = 6$) Green's function estimates from the 1D lattice heat kernel and discrete maximum principle. Assemble the coarse-lattice ($\kappa \ge \delta_0, s > \delta_2$), large-torus ($\kappa < \delta_0, s > \delta_2$), and small-torus ($s := \kappa N^{2+2b^2} \le \delta_2$, using the full torus with $h_0 = \tau/N^2 = \frac{1}{2b^2(2+q)}\log(\delta_1/s) \ge 1$ and $(1+q)/(2+q) < 1/(1+b^2)$) regimes.

## Files

- `proof.md` — Complete, self-contained proof, per-theorem prior-art comparison table, and bibliography.
- `verify.py` — Standalone offline verifier using only the Python standard library (`fractions`, `sys`), `sympy`, and `python-flint` (`arb`, 128-bit precision): 37 exact symbolic checks (Part A), 145 certified numerical/interval checks (Part B), and 72 independent finite-lattice and partition cross-checks (Part C), totaling 254 checks.
- `check_output.txt` — Exact output of `verify.py` (there is no official checking program for PC-12657).
- `log.md` — Timestamped (UTC) research and verification log.
- `issue_draft.md` — Draft Physics Commons solution issue with unfilled identity/submission placeholders and unchecked consent boxes.
- `README.md` — This file.

## Reproduction

Requires Python 3.13 (tested with 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0). From the directory containing `verify.py`, run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONHASHSEED=11 python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (254 checks passed, empty stderr).

## Primary Sources

Directly inspected sources (full bibliographic details and classic attribution-only references are in `proof.md`):
- arXiv:2609.28091v2 (Abdelghani, Bauerschmidt, Bodineau, Dagallier, 2026; unrefereed, not used as a premise)
- arXiv:2609.08980v2 (Abdelghani, Bauerschmidt, Bodineau, Dagallier, 2026; unrefereed, not used as a premise)
- arXiv:2609.17461v1 (Abdelghani, Bauerschmidt, Hofstetter, Zeitouni, 2026; unrefereed, not used as a premise)
- arXiv:2609.10528v1 (Ho, 2026; unrefereed, not used as a premise)
- arXiv:2609.17520v1 (Winstein, 2026; unrefereed, not used as a premise)
- arXiv:2612.07704v1 (Chevyrev, Hofstetter, 2026; unrefereed, not used as a premise)
- Bauerschmidt and Bodineau (2021), DOI 10.1002/cpa.21926, arXiv:1907.12308v2
- Bauerschmidt, Bodineau, and Dagallier (2024), DOI 10.1214/24-ps27, arXiv:2307.07619v2
- Bauerschmidt and Dagallier (2024), DOI 10.1002/cpa.22173, arXiv:2202.02295v2
- Ding, Song, and Sun (2023), DOI 10.1007/s00440-022-01132-1, arXiv:2107.09243v3
- Rhodes and Vargas (2014), DOI 10.1214/13-ps218, arXiv:1305.6221v1
