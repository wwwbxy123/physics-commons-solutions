# PC-90591: A Computer-Assisted Proof of Chaos for the Kuramoto–Sivashinsky Equation at $L = 22$

## Result

We prove all three milestones (Milestones 1, 2, and 3) of PC-90591 (`OpenRSI-Foundation/physics-commons` issue #4200) for the periodic, real, mean-zero Kuramoto–Sivashinsky equation

$$
u_t + u u_x + u_{xx} + u_{xxxx} = 0, \qquad u(t, x + 22) = u(t, x),
$$

on $X = L^2_0(0, 22)$ with its $L^2(0, 22)$ norm and continuous semiflow $\varphi_t$:

- **Milestone 1 (Theorem 1 — relative periodic orbit).** There exists a global classical, spatially real-analytic ($X_{5/4}$) solution $u$ satisfying $u(t + T, x + \ell) = u(t, x)$ for all $(t, x) \in \mathbb{R}^2$, with
  - $T \in [16.314805631,\, 16.314805639]$ (exact rationals `[16314805631/1000000000, 16314805639/1000000000]`),
  - $\ell \in [2.863376687,\, 2.863376701] \subset (0, 22)$ (exact rationals `[2863376687/1000000000, 2863376701/1000000000]`),
  $\ell$ unique modulo $22$, and $T$ the minimal $O(2)$-relative period (in particular, neither an equilibrium nor a travelling wave).
- **Milestones 2 and 3 (Theorem 2 — positive topological entropy and explicit lower bound).** There exists a nonempty compact, $O(2)$-invariant, strictly flow-invariant set $K \subset X$ ($\varphi_s(K) = K$ for all $s \ge 0$, contained in $X_{5/4}$ and disjoint from every shifted odd subspace) such that, for every $T > 0$, the topological entropy (in natural logarithm; hence also in base $2$) satisfies
  $$
  h_{\mathrm{top}}(\varphi_T|_K) \ge 0.0143\, T = \frac{143}{10000}\, T,
  $$
  and in particular
  $$
  h_{\mathrm{top}}(\varphi_1|_K) \ge 0.0143 = \frac{143}{10000}
  $$
  (with certified root $h_* \in [0.0143805514,\, 0.0143805515]$). Moreover, $K$ contains a compact subset $K_0$ of a first-mode-slice Poincaré section and a continuous $O(2)$-reduced return map $\widetilde{P} : K_0 \to K_0$ with $\widetilde{P}(K_0) = K_0$ and a continuous surjection $\pi : K_0 \to \{0, 1\}^{\mathbb{N}_0}$ satisfying $\pi \circ \widetilde{P} = \sigma \circ \pi$ (with return times bounded in $(0, 116.873166]$).

## Method

We integrate the unreduced PDE rigorously in the weighted Fourier Banach algebra $X_{5/4}$, split into low modes $1 \le |k| \le 14$ and the infinite tail $|k| > 14$. An untrusted floating-point routine (`oracle.py`) produces piecewise Chebyshev-in-time candidate polynomials for a reference trajectory ($|k| \le 44$) and $28$ linearized tangent trajectories ($|k| \le 28$). The verifier (`verify.py`) converts all witness entries to exact dyadic `arb` numbers and certifies, solely in `python-flint` ball arithmetic, PDE defects (exact Chebyshev-Gauss Parseval bound), substep jumps, an $L^2$ energy bound (splitting off $e^{\mathcal{L} t} w_H(0)$), an $X_{5/4}$ Duhamel tail bootstrap, and affine matrix-ball propagation across macro-steps. Local first-Fourier-mode slices (allowing both $SO(2)$ shifts and the reflection $R u(x) = -u(-x)$) give unique transverse crossings of codimension-2 Poincaré sections with two-pass crossing-window refinement.

For Milestone 1, we certify a single covering relation $N_{\mathrm{rpo}} \Rightarrow N_{\mathrm{rpo}}$ near the $(16.3, 2.86)$ relative periodic orbit of Cvitanović, Davidchack, and Siminos (2010), tighten $(T, \ell)$, and prove minimal $O(2)$-relative period via Fourier moduli. For Milestones 2 and 3, we certify a homoclinic chain of one-dimensional-unstable covering relations $H_0 \Rightarrow N_0$ and $H_1 \Rightarrow N_1 \Rightarrow \cdots \Rightarrow N_{7} \Rightarrow N_0$ (for strictly disjoint sub-strips $H_0, H_1 \subset N_0$) around a pre-periodic orbit of relative period $\approx 14.33$ and a numerically transverse homoclinic excursion of total time $\approx 116.87$. Brouwer's fixed-point theorem with a clamping map on finite-dimensional truncations, $L^2$-compactness, and diagonal extraction yield bi-infinite shadowing of $\{0, 1\}^{\mathbb{Z}}$. Certified $O(2)$ reflection separation on $N_0$ and its incoming crossing windows, strict transversality, an explicit low-mode slice Lipschitz bound, and an elementary binomial word count lift the symbolic dynamics directly to $(n, \varepsilon)$-separated sets for $\varphi_T|_K$, giving $h_{\mathrm{top}}(\varphi_T|_K) \ge h_* T > 0.0143\, T$ where $e^{-h_* T_0^+} + e^{-h_* T_1^+} = 1$.

## Files

- `PROOF.md` — complete self-contained proof (Theorems 1–2, Lemmas 1–11, certified tables, relation to earlier work).
- `verify.py` — rigorous `python-flint` (`arb` / `arb_mat`) verifier (no `assert`, no float/complex literals, no `float()`/`complex()` calls, no `numpy`/`scipy` imports).
- `oracle.py` — untrusted `numpy` witness generator (Chebyshev-Lobatto Picard collocation; SHA-256 `5d5b0f86e14ce70972950fb505827d3fe5f0ab09fd8a972015ee668f30bb0a40`).
- `certificate.json` — integer-only certificate (SHA-256 `f29a68605820a704aa1500f06e5fd803a4ead481da95c7b27c43b22d92bc4d07`).
- `check_output.txt` — verbatim stdout of the official verification run.
- `log.md` — dated UTC work log, including failed attempts and fixes.

## How to run

Requires Python 3 with `python-flint` (tested with `0.9.0`) and `numpy`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -I -B -O verify.py --threads 2
```

Optional flags: `--cert PATH` (default `certificate.json`), `--prec BITS` (integer in `[64, 4096]`, default `128`), and `--threads N` (integer in `[1, 16]`, default `1`; parallelizes independent transitions with deterministic output order). The official 2-process run finishes in `525.56s` (1868 substeps across 10 transitions) and ends with `VERIFIED` (exit code `0`); any failure prints `NOT VERIFIED` and exits with code `1`.

## Concurrent submission

Issue #5650 (posted on 23 December 2026, 17:13 UTC) claims the same three milestones, with a larger entropy bound, h_top(φ₁) ≥ 0.019696. This proof was finished on the same day at 16:35 UTC and was written without knowledge of #5650; it was published after it. The two proofs use different methods and different invariant sets. What this one gives in addition: enclosures of T and ℓ of width 8·10⁻⁹ and 1.4·10⁻⁸ for the relative periodic orbit, its minimal relative period, and a return map that is onto the full shift on two symbols. The enclosures of the two proofs are compatible: the interval for (T, ℓ) here lies inside the one of #5650.

## Sources

1. P. Cvitanović, R. L. Davidchack, and E. Siminos, *SIAM J. Appl. Dyn. Syst.* 9(1) (2010), 1–33, doi:10.1137/070705623, arXiv:0709.2944v3.
2. D. Wilczak and P. Zgliczyński, *J. Differential Equations* 269 (2020), 8509–8548, doi:10.1016/j.jde.2020.06.020, arXiv:1710.00329v1.
3. D. Wilczak and P. Zgliczyński, arXiv:2405.17087v2 (2024).
4. J.-L. Figueras and R. de la Llave, arXiv:1605.01085v1 (2016).
5. A. Loh and J. D. Mireles James, arXiv:2611.16706v2 (2026).
6. J. B. van den Berg and M. Breden, arXiv:2601.05146v1 (2026).
7. `OpenRSI-Foundation/physics-commons` issue #4200 (PC-90591, proposed by Yue Ma).
