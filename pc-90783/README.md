# PC-90783: Jancovici-Lebowitz-Manificat Law for the Two-Dimensional One-Component Plasma

This directory contains a complete proof of **Milestone 2** (strictly strengthening **Milestone 1**) of problem `#5786` (the Jancovici-Lebowitz-Manificat law for the soft-confined two-dimensional one-component plasma at all $\beta \in (0, 2]$ and all $\alpha > \frac{1}{2}$), together with unconditional high-fluctuation bounds at every $\beta > 0$ and a sharp counterexample at $\beta > 2$, accompanied by an arbitrary-precision deterministic verification script.

## Scope

For the canonical soft-confinement 2DOCP $\mathbb{P}_{N,\beta}$ on $(\mathbb{R}^2)^N$ with Hamiltonian $H_N(x) = \sum_{1 \le j < k \le N}\log\frac{1}{|x_j - x_k|} + \frac{1}{2}\sum_{j=1}^N |x_j|^2$, disk discrepancy $\nu_N(R) = N(D_R) - R^2$, and JLM exponent $\varphi(\alpha) = 2\alpha - 1$ ($\frac{1}{2} < \alpha \le 1$), $3\alpha - 2$ ($1 \le \alpha \le 2$), $2\alpha$ ($\alpha \ge 2$):

- **Proved unconditionally (Theorem 1, Milestone 2 / Milestone 1):** For every $\beta \in (0, 2]$, every $\alpha > \frac{1}{2}$, and every $\varepsilon > 0$, there exists $R_0(\beta,\alpha,\varepsilon) > 0$ such that for all $R \ge R_0$,
  $$\exp(-R^{\varphi(\alpha)+\varepsilon}) \le \liminf_{N\to\infty}\mathbb{P}_{N,\beta}(|\nu_N(R)| \ge R^\alpha) \le \limsup_{N\to\infty}\mathbb{P}_{N,\beta}(|\nu_N(R)| \ge R^\alpha) \le \exp(-R^{\varphi(\alpha)-\varepsilon}).$$
  Non-$\varepsilon$ exponential bounds are obtained on $(\frac{1}{2}, 2]$ (upper and lower) and on $(2, \infty)$ (upper, with $\exp(-C_{\beta,\alpha} R^{2\alpha}\log R)$ lower).
- **Proved unconditionally (Theorem 2, partial progress toward Milestone 3):** For every $\beta > 0$ (including all $\beta > 2$), the lower bound $\liminf_{N\to\infty}\mathbb{P}_{N,\beta}(|\nu_N(R)| \ge R^\alpha) \ge \exp(-R^{\varphi(\alpha)+\varepsilon})$ holds for all $\alpha \ge 1$, and the upper bound $\limsup_{N\to\infty}\mathbb{P}_{N,\beta}(|\nu_N(R)| \ge R^\alpha) \le \exp(-R^{2\alpha-\varepsilon})$ holds for all $\alpha > 2$.
- **Proved unconditionally (Proposition 2.4):** The universal sub-Poissonian variance inequality $\operatorname{Var}_{\mathbb{P}_{N,\beta}^W}(X(f)) \le \mathbb{E}_{\mathbb{P}_{N,\beta}^W}[\sum_j f(x_j)^2]$ holds for every $d \ge 1$, $N \ge 2$, measurable potential $W$, and bounded measurable $f$ whenever $0 < \beta \le 2$, and fails for every $\beta > 2$ on an explicit $4$-point collinear configuration.
- **External dependencies (preprints not yet peer-reviewed):** Theorem 2 and Proposition 2.4 rely solely on self-contained arguments and published papers (`arXiv:1902.03719`, `arXiv:1906.09848v3`, `arXiv:2003.11704`, `arXiv:2210.05902v2`). In Theorem 1, the soft-to-hard confinement bridge (Lemma 3.3) imports the finite-volume Combes-Thomas covariance framework from the November 2026 preprint `arXiv:2611.17174v1` (not yet peer-reviewed, with the substituted smooth barrier verified step-by-step in Lemma 3.3, Step 1) and hard-wall stationarity/intensity $\frac{1}{\pi}$ from the preprints `arXiv:2410.04958` and `arXiv:2611.17174v1` (Proposition 2.4 and Appendix B.9, which corrects a step in `arXiv:2410.04958`, Claim 8.5).
- **Explicitly open (Milestone 3 for $\beta > 2$):** The upper bound for $\beta > 2$ in the range $\frac{1}{2} < \alpha \le 2$ (particularly $\frac{1}{2} < \alpha \le \frac{4}{3}$), as well as the unconditional soft-confinement lower bound for $\beta > 2$, $\frac{1}{2} < \alpha < 1$ (which reduces to extending hard-wall translation invariance to soft confinement at $\beta > 2$ together with the variance transfer theorem of `arXiv:2606.22940v3`).

## Main Proof Ingredients

1. **Lorentzian partition polynomials and universal sub-Poissonian bounds (`PROOF.md`, Section 2):** Conditional negative semidefiniteness of $|y_a - y_b|^\beta$ ($0 < \beta \le 2$, self-contained via heat-kernel / Gaussian Fourier transform) combined with Br\"and\'en-Huh (`arXiv:1902.03719`) shows that the multiaffine partition polynomial $P_{N,\beta}(w)$ is Lorentzian, hence $P_{N,\beta}^{1/N}$ and $\log P_{N,\beta}$ are concave on $\mathbb{R}_{>0}^M$. Passing to the continuum yields $\operatorname{Var}(X(f)) + \frac{1}{N}(\mathbb{E}[X(f)])^2 \le \mathbb{E}[\sum f^2]$ and sub-Poissonian exponential moment bounds for arbitrary measurable potentials and discontinuous boundary statistics.
2. **Smooth-regularized tilted H\"ormander spectral gap, simultaneous isotropic averaging, and soft-to-hard bridge (`PROOF.md`, Section 3):** Regularizing the Vandermonde-shifted weight with $\log(|z_j - z_k|^2 + \epsilon^2)$ on $\mathbb{C}^N$ gives a self-contained Bochner-H\"ormander spectral gap for tilted radial observables. Simultaneous isotropic averaging via Newton's shell theorem and Corollary 2.3 controls $\mathbb{E}[\exp(\frac{\beta}{4}\sum_a N(B_a)^2)]$. Interpolating soft confinement to the hard-wall disk $D_{\sqrt{N}}$ via the smooth convex barrier $\phi_{\mathrm{wall}}(u) = u_+^4/(1+u_+^2)$ and finite-volume Combes-Thomas decay (`arXiv:2611.17174v1`) proves $\lim_{N\to\infty}\mathbb{E}_{\mathbb{P}_{N,\beta}}[N(D_R)] = R^2$ with no hard-edge/soft-edge mismatch.
3. **Three-regime upper bounds (`PROOF.md`, Section 4):** Combining the smooth radial H\"ormander-Gr\"onwall estimate (width $1$ on $(\frac{1}{2}, 1]$, width $\delta = \frac{1}{50}R^{\alpha-1}$ on $(1, 2]$) with the Lorentzian boundary MGF bound on $(\frac{1}{2}, 1]$ and simultaneous isotropic averaging on $(1, \infty)$ establishes the sharp JLM upper bounds.
4. **Two-regime lower bounds (`PROOF.md`, Section 5):** Symmetrized radial pushforward + KL data processing + Serfaty's transport energy expansion (`arXiv:2003.11704`, Proposition 4.2) + exact 1D Jensen-formula cross-term cancellation covers $\frac{1}{2} < \alpha < 2$; direct radial contraction with exact pointwise lower bound $|T(x)-T(y)| \ge \lambda|x-y|$, single inscribed square pre-image, and complex multipole expansion covers $\alpha \ge 2$ at every $\beta > 0$.

## Files

- `PROOF.md`: Complete mathematical proof (Sections 1-6, equations `(1)`-`(106)`, References `[1]`-`[8]`).
- `verify.py`: Deterministic 80-digit `python-flint` (`arb` / `arb_mat`) and exact `fractions.Fraction` verifier (Checks 1-7; zero float literals, zero complex literals, zero `assert` statements; exits `2` on unexpected CLI arguments).
- `check_output.txt`: Exact stdout produced by `verify.py` (byte-identical with and without `-O`, ending in `VERIFIED`).
- `log.md`: Dated UTC research and verification log, including failed approaches and mutation-testing records.
- `README.md`: This summary.

## Verification

Run with Python and `python-flint` installed:

```bash
env -i python3 -u -W error -I -B -O verify.py
env -i python3 -u -W error -I -B verify.py
```

Both invocations exit `0` with empty stderr and output byte-identical to `check_output.txt`, ending in `VERIFIED`. Passing any extra command-line argument (e.g., `verify.py --extra`) exits `2` and prints `NOT VERIFIED`.
