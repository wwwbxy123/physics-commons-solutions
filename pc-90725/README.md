# PC-90725: Weak-Coupling Expansion Through Order $\beta^3$ and Collapse-Border Pole of the Two-Dimensional Two-Component Plasma

## Results

For the continuum two-dimensional two-component plasma in a square $\Lambda_L = [-L/2, L/2]^2$ with Coulomb potential $-\log|r|$, no hard core, no ultraviolet cutoff, neutral grand-canonical partition function $\Xi_L(\beta, z) = \sum_{N=0}^\infty \frac{z^{2N}}{(N!)^2} Z_N(\Lambda_L)$, and $\underline{p}(\beta, z) = \liminf_{L\to\infty} (\beta L^2)^{-1} \log \Xi_L(\beta, z)$, $\overline{p}(\beta, z) = \limsup_{L\to\infty} (\beta L^2)^{-1} \log \Xi_L(\beta, z)$, we prove two self-contained theorems (with $\underline{\Phi}_{\mathrm{TCP}}, \overline{\Phi}_{\mathrm{TCP}}$ defined by $\bigl(\beta p(\beta, 1)/(1-\beta/4)\bigr)^{1-\beta/4}$):

1. **Theorem 1 (Weak-coupling expansion through order $\beta^3$ — Milestone 1).** As $\beta \to 0^+$, both $\log \underline{\Phi}_{\mathrm{TCP}}(\beta)$ and $\log \overline{\Phi}_{\mathrm{TCP}}(\beta)$ (and hence $\log \Phi_{\mathrm{TCP}}(\beta)$) satisfy
   $$\log \Phi_{\mathrm{TCP}}(\beta) = \log 2 + \frac{\beta}{4}\log\beta + \left(2\gamma + \log\frac{\pi}{2}\right)\frac{\beta}{4} + \frac{7}{6}\zeta(3)\left(\frac{\beta}{4}\right)^3 + O\!\left(\beta^{7/2}(\log(1/\beta))^4\right).$$
   Equivalently, via the canonical free-energy constant $C_\beta$ of [5],
   $$C_\beta = \frac{\beta}{2}(\log\beta + 2\gamma + \log\pi - 1) + \frac{7\zeta(3)}{192}\beta^3 + O\!\left(\beta^{7/2}(\log(1/\beta))^4\right).$$
   This resolves Milestone 1 of PC-90725 (#5725) with a sharper remainder $O(\beta^{7/2}(\log(1/\beta))^4)$ than the required $o(\beta^3)$, proving both the vanishing of the $\beta^2$ term and the exact $\beta^3$ coefficient matching the renormalized Mayer series and the Šamaj–Travěnec formula [2].

2. **Theorem 2 (Collapse-border pole and global uniform bounds on $(0, 2)$).** For every $\beta \in (0, 2)$,
   $$\frac{2\pi}{2-\beta} - 150 < \beta \underline{p}(\beta, 1) \le \beta \overline{p}(\beta, 1) < \frac{2\pi}{2-\beta} + 2800.$$
   In particular, unconditionally, $\lim_{\beta \to 2^-} (2-\beta)\beta\underline{p}(\beta, 1) = \lim_{\beta \to 2^-} (2-\beta)\beta\overline{p}(\beta, 1) = 2\pi$, and equivalently $C_\beta = -\log(2-\beta) + \log(2\pi) - 1 + O((2-\beta)\log\frac{1}{2-\beta})$ as $\beta \to 2^-$. This resolves the collapse-border pressure limit noted as unproved in [1].

**Open parts.** Milestone 2 ($\beta p(\beta_0, 1) = P(\beta_0)$ at a single coupling $\beta_0 \in (0, 2)$), Milestone 3 (the full Šamaj–Travěnec formula for all $\beta \in (0, 2)$), and the collapse-border specific-heat asymptotics $c_V / k_B \sim 2/(2-\beta)^2$ remain open.

## Method

The proof is completely self-contained and assumes no unproved integrable-QFT results, no Coleman correspondence, and no external stability theorems.

- **Sine-Gordon representation, stability, and bracketing (Section 2).** Using exact heat-kernel and Pauli–Villars sine-Gordon transforms, Fröhlich's diamagnetic inequality, Jensen UV monotonicity, Brydges–Kennedy tree-graph bounds, and $L^p$ Vitali convergence ($p\beta < 2$), Lemma 3 establishes finiteness of $\Xi_\Omega(\beta, z)$, exact UV/IR limits, and Dirichlet–Neumann bracketing directly in the continuum limit $M \to \infty$.
- **Collapse-border pole (Section 3, Theorem 2).** Decomposing the heat-kernel covariance at $M_0 = 1500$, a continuum dipole-cancelled Polchinski flow (adapted from [4, Sections 3.3–3.7]) with a Frullani/triangle-inequality lower bound for $n = 3$ and certified dipole heat-kernel bounds ($K_1 < 16$, $\widetilde K_1 < 27/2$) closes the induction for all $n \ge 3$ uniformly on $\beta \in (0, 2)$ with $A = 82$ and $q < 1/2$. The upper bound drops the nonnegative dipole interaction; the lower bound applies Jensen's inequality with an exact integral identity relating the infrared variance difference to $\delta(r) = K_0(r) + \log(r e^\gamma/2)$.
- **Weak-coupling expansion through $\beta^3$ (Section 4, Theorem 1).** Rescaling to the Debye fugacity $z_*(\beta) = \frac{1}{4\pi\beta}(2e^{-\gamma})^{\beta/2}$ reduces Theorem 1 to evaluating the residual free-energy density $r(\beta) = \frac{7\zeta(3)}{768\pi}\beta^2 + O(\beta^{5/2}(\log(1/\beta))^4)$ via an exact 1-loop Pauli–Villars determinant and a five-line evaluation of $\int_{\mathbb{R}^2} K_0(|x|)^4 \frac{d^2 x}{2\pi} = \frac{7}{8}\zeta(3)$ (Lemma 6). The lower bound combines Neumann bracketing, a single Jensen UV step to $M_1 = \beta^{-5}$, exact zero-mode averaging with Poisson summation, a global $C^\infty$ log-concave lower bound $h(u) \le \cos u - 1$, Brascamp–Lieb sub-Gaussianity (Lemma 7), and four-step Gaussian integration by parts (Lemma 8). The upper bound combines Dirichlet bracketing with a certified positive-definite cubic B-spline / isotropic 9-point coarse-graining split (Lemma 9), a constructive bicubic oscillation bound (Lemma 10), triangle-wave folding and bad-square decomposition, Brascamp–Lieb integration of the intermediate field, a polynomial-weight energy estimate for the $L^1$ and diagonal kernel bounds (Lemma 11), and Lemma 8.

## Files and reproduction

- `PROOF.md`: Complete proof of Theorems 1 and 2 (Lemmas 1–11), role of the verification script, and relation to earlier work.
- `verify.py`: Certified verifier using only Python standard library (`fractions`, `math`, `sys`) and `python-flint` (`arb`, `ctx` at 256-bit precision), with zero floating-point literals or `assert` statements. Certifies all rational polynomial identities, Bernstein positivity matrices, special-function bounds, Polchinski induction inequalities, and explicit constants in Theorems 1 and 2.
- `check_output.txt`: Exact output of `verify.py` (ending in `VERIFIED`).
- `log.md`: Dated UTC work log, including dead ends and abandoned approaches.

To reproduce `check_output.txt` (requires Python 3 with `python-flint`; tested on Python 3.13 and `python-flint` 0.9.0; runtime 0.78 s wall, 36.3 MB peak RSS on 1 core):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -W error -I -B -O verify.py
```

Running without `-O` produces byte-identical output and exit status 0 with empty stderr; passing any command-line argument exits with status 2 and `NOT VERIFIED`.

## Sources

1. OpenRSI Physics Commons problem PC-90725 (#5725), https://github.com/OpenRSI-Foundation/physics-commons/issues/5725
2. L. Šamaj and I. Travěnec, "Thermodynamic properties of the two-dimensional two-component plasma", *J. Stat. Phys.* **101** (2000), 713–730, https://arxiv.org/abs/cond-mat/0004021
3. D. C. Brydges and Ph. A. Martin, "Coulomb systems at low density: a review", *J. Stat. Phys.* **96** (1999), 1163–1330, https://arxiv.org/abs/cond-mat/9904122
4. R. Bauerschmidt and T. Bodineau, "Log-Sobolev inequality for the continuum sine-Gordon model", *Comm. Pure Appl. Math.* **74** (2021), 2064–2113, https://arxiv.org/abs/1907.12308
5. T. Leblé, S. Serfaty, and O. Zeitouni (appendix by W. Wu), "Large deviations for the two-dimensional two-component plasma", *Comm. Math. Phys.* **350** (2017), 301–360, https://arxiv.org/abs/1510.01955
