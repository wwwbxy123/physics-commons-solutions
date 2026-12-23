# PC-8276: Validity of Cubic NLS for Deep Gravity–Capillary Wave Packets

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-8276

## Summary of Results

We give a self-contained proof of the validity of the scalar cubic nonlinear Schrödinger (NLS) approximation
$$
i A_T + \frac{1}{2}\omega''(k_0) A_{XX} + \nu |A|^2 A = 0, \qquad
\nu = -\frac{\omega_0 k_0^2 (8 + \beta + 2\beta^2)}{4(1 + \beta)(1 - 2\beta)},
$$
for two-dimensional inviscid, incompressible, irrotational, infinite-depth gravity–capillary water waves ($g, \rho, \sigma, k_0 > 0$, $\beta = \sigma k_0^2 / (\rho g)$, $\omega(k) = \sqrt{g|k| + (\sigma/\rho)|k|^3}$, $\omega_0 = \omega(k_0)$, $X = \varepsilon(x - \omega'(k_0)t)$, $T = \varepsilon^2 t$) with leading surface elevation $\eta_{\mathrm{NLS}}(t, x) = \varepsilon (A(X, T) e^{i(k_0 x - \omega_0 t)} + \mathrm{c.c.})$ (under $\eta_{\mathrm{NLS}} = \varepsilon \operatorname{Re}(\widetilde{A} e^{i(k_0 x - \omega_0 t)})$, $\widetilde{A} = 2A$ replaces $\nu$ by $\nu/4$).

- **Theorem 1.1 (Triad-stable regime, $\beta \in (0, 2) \setminus \{\frac{1}{4}, \frac{1}{3}, \frac{1}{2}\}$):** For every integer $s \ge 8$, $s_A = s + 11$, $T_0, C_0, C_1 > 0$, and every NLS solution $A \in C([0, T_0]; H^{s_A}(\mathbb{R}; \mathbb{C}))$ with $\sup_T \|A\|_{H^{s_A}} \le C_0$, there is an explicit smooth well-prepared initial pair $(\eta_0^\varepsilon, \psi_0^\varepsilon) \in H^\infty \times H^\infty$ within $O(\varepsilon^{3/2})$ in $H^{s+1}$ and $O(\varepsilon^2)$ in $W^{s,\infty}$ of $(\eta_{\mathrm{NLS}}(0), \psi_{\mathrm{NLS}}(0))$ such that every initial datum in $H^{s+1} \times H^{s+1}$ within $C_1 \varepsilon^{5/2}$ of $(\eta_0^\varepsilon, \psi_0^\varepsilon)$ yields a unique Zakharov–Craig–Sulem solution $(\eta, \psi) \in C([0, T_0 \varepsilon^{-2}]; H^s \times H^s) \cap C^1([0, T_0 \varepsilon^{-2}]; H^{s-2} \times H^{s-2})$ (and classical free-boundary Euler solution $(\eta, V, p)$) obeying, uniformly on $[0, T_0 \varepsilon^{-2}]$,
  - $\|\eta - \eta_{\mathrm{NLS}}\|_{H^s} + \|\partial_x(\psi - \psi_{\mathrm{NLS}})\|_{H^{s-1}} + \|V|_{\Gamma_t} - V_{\mathrm{NLS}}\|_{H^{s-1}} \le C \varepsilon^{3/2}$,
  - $\|\eta - \eta_{\mathrm{NLS}}\|_{W^{s-1,\infty}} + \|\psi - \psi_{\mathrm{NLS}}\|_{W^{s-1,\infty}} + \|V|_{\Gamma_t} - V_{\mathrm{NLS}}\|_{W^{s-2,\infty}} \le C \varepsilon^2$.
  The zero-dispersion value $\beta_0 = \frac{2}{\sqrt{3}} - 1$ is included.
- **Theorem 1.2 (Subharmonic-decay regime, $\beta \ge 2$):** All conclusions of Theorem 1.1 hold verbatim under the additional spatial-localization bound $\sup_{T \in [0, T_0]} \|(1 + X^2) A(\cdot, T)\|_{L^\infty} \le C_0$.
- **Proposition 1.3 (Resonances and coupling non-degeneracy):** Exact classification of harmonic resonances ($\beta = 1/j$), the sum three-wave resonance $\kappa_*(\beta) \in (1, 2 + \beta^{-1})$ (present for every $\beta > 0$, with $K_1(\kappa_*, 1) > 0$ and elliptic triad eigenvalues), and the subharmonic decay resonance (absent for $\beta \in (0, 2)$, present for $\beta \ge 2$ with $K_2(x_*, 1) > 0$, hyperbolic triad eigenvalues, $0 < \kappa_* - 1 < x_* \le 1 - x_* < 1 < \kappa_*$, and $\omega_\beta'(x_*) \le \omega_\beta'(1 - x_*) < \omega_\beta'(1)$), plus the simple pole of $\nu$ and nonzero resonant second-harmonic forcing at $\beta = \frac{1}{2}$.
- **Lemma 1.4 (Persistence of localization):** If $A \in C([0, T_0]; H^4)$ solves NLS and $(1 + X^2) A(\cdot, 0) \in H^2$, then $\sup_T \|(1 + X^2) A\|_{H^1} < \infty$; for $\beta > \frac{1}{2}$, the bright-soliton family satisfies both assumptions of Theorem 1.2.

### Scope and Open Cases

- At $\beta = \frac{1}{2}$, the scalar NLS coefficient $\nu$ has a simple pole (Wilton-ripple resonance). The two isolated higher-harmonic points $\beta \in \{\frac{1}{3}, \frac{1}{4}\}$ are excluded to invert the $j = 3, 4$ operators in the quartic-order ansatz and are left open (failure is not claimed).
- For $\beta \ge 2$, validity without a spatial decay condition on $A$ is left open.
- Constants $\varepsilon_0, C$ depend on fixed $\beta > 0$; uniformity as $\beta \to 0^+$ or $\beta \to \infty$ (or near $\{\frac{1}{4}, \frac{1}{3}, \frac{1}{2}\}$, or $\beta \to 2^-$ in Theorem 1.1) is not claimed.
- Initial data are well-prepared within $O(\varepsilon^{5/2})$ of $(\eta_0^\varepsilon, \psi_0^\varepsilon)$ in $H^{s+1} \times H^{s+1}$.

## Method

1. **Holomorphic formulation and weighted Wiener algebra (Section 2):** Exact conformal equivalence between the Euler/Zakharov–Craig–Sulem system and the lower-half-plane holomorphic system $(W, Q)$, together with elementary Wiener-algebra, Szegő derivative-shift, and binomial-series bounds.
2. **Quartic-order approximate solution (Section 4):** Frequency-truncated multiscale expansion through $O(\varepsilon^4)$ with $O(\varepsilon^{9/2})$ residual in $H^N$, avoiding $\partial_X^{-1}$ on the $O(\varepsilon^4)$ zero mode via an exact mass-conservation identity and the cancellation $\mathcal{M}_{2,0} \equiv 0$.
3. **Low-frequency modified energy (Section 5):** An algebraic proxy $(\eta_*, \psi_*)$ reduces the holomorphic system to the exact quadratic Zakharov system modulo $O(\varepsilon^2)$ remainders via Tricomi's identity. A flat canonical wave-action weight eliminates the sum resonance $\kappa_*(\ell)$ identically for all $\beta > 0$, while the Zakharov null structure cancels the $|k|^{1/2}$ denominator vanishing at $k = 0, \ell$. For $\beta \ge 2$, a slow exponential weight $\Lambda = \exp(\mu_d \arctan(\varepsilon(\alpha - c_g t)))$ exploits $\omega'(k) \le c_g - \gamma$ on the decay band to damp the resonant $K_2$ coupling.
4. **High-frequency quasilinear modified energy (Section 6):** At order $n = s + 1 \ge 9$, a gravity–capillary quasilinear energy $E_1 + E_2 + E_3$ (with $p_n = \frac{1}{2} - n$, $q_n = 2 - n$, $c_1 = 4n - 3$, $c_2 = \frac{8n-2}{3}$, $c_{3a} = -\frac{26n-29}{9}$, $c_{3b} = \frac{8n-2}{9\beta}$) removes derivative loss and lowers the same-branch cubic symbol to $O(k^{-1})$, so a bounded normal-form correction $\widetilde{\mathcal{J}}$ with symbol $O(k^{-3/2})$ cancels all remaining $O(\varepsilon)$ cubic terms without commutators.
5. **Existence, uniqueness, and reconstruction (Section 7):** Self-contained fourth-order parabolic regularization ($-\mu \partial_\alpha^4$, $0 < \mu \le \varepsilon^{10}$), bootstrap with error $O(\varepsilon^{5/2}) \le \varepsilon^2$, vanishing-viscosity limit, uniqueness in $C([0, T_0 \varepsilon^{-2}]; H^s \times H^s)$ using $E_1^{(4)}$, and pullback to Eulerian $(\eta, \psi, V|_{\Gamma_t})$.

## Files

- `proof.md` — Complete, self-contained proof and references.
- `verify.py` — Standalone offline exact symbolic and rational verifier (Python standard library and SymPy only; no floating-point arithmetic, no `assert` statements).
- `check_output.txt` — Exact stdout of `verify.py` from a clean-directory run (note: PC-8276 has no official checking program; this is our own standalone algebraic verifier).
- `log.md` — Timestamped work log (prior-art searches, derivations, failed attempts, fixes, and verification).
- `issue_draft.md` — Draft solution issue for `OpenRSI-Foundation/physics-commons` (with placeholders pending submission).
- `README.md` — This file.

## Sources

- [1] W.-P. Düll (2018; online 2017), https://arxiv.org/abs/1612.06242 | https://doi.org/10.1365/s13291-017-0173-6
- [2] W.-P. Düll (2021; online 2020), https://arxiv.org/abs/1907.03014 | https://doi.org/10.1007/s00205-020-01586-4
- [3] N. Totz and S. Wu (2012), https://arxiv.org/abs/1101.0545 | https://doi.org/10.1007/s00220-012-1422-2
- [4] N. Totz (2015), https://arxiv.org/abs/1309.5995 | https://doi.org/10.1007/s00220-014-2259-7
- [5] W.-P. Düll, G. Schneider, and C. E. Wayne (2016; online 2015), https://doi.org/10.1007/s00205-015-0937-z
- [6] M. Ifrim and D. Tataru (2017), https://arxiv.org/abs/1406.5471 | https://doi.org/10.1007/s00205-017-1126-z
- [7] M. Ifrim and D. Tataru (2019), https://arxiv.org/abs/1809.05060 | https://doi.org/10.1007/s11425-018-9501-y
- [8] T. Alazard, N. Burq, and C. Zuily (2011), https://arxiv.org/abs/0906.4406 | https://doi.org/10.1215/00127094-1345653

## Reproduction

Requires Python 3.10+ and SymPy (tested with Python 3.13.18 and SymPy 1.14.0). From a clean directory containing `verify.py`:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
```

Both commands exit with status 0 and produce output identical to `check_output.txt`.
