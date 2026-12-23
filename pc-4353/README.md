# PC-4353: Sharp causality bound on diffusivity in finite-N relativistic quantum field theory

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-4353
Claim: `negative result`

## Summary of Results

As stated, the answer to PC-4353 is **no**: without an additional global bound on the finite-momentum static susceptibility $\chi(\mathbf{k})/\chi$ (or on the UV spectral weight, or a restriction to unimproved canonical currents), microcausality does not constrain $D/(c^2 \tau_\varepsilon)$ by any finite universal constant at fixed $\varepsilon \in (0, 1)$ and spatial dimension $d \ge 1$. Conversely, once $\chi(\mathbf{k})/\chi$ (or a subtracted UV spectral envelope) is bounded globally, microcausality and KMS spectral positivity yield explicit, finite-$N$-valid upper bounds that allow arbitrary infrared (IR) branch cuts and long-time tails.

1. **Theorem 1 (unconditional failure in $\mathcal{C}_{\mathrm{KMS}}^{(d)}$ with bounded $\chi(\mathbf{k})$):** For every $d \ge 1$, $\varepsilon \in (0, 1)$, and $M > 0$, there exists a real, $O(d)$-invariant, strictly microcausal, rational retarded correlator (with a full conserved, microcausal, KMS-positive-semidefinite $(d+1)\times(d+1)$ current tensor $\tilde G_R^{\mu\nu}$, smooth bounded $\chi(\mathbf{k}) \in [\chi, \Lambda \chi)$, finite static correlation length, finite $f$-sum rule, and exact late-time diffusion limit) achieving $D/(c^2 \tau_\varepsilon) \ge M$ (even on $0 < D|\mathbf{k}|^2 t \le U$ for any $U > 0$). For any baseline correlator with continuous $G_R^{(0)}(t, \mathbf{k})/|\mathbf{k}|^2$ on the diffusive window, the added perturbation is $O(|\mathbf{k}|^2 e^{-c^2 t / D})$, preserving all IR branch cuts and power-law long-time tails.
2. **Propositions 1–3 (bounded-range $\chi(\mathbf{k})$ and explicit certified witnesses):** Bounding $|\chi_{\mathrm{dyn}}(\mathbf{k}) - \chi| \le \varepsilon \chi$ on $0 < D|\mathbf{k}|^2 \le 2/\tau$ and $\chi_{\mathrm{dyn}}(\mathbf{k}) \le (1 + \varepsilon)\chi$ on $0 < |\mathbf{k}| \le K_{\max}$ for any finite $K_{\max}$ still leaves $D/(c^2 \tau_\varepsilon)$ unbounded (Proposition 1). Two explicit witnesses are certified offline in `verify.py`:
   - Proposition 2: a 66-mode rational bounded-$\chi(\mathbf{k})$ correlator with $\Lambda = 965754716971647/5000000000 \le 193150.95$ and $D/(c^2 \tau_{1/5}) \ge 2$, strictly exceeding $M_*(1/5, 1) \le 0.880012$.
   - Proposition 3: a closed-form 235-mode Gamma-polynomial correlator with $D/(c^2 \tau_{1/100}) \ge 1000$, $|\chi_{\mathrm{dyn}}(\mathbf{k})/\chi - 1| \le 1/100$ on $0 < (D|\mathbf{k}|/c)^2 \le 2000$, and $0 \le \chi_{\mathrm{dyn}}(\mathbf{k})/\chi \le 101/100$ on $0 < (D|\mathbf{k}|/c)^2 \le 10^{10}$ (while $\chi_{\mathrm{dyn}}/\chi \ge 2^{10^{13}}$ at $(D|\mathbf{k}|/c)^2 = 3 \times 10^{10}$).
3. **Theorem 2 and Proposition 4 (unitary finite-$N$ relativistic QFTs at $T > 0$):** Relative to any single unitary finite-$N$ relativistic QFT $\mathcal{T}_0$ at temperature $T > 0$ with a decoupled ordinary diffusive conserved density (with mild regularity of $G_{R,0}$ for $t > 0$), tensoring with finitely many decoupled free massive relativistic fields at temperature $T$ produces (a) a strictly local Hermitian conserved density $\tilde n$ (no additional UV subtractions) and (b) a Lorentz-covariant strictly local Hermitian conserved current $\tilde J^\mu = J_0^\mu + \partial_\nu B^{\mu\nu}$ ($B^{\mu\nu} = -B^{\nu\mu}$), both preserving the global charge, $\chi$, $D$, decoupling, and late-time diffusion limit, with $D/(c^2 \tau_\varepsilon) \ge M$. Proposition 4 shows that any purely Lorentz-invariant Källén–Lehmann response satisfies $(\partial_t \partial_s + \frac{c^2 t}{2}) h = 0$ and cannot match diffusion within $\varepsilon \le \varepsilon_{\mathrm{LI}} \in [0.017162, 0.017163]$, explaining why thermal Lorentz breaking is used in Theorem 2(b).
4. **Theorem 3, Corollary 1, and Theorem 5 (finite-$N$-valid upper bounds):** Under $\sup_{\mathbf{k}} \chi_{\mathrm{dyn}}(\mathbf{k}) \le \Lambda \chi$, the supremum $M_*(\varepsilon, \Lambda) := \sup D/(c^2 \tau_\varepsilon)$ is finite and strictly independent of $d \ge 1$. We prove an automatic $f$-sum rule $\int \omega^2\, d\mu_{\mathbf{k}} \le \Lambda \chi c^2 |\mathbf{k}|^2$, $M_*(\varepsilon, \Lambda) \le \frac{\sqrt{e}}{1 - \varepsilon}\Lambda$, a Chebyshev–Bernstein hierarchy (forcing $\Lambda \ge c_n(\varepsilon) M^{n+1}$ whenever $\varepsilon < \sigma_n / S_n$), and $\limsup_{\varepsilon \to 0^+} M_*(\varepsilon, \Lambda) \frac{\log(1/\varepsilon)}{\log\log(1/\varepsilon)} \le \frac{e}{4}$. Under an additional $O(d)$-invariant non-negative real-space Kubo relaxation kernel, $D/(c^2 \tau_\varepsilon) \le \frac{\sqrt{e}}{d(1-\varepsilon)}$ (Corollary 1). Theorem 5 extends the upper bound via time-smoothing to UV-growing and UV-divergent spectral weights, including canonical dimension-$d$ UV scaling in $d \ge 2$ for $\varepsilon < \varepsilon_{d, d-1}$ ($\varepsilon_{2,1} \in [0.353816, 0.353817]$, $\varepsilon_{3,2} \in [0.033944, 0.033945]$).
5. **Theorem 4 (exact KMS positivity of Brants's completion and lower bound):** Brants's truncated-Gaussian causal completion (arXiv:2605.21377, Eq. (27)) is strictly KMS-positive and lies in $\mathcal{C}_{\mathrm{KMS}}^{(d)}(1)$ for all $d \ge 1$, via an exact rational identity whose shifted numerator $Q(2+x, 2+y)$ has nine strictly positive integer coefficients, yielding $M_*(\varepsilon, \Lambda) \ge M_*(\varepsilon, 1) \ge \frac{1}{4 \log(9/\varepsilon)}$ for all $\varepsilon \in (0, 1)$.

## Scope and Open Sub-Questions

- Theorem 2 assumes at least one diffusive QFT $\mathcal{T}_0$ exists (with the stated $t > 0$ regularity) and uses higher-derivative improvement terms and a finite number of decoupled free fields whose order and count grow with $(\varepsilon, M)$. It does **not** settle whether a finite universal bound holds when $n = J^0$ is restricted to an unimproved canonical (dimension-$d$ UV-primary) conserved current, when $N$ is fixed, or in a CFT.
- For fixed $\Lambda \ge 1$, the exact value of $M_*(\varepsilon, \Lambda)$ remains open between the lower bound of Theorem 4 and the upper bound of Theorem 3 (a $\log\log(1/\varepsilon)$ gap as $\varepsilon \to 0^+$).

## Method

The negative results combine a Hahn–Banach / Cauchy-contour / moment-induction proof of positive-cone density for causal wave kernels away from $t = 0$ (Lemma 2), Paley–Wiener–Schwartz radial lifting to all $d \ge 1$ (Lemma 1), and (for Theorem 2(b)) free massive Proca fields coupled to averaged vacuum-normal-ordered thermal scalar derivative tensors, with connected contractions controlled by radial contour deformation, a complex-momentum Klein–Gordon dispersive bound, a KMS rectangle identity, and even-subtracted causal splitting (Lemma 3). The upper bounds combine Bernstein's inequality (proved via Riesz interpolation) with even Chebyshev interpolation (Lemma 4) and time-smoothing. The lower bound reduces $\operatorname{Re} \hat K(\omega, k)$ of Brants's Eq. (27) to an exact bivariate polynomial in $(X, Y)$. All proofs are analytic and self-contained in `proof.md`; `verify.py` verifies all symbolic polynomial identities, numerical constants, and the two explicit witnesses using only Python `int`/`fractions.Fraction` and `python-flint` (`arb`/`acb`/`fmpq`) ball arithmetic, with zero floating-point literals and zero `assert` statements.

## Files

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete, self-contained statements, proofs, certified table, scope discussion, and references.
- `verify.py` — standalone offline verifier (embeds the 66 exact rational tuples `MODES_M2` for Proposition 2; no network or filesystem I/O).
- `check_output.txt` — exact stdout captured from running `verify.py` in a clean directory (verified byte-identical under `-I -B` and `-I -B -O`).
- `log.md` — UTC-timestamped work log covering literature checks, derivations, abandoned approaches, and verification runs.
- `issue_draft.md` — draft Physics Commons solution issue (with placeholder fields and unchecked consent boxes).

## Reproduction

PC-4353 has `verification: expert` (no official checking program). To reproduce `check_output.txt` offline using Python 3.10+ (tested on Python 3.13.18) with `python-flint` 0.9.0 installed in the active environment (single core, roughly 35–40 seconds):

```sh
python3 -I -B verify.py > out.txt
cmp out.txt check_output.txt
python3 -I -B -O verify.py > out_opt.txt
cmp out.txt out_opt.txt
```

## Sources Used

1. L. V. Delacrétaz, *A Bound on Thermalization from Diffusive Fluctuations*, Nature Physics (2025), arXiv:2310.16948v2, https://arxiv.org/abs/2310.16948, DOI: 10.1038/s41567-024-02774-9.
2. R. Brants, *Causal UV completions of relativistic hydrodynamics* (2026), arXiv:2605.21377v2, https://arxiv.org/abs/2605.21377.
3. T. Hartman, S. A. Hartnoll, and R. Mahajan, *An upper bound on transport* (published as *Upper Bound on Diffusivity*), Phys. Rev. Lett. 119, 141601 (2017), arXiv:1706.00019, https://arxiv.org/abs/1706.00019, DOI: 10.1103/PhysRevLett.119.141601.
4. M. P. Heller, A. Serantes, M. Spaliński, and B. Withers, *Rigorous bounds on transport from causality*, Phys. Rev. Lett. 130, 261601 (2023), arXiv:2212.07434, https://arxiv.org/abs/2212.07434, DOI: 10.1103/PhysRevLett.130.261601.
5. M. P. Heller, A. Serantes, M. Spaliński, and B. Withers, *The Hydrohedron: Bootstrapping Relativistic Hydrodynamics*, Nat. Phys. (2024), arXiv:2305.07703, https://arxiv.org/abs/2305.07703, DOI: 10.1038/s41567-024-02635-5.
6. L. Gavassino, *The diffusion equation is compatible with special relativity*, Phys. Rev. Lett. 137, 022302 (2026), arXiv:2601.19464, https://arxiv.org/abs/2601.19464, DOI: 10.1103/rkz9-xps2.
7. L. Gavassino, *How acausal equations emerge from causal dynamics*, Phys. Lett. B 883, 141131 (2026), arXiv:2604.07031, https://arxiv.org/abs/2604.07031, DOI: 10.1016/j.physletb.2026.141131.
8. L. Hui, A. Nicolis, A. Podo, and S. Zhou, *Microcausality without Lorentz invariance*, JHEP 07 (2025) 188, arXiv:2502.04215, https://arxiv.org/abs/2502.04215, DOI: 10.1007/JHEP07(2025)188.
9. Whetstone Math, *The Full-Disc Hydrohedron: Sharp Diffusion Bounds and Sound Attenuation Near the Light Cone* (December 2026, preprint), aiXiv:2612.06933, https://aixiv.online/abs/2612.06933 (also https://hexagonmath.org/pdf/2612.03779v1).
10. M. Qi, A. Milekhin, and L. Delacrétaz, *Planckian bound on the local equilibration time* (2026), arXiv:2602.17638, https://arxiv.org/abs/2602.17638.
