# PC-7548: Complete Positivity After Renormalization in Postquantum Classical Gravity

- **Problem:** PC-7548 (PC-007548) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-7548
- **Claim:** `negative result`
- **Official checking program:** none (`verification: expert`)

## Summary of Result

For the four-dimensional non-degenerate ($\alpha \neq 0$; note $\alpha < 0$ is already excluded at the free level on $[0, T]$ by $\mathcal{L}_T < 0$, Eq. (1.8), and on $\mathbb{R}^{1,3}$ by Theorem 1(2)) pure-gravity sector of the Oppenheim–Weller-Davies (OWD) quadratic-curvature path integral around flat Minkowski spacetime, we prove that **no** single pole prescription simultaneously admits perturbative renormalization of ultraviolet divergences and a completely positive (positive, probability-preserving) renormalized transition law. The result consists of five self-contained theorems (with zero load-bearing reliance on unrefereed preprints), keeping stationary vs. finite-time $[0, T]$, single-field Onsager–Machlup (OM) vs. causal MSRJD, and covariant vs. timelike-restricted vs. preferred-frame diffusion kernels strictly separated:

1. **Theorem 1 (Stationary no-go):** No distribution $G \in \mathcal{D}'(\mathbb{R}^d)$ ($d \ge 2$) solving $P(-\Box) G = \delta$ for a real polynomial $P$ with a real root is conditionally of positive type of any finite order. This extends to gauge-invariant TT observables ($d \ge 4$, all gauge fixings, including $\alpha = 3\beta$ and preferred-frame kernels) and the $d = 4$ scalar observable (including the $\alpha = 0, \beta \neq 0$ scalar sector). Exact $\varepsilon \to 0^+$ pinch limits for $G_{\mathrm{MF}}$ and $G_{\mathrm{RA}}$, explicit negative/non-real Schwartz witnesses for standard prescriptions, and the purely imaginary one-loop counterterms of Feynman/anti-Feynman prescriptions in $e^{-S}$ are proved.
2. **Theorem 2 (Lorentz-covariant and timelike-restricted kernels):** Every $SO^+(1, d-1)$-covariant PSD kernel ($d \ge 3$, including parity-odd and distributional) vanishes on spin-2 and spin-1 for $p^2 > 0$. Every finite-order local covariant $D_2^{-1}$ with nonzero spin-2 part makes $S_2[h]$ unbounded below on $C_c^\infty((0, T) \times \mathbb{R}^{d-1})$ for every $T > 0$ (and the unaugmented DeWitt scalar is unbounded below for free final data already at $kT = 5\pi/4$). For any nonzero timelike-restricted nonlocal PSD covariance (even gapped and compactly supported in $p^2 \in [-M_0^2, -m_0^2]$), one-loop $V_+ + V_-$ convolution at spacelike $q = (0, 0, 0, Q)$ diverges as $\Lambda^5/Q$ under a cutoff and yields indefinite, non-polynomial $I_{1212} = -I_{0101} = -2\pi M^5/15$ in dimensional regularization (for $\rho_2 \equiv 0$).
3. **Theorem 3 (Single-field OM vs. MSRJD and fixed-$\varepsilon$ $G_{\mathrm{MF}}$):** Stationary real even propagators give acausal $G_{\mathrm{sym}}$ response and violate $Z[J] = 1$ without the functional Jacobian (closed loop $-1/(32\pi)$ at timelike $q$, doubled to $-1/(16\pi)$ by the $\varepsilon^2 G_{\mathrm{MF}}$ defect). For the full 4D $(D_2^{-1})_A$ metric theory in Poisson gauge at any fixed $\varepsilon > 0$, the one-loop 1PI TT self-energy at $q = (Q, \mathbf{0})$ has the exact nonlocal $1/\delta$ pole $-\varepsilon^3/(30\pi^2 Q^2 \delta)$ (and $-\varepsilon^3/(96\pi^2 Q^2 \delta) + \varepsilon^5/(60\pi^2 Q^6 \delta)$ after subtracting a $G_{\mathrm{sym}}$-prescribed TT Jacobian).
4. **Theorem 4 (Finite-time $[0, T]$ and damped $G_{\mathrm{RA}}$ at one loop):** In the interacting 4D metric theory, the TT tadpole diverges as $-t\Lambda^3/(6\pi^2\alpha)\,\mathrm{diag}(1, 1/3, 1/3, 1/3)$ (sharp cutoff), and the one-loop $G^{(2)}$ covariance diverges as $\min(t_1, t_2)^2 \Lambda^3$ supported on the entire light cone $|\mathbf{x}_1 - \mathbf{x}_2| = |t_1 - t_2|$ (damped: $\Lambda^3/\gamma^2$ with a non-rational $\arctan$ kernel). Using an exact time-gap test operator, Agmon exponential decay of the elliptic SV modes, and a $T_0^2$-extracting weight, no local one-loop counterterm (even $(t, \mathbf{x})$-dependent and of arbitrary finite derivative order) can remove the $\Lambda^3$ divergence in the full $(D_2^{-1})_A$ metric two-point function (OM and causal MSRJD; also causal MSRJD for $(D_2^{-1})_C$, $V_i = 0$ covariant, and damped $G_{\mathrm{RA}}$ for every $\gamma > 0$). All $n \ge 1$ cumulants diverge as $T_0^n \Lambda^3$, and universal $\Lambda^3$ lower bounds hold for arbitrary (even non-causal) $[0, T]$ boundary conditions.
5. **Theorem 5 (Dimensional regularization and regulator-independent obstruction):** In dimensional regularization ($d = 4 - 2\delta$), the one-loop $T_0^2$ TT noise bubble at $q_0 = 0$ is strictly negative: $\hat K_{12,12}^{\mathrm{DR}}(0, Q) = -2143 T_0^2 Q^2 / (10080\pi\alpha^2) < 0$ (and $\hat K_{01,01}^{\mathrm{DR}}(0, Q) = -701 T_0^2 Q^2 / (3360\pi\alpha^2) < 0$). A companion two-field damped nonlinear sigma model exhibits exact two-loop $q^4/\delta$ poles. Independently of any regulator or counterterms (even nonlocal), for any family of genuine probability measures $P_\lambda$ matching the causal tree-level TT 2-, 3-, and 4-point asymptotics as $\lambda \to 0^+$, $\lim_{\lambda \to 0^+} \lambda^{-2}\mathrm{Var}_\lambda(E_\lambda[Y \mid \mathcal{F}_{T_0}]) = +\infty$, every $O(\lambda^2)$-truncated moment functional admits a negative-variance quadratic witness for every $\lambda > 0$, and in the $\sigma^2(f) = 0$ cases ($V_i = 0$ vector mode and spacelike TT mode of timelike-restricted $D_2$), $\lim_{\lambda \to 0^+} \lambda^{-2}\mathrm{Var}_\lambda(Y) = +\infty$ unconditionally.

Exact scope and outside-scope modifications (degenerate $\alpha = 0$ finite-time pure $R^2$, modified actions with finite Lorentz-violating damping or UV-smoothed $D_2$, and non-perturbative completions) are detailed in Section 7 of `proof.md`.

## Package Contents

- `proof.md` — Complete, self-contained mathematical proof and references.
- `verify.py` — Standalone offline exact symbolic verification script (Python 3 stdlib + SymPy; no user-level floating-point literals or operations, though SymPy may invoke internal constant-only numerical helpers; zero `assert` statements, zero network access).
- `check_output.txt` — Exact output of `verify.py` (476 exact checks passed; verified byte-identical across isolated, optimized, and distinct hash-seed runs).
- `log.md` — UTC-timestamped work log covering prior-art/collision checks, derivations, and verification.
- `issue_draft.md` — Draft Physics Commons solution issue (with placeholders for submission-time fields).

## Reproduction

Requires Python 3 (tested with Python 3.13.18) and SymPy (tested with SymPy 1.14.0). From a directory containing `verify.py`, run:

```bash
python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (runtime is roughly 2 minutes on a single CPU thread). Note that `verify.py` checks all algebraic, tensor, curvature, residue, asymptotic, dimensional-regularization, and cumulant identities; the distributional, PDE (Agmon), and functional-analytic arguments are proved analytically in `proof.md` and are not mechanically formalized.

## Sources Used

- J. Oppenheim and Z. Weller-Davies, *Phys. Rev. X* 16, 031007 (2026), DOI 10.1103/2rcd-dzcf, https://arxiv.org/abs/2302.07283v3 (arXiv v3 opened; publisher PDF returned HTTP 403 Cloudflare challenge and was not opened).
- A. Grudka, T. R. Morris, J. Oppenheim, A. Russo, and M. Sajjad (2024, unrefereed), https://arxiv.org/abs/2402.17844v3 (v3 opened).
- J. Oppenheim and M. Sajjad (2026, unrefereed), https://arxiv.org/abs/2605.05375v2 (v2 opened).
- J. Oppenheim and E. Panella (2025, unrefereed), https://arxiv.org/abs/2511.10738v1 (v1 opened).
- A. Salvio, *Front. Phys.* 6, 77 (2018), DOI 10.3389/fphy.2018.00077, https://arxiv.org/abs/1804.09944v2 (arXiv v2 opened; publisher PDF not opened).
