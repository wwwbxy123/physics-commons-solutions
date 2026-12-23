# PC-2998: Commutativity of Infrared-Regulator Removal and High-Energy Regge Limits for Stripped QED Amplitudes

- **Problem:** PC-2998 — https://openrsi.foundation/openrsi-physics/#commons/p/PC-2998
- **Claim:** `partial result` (no milestones; `verification: expert`; no official checking program for this problem)

## Summary of Results

This package gives a self-contained partial resolution of PC-2998 for the Weinberg-stripped QED amplitude $\mathcal{M}_{\mathcal{E}}^{\epsilon}(s, t) = \mathcal{M}^{\epsilon}(s, t)/\mathcal{W}^{\mathrm{QED}}(s, t; \epsilon, \mathcal{E})$ of Bellazzini et al. [1] at fixed $t < 0$ and $\mathcal{E} > 0$ ($\epsilon = (d - 4)/2 > 0$). It does not settle PC-2998 unconditionally in either direction.

1. **Exact Weinberg factor and Phragmén–Lindelöf reduction (Section 2, Lemma 2.1, Theorem 2.2, Lemma 2.3):** For forward-labeled elastic channels ($Q_t = q_1 + q_3 = 0$), $F_{\mathrm{QED}}(s, t) = -A(t) - i\alpha q_1 q_2 \operatorname{sgn}(\operatorname{Im} s) - \frac{\alpha q_1 q_2 t}{\pi\nu} + O(|\nu|^{-2}\log|\nu|)$ with an explicit remainder bound, giving $\mathcal{M}_{\mathcal{E}}^\epsilon/s^2 \to 0 \iff \mathcal{M}^\epsilon/s^2 \to 0$ at fixed $\epsilon > 0$, exact $\mathcal{E}$-invariance of $\mathcal{M}_{\mathcal{E}}/s^2 \to 0$, and the detector scaling-limit corollary (when $\alpha \to 0^+$ is taken before $|s| \to \infty$). For $Q_t \neq 0$ (including backward-labeled $AB \to BA$ with $q_1 \neq q_2$), $1/|\mathcal{W}^{\mathrm{QED}}|$ strictly grows as $|s|^{+\frac{\alpha Q_t^2}{2\pi\epsilon}(\mathcal{E}/\mu)^{2\epsilon}}$, and changing $\mathcal{E}_2 \to \mathcal{E}_1$ shifts the Regge exponent by $+\frac{\alpha Q_t^2}{\pi}\log(\mathcal{E}_1/\mathcal{E}_2)$.
2. **Neutral–neutral scalars without clustering or $t$-analyticity (Section 3, Lemmas 3.1–3.2, Theorem 3.3):** Under $0 \le \rho_\ell^\epsilon \le 2$, regulated $o(s^2)$ at $t = -q^2$ and $t = 0$, and a uniformly bounded forward arc $K_\epsilon \le K\mu^{-2\epsilon}$ (any $\alpha$, no mass gap), $\mathcal{M}_0(\cdot, -q^2)$ obeys an exact twice-subtracted dispersion relation (no $c_\infty(t)s^2$ escape), sectorial decay $O(|z|^{-1/4}/\sin|\arg z|)$, vanishing pointwise arc integrals $O(R^{-n-1/4})$, and full-circle decay $O(\delta^{-2} R_0^{-1/4})$ on $(1 - \delta)$-density subsets of $[R_0, 2 R_0]$.
3. **Exact soft-emission factor and charged–neutral scalars (Section 4, Lemma 4.1, Theorem 4.2):** Using a uniform-in-$\epsilon$ Jensen lower bound on $R^\epsilon$, the CM-frame asymptotic $b_1(s, t) = -A(t)\log(s/m_*^2) + \widetilde{C}_1(t) + O(s^{-1}\log s)$, and a Bloch–Nordsieck inclusive optical-theorem bound (H-BN), we obtain smeared ($\psi \in L^2$) and pointwise-in-$t_0$ dispersive decay for $q_1 \neq 0, q_2 = 0$ when $\sigma_{\mathrm{cut}} A(t_1) < 1/2$ and $\beta + 2\sigma_{\mathrm{cut}} A(t_0) < 1$ (with $\eta > \beta/2$ in the pointwise case, where $\sigma_{\mathrm{cut}} = 2\kappa + 1$ in the CM frame and $2\kappa_1$ in the particle-1 rest frame).
4. **All $Q_t = 0$ scalar channels, including $q_1 q_2 \neq 0$ (Section 5, Lemmas 5.1–5.2, Proposition 5.3, Theorem 5.4):** Combining a mass-gap-free KLM-type bound (requiring no analyticity across $t = 0$) with a wavepacket-dressed Faddeev–Kulish contraction (exact isometry, coherent-state and Coulomb-phase cancellation, and IR-finite recoil bound in Proposition 5.3) and an explicit soft-remainder hypothesis (H-soft), we prove full-circle $\lim_{|s|\to\infty} \mathcal{M}_{\mathcal{E}}(s, t_0)/s^2 = 0$ under local $t$-analyticity on $D(t_0, r_0 (m_*^2/s)^\gamma) \subset \{\operatorname{Re} t < 0\}$ whenever $\frac{3}{2}(\beta + \gamma) + (2\kappa + 1) A(t_0) < 1$ (both in a uniform-in-$\epsilon$ branch without UHP subexponentiality and in a strictly $d = 4$ branch with UHP subexponentiality $\gamma_s < 1$), plus a large-$\ell$ clustering variant ($\nu > 3/2$), a clustering-free $C_c^2$ smeared variant ($(2\kappa + 1) A(t_1) < 1$), and a strictly $d = 4$ Stueckelberg photon-mass corollary ($\frac{3}{2}(\beta + \gamma) + 2\kappa_\gamma A(t_0) < 1$, with no $m_\gamma^{-3/2}$ blow-up).
5. **Explicit checks, obstructions, and sharpness (Section 6, Propositions 6.1–6.4):** Uniform-in-$\epsilon$ commutativity for the exact $d = 4 + 2\epsilon$ QED leading eikonal Hankel integral (restoring the phase $(4\pi e^{\gamma_E})^{-i\eta}$) and for the exact $d = 4 + 2\epsilon$ IR-singular massive scalar QED box plus crossed box (plus $O(|s|)$ scaling of [1, Eq. (C.1)]); the $Q_t \neq 0$ $\mathcal{E}$-shift and LLA $W^+$-Reggeization obstruction ($j_{\mathrm{eff}}(\epsilon) < 2$ on $(0, 1)$ and $j_{\mathrm{eff}}(0^+) = 2$ at $\mathcal{E} = \mathcal{E}_c$, $\mu \ge \mu_*$; not a QFT counterexample); absorptive-unitarity sharpness examples for Theorem 3.3 ($t = 0$ escape of mass and $d = 4$ real-axis narrow spikes; not QFT amplitudes); and the contrast with 4D gravity.

## Files

- `proof.md` — Complete, self-contained statements, proofs, open-gap discussion, and references.
- `verify.py` — Standalone offline verification script (Python stdlib `sys`/`fractions`, SymPy, and `python-flint` 200-bit `arb`/`acb` ball arithmetic; zero floating-point literals, zero `assert` statements, 3,473 checks via `require()`).
- `check_output.txt` — Exact captured stdout of `verify.py` (byte-identical under `-W error -I -B` and `-W error -I -B -O`).
- `log.md` — Timestamped (UTC) work log covering prior-art searches, source checks, abandoned attempts, and verification runs.
- `issue_draft.md` — Draft Physics Commons solution issue (with placeholders for public submission fields and unchecked consent boxes).
- `README.md` — This file.

## Reproduction

Requires Python 3.10+ (tested on Python 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0). No network access is used. From a directory containing `verify.py`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python -W error -I -B verify.py > out_ib.txt
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python -W error -I -B -O verify.py > out_ibo.txt
cmp out_ib.txt out_ibo.txt && cmp out_ib.txt check_output.txt
```

Expected final line: `ALL 3473 CHECKS PASSED.`

## Sources Used

- [1] B. Bellazzini et al., *Positivity with long-range interactions*, JHEP 07 (2026) 235 (landing page inspected; `arXiv:2512.13780v2` and post-publication `v3` full LaTeX/PDF opened): https://arxiv.org/abs/2512.13780 and https://doi.org/10.1007/JHEP07(2026)235
- [2] K. Häring and A. Zhiboedov, *Gravitational Regge bounds*, SciPost Phys. 16, 034 (2024) (`arXiv:2202.08280v2` LaTeX opened): https://arxiv.org/abs/2202.08280 and https://doi.org/10.21468/SciPostPhys.16.1.034
- [3] L. Lippstreu, *Analytic properties of infrared-finite amplitudes in theories with long-range forces*, JHEP 12 (2026) 072 (`arXiv:2505.04702` abstract and INSPIRE/Crossref records only): https://arxiv.org/abs/2505.04702 and https://doi.org/10.1007/JHEP12(2026)072
- [4] S. Weinberg, Phys. Rev. 140 (1965) B516–B524 (INSPIRE record only): https://doi.org/10.1103/PhysRev.140.B516
- [5] T. Kinoshita, J. J. Loeffel, and A. Martin, Phys. Rev. 135 (1964) B1464–B1482 (INSPIRE record/abstract only): https://doi.org/10.1103/PhysRev.135.B1464
- [6] P. P. Kulish and L. D. Faddeev, Theor. Math. Phys. 4 (1970) 745–757 (INSPIRE/Crossref records only): https://doi.org/10.1007/BF01066485
- [7] V. S. Fadin, E. A. Kuraev, and L. N. Lipatov, Phys. Lett. B 60 (1975) 50–52 (INSPIRE record only): https://doi.org/10.1016/0370-2693(75)90524-9
- [8] M. T. Grisaru, H. J. Schnitzer, and H.-S. Tsao, Phys. Rev. D 8 (1973) 4498–4509 (INSPIRE/Crossref records only): https://doi.org/10.1103/PhysRevD.8.4498
