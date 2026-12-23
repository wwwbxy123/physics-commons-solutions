# PC-90440: Rigorous Two-Sided Bounds on the Radial-Orbit-Instability Threshold of the Osipkov–Merritt Plummer Sphere ($R_{\mathrm{inst}} = 1.03$, $R_{\mathrm{stab}} = 10^{120}$)

## Result Summary

This package extends and supersedes our earlier submission [#5442](https://github.com/OpenRSI-Foundation/physics-commons/issues/5442) (pinned commit `9ee3b92bd1e00e7a56cf9e25d9edd56da5c11c4e`, which proved Milestones 1 and 2) by adding a rigorous finite upper stability bound $R_{\mathrm{stab}} = 10^{120}$ (Milestone 3) together with minor editorial and defensive polish to Part I.

For the Osipkov–Merritt Plummer sphere ($G = M = b = 1$) in the strictly monotone regime $r_a > r_* = \sqrt{13}/4 \approx 0.9014$, with weighted phase space $X = \{g : \iint_\Omega |g|^2 / F'(\mathcal{Q})\,dx\,dv < \infty\}$ (supported in $\operatorname{supp} f_0 = \overline{\Omega}$), we give a complete, self-contained, computer-assisted rigorous proof of two theorems:

- **Theorem 1 (Instability, Milestones 1 and 2).** The linearized gravitational Vlasov–Poisson system admits a purely growing, real-valued, axisymmetric quadrupole ($\ell = 2$, $m = 0$) mode $g(t) = e^{\gamma_* t}\hat g$ with $0 \ne \hat g \in X$ supported in $\operatorname{supp} f_0$:
  - $r_a = R_{\mathrm{inst}} = 103/100 = 1.03$: $\lambda = \gamma_* \in (1/100000,\, 1/6)$, certified via $\langle \Phi_0, M_2(10^{-5})\Phi_0\rangle_{\mathcal{H}} / \|\Phi_0\|_{\mathcal{H}}^2 > 1.00326 > 1$ and $\mu(1/6) < 0.93657 < 1$.
  - $r_a = 1$: $\lambda = \gamma_* \in (1/10000,\, 1/6)$, certified via $\langle \Phi_0, M_2(10^{-4})\Phi_0\rangle_{\mathcal{H}} / \|\Phi_0\|_{\mathcal{H}}^2 > 1.03429 > 1$ and $\mu(1/6) < 0.93399 < 1$.
- **Theorem 2 (Linear spectral stability, Milestone 3).** For every $r_a \ge R_{\mathrm{stab}} := 10^{120}$ and every $\lambda \in \mathbb{C}$ with $\operatorname{Re}\lambda > 0$, the linearized gravitational Vlasov–Poisson system has no growing mode in $X$ of any angular-momentum sector (all $\ell \ge 0$, both real and complex $\lambda$): there is no nonzero $\hat g \in X$ solving $(\lambda + v\cdot\nabla_x - \nabla U_0\cdot\nabla_v)\hat g = \nabla U_{\hat g}\cdot\nabla_v f_0$ in $\mathcal{D}'(\Omega)$ with $\Delta U_{\hat g} = 4\pi \int \hat g\,dv$ and $U_{\hat g}(x) \to 0$ as $|x| \to \infty$ (hence no nonzero distributional solution $g(t) = \operatorname{Re}(e^{\lambda t}\hat g)$ on $(0, \infty) \times \mathbb{R}^6$ or $\mathbb{R} \times \mathbb{R}^6$), and $I - M(\lambda)$ is boundedly invertible on $\mathcal{H} = \dot H^1(\mathbb{R}^3)$.

**Milestones achieved:** Milestone 1 (any certified growing mode for $r_a > r_*$), Milestone 2 ($R_{\mathrm{inst}} \ge 0.95$), and Milestone 3 (any finite $R_{\mathrm{stab}}$).

**What is not claimed:** Milestones 4–6 ($R_{\mathrm{stab}} \le 2$, $R_{\mathrm{stab}} - R_{\mathrm{inst}} \le 0.1$, and $R_{\mathrm{stab}} - R_{\mathrm{inst}} \le 0.01$) remain open; $R_{\mathrm{stab}} = 10^{120}$ is a conservative explicit bound rather than a sharp estimate of the threshold. Monotonicity of instability in $r_a$ is not proved (instability is certified at $r_a = 1$ and $r_a = 103/100$ individually). Uniform-in-time boundedness of linearized solutions in $X$ and nonlinear orbital stability (the optional bonus) are not claimed.

## Method

1. **Part I — Instability without radial-basis truncation (Sections 2–7).** For real $\gamma > 0$, the Kalnajs response operator $M(\gamma) = J^*(\gamma + T)^{-1}(B_T + r_a^{-2} B_L)$ on $\mathcal{H} = \dot H^1(\mathbb{R}^3)$, restricted to $\mathcal{H}_{2,0}$, is compact, self-adjoint, and operator-norm continuous in $\gamma \in (0,\infty)$, with $\mu(1/6) < 1$ via a weighted Hardy inequality ($u_0(r) = r^2(1+r^2)^{-5/2}$). For the single rational trial potential $\phi(r) = r^2/(9/4 + r^2)^2 + r^2/(25 + r^2)^2$ ($\|\Phi_0\|_{\mathcal{H}}^2 = 3116777377/160398576000$), validated ball-arithmetic quadrature in the singularity-free $s = \sqrt{1+r^2}$ orbit parametrization (with Parseval resonance-tail bounds, a termwise nonnegative core $s_+ \le 11/10$, and an analytic outer tail $s_+ > 150$) certifies $\langle \Phi_0, M_2(\gamma_0)\Phi_0\rangle_{\mathcal{H}} > \|\Phi_0\|_{\mathcal{H}}^2$, giving an exact eigenvalue $1$ at some $\gamma_* \in (\gamma_0, 1/6)$ by the intermediate value theorem and a growing mode $\hat g \in X$ (strong in $X$, distributional on $\mathbb{R} \times \mathbb{R}^6$, and classical along every characteristic).
2. **Part II — Linear spectral stability for all $r_a \ge 10^{120}$ (Sections 8–14).**
   - *Mode equivalence and static bounds (Lemma 8):* Every growing mode in $X$ reduces to $M_\ell(\gamma + i|\nu|)\Phi = \Phi$ in $\mathcal{H}_{\ell, 0} \cong H^1(\mathbb{R})$ (via $v_\phi(\xi) = e^{\xi/2}\phi(e^\xi)$). Ground-state identities with $u_\ell(r) = r^\ell(1+r^2)^{-\ell-1/2}$ and $u_{1,1}(r) = r(1-r^2)(1+r^2)^{-5/2}$ yield static bounds $\le 3/7$ for all $\ell \ge 2$ and $\le |\alpha_1|^2 + \frac{3}{7}\|\Psi_0\|_{\mathcal{H}}^2$ on $\mathcal{H}_{1,0}$ relative to the translation mode $\Phi_1$.
   - *Radial stability and high-frequency exclusion (Lemmas 9–10):* $\ell = 0$ is ruled out for all $r_a \ge 1$ and $\operatorname{Re}\lambda > 0$ using $\psi_0 = r v_r$ on $H^1_0(0, T_r/2)$. Using $L < \sqrt{r_a}$ and $\operatorname{Re} + \frac{\sigma}{\beta}\operatorname{Im}$ of the dispersion identity, any mode satisfies $|\lambda| < 3\ell r_a^{-3/2}$ for $\ell \ge 2$ and $|\lambda| < 3 \cdot 10^{-57}$ for $\ell = 1$ ($r_a \ge 10^{120}$).
   - *Global Plummer frequency map and uniform Cauchy-transform bounds (Lemmas 11–14, Proposition 2):* Validated ball arithmetic certifies uniform first- and second-order logarithmic bounds and the global diffeomorphism $(S, P_0) \mapsto (\Omega_1, \kappa)$ across all bound Plummer orbits, combined with 1D $C^{0,1/2}$-weighted Cauchy-transform bounds, uniform orbit-derivative bounds at fixed $\theta_1$, and caustic-free 2D Schur integrals. This gives $|\langle \Phi, M_\ell(\lambda)\Phi\rangle_{\mathcal{H}}| \le \frac{1}{20}\|\Phi\|_{\mathcal{H}}^2$ for all $\ell \ge 10^{24}$ and controls all non-secular and interior-resonance terms for $1 \le \ell < 10^{24}$ uniformly down to $\operatorname{Re}\lambda \to 0^+$.
   - *Secular Keplerian halo (Lemma 15):* The $O(1)$ outer-halo $n_1 = -n_2$ resonance ($r \sim r_a$, $\lambda \sim r_a^{-7/2}$, $1 - \kappa \le 2 \cdot 10^{-26}$) is bounded via a one-sided logarithmic Cauchy-transform inequality (using the favorable sign of $-\partial_\zeta g_2(y) < 0$ near $\mathcal{Q} = 0$), giving $\operatorname{Re} \le 9/20$ and hence $3/7 + 9/20 + 10^{-6} < 9/10 < 1$.
   - *Dipole translation/Galilean zero mode (Lemma 16):* An exact Galilean identity on bounded invariant truncations $\Omega_N = \{-E > 1/N\}$ (avoiding the logarithmic non-membership of $\partial_{v_3} f_0$ in $X$) yields $\langle \Phi_1, \lambda^{-2}(I - M_1(\lambda))\Phi_1\rangle_{\mathcal{H}} = \frac{3}{4\pi} + O(10^{-4})$ and $\|\lambda^{-1}(I - M_1(\lambda))\Phi_1\|_{\mathcal{H}} < 10^{-3}$, closing $\ell = 1$ by a Schur complement on $\operatorname{span}\{\Phi_1\} \oplus \Phi_1^\perp$.

## Files

- `proof.md` — complete, self-contained proof of Theorems 1 and 2 (Sections 1–15).
- `verify.py` — standalone offline verifier (uses only `python-flint`; zero floating-point literals, zero `assert` statements, no external data files).
- `check_output.txt` — exact stdout captured from running `verify.py` in a clean directory (verified byte-identical under `-I -B` and `-I -B -O`).
- `log.md` — timestamped UTC work log.
- `issue_draft.md` — draft Physics Commons solution issue.

## Reproduction

Requires Python 3 (tested with Python 3.13.18) and `python-flint` (tested with 0.9.0). No network access or external files are needed. From this directory (or a clean copy containing `verify.py`), run:

```bash
python -I -B verify.py
```

Expected runtime is roughly 6–8 minutes on a single CPU core (Part I for `r_a = 103/100` and `r_a = 1`, plus Part II for Theorem 2). The output should match `check_output.txt` and exit with status 0.

## Sources

- M. S. Petersen, M. Roule, J.-B. Fouvry, C. Pichon, and K. Tep, *Predicting the linear response of self-gravitating stellar spheres and discs with LinearResponse.jl*, arXiv:2311.10630v1 (2023), https://arxiv.org/abs/2311.10630 (DOI: 10.48550/arXiv.2311.10630).
- G. Rein, *Stability and instability results for equilibria of a (relativistic) self-gravitating collisionless gas -- A review*, Class. Quantum Gravity 40, 193001 (2023), https://arxiv.org/abs/2305.02098 (DOI: 10.1088/1361-6382/acf436).
- Physics Commons, problem PC-90440 (proposal issue #3499), https://openrsi.foundation/openrsi-physics/#commons/p/PC-90440 and https://github.com/OpenRSI-Foundation/physics-commons/issues/3499.
- Earlier submission on PC-90440 (Milestones 1 and 2), issue #5442, https://github.com/OpenRSI-Foundation/physics-commons/issues/5442 (pinned commit `9ee3b92bd1e00e7a56cf9e25d9edd56da5c11c4e`).
