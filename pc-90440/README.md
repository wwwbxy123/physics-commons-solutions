# PC-90440: Certified Radial-Orbit Instability of the Osipkov–Merritt Plummer Sphere ($R_{\mathrm{inst}} = 1.03$)

## Result Summary

For the Osipkov–Merritt Plummer sphere ($G = M = b = 1$) in the strictly monotone regime $r_a > r_* = \sqrt{13}/4 \approx 0.9014$, we give a complete, computer-assisted rigorous proof that the linearized gravitational Vlasov–Poisson system admits a purely growing, real-valued, axisymmetric quadrupole ($\ell = 2$, $m = 0$) mode $g(t) = e^{\gamma_* t}\hat g$ with $0 \ne \hat g \in X = \{g : \iint |g|^2 / F'(\mathcal{Q})\,dx\,dv < \infty\}$ supported in $\operatorname{supp} f_0$:

- **$r_a = R_{\mathrm{inst}} = 103/100 = 1.03$**: $\lambda = \gamma_* \in (1/100000,\, 1/6)$, certified via $\langle \Phi_0, M_2(10^{-5})\Phi_0\rangle_{\mathcal{H}} / \|\Phi_0\|_{\mathcal{H}}^2 \ge 1.00326 > 1$ and $\mu(1/6) < 0.93657 < 1$.
- **$r_a = 1$**: $\lambda = \gamma_* \in (1/10000,\, 1/6)$, certified via $\langle \Phi_0, M_2(10^{-4})\Phi_0\rangle_{\mathcal{H}} / \|\Phi_0\|_{\mathcal{H}}^2 \ge 1.03429 > 1$ and $\mu(1/6) < 0.93399 < 1$.

**Milestones achieved:** Milestone 1 (any certified growing mode for $r_a > r_*$) and Milestone 2 ($R_{\mathrm{inst}} \ge 0.95$).

**What is not claimed:** Monotonicity of instability in $r_a$ is not proved (instability is certified at $r_a = 1$ and $r_a = 103/100$ individually). No upper stability bound $R_{\mathrm{stab}}$ is proved in this package (Milestones 3–6 remain open).

## Method

1. **Variational reformulation without radial-basis truncation.** For real $\gamma > 0$, the Kalnajs response operator $M(\gamma) = J^*(\gamma + T)^{-1}(B_T + r_a^{-2} B_L)$ on $\mathcal{H} = \dot H^1(\mathbb{R}^3)$, restricted to the $\ell = 2, m = 0$ subspace $\mathcal{H}_{2,0}$, is proved compact, self-adjoint (via velocity reversal and the commuting orbital-plane rotation flow of $\frac{1}{2}L^2$), and operator-norm continuous in $\gamma \in (0,\infty)$. An elementary weighted Hardy inequality (ground-state representation with $u_0(r) = r^2(1+r^2)^{-5/2}$) gives $\mu(1/6) < 1$. Therefore a single smooth trial potential $\Phi_0 \in \mathcal{H}_{2,0}$ with $\langle \Phi_0, M_2(\gamma_0)\Phi_0\rangle_{\mathcal{H}} > \|\Phi_0\|_{\mathcal{H}}^2$ yields $\mu(\gamma_*) = 1$ for some $\gamma_* \in (\gamma_0, 1/6)$ by the intermediate value theorem, hence an exact eigenvalue $1$ of the full operator $M_2(\gamma_*)$ and a nonzero growing mode $\hat g \in X$ (strong in $X$, distributional on $\mathbb{R} \times \mathbb{R}^6$, and classical along every characteristic, with $U_{\hat g} \in C^1_0(\mathbb{R}^3)$ and $\Delta U_{\hat g} = 4\pi \rho_{\hat g}$ in $L^2 \cap L^6$).
2. **Trial potential.** $\Phi_0(x) = \phi(|x|) Y_{2,0}(x/|x|)$ with $\phi(r) = r^2/(9/4 + r^2)^2 + r^2/(25 + r^2)^2$ and exact norm $\|\Phi_0\|_{\mathcal{H}}^2 = 3116777377/160398576000$.
3. **Singularity-free Plummer orbit parametrization and validated quadrature.** Writing $s = \sqrt{1+r^2}$ and parametrizing orbits by pericentre/apocentre $1 < s_- < s_+$ factors $v_r^2$ exactly with no root-finding and isolates the $L \to 0$ precession $\Delta\psi - \pi = 2\sqrt{(s_--1)(s_+-1)}\int_0^\pi G(s(\theta))\,d\theta$ with no $0/0$ cancellation. All radial resonance numbers $n_1 \in \mathbb{Z}$ are controlled via Parseval's identity, the core ($s_+ \le 11/10$) is proved termwise nonnegative, and the outer tail ($s_+ > 150$) is bounded analytically. The remaining 2D+1D integral is enclosed in `verify.py` using 6th-order Taylor integration in $\theta$ and 2-/3-point Gauss–Legendre quadrature in $(p, y)$ with Hermite-remainder bounds evaluated by `python-flint` (`arb`, `arb_series`, `fmpq`).

## Files

- `proof.md` — complete, self-contained proof.
- `verify.py` — standalone offline verifier (uses only `python-flint`; zero floating-point literals, zero `assert` statements, no external data files).
- `check_output.txt` — exact stdout captured from running `verify.py` in a clean directory (verified byte-identical under `-I -B` and `-I -B -O`).
- `log.md` — timestamped UTC work log.
- `issue_draft.md` — draft Physics Commons solution issue.

## Reproduction

Requires Python 3 (tested with Python 3.13.18) and `python-flint` (tested with 0.9.0). No network access or external files are needed. From this directory (or a clean copy containing `verify.py`), run:

```bash
python -I -B verify.py
```

Expected runtime is roughly 3 minutes on a single CPU core (both `r_a = 103/100` and `r_a = 1`). The output should match `check_output.txt` and exit with status 0.

## Sources

- M. S. Petersen, M. Roule, J.-B. Fouvry, C. Pichon, and K. Tep, *Predicting the linear response of self-gravitating stellar spheres and discs with LinearResponse.jl*, arXiv:2311.10630v1 (2023), https://arxiv.org/abs/2311.10630 (DOI: 10.48550/arXiv.2311.10630).
- G. Rein, *Stability and instability results for equilibria of a (relativistic) self-gravitating collisionless gas -- A review*, Class. Quantum Gravity 40, 193001 (2023), https://arxiv.org/abs/2305.02098 (DOI: 10.1088/1361-6382/acf436).
- Physics Commons, problem PC-90440 (proposal issue #3499), https://openrsi.foundation/openrsi-physics/#commons/p/PC-90440 and https://github.com/OpenRSI-Foundation/physics-commons/issues/3499.
