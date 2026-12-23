# PC-90425: Persistence of the Radial-Orbit Instability of Generalized Polytropes to Isotropy

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-90425  
Proposal issue: https://github.com/OpenRSI-Foundation/physics-commons/issues/3500  
Extends and supersedes earlier submission: https://github.com/OpenRSI-Foundation/physics-commons/issues/5448 (pinned commit `4703c7cf3f8c6226c0b1eab29d1ee3221f20c8cb`)

## Summary of Results

We resolve PC-90425 in full (**Milestones M1–M5**, with explicit $s_0 = 1$) for the generalized polytrope family $f_0(x, v) = C(s) L^{-s} (-E)_+$ ($q = 1$, $0 < s < 1$, units $4\pi G = 1$, $\Psi = -U_0$, $\Psi(0) = 1$, $\Psi(R) = 0$), and additionally prove the sharp $s \to 0^+$ exponential growth-rate asymptotic for every real $\ell = 2$ branch (and for all $\ell = 2$ modes in a uniform low-frequency strip), correcting the undressed exponent of Polyachenko, Polyachenko, and Shukhman (2011) [1, eq. (2.20)] by the $O(1)$ isotropic static response:

1. **Steady state (Theorem 1).** For every $s \in [0, 1)$, the generalized Lane–Emden equation has a unique solution with $\Psi(0) = 1$, strictly decreasing, with finite outer radius $R(s) \in (2, \infty)$. Moreover, $\nabla_v f_0 \in L^1(\mathbb{R}^6; \mathbb{R}^3)$ has no singular part on $\{L = 0\}$ or $\{E = 0\}$.
2. **Well-posedness, equivalence, and sharp function-space dichotomy (Theorem 2).**
   - For every $\alpha \in (2s, 2)$ (canonically $\alpha = s + 1$, equivalent to the weight $[C(s) L^{-s}(1 + s L^{-1})]^{-1}$, which reduces to $|\partial_E f_0|^{-1}$ at $s = 0$), the linearized Vlasov–Poisson operator $\mathcal{L}_\alpha = -T_\alpha + B_2 B_1$ is a compact perturbation of a skew-adjoint generator on $X_\alpha = L^2(\Omega_0, L^\alpha\,dx\,dv)$ and generates a $C_0$-group. Its eigenvalues with $\operatorname{Re}\lambda > 0$ coincide exactly with (i) distributional growing modes $\hat g \in L^1(\mathbb{R}^6)$ with finite-energy potential $U_{\hat g} \in \dot H^1(\mathbb{R}^3)$, and (ii) nontrivial solutions of $M(\lambda) U = U$ on $\dot H^1(\mathbb{R}^3)$ (and in the $\ell = 2$ sector, the action-angle Kalnajs dispersion relation). Every mode lies in $\bigcap_{\alpha \in (2s, 2)} X_\alpha \subset \bigcap_{1 \le p < 2/(1+s)} L^p(\mathbb{R}^6)$ and in $L^2(\Omega_0, (|\partial_E f_0| + |\partial_L f_0|)^{-1}\,dx\,dv)$, with $\rho_{\hat g} \in L^1(B_R) \cap L^{\tilde q}(B_R)$ for all $1 \le \tilde q < 6/(3+2s)$.
   - **Literal space $X$ caveat:** For every $s \in (0, 1)$ and every $\alpha \le 2s$ (in particular $\alpha = s$, the literal space $X = L^2(\Omega_0, |\partial_E f_0|^{-1}\,dx\,dv)$), neither $\nabla U \cdot \nabla_v f_0$ nor $(\lambda + T)^{-1}(\nabla U \cdot \nabla_v f_0)$ ($\operatorname{Re}\lambda > 0$) lies in $X_\alpha$ for any $U \in \dot H^1(\mathbb{R}^3)$ that is not radially symmetric a.e. on $B_R$. Combined with our self-contained proof that no radial growing mode exists for any $\operatorname{Re}\lambda > 0$, the literal space $X$ contains no growing modes for any $s \in (0, 1)$. Thus the literal space $X$ is not equivalent to the action-angle dispersion relation for $s > 0$ (the threshold $\alpha = 2s$ is sharp); this is a domain mismatch of $X$ for the singular $\partial_L f_0 \propto L^{-s-1}$ term, not a small-$s$ stability threshold.
3. **Instability for all $s \in (0, 1)$ (Theorem 3; purely analytic).** For every $s \in (0, 1)$, there exists a real, purely growing axisymmetric quadrupole ($\ell = 2, m = 0$) mode $g(t, x, v) = e^{\gamma t} \hat g(x, v)$ (spanning a 5-dimensional $\ell = 2$ eigenspace under $SO(3)$ rotations). In fact, there exist infinitely many distinct real $\ell = 2$ growth rates $\gamma_k(s) \in (0, \gamma_+(s))$ accumulating at $0$, and the maximal real $\ell = 2$ growth rate $\gamma_* = \gamma_{\max, 2}^{\mathbb{R}}(s)$ is attained in an explicit interval $(\gamma_-(s), \gamma_+(s))$. At $s = 0$, no real $\ell = 2$ growing mode exists.
4. **Sharp $s \to 0^+$ asymptotics for $\ell = 2$ and adjacent-sector exclusions (Theorem 4; purely analytic, new relative to #5448).**
   - For every fixed $c > 0$, $M_2^{(s)}(e^{-c/s}) \to M_{2, E}^{(0)}(0) + (e^c - 1)\,\mathcal{R}_{2, 0}$ in operator norm on $\mathcal{H}_2$ as $s \to 0^+$.
   - For every $k \ge 1$, the $k$-th real $\ell = 2$ branch satisfies $\gamma_k(s) = \exp(-(c_{2, k} + o(1))/s)$ (and every root of $\mu_k^{(s)}(\gamma) = 1$ lies in $(e^{-b/s}, e^{-a/s})$ for any $0 < a < c_{2, k} < b$ and small $s$), with dressed exponent $c_{2, k} = \ln(1 + 1/\widetilde{\Lambda}_{2, k-1}) < c_{2, k}^{\mathrm{und}} = \ln(1 + 1/\Lambda_{2, k-1})$ strictly, where $\widetilde{\Lambda}_{2, k-1}$ are the eigenvalues of $\mathcal{B}_0^{-1/2} \mathcal{R}_{2, 0} \mathcal{B}_0^{-1/2}$ ($\mathcal{B}_0 = I - M_{2, E}^{(0)}(0)$) and $\Lambda_{2, k-1}$ coincide with the undressed eigenvalues $\Lambda_{k-1}$ of [1, eqs. (2.13)–(2.14)]. In particular, $\gamma_{\max, 2}^{\mathbb{R}}(s) = \exp(-(c_{2, 1} + o(1))/s)$ and $\liminf_{s \to 0^+} s \ln \gamma_{\max}(s) \ge -c_{2, 1} > -c_{2, 1}^{\mathrm{und}}$.
   - **No slow overstable $\ell = 2$ modes:** whenever $\gamma_+(s) \le \frac{9}{16}\delta_0 \omega_0$, no $\lambda = \gamma + i\omega$ with $\gamma > 0$ and $0 < |\omega| \le \delta_0 \omega_0$ satisfies $1 \in \sigma_p(M_2^{(s)}(\lambda))$; thus for all $s \in (0, s_2]$, every $\ell = 2$ growing mode with $|\operatorname{Im}\lambda| \le \omega_{\mathrm{gap}}$ is purely real. At $s = 0$, $1 \notin \sigma_p(M_2^{(0)}(\lambda))$ for all $\operatorname{Re}\lambda > 0$.
   - **No real $\ell = 1$ growing modes near isotropy:** for all $s \in [0, s_3]$ and all real $\gamma > 0$, no $U \in \ker(I - M^{(s)}(\gamma))$ has a nonzero $\ell = 1$ component.
5. **Certified benchmark enclosures (Corollary 5, formerly Corollary 4 in #5448; `verify.py` Part B).**

| $s$ | Milestone | $R(s)$ | $\gamma_* = \gamma_{\max, 2}^{\mathbb{R}}(s)$ | $\gamma_+ / \Omega_D \le$ |
|---|---|---|---|---|
| $2/3$ | M1, M2 | $[7.48828, 7.48853]$ | $(10^{-26}, 0.36874)$ | $8.1175$ |
| $1/3$ | M3 | $[6.17456, 6.17481]$ | $(10^{-46}, 0.11459)$ | $1.7638$ |
| $3/20$ | M4 | $[5.68334, 5.68360]$ | $(10^{-98}, 0.04692)$ | $0.6200$ |
| $1/10$ | — | $[5.56762, 5.56788]$ | $(10^{-145}, 0.03079)$ | $0.3918$ |
| $1/100$ | — | $[5.37524, 5.37549]$ | $(10^{-1346}, 0.00302)$ | $0.0360$ |

At $s = 0$ (isotropic consistency check), $R(0) \in [5.35522, 5.35547]$, $M_0 \le 4.3494$, $\theta(0) \le 0.5210 < 1$, and $\gamma_+(0) = 0$.

6. **Certified $s = 0$ asymptotic exponent enclosures (Corollary 6, new relative to #5448; `verify.py` Part C).**

| Case | Eigenvalue enclosure | Exponent enclosure |
|---|---|---|
| Undressed ($\Lambda_{2, 0}$, $c_{2, 1}^{\mathrm{und}}$) | $[3.73666, 3.85]$ | $[0.23090, 0.23714]$ |
| Dressed ($\widetilde{\Lambda}_{2, 0}$, $c_{2, 1}$) | $[4.45004, 5.05]$ | $[0.18067, 0.20271]$ |

Certified strict gap: $c_{2, 1}^{\mathrm{und}} - c_{2, 1} \ge 0.02819 > 0$ (compare the undressed numerical value $\Lambda_0 = 3.7851$ in [1, Table 1]).

*Not claimed:* the matching global upper bound $\limsup_{s \to 0^+} s \ln \gamma_{\max}(s) \le -c_{2, 1}$ over all $\ell$ and all $\operatorname{Re}\lambda > 0$ (specifically, ruling out faster modes for $\ell \ge 3$, where interior resonances $-n_1/n_2 \in (1/2, 1)$ can occur, for $\ell = 2$ with $|\operatorname{Im}\lambda| > \omega_{\mathrm{gap}}$, and for $\ell = 1$ with $\operatorname{Im}\lambda \neq 0$), the prefactor inside the $o(1)/s$ remainder, and nonlinear instability.

## Changes Relative to #5448

- Added Theorem 4 (Section 7): operator-norm limit (1.6), exact dressed $s \to 0^+$ asymptotics for all $\ell = 2$ branches with strict inequality $c_{2, k} < c_{2, k}^{\mathrm{und}}$, absence of slow overstable $\ell = 2$ modes (Proposition 7.4), and absence of real $\ell = 1$ growing modes near isotropy (Proposition 7.5).
- Added Corollary 6 (Section 8.3, Lemma 8.1, Table 2) and `verify.py` Part C: certified $s = 0$ Rayleigh–Ritz lower bounds and one-dimensional Barta upper bounds on $\Lambda_{2, 0}$ and $\widetilde{\Lambda}_{2, 0}$, plus negative Barta consistency checks.
- Renumbered former Corollary 4 to Corollary 5 and former Sections 7–8 to Sections 8–9; all Part B benchmark enclosures are unchanged.
- Applied minor editorial/docstring clarifications to Theorems 2(2)(i) and 3(2), Proposition 5.3 (`SO(3)`-equivariant), and `verify.py` (added exact `P_{2,0}` azimuthal-average and new Section 7 rational checks in Part A, clarified docstrings and the `gamma_-` comment).

## Method

For real $\gamma > 0$, we study the full, untruncated $\ell = 2$ response operator $M_2(\gamma)$ on the radial $\dot H^1$ space $\mathcal{H}_2$. Factoring $M(\lambda) = B_1 (\lambda + T_\alpha)^{-1} B_2$ through $X_\alpha$ ($\alpha \in (2s, 2)$) yields compactness (Hardy + Rellich–Kondrachov), holomorphy, and decay as $\operatorname{Re}\lambda \to \infty$; velocity reversal yields self-adjointness for real $\gamma > 0$. In explicit orbital action-angle coordinates, strict concavity of $U_0(\sqrt{u})$ and strict convexity of $U_0(1/y)$ yield $\frac{1}{2} < \Omega_2/\Omega_1 \le 1 - \delta_0$ uniformly over all bound orbits, together with $\Omega_1 \ge \omega_0 > 0$ and two-sided linear precession bounds $c_1 L \le \Omega_{\mathrm{pr}}(E, L) \le c_2 L$ as $L \to 0^+$ (using $s < 1$). For the $s \to 0^+$ limit, we establish uniform bounds $\Omega_{\mathrm{pr}}^{(s)}(E, L) \ge c_{\mathrm{pr}} L$ and $(\Omega_1^{(s)})^{-1} |\phi_{n_1, n_2}^{(s)}[\chi]|^2 \le C_* (E + 1)^{-1/2} \|\chi\|_{\mathcal{H}_2}^2$, substitute $L = e^{-t/s}$ in the $(-1, 2)$ harmonic, and combine dominated convergence with weak compactness in $\mathcal{H}_2^{\mathbb{R}}$ to get operator-norm convergence $M_2^{(s)}(e^{-c/s}) \to M_{2, E}^{(0)}(0) + (e^c - 1)\mathcal{R}_{2, 0}$. At $s = 0$, strict decrease of $-\mathcal{G}_0''$ on $[0, \infty)$ gives monotonicity of the divided-difference kernels $B_0, S_0, Q_0$, and the sandwich $\frac{3}{4}\mathcal{K}_0 \le M_{2, E}^{(0)}(0) \le \mathcal{K}_0$ plus a one-dimensional Barta inequality (with summation by parts) yields truncation-free certified enclosures of $\Lambda_{2, 0}$, $\widetilde{\Lambda}_{2, 0}$, $c_{2, 1}$, and $c_{2, 1}^{\mathrm{und}}$.

## Files

- `proof.md` — complete, self-contained proof of Theorems 1–4 and Corollaries 5–6.
- `verify.py` — standalone offline verifier (Python stdlib `fractions`, `sys` plus `python-flint` 0.9.0; exact rationals and 128-bit `arb` ball arithmetic; zero float literals, zero `assert`s).
- `check_output.txt` — exact stdout of `verify.py`.
- `log.md` — timestamped work log.
- `issue_draft.md` — draft Physics Commons solution issue.

## Reproduction

There is no official checking program for PC-90425 (`verification: expert`). To reproduce `check_output.txt` offline (requires Python 3.10+ and `python-flint`, tested with Python 3.13 and `python-flint` 0.9.0; runs in ~16–22 seconds on one CPU core):

```bash
python -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (and likewise under `python -I -B -O verify.py`).

## Sources

1. E. V. Polyachenko, V. L. Polyachenko, and I. G. Shukhman, "Notes on the stability threshold for radially anisotropic polytropes," *Mon. Not. R. Astron. Soc.* 416 (2011), no. 3, 1836–1843, doi:10.1111/j.1365-2966.2011.19164.x, https://arxiv.org/abs/1104.0741.
2. P. L. Palmer and J. Papaloizou, "Instability in spherical stellar systems," *Mon. Not. R. Astron. Soc.* 224 (1987), no. 4, 1043–1053, doi:10.1093/mnras/224.4.1043, https://articles.adsabs.harvard.edu/pdf/1987MNRAS.224.1043P.
