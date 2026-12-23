# PC-90425: Persistence of the Radial-Orbit Instability of Generalized Polytropes to Isotropy

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-90425  
Proposal issue: https://github.com/OpenRSI-Foundation/physics-commons/issues/3500

## Summary of Results

We resolve PC-90425 in full (**Milestones M1–M5**, with explicit $s_0 = 1$) for the generalized polytrope family $f_0(x, v) = C(s) L^{-s} (-E)_+$ ($q = 1$, $0 < s < 1$, units $4\pi G = 1$, $\Psi = -U_0$, $\Psi(0) = 1$, $\Psi(R) = 0$):

1. **Steady state (Theorem 1).** For every $s \in [0, 1)$, the generalized Lane–Emden equation has a unique solution with $\Psi(0) = 1$, strictly decreasing, with finite outer radius $R(s) \in (2, \infty)$. Moreover, $\nabla_v f_0 \in L^1(\mathbb{R}^6; \mathbb{R}^3)$ has no singular part on $\{L = 0\}$ or $\{E = 0\}$.
2. **Well-posedness, equivalence, and sharp function-space dichotomy (Theorem 2).**
   - For every $\alpha \in (2s, 2)$ (canonically $\alpha = s + 1$, equivalent to the weight $[C(s) L^{-s}(1 + s L^{-1})]^{-1}$, which reduces to $|\partial_E f_0|^{-1}$ at $s = 0$), the linearized Vlasov–Poisson operator $\mathcal{L}_\alpha = -T_\alpha + B_2 B_1$ is a compact perturbation of a skew-adjoint generator on $X_\alpha = L^2(\Omega_0, L^\alpha\,dx\,dv)$ and generates a $C_0$-group. Its eigenvalues with $\operatorname{Re}\lambda > 0$ coincide exactly with (i) distributional growing modes $\hat g \in L^1(\mathbb{R}^6)$ with finite-energy potential $U_{\hat g} \in \dot H^1(\mathbb{R}^3)$, and (ii) nontrivial solutions of $M(\lambda) U = U$ on $\dot H^1(\mathbb{R}^3)$ (and in the $\ell = 2$ sector, the action-angle Kalnajs dispersion relation). Every mode lies in $\bigcap_{\alpha \in (2s, 2)} X_\alpha \subset \bigcap_{1 \le p < 2/(1+s)} L^p(\mathbb{R}^6)$ and in $L^2(\Omega_0, (|\partial_E f_0| + |\partial_L f_0|)^{-1}\,dx\,dv)$, with $\rho_{\hat g} \in L^1(B_R) \cap L^{\tilde q}(B_R)$ for all $1 \le \tilde q < 6/(3+2s)$.
   - **Literal space $X$ caveat:** For every $s \in (0, 1)$ and every $\alpha \le 2s$ (in particular $\alpha = s$, the literal space $X = L^2(\Omega_0, |\partial_E f_0|^{-1}\,dx\,dv)$), neither $\nabla U \cdot \nabla_v f_0$ nor $(\lambda + T)^{-1}(\nabla U \cdot \nabla_v f_0)$ ($\operatorname{Re}\lambda > 0$) lies in $X_\alpha$ for any $U \in \dot H^1(\mathbb{R}^3)$ that is not radially symmetric a.e. on $B_R$. Combined with our self-contained proof that no radial growing mode exists for any $\operatorname{Re}\lambda > 0$, the literal space $X$ contains no growing modes for any $s \in (0, 1)$. Thus the literal space $X$ is not equivalent to the action-angle dispersion relation for $s > 0$ (the threshold $\alpha = 2s$ is sharp); this is a domain mismatch of $X$ for the singular $\partial_L f_0 \propto L^{-s-1}$ term, not a small-$s$ stability threshold.
3. **Instability for all $s \in (0, 1)$ (Theorem 3; purely analytic).** For every $s \in (0, 1)$, there exists a real, purely growing axisymmetric quadrupole ($\ell = 2, m = 0$) mode $g(t, x, v) = e^{\gamma t} \hat g(x, v)$ (spanning a 5-dimensional $\ell = 2$ eigenspace under $SO(3)$ rotations). In fact, there exist infinitely many distinct real $\ell = 2$ growth rates $\gamma_k(s) \in (0, \gamma_+(s))$ accumulating at $0$, and the maximal real $\ell = 2$ growth rate $\gamma_* = \gamma_{\max, 2}^{\mathbb{R}}(s)$ is attained in an explicit interval $(\gamma_-(s), \gamma_+(s))$. At $s = 0$, no real $\ell = 2$ growing mode exists.
4. **Certified benchmark enclosures (Corollary 4; `verify.py`).**

| $s$ | Milestone | $R(s)$ | $\gamma_* = \gamma_{\max, 2}^{\mathbb{R}}(s)$ | $\gamma_+ / \Omega_D \le$ |
|---|---|---|---|---|
| $2/3$ | M1, M2 | $[7.48828, 7.48853]$ | $(10^{-26}, 0.36874)$ | $8.1175$ |
| $1/3$ | M3 | $[6.17456, 6.17481]$ | $(10^{-46}, 0.11459)$ | $1.7638$ |
| $3/20$ | M4 | $[5.68334, 5.68360]$ | $(10^{-98}, 0.04692)$ | $0.6200$ |
| $1/10$ | — | $[5.56762, 5.56788]$ | $(10^{-145}, 0.03079)$ | $0.3918$ |
| $1/100$ | — | $[5.37524, 5.37549]$ | $(10^{-1346}, 0.00302)$ | $0.0360$ |

At $s = 0$ (isotropic consistency check), $R(0) \in [5.35522, 5.35547]$, $M_0 \le 4.3494$, $\theta(0) \le 0.5210 < 1$, and $\gamma_+(0) = 0$.

*Not claimed:* the bonus sharp $s \to 0^+$ asymptotic of $\gamma_{\max}(s)$ (e.g., $\exp(-(c + o(1))/s)$), nonlinear instability, and classification of non-radial modes with $\operatorname{Im}\lambda \neq 0$.

## Method

For real $\gamma > 0$, we study the full, untruncated $\ell = 2$ response operator $M_2(\gamma)$ on the radial $\dot H^1$ space $\mathcal{H}_2$. Factoring $M(\lambda) = B_1 (\lambda + T_\alpha)^{-1} B_2$ through $X_\alpha$ ($\alpha \in (2s, 2)$) yields compactness (Hardy + Rellich–Kondrachov), holomorphy, and decay as $\operatorname{Re}\lambda \to \infty$; velocity reversal yields self-adjointness for real $\gamma > 0$. In explicit orbital action-angle coordinates, strict concavity of $U_0(\sqrt{u})$ and strict convexity of $U_0(1/y)$ yield $\frac{1}{2} < \Omega_2/\Omega_1 \le 1 - \delta_0$ uniformly over all bound orbits, together with $\Omega_1 \ge \omega_0 > 0$ and two-sided linear precession bounds $c_1 L \le \Omega_{\mathrm{pr}}(E, L) \le c_2 L$ as $L \to 0^+$ (using $s < 1$). Consequently, the $\partial_E f_0$ term and all $n_1 \ge 0$ harmonics are nonnegative, the $n_1 \le -2$ harmonics are uniformly bounded in $\gamma > 0$ via Parseval, and the slow-precession $(n_1, n_2) = (-1, 2)$ harmonic diverges like $\gamma^{-s}$ as $\gamma \to 0^+$ on compactly supported radial bumps (and on $k$-dimensional spaces of disjointly supported bumps). A ground-state comparison with $u_1 = U_0'$ gives the explicit upper bound $\gamma_+(s)$, and Courant–Fischer continuity plus Dini's theorem yield infinitely many distinct real eigenvalues accumulating at $0$.

## Files

- `proof.md` — complete, self-contained proof of Theorems 1–3 and Corollary 4.
- `verify.py` — standalone offline verifier (Python stdlib `fractions`, `sys` plus `python-flint` 0.9.0; exact rationals and 128-bit `arb` ball arithmetic; zero float literals, zero `assert`s).
- `check_output.txt` — exact stdout of `verify.py`.
- `log.md` — timestamped work log.
- `issue_draft.md` — draft Physics Commons solution issue.

## Reproduction

There is no official checking program for PC-90425 (`verification: expert`). To reproduce `check_output.txt` offline (requires Python 3.10+ and `python-flint`, tested with Python 3.13 and `python-flint` 0.9.0; runs in ~1–2 seconds on one CPU core):

```bash
python -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (and likewise under `python -I -B -O verify.py`).

## Sources

1. E. V. Polyachenko, V. L. Polyachenko, and I. G. Shukhman, "Notes on the stability threshold for radially anisotropic polytropes," *Mon. Not. R. Astron. Soc.* 416 (2011), no. 3, 1836–1843, doi:10.1111/j.1365-2966.2011.19164.x, https://arxiv.org/abs/1104.0741.
2. P. L. Palmer and J. Papaloizou, "Instability in spherical stellar systems," *Mon. Not. R. Astron. Soc.* 224 (1987), no. 4, 1043–1053, doi:10.1093/mnras/224.4.1043, https://articles.adsabs.harvard.edu/pdf/1987MNRAS.224.1043P.
