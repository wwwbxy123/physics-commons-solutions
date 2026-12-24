# PC-13662: Persistence of passive-scalar phase mixing near Couette flow

- **Problem:** PC-13662 (`PC-013662`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-13662 (originating in Elgindi [1, Question 4.8, p. 10]).
- **Claim:** `negative result` (no universal $L^\infty_t H^1_x$ smallness threshold exists for smooth prescribed divergence-free velocities $u \in C^\infty(M \times \mathbb{R}; \mathbb{R}^2)$ tangent to $\partial M$).
- **Official checker:** None (`verification: expert`).

## Summary of results

Let $L > 0$ be any horizontal period (including $L = 1$ and $L = 2\pi$), $M := (\mathbb{R}/L\mathbb{Z}) \times [0, 1]$, and $u_*(x, y) := (y, 0)$. All proofs in `proof.md` are self-contained and use no unrefereed preprints or unopened sources as premises.

- **Theorem 1.1 (Smooth counterexample, $C^\infty(M \times \mathbb{R})$):** For every $L > 0$, $\varepsilon > 0$, and function $\mu : [0, \infty) \to (0, \infty)$ with $\lim_{\tau \to +\infty} \mu(\tau) = +\infty$, there exists a divergence-free $u \in C^\infty(M \times \mathbb{R}; \mathbb{R}^2)$ equal to $u_*$ near $\partial M$ on every bounded time interval (with $\int_M u_1 \, dz = L/2$) such that $\|u - u_*\|_{C^1_b(M \times \mathbb{R})} < \varepsilon$, $\sup_{t \in \mathbb{R}} \|u(\cdot, t) - u_*\|_{W^{1,p}(M)} < \varepsilon$ for all $1 \le p < \infty$ (in particular in $H^1(M)$, including the componentwise-sum and normalized-measure $H^1$ norms), and $\|u(\cdot, t) - u_*\|_{C^k(M)} \le C_k + \mu(|t|)$ for every $k \ge 2$, while every $\theta_0 \in L^p(M)$ ($1 \le p < \infty$, real- or complex-valued) has a unique weak transport solution $\theta(\cdot, t) = \theta_0 \circ \Phi_t^{-1}$ whose full orbit $\{\theta(\cdot, t) : t \in \mathbb{R}\}$ (and likewise $\{\theta_0 \circ \Phi_t : t \in \mathbb{R}\}$) is relatively compact in strong $L^p(M)$. Meanwhile, $\widetilde{\Phi}_t(x, 1) - \widetilde{\Phi}_t(x, 0) = (t, 1)$, $\sup_M |\nabla \widetilde{\Phi}_t|_F \ge |t|$, and $\int_M (y - \frac{1}{2}) u_1 \, dz \ge \frac{11}{240} L$.
- **Theorem 1.2 (Strictly $1$-periodic $C^1_b$ counterexample):** Omitting the time-activation ramps gives a strictly $1$-periodic divergence-free $\bar{u} \in C^1(M \times \mathbb{R}; \mathbb{R}^2)$ with $\|\bar{u} - u_*\|_X \le \frac{\min(\varepsilon, 1)}{20 \max(1, L)} < \varepsilon$ whose time-$1$ map $\bar{\Phi}_1$ is an area-preserving $C^1$ monotone twist diffeomorphism ($\partial_y (\widetilde{\bar{\Phi}}_1)_1 \ge \frac{3}{5}$), $\varepsilon$-close to $S_1$ in $C^1$, and periodic on a full-measure open union $\Omega = \bigsqcup_{s=1}^\infty \Omega_s \subset M^\circ$ ($\bar{\Phi}_1^{N_s}|_{\Omega_s} = \mathrm{id}_{\Omega_s}$). Every $L^p(M)$ transport orbit is a uniform limit of continuous periodic functions, and $U_{\bar{\Phi}_1} : f \mapsto f \circ \bar{\Phi}_1^{-1}$ on $L^2(M; \mathbb{C})$ admits an orthonormal basis of eigenfunctions with all eigenvalues roots of unity.
- **Theorem 1.3 (Smooth time-periodic $C^k_b$-small suppression on measure $(1 - \delta)L$):** For every $L > 0$, $k \in \mathbb{N}$, $\varepsilon > 0$, and $\delta \in (0, 1)$, there exist $T > 1$, a $T$-periodic divergence-free $u \in C^\infty(M \times \mathbb{R}; \mathbb{R}^2)$ with $\|u - u_*\|_{C^k_b(M \times \mathbb{R})} < \varepsilon$ and $\sup_t \|u(\cdot, t) - u_*\|_{H^1(M)} < \varepsilon$, and a compact set $G \subset M^\circ$ with $|G| > (1 - \delta) L$ such that $\Phi_{t + 4T}|_G = \Phi_t|_G$ for all $t \in \mathbb{R}$.
- **Proposition 1.4 (Restricted-class persistence):** (1) Any $C^1$ time-dependent shear $u = (U(y, t), 0)$ with $\sup_{t \ge 0} \|u(\cdot, t) - u_*\|_{H^1(M)} < \sqrt{13 L / 12}$ (sharp, attained by $u \equiv (\frac{1}{2}, 0)$) has a non-precompact forward $L^2(M)$ orbit for $\theta_0(x, y) = \cos(2\pi x / L)$. (2) Any $C^1$ divergence-free autonomous or traveling-wave flow $u(x, y, t) = U(x - c t, y)$ tangent to $\partial M$ with $\int_M (y - \frac{1}{2}) U_1 \, dz \neq 0$ admits a real-valued $\theta_0 \in L^2(M)$ with non-precompact forward orbit; this holds whenever $\|U - u_*\|_{L^2(M)} < \sqrt{L / 12}$ (sharp) or $\|U - u_*\|_{H^1(M)} < \sqrt{11 L / 12}$ (sufficient, not claimed sharp).

## Scope boundaries (what remains open)

- In Theorem 1.1, **no uniform-in-time bound on $\|u(\cdot, t)\|_{C^k(M)}$ for $k \ge 2$ is obtained** (only $C_k + \mu(|t|)$). The stronger variants requiring $u \in C^\infty_b(M \times \mathbb{R})$, a strictly time-periodic $C^\infty$ field with full-measure precompactness, or uniform smallness in $H^s(M)$ ($s > 1$) or $C^{1,\beta}$ ($\beta > 0$) remain open.
- Theorem 1.2 is $C^1_b$ (not $C^\infty$); Theorem 1.3 covers measure $> (1 - \delta)L$ (not full measure $L$) with $T = T(L, k, \varepsilon, \delta)$.
- The velocities in Theorems 1.1--1.3 are prescribed divergence-free fields and do not solve the 2D incompressible Euler equation.
- In Proposition 1.4(2), the $H^1$ threshold $\sqrt{11 L / 12}$ is not claimed sharp.

## Method

An elongated $q$-resonant cat's-eye perturbation of vertical scale $r'$ and amplitude $\alpha$ centered at a Farey frequency $b = p / (q P)$ costs $O(\alpha^2)$ in $C^1_b$ while trapping relative area $\Theta(\alpha)$ in exact isochronous harmonic-oscillator ellipses and foliating the complement (modulo measure zero) into smooth invariant action-angle annuli. Taking Farey order $Q \to \infty$ with $r \sim Q^{-2}$ sends both $r$ and $q r \sim Q^{-1}$ to $0$, decoupling the chain rule so only $G = \sup |\nabla_z I|$ and $h''(I)$ accumulate, with area-averaged logarithmic distortion $O(\alpha)$ outside a $10 \alpha$ separatrix buffer. Iterating $M_* = \lfloor (44\alpha)^{-1} \rfloor$ generations captures a fixed fraction $\kappa = 10^{-6}$ of any quadratic annulus at $C^1_b$ cost $O(\alpha)$ (Proposition 4.1). Handling small $|h''|$ by direct flattening to a rational slope gives fraction $\kappa_0 = \frac{3}{8} \times 10^{-6}$ on any smooth periodic shear annulus (Proposition 4.2). A geometric outer exhaustion yields $1$-periodic smooth increments $w_s$ with $\sum_s \|w_s\|_X < \varepsilon$: summing $w_s$ directly proves Theorem 1.2, and multiplying by smooth ramps $\sigma_s(t) = \rho(|t| - T_s)$ proves Theorem 1.1. Theorem 1.3 conjugates a unit-duration smoothed elliptic sawtooth kick by $S_t$ over a large period $T$.

## Package contents

- `proof.md` -- complete, self-contained proof, including the per-theorem prior-art comparison table (Section 1.4) and references.
- `verify.py` -- standalone offline auxiliary verifier (exact `fractions.Fraction`, `sympy`, and 128-bit `python-flint` `arb`/`fmpq`; 228 checks; not an official checker).
- `check_output.txt` -- exact captured stdout of `verify.py` (228 checks passed; 0 bytes stderr).
- `log.md` -- UTC-timestamped work log of literature searches, proof attempts, checks, and verification runs.
- `issue_draft.md` -- submission issue draft with identity/materials/tools/trajectory placeholders and unchecked consent boxes.
- `README.md` -- this file.

## Sources used (directly opened PDFs)

1. Tarek M. Elgindi, *Dynamics of Ideal Fluid Flows*, *Proceedings of the International Congress of Mathematicians 2026 - Volume 5: Invited Lectures (Sections 9--11)*, pp. 285--306 (2026), DOI `10.1137/25m1807137`, arXiv:2511.16254v2 (https://arxiv.org/abs/2511.16254v2).
2. Theodore D. Drivas, Tarek M. Elgindi, and In-Jee Jeong, *Twisting in Hamiltonian flows and perfect fluids*, *Inventiones mathematicae* 238(1), 331--370 (2024), DOI `10.1007/s00222-024-01285-x`, arXiv:2305.09582v3 (https://arxiv.org/abs/2305.09582v3; Appendix A is an unrefereed revision, not used as a premise).
3. Zhiwu Lin and Chongchun Zeng, *Inviscid Dynamical Structures Near Couette Flow*, *Archive for Rational Mechanics and Analysis* 200(3), 1075--1097 (2011), DOI `10.1007/s00205-010-0384-9`, arXiv:1004.5149v1 (https://arxiv.org/abs/1004.5149v1).
4. A. Avila, S. Crovisier, and A. Wilkinson, *Diffeomorphisms with positive metric entropy*, *Publications Mathématiques de l'IHÉS* 124, 319--347 (2016), DOI `10.1007/s10240-016-0086-4`, arXiv:1408.4252v5 (https://arxiv.org/abs/1408.4252v5).

Two additional unopened classics are cited in `proof.md` strictly for context via Crossref-verified metadata (not used as premises): Floris Takens (1971), DOI `10.1016/s1385-7258(71)80045-8`, and Peter Ashwin (1997), DOI `10.1016/s0375-9601(97)00455-6`.

## Reproduction

Requires Python 3.13 (tested with 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0). From the directory containing `verify.py` (with the Python interpreter having `sympy` and `python-flint` installed):

```sh
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONHASHSEED=11 python3 -W error -B -s -P verify.py > out.txt
cmp out.txt check_output.txt
```

(If `python3` lives in a virtual environment, invoke that interpreter directly in place of `python3`.)
