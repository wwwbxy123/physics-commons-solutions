# PC-3979: Global Prandtl Evolution Near the Error-Function Layer at Fixed Nonzero Outer Speed

- **Problem:** PC-3979 (PC-003979), https://openrsi.foundation/openrsi-physics/#commons/p/PC-3979
- **Claim:** Full solution (affirmative: global existence and uniqueness; no finite-time breakdown for sufficiently small $N(g_0)$).
- **Milestones:** None listed for this problem (Founding Collection, `verification: expert`; no official checking program).

## Summary of Result

For every fixed outer speed $\kappa > 0$ and tangential analyticity radius $\tau > 0$, we prove (Theorem 1.3 in `proof.md`) that with
$$\sigma = \frac{1}{120}, \qquad \varepsilon_0(\kappa, \tau) = \frac{10^{-7}\,\tau^{3/2}}{1 + \log_+(\tau/\kappa)} > 0,$$
every real-valued compatible initial datum $u_0(x, y) = \kappa \operatorname{erf}(y/2) + f_0(x, y)$ on $\mathbb{H} = \mathbb{R} \times (0, \infty)$ whose good unknown $g_0 = \partial_y f_0 + \frac{y}{2} f_0$ obeys $N(g_0) \le \varepsilon_0(\kappa, \tau)$ (with no monotonicity, zero-mean, $L^1_x$, or stronger $y$-weight assumption) yields a unique global solution $(u, v) = (\kappa \phi + f, v)$ of the 2D Prandtl equations on $[0, \infty) \times \mathbb{H}$.

- The solution retains the full Gaussian weight $\theta_{1/2}(t, y) = \exp(y^2/(8(1+t)))$ (hence also every $\theta_\alpha$ with $\alpha \in (0, 1/2]$) and stays real-analytic in $x$ with radius uniformly bounded below by $\frac{5}{4}\tau$ for all $t \ge 0$ (and $g(t) \in X_{\tau, 1/2}(t)$ with $\|g(t)\|_{X_{\tau, 1/2}(t)} = O((1+t)^{-5/4})$ and $\|f(t)\|_{L^\infty(\mathbb{H})} = O((1+t)^{-1-\sigma})$).
- The perturbation $f$ lies in the weighted $H^2_y$ space $\mathcal{H}_{m_0, 2, 1/(2(1+t))}$ in $L^2_{\mathrm{loc}}([0, \infty))$ and, by parabolic smoothing, at every $t > 0$ (in fact weighted $H^3_y$, making $(u, v)$ a classical pointwise solution on $(0, \infty) \times \mathbb{R} \times [0, \infty)$). Whenever $g_0 \in \mathcal{H}_{m_0, 1, \alpha}$ for some $\alpha \in (0, 1/2]$ (with no extra smallness), $g \in L^\infty([0, T]; \mathcal{H}_{m_0, 1, \alpha/(1+t)})$ and $f \in L^\infty([0, T]; \mathcal{H}_{m_0, 2, \alpha/(1+t)})$ for every $T > 0$.
- Uniqueness holds unconditionally (without smallness on the competing solution) on every $[0, T)$ among all weak solutions of the $g$-equation and distributional solutions of the Prandtl system having $\tilde g \in L^\infty(0, T; X_{\rho_0, \alpha}(t))$ and $\tilde g \in L^2(0, T; \mathcal{H}_{0, 1, \alpha/(1+t)})$ (equivalently $\tilde f \in L^2(0, T; \mathcal{H}_{0, 2, \alpha/(1+t)})$) for any $\alpha \in (0, 1/2]$ and $\rho_0 > 0$.

## Method

Passing to similarity variables $s = \log(1+t)$ and $z = y/\sqrt{1+t}$ transforms Ignatova and Vicol's good-unknown equation into $\partial_s h + H h + \kappa e^s \Phi(z) \partial_x h = B(h, \partial_x h)$ with Neumann boundary condition $\partial_z h|_{z=0} = 0$, where $H = -\partial_z^2 + \frac{z^2}{16} - \frac{1}{4}$ has discrete even-Hermite spectrum $\{0, 1, 2, \dots\}$ and simple ground state $\psi_0(z) = \pi^{-1/4} e^{-z^2/8}$. A rank-two $L^2$-hypocoercive cross term coupling $\psi_0$ and $\psi_2$ (using the exact matrix element $\langle \Phi \psi_0, \psi_2 \rangle = (\pi\sqrt{2})^{-1}$) yields uniform damping $2\sigma \frac{\mu^2}{1+\mu^2}$ for $\mu = \kappa k e^s \in \mathbb{R}$, propagating the growing Fourier weight $(1 + \kappa^2 k^2 e^{2s})^{\sigma/2}$ with $\sigma = 1/120$. Because $x \in \mathbb{R}$ and $|k|^{-2\sigma}$ is integrable near $k = 0$, the $L^2_k \to L^1_k$ factor in a two-region analytic Fourier convolution estimate decays as $O((\kappa e^s)^{-\sigma}) \in L^1(0, \infty) \cap L^2(0, \infty)$, making the total loss of analyticity radius integrable over all $s \ge 0$. Existence is constructed directly via a Fourier-in-$x$, even-Hermite-in-$z$ Galerkin ODE (Picard–Lindelöf) and strong Cauchy convergence in $M$ and $K$; smoothing and uniqueness follow from elementary Hermite-mode energy estimates.

## Contents

- `proof.md` — complete, self-contained proof of Theorem 1.3.
- `verify.py` — standalone offline exact-arithmetic verifier (Python 3 standard library only, `fractions.Fraction`, zero floats) checking all explicit constant inequalities, exact algebraic/differential identities over $\mathbb{Q}$, exact Hermite and error-function integrals, and certified rational-interval $\mathrm{LDL}^*$ positivity of the finite-dimensional Galerkin hypocoercive matrix (plus negative consistency checks). It complements, and does not replace, expert reading of the infinite-dimensional proof in `proof.md`.
- `check_output.txt` — exact output of `verify.py`.
- `log.md` — timestamped work log.
- `issue_draft.md` — draft Physics Commons solution issue (with identity/materials/tools/trajectory fields left for the submitter to fill and consent boxes unchecked).

## Reproduction

From this directory, run (Python 3.10+, standard library only, offline):

```sh
python3 -I -B verify.py
```

The output matches `check_output.txt` identically (including under `python3 -I -B -O verify.py`).

## Sources

- M. Ignatova and V. Vicol, *Almost global existence for the Prandtl boundary layer equations*, Arch. Ration. Mech. Anal. 220 (2016), no. 2, 809–848, DOI `10.1007/s00205-015-0942-2`, https://arxiv.org/abs/1502.04319 (v2).
- M. Paicu and P. Zhang, *Global existence and the decay of solutions to the Prandtl system with small analytic data*, Arch. Ration. Mech. Anal. 241 (2021), no. 1, 403–446, DOI `10.1007/s00205-021-01654-3`, https://arxiv.org/abs/1911.03690 (v3).
- C. Wang, Y. Wang, and P. Zhang, *On the global small solution of 2-D Prandtl system with initial data in the optimal Gevrey class*, Adv. Math. 440 (2024), 109517, DOI `10.1016/j.aim.2024.109517`, https://arxiv.org/abs/2103.00681 (v1).
- Y. Maekawa and A. Mazzucato, *The Inviscid Limit and Boundary Layers for Navier-Stokes Flows* (2016), https://arxiv.org/abs/1610.05372 (v1).
- Z. Xin, L. Zhang, and J. Zhao, *Global Well-posedness and Regularity of Weak Solutions to the Prandtl's System* (2022), https://arxiv.org/abs/2203.08988.
- N. Liu and P. Zhang, *Global stability of monotone shear flows for the 2-D Prandtl system in Sobolev spaces*, Sci. Sin. Math. (2023), DOI `10.1360/ssm-2023-0011`, https://doi.org/10.1360/ssm-2023-0011.
- H. Jia, Z. Lei, and C. Yuan, *Global Well-posedness and Regularity of the Dynamical Prandtl Equation* (2026), https://arxiv.org/abs/2606.13134.
