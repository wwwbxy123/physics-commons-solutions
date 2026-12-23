# PC-3977: No-Slip Inviscid Asymptotics for Nonlinear Symmetric Pipe Flows

**Problem:** PC-3977 (`PC-003977`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-3977  
**Claim:** `partial result` (expert-verified problem; no official checking program)

## Summary of Results

We consider the unforced three-dimensional incompressible Navier–Stokes and Euler equations in a straight, axially periodic circular pipe $\Omega = D_R \times \mathbb{T}_L$ (with single-valued $L$-periodic pressures and no-slip boundary condition $u^\nu|_{r=R} = 0$) for divergence-free, $\nu$-independent initial data $u_0$ vanishing on the stationary wall $r = R$. Both symmetry classes of PC-3977 are treated in one framework via the Killing field $\mathbf{K} = (-x_2, x_1, \alpha)$: $\alpha = 0$ (axisymmetric, with or without swirl; class (a) is zero swirl) and $\alpha = L/(2\pi)$ (helical, with or without helical swirl; class (b)).

1. **Theorem 1 (Unsteady Euler–Prandtl expansion for real-analytic data).** For every globally real-analytic, divergence-free, $S_\phi$-invariant $u_0$ vanishing on $\partial\Omega$ (with no higher-order $t = 0$ compatibility assumptions) and smooth Euler solution $(u^0, p^0) \in C^\infty([0, T] \times \overline{\Omega})$, there exist $\nu$-independent $T_{\mathrm{an}} > 0$ and $\nu_0 \in (0, 1]$ such that on $[0, T_*]$ ($T_* = \min(T, T_{\mathrm{an}})$), for all $\nu \in (0, \nu_0]$, the unique Leray–Hopf solution $u^\nu$ satisfies
   - $\|u^\nu - u^0 - \theta^\nu\|_{L^\infty(0, T_*; L^2(\Omega))} \le C \nu^{1/2}$ (hence $o(\nu^{1/4})$),
   - $\|\nabla(u^\nu - u^0 - \theta^\nu)\|_{L^2(0, T_*; L^2(\Omega))} \le C$,
   - $\|u^\nu - u^0 - \theta^\nu\|_{L^4(0, T_*; L^\infty(\Omega))} \le C \nu^{1/4}$,

   where $\theta^\nu(t, x, z) = \chi(r)\,\Theta(t, s, (R - r)/\sqrt{\nu})\,\mathbf{e}_\perp(\theta)$ and $\Theta$ solves a single reduced two-dimensional Prandtl system in the wall arc-length coordinate $s = \frac{R}{\sqrt{R^2 + \alpha^2}}(z - \alpha\theta)$ of period $L_s = \frac{RL}{\sqrt{R^2 + \alpha^2}}$. (The first two bounds extend to $\nu \in (0, 1]$ via the energy inequality.) We also derive the exact uniform-in-$t$ leading-order $L^2$ and energy-dissipation limits as $\nu \to 0^+$ and the short-time $t^{5/4}$ onset law with constant $\bigl(\frac{8(7 - 4\sqrt{2})}{15\sqrt{\pi}}\bigr)^{1/2}$.
2. **Corollary 1 (Arbitrary horizon for small-amplitude real-analytic data).** By exact scaling, for any prescribed $T > 0$ and $A_0 > 0$, the expansion holds on the full interval $[0, T]$ for real-analytic data with $0 < M_0 \le T_{\mathrm{an}}(R, L, \alpha, 1, A_0)/T$ and $\nu \in (0, M_0 \nu_1]$ (with rescaled Gaussian weight $e^{M_0 y^2/8}$ and error factor $M_0^{1/2}$), and in particular for $\varepsilon u_0$ with $0 < \varepsilon \le \min(T_0, T_{\mathrm{an}})/T$ and $\nu \in (0, \varepsilon \nu_0]$.
3. **Theorem 2 (General Sobolev $H^k$ dichotomy and corrector rigidity).** For $u_0 \in H^k(\Omega)$ ($k \ge 4$) vanishing on $\partial\Omega$ and any $T > 0$ of smooth Euler existence, $u^0|_{\partial\Omega} \equiv 0$ iff $\partial_z p^0|_{\partial\Omega} \equiv 0$. When $\partial_z p^0|_{\partial\Omega} \equiv 0$, $\|u^\nu - u^0\|_{L^\infty(0, T; L^2(\Omega))} = O(\nu)$ with $\boldsymbol{\Theta} \equiv 0$. When $\partial_z p^0|_{\partial\Omega} \not\equiv 0$, we obtain an unconditional $\nu^{1/3}$ lower bound on $\|u^\nu - u^0\|_{L^\infty(0, T; L^2(\Omega))}$, upgraded to $\nu^{1/4}$ under $\limsup_{\nu \to 0^+} \nu^{1/2}\int_0^T \|\nabla u^\nu\|_{L^2}^2\,dt < \infty$. Any $\nu$-independent measurable profile achieving $o(\nu^{1/4})$ is unique a.e., has zero radial component, and under finite $\liminf$ of $\nu^{1/2}\int_0^T \|\nabla u^\nu\|_{L^2}^2\,dt$ satisfies $\partial_y \boldsymbol{\Theta} \in L^2$ with wall trace $-U^e \mathbf{e}_\perp$.
4. **Proposition 1 (Explicit nontrivial examples).** For every $R, L > 0$, explicit entire real-analytic, divergence-free, wall-vanishing data $u_0^{(a)}$ (axisymmetric without swirl) and $u_0^{(b)}$ (helical) have strictly positive second-harmonic initial wall-pressure amplitudes $p_2^{(a)}, p_2^{(b)}$ (given by explicit positive-term modified-Bessel series), proving instantaneous formation of a boundary layer of exact order $\nu^{1/4}$ in $L^2(\Omega)$ (on any interval of smooth Euler existence).

**What remains open:** General non-analytic Sobolev data $u_0 \in H^k(\Omega)$ with $\partial_z p^0|_{\partial\Omega} \not\equiv 0$, data analytic only in a collar near the wall and merely Sobolev in the interior, and large real-analytic data on arbitrary intervals $[0, T]$ exceeding $T_*$.

## Method

- **Reduced Prandtl profile (`proof.md`, Section 5):** Complex dilation $y \mapsto (1 + w)y$ ($|w| \le 1/6$), Gaussian conjugation $e^{\gamma_P(t) y^2}$, and a Fourier–odd-Hermite Galerkin scheme yield existence, uniqueness, $C^\infty$ regularity for $t > 0$, Gaussian decay, and sector holomorphy on $S_{1/6}$.
- **Approximate solution (`proof.md`, Section 6):** Using the polynomial normal variable $\tilde y = (R^2 - r^2)/(2R\sqrt{\nu})$, harmonic-helical polynomials $P_n(x)$ inside $u^P = \operatorname{curl}(\Psi^P \mathbf{K})$, and an $O(\sqrt{\nu})$ centrifugal pressure corrector $p^P$ (for $\alpha \ne 0$) avoids the axis singularity at $r = 0$ and gives all conormal-analytic bounds on $u_a$ and the $O(\sqrt{\nu})$ residual $\mathcal{R}^\nu$ via one polydisk Cauchy estimate.
- **Remainder estimate (`proof.md`, Section 7):** A Cartesian conormal-analytic energy combining $\partial_z^k v$ and $\varphi^{|\gamma|+1}\partial_x^\gamma \partial_z^k \omega$ ($\varphi = R^2 - r^2$), the exact global identity $\nabla_x(x \cdot v_h) = (\alpha \partial_z v_2 - x_1 \partial_z v_3, -\alpha \partial_z v_1 - x_2 \partial_z v_3)$, an adaptive analyticity radius $\tau(t)$, and a finite truncation $N = N(\nu)$ close without higher-order correctors. A time-cutoff forcing $\eta_\delta(t)\mathcal{R}^\nu$ and weak–strong stability as $\delta \to 0^+$ avoid $t = 0$ compatibility conditions.

## Contents

- `proof.md` — Complete, self-contained proof (Sections 1–9) and full bibliography (`[1]`–`[21]`).
- `verify.py` — Standalone, offline exact symbolic/rational and certified ball-arithmetic verifier (no floating-point literals, no `assert` statements, no network or filesystem access).
- `check_output.txt` — Exact stdout of `verify.py` (byte-identical under `-W error -I -B` and `-W error -I -B -O`).
- `log.md` — UTC-timestamped research, prior-art, and verification log.
- `issue_draft.md` — Draft solution issue for `OpenRSI-Foundation/physics-commons`.

## Key Sources

Full citations with DOIs and arXiv URLs are in `proof.md`, Section 9. Primary problem sources:
- Y. Maekawa and A. Mazzucato (2018), https://doi.org/10.1007/978-3-319-13344-7_15 (preprint https://arxiv.org/abs/1610.05372, Section 3.2).
- G.-M. Gie, J. P. Kelliher, M. C. Lopes Filho, A. L. Mazzucato, and H. J. Nussenzveig Lopes (2019), https://doi.org/10.1016/j.anihpc.2018.11.006.
- X. Pan and C.-J. Xu (2022), https://arxiv.org/abs/2202.05969.
- Y. Guo, H. Li, X. Ma, and M. Zhang (2026), https://arxiv.org/abs/2611.02492.

## Reproduction

Requires Python 3.10+ (tested with Python 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0). From the directory containing `verify.py`, run offline:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B verify.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B -O verify.py
```

Both commands produce output byte-identical to `check_output.txt` (`ALL 1712 EXACT/CERTIFIED CHECKS PASSED.`) and exit with status `0`.
