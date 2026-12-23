# PC-6253: Disproof of Strong Dissipation for Kupka–Smale Dissipative Surface Diffeomorphisms

**Problem:** PC-6253 (PC-006253) — *Strong dissipation of Kupka-Smale dissipative surface diffeomorphisms*  
**Page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-6253  
**Result:** **Negative (full solution / complete counterexample to the conjecture as stated; no milestones).**

## Summary

We construct a one-parameter family of explicit real-analytic (hence $C^\infty$, and $C^r$ for every $r > 1$) vector fields $X_\theta = \nabla V + (\theta, 8)$ ($\theta \in [0, 8]$) on $\mathbb{T}^2 = \mathbb{R}^2 / (2\pi\mathbb{Z})^2$, where
$$V(x, y) = \ln\!\big(\varepsilon^2 + 2 - \cos x - \cos y\big) + \frac{1}{16}\!\left(\cos x + \cos y - \frac{1}{2}\cos x \cos y\right), \qquad \varepsilon = \frac{1}{2048},$$
and remove the compact strictly convex disk $\overline{D} = \{s \le \frac{1}{256}\}$ (with $s(x, y) = 2 - \cos x - \cos y$) to obtain the connected, orientable, boundaryless once-punctured torus $S = \mathbb{T}^2 \setminus \overline{D}$ equipped with the standard flat area density $|dx \wedge dy|$.

For every irrational $\nu \in (-1, 0) \setminus \mathbb{Q}$, there exists $\theta \in (0, 8)$ such that the associated backward Poincaré circle map has rotation number $\nu$. For any such $\theta$ and every $T > 0$, the time-$T$ map $f = \phi^\theta_T|_S : S \to f(S) \subset S$ satisfies:

- $f$ is an orientation-preserving real-analytic diffeomorphism onto its open image $f(S)$, with compact closure $\operatorname{cl}_S(f(S)) = \phi^\theta_T(\overline{S}) \subset S$.
- $0 < \det Df(z) < e^{-T/32} < 1$ for all $z \in S$ (for $T = 1$, $\det Df(z) < \frac{32}{33}$; for any $\delta \in (0, 1)$, taking $T > 32\ln(1/\delta)$ gives $\sup_{z \in S} |\det Df(z)| < \delta$).
- $f$ has a unique periodic point in $S$, a hyperbolic saddle fixed point $p_\theta$, with $W^s(p_\theta; f) \cap W^u(p_\theta; f) = \{p_\theta\}$ meeting orthogonally (hence transversely), so $f$ is Kupka–Smale. (Its global extension $\phi^\theta_T$ on $\mathbb{T}^2$ adds only one hyperbolic repelling fixed point $q_\theta \in D$ and is also Kupka–Smale.)
- For the ergodic invariant probability measure $\mu = \delta_{p_\theta}$ (not supported on a sink), one branch $\Gamma^s_{\mathrm{in}, S}$ of $W^s_S(p_\theta) \setminus \{p_\theta\}$ meets $S \setminus \overline{f(S)}$, whereas the other branch $\Gamma^s_{\mathrm{out}}$ satisfies $\operatorname{cl}_{\mathbb{T}^2}(\Gamma^s_{\mathrm{out}}) \subset \bigcap_{n \ge 0} f^n(S) \subset f(S)$ and therefore never meets $S \setminus f(S)$ (in both the intrinsic one-manifold topology and the subspace topology of $S$).

This gives a negative answer to PC-6253 and to Problem 1 of Crovisier and Pujals (*Comment. Math. Helv.* 93 (2018), p. 379), which is posed for an arbitrary boundaryless surface $S$.

**What is not settled:** The restricted question for the open disk $S = \mathbb{D}$ (or other planar surfaces such as the annulus), the question of whether strong/mild dissipation holds for a $C^r$-residual subset of dissipative diffeomorphisms, and the case of non-atomic ergodic measures or the pinching hypothesis (1.1) of Crovisier–Pujals (2018) are separate and remain open.

## Method

1. **Exact divergence identity:** $\Delta(\ln u) = (\varepsilon^2(2 - s) - 2s_1 s_2)/u^2$ and $\Delta W = \gamma(s_1 s_2 - 1)$ cancel the non-negative axis behavior and give $\operatorname{div} X_\theta = \Delta V < -\frac{1}{32}$ on all of $\overline{S} = \{s \ge \frac{1}{256}\}$, with $X_\theta \cdot \nabla s > \frac{1}{4}$ on $\partial D$.
2. **Equilibria and inner stable branch:** On a rotated rectangle $\mathcal{R}_\theta$ aligned with $(\theta, 8)$, elementary Hessian diagonal-dominance bounds give a unique hyperbolic saddle $p_\theta \in S$ and a backward-trapping cone sending one stable branch $\Gamma^s_{\mathrm{in}}$ into $D$ (and strict convexity on $\{s \le 2^{-32}\}$ gives the unique source $q_\theta \in D$).
3. **Cherry-type Poincaré map:** Because $\widetilde{X}_\theta = \nabla(V + \theta x + 8y)$ is a gradient field on $\mathbb{R}^2$ with bounded horizontal drift across the strip $\mathbb{R} \times [-\pi, \pi]$, the forward transition map $\widetilde{F}_\theta$ between $y = -\pi$ and $y = \pi$ has a single singularity $x_0(\theta) \bmod 2\pi$ and satisfies $0 < \widetilde{F}_\theta' \le e^{-\pi/496} < 1$. Its generalized inverse $G_\theta$ is a continuous nondecreasing degree-1 lift with flat interval $J_\theta = [\alpha_\theta, \beta_\theta] \bmod 2\pi$ (whose endpoints are the two unstable-branch crossings and whose interior comes from $D$).
4. **Rotation number:** $\theta \mapsto G_\theta$ is continuous in the uniform norm, so the rotation number $\rho(H_\theta)$ varies continuously from $\rho(H_0) = 0$ (invariant line $x = \pi$) to $\rho(H_8) = -1$ (invariant diagonals $x - y = 2\pi k$). Choosing $\rho(H_\theta) \notin \mathbb{Q}$ rules out periodic points of $g_\theta$ and ensures $g_\theta^n([x_0(\theta)]) \notin J_\theta$ for all $n \ge 0$, simultaneously preventing closed orbits, homoclinic intersections of $p_\theta$, and backward escape of $\Gamma^s_{\mathrm{out}}$ from $S$.

## Files

- `proof.md` — complete, self-contained proof (does not rely on computer-assisted estimates).
- `verify.py` — standalone offline verifier using only Python's standard library (`fractions.Fraction` and exact integers; zero floating-point arithmetic, zero `assert` statements). Checks all formal trigonometric/polynomial identities, every rational inequality in `proof.md`, and independent 80-bit directed-rounding dyadic-interval enclosures over the relevant domains.
- `check_output.txt` — exact output of `verify.py` (byte-identical under `-I -B` and `-I -B -O`).
- `log.md` — timestamped work log.
- `issue_draft.md` — draft submission issue for Physics Commons.

## Reproduction

PC-6253 has `verification: expert` (no official checking program). To run the standalone verifier offline (Python 3.10+, standard library only):

```sh
python3 -I -B verify.py
python3 -I -B -O verify.py
```

Compare either output against `check_output.txt`.

## Sources

- S. Crovisier and E. Pujals, *Strongly dissipative surface diffeomorphisms*, Comment. Math. Helv. 93 (2018), no. 2, 377–400, DOI: `10.4171/CMH/438`, https://ems.press/journals/cmh/articles/15501 (preprint: arXiv:1608.05999v2, https://arxiv.org/abs/1608.05999).
- S. Crovisier, E. Pujals, and C. Tresser, *Mildly dissipative diffeomorphisms of the disk with zero entropy*, arXiv:2005.14278v3 (2023), https://arxiv.org/abs/2005.14278 (published in Acta Math. 232 (2024), no. 2, 221–323, DOI: `10.4310/acta.2024.v232.n2.a1`; preprint inspected).
- S. Crovisier and E. Pujals, *From zero to positive entropy*, arXiv:2302.05484v1 (2023), https://arxiv.org/abs/2302.05484 (published in Notices Amer. Math. Soc. 69 (2022), no. 5, 748–761, DOI: `10.1090/noti2478`; preprint inspected).
- S. Crovisier and E. Pujals, *Critical set for surface diffeomorphisms revisited*, arXiv:2601.08208v2 (2026), https://arxiv.org/abs/2601.08208.
