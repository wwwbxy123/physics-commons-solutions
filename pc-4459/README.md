# PC-4459: Large Inner-Binary Eccentricity Drift for Arbitrary Masses in the Planar Three-Body Problem

- **Problem:** PC-4459 (OpenRSI Physics Commons) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-4459
- **Claim:** `full solution` (affirmative answer for all $m_0, m_1, m_2 > 0$, including equal masses, all $\mathcal{G} > 0$, all $H_0 < 0$, and all $\delta \in (0, 1/2)$).
- **Official checker:** None (expert-verified Founding Collection problem).

## Result

Theorem 1.1 in `proof.md` proves that for every choice of positive masses $m_0, m_1, m_2 > 0$ (equal values allowed), gravitational constant $\mathcal{G} > 0$, negative energy level $H_0 < 0$, $\delta \in (0, 1/2)$, hierarchy threshold $R_{\min} > 0$, excursion threshold $R_{\mathrm{exc}} > 0$, and tolerance $\varepsilon_2 \in (0, 1/2)$, there exists $\Theta_* > 0$ such that for every total angular momentum $\Theta \ge \Theta_*$ (and by reflection $\Theta \le -\Theta_*$), the planar Newtonian three-body problem admits a complete, real-analytic, collision-free, barycentric solution defined for all $t \in \mathbb{R}$ satisfying:

1. $H_1(t) < 0$ with $|H_1(t) - H_0| \le \varepsilon_2 |H_0|$, $\delta/4 < e(t) < 1 - \delta/4$, and $\min\{|X(t)|, |q_2(t) - q_0(t)|, |q_2(t) - q_1(t)|\} / a_{\mathrm{in}}(t) \ge R_{\min}$ for all $t \in \mathbb{R}$;
2. $|\mu_2 h_{2,\mathrm{Kep}}(t)| \le \varepsilon_2 |H_0|$ and $|e_2(t) - 1| \le \varepsilon_2$ for all $t \in \mathbb{R}$, with parabolic-elliptic ends ($|X(t)| \to +\infty$ monotonically outside $[\tau_0^*, \tau_K^*]$, $|\dot X(t)| \to 0$ as $t \to \pm\infty$) and finitely many outer periapses $\tau_0^* < \dots < \tau_K^*$ ($K \ge 1$) separated by single-apoapsis excursions reaching $|X|/a_{\mathrm{in}} \ge R_{\mathrm{exc}}$;
3. $e(\tau_0^*) < \delta$ and $e(\tau_K^*) > 1 - \delta$, with asymptotic limits $e_- < \delta$ and $e_+ > 1 - \delta$.

## Method

The proof is completely self-contained and invokes no unrefereed preprint as a black box. It adapts the two-focus parabolic-scattering and three-candidate drift framework of Hu and Wu (developed for the restricted problem $m_2 = 0$) to the full planar three-body problem ($m_2 > 0$) through five ingredients:

1. **Canonical Levi-Civita 5-ODE and exact phase-drift cancellation** (Sections 2 and 5): eliminates the $r_1 = 0$ and $b = \pm 1$ singularities during the $O(\log J)$ angular-momentum exchange near the two complex foci $y_j = -2 a_j e_+ e^{-i\alpha}$, proves an exact integration-by-parts cancellation $v_1 + v_2 \equiv 0$, and extracts the finite full-three-body backreaction factor $\exp(2 a_j \gamma_m F_{E_+}(y_j))$ in the first-harmonic asymptotic (Theorem 6.2).
2. **Complexified incoming angle** (Sections 3, 4, and 6): fixes $\tilde\vartheta_- = \vartheta_- + i\log e(G_{1,-}/\mu_1)$ to freeze the asymptotic complex Runge–Lenz invariant $E_+(-\infty)$ while preserving a closed endpoint one-form, then compares back to the real incoming angle at $w = 0$ up to $O(e^{-2 M J_0^3/3 + 3 Y_0 J_0})$.
3. **Shifted radial-momentum section and bent $\psi$-contour** (Sections 5 and 6): solves the inner crossing as a single initial-value problem on $[-T_0, T_0]$ via a continuity bootstrap, matches on $w = \tau_0 + i v(y)$ with exact identification at $y = y_b$, and transports the first harmonic across $[y_i, y_b]$ in $L^2$.
4. **Complex $G_2$-disk and Montel's theorem** (Corollary 6.3): carries $|G_2 - G_{2,0}| \le 1/J_0^2$ through the splitting upper bound to obtain $\partial_{G_2} P_1 = o(J_0^2 e^{J_0 L})$ and the joint lower bound $|P_1| + J_0^{-1}|\partial_\alpha P_1| \ge c_P e^{J_0 L}$.
5. **Wide-strip Hamiltonian interpolation, three-candidate drift, and finite-flight gluing** (Sections 7 and 8): interpolates the secular map on $|\operatorname{Im}\alpha| \le \frac{1}{10}\log J_0$ to obtain a corrected action $I$ with $|I \circ F - I| \le e^{-c_I J_0^3 \log J_0} \ll e^{-M J_0^3/3}$, crosses both transition arcs near $\alpha = \pm\pi/2$ using three candidates and zero-mean sign-changing roots to build a finite drifting chain, and glues $K$ long Keplerian-like finite flights (with a uniform two-point Neumann inverse and two-ended convergence to the wave maps) via the Poincaré–Miranda theorem.

## Files

- `proof.md` — complete, self-contained mathematical proof of Theorem 1.1 and references.
- `verify.py` — standalone offline script checking the algebraic, differential, series, constant, and sample-integral identities of `proof.md` using `fractions`, `sympy`, and `python-flint` (`arb`/`acb`).
- `check_output.txt` — verbatim output of `verify.py` (verified byte-identical across isolated and optimized clean-directory runs).
- `log.md` — UTC-timestamped record of prior-art checks, exploratory computations, proof development, and verification.
- `issue_draft.md` — draft Physics Commons solution issue (with placeholders left unfilled and consent boxes unchecked).

## Scope of `verify.py` and Reproduction

The proof rests on the analytical arguments in `proof.md`. The companion script `verify.py` checks only the explicit algebraic/symbolic identities, Laurent cancellations, rational and certified-interval constant inequalities, scaling exponents, and certified sample integrals; it is not a formal proof of the analytic contraction, continuation, or topological steps. It contains no user-level floating-point literals or uncertified float computations (note that SymPy's internal routines may invoke floating-point heuristics internally; all symbolic checks verify exact reduction to zero and all numerical inequalities use `fractions` or certified `arb`/`acb` balls).

Requires Python 3.11 or newer (for the `-P` flag) with `sympy` and `python-flint` installed (no network access needed). Tested with Python 3.13.18, SymPy 1.14.0, and `python-flint` 0.9.0 (line 2 of `check_output.txt` records these version strings; each single-threaded run takes roughly 20–50 s and ~95 MB peak RSS):

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

## Sources (context and provenance only)

- J. Paradela Díaz (2023), UPC PhD dissertation — https://upcommons.upc.edu/server/api/core/bitstreams/c3cccef8-81ce-4054-a8c7-5e85ff8f3e64/content
- M. Guardia, P. Martín, J. Paradela, T. M. Seara, arXiv:2207.14351v1 (unrefereed) — https://arxiv.org/abs/2207.14351v1
- M. Guardia, J. Paradela, T. M. Seara, *Ann. Sci. Éc. Norm. Supér.* (2025), DOI 10.24033/asens.2632, arXiv:2302.06973v2 — https://arxiv.org/abs/2302.06973v2
- A. Clarke, J. Féjoz, M. Guardia, *Publ. Math. IHÉS* 141 (2025), 1–98, DOI 10.1007/s10240-024-00151-z, arXiv:2210.11311v1 — https://arxiv.org/abs/2210.11311v1
- M. J. Capiński, M. Gidea, arXiv:2504.09273v3 (unrefereed) — https://arxiv.org/abs/2504.09273v3
- M. Guardia, J. Paradela, arXiv:2512.02133v2 (unrefereed) — https://arxiv.org/abs/2512.02133v2
- X. Hu, L. Wu, arXiv:2612.23487v2 (unrefereed) — https://arxiv.org/abs/2612.23487v2
- X. Hu, L. Wu, Zenodo DOI 10.5281/zenodo.25247865 (unrefereed) — https://zenodo.org/records/25247865
