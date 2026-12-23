# PC-5860: Local Uniqueness at Rotating Extremal Kerr–(A)dS Horizons

**Problem:** [PC-5860](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5860) (verification: `expert`; no official checking program; no milestones).
**Claim:** `partial result`.

## Summary of Results

Parametrizing all regular four-dimensional rotating extremal Kerr–(A)dS horizons ($\Lambda \neq 0$, compact $S^2$ cross-section) by $z = a^2 / r_0^2 \in (0, 3) \setminus \{1\}$ (with $z_* = 2\sqrt{3} - 3$), we prove in `proof.md` (with no asymptotic assumptions and no assumed ambient axial symmetry):

1. **Automatic ambient axisymmetry and low-order rigidity (Theorem 1):** For *every* $z \in (0, 3) \setminus \{1\}$ (including resonant values), every real-analytic vacuum metric $\operatorname{Ric}(g) = \Lambda g$ near the horizon acquires a nontrivial real-analytic Killing field commuting with the horizon generator $K$ and inducing the intrinsic axial Killing field on the horizon generators. The weight-$n$ transverse kernel is governed solely by a single real self-adjoint 1D Sturm–Liouville operator $H_z$ on $L^2(-1, 1)$. Moreover, $E_1(z) = \{0\}$ for all $z \in (0, 3)$ (removing both the axisymmetry and marginally trapped hypotheses of Li–Lucietti, arXiv:1809.08164, Theorem 3, and covering all Kerr–dS branches), $E_2(z) = \{0\}$ for all $z \in (0, 1)$, and $E_n(z) = \{0\}$ on $(z_*, 1)$ whenever $n(n+1) \le 2(z+2)(z+3)/(z^2 + 6z - 3)$.
2. **Exact classification of the resonant set (Theorem 2):** On $(z_*, 3)$, the normalized operator $\widetilde{H}_z = H_z / (-D(z))$ has strictly simple eigenvalues $\nu_2(z) < \nu_3(z) < \cdots$, each continuous and strictly decreasing from $+\infty$ (as $z \downarrow z_*$) through $\ell(\ell+1)$ (at $z = 1$) to the exact sharp threshold $9/4$ (as $z \uparrow 3$). A Liouville transformation and an exact elliptic $q$-series give uniform two-sided bounds $\alpha(z)^2(\ell + \tfrac{1}{2})^2 + r_-(z) \le \nu_\ell(z) \le \alpha(z)^2(\ell + \tfrac{1}{2})^2 + r_+(z)$ with $\alpha(z) = \operatorname{agm}(1, \sqrt{1+d})/\sqrt{-D(z)}$ and $r_{\mathrm{pole}}(z) + \tfrac{1}{4} = \tfrac{5}{4}(1 - \alpha(z)^2)$. Thus $\mathcal{R} \cap (0, z_*] = \emptyset$, $\mathcal{R}_{\mathrm{dS}} = \{z_{\ell, n} : 2 \le \ell < n\} \subset (z_*, 1)$ (countable and dense), and $\mathcal{R}_{\mathrm{AdS}} = \{z_{\ell, n} : 2 \le n < \ell\} \subset (1, 3)$ (countable and dense; $\ell = 2$ never resonates), with $\dim_{\mathbb{R}} E_n(z) = 2$ at every resonant weight.
3. **Analytic local uniqueness and explicit non-resonant families (Theorem 3):** Every such real-analytic metric is locally isometric to the corresponding extremal Kerr–(A)dS spacetime or its near-horizon limit for:
   - the entire range $z \in (0, z_*]$, newly settling the **ultracold** Kerr–dS horizon $z = z_* = 2\sqrt{3} - 3$ (the cosmological branch $0 < z < z_*$ was already settled smoothly in arXiv:2611.11495v2, Theorem 5.1, and PC-5094 issue #227);
   - every $z \in (z_*, 3) \setminus (\{1\} \cup \mathcal{R})$, a co-countable, dense $G_\delta$, full-Lebesgue-measure subset of both the cold Kerr–dS branch $(z_*, 1)$ and the extremal Kerr–AdS branch $(1, 3)$;
   - in particular, the explicit infinite families $z_q^+ \in (z_*, 1)$ with $\alpha(z_q^+) = (q+1)/q$ ($q \ge 1$) and $z_q^- \in (1, 3)$ with $\alpha(z_q^-) = (q-1)/q$ ($q \ge 2$). Moreover, every $z$ with $\alpha(z) \in \mathbb{Q}_{>0} \setminus \{1\}$ has only finitely many resonant weights.
4. **Resonant GNC jets and certified lowest resonances (Theorem 4):** At every $z \in \mathcal{R}$ and $n_0 \in N(z)$, weight-$n_0$ jet uniqueness fails via a two-real-parameter family for every $\bar{c} \in \mathbb{R}$, extending to all orders formally whenever no higher relevant weight lies in $N(z)$. For every $K \ge 2$, a dense set of resonant parameters on each branch extends unobstructed through weight $(K+1)n_0 - 1$ (for $\bar{c} = 0$) and through weight $n_0 + K - 1$ (for all $\bar{c} \in \mathbb{R}$). The lowest resonances are certified at $z_{2,3} \in (0.6968275698883117, 0.6968275698883118)$ (unobstructed through weight $2000$ for all $\bar{c}$, and $15002$ for $\bar{c} = 0$) and $z_{3,2} \in (1.6421035661491642, 1.6421035661491643)$ (so $E_2 = \{0\}$ on $(0, z_{3,2}) \setminus \{1\}$; unobstructed through weight $150$ for all $\bar{c}$, and $10001$ for $\bar{c} = 0$).

**What remains open:** Whether any $z \in \mathcal{R}$ admits a convergent, real-analytic vacuum metric distinct from extremal Kerr–(A)dS and its near-horizon limit (both the arithmetic absence of infinitely many higher multiple resonances / small divisors for a root $z_{\ell_0, n_0}$ of the elliptic-potential spectrum and the nonlinear convergence proof for $D < 0$).

## Method

We reprove from scratch the GNC weight-graded Einstein recursion, the scaling-based Bianchi propagation, and the conjugation $B^{n+1}\mathcal{P}_n B^{-n} = \mathcal{A} + D n(n+1) I + (2n+1)\mathcal{L}_X$ and spin-two phase rotation of Zhou (arXiv:2611.11495v2, Proposition 2.4 and Section 5), observing that $D > 0$ is not needed. A ground-state identity with $g_0(x) = (1-x^2)/(1+dx^2)$ yields low-order rigidity; pointwise monotonicity of $p_0/(-D)$ and $V_z/(-D)$ plus the exact $z = 3$ reduction to $-\tfrac{1}{4}\partial_u^2 + \tfrac{9}{4}$ on $\mathbb{R}$ classify all crossings; a Liouville transform to a doubly periodic elliptic potential with an exact $q$-series (proved via Liouville's theorem) gives uniform two-sided eigenvalue bounds. The finite-case spectral checks in `verify.py` use exact rational arithmetic (`fractions.Fraction`, `flint.fmpq`, `flint.fmpq_poly`) and 300-bit certified ball arithmetic (`flint.arb`), combining exact polynomial $L^2$ residual bounds (no quadrature) with Liouville interval isolation.

## Files

- `proof.md` — complete, self-contained proof and references.
- `verify.py` — standalone offline verifier (Python 3 + `python-flint`; zero floats, zero `assert`s, zero quadrature).
- `check_output.txt` — exact stdout of `verify.py` (byte-identical under `-I -B` and `-I -B -O`).
- `log.md` — timestamped work log (UTC).
- `issue_draft.md` — draft Physics Commons solution issue.

## Reproduction

Requires Python 3 (tested on 3.13) and `python-flint` (tested on 0.9.0). From this directory, run:

```sh
python -I -B verify.py
```

(or `python -I -B -O verify.py`). It runs offline on a single core in a few seconds and produces output matching `check_output.txt`.

## Sources

- Y. Zhou, arXiv:2611.11495v2 (2026): https://arxiv.org/abs/2611.11495
- C. Li and J. Lucietti, Adv. Theor. Math. Phys. 23 (2019) 1903–1950: https://arxiv.org/abs/1809.08164
- C. Li and J. Lucietti, Class. Quantum Grav. 33 (2016) 075015: https://arxiv.org/abs/1509.03469
- D. Katona and J. Lucietti, Lett. Math. Phys. 114, 18 (2024): https://arxiv.org/abs/2309.04238
- D. Katona, Class. Quantum Grav. 41 (2024) 217001: https://arxiv.org/abs/2403.08467
- M. Dunajski and J. Lucietti, J. Differential Geom. 132 (2026) 179–201: https://arxiv.org/abs/2306.17512
- G. T. Horowitz, M. Kolanowski, and J. E. Santos, JHEP 01 (2023) 162: https://arxiv.org/abs/2210.02473
- J. Gutowski, C. Saelim, and M. Wolf, Class. Quantum Grav. 43 (2026) 025002: https://arxiv.org/abs/2508.08886
- T. Tanaka, Palomar Registry PALOMAR-2026-12-22-000188 v1 (2026, $\Lambda = 0$ context only; metadata inspected): https://palomar-registry.org/entry?id=PALOMAR-2026-12-22-000188&version=1
- D. Titov, Physics Commons issue #227 (PC-5094, 2026): https://github.com/OpenRSI-Foundation/physics-commons/issues/227
