# PC-90699 (issue #5618): No uniform sublinear cold-start acceleration for standard fixed-parameter Metropolized OBABO

## Result

This package resolves Physics Commons problem PC-90699 (proposal issue #5618) [6] in full by proving option 1 (the $\Omega(\kappa)$ cold-start non-acceleration lower bound) and thereby refuting option 2, for all fixed-parameter tuning rules $(h_\kappa, \gamma_\kappa) \in (0, \infty)^2$ without any numerical-stability restriction and without assuming uniqueness of the invariant law $\mu_U$.

- **Theorem 1.1.** Set $\kappa_* := 10^8$ and $c_0 := 10^{-5}$. For every $\kappa \ge \kappa_*$ and every $(h, \gamma) \in (0, \infty)^2$, there exist a separable potential $U \in \mathcal{U}_\kappa^2$ of the form $U(x_1, x_2) = u(x_1) + \frac{1}{2} x_2^2$ (with $u(0) = u'(0) = 0$) and a sequence of deterministic initial states $(z_m)_{m \ge 1}$ in $\mathbb{R}^4$ with $\lim_{m \to \infty} W_2(\delta_{z_m}, \mu_U) = \infty$ such that, for every $m \ge 1$ and every integer $n$ with $0 \le n \le \lfloor c_0 \kappa \log(1 + W_2(\delta_{z_m}, \mu_U)) \rfloor$, one has $\|\delta_{z_m}(M_{h, \gamma}^U)^n - \mu_U\|_{\mathrm{TV}} \ge 1/2$. In particular, $t_{\mathrm{mix}}(z_m, \varepsilon; M_{h, \gamma}^U, \mu_U) > c_0 \kappa \log(1 + W_2(\delta_{z_m}, \mu_U))$ for every $\varepsilon \in (0, 1/2)$ and every $m \ge 1$.
- **Corollary 1.2.** For every fixed-parameter tuning rule $\mathfrak{t}$ (in particular, every rule such that $M_\kappa^U$ has unique invariant law $\mu_U$ for every $\kappa > 1$ and $U \in \mathcal{U}_\kappa^2$), every function $\tau : (1, \infty) \to (0, \infty)$ with $\tau(\kappa) = o(\kappa)$ as $\kappa \to \infty$, every $C \ge 1$, $a, b \ge 0$, $c > 0$, and every $\kappa_0 > 1$, there exist $\kappa \ge \kappa_0$, $U \in \mathcal{U}_\kappa^2$, $z \in \mathbb{R}^4$, and $\varepsilon \in (0, 1/2)$ (specifically $\varepsilon = 1/4$) such that $t_{\mathrm{mix}}(z, \varepsilon; M_\kappa^U, \mu_U) > n_* := \bigl\lceil \frac{\tau(\kappa)}{c}\log\bigl(C \kappa^a (1 + W_2(\delta_z, \mu_U))^b / \varepsilon\bigr)\bigr\rceil$, and $\|\delta_z (M_\kappa^U)^{n_*} - \mu_U\|_{\mathrm{TV}} > C \kappa^a (1 + W_2(\delta_z, \mu_U))^b \exp(-c n_* / \tau(\kappa))$. Thus option 1 of [6] holds and option 2 of [6] is false.

**Scope.** The constants $\kappa_* = 10^8$ and $c_0 = 10^{-5}$ are not optimized. The package does not address a matching $O(\kappa)$ uniform cold-start upper bound over $\mathcal{U}_\kappa^2$, warm-start mixing or cold starts with bounded initial distance $W_2(\delta_z, \mu_U) = O(1)$, tunings allowed to depend on $U$, $z$, or a global Hessian-Lipschitz constant $L_H$, or Metropolized OBABO with Neal's non-reversibly updated uniform from arbitrary point-mass cold starts.

## Method

For fixed $\kappa \ge 10^8$ and $(h, \gamma) \in (0, \infty)^2$, the proof works on a single event $\mathcal{G}_N$ of probability at least $3/4$ on which all $4N$ Gaussian noise coordinates are bounded by $B_N = \sqrt{2\log(64 N)}$ and all $N$ Metropolis uniforms lie in $[1/(8N), 1)$, with $N \asymp \kappa \log R$ and $R \to \infty$. Three regimes are handled by separable quadratics started at $(R, 0, 0, 0)$: for $h > 2/\sqrt{\kappa}$ on $\frac{\kappa}{2}x_1^2 + \frac{1}{2}x_2^2$, every Verlet proposal overshoots and is rejected; for $h = 2/\sqrt{\kappa}$ on the same quadratic, the first-coordinate Verlet map reverses velocity ($v_1' = -v_1$) regardless of acceptance or rejection; and for $0 < h < 2/\sqrt{\kappa}$ with $\gamma h \ge 10^{-3}$ on $\frac{1}{2}(x_1^2 + x_2^2)$, damping $\rho = e^{-\gamma h} < 1 - 9 \cdot 10^{-4}$ keeps $|V_{n, 1}| \le 2000 h |X_{n, 1}|$ regardless of acceptance or rejection, so $|X_{n, 1}|$ shrinks by at most $1 - 2001 h^2$ per step.

In the remaining low-friction regime ($0 < h < 2/\sqrt{\kappa}$, $0 < \gamma h < 10^{-3}$), $u(x_1)$ places narrow $C^\infty$ curvature bumps ($1 \le u'' < \kappa$) on $[p_k - \delta_k, p_k]$ at a geometric sequence $p_k = \Lambda^k$, $\Lambda = (1 - \alpha)^{-1}$, $\alpha = 2 L h^2 < 50/\kappa$, $L = 6.08$, with $u'' \equiv 1$ between bumps, $u'(p_k) = g_k = 2 p_k$, and $p_k - p_{k-1} = 6.08 h^2 g_k$ for $k \ge 2$. Using the exact trapezoidal-rule Verlet energy error (Lemma 2.1; cf. [2, Lemma 2.1]) and an invariant norm controlling the passive coordinate $x_2$, a particle arriving just right of $p_k$ with velocity near $-3.5 h g_k$ is rejected on both leftward jumps across the bump and rightward jumps until damping lowers $|v_1|$ to about $\frac{1}{2} h g_k$, creeps leftward across $[p_k - \delta_k, p_k]$ with $v_1$ pinned near $\pm \frac{1}{2} h g_k$, and then takes three forced-accept free-fall steps covering roughly $(1 + 2 + 3) h^2 g_k = 6 h^2 g_k$ to land back in the trapping window of cell $k - 1$. A self-resetting five-set invariant allows either Metropolis outcome on borderline steps near $\Delta H_U = 0$ and ensures the cell index drops by at most $1$ per step, keeping $X_{j, 1} \ge R^{1/2}$ throughout.

The proof is purely analytic, relies on no computer-assisted step, and invokes no external research theorem (only elementary calculus, Gaussian and uniform tail bounds, Markov's and Minkowski's inequalities, and induction).

## Files

- `PROOF.md` — Complete self-contained proof of Theorem 1.1 and Corollary 1.2 (Lemmas 2.1–2.2, Lemma 3.1, Lemmas 4.1–4.2, Proposition 4.3), how computation enters, relation to earlier work, and references.
- `verify.py` — Independent verification script using exact rational arithmetic (`fractions`), exact symbolic algebra (`sympy`), and certified ball arithmetic (`python-flint`, `arb`), with no floating-point literals, no `assert` statements, and no file I/O. Checks the Verlet and energy-error identities, symplecticity and $S$-reversibility of $\Phi$, the passive-coordinate invariant norm, the bump normalization, every elementary inequality in Lemmas 2.2, 3.1, 4.1, and 4.2, all eight state-transition inclusions of Proposition 4.3 (in exact rational arithmetic and certified interval enclosures), and concrete witness scales in all four regimes plus Corollary 1.2.
- `check_output.txt` — Exact stdout of `python -I -B -O verify.py` (default `--prec 200`): `105 passed, 0 failed`, ending in `VERIFIED` (Python 3.13.18, `sympy` 1.14.0, `python-flint` 0.9.0; `elapsed=1.670 s`, wall time `6.08 s`, peak RSS `79400 KB`, empty Python stderr).
- `README.md` — This file.
- `log.md` — Dated UTC work log, including abandoned approaches, bugs caught, and verification runs.

## How to run

Requires Python 3 with `sympy` and `python-flint` (tested with Python 3.13.18, `sympy` 1.14.0, `python-flint` 0.9.0). From this directory:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -I -B -O verify.py
```

An optional `--prec N` flag sets the `python-flint` working precision in bits, where `N` is a decimal integer in `[128, 1024]` without leading zeros (default `200`). The script exits with status `0` and prints `VERIFIED` on the final line if all 105 checks pass, status `1` and `NOT VERIFIED` on any check failure, and status `2` on invalid command-line arguments.

## Sources

All six sources were opened directly (earlier works of Goujaud–Taylor–Dieuleveut, Leimkuhler–Paulin–Whalley, Bou-Rabee–Cox–Schieven, and Neal are mentioned in `PROOF.md` Section 6 only as recalled in [1] and [2]).

- [1] N. Bou-Rabee, *Provable Non-Acceleration of Standard Strang Splittings of Kinetic Langevin Dynamics*, arXiv:2608.25279v1 (2026) (Sections 1 and 7 consulted; theorem and corollary numbering in Sections 5 and 6 checked).
- [2] N. Bou-Rabee, *Persistence Pays: Square-root condition-number dependence for Metropolis-adjusted kinetic Langevin Monte Carlo with a non-reversibly updated accept/reject uniform*, arXiv:2610.35781v1 (2026) (abstract and Sections 1, 2, and 8 consulted).
- [3] N. Bou-Rabee, *Breaking Resonance: Square-root acceleration for Metropolis-adjusted randomized Hamiltonian Monte Carlo*, arXiv:2611.32322v1 (2026) (abstract and Section 1 excerpt consulted).
- [4] J. M. Altschuler, S. Chewi, and M. S. Zhang, *Shifted Composition IV: Toward Ballistic Acceleration for Log-Concave Sampling*, arXiv:2506.23062v3 (2025; v3 updated 2026) (abstract consulted; the $\tilde O(\kappa^{5/6})$ rate is recalled from [1, Section 7] and [2, Section 1]).
- [5] A. Sharma, *Stochastic counterpart of Nesterov's method for sampling and provable non-acceleration of samplers with heavy-ball structure*, arXiv:2611.26575v1 (2026) (abstract and Metropolis-related passages consulted).
- [6] Physics Commons problem PC-90699 (proposal issue #5618), *Does fixed-parameter Metropolized OBABO admit sublinear cold-start mixing over 2D smooth strongly convex potentials?*, `https://github.com/OpenRSI-Foundation/physics-commons/issues/5618`.
