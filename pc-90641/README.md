# PC-90641: Proof that $\alpha_c \ge 1/9$

## Result

We prove that for $q = 2$ spin states and every $0 < \alpha \le 1/9$, the massless pseudo-relativistic Hamiltonian with magnetic field
$$H_{N,K} = \sum_{j=1}^N |p_j + A(x_j)| + \alpha V_{N,K}$$
is nonnegative as a quadratic form on $\mathcal{Q}(T_N) \subset \bigwedge^N L^2(\mathbb{R}^3; \mathbb{C}^2)$ for all integers $N, K \ge 0$, all pairwise distinct nuclear positions $R_1, \dots, R_K \in \mathbb{R}^3$, all real nuclear charges $Z_1, \dots, Z_K > 0$ with $\alpha Z_k \le 2/\pi$ (including equality), and all magnetic vector potentials $A \in L^2_{\mathrm{loc}}(\mathbb{R}^3; \mathbb{R}^3)$. Consequently,
$$\alpha_c \ge \frac{1}{9} > \frac{1}{10},$$
resolving the main task (Milestone 1) of PC-90641 and improving the previous lower bound $\alpha_c \ge 1/133$ of Frank, Lieb, and Seiringer (2007) as well as the $A = 0$ bound $1/94$ of Lieb and Yau (1988, quoted via [1]). As immediate corollaries, for any electron mass $m \ge 0$ one has $H_{N,K}^{(m)} \ge -mN$, and $V_{N,K} \ge -\max(\{9\} \cup \{\pi Z_k / 2\}) \sum_{j=1}^N |p_j + A(x_j)|$.

Milestones 2 ($\alpha_c \ge 1/4$), 3 ($\alpha_c \le 1$), and 4 (factor of 2) are not addressed here. See `PROOF.md` Section 9 for the relation to the concurrent open partial-result submission #5359 [7] (which reports $\alpha_c \le 0.643$, $K = 2$ stability for $\alpha \le 1/4$, and $N\pi\alpha \le 1$ stability for all $K$).

## Method

After reducing to normalized states in the algebraic exterior power of $C_c^\infty(\mathbb{R}^3; \mathbb{C}^2)$ with $N \ge 1$, $K \ge 2$, and equal critical charges $Z_k = 2/(\pi\alpha)$, the proof combines five self-contained ingredients (using only the standard closed-form/form-core theorem and nonrelativistic diamagnetic inequality for $(p+A)^2$ as external magnetic inputs):

1. A magnetic adaptation of the Frank–Hundertmark–Jex–Nam low-momentum averaging method [4], using a cutoff $f(t) = (1 - r_0 e^{-c/(2t^2)})_+$ so that $(1 - g(E/T))^2$ is bounded by a positive mixture of heat operators $e^{-\tau (p+A)^2}$, giving $K_{\mathrm{mag}} / K_{\mathrm{cl}} \ge 0.815454$ (dual constant $L_0 \le 0.00778556$, versus $0.0258$ in [1]).
2. A hybrid Lieb–Oxford bound (deterministic ball smearing inside $B_{r_s D_k}(R_k)$ and density-scale uniform-ball smearing outside, using the elementary closed-form bound of [5, Remark 3] rather than any uncertified numerical constant), paired with the exact Voronoi electrostatic identity keeping $S_k = \int_{\Gamma_k^c} |x - R_k|^{-4}\,dx$ and Poisson-kernel balayage extracting the inner-ball Dirichlet self-energy $\frac{5}{8 D_k} Q_k^2$.
3. A single-function diamagnetic + Barta lower bound on $B_{b D_k}(R_k)$ ($b = 24/25$) from the ground-state representation of $|p| - \frac{2}{\pi|x|}$ with a positive degree-6 polynomial $w$, allowing the Barta potential $W_b$ to become negative near $r = b$ and shifting the remaining potential onto the exterior localization component $\chi_0$ (avoiding eigenvalue-sum bounds and the factor $6(e/4)^3$ of [1]).
4. Finite-$t$ iterated magnetic IMS localization split across the pairwise disjoint Voronoi cells $\Gamma_k$ (Schur on $B_k \times B_k$ and $B_{b D_k}(R_k) \times (\Gamma_k \setminus B_k)$, Hilbert–Schmidt on $B_{b D_k}(R_k) \times \Gamma_k^c$).
5. Ray-by-ray matching on $\Gamma_k^c$ of the Hilbert–Schmidt error against $G S_k$ and the saved exterior Lieb–Thirring integral, reducing all nuclear geometries to a one-dimensional suffix minimum of a piecewise-linear function.

At $\alpha_0 = 1/9$, all analytic conditions and integrals are verified in exact rational arithmetic (`fractions.Fraction`) and 128-bit `arb` ball arithmetic (`python-flint`), certifying a final margin $\mathcal{M} \ge 0.0042529917 > 0$.

## Files

- `PROOF.md` — Complete self-contained proof, parameter table, description of the certified computation, and relation to earlier work.
- `verify.py` — Standalone certified verifier (Python standard library + `python-flint`; exact rational parameters, no `float` literals or `float()` calls, no `assert` statements).
- `check_output.txt` — Verbatim output of `python3 -I -B verify.py` on the final `verify.py` (exit code 0, ends with `VERIFIED`).
- `margin_check.py`, `margin_output.txt` — Independent test, not part of the proof (numpy): the final margin and its ingredients are recomputed in floating point from the formulas of the text with separate code (the operator of Lemma 3.3 as a principal-value integral instead of the closed formula).
- `log.md` — Dated UTC work log, including failed and abandoned attempts and cross-checks.
- `README.md` — This file.

## How to run

Requires Python 3 (tested on Python 3.13) and `python-flint` (tested on `0.9.0`). Run on a single core (takes about 1 minute, well under 1 GB RAM):

```bash
python3 -I -B verify.py
```

Optional flags:

- `--alpha 1/10` (or `--alpha 1/8` as a negative control, which exits with code 1 and prints `NOT VERIFIED`)
- `--scale 2` (doubles the outer radial and $\mu$ grid counts)
- `--nsub 32` (1D subdivisions per radial interval in step `[4]`)
- `--prec 256` (increases `arb` working precision in bits; default `128`)
- `--override '{"A_v":"365/1000"}'` (exact rational parameter overrides for negative-control testing)

Running with `python3 -I -B -O verify.py` keeps all proof checks active because every check uses `require()`.

## Sources

Only sources directly opened are listed; older works (Kato 1978, Simon 1979/2005, Leinfelder–Simader 1981, Daubechies 1983, Daubechies–Lieb 1983, Lieb–Yau 1988) are referenced in `PROOF.md` solely as quoted in [1]–[4].

1. R. L. Frank, E. H. Lieb, and R. Seiringer, *Stability of Relativistic Matter with Magnetic Fields for Nuclear Charges up to the Critical Value*, arXiv:math-ph/0610062 (2006). https://arxiv.org/abs/math-ph/0610062
2. E. H. Lieb, M. Loss, and H. Siedentop, *Stability of Relativistic Matter via Thomas–Fermi Theory*, arXiv:cond-mat/9608060 (1996). https://arxiv.org/abs/cond-mat/9608060
3. R. L. Frank, E. H. Lieb, and R. Seiringer, *Hardy–Lieb–Thirring inequalities for fractional Schrödinger operators*, arXiv:math/0610593 (2006). https://arxiv.org/abs/math/0610593
4. R. L. Frank, D. Hundertmark, M. Jex, and P. T. Nam, *The Lieb–Thirring inequality revisited*, arXiv:1808.09017 (2018). https://arxiv.org/abs/1808.09017
5. M. Lewin, E. H. Lieb, and R. Seiringer, *Improved Lieb–Oxford bound on the indirect and exchange energies*, arXiv:2203.12473 (2022). https://arxiv.org/abs/2203.12473
6. Physics Commons problem PC-90641, proposal issue #5082 on `OpenRSI-Foundation/physics-commons` (2026). https://openrsi.foundation/openrsi-physics/#commons/p/PC-90641
7. `sultan11th`, open issue #5359 on `OpenRSI-Foundation/physics-commons` (2026-12-23; commit `ef197ae7d819ab531b951e5889fe3578a03891ab`).
