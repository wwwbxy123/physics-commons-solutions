# PC-10881: BKT Transition of the Two-Dimensional Random-Phase XY Model on the Nishimori Line

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-10881

## Result Summary

We give an independent, complete, self-contained proof (**full solution**; PC-10881 has no separate milestones) of the exact finite-volume statement of PC-10881 (and Question 2 of Garban and Spencer, arXiv:2109.01617v3, Section 6), showing that the two-dimensional random-phase XY model with von Mises bond disorder undergoes a Berezinskii–Kosterlitz–Thouless transition to a quasi-long-range-ordered phase at large inverse temperature along the Nishimori line $u = \beta$. See **Prior Unrefereed Work** below for disclosure of the earlier unrefereed preprint by Goel (2026), over which we do not claim priority for the qualitative infinite-volume or large-torus BKT transition.

Specifically (**Theorem 1.1** in `proof.md`), with explicit constants
$$\beta^* = 2 \times 10^8, \qquad c(\beta) = \frac{1}{2}, \qquad \eta(\beta) = \frac{6 \times 10^6}{\beta}$$
(so $0 < \eta(\beta) \le 3/100$ for all $\beta \ge \beta^*$), for every $\beta \ge \beta^*$, every finite subset $\Lambda \subset \mathbb{Z}^2$ (in particular, every finite box) with free boundary conditions, and every $x, y \in \Lambda$ with $B((x+y)/2, 2|x-y|) \subset \Lambda$,
$$\mathbb{E}_\beta\big[\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}\big] \ge \frac{1}{2}\,(1 + |x - y|)^{-\eta(\beta)}.$$
The statement holds simultaneously for every $\ell_q$ norm ($1 \le q \le \infty$, including $\ell_1$, $\ell_2$, and $\ell_\infty$), for either open or closed lattice balls $B(z, R)$, and also if $(x+y)/2$ is rounded to any lattice site within $\ell_\infty$-distance $1/2$.

For completeness, **Proposition 1.2** also gives a short self-contained complex-translation upper bound $|\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}| \le 2(1 + |x - y|)^{-1/(100\beta)}$ for all $\beta \ge 1$, confirming absence of true long-range order and sharpness of the $O(1/\beta)$ scaling of $\eta(\beta)$ up to multiplicative constants. Combined with the known small-$\beta$ exponential decay, this establishes the transition to quasi-long-range order. (As noted in Remark 1.3, the Messager–Miracle-Solé–Pfister inequality also implies the same lower bound for the disorder-free 2D XY model.)

## Prior Unrefereed Work (Goel 2026)

After the initial version of this proof was completed, independent verification identified a prior unrefereed preprint by Dave Goel, *Berezinskii-Kosterlitz-Thouless Superfluid Transition Proven for Dilute 2D Continuum Bose Gases*, Zenodo concept DOI `10.5281/zenodo.25435166` (v1 `10.5281/zenodo.25435167`, 2026-12-20; v2 `10.5281/zenodo.25448979`, 2026-12-20; v3 `10.5281/zenodo.25563869`, 2026-12-23; https://zenodo.org/records/25563869 ; https://mathpreprints.org/AYKPQ.QGWNY ), with a Lean 4 formalization registered on Palomar as `PALOMAR-2026-12-23-000012` v1 (`2026-12-23T00:45:08Z`, https://palomar-registry.org/entry?id=PALOMAR-2026-12-23-000012&version=1 , `BoseGas2D.Planar.nishimori_line`; the Lean 4 proof was not independently re-run by us). It post-dates the 2026-12-05 PC-10881 catalog check and has not been submitted to Physics Commons.

- **What Goel (2026) already reports:** Section 10, Corollary 10.1 reports, for the same 2D von Mises random-phase XY model on the Nishimori line $u = \beta$, two-sided power-law bounds $c_\epsilon (1 + \operatorname{dist}(a, b))^{-\epsilon} \le \overline C_{ab} \le C_\beta (1 + \operatorname{dist}(a, b))^{-c_\beta}$ (for every $\epsilon > 0$ and all sufficiently large $\beta$) on sufficiently large square tori and in the limit along free boxes exhausting $\mathbb{Z}^2$ (plus monotonicity in $\beta$, existence of the free-box limit, positive twist response, and small-$\beta$ exponential bounds). Theorem 2.1(2) uses observations in a ball of radius $C(1 + D)$ about $a$ for an unspecified constant $C$, with non-explicit constants and no stated $\eta(\beta) = O(1/\beta)$ scaling. We do **not** claim priority over Goel (2026) for the qualitative infinite-volume or large-torus BKT transition.
- **What this submission provides:** An independent, self-contained proof (written without consulting or using Goel 2026; only public metadata and the statements of Theorem 2.1 and Corollary 10.1 were inspected afterward, and no argument was copied or adapted) of the exact literal finite-volume statement of PC-10881 for all finite subsets $\Lambda \subset \mathbb{Z}^2$ with $B((x+y)/2, 2|x-y|) \subset \Lambda$ (all $\ell_q$ norms, open or closed balls, and rounded centers), with explicit $\beta^* = 2 \times 10^8$, $c(\beta) = 1/2$, explicit $\eta(\beta) = 6 \times 10^6 / \beta = O(1/\beta)$, and the explicit quenched upper bound $2(1 + |x - y|)^{-1/(100\beta)}$ for all $\beta \ge 1$.

## Method

1. **Nishimori variational bound (Lemma 2.1):** Gauge invariance along $u = \beta$ and Cauchy–Schwarz reduce the quenched correlation to $|\mathbb{E}_\beta[f(\omega)]|^2$ under i.i.d. von Mises edge phases $\omega_e$, for any unit-modulus, $2\pi$-periodic, Borel-measurable, gauge-covariant estimator $f$.
2. **Holonomy-unwrapping estimator and explicit staircase flow (Lemmas 4.1–4.3):** Inside a sub-rectangle $\Lambda_0 \subseteq \Lambda$ of $\ell_\infty$-half-width $\frac{7}{8}\|x-y\|_\infty$, we combine a monotone staircase path $\gamma$ from $x$ to $y$ and an explicit rational dual function $h$ (producing a unit flow $J = \mathbf{1}_\gamma - d^* h$ with $|J_e| \le 192 / \operatorname{dist}_\infty(\bar e, \{x, y\})$) with an integer-valued 2-cochain $K(\alpha)$ computed strictly from the gauge-invariant wrapped plaquette holonomies $\alpha_p = \operatorname{wrap}((d\omega)_p)$.
3. **Multiscale vortex neutralization (Lemmas 5.1–5.2, 6.1–6.4):** On doubly exponential scales $s_j = s_{j-1}^{12}$ ($s_0 = 2^{16 k_0}$, $k_0 = \lfloor \beta / 10^5 \rfloor$), logarithmic cutoffs of Dirichlet energy $\le 10/\log(b/a)$ and a deterministic pigeonhole clustering rule yield an odd, strictly local $K(\alpha)$. In the true gauge, $\Delta K = K(\alpha) - K^{\mathrm{true}}$ decomposes into odd, finite-range, integer-valued neutral dipoles and rare frozen residuals, with interior residual probability $\le s_j^{-300}$ closed via a von Mises sub-Gaussian bound (Lemma 3.1) and Bernstein's inequality (Lemma 3.2).
4. **One-dependent transfer-operator bound (Lemma 3.3, Section 7):** Partitioning $E(\Lambda_0)$ into $2N + 1 = O(\log \|x-y\|_\infty)$ disjoint dyadic shells around $x$ and $y$ plus one middle region factors $f(\omega) = \prod_{m=0}^{2N-1} W_m(\xi_m, \xi_{m+1})$ with $|W_m| = 1$, $\operatorname{Im} \mathbb{E}_\beta[W_m] = 0$, and $\mathbb{E}_\beta[|W_m - 1|^2] \le 250{,}000/\beta$. A Hilbert–Schmidt $L^2$ contraction gives $|\mathbb{E}_\beta[f(\omega)]| \ge (1 - 3\varepsilon^2)^{2N} \ge e^{-8 N \varepsilon^2}$ directly for von Mises noise, without a Villain reduction or independence between the flow and vortex terms.

## Files

- `proof.md` — complete, self-contained proof of Theorem 1.1 and Proposition 1.2.
- `verify.py` — standalone, offline, exact-arithmetic companion verifier (Python 3 standard library only: `fractions.Fraction` and `int`; zero floats, zero external dependencies, zero `assert` statements). Certifies rational enclosures of $\pi$, $\log 2$, and $e$, every numerical inequality in `proof.md`, and deterministic finite-instance/combinatorial checks (including Lemma 6.3 at the lower-bound scale floor $s_0 = 2^{256}$, i.e. $k_0 = 16$, whereas $s_0 \ge 2^{32{,}000}$ for $\beta \ge \beta^*$, plus negative checks).
- `check_output.txt` — exact stdout of `verify.py`.
- `log.md` — timestamped (UTC) research and verification log.
- `issue_draft.md` — draft Physics Commons solution issue.

## Reproduction

PC-10881 has `verification: expert` (no official checking program). To run the standalone companion verifier offline from this directory (Python 3.10+, standard library only):

```bash
python3 -I -B verify.py
```

Running with `-O` (`python3 -I -B -O verify.py`) produces byte-identical output matching `check_output.txt`.

## Sources

- C. Garban and T. Spencer, *Continuous symmetry breaking along the Nishimori line*, Journal of Mathematical Physics **63**, 093302 (2022), DOI: `10.1063/5.0087024`, https://arxiv.org/abs/2109.01617 (arXiv:2109.01617v3).
- V. Alba, A. Pelissetto, and E. Vicari, *Magnetic and glassy transitions in the square-lattice XY model with random phase shifts*, Journal of Statistical Mechanics: Theory and Experiment **2010**, P03006 (2010), DOI: `10.1088/1742-5468/2010/03/P03006`, https://arxiv.org/abs/1001.3737 (arXiv:1001.3737).
- D. Goel, *Berezinskii-Kosterlitz-Thouless Superfluid Transition Proven for Dilute 2D Continuum Bose Gases*, unrefereed preprint, Zenodo concept DOI: `10.5281/zenodo.25435166` (v1: `10.5281/zenodo.25435167`, 2026-12-20; v2: `10.5281/zenodo.25448979`, 2026-12-20; v3: `10.5281/zenodo.25563869`, 2026-12-23, https://zenodo.org/records/25563869 ; also https://mathpreprints.org/AYKPQ.QGWNY ); Palomar entry `PALOMAR-2026-12-23-000012` v1 (`2026-12-23T00:45:08Z`, https://palomar-registry.org/entry?id=PALOMAR-2026-12-23-000012&version=1 , `BoseGas2D.Planar.nishimori_line`; Lean 4 proof not independently re-run by us). Disclosed as prior unrefereed work only; not used in the proof.
