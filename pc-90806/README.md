# PC-90806: Three-Dimensional Interacting Cubic Dimer Model (Partial Result)

## Result

This package presents a **partial result** on the three-dimensional close-packed cubic dimer model with Boltzmann weight $\exp(\beta_\parallel n_\parallel(D) + \beta_4 n_4(D))$ (covering the pure plaquette model $H = -n_\parallel$ at $(\beta, 0)$, the extended model $H = -n_\parallel + v_4 n_4$ at $(\beta, -\beta v_4)$, and the pure four-dimer-cube model $H = -n_4$ at $(0, \beta_4)$). All proofs are rigorous and unconditional, and every computed bound is verified using exact integer/rational arithmetic or 256-bit `python-flint` `arb` ball arithmetic.

1. **Theorem 1 (Reflection positivity and $f = f^{\mathrm{per}}$):** For all $\beta_\parallel, \beta_4 \ge 0$ and staggered fields $\mathbf{h} \in \mathbb{R}^3$, zero-flux dominance $Z_G(\Phi_\mu = m) \le Z_G(\Phi_\mu = 0)$ holds on every mixed free/periodic even box $G$, and the periodic pressure $p_{L_1, L_2, L_3}^{\mathrm{per}}(\beta_\parallel, \beta_4; \mathbf{h})$ is monotone nonincreasing in each even side length $L_\mu \ge 2$. At $\mathbf{h} = \mathbf{0}$, for every even $L \ge 2$,
   $$0 \le f_L^{\mathrm{per}}(\beta_\parallel, \beta_4) - f(\beta_\parallel, \beta_4) \le \frac{3 \ln C_0(\beta_\parallel, \beta_4)}{L}$$
   uniformly in $\beta_\parallel, \beta_4 \ge 0$ (with $C_0 \in \{2, 6, 8, 24\}$), establishing $f = f^{\mathrm{per}}$ and equality of their one-sided derivatives $\partial^\pm f$.
2. **Theorem 2 (Ground-state cone and instability):** Exact edge and cube defect bounds give $\Delta_\parallel \ge \frac{1}{4}|\Gamma|$, $\frac{1}{2}\Delta_\parallel \le \Delta_4 \le \frac{3}{2}\Delta_\parallel$, and $\beta_\parallel \Delta_\parallel + \beta_4 \Delta_4 \ge \kappa(\beta_\parallel, \beta_4)|\Gamma|$ with $\kappa(\beta_\parallel, \beta_4) = \min(\frac{1}{4}\beta_\parallel + \frac{1}{8}\beta_4, \frac{1}{4}\beta_\parallel + \frac{3}{8}\beta_4)$. Thus the six columnar states are the unique periodic ground states for $v_4 < 2/3$ and for $H = -n_4$. Explicit tube and $2 \times 2 \times 3$ periodic ($n_\parallel / L^3 = 7/12$, $n_4 = 0$) configurations prove the columnar states are not ground states for $v_4 > 5/6$.
3. **Theorem 3 (Low-temperature analyticity and phase structure):** On the open tube domain $\mathcal{U} = \{(\beta_\parallel, \beta_4) \in \mathbb{C}^2 : \kappa(\mathrm{Re}\,\beta_\parallel, \mathrm{Re}\,\beta_4) > 3.862\}$ — containing $\beta > 15.448$ at $v_4 = 0$ and $\beta_4 > 30.896$ for $H = -n_4$ — the free and periodic pressures coincide (including on the mixed-sign wedges $\beta_4 < 0$ ($0 < v_4 < 2/3$) and $\beta_\parallel < 0$ outside the $\beta_\parallel, \beta_4 \ge 0$ regime of Theorem 1, where the factor-by-factor expansion does not apply) and equal $\beta_\parallel + \frac{1}{2}\beta_4 + g(\beta_\parallel, \beta_4)$ with $g$ holomorphic on $\mathcal{U}$ (hence $C^\infty$, zero latent heat). At $v_4 = 0$, $f(\beta) = \beta + u^6 + O(u^8)$ ($u = e^{-\beta}$) on $\{|u| < e^{-15.448}\}$. For all real $(\beta_\parallel, \beta_4) \in \mathcal{U} \cap \mathbb{R}^2$, $Z_L^{\mathrm{per}} = 6 e^{L^3(\beta_\parallel + \frac{1}{2}\beta_4 + g)}(1 + O(L^3 e^{-\delta L}))$, $K_L^{-1} = O(L^6 e^{-2\delta L}) \to 0$, $\lim_{L \text{ even}} C_L = m_*^2 > 0.996454$, and there are six distinct exponentially clustering extremal DLR Gibbs measures.
4. **Theorem 4 (Closed-form RP and certified transfer-matrix bounds):** Explicit RP lower bounds on $L^{-3}\langle n_\parallel \rangle$ and $L^{-3}\langle n_4 \rangle$, integrated pressure lower bounds, and certified Collatz–Wielandt upper bounds on $\mathbb{T}_4^2$ and $\mathbb{T}_2 \times \mathbb{T}_4$ give two-sided pressure tables, latent-heat upper bounds across $(0, 15.448]$ (e.g. $< 0.677581$ at $\beta = 0.597$ and $< 0.000548$ at $\beta = 5$), $\limsup_{L \text{ even}} C_L(0) < 0.06172413$, and $\limsup_{L \text{ even}} C_L(\beta) < 0.842813$ uniformly on $\beta \in [0, 1/2]$.

**Open questions:** The main Task (whether $\partial^+ f(\beta_c) > \partial^- f(\beta_c)$ at some $\beta_c \in (0, \infty)$), Milestone 1 ($\lim_{L \text{ even}} C_L(\beta) = 0$ on $[0, \beta_-]$, including $\beta = 0$), positive latent heat for $H = -n_4$, global analyticity away from one point, and ground states on $v_4 \in [2/3, 5/6]$ remain open.

## Method

Theorem 1 expands crossing plaquette and cube weights into a real symmetric slice transfer matrix $C$, combines $\ell_p$-norm monotonicity with RP Cauchy–Schwarz, and closes periodic cuts using a deterministic height-greedy 1D/2D balanced cap-repair lemma together with sequential inflation and cutting. Theorem 2 combines an exact disagreement-edge identity with exhaustive classification of the $108$ partial matchings of $Q_3$. Theorem 3 builds a self-contained Kotecký–Preiss expansion (via Penrose's tree-graph inequality) and truncated symmetric Pirogov–Sinai dilution for dual-face contours, using canonical BFS word counting, the $Q_3$ opposite-corner cutset lemma, Mayer–Vietoris connectedness of inner collars, and complex-field tilting. Theorem 4 combines single-factor RP toggling, a self-contained proof of Schrijver's permanent bound, equitable orbit-reduced Collatz–Wielandt bounds on $\mathbb{T}_4^2$ and $\mathbb{T}_2 \times \mathbb{T}_4$, and a majorization polytope bound.

## Files

- `PROOF.md` — full self-contained proofs of Theorems 1–4, relation to earlier work, open barriers, and Appendix A (Loomis–Whitney and Schrijver bounds).
- `verify.py` — standalone verification script (Python 3 standard library plus `python-flint`; zero `assert` statements; zero floating-point literals or calls).
- `check_output.txt` — exact stdout recorded from `verify.py` (ending with `VERIFIED`).
- `README.md` — this summary.
- `log.md` — dated UTC work log, opened source inventory with SHA-256 digests, and failed attempts.

## How to Run

Requires Python 3 with `python-flint` (tested with Python 3.13.18 and `python-flint` 0.9.0; runtime about 16–35 s on a single CPU core depending on CPU load and niceness, well under 1 GB RAM). From the directory containing these files (replacing `python3` with the explicit interpreter path if `python-flint` is installed in a virtual environment):

```sh
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I -B -W error verify.py
```

Running with `-O` produces byte-identical stdout; passing any extra CLI argument exits with status `2` and empty stdout.

## Sources

- [1] F. Alet, G. Misguich, V. Pasquier, R. Moessner, and J. L. Jacobsen, "Unconventional continuous phase transition in a three dimensional dimer model", *Phys. Rev. Lett.* 97, 030403 (2006), `doi:10.1103/PhysRevLett.97.030403`, `arXiv:cond-mat/0603499v2` (24 Jul 2006).
- [2] D. Charrier and F. Alet, "Phase diagram of an extended classical dimer model", *Phys. Rev. B* 82, 014429 (2010), `doi:10.1103/PhysRevB.82.014429`, `arXiv:1005.2522v1` (14 May 2010).
- [3] G. J. Sreejith, S. Powell, and A. Nahum, "Emergent SO(5) symmetry at the columnar ordering transition in the classical cubic dimer model", *Phys. Rev. Lett.* 122, 080601 (2019), `doi:10.1103/PhysRevLett.122.080601`, `arXiv:1803.11218v1` (29 Mar 2018).
- [4] A. Giuliani and E. H. Lieb, "Columnar Phase in Quantum Dimer Models", *J. Phys. A* 48, 235203 (2015), `doi:10.1088/1751-8113/48/23/235203`, `arXiv:1502.02254v3` (1 May 2015).
- [5] M. Biskup and R. Kotecký, "Forbidden gap argument for phase transitions proved by means of chessboard estimates", `arXiv:math-ph/0505011v2` (20 Sep 2005).
- [6] S. Friedland and U. N. Peled, "Theory of Computation of Multidimensional Entropy with an Application to the Monomer-Dimer Problem", `arXiv:math/0402009v1` (1 Feb 2004).
- [7] M. Laurent and A. Schrijver, "On Leonid Gurvits's proof for permanents", `https://homepages.cwi.nl/~lex/files/perma5.pdf`.
- [8] L. Taggi, "Uniformly positive correlations in the dimer model and phase transition in lattice permutations in $\mathbb{Z}^d$, $d > 2$, via reflection positivity", `arXiv:1909.06558v4` (24 Nov 2026); earlier version published as "Uniformly Positive Correlations in the Dimer Model and Macroscopic Interacting Self-Avoiding Walk in $\mathbb{Z}^d$, $d \ge 3$", *Commun. Pure Appl. Math.* 75(6), 1183–1236 (2022; online 2021), `doi:10.1002/cpa.22016` (only the `arXiv:1909.06558v4` revision was opened directly; cited strictly for context and not used logically).
