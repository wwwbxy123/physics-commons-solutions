# PC-11205 — Disproof of Short-Time Weak Existence at Scaling Regularity

- **Problem:** PC-11205 (PC-011205), *Weak existence for two-dimensional deep gravity water waves at scaling regularity* (https://openrsi.foundation/openrsi-physics/#commons/p/PC-11205)
- **Verification type:** `expert` (no official checking program; no milestones)
- **Builds on:** Physics Commons submission #5595 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5595, commit `d99dc7ce208182fcaf19301354e37295a8b150b6`), which proved Theorem 1 alone; this package retains Theorem 1 (with minor wording polish) and adds Theorem 2, Propositions 7.2–7.3, and check groups [5]–[6].
- **Result:** **Negative (disproof of the exact stated question, by two complementary theorems).** For every $g > 0$ and every $\varepsilon \in (0, 1]$:
  1. **Theorem 1 (raw-trace mismatch, completely self-contained; `proof.md`, §§2–6):** Constructs an explicit initial datum $(\eta_0, \psi_0)$ with $\eta_0 \in L^1(\mathbb{R}) \cap H^s(\mathbb{R})$ for all $s < 38/25$ (in particular $\eta_0 \in (L^2 \cap \dot H^{3/2})(\mathbb{R})$, $\eta_0, \eta_0' \in C_0(\mathbb{R})$, $\eta_0 \le 0$), $\psi_0 \in L^1(\mathbb{R}) \cap \bigcap_{m \ge 0} H^m(\mathbb{R})$ real-analytic, $\|\eta_0\|_{H^{3/2}} + \|\psi_0\|_{H^2} \le C \varepsilon$, energy $\le C(1+g)\varepsilon^2$, and horizontal momentum of modulus $\le C \varepsilon^2$, admitting **no** weak solution on any $[0, T]$ ($T > 0$) in the stated class $L^\infty([0, T]; (L^2 \cap \dot H^{3/2})(\mathbb{R}) \times (\dot H^{1/2} \cap \dot H^2)(\mathbb{R}))$ with bounded kinetic energy. Uses zero external PDE theorems.
  2. **Theorem 2 (instantaneous overturning, including good-unknown and holomorphic-scaling data; `proof.md`, §§7–8):** Constructs $\eta_0, \psi_0 \in C^\infty(\mathbb{R})$ (with $\varphi_0 \in C^\infty(\overline{\Omega(0)})$) satisfying $\|\eta_0\|_{H^{3/2}} + \|\psi_0\|_{H^2} + \|V_0\|_{H^1} + \|B_0\|_{H^1} \le \varepsilon$ (where $(V_0, B_0) = \nabla \varphi_0|_{y=\eta_0}$), $\|\mathbf{W}_0\|_{H^{1/2}} + \|(1 + \mathbf{W}_0)^{-1} - 1\|_{H^{1/2}} + \|\log(1 + \mathbf{W}_0)\|_{H^{1/2}} + \|R_0\|_{H^1} \le \varepsilon$, energy $\le \varepsilon^2$, and horizontal momentum of modulus $\le \varepsilon^2$, admitting **no** Eulerian subgraph weak solution on any $[0, T]$ ($T > 0$) in either: (i) $\eta \in L^\infty_t H^{3/2}(\mathbb{R})$, $\partial_x \psi \in L^\infty_t H^{1/2}(\mathbb{R})$ with bounded kinetic energy (covering both the stated class and the surface-velocity good-unknown class $\partial_x \psi = V + (\partial_x \eta) B$ with $V, B \in L^\infty_t H^1$, with no energy inequality and no separate initial-attainment assumption), or (ii) all finite-energy weak subgraph solutions ($\eta \in L^\infty_t L^2$, $u \in L^\infty_t L^2(\Omega(t))$) obeying $\mathcal{H}_g(t) \le \mathcal{H}_g(0)$ and kinematic transport up to $t = 0$. Sole external PDE input: S. Wu, *Invent. Math.* 217 (2019), Theorems 3.1, 3.4, and 3.6 and Proposition 3.3 (`arXiv:1803.08560v1`).

## Method

1. **Explicit quasiconformal flattening (`proof.md`, §2):** Vertical rescaling by $M \ge 100(1 + [\eta']_{\dot H^{1/2}})$ combined with the $C^2$ kernel $\kappa(u) = \frac{35}{32}(1 - u^2)^3 \mathbf{1}_{|u|<1}$ gives a global $C^2$ diffeomorphism $\Phi : \mathbb{H}_- \to \Omega_\eta$ of dilatation $Q = \frac{5}{3} M$, yielding trace equivalence, Dirichlet-problem uniqueness, strong $L^2$ smooth-domain approximation, and boundary hole-filling decay ($\Lambda_Q = 16 \pi^2 Q^2$).
2. **Uniform $H^{1/3}$ boundary-flux bounds and time regularity (`proof.md`, §§3–4):** Conformal-map control of $\log Z'$ in $H^{1/2}(\mathbb{R})$, Hausdorff–Young exponential integrability, an even-integer M. Riesz bound, and finite-difference estimates bound $G$ and $\mathcal{N}$ in $H^{1/3}(\mathbb{R})$ uniformly in $K$. Stream-function tests give $H^{1/3}$ Lipschitz continuity in time and automatically recover $\eta|_{t=0} = \eta_0$ whenever $\{\psi_0' \ne 0\}$ is dense.
3. **High-frequency wave-packet contradiction (Theorem 1, §§5–6):** Nonpositive bumps at $x_k = 2^{N_k}$ ($N_k = 2^k$, $a_k = \varepsilon N_k^{-38/25}$) paired with $\psi_0(x) = \sum_{j \ge 1} \varepsilon j^{-2} (1 + (x - x_j)^2)^{-1}$ trigger the Alinhac good-unknown mismatch at $\tau_k = N_k^{-7/5}$: forcing $\ge \frac{1}{8} \varepsilon^3 k^{-4} N_k^{-48/25}$ (integrand errors $O(N_k^{-33/50})$ vs. signal $\sim k^{-4} N_k^{-13/25}$) against the $O(K N_k^{-2})$ bound from $\psi \in L^\infty_t \dot H^2$.
4. **Exact energy conservation and relative-energy stability (`proof.md`, §7):** Extending the $H^{1/3}$ flux bounds to $\partial_x \psi \in H^{1/2}$ and passing to the limit in the smooth Hadamard shape-derivative formula proves $\mathcal{H}_g(t) = \mathcal{H}_g(0)$ unconditionally (Proposition 7.2). A four-point tubular-neighborhood reflection of the stream function and dynamic pressure, together with the Poisson–Jensen Taylor-sign bound $\bar P \ge M_Z^{-1} \operatorname{dist}(\cdot, \Gamma(t))$, proves a relative-energy Grönwall estimate against any smooth, possibly overturned, embedded conformal solution (Proposition 7.3).
5. **Gentle-crest overturning and superposition (Theorem 2, §8):** Placing a steep ramp of slope $L_k$ atop a logarithmically slow gentle crest inflates $|Z'| \approx \Lambda_k = L_k^{5/2}$ (suppressing the local Taylor coefficient $-\partial_n P$ to $O(\Lambda_k^{-1})$) while keeping all Eulerian and holomorphic critical norms bounded by $\varepsilon_k$. Rescaling by $\sigma_k = \Lambda_k^2 \rho_{2,k}$ bounds Wu's energy uniformly by $E_0$, while the rescaled overturning time is $\hat S_k = 4 / (\varepsilon_k L_k^{3/4}) \ll T_0$ and the acceleration displacement is $O(\varepsilon_k^{-2} L_k^{-1/2}) \cdot (\hat h_k / L_k) \ll \hat h_k / L_k$. The one-sided bound $\bar\eta_k' \ge -1$ yields chord-arc constant $4$, preserving embeddedness through overturning. Superposing inductively at scales $\lambda_k \to 0^+$ and centers $a_k \to +\infty$ yields overturning at $t_k \to 0^+$ with negligible tail relative energy.

## Scope Note

Theorems 1 and 2 settle the exact stated Eulerian-subgraph question in the negative (and Theorem 2 shows the failure persists when replacing raw $\psi \in \dot H^2$ by $(V, B) \in H^1$ or dropping to energy-admissible finite-energy subgraph solutions). As detailed in `proof.md` §9, they do **not** settle: (1) non-graph (overturning-allowed) weak existence at scaling in holomorphic/Riemann-mapping coordinates or for general non-graph domains $\Omega(t)$; (2) weak existence for critical-Besov or uniformly Lipschitz-slope data ($\eta_0' \in L^\infty$, e.g. $\dot B^{3/2}_{2,1}$) paired with the good-unknown condition $\nabla \varphi|_{y=\eta} \in \dot H^1$ (or $\psi - T_B \eta \in \dot H^2$); or (3) energy-increasing finite-energy weak subgraph solutions.

## Files

- `proof.md` — complete proofs of Theorems 1 and 2 (including Propositions 7.2 and 7.3) and scope/literature discussion.
- `verify.py` — standalone offline verifier (Python 3 stdlib `fractions` + `sympy`, zero floats, zero `assert`s) checking all exact symbolic/differential identities, explicit constants, kernel bounds, separation/tail bounds, rational interpolation/frequency/scaling exponents, and three negative controls (good-unknown potential, $\eta_0 \in H^2$, and no gentle crest $\Lambda = 1$). Note: `verify.py` checks the algebraic, constant, and exponent calculations; the full PDE/functional-analysis proof is in `proof.md`.
- `check_output.txt` — exact output of `verify.py` (reproduced identically under `-I -B`, `-I -B -O`, and `-W error -I -B` from a clean directory).
- `log.md` — timestamped UTC work log (prior-art searches, attempts, verification).
- `issue_draft.md` — draft Physics Commons submission issue.

## Reproduction

Requires Python 3.10+ and `sympy` (tested with Python 3.13.18 and SymPy 1.14.0; no network access, single-threaded, runs in a few seconds):

```bash
python3 -I -B verify.py
```

Compare against `check_output.txt` (also runs identically with `python3 -I -B -O verify.py` and `python3 -W error -I -B verify.py`).

## Sources

- T. Alazard, M. Ifrim, D. Tataru, *A Morawetz inequality for water waves*, https://arxiv.org/abs/1806.08443 (v1, 2018; *Amer. J. Math.* 144 (2022), no. 3, 607–699, DOI `10.1353/ajm.2022.0013`).
- A. Ai, M. Ifrim, D. Tataru, *Two dimensional gravity waves at low regularity I: Energy estimates*, https://arxiv.org/abs/1910.05323 (v3, 2023; *Ann. Inst. H. Poincaré C* 43 (2024), no. 3, 541–614, DOI `10.4171/aihpc/142`).
- A. Ai, M. Ifrim, D. Tataru, *Two dimensional gravity waves at low regularity II: Global solutions*, https://arxiv.org/abs/2009.11513 (v2, 2021, abstract inspected; *Ann. Inst. H. Poincaré C* 39 (2022), no. 4, 819–884, DOI `10.4171/aihpc/21`).
- S. Wu, *Wellposedness of the 2D full water wave equation in a regime that allows for non-$C^1$ interfaces*, https://arxiv.org/abs/1803.08560 (v1, 2018; *Invent. Math.* 217 (2019), no. 2, 241–375, DOI `10.1007/s00222-019-00867-4`).
- S. Wu, *The quartic integrability and long time existence of steep water waves in 2D*, https://arxiv.org/abs/2010.09117 (v2, 2021).
- T. Alazard, N. Burq, C. Zuily, *On the Cauchy problem for gravity water waves*, https://arxiv.org/abs/1212.0626 (v1 2012, v2 2014; *Invent. Math.* 198 (2014), no. 1, 71–163, DOI `10.1007/s00222-014-0498-z`).
- M. Ifrim, B. Pineau, D. Tataru, *Rough global solutions for 3D gravity waves with nonlocalized data*, https://arxiv.org/abs/2611.36584 (v1, 2026).
