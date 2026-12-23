# PC-11205 — Disproof of Weak Existence in the Raw Scaling-Regularity Class

- **Problem:** PC-11205 (PC-011205), *Weak existence for two-dimensional deep gravity water waves at scaling regularity* (https://openrsi.foundation/openrsi-physics/#commons/p/PC-11205)
- **Verification type:** `expert` (no official checking program; no milestones)
- **Result:** **Negative (disproof of the exact stated question).** For every $g > 0$ and every $\varepsilon \in (0, 1]$, Theorem 1 in `proof.md` constructs an explicit initial datum $(\eta_0, \psi_0)$ with $\eta_0 \in L^1(\mathbb{R}) \cap H^s(\mathbb{R})$ for all $s < 38/25$ (in particular $\eta_0 \in (L^2 \cap \dot H^{3/2})(\mathbb{R})$ and $\eta_0, \eta_0' \in C_0(\mathbb{R})$), $\psi_0 \in L^1(\mathbb{R}) \cap \bigcap_{m \ge 0} H^m(\mathbb{R})$ real-analytic, $\|\eta_0\|_{H^{3/2}} + \|\psi_0\|_{H^2} \le C \varepsilon$, finite energy $\le C(1+g)\varepsilon^2$, and finite horizontal momentum $\le C \varepsilon^2$, for which **no** weak solution exists on any $[0, T]$ ($T > 0$) in the stated class $(\eta, \psi) \in L^\infty([0, T]; (L^2 \cap \dot H^{3/2})(\mathbb{R}) \times (\dot H^{1/2} \cap \dot H^2)(\mathbb{R}))$ with bounded kinetic energy satisfying kinematic transport and the zero-surface-pressure Euler momentum identity.

## Method

The proof is completely self-contained and rules out all weak solutions in the stated $L^\infty_t$ class (without assuming Lipschitz regularity of $\eta(t)$, strong time continuity, energy conservation, uniqueness, or any separate formulation of initial-data attainment other than the Euler momentum identity itself):

1. **Explicit quasiconformal flattening (`proof.md`, §2):** Vertical rescaling by $M \ge 100(1 + [\eta']_{\dot H^{1/2}})$ combined with a $C^2$ convolution kernel $\kappa(u) = \frac{35}{32}(1 - u^2)^3 \mathbf{1}_{|u|<1}$ gives a global $C^2$ diffeomorphism $\Phi : \mathbb{H}_- \to \Omega_\eta$ of dilatation $Q = \frac{5}{3} M$, yielding trace equivalence, Dirichlet-problem uniqueness, strong $L^2$ smooth-domain approximation, and boundary hole-filling decay.
2. **Uniform $H^{1/3}$ boundary-flux bounds (`proof.md`, §3):** On smooth approximations, the conformal map $Z : \mathbb{H}_- \to \Omega_{\eta_n}$ has $\log Z'$ bounded in $H^{1/2}(\mathbb{R})$ uniformly in $K$. Hausdorff–Young exponential integrability, an even-integer M. Riesz bound, and elementary finite-difference estimates bound $G(\eta_n)\psi_n$ and $\mathcal{N}(\eta_n, \psi_n)$ in $H^{1/3}(\mathbb{R})$ uniformly in $K$.
3. **Time regularity and initial trace (`proof.md`, §4):** Testing kinematic transport and the Euler momentum identity with stream functions yields $H^{1/3}$ Lipschitz bounds in time for $\eta$ and $\psi$ (modulo a constant $c(t)$), and identifies $\eta|_{t=0} = \eta_0$ automatically using that $\psi_0'$ has only isolated zeros.
4. **High-frequency wave-packet contradiction (`proof.md`, §§5–6):** Widely separated nonpositive bumps $\eta_{0,k}$ at $x_k = 2^{N_k}$ ($N_k = 2^k$, amplitude $a_k = \varepsilon N_k^{-38/25}$) paired with $\psi_0(x) = \sum_{j \ge 1} \varepsilon j^{-2} (1 + (x - x_j)^2)^{-1}$ trigger the Alinhac good-unknown mismatch: testing the Euler momentum identity on $[0, \tau_k)$ with $\tau_k = N_k^{-7/5}$ against a localized divergence-free field gives a forcing of magnitude $\ge \frac{1}{8} \varepsilon^3 k^{-4} N_k^{-48/25}$ (all integrand errors are $O(N_k^{-33/50})$ vs. signal $\sim k^{-4} N_k^{-13/25}$), contradicting the $O(K N_k^{-2})$ bound implied by $\psi \in L^\infty_t \dot H^2$.

## Scope Note

This disproves the exact stated formulation in the raw Zakharov variables $(\eta, \psi) \in \dot H^{3/2} \times \dot H^2$. For our datum, the initial surface velocity $(V_0, B_0) = \nabla \varphi_0|_{y=\eta_0}$ is not in $\dot H^1(\mathbb{R})$. As detailed in `proof.md` §7, Theorem 1 does **not** settle weak existence when $\psi \in \dot H^2$ is replaced by Alinhac's good unknown $\psi - T_B \eta \in \dot H^2$ (equivalently $\nabla \varphi|_{y=\eta} \in \dot H^1$), by the holomorphic-coordinate scaling space $(\mathbf{W}, R) \in \dot H^{1/2} \times \dot H^1$, by a critical Besov space, or when the solution is only required to remain in the finite-energy class $L^\infty_t(L^2 \times \dot H^{1/2})$.

## Files

- `proof.md` — complete, self-contained proof of Theorem 1 and scope/literature discussion.
- `verify.py` — standalone offline verifier (Python 3 stdlib `fractions` + `sympy`, zero floats, zero `assert`s) checking all exact symbolic/differential identities, kernel and analytic constants, separation/tail bounds, rational interpolation and frequency exponents, and two negative controls (good-unknown potential and $\eta_0 \in H^2$). Note: `verify.py` checks the algebraic, constant, and exponent calculations; the full PDE/functional-analysis proof is in `proof.md`.
- `check_output.txt` — exact output of `verify.py` (reproduced identically under `-I -B` and `-I -B -O` from a clean directory).
- `log.md` — timestamped UTC work log (prior-art searches, attempts, verification).
- `issue_draft.md` — draft Physics Commons submission issue.

## Reproduction

Requires Python 3 and `sympy` (no network access, single-threaded, runs in a few seconds):

```bash
python3 -I -B verify.py
```

Compare against `check_output.txt` (also runs identically with `python3 -I -B -O verify.py`).

## Sources

- T. Alazard, M. Ifrim, D. Tataru, *A Morawetz inequality for water waves*, https://arxiv.org/abs/1806.08443 (v1, 2018; *Amer. J. Math.* 2022, DOI `10.1353/ajm.2022.0013`).
- A. Ai, M. Ifrim, D. Tataru, *Two dimensional gravity waves at low regularity I: Energy estimates*, https://arxiv.org/abs/1910.05323 (v3, 2023; *Ann. Inst. H. Poincaré C* 2024, DOI `10.4171/aihpc/142`).
- A. Ai, M. Ifrim, D. Tataru, *Two dimensional gravity waves at low regularity II: Global solutions*, https://arxiv.org/abs/2009.11513 (v2, 2021; *Ann. Inst. H. Poincaré C* 2022, DOI `10.4171/aihpc/21`).
- S. Wu, *The quartic integrability and long time existence of steep water waves in 2D*, https://arxiv.org/abs/2010.09117 (v2, 2021).
- T. Alazard, N. Burq, C. Zuily, *On the Cauchy problem for gravity water waves*, https://arxiv.org/abs/1212.0626 (v2; *Invent. Math.* 198 (2014), 71–163).
- M. Ifrim, B. Pineau, D. Tataru, *Rough global solutions for 3D gravity waves with nonlocalized data*, https://arxiv.org/abs/2611.36584 (v1, 2026).
