# PC-12220: Symmetric Rotational Diamond Waves Approaching a Nonuniform Shear Flow

- **Problem:** PC-12220 (`PC-012220`) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-12220
- **Claim:** `full solution` (affirmative nonlinear construction under standard strict monotonicity with $U_0'(-1) = 0$, paired with a necessary condition and non-existence theorem when $U'(-d) \neq 0$ or $U$ is strictly decreasing in the fixed-parameter flattened $C^1 \times C^2$ regime)
- **Official checker:** `no checking program for this problem`

## Summary of Results

1. **Theorem 1.1 (Existence of converging symmetric rotational diamond waves).** Fix $d = 1$, $r = \frac{4}{5}$, and any integer $s \ge 6$. There exists $\kappa_*(s) \in (0, \frac{1}{5}]$ such that for every fixed $\kappa \in (0, \kappa_*(s))$, with $k_0 = 2\kappa$, $L_x = 2\pi/\kappa$, $L_y = 5\pi/(2\kappa)$, fixed $h(q) = L_x^2/(2q^2)$ on $(0, \infty)$, fixed Bernoulli offset $Q = 0$, and the triad-resonant constants $g, T > 0$ matching modes $(2\kappa, 0)$ and $(\kappa, \frac{4}{5}\kappa)$, there is a family $\{(\mathbf{u}_\varepsilon, p_\varepsilon, \eta_\varepsilon)\}_{\varepsilon \in (0, \varepsilon_0)}$ of classical $(+)$-symmetric steady 3D capillary-gravity Euler–Lortz solutions in $C^{s-2} \times C^{s-2} \times C^{s-1}$ (flattened $H^s \times H^s \times H^{s+1}$) converging to $(U_0(z), 0, 0)$ and $\eta = 0$ as $\varepsilon \to 0^+$. Here $U_0(z) = 3(1 + \xi(z)^2)/(3 + \xi(z)^2)$ with $2\arctan(\xi) - \sqrt{3}\arctan(\xi/\sqrt{3}) = k_0(z + 1)$ is real-analytic and satisfies $U_0 > 0$ on $[-1, 0]$, $U_0' > 0$ on $(-1, 0]$, $U_0'(-1) = 0$, and $U_0''(-1) = \frac{4}{3} k_0^2 > 0$. The free surface has exact horizontal period group $\Lambda^\diamond = \mathbb{Z}(L_x/2, L_y/2) + \mathbb{Z}(L_x/2, -L_y/2)$, satisfies $(\mathbf{v} \cdot \nabla')\eta_\varepsilon \not\equiv 0$ for all $\mathbf{v} \neq 0$, and expands as
   $$
   \eta_\varepsilon(x, y) = a_\varepsilon + \delta_\varepsilon \big(\cos(2\kappa x) + \varepsilon \cos(\kappa x)\cos(\tfrac{4}{5}\kappa y) + \tilde\eta_{\perp, \varepsilon}(x, y)\big),
   $$
   with $\delta_\varepsilon = \sigma_\varepsilon \varepsilon^2$, $\sigma_\varepsilon \in [\sigma_* - \frac{1}{200}, \sigma_* + \frac{1}{200}] \subset (-\frac{1}{50}, -\frac{1}{200})$, $\sigma_* = -\frac{24300}{2325869} \in (-0.010447708, -0.010447707)$, $|a_\varepsilon| \le C \varepsilon^4$, $\|\tilde\eta_{\perp, \varepsilon}\|_{H^s(\mathbb{T}^2)} \le C \varepsilon^2$, and $\|\tilde\eta_{\perp, \varepsilon}\|_{H^{s+1}(\mathbb{T}^2)} \le C \varepsilon$.
2. **Corollary 1.2.** Gives (a) a zero-mean-elevation variant ($\langle \eta_\varepsilon \rangle_{\mathbb{T}^2} = 0$ with Bernoulli offset $|Q_\varepsilon| \le C \varepsilon^4$ and $h$ unchanged) and (b) dimensional rescaling to arbitrary constant density $\varrho > 0$, gravity $g_{\mathrm{phys}} > 0$, and surface tension $T_{\mathrm{phys}} > 0$.
3. **Theorem 1.3 (Necessary condition and non-existence).** For fixed $d, L_x, L_y, g, T > 0$ and any strictly positive, strictly monotone $U \in C^1([-d, 0])$, any sequence of non-flat, $(+)$-symmetric, $\Lambda$-periodic $C^2$ solutions in the Lortz–Clebsch class (with $h_n(q) = L_x^2/(2q^2) + C_{0, n}$ on $I_U$, allowing $C_{0, n}, Q_n$ and $h_n$ outside $I_U$ to vary) converging in flattened $C^1 \times C^2$ forces a nonempty 2D resonant set $N_{\mathrm{2D}}(U)$ and the cubic identity $E_0(z) = c_0 U(z)^3$ on $[-d, 0]$. Hence $U \in C^\infty([-d, 0])$, $U'(-d) = 0$, $U' > 0$ on $(-d, 0]$, and $\frac{4}{3} k_{\min}^2 U(-d) \le U''(-d) \le \frac{4}{3} k_{\max}^2 U(-d)$; in the single-mode case, $k_0 d < z_* = \pi(8 - 3\sqrt{3})/12 \in (0.734045579217, 0.734045579218)$ and $U(z) = U(-d) U_{0, k_0}(z)$. In particular, no such sequence exists when $U'(-d) \neq 0$ (hence when $U' \neq 0$ on $[-d, 0]$), when $U$ is strictly decreasing, or when $N_{\mathrm{2D}}(U) = \emptyset$.
4. **Proposition 1.4.** Lifts the leading-order two-dimensionality theorem of Svensson Seth, Varholm, Wahlén, and Weber [1, Theorem 3.1] (without imposing the Lortz–Clebsch ansatz) from $C^2$ curves of $C^2$ solutions with $U \in C^2$ to arbitrary converging sequences in flattened $C^1 \times C^2$ with non-constant positive $U \in C^1([-d, 0])$.

**Key scope limits (see `proof.md`, Section 1.3):** Theorem 1.1 yields an indexed family via Brouwer's fixed-point theorem (continuity or $C^2$ smoothness in $\varepsilon$ is not claimed), applies to the specific profile $U_0$ with $U_0'(-1) = 0$ at $r = \frac{4}{5}$ and $\kappa \in (0, \kappa_*(s))$ (not uniform as $s \to \infty$, so $C^\infty$ spatial regularity is not claimed), and fixes $h(q) = L_x^2/(2q^2)$ on all of $(0, \infty)$. Theorem 1.3 and Proposition 1.4 assume fixed $(d, L_x, L_y, g, T)$, $C^2$ solutions, $U \in C^1([-d, 0])$, and flattened $C^1 \times C^2$ convergence; weaker topologies, varying $L_{x, n}$ with fixed $h$, and non-Lortz sequences with $N_{\mathrm{2D}}(U) \neq \emptyset$ are outside Theorem 1.3.

## Method

With $V = L_x / q$ and $\Theta = V \tau$, the Lortz–Clebsch condition $\nabla \times \mathbf{u} = -(L_x^2/q^3)\nabla q \times \nabla \tau$ becomes $\nabla \times (\mathbf{u} - V \nabla \Theta) = 0$. Integrating around closed streamlines yields the exact identity $\int_0^q |\mathbf{u} - V \mathbf{e}_1|^2\,d\tau = C_\Gamma = \text{const}$ (Proposition 2.2(a)), which absorbs arbitrary $x$-independent streaks $U(y, z)\mathbf{e}_1$ to all orders. Passing to the blow-up limit via a Rellich identity and Liouville's streamline-flux formula proves Proposition 1.4 and Theorem 1.3. For Theorem 1.1, writing $\mathbf{u} = V \mathbf{e}_1 + \delta \mathbf{m}/V$ gives a rescaled flattened system (S1)–(S7) with no derivative loss at $U_0 = U_{0, k_0}$: an $O(\varepsilon^2)$ transverse streak $V_\varepsilon - U_0 \approx \varepsilon^2 v_1 \cos(2\kappa_2 y)$ ($v_1 = -\frac{1350}{25559}$) and an induced $(2, 2)$ mode ($e_1 = -\frac{331875}{4191676}$) cancel the $O(\varepsilon^6)$ Reynolds-stress curl of the $O(\varepsilon^3)$ $(1, 1)$ mode. The proof closes in integer Sobolev spaces $H^s$ ($s \ge 6$) without Nash–Moser iteration using a nested two-norm Banach contraction (inner contraction factor $\frac{100}{123} + C_m \kappa \le \frac{21}{25}$ at $r = \frac{4}{5}$), integer-Sobolev trace interpolation, and Brouwer's fixed-point theorem on the $2 \times 2$ bifurcation system ($c_1 = \frac{2275}{3362}$, $c_2 = \frac{303750}{42964679}$).

## Files

- `proof.md` — complete self-contained proof, prior-art comparison table (Section 1.4), and references.
- `verify.py` — standalone offline exact/interval verifier (Python `fractions`, SymPy, and `python-flint` 128-bit `arb`; zero floating-point literals, zero `float()` calls, zero `assert` statements).
- `check_output.txt` — exact stdout of `verify.py` (verified byte-identical across four isolated single-threaded runs with empty stderr).
- `log.md` — UTC-timestamped research, literature-check, exploratory-computation, and verification log.
- `issue_draft.md` — draft Physics Commons submission issue.

## Sources Used

1. D. Svensson Seth, K. Varholm, E. Wahlén, J. Weber, *Rigidity of symmetric doubly-periodic water waves near shear flows*, Nonlinearity 39 (2026), no. 3, 035015, DOI `10.1088/1361-6544/ae49d8`, arXiv:2504.20221v1, https://arxiv.org/abs/2504.20221.
2. S. V. Haziot, V. M. Hur, W. Strauss, J. F. Toland, E. Wahlén, S. Walsh, M. H. Wheeler, *Traveling water waves — the ebb and flow of two centuries*, Quart. Appl. Math. 80 (2022), no. 2, 317–401, DOI `10.1090/qam/1614`, arXiv:2109.09208v1, https://arxiv.org/abs/2109.09208.
3. D. S. Seth, K. Varholm, E. Wahlén, *Symmetric doubly periodic gravity-capillary waves with small vorticity*, Adv. Math. 447 (2024), 109683, DOI `10.1016/j.aim.2024.109683`, arXiv:2204.13093v3, https://arxiv.org/abs/2204.13093.
4. J. Weber, *On travelling water waves with general vorticity*, Séminaire Laurent Schwartz — EDP et applications, Année 2025–2026, Exposé no. VIII, 1–11 (2026), DOI `10.5802/slsedp.187`, https://doi.org/10.5802/slsedp.187.
5. D. Nilsson, E. Wahlén, J. Weber, *Three-dimensional steady Euler flows with irrational invariant tori: non-flat walls and water waves*, arXiv:2612.39691v1 (unrefereed; context only, not a premise), https://arxiv.org/abs/2612.39691.
6. B. Hilder, G. To, E. Wahlén, *Global bifurcation of doubly periodic gravity-capillary waves on Beltrami flows*, arXiv:2607.03282v2 (unrefereed; context only, not a premise), https://arxiv.org/abs/2607.03282.
7. J. Li, S. Yang, *Hydroelastic waves near shear flows*, arXiv:2609.21778v1 (unrefereed; context only, not a premise), https://arxiv.org/abs/2609.21778.

## Reproduction

Requires Python 3 (tested with 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0). Run offline from this directory:

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

Expected runtime is roughly 30 seconds on one CPU core, with exit code 0, empty stderr, and stdout matching `check_output.txt`.
