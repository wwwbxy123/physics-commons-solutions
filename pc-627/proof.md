# Global and Sharpened Directional-Coupling Comparisons for the Anisotropic 3D Ising Model

This document proves a self-contained partial result for Physics Commons problem **PC-627** (3D Ising collection, block **B6**: Universality across couplings). It builds on and extends the qualitative directional-derivative methods of Aizenman and Grimmett (1991), Bezuidenhout, Grimmett, and Kesten (1993), and Grimmett (1994, §1, (1.1), (1.3)--(1.4)), and the accepted quantitative random-cluster submissions of Huai-Ming Yu (#4685) and Feng-Yuan Kuang (#5389).

---

## 1. Model, Statement of Results, Scope, and Prior-Art Comparison

### 1.1. Model and notation

Let $\mathbb{Z}^3$ be the simple-cubic lattice with standard basis vectors $e_1, e_2, e_3$. For an integer $L \ge 3$, let $\mathbb{T}_L^3 = (\mathbb{Z}/L\mathbb{Z})^3$ be the simple-cubic torus of side $L$. For an integer $N \ge 1$, let $\Lambda_N = [-N, N]^3 \cap \mathbb{Z}^3$ be the centered box of side $2N+1$. A nearest-neighbor undirected edge $e = \{u, v\}$ is parallel to axis $a(e) \in \{1, 2, 3\}$ when $u - v = \pm e_{a(e)}$.

Each site $x$ carries a spin $\sigma_x \in \{-1, +1\}$. Following the problem statement, at inverse temperature $\beta > 0$ and direction-dependent couplings $J = (J_1, J_2, J_3) \in (0, \infty)^3$, each undirected bond $e$ parallel to axis $i$ contributes $-J_i \sigma_x \sigma_y$ to the Hamiltonian, corresponding to dimensionless coupling $K_i = \beta J_i > 0$. More generally, on a finite graph $G = (V, E)$ with positive edge couplings $K = (K_e)_{e \in E}$ and nonnegative dimensionless external field $h \ge 0$, the Ising Boltzmann weight of $\sigma \in \{-1, +1\}^V$ is
$$
w_{G, K, h}(\sigma) = \exp\!\Bigl(\sum_{e = \{u, v\} \in E} K_e \sigma_u \sigma_v + h \sum_{x \in V} \sigma_x\Bigr),
$$
with partition function $Z_{G, K, h} = \sum_\sigma w_{G, K, h}(\sigma)$ and expectation $\langle F \rangle_{G, K, h} = Z_{G, K, h}^{-1} \sum_\sigma F(\sigma) w_{G, K, h}(\sigma)$. When $h > 0$, we equivalently adjoin a single ghost vertex $g \notin V$, set $V_h = V \cup \{g\}$ and $E_h = E \cup \{\{x, g\} : x \in V\}$ with $K_{\{x, g\}} = h$ for all $x \in V$, and keep zero external field on $V_h$; by global spin-flip symmetry $\sigma \mapsto -\sigma$,
$$
\langle \sigma_x \rangle_{G, K, h} = \langle \sigma_x \sigma_g \rangle_{G_h, K, 0}, \qquad
\langle \sigma_x \sigma_y \rangle_{G, K, h} = \langle \sigma_x \sigma_y \rangle_{G_h, K, 0}.
$$
More generally, when site-dependent nonnegative external fields $(h_x)_{x \in V}$ are specified or plus boundary conditions are imposed (so at least one coupling to $g$ is strictly positive), we set $V_h = V \cup \{g\}$ with $K_{\{x, g\}} = h_x$ plus any boundary-pin couplings; we write $V_0 = V$ only when every site field vanishes and no plus/wired boundary is present, and omit $h$ from the subscript when $h = 0$. On a finite box $\Lambda_N$, the superscript $\mathrm{free}$ denotes the above measure on the induced graph of $\Lambda_N$, and the superscript $+$ denotes the same model with all spins in $\mathbb{Z}^3 \setminus \Lambda_N$ fixed to $+1$ (equivalently, each vertex $x \in \Lambda_N$ is coupled to a single ghost vertex $g$ by $h + \sum_{y \in \mathbb{Z}^3 \setminus \Lambda_N,\, y \sim x} K_{\{x, y\}}$).

Throughout, set
$$
r_e := e^{2 K_e} > 1, \qquad p_e := 1 - e^{-2 K_e} = 1 - r_e^{-1} \in (0, 1), \qquad r_h := e^{2 h} \ge 1,
$$
and for a vector of axis couplings $K = (K_1, K_2, K_3)$, write $r = (r_1, r_2, r_3)$ with $r_a = e^{2 K_a}$. Note that all hyperbolic functions at doubled argument are exact rational functions of $r_e$:
$$
t(r) := \frac{r^2 - 1}{r^2 + 1} = \tanh(2K), \qquad
s(r) := \frac{r^2 - 1}{2r} = \sinh(2K), \qquad
c(r) := \frac{r^2 + 1}{2r} = \cosh(2K),
$$
for $r = e^{2K} \ge 1$, while $\tanh(K) = (r - 1)/(r + 1)$, $\sinh^2(K) = (r - 1)^2 / (4r)$, and $\cosh^2(K) = (r + 1)^2 / (4r)$.

For the zero-field $q = 2$ Fortuin--Kasteleyn (FK) random-cluster measure $\phi_{G, K}$ on bond configurations $\omega \in \{0, 1\}^E$, each $\omega$ has weight proportional to $2^{k(\omega)} \prod_{e : \omega_e = 1} (e^{2 K_e} - 1)$, where $k(\omega)$ is the number of connected components of $(V, \{e : \omega_e = 1\})$ including isolated vertices. Write $I_e(\omega) = \omega_e$.

For a differentiable observable $\Phi(K)$, write $D_e \Phi = \partial_{K_e} \Phi$ and $D_i \Phi = \sum_{e \parallel i} \partial_{K_e} \Phi$. We call the benchmark box of #4685 and #5389
$$
\mathcal{B} := [K_L, K_H]^3, \qquad K_L := \frac{1}{2} \log\!\frac{3}{2}, \qquad K_H := \frac{1}{2} \log\!\frac{8}{5},
$$
corresponding to $r_e \in [3/2, 8/5]$ and $p_e \in [1/3, 3/8]$. For an ordered pair of coordinate vectors $r^{\mathrm{lo}} = (r_1^{\mathrm{lo}}, r_2^{\mathrm{lo}}, r_3^{\mathrm{lo}})$ and $r^{\mathrm{hi}} = (r_1^{\mathrm{hi}}, r_2^{\mathrm{hi}}, r_3^{\mathrm{hi}})$ with $1 < r_a^{\mathrm{lo}} \le r_a^{\mathrm{hi}}$, we write $K^{\mathrm{lo}} \le K \le K^{\mathrm{hi}}$ to mean $K_{a(e)}^{\mathrm{lo}} \le K_e \le K_{a(e)}^{\mathrm{hi}}$ (equivalently $r_{a(e)}^{\mathrm{lo}} \le r_e \le r_{a(e)}^{\mathrm{hi}}$) for every bond $e$, where $K_a^{\mathrm{lo}} = \frac{1}{2}\log r_a^{\mathrm{lo}}$ and $K_a^{\mathrm{hi}} = \frac{1}{2}\log r_a^{\mathrm{hi}}$.

### 1.2. Explicit definitions of the global comparison functions

Fix an ordered triple of distinct axes $(i, j, k)$ (permuting coordinates $(1, 2, 3)$). For positive rational or real parameters $1 < r_a^{\mathrm{lo}} \le r_a^{\mathrm{hi}}$ ($a \in \{1, 2, 3\}$) and $r_h \ge 1$, define:

1. **Global closed-form FK comparison function $c_{\mathrm{FK}}^{\mathrm{glob}}$:**
   Set $\Pi_0 := r_i^{\mathrm{lo}} r_i^{\mathrm{hi}} (r_j^{\mathrm{hi}})^2 (r_k^{\mathrm{hi}})^2$, $K_d := (r_i^{\mathrm{lo}} + 1)/(r_i^{\mathrm{lo}} - 1) = 2/p_i^{\mathrm{lo}} - 1$, $m_* := (\Pi_0 - 1)/(\Pi_0 + 1)$, $m_{\mathrm{peak}} := (K_d - 1)/2$, and $m_{\mathrm{eff}} := \min(m_*, m_{\mathrm{peak}})$. Define the piecewise-rational function
   $$
   c_{\mathrm{FK}}^{\mathrm{glob}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}})
   := \frac{2 \, \frac{r_i^{\mathrm{lo}} - 1}{r_i^{\mathrm{lo}} + 1} \, \frac{r_j^{\mathrm{lo}} - 1}{r_j^{\mathrm{lo}} + 1}}{(1 + m_{\mathrm{eff}})(K_d - m_{\mathrm{eff}}) \, \frac{(\Pi_0 + 1)^2}{4 \Pi_0}}.
   \tag{1}
   $$
   When all three coordinates of $r^{\mathrm{lo}}$ equal $r_L$ and all three of $r^{\mathrm{hi}}$ equal $r_H$, (1) is independent of $(i, j)$.

2. **Global spin-correlation load function $W_{\mathrm{spin}}$ and $c_{\mathrm{spin}}$:**
   For any finite multiset $S$ of parameters $r \ge 1$, put $\mathrm{ch}(S) := \frac{\Pi_S^2 + 1}{2 \Pi_S}$, $\mathrm{sh}(S) := \frac{\Pi_S^2 - 1}{2 \Pi_S}$, and $\mathrm{th}(S) := \frac{\Pi_S^2 - 1}{\Pi_S^2 + 1}$ where $\Pi_S = \prod_{r \in S} r$ (with $\Pi_\emptyset = 1$), and put $E(S) := \frac{1}{2}\bigl(\prod_{r \in S}(1 + t(r)) + \prod_{r \in S}(1 - t(r))\bigr)$, $O(S) := \frac{1}{2}\bigl(\prod_{r \in S}(1 + t(r)) - \prod_{r \in S}(1 - t(r))\bigr)$, and $C(S) := \prod_{r \in S} c(r)$. For multisets $R_B, R_C$ (where $R_B \setminus \{r\}$ and $R_C \setminus \{r\}$ denote removing a single occurrence of $r$), a scalar $r_2 \ge 1$, and a flag $\gamma \in \{0, 1\}$ indicating whether a ghost bond of strength at most $h_0$ ($r_h = e^{2 h_0} \ge 1$) is present, put $t_2 = t(r_2)$, $t_h = \gamma t(r_h)$ if $r_h > 1$ else $0$, $c_h = c(r_h)$ if $\gamma = 1$ and $r_h > 1$ else $1$, $c_{00} = 1 + t_2 t_h^2$, $c_{11} = t_2 + t_h^2$, $c_g = t_h(1 + t_2)$, and $\eta_1 = t_2$ if $\gamma = 1$ and $r_h > 1$ else $0$. Define
   $$
   \mu_B := \max_{r \in R_B} \Bigl[c_{00} E(R_B \setminus \{r\})(E(R_C) - 1) + c_{11} O(R_B \setminus \{r\}) O(R_C) + c_g\bigl(O(R_B \setminus \{r\})(E(R_C) - 1) + E(R_B \setminus \{r\}) O(R_C)\bigr) + t_h \eta_1 O(R_B \setminus \{r\})\Bigr],
   $$
   $$
   \mu_C^0 := \max_{r \in R_C} \Bigl[c_{00} O(R_B) O(R_C \setminus \{r\}) + c_{11} (E(R_B) - 1) E(R_C \setminus \{r\}) + c_g\bigl(E(R_B) O(R_C \setminus \{r\}) + O(R_B) E(R_C \setminus \{r\})\bigr)\Bigr],
   $$
   (with $\max_\emptyset := 0$), and $\mu_C := \max\bigl(\mu_C^0,\, \eta_1 E(R_B) + (1 + t_2)(E(R_B)(E(R_C) - 1) + O(R_B) O(R_C))\bigr)$ if $\gamma = 1$ and $r_h > 1$, else $\mu_C := \mu_C^0$. Set
   $$
   \alpha_1(R_B, R_C; r_2, r_h, \gamma) := 2 c(r_2) c_h C(R_C)(c_{00} + \mu_B), \qquad
   \alpha_2(R_B, R_C; r_2, r_h, \gamma) := 2 c(r_2) c_h C(R_B)(c_{11} + \mu_C).
   \tag{2}
   $$
   Now let $t_a^- = t(r_a^{\mathrm{lo}})$, $s_a^- = s(r_a^{\mathrm{lo}})$, $c_a^- = c(r_a^{\mathrm{lo}})$, $c_A = (t_i^- t_j^-)^{-1}$, and let $R_{\mathrm{full}} = \{r_i^{\mathrm{hi}}, r_j^{\mathrm{hi}}, r_k^{\mathrm{hi}}, r_k^{\mathrm{hi}}\}$. For binary tuples $(g_D, x_a, y_b, a_2, b_2, p_+, q_+, p_-, q_-) \in \{0, 1\}^9$ (with $g_D = 0$ if $r_h = 1$) and $(a_3, b_3) \in \{0, 1, 2\}^2$, write $\gamma_D = g_D \mathbf{1}_{r_h > 1}$, $\gamma_{D^c} = (1 - g_D) \mathbf{1}_{r_h > 1}$, adopt the shorthand $\gamma \{r_h\} := \{r_h\}$ if $\gamma = 1$ and $\gamma \{r_h\} := \emptyset$ if $\gamma = 0$ (for $\gamma \in \{0, 1\}$), and for an opposite-side bit pair $(p_o, q_o) \in \{0, 1\}^2$ write $R_B(p_o)$ for the multiset with multiplicities $(p_o, a_2, a_3)$ of $(r_i^{\mathrm{hi}}, r_j^{\mathrm{hi}}, r_k^{\mathrm{hi}})$ and $R_C(q_o)$ for multiplicities $(q_o, b_2, b_3)$, and $R_{B^c}(p_o), R_{C^c}(q_o)$ for the complementary multiplicities $(1 - p_o, 1 - a_2, 2 - a_3)$ and $(1 - q_o, 1 - b_2, 2 - b_3)$, and $C_C^-(q_o) = (c_i^-)^{1 - q_o} (c_j^-)^{1 - b_2} (c_k^-)^{2 - b_3}$. Define the four side-load expressions by
   $$
   \Lambda_{(1,0)} = 0, \qquad
   \Lambda_{(0,1)}(p_o, q_o) = \bigl(\mathbf{1}_{x_a = 1} + \tfrac{1}{2}\mathbf{1}_{x_a = 0}\bigr) \mathrm{th}\bigl(R_B(p_o) \cup \gamma_D \{r_h\}\bigr) + \bigl(\mathbf{1}_{y_b = 1} + \tfrac{1}{2}\mathbf{1}_{y_b = 0}\bigr) \mathrm{th}\bigl(R_{C^c}(q_o) \cup \gamma_{D^c} \{r_h\}\bigr),
   $$
   $$
   \Lambda_{(0,0)}(p_o, q_o) = c_A + \frac{\mathbf{1}_{y_b = 0}}{2}\Bigl(\frac{\mathrm{ch}(R_{\mathrm{full}} \cup \gamma_D \{r_h\})}{s_i^- s_j^-} + d_1(p_o, q_o) + d_2(p_o, q_o)\Bigr),
   $$
   where, for $x_a = 0$, $d_1 = \frac{\alpha_1(R_B(p_o), R_C(q_o); r_j^{\mathrm{hi}}, r_h, \gamma_D)}{2 s_i^- t_j^- C_C^-(q_o)}$ and $d_2 = \frac{\alpha_2(R_C(q_o), R_B(p_o); r_j^{\mathrm{hi}}, r_h, \gamma_D)}{2 s_i^- C_C^-(q_o)}$, while for $x_a = 1$, $d_1 = \frac{\mathrm{ch}(\{r_j^{\mathrm{hi}}\} \cup R_C(q_o) \cup \gamma_D \{r_h\})}{s_i^- t_j^- C_C^-(q_o)}$ and $d_2 = \frac{\mathrm{sh}(\{r_j^{\mathrm{hi}}\} \cup R_C(q_o) \cup \gamma_D \{r_h\})}{s_i^- C_C^-(q_o)}$; and define $\Lambda_{(1,1)}(p_o, q_o)$ identically to $\Lambda_{(0,0)}$ upon replacing $(x_a, y_b, \gamma_D, R_B(p_o), R_C(q_o), C_C^-(q_o))$ by $(y_b, x_a, \gamma_{D^c}, R_{C^c}(q_o), R_{B^c}(p_o), \widetilde{C}_C^-(p_o))$ where $\widetilde{C}_C^-(p_o) = (c_i^-)^{p_o}(c_j^-)^{a_2}(c_k^-)^{a_3}$. Finally set
   $$
   W_{\mathrm{spin}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}}; r_h)
   := \max \frac{1}{2}\Bigl(\Lambda_{(p_+, q_+)}(p_-, q_-) + \Lambda_{(p_-, q_-)}(p_+, q_+)\Bigr), \qquad
   c_{\mathrm{spin}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}}; r_h) := W_{\mathrm{spin}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}}; r_h)^{-1},
   \tag{3}
   $$
   where the maximum is over all finitely many $(g_D, x_a, y_b, a_2, a_3, b_2, b_3, p_+, q_+, p_-, q_-)$ above. For convenience, dropping the $c_a^- \ge 1$ factors and replacing every $(R_B, R_C)$ by $R_{\mathrm{full}}$ also yields the explicit single-line lower bound $c_{\mathrm{spin}}^{\mathrm{simple}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}}; r_h) := \bigl(W_{\mathrm{spin}}^{\mathrm{simple}}\bigr)^{-1} \le c_{\mathrm{spin}}$, where
   $$
   W_{\mathrm{spin}}^{\mathrm{simple}} := \max\!\Bigl(2,\; c_A + \frac{1}{2}\Bigl[\frac{\mathrm{ch}(R_{\mathrm{full}} \cup \gamma \{r_h\})}{s_i^- s_j^-} + \frac{\max(\alpha_1^{\mathrm{full}},\, 2\,\mathrm{ch}(\{r_j^{\mathrm{hi}}\} \cup R_{\mathrm{full}} \cup \gamma\{r_h\}))}{2 s_i^- t_j^-} + \frac{\max(\alpha_2^{\mathrm{full}},\, 2\,\mathrm{sh}(\{r_j^{\mathrm{hi}}\} \cup R_{\mathrm{full}} \cup \gamma\{r_h\}))}{2 s_i^-}\Bigr]\Bigr),
   \tag{4}
   $$
   with $\gamma = \mathbf{1}_{r_h > 1}$ and $\alpha_m^{\mathrm{full}} = \alpha_m(R_{\mathrm{full}}, R_{\mathrm{full}}; r_j^{\mathrm{hi}}, r_h, \gamma)$. Both $W_{\mathrm{spin}}$ and $W_{\mathrm{spin}}^{\mathrm{simple}}$ (and hence $c_{\mathrm{spin}}$ and $c_{\mathrm{spin}}^{\mathrm{simple}}$) are explicit piecewise-rational functions of $(r^{\mathrm{lo}}, r^{\mathrm{hi}}, r_h)$ (finite maxima of rational functions, continuous in $(r^{\mathrm{lo}}, r^{\mathrm{hi}})$ at fixed $r_h$, with a jump discontinuity at $r_h = 1$ from $\mathbf{1}_{r_h > 1}$), strictly positive, nonincreasing in $r^{\mathrm{lo}}$, and nondecreasing in $(r^{\mathrm{hi}}, r_h)$ on the domain $\{1 < r_a^{\mathrm{lo}} \le r_a^{\mathrm{hi}}\} \times [1, \infty)$ (moreover $W_{\mathrm{spin}} \ge c_A = (t_i^- t_j^-)^{-1} > 1$, so $c_{\mathrm{spin}} \in (0, 1)$).

### 1.3. Main theorems

**Theorem 1 (Global and sharpened spin-correlation directional comparison).**
*Fix distinct axes $i, j \in \{1, 2, 3\}$, coordinate boxes $1 < r_a^{\mathrm{lo}} \le r_a^{\mathrm{hi}}$ ($a \in \{1, 2, 3\}$), and a field upper bound $h_0 \ge 0$ with $r_h = e^{2 h_0}$.*
1. *(Finite torus, global, $h \ge 0$.)* *Let $G = \mathbb{T}_L^3$ with side $L \ge 4$. Suppose $K_e \in [K_{a(e)}^{\mathrm{lo}}, K_{a(e)}^{\mathrm{hi}}]$ for every bond $e \in E$ (possibly inhomogeneous) and the dimensionless external field satisfies $h \in [0, h_0]$. Then for every pair of distinct vertices $x, y \in V$,*
   $$
   D_j \langle \sigma_x \sigma_y \rangle_{\mathbb{T}_L^3, K, h} \ge c_{\mathrm{spin}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}}; r_h) \, D_i \langle \sigma_x \sigma_y \rangle_{\mathbb{T}_L^3, K, h},
   \tag{5}
   $$
   *and for every vertex $x \in V$,*
   $$
   D_j \langle \sigma_x \rangle_{\mathbb{T}_L^3, K, h} \ge c_{\mathrm{spin}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}}; r_h) \, D_i \langle \sigma_x \rangle_{\mathbb{T}_L^3, K, h}.
   \tag{6}
   $$
   *Note that $c_{\mathrm{spin}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}}; 1)$ applies strictly at $h = 0$, while for $h \in (0, h_0]$ the bound holds with $r_h = e^{2 h_0} > 1$ (no claim of continuity at $h = 0$ is needed because $\gamma$ jumps from $0$ to $1$).*
2. *(Finite bulk subcube with free or plus boundary.)* *Let $N \ge M + 6$ with $M \ge 1$, let $G$ be $\Lambda_N$ with free or plus boundary conditions, nonnegative couplings outside $E(\Lambda_{M+3})$, inhomogeneous couplings $K_e \in [K_{a(e)}^{\mathrm{lo}}, K_{a(e)}^{\mathrm{hi}}]$ for all $e \in E(\Lambda_{M+3})$, and uniform field $h \in [0, h_0]$ on $\Lambda_N$ (plus arbitrary nonnegative fields outside $\Lambda_{M+2}$). Write $V_h = \Lambda_N \cup \{g\}$ whenever $h > 0$, plus boundary conditions are used, or any field outside $\Lambda_{M+2}$ is strictly positive (and $V_h = \Lambda_N$ otherwise), and write $E_a(\Lambda_m)$ for the undirected $a$-edges with both endpoints in $\Lambda_m$. Then for all distinct $x, y \in V_h$,*
   $$
   \sum_{f \in E_j(\Lambda_{M+1})} \partial_{K_f} \langle \sigma_x \sigma_y \rangle_{G} \ge c_{\mathrm{spin}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}}; r_h) \sum_{e \in E_i(\Lambda_M)} \partial_{K_e} \langle \sigma_x \sigma_y \rangle_{G}.
   \tag{7}
   $$
3. *(Exact certified constants on $\mathcal{B} = [K_L, K_H]^3$.)* *For every pair of distinct axes $i, j$ and every $L \ge 4$:*
   - *(Inhomogeneous, $h = 0$.)* *If $3/2 \le e^{2 K_e} \le 8/5$ independently on every bond, then (5) and (7) hold with*
     $$
     c_{\mathrm{spin}}^{\mathrm{inh}} := \frac{149}{5000} > \frac{1}{34} \qquad \bigl(W_{\mathrm{spin}} < 33.511998581,\; c_{\mathrm{spin}} > 0.029840058\bigr),
     $$
     *where $149/5000$ exceeds $5.363\times$ #5389 and $28.810\times$ #4685 (the raw certified value $c_{\mathrm{spin}}$ exceeds $5.370\times$ #5389 and $28.848\times$ #4685).*
   - *(Homogeneous, $h = 0$.)* *If $K_e = K_{a(e)}$ depends only on axis with $3/2 \le e^{2 K_a} \le 8/5$ for $a \in \{1, 2, 3\}$ (or more generally if $e^{2 K_e}$ lies inside any single tile of the 23-tile dyadic partition of the $(r_i, r_j, r_k)$-box $[3/2, 8/5]^3$ tabulated in Section 3 and verified in `verify.py`), then (5) and (7) hold with*
     $$
     c_{\mathrm{spin}}^{\mathrm{hom}} := \frac{2}{59} > \frac{1}{30} \qquad \bigl(\max W_{\mathrm{spin}} < 29.478214119,\; c_{\mathrm{spin}} > 0.033923357\bigr),
     $$
     *where $2/59$ exceeds $6.100\times$ #5389 and $32.772\times$ #4685 (the raw certified value $c_{\mathrm{spin}}$ exceeds $6.105\times$ #5389 and $32.796\times$ #4685).*
   - *(Inhomogeneous, $h > 0$.)* *If $3/2 \le e^{2 K_e} \le 8/5$ and $1 \le e^{2h} \le r_h$ (i.e., $0 \le h \le \frac{1}{2}\log r_h$), then (5)--(7) hold with $c_{\mathrm{spin}} > 0.024441 > 1/41$ for $r_h = 10001/10000$, $c_{\mathrm{spin}} > 0.024292 > 1/42$ for $r_h = 101/100$, $c_{\mathrm{spin}} > 0.022961 > 1/44$ for $r_h = 11/10$, $c_{\mathrm{spin}} > 0.017970 > 1/56$ for $r_h = 3/2$, and $c_{\mathrm{spin}} > 0.013859 > 1/73$ for $r_h = 2$.*

Theorem 1 applies strictly to two-point spin correlations, single-site magnetizations, and their nonnegative linear combinations or limits (not to arbitrary increasing FK bond functions). Theorem 2 addresses the full increasing $q = 2$ FK class.

**Theorem 2 (Global and sharpened directional comparison for all increasing $q = 2$ FK observables).**
*Fix distinct axes $i, j \in \{1, 2, 3\}$, zero external field $h = 0$, and let $F : \{0, 1\}^E \to \mathbb{R}$ be any parameter-independent increasing function of the open bonds under the $q = 2$ random-cluster law $\phi = \phi_{\mathbb{T}_L^3, K}$.*
1. *(Global elementary closed-form bound, $L \ge 4$, inhomogeneous.)* *For every coordinate box $1 < r_a^{\mathrm{lo}} \le r_a^{\mathrm{hi}}$ ($a \in \{1, 2, 3\}$), every torus side $L \ge 4$, and arbitrary inhomogeneous couplings $K_e \in [K_{a(e)}^{\mathrm{lo}}, K_{a(e)}^{\mathrm{hi}}]$,*
   $$
   D_j \phi(F) \ge c_{\mathrm{FK}}^{\mathrm{glob}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}}) \, D_i \phi(F),
   \tag{8}
   $$
   *where $c_{\mathrm{FK}}^{\mathrm{glob}}$ is defined in (1) (requiring no computer evaluation). On the inhomogeneous box $3/2 \le e^{2 K_e} \le 8/5$, (1) evaluates exactly to $250/107679 > 1/431$ ($> 0.002321715$, over $2.24\times$ the constant $736/711555$ of #4685); at the isotropic point $e^{2 K_e} = 3/2$, it exceeds $0.003103030 > 1/323$.*
2. *(Improved single-edge bound on $\mathcal{B}$, $L \ge 8$, inhomogeneous.)* *For $L \ge 8$, $3/2 \le e^{2 K_e} \le 8/5$ independently on every bond, and adjacent perpendicular edges $e \parallel i$, $f \parallel j$ sharing one vertex,*
   $$
   D_f \phi(F) \ge \frac{494}{100000} \, D_e \phi(F) \qquad \bigl(R_{ef} > 0.004942279\bigr),
   $$
   *improving the single-edge constant $4425/10^6$ of #5389.*
3. *(Exact certified inhomogeneous bound on $\mathcal{B}$, $L \ge 8$.)* *For $L \ge 8$ and $3/2 \le e^{2 K_e} \le 8/5$ independently on every bond,*
   $$
   D_j \phi(F) \ge \frac{207}{20000} \, D_i \phi(F) \qquad \bigl(207/20000 > 1/97;\; \text{raw } c_{\mathrm{FK}} > 0.010354868\bigr),
   \tag{9}
   $$
   *where the stated rational $207/20000$ exceeds $1.862\times$ #5389 and $10.006\times$ #4685 (the raw certified value exceeds $1.863\times$ #5389 and $10.010\times$ #4685).*
4. *(Exact certified homogeneous bound on $\mathcal{B}$, $L \ge 8$.)* *For $L \ge 8$ and direction-dependent homogeneous couplings $K_e = K_{a(e)}$ with $3/2 \le e^{2 K_a} \le 8/5$ (or inhomogeneous couplings lying in any single tile of the 22-tile exact dyadic partition of the $(r_i, r_j, r_k)$-box $[3/2, 8/5]^3$ in Section 4.4),*
   $$
   D_j \phi(F) \ge \frac{1339}{100000} \, D_i \phi(F) \qquad \bigl(1339/100000 > 1/75;\; \text{raw } c_{\mathrm{FK}} > 0.013399675\bigr),
   \tag{10}
   $$
   *where the stated rational $1339/100000$ (homogeneous $\mathcal{B}$, matching #4685) exceeds $12.945\times$ #4685 and $2.409\times$ #5389's inhomogeneous-$\mathcal{B}$ constant (the raw certified value exceeds $12.954\times$ #4685 and $2.411\times$ #5389).*
*In (8)--(10), the inequality rests on a strictly local five-bond inequality $D_f \ge (a_0 - 2\rho b_0)(D_{e_2} + D_{e_3}) + b_0(D_{e_1} + D_{e_4})$ with $a_0 - 2\rho b_0 > 0$ and $b_0 \ge 0$ (and $b_0 = 0$ in (8)), which therefore also holds on any bulk edge $f$ of a finite free or wired box $\Lambda_N$ whose endpoints both lie at $\ell_\infty$-distance at least $7$ from $\mathbb{Z}^3 \setminus \Lambda_N$.*

For $c > 0$ and $v \in \mathbb{R}^3$, define $P(v) := \sum_{a=1}^3 \max(v_a, 0)$, $M(v) := P(-v) = \sum_{a=1}^3 \max(-v_a, 0)$, and the closed cone $\mathcal{C}_c := \{v \in \mathbb{R}^3 : M(v) \le c P(v)\}$. For $K \in (0, \infty)^3$ and $h \ge 0$, write $m^+(K, h) := \lim_{N \to \infty} \langle \sigma_0 \rangle_{\Lambda_N^+, K, h}$, $m^{\mathrm{free}}(K, h) := \lim_{N \to \infty} \langle \sigma_0 \rangle_{\Lambda_N^{\mathrm{free}}, K, h}$, $G_{K, h}^{\mathrm{free}}(z) := \lim_{N \to \infty} \langle \sigma_0 \sigma_z \rangle_{\Lambda_N^{\mathrm{free}}, K, h}$, and $G_{K, h}^+(z) := \lim_{N \to \infty} \langle \sigma_0 \sigma_z \rangle_{\Lambda_N^+, K, h}$ (all limits exist by monotonicity in $N$ from GKS/FKG). At $h = 0$, put $m^+(K) := m^+(K, 0)$, $G_K(z) := G_{K, 0}^{\mathrm{free}}(z)$, $\chi(K) := \sum_{z \in \mathbb{Z}^3} G_K(z) \in [1, \infty]$, and $\xi_b(K) := \bigl(\lim_{n \to \infty} -n^{-1} \log G_K(n b)\bigr)^{-1} \in [0, \infty]$ (with the convention $0^{-1} = +\infty$) for $b \in \mathbb{Z}^3 \setminus \{0\}$, and denote the zero-field infinite-volume pressure by $p(K) := \lim_{L \to \infty} L^{-3} \log Z_{\mathbb{T}_L^3, K, 0}$ (which exists and is finite and convex on $\mathbb{R}^3$). For $J \in (0, \infty)^3$, define $\beta_c(J) := \inf\{\beta > 0 : m^+(\beta J) > 0\}$, which satisfies $0 < \beta_c(J) < \infty$. For a compact coordinate box $Q = \prod_{a=1}^3 [K_a^{\mathrm{lo}}, K_a^{\mathrm{hi}}] \subset (0, \infty)^3$ and $h_0 \ge 0$, put
$$
\underline{c}_{\mathrm{spin}}(Q; h_0) := \min_{i \ne j} c_{\mathrm{spin}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}}; e^{2 h_0}) > 0, \qquad
\underline{c}_{\mathrm{FK}}^{\mathrm{glob}}(Q) := \min_{i \ne j} c_{\mathrm{FK}}^{\mathrm{glob}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}}) > 0.
$$

**Theorem 3 (Global infinite-volume ordering, critical-surface bounds, cone-approach exponents, and high-temperature sharpness).**
1. *(Infinite-volume ordering.)* *Let $Q \subset (0, \infty)^3$ be any compact coordinate box, $h_0 \ge 0$, and set $c = \underline{c}_{\mathrm{spin}}(Q; h_0)$ (or $c = c_{\mathrm{spin}}^{\mathrm{hom}} = 2/59$ when $Q = \mathcal{B}$ and $h_0 = 0$). If $K, K' \in Q$ satisfy $K' - K \in \mathcal{C}_c$ and $0 \le h \le h' \le h_0$, then*
   $$
   m^+(K, h) \le m^+(K', h'), \qquad m^{\mathrm{free}}(K, h) \le m^{\mathrm{free}}(K', h'), \qquad
   G_{K, h}^{\mathrm{free}}(z) \le G_{K', h'}^{\mathrm{free}}(z), \qquad G_{K, h}^+(z) \le G_{K', h'}^+(z)
   $$
   *for all $z \in \mathbb{Z}^3$; at $h = h' = 0$ also $\chi(K) \le \chi(K')$ and $\xi_b(K) \le \xi_b(K')$ for all $b \in \mathbb{Z}^3 \setminus \{0\}$. Likewise, for $h = 0$ and any bounded increasing local bond function $F$ (depending on finitely many bonds), the free and wired infinite-volume $q = 2$ FK expectations satisfy $\phi_K^{\#}(F) \le \phi_{K'}^{\#}(F)$ ($\# \in \{0, 1\}$) whenever $K' - K \in \mathcal{C}_{c'}$ with $c' = \underline{c}_{\mathrm{FK}}^{\mathrm{glob}}(Q)$ (or $c' = 1339/100000$ when $Q = \mathcal{B}$).*
2. *(Global critical-surface shift bounds.)* *Let $Q \subset (0, \infty)^3$ be any compact coordinate box and $c = \underline{c}_{\mathrm{spin}}(Q; 0)$ (or $c = 2/59$ if $Q = \mathcal{B}$). For any two distinct critical vectors $K^* = \beta_c(J) J$ and $(K^*)' = \beta_c(J') J'$ lying in $Q$, their difference $w = (K^*)' - K^*$ satisfies*
   $$
   c P(w) \le M(w) \le c^{-1} P(w).
   $$
   *In particular, if $J' = (J_1 + d, J_2, J_3)$ with $d > 0$ and $s = \beta_c(J)$, $s' = \beta_c(J')$ satisfy $s J, s' J' \in Q$, then*
   $$
   \frac{s' d}{J_1 + c^{-1}(J_2 + J_3)} \le s - s' \le \frac{s' d}{J_1 + c(J_2 + J_3)}.
   $$
   *On $Q = \mathcal{B}$, $c^{-1} = 59/2 < 30$ (compared with $20000000/111127 < 180$ in #5389). Globally, for every differentiability point $J \in (0, \infty)^3$ of $\beta_c$ (which has full Lebesgue measure since $\beta_c$ is locally Lipschitz) and every axis $a \in \{1, 2, 3\}$, shrinking $Q$ to $\{\beta_c(J) J\}$ yields*
   $$
   \frac{\beta_c(J)}{J_a + c_*^{-1} \sum_{b \ne a} J_b} \le -\frac{\partial \beta_c}{\partial J_a}(J) \le \frac{\beta_c(J)}{J_a + c_* \sum_{b \ne a} J_b},
   \tag{11}
   $$
   *with the fully explicit pointwise constant $c_* = \min_{i \ne j} c_{\mathrm{spin}}(i, j; e^{2 \beta_c(J) J}, e^{2 \beta_c(J) J}; 1) > 0$.*
3. *(Cone-approach logarithmic powers and joint $(K, h)$ envelope.)* *Let $K^* = \beta_c(J) J$ lie in the interior of a compact coordinate box $Q \subset (0, \infty)^3$, and put $c = \underline{c}_{\mathrm{spin}}(Q; 0)$ (or $c = 2/59$ if $Q = \mathcal{B}$). For any bounded path $v : (0, t_0) \to \mathbb{R}^3$ satisfying $\liminf_{t \downarrow 0} (c P(v(t)) - M(v(t))) > 0$, there exist $0 < \delta < \Delta$ and $t_1 \in (0, t_0)$ such that for all $t \in (0, t_1)$,*
   $$
   m^+((1 + \delta t) K^*) \le m^+(K^* + t v(t)) \le m^+((1 + \Delta t) K^*), \qquad
   Q_{\mathrm{obs}}((1 - \Delta t) K^*) \le Q_{\mathrm{obs}}(K^* - t v(t)) \le Q_{\mathrm{obs}}((1 - \delta t) K^*)
   $$
   *for $Q_{\mathrm{obs}} \in \{\chi, \xi_b\}$ (any $b \in \mathbb{Z}^3 \setminus \{0\}$), where $K^* + t v(t)$ is strictly supercritical and $K^* - t v(t)$ is strictly subcritical. Consequently, the lower and upper logarithmic powers (with respect to $\log(1/t)$) of $m^+, \chi, \xi_b$ along $K^* \pm t v(t)$ separately equal those along the thermal ray $(1 \pm t) K^*$. Moreover, $p$ is differentiable at $K^*$, and for each $\varepsilon \in \{-1, +1\}$ the centered infinite-volume pressure remainder $B(u) := p(K^* + \varepsilon u) - p(K^*) - \varepsilon u \cdot \nabla p(K^*)$ satisfies the same sandwich $0 < B(\delta t K^*) \le B(t v(t)) \le B(\Delta t K^*)$ for all $t \in (0, t_1)$, equating its lower and upper logarithmic powers with those of $b_{K^*}(t) := B(t K^*)$. For any fixed vector $v \in \mathbb{R}^3$ (independent of $t$) with $c P(v) - M(v) > 0$, putting $b_v(t) := B(t v)$, the one-sided derivatives $b'_{v, \pm}(t)$ satisfy $b_v(t)/t \le b'_{v, -}(t) \le b'_{v, +}(t) \le b_v(2t)/t$ for all $t \in (0, t_1/2)$ (so $(1 + 2\varepsilon \Delta t) K^*$ and $K^* + 2\varepsilon t v$ remain in $Q$), yielding the scaled sandwich*
   $$
   \frac{\delta}{2} b'_{K^*, \pm}(\delta t / 2) \le b'_{v, \pm}(t) \le 2 \Delta b'_{K^*, \pm}(2 \Delta t),
   $$
   *and hence equality of the lower and upper logarithmic powers of $b'_{v, \pm}(t)$ and $b'_{K^*, \pm}(t)$ with respect to $\log(1/t)$; if in addition $b_v$ is twice differentiable on $(0, t_2)$ ($t_2 \in (0, t_1/2)$) with $b_v''(t) > 0$ and the finite limit $\lim_{t \downarrow 0} \log b_v''(t) / \log(1/t) = \alpha$ (equivalently $\lim_{t \downarrow 0} \log b_v''(t) / \log t = -\alpha$) exists, then necessarily $\alpha \in [0, 1]$ and $\lim_{t \downarrow 0} \log b_v'(t) / \log(1/t) = \alpha - 1$ (equivalently $\lim_{t \downarrow 0} \log b_v'(t) / \log t = 1 - \alpha$), so any two such fixed directions share the same $\alpha$ (including the thermal ray $K^*$ whenever $b_{K^*}''$ exists with a finite limit). Furthermore, if $h_0 > 0$, $c_h = \underline{c}_{\mathrm{spin}}(Q; h_0)$, and $v : (0, t_0) \to \mathbb{R}^3$ is bounded with $\liminf_{t \downarrow 0}(c_h P(v(t)) - M(v(t))) > 0$, then there exist $0 < \delta \le 1 \le \Delta$ with $\delta < \Delta$ and $t_1 \in (0, t_0)$ such that for every $t \in (0, t_1)$, every $h(t) \in (0, h_0]$, and each $\varepsilon \in \{-1, +1\}$,*
   $$
   m^{\#}((1 + \varepsilon \delta t) K^*, h(t)) \le m^{\#}(K^* + \varepsilon t v(t), h(t)) \le m^{\#}((1 + \varepsilon \Delta t) K^*, h(t)) \qquad (\# \in \{+, \mathrm{free}\})
   $$
   *(with $\delta, \Delta$ exchanged when $\varepsilon = -1$). If in addition $h : (0, t_0) \to (0, h_0]$ satisfies $\log(h(a t) / h(t)) = o(\log(1/t))$ as $t \downarrow 0$ for every fixed $a > 0$ (for example, any power law $h(t) = c_1 t^{\Delta_{\mathrm{gap}}}$ or doubling/regularly varying $h$), or for $\varepsilon = +1$ simply if $h$ is nondecreasing on $(0, t_0)$, then the lower and upper logarithmic powers of $m^{\#}(K^* + \varepsilon t v(t), h(t))$ with respect to $\log(1/t)$ separately equal those of $m^{\#}((1 + \varepsilon t) K^*, h(t))$; if instead $h(t) \to 0$ as $t \downarrow 0$ and $\log(h(a t) / h(t)) = o(\log(1/h(t)))$ for every fixed $a > 0$, the same equality holds with respect to $\log(1/h(t))$.*
4. *(High-temperature asymptotic sharpness.)* *For fixed distinct axes $i, j$ and homogeneous couplings $K = (K_1, K_2, K_3) \in (0, \infty)^3$, let $c_{\mathrm{spin}}^*(K)$ (resp. $c_{\mathrm{FK}}^*(K)$) be the largest constant such that $D_j \langle \sigma_x \sigma_y \rangle \ge c D_i \langle \sigma_x \sigma_y \rangle$ for all $L \ge 4$ and distinct $x, y$ (resp. $D_j \phi(F) \ge c D_i \phi(F)$ for all $L \ge 8$ and increasing $F$) at $h = 0$. As $\|K\|_\infty \downarrow 0$ (uniformly over all coupling ratios $K_1, K_2, K_3 > 0$),*
   $$
   \bigl(2 - o(1)\bigr) K_i K_j = c_{\mathrm{spin}}(i, j; e^{2K}, e^{2K}; 1) \le c_{\mathrm{spin}}^*(K) \le \bigl(4 + o(1)\bigr) K_i K_j,
   \tag{12}
   $$
   $$
   \bigl(2 - o(1)\bigr) K_i^2 K_j = c_{\mathrm{FK}}^{\mathrm{glob}}(i, j; e^{2K}, e^{2K}) \le c_{\mathrm{FK}}^*(K) \le \bigl(4 + o(1)\bigr) K_i^2 K_j.
   \tag{13}
   $$
   *Thus both explicit global bounds capture the exact leading high-temperature scaling and achieve at least a factor of $1/2$ (within a factor of $2$) of the sharp optimum as $\|K\|_\infty \downarrow 0$. (The single-edge constant of #4685 and #5389 can achieve at most $(1 + o(1)) K_i^2 K_j$, since the diagonal pair $(e_2, e_3)$ captures two of the four $i$-edges adjacent to $f$.)*

### 1.4. Explicit scope and what remains open

This is strictly a **partial result** for PC-627. It does **not** prove:
- existence of critical power-law exponents for $m^+$, $\chi$, $\xi_b$, or specific heat at any point of the 3D Ising critical surface;
- equality of critical exponents (or of lower/upper logarithmic powers) across **distinct** fixed coupling ratios $J / \|J\| \ne J' / \|J'\|$, because Theorem 3(3) compares approaches terminating at the **same** base point $K^* = \beta_c(J) J$;
- equality of correlation-length exponents $\nu_1 = \nu_2 = \nu_3$ along the three lattice axes at a fixed anisotropic $K^*$;
- any off-critical level-width condition (such as the unproved criterion noted in #5389).

### 1.5. Per-theorem prior-art comparison

| Result | Classification | Closest prior work and exact difference |
|---|---|---|
| Lemmas 1--3 (GKS, GHS, switching, single-source upper bound, Simon inequality) | independent re-derivation / rigorous certification of known result | Standard inequalities (e.g. Duminil-Copin and Tassion 2016, Lemma 2.5; #5389 Appendix; classic Newman 1975 / Aizenman 1982); proved completely self-containedly here for odd-set single-source reduction and single-vertex deletion. |
| Lemma 4 (two-site Case D expansion with optional shared ghost) | new | No exact two-site disagreement-set expansion with shared ghost vertex appears in Aizenman--Grimmett (1991), BGK (1993), #4685, or #5389. |
| Theorem 1 (global $c_{\mathrm{spin}}$ on $\{1 < r_a^{\mathrm{lo}} \le r_a^{\mathrm{hi}}\} \times [1, \infty)$, $L \ge 4$; $149/5000$ inh., $2/59$ hom. on $\mathcal{B}$) | generalization/refinement | Aizenman--Grimmett (1991, Theorem 2, (1.8), (4.6)--(4.8)) proves an unquantified continuous bound for $\langle \sigma_0 \rangle_{\Lambda, +}$ at $h = 0$ via random-current surgery; #5389 proves $111127/20000000 > 1/180$ for increasing FK observables on inhomogeneous $\mathcal{B}$ ($L \ge 8$, $h = 0$). Theorem 1 restricts to spin one- and two-point functions, extends to all $\{1 < r_a^{\mathrm{lo}} \le r_a^{\mathrm{hi}}\} \times [1, \infty)$ and $L \ge 4$, gives an explicit piecewise-rational formula without finite-ball tables, and raises the certified constant on $\mathcal{B}$ to $149/5000$ inh. ($> 5.363\times$ #5389; raw floor $> 5.370\times$) and $2/59$ hom. ($> 6.100\times$ #5389, $> 32.772\times$ #4685; raw floor $> 6.105\times$, $> 32.796\times$). |
| Lemma 5 (multi-edge monotone-difference FKG inequality and two-stage diagonal-pair bound) | new | Extends #4685 (§§2--3) and #5389 (§2, (2)--(4)), which conditioned on one edge or a collinear pair sharing a vertex (forcing a 2-pin on the second edge and a subtraction term); Lemma 5 eliminates subtraction for any finite subset $S$ with coordinatewise jump lower bounds and exploits the vertex-disjoint diagonal pair $(e_2, e_3)$. |
| Theorem 2(1) (global closed-form $c_{\mathrm{FK}}^{\mathrm{glob}}$, $L \ge 4$; $250/107679$ on $\mathcal{B}$) | generalization/refinement | BGK (1993, Theorems 1--2, Proposition 5, (4.3)--(4.8)) gives an unquantified continuous bound for $q > 1$ on $\mathbb{Z}^d$, $d \ge 2$ (Theorem 1 for $\theta_n$, Proposition 5 for any increasing event; $q = 1$ via AG91); #4685 (§5) notes an unquantified positive constant on every compact subset of $(0, \infty)^3$ at $h = 0$ and gives $736/711555$ on $\mathcal{B}$ ($L \ge 8$, hom.). Theorem 2(1) gives an explicit single-line piecewise-rational formula on all $\{1 < r_a^{\mathrm{lo}} \le r_a^{\mathrm{hi}}\}$ for $q = 2$ ($L \ge 4$, inh.), exceeding $2.244\times$ #4685 on $\mathcal{B}$ without computer evaluation. |
| Theorem 2(2)--(4) (single-edge $494/10^5$, inh. $207/20000$, hom. $1339/100000$ on $\mathcal{B}$, $L \ge 8$) | generalization/refinement | Directly improves #5389 (single-edge $4425/10^6$, inh. $111127/20000000 > 1/180$) and #4685 (hom. $736/711555$) on the exact same all-increasing $q = 2$ FK class on $\mathcal{B}$ (with Theorem 2(3) on inhomogeneous $\mathcal{B}$ matching #5389, and Theorem 2(4) on homogeneous $\mathcal{B}$ matching #4685), combining Lemma 5, $z=0$-separator $B_3$ wired bounds, and a $4\times 4\times 7$ free transfer matrix. |
| Theorem 3(1)--(3) (infinite-volume ordering, $\beta_c$ shifts, cone-approach powers, joint $(K,h)$ envelope) | generalization/refinement | Extends BGK (1993, Theorems 1--3), Grimmett (1994, §1, (1.1), (1.3)--(1.4)), #4685 (§§5--6, where §5 notes an unquantified compact-set constant at $h = 0$), and #5389 (`consequences.md`) explicitly to all compact subsets of $(0,\infty)^3$ at $h \ge 0$, widens the explicit $\mathcal{B}$ cone from $1/180$ to $2/59$ (spin/pressure/$\beta_c$) and $1339/100000$ (all increasing FK), and adds the joint $(K, h)$ magnetization sandwich (with logarithmic-power equality under slow field variation or nondecreasing $h$ for $\varepsilon = +1$). |
| Theorem 3(4) (high-temperature asymptotic sharpness) | new | Establishes that both $c_{\mathrm{spin}}$ and $c_{\mathrm{FK}}^{\mathrm{glob}}$ attain at least a factor of $1/2$ (within a factor of $2$) of the sharp optimum as $\lVert K \rVert_\infty \downarrow 0$ uniformly in coupling ratios. |

---

## 2. Self-Contained Correlation Inequalities

Throughout this section, let $G = (V, E)$ be a finite multigraph (parallel edges allowed, no self-loops needed) with ferromagnetic couplings $K_e \ge 0$ and external fields $b_v \ge 0$. For a subset $A \subseteq V$, write $\sigma_A := \prod_{v \in A} \sigma_v$ (with $\sigma_\emptyset = 1$), and $K_{uv} := \sum_{e = \{u, v\} \in E} K_e$.

**Lemma 1 (GKS inequalities).** *For all $A, B \subseteq V$, (i) $\langle \sigma_A \rangle_{G, K, b} \ge 0$, and (ii) $\operatorname{Cov}_{G, K, b}(\sigma_A, \sigma_B) = \langle \sigma_A \sigma_B \rangle_{G, K, b} - \langle \sigma_A \rangle_{G, K, b} \langle \sigma_B \rangle_{G, K, b} \ge 0$. Consequently, $\langle \sigma_A \rangle_{G, K, b}$ is nondecreasing in every $K_e$ and $b_v$, and for $A, B \subseteq V$, $\langle \sigma_A \sigma_B \rangle \ge \langle \sigma_A \rangle \langle \sigma_B \rangle$.*

*Proof.* Expanding $\exp(\sum_e K_e \sigma_u \sigma_v + \sum_v b_v \sigma_v)$ into Taylor series yields a sum of nonnegative coefficients times spin monomials $\sigma_C$; summing $\sigma \in \{-1, +1\}^V$ yields $2^{|V|}$ if $C = \emptyset$ and $0$ otherwise, giving (i) since $Z > 0$. For (ii), take two independent copies $\sigma, \tau$ from the same measure and let $D = \{v \in V : \sigma_v = -\tau_v\}$ be their disagreement set. For $\{u, v\} \subset D$ or $\{u, v\} \subset D^c$, $\sigma_u \sigma_v + \tau_u \tau_v = 2 \sigma_u \sigma_v$; for $u \in D$ and $v \in D^c$, $\sigma_u \sigma_v + \tau_u \tau_v = 0$. Similarly $\sigma_v + \tau_v$ equals $0$ if $v \in D$ and $2 \sigma_v$ if $v \in D^c$. Therefore, given $D$, the restrictions $\sigma_D$ and $\sigma_{D^c}$ are independent Ising models with doubled internal couplings $2K$ and fields $0$ on $D$ and $2b$ on $D^c$, with joint unnormalized weight
$$
Z_{D}(2K, 0) \, Z_{D^c}(2K, 2b).
\tag{14}
$$
Since $\sigma_A - \tau_A = (1 - (-1)^{|A \cap D|}) \sigma_A = 2 \mathbf{1}_{|A \cap D| \text{ odd}} \sigma_{A \cap D} \sigma_{A \cap D^c}$, we obtain
$$
\operatorname{Cov}(\sigma_A, \sigma_B)
= \frac{1}{2} \mathbb{E}\bigl[(\sigma_A - \tau_A)(\sigma_B - \tau_B)\bigr]
= \frac{2}{Z^2} \sum_{\substack{D \subseteq V \\ |A \cap D|,\, |B \cap D| \text{ odd}}} Z_D(2K, 0) Z_{D^c}(2K, 2b) \langle s_{A \cap D} s_{B \cap D} \rangle_{D, 2K, 0} \langle s_{A \cap D^c} s_{B \cap D^c} \rangle_{D^c, 2K, 2b} \ge 0
\tag{15}
$$
by part (i). Differentiating $\langle \sigma_A \rangle$ gives $\partial_{K_e} \langle \sigma_A \rangle = \operatorname{Cov}(\sigma_A, \sigma_u \sigma_v) \ge 0$ and $\partial_{b_v} \langle \sigma_A \rangle = \operatorname{Cov}(\sigma_A, \sigma_v) \ge 0$. $\square$

**Lemma 2 (GHS monotonicity).** *For any $x, y, z \in V$, $\partial_{b_z} \operatorname{Cov}_{G, K, b}(\sigma_x, \sigma_y) \le 0$. In particular, increasing nonnegative external fields (including taking $b_z \to +\infty$, i.e., pinning $\sigma_z = +1$) weakly decreases $\operatorname{Cov}(\sigma_x, \sigma_y)$.*

*Proof (following the disagreement-set proof in #4685, §3, and #5389, Appendix).* For any finite $S \subseteq V$ and $v \notin S$, $\log Z_{S \cup \{v\}}(2K, 2b) - \log Z_S(2K, 2b) = \log 2 + \int_0^1 \bigl(2 b_v \langle s_v \rangle_t + \sum_{u \in S} 2 K_{uv} \langle s_u s_v \rangle_t\bigr)\, dt$, where the subscript $t$ scales the field and incident couplings of $v$ by $t$. Replacing $S$ by $S' \supseteq S$ ($v \notin S'$) increases every existing integrand term by Lemma 1 and adds nonnegative terms, so $S \mapsto Z_S(2K, 2b)$ is log-supermodular on $2^V$. Complementation preserves log-supermodularity, hence the probability measure on $2^V$ with weights (14) satisfies the FKG lattice condition and is positively associated (Fortuin--Kasteleyn--Ginibre / Holley). By (15) with $A = \{x\}$ and $B = \{y\}$, $\operatorname{Cov}(\sigma_x, \sigma_y)$ is the expectation of $f(D) := 2 \mathbf{1}_{\{x, y\} \subseteq D} \langle s_x s_y \rangle_{D, 2K, 0}$, which is nondecreasing in $D$ by Lemma 1 and independent of $b$. Differentiating the log weight of (14) in $b_z$ gives $g(D) := 2 \mathbf{1}_{z \notin D} \langle s_z \rangle_{D^c, 2K, 2b}$, which is nonincreasing in $D$ by Lemma 1. Hence $\partial_{b_z} \operatorname{Cov}(\sigma_x, \sigma_y) = \operatorname{Cov}_D(f, g) \le 0$. $\square$

**Lemma 3 (Random-current switching, single-source upper bound, and Simon's inequality).** *Assume $b \equiv 0$ on $G = (V, E)$.*
1. *(Switching lemma; Aizenman 1982; Duminil-Copin and Tassion 2016, Lemma 2.5.)* *A current is a map $\mathbf{n} : E \to \mathbb{Z}_{\ge 0}$ with weight $w(\mathbf{n}) := \prod_{e \in E} K_e^{\mathbf{n}_e} / \mathbf{n}_e!$ and source set $\partial \mathbf{n} := \{v \in V : \sum_{e \ni v} \mathbf{n}_e \text{ is odd}\}$. Write $u \xleftrightarrow{\mathbf{m}} v$ if there is a path from $u$ to $v$ using edges with $\mathbf{m}_e \ge 1$. For every $A \subseteq V$, distinct $u, v \in V$, and every nonnegative, bounded, or absolutely summable $F : \mathbb{Z}_{\ge 0}^E \to \mathbb{R}$ (with the convention $0^0 = 1$ when $K_e = 0$),*
   $$
   \sum_{\partial \mathbf{n}_1 = A \triangle \{u, v\},\; \partial \mathbf{n}_2 = \{u, v\}} F(\mathbf{n}_1 + \mathbf{n}_2) w(\mathbf{n}_1) w(\mathbf{n}_2)
   = \sum_{\partial \mathbf{n}_1 = A,\; \partial \mathbf{n}_2 = \emptyset} F(\mathbf{n}_1 + \mathbf{n}_2) w(\mathbf{n}_1) w(\mathbf{n}_2) \mathbf{1}_{u \xleftrightarrow{\mathbf{n}_1 + \mathbf{n}_2} v}.
   \tag{16}
   $$
2. *(Single-source bound; Newman 1975 / Aizenman 1982.)* *For every $x \in V$ and every $A \subseteq V$ of odd cardinality,*
   $$
   \langle \sigma_x \sigma_A \rangle_{G, K} \le \sum_{a \in A} \langle \sigma_x \sigma_a \rangle_{G, K} \langle \sigma_{A \setminus \{a\}} \rangle_{G, K} \le \sum_{a \in A} \langle \sigma_x \sigma_a \rangle_{G, K}.
   \tag{17}
   $$
3. *(Simon's single-vertex inequality.)* *For all $x, u, v' \in V$ with $v' \notin \{x, u\}$, letting $G' = G \setminus \{v'\}$,*
   $$
   \langle \sigma_x \sigma_u \rangle_{G, K} \le \langle \sigma_x \sigma_u \rangle_{G', K} + \langle \sigma_x \sigma_{v'} \rangle_{G, K} \langle \sigma_{v'} \sigma_u \rangle_{G, K},
   \tag{18}
   $$
   *and writing $M_S(p, q) := Z_{S, K} \langle \sigma_p \sigma_q \rangle_{S, K}$ and $N_G(v')$ for the set of neighbors of $v'$ in $G$,*
   $$
   M_V(x, u) \le 2 \cosh\!\Bigl(\sum_{z \in N_G(v')} K_{v' z}\Bigr) M_{V \setminus \{v'\}}(x, u) + \tanh\!\Bigl(\sum_{z \in N_G(v')} K_{v' z}\Bigr) M_V(x, v').
   \tag{19}
   $$

*Proof.* (1) Fix $\mathbf{m} = \mathbf{n}_1 + \mathbf{n}_2$ and form a labeled multiset $\mathcal{M}(\mathbf{m})$ containing $\mathbf{m}_e$ distinct copies of each edge $e$. Since $w(\mathbf{n}_1) w(\mathbf{n}_2) = w(\mathbf{m}) \prod_e \binom{\mathbf{m}_e}{\mathbf{n}_{1, e}}$, summing over $(\mathbf{n}_1, \mathbf{n}_2)$ with $\mathbf{n}_1 + \mathbf{n}_2 = \mathbf{m}$ counts subsets $\mathcal{K} \subseteq \mathcal{M}(\mathbf{m})$ with $\partial \mathcal{K} = \partial \mathbf{n}_1$ and $\partial(\mathcal{M}(\mathbf{m}) \setminus \mathcal{K}) = \partial \mathbf{n}_2$, weighted by $w(\mathbf{m})$. If $u \not\xleftrightarrow{\mathbf{m}} v$, then no $\mathcal{K}$ can satisfy $\partial(\mathcal{M}(\mathbf{m}) \setminus \mathcal{K}) = \{u, v\}$ (the sum of degrees in each connected component is even), so both sides vanish for that $\mathbf{m}$. If $u \xleftrightarrow{\mathbf{m}} v$, fix one simple path $\gamma \subseteq \mathcal{M}(\mathbf{m})$ from $u$ to $v$ depending only on $\mathbf{m}$. Then $\mathcal{K} \mapsto \mathcal{K} \triangle \gamma$ is an involution on $2^{\mathcal{M}(\mathbf{m})}$ that maps $(\partial \mathcal{K}, \partial(\mathcal{M}(\mathbf{m}) \setminus \mathcal{K})) = (A \triangle \{u, v\}, \{u, v\})$ bijectively onto $(A, \emptyset)$. Summing over $\mathbf{m}$ proves (16).

(2) Recall $\langle \sigma_C \rangle_{G, K} = \bigl(\sum_{\partial \mathbf{n} = C} w(\mathbf{n})\bigr) / \bigl(\sum_{\partial \mathbf{n} = \emptyset} w(\mathbf{n})\bigr)$ (with $Z_{G, K} = 2^{|V|} \sum_{\partial \mathbf{n} = \emptyset} w(\mathbf{n})$) by expanding each $e^{K_e \sigma_u \sigma_v}$ and summing over spins. If $x \in A$, then $\sigma_x \sigma_A = \sigma_{A \setminus \{x\}}$, so the $a = x$ term on the right of (17) equals $\langle \sigma_x^2 \rangle \langle \sigma_{A \setminus \{x\}} \rangle = \langle \sigma_{A \setminus \{x\}} \rangle$, and every other term is nonnegative by Lemma 1. Assume now $x \notin A$. In any current $\mathbf{n}_1$ with $\partial \mathbf{n}_1 = \{x\} \cup A$, the connected component of $x$ contains an even number of sources, so it contains at least one $a \in A$. Hence $1 \le \sum_{a \in A} \mathbf{1}_{x \xleftrightarrow{\mathbf{n}_1 + \mathbf{n}_2} a}$ for every $\mathbf{n}_2$. Multiplying by $w(\mathbf{n}_1) w(\mathbf{n}_2)$, summing over $\partial \mathbf{n}_1 = \{x\} \cup A$ and $\partial \mathbf{n}_2 = \emptyset$, and applying (16) to each $a \in A$ (using $(\{x\} \cup A) \triangle \{x, a\} = A \setminus \{a\}$) yields
$$
\sum_{\partial \mathbf{n}_1 = \{x\} \cup A,\; \partial \mathbf{n}_2 = \emptyset} w(\mathbf{n}_1) w(\mathbf{n}_2)
\le \sum_{a \in A} \sum_{\partial \mathbf{n}_1 = A \setminus \{a\},\; \partial \mathbf{n}_2 = \{x, a\}} w(\mathbf{n}_1) w(\mathbf{n}_2).
$$
Dividing by $\bigl(\sum_{\partial \mathbf{n} = \emptyset} w(\mathbf{n})\bigr)^2$ gives the first inequality in (17); the second follows from $|\langle \sigma_{A \setminus \{a\}} \rangle| \le 1$ and Lemma 1. (We emphasize that the naive generalization to a 3-vertex source set is false, as verified by negative control D8 in `verify.py`.)

(3) If $x = u$, then $\langle \sigma_x^2 \rangle = 1$, so (18) holds trivially by Lemma 1 and (19) follows immediately from (20) below. Assume now $x \ne u$, and split $\sum_{\partial \mathbf{n}_1 = \{x, u\}} w(\mathbf{n}_1)$ according to whether $x \xleftrightarrow{\mathbf{n}_1} v'$ or not. If $x \xleftrightarrow{\mathbf{n}_1} v'$, then $x \xleftrightarrow{\mathbf{n}_1 + \mathbf{n}_2} v'$ for every $\mathbf{n}_2$, so multiplying by $\sum_{\partial \mathbf{n}_2 = \emptyset} w(\mathbf{n}_2)$ and applying (16) with $\{x, v'\}$ bounds this part by $Z_{G, K}^2 4^{-|V|} \langle \sigma_x \sigma_{v'} \rangle_{G, K} \langle \sigma_{v'} \sigma_u \rangle_{G, K}$. If $x \not\xleftrightarrow{\mathbf{n}_1} v'$, then also $u \not\xleftrightarrow{\mathbf{n}_1} v'$ (since $x$ and $u$ share a connected component of $\mathbf{n}_1$). Conditioning on the connected component $R \subseteq V \setminus \{x, u\}$ of $v'$ in $\mathbf{n}_1$ (so $\mathbf{n}_1 = 0$ on the edge boundary of $R$), the restriction $\mathbf{k}$ of $\mathbf{n}_1$ to $V \setminus R$ satisfies $\partial \mathbf{k} = \{x, u\}$, while the restriction $\mathbf{m}$ to $R$ is sourceless and connects $R$. Hence
$$
\sum_{\partial \mathbf{n}_1 = \{x, u\}} w(\mathbf{n}_1) \mathbf{1}_{x \not\xleftrightarrow{\mathbf{n}_1} v'}
= \sum_{\substack{R \subseteq V \setminus \{x, u\} \\ v' \in R}} \Bigl(\sum_{\substack{\partial \mathbf{m} = \emptyset \text{ on } R \\ R \text{ connected in } \mathbf{m}}} w(\mathbf{m})\Bigr) \langle \sigma_x \sigma_u \rangle_{V \setminus R, K} \sum_{\partial \mathbf{k} = \emptyset \text{ on } V \setminus R} w(\mathbf{k})
\le \langle \sigma_x \sigma_u \rangle_{G', K} \sum_{\partial \mathbf{n} = \emptyset} w(\mathbf{n}),
$$
because $V \setminus R \subseteq V \setminus \{v'\}$ implies $\langle \sigma_x \sigma_u \rangle_{V \setminus R, K} \le \langle \sigma_x \sigma_u \rangle_{G', K}$ by Lemma 1, and removing the indicator $x, u \not\xleftrightarrow{\mathbf{n}} v'$ only enlarges the sourceless sum. Dividing by $\sum_{\partial \mathbf{n} = \emptyset} w(\mathbf{n})$ gives (18). Multiplying (18) by $Z_{G, K}$ and using the single-spin bounds (writing $H_{G'} := \sum_{e = \{a, b\} \in E(G')} K_e \sigma_a \sigma_b$, with the opposite sign convention to Section 1.1 so that the Boltzmann weight is $e^{H_{G'}}$)
$$
Z_{G, K} = \sum_{\sigma_{V \setminus \{v'\}}} e^{H_{G'}} \, 2 \cosh\!\Bigl(\sum_{z \in N_G(v')} K_{v' z} \sigma_z\Bigr) \le 2 \cosh\!\Bigl(\sum_{z \in N_G(v')} K_{v' z}\Bigr) Z_{G', K},
\tag{20}
$$
and $\langle \sigma_{v'} \sigma_u \rangle_{G, K} = \bigl\langle \sigma_u \tanh\bigl(\sum_{z \in N_G(v')} K_{v' z} \sigma_z\bigr) \bigr\rangle_{G, K} \le \tanh\bigl(\sum_{z \in N_G(v')} K_{v' z}\bigr)$ (by averaging over $\sigma_{v'} = \pm 1$ conditional on all other spins) gives (19). $\square$

---

## 3. Proof of Theorem 1 (Two-Copy Disagreement-Set Plaquette Surgery)

Let $G = (V, E)$ be a finite simple graph with nonnegative couplings $K_e \ge 0$ (strictly positive on every edge where we divide by $s_a^-$ or $t_a^-$ in (23)--(25)) and optional ghost $g \notin V$ coupled to each site $z \in V$ by $K_{\{z, g\}} = h_z \ge 0$ (setting $V_h = V \cup \{g\}$ whenever at least one $h_z > 0$, and $V_0 = V$ otherwise; throughout this section, $N_S(w) := \{z \in S : K_{wz} > 0\}$ denotes neighbors joined by a strictly positive coupling, so $g \notin N_S(w)$ whenever $h_w = 0$). For any $S \subseteq V_h$ and $p, q \in S$, define at **doubled** couplings $2K$ (so $e^{2 K_e} = r_e$):
$$
W_S := Z_S(2K, 0), \qquad M_S(p, q) := Z_S(2K, 0) \langle s_p s_q \rangle_{S, 2K, 0} \ge 0,
$$
and more generally $M_S(A) := Z_S(2K, 0) \langle s_A \rangle_{S, 2K, 0} \ge 0$ for any $A \subseteq S$ (writing $M_S(x, A) := M_S(\{x\} \triangle A)$). Fix two distinct vertices $x, y \in V_h$. Applying (15) to $A = \{x, y\}$ and $B = \{u, v\}$ for an undirected bond $e = \{u, v\} \in E$ ($u, v \in V$), and using the symmetry $D \leftrightarrow D^c$ to restrict to $x \in D$ and $y \in D^c$, gives the exact identity
$$
\frac{Z_{G_h, K, 0}^2}{4} \, \partial_{K_e} \langle \sigma_x \sigma_y \rangle_{G_h, K, 0}
= \sum_{\substack{D \subseteq V_h \\ x \in D,\, y \in D^c}} \bigl[T(D; u, v) + T(D; v, u)\bigr],
\qquad
T(D; u, v) := \mathbf{1}_{u \in D,\, v \in D^c} \, M_D(x, u) \, M_{D^c}(y, v).
\tag{21}
$$

We collect three elementary single-vertex inequalities on any $S \subseteq V_h$ and $w \in S$. Write $N = N_S(w)$ and expand $\prod_{z \in N} e^{2 K_{wz} s_w s_z} = \bigl(\prod_{z \in N} \cosh(2 K_{wz})\bigr) \sum_{A \subseteq N} s_w^{|A|} \bigl(\prod_{z \in A} t(r_{wz})\bigr) s_A$. Summing over $s_w = \pm 1$ inserts a factor $2$ and retains only subsets $A$ of matching parity:
- For any $p, q \in S \setminus \{w\}$, keeping $A = \emptyset$ and dropping other even $A$ by Lemma 1 gives
  $$
  M_S(p, q) \ge 2 \Bigl(\prod_{z \in N_S(w)} \cosh(2 K_{wz})\Bigr) M_{S \setminus \{w\}}(p, q).
  \tag{22}
  $$
- For any $p \in S \setminus \{w\}$, keeping any single $z_0 \in N_S(w)$ in the odd-$A$ sum gives
  $$
  M_S(p, w) \ge 2 \sinh(2 K_{w z_0}) \Bigl(\prod_{z \in N_S(w) \setminus \{z_0\}} \cosh(2 K_{wz})\Bigr) M_{S \setminus \{w\}}(p, z_0).
  \tag{23}
  $$
- For any $p \in S \setminus \{w\}$ and two distinct neighbors $z_0, z_1 \in N_S(w)$ (with $z_0$ possibly equal to $p$), keeping $A = \{z_0, z_1\}$ in the even-$A$ sum of $M_S(p, z_1)$ (using $s_{z_1}^2 = 1$) gives
  $$
  M_S(p, z_1) \ge 2 \sinh(2 K_{w z_0}) \sinh(2 K_{w z_1}) \Bigl(\prod_{z \in N_S(w) \setminus \{z_0, z_1\}} \cosh(2 K_{wz})\Bigr) M_{S \setminus \{w\}}(p, z_0).
  \tag{24}
  $$
- Also, for any edge $\{q, z\} \subseteq S$ and any $p \in S$, Lemma 1 gives $\langle s_p s_q \rangle_S \ge \langle s_q s_z \rangle_S \langle s_p s_z \rangle_S \ge t(r_{qz}) \langle s_p s_z \rangle_S$, so
  $$
  M_S(p, z) \le t(r_{qz})^{-1} M_S(p, q).
  \tag{25}
  $$

**Lemma 4 (Two-site expansion with optional shared ghost).** *Let $S \subseteq V_h$ contain two adjacent vertices $u, u' \in V$ with coupling $K_2 = K_{u u'} > 0$ ($r_2 = e^{2 K_2}$). Put $S_0 = S \setminus \{u, u'\}$, $B = N_{S_0}(u) \setminus \{g\}$, and $C = N_{S_0}(u') \setminus \{g\}$, and assume $B \cap C = \emptyset$. Suppose $r_2 \le r_2^{\mathrm{hi}}$, $r_{ub} \le r_b^{\mathrm{hi}}$ for $b \in B$, $r_{u'c} \le r_c^{\mathrm{hi}}$ for $c \in C$, and (if $g \in S_0$) equal ghost couplings $h_u = h_{u'} = h \in [0, h_0]$ with $e^{2h} \le r_h$ ($r_h = e^{2 h_0} \ge 1$). Let $\gamma = \mathbf{1}_{g \in S_0 \text{ and } h > 0}$.*
1. *For every $x \in S_0$ (including $x = g$ when $g \in S_0$), with $\alpha_1, \alpha_2$ defined in (2),*
   $$
   M_S(x, u) \le \alpha_1(R_B^{\mathrm{hi}}, R_C^{\mathrm{hi}}; r_2^{\mathrm{hi}}, r_h, \gamma) \, M_{S \setminus \{u'\}}(x, u) + \alpha_2(R_B^{\mathrm{hi}}, R_C^{\mathrm{hi}}; r_2^{\mathrm{hi}}, r_h, \gamma) \, M_{S \setminus \{u\}}(x, u').
   \tag{26}
   $$
2. *If $x = u$, then $M_S(u, u) \le 2\,\mathrm{ch}(\{r_2^{\mathrm{hi}}\} \cup R_C^{\mathrm{hi}} \cup \gamma \{r_h\}) \, M_{S \setminus \{u'\}}(u, u)$.*
3. *If $x = u'$, then $M_S(u', u) \le 2\,\mathrm{sh}(\{r_2^{\mathrm{hi}}\} \cup R_B^{\mathrm{hi}} \cup \gamma \{r_h\}) \, M_{S \setminus \{u\}}(u', u')$.*

*Proof.* (2) is immediate from (20) applied to $v' = u'$ at coupling $2K$ (since $N_S(u') \subseteq \{u\} \cup C \cup \{g\}$). (3) follows by expanding $u$'s incident bonds in $S$: $M_S(u', u) = 2 \cosh(2 K_2) \cosh(2 h)^\gamma \bigl(\prod_{b \in B} \cosh 2 K_{ub}\bigr) \sum_{A \subseteq N_S(u) \setminus \{u'\}} t_A \bigl[\mathbf{1}_{|A| \text{ odd}} M_{S \setminus \{u\}}(u', A) + t(r_2) \mathbf{1}_{|A| \text{ even}} M_{S \setminus \{u\}}(A)\bigr]$; bounding every $M_{S \setminus \{u\}}(\cdot) \le W_{S \setminus \{u\}} = M_{S \setminus \{u\}}(u', u')$ yields $2 \bigl[\cosh(2 K_2) \sinh(\Sigma_B) + \sinh(2 K_2) \cosh(\Sigma_B)\bigr] M_{S \setminus \{u\}}(u', u') = 2 \sinh(2 K_2 + \Sigma_B) M_{S \setminus \{u\}}(u', u')$ where $\Sigma_B = 2 \gamma h + \sum_{b \in B} 2 K_{ub}$ (taking $h = 0$ if $g \notin S_0$).

For (1), if $h = 0$ or $g \notin S_0$, set $t_h = 0, c_h = 1$ (matching our application, where $h_u = h_{u'} = h \in [0, h_0]$). Write $t_2 = t(r_2)$, $t_h = t(e^{2h}) \gamma$, $c_h = c(e^{2h})^\gamma$, $t_b = t(r_{ub})$, $t_c = t(r_{u'c})$. Using $s_g^2 = 1$,
$$
(1 + t_2 s_u s_{u'})(1 + t_h s_u s_g)(1 + t_h s_{u'} s_g) = c_{00} + c_{11} s_u s_{u'} + c_g (s_u + s_{u'}) s_g,
$$
where $c_{00} = 1 + t_2 t_h^2$, $c_{11} = t_2 + t_h^2$, $c_g = t_h(1 + t_2)$. Expanding all remaining bonds incident to $u$ and $u'$ and summing over $(s_u, s_{u'}) \in \{-1, +1\}^2$ gives
$$
\frac{M_S(x, u)}{4 c(r_2) c_h^2 C_B C_C}
= \sum_{A \subseteq B,\, E \subseteq C} t_A t_E \Bigl[
  c_{00} \mathbf{1}_{|A| \text{ odd},\, |E| \text{ even}} M_{S_0}(x, A \cup E)
+ c_{11} \mathbf{1}_{|A| \text{ even},\, |E| \text{ odd}} M_{S_0}(x, A \cup E)
+ c_g \mathbf{1}_{|A| \equiv |E| \bmod 2} M_{S_0}(x, A \cup E \cup \{g\})
\Bigr],
$$
where $C_B = \prod_{b \in B} c(r_{ub})$, $C_C = \prod_{c \in C} c(r_{u'c})$, and the last term is absent when $\gamma = 0$ (since $c_g = 0$). Compare with the single-vertex expansions (since $x \in S_0$):
$$
\frac{M_{S \setminus \{u'\}}(x, u)}{2 c_h C_B} = \sum_{A \subseteq B \text{ odd}} t_A M_{S_0}(x, A) + t_h \sum_{A \subseteq B \text{ even}} t_A M_{S_0}(x, A \cup \{g\}),
\tag{27}
$$
and symmetrically for $M_{S \setminus \{u\}}(x, u') / (2 c_h C_C)$ with $B$ replaced by $C$.

Split the right-hand sum into three parts:
- *Part I ($E = \emptyset$):* Using $c_g = t_h c_{00} + t_h t_2 (1 - t_h^2)$ and (27), the $c_{00}$ portion equals $c_{00} \frac{M_{S \setminus \{u'\}}(x, u)}{2 c_h C_B}$. The residual $t_h t_2 (1 - t_h^2) \sum_{A \text{ even}} t_A M_{S_0}(x, A \cup \{g\})$ is bounded above (using $1 - t_h^2 \le 1$, hence $t_2(1 - t_h^2) \le t_2 =: \eta_1$, and $M_{S_0} \ge 0$) by $\gamma t_h \eta_1 \sum_{A \text{ even}} t_A M_{S_0}(x, A \cup \{g\})$.
- *Part II ($A = \emptyset$, $|E|$ odd):* Bounded above by $c_{11} \frac{M_{S \setminus \{u\}}(x, u')}{2 c_h C_C}$ via the $C$-analogue of (27).
- *Part III (all remaining terms, plus the Part I residual):* Every term involves $M_{S_0}(x, Q)$ for an odd-cardinality subset $Q \subseteq S_0$ (specifically $Q = A \cup E$ with $|A| + |E|$ odd, or $Q = A \cup E \cup \{g\}$ with $|A| + |E|$ even and $\gamma = 1$). Because $B, C, \{g\}$ are pairwise disjoint, $Q$ has no repeated elements. Apply Lemma 3(2) (which also holds when $x \in Q$, including $x = g$): $M_{S_0}(x, Q) \le \sum_{z \in Q} M_{S_0}(x, z)$. Collecting coefficients:
  - Each $t_b M_{S_0}(x, b)$ ($b \in B$) has total coefficient at most $\mu_B$: from $(|A| \text{ odd}, |E| \ge 2 \text{ even})$ comes $c_{00} E(B \setminus \{b\})(E(C) - 1)$; from $(|A| \ge 2 \text{ even}, |E| \text{ odd})$ comes $c_{11} O(B \setminus \{b\}) O(C)$; from the $c_g$ terms with $|E| \ge 1$ comes $c_g [O(B \setminus \{b\})(E(C) - 1) + E(B \setminus \{b\}) O(C)]$; from the Part I residual comes $t_h \eta_1 O(B \setminus \{b\})$.
  - Each $t_c M_{S_0}(x, c)$ ($c \in C$) has total coefficient at most $\mu_C^0$: $c_{00} O(B) O(C \setminus \{c\}) + c_{11} (E(B) - 1) E(C \setminus \{c\}) + c_g [E(B) O(C \setminus \{c\}) + O(B) E(C \setminus \{c\})]$.
  - When $\gamma = 1$ and $t_h > 0$, $t_h M_{S_0}(x, g)$ has total coefficient $\eta_1 E(B) + (1 + t_2)[E(B)(E(C) - 1) + O(B) O(C)]$, which is at most $\mu_C$ by definition.

By (27) and its $C$-analogue, retaining only singletons (all terms are nonnegative by Lemma 1),
$$
\sum_{b \in B} t_b M_{S_0}(x, b) \le \frac{M_{S \setminus \{u'\}}(x, u)}{2 c_h C_B}, \qquad
\sum_{c \in C} t_c M_{S_0}(x, c) + t_h M_{S_0}(x, g) \le \frac{M_{S \setminus \{u\}}(x, u')}{2 c_h C_C}.
$$
Adding Parts I, II, and III gives $M_S(x, u) \le 2 c(r_2) c_h C_C (c_{00} + \mu_B) M_{S \setminus \{u'\}}(x, u) + 2 c(r_2) c_h C_B (c_{11} + \mu_C) M_{S \setminus \{u\}}(x, u')$. Finally, every summand of $E(\cdot), E(\cdot) - 1, O(\cdot), c_{00}, c_{11}, c_g, \eta_1, t_h \eta_1, c(\cdot)$ is a polynomial with nonnegative coefficients in $(t_2, t_h, \{t_b\}, \{t_c\})$ (or a strictly increasing function of $r \ge 1$), and $\mu_B, \mu_C^0, \mu_C$ are pointwise maxima of such functions. Hence $\alpha_1$ and $\alpha_2$ are each individually nondecreasing in every coupling parameter, yielding (26) at the upper bounds $(R_B^{\mathrm{hi}}, R_C^{\mathrm{hi}}, r_2^{\mathrm{hi}}, r_h)$. $\square$

*Proof of Theorem 1.* Let $E_i^*$ denote all undirected $i$-edges of $\mathbb{T}_L^3$ (in part 1) or $E_i(\Lambda_M)$ (in part 2), and let $E_j^*$ denote all undirected $j$-edges of $\mathbb{T}_L^3$ (in part 1) or $E_j(\Lambda_{M+1})$ (in part 2). Write $\vec{E}_a^*$ for the set of ordered pairs $(u, v)$ orienting edges of $E_a^*$. Fix distinct $x, y \in V_h$ (in part 1, taking $x \in V, y = g$ for $h > 0$ gives (6); at $h = 0$, $\langle \sigma_x \rangle \equiv 0$ so (6) is trivial).

For each $D \subseteq V_h$ with $x \in D, y \in D^c$ and each $(u, v) \in \vec{E}_i^*$ with $u \in D, v \in D^c$, write $v = u + s_1 e_i$ ($s_1 \in \{-1, +1\}$) and average $T(D; u, v) = \frac{1}{2} \sum_{s_2 \in \{-1, +1\}} T(D; u, v)$ over the two plaquettes sharing $\{u, v\}$ in the $(i, j)$-plane. For fixed $s_2$, put $u' = u + s_2 e_j$ and $v' = v + s_2 e_j$. Because $L \ge 4$ (in part 1) or $u, v \in \Lambda_M$ with $N \ge M + 6$ (in part 2), the 12 lattice sites $\{u, v, u', v'\} \cup B_0 \cup C_0$ (where $B_0 = N_V(u) \setminus \{u', v\}$ and $C_0 = N_V(u') \setminus \{u, v'\}$) are pairwise distinct, every one of them has full degree $6$ in $V$ and coupling $h$ to $g$ (if $h > 0$), all edges inside $\Lambda_{M+3}$ lie in $[K_{a(e)}^{\mathrm{lo}}, K_{a(e)}^{\mathrm{hi}}]$, and both $\{u, u'\}$ and $\{v', v\}$ lie in $E_j^*$. In particular $B_0 \cap C_0 = \emptyset$, and the same holds symmetrically for $B_0' = N_V(v) \setminus \{v', u\}$ and $C_0' = N_V(v') \setminus \{v, u'\}$.

We bound $T(D; u, v) = M_D(x, u) M_{D^c}(y, v)$ according to the four states of $(\mathbf{1}_{u' \in D}, \mathbf{1}_{v' \in D})$:

- **Case A: $(0, 0)$ ($u', v' \in D^c$).** Apply (25) twice in $D^c$ along the edges $\{u', v'\}$ (axis $i$) and $\{v', v\}$ (axis $j$): $M_{D^c}(y, v) \le (t_i^- t_j^-)^{-1} M_{D^c}(y, u')$. Hence
  $$
  T(D; u, v) \le c_A \, T(D; u, u') \qquad \text{(tag $\mathrm{A}_1$, no flip)}.
  $$
- **Case B: $(1, 1)$ ($u', v' \in D$).** Symmetrically in $D$ along $\{v', u'\}$ and $\{u', u\}$, $M_D(x, u) \le (t_i^- t_j^-)^{-1} M_D(x, v')$, so
  $$
  T(D; u, v) \le c_A \, T(D; v', v) \qquad \text{(tag $\mathrm{B}_1$, no flip)}.
  $$
- **Case C: $(0, 1)$ ($u' \in D^c$, $v' \in D$).**
  - If $x = v'$, then $M_D(v', u) = \langle s_{v'} s_u \rangle_D W_D \le \tanh(\sum_{z \in N_D(v')} 2 K_{v' z}) M_D(v', v')$, giving $T(D; u, v) \le \mathrm{th}(\{r_{v'z}^{\mathrm{hi}} : z \in N_D(v')\}) \, T(D; v', v)$ (tag $\mathrm{C}_{2a}$, weight $1$, no flip).
  - Else if $y = u'$, symmetrically $T(D; u, v) \le \mathrm{th}(\{r_{u'z}^{\mathrm{hi}} : z \in N_{D^c}(u')\}) \, T(D; u, u')$ (tag $\mathrm{C}_{2b}$, weight $1$, no flip).
  - Otherwise $x \ne v'$ and $y \ne u'$. Write $T(D; u, v) = \frac{1}{2} T(D; u, v) + \frac{1}{2} T(D; u, v)$. On the first half, apply Lemma 3(3) inequality (19) in $D$ at coupled strength $2K$ to delete $v'$ (setting $D_1 = D \setminus \{v'\}$; note $N_D(v') \subseteq (N_V(v') \setminus \{u', v\}) \cup (\{g\} \cap D)$ has at most $4$ lattice neighbors with types $(i, j, k, k)$):
    $$
    M_D(x, u) \le 2\,\mathrm{ch}(R_{\mathrm{full}} \cup \gamma_D \{r_h\}) M_{D_1}(x, u) + \mathrm{th}(\{r_{v'z}^{\mathrm{hi}} : z \in N_D(v')\}) M_D(x, v').
    $$
    In $D_1^c = D^c \cup \{v'\}$, $v'$ is adjacent to both $v$ (axis $j$) and $u'$ (axis $i$), so (24) (dropping $\cosh \ge 1$ on remaining neighbors) gives $M_{D_1^c}(y, u') \ge 2 s_i^- s_j^- M_{D^c}(y, v)$. Thus the first half is at most
    $$
    \frac{1}{2} \frac{\mathrm{ch}(R_{\mathrm{full}} \cup \gamma_D \{r_h\})}{s_i^- s_j^-} T(D_1; u, u') + \frac{1}{2} \mathrm{th}(\{r_{v'z}^{\mathrm{hi}} : z \in N_D(v')\}) T(D; v', v)
    \qquad \text{(tags $\mathrm{C}_1$ and $\mathrm{C}_{2a}$)}.
    $$
    The second half applies the exact mirror argument deleting $u'$ from $D^c$ (setting $D_2 = D \cup \{u'\}$), giving tags $\mathrm{C}_1'$ targeting $T(D_2; v', v)$ and $\mathrm{C}_{2b}$ targeting $T(D; u, u')$.
- **Case D: $(1, 0)$ ($u' \in D$, $v' \in D^c$).** Write $T(D; u, v) = \frac{1}{2} T(D; u, v) + \frac{1}{2} T(D; u, v)$.
  - On the first half, apply Lemma 4 to $S = D$ with adjacent pair $(u, u')$ (using $B_0 \cap C_0 = \emptyset$). Setting $D_1 = D \setminus \{u'\}$ and $D_2 = D \setminus \{u\}$, observe:
    - If $x \notin \{u, u'\}$, $x \in D_1 \cap D_2$ and $M_D(x, u) \le \alpha_1 M_{D_1}(x, u) + \alpha_2 M_{D_2}(x, u')$.
    - If $x = u$, $x \in D_1$ and Lemma 4(2) gives $M_D(u, u) \le 2\,\mathrm{ch}(\{r_j^{\mathrm{hi}}\} \cup R_C^{\mathrm{hi}} \cup \gamma_D \{r_h\}) M_{D_1}(u, u)$ (only tag $\mathrm{D}_1$).
    - If $x = u'$, $x \in D_2$ and Lemma 4(3) gives $M_D(u', u) \le 2\,\mathrm{sh}(\{r_j^{\mathrm{hi}}\} \cup R_B^{\mathrm{hi}} \cup \gamma_D \{r_h\}) M_{D_2}(u', u')$ (only tag $\mathrm{D}_2$).
    For the complementary factors, set $C_{\mathrm{out}}(u') := \prod_{z \in C_0 \cap D^c} c_{a(\{u', z\})}^-$ and $C_{\mathrm{out}}(u) := \prod_{z \in B_0 \cap D^c} c_{a(\{u, z\})}^-$. In $D_1^c = D^c \cup \{u'\}$, $u'$ is adjacent to $v'$ (axis $i$) and to $C_0 \cap D^c$ (and $g$ if $g \in D^c$ and $h > 0$), and $v'$ is adjacent to $v$ (axis $j$); applying (23) with $w = u', z_0 = v'$ (dropping $\cosh(2h) \ge 1$ when $g \in D^c$ so the bound is uniform for $h \in [0, h_0]$) and then (25) in $D^c$ along $\{v', v\}$ gives $M_{D_1^c}(y, u') \ge 2 s_i^- t_j^- C_{\mathrm{out}}(u') M_{D^c}(y, v)$. In $D_2^c = D^c \cup \{u\}$, $u$ is directly adjacent to $v$ (axis $i$) and to $B_0 \cap D^c$, so (23) gives $M_{D_2^c}(y, u) \ge 2 s_i^- C_{\mathrm{out}}(u) M_{D^c}(y, v)$. Thus the first half produces $\frac{1}{2} \widetilde{d}_1 T(D_1; u, u')$ (tag $\mathrm{D}_1$) and $\frac{1}{2} \widetilde{d}_2 T(D_2; u', u)$ (tag $\mathrm{D}_2$), where $\widetilde{d}_1$ divides the $M_{D_1}$ coefficient by $2 s_i^- t_j^- C_{\mathrm{out}}(u')$ and $\widetilde{d}_2$ divides the $M_{D_2}$ coefficient by $2 s_i^- C_{\mathrm{out}}(u)$.
  - On the second half, apply the exact mirror argument (swapping $D \leftrightarrow D^c$, $(u, u') \leftrightarrow (v, v')$, $x \leftrightarrow y$) to $M_{D^c}(y, v)$, producing $\frac{1}{2} \widetilde{d}_1' T(D \cup \{v'\}; v', v)$ (tag $\mathrm{D}_1'$) and $\frac{1}{2} \widetilde{d}_2' T(D \cup \{v\}; v, v')$ (tag $\mathrm{D}_2'$).

Now sum over all $D$ ($x \in D, y \in D^c$), all $(u, v) \in \vec{E}_i^*$, and both $s_2 \in \{-1, +1\}$, and collect the total coefficient multiplying a fixed target term $T(D_t; a, b)$ with $(a, b) \in \vec{E}_j^*$, $a \in D_t$, $b \in D_t^c$. Note that every tag flips at most one vertex of $V$ (so $g \in D \iff g \in D_t$), preserves $x \in D_t$ and $y \in D_t^c$, and originates from one of the two plaquettes flanking $(a, b)$: set $p_\pm = a \pm e_i$ and $q_\pm = b \pm e_i$. For a fixed side $s_1 \in \{-1, +1\}$ with bits $(p_s, q_s) = (\mathbf{1}_{p_{s_1} \in D_t}, \mathbf{1}_{q_{s_1} \in D_t})$ and opposite-side bits $(p_o, q_o)$:
- $(p_s, q_s) = (0, 0)$: receives at most four distinct source contributions (each with the outer factor $1/2$): $\mathrm{A}_1$ from $(D_t; a, p_{s_1})$, $\mathrm{C}_1$ from $(D_t \cup \{q_{s_1}\}; a, p_{s_1})$, $\mathrm{D}_1$ from $(D_t \cup \{b\}; a, p_{s_1})$, and $\mathrm{D}_2$ from $(D_t \cup \{b\}; b, q_{s_1})$. If $y = b$, then $\mathrm{C}_1$ is absent (because in Case C with $u' = b = y$, the no-flip branch $\mathrm{C}_{2b}$ was taken instead of flipping $v' = q_{s_1}$) and $\mathrm{D}_1, \mathrm{D}_2$ are absent (because $b = y$ cannot lie in $D = D_t \cup \{b\}$). If $x = a$, then in $\mathrm{D}_1$ we have $x = u$ and in $\mathrm{D}_2$ we have $x = u'$, giving the boundary forms of $d_1, d_2$; both arise from distinct source edges $(a, p_{s_1})$ and $(b, q_{s_1})$ on the source set $D_t \cup \{b\}$ and are summed. Let $a_2 \in \{0, 1\}, a_3 \in \{0, 1, 2\}$ count the remaining lattice neighbors of $a$ in $D_t$ along axes $j, k$ (excluding $b, p_+, p_-$), and let $b_2 \in \{0, 1\}, b_3 \in \{0, 1, 2\}$ count the remaining lattice neighbors of $b$ in $D_t$ along axes $j, k$ (excluding $a, q_+, q_-$), so $N_{D_t \setminus \{a, p_{s_1}\}}(a) \setminus \{g\}$ has multiset bounded by $R_B(p_o)$ (multiplicities $(p_o, a_2, a_3)$) and $N_{D_t \setminus \{a, q_{s_1}\}}(b) \setminus \{g\}$ has multiset bounded by $R_C(q_o)$ (multiplicities $(q_o, b_2, b_3)$). In tag $\mathrm{D}_1$, the source maps $(D \setminus \{u'\}; u, u') = (D_t; a, b)$, so $(u, u') = (a, b)$ and $(v, v') = (p_{s_1}, q_{s_1})$: Lemma 4 sees $(B, C) \mapsto (R_B(p_o), R_C(q_o))$ and the flipped vertex added to $D^c$ is $u' = b$, giving $C_{\mathrm{out}}(u') = C_C^-(q_o)$ (from $N_{D_t^c}(b) \setminus \{q_{s_1}, g\}$) and yielding $\widetilde{d}_1 \le d_1(p_o, q_o)$. In tag $\mathrm{D}_2$, by contrast, the source maps $(D \setminus \{u\}; u', u) = (D_t; a, b)$, so the roles are **reversed**: $(u, u') = (b, a)$ and $(v, v') = (q_{s_1}, p_{s_1})$. Applying Lemma 4 to $(u, u') = (b, a)$ therefore gives $B = N_{D_t \setminus \{a\}}(b) \setminus \{g\} \mapsto R_C(q_o)$, $C = N_{D_t \setminus \{a\}}(a) \setminus \{g\} \mapsto R_B(p_o)$, and the flipped vertex added to $D^c$ is $u = b$, again giving $C_{\mathrm{out}}(u) = C_C^-(q_o)$ (from $N_{D_t^c}(b) \setminus \{q_{s_1}, g\}$) and yielding $\widetilde{d}_2 \le d_2(p_o, q_o)$ in Section 1.2 (for $x = a = u'$, Lemma 4(3) produces $\mathrm{sh}(\{r_j^{\mathrm{hi}}\} \cup R_C(q_o) \cup \gamma_D \{r_h\}) / (s_i^- C_C^-(q_o))$).
- $(p_s, q_s) = (1, 1)$: symmetrically receives at most $\mathrm{B}_1$ from $(D_t; q_{s_1}, b)$, $\mathrm{C}_1'$ from $(D_t \setminus \{p_{s_1}\}; q_{s_1}, b)$, $\mathrm{D}_1'$ from $(D_t \setminus \{a\}; q_{s_1}, b)$, and $\mathrm{D}_2'$ from $(D_t \setminus \{a\}; p_{s_1}, a)$, with $\mathrm{C}_1', \mathrm{D}_1', \mathrm{D}_2'$ absent when $x = a$. Mirroring side $(0, 0)$, tag $\mathrm{D}_1'$ has $(v, v') = (b, a)$ (giving $(R_{C^c}(q_o), R_{B^c}(p_o))$ and denominator $\widetilde{C}_C^-(p_o)$), whereas tag $\mathrm{D}_2'$ has reversed $(v, v') = (a, b)$ (giving $(R_{B^c}(p_o), R_{C^c}(q_o))$ and the same denominator $\widetilde{C}_C^-(p_o)$ from expanding $v = a$ in $D_t$).
- $(p_s, q_s) = (0, 1)$: receives at most two distinct no-flip Case C contributions: $\mathrm{C}_{2a}$ from $(D_t; q_{s_1}, b)$ (with $v' = a$, weight $1$ if $x = a$ else $1/2$) and $\mathrm{C}_{2b}$ from $(D_t; a, p_{s_1})$ (with $u' = b$, weight $1$ if $y = b$ and $x \ne q_{s_1}$, else $1/2$; dropping the constraint $x \ne q_{s_1}$ gives $\mathbf{1}_{y=b} + \frac{1}{2}\mathbf{1}_{y \ne b}$). In $\mathrm{C}_{2a}$, $p_{s_1}, b \notin D_t$, so $N_{D_t}(a)$ has multiplicities $(p_o, a_2, a_3)$ plus $\gamma_D$; in $\mathrm{C}_{2b}$, $a, q_{s_1} \in D_t$, so $N_{D_t^c}(b)$ has multiplicities $(1 - q_o, 1 - b_2, 2 - b_3)$ plus $\gamma_{D^c}$.
- $(p_s, q_s) = (1, 0)$: receives zero contributions.

Note that across all ten tags, the 12-site disjointness ensures every pair $(D; u, v)$ with $s_2 \in \{-1, +1\}$ is counted at most once with the listed weight (also verified exhaustively on $\mathbb{T}_4^3$ in check A4 of `verify.py`). Summing the two sides gives a total coefficient at most $\frac{1}{2}(\Lambda_{(p_+, q_+)}(p_-, q_-) + \Lambda_{(p_-, q_-)}(p_+, q_+)) \le W_{\mathrm{spin}}$. Because every term $T(D_t; a, b) \ge 0$, combining with (21) establishes (5), (6), and (7).

Part 3 is verified in exact rational arithmetic in Part B of `verify.py` (using the exact 23-tile dyadic partition of the $(r_i, r_j, r_k)$-box $[3/2, 8/5]^3$ generated deterministically by `build_cspin_hom_tiles` and checked by `verify_exact_partition` for pairwise interior disjointness and exact total volume $(1/10)^3$):
- On $[3/2, 8/5]^3$ in one box ($h = 0$), $W_{\mathrm{spin}} < 33.511998581$, so $c_{\mathrm{spin}} > 0.029840058 > 149/5000 > 1/34$ (stated rational `149/5000`: $> 5.363\times$ #5389, $> 28.810\times$ #4685; raw certified value: $> 5.370\times$ #5389, $> 28.848\times$ #4685).
- On the 23 tiles ($h = 0$), $\max W_{\mathrm{spin}} < 29.478214119 < 59/2$, so $c_{\mathrm{spin}} > 0.033923357 > 2/59 > 1/30$ on every tile (worst tile 06; stated rational `2/59`: $> 6.100\times$ #5389, $> 32.772\times$ #4685; raw certified value: $> 6.105\times$ #5389, $> 32.796\times$ #4685), hence for every homogeneous $K \in \mathcal{B}$ and every inhomogeneous assignment inside a single tile. The table below lists all 23 tiles (ceilings/floors at $10^6$):

  | Tile | $[r_i^{\mathrm{lo}}, r_i^{\mathrm{hi}}] \times [r_j^{\mathrm{lo}}, r_j^{\mathrm{hi}}] \times [r_k^{\mathrm{lo}}, r_k^{\mathrm{hi}}]$ | $W_{\mathrm{spin}}$ ceil | $c_{\mathrm{spin}}$ floor |
  |---|---|---|---|
  | 00 | $[3/2, 31/20] \times [3/2, 31/20] \times [3/2, 31/20]$ | $29.458984$ | $0.033945$ |
  | 01 | $[3/2, 61/40] \times [3/2, 61/40] \times [31/20, 63/40]$ | $29.260953$ | $0.034175$ |
  | 02 | $[3/2, 121/80] \times [3/2, 121/80] \times [63/40, 127/80]$ | $29.149125$ | $0.034306$ |
  | 03 | $[3/2, 241/160] \times [3/2, 121/80] \times [127/80, 8/5]$ | $29.465463$ | $0.033938$ |
  | 04 | $[241/160, 121/80] \times [3/2, 121/80] \times [127/80, 8/5]$ | $29.250983$ | $0.034186$ |
  | 05 | $[3/2, 121/80] \times [121/80, 61/40] \times [63/40, 8/5]$ | $29.404929$ | $0.034007$ |
  | 06 | $[121/80, 61/40] \times [3/2, 61/40] \times [63/40, 8/5]$ | $29.478215$ | $0.033923$ |
  | 07 | $[3/2, 61/40] \times [61/40, 31/20] \times [31/20, 63/40]$ | $28.944258$ | $0.034549$ |
  | 08 | $[3/2, 121/80] \times [61/40, 123/80] \times [63/40, 8/5]$ | $29.259912$ | $0.034176$ |
  | 09 | $[3/2, 121/80] \times [123/80, 31/20] \times [63/40, 8/5]$ | $29.131239$ | $0.034327$ |
  | 10 | $[121/80, 61/40] \times [61/40, 31/20] \times [63/40, 8/5]$ | $29.172917$ | $0.034278$ |
  | 11 | $[61/40, 31/20] \times [3/2, 61/40] \times [31/20, 8/5]$ | $29.365542$ | $0.034053$ |
  | 12 | $[61/40, 31/20] \times [61/40, 31/20] \times [31/20, 8/5]$ | $28.967947$ | $0.034520$ |
  | 13 | $[3/2, 31/20] \times [31/20, 8/5] \times [3/2, 31/20]$ | $28.864699$ | $0.034644$ |
  | 14 | $[3/2, 61/40] \times [31/20, 63/40] \times [31/20, 63/40]$ | $28.692680$ | $0.034852$ |
  | 15 | $[3/2, 121/80] \times [31/20, 63/40] \times [63/40, 8/5]$ | $29.351896$ | $0.034069$ |
  | 16 | $[121/80, 61/40] \times [31/20, 63/40] \times [63/40, 8/5]$ | $28.932628$ | $0.034563$ |
  | 17 | $[3/2, 61/40] \times [63/40, 8/5] \times [31/20, 8/5]$ | $29.371429$ | $0.034046$ |
  | 18 | $[61/40, 31/20] \times [31/20, 8/5] \times [31/20, 8/5]$ | $29.397893$ | $0.034016$ |
  | 19 | $[31/20, 8/5] \times [3/2, 31/20] \times [3/2, 31/20]$ | $28.035295$ | $0.035669$ |
  | 20 | $[31/20, 63/40] \times [3/2, 31/20] \times [31/20, 8/5]$ | $29.260887$ | $0.034175$ |
  | 21 | $[63/40, 8/5] \times [3/2, 31/20] \times [31/20, 8/5]$ | $28.637922$ | $0.034918$ |
  | 22 | $[31/20, 8/5] \times [31/20, 8/5] \times [3/2, 8/5]$ | $29.026451$ | $0.034451$ |

  Evaluating all 8 corners of $[3/2, 8/5]^3$ confirms that $(3/2, 3/2, 8/5)$ is the unique worst corner, where $29.028950 < W_{\mathrm{spin}} \le 29.028951$ ($c_{\mathrm{spin}} > 0.034448$).
- For $h > 0$, `verify.py` evaluates $W_{\mathrm{spin}}$ on $[3/2, 8/5]^3$ at $r_h \in \{10001/10000, 101/100, 11/10, 3/2, 2\}$ and verifies $W_{\mathrm{spin}}^{\mathrm{simple}} \ge W_{\mathrm{spin}}$; by monotonicity of $W_{\mathrm{spin}}$ in $r_h$, each bound holds uniformly for all $h$ with $1 \le e^{2h} \le r_h$ (i.e., $0 \le h \le \frac{1}{2}\log r_h$). $\square$

---

## 4. Proof of Theorem 2 (All Increasing $q = 2$ FK Observables)

### 4.1. Multi-edge monotone-difference FKG inequality

Let $G = (V, E)$ be a finite multigraph with couplings $K_e > 0$ and zero-field $q = 2$ random-cluster law $\phi$, and let $F : \{0, 1\}^E \to \mathbb{R}$ be any parameter-independent increasing function. By the standard Russo-type covariance identity (since $\log \phi(\omega) = \text{const} + \sum_e \omega_e \log(e^{2 K_e} - 1) + k(\omega) \log 2$ and $\frac{d}{d K_e} \log(e^{2 K_e} - 1) = \frac{2 e^{2 K_e}}{e^{2 K_e} - 1} = \frac{2}{p_e}$),
$$
D_e \phi(F) = \frac{2}{p_e} \operatorname{Cov}_\phi(F, I_e) \ge 0.
\tag{28}
$$
Because $k(\omega) = |V| - r(\omega)$ is supermodular (by submodularity of graphic rank), $\phi$ satisfies the FKG lattice condition; moreover, for any subset $T \subseteq E$ and any assignment $m \in \{0, 1\}^T$, the conditional measure $\phi(\cdot \mid \omega_T = m)$ is the $q = 2$ random-cluster law on the graph minor $G_m$ obtained from $G$ by deleting $\{e \in T : m_e = 0\}$ and contracting $\{e \in T : m_e = 1\}$ (keeping any resulting parallel edges as distinct bonds). Hence: (i) $\phi(\cdot \mid \omega_T = m)$ satisfies FKG; (ii) for any increasing $F$, the conditional expectation $h_F(m) := \mathbb{E}_\phi[F \mid \omega_T = m]$ is coordinatewise nondecreasing in $m \in \{0, 1\}^T$; and (iii) the marginal law of $\omega_T$ satisfies FKG (since any increasing function of $\omega_T$ is an increasing function of $\omega$).

For two distinct edges $e, f \in E$ and any assignment $\omega_T = m$ on $T \subseteq E \setminus \{e, f\}$, define the conditional response ratio
$$
R_{ef \mid \omega_T = m} := \frac{p_e}{p_f} \frac{\operatorname{Cov}(I_e, I_f \mid \omega_T = m)}{\operatorname{Var}(I_e \mid \omega_T = m)}
= \frac{p_e}{p_f} \Bigl(\phi(I_f = 1 \mid I_e = 1, \omega_T = m) - \phi(I_f = 1 \mid I_e = 0, \omega_T = m)\Bigr) \ge 0.
\tag{29}
$$
Write $D_{g \mid T}(\omega_T) := \frac{2}{p_g} \operatorname{Cov}(F, I_g \mid \omega_T) \ge 0$ for $g \notin T$.

**Lemma 5 (Multi-edge monotone-difference FKG inequality and two-stage diagonal combination).**
1. *(Lower form.)* *Let $f \in E$ and let $S \subseteq E \setminus \{f\}$ be nonempty. Suppose constants $c_e \ge 0$ ($e \in S$) satisfy $R_{ef \mid \omega_{S \setminus \{e\}} = m'} \ge c_e$ for every $e \in S$ and every $m' \in \{0, 1\}^{S \setminus \{e\}}$. Then*
   $$
   D_f \phi(F) \ge \sum_{e \in S} c_e D_e \phi(F) + \mathbb{E}_\phi\bigl[D_{f \mid S}\bigr].
   \tag{30}
   $$
2. *(Upper form.)* *Let $g \in E$ and let $S \subseteq E \setminus \{g\}$ be nonempty. Suppose constants $\rho_{e, g} \ge 0$ ($e \in S$) satisfy $R_{eg \mid \omega_{S \setminus \{e\}} = m'} \le \rho_{e, g}$ for every $e \in S$ and every $m' \in \{0, 1\}^{S \setminus \{e\}}$. Then*
   $$
   \mathbb{E}_\phi\bigl[D_{g \mid S}\bigr] \ge D_g \phi(F) - \sum_{e \in S} \rho_{e, g} D_e \phi(F).
   \tag{31}
   $$
3. *(Two-stage four-edge combination.)* *Let $f = \{Y, O\}$ be a $j$-edge with $Y = (0, 0, 0)$, $O = -e_j$ (in local coordinates), and define its four adjacent $i$-edges*
   $$
   e_1 = \{O, X\},\quad e_2 = \{O, Z\},\quad e_3 = \{Y, W\},\quad e_4 = \{Y, Z'\},
   $$
   *where $W = e_i$, $X = e_i - e_j$, $Z = -e_i - e_j$, $Z' = -e_i$. Put $S_0 = \{e_2, e_3\}$ (the vertex-disjoint diagonal pair) and $S_1 = \{e_1, e_4\}$ (the complementary diagonal pair). Suppose $a_0 \ge 0$ and $b_0 \ge 0$ satisfy*
   $$
   R_{e_3 f \mid I_{e_2} = s} \ge a_0, \quad R_{e_2 f \mid I_{e_3} = s} \ge a_0 \qquad (s \in \{0, 1\}),
   \tag{32}
   $$
   $$
   R_{e f \mid \omega_{(S_0 \cup S_1) \setminus \{e\}} = m'} \ge b_0 \qquad \bigl(e \in \{e_1, e_4\},\; m' \in \{0, 1\}^3\bigr),
   \tag{33}
   $$
   *and suppose all four $i$-edges have $p_e \in [p_i^{\mathrm{lo}}, p_i^{\mathrm{hi}}] \subset (0, 1)$. Put $\rho := p_i^{\mathrm{hi}} (1 - p_i^{\mathrm{lo}}) / (2 - p_i^{\mathrm{lo}})$. Then*
   $$
   D_f \phi(F) \ge (a_0 - 2 \rho b_0)\bigl(D_{e_2} \phi(F) + D_{e_3} \phi(F)\bigr) + b_0 \bigl(D_{e_1} \phi(F) + D_{e_4} \phi(F)\bigr).
   \tag{34}
   $$

*Proof.* (1) By the law of total covariance, putting $h_F(m) = \mathbb{E}[F \mid \omega_S = m]$ and $h_f(m) = p_f^{-1} \phi(I_f = 1 \mid \omega_S = m)$,
$$
D_f \phi(F) = 2 \operatorname{Cov}\bigl(h_F(\omega_S), h_f(\omega_S)\bigr) + \mathbb{E}\bigl[D_{f \mid S}\bigr].
$$
Set $\psi(m) := \sum_{e \in S} (c_e / p_e) m_e$. For every $e \in S$ and $m' \in \{0, 1\}^{S \setminus \{e\}}$, writing $(m', s_e)$ for the configuration with $\omega_e = s$, (29) gives
$$
(h_f - \psi)(m', 1_e) - (h_f - \psi)(m', 0_e) = \frac{1}{p_e} \bigl(R_{ef \mid \omega_{S \setminus \{e\}} = m'} - c_e\bigr) \ge 0.
$$
Thus $h_f - \psi$ is coordinatewise nondecreasing on $\{0, 1\}^S$. Since $h_F$ is also nondecreasing and $\omega_S$ is positively associated, $\operatorname{Cov}(h_F(\omega_S), h_f(\omega_S) - \psi(\omega_S)) \ge 0$. Hence
$$
2 \operatorname{Cov}(h_F(\omega_S), h_f(\omega_S)) \ge 2 \operatorname{Cov}(h_F(\omega_S), \psi(\omega_S)) = \sum_{e \in S} c_e \frac{2}{p_e} \operatorname{Cov}(h_F(\omega_S), I_e) = \sum_{e \in S} c_e D_e \phi(F),
$$
since $\operatorname{Cov}(\mathbb{E}[F \mid \omega_S], I_e) = \operatorname{Cov}(F, I_e)$ for $e \in S$. This proves (30), with no subtraction term.

(2) Putting $h_g(m) = p_g^{-1} \phi(I_g = 1 \mid \omega_S = m)$ and $\widetilde{\psi}(m) = \sum_{e \in S} (\rho_{e, g} / p_e) m_e$, the same calculation shows $\widetilde{\psi} - h_g$ is coordinatewise nondecreasing on $\{0, 1\}^S$, so $2 \operatorname{Cov}(h_F(\omega_S), h_g(\omega_S)) \le \sum_{e \in S} \rho_{e, g} D_e \phi(F)$. Subtracting from $D_g \phi(F)$ gives (31).

(3) Apply (1) with $S = S_0$ to get $D_f \ge a_0 (D_{e_2} + D_{e_3}) + \mathbb{E}[D_{f \mid S_0}]$. On each slice $\omega_{S_0} = m_0 \in \{0, 1\}^2$, apply (1) to the conditional $q = 2$ FK law $\phi(\cdot \mid \omega_{S_0} = m_0)$ with $S = S_1$ (dropping the nonnegative residual) to get $D_{f \mid S_0}(m_0) \ge b_0 (D_{e_1 \mid S_0}(m_0) + D_{e_4 \mid S_0}(m_0))$. Taking expectation over $\omega_{S_0}$ and applying (2) with $S = S_0$ to each $g \in \{e_1, e_4\}$ requires an upper bound on $R_{eg \mid I_{e'} = s}$ ($e \in S_0, e' \in S_0 \setminus \{e\}$). Conditioning further on all bonds in $E \setminus \{g\}$, the opening probability of $g$ is either $p_g$ (if the endpoints of $g$ are connected outside $g$, including if $g$ is a loop) or $p_g / (2 - p_g)$ (if disconnected). Hence both conditional probabilities in (29) lie in $[p_g / (2 - p_g), p_g]$, so
$$
R_{eg \mid I_{e'} = s} \le \frac{p_e}{p_g} \Bigl(p_g - \frac{p_g}{2 - p_g}\Bigr) = p_e \frac{1 - p_g}{2 - p_g} \le p_i^{\mathrm{hi}} \frac{1 - p_i^{\mathrm{lo}}}{2 - p_i^{\mathrm{lo}}} = \rho,
$$
since $p \mapsto (1 - p)/(2 - p)$ is strictly decreasing on $[0, 1)$ (as in #5389, §2). Substituting $\mathbb{E}[D_{g \mid S_0}] \ge D_g - \rho(D_{e_2} + D_{e_3})$ for both $g = e_1$ and $g = e_4$ gives (34). $\square$

### 4.2. Reduction to pinned spin covariances (following #4685 and #5389)

By the Edwards--Sokal coupling on any finite ferromagnetic multigraph $H$ (no self-loops at $e_3$ or $f$), conditional on spins $\sigma$, distinct edges open independently with probabilities $p_e (1 + \sigma_{e^-} \sigma_{e^+})/2$. In particular, for $e_3 = \{Y, W\}$ and $f = \{Y, O\}$ (even if $f$ becomes **parallel** to $\{Z', Z\}$ after contracting both $e_2$ and $e_4$, $e_3$ and $f$ remain distinct non-loop edges provided $Y \notin \{W, O\}$ and $W \ne O$ in the minor):
- Since $e_3$ cancels in both conditional probabilities on the right of (29), $R_{e_3 f \mid \omega_T = m} / p_{e_3}$ is independent of $K_{e_3}$. Thus $R_{e_3 f \mid \omega_T = m}$ is minimized over $K_{e_3} \in [K_i^{\mathrm{lo}}, K_i^{\mathrm{hi}}]$ at $K_{e_3} = K_i^{\mathrm{lo}}$ ($p_{e_3} = p_i^{\mathrm{lo}} = 1 - (r_i^{\mathrm{lo}})^{-1}$).
- Putting $u = \phi(I_{e_3} = 1) = \frac{p_{e_3}}{2}(1 + m)$ with $m = \langle \sigma_Y \sigma_W \rangle_H = \langle \sigma_W \mid \sigma_Y = + \rangle_H$ and $C = \operatorname{Cov}_H(\sigma_Y \sigma_W, \sigma_Y \sigma_O) = \operatorname{Cov}_H(\sigma_W, \sigma_O \mid \sigma_Y = +)$, conditional independence given $\sigma$ gives $\operatorname{Cov}(I_{e_3}, I_f) = \frac{p_{e_3} p_f}{4} C$, so
  $$
  R_{e_3 f} = \frac{p_{e_3}^2 C}{4 u (1 - u)} = \frac{C}{(1 + m)(K_d - m)}, \qquad K_d := \frac{2}{p_i^{\mathrm{lo}}} - 1 = \frac{r_i^{\mathrm{lo}} + 1}{r_i^{\mathrm{lo}} - 1}.
  \tag{35}
  $$
- By lattice symmetry, the 180-degree rotation $\tau(x_i, x_j, x_k) = (-x_i, -1 - x_j, x_k)$ swaps $Y \leftrightarrow O$ (fixing $f$), swaps $e_3 \leftrightarrow e_2$, swaps $e_4 \leftrightarrow e_1$, and preserves all three coordinate axes (hence preserves the axis-aligned box $[K^{\mathrm{lo}}, K^{\mathrm{hi}}]$). Likewise, reflecting $x_i \mapsto -x_i$ swaps $e_3 \leftrightarrow e_4$ and $e_1 \leftrightarrow e_2$. Therefore, to prove (32) uniformly over all couplings in $[K^{\mathrm{lo}}, K^{\mathrm{hi}}]$ it suffices to bound $R_{e_3 f \mid I_{e_2} = s}$ for $s \in \{0, 1\}$; to prove (33) it suffices to bound $R_{e_3 f \mid I_{e_1} = m_1, I_{e_2} = m_2, I_{e_4} = m_4}$ for all $(m_1, m_2, m_4) \in \{0, 1\}^3$.

Note why the diagonal pair $S_0 = \{e_2, e_3\}$ is substantially stronger than the collinear pair $\{e_3, e_4\}$ of #5389: when conditioning on $e_2 = \{O, Z\}$, neither endpoint of $e_2$ coincides with $Y$, so the pinned set remains the **single vertex** $P = \{Y\}$ (6 pin fields) in both slices $s = 0$ (edge $e_2$ deleted) and $s = 1$ (vertices $O, Z$ contracted into a single vertex $OZ$). By contrast, conditioning on the collinear edge $e_4 = \{Y, Z'\}$ merges $Z'$ with $Y$ and enlarges the pin to $P = \{Y, Z'\}$ (10 pin fields, or 9 when $e_2 = 1$).

For (33), when $r_i^{\mathrm{lo}} \le 2$ we have $K_d \ge 3$, so $m \mapsto (1 + m)(K_d - m)$ has derivative $K_d - 1 - 2m \ge 0$ on $[0, 1]$ and is nondecreasing. On the slice $m_4 = 0$ ($e_4$ deleted) with $Y$ pinned $+$, adding a $+$ pin at $Z'$ ($b_{Z'} \to +\infty$) decreases $C$ by Lemma 2 and increases $m$ by Lemma 1, producing the exact same conditional Ising model as the slice $m_4 = 1$ (where $Y$ and $Z'$ are identified into $P = \{Y, Z'\}$ and pinned $+$). This reduces the eight cases of (33) to the four cases $(m_1, m_2) \in \{0, 1\}^2$ with $m_4 = 1$ and $P = \{Y, Z'\}$. (When $m_2 = m_4 = 1$, $O = Z$ is adjacent to both $Y$ and $Z'$ via two parallel $j$-edges, so its pin field is their sum $K_f + K_{\{Z, Z'\}} \le 2 K_j^{\mathrm{hi}}$, while $Z$ is merged with $O$ and no longer a separate neighbor of $P$.)

Delete the pinned set $P$ from the minor $H$ to form the zero-field graph $H_0 = H \setminus P$, with exterior neighbor set $U = N_H(P)$ and pin fields $b_v > 0$ ($v \in U$, with $b_W = K_i^{\mathrm{lo}}$). Put $S_{\mathrm{pin}} = \sum_{v \in U} b_v \sigma_v$, $A = E_{H_0}[\cosh S_{\mathrm{pin}}]$, $\mathcal{X} = E_{H_0}[\sigma_W \sinh S_{\mathrm{pin}}]$, $g = E_{H_0}[\sigma_O \sigma_W]$, and let $C_b$ be the covariance of $\sigma_W$ and $\sigma_O$ under the tilted measure $E_{H_0}[\,\cdot\, e^{S_{\mathrm{pin}}}]/A$ (with mean $m = \mathcal{X}/A$ at $W$). In the regime $r_i^{\mathrm{lo}} \le 2$ (where $K_d \ge 3$, so $m \mapsto (1 + m)(K_d - m)$ is nondecreasing on $[0, 1]$), raising all pin fields $b_v$ for $v \in U \setminus \{W\}$ to their box maxima ($K_a^{\mathrm{hi}}$, or $2 K_j^{\mathrm{hi}}$ on $OZ$ when $m_2 = m_4 = 1$) decreases $C_b$ by Lemma 2 and increases $(1 + m)(K_d - m)$ by Lemma 1, so (35) is bounded below by the maximized-field ratio
$$
\frac{C_b}{(1 + \mathcal{X}/A)(K_d - \mathcal{X}/A)} = \frac{A^2 C_b}{(A + \mathcal{X})(K_d A - \mathcal{X})}.
\tag{36}
$$
(For general $r_i^{\mathrm{lo}} > 1$ in Section 4.3, we keep the unraised pin fields $b_v$ in (35) and (37) directly.)

### 4.3. Proof of Theorem 2(1) (global closed-form bound)

Apply Lemma 5(1) directly with $S = S_0 = \{e_2, e_3\}$ (no second stage, i.e., $b_0 = 0$) on $\mathbb{T}_L^3$ with $L \ge 4$. Note that the six vertices $\{Y, O, W, X, Z, Z'\}$ are pairwise distinct on $\mathbb{T}_L^3$ for $L \ge 4$, so $e_3$ and $f$ are distinct non-loops in both slices $I_{e_2} = 0, 1$, and $P = \{Y\}$ has $6$ distinct pin neighbors with unraised pin fields satisfying $\sum_{v \in U} b_v \le K_i^{\mathrm{lo}} + K_i^{\mathrm{hi}} + 2 K_j^{\mathrm{hi}} + 2 K_k^{\mathrm{hi}} = \frac{1}{2} \log \Pi_0$.

Applying (15) with spin subsets $S_1 = \{W\}$ and $S_2 = \{O\}$ on $H_0 = H \setminus P$ (for any nonnegative pin fields $(b_v)_{v \in U}$, in particular the unraised fields here),
$$
A^2 C_b = \frac{1}{2} E_{H_0 \times H_0}\Bigl[(\sigma_W - \tau_W)(\sigma_O - \tau_O) \exp\!\Bigl(\sum_{v \in U} b_v (\sigma_v + \tau_v)\Bigr)\Bigr]
= \frac{2}{Z_{H_0}^2} \sum_{\substack{D \subseteq V(H_0) \\ W, O \in D}} Z_D(2K, 0) Z_{D^c}(2K, 2b) \langle s_W s_O \rangle_{D, 2K, 0}.
\tag{37}
$$
Expanding $\exp(2 \sum_{v \in D^c} b_v s_v)$ yields nonnegative terms by Lemma 1. Keeping only the constant term $b = 0$ gives $A^2 C_b \ge g = E_{H_0}[\sigma_W \sigma_O]$. In $H_0 = H \setminus \{Y\}$, neither $\{W, X\}$ (axis $j$) nor $\{X, O\}$ (axis $i$) is deleted when $I_{e_2} = 0$ (nor is $X$ in $P$); deleting all other edges gives by Lemma 1
$$
g \ge \tanh(K_i^{\mathrm{lo}}) \tanh(K_j^{\mathrm{lo}}) = \frac{r_i^{\mathrm{lo}} - 1}{r_i^{\mathrm{lo}} + 1} \frac{r_j^{\mathrm{lo}} - 1}{r_j^{\mathrm{lo}} + 1}.
$$
(This also holds when $I_{e_2} = 1$, since contracting $e_2 = \{O, Z\}$ corresponds to sending $K_{e_2} \to +\infty$, which only increases $g$.)

For the unraised pin fields in (35), we have $C = C_b \ge g / A^2$ with $A = E_{H_0}[\cosh S_{\mathrm{pin}}] \le \cosh(\frac{1}{2} \log \Pi_0)$, so $A^2 \le \frac{(\Pi_0 + 1)^2}{4 \Pi_0}$. For the denominator of (35), in the original tilted graph, $W$ is distinct from $O, Z$ (and all 6 neighbors of $W$ remain distinct vertices, with the bond to $Y$ carrying $K_i^{\mathrm{lo}}$ and the other 5 carrying at most $K_i^{\mathrm{hi}}, K_j^{\mathrm{hi}}, K_j^{\mathrm{hi}}, K_k^{\mathrm{hi}}, K_k^{\mathrm{hi}}$), so averaging over $\sigma_W = \pm 1$ conditional on its 6 neighbors gives $0 \le m \le \tanh(K_i^{\mathrm{lo}} + K_i^{\mathrm{hi}} + 2 K_j^{\mathrm{hi}} + 2 K_k^{\mathrm{hi}}) = (\Pi_0 - 1)/(\Pi_0 + 1) = m_*$. The concave quadratic $m \mapsto (1 + m)(K_d - m)$ attains its maximum on $[0, \infty)$ at $m_{\mathrm{peak}} = (K_d - 1)/2$, hence its maximum on $[0, m_*]$ is $(1 + m_{\mathrm{eff}})(K_d - m_{\mathrm{eff}})$ with $m_{\mathrm{eff}} = \min(m_*, m_{\mathrm{peak}})$ (covering both $r_i^{\mathrm{lo}} \le 2$ and $r_i^{\mathrm{lo}} > 2$ without raising $b_v$). Therefore $R_{e_3 f \mid I_{e_2} = s} \ge \frac{1}{2} c_{\mathrm{FK}}^{\mathrm{glob}}$ for both $s \in \{0, 1\}$. Summing $D_f \ge \frac{1}{2} c_{\mathrm{FK}}^{\mathrm{glob}} (D_{e_2} + D_{e_3})$ over all $j$-edges $f$ of $\mathbb{T}_L^3$ counts every $i$-edge once as $e_2$ and once as $e_3$, proving (8). $\square$

### 4.4. Proof of Theorem 2(2)--(4) (punctured-lattice refinement, $z=0$-separator $B_3$, and $4\times 4\times 7$ transfer matrix)

Assume now $L \ge 8$ and $3/2 \le r_a^{\mathrm{lo}} \le r_a^{\mathrm{hi}} \le 8/5$ (so $r_i^{\mathrm{lo}} \le 2$ and $K_d \ge 13/3 > 3$, placing us in the maximized-field regime of (36)). Following #5389 (§§4--5), we sharpen (36) for each of the six required slices: Stage 0 (`1-pin`, $I_{e_2} \in \{0, 1\}$), and Stage 1 (`2-pin` $P = \{Y, Z'\}$, $(I_{e_1}, I_{e_2}) \in \{0, 1\}^2$), plus the unconditioned single-edge slice (`1-pin`, $e_2$ free).

1. **Single-site numerator bonus and pair deficit (#5389, §4).** In (37), for each $v \in U_{\mathrm{aux}} := U \setminus \{W, O\}$, write $e^{b_v(\sigma_v + \tau_v)} = 1 + \mathbf{1}_{v \in D^c}(2 \sinh^2 b_v + \sinh(2 b_v) \sigma_v)$. Retaining the constant term and the single-site $2 \sinh^2 b_v$ terms (every discarded term is nonnegative by Lemma 1), and noting that $2 E_{H_0 \times H_0}[\mathbf{1}_{v \in D^c} \mathbf{1}_{W, O \in D} \sigma_W \sigma_O] = \frac{1}{2}(g - G_{Wv} G_{Ov}) = \frac{1}{2} \operatorname{Cov}_{H_0}(\sigma_W, \sigma_O \mid \sigma_v = +)$ where $G_{pq} = E_{H_0}[\sigma_p \sigma_q]$, gives
   $$
   A^2 C_b \ge g + \sum_{v \in U_{\mathrm{aux}}} \sinh^2(b_v) \, (g - G_{Wv} G_{Ov}).
   \tag{38}
   $$
   Applying the constant-term lower bound of (37) to $\operatorname{Cov}_{H_0}(\sigma_W, \sigma_O \mid \sigma_v = +)$ on $H_0 \setminus \{v\}$ yields $g - G_{Wv} G_{Ov} \ge G_{WO}^{H_0 \setminus \{v\}} / A_v^2$, where $A_v = E_{H_0 \setminus \{v\}}\bigl[\cosh\bigl(\sum_{z \sim v,\, z \in V(H_0)} K_{vz} \sigma_z\bigr)\bigr]$. Given exact rational bounds $0 \le \underline{g}_v \le G_{WO}^{H_0 \setminus \{v\}}$ and $A_v^2 \le \overline{A}_v^2$, set $d_v := \underline{g}_v / \overline{A}_v^2$, so $g - G_{Wv} G_{Ov} \ge d_v$ and hence $G_{Wv} G_{Ov} \le g - d_v$.

2. **Affine denominator majorant (#5389, §5).** For any $m_0 \in [0, 1]$, put $D_0 = (1 + m_0)(K_d - m_0) > 0$, $\gamma_c = K_d + \frac{K_d - 1}{2} m_0 > 0$, and $\gamma_l = \frac{K_d - 1}{2} - m_0 \ge 0$ (since $K_d \ge 3$). The exact algebraic identity (verified symbolically over $\mathbb{Q}[K_d, m_0]$ in A5 of `verify.py`)
   $$
   D_0 (A + \mathcal{X})(K_d A - \mathcal{X}) = (\gamma_c A + \gamma_l \mathcal{X})^2 - \Bigl(\frac{K_d + 1}{2}\Bigr)^2 (\mathcal{X} - m_0 A)^2
   $$
   gives $(A + \mathcal{X})(K_d A - \mathcal{X}) \le D_0^{-1} (\gamma_c A + \gamma_l \mathcal{X})^2$. Writing $t_v = \tanh(b_v)$ and $J_0 = \prod_{v \in U} \cosh(b_v)$,
   $$
   \frac{\gamma_c A + \gamma_l \mathcal{X}}{J_0} = \sum_{T \subseteq U,\, |T| \text{ even}} w_T G_T, \qquad
   w_T := \gamma_c \prod_{v \in T} t_v + \gamma_l \prod_{v \in T \triangle \{W\}} t_v > 0.
   $$
   If $U_T \ge G_T$ are exact upper bounds on all even moments of $H_0$ (with $U_{Wv}, U_{Ov} > 0$), put $M_0 := \sum_{|T| \text{ even}} w_T U_T = \gamma_c \overline{A}_n + \gamma_l \overline{\mathcal{X}}_n$. Replacing $U_{WO}$ by $g$ and, for each $v \in U_{\mathrm{aux}}$, applying $w_{Ov}(U_{Ov} - G_{Ov}) + w_{Wv}(U_{Wv} - G_{Wv}) \ge \kappa_v (U_{Ov} U_{Wv} - G_{Ov} G_{Wv}) \ge \kappa_v (U_{Ov} U_{Wv} - g + d_v)$ where $\kappa_v := \min(w_{Ov}/U_{Wv}, w_{Wv}/U_{Ov})$ (using $(U_{Ov} - G_{Ov})(U_{Wv} - G_{Wv}) \ge 0$, and disjointness of the pairs $\{O, W\}$ and $\{O, v\}, \{W, v\}$ for all $v \in U_{\mathrm{aux}}$), yields $(\gamma_c A + \gamma_l \mathcal{X}) / J_0 \le \mathcal{M}(g)$, where
   $$
   \mathcal{M}(g) := M_0 - w_{WO}(U_{WO} - g) - \sum_{v \in U_{\mathrm{aux}}} \kappa_v (U_{Ov} U_{Wv} - g + d_v).
   $$
   (Note that for the two easy Stage-1 slices $(I_{e_1}, I_{e_2}) \in \{(1, 0), (1, 1)\}$, one may simply take $d_v = 0$ and drop the $v \in U_{\mathrm{aux}}$ subtraction, since those slices still substantially exceed the $(0, 0)$ slice (for example, exceeding $0.002614$ versus $0.000455$ in check C3).) Given $g_0 \le g \le 1$, any target $r > 0$ satisfies $D_0 (g + \sum_v d_v \sinh^2 b_v) - r J_0^2 \mathcal{M}(g)^2 \ge 0$ for all $g \in [g_0, 1]$ whenever it holds at both endpoints $g = g_0$ and $g = 1$ (since the expression is a quadratic in $g$ with strictly negative leading coefficient, and $\mathcal{M}(g) \ge \mathcal{M}(g_0) > 0$ is verified explicitly). Hence $R_{e_3 f \mid \cdot} \ge \min(r(g_0), r(1))$ with $r(g) := D_0 (g + \sum_v d_v \sinh^2 b_v) / (J_0^2 \mathcal{M}(g)^2)$.

3. **Exact finite-volume upper bounds via the $z = 0$-separator $B_3$ kernel.** Let $B_3 = \{v \in \mathbb{Z}^3 : \|v\|_1 \le 3\}$ (63 sites: origin, 6 arms at distance 1, 18 middle sites at distance 2, 38 outer sites at distance 3). Because $L \ge 8$, the translate $B_3(q) = q + B_3$ embeds injectively into $\mathbb{T}_L^3$ for every center $q \in \{Y\} \cup U_{\mathrm{aux}}$. To obtain $U_T$ on $H_0$, restrict to $B_3(Y) \setminus P$ (keeping $e_1, e_2$ deleted or contracted according to the slice), raise all internal and boundary couplings to $K_a^{\mathrm{hi}}$, and pin every vertex at $\|v - Y\|_1 = 4$ to $+1$; any contracted edge with one endpoint at distance $3$ and one at distance $4$ (which can occur when shifting to $B_3(v)$ for $v \in U_{\mathrm{aux}}$) pins the distance-$3$ endpoint to $+1$. By Lemma 1, every even moment increases (identifying distant pinned vertices when $L = 8$ has no effect because all of them are pinned to $+1$). Similarly, to obtain $\overline{A}_v^2$ for $v \in U_{\mathrm{aux}}$, center at $v$, remove $v$ and all sites of $P \cap B_3(v)$, keep any contracted edges from $\{e_1, e_2\}$ meeting $B_3(v)$ (restoring the deleted edges from $\{e_1, e_2\}$, i.e., omitting deletion constraints, raises even moments by Lemma 1), raise couplings to $K_a^{\mathrm{hi}}$, and pin distance-$4$ vertices to $+1$. (Removing $P \cap B_3(v)$ is strictly valid since $H_0 = H \setminus P$ already lacks $P$, and gives slightly tighter $\overline{A}_v^2$ than restoring $P$.)

   To compute these exact wired $B_3$ expectations rapidly in pure-Python integer arithmetic (with weight $a_k$ for agreeing spins and $b_k$ for disagreeing spins when $r_k^{\mathrm{hi}} = a_k / b_k$), we exploit the bipartite $k$-axis (denoted $z$) plane separator $z = 0$ (where the third coordinate corresponds to axis $k$, orthogonal to $(i, j)$). The $18$ middle sites split into $8$ sites on $z = 0$ (`M0`), $4$ on $z = +1$ (`Mp1`), $1$ on $z = +2$, and their $5$ mirrors on $z < 0$. The $38$ outer sites split into $12$ on $z = 0$ (touching only `M0` and distance $4$), $13$ on $z > 0$ (touching only `M0`, `Mp1`, $(0,0,2)$, and distance $4$), and $13$ on $z < 0$. The two halves $z > 0$ and $z < 0$ communicate solely through the $8$ spins of `M0` and the $4$ planar arms `A0` on $z = 0$. Conditioning on `M0` ($2^8 = 256$ states), each half sums over $(0, 0, \pm 2)$ ($2$ states), multiplies the $8$ outer sites at $z = \pm 1$ over `Mp1` ($16$ states), and executes a $4$-step 1D $z$-bond transform from `Mp1` to `A0`, reducing the state space from $2^{18} = 262{,}144$ to $256 \times 16 = 4{,}096$ exact integers (and reusing the $z > 0$ table for $z < 0$ whenever the graph and fields are $z$-symmetric). Note that `verify.py` cross-checks this kernel against $Z = 2^{62}$ at $r = 1$ and reproduces the published 9-digit values of #5389 ($\overline{A}_5^2(8/5) \in (2.054960536, 2.054960537)$ and free 2-pin $g_0(3/2) \in [0.059889235, 0.059889236)$) from scratch.

4. **Exact finite-volume lower bounds via $4 \times 4 \times 7$ transfer matrix and free $B_3$.** For the primary correlation $g_0$ in the slices (`1-pin` $I_{e_2} \in \{\text{free}, 0, 1\}$ and `2-pin` $(I_{e_1}, I_{e_2}) \in \{(0, 0), (0, 1)\}$), shift coordinates by $(x, y, z) \mapsto (x + 1, y + 2, z + 3)$ and restrict $H_0$ to the free-boundary $4 \times 4 \times 7$ box $\{0, 1, 2, 3\}^2 \times \{0, \dots, 6\}$ at couplings $K_a^{\mathrm{lo}}$ (keeping contractions/deletions in $z = 3$). Because $L \ge 8 > 7$, this $112$-site box embeds injectively in $\mathbb{T}_L^3$ (deleting all external sites and edges lowers $g$ by Lemma 1). All six key sites $Y = (1, 2, 3)$, $O = (1, 1, 3)$, $W = (2, 2, 3)$, $X = (2, 1, 3)$, $Z = (0, 1, 3)$, $Z' = (0, 2, 3)$ lie in the central plane $z = 3$. By $z \mapsto 6 - z$ reflection symmetry, `verify.py` propagates one $2^{16}$-entry exact integer half-partition vector across layers $z = 0 \to 1 \to 2$ (using a bit-rotated 16-step 1D $z$-bond sweep, cross-checked against both a direct non-rotated sweep and an exact $2^{11}$ brute-force spin sum on a contracted $2 \times 2 \times 3$ box in check A6) and contracts two copies against the $z = 3$ slice weights (with $z$-bonds to deleted sites in $P$ omitted). For the two easy Stage-1 slices $(I_{e_1}, I_{e_2}) \in \{(1, 0), (1, 1)\}$, $e_1 = \{O, X\}$ is contracted so the merged vertex $OX$ is directly adjacent to $W$ via $\{X, W\}$ (axis $j$), yielding the immediate 1-edge bound $g_0 \ge \tanh(K_j^{\mathrm{lo}})$ by Lemma 1. For the auxiliary correlations $\underline{g}_v$ ($v \in U_{\mathrm{aux}}$), `verify.py` uses exact free-boundary $B_3(Y) \setminus (P \cup \{v\})$ at $K_a^{\mathrm{lo}}$ (and the already-computed $4 \times 4 \times 7$ vector for $v = Z'$ and for $v = (-2, 0, 0)$, which shifts to $(-1, 2, 3)$ outside the $4 \times 4 \times 7$ box and is therefore already omitted).

5. **Exact certification and 22-tile homogeneous partition.**
   - *Single-edge (Theorem 2(2)):* On $[3/2, 8/5]^3$ with $e_2$ free and $m_0 = 3/5$, `verify.py` (C2) certifies $R_{e_3 f} > 0.004942279 > 494/100000$.
   - *Inhomogeneous (Theorem 2(3)):* On $[3/2, 8/5]^3$ with $m_0 = 3/5$, $\rho = (3/8)(2/3)/(5/3) = 3/20$, `verify.py` (C3) certifies $a_0 > 0.004858755$ (minimum of $I_{e_2} = 0$: $> 0.004858$ and $I_{e_2} = 1$: $> 0.005292$) and $b_0 > 0.000455254$ (minimum over $(0, 0)$: $> 0.000455$, $(0, 1)$: $> 0.000554$, $(1, 0)$: $> 0.003014$, and $(1, 1)$: $> 0.002614$), checks $a_0 - 2\rho b_0 > 0$, and sums (34) over all $j$-edges of $\mathbb{T}_L^3$ (counting each $i$-edge once in each role $e_1, e_2, e_3, e_4$) to obtain $c_{\mathrm{FK}} = 2 a_0 + 2(1 - 2\rho) b_0 > 0.010354868 > 207/20000 > 1/97$.
   - *Homogeneous (Theorem 2(4)):* `verify.py` (C4) partitions the $(r_i, r_j, r_k)$-box $[3/2, 8/5]^3$ into 22 axis-aligned dyadic tiles (all endpoint denominators at most $40$), checks exact total volume $(1/10)^3$ and pairwise interior disjointness, and evaluates all six slices (with $m_0 = 1/2$ if $r_i^{\mathrm{hi}} \le 31/20$, else $11/20$) on every tile. The table below lists all 22 tiles (truncated floors at $10^6$):

   | Tile | $[r_i^{\mathrm{lo}}, r_i^{\mathrm{hi}}] \times [r_j^{\mathrm{lo}}, r_j^{\mathrm{hi}}] \times [r_k^{\mathrm{lo}}, r_k^{\mathrm{hi}}]$ | $a_0$ floor | $b_0$ floor | $c_{\mathrm{FK}}$ floor |
   |---|---|---|---|---|
   | 00 | $[3/2, 61/40] \times [3/2, 61/40] \times [3/2, 61/40]$ | $0.006309$ | $0.000818$ | $0.013806$ |
   | 01 | $[3/2, 61/40] \times [3/2, 61/40] \times [31/20, 63/40]$ | $0.006325$ | $0.000832$ | $0.013856$ |
   | 02 | $[3/2, 61/40] \times [3/2, 61/40] \times [63/40, 8/5]$ | $0.006334$ | $0.000835$ | $0.013880$ |
   | 03 | $[3/2, 31/20] \times [3/2, 61/40] \times [61/40, 31/20]$ | $0.006170$ | $0.000788$ | $0.013471$ |
   | 04 | $[3/2, 31/20] \times [61/40, 31/20] \times [3/2, 61/40]$ | $0.006275$ | $0.000779$ | $0.013667$ |
   | 05 | $[3/2, 31/20] \times [61/40, 31/20] \times [61/40, 31/20]$ | $0.006276$ | $0.000785$ | $0.013676$ |
   | 06 | $[3/2, 31/20] \times [61/40, 31/20] \times [31/20, 63/40]$ | $0.006278$ | $0.000788$ | $0.013686$ |
   | 07 | $[3/2, 31/20] \times [61/40, 31/20] \times [63/40, 8/5]$ | $0.006282$ | $0.000790$ | $0.013697$ |
   | 08 | $[3/2, 31/20] \times [31/20, 63/40] \times [3/2, 61/40]$ | $0.006371$ | $0.000775$ | $0.013853$ |
   | 09 | $[3/2, 31/20] \times [31/20, 63/40] \times [61/40, 31/20]$ | $0.006370$ | $0.000780$ | $0.013858$ |
   | 10 | $[3/2, 31/20] \times [31/20, 63/40] \times [31/20, 63/40]$ | $0.006371$ | $0.000782$ | $0.013863$ |
   | 11 | $[3/2, 31/20] \times [31/20, 8/5] \times [63/40, 8/5]$ | $0.006179$ | $0.000727$ | $0.013399$ |
   | 12 | $[3/2, 31/20] \times [63/40, 8/5] \times [3/2, 61/40]$ | $0.006456$ | $0.000770$ | $0.014017$ |
   | 13 | $[3/2, 31/20] \times [63/40, 8/5] \times [61/40, 31/20]$ | $0.006454$ | $0.000773$ | $0.014017$ |
   | 14 | $[3/2, 31/20] \times [63/40, 8/5] \times [31/20, 63/40]$ | $0.006455$ | $0.000774$ | $0.014019$ |
   | 15 | $[61/40, 31/20] \times [3/2, 61/40] \times [3/2, 61/40]$ | $0.006668$ | $0.000851$ | $0.014561$ |
   | 16 | $[61/40, 31/20] \times [3/2, 61/40] \times [31/20, 63/40]$ | $0.006680$ | $0.000864$ | $0.014604$ |
   | 17 | $[61/40, 31/20] \times [3/2, 61/40] \times [63/40, 8/5]$ | $0.006689$ | $0.000867$ | $0.014625$ |
   | 18 | $[31/20, 8/5] \times [3/2, 31/20] \times [3/2, 31/20]$ | $0.006438$ | $0.000728$ | $0.013904$ |
   | 19 | $[31/20, 8/5] \times [3/2, 31/20] \times [31/20, 8/5]$ | $0.006433$ | $0.000736$ | $0.013907$ |
   | 20 | $[31/20, 8/5] \times [31/20, 8/5] \times [3/2, 31/20]$ | $0.006637$ | $0.000720$ | $0.014293$ |
   | 21 | $[31/20, 8/5] \times [31/20, 8/5] \times [31/20, 8/5]$ | $0.006631$ | $0.000726$ | $0.014288$ |

   Every tile clears $1339/100000 > 1/75$, with overall minimum exceeding $0.013399675$ on tile 11. $\square$

---

## 5. Proof of Theorem 3 (Infinite-Volume Consequences and Sharpness)

### 5.1. Infinite-volume ordering (Theorem 3(1))

For the spin observables, first take a single compact box $Q = \prod_{a=1}^3 [K_a^{\mathrm{lo}}, K_a^{\mathrm{hi}}] \subset (0, \infty)^3$, $h_0 \ge 0$, $c = \underline{c}_{\mathrm{spin}}(Q; h_0)$, and suppose $K, K' \in Q$ differ by an elementary transfer $K' - K = \delta (e_j - c e_i)$ with $\delta > 0$ and $i \ne j$ (so $K_i' = K_i - c \delta < K_i$, $K_j' = K_j + \delta > K_j$, $K_k' = K_k$). Fix $h \in [0, h_0]$ and an integer $M \ge 2$ (for the two-point function at $z \in \mathbb{Z}^3$, note $z = 0$ is trivial since $G_{K, h}^{\#}(0) = 1$, and for $z \ne 0$ take $M \ge \max(2, \lVert z \rVert_\infty + 1)$ so $z \in \Lambda_{M-1}$), and set $N = M + 6$.

- *Plus boundary:* Consider $\Lambda_N^+$ with time-dependent couplings $K_e(t) = K_i - t c \delta$ for $e \in E_i(\Lambda_M)$, $K_f(t) = K_j + t \delta$ for $f \in E_j(\Lambda_{M+1})$, and $K_e(t) = K_{a(e)}$ for all other bonds, with uniform field $h$. For all $t \in [0, 1]$, every bond stays in $[K_{a(e)}^{\mathrm{lo}}, K_{a(e)}^{\mathrm{hi}}]$. By Theorem 1(2) inequality (7) (where $V_h = \Lambda_N \cup \{g\}$ includes $g$ even at $h = 0$ because of the plus boundary), $\frac{d}{dt} \langle \sigma_x \sigma_y \rangle_{\Lambda_N^+, K(t), h} \ge 0$ for all distinct $x, y \in V_h$ (taking $x = 0, y = g$ for $\langle \sigma_0 \rangle$, or $x = 0, y = z$ for $\langle \sigma_0 \sigma_z \rangle$). At $t = 1$, every bond with at least one endpoint in $\Lambda_{M-1}$ lies in $E(\Lambda_M)$ and equals $K'$. Pinning all spins in $\Lambda_N \setminus \Lambda_{M-1}$ to $+1$ increases $\langle \sigma_x \sigma_y \rangle$ by Lemma 1, yielding $\langle \sigma_x \sigma_y \rangle_{\Lambda_{M+6}^+, K, h} \le \langle \sigma_x \sigma_y \rangle_{\Lambda_{M-1}^+, K', h}$. Sending $M \to \infty$ gives $m^+(K, h) \le m^+(K', h)$ and $G_{K, h}^+(z) \le G_{K', h}^+(z)$.
- *Free boundary:* Consider $\Lambda_N^{\mathrm{free}}$ with $K_e(t) = K_i - t c \delta$ for $e \in E_i(\Lambda_M)$ and $K_e(t) \equiv K_i'$ for $e \in E_i(\Lambda_N) \setminus E_i(\Lambda_M)$; $K_f(t) = K_j + t \delta$ for $f \in E_j(\Lambda_{M+1})$ and $K_f(t) \equiv K_j'$ for $f \in E_j(\Lambda_N) \setminus E_j(\Lambda_{M+1})$; and $K_e(t) \equiv K_k$ on $k$-edges, with uniform field $h$. Again every bond stays in $[K_{a(e)}^{\mathrm{lo}}, K_{a(e)}^{\mathrm{hi}}]$, so (7) gives $\langle \sigma_x \sigma_y \rangle_{\Lambda_N^{\mathrm{free}}, K(0), h} \le \langle \sigma_x \sigma_y \rangle_{\Lambda_N^{\mathrm{free}}, K(1), h}$. At $t = 0$, every bond in $E(\Lambda_M)$ equals $K$ and all outside bonds and fields are nonnegative, so deleting $\Lambda_N \setminus \Lambda_M$ lowers the expectation to $\langle \sigma_x \sigma_y \rangle_{\Lambda_M^{\mathrm{free}}, K, h}$ by Lemma 1. At $t = 1$, every bond of $\Lambda_N$ equals $K'$. Sending $M \to \infty$ gives $G_{K, h}^{\mathrm{free}}(z) \le G_{K', h}^{\mathrm{free}}(z)$ and, for $h > 0$ (taking $x = 0, y = g$), $m^{\mathrm{free}}(K, h) \le m^{\mathrm{free}}(K', h)$, while at $h = 0$ we have $m^{\mathrm{free}}(K, 0) = m^{\mathrm{free}}(K', 0) = 0$ trivially by spin-flip symmetry.

For a general $v = K' - K \in \mathcal{C}_c$ with $K, K' \in Q$, decompose $v$ into at most two elementary transfers $\delta_m (e_{j_m} - c e_{i_m})$ (with $v_{j_m} > 0, v_{i_m} < 0$, allocating each negative deficit $-v_i / c$ against the positive supplies $v_j$, possible since $\sum_{v_i < 0} (-v_i)/c = M(v)/c \le P(v) = \sum_{v_j > 0} v_j$) plus nonnegative coordinate increases. Each intermediate point moves monotonically in every coordinate and therefore stays in $Q$, so chaining the elementary transfers and applying Lemma 1 for the coordinate increases (and for raising $h$ to $h' \le h_0$) proves the single-box ordering. When $Q = \mathcal{B}$ and $h_0 = 0$ with $c = 2/59$, take the common refinement of the six coordinate-permuted copies of the 23-tile dyadic partition of $\mathcal{B}$ (under all permutations of $(r_1, r_2, r_3)$), and split the straight segment $s \mapsto K + s(K' - K)$ ($s \in [0, 1]$) at the finitely many times it crosses a face of this refinement. Each closed subsegment lies inside a single closed coordinate sub-box $Q_m$ that is simultaneously contained in a tile of the 23-tile partition for every ordered triple $(i, j, k)$, so $\underline{c}_{\mathrm{spin}}(Q_m; 0) \ge 2/59$ on $Q_m$; chaining the subsegments yields the result across all of $\mathcal{B}$. At $h = h' = 0$, summing over $z$ gives $\chi(K) \le \chi(K')$, and supermultiplicativity $G_K((m+n)b) \ge G_K(mb) G_K(nb)$ (Lemma 1 plus translation invariance) guarantees the existence of the limit $\xi_b(K)^{-1} = \lim_{n \to \infty} -n^{-1} \log G_K(nb)$ and preserves $\xi_b(K) \le \xi_b(K')$.

For a bounded increasing local $q = 2$ FK observable $F$ at $h = 0$ (depending on finitely many bonds), apply the same bulk-buffer interpolation (following #5389, `consequences.md`) on a single closed sub-box $Q_m$ (with $K' - K = \delta(e_j - c' e_i)$) inside $\Lambda_{M+10}^{\#}$ ($M$ large enough that the support of $F$ lies in $E(\Lambda_{M-1})$): set $K_e(t) = K_i - t c' \delta$ on $E_i(\Lambda_M)$ and $K_f(t) = K_j + t \delta$ on $E_j(\Lambda_{M+1})$, keeping outside couplings at $K$ for wired boundary ($\# = 1$) or at $K'$ for free boundary ($\# = 0$). Every edge $f \in E_j(\Lambda_{M+1})$ has both endpoints at $\ell_\infty$-distance at least $10 > 7$ from $\mathbb{Z}^3 \setminus \Lambda_{M+10}$, so summing the local five-bond inequality (34) over $f \in E_j(\Lambda_{M+1})$ counts every $e \in E_i(\Lambda_M)$ once in each of the four roles $e_1, e_2, e_3, e_4$ and drops remaining nonnegative terms $D_e \ge 0$ (since $a_0 - 2\rho b_0 > 0$ and $b_0 \ge 0$), yielding $\sum_{f \in E_j(\Lambda_{M+1})} D_f \ge [2 a_0 + 2(1 - 2\rho) b_0] \sum_{e \in E_i(\Lambda_M)} D_e \ge c' \sum_{e \in E_i(\Lambda_M)} D_e$. Integrating over $t \in [0, 1]$, wiring outside $\Lambda_{M-1}$ (for $\# = 1$) or deleting outside $\Lambda_M$ at $t = 0$ (for $\# = 0$) by FK monotonicity, and letting $M \to \infty$ gives $\phi_K^{\#}(F) \le \phi_{K'}^{\#}(F)$. For $Q = \mathcal{B}$, chaining across the common refinement of the six coordinate-permuted copies of the 22-tile partition yields $\phi_K^{\#}(F) \le \phi_{K'}^{\#}(F)$ for $c' = 1339/100000$ (and $c' = \underline{c}_{\mathrm{FK}}^{\mathrm{glob}}(Q)$ holds on any compact $Q \subset (0, \infty)^3$).

### 5.2. Global critical-surface shift bounds (Theorem 3(2))

Let $K^*, (K^*)' \in Q$ be distinct critical vectors with $w = (K^*)' - K^*$. Suppose first that $M(w) < c P(w)$, and pick $\varepsilon > 0$ small enough that $w_\varepsilon := (1 - \varepsilon) (K^*)' - (1 + \varepsilon) K^* = w - \varepsilon (K^* + (K^*)')$ still satisfies $M(w_\varepsilon) < c P(w_\varepsilon)$ and both $(1 + \varepsilon) K^*, (1 - \varepsilon) (K^*)'$ stay in a slightly enlarged box $Q_\varepsilon$ with $\underline{c}_{\mathrm{spin}}(Q_\varepsilon; 0) \ge M(w_\varepsilon) / P(w_\varepsilon)$ (by continuity of $c_{\mathrm{spin}}$ on $Q_\varepsilon$, or using the slightly larger constant $> 2/59$ already certified on $\mathcal{B}$ together with an outward padding of the 23 tiles when $Q = \mathcal{B}$). Then Theorem 3(1) gives $0 < m^+((1 + \varepsilon) K^*) \le m^+((1 - \varepsilon)(K^*)') = 0$, a contradiction. (If $K^*$ or $(K^*)'$ lies on the boundary of $Q = \mathcal{B}$, enlarge $[3/2, 8/5]^3$ and the abutting outer tile faces on each side by $\eta > 0$ small enough that the strict margin $29.478214119 < 29.5$ is preserved on all 23 tiles, since each $W_{\mathrm{spin}}$ is a continuous piecewise-rational function of the tile endpoints, and apply the six-permutation common refinement of the padded 23-tile partition.) Hence $M(w) \ge c P(w)$; swapping $K^*$ and $(K^*)'$ gives $P(w) = M(-w) \ge c P(-w) = c M(w)$, so $M(w) \le c^{-1} P(w)$.

For $J' = (J_1 + d, J_2, J_3)$ with $d > 0$, we have $s' \le s$ by Lemma 1, and in fact $s' < s$ (since $s' = s$ would give $w = (s d, 0, 0)$ with $M(w) = 0 < c s d = c P(w)$). Thus $w_2 = (s' - s) J_2 < 0$ and $w_3 = (s' - s) J_3 < 0$, while $w_1 = s'(J_1 + d) - s J_1 = s' d - (s - s') J_1$ must be strictly positive (since $w_1 \le 0$ would give $P(w) = 0 < M(w)$). Hence $P(w) = s' d - (s - s') J_1$ and $M(w) = (s - s')(J_2 + J_3)$. Substituting into $c P(w) \le M(w) \le c^{-1} P(w)$ and solving for $s - s'$ gives the stated two-sided inequality. For every $J \in (0, \infty)^3$, we have $\beta_c(J) \in (|J|^{-1}, \infty)$ with $|J| = 2(J_1 + J_2 + J_3)$ (Aizenman, Duminil-Copin, and Sidoravicius 2015, p. 4, under properties C1--C4), and $J \mapsto \beta_c(J)$ is coordinatewise nonincreasing (by Lemma 1) and homogeneous of degree $-1$. For any $J, J' \in (0, \infty)^3$, putting $\lambda := \min_a (J_a' / J_a) \le 1$ (if $\lambda \ge 1$ then $\beta_c(J') \le \beta_c(J)$ directly) gives $J' \ge \lambda J$ coordinatewise, so $\beta_c(J') \le \beta_c(\lambda J) = \lambda^{-1} \beta_c(J)$ and hence $\beta_c(J') - \beta_c(J) \le \beta_c(J) \frac{\max_a (J_a - J_a')}{\min_a J_a'}$; swapping $J$ and $J'$ shows $\beta_c$ is locally Lipschitz on $(0, \infty)^3$, hence differentiable almost everywhere by Rademacher's theorem. Dividing the finite-difference inequality by $d \downarrow 0$ and letting the box $Q$ shrink to the singleton $\{\beta_c(J) J\}$ yields (11) (by continuity of $c_{\mathrm{spin}}$ in $(r^{\mathrm{lo}}, r^{\mathrm{hi}})$ at $r_h = 1$).

### 5.3. Cone-approach logarithmic powers and joint $(K, h)$ envelope (Theorem 3(3))

Let $K^* \in \mathrm{int}(Q)$ be critical and $\liminf_{t \downarrow 0} (c P(v(t)) - M(v(t))) > 0$ with $v(t)$ bounded. Because $K^*$ has strictly positive coordinates and $v(t)$ is bounded, there exist $0 < \delta < \Delta$ and $t_1 > 0$ such that for all $t \in (0, t_1)$, $(1 \pm \Delta t) K^*, K^* \pm t v(t) \in Q$, $v(t) - \delta K^* \in \mathcal{C}_c$ (with strict inequality $M < c P$), and $\Delta K^* - v(t) \in (0, \infty)^3$. Theorem 3(1) directly yields $m^+((1 + \delta t) K^*) \le m^+(K^* + t v(t)) \le m^+((1 + \Delta t) K^*)$ and $Q_{\mathrm{obs}}((1 - \Delta t) K^*) \le Q_{\mathrm{obs}}(K^* - t v(t)) \le Q_{\mathrm{obs}}((1 - \delta t) K^*)$ for $Q_{\mathrm{obs}} \in \{\chi, \xi_b\}$. Moreover, $K^* + t v(t)$ is strictly supercritical (its lower bound $m^+((1 + \delta t) K^*)$ is strictly positive, even after scaling slightly down by $1 - \eta$ for small $\eta > 0$) and $K^* - t v(t)$ is strictly subcritical (its upper bound $m^+((1 - \delta t) K^*) = 0$, even after scaling slightly up; note that Duminil-Copin and Tassion 2016, p. 9, define $\langle \cdot \rangle_\beta^+ = \lim_{h \downarrow 0} \langle \cdot \rangle_{\beta, h}$ from the free-boundary limit, which agrees with the plus-boundary limit on $\mathbb{Z}^3$ by Aizenman, Duminil-Copin, and Sidoravicius 2015, (1.2)--(1.3), and in particular $m^+(K) = 0$ implies $\lim_{h \downarrow 0} m^{\mathrm{free}}(K, h) \le \inf_{h > 0} \inf_N \langle \sigma_0 \rangle_{\Lambda_N^+, K, h} = m^+(K) = 0$ by Lemma 1, so $\chi$ and $\xi_b$ are finite by Duminil-Copin and Tassion 2016, Theorem 2.1, and positive by Lemma 1). Dividing $-\log m^+$ or $\log Q_{\mathrm{obs}}$ by $\log(1/t)$ and noting $\frac{\log(1/(a t))}{\log(1/t)} \to 1$ as $t \downarrow 0$ for any fixed $a > 0$ equates the $\liminf$ and $\limsup$ separately with those along the thermal ray $(1 \pm t) K^*$, quantifying the qualitative cone mechanism of Bezuidenhout, Grimmett, and Kesten (1993, Theorems 1--3) and Grimmett (1994, §1, (1.1), (1.3)--(1.4)).

For the centered pressure remainder (adapting the mechanism of #5389, `consequences.md`, with every step proved in full below), let $p_L(K) := L^{-3} \log Z_{\mathbb{T}_L^3, K, 0}$. Partitioning large boxes into smaller boxes (bounding the log-weight of cut bonds by the sum of their absolute couplings) shows that $p(K) = \lim_{L \to \infty} p_L(K)$ exists, is finite, is convex on $\mathbb{R}^3$, and agrees with the free- and plus-boundary limits. Its partial derivative $\partial_{K_k} p_L(K) = L^{-3} \sum_{e = \{u, v\} \parallel k} \langle \sigma_u \sigma_v \rangle_{\mathbb{T}_L^3, K} \in [0, 1]$ is an average of two-point correlations (for $L \ge 4$), so by Theorem 1(1) (and $c \le c_{\mathrm{spin}} < 1$ from Section 1.2, which covers $i = j$) the symmetric Hessian $\nabla^2 p_L(K)$ has nonnegative entries satisfying the column bound $(\nabla^2 p_L)_{jk} \ge c (\nabla^2 p_L)_{ik}$ for all $i, j, k$ throughout $Q$ (for every tile of $\mathcal{B}$ when $c = 2/59$, and thus at every point $K \in \mathcal{B}$), and equivalently the row bound $(\nabla^2 p_L)_{kj} \ge c (\nabla^2 p_L)_{ki}$ by symmetry. For $\varepsilon \in \{-1, +1\}$, set $B_L(u) := p_L(K^* + \varepsilon u) - p_L(K^*) - \varepsilon u \cdot \nabla p_L(K^*)$, which is convex in $u$ with gradient $\nabla B_L(u) = \int_0^1 \nabla^2 p_L(K^* + \varepsilon s u) u \, ds$ (using $\varepsilon^2 = 1$). At $u = \delta t K^*$, every entry of $\nabla B_L(\delta t K^*)$ is nonnegative and its smallest entry is at least $c$ times its largest (by the column bound, since $K^*$ has positive entries), so $\nabla B_L(\delta t K^*) \cdot (v(t) - \delta K^*) \ge 0$; at $u = t v(t)$, every entry of $\nabla B_L(t v(t))$ is nonnegative (by the row bound, since $v(t) \in \mathcal{C}_c$), so $\nabla B_L(t v(t)) \cdot (\Delta K^* - v(t)) \ge 0$. Applying convexity $B_L(u_2) \ge B_L(u_1) + \nabla B_L(u_1) \cdot (u_2 - u_1)$ twice yields $B_L(\delta t K^*) \le B_L(t v(t)) \le B_L(\Delta t K^*)$.

To pass to $L \to \infty$, verify differentiability of $p$ at $K^* = \beta_c(J) J$. On $\mathbb{Z}^3$, the nearest-neighbor anisotropic model is reflection-positive across coordinate planes through vertices (conditioning on the spins in the plane splits the interaction with no crossing nearest-neighbor bonds) and across bond-bisecting coordinate planes (each plane preserves the couplings and crosses only ferromagnetic bonds orthogonal to it, with positive transfer eigenvalues $2 \cosh K_a, 2 \sinh K_a$), and its associated random walk has $E(q) = 4 \sum_{a=1}^3 J_a \sin^2(q_a / 2) \ge c_J \lVert q \rVert^2$ on all of $[-\pi, \pi]^3$ (since $\sin^2(x/2) \ge x^2 / \pi^2$ for $|x| \le \pi$), so $\int_{[-\pi, \pi]^3} E(q)^{-1} dq < \infty$ in $d = 3$; hence $m^+(K^*) = 0$ by Aizenman, Duminil-Copin, and Sidoravicius (2015, Proposition 1.3, Corollary 1.4, and §3.3, (1.16)--(1.19), (3.13)--(3.19)). By FKG ordering and spin-flip symmetry, the plus and minus states coincide, giving a unique infinite-volume Gibbs state at $K^*$ and thus $G_{K^*}^{\mathrm{free}}(e_a) = G_{K^*}^+(e_a)$ for each $a \in \{1, 2, 3\}$. For any $K \in (0, \infty)^3$, $a \in \{1, 2, 3\}$, and $1 \le R < (L - 1)/2$, placing a box of radius $R$ around each $a$-edge in $\mathbb{T}_L^3$ and deleting or wiring its boundary gives by Lemma 1: $G_{\Lambda_R^{\mathrm{free}}, K}(e_a) \le \partial_{K_a} p_L(K) \le G_{\Lambda_R^+, K}(e_a)$ (writing $G_{\Lambda_R^{\#}, K}(e_a) := \langle \sigma_0 \sigma_{e_a} \rangle_{\Lambda_R^{\#}, K}$). Letting $L \to \infty$ in $p_L(K^* + s e_a) - p_L(K^*) = \int_0^s \partial_{K_a} p_L(K^* + u e_a) \, du$ and then $R \to \infty$ shows that for every $s > 0$, $(p(K^* + s e_a) - p(K^*))/s \le G_{K^* + s e_a}^+(e_a)$, and for every $s < 0$, $(p(K^* + s e_a) - p(K^*))/s \ge G_{K^* + s e_a}^{\mathrm{free}}(e_a)$ (by monotonicity in $K$). Because $G_K^{\mathrm{free}}(e_a) = \sup_R G_{\Lambda_R^{\mathrm{free}}, K}(e_a)$ is lower semicontinuous and nondecreasing in $K$, it is left-continuous at $K^*$; because $G_K^+(e_a) = \inf_R G_{\Lambda_R^+, K}(e_a)$ is upper semicontinuous and nondecreasing in $K$, it is right-continuous at $K^*$. Combined with convexity of $p$, both one-sided partial derivatives $\partial_{K_a}^{\pm} p(K^*)$ equal $G_{K^*}^+(e_a) = G_{K^*}^{\mathrm{free}}(e_a)$, so every subgradient of $p$ at $K^*$ equals this single vector; hence $p$ is differentiable at $K^*$ and $\nabla p_L(K^*) \to \nabla p(K^*)$. Passing to $L \to \infty$ gives $B(\delta t K^*) \le B(t v(t)) \le B(\Delta t K^*)$. Moreover, for every $K \in Q$ (putting $K_{\max} := \max_a K_a^{\mathrm{hi}}$), Lemma 1 drops nonnegative off-diagonal covariances in $(\nabla^2 p_L(K))_{aa} = L^{-3} \sum_{e, e' \parallel a} \operatorname{Cov}(\sigma_e, \sigma_{e'}) \ge L^{-3} \sum_{e = \{u, v\} \parallel a} (1 - \langle \sigma_u \sigma_v \rangle^2)$; conditioning on all spins except $\sigma_u$ gives $0 \le \langle \sigma_u \sigma_v \rangle \le \tanh(6 K_{\max})$, so $1 - \langle \sigma_u \sigma_v \rangle^2 \ge \operatorname{sech}^2(6 K_{\max})$ and $(K^*)^\top \nabla^2 p_L(K) K^* \ge \sum_{a=1}^3 (K_a^*)^2 \operatorname{sech}^2(6 K_{\max}) =: 2 c_0 > 0$. By Taylor's formula, $B_L(t K^*) = t^2 \int_0^1 (1 - s)(K^*)^\top \nabla^2 p_L(K^* + \varepsilon s t K^*) K^* \, ds \ge c_0 t^2$, and letting $L \to \infty$ yields $B(t K^*) \ge c_0 t^2 > 0$.

Now fix $v \in \mathbb{R}^3$ (independent of $t$) with $c P(v) - M(v) > 0$, and put $b_v(t) := B(t v)$ and $b_{K^*}(t) := B(t K^*)$. Both are nonnegative and convex on $[0, t_1)$ with $b_v(0) = 0$ and $b'_{v, +}(0) = 0$ (since $B$ is differentiable at $0$ with $\nabla B(0) = 0$), and because $|\partial_{K_a} p_L| \le 1$, we have $0 \le b'_{v, -}(t) \le b'_{v, +}(t) \le 2 \sum_{a=1}^3 |v_a| =: M_v$. For any $t \in (0, t_1 / 2)$, monotonicity of convex slopes gives $b_v(t)/t = (b_v(t) - b_v(0))/t \le b'_{v, -}(t) \le b'_{v, +}(t) \le (b_v(2t) - b_v(t))/t \le b_v(2t)/t$. Combining with $b_{K^*}(\delta u) \le b_v(u) \le b_{K^*}(\Delta u)$ (valid for $u \in (0, t_1)$, in particular $u = t$ and $u = 2t$) and the same slope bounds for $b_{K^*}$ yields
$$
\frac{\delta}{2} b'_{K^*, \pm}(\delta t / 2) \le \frac{b_{K^*}(\delta t)}{t} \le b'_{v, \pm}(t) \le \frac{b_{K^*}(2 \Delta t)}{t} \le 2 \Delta b'_{K^*, \pm}(2 \Delta t),
$$
with $b'_{v, \pm}(t) \in [c_0 \delta^2 t, M_v]$. Taking logarithms and dividing by $\log(1/t)$ (using $\log(a)/\log(1/t) \to 0$ and $\log(1/(a t))/\log(1/t) \to 1$ for fixed $a > 0$) equates the $\liminf$ and $\limsup$ of $\log b'_{v, \pm}(t) / \log(1/t)$ with those of $\log b'_{K^*, \pm}(t) / \log(1/t)$. Suppose further that $b_v$ is twice differentiable on $(0, t_2)$ ($t_2 \in (0, t_1/2)$) with $b_v''(t) > 0$ and $\lim_{t \downarrow 0} \log b_v''(t) / \log(1/t) = \alpha \in \mathbb{R}$. For any $\eta > 0$, choose $\tau_\eta \in (0, \min(t_2, 1))$ such that $s^{-\alpha + \eta} \le b_v''(s) \le s^{-\alpha - \eta}$ for all $s \in (0, \tau_\eta)$. For $t \in (0, \tau_\eta)$, the mean value theorem on $[t/2, t]$ gives $\xi \in (t/2, t)$ with $b_v'(t) \ge b_v'(t) - b_v'(t/2) = \frac{t}{2} b_v''(\xi) \ge \frac{1}{2} \min(1, 2^{\alpha - \eta}) t^{1 - \alpha + \eta}$, so $\liminf_{t \downarrow 0} \log b_v'(t) / \log(1/t) \ge \alpha - 1 - \eta$; letting $\eta \downarrow 0$ yields $\liminf \ge \alpha - 1$. Since $b_v'(t) \le M_v$ gives $\limsup \le 0$, this forces $\alpha \le 1$. If $\alpha = 1$, we immediately obtain $\lim_{t \downarrow 0} \log b_v'(t) / \log(1/t) = 0 = \alpha - 1$. If $\alpha < 1$, pick $\eta \in (0, 1 - \alpha)$; note $0 \le b_v'(s) \le b_v(2s)/s \to 2 b'_{v, +}(0) = 0$ as $s \downarrow 0$. Applying the mean value theorem on each dyadic interval $[2^{-m-1} t, 2^{-m} t]$ ($m \ge 0$) gives $\xi_m \in (2^{-m-1} t, 2^{-m} t)$ with $b_v'(2^{-m} t) - b_v'(2^{-m-1} t) = 2^{-m-1} t \, b_v''(\xi_m) \le \frac{1}{2} \max(1, 2^{\alpha + \eta}) 2^{-m(1 - \alpha - \eta)} t^{1 - \alpha - \eta}$. Summing the convergent geometric series over $m \ge 0$ yields $b_v'(t) \le C(\alpha, \eta) t^{1 - \alpha - \eta}$, hence $\limsup_{t \downarrow 0} \log b_v'(t) / \log(1/t) \le \alpha - 1 + \eta$; letting $\eta \downarrow 0$ gives $\lim_{t \downarrow 0} \log b_v'(t) / \log(1/t) = \alpha - 1$ (equivalently $\log b_v'(t) / \log t \to 1 - \alpha$). Since $b_v'(t) \ge c_0 \delta^2 t$ gives $\liminf_{t \downarrow 0} \log b_v'(t) / \log(1/t) \ge -1$, we also have $\alpha \ge 0$, so $\alpha \in [0, 1]$.

For the joint $(K, h)$ envelope, let $h_0 > 0$, $c_h = \underline{c}_{\mathrm{spin}}(Q; h_0)$, and choose $0 < \delta \le 1 \le \Delta$ with $\delta < \Delta$ and $t_1 \in (0, t_0)$ such that for all $t \in (0, t_1)$, $(1 \pm \Delta t) K^*, K^* \pm t v(t) \in Q$, $v(t) - \delta K^* \in \mathcal{C}_{c_h}$, and $\Delta K^* - v(t) \in (0, \infty)^3$. Then for $\varepsilon = +1$, $(1 + \delta t) K^* \preceq_{\mathcal{C}_{c_h}} K^* + t v(t) \preceq_{\mathcal{C}_{c_h}} (1 + \Delta t) K^*$, and for $\varepsilon = -1$, $(1 - \Delta t) K^* \preceq_{\mathcal{C}_{c_h}} K^* - t v(t) \preceq_{\mathcal{C}_{c_h}} (1 - \delta t) K^*$. Applying Theorem 3(1) at $h = h' = h(t) \in (0, h_0]$ yields the stated pointwise sandwich for both $m^+$ and $m^{\mathrm{free}}$ (which are strictly positive since $m^{\#}(K, h) \ge \tanh h > 0$ for $h > 0$ by Lemma 1). To compare logarithmic powers, write $(\kappa_-, \kappa_+) = (\delta, \Delta)$ when $\varepsilon = +1$ and $(\kappa_-, \kappa_+) = (\Delta, \delta)$ when $\varepsilon = -1$, so the sandwich reads $m^{\#}((1 + \varepsilon \kappa_- t) K^*, h(t)) \le m^{\#}(K^* + \varepsilon t v(t), h(t)) \le m^{\#}((1 + \varepsilon \kappa_+ t) K^*, h(t))$. For any $K \in (0, \infty)^3$, Lemma 1 implies $h \mapsto m^{\#}(K, h)$ is nondecreasing on $[0, \infty)$ with $m^{\#}(K, 0) \ge 0$, and Lemma 2 implies $\partial_h^2 \langle \sigma_0 \rangle_{\Lambda_N^{\#}, K, h} = \sum_{x, y \in \Lambda_N} \partial_{b_y} \operatorname{Cov}_{\Lambda_N^{\#}, K, h}(\sigma_0, \sigma_x) \le 0$ for every finite $N$; passing to the pointwise limit $N \to \infty$, $h \mapsto m^{\#}(K, h)$ is concave on $[0, \infty)$. Consequently, for every $h > 0$ and $\lambda \in (0, 1]$, $m^{\#}(K, \lambda h) \ge \lambda m^{\#}(K, h) + (1 - \lambda) m^{\#}(K, 0) \ge \lambda m^{\#}(K, h)$, and equivalently $m^{\#}(K, \mu h) \le \mu m^{\#}(K, h)$ for every $\mu \ge 1$. Hence for any $h_1, h_2 > 0$, $\bigl|\log m^{\#}(K, h_1) - \log m^{\#}(K, h_2)\bigr| \le \bigl|\log(h_1 / h_2)\bigr|$. For all $t \in (0, \min(t_1, t_0 / \Delta))$ (so $t \in (0, t_1)$ and $\kappa_\pm t \in (0, t_0)$), applying this inequality at $K_\pm = (1 + \varepsilon \kappa_\pm t) K^*$ with $(h_1, h_2) = (h(t), h(\kappa_\pm t))$ yields
$$
-\log m^{\#}((1 + \varepsilon \kappa_+ t) K^*, h(\kappa_+ t)) - \bigl|\log(h(t) / h(\kappa_+ t))\bigr|
\le -\log m^{\#}(K^* + \varepsilon t v(t), h(t))
\le -\log m^{\#}((1 + \varepsilon \kappa_- t) K^*, h(\kappa_- t)) + \bigl|\log(h(t) / h(\kappa_- t))\bigr|.
$$
(When $\varepsilon = +1$ and $h$ is nondecreasing on $(0, t_0)$, since $\delta \le 1 \le \Delta$ gives $h(\delta t) \le h(t) \le h(\Delta t)$, monotonicity alone yields the same inequality without the two $|\log(\cdots)|$ error terms.) If $\log(h(a t) / h(t)) = o(\log(1/t))$ for every fixed $a > 0$ (or $h$ is nondecreasing when $\varepsilon = +1$), dividing by $\log(1/t)$, writing $\log(1/t)^{-1} = \frac{\log(1/(a t))}{\log(1/t)} \log(1/(a t))^{-1}$ with $\frac{\log(1/(a t))}{\log(1/t)} \to 1$, and substituting $s = \kappa_\pm t \downarrow 0$ equates the $\liminf$ and $\limsup$ of $-\log m^{\#}(K^* + \varepsilon t v(t), h(t)) / \log(1/t)$ separately with those of $-\log m^{\#}((1 + \varepsilon s) K^*, h(s)) / \log(1/s)$ (in $[0, \infty]$). Likewise, if $h(t) \to 0$ as $t \downarrow 0$ and $\log(h(a t) / h(t)) = o(\log(1/h(t)))$ for every fixed $a > 0$, then for small $t$ we have $h(t), h(\kappa_\pm t) \in (0, 1)$, $\frac{\log(1/h(\kappa_\pm t))}{\log(1/h(t))} = 1 - \frac{\log(h(\kappa_\pm t)/h(t))}{\log(1/h(t))} \to 1$, and $\frac{|\log(h(t)/h(\kappa_\pm t))|}{\log(1/h(t))} \to 0$, so dividing the same inequality by $\log(1/h(t))$ equates the lower and upper logarithmic powers with respect to $\log(1/h(t))$. (For context, on the bounded field interval $h \in (0, h_0]$, $m^+(K^*, h) \ge m^{\mathrm{free}}(K^*, h) \ge c_1 h^{1/3}$ for some $c_1 = c_1(K^*, h_0) > 0$ by Duminil-Copin and Tassion 2016, Proposition 2.3 and §2.6, noting $m^+ \le 1$.)

### 5.4. High-temperature asymptotic sharpness (Theorem 3(4))

Fix distinct axes $i, j$ and let $K = (K_1, K_2, K_3) \in (0, \infty)^3$ with $\|K\|_\infty \to 0$, and $r_a = e^{2 K_a} = 1 + 2 K_a + O(K_a^2)$.

*Lower bounds.* In (3) at $r^{\mathrm{lo}} = r^{\mathrm{hi}} = r$ and $r_h = 1$: $t(r_a) = 2 K_a + O(K_a^3)$, $s(r_a) = 2 K_a + O(K_a^3)$, $c(r_a) = 1 + O(K_a^2)$, $c_A = (4 K_i K_j)^{-1}(1 + O(\|K\|_\infty^2))$, and $\mathrm{ch}(R_{\mathrm{full}}) / (s_i s_j) = (4 K_i K_j)^{-1}(1 + O(\|K\|_\infty^2))$. In (2) with $\gamma = 0$, $c_{00} = 1$, $c_{11} = t_j = O(K_j)$, $E(S) - 1 = O(\lVert K \rVert_\infty^2)$, and $O(S) = O(\lVert K \rVert_\infty)$, so $\mu_B = O(\lVert K \rVert_\infty^2)$ and $\mu_C = O(\lVert K \rVert_\infty^2)$ (each summand contains either $O(R_B) O(R_C \setminus \{r\})$ or $(E(R_B) - 1) E(R_C \setminus \{r\})$), giving $\alpha_1 = 2 + O(\lVert K \rVert_\infty^2)$ and $\alpha_2 = O(K_j + \lVert K \rVert_\infty^2)$. On side $(0, 0)$ with $y_b = 0$: for $x_a = 0$, $d_1 = (4 K_i K_j)^{-1}(1 + O(\lVert K \rVert_\infty^2))$ and $d_2 = O((K_j + \lVert K \rVert_\infty^2)/K_i) = o((K_i K_j)^{-1})$ (because $K_i K_j d_2 = O(K_j(K_j + \lVert K \rVert_\infty^2)) \to 0$ uniformly in coupling ratios); for $x_a = 1$, $d_1 = (4 K_i K_j)^{-1}(1 + O(\lVert K \rVert_\infty^2))$ and $d_2 = \mathrm{sh}(\{r_j\} \cup R_C) / (s_i C_C) = O(\lVert K \rVert_\infty / K_i)$, so $K_i K_j d_2 = O(K_j \lVert K \rVert_\infty) \to 0$ uniformly and again $d_2 = o((K_i K_j)^{-1})$. Thus for both $x_a \in \{0, 1\}$, $\Lambda_{(0, 0)} = (4 K_i K_j)^{-1}\bigl(1 + \frac{1}{2}(1 + 1)\bigr)(1 + o(1)) = (2 K_i K_j)^{-1}(1 + o(1))$ when $y_b = 0$, while $\Lambda_{(0, 0)} = c_A = (4 K_i K_j)^{-1}(1 + o(1))$ when $y_b = 1$. Symmetrically, for both $y_b \in \{0, 1\}$, $\Lambda_{(1, 1)} = (2 K_i K_j)^{-1}(1 + o(1))$ when $x_a = 0$, while $\Lambda_{(1, 1)} = (4 K_i K_j)^{-1}(1 + o(1))$ when $x_a = 1$. Meanwhile $\Lambda_{(0, 1)} = O(\lVert K \rVert_\infty)$ and $\Lambda_{(1, 0)} = 0$. Checking all four pairs $(x_a, y_b) \in \{(0, 0), (1, 0), (0, 1), (1, 1)\}$, the maximum of $\frac{1}{2}(\Lambda_{(p_+, q_+)} + \Lambda_{(p_-, q_-)})$ is $(2 K_i K_j)^{-1}(1 + o(1))$ for $(0, 0)$ (e.g., at $((0, 0), (0, 0))$), $(1, 0)$ (at $((0, 0), (0, 0))$), and $(0, 1)$ (at $((1, 1), (1, 1))$), and $(4 K_i K_j)^{-1}(1 + o(1))$ for $(1, 1)$. Hence $W_{\mathrm{spin}} = (2 K_i K_j)^{-1}(1 + o(1))$ and $c_{\mathrm{spin}} = (2 - o(1)) K_i K_j$ uniformly over all coupling ratios.

In (1) at $r^{\mathrm{lo}} = r^{\mathrm{hi}} = r$: $(r_a - 1)/(r_a + 1) = K_a + O(K_a^3)$, $\Pi_0 = 1 + O(\lVert K \rVert_\infty)$, $(\Pi_0 + 1)^2 / (4 \Pi_0) = 1 + O(\lVert K \rVert_\infty^2)$, $m_* = O(\|K\|_\infty)$, $K_d = K_i^{-1} + O(1)$, so $m_{\mathrm{eff}} = m_*$ for small $\|K\|_\infty$ and $(1 + m_{\mathrm{eff}})(K_d - m_{\mathrm{eff}}) = K_i^{-1}(1 + O(\|K\|_\infty))$. Hence $c_{\mathrm{FK}}^{\mathrm{glob}} = (2 K_i K_j / K_i^{-1})(1 + O(\|K\|_\infty)) = (2 - o(1)) K_i^2 K_j$.

*Upper bounds.* Take the fixed finite torus $\mathbb{T}_8^3$ (which has side $8 \ge 4$ and even side length), fix the single edge $e_0 = \{0, e_i\}$, and set $\tau_a = \tanh(K_a) = K_a + O(K_a^3)$. By the high-temperature expansion on $\mathbb{T}_8^3$,
$$
\langle \sigma_0 \sigma_{e_i} \rangle_{\mathbb{T}_8^3, K}
= \frac{N(\tau)}{D(\tau)}, \qquad
N(\tau) := \sum_{\substack{\Gamma \subseteq E(\mathbb{T}_8^3) \\ \partial \Gamma = \{0, e_i\}}} \tau_i^{|\Gamma_i|} \tau_j^{|\Gamma_j|} \tau_k^{|\Gamma_k|}, \qquad
D(\tau) := \sum_{\substack{\Gamma \subseteq E(\mathbb{T}_8^3) \\ \partial \Gamma = \emptyset}} \tau_i^{|\Gamma_i|} \tau_j^{|\Gamma_j|} \tau_k^{|\Gamma_k|},
$$
where $\Gamma_a$ is the subset of $a$-edges in $\Gamma$. Both $N$ and $D$ are finite polynomials in $(\tau_1, \tau_2, \tau_3)$. Since the torus side $8$ is even, summing $u_a + v_a \equiv \mathbf{1}_{\{u, v\} \parallel a} \pmod 2$ over all edges of any $\Gamma \subseteq E(\mathbb{T}_8^3)$ gives the parity identity $|\Gamma_a| \equiv \sum_{v \in \partial \Gamma} v_a \pmod 2$ for every $a \in \{1, 2, 3\}$. Thus for $\partial \Gamma = \{0, e_i\}$ (in $N$) we have $|\Gamma_i| \ge 1$ odd and $|\Gamma_j|$ even, while for $\partial \Gamma = \emptyset$ (in $D$) every $|\Gamma_a|$ is even and every nonempty $\Gamma$ is a union of cycles of length at least $4$, so $D(\tau) = 1 + O(\lVert \tau \rVert_\infty^4)$ and $\partial_{\tau_a} D(\tau) = O(\tau_a \lVert \tau \rVert_\infty^2)$. In $N$, the unique term with $|\Gamma_i| = 1, |\Gamma_j| = 0, |\Gamma_k| = 0$ is $\Gamma = \{e_0\}$ (giving $\tau_i$), and the unique terms with $|\Gamma_i| = 1, |\Gamma_j| = 2, |\Gamma_k| = 0$ are the two three-edge paths traversing the two $(i, j)$-plaquettes sharing $e_0$ (giving $2 \tau_i \tau_j^2$). Every other term in $N$ with $|\Gamma_j| \ge 2$ satisfies $|\Gamma_i| \ge 1$, $|\Gamma_j| \ge 2$, and $|\Gamma_i| + |\Gamma_j| + |\Gamma_k| \ge 5$, so its $\tau_j$-derivative is $O(\tau_i \tau_j \|\tau\|_\infty^2)$ (uniformly over all ratios of $\tau_1, \tau_2, \tau_3$). Likewise $\partial_{\tau_i} N(\tau) = 1 + O(\|\tau\|_\infty^2)$, and in the quotient rule the subtracted term $N \partial_{\tau_j} D$ is $O(\tau_i) \cdot O(\tau_j \|\tau\|_\infty^2) = O(\tau_i \tau_j \|\tau\|_\infty^2)$. Using $\frac{d \tau_a}{d K_a} = 1 - \tau_a^2 = 1 + O(K_a^2)$ gives
$$
\partial_{K_j} \langle \sigma_0 \sigma_{e_i} \rangle_{\mathbb{T}_8^3, K} = 4 K_i K_j \bigl(1 + O(\|K\|_\infty^2)\bigr), \qquad
\partial_{K_i} \langle \sigma_0 \sigma_{e_i} \rangle_{\mathbb{T}_8^3, K} = 1 + O(\|K\|_\infty^2),
$$
proving $c_{\mathrm{spin}}^*(K) \le (4 + o(1)) K_i K_j$ and hence (12).

Finally, for $c_{\mathrm{FK}}^*(K)$, test the increasing bond indicator $F = I_{e_0}$ on $\mathbb{T}_8^3$. By Edwards--Sokal, $\phi(I_{e_0}) = \frac{1 - e^{-2 K_i}}{2} \bigl(1 + \langle \sigma_0 \sigma_{e_i} \rangle_{\mathbb{T}_8^3, K}\bigr)$. Differentiating yields
$$
\partial_{K_j} \phi(I_{e_0}) = \frac{1 - e^{-2 K_i}}{2} \, \partial_{K_j} \langle \sigma_0 \sigma_{e_i} \rangle_{\mathbb{T}_8^3, K} = 4 K_i^2 K_j \bigl(1 + O(\|K\|_\infty)\bigr),
$$
$$
\partial_{K_i} \phi(I_{e_0}) = e^{-2 K_i} \bigl(1 + \langle \sigma_0 \sigma_{e_i} \rangle_{\mathbb{T}_8^3, K}\bigr) + \frac{1 - e^{-2 K_i}}{2} \, \partial_{K_i} \langle \sigma_0 \sigma_{e_i} \rangle_{\mathbb{T}_8^3, K} = 1 + O(\|K\|_\infty),
$$
proving $c_{\mathrm{FK}}^*(K) \le (4 + o(1)) K_i^2 K_j$ and hence (13). Moreover, for the parenthetical single-edge remark in Theorem 3(4), on $\mathbb{T}_8^3$ with $F = I_{e_0}$ and homogeneous $K$, every $j$-edge satisfies $D_f \phi(I_{e_0}) \ge 0$, and the four $j$-edges adjacent to $e_0$ have identical $D_f \phi(I_{e_0})$ by reflections fixing $e_0$ (across the $(i, k)$-plane containing $e_0$ and the hyperplane bisecting $e_0$), so each satisfies $D_f \phi(I_{e_0}) \le \frac{1}{4} \partial_{K_j} \phi(I_{e_0}) = (1 + O(\lVert K \rVert_\infty)) K_i^2 K_j$, while differentiating in the single bond coupling $K_{e_0}$ gives $D_{e_0} \phi(I_{e_0}) = 1 + O(\lVert K \rVert_\infty)$; hence $R_{e_0 f} \le (1 + o(1)) K_i^2 K_j$. $\square$

---

## 6. Verification Summary

The standalone pure-Python script `verify.py` (standard library only: `fractions`, `itertools`, `operator`; zero floating-point or complex literals, zero `float()` calls, zero `assert` statements; compatible with Python 3.10+) checks every finite-graph identity (5--8 vertices), $\mathbb{T}_4^3$ routing-map injectivity and literal forward-routed weights across all 8,192 $(D_t, g_D, x_a, y_b)$ configurations (plus 2,048 boundary placements) at an anisotropic inhomogeneous point with $r_h > 1$, two anisotropic regression points (`(10, 10, 101/100)` and `(4, 6, 1001/1000)`), a 7-vertex exact-spin-sum Case $\mathrm{D}_2/\mathrm{D}_2'$ weight check, the quadratic denominator envelope identity symbolically over $\mathbb{Q}[K_d, m_0]$, the $z = 0$-separator $B_3$ kernel at $r = 1$ ($Z = 2^{62}$, $\langle s_O s_W \rangle = 0$) and against two 9-digit reference values from #5389, `propagate_z_rot` against a non-rotated reference sweep (`n_bits = 8`), a contracted $2 \times 2 \times 3$ box against $2^{11}$ brute-force spin summation, `in_layer_4x4` on 7 masks, the 23-tile $c_{\mathrm{spin}}$ partition and all 8 corners of $[3/2, 8/5]^3$, the 22-tile $c_{\mathrm{FK}}$ partition, all stated-rational and raw-floor ratios, and eight explicit failing negative controls (D1--D8, including fixed inflated targets in D2--D4 and an equal-volume overlapping pair in D7). Run it offline via `python3 -I -B -OO verify.py`; its exact captured output is recorded in `check_output.txt`.

---

## 7. References

1. M. Aizenman, "Geometric analysis of $\varphi^4$ fields and Ising models. Parts I and II," *Communications in Mathematical Physics* **86**, No. 1 (1982), 1--48. DOI: `10.1007/BF01205659`. (Classic reference for the random-current switching lemma; metadata verified via Crossref, PDF not opened directly, re-proved in Lemma 3.)
2. M. Aizenman, H. Duminil-Copin, and V. Sidoravicius, "Random Currents and Continuity of Ising Model's Spontaneous Magnetization," *Communications in Mathematical Physics* **334**, No. 2 (2015), 719--742. DOI: `10.1007/s00220-014-2093-y`. Author PDF (opened): `https://www.ihes.fr/~duminil/publi/Ising3d.pdf`. (Used: p. 4, (1.2)--(1.3), Proposition 1.3, Corollary 1.4, (1.16)--(1.19), and §3.3, (3.13)--(3.19).)
3. M. Aizenman and G. Grimmett, "Strict Monotonicity for Critical Points in Percolation and Ferromagnetic Models," *Journal of Statistical Physics* **63**, Nos. 5/6 (1991), 817--835. DOI: `10.1007/BF01029985`. Author PDF (opened): `https://www.statslab.cam.ac.uk/~grg1000/papers/jsp63-817.pdf`. (Cited for prior qualitative comparison: Theorem 2, (1.5)--(1.8), (4.6)--(4.8).)
4. C. E. Bezuidenhout, G. R. Grimmett, and H. Kesten, "Strict Inequality for Critical Values of Potts Models and Random-Cluster Processes," *Communications in Mathematical Physics* **158**, No. 1 (1993), 1--16. DOI: `10.1007/BF02097229`. Author PDF (opened): `https://www.statslab.cam.ac.uk/~grg/papers/potts.pdf`. (Cited for prior qualitative comparison: Theorems 1--3, (2.6)--(2.7), Proposition 5, (3.16)--(3.17), (4.1)--(4.8).)
5. H. Duminil-Copin and V. Tassion, "A New Proof of the Sharpness of the Phase Transition for Bernoulli Percolation and the Ising Model," *arXiv:1502.03050v3* (submitted 2018-01-21; revision comment: "25 pages, 1 figure, correction in Lemma 2.6"), PDF (opened): `https://arxiv.org/pdf/1502.03050v3`. Journal metadata (verified via Crossref; publisher PDFs not opened directly): *Communications in Mathematical Physics* **343**, No. 2 (2016; online 2015), 725--745, DOI `10.1007/s00220-015-2480-z`; Correction, *Communications in Mathematical Physics* **359**, No. 2 (2018), 821--822, DOI `10.1007/s00220-018-3118-8`. (Used: p. 9, Theorem 2.1, Proposition 2.3 and §2.6, Lemma 2.5.)
6. G. Grimmett, "Potts Models and Random-Cluster Processes with Many-Body Interactions," *Journal of Statistical Physics* **75**, Nos. 1/2 (1994), 67--121. DOI: `10.1007/BF02186281`. Author PDF (opened): `https://www.statslab.cam.ac.uk/~grg1000/papers/USpotts2.pdf`. (Cited: §1, (1.1), (1.3)--(1.4).)
7. C. M. Newman, "Gaussian correlation inequalities for ferromagnets," *Zeitschrift für Wahrscheinlichkeitstheorie und Verwandte Gebiete* **33**, No. 2 (1975), 75--93. DOI: `10.1007/BF00538350`. (Classic reference for Gaussian correlation inequalities; metadata verified via Crossref, PDF not opened directly, re-proved in Lemma 3(2).)
8. H.-M. Yu, Physics Commons accepted submission #4685 (PC-627, Grade B, 2026-12-22), pinned commit `https://github.com/hmyuuu/OP/tree/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-627`.
9. F.-Y. Kuang, Physics Commons accepted submission #5389 (PC-627, Grade B, 2026-12-23), pinned commit `https://github.com/fykuang02/PC-627/tree/465a412d89dd289be4a3969f1df768d729098a6f`.
