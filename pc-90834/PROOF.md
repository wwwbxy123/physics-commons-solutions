# Rigorous Ergodicity, Disorder Regimes, and Monotone-Comparison Obstructions for the Quenched Nonreciprocal Ising Ferromagnet

**Problem:** PC-90834 (2D/3D Ising ferromagnet with quenched one-way bonds under continuous-time heat-bath Glauber dynamics).

**Scope of this submission:** **Substantial partial result.** We prove five rigorous results that substantially extend the previously known rigorous regime (the high-temperature Dobrushin uniqueness threshold $2\tanh(2/T) < 1$, i.e., $T > 4/\ln 3 \approx 3.640957$ in $d = 2$ and $T > 4/\ln 2 \approx 5.770780$ in $d = 3$):

1. **Theorem 1 (Weighted Bakry--Émery exponential ergodicity at $p = 1$ strictly below $T_c$, and mixed-$J$ inhomogeneous Grönwall bound):** Completely self-contained proof that for every pure one-way bond realization ($p = 1$), the dynamics is exponentially ergodic in total variation on every finite box, admits a unique stationary law $\mu_J^*$, exhibits exponential decay of spin-spin correlations, and satisfies $\bar m = 0$ $\mu_J^*$-a.s. for all $T \ge 1000/513 \approx 1.949318 < 1.95 < T_c(\mathbb{Z}^2) = 2/\ln(1+\sqrt{2}) \approx 2.269185$ in $d = 2$ and all $T \ge 67/20 = 3.35$ in $d = 3$ (below $T_c(\mathbb{Z}^3) \approx 4.5115$ and well below $T_{\mathrm{Dob}}^{(3)} \approx 5.770780$). For arbitrary mixed $J$ ($0 \le p \le 1$) in $d = 2$ at all $T \ge 1000/513$, we obtain an explicit inhomogeneous Grönwall bound isolating the defect set of two-way bond endpoints.
2. **Theorem 2 (Self-contained multiscale quenched space-time oriented percolation extinction lemma):** Completely self-contained proof in dimensions $d \in \{1, 2, 3\}$ that a coarse-grained space-time infection process with sparse quenched bad regions, exponential-moment white-block damping, and microscopic finite-speed-of-propagation light-rays undergoes almost-sure extinction uniformly over admissible processes.
3. **Theorem 2A (Quenched disorder and uniqueness near $p = 1$ below $T_{\mathrm{Dob}}^{(2)}$):** Completely self-contained proof in $d = 2$ that for every $T \ge 59/20 = 2.95 < T_{\mathrm{Dob}}^{(2)} \approx 3.640957$, there exists $p_*(T) < 1$ such that for all $p \in (p_*(T), 1]$, $\mathbb{P}_p$-almost every $J$ admits a unique stationary measure $\mu_J^*$, disorder-averaged spin correlations vanish at infinity, and order fails ($\bar m = 0$ $\nu$-a.s. for every $\nu \in \mathcal{S}_2(p, T)$).
4. **Theorem 2B (Quenched disorder and uniqueness for small $p > 0$ throughout $T > T_c(\mathbb{Z}^d)$):** Combining Theorem 2 with Lemma 2.1 of Lubetzky and Sly (2016) [LS16], for every dimension $d \in \{1, 2, 3\}$ and every temperature $T > T_c(\mathbb{Z}^d)$ (in $d = 2$, all $T > 2/\ln(1+\sqrt{2}) \approx 2.269185$), there exists $p_1(d, T) > 0$ such that for every $p \in (0, p_1(d, T))$, $\mathbb{P}_p$-almost every $J$ admits a unique stationary measure $\mu_J^*$, disorder-averaged correlations vanish at infinity, and order fails ($\bar m = 0$ $\nu$-a.s. for every $\nu \in \mathcal{S}_d(p, T)$).
5. **Theorem 3 (Pointwise-monotone and reversible RFIM lower-bound obstruction):** Completely self-contained proof in all $d \ge 1$, all $p \in (0, 1)$, and all $T > 0$ that the unique sharpest monotone effective field dominating the dynamics from below has strictly negative mean quenched external field $-d p < 0$, and that every translation-covariant reversible ferromagnetic Ising lower bound with bounded symmetric couplings has non-positive local magnetization everywhere and strictly negative disorder-averaged magnetization under its maximal (plus-boundary) Gibbs state, ruling out all pointwise-monotone reversible comparison strategies for establishing ferromagnetic order in $d \ge 1$.

**Open questions:** Neither the Full Task (existence or non-existence of order in $d = 2$ for small $p > 0$ at some $T < T_c(\mathbb{Z}^2)$) nor the Milestone (existence of order in $d = 3$ for small $p > 0$ at some $T > 0$) is resolved here. Both remain open.

---

## 1. Model, Notation, and Main Theorems

### 1.1. Model definition

Let $d \ge 1$, $p \in [0, 1]$, and $T > 0$, with inverse temperature $\beta := 1/T > 0$. Let $\Omega := \{-1, +1\}^{\mathbb{Z}^d}$ be the spin configuration space equipped with the product topology and Borel $\sigma$-algebra. Write $i \sim j$ when $\|i - j\|_1 = 1$, and denote the neighborhood of $i \in \mathbb{Z}^d$ by $N(i) := \{j \in \mathbb{Z}^d : j \sim i\}$.

Each undirected nearest-neighbor bond $e = \{i, j\} \in E(\mathbb{Z}^d)$ carries an ordered pair of quenched couplings $(J_{ij}, J_{ji}) \in \{-1, +1\}^2$, independent across distinct bonds, with law $\mathbb{P}_p$:
$$
(J_{ij}, J_{ji}) = \begin{cases}
(+1, +1) & \text{with probability } 1 - p, \\
(+1, -1) & \text{with probability } p/2, \\
(-1, +1) & \text{with probability } p/2.
\end{cases}
$$
We refer to bonds with $(J_{ij}, J_{ji}) = (+1, +1)$ as **two-way** bonds and bonds with $J_{ij} = -J_{ji} \in \{-1, +1\}$ as **one-way** bonds. Note that $p = 1$ corresponds to pure one-way disorder, where every bond satisfies $J_{ij} + J_{ji} = 0$.

Given a quenched bond realization $J$, the local field at site $i \in \mathbb{Z}^d$ in configuration $\sigma \in \Omega$ is
$$
h_i(\sigma) := \sum_{j \sim i} J_{ij} \sigma_j \in \{-2d, -2d + 2, \dots, 2d\}.
$$
Under continuous-time heat-bath (Glauber) dynamics, each site $i \in \mathbb{Z}^d$ carries an independent rate-$1$ Poisson clock; when the clock at $i$ rings, $\sigma_i$ is replaced by $+1$ with probability
$$
p_i^+(\sigma) := \frac{1}{1 + e^{-2\beta h_i(\sigma)}} = \frac{1 + \tanh(\beta h_i(\sigma))}{2},
$$
and by $-1$ with probability $1 - p_i^+(\sigma)$. Equivalently, the flip rate at site $i$ is
$$
c_i(\sigma) := \frac{1}{1 + e^{2\beta \sigma_i h_i(\sigma)}} = \frac{1 - \sigma_i \tanh(\beta h_i(\sigma))}{2} \in (0, 1).
$$
For $\sigma \in \Omega$ and $x \in \mathbb{Z}^d$, let $\sigma^x$ denote $\sigma$ with coordinate $x$ negated, and let $\sigma^{x, +}$ (respectively $\sigma^{x, -}$) denote $\sigma$ with coordinate $x$ set to $+1$ (respectively $-1$). On local (cylinder) functions $f : \Omega \to \mathbb{R}$, the formal Markov generator is
$$
(L f)(\sigma) := \sum_{i \in \mathbb{Z}^d} c_i(\sigma)\bigl(f(\sigma^i) - f(\sigma)\bigr).
$$
Because the rates are bounded by $1$ and nearest-neighbor (range $1$), the standard Harris graphical construction uniquely defines the infinite-volume Feller Markov semigroup $(P_t)_{t \ge 0}$ on $C(\Omega)$ for every fixed realization $J$.

For a finite box $\Lambda_N \subset \mathbb{Z}^d$ and a fixed exterior boundary configuration $\zeta \in \Omega$, the finite-volume generator $L^{\Lambda_N, \zeta}$ updates only sites $i \in \Lambda_N$ (keeping $\sigma_j = \zeta_j$ frozen for all $j \notin \Lambda_N$), generating a finite-state Markov semigroup $(P_t^{\Lambda_N, \zeta})_{t \ge 0}$.

Let $\mathcal{S}_d(p, T)$ denote the set of probability measures $\nu$ on $(J, \sigma)$ such that (i) the $J$-marginal of $\nu$ is $\mathbb{P}_p$, (ii) $\nu$ is stationary for the joint Markov process in which $J$ is static and $\sigma$ evolves by $(P_t)_{t \ge 0}$, and (iii) $\nu$ is invariant under $\mathbb{Z}^d$-translations. For every $\nu \in \mathcal{S}_d(p, T)$, Birkhoff's ergodic theorem guarantees that the spatial mean magnetization
$$
\bar m := \lim_{n \to \infty} \frac{1}{(2n+1)^d} \sum_{i \in [-n, n]^d} \sigma_i
$$
exists $\nu$-almost surely. **Order holds** at $(p, T)$ if there exists $\nu \in \mathcal{S}_d(p, T)$ with $\nu(\bar m \neq 0) > 0$; **order fails** if $\bar m = 0$ $\nu$-a.s. for every $\nu \in \mathcal{S}_d(p, T)$.

For reference, the pure ferromagnetic ($p = 0$) critical temperature in $d = 2$ is $T_c(\mathbb{Z}^2) = 2/\ln(1 + \sqrt{2}) \in (2.269185, 2.269186)$, and the standard Dobrushin uniqueness condition $\sum_{j \sim i} \sup_{\sigma} |p_i^+(\sigma^{j, +}) - p_i^+(\sigma^{j, -})| < 1$ reduces to $2\tanh(2/T) < 1$ in $d = 2$ ($T > 4/\ln 3 \in (3.640956, 3.640957)$) and $3\tanh(2/T) < 1$ in $d = 3$ ($T > 4/\ln 2 \in (5.770780, 5.770781)$); these enclosures are certified in `verify.py` (Check 1).

### 1.2. Statement of main theorems

**Theorem 1 (Weighted Bakry--Émery exponential ergodicity at $p = 1$ below $T_c$, and mixed-$J$ Grönwall inequality).**

*(a) Two dimensions ($d = 2$, pure one-way bonds $p = 1$).* Let $T \ge 1000/513 \approx 1.949318$ (so $\beta \in (0, 513/1000]$; note $1000/513 < 1.95 < T_c(\mathbb{Z}^2)$). Set $\varepsilon := 1/50$, $\gamma_\varepsilon := 3/100$, and define the local spin weight $\psi_x(\sigma) := \psi(\sigma_x h_x(\sigma))$ with $\psi \equiv 1$ for $\beta \in (0, 9/25]$ and
$$
\bigl(\psi(-4),\, \psi(-2),\, \psi(0),\, \psi(2),\, \psi(4)\bigr) := \left(1,\, \frac{11}{10},\, 1,\, \frac{9}{10},\, \frac{4}{5}\right)
$$
for $\beta \in (9/25, 513/1000]$, so $\psi_{\min} = 4/5$ and $\psi_{\max} = 11/10$. Then for **every** pure one-way realization $J$ ($J_{ij} + J_{ji} = 0$ on all edges of $\mathbb{Z}^2$), every $\tau \ge 0$, every $x_0 \in \mathbb{Z}^2$, every finite set $\Lambda \subset \mathbb{Z}^2$, and all $\sigma, \eta \in \Omega$:
1. *(Infinite-volume single-flip total-variation contraction)*
   $$
   \bigl\|P_\tau(\sigma, \cdot) - P_\tau(\sigma^{x_0}, \cdot)\bigr\|_{\mathrm{TV}(\mathbb{Z}^2)} \le \sqrt{\frac{\psi_{\max}}{\psi_{\min}}}\, \coth(\varepsilon)\, e^{-\gamma_\varepsilon \tau}.
   $$
2. *(Uniform exponential mixing on finite boxes)*
   $$
   \bigl\|P_\tau(\sigma, \cdot)\big|_\Lambda - P_\tau(\eta, \cdot)\big|_\Lambda\bigr\|_{\mathrm{TV}} \le \sqrt{\frac{\psi_{\max}}{\psi_{\min}}}\, \coth(\varepsilon/2)^2\, \lvert \Lambda \rvert\, e^{-\gamma_\varepsilon \tau}.
   $$
3. *(Unique stationary law, exponential decay of correlations, and disorder)* The dynamics has a unique stationary probability measure $\mu_J^*$, its gradient energy decays exponentially ($\sum_{x \in \mathbb{Z}^2} \mu_J^*[\psi_x (D_x P_\tau f)^2] \le e^{-2\gamma_\varepsilon \tau} \sum_{x \in \mathbb{Z}^2} \mu_J^*[\psi_x (D_x f)^2]$ for all local $f$), its spatial correlations satisfy
   $$
   \bigl|\mu_J^*(\sigma_x \sigma_y)\bigr| \le C_1 e^{-c_1 \|x - y\|_1} \qquad \text{for all } x, y \in \mathbb{Z}^2
   $$
   with explicit constants $C_1, c_1 > 0$ independent of $J$, and $\bar m = 0$ $\mu_J^*$-almost surely.

*(b) Three dimensions ($d = 3$, pure one-way bonds $p = 1$).* Let $T \ge 67/20 = 3.35$ (so $\beta \in (0, 20/67]$). With unweighted $\psi \equiv 1$, $\varepsilon := 1/100$, and $\gamma_\varepsilon := 1/100$, the exact analogues of (1)--(3) hold for **every** pure one-way realization $J$ on $\mathbb{Z}^3$:
$$
\bigl\|P_\tau(\sigma, \cdot) - P_\tau(\sigma^{x_0}, \cdot)\bigr\|_{\mathrm{TV}(\mathbb{Z}^3)} \le \coth(\varepsilon)^{3/2}\, e^{-\gamma_\varepsilon \tau}, \qquad \bigl\|P_\tau(\sigma, \cdot)\big|_\Lambda - P_\tau(\eta, \cdot)\big|_\Lambda\bigr\|_{\mathrm{TV}} \le \coth(\varepsilon/2)^3\, \lvert \Lambda \rvert\, e^{-\gamma_\varepsilon \tau},
$$
yielding a unique stationary probability measure $\mu_J^*$, exponential decay of correlations, and $\bar m = 0$ $\mu_J^*$-a.s.

*(c) Inhomogeneous mixed-$J$ Bakry--Émery Grönwall inequality ($d = 2$, arbitrary $J$).* Let $d = 2$, $T \ge 1000/513$, and let $J$ be any (mixed one-way and two-way) bond realization on $\mathbb{Z}^2$. Let $k_2(x) \in \{0, 1, 2, 3, 4\}$ be the number of two-way bonds incident to $x$, and let $K_0(J) := \{x \in \mathbb{Z}^2 : k_2(x) \ge 1\}$. With the weights $\psi$ and parameters $\varepsilon = 1/50$, $\gamma_\varepsilon = 3/100$ of part (a) and $M_2 := 4/5$, for any finite box $\Lambda_N \subset \mathbb{Z}^2$, any frozen exterior boundary $\zeta$, any positive spatial weights $(a_x)_{x \in \Lambda_N}$ satisfying $a_x / a_i \in \{e^{-2\varepsilon}, 1, e^{2\varepsilon}\}$ on nearest neighbors $x \sim i$, any function $f$ on $\{-1, +1\}^{\Lambda_N}$, and all $\tau \ge 0$, $\sigma \in \{-1, +1\}^{\Lambda_N}$:
$$
\sum_{x \in \Lambda_N} a_x \psi_x(\sigma) \bigl(D_x P_\tau^{\Lambda_N, \zeta} f(\sigma)\bigr)^2 \le e^{-2\gamma_\varepsilon \tau} \sum_{x \in \Lambda_N} a_x P_\tau^{\Lambda_N, \zeta}\bigl[\psi_x (D_x f)^2\bigr](\sigma) + 2 \int_0^\tau e^{-2\gamma_\varepsilon (\tau - s)} \sum_{x \in \Lambda_N \cap K_0(J)} \bigl(\gamma_\varepsilon + k_2(x) M_2\bigr)\, a_x P_{\tau - s}^{\Lambda_N, \zeta}\bigl[\psi_x (D_x P_s^{\Lambda_N, \zeta} f)^2\bigr](\sigma)\, ds.
$$

---

**Theorem 2 (Self-contained multiscale quenched space-time oriented percolation extinction lemma).** Let $d \in \{1, 2, 3\}$. Let $J$ be a random quenched bond environment on $E(\mathbb{Z}^d)$ equipped with a designated subset of defective bonds whose defect indicators are independent across $E(\mathbb{Z}^d)$, each defective with probability $q \in [0, 1]$ (other attributes of $J$, such as bond orientations, may be arbitrary). Fix a coarse time step $L \ge 1$, microscopic site clock rate $\Lambda_{\mathrm{clk}} \ge 1$, blind-refresh parameter $p_{\mathrm{indep}} \in (0, 1]$, damping parameter $\delta_0 \in (0, (8 \cdot 3^d e^2)^{-1}]$, and spatial block size $M \in \mathbb{Z}$ satisfying $M \ge \max(20 d,\, \lceil 50 d \Lambda_{\mathrm{clk}} L \rceil + 2)$. Partition $\mathbb{Z}^d$ into coarse blocks $B_k := k M + [0, M)^d$ with extended blocks $\widetilde{B}_k := k M + [-M, 2M)^d$ and interiors $\widetilde{B}_k^\circ := k M + [-M + 1, 2M - 1)^d$, and let $B(J) \subset \mathbb{Z}^d$ be the set of coarse blocks $k$ such that at least one bond touching $\widetilde{B}_k$ is defective.

Given $J$, consider a microscopic Harris graphical construction on $\mathbb{Z}^d \times [0, \infty)$ driven by independent site Poisson clocks of total rate $\Lambda_{\mathrm{clk}}$ with nearest-neighbor interactions, and let $(\mathcal{F}_t)_{t \ge 0}$ be its natural time filtration. Call a family of coarse-block subsets $(A_l)_{l \ge 0}$ ($A_l \subset \mathbb{Z}^d$) **admissible** for $J$ (with parameters $\delta_0, p_{\mathrm{indep}}$) if $(A_l)_{l \ge 0}$ is adapted to $(\mathcal{F}_{l L})_{l \ge 0}$ and satisfies:
1. *(Oriented domination)* For every $l \ge 0$ and every $v \in A_{l+1}$, there exists $u \in A_l$ such that either (i) $\|v - u\|_\infty \ge 2$ and a microscopic causal chain of clock rings connects $B_u$ to $B_v$ during $I_l := (lL, (l+1)L]$, or (ii) $\|v - u\|_\infty \le 1$ and either $v \in B(J)$ or a local white-block failure event $\mathcal{E}_{v, l}^{\mathrm{fail}} \in \mathcal{F}_{(l+1)L}$ occurs.
2. *(Uniform white-block damping)* For every $v \notin B(J)$ and every $l \ge 0$, $\mathbb{P}(\mathcal{E}_{v, l}^{\mathrm{fail}} \mid \mathcal{F}_{lL}, J) \le \delta_0$ almost surely.
3. *(One-step blind-refresh wipe)* For every finite set $U \subset \mathbb{Z}^d$ and every $l \ge 0$, there is an event $\mathcal{W}_{U, l} \in \mathcal{F}_{(l+1)L}$ independent of $\mathcal{F}_{lL}$ (depending only on clocks in $(\bigcup_{u \in U} B_u) \times I_l$), of probability at least $\exp(-C_{\mathrm{wipe}} \lvert U \rvert)$ with $C_{\mathrm{wipe}} := M^d (\Lambda_{\mathrm{clk}} L + \ln \frac{1}{1 - e^{-p_{\mathrm{indep}}}})$, on which $A_{l+1} \cap U = \emptyset$ regardless of the state at time $lL$ and clocks outside $\bigcup_{u \in U} B_u$.

Then there exists $q_0 = q_0(d, L, M, \Lambda_{\mathrm{clk}}, p_{\mathrm{indep}}) > 0$ such that for all $q \in [0, q_0]$, there is a quenched event $\Omega_{\mathrm{good}}$ determined solely by the defect-bond locations (via $B(J)$) with $\mathbb{P}(\Omega_{\mathrm{good}}) = 1$ such that for every $J \in \Omega_{\mathrm{good}}$ and every $k \in \mathbb{Z}^d$,
$$
\lim_{t \to \infty} \sup_{(A_l) \text{ admissible}} \mathbb{P}\bigl(k \in A_t \;\big|\; J\bigr) = 0,
$$
where the supremum runs over all admissible families $(A_l)_{l \ge 0}$ for $J$.

---

**Theorem 2A (Self-contained quenched ergodicity and disorder near $p = 1$ in $d = 2$ below $T_{\mathrm{Dob}}^{(2)}$).** Let $d = 2$ and $T \ge 59/20 = 2.95$ (so $\beta \in (0, 20/59]$; note $2.95 < T_{\mathrm{Dob}}^{(2)} \approx 3.640957$). There exists $p_*(T) \in (0, 1)$ such that for every $p \in (p_*(T), 1]$:
1. For $\mathbb{P}_p$-almost every $J$, $\sup_{\sigma, \eta \in \Omega} \|P_t(\sigma, \cdot)|_\Lambda - P_t(\eta, \cdot)|_\Lambda\|_{\mathrm{TV}} \to 0$ as $t \to \infty$ for every finite $\Lambda \subset \mathbb{Z}^2$, so the fixed-$J$ dynamics has a unique stationary probability measure $\mu_J^*$.
2. For every $\nu \in \mathcal{S}_2(p, T)$, $\nu(dJ, d\sigma) = \mathbb{P}_p(dJ)\,\mu_J^*(d\sigma)$, the disorder-averaged correlations vanish at infinity ($\lim_{\|x - y\|_1 \to \infty} \mathbb{E}_\nu[\sigma_x \sigma_y] = 0$), and order fails at $(p, T)$: $\bar m = 0$ $\nu$-almost surely.

---

**Theorem 2B (Quenched ergodicity and disorder for small $p > 0$ throughout $T > T_c(\mathbb{Z}^d)$).** Let $d \in \{1, 2, 3\}$ and let $T > T_c(\mathbb{Z}^d)$ (in $d = 1$, any $T > 0$; in $d = 2$, any $T > 2/\ln(1 + \sqrt{2}) \approx 2.269185$; in $d = 3$, any $T > T_c(\mathbb{Z}^3)$). Then there exists $p_1(d, T) > 0$ such that for every $p \in (0, p_1(d, T))$:
1. For $\mathbb{P}_p$-almost every $J$, $\sup_{\sigma, \eta \in \Omega} \|P_t(\sigma, \cdot)|_\Lambda - P_t(\eta, \cdot)|_\Lambda\|_{\mathrm{TV}} \to 0$ as $t \to \infty$ for every finite $\Lambda \subset \mathbb{Z}^d$, so the fixed-$J$ dynamics has a unique stationary probability measure $\mu_J^*$.
2. For every $\nu \in \mathcal{S}_d(p, T)$, $\nu(dJ, d\sigma) = \mathbb{P}_p(dJ)\,\mu_J^*(d\sigma)$, $\lim_{\|x - y\|_1 \to \infty} \mathbb{E}_\nu[\sigma_x \sigma_y] = 0$, and order fails at $(p, T)$: $\bar m = 0$ $\nu$-almost surely.

---

**Theorem 3 (Pointwise-monotone and reversible ferromagnetic lower-bound obstruction).** Let $d \ge 1$, $p \in (0, 1)$, and $T > 0$.

*(a) Sharpest monotone lower envelope.* Suppose that for a fixed realization $J$, a single-site continuous-time heat-bath process $(\tilde{\sigma}_t)_{t \ge 0}$ with effective fields $\tilde{h}_i : \Omega \to \mathbb{R}$ (independent of coordinate $i$) is monotone ($\eta \le \eta' \implies \tilde{h}_i(\eta) \le \tilde{h}_i(\eta')$) and stochastically dominated by the true dynamics via the pointwise coupling condition $\tilde{h}_i(\eta) \le h_i(\sigma)$ for all $\eta \le \sigma$. Then for every $i \in \mathbb{Z}^d$ and $\eta \in \Omega$,
$$
\tilde{h}_i(\eta) \le h_i^*(\eta) := \inf_{\sigma \ge \eta} h_i(\sigma) = \sum_{j \sim i:\, J_{ij} = +1} \eta_j - b_i^-(J),
$$
where $b_i^-(J) := \lvert \{j \sim i : J_{ij} = -1\} \rvert$ is non-negative and satisfies $\mathbb{E}_p[-b_i^-(J)] = -d p < 0$. Moreover, $h_i^*$ itself is monotone and satisfies $h_i^*(\eta) \le h_i(\sigma)$ for all $\eta \le \sigma$.

*(b) Reversible ferromagnetic lower-bound obstruction.* Suppose in addition that $(\tilde{\sigma}_t)$ is reversible with respect to a ferromagnetic Ising Hamiltonian whose symmetric couplings $\tilde{J}_{ij} = \tilde{J}_{ji} \in [0, J_{\max}]$ and external fields $\tilde{h}_i^{\mathrm{ext}}$ are Borel-measurable, $\mathbb{Z}^d$-translation-covariant functions of $J$ (so $\tilde{h}_i(\eta) = \sum_{j \sim i} \tilde{J}_{ij} \eta_j + \tilde{h}_i^{\mathrm{ext}}$ with $\mathbb{E}_p[\lvert \tilde{h}_0^{\mathrm{ext}} \rvert] < \infty$). Then:
1. At every site $i \in \mathbb{Z}^d$,
   $$
   \tilde{h}_i^{\mathrm{ext}} \le -b_i^-(J) - \sum_{j \sim i} \bigl|\mathbf{1}_{\{J_{ij} = +1\}} - \tilde{J}_{ij}\bigr| \le 0,
   $$
   and the disorder-averaged external field satisfies $\mathbb{E}_p[\tilde{h}_0^{\mathrm{ext}}] \le -2 d p < 0$.
2. Let $\mu_J^+$ denote the maximal (plus-boundary) infinite-volume Gibbs measure of this reversible lower bound. Then for $\mathbb{P}_p$-almost every $J$, $\mu_J^+(\eta_i) \le 0$ for every $i \in \mathbb{Z}^d$, and $\mathbb{E}_p[\mu_J^+(\eta_0)] < 0$ strictly. Consequently, starting the lower-bound dynamics from all spins $+1$ yields a limiting spatial magnetization strictly below $0$, so no reversible pointwise-monotone lower bound can prove positive magnetization in any dimension $d \ge 1$ at any $p \in (0, 1)$ and $T > 0$.

---

## 2. Proof of Theorem 1 (Weighted Bakry--Émery Calculus)

We work first on a finite box $\Lambda_N \subset \mathbb{Z}^d$ with an arbitrary frozen exterior spin configuration $\zeta \in \Omega$, writing $L = L^{\Lambda_N, \zeta}$ and $P_t = P_t^{\Lambda_N, \zeta}$ for brevity. For any function $f : \{-1, +1\}^{\Lambda_N} \to \mathbb{R}$ and any $x \in \Lambda_N$, define the symmetric single-site derivative
$$
(D_x f)(\sigma) := \frac{f(\sigma^{x, +}) - f(\sigma^{x, -})}{2},
$$
which does not depend on $\sigma_x$, and write $v_x(\sigma) := (D_x f)(\sigma)$ and $\Delta_y g(\sigma) := g(\sigma^y) - g(\sigma)$ for $y \in \Lambda_N$. Note that for every $x \in \Lambda_N$,
$$
\Delta_x f(\sigma) = f(\sigma^x) - f(\sigma) = -2\sigma_x v_x(\sigma), \qquad c_x(\sigma^{x, +}) + c_x(\sigma^{x, -}) = 1.
$$

### 2.1. Exact commutator and mixed-derivative identities

**Lemma 1.1 (Heat-bath gradient commutator and mixed-derivative sign identity).** For any bond realization $J$, any finite box $\Lambda_N$ with frozen exterior $\zeta$, any function $f$ on $\{-1, +1\}^{\Lambda_N}$, and any $x \in \Lambda_N$:
$$
D_x(L f)(\sigma) = (L v_x)(\sigma) - v_x(\sigma) + \sum_{\substack{i \in \Lambda_N \\ i \sim x}} B_i^{(x)}(\sigma)\, v_i(\sigma^x), \tag{2.1}
$$
where $h_i^{\setminus x}(\sigma) := h_i(\sigma) - J_{ix} \sigma_x$ and
$$
B_i^{(x)}(\sigma) := \frac{1}{2}\Bigl(\tanh\bigl(\beta(h_i^{\setminus x}(\sigma) + J_{ix})\bigr) - \tanh\bigl(\beta(h_i^{\setminus x}(\sigma) - J_{ix})\bigr)\Bigr). \tag{2.2}
$$
Furthermore, for any distinct $x, i \in \Lambda_N$, the mixed second differences $w_{x, i}(\sigma) := v_i(\sigma^x) - v_i(\sigma)$ and $w_{i, x}(\sigma) := v_x(\sigma^i) - v_x(\sigma)$ satisfy the exact pointwise identity
$$
w_{x, i}(\sigma) = +\sigma_x \sigma_i\, w_{i, x}(\sigma). \tag{2.3}
$$

*Proof.* Split $(Lf)(\sigma) = c_x(\sigma)\Delta_x f(\sigma) + \sum_{i \in \Lambda_N \setminus \{x\}} c_i(\sigma)\Delta_i f(\sigma)$. Because $\Delta_x f(\sigma^{x, +}) = -2 v_x(\sigma)$ and $\Delta_x f(\sigma^{x, -}) = +2 v_x(\sigma)$, applying $D_x$ to the $i = x$ term gives
$$
D_x(c_x \Delta_x f)(\sigma) = \frac{-2 c_x(\sigma^{x, +}) v_x(\sigma) - 2 c_x(\sigma^{x, -}) v_x(\sigma)}{2} = -\bigl(c_x(\sigma^{x, +}) + c_x(\sigma^{x, -})\bigr) v_x(\sigma) = -v_x(\sigma).
$$
For $i \in \Lambda_N \setminus \{x\}$, use the identity $\frac{1}{2}(a_+ b_+ - a_- b_-) = a_\sigma \frac{b_+ - b_-}{2} + \frac{a_+ - a_-}{2} b_{\sigma^x}$, valid whenever $(a_\sigma, b_\sigma)$ equals $(a_+, b_+)$ if $\sigma_x = +1$ and $(a_-, b_-)$ if $\sigma_x = -1$ (check directly: if $\sigma_x = +1$, RHS $= a_+ \frac{b_+ - b_-}{2} + \frac{a_+ - a_-}{2} b_- = \frac{a_+ b_+ - a_- b_-}{2}$; if $\sigma_x = -1$, RHS $= a_- \frac{b_+ - b_-}{2} + \frac{a_+ - a_-}{2} b_+ = \frac{a_+ b_+ - a_- b_-}{2}$). Taking $a_\pm = c_i(\sigma^{x, \pm})$ and $b_\pm = \Delta_i f(\sigma^{x, \pm})$, since $D_x$ commutes with $\Delta_i$ for $i \neq x$, we have $\frac{b_+ - b_-}{2} = \Delta_i v_x(\sigma)$ and $b_{\sigma^x} = \Delta_i f(\sigma^x) = -2\sigma_i v_i(\sigma^x)$. Hence
$$
D_x(c_i \Delta_i f)(\sigma) = c_i(\sigma)\Delta_i v_x(\sigma) - \sigma_i\bigl(c_i(\sigma^{x, +}) - c_i(\sigma^{x, -})\bigr) v_i(\sigma^x).
$$
Since $c_i(\eta) = \frac{1}{2}(1 - \eta_i \tanh(\beta h_i(\eta)))$ and $\sigma_i^{x, +} = \sigma_i^{x, -} = \sigma_i$ for $i \neq x$, we obtain
$$
-\sigma_i\bigl(c_i(\sigma^{x, +}) - c_i(\sigma^{x, -})\bigr) = \frac{\sigma_i^2}{2}\Bigl(\tanh\bigl(\beta h_i(\sigma^{x, +})\bigr) - \tanh\bigl(\beta h_i(\sigma^{x, -})\bigr)\Bigr) = B_i^{(x)}(\sigma),
$$
which vanishes unless $i \sim x$. Since $\Delta_x v_x(\sigma) = 0$, summing over $i \in \Lambda_N$ yields (2.1).

For (2.3), define the symmetric second difference
$$
M_{x, i}(\sigma) := \frac{1}{2}\bigl(f(\sigma^{x+, i+}) - f(\sigma^{x+, i-}) - f(\sigma^{x-, i+}) + f(\sigma^{x-, i-})\bigr),
$$
which is invariant under swapping $x$ and $i$. Inspecting $\sigma_i = +1$ and $\sigma_i = -1$ directly shows $w_{i, x}(\sigma) = v_x(\sigma^i) - v_x(\sigma) = -\sigma_i M_{x, i}(\sigma)$. By symmetry, $w_{x, i}(\sigma) = -\sigma_x M_{x, i}(\sigma)$, and therefore $w_{x, i}(\sigma) = \sigma_x \sigma_i w_{i, x}(\sigma)$. $\square$

### 2.2. Semigroup interpolation and edge-by-edge quadratic form

Let $\psi_x(\sigma) := \psi(\sigma_x h_x(\sigma)) > 0$ be a local positive weight depending only on $\sigma_x h_x(\sigma) \in \{-2d, -2d + 2, \dots, 2d\}$, and let $(a_x)_{x \in \Lambda_N}$ be positive spatial weights. Fix $\tau > 0$ and a function $f$ on $\{-1, +1\}^{\Lambda_N}$. For $s \in [0, \tau]$, define
$$
G(s, \sigma) := \sum_{x \in \Lambda_N} a_x\, P_{\tau - s}\bigl[\psi_x\, (D_x P_s f)^2\bigr](\sigma). \tag{2.4}
$$
Because $\Lambda_N$ is finite, $s \mapsto G(s, \sigma)$ is continuously differentiable on $[0, \tau]$ with derivative
$$
\frac{d}{ds} G(s, \sigma) = P_{\tau - s}[H_s](\sigma),
$$
where, setting $g := P_s f$ and $v_x := D_x g$,
$$
H_s(\sigma) := \sum_{x \in \Lambda_N} a_x\Bigl(-L(\psi_x v_x^2)(\sigma) + 2\psi_x(\sigma) v_x(\sigma)\, D_x(L g)(\sigma)\Bigr). \tag{2.5}
$$

**Lemma 1.2 (Exact edge decomposition of $H_s$).** Let $(w_{x, e}(\sigma))_{e \ni x}$ be any positive partition of unity over the $2d$ nearest-neighbor edges $e \in E(\mathbb{Z}^d)$ incident to $x$: $\sum_{e \ni x} w_{x, e}(\sigma) = 1$. Define
$$
\mathcal{D}_x(\sigma) := \psi_x(\sigma) + \frac{1}{2} c_x(\sigma)\bigl(\psi_x(\sigma^x) - \psi_x(\sigma)\bigr). \tag{2.6}
$$
Then $H_s(\sigma) = H_{\mathrm{nonnbr}}(\sigma) + H_{\mathrm{bdry}}(\sigma) + H_{\mathrm{int}}(\sigma)$, where:
1. *(Non-neighbor dissipation, strictly non-positive)*
   $$
   H_{\mathrm{nonnbr}}(\sigma) := -\sum_{x \in \Lambda_N} \sum_{\substack{y \in \Lambda_N \\ y \notin \{x\} \cup N(x)}} a_x c_y(\sigma) \psi_x(\sigma)\bigl(v_x(\sigma^y) - v_x(\sigma)\bigr)^2 \le 0.
   $$
2. *(Frozen exterior boundary edges)*
   $$
   H_{\mathrm{bdry}}(\sigma) := -2 \sum_{x \in \Lambda_N} \sum_{\substack{e = \{x, i\} \\ i \notin \Lambda_N}} a_x w_{x, e}(\sigma) \mathcal{D}_x(\sigma) v_x(\sigma)^2.
   $$
3. *(Interior edges)* $H_{\mathrm{int}}(\sigma) := \sum_{e = \{x, i\} \subset \Lambda_N} 2 a_i\, Q_e(\sigma; v_x, v_i, w_{i, x})$, where with $\rho := a_x / a_i$, $s_{\mathrm{spin}} := \sigma_x \sigma_i \in \{-1, +1\}$, $\Delta_i \psi_x := \psi_x(\sigma^i) - \psi_x(\sigma)$, $\Delta_x \psi_i := \psi_i(\sigma^x) - \psi_i(\sigma)$, and
   $$
   b_1 := \frac{\tanh(\beta(h_i^{\setminus x} + 1)) - \tanh(\beta(h_i^{\setminus x} - 1))}{2} > 0, \qquad b_2 := \frac{\tanh(\beta(h_x^{\setminus i} + 1)) - \tanh(\beta(h_x^{\setminus i} - 1))}{2} > 0,
   $$
   we have for a **one-way** interior edge $e = \{x, i\}$ oriented so that $J_{ix} = +1$ and $J_{xi} = -1$:
   $$
   \begin{aligned}
   Q_e(v_x, v_i, w) &= \rho\Bigl(-w_{x, e}\mathcal{D}_x - \tfrac{1}{2} c_i \Delta_i \psi_x\Bigr) v_x^2 + \Bigl(-w_{i, e}\mathcal{D}_i - \tfrac{1}{2} c_x \Delta_x \psi_i\Bigr) v_i^2 \\
   &\quad + (\rho \psi_x b_1 - \psi_i b_2)\, v_x v_i + (L_1 v_x + L_2 v_i)\, w - C\, w^2,
   \end{aligned} \tag{2.7}
   $$
   with
   $$
   C := \frac{\rho c_i \psi_x(\sigma^i) + c_x \psi_i(\sigma^x)}{2} > 0, \qquad L_1 := \rho\bigl(s_{\mathrm{spin}} \psi_x b_1 - c_i \Delta_i \psi_x\bigr), \qquad L_2 := -\psi_i b_2 - s_{\mathrm{spin}} c_x \Delta_x \psi_i.
   $$
   For a **two-way** interior edge $e = \{x, i\}$ ($J_{ix} = J_{xi} = +1$), the identical formula holds with $-b_2$ replaced by $+b_2$ in both the $v_x v_i$ coefficient $(\rho \psi_x b_1 + \psi_i b_2)$ and in $L_2 := +\psi_i b_2 - s_{\mathrm{spin}} c_x \Delta_x \psi_i$.

*Proof.* At each $x \in \Lambda_N$, since $v_x(\sigma^x) = v_x(\sigma)$,
$$
L(\psi_x v_x^2)(\sigma) = c_x(\sigma)\bigl(\psi_x(\sigma^x) - \psi_x(\sigma)\bigr) v_x^2 + \sum_{y \in \Lambda_N \setminus \{x\}} c_y(\sigma)\bigl(\psi_x(\sigma^y)(v_x + w_{y, x})^2 - \psi_x(\sigma) v_x^2\bigr).
$$
Substituting (2.1) into (2.5), the $y = x$ term and the $-2\psi_x v_x^2$ term combine into $-2 \mathcal{D}_x(\sigma) v_x^2 = -2 \sum_{e \ni x} w_{x, e}(\sigma) \mathcal{D}_x(\sigma) v_x^2$. For every $y \in \Lambda_N \setminus \{x\}$,
$$
-c_y\bigl(\psi_x(\sigma^y)(v_x + w_{y, x})^2 - \psi_x v_x^2\bigr) + 2 c_y \psi_x v_x w_{y, x} = -c_y (\Delta_y \psi_x) v_x^2 - 2 c_y (\Delta_y \psi_x) v_x w_{y, x} - c_y \psi_x(\sigma^y) w_{y, x}^2.
$$
When $y \notin \{x\} \cup N(x)$, $\sigma_x h_x(\sigma)$ does not depend on $\sigma_y$, so $\Delta_y \psi_x = 0$ and $\psi_x(\sigma^y) = \psi_x(\sigma)$, giving the term in $H_{\mathrm{nonnbr}}$. When $i \notin \Lambda_N$ is a frozen neighbor of $x$, $i$ contributes only its partition share $-2 a_x w_{x, e} \mathcal{D}_x v_x^2$ to $H_{\mathrm{bdry}}$.

Finally, for each interior edge $e = \{x, i\} \subset \Lambda_N$, write $w := w_{i, x}(\sigma)$. By (2.3), $w_{x, i}(\sigma) = s_{\mathrm{spin}} w$, $w_{x, i}^2 = w^2$, $v_i(\sigma^x) = v_i + s_{\mathrm{spin}} w$, and $v_x(\sigma^i) = v_x + w$. Note from (2.2) that $B_i^{(x)} = J_{ix} b_1$ and $B_x^{(i)} = J_{xi} b_2$. Collecting all terms from $x$ (weighted by $a_x = \rho a_i$) and from $i$ (weighted by $a_i$) and dividing by $2 a_i$ produces (2.7) in the one-way case ($J_{ix} = +1, J_{xi} = -1$) and its $+b_2$ counterpart in the two-way case ($J_{ix} = J_{xi} = +1$). Exact algebraic agreement of Lemmas 1.1 and 1.2 is independently confirmed in `verify.py` (Check 2) on three distinct $3 \times 3$ 2D one-way tori ($512$ states each) and on an open $2 \times 2 \times 2$ 3D cube with frozen boundary ($256$ states). $\square$

### 2.3. Schur-complement reduction and certified negative definiteness

Because $C > 0$, completing the square in $w \in \mathbb{R}$ gives the exact upper bound
$$
\max_{w \in \mathbb{R}} Q_e(v_x, v_i, w) = q_{11} v_x^2 + 2 q_{12} v_x v_i + q_{22} v_i^2, \tag{2.8}
$$
where
$$
q_{11} = \rho\Bigl(-w_{x, e}\mathcal{D}_x - \tfrac{1}{2} c_i \Delta_i \psi_x\Bigr) + \frac{L_1^2}{4 C}, \qquad q_{22} = \Bigl(-w_{i, e}\mathcal{D}_i - \tfrac{1}{2} c_x \Delta_x \psi_i\Bigr) + \frac{L_2^2}{4 C},
$$
and $q_{12} = \frac{1}{2}(\rho \psi_x b_1 \mp \psi_i b_2) + \frac{L_1 L_2}{4 C}$ (minus sign for one-way, plus sign for two-way).

Notice that for fixed $(\beta, \rho)$, the $2 \times 2$ symmetric matrix $Q_e = \begin{pmatrix} q_{11} & q_{12} \\ q_{12} & q_{22} \end{pmatrix}$ depends on the entire spin configuration $\sigma$ **only** through the finite tuple
$$
(h_x^{\setminus i},\, h_i^{\setminus x},\, \sigma_x,\, \sigma_i) \in \{-(2d-1), -(2d-3), \dots, 2d-1\}^2 \times \{-1, +1\}^2
$$
(just $4^2 \cdot 4 = 64$ cases in $d = 2$ and $6^2 \cdot 4 = 144$ cases in $d = 3$). Moreover, for spatial weights of the form $a_x = 1$ or $a_x = e^{-2\varepsilon \|x - x_0\|_1}$ on the bipartite lattice $\mathbb{Z}^d$, every nearest-neighbor pair $x \sim i$ satisfies $\bigl|\|x - x_0\|_1 - \|i - x_0\|_1\bigr| = 1$, so the ratio $\rho = a_x / a_i$ takes **exclusively** the three discrete values $\rho \in \{e^{-2\varepsilon}, 1, e^{2\varepsilon}\}$.

**Lemma 1.3 (Certified edge-matrix inequalities).**
1. *(2D one-way edges, $\beta \in [0, 513/1000]$)* Define edge shares $w_{x, e}(\sigma)$ in $d = 2$ by classifying each incident edge $e = \{x, i\}$ of $x$ as *satisfied* if $\sigma_x J_{xi} \sigma_i = +1$ and *unsatisfied* if $\sigma_x J_{xi} \sigma_i = -1$. Let $w_u(-2), w_u(0), w_u(2) > 0$ be the shares assigned to an unsatisfied edge when $\sigma_x h_x = -2, 0, 2$ respectively, with all edges receiving $1/4$ when $\sigma_x h_x = \pm 4$, and each satisfied edge receiving the uniform remainder $(1 - n_u w_u) / n_s$ where $(n_s, n_u) = (1, 3), (2, 2), (3, 1)$ for $\sigma_x h_x = -2, 0, 2$.
   - On $\beta \in [0, 9/25]$: take $\psi \equiv 1$, $w_u \equiv 1/4$, $\varepsilon = 1/50$, $\gamma_\varepsilon = 1/5$.
   - On $\beta \in [9/25, 513/1000]$: take $\psi(-4, -2, 0, 2, 4) = (1, \frac{11}{10}, 1, \frac{9}{10}, \frac{4}{5})$, $(w_u(-2), w_u(0), w_u(2)) = (\frac{1}{5}, \frac{3}{8}, \frac{39}{100})$, $\varepsilon = 1/50$, $\gamma_\varepsilon = 3/100$.
   Then for every $\beta$ in the respective interval, every $\rho \in \{e^{-2\varepsilon}, 1, e^{2\varepsilon}\}$, and all $64$ local configurations $(h_x^{\setminus i}, h_i^{\setminus x}, \sigma_x, \sigma_i)$:
   $$
   \mathcal{D}_x(\sigma) / \psi_x(\sigma) > \frac{9}{10} > \gamma_\varepsilon, \qquad Q_e + \gamma_\varepsilon \begin{pmatrix} \rho w_{x, e} \psi_x & 0 \\ 0 & w_{i, e} \psi_i \end{pmatrix} \prec 0 \quad \text{(one-way)}, \tag{2.9}
   $$
   and for every two-way interior edge with the same weights,
   $$
   Q_e - M_2 \begin{pmatrix} \rho \psi_x & 0 \\ 0 & \psi_i \end{pmatrix} \prec 0 \quad \text{with } M_2 = \frac{4}{5}. \tag{2.10}
   $$
2. *(3D one-way edges, $\beta \in [0, 20/67]$)* With unweighted $\psi \equiv 1$, uniform edge shares $w_{x, e} \equiv 1/6$, $\varepsilon = 1/100$, and $\gamma_\varepsilon = 1/100$, for every $\beta \in [0, 20/67]$, every $\rho \in \{e^{-2\varepsilon}, 1, e^{2\varepsilon}\}$, and all $144$ local configurations: $\mathcal{D}_x / \psi_x = 1 > \gamma_\varepsilon$ and (2.9) holds.

*Proof.* Exact partition-of-unity ($\sum_{e \ni x} w_{x, e} = 1$, $w_{x, e} > 0$) is verified in exact rational arithmetic in `verify.py` (Check 3). Covering $[0, 9/25]$ by $36$ subintervals and $[9/25, 513/1000]$ by $153$ subintervals in $d = 2$ (and $[0, 20/67]$ by $30$ subintervals in $d = 3$), `verify.py` (Checks 3 and 4) evaluates all entries using rigorous `python-flint` `arb` interval arithmetic at $50$-digit precision and certifies strict negative definiteness of every shifted $2 \times 2$ matrix $A = \begin{pmatrix} a_{11} & q_{12} \\ q_{12} & a_{22} \end{pmatrix}$ via Sylvester's criterion ($a_{11} < 0$, $a_{22} < 0$, and $a_{11} a_{22} - q_{12}^2 > 0$), as well as $\mathcal{D}_x / \psi_x > 9/10$ and (2.10) across $18 + 32$ subintervals. $\square$

### 2.4. Completion of the proof of Theorem 1

*Proof of Theorem 1(a) and 1(b).* Let $J$ be any pure one-way realization on $\mathbb{Z}^d$ ($d \in \{2, 3\}$) and let $\beta$ lie in the certified range of Lemma 1.3. On any finite box $\Lambda_N \subset \mathbb{Z}^d$ with arbitrary frozen boundary $\zeta$, and any spatial weights $(a_x)$ with $a_x / a_i \in \{e^{-2\varepsilon}, 1, e^{2\varepsilon}\}$ on neighbors, combining Lemmas 1.2 and 1.3 gives
$$
H_{\mathrm{int}}(\sigma) \le -2\gamma_\varepsilon \sum_{e = \{x, i\} \subset \Lambda_N} \bigl(a_x w_{x, e} \psi_x v_x^2 + a_i w_{i, e} \psi_i v_i^2\bigr),
$$
while every boundary edge $e = \{x, i\}$ ($x \in \Lambda_N, i \notin \Lambda_N$) satisfies $-2 a_x w_{x, e} \mathcal{D}_x v_x^2 \le -2\gamma_\varepsilon a_x w_{x, e} \psi_x v_x^2$ (since $\mathcal{D}_x / \psi_x > 9/10 > \gamma_\varepsilon$), and $H_{\mathrm{nonnbr}}(\sigma) \le 0$. Summing over all edges touching $\Lambda_N$ and using $\sum_{e \ni x} w_{x, e} = 1$ yields
$$
H_s(\sigma) \le -2\gamma_\varepsilon \sum_{x \in \Lambda_N} a_x \psi_x(\sigma) (D_x P_s^{\Lambda_N, \zeta} f(\sigma))^2.
$$
By positivity of $P_{\tau - s}^{\Lambda_N, \zeta}$, $\frac{d}{ds} G(s, \sigma) \le -2\gamma_\varepsilon G(s, \sigma)$ for all $s \in [0, \tau]$, so Grönwall's inequality gives $G(\tau, \sigma) \le e^{-2\gamma_\varepsilon \tau} G(0, \sigma)$:
$$
\sum_{x \in \Lambda_N} a_x \psi_x(\sigma) \bigl(D_x P_\tau^{\Lambda_N, \zeta} f(\sigma)\bigr)^2 \le e^{-2\gamma_\varepsilon \tau} \sum_{y \in \Lambda_N} a_y P_\tau^{\Lambda_N, \zeta}\bigl[\psi_y (D_y f)^2\bigr](\sigma). \tag{2.11}
$$

To pass to $\mathbb{Z}^d$, recall the standard finite-speed-of-propagation estimate for rate-$1$ nearest-neighbor Poisson clocks: for any finite set $\Lambda \subset \Lambda_N$ at distance $r_N := \mathrm{dist}_1(\Lambda, \Lambda_N^c) \ge 1$ from $\Lambda_N^c$, a discrepancy from $\Lambda_N^c$ can reach $\Lambda$ during $[0, \tau]$ only if some nearest-neighbor path of length $r_N$ ending in $\Lambda$ rings in chronological order, which has probability at most $\lvert \Lambda \rvert (2d)^{r_N} \frac{\tau^{r_N}}{r_N!} \le \lvert \Lambda \rvert (2 d e \tau / r_N)^{r_N} \to 0$ as $N \to \infty$ (the exact Poisson ordered-ring bound is proved in Lemma 2.1 below). Hence, for any cylinder function $f$ supported on $\Lambda$ and any $\sigma \in \Omega$, letting $\sigma^{(N)}$ agree with $\sigma$ on $\Lambda_N$ and with $\zeta$ outside $\Lambda_N$, we have $\lim_{N \to \infty} P_\tau^{\Lambda_N, \zeta} f(\sigma^{(N)}) = P_\tau f(\sigma)$ uniformly in $\sigma$.

Now let $A$ be any cylinder event supported on a finite set $\Lambda \subset \mathbb{Z}^d$, and set $f := \mathbf{1}_A$. Then $\|D_y f\|_\infty \le 1/2$ for $y \in \Lambda$ and $D_y f \equiv 0$ for $y \notin \Lambda$. Fix any $x_0 \in \mathbb{Z}^d$, choose $\Lambda_N \supset \Lambda \cup \{x_0\}$, and apply (2.11) with $a_z := e^{-2\varepsilon \|z - x_0\|_1}$ (so $a_{x_0} = 1$ and $a_z / a_i \in \{e^{-2\varepsilon}, e^{2\varepsilon}\}$ on neighbors). Keeping only the $x = x_0$ term on the left-hand side yields
$$
\bigl|P_\tau^{\Lambda_N, \zeta} f(\sigma^{(N)}) - P_\tau^{\Lambda_N, \zeta} f((\sigma^{x_0})^{(N)})\bigr| = 2\bigl|D_{x_0} P_\tau^{\Lambda_N, \zeta} f(\sigma^{(N)})\bigr| \le \sqrt{\frac{\psi_{\max}}{\psi_{\min}}}\, e^{-\gamma_\varepsilon \tau} \left(\sum_{y \in \Lambda} e^{-2\varepsilon \|y - x_0\|_1}\right)^{1/2}. \tag{2.12}
$$
Bounding $\sum_{y \in \Lambda} e^{-2\varepsilon \|y - x_0\|_1} \le \sum_{y \in \mathbb{Z}^d} e^{-2\varepsilon \|y\|_1} = \coth(\varepsilon)^d$ and letting $N \to \infty$ gives
$$
\bigl|P_\tau(\sigma, A) - P_\tau(\sigma^{x_0}, A)\bigr| \le \sqrt{\frac{\psi_{\max}}{\psi_{\min}}}\, \coth(\varepsilon)^{d/2}\, e^{-\gamma_\varepsilon \tau}
$$
for every cylinder event $A$; by the monotone class theorem this extends to all Borel events on $\Omega$, proving (1).

For (2), take $\sigma, \eta \in \Omega$ arbitrary and keep $\Lambda$ finite with $f = \mathbf{1}_A$ supported on $\Lambda$. By (2.12) and $\sqrt{\sum u_y} \le \sum \sqrt{u_y}$ for $u_y \ge 0$, every $x \in \Lambda_N$ satisfies
$$
2 \bigl\|D_x P_\tau^{\Lambda_N, \zeta} f\bigr\|_\infty \le \sqrt{\frac{\psi_{\max}}{\psi_{\min}}}\, e^{-\gamma_\varepsilon \tau} \sum_{y \in \Lambda} e^{-\varepsilon \|y - x\|_1}.
$$
Telescoping from $\sigma^{(N)}$ to $\eta^{(N)}$ one site $x \in \Lambda_N$ at a time gives
$$
\bigl|P_\tau^{\Lambda_N, \zeta} f(\sigma^{(N)}) - P_\tau^{\Lambda_N, \zeta} f(\eta^{(N)})\bigr| \le \sum_{x \in \Lambda_N} 2\bigl\|D_x P_\tau^{\Lambda_N, \zeta} f\bigr\|_\infty \le \sqrt{\frac{\psi_{\max}}{\psi_{\min}}}\, e^{-\gamma_\varepsilon \tau} \sum_{y \in \Lambda} \sum_{x \in \mathbb{Z}^d} e^{-\varepsilon \|y - x\|_1} = \sqrt{\frac{\psi_{\max}}{\psi_{\min}}}\, \coth(\varepsilon/2)^d\, \lvert \Lambda \rvert\, e^{-\gamma_\varepsilon \tau}.
$$
Sending $N \to \infty$ and taking the supremum over $A$ supported on $\Lambda$ proves (2).

For (3), compactness of $\Omega$ guarantees existence of at least one stationary probability measure $\mu_J^*$; if $\mu_1, \mu_2$ are any two stationary measures, integrating (2) over $(\sigma, \eta) \sim \mu_1 \otimes \mu_2$ gives $\|\mu_1|_\Lambda - \mu_2|_\Lambda\|_{\mathrm{TV}} \to 0$ as $\tau \to \infty$ for every finite $\Lambda$, so $\mu_1 = \mu_2 = \mu_J^*$. For gradient-energy decay, taking $a_x \equiv 1$ in (2.11), integrating over $\mu_J^*$, and passing $N \to \infty$ by finite speed of propagation (since $D_y f = 0$ outside a finite set, and Fatou's lemma applies on the left) yields $\sum_{x \in \mathbb{Z}^d} \mu_J^*[\psi_x (D_x P_\tau f)^2] \le e^{-2\gamma_\varepsilon \tau} \sum_{x \in \mathbb{Z}^d} \mu_J^*[\psi_x (D_x f)^2]$.

To prove exponential decay of correlations, let $\pi_0$ be the uniform product measure on $\Omega$, and fix $x, y \in \mathbb{Z}^d$ with $\|x - y\|_1 \ge 3$. Set $R := \lfloor (\|x - y\|_1 - 1)/2 \rfloor \ge 1$, so the closed $\ell^1$-balls $B_1(x, R)$ and $B_1(y, R)$ are disjoint. Evolve the infinite-volume process $(X_t)_{t \ge 0}$ from $X_0 \sim \pi_0$, and define auxiliary local spins $\widetilde{X}_\tau(x)$ (respectively $\widetilde{X}_\tau(y)$) by using the same initial spins $X_0$ and clocks inside $B_1(x, R-1)$ (respectively $B_1(y, R-1)$) while freezing the boundary $\{z : \|z - x\|_1 = R\}$ (respectively $\{z : \|z - y\|_1 = R\}$) to their initial spins $X_0(z)$. Because $B_1(x, R) \cap B_1(y, R) = \emptyset$, $\widetilde{X}_\tau(x)$ and $\widetilde{X}_\tau(y)$ are strictly independent; by global spin-flip symmetry $\sigma \mapsto -\sigma$ of both $\pi_0$ and the dynamics (including the frozen $X_0$-boundary), $\mathbb{E}_{\pi_0}[\widetilde{X}_\tau(x)] = \mathbb{E}_{\pi_0}[\widetilde{X}_\tau(y)] = 0$, hence $\mathbb{E}_{\pi_0}[\widetilde{X}_\tau(x)\widetilde{X}_\tau(y)] = 0$. Moreover, $X_\tau(x) = \widetilde{X}_\tau(x)$ unless a backwards chain of at least $R$ ordered clock rings reaches $x$ during $[0, \tau]$, an event of probability at most $(2 d e \tau / R)^R$. Therefore
$$
\bigl|\mathbb{E}_{\pi_0}[X_\tau(x) X_\tau(y)]\bigr| \le 2\bigl(\mathbb{P}(X_\tau(x) \neq \widetilde{X}_\tau(x)) + \mathbb{P}(X_\tau(y) \neq \widetilde{X}_\tau(y))\bigr) \le 4\left(\frac{2 d e \tau}{R}\right)^R. \tag{2.13}
$$
Applying (2) with $\Lambda = \{x, y\}$ and $\sigma_x \sigma_y = 2 \cdot \mathbf{1}_{\{\sigma_x \sigma_y = 1\}} - 1$ gives
$$
\bigl|\mu_J^*(\sigma_x \sigma_y)\bigr| \le \bigl|\mu_J^*(\sigma_x \sigma_y) - \mathbb{E}_{\pi_0}[X_\tau(x) X_\tau(y)]\bigr| + \bigl|\mathbb{E}_{\pi_0}[X_\tau(x) X_\tau(y)]\bigr| \le 4\sqrt{\frac{\psi_{\max}}{\psi_{\min}}}\, \coth(\varepsilon/2)^d\, e^{-\gamma_\varepsilon \tau} + 4\left(\frac{2 d e \tau}{R}\right)^R.
$$
Setting $\tau := R / (2 d e^2)$ makes $(2 d e \tau / R)^R = e^{-R}$ and yields $|\mu_J^*(\sigma_x \sigma_y)| \le C_1 e^{-c_1 \|x - y\|_1}$ for all $x, y \in \mathbb{Z}^d$ (handling $\|x - y\|_1 \le 2$ trivially via $|\mu_J^*(\sigma_x \sigma_y)| \le 1$). Writing $M_n := (2n+1)^{-d} \sum_{x \in [-n, n]^d} \sigma_x$, summing over $x, y \in [-n, n]^d$ gives
$$
\mathbb{E}_{\mu_J^*}[M_n^2] = \frac{1}{(2n+1)^{2d}} \sum_{x, y \in [-n, n]^d} \mu_J^*(\sigma_x \sigma_y) \le \frac{C_1}{(2n+1)^d} \sum_{z \in \mathbb{Z}^d} e^{-c_1 \|z\|_1} = \frac{C_1 \coth(c_1/2)^d}{(2n+1)^d}.
$$
Because $d \in \{2, 3\}$, we have $\sum_{n=0}^\infty (2n+1)^{-d} < \infty$. By Tonelli's theorem, $\mathbb{E}_{\mu_J^*}[\sum_{n=0}^\infty M_n^2] = \sum_{n=0}^\infty \mathbb{E}_{\mu_J^*}[M_n^2] < \infty$, so $\sum_{n=0}^\infty M_n^2 < \infty$ $\mu_J^*$-almost surely; this proves both that the limit $\bar m := \lim_{n \to \infty} M_n$ exists $\mu_J^*$-almost surely and that $\bar m = 0$ $\mu_J^*$-almost surely (even without translation invariance of $J$).

*Proof of Theorem 1(c).* For an arbitrary mixed realization $J$ in $d = 2$ at $\beta \in [0, 513/1000]$, apply Lemma 1.2 together with (2.9) on all one-way interior edges, (2.10) on all two-way interior edges, and $\mathcal{D}_x / \psi_x > 9/10 > \gamma_\varepsilon$ on all frozen boundary edges. Every site $x \notin K_0(J)$ has all four incident edges one-way (so $\sum_{e \ni x} w_{x, e} = 1$), yielding coefficient $\le -2\gamma_\varepsilon a_x \psi_x v_x^2$. Every site $x \in K_0(J)$ has non-positive contribution from its one-way edges and at most $+2 k_2(x) M_2 a_x \psi_x v_x^2$ from its $k_2(x)$ incident two-way edges. Thus
$$
\frac{d}{ds} G(s, \sigma) \le -2\gamma_\varepsilon G(s, \sigma) + 2 \sum_{x \in \Lambda_N \cap K_0(J)} \bigl(\gamma_\varepsilon + k_2(x) M_2\bigr)\, a_x P_{\tau - s}^{\Lambda_N, \zeta}\bigl[\psi_x (D_x P_s^{\Lambda_N, \zeta} f)^2\bigr](\sigma).
$$
Multiplying by the integrating factor $e^{2\gamma_\varepsilon s}$ and integrating over $s \in [0, \tau]$ yields the claimed inequality. $\square$

---

## 3. Proof of Theorem 2 (Multiscale Quenched Space-Time Oriented Percolation)

Let $d \in \{1, 2, 3\}$ and fix $L \ge 1$, $\Lambda_{\mathrm{clk}} \ge 1$, $p_{\mathrm{indep}} \in (0, 1]$, and $M \ge \max(20 d,\, \lceil 50 d \Lambda_{\mathrm{clk}} L \rceil + 2)$ as in Theorem 2.

### 3.1. Microscopic light-ray bound and coarse transition weights

**Lemma 2.1 (Ordered Poisson clock-chain and light-ray bound).**
1. For any fixed sequence of vertices $w_1, \dots, w_s \in \mathbb{Z}^d$ with $w_{a+1} \neq w_a$, the probability that there exist jump times $lL < t_1 < \dots < t_s \le (l+1)L$ with $t_a$ a jump of the rate-$\Lambda_{\mathrm{clk}}$ clock at $w_a$ is at most $\frac{(\Lambda_{\mathrm{clk}} L)^s}{s!} \le \left(\frac{e \Lambda_{\mathrm{clk}} L}{s}\right)^s$.
2. For any coarse blocks $u, v \in \mathbb{Z}^d$ with $r := \|v - u\|_\infty \ge 2$, the conditional probability given $\mathcal{F}_{lL}$ that a microscopic causal chain connects $B_u$ to $B_v$ during $I_l$ is at most $e^{-(r - 1) M}$.
3. For any coarse block $v \in \mathbb{Z}^d$, the conditional probability given $\mathcal{F}_{lL}$ that a microscopic causal chain connects $\mathbb{Z}^d \setminus \widetilde{B}_v^\circ$ to $B_v$ during $I_l$ is at most $e^{-M}$.

*Proof.* For (1), starting from time $lL$, let $\tau_1$ be the waiting time until the first ring at $w_1$ after $lL$, $\tau_2$ the waiting time from $lL + \tau_1$ until the first ring at $w_2$, and so on. By the strong Markov and memoryless properties of independent Poisson processes, $\tau_1, \dots, \tau_s$ are i.i.d. $\mathrm{Exp}(\Lambda_{\mathrm{clk}})$, so
$$
\mathbb{P}\left(\sum_{a=1}^s \tau_a \le L\right) = \mathbb{P}\bigl(\mathrm{Poisson}(\Lambda_{\mathrm{clk}} L) \ge s\bigr) = \sum_{k=s}^\infty e^{-\Lambda_{\mathrm{clk}} L} \frac{(\Lambda_{\mathrm{clk}} L)^k}{k!} \le \frac{(\Lambda_{\mathrm{clk}} L)^s}{s!} \le \left(\frac{e \Lambda_{\mathrm{clk}} L}{s}\right)^s,
$$
using $s! \ge (s/e)^s$ (since $e^s = \sum_{k \ge 0} s^k/k! \ge s^s/s!$).

For (2) and (3), any causal chain of nearest-neighbor clock rings $(w_1, t_1), \dots, (w_m, t_m)$ from a starting site $y_0 \in \{w_1\} \cup N(w_1)$ to $w_m \in B_v$ can be shortened (by deleting consecutive repeated vertices) so that $w_{a+1} \in N(w_a)$ for all $a$; each clock ring changes the $\ell^1$ (hence $\ell^\infty$) distance by at most $1$, so $m \ge \|w_m - y_0\|_\infty$. If $y_0 \in B_u$ with $\|v - u\|_\infty = r \ge 2$, then $\|w_m - y_0\|_\infty \ge (r - 1) M + 1$, so the suffix of length $s := (r - 1) M$ ending in $w_m \in B_v$ has at most $M^d (2d)^{s-1} \le M^d (2d)^s$ vertex sequences. If $y_0 \in \mathbb{Z}^d \setminus \widetilde{B}_v^\circ$, then $\|w_m - y_0\|_\infty \ge M$, giving $s := M$ (and in fact even $s = M - 1$ satisfies the bound below). Since $M \ge 50 d \Lambda_{\mathrm{clk}} L + 2$ and $M \ge 20 d$, every $s \ge M - 1$ satisfies $s \ge \frac{19}{20} M \ge \frac{95}{2} d \Lambda_{\mathrm{clk}} L$, hence $\frac{2 d e \Lambda_{\mathrm{clk}} L}{s} \le \frac{4 e}{95} < \frac{e}{23}$. Therefore, for every $s \ge M - 1$ (and in particular $s = (r-1)M$ with $r \ge 2$, or $s = M$),
$$
M^d \left(\frac{2 d e \Lambda_{\mathrm{clk}} L}{s}\right)^s \le M^d \left(\frac{e}{23}\right)^s = \left(\frac{e}{23}\right)^{s - M} M^d \left(\frac{e}{23}\right)^M \le e^{-s},
$$
because $e/23 < e^{-1}$ and `verify.py` (Check 6(iii)) certifies both $\frac{23}{e} M^d (e/23)^M < e^{-M}$ at $M_{\min} = 20 d$ and strict monotonicity $\frac{d}{M_{\min}} < \ln(23/e^2)$ for all $M \ge 20 d$. $\square$

Define the one-step coarse upper-bound weights on $\Delta \in \mathbb{Z}^d$:
$$
w(\Delta) := \begin{cases} \delta_0 & \text{if } \|\Delta\|_\infty \le 1, \\ e^{-(\|\Delta\|_\infty - 1) M} & \text{if } \|\Delta\|_\infty \ge 2, \end{cases}
\qquad
w_{\mathrm{last}}(\Delta) := \begin{cases} 1 & \text{if } \|\Delta\|_\infty \le 1, \\ e^{-(\|\Delta\|_\infty - 1) M} & \text{if } \|\Delta\|_\infty \ge 2. \end{cases}
$$
By Lemma 2.1(2) and Hypothesis (2) of Theorem 2, given $\mathcal{F}_{lL}$ and $J$, the probability of an oriented step $(u, l) \to (u + \Delta, l + 1)$ satisfying Hypothesis (1) is at most $w(\Delta)$ whenever $u + \Delta \notin B(J)$, and at most $w_{\mathrm{last}}(\Delta)$ unconditionally. Because the number of $\Delta \in \mathbb{Z}^d$ with $\|\Delta\|_\infty = r$ is $(2r+1)^d - (2r-1)^d \le (2r+1)^d \le 3^d e^{d r}$, Check 6(iii) of `verify.py` certifies for all $M \ge 20 d$ that
$$
\sum_{\|\Delta\|_\infty \ge 2} e^{2 \|\Delta\|_\infty} e^{-(\|\Delta\|_\infty - 1) M} \le \frac{3^d e^{2(d+2) - M}}{1 - e^{d + 2 - M}} < \frac{1}{8}. \tag{3.1}
$$
Combined with $\delta_0 \le (8 \cdot 3^d e^2)^{-1}$, this gives
$$
\sum_{\Delta \in \mathbb{Z}^d} e^{2 \|\Delta\|_\infty} w(\Delta) \le 3^d e^2 \delta_0 + \frac{1}{8} \le \frac{1}{4}, \qquad \sum_{\Delta \in \mathbb{Z}^d} e^{2 \|\Delta\|_\infty} w_{\mathrm{last}}(\Delta) \le 3^d e^2 + 1, \qquad \sum_{\Delta \in \mathbb{Z}^d} e^{\|\Delta\|_\infty} w_{\mathrm{last}}(\Delta) \le 3^d e + 1. \tag{3.2}
$$

### 3.2. Multiscale hierarchy, quenched good boxes, and exponential-moment induction

Define the deterministic scales and parameters recursively for $n \ge 0$:
$$
r := d + 2, \qquad \beta_d := d(d+1)(d+2) + 2, \qquad R_{n+1} := R_n^{d+1}, \qquad \alpha_d := \frac{2d + 1}{2(d+1)},
$$
$$
H_n := \bigl\lceil \exp(R_n^{\alpha_d}) \bigr\rceil, \qquad c_0 := 1, \qquad c_{n+1} := c_n - 3 R_n^{-\frac{1}{2(d+1)}}. \tag{3.3}
$$
Explicitly, $(R_{\min}(d), \beta_d)$ are $(10^4, 8)$ for $d = 1$, $(10^6, 26)$ for $d = 2$, and $(10^9, 62)$ for $d = 3$. Choose the initial integer scale $R_0 \ge R_{\min}(d)$ large enough that
$$
R_0^{1/2} \ge 4 C_{\mathrm{wipe}} (d + 1) 9^d + 1000. \tag{3.4}
$$
Note the quantifier order: $(d, L, \Lambda_{\mathrm{clk}}, p_{\mathrm{indep}})$ fixes $M$ and $C_{\mathrm{wipe}}$, which then fixes $R_0$, which finally fixes $q_0 > 0$ below. There is no circular dependence among parameters.

Let $B_n(x) := x + [-R_n, R_n]^d$ for $x \in \mathbb{Z}^d$, and write $B := B(J)$. Define **$n$-GOOD** and **$n$-BAD** centers recursively as events depending solely on the quenched defect-bond indicators (via $B = B(J)$):
- $x$ is **$0$-GOOD** if $B_0(x) \cap B = \emptyset$, and **$0$-BAD** otherwise.
- For $n \ge 0$, $x$ is **$(n+1)$-GOOD** if $B_{n+1}(x)$ does **not** contain $r = d + 2$ centers $y_1, \dots, y_r \in B_{n+1}(x)$ that are all $n$-BAD and satisfy $\|y_a - y_b\|_\infty > 4 R_n$ for all $a \neq b$; otherwise $x$ is **$(n+1)$-BAD**.

**Lemma 2.2 (Quenched independence, covering, and super-exponential rarity).**
1. *(Spatial support and independence)* The event $\{y \text{ is } n\text{-BAD}\}$ depends only on microscopic bonds within coarse distance $r_n := \sum_{k=0}^n R_k + 2 < \frac{3}{2} R_n$ of $y$. Hence if $y_1, \dots, y_r$ satisfy $\|y_a - y_b\|_\infty > 4 R_n$ for all $a \neq b$, their microscopic bond sets are pairwise disjoint and the events $\{y_a \text{ is } n\text{-BAD}\}$ are mutually independent.
2. *(Bad-box covering)* If $x$ is $(n+1)$-GOOD, there exist $s \le d + 1$ centers $y_1, \dots, y_s \in B_{n+1}(x)$ such that every $n$-BAD center in $B_{n+1}(x)$ lies in $\bigcup_{q=1}^s S_q$, where $S_q := y_q + [-4 R_n, 4 R_n]^d$.
3. *(Quenched probability decay)* Set $q_0 := \bigl(2 d (3 M)^d (2 R_0 + 1)^d R_0^{\beta_d}\bigr)^{-1} > 0$. Then for every $q \in [0, q_0]$ and every $n \ge 0$, $p_n := \mathbb{P}(0 \text{ is } n\text{-BAD}) \le R_n^{-\beta_d}$.

*Proof.* (1) A coarse block $w$ belongs to $B$ iff some bond touching $\widetilde{B}_w = w M + [-M, 2M)^d$ is defective; two blocks $w, w'$ share a touching bond only if $\|w - w'\|_\infty \le 3$. Thus $\{y \text{ is } 0\text{-BAD}\}$ depends only on bonds inside $y M + [-(R_0 + 1) M - 1, (R_0 + 2) M]^d$, within coarse radius $R_0 + 2$ of $y$. Inductively $r_{n+1} = R_{n+1} + r_n$, giving $r_n = \sum_{k=0}^n R_k + 2 < \frac{3}{2} R_n$ since $R_{k+1} = R_k^{d+1} \ge 10^4 R_k$. For $\|y_a - y_b\|_\infty > 4 R_n$, the coarse separation between supports exceeds $4 R_n - 2 r_n > R_n \ge 10^4 > 3$, yielding disjoint bond sets.

(2) Choose a maximal subset $\{y_1, \dots, y_s\}$ of $n$-BAD centers in $B_{n+1}(x)$ with pairwise $\|y_a - y_b\|_\infty > 4 R_n$. Since $x$ is $(n+1)$-GOOD, $s \le r - 1 = d + 1$; by maximality, every $n$-BAD center in $B_{n+1}(x)$ lies within $\ell^\infty$-distance $4 R_n$ of some $y_q$, i.e., in $S_q$.

(3) Each extended cube $\widetilde{B}_w$ has $(3M)^d$ sites and hence touches at most $2 d (3 M)^d$ bonds, so by a union bound $p_0 \le (2 R_0 + 1)^d \cdot 2 d (3 M)^d q \le R_0^{-\beta_d}$ for $q \le q_0$. Assuming $p_n \le R_n^{-\beta_d}$, a union bound over all $r$-tuples $(y_1, \dots, y_r) \in B_{n+1}(0)^r$ (using $(2 R_{n+1} + 1)^d \le (3 R_{n+1})^d$ and independence from (1)) yields
$$
p_{n+1} \le (3 R_{n+1})^{d r} p_n^r \le 3^{d r} R_n^{d(d+1) r - r \beta_d} = \frac{3^{d r}}{R_n^2}\, R_{n+1}^{-\beta_d} \le R_{n+1}^{-\beta_d},
$$
where the exponent identity $r \beta_d - (d+1)\beta_d - d(d+1) r = 2$ and $3^{d r} < R_{\min}(d)^2$ are certified in `verify.py` (Check 6(i)). $\square$

Fix a quenched environment $J$ (hence $B = B(J)$) and fix any admissible family $(A_l)_{l \ge 0}$ for $J$. Define an **active oriented infection path** $(z_l, l), (z_{l+1}, l+1), \dots, (z_\tau, \tau)$ to be a sequence of coarse blocks satisfying both (i) $z_t \in A_t$ for all $l \le t \le \tau$ and (ii) for every $t \in \{l, \dots, \tau - 1\}$, the Hypothesis (1) transition condition holds for the step $(z_t, t) \to (z_{t+1}, t+1)$. For any $n \ge 0$, $x, z \in \mathbb{Z}^d$, $l \ge 0$, and $\tau \in \{l + 1, \dots, l + H_n\}$, define $\mathrm{Exit}_n(x, l; z, \tau)$ (relative to the fixed admissible process $(A_l)$) to be the event that there exists an **active oriented infection path** $(z_l, l), (z_{l+1}, l+1), \dots, (z_\tau, \tau)$ with $z_l = x$, $z_t \in B_n(x)$ for all $l \le t < \tau$, $z_\tau = z$, and either ($z \notin B_n(x)$) or ($\tau = l + H_n$ and $z \in B_n(x)$). Because $(A_t)$ is adapted to $(\mathcal{F}_{tL})$ and every single-slab Hypothesis (1) transition lies in $\mathcal{F}_{(t+1)L}$, the event $\mathrm{Exit}_n(x, l; z, \tau)$ is $\mathcal{F}_{\tau L}$-measurable. Define the crossing event $\mathrm{Cross}_n(x, l) := \bigcup_{\tau = l+1}^{l+H_n} \bigcup_{z \in \mathbb{Z}^d} \mathrm{Exit}_n(x, l; z, \tau) \in \mathcal{F}_{(l + H_n)L}$ and the exponential moment
$$
\mathcal{M}_n(x, l) := \operatorname*{ess\,sup}_{\mathcal{F}_{lL}} \sum_{\tau = l+1}^{l+H_n} \sum_{z \in \mathbb{Z}^d} e^{c_n \max(\|z - x\|_\infty,\, R_n)}\, \mathbb{P}\bigl(\mathrm{Exit}_n(x, l; z, \tau) \;\big|\; \mathcal{F}_{lL}, J\bigr). \tag{3.5}
$$
Observe that whenever $\mathcal{M}_n(x, l) \le 1$, since $\max(\|z - x\|_\infty, R_n) \ge R_n$ for every $z$,
$$
\mathbb{P}\bigl(\mathrm{Cross}_n(x, l) \;\big|\; \mathcal{F}_{lL}, J\bigr) \le e^{-c_n R_n} \mathcal{M}_n(x, l) \le e^{-c_n R_n}. \tag{3.6}
$$
Also note that $x_n := R_n^{-\frac{1}{2(d+1)}}$ satisfies $x_{n+1} = x_n^{d+1} \le x_0^d x_n$, so $\sum_{n=0}^\infty 3 x_n \le \frac{3 x_0}{1 - x_0^d} < \frac{1}{2}$ (certified in `verify.py` Check 6(ii)), ensuring $c_n > \frac{1}{2}$ and $\widetilde{c}_n := c_n - 2 x_n > \frac{1}{2}$ for all $n \ge 0$.

**Lemma 2.3 (Scale-by-scale exponential-moment bound).** For every quenched environment $J$, every admissible family $(A_l)_{l \ge 0}$ for $J$, every $n \ge 0$, every $n$-GOOD center $x \in \mathbb{Z}^d$, and every $l \ge 0$, we have $\mathcal{M}_n(x, l) \le 1$.

*Proof.* Fix $J$ and an admissible family $(A_l)_{l \ge 0}$; we induct on $n \ge 0$.

**Base case ($n = 0$).** Let $x$ be $0$-GOOD ($B_0(x) \cap B = \emptyset$), so $c_0 = 1$. Every active oriented infection path satisfies Hypothesis (1) on every step (dropping the membership conditions $z_t \in A_t$ only enlarges the event). Split the sum in (3.5) into temporal survival ($\tau = l + H_0$, $z \in B_0(x)$) and spatial exit ($1 \le T := \tau - l \le H_0$, $z \notin B_0(x)$).
- *Temporal survival:* Every step $t = 0, \dots, H_0 - 1$ lands inside the white box $B_0(x)$. Conditioning step-by-step on $\mathcal{F}_{(l+t)L}$ and applying (3.2) yields
  $$
  \sum_{z \in B_0(x)} e^{R_0} \mathbb{P}\bigl(\mathrm{Exit}_0(x, l; z, l + H_0) \;\big|\; \mathcal{F}_{lL}, J\bigr) \le e^{R_0} \left(\sum_{\Delta \in \mathbb{Z}^d} w(\Delta)\right)^{H_0} \le e^{R_0} \left(\frac{1}{4}\right)^{H_0} < \frac{1}{2},
  $$
  certified in Check 6(iv) of `verify.py` via $H_0 \ge \exp(R_0^{\alpha_d}) > R_0^2$.
- *Spatial exit:* For $z \notin B_0(x)$, $\|z - x\|_\infty \ge R_0 + 1$, so by the triangle inequality along any path $z_l = x, \dots, z_{l+T} = z$ with steps $\Delta_t := z_{l+t+1} - z_{l+t}$,
  $$
  e^{\|z - x\|_\infty} = e^{-\|z - x\|_\infty} e^{2 \|z - x\|_\infty} \le e^{-(R_0 + 1)} \prod_{t=0}^{T-1} e^{2 \|\Delta_t\|_\infty}.
  $$
  The first $T - 1$ steps land in white $B_0(x)$ (each summing to $\le 1/4$ by (3.2)), while the last step $z_{l+T-1} \to z$ may land in $B$ (summing to $\le 3^d e^2 + 1$ by (3.2)). Summing over $T \ge 1$ gives
  $$
  \sum_{T=1}^{H_0} \sum_{z \notin B_0(x)} e^{\|z - x\|_\infty} \mathbb{P}\bigl(\mathrm{Exit}_0(x, l; z, l+T) \;\big|\; \mathcal{F}_{lL}, J\bigr) \le e^{-(R_0 + 1)} (3^d e^2 + 1) \sum_{T=1}^\infty \left(\frac{1}{4}\right)^{T-1} = \frac{4}{3}(3^d e^2 + 1) e^{-(R_0 + 1)} < \frac{1}{2},
  $$
  certified in Check 6(iv). Adding both terms gives $\mathcal{M}_0(x, l) \le 1$.

**Induction step ($n \to n + 1$).** Assume $\mathcal{M}_n(w, t) \le 1$ for every $n$-GOOD $w$ and $t \ge 0$. Fix an $(n+1)$-GOOD center $x$ and $l \ge 0$, and let $S_1, \dots, S_s$ ($s \le d + 1$) be the cubes covering all $n$-BAD centers in $B_{n+1}(x)$ from Lemma 2.2(2). We bound the Case 1 (spatial exit) and Case 2 (temporal survival) contributions to $\mathcal{M}_{n+1}(x, l)$ by $1/2$ each.

*Case 1 (Spatial exit: $1 \le \tau - l \le H_{n+1}$ and $z \notin B_{n+1}(x)$).* Let $B_{n+1}^{\mathrm{in}}(x) := x + [-(R_{n+1} - R_n), R_{n+1} - R_n]^d$; every $w \in B_{n+1}^{\mathrm{in}}(x)$ satisfies $B_n(w) \subset B_{n+1}(x)$. Given any active oriented infection path $(z_t)_{t=l}^\tau$ realizing $\mathrm{Exit}_{n+1}(x, l; z, \tau)$, extract a deterministic skeleton $(x_0, l_0), (x_1, l_1), \dots, (x_m, l_m)$ starting from $(x_0, l_0) := (x, l)$ as follows. While $x_j \in B_{n+1}^{\mathrm{in}}(x)$:
- *(Type G)* If $x_j$ is $n$-GOOD, set $l_{j+1} := \min(\{t \in [l_j + 1, \min(\tau, l_j + H_n)] : z_t \notin B_n(x_j)\} \cup \{\min(\tau, l_j + H_n)\})$ and $x_{j+1} := z_{l_{j+1}}$. Because any contiguous subpath of an active path remains active (with $z_t \in A_t$ throughout), $B_n(x_j) \subset B_{n+1}(x)$, and $z_\tau \notin B_{n+1}(x)$, the $\mathcal{F}_{l_{j+1} L}$-measurable event $\mathrm{Exit}_n(x_j, l_j; x_{j+1}, l_{j+1})$ necessarily occurs (with $l_j < l_{j+1} \le \tau$).
- *(Type B)* If $x_j$ is $n$-BAD, pick a cube $S_{q_j}$ ($q_j \in \{1, \dots, s\}$) containing $x_j$, let $t_j^* := \max\{t \in [l_j, \tau - 1] : z_t \in S_{q_j} \cap B_{n+1}(x)\}$ be the last visit to $S_{q_j} \cap B_{n+1}(x)$ before $\tau$, set $y_j^* := z_{t_j^*} \in S_{q_j}$, $l_{j+1} := t_j^* + 1$, and $x_{j+1} := z_{t_j^* + 1}$. Because $t_j^*$ is the last visit to $S_{q_j} \cap B_{n+1}(x)$, the cube indices $q_j$ across all Type B steps are pairwise distinct, so the total number $b$ of Type B steps satisfies $b \le s \le d + 1$.

Stop at the first index $m$ with $x_m \notin B_{n+1}^{\mathrm{in}}(x)$. Notice that either $x_m \notin B_{n+1}(x)$ (in which case $l_m = \tau$ and $x_m = z$, since $\tau$ is the first exit from $B_{n+1}(x)$), or $x_m \in B_{n+1}(x) \setminus B_{n+1}^{\mathrm{in}}(x)$, in which case $l_m \le \tau - 1$, $\|x_m - x\|_\infty > R_{n+1} - R_n$, and on slab $I_{\tau - 1}$ a single transition $(y_{\mathrm{end}}, \tau - 1) \to (z, \tau)$ occurs from $y_{\mathrm{end}} := z_{\tau - 1} \in B_{n+1}(x)$ to $z \notin B_{n+1}(x)$. In the latter case,
$$
\|z - x\|_\infty \le \|y_{\mathrm{end}} - x\|_\infty + \|z - y_{\mathrm{end}}\|_\infty \le R_{n+1} + \|z - y_{\mathrm{end}}\|_\infty < \|x_m - x\|_\infty + R_n + \|z - y_{\mathrm{end}}\|_\infty.
$$
Now drop both the membership condition $z_t \in A_t$ and the non-return condition on Type B steps and on the final leg, retaining for each fixed deterministic tuple of skeleton indices only the **relaxed** intersection of events on the pairwise disjoint, chronologically ordered time intervals $(l_0 L, l_1 L], \dots, (l_{m-1} L, l_m L]$ (and $(l_m L, \tau L]$ if $x_m \in B_{n+1}(x)$):
- on each Type G interval $(l_j L, l_{j+1} L]$, the $\mathcal{F}_{l_{j+1} L}$-measurable active-path event $\mathrm{Exit}_n(x_j, l_j; x_{j+1}, l_{j+1})$;
- on each Type B interval $(l_j L, l_{j+1} L]$, the $\mathcal{F}_{l_{j+1} L}$-measurable single-slab Hypothesis (1) transition $(y_j^*, l_{j+1} - 1) \to (x_{j+1}, l_{j+1})$ on $I_{l_{j+1} - 1}$;
- on the final leg (when $x_m \in B_{n+1}(x)$), the $\mathcal{F}_{\tau L}$-measurable single-slab Hypothesis (1) transition $(y_{\mathrm{end}}, \tau - 1) \to (z, \tau)$ on $I_{\tau - 1}$.

Set the intermediate tilt $\widetilde{c} := c_n - 2 R_n^{-\frac{1}{2(d+1)}} = c_{n+1} + R_n^{-\frac{1}{2(d+1)}} \in (\frac{1}{2}, 1]$. Since $\|z - x\|_\infty > R_{n+1}$,
$$
e^{c_{n+1} \|z - x\|_\infty} \le e^{-R_n^{-\frac{1}{2(d+1)}} R_{n+1}}\, e^{\widetilde{c} \|z - x\|_\infty}.
$$
Fix $a \ge 0$ (Type G count), $b \in \{0, \dots, d+1\}$ (Type B count), and the positions of the $b$ Type B steps ($\binom{a+b}{b}$ choices). Bounding $e^{\widetilde{c} \|z - x\|_\infty}$ by the product of step tilts and applying the tower property of conditional expectation backwards from the final interval to $(l_0 L, l_1 L]$:
- *Final leg:* either $x_m = z$ (factor $1$) or summing over $\tau \in [l_m + 1, l + H_{n+1}]$ ($H_{n+1}$ choices), $y_{\mathrm{end}} \in B_{n+1}(x)$ ($\le (3 R_{n+1})^d$ choices), and $\Delta = z - y_{\mathrm{end}}$ ($\sum_\Delta e^{\widetilde{c} \|\Delta\|_\infty} w_{\mathrm{last}}(\Delta) \le 3^d e + 1$ by (3.2)) times $e^{\widetilde{c} R_n} \le e^{R_n}$, yielding at most
  $$
  F_{\mathrm{end}} := 1 + H_{n+1} (3 R_{n+1})^d e^{R_n} (3^d e + 1) \le 2 H_{n+1} (3 R_{n+1})^d e^{R_n} (3^d e + 1).
  $$
- *Each Type G step $j$:* given $\mathcal{F}_{l_j L}$ and $J$, by the induction hypothesis $\mathcal{M}_n(x_j, l_j) \le 1$,
  $$
  \sum_{l_{j+1} = l_j + 1}^{l_j + H_n} \sum_{x_{j+1} \in \mathbb{Z}^d} e^{\widetilde{c} \|x_{j+1} - x_j\|_\infty} \mathbb{P}\bigl(\mathrm{Exit}_n(x_j, l_j; x_{j+1}, l_{j+1}) \;\big|\; \mathcal{F}_{l_j L}, J\bigr) \le e^{-(c_n - \widetilde{c}) R_n} \mathcal{M}_n(x_j, l_j) \le e^{-2 R_n^{\alpha_d}} < \frac{1}{4},
  $$
  using $c_n - \widetilde{c} = 2 R_n^{-\frac{1}{2(d+1)}}$ and Check 6(v) of `verify.py`.
- *Each Type B step $j$:* since $x_j, y_j^* \in S_{q_j}$ have $\|y_j^* - x_j\|_\infty \le 8 R_n$, conditioning on $\mathcal{F}_{t_j^* L}$ and $J$ and summing over $q_j \in \{1, \dots, s\}$ ($\le d + 1$ choices), $t_j^* \in [l_j, l + H_{n+1} - 1]$ ($\le H_{n+1}$ choices), $y_j^* \in S_{q_j}$ ($\le (9 R_n)^d$ choices), and $\Delta = x_{j+1} - y_j^*$ gives a factor at most
  $$
  B_n := (d + 1) H_{n+1} (9 R_n)^d e^{8 R_n} (3^d e + 1).
  $$

Summing over $a \ge 0$ via $\sum_{a=0}^\infty \binom{a+b}{b} (1/4)^a = (4/3)^{b+1}$ and then over $b \in \{0, \dots, d + 1\}$ (using $B_n \ge 1$) yields
$$
\mathcal{M}_{n+1}^{\mathrm{Case\,1}}(x, l) \le e^{-R_n^{d + 1 - \frac{1}{2(d+1)}}}\, F_{\mathrm{end}}\, (d + 2) \left(\frac{4}{3}\right)^{d+2} B_n^{d+1}.
$$
Using $H_{n+1} \le 2 \exp(R_n^{d + 1/2})$, dividing $\ln(\text{pre-factor} \cdot 2)$ by $R_n^{d + 1 - \frac{1}{2(d+1)}}$ produces a sum of positive constants times strictly decreasing functions of $R_n \ge R_{\min}(d)$ (negative powers of $R_n$ and $\ln(R_n)$ times negative powers). Because `verify.py` (Check 6(v)) certifies $\ln(F_{\mathrm{end}} (d+2)(4/3)^{d+2} B_n^{d+1}) + \ln 2 < R_n^{d + 1 - \frac{1}{2(d+1)}}$ at $R_{\min}(d)$, it holds for all $R_n \ge R_{\min}(d)$, proving $\mathcal{M}_{n+1}^{\mathrm{Case\,1}}(x, l) \le 1/2$.

*Case 2 (Temporal survival: $\tau = l + H_{n+1}$ and $z \in B_{n+1}(x)$).* Partition the interval $[l, l + H_{n+1})$ into $K_{\mathrm{time}} := \lfloor H_{n+1} / (H_n + 1) \rfloor$ disjoint blocks of $H_n + 1$ consecutive slabs, $J_m := [t_m, t_m + H_n + 1)$ with $t_m = l + m (H_n + 1)$. Let $U := \bigcup_{q=1}^s S_q$, so $\lvert U \rvert \le (d + 1)(8 R_n + 1)^d \le (d + 1) 9^d R_n^d$. In block $J_m$, consider the $\mathcal{F}_{(t_m + 1 + H_n)L}$-measurable event $\mathcal{K}_m$ that:
1. On the first slab $I_{t_m}$, the blind-refresh wipe $\mathcal{W}_{U, t_m} \in \mathcal{F}_{(t_m + 1)L}$ of Hypothesis (3) occurs, clearing $A_{t_m + 1} \cap U = \emptyset$;
2. On the subsequent $H_n$ slabs $[t_m + 1, t_m + 1 + H_n)$, no $n$-GOOD center $w \in B_{n+1}(x) \setminus U$ realizes $\mathrm{Cross}_n(w, t_m + 1)$.

If $\mathcal{K}_m$ occurs, then no **active** oriented infection path $(z_s)$ can remain inside $B_{n+1}(x)$ throughout $J_m$: indeed, at time $t_m + 1$ any active path inside $B_{n+1}(x)$ satisfies $z_{t_m + 1} \in A_{t_m + 1} \cap B_{n+1}(x)$, and because $\mathcal{W}_{U, t_m}$ forces $A_{t_m + 1} \cap U = \emptyset$, we must have $w := z_{t_m + 1} \in B_{n+1}(x) \setminus U$ (which is $n$-GOOD); the active subpath $(z_s)_{s = t_m + 1}^{t_m + 1 + H_n}$ then either exits $B_n(w)$ by time $t_m + 1 + H_n$ or stays inside $B_n(w)$ through time $t_m + 1 + H_n$, realizing $\mathrm{Cross}_n(w, t_m + 1)$ and contradicting (2).

Conditioning first on $\mathcal{F}_{(t_m + 1)L}$ (with $\mathcal{W}_{U, t_m} \in \mathcal{F}_{(t_m + 1)L}$ independent of $\mathcal{F}_{t_m L}$): by (3.6) and a union bound over all $\le (3 R_{n+1})^d$ centers $w \in B_{n+1}(x) \setminus U$, (2) fails with conditional probability at most $(3 R_{n+1})^d e^{-c_n R_n} \le (3 R_{n+1})^d e^{-R_n / 2} < 1/2$ a.s. (certified at $R_{\min}(d)$ in Check 6(vi) and strictly decreasing for $R_n \ge 4 d(d+1)$). Meanwhile, by Hypothesis (3) and (3.4), $\mathbb{P}(\mathcal{W}_{U, t_m} \mid \mathcal{F}_{t_m L}, J) \ge \exp(-C_{\mathrm{wipe}}(d+1) 9^d R_n^d) \ge \exp(-\frac{1}{4} R_n^{d + 1/2})$. Hence
$$
\mathbb{P}\bigl(\mathcal{K}_m \;\big|\; \mathcal{F}_{t_m L}, J\bigr) = \mathbb{E}\!\left[\mathbf{1}_{\mathcal{W}_{U, t_m}} \mathbb{P}\!\left(\bigcap_{w \in B_{n+1}(x) \setminus U} \mathrm{Cross}_n(w, t_m + 1)^c \;\middle|\; \mathcal{F}_{(t_m + 1)L}, J\right) \;\middle|\; \mathcal{F}_{t_m L}, J\right] \ge \frac{1}{2} \exp\!\left(-\frac{1}{4} R_n^{d + 1/2}\right) =: q_{\mathrm{kill}}.
$$
By Check 6(vi), $R_n^{\alpha_d} < \frac{1}{4} R_n^{d + 1/2}$, so $H_n + 1 \le 2 \exp(\frac{1}{4} R_n^{d+1/2})$ and $K_{\mathrm{time}} \ge \frac{1}{4} \exp(\frac{3}{4} R_n^{d+1/2})$, giving $K_{\mathrm{time}} q_{\mathrm{kill}} \ge \frac{1}{8} \exp(\frac{1}{2} R_n^{d+1/2}) > 2 R_{n+1} + d \ln(3 R_{n+1}) + \ln 2$ (certified at $R_{\min}(d)$ in Check 6(vi) and strictly increasing in $R_n \ge R_{\min}(d)$). Therefore, conditioning successively across the $K_{\mathrm{time}}$ disjoint blocks $J_m$,
$$
\mathbb{P}\bigl(\exists \text{ active path staying in } B_{n+1}(x) \text{ during } [l, l + H_{n+1}] \;\big|\; \mathcal{F}_{lL}, J\bigr) \le (1 - q_{\mathrm{kill}})^{K_{\mathrm{time}}} \le e^{-K_{\mathrm{time}} q_{\mathrm{kill}}} < \frac{1}{2 (3 R_{n+1})^d} e^{-2 R_{n+1}}. \tag{3.7}
$$
Multiplying by the $(2 R_{n+1} + 1)^d \le (3 R_{n+1})^d$ choices of $z \in B_{n+1}(x)$ and by $e^{c_{n+1} R_{n+1}} \le e^{R_{n+1}}$ yields $\mathcal{M}_{n+1}^{\mathrm{Case\,2}}(x, l) \le \frac{1}{2} e^{-R_{n+1}} < \frac{1}{2}$. Combining Case 1 and Case 2 closes $\mathcal{M}_{n+1}(x, l) \le 1$. $\square$

### 3.3. Almost-sure extinction (completion of proof of Theorem 2)

*Proof of Theorem 2.* For each coarse block $k \in \mathbb{Z}^d$, since $\sum_{n=0}^\infty \mathbb{P}(k \text{ is } n\text{-BAD}) = \sum_{n=0}^\infty p_n \le \sum_{n=0}^\infty R_n^{-\beta_d} < \infty$ by Lemma 2.2(3), the first Borel--Cantelli lemma guarantees a finite index $N_k(B(J)) < \infty$ almost surely such that $k$ is $n$-GOOD for all $n \ge N_k(B(J))$. Define the quenched event $\Omega_{\mathrm{good}} := \bigcap_{k \in \mathbb{Z}^d} \{N_k(B(J)) < \infty\}$; it depends only on the defect-bond locations via $B(J)$ and satisfies $\mathbb{P}(\Omega_{\mathrm{good}}) = 1$.

Fix any $J \in \Omega_{\mathrm{good}}$, any admissible family $(A_l)_{l \ge 0}$ for $J$, and any $k \in \mathbb{Z}^d$ (by translation invariance, set $k = 0$). Fix any $n \ge N_0(B(J))$ and any integer time $T \ge H_{n+1}$. Suppose $0 \in A_T$. Applying Hypothesis (1) backwards inductively from $z_T := 0 \in A_T$ produces an **active oriented infection path** $(z_s)_{s = T - H_{n+1}}^T$ with $z_T = 0$ and $z_s \in A_s$ for all $s \in [T - H_{n+1}, T]$. Let $l := T - H_{n+1}$ and distinguish two exhaustive possibilities:
1. *The active path remains inside $B_{n+1}(0)$ for all $s \in [l, T]$.* By (3.7) (which bounds the survival of **every** active path inside $B_{n+1}(0)$ regardless of its starting block $z_l \in B_{n+1}(0)$), this has probability at most $e^{-2 R_{n+1}}$.
2. *The active path visits $\mathbb{Z}^d \setminus B_{n+1}^{\mathrm{in}}(0)$ during $[l, T - 1]$.* Let $s_1 := \max\{s \in [l, T - 1] : z_s \notin B_{n+1}^{\mathrm{in}}(0)\}$, so $z_{s_1 + 1}, \dots, z_T = 0$ all lie inside $B_{n+1}^{\mathrm{in}}(0)$.
   - *(Subcase 2a: $\|z_{s_1 + 1}\|_\infty \le \frac{1}{2} R_{n+1}$.)* Then on slab $I_{s_1}$, a light-ray jumps distance $r := \|z_{s_1} - z_{s_1 + 1}\|_\infty \ge (R_{n+1} - R_n) - \frac{1}{2} R_{n+1} \ge \frac{1}{3} R_{n+1}$. Summing over $s_1 \in [l, T - 1]$ ($H_{n+1}$ choices), $z_{s_1 + 1} \in B_{n+1}(0)$ ($\le (3 R_{n+1})^d$ choices), and $z_{s_1}$ via Lemma 2.1(2) and $(2r+1)^d \le 3^d e^{dr}$ gives probability at most
     $$
     H_{n+1} (3 R_{n+1})^d \sum_{r = \lceil R_{n+1}/3 \rceil}^\infty 3^d e^{d r - (r - 1) M} \le H_{n+1} (3 R_{n+1})^d \frac{3^d e^d}{1 - e^{-(M - d)}} e^{-(M - d)(\frac{1}{3} R_{n+1} - 1)} < e^{-R_{n+1}},
     $$
     certified in Check 6(vii) of `verify.py` (with $M \ge 20 d$).
   - *(Subcase 2b: $\|z_{s_1 + 1}\|_\infty > \frac{1}{2} R_{n+1}$.)* Starting at $(x_0, l_0) := (z_{s_1 + 1}, s_1 + 1) \in B_{n+1}^{\mathrm{in}}(0)$, every vertex $z_t$ ($t \in [s_1 + 1, T]$) lies in $B_{n+1}^{\mathrm{in}}(0)$, so every $n$-BAD vertex lies in $S_1 \cup \dots \cup S_s$ and every $n$-GOOD vertex satisfies $\mathcal{M}_n \le 1$. Run the exact Case 1 skeleton on this active path from $(x_0, s_1 + 1)$ until the first index $m$ with $\|x_m\|_\infty \le 8 R_n$. For every $j < m$, $\|x_j\|_\infty > 8 R_n$, so $0 \notin B_n(x_j)$ (every Type G step therefore necessarily exits $B_n(x_j)$ by time $T$ or survives $H_n$ steps strictly before $T$) and $0 \notin S_{q_j}$ (since $\operatorname{diam}_\infty(S_{q_j}) = 8 R_n$, every Type B last visit before $T$ satisfies $t_j^* \le T - 1$ and $l_{j+1} \le T$). Moreover, $\|x_m - x_0\|_\infty \ge \|x_0\|_\infty - \|x_m\|_\infty > \frac{1}{2} R_{n+1} - 8 R_n$, so tilting by $\widetilde{c} \in (\frac{1}{2}, 1]$ gives an exponential pre-factor $e^{-\widetilde{c} \|x_m - x_0\|_\infty} \le e^{-\frac{1}{4} R_{n+1} + 8 R_n}$. Taking a union bound over $s_1 \in [l, T - 1]$ ($H_{n+1}$ choices) and $x_0 \in B_{n+1}^{\mathrm{in}}(0)$ ($\le (3 R_{n+1})^d$ choices) yields probability at most
     $$
     H_{n+1} (3 R_{n+1})^d e^{-\frac{1}{4} R_{n+1} + 8 R_n} \cdot (d + 2)\left(\frac{4}{3}\right)^{d+2} B_n^{d+1} < e^{-\frac{1}{8} R_{n+1}},
     $$
     using the Case 1 bound of Check 6(v) together with $\frac{1}{8} R_{n+1} > R_n^{d + 1 - \frac{1}{2(d+1)}} + 8 R_n$ (certified in Check 6(vii)).

Summing the three cases, for every $n \ge N_0(B(J))$, every $T \ge H_{n+1}$, and every admissible family $(A_l)_{l \ge 0}$ for $J$,
$$
\mathbb{P}\bigl(0 \in A_T \;\big|\; J\bigr) \le e^{-2 R_{n+1}} + e^{-R_{n+1}} + e^{-\frac{1}{8} R_{n+1}} \le 3 e^{-\frac{1}{8} R_{n+1}}.
$$
Because the right-hand side depends only on $(d, L, M, \Lambda_{\mathrm{clk}}, p_{\mathrm{indep}}, B(J))$ and not on the choice of admissible family $(A_l)$, taking $\sup_{(A_l)}$ and sending $T \to \infty$ (with $n(T) \to \infty$ satisfying $H_{n(T) + 1} \le T$) proves $\lim_{T \to \infty} \sup_{(A_l)} \mathbb{P}(0 \in A_T \mid J) = 0$ for every $J \in \Omega_{\mathrm{good}}$. $\square$

---

## 4. Proofs of Theorems 2A and 2B

We first record the common deduction of uniqueness, correlation decay, and $\bar m = 0$ from almost-sure coarse-block extinction.

**Lemma 3.1 (From almost-sure coupling extinction to uniqueness and disorder in $\mathcal{S}_d(p, T)$).** Suppose that for every fixed $J$ and every pair $(\sigma, \eta) \in \Omega^2$, there is a $\mathbb{Z}^d$-translation-covariant coupling $(X_t^\sigma, X_t^\eta)_{t \ge 0}$ of the fixed-$J$ heat-bath dynamics (continuous in $(\sigma, \eta)$ for finite-speed-of-propagation local observables, so the supremum over $\Omega^2$ agrees with the supremum over a countable dense subset and is Borel measurable in $J$) such that the single-site disagreement probability
$$
\rho_t(J, x) := \sup_{\sigma, \eta \in \Omega} \mathbb{P}\bigl(X_t^\sigma(x) \neq X_t^\eta(x) \;\big|\; J\bigr) \in [0, 1]
$$
satisfies, for $\mathbb{P}_p$-almost every $J$ and every $x \in \mathbb{Z}^d$,
$$
\lim_{t \to \infty} \rho_t(J, x) = 0. \tag{4.1}
$$
Then:
1. For $\mathbb{P}_p$-almost every $J$ and every finite $\Lambda \subset \mathbb{Z}^d$, $\sup_{\sigma, \eta \in \Omega} \|P_t(\sigma, \cdot)|_\Lambda - P_t(\eta, \cdot)|_\Lambda\|_{\mathrm{TV}} \le \sum_{x \in \Lambda} \rho_t(J, x) \to 0$ as $t \to \infty$, so $(P_t)_{t \ge 0}$ has a unique stationary probability measure $\mu_J^*$.
2. Every $\nu \in \mathcal{S}_d(p, T)$ has the unique disintegration $\nu(dJ, d\sigma) = \mathbb{P}_p(dJ)\, \mu_J^*(d\sigma)$, satisfies $\lim_{\|x - y\|_1 \to \infty} \mathbb{E}_\nu[\sigma_x \sigma_y] = 0$, and obeys $\bar m = 0$ $\nu$-almost surely.

*Proof.* (1) By the coupling inequality and a union bound over $x \in \Lambda$, $\|P_t(\sigma, \cdot)|_\Lambda - P_t(\eta, \cdot)|_\Lambda\|_{\mathrm{TV}} \le \mathbb{P}(X_t^\sigma|_\Lambda \neq X_t^\eta|_\Lambda \mid J) \le \sum_{x \in \Lambda} \rho_t(J, x) \to 0$ as $t \to \infty$. As in Theorem 1(a)(3), integrating over any two stationary laws $\mu_1, \mu_2$ at fixed $J$ yields $\|\mu_1|_\Lambda - \mu_2|_\Lambda\|_{\mathrm{TV}} = 0$ for all finite $\Lambda$, hence $\mu_1 = \mu_2 = \mu_J^*$.

(2) Disintegrate $\nu(dJ, d\sigma) = \mathbb{P}_p(dJ)\, \nu_J(d\sigma)$. For any bounded measurable $g(J)$, any cylinder function $h(\sigma)$, and any rational $t > 0$, stationarity of $\nu$ with static $J$ gives $\int g(J) \nu_J(P_t h)\, d\mathbb{P}_p(J) = \int g(J) \nu_J(h)\, d\mathbb{P}_p(J)$, so $\nu_J(P_t h) = \nu_J(h)$ for $\mathbb{P}_p$-a.e. $J$. Intersecting over a countable dense set of cylinder functions $h$ and rational $t > 0$ (using Feller continuity of $P_t$) shows that $\nu_J$ is stationary for $(P_t)$ for $\mathbb{P}_p$-a.e. $J$, hence $\nu_J = \mu_J^*$ by (1).

Now let $\pi_0$ be the uniform product measure on $\Omega$. For any $x, y \in \mathbb{Z}^d$ with $R := \lfloor (\|x - y\|_1 - 1)/2 \rfloor \ge 1$ and any $t > 0$, couple initial spins $(\sigma, \eta) \sim \mu_J^* \otimes \pi_0$ using $(X_t^\sigma, X_t^\eta)$ and combine the exact finite-speed-of-propagation bound (2.13) with a union bound on $\{x, y\}$:
$$
\begin{aligned}
\bigl|\mu_J^*(\sigma_x \sigma_y)\bigr| &\le \bigl|\mathbb{E}[X_t^\sigma(x) X_t^\sigma(y) - X_t^\eta(x) X_t^\eta(y) \mid J]\bigr| + \bigl|\mathbb{E}_{\pi_0}[X_t(x) X_t(y)]\bigr| \\
&\le 2\, \mathbb{P}\bigl((X_t^\sigma(x), X_t^\sigma(y)) \neq (X_t^\eta(x), X_t^\eta(y)) \;\big|\; J\bigr) + 4\left(\frac{2 d e t}{R}\right)^R \\
&\le 2\bigl(\rho_t(J, x) + \rho_t(J, y)\bigr) + 4\left(\frac{2 d e t}{R}\right)^R.
\end{aligned}
$$
Taking expectation over $J \sim \mathbb{P}_p$ and using translation covariance of the coupling and translation invariance of $\mathbb{P}_p$ ($\mathbb{E}_{\mathbb{P}_p}[\rho_t(J, x)] = \mathbb{E}_{\mathbb{P}_p}[\rho_t(J, 0)]$) gives
$$
\bigl|\mathbb{E}_\nu[\sigma_x \sigma_y]\bigr| \le 4\, \mathbb{E}_{\mathbb{P}_p}[\rho_t(J, 0)] + 4\left(\frac{2 d e t}{R}\right)^R.
$$
By (4.1) and dominated convergence (since $0 \le \rho_t(J, 0) \le 1$), $\lim_{t \to \infty} \mathbb{E}_{\mathbb{P}_p}[\rho_t(J, 0)] = 0$. Given any $\varepsilon > 0$, choose $t > 0$ so that $4\,\mathbb{E}_{\mathbb{P}_p}[\rho_t(J, 0)] < \varepsilon / 2$, and then take $\|x - y\|_1$ large enough that $4(2 d e t / R)^R < \varepsilon / 2$. Thus $\lim_{\|x - y\|_1 \to \infty} \mathbb{E}_\nu[\sigma_x \sigma_y] = 0$. Consequently,
$$
\mathbb{E}_\nu[\bar m^2] = \lim_{n \to \infty} \frac{1}{(2n+1)^{2d}} \sum_{x, y \in [-n, n]^d} \mathbb{E}_\nu[\sigma_x \sigma_y] = 0,
$$
where the first equality follows by bounded convergence since $|(2n+1)^{-d} \sum \sigma_x| \le 1$. Hence $\bar m = 0$ $\nu$-a.s. $\square$

### 4.1. Proof of Theorem 2A (Anti-synchronized Lyapunov coupling in $d = 2$)

Fix $d = 2$ and $\beta \in (0, 20/59]$ (i.e., $T \ge 59/20 = 2.95$). Set $p_{\mathrm{indep}} := \frac{2}{1 + e^{8\beta}} = 1 - \tanh(4\beta) \in (0, 1]$. For every $J$ and every $\sigma \in \Omega$, since $|h_i(\sigma)| \le 4$, we have $\frac{1}{2} p_{\mathrm{indep}} \le p_i^+(\sigma) \le 1 - \frac{1}{2} p_{\mathrm{indep}}$, so
$$
q_i^+(\sigma) := \frac{p_i^+(\sigma) - \frac{1}{2} p_{\mathrm{indep}}}{1 - p_{\mathrm{indep}}} \in [0, 1], \qquad r_i(\sigma) := \frac{c_i(\sigma) - \frac{1}{2} p_{\mathrm{indep}}}{1 - p_{\mathrm{indep}}} \in [0, 1].
$$

**Definition of the anti-synchronized coupling.** For a fixed $J$, attach to each site $i \in \mathbb{Z}^2$ three independent Poisson processes:
1. A **shared blind-refresh** process $\mathcal{N}_i^{\mathrm{blind}}$ of rate $p_{\mathrm{indep}}$ with i.i.d. uniform marks $\xi \in \{-1, +1\}$: whenever $\mathcal{N}_i^{\mathrm{blind}}$ rings, both copies set $\sigma_i \leftarrow \xi$ and $\eta_i \leftarrow \xi$.
2. Two **residual** processes $\mathcal{N}_i^{\mathrm{res}, 1}$ and $\mathcal{N}_i^{\mathrm{res}, 2}$, each of rate $1 - p_{\mathrm{indep}}$, with i.i.d. $\mathrm{Uniform}(0, 1)$ marks $U$:
   - When $\sigma_i = \eta_i$ (site $i$ agrees), both copies listen to $\mathcal{N}_i^{\mathrm{res}, 1}$ (ignoring $\mathcal{N}_i^{\mathrm{res}, 2}$): $\sigma_i \leftarrow +1$ if $U \le q_i^+(\sigma)$ (else $-1$), and $\eta_i \leftarrow +1$ if $U \le q_i^+(\eta)$ (else $-1$).
   - When $\sigma_i \neq \eta_i$ (site $i$ disagrees), copy $\sigma$ listens to $\mathcal{N}_i^{\mathrm{res}, 1}$ (flipping $\sigma_i$ to $-\sigma_i$ if $U \le r_i(\sigma)$) and copy $\eta$ listens independently to $\mathcal{N}_i^{\mathrm{res}, 2}$ (flipping $\eta_i$ to $-\eta_i$ if $U \le r_i(\eta)$).

The total clock rate at each site is $\Lambda_{\mathrm{clk}} := p_{\mathrm{indep}} + 2(1 - p_{\mathrm{indep}}) = 2 - p_{\mathrm{indep}} \le 2$, so the coupled process $(\sigma_t, \eta_t)_{t \ge 0}$ is uniquely well defined on $\mathbb{Z}^2$ by Harris graphical percolation, and each marginal $(\sigma_t)$ and $(\eta_t)$ has the exact heat-bath transition rates $\frac{1}{2} p_{\mathrm{indep}} + (1 - p_{\mathrm{indep}}) q_i^+(\cdot) = p_i^+(\cdot)$.

Let $\Delta_t := \{i \in \mathbb{Z}^2 : \sigma_t(i) \neq \eta_t(i)\}$ be the disagreement set. From the coupling definition:
- *(Infection rate at $j \notin \Delta$)* A blind refresh keeps $\sigma_j = \eta_j$. A ring of $\mathcal{N}_j^{\mathrm{res}, 1}$ creates a disagreement iff $U$ falls between $q_j^+(\sigma)$ and $q_j^+(\eta)$, occurring at rate
  $$
  r_{\mathrm{inf}}(j) = (1 - p_{\mathrm{indep}})\bigl|q_j^+(\sigma) - q_j^+(\eta)\bigr| = \bigl|p_j^+(\sigma) - p_j^+(\eta)\bigr| = \frac{1}{2}\Bigl|\tanh\bigl(\beta(h_j^{\mathrm{ext}} + h_j^{\mathrm{int}})\bigr) - \tanh\bigl(\beta(h_j^{\mathrm{ext}} - h_j^{\mathrm{int}})\bigr)\Bigr|, \tag{4.2}
  $$
  where $h_j^{\mathrm{ext}} := \sum_{i \sim j, i \notin \Delta} J_{ji} \sigma_i$ and $h_j^{\mathrm{int}} := \sum_{i \sim j, i \in \Delta} J_{ji} \sigma_i$.
- *(Healing rate at $i \in \Delta$)* Because $\mathcal{N}_i^{\mathrm{blind}}$, $\mathcal{N}_i^{\mathrm{res}, 1}$, and $\mathcal{N}_i^{\mathrm{res}, 2}$ are independent, their jump times are a.s. disjoint, so the total rate at which $i$ exits $\Delta$ is
  $$
  r_{\mathrm{heal}}(i) = p_{\mathrm{indep}} + (1 - p_{\mathrm{indep}}) r_i(\sigma) + (1 - p_{\mathrm{indep}}) r_i(\eta) = c_i(\sigma) + c_i(\eta).
  $$
  Writing $a_i := \sum_{j \sim i, j \in \Delta} \sigma_i J_{ij} \sigma_j$ and $x_i := \sum_{j \sim i, j \notin \Delta} \sigma_i J_{ij} \sigma_j$, since $\eta_i = -\sigma_i$ on $\Delta$ and $\eta_j = +\sigma_j$ outside $\Delta$, we have $\sigma_i h_i(\sigma) = a_i + x_i$ and $\eta_i h_i(\eta) = a_i - x_i$, whence
  $$
  r_{\mathrm{heal}}(i) = \frac{1}{1 + e^{2\beta(a_i + x_i)}} + \frac{1}{1 + e^{2\beta(a_i - x_i)}}. \tag{4.3}
  $$

**Lemma 3.2 (One-way satisfaction identity and finite-box Lyapunov contraction).** Let $V \subset \mathbb{Z}^2$ be any finite box such that every bond touching $V$ is one-way ($J_{ij} + J_{ji} = 0$). Evolve the anti-synchronized coupling $(\sigma_t^V, \eta_t^V)$ inside $V$ with identical frozen exterior spins ($\sigma_j^V = \eta_j^V$ for all $j \notin V$), and define the Lyapunov functional
$$
\Phi(\Delta) := \lvert \Delta \rvert + \lambda P(\Delta), \qquad \lambda := \frac{3}{25}, \qquad P(\Delta) := \bigl|\{\{i, j\} \in E(\mathbb{Z}^2) : i \in \Delta,\, j \notin \Delta\}\bigr|. \tag{4.4}
$$
Then for every $\beta \in [0, 20/59]$ and every $t \ge 0$,
$$
\mathbb{E}\bigl[\Phi(\Delta_t^V)\bigr] \le e^{-\frac{7}{1000} t}\, \Phi(\Delta_0^V). \tag{4.5}
$$

*Proof.* For any $\Delta \subset V$, every edge $\{i, j\} \subset \Delta$ is one-way, so $J_{ij} + J_{ji} = 0$ and hence
$$
\sum_{i \in \Delta} a_i = \sum_{\substack{\{i, j\} \subset \Delta \\ i \sim j}} \sigma_i \sigma_j (J_{ij} + J_{ji}) = 0. \tag{4.6}
$$
For $i \in \Delta$, let $d_{\mathrm{in}}(i) := \lvert N(i) \cap \Delta \rvert$ and $d_{\mathrm{out}}(i) := 4 - d_{\mathrm{in}}(i)$, so $\Phi(\Delta) = \sum_{i \in \Delta}(1 + \lambda d_{\mathrm{out}}(i))$. When $i \in \Delta$ heals, $\Phi$ changes by $-1 + \lambda(d_{\mathrm{in}}(i) - d_{\mathrm{out}}(i))$. When $j \in V \setminus \Delta$ with $k(j) := \lvert N(j) \cap \Delta \rvert \ge 1$ becomes infected, $\Phi$ changes by $1 + \lambda(4 - 2 k(j)) > 0$ (sites $j \notin V$ are frozen identically and cannot become infected). Distributing $j$'s infection term equally across its $k(j)$ boundary edges $\{i, j\}$ ($i \in \Delta$), each boundary edge receives at most
$$
R_{\mathrm{edge}}(\beta) := \max_{k \in \{1, 2, 3, 4\}} \max_{\substack{h_e \in \{-(4-k), \dots, 4-k\} \\ h_i \in \{-k, \dots, k\}}} \frac{1}{2 k}\Bigl|\tanh\bigl(\beta(h_e + h_i)\bigr) - \tanh\bigl(\beta(h_e - h_i)\bigr)\Bigr|\,\bigl(1 + \lambda(4 - 2k)\bigr).
$$
Adding $\mu(\beta) \sum_{i \in \Delta} a_i = 0$ with Lagrange multiplier $\mu(\beta) := -\frac{7}{10}\beta$ to the generator action $\mathcal{L}_{\mathrm{coup}}^V \Phi(\Delta)$ gives
$$
\mathcal{L}_{\mathrm{coup}}^V \Phi(\Delta) \le \sum_{i \in \Delta} \Bigl[r_{\mathrm{heal}}(i)\bigl(-1 + \lambda(d_{\mathrm{in}}(i) - d_{\mathrm{out}}(i))\bigr) + \mu(\beta) a_i + d_{\mathrm{out}}(i) R_{\mathrm{edge}}(\beta)\Bigr].
$$
Covering $\beta \in [0, 20/59]$ by $80$ subintervals in `python-flint` `arb` interval arithmetic, `verify.py` (Check 5) certifies both (4.6) and that for every $(d_{\mathrm{in}}, a, x)$ and every candidate term in $R_{\mathrm{edge}}(\beta)$,
$$
\frac{r_{\mathrm{heal}}(i)\bigl(-1 + \lambda(d_{\mathrm{in}} - d_{\mathrm{out}})\bigr) + \mu(\beta) a + d_{\mathrm{out}} R_{\mathrm{edge}}(\beta)}{1 + \lambda d_{\mathrm{out}}} < -\frac{7}{1000}.
$$
Hence $\mathcal{L}_{\mathrm{coup}}^V \Phi(\Delta) \le -\frac{7}{1000} \Phi(\Delta)$ for every $\Delta \subset V$, and Grönwall's inequality on the finite state space $\{-1, +1\}^V \times \{-1, +1\}^V$ yields (4.5). $\square$

*Proof of Theorem 2A.* Fix $\beta \in (0, 20/59]$ and treat **two-way** bonds as quenched defects (independent probability $q := 1 - p$). Fix any initial pair $(\sigma_0, \eta_0) \in \Omega^2$ and evolve $(\sigma_t, \eta_t)$ under the anti-synchronized coupling ($\Lambda_{\mathrm{clk}} = 2 - p_{\mathrm{indep}} \le 2$). Choose $L \ge 1$ sufficiently large and set $M := \max(40, \lceil 200 L \rceil + 2)$ so that
$$
\delta_0 := \frac{37}{25} (3 M)^2 e^{-\frac{7}{1000} L} + e^{-M} \le \frac{1}{72 e^2}
$$
(possible because $M = O(L)$ grows linearly while $e^{-7L/1000}$ and $e^{-M}$ decay exponentially in $L$). Set $A_l := \{k \in \mathbb{Z}^2 : \Delta_{lL} \cap B_k \neq \emptyset\}$.

Verify the three hypotheses of Theorem 2:
1. *(Oriented domination)* Suppose $v \in A_{l+1}$. If no $u \in A_l$ has $\|u - v\|_\infty \le 1$, then $\Delta_{lL} \cap \widetilde{B}_v = \emptyset$, so a microscopic causal chain must connect some $B_u$ ($u \in A_l, \|u - v\|_\infty \ge 2$) to $B_v$ during $I_l$. Otherwise, some $u \in A_l$ satisfies $\|u - v\|_\infty \le 1$. If $v \notin B(J)$, define $\mathcal{E}_{v, l}^{\mathrm{fail}}$ as the event that either (a) a microscopic causal chain connects $\mathbb{Z}^2 \setminus \widetilde{B}_v^\circ$ to $B_v$ during $I_l$, or (b) the finite-box coupled dynamics $(\sigma_t^{\widetilde{B}_v}, \eta_t^{\widetilde{B}_v})$ started from $(\sigma_{lL}, \eta_{lL})$ on $\widetilde{B}_v$ (with identical frozen exterior spins) still has a disagreement inside $B_v$ at time $(l+1)L$. Whenever $\mathcal{E}_{v, l}^{\mathrm{fail}}$ does not occur, every updated site along any causal path to $B_v$ lies in $\widetilde{B}_v^\circ$ (so all its neighbors lie in $\widetilde{B}_v$), making $(\sigma_{(l+1)L}, \eta_{(l+1)L})|_{B_v} = (\sigma_{(l+1)L}^{\widetilde{B}_v}, \eta_{(l+1)L}^{\widetilde{B}_v})|_{B_v}$, hence $\Delta_{(l+1)L} \cap B_v = \emptyset$, so $v \notin A_{l+1}$.
2. *(White-block damping)* For $v \notin B(J)$, all bonds touching $\widetilde{B}_v$ are one-way (for any choice of their orientations). By Lemma 2.1(3) (probability $\le e^{-M}$ for (a)) and Lemma 3.2 with Markov's inequality (using $\Phi(\Delta) \ge \lvert \Delta \rvert \ge \mathbf{1}_{\{\Delta \neq \emptyset\}}$ and $\Phi(\Delta_{lL} \cap \widetilde{B}_v) \le (1 + 4\lambda)(3M)^2 = \frac{37}{25}(3M)^2$),
   $$
   \mathbb{P}\bigl(\mathcal{E}_{v, l}^{\mathrm{fail}} \;\big|\; \mathcal{F}_{lL}, J\bigr) \le \frac{37}{25}(3M)^2 e^{-\frac{7}{1000} L} + e^{-M} = \delta_0 \le \frac{1}{72 e^2}.
   $$
3. *(One-step blind-refresh wipe)* For any finite $U \subset \mathbb{Z}^2$, define $\mathcal{W}_{U, l}$ to be the event that at every microscopic site $i \in \bigcup_{u \in U} B_u$, during $I_l$ the shared blind clock $\mathcal{N}_i^{\mathrm{blind}}$ rings at least once and both residual clocks $\mathcal{N}_i^{\mathrm{res}, 1}, \mathcal{N}_i^{\mathrm{res}, 2}$ ring zero times. On $\mathcal{W}_{U, l}$, $\sigma_{(l+1)L}(i) = \eta_{(l+1)L}(i)$ for all $i \in \bigcup_{u \in U} B_u$, so $A_{l+1} \cap U = \emptyset$. By site independence and $L \ge 1$,
   $$
   \mathbb{P}(\mathcal{W}_{U, l}) = \Bigl((1 - e^{-p_{\mathrm{indep}} L}) e^{-2(1 - p_{\mathrm{indep}}) L}\Bigr)^{M^2 \lvert U \rvert} \ge \Bigl((1 - e^{-p_{\mathrm{indep}}}) e^{-\Lambda_{\mathrm{clk}} L}\Bigr)^{M^2 \lvert U \rvert} = \exp(-C_{\mathrm{wipe}} \lvert U \rvert).
   $$

Thus for every initial pair $(\sigma_0, \eta_0) \in \Omega^2$, the process $(A_l)_{l \ge 0}$ is admissible for $J$ (with uniform parameters $\delta_0, p_{\mathrm{indep}}$ independent of $(\sigma_0, \eta_0)$). Applying Theorem 2 gives $q_0 = 1 - p_*(T) > 0$ such that for all $p \in (p_*(T), 1]$, for every $J \in \Omega_{\mathrm{good}}$ ($\mathbb{P}_p(\Omega_{\mathrm{good}}) = 1$) and every $k \in \mathbb{Z}^2$, $\sup_{\sigma_0, \eta_0 \in \Omega} \mathbb{P}(\Delta_{t L} \cap B_k \neq \emptyset \mid J) \to 0$ as $t \to \infty$. The anti-synchronized coupling is $\mathbb{Z}^2$-translation-covariant and continuous in $(\sigma_0, \eta_0)$ by finite speed of propagation. For any $x \in B_k$ and any $s \ge L$, write $t := \lfloor s / L \rfloor$ and $\theta := s - t L \in [0, L)$; conditioning on the coupled state $(\sigma_\theta, \eta_\theta)$ at time $\theta$ and applying the Markov property over $[\theta, \theta + t L]$ yields
$$
\rho_s(J, x) = \sup_{\sigma_0, \eta_0 \in \Omega} \mathbb{P}\bigl(X_s^{\sigma_0}(x) \neq X_s^{\eta_0}(x) \;\big|\; J\bigr) \le \sup_{\sigma', \eta' \in \Omega} \mathbb{P}\bigl(\Delta_{t L}(\sigma', \eta') \cap B_k \neq \emptyset \;\big|\; J\bigr) \longrightarrow 0 \qquad (s \to \infty).
$$
Thus condition (4.1) holds, and Lemma 3.1 completes the proof of Theorem 2A. $\square$

*Remark (Elementary gauge-symmetry and SAW bound for $p > 2/3$ in $d = 2$).* Independently of Theorem 2A, for any $p \in (2/3, 1]$ and any $T > 0$ in $d = 2$, the cluster of two-way bonds containing the origin is almost surely finite by the elementary self-avoiding-walk bound $\mathbb{P}_p(\text{two-way path of length } \ell \text{ from } 0) \le 4 \cdot 3^{\ell - 1} (1 - p)^\ell$ (which decays exponentially when $3(1 - p) < 1$, i.e., $p > 2/3$; Check 6a of `verify.py`). On any realization $J$, flipping all spins in a finite two-way connected component $C$ together with negating the orientations of all one-way bonds crossing $\partial C$ is a measure-preserving involution of $\mathbb{P}_p$ that conjugates the fixed-$J$ heat-bath generator identically. Thus, **conditioned on uniqueness** of $\mu_J^*$ for $\mathbb{P}_p$-a.e. $J$, disorder-averaged correlations vanish between sites in different two-way clusters (as noted via $p_c^{\mathrm{bond}}(\mathbb{Z}^2) = 1/2$ in the End Matter of [GJL26]). Theorems 1, 2A, and 2B establish **unconditional** uniqueness of $\mu_J^*$ for $\mathbb{P}_p$-a.e. $J$ (hence disorder over all $\nu \in \mathcal{S}_d(p, T)$ without any uniqueness hypothesis).

### 4.2. Proof of Theorem 2B (All $T > T_c(\mathbb{Z}^d)$ via Lubetzky--Sly Lemma 2.1 + Theorem 2)

Fix $d \in \{1, 2, 3\}$ and $T > T_c(\mathbb{Z}^d)$, so $\beta = 1/T < \beta_c(d)$. Consider the standard monotone graphical representation of the infinite-volume heat-bath dynamics for fixed $J$ (cf. [LS16, Section 2.2]): each site $i \in \mathbb{Z}^d$ has an independent rate-$1$ Poisson clock ($\Lambda_{\mathrm{clk}} = 1$) carrying i.i.d. marks $U \sim \mathrm{Uniform}(0, 1)$, and at an update $(i, U, t)$,
$$
\sigma_i(t) \leftarrow \begin{cases} -1 & \text{if } U \le \frac{1}{2}\bigl(1 - \tanh(\beta h_i(\sigma(t^-)))\bigr), \\ +1 & \text{otherwise.} \end{cases}
$$
This simultaneously couples the trajectories $(X_t^\sigma)_{t \ge 0}$ for all initial configurations $\sigma \in \Omega$. Set $\theta := 1 - \tanh(2 d \beta) \in (0, 1]$. Because $|h_i(\sigma)| \le 2 d$ for every $J$ and $\sigma$, whenever $U \le \theta/2$ (forcing $-1$) or $U > 1 - \theta/2$ (forcing $+1$) the update is **oblivious** (independent of all neighboring spins); oblivious updates occur at rate $p_{\mathrm{indep}} := \theta > 0$ at every site $i \in \mathbb{Z}^d$, regardless of $J$.

For a pure ferromagnetic Ising model on the torus $\Lambda_n := (\mathbb{Z}/n\mathbb{Z})^d$ at $\beta < \beta_c(d)$ with the exact same heat-bath rule, **Lemma 2.1 (Eq. (2.5)) of Lubetzky and Sly [LS16]** guarantees a constant $c_{\beta, d} > 0$, independent of $n$, such that for every vertex $i \in \Lambda_n$ and every $L > 0$,
$$
\mathbb{P}\bigl(F_{\mathrm{sup}}^{\mathrm{Ising}, \Lambda_n}(i, 0, L) \neq \emptyset\bigr) \le 2 e^{-c_{\beta, d} L}, \tag{4.7}
$$
where $F_{\mathrm{sup}}^{\mathrm{Ising}, \Lambda_n}(i, 0, L)$ is the minimal subset of $\Lambda_n$ at time $0$ determining the spin at $i$ at time $L$ given the updates in $(0, L]$; in particular, $F_{\mathrm{sup}}^{\mathrm{Ising}, \Lambda_n}(i, 0, L) = \emptyset$ implies that the spin at $i$ at time $L$ is constant over all initial states on $\Lambda_n$.

*Proof of Theorem 2B.* Treat **one-way** bonds as quenched defects (independent probability $q := p$). Choose $L \ge 1$ large enough and set $M := \max(20 d, \lceil 50 d L \rceil + 2)$ so that
$$
\delta_0 := 2 M^d e^{-c_{\beta, d} L} + e^{-M} \le \frac{1}{8 \cdot 3^d e^2}
$$
(again possible because $M = O(L)$ grows linearly in $L$). Define $A_l \subset \mathbb{Z}^d$ as the set of coarse blocks $k$ containing at least one site $i \in B_k$ for which $\sigma \mapsto X_{lL}^\sigma(i)$ is not constant over $\sigma \in \Omega$.

Verify the three hypotheses of Theorem 2:
1. *(Oriented domination)* If $v \in A_{l+1}$ and no $u \in A_l$ has $\|u - v\|_\infty \le 1$, then at time $lL$ every site in $\widetilde{B}_v$ is constant across all initial states $\sigma \in \Omega$, so a discrepancy in $B_v$ at time $(l+1)L$ requires a microscopic causal chain from some $B_u$ ($u \in A_l, \|u - v\|_\infty \ge 2$) to $B_v$ during $I_l$. If $v \notin B(J)$, all bonds touching $\widetilde{B}_v$ are pure two-way $(+1, +1)$. Let $(a)$ be the event that a microscopic causal chain connects $\mathbb{Z}^d \setminus \widetilde{B}_v^\circ$ to $B_v$ during $I_l$, and let $(b)$ be the event that the finite-box pure ferromagnetic heat-bath evolution on $\widetilde{B}_v^\circ$ during $I_l$ (driven by the $\mathbb{Z}^d$-clocks and marks $(U)$ inside $\widetilde{B}_v^\circ \times I_l$, with frozen boundary spins on $\widetilde{B}_v \setminus \widetilde{B}_v^\circ$) yields a configuration on $B_v$ at time $(l+1)L$ that is not constant over all choices of initial spins on $\widetilde{B}_v^\circ$ and boundary spins on $\widetilde{B}_v \setminus \widetilde{B}_v^\circ$. Set $\mathcal{E}_{v, l}^{\mathrm{fail}} := (a) \cup ((a)^c \cap (b))$. Both $(a)$ and $(b)$ depend solely on the $\mathbb{Z}^d$-clocks and marks $(U)$ inside $\widetilde{B}_v^\circ \times I_l$, so $\mathcal{E}_{v, l}^{\mathrm{fail}} \in \mathcal{F}_{(l+1)L}$ for the un-augmented natural filtration $(\mathcal{F}_t)$ and is independent of $\mathcal{F}_{lL}$. Whenever $\mathcal{E}_{v, l}^{\mathrm{fail}}$ does not occur, $(a)^c$ ensures that no site outside $\widetilde{B}_v^\circ$ influences $B_v$ during $I_l$ (so $X_{(l+1)L}^\sigma|_{B_v}$ coincides with the finite-box evolution on $\widetilde{B}_v^\circ$ started from $X_{lL}^\sigma|_{\widetilde{B}_v}$), and $(b)^c$ then makes $X_{(l+1)L}^\sigma|_{B_v}$ constant over all $\sigma \in \Omega$; hence $v \notin A_{l+1}$.
2. *(White-block damping)* To bound $\mathbb{P}((a)^c \cap (b))$, embed $\widetilde{B}_v$ isometrically into the torus $\Lambda_n := (\mathbb{Z}/n\mathbb{Z})^d$ with $n := 10 M$ (since $3M - 1 < 10 M - 1$, there is no wrap-around), copying the clocks and marks $(U)$ inside $\widetilde{B}_v^\circ \times I_l$ identically onto $\Lambda_n$ and supplying arbitrary independent clocks on $\Lambda_n \setminus \widetilde{B}_v^\circ$. On $(a)^c$, every causal path reaching $B_v$ in $\Lambda_n$ during $I_l$ stays inside $\widetilde{B}_v^\circ$ (never reading spins outside $\widetilde{B}_v^\circ$), so the finite-box evolution on $\widetilde{B}_v^\circ$ and the torus evolution on $\Lambda_n$ coincide identically on $B_v$ as functions of the time-$lL$ spins, giving $(a)^c \cap (b) \subset \{\exists i \in B_v : F_{\mathrm{sup}}^{\mathrm{Ising}, \Lambda_n}(i, lL, (l+1)L) \neq \emptyset\}$. By Lemma 2.1(3) (probability $\le e^{-M}$ for $(a)$) and a union bound over $i \in B_v$ using (4.7) (probability $\le 2 M^d e^{-c_{\beta, d} L}$), we obtain $\mathbb{P}(\mathcal{E}_{v, l}^{\mathrm{fail}} \mid \mathcal{F}_{lL}, J) \le 2 M^d e^{-c_{\beta, d} L} + e^{-M} = \delta_0 \le (8 \cdot 3^d e^2)^{-1}$.
3. *(One-step blind-refresh wipe)* For any finite $U \subset \mathbb{Z}^d$, let $\mathcal{W}_{U, l}$ be the event that during $I_l$, every microscopic site $i \in \bigcup_{u \in U} B_u$ receives at least one oblivious update ($U \le \theta/2$ or $U > 1 - \theta/2$, rate $\theta$) and zero non-oblivious updates (rate $1 - \theta$). On $\mathcal{W}_{U, l}$, $X_{(l+1)L}^\sigma(i)$ is independent of $\sigma$ for all $i \in \bigcup_{u \in U} B_u$, so $A_{l+1} \cap U = \emptyset$. By site independence and $L \ge 1$,
   $$
   \mathbb{P}(\mathcal{W}_{U, l}) = \bigl((1 - e^{-\theta L}) e^{-(1 - \theta) L}\bigr)^{M^d \lvert U \rvert} \ge \bigl((1 - e^{-\theta}) e^{-L}\bigr)^{M^d \lvert U \rvert} = \exp(-C_{\mathrm{wipe}} \lvert U \rvert).
   $$

Thus $(A_l)_{l \ge 0}$ is admissible for $J$; Theorem 2 therefore yields $p_1(d, T) := q_0 > 0$ such that for all $p \in (0, p_1(d, T))$, for every $J \in \Omega_{\mathrm{good}}$ ($\mathbb{P}_p(\Omega_{\mathrm{good}}) = 1$) and every $k \in \mathbb{Z}^d$, $\mathbb{P}(k \in A_t \mid J) \to 0$ as $t \to \infty$. The monotone graphical coupling is $\mathbb{Z}^d$-translation-covariant and continuous in $(\sigma, \eta)$. For any $x \in B_k$ and any $s \ge L$, writing $t := \lfloor s / L \rfloor$ and conditioning on the state at time $\theta := s - tL \in [0, L)$, the coupling over $[\theta, \theta + tL]$ satisfies
$$
\rho_s(J, x) = \sup_{\sigma, \eta \in \Omega} \mathbb{P}\bigl(X_s^\sigma(x) \neq X_s^\eta(x) \;\big|\; J\bigr) \le \mathbb{P}\bigl(k \in A_t \;\big|\; J\bigr) \longrightarrow 0 \qquad (s \to \infty).
$$
Thus (4.1) holds, and Lemma 3.1 concludes the proof of Theorem 2B. $\square$

---

## 5. Proof of Theorem 3 (Monotone and Reversible RFIM Lower-Bound Obstruction)

*Proof of Theorem 3(a).* Let $\tilde{h}_i : \Omega \to \mathbb{R}$ (independent of coordinate $i$) be monotone and satisfy $\tilde{h}_i(\eta) \le h_i(\sigma)$ for all $\eta \le \sigma$. For any fixed $\eta \in \Omega$, define $\sigma^* \in \Omega$ by $\sigma_j^* := \eta_j$ if $J_{ij} = +1$ and $\sigma_j^* := +1$ if $J_{ij} = -1$. Then $\sigma^* \ge \eta$, and for every $\sigma \ge \eta$,
$$
h_i(\sigma) = \sum_{j \sim i:\, J_{ij} = +1} \sigma_j - \sum_{j \sim i:\, J_{ij} = -1} \sigma_j \ge \sum_{j \sim i:\, J_{ij} = +1} \eta_j - \sum_{j \sim i:\, J_{ij} = -1} 1 = h_i(\sigma^*) = h_i^*(\eta).
$$
Thus $\tilde{h}_i(\eta) \le \inf_{\sigma \ge \eta} h_i(\sigma) = h_i^*(\eta)$. Clearly $h_i^*$ is monotone (all spin coefficients are $+1$ or $0$) and satisfies $h_i^*(\eta) \le h_i(\sigma)$ for all $\eta \le \sigma$. Since each of the $2d$ incident directed couplings $J_{ij}$ equals $-1$ with probability $p/2$, $\mathbb{E}_p[-b_i^-(J)] = -2d \cdot (p/2) = -d p < 0$. The exact envelope identity is additionally confirmed across all $256$ local $(J, \eta)$ pairs in $d = 2$ in `verify.py` (Check 7). $\square$

*Proof of Theorem 3(b).* Let $\tilde{h}_i(\eta) = \sum_{j \sim i} \tilde{J}_{ij} \eta_j + \tilde{h}_i^{\mathrm{ext}}$ with Borel-measurable, translation-covariant $\tilde{J}_{ij} = \tilde{J}_{ji} \in [0, J_{\max}]$ and $\tilde{h}_i^{\mathrm{ext}}$ satisfying $\mathbb{E}_p[|\tilde{h}_0^{\mathrm{ext}}|] < \infty$.

**Part 1 (External field bound).** By Part (a), for every $i \in \mathbb{Z}^d$ and every $\eta \in \Omega$,
$$
\sum_{j \sim i} \bigl(\tilde{J}_{ij} - \mathbf{1}_{\{J_{ij} = +1\}}\bigr) \eta_j + \tilde{h}_i^{\mathrm{ext}} + b_i^-(J) \le 0.
$$
Choosing $\eta_j := \operatorname{sgn}(\tilde{J}_{ij} - \mathbf{1}_{\{J_{ij} = +1\}})$ (arbitrary $\pm 1$ if $0$) maximizes the left-hand side and gives
$$
\tilde{h}_i^{\mathrm{ext}} \le -b_i^-(J) - \sum_{j \sim i} \bigl|\mathbf{1}_{\{J_{ij} = +1\}} - \tilde{J}_{ij}\bigr| \le 0. \tag{5.1}
$$
For any one-way bond $e = \{i, j\}$ (say $J_{ij} = +1, J_{ji} = -1$), since $\tilde{J}_{ij} = \tilde{J}_{ji} \ge 0$, the triangle inequality gives
$$
\bigl|\mathbf{1}_{\{J_{ij} = +1\}} - \tilde{J}_{ij}\bigr| + \bigl|\mathbf{1}_{\{J_{ji} = +1\}} - \tilde{J}_{ji}\bigr| = |1 - \tilde{J}_{ij}| + |\tilde{J}_{ij}| \ge 1
$$
(checked in `verify.py` Check 7b), and the bond also contributes $+1$ to $b_i^-(J) + b_j^-(J)$. Hence each one-way bond contributes at most $-2$ to $\tilde{h}_i^{\mathrm{ext}} + \tilde{h}_j^{\mathrm{ext}}$. By translation covariance, taking expectations over $J \sim \mathbb{P}_p$ yields $\mathbb{E}_p[\tilde{h}_0^{\mathrm{ext}}] \le -2 d p < 0$.

**Part 2 (Strict negativity of the plus-boundary magnetization).** Change variables to $\tau_i := -\eta_i$ and set $g_i := -\tilde{h}_i^{\mathrm{ext}} \ge 0$ (so $\mathbb{E}_p[g_0] \ge 2 d p > 0$). For $\lambda \in [0, 2]$ and $\Lambda_n := [-n, n]^d$, consider the finite-volume ferromagnetic Ising Hamiltonians with boundary condition $\mathrm{bc} \in \{+, \mathrm{free}, -\}$ (in $\tau$-variables, so $\mathrm{bc} = -$ in $\tau$ corresponds to plus boundary condition in $\eta$):
$$
H_{\Lambda_n, \lambda}^{\mathrm{bc}}(\tau) := -\sum_{\{i, j\} \subset \Lambda_n} \tilde{J}_{ij} \tau_i \tau_j - \sum_{i \in \Lambda_n, j \notin \Lambda_n} \tilde{J}_{ij} \tau_i \tau_j^{\mathrm{bc}} - \lambda \sum_{i \in \Lambda_n} g_i \tau_i,
$$
where $\tau_j^{\pm} \equiv \pm 1$ and $\tau_j^{\mathrm{free}} \equiv 0$. Write $Z_{\Lambda_n}^{\mathrm{bc}}(\lambda) := \sum_{\tau \in \{-1, +1\}^{\Lambda_n}} e^{-\beta H_{\Lambda_n, \lambda}^{\mathrm{bc}}(\tau)}$ and $\langle \cdot \rangle_{\Lambda_n, \lambda}^{\mathrm{bc}}$ for the associated Gibbs expectation. Because $\tilde{J}_{ij} \ge 0$, single-site heat-bath dynamics is monotone in spins, boundary conditions, and external fields (coupling via identical Poisson clocks and uniform marks preserves $\tau_t \le \tau'_t$ and passes to stationary Gibbs measures as $t \to \infty$), giving the standard FKG stochastic ordering $\mu_{\Lambda_n, \lambda}^- \preceq_{\mathrm{st}} \mu_{\Lambda_n, \lambda}^{\mathrm{free}} \preceq_{\mathrm{st}} \mu_{\Lambda_n, \lambda}^+$ as well as the monotonic infinite-volume limits $\mu_{\Lambda_n, \lambda}^+ \downarrow \mu_{J, \lambda}^+$ and $\mu_{\Lambda_n, \lambda}^- \uparrow \mu_{J, \lambda}^-$ (and $\langle \tau_i \rangle_{\Lambda_n, \lambda}^- \le \langle \tau_i \rangle_{J, \lambda}^- \le \langle \tau_i \rangle_{J, \lambda}^+ \le \langle \tau_i \rangle_{\Lambda_n, \lambda}^+$ for every $i \in \Lambda_n$).

*Step 1 (Averaged free energy and convexity sandwich).* Define $\bar{f}_n^{\mathrm{bc}}(\lambda) := \frac{1}{\beta \lvert \Lambda_n \rvert} \mathbb{E}_p[\ln Z_{\Lambda_n}^{\mathrm{bc}}(\lambda)]$, where $\Lambda_n = [-n, n]^d$ has side length $L_n := 2n + 1$. For any $m > n \ge 1$, tile $\Lambda_m$ by $k^d$ disjoint translates of $\Lambda_n$ with $k := \lfloor L_m / L_n \rfloor$, leaving a boundary remainder of $L_m^d - (k L_n)^d \le d L_n L_m^{d-1}$ sites. Deleting all bonds connecting distinct sub-cubes or touching remainder sites changes $\mathbb{E}_p[\ln Z_{\Lambda_m}^{\mathrm{free}}(\lambda)]$ by at most $C_0(k^d L_n^{d-1} + L_n L_m^{d-1})$ (using $\mathbb{E}_p[g_0] < \infty$ and $\tilde{J}_{ij} \le J_{\max}$), so $|\bar{f}_m^{\mathrm{free}}(\lambda) - \bar{f}_n^{\mathrm{free}}(\lambda)| \le C_1 (L_n^{-1} + L_n / L_m)$. Taking $\limsup_{m \to \infty}$ and then $n \to \infty$ shows that $\bar{f}_n^{\mathrm{free}}(\lambda)$ converges to a finite convex limit $\bar{f}(\lambda)$ on $[0, 2]$. Since $|\ln Z_{\Lambda_n}^{\pm}(\lambda) - \ln Z_{\Lambda_n}^{\mathrm{free}}(\lambda)| \le \beta J_{\max} |\partial \Lambda_n|$, all three sequences $\bar{f}_n^+, \bar{f}_n^{\mathrm{free}}, \bar{f}_n^-$ converge to the same convex function $\bar{f}(\lambda)$. Differentiating gives $(\bar{f}_n^{\mathrm{bc}})'(\lambda) = \frac{1}{\lvert \Lambda_n \rvert} \sum_{i \in \Lambda_n} \mathbb{E}_p[g_i \langle \tau_i \rangle_{\Lambda_n, \lambda}^{\mathrm{bc}}]$. Using $g_i \ge 0$, translation invariance, and $\langle \tau_i \rangle_{\Lambda_n, \lambda}^- \le \langle \tau_i \rangle_{J, \lambda}^- \le \langle \tau_i \rangle_{J, \lambda}^+ \le \langle \tau_i \rangle_{\Lambda_n, \lambda}^+$, we obtain for every $n \ge 1$ and $\lambda \in (0, 2)$:
$$
(\bar{f}_n^-)'(\lambda) \le \mathbb{E}_p\bigl[g_0 \langle \tau_0 \rangle_{J, \lambda}^-\bigr] \le \mathbb{E}_p\bigl[g_0 \langle \tau_0 \rangle_{J, \lambda}^+\bigr] \le (\bar{f}_n^+)'(\lambda).
$$
For any convex sequence $u_n \to u$, convexity gives $u'_-(\lambda) \le \liminf u_n'(\lambda) \le \limsup u_n'(\lambda) \le u'_+(\lambda)$, so
$$
\bar{f}'_-(\lambda) \le \mathbb{E}_p\bigl[g_0 \langle \tau_0 \rangle_{J, \lambda}^-\bigr] \le \mathbb{E}_p\bigl[g_0 \langle \tau_0 \rangle_{J, \lambda}^+\bigr] \le \bar{f}'_+(\lambda). \tag{5.2}
$$

*Step 2 (Strict free-energy increase via bipartite AM--GM).* For any $\lambda > 0$, decompose $\Lambda_n$ into its even and odd sublattices $\Lambda_n^{\mathrm{even}}, \Lambda_n^{\mathrm{odd}}$. Conditioned on $\tau_{\mathrm{odd}} \in \{-1, +1\}^{\Lambda_n^{\mathrm{odd}}}$, the spins on $\Lambda_n^{\mathrm{even}}$ are independent with local fields $S_i(\tau_{\mathrm{odd}}) := \sum_{j \sim i, j \in \Lambda_n^{\mathrm{odd}}} \tilde{J}_{ij} \tau_j$ satisfying $|S_i| \le 2 d J_{\max}$, so the partial partition sum is
$$
Z(\lambda \mid \tau_{\mathrm{odd}}) := \left(\prod_{j \in \Lambda_n^{\mathrm{odd}}} e^{\beta \lambda g_j \tau_j}\right) \prod_{i \in \Lambda_n^{\mathrm{even}}} 2\cosh\bigl(\beta(S_i(\tau_{\mathrm{odd}}) + \lambda g_i)\bigr).
$$
Note $Z(0 \mid -\tau_{\mathrm{odd}}) = Z(0 \mid \tau_{\mathrm{odd}})$ and $S_i(-\tau_{\mathrm{odd}}) = -S_i(\tau_{\mathrm{odd}})$. Applying the AM--GM inequality to the pair $\{\tau_{\mathrm{odd}}, -\tau_{\mathrm{odd}}\}$ and the exact hyperbolic identity $\cosh(A + B)\cosh(A - B) = \cosh^2 A + \sinh^2 B$ (verified in Check 7 of `verify.py`) yields
$$
\begin{aligned}
\frac{Z(\lambda \mid \tau_{\mathrm{odd}}) + Z(\lambda \mid -\tau_{\mathrm{odd}})}{2 Z(0 \mid \tau_{\mathrm{odd}})} &\ge \sqrt{\frac{Z(\lambda \mid \tau_{\mathrm{odd}}) Z(\lambda \mid -\tau_{\mathrm{odd}})}{Z(0 \mid \tau_{\mathrm{odd}})^2}} = \prod_{i \in \Lambda_n^{\mathrm{even}}} \sqrt{\frac{\cosh(\beta(S_i + \lambda g_i))\cosh(\beta(S_i - \lambda g_i))}{\cosh^2(\beta S_i)}} \\
&= \prod_{i \in \Lambda_n^{\mathrm{even}}} \left(1 + \frac{\sinh^2(\beta \lambda g_i)}{\cosh^2(\beta S_i)}\right)^{1/2} \ge \prod_{i \in \Lambda_n^{\mathrm{even}}} \left(1 + \frac{\sinh^2(\beta \lambda g_i)}{\cosh^2(2 d \beta J_{\max})}\right)^{1/2}.
\end{aligned}
$$
Multiplying both sides by $Z(0 \mid \tau_{\mathrm{odd}})$ and summing over all $\tau_{\mathrm{odd}} \in \{-1, +1\}^{\Lambda_n^{\mathrm{odd}}}$ (using $\sum_{\tau_{\mathrm{odd}}} \frac{1}{2}(Z(\lambda \mid \tau_{\mathrm{odd}}) + Z(\lambda \mid -\tau_{\mathrm{odd}})) = Z_{\Lambda_n}^{\mathrm{free}}(\lambda)$ and $\sum_{\tau_{\mathrm{odd}}} Z(0 \mid \tau_{\mathrm{odd}}) = Z_{\Lambda_n}^{\mathrm{free}}(0)$) yields
$$
\frac{Z_{\Lambda_n}^{\mathrm{free}}(\lambda)}{Z_{\Lambda_n}^{\mathrm{free}}(0)} \ge \prod_{i \in \Lambda_n^{\mathrm{even}}} \left(1 + \frac{\sinh^2(\beta \lambda g_i)}{\cosh^2(2 d \beta J_{\max})}\right)^{1/2}.
$$
Taking $\frac{1}{\beta \lvert \Lambda_n \rvert} \mathbb{E}_p[\ln(\cdot)]$ and sending $n \to \infty$ (since $|\Lambda_n^{\mathrm{even}}| / |\Lambda_n| \to 1/2$) gives
$$
\bar{f}(\lambda) - \bar{f}(0) \ge \frac{1}{4 \beta}\, \mathbb{E}_p\!\left[\ln\!\left(1 + \frac{\sinh^2(\beta \lambda g_0)}{\cosh^2(2 d \beta J_{\max})}\right)\right] > 0, \tag{5.3}
$$
because $g_0 \ge b_0^-(J)$ satisfies $\mathbb{P}_p(g_0 \ge 1) \ge 1 - (1 - p/2)^{2d} > 0$.

*Step 3 (Uniqueness at a differentiability point $\lambda \in (0, 1)$ and monotonicity to $\lambda = 1$).* Since $\bar{f}$ is convex on $(0, 2)$, it is differentiable almost everywhere; pick any $\lambda \in (0, 1)$ where $\bar{f}'_-(\lambda) = \bar{f}'_+(\lambda) =: \bar{f}'(\lambda)$. By (5.2), $\mathbb{E}_p[g_0 (\langle \tau_0 \rangle_{J, \lambda}^+ - \langle \tau_0 \rangle_{J, \lambda}^-)] = 0$. Since $g_0 \ge 0$ and $\langle \tau_0 \rangle_{J, \lambda}^+ \ge \langle \tau_0 \rangle_{J, \lambda}^-$, for $\mathbb{P}_p$-a.e. $J$ we have $\langle \tau_i \rangle_{J, \lambda}^+ = \langle \tau_i \rangle_{J, \lambda}^-$ at every site $i \in \mathbb{Z}^d$ with $g_i > 0$.

Fix such a $J$ and let $(\tau^+, \tau^-)$ be a monotone coupling of $\mu_{J, \lambda}^+$ and $\mu_{J, \lambda}^-$ (obtained as a weak limit point of the monotone finite-volume couplings on $\Lambda_n$), so $\tau_i^+ \ge \tau_i^-$ everywhere. Whenever $\langle \tau_i^+ \rangle = \langle \tau_i^- \rangle$, we have $\tau_i^+ = \tau_i^-$ a.s.; then the single-site DLR identity gives
$$
0 = \mathbb{E}[\tau_i^+ - \tau_i^-] = \mathbb{E}\!\left[\tanh\!\left(\beta\sum_{k \sim i} \tilde{J}_{ik} \tau_k^+ + \beta \lambda g_i\right) - \tanh\!\left(\beta\sum_{k \sim i} \tilde{J}_{ik} \tau_k^- + \beta \lambda g_i\right)\right].
$$
Because $\tilde{J}_{ik} \ge 0$, $\tau_k^+ \ge \tau_k^-$, and $\tanh$ is strictly increasing, every neighbor $j \sim i$ with $\tilde{J}_{ij} > 0$ must also satisfy $\tau_j^+ = \tau_j^-$ a.s. Inductively, $\tau_k^+ = \tau_k^-$ a.s. on every connected component $C$ of the graph $G_{\tilde{J}} := (\mathbb{Z}^d, \{\{u, v\} : \tilde{J}_{uv} > 0\})$ containing at least one site with $g_i > 0$.

We claim that for $\mathbb{P}_p$-a.e. $J$, **no** component $C$ of $G_{\tilde{J}}$ has $g|_C \equiv 0$. Indeed, if $g_i = 0$ at a site $i \in C$, then (5.1) forces both $b_i^-(J) = 0$ (so $J_{ij} = +1$ for all $j \sim i$) and $\tilde{J}_{ij} = \mathbf{1}_{\{J_{ij} = +1\}} = 1 > 0$ for all $2d$ neighbors $j \sim i$, meaning every neighbor of $i$ in $\mathbb{Z}^d$ also lies in $C$. By connectedness of $\mathbb{Z}^d$, any component $C$ with $g|_C \equiv 0$ must equal all of $\mathbb{Z}^d$, forcing $b_i^-(J) = 0$ at every $i \in \mathbb{Z}^d$ — an event of $\mathbb{P}_p$-probability zero for $p \in (0, 1)$.

Thus $\mu_{J, \lambda}^+ = \mu_{J, \lambda}^- = \mu_{J, \lambda}^{\mathrm{free}}$ for $\mathbb{P}_p$-a.e. $J$. Under $\mu_{\Lambda_n, \lambda}^{\mathrm{free}}$, expanding
$$
e^{\beta \tilde{J}_e \tau_u \tau_v} = \cosh(\beta \tilde{J}_e) + \tau_u \tau_v \sinh(\beta \tilde{J}_e), \qquad e^{\beta \lambda g_u \tau_u} = \cosh(\beta \lambda g_u) + \tau_u \sinh(\beta \lambda g_u)
$$
produces a non-negative linear combination of spin monomials (since $\tilde{J}_e \ge 0$ and $\lambda g_u \ge 0$), each summing over $\tau \in \{-1, +1\}^{\Lambda_n}$ to $0$ or $2^{|\Lambda_n|} > 0$; multiplying by $\tau_i$ gives $\langle \tau_i \rangle_{\Lambda_n, \lambda}^{\mathrm{free}} \ge 0$ for all $i \in \Lambda_n$ (elementary Griffiths I), hence $\langle \tau_i \rangle_{J, \lambda}^- = \langle \tau_i \rangle_{J, \lambda}^+ \ge 0$ for all $i \in \mathbb{Z}^d$. Furthermore, by convexity of $\bar{f}$, (5.2), and (5.3),
$$
\mathbb{E}_p\bigl[g_0 \langle \tau_0 \rangle_{J, \lambda}^-\bigr] = \bar{f}'(\lambda) \ge \frac{\bar{f}(\lambda) - \bar{f}(0)}{\lambda} > 0,
$$
which precludes $\langle \tau_0 \rangle_{J, \lambda}^- \equiv 0$, so $\mathbb{E}_p[\langle \tau_0 \rangle_{J, \lambda}^-] > 0$ strictly.

Finally, because $g_i \ge \lambda g_i \ge 0$ at every site $i \in \mathbb{Z}^d$, FKG monotonicity from $\lambda$ to $1$ gives $\langle \tau_i \rangle_{J, 1}^- \ge \langle \tau_i \rangle_{J, \lambda}^- \ge 0$ for every $i \in \mathbb{Z}^d$ and $\mathbb{E}_p[\langle \tau_0 \rangle_{J, 1}^-] \ge \mathbb{E}_p[\langle \tau_0 \rangle_{J, \lambda}^-] > 0$. Translating back to $\eta_i = -\tau_i$ (where $\mu_{J, 1}^-$ in $\tau$ is the maximal plus-boundary Gibbs measure $\mu_J^+$ in $\eta$) gives $\mu_J^+(\eta_i) \le 0$ for every $i \in \mathbb{Z}^d$ ($\mathbb{P}_p$-a.s.) and $\mathbb{E}_p[\mu_J^+(\eta_0)] < 0$ strictly.

To verify the dynamical all-$+1$ consequence, let $(\eta_t^+)_{t \ge 0}$ be the reversible lower-bound dynamics started from $\eta_0^+ \equiv +1$, with time-$t$ law $\nu_{J, t}^+$. Because $\mu_{\Lambda_n, J}^+$ is reversible for the finite-volume generator $L^{\Lambda_n, +}$, sending $n \to \infty$ on cylinder functions shows that $\mu_J^+$ is reversible (hence stationary) for the infinite-volume dynamics. By attractiveness (monotone heat-bath coupling), $\nu_{J, t}^+$ decreases stochastically in $t$ to a weak limit $\nu_J^* \succeq_{\mathrm{st}} \mu_J^+$; conversely, freezing spins outside $\Lambda_n$ to $+1$ gives $\nu_{J, t}^+ \preceq_{\mathrm{st}} \nu_{\Lambda_n, J, t}^+ \Rightarrow \mu_{\Lambda_n, J}^+$ as $t \to \infty$, and letting $n \to \infty$ gives $\nu_J^* \preceq_{\mathrm{st}} \mu_J^+$, so $\eta_t^+ \Rightarrow \mu_J^+$ and $\lim_{t \to \infty} \mathbb{E}_p[\mathbb{E}[\eta_t^+(0) \mid J]] = \mathbb{E}_p[\mu_J^+(\eta_0)] < 0$. Moreover, $\mu_J^+$ is an extreme Gibbs measure (if $\mu_J^+ = \alpha \mu_1 + (1 - \alpha)\mu_2$ with $\alpha \in (0, 1)$ and Gibbs $\mu_1, \mu_2$, then maximality $\mu_1, \mu_2 \preceq_{\mathrm{st}} \mu_J^+$ forces $\mu_1(\eta_i) = \mu_2(\eta_i) = \mu_J^+(\eta_i)$ for all $i$, whence $\mu_1 = \mu_2 = \mu_J^+$ via monotone coupling) and hence tail-trivial (otherwise conditioning on a nontrivial tail event would decompose $\mu_J^+$ into two distinct Gibbs measures). Under the $\mathbb{Z}^d$-translation-invariant joint law $\nu^+(dJ, d\eta) := \mathbb{P}_p(dJ)\, \mu_J^+(d\eta)$, Birkhoff's ergodic theorem yields $\nu^+$-a.s. existence of the spatial magnetization $\bar m := \lim_{n \to \infty} |\Lambda_n|^{-1} \sum_{i \in \Lambda_n} \eta_i$; by tail-triviality of $\mu_J^+$, $\bar m$ equals a $\mathbb{Z}^d$-shift-invariant function of $J$ alone, and by ergodicity of the i.i.d. bond law $\mathbb{P}_p$, $\bar m = \mathbb{E}_{\nu^+}[\bar m] = \mathbb{E}_p[\mu_J^+(\eta_0)] < 0$ $\nu^+$-almost surely. $\square$

---

## 6. Computational Verification

All algebraic identities, interval-arithmetic Sylvester checks, Lyapunov drift inequalities, multiscale threshold inequalities, and monotone-envelope checks are implemented in the standalone script `verify.py`, which uses exclusively exact integer arithmetic, `fractions.Fraction`, and `python-flint` `arb` rigorous ball arithmetic (with zero floating-point literals, zero `assert` statements, and zero `__debug__` branches). Its output is recorded verbatim in `check_output.txt`.

| Check | Result verified | Proof step certified |
|---|---|---|
| Check 1 | Enclosures for $T_c(\mathbb{Z}^2)$, $T_{\mathrm{Dob}}^{(2)}$, $T_{\mathrm{Dob}}^{(3)}$ and threshold comparisons | Section 1.1 benchmarks |
| Check 2 | Exact commutator (2.1), sign identity (2.3), and edge decomposition on three $3 \times 3$ 2D tori and an open $2 \times 2 \times 2$ 3D cube | Lemmas 1.1 and 1.2 |
| Check 3 | 2D weighted Bakry--Émery Sylvester criterion on $\beta \in [0, 513/1000]$, $\mathcal{D}_x / \psi_x > 9/10$, and two-way bound $M_2 < 4/5$ | Lemma 1.3(1), Theorem 1(a, c) |
| Check 4 | 3D unweighted Bakry--Émery Sylvester criterion on $\beta \in [0, 20/67]$ | Lemma 1.3(2), Theorem 1(b) |
| Check 5 | One-way satisfaction identity (4.6) and anti-synchronized Lyapunov drift $< -7/1000$ on $\beta \in [0, 20/59]$ | Lemma 3.2, Theorem 2A |
| Check 6 | All multiscale quenched percolation inequalities for $d \in \{1, 2, 3\}$ and 2D SAW threshold $3(1 - 2/3) = 1$ | Lemmas 2.1--2.3, Theorem 2 |
| Check 7 | Exact monotone lower envelope across all $256$ local $(J, \eta)$ pairs, reversible penalty $\lvert 1 - \tilde{J}\rvert + \lvert \tilde{J}\rvert \ge 1$, and hyperbolic identity | Theorem 3(a, b) |

---

## 7. Relation to Earlier Work

- **Grodzinski, Jack, and Loos (2026) [GJL26]** *(unrefereed preprint; cited solely for problem background and not relied upon logically in any proof here)* introduced this quenched one-way Ising model, reported numerical evidence for a continuous transition with $T_c(p) \to 0$ at $p_c \approx 0.20$ in $d = 2$, and gave a gauge-symmetry argument in their End Matter showing that disorder-averaged correlations vanish across non-percolating two-way bond clusters ($p > 1/2$ in $d = 2$) under the assumption that the stationary measure is unique for a given $J$ (e.g., on finite tori). By contrast, our Theorems 1, 2A, and 2B establish **unconditional** almost-sure uniqueness of the infinite-volume stationary measure $\mu_J^*$ and hence exclude order across the entire class $\mathcal{S}_d(p, T)$.
- **Dobrushin uniqueness baseline:** Prior to this work, the only unconditional rigorous exclusion of order in $\mathcal{S}_d(p, T)$ was the uniform high-temperature Dobrushin condition $2\tanh(2/T) < 1$ ($T > 3.640957$ in $d = 2$; $T > 5.770780$ in $d = 3$). Theorem 1 pushes pure one-way ergodicity strictly below $T_c(\mathbb{Z}^2)$ (to $T \ge 1000/513 < 1.95$ in $d = 2$, and to $T \ge 3.35$ in $d = 3$); Theorem 2A breaks into $0 < p < 1$ down to $T \ge 2.95 < T_{\mathrm{Dob}}^{(2)}$ via a completely self-contained coupling; and Theorem 2B covers the entire high-temperature regime $T > T_c(\mathbb{Z}^d)$ for small $p > 0$.
- **Crawford and De Roeck (2018) [CD18]** proved stability of the Ising uniqueness regime under **uniformly weak** non-reversible perturbations of the flip rates (Theorem 1.1 and Corollary 2.3 of [CD18]). Quenched one-way bonds do not fall under [CD18] because a single one-way bond is an $O(1)$ local perturbation (reversing $J_{ji}$ from $+1$ to $-1$) rather than a uniformly small perturbation. Our Theorem 2B achieves the sparse-quenched-defect analogue of [CD18] throughout $T > T_c(\mathbb{Z}^d)$ by combining Lubetzky--Sly's information-percolation decay [LS16] with the self-contained multiscale quenched extinction lemma (Theorem 2).
- **Lubetzky and Sly (2016) [LS16]** introduced the information-percolation framework for reversible Ising Glauber dynamics on $(\mathbb{Z}/n\mathbb{Z})^d$. Our Theorem 2B uses only Lemma 2.1 (Eq. (2.5)) of [LS16] on pure two-way coarse blocks to supply the white-block contraction estimate entering Theorem 2; all other results (Theorems 1, 2, 2A, and 3) are completely self-contained.

---

## 8. References

- **[CD18]** N. Crawford and W. De Roeck, *Stability of the uniqueness regime for ferromagnetic Glauber dynamics under non-reversible perturbations*, Ann. Henri Poincaré **19** (2018), 2651--2671, arXiv:1612.02620v3. (Peer-reviewed.)
- **[GJL26]** N. Grodzinski, R. L. Jack, and S. A. M. Loos, *Nonreciprocal disorder prevents zero-temperature freezing in a ferromagnet*, arXiv:2606.21582v1 (2026). (Unrefereed preprint; cited for background only and not used in any logical step of the proofs.)
- **[LS16]** E. Lubetzky and A. Sly, *Information percolation and cutoff for the stochastic Ising model*, J. Amer. Math. Soc. **29** (2016), 729--774, arXiv:1401.6065v3. (Peer-reviewed.)
